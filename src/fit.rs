//! `tibro fit`: measured Doppler and VLBI, fitted as a [`Job`] says.
//!
//! The computed Doppler is doppio's (`Context::doppler`: count means or instantaneous values, with
//! the media, the Earth orientation and the station motion of its pipeline), its partial tibro's
//! instantaneous Doppler between the same two stations. A baseline delay is doppio's near-field
//! delay in vacuum between two stations of the same context, the observable of the simulation. A
//! sky offset is where the fitted orbit is from a reference orbit on the sky of the geocentre. All
//! are chained with the transition matrix and go through [`crate::est::batch`], the loop the
//! simulation uses; the history the screen plays is the same sequential filter. Estimated: one
//! constant offset per Doppler input and per input of sky offsets, the scale of the radiation
//! pressure and the state at the epoch.
//!
//! The fit judges itself by one number per input, the rms of its post-fit residuals over the sigma
//! they were weighted with ([`Verdict`]).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context as _, Result, bail, ensure};
use doppio::doppio_io::{Fdets, Odf, UplinkTable, odf};
use doppio::{Config, Context, Link, Observer, Target};
use doppio_core::constants::{AU, C};
use doppio_core::{Body, Epoch, Error, Ramp, State, Tdb, Utc, Vec3, Worldline};
use doppio_data::{Store, kernels};
use doppio_ephem::Kernels;
use doppio_model::uvw::sky_basis;
use rayon::prelude::*;
use serde::Deserialize;

use crate::est::{Linearised, Solved, batch, sequential};
use crate::force::{Forces, srp_strength};
use crate::linalg::Mat;
use crate::obs::{F_DOWN, delay_between, doppler_between, sky};
use crate::prop::{PropOptions, Trajectory, propagate};
use crate::report::{self, Estimate, Report, Residual, SCHEMA, ScenarioInfo, Verdict};
use crate::{mars, sim};

/// What `tibro fit --help` says after the options: enough to write a job without the repository.
pub const HELP: &str = include_str!("fit.txt");

/// What to fit, and how. This is the interface: [`fit`] takes one and returns a solution. A JSON
/// file is its serialisation ([`Job::load`]), with the same keys; `src/fit.txt` describes each
/// with its unit and default. An unknown key is refused.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Job {
    /// A name for the solution. Default: that of the job file, else `fit`.
    #[serde(default)]
    pub name: String,
    /// Name of the spacecraft in `doppio`.
    pub spacecraft: String,
    /// doppio's configuration as JSON: the spacecraft with its a priori orbit, station overrides.
    #[serde(default)]
    pub doppio: serde_json::Value,
    /// The UTC span doppio loads Earth orientation and media for. Default: first to last row.
    #[serde(default)]
    pub span_utc: Option<[String; 2]>,
    /// Epoch of the estimated state, TDB.
    pub epoch_tdb: String,
    /// Length of the propagated arc from the epoch [s].
    pub arc_s: f64,
    /// Where the formal ellipse on the sky is taken [s from the epoch]. Default: the end of the arc.
    #[serde(default)]
    pub map_s: Option<f64>,
    pub dynamics: Dynamics,
    /// `C_r A/m` of the radiation pressure [m^2/kg]; a scale on it is estimated.
    pub cr_am_m2_kg: f64,
    pub prior_sigma: Prior,
    /// The transmitting station and its frequency: wanted by Doppler inputs.
    #[serde(default)]
    pub uplink: Option<Uplink>,
    #[serde(default)]
    pub doppler: Vec<Doppler>,
    #[serde(default)]
    pub delays: Vec<Delays>,
    #[serde(default)]
    pub sky_offsets: Vec<SkyOffsets>,
    /// The limit of the verdict: post-fit rms over sigma, per input.
    #[serde(default = "limit")]
    pub limit: f64,
}

/// The default of the verdict: at 1.5 the residuals hold more unexplained signal (1.1 sigma, in
/// quadrature) than noise.
fn limit() -> f64 {
    1.5
}

/// The force models the code has: that of the simulation and that of the Mars Express appendix.
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Dynamics {
    Cruise,
    Mars20,
}

/// A priori 1-sigma of what is estimated.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Prior {
    /// Of the frequency offset of each Doppler input [Hz]; wanted if there is one.
    #[serde(default)]
    pub offset_hz: f64,
    /// Of the scale of the radiation pressure, which starts at 1.
    pub srp_scale: f64,
    /// Of the position and the velocity at the epoch, per axis [m, m/s].
    pub position_m: f64,
    pub velocity_m_s: f64,
}

/// The station that transmitted and its frequency: exactly one of `odf`, `table`, `constant_hz`.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Uplink {
    pub station: String,
    /// A DSN Orbit Data File, and the number of the ramp group to take from it.
    #[serde(default)]
    pub odf: Option<PathBuf>,
    #[serde(default)]
    pub dsn_station: Option<u32>,
    /// A ramp table (`doppio_io::UplinkTable`); the rows of `station` are used.
    #[serde(default)]
    pub table: Option<PathBuf>,
    /// An unramped carrier [Hz].
    #[serde(default)]
    pub constant_hz: Option<f64>,
    /// The ratio of the transponder, as two numbers.
    #[serde(default = "x_band")]
    pub turnaround: [f64; 2],
    /// Rows transmitted outside this are left out. Default: the whole frequency history.
    #[serde(default)]
    pub coherent_tx_utc: Option<[String; 2]>,
}

fn x_band() -> [f64; 2] {
    [880.0, 749.0]
}

/// Doppler received at one station: a file (`format`, `file`), or the rows themselves (`utc`, `hz`).
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Doppler {
    /// The receiving station: the uplink station makes it two-way, any other three-way.
    pub station: String,
    /// The noise each row is weighted with [Hz].
    pub sigma_hz: f64,
    #[serde(default)]
    pub format: Option<Format>,
    #[serde(default)]
    pub file: Option<PathBuf>,
    /// The station's DSN number, for an `odf`.
    #[serde(default)]
    pub dsn_station: Option<u8>,
    /// Reception times (station UTC, mid-count) and received sky frequencies [Hz], of equal length.
    #[serde(default)]
    pub utc: Option<Vec<String>>,
    #[serde(default)]
    pub hz: Option<Vec<f64>>,
    /// The count of every row of `hz` [s]. Default: none, the values are instantaneous.
    #[serde(default)]
    pub count_s: Option<f64>,
    /// Reception times of the rows to fit, and of the rows the clip takes its statistics from.
    #[serde(default)]
    pub fit_utc: Option<[String; 2]>,
    #[serde(default)]
    pub clip_utc: Option<[String; 2]>,
    /// Rows whose residual on the a priori orbit is further than this from the median of the input
    /// are dropped [Hz]: the a priori orbit must predict the Doppler that well.
    #[serde(default = "half_hertz")]
    pub clip_hz: f64,
}

fn half_hertz() -> f64 {
    0.5
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Format {
    Odf,
    Fdets,
}

/// Near-field VLBI delays of one baseline: arrival at the second station minus arrival at the
/// first, for the wavefront that reaches the first at `utc`. In vacuum: media and clocks removed
/// by whoever measured them.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Delays {
    pub stations: [String; 2],
    pub utc: Vec<String>,
    pub delay_s: Vec<f64>,
    /// The noise each delay is weighted with [s].
    pub sigma_s: f64,
    #[serde(default)]
    pub fit_utc: Option<[String; 2]>,
}

/// One component of the spacecraft's position on the sky, measured minus a reference orbit: what
/// phase-referenced imaging delivers.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SkyOffsets {
    pub component: Component,
    /// Times of the observations, UTC, and the offsets [mas], of equal length.
    pub utc: Vec<String>,
    pub mas: Vec<f64>,
    /// The noise each offset is weighted with [mas].
    pub sigma_mas: f64,
    /// A priori 1-sigma of one constant offset of this input [mas]: what its points have in common
    /// (the planet's ephemeris, the calibrator's position). Tiny: no constant.
    pub offset_sigma_mas: f64,
    /// The orbit the offsets are measured from, a spacecraft of `doppio`. Default: the job's own.
    #[serde(default)]
    pub reference: Option<String>,
    #[serde(default)]
    pub fit_utc: Option<[String; 2]>,
}

/// Along increasing right ascension (times the cosine of the declination), or declination.
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Component {
    RaCosdec,
    Dec,
}

impl Job {
    /// A job from JSON. Its paths are relative to the current directory.
    pub fn from_json(text: &str) -> Result<Job> {
        serde_json::from_str(text).context("not a fit job (`tibro fit --help` describes one)")
    }

    /// A job from a JSON file. Paths in it are relative to that file, and the job is named after it.
    pub fn load(path: &Path) -> Result<Job> {
        let text = std::fs::read_to_string(path).with_context(|| format!("cannot read the job {}", path.display()))?;
        let mut job = Job::from_json(&text).with_context(|| path.display().to_string())?;
        let dir = path.parent().unwrap_or(Path::new(""));
        let files = job.doppler.iter_mut().filter_map(|d| d.file.as_mut());
        let uplink = job.uplink.iter_mut().flat_map(|u| [u.odf.as_mut(), u.table.as_mut()]).flatten();
        for file in files.chain(uplink) {
            *file = dir.join(&*file);
        }
        if job.name.is_empty() {
            job.name = path.file_stem().unwrap_or_default().to_string_lossy().into();
        }
        Ok(job)
    }
}

/// One observation: reception UTC (Doppler: mid-count), its value (a received frequency [Hz], a
/// delay times c [m] or a sky offset [mas]), the count [s] of a Doppler count mean (none: an
/// instantaneous value, or not Doppler), and the input it came from.
#[derive(Clone, Copy)]
pub struct Obs {
    pub t: Epoch<Utc>,
    pub f: f64,
    pub count: Option<f64>,
    pub input: usize,
}

type Window = Option<(Epoch<Utc>, Epoch<Utc>)>;

fn utc(text: &str, what: &str) -> Result<Epoch<Utc>> {
    Epoch::parse(text).with_context(|| format!("{what}: {text:?} is not a time"))
}

fn window(text: &Option<[String; 2]>, what: &str) -> Result<Window> {
    let Some([from, to]) = text else { return Ok(None) };
    Ok(Some((utc(from, what)?, utc(to, what)?)))
}

fn inside(w: Window, t: Epoch<Utc>) -> bool {
    w.is_none_or(|(from, to)| from <= t && t < to)
}

/// Observed minus computed [Hz] through doppio's pipeline for one orbit. NaN where the uplink was
/// not coherent: transmitted less than a second (and half a count) inside `coherent`, or with a
/// count that reaches over the end of the ramp table.
pub(crate) fn residuals(
    ctx: &Context,
    rx: &Observer,
    target: &Target,
    link: &Link,
    coherent: (Epoch<Utc>, Epoch<Utc>),
    data: &[Obs],
) -> doppio_core::Result<Vec<f64>> {
    let one = |o: &Obs| -> doppio_core::Result<f64> {
        let d = match ctx.doppler(rx, target, link, o.t, o.count) {
            Ok(d) => d,
            Err(Error::OutOfRange { what, .. }) if what == "ramp table" => return Ok(f64::NAN),
            Err(e) => return Err(e),
        };
        let (tx, margin) = (d.utc_tx.expect("two- or three-way"), 0.5 * o.count.unwrap_or(0.0) + 1.0);
        Ok(if tx.since(coherent.0) >= margin && coherent.1.since(tx) >= margin { o.f - d.frequency } else { f64::NAN })
    };
    data.par_iter().map(one).collect()
}

pub(crate) fn median(x: &[f64]) -> f64 {
    let mut v = x.to_vec();
    v.sort_by(f64::total_cmp);
    0.5 * (v[(v.len() - 1) / 2] + v[v.len() / 2])
}

/// The clip of doppio's verification (`select` of its example `gr035_doppler`, with `width` 0.5
/// Hz): of the finite residuals, those within `width` of their median and within 5 robust sigma of
/// the medians of 2-minute bins (`hours` is the time axis of the bins). At least one residual must
/// be finite.
/// The second rule is for dense data: where the bins hold fewer than eight rows in the median
/// (counts of 20 s or longer) a bin's median is no measure of anything, and the rule is left out.
pub(crate) fn clip(hours: &[f64], res: &[f64], width: f64) -> Vec<usize> {
    let centre = median(&res.iter().copied().filter(|r| r.is_finite()).collect::<Vec<_>>());
    let mut bins: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
    // NaN (not coherent) fails the comparison
    for i in (0..res.len()).filter(|&i| (res[i] - centre).abs() <= width) {
        bins.entry((hours[i] * 30.0).floor() as i64).or_default().push(i);
    }
    if bins.is_empty() {
        return Vec::new();
    }
    if median(&bins.values().map(|members| members.len() as f64).collect::<Vec<_>>()) < 8.0 {
        let mut used: Vec<usize> = bins.into_values().flatten().collect();
        used.sort_unstable();
        return used;
    }
    let mut dev: Vec<(usize, f64)> = Vec::new();
    for members in bins.values() {
        let m = median(&members.iter().map(|&i| res[i]).collect::<Vec<_>>());
        dev.extend(members.iter().map(|&i| (i, res[i] - m)));
    }
    let d: Vec<f64> = dev.iter().map(|x| x.1).collect();
    let m = median(&d);
    let sigma = 1.4826 * median(&d.iter().map(|v| (v - m).abs()).collect::<Vec<_>>());
    let mut used: Vec<usize> = dev.into_iter().filter(|(_, d)| d.abs() <= 5.0 * sigma).map(|(i, _)| i).collect();
    used.sort_unstable();
    used
}

/// Mean, standard deviation (of the population, as doppio reports it) and least-squares trend per
/// unit of `x`.
pub fn stats(x: &[f64], y: &[f64]) -> [f64; 3] {
    let n = y.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxx += (a - mx) * (a - mx);
        sxy += (a - mx) * (b - my);
        syy += (b - my) * (b - my);
    }
    [my, (syy / n).sqrt(), sxy / sxx]
}

/// Means over whole minutes of `hours` with at least 30 values: (hours, means).
pub fn minutes(hours: &[f64], res: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut bins: BTreeMap<i64, Vec<f64>> = BTreeMap::new();
    for (h, r) in hours.iter().zip(res) {
        bins.entry((h * 60.0).floor() as i64).or_default().push(*r);
    }
    bins.iter()
        .filter(|(_, v)| v.len() >= 30)
        .map(|(k, v)| ((*k as f64 + 0.5) / 60.0, v.iter().sum::<f64>() / v.len() as f64))
        .unzip()
}

/// DE440s with the Mars centre and the moons of mar099s (never its second set of barycentres), and
/// `gm` for Mars itself.
pub(crate) fn mars_pool(store: &Store, gm: f64) -> Result<Kernels> {
    let mut k = Kernels::new();
    k.load(sim::fetch(store, &kernels::de("de440s")?, 32.7)?)?;
    k.load_targets(sim::fetch(store, &kernels::mars_satellites(), 67.6)?, &[Body::MARS, Body::PHOBOS, Body::DEIMOS])?;
    k.load_gm(&format!("\\begindata\nBODY499_GM = ( {:e} )\n\\begintext\n", gm / 1e9))?;
    Ok(k)
}

/// Mars-centred: Mars with its field to degree 20, Phobos, Deimos, the Sun and the other planetary
/// systems as point masses, cannonball SRP. The Mars system is its three bodies, not its barycentre.
pub(crate) fn mars20(pool: &Arc<Kernels>, gm: f64, cr_am: f64) -> Arc<Forces> {
    let mut bodies = vec![Body::MARS, Body::PHOBOS, Body::DEIMOS];
    bodies.extend(Body::GRAVITATING.into_iter().filter(|&b| b != Body::MARS_BARYCENTER));
    Arc::new(Forces {
        eph: pool.clone(),
        center: Body::MARS,
        bodies,
        harmonics: vec![mars::field(gm, mars::NMAX)],
        srp: srp_strength(1.0, cr_am, 1.0),
    })
}

/// One input as the fit has it: how its rows are computed, their noise, and the parameter that is
/// its constant offset.
struct Channel<'a> {
    model: Model<'a>,
    /// 1-sigma of a row, in the unit of its value.
    sigma: f64,
    offset: Option<usize>,
}

enum Model<'a> {
    Doppler { rx: Observer, link: Link<'a> },
    Delay { a: Observer, b: Observer },
    Sky { reference: Arc<dyn Worldline>, north: bool },
}

/// What the solution says of one input, besides its residuals.
struct Info {
    kind: &'static str,
    name: String,
    source: String,
    link: &'static str,
    read: usize,
    selected: usize,
    /// The unit of its residuals in the solution, and what takes a value there.
    unit: &'static str,
    to_unit: f64,
    sigma: f64,
}

/// A solved job: what [`fit`] makes a solution of, and what `tibro mex` reads its step (b) from.
pub struct Fitted {
    /// The fitted observations in time order, with their reception time in hours from the start
    /// of the span (the time axis of the clip's bins).
    pub data: Vec<Obs>,
    pub hours: Vec<f64>,
    /// A priori value and 1-sigma of the parameters: the offsets of the Doppler inputs [Hz] and
    /// of the sky-offset inputs [mas], the SRP scale, the state at the epoch [m, m/s] relative to
    /// the centre of the dynamics.
    pub prior: Vec<f64>,
    pub sigma: Vec<f64>,
    pub solved: Solved,
    /// Observed minus computed after the fit, in the unit of each row, and the trajectory they
    /// were computed on.
    pub post: Vec<f64>,
    pub arc: Arc<Trajectory>,
    inputs: Vec<Info>,
    /// How many of the parameters are offsets of Doppler inputs.
    doppler: usize,
}

/// The rows of one Doppler input that lie in its clip window: from its file, or from the job.
fn read(i: usize, d: &Doppler, two_way: bool, tx: Option<u32>) -> Result<Vec<Obs>> {
    let name = || match &d.file {
        Some(file) => format!("doppler input {i} ({})", file.display()),
        None => format!("doppler input {i}"),
    };
    let clip = window(if d.clip_utc.is_some() { &d.clip_utc } else { &d.fit_utc }, "clip_utc or fit_utc")?;
    let rows: Vec<Obs> = match (&d.file, d.format, &d.utc, &d.hz) {
        (Some(file), Some(format), None, None) => {
            let bytes = std::fs::read(file).with_context(|| format!("{}: cannot read it", name()))?;
            match format {
                Format::Odf => {
                    let number = d.dsn_station.with_context(|| format!("{}: an odf wants dsn_station", name()))?;
                    let o = Odf::parse(&bytes).with_context(name)?.doppler;
                    let kind = if two_way { odf::TWO_WAY } else { odf::THREE_WAY };
                    let ours = |i: &usize| {
                        o.data_type[*i] == kind
                            && o.valid[*i]
                            && o.rx_station[*i] == number
                            && (two_way || tx.is_none_or(|t| u32::from(o.tx_station[*i]) == t))
                            && inside(clip, o.time[*i])
                    };
                    (0..o.len())
                        .filter(ours)
                        .map(|i| {
                            Ok(Obs { t: o.time[i], f: o.sky_frequency(i)?, count: Some(o.count_time[i]), input: 0 })
                        })
                        .collect::<doppio_core::Result<_>>()
                        .with_context(name)?
                }
                Format::Fdets => {
                    let f = Fdets::parse(std::str::from_utf8(&bytes).with_context(name)?).with_context(name)?;
                    (0..f.len())
                        .filter(|&i| inside(clip, f.time[i]))
                        .map(|i| Obs { t: f.time[i], f: f.sky_frequency(i), count: None, input: 0 })
                        .collect()
                }
            }
        }
        (None, None, Some(times), Some(hz)) => {
            ensure!(times.len() == hz.len(), "{}: {} times and {} frequencies", name(), times.len(), hz.len());
            let rows =
                times.iter().zip(hz).map(|(t, f)| Ok(Obs { t: utc(t, "utc")?, f: *f, count: d.count_s, input: 0 }));
            rows.collect::<Result<Vec<_>>>().with_context(name)?.into_iter().filter(|o| inside(clip, o.t)).collect()
        }
        _ => bail!("{}: it wants a file with its format, or utc and hz", name()),
    };
    ensure!(!rows.is_empty(), "{}: no valid row of {} in its window", name(), d.station);
    Ok(rows.into_iter().map(|o| Obs { input: i, ..o }).collect())
}

/// The rows of an input that the job carries: times, values times `scale`, inside `fit`.
fn rows(what: &str, times: &[String], values: &[f64], scale: f64, fit: Window, input: usize) -> Result<Vec<Obs>> {
    ensure!(times.len() == values.len(), "{what}: {} times and {} values", times.len(), values.len());
    let all = times.iter().zip(values).map(|(t, v)| Ok(Obs { t: utc(t, what)?, f: v * scale, count: None, input }));
    let rows: Vec<Obs> = all.collect::<Result<Vec<_>>>()?.into_iter().filter(|o| inside(fit, o.t)).collect();
    ensure!(!rows.is_empty(), "{what}: no row to fit");
    Ok(rows)
}

/// The fit a job describes.
pub fn solve(job: &Job) -> Result<Fitted> {
    let positive = |what: &str, x: f64| -> Result<()> {
        ensure!(x > 0.0 && x.is_finite(), "{what} must be a positive number, not {x}");
        Ok(())
    };
    let s = &job.prior_sigma;
    for (what, x) in [
        ("arc_s", job.arc_s),
        ("cr_am_m2_kg", job.cr_am_m2_kg),
        ("limit", job.limit),
        ("prior_sigma.srp_scale", s.srp_scale),
        ("prior_sigma.position_m", s.position_m),
        ("prior_sigma.velocity_m_s", s.velocity_m_s),
    ] {
        positive(what, x)?;
    }
    let (kd, ks) = (job.doppler.len(), job.sky_offsets.len());
    ensure!(kd + job.delays.len() + ks > 0, "a fit wants at least one input: doppler, delays or sky_offsets");
    let uplink = job.uplink.as_ref();
    if kd > 0 {
        positive("prior_sigma.offset_hz", s.offset_hz)?;
        let u = uplink.context("uplink: Doppler wants the station that transmitted, and its frequency")?;
        positive("uplink.turnaround", u.turnaround[0] / u.turnaround[1])?;
    }
    let two_way = |d: &Doppler| uplink.is_some_and(|u| u.station == d.station);

    // the rows, before anything is fetched: they say which days doppio must load
    let (mut all, mut fit, mut data, mut inputs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (i, d) in job.doppler.iter().enumerate() {
        positive(&format!("sigma_hz of doppler input {i}"), d.sigma_hz)?;
        positive(&format!("clip_hz of doppler input {i}"), d.clip_hz)?;
        fit.push(window(&d.fit_utc, "fit_utc")?);
        all.push(read(i, d, two_way(d), uplink.and_then(|u| u.dsn_station))?);
    }
    let mut vlbi: Vec<Obs> = Vec::new();
    for (i, d) in job.delays.iter().enumerate() {
        let what = format!("delays input {i}");
        positive(&format!("sigma_s of {what}"), d.sigma_s)?;
        let found = rows(&what, &d.utc, &d.delay_s, C, window(&d.fit_utc, "fit_utc")?, kd + i)?;
        inputs.push(Info {
            kind: "delay",
            name: d.stations.join("-"),
            source: String::new(),
            link: "",
            read: d.utc.len(),
            selected: d.utc.len(),
            unit: "ps",
            to_unit: 1e12 / C,
            sigma: d.sigma_s * C,
        });
        vlbi.extend(found);
    }
    for (i, d) in job.sky_offsets.iter().enumerate() {
        let what = format!("sky_offsets input {i}");
        positive(&format!("sigma_mas of {what}"), d.sigma_mas)?;
        positive(&format!("offset_sigma_mas of {what}"), d.offset_sigma_mas)?;
        let found = rows(&what, &d.utc, &d.mas, 1.0, window(&d.fit_utc, "fit_utc")?, kd + job.delays.len() + i)?;
        inputs.push(Info {
            kind: "sky",
            name: match d.component {
                Component::RaCosdec => "RA cos Dec",
                Component::Dec => "Dec",
            }
            .into(),
            source: String::new(),
            link: "",
            read: d.utc.len(),
            selected: d.utc.len(),
            unit: "mas",
            to_unit: 1.0,
            sigma: d.sigma_mas,
        });
        vlbi.extend(found);
    }
    let span = match window(&job.span_utc, "span_utc")? {
        Some(span) => span,
        None => {
            let times = || all.iter().flatten().chain(&vlbi).map(|o| o.t);
            let first = times().fold(None, |a: Option<Epoch<Utc>>, t| Some(a.map_or(t, |a| if t < a { t } else { a })));
            let last = times().fold(None, |a: Option<Epoch<Utc>>, t| Some(a.map_or(t, |a| if t > a { t } else { a })));
            (first.expect("an input has rows"), last.expect("an input has rows"))
        }
    };
    let hours = |t: Epoch<Utc>| t.since(span.0) / 3600.0;

    let config = if job.doppio.is_null() {
        Config::default()
    } else {
        Config::from_json(&job.doppio.to_string()).context("doppio")?
    };
    ensure!(
        config.data == Default::default(),
        "doppio: leave \"data\" out. The data store is $DOPPIO_DATA, else ~/.doppio, and DOPPIO_OFFLINE=1 keeps it off the network"
    );

    // the dynamics first: their kernels are the large ones, and their download is announced
    let epoch: Epoch<Tdb> =
        Epoch::parse(&job.epoch_tdb).with_context(|| format!("epoch_tdb: {:?} is not a time", job.epoch_tdb))?;
    let (forces, opts) = match job.dynamics {
        Dynamics::Mars20 => {
            let pool = Arc::new(mars_pool(&Store::open()?, mars::GM)?);
            // 5-s nodes hold the cubic interpolation of the velocity to 1e-6 m/s through a fly-by of Phobos
            (mars20(&pool, mars::GM, job.cr_am_m2_kg), PropOptions { node_step: 5.0, rtol: 1e-13 })
        }
        Dynamics::Cruise => {
            let mut forces = Forces::solar_system(sim::ephemeris(true)?, Body::SSB, epoch)?;
            forces.srp = srp_strength(1.0, job.cr_am_m2_kg, 1.0);
            (Arc::new(forces), PropOptions::default())
        }
    };

    let ctx = Context::new(config, span.0, span.1)?;
    let orbit = |name: &str| -> Result<Arc<dyn Worldline>> {
        match ctx.target(name)? {
            Target::Body { worldline, .. } => Ok(worldline),
            Target::Source { .. } => bail!("{name:?} is not a spacecraft of the job's doppio configuration"),
        }
    };
    let apriori = ctx.target(&job.spacecraft)?;
    let worldline = orbit(&job.spacecraft).context("spacecraft")?;
    // doppio keeps one orbit per NAIF id: of two spacecraft with one id, the last listed is the
    // orbit of both names, the a priori included
    let start = worldline.state(epoch)?;
    for other in ctx.config().spacecraft.iter().filter(|s| !s.name.eq_ignore_ascii_case(&job.spacecraft)) {
        ensure!(
            !orbit(&other.name)?.state(epoch).is_ok_and(|s| s == start),
            "doppio: spacecraft {:?} is the same orbit as {:?}: two spacecraft with one NAIF id share their kernels, and the last one listed is the orbit of both. Give the other orbit as a Horizons table or an OEM file",
            other.name,
            job.spacecraft
        );
    }

    // the uplink, if there is Doppler
    let history = |u: &Uplink| -> Result<Ramp> {
        let file = |p: &PathBuf| std::fs::read(p).with_context(|| format!("cannot read {}", p.display()));
        Ok(match (&u.odf, &u.table, u.constant_hz) {
            (Some(p), None, None) => {
                let number = u.dsn_station.context("an odf wants dsn_station, the number of its ramp group")?;
                Odf::parse(&file(p)?).and_then(|odf| odf.ramp(number)).with_context(|| p.display().to_string())?
            }
            (None, Some(p), None) => {
                let table = UplinkTable::parse(std::str::from_utf8(&file(p)?)?);
                table.and_then(|table| table.ramp(&u.station)).with_context(|| p.display().to_string())?
            }
            (None, None, Some(f)) => {
                positive("constant_hz", f)?;
                Ramp::constant(f)
            }
            _ => bail!("it wants exactly one of odf, table and constant_hz"),
        })
    };
    let ramp = uplink.filter(|_| kd > 0).map(history).transpose().context("uplink")?;
    let up = match (uplink, &ramp) {
        (Some(u), Some(ramp)) => {
            let coherent = match window(&u.coherent_tx_utc, "uplink.coherent_tx_utc")? {
                Some(w) => w,
                None => (ramp.segments()[0].start, ramp.segments()[ramp.segments().len() - 1].end),
            };
            Some((ramp, ctx.observer(&u.station)?, u.turnaround[0] / u.turnaround[1], coherent))
        }
        _ => None,
    };

    // Doppler, per input: kept where the uplink was coherent, clipped on the a priori orbit, cut
    // to the fit window
    let mut channels: Vec<Channel> = Vec::new();
    for (i, (d, rows)) in job.doppler.iter().zip(&all).enumerate() {
        let (ramp, tx, turnaround, coherent) = up.as_ref().expect("Doppler has an uplink");
        let name = || match &d.file {
            Some(file) => format!("doppler input {i} ({})", file.display()),
            None => format!("doppler input {i}"),
        };
        let rx = ctx.observer(&d.station)?;
        let link = if two_way(d) {
            Link::TwoWay { uplink: ramp, turnaround: *turnaround }
        } else {
            Link::ThreeWay { tx, uplink: ramp, turnaround: *turnaround }
        };
        let first = residuals(&ctx, &rx, &apriori, &link, *coherent, rows)?;
        ensure!(first.iter().any(|r| r.is_finite()), "{}: no row inside the coherent arc of the uplink", name());
        let used = clip(&rows.iter().map(|o| hours(o.t)).collect::<Vec<_>>(), &first, d.clip_hz);
        let before = data.len();
        data.extend(used.iter().map(|&j| rows[j]).filter(|o| inside(fit[i], o.t)));
        ensure!(data.len() > before, "{}: no row left to fit after the coherent arc, the clip and fit_utc", name());
        let file = d.file.as_ref().and_then(|f| f.file_name()).unwrap_or_default().to_string_lossy().into();
        let info = Info {
            kind: "doppler",
            name: d.station.clone(),
            source: file,
            link: if two_way(d) { "two-way" } else { "three-way" },
            read: rows.len(),
            selected: used.len(),
            unit: "mHz",
            to_unit: 1e3,
            sigma: d.sigma_hz,
        };
        inputs.insert(i, info);
        channels.push(Channel { model: Model::Doppler { rx, link }, sigma: d.sigma_hz, offset: Some(i) });
    }
    for d in &job.delays {
        let [a, b] = [0, 1].map(|j| ctx.observer(&d.stations[j]));
        channels.push(Channel { model: Model::Delay { a: a?, b: b? }, sigma: d.sigma_s * C, offset: None });
    }
    for (i, d) in job.sky_offsets.iter().enumerate() {
        let reference = orbit(d.reference.as_ref().unwrap_or(&job.spacecraft)).context("sky_offsets: reference")?;
        let north = matches!(d.component, Component::Dec);
        channels.push(Channel { model: Model::Sky { reference, north }, sigma: d.sigma_mas, offset: Some(kd + i) });
    }
    // the filter takes the observations as they arrived
    data.extend(vlbi);
    data.sort_by(|a, b| a.t.partial_cmp(&b.t).expect("epochs compare"));
    let noise: Vec<f64> = data.iter().map(|o| channels[o.input].sigma).collect();

    // the arc must hold every fitted row, from where its signal left the spacecraft to its
    // reception (where doppio's light-time iteration starts): said here, with the number to change
    let tdb = |o: &Obs| ctx.ephemeris().tdb(o.t.to_tt());
    let (first, last) = (&data[0], &data[data.len() - 1]);
    let reach = tdb(last) - epoch + 0.5 * last.count.unwrap_or(0.0);
    ensure!(
        reach <= job.arc_s,
        "arc_s: the last fitted row is received at {}, {reach:.0} s after the epoch: the arc must reach it",
        tdb(last)
    );
    if let Model::Doppler { rx, link } = &channels[first.input].model {
        let down = ctx.doppler(rx, &apriori, link, first.t, first.count)?.downlink.light_time;
        let left = tdb(first) - 0.5 * first.count.unwrap_or(0.0) - down;
        ensure!(
            left - epoch >= 0.0,
            "epoch_tdb: the first fitted signal left the spacecraft at {left}: the epoch must not be later"
        );
    }

    // the a priori state: the spacecraft's orbit at the epoch, relative to the centre as that orbit's
    // own ephemeris has it (an orbit kernel centred on the planet then gives its own numbers back,
    // whatever kernel the dynamics take the planet from)
    let centre =
        if forces.center == Body::SSB { State::default() } else { ctx.ephemeris().state(forces.center, epoch)? };
    let x0 = worldline.state(epoch)? - centre;
    // the offsets of the Doppler inputs, then of the sky offsets, then the SRP scale and the state
    let k = kd + ks;
    let mut prior = vec![0.0; k];
    prior.extend([1.0, x0.pos.x, x0.pos.y, x0.pos.z, x0.vel.x, x0.vel.y, x0.vel.z]);
    let mut sigma = vec![s.offset_hz; kd];
    sigma.extend(job.sky_offsets.iter().map(|d| d.offset_sigma_mas));
    sigma.extend([
        s.srp_scale,
        s.position_m,
        s.position_m,
        s.position_m,
        s.velocity_m_s,
        s.velocity_m_s,
        s.velocity_m_s,
    ]);

    let linearise = |p: &[f64]| -> doppio_core::Result<Linearised> {
        let x = State { pos: Vec3::new(p[k + 1], p[k + 2], p[k + 3]), vel: Vec3::new(p[k + 4], p[k + 5], p[k + 6]) };
        let arc = Arc::new(propagate(&forces, epoch, x, p[k], (0.0, job.arc_s), opts)?);
        let target = Target::body("tibro", arc.clone());
        let one = |o: &Obs| -> doppio_core::Result<(f64, Vec<f64>)> {
            let channel = &channels[o.input];
            let constant = channel.offset.map_or(0.0, |j| p[j]);
            // the computed value, tibro's row for its partial, and what scales that partial
            let (computed, row, scale) = match &channel.model {
                Model::Doppler { rx, link } => {
                    let (ramp, tx, turnaround, _) = up.as_ref().expect("Doppler has an uplink");
                    let d = ctx.doppler(rx, &target, link, o.t, o.count)?;
                    let row = doppler_between(&ctx.terrestrial(tx), &ctx.terrestrial(rx), &arc, o.t.to_tt())?;
                    // tibro's partial is of the ratio, at its reference downlink frequency: scale it to the
                    // carrier that was transmitted and turned around (no term for the slope of a ramp)
                    let scale = *turnaround * ramp.freq(d.utc_tx.expect("two- or three-way"))? / F_DOWN;
                    (d.frequency + constant, row, scale)
                }
                Model::Delay { a, b } => {
                    let row = delay_between(&ctx.terrestrial(a), &ctx.terrestrial(b), &arc, o.t.to_tt())?;
                    (row.computed, row, 1.0)
                }
                Model::Sky { reference, north } => {
                    let row = sky(&**ctx.ephemeris(), &**reference, &arc, tdb(o))?[usize::from(*north)];
                    (row.computed + constant, row, 1.0)
                }
            };
            let at = arc.point(row.t_sc)?;
            let to = |column: &dyn Fn(usize) -> f64| scale * (0..6).map(|i| row.d_state[i] * column(i)).sum::<f64>();
            let mut h = vec![0.0; k];
            if let Some(j) = channel.offset {
                h[j] = 1.0;
            }
            h.push(to(&|i| at.srp[i]));
            h.extend((0..6).map(|j| to(&|i| at.phi[i][j])));
            Ok((o.f - computed, h))
        };
        let (residual, partials) =
            data.par_iter().map(one).collect::<doppio_core::Result<Vec<_>>>()?.into_iter().unzip();
        Ok(Linearised { at: p.to_vec(), trajectory: arc, residual, partials, noise: noise.clone() })
    };
    let solved = batch(linearise, &prior, &sigma)?;
    let after = linearise(&solved.p)?;
    let hours = data.iter().map(|o| hours(o.t)).collect();
    Ok(Fitted { data, hours, prior, sigma, solved, post: after.residual, arc: after.trajectory, inputs, doppler: kd })
}

impl Fitted {
    /// The solution: the scenario, the one estimate with the history of the filter, the verdict.
    pub fn report(&self, job: &Job) -> Result<Report> {
        let (kd, n, arc, solved) = (self.doppler, self.prior.len(), &self.arc, &self.solved);
        let k = n - 7;
        let (epoch, eph) = (arc.epoch, &arc.forces.eph);
        // the sky of the geocentre where the job wants it (the end of the arc, as in the simulation)
        let map = job.map_s.unwrap_or(job.arc_s);
        let at = epoch + map;
        let geo = arc.state(at)?.pos - eph.state(Body::EARTH, at)?.pos;
        let (east, north, los) = sky_basis(geo);
        let g = sim::to_sky(&arc.point(at)?, [east, north, los], k);
        let seconds = |o: &Obs| o.t.to_tt() - eph.tt(epoch);
        let doppler = |o: &Obs| self.inputs[o.input].kind == "doppler";

        // the filter over the last linearisation: a frame every so many rows, and at every VLBI row
        let lin = &solved.last;
        let identity: Mat = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        let mut frames = vec![sim::frame(0.0, "prior", (0, 0), sim::sky(&g, &self.sigma, &identity, None))];
        let (every, mut count) = (self.data.len().div_ceil(240), (0, 0));
        let (r, z) = sequential(lin, &self.prior, &self.sigma, |i, r, z| {
            let o = &self.data[i];
            if doppler(o) {
                count.0 += 1;
            } else {
                count.1 += 1;
            }
            if (i + 1) % every == 0 || i + 1 == self.data.len() || !doppler(o) {
                // where the estimate so far is from the a priori
                let step = crate::linalg::solve_upper(r, z);
                let moved: Vec<f64> = (0..n).map(|j| lin.at[j] + self.sigma[j] * step[j] - self.prior[j]).collect();
                let sky = sim::sky(&g, &self.sigma, r, Some(&moved));
                frames.push(sim::frame(seconds(o), if doppler(o) { "doppler" } else { "vlbi" }, count, sky));
            }
        });

        // offsets in mHz and in mas, then the units of the simulation
        let unit = |i: usize| {
            if i < kd {
                1e3
            } else if i < k {
                1.0
            } else {
                sim::display_unit(k, i)
            }
        };
        let offsets =
            self.inputs.iter().filter(|i| i.kind != "delay").map(|i| format!("offset {} [{}]", i.name, i.unit));
        let state = ["SRP scale", "x [km]", "y [km]", "z [km]", "vx [m/s]", "vy [m/s]", "vz [m/s]"].map(String::from);
        let params: Vec<String> = offsets.chain(state).collect();
        let cov = solved.covariance(&self.sigma);
        let scale = |v: &[f64]| -> Vec<f64> { v.iter().enumerate().map(|(i, x)| x * unit(i)).collect() };
        let residuals: Vec<Residual> = (self.data.iter().zip(&solved.pre).zip(&self.post))
            .map(|((o, pre), post)| {
                let input = &self.inputs[o.input];
                Residual {
                    t_hours: sim::round(seconds(o) / 3600.0, 5),
                    kind: match input.kind {
                        "delay" => "vlbi",
                        kind => kind,
                    }
                    .into(),
                    station: input.name.clone(),
                    pre: sim::round(pre * input.to_unit, 4),
                    post: sim::round(post * input.to_unit, 4),
                    sigma: sim::round(input.sigma * input.to_unit, 4),
                }
            })
            .collect();

        let inputs: Vec<report::Input> = (self.inputs.iter().enumerate())
            .map(|(i, d)| {
                let of = |res: &[f64]| -> (f64, f64, usize) {
                    let mine: Vec<f64> =
                        (self.data.iter().zip(res)).filter(|(o, _)| o.input == i).map(|(_, r)| *r).collect();
                    let n = mine.len() as f64;
                    (
                        mine.iter().sum::<f64>() / n * d.to_unit,
                        (mine.iter().map(|r| r * r).sum::<f64>() / n).sqrt() * d.to_unit,
                        mine.len(),
                    )
                };
                let ((pre_mean, pre_rms, fitted), (post_mean, post_rms, _)) = (of(&solved.pre), of(&self.post));
                report::Input {
                    kind: d.kind.into(),
                    name: d.name.clone(),
                    source: d.source.clone(),
                    link: d.link.into(),
                    read: d.read,
                    selected: d.selected,
                    fitted,
                    unit: d.unit.into(),
                    sigma: d.sigma * d.to_unit,
                    pre_mean,
                    pre_rms,
                    post_mean,
                    post_rms,
                    post_rms_over_sigma: post_rms / (d.sigma * d.to_unit),
                }
            })
            .collect();
        // NaN fails too
        let pass = inputs.iter().all(|i| i.post_rms_over_sigma <= job.limit);

        let of = |kind: &'static str| inputs.iter().filter(move |i| i.kind == kind);
        let rows = |kind: &'static str| of(kind).map(|i| i.fitted).sum::<usize>();
        let mut stations: Vec<String> = Vec::new();
        for entry in of("doppler")
            .map(|i| format!("{} ({} Doppler)", i.name, i.link))
            .chain(job.delays.iter().flat_map(|d| d.stations.iter().map(|s| format!("{s} (VLBI)"))))
        {
            if !stations.contains(&entry) {
                stations.push(entry);
            }
        }
        let mut what = Vec::new();
        if kd > 0 {
            let at: Vec<&str> = of("doppler").map(|i| i.name.as_str()).collect();
            what.push(format!("{} Doppler points at {}", rows("doppler"), at.join(" and ")));
        }
        what.extend(
            [("delay", "delays"), ("sky", "sky offsets")]
                .iter()
                .filter(|(k, _)| rows(k) > 0)
                .map(|(k, w)| format!("{} {w}", rows(k))),
        );
        let first: Vec<f64> = self.data.iter().filter(|o| o.input == 0 && doppler(o)).map(seconds).collect();
        let spacing: Vec<f64> = first.windows(2).map(|w| w[1] - w[0]).collect();
        let delays: Vec<f64> = of("delay").map(|i| i.sigma).collect();
        let scenario = ScenarioInfo {
            name: if job.name.is_empty() { "fit".into() } else { job.name.clone() },
            title: format!("{}: {}", job.spacecraft, what.join(", ")),
            target: job.spacecraft.clone(),
            epoch: sim::iso(epoch),
            arc_hours: job.arc_s / 3600.0,
            map_hours: map / 3600.0,
            range_au: sim::round(geo.norm() / AU, 4),
            declination_deg: sim::round(geo.to_lon_lat().1.to_degrees(), 2),
            doppler_sigma_mhz: of("doppler").next().map_or(0.0, |i| i.sigma),
            doppler_step_s: if spacing.is_empty() { 0.0 } else { sim::round(median(&spacing), 3) },
            doppler_bias_mhz: job.prior_sigma.offset_hz * 1e3,
            vlbi_sigma_ps: if delays.is_empty() { 0.0 } else { delays.iter().sum::<f64>() / delays.len() as f64 },
            vlbi_point_mas: [0.0; 2],
            prior_pos_km: job.prior_sigma.position_m / 1e3,
            prior_vel_m_s: job.prior_sigma.velocity_m_s,
            stations,
            seed: None,
        };
        let (name, label) = match (kd > 0, k > kd || !job.delays.is_empty()) {
            (true, false) => ("doppler", "Doppler"),
            (true, true) => ("doppler+vlbi", "Doppler + VLBI"),
            (false, _) => ("vlbi", "VLBI"),
        };
        let estimate = Estimate {
            name: name.into(),
            label: label.into(),
            params,
            truth: vec![],
            prior: scale(&self.prior),
            estimate: scale(&solved.p),
            sigma: (0..n).map(|i| cov[i][i].sqrt() * unit(i)).collect(),
            covariance: (0..n).map(|i| (0..n).map(|j| cov[i][j] * unit(i) * unit(j)).collect()).collect(),
            iterations: solved.iterations,
            batch_vs_sequential: sim::batch_vs_filter(&r, &z, solved),
            frames,
            stats: sim::residual_stats(&residuals),
            residuals,
        };
        Ok(Report {
            schema: SCHEMA,
            tibro: env!("CARGO_PKG_VERSION").into(),
            scenario,
            solutions: vec![estimate],
            verdict: Some(Verdict { pass, limit: job.limit, inputs }),
        })
    }
}

/// Fit what a job describes: its solution, verdict included (a fit that fails its verdict is
/// returned, with `pass` false; an error is a job that could not be fitted at all).
pub fn fit(job: &Job) -> Result<Report> {
    solve(job)?.report(job)
}

/// What `tibro fit` prints of a solution.
fn summary(job: &Job, report: &Report) -> String {
    let (s, sol, verdict) =
        (&report.scenario, &report.solutions[0], report.verdict.as_ref().expect("a fit has a verdict"));
    let k = sol.params.len() - 7;
    let mut text = String::new();
    let mut say = |line: String| writeln!(text, "{line}").expect("a string takes text");
    say(format!("{}, from {} TDB over {:.2} h", s.title, s.epoch, s.arc_hours));
    for (i, d) in verdict.inputs.iter().enumerate() {
        let from = match (d.kind.as_str(), d.source.as_str()) {
            ("doppler", "") => format!("Doppler at {}, {}, from the job", d.name, d.link),
            ("doppler", file) => format!("{file} at {}, {}", d.name, d.link),
            ("delay", _) => format!("delays of {}", d.name),
            _ => format!("sky offsets in {}", d.name),
        };
        let clipped = if d.kind == "doppler" {
            format!("{} after the coherent arc and the clip, ", d.selected)
        } else {
            String::new()
        };
        say(format!(
            "  input {i}: {from}: {} rows read, {clipped}{} fitted at {} {}",
            d.read,
            d.fitted,
            crate::screen::sig3(d.sigma),
            d.unit
        ));
    }
    say(format!(
        "  {} observations, {} iterations; batch against the sequential filter {:.1e} sigma",
        verdict.inputs.iter().map(|d| d.fitted).sum::<usize>(),
        sol.iterations,
        sol.batch_vs_sequential
    ));
    // the offsets come first among the parameters, in the order of the inputs that have one
    let mut offset = 0;
    for (i, d) in verdict.inputs.iter().enumerate() {
        let constant = if d.kind == "delay" {
            String::new()
        } else {
            offset += 1;
            format!("; offset {:+.3} +- {:.3} {}", sol.estimate[offset - 1], sol.sigma[offset - 1], d.unit)
        };
        say(format!(
            "  input {i}, {}: observed minus computed before the fit {:+.3} {} in the mean, rms {:.3}; after it {:+.3}, \
             rms {:.3} = {:.2} sigma{constant}",
            d.name, d.pre_mean, d.unit, d.pre_rms, d.post_mean, d.post_rms, d.post_rms_over_sigma
        ));
    }
    let doppler: Vec<&report::Input> = verdict.inputs.iter().filter(|d| d.kind == "doppler").collect();
    for i in 1..doppler.len() {
        let c = &sol.covariance;
        say(format!(
            "  offset of {} minus that of {}: {:+.3} +- {:.3} mHz",
            doppler[i].name,
            doppler[0].name,
            sol.estimate[i] - sol.estimate[0],
            (c[i][i] + c[0][0] - 2.0 * c[i][0]).sqrt()
        ));
    }
    // (the file has the state in km and m/s)
    let moved = |range: std::ops::Range<usize>| -> f64 {
        range.map(|i| (sol.estimate[k + i] - sol.prior[k + i]).powi(2)).sum::<f64>().sqrt()
    };
    say(format!(
        "  Cr A/m {:.4} +- {:.4} m2/kg; the state at the epoch moved by {:.1} m and {:.2} mm/s from the a priori",
        job.cr_am_m2_kg * sol.estimate[k],
        job.cr_am_m2_kg * sol.sigma[k],
        moved(1..4) * 1e3,
        moved(4..7) * 1e3
    ));
    let (first, last) = (&sol.frames[0], sol.frames.last().expect("a solution has frames"));
    // the a priori sigma along the major axis of the ellipse the data leave
    let turn = (last.ellipse.pa_deg - first.ellipse.pa_deg).to_radians();
    let before = (first.ellipse.a_km * turn.cos()).hypot(first.ellipse.b_km * turn.sin());
    let sig3 = crate::screen::sig3;
    say(format!(
        "  {} h after the epoch, 1 sigma: sky ellipse {} x {} km at PA {:.1} deg, line of sight {} km; along the major \
         axis the a priori had {} km, and the data leave {:.2} of it",
        crate::screen::sig3(s.map_hours),
        sig3(last.ellipse.a_km),
        sig3(last.ellipse.b_km),
        last.ellipse.pa_deg,
        sig3(last.sigma_pos_km[2]),
        sig3(before),
        last.ellipse.a_km / before
    ));
    say("  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.".into());
    match verdict
        .inputs
        .iter()
        .enumerate()
        .find(|(_, d)| d.post_rms_over_sigma > verdict.limit || d.post_rms_over_sigma.is_nan())
    {
        None => {
            say(format!("  verdict: a fit (the post-fit rms of every input is within {} of its sigma)", verdict.limit))
        }
        Some((i, d)) => say(format!(
            "  verdict: NOT A FIT. The post-fit rms of input {i} ({}) is {:.2} of its sigma, the limit is {}: the model \
             does not explain these data, and the estimate and its sigmas mean nothing.",
            d.name, d.post_rms_over_sigma, verdict.limit
        )),
    }
    text
}

/// `tibro fit`: reads the job (`-`: standard input), fits, says what it found and writes the
/// solution (`-`: to standard output, and what it found goes to standard error). False if the fit
/// failed its own verdict; an error if there was nothing to judge. With `check` the job is read
/// and nothing more.
pub fn run(job_path: &Path, out: Option<&Path>, check: bool) -> Result<bool> {
    let job = if job_path == Path::new("-") {
        Job::from_json(&std::io::read_to_string(std::io::stdin()).context("cannot read the job from standard input")?)?
    } else {
        Job::load(job_path)?
    };
    if check {
        println!(
            "a fit job: {} Doppler inputs, {} of delays, {} of sky offsets",
            job.doppler.len(),
            job.delays.len(),
            job.sky_offsets.len()
        );
        return Ok(true);
    }
    let report = fit(&job)?;
    let (text, json) = (summary(&job, &report), serde_json::to_string(&report)?);
    if out == Some(Path::new("-")) {
        eprint!("{text}");
        println!("{json}");
    } else {
        let path =
            out.map_or_else(|| Path::new("out").join(format!("{}.json", report.scenario.name)), Path::to_path_buf);
        if let Some(folder) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(folder).with_context(|| format!("cannot create {}", folder.display()))?;
        }
        std::fs::write(&path, json).with_context(|| format!("cannot write {}", path.display()))?;
        print!("{text}");
        println!("wrote {}", path.display());
    }
    Ok(report.verdict.is_some_and(|v| v.pass))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Doppler and delays through `fit` with a known truth. The observations are made here, with
    /// calls of doppio and of the propagator that are this test's own, on an orbit drawn from the a
    /// priori of the job: the estimate must come back to it within its formal covariance, and the
    /// residuals must come down to their noise. The geometry is the Mars Express pass of
    /// `examples/`; it needs the kernels that `tibro fit examples/gr035-ht.json` fetches.
    #[test]
    fn a_known_truth_comes_back_from_doppler_and_delays() {
        let esa = "esa/MARS-EXPRESS";
        let kernels = ["kernels/de440s.bsp", "kernels/mar099s.bsp", &format!("{esa}/mk/MEX_OPS.TM")];
        if !Store::open().is_ok_and(|store| kernels.iter().all(|k| store.root().join(k).exists())) {
            println!("SKIP: the kernels of the examples are not in the data store");
            return;
        }
        let doppio = serde_json::json!({"spacecraft": [{"name": "mex", "mission": "mex"}]});
        let at = |minutes: u32| format!("2013-12-29T{:02}:{:02}:00", minutes / 60, minutes % 60);
        let time = |minutes: u32| utc(&at(minutes), "a time").unwrap();
        let ctx = Context::new(Config::from_json(&doppio.to_string()).unwrap(), time(220), time(430)).unwrap();
        let epoch: Epoch<Tdb> = Epoch::parse("2013-12-29T03:36:00").unwrap();
        let forces = mars20(&Arc::new(mars_pool(&Store::open().unwrap(), mars::GM).unwrap()), mars::GM, 0.035);
        let Target::Body { worldline, .. } = ctx.target("mex").unwrap() else { panic!("an orbit") };
        let x0 = worldline.state(epoch).unwrap() - ctx.ephemeris().state(Body::MARS, epoch).unwrap();

        // the truth: every parameter one draw from its a priori
        let prior_sigma = [3e-3, 0.3, 200.0, 200.0, 200.0, 0.02, 0.02, 0.02];
        let mut rng = sim::Rng(1);
        let draw: Vec<f64> = prior_sigma.iter().map(|s| s * rng.normal()).collect();
        let x = State {
            pos: x0.pos + Vec3::new(draw[2], draw[3], draw[4]),
            vel: x0.vel + Vec3::new(draw[5], draw[6], draw[7]),
        };
        let opts = PropOptions { node_step: 5.0, rtol: 1e-13 };
        let arc = Arc::new(propagate(&forces, epoch, x, 1.0 + draw[1], (0.0, 12_960.0), opts).unwrap());
        let target = Target::body("truth", arc.clone());

        // two-way Doppler at DSS-63 in 60-s counts on a constant carrier, 2 mHz of noise and an offset;
        // the delays of two baselines every 20 minutes, 5 ps of noise (40 m on the sky at Mars)
        let (ramp, dss) = (Ramp::constant(7.166e9), ctx.observer("DSS63").unwrap());
        let link = Link::TwoWay { uplink: &ramp, turnaround: 880.0 / 749.0 };
        let minutes: Vec<u32> = (230..420).collect();
        let hz: Vec<f64> = (minutes.iter())
            .map(|&m| {
                ctx.doppler(&dss, &target, &link, time(m), Some(60.0)).unwrap().frequency
                    + draw[0]
                    + 2e-3 * rng.normal()
            })
            .collect();
        let epochs: Vec<u32> = (0..9).map(|k| 235 + 20 * k).collect();
        let baseline = |a: &str, b: &str, rng: &mut sim::Rng| -> serde_json::Value {
            let (first, second) = (ctx.observer(a).unwrap(), ctx.observer(b).unwrap());
            let delay_s: Vec<f64> = (epochs.iter())
                .map(|&m| {
                    let row = delay_between(&ctx.terrestrial(&first), &ctx.terrestrial(&second), &arc, time(m).to_tt());
                    row.unwrap().computed / C + 5e-12 * rng.normal()
                })
                .collect();
            let utc: Vec<String> = epochs.iter().map(|&m| at(m)).collect();
            serde_json::json!({"stations": [a, b], "utc": utc, "delay_s": delay_s, "sigma_s": 5e-12})
        };
        let delays = [baseline("YEBES40M", "HART15M", &mut rng), baseline("YEBES40M", "ZELENCHK", &mut rng)];
        let job: Job = serde_json::from_value(serde_json::json!({
            "spacecraft": "mex", "doppio": doppio, "epoch_tdb": "2013-12-29T03:36:00", "arc_s": 12_960.0,
            "dynamics": "mars20", "cr_am_m2_kg": 0.035,
            "prior_sigma": {"offset_hz": 3e-3, "srp_scale": 0.3, "position_m": 200.0, "velocity_m_s": 0.02},
            "uplink": {"station": "DSS63", "constant_hz": 7.166e9},
            "doppler": [{"station": "DSS63", "sigma_hz": 2e-3, "utc": minutes.iter().map(|&m| at(m)).collect::<Vec<_>>(),
                         "hz": hz, "count_s": 60.0, "clip_hz": 50.0}],
            "delays": delays,
        }))
        .unwrap();
        let fitted = solve(&job).unwrap();
        let solution = fitted.report(&job).unwrap();
        let verdict = solution.verdict.as_ref().unwrap();
        // nothing was clipped, the a priori orbit did not fit, the fitted one does
        assert_eq!(
            verdict.inputs.iter().map(|i| (i.selected, i.fitted)).collect::<Vec<_>>(),
            [(190, 190), (9, 9), (9, 9)]
        );
        for input in &verdict.inputs {
            assert!(input.pre_rms > 3.0 * input.sigma, "{} before the fit: {input:?}", input.name);
            assert!((0.7..1.3).contains(&input.post_rms_over_sigma), "{} after the fit: {input:?}", input.name);
        }
        assert!(verdict.pass && solution.solutions[0].label == "Doppler + VLBI");
        // (the solution has the delays in ps and the Doppler in mHz)
        let units: Vec<(&str, f64)> =
            verdict.inputs.iter().map(|i| (i.unit.as_str(), (i.sigma * 1e6).round() / 1e6)).collect();
        assert_eq!(units, [("mHz", 2.0), ("ps", 5.0), ("ps", 5.0)]);
        // the squared error in units of the formal covariance: chi-square with 8 degrees of freedom
        // if the estimator is consistent (99.99% of it lies below 31.8)
        let truth: Vec<f64> = fitted.prior.iter().zip(&draw).map(|(p, d)| p + d).collect();
        let (n, p, r) = (truth.len(), &fitted.solved.p, &fitted.solved.r);
        let error: f64 =
            (0..n).map(|i| (i..n).map(|j| r[i][j] * (p[j] - truth[j]) / fitted.sigma[j]).sum::<f64>().powi(2)).sum();
        assert!(error < 31.8, "squared error {error} in units of the formal covariance");
        // and the data did the work: the position is known far better than the a priori had it
        let sigma = &solution.solutions[0].sigma;
        assert!(sigma[2..5].iter().all(|s| *s < 0.1 * 0.2), "position sigma {:?} km", &sigma[2..5]);
        println!("squared error {error:.2} for 8; position sigma {:?} km", &sigma[2..5]);
        for i in &verdict.inputs {
            println!("{}: rms {:.4} {} before the fit, {:.4} after", i.name, i.pre_rms, i.unit, i.post_rms);
        }
    }

    #[test]
    fn statistics_of_a_line() {
        let x: Vec<f64> = (0..11).map(f64::from).collect();
        let y: Vec<f64> = x.iter().map(|x| 2.0 + 3.0 * x).collect();
        let [mean, sd, trend] = stats(&x, &y);
        // the population sd of 0..=10 is sqrt(10), times the slope
        assert!((mean - 17.0).abs() < 1e-12 && (sd - 3.0 * 10f64.sqrt()).abs() < 1e-12 && (trend - 3.0).abs() < 1e-12);
        assert_eq!((median(&[3.0, 1.0, 2.0]), median(&[4.0, 1.0, 2.0, 3.0])), (2.0, 2.5));
    }
}
