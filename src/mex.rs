//! The Mars Express appendix: one real tracking pass through tibro and doppio's Doppler pipeline.
//!
//! Experiment GR035 of 2013-12-29 (Duev et al. 2016, A&A 593, A34): two-way X-band Doppler of Mars
//! Express at DSS-63, 1-s counts of the DSN Orbit Data File, 3.6 h around apocentre. A Phobos
//! fly-by (closest at 07:10:05 TDB, received 07:20:32 UTC) is at the end of the pass. Three steps,
//! each a gate for the next:
//!
//! * (a1) the propagator against the precise orbit of the Royal Observatory of Belgium (ROB), from
//!   its own state, only the SRP scale adjusted;
//! * (a2) observed minus computed through `doppio::Context::doppler` for the ESOC operational
//!   orbit, for the ROB orbit (doppio's published numbers: the proof of this harness) and for the
//!   propagation of (a1);
//! * (b) a fit of the pass before the fly-by, the ESOC orbit as a priori: a job for [`crate::fit`],
//!   the same one as `examples/gr035-odf.json`.
//!
//! Every input is public and none is bundled but the gravity field: the Orbit Data File comes by
//! `--odf`, the rest from doppio's data store. A missing one ends the command with an error that
//! names it and its source.

use std::path::Path;
use std::sync::Arc;

use anyhow::{Result, ensure};
use doppio::doppio_io::{Odf, odf};
use doppio::{Config, Context, Link, SpacecraftConfig, StationOverride, Target};
use doppio_core::{Body, Epoch, Error, Ramp, Tdb, Utc, Vec3, Worldline};
use doppio_data::{Kind, Resource, Store};
use doppio_ephem::Kernels;
use doppio_model::uvw::sky_basis;
use serde_json::{Value, json};

use crate::fit::{self, Obs, clip, minutes, stats};
use crate::linalg::solve_transposed;
use crate::prop::{PropOptions, Trajectory, propagate};
use crate::{mars, sim};

const ODF_URL: &str = "https://pds-geosciences.wustl.edu/mex/mex-m-mrs-1_2_3-ext4-v1/mexmrs_3648/data/level1a/\
                       closed_loop/dsn/odf/m00odf0l1a_odf_133630350_00.dat";
/// The orbit kernels on the ESA SPICE Service, and where doppio's store keeps that service's files.
const ESA_URL: &str = "https://spiftp.esac.esa.int/data/SPICE/MARS-EXPRESS/kernels/spk";
const ESA_DIR: &str = "esa/MARS-EXPRESS/spk";
const ROB: &str = "MEX_ROB_130101_131231_001.BSP";
const ESOC: &str = "ORMM_T19_131201000000_01033.BSP";

/// GM of Mars [m^3/s^2] that the ROB orbit behaves as if it had been computed with. A preset, the
/// GM of the Mars system of DE430 and DE431 (`BODY4_GM` of NAIF's `gm_de431.tpc`): no command here
/// fits it, and a fit to that orbit made outside this program agrees with it. The kernel does not
/// state it. With the GM of the field (`mars::GM`) the propagation leaves ROB by 0.3 m instead of
/// 0.1 m, and by 0.2 mHz in the mean.
pub const GM_ROB: f64 = 4.282_837_521_4e13;
/// `C_r A/m` [m^2/kg] that the SRP scale multiplies: about 14 m^2 of arrays, bus and antenna on
/// about 660 kg would be 0.028 with `C_r` = 1.3; the ROB orbit wants 0.035.
const CR_AM: f64 = 0.035;
const TURNAROUND: f64 = 880.0 / 749.0;
/// The span doppio's verification builds its context for (it decides which media files are read),
/// and the coherent uplink arc of DSS-63 pass 1 by transmit time, both UTC.
const SPAN: (&str, &str) = ("2013-12-28T17:40:00", "2013-12-29T12:00:00");
const PASS: (&str, &str) = ("2013-12-29T03:25:03", "2013-12-29T07:01:50");
/// Reception before this is before the fly-by; the fit stops earlier still.
const FLYBY: &str = "2013-12-29T07:19:30";
const FIT_END: &str = "2013-12-29T07:10:00";
/// DSS-63 in ITRF2020 at 2013-12-29 [m] and [m/yr]: the coordinates doppio's verification of this
/// experiment adopts for the station (DSN 810-005, tied locally to ITRF2020; its
/// `docs/verification/gr035_uplink_stations.json`).
const DSS63: ([f64; 3], [f64; 3]) = ([4849092.4280, -360180.1637, 4115109.3650], [-0.00877, 0.01940, 0.01343]);
/// What doppio reports for this pass with the ROB orbit (`docs/verification/gr035_doppler.json`):
/// mean and sd of O-C [Hz], number of observations.
const DOPPIO_ROB: (f64, f64, usize) = (1.0512e-3, 3.3586e-3, 12909);

/// The propagated arc [s] from 03:36:00 TDB, to 07:26:00 and for the fit to 07:12:00: the signal
/// leaves the spacecraft 695 s before it is received, but doppio's light-time iteration starts
/// with the spacecraft at the reception epoch, so the arc reaches to the last reception.
const ARC: f64 = 13_800.0;
const FIT_ARC: f64 = 12_960.0;
/// Spacing of the ROB nodes [s] (a grid from midnight TDB).
const NODE: f64 = 20.0;
// 5-s nodes hold the cubic interpolation of the velocity to 1e-6 m/s through the fly-by (20 s
// would leave 3e-5 m/s, 2 mHz), and every ROB node is one of them
const OPTS: PropOptions = PropOptions { node_step: 5.0, rtol: 1e-13 };

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).expect("literal epoch")
}
fn start() -> Epoch<Tdb> {
    Epoch::from_ymd_hms(2013, 12, 29, 3, 36, 0.0)
}
fn esa(file: &str) -> Resource {
    Resource::new(format!("{ESA_URL}/{file}"), format!("{ESA_DIR}/{file}"), Kind::Daf)
}
fn mhz(x: f64) -> f64 {
    x * 1e3
}

/// DE440s, the Mars centre and the moons of mar099s, the ROB orbit, and `gm` for Mars itself.
fn kernel_pool(store: &Store, gm: f64) -> Result<Arc<Kernels>> {
    let mut k = fit::mars_pool(store, gm)?;
    k.load(sim::fetch(store, &esa(ROB), 50.7)?)?;
    Ok(Arc::new(k))
}

/// (a1) for one GM of Mars: from the ROB state at 03:36:00 TDB, the SRP scale fitted to the ROB
/// positions at their nodes through the trajectory's own sensitivity. Returns the trajectory and
/// what it is from ROB: largest distance [m], (radial, along, cross) at the end [m], `C_r A/m`.
fn replay(pool: &Arc<Kernels>, gm: f64) -> Result<(Arc<Trajectory>, f64, [f64; 3], f64)> {
    let (forces, epoch) = (fit::mars20(pool, gm, CR_AM), start());
    let x0 = pool.state(Body::MEX, Body::MARS, epoch)?;
    let mut scale = 1.0;
    // the positions are linear in the scale: the second pass is the answer
    for pass in 0..2 {
        let arc = propagate(&forces, epoch, x0, scale, (0.0, ARC), OPTS)?;
        let (mut worst, mut end, mut num, mut den) = (0.0f64, [0.0; 3], 0.0, 0.0);
        for k in 0..=(ARC / NODE) as usize {
            let t = epoch + k as f64 * NODE;
            let (rob, p) = (pool.state(Body::MEX, Body::MARS, t)?, arc.point(t)?);
            let d = p.rel.pos - rob.pos;
            let (radial, cross) = (rob.pos.unit(), rob.pos.cross(rob.vel).unit());
            end = [d.dot(radial), d.dot(cross.cross(radial)), d.dot(cross)];
            worst = worst.max(d.norm());
            let s = Vec3::new(p.srp[0], p.srp[1], p.srp[2]);
            num -= s.dot(d);
            den += s.norm2();
        }
        if pass == 1 {
            return Ok((Arc::new(arc), worst, end, CR_AM * scale));
        }
        scale += num / den;
    }
    unreachable!()
}

/// doppio's configuration of its verification of this experiment, with one orbit kernel of the store.
fn config(kernel: &str) -> Config {
    let mut c = Config::default();
    c.spacecraft.push(SpacecraftConfig {
        name: "mex".into(),
        id: Some(Body::MEX.0),
        kernels: vec![format!("{ESA_DIR}/{kernel}")],
        ..Default::default()
    });
    c.stations.overrides.push(StationOverride {
        name: "DSS63".into(),
        position: DSS63.0,
        velocity: DSS63.1.map(|v| v / (365.25 * 86_400.0)),
        epoch: "2013-12-29".into(),
    });
    c
}

/// Observed minus computed [Hz] at DSS-63 with the count means of doppio's pipeline (media, tides,
/// EOP and all); NaN for an observation transmitted outside the pass.
fn residuals(ctx: &Context, target: &Target, ramp: &Ramp, data: &[Obs]) -> Result<Vec<f64>> {
    let link = Link::TwoWay { uplink: ramp, turnaround: TURNAROUND };
    Ok(fit::residuals(ctx, &ctx.observer("DSS63")?, target, &link, (utc(PASS.0), utc(PASS.1)), data)?)
}

/// Hours since the start of doppio's span: its time axis for bins and trends.
fn hours(t: Epoch<Utc>) -> f64 {
    t.since(utc(SPAN.0)) / 3600.0
}

/// (b): the pass before the fly-by fitted from the ESOC state, as a job for [`crate::fit`].
/// Estimated: a Doppler offset, the SRP scale and the Mars-centred state at 03:36:00 TDB. `fitted`
/// is how many observations (a2) selected for it, `noise` their weight [Hz].
fn fit(odf_path: &Path, fitted: usize, noise: f64, pool: &Arc<Kernels>, esoc: &Kernels) -> Result<Value> {
    let (epoch, n) = (start(), 8);
    let orbit = |k: &Kernels, t: Epoch<Tdb>| k.state(Body::MEX, Body::MARS, t);
    // how far the two orbit solutions are from each other over the arc: what the a priori must cover
    let (mut apart, mut apart_v) = (0.0f64, 0.0f64);
    for k in 0..=(FIT_ARC / NODE) as usize {
        let (a, b) = (orbit(pool, epoch + k as f64 * NODE)?, orbit(esoc, epoch + k as f64 * NODE)?);
        (apart, apart_v) = (apart.max((a.pos - b.pos).norm()), apart_v.max((a.vel - b.vel).norm()));
    }
    // (a2) took everything received before 07:30 into its clip
    let early = "2013-12-28T00:00:00";
    let job: fit::Job = serde_json::from_value(json!({
        "spacecraft": "mex",
        "doppio": config(ESOC),
        "span_utc": [SPAN.0, SPAN.1],
        "epoch_tdb": "2013-12-29T03:36:00",
        "arc_s": FIT_ARC,
        "dynamics": "mars20",
        "cr_am_m2_kg": CR_AM,
        "prior_sigma": {"offset_hz": 5e-3, "srp_scale": 0.3, "position_m": 2e3, "velocity_m_s": 0.2},
        "uplink": {"station": "DSS63", "odf": odf_path, "dsn_station": 63, "coherent_tx_utc": [PASS.0, PASS.1]},
        "doppler": [{"format": "odf", "file": odf_path, "station": "DSS63", "dsn_station": 63, "sigma_hz": noise,
                     "clip_utc": [early, "2013-12-29T07:30:00"], "fit_utc": [early, FIT_END]}],
    }))?;
    let f = fit::solve(&job)?;
    ensure!(f.data.len() == fitted, "fit (b) selected {} observations where (a2) has {fitted}", f.data.len());
    let (data, x, pre, post, arc) = (&f.data, &f.hours, &f.solved.pre, &f.post, &f.arc);
    let (p, prior, sigma, r, iterations) = (&f.solved.p, &f.prior, &f.sigma, &f.solved.r, f.solved.iterations);
    // formal 1-sigma of a linear function of the parameters, `g` = its gradient times the a priori sigmas
    let formal = |g: &[f64]| solve_transposed(r, g).iter().map(|w| w * w).sum::<f64>().sqrt();
    let unit = |j: usize| (0..n).map(|i| if i == j { sigma[j] } else { 0.0 }).collect::<Vec<_>>();

    println!(
        "  {} observations at 1 s, none thinned, each weighted with {:.2} mHz (the sd of the ROB residuals); \
         {iterations} iterations",
        data.len(),
        mhz(noise)
    );
    println!(
        "  a priori: the ESOC state at 03:36:00 TDB with 2 km and 0.2 m/s per axis (ROB and ESOC are up to {:.2} km \
         and {:.3} m/s apart on this arc), SRP scale 1 +- 0.3 on Cr A/m = {CR_AM} m2/kg, offset 0 +- 5 mHz",
        apart / 1e3,
        apart_v
    );
    let mut series = serde_json::Map::new();
    // of the last (post-fit) residuals: sd at 1 s and of the 60-s means [mHz]
    let mut scatter = [0.0; 2];
    for (label, res) in [("pre-fit", pre), ("post-fit", post)] {
        let (at, mean) = minutes(x, res);
        let (one, sixty, count) = (mhz(stats(x, res)[1]), stats(&at, &mean).map(mhz), mean.len());
        scatter = [one, sixty[1]];
        println!(
            "  {label:8} O-C: 60-s means {:+.3} mHz, sd {:.3}, trend {:+.3} mHz/h ({count} of them); at 1 s sd \
             {one:.3} mHz",
            sixty[0], sixty[1], sixty[2]
        );
        series.insert(
            label.into(),
            json!({"mean_mhz": sixty[0], "sd_mhz": sixty[1], "trend_mhz_per_h": sixty[2], "sd_1s_mhz": one,
                   "hours_since_span_start": at, "o_minus_c_60s_mhz": mean.into_iter().map(mhz).collect::<Vec<_>>()}),
        );
    }
    println!(
        "  estimate: offset {:+.3} +- {:.3} mHz, Cr A/m {:.4} +- {:.4} m2/kg, state moved by {:.1} m and {:.2} mm/s \
         from ESOC",
        mhz(p[0]),
        mhz(formal(&unit(0))),
        CR_AM * p[1],
        CR_AM * formal(&unit(1)),
        (0..3).map(|i| (p[2 + i] - prior[2 + i]).powi(2)).sum::<f64>().sqrt(),
        (0..3).map(|i| (p[5 + i] - prior[5 + i]).powi(2)).sum::<f64>().sqrt() * 1e3
    );

    // the position at mid-arc on the sky of the geocentre
    let mid = epoch + 0.5 * FIT_ARC;
    let at = arc.point(mid)?;
    let axes = sky_basis(arc.state(mid)?.pos - pool.state(Body::EARTH, Body::SSB, mid)?.pos);
    let (to_esoc, to_rob) = (at.rel.pos - orbit(esoc, mid)?.pos, at.rel.pos - orbit(pool, mid)?.pos);
    // d(position along an axis)/d(parameter) times the a priori sigma: nothing for the offset, then
    // the SRP scale and the state
    let gradient = |axis: Vec3| -> Vec<f64> {
        let column = |j: usize| Vec3::new(at.phi[0][j], at.phi[1][j], at.phi[2][j]);
        let srp = sigma[1] * axis.dot(Vec3::new(at.srp[0], at.srp[1], at.srp[2]));
        [0.0, srp].into_iter().chain((0..6).map(|j| sigma[2 + j] * axis.dot(column(j)))).collect()
    };
    println!(
        "  position at mid-arc ({mid}), m:   estimate - ESOC  estimate - ROB  formal sigma  a priori sigma   ratio"
    );
    let mut sky = serde_json::Map::new();
    let mut line = |name: &str, axis: Vec3| -> f64 {
        let g = gradient(axis);
        let (after, before) = (formal(&g), g.iter().map(|v| v * v).sum::<f64>().sqrt());
        let (de, dr) = (to_esoc.dot(axis), to_rob.dot(axis));
        println!("    {name:30} {de:+18.1} {dr:+15.1} {after:13.1} {before:15.1} {:7.4}", after / before);
        sky.insert(
            name.into(),
            json!({"minus_esoc_m": de, "minus_rob_m": dr, "formal_sigma_m": after, "prior_sigma_m": before}),
        );
        after / before
    };
    line("east", axes.0);
    line("north", axes.1);
    let along = line("line of sight", axes.2);
    // the long axis of the formal error ellipse on the sky, from the covariance of east and north
    let w = [axes.0, axes.1].map(|axis| solve_transposed(r, &gradient(axis)));
    let cov = |i: usize, j: usize| w[i].iter().zip(&w[j]).map(|(a, b)| a * b).sum::<f64>();
    let angle = 0.5 * (2.0 * cov(0, 1)).atan2(cov(0, 0) - cov(1, 1));
    let long = axes.0 * angle.cos() + axes.1 * angle.sin();
    let across = line("long axis of the sky ellipse", long);
    let short = line("short axis of the sky ellipse", axes.1 * angle.cos() - axes.0 * angle.sin());
    // where the spacecraft is from Mars, on the sky: a turn of the orbit about the line of sight moves the
    // spacecraft at right angles to that
    let from_mars = (at.rel.pos - axes.2 * at.rel.pos.dot(axes.2)).unit();
    println!(
        "  One direction on the sky is hardly constrained by this arc: along the long axis of the error ellipse \
         (position angle {:.0} deg, {:.1} deg from the direction of Mars on the sky: the orbit turned about the line \
         of sight) the formal sigma is {across:.2} of the a priori one, against {along:.4} along the line of sight and \
         {short:.4} along the short axis, and the estimate is {:.2} km from the ROB orbit there (the ESOC a priori: \
         {:.2} km). The Doppler offset is not determined either: it keeps {:.3} of its a priori sigma.",
        (90.0 - angle.to_degrees()).rem_euclid(180.0),
        long.dot(from_mars).abs().acos().to_degrees(),
        to_rob.dot(long).abs() / 1e3,
        (to_rob - to_esoc).dot(long).abs() / 1e3,
        formal(&unit(0)) / sigma[0]
    );
    println!(
        "  The formal sigmas assume white noise at 1 s, which these data are not: the residuals of the fit are {:.2} \
         mHz at 1 s and their 60-s means scatter by {:.2} mHz, where white noise would leave {:.2}.",
        scatter[0],
        scatter[1],
        scatter[0] / 60f64.sqrt()
    );
    println!(
        "  Not an independent test: the ROB orbit was computed from closed-loop Doppler of Mars Express (EPSC2026-166 \
         says so), very probably with this pass among it. What is reproduced is doppio's own residuals, in (a2). \
         Orbit determination on this fly-by was done before and far more fully, from the closed-loop and the PRIDE \
         open-loop Doppler, with Tudat (EPSC2026-166); nothing here is compared with that work."
    );
    Ok(json!({"observations": data.len(), "noise_mhz": mhz(noise), "iterations": iterations, "residuals": series,
        "offset_mhz": mhz(p[0]), "offset_sigma_mhz": mhz(formal(&unit(0))), "cr_am_m2_per_kg": CR_AM * p[1],
        "cr_am_sigma_m2_per_kg": CR_AM * formal(&unit(1)), "state_m_m_per_s": p[2..].to_vec(),
        "rob_minus_esoc_max": {"m": apart, "m_per_s": apart_v}, "mid_arc": format!("{mid}"), "sky_at_mid_arc": sky}))
}

/// One row of the table of (a2): mean, sd and trend per hour [mHz] over the whole pass and before the fly-by.
fn row(label: &str, s: &[[f64; 3]; 2]) -> Value {
    let v = s.map(|part| part.map(mhz));
    println!(
        "  {label:36} {:+10.4} {:9.4} {:+9.3}   {:+10.4} {:9.4} {:+9.3}",
        v[0][0], v[0][1], v[0][2], v[1][0], v[1][1], v[1][2]
    );
    json!({"orbit": label, "whole_pass_mean_sd_trend_mhz": v[0], "before_flyby_mean_sd_trend_mhz": v[1]})
}

/// `tibro mex`: the three steps, or an error that names the input that is missing and where it is public.
pub fn run(odf_path: &Path, out: &Path) -> Result<()> {
    if !odf_path.exists() {
        let what = format!("the DSN Orbit Data File at {} (it is public: {ODF_URL})", odf_path.display());
        return Err(Error::Missing(what).into());
    }
    let odf = Odf::parse(&std::fs::read(odf_path)?)?;
    let ramp = odf.ramp(63).map_err(|e| anyhow::anyhow!("{}: {e}", odf_path.display()))?;
    // every input before anything is computed or printed: the store names the source of a missing
    // one (it fetches unless DOPPIO_OFFLINE is set)
    let store = Store::open()?;
    let pools = [kernel_pool(&store, mars::GM)?, kernel_pool(&store, GM_ROB)?];
    let mut esoc = Kernels::new();
    esoc.load(sim::fetch(&store, &esa(ESOC), 21.1)?)?;
    let context = |kernel: &str| Context::new(config(kernel), utc(SPAN.0), utc(SPAN.1));
    let (reference, rob_ctx) = (context(ESOC)?, context(ROB)?);
    let mut report = serde_json::Map::new();
    let write = |report: &serde_json::Map<String, Value>| -> Result<()> {
        std::fs::create_dir_all(out)?;
        Ok(std::fs::write(out.join("mex.json"), serde_json::to_string(report)?)?)
    };

    println!(
        "(a1) propagation from the ROB state, 2013-12-29 03:36:00 to 07:26:00 TDB, against the ROB kernel at its \
         20-s nodes"
    );
    println!(
        "     Mars to degree 20 (MRO120F), Phobos, Deimos, Sun and planets as point masses, SRP scale fitted, state \
         not adjusted"
    );
    let (mut arcs, mut runs, mut worst) = (Vec::new(), Vec::new(), [0.0; 2]);
    for (k, (gm, what)) in
        [(mars::GM, "the label of the field"), (GM_ROB, "what the ROB orbit implies")].into_iter().enumerate()
    {
        let (arc, max, end, cr_am) = replay(&pools[k], gm)?;
        println!(
            "  GM {:.7} km3/s2 ({what}): max {max:.3} m, end {:.3} m (radial {:+.3}, along {:+.3}, cross {:+.3}), \
             Cr A/m {cr_am:.4} m2/kg",
            gm / 1e9,
            end.iter().map(|v| v * v).sum::<f64>().sqrt(),
            end[0],
            end[1],
            end[2]
        );
        worst[k] = max;
        arcs.push(arc);
        runs.push(json!({"gm_km3_s2": gm / 1e9, "max_m": max, "end_rtn_m": end, "cr_am_m2_per_kg": cr_am}));
    }
    println!("  gate 1 m, on the label GM: {}", verdict(worst[0] < 1.0));
    report.insert("a1".into(), json!({"gate_m": 1.0, "pass": worst[0] < 1.0, "runs": runs}));
    write(&report)?;
    ensure!(worst[0] < 1.0, "gate (a1) failed");

    println!(
        "(a2) DSS-63 two-way Doppler of pass 1 through doppio's pipeline, observed minus computed: mean, sd, trend \
         per hour, mHz"
    );
    let d = &odf.doppler;
    // pass 1 ends at 07:25 reception; the next two-way record is an hour later
    let pass = |i: &usize| {
        d.data_type[*i] == odf::TWO_WAY
            && d.valid[*i]
            && d.rx_station[*i] == 63
            && d.time[*i] < utc("2013-12-29T07:30:00")
    };
    let all: Vec<Obs> = (0..d.len())
        .filter(pass)
        .map(|i| Ok(Obs { t: d.time[i], f: d.sky_frequency(i)?, count: Some(d.count_time[i]), input: 0 }))
        .collect::<doppio_core::Result<_>>()?;
    let first = residuals(&reference, &reference.target("mex")?, &ramp, &all)?;
    ensure!(first.iter().any(|r| r.is_finite()), "{}: no valid two-way Doppler of DSS-63 pass 1", odf_path.display());
    let used = clip(&all.iter().map(|o| hours(o.t)).collect::<Vec<_>>(), &first, 0.5);
    let data: Vec<Obs> = used.iter().map(|&i| all[i]).collect();
    ensure!(data.windows(2).all(|w| w[0].t < w[1].t), "the Doppler records of the ODF are not in time order");
    let tibro = |k: usize| Target::body("tibro", arcs[k].clone());
    let runs = [
        ("ESOC kernel", used.iter().map(|&i| first[i]).collect()),
        ("ROB kernel", residuals(&rob_ctx, &rob_ctx.target("mex")?, &ramp, &data)?),
        ("tibro from the ROB state, label GM", residuals(&rob_ctx, &tibro(0), &ramp, &data)?),
        ("tibro from the ROB state, GM of ROB", residuals(&rob_ctx, &tibro(1), &ramp, &data)?),
    ];
    let x: Vec<f64> = data.iter().map(|o| hours(o.t)).collect();
    let before = data.iter().take_while(|o| o.t < utc(FLYBY)).count();
    println!(
        "  {:36} {:>30}   {:>30}",
        "",
        format!("whole pass, n = {}", data.len()),
        format!("received before 07:19:30 UTC, n = {before}")
    );
    let table = runs.each_ref().map(|(_, res)| [stats(&x, res), stats(&x[..before], &res[..before])]);
    let rows: Vec<Value> = runs.iter().zip(&table).map(|((label, _), s)| row(label, s)).collect();
    let rob = table[1];
    let harness = (rob[0][0] - DOPPIO_ROB.0).abs() < 5e-8
        && (rob[0][1] - DOPPIO_ROB.1).abs() < 5e-8
        && data.len() == DOPPIO_ROB.2;
    println!(
        "  harness: doppio's own verification has {:+.4} mHz, sd {:.4}, n = {} for the ROB kernel: {}",
        mhz(DOPPIO_ROB.0),
        mhz(DOPPIO_ROB.1),
        DOPPIO_ROB.2,
        if harness { "reproduced" } else { "NOT reproduced" }
    );
    // against the ROB run on the same observations: |difference of the means|, |difference of the sd| [mHz]
    let off = |k: usize, part: usize| [0, 1].map(|j| mhz((table[k][part][j] - rob[part][j]).abs()));
    let (early, whole) = (off(3, 1), off(3, 0));
    let (gate_early, gate_whole) = (early[0] < 0.1 && early[1] < 0.1, whole[0] < 0.3 && whole[1] < 0.4);
    println!(
        "  gate before the fly-by, 0.1 mHz in mean and sd against ROB, on the GM of ROB: {:.3} and {:.3} mHz: {} (with \
         the label GM: {:.3} and {:.3})",
        early[0],
        early[1],
        verdict(gate_early),
        off(2, 1)[0],
        off(2, 1)[1]
    );
    println!(
        "  gate over the whole pass, 0.3 and 0.4 mHz: {:.3} and {:.3} mHz: {} (with the label GM: {:.3} and {:.3})",
        whole[0],
        whole[1],
        verdict(gate_whole),
        off(2, 0)[0],
        off(2, 0)[1]
    );
    if !gate_whole {
        println!(
            "  the whole pass differs from ROB after the fly-by (received from 07:20 UTC), where the two orbits do \
             not agree on the kick of Phobos"
        );
    }
    report.insert(
        "a2".into(),
        json!({"n": data.len(), "n_before_flyby": before, "runs": rows, "harness_reproduced": harness,
               "gate_before_flyby": gate_early, "gate_whole_pass": gate_whole}),
    );
    write(&report)?;
    ensure!(harness && gate_early, "gate (a2) failed");

    println!(
        "(b) fit of the pass before the fly-by (received before 07:10:00 UTC) from the ESOC orbit, force model of \
         (a1) with the label GM"
    );
    let n = data.iter().take_while(|o| o.t < utc(FIT_END)).count();
    let noise = stats(&x[..n], &runs[1].1[..n])[1];
    report.insert("b".into(), fit(odf_path, n, noise, &pools[0], &esoc)?);
    write(&report)?;
    println!("wrote {}", out.join("mex.json").display());
    Ok(())
}

fn verdict(pass: bool) -> &'static str {
    if pass { "PASS" } else { "FAIL" }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_missing_orbit_data_file_is_an_error_with_its_source() {
        let missing = run(Path::new("no-such-file.dat"), Path::new("unused")).unwrap_err();
        assert!(missing.to_string().contains(ODF_URL), "{missing}");
    }
}
