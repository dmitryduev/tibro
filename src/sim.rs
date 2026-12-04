//! The simulation twin: a truth orbit, a tracking campaign with noise, and the two solutions
//! (Doppler only, Doppler plus VLBI) as a [`Report`].
//!
//! The truth starts from a row of a JPL Horizons table and is propagated with tibro's own force
//! model, so the estimator's dynamics are exactly right: what it has to cope with is noise, a
//! constant offset per Doppler pass, an SRP scale it does not know and a poor a priori. Media,
//! station and frame-tie systematics are NOT simulated beyond those; `docs/NOTES.md` says what
//! that leaves out.

use std::sync::Arc;

use anyhow::{Context, Result, ensure};
use doppio_core::constants::{AU, MAS};
use doppio_core::{Body, EarthOrientation, Ephemeris, Epoch, GroundSite, State, Tdb, Vec3, Worldline};
use doppio_data::{Resource, Status, Store};
use doppio_earth::{EarthModel, EarthOptions, EopSeries};
use doppio_ephem::{Kernels, TableOptions, TabulatedOrbit};
use doppio_model::ModelOptions;
use doppio_model::uvw::sky_basis;
use doppio_station::{DisplacementOptions, Site, StationCatalog};

use crate::est::{Fit, Solved, batch, sequential};
use crate::force::{Forces, srp_strength};
use crate::linalg::{Mat, covariance, qr, solve_transposed, solve_upper};
use crate::obs::{Kind, Network, Obs, row};
use crate::prop::{Point, PropOptions, Trajectory, propagate};
use crate::report::{Ellipse, Estimate, Frame, Report, Residual, ResidualStats, SCHEMA, ScenarioInfo};

/// Where DE440s is in doppio's data store (`$DOPPIO_DATA`, else `~/.doppio`). With `download` a
/// missing file is fetched from NAIF (32.7 MB, once) unless `DOPPIO_OFFLINE` is set.
pub fn kernel_path(download: bool) -> Result<std::path::PathBuf> {
    let store = Store::open()?;
    let de = doppio_data::kernels::de("de440s")?;
    if download { fetch(&store, &de, 32.7) } else { store.cached(&de).map_err(Into::into) }
        .context("the planetary ephemeris DE440s is needed (run `tibro sim` online once, or set DOPPIO_DATA)")
}

/// A file of doppio's data store, downloaded if it is not there yet. The store downloads in
/// silence, so a download is announced on stderr first, with its size.
pub fn fetch(store: &Store, resource: &Resource, megabytes: f64) -> Result<std::path::PathBuf> {
    if !store.offline && matches!(store.status(resource)?, Status::Missing) {
        eprintln!("fetching {} ({megabytes} MB, once) into {}", resource.urls[0], store.root().display());
    }
    Ok(store.fetch(resource)?)
}

/// The planetary ephemeris: DE440s as a doppio kernel pool.
pub fn ephemeris(download: bool) -> Result<Arc<Kernels>> {
    let mut kernels = Kernels::new();
    kernels.load(kernel_path(download)?)?;
    Ok(Arc::new(kernels))
}

/// A tracking campaign on a truth orbit.
#[derive(Clone, Debug)]
pub struct Scenario {
    pub name: &'static str,
    pub title: &'static str,
    pub target: &'static str,
    /// Horizons vector table; the truth starts from its first row.
    pub table: &'static str,
    /// Length of the tracking arc [d].
    pub arc_days: f64,
    /// Station of the two-way Doppler passes (one per day, whenever the target is up).
    pub tracking: &'static str,
    /// VLBI stations, the reference first: two baselines from it.
    pub vlbi: [&'static str; 3],
    /// VLBI points wanted: at most one per window of common visibility (in practice per day),
    /// spread over the arc.
    pub vlbi_points: usize,
    /// Doppler white noise per point [Hz at X band], spacing of the points [s], and the 1-sigma of
    /// the constant offset of each pass [Hz].
    pub doppler_sigma: f64,
    pub doppler_step: f64,
    pub doppler_bias: f64,
    /// What one baseline delay is worth on the sky, along its own projected direction [rad].
    pub vlbi_sigma: f64,
    /// A priori 1-sigma of the position [m], the velocity [m/s] and the SRP scale.
    pub prior_pos: f64,
    pub prior_vel: f64,
    pub prior_srp: f64,
    /// Nominal SRP strength [m^3/s^2], see [`srp_strength`].
    pub srp: f64,
    /// Elevation mask [deg].
    pub mask_deg: f64,
    /// Origin of the integration and of the estimated state: the solar-system barycentre for a
    /// cruise, the planet's system barycentre for an orbiter.
    pub center: Body,
    /// Spacing of the trajectory nodes [s], see [`PropOptions`].
    pub node_step: f64,
}

impl Scenario {
    /// A cruise arc with the default (and documented) noise: Doppler 2 mHz per 60 s point with a
    /// 2 mHz offset per pass, VLBI 1 mas, a priori 10 000 km and 10 m/s.
    pub fn cruise(
        name: &'static str,
        title: &'static str,
        target: &'static str,
        table: &'static str,
        arc_days: f64,
        tracking: &'static str,
    ) -> Scenario {
        Scenario {
            name,
            title,
            target,
            table,
            arc_days,
            tracking,
            vlbi: ["YEBES40M", "HARTRAO", "ZELENCHK"],
            vlbi_points: 4,
            doppler_sigma: 2e-3,
            doppler_step: 60.0,
            doppler_bias: 2e-3,
            vlbi_sigma: MAS,
            prior_pos: 1e7,
            prior_vel: 10.0,
            prior_srp: 0.3,
            // a few tonnes behind tens of square metres of solar array; the scale is estimated
            srp: srp_strength(1.3, 90.0, 5500.0),
            mask_deg: 10.0,
            center: Body::SSB,
            node_step: PropOptions::default().node_step,
        }
    }

    /// The scenario of the README: JUICE in cruise, five days from 2026-11-21.
    pub fn juice() -> Scenario {
        Scenario::cruise(
            "juice-cruise",
            "JUICE in cruise, 0.4 au out on the celestial equator",
            "JUICE",
            JUICE_2026,
            5.0,
            "CEBREROS",
        )
    }
}

pub const JUICE_2026: &str = include_str!("../fixtures/horizons/juice_2026-11-21.txt");
pub const JUICE_2027: &str = include_str!("../fixtures/horizons/juice_2027-02-13.txt");
pub const ESCAPADE_2027: &str = include_str!("../fixtures/horizons/escapade_blue_2027-02-27.txt");
pub const CLIPPER_2027: &str = include_str!("../fixtures/horizons/europa_clipper_2027-02-27.txt");
pub const TGO_2016: &str = include_str!("../fixtures/horizons/tgo_2016-10-03.txt");
pub const MEX_2013: &str = include_str!("../fixtures/horizons/mars_express_2013-12-26.txt");
pub const CLIPPER_FLYBY: &str = include_str!("../fixtures/horizons/europa_clipper_2026-12-03.txt");

/// Real antennas at their catalogue positions (doppio's built-in catalogue), with solid and pole
/// tides, turned by IAU 2006/2000A with UT1 = UTC and no polar motion: the right geometry for a
/// simulation without downloading Earth orientation.
pub fn network(eph: &Arc<Kernels>, names: &[&str], epoch: Epoch<Tdb>, days: f64) -> Result<Network> {
    let catalog = StationCatalog::builtin()?;
    let (first, last) = (epoch.day() - 3, epoch.day() + days.ceil() as i32 + 3);
    let eop: Arc<dyn EarthOrientation> =
        Arc::new(EarthModel::new(EopSeries::planning(first, last)?, EarthOptions::default()));
    let options = DisplacementOptions { ocean_loading: false, ..Default::default() };
    let mut sites: Vec<Box<dyn GroundSite>> = Vec::new();
    for name in names {
        sites.push(Box::new(Site::new(catalog.get(name)?.clone(), eop.clone(), eph.clone(), options)?));
    }
    Ok(Network {
        eph: eph.clone(),
        opts: ModelOptions::default(),
        names: names.iter().map(|s| s.to_string()).collect(),
        sites,
    })
}

/// SplitMix64 and Box-Muller: seeded noise without a dependency.
pub struct Rng(pub u64);

impl Rng {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        // 53 random bits, never 0
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    pub fn normal(&mut self) -> f64 {
        (-2.0 * self.uniform().ln()).sqrt() * (std::f64::consts::TAU * self.uniform()).cos()
    }
}

/// A scenario made concrete: stations, forces, the truth orbit and the noise-free observations.
pub struct Case {
    pub scenario: Scenario,
    pub net: Network,
    pub forces: Arc<Forces>,
    pub epoch: Epoch<Tdb>,
    /// Truth state at the epoch, relative to the scenario's origin.
    pub x0: State,
    pub truth: Trajectory,
    pub span: (f64, f64),
    /// Noise-free observations in time order, weighted with the noise they will get.
    pub obs: Vec<Obs>,
    pub n_pass: usize,
    /// What one VLBI point is worth on the sky, 1-sigma east and north [rad] (the last one; zero
    /// if the VLBI antennas never see the target together).
    pub vlbi_point: [f64; 2],
}

/// The 1-sigma knowledge of the state at the mapping epoch, on the sky of the geocentre.
pub struct Sky {
    pub ellipse: Ellipse,
    pub sigma_pos_km: [f64; 3],
    pub sigma_vel_mm_s: [f64; 3],
    /// Estimate minus truth (east, north) [km]; zero without an estimate.
    pub offset_km: [f64; 2],
}

impl Case {
    pub fn new(scenario: &Scenario, eph: &Arc<Kernels>) -> Result<Case> {
        let sc = scenario.clone();
        let dyn_eph: Arc<dyn Ephemeris> = eph.clone();
        let table = TabulatedOrbit::from_horizons(sc.table, dyn_eph.clone(), TableOptions::default())?;
        let (epoch, end) = table.coverage();
        ensure!(end - epoch >= sc.arc_days * 86_400.0, "the table of {} is shorter than {} d", sc.target, sc.arc_days);
        let mut forces = Forces::solar_system(dyn_eph, sc.center, epoch)?;
        let x0 = table.state(epoch)? - forces.origin(epoch)?.0;
        forces.srp = sc.srp;
        let forces = Arc::new(forces);
        // back far enough for the light time of the first observation (an hour: 7 au)
        let span = (-3600.0, sc.arc_days * 86_400.0 + 60.0);
        let prop = PropOptions { node_step: sc.node_step, ..Default::default() };
        let truth = propagate(&forces, epoch, x0, 1.0, span, prop)?;
        let names = [sc.tracking, sc.vlbi[0], sc.vlbi[1], sc.vlbi[2]];
        let net = network(eph, &names, epoch, sc.arc_days)?;
        let tt0 = eph.tt(epoch);
        let mask = sc.mask_deg.to_radians();
        let mut obs = Vec::new();

        // Doppler: every point of the grid at which the tracking station sees the target
        let (mut n_pass, mut last) = (0, f64::NEG_INFINITY);
        for k in 1..=(sc.arc_days * 86_400.0 / sc.doppler_step) as usize {
            let t = k as f64 * sc.doppler_step;
            if net.elevation(0, &truth, tt0 + t)? < mask {
                continue;
            }
            if t - last > 1.5 * sc.doppler_step {
                n_pass += 1;
            }
            last = t;
            let kind = Kind::Doppler { tx: 0, rx: 0, pass: n_pass - 1 };
            obs.push(Obs { kind, tt: tt0 + t, value: 0.0, sigma: sc.doppler_sigma });
        }
        ensure!(n_pass > 0, "{} never rises above {} deg at {}", sc.target, sc.mask_deg, sc.tracking);

        // VLBI: a window is a stretch in which all three antennas see the target; one point per
        // window (in practice per day), at the moment the lowest antenna looks highest
        let mut windows: Vec<(f64, f64)> = Vec::new();
        let mut open = false;
        for step in 1..=(sc.arc_days * 144.0) as usize {
            let t = 600.0 * step as f64;
            let mut lowest = f64::INFINITY;
            for i in 1..4 {
                lowest = lowest.min(net.elevation(i, &truth, tt0 + t)?);
            }
            match windows.last_mut() {
                _ if lowest < mask => open = false,
                Some(best) if open => {
                    if lowest > best.0 {
                        *best = (lowest, t);
                    }
                }
                _ => {
                    windows.push((lowest, t));
                    open = true;
                }
            }
        }
        // `vlbi_points` of the windows, spread over the arc
        let (have, want) = (windows.len(), sc.vlbi_points.min(windows.len()));
        let mut vlbi_point = [0.0; 2];
        for j in 0..want {
            let t = windows[if want == 1 { have / 2 } else { (j * (have - 1) + (want - 1) / 2) / (want - 1) }].1;
            let mut info = [[0.0; 2]; 2];
            for sta2 in [2, 3] {
                let kind = Kind::Delay { sta1: 1, sta2 };
                let r = row(&net, kind, &truth, tt0 + t)?;
                // each baseline sees the target along its own projection, to `vlbi_sigma`
                let sigma = r.d_sky[0].hypot(r.d_sky[1]) * sc.vlbi_sigma;
                obs.push(Obs { kind, tt: tt0 + t, value: 0.0, sigma });
                for a in 0..2 {
                    for b in 0..2 {
                        info[a][b] += r.d_sky[a] * r.d_sky[b] / (sigma * sigma);
                    }
                }
            }
            let det = info[0][0] * info[1][1] - info[0][1] * info[1][0];
            vlbi_point = [(info[1][1] / det).sqrt(), (info[0][0] / det).sqrt()];
        }
        obs.sort_by(|a, b| (a.tt - b.tt).total_cmp(&0.0));

        let mut case = Case { scenario: sc, net, forces, epoch, x0, truth, span, obs, n_pass, vlbi_point };
        let exact = case.fit().linearise(&case.truth_params(&[]), &case.obs)?;
        for (o, y) in case.obs.iter_mut().zip(&exact.residual) {
            o.value = -y;
        }
        Ok(case)
    }

    pub fn fit(&self) -> Fit<'_> {
        Fit {
            net: &self.net,
            forces: &self.forces,
            epoch: self.epoch,
            span: self.span,
            prop: PropOptions { node_step: self.scenario.node_step, ..Default::default() },
            n_pass: self.n_pass,
        }
    }

    /// True parameters for the given Doppler offsets (zero where not given).
    pub fn truth_params(&self, bias: &[f64]) -> Vec<f64> {
        self.fit().pack(self.x0, 1.0, bias)
    }

    /// A priori 1-sigma of every parameter.
    pub fn prior_sigma(&self) -> Vec<f64> {
        let (s, mut sigma) = (&self.scenario, vec![self.scenario.doppler_bias; self.n_pass]);
        sigma.extend([s.prior_srp, s.prior_pos, s.prior_pos, s.prior_pos, s.prior_vel, s.prior_vel, s.prior_vel]);
        sigma
    }

    /// The observations a solution uses.
    pub fn select(&self, obs: &[Obs], vlbi: bool) -> Vec<Obs> {
        obs.iter().filter(|o| vlbi || matches!(o.kind, Kind::Doppler { .. })).copied().collect()
    }

    /// Seconds from the epoch to the reception of an observation.
    pub fn seconds(&self, o: &Obs) -> f64 {
        o.tt - self.net.eph.tt(self.epoch)
    }

    /// East, north and the line of sight at the end of the arc: the sky of the geocentre, towards
    /// where the spacecraft is then (geometric: no light time, 1e-4 rad).
    pub fn sky_axes(&self) -> Result<[Vec3; 3]> {
        let end = self.epoch + self.scenario.arc_days * 86_400.0;
        let earth = self.net.eph.state(Body::EARTH, end)?;
        let (east, north, los) = sky_basis(self.truth.state(end)?.pos - earth.pos);
        Ok([east, north, los])
    }

    /// What a square-root information matrix `r` (scaled parameters) says about the position on
    /// the sky at the end of the arc; `error` is estimate minus truth in parameters, if there is one.
    pub fn sky(&self, r: &Mat, error: Option<&[f64]>) -> Result<Sky> {
        let end = self.epoch + self.scenario.arc_days * 86_400.0;
        let g = to_sky(&self.truth.point(end)?, self.sky_axes()?, self.n_pass);
        Ok(sky(&g, &self.prior_sigma(), r, error))
    }

    /// Covariance analysis: the square-root information at the truth, no noise drawn.
    pub fn formal(&self, vlbi: bool) -> Result<Mat> {
        let (fit, sigma, obs) = (self.fit(), self.prior_sigma(), self.select(&self.obs, vlbi));
        let lin = fit.linearise(&self.truth_params(&[]), &obs)?;
        let n = fit.n();
        let mut a: Mat = (0..n).map(|i| (0..=n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        for (h, o) in lin.partials.iter().zip(&obs) {
            let mut row: Vec<f64> = h.iter().zip(&sigma).map(|(h, s)| h * s / o.sigma).collect();
            row.push(0.0);
            a.push(row);
        }
        Ok(qr(a, n).0)
    }

    /// One realisation: noisy observations, the Doppler offsets of the passes and an a priori
    /// drawn from its own covariance, all from `seed`. Returns (observations, truth, a priori).
    pub fn draw(&self, seed: u64) -> (Vec<Obs>, Vec<f64>, Vec<f64>) {
        let mut rng = Rng(seed);
        let sigma = self.prior_sigma();
        let bias: Vec<f64> = (0..self.n_pass).map(|_| self.scenario.doppler_bias * rng.normal()).collect();
        let truth = self.truth_params(&bias);
        // the offsets are unknown with zero mean; the orbit and the SRP scale are known badly
        let prior: Vec<f64> =
            (0..truth.len()).map(|i| if i < self.n_pass { 0.0 } else { truth[i] + sigma[i] * rng.normal() }).collect();
        let obs = self
            .obs
            .iter()
            .map(|o| {
                let offset = if let Kind::Doppler { pass, .. } = o.kind { bias[pass] } else { 0.0 };
                Obs { value: o.value + offset + o.sigma * rng.normal(), ..*o }
            })
            .collect();
        (obs, truth, prior)
    }

    /// Fit one realisation; returns the solution and the squared error of the state in units of
    /// its formal covariance (chi-square with 6 degrees of freedom if the estimator is consistent).
    pub fn solve(&self, obs: &[Obs], truth: &[f64], prior: &[f64]) -> Result<(Solved, f64)> {
        let (fit, sigma) = (self.fit(), self.prior_sigma());
        let solved = batch(|p| fit.linearise(p, obs), prior, &sigma)?;
        let n = fit.n();
        // the lower-right 6x6 of R is the square-root information of the state, the rest marginalised
        let nees: f64 = (n - 6..n)
            .map(|i| (i..n).map(|j| solved.r[i][j] * (solved.p[j] - truth[j]) / sigma[j]).sum::<f64>().powi(2))
            .sum();
        Ok((solved, nees))
    }

    /// The report of one realisation: both solutions with their filter histories.
    pub fn report(&self, seed: u64) -> Result<Report> {
        let (obs, truth, prior) = self.draw(seed);
        let s = &self.scenario;
        let end = self.epoch + s.arc_days * 86_400.0;
        let geo = self.truth.state(end)?.pos - self.net.eph.state(Body::EARTH, end)?.pos;
        let delays: Vec<f64> =
            self.obs.iter().filter(|o| matches!(o.kind, Kind::Delay { .. })).map(|o| o.sigma).collect();
        let roles = ["two-way Doppler", "VLBI reference", "VLBI", "VLBI"];
        let scenario = ScenarioInfo {
            name: s.name.into(),
            title: format!("{}: {} Doppler passes, {} VLBI points", s.title, self.n_pass, delays.len() / 2),
            target: s.target.into(),
            epoch: iso(self.epoch),
            arc_hours: s.arc_days * 24.0,
            map_hours: s.arc_days * 24.0,
            range_au: round(geo.norm() / AU, 4),
            declination_deg: round(geo.to_lon_lat().1.to_degrees(), 2),
            doppler_sigma_mhz: s.doppler_sigma * 1e3,
            doppler_step_s: s.doppler_step,
            doppler_bias_mhz: s.doppler_bias * 1e3,
            vlbi_sigma_ps: round(
                delays.iter().sum::<f64>() / delays.len().max(1) as f64 / doppio_core::constants::C * 1e12,
                1,
            ),
            vlbi_point_mas: self.vlbi_point.map(|x| round(x / MAS, 3)),
            prior_pos_km: s.prior_pos / 1e3,
            prior_vel_m_s: s.prior_vel,
            stations: self.net.names.iter().zip(roles).map(|(n, r)| format!("{n} ({r})")).collect(),
            seed: Some(seed),
        };
        let solutions = vec![
            self.solution("doppler", "Doppler only", &self.select(&obs, false), &truth, &prior)?,
            self.solution("doppler+vlbi", "Doppler + VLBI", &obs, &truth, &prior)?,
        ];
        Ok(Report { schema: SCHEMA, tibro: env!("CARGO_PKG_VERSION").into(), scenario, solutions, verdict: None })
    }

    fn solution(&self, name: &str, label: &str, obs: &[Obs], truth: &[f64], prior: &[f64]) -> Result<Estimate> {
        let (fit, sigma) = (self.fit(), self.prior_sigma());
        let n = fit.n();
        let (solved, _) = self.solve(obs, truth, prior)?;
        let after = fit.linearise(&solved.p, obs)?;

        // the filter, linearised about the trajectory the batch converged to
        let lin = &solved.last;
        let error = |r: &Mat, z: &[f64]| -> Vec<f64> {
            let step = solve_upper(r, z);
            (0..n).map(|i| lin.at[i] + sigma[i] * step[i] - truth[i]).collect()
        };
        let identity: Mat = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        let z0: Vec<f64> = (0..n).map(|i| (prior[i] - lin.at[i]) / sigma[i]).collect();
        let mut frames = vec![self.frame(0.0, "prior", (0, 0), &identity, &error(&identity, &z0))?];
        let mut failure = None;
        let mut count = (0, 0);
        let (r, z) = sequential(lin, prior, &sigma, |i, r, z| {
            let doppler = matches!(obs[i].kind, Kind::Doppler { .. });
            if doppler {
                count.0 += 1;
            } else {
                count.1 += 1;
            }
            // a frame every half hour of Doppler, at the end of a pass, and after each VLBI point
            let boundary = obs.get(i + 1).is_none_or(|next| {
                std::mem::discriminant(&next.kind) != std::mem::discriminant(&obs[i].kind)
                    || next.tt - obs[i].tt > 1.5 * self.scenario.doppler_step
            });
            if boundary || (doppler && count.0 % 30 == 0) {
                let event = if doppler { "doppler" } else { "vlbi" };
                match self.frame(self.seconds(&obs[i]), event, count, r, &error(r, z)) {
                    Ok(frame) => frames.push(frame),
                    Err(e) => failure = Some(e),
                }
            }
        });
        if let Some(e) = failure {
            return Err(e);
        }
        let batch_vs_sequential = batch_vs_filter(&r, &z, &solved);

        let unit = |i: usize| display_unit(self.n_pass, i);
        let mut params: Vec<String> = (1..=self.n_pass).map(|k| format!("bias pass {k} [mHz]")).collect();
        params
            .extend(["SRP scale", "x [km]", "y [km]", "z [km]", "vx [m/s]", "vy [m/s]", "vz [m/s]"].map(String::from));
        let cov = solved.covariance(&sigma);
        let scale = |v: &[f64]| -> Vec<f64> { v.iter().enumerate().map(|(i, x)| x * unit(i)).collect() };

        let mut residuals = Vec::new();
        for (i, o) in obs.iter().enumerate() {
            let (kind, station, to) = match o.kind {
                Kind::Doppler { rx, .. } => ("doppler", self.net.names[rx].clone(), 1e3),
                Kind::Delay { sta1, sta2 } => (
                    "vlbi",
                    format!("{}-{}", self.net.names[sta1], self.net.names[sta2]),
                    1e12 / doppio_core::constants::C,
                ),
            };
            residuals.push(Residual {
                t_hours: round(self.seconds(o) / 3600.0, 5),
                kind: kind.into(),
                station,
                pre: round(solved.pre[i] * to, 4),
                post: round(after.residual[i] * to, 4),
                sigma: round(o.sigma * to, 4),
            });
        }
        let stats = residual_stats(&residuals);

        Ok(Estimate {
            name: name.into(),
            label: label.into(),
            params,
            truth: scale(truth),
            prior: scale(prior),
            estimate: scale(&solved.p),
            sigma: (0..n).map(|i| cov[i][i].sqrt() * unit(i)).collect(),
            covariance: (0..n).map(|i| (0..n).map(|j| cov[i][j] * unit(i) * unit(j)).collect()).collect(),
            iterations: solved.iterations,
            batch_vs_sequential,
            frames,
            residuals,
            stats,
        })
    }

    fn frame(&self, seconds: f64, event: &str, count: (usize, usize), r: &Mat, error: &[f64]) -> Result<Frame> {
        Ok(frame(seconds, event, count, self.sky(r, Some(error))?))
    }
}

/// d(state at one point of an arc, along east, north and the line of sight)/d(parameters): 6 rows,
/// the position then the velocity. Parameter `n_pass` is the SRP scale, the six after it the state.
pub fn to_sky(at: &Point, axes: [Vec3; 3], n_pass: usize) -> Mat {
    let axes = axes.map(|v| v.to_array());
    let mut g = vec![vec![0.0; n_pass + 7]; 6];
    for half in 0..2 {
        for (a, axis) in axes.iter().enumerate() {
            for j in 0..7 {
                let column = |i: usize| if j == 0 { at.srp[i] } else { at.phi[i][j - 1] };
                g[3 * half + a][n_pass + j] = (0..3).map(|k| axis[k] * column(3 * half + k)).sum();
            }
        }
    }
    g
}

/// What a square-root information matrix `r` (parameters scaled by their a priori `sigma`) says
/// about the state that `g` maps to ([`to_sky`]); `error` is a difference of parameters to map as
/// well: estimate minus truth in the simulation, estimate minus a priori in a fit.
pub fn sky(g: &Mat, sigma: &[f64], r: &Mat, error: Option<&[f64]>) -> Sky {
    let n = sigma.len();
    // rows of the mapping through R^-T: their dot products are the mapped covariance
    let w: Vec<Vec<f64>> = g
        .iter()
        .map(|row| solve_transposed(r, &row.iter().zip(sigma).map(|(g, s)| g * s).collect::<Vec<_>>()))
        .collect();
    let cov = |a: usize, b: usize| -> f64 { w[a].iter().zip(&w[b]).map(|(x, y)| x * y).sum() };
    let (ee, nn, en) = (cov(0, 0), cov(1, 1), cov(0, 1));
    let (mean, half) = (0.5 * (ee + nn), (0.25 * (ee - nn).powi(2) + en * en).sqrt());
    let pa = (0.5 * (2.0 * en).atan2(nn - ee)).to_degrees().rem_euclid(180.0);
    let offset = |a: usize| error.map_or(0.0, |e| (0..n).map(|i| g[a][i] * e[i]).sum::<f64>() / 1e3);
    Sky {
        ellipse: Ellipse { a_km: (mean + half).sqrt() / 1e3, b_km: (mean - half).max(0.0).sqrt() / 1e3, pa_deg: pa },
        sigma_pos_km: [0, 1, 2].map(|a| cov(a, a).sqrt() / 1e3),
        sigma_vel_mm_s: [3, 4, 5].map(|a| cov(a, a).sqrt() * 1e3),
        offset_km: [offset(0), offset(1)],
    }
}

/// One frame of a filter history, rounded for the file: after the observation received `seconds`
/// after the epoch, with `count` Doppler points and delays taken in.
pub fn frame(seconds: f64, event: &str, count: (usize, usize), sky: Sky) -> Frame {
    let e = sky.ellipse;
    Frame {
        t_hours: round(seconds / 3600.0, 5),
        event: event.into(),
        n_doppler: count.0,
        n_vlbi: count.1,
        ellipse: Ellipse { a_km: sig(e.a_km), b_km: sig(e.b_km), pa_deg: round(e.pa_deg, 2) },
        offset_km: sky.offset_km.map(sig),
        sigma_pos_km: sky.sigma_pos_km.map(sig),
        sigma_vel_mm_s: sky.sigma_vel_mm_s.map(sig),
    }
}

/// What multiplies a parameter for the file: offsets in mHz, the SRP scale as it is, the position
/// in km, the velocity in m/s. `n_pass` offsets come first.
pub fn display_unit(n_pass: usize, i: usize) -> f64 {
    if i < n_pass {
        1e3
    } else if (n_pass + 1..n_pass + 4).contains(&i) {
        1e-3
    } else {
        1.0
    }
}

/// Per kind of observation: how many, the rms before and after the fit, the rms after it in units
/// of the weighting sigma, and the lag-1 autocorrelation of that.
pub fn residual_stats(residuals: &[Residual]) -> Vec<ResidualStats> {
    ["doppler", "vlbi", "sky"]
        .into_iter()
        .filter_map(|kind| {
            let of: Vec<&Residual> = residuals.iter().filter(|r| r.kind == kind).collect();
            if of.is_empty() {
                return None;
            }
            let rms =
                |f: &dyn Fn(&Residual) -> f64| (of.iter().map(|r| f(r).powi(2)).sum::<f64>() / of.len() as f64).sqrt();
            let unit: Vec<f64> = of.iter().map(|r| r.post / r.sigma).collect();
            let lag1 = unit.windows(2).map(|w| w[0] * w[1]).sum::<f64>() / unit.iter().map(|x| x * x).sum::<f64>();
            Some(ResidualStats {
                kind: kind.into(),
                n: of.len(),
                pre_rms: round(rms(&|r| r.pre), 4),
                post_rms: round(rms(&|r| r.post), 4),
                post_normalised: round(rms(&|r| r.post / r.sigma), 4),
                post_lag1: round(lag1, 4),
            })
        })
        .collect()
}

/// An epoch to the second, without its time scale.
pub fn iso(epoch: Epoch<Tdb>) -> String {
    let ((y, mo, d), (h, mi, sec)) = (epoch.ymd(), epoch.hms());
    format!("{y:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{sec:02.0}")
}

/// Largest difference between a batch solution and the sequential filter over its last
/// linearisation (`r`, `z`: what [`sequential`] returned), in the last step and in the formal
/// sigma, in units of the formal sigma of each parameter.
pub fn batch_vs_filter(r: &Mat, z: &[f64], solved: &Solved) -> f64 {
    let (step, p_seq, p_batch) = (solve_upper(r, z), covariance(r), covariance(&solved.r));
    (0..step.len())
        .map(|i| {
            worse(
                (step[i] - solved.step[i]).abs() / p_batch[i][i].sqrt(),
                ((p_seq[i][i] / p_batch[i][i]).sqrt() - 1.0).abs(),
            )
        })
        .fold(0.0, worse)
}

/// The larger of the two, and NaN if either is NaN (`f64::max` would drop it).
pub(crate) fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

/// Round to `digits` decimals: the report is read by people.
pub fn round(x: f64, digits: i32) -> f64 {
    let f = 10f64.powi(digits);
    (x * f).round() / f
}

/// Round to six significant digits.
fn sig(x: f64) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    round(x, 5 - x.abs().log10().floor() as i32)
}

/// Rows of the covariance sweep: (target, table, arc lengths [d], tracking station, origin).
#[allow(clippy::type_complexity)]
pub fn sweep_cases() -> Vec<(&'static str, &'static str, &'static [f64], &'static str, Body)> {
    vec![
        ("JUICE, Nov 2026", JUICE_2026, &[0.5, 1.0, 3.0, 5.0], "CEBREROS", Body::SSB),
        ("JUICE, Feb 2027", JUICE_2027, &[3.0, 10.0, 30.0], "CEBREROS", Body::SSB),
        ("ESCAPADE Blue, Feb 2027", ESCAPADE_2027, &[3.0, 10.0], "CEBREROS", Body::SSB),
        ("Europa Clipper, Feb 2027", CLIPPER_2027, &[3.0, 10.0], "CEBREROS", Body::SSB),
        ("ExoMars TGO, Oct 2016", TGO_2016, &[3.0, 10.0], "MALARGUE", Body::SSB),
        // an orbiter: the state is Mars-centred and the dynamics tie the passes together
        ("Mars Express in orbit, Dec 2013", MEX_2013, &[1.0, 3.0], "CEBREROS", Body::MARS_BARYCENTER),
    ]
}

/// One line of the sweep.
pub struct SweepRow {
    pub target: String,
    pub declination_deg: f64,
    pub range_au: f64,
    pub days: f64,
    pub passes: usize,
    pub vlbi_points: usize,
    pub doppler: Sky,
    pub with_vlbi: Sky,
    /// Doppler only with an a priori ten times looser (100 000 km, 100 m/s): where this is much
    /// larger than `doppler`, that number is mostly the a priori and not the data.
    pub doppler_loose: Sky,
    pub vlbi_point_mas: [f64; 2],
}

/// The scenario of a sweep row: the default noise on one truth and arc length.
pub fn sweep_scenario(
    target: &'static str,
    table: &'static str,
    days: f64,
    tracking: &'static str,
    center: Body,
) -> Scenario {
    let mut scenario = Scenario::cruise("sweep", "", target, table, days, tracking);
    if center != Body::SSB {
        // a 7 h orbit with a pericentre 350 km up needs dense nodes
        (scenario.center, scenario.node_step) = (center, 10.0);
    }
    scenario
}

/// The formal sky ellipse at the end of the arc with and without VLBI, for one truth and arc length.
pub fn sweep_row(
    eph: &Arc<Kernels>,
    target: &'static str,
    table: &'static str,
    days: f64,
    tracking: &'static str,
    center: Body,
) -> Result<SweepRow> {
    let mut case = Case::new(&sweep_scenario(target, table, days, tracking, center), eph)?;
    let end = case.epoch + days * 86_400.0;
    let geo = case.truth.state(end)?.pos - case.net.eph.state(Body::EARTH, end)?.pos;
    let (doppler, with_vlbi) = (case.sky(&case.formal(false)?, None)?, case.sky(&case.formal(true)?, None)?);
    // the observations and their partials do not depend on the a priori: only the solve is redone
    case.scenario.prior_pos *= 10.0;
    case.scenario.prior_vel *= 10.0;
    Ok(SweepRow {
        target: target.into(),
        declination_deg: geo.to_lon_lat().1.to_degrees(),
        range_au: geo.norm() / AU,
        days,
        passes: case.n_pass,
        vlbi_points: case.obs.iter().filter(|o| matches!(o.kind, Kind::Delay { .. })).count() / 2,
        doppler,
        with_vlbi,
        doppler_loose: case.sky(&case.formal(false)?, None)?,
        vlbi_point_mas: case.vlbi_point.map(|x| x / MAS),
    })
}

/// What the gain rests on: the same arc solved with other 1-sigma values of the Doppler offset
/// per pass [Hz] (0 = no offset at all). Returns (offset, Doppler only, with VLBI) per value.
pub fn offset_sensitivity(
    eph: &Arc<Kernels>,
    target: &'static str,
    table: &'static str,
    days: f64,
    offsets: &[f64],
) -> Result<Vec<(f64, Sky, Sky)>> {
    let mut case = Case::new(&sweep_scenario(target, table, days, "CEBREROS", Body::SSB), eph)?;
    let mut rows = Vec::new();
    for &offset in offsets {
        // "no offset" is an offset known to a picohertz
        case.scenario.doppler_bias = offset.max(1e-12);
        rows.push((offset, case.sky(&case.formal(false)?, None)?, case.sky(&case.formal(true)?, None)?));
    }
    Ok(rows)
}
