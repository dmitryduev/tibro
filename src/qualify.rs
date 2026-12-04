//! `tibro qualify`: the oracle loops. What tibro shows a reader is produced here by code and
//! compared with something that does not share that code: doppio's Kepler propagator, tabulated
//! JPL Horizons vectors, central differences through doppio's own observables, the chi-square
//! distribution, and (through `referee/referee.py`) scipy. `docs/NOTES.md` lists what each check
//! would and would not catch, and what nothing here checks.

use std::sync::Arc;

use anyhow::Result;
use doppio_core::constants::{C, GM_SUN, R_EARTH};
use doppio_core::{Body, Ephemeris, Epoch, State, Tdb, Vec3, Worldline};
use doppio_ephem::{Kernels, TableOptions, TabulatedOrbit};
use doppio_model::mock::{MockBody, MockEphemeris};
use doppio_model::{near_field_delay, three_way};
use rayon::prelude::*;
use serde::Serialize;

use crate::est::{Solved, sequential};
use crate::force::{Forces, srp_strength};
use crate::linalg::{Mat, covariance, qr, solve_upper};
use crate::obs::{F_DOWN, Kind, Obs};
use crate::prop::{Point, PropOptions, propagate};
use crate::sim::{
    CLIPPER_2027, CLIPPER_FLYBY, Case, ESCAPADE_2027, JUICE_2026, JUICE_2027, MEX_2013, Scenario, TGO_2016,
    offset_sensitivity, sweep_row, sweep_scenario, worse,
};

/// One line of the verdict.
#[derive(Clone, Debug, Serialize)]
pub struct Check {
    pub loop_: u8,
    pub what: String,
    pub value: f64,
    pub limit: f64,
    pub pass: bool,
}

/// A table replayed: propagated from its first row and compared with every other row.
#[derive(Clone, Debug, Serialize)]
pub struct Replay {
    pub target: String,
    pub days: f64,
    /// Position error [km], maximum over the arc and at its end: point masses and J2 only.
    pub max_km: f64,
    pub end_km: f64,
    /// The same with the SRP scale that fits the table best, and that scale in units of the
    /// nominal strength (`srp_strength(1.3, 90 m^2, 5500 kg)`).
    pub srp_scale: f64,
    pub srp_max_km: f64,
    pub srp_end_km: f64,
    /// That last error along the Sun line, across it in the orbit plane, and out of the plane [km].
    pub srp_end_split_km: [f64; 3],
    /// What is left as a steady acceleration, `2 x / t^2` [m/s^2], at half time and at the end
    /// (equal if it grows as the square of time), and the fitted radiation pressure at the epoch.
    pub leftover_accel: [f64; 2],
    pub srp_accel: f64,
}

/// Everything `tibro qualify` measured; also what the referee reads.
#[derive(Clone, Debug, Serialize)]
pub struct Qualification {
    pub checks: Vec<Check>,
    pub replays: Vec<Replay>,
    /// Squared state error in units of the formal covariance, one per seed.
    pub nees_doppler: Vec<f64>,
    pub nees_vlbi: Vec<f64>,
    pub referee: Referee,
}

/// What the referee needs to redo two things on its own: a propagation and a least-squares solve.
#[derive(Clone, Debug, Serialize)]
pub struct Referee {
    /// Path of the DE440s kernel the propagation used.
    pub kernel: String,
    /// Propagation: epoch [TDB seconds past J2000], barycentric state [m, m/s], the force model
    /// and the state tibro got `seconds` later.
    pub et0: f64,
    pub x0: [f64; 6],
    pub bodies: Vec<(i32, f64)>,
    pub srp: f64,
    pub j2: (f64, f64, f64, [f64; 3]),
    pub seconds: Vec<f64>,
    pub states: Vec<[f64; 6]>,
    /// Least squares: rows `[h scaled | y]` of the last Gauss-Newton iteration of the
    /// Doppler-plus-VLBI fit (the a priori is the identity with right-hand side `prior_rhs`), the
    /// step tibro solved for and the formal sigma of each scaled parameter.
    pub rows: Vec<Vec<f64>>,
    pub prior_rhs: Vec<f64>,
    pub step: Vec<f64>,
    pub sigma: Vec<f64>,
}

fn check(checks: &mut Vec<Check>, loop_: u8, what: impl Into<String>, value: f64, limit: f64) {
    let what = what.into();
    let pass = value.is_finite() && value <= limit;
    println!("  {:<78} {:>10.2e}  (limit {:.1e})  {}", what, value, limit, if pass { "ok" } else { "FAILED" });
    checks.push(Check { loop_, what, value, limit, pass });
}

fn shifted(x: State, j: usize, by: f64) -> State {
    let mut a = [x.pos.x, x.pos.y, x.pos.z, x.vel.x, x.vel.y, x.vel.z];
    a[j] += by;
    State { pos: Vec3::new(a[0], a[1], a[2]), vel: Vec3::new(a[3], a[4], a[5]) }
}

/// Loop 1a: the force model reduced to a lone Sun against doppio's universal-variable Kepler.
fn two_body() -> Result<f64> {
    let epoch = Epoch::<Tdb>::from_ymd(2026, 11, 21, 0.0);
    let sun = MockBody {
        body: Body::SUN,
        gm: GM_SUN,
        parent: None,
        radius: 0.0,
        rate: 0.0,
        phase: 0.0,
        incl: 0.0,
        node: 0.0,
    };
    let eph: Arc<dyn Ephemeris> = Arc::new(MockEphemeris::new(vec![sun], epoch, 0.0));
    let forces = Arc::new(Forces { eph, center: Body::SUN, bodies: vec![Body::SUN], harmonics: vec![], srp: 0.0 });
    let x0 = State { pos: Vec3::new(1.1e11, -9.0e10, 2.0e10), vel: Vec3::new(1.9e4, 2.4e4, -3.0e3) };
    let days = 30.0 * 86_400.0;
    let arc = propagate(&forces, epoch, x0, 1.0, (-days, days), PropOptions::default())?;
    let mut worst: f64 = 0.0;
    for k in -30..30 {
        // between the nodes, so that the interpolation is in the comparison
        let dt = (k as f64 + 0.37) * 86_400.0;
        let (num, exact) = (arc.point(epoch + dt)?.rel, doppio_ephem::two_body(GM_SUN, x0, dt)?);
        worst = worse(worst, (num.pos - exact.pos).norm() / exact.pos.norm());
        worst = worse(worst, (num.vel - exact.vel).norm() / exact.vel.norm());
    }
    Ok(worst)
}

/// Loop 1b: start from the first row of a Horizons table and compare with the rows that follow.
fn replay(eph: &Arc<Kernels>, target: &str, text: &str, days: f64, step_hours: f64) -> Result<Replay> {
    replay_about(eph, target, text, days, step_hours * 3600.0, Body::SSB, PropOptions::default().node_step, true)
}

/// The same about any origin, with its own node spacing, and with or without the Earth's J2.
#[allow(clippy::too_many_arguments)]
fn replay_about(
    eph: &Arc<Kernels>,
    target: &str,
    text: &str,
    days: f64,
    step: f64,
    center: Body,
    node_step: f64,
    j2: bool,
) -> Result<Replay> {
    let dyn_eph: Arc<dyn Ephemeris> = eph.clone();
    let table = TabulatedOrbit::from_horizons(text, dyn_eph.clone(), TableOptions::default())?;
    let epoch = table.coverage().0;
    let mut forces = Forces::solar_system(dyn_eph, center, epoch)?;
    forces.srp = srp_strength(1.3, 90.0, 5500.0);
    if !j2 {
        forces.harmonics.clear();
    }
    let forces = Arc::new(forces);
    let x0 = table.state(epoch)? - forces.origin(epoch)?.0;
    let prop = PropOptions { node_step, ..Default::default() };
    let rows = (days * 86_400.0 / step).round() as usize;
    // (max, end) position error [m], and the least-squares correction of the SRP scale
    let run = |scale: f64| -> Result<(f64, f64, f64, [f64; 3], f64)> {
        let arc = propagate(&forces, epoch, x0, scale, (0.0, days * 86_400.0), prop)?;
        let (mut worst, mut end, mut num, mut den, mut split, mut half) = (0.0f64, 0.0, 0.0, 0.0, [0.0; 3], 0.0);
        for row in 1..=rows {
            let t = epoch + row as f64 * step;
            let (p, here) = (arc.point(t)?, arc.state(t)?);
            let d = table.state(t)?.pos - here.pos;
            end = d.norm();
            worst = worse(worst, end);
            if row == rows / 2 {
                half = end;
            }
            let s = Vec3::new(p.srp[0], p.srp[1], p.srp[2]);
            num += s.dot(d);
            den += s.norm2();
            // along the Sun line, across it in the orbit plane, and out of that plane
            let sun = forces.eph.state(Body::SUN, t)?;
            let radial = (here.pos - sun.pos).unit();
            let normal = radial.cross(here.vel - sun.vel).unit();
            split = [d.dot(radial), d.dot(normal.cross(radial)), d.dot(normal)].map(|x| x / 1e3);
        }
        Ok((worst, end, num / den, split, half))
    };
    let bare = run(0.0)?;
    let scale = bare.2;
    let fitted = run(scale)?;
    // as steady accelerations: twice the distance over the time squared, at half time and at the end
    let (t_half, t_end) = ((rows / 2) as f64 * step, rows as f64 * step);
    let sun = (table.state(epoch)?.pos - forces.eph.state(Body::SUN, epoch)?.pos).norm();
    Ok(Replay {
        target: target.into(),
        days,
        max_km: bare.0 / 1e3,
        end_km: bare.1 / 1e3,
        srp_scale: scale,
        srp_max_km: fitted.0 / 1e3,
        srp_end_km: fitted.1 / 1e3,
        srp_end_split_km: fitted.3,
        leftover_accel: [2.0 * fitted.4 / (t_half * t_half), 2.0 * fitted.1 / (t_end * t_end)],
        srp_accel: scale * forces.srp / (sun * sun),
    })
}

/// Loop 2a: the state-transition matrix and the SRP sensitivity at the end of the arc against
/// central differences of re-propagated orbits, full force model, at an SRP scale of 1.3 (at 1 a
/// sensitivity wrongly multiplied by the scale would pass). Worst entry relative to the largest
/// entry of its block (position or velocity rows) and column.
fn transition(case: &Case) -> Result<f64> {
    const SCALE: f64 = 1.3;
    let end = case.epoch + case.scenario.arc_days * 86_400.0;
    let prop = case.fit().prop;
    let fly = |x: State, k: f64| -> Result<Point> {
        Ok(propagate(&case.forces, case.epoch, x, k, case.span, prop)?.point(end)?)
    };
    let at = fly(case.x0, SCALE)?;
    // steps that stay linear and above the noise of an integration: a cruise 1e11 m from the Sun,
    // an orbiter 1e7 m from its planet (where a unit of SRP scale is worth only 13 m in a day)
    let (dr, dv, dk) = if case.scenario.center == Body::SSB { (1e5, 1e-1, 0.2) } else { (10.0, 1e-3, 20.0) };
    let mut worst: f64 = 0.0;
    for j in 0..7 {
        let step = [dr, dr, dr, dv, dv, dv, dk][j];
        let (p, m) = if j < 6 {
            (fly(shifted(case.x0, j, step), SCALE)?.rel, fly(shifted(case.x0, j, -step), SCALE)?.rel)
        } else {
            (fly(case.x0, SCALE + step)?.rel, fly(case.x0, SCALE - step)?.rel)
        };
        let numeric = [(p.pos - m.pos).to_array(), (p.vel - m.vel).to_array()].concat();
        let column: Vec<f64> = (0..6).map(|i| if j < 6 { at.phi[i][j] } else { at.srp[i] }).collect();
        for half in 0..2 {
            let scale = (0..3).map(|i| column[3 * half + i].abs()).fold(0.0, f64::max);
            for i in 0..3 {
                worst = worse(worst, (column[3 * half + i] - numeric[3 * half + i] / (2.0 * step)).abs() / scale);
            }
        }
    }
    Ok(worst)
}

/// Loop 1c: the same arc integrated about the Sun instead of the barycentre. With a body as
/// origin the equations carry the origin's own acceleration; about the barycentre they do not.
/// Largest difference of the two barycentric positions [m].
fn two_origins(case: &Case) -> Result<f64> {
    let eph = case.forces.eph.clone();
    let mut about_sun = Forces::solar_system(eph.clone(), Body::SUN, case.epoch)?;
    about_sun.srp = case.forces.srp;
    let about_sun = Arc::new(about_sun);
    let x0 = case.x0 - eph.state(Body::SUN, case.epoch)?;
    let arc = propagate(&about_sun, case.epoch, x0, 1.0, case.span, PropOptions::default())?;
    let mut worst: f64 = 0.0;
    for k in 0..=40 {
        let t = case.epoch + k as f64 / 40.0 * case.scenario.arc_days * 86_400.0;
        worst = worse(worst, (arc.state(t)?.pos - case.truth.state(t)?.pos).norm());
    }
    Ok(worst)
}

/// Loop 2b: the partials the estimator uses (observable partial chained with the transition
/// matrix) against central differences through doppio's Doppler and near-field delay with
/// re-propagated orbits. Returns the worst relative difference for (Doppler, delay).
fn partials(case: &Case) -> Result<(f64, f64)> {
    let fit = case.fit();
    let truth = case.truth_params(&[]);
    // a handful of observations of each kind, spread over the arc
    let pick = |want: fn(&Kind) -> bool| -> Vec<Obs> {
        let of: Vec<_> = case.obs.iter().filter(|o| want(&o.kind)).copied().collect();
        (0..8).map(|k| of[k * (of.len() - 1) / 7]).collect()
    };
    let mut worst = [0.0f64; 2];
    for (kind, obs) in
        [pick(|k| matches!(k, Kind::Doppler { .. })), pick(|k| matches!(k, Kind::Delay { .. }))].into_iter().enumerate()
    {
        let analytic = fit.linearise(&truth, &obs)?.partials;
        let mut numeric = vec![[0.0; 7]; obs.len()];
        for j in 0..7 {
            // large enough that the difference of two f64 observables keeps seven digits
            let step = [500.0, 3e6, 3e6, 3e6, 3.0, 3.0, 3.0][j];
            let at = |sign: f64| -> Result<Vec<f64>> {
                let mut p = truth.clone();
                p[case.n_pass + j] += sign * step;
                Ok(fit.linearise(&p, &obs)?.residual)
            };
            let (plus, minus) = (at(1.0)?, at(-1.0)?);
            for i in 0..obs.len() {
                // residual = observed - computed
                numeric[i][j] = -(plus[i] - minus[i]) / (2.0 * step);
            }
        }
        // an entry is compared with the largest of its group: SRP scale, position, velocity
        for (a, num) in analytic.iter().zip(&numeric) {
            for group in [0..1, 1..4, 4..7] {
                let scale = group.clone().map(|j| num[j].abs()).fold(0.0, f64::max);
                for j in group {
                    worst[kind] = worse(worst[kind], (a[case.n_pass + j] - num[j]).abs() / scale);
                }
            }
        }
    }
    Ok((worst[0], worst[1]))
}

/// The axes the ellipse is drawn in, against doppio: the angle [rad] between tibro's line of sight
/// at the end of the arc and the direction of doppio's own light-time solution from the geocentre
/// (they differ by the motion during the light time, 1e-4 rad), and how far east and north are
/// from the unit vectors of increasing right ascension and declination there.
fn sky_axes(case: &Case) -> Result<f64> {
    let end = case.epoch + case.scenario.arc_days * 86_400.0;
    let [east, north, los] = case.sky_axes()?;
    let eph = &*case.net.eph;
    let earth = eph.state(Body::EARTH, end)?;
    let leg = doppio_model::solve_emission(&case.truth, earth, end, eph, &case.net.opts)?;
    let seen = (leg.emitter.pos - earth.pos).unit();
    let (ra, dec) = seen.to_lon_lat();
    let (d_ra, d_dec) = (1e-6, 1e-6);
    // increasing right ascension and declination, by differences of directions
    let to_east = (Vec3::from_lon_lat(ra + d_ra, dec) - Vec3::from_lon_lat(ra - d_ra, dec)).unit();
    let to_north = (Vec3::from_lon_lat(ra, dec + d_dec) - Vec3::from_lon_lat(ra, dec - d_dec)).unit();
    // the angle between two unit vectors, 0 to pi: a cross product alone is blind to a reversed axis
    let angle = |a: Vec3, b: Vec3| a.cross(b).norm().atan2(a.dot(b));
    Ok(worse(worse(angle(los, seen), angle(east, to_east)), angle(north, to_north)))
}

/// A solution at the end of the arc against a reference state there: the position difference along
/// east, north and the line of sight [km], and six squared errors in units of their formal variance:
/// the position along the major and the minor axis of the sky ellipse and along the line of sight,
/// then the velocity along east, north and the line of sight. The error comes from the estimate
/// propagated again to the end of the arc, not from the matrix the covariance is mapped with: an
/// error in that matrix (the epoch it maps to, a missing column) would cancel in the ratio.
fn on_sky(case: &Case, solved: &Solved, reference: State) -> Result<([f64; 3], [f64; 6])> {
    let end = case.epoch + case.scenario.arc_days * 86_400.0;
    let (sky, axes, at) = (case.sky(&solved.r, None)?, case.sky_axes()?, case.fit().trajectory(&solved.p)?.state(end)?);
    let (km, mm_s) =
        (axes.map(|a| (at.pos - reference.pos).dot(a) / 1e3), axes.map(|a| (at.vel - reference.vel).dot(a) * 1e3));
    // the major axis points at the position angle, from north through east
    let (sin, cos) = sky.ellipse.pa_deg.to_radians().sin_cos();
    let along = [(km[0] * sin + km[1] * cos) / sky.ellipse.a_km, (km[0] * cos - km[1] * sin) / sky.ellipse.b_km];
    let unit = [along[0], along[1], km[2] / sky.sigma_pos_km[2]]
        .into_iter()
        .chain((0..3).map(|k| mm_s[k] / sky.sigma_vel_mm_s[k]));
    let mut squared = [0.0; 6];
    unit.zip(&mut squared).for_each(|(u, s)| *s = u * u);
    Ok((km, squared))
}

/// What the force model costs in a fit, printed and not checked: the campaign of the case observed on
/// the Horizons table itself (no noise, no offsets), then fitted from the table's first row.
fn model_error(case: &Case, eph: &Arc<Kernels>) -> Result<()> {
    let table = TabulatedOrbit::from_horizons(JUICE_2026, eph.clone(), TableOptions::default())?;
    let (net, end) = (&case.net, case.epoch + case.scenario.arc_days * 86_400.0);
    let on_table = |o: &Obs| -> Result<Obs> {
        let value = match o.kind {
            Kind::Doppler { tx, rx, .. } => {
                F_DOWN * (three_way(&net.station(tx), &table, &net.station(rx), o.tt)?.ratio - 1.0)
            }
            Kind::Delay { sta1, sta2 } => {
                C * near_field_delay(&table, &net.station(sta1), &net.station(sta2), o.tt)?.total
            }
        };
        Ok(Obs { value, ..*o })
    };
    let (obs, start) = (case.obs.par_iter().map(on_table).collect::<Result<Vec<_>>>()?, case.truth_params(&[]));
    for (vlbi, label) in [(false, "Doppler only"), (true, "Doppler + VLBI")] {
        let (solved, _) = case.solve(&case.select(&obs, vlbi), &start, &start)?;
        let (km, squared) = on_sky(case, &solved, table.state(end)?)?;
        println!(
            "    {label}: the estimate ends {:.3} km from the table on the sky ({:.2} and {:.2} formal sigma along the major \
             and minor axis) and {:.1} km along the line of sight ({:.2} sigma); fitted SRP scale {:.3}",
            km[0].hypot(km[1]),
            squared[0].sqrt(),
            squared[1].sqrt(),
            km[2].abs(),
            squared[2].sqrt(),
            solved.p[case.n_pass]
        );
    }
    Ok(())
}

/// Kolmogorov-Smirnov distance of a sample from chi-square with 6 degrees of freedom.
pub fn ks_chi2_6(sample: &[f64]) -> f64 {
    let mut x = sample.to_vec();
    x.sort_by(f64::total_cmp);
    let n = x.len() as f64;
    // P(chi2_6 <= x) = 1 - exp(-x/2) (1 + x/2 + x^2/8)
    let cdf = |x: f64| 1.0 - (-0.5 * x).exp() * (1.0 + 0.5 * x + 0.125 * x * x);
    x.iter()
        .enumerate()
        .map(|(i, &v)| (cdf(v) - i as f64 / n).abs().max(((i + 1) as f64 / n - cdf(v)).abs()))
        .fold(0.0, f64::max)
}

/// Run the loops, print the numbers and return them.
pub fn run(eph: &Arc<Kernels>, kernel: String, seeds: usize) -> Result<Qualification> {
    let mut checks = Vec::new();

    println!("1 propagator");
    check(
        &mut checks,
        1,
        "two-body mode vs doppio's Kepler propagator, +-30 d of cruise, relative",
        two_body()?,
        1e-12,
    );
    println!("  replay of Horizons tables from their first row (11 point masses and the Earth's J2), position error:");
    println!(
        "    {:26} {:>5}   {:>22}   {:>36}   {:>40}",
        "target",
        "days",
        "no SRP: max, end [km]",
        "one SRP scale: scale, max, end [km]",
        "that end: along Sun line, across, out [km]"
    );
    let tables = [
        // (target, table, days replayed, spacing of the table's rows [h])
        ("JUICE, Nov 2026", JUICE_2026, 5.0, 1.0),
        ("JUICE, Feb 2027", JUICE_2027, 30.0, 6.0),
        ("ESCAPADE Blue, Feb 2027", ESCAPADE_2027, 14.0, 2.0),
        // stops before a 3300 km step in the table on its 8th day, where two trajectory deliveries meet
        ("Europa Clipper, Feb 2027", CLIPPER_2027, 7.0, 2.0),
        // stops before the trajectory correction manoeuvre of 14 October
        ("ExoMars TGO, Oct 2016", TGO_2016, 10.0, 2.0),
    ];
    let replays: Vec<Replay> =
        tables.par_iter().map(|&(t, text, d, step)| replay(eph, t, text, d, step)).collect::<Result<_>>()?;
    for r in &replays {
        let s = r.srp_end_split_km;
        println!(
            "    {:26} {:5.0}   {:10.3}, {:10.3}   {:10.3}, {:10.4}, {:10.4}   {:12.4}, {:12.4}, {:12.4}",
            r.target, r.days, r.max_km, r.end_km, r.srp_scale, r.srp_max_km, r.srp_end_km, s[0], s[1], s[2]
        );
    }
    let juice = &replays[0];
    println!(
        "    JUICE, Nov 2026: what is left, as a steady acceleration 2 x / t^2: {:.2e} m/s^2 at half time, {:.2e} at the \
         end; the fitted radiation pressure is {:.2e}",
        juice.leftover_accel[0], juice.leftover_accel[1], juice.srp_accel
    );
    // a steady push across the Sun line, which a cannonball cannot make (docs/NOTES.md)
    check(
        &mut checks,
        1,
        "JUICE, 5 d of cruise against Horizons with one fitted SRP scale, max [km]",
        replays[0].srp_max_km,
        1.0,
    );

    // the only arc that comes near the Earth, Earth-centred, 10-s nodes; how near, from the rows of the table
    let flyby = |j2: bool| replay_about(eph, "Europa Clipper", CLIPPER_FLYBY, 1.0, 300.0, Body::EARTH, 10.0, j2);
    let (with, without) = (flyby(true)?, flyby(false)?);
    let table = TabulatedOrbit::from_horizons(CLIPPER_FLYBY, eph.clone(), TableOptions::default())?;
    let rows = (0..=288)
        .map(|k| table.coverage().0 + 300.0 * k as f64)
        .map(|t| Ok(table.state(t)? - eph.state(Body::EARTH, Body::SSB, t)?));
    let low = rows.collect::<Result<Vec<State>>>()?.into_iter().min_by(|a, b| a.pos.norm().total_cmp(&b.pos.norm()));
    let low = low.expect("the table has rows");
    println!(
        "  Europa Clipper through its Earth fly-by of 2026-12-03 (the lowest row of the table: {:.0} km up at {:.1} \
         km/s), 24 h, Earth-centred, one fitted SRP scale: {:.4} km from Horizons at most; without the Earth's J2: \
         {:.3} km",
        (low.pos.norm() - R_EARTH) / 1e3,
        low.vel.norm() / 1e3,
        with.srp_max_km,
        without.srp_max_km
    );
    // what J2 leaves is of the size of the rest of the Earth's field (J3, J4, C22: each 0.2% of J2); not isolated
    check(&mut checks, 1, "Europa Clipper, Earth fly-by, 24 h against Horizons, max [km]", with.srp_max_km, 0.5);
    check(
        &mut checks,
        1,
        "  and J2 is what does it: that error over the error without J2",
        with.srp_max_km / without.srp_max_km,
        0.1,
    );
    let case = Case::new(&Scenario::juice(), eph)?;
    check(
        &mut checks,
        1,
        "JUICE, 5 d: integrated about the Sun against about the barycentre, position [m]",
        two_origins(&case)?,
        1e-2,
    );

    println!("2 derivatives (JUICE, 5 d, full force model, real station geometry)");
    check(
        &mut checks,
        2,
        "transition matrix and SRP sensitivity vs central differences, relative",
        transition(&case)?,
        1e-6,
    );
    let (doppler, delay) = partials(&case)?;
    check(&mut checks, 2, "Doppler partials vs central differences through doppio, relative", doppler, 1e-6);
    check(&mut checks, 2, "near-field delay partials vs central differences through doppio, relative", delay, 1e-6);
    // the orbiter of the sweep: a planet as origin, dense nodes, a 7 h orbit
    let orbiter = Case::new(&sweep_scenario("Mars Express", MEX_2013, 1.0, "CEBREROS", Body::MARS_BARYCENTER), eph)?;
    check(
        &mut checks,
        2,
        "the same transition matrix check on a Mars-centred orbiter, 1 d, relative",
        transition(&orbiter)?,
        1e-6,
    );

    check(
        &mut checks,
        2,
        "axes of the sky ellipse vs doppio's light-time direction and its RA, Dec [rad]",
        sky_axes(&case)?,
        3e-4,
    );

    let n_delay = case.obs.iter().filter(|o| matches!(o.kind, Kind::Delay { .. })).count();
    let n_doppler = (case.obs.len() - n_delay) as f64;
    println!("3 estimator (JUICE, 5 d: {n_doppler} Doppler points in {} passes, {n_delay} delays)", case.n_pass);
    let sigma = case.prior_sigma();
    let n = sigma.len();
    // batch against the sequential filter, both solutions of the default seed
    let (obs, truth, prior) = case.draw(1);
    let mut referee_rows = Vec::new();
    let mut referee = (Vec::new(), Vec::new(), Vec::new());
    // the row of `tibro sweep` for this arc: a covariance analysis at the truth, no noise drawn
    let swept = sweep_row(eph, "JUICE", JUICE_2026, 5.0, "CEBREROS", Body::SSB)?;
    for (vlbi, label) in [(false, "Doppler only"), (true, "Doppler + VLBI")] {
        let used = case.select(&obs, vlbi);
        let (solved, _) = case.solve(&used, &truth, &prior)?;
        let (formal, fitted) = (if vlbi { &swept.with_vlbi } else { &swept.doppler }, case.sky(&solved.r, None)?);
        check(
            &mut checks,
            3,
            format!("the row of `tibro sweep` vs the ellipse of the fit, {label}: axes, relative"),
            worse(
                (formal.ellipse.a_km / fitted.ellipse.a_km - 1.0).abs(),
                (formal.ellipse.b_km / fitted.ellipse.b_km - 1.0).abs(),
            ),
            1e-3,
        );
        // the rows of the last iteration, scaled, and the a priori as right-hand side
        let rows: Mat = (solved.last.partials.iter().zip(&solved.last.residual).zip(&used))
            .map(|((h, y), o)| h.iter().zip(&sigma).map(|(h, s)| h * s / o.sigma).chain([y / o.sigma]).collect())
            .collect();
        let prior_rhs: Vec<f64> = (0..n).map(|i| (prior[i] - solved.last.at[i]) / sigma[i]).collect();
        // a filter against a Householder solve of the same rows: estimate and sigma, in sigma
        let apart = |r: &Mat, z: &[f64], batch: &Mat, step: &[f64]| -> f64 {
            let (s, p, pb) = (solve_upper(r, z), covariance(r), covariance(batch));
            (0..n)
                .map(|i| worse((s[i] - step[i]).abs() / pb[i][i].sqrt(), ((p[i][i] / pb[i][i]).sqrt() - 1.0).abs()))
                .fold(0.0, worse)
        };
        let (third, mut part) = (used.len() / 3, None);
        let (r, z) = sequential(&solved.last, &prior, &sigma, |i, r, z| {
            if i + 1 == third {
                part = Some((r.clone(), z.to_vec()));
            }
        });
        // the history the screen plays, at one point of it: the filter after the first third of the
        // observations against a solve of that third alone
        let (rf, zf) = part.expect("a third of the observations");
        let mut a: Mat =
            (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).chain([prior_rhs[i]]).collect()).collect();
        a.extend_from_slice(&rows[..third]);
        let (rb, zb) = qr(a, n);
        check(
            &mut checks,
            3,
            format!("the filter a third of the way through vs a batch solve of that third, {label}, in sigma"),
            apart(&rf, &zf, &rb, &solve_upper(&rb, &zb)),
            1e-8,
        );
        check(
            &mut checks,
            3,
            format!("batch vs sequential filter, {label}: estimate and sigma, in sigma"),
            apart(&r, &z, &solved.r, &solved.step),
            1e-8,
        );
        if vlbi {
            let p_batch = covariance(&solved.r);
            referee = (prior_rhs, solved.step.clone(), (0..n).map(|i| p_batch[i][i].sqrt()).collect());
            referee_rows = rows;
        }
    }
    // "No offset" in the sweep's second table is an offset pinned to a picohertz. Here the same
    // arc is solved with the offset columns left out of the normal equations.
    let pinned = &offset_sensitivity(eph, "JUICE", JUICE_2026, 5.0, &[0.0])?[0];
    for (vlbi, label, pinned) in [(false, "Doppler only", &pinned.1), (true, "Doppler + VLBI", &pinned.2)] {
        let used = case.select(&case.obs, vlbi);
        let lin = case.fit().linearise(&case.truth_params(&[]), &used)?;
        let mut a: Mat = (0..n).map(|i| (0..=n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        for (h, o) in lin.partials.iter().zip(&used) {
            let weighted = |j: usize| if j < case.n_pass { 0.0 } else { h[j] * sigma[j] / o.sigma };
            a.push((0..n).map(weighted).chain([0.0]).collect());
        }
        let without = case.sky(&qr(a, n).0, None)?.ellipse;
        check(
            &mut checks,
            3,
            format!(
                "the sweep's \"no offset\" vs normal equations without the offset columns, {label}: axes, relative"
            ),
            worse((pinned.ellipse.a_km / without.a_km - 1.0).abs(), (pinned.ellipse.b_km / without.b_km - 1.0).abs()),
            1e-6,
        );
    }

    // consistency over many realisations: each seed draws its own noise, offsets and a priori
    struct Run {
        /// Squared state error in units of its covariance: Doppler only, with VLBI.
        nees: [f64; 2],
        /// What [`on_sky`] returns second, for the same two.
        sky: [[f64; 6]; 2],
        /// Post-fit Doppler residuals of the fit with VLBI: rms in sigma, lag-1 autocorrelation.
        rms: f64,
        lag1: f64,
    }
    let truth_end = case.truth.state(case.epoch + case.scenario.arc_days * 86_400.0)?;
    let runs: Vec<Run> = (0..seeds as u64)
        .into_par_iter()
        .map(|seed| {
            let (obs, truth, prior) = case.draw(1000 + seed);
            let (doppler, nees_d) = case.solve(&case.select(&obs, false), &truth, &prior)?;
            let (solved, nees_v) = case.solve(&obs, &truth, &prior)?;
            // post-fit Doppler residuals of the Doppler + VLBI fit, in units of their sigma
            let post = case.fit().linearise(&solved.p, &obs)?;
            let unit: Vec<f64> = post
                .residual
                .iter()
                .zip(&obs)
                .filter(|(_, o)| matches!(o.kind, Kind::Doppler { .. }))
                .map(|(y, o)| y / o.sigma)
                .collect();
            let power: f64 = unit.iter().map(|x| x * x).sum();
            Ok(Run {
                nees: [nees_d, nees_v],
                sky: [on_sky(&case, &doppler, truth_end)?.1, on_sky(&case, &solved, truth_end)?.1],
                rms: (power / unit.len() as f64).sqrt(),
                lag1: unit.windows(2).map(|w| w[0] * w[1]).sum::<f64>() / power,
            })
        })
        .collect::<Result<_>>()?;
    let count = runs.len() as f64;
    let mean = |f: &dyn Fn(&Run) -> f64| runs.iter().map(f).sum::<f64>() / count;
    let (nees_doppler, nees_vlbi): (Vec<f64>, Vec<f64>) = runs.iter().map(|r| (r.nees[0], r.nees[1])).unzip();
    // the mean of n chi-square(6) variables has sigma sqrt(12/n); the 1% point of the KS distance is 1.63/sqrt(n)
    let (mean_tol, ks_tol) = (3.0 * (12.0 / count).sqrt(), 1.63 / count.sqrt());
    for (k, (label, nees)) in [("Doppler only", &nees_doppler), ("Doppler + VLBI", &nees_vlbi)].into_iter().enumerate()
    {
        let m = mean(&|r| r.nees[k]);
        println!(
            "  {label}: mean squared state error in units of its covariance over {seeds} seeds: {m:.3} (expected 6)"
        );
        check(&mut checks, 3, format!("  |mean - 6|, {label} (3 sigma of the mean)"), (m - 6.0).abs(), mean_tol);
        check(
            &mut checks,
            3,
            format!("  Kolmogorov-Smirnov distance from chi-square(6), {label} (1% point)"),
            ks_chi2_6(nees),
            ks_tol,
        );
        // the ellipse of the pictures, axis by axis: a chi-square(1) each, sigma of the mean sqrt(2/n)
        let (major, minor) = (mean(&|r| r.sky[k][0]), mean(&|r| r.sky[k][1]));
        println!(
            "  {label}: mean squared sky error along the major and minor axis of the ellipse, in units of their \
             variance: {major:.3}, {minor:.3} (expected 1)"
        );
        check(
            &mut checks,
            3,
            format!("  the worse of |mean - 1| along the two axes of the sky ellipse, {label} (3 sigma)"),
            worse((major - 1.0).abs(), (minor - 1.0).abs()),
            3.0 * (2.0 / count).sqrt(),
        );
        let sight = mean(&|r| r.sky[k][2]);
        println!("  {label}: the same along the line of sight: {sight:.3} (expected 1)");
        check(
            &mut checks,
            3,
            format!("  |mean - 1| along the line of sight, {label} (3 sigma)"),
            (sight - 1.0).abs(),
            3.0 * (2.0 / count).sqrt(),
        );
        let v = [3, 4, 5].map(|a| mean(&|r| r.sky[k][a]));
        println!(
            "  {label}: the same for the velocity along east, north and the line of sight: {:.3}, {:.3}, {:.3} (expected 1)",
            v[0], v[1], v[2]
        );
        check(
            &mut checks,
            3,
            format!("  the worst of |mean - 1| of those three, {label} (3 sigma)"),
            v.iter().fold(0.0, |w, m| worse(w, (m - 1.0).abs())),
            3.0 * (2.0 / count).sqrt(),
        );
    }
    println!(
        "  post-fit Doppler residuals over {seeds} seeds: rms {:.4} of the injected sigma, lag-1 autocorrelation {:+.5}",
        mean(&|r| r.rms),
        mean(&|r| r.lag1)
    );
    // 3 sigma of the mean, plus what fitting n parameters takes out of N residuals (n/2N and n/N)
    let fitted = n as f64 / n_doppler;
    check(
        &mut checks,
        3,
        "  |rms / sigma - 1| of post-fit Doppler residuals, mean over seeds",
        (mean(&|r| r.rms) - 1.0).abs(),
        3.0 / (2.0 * n_doppler * count).sqrt() + 0.5 * fitted,
    );
    check(
        &mut checks,
        3,
        "  |lag-1 autocorrelation| of post-fit Doppler residuals, mean over seeds",
        mean(&|r| r.lag1).abs(),
        3.0 / (n_doppler * count).sqrt() + fitted,
    );
    println!("  the force model in a fit: JUICE, 5 d, fitted to noise-free tracking of the Horizons table itself");
    model_error(&case, eph)?;

    // for the referee: the truth orbit of the case at a few times, and its force model
    let seconds: Vec<f64> = (0..=5).map(|d| d as f64 * 86_400.0).collect();
    let states = seconds
        .iter()
        .map(|&t| {
            let s = case.truth.point(case.epoch + t)?.rel;
            Ok([s.pos.x, s.pos.y, s.pos.z, s.vel.x, s.vel.y, s.vel.z])
        })
        .collect::<Result<_>>()?;
    let j2 = &case.forces.harmonics[0];
    let pole = (j2.frame)(case.epoch).row(2).to_array();
    let referee = Referee {
        kernel,
        et0: case.epoch.j2000_seconds(),
        x0: [case.x0.pos.x, case.x0.pos.y, case.x0.pos.z, case.x0.vel.x, case.x0.vel.y, case.x0.vel.z],
        bodies: case.forces.bodies.iter().map(|&b| Ok((b.0, case.forces.eph.gm(b)?))).collect::<Result<_>>()?,
        srp: case.forces.srp,
        j2: (j2.gm, j2.radius, -j2.c[2][0], pole),
        seconds,
        states,
        rows: referee_rows,
        prior_rhs: referee.0,
        step: referee.1,
        sigma: referee.2,
    };
    Ok(Qualification { checks, replays, nees_doppler, nees_vlbi, referee })
}
