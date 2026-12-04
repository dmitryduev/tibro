//! Numerical propagation of a spacecraft with its state-transition matrix and the sensitivity to
//! the SRP scale, and the result as a doppio `Worldline`.
//!
//! Integrated together: `y = [r, v, Phi (6x6, row-major), s (6)]`, 48 numbers, with
//! `dPhi/dt = A Phi`, `ds/dt = A s + [0, da/dk]`, `A = [[0, I], [da/dr, 0]]`. Dormand-Prince 5(4)
//! with step control on the state, stepping exactly onto a regular grid of nodes; between nodes
//! everything is a cubic Hermite polynomial on the stored values and derivatives.

use std::sync::Arc;

use doppio_core::{Epoch, Error, Result, State, Tdb, Vec3, Worldline};

use crate::force::Forces;

const NY: usize = 48;
type Y = [f64; NY];

/// 6x6 matrix, row-major.
pub type M6 = [[f64; 6]; 6];

/// Options of [`propagate`].
#[derive(Clone, Copy, Debug)]
pub struct PropOptions {
    /// Spacing of the stored nodes [s]. The Hermite interpolation error grows as its 4th power:
    /// at 600 s the interpolation adds less than 1e-6 m in cruise, an orbiter near pericentre wants 10 s.
    pub node_step: f64,
    /// Relative tolerance of a step on |r| and |v|.
    pub rtol: f64,
}

impl Default for PropOptions {
    fn default() -> Self {
        PropOptions { node_step: 600.0, rtol: 1e-13 }
    }
}

/// One point of a trajectory.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    /// State relative to the origin of the force model [m, m/s].
    pub rel: State,
    /// d(state at this time)/d(state at the epoch).
    pub phi: M6,
    /// d(state at this time)/d(SRP scale).
    pub srp: [f64; 6],
}

/// A propagated arc.
pub struct Trajectory {
    pub forces: Arc<Forces>,
    /// Epoch of the initial state.
    pub epoch: Epoch<Tdb>,
    pub srp_scale: f64,
    /// Node times [s from `epoch`], increasing, with values and derivatives of `y`.
    t: Vec<f64>,
    y: Vec<Y>,
    dy: Vec<Y>,
}

fn rhs(f: &Forces, epoch: Epoch<Tdb>, srp_scale: f64, t: f64, y: &Y) -> Result<Y> {
    let acc = f.accel(epoch + t, Vec3::new(y[0], y[1], y[2]), srp_scale)?;
    let g = acc.da_dr.0;
    let mut d = [0.0; NY];
    d[..3].copy_from_slice(&y[3..6]);
    d[3..6].copy_from_slice(&acc.a.to_array());
    // Phi: rows 0..3 are positions, 3..6 velocities; column j of Phi obeys the same linear system
    for j in 0..6 {
        for i in 0..3 {
            d[6 + 6 * i + j] = y[6 + 6 * (i + 3) + j];
            d[6 + 6 * (i + 3) + j] = (0..3).map(|k| g[i][k] * y[6 + 6 * k + j]).sum();
        }
    }
    let da = acc.da_dsrp.to_array();
    for i in 0..3 {
        d[42 + i] = y[45 + i];
        d[45 + i] = (0..3).map(|k| g[i][k] * y[42 + k]).sum::<f64>() + da[i];
    }
    Ok(d)
}

// Dormand & Prince (1980), J. Comp. Appl. Math. 6, 19: the 5(4) pair with first-same-as-last
const A: [[f64; 6]; 6] = [
    [1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
    [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
    [19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0],
    [9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0],
    [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
];
const C: [f64; 6] = [1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
/// 5th-order weights minus 4th-order weights.
const E: [f64; 7] = [
    35.0 / 384.0 - 5179.0 / 57600.0,
    0.0,
    500.0 / 1113.0 - 7571.0 / 16695.0,
    125.0 / 192.0 - 393.0 / 640.0,
    -2187.0 / 6784.0 + 92097.0 / 339200.0,
    11.0 / 84.0 - 187.0 / 2100.0,
    -1.0 / 40.0,
];

/// Propagate `x0` (relative to `forces.center`, at `epoch`) over `[span.0, span.1]` seconds from
/// the epoch (`span.0 <= 0 <= span.1`).
pub fn propagate(
    forces: &Arc<Forces>,
    epoch: Epoch<Tdb>,
    x0: State,
    srp_scale: f64,
    span: (f64, f64),
    opts: PropOptions,
) -> Result<Trajectory> {
    if !(span.0 <= 0.0 && span.1 >= 0.0 && span.1 > span.0) {
        return Err(Error::Other(format!("propagation span {span:?} must contain the epoch")));
    }
    let positive = |x: f64| x > 0.0 && x.is_finite();
    if !(span.0.is_finite() && span.1.is_finite() && positive(opts.node_step) && positive(opts.rtol)) {
        let what = format!("propagation wants a finite span, node spacing and tolerance, not {span:?}, {opts:?}");
        return Err(Error::Other(what));
    }
    let f = |t: f64, y: &Y| rhs(forces, epoch, srp_scale, t, y);
    let mut y0 = [0.0; NY];
    y0[..3].copy_from_slice(&x0.pos.to_array());
    y0[3..6].copy_from_slice(&x0.vel.to_array());
    for i in 0..6 {
        y0[6 + 7 * i] = 1.0;
    }
    let d0 = f(0.0, &y0)?;
    let mut nodes = vec![(0.0, y0, d0)];
    for dir in [-1.0, 1.0] {
        let end = if dir < 0.0 { span.0 } else { span.1 };
        let n = (end.abs() / opts.node_step).ceil() as usize;
        let (mut t, mut y, mut k1, mut h) = (0.0, y0, d0, dir * opts.node_step);
        for i in 1..=n {
            // the last node is the end of the span itself
            let target = if i == n { end } else { dir * i as f64 * opts.node_step };
            while (target - t) * dir > 0.0 {
                let last = (target - t).abs() <= h.abs() * (1.0 + 1e-9);
                let step = if last { target - t } else { h };
                let mut k = [k1; 7];
                let mut yn = y;
                for s in 0..6 {
                    yn = y;
                    for (j, kj) in k.iter().enumerate().take(s + 1) {
                        if A[s][j] != 0.0 {
                            for (a, b) in yn.iter_mut().zip(kj) {
                                *a += step * A[s][j] * b;
                            }
                        }
                    }
                    k[s + 1] = f(t + C[s] * step, &yn)?;
                }
                // error of the state, relative to |r| and |v|
                let mut err = [0.0f64; 2];
                let mut scale = [0.0f64; 2];
                for c in 0..6 {
                    let e: f64 = (0..7).map(|j| E[j] * k[j][c]).sum::<f64>() * step;
                    err[c / 3] += e * e;
                    scale[c / 3] += y[c].abs().max(yn[c].abs()).powi(2);
                }
                let ratio = (err[0] / scale[0]).max(err[1] / scale[1]).sqrt() / opts.rtol;
                if !ratio.is_finite() {
                    // a NaN would never be accepted and never shrink the step: say so instead
                    return Err(Error::Convergence(format!(
                        "propagator: the state is not finite at {t} s from the epoch"
                    )));
                }
                if ratio <= 1.0 {
                    (t, y, k1) = (if last { target } else { t + step }, yn, k[6]);
                }
                // ponytail: plain step control (no PI filter); steps are bounded by the node spacing
                let factor = if ratio > 0.0 { (0.9 * ratio.powf(-0.2)).clamp(0.2, 5.0) } else { 5.0 };
                // a step cut short to land on a node says nothing about the step the dynamics allow
                let proposed = (step * factor).abs();
                h = (if last && ratio <= 1.0 { proposed.max(h.abs()) } else { proposed }).min(opts.node_step) * dir;
                if h.abs() < 1e-6 {
                    return Err(Error::Convergence(format!("propagator step collapsed at {t} s from the epoch")));
                }
            }
            nodes.push((t, y, k1));
        }
    }
    nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut tr = Trajectory { forces: forces.clone(), epoch, srp_scale, t: vec![], y: vec![], dy: vec![] };
    for (t, y, dy) in nodes {
        tr.t.push(t);
        tr.y.push(y);
        tr.dy.push(dy);
    }
    Ok(tr)
}

impl Trajectory {
    /// First and last node [s from the epoch].
    pub fn span(&self) -> (f64, f64) {
        (self.t[0], self.t[self.t.len() - 1])
    }

    fn interpolate(&self, tdb: Epoch<Tdb>) -> Result<Y> {
        let x = tdb - self.epoch;
        let (lo, hi) = self.span();
        if !(lo..=hi).contains(&x) {
            return Err(Error::out_of_range(
                "trajectory",
                format!("{tdb} is outside the propagated arc ({} .. {})", self.epoch + lo, self.epoch + hi),
            ));
        }
        let i = self.t.partition_point(|&t| t <= x).clamp(1, self.t.len() - 1);
        let (h, u) = (self.t[i] - self.t[i - 1], (x - self.t[i - 1]) / (self.t[i] - self.t[i - 1]));
        let (h00, h10) = ((1.0 + 2.0 * u) * (1.0 - u) * (1.0 - u), u * (1.0 - u) * (1.0 - u));
        let (h01, h11) = (u * u * (3.0 - 2.0 * u), u * u * (u - 1.0));
        let mut out = [0.0; NY];
        for (k, o) in out.iter_mut().enumerate() {
            *o = h00 * self.y[i - 1][k] + h * h10 * self.dy[i - 1][k] + h01 * self.y[i][k] + h * h11 * self.dy[i][k];
        }
        Ok(out)
    }

    /// State relative to the origin with its partials at `tdb`.
    pub fn point(&self, tdb: Epoch<Tdb>) -> Result<Point> {
        let y = self.interpolate(tdb)?;
        let mut phi = [[0.0; 6]; 6];
        for (i, row) in phi.iter_mut().enumerate() {
            row.copy_from_slice(&y[6 + 6 * i..12 + 6 * i]);
        }
        let mut srp = [0.0; 6];
        srp.copy_from_slice(&y[42..48]);
        Ok(Point { rel: State { pos: Vec3::new(y[0], y[1], y[2]), vel: Vec3::new(y[3], y[4], y[5]) }, phi, srp })
    }

    /// Barycentric acceleration [m/s^2] at `tdb`, from the force model itself.
    pub fn acceleration(&self, tdb: Epoch<Tdb>) -> Result<Vec3> {
        let r = self.point(tdb)?.rel.pos;
        Ok(self.forces.accel(tdb, r, self.srp_scale)?.a + self.forces.origin(tdb)?.1)
    }
}

impl Worldline for Trajectory {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        Ok(self.forces.origin(tdb)?.0 + self.point(tdb)?.rel)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use doppio_core::{Body, Ephemeris};
    use doppio_model::mock::{MockBody, MockEphemeris};

    /// A lone Sun at rest at the barycentre: the force model reduces to the two-body problem.
    fn lone_sun() -> (Arc<Forces>, f64, Epoch<Tdb>) {
        let epoch = Epoch::<Tdb>::from_ymd(2026, 11, 21, 0.0);
        let gm = doppio_core::constants::GM_SUN;
        let sun =
            MockBody { body: Body::SUN, gm, parent: None, radius: 0.0, rate: 0.0, phase: 0.0, incl: 0.0, node: 0.0 };
        let eph: Arc<dyn Ephemeris> = Arc::new(MockEphemeris::new(vec![sun], epoch, 0.0));
        let forces = Forces { eph, center: Body::SUN, bodies: vec![Body::SUN], harmonics: vec![], srp: 0.0 };
        (Arc::new(forces), gm, epoch)
    }

    fn cruise() -> State {
        State { pos: Vec3::new(1.1e11, -9.0e10, 2.0e10), vel: Vec3::new(1.9e4, 2.4e4, -3.0e3) }
    }

    #[test]
    fn two_body_matches_doppio_kepler() {
        let (forces, gm, epoch) = lone_sun();
        let days = 30.0 * 86_400.0;
        let tr = propagate(&forces, epoch, cruise(), 1.0, (-days, days), PropOptions::default()).unwrap();
        for dt in [-days, -1.234e5, 777.0, 0.5 * days, days] {
            let (num, exact) = (tr.point(epoch + dt).unwrap().rel, doppio_ephem::two_body(gm, cruise(), dt).unwrap());
            let (dr, dv) =
                ((num.pos - exact.pos).norm() / exact.pos.norm(), (num.vel - exact.vel).norm() / exact.vel.norm());
            assert!(dr < 2e-13 && dv < 2e-13, "dt {dt}: {dr:e} {dv:e}");
        }
    }

    #[test]
    fn options_that_cannot_work_are_refused() {
        let (forces, _, epoch) = lone_sun();
        let refused = |span, node_step, rtol| {
            propagate(&forces, epoch, cruise(), 1.0, span, PropOptions { node_step, rtol }).is_err()
        };
        assert!(refused((0.0, f64::INFINITY), 600.0, 1e-13) && refused((0.0, 1e5), 0.0, 1e-13));
        assert!(refused((0.0, 1e5), f64::NAN, 1e-13) && refused((0.0, 1e5), 600.0, -1.0));
        assert!(refused((f64::NEG_INFINITY, 0.0), 600.0, 1e-13));
        assert!(!refused((0.0, 1e5), 600.0, 1e-13));
    }

    #[test]
    fn transition_matrix_matches_finite_differences() {
        let (forces, gm, epoch) = lone_sun();
        let dt = 20.0 * 86_400.0;
        let phi = propagate(&forces, epoch, cruise(), 1.0, (0.0, dt), PropOptions::default())
            .unwrap()
            .point(epoch + dt)
            .unwrap()
            .phi;
        let x0 = cruise();
        for j in 0..6 {
            let step = if j < 3 { 1e5 } else { 1e-2 };
            let shifted = |sign: f64| {
                let mut a = [x0.pos.x, x0.pos.y, x0.pos.z, x0.vel.x, x0.vel.y, x0.vel.z];
                a[j] += sign * step;
                let s = State { pos: Vec3::new(a[0], a[1], a[2]), vel: Vec3::new(a[3], a[4], a[5]) };
                doppio_ephem::two_body(gm, s, dt).unwrap()
            };
            let (p, m) = (shifted(1.0), shifted(-1.0));
            let col = [(p.pos - m.pos).to_array(), (p.vel - m.vel).to_array()].concat();
            for i in 0..6 {
                let fd = col[i] / (2.0 * step);
                // rows of positions and of velocities have their own magnitudes: an entry is compared
                // with the largest of its block
                let scale = (0..3).map(|k| phi[3 * (i / 3) + k][j].abs()).fold(0.0, f64::max);
                let rel = (phi[i][j] - fd).abs() / scale;
                assert!(rel < 1e-7, "Phi[{i}][{j}] = {} vs {fd} ({rel:e})", phi[i][j]);
            }
        }
    }
}
