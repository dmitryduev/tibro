//! The estimators: batch least squares with an a priori, and a sequential square-root information
//! filter over the same partials.
//!
//! Estimated: the spacecraft state at the epoch, the SRP scale, and one constant Doppler offset
//! per tracking pass. Parameter order: `[bias of pass 0.., SRP scale, x, y, z, vx, vy, vz]`, the
//! state last, so that the lower-right 6x6 block of the triangular factor is the square-root
//! information of the state with everything else marginalised.
//!
//! Both work in parameters scaled by their a priori sigma, `u = (p - prior) / sigma`, where the a
//! priori is the identity. The batch stacks `[I; H]` and triangularises it by Householder
//! reflections (Gauss-Newton until the step is a small fraction of the formal sigma). The
//! sequential filter starts from the a priori and folds the same rows in one at a time, in time
//! order, by Givens rotations (Bierman 1977); it estimates the epoch state, there is no process
//! noise, and it is linearised about the trajectory the batch converged to.

use std::sync::Arc;

use doppio_core::{Epoch, Error, Result, State, Tdb, Vec3};
use rayon::prelude::*;

use crate::force::Forces;
use crate::linalg::{Mat, covariance, fold, qr, solve_upper};
use crate::obs::{Kind, Network, Obs, row};
use crate::prop::{PropOptions, Trajectory, propagate};

/// A Gauss-Newton step shorter than this, in units of the formal sigma, ends the iteration.
/// Not smaller: doppio's Doppler ratio is an f64 near 1, so a computed frequency is rounded at
/// 1e-16 of 8.4 GHz, 1e-6 Hz, 5e-4 of a 2 mHz noise; over a dozen parameters that alone moves the
/// solution by about 2e-3 sigma from one iteration to the next.
pub const STEP_TOL: f64 = 1e-2;

/// Steps shorter than this that no longer halve have reached the floor of the arithmetic, and end
/// the iteration too. Twelve thousand measured points at a few mHz make the formal sigma finer
/// than a frequency near 8.4 GHz is computed: the steps of such a fit settle at 0.003 to 0.02 of
/// a sigma and wander there (measured on the Mars Express passes of `examples/`).
pub const STALL: f64 = 0.1;

/// What is being fitted: the dynamics, the stations and the arc.
pub struct Fit<'a> {
    pub net: &'a Network,
    pub forces: &'a Arc<Forces>,
    /// Epoch of the estimated state.
    pub epoch: Epoch<Tdb>,
    /// Propagated span [s from the epoch]; must cover every observation and its light time.
    pub span: (f64, f64),
    pub prop: PropOptions,
    /// Number of tracking passes, each with its own Doppler offset.
    pub n_pass: usize,
}

/// Observations compared with one trajectory.
pub struct Linearised {
    /// The parameters it was computed at.
    pub at: Vec<f64>,
    pub trajectory: Arc<Trajectory>,
    /// Observed minus computed, in the unit of each observation.
    pub residual: Vec<f64>,
    /// d(computed)/d(parameters), one row per observation.
    pub partials: Mat,
    /// 1-sigma of the noise each observation is weighted with, in its unit.
    pub noise: Vec<f64>,
}

impl Fit<'_> {
    /// Number of estimated parameters.
    pub fn n(&self) -> usize {
        self.n_pass + 7
    }

    /// Parameters from a state [m, m/s], an SRP scale and Doppler offsets [Hz].
    pub fn pack(&self, x: State, srp: f64, bias: &[f64]) -> Vec<f64> {
        let mut p = bias.to_vec();
        p.resize(self.n_pass, 0.0);
        p.extend([srp, x.pos.x, x.pos.y, x.pos.z, x.vel.x, x.vel.y, x.vel.z]);
        p
    }

    pub fn trajectory(&self, p: &[f64]) -> Result<Trajectory> {
        let s = &p[self.n_pass..];
        let x = State { pos: Vec3::new(s[1], s[2], s[3]), vel: Vec3::new(s[4], s[5], s[6]) };
        propagate(self.forces, self.epoch, x, s[0], self.span, self.prop)
    }

    /// Residuals and partials of `obs` for the parameters `p`.
    pub fn linearise(&self, p: &[f64], obs: &[Obs]) -> Result<Linearised> {
        let trajectory = Arc::new(self.trajectory(p)?);
        let rows: Vec<(f64, Vec<f64>)> = obs
            .par_iter()
            .map(|o| {
                let r = row(self.net, o.kind, &trajectory, o.tt)?;
                let at = trajectory.point(r.t_sc)?;
                let mut h = vec![0.0; self.n()];
                let mut computed = r.computed;
                if let Kind::Doppler { pass, .. } = o.kind {
                    h[pass] = 1.0;
                    computed += p[pass];
                }
                h[self.n_pass] = (0..6).map(|i| r.d_state[i] * at.srp[i]).sum();
                for j in 0..6 {
                    h[self.n_pass + 1 + j] = (0..6).map(|i| r.d_state[i] * at.phi[i][j]).sum();
                }
                Ok((o.value - computed, h))
            })
            .collect::<Result<_>>()?;
        let (residual, partials) = rows.into_iter().unzip();
        Ok(Linearised { at: p.to_vec(), trajectory, residual, partials, noise: obs.iter().map(|o| o.sigma).collect() })
    }
}

/// A solved fit.
pub struct Solved {
    /// The estimate.
    pub p: Vec<f64>,
    /// Square-root information of the scaled parameters `(p - prior) / sigma`, upper triangular.
    pub r: Mat,
    /// Gauss-Newton iterations taken.
    pub iterations: usize,
    /// The residuals at the a priori, before the first step.
    pub pre: Vec<f64>,
    /// The last linearisation (at the parameters before the final step) and that step in scaled
    /// parameters: what the sequential filter is compared with.
    pub last: Linearised,
    pub step: Vec<f64>,
}

impl Solved {
    /// Formal covariance of the parameters, given the a priori sigmas the fit was scaled with.
    pub fn covariance(&self, sigma: &[f64]) -> Mat {
        let mut p = covariance(&self.r);
        for (i, row) in p.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x *= sigma[i] * sigma[j];
            }
        }
        p
    }
}

/// The rows of the scaled problem at one linearisation: `(h * sigma_prior / sigma_obs, residual / sigma_obs)`.
fn scaled<'a>(lin: &'a Linearised, sigma: &'a [f64]) -> impl Iterator<Item = (Vec<f64>, f64)> + 'a {
    lin.partials
        .iter()
        .zip(&lin.residual)
        .zip(&lin.noise)
        .map(move |((h, y), noise)| (h.iter().zip(sigma).map(|(h, s)| h * s / noise).collect::<Vec<_>>(), y / noise))
}

/// Batch least squares: Gauss-Newton from the a priori `prior` with 1-sigma `sigma`, until a step
/// is below [`STEP_TOL`] of the formal uncertainty in every direction, or below [`STALL`] and no
/// longer shrinking; twelve iterations without that is an error. `linearise` compares the observations with the trajectory of the parameters it
/// is given: [`Fit::linearise`] for tibro's own observables, or a caller's own (`crate::fit` takes
/// the computed values from doppio's pipeline).
pub fn batch(linearise: impl Fn(&[f64]) -> Result<Linearised>, prior: &[f64], sigma: &[f64]) -> Result<Solved> {
    let n = prior.len();
    let (mut p, mut pre, mut previous) = (prior.to_vec(), Vec::new(), f64::INFINITY);
    for iterations in 1.. {
        let lin = linearise(&p)?;
        if iterations == 1 {
            pre = lin.residual.clone();
        }
        // the a priori as n equations u = 0, written for the step: du = -(p - prior)/sigma
        let mut a: Mat = (0..n)
            .map(|i| {
                let mut row = vec![0.0; n + 1];
                row[i] = 1.0;
                row[n] = (prior[i] - p[i]) / sigma[i];
                row
            })
            .collect();
        a.extend(scaled(&lin, sigma).map(|(mut h, y)| {
            h.push(y);
            h
        }));
        let (r, z) = qr(a, n);
        let step = solve_upper(&r, &z);
        for i in 0..n {
            p[i] += sigma[i] * step[i];
        }
        // |z| is the length of the step in units of the formal sigma
        let length = z.iter().map(|x| x * x).sum::<f64>().sqrt();
        if length < STEP_TOL || (length < STALL && length > 0.5 * previous) {
            return Ok(Solved { p, r, iterations, pre, last: lin, step });
        }
        previous = length;
        if iterations == 12 {
            return Err(Error::Convergence(format!("batch fit: step still {length:.1e} sigma after 12 iterations")));
        }
    }
    unreachable!()
}

/// The sequential filter over one linearisation: starts from the a priori and takes the
/// observations in the order given. After each observation `watch` sees its index, the
/// triangular factor and the right-hand side; `solve_upper` of the two is the step so far.
pub fn sequential(
    lin: &Linearised,
    prior: &[f64],
    sigma: &[f64],
    mut watch: impl FnMut(usize, &Mat, &[f64]),
) -> (Mat, Vec<f64>) {
    let n = prior.len();
    let mut r: Mat = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
    let mut z: Vec<f64> = (0..n).map(|i| (prior[i] - lin.at[i]) / sigma[i]).collect();
    for (i, (h, y)) in scaled(lin, sigma).enumerate() {
        fold(&mut r, &mut z, h, y);
        watch(i, &r, &z);
    }
    (r, z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::obs::tests::mock;
    use doppio_core::Tt;

    /// One parameter, seen once at 5 with unit noise, whose computed value jitters by 0.02 from
    /// one call to the next: the steps settle at 0.04 of a sigma, above [`STEP_TOL`], and stay.
    #[test]
    fn steps_that_stop_shrinking_end_the_iteration() {
        let (_, forces, epoch, x0) = mock();
        let arc = Arc::new(propagate(&forces, epoch, x0, 1.0, (0.0, 600.0), PropOptions::default()).unwrap());
        let calls = std::cell::Cell::new(0);
        let linearise = |p: &[f64]| -> Result<Linearised> {
            calls.set(calls.get() + 1);
            let jitter = if calls.get() % 2 == 0 { 0.02 } else { -0.02 };
            Ok(Linearised {
                at: p.to_vec(),
                trajectory: arc.clone(),
                residual: vec![5.0 - p[0] + jitter],
                partials: vec![vec![1.0]],
                noise: vec![1.0],
            })
        };
        let solved = batch(linearise, &[0.0], &[1e3]).unwrap();
        assert!(solved.iterations == 3 && (solved.p[0] - 5.0).abs() < 0.05, "{} {:?}", solved.iterations, solved.p);
    }

    /// Noise-free Doppler and delays over two days of the mock cruise.
    fn campaign(fit: &Fit, truth: &[f64]) -> Vec<Obs> {
        let tt0 = Epoch::<Tt>::new(fit.epoch.day(), fit.epoch.sec());
        let mut obs = Vec::new();
        for k in 0..96 {
            let pass = k / 48;
            obs.push(Obs {
                kind: Kind::Doppler { tx: 0, rx: 0, pass },
                tt: tt0 + 3600.0 + 1800.0 * k as f64,
                value: 0.0,
                sigma: 2e-3,
            });
        }
        for k in 0..4 {
            for sta2 in [1, 2] {
                obs.push(Obs {
                    kind: Kind::Delay { sta1: 0, sta2 },
                    tt: tt0 + 7200.0 + 40_000.0 * k as f64,
                    value: 0.0,
                    sigma: 0.04,
                });
            }
        }
        obs.sort_by(|a, b| (a.tt - b.tt).total_cmp(&0.0));
        let exact = fit.linearise(truth, &obs).unwrap();
        for (o, y) in obs.iter_mut().zip(&exact.residual) {
            o.value = -y;
        }
        obs
    }

    #[test]
    fn batch_recovers_the_truth_and_the_filter_agrees() {
        let (net, forces, epoch, x0) = mock();
        let fit = Fit {
            net: &net,
            forces: &forces,
            epoch,
            span: (-600.0, 2.1 * 86_400.0),
            prop: PropOptions::default(),
            n_pass: 2,
        };
        let truth = fit.pack(x0, 1.0, &[1.5e-3, -0.8e-3]);
        let obs = campaign(&fit, &truth);
        // start 3000 km and 3 m/s away, with a loose a priori
        let mut prior = truth.clone();
        for (i, d) in [0.0, 0.0, 0.2, 3e6, -2e6, 1e6, 3.0, -1.0, 2.0].into_iter().enumerate() {
            prior[i] += d;
        }
        let sigma = [3e-3, 3e-3, 0.5, 1e7, 1e7, 1e7, 10.0, 10.0, 10.0];
        let solved = batch(|p| fit.linearise(p, &obs), &prior, &sigma).unwrap();
        let cov = solved.covariance(&sigma);
        // noise-free data: the estimate is the truth to a small fraction of the formal sigma (the a
        // priori pulls it away by about (sigma / sigma_prior)^2 of the a priori offset)
        for i in 0..fit.n() {
            let off = (solved.p[i] - truth[i]).abs() / cov[i][i].sqrt();
            assert!(off < 0.05, "parameter {i}: {off} sigma off after {} iterations", solved.iterations);
        }
        // the filter over the same linearisation ends where the batch does
        let (r, z) = sequential(&solved.last, &prior, &sigma, |_, _, _| {});
        let (step, p_seq) = (solve_upper(&r, &z), covariance(&r));
        let p_batch = covariance(&solved.r);
        for i in 0..fit.n() {
            assert!((step[i] - solved.step[i]).abs() / p_batch[i][i].sqrt() < 1e-8, "step {i}");
            assert!((p_seq[i][i] / p_batch[i][i] - 1.0).abs() < 1e-8, "variance {i}");
        }
    }
}
