//! Observables and their partials with respect to the spacecraft state.
//!
//! Two observables are doppio's own: the instantaneous two/three-way Doppler ratio
//! (`doppio_model::three_way`) and the near-field VLBI delay (`doppio_model::near_field_delay`).
//! The delay partial is doppio's analytic near-field Jacobian; the Doppler partial is new here.
//! The third is what phase-referenced imaging delivers, an offset on the sky from a reference
//! orbit ([`sky`]): plain geometry.
//!
//! A partial is taken with respect to a variation `(dx, dv)` of the trajectory at the epoch `t_sc`
//! at which the signal leaves (or is transponded by) the spacecraft: the estimator chains it with
//! the state-transition matrix at `t_sc`.

use std::sync::Arc;

use doppio_core::constants::{C, MAS};
use doppio_core::{Body, Ephemeris, Epoch, GroundSite, Result, Tdb, Tt, Vec3, Worldline};
use doppio_model::uvw::sky_basis;
use doppio_model::{ModelOptions, Terrestrial, delay_partials, near_field_delay, three_way};

use crate::prop::Trajectory;

/// Reference downlink frequency [Hz]: an X-band uplink of 7166 MHz times the turnaround ratio
/// 880/749. Doppler observables are `F_DOWN * (ratio - 1)`.
pub const F_DOWN: f64 = 7.166e9 * 880.0 / 749.0;

/// Ground stations sharing one ephemeris and one set of doppio model options.
pub struct Network {
    pub eph: Arc<dyn Ephemeris>,
    pub opts: ModelOptions,
    pub names: Vec<String>,
    pub sites: Vec<Box<dyn GroundSite>>,
}

impl Network {
    pub fn station(&self, i: usize) -> Terrestrial<'_> {
        Terrestrial::new(&*self.sites[i], &*self.eph, &self.opts)
    }

    /// Elevation [rad] of `sc` above the horizon of station `i` at its clock reading `tt`.
    // ponytail: geocentric vertical (up to 0.19 deg from the geodetic one) and no light time (the
    // direction moves by 1e-4 rad meanwhile): this only decides when a pass begins and ends.
    pub fn elevation(&self, i: usize, sc: &dyn Worldline, tt: Epoch<Tt>) -> Result<f64> {
        let tdb = self.eph.tdb(tt);
        let site = self.sites[i].gcrs_state(tt)?.pos;
        let to_sc = sc.state(tdb)?.pos - self.eph.state(Body::EARTH, tdb)?.pos - site;
        Ok((to_sc.unit().dot(site.unit())).asin())
    }
}

/// What was measured.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// Doppler shift [Hz] at the reference downlink frequency, transmitted by `tx`, received by
    /// `rx` (the same station: two-way); `pass` selects the constant offset of its tracking pass.
    Doppler { tx: usize, rx: usize, pass: usize },
    /// Near-field delay times c [m]: arrival at `sta2` minus arrival at `sta1`.
    Delay { sta1: usize, sta2: usize },
}

/// One observation, time-tagged by the receiving (or first) station's clock.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Obs {
    pub kind: Kind,
    pub tt: Epoch<Tt>,
    pub value: f64,
    /// 1-sigma of the noise, in the unit of `value`.
    pub sigma: f64,
}

/// A computed observable with its partials.
#[derive(Clone, Copy, Debug)]
pub struct Row {
    /// In the unit of the observation, without any bias.
    pub computed: f64,
    /// When the signal left the spacecraft.
    pub t_sc: Epoch<Tdb>,
    /// d(computed)/d(position, velocity of the trajectory at `t_sc`).
    pub d_state: [f64; 6],
    /// For a delay: d(computed)/d(RA cos Dec), d(computed)/d(Dec) of the target [m/rad].
    pub d_sky: [f64; 2],
}

/// Two-way (`tx == rx`) or three-way Doppler shift [Hz] received at `tt`.
///
/// With `n` the unit vector along a leg, doppio's ratio is the product over the two legs of
/// `(1 - n.V_receiver/c) / (1 - n.V_emitter/c)` (plus relativistic rate terms of 1e-12, whose
/// dependence on the spacecraft is neglected here: 1e-7 of the partial). A variation of the
/// trajectory moves the transponding epoch by `dt2 = n_down.dx / (c - n_down.v)` and through it
/// the transmit epoch; every vector of the two legs follows, the stations along their own
/// worldlines (their acceleration matters at about 1e-3 of the partial).
pub fn doppler(net: &Network, tx: usize, rx: usize, sc: &Trajectory, tt: Epoch<Tt>) -> Result<Row> {
    doppler_between(&net.station(tx), &net.station(rx), sc, tt)
}

/// [`doppler`] between any two stations: `t` transmits, `r` receives. `crate::fit` hands it the
/// stations of the doppio `Context` its computed values come from.
pub fn doppler_between(t: &Terrestrial, r: &Terrestrial, sc: &Trajectory, tt: Epoch<Tt>) -> Result<Row> {
    let link = three_way(t, sc, r, tt)?;
    let (x1, x2, x3) = (link.up.emitter, link.down.emitter, link.down.receiver);
    let a2 = sc.acceleration(link.down.t_emit)?;
    let a1 = (t.state(link.up.t_emit + 1.0)?.vel - t.state(link.up.t_emit - 1.0)?.vel) / 2.0;
    let (down, up) = (x3.pos - x2.pos, x2.pos - x1.pos);
    let (rho_d, rho_u) = (down.norm(), up.norm());
    let (nd, nu) = (down / rho_d, up / rho_u);
    let (den_d, den_u) = (1.0 - nd.dot(x2.vel) / C, 1.0 - nu.dot(x1.vel) / C);
    let (f_d, f_u) = ((1.0 - nd.dot(x3.vel) / C) / den_d, (1.0 - nu.dot(x2.vel) / C) / den_u);
    let vary = |dx: Vec3, dv: Vec3| -> f64 {
        let dt2 = nd.dot(dx) / (C - nd.dot(x2.vel));
        let (dx2, dv2) = (dx + x2.vel * dt2, dv + a2 * dt2);
        let dn_d = (nd * nd.dot(dx2) - dx2) / rho_d;
        let df_d = (-dn_d.dot(x3.vel) + f_d * (dn_d.dot(x2.vel) + nd.dot(dv2))) / (C * den_d);
        let dt1 = (dt2 - nu.dot(dx2) / C) / den_u;
        let (dx1, dv1) = (x1.vel * dt1, a1 * dt1);
        let moved = dx2 - dx1;
        let dn_u = (moved - nu * nu.dot(moved)) / rho_u;
        let df_u = (-(dn_u.dot(x2.vel) + nu.dot(dv2)) + f_u * (dn_u.dot(x1.vel) + nu.dot(dv1))) / (C * den_u);
        F_DOWN * link.ratio * (df_u / f_u + df_d / f_d)
    };
    let mut d_state = [0.0; 6];
    for (k, d) in d_state.iter_mut().enumerate() {
        let mut e = [0.0; 6];
        e[k] = 1.0;
        *d = vary(Vec3::new(e[0], e[1], e[2]), Vec3::new(e[3], e[4], e[5]));
    }
    Ok(Row { computed: F_DOWN * (link.ratio - 1.0), t_sc: link.down.t_emit, d_state, d_sky: [0.0; 2] })
}

/// Near-field delay times c [m] of `sta2` against `sta1` for the wavefront reaching `sta1` at `tt`.
/// The velocity partials are zero to first order: the delay sees where the spacecraft was, not
/// how fast.
pub fn delay(net: &Network, sta1: usize, sta2: usize, sc: &Trajectory, tt: Epoch<Tt>) -> Result<Row> {
    delay_between(&net.station(sta1), &net.station(sta2), sc, tt)
}

/// [`delay`] between any two stations: arrival at `b` minus arrival at `a`.
pub fn delay_between(a: &Terrestrial, b: &Terrestrial, sc: &Trajectory, tt: Epoch<Tt>) -> Result<Row> {
    let nf = near_field_delay(sc, a, b, tt)?;
    let p = delay_partials(&nf, a.at_tt(tt)?.earth.pos);
    let g = p.gradient;
    Ok(Row {
        computed: C * nf.total,
        t_sc: nf.leg1.t_emit,
        d_state: [g.x, g.y, g.z, 0.0, 0.0, 0.0],
        d_sky: [p.d_ra_cosdec, p.d_dec],
    })
}

/// Where `sc` is on the sky of the geocentre relative to a `reference` orbit, for a signal received
/// at `tdb`: (along increasing right ascension, along increasing declination) [mas]. Both orbits
/// are taken at the moment the reference's signal left; the axes are those of the direction to the
/// reference. Geometry only: what such a measurement has in common over all its epochs (the
/// planet's ephemeris, the calibrator's position) is for the estimator to carry as a constant.
pub fn sky(eph: &dyn Ephemeris, reference: &dyn Worldline, sc: &Trajectory, tdb: Epoch<Tdb>) -> Result<[Row; 2]> {
    let earth = eph.state(Body::EARTH, tdb)?.pos;
    // the light time to 1e-9 s: the orbits move by micrometres in that
    let mut t_sc = tdb;
    for _ in 0..3 {
        t_sc = tdb - (reference.state(t_sc)?.pos - earth).norm() / C;
    }
    let at = reference.state(t_sc)?.pos;
    let (line, apart) = (at - earth, sc.state(t_sc)?.pos - at);
    let (east, north, _) = sky_basis(line);
    Ok([east, north].map(|axis| {
        let g = axis / (line.norm() * MAS);
        Row { computed: g.dot(apart), t_sc, d_state: [g.x, g.y, g.z, 0.0, 0.0, 0.0], d_sky: [0.0; 2] }
    }))
}

/// The computed value and partials of an observation of `kind` at `tt`.
pub fn row(net: &Network, kind: Kind, sc: &Trajectory, tt: Epoch<Tt>) -> Result<Row> {
    match kind {
        Kind::Doppler { tx, rx, .. } => doppler(net, tx, rx, sc, tt),
        Kind::Delay { sta1, sta2 } => delay(net, sta1, sta2, sc, tt),
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::force::Forces;
    use crate::prop::{PropOptions, propagate};
    use doppio_core::State;
    use doppio_core::constants::AU;
    use doppio_model::mock::{MockEphemeris, MockSite};

    /// An analytic solar system, three stations on a rotating sphere, and a spacecraft in cruise
    /// 0.4 au from the Earth near the celestial equator: no data files.
    pub(crate) fn mock() -> (Network, Arc<Forces>, Epoch<Tdb>, State) {
        let epoch = Epoch::<Tdb>::from_ymd(2026, 11, 21, 0.0);
        let mock = MockEphemeris::solar_system(epoch, 0.9876 * AU, 1.3, 2.4);
        let bodies = mock.gravitating();
        let earth = mock.state(Body::EARTH, epoch).unwrap();
        let eph: Arc<dyn Ephemeris> = Arc::new(mock);
        let tt0 = Epoch::<Tt>::new(epoch.day(), epoch.sec());
        let site = |lat: f64, lon: f64| -> Box<dyn GroundSite> {
            Box::new(MockSite {
                radius: 6.371e6,
                lat: lat.to_radians(),
                lon: lon.to_radians(),
                omega: 7.292_115e-5,
                epoch: tt0,
            })
        };
        let net = Network {
            eph: eph.clone(),
            opts: ModelOptions { bodies: bodies.clone(), ..Default::default() },
            names: ["A", "B", "C"].map(String::from).to_vec(),
            sites: vec![site(40.4, 10.0), site(-25.9, 35.0), site(43.5, 95.0)],
        };
        let forces = Forces {
            eph,
            center: Body::SSB,
            bodies,
            harmonics: vec![],
            srp: crate::force::srp_strength(1.3, 90.0, 5500.0),
        };
        // 0.4 au from the Earth at declination 2 deg, drifting across the sky
        let dir = Vec3::from_lon_lat(0.4, 2f64.to_radians());
        let x0 = State { pos: earth.pos + dir * (0.4 * AU), vel: earth.vel + Vec3::new(4.0e3, -9.0e3, 2.5e3) };
        (net, Arc::new(forces), epoch, x0)
    }

    /// d(observable at `tt`)/d(epoch state, SRP scale) two ways: `row` chained with the transition
    /// matrix, and central differences of doppio's own observable through re-propagated orbits.
    fn check(kind: Kind, hours: f64, tol: f64) {
        let (net, forces, epoch, x0) = mock();
        let span = (0.0, 3.0 * 86_400.0);
        let fly = |x: State, k: f64| propagate(&forces, epoch, x, k, span, PropOptions::default()).unwrap();
        let tt = Epoch::<Tt>::new(epoch.day(), epoch.sec()) + hours * 3600.0;
        let nominal = fly(x0, 1.0);
        let r = row(&net, kind, &nominal, tt).unwrap();
        let p = nominal.point(r.t_sc).unwrap();
        let value = |x: State, k: f64| row(&net, kind, &fly(x, k), tt).unwrap().computed;
        let mut worst: f64 = 0.0;
        for j in 0..7 {
            let analytic: f64 = (0..6).map(|i| r.d_state[i] * if j < 6 { p.phi[i][j] } else { p.srp[i] }).sum();
            // steps large enough that the difference of two f64 observables keeps 7 digits
            let step = [3e6, 3e6, 3e6, 3.0, 3.0, 3.0, 50.0][j];
            let shifted = |sign: f64| {
                let mut a = [x0.pos.x, x0.pos.y, x0.pos.z, x0.vel.x, x0.vel.y, x0.vel.z, 1.0];
                a[j] += sign * step;
                value(State { pos: Vec3::new(a[0], a[1], a[2]), vel: Vec3::new(a[3], a[4], a[5]) }, a[6])
            };
            let numeric = (shifted(1.0) - shifted(-1.0)) / (2.0 * step);
            let rel = (analytic - numeric).abs() / numeric.abs();
            assert!(rel < tol, "{kind:?} parameter {j}: analytic {analytic:e}, numeric {numeric:e} ({rel:e})");
            worst = worst.max(rel);
        }
        println!("{kind:?} at {hours} h: worst relative difference {worst:.1e}");
    }

    #[test]
    fn a_target_overhead_is_at_ninety_degrees() {
        let (net, forces, epoch, _) = mock();
        let tt0 = Epoch::<Tt>::new(epoch.day(), epoch.sec());
        let earth = net.eph.state(Body::EARTH, net.eph.tdb(tt0)).unwrap();
        let up = net.sites[0].gcrs_state(tt0).unwrap().pos.unit();
        let overhead = State { pos: earth.pos + up * 1e9, vel: earth.vel };
        let arc = propagate(&forces, net.eph.tdb(tt0), overhead, 1.0, (0.0, 600.0), PropOptions::default()).unwrap();
        assert!(net.elevation(0, &arc, tt0).unwrap().to_degrees() > 89.9);
    }

    #[test]
    fn doppler_partials_match_finite_differences_through_doppio() {
        check(Kind::Doppler { tx: 0, rx: 0, pass: 0 }, 5.0, 1e-6);
        check(Kind::Doppler { tx: 0, rx: 0, pass: 0 }, 55.0, 1e-6);
        check(Kind::Doppler { tx: 0, rx: 2, pass: 0 }, 30.0, 1e-6);
    }

    #[test]
    fn delay_partials_match_finite_differences_through_doppio() {
        check(Kind::Delay { sta1: 0, sta2: 1 }, 7.0, 1e-6);
        check(Kind::Delay { sta1: 0, sta2: 2 }, 50.0, 1e-6);
    }

    /// The sky offset from a reference orbit: zero on the reference itself, a kilometre to the east
    /// where it should be, and its partials against central differences of re-propagated orbits.
    #[test]
    fn sky_offsets_and_their_partials() {
        let (net, forces, epoch, x0) = mock();
        let span = (0.0, 3.0 * 86_400.0);
        let fly = |x: State, k: f64| propagate(&forces, epoch, x, k, span, PropOptions::default()).unwrap();
        let (reference, tdb) = (fly(x0, 1.0), epoch + 40.0 * 3600.0);
        let on_itself = sky(&*net.eph, &reference, &reference, tdb).unwrap();
        assert!(on_itself.iter().all(|r| r.computed == 0.0));
        // a kilometre along east at the epoch the signal left: 1 km over the distance, in mas
        let t_sc = on_itself[0].t_sc;
        let line = reference.state(t_sc).unwrap().pos - net.eph.state(Body::EARTH, tdb).unwrap().pos;
        let (east, _, _) = sky_basis(line);
        let moved = fly(State { pos: x0.pos + east * 1e3, vel: x0.vel }, 1.0);
        let p = reference.point(t_sc).unwrap();
        let expected: f64 = (0..3)
            .map(|i| (0..3).map(|j| east.to_array()[i] * p.phi[i][j] * east.to_array()[j] * 1e3).sum::<f64>())
            .sum();
        let got = sky(&*net.eph, &reference, &moved, tdb).unwrap()[0].computed;
        assert!((got / (expected / (line.norm() * MAS)) - 1.0).abs() < 1e-6, "{got} mas");
        assert!(
            (got - 1e3 / (line.norm() * MAS)).abs() < 0.05 * got.abs(),
            "{got} mas for a kilometre at {} au",
            line.norm() / AU
        );
        for (axis, r) in on_itself.iter().enumerate() {
            let (mut analytic, mut numeric) = ([0.0; 7], [0.0; 7]);
            for j in 0..7 {
                analytic[j] = (0..6).map(|i| r.d_state[i] * if j < 6 { p.phi[i][j] } else { p.srp[i] }).sum();
                let step = [3e6, 3e6, 3e6, 3.0, 3.0, 3.0, 50.0][j];
                let shifted = |sign: f64| {
                    let mut a = [x0.pos.x, x0.pos.y, x0.pos.z, x0.vel.x, x0.vel.y, x0.vel.z, 1.0];
                    a[j] += sign * step;
                    let x = State { pos: Vec3::new(a[0], a[1], a[2]), vel: Vec3::new(a[3], a[4], a[5]) };
                    sky(&*net.eph, &reference, &fly(x, a[6]), tdb).unwrap()[axis].computed
                };
                numeric[j] = (shifted(1.0) - shifted(-1.0)) / (2.0 * step);
            }
            // an entry against the largest of its group (east has next to nothing along z): position,
            // velocity, SRP scale
            for group in [0..3, 3..6, 6..7] {
                let scale = group.clone().map(|j| numeric[j].abs()).fold(0.0, f64::max);
                for j in group {
                    let rel = (analytic[j] - numeric[j]).abs() / scale;
                    assert!(
                        rel < 1e-6,
                        "axis {axis} parameter {j}: {:e} against {:e} ({rel:e})",
                        analytic[j],
                        numeric[j]
                    );
                }
            }
        }
    }
}
