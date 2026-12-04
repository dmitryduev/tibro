//! The force model: point masses from one ephemeris, spherical harmonics of a central body, and a
//! cannonball solar radiation pressure. Newtonian; no relativity, no drag, no manoeuvres.
//!
//! The integration origin (`center`) may be the solar-system barycentre or any body of the
//! ephemeris; with a body as origin the origin's own acceleration is the time derivative of the
//! ephemeris velocity itself, so the trajectory stays consistent with that ephemeris.

use std::sync::Arc;

use doppio_core::constants::{AU, C, J2_EARTH, R_EARTH};
use doppio_core::{Body, Ephemeris, Epoch, Mat3, Result, Tdb, Tt, Vec3};

/// Solar flux at 1 au [W/m^2] (IAU 2015 B3 nominal total solar irradiance).
pub const SOLAR_FLUX: f64 = 1361.0;

/// Spherical-harmonic gravity field of a body, unnormalised coefficients, degree >= 2 (the point
/// mass is in `Forces::bodies`).
pub struct Harmonics {
    pub body: Body,
    pub gm: f64,
    /// Reference radius of the coefficients [m].
    pub radius: f64,
    pub nmax: usize,
    /// `c[n][m]`, `s[n][m]`, unnormalised.
    pub c: Vec<Vec<f64>>,
    pub s: Vec<Vec<f64>>,
    /// ICRF -> body-fixed rotation at TDB.
    pub frame: Box<dyn Fn(Epoch<Tdb>) -> Mat3 + Send + Sync>,
}

impl Harmonics {
    /// The Earth's J2 (IERS 2010 zero-tide value). Zonals only need the pole, taken as the
    /// celestial intermediate pole of IAU 2006/2000A at `epoch`.
    // ponytail: the pole is frozen at `epoch`; it moves by 20 arcsec a year (1e-6 rad in a week),
    // which changes the J2 acceleration by that fraction. Evaluate per call for arcs of months.
    pub fn earth_j2(gm: f64, epoch: Epoch<Tt>) -> Harmonics {
        let (xys, _) = doppio_earth::rotation::cip(doppio_earth::NutationModel::Iau2006A, epoch);
        let pole = Vec3::new(xys[0], xys[1], (1.0 - xys[0] * xys[0] - xys[1] * xys[1]).sqrt());
        let e1 = Vec3::new(0.0, 1.0, 0.0).cross(pole).unit();
        let e2 = pole.cross(e1);
        let rot = Mat3([e1.to_array(), e2.to_array(), pole.to_array()]);
        let (mut c, s) = (vec![vec![0.0; 3]; 3], vec![vec![0.0; 3]; 3]);
        c[2][0] = -J2_EARTH;
        Harmonics { body: Body::EARTH, gm, radius: R_EARTH, nmax: 2, c, s, frame: Box::new(move |_| rot) }
    }

    /// From fully normalised coefficients `(n, m, C, S)` (the form gravity models are published in).
    pub fn from_normalised(
        body: Body,
        gm: f64,
        radius: f64,
        nmax: usize,
        coeffs: &[(usize, usize, f64, f64)],
        frame: Box<dyn Fn(Epoch<Tdb>) -> Mat3 + Send + Sync>,
    ) -> Harmonics {
        let (mut c, mut s) = (vec![vec![0.0; nmax + 1]; nmax + 1], vec![vec![0.0; nmax + 1]; nmax + 1]);
        for &(n, m, cn, sn) in coeffs.iter().filter(|&&(n, m, ..)| (2..=nmax).contains(&n) && m <= n) {
            // N_nm = sqrt((2 - d0m)(2n + 1)(n - m)!/(n + m)!)
            let ratio: f64 = (n - m + 1..=n + m).map(|k| k as f64).product();
            let norm = ((if m == 0 { 1.0 } else { 2.0 }) * (2 * n + 1) as f64 / ratio).sqrt();
            c[n][m] = cn * norm;
            s[n][m] = sn * norm;
        }
        Harmonics { body, gm, radius, nmax, c, s, frame }
    }

    /// Acceleration [m/s^2] at body-fixed position `r` [m] relative to the body's centre, in
    /// body-fixed axes: Cunningham's recursion (Montenbruck & Gill 2000, eq. 3.29-3.33).
    pub fn accel_fixed(&self, r: Vec3) -> Vec3 {
        let n1 = self.nmax + 2;
        let (mut v, mut w) = (vec![vec![0.0; n1]; n1], vec![vec![0.0; n1]; n1]);
        let r2 = r.norm2();
        let (x, y, z, q) =
            (r.x * self.radius / r2, r.y * self.radius / r2, r.z * self.radius / r2, self.radius * self.radius / r2);
        v[0][0] = self.radius / r2.sqrt();
        for m in 0..n1 {
            if m > 0 {
                let f = (2 * m - 1) as f64;
                v[m][m] = f * (x * v[m - 1][m - 1] - y * w[m - 1][m - 1]);
                w[m][m] = f * (x * w[m - 1][m - 1] + y * v[m - 1][m - 1]);
            }
            for n in m + 1..n1 {
                let (a, b) = ((2 * n - 1) as f64 / (n - m) as f64, (n + m - 1) as f64 / (n - m) as f64);
                let (v2, w2) = if n >= m + 2 { (v[n - 2][m], w[n - 2][m]) } else { (0.0, 0.0) };
                v[n][m] = a * z * v[n - 1][m] - b * q * v2;
                w[n][m] = a * z * w[n - 1][m] - b * q * w2;
            }
        }
        let mut acc = Vec3::ZERO;
        for n in 2..=self.nmax {
            for m in 0..=n {
                let (c, s) = (self.c[n][m], self.s[n][m]);
                if c == 0.0 && s == 0.0 {
                    continue;
                }
                if m == 0 {
                    acc.x -= c * v[n + 1][1];
                    acc.y -= c * w[n + 1][1];
                } else {
                    let f = ((n - m + 1) * (n - m + 2)) as f64;
                    acc.x += 0.5
                        * (-c * v[n + 1][m + 1] - s * w[n + 1][m + 1]
                            + f * (c * v[n + 1][m - 1] + s * w[n + 1][m - 1]));
                    acc.y += 0.5
                        * (-c * w[n + 1][m + 1]
                            + s * v[n + 1][m + 1]
                            + f * (-c * w[n + 1][m - 1] + s * v[n + 1][m - 1]));
                }
                acc.z += (n - m + 1) as f64 * (-c * v[n + 1][m] - s * w[n + 1][m]);
            }
        }
        acc * (self.gm / (self.radius * self.radius))
    }
}

/// What acts on the spacecraft.
pub struct Forces {
    pub eph: Arc<dyn Ephemeris>,
    /// Origin of the integrated position (the solar-system barycentre or a body of `eph`).
    pub center: Body,
    /// Point masses; their GMs come from `eph`.
    pub bodies: Vec<Body>,
    pub harmonics: Vec<Harmonics>,
    /// Cannonball solar radiation pressure as an outward inverse-square term `srp * u / |u|^3`,
    /// `u` = Sun -> spacecraft [m^3/s^2]; see [`srp_strength`]. The estimated scale multiplies it.
    pub srp: f64,
}

/// `C_r (A/m) (S/c) au^2` [m^3/s^2] for a reflectivity coefficient, an area [m^2] and a mass [kg].
pub fn srp_strength(c_r: f64, area: f64, mass: f64) -> f64 {
    c_r * area / mass * SOLAR_FLUX / C * AU * AU
}

/// Acceleration with its derivatives: what the variational equations need.
pub struct Accel {
    /// Acceleration relative to the origin [m/s^2].
    pub a: Vec3,
    /// d(a)/d(position) [1/s^2].
    pub da_dr: Mat3,
    /// d(a)/d(SRP scale) [m/s^2].
    pub da_dsrp: Vec3,
}

fn outer(a: Vec3, b: Vec3) -> Mat3 {
    Mat3([[a.x * b.x, a.x * b.y, a.x * b.z], [a.y * b.x, a.y * b.y, a.y * b.z], [a.z * b.x, a.z * b.y, a.z * b.z]])
}

/// `mu d/|d|^3` and its derivative with respect to `d`.
fn inverse_square(mu: f64, d: Vec3) -> (Vec3, Mat3) {
    let r2 = d.norm2();
    let r3 = r2 * r2.sqrt();
    (d * (mu / r3), (Mat3::IDENTITY - outer(d, d) * (3.0 / r2)) * (mu / r3))
}

impl Forces {
    /// The eleven point masses of doppio's light-time model (`Body::GRAVITATING`: the Sun, the Earth,
    /// the Moon and the barycentres of the other planetary systems), the Earth's J2, no SRP.
    pub fn solar_system(eph: Arc<dyn Ephemeris>, center: Body, epoch: Epoch<Tdb>) -> Result<Forces> {
        let j2 = Harmonics::earth_j2(eph.gm(Body::EARTH)?, eph.tt(epoch));
        Ok(Forces { eph, center, bodies: Body::GRAVITATING.to_vec(), harmonics: vec![j2], srp: 0.0 })
    }

    /// Barycentric state of the origin, and its acceleration [m/s^2].
    pub fn origin(&self, tdb: Epoch<Tdb>) -> Result<(doppio_core::State, Vec3)> {
        if self.center == Body::SSB {
            return Ok((doppio_core::State::default(), Vec3::ZERO));
        }
        const H: f64 = 60.0; // as doppio's `geocenter`: truncation 1e-13 m/s^2
        let acc = (self.eph.state(self.center, tdb + H)?.vel - self.eph.state(self.center, tdb - H)?.vel) / (2.0 * H);
        Ok((self.eph.state(self.center, tdb)?, acc))
    }

    /// Acceleration of a spacecraft at `r` [m] relative to the origin at `tdb`, with the SRP term
    /// multiplied by `srp_scale`.
    pub fn accel(&self, tdb: Epoch<Tdb>, r: Vec3, srp_scale: f64) -> Result<Accel> {
        let (origin, origin_acc) = self.origin(tdb)?;
        let (mut a, mut g, mut da_dsrp) = (-origin_acc, Mat3::ZERO, Vec3::ZERO);
        // spacecraft -> body; the origin itself without a difference of barycentric vectors
        let to = |b: Body| -> Result<Vec3> {
            Ok(if b == self.center { -r } else { self.eph.state(b, tdb)?.pos - origin.pos - r })
        };
        for &b in &self.bodies {
            let (ab, gb) = inverse_square(self.eph.gm(b)?, to(b)?);
            a += ab;
            // d/dr of a function of d = x_b - r
            g = g - gb;
        }
        if self.srp != 0.0 {
            let (unit, gu) = inverse_square(self.srp, -to(Body::SUN)?);
            a += unit * srp_scale;
            g = g + gu * srp_scale;
            da_dsrp = unit;
        }
        for h in &self.harmonics {
            let rot = (h.frame)(tdb);
            let rel = -to(h.body)?;
            let f = |x: Vec3| rot.transpose() * h.accel_fixed(rot * x);
            a += f(rel);
            // ponytail: the gradient of the harmonics is a central difference of their acceleration
            // (step 1e-4 of the distance: truncation 1e-8, rounding 1e-12 of a term that is itself
            // 1e-3 of the point mass). Cunningham's second derivatives if a field of high degree
            // ever dominates the partials.
            let step = 1e-4 * rel.norm();
            let mut cols = [Vec3::ZERO; 3];
            for (k, col) in cols.iter_mut().enumerate() {
                let mut e = [0.0; 3];
                e[k] = step;
                *col = (f(rel + Vec3::from(e)) - f(rel - Vec3::from(e))) / (2.0 * step);
            }
            g = g + Mat3([cols[0].to_array(), cols[1].to_array(), cols[2].to_array()]).transpose();
        }
        Ok(Accel { a, da_dr: g, da_dsrp })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn field() -> Harmonics {
        // an arbitrary degree-4 field with tesserals, normalised coefficients of order 1e-3..1e-5
        let mut coeffs = Vec::new();
        for n in 2..=4usize {
            for m in 0..=n {
                let k = (n * 7 + m * 3) as f64;
                coeffs.push((
                    n,
                    m,
                    1e-3 * (k * 0.37).sin() / n as f64,
                    if m == 0 { 0.0 } else { 1e-3 * (k * 0.91).cos() },
                ));
            }
        }
        Harmonics::from_normalised(Body::MARS, 4.2828e13, 3.396e6, 4, &coeffs, Box::new(|_| Mat3::IDENTITY))
    }

    /// U = GM/R sum (C_nm V_nm + S_nm W_nm), independently of `accel_fixed`: Legendre functions by
    /// their closed forms in (sin phi, cos phi) for n <= 4.
    fn potential(h: &Harmonics, r: Vec3) -> f64 {
        let (rho, lon) = (r.norm(), r.y.atan2(r.x));
        let (s, c) = (r.z / rho, (r.x * r.x + r.y * r.y).sqrt() / rho);
        let p = |n: usize, m: usize| -> f64 {
            match (n, m) {
                (2, 0) => 0.5 * (3.0 * s * s - 1.0),
                (2, 1) => 3.0 * s * c,
                (2, 2) => 3.0 * c * c,
                (3, 0) => 0.5 * (5.0 * s * s * s - 3.0 * s),
                (3, 1) => 1.5 * (5.0 * s * s - 1.0) * c,
                (3, 2) => 15.0 * s * c * c,
                (3, 3) => 15.0 * c * c * c,
                (4, 0) => (35.0 * s.powi(4) - 30.0 * s * s + 3.0) / 8.0,
                (4, 1) => 2.5 * (7.0 * s.powi(3) - 3.0 * s) * c,
                (4, 2) => 7.5 * (7.0 * s * s - 1.0) * c * c,
                (4, 3) => 105.0 * s * c.powi(3),
                (4, 4) => 105.0 * c.powi(4),
                _ => unreachable!(),
            }
        };
        let mut u = 0.0;
        for n in 2..=4usize {
            for m in 0..=n {
                let (sm, cm) = (m as f64 * lon).sin_cos();
                u += (h.radius / rho).powi(n as i32) * p(n, m) * (h.c[n][m] * cm + h.s[n][m] * sm);
            }
        }
        h.gm / rho * u
    }

    #[test]
    fn harmonics_are_the_gradient_of_the_potential() {
        let h = field();
        let r = Vec3::new(2.9e6, -1.7e6, 2.2e6);
        let a = h.accel_fixed(r);
        let d = 10.0;
        let grad = |e: Vec3| (potential(&h, r + e * d) - potential(&h, r - e * d)) / (2.0 * d);
        let num =
            Vec3::new(grad(Vec3::new(1.0, 0.0, 0.0)), grad(Vec3::new(0.0, 1.0, 0.0)), grad(Vec3::new(0.0, 0.0, 1.0)));
        assert!((a - num).norm() / a.norm() < 1e-8, "{a:?} vs {num:?}");
    }

    #[test]
    fn j2_pole_is_the_pole_of_date() {
        // precession carries the celestial pole 2004" a century from the ICRF axis, towards +x
        // through the force model, so that the epoch it hands the pole is in the test
        let (_, mock, epoch, _) = crate::obs::tests::mock();
        let forces = Forces::solar_system(mock.eph.clone(), Body::SSB, epoch).unwrap();
        let pole = (forces.harmonics[0].frame)(epoch).row(2);
        let x = 2004.19 * 0.2689 / 206_264.8;
        assert!((pole.x - x).abs() < 1e-4 && pole.y.abs() < 1e-4, "{pole:?}");
    }

    #[test]
    fn j2_closed_form() {
        let gm = 3.986_004_355e14;
        let h = Harmonics::earth_j2(gm, Epoch::<Tt>::from_ymd(2026, 12, 3, 0.0));
        let r = Vec3::new(5.1e6, -3.3e6, 6.2e6);
        let (rho, z) = (r.norm(), r.z);
        let k = -1.5 * J2_EARTH * gm * R_EARTH * R_EARTH / rho.powi(5);
        let f = 5.0 * z * z / (rho * rho);
        let closed = Vec3::new(k * r.x * (1.0 - f), k * r.y * (1.0 - f), k * z * (3.0 - f));
        assert!((h.accel_fixed(r) - closed).norm() / closed.norm() < 1e-13);
    }
}
