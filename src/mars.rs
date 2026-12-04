//! Mars: the body-fixed frame and the gravity field that tibro bundles (`fixtures/gravity`).

use doppio_core::{Body, Epoch, Mat3, Tdb};

use crate::force::Harmonics;

/// GM of Mars alone [m^3/s^2], from the label of MRO120F. The header of the coefficient file has
/// the GM of the Mars system instead (42828.3756640 km^3/s^2), and doppio's default for body 499
/// is 42828.3736207: 1.2e-3 lower, which is worth 1.1 m in 3.7 h of a Mars Express orbit.
pub const GM: f64 = 4.282_837_485_74e13;
/// Reference radius of the coefficients [m].
pub const RADIUS: f64 = 3.396e6;
/// Degree and order of the bundled part of the field.
pub const NMAX: usize = 20;

const FIELD: &str = include_str!("../fixtures/gravity/jgmro_120f_deg20.tab");

/// ICRF -> Mars-fixed at TDB: the IAU 2000 pole and prime meridian (Seidelmann et al. 2002, Cel.
/// Mech. Dyn. Astron. 82, 83), `[W]_3 [90 deg - dec]_1 [90 deg + ra]_3`.
///
/// The coefficients of MRO120F refer to the frame of that solution (Konopliv et al. 2006 with its
/// own orientation angles, nutations and seasonal spin), which this is not. At the end of 2013 the
/// secular part of the field's frame is 27 m at the surface from the IAU 2015 frame, and this one
/// 121 m (7.3 arcsec, nearly all of it in the prime meridian). On 3.7 h of a Mars Express orbit
/// the choice between the IAU 2000 and the IAU 2015 frame moves the spacecraft by 3 to 5 cm, in
/// either direction against a precise orbit: three lines are enough.
// ponytail: no nutation and no seasonal spin; take the angles of the field's label (and a
// nutation series) for a low orbiter over days, where 100 m at the surface is not small.
pub fn frame(tdb: Epoch<Tdb>) -> Mat3 {
    let t = tdb.centuries();
    let d = t * 36_525.0;
    let (ra, dec, w) = (317.68143 - 0.1061 * t, 52.88650 - 0.0609 * t, 176.630 + 350.89198226 * d);
    Mat3::rot_z(w.to_radians()) * Mat3::rot_x((90.0 - dec).to_radians()) * Mat3::rot_z((90.0 + ra).to_radians())
}

/// MRO120F (Konopliv et al. 2020) to degree and order `nmax <= 20` in the frame of [`frame`], with
/// `gm` [m^3/s^2] ([`GM`] unless an orbit computed with another value is being reproduced).
pub fn field(gm: f64, nmax: usize) -> Harmonics {
    let number = |s: &str| s.trim().parse::<f64>().expect("a number of the bundled field");
    let mut lines = FIELD.lines();
    let header: Vec<f64> = lines.next().expect("header").split(',').take(2).map(number).collect();
    assert!(header[0] * 1e3 == RADIUS && nmax <= NMAX, "the bundled field is R = 3396 km, degree {NMAX}");
    let coeffs: Vec<(usize, usize, f64, f64)> = lines
        .map(|l| {
            let c: Vec<f64> = l.split(',').take(4).map(number).collect();
            (c[0] as usize, c[1] as usize, c[2], c[3])
        })
        .collect();
    Harmonics::from_normalised(Body::MARS, gm, RADIUS, nmax, &coeffs, Box::new(frame))
}

#[cfg(test)]
mod tests {
    use super::*;
    use doppio_core::Vec3;

    // The reference numbers were computed outside tibro: SPICE for the rotation, and a Cunningham
    // recursion in Python on the full file of the field, itself checked against the numerical
    // gradient of the potential written from its definition.

    #[test]
    fn frame_is_iau_2000() {
        // 2013-12-29 05:00:00 TDB = 441565200 s past J2000
        let m = frame(Epoch::<Tdb>::from_ymd_hms(2013, 12, 29, 5, 0, 0.0));
        let spice = [
            [0.8923226096862507, 0.2703920356100263, -0.36145332661546425],
            [-0.06869105307477283, 0.8727544363835783, 0.4833024239544652],
            [0.44614112057755667, -0.406433070568143, 0.7973520299581315],
        ];
        for i in 0..3 {
            for j in 0..3 {
                assert!((m.0[i][j] - spice[i][j]).abs() < 1e-11, "[{i}][{j}]: {} vs {}", m.0[i][j], spice[i][j]);
            }
        }
    }

    #[test]
    fn field_matches_the_reference_accelerations() {
        let r = Vec3::new(-2.0e6, 9.0e6, -7.0e6);
        let reference = [
            (2, [-4.309998330503942e-06, 5.07562938716534e-05, 6.291473077991331e-05]),
            (20, [-5.919409635715463e-06, 4.983577766085998e-05, 6.169109775290458e-05]),
        ];
        for (nmax, want) in reference {
            let (a, want) = (field(GM, nmax).accel_fixed(r), Vec3::from(want));
            assert!((a - want).norm() / want.norm() < 1e-12, "degree {nmax}: {a:?} vs {want:?}");
        }
        let h = field(GM, NMAX);
        // 230 rows read: the last one is (20, 20); unnormalised J2
        assert!(h.c[20][20] != 0.0 && h.s[20][20] != 0.0 && (h.c[2][0] + 1.9566086335e-3).abs() < 1e-12);
    }
}
