//! The committed report is what the code writes: the default scenario re-run and compared with
//! `fixtures/juice-cruise.json`. Needs DE440s in doppio's data store; without it the test returns at
//! once and counts as passed (its SKIP line shows with `cargo test -- --nocapture`).

use tibro::report::Report;
use tibro::sim::{Case, Scenario, ephemeris};

/// Equal to one part in ten thousand. The noise goes through `ln` and `cos`, whose last bit
/// differs between platforms, and the fit stops when a step is below a hundredth of a sigma: formal
/// quantities then agree far better than this, estimates only to that hundredth.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-4 * a.abs().max(b.abs())
}

#[test]
fn committed_report_is_what_sim_writes() {
    let eph = match ephemeris(false) {
        Ok(eph) => eph,
        Err(e) => {
            // a kernel that is there and cannot be read is a failure, not a skip
            let there = doppio_data::Store::open().is_ok_and(|s| s.root().join("kernels/de440s.bsp").exists());
            assert!(!there, "DE440s is in the data store and cannot be read: {e:#}");
            println!("SKIP: DE440s is not in the data store (run `tibro sim` online once)");
            return;
        }
    };
    let committed = Report::from_json(include_str!("../fixtures/juice-cruise.json")).unwrap();
    let fresh = Case::new(&Scenario::juice(), &eph).unwrap().report(committed.scenario.seed.unwrap()).unwrap();
    assert_eq!(fresh.scenario.title, committed.scenario.title);
    assert_eq!(fresh.solutions.len(), committed.solutions.len());
    for (f, c) in fresh.solutions.iter().zip(&committed.solutions) {
        let counts = |s: &tibro::report::Estimate| (s.frames.len(), s.residuals.len(), s.stats.len(), s.sigma.len());
        assert_eq!((&f.name, counts(f)), (&c.name, counts(c)));
        // the batch must agree with the filter in both, and the end of the story must be the same
        assert!(f.batch_vs_sequential < 1e-8 && c.batch_vs_sequential < 1e-8);
        let (a, b) = (f.frames.last().unwrap(), c.frames.last().unwrap());
        assert!(close(a.ellipse.a_km, b.ellipse.a_km) && close(a.ellipse.b_km, b.ellipse.b_km), "{} ellipse", f.name);
        // the estimates: within a twentieth of their sigma
        for k in 0..2 {
            let off = (a.offset_km[k] - b.offset_km[k]).abs() / a.sigma_pos_km[k];
            assert!(off < 0.05, "{} offset {k}: {off} sigma apart", f.name);
        }
        assert!((a.ellipse.pa_deg - b.ellipse.pa_deg).abs() < 0.05, "{} position angle", f.name);
        // the other rows of the screen's table, and the residuals under it
        let same = |x: &[f64; 3], y: &[f64; 3]| x.iter().zip(y).all(|(x, y)| close(*x, *y));
        assert!(same(&a.sigma_pos_km, &b.sigma_pos_km), "{} sigma of the position", f.name);
        assert!(same(&a.sigma_vel_mm_s, &b.sigma_vel_mm_s), "{} sigma of the velocity", f.name);
        for (x, y) in f.stats.iter().zip(&c.stats) {
            assert!((x.post_normalised - y.post_normalised).abs() < 1e-3, "{} {} residuals", f.name, x.kind);
        }
        for (x, y) in f.sigma.iter().zip(&c.sigma) {
            assert!(close(*x, *y), "{} sigma {x} vs {y}", f.name);
        }
    }
}
