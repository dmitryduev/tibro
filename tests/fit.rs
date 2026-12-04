//! `tibro fit` on real tracking data: the jobs of `examples/`. (The fit with a known truth,
//! Doppler and delays, is a unit test of `src/fit.rs`.)
//!
//! The first test needs nothing. The second needs three kernels in doppio's data store (DE440s,
//! mar099s and the ESOC orbit of Mars Express: `tibro fit examples/gr035-ht.json` fetches them, and
//! no test does), the third also the DSN Orbit Data File beside the jobs
//! (`examples/m00odf0l1a_odf_133630350_00.dat`: public, not in the repository). Without them a
//! test returns at once and counts as passed; its SKIP line shows with `cargo test -- --nocapture`.
//! With them doppio may ask for a fresh Earth-orientation file, unless `DOPPIO_OFFLINE=1`.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};
use tibro::fit;
use tibro::report::Report;

const ODF: &str = "m00odf0l1a_odf_133630350_00.dat";

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

fn example(name: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(examples().join(name)).unwrap()).unwrap()
}

/// A job written beside the examples' data: its relative paths still hold.
fn job_file(name: &str, job: &Value) -> PathBuf {
    let path = examples().join(format!(".test-{name}.json"));
    std::fs::write(&path, job.to_string()).unwrap();
    path
}

/// The program on a job: exit code, standard output, standard error.
fn program(job: &Path, out: &str) -> (Option<i32>, String, String) {
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join(out);
    let run = Command::new(env!("CARGO_BIN_EXE_tibro")).arg("fit").arg(job).arg("-o").arg(out).output().unwrap();
    (run.status.code(), String::from_utf8(run.stdout).unwrap(), String::from_utf8(run.stderr).unwrap())
}

fn solve(path: &Path) -> anyhow::Result<(fit::Fitted, Report)> {
    let job = tibro::Job::load(path)?;
    let fitted = fit::solve(&job)?;
    let report = fitted.report(&job)?;
    Ok((fitted, report))
}

/// Are the kernels of the examples in the data store, and (if asked) the ODF beside the jobs?
fn ready(odf: bool) -> bool {
    let esa = "esa/MARS-EXPRESS";
    let kernels = [
        "kernels/de440s.bsp",
        "kernels/mar099s.bsp",
        &format!("{esa}/mk/MEX_OPS.TM"),
        &format!("{esa}/spk/ORMM_T19_131201000000_01033.BSP"),
    ];
    let missing: Vec<String> = doppio_data::Store::open().map_or(vec!["doppio's data store".into()], |store| {
        let files = kernels.iter().map(|k| store.root().join(k));
        files
            .chain(odf.then(|| examples().join(ODF)))
            .filter(|p| !p.exists())
            .map(|p| p.display().to_string())
            .collect()
    });
    if !missing.is_empty() {
        println!("SKIP: not there: {}", missing.join(", "));
    }
    missing.is_empty()
}

#[test]
fn a_job_that_cannot_run_is_refused_in_one_line() {
    let good = example("gr035-ht.json");
    let with = |change: &dyn Fn(&mut Value)| {
        let mut job = good.clone();
        change(&mut job);
        job
    };
    let rows = json!({"stations": ["YEBES40M", "HART15M"], "utc": ["2013-12-29T07:05:00", "2013-12-29T07:06:00"]});
    let cases: [(&str, Value, &str); 11] = [
        ("unknown", with(&|j| j["sigma"] = json!(1)), "not a fit job"),
        (
            "sigma",
            with(&|j| j["doppler"][0]["sigma_hz"] = json!(0.0)),
            "sigma_hz of doppler input 0 must be a positive number",
        ),
        ("empty", with(&|j| j["doppler"] = json!([])), "at least one input"),
        ("file", with(&|j| j["doppler"][0]["file"] = json!("no-such-file.txt")), "no-such-file.txt): cannot read it"),
        // a window in which the file has nothing: the input is named, nothing panics
        (
            "window",
            with(&|j| j["doppler"][0]["clip_utc"] = json!(["2013-12-30T00:00:00", "2013-12-30T01:00:00"])),
            "Fdets.mex2013.12.28.Ht.flyby.r2i.txt): no valid row of HART15M in its window",
        ),
        // an orbit data file where detections are expected
        ("format", with(&|j| j["doppler"][0]["format"] = json!("odf")), "an odf wants dsn_station"),
        // rows in the job as well as a file; Doppler without its uplink
        ("both", with(&|j| j["doppler"][0]["utc"] = json!([])), "it wants a file with its format, or utc and hz"),
        ("uplink", with(&|j| j["uplink"] = Value::Null), "uplink: Doppler wants the station that transmitted"),
        // VLBI rows that do not pair up, a time that is none, a constant offset without its sigma
        (
            "delays",
            with(&|j| {
                (
                    j["delays"] = json!([rows]),
                    j["delays"][0]["delay_s"] = json!([1e-3]),
                    j["delays"][0]["sigma_s"] = json!(1e-11),
                )
                    .0
            }),
            "delays input 0: 2 times and 1 values",
        ),
        (
            "time",
            with(
                &|j| j["sky_offsets"] = json!([{"component": "dec", "utc": ["noon"], "mas": [0.1], "sigma_mas": 0.3, "offset_sigma_mas": 1.0}]),
            ),
            "sky_offsets input 0: \"noon\" is not a time",
        ),
        (
            "constant",
            with(&|j| {
                j["sky_offsets"] =
                    json!([{"component": "dec", "utc": [], "mas": [], "sigma_mas": 0.3, "offset_sigma_mas": 0.0}])
            }),
            "offset_sigma_mas of sky_offsets input 0 must be a positive number",
        ),
    ];
    for (name, job, expected) in cases {
        let path = job_file(name, &job);
        let (code, _, stderr) = program(&path, "refused.json");
        std::fs::remove_file(path).unwrap();
        assert_eq!(code, Some(1), "{name}: {stderr}");
        assert!(stderr.starts_with("Error: ") && stderr.trim_end().lines().count() == 1, "{name}: {stderr}");
        assert!(stderr.contains(expected), "{name}: {stderr}");
    }
    assert!(!Path::new(env!("CARGO_TARGET_TMPDIR")).join("refused.json").exists());

    // every example is a job the program takes (read, not fitted): nothing in the Python objects or
    // in the help may name a key it does not have
    let mut jobs: Vec<PathBuf> = std::fs::read_dir(examples()).unwrap().map(|e| e.unwrap().path()).collect();
    jobs.retain(|p| {
        p.extension().is_some_and(|e| e == "json") && !p.file_name().unwrap().to_string_lossy().starts_with('.')
    });
    assert_eq!(jobs.len(), 6);
    for job in jobs {
        let run = Command::new(env!("CARGO_BIN_EXE_tibro")).arg("fit").arg(&job).arg("--check").output().unwrap();
        assert!(run.status.success(), "{}: {}", job.display(), String::from_utf8_lossy(&run.stderr));
    }
    // a job read from a file takes its paths from where that file is, and its name
    let job = tibro::Job::load(&examples().join("gr035-ht.json")).unwrap();
    let table = job.uplink.as_ref().unwrap().table.as_ref().unwrap();
    assert!(job.doppler[0].file.as_ref().unwrap().exists() && table.exists() && job.name == "gr035-ht", "{job:?}");
}

/// Equal to one part in ten thousand, as in `tests/sim.rs`.
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-4 * a.abs().max(b.abs())
}

#[test]
fn the_public_example_is_what_fit_writes() {
    if !ready(false) {
        return;
    }
    let committed = Report::from_json(include_str!("../fixtures/gr035-ht.json")).unwrap();
    let (_, fresh) = solve(&examples().join("gr035-ht.json")).unwrap();
    let (f, c) = (&fresh.solutions[0], &committed.solutions[0]);
    let (vf, vc) = (fresh.verdict.as_ref().unwrap(), committed.verdict.as_ref().unwrap());
    assert!(vf.pass && vc.pass);
    let counts = |v: &tibro::report::Verdict| (v.inputs[0].read, v.inputs[0].selected, v.inputs[0].fitted);
    assert_eq!((counts(vf), f.iterations, f.frames.len()), (counts(vc), c.iterations, c.frames.len()));
    assert_eq!(counts(vf), (658, 621, 360));
    assert!(close(vf.inputs[0].post_rms_over_sigma, vc.inputs[0].post_rms_over_sigma), "the verdict's number");
    assert!(f.batch_vs_sequential < 1e-8 && c.batch_vs_sequential < 1e-8);
    for i in 0..f.params.len() {
        assert!(close(f.sigma[i], c.sigma[i]), "sigma of {}", f.params[i]);
        assert!((f.estimate[i] - c.estimate[i]).abs() < 0.05 * f.sigma[i], "estimate of {}", f.params[i]);
    }
    let (a, b) = (f.frames.last().unwrap(), c.frames.last().unwrap());
    assert!(close(a.ellipse.a_km, b.ellipse.a_km) && close(a.ellipse.b_km, b.ellipse.b_km), "ellipse");
    for k in 0..2 {
        assert!((a.offset_km[k] - b.offset_km[k]).abs() < 0.05 * a.sigma_pos_km[k], "where the estimate went");
    }

    // the same detections carried by the job itself, as numbers in memory would be: the same fit
    let text =
        std::fs::read_to_string(examples().join("../fixtures/gr035/Fdets.mex2013.12.28.Ht.flyby.r2i.txt")).unwrap();
    let detections = doppio::doppio_io::Fdets::parse(&text).unwrap();
    let rows = text.lines().filter(|line| !line.starts_with('#'));
    let times: Vec<String> = rows.map(|line| line.split_whitespace().next().unwrap().to_string()).collect();
    let hz: Vec<f64> = (0..detections.len()).map(|i| detections.sky_frequency(i)).collect();
    let mut carried = example("gr035-ht.json");
    let input = carried["doppler"][0].as_object_mut().unwrap();
    input.retain(|key, _| key != "file" && key != "format");
    input.extend([("utc".to_string(), json!(times)), ("hz".to_string(), json!(hz))]);
    let path = job_file("carried", &carried);
    let (_, in_the_job) = solve(&path).unwrap();
    std::fs::remove_file(path).unwrap();
    assert_eq!(in_the_job.solutions[0].estimate, fresh.solutions[0].estimate);
    assert_eq!(in_the_job.verdict.as_ref().unwrap().inputs[0].source, "");

    // an input with nothing left to fit is an error that names it, at each of the two later stages
    let good = example("gr035-ht.json");
    let refused = |name: &str, change: &dyn Fn(&mut Value)| -> String {
        let mut job = good.clone();
        change(&mut job);
        let path = job_file(name, &job);
        let error = solve(&path).err().map(|e| format!("{e:#}"));
        std::fs::remove_file(path).unwrap();
        error.unwrap_or_else(|| panic!("{name} was fitted"))
    };
    // (the clip looks at the first ten minutes, the fit asks for the ten after)
    let (early, late) =
        (json!(["2013-12-29T07:00:00", "2013-12-29T07:10:00"]), json!(["2013-12-29T07:10:00", "2013-12-29T07:20:00"]));
    let error =
        refused("late", &|j| (j["doppler"][0]["clip_utc"], j["doppler"][0]["fit_utc"]) = (early.clone(), late.clone()));
    assert!(error.contains("input 0") && error.contains("no row left to fit"), "{error}");
    let other = json!(["2013-12-29T07:56:18", "2013-12-29T11:02:25"]);
    let error = refused("incoherent", &|j| j["uplink"]["coherent_tx_utc"] = other.clone());
    assert!(error.contains("input 0") && error.contains("no row inside the coherent arc"), "{error}");
    // an epoch after the first signal left, an arc that ends before the last reception: each says by how much
    let error = refused("epoch", &|j| j["epoch_tdb"] = json!("2013-12-29T06:55:00"));
    assert!(error.contains("epoch_tdb: the first fitted signal left the spacecraft at 2013-12-29T06:53:3"), "{error}");
    let error = refused("arc", &|j| j["arc_s"] = json!(1200));
    assert!(error.contains("arc_s: the last fitted row is received at 2013-12-29T07:11:06.68"), "{error}");
    assert!(error.contains("1267 s after the epoch"), "{error}");
}

#[test]
fn the_appendix_from_a_job_and_two_more_fits() {
    if !ready(true) {
        return;
    }
    // `tibro mex`, and its step (b) as the job in `examples/`: the same fit, to the last digit
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("mex");
    tibro::mex::run(&examples().join(ODF), &out).unwrap();
    let mex: Value = serde_json::from_str(&std::fs::read_to_string(out.join("mex.json")).unwrap()).unwrap();
    let (b, number) = (&mex["b"], |v: &Value| v.as_f64().unwrap());
    let (fitted, report) = solve(&examples().join("gr035-odf.json")).unwrap();
    let (s, v) = (&report.solutions[0], report.verdict.as_ref().unwrap());
    assert!(v.pass && v.inputs[0].post_rms_over_sigma < 1.0);
    assert_eq!((v.inputs[0].selected as u64, v.inputs[0].fitted as u64), (mex["a2"]["n"].as_u64().unwrap(), 12_100));
    assert_eq!(
        (s.iterations as u64, v.inputs[0].fitted as u64),
        (b["iterations"].as_u64().unwrap(), b["observations"].as_u64().unwrap())
    );
    assert_eq!(s.estimate[0], number(&b["offset_mhz"]));
    assert_eq!(0.035 * s.estimate[1], number(&b["cr_am_m2_per_kg"]));
    for i in 0..6 {
        let to_file = if i < 3 { 1e-3 } else { 1.0 };
        assert_eq!(s.estimate[2 + i], number(&b["state_m_m_per_s"][i]) * to_file, "state {i}");
    }
    // (the formal sigma comes by another route there: the same number, not the same arithmetic)
    assert!((s.sigma[0] / number(&b["offset_sigma_mhz"]) - 1.0).abs() < 1e-9);
    for (label, res) in [("pre-fit", &fitted.solved.pre), ("post-fit", &fitted.post)] {
        let (at, mean) = fit::minutes(&fitted.hours, res);
        let (sixty, one) = (fit::stats(&at, &mean).map(|x| x * 1e3), fit::stats(&fitted.hours, res)[1] * 1e3);
        let of = |key: &str| number(&b["residuals"][label][key]);
        assert_eq!(
            [sixty[0], sixty[1], sixty[2], one],
            [of("mean_mhz"), of("sd_mhz"), of("trend_mhz_per_h"), of("sd_1s_mhz")],
            "{label}"
        );
    }

    // what this fit found, pinned: one that ends elsewhere is a change to explain
    let d = &v.inputs[0];
    assert!((d.pre_mean + 2.4683).abs() < 1e-3 && (d.post_rms_over_sigma - 0.9665).abs() < 1e-3, "{d:?}");
    assert!(
        s.iterations == 3 && (s.estimate[1] - 0.888).abs() < 2e-3 && (s.sigma[1] - 0.2774).abs() < 1e-3,
        "the SRP scale"
    );
    let last = s.frames.last().unwrap();
    assert!(
        (last.ellipse.a_km - 0.351).abs() < 1e-3 && (last.offset_km[0].hypot(last.offset_km[1]) - 0.616).abs() < 2e-3
    );

    // pass 2 of the same file goes through a pericentre 315 km up: it converges, and it is not a fit
    let (code, stdout, _) = program(&examples().join("gr035-pass2.json"), "pass2.json");
    assert_eq!(code, Some(2), "{stdout}");
    assert!(stdout.contains("verdict: NOT A FIT"), "{stdout}");
    let written = std::fs::read_to_string(Path::new(env!("CARGO_TARGET_TMPDIR")).join("pass2.json")).unwrap();
    let verdict = Report::from_json(&written).unwrap().verdict.unwrap();
    assert!(!verdict.pass && (4.0..5.5).contains(&verdict.inputs[0].post_rms_over_sigma));

    // the pass and the six minutes of Hartebeesthoek together: the two offsets apart by what
    // doppio's own verification of the experiment finds, -4.1 mHz
    let (_, joint) = solve(&examples().join("gr035-joint.json")).unwrap();
    let (s, v) = (&joint.solutions[0], joint.verdict.as_ref().unwrap());
    assert!(v.pass && v.inputs.len() == 2 && v.inputs[1].link == "three-way");
    let apart = s.estimate[1] - s.estimate[0];
    let sigma = (s.covariance[0][0] + s.covariance[1][1] - 2.0 * s.covariance[0][1]).sqrt();
    assert!((apart + 4.18).abs() < 0.02 && (sigma - 0.31).abs() < 0.01, "{apart} +- {sigma}");

    // the pass with the sky offsets read off Fig. 14 of Duev et al. (2016), each component with a constant
    // of its own: a fit, and the direction the Doppler leaves at 0.70 of its a priori comes down to 0.12
    let (_, sky) = solve(&examples().join("gr035-sky.json")).unwrap();
    let (s, v) = (&sky.solutions[0], sky.verdict.as_ref().unwrap());
    assert!(v.pass && v.inputs.iter().map(|i| i.fitted).collect::<Vec<_>>() == [12_100, 26, 26], "{:?}", v.inputs);
    assert_eq!(&s.params[..3], ["offset DSS63 [mHz]", "offset RA cos Dec [mas]", "offset Dec [mas]"]);
    assert!((s.estimate[1] + 0.616).abs() < 0.02 && (s.estimate[2] + 0.961).abs() < 0.02, "{:?}", &s.estimate[..3]);
    let (first, last) = (&s.frames[0], s.frames.last().unwrap());
    assert!((last.ellipse.a_km - 0.204).abs() < 0.005 && last.n_vlbi == 52 && first.ellipse.a_km > 3.9, "{last:?}");
    // the history is the filter's over time: the rows of the three inputs go through it in time order
    assert!(s.residuals.windows(2).all(|w| w[0].t_hours <= w[1].t_hours));
    // without the constants the same points cannot be fitted: a millisecond of arc in common is not an orbit
    let (code, stdout, _) = program(&examples().join("gr035-sky-pinned.json"), "pinned.json");
    assert_eq!(code, Some(2), "{stdout}");
    assert!(stdout.contains("verdict: NOT A FIT. The post-fit rms of input 1 (RA cos Dec)"), "{stdout}");

    // the uplink from the orbit data file or from the table derived from it: the same fit
    let mut job = example("gr035-ht.json");
    job["uplink"] =
        json!({"station": "DSS63", "odf": ODF, "dsn_station": 63, "coherent_tx_utc": job["uplink"]["coherent_tx_utc"]});
    let path = job_file("uplink", &job);
    let (from_odf, from_table) = (solve(&path).unwrap().1, solve(&examples().join("gr035-ht.json")).unwrap().1);
    std::fs::remove_file(path).unwrap();
    assert_eq!(from_odf.solutions[0].estimate, from_table.solutions[0].estimate);
}
