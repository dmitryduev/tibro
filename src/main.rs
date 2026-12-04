use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rayon::prelude::*;
use tibro::screen::sig3;
use tibro::sim::{Case, Scenario, ephemeris, kernel_path, offset_sensitivity, sweep_cases, sweep_row};

/// Orbit determination on top of doppio: fit a spacecraft trajectory to measured Doppler and VLBI,
/// and see in a simulation what near-field VLBI adds.
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Simulate five days of tracking JUICE and solve them with and without VLBI; writes <out>/juice-cruise.json
    Sim {
        #[arg(long, default_value_t = 1)]
        seed: u64,
        #[arg(long, default_value = "out")]
        out: PathBuf,
    },
    /// Covariance sweep: the sky ellipse with and without VLBI, over targets and arc lengths
    Sweep,
    /// Fit measured Doppler and VLBI as a job says; writes a solution that `play` shows (`tibro fit
    /// --help` describes the job)
    #[command(after_long_help = tibro::fit::HELP)]
    Fit {
        /// The job, a JSON file (`-`: read it from standard input)
        job: PathBuf,
        /// Where the solution goes (`-`: to standard output) [default: out/<name of the job>.json]
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Only read the job and say whether it is one: nothing is fetched or fitted
        #[arg(long)]
        check: bool,
    },
    /// Play a solution written by `sim` or `fit` in the terminal
    Play {
        /// The JSON file `tibro sim` or `tibro fit` wrote (`-`: read it from standard input)
        file: PathBuf,
        /// Do not play: print the one frame at this fraction of the time axis, 0 to 1
        #[arg(long)]
        at: Option<f64>,
        /// Size of that frame in cells
        #[arg(long, default_value = "120x40")]
        size: String,
        /// Write that frame as an SVG picture instead of printing it
        #[arg(long)]
        svg: Option<PathBuf>,
    },
    /// Run the oracle loops (propagator, derivatives, estimator) and print the numbers
    Qualify {
        /// Realisations of the chi-square consistency test
        #[arg(long, default_value_t = 200)]
        seeds: usize,
        /// Also run the Python referee: it needs `uv`, which goes to PyPI, the first time to fetch
        /// numpy, scipy and jplephem, later to ask for newer ones (the first time uv also downloads a
        /// Python, from its own release server or GitHub, if it finds none); with DOPPIO_OFFLINE set
        /// it is told to use what it has
        #[arg(long)]
        referee: bool,
        #[arg(long, default_value = "out")]
        out: PathBuf,
    },
    /// Mars Express, 2013-12-29: propagate against a precise orbit, reproduce doppio's Doppler
    /// residuals, fit one pass; writes <out>/mex.json (the inputs are public; none is bundled but the
    /// gravity field)
    Mex {
        /// The DSN Orbit Data File m00odf0l1a_odf_133630350_00.dat (PDS Geosciences Node)
        #[arg(long)]
        odf: PathBuf,
        #[arg(long, default_value = "out")]
        out: PathBuf,
    },
}

/// Exit code 0: done. 1: an error, said in one line. 2: `fit` ran and its fit failed its own verdict.
fn main() -> ExitCode {
    let done = match Cli::parse().command {
        Command::Sim { seed, out } => sim(seed, &out),
        Command::Sweep => sweep(),
        Command::Fit { job, out, check } => match tibro::fit::run(&job, out.as_deref(), check) {
            Ok(false) => return ExitCode::from(2),
            other => other.map(|_| ()),
        },
        Command::Play { file, at, size, svg } => play(&file, at, &size, svg.as_deref()),
        Command::Qualify { seeds, referee, out } => qualify(seeds, referee, &out),
        Command::Mex { odf, out } => tibro::mex::run(&odf, &out),
    };
    match done {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            // the whole chain, on one line
            eprintln!("Error: {e:#}");
            ExitCode::FAILURE
        }
    }
}

fn qualify(seeds: usize, referee: bool, out: &std::path::Path) -> Result<()> {
    anyhow::ensure!(seeds > 0, "--seeds wants at least one realisation");
    let eph = ephemeris(true)?;
    let start = Instant::now();
    let q = tibro::qualify::run(&eph, kernel_path(false)?.display().to_string(), seeds)?;
    std::fs::create_dir_all(out)?;
    let path = out.join("qualify.json");
    std::fs::write(&path, serde_json::to_string(&q)?)?;
    let failed = q.checks.iter().filter(|c| !c.pass).count();
    let referee = if !referee {
        "not run (--referee asks for it)"
    } else {
        // the script travels inside the binary, so that this works from any folder
        let script = out.join("referee.py");
        std::fs::write(&script, include_str!("../referee/referee.py"))?;
        let mut uv = std::process::Command::new("uv");
        uv.args(["run", "--quiet"]);
        if doppio_data::Store::open()?.offline {
            uv.arg("--offline");
        }
        match uv.arg(&script).arg(&path).status() {
            Ok(status) if status.success() => "passed",
            Ok(_) => "FAILED",
            Err(_) => "FAILED (uv did not start)",
        }
    };
    println!(
        "{} checks, {failed} failed; referee {referee}; numbers in {} ({:.0} s)",
        q.checks.len(),
        path.display(),
        start.elapsed().as_secs_f64()
    );
    anyhow::ensure!(failed == 0 && !referee.starts_with("FAILED"), "qualification failed");
    Ok(())
}

fn play(file: &std::path::Path, at: Option<f64>, size: &str, svg: Option<&std::path::Path>) -> Result<()> {
    let text = if file == std::path::Path::new("-") {
        std::io::read_to_string(std::io::stdin())
    } else {
        std::fs::read_to_string(file)
    }
    .with_context(|| format!("cannot read {}", file.display()))?;
    let report = tibro::report::Report::from_json(&text)
        .with_context(|| format!("{} is not a solution written by `tibro sim` or `tibro fit`", file.display()))?;
    let Some(at) = at.or(svg.map(|_| 1.0)) else {
        return tibro::screen::run(report);
    };
    anyhow::ensure!(tibro::screen::playable(&report), "{}: {}", file.display(), tibro::screen::NOTHING);
    anyhow::ensure!(at.is_finite(), "--at wants a fraction of the time axis, 0 to 1");
    let (w, h) = size
        .split_once('x')
        .and_then(|(w, h)| Some((w.parse().ok()?, h.parse().ok()?)))
        .filter(|&(w, h): &(u16, u16)| w >= 64 && h >= 18)
        .with_context(|| format!("--size wants columns x rows, at least 64x18, like 120x40, not {size:?}"))?;
    match svg {
        Some(path) => std::fs::write(path, tibro::screen::render_svg(&report, at, w, h))
            .with_context(|| format!("cannot write {}", path.display()))?,
        None => print!("{}", tibro::screen::render_text(&report, at, w, h)),
    }
    Ok(())
}

fn sim(seed: u64, out: &std::path::Path) -> Result<()> {
    let eph = ephemeris(true)?;
    let start = Instant::now();
    let case = Case::new(&Scenario::juice(), &eph)?;
    let report = case.report(seed)?;
    let path = out.join(format!("{}.json", report.scenario.name));
    std::fs::create_dir_all(out)
        .and_then(|()| std::fs::write(&path, serde_json::to_string(&report)?))
        .with_context(|| format!("cannot write {}", path.display()))?;
    let s = &report.scenario;
    println!("{}", s.title);
    println!(
        "epoch {}, arc {:.0} h, {:.3} au at declination {:+.1} deg; {} passes",
        s.epoch, s.arc_hours, s.range_au, s.declination_deg, case.n_pass
    );
    println!(
        "noise: Doppler {} mHz per {} s point, {} mHz per-pass offset; VLBI point {:.2} x {:.2} mas (east, north)",
        s.doppler_sigma_mhz, s.doppler_step_s, s.doppler_bias_mhz, s.vlbi_point_mas[0], s.vlbi_point_mas[1]
    );
    for sol in &report.solutions {
        let last = sol.frames.last().expect("a solution has frames");
        println!(
            "{:15} {:5} Doppler, {:2} delays, {} iterations: sky ellipse {:.4} x {:.4} km at PA {:.1} deg, line of sight {:.4} km; \
             estimate off by ({:+.3}, {:+.3}) km; batch vs filter {:.1e} sigma",
            sol.label,
            last.n_doppler,
            last.n_vlbi,
            sol.iterations,
            last.ellipse.a_km,
            last.ellipse.b_km,
            last.ellipse.pa_deg,
            last.sigma_pos_km[2],
            last.offset_km[0],
            last.offset_km[1],
            sol.batch_vs_sequential
        );
        for st in &sol.stats {
            println!(
                "    {:8} n = {:5}: rms before {:.4e}, after {:.4}; after / sigma {:.3}, lag-1 autocorrelation {:+.3}",
                st.kind, st.n, st.pre_rms, st.post_rms, st.post_normalised, st.post_lag1
            );
        }
    }
    println!("wrote {} in {:.1} s", path.display(), start.elapsed().as_secs_f64());
    Ok(())
}

fn sweep() -> Result<()> {
    let eph = ephemeris(true)?;
    let jobs: Vec<_> = sweep_cases()
        .into_iter()
        .flat_map(|(target, table, days, tracking, center)| {
            days.iter().map(move |&d| (target, table, d, tracking, center))
        })
        .collect();
    let rows: Vec<_> = jobs
        .par_iter()
        .map(|&(target, table, d, tracking, center)| sweep_row(&eph, target, table, d, tracking, center))
        .collect();
    println!("1-sigma error ellipse on the sky at the end of the arc, formal (no noise drawn)");
    println!(
        "{:32} {:>6} {:>6} {:>5} {:>6} {:>4}   {:>22}   {:>20}   {:>7}   {:>13}",
        "target",
        "dec",
        "au",
        "days",
        "passes",
        "VLBI",
        "Doppler only, km",
        "Doppler + VLBI, km",
        "gain",
        "VLBI pt, mas"
    );
    for row in rows {
        let r = row?;
        // with an a priori ten times looser the Doppler-only axis grows by more than a tenth
        let prior = if r.doppler_loose.ellipse.a_km > 1.1 * r.doppler.ellipse.a_km { " *" } else { "" };
        println!(
            "{:32} {:+6.1} {:6.3} {:5.1} {:6} {:4}   {:>11} x {:>8}   {:>9} x {:>8}   {:7.1}   {:5.2} x {:5.2}{prior}",
            r.target,
            r.declination_deg,
            r.range_au,
            r.days,
            r.passes,
            r.vlbi_points,
            sig3(r.doppler.ellipse.a_km),
            sig3(r.doppler.ellipse.b_km),
            sig3(r.with_vlbi.ellipse.a_km),
            sig3(r.with_vlbi.ellipse.b_km),
            r.doppler.ellipse.a_km / r.with_vlbi.ellipse.a_km,
            r.vlbi_point_mas[0],
            r.vlbi_point_mas[1]
        );
    }
    println!(
        "* mostly the a priori (10 000 km, 10 m/s), not the data: with one ten times looser the Doppler-only \
         semi-major axis grows by more than a tenth"
    );
    println!();
    println!(
        "the same, by the 1-sigma of the Doppler offset per pass (the table above has 2 mHz): semi-major axes in km"
    );
    println!(
        "{:32} {:>5}   {:>12}   {:>12} {:>12} {:>7}",
        "target", "days", "offset, mHz", "Doppler only", "with VLBI", "gain"
    );
    let offsets = [0.0, 0.2e-3, 2e-3, 20e-3];
    for (target, table, days) in [
        ("JUICE, Nov 2026", tibro::sim::JUICE_2026, 5.0),
        ("JUICE, Feb 2027", tibro::sim::JUICE_2027, 10.0),
        ("ESCAPADE Blue, Feb 2027", tibro::sim::ESCAPADE_2027, 10.0),
    ] {
        for (offset, doppler, with_vlbi) in offset_sensitivity(&eph, target, table, days, &offsets)? {
            let (a, b) = (doppler.ellipse.a_km, with_vlbi.ellipse.a_km);
            let label = if offset == 0.0 { "none".to_string() } else { format!("{}", offset * 1e3) };
            println!("{:32} {:5.1}   {:>12}   {:>12} {:>12} {:7.1}", target, days, label, sig3(a), sig3(b), a / b);
        }
    }
    Ok(())
}
