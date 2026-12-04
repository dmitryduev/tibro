//! The screen: snapshots at 80x24, 120x40 and 200x60 at the start (the a priori alone), just before the first VLBI
//! point and at the end, the keys and no panic at any size, all on the report `tibro sim` wrote
//! (`fixtures/juice-cruise.json`); and a fit of measured data (`fixtures/gr035-ht.json`, which `tibro fit` wrote),
//! on which nothing may speak of a truth. Accept changed snapshots with
//! `INSTA_UPDATE=always cargo test --test screen`, then read them.

use crossterm::event::{KeyCode, KeyModifiers};
use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use tibro::report::Report;
use tibro::screen::{self, Playback, SPEEDS};

/// What `tibro sim` wrote for the default scenario and seed (`tests/sim.rs` checks that it still does).
fn simulated() -> Report {
    Report::from_json(include_str!("../fixtures/juice-cruise.json")).unwrap()
}

#[test]
fn snapshots() {
    let report = simulated();
    let frames = &report.solutions[1].frames;
    let (start, end) = (frames[0].t_hours, frames.last().unwrap().t_hours);
    let first_vlbi = frames.iter().find(|f| f.event == "vlbi").unwrap().t_hours;
    let before = (first_vlbi - 0.01 - start) / (end - start);
    for (label, progress) in [("start", 0.0), ("before_vlbi", before), ("end", 1.0)] {
        for (w, h) in [(80, 24), (120, 40), (200, 60)] {
            insta::assert_snapshot!(format!("{label}_{w}x{h}"), screen::render_text(&report, progress, w, h));
        }
    }
}

/// No size and no playback position may panic; a terminal too small, or a report with nothing in it, gets a
/// message instead of a layout.
#[test]
fn never_panics() {
    let report = simulated();
    let sizes = [(1, 1), (2, 5), (20, 3), (63, 17), (64, 18), (65, 19), (79, 23), (80, 24), (97, 31), (300, 90)];
    for (w, h) in sizes {
        for progress in [0.0, 0.33, 0.7, 1.0] {
            assert_eq!(screen::render_text(&report, progress, w, h).lines().count(), usize::from(h));
        }
    }
    assert!(screen::render_text(&report, 0.5, 60, 20).contains("tibro play needs"));
    let empty = Report { solutions: vec![], ..report };
    assert!(screen::render_text(&empty, 0.5, 80, 24).contains("nothing to play"));
    assert!(screen::run(empty).is_err());
}

#[test]
fn keys() {
    let report = simulated();
    let frames = &report.solutions[1].frames;
    let end = frames.last().unwrap().t_hours;
    // a VLBI frame: only the second solution has it, with a Doppler frame of both on either side
    let i = frames.iter().position(|f| f.event == "vlbi").unwrap();
    let (before, vlbi, after) = (frames[i - 2].t_hours, frames[i].t_hours, frames[i + 1].t_hours);
    let mut play = Playback::at(&report, 0.0);
    let press = |play: &mut Playback, code| play.key(&report, code, KeyModifiers::NONE);
    // one frame at a time, of either solution, and not past the ends
    assert!(press(&mut play, KeyCode::Right) && play.t == frames[1].t_hours && !play.playing);
    assert!(press(&mut play, KeyCode::Left) && press(&mut play, KeyCode::Left) && play.t == 0.0);
    play.t = before;
    assert!(press(&mut play, KeyCode::Right) && play.t == vlbi);
    assert!(press(&mut play, KeyCode::Right) && play.t == after);
    assert!(press(&mut play, KeyCode::Left) && press(&mut play, KeyCode::Left) && play.t == before);
    play.t = end;
    assert!(press(&mut play, KeyCode::Right) && play.t == end);
    // space at the end plays again from the start; r does so from anywhere
    assert!(press(&mut play, KeyCode::Char(' ')) && play.t == 0.0 && play.playing);
    assert!(press(&mut play, KeyCode::Char(' ')) && !play.playing);
    play.t = 50.0;
    assert!(press(&mut play, KeyCode::Char('r')) && play.t == 0.0 && play.playing);
    // the clock runs at the chosen speed and stops at the end
    assert!(play.tick(&report, 0.5) && play.t == 0.5 * SPEEDS[play.speed]);
    for _ in 0..20 {
        press(&mut play, KeyCode::Char('+'));
    }
    assert_eq!(play.speed, SPEEDS.len() - 1);
    play.tick(&report, 10.0);
    assert!(play.t == end && !play.playing);
    for _ in 0..20 {
        press(&mut play, KeyCode::Char('-'));
    }
    assert_eq!(play.speed, 0);
    // the views settle, and then nothing moves
    while play.tick(&report, 0.1) {}
    let area = Rect::new(0, 0, 120, 40);
    screen::draw(&report, &play, &mut Buffer::empty(area), area);
    assert!(!press(&mut play, KeyCode::Char('q')) && !press(&mut play, KeyCode::Esc));
    assert!(!play.key(&report, KeyCode::Char('c'), KeyModifiers::CONTROL));
}

/// A fit of measured data plays on the same screen: one solution, the a priori where the simulation has the truth.
#[test]
fn a_fit_plays_too() {
    let report = Report::from_json(include_str!("../fixtures/gr035-ht.json")).unwrap();
    for (w, h) in [(80, 24), (120, 40)] {
        insta::assert_snapshot!(format!("fit_end_{w}x{h}"), screen::render_text(&report, 1.0, w, h));
    }
    // no label that would be false for a fit, at any size or moment
    for (w, h) in [(64, 18), (80, 24), (120, 40), (200, 60)] {
        for progress in [0.0, 0.5, 1.0] {
            let text = screen::render_text(&report, progress, w, h);
            assert_eq!(text.lines().count(), usize::from(h));
            for word in ["truth", "SIM", "VLBI", "delays", "seed", "pass bias", "○"] {
                assert!(!text.contains(word), "{word:?} on a fit's screen at {w}x{h}:\n{text}");
            }
            assert!(text.contains("REAL") && !text.contains("NOT A FIT"));
        }
    }
    assert!(screen::render_text(&report, 1.0, 120, 40).contains("┼ a priori"));
    // a fit that failed its own verdict says so first
    let mut failed = report.clone();
    failed.verdict.as_mut().unwrap().pass = false;
    assert!(screen::render_text(&failed, 1.0, 80, 24).lines().next().unwrap().contains("NOT A FIT"));
    // its whole span plays in 12 s at the speed it starts with, however short the pass
    let frames = &report.solutions[0].frames;
    let (start, end) = (frames[0].t_hours, frames.last().unwrap().t_hours);
    let mut play = Playback::at(&report, start);
    play.playing = true;
    play.tick(&report, 6.0);
    assert!((play.t - 0.5 * (start + end)).abs() < 1e-9 && play.playing);
    play.tick(&report, 6.1);
    assert!(play.t == end && !play.playing);
}
