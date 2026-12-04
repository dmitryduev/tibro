//! The screen: plays a [`crate::report::Report`] in the terminal.
//!
//! One page: the 1-sigma error ellipse on the plane of the sky (Doppler only left behind as a dim ghost, the
//! solution that takes VLBI drawn bright), the sigmas of both solutions at the playhead, the history of the
//! semi-major axis on a log axis, and the post-fit residuals. Nothing is interpolated: what is shown at time t is
//! the filter after the last observation before t; only the zoom of the sky views is eased. [`draw`] is a pure
//! function of the report, the playback state and the area.
//!
//! A fit of measured data (`tibro fit`) plays on the same page with its one solution. It has no truth: the
//! crosshair of the sky is then the a priori, the ellipse sits on the estimate, and the header says whether the
//! fit passed its own verdict.
//!
//! The look and the small helpers (theme, Braille canvas, panel, clipped text, palette fallback) are those of
//! crema, the terminal UI of doppio (MIT, same author): `crates/doppio-tui/src/theme.rs` and `draw.rs`.

use std::io::IsTerminal;
use std::time::{Duration, Instant};

use anyhow::{Context, Result};
use crossterm::event::{self, Event, KeyCode, KeyEventKind, KeyModifiers};
use ratatui::DefaultTerminal;
use ratatui::buffer::{Buffer, Cell};
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, BorderType, Paragraph, Widget};

use crate::report::{Ellipse, Estimate, Frame, Report, Residual};

/// The espresso theme of crema (`crates/doppio-tui/src/theme.rs`), the colours this screen uses.
mod theme {
    use ratatui::buffer::Buffer;
    use ratatui::style::{Color, Modifier, Style};

    pub const BG: Color = Color::Rgb(0x16, 0x0f, 0x0c);
    pub const PANEL: Color = Color::Rgb(0x1d, 0x15, 0x11);
    pub const BORDER: Color = Color::Rgb(0x5a, 0x43, 0x35);
    pub const MUTED: Color = Color::Rgb(0x8c, 0x76, 0x66);
    pub const TEXT: Color = Color::Rgb(0xe6, 0xd8, 0xc6);
    pub const FOAM: Color = Color::Rgb(0xfc, 0xf4, 0xe6);
    pub const CREMA: Color = Color::Rgb(0xe5, 0xb9, 0x7d);
    pub const CARAMEL: Color = Color::Rgb(0xc8, 0x8a, 0x3c);
    pub const SIGNAL: Color = Color::Rgb(0x5a, 0xd2, 0xf6);
    pub const SIGNAL_DIM: Color = Color::Rgb(0x27, 0x66, 0x86);
    pub const GOOD: Color = Color::Rgb(0x9f, 0xc9, 0x7c);
    pub const BAD: Color = Color::Rgb(0xe0, 0x6c, 0x5a);

    pub fn text() -> Style {
        Style::new().fg(TEXT)
    }
    pub fn muted() -> Style {
        Style::new().fg(MUTED)
    }
    pub fn label() -> Style {
        Style::new().fg(CARAMEL)
    }
    pub fn strong() -> Style {
        Style::new().fg(FOAM).add_modifier(Modifier::BOLD)
    }
    pub fn fg(c: Color) -> Style {
        Style::new().fg(c)
    }

    /// Nearest xterm-256 index of an RGB colour: the best of the eight cube colours around it and the grey ramp,
    /// by a distance that also counts the differences between the channels, so that browns stay brown, not olive.
    fn xterm(r: u8, g: u8, b: u8) -> u8 {
        const LEVELS: [i32; 6] = [0, 95, 135, 175, 215, 255];
        let (r, g, b) = (i32::from(r), i32::from(g), i32::from(b));
        let below = |v: i32| LEVELS.iter().rposition(|l| *l <= v).unwrap_or(0).min(4);
        let rgb = |i: u8| match i {
            232.. => [8 + 10 * i32::from(i - 232); 3],
            _ => [(i - 16) / 36, (i - 16) / 6 % 6, (i - 16) % 6].map(|k| LEVELS[usize::from(k)]),
        };
        let distance = |i: &u8| {
            let c = rgb(*i);
            let (dr, dg, db) = (c[0] - r, c[1] - g, c[2] - b);
            dr * dr + dg * dg + db * db + (dr - dg).pow(2) + (dg - db).pow(2)
        };
        let grey = 232 + (((r + g + b) / 3 - 8).clamp(0, 230) / 10) as u8;
        let (ri, gi, bi) = (below(r), below(g), below(b));
        let cube = (0..8).map(|k| (16 + 36 * (ri + (k & 1)) + 6 * (gi + (k >> 1 & 1)) + bi + (k >> 2)) as u8);
        cube.chain([grey]).min_by_key(distance).unwrap_or(grey)
    }

    /// Fallback palette: rewrite every RGB colour of a finished frame as an indexed xterm-256 colour.
    pub fn downgrade(buf: &mut Buffer) {
        let conv = |c: Color| match c {
            Color::Rgb(r, g, b) => Color::Indexed(xterm(r, g, b)),
            other => other,
        };
        for cell in &mut buf.content {
            cell.fg = conv(cell.fg);
            cell.bg = conv(cell.bg);
        }
    }
}

/// The two solutions keep crema's colours for their observables: Doppler is signal blue, delays are crema.
const DOPPLER: Color = theme::SIGNAL;
const VLBI: Color = theme::CREMA;

/// Hours of the campaign per second of wall clock (for a fit: times [`pace`]).
pub const SPEEDS: [f64; 8] = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];

// --- drawing helpers (crema, `crates/doppio-tui/src/draw.rs`) -------------------------------------------------------------

/// A grid of Braille dots (2 x 4 per cell) over `area`. Dots of all colours merge within a cell; the cell takes the
/// colour of the highest-priority dot. Dot coordinates are (x right, y down), origin top-left.
struct Braille {
    area: Rect,
    w: usize,
    h: usize,
    bits: Vec<u8>,
    color: Vec<(u8, Color)>,
}

impl Braille {
    fn new(area: Rect) -> Self {
        let (w, h) = (area.width as usize, area.height as usize);
        Braille { area, w, h, bits: vec![0; w * h], color: vec![(0, Color::Reset); w * h] }
    }
    /// Size in dots.
    fn size(&self) -> (f64, f64) {
        ((self.w * 2) as f64, (self.h * 4) as f64)
    }
    fn dot(&mut self, x: f64, y: f64, color: Color, prio: u8) {
        if !(x >= 0.0 && y >= 0.0 && x < (self.w * 2) as f64 && y < (self.h * 4) as f64) {
            return;
        }
        const BIT: [[u8; 2]; 4] = [[0x01, 0x08], [0x02, 0x10], [0x04, 0x20], [0x40, 0x80]];
        let (xi, yi) = (x as usize, y as usize);
        let i = yi / 4 * self.w + xi / 2;
        self.bits[i] |= BIT[yi % 4][xi % 2];
        if prio >= self.color[i].0 {
            self.color[i] = (prio, color);
        }
    }
    /// Straight line; `dash` > 1 draws only every `dash`-th dot. (Unlike crema's, the dots are rounded to the
    /// grid: the dashes of a long axis-parallel line stay evenly spaced.)
    #[allow(clippy::too_many_arguments)]
    fn line(&mut self, x0: f64, y0: f64, x1: f64, y1: f64, color: Color, prio: u8, dash: usize) {
        if !(x0.is_finite() && y0.is_finite() && x1.is_finite() && y1.is_finite()) {
            return;
        }
        let steps = ((x1 - x0).abs().max((y1 - y0).abs()).ceil() as usize).clamp(1, 4000);
        for k in (0..=steps).step_by(dash.max(1)) {
            let f = k as f64 / steps as f64;
            self.dot((x0 + (x1 - x0) * f).round(), (y0 + (y1 - y0) * f).round(), color, prio);
        }
    }
    /// Writes the non-empty cells, leaving whatever was drawn underneath elsewhere.
    fn render(&self, buf: &mut Buffer) {
        for (i, &bits) in self.bits.iter().enumerate().filter(|(_, b)| **b != 0) {
            let pos = (self.area.x + (i % self.w) as u16, self.area.y + (i / self.w) as u16);
            if let Some(cell) = buf.cell_mut(pos) {
                cell.set_char(char::from_u32(0x2800 + u32::from(bits)).unwrap_or(' ')).set_fg(self.color[i].1);
            }
        }
    }
}

/// Clipped text at cell (x, y) relative to `area`. Returns the number of cells written.
fn put(buf: &mut Buffer, area: Rect, x: i32, y: i32, s: &str, style: Style) -> usize {
    if y < 0 || y >= i32::from(area.height) {
        return 0;
    }
    let mut n = 0;
    for (i, ch) in s.chars().enumerate() {
        let cx = x + i as i32;
        if cx < 0 || cx >= i32::from(area.width) {
            continue;
        }
        if let Some(cell) = buf.cell_mut((area.x + cx as u16, area.y + y as u16)) {
            cell.set_char(ch).set_style(style);
            n += 1;
        }
    }
    n
}

/// `s` cut to `width` cells, with an ellipsis when something had to go.
fn fit(s: &str, width: usize) -> String {
    if s.chars().count() <= width {
        return s.into();
    }
    s.chars().take(width.saturating_sub(1)).chain(std::iter::once('…')).collect()
}

/// Rounded panel with a caramel title; returns the inner area after rendering the frame.
fn panel<'a>(buf: &mut Buffer, area: Rect, title: impl Into<Line<'a>>) -> Rect {
    let block = Block::bordered()
        .border_type(BorderType::Rounded)
        .border_style(theme::fg(theme::BORDER))
        .title(title.into().style(theme::label()))
        .style(Style::new().bg(theme::PANEL));
    let inner = block.inner(area);
    block.render(area, buf);
    inner
}

// --- numbers -------------------------------------------------------------------------------------------------------

/// Three significant digits (all of them above 1000), without an exponent: `5720`, `12.4`, `0.310`.
pub fn sig3(v: f64) -> String {
    if !v.is_finite() {
        return "--".into();
    }
    let digits = if v == 0.0 { 0 } else { (2 - v.abs().log10().floor() as i32).clamp(0, 6) as usize };
    format!("{v:.digits$}")
}

/// [`sig3`] without the trailing zeros, for numbers that were chosen, not measured: `2`, `0.5`, `10000`.
fn short(v: f64) -> String {
    let s = sig3(v);
    if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').into() } else { s }
}

/// A length given in km, in km or, under one kilometre, in metres.
fn dist(km: f64, number: fn(f64) -> String) -> String {
    if km.abs() >= 0.9995 { format!("{} km", number(km)) } else { format!("{} m", number(km * 1e3)) }
}

/// The leading `parts` that fit in `width` cells, joined with " · ".
fn join(parts: &[String], width: usize) -> String {
    let mut out = String::new();
    for part in parts {
        let more = if out.is_empty() { part.clone() } else { format!("{out} · {part}") };
        if more.chars().count() > width {
            break;
        }
        out = more;
    }
    out
}

// --- playback ------------------------------------------------------------------------------------------------------

/// Where the player is: all that [`draw`] needs besides the report.
pub struct Playback {
    /// Playhead [h from the epoch].
    pub t: f64,
    pub playing: bool,
    /// Index into [`SPEEDS`].
    pub speed: usize,
    /// Half-extents (east, north) [km] of the two sky views; they chase their ellipses in log scale.
    view: [[f64; 2]; 2],
}

/// What a report that is not [`playable`] gets instead of a layout.
pub const NOTHING: &str = "nothing to play: the report has no solution with frames";

/// Is there something to play: a solution (the simulation has two), each with at least its a priori frame.
pub fn playable(report: &Report) -> bool {
    !report.solutions.is_empty() && report.solutions.iter().all(|s| !s.frames.is_empty())
}

/// Times of the first and the last frame [h].
fn span(report: &Report) -> (f64, f64) {
    let times = || report.solutions.iter().flat_map(|s| &s.frames).map(|f| f.t_hours);
    (times().fold(f64::INFINITY, f64::min), times().fold(f64::NEG_INFINITY, f64::max))
}

/// What multiplies [`SPEEDS`]: 1 for the simulation, whose five days play in 14 s at the speed it starts with. A
/// fit may be a pass of minutes or an arc of weeks: its whole span plays in 12 s at that speed.
fn pace(report: &Report) -> f64 {
    let (start, end) = span(report);
    if report.verdict.is_some() && end > start { (end - start) / 96.0 } else { 1.0 }
}

/// The frame in force at time `t`: the last one not after it.
fn frame_at(solution: &Estimate, t: f64) -> &Frame {
    &solution.frames[solution.frames.partition_point(|f| f.t_hours <= t).saturating_sub(1)]
}

impl Playback {
    /// Paused at time `t` [h], the sky views settled on their ellipses.
    pub fn at(report: &Report, t: f64) -> Self {
        let mut play = Playback { t, playing: false, speed: 3, view: [[1.0; 2]; 2] };
        play.chase(report, 1.0);
        play
    }

    /// Moves the sky views a fraction `ease` of the way (in log scale) to the ellipses at the playhead; true while
    /// they are not there yet.
    fn chase(&mut self, report: &Report, ease: f64) -> bool {
        let mut moving = false;
        for (view, solution) in self.view.iter_mut().zip(&report.solutions).filter(|_| playable(report)) {
            let f = frame_at(solution, self.t);
            let (sin, cos) = f.ellipse.pa_deg.to_radians().sin_cos();
            let (a, b) = (f.ellipse.a_km, f.ellipse.b_km);
            // the box around the ellipse, or around the estimate where that lies outside, and a margin; in a
            // fit the ellipse sits on the estimate, and the box holds it and the a priori at the centre
            let (east, north) = ((a * sin).hypot(b * cos), (a * cos).hypot(b * sin));
            let (east, north) = if report.verdict.is_some() {
                (east + f.offset_km[0].abs(), north + f.offset_km[1].abs())
            } else {
                (east.max(f.offset_km[0].abs()), north.max(f.offset_km[1].abs()))
            };
            for (half, target) in view.iter_mut().zip([east, north]) {
                let target = (1.15 * target).max(1e-9);
                *half *= (target / *half).powf(ease);
                moving |= (target / *half).ln().abs() > 1e-3;
            }
        }
        moving
    }

    /// Advances the playhead by `dt` seconds of wall clock and eases the views; true while something moves.
    pub fn tick(&mut self, report: &Report, dt: f64) -> bool {
        let end = span(report).1;
        if self.playing {
            self.t = (self.t + dt * SPEEDS[self.speed] * pace(report)).min(end);
            self.playing = self.t < end;
        }
        self.chase(report, 1.0 - (-dt / 0.2).exp()) || self.playing
    }

    /// Applies a key; false when it asks to quit.
    pub fn key(&mut self, report: &Report, code: KeyCode, modifiers: KeyModifiers) -> bool {
        let (start, end) = span(report);
        let times = || report.solutions.iter().flat_map(|s| &s.frames).map(|f| f.t_hours);
        match code {
            KeyCode::Char('q') | KeyCode::Esc => return false,
            KeyCode::Char('c') if modifiers.contains(KeyModifiers::CONTROL) => return false,
            KeyCode::Char(' ') => {
                // at the end, space plays again from the start
                if self.t >= end {
                    self.t = start;
                }
                self.playing = !self.playing;
            }
            KeyCode::Char('r') => (self.t, self.playing) = (start, true),
            // one frame of either solution
            KeyCode::Right => (self.t, self.playing) = (times().filter(|t| *t > self.t).fold(end, f64::min), false),
            KeyCode::Left => (self.t, self.playing) = (times().filter(|t| *t < self.t).fold(start, f64::max), false),
            KeyCode::Char('+' | '=') => self.speed = (self.speed + 1).min(SPEEDS.len() - 1),
            KeyCode::Char('-' | '_') => self.speed = self.speed.saturating_sub(1),
            _ => {}
        }
        true
    }
}

/// The interactive player: space plays and pauses, left and right step one frame, r restarts, + and - change the
/// speed, q or Esc quits.
pub fn run(report: Report) -> Result<()> {
    anyhow::ensure!(playable(&report), NOTHING);
    // without 24-bit colour the frame is mapped to the xterm-256 palette, as crema does
    let truecolor = std::env::var("COLORTERM").is_ok_and(|v| v.contains("truecolor") || v.contains("24bit"));
    // asked before anything is switched on: into a pipe, even a failed start leaves escape codes
    // (the keys come from the terminal itself where standard input brought the solution)
    anyhow::ensure!(std::io::stdout().is_terminal(), "the player needs a terminal (for one frame as text, add --at 1)");
    // raw mode and the alternate screen, with a hook that leaves both on a panic
    let terminal = ratatui::try_init().context("the player needs a terminal");
    let result = terminal.and_then(|mut terminal| play(&mut terminal, &report, truecolor));
    // (also where it did not get that far: what was switched on is switched off)
    let _ = ratatui::try_restore();
    result
}

fn play(terminal: &mut DefaultTerminal, report: &Report, truecolor: bool) -> Result<()> {
    let mut play = Playback::at(report, span(report).0);
    play.playing = true;
    let mut last = Instant::now();
    loop {
        // (a stalled terminal, or the wait for a key while paused, must not make the playhead jump)
        let dt = last.elapsed().as_secs_f64().min(0.1);
        last = Instant::now();
        let moving = play.tick(report, dt);
        terminal.draw(|f| {
            let area = f.area();
            draw(report, &play, f.buffer_mut(), area);
            if !truecolor {
                theme::downgrade(f.buffer_mut());
            }
        })?;
        // ~30 frames per second while something moves, otherwise wait for a key (or a resize)
        let wait = Duration::from_millis(if moving { 33 } else { 500 });
        if event::poll(wait.saturating_sub(last.elapsed()))?
            && let Event::Key(key) = event::read()?
            && key.kind == KeyEventKind::Press
            && !play.key(report, key.code, key.modifiers)
        {
            return Ok(());
        }
    }
}

/// One frame at playback position `progress` in [0, 1] of the time axis, paused.
fn render(report: &Report, progress: f64, width: u16, height: u16) -> Buffer {
    let area = Rect::new(0, 0, width, height);
    let mut buf = Buffer::empty(area);
    let (start, end) = span(report);
    draw(report, &Playback::at(report, start + progress.clamp(0.0, 1.0) * (end - start)), &mut buf, area);
    buf
}

/// That frame as plain text, trailing blanks trimmed.
pub fn render_text(report: &Report, progress: f64, width: u16, height: u16) -> String {
    let buf = render(report, progress, width, height);
    let rows = buf.content.chunks(usize::from(width).max(1));
    rows.map(|row| row.iter().map(Cell::symbol).collect::<String>().trim_end().to_string() + "\n").collect()
}

/// That frame as a standalone SVG, in the colours of the screen.
pub fn render_svg(report: &Report, progress: f64, width: u16, height: u16) -> String {
    let rgb = |c: Color| if let Color::Rgb(r, g, b) = c { (r, g, b) } else { (0, 0, 0) };
    crate::svg::svg(&render(report, progress, width, height), rgb(theme::BG), rgb(theme::TEXT))
}

// --- the frame -----------------------------------------------------------------------------------------------------

/// One frame of the screen: a pure function of the report, the playback state and the area.
pub fn draw(report: &Report, play: &Playback, buf: &mut Buffer, area: Rect) {
    Block::new().style(Style::new().bg(theme::BG).fg(theme::TEXT)).render(area, buf);
    let complaint = if area.width < 64 || area.height < 18 {
        Some("tibro play needs 64 x 18 cells")
    } else if !playable(report) {
        Some(NOTHING)
    } else {
        None
    };
    if let Some(text) = complaint {
        let x = (i32::from(area.width) - text.chars().count() as i32) / 2;
        put(buf, area, x, i32::from(area.height) / 2, text, theme::muted());
        return;
    }
    // the simulation has two solutions, a fit one: then both columns are it
    let last = report.solutions.len() - 1;
    let now = [0, last].map(|k| frame_at(&report.solutions[k], play.t));
    let [head, body, foot] =
        Layout::vertical([Constraint::Length(2), Constraint::Fill(1), Constraint::Length(1)]).areas(area);
    header(buf, head, report);
    let (start, end) = span(report);
    footer(buf, foot, play, now[1], (play.t - start) / (end - start).max(1e-9), pace(report));
    // The sky and the table take half, and where they can the rows the table has. The two time strips share the
    // rest if that leaves each eight rows; else the residuals go and the history keeps ten rows at most.
    let strips = body.height - (body.height / 2).max(13).min(body.height.saturating_sub(7));
    let (hist, resid) = if strips >= 16 { (strips - strips / 2, strips / 2) } else { (strips.min(10), 0) };
    let [top, hist, resid] =
        Layout::vertical([Constraint::Fill(1), Constraint::Length(hist), Constraint::Length(resid)]).areas(body);
    let [skies, numbers] = Layout::horizontal([Constraint::Fill(1), Constraint::Length(44)]).areas(top);
    let label = |k: usize| (report.solutions[k].label.as_str(), [DOPPLER, VLBI][k]);
    let fit = report.verdict.is_some();
    if last == 1 && skies.width >= 68 {
        // room for two: each view follows the ellipse of its own solution
        let [left, right] = Layout::horizontal([Constraint::Fill(1), Constraint::Fill(1)]).areas(skies);
        sky(buf, left, label(0), now, play.view[0], fit);
        sky(buf, right, label(1), now, play.view[1], fit);
    } else {
        sky(buf, skies, label(0), now, play.view[0], fit);
    }
    table(buf, numbers, report, now);
    history(buf, hist, report, play.t, now);
    if resid.height > 0 {
        residuals(buf, resid, report, play.t);
    }
}

/// Two rows: what this is, and what its numbers are made of.
fn header(buf: &mut Buffer, area: Rect, report: &Report) {
    let s = &report.scenario;
    Block::new().style(Style::new().bg(theme::PANEL)).render(area, buf);
    let badge = |c: Color| Style::new().fg(theme::BG).bg(c).add_modifier(Modifier::BOLD);
    let mut x = put(buf, area, 0, 0, " tibro ", badge(theme::CREMA)) as i32 + 1;
    // every number on this screen is simulated, or a fit of measured data: said first, and for a fit whether
    // it passed its own verdict
    let narrow = area.width < 100;
    let kind = match (&report.verdict, narrow) {
        (None, true) => " SIM ",
        (None, false) => " SIMULATED ",
        (Some(_), true) => " REAL ",
        (Some(_), false) => " REAL DATA ",
    };
    x += put(buf, area, x, 0, kind, badge(theme::CARAMEL)) as i32 + 1;
    if report.verdict.as_ref().is_some_and(|v| !v.pass) {
        x += put(buf, area, x, 0, " NOT A FIT ", badge(theme::BAD)) as i32 + 1;
    }
    x += put(buf, area, x, 0, &fit(&s.title, (i32::from(area.width) - x).max(0) as usize), theme::strong()) as i32;
    let tag = format!("{} · {} ", s.target, s.epoch);
    let at = i32::from(area.width) - tag.chars().count() as i32;
    if at > x + 2 {
        put(buf, area, at, 0, &tag, theme::muted());
    }
    // most important first; what does not fit is left out
    let prior = format!("prior {} km, {} m/s", short(s.prior_pos_km), short(s.prior_vel_m_s));
    let place = [format!("{} au", sig3(s.range_au)), format!("δ {:+.1}°", s.declination_deg)];
    let parts: Vec<String> = match &report.verdict {
        None => vec![
            format!("Doppler {} mHz / {} s", short(s.doppler_sigma_mhz), short(s.doppler_step_s)),
            format!("VLBI {} ps", short(s.vlbi_sigma_ps)),
            prior,
            format!("pass bias {} mHz", short(s.doppler_bias_mhz)),
            format!("one VLBI point {} × {} mas (E × N)", sig3(s.vlbi_point_mas[0]), sig3(s.vlbi_point_mas[1])),
        ],
        // what each input was weighted with, and what the fit made of it
        Some(v) => (v.inputs.iter())
            .map(|i| format!("{} {} {}, post-fit {} σ", i.name, sig3(i.sigma), i.unit, sig3(i.post_rms_over_sigma)))
            .chain([prior, format!("offset {} mHz", short(s.doppler_bias_mhz))])
            .collect(),
    };
    let parts: Vec<String> = parts.into_iter().chain(place).collect();
    put(buf, area, 0, 1, " 1σ", theme::label());
    put(buf, area, 4, 1, &join(&parts, usize::from(area.width).saturating_sub(5)), theme::text());
}

/// The key bar: play state, speed, the playhead and what arrived last on the left, the keys on the right, and
/// between them, where there is room, a scrub bar with its knob at fraction `at`. `pace` is 1 for the simulation.
fn footer(buf: &mut Buffer, area: Rect, play: &Playback, last: &Frame, at: f64, pace: f64) {
    Block::new().style(Style::new().bg(theme::PANEL)).render(area, buf);
    let (icon, color) = if play.playing { ("▸", theme::GOOD) } else { ("‖", theme::CARAMEL) };
    put(buf, area, 1, 0, icon, theme::fg(color).add_modifier(Modifier::BOLD));
    if pace == 1.0 {
        put(buf, area, 3, 0, &format!("{} h/s", SPEEDS[play.speed]), theme::muted());
        put(buf, area, 11, 0, &format!("{:>6.1} h", play.t), theme::strong());
    } else {
        // a fit: a multiple of its own pace, and a playhead to the hundredth of an hour
        put(buf, area, 3, 0, &format!("{}×", SPEEDS[play.speed]), theme::muted());
        put(buf, area, 11, 0, &format!("{:>6.2} h", play.t), theme::strong());
    }
    let (word, color) = match last.event.as_str() {
        "vlbi" => ("VLBI", VLBI),
        "doppler" => ("Doppler", DOPPLER),
        _ => ("prior", theme::MUTED),
    };
    put(buf, area, 21, 0, word, theme::fg(color).add_modifier(Modifier::BOLD));
    let x = 29;
    // on a narrow terminal the hints go one by one; the way out stays
    let mut hints = vec![("space", "play"), ("←→", "step"), ("+/-", "speed"), ("r", "restart"), ("q", "quit")];
    let width = |hints: &[(&str, &str)]| {
        hints.iter().map(|(key, word)| (key.chars().count() + word.chars().count() + 3) as i32).sum::<i32>() - 1
    };
    while hints.len() > 1 && width(&hints) > i32::from(area.width) - x {
        hints.remove(hints.len() - 2);
    }
    let hx = i32::from(area.width) - width(&hints);
    let mut col = hx;
    for (key, word) in &hints {
        col += put(buf, area, col, 0, key, theme::label()) as i32 + 1;
        col += put(buf, area, col, 0, word, theme::muted()) as i32 + 2;
    }
    let w = hx - 1 - x;
    if w >= 10 {
        let knob = (at * f64::from(w - 1)).round() as i32;
        for i in 0..w {
            let (ch, color) = match i.cmp(&knob) {
                std::cmp::Ordering::Less => ("━", theme::CARAMEL),
                std::cmp::Ordering::Equal => ("●", theme::FOAM),
                std::cmp::Ordering::Greater => ("─", theme::BORDER),
            };
            put(buf, area, x + i, 0, ch, theme::fg(color));
        }
    }
}

/// The plane of the sky at the mapping epoch, north up and east to the left, around the truth: the 1-sigma
/// ellipses of both solutions and their estimates, at the scale `view` (half-extents east and north [km]).
/// For a `fit` of measured data the centre is the a priori, and the ellipse of its one solution is drawn
/// where it belongs, around the estimate.
fn sky(buf: &mut Buffer, area: Rect, fitted: (&str, Color), now: [&Frame; 2], view: [f64; 2], fit: bool) {
    let title =
        Line::from(vec![Span::raw(" sky, scaled to "), Span::styled(format!("{} ", fitted.0), theme::fg(fitted.1))]);
    let inner = panel(buf, area, title);
    if inner.width < 4 || inner.height < 3 {
        return;
    }
    // the last row is the legend
    let legend = Rect { y: inner.bottom() - 1, height: 1, ..inner };
    let mut c = Braille::new(Rect { height: inner.height - 1, ..inner });
    let (w, h) = c.size();
    let (ox, oy) = (w / 2.0, h / 2.0);
    // dots per km: the view fills the panel, the pixels stay square
    let scale = ((ox - 1.0) / view[0]).min((oy - 1.0) / view[1]);
    // the truth (a fit: the a priori)
    c.line(0.0, oy, w, oy, theme::BORDER, 0, 4);
    c.line(ox, 0.0, ox, h, theme::BORDER, 0, 4);
    // Doppler only is the dim ghost. The solution that takes VLBI is bright, and turns from the colour of Doppler
    // to that of VLBI with its first VLBI point: until then the two are one.
    let bright = if now[1].n_vlbi > 0 { VLBI } else { DOPPLER };
    if fit {
        let at = now[1].offset_km.map(|km| km * scale);
        outline(&mut c, now[1].ellipse, scale, bright, 2, at);
    } else {
        outline(&mut c, now[0].ellipse, scale, theme::SIGNAL_DIM, 1, [0.0; 2]);
        outline(&mut c, now[1].ellipse, scale, bright, 2, [0.0; 2]);
    }
    c.render(buf);
    // the estimates, minus the truth (a fit: minus the a priori)
    let marks = if fit { vec![(now[1], "●", bright)] } else { vec![(now[0], "○", DOPPLER), (now[1], "●", VLBI)] };
    for (f, glyph, color) in marks {
        let (x, y) = (ox - f.offset_km[0] * scale, oy - f.offset_km[1] * scale);
        put(buf, c.area, (x / 2.0).floor() as i32, (y / 4.0).floor() as i32, glyph, theme::fg(color));
    }
    // scale bar, in the dots of the canvas above it: the largest of 1, 2, 5 x 10^n km within a third of the width
    let room = w / 3.0 / scale;
    let decade = 10f64.powf(room.log10().floor());
    let bar = [5.0, 2.0, 1.0].map(|m| m * decade).into_iter().find(|b| *b <= room).unwrap_or(decade);
    let mut rule = Braille::new(legend);
    let (x0, x1) = (2.0, 2.0 + bar * scale);
    rule.line(x0, 2.0, x1, 2.0, theme::MUTED, 0, 1);
    rule.line(x0, 1.0, x0, 3.0, theme::MUTED, 0, 1);
    rule.line(x1, 1.0, x1, 3.0, theme::MUTED, 0, 1);
    rule.render(buf);
    let at = (x1.round() / 2.0) as i32 + 2;
    let end = at + put(buf, legend, at, 0, &dist(bar, short), theme::text()) as i32;
    // north is up and east is to the left, as on the sky; the crosshair is the truth, which a fit does not have
    for key in [if fit { "N↑ E← ┼ a priori" } else { "N↑ E← ┼ truth" }, "N↑ E←"] {
        let x = i32::from(legend.width) - key.chars().count() as i32 - 1;
        if x > end {
            put(buf, legend, x, 0, key, theme::muted());
            break;
        }
    }
}

/// The outline of an ellipse `at` dots east and north of the centre of the canvas, `scale` dots per km, east to
/// the left. Every dot of the canvas is tested against the curve (by its first-order distance to it), so that an
/// ellipse far larger than the view still shows the part that crosses it, and one far smaller is still a speck.
fn outline(c: &mut Braille, e: Ellipse, scale: f64, color: Color, prio: u8, at: [f64; 2]) {
    let (w, h) = c.size();
    let (sin, cos) = e.pa_deg.to_radians().sin_cos();
    // semi-axes [dots], at least half a dot: a needle is still a line
    let (a, b) = ((e.a_km * scale).max(0.5), (e.b_km * scale).max(0.5));
    for yi in 0..h as usize {
        for xi in 0..w as usize {
            let (east, north) = (w / 2.0 - (xi as f64 + 0.5) - at[0], h / 2.0 - (yi as f64 + 0.5) - at[1]);
            // along the major axis (at the position angle, from north through east) and across it
            let (u, v) = (east * sin + north * cos, east * cos - north * sin);
            let f = (u / a).powi(2) + (v / b).powi(2) - 1.0;
            let slope = 2.0 * (u / (a * a)).hypot(v / (b * b));
            if f.abs() < 0.6 * slope {
                c.dot(xi as f64, yi as f64, color, prio);
            }
        }
    }
}

/// The numbers at the playhead, the two solutions side by side (the one of a fit alone); on a tall screen,
/// the scenario underneath.
fn table(buf: &mut Buffer, area: Rect, report: &Report, now: [&Frame; 2]) {
    const AXES: [&str; 3] = ["east", "north", "sight"];
    let s = &report.scenario;
    let two = report.solutions.len() > 1;
    let inner = panel(buf, area, format!(" 1σ at the map epoch, {} h ", short(s.map_hours)));
    let cells = |label: &str, v: [String; 2], styles: [Style; 2]| {
        Line::from(vec![
            Span::styled(format!(" {label:<10}"), theme::label()),
            Span::styled(format!("{:<15}", v[0]), styles[0]),
            Span::styled(v[1].clone(), styles[1]),
        ])
    };
    let row = |label: &str, value: &dyn Fn(&Frame) -> String| {
        cells(label, [value(now[0]), if two { value(now[1]) } else { String::new() }], [theme::text(); 2])
    };
    let mm_s = |v: f64| format!("{} mm/s", sig3(v));
    // the header doubles as the legend of the sky panels
    let legend = if two {
        [format!("○ {}", report.solutions[0].label), format!("● {}", report.solutions[1].label)]
    } else {
        [format!("● {}", report.solutions[0].label), String::new()]
    };
    let velocity = if inner.height >= 13 {
        (0..3).map(|i| row(&format!("σ v {}", AXES[i]), &|f| mm_s(f.sigma_vel_mm_s[i]))).collect()
    } else {
        // short of rows, the three axes in one: the root of the sum of their squares
        vec![row("σ v 3-D", &|f| mm_s(f.sigma_vel_mm_s.iter().map(|v| v * v).sum::<f64>().sqrt()))]
    };
    let ratio = sig3(now[0].ellipse.a_km / now[1].ellipse.a_km);
    let position = (0..3).map(|i| row(&format!("σ {}", AXES[i]), &|f| dist(f.sigma_pos_km[i], sig3)));
    let mut groups: [Vec<Line>; 4] = [
        std::iter::once(cells("", legend, [theme::fg(DOPPLER), theme::fg(VLBI)])).chain(position).collect(),
        velocity,
        vec![
            row("ellipse a", &|f| dist(f.ellipse.a_km, sig3)),
            row("ellipse b", &|f| dist(f.ellipse.b_km, sig3)),
            row("PA", &|f| format!("{:.1}°", f.ellipse.pa_deg)),
            cells("a ratio", [format!("{ratio} : 1"), String::new()], [theme::strong(); 2]),
        ],
        vec![row("n Doppler", &|f| f.n_doppler.to_string()), row("n delays", &|f| f.n_vlbi.to_string())],
    ];
    if !two {
        // one solution has no ratio; it says how far the estimate is from its a priori on the sky, and counts
        // its VLBI rows (delays and sky offsets) if it took any
        groups[2].pop();
        groups[3][1] = row("Δ prior", &|f| dist(f.offset_km[0].hypot(f.offset_km[1]), sig3));
        if report.solutions[0].frames.iter().any(|f| f.n_vlbi > 0) {
            groups[3].insert(1, row("n VLBI", &|f| f.n_vlbi.to_string()));
        }
    }
    // a blank row between the groups where there is room for it
    let rows: usize = groups.iter().map(Vec::len).sum();
    let gap = usize::from(inner.height) >= rows + groups.len() - 1;
    let mut lines: Vec<Line> = vec![];
    for group in groups {
        if gap && !lines.is_empty() {
            lines.push(Line::raw(""));
        }
        lines.extend(group);
    }
    let fact = |label: &str, v: String| cells(label, [fit(&v, 31), String::new()], [theme::muted(); 2]);
    lines.extend([
        Line::raw(""),
        fact("target", s.target.clone()),
        fact("epoch", format!("{} TDB", s.epoch)),
        fact("arc", format!("{} h", short(s.arc_hours))),
        fact("range", format!("{} au, δ {:+.1}°", sig3(s.range_au), s.declination_deg)),
    ]);
    // the simulation has a seed, a fit a verdict
    lines.extend(s.seed.map(|seed| fact("seed", seed.to_string())));
    lines.extend(report.verdict.as_ref().map(|v| {
        let worst = v.inputs.iter().map(|i| i.post_rms_over_sigma).fold(0.0, f64::max);
        let (word, sign) = if v.pass { ("a fit", "≤") } else { ("NOT a fit", ">") };
        fact("verdict", format!("{word}: {} σ {sign} {}", sig3(worst), short(v.limit)))
    }));
    lines.push(fact("stations", s.stations.join(", ")));
    Paragraph::new(lines).render(inner, buf);
}

/// A time strip inside a panel: the plot, the row of its time axis under it, and the gutter right of the plot for
/// the readings; the gutter on the left is for the value labels. Both strips use it, so their time axes line up.
fn strip(inner: Rect) -> Option<(Rect, Rect, Rect)> {
    const LEFT: u16 = 10;
    const RIGHT: u16 = 11;
    if inner.width < LEFT + RIGHT + 8 || inner.height < 2 {
        return None;
    }
    let plot = Rect { x: inner.x + LEFT, width: inner.width - LEFT - RIGHT, height: inner.height - 1, ..inner };
    Some((plot, Rect { y: plot.bottom(), height: 1, ..plot }, Rect { x: plot.right(), width: RIGHT, ..plot }))
}

/// One row of tick labels, hours from the epoch, for a plot that spans `t0` to `t1`.
fn time_axis(buf: &mut Buffer, area: Rect, t0: f64, t1: f64) {
    let want = (f64::from(area.width) / 10.0).max(1.0);
    let steps = [0.1, 0.2, 0.5, 1.0, 2.0, 6.0, 12.0, 24.0, 48.0, 120.0, 240.0];
    let step = steps.into_iter().find(|s| (t1 - t0) / s <= want).unwrap_or(480.0);
    let mut t = (t0 / step).ceil() * step;
    while t <= t1 {
        let text = if step < 1.0 { format!("{t:.1} h") } else { format!("{t:.0} h") };
        let x = ((t - t0) / (t1 - t0).max(1e-9) * f64::from(area.width.saturating_sub(1))).round() as i32;
        // centred on the tick, but kept inside the row
        let len = text.chars().count() as i32;
        put(buf, area, (x - len / 2).clamp(0, (i32::from(area.width) - len).max(0)), 0, &text, theme::muted());
        t += step;
    }
}

/// The semi-major axis of both ellipses against time, on a log axis, up to the playhead: the staircase of a
/// sequential filter, and the cliff where a VLBI point drops in.
fn history(buf: &mut Buffer, area: Rect, report: &Report, t: f64, now: [&Frame; 2]) {
    let two = report.solutions.len() > 1;
    let (first, last) = (&report.solutions[0], &report.solutions[report.solutions.len() - 1]);
    // the epochs at which VLBI came in; a fit may have more of them than there is room to mark
    let mut epochs: Vec<f64> = last.frames.iter().filter(|f| f.event == "vlbi").map(|f| f.t_hours).collect();
    if epochs.len() > 16 {
        epochs.clear();
    }
    let title = if epochs.is_empty() { "" } else { " · ▾ VLBI point" };
    let inner = panel(buf, area, format!(" semi-major axis of the 1σ ellipse · log scale{title} "));
    let Some((plot, axis, readings)) = strip(inner) else { return };
    let (t0, t1) = span(report);
    time_axis(buf, axis, t0, t1);
    let mut c = Braille::new(plot);
    let (w, h) = c.size();
    let x = |at: f64| ((at - t0) / (t1 - t0).max(1e-9) * (w - 1.0)).round();
    // the decades of every frame of both solutions, under a row kept for the marks of the VLBI epochs
    let log = |f: &Frame| f.ellipse.a_km.max(1e-9).log10();
    let all = || report.solutions.iter().flat_map(|s| &s.frames).map(log);
    let (lo, hi) = (all().fold(f64::INFINITY, f64::min), all().fold(f64::NEG_INFINITY, f64::max));
    let y = |log: f64| (4.0 + (hi - log) / (hi - lo).max(1e-9) * (h - 6.0).max(1.0)).round();
    // a labelled line every few decades: one for every two rows
    let step = ((hi - lo) / (f64::from(plot.height.saturating_sub(1)) / 2.0).max(0.5)).ceil().max(1.0);
    let mut decade = (hi / step).floor() * step;
    // (a short pass may not cross a power of ten: then the two ends of the axis are labelled)
    let marks = if decade >= lo { vec![] } else { vec![hi, lo] };
    while decade >= lo {
        c.line(0.0, y(decade), w, y(decade), theme::BORDER, 0, 4);
        let text = format!("{:>9}", dist(10f64.powf(decade), short));
        put(buf, inner, 0, (y(decade) / 4.0) as i32, &text, theme::muted());
        decade -= step;
    }
    for log in marks {
        put(buf, inner, 0, (y(log) / 4.0) as i32, &format!("{:>9}", dist(10f64.powf(log), sig3)), theme::muted());
    }
    for &epoch in &epochs {
        c.line(x(epoch), 0.0, x(epoch), h, if epoch <= t { theme::CARAMEL } else { theme::BORDER }, 1, 3);
    }
    c.line(x(t), 0.0, x(t), h, theme::MUTED, 2, 2);
    // where the two coincide the curve is Doppler's
    // (a fit is one curve, in the colour of Doppler until VLBI comes in)
    let bright = if now[1].n_vlbi > 0 { VLBI } else { DOPPLER };
    let curves = if two { vec![(last, VLBI, 3), (first, DOPPLER, 4)] } else { vec![(first, bright, 4)] };
    for (solution, color, prio) in curves {
        let seen = &solution.frames[..solution.frames.partition_point(|f| f.t_hours <= t)];
        for (i, f) in seen.iter().enumerate() {
            let next = seen.get(i + 1);
            let until = x(next.map_or(t, |n| n.t_hours));
            c.line(x(f.t_hours), y(log(f)), until, y(log(f)), color, prio, 1);
            if let Some(next) = next {
                c.line(until, y(log(f)), until, y(log(next)), color, prio, 1);
            }
        }
    }
    c.render(buf);
    for &epoch in &epochs {
        let color = if epoch <= t { VLBI } else { theme::MUTED };
        put(buf, plot, (x(epoch) / 2.0) as i32, 0, "▾", theme::fg(color));
    }
    // the readings at the playhead, each on the row of its curve
    let mut rows = now.map(|f| (y(log(f)) / 4.0) as i32);
    if rows[1] == rows[0] {
        rows[1] += if rows[0] + 1 < i32::from(plot.height) { 1 } else { -1 };
    }
    let marks = if two { vec![("○", DOPPLER), ("●", VLBI)] } else { vec![("●", bright)] };
    for (k, (glyph, color)) in marks.into_iter().enumerate() {
        let text = format!("{glyph} {}", dist(now[k].ellipse.a_km, sig3));
        put(buf, readings, 1, rows[k], &text, theme::fg(color));
    }
}

/// Post-fit residuals of the solution with VLBI (of a fit: its one solution) against time, up to the playhead:
/// Doppler as dots in mHz, VLBI delays as diamonds, with the sigma the fit weighted them with.
fn residuals(buf: &mut Buffer, area: Rect, report: &Report, t: f64) {
    let s = &report.solutions[report.solutions.len() - 1];
    let stat = |kind: &str| s.stats.iter().find(|x| x.kind == kind);
    let rms = |kind: &str, name: &str, unit: &str| {
        stat(kind).map(|x| format!("{name} rms {} {unit} = {} σ", sig3(x.post_rms), sig3(x.post_normalised)))
    };
    let before = |kind: &str, unit: &str| stat(kind).map(|x| format!("{} {unit}", sig3(x.pre_rms)));
    // Doppler in mHz; a VLBI delay or sky offset in units of its own sigma on the same axis, so that the ±1σ
    // lines hold for both. The Doppler inputs of a fit may have been weighted differently, or there may be
    // none: then every residual is in units of its own sigma.
    let doppler = s.residuals.iter().find(|r| r.kind == "doppler");
    let sigma = doppler.map_or(1.0, |r| r.sigma);
    let mixed = doppler.is_none() || s.residuals.iter().any(|r| r.kind == "doppler" && r.sigma != sigma);
    let vlbi = s.residuals.iter().any(|r| r.kind != "doppler");
    let what = match (mixed, vlbi) {
        (false, true) => "post-fit residuals · Doppler in mHz · ◆ VLBI in σ",
        (false, false) => "post-fit residuals · Doppler in mHz",
        (true, _) => "post-fit residuals · each in the σ of its input",
    };
    let mut parts = vec![what.to_string()];
    parts.extend(rms("doppler", "Doppler", "mHz"));
    parts.extend(rms("vlbi", "VLBI", "ps"));
    parts.extend(rms("sky", "sky", "mas"));
    let pre: Vec<String> =
        [before("doppler", "mHz"), before("vlbi", "ps"), before("sky", "mas")].into_iter().flatten().collect();
    if !pre.is_empty() {
        parts.push(format!("before the fit {}", pre.join(", ")));
    }
    let inner = panel(buf, area, format!(" {} ", join(&parts, usize::from(area.width).saturating_sub(6))));
    let Some((plot, axis, readings)) = strip(inner) else { return };
    let (t0, t1) = span(report);
    time_axis(buf, axis, t0, t1);
    let value = |r: &Residual| if r.kind != "doppler" || mixed { r.post / r.sigma * sigma } else { r.post };
    let top = 1.1 * s.residuals.iter().map(|r| value(r).abs()).fold(sigma, f64::max);
    let mut c = Braille::new(plot);
    let (w, h) = c.size();
    let x = |at: f64| ((at - t0) / (t1 - t0).max(1e-9) * (w - 1.0)).round();
    let y = |v: f64| ((top - v) / (2.0 * top) * (h - 1.0)).round();
    for (v, sign) in [(sigma, "+"), (-sigma, "−")] {
        c.line(0.0, y(v), w, y(v), theme::BORDER, 0, 4);
        let row = (y(v) / 4.0) as i32;
        let label = if mixed { format!("{sign}1σ") } else { format!("{sign}{} mHz", short(sigma)) };
        put(buf, inner, 0, row, &format!("{label:>9}"), theme::muted());
        put(buf, readings, 1, row, &format!("{sign}1σ"), theme::muted());
    }
    c.line(x(t), 0.0, x(t), h, theme::MUTED, 2, 2);
    let seen = || s.residuals.iter().filter(|r| r.t_hours <= t);
    seen().filter(|r| r.kind == "doppler").for_each(|r| c.dot(x(r.t_hours), y(value(r)), DOPPLER, 3));
    c.render(buf);
    for r in seen().filter(|r| r.kind != "doppler") {
        put(buf, plot, (x(r.t_hours) / 2.0) as i32, (y(value(r)) / 4.0) as i32, "◆", theme::fg(VLBI));
    }
}
