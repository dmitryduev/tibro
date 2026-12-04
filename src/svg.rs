//! A terminal frame as a standalone SVG, for pictures in the documentation.
//!
//! Adapted from crema, the terminal UI of doppio (`doppio-tui/src/export.rs`; MIT, same author).
//! Braille dots, block elements and box-drawing lines are drawn as geometry, so the picture does
//! not depend on the viewer's fonts; everything else is monospace text placed cell by cell.

use std::fmt::Write;

use ratatui::buffer::{Buffer, Cell};
use ratatui::style::{Color, Modifier};

type Rgb = (u8, u8, u8);

fn rgb(c: Color, default: Rgb) -> Rgb {
    match c {
        Color::Rgb(r, g, b) => (r, g, b),
        _ => default,
    }
}

/// The frame `buf` as SVG; cells that set no colour get `bg` and `fg`.
pub fn svg(buf: &Buffer, bg: Rgb, fg: Rgb) -> String {
    const CW: f64 = 8.0;
    const CH: f64 = 16.0;
    let (w, h) = (f64::from(buf.area.width) * CW, f64::from(buf.area.height) * CH);
    let hex = |c: Rgb| format!("#{:02x}{:02x}{:02x}", c.0, c.1, c.2);
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" \
         font-family=\"'JetBrains Mono','SF Mono',Menlo,Consolas,'DejaVu Sans Mono',monospace\" font-size=\"13\">\n\
         <rect width=\"{w}\" height=\"{h}\" fill=\"{}\"/>\n",
        hex(bg)
    );
    for (y, row) in buf.content.chunks(usize::from(buf.area.width).max(1)).enumerate() {
        let top = y as f64 * CH;
        // backgrounds, run-length merged
        let mut x = 0;
        while x < row.len() {
            let cell_bg = rgb(row[x].bg, bg);
            let start = x;
            while x < row.len() && rgb(row[x].bg, bg) == cell_bg {
                x += 1;
            }
            if cell_bg != bg {
                let (rx, rw) = (start as f64 * CW, (x - start) as f64 * CW);
                let _ = writeln!(
                    out,
                    "<rect x=\"{rx}\" y=\"{top}\" width=\"{rw}\" height=\"{CH}\" fill=\"{}\"/>",
                    hex(cell_bg)
                );
            }
        }
        // foregrounds: geometry per colour run, text for the rest
        let style = |c: &Cell| (rgb(c.fg, fg), c.modifier.contains(Modifier::BOLD));
        let mut x = 0;
        while x < row.len() {
            let (colour, bold) = style(&row[x]);
            let (mut path, mut chars, mut xs) = (String::new(), String::new(), String::new());
            while x < row.len() && style(&row[x]) == (colour, bold) {
                let ch = row[x].symbol().chars().next().unwrap_or(' ');
                let left = x as f64 * CW;
                if !glyph(&mut path, ch, left, top, CW, CH) && ch != ' ' {
                    match ch {
                        '<' => chars.push_str("&lt;"),
                        '>' => chars.push_str("&gt;"),
                        '&' => chars.push_str("&amp;"),
                        c => chars.push(c),
                    }
                    let _ = write!(xs, "{left} ");
                }
                x += 1;
            }
            if !path.is_empty() {
                let _ = writeln!(out, "<path fill=\"{}\" d=\"{path}\"/>", hex(colour));
            }
            if !chars.is_empty() {
                let weight = if bold { " font-weight=\"bold\"" } else { "" };
                let (xs, base) = (xs.trim_end(), top + CH * 0.76);
                let _ = writeln!(out, "<text x=\"{xs}\" y=\"{base}\" fill=\"{}\"{weight}>{chars}</text>", hex(colour));
            }
        }
    }
    out.push_str("</svg>\n");
    out
}

/// Appends filled rectangles for characters that are pure geometry. Returns false for ordinary text.
fn glyph(path: &mut String, ch: char, x: f64, y: f64, cw: f64, ch_: f64) -> bool {
    let mut rect = |rx: f64, ry: f64, rw: f64, rh: f64| {
        let _ = write!(path, "M{:.2} {:.2}h{:.2}v{:.2}h{:.2}z", x + rx, y + ry, rw, rh, -rw);
    };
    let (mx, my, t) = (cw / 2.0, ch_ / 2.0, 1.0);
    match ch {
        '\u{2801}'..='\u{28ff}' => {
            let bits = ch as u32 - 0x2800;
            for (bit, (dx, dy)) in
                [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (0, 3), (1, 3)].into_iter().enumerate()
            {
                if bits >> bit & 1 == 1 {
                    let (s, px, py) =
                        (cw * 0.26, cw / 4.0 + f64::from(dx) * cw / 2.0, ch_ / 8.0 + f64::from(dy) * ch_ / 4.0);
                    rect(px - s / 2.0, py - s / 2.0, s, s);
                }
            }
        }
        '█' => rect(0.0, 0.0, cw, ch_),
        '▀' => rect(0.0, 0.0, cw, my),
        '▄' => rect(0.0, my, cw, my),
        '▌' => rect(0.0, 0.0, mx, ch_),
        '▐' => rect(mx, 0.0, mx, ch_),
        '▁'..='▇' => {
            let f = f64::from(ch as u32 - 0x2580) / 8.0;
            rect(0.0, ch_ * (1.0 - f), cw, ch_ * f);
        }
        '─' | '━' | '│' | '┃' | '╭' | '╮' | '╰' | '╯' | '├' | '┤' | '┬' | '┴' | '┼' => {
            let t = if matches!(ch, '━' | '┃') { 2.2 } else { t };
            let (left, right, up, down) = match ch {
                '─' | '━' => (true, true, false, false),
                '│' | '┃' => (false, false, true, true),
                '╭' => (false, true, false, true),
                '╮' => (true, false, false, true),
                '╰' => (false, true, true, false),
                '╯' => (true, false, true, false),
                '├' => (false, true, true, true),
                '┤' => (true, false, true, true),
                '┬' => (true, true, false, true),
                '┴' => (true, true, true, false),
                _ => (true, true, true, true),
            };
            let (hx0, hx1) = (if left { 0.0 } else { mx - t / 2.0 }, if right { cw } else { mx + t / 2.0 });
            if left || right {
                rect(hx0, my - t / 2.0, hx1 - hx0, t);
            }
            let (vy0, vy1) = (if up { 0.0 } else { my - t / 2.0 }, if down { ch_ } else { my + t / 2.0 });
            if up || down {
                rect(mx - t / 2.0, vy0, t, vy1 - vy0);
            }
        }
        _ => return false,
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use ratatui::layout::Rect;
    use ratatui::style::Style;

    #[test]
    fn svg_is_well_formed() {
        let mut buf = Buffer::empty(Rect::new(0, 0, 6, 2));
        buf.set_string(0, 0, "a<b ⣿█", Style::new().fg(Color::Rgb(1, 2, 3)));
        let s = svg(&buf, (0, 0, 0), (255, 255, 255));
        assert!(s.starts_with("<svg") && s.trim_end().ends_with("</svg>"));
        assert!(s.contains("a&lt;b") && !s.contains('⣿') && !s.contains('█'));
        assert_eq!(s.matches("<path").count(), 1);
    }
}
