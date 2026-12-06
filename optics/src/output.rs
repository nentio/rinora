//! Visualisation: 8-bit PGM images and an SVG line plot, written by hand.

use std::fmt::Write;

/// Binary (P5) 8-bit PGM of a row-major `nx × ny` array, mapping `[lo, hi]`
/// linearly onto `0..=255` (values outside are clamped). Rows are written
/// from the largest `y` down so that `+y` points up in the image.
pub fn pgm(nx: usize, ny: usize, values: &[f64], lo: f64, hi: f64) -> Vec<u8> {
    assert_eq!(values.len(), nx * ny);
    assert!(hi > lo, "empty grey-level range");
    let mut bytes = format!("P5\n{nx} {ny}\n255\n").into_bytes();
    for row in values.chunks_exact(nx).rev() {
        for &v in row {
            let t = ((v - lo) / (hi - lo)).clamp(0.0, 1.0);
            bytes.push((t * 255.0).round() as u8);
        }
    }
    bytes
}

/// One curve of a line plot.
pub struct Series<'a> {
    pub label: &'a str,
    pub color: &'a str,
    pub dashed: bool,
    pub y: &'a [f64],
}

const WIDTH: f64 = 900.0;
const HEIGHT: f64 = 500.0;
const LEFT: f64 = 80.0;
const RIGHT: f64 = 20.0;
const TOP: f64 = 50.0;
const BOTTOM: f64 = 60.0;

/// SVG line plot of several series sharing the abscissa `x`.
/// The y axis starts at zero (intensities are non-negative).
pub fn line_plot(
    title: &str,
    x_label: &str,
    y_label: &str,
    x: &[f64],
    series: &[Series],
) -> String {
    let (x0, x1) = (x[0], x[x.len() - 1]);
    let y1 = series
        .iter()
        .flat_map(|s| s.y.iter().copied())
        .fold(0.0, f64::max)
        * 1.05;
    let y1 = if y1 > 0.0 { y1 } else { 1.0 };
    let (pw, ph) = (WIDTH - LEFT - RIGHT, HEIGHT - TOP - BOTTOM);
    let px = |v: f64| LEFT + (v - x0) / (x1 - x0) * pw;
    let py = |v: f64| TOP + ph - v / y1 * ph;

    let mut svg = String::new();
    let _ = writeln!(
        svg,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" font-family="sans-serif" font-size="13">"#
    );
    let _ = writeln!(svg, r#"<rect width="100%" height="100%" fill="white"/>"#);
    let _ = writeln!(
        svg,
        r#"<text x="{}" y="28" text-anchor="middle" font-size="16">{}</text>"#,
        WIDTH / 2.0,
        escape(title)
    );

    let (x_step, x_ticks) = ticks(x0, x1);
    for t in x_ticks {
        let p = px(t);
        let _ = writeln!(
            svg,
            r##"<line x1="{p:.1}" y1="{TOP}" x2="{p:.1}" y2="{:.1}" stroke="#e5e5e5"/><text x="{p:.1}" y="{:.1}" text-anchor="middle">{}</text>"##,
            TOP + ph,
            TOP + ph + 18.0,
            fmt_tick(t, x_step)
        );
    }
    let (y_step, y_ticks) = ticks(0.0, y1);
    for t in y_ticks {
        let p = py(t);
        let _ = writeln!(
            svg,
            r##"<line x1="{LEFT}" y1="{p:.1}" x2="{:.1}" y2="{p:.1}" stroke="#e5e5e5"/><text x="{:.1}" y="{:.1}" text-anchor="end">{}</text>"##,
            LEFT + pw,
            LEFT - 6.0,
            p + 4.0,
            fmt_tick(t, y_step)
        );
    }
    let _ = writeln!(
        svg,
        r#"<rect x="{LEFT}" y="{TOP}" width="{pw}" height="{ph}" fill="none" stroke="black"/>"#
    );
    let _ = writeln!(
        svg,
        r#"<text x="{:.1}" y="{:.1}" text-anchor="middle">{}</text>"#,
        LEFT + pw / 2.0,
        HEIGHT - 15.0,
        escape(x_label)
    );
    let _ = writeln!(
        svg,
        r#"<text transform="translate(20 {:.1}) rotate(-90)" text-anchor="middle">{}</text>"#,
        TOP + ph / 2.0,
        escape(y_label)
    );

    for (k, s) in series.iter().enumerate() {
        assert_eq!(s.y.len(), x.len(), "series `{}` length", s.label);
        let points: Vec<String> = x
            .iter()
            .zip(s.y)
            .map(|(&a, &b)| format!("{:.2},{:.2}", px(a), py(b)))
            .collect();
        let dash = if s.dashed {
            r#" stroke-dasharray="6 4""#
        } else {
            ""
        };
        let _ = writeln!(
            svg,
            r#"<polyline fill="none" stroke="{}" stroke-width="1.5"{dash} points="{}"/>"#,
            s.color,
            points.join(" ")
        );
        let ly = TOP + 20.0 + 20.0 * k as f64;
        let lx = LEFT + pw - 220.0;
        let _ = writeln!(
            svg,
            r#"<line x1="{lx}" y1="{ly}" x2="{}" y2="{ly}" stroke="{}" stroke-width="2"{dash}/><text x="{}" y="{}">{}</text>"#,
            lx + 30.0,
            s.color,
            lx + 38.0,
            ly + 4.0,
            escape(s.label)
        );
    }
    svg.push_str("</svg>\n");
    svg
}

/// "Nice" tick step (1, 2 or 5 × 10ⁿ) and tick positions covering `[lo, hi]`.
fn ticks(lo: f64, hi: f64) -> (f64, Vec<f64>) {
    let raw = (hi - lo) / 6.0;
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * mag)
        .find(|s| *s >= raw)
        .unwrap_or(10.0 * mag);
    let first = (lo / step).ceil() as i64;
    let last = (hi / step).floor() as i64;
    (step, (first..=last).map(|k| k as f64 * step).collect())
}

/// Label for tick `v` on an axis with spacing `step`: as many decimals as
/// `step` needs, or scientific notation for very small or large steps (tiny
/// intensities far from the slits would otherwise all print as `0`).
fn fmt_tick(v: f64, step: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    if !(1e-3..1e6).contains(&step) {
        return format!("{v:.1e}").replace(".0e", "e");
    }
    let decimals = (-step.log10().floor()).max(0.0) as usize;
    format!("{v:.decimals$}")
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pgm_header_scaling_and_orientation() {
        // Two rows: j = 0 (y < 0) and j = 1 (y ≥ 0); j = 1 must come first.
        let bytes = pgm(3, 2, &[0.0, 0.5, 1.0, 2.0, -1.0, 1.0], 0.0, 1.0);
        let header = b"P5\n3 2\n255\n";
        assert_eq!(&bytes[..header.len()], header);
        assert_eq!(&bytes[header.len()..], &[255, 0, 255, 0, 128, 255]);
    }

    #[test]
    fn ticks_are_round_numbers_inside_the_range() {
        let (step, t) = ticks(0.0, 1.0);
        assert!((step - 0.2).abs() < 1e-15);
        assert_eq!(t.len(), 6);
        for (k, v) in t.iter().enumerate() {
            assert!((v - 0.2 * k as f64).abs() < 1e-12);
        }
        let (_, t) = ticks(-4.1, 4.1);
        assert_eq!(t.first(), Some(&-4.0));
        assert_eq!(t.last(), Some(&4.0));
        assert_eq!(fmt_tick(0.6000000000000001, 0.2), "0.6");
        assert_eq!(fmt_tick(-0.0, 0.2), "0");
        assert_eq!(fmt_tick(4.0, 2.0), "4");
        assert_eq!(fmt_tick(0.05, 0.05), "0.05");
        // Tiny intensities keep distinct labels.
        let (step, t) = ticks(0.0, 7e-9);
        let labels: Vec<String> = t.iter().map(|&v| fmt_tick(v, step)).collect();
        assert_eq!(labels, ["0", "2e-9", "4e-9", "6e-9"]);
    }

    #[test]
    fn line_plot_is_well_formed_svg() {
        let x = [-1.0, 0.0, 1.0];
        let svg = line_plot(
            "I & <profile>",
            "x (mm)",
            "I/I0",
            &x,
            &[
                Series {
                    label: "ASM",
                    color: "black",
                    dashed: false,
                    y: &[0.0, 1.0, 0.0],
                },
                Series {
                    label: "Fresnel",
                    color: "red",
                    dashed: true,
                    y: &[0.1, 0.9, 0.1],
                },
            ],
        );
        assert!(svg.starts_with("<svg") && svg.ends_with("</svg>\n"));
        assert_eq!(svg.matches("<polyline").count(), 2);
        assert!(svg.contains("I &amp; &lt;profile&gt;"));
        assert!(svg.contains("stroke-dasharray"));
    }
}
