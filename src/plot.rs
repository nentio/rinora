//! Plain SVG line charts.

use leptos::prelude::*;

const WIDTH: f64 = 640.0;
const HEIGHT: f64 = 240.0;
const LEFT: f64 = 60.0;
const RIGHT: f64 = 12.0;
const TOP: f64 = 10.0;
const BOTTOM: f64 = 34.0;

/// One line of a chart. `class` selects its style in `styles.css`.
#[derive(Clone, Debug)]
pub struct Series {
    pub label: &'static str,
    pub class: &'static str,
    pub points: Vec<(f64, f64)>,
}

/// A line chart. With `log_y`, the y axis spans six decades below the maximum.
/// `y_range` fixes the y axis instead of fitting it to the data.
#[component]
pub fn LineChart(
    series: Vec<Series>,
    x_label: &'static str,
    y_label: &'static str,
    #[prop(optional)] log_y: bool,
    #[prop(optional)] y_range: Option<(f64, f64)>,
) -> impl IntoView {
    let all = || series.iter().flat_map(|s| s.points.iter().copied());
    let (x0, x1) = bounds(all().map(|p| p.0));
    let y_max = all().map(|p| p.1).fold(f64::MIN, f64::max);
    let (y0, y1) = match (y_range, log_y) {
        (Some(range), _) => range,
        (None, true) => {
            let top = y_max.max(f64::MIN_POSITIVE).log10().ceil();
            (top - 6.0, top)
        }
        (None, false) => (0.0, if y_max > 0.0 { y_max * 1.05 } else { 1.0 }),
    };
    let ty = move |y: f64| {
        let v = if log_y {
            y.max(1e-300).log10().max(y0)
        } else {
            y
        };
        TOP + (HEIGHT - TOP - BOTTOM) * (1.0 - (v - y0) / (y1 - y0))
    };
    let tx = move |x: f64| LEFT + (WIDTH - LEFT - RIGHT) * (x - x0) / (x1 - x0);

    let lines = series
        .iter()
        .map(|s| {
            let points = s
                .points
                .iter()
                .map(|&(x, y)| format!("{:.1},{:.1}", tx(x), ty(y)))
                .collect::<Vec<_>>()
                .join(" ");
            view! { <polyline class=format!("line {}", s.class) points=points/> }
        })
        .collect_view();

    let x_ticks = ticks(x0, x1)
        .into_iter()
        .map(|(x, text)| {
            let px = tx(x);
            view! {
                <line class="grid" x1=px x2=px y1=TOP y2=HEIGHT - BOTTOM/>
                <text class="tick" x=px y=HEIGHT - BOTTOM + 14.0 text-anchor="middle">{text}</text>
            }
        })
        .collect_view();
    let y_ticks = if log_y {
        (y0 as i32..=y1 as i32)
            .map(|e| (10f64.powi(e), format!("1e{e}")))
            .collect::<Vec<_>>()
    } else {
        ticks(y0, y1)
    }
    .into_iter()
    .map(|(y, text)| {
        let py = ty(y);
        view! {
            <line class="grid" x1=LEFT x2=WIDTH - RIGHT y1=py y2=py/>
            <text class="tick" x=LEFT - 6.0 y=py + 4.0 text-anchor="end">{text}</text>
        }
    })
    .collect_view();

    let legend = series
        .iter()
        .map(|s| {
            view! {
                <span class="legend-item">
                    <svg width="22" height="8"><line class=format!("line {}", s.class) x1="0" x2="22" y1="4" y2="4"/></svg>
                    {s.label}
                </span>
            }
        })
        .collect_view();

    view! {
        <svg class="chart" viewBox=format!("0 0 {WIDTH} {HEIGHT}")>
            {x_ticks}
            {y_ticks}
            <rect class="frame" x=LEFT y=TOP width=WIDTH - LEFT - RIGHT height=HEIGHT - TOP - BOTTOM/>
            {lines}
            <text class="axis-label" x=(LEFT + WIDTH - RIGHT) / 2.0 y=HEIGHT - 4.0 text-anchor="middle">{x_label}</text>
            <text class="axis-label" transform=format!("translate(14 {}) rotate(-90)", (TOP + HEIGHT - BOTTOM) / 2.0) text-anchor="middle">{y_label}</text>
        </svg>
        <div class="legend">{legend}</div>
    }
}

/// Smallest and largest value, or `(0, 1)` when empty or degenerate.
fn bounds(values: impl Iterator<Item = f64>) -> (f64, f64) {
    let (lo, hi) = values.fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(v), hi.max(v)));
    if lo < hi { (lo, hi) } else { (0.0, 1.0) }
}

/// About five round tick values (multiples of 1, 2 or 5 × 10ⁿ) within `[lo, hi]`.
fn ticks(lo: f64, hi: f64) -> Vec<(f64, String)> {
    let raw = (hi - lo) / 5.0;
    let magnitude = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * magnitude)
        .find(|&s| s >= raw)
        .unwrap_or(10.0 * magnitude);
    let first = (lo / step).ceil() as i64;
    let last = (hi / step).floor() as i64;
    (first..=last)
        .map(|i| {
            let v = i as f64 * step;
            (v, label(v, step))
        })
        .collect()
}

/// Compact label for a tick at a multiple of `step`, with just enough digits to
/// tell it from its neighbours.
fn label(v: f64, step: f64) -> String {
    // Decimal exponent, robust to log10 landing just below an integer.
    let exponent = |x: f64| (x.abs().log10() + 1e-9).floor();
    if v == 0.0 {
        "0".into()
    } else if v.abs() >= 1e4 || v.abs() < 1e-3 {
        let digits = (exponent(v) - exponent(step)).max(0.0) as usize;
        format!("{v:.digits$e}")
    } else {
        let decimals = (-exponent(step)).max(0.0) as usize;
        format!("{v:.decimals$}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn labels(lo: f64, hi: f64) -> Vec<String> {
        ticks(lo, hi).into_iter().map(|(_, text)| text).collect()
    }

    #[test]
    fn adjacent_tick_labels_differ() {
        assert_eq!(
            labels(0.0, 0.0025),
            ["0", "5e-4", "0.0010", "0.0015", "0.0020", "0.0025"]
        );
        assert_eq!(labels(-2.0, 2.0), ["-2", "-1", "0", "1", "2"]);
        assert_eq!(
            labels(1e-5, 6e-5),
            ["1e-5", "2e-5", "3e-5", "4e-5", "5e-5", "6e-5"]
        );
        // Steps of 5e-6 need three significant digits.
        assert_eq!(labels(0.99e-4, 1.1e-4), ["1.00e-4", "1.05e-4", "1.10e-4"]);
        for (lo, hi) in [
            (0.0, 0.0025),
            (0.001, 0.0013),
            (2e4, 2.6e4),
            (0.37, 0.41),
            (0.99e-4, 1.25e-4),
        ] {
            let l = labels(lo, hi);
            assert!(l.windows(2).all(|w| w[0] != w[1]), "{l:?}");
        }
    }
}
