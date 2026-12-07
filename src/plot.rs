//! Hand-written SVG ridgeline plots in the style of matplotlib + SciencePlots.
//!
//! All coordinates are in points. Each row shows the cyclic-null density as a
//! filled ridge, and the observed value as a diamond on a dashed stem with a
//! fold-change / significance label.

use crate::stats::{kde, stars};

/// Row colours; row `i` uses `PALETTE[i % 7]`.
pub const PALETTE: [&str; 7] = [
    "#1f4e8c", "#2a9d8f", "#e9c46a", "#e76f51", "#9b2226", "#6a4c93", "#2a7f4f",
];

const FONT: &str = "Times New Roman, Times, Nimbus Roman, Liberation Serif, DejaVu Serif, serif";
const GRID_POINTS: usize = 512;
const OVERLAP: f64 = 0.72;
const X_PAD: f64 = 0.02;

/// One ridge: a null distribution, the observed value and its annotation.
#[derive(Clone, Debug)]
pub struct PlotRow {
    /// Row label (chromosome name).
    pub label: String,
    /// Null coverage fractions.
    pub draws: Vec<f64>,
    /// Observed coverage fraction.
    pub observed: f64,
    /// Observed / null mean (`NaN` prints as `NA`).
    pub fold: f64,
    /// One-sided empirical p for enrichment.
    pub p_greater: f64,
    /// CSS colour of the ridge.
    pub colour: String,
}

/// Ridgeline of all rows on shared axes (5.4 in wide, 0.42 in per row plus 1.2 in).
pub fn ridgeline_svg(rows: &[PlotRow], title: &str, subtitle: &str, xlabel: &str) -> String {
    let height = 0.42 * 72.0 * rows.len() as f64 + 1.2 * 72.0;
    render(rows, (5.4 * 72.0, height), title, subtitle, xlabel)
}

/// A single-row plot (4.6 x 2.0 in) with its own x-range.
pub fn single_svg(row: &PlotRow, title: &str, subtitle: &str, xlabel: &str) -> String {
    render(
        std::slice::from_ref(row),
        (4.6 * 72.0, 2.0 * 72.0),
        title,
        subtitle,
        xlabel,
    )
}

/// Axes rectangle in figure coordinates.
struct Axes {
    left: f64,
    right: f64,
    top: f64,
    bottom: f64,
}

impl Axes {
    fn width(&self) -> f64 {
        self.right - self.left
    }
    fn height(&self) -> f64 {
        self.bottom - self.top
    }
}

fn render(rows: &[PlotRow], size: (f64, f64), title: &str, subtitle: &str, xlabel: &str) -> String {
    let (w, h) = size;
    let n = rows.len();

    // x-range and density grid shared by all rows
    let (lo, hi) = x_range(rows);
    let grid: Vec<f64> = (0..GRID_POINTS)
        .map(|i| lo + (hi - lo) * i as f64 / (GRID_POINTS - 1) as f64)
        .collect();
    let dens: Vec<Vec<f64>> = rows.iter().map(|r| kde(&r.draws, &grid)).collect();
    let dmax = dens
        .iter()
        .flatten()
        .copied()
        .fold(0.0_f64, f64::max)
        .max(f64::MIN_POSITIVE);
    let scale = (1.0 + OVERLAP) / dmax;

    // layout
    let label_w = rows
        .iter()
        .map(|r| text_width(&r.label, 8.0))
        .fold(0.0, f64::max);
    let ax = Axes {
        left: (label_w + 14.0).max(30.0),
        right: w - 14.0,
        top: 46.0,
        bottom: h - 36.0,
    };
    let y_min = -0.25;
    let y_max = (n.saturating_sub(1)) as f64 + 1.0 + OVERLAP + 0.15;
    let px = |x: f64| ax.left + (x - lo) / (hi - lo) * ax.width();
    let py = |y: f64| ax.top + (y_max - y) / (y_max - y_min) * ax.height();

    let mut s = String::new();
    s.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.2}pt\" height=\"{h:.2}pt\" viewBox=\"0 0 {w:.2} {h:.2}\" font-family=\"{FONT}\">\n"
    ));
    s.push_str("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");

    // title block
    let title_size = 11.5_f64.min((w - 12.0) / (title.chars().count() as f64 * 0.47));
    s.push_str(&text(
        w / 2.0,
        17.0,
        title_size,
        "middle",
        "#000000",
        false,
        title,
    ));
    s.push_str(&text(
        w / 2.0,
        30.0,
        8.5,
        "middle",
        "#4d4d4d",
        false,
        subtitle,
    ));

    // grey baselines
    for i in 0..n {
        let y = py((n - 1 - i) as f64);
        s.push_str(&format!(
            "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"#bfbfbf\" stroke-width=\"0.5\"/>\n",
            ax.left, ax.right
        ));
    }

    // ridges, top row first so lower rows overlap it
    let mut annotations = String::new();
    for (i, row) in rows.iter().enumerate() {
        let base = (n - 1 - i) as f64;
        let d: Vec<f64> = dens[i].iter().map(|v| v * scale).collect();
        let curve: Vec<(f64, f64)> = grid
            .iter()
            .zip(&d)
            .map(|(&x, &v)| (px(x), py(base + v)))
            .collect();
        let y0 = py(base);
        let col = &row.colour;

        let mut fill = format!("M{:.2},{y0:.2}", curve[0].0);
        for (x, y) in &curve {
            fill.push_str(&format!(" L{x:.2},{y:.2}"));
        }
        fill.push_str(&format!(" L{:.2},{y0:.2} Z", curve[curve.len() - 1].0));
        s.push_str(&format!(
            "<path d=\"{fill}\" fill=\"{col}\" fill-opacity=\"0.45\" stroke=\"none\"/>\n"
        ));
        let line: Vec<String> = curve
            .iter()
            .map(|(x, y)| format!("{x:.2},{y:.2}"))
            .collect();
        s.push_str(&format!(
            "<path d=\"M{}\" fill=\"none\" stroke=\"{col}\" stroke-width=\"1\" stroke-linejoin=\"round\"/>\n",
            line.join(" L")
        ));

        if row.observed.is_finite() {
            let ox = px(row.observed);
            let curve_at_obs = interp(&grid, &d, row.observed);
            let stem_top = py(base + curve_at_obs.max(0.12 * (1.0 + OVERLAP)));
            // matplotlib dash (2, 1.5) scaled by the 1.2 pt line width
            s.push_str(&format!(
                "<line x1=\"{ox:.2}\" y1=\"{y0:.2}\" x2=\"{ox:.2}\" y2=\"{stem_top:.2}\" stroke=\"{col}\" stroke-width=\"1.2\" stroke-dasharray=\"2.4 1.8\"/>\n"
            ));
            // 'D' marker, ms=7: a 7 pt square rotated by 45 degrees
            s.push_str(&format!(
                "<rect x=\"-3.5\" y=\"-3.5\" width=\"7\" height=\"7\" transform=\"translate({ox:.2},{y0:.2}) rotate(45)\" fill=\"{col}\" stroke=\"white\" stroke-width=\"0.9\"/>\n"
            ));
            annotations.push_str(&annotation(row, ox, y0, &ax, w));
        }

        // row label
        s.push_str(&text(
            ax.left - 4.0,
            y0 + 2.8,
            8.0,
            "end",
            "#000000",
            false,
            &row.label,
        ));
    }
    s.push_str(&annotations);

    s.push_str(&axis(&ax, lo, hi));
    s.push_str(&text(
        (ax.left + ax.right) / 2.0,
        ax.bottom + 29.0,
        9.0,
        "middle",
        "#000000",
        false,
        xlabel,
    ));
    s.push_str("</svg>\n");
    s
}

/// Fold / stars label next to the diamond, flipped to the left near the right edge.
fn annotation(row: &PlotRow, ox: f64, y0: f64, ax: &Axes, fig_w: f64) -> String {
    let star = stars(row.p_greater);
    let (label, bold) = if row.fold.is_finite() {
        (format!("{:.2}× {star}", row.fold), star != "n.s.")
    } else {
        ("NA".to_string(), false)
    };
    let tw = text_width(&label, 8.0) + if bold { 4.0 } else { 0.0 };
    let y = y0 - 9.0;
    if ox + 4.0 + tw > fig_w - 4.0 && ox - 4.0 - tw > ax.left {
        text(ox - 4.0, y, 8.0, "end", &row.colour, bold, &label)
    } else {
        text(ox + 4.0, y, 8.0, "start", &row.colour, bold, &label)
    }
}

/// Bottom spine, inward major and minor ticks on the bottom and top edges, tick labels.
fn axis(ax: &Axes, lo: f64, hi: f64) -> String {
    let px = |x: f64| ax.left + (x - lo) / (hi - lo) * ax.width();
    let (major, minor, decimals) = ticks(lo, hi);
    let mut s = format!(
        "<line x1=\"{:.2}\" y1=\"{b:.2}\" x2=\"{:.2}\" y2=\"{b:.2}\" stroke=\"black\" stroke-width=\"0.5\"/>\n",
        ax.left,
        ax.right,
        b = ax.bottom
    );
    let mut tick = |x: f64, len: f64| {
        let x = px(x);
        s.push_str(&format!(
            "<path d=\"M{x:.2},{:.2} v-{len} M{x:.2},{:.2} v{len}\" stroke=\"black\" stroke-width=\"0.5\"/>\n",
            ax.bottom, ax.top
        ));
    };
    major.iter().for_each(|&x| tick(x, 3.0));
    minor.iter().for_each(|&x| tick(x, 1.5));
    for x in major {
        s.push_str(&text(
            px(x),
            ax.bottom + 12.0,
            8.0,
            "middle",
            "#000000",
            false,
            &format!("{x:.decimals$}"),
        ));
    }
    s
}

/// One `<text>` element.
fn text(x: f64, y: f64, size: f64, anchor: &str, fill: &str, bold: bool, content: &str) -> String {
    let weight = if bold { " font-weight=\"bold\"" } else { "" };
    format!(
        "<text x=\"{x:.2}\" y=\"{y:.2}\" font-size=\"{size:.2}\" text-anchor=\"{anchor}\" fill=\"{fill}\"{weight}>{}</text>\n",
        escape(content)
    )
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Rough width of `s` in Times at `size` points.
fn text_width(s: &str, size: f64) -> f64 {
    s.chars().count() as f64 * size * 0.5
}

/// X range: all draws and observed values, padded by 0.02 and clipped to [0, 1].
fn x_range(rows: &[PlotRow]) -> (f64, f64) {
    let values = rows
        .iter()
        .flat_map(|r| r.draws.iter().copied().chain([r.observed]))
        .filter(|v| v.is_finite());
    let (min, max) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
        (lo.min(v), hi.max(v))
    });
    if min > max {
        return (0.0, 1.0);
    }
    let lo = (min - X_PAD).max(0.0);
    let hi = (max + X_PAD).min(1.0);
    if hi > lo {
        (lo, hi)
    } else {
        (lo, lo + X_PAD)
    }
}

/// Linear interpolation of `ys` at `x` on the increasing grid `xs`.
fn interp(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let i = xs.partition_point(|&g| g <= x);
    if i == 0 {
        ys[0]
    } else if i >= xs.len() {
        ys[ys.len() - 1]
    } else {
        let t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
        ys[i - 1] + t * (ys[i] - ys[i - 1])
    }
}

/// "Nice" major ticks (steps 1, 2, 2.5, 5 x 10^k, about six of them), matplotlib-style
/// minor ticks, and the number of decimals needed to label the majors.
fn ticks(lo: f64, hi: f64) -> (Vec<f64>, Vec<f64>, usize) {
    let target = 6.0;
    let exp = ((hi - lo) / target).log10().floor() as i32;
    let step = (exp - 1..=exp + 1)
        .flat_map(|e| [1.0, 2.0, 2.5, 5.0].map(|m| m * 10f64.powi(e)))
        .min_by(|a, b| {
            let da = ((hi - lo) / a - target).abs();
            let db = ((hi - lo) / b - target).abs();
            da.total_cmp(&db)
        })
        .unwrap_or(1.0);

    let eps = 1e-9;
    let multiples = |s: f64| {
        let first = (lo / s - eps).ceil() as i64;
        let last = (hi / s + eps).floor() as i64;
        (first, last)
    };
    let (first, last) = multiples(step);
    let major: Vec<f64> = (first..=last).map(|k| k as f64 * step).collect();

    let mantissa = step / 10f64.powf(step.log10().floor());
    let divs: i64 = if (mantissa - 1.0).abs() < 1e-6 || (mantissa - 5.0).abs() < 1e-6 {
        5
    } else {
        4
    };
    let minor_step = step / divs as f64;
    let (first, last) = multiples(minor_step);
    let minor: Vec<f64> = (first..=last)
        .filter(|k| k % divs != 0)
        .map(|k| k as f64 * minor_step)
        .collect();

    let decimals = (0..=8)
        .find(|&d| {
            let v = step * 10f64.powi(d);
            (v - v.round()).abs() < 1e-6
        })
        .unwrap_or(3) as usize;
    (major, minor, decimals)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(label: &str, colour: &str, centre: f64) -> PlotRow {
        PlotRow {
            label: label.to_string(),
            draws: (0..200)
                .map(|i| centre + ((i % 20) as f64 - 10.0) * 0.002)
                .collect(),
            observed: centre + 0.05,
            fold: 1.4,
            p_greater: 0.005,
            colour: colour.to_string(),
        }
    }

    #[test]
    fn ridgeline_has_one_fill_per_row_in_palette_order() {
        let rows: Vec<PlotRow> = (0..3)
            .map(|i| row(&format!("chr{i}"), PALETTE[i], 0.2 + 0.1 * i as f64))
            .collect();
        let svg = ridgeline_svg(&rows, "Title", "subtitle", "x label");
        let fills: Vec<&str> = svg
            .lines()
            .filter(|l| l.starts_with("<path") && l.contains("fill-opacity=\"0.45\""))
            .collect();
        assert_eq!(fills.len(), 3);
        for (line, colour) in fills.iter().zip(PALETTE) {
            assert!(line.contains(&format!("fill=\"{colour}\"")), "{line}");
        }
        assert!(svg.contains("1.40× **"));
        assert!(svg.contains(">chr2</text>"));
        assert!(svg.contains("stroke-dasharray"));
    }

    #[test]
    fn degenerate_rows_do_not_produce_nan() {
        let r = PlotRow {
            label: "chrZ".into(),
            draws: vec![0.0; 100],
            observed: 0.0,
            fold: f64::NAN,
            p_greater: 1.0,
            colour: PALETTE[0].into(),
        };
        for svg in [
            single_svg(&r, "t", "s", "x"),
            ridgeline_svg(&[r.clone(), r], "t", "s", "x"),
        ] {
            assert!(!svg.contains("NaN") && !svg.contains("inf"));
            assert!(svg.contains(">NA</text>"));
        }
    }

    #[test]
    fn ticks_are_nice_and_inside_the_range() {
        let (major, minor, decimals) = ticks(0.0, 0.73);
        assert_eq!(major.len(), 8);
        assert_eq!(decimals, 1);
        assert!(minor.iter().all(|&m| (0.0..=0.73).contains(&m)));
        let (major, _, decimals) = ticks(0.06, 0.63);
        assert_eq!(major.first().map(|x| (x * 10.0).round()), Some(1.0));
        assert_eq!(decimals, 1);
    }

    #[test]
    fn xml_special_characters_are_escaped() {
        assert_eq!(escape("a<b&c>"), "a&lt;b&amp;c&gt;");
    }
}
