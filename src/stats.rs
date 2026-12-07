//! Summary statistics of a cyclic null and the kernel density used for plots.

use std::f64::consts::PI;

/// Summary of one observed value against its null draws.
#[derive(Clone, Copy, Debug)]
pub struct Summary {
    /// Mean of the null draws.
    pub mean: f64,
    /// Sample standard deviation (n - 1) of the null draws.
    pub sd: f64,
    /// Observed / null mean; `NaN` when the null mean is zero.
    pub fold: f64,
    /// `(observed - mean) / sd`; `NaN` when the null has no spread.
    pub z: f64,
    /// One-sided empirical p for enrichment, `(#{null >= obs} + 1) / (N + 1)`.
    pub p_greater: f64,
    /// One-sided empirical p for depletion, `(#{null <= obs} + 1) / (N + 1)`.
    pub p_less: f64,
}

/// Compare `obs` with the null `draws` (needs at least two draws).
pub fn summarise(obs: f64, draws: &[f64]) -> Summary {
    let n = draws.len() as f64;
    let mean = draws.iter().sum::<f64>() / n;
    let var = draws.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    let sd = var.sqrt();
    let ge = draws.iter().filter(|&&v| v >= obs).count();
    let le = draws.iter().filter(|&&v| v <= obs).count();
    Summary {
        mean,
        sd,
        fold: if mean > 0.0 { obs / mean } else { f64::NAN },
        z: if sd > 0.0 {
            (obs - mean) / sd
        } else {
            f64::NAN
        },
        p_greater: (ge as f64 + 1.0) / (n + 1.0),
        p_less: (le as f64 + 1.0) / (n + 1.0),
    }
}

/// Significance stars for a p-value: `***`, `**`, `*` or `n.s.`.
pub fn stars(p: f64) -> &'static str {
    if p < 0.001 {
        "***"
    } else if p < 0.01 {
        "**"
    } else if p < 0.05 {
        "*"
    } else {
        "n.s."
    }
}

/// Gaussian kernel density of `values` on `grid`.
///
/// The bandwidth is Scott's rule, `sd * n^(-1/5)` with the sample sd, which is
/// the `scipy.stats.gaussian_kde` default. With fewer than five finite values,
/// or (numerically) no spread, the result is a unit spike at the grid point nearest the mean.
pub fn kde(values: &[f64], grid: &[f64]) -> Vec<f64> {
    let v: Vec<f64> = values.iter().copied().filter(|x| x.is_finite()).collect();
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let sd = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let constant = v
        .first()
        .is_none_or(|&v0| v.iter().all(|x| (x - v0).abs() <= 1e-8 + 1e-5 * v0.abs()));
    if v.len() < 5 || constant {
        let mut spike = vec![0.0; grid.len()];
        if let Some(i) = nearest(grid, if mean.is_finite() { mean } else { 0.0 }) {
            spike[i] = 1.0;
        }
        return spike;
    }
    let h = sd * n.powf(-0.2);
    let norm = 1.0 / (n * h * (2.0 * PI).sqrt());
    grid.iter()
        .map(|&x| {
            let s: f64 = v
                .iter()
                .map(|&xi| {
                    let u = (x - xi) / h;
                    (-0.5 * u * u).exp()
                })
                .sum();
            s * norm
        })
        .collect()
}

/// Index of the grid point closest to `x`.
fn nearest(grid: &[f64], x: f64) -> Option<usize> {
    grid.iter()
        .enumerate()
        .min_by(|a, b| (a.1 - x).abs().total_cmp(&(b.1 - x).abs()))
        .map(|(i, _)| i)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summarise_hand_checked() {
        let s = summarise(0.5, &[0.1, 0.2, 0.3, 0.4]);
        assert!((s.mean - 0.25).abs() < 1e-12);
        assert!((s.sd - (0.05f64 / 3.0).sqrt()).abs() < 1e-12);
        assert!((s.fold - 2.0).abs() < 1e-12);
        assert_eq!(s.p_greater, 1.0 / 5.0);
        assert_eq!(s.p_less, 1.0);
    }

    #[test]
    fn zero_null_gives_nan_fold_and_z() {
        let s = summarise(0.0, &[0.0; 10]);
        assert!(s.fold.is_nan() && s.z.is_nan());
        assert_eq!(s.p_greater, 1.0);
    }

    #[test]
    fn stars_thresholds() {
        assert_eq!(stars(0.0009), "***");
        assert_eq!(stars(0.005), "**");
        assert_eq!(stars(0.02), "*");
        assert_eq!(stars(0.05), "n.s.");
    }

    #[test]
    fn kde_integrates_to_one() {
        let vals: Vec<f64> = (0..200).map(|i| (i as f64 * 0.37).sin()).collect();
        let grid: Vec<f64> = (0..2000).map(|i| -4.0 + 8.0 * i as f64 / 1999.0).collect();
        let d = kde(&vals, &grid);
        let dx = 8.0 / 1999.0;
        let area: f64 = d.iter().sum::<f64>() * dx;
        assert!((area - 1.0).abs() < 1e-3, "area {area}");
    }

    #[test]
    fn kde_degenerate_is_a_spike() {
        let grid: Vec<f64> = (0..11).map(|i| i as f64 / 10.0).collect();
        let d = kde(&[0.3; 20], &grid);
        assert_eq!(d.iter().sum::<f64>(), 1.0);
        assert_eq!(d[3], 1.0);
        let d = kde(&[0.0, 0.1], &grid);
        assert_eq!(d.iter().sum::<f64>(), 1.0);
    }
}
