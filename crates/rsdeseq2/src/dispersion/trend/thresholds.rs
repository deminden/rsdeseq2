use super::DispersionTrendFit;

/// A selection rule in dispersion trend or prior fitting.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DispersionScreen {
    /// Base mean must be positive.
    PositiveMean,
    /// Minimum dispersion for the outer trend screen.
    TrendMinimum,
    /// Minimum dispersion for the local regression.
    LocalMinimum,
    /// Minimum dispersion for the trimmed mean trend.
    MeanMinimum,
    /// Lower bound on parametric residual ratios.
    ResidualLower,
    /// Upper bound on parametric residual ratios.
    ResidualUpper,
    /// Minimum dispersion for the prior variance estimate.
    PriorMinimum,
    /// Lower bound on observed residuals in the low-df prior.
    PriorHistogramLower,
    /// Upper bound on observed residuals in the low-df prior.
    PriorHistogramUpper,
    /// Minimum prior variance.
    PriorVarianceFloor,
}

/// A value within the relative threshold margin in a Converged fit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DispersionThreshold {
    /// Selection rule being evaluated.
    pub screen: DispersionScreen,
    /// Zero-based input gene, or None for a run-level threshold.
    pub gene: Option<usize>,
    /// Observed value tested by the rule.
    pub value: f64,
    /// Value at the threshold.
    pub threshold: f64,
    /// Whether this value passes the individual screen.
    pub selected: bool,
}

pub(crate) fn record_threshold(output: &mut Vec<DispersionThreshold>, row: DispersionThreshold) {
    let margin = 1e-6 * row.threshold.abs();
    if row.value.is_finite() && (row.value - row.threshold).abs() <= margin {
        output.push(row);
    }
}

pub(crate) fn trend_thresholds(
    means: &[f64],
    dispersions: &[f64],
    min_disp: f64,
    trend: &DispersionTrendFit,
) -> Vec<DispersionThreshold> {
    use DispersionScreen::*;
    let mut output = Vec::new();
    let limit = 100.0 * min_disp;
    for (gene, (&mean, &dispersion)) in means.iter().zip(dispersions).enumerate() {
        let mut record = |screen, value, threshold, selected| {
            record_threshold(
                &mut output,
                DispersionThreshold {
                    screen,
                    gene: Some(gene),
                    value,
                    threshold,
                    selected,
                },
            );
        };
        record(PositiveMean, mean, 0.0, mean > 0.0);
        if !mean.is_finite() || mean <= 0.0 {
            continue;
        }
        record(TrendMinimum, dispersion, limit, dispersion > limit);
        match trend {
            DispersionTrendFit::Local(_) => {
                let min = 10.0 * min_disp;
                record(LocalMinimum, dispersion, min, dispersion >= min);
            }
            DispersionTrendFit::Mean(_) => {
                let min = 10.0 * min_disp;
                record(MeanMinimum, dispersion, min, dispersion > min);
            }
            DispersionTrendFit::Parametric(fit) if dispersion > limit => {
                let residual = dispersion / fit.disp_fit[gene];
                record(ResidualLower, residual, 1e-4, residual > 1e-4);
                record(ResidualUpper, residual, 15.0, residual < 15.0);
            }
            DispersionTrendFit::Parametric(_) => {}
        }
    }
    output
}
