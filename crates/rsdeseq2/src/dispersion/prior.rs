use super::trend::{DispersionScreen, DispersionThreshold, record_threshold};
use crate::errors::{DeseqError, invalid_dimensions};
use crate::errors::{ErrorKind, Requirement, invalid_calculation, invalid_parameter};
use crate::math::{median_finite, trigamma};
use crate::numeric::checked::{self, CheckedExt};
use crate::numeric::math::ProfileMath;
use crate::numeric::special::{GammaDistribution, standard_normal_pdf};

const LOW_DF_HIST_MIN: f64 = -10.0;
const LOW_DF_HIST_MAX: f64 = 10.0;
const LOW_DF_HIST_WIDTH: f64 = 0.5;
const LOW_DF_VAR_GRID_POINTS: usize = 200;
const LOW_DF_FINE_GRID_POINTS: usize = 1000;
const LOW_DF_VAR_MAX: f64 = 8.0;
const LOW_DF_LOESS_SPAN: f64 = 0.2;
/// `loess.control()` defaults: cells hold at most `n * span * cell` points and
/// the vertex range extends the data range by this fraction on each side.
const LOW_DF_LOESS_CELL: f64 = 0.2;
const LOW_DF_LOESS_MARGIN: f64 = 0.005;
/// The normal component is integrated over `[-limit, limit]` in panels of
/// eight Gauss-Legendre nodes; the standard normal mass outside is below 1e-18.
const LOW_DF_NORMAL_LIMIT: f64 = 8.0;
const LOW_DF_NORMAL_PANELS: usize = 16;
/// Density of one draw out of DESeq2's 10,000 simulated residuals in a bin of
/// width 0.5.
const LOW_DF_SAMPLED_DENSITY_FLOOR: f64 = 2.0 / 10_000.0;

/// Output from DESeq2-style dispersion prior variance estimation.
#[derive(Clone, Debug, PartialEq)]
pub struct DispersionPriorVarianceOutput {
    /// Final prior variance for the normal prior on `log(alpha)`.
    pub disp_prior_var: f64,
    /// Prior variance before applying the minimum for positive residual degrees of freedom.
    pub unfloored_disp_prior_var: f64,
    /// Robust variance estimate of log-dispersion residuals.
    pub var_log_disp_estimates: f64,
    /// Expected sampling variance subtracted from `var_log_disp_estimates`.
    pub expected_log_dispersion_variance: f64,
    /// Residual degrees of freedom, `n_samples - n_coefficients`.
    pub residual_degrees_of_freedom: usize,
    /// Rows used for the residual variance estimate.
    pub above_min_disp: Vec<bool>,
}

/// Estimate DESeq2's dispersion prior variance.
///
/// DESeq2 computes `mad(log(dispGeneEst) - log(dispFit))^2` over rows where
/// `dispGeneEst >= 100 * minDisp`. If residual degrees of freedom are greater
/// than three, it subtracts `trigamma((m - p) / 2)` and floors the result at
/// `0.25`. If `m == p`, no sampling-variance subtraction is performed.
///
/// For residual degrees of freedom 1 through 3, DESeq2 uses a seeded
/// Monte-Carlo histogram/KL match followed by loess smoothing. This
/// implementation mirrors that shape with deterministic quasi-random samples
/// and local-linear smoothing, so repeated Rust runs are bit-stable while
/// preserving the intended low-df behavior.
pub fn estimate_dispersion_prior_variance(
    disp_gene_est: &[f64],
    disp_fit: &[f64],
    min_disp: f64,
    n_samples: usize,
    n_coefficients: usize,
) -> Result<DispersionPriorVarianceOutput, DeseqError> {
    validate_prior_variance_inputs(disp_gene_est, disp_fit, min_disp, n_samples, n_coefficients)?;
    let residual_degrees_of_freedom = n_samples - n_coefficients;
    let (residuals, above_min_disp) =
        log_dispersion_residuals_above_min(disp_gene_est, disp_fit, min_disp)?;
    if residuals.is_empty() {
        return Err(DeseqError::InvalidDispersion {
            reason: "no data found which is greater than minDisp".to_string(),
        });
    }

    let var_log_disp_estimates = mad_squared(&residuals)?;
    let expected_log_dispersion_variance = if residual_degrees_of_freedom == 0 {
        0.0
    } else {
        trigamma(residual_degrees_of_freedom as f64 / 2.0)?
    };
    let unfloored_disp_prior_var = if (1..=3).contains(&residual_degrees_of_freedom) {
        low_df_prior_variance_at_minimum(&residuals, residual_degrees_of_freedom)?
    } else {
        var_log_disp_estimates - expected_log_dispersion_variance
    };
    let disp_prior_var = if residual_degrees_of_freedom == 0 {
        var_log_disp_estimates
    } else {
        unfloored_disp_prior_var.max(0.25)
    };

    Ok(DispersionPriorVarianceOutput {
        disp_prior_var,
        unfloored_disp_prior_var,
        var_log_disp_estimates,
        expected_log_dispersion_variance,
        residual_degrees_of_freedom,
        above_min_disp,
    })
}

/// Compute DESeq2's robust `mad(x)^2` estimate with R's default constant.
pub fn mad_squared(values: &[f64]) -> Result<f64, DeseqError> {
    let center = median_finite(values).ok_or_else(|| DeseqError::InvalidDispersion {
        reason: "cannot compute MAD of an empty or non-finite slice".to_string(),
    })?;
    let deviations = values
        .iter()
        .copied()
        .filter(|value| value.is_finite())
        .map(|value| (value - center).abs())
        .collect::<Vec<_>>();
    let mad = median_finite(&deviations).ok_or_else(|| DeseqError::InvalidDispersion {
        reason: "cannot compute MAD of an empty or non-finite slice".to_string(),
    })? * 1.4826;
    let variance = mad * mad;
    if variance.is_finite() {
        Ok(variance)
    } else {
        Err(invalid_calculation(
            ErrorKind::Dispersion,
            "MAD squared",
            None,
            variance,
            "MAD squared produced non-finite dispersion prior variance",
        ))
    }
}

/// Log-dispersion residuals for rows used by DESeq2's prior variance estimate.
pub fn log_dispersion_residuals_above_min(
    disp_gene_est: &[f64],
    disp_fit: &[f64],
    min_disp: f64,
) -> Result<(Vec<f64>, Vec<bool>), DeseqError> {
    if disp_gene_est.len() != disp_fit.len() {
        return Err(invalid_dimensions(
            "dispersion prior variance rows",
            disp_gene_est.len(),
            disp_fit.len(),
        ));
    }
    if !min_disp.is_finite() || min_disp <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "min_disp",
            Requirement::FiniteAndPositive,
        ));
    }

    let mut residuals = Vec::new();
    let mut above_min_disp = Vec::with_capacity(disp_gene_est.len());
    for (gene, (gene_est, fit)) in disp_gene_est
        .iter()
        .copied()
        .zip(disp_fit.iter().copied())
        .enumerate()
    {
        if gene_est.is_finite() && gene_est > 0.0 && fit.is_finite() && fit > 0.0 {
            let above_min = gene_est >= min_disp * 100.0;
            above_min_disp.push(above_min);
            if above_min {
                residuals.push((gene_est / fit).ln_p());
            }
        } else if gene_est.is_nan() || fit.is_nan() {
            above_min_disp.push(false);
        } else {
            let (operation, value) = if !gene_est.is_finite() || gene_est <= 0.0 {
                ("gene-wise dispersion", gene_est)
            } else {
                ("fitted dispersion", fit)
            };
            return Err(DeseqError::InvalidGeneValue {
                domain: ErrorKind::Dispersion,
                operation,
                gene,
                sample: None,
                value,
                reason: format!(
                    "dispersion prior variance row {gene} must contain positive finite dispersions"
                ),
            });
        }
    }
    Ok((residuals, above_min_disp))
}

/// Deterministic analogue of DESeq2's low-residual-df histogram/KL branch.
pub fn estimate_low_df_prior_variance(
    residuals: &[f64],
    residual_degrees_of_freedom: usize,
) -> Result<f64, DeseqError> {
    low_df_prior_variance_at_minimum(residuals, residual_degrees_of_freedom)
        .map(|value| value.max(0.25))
}

fn low_df_prior_variance_at_minimum(
    residuals: &[f64],
    residual_degrees_of_freedom: usize,
) -> Result<f64, DeseqError> {
    if !(1..=3).contains(&residual_degrees_of_freedom) {
        return Err(DeseqError::InvalidDimensions {
            context: "low-df dispersion prior variance residual df".to_string(),
            expected: 3,
            actual: residual_degrees_of_freedom,
        });
    }
    let observed = residuals
        .iter()
        .copied()
        .filter(|value| value.is_finite() && *value > LOW_DF_HIST_MIN && *value < LOW_DF_HIST_MAX)
        .collect::<Vec<_>>();
    if observed.is_empty() {
        return Err(DeseqError::InvalidDispersion {
            reason: "no finite low-df dispersion residuals fall inside DESeq2 histogram bounds"
                .to_string(),
        });
    }

    let obs_density = histogram_density(&observed)?;
    low_df_prior_variance_from_density(&obs_density, residual_degrees_of_freedom)
}

/// Prior variance at the smoothed minimum of the divergence between the
/// observed residual histogram and the distribution of
/// `log(chi^2_df / df) + N(0, variance)`, over DESeq2's variance grid.
///
/// DESeq2 estimates that distribution from random draws. Here each bin
/// probability is integrated, so the curve is free of sampling noise, and the
/// curve is smoothed as R's default `loess` smooths it
/// (`specs/low_df_prior_variance.md`).
pub(crate) fn low_df_prior_variance_from_density(
    obs_density: &[f64],
    residual_degrees_of_freedom: usize,
) -> Result<f64, DeseqError> {
    let chi_squared = GammaDistribution::chi_squared(residual_degrees_of_freedom as f64).ok_or_else(|| {
        DeseqError::InvalidDispersion {
            reason: format!(
                "failed to construct low-df chi-squared distribution: {residual_degrees_of_freedom} degrees of freedom"
            ),
        }
    })?;
    let nodes = normal_quadrature_nodes();
    let variance_grid = linspace(0.0, LOW_DF_VAR_MAX, LOW_DF_VAR_GRID_POINTS)?;
    let kl_divergences = variance_grid
        .iter()
        .map(|&variance| {
            let simulated = low_df_bin_density(
                &chi_squared,
                residual_degrees_of_freedom as f64,
                variance,
                &nodes,
            )?;
            kl_divergence(obs_density, &simulated)
        })
        .collect::<Result<Vec<_>, DeseqError>>()?;
    let fine_grid = linspace(0.0, LOW_DF_VAR_MAX, LOW_DF_FINE_GRID_POINTS)?;
    loess_interpolated_argmin(&variance_grid, &kl_divergences, &fine_grid)
}

pub(crate) fn record_prior_thresholds(
    diagnostics: &mut Vec<DispersionThreshold>,
    estimates: &[f64],
    trend: &[f64],
    min_disp: f64,
    prior: &DispersionPriorVarianceOutput,
) {
    use DispersionScreen::*;
    let limit = min_disp * 100.0;
    for (gene, ((&dispersion, &fit), &selected)) in estimates
        .iter()
        .zip(trend)
        .zip(&prior.above_min_disp)
        .enumerate()
    {
        if !fit.is_finite() || fit <= 0.0 {
            continue;
        }
        let mut record = |screen, value, threshold, selected| {
            record_threshold(
                diagnostics,
                DispersionThreshold {
                    screen,
                    gene: Some(gene),
                    value,
                    threshold,
                    selected,
                },
            );
        };
        record(PriorMinimum, dispersion, limit, selected);
        if selected && (1..=3).contains(&prior.residual_degrees_of_freedom) {
            let residual = (dispersion / fit).ln_p();
            record(
                PriorHistogramLower,
                residual,
                LOW_DF_HIST_MIN,
                residual > LOW_DF_HIST_MIN,
            );
            record(
                PriorHistogramUpper,
                residual,
                LOW_DF_HIST_MAX,
                residual < LOW_DF_HIST_MAX,
            );
        }
    }
    if prior.residual_degrees_of_freedom > 0 {
        let value = prior.unfloored_disp_prior_var;
        record_threshold(
            diagnostics,
            DispersionThreshold {
                screen: PriorVarianceFloor,
                gene: None,
                value,
                threshold: 0.25,
                selected: value >= 0.25,
            },
        );
    }
}

/// Estimate DESeq2's dispersion prior variance from gene-wise and trend dispersions.
///
/// This convenience wrapper returns the same detailed output as
/// [`estimate_dispersion_prior_variance`]. It exists for callers that want a
/// stage-shaped entry point named after DESeq2's dispersion-prior step.
pub fn estimate_dispersion_prior(
    disp_gene_est: &[f64],
    disp_fit: &[f64],
    min_disp: f64,
    n_samples: usize,
    n_coefficients: usize,
) -> Result<DispersionPriorVarianceOutput, DeseqError> {
    estimate_dispersion_prior_variance(disp_gene_est, disp_fit, min_disp, n_samples, n_coefficients)
}

fn validate_prior_variance_inputs(
    disp_gene_est: &[f64],
    disp_fit: &[f64],
    min_disp: f64,
    n_samples: usize,
    n_coefficients: usize,
) -> Result<(), DeseqError> {
    if disp_gene_est.len() != disp_fit.len() {
        return Err(invalid_dimensions(
            "dispersion prior variance rows",
            disp_gene_est.len(),
            disp_fit.len(),
        ));
    }
    if disp_gene_est.is_empty() {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion prior variance rows".to_string(),
            expected: 1,
            actual: 0,
        });
    }
    if !min_disp.is_finite() || min_disp <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "min_disp",
            Requirement::FiniteAndPositive,
        ));
    }
    if n_samples == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion prior variance samples".to_string(),
            expected: 1,
            actual: 0,
        });
    }
    if n_coefficients == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion prior variance coefficients".to_string(),
            expected: 1,
            actual: 0,
        });
    }
    if n_samples < n_coefficients {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion prior variance residual degrees of freedom".to_string(),
            expected: n_coefficients,
            actual: n_samples,
        });
    }
    Ok(())
}

fn histogram_density(values: &[f64]) -> Result<Vec<f64>, DeseqError> {
    if values.is_empty() {
        return Err(DeseqError::InvalidDispersion {
            reason: "cannot compute low-df dispersion histogram for empty values".to_string(),
        });
    }
    let bins = ((LOW_DF_HIST_MAX - LOW_DF_HIST_MIN) / LOW_DF_HIST_WIDTH).round() as usize;
    let mut counts = vec![0_usize; bins];
    for value in values.iter().copied() {
        if !value.is_finite() || value <= LOW_DF_HIST_MIN || value >= LOW_DF_HIST_MAX {
            continue;
        }
        // R's hist() counts right-closed bins (a, b].
        let bin = (((value - LOW_DF_HIST_MIN) / LOW_DF_HIST_WIDTH).ceil() as usize)
            .saturating_sub(1)
            .min(bins - 1);
        counts[bin] += 1;
    }
    let total = counts.iter().sum::<usize>();
    if total == 0 {
        return Err(DeseqError::InvalidDispersion {
            reason: "all low-df dispersion histogram values were outside bounds".to_string(),
        });
    }
    let density_denominator = checked::try_mul(total as f64, LOW_DF_HIST_WIDTH)
        .nonfinite_at("low-df dispersion histogram density denominator", None)?;
    counts
        .into_iter()
        .map(|count| {
            checked::try_div(count as f64, density_denominator)
                .nonfinite_at("low-df dispersion histogram density", None)
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(DeseqError::from)
}

fn kl_divergence(observed: &[f64], simulated: &[f64]) -> Result<f64, DeseqError> {
    if observed.len() != simulated.len() {
        return Err(invalid_dimensions(
            "low-df dispersion histogram bins",
            observed.len(),
            simulated.len(),
        ));
    }
    // DESeq2 draws the simulated residuals, so its smallest positive simulated
    // density is one draw; the exact bin densities used here can be far
    // smaller, so the constant comes from the observed bins and that floor.
    let small = observed
        .iter()
        .copied()
        .filter(|value| *value > 0.0)
        .fold(LOW_DF_SAMPLED_DENSITY_FLOOR, f64::min);
    if !small.is_finite() {
        return Err(DeseqError::InvalidDispersion {
            reason: "low-df dispersion histograms have no positive bins".to_string(),
        });
    }
    let mut divergence = 0.0;
    for (obs, sim) in observed.iter().copied().zip(simulated.iter().copied()) {
        let obs_adjusted =
            checked::try_add(obs, small).nonfinite_at("low-df dispersion KL observed bin", None)?;
        let sim_adjusted = checked::try_add(sim, small)
            .nonfinite_at("low-df dispersion KL simulated bin", None)?;
        let ratio = checked::try_div(obs_adjusted, sim_adjusted)
            .nonfinite_at("low-df dispersion KL bin ratio", None)?;
        let log_ratio = ratio.ln_p();
        if !log_ratio.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: "low-df dispersion KL log ratio".to_string(),
                index: None,
                value: log_ratio,
            });
        }
        let term =
            checked::try_mul(obs, log_ratio).nonfinite_at("low-df dispersion KL term", None)?;
        divergence =
            checked::try_add(divergence, term).nonfinite_at("low-df dispersion KL sum", None)?;
    }
    Ok(divergence)
}

fn linspace(start: f64, end: f64, len: usize) -> Result<Vec<f64>, DeseqError> {
    if len == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "low-df prior variance grid".to_string(),
            expected: 1,
            actual: 0,
        });
    }
    if !start.is_finite() || !end.is_finite() {
        return Err(DeseqError::NonFiniteValue {
            context: "low-df prior variance grid endpoint".to_string(),
            index: None,
            value: if start.is_finite() { end } else { start },
        });
    }
    if len == 1 {
        return Ok(vec![start]);
    }
    let span =
        checked::try_sub(end, start).nonfinite_at("low-df prior variance grid span", None)?;
    let step = checked::try_div(span, len as f64 - 1.0)
        .nonfinite_at("low-df prior variance grid step", None)?;
    (0..len)
        .map(|idx| {
            let offset = checked::try_mul(step, idx as f64)
                .nonfinite_at("low-df prior variance grid offset", None)?;
            checked::try_add(start, offset)
                .nonfinite_at("low-df prior variance grid value", None)
                .map_err(|_| DeseqError::NonFiniteValue {
                    context: "low-df prior variance grid value".to_string(),
                    index: Some(idx),
                    value: start + offset,
                })
        })
        .collect()
}

/// Probability density of `log(chi^2_df / df) + sqrt(variance) * Z` in each
/// histogram bin, conditional on falling inside the histogram range, divided
/// by the bin width as R's `hist()` reports densities.
fn low_df_bin_density(
    chi_squared: &GammaDistribution,
    df: f64,
    variance: f64,
    nodes: &[(f64, f64)],
) -> Result<Vec<f64>, DeseqError> {
    let bins = ((LOW_DF_HIST_MAX - LOW_DF_HIST_MIN) / LOW_DF_HIST_WIDTH).round() as usize;
    let edges = (0..=bins)
        .map(|k| LOW_DF_HIST_MIN + LOW_DF_HIST_WIDTH * k as f64)
        .collect::<Vec<_>>();
    // P(log(W / df) <= t) for W ~ chi^2_df.
    let cdf = |t: f64| chi_squared.cdf(df * t.exp_p());
    let mut mass = vec![0.0; bins];
    if variance == 0.0 {
        for (bin, value) in mass.iter_mut().enumerate() {
            *value = cdf(edges[bin + 1]) - cdf(edges[bin]);
        }
    } else {
        let scale = variance.sqrt();
        let mut cumulative = vec![0.0; bins + 1];
        for &(z, weight) in nodes {
            for (edge, value) in edges.iter().zip(cumulative.iter_mut()) {
                *value = cdf(edge - scale * z);
            }
            for (bin, value) in mass.iter_mut().enumerate() {
                *value += weight * (cumulative[bin + 1] - cumulative[bin]);
            }
        }
    }
    let total = mass.iter().sum::<f64>();
    if !total.is_finite() || total <= 0.0 {
        return Err(DeseqError::InvalidDispersion {
            reason: format!(
                "low-df simulated residual distribution has no mass inside the histogram at variance {variance}"
            ),
        });
    }
    let denominator = total * LOW_DF_HIST_WIDTH;
    mass.iter()
        .map(|&value| {
            let density = value.max(0.0) / denominator;
            if density.is_finite() {
                Ok(density)
            } else {
                Err(DeseqError::NonFiniteValue {
                    context: "low-df simulated residual density".to_string(),
                    index: None,
                    value: density,
                })
            }
        })
        .collect()
}

/// Composite Gauss-Legendre nodes on `[-limit, limit]` with the standard
/// normal density folded into the weights.
fn normal_quadrature_nodes() -> Vec<(f64, f64)> {
    let (abscissae, weights) = gauss_legendre_8();
    let width = 2.0 * LOW_DF_NORMAL_LIMIT / LOW_DF_NORMAL_PANELS as f64;
    let mut nodes = Vec::with_capacity(LOW_DF_NORMAL_PANELS * abscissae.len());
    for panel in 0..LOW_DF_NORMAL_PANELS {
        let centre = -LOW_DF_NORMAL_LIMIT + width * (panel as f64 + 0.5);
        for (&a, &w) in abscissae.iter().zip(&weights) {
            let z = centre + 0.5 * width * a;
            nodes.push((z, 0.5 * width * w * standard_normal_pdf(z)));
        }
    }
    nodes
}

/// Eight-point Gauss-Legendre nodes and weights on `[-1, 1]`, from Newton
/// iteration on the Legendre polynomial.
fn gauss_legendre_8() -> ([f64; 8], [f64; 8]) {
    const N: usize = 8;
    // Legendre polynomial P_N and its derivative at x.
    let legendre = |x: f64| {
        let (mut p0, mut p1) = (1.0, x);
        for k in 2..=N {
            let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
            p0 = p1;
            p1 = p2;
        }
        (p1, N as f64 * (x * p1 - p0) / (x * x - 1.0))
    };
    let mut nodes = [0.0; N];
    let mut weights = [0.0; N];
    for i in 0..N {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (N as f64 + 0.5)).cos();
        for _ in 0..100 {
            let (value, derivative) = legendre(x);
            let step = value / derivative;
            x -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        let (_, derivative) = legendre(x);
        nodes[i] = x;
        weights[i] = 2.0 / ((1.0 - x * x) * derivative * derivative);
    }
    (nodes, weights)
}

/// Argument of the minimum, over `fine_x`, of R's default `loess` fit of `y`
/// on `x`: local quadratic fits with tricube weights over the `floor(n * span)`
/// nearest points, computed at the vertices of a cell tree and joined by cubic
/// Hermite interpolation (`surface = "interpolate"`). Ties keep the first point.
fn loess_interpolated_argmin(x: &[f64], y: &[f64], fine_x: &[f64]) -> Result<f64, DeseqError> {
    if x.len() != y.len() {
        return Err(invalid_dimensions("low-df loess grid", x.len(), y.len()));
    }
    if x.len() < 3 || fine_x.is_empty() || x.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(DeseqError::InvalidDimensions {
            context: "low-df loess grid".to_string(),
            expected: 3,
            actual: x.len(),
        });
    }
    let vertices = loess_vertices(x);
    let fits = vertices
        .iter()
        .map(|&vertex| loess_local_quadratic(x, y, vertex))
        .collect::<Result<Vec<_>, DeseqError>>()?;
    let mut best_x = fine_x[0];
    let mut best_y = f64::INFINITY;
    for &target in fine_x {
        let cell = vertices
            .partition_point(|&vertex| vertex <= target)
            .saturating_sub(1)
            .min(vertices.len() - 2);
        let (a, b) = (vertices[cell], vertices[cell + 1]);
        let ((fa, da), (fb, db)) = (fits[cell], fits[cell + 1]);
        let h = b - a;
        let s = (target - a) / h;
        let predicted = (2.0 * s * s * s - 3.0 * s * s + 1.0) * fa
            + (s * s * s - 2.0 * s * s + s) * h * da
            + (-2.0 * s * s * s + 3.0 * s * s) * fb
            + (s * s * s - s * s) * h * db;
        if !predicted.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: "low-df prior variance smoother prediction".to_string(),
                index: None,
                value: predicted,
            });
        }
        if predicted < best_y {
            best_y = predicted;
            best_x = target;
        }
    }
    Ok(best_x)
}

/// Vertices of the one-dimensional cell tree: the data range widened by the
/// margin, split recursively at the `ceil(k / 2)`-th of the `k` points in
/// `(lower, upper]` until a cell holds at most `n * span * cell` points.
fn loess_vertices(x: &[f64]) -> Vec<f64> {
    let limit = (x.len() as f64 * LOW_DF_LOESS_SPAN * LOW_DF_LOESS_CELL).floor() as usize;
    let range = x[x.len() - 1] - x[0];
    let lower = x[0] - LOW_DF_LOESS_MARGIN * range;
    let upper = x[x.len() - 1] + LOW_DF_LOESS_MARGIN * range;
    let mut vertices = vec![lower, upper];
    let mut stack = vec![(lower, upper)];
    while let Some((a, b)) = stack.pop() {
        let inside = x
            .iter()
            .copied()
            .filter(|&value| value > a && value <= b)
            .collect::<Vec<_>>();
        if inside.len() <= limit {
            continue;
        }
        let cut = inside[inside.len().div_ceil(2) - 1];
        vertices.push(cut);
        stack.push((a, cut));
        stack.push((cut, b));
    }
    vertices.sort_by(f64::total_cmp);
    vertices.dedup();
    vertices
}

/// Value and slope at `at` of the tricube-weighted quadratic least-squares fit
/// over the `floor(n * span)` nearest points.
fn loess_local_quadratic(x: &[f64], y: &[f64], at: f64) -> Result<(f64, f64), DeseqError> {
    let neighbours = ((x.len() as f64 * LOW_DF_LOESS_SPAN).floor() as usize).clamp(3, x.len());
    let mut distances = x
        .iter()
        .map(|&value| (value - at).abs())
        .collect::<Vec<_>>();
    distances.sort_by(f64::total_cmp);
    let bandwidth = distances[neighbours - 1];
    // Weighted normal equations for [1, u, u^2] with u = x - at.
    let mut gram = [[0.0; 3]; 3];
    let mut rhs = [0.0; 3];
    for (&xi, &yi) in x.iter().zip(y) {
        let u = xi - at;
        let distance = u.abs();
        if distance >= bandwidth {
            continue;
        }
        let weight = tricube_weight(distance / bandwidth)?;
        let basis = [1.0, u, u * u];
        for row in 0..3 {
            rhs[row] += weight * basis[row] * yi;
            for column in 0..3 {
                gram[row][column] += weight * basis[row] * basis[column];
            }
        }
    }
    let solution = solve_3x3(gram, rhs).ok_or_else(|| DeseqError::InvalidDispersion {
        reason: "low-df prior variance smoother has a singular local fit".to_string(),
    })?;
    if solution.iter().all(|value| value.is_finite()) {
        Ok((solution[0], solution[1]))
    } else {
        Err(DeseqError::NonFiniteValue {
            context: "low-df prior variance smoother local fit".to_string(),
            index: None,
            value: solution[0],
        })
    }
}

/// Gaussian elimination with partial pivoting; `None` for a singular system.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for column in 0..3 {
        let pivot =
            (column..3).max_by(|&i, &j| a[i][column].abs().total_cmp(&a[j][column].abs()))?;
        if a[pivot][column] == 0.0 || !a[pivot][column].is_finite() {
            return None;
        }
        a.swap(column, pivot);
        b.swap(column, pivot);
        for row in column + 1..3 {
            let factor = a[row][column] / a[column][column];
            let pivot_row = a[column];
            for (value, pivot_value) in a[row].iter_mut().zip(pivot_row).skip(column) {
                *value -= factor * pivot_value;
            }
            b[row] -= factor * b[column];
        }
    }
    let mut x = [0.0; 3];
    for row in (0..3).rev() {
        let tail = (row + 1..3).map(|k| a[row][k] * x[k]).sum::<f64>();
        x[row] = (b[row] - tail) / a[row][row];
    }
    Some(x)
}

fn tricube_weight(scaled: f64) -> Result<f64, DeseqError> {
    let scaled_square = checked::try_mul(scaled, scaled)
        .nonfinite_at("low-df prior variance smoother scaled square", None)?;
    let scaled_cubed = checked::try_mul(scaled_square, scaled)
        .nonfinite_at("low-df prior variance smoother scaled cube", None)?;
    let one_minus_scaled_cubed = checked::try_sub(1.0, scaled_cubed)
        .nonfinite_at("low-df prior variance smoother tricube complement", None)?;
    let weight_square = checked::try_mul(one_minus_scaled_cubed, one_minus_scaled_cubed)
        .nonfinite_at("low-df prior variance smoother tricube weight", None)?;
    Ok(checked::try_mul(weight_square, one_minus_scaled_cubed)
        .nonfinite_at("low-df prior variance smoother tricube weight", None)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn low_df_linspace_rejects_nonfinite_grid_arithmetic() {
        let endpoint_err = linspace(f64::INFINITY, 1.0, 3).unwrap_err();
        assert!(matches!(
            endpoint_err,
            DeseqError::NonFiniteValue { context, .. }
                if context == "low-df prior variance grid endpoint"
        ));

        let span_err = linspace(-f64::MAX, f64::MAX, 3).unwrap_err();
        assert!(matches!(
            span_err,
            DeseqError::NonFiniteValue { context, .. }
                if context == "low-df prior variance grid span"
        ));

        assert_eq!(linspace(2.0, 2.0, 3).unwrap(), vec![2.0, 2.0, 2.0]);
    }

    #[test]
    fn checked_div_rejects_zero_and_nonfinite_prior_arithmetic() {
        let zero_err = checked::try_div(1.0, 0.0)
            .nonfinite_at("test low-df division", None)
            .unwrap_err();
        assert!(matches!(
            zero_err,
            rcompat_numeric::Error::NonFiniteValue { context, .. } if context == "test low-df division"
        ));

        let nonfinite_err = checked::try_div(f64::NAN, 1.0)
            .nonfinite_at("test low-df division", None)
            .unwrap_err();
        assert!(matches!(
            nonfinite_err,
            rcompat_numeric::Error::NonFiniteValue { context, .. } if context == "test low-df division"
        ));
    }

    #[test]
    fn gauss_legendre_nodes_integrate_polynomials_exactly() {
        let (nodes, weights) = gauss_legendre_8();
        let integral = |power: i32| {
            nodes
                .iter()
                .zip(&weights)
                .map(|(x, w)| w * x.powi(power))
                .sum::<f64>()
        };
        assert!((integral(0) - 2.0).abs() < 4.0 * f64::EPSILON);
        assert!((integral(14) - 2.0 / 15.0).abs() < 4.0 * f64::EPSILON);
        assert!(integral(15).abs() < 4.0 * f64::EPSILON);
    }

    #[test]
    fn bin_density_is_a_density_on_the_histogram_range() {
        let chi = GammaDistribution::chi_squared(2.0).unwrap();
        let nodes = normal_quadrature_nodes();
        for variance in [0.0, 0.04, 1.0, 8.0] {
            let density = low_df_bin_density(&chi, 2.0, variance, &nodes).unwrap();
            let total = density.iter().sum::<f64>() * LOW_DF_HIST_WIDTH;
            assert!((total - 1.0).abs() < 1e-14, "{variance}: {total}");
        }
    }

    #[test]
    fn loess_reproduces_a_quadratic_exactly() {
        let x = (0..200).map(|i| 8.0 * i as f64 / 199.0).collect::<Vec<_>>();
        let y = x.iter().map(|v| (v - 3.1) * (v - 3.1)).collect::<Vec<_>>();
        let fine = (0..1000)
            .map(|i| 8.0 * i as f64 / 999.0)
            .collect::<Vec<_>>();
        let best = loess_interpolated_argmin(&x, &y, &fine).unwrap();
        let expected = fine
            .iter()
            .copied()
            .min_by(|a, b| (a - 3.1).abs().total_cmp(&(b - 3.1).abs()))
            .unwrap();
        assert_eq!(best, expected);
    }

    #[test]
    fn loess_vertices_split_at_the_upper_half_point_of_each_cell() {
        let x = (0..200).map(|i| i as f64).collect::<Vec<_>>();
        let vertices = loess_vertices(&x);
        // The first cut is the 100th of the 200 points; cells hold at most eight.
        assert!(vertices.contains(&99.0));
        assert!(vertices.contains(&49.0));
        assert!(vertices.contains(&149.0));
        assert!(
            vertices.windows(2).all(|pair| x
                .iter()
                .filter(|&&v| v > pair[0] && v <= pair[1])
                .count()
                <= 8)
        );
    }

    #[test]
    fn tricube_weight_matches_boundary_values() {
        assert_eq!(tricube_weight(0.0).unwrap(), 1.0);
        assert_eq!(tricube_weight(1.0).unwrap(), 0.0);
    }

    #[test]
    fn kl_divergence_rejects_overflowed_bin_adjustment() {
        let err = kl_divergence(&[f64::MAX], &[1.0]).unwrap_err();

        assert!(matches!(err, DeseqError::NonFiniteValue { .. }));
    }

    #[test]
    fn kl_divergence_keeps_large_finite_bins_finite() {
        let divergence = kl_divergence(&[1e100, 2e100], &[2e100, 1e100]).unwrap();

        assert!(divergence.is_finite());
    }
}
