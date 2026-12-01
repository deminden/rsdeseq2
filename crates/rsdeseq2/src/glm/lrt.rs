use crate::numeric::checked;
use crate::numeric::math::ProfileMath;
use crate::numeric::special::{GammaDistribution, gamma_log_ur};

use crate::errors::{DeseqError, invalid_dimensions};
use crate::glm::{LrtOutput, NbinomGlmFit};

/// Compute DESeq2-style likelihood-ratio statistics from full and reduced fits.
///
/// This mirrors `2 * (fullModel$logLike - reducedModel$logLike)` with a
/// chi-square upper-tail p-value using `df = ncol(full) - ncol(reduced)`.
pub fn lrt_test(full: &NbinomGlmFit, reduced: &NbinomGlmFit) -> Result<LrtOutput, DeseqError> {
    if full.log_like.len() != reduced.log_like.len() {
        return Err(invalid_dimensions(
            "LRT log-likelihood rows",
            full.log_like.len(),
            reduced.log_like.len(),
        ));
    }
    if full.beta.n_rows() != reduced.beta.n_rows() {
        return Err(invalid_dimensions(
            "LRT beta rows",
            full.beta.n_rows(),
            reduced.beta.n_rows(),
        ));
    }
    if reduced.beta_converged.len() != reduced.beta.n_rows() {
        return Err(invalid_dimensions(
            "LRT reduced convergence flags",
            reduced.beta.n_rows(),
            reduced.beta_converged.len(),
        ));
    }
    if full.beta.n_cols() <= reduced.beta.n_cols() {
        return Err(DeseqError::InvalidDimensions {
            context: "LRT degrees of freedom".to_string(),
            expected: reduced.beta.n_cols() + 1,
            actual: full.beta.n_cols(),
        });
    }

    let degrees_of_freedom = full.beta.n_cols() - reduced.beta.n_cols();
    let distribution =
        GammaDistribution::chi_squared(degrees_of_freedom as f64).ok_or_else(|| {
            DeseqError::InvalidOptions {
                reason: format!(
                    "invalid LRT chi-square distribution: {degrees_of_freedom} degrees of freedom"
                ),
            }
        })?;
    let mut deviance = Vec::with_capacity(full.log_like.len());
    let mut pvalue = Vec::with_capacity(full.log_like.len());
    for (full_log_like, reduced_log_like) in full
        .log_like
        .iter()
        .copied()
        .zip(reduced.log_like.iter().copied())
    {
        if let Some(statistic) = lrt_deviance_statistic(full_log_like, reduced_log_like) {
            deviance.push(Some(statistic));
            pvalue.push(lrt_pvalue(&distribution, statistic));
        } else {
            deviance.push(None);
            pvalue.push(None);
        }
    }
    Ok(LrtOutput {
        deviance,
        pvalue,
        degrees_of_freedom,
        reduced_converged: reduced.beta_converged.clone(),
    })
}

fn lrt_deviance_statistic(full_log_like: f64, reduced_log_like: f64) -> Option<f64> {
    if !full_log_like.is_finite() || !reduced_log_like.is_finite() {
        return None;
    }
    let statistic = checked::mul(2.0, checked::sub(full_log_like, reduced_log_like)?)?;
    statistic.is_finite().then_some(statistic)
}

fn lrt_pvalue(distribution: &GammaDistribution, statistic: f64) -> Option<f64> {
    let pvalue = if distribution.freedom() == 2.0 {
        (-0.5 * statistic.max(0.0)).exp_p()
    } else if distribution.freedom() >= 64.0 {
        crate::probability::large_shape_chi_square_tail(statistic, distribution.freedom())
    } else {
        distribution.sf(statistic.max(0.0))
    };
    pvalue.is_finite().then_some(pvalue.clamp(0.0, 1.0))
}

pub(crate) fn lrt_log_pvalue(statistic: f64, degrees_of_freedom: f64) -> Option<f64> {
    if !statistic.is_finite() || !degrees_of_freedom.is_finite() || degrees_of_freedom <= 0.0 {
        return None;
    }
    Some(gamma_log_ur(
        degrees_of_freedom * 0.5,
        statistic.max(0.0) * 0.5,
    ))
}

/// Evaluate natural log chi-square tails from LRT statistics and scalar or per-gene df.
pub fn lrt_log_pvalues_from_statistics(
    statistics: &[f64],
    degrees_of_freedom: &[f64],
) -> Result<Vec<Option<f64>>, DeseqError> {
    validate_statistic_degrees_of_freedom(statistics, degrees_of_freedom)?;
    Ok(statistics
        .iter()
        .enumerate()
        .map(|(gene, &statistic)| {
            let df = degrees_of_freedom[if degrees_of_freedom.len() == 1 {
                0
            } else {
                gene
            }];
            lrt_log_pvalue(statistic, df)
        })
        .collect())
}

fn validate_statistic_degrees_of_freedom(
    statistics: &[f64],
    degrees_of_freedom: &[f64],
) -> Result<(), DeseqError> {
    if degrees_of_freedom.len() != 1 && degrees_of_freedom.len() != statistics.len() {
        return Err(invalid_dimensions(
            "LRT statistic degrees of freedom",
            statistics.len(),
            degrees_of_freedom.len(),
        ));
    }
    Ok(())
}

/// Evaluate the fitted-LRT chi-square tail from borrowed statistics and df.
///
/// Degrees of freedom may be scalar or one per statistic. Nonfinite statistics
/// and missing/nonpositive df produce missing p-values. Finite negative
/// statistics evaluate at zero, as in the fitted likelihood-ratio test.
pub fn lrt_pvalues_from_statistics(
    statistics: &[f64],
    degrees_of_freedom: &[f64],
) -> Result<Vec<Option<f64>>, DeseqError> {
    validate_statistic_degrees_of_freedom(statistics, degrees_of_freedom)?;
    let mut cached: Option<(f64, GammaDistribution)> = None;
    let mut pvalues = Vec::with_capacity(statistics.len());
    for (gene, &statistic) in statistics.iter().enumerate() {
        let df = degrees_of_freedom[if degrees_of_freedom.len() == 1 {
            0
        } else {
            gene
        }];
        if !statistic.is_finite() || !df.is_finite() || df <= 0.0 {
            pvalues.push(None);
            continue;
        }
        if cached.as_ref().is_none_or(|(previous, _)| *previous != df) {
            let distribution =
                GammaDistribution::chi_squared(df).ok_or_else(|| DeseqError::InvalidOptions {
                    reason: format!("invalid LRT chi-square distribution: {df} degrees of freedom"),
                })?;
            cached = Some((df, distribution));
        }
        if let Some((_, distribution)) = cached.as_ref() {
            pvalues.push(lrt_pvalue(distribution, statistic));
        }
    }
    Ok(pvalues)
}
