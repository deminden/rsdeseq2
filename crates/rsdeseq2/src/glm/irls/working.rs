use super::*;
use crate::numeric::math::ProfileMath;
// Working weights and responses.

#[cfg(test)]
pub(super) fn working_weights(
    mu: &[f64],
    dispersion: f64,
    weights: Option<&[f64]>,
) -> Result<Vec<f64>, DeseqError> {
    let mut output = Vec::with_capacity(mu.len());
    working_weights_into(mu, dispersion, weights, &mut output)?;
    Ok(output)
}

pub(super) fn working_weights_into(
    mu: &[f64],
    dispersion: f64,
    weights: Option<&[f64]>,
    output: &mut Vec<f64>,
) -> Result<(), DeseqError> {
    validate_positive_finite(dispersion, "dispersion", 0)?;
    output.clear();
    let mut valid = true;
    if let Some(weights) = weights {
        if weights.len() != mu.len() {
            return Err(crate::errors::invalid_dimensions(
                "IRLS working weights",
                mu.len(),
                weights.len(),
            ));
        }
        for (&mean, &weight) in mu.iter().zip(weights) {
            let weighted = weight * working_weight(mean, dispersion);
            valid &= (mean > 0.0) & mean.is_finite() & (weight >= 0.0) & weighted.is_finite();
            output.push(weighted);
        }
    } else {
        for &mean in mu {
            let weight = working_weight(mean, dispersion);
            valid &= (mean > 0.0) & mean.is_finite() & weight.is_finite();
            output.push(weight);
        }
    }

    if !valid {
        for (sample, &mean) in mu.iter().enumerate() {
            validate_positive_finite(mean, "mu", sample)?;
            let working_weight = working_weight(mean, dispersion);
            if !working_weight.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "IRLS working weight".into(),
                    index: Some(sample),
                    value: working_weight,
                });
            }
            if let Some(weights) = weights {
                let weight = weights[sample];
                validate_nonnegative_finite(weight, "weight", sample)?;
                checked::try_mul(weight, working_weight)
                    .nonfinite_at("IRLS weighted working weight", Some(sample))?;
            }
        }
    }
    Ok(())
}

#[inline]
fn working_weight(mu: f64, dispersion: f64) -> f64 {
    let disp_mu = dispersion * mu;
    if disp_mu == f64::INFINITY {
        dispersion.recip()
    } else {
        mu / (1.0 + disp_mu)
    }
}

#[cfg(test)]
pub(super) fn working_response(mu: &[f64], nf: &[f64], y: &[f64]) -> Result<Vec<f64>, DeseqError> {
    working_response_with_log_factors(mu, nf, y, None)
}

#[cfg(test)]
pub(super) fn working_response_with_log_factors(
    mu: &[f64],
    nf: &[f64],
    y: &[f64],
    log_nf: Option<&[f64]>,
) -> Result<Vec<f64>, DeseqError> {
    let mut output = Vec::with_capacity(mu.len());
    working_response_into(mu, nf, y, log_nf, &mut output)?;
    Ok(output)
}

pub(super) fn working_response_into(
    mu: &[f64],
    nf: &[f64],
    y: &[f64],
    log_nf: Option<&[f64]>,
    output: &mut Vec<f64>,
) -> Result<(), DeseqError> {
    output.clear();
    let values = mu
        .iter()
        .copied()
        .zip(nf.iter().copied())
        .zip(y.iter().copied())
        .enumerate()
        .map(
            |(sample, ((mu, factor), count))| -> Result<f64, DeseqError> {
                validate_positive_finite(mu, "mu", sample)?;
                validate_positive_finite(factor, "normalization factor", sample)?;
                let normalized_mean = match log_nf {
                    Some(values) => checked::try_add(mu.ln_p(), -values[sample]),
                    None => stable_log_normalized_mean(mu, factor),
                };
                let log_normalized_mu = normalized_mean
                    .nonfinite_at("IRLS working response normalized mean", Some(sample))?;
                let residual = checked::try_add(count, -mu)
                    .nonfinite_at("IRLS working response residual", Some(sample))?;
                let scaled_residual = checked::try_div(residual, mu)
                    .nonfinite_at("IRLS working response scaled residual", Some(sample))?;
                Ok(checked::try_add(log_normalized_mu, scaled_residual)
                    .nonfinite_at("IRLS working response", Some(sample))?)
            },
        );
    for value in values {
        output.push(value?);
    }
    Ok(())
}

pub(super) fn stable_log_normalized_mean(mu: f64, factor: f64) -> checked::Checked {
    for value in [mu, factor] {
        if !value.is_finite() || value <= 0.0 {
            return checked::reject(value);
        }
    }
    checked::try_add(mu.ln_p(), -factor.ln_p())
}
