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
        output.extend(mu.iter().map(|&mean| working_weight(mean, dispersion)));
        // Comparisons with the largest number vectorise; `is_finite` does not.
        valid = mu
            .iter()
            .zip(&*output)
            .fold(true, |valid, (&mean, &weight)| {
                valid & (mean > 0.0) & (mean <= f64::MAX) & (weight.abs() <= f64::MAX)
            });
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
    let log_nf = nf.iter().copied().map(f64::ln_p).collect::<Vec<_>>();
    let mut output = Vec::with_capacity(mu.len());
    working_response_into(mu, nf, y, &log_nf, &mut output)?;
    Ok(output)
}

pub(super) fn working_response_into(
    mu: &[f64],
    nf: &[f64],
    y: &[f64],
    log_nf: &[f64],
    output: &mut Vec<f64>,
) -> Result<(), DeseqError> {
    output.clear();
    let samples = mu
        .iter()
        .zip(nf)
        .zip(y)
        .zip(log_nf)
        .map(|(((&mean, &factor), &count), &log_factor)| (mean, factor, count, log_factor));
    if crate::numeric_profile().uses_host_libm() {
        extend_response(output, samples.clone(), f64::ln);
    } else {
        extend_response(output, samples.clone(), libm::log);
    }
    let valid =
        mu.iter()
            .zip(nf)
            .zip(output.iter())
            .fold(true, |valid, ((&mean, &factor), &value)| {
                valid
                    & (mean > 0.0)
                    & (mean <= f64::MAX)
                    & (factor > 0.0)
                    & (factor <= f64::MAX)
                    & (value.abs() <= f64::MAX)
            });
    if !valid {
        output.clear();
        for (sample, (mean, factor, count, log_factor)) in samples.enumerate() {
            output.push(checked_response(sample, mean, factor, count, log_factor)?);
        }
    }
    Ok(())
}

#[inline]
fn extend_response(
    output: &mut Vec<f64>,
    samples: impl Iterator<Item = (f64, f64, f64, f64)>,
    ln: impl Fn(f64) -> f64,
) {
    output.extend(samples.map(|(mean, _, count, log_factor)| {
        let log_normalized_mean = ln(mean) + (-log_factor);
        let residual = count + (-mean);
        log_normalized_mean + residual / mean
    }));
}

#[cold]
fn checked_response(
    sample: usize,
    mean: f64,
    factor: f64,
    count: f64,
    log_factor: f64,
) -> Result<f64, DeseqError> {
    validate_positive_finite(mean, "mu", sample)?;
    validate_positive_finite(factor, "normalization factor", sample)?;
    let log_normalized_mean = checked::try_add(mean.ln_p(), -log_factor)
        .nonfinite_at("IRLS working response normalized mean", Some(sample))?;
    let residual = checked::try_add(count, -mean)
        .nonfinite_at("IRLS working response residual", Some(sample))?;
    let scaled_residual = checked::try_div(residual, mean)
        .nonfinite_at("IRLS working response scaled residual", Some(sample))?;
    Ok(checked::try_add(log_normalized_mean, scaled_residual)
        .nonfinite_at("IRLS working response", Some(sample))?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn response_matches_checked_operations_at_binary64_limits() {
        let means = [f64::from_bits(1), f64::MAX, 1.0, 0.125];
        let factors = [f64::MAX, f64::from_bits(1), 1.0, 3.0];
        let counts = [0.0, 3.0, 1.0, 0.25];
        let logs = factors.map(f64::ln_p);
        let expected = std::array::from_fn::<_, 4, _>(|sample| {
            checked_response(
                sample,
                means[sample],
                factors[sample],
                counts[sample],
                logs[sample],
            )
            .unwrap()
            .to_bits()
        });
        let mut output = Vec::new();
        working_response_into(&means, &factors, &counts, &logs, &mut output).unwrap();
        assert!(output.iter().map(|value| value.to_bits()).eq(expected));
    }

    #[test]
    fn response_replay_preserves_the_first_failure() {
        for (mean, factor, count, log_factor) in [
            (f64::MIN_POSITIVE, 1.0, f64::MAX, 0.0),
            (f64::MAX, 1.0, -f64::MAX, 0.0),
            (1.0, 1.0, 1.0, f64::INFINITY),
            (1.0, f64::INFINITY, 1.0, 0.0),
            (f64::INFINITY, 1.0, 1.0, 0.0),
        ] {
            let means = [1.0, mean, 0.0];
            let factors = [1.0, factor, 1.0];
            let counts = [1.0, count, 1.0];
            let logs = [0.0, log_factor, 0.0];
            let expected = checked_response(1, mean, factor, count, log_factor).unwrap_err();
            let mut output = Vec::new();
            let actual =
                working_response_into(&means, &factors, &counts, &logs, &mut output).unwrap_err();
            assert_eq!(actual.to_string(), expected.to_string());
            assert_eq!(output, [0.0]);
        }
    }
}
