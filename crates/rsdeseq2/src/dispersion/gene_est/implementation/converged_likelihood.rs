//! Cancellation-resistant negative-binomial terms for Converged dispersion fits.

use super::count_cache::{CountTerm, CountTerms};
use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use crate::numeric::gamma_difference::GammaDifferences;
use crate::numeric::math::ProfileMath;
use crate::probability::log1pmx;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum LikelihoodOrder {
    Value,
    Score,
    Curvature,
}

pub(super) fn dispersion_likelihood(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
    order: LikelihoodOrder,
) -> Result<f64, DeseqError> {
    dispersion_likelihood_with_scale(input, log_alpha, order).map(|(value, _)| value)
}

pub(super) fn dispersion_likelihood_with_scale(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
    order: LikelihoodOrder,
) -> Result<(f64, f64), DeseqError> {
    if input.precision == Precision::Compatible {
        let (counts, mu, weights) = (input.counts, input.mu, input.weights);
        return match order {
            LikelihoodOrder::Value => {
                likelihood_kernel(counts, mu, log_alpha, weights, input.log_terms)
            }
            LikelihoodOrder::Score => score_kernel(counts, mu, log_alpha, weights, input.log_terms),
            LikelihoodOrder::Curvature => {
                dispersion_nb_kernel_curvature_weighted(counts, mu, log_alpha, weights)
            }
        }
        .map(|value| (value, value.abs()));
    }

    if input.counts.len() != input.mu.len() {
        return Err(invalid_dimensions(
            "dispersion objective mu",
            input.counts.len(),
            input.mu.len(),
        ));
    }
    validate_observation_weight_slice(
        input.weights,
        input.counts.len(),
        "dispersion objective weights",
    )?;
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    let alpha = log_alpha.exp_p();
    let shape = alpha.recip();
    if !shape.is_finite() || shape <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "inverse dispersion",
            Requirement::FiniteAndPositive,
        ));
    }

    match converged_sums::<false>(input, shape, alpha, order) {
        Ok(sums) if sums.0.is_finite() => Ok(sums),
        _ => converged_sums::<true>(input, shape, alpha, order),
    }
}

fn converged_sums<const CHECKED: bool>(
    input: DispersionObjectiveInput<'_>,
    shape: f64,
    alpha: f64,
    order: LikelihoodOrder,
) -> Result<(f64, f64), DeseqError> {
    let mut total = 0.0;
    let mut rounding = 0.0;
    let mut scale = 0.0;
    let mut count_cache = input.count_cache.map(std::cell::RefCell::borrow_mut);
    let mut at = AtDispersion {
        shape,
        alpha,
        log_shape: shape.ln_p(),
        differences: GammaDifferences::new(shape),
    };
    for (sample, (&count, &mu)) in input.counts.iter().zip(input.mu).enumerate() {
        validate_positive_mu(mu, sample)?;
        let weight = input.weights.map_or(1.0, |weights| weights[sample]);
        let counts = count_cache
            .as_mut()
            .map_or_else(CountTerms::default, |cache| cache.sample(sample, shape));
        let (term, magnitude) = sample_likelihood(count, mu, order, counts, &mut at);
        let weighted = if CHECKED {
            checked::try_mul(weight, term)
                .nonfinite_at("dispersion objective weighted term", Some(sample))?
        } else {
            weight * term
        };
        let adjusted = weighted - rounding;
        let next = if CHECKED {
            checked::try_add(total, adjusted)
                .nonfinite_at("dispersion objective sum", Some(sample))?
        } else {
            total + adjusted
        };
        rounding = (next - total) - adjusted;
        total = next;
        scale += weight * magnitude;
    }
    Ok((total, scale))
}

/// What the samples of a gene share at one dispersion.
struct AtDispersion {
    shape: f64,
    alpha: f64,
    log_shape: f64,
    differences: GammaDifferences,
}

fn sample_likelihood(
    count: u32,
    mu: f64,
    order: LikelihoodOrder,
    mut terms: CountTerms<'_>,
    at: &mut AtDispersion,
) -> (f64, f64) {
    let AtDispersion {
        shape,
        alpha,
        log_shape,
        ref mut differences,
    } = *at;
    let y = f64::from(count);
    let v = mu * alpha;
    if order == LikelihoodOrder::Value {
        let centered_gamma = if y <= 0.125 * shape {
            terms.value(CountTerm::CenteredLogGamma, || {
                differences.centered_ln_gamma(count)
            })
        } else {
            let difference = terms.value(CountTerm::LogGamma, || differences.ln_gamma(count));
            (-y).mul_add(log_shape, difference)
        };
        return ((-(shape + y)).mul_add(v.ln_1p_p(), centered_gamma), 0.0);
    }

    let inverse = (1.0 + v).recip();
    let residual = y - mu;
    let denominator = shape + mu;
    let delta = residual / denominator;
    if denominator.is_finite() && delta.abs() <= 0.5 {
        let log_remainder = log1pmx(delta);
        let gamma_remainder = terms.value(CountTerm::DigammaIntegral, || {
            differences.digamma_integral(count)
        });
        let score = shape * (gamma_remainder - log_remainder);
        if order == LikelihoodOrder::Score {
            return (score, shape * (log_remainder.abs() + gamma_remainder.abs()));
        }
        let gamma = terms.value(CountTerm::TrigammaIntegral, || {
            differences.trigamma_integral(count)
        }) * shape;
        let mean_term = delta * delta * inverse / (1.0 + delta);
        return (shape.mul_add(gamma + mean_term, -score), 0.0);
    }
    let log_mean = v.ln_1p_p();
    let q = v * inverse;
    let digamma = terms.value(CountTerm::Digamma, || differences.digamma(count));
    let log_minus_digamma = log_mean - digamma;
    let remainder = residual * inverse;
    let score = shape.mul_add(log_minus_digamma, remainder);
    if order == LikelihoodOrder::Score {
        return (
            score,
            shape.mul_add(log_mean.abs() + digamma.abs(), remainder.abs()),
        );
    }
    let trigamma = terms.value(CountTerm::Trigamma, || differences.trigamma(count));
    let gamma = (trigamma * shape) * shape;
    (
        residual.mul_add(-q * inverse, gamma + shape * (q - log_minus_digamma)),
        0.0,
    )
}
