use super::converged_likelihood::{
    LikelihoodOrder, dispersion_likelihood, dispersion_likelihood_with_scale,
};
use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
/// DESeq2's log-dispersion prior kernel, omitting additive constants.
pub fn dispersion_prior_log_density(
    log_alpha: f64,
    prior: DispersionPrior,
) -> Result<f64, DeseqError> {
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    validate_dispersion_prior(Some(prior))?;
    let residual = checked::try_sub(log_alpha, prior.log_mean)
        .nonfinite_at("dispersion prior log residual", Some(0))?;
    let residual_square = checked::try_mul(residual, residual)
        .nonfinite_at("dispersion prior log residual square", Some(0))?;
    Ok(-0.5 * residual_square / prior.variance)
}

/// Derivative of the log-dispersion prior kernel with respect to log alpha.
pub fn dispersion_prior_derivative(
    log_alpha: f64,
    prior: DispersionPrior,
) -> Result<f64, DeseqError> {
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    validate_dispersion_prior(Some(prior))?;
    Ok(-(log_alpha - prior.log_mean) / prior.variance)
}

/// Second derivative of the log-dispersion prior kernel with respect to log alpha.
pub fn dispersion_prior_second_derivative(
    log_alpha: f64,
    prior: DispersionPrior,
) -> Result<f64, DeseqError> {
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    validate_dispersion_prior(Some(prior))?;
    Ok(-prior.variance.recip())
}

/// Dispersion log posterior without prior and with optional Cox-Reid correction.
pub fn dispersion_log_posterior(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_with_prior(counts, mu, design, log_alpha, use_cox_reid, None)
}

/// Dispersion log posterior with optional Cox-Reid correction and log-alpha prior.
pub fn dispersion_log_posterior_with_prior(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_with_prior_and_weights(
        counts,
        mu,
        design,
        log_alpha,
        use_cox_reid,
        prior,
        None,
    )
}

/// Dispersion log posterior with optional Cox-Reid correction, log-alpha prior, and weights.
pub fn dispersion_log_posterior_with_prior_and_weights(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_objective(
        DispersionObjectiveInput {
            precision: Precision::Compatible,
            counts,
            mu,
            design,
            use_cox_reid,
            prior,
            weights,
            weight_threshold: GeneWiseDispersionOptions::default().weight_threshold,
            prepared_cox: CoxReidPreparation::default(),
            count_cache: None,
            log_terms: None,
        },
        log_alpha,
    )
}

pub(super) fn dispersion_log_posterior_objective(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    let likelihood = dispersion_likelihood(input, log_alpha, LikelihoodOrder::Value)?;
    let mut posterior = likelihood;
    if input.use_cox_reid {
        let Some(design) = input.design else {
            return Err(DeseqError::UnsupportedFeature {
                feature: "Cox-Reid dispersion objective requires a design matrix".to_string(),
            });
        };
        let adjustment = cox_reid_adjustment_weighted_with_threshold_prepared(
            design,
            input.mu,
            log_alpha,
            input.weights,
            input.weight_threshold,
            input.prepared_cox,
        )?;
        // Only CoxReidDeterminant::Deseq2 returns an infinite adjustment.
        if adjustment.is_infinite() {
            return Ok(adjustment);
        }
        posterior = checked::try_add(posterior, adjustment)
            .nonfinite_at("dispersion log posterior Cox-Reid sum", Some(0))?;
    }
    if let Some(prior) = input.prior {
        Ok(
            checked::try_add(posterior, dispersion_prior_log_density(log_alpha, prior)?)
                .nonfinite_at("dispersion log posterior prior sum", Some(0))?,
        )
    } else {
        Ok(posterior)
    }
}

/// Derivative of the dispersion log posterior with respect to log alpha.
pub fn dispersion_log_posterior_derivative(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_derivative_with_prior(
        counts,
        mu,
        design,
        log_alpha,
        use_cox_reid,
        None,
    )
}

/// Derivative of the dispersion log posterior with an optional log-alpha prior.
pub fn dispersion_log_posterior_derivative_with_prior(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_derivative_with_prior_and_weights(
        counts,
        mu,
        design,
        log_alpha,
        use_cox_reid,
        prior,
        None,
    )
}

/// Derivative of the dispersion log posterior with optional prior and weights.
pub fn dispersion_log_posterior_derivative_with_prior_and_weights(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_derivative_objective(
        DispersionObjectiveInput {
            precision: Precision::Compatible,
            counts,
            mu,
            design,
            use_cox_reid,
            prior,
            weights,
            weight_threshold: GeneWiseDispersionOptions::default().weight_threshold,
            prepared_cox: CoxReidPreparation::default(),
            count_cache: None,
            log_terms: None,
        },
        log_alpha,
    )
}

pub(super) fn dispersion_log_posterior_derivative_objective(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_score(input, log_alpha).map(|(score, _)| score)
}

pub(super) fn dispersion_log_posterior_score(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
) -> Result<(f64, f64), DeseqError> {
    let (mut derivative, mut scale) =
        dispersion_likelihood_with_scale(input, log_alpha, LikelihoodOrder::Score)?;
    if input.use_cox_reid {
        let Some(design) = input.design else {
            return Err(DeseqError::UnsupportedFeature {
                feature: "Cox-Reid dispersion derivative requires a design matrix".to_string(),
            });
        };
        let adjustment = cox_reid_adjustment_derivative_weighted_with_threshold_prepared(
            design,
            input.mu,
            log_alpha,
            input.weights,
            input.weight_threshold,
            input.prepared_cox,
        )?;
        derivative = checked::try_add(derivative, adjustment)
            .nonfinite_at("dispersion log posterior derivative Cox-Reid sum", Some(0))?;
        scale += adjustment.abs();
    }
    if let Some(prior) = input.prior {
        let prior_score = dispersion_prior_derivative(log_alpha, prior)?;
        derivative = checked::try_add(derivative, prior_score)
            .nonfinite_at("dispersion log posterior derivative prior sum", Some(0))?;
        scale += prior_score.abs();
    }
    Ok((derivative, (4.0 * f64::EPSILON) * scale))
}

/// Second derivative of the dispersion log posterior with respect to log alpha.
pub fn dispersion_log_posterior_second_derivative(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_second_derivative_with_prior(
        counts,
        mu,
        design,
        log_alpha,
        use_cox_reid,
        None,
    )
}

/// Second derivative of the dispersion log posterior with an optional log-alpha prior.
pub fn dispersion_log_posterior_second_derivative_with_prior(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
) -> Result<f64, DeseqError> {
    dispersion_posterior_curvature_weighted(
        counts,
        mu,
        design,
        log_alpha,
        use_cox_reid,
        prior,
        None,
    )
}

/// Second derivative of the dispersion log posterior with optional prior and weights.
pub fn dispersion_posterior_curvature_weighted(
    counts: &[u32],
    mu: &[f64],
    design: Option<&DesignMatrix>,
    log_alpha: f64,
    use_cox_reid: bool,
    prior: Option<DispersionPrior>,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    dispersion_log_posterior_second_derivative_objective(
        DispersionObjectiveInput {
            precision: Precision::Compatible,
            counts,
            mu,
            design,
            use_cox_reid,
            prior,
            weights,
            weight_threshold: GeneWiseDispersionOptions::default().weight_threshold,
            prepared_cox: CoxReidPreparation::default(),
            count_cache: None,
            log_terms: None,
        },
        log_alpha,
    )
}

pub(super) fn dispersion_log_posterior_second_derivative_objective(
    input: DispersionObjectiveInput<'_>,
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    let likelihood = dispersion_likelihood(input, log_alpha, LikelihoodOrder::Curvature)?;
    let second_derivative = if input.use_cox_reid {
        let Some(design) = input.design else {
            return Err(DeseqError::UnsupportedFeature {
                feature: "Cox-Reid dispersion second derivative requires a design matrix"
                    .to_string(),
            });
        };
        checked::try_scaled_sum(&[
            likelihood,
            cox_reid_adjustment_second_derivative_weighted_with_threshold_prepared(
                design,
                input.mu,
                log_alpha,
                input.weights,
                input.weight_threshold,
                input.prepared_cox,
            )?,
        ])
        .nonfinite_at(
            "dispersion log posterior second derivative Cox-Reid sum",
            None,
        )?
    } else {
        likelihood
    };
    if let Some(prior) = input.prior {
        Ok(checked::try_scaled_sum(&[
            second_derivative,
            dispersion_prior_second_derivative(log_alpha, prior)?,
        ])
        .nonfinite_at("dispersion log posterior second derivative prior sum", None)?)
    } else {
        Ok(second_derivative)
    }
}
