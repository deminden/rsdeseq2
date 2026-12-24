use super::*;
use crate::numeric::math::ProfileMath;
// Per-gene IRLS iterations and scratch reuse.

pub(super) struct IrlsScratch {
    counts: Vec<f64>,
    scaled_factors: Vec<f64>,
    log_offsets: Vec<f64>,
    fitted_means: Vec<f64>,
    weights: Vec<f64>,
    response: Vec<f64>,
    gamma_terms: Vec<f64>,
    coefficients: Vec<f64>,
    previous_coefficients: Vec<f64>,
    least_squares: LeastSquaresScratch,
    covariance: CovarianceScratch,
    predictors: Vec<f64>,
}

impl IrlsScratch {
    fn new(
        samples: usize,
        coefficients: usize,
        per_cell_offsets: bool,
        scale_offsets: bool,
    ) -> Result<Self, DeseqError> {
        Ok(Self {
            counts: try_alloc_matrix(samples, 1, "IRLS count scratch")?,
            scaled_factors: try_alloc_matrix(
                if scale_offsets { samples } else { 0 },
                1,
                "IRLS scaled offset scratch",
            )?,
            log_offsets: try_alloc_matrix(
                if per_cell_offsets { samples } else { 0 },
                1,
                "IRLS log offset scratch",
            )?,
            fitted_means: try_alloc_matrix(samples, 1, "IRLS fitted mean scratch")?,
            weights: try_alloc_matrix(samples, 1, "IRLS weight scratch")?,
            response: try_alloc_matrix(samples, 1, "IRLS response scratch")?,
            gamma_terms: try_alloc_matrix(samples, 1, "IRLS gamma term scratch")?,
            coefficients: try_zero_vector(coefficients, "IRLS coefficient scratch")?,
            previous_coefficients: Vec::new(),
            least_squares: LeastSquaresScratch::default(),
            covariance: CovarianceScratch::default(),
            predictors: Vec::new(),
        })
    }
}

pub(super) fn fit_fixed_dispersion_irls_row<const SELECTED: bool>(
    scratch: &mut Option<IrlsScratch>,
    input: IrlsRowInput<'_, SELECTED>,
    mut output: IrlsRowOutput<'_>,
) -> Result<IrlsRowStatus, DeseqError> {
    let gene = input.gene;
    let source_gene = input.rows.source(gene);
    let count_row = input.rows.input.counts.row(source_gene)?;
    if count_row.iter().all(|&count| count == 0) {
        return Err(DeseqError::AllZeroGene { gene, source_gene });
    }
    let scratch = match scratch {
        Some(scratch) => scratch,
        None => scratch.insert(IrlsScratch::new(
            count_row.len(),
            input.x.ncols(),
            input.shared_log_offsets.is_none(),
            input.rows.offset_scales.is_some(),
        )?),
    };
    let IrlsScratch {
        counts: y,
        scaled_factors,
        log_offsets,
        fitted_means: mu,
        weights: w,
        response: z,
        gamma_terms,
        coefficients: beta,
        previous_coefficients: previous_beta,
        least_squares,
        covariance: covariance_scratch,
        predictors,
    } = scratch;
    y.clear();
    y.extend(count_row.iter().copied().map(f64::from));
    let nf = input.rows.factors(gene, scaled_factors)?;
    let log_nf = match input.shared_log_offsets {
        Some(shared) => shared,
        None => {
            log_offsets.clear();
            log_offsets.extend(nf.iter().copied().map(f64::ln_p));
            log_offsets.as_slice()
        }
    };
    let weight_row = input.rows.weights(source_gene)?;
    let dispersion = input.rows.input.dispersions[source_gene];
    let mut fitted_from = |beta: &[f64], min_mu: Option<f64>, mu: &mut Vec<f64>| {
        let shared = SharedMeans {
            rows: input.mean_rows,
            predictors: Some(match input.design_rows {
                DesignRows::Repeated(rows) => Predictors::Repeated(rows, &mut *predictors),
                DesignRows::Separate(columns) => Predictors::Separate(columns, &mut *predictors),
            }),
        };
        fitted_mu_into(input.x, beta, nf, min_mu, Some(log_nf), shared, mu)
    };
    let min_mu = Some(input.options.min_mu);
    let seeded =
        input
            .rows
            .initialize_from_previous(source_gene, input.options.max_beta_abs, beta)?;
    if !seeded || fitted_from(beta, min_mu, mu).is_err() {
        input.initial_beta.initialize(y, nf, z, beta)?;
        fitted_from(beta, min_mu, mu)?;
    }
    let refine = input.options.precision == Precision::Converged;
    let likelihood = FixedDispersionLikelihood::new(
        count_row,
        dispersion,
        source_gene,
        gamma_terms,
        input.options.precision,
    );
    if refine && previous_beta.len() != beta.len() {
        *previous_beta = try_zero_vector(beta.len(), "IRLS previous coefficient scratch")?;
    }
    let mut dev_old = 0.0;
    let mut log_like = 0.0;
    let mut iter = 0_usize;
    let mut converged = false;
    let mut refinement = CoefficientRefinement::default();

    for t in 0..input.options.maxit {
        iter += 1;
        if refine {
            previous_beta.copy_from_slice(beta);
        }
        working_weights_into(mu, dispersion, weight_row, w)?;
        working_response_into(mu, nf, y, log_nf, z)?;
        if !solve_weighted_least_squares(
            least_squares,
            input.x,
            w,
            z,
            input.ridge_lambda,
            input.options.solver,
            beta,
        )? {
            iter = input.options.maxit;
            break;
        }
        if beta
            .iter()
            .any(|value| !value.is_finite() || value.abs() > input.options.max_beta_abs)
        {
            iter = input.options.maxit;
            break;
        }
        fitted_from(beta, min_mu, mu)?;
        log_like = likelihood.log_likelihood(mu, weight_row)?;
        let dev = -2.0 * log_like;
        let Some(conv_test) = irls_deviance_convergence_stat(dev, dev_old) else {
            iter = input.options.maxit;
            break;
        };
        let deviance_passed = t > 0 && conv_test < input.options.beta_tol;
        let should_stop = if refine {
            (deviance_passed && mu.contains(&input.options.min_mu))
                || refinement.finished(deviance_passed, previous_beta, beta)
        } else {
            deviance_passed
        };
        if should_stop {
            converged = true;
            break;
        }
        dev_old = dev;
    }

    if refine
        && converged
        && !mu.contains(&input.options.min_mu)
        && beta.iter().any(|value| value.abs() <= 1e-3)
        && refine_coefficients::<false>(
            BetaOptimInput {
                x: input.x,
                counts: count_row,
                nf,
                dispersion,
                weights: weight_row,
                ridge_lambda: input.ridge_lambda,
            },
            beta,
        )?
    {
        fitted_from(beta, min_mu, mu)?;
    }
    working_weights_into(mu, dispersion, weight_row, w)?;
    let covariance = covariance_and_hat_diagonal(
        covariance_scratch,
        input.x,
        w,
        input.ridge_lambda,
        output.hat.as_deref_mut(),
        input.max_design,
        output.covariance.is_some(),
    )?;

    let singular_covariance = covariance.is_none();
    let variance_positive = write_irls_inference(&mut output, beta, covariance)?;
    if singular_covariance {
        iter = input.options.maxit;
    }
    // Without a mean at the floor, the last iteration already has the final
    // means and their likelihood. Converged keeps its own gamma terms.
    let mut log_like = (converged && !refine).then_some(log_like);
    if log_like.is_none() || mu.iter().any(|&mean| mean <= input.options.min_mu) {
        fitted_from(beta, None, mu)?;
        log_like = log_like.and_then(|_| likelihood.log_likelihood(mu, weight_row).ok());
    }
    output.mu.copy_from_slice(mu);
    let converged = converged && iter < input.options.maxit;
    let refine_floored_fit =
        refine && converged && mu.iter().any(|&value| value <= input.options.min_mu);
    Ok(IrlsRowStatus {
        iter,
        converged,
        log_like,
        refit: refine_floored_fit
            || requires_optim_fallback(
                converged,
                output.beta,
                variance_positive,
                input.options.use_optim,
                input.options.force_optim,
            ),
    })
}

fn write_irls_inference(
    output: &mut IrlsRowOutput<'_>,
    beta: &[f64],
    covariance: Option<FitCovariance<'_>>,
) -> Result<bool, DeseqError> {
    for (col, (out, value)) in output.beta.iter_mut().zip(beta.iter().copied()).enumerate() {
        *out = checked_log2_scale(value, col, "IRLS beta log2 scale")?;
    }
    let variance_positive = match covariance {
        Some(FitCovariance::PositiveDiagonal) => true,
        Some(FitCovariance::Full(covariance)) => {
            if let Some(beta_se) = output.beta_se.as_deref_mut() {
                for (diagonal, out) in beta_se.iter_mut().enumerate() {
                    let value = covariance[(diagonal, diagonal)];
                    *out =
                        checked_log2_standard_error(value, diagonal, "IRLS beta standard error")?;
                }
            }
            retain_covariance_on_log2_scale(
                covariance,
                output.covariance.as_deref_mut(),
                0,
                "IRLS beta covariance log2 scale",
            )?
        }
        None => {
            if let Some(covariance) = output.covariance.as_deref_mut() {
                covariance.fill(f64::NAN);
            }
            // Computing the hat diagonal can fail partway through a row.
            if let Some(hat) = output.hat.as_deref_mut() {
                hat.fill(f64::NAN);
            }
            false
        }
    };
    Ok(variance_positive)
}

#[derive(Default)]
struct CoefficientRefinement {
    best_step: Option<f64>,
    without_improvement: usize,
}

impl CoefficientRefinement {
    fn finished(&mut self, deviance_passed: bool, previous: &[f64], next: &[f64]) -> bool {
        if self.best_step.is_none() && !deviance_passed {
            return false;
        }
        let mut step: f64 = 0.0;
        let mut within_rounding = true;
        for (&old, &new) in previous.iter().zip(next) {
            let change = (new - old).abs();
            step = step.max(change);
            let scale = old.abs().max(new.abs());
            within_rounding &= change <= 8.0 * (scale.next_up() - scale);
        }
        if self.best_step.is_none_or(|best| step < best) {
            self.best_step = Some(step);
            self.without_improvement = 0;
        } else {
            self.without_improvement += 1;
        }
        within_rounding || self.without_improvement >= 2
    }
}

#[cfg(test)]
#[test]
fn irls_working_vectors_reuse_the_worker_capacity() {
    let _ = crate::numeric_profile();
    let mut scratch = IrlsScratch::new(4, 2, false, false).unwrap();
    let factors: [f64; 4] = [1.0, 0.6, 1.25, 1.5];
    let log_factors = factors.map(f64::ln_p);
    let counts = [2.0, 0.0, 3.0, 41.0];
    let weights = [0.0, 1.0, 0.33, 1.0];
    for (means, weights) in [
        ([3.0, 0.5, 1.25, 39.0], None),
        ([1.5, 2.0, 2.75, 29.0], Some(weights.as_slice())),
    ] {
        let ((expected_weights, expected_response), fresh) = crate::test_allocations::count(|| {
            let mut response = Vec::new();
            working_response_into(&means, &factors, &counts, &log_factors, &mut response).unwrap();
            (working_weights(&means, 0.25, weights).unwrap(), response)
        });
        let ((), reused) = crate::test_allocations::count(|| {
            working_weights_into(&means, 0.25, weights, &mut scratch.weights).unwrap();
            working_response_into(
                &means,
                &factors,
                &counts,
                &log_factors,
                &mut scratch.response,
            )
            .unwrap();
        });
        assert_eq!((fresh, reused), (2, 0));
        for (expected, actual) in [
            (&expected_weights, &scratch.weights),
            (&expected_response, &scratch.response),
        ] {
            assert!(
                expected
                    .iter()
                    .map(|x| x.to_bits())
                    .eq(actual.iter().map(|x| x.to_bits()))
            );
        }
    }
}
