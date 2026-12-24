use super::converged_covariance::ConvergedCovarianceScratch;
use super::*;
use crate::glm::nb::nbinom_log_likelihood_weighted;
// Bounded-optimizer fallback, starting values and acceptance checks.

/// Mutable outputs of one refitted row.
struct RefitRow<'a> {
    beta: &'a mut [f64],
    beta_se: Option<&'a mut [f64]>,
    optim_start: Option<&'a mut [f64]>,
    covariance: Option<&'a mut [f64]>,
    mu: &'a mut [f64],
}

struct RefitStatus {
    converged: bool,
    iterations: usize,
    start_objective: f64,
    objective: f64,
    gradient_norm: f64,
    log_like: f64,
}

struct RefitScratch {
    objective: BetaObjectiveScratch,
    r_optim: ROptimScratch,
    inference_mu: Vec<f64>,
    working_weights: Vec<f64>,
    scaled_factors: Vec<f64>,
    covariance: CovarianceScratch,
    converged_covariance: ConvergedCovarianceScratch,
}

impl RefitScratch {
    fn new(x: &DenseMatrix, scale_offsets: bool) -> Result<Self, DeseqError> {
        let (samples, coefficients) = x.shape();
        Ok(Self {
            objective: BetaObjectiveScratch::new(coefficients)?,
            r_optim: ROptimScratch::new(x),
            inference_mu: try_filled_vec(samples, 0.0, "IRLS refit inference means")?,
            working_weights: try_alloc_matrix(samples, 1, "IRLS refit working weights")?,
            scaled_factors: try_alloc_matrix(
                if scale_offsets { samples } else { 0 },
                1,
                "IRLS refit scaled offsets",
            )?,
            covariance: CovarianceScratch::default(),
            converged_covariance: ConvergedCovarianceScratch::default(),
        })
    }
}

/// The chunks of `values` that belong to the ascending `rows`, or `None` for
/// each row when the buffer is not retained.
fn selected_chunks<'a>(
    values: &'a mut [f64],
    width: usize,
    rows: &'a [usize],
) -> impl Iterator<Item = Option<&'a mut [f64]>> {
    let mut chunks = values.chunks_exact_mut(width.max(1));
    let mut next = 0;
    rows.iter().map(move |&row| {
        let chunk = chunks.nth(row - next);
        next = row + 1;
        chunk
    })
}

/// Refit the ascending `rows` with the bounded optimizer. Rows are independent
/// and run on the current worker pool; an error is that of the lowest row.
#[allow(clippy::too_many_arguments)]
pub(super) fn refit_optim_fallback_rows<const SELECTED: bool>(
    rows: &[usize],
    beta_values: &mut [f64],
    beta_var_values: &mut [f64],
    beta_optim_start_values: &mut [f64],
    beta_covariance_values: &mut [f64],
    mu_values: &mut [f64],
    diagnostics: Option<&mut FitDiagnostics>,
    input: OptimFallbackInput<'_, SELECTED>,
) -> Result<(), DeseqError> {
    let p = input.x.ncols();
    let n = input.x.nrows();
    let control = optim_fallback_control(p, input.options.optim_maxit, input.options.optim_tol);
    let mut outputs = try_alloc_matrix(rows.len(), 1, "IRLS refit rows")?;
    for ((((beta, beta_se), optim_start), covariance), mu) in selected_chunks(beta_values, p, rows)
        .zip(selected_chunks(beta_var_values, p, rows))
        .zip(selected_chunks(beta_optim_start_values, p, rows))
        .zip(selected_chunks(beta_covariance_values, p * p, rows))
        .zip(selected_chunks(mu_values, n, rows))
    {
        let (Some(beta), Some(mu)) = (beta, mu) else {
            return Err(crate::errors::invariant("IRLS refit row"));
        };
        outputs.push(RefitRow {
            beta,
            beta_se,
            optim_start,
            covariance,
            mu,
        });
    }
    let mut statuses = try_alloc_matrix(rows.len(), 1, "IRLS refit status")?;
    // The optimizer work per row varies a lot, so rows are claimed one by one.
    rows.par_iter()
        .zip(outputs)
        .with_max_len(1)
        .map_init(
            || None,
            |scratch, (&gene, output)| refit_row(scratch, gene, output, &control, input),
        )
        .collect_into_vec(&mut statuses);
    let mut diagnostics = diagnostics;
    for (&gene, status) in rows.iter().zip(statuses) {
        let status = status?;
        if let Some(diagnostics) = &mut diagnostics {
            diagnostics.beta_converged[gene] = status.converged;
            diagnostics.beta_optim_iter[gene] = status.iterations as f64;
            diagnostics.beta_optim_start_objective[gene] = status.start_objective;
            diagnostics.beta_optim_objective[gene] = status.objective;
            diagnostics.beta_optim_gradient_norm[gene] = status.gradient_norm;
            diagnostics.refit_log_like.push(status.log_like);
        }
    }
    Ok(())
}

fn refit_row<const SELECTED: bool>(
    scratch: &mut Option<RefitScratch>,
    gene: usize,
    output: RefitRow<'_>,
    control: &OptimControl,
    input: OptimFallbackInput<'_, SELECTED>,
) -> Result<RefitStatus, DeseqError> {
    let p = input.x.ncols();
    let lower = -input.options.max_beta_abs;
    let upper = input.options.max_beta_abs;
    let smooth = input.options.precision == Precision::Converged;
    let scratch = match scratch {
        Some(scratch) => scratch,
        None => scratch.insert(RefitScratch::new(
            input.x,
            input.rows.offset_scales.is_some(),
        )?),
    };
    let source_gene = input.rows.source(gene);
    let counts_row = input.rows.input.counts.row(source_gene)?;
    let nf = input.rows.factors(gene, &mut scratch.scaled_factors)?;
    let weight_row = input.rows.weights(source_gene)?;
    let dispersion = input.rows.input.dispersions[source_gene];
    let beta_start = optim_start_beta_log2(
        &*output.beta,
        input.x,
        counts_row,
        nf,
        input.options.max_beta_abs,
    )?;
    let beta_input = BetaOptimInput {
        x: input.x,
        counts: counts_row,
        nf,
        dispersion,
        weights: weight_row,
        ridge_lambda: input.ridge_lambda,
    };
    let mut objective = scratch.objective.for_row(beta_input);
    let mut r_objective = scratch.r_optim.for_row(&beta_input);
    let start_objective = if input.options.r_optim_compat {
        r_objective.value(&beta_start)?
    } else {
        objective.value(&beta_start)?
    };
    let direct = if smooth {
        let mut solution = BoundedOptimizationOutput {
            parameters: beta_start.clone(),
            value: start_objective,
            converged: false,
            iterations: 0,
        };
        polish_beta_log2(&mut objective, &mut solution, input.options.optim_maxit)?;
        solution.converged.then_some(solution)
    } else {
        None
    };
    let mut solution = match direct {
        Some(solution) => solution,
        None => {
            let mut solution = minimize_beta_log2(
                &mut objective,
                &beta_start,
                (lower, upper),
                control,
                input.options.r_optim_compat,
                &mut r_objective,
            )?;
            if smooth {
                polish_beta_log2(&mut objective, &mut solution, input.options.optim_maxit)?;
            }
            solution
        }
    };
    if smooth && input.options.r_optim_compat {
        solution.value = r_objective.value(&solution.parameters)?;
    }
    let final_gradient = objective.gradient(&solution.parameters)?;
    let gradient_bounds = if smooth {
        (f64::NEG_INFINITY, f64::INFINITY)
    } else {
        (lower, upper)
    };
    let final_gradient_norm = projected_gradient_norm(
        &solution.parameters,
        final_gradient,
        gradient_bounds.0,
        gradient_bounds.1,
    )
    .unwrap_or(f64::NAN);

    let mu_row = &mut *output.mu;
    fitted_mu_log2_unfloored_into(input.x, &solution.parameters, nf, mu_row)?;
    let (inference_means, sparse) = if smooth {
        (&*mu_row, mu_row.iter().any(|&mu| mu < input.options.min_mu))
    } else {
        for (value, mu) in scratch.inference_mu.iter_mut().zip(mu_row.iter().copied()) {
            *value = mu.max(input.options.min_mu);
        }
        (scratch.inference_mu.as_slice(), false)
    };
    working_weights_into(
        inference_means,
        dispersion,
        weight_row,
        &mut scratch.working_weights,
    )?;
    // Fallback preserves the IRLS leverage for Cook's distance.
    let covariance = if sparse {
        scratch.converged_covariance.covariance(
            input.x,
            &scratch.working_weights,
            input.ridge_lambda,
        )?
    } else {
        covariance_and_hat_diagonal(
            &mut scratch.covariance,
            input.x,
            &scratch.working_weights,
            input.ridge_lambda,
            None,
            input.max_design,
            output.covariance.is_some(),
        )?
    };
    let Some(beta_covariance) = covariance else {
        return Err(DeseqError::UnsupportedFeature {
            feature: "optim fallback covariance is singular".to_string(),
        });
    };

    output.beta.copy_from_slice(&solution.parameters);
    if let Some(start) = output.optim_start {
        start.copy_from_slice(&beta_start);
    }
    if let FitCovariance::Full(covariance) = beta_covariance {
        if let Some(beta_se) = output.beta_se {
            for (col, value) in beta_se.iter_mut().enumerate() {
                *value = checked_log2_standard_error(
                    covariance[(col, col)],
                    gene * p + col,
                    "optim fallback beta standard error",
                )?;
            }
        }
        retain_covariance_on_log2_scale(
            covariance,
            output.covariance,
            gene * p * p,
            "optim fallback beta covariance log2 scale",
        )?;
    }
    // DESeq2 updates beta, SE, mu, and log-likelihood after L-BFGS-B
    // fallback, but preserves the original IRLS hat diagonals returned by
    // fitBetaWrapper. Cook's replacement relies on that pre-optim leverage.
    let likelihood =
        nbinom_log_likelihood_weighted(counts_row, inference_means, dispersion, weight_row)?;
    Ok(RefitStatus {
        converged: solution.converged,
        iterations: solution.iterations,
        start_objective,
        objective: solution.value,
        gradient_norm: final_gradient_norm,
        log_like: likelihood,
    })
}

pub(super) fn optim_start_beta_log2(
    current_beta_log2: &[f64],
    x: &DenseMatrix,
    counts: &[u32],
    nf: &[f64],
    bound: f64,
) -> Result<Vec<f64>, DeseqError> {
    if current_beta_log2
        .iter()
        .copied()
        .all(|value| value.is_finite() && value.abs() < bound)
    {
        return Ok(current_beta_log2.to_vec());
    }

    let y = counts.iter().copied().map(f64::from).collect::<Vec<_>>();
    Ok(initial_beta(x, &y, nf)?
        .into_iter()
        .map(|value| (value / std::f64::consts::LN_2).clamp(-bound, bound))
        .collect())
}

#[derive(Clone, Copy)]
pub(super) struct BetaOptimInput<'a> {
    pub(super) x: &'a DenseMatrix,
    pub(super) counts: &'a [u32],
    pub(super) nf: &'a [f64],
    pub(super) dispersion: f64,
    pub(super) weights: Option<&'a [f64]>,
    pub(super) ridge_lambda: &'a [f64],
}

#[cfg(test)]
pub(super) fn minimize_beta_log2_lbfgsb(
    input: BetaOptimInput<'_>,
    start: &[f64],
    lower: f64,
    upper: f64,
    maxit: usize,
    gradient_tol: f64,
    r_optim_compat: bool,
) -> Result<BoundedOptimizationOutput, DeseqError> {
    let mut scratch = BetaObjectiveScratch::new(input.x.ncols())?;
    let mut r_optim = ROptimScratch::new(input.x);
    minimize_beta_log2(
        &mut scratch.for_row(input),
        start,
        (lower, upper),
        &optim_fallback_control(start.len(), maxit, gradient_tol),
        r_optim_compat,
        &mut r_optim.for_row(&input),
    )
}

fn minimize_beta_log2(
    evaluation: &mut BetaObjective<'_, '_>,
    start: &[f64],
    (lower, upper): (f64, f64),
    control: &OptimControl,
    r_optim_compat: bool,
    r_objective: &mut ROptimRow<'_, '_>,
) -> Result<BoundedOptimizationOutput, DeseqError> {
    let mut evaluator = RefCell::new(evaluation);
    let r_objective = RefCell::new(r_objective);
    let parameters = start
        .iter()
        .copied()
        .map(|value| value.clamp(lower, upper))
        .collect::<Vec<_>>();
    let start_parameters = parameters.clone();
    let deferred_error = RefCell::new(None);
    let mut objective = |beta: &[f64]| match if r_optim_compat {
        r_objective.borrow_mut().value(beta)
    } else {
        evaluator.borrow_mut().value(beta)
    } {
        Ok(value) => value,
        Err(error) => {
            deferred_error.borrow_mut().get_or_insert(error);
            1.0e300
        }
    };
    let start_value = if r_optim_compat {
        r_objective.borrow_mut().value(&parameters)?
    } else {
        evaluator.borrow_mut().value(&parameters)?
    };
    let bounds = Bounds::new(vec![lower; parameters.len()], vec![upper; parameters.len()])
        .map_err(|error| DeseqError::UnsupportedFeature {
            feature: format!("optim fallback L-BFGS-B bounds failed: {error}"),
        })?;
    let solution = if r_optim_compat {
        let numeric_fit = if crate::numeric_profile() == crate::NumericProfile::Portable {
            let mut gradient = |beta: &[f64]| match r_objective.borrow_mut().centered_gradient(
                beta,
                lower,
                upper,
                &control.ndeps,
            ) {
                Ok(gradient) => gradient,
                Err(error) => {
                    deferred_error.borrow_mut().get_or_insert(error);
                    vec![0.0; beta.len()]
                }
            };
            optim_lbfgsb_with_gradient(
                parameters.clone(),
                bounds.clone(),
                &mut objective,
                &mut gradient,
                control.clone(),
            )
        } else {
            optim_lbfgsb(
                parameters.clone(),
                bounds.clone(),
                &mut objective,
                control.clone(),
            )
        };
        let numeric = match numeric_fit {
            Ok(solution) => solution,
            Err(error) => {
                return Err(DeseqError::UnsupportedFeature {
                    feature: format!("optim fallback L-BFGS-B failed: {error}"),
                });
            }
        };
        let mut chosen = numeric;
        let mut analytic_objective =
            |beta: &[f64]| evaluator.borrow_mut().value(beta).unwrap_or(1.0e300);
        let mut analytic_gradient = |beta: &[f64]| {
            evaluator
                .borrow_mut()
                .gradient(beta)
                .map(<[f64]>::to_vec)
                .unwrap_or_else(|_| vec![0.0; beta.len()])
        };
        if !chosen.is_success()
            && let Ok(mut analytic) = optim_lbfgsb_with_gradient(
                parameters,
                bounds,
                &mut analytic_objective,
                &mut analytic_gradient,
                control.clone(),
            )
        {
            let numeric_reduced = evaluator.borrow_mut().value(&chosen.par)?;
            let analytic_reduced = evaluator.borrow_mut().value(&analytic.par)?;
            if analytic.is_success()
                && !r_optim_candidate_within_analytic_tolerance(
                    numeric_reduced,
                    analytic_reduced,
                    control.factr,
                )
                && r_optim_candidates_materially_disagree(
                    &chosen.par,
                    &analytic.par,
                    &control.ndeps,
                    &control.parscale,
                )
            {
                analytic.value = r_objective.borrow_mut().value(&analytic.par)?;
                chosen = analytic;
            }
        }
        Ok(chosen)
    } else {
        let mut gradient = |beta: &[f64]| match evaluator.borrow_mut().gradient(beta) {
            Ok(gradient) => gradient.to_vec(),
            Err(error) => {
                deferred_error.borrow_mut().get_or_insert(error);
                vec![0.0; beta.len()]
            }
        };
        optim_lbfgsb_with_gradient(
            parameters,
            bounds,
            &mut objective,
            &mut gradient,
            control.clone(),
        )
    }
    .map_err(|error| DeseqError::UnsupportedFeature {
        feature: format!("optim fallback L-BFGS-B failed: {error}"),
    })?;
    if let Some(error) = deferred_error.into_inner() {
        return Err(error);
    }
    let final_gradient = evaluator.get_mut().gradient(&solution.par)?;
    let final_gradient_norm = projected_gradient_norm(&solution.par, final_gradient, lower, upper);
    let converged_by_gradient = final_gradient_norm
        .is_some_and(|norm| norm <= control.pgtol.max(1.0e-4) && solution.value.is_finite());
    let converged = solution.is_success() || converged_by_gradient;
    let iterations = solution.gradient_count();
    if !converged && final_gradient_norm.is_some_and(|norm| norm > 0.1) {
        return Ok(BoundedOptimizationOutput {
            parameters: start_parameters,
            value: start_value,
            converged: false,
            iterations,
        });
    }
    Ok(BoundedOptimizationOutput {
        parameters: solution.par,
        value: solution.value,
        converged,
        iterations,
    })
}

pub(super) fn optim_fallback_control(
    dimension: usize,
    maxit: usize,
    gradient_tol: f64,
) -> OptimControl {
    let mut control = OptimControl::default_for_dimension(dimension);
    control.maxit = maxit;
    control.factr = 1.0e7;
    control.pgtol = gradient_tol;
    control.lmm = 5;
    control
}

pub(super) fn r_optim_candidate_within_analytic_tolerance(
    compatible_objective: f64,
    analytic_objective: f64,
    factr: f64,
) -> bool {
    if !compatible_objective.is_finite()
        || !analytic_objective.is_finite()
        || !factr.is_finite()
        || factr < 0.0
    {
        return false;
    }
    // `factr * epsilon` is the L-BFGS-B relative-reduction tolerance. Allow a
    // tenfold band for the deliberately finite-difference-compatible endpoint;
    // beyond it the callback path and analytic solution disagree materially.
    let scale = compatible_objective
        .abs()
        .max(analytic_objective.abs())
        .max(1.0);
    let tolerance = 10.0 * factr * f64::EPSILON * scale;
    compatible_objective <= analytic_objective + tolerance
}

pub(super) fn r_optim_candidates_materially_disagree(
    compatible: &[f64],
    analytic: &[f64],
    ndeps: &[f64],
    parscale: &[f64],
) -> bool {
    if compatible.len() != analytic.len()
        || compatible.len() != ndeps.len()
        || compatible.len() != parscale.len()
    {
        return true;
    }
    compatible
        .iter()
        .zip(analytic)
        .zip(ndeps.iter().zip(parscale))
        .any(|((&r_value, &analytic_value), (&step, &scale))| {
            let resolution = step * scale;
            !r_value.is_finite()
                || !analytic_value.is_finite()
                || !resolution.is_finite()
                || resolution <= 0.0
                || (r_value - analytic_value).abs() > 10.0 * resolution
        })
}
