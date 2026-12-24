//! Two-pass fallback grid for Compatible dispersion fitting.

use super::*;
use crate::numeric::math::ProfileMath;

/// Fit one dispersion by DESeq2's two-pass grid search on log dispersion
/// (`fitDispGridWrapper`); returns the dispersion and the number of
/// objective evaluations.
pub fn grid_search_dispersion(input: DispersionFitInput<'_>) -> Result<(f64, usize), DeseqError> {
    grid_search_dispersion_with_scratch(input, None)
}

pub(crate) fn grid_search_dispersion_with_scratch(
    input: DispersionFitInput<'_>,
    scratch: Option<&mut DispersionWorkspace>,
) -> Result<(f64, usize), DeseqError> {
    let counts = input.counts;
    let mu = input.mu;
    let design = input.design;
    let mut options = input.options;
    let n_samples = input.n_samples;
    let prior = input.prior;
    let weights = input.weights;
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "dispersion grid mu",
            counts.len(),
            mu.len(),
        ));
    }
    if design.is_none() {
        options.use_cox_reid = false;
    }
    validate_gene_est_options(options)?;
    validate_dispersion_prior(prior)?;
    if options.use_cox_reid && design.is_none() {
        return Err(DeseqError::UnsupportedFeature {
            feature: "Cox-Reid dispersion fitting requires a design matrix".to_string(),
        });
    }
    let max_disp = max_dispersion(options, n_samples);
    validate_dispersion_bounds(options.min_disp, max_disp)?;
    let products = prepare_unweighted_cox_reid_design(design, weights, options.use_cox_reid);
    let mut local = DispersionWorkspace::default();
    let workspace = scratch.unwrap_or(&mut local);
    workspace.dense.get_mut().clear();
    workspace.log_terms.get_mut().clear();
    let subset = prepare_weighted_cox_reid_subset(input, &mut workspace.subset);
    let objective = DispersionObjectiveInput {
        precision: options.precision,
        counts,
        mu,
        design,
        use_cox_reid: options.use_cox_reid,
        prior,
        weights,
        weight_threshold: options.weight_threshold,
        prepared_cox: CoxReidPreparation {
            products: products.as_deref(),
            subset,
            dense: Some(&workspace.dense),
            determinant: input.effective_determinant(),
        },
        count_cache: None,
        log_terms: Some(&workspace.log_terms),
    };
    let min_log = options.min_disp.ln_p();
    let max_log = max_disp.ln_p();
    let coarse = linspace(min_log, max_log, options.grid_points)?;
    let (best_log, _) = best_log_alpha(objective, &coarse)?;
    let delta =
        checked::try_sub(coarse[1], coarse[0]).nonfinite_at("dispersion grid step", Some(1))?;
    let fine_lower = checked::try_sub(best_log, delta)
        .nonfinite_at("dispersion fine grid lower bound", Some(0))?;
    let fine_upper = checked::try_add(best_log, delta)
        .nonfinite_at("dispersion fine grid upper bound", Some(0))?;
    let fine = linspace(fine_lower, fine_upper, options.grid_points)?;
    let (best_fine_log, _) = best_log_alpha(objective, &fine)?;
    Ok((
        best_fine_log.exp_p().clamp(options.min_disp, max_disp),
        options.grid_points * 2,
    ))
}
fn best_log_alpha(
    objective: DispersionObjectiveInput<'_>,
    grid: &[f64],
) -> Result<(f64, f64), DeseqError> {
    let mut best_log = grid[0];
    let mut best_score = dispersion_log_posterior_objective(objective, best_log)?;
    for log_alpha in grid.iter().copied().skip(1) {
        let score = dispersion_log_posterior_objective(objective, log_alpha)?;
        if score > best_score {
            best_log = log_alpha;
            best_score = score;
        }
    }
    Ok((best_log, best_score))
}

pub(super) fn linspace(start: f64, end: f64, len: usize) -> Result<Vec<f64>, DeseqError> {
    if len == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion grid points".to_string(),
            expected: 1,
            actual: 0,
        });
    }
    if !start.is_finite() || !end.is_finite() {
        return Err(DeseqError::NonFiniteValue {
            context: "dispersion grid endpoint".to_string(),
            index: None,
            value: if start.is_finite() { end } else { start },
        });
    }
    if len == 1 {
        return Ok(vec![start]);
    }
    let span = checked::try_sub(end, start).nonfinite_at("dispersion grid span", Some(0))?;
    let step = span / (len as f64 - 1.0);
    if !step.is_finite() {
        return Err(DeseqError::NonFiniteValue {
            context: "dispersion grid step".to_string(),
            index: None,
            value: step,
        });
    }
    (0..len)
        .map(|idx| {
            let offset = checked::try_mul(step, idx as f64)
                .nonfinite_at("dispersion grid offset", Some(idx))?;
            checked::try_add(start, offset).nonfinite_at("dispersion grid value", Some(idx))
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(DeseqError::from)
}
