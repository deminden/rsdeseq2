use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use crate::numeric::math::ProfileMath;
/// Combine rough and moments estimates using DESeq2's bounded start shape.
pub fn initial_dispersion_estimates(
    rough_disp: &[f64],
    moments_disp: &[f64],
    min_disp: f64,
    max_disp: f64,
) -> Result<Vec<f64>, DeseqError> {
    if rough_disp.len() != moments_disp.len() {
        return Err(invalid_dimensions(
            "initial dispersion starts",
            rough_disp.len(),
            moments_disp.len(),
        ));
    }
    validate_dispersion_bounds(min_disp, max_disp)?;
    Ok(rough_disp
        .iter()
        .copied()
        .zip(moments_disp.iter().copied())
        .map(|(rough, moments)| {
            if !rough.is_finite() || !moments.is_finite() {
                f64::NAN
            } else {
                rough.min(moments).clamp(min_disp, max_disp)
            }
        })
        .collect())
}

pub(super) fn fit_dispersion_for_gene_with_scratch(
    input: DispersionFitInput<'_>,
    mut scratch: Option<&mut DispersionWorkspace>,
) -> Result<GeneDispersionFitDiagnostics, DeseqError> {
    let options = input.options;
    match (options.precision, options.fit_method) {
        (Precision::Compatible, GeneWiseDispersionFitMethod::Grid) => {
            let (dispersion, evaluations) = grid_search_dispersion_with_scratch(input, scratch)?;
            let last_lp = dispersion_log_posterior_objective(
                DispersionObjectiveInput {
                    precision: options.precision,
                    counts: input.counts,
                    mu: input.mu,
                    design: input.design,
                    use_cox_reid: options.use_cox_reid,
                    prior: None,
                    weights: input.weights,
                    weight_threshold: options.weight_threshold,
                    prepared_cox: CoxReidPreparation {
                        determinant: input.effective_determinant(),
                        ..CoxReidPreparation::default()
                    },
                    count_cache: None,
                    log_terms: None,
                },
                dispersion.ln_p(),
            )?;
            Ok(GeneDispersionFitDiagnostics {
                estimate: dispersion,
                iterations: evaluations,
                converged: true,
                initial_lp: last_lp,
                last_lp,
                root_diagnostics: None,
            })
        }
        _ => {
            let line_search = estimate_dispersion(input, scratch.as_deref_mut())?;
            let mut dispersion = line_search.dispersion;
            if !line_search.converged && dispersion > options.min_disp * 10.0 {
                dispersion = grid_search_dispersion_with_scratch(input, scratch)?.0;
            }
            Ok(GeneDispersionFitDiagnostics {
                estimate: dispersion,
                iterations: line_search.iter,
                converged: line_search.converged,
                initial_lp: line_search.initial_lp,
                last_lp: line_search.last_lp,
                root_diagnostics: line_search.root_diagnostics,
            })
        }
    }
}

/// One gene's dispersion fit for [`line_search_dispersion`] and
/// [`grid_search_dispersion`].
///
/// Without a design the Cox-Reid adjustment is off whatever
/// `options.use_cox_reid` says. Build with [`DispersionFitInput::new`] and the
/// `design`, `prior` and `weights` setters.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct DispersionFitInput<'a> {
    /// One gene's counts.
    pub counts: &'a [u32],
    /// Fitted means for the same samples.
    pub mu: &'a [f64],
    /// Design for the Cox-Reid adjustment.
    pub design: Option<&'a DesignMatrix>,
    /// Starting dispersion for line search. Grid search starts from the bounds.
    pub initial_dispersion: f64,
    /// Optimizer options.
    pub options: GeneWiseDispersionOptions,
    /// Number of samples, for the default upper dispersion bound.
    pub n_samples: usize,
    /// Optional normal prior on log dispersion (MAP fit).
    pub prior: Option<DispersionPrior>,
    /// Optional observation weights.
    pub weights: Option<&'a [f64]>,
    /// Treatment of a Cox-Reid determinant outside the `f64` range.
    pub determinant: CoxReidDeterminant,
}

impl<'a> DispersionFitInput<'a> {
    /// A gene-wise fit without a design, prior or weights.
    pub fn new(
        counts: &'a [u32],
        mu: &'a [f64],
        initial_dispersion: f64,
        options: GeneWiseDispersionOptions,
        n_samples: usize,
    ) -> Self {
        Self {
            counts,
            mu,
            design: None,
            initial_dispersion,
            options,
            n_samples,
            prior: None,
            weights: None,
            determinant: CoxReidDeterminant::default(),
        }
    }

    /// Use this design for the Cox-Reid adjustment.
    pub fn design(mut self, design: &'a DesignMatrix) -> Self {
        self.design = Some(design);
        self
    }

    /// Add a normal prior on log dispersion.
    pub fn prior(mut self, prior: DispersionPrior) -> Self {
        self.prior = Some(prior);
        self
    }

    /// Weight the observations.
    pub fn weights(mut self, weights: &'a [f64]) -> Self {
        self.weights = Some(weights);
        self
    }

    /// Converged fits always use the logarithm.
    pub(super) fn effective_determinant(&self) -> CoxReidDeterminant {
        if self.options.precision == Precision::Converged {
            CoxReidDeterminant::Logarithm
        } else {
            self.determinant
        }
    }

    /// Choose how to treat a Cox-Reid determinant outside the `f64` range.
    pub fn determinant(mut self, determinant: CoxReidDeterminant) -> Self {
        self.determinant = determinant;
        self
    }
}

#[derive(Clone, Copy)]
pub(super) struct DispersionObjectiveInput<'a> {
    pub(super) precision: Precision,
    pub(super) counts: &'a [u32],
    pub(super) mu: &'a [f64],
    pub(super) design: Option<&'a DesignMatrix>,
    pub(super) use_cox_reid: bool,
    pub(super) prior: Option<DispersionPrior>,
    pub(super) weights: Option<&'a [f64]>,
    pub(super) weight_threshold: f64,
    pub(super) prepared_cox: CoxReidPreparation<'a>,
    pub(super) count_cache: Option<&'a std::cell::RefCell<super::count_cache::CountCache>>,
    /// Logarithms shared by an objective value and the score at one point.
    pub(super) log_terms: Option<&'a std::cell::RefCell<LogTerms>>,
}

pub(crate) struct DispersionSolution {
    pub(crate) dispersion: f64,
    pub(crate) iter: usize,
    pub(crate) root_diagnostics: Option<DispersionRootDiagnostics>,
    pub(super) converged: bool,
    pub(super) log_alpha: f64,
    pub(super) iter_accept: usize,
    pub(super) initial_log_alpha: f64,
    pub(super) initial_lp: f64,
    pub(super) initial_dlp: Option<f64>,
    pub(super) last_lp: f64,
    pub(super) last_change: f64,
}

impl DispersionSolution {
    fn with_trace(
        self,
        objective: DispersionObjectiveInput<'_>,
    ) -> Result<DispersionLineSearchOutput, DeseqError> {
        let initial_dlp = match self.initial_dlp {
            Some(score) => score,
            None => {
                dispersion_log_posterior_derivative_objective(objective, self.initial_log_alpha)?
            }
        };
        let last_dlp = dispersion_log_posterior_derivative_objective(objective, self.log_alpha)?;
        let last_d2lp =
            dispersion_log_posterior_second_derivative_objective(objective, self.log_alpha)?;
        Ok(DispersionLineSearchOutput {
            dispersion: self.dispersion,
            log_alpha: self.log_alpha,
            iter: self.iter + 2 * usize::from(self.root_diagnostics.is_some()),
            iter_accept: self.iter_accept,
            initial_lp: self.initial_lp,
            initial_dlp,
            last_lp: self.last_lp,
            last_dlp,
            last_d2lp,
            last_change: self.last_change,
            converged: self.converged,
            root_diagnostics: self.root_diagnostics,
        })
    }
}

/// Fit one dispersion on the log-dispersion scale.
///
/// Compatible uses Armijo backtracking. Its step and stopping rules were
/// written independently from documentation and checked against black-box
/// runs of DESeq2. Converged maximizes over bounds and bracketed roots.
/// With a prior, Converged uses the initial dispersion as a gene-wise
/// estimate when proposing the first trial within a bracket.
pub fn line_search_dispersion(
    input: DispersionFitInput<'_>,
) -> Result<DispersionLineSearchOutput, DeseqError> {
    solve_dispersion(input, None, DispersionSolution::with_trace)
}

pub(crate) fn estimate_dispersion(
    input: DispersionFitInput<'_>,
    scratch: Option<&mut DispersionWorkspace>,
) -> Result<DispersionSolution, DeseqError> {
    solve_dispersion(input, scratch, |estimate, _| Ok(estimate))
}

fn solve_dispersion<T>(
    input: DispersionFitInput<'_>,
    scratch: Option<&mut DispersionWorkspace>,
    finish: impl FnOnce(DispersionSolution, DispersionObjectiveInput<'_>) -> Result<T, DeseqError>,
) -> Result<T, DeseqError> {
    let counts = input.counts;
    let mu = input.mu;
    let design = input.design;
    let initial_dispersion = input.initial_dispersion;
    let mut options = input.options;
    let n_samples = input.n_samples;
    let prior = input.prior;
    let weights = input.weights;
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "dispersion line-search mu",
            counts.len(),
            mu.len(),
        ));
    }
    if design.is_none() {
        options.use_cox_reid = false;
    }
    validate_gene_est_options(options)?;
    validate_dispersion_prior(prior)?;
    let max_disp = max_dispersion(options, n_samples);
    validate_dispersion_bounds(options.min_disp, max_disp)?;
    if !initial_dispersion.is_finite() || initial_dispersion <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "initial dispersion",
            Requirement::FiniteAndPositive,
        ));
    }

    let products = prepare_unweighted_cox_reid_design(design, weights, options.use_cox_reid);
    let mut local = DispersionWorkspace::default();
    let workspace = scratch.unwrap_or(&mut local);
    workspace.log_terms.get_mut().clear();
    workspace.dense.get_mut().clear();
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
    let estimate = if options.precision == Precision::Converged {
        super::root::maximize_dispersion(
            objective,
            options.min_disp,
            max_disp,
            initial_dispersion,
            &workspace.counts,
        )?
    } else {
        super::compatible::armijo_search(objective, options, initial_dispersion, max_disp)?
    };
    finish(estimate, objective)
}
