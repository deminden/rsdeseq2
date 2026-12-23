use super::*;
pub(super) use crate::matrix::DenseMatrix;
pub(super) use crate::numeric::special::{digamma, ln_gamma};
pub(super) use rcompat_numeric::math::dense::{determinant_in_place, try_inverse_in_place};

pub(super) use crate::Precision;
pub(super) use crate::design::DesignMatrix;
pub(super) use crate::errors::{DeseqError, invalid_dimensions};
pub(super) use crate::glm::irls::fit_selected_irls_means;
pub(super) use crate::glm::{GlmInput, IrlsOptions};
pub(super) use crate::math::trigamma;
pub(super) use crate::matrix::CountMatrix;
pub(super) use crate::matrix::RowMajorMatrix;
pub(super) use crate::normalization::Offsets;

/// How the Cox-Reid adjustment treats a determinant outside the `f64` range.
///
/// The determinant of a design with tens of coefficients can overflow or
/// underflow although its logarithm is an ordinary number, for example in a
/// paired design of about 80 pairs. Within the range both choices agree. Only
/// [`Precision::Compatible`] fits use this setting.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
#[non_exhaustive]
pub enum CoxReidDeterminant {
    /// Compute the logarithm from the pivots, so it is correct at any size.
    #[default]
    Logarithm,
    /// Reproduce DESeq2, which continues with an infinite adjustment. Its
    /// dispersions can then be far from the maximum of the objective.
    Deseq2,
}

/// Options for the initial gene-wise dispersion estimator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GeneWiseDispersionOptions {
    /// Minimum final dispersion estimate.
    pub min_disp: f64,
    /// Optional maximum final dispersion estimate. Defaults to `max(10, n_samples)`.
    pub max_disp: Option<f64>,
    /// Lower bound on fitted raw means during dispersion fitting.
    pub min_mu: f64,
    /// Number of points in each log-alpha grid pass.
    pub grid_points: usize,
    /// Apply DESeq2's Cox-Reid log determinant adjustment.
    pub use_cox_reid: bool,
    /// Threshold used by DESeq2 to choose samples for weighted Cox-Reid terms.
    pub weight_threshold: f64,
    /// Dispersion optimizer to use after rough/moments initialization.
    pub fit_method: GeneWiseDispersionFitMethod,
    /// Numerical target for dispersion fitting.
    pub precision: Precision,
    /// DESeq2 Armijo line-search initial step size.
    pub kappa_0: f64,
    /// DESeq2 dispersion log-posterior convergence tolerance.
    pub disp_tol: f64,
    /// Maximum line-search iterations.
    pub maxit: usize,
    /// Number of mean/dispersion alternations for the GLM-mu branch.
    pub niter: usize,
}

impl Default for GeneWiseDispersionOptions {
    fn default() -> Self {
        Self {
            min_disp: 1e-8,
            max_disp: None,
            min_mu: 0.5,
            grid_points: 20,
            use_cox_reid: true,
            weight_threshold: 1e-2,
            fit_method: GeneWiseDispersionFitMethod::LineSearch,
            precision: Precision::Compatible,
            kappa_0: 1.0,
            disp_tol: 1e-6,
            maxit: 100,
            niter: 1,
        }
    }
}

/// Normal prior on `log(alpha)` used by DESeq2's MAP dispersion objective.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DispersionPrior {
    /// Prior mean on the log-dispersion scale.
    pub log_mean: f64,
    /// Prior variance on the log-dispersion scale.
    pub variance: f64,
}

impl DispersionPrior {
    /// Create and validate a log-dispersion prior.
    pub fn new(log_mean: f64, variance: f64) -> Result<Self, DeseqError> {
        let prior = Self { log_mean, variance };
        validate_dispersion_prior(Some(prior))?;
        Ok(prior)
    }
}

/// Optimizer used for fixed-mean gene-wise dispersion estimates.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum GeneWiseDispersionFitMethod {
    /// DESeq2-shaped Armijo line search, with grid fallback for non-converged rows.
    #[default]
    LineSearch,
    /// Two-pass log-alpha grid search.
    Grid,
}

/// Output from the current linear-mu gene-wise dispersion stage.
///
/// All-zero genes are expanded back with `NaN` numeric fields and
/// `converged=false`, mirroring DESeq2's missing-row expansion pattern.
#[derive(Clone, Debug, PartialEq)]
pub struct GeneWiseDispersionOutput {
    /// Gene-wise dispersion estimates, with `NaN` for all-zero rows.
    pub disp_gene_est: Vec<f64>,
    /// Number of objective evaluations used by the grid search.
    pub disp_iter: Vec<usize>,
    /// DESeq2-style rough dispersion starts.
    pub rough_disp: Vec<f64>,
    /// DESeq2-style moments dispersion starts.
    pub moments_disp: Vec<f64>,
    /// Bounded initial dispersion values.
    pub initial_disp: Vec<f64>,
    /// Fitted raw means used for dispersion estimation.
    pub mu: RowMajorMatrix<f64>,
    /// Convergence flags. The grid search is deterministic and marks fitted
    /// non-all-zero genes as converged; line search follows DESeq2's
    /// `dispIter < maxit & dispIter != 1` convergence shape.
    pub converged: Vec<bool>,
    /// Converged optimizer routes by gene. All-zero rows have no route.
    pub root_diagnostics: Option<Vec<Option<DispersionRootDiagnostics>>>,
}

/// Diagnostics from one DESeq2-shaped dispersion line search.
#[derive(Clone, Debug, PartialEq)]
pub struct DispersionLineSearchOutput {
    /// Estimated dispersion on the alpha scale.
    pub dispersion: f64,
    /// Estimated dispersion on the log-alpha scale.
    pub log_alpha: f64,
    /// Compatible line-search iterations or Converged score evaluations.
    pub iter: usize,
    /// Number of accepted line-search proposals.
    pub iter_accept: usize,
    /// Initial objective value.
    pub initial_lp: f64,
    /// Initial derivative with respect to log alpha.
    pub initial_dlp: f64,
    /// Final objective value.
    pub last_lp: f64,
    /// Final derivative with respect to log alpha.
    pub last_dlp: f64,
    /// Final second derivative with respect to log alpha.
    pub last_d2lp: f64,
    /// Final accepted objective change, or `-1` if no step was accepted.
    pub last_change: f64,
    /// DESeq2-style convergence flag.
    pub converged: bool,
    /// Bound or stationary-point selection for the Converged optimizer.
    pub root_diagnostics: Option<DispersionRootDiagnostics>,
}

/// Where the Converged dispersion objective was maximized.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DispersionRootRoute {
    /// The smallest allowed dispersion.
    LowerBound,
    /// The largest allowed dispersion.
    UpperBound,
    /// A stationary point inside the dispersion bounds.
    Interior,
}

/// Route information from the Converged dispersion optimizer.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct DispersionRootDiagnostics {
    /// Location of the selected maximum.
    pub route: DispersionRootRoute,
    /// Number of interior stationary points located by the scan and refinement.
    pub stationary_points: u32,
}

/// Borrowed inputs for gene-wise dispersion estimation.
#[derive(Clone, Copy, Debug)]
pub struct GeneWiseDispersionInput<'a> {
    /// Raw count matrix.
    pub counts: &'a CountMatrix,
    /// Design matrix generated by R or caller code.
    pub design: &'a DesignMatrix,
    /// Positive sample size factors.
    pub size_factors: &'a [f64],
    /// Optional gene/sample normalization factors, which preempt size factors.
    pub normalization_factors: Option<&'a RowMajorMatrix<f64>>,
    /// Counts normalized by size factors or normalization factors.
    pub normalized_counts: &'a RowMajorMatrix<f64>,
    /// Per-gene base means.
    pub base_mean: &'a [f64],
    /// Per-gene base variances.
    pub base_var: &'a [f64],
    /// Per-gene all-zero flags.
    pub all_zero: &'a [bool],
    /// Optional row-normalized observation weights.
    pub observation_weights: Option<&'a RowMajorMatrix<f64>>,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct GeneDispersionFitDiagnostics {
    pub(super) estimate: f64,
    pub(super) iterations: usize,
    pub(super) converged: bool,
    pub(super) initial_lp: f64,
    pub(super) last_lp: f64,
    pub(super) root_diagnostics: Option<DispersionRootDiagnostics>,
}
