//! Errors from mixture and posterior fitting.

pub use rcompat_numeric::errors::ErrorKind;
pub(crate) use rcompat_numeric::errors::{CalculationLocation, Error as NumericError, Requirement};

/// Error returned by a shrinkage computation.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    /// A shared numerical, matrix or validation error.
    Numeric(NumericError),
    /// The design or expression supplied to a likelihood could not be evaluated.
    Formula(Box<rcompat_formula::Error>),

    /// Compiled EM received text for its numeric method control.
    CompiledEmNumericMethodRequired {
        /// Supplied text values, preserving missing values.
        values: Vec<Option<String>>,
    },

    /// An optimizer count control could not be read as a nonnegative integer.
    InvalidOptimizerCount {
        /// Control supplied to the optimizer.
        control: String,
        /// The rejected value.
        value: f64,
    },

    /// A caller passed observation weights to an unweighted EM method.
    WeightedEmRequired {
        /// Number of supplied observation weights.
        weights: usize,
    },

    /// An optimizer input has the wrong number of elements.
    MixtureInputLengthMismatch {
        /// Input whose length was checked.
        input: &'static str,
        /// Expected element count.
        expected: usize,
        /// Actual element count.
        actual: usize,
        /// The original diagnostic text.
        reason: &'static str,
    },

    /// The requested polynomial extrapolation order exceeds the retained support.
    EmPolynomialOrderExceeded {
        /// Requested polynomial order.
        order: usize,
        /// Number of retained components.
        components: usize,
    },

    /// A posterior operation was interrupted by its caller.
    PosteriorCancelled,

    /// Estimated posterior grid work exceeds the configured budget.
    PosteriorGridBudgetExceeded {
        /// Estimated likelihood evaluations required.
        evaluations: usize,
        /// Configured limit.
        limit: usize,
    },

    /// Posterior grid dimensions or work cannot be represented as `usize`.
    PosteriorGridOverflow {
        /// The calculation that overflowed.
        operation: &'static str,
        /// Number of requested grid intervals.
        grid_intervals: usize,
        /// Integration points per nuisance dimension.
        nuisance_points: usize,
        /// Number of model coefficients.
        coefficients: usize,
        /// Number of rows in the query.
        genes: usize,
        /// Whether the query also integrates over parameter uncertainty.
        parameter_uncertainty: bool,
        /// The original diagnostic text.
        reason: &'static str,
    },

    /// A posterior control is invalid for the requested query.
    InvalidPosteriorControl {
        /// Control and rejected value.
        control: PosteriorControl,
    },

    /// A posterior array disagrees with the expected shape.
    PosteriorShapeMismatch {
        /// The array with the mismatched dimension.
        array: PosteriorArray,
        /// Which dimension differs.
        axis: PosteriorArrayAxis,
        /// Expected dimension.
        expected: usize,
        /// Actual dimension.
        actual: usize,
        /// The original diagnostic text.
        reason: &'static str,
    },

    /// Probability summaries belong to a different coefficient.
    PosteriorSummaryCoefficientMismatch {
        /// Requested zero-based coefficient.
        requested: usize,
        /// Zero-based coefficient owning the summaries, when recorded.
        fitted: Option<usize>,
    },

    /// The optimizer needed by the requested posterior method is unsupported.
    PosteriorOptimizerUnsupported {
        /// Name of the requested compiled refinement method, when applicable.
        refinement_method: Option<String>,
    },

    /// Compiled refinement has no prefit for this all-zero row.
    PosteriorMissingPrefit {
        /// Zero-based input gene.
        gene: usize,
    },

    /// The regression likelihood's parameter matrix is missing.
    MissingRegressionLikelihoodParameters,

    /// A matrix product in a likelihood expression has incompatible operands.
    LikelihoodProductShapeMismatch {
        /// Matrix dimensions of the left operand, or None for a vector.
        left_dimensions: Option<[usize; 2]>,
        /// Element count of the left operand.
        left_length: usize,
        /// Matrix dimensions of the right operand, or None for a vector.
        right_dimensions: Option<[usize; 2]>,
        /// Element count of the right operand.
        right_length: usize,
    },
}

impl std::fmt::Display for Error {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Numeric(error) => error.fmt(out),
            Self::Formula(error) => error.fmt(out),
            Self::CompiledEmNumericMethodRequired{ .. } => out.write_str("invalid options: compiled-style EM requires a numeric method control"),
            Self::InvalidOptimizerCount{ control, .. } => write!(out, "invalid options: control '{control}' requires a nonnegative integer"),
            Self::WeightedEmRequired{ .. } => out.write_str("invalid options: mixture prior fit: observation weights require the weighted EM optimizer"),
            Self::MixtureInputLengthMismatch{ reason, .. } => write!(out, "invalid options: mixture prior fit: {reason}"),
            Self::EmPolynomialOrderExceeded{ .. } => out.write_str("invalid options: mixture prior fit: polynomial order exceeds retained component count"),
            Self::PosteriorCancelled => out.write_str("invalid options: heavy-tailed shrinkage: posterior operation cancelled"),
            Self::PosteriorGridBudgetExceeded{ evaluations, .. } => write!(out, "invalid options: heavy-tailed shrinkage: posterior grid requires {evaluations} evaluations, exceeding the configured budget"),
            Self::PosteriorGridOverflow{ reason, .. } => write!(out, "invalid options: heavy-tailed shrinkage: {reason}"),
            Self::InvalidPosteriorControl{ control } => write!(out, "invalid options: heavy-tailed shrinkage: {}", control.message()),
            Self::PosteriorShapeMismatch{ reason, .. } => write!(out, "invalid options: heavy-tailed shrinkage: {reason}"),
            Self::PosteriorSummaryCoefficientMismatch{ .. } => out.write_str("invalid options: heavy-tailed shrinkage: requested coefficient differs from the fitted probability summary coefficient"),
            Self::PosteriorOptimizerUnsupported{ refinement_method } => write!(out, "invalid options: heavy-tailed shrinkage: {}", posterior_optimizer_message(refinement_method.as_deref())),
            Self::PosteriorMissingPrefit{ .. } => out.write_str("invalid options: heavy-tailed shrinkage: compiled refinement has no prefit for an all-zero row when log_link is false"),
            Self::MissingRegressionLikelihoodParameters => out.write_str("invalid options: heavy-tailed shrinkage: regression likelihood parameters must be supplied"),
            Self::LikelihoodProductShapeMismatch{ .. } => out.write_str("invalid options: heavy-tailed shrinkage: nonconformable likelihood matrix product"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Numeric(error) => Some(error),
            Self::Formula(error) => Some(error.as_ref()),
            _ => None,
        }
    }
}

impl From<NumericError> for Error {
    fn from(error: NumericError) -> Self {
        Self::Numeric(error)
    }
}

impl From<rcompat_formula::Error> for Error {
    fn from(error: rcompat_formula::Error) -> Self {
        Self::Formula(Box::new(error))
    }
}

impl Error {
    /// Coarse classification of this error.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Numeric(error) => error.kind(),
            Self::Formula(error) => error.kind(),
            _ => ErrorKind::Options,
        }
    }
}

/// Posterior controls rejected during query validation.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PosteriorControl {
    /// An interval probability outside the closed unit interval.
    IntervalLevel(f64),
    /// An endpoint probability in a grid interval.
    GridLevel(f64),
    /// An odd grid interval count or a count below two.
    GridIntervals(usize),
    /// A nonpositive or nonfinite grid width.
    GridStandardDeviations(f64),
    /// An empty nuisance integration grid.
    NuisancePoints(usize),
    /// A negative or nonfinite nuisance integration width.
    NuisanceStandardDeviations(f64),
    /// Threshold requested together with parameter uncertainty.
    ThresholdWithUncertainty(f64),
}

impl PosteriorControl {
    fn message(self) -> &'static str {
        match self {
            Self::IntervalLevel(_) => "posterior interval level must lie between zero and one",
            Self::ThresholdWithUncertainty(_) => {
                "parameter uncertainty and a threshold cannot be combined"
            }
            _ => "invalid posterior integration grid controls",
        }
    }
}

fn posterior_optimizer_message(refinement_method: Option<&str>) -> String {
    match refinement_method {
        Some(method) => format!("unsupported refinement optimizer '{method}'"),
        None => "unsupported posterior optimizer; use BFGS or L-BFGS-B".into(),
    }
}

/// Posterior arrays with independently validated dimensions.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum PosteriorArray {
    /// Input contrasts.
    Contrasts,
    /// Parameters supplied to a regression likelihood.
    LikelihoodParameters,
    /// Scalar parameter uncertainties.
    ParameterStandardErrors,
    /// Coefficient standard deviations.
    StandardDeviation,
    /// Per-row optimizer diagnostics.
    Diagnostics,
    /// Per-row false sign rates.
    FalseSignRate,
    /// Per-row sign s-values.
    SignSvalues,
    /// Per-row false-sign-or-small rates.
    FalseSignOrSmallRate,
    /// Per-row threshold s-values.
    ThresholdSvalues,
    /// Credible interval bounds.
    Intervals,
    /// Modes of requested contrasts.
    ContrastMode,
    /// Standard deviations of requested contrasts.
    ContrastStandardDeviation,
    /// Per-row grid diagnostics.
    GridDiagnostics,
}

/// Dimension of a posterior array.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum PosteriorArrayAxis {
    /// Rows of a matrix or elements of a per-row vector.
    Rows,
    /// Columns of a matrix.
    Columns,
}

pub(crate) fn invalid_calculation(
    domain: ErrorKind,
    operation: &'static str,
    location: Option<CalculationLocation>,
    value: f64,
    reason: impl std::fmt::Display,
) -> Error {
    rcompat_numeric::errors::invalid_calculation(domain, operation, location, value, reason).into()
}

pub(crate) fn invalid_dimensions(
    context: impl Into<String>,
    expected: usize,
    actual: usize,
) -> Error {
    rcompat_numeric::errors::invalid_dimensions(context, expected, actual).into()
}

pub(crate) fn invalid_options(reason: impl Into<String>) -> Error {
    rcompat_numeric::errors::invalid_options(reason).into()
}

pub(crate) fn invariant(what: &str) -> Error {
    rcompat_numeric::errors::invariant(what).into()
}

pub(crate) fn missing_prerequisite(
    domain: ErrorKind,
    operation: impl Into<String>,
    prerequisite: impl Into<String>,
) -> Error {
    rcompat_numeric::errors::missing_prerequisite(domain, operation, prerequisite).into()
}

pub(crate) fn scoped_invalid_options(scope: &str, reason: impl std::fmt::Display) -> Error {
    rcompat_numeric::errors::scoped_invalid_options(scope, reason).into()
}

pub(crate) fn invalid_parameter(
    domain: ErrorKind,
    parameter: impl Into<String>,
    requirement: Requirement,
) -> Error {
    rcompat_numeric::errors::invalid_parameter(domain, parameter, requirement).into()
}
