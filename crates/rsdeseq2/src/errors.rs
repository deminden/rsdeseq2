//! Errors reported by analysis and its interfaces.

pub use rcompat_formula::errors::{
    FactorLevelRole, FormulaResource, ModelMatrixResponseProblem, NameScope,
};
use rcompat_numeric::errors::Error as NumericError;
pub use rcompat_numeric::errors::{CalculationLocation, ErrorKind, Requirement};
#[cfg(feature = "shrinkage")]
pub use rcompat_shrinkage::errors::{PosteriorArray, PosteriorArrayAxis, PosteriorControl};

/// Error returned by an rsdeseq2 workflow.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum DeseqError {
    /// Matrix or vector dimensions do not match the requested shape.
    #[error("invalid dimensions for {context}: expected {expected}, got {actual}")]
    InvalidDimensions {
        /// What was being checked.
        context: String,
        /// The required length or count.
        expected: usize,
        /// The length or count supplied.
        actual: usize,
    },

    /// A matrix has the wrong number of rows or columns.
    #[error(
        "invalid dimensions for {context}: expected {}, got {}",
        expected.0.saturating_mul(expected.1),
        actual.0.saturating_mul(actual.1)
    )]
    MatrixShapeMismatch {
        /// What was being checked.
        context: String,
        /// Required row and column counts, in that order.
        expected: (usize, usize),
        /// Supplied row and column counts, in that order.
        actual: (usize, usize),
    },

    /// Count data failed validation.
    #[error("invalid counts: {reason}")]
    InvalidCounts {
        /// What is wrong with the counts.
        reason: String,
    },

    /// A fixed-dispersion GLM received an all-zero count row.
    #[error("invalid counts: gene {gene} is all zero; DESeq2 GLM fitting excludes allZero rows")]
    AllZeroGene {
        /// Row in the fit, after any row selection.
        gene: usize,
        /// Row in the count matrix supplied to the fit.
        source_gene: usize,
    },

    /// A gene-level calculation produced a value outside its domain.
    #[error("{}: {reason}", domain_prefix(*domain))]
    InvalidGeneValue {
        /// The existing classification of the failing stage.
        domain: ErrorKind,
        /// The calculation that failed.
        operation: &'static str,
        /// Row in the input to the stage.
        gene: usize,
        /// Sample involved in the calculation, when known.
        sample: Option<usize>,
        /// The value the stage rejected.
        value: f64,
        /// The diagnostic presented to the caller.
        reason: String,
    },

    /// A calculation produced a value outside its domain.
    #[error("{message}")]
    InvalidCalculation {
        /// Classification of the failing calculation.
        domain: ErrorKind,
        /// The calculation that failed.
        operation: &'static str,
        /// The input position associated with the failure, when known.
        location: Option<CalculationLocation>,
        /// The value rejected by the calculation.
        value: f64,
        /// The original diagnostic, including its domain prefix.
        message: String,
    },

    /// Dispersion arithmetic rejected a non-finite result.
    #[error("invalid dispersion: {context} must remain finite")]
    InvalidDispersionArithmetic {
        /// The calculation that failed.
        context: String,
        /// The input position, when known.
        location: Option<CalculationLocation>,
        /// The actual rejected value.
        value: f64,
    },

    /// A supplied p-value is non-finite or outside the unit interval.
    #[error("invalid options: {context} at index {index} must be finite and within [0, 1]")]
    InvalidPValue {
        /// The p-value input.
        context: &'static str,
        /// Zero-based position in that input.
        index: usize,
        /// The rejected p-value.
        value: f64,
    },

    /// No gene passed the dispersion trend's eligibility rule.
    #[error(
        "invalid dispersion: all gene-wise dispersion estimates are within 2 orders of magnitude from the minimum value"
    )]
    NoUsableDispersionTrendRows {
        /// The configured minimum dispersion.
        min_disp: f64,
        /// Number of input rows examined.
        genes_checked: usize,
    },

    /// A negative-binomial likelihood input or intermediate failed validation.
    #[error("{}", stage.error_message(*sample, *value))]
    InvalidNegativeBinomialValue {
        /// Input or intermediate that failed.
        stage: NegativeBinomialStage,
        /// Zero-based count-matrix row, when the caller supplied a matrix.
        gene: Option<usize>,
        /// Zero-based sample involved, when known.
        sample: Option<usize>,
        /// The rejected input or arithmetic result.
        value: f64,
    },

    /// A column sum overflowed while checking the weighted Cox-Reid design.
    #[error(
        "out-of-range value in observation weight Cox-Reid column sum at index Some({column}): {term}"
    )]
    CoxReidColumnSumOverflow {
        /// Zero-based row of the observation weights.
        gene: usize,
        /// Zero-based sample that caused the partial sum to overflow.
        sample: usize,
        /// Zero-based column of the design matrix.
        column: usize,
        /// The finite absolute design entry added at this sample.
        term: f64,
        /// The overflowing partial sum.
        value: f64,
    },

    /// Size factors failed validation or could not be estimated.
    #[error("invalid size factors: {reason}")]
    InvalidSizeFactors {
        /// What is wrong with the size factors.
        reason: String,
    },

    /// Dispersion values failed validation.
    #[error("invalid dispersion: {reason}")]
    InvalidDispersion {
        /// What is wrong with the dispersions.
        reason: String,
    },

    /// Analysis options failed validation.
    #[error("invalid options: {reason}")]
    InvalidOptions {
        /// What is wrong with the options.
        reason: String,
    },

    /// Analysis settings cannot be used together.
    #[error("invalid options: run: {}", conflict.message())]
    InvalidRun {
        /// The incompatible settings.
        conflict: RunConflict,
    },

    /// Wald-specific settings were supplied for an existing LRT.
    #[error("invalid options: Wald threshold/t options cannot change a stored LRT test")]
    WaldOptionsOnStoredLrt {
        /// Whether a t reference distribution was requested.
        use_t: bool,
        /// The requested fold-change threshold.
        lfc_threshold: f64,
        /// Whether the Wald alternative differs from its default.
        nondefault_alternative: bool,
    },

    /// An all-zero row in a replacement plan is outside the fit.
    #[error("invalid options: replacement new all-zero row is out of range")]
    ReplacementRowOutOfBounds {
        /// Zero-based input row.
        row: usize,
        /// Number of rows available in every affected buffer.
        rows: usize,
    },

    /// A sample-level table contains an empty level.
    #[error("invalid options: sample levels must not be empty")]
    EmptySampleLevel {
        /// Zero-based data row, excluding the header.
        row: usize,
        /// Sample label on the row.
        sample: String,
    },

    /// A requested output was empty when publication was attempted.
    #[error("invalid options: requested output was not written")]
    UnwrittenOutput {
        /// Destination of the unwritten file.
        path: std::path::PathBuf,
    },

    /// No rows can contribute to median-ratio size-factor estimation.
    #[error("no usable genes for size-factor estimation")]
    NoUsableGenesForSizeFactors,

    /// A value was expected to be finite, or finite and within a range
    /// (for example positive). The message names which case occurred.
    #[error(
        "{} value in {context} at index {index:?}: {value}",
        numeric_value_label(*value)
    )]
    NonFiniteValue {
        /// Where the value occurred.
        context: String,
        /// Its index (gene, sample or element), when known.
        index: Option<usize>,
        /// The offending value.
        value: f64,
    },

    /// The requested behavior is not implemented yet.
    #[error("unsupported feature: {feature}")]
    UnsupportedFeature {
        /// The unsupported request.
        feature: String,
    },

    /// I/O error.
    #[error(transparent)]
    Io(#[from] std::io::Error),

    /// An input table record has a different width from its header.
    #[error("table record on line {line} has {actual} fields, expected {expected}")]
    InvalidTableWidth {
        /// One-based line on which the record begins.
        line: u64,
        /// Number of fields in the header.
        expected: usize,
        /// Number of fields in this record.
        actual: usize,
    },

    /// An input table record contains invalid UTF-8.
    #[error("table record on line {line} contains invalid UTF-8")]
    InvalidTableEncoding {
        /// One-based line on which the record begins.
        line: u64,
    },

    /// Integer parsing error in an input table.
    #[error("failed to parse integer value '{value}' in {context}")]
    ParseInt {
        /// Where the value occurred.
        context: String,
        /// The text that failed to parse.
        value: String,
    },

    /// Floating-point parsing error in an input table.
    #[error("failed to parse floating-point value '{value}' in {context}")]
    ParseFloat {
        /// Where the value occurred.
        context: String,
        /// The text that failed to parse.
        value: String,
    },

    /// A named parameter is outside its domain, for example a tolerance that
    /// must be finite and positive.
    #[error("{}: {parameter} must be {requirement}", domain_prefix(*domain))]
    InvalidParameter {
        /// Which input family the parameter belongs to: `Options`,
        /// `Dispersion`, `Normalization` or `Counts`. It is also
        /// [`DeseqError::kind`].
        domain: ErrorKind,
        /// The parameter as the message names it.
        parameter: String,
        /// The condition it failed.
        requirement: Requirement,
    },

    /// An operation was asked for before something it needs: an earlier
    /// stage's output, an input or a companion option.
    #[error("{}: {operation} requires {prerequisite}", domain_prefix(*domain))]
    MissingPrerequisite {
        /// Which input family the operation belongs to: `Options`,
        /// `Dispersion`, `Normalization` or `Counts`. It is also
        /// [`DeseqError::kind`].
        domain: ErrorKind,
        /// What was asked for, for example "Wald fitting".
        operation: String,
        /// What it needs, for example "MAP dispersions".
        prerequisite: String,
    },

    /// A requested coefficient is not among the fit's coefficient names.
    #[error("invalid options: {reason}")]
    CoefficientNotFound {
        /// The full message.
        reason: String,
        /// The names that were looked for, in search order.
        candidates: Vec<String>,
    },

    /// A coefficient request admits more than one match.
    #[error("invalid options: {reason}")]
    AmbiguousCoefficient {
        /// The full message.
        reason: String,
        /// The coefficient names or levels requested, in search order.
        candidates: Vec<String>,
        /// The matching coefficients in model-matrix column order.
        matches: Vec<String>,
    },

    /// A name lookup or declaration has more than one matching entry.
    #[error("invalid options: {reason}")]
    AmbiguousName {
        /// Classification of the lookup or validation stage.
        domain: ErrorKind,
        /// The collection and role of the name.
        scope: NameScope,
        /// The requested or conflicting declared name.
        name: String,
        /// Names of matching entries in input order.
        matches: Box<[String]>,
        /// The original diagnostic text.
        reason: String,
    },

    /// A requested name is absent from the matching collection.
    #[error("invalid options: {reason}")]
    NameNotFound {
        /// Classification of the lookup stage.
        domain: ErrorKind,
        /// The collection and role of the name.
        scope: NameScope,
        /// The requested name.
        name: String,
        /// The original diagnostic text.
        reason: String,
    },

    /// The reduced LRT design contains directions outside the full design.
    #[error("invalid options: LRT reduced design must be nested in the full design column space")]
    LrtDesignNotNested {
        /// Rank of the full design.
        full_rank: usize,
        /// Rank of the full and reduced designs combined.
        combined_rank: usize,
    },

    /// The reduced LRT formula uses offsets different from the full formula.
    #[error(
        "invalid options: LRT full and reduced formulas must use the same normalization offsets"
    )]
    LrtOffsetsMismatch {
        /// Zero-based position of the first difference.
        sample: usize,
        /// Full-model offset, absent if that formula has no offset at this position.
        full: Option<f64>,
        /// Reduced-model offset, absent if that formula has no offset at this position.
        reduced: Option<f64>,
    },

    /// An internal consistency check failed: a state that earlier validation
    /// rules out was reached. This is a bug; please report it.
    #[error("invalid options: internal invariant violated: {what}")]
    Internal {
        /// The violated condition.
        what: String,
    },

    /// Error returned by a lower numerical layer.
    #[error(transparent)]
    Numeric(NumericError),

    /// Error from model-matrix or formula processing.
    #[error(transparent)]
    Formula(#[from] rcompat_formula::Error),

    /// Error from shrinkage or posterior processing.
    #[cfg(feature = "shrinkage")]
    #[error(transparent)]
    Shrinkage(#[from] rcompat_shrinkage::Error),
}

impl From<NumericError> for DeseqError {
    fn from(error: NumericError) -> Self {
        match error {
            NumericError::InvalidDimensions {
                context,
                expected,
                actual,
            } => Self::InvalidDimensions {
                context,
                expected,
                actual,
            },
            NumericError::MatrixShapeMismatch {
                context,
                expected,
                actual,
            } => Self::MatrixShapeMismatch {
                context,
                expected,
                actual,
            },
            NumericError::InvalidGeneValue {
                domain,
                operation,
                gene,
                sample,
                value,
                reason,
            } => Self::InvalidGeneValue {
                domain,
                operation,
                gene,
                sample,
                value,
                reason,
            },
            NumericError::InvalidCalculation {
                domain,
                operation,
                location,
                value,
                message,
            } => Self::InvalidCalculation {
                domain,
                operation,
                location,
                value,
                message,
            },
            NumericError::InvalidDispersionArithmetic {
                context,
                location,
                value,
            } => Self::InvalidDispersionArithmetic {
                context,
                location,
                value,
            },
            NumericError::InvalidOptions { reason } => Self::InvalidOptions { reason },
            NumericError::NonFiniteValue {
                context,
                index,
                value,
            } => Self::NonFiniteValue {
                context,
                index,
                value,
            },
            NumericError::UnsupportedFeature { feature } => Self::UnsupportedFeature { feature },
            NumericError::InvalidParameter {
                domain,
                parameter,
                requirement,
            } => Self::InvalidParameter {
                domain,
                parameter,
                requirement,
            },
            NumericError::MissingPrerequisite {
                domain,
                operation,
                prerequisite,
            } => Self::MissingPrerequisite {
                domain,
                operation,
                prerequisite,
            },
            NumericError::Internal { what } => Self::Internal { what },
            error => Self::Numeric(error),
        }
    }
}

/// Combinations rejected by the analysis entry point.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum RunConflict {
    /// A later stage was requested without a design.
    DesignRequired,
    /// An LRT has no reduced design.
    ReducedDesignRequired,
    /// A reduced formula was paired with a full matrix.
    ReducedFormulaNeedsFullFormula,
    /// An estimation stage was requested with fixed dispersions.
    FixedDispersionEarlyStop,
    /// A mean model was requested with fixed dispersions.
    FixedDispersionMeanModel,
    /// A beta prior needs a formula to define the expanded model.
    BetaPriorNeedsFormula,
    /// A beta prior was requested for a likelihood-ratio test.
    BetaPriorNeedsWald,
    /// A beta prior requires the dispersion trend.
    BetaPriorNeedsEstimatedDispersion,
    /// A beta prior cannot stop before results.
    BetaPriorEarlyStop,
    /// Cook's replacement cannot stop before results.
    ReplacementEarlyStop,
    /// A result column was requested with an early stop.
    ResultColumnEarlyStop,
    /// An LRT was requested with an early stop.
    LrtEarlyStop,
    /// Both sources of sample-level metadata were supplied.
    DuplicateContrastMetadata,
}

impl RunConflict {
    fn message(self) -> &'static str {
        match self {
            Self::DesignRequired => "a run without a design must stop after size factors",
            Self::ReducedDesignRequired => "an LRT needs a reduced design",
            Self::ReducedFormulaNeedsFullFormula => {
                "an LRT reduced formula needs a formula full design"
            }
            Self::FixedDispersionEarlyStop => {
                "fixed dispersions cannot stop at an estimation stage"
            }
            Self::FixedDispersionMeanModel => "fixed dispersions do not use a mean model",
            Self::BetaPriorNeedsFormula => {
                "the beta prior needs a formula design (its factors define the expanded model)"
            }
            Self::BetaPriorNeedsWald => "the beta prior is only used by the Wald test",
            Self::BetaPriorNeedsEstimatedDispersion => {
                "the beta prior needs estimated dispersions (their trend weights the prior)"
            }
            Self::BetaPriorEarlyStop => "the beta prior needs a full run",
            Self::ReplacementEarlyStop => "Cook's replacement needs a full run",
            Self::ResultColumnEarlyStop => "a result column needs a full run",
            Self::LrtEarlyStop => "an LRT needs a full run",
            Self::DuplicateContrastMetadata => {
                "results contrast takes either sample levels or a model frame"
            }
        }
    }
}

/// Input and arithmetic stages of a negative-binomial likelihood.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[non_exhaustive]
pub enum NegativeBinomialStage {
    /// Input mean.
    Mean,
    /// Input dispersion.
    Dispersion,
    /// Input observation weight.
    Weight,
    /// Per-sample log probability mass.
    LogPmf,
    /// Log probability mass scaled by the observation weight.
    WeightedTerm,
    /// Partial sum of the per-sample terms.
    RowSum,
    /// Negative twice the row log likelihood.
    Deviance,
}

impl NegativeBinomialStage {
    fn kind(self) -> ErrorKind {
        match self {
            Self::Mean | Self::Weight => ErrorKind::Numeric,
            _ => ErrorKind::Dispersion,
        }
    }

    fn error_message(self, sample: Option<usize>, value: f64) -> String {
        match self {
            Self::Mean | Self::Weight => {
                let quantity = if self == Self::Mean { "mean" } else { "weight" };
                format!(
                    "{} value in negative-binomial {quantity} at index {sample:?}: {value}",
                    numeric_value_label(value)
                )
            }
            Self::Dispersion => match sample {
                Some(sample) => format!(
                    "invalid dispersion: dispersion at index {sample} must be finite and positive"
                ),
                None => "invalid dispersion: dispersion must be finite and positive".into(),
            },
            Self::LogPmf | Self::WeightedTerm => {
                let quantity = if self == Self::LogPmf {
                    "log PMF"
                } else {
                    "weighted log-likelihood term"
                };
                match sample {
                    Some(sample) => format!(
                        "invalid dispersion: negative-binomial {quantity} at sample {sample} must be finite"
                    ),
                    None => {
                        format!("invalid dispersion: negative-binomial {quantity} must be finite")
                    }
                }
            }
            Self::RowSum => {
                "invalid dispersion: negative-binomial row log-likelihood sum must remain finite"
                    .into()
            }
            Self::Deviance => {
                "invalid dispersion: negative-binomial deviance must remain finite".into()
            }
        }
    }
}

fn numeric_value_label(value: f64) -> &'static str {
    if value.is_finite() {
        "out-of-range"
    } else {
        "non-finite"
    }
}

fn domain_prefix(domain: ErrorKind) -> &'static str {
    match domain {
        ErrorKind::Dispersion => "invalid dispersion",
        ErrorKind::Normalization => "invalid size factors",
        ErrorKind::Counts => "invalid counts",
        _ => "invalid options",
    }
}

impl DeseqError {
    /// Coarse classification of this error.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::InvalidDimensions { .. } | Self::MatrixShapeMismatch { .. } => ErrorKind::Shape,
            Self::InvalidCounts { .. } | Self::AllZeroGene { .. } => ErrorKind::Counts,
            Self::InvalidSizeFactors { .. } | Self::NoUsableGenesForSizeFactors => {
                ErrorKind::Normalization
            }
            Self::InvalidDispersion { .. }
            | Self::NoUsableDispersionTrendRows { .. }
            | Self::InvalidDispersionArithmetic { .. } => ErrorKind::Dispersion,
            Self::InvalidOptions { .. }
            | Self::InvalidPValue { .. }
            | Self::UnwrittenOutput { .. }
            | Self::InvalidRun { .. }
            | Self::WaldOptionsOnStoredLrt { .. }
            | Self::ReplacementRowOutOfBounds { .. }
            | Self::EmptySampleLevel { .. } => ErrorKind::Options,
            Self::NonFiniteValue { .. } | Self::CoxReidColumnSumOverflow { .. } => {
                ErrorKind::Numeric
            }
            Self::InvalidNegativeBinomialValue { stage, .. } => stage.kind(),
            Self::UnsupportedFeature { .. } => ErrorKind::Unsupported,
            Self::Io(_) => ErrorKind::Io,
            Self::InvalidTableWidth { .. } | Self::InvalidTableEncoding { .. } => ErrorKind::Parse,
            Self::ParseInt { .. } | Self::ParseFloat { .. } => ErrorKind::Parse,
            Self::InvalidParameter { domain, .. }
            | Self::MissingPrerequisite { domain, .. }
            | Self::InvalidGeneValue { domain, .. }
            | Self::InvalidCalculation { domain, .. }
            | Self::AmbiguousName { domain, .. }
            | Self::NameNotFound { domain, .. } => *domain,
            Self::CoefficientNotFound { .. }
            | Self::AmbiguousCoefficient { .. }
            | Self::LrtOffsetsMismatch { .. }
            | Self::LrtDesignNotNested { .. } => ErrorKind::Options,
            Self::Internal { .. } => ErrorKind::Internal,
            Self::Numeric(error) => error.kind(),
            Self::Formula(error) => error.kind(),
            #[cfg(feature = "shrinkage")]
            Self::Shrinkage(error) => error.kind(),
        }
    }
}

#[doc(hidden)]
pub fn ambiguous_name(
    domain: ErrorKind,
    scope: NameScope,
    name: &str,
    matches: impl IntoIterator<Item = impl Into<String>>,
    reason: String,
) -> DeseqError {
    DeseqError::AmbiguousName {
        domain,
        scope,
        name: name.into(),
        matches: matches.into_iter().map(Into::into).collect(),
        reason,
    }
}

#[doc(hidden)]
pub fn invalid_calculation(
    domain: ErrorKind,
    operation: &'static str,
    location: Option<CalculationLocation>,
    value: f64,
    reason: impl std::fmt::Display,
) -> DeseqError {
    DeseqError::InvalidCalculation {
        domain,
        operation,
        location,
        value,
        message: format!("{}: {reason}", domain_prefix(domain)),
    }
}

/// Preserve the diagnostic index while exposing both axes to Rust callers.
#[doc(hidden)]
pub fn nonfinite_gene_cell(
    context: &'static str,
    gene: usize,
    sample: usize,
    reported_index: usize,
    value: f64,
) -> DeseqError {
    DeseqError::InvalidCalculation {
        domain: ErrorKind::Numeric,
        operation: context,
        location: Some(CalculationLocation::GeneSample { gene, sample }),
        value,
        message: format!(
            "{} value in {context} at index Some({reported_index}): {value}",
            numeric_value_label(value)
        ),
    }
}

/// `InvalidOptions` with the reason as given.
#[doc(hidden)]
pub fn invalid_options(reason: impl Into<String>) -> DeseqError {
    DeseqError::InvalidOptions {
        reason: reason.into(),
    }
}

/// `InvalidOptions` whose reason is prefixed with the component that raised
/// it: `"{scope}: {reason}"`.
#[doc(hidden)]
pub fn scoped_invalid_options(scope: &str, reason: impl std::fmt::Display) -> DeseqError {
    DeseqError::InvalidOptions {
        reason: format!("{scope}: {reason}"),
    }
}

/// An internal consistency check failed: a state that earlier validation
/// rules out was reached. Reported as `InvalidOptions` so callers never panic.
#[doc(hidden)]
pub fn invariant(what: &str) -> DeseqError {
    DeseqError::Internal { what: what.into() }
}

/// `InvalidParameter` in `domain`.
#[doc(hidden)]
pub fn invalid_parameter(
    domain: ErrorKind,
    parameter: impl Into<String>,
    requirement: Requirement,
) -> DeseqError {
    DeseqError::InvalidParameter {
        domain,
        parameter: parameter.into(),
        requirement,
    }
}

/// `MissingPrerequisite` in `domain`.
#[doc(hidden)]
pub fn missing_prerequisite(
    domain: ErrorKind,
    operation: impl Into<String>,
    prerequisite: impl Into<String>,
) -> DeseqError {
    DeseqError::MissingPrerequisite {
        domain,
        operation: operation.into(),
        prerequisite: prerequisite.into(),
    }
}

/// `InvalidFormula` with the reason as given.
#[doc(hidden)]
pub fn invalid_formula(reason: impl Into<String>) -> DeseqError {
    rcompat_formula::Error::InvalidFormula {
        reason: reason.into(),
    }
    .into()
}

/// `InvalidDispersion` with the reason as given.
#[doc(hidden)]
pub fn invalid_dispersion(reason: impl Into<String>) -> DeseqError {
    DeseqError::InvalidDispersion {
        reason: reason.into(),
    }
}

#[doc(hidden)]
pub fn invalid_dimensions(
    context: impl Into<String>,
    expected: usize,
    actual: usize,
) -> DeseqError {
    DeseqError::InvalidDimensions {
        context: context.into(),
        expected,
        actual,
    }
}

pub(crate) fn validate_matrix_shape(
    context: &str,
    expected: (usize, usize),
    actual: (usize, usize),
) -> Result<(), DeseqError> {
    if expected == actual {
        Ok(())
    } else {
        Err(DeseqError::MatrixShapeMismatch {
            context: context.into(),
            expected,
            actual,
        })
    }
}
