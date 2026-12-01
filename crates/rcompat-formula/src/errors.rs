//! Errors from formula evaluation and model-matrix assembly.

pub use rcompat_numeric::errors::ErrorKind;
pub(crate) use rcompat_numeric::errors::{Error as NumericError, Requirement};

/// Error returned by a formula or design operation.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    /// A shared numerical, matrix or validation error.
    Numeric(NumericError),

    /// Formula expansion, evaluation or serialization exceeded a resource limit.
    FormulaLimitExceeded {
        /// Resource measured at the failing check.
        resource: FormulaResource,
        /// Maximum allowed amount.
        limit: usize,
        /// Observed amount or a lower bound, absent on arithmetic overflow.
        observed: Option<usize>,
    },

    /// A formula function or its qualification is unsupported.
    UnsupportedFormulaFunction {
        /// Function spelling, including any namespace qualifier.
        function: String,
        /// Required namespace prefix when the function itself is supported.
        expected_namespace: Option<&'static str>,
    },

    /// A formula transport count cannot fit into the remaining payload.
    InvalidFormulaTransportLength {
        /// Declared element count.
        count: usize,
        /// Minimum byte length of one element.
        element_bytes: usize,
        /// Bytes remaining after the count.
        remaining_bytes: usize,
    },

    /// A model-matrix response does not identify a numeric variable.
    InvalidModelMatrixResponse {
        /// Requested zero-based response index.
        index: usize,
        /// Number of supplied variables.
        variables: usize,
        /// Why the requested response could not be used.
        problem: ModelMatrixResponseProblem,
    },

    /// A design formula could not be parsed or evaluated.
    InvalidFormula {
        /// What is wrong with the formula.
        reason: String,
    },

    /// The model matrix has dependent or zero columns.
    DesignRankDeficient {
        /// The model or fitting stage that requires full rank.
        context: String,
        /// The computed rank.
        rank: usize,
        /// The number of columns in the design.
        columns: usize,
        /// Names or zero-based positions of columns found to be zero.
        zero_columns: Vec<String>,
    },

    /// A requested coefficient is not among the fit's coefficient names.
    CoefficientNotFound {
        /// The full message.
        reason: String,
        /// The names that were looked for, in search order.
        candidates: Vec<String>,
    },

    /// A name lookup or declaration has more than one matching entry.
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
}

impl std::fmt::Display for Error {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::CoefficientNotFound { reason, .. }
            | Self::AmbiguousName { reason, .. }
            | Self::NameNotFound { reason, .. } => write!(out, "invalid options: {reason}"),
            Self::Numeric(error) => error.fmt(out),
            Self::InvalidFormula { reason } => write!(out, "invalid options: {reason}"),
            Self::FormulaLimitExceeded {
                resource, limit, ..
            } => write!(out, "invalid options: {}", resource.limit_message(*limit)),
            Self::UnsupportedFormulaFunction {
                function,
                expected_namespace,
            } => write!(
                out,
                "invalid options: {}",
                formula_function_message(function, *expected_namespace)
            ),
            Self::InvalidFormulaTransportLength { .. } => {
                out.write_str("invalid options: invalid formula transport length")
            }
            Self::InvalidModelMatrixResponse { .. } => out.write_str(
                "invalid options: model matrix response must identify a numeric variable",
            ),
            Self::DesignRankDeficient {
                context,
                rank,
                columns,
                zero_columns,
            } => write!(
                out,
                "invalid options: {context} model matrix is not full rank: rank {rank}, columns {columns}{}",
                zero_columns_suffix(zero_columns)
            ),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Numeric(error) => Some(error),
            _ => None,
        }
    }
}

impl From<NumericError> for Error {
    fn from(error: NumericError) -> Self {
        Self::Numeric(error)
    }
}

impl Error {
    /// Coarse classification of this error.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Numeric(error) => error.kind(),
            Self::NameNotFound { domain, .. } | Self::AmbiguousName { domain, .. } => *domain,
            Self::FormulaLimitExceeded { .. } | Self::InvalidFormula { .. } => ErrorKind::Formula,
            _ => ErrorKind::Options,
        }
    }
}

/// Bounded resources used by the formula parser, evaluator and transport.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum FormulaResource {
    /// Count of expanded terms.
    ExpandedTerms,
    /// Length of the formula text in bytes.
    InputBytes,
    /// Nested parentheses in formula text.
    ParenthesisDepth,
    /// Recursive depth of a formula expression.
    ExpressionDepth,
    /// Recursive depth of value attributes and lists.
    ValueDepth,
    /// Element count of an intermediate expression result.
    OutputElements,
    /// Length of the encoded transport in bytes.
    TransportBytes,
    /// Recursive depth of transported values.
    TransportDepth,
}

impl FormulaResource {
    fn limit_message(self, limit: usize) -> String {
        match self {
            Self::ExpandedTerms => format!("formula expansion exceeds {limit} terms"),
            Self::InputBytes => "formula exceeds 1 MiB".into(),
            Self::ParenthesisDepth => format!("formula nesting exceeds {limit} levels"),
            Self::ExpressionDepth => format!("formula expression nesting exceeds {limit}"),
            Self::ValueDepth => format!("formula value nesting exceeds {limit}"),
            Self::OutputElements => "formula expression output exceeds size limit".into(),
            Self::TransportBytes => "formula transport exceeds size limit".into(),
            Self::TransportDepth => format!("formula transport nesting exceeds {limit}"),
        }
    }
}

fn formula_function_message(function: &str, expected_namespace: Option<&str>) -> String {
    if expected_namespace.is_some() {
        format!("unsupported formula namespace for '{function}'")
    } else {
        format!(
            "custom or unsupported formula function '{function}'; provide a supported built-in transform"
        )
    }
}

/// Problem with the response supplied to model-matrix assembly.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum ModelMatrixResponseProblem {
    /// The response index is outside the supplied variables.
    OutOfBounds,
    /// The response refers to a factor.
    NonNumeric,
}

fn zero_columns_suffix(columns: &[String]) -> String {
    if columns.is_empty() {
        String::new()
    } else {
        format!("; zero columns: {}", columns.join(", "))
    }
}

pub(crate) fn ambiguous_name(
    domain: ErrorKind,
    scope: NameScope,
    name: &str,
    matches: impl IntoIterator<Item = impl Into<String>>,
    reason: String,
) -> Error {
    Error::AmbiguousName {
        domain,
        scope,
        name: name.into(),
        matches: matches.into_iter().map(Into::into).collect(),
        reason,
    }
}

pub(crate) fn invalid_dimensions(
    context: impl Into<String>,
    expected: usize,
    actual: usize,
) -> Error {
    rcompat_numeric::errors::invalid_dimensions(context, expected, actual).into()
}

pub(crate) fn invalid_formula(reason: impl Into<String>) -> Error {
    Error::InvalidFormula {
        reason: reason.into(),
    }
}

pub(crate) fn invalid_options(reason: impl Into<String>) -> Error {
    rcompat_numeric::errors::invalid_options(reason).into()
}

pub(crate) fn invariant(what: &str) -> Error {
    rcompat_numeric::errors::invariant(what).into()
}

pub(crate) fn invalid_parameter(
    domain: ErrorKind,
    parameter: impl Into<String>,
    requirement: Requirement,
) -> Error {
    rcompat_numeric::errors::invalid_parameter(domain, parameter, requirement).into()
}

pub(crate) fn missing_prerequisite(
    domain: ErrorKind,
    operation: impl Into<String>,
    prerequisite: impl Into<String>,
) -> Error {
    rcompat_numeric::errors::missing_prerequisite(domain, operation, prerequisite).into()
}

/// Names searched or checked during formula design and contrast resolution.
#[derive(Clone, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum NameScope {
    /// Variables in the combined factor and numeric model frame.
    FormulaVariable,
    /// Factor columns.
    Factor,
    /// Numeric covariate columns.
    NumericCovariate,
    /// Levels of a single factor.
    FactorLevel {
        /// The factor name when known.
        factor: Option<String>,
        /// How the requested level is used.
        role: FactorLevelRole,
    },
}

/// The use of a level in a design or contrast request.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum FactorLevelRole {
    /// The contrast numerator.
    Numerator,
    /// The contrast denominator.
    Denominator,
    /// The treatment reference.
    Reference,
    /// An explicitly declared factor level.
    Declared,
    /// An observed sample's level.
    Sample {
        /// The zero-based sample index.
        index: usize,
    },
}

impl std::fmt::Display for FactorLevelRole {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Numerator => "numerator",
            Self::Denominator => "denominator",
            Self::Reference => "reference",
            Self::Declared => "declared",
            Self::Sample { .. } => "sample",
        })
    }
}
