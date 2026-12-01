//! Validation, numerical and matrix shape errors.

/// Error returned by a numeric or matrix operation.
///
/// The enum is `#[non_exhaustive]`: match on the variants you handle and keep a
/// wildcard arm. [`Error::kind`] gives a stable coarse classification.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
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

    /// Analysis options failed validation.
    #[error("invalid options: {reason}")]
    InvalidOptions {
        /// What is wrong with the options.
        reason: String,
    },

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

    /// A named parameter is outside its domain, for example a tolerance that
    /// must be finite and positive.
    #[error("{}: {parameter} must be {requirement}", domain_prefix(*domain))]
    InvalidParameter {
        /// Which input family the parameter belongs to: `Options`,
        /// `Dispersion`, `Normalization` or `Counts`. It is also
        /// [`Error::kind`].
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
        /// [`Error::kind`].
        domain: ErrorKind,
        /// What was asked for, for example "Wald fitting".
        operation: String,
        /// What it needs, for example "MAP dispersions".
        prerequisite: String,
    },

    /// An internal consistency check failed: a state that earlier validation
    /// rules out was reached. This is a bug; please report it.
    #[error("invalid options: internal invariant violated: {what}")]
    Internal {
        /// The violated condition.
        what: String,
    },
}

/// The position associated with a calculation failure.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum CalculationLocation {
    /// Zero-based row in an input of genes.
    Gene(usize),
    /// A cell in a gene-by-sample matrix.
    GeneSample {
        /// Zero-based gene row.
        gene: usize,
        /// Zero-based sample column.
        sample: usize,
    },
    /// Zero-based element in an arithmetic reduction whose input is not a gene axis.
    ReductionElement(usize),
    /// Zero-based column in an input of coefficients.
    Coefficient(usize),
    /// An observation in a mixture fit.
    Observation(usize),
    /// A component in a mixture fit.
    Component(usize),
    /// An entry in an observation-by-component likelihood matrix.
    MixtureLikelihood {
        /// Zero-based observation row.
        observation: usize,
        /// Zero-based component column.
        component: usize,
    },
}

fn numeric_value_label(value: f64) -> &'static str {
    if value.is_finite() {
        "out-of-range"
    } else {
        "non-finite"
    }
}

/// The condition an [`Error::InvalidParameter`] failed. `Display` gives
/// the phrase used in the message.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[non_exhaustive]
pub enum Requirement {
    /// "finite"
    Finite,
    /// "positive"
    Positive,
    /// "non-negative"
    NonNegative,
    /// "finite and positive"
    FiniteAndPositive,
    /// "finite and non-negative"
    FiniteAndNonNegative,
    /// "finite and within [0, 1]"
    FiniteInUnitInterval,
    /// "non-empty"
    NonEmpty,
}

impl Requirement {
    /// The phrase used in messages.
    pub fn phrase(self) -> &'static str {
        match self {
            Self::Finite => "finite",
            Self::Positive => "positive",
            Self::NonNegative => "non-negative",
            Self::FiniteAndPositive => "finite and positive",
            Self::FiniteAndNonNegative => "finite and non-negative",
            Self::FiniteInUnitInterval => "finite and within [0, 1]",
            Self::NonEmpty => "non-empty",
        }
    }
}

impl std::fmt::Display for Requirement {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.phrase())
    }
}

/// The message prefix of the free-text variant for `domain`.
#[doc(hidden)]
pub fn domain_prefix(domain: ErrorKind) -> &'static str {
    match domain {
        ErrorKind::Dispersion => "invalid dispersion",
        ErrorKind::Normalization => "invalid size factors",
        ErrorKind::Counts => "invalid counts",
        _ => "invalid options",
    }
}

/// Coarse classification of a [`Error`], stable across message changes.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[non_exhaustive]
pub enum ErrorKind {
    /// Matrix or vector shapes disagree.
    Shape,
    /// Count data are invalid.
    Counts,
    /// Size or normalization factors are invalid or cannot be estimated.
    Normalization,
    /// Dispersion inputs or estimates are invalid.
    Dispersion,
    /// Options, designs, contrasts or other analysis inputs are invalid.
    Options,
    /// A computation produced or received a non-finite value.
    Numeric,
    /// The request is outside the supported contract.
    Unsupported,
    /// Reading or writing files failed.
    Io,
    /// An input table could not be parsed.
    Parse,
    /// A design formula could not be parsed or evaluated.
    Formula,
    /// An internal consistency check failed (a bug).
    Internal,
}

impl Error {
    /// Coarse classification of this error.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::InvalidDimensions { .. } | Self::MatrixShapeMismatch { .. } => ErrorKind::Shape,
            Self::InvalidOptions { .. } => ErrorKind::Options,
            Self::NonFiniteValue { .. } => ErrorKind::Numeric,
            Self::InvalidDispersionArithmetic { .. } => ErrorKind::Dispersion,
            Self::UnsupportedFeature { .. } => ErrorKind::Unsupported,
            Self::InvalidParameter { domain, .. }
            | Self::MissingPrerequisite { domain, .. }
            | Self::InvalidGeneValue { domain, .. }
            | Self::InvalidCalculation { domain, .. } => *domain,
            Self::Internal { .. } => ErrorKind::Internal,
        }
    }
}

#[doc(hidden)]
pub fn invalid_calculation(
    domain: ErrorKind,
    operation: &'static str,
    location: Option<CalculationLocation>,
    value: f64,
    reason: impl std::fmt::Display,
) -> Error {
    Error::InvalidCalculation {
        domain,
        operation,
        location,
        value,
        message: format!("{}: {reason}", domain_prefix(domain)),
    }
}

/// `InvalidOptions` with the reason as given.
#[doc(hidden)]
pub fn invalid_options(reason: impl Into<String>) -> Error {
    Error::InvalidOptions {
        reason: reason.into(),
    }
}

/// `InvalidOptions` whose reason is prefixed with the component that raised
/// it: `"{scope}: {reason}"`.
#[doc(hidden)]
pub fn scoped_invalid_options(scope: &str, reason: impl std::fmt::Display) -> Error {
    Error::InvalidOptions {
        reason: format!("{scope}: {reason}"),
    }
}

/// An internal consistency check failed: a state that earlier validation
/// rules out was reached. Reported as `InvalidOptions` so callers never panic.
#[doc(hidden)]
pub fn invariant(what: &str) -> Error {
    Error::Internal { what: what.into() }
}

/// `InvalidParameter` in `domain`.
#[doc(hidden)]
pub fn invalid_parameter(
    domain: ErrorKind,
    parameter: impl Into<String>,
    requirement: Requirement,
) -> Error {
    Error::InvalidParameter {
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
) -> Error {
    Error::MissingPrerequisite {
        domain,
        operation: operation.into(),
        prerequisite: prerequisite.into(),
    }
}

#[doc(hidden)]
pub fn invalid_dimensions(context: impl Into<String>, expected: usize, actual: usize) -> Error {
    Error::InvalidDimensions {
        context: context.into(),
        expected,
        actual,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinds_classify_every_variant() {
        assert_eq!(invalid_dimensions("x", 1, 2).kind(), ErrorKind::Shape);
        assert_eq!(invalid_options("x").kind(), ErrorKind::Options);
        assert_eq!(invariant("x").kind(), ErrorKind::Internal);
        let missing = missing_prerequisite(ErrorKind::Options, "VST", "a fitted dispersion trend");
        assert_eq!(missing.kind(), ErrorKind::Options);
        assert_eq!(
            missing.to_string(),
            "invalid options: VST requires a fitted dispersion trend"
        );
        assert_eq!(
            invalid_parameter(ErrorKind::Dispersion, "x", Requirement::Finite).kind(),
            ErrorKind::Dispersion
        );
    }

    #[test]
    fn structured_variants_keep_the_free_text_messages() {
        let prefix = |domain| match domain {
            ErrorKind::Dispersion => "invalid dispersion",
            ErrorKind::Normalization => "invalid size factors",
            ErrorKind::Counts => "invalid counts",
            _ => "invalid options",
        };
        for domain in [
            ErrorKind::Options,
            ErrorKind::Dispersion,
            ErrorKind::Normalization,
            ErrorKind::Counts,
        ] {
            for requirement in [
                Requirement::Finite,
                Requirement::Positive,
                Requirement::NonNegative,
                Requirement::FiniteAndPositive,
                Requirement::FiniteAndNonNegative,
                Requirement::FiniteInUnitInterval,
                Requirement::NonEmpty,
            ] {
                let structured = invalid_parameter(domain, "gene 3 tolerance", requirement);
                let reason = format!("gene 3 tolerance must be {}", requirement.phrase());
                assert_eq!(
                    structured.to_string(),
                    format!("{}: {reason}", prefix(domain))
                );
            }
        }
        assert_eq!(
            invariant("x").to_string(),
            invalid_options("internal invariant violated: x").to_string()
        );
    }

    #[test]
    fn finite_out_of_range_values_are_not_called_non_finite() {
        let negative = Error::NonFiniteValue {
            context: "dispersion".into(),
            index: Some(1),
            value: -0.1,
        };
        assert_eq!(
            negative.to_string(),
            "out-of-range value in dispersion at index Some(1): -0.1"
        );
        let nan = Error::NonFiniteValue {
            context: "dispersion".into(),
            index: Some(1),
            value: f64::NAN,
        };
        assert_eq!(
            nan.to_string(),
            "non-finite value in dispersion at index Some(1): NaN"
        );
    }
}
