//! Conditions a shrinkage fit reports without stopping.

use std::fmt;

/// A condition reported by a shrinkage fit that did not stop it.
///
/// [`ShrinkageWarning::kind`] gives a stable identifier for programs, and
/// `Display` gives a sentence for people. The wording is this crate's own.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ShrinkageWarning {
    /// The sequential quadratic solver for the prior weights reached its
    /// iteration limit.
    MixtureSolverIterationLimit {
        /// Iterations used, when the solver reports them.
        iterations: Option<usize>,
        /// The iteration limit.
        limit: usize,
    },
    /// The prior weights did not meet the convergence tolerance.
    MixtureWeightsNotConverged {
        /// Iterations used, when the solver reports them.
        iterations: Option<usize>,
        /// The convergence tolerance on the optimality residual.
        tolerance: f64,
    },
    /// A half-uniform prior was fitted without a null-biased penalty.
    HalfUniformWithoutNullPenalty,
    /// A grid range was given for a normal or half-normal prior, which has no
    /// bounded support; the range was ignored.
    GridRangeIgnored {
        /// The requested lower end.
        lower: f64,
        /// The requested upper end.
        upper: f64,
    },
    /// Some local error rates were missing, so q-values were filled by
    /// recycling the available ones, and their number does not divide the
    /// number of estimates.
    QvaluesRecycledUnevenly {
        /// Number of estimates.
        estimates: usize,
        /// Number of estimates with a local error rate.
        available: usize,
    },
    /// The supplied likelihood returned NaN for inputs that were not NaN.
    LikelihoodNotANumber,
    /// The supplied likelihood's parameter vectors have lengths that are not
    /// multiples of each other, so shorter ones were recycled.
    LikelihoodLengthsRecycled,
    /// Degrees of freedom were supplied for a likelihood that does not use them.
    DegreesOfFreedomIgnored,
    /// A gene's posterior optimization stopped before convergence.
    PosteriorNotConverged {
        /// Why the optimizer stopped.
        stop: PosteriorStop,
    },
}

/// Why a posterior optimization stopped early.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum PosteriorStop {
    /// No step along the search direction lowered the objective enough.
    LineSearchFailed,
    /// The objective or its gradient was not finite at the starting point.
    NonFiniteStart,
    /// The iteration limit was reached.
    IterationLimit,
    /// No representable step decreased the objective.
    NoDescentStep,
    /// Another stopping condition.
    Other,
}

impl PosteriorStop {
    /// Classify an optimizer's own stop message.
    pub(crate) fn from_message(message: &str) -> Self {
        if message.contains("line search") {
            Self::LineSearchFailed
        } else if message.contains("not finite at the start") {
            Self::NonFiniteStart
        } else if message.contains("iteration limit") {
            Self::IterationLimit
        } else if message.contains("descent step") {
            Self::NoDescentStep
        } else {
            Self::Other
        }
    }
}

impl ShrinkageWarning {
    /// A stable identifier, used for example as the R condition class
    /// `rsdeseq2_<kind>`.
    pub fn kind(&self) -> &'static str {
        match self {
            Self::MixtureSolverIterationLimit { .. } => "mixture_solver_iteration_limit",
            Self::MixtureWeightsNotConverged { .. } => "mixture_weights_not_converged",
            Self::HalfUniformWithoutNullPenalty => "half_uniform_without_null_penalty",
            Self::GridRangeIgnored { .. } => "grid_range_ignored",
            Self::QvaluesRecycledUnevenly { .. } => "qvalues_recycled_unevenly",
            Self::LikelihoodNotANumber => "likelihood_not_a_number",
            Self::LikelihoodLengthsRecycled => "likelihood_lengths_recycled",
            Self::DegreesOfFreedomIgnored => "degrees_of_freedom_ignored",
            Self::PosteriorNotConverged { .. } => "posterior_not_converged",
        }
    }
}

fn iterations(iterations: Option<usize>) -> String {
    iterations.map_or_else(String::new, |n| format!(" after {n} iterations"))
}

impl fmt::Display for ShrinkageWarning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MixtureSolverIterationLimit {
                iterations: used,
                limit,
            } => write!(
                f,
                "the prior-weight solver stopped at its limit of {limit} iterations{}; \
                 the fitted prior and the shrunken estimates may be inaccurate. \
                 Raise the solver's iteration limit (MixtureSqpOptions in Rust).",
                iterations(*used)
            ),
            Self::MixtureWeightsNotConverged {
                iterations: used,
                tolerance,
            } => write!(
                f,
                "the prior weights did not reach the convergence tolerance {tolerance:e}{}; \
                 the shrunken estimates may be inaccurate. Raise the iteration limit \
                 (MixtureFitOptions::max_iterations in Rust) or check the input for \
                 extreme standard errors.",
                iterations(*used)
            ),
            Self::HalfUniformWithoutNullPenalty => f.write_str(
                "a half-uniform prior was fitted without a null-biased penalty, which tends \
                 to understate local false sign rates; use the null-biased penalty with this \
                 prior family.",
            ),
            Self::GridRangeIgnored { lower, upper } => write!(
                f,
                "the grid range [{lower}, {upper}] applies only to uniform prior families \
                 and was ignored for this normal or half-normal prior.",
            ),
            Self::QvaluesRecycledUnevenly {
                estimates,
                available,
            } => write!(
                f,
                "only {available} of {estimates} estimates have a local error rate, and \
                 {available} does not divide {estimates}; q-values for the others were filled \
                 by cycling through the available ones. Ignore q-values for estimates without \
                 a local error rate.",
            ),
            Self::LikelihoodNotANumber => f.write_str(
                "the supplied likelihood returned NaN for finite inputs; posterior summaries \
                 that depend on those values are missing. Check the likelihood's parameter \
                 ranges.",
            ),
            Self::LikelihoodLengthsRecycled => f.write_str(
                "the supplied likelihood's parameter vectors have lengths that are not \
                 multiples of one another, so shorter ones were repeated; supply one value \
                 per estimate.",
            ),
            Self::DegreesOfFreedomIgnored => f.write_str(
                "the supplied degrees of freedom were ignored because the chosen likelihood \
                 does not use them; drop them or choose a Student t likelihood.",
            ),
            Self::PosteriorNotConverged { stop } => {
                let reason = match stop {
                    PosteriorStop::LineSearchFailed => {
                        "the line search found no sufficient decrease"
                    }
                    PosteriorStop::NonFiniteStart => "the objective was not finite at the start",
                    PosteriorStop::IterationLimit => "it reached its iteration limit",
                    PosteriorStop::NoDescentStep => "no representable step decreased the objective",
                    PosteriorStop::Other => "it stopped early",
                };
                write!(
                    f,
                    "a posterior fit stopped before converging because {reason}; that gene's \
                     shrunken estimate may be inaccurate. Use Converged precision or check \
                     the gene's counts."
                )
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinds_are_distinct_and_messages_name_no_other_project() {
        let all = [
            ShrinkageWarning::MixtureSolverIterationLimit {
                iterations: Some(5),
                limit: 5,
            },
            ShrinkageWarning::MixtureWeightsNotConverged {
                iterations: None,
                tolerance: 1e-8,
            },
            ShrinkageWarning::HalfUniformWithoutNullPenalty,
            ShrinkageWarning::GridRangeIgnored {
                lower: -1.0,
                upper: 1.0,
            },
            ShrinkageWarning::QvaluesRecycledUnevenly {
                estimates: 5,
                available: 2,
            },
            ShrinkageWarning::LikelihoodNotANumber,
            ShrinkageWarning::LikelihoodLengthsRecycled,
            ShrinkageWarning::DegreesOfFreedomIgnored,
            ShrinkageWarning::PosteriorNotConverged {
                stop: PosteriorStop::LineSearchFailed,
            },
        ];
        let kinds = all
            .iter()
            .map(ShrinkageWarning::kind)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(kinds.len(), all.len());
        for warning in &all {
            let text = warning.to_string().to_lowercase();
            for name in ["ashr", "mixsqp", "github", "help(", "options("] {
                assert!(!text.contains(name), "{text}");
            }
        }
    }
}
