//! Request and output types for [`DeseqBuilder::run`](super::DeseqBuilder::run).
//!
//! An [`Analysis`] names one point on each independent axis of a DESeq2 run
//! (design input, test, dispersion source, mean model, result selection,
//! Cook's replacement and how far to run). Builder options such as thread
//! count, size-factor, IRLS and filtering settings stay on the builder.

use crate::contrasts::{ContrastSpec, FactorLevelContrast, ResultsContrast};
use crate::cooks::{CooksRefitPlan, CooksReplacementOptions};
use crate::design::{
    DesignMatrix, ExpandedFactorInteractionSpec, ExpandedFactorNumericInteractionSpec,
    ExpandedFactorSpec, ExpandedNumericInteractionSpec, ExpandedNumericSpec, FormulaModelFrame,
};
use crate::errors::DeseqError;
use crate::glm::{BetaPriorRefitOptions, ExpandedModelBetaPriorDesignInput, NbinomGlmFit};
use crate::matrix::RowMajorMatrix;
use crate::normalization::Offsets;
use crate::options::{FitType, Precision};
use crate::results::DeseqResults;

use super::{CooksReplacementTestOutput, CountMatrix, DeseqFit};

/// Where the full design comes from.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum DesignInput<'a> {
    /// A design matrix.
    Matrix(&'a DesignMatrix),
    /// A formula evaluated against the builder's stored model frame
    /// ([`DeseqBuilder::model_frame`](super::DeseqBuilder::model_frame)).
    Formula(&'a str),
    /// An expanded design for supplied beta-prior data.
    Expanded(ExpandedDesign<'a>),
    /// No design. Valid only with [`Stage::SizeFactors`].
    None,
}

/// How to obtain the expanded and reported designs for a supplied beta-prior fit.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum ExpandedDesign<'a> {
    /// An explicit pair of matrices and their coefficient groups.
    Matrices(ExpandedModelBetaPriorDesignInput<'a>),
    /// A single factor in count-column order.
    Factor {
        /// Factor name.
        name: &'a str,
        /// Level of each sample.
        sample_levels: &'a [String],
        /// Reference level of the reported design.
        reference: &'a str,
    },
    /// Additive terms with optional pairwise interactions.
    Additive {
        /// Categorical predictors.
        factors: &'a [ExpandedFactorSpec<'a>],
        /// Numeric predictors.
        numeric: &'a [ExpandedNumericSpec<'a>],
        /// Factor-by-factor terms.
        factor_interactions: &'a [ExpandedFactorInteractionSpec<'a>],
        /// Factor-by-numeric terms.
        factor_numeric_interactions: &'a [ExpandedFactorNumericInteractionSpec<'a>],
        /// Numeric-by-numeric terms.
        numeric_interactions: &'a [ExpandedNumericInteractionSpec<'a>],
    },
    /// A formula with primitive predictor data.
    Formula {
        /// Formula describing the design and any offsets.
        formula: &'a str,
        /// Categorical predictors referenced by the formula.
        factors: &'a [ExpandedFactorSpec<'a>],
        /// Numeric predictors referenced by the formula.
        numeric: &'a [ExpandedNumericSpec<'a>],
    },
    /// A formula and typed model frame.
    ModelFrame {
        /// Formula describing the design and any offsets.
        formula: &'a str,
        /// Model frame in count-column order.
        frame: &'a FormulaModelFrame,
    },
}

/// Inputs to the expanded beta-prior fit with fixed dispersions.
///
/// Pass these to [`Analysis::expanded_beta_prior`] and select the test
/// coefficient or contrast on the standard design.
#[derive(Clone, Copy, Debug)]
pub struct SuppliedBetaPrior<'a> {
    /// Per-sample size factors or per-cell normalization factors.
    pub offsets: Offsets<'a>,
    /// Optional observation weights.
    pub weights: Option<&'a RowMajorMatrix<f64>>,
    /// Fixed dispersion per gene.
    pub dispersions: &'a [f64],
    /// Base mean per gene.
    pub base_mean: &'a [f64],
    /// Trend fitted dispersion per gene, used to estimate prior variances.
    pub dispersion_trend: &'a [f64],
    /// Controls for the GLM and the prior variance estimate.
    pub options: &'a BetaPriorRefitOptions,
}

/// Which test to run.
#[derive(Clone, Copy, Debug, Default)]
#[non_exhaustive]
pub enum TestRequest<'a> {
    /// Wald test (DESeq2 `test = "Wald"`).
    #[default]
    Wald,
    /// Likelihood-ratio test against a reduced design. A formula reduced
    /// design requires a formula full design.
    Lrt {
        /// The reduced design.
        reduced: DesignInput<'a>,
    },
}

/// Where the dispersions come from.
#[derive(Clone, Copy, Debug, Default)]
#[non_exhaustive]
pub enum DispersionRequest<'a> {
    /// Estimate gene-wise, trend and MAP dispersions.
    #[default]
    Estimate,
    /// Use one caller-supplied dispersion per gene.
    Fixed(&'a [f64]),
}

/// Mean model used while estimating dispersions.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
#[non_exhaustive]
pub enum MeanModel {
    /// DESeq2's automatic choice between linear and GLM means.
    #[default]
    Auto,
    /// GLM fitted means, unless the builder already selects means
    /// automatically ([`DeseqBuilder::automatic_dispersion_means`](super::DeseqBuilder::automatic_dispersion_means)).
    GlmMu,
    /// Linear-model fitted means (`linearMu = TRUE`).
    LinearMu,
}

/// Which result column to report.
#[derive(Clone, Copy, Debug, Default)]
#[non_exhaustive]
pub enum ResultColumn<'a> {
    /// DESeq2's default: the last design coefficient.
    #[default]
    Default,
    /// A design coefficient by index.
    Coefficient(usize),
    /// A design coefficient by name (`results(name = ...)`).
    Name(&'a str),
    /// A numeric contrast vector over the design coefficients.
    Numeric(&'a [f64]),
    /// A primitive contrast specification.
    Spec(&'a ContrastSpec),
    /// A factor-level contrast with explicit per-sample levels.
    FactorLevel(FactorLevelContrast<'a>),
    /// A DESeq2 `results(contrast = ...)` request.
    Results {
        /// The contrast as given to `results()`.
        contrast: &'a ResultsContrast,
        /// Per-sample levels of the contrast factor, used for DESeq2's
        /// character-contrast all-zero rule.
        sample_levels: Option<&'a [String]>,
        /// A model frame to resolve character contrasts against, instead of
        /// the builder's stored one. Cannot be combined with `sample_levels`.
        model_frame: Option<&'a FormulaModelFrame>,
    },
}

/// Cook's distance outlier replacement.
///
/// Replacement changes the counts that are fitted; it is separate from the
/// builder's [`CooksCutoff`](crate::options::CooksCutoff), which only decides
/// which p-values are set to missing in the result table.
#[derive(Clone, Copy, Debug, Default)]
#[non_exhaustive]
pub enum Replacement<'a> {
    /// DESeq2's default rule (`DESeq(minReplicatesForReplace = 7)`).
    ///
    /// Samples in a model-matrix cell with at least seven samples are
    /// replaceable. Outliers are counts whose Cook's distance exceeds
    /// `qf(.99, p, m - p)`; their counts are replaced by a trimmed mean and
    /// the affected genes are refitted. When no sample is replaceable the
    /// run is identical, bit for bit, to [`Replacement::Off`]. Runs that
    /// stop before result rows, linear-model means and the beta prior do
    /// not replace.
    #[default]
    Default,
    /// No replacement refit (`minReplicatesForReplace = Inf`).
    Off,
    /// Replace outlier counts with caller-chosen options and refit affected genes.
    Cooks(&'a CooksReplacementOptions),
}

/// How far to run.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
#[non_exhaustive]
pub enum Stage {
    /// Size factors and base means.
    SizeFactors,
    /// Gene-wise dispersion estimates.
    GeneWise,
    /// The dispersion trend.
    Trend,
    /// MAP dispersions.
    Map,
    /// The full pipeline with result rows.
    #[default]
    Results,
}

/// One analysis request for [`DeseqBuilder::run`](super::DeseqBuilder::run).
///
/// [`Analysis::new`] defaults to Wald with estimated dispersions, automatic
/// means, the last coefficient and DESeq2's default outlier replacement
/// ([`Replacement::Default`]). Use [`Analysis::replacement`] with
/// [`Replacement::Off`] to fit the counts as given.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Analysis<'a> {
    /// Raw counts.
    pub counts: &'a CountMatrix,
    /// The full design.
    pub design: DesignInput<'a>,
    /// The test.
    pub test: TestRequest<'a>,
    /// The dispersion source.
    pub dispersion: DispersionRequest<'a>,
    /// Numerical target. Defaults to [`Precision::Compatible`].
    pub precision: Precision,
    /// Include natural log p-value and adjusted p-value columns.
    pub log_probabilities: bool,
    /// The mean model for dispersion estimation.
    pub means: MeanModel,
    /// The reported result column.
    pub result: ResultColumn<'a>,
    /// Cook's replacement.
    pub replacement: Replacement<'a>,
    /// How far to run.
    pub stop_after: Stage,
    /// Dispersion trend type for this run; `None` uses the builder's.
    pub fit_type: Option<FitType>,
    /// Shrink the log fold changes with DESeq2's beta prior
    /// (`DESeq(betaPrior = TRUE)`): an expanded model matrix with a
    /// zero-centred normal prior whose variance is estimated from the MLE
    /// fold changes. Needs a formula design without interactions, the Wald
    /// test and estimated dispersions.
    pub beta_prior: bool,
    pub(crate) supplied_beta_prior: Option<SuppliedBetaPrior<'a>>,
    // Refit only the genes that replacement changed when the inputs allow it.
    // The refit then holds those genes alone and has no result table, so only
    // `run_merged` and `run_wald_table`, which never expose it, set this.
    pub(super) selected_refit: bool,
}

impl<'a> Analysis<'a> {
    /// A default analysis of `counts` against a design matrix, with the
    /// same defaults as DESeq2's `DESeq()` and `results()`.
    ///
    /// To fit the counts without outlier replacement:
    ///
    /// ```
    /// # use rsdeseq2::core::{Analysis, CountMatrix, Replacement};
    /// # use rsdeseq2::design::DesignMatrix;
    /// # fn request<'a>(counts: &'a CountMatrix, design: &'a DesignMatrix) -> Analysis<'a> {
    /// Analysis::new(counts, design).replacement(Replacement::Off)
    /// # }
    /// ```
    pub fn new(counts: &'a CountMatrix, design: &'a DesignMatrix) -> Self {
        Self::with_design(counts, DesignInput::Matrix(design))
    }

    /// A default analysis of `counts` against a formula and the builder's model frame.
    pub fn formula(counts: &'a CountMatrix, formula: &'a str) -> Self {
        Self::with_design(counts, DesignInput::Formula(formula))
    }

    /// Fit an expanded beta-prior model with caller-supplied dispersions.
    ///
    /// This workflow uses the default two-sided normal Wald test and ordinary
    /// BH adjustment. Nondefault Wald options, a nondefault filtering alpha
    /// or an explicit filtering theta grid cause an error before fitting.
    pub fn expanded_beta_prior(
        counts: &'a CountMatrix,
        design: ExpandedDesign<'a>,
        input: SuppliedBetaPrior<'a>,
    ) -> Self {
        let mut analysis = Self::with_design(counts, DesignInput::Expanded(design))
            .beta_prior(true)
            .fixed_dispersion(input.dispersions);
        analysis.supplied_beta_prior = Some(input);
        analysis
    }

    /// A size-factor-only analysis without a design.
    pub fn without_design(counts: &'a CountMatrix) -> Self {
        Self::with_design(counts, DesignInput::None).stop_after(Stage::SizeFactors)
    }

    fn with_design(counts: &'a CountMatrix, design: DesignInput<'a>) -> Self {
        Self {
            counts,
            design,
            test: TestRequest::Wald,
            dispersion: DispersionRequest::Estimate,
            precision: Precision::Compatible,
            log_probabilities: false,
            means: MeanModel::Auto,
            result: ResultColumn::Default,
            replacement: Replacement::Default,
            stop_after: Stage::Results,
            fit_type: None,
            beta_prior: false,
            supplied_beta_prior: None,
            selected_refit: false,
        }
    }

    /// Run a likelihood-ratio test against a reduced design matrix.
    pub fn lrt(mut self, reduced: &'a DesignMatrix) -> Self {
        self.test = TestRequest::Lrt {
            reduced: DesignInput::Matrix(reduced),
        };
        self
    }

    /// Run a likelihood-ratio test against a reduced formula.
    pub fn lrt_formula(mut self, reduced: &'a str) -> Self {
        self.test = TestRequest::Lrt {
            reduced: DesignInput::Formula(reduced),
        };
        self
    }

    /// Set the test.
    pub fn test(mut self, test: TestRequest<'a>) -> Self {
        self.test = test;
        self
    }

    /// Use caller-supplied dispersions.
    pub fn fixed_dispersion(mut self, dispersions: &'a [f64]) -> Self {
        self.dispersion = DispersionRequest::Fixed(dispersions);
        self
    }

    /// Set the numerical target for this analysis.
    pub fn precision(mut self, precision: Precision) -> Self {
        self.precision = precision;
        self
    }

    /// Include log probabilities even when the ordinary p-values underflow.
    pub fn log_probabilities(mut self, enabled: bool) -> Self {
        self.log_probabilities = enabled;
        self
    }

    /// Set the mean model for dispersion estimation.
    pub fn means(mut self, means: MeanModel) -> Self {
        self.means = means;
        self
    }

    /// Set the reported result column.
    pub fn result(mut self, result: ResultColumn<'a>) -> Self {
        self.result = result;
        self
    }

    /// Select the outlier replacement rule.
    pub fn replacement(mut self, replacement: Replacement<'a>) -> Self {
        self.replacement = replacement;
        self
    }

    /// Replace Cook's outliers with custom options and refit.
    pub fn cooks_replacement(mut self, options: &'a CooksReplacementOptions) -> Self {
        self.replacement = Replacement::Cooks(options);
        self
    }

    /// Stop after a stage.
    pub fn stop_after(mut self, stage: Stage) -> Self {
        self.stop_after = stage;
        self
    }

    /// Override the builder's dispersion trend type for this run.
    pub fn fit_type(mut self, fit_type: FitType) -> Self {
        self.fit_type = Some(fit_type);
        self
    }

    /// Use DESeq2's beta prior (`DESeq(betaPrior = TRUE)`); see
    /// [`Analysis::beta_prior`](Self#structfield.beta_prior).
    pub fn beta_prior(mut self, beta_prior: bool) -> Self {
        self.beta_prior = beta_prior;
        self
    }
}

/// The output of [`DeseqBuilder::run`](super::DeseqBuilder::run).
///
/// With Cook's replacement the original fit, the refit and the plan are kept
/// separately; [`RunOutput::into_fit_and_results`] merges them the way
/// DESeq2's `refitWithoutOutliers` does.
// The variants differ in size (a fit versus two fits and their results), but
// one value is returned per run and moved a few times, so boxing would only
// add an allocation and an extra dereference for callers.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
#[must_use]
#[non_exhaustive]
pub enum RunOutput {
    /// The fit state after an early [`Stage`].
    Fit(DeseqFit),
    /// A full run without replacement.
    Results {
        /// Final fit state.
        fit: DeseqFit,
        /// Result rows.
        results: DeseqResults,
    },
    /// A full run with Cook's replacement.
    Replacement(CooksReplacementTestOutput),
    /// A full run with DESeq2's beta prior ([`Analysis::beta_prior`]).
    BetaPrior(BetaPriorRunOutput),
}

/// The output of a run with DESeq2's beta prior (`DESeq(betaPrior = TRUE)`).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct BetaPriorRunOutput {
    /// Fit state. With estimated dispersions the GLM fields hold the standard
    /// MLE used by DESeq2 for Cook's distances. With supplied dispersions
    /// they hold the MAP fit collapsed onto the reported design.
    pub fit: DeseqFit,
    /// Result rows from the expanded-model MAP fit.
    pub results: DeseqResults,
    /// The expanded model matrix (one column per factor level).
    pub expanded_design: DesignMatrix,
    /// Beta prior variances on the log2 scale, one per expanded column
    /// (DESeq2's `attr(dds, "betaPriorVar")`).
    pub beta_prior_variance: Vec<f64>,
    /// The MAP fit on the expanded design.
    pub expanded_fit: NbinomGlmFit,
    /// The reported contrast over the expanded columns.
    pub expanded_contrast: Vec<f64>,
    /// Cook's replacement plan, when replacement was requested.
    pub refit_plan: Option<CooksRefitPlan>,
    /// Refit of replaced counts on the reported design, when needed.
    pub refit_fit: Option<Box<DeseqFit>>,
}

impl RunOutput {
    /// The final result rows, if the run reached [`Stage::Results`].
    pub fn results(&self) -> Option<&DeseqResults> {
        match self {
            Self::Fit(_) => None,
            Self::Results { results, .. } => Some(results),
            Self::Replacement(output) => Some(output.results()),
            Self::BetaPrior(output) => Some(&output.results),
        }
    }

    /// The final fit state. After a replacement refit this merges the refitted
    /// genes into the original fit, as DESeq2's `refitWithoutOutliers` does;
    /// otherwise it borrows the fit.
    pub fn fit(&self) -> Result<std::borrow::Cow<'_, DeseqFit>, DeseqError> {
        use std::borrow::Cow;
        match self {
            Self::Fit(fit) | Self::Results { fit, .. } => Ok(Cow::Borrowed(fit)),
            Self::Replacement(output) => {
                let (original, refit, plan) = match output {
                    CooksReplacementTestOutput::Wald(o) => {
                        (&o.original_fit, o.refit_fit.as_ref(), &o.refit_plan)
                    }
                    CooksReplacementTestOutput::Lrt(o) => {
                        (&o.original_fit, o.refit_fit.as_ref(), &o.refit_plan)
                    }
                };
                crate::core::replacement_fit::merge_replacement_fit(original.clone(), refit, plan)
                    .map(Cow::Owned)
            }
            Self::BetaPrior(output) => match &output.refit_plan {
                Some(plan) => crate::core::replacement_fit::merge_replacement_fit(
                    output.fit.clone(),
                    output.refit_fit.as_deref(),
                    plan,
                )
                .map(Cow::Owned),
                None => Ok(Cow::Borrowed(&output.fit)),
            },
        }
    }

    /// The fit before any replacement refit: for runs without replacement
    /// this is the final fit.
    pub fn original_fit(&self) -> &DeseqFit {
        match self {
            Self::Fit(fit) | Self::Results { fit, .. } => fit,
            Self::Replacement(output) => match output {
                CooksReplacementTestOutput::Wald(output) => &output.original_fit,
                CooksReplacementTestOutput::Lrt(output) => &output.original_fit,
            },
            Self::BetaPrior(output) => &output.fit,
        }
    }

    /// The fit (merged with replacement refits) and the final result rows.
    pub fn into_fit_and_results(self) -> Result<(DeseqFit, Option<DeseqResults>), DeseqError> {
        match self {
            Self::Fit(fit) => Ok((fit, None)),
            Self::Results { fit, results } => Ok((fit, Some(results))),
            Self::Replacement(output) => {
                let (fit, results, _plan) = output.into_merged_fit()?;
                Ok((fit, Some(results)))
            }
            Self::BetaPrior(output) => {
                let fit = if let Some(plan) = &output.refit_plan {
                    crate::core::replacement_fit::merge_replacement_fit(
                        output.fit,
                        output.refit_fit.as_deref(),
                        plan,
                    )?
                } else {
                    output.fit
                };
                Ok((fit, Some(output.results)))
            }
        }
    }
}

/// The final state of a run: one fit holding every gene, the result table and
/// the outlier-replacement plan. Returned by
/// [`DeseqBuilder::run_merged`](crate::core::DeseqBuilder::run_merged).
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct MergedRun {
    /// The fit, with the rows of refitted genes replaced. Cook's distances are
    /// those of the original counts, as in DESeq2.
    pub fit: DeseqFit,
    /// The final result rows; `None` when the request stops before testing.
    pub results: Option<DeseqResults>,
    /// The replacement plan; `None` for runs without outlier replacement.
    pub replacement: Option<CooksRefitPlan>,
}
