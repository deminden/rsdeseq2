//! The single `run` entry point (design note 4.2).
//!
//! `run` validates an [`Analysis`] once, resolves the design and the result
//! request to a canonical form, and runs the requested stages.

use crate::errors::{ErrorKind, RunConflict, invalid_dimensions, missing_prerequisite};
use std::borrow::Cow;

use super::super::{
    Analysis, ContrastSpec, CooksReplacementTestOutput, DeseqBuilder, DeseqError, DeseqFit,
    DeseqResults, DesignInput, DesignMatrix, DispersionRequest, FactorLevelContrast, FitType,
    MeanModel, MergedRun, Replacement, ResultColumn, ResultsContrast, RunOutput, Stage,
    TestRequest, default_results_coefficient, factor_level_contrast_from_model_frame,
    factor_level_contrast_from_sample_levels, resolve_coefficient_index,
};
use super::fit::{ResultDispersions, TestData};

/// A result request after names, defaults and `results()` contrasts are resolved.
pub(super) enum Column<'a> {
    Coefficient(usize),
    Numeric(&'a [f64]),
    Spec(Cow<'a, ContrastSpec>),
    FactorLevel(FactorLevelContrast<'a>),
}

fn invalid_run(conflict: RunConflict) -> DeseqError {
    DeseqError::InvalidRun { conflict }
}

fn unsupported(feature: &str) -> DeseqError {
    DeseqError::UnsupportedFeature {
        feature: format!("run: {feature}"),
    }
}

impl DeseqBuilder {
    /// Run one analysis.
    ///
    /// This is the single entry point for the DESeq2 pipeline: every axis of
    /// the run (design, test, dispersion source, mean model, reported column,
    /// Cook's replacement and early stopping) is a field of [`Analysis`].
    /// Invalid combinations are rejected before any work is done.
    ///
    /// ```
    /// # use rsdeseq2::prelude::*;
    /// # use rsdeseq2::{DeseqError, core::CountMatrix};
    /// # fn main() -> Result<(), DeseqError> {
    /// let counts = CountMatrix::from_row_major_u32(
    ///     4,
    ///     6,
    ///     vec![
    ///         10, 12, 11, 30, 33, 29, //
    ///         5, 6, 7, 5, 7, 6, //
    ///         100, 90, 95, 120, 110, 130, //
    ///         40, 45, 38, 20, 22, 25,
    ///     ],
    /// )?;
    /// let design = DesignMatrix::from_row_major(
    ///     6,
    ///     2,
    ///     vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    ///     Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    /// )?;
    /// let dispersions = [0.1; 4];
    /// let analysis = Analysis::new(&counts, &design)
    ///     .result(ResultColumn::Name("condition_B_vs_A"))
    ///     .fixed_dispersion(&dispersions);
    /// let output = DeseqBuilder::new().run(&analysis)?;
    /// assert_eq!(output.results().unwrap().rows.len(), 4);
    /// # Ok(())
    /// # }
    /// ```
    pub fn run(&self, analysis: &Analysis<'_>) -> Result<RunOutput, DeseqError> {
        self.in_pool(|| {
            validate_analysis(analysis)?;
            let mut output = if self.gene_wise_dispersion_options.precision == analysis.precision
                && self.irls_options.precision == analysis.precision
            {
                self.run_validated(analysis)
            } else {
                let mut builder = self.clone();
                builder.gene_wise_dispersion_options.precision = analysis.precision;
                builder.irls_options.precision = analysis.precision;
                builder.run_validated(analysis)
            }?;
            if analysis.log_probabilities {
                super::log_probabilities::add_log_probabilities(
                    &mut output,
                    &self.wald_test_options,
                )?;
            }
            Ok(output)
        })
    }

    /// Run an analysis and return only its final state: the fit merged with
    /// the outlier-replacement refit, the results and the replacement plan.
    ///
    /// The values equal those of [`run`](Self::run) followed by
    /// [`into_merged_fit`](crate::core::CooksReplacementTestOutput::into_merged_fit),
    /// bit for bit, but only the genes that replacement changed are refitted,
    /// which about halves the time when few genes have outliers. All genes are
    /// refitted when a refitted gene could depend on the others or needs
    /// row-aligned input: with normalization factors, observation weights,
    /// control genes, formula sample factors, t tests, supplied dispersions,
    /// Converged precision or log probabilities.
    ///
    /// ```
    /// use rsdeseq2::matrix::CountMatrix;
    /// use rsdeseq2::prelude::{Analysis, DeseqBuilder, DesignMatrix};
    /// # fn main() -> Result<(), rsdeseq2::DeseqError> {
    /// let counts = CountMatrix::from_row_major_u32(
    ///     4,
    ///     6,
    ///     vec![
    ///         10, 12, 9, 30, 28, 33, 50, 48, 52, 25, 27, 24, //
    ///         80, 85, 79, 81, 77, 90, 15, 14, 18, 16, 13, 17,
    ///     ],
    /// )?;
    /// let design = DesignMatrix::from_row_major(
    ///     6,
    ///     2,
    ///     vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    ///     None,
    /// )?;
    /// let analysis = Analysis::new(&counts, &design).fixed_dispersion(&[0.1; 4]);
    /// let run = DeseqBuilder::new().run_merged(&analysis)?;
    /// assert_eq!(run.results.unwrap().rows.len(), 4);
    /// # Ok(())
    /// # }
    /// ```
    pub fn run_merged(&self, analysis: &Analysis<'_>) -> Result<MergedRun, DeseqError> {
        let output = self.run_selected_refit(analysis)?;
        if let RunOutput::Replacement(output) = output {
            let (fit, results, plan) = output.into_merged_fit()?;
            return Ok(MergedRun {
                fit,
                results: Some(results),
                replacement: Some(plan),
            });
        }
        let replacement = match &output {
            RunOutput::BetaPrior(output) => output.refit_plan.clone(),
            _ => None,
        };
        let (fit, results) = output.into_fit_and_results()?;
        Ok(MergedRun {
            fit,
            results,
            replacement,
        })
    }

    /// Run with a refit that may hold only the selected genes. The original
    /// fit and the final results equal those of `run`; callers must not expose
    /// the refit.
    pub(crate) fn run_selected_refit(
        &self,
        analysis: &Analysis<'_>,
    ) -> Result<RunOutput, DeseqError> {
        self.run(&Analysis {
            selected_refit: !analysis.log_probabilities,
            ..*analysis
        })
    }

    fn run_validated(&self, analysis: &Analysis<'_>) -> Result<RunOutput, DeseqError> {
        let counts = analysis.counts;
        match analysis.design {
            DesignInput::Expanded(design) => self.run_supplied_prior(
                analysis,
                design,
                analysis.supplied_beta_prior.ok_or_else(|| {
                    unsupported("an expanded design requires supplied beta-prior data")
                })?,
            ),
            DesignInput::None => self
                .normalize_for_fit(counts, None)
                .map(|stage| RunOutput::Fit(stage.fit)),
            DesignInput::Matrix(design) => {
                let reduced = match analysis.test {
                    TestRequest::Wald => None,
                    TestRequest::Lrt {
                        reduced: DesignInput::Matrix(reduced),
                    } => Some(reduced),
                    TestRequest::Lrt { .. } => {
                        return Err(invalid_run(RunConflict::ReducedFormulaNeedsFullFormula));
                    }
                };
                self.run_matrix(analysis, design, reduced)
            }
            DesignInput::Formula(formula) if analysis.beta_prior => {
                self.run_beta_prior(analysis, formula)
            }
            DesignInput::Formula(formula) => {
                let full = self.formula_design_for_fitting(formula)?;
                let reduced = match analysis.test {
                    TestRequest::Wald => None,
                    TestRequest::Lrt {
                        reduced: DesignInput::Formula(reduced),
                    } => Some(Cow::Owned(self.reduced_formula_design(&full, reduced)?)),
                    TestRequest::Lrt {
                        reduced: DesignInput::Matrix(reduced),
                    } => Some(Cow::Borrowed(reduced)),
                    TestRequest::Lrt { .. } => {
                        return Err(invalid_run(RunConflict::ReducedDesignRequired));
                    }
                };
                let builder = self.with_formula_offsets(counts, &full)?;
                builder.run_matrix(analysis, &full.design.standard_design, reduced.as_deref())
            }
        }
    }

    /// `DESeq(betaPrior = TRUE)`: the usual run up to MAP dispersions on the
    /// standard design, then the expanded-model prior fit.
    fn run_beta_prior(
        &self,
        analysis: &Analysis<'_>,
        formula: &str,
    ) -> Result<RunOutput, DeseqError> {
        let full = self.formula_design_for_fitting(formula)?;
        let builder = self.with_formula_offsets(analysis.counts, &full)?;
        let design = &full.design.standard_design;
        let mut levels = Vec::new();
        let column = builder.resolve_column(analysis.result, design, &mut levels)?;
        let contrast = match column {
            Column::Coefficient(index) => {
                let mut unit = vec![0.0; design.n_coefficients()];
                *unit.get_mut(index).ok_or_else(|| {
                    invalid_dimensions(
                        "beta-prior coefficient index",
                        design.n_coefficients().saturating_sub(1),
                        index,
                    )
                })? = 1.0;
                unit
            }
            Column::Numeric(values) => values.to_vec(),
            Column::Spec(spec) => crate::contrasts::resolve_contrast(design, &spec)?,
            Column::FactorLevel(_) => {
                return Err(unsupported(
                    "a beta-prior run with a sample-level factor contrast",
                ));
            }
        };
        if contrast.len() != design.n_coefficients() {
            return Err(DeseqError::InvalidDimensions {
                context: "beta-prior contrast".to_string(),
                expected: design.n_coefficients(),
                actual: contrast.len(),
            });
        }
        let map = Analysis {
            stop_after: Stage::Map,
            result: ResultColumn::Default,
            beta_prior: false,
            ..*analysis
        };
        let fit = builder.run_matrix(&map, design, None)?.into_fit_only()?;
        builder
            .wald_beta_prior(analysis.counts, &full, fit, &contrast)
            .map(RunOutput::BetaPrior)
    }

    fn run_matrix(
        &self,
        analysis: &Analysis<'_>,
        design: &DesignMatrix,
        reduced: Option<&DesignMatrix>,
    ) -> Result<RunOutput, DeseqError> {
        // A model frame supplied with a `results()` contrast replaces the
        // stored one for this run: it is validated against the design and
        // recorded on the fit, as the `_from_model_frame` methods do.
        if let ResultColumn::Results {
            model_frame: Some(frame),
            ..
        } = analysis.result
        {
            let framed = self.clone().try_model_frame(frame.clone())?;
            return framed.run_matrix_framed(analysis, design, reduced);
        }
        self.run_matrix_framed(analysis, design, reduced)
    }

    fn run_matrix_framed(
        &self,
        analysis: &Analysis<'_>,
        design: &DesignMatrix,
        reduced: Option<&DesignMatrix>,
    ) -> Result<RunOutput, DeseqError> {
        let counts = analysis.counts;
        let builder = match (analysis.dispersion, analysis.means) {
            (DispersionRequest::Estimate, MeanModel::Auto) => {
                self.with_automatic_dispersion_means()
            }
            _ => Cow::Borrowed(self),
        };
        // A per-run trend type that differs from the builder's. Fixed
        // dispersions and the stages before the trend do not use it.
        let trend = analysis
            .fit_type
            .filter(|fit_type| *fit_type != self.fit_type)
            .filter(|_| matches!(analysis.dispersion, DispersionRequest::Estimate))
            .filter(|_| !matches!(analysis.stop_after, Stage::SizeFactors | Stage::GeneWise));
        if analysis.stop_after != Stage::Results {
            return builder
                .estimate_dispersions_through(
                    counts,
                    design,
                    analysis.means,
                    trend.unwrap_or(self.fit_type),
                    analysis.stop_after,
                )
                .map(|stage| RunOutput::Fit(stage.fit));
        }
        let mut levels = Vec::new();
        let column = self.resolve_column(analysis.result, design, &mut levels)?;
        let default_options;
        let replacement = match analysis.replacement {
            Replacement::Off => None,
            Replacement::Cooks(options) => Some(options),
            Replacement::Default => {
                default_options = default_replacement(analysis, design)?;
                default_options.as_ref()
            }
        };
        let data = TestData {
            counts,
            full: design,
            reduced,
        };
        let dispersions = match analysis.dispersion {
            DispersionRequest::Fixed(dispersions) => ResultDispersions::Supplied(dispersions),
            DispersionRequest::Estimate => ResultDispersions::Estimated {
                means: if replacement.is_some() {
                    MeanModel::GlmMu
                } else {
                    analysis.means
                },
                fit_type: trend.unwrap_or(self.fit_type),
                filter_factor_levels: replacement.is_some()
                    || (analysis.means != MeanModel::LinearMu
                        && trend != Some(FitType::Parametric)),
            },
        };
        match replacement {
            Some(options) => {
                builder.fit_replacement(data, column, dispersions, options, analysis.selected_refit)
            }
            None => results(builder.fit_results(data, column, dispersions)),
        }
    }

    pub(super) fn resolve_column<'a>(
        &'a self,
        request: ResultColumn<'a>,
        design: &DesignMatrix,
        levels: &'a mut Vec<String>,
    ) -> Result<Column<'a>, DeseqError> {
        Ok(match request {
            ResultColumn::Default => Column::Coefficient(default_results_coefficient(design)?),
            ResultColumn::Coefficient(index) => Column::Coefficient(index),
            ResultColumn::Name(name) => {
                Column::Coefficient(resolve_coefficient_index(design, name)?)
            }
            ResultColumn::Numeric(contrast) => Column::Numeric(contrast),
            ResultColumn::Spec(spec) => Column::Spec(Cow::Borrowed(spec)),
            ResultColumn::FactorLevel(contrast) => Column::FactorLevel(contrast),
            ResultColumn::Results {
                contrast,
                sample_levels,
                model_frame,
            } => {
                let from_frame = match (model_frame, sample_levels) {
                    (Some(frame), None) => factor_level_contrast_from_model_frame(contrast, frame)?,
                    (Some(_), Some(_)) => {
                        return Err(invalid_run(RunConflict::DuplicateContrastMetadata));
                    }
                    (None, None) => self.model_frame_factor_level_contrast(contrast)?,
                    (None, Some(_)) => None,
                };
                if let Some(factor_contrast) = from_frame {
                    return Ok(Column::FactorLevel(factor_contrast));
                }
                match contrast {
                    ResultsContrast::Character {
                        factor,
                        numerator,
                        denominator,
                        reference,
                    } => {
                        let sample_levels = sample_levels.ok_or_else(|| {
                            missing_prerequisite(
                                ErrorKind::Options,
                                "character results contrast",
                                "sample levels for contrastAllZero",
                            )
                        })?;
                        levels.extend(sample_levels.iter().cloned());
                        Column::FactorLevel(factor_level_contrast_from_sample_levels(
                            factor,
                            numerator,
                            denominator,
                            reference.as_deref(),
                            levels,
                        )?)
                    }
                    ResultsContrast::List { .. } | ResultsContrast::Numeric(_) => {
                        Column::Spec(Cow::Owned(contrast.as_contrast_spec()))
                    }
                }
            }
        })
    }
}

fn shape_error(expected: &str, output: &RunOutput) -> DeseqError {
    let actual = match output {
        RunOutput::Fit(_) => "an early-stage fit",
        RunOutput::Results { .. } => "a fit with results",
        RunOutput::Replacement(CooksReplacementTestOutput::Wald(_)) => "a Wald replacement output",
        RunOutput::Replacement(CooksReplacementTestOutput::Lrt(_)) => "an LRT replacement output",
        RunOutput::BetaPrior(_) => "a beta-prior output",
    };
    DeseqError::InvalidOptions {
        reason: format!("run returned {actual} where {expected} was expected"),
    }
}

impl RunOutput {
    pub(in super::super) fn into_fit_only(self) -> Result<DeseqFit, DeseqError> {
        match self {
            Self::Fit(fit) | Self::Results { fit, .. } => Ok(fit),
            other => Err(shape_error("a fit", &other)),
        }
    }
}

fn results(output: Result<(DeseqFit, DeseqResults), DeseqError>) -> Result<RunOutput, DeseqError> {
    output.map(|(fit, results)| RunOutput::Results { fit, results })
}

fn validate_analysis(analysis: &Analysis<'_>) -> Result<(), DeseqError> {
    let early = analysis.stop_after != Stage::Results;
    if matches!(analysis.design, DesignInput::None) && analysis.stop_after != Stage::SizeFactors {
        return Err(invalid_run(RunConflict::DesignRequired));
    }
    if matches!(
        analysis.test,
        TestRequest::Lrt {
            reduced: DesignInput::None
        }
    ) {
        return Err(invalid_run(RunConflict::ReducedDesignRequired));
    }
    if let DispersionRequest::Fixed(dispersions) = analysis.dispersion {
        if early {
            return Err(invalid_run(RunConflict::FixedDispersionEarlyStop));
        }
        if analysis.means != MeanModel::Auto {
            return Err(invalid_run(RunConflict::FixedDispersionMeanModel));
        }
        if dispersions.len() != analysis.counts.n_genes() {
            return Err(DeseqError::InvalidDimensions {
                context: "run fixed dispersions".to_string(),
                expected: analysis.counts.n_genes(),
                actual: dispersions.len(),
            });
        }
    }
    let expanded = matches!(analysis.design, DesignInput::Expanded(_));
    if expanded && !analysis.beta_prior {
        return Err(unsupported("an expanded design requires the beta prior"));
    }
    if analysis.beta_prior {
        if !expanded && !matches!(analysis.design, DesignInput::Formula(_)) {
            return Err(invalid_run(RunConflict::BetaPriorNeedsFormula));
        }
        if !matches!(analysis.test, TestRequest::Wald) {
            return Err(invalid_run(RunConflict::BetaPriorNeedsWald));
        }
        if expanded {
            if analysis.supplied_beta_prior.is_none() {
                return Err(unsupported(
                    "an expanded design requires supplied beta-prior data",
                ));
            }
            if !matches!(analysis.dispersion, DispersionRequest::Fixed(_)) {
                return Err(unsupported("an expanded design requires fixed dispersions"));
            }
        } else if !matches!(analysis.dispersion, DispersionRequest::Estimate) {
            return Err(invalid_run(RunConflict::BetaPriorNeedsEstimatedDispersion));
        }
        if early {
            return Err(invalid_run(RunConflict::BetaPriorEarlyStop));
        }
        if !expanded && matches!(analysis.replacement, Replacement::Cooks(_)) {
            return Err(unsupported("Cook's replacement with the beta prior"));
        }
    }
    if early {
        if matches!(analysis.replacement, Replacement::Cooks(_)) {
            return Err(invalid_run(RunConflict::ReplacementEarlyStop));
        }
        if !matches!(analysis.result, ResultColumn::Default) {
            return Err(invalid_run(RunConflict::ResultColumnEarlyStop));
        }
        if !matches!(analysis.test, TestRequest::Wald) {
            return Err(invalid_run(RunConflict::LrtEarlyStop));
        }
    }
    if matches!(
        (analysis.design, analysis.test),
        (
            DesignInput::Matrix(_),
            TestRequest::Lrt {
                reduced: DesignInput::Formula(_)
            }
        )
    ) {
        return Err(invalid_run(RunConflict::ReducedFormulaNeedsFullFormula));
    }
    if matches!(
        analysis.result,
        ResultColumn::Results {
            sample_levels: Some(_),
            model_frame: Some(_),
            ..
        }
    ) {
        return Err(invalid_run(RunConflict::DuplicateContrastMetadata));
    }
    if analysis.means == MeanModel::LinearMu
        && matches!(analysis.replacement, Replacement::Cooks(_))
    {
        return Err(unsupported("Cook's replacement with linear-mu dispersions"));
    }
    Ok(())
}

/// Resolve [`Replacement::Default`] for a run that reaches result rows. See
/// `docs/provenance/specs/replacement_defaults.md`.
fn default_replacement(
    analysis: &Analysis<'_>,
    design: &DesignMatrix,
) -> Result<Option<crate::cooks::CooksReplacementOptions>, DeseqError> {
    if analysis.means == MeanModel::LinearMu {
        return Ok(None);
    }
    crate::cooks::CooksReplacementOptions::for_design(design, 7)
}
