//! Expanded Wald fits using a supplied dispersion and trend.
use std::borrow::Cow;

use crate::contrasts::resolve_contrast;
use crate::design::{
    expanded_additive_design_with_all_interactions, expanded_factor_design,
    expanded_formula_design_with_offsets, expanded_formula_design_with_offsets_from_model_frame,
};
use crate::errors::{invalid_dimensions, invalid_options};
use crate::glm::{ExpandedModelBetaPriorDesignInput, ExpandedModelBetaPriorGlmFit, GlmInput};
use crate::normalization::{
    Offsets, base_variance, base_variance_with_weights, normalized_counts_for_rows,
};
use crate::results::{
    ExpandedBetaPriorInput, WaldTarget, formula_normalization_factor_offsets,
    formula_size_factor_offsets,
};

use super::super::{
    Analysis, BaseFitInput, BetaPriorRunOutput, DeseqBuilder, DeseqError, DeseqFit, DesignMatrix,
    DispersionRequest, ExpandedDesign, IndependentFilteringOptions, Replacement, RunOutput,
    SuppliedBetaPrior, attach_glm_fit,
};
use super::run::Column;

struct Layout<'a> {
    standard: Cow<'a, DesignMatrix>,
    expanded: Cow<'a, DesignMatrix>,
    groups: Cow<'a, [Vec<usize>]>,
    log_offsets: Vec<f64>,
}

impl<'a> Layout<'a> {
    fn new(design: ExpandedDesign<'a>) -> Result<Self, DeseqError> {
        let design = match design {
            ExpandedDesign::Matrices(input) => {
                return Ok(Self {
                    standard: Cow::Borrowed(input.standard_design),
                    expanded: Cow::Borrowed(input.expanded_design),
                    groups: Cow::Borrowed(input.coefficient_groups),
                    log_offsets: Vec::new(),
                });
            }
            ExpandedDesign::Factor {
                name,
                sample_levels,
                reference,
            } => {
                let design = expanded_factor_design(name, sample_levels, reference)?;
                return Ok(Self {
                    standard: Cow::Owned(design.standard_design),
                    expanded: Cow::Owned(design.expanded_design),
                    groups: Cow::Owned(design.coefficient_groups),
                    log_offsets: Vec::new(),
                });
            }
            ExpandedDesign::Additive {
                factors,
                numeric,
                factor_interactions,
                factor_numeric_interactions,
                numeric_interactions,
            } => {
                let design = expanded_additive_design_with_all_interactions(
                    factors,
                    numeric,
                    factor_interactions,
                    factor_numeric_interactions,
                    numeric_interactions,
                )?;
                return Ok(Self {
                    standard: Cow::Owned(design.standard_design),
                    expanded: Cow::Owned(design.expanded_design),
                    groups: Cow::Owned(design.coefficient_groups),
                    log_offsets: Vec::new(),
                });
            }
            ExpandedDesign::Formula {
                formula,
                factors,
                numeric,
            } => expanded_formula_design_with_offsets(formula, factors, numeric)?,
            ExpandedDesign::ModelFrame { formula, frame } => {
                expanded_formula_design_with_offsets_from_model_frame(formula, frame)?
            }
        };
        Ok(Self {
            standard: Cow::Owned(design.design.standard_design),
            expanded: Cow::Owned(design.design.expanded_design),
            groups: Cow::Owned(design.design.coefficient_groups),
            log_offsets: design.offsets,
        })
    }

    fn design_input(&self) -> ExpandedModelBetaPriorDesignInput<'_> {
        ExpandedModelBetaPriorDesignInput {
            standard_design: &self.standard,
            expanded_design: &self.expanded,
            coefficient_groups: &self.groups,
        }
    }
}

impl DeseqBuilder {
    pub(super) fn run_supplied_prior(
        &self,
        analysis: &Analysis<'_>,
        design: ExpandedDesign<'_>,
        supplied: SuppliedBetaPrior<'_>,
    ) -> Result<RunOutput, DeseqError> {
        if self.wald_test_options != Default::default() {
            return Err(invalid_options(
                "supplied beta-prior fits require the default two-sided normal Wald test",
            ));
        }
        // Default builders and those explicitly opting out both use plain BH.
        let filter = &self.independent_filtering_options;
        if filter.alpha != IndependentFilteringOptions::default().alpha || filter.theta.is_some() {
            return Err(invalid_options(
                "supplied beta-prior fits do not support independent-filtering alpha or theta",
            ));
        }
        let layout = Layout::new(design)?;
        let mut levels = Vec::new();
        let column = self.resolve_column(analysis.result, &layout.standard, &mut levels)?;
        let resolved;
        let target = match column {
            Column::Coefficient(index) => WaldTarget::Coefficient(index),
            Column::Numeric(values) => WaldTarget::Contrast(values),
            Column::Spec(spec) => {
                resolved = resolve_contrast(&layout.standard, &spec)?;
                WaldTarget::Contrast(&resolved)
            }
            Column::FactorLevel(_) => {
                return Err(invalid_options(
                    "beta prior requires a coefficient or numeric contrast",
                ));
            }
        };

        let counts = analysis.counts;
        let sample_factors;
        let assay_factors;
        let offsets = match supplied.offsets {
            Offsets::PerSample(factors) => {
                sample_factors =
                    formula_size_factor_offsets(factors, &layout.log_offsets, counts.n_samples())?;
                Offsets::PerSample(sample_factors.as_deref().unwrap_or(factors))
            }
            Offsets::PerCell(factors) => {
                assay_factors =
                    formula_normalization_factor_offsets(counts, factors, &layout.log_offsets)?;
                Offsets::PerCell(assay_factors.as_ref().unwrap_or(factors))
            }
        };
        let DispersionRequest::Fixed(dispersions) = analysis.dispersion else {
            return Err(invalid_options(
                "beta prior requires fixed dispersions for an expanded design",
            ));
        };
        let glm = GlmInput {
            counts,
            offsets,
            dispersions,
            weights: supplied.weights,
        };
        let mut options = supplied.options.clone();
        options.fit_options.precision = analysis.precision;
        let input = ExpandedBetaPriorInput {
            glm,
            design: layout.design_input(),
            base_mean: supplied.base_mean,
            disp_fit: supplied.dispersion_trend,
            gene_names: counts.gene_names(),
            options,
        };
        let (original, results, plan, refit, cooks) = match analysis.replacement {
            // The supplied-prior path replaces only on an explicit request.
            Replacement::Off | Replacement::Default => {
                let output = input.fit(target)?;
                (output.fit, output.results, None, None, None)
            }
            Replacement::Cooks(options) => {
                let output = input.fit_with_replacement(target, options)?;
                let refit = output
                    .refit
                    .map(|refit| {
                        self.supplied_prior_fit(
                            GlmInput {
                                counts: &output.refit_plan.replacement.replaced_counts,
                                ..glm
                            },
                            &layout.standard,
                            &output.refit_plan.replaced_base_mean,
                            supplied.dispersion_trend,
                            refit.fit,
                        )
                        .map(|(fit, _, _)| Box::new(fit))
                    })
                    .transpose()?;
                (
                    output.original.fit,
                    output.results,
                    Some(output.refit_plan),
                    refit,
                    Some(output.cooks),
                )
            }
        };
        let mut contrast = vec![0.0; layout.expanded.n_coefficients()];
        match target {
            WaldTarget::Coefficient(index) => {
                let group = &layout.groups[index];
                for &index in group {
                    contrast[index] = 1.0 / group.len() as f64;
                }
            }
            WaldTarget::Contrast(standard) => {
                for (&weight, group) in standard.iter().zip(layout.groups.iter()) {
                    for &index in group {
                        contrast[index] += weight / group.len() as f64;
                    }
                }
            }
        }
        let (mut fit, expanded_fit, beta_prior_variance) = self.supplied_prior_fit(
            glm,
            &layout.standard,
            supplied.base_mean,
            supplied.dispersion_trend,
            original,
        )?;
        if let Some(cooks) = cooks {
            fit.cooks = Some(cooks.cooks);
            fit.max_cooks = Some(cooks.max_cooks);
        }
        Ok(RunOutput::BetaPrior(BetaPriorRunOutput {
            fit,
            results,
            expanded_fit,
            expanded_design: layout.expanded.into_owned(),
            beta_prior_variance,
            expanded_contrast: contrast,
            refit_plan: plan,
            refit_fit: refit,
        }))
    }

    fn supplied_prior_fit(
        &self,
        glm: GlmInput<'_>,
        design: &DesignMatrix,
        base_mean: &[f64],
        trend: &[f64],
        glm_fit: ExpandedModelBetaPriorGlmFit,
    ) -> Result<(DeseqFit, crate::glm::NbinomGlmFit, Vec<f64>), DeseqError> {
        let counts = glm.counts;
        let normalized = normalized_counts_for_rows(counts, glm.offsets, None)?;
        let base_var = if let Some(weights) = glm.weights {
            base_variance_with_weights(&normalized, weights)?
        } else {
            base_variance(&normalized)?
        };
        let (size_factors, normalization_factors) = match glm.offsets {
            Offsets::PerSample(factors) => (factors.to_vec(), None),
            Offsets::PerCell(factors) => (vec![1.0; counts.n_samples()], Some(factors.clone())),
        };
        let mut fit = self.base_fit(
            counts,
            Some(design.clone()),
            BaseFitInput {
                size_factors,
                normalization_factors,
                observation_weights: glm.weights.cloned(),
                weights_fail: None,
                weights_design_rank: None,
                base_mean: base_mean.to_vec(),
                base_var,
                all_zero: counts.all_zero_flags(),
            },
        );
        if fit.base_mean.len() != fit.all_zero.len() {
            return Err(invalid_dimensions(
                "beta-prior base mean",
                fit.all_zero.len(),
                fit.base_mean.len(),
            ));
        }
        fit.dispersion = Some(glm.dispersions.to_vec());
        fit.disp_fit = Some(trend.to_vec());
        attach_glm_fit(&mut fit, glm_fit.prior_fit);
        Ok((fit, glm_fit.expanded_prior_fit, glm_fit.beta_prior_variance))
    }
}
