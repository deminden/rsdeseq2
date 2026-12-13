use std::borrow::Cow;

use super::super::*;
use super::fit::{ResolvedTarget, TestData};
use crate::glm::inference::GlmInferenceView;

#[derive(Clone, Copy)]
pub(super) struct ModelTest<'a> {
    pub data: TestData<'a>,
    pub target: &'a ResolvedTarget<'a>,
    pub all_zero: Option<&'a [bool]>,
    pub cooks_factor: Option<FactorLevelContrast<'a>>,
    pub initial_beta: Option<&'a RowMajorMatrix<f64>>,
}

impl DeseqBuilder {
    pub(super) fn test_model(
        &self,
        tests: ModelTest<'_>,
        FitWithNormalizedCounts {
            mut fit,
            normalized,
        }: FitWithNormalizedCounts,
        supplied_dispersions: Option<&[f64]>,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        let TestData {
            counts,
            full,
            reduced,
        } = tests.data;
        let dispersions = supplied_dispersions
            .or(fit.dispersion.as_deref())
            .ok_or_else(|| {
                crate::errors::missing_prerequisite(
                    crate::errors::ErrorKind::Dispersion,
                    if reduced.is_some() {
                        "LRT fitting"
                    } else {
                        "Wald fitting"
                    },
                    "MAP dispersions",
                )
            })?;
        // MAP is the last consumer of the dispersion-stage means. Both tests
        // install their own fitted means, so release this genes × samples
        // buffer before allocating either GLM.
        fit.mu = None;
        let model = FixedDispersionGlmInput {
            counts,
            design: full,
            size_factors: &fit.size_factors,
            normalization_factors: fit.normalization_factors.as_ref(),
            observation_weights: fit.observation_weights.as_ref(),
            all_zero: &fit.all_zero,
            dispersions,
            initial_beta: tests.initial_beta,
        };
        let results = match reduced {
            Some(reduced_design) => {
                let output =
                    self.test_lrt(model, reduced_design, &normalized, &fit.base_mean, tests)?;
                fit.reduced_design = Some(reduced_design.clone());
                fit.dispersion = Some(output.expanded_dispersions);
                fit.cooks = Some(output.cooks.cooks);
                fit.max_cooks = Some(output.cooks.max_cooks);
                fit.reduced_log_like = Some(output.reduced_fit.log_like);
                fit.reduced_beta_converged = Some(output.reduced_fit.beta_converged);
                fit.reduced_beta_iter = Some(output.reduced_fit.beta_iter);
                fit.reduced_mu = Some(output.reduced_fit.mu);
                fit.reduced_hat_diagonal = Some(output.reduced_fit.hat_diagonal);
                attach_glm_fit(&mut fit, output.full_fit);
                fit.lrt = Some(output.lrt);
                output.results
            }
            None => {
                let output = self.test_wald(model, &normalized, &fit.base_mean, tests)?;
                fit.dispersion = Some(output.expanded_dispersions);
                fit.cooks = Some(output.cooks.cooks);
                fit.max_cooks = Some(output.cooks.max_cooks);
                attach_glm_fit(&mut fit, output.glm_fit);
                fit.wald = Some(output.wald);
                output.results
            }
        };
        Ok((fit, results))
    }

    fn test_wald(
        &self,
        model: FixedDispersionGlmInput<'_>,
        normalized: &RowMajorMatrix<f64>,
        base_mean: &[f64],
        tests: ModelTest<'_>,
    ) -> Result<WaldPipelineOutput, DeseqError> {
        match tests.target {
            ResolvedTarget::Coefficient(coefficient) => {
                self.fixed_dispersion_wald_components(WaldPipelineInput {
                    counts: model.counts,
                    design: model.design,
                    size_factors: model.size_factors,
                    normalization_factors: model.normalization_factors,
                    observation_weights: model.observation_weights,
                    normalized,
                    base_mean,
                    all_zero: model.all_zero,
                    dispersions: model.dispersions,
                    initial_beta: model.initial_beta,
                    coefficient: *coefficient,
                })
            }
            ResolvedTarget::Contrast { values, .. } => {
                let output = self.fixed_dispersion_wald_contrast_components(
                    model,
                    normalized,
                    base_mean,
                    values,
                    tests.all_zero,
                    tests.cooks_factor,
                )?;
                Ok(WaldPipelineOutput {
                    glm_fit: output.glm_fit,
                    wald: output.wald_contrast.wald,
                    cooks: output.cooks,
                    results: output.results,
                    expanded_dispersions: output.expanded_dispersions,
                })
            }
        }
    }

    fn test_lrt(
        &self,
        model: FixedDispersionGlmInput<'_>,
        reduced_design: &DesignMatrix,
        normalized: &RowMajorMatrix<f64>,
        base_mean: &[f64],
        tests: ModelTest<'_>,
    ) -> Result<LrtPipelineOutput, DeseqError> {
        let coefficient = match tests.target {
            ResolvedTarget::Coefficient(index) => Some(*index),
            ResolvedTarget::Contrast { .. } => None,
        };
        validate_lrt_pipeline_input(model, reduced_design, normalized, base_mean, coefficient)?;

        let nonzero = nonzero_gene_indices(model.all_zero);
        let full_fit = fit_fixed_dispersion_model(
            model.glm_input(),
            model.design,
            model.all_zero,
            &nonzero,
            self.irls_options.clone(),
            model.initial_beta,
        )?;
        let reduced_fit = fit_fixed_dispersion_model(
            model.glm_input(),
            reduced_design,
            model.all_zero,
            &nonzero,
            self.irls_options.clone(),
            None,
        )?;
        let expanded_dispersions =
            mask_all_zero_values_with_nan_rows(model.dispersions, model.all_zero)?;
        let lrt = lrt_test(&full_fit, &reduced_fit)?;
        let cooks = calculate_cooks_distance(
            model.counts,
            normalized,
            &full_fit.mu,
            &full_fit.hat_diagonal,
            model.design,
        )?;
        let (mut results, cooks_factor) = match tests.target {
            ResolvedTarget::Coefficient(coefficient) => (
                build_lrt_results_unadjusted(
                    base_mean,
                    &full_fit,
                    &lrt,
                    *coefficient,
                    model.counts.gene_names(),
                    Some(&expanded_dispersions),
                )?,
                None,
            ),
            ResolvedTarget::Contrast { values, .. } => {
                let view = GlmInferenceView::from(&full_fit);
                let projection = view.estimates()?.project_contrast(values)?;
                let mut results = build_lrt_projection_results_unadjusted_view(
                    base_mean,
                    &view,
                    &lrt,
                    &projection,
                    model.counts.gene_names(),
                    Some(&expanded_dispersions),
                )?;
                let contrast_all_zero = match tests.all_zero {
                    Some(flags) => {
                        if flags.len() != model.counts.n_genes() {
                            return Err(invalid_dimensions(
                                "contrastAllZero rows",
                                model.counts.n_genes(),
                                flags.len(),
                            ));
                        }
                        Cow::Borrowed(flags)
                    }
                    None => Cow::Owned(contrast_all_zero_numeric(
                        model.counts,
                        model.design,
                        values,
                    )?),
                };
                apply_contrast_all_zero_to_lrt_results(
                    &mut results,
                    &contrast_all_zero,
                    model.all_zero,
                )?;
                (results, tests.cooks_factor)
            }
        };
        for (gene, all_zero) in model.all_zero.iter().copied().enumerate() {
            results.rows[gene].max_cooks = cooks.max_cooks[gene];
            if all_zero {
                results.rows[gene].converged = None;
                results.rows[gene].max_cooks = None;
            }
        }
        let cutoff = resolve_cooks_cutoff(
            self.cooks_cutoff,
            model.design.n_samples(),
            model.design.n_coefficients(),
        )?;
        apply_cooks_cutoff_for_design(
            &mut results,
            cutoff,
            model.counts,
            Some(&cooks.cooks),
            model.design,
            self.model_frame.as_ref(),
            cooks_factor,
        )?;
        apply_independent_filtering(&mut results, &self.independent_filtering_options)?;

        Ok(LrtPipelineOutput {
            full_fit,
            reduced_fit,
            lrt,
            cooks,
            results,
            expanded_dispersions,
        })
    }
}
