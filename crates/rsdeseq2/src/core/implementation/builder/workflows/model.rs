use std::borrow::Cow;

use super::super::*;
use super::fit::{ResolvedTarget, TestData};
use crate::glm::inference::GlmInferenceView;

pub(super) struct ModelTest<'a> {
    pub data: TestData<'a>,
    pub target: &'a ResolvedTarget<'a>,
    pub all_zero: Option<&'a [bool]>,
    pub cooks_factor: Option<FactorLevelContrast<'a>>,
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
        let model = FixedDispersionGlmInput {
            counts,
            design: full,
            size_factors: &fit.size_factors,
            normalization_factors: fit.normalization_factors.as_ref(),
            observation_weights: fit.observation_weights.as_ref(),
            all_zero: &fit.all_zero,
            dispersions,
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
            ResolvedTarget::Coefficient(index) => *index,
            ResolvedTarget::Contrast { .. } => default_results_coefficient(model.design)?,
        };
        let mut output = self.fixed_dispersion_lrt_components(LrtPipelineInput {
            counts: model.counts,
            full_design: model.design,
            reduced_design,
            size_factors: model.size_factors,
            normalization_factors: model.normalization_factors,
            observation_weights: model.observation_weights,
            normalized,
            base_mean,
            all_zero: model.all_zero,
            dispersions: model.dispersions,
            coefficient,
        })?;
        if let ResolvedTarget::Contrast { values, .. } = tests.target {
            let view = GlmInferenceView::from(&output.full_fit);
            let projection = view.estimates()?.project_contrast(values)?;
            output.results = build_lrt_projection_results_unadjusted_view(
                base_mean,
                &view,
                &output.lrt,
                &projection,
                model.counts.gene_names(),
                Some(&output.expanded_dispersions),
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
                &mut output.results,
                &contrast_all_zero,
                model.all_zero,
            )?;
            for (gene, all_zero) in model.all_zero.iter().copied().enumerate() {
                output.results.rows[gene].max_cooks = output.cooks.max_cooks[gene];
                if all_zero {
                    output.results.rows[gene].converged = None;
                    output.results.rows[gene].max_cooks = None;
                }
            }
            let cutoff = resolve_cooks_cutoff(
                self.cooks_cutoff,
                model.design.n_samples(),
                model.design.n_coefficients(),
            )?;
            apply_cooks_cutoff_for_design(
                &mut output.results,
                cutoff,
                model.counts,
                Some(&output.cooks.cooks),
                model.design,
                self.model_frame.as_ref(),
                tests.cooks_factor,
            )?;
            apply_independent_filtering(&mut output.results, &self.independent_filtering_options)?;
        }
        Ok(output)
    }
}
