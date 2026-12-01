use super::*;
/// Return the core DESeq2 `results()` column names currently emitted by Rust.
pub fn deseq2_result_core_column_names() -> &'static [&'static str] {
    &DESEQ2_RESULT_CORE_COLUMNS
}

/// Return optional diagnostic result-column names used by Rust result rows.
pub fn rsdeseq2_result_diagnostic_column_names() -> &'static [&'static str] {
    &RSDESEQ2_RESULT_DIAGNOSTIC_COLUMNS
}

/// Build DESeq2-shaped Wald result rows for one coefficient.
///
/// This mirrors the non-contrast, no-independent-filtering result assembly:
/// `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, and `padj`.
pub fn build_wald_results(
    base_mean: &[f64],
    fit: &NbinomGlmFit,
    coefficient: usize,
    gene_names: Option<&[String]>,
    dispersions: Option<&[f64]>,
) -> Result<DeseqResults, DeseqError> {
    let wald = wald_test_coefficient(fit, coefficient)?;
    build_wald_results_from_wald(base_mean, fit, coefficient, gene_names, dispersions, &wald)
}

/// Collapse an expanded-model fit and build DESeq2-shaped Wald results.
///
/// This is a primitive result-table companion for the beta-prior expanded
/// model workflow. It performs grouped coefficient/covariance collapse, then
/// reports the requested standard-design coefficient with ordinary Wald
/// statistics and BH adjustment.
pub fn build_wald_results_from_expanded_model_fit(
    base_mean: &[f64],
    expanded_fit: &NbinomGlmFit,
    standard_design: &DesignMatrix,
    coefficient_groups: &[Vec<usize>],
    coefficient: usize,
    gene_names: Option<&[String]>,
    dispersions: Option<&[f64]>,
) -> Result<DeseqResults, DeseqError> {
    let collapsed = collapse_expanded_model_fit(expanded_fit, standard_design, coefficient_groups)?;
    build_wald_results(base_mean, &collapsed, coefficient, gene_names, dispersions)
}

/// Collapse an expanded-model fit and build DESeq2-shaped Wald contrast rows.
///
/// This is the contrast companion to
/// [`build_wald_results_from_expanded_model_fit`]. The supplied contrast is on
/// the collapsed standard-design coefficient scale; the helper propagates the
/// expanded covariance through the grouped coefficient average before computing
/// `c' beta` and `sqrt(c' Sigma c)`.
pub fn build_wald_contrast_results_from_expanded_model_fit(
    base_mean: &[f64],
    expanded_fit: &NbinomGlmFit,
    standard_design: &DesignMatrix,
    coefficient_groups: &[Vec<usize>],
    contrast: &[f64],
    gene_names: Option<&[String]>,
    dispersions: Option<&[f64]>,
) -> Result<DeseqResults, DeseqError> {
    let collapsed = collapse_expanded_model_fit(expanded_fit, standard_design, coefficient_groups)?;
    let contrast = wald_test_contrast(&collapsed, contrast)?;
    build_wald_contrast_results(base_mean, &collapsed, &contrast, gene_names, dispersions)
}

/// Build DESeq2-shaped Wald rows from an expanded beta-prior refit output.
///
/// The helper reports the already-collapsed standard-design prior fit stored in
/// [`ExpandedModelBetaPriorGlmFit`], so callers that use the expanded beta-prior
/// workflow do not need to manually pass the collapsed fit to result assembly.
pub fn build_wald_results_from_expanded_beta_prior_fit(
    base_mean: &[f64],
    fit: &ExpandedModelBetaPriorGlmFit,
    coefficient: usize,
    gene_names: Option<&[String]>,
    dispersions: Option<&[f64]>,
) -> Result<DeseqResults, DeseqError> {
    build_wald_results(
        base_mean,
        &fit.prior_fit,
        coefficient,
        gene_names,
        dispersions,
    )
}

/// Build DESeq2-shaped Wald contrast rows from an expanded beta-prior refit output.
///
/// The supplied contrast is on the collapsed standard-design coefficient scale.
pub fn build_wald_contrast_results_from_expanded_beta_prior_fit(
    base_mean: &[f64],
    fit: &ExpandedModelBetaPriorGlmFit,
    contrast: &[f64],
    gene_names: Option<&[String]>,
    dispersions: Option<&[f64]>,
) -> Result<DeseqResults, DeseqError> {
    let contrast = wald_test_contrast(&fit.prior_fit, contrast)?;
    build_wald_contrast_results(
        base_mean,
        &fit.prior_fit,
        &contrast,
        gene_names,
        dispersions,
    )
}

#[derive(Clone, Copy)]
pub(crate) enum WaldTarget<'a> {
    Coefficient(usize),
    Contrast(&'a [f64]),
}

#[derive(Clone)]
pub(crate) struct ExpandedBetaPriorInput<'a> {
    pub(crate) glm: GlmInput<'a>,
    pub(crate) design: ExpandedModelBetaPriorDesignInput<'a>,
    pub(crate) base_mean: &'a [f64],
    pub(crate) disp_fit: &'a [f64],
    pub(crate) gene_names: Option<&'a [String]>,
    pub(crate) options: BetaPriorRefitOptions,
}

pub(crate) struct PriorWaldFit {
    pub(crate) fit: ExpandedModelBetaPriorGlmFit,
    pub(crate) results: DeseqResults,
}

pub(crate) struct PriorReplacement {
    pub(crate) original: PriorWaldFit,
    pub(crate) cooks: CooksOutput,
    pub(crate) refit_plan: CooksRefitPlan,
    pub(crate) refit: Option<PriorWaldFit>,
    pub(crate) results: DeseqResults,
}

impl ExpandedBetaPriorInput<'_> {
    pub(crate) fn fit(self, target: WaldTarget<'_>) -> Result<PriorWaldFit, DeseqError> {
        let fit = fit_expanded_glms_with_estimated_beta_prior(
            self.glm,
            self.design,
            self.base_mean,
            self.disp_fit,
            self.options,
        )?;
        let dispersions = Some(self.glm.dispersions);
        let results = match target {
            WaldTarget::Coefficient(coefficient) => {
                build_wald_results_from_expanded_beta_prior_fit(
                    self.base_mean,
                    &fit,
                    coefficient,
                    self.gene_names,
                    dispersions,
                )
            }
            WaldTarget::Contrast(contrast) => {
                build_wald_contrast_results_from_expanded_beta_prior_fit(
                    self.base_mean,
                    &fit,
                    contrast,
                    self.gene_names,
                    dispersions,
                )
            }
        }?;
        Ok(PriorWaldFit { fit, results })
    }

    pub(crate) fn fit_with_replacement(
        self,
        target: WaldTarget<'_>,
        replacement_options: &CooksReplacementOptions,
    ) -> Result<PriorReplacement, DeseqError> {
        let mut original = self.clone().fit(target)?;
        let counts = self.glm.counts;
        let normalized =
            crate::normalization::normalized_counts_for_rows(counts, self.glm.offsets, None)?;
        let prior = &original.fit.prior_fit;
        let cooks = calculate_cooks_distance(
            counts,
            &normalized,
            &prior.mu,
            &prior.hat_diagonal,
            &prior.model_matrix,
        )?;
        let refit_plan = prepare_cooks_replacement_refit_from_normalized(
            counts,
            std::borrow::Cow::Owned(normalized),
            self.glm.offsets,
            &cooks.cooks,
            self.design.standard_design,
            replacement_options,
            self.glm.weights,
        )?;

        let refit = if refit_plan.requires_refit() {
            Some(
                ExpandedBetaPriorInput {
                    glm: GlmInput {
                        counts: &refit_plan.replacement.replaced_counts,
                        ..self.glm
                    },
                    base_mean: &refit_plan.replaced_base_mean,
                    ..self
                }
                .fit(target)?,
            )
        } else {
            None
        };

        attach_cooks_to_results(&mut original.results, &cooks.max_cooks)?;
        let mut results = merge_replacement_refit_results(
            &original.results,
            refit.as_ref().map(|value| &value.results),
            &refit_plan,
            ReplacementResultKind::BetaPrior,
        )?;
        apply_cooks_cutoff(&mut results, Some(replacement_options.cooks_cutoff))?;

        Ok(PriorReplacement {
            original,
            cooks,
            refit_plan,
            refit,
            results,
        })
    }
}
