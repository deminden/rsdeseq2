use std::borrow::Cow;

use super::super::*;
use super::run::Column;
use crate::errors::{ErrorKind, missing_prerequisite};

pub(super) struct EstimatedResultInput<'a> {
    pub counts: &'a CountMatrix,
    pub full: &'a DesignMatrix,
    pub reduced: Option<&'a DesignMatrix>,
    pub column: Column<'a>,
    pub means: MeanModel,
    pub fit_type: FitType,
    pub filter_factor_levels: bool,
}

enum ResolvedTarget<'a> {
    Coefficient(usize),
    Contrast {
        values: Cow<'a, [f64]>,
        metadata: Option<(String, String)>,
        factor: Option<FactorLevelContrast<'a>>,
        all_zero: Option<Vec<bool>>,
    },
}

impl DeseqBuilder {
    pub(super) fn fit_estimated_results(
        &self,
        input: EstimatedResultInput<'_>,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        let target = resolve_target(input.counts, input.full, input.reduced, input.column)?;
        let uses_factor_filter = input.filter_factor_levels
            && matches!(
                &target,
                ResolvedTarget::Contrast {
                    factor: Some(_),
                    ..
                }
            );
        let mut fit = if input.means == MeanModel::LinearMu {
            self.leaf_gene_wise_dispersions_linear_mu(input.counts, input.full)?
        } else {
            self.leaf_gene_wise_dispersions_glm_mu(input.counts, input.full)?
        };
        fit = self.attach_estimated_dispersion_trend(fit, input.fit_type)?;
        fit = self.attach_map_dispersions(input.counts, input.full, fit)?;
        match target {
            ResolvedTarget::Coefficient(coefficient) => match input.reduced {
                Some(reduced) => {
                    self.attach_native_lrt(input.counts, input.full, reduced, coefficient, fit)
                }
                None => self.attach_native_wald(input.counts, input.full, coefficient, fit),
            },
            ResolvedTarget::Contrast {
                values,
                metadata,
                factor,
                all_zero,
            } => {
                let (fit, mut results) = match input.reduced {
                    Some(reduced) => self.attach_native_lrt_contrast(
                        input.counts,
                        input.full,
                        reduced,
                        &values,
                        all_zero.as_deref(),
                        fit,
                    )?,
                    None => self.attach_native_wald_contrast(
                        input.counts,
                        input.full,
                        &values,
                        all_zero.as_deref(),
                        fit,
                    )?,
                };
                if uses_factor_filter {
                    self.filter_factor_results(
                        input.counts,
                        input.full,
                        &fit,
                        &mut results,
                        factor,
                    )?;
                }
                if let Some((name, comparison)) = metadata {
                    results.set_resolved_contrast_metadata(name, comparison, &values);
                }
                Ok((fit, results))
            }
        }
    }

    fn filter_factor_results(
        &self,
        counts: &CountMatrix,
        design: &DesignMatrix,
        fit: &DeseqFit,
        results: &mut DeseqResults,
        factor: Option<FactorLevelContrast<'_>>,
    ) -> Result<(), DeseqError> {
        let cutoff = resolve_cooks_cutoff(
            self.cooks_cutoff,
            design.n_samples(),
            design.n_coefficients(),
        )?;
        let cooks = fit.cooks.as_ref().ok_or_else(|| {
            missing_prerequisite(
                ErrorKind::Options,
                "factor-level Cook's filtering",
                "Cook's distances",
            )
        })?;
        apply_cooks_cutoff_for_design(
            results,
            cutoff,
            counts,
            Some(cooks),
            design,
            self.model_frame.as_ref(),
            factor,
        )?;
        apply_independent_filtering(results, &self.independent_filtering_options)?;
        Ok(())
    }
}

fn resolve_target<'a>(
    counts: &CountMatrix,
    full: &DesignMatrix,
    reduced: Option<&DesignMatrix>,
    column: Column<'a>,
) -> Result<ResolvedTarget<'a>, DeseqError> {
    let validate_reduced = || reduced.map_or(Ok(()), |reduced| validate_lrt_designs(full, reduced));
    Ok(match column {
        Column::Spec(spec) => {
            // Named specifications are resolved before LRT design checks.
            let values = resolve_contrast(full, &spec)?;
            validate_reduced()?;
            ResolvedTarget::Contrast {
                values: Cow::Owned(values),
                metadata: Some((spec.result_name(), spec.comparison())),
                factor: None,
                all_zero: None,
            }
        }
        Column::Coefficient(index) => {
            validate_reduced()?;
            if reduced.is_none() {
                validate_pipeline_wald_coefficient(full, index)?;
            }
            ResolvedTarget::Coefficient(index)
        }
        Column::Numeric(values) => {
            validate_reduced()?;
            ResolvedTarget::Contrast {
                values: Cow::Borrowed(values),
                metadata: None,
                factor: None,
                all_zero: None,
            }
        }
        Column::FactorLevel(factor) => {
            validate_reduced()?;
            let spec = match factor.reference {
                Some(reference) => ContrastSpec::factor_level_with_reference(
                    factor.factor,
                    factor.numerator,
                    factor.denominator,
                    reference,
                ),
                None => {
                    ContrastSpec::factor_level(factor.factor, factor.numerator, factor.denominator)
                }
            };
            let values = resolve_contrast(full, &spec)?;
            let all_zero = contrast_all_zero_factor_levels(
                counts,
                factor.sample_levels,
                factor.numerator,
                factor.denominator,
            )?;
            ResolvedTarget::Contrast {
                values: Cow::Owned(values),
                metadata: Some(factor_level_result_metadata(factor)),
                factor: Some(factor),
                all_zero: Some(all_zero),
            }
        }
    })
}
