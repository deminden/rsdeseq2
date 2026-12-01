use std::borrow::Cow;

use super::super::*;
use super::model::ModelTest;
use super::run::Column;
use crate::errors::{ErrorKind, missing_prerequisite};

#[derive(Clone, Copy)]
pub(super) enum ResultDispersions<'a> {
    Estimated {
        means: MeanModel,
        fit_type: FitType,
        filter_factor_levels: bool,
    },
    Supplied(&'a [f64]),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum TargetValidation {
    Estimated,
    EstimatedReplacement,
    Supplied,
}

impl ResultDispersions<'_> {
    pub(super) fn target_validation(self, replacement: bool) -> TargetValidation {
        match self {
            Self::Supplied(_) => TargetValidation::Supplied,
            Self::Estimated { .. } if replacement => TargetValidation::EstimatedReplacement,
            Self::Estimated { .. } => TargetValidation::Estimated,
        }
    }
}

pub(super) enum ResolvedTarget<'a> {
    Coefficient(usize),
    Contrast {
        values: Cow<'a, [f64]>,
        metadata: Option<(String, String)>,
        factor: Option<FactorLevelContrast<'a>>,
        all_zero: Option<Vec<bool>>,
    },
}

#[derive(Clone, Copy)]
pub(super) struct TestData<'a> {
    pub counts: &'a CountMatrix,
    pub full: &'a DesignMatrix,
    pub reduced: Option<&'a DesignMatrix>,
}

impl<'a> ResolvedTarget<'a> {
    pub(super) fn factor(&self) -> Option<FactorLevelContrast<'a>> {
        match self {
            Self::Contrast { factor, .. } => *factor,
            Self::Coefficient(_) => None,
        }
    }

    pub(super) fn original_all_zero(&self) -> Option<&[bool]> {
        match self {
            Self::Contrast { all_zero, .. } => all_zero.as_deref(),
            Self::Coefficient(_) => None,
        }
    }

    pub(super) fn all_zero_for(
        &self,
        counts: &CountMatrix,
    ) -> Result<Option<Vec<bool>>, DeseqError> {
        self.factor()
            .map(|factor| {
                contrast_all_zero_factor_levels(
                    counts,
                    factor.sample_levels,
                    factor.numerator,
                    factor.denominator,
                )
            })
            .transpose()
    }

    pub(super) fn set_metadata(&self, results: &mut DeseqResults) {
        if let Self::Contrast {
            values,
            metadata: Some((name, comparison)),
            ..
        } = self
        {
            results.set_resolved_contrast_metadata(name.clone(), comparison.clone(), values);
        }
    }
}

impl DeseqBuilder {
    pub(super) fn fit_results(
        &self,
        data: TestData<'_>,
        column: Column<'_>,
        dispersions: ResultDispersions<'_>,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        let target = resolve_target(data, column, dispersions.target_validation(false))?;
        let (fit, mut results) =
            self.fit_and_test(data, &target, target.original_all_zero(), dispersions)?;
        target.set_metadata(&mut results);
        Ok((fit, results))
    }

    pub(super) fn fit_and_test(
        &self,
        data: TestData<'_>,
        target: &ResolvedTarget<'_>,
        all_zero: Option<&[bool]>,
        dispersions: ResultDispersions<'_>,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        match dispersions {
            ResultDispersions::Estimated {
                means,
                fit_type,
                filter_factor_levels,
            } => {
                let fit = self.fit_estimated_dispersion(data, means, fit_type)?;
                self.test_estimated_fit(data, target, all_zero, fit, filter_factor_levels)
            }
            ResultDispersions::Supplied(values) => {
                let stages = self.normalization_stages_for_design(data.counts, data.full)?;
                let (base, normalized) = stages.into_base_fit_and_normalized();
                let fit = self.base_fit(data.counts, Some(data.full.clone()), base);
                self.test_model(
                    ModelTest {
                        data,
                        target,
                        all_zero,
                        cooks_factor: target.factor(),
                    },
                    fit,
                    &normalized,
                    Some(values),
                )
            }
        }
    }

    pub(super) fn fit_estimated_dispersion(
        &self,
        data: TestData<'_>,
        means: MeanModel,
        fit_type: FitType,
    ) -> Result<DeseqFit, DeseqError> {
        let fit = if means == MeanModel::LinearMu {
            self.leaf_gene_wise_dispersions_linear_mu(data.counts, data.full)?
        } else {
            self.leaf_gene_wise_dispersions_glm_mu(data.counts, data.full)?
        };
        let fit = self.attach_estimated_dispersion_trend(fit, fit_type)?;
        self.attach_map_dispersions(data.counts, data.full, fit)
    }

    pub(super) fn test_estimated_fit(
        &self,
        data: TestData<'_>,
        target: &ResolvedTarget<'_>,
        all_zero: Option<&[bool]>,
        fit: DeseqFit,
        filter_factor_levels: bool,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        let normalized = match fit.normalization_factors.as_ref() {
            Some(factors) => normalized_counts_with_factors(data.counts, factors)?,
            None => normalized_counts(data.counts, &fit.size_factors)?,
        };
        let (fit, mut results) = self.test_model(
            ModelTest {
                data,
                target,
                all_zero,
                cooks_factor: None,
            },
            fit,
            &normalized,
            None,
        )?;
        if let ResolvedTarget::Contrast { values, .. } = target {
            results.set_resolved_contrast_metadata(
                "contrast",
                "primitive numeric contrast",
                values,
            );
        }
        if let Some(factor) = target.factor().filter(|_| filter_factor_levels) {
            self.filter_factor_results(data.counts, data.full, &fit, &mut results, Some(factor))?;
        }
        Ok((fit, results))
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

pub(super) fn resolve_target<'a>(
    data: TestData<'_>,
    column: Column<'a>,
    validation: TargetValidation,
) -> Result<ResolvedTarget<'a>, DeseqError> {
    let TestData {
        counts,
        full,
        reduced,
    } = data;
    let validate_reduced = || match (validation, reduced) {
        (TargetValidation::Supplied, _) | (_, None) => Ok(()),
        (_, Some(reduced)) => validate_lrt_designs(full, reduced),
    };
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
            if reduced.is_none() && validation != TargetValidation::Supplied {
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
            if validation == TargetValidation::Estimated {
                validate_reduced()?;
            }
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
            if validation == TargetValidation::EstimatedReplacement {
                validate_reduced()?;
            }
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
