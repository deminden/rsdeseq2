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
    pub(super) fn fit_estimated_results(
        &self,
        input: EstimatedResultInput<'_>,
    ) -> Result<(DeseqFit, DeseqResults), DeseqError> {
        let data = TestData {
            counts: input.counts,
            full: input.full,
            reduced: input.reduced,
        };
        let target = resolve_target(data, input.column, false)?;
        let fit = self.fit_estimated_dispersion(data, input.means, input.fit_type)?;
        let (fit, mut results) = self.test_estimated_fit(
            data,
            &target,
            target.original_all_zero(),
            fit,
            input.filter_factor_levels,
        )?;
        target.set_metadata(&mut results);
        Ok((fit, results))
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
        match target {
            ResolvedTarget::Coefficient(coefficient) => match data.reduced {
                Some(reduced) => {
                    self.attach_native_lrt(data.counts, data.full, reduced, *coefficient, fit)
                }
                None => self.attach_native_wald(data.counts, data.full, *coefficient, fit),
            },
            ResolvedTarget::Contrast { values, factor, .. } => {
                let (fit, mut results) = match data.reduced {
                    Some(reduced) => self.attach_native_lrt_contrast(
                        data.counts,
                        data.full,
                        reduced,
                        values,
                        all_zero,
                        fit,
                    )?,
                    None => self.attach_native_wald_contrast(
                        data.counts,
                        data.full,
                        values,
                        all_zero,
                        fit,
                    )?,
                };
                if filter_factor_levels && factor.is_some() {
                    self.filter_factor_results(
                        data.counts,
                        data.full,
                        &fit,
                        &mut results,
                        *factor,
                    )?;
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

pub(super) fn resolve_target<'a>(
    data: TestData<'_>,
    column: Column<'a>,
    replacement: bool,
) -> Result<ResolvedTarget<'a>, DeseqError> {
    let TestData {
        counts,
        full,
        reduced,
    } = data;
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
            if !replacement {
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
            if replacement {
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
