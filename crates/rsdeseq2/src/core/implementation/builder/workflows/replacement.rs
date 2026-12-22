use super::super::*;
use super::fit::{ResultDispersions, TestData, resolve_target};
use super::model::ModelTest;
use super::run::Column;
use crate::results::{ReplacementResultKind, merge_replacement_refit_results};

impl DeseqBuilder {
    pub(super) fn fit_replacement(
        &self,
        data: TestData<'_>,
        column: Column<'_>,
        dispersions: ResultDispersions<'_>,
        options: &CooksReplacementOptions,
    ) -> Result<RunOutput, DeseqError> {
        let target = resolve_target(data, column, dispersions.target_validation(true))?;
        let raw_builder = self
            .clone()
            .disable_cooks_cutoff()
            .disable_independent_filtering();
        let (original_fit, mut original_results) = raw_builder.fit_and_test(
            ModelTest {
                data,
                target: &target,
                all_zero: target.original_all_zero(),
                cooks_factor: target.factor(),
                initial_beta: None,
            },
            dispersions,
        )?;
        let refit_plan = replacement_refit_plan_from_original(
            data.counts,
            data.full,
            &original_fit,
            options,
            self.observation_weights.as_deref(),
        )?;
        let all_zero = if refit_plan.resets_all_zero() {
            target.refit_all_zero(data)?
        } else {
            None
        };
        let (refit_fit, mut refit_results) = if refit_plan.requires_refit() {
            let mut refit_builder = raw_builder;
            refit_builder.size_factor_options.supplied_size_factors =
                Some(original_fit.size_factors.clone());
            let refit_data = TestData {
                counts: &refit_plan.replacement.replaced_counts,
                ..data
            };
            let initial_beta = if self.irls_options.precision == crate::Precision::Converged {
                original_fit.beta.as_ref()
            } else {
                None
            };
            let tests = ModelTest {
                data: refit_data,
                target: &target,
                all_zero: all_zero.as_deref(),
                cooks_factor: target.factor(),
                initial_beta,
            };
            let (fit, results) = match dispersions {
                ResultDispersions::Estimated { .. } => {
                    let (trend, prior, residual) = replacement_dispersion_inputs(&original_fit)?;
                    let fit = refit_builder.refit_estimated_dispersions(
                        refit_data.counts,
                        refit_data.full,
                        trend,
                        prior,
                        residual,
                    )?;
                    refit_builder.test_estimated_fit(tests, fit, false)?
                }
                ResultDispersions::Supplied(_) => refit_builder.fit_and_test(tests, dispersions)?,
            };
            (Some(fit), Some(results))
        } else {
            (None, None)
        };
        let mut results = merge_replacement_refit_results(
            &original_results,
            refit_results.as_ref(),
            &refit_plan,
            ReplacementResultKind::Standard,
        )?;
        // Replacement resets allZero from counts, even for unrelated rows skipped
        // because of failed weights. Match results() on the merged fit. Only a
        // Wald test gets a contrast statistic; the LRT still tests the model.
        if let (Some(failed), Some(zero)) = (&original_fit.weights_fail, &all_zero) {
            for (gene, row) in results.rows.iter_mut().enumerate() {
                if failed[gene] && zero[gene] && !refit_plan.replaced_all_zero[gene] {
                    row.log2_fold_change = Some(0.0);
                    if data.reduced.is_none() {
                        row.stat = Some(0.0);
                        row.pvalue = Some(1.0);
                    }
                }
            }
        }
        let cutoff = resolve_cooks_cutoff(
            self.cooks_cutoff,
            data.full.n_samples(),
            data.full.n_coefficients(),
        )?;
        apply_cooks_cutoff_for_design(
            &mut results,
            cutoff,
            data.counts,
            original_fit.cooks.as_ref(),
            data.full,
            self.model_frame.as_ref(),
            target.factor(),
        )?;
        // DESeq2 assigns unit probability to new zeros after Cook's masking.
        // In a zero-only replacement the original maximum can exceed the cutoff.
        for &gene in &refit_plan.new_all_zero_rows {
            let row = &mut results.rows[gene];
            row.pvalue = Some(1.0);
            row.cooks_outlier = row.cooks_outlier.map(|_| false);
        }
        apply_independent_filtering(&mut results, &self.independent_filtering_options)?;
        target.set_metadata(&mut original_results);
        if let Some(refit) = &mut refit_results {
            target.set_metadata(refit);
        }
        target.set_metadata(&mut results);
        let output = if data.reduced.is_some() {
            CooksReplacementTestOutput::Lrt(CooksReplacementLrtOutput {
                original_fit,
                original_results,
                refit_plan,
                refit_fit,
                refit_results,
                results,
            })
        } else {
            CooksReplacementTestOutput::Wald(CooksReplacementWaldOutput {
                original_fit,
                original_results,
                refit_plan,
                refit_fit,
                refit_results,
                results,
            })
        };
        Ok(RunOutput::Replacement(output))
    }
}
