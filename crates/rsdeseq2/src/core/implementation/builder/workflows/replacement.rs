use std::borrow::Cow;

use super::super::*;
use super::fit::{ResultDispersions, TestData, resolve_target};
use super::model::ModelTest;
use super::run::Column;
use crate::dispersion::gene_est::{MomentsScale, subset_moments_scale};
use crate::results::{ReplacementResultKind, merge_replacement_refit_results};

// The dense matmul_to contract used by linear_model_mu switches from
// separate operations to fused products at six rows. Keep small selections
// on the same arithmetic path using up to five other real, nonzero rows.
// Only the selected prefix is scattered back. Fall back when the panel is
// too small or compaction would save less than half the rows.
fn selected_refit_rows<'a>(selected: &'a [usize], all_zero: &[bool]) -> Option<Cow<'a, [usize]>> {
    const MIN_PROJECTION_ROWS: usize = 6;
    if selected.is_empty() || selected.len().max(MIN_PROJECTION_ROWS) > all_zero.len() / 2 {
        return None;
    }
    if selected.len() >= MIN_PROJECTION_ROWS {
        return Some(Cow::Borrowed(selected));
    }
    let extra = all_zero
        .iter()
        .enumerate()
        .filter_map(|(gene, &zero)| (!zero && !selected.contains(&gene)).then_some(gene));
    let mut rows = Vec::with_capacity(MIN_PROJECTION_ROWS);
    rows.extend_from_slice(selected);
    rows.extend(extra.take(MIN_PROJECTION_ROWS - selected.len()));
    (rows.len() == MIN_PROJECTION_ROWS).then_some(Cow::Owned(rows))
}

impl DeseqBuilder {
    // Restrict row compaction to independent fits. Weights and t tests may
    // carry gene-indexed inputs, and Converged refits warm-start from full beta.
    fn supports_selected_refit(&self) -> bool {
        self.irls_options.precision == crate::Precision::Compatible
            && self.observation_weights.is_none()
            && matches!(
                self.wald_test_options.pvalue_type,
                crate::glm::WaldPvalueType::Normal
            )
    }

    // DESeq2 refits the replaced genes as a dataset of their own, so the
    // normalization factors behind their dispersion starts are averaged over
    // those genes (docs/provenance/specs/replacement_refit_start.md).
    fn fix_refit_moments_scale(
        &mut self,
        genes: &[usize],
        weights_fail: Option<&[bool]>,
        n_genes: usize,
    ) -> Result<(), DeseqError> {
        let mut excluded = vec![true; n_genes];
        for &gene in genes {
            excluded[gene] = weights_fail.is_some_and(|failed| failed[gene]);
        }
        let Some(size_factors) = self.size_factor_options.supplied_size_factors.as_deref() else {
            return Ok(());
        };
        if excluded.contains(&false)
            && let Some(xim) = subset_moments_scale(
                self.normalization_factors.as_deref(),
                size_factors,
                self.moments_scale,
                &excluded,
            )?
        {
            self.moments_scale = MomentsScale::Fixed(xim);
        }
        Ok(())
    }

    // This refit builder for `rows` alone. Its size factors are supplied,
    // which leaves control genes without effect.
    fn for_selected_rows(&self, rows: &[usize]) -> Result<Self, DeseqError> {
        let mut builder = self.clone();
        builder.size_factor_options.control_genes = None;
        if let Some(factors) = self.normalization_factors.as_deref() {
            let mut values = Vec::with_capacity(rows.len() * factors.n_cols());
            for &gene in rows {
                values.extend_from_slice(factors.row(gene)?);
            }
            let selected = RowMajorMatrix::from_row_major(rows.len(), factors.n_cols(), values)?;
            builder.normalization_factors = Some(std::sync::Arc::new(selected));
        }
        Ok(builder)
    }

    pub(super) fn fit_replacement(
        &self,
        data: TestData<'_>,
        column: Column<'_>,
        dispersions: ResultDispersions<'_>,
        options: &CooksReplacementOptions,
        selected_refit: bool,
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
            refit_builder.fix_refit_moments_scale(
                &refit_plan.refit_rows,
                original_fit.weights_fail.as_deref(),
                data.counts.n_genes(),
            )?;
            let refit_data = TestData {
                counts: &refit_plan.replacement.replaced_counts,
                ..data
            };
            let initial_beta = if self.irls_options.precision == crate::Precision::Converged {
                original_fit.beta.as_ref()
            } else {
                None
            };
            let refit = |refit_builder: &DeseqBuilder,
                         refit_data: TestData<'_>,
                         rows: Option<&[usize]>|
             -> Result<(DeseqFit, DeseqResults), DeseqError> {
                let subset_flags = rows
                    .zip(all_zero.as_deref())
                    .map(|(rows, flags)| rows.iter().map(|&gene| flags[gene]).collect::<Vec<_>>());
                let tests = ModelTest {
                    data: refit_data,
                    target: &target,
                    all_zero: subset_flags.as_deref().or(all_zero.as_deref()),
                    cooks_factor: target.factor(),
                    initial_beta,
                };
                match dispersions {
                    ResultDispersions::Estimated { .. } => {
                        let (trend, prior, residual) =
                            replacement_dispersion_inputs(&original_fit)?;
                        let fit = refit_builder.refit_estimated_dispersions(
                            refit_data.counts,
                            refit_data.full,
                            trend,
                            prior,
                            residual,
                        )?;
                        refit_builder.test_estimated_fit(tests, fit, false)
                    }
                    ResultDispersions::Supplied(_) => {
                        refit_builder.fit_and_test(tests, dispersions)
                    }
                }
            };
            let selected = &refit_plan.refit_rows;
            // Retry errors on the complete matrix to preserve original
            // diagnostics, including input row indices and error order.
            if selected_refit
                && matches!(dispersions, ResultDispersions::Estimated { .. })
                && self.supports_selected_refit()
                && let Some(rows) = selected_refit_rows(selected, &refit_plan.replaced_all_zero)
                && let Ok(subset) = refit_data.counts.select_rows(&rows)
                && let Ok(subset_builder) = refit_builder.for_selected_rows(&rows)
                && let Ok((fit, results)) = refit(
                    &subset_builder,
                    TestData {
                        counts: &subset,
                        ..refit_data
                    },
                    Some(&rows),
                )
                && results.rows.len() == rows.len()
            {
                // Scatter the refitted results into the scratch rows, then let
                // the common merge below restore full-length means, Cook's
                // maxima and newly all-zero rows. `into_merged_fit` copies the
                // same rows of the selected fit.
                for (&gene, row) in selected.iter().zip(results.rows) {
                    original_results.rows[gene] = row;
                }
                (Some(fit), None)
            } else {
                let (fit, results) = refit(&refit_builder, refit_data, None)?;
                (Some(fit), Some(results))
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_panel_preserves_the_projection_kernel_and_real_rows() {
        let mut zero = [false; 16];
        zero[0] = true;
        zero[2] = true;
        let selected = [1, 5, 6, 7, 8, 9, 15];
        for n in [1, 5, 6, 7] {
            let rows = selected_refit_rows(&selected[..n], &zero).unwrap();
            assert_eq!(rows.len(), n.max(6));
            assert_eq!(&rows[..n], &selected[..n]);
            for (i, &row) in rows.iter().enumerate() {
                assert!(!zero[row]);
                assert!(!rows[..i].contains(&row));
            }
        }
        assert!(selected_refit_rows(&[], &zero).is_none());
        assert!(selected_refit_rows(&[1], &[false; 6]).is_none());
        assert!(selected_refit_rows(&selected, &[false; 13]).is_none());
        zero[7..].fill(true);
        assert!(selected_refit_rows(&[1], &zero).is_none());
    }

    fn fixture(outliers: usize) -> (CountMatrix, DesignMatrix) {
        let mut values = [[0; 14]; 24];
        values[1].fill(15);
        values[2][13] = 6000; // Becomes all-zero after replacement.
        for (i, row) in values[3..].iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = 10 + ((i * 13 + j * 7) % 27) as u32;
            }
        }
        for &gene in &[12, 1, 23, 3, 6, 8, 10][..outliers] {
            values[gene][1] = 5000;
        }
        let counts = CountMatrix::from_row_major_u32_with_names(
            24,
            14,
            values.as_flattened().to_vec(),
            Some((0..24).map(|i| format!("gene{i}")).collect()),
            None,
        )
        .unwrap();
        let design = DesignMatrix::from_row_major(
            14,
            2,
            (0..14).flat_map(|i| [1., f64::from(i >= 7)]).collect(),
            Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
        )
        .unwrap();
        (counts, design)
    }

    #[test]
    fn compact_wald_refit_preserves_realigned_rows_and_global_filtering() {
        let builder = DeseqBuilder::new()
            .automatic_dispersion_means()
            .size_factors(vec![1.; 14])
            .fit_type(FitType::Mean)
            .threads(2);
        let replacement = CooksReplacementOptions::new(
            resolve_cooks_cutoff(CooksCutoff::Default, 14, 2)
                .unwrap()
                .unwrap(),
        );
        let levels = (0..14)
            .map(|i| String::from(if i < 7 { "A" } else { "B" }))
            .collect::<Vec<_>>();
        for n in [0, 1, 5, 6, 7] {
            let (counts, design) = fixture(n);
            for target in [
                ResultColumn::Coefficient(1),
                ResultColumn::Numeric(&[0., 1.]),
                ResultColumn::FactorLevel(FactorLevelContrast {
                    factor: "condition",
                    numerator: "B",
                    denominator: "A",
                    reference: Some("A"),
                    sample_levels: &levels,
                }),
            ] {
                let request = Analysis::new(&counts, &design)
                    .result(target)
                    .means(MeanModel::GlmMu)
                    .cooks_replacement(&replacement);
                let run = |selected_refit| {
                    let RunOutput::Replacement(CooksReplacementTestOutput::Wald(output)) = builder
                        .run(&Analysis {
                            selected_refit,
                            ..request
                        })
                        .unwrap()
                    else {
                        panic!()
                    };
                    output
                };
                let full = run(false);
                let compact = run(true);
                assert_eq!(full.refit_plan.refit_rows.len(), n);
                assert_eq!(full.refit_plan.new_all_zero_rows, [2]);
                assert_eq!(full.refit_fit.is_some(), n > 0);
                assert_eq!(
                    compact.refit_fit.map(|fit| fit.base_mean.len()),
                    (n > 0).then_some(n.max(6))
                );
                assert!(compact.refit_results.is_none());
                assert_eq!(compact.results, full.results);
                assert_eq!(compact.results.rows[0].pvalue, None);
                if n > 0 {
                    assert_eq!(compact.results.rows[2].pvalue, Some(1.));
                }
            }
        }
    }

    #[test]
    fn row_dependent_inputs_and_converged_precision_retain_the_whole_refit() {
        let (counts, design) = fixture(7);
        let replacement = CooksReplacementOptions::new(
            resolve_cooks_cutoff(CooksCutoff::Default, 14, 2)
                .unwrap()
                .unwrap(),
        );
        let builder = DeseqBuilder::new()
            .automatic_dispersion_means()
            .size_factors(vec![1.; 14])
            .fit_type(FitType::Mean)
            .threads(2);
        let ones = RowMajorMatrix::from_row_major(24, 14, vec![1.; 24 * 14]).unwrap();
        for (configured, precision) in [
            (
                builder.clone().observation_weights(ones),
                crate::Precision::Compatible,
            ),
            (
                builder
                    .clone()
                    .wald_t_per_gene_degrees_of_freedom(vec![5.; 24]),
                crate::Precision::Compatible,
            ),
            (builder, crate::Precision::Converged),
        ] {
            let mut request = Analysis::new(&counts, &design)
                .precision(precision)
                .cooks_replacement(&replacement);
            request.selected_refit = true;
            let RunOutput::Replacement(CooksReplacementTestOutput::Wald(output)) =
                configured.run(&request).unwrap()
            else {
                panic!()
            };
            assert_eq!(output.refit_fit.unwrap().counts_summary.n_genes, 24);
            assert_eq!(output.refit_results.unwrap().rows.len(), 24);
        }
    }

    /// Every field, with floats at full precision and NaN equal to NaN.
    fn exact(value: &impl std::fmt::Debug) -> String {
        format!("{value:?}")
    }

    #[test]
    fn merged_run_equals_the_complete_refit_in_every_field() {
        let reduced = DesignMatrix::intercept_only(14).unwrap();
        for fit_type in [FitType::Mean, FitType::Parametric, FitType::Local] {
            let base = DeseqBuilder::new()
                .automatic_dispersion_means()
                .fit_type(fit_type)
                .threads(2);
            // Factors that differ between genes, the all-zero one included.
            let factors = (0..24 * 14)
                .map(|i| 0.5 + ((i * 29 + i / 14 * 17) % 31) as f64 / 20.)
                .collect();
            let factors = RowMajorMatrix::from_row_major(24, 14, factors).unwrap();
            let mut sample_offsets = base
                .clone()
                .size_factors((0..14).map(|i| 0.7 + f64::from(i) / 17.).collect());
            sample_offsets.moments_scale = MomentsScale::SampleFactorColumnMeans;
            let builders = [
                ("size factors", base.clone()),
                ("factors", base.clone().normalization_factors(factors)),
                ("control genes", base.control_genes(vec![4, 21, 22])),
                ("sample offsets", sample_offsets),
            ];
            for (n, (normalization, builder)) in [0, 1, 5, 6, 7]
                .into_iter()
                .flat_map(|n| builders.iter().map(move |builder| (n, builder)))
            {
                let (counts, design) = fixture(n);
                for lrt in [false, true] {
                    let mut request = Analysis::new(&counts, &design);
                    if lrt {
                        request = request.lrt(&reduced);
                    }
                    let RunOutput::Replacement(complete) = builder.run(&request).unwrap() else {
                        panic!()
                    };
                    let (fit, results, plan) = complete.into_merged_fit().unwrap();
                    assert_eq!(plan.refit_rows.len(), n);
                    let selected = builder.run_selected_refit(&request).unwrap();
                    let RunOutput::Replacement(selected) = selected else {
                        panic!()
                    };
                    assert_eq!(
                        selected.refit_fit().map(|fit| fit.base_mean.len()),
                        (n > 0).then_some(n.max(6))
                    );
                    let merged = builder.run_merged(&request).unwrap();
                    let label = format!("{fit_type:?}, {normalization}, {n} outliers, LRT {lrt}");
                    assert_eq!(exact(&merged.fit), exact(&fit), "{label}");
                    assert_eq!(exact(&merged.results.unwrap()), exact(&results), "{label}");
                    assert_eq!(exact(&merged.replacement.unwrap()), exact(&plan), "{label}");
                }
            }
        }
    }

    #[test]
    fn refits_start_from_the_factors_of_the_refitted_genes() {
        let factors = (0..24 * 14)
            .map(|i| 0.5 + ((i * 29 + i / 14 * 17) % 31) as f64 / 20.)
            .collect();
        let factors = RowMajorMatrix::from_row_major(24, 14, factors).unwrap();
        let genes = [3, 6, 23];
        let mean_inverse = |genes: &[usize]| {
            (0..14)
                .map(|sample| {
                    let sum: f64 = genes
                        .iter()
                        .map(|&gene| factors.row(gene).unwrap()[sample])
                        .sum();
                    genes.len() as f64 / sum
                })
                .sum::<f64>()
                / 14.
        };
        let builder = DeseqBuilder::new()
            .size_factors(vec![1.; 14])
            .normalization_factors(factors.clone());
        let fixed = |genes: &[usize], weights_fail: Option<&[bool]>| {
            let mut builder = builder.clone();
            builder
                .fix_refit_moments_scale(genes, weights_fail, 24)
                .unwrap();
            builder
        };
        let refit = fixed(&genes, None);
        let MomentsScale::Fixed(xim) = refit.moments_scale else {
            panic!()
        };
        assert!((xim - mean_inverse(&genes)).abs() < 1e-14);
        let every = (0..24).collect::<Vec<_>>();
        assert!((xim - mean_inverse(&every)).abs() > 1e-3);
        // Padding rows of a small selection do not enter the average.
        let rows = [3, 6, 23, 4, 5, 7];
        let selected = refit.for_selected_rows(&rows).unwrap();
        assert_eq!(selected.moments_scale, refit.moments_scale);
        let kept = selected.normalization_factors.as_deref().unwrap();
        assert_eq!(kept.n_rows(), rows.len());
        for (row, &gene) in rows.iter().enumerate() {
            assert_eq!(kept.row(row).unwrap(), factors.row(gene).unwrap());
        }
        // Genes without enough weight are not fitted and do not count.
        let mut failed = [false; 24];
        failed[6] = true;
        let MomentsScale::Fixed(xim) = fixed(&genes, Some(&failed)).moments_scale else {
            panic!()
        };
        assert!((xim - mean_inverse(&[3, 23])).abs() < 1e-14);
        // Sample factors alone do not depend on the genes.
        let mut plain = DeseqBuilder::new().size_factors(vec![1.; 14]);
        plain.fix_refit_moments_scale(&genes, None, 24).unwrap();
        assert_eq!(plain.moments_scale, MomentsScale::Input);
    }

    #[test]
    fn merged_run_refits_every_gene_when_inputs_are_row_aligned() {
        let (counts, design) = fixture(7);
        let builder = DeseqBuilder::new()
            .automatic_dispersion_means()
            .fit_type(FitType::Mean);
        let ones = RowMajorMatrix::from_row_major(24, 14, vec![1.; 24 * 14]).unwrap();
        let builder = builder.observation_weights(ones);
        let request = Analysis::new(&counts, &design);
        let (fit, results) = builder
            .run(&request)
            .unwrap()
            .into_fit_and_results()
            .unwrap();
        let merged = builder.run_merged(&request).unwrap();
        assert_eq!(exact(&merged.fit), exact(&fit));
        assert_eq!(exact(&merged.results), exact(&results));
        let off = Analysis::new(&counts, &design).replacement(Replacement::Off);
        let merged = DeseqBuilder::new().run_merged(&off).unwrap();
        assert!(merged.replacement.is_none() && merged.results.is_some());
    }
}
