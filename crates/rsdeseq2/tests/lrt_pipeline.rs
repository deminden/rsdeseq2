use crate::support::analysis_api::*;
use crate::support::assert_ambiguous_name;
use crate::support::run::{run_lrt_replacement, run_results};
use approx::assert_relative_eq;
use rsdeseq2::errors::NameScope;

fn assert_lrt_likelihood_state(fit: &DeseqFit, counts: &CountMatrix) {
    let log_like = fit.log_like.as_ref().unwrap();
    let full_deviance = fit.full_deviance.as_ref().unwrap();
    let reduced_log_like = fit.reduced_log_like.as_ref().unwrap();
    let lrt = fit.lrt.as_ref().unwrap();
    assert_eq!(log_like.len(), counts.n_genes());
    assert_eq!(full_deviance.len(), counts.n_genes());
    assert_eq!(reduced_log_like.len(), counts.n_genes());
    assert_eq!(lrt.deviance.len(), counts.n_genes());
    for gene in 0..counts.n_genes() {
        if log_like[gene].is_nan() {
            assert!(
                full_deviance[gene].is_nan(),
                "full deviance for gene {gene} should be NaN when log_like is NaN"
            );
            assert_eq!(lrt.deviance[gene], None);
            continue;
        }
        assert_relative_eq!(full_deviance[gene], -2.0 * log_like[gene], epsilon = 1e-12);
        if reduced_log_like[gene].is_nan() {
            assert_eq!(lrt.deviance[gene], None);
        } else {
            assert_relative_eq!(
                lrt.deviance[gene].unwrap(),
                2.0 * (log_like[gene] - reduced_log_like[gene]),
                epsilon = 1e-12
            );
        }
    }
}

#[test]
fn fixed_dispersion_lrt_pipeline_fits_full_and_reduced_models() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        1,
        4,
        vec![10, 10, 20, 20],
        Some(vec!["gene_a".into()]),
        None,
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        4,
        2,
        vec![1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(4, 1, vec![1.0, 1.0, 1.0, 1.0], None).unwrap();

    let (fit, results) = run_results(
        DeseqBuilder::new()
            .size_factors(vec![1.0, 1.0, 1.0, 1.0])
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .irls_options(IrlsOptions {
                ridge_lambda: 0.0,
                ..IrlsOptions::default()
            })
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.05])
                    .result(ResultColumn::Coefficient(1)),
            ),
    )
    .unwrap();

    assert_eq!(fit.design.as_ref().unwrap().n_coefficients(), 2);
    assert_eq!(fit.reduced_design.as_ref().unwrap().n_coefficients(), 1);
    assert_eq!(fit.lrt.as_ref().unwrap().degrees_of_freedom, 1);
    assert_eq!(fit.lrt.as_ref().unwrap().reduced_converged, vec![true]);
    assert_eq!(fit.reduced_beta_converged.as_deref(), Some(&[true][..]));
    assert_eq!(fit.reduced_beta_iter.as_ref().unwrap().len(), 1);
    assert!(fit.reduced_beta_iter.as_ref().unwrap()[0] > 0);
    assert_eq!(fit.reduced_mu.as_ref().unwrap().n_rows(), 1);
    assert_eq!(
        fit.reduced_mu.as_ref().unwrap().n_cols(),
        counts.n_samples()
    );
    assert_eq!(fit.reduced_hat_diagonal.as_ref().unwrap().n_rows(), 1);
    assert_eq!(
        fit.reduced_hat_diagonal.as_ref().unwrap().n_cols(),
        counts.n_samples()
    );
    assert!(
        fit.reduced_mu
            .as_ref()
            .unwrap()
            .as_slice()
            .iter()
            .all(|value| value.is_finite())
    );
    assert!(
        fit.reduced_hat_diagonal
            .as_ref()
            .unwrap()
            .as_slice()
            .iter()
            .all(|value| value.is_finite())
    );
    assert_lrt_likelihood_state(&fit, &counts);
    assert_relative_eq!(
        results.rows[0].log2_fold_change.unwrap(),
        2.0_f64.log2(),
        epsilon = 1e-8
    );
    assert!(results.rows[0].stat.unwrap() > 0.0);
    assert!(results.rows[0].pvalue.unwrap() < 1.0);
    assert_eq!(results.rows[0].pvalue, fit.lrt.as_ref().unwrap().pvalue[0]);
    assert_eq!(fit.cooks.as_ref().unwrap().n_cols(), 4);
}

#[test]
fn fixed_dispersion_lrt_pipeline_uses_normalization_factors_for_offsets() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        1,
        4,
        vec![10, 20, 20, 40],
        Some(vec!["gene_a".into()]),
        None,
    )
    .unwrap();
    let normalization_factors =
        RowMajorMatrix::from_row_major(1, 4, vec![1.0, 2.0, 1.0, 2.0]).unwrap();
    let full = DesignMatrix::from_row_major(
        4,
        2,
        vec![1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(4, 1, vec![1.0, 1.0, 1.0, 1.0], None).unwrap();

    let (fit, results) = run_results(
        DeseqBuilder::new()
            .size_factors(vec![100.0, 100.0, 100.0, 100.0])
            .normalization_factors(normalization_factors.clone())
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .irls_options(IrlsOptions {
                ridge_lambda: 0.0,
                ..IrlsOptions::default()
            })
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.05])
                    .result(ResultColumn::Coefficient(1)),
            ),
    )
    .unwrap();

    assert_eq!(fit.normalization_factors, Some(normalization_factors));
    assert_relative_eq!(fit.base_mean[0], 15.0, epsilon = 1e-12);
    assert_relative_eq!(
        fit.beta.as_ref().unwrap().as_slice()[1],
        2.0_f64.log2(),
        epsilon = 1e-8
    );
    assert_relative_eq!(
        results.rows[0].log2_fold_change.unwrap(),
        2.0_f64.log2(),
        epsilon = 1e-8
    );
    assert_lrt_likelihood_state(&fit, &counts);
    assert_eq!(results.rows[0].pvalue, fit.lrt.as_ref().unwrap().pvalue[0]);
}

#[test]
fn fixed_dispersion_lrt_pipeline_expands_all_zero_rows() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        2,
        4,
        vec![0, 0, 0, 0, 10, 10, 20, 20],
        Some(vec!["zero_gene".into(), "signal_gene".into()]),
        None,
    )
    .unwrap();
    let full =
        DesignMatrix::from_row_major(4, 2, vec![1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0], None)
            .unwrap();
    let reduced = DesignMatrix::from_row_major(4, 1, vec![1.0, 1.0, 1.0, 1.0], None).unwrap();

    let (fit, results) = run_results(
        DeseqBuilder::new()
            .size_factors(vec![1.0, 1.0, 1.0, 1.0])
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .irls_options(IrlsOptions {
                ridge_lambda: 0.0,
                ..IrlsOptions::default()
            })
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.1, 0.05])
                    .result(ResultColumn::Coefficient(1)),
            ),
    )
    .unwrap();

    assert_eq!(fit.all_zero, vec![true, false]);
    assert!(fit.beta.as_ref().unwrap().row(0).unwrap()[0].is_nan());
    assert_eq!(
        fit.reduced_beta_converged.as_deref(),
        Some(&[false, true][..])
    );
    assert_eq!(fit.reduced_beta_iter.as_ref().unwrap()[0], 0);
    assert!(fit.reduced_beta_iter.as_ref().unwrap()[1] > 0);
    assert!(fit.reduced_mu.as_ref().unwrap().row(0).unwrap()[0].is_nan());
    assert!(fit.reduced_hat_diagonal.as_ref().unwrap().row(0).unwrap()[0].is_nan());
    assert!(
        fit.reduced_mu
            .as_ref()
            .unwrap()
            .row(1)
            .unwrap()
            .iter()
            .all(|value| value.is_finite())
    );
    assert!(
        fit.reduced_hat_diagonal
            .as_ref()
            .unwrap()
            .row(1)
            .unwrap()
            .iter()
            .all(|value| value.is_finite())
    );
    assert!(fit.full_deviance.as_ref().unwrap()[0].is_nan());
    assert_lrt_likelihood_state(&fit, &counts);
    assert!(fit.reduced_log_like.as_ref().unwrap()[0].is_nan());
    assert!(fit.reduced_log_like.as_ref().unwrap()[1].is_finite());
    assert_eq!(fit.lrt.as_ref().unwrap().deviance[0], None);
    assert_eq!(fit.lrt.as_ref().unwrap().pvalue[0], None);
    assert_eq!(results.rows[0].gene.as_deref(), Some("zero_gene"));
    assert_eq!(results.rows[0].pvalue, None);
    assert_eq!(results.rows[0].padj, None);
    assert_eq!(results.rows[0].converged, None);
    assert!(results.rows[1].stat.unwrap() > 0.0);
    assert!(results.rows[1].pvalue.is_some());
}

#[test]
fn fixed_dispersion_lrt_factor_level_contrast_only_zeroes_lfc() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        5,
        6,
        vec![
            0, 0, 0, 0, 0, 0, //
            20, 22, 0, 0, 0, 0, //
            12, 28, 14, 26, 11, 29, //
            55, 105, 50, 110, 65, 95, //
            120, 200, 115, 205, 125, 195,
        ],
        Some(
            [
                "zero",
                "contrast_groups_zero",
                "variable",
                "high_up",
                "stable",
            ]
            .into_iter()
            .map(String::from)
            .collect(),
        ),
        None,
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        3,
        vec![
            1.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 0.0, 1.0, //
            1.0, 0.0, 1.0,
        ],
        Some(vec![
            "Intercept".to_string(),
            "condition_B_vs_A".to_string(),
            "condition_D_vs_A".to_string(),
        ]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(
        6,
        1,
        vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".to_string()]),
    )
    .unwrap();
    let levels = ["A", "A", "B", "B", "D", "D"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let dispersions = vec![0.2; counts.n_genes()];
    let contrast = FactorLevelContrast {
        factor: "condition",
        numerator: "D",
        denominator: "B",
        reference: Some("A"),
        sample_levels: &levels,
    };

    let (_coefficient_fit, coefficient_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Coefficient(2)),
        ),
    )
    .unwrap();
    let (_contrast_fit, contrast_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::FactorLevel(contrast)),
        ),
    )
    .unwrap();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: levels.clone(),
            levels: None,
            reference: Some("A".to_string()),
        }],
        numeric_covariates: Vec::new(),
    };
    let (model_frame_fit, model_frame_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("condition", "D", "B"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                }),
        ),
    )
    .unwrap();
    let (stored_model_frame_fit, stored_model_frame_results) = run_results(
        builder.clone().model_frame(model_frame.clone()).run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("condition", "D", "B"),
                    sample_levels: None,
                    model_frame: None,
                }),
        ),
    )
    .unwrap();

    assert_eq!(
        contrast_results.rows[1].gene.as_deref(),
        Some("contrast_groups_zero")
    );
    assert_eq!(contrast_results.rows[1].log2_fold_change, Some(0.0));
    assert_eq!(
        contrast_results.rows[1].stat,
        coefficient_results.rows[1].stat
    );
    assert_eq!(
        contrast_results.rows[1].pvalue,
        coefficient_results.rows[1].pvalue
    );
    assert_eq!(
        contrast_results.rows[1].padj,
        coefficient_results.rows[1].padj
    );
    assert_eq!(
        contrast_results.metadata.result_name.as_deref(),
        Some("condition_D_vs_B")
    );
    assert_eq!(
        contrast_results.metadata.comparison.as_deref(),
        Some("factor-level contrast: condition D vs B")
    );
    assert_eq!(model_frame_results, contrast_results);
    assert_eq!(stored_model_frame_results, contrast_results);
    assert_eq!(model_frame_fit.current_model_frame(), Some(&model_frame));
    assert_eq!(
        stored_model_frame_fit.current_model_frame(),
        Some(&model_frame)
    );
}

#[test]
fn fixed_dispersion_lrt_model_frame_contrast_uses_declared_factor_levels() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        6,
        vec![
            8, 5, 9, 6, 14, 16, //
            30, 20, 36, 24, 50, 58,
        ],
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        3,
        vec![
            1.0, 1.0, 0.0, //
            1.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 0.0, 0.0, //
            1.0, 0.0, 1.0, //
            1.0, 0.0, 1.0,
        ],
        Some(vec![
            "Intercept".into(),
            "condition_B_vs_A".into(),
            "condition_C_vs_A".into(),
        ]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(6).unwrap();
    let observed_levels = ["B", "A", "B", "A", "C", "C"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: observed_levels.clone(),
            levels: Some(vec!["A".to_string(), "B".to_string(), "C".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let dispersions = vec![0.1, 0.1];

    let (_explicit_fit, explicit_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::FactorLevel(
                    FactorLevelContrast::with_reference(
                        "condition",
                        "C",
                        "B",
                        "A",
                        &observed_levels,
                    ),
                )),
        ),
    )
    .unwrap();
    let (_model_frame_fit, model_frame_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("condition", "C", "B"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                }),
        ),
    )
    .unwrap();

    assert_eq!(model_frame_results, explicit_results);
    assert_eq!(
        model_frame_results.metadata.result_name.as_deref(),
        Some("condition_C_vs_B")
    );
    assert_eq!(
        model_frame_results.metadata.comparison.as_deref(),
        Some("factor-level contrast: condition C vs B")
    );
}

#[test]
fn fixed_dispersion_lrt_list_contrast_accepts_cleaned_positive_and_negative_aliases() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        2,
        6,
        vec![
            8, 9, 14, 16, 30, 33, //
            30, 36, 50, 58, 80, 91,
        ],
        Some(vec!["g1".into(), "g2".into()]),
        None,
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        3,
        vec![
            1.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 0.0, 1.0, //
            1.0, 0.0, 1.0,
        ],
        Some(vec![
            "Intercept".into(),
            "cell type_B cell_vs_T cell".into(),
            "cell type_NK cell_vs_T cell".into(),
        ]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(counts.n_samples()).unwrap();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .disable_cooks_cutoff()
        .disable_independent_filtering();

    let (_cleaned_fit, cleaned_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1, 0.1])
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::list(
                        vec!["cell.type_NK.cell_vs_T.cell".into()],
                        vec!["cell.type_B.cell_vs_T.cell".into()],
                    ),
                    sample_levels: None,
                    model_frame: None,
                }),
        ),
    )
    .unwrap();
    let (_raw_fit, raw_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1, 0.1])
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::list(
                        vec!["cell type_NK cell_vs_T cell".into()],
                        vec!["cell type_B cell_vs_T cell".into()],
                    ),
                    sample_levels: None,
                    model_frame: None,
                }),
        ),
    )
    .unwrap();

    assert_eq!(cleaned_results.rows, raw_results.rows);
    assert_eq!(
        cleaned_results.metadata.result_name.as_deref(),
        Some("contrast")
    );
    assert_eq!(
        cleaned_results.metadata.comparison.as_deref(),
        Some(
            "coefficient list contrast: cell.type_NK.cell_vs_T.cell vs cell.type_B.cell_vs_T.cell"
        )
    );
    assert_eq!(
        raw_results.metadata.comparison.as_deref(),
        Some(
            "coefficient list contrast: cell type_NK cell_vs_T cell vs cell type_B cell_vs_T cell"
        )
    );
}

#[test]
fn fixed_dispersion_lrt_list_contrast_replacement_accepts_cleaned_positive_and_negative_aliases() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        2,
        6,
        vec![
            8, 9, 14, 16, 30, 33, //
            30, 36, 50, 58, 80, 91,
        ],
        Some(vec!["g1".into(), "g2".into()]),
        None,
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        3,
        vec![
            1.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 1.0, 0.0, //
            1.0, 0.0, 1.0, //
            1.0, 0.0, 1.0,
        ],
        Some(vec![
            "Intercept".into(),
            "cell type_B cell_vs_T cell".into(),
            "cell type_NK cell_vs_T cell".into(),
        ]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(counts.n_samples()).unwrap();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let options = CooksReplacementOptions::new(f64::MAX);

    let cleaned = run_lrt_replacement(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1, 0.1])
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::list(
                        vec!["cell.type_NK.cell_vs_T.cell".into()],
                        vec!["cell.type_B.cell_vs_T.cell".into()],
                    ),
                    sample_levels: None,
                    model_frame: None,
                })
                .cooks_replacement(&options),
        ),
    )
    .unwrap();
    let raw = run_lrt_replacement(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1, 0.1])
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::list(
                        vec!["cell type_NK cell_vs_T cell".into()],
                        vec!["cell type_B cell_vs_T cell".into()],
                    ),
                    sample_levels: None,
                    model_frame: None,
                })
                .cooks_replacement(&options),
        ),
    )
    .unwrap();

    assert_eq!(cleaned.refit_plan, raw.refit_plan);
    assert_eq!(cleaned.results.rows, raw.results.rows);
    assert_eq!(
        cleaned.results.metadata.comparison.as_deref(),
        Some(
            "coefficient list contrast: cell.type_NK.cell_vs_T.cell vs cell.type_B.cell_vs_T.cell"
        )
    );
    assert_eq!(
        raw.results.metadata.comparison.as_deref(),
        Some(
            "coefficient list contrast: cell type_NK cell_vs_T cell vs cell type_B cell_vs_T cell"
        )
    );
}

#[test]
fn fixed_dispersion_lrt_model_frame_contrast_uses_unused_declared_reference_with_expanded_design() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        4,
        vec![
            8, 9, 14, 16, //
            30, 36, 50, 58,
        ],
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        4,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            0.0, 1.0, //
            0.0, 1.0,
        ],
        Some(vec!["conditionB".into(), "conditionC".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(4).unwrap();
    let observed_levels = ["B", "B", "C", "C"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: observed_levels.clone(),
            levels: Some(vec!["A".to_string(), "B".to_string(), "C".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 4])
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let dispersions = [0.1, 0.1];

    let (_explicit_fit, explicit_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::FactorLevel(
                    FactorLevelContrast::with_reference(
                        "condition",
                        "C",
                        "B",
                        "A",
                        &observed_levels,
                    ),
                )),
        ),
    )
    .unwrap();
    let (_model_frame_fit, model_frame_results) = run_results(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("condition", "C", "B"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                }),
        ),
    )
    .unwrap();

    assert_eq!(model_frame_results, explicit_results);
    assert_eq!(
        model_frame_results.metadata.result_name.as_deref(),
        Some("condition_C_vs_B")
    );
    assert_eq!(
        model_frame_results.metadata.comparison.as_deref(),
        Some("factor-level contrast: condition C vs B")
    );
}

#[test]
fn fixed_dispersion_lrt_model_frame_contrast_accepts_cleaned_factor_name_alias() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        4,
        vec![
            0, 0, 10, 10, //
            10, 20, 40, 50,
        ],
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        4,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "cell.type_B.1_vs_A.0".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(
        4,
        1,
        vec![1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into()]),
    )
    .unwrap();
    let levels = ["A 0", "A 0", "B-1", "B-1"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "cell type".to_string(),
            sample_levels: levels.clone(),
            levels: Some(vec!["A 0".to_string(), "B-1".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 4])
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let dispersions = [0.1, 0.1];

    let (_explicit_fit, explicit_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::FactorLevel(FactorLevelContrast::new(
                    "cell type",
                    "B-1",
                    "A 0",
                    &levels,
                ))),
        ),
    )
    .unwrap();
    let (model_frame_fit, model_frame_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("cell.type", "B-1", "A 0"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                }),
        ),
    )
    .unwrap();
    let (stored_fit, stored_results) = run_results(
        builder.clone().model_frame(model_frame.clone()).run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("cell.type", "B-1", "A 0"),
                    sample_levels: None,
                    model_frame: None,
                }),
        ),
    )
    .unwrap();
    let (_alias_fit, alias_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("cell.type", "B.1", "A.0"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                }),
        ),
    )
    .unwrap();
    let replacement = run_lrt_replacement(
        builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &ResultsContrast::character("cell.type", "B-1", "A 0"),
                    sample_levels: None,
                    model_frame: Some(&model_frame),
                })
                .cooks_replacement(&CooksReplacementOptions::new(f64::MAX)),
        ),
    )
    .unwrap();

    assert_eq!(model_frame_results, explicit_results);
    assert_eq!(stored_results, explicit_results);
    assert_eq!(alias_results, explicit_results);
    assert_eq!(replacement.results, explicit_results);
    assert_eq!(model_frame_fit.current_model_frame(), Some(&model_frame));
    assert_eq!(stored_fit.current_model_frame(), Some(&model_frame));
    assert_eq!(
        replacement.original_fit.current_model_frame(),
        Some(&model_frame)
    );
    assert_eq!(
        model_frame_results.metadata.result_name.as_deref(),
        Some("cell.type_B.1_vs_A.0")
    );
    assert_eq!(
        model_frame_results.metadata.comparison.as_deref(),
        Some("factor-level contrast: cell type B-1 vs A 0")
    );
}

#[test]
fn fixed_dispersion_lrt_formula_ordered_contrast_requires_polynomial_selectors() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        4,
        vec![
            8, 9, 14, 16, //
            30, 36, 50, 58,
        ],
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(4).unwrap();
    let levels = ["A", "A", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 4])
        .disable_cooks_cutoff()
        .disable_independent_filtering()
        .model_frame(FormulaModelFrame {
            factors: vec![FormulaFactorColumn {
                name: "condition".to_string(),
                sample_levels: levels,
                levels: Some(vec!["A".to_string(), "B".to_string()]),
                reference: Some("A".to_string()),
            }],
            numeric_covariates: Vec::new(),
        });
    let formula_design = builder
        .expanded_formula_design_with_offsets("~ ordered(condition, levels=c('B','A'))")
        .unwrap();
    let full = &formula_design.design.standard_design;
    let model_frame = &formula_design.model_frame;
    let dispersions = [0.1, 0.1];
    let invalid = ResultsContrast::character("ordered.condition..levels...c..B....A...", "A", "B");
    let error = run_results(
        builder.clone().run(
            &Analysis::new(&counts, full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &invalid,
                    sample_levels: None,
                    model_frame: Some(model_frame),
                }),
        ),
    )
    .unwrap_err();
    crate::support::assert_ordered_factor_contrast_error(
        error,
        r#"ordered(condition, levels = c("B", "A"))"#,
    );
    let numeric = ResultsContrast::numeric(vec![0.0, 1.0]);
    let named = ResultsContrast::list(vec![full.coefficient_names().unwrap()[1].clone()], vec![]);
    let (_, numerical) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &numeric,
                    sample_levels: None,
                    model_frame: Some(model_frame),
                }),
        ),
    )
    .unwrap();
    let (_, selected) = run_results(
        builder.run(
            &Analysis::new(&counts, full)
                .lrt(&reduced)
                .fixed_dispersion(&dispersions)
                .result(ResultColumn::Results {
                    contrast: &named,
                    sample_levels: None,
                    model_frame: Some(model_frame),
                }),
        ),
    )
    .unwrap();
    assert_eq!(numerical.rows, selected.rows);
}

#[test]
fn fixed_dispersion_lrt_factor_level_contrast_applies_low_count_cooks_gate() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![1, 20, 21, 20, 20, 20]).unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(
        6,
        1,
        vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into()]),
    )
    .unwrap();
    // This numerical fixture represents the stated original factor formula.
    let full = full.with_origin(DesignOrigin::formula(vec!["condition".into()]).unwrap());
    let levels = ["A", "A", "A", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();

    let (_fit, results) = run_results(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 6])
            .cooks_cutoff_threshold(0.0)
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.1])
                    .result(ResultColumn::FactorLevel(FactorLevelContrast::new(
                        "condition",
                        "B",
                        "A",
                        &levels,
                    ))),
            ),
    )
    .unwrap();

    assert!(results.rows[0].max_cooks.unwrap() > 0.0);
    assert_eq!(results.rows[0].cooks_outlier, Some(false));
    assert!(results.rows[0].pvalue.is_some());
}

#[test]
fn fixed_dispersion_lrt_coefficient_uses_stored_formula_low_count_cooks_gate() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![1, 20, 21, 20, 20, 20]).unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(
        6,
        1,
        vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into()]),
    )
    .unwrap();
    // This numerical fixture represents the stated original factor formula.
    let full = full.with_origin(DesignOrigin::formula(vec!["condition".into()]).unwrap());
    let levels = ["A", "A", "A", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: levels,
            levels: Some(vec!["A".to_string(), "B".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .cooks_cutoff_threshold(0.0)
        .disable_independent_filtering();

    let (_generic_fit, generic_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    // A model frame alone cannot give a primitive matrix formula semantics.
    let matrix_design = full.clone().with_origin(DesignOrigin::matrix());
    let (_, matrix_results) = run_results(
        builder.clone().model_frame(model_frame.clone()).run(
            &Analysis::new(&counts, &matrix_design)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    assert_eq!(matrix_results.rows[0].cooks_outlier, Some(true));
    assert_eq!(matrix_results.rows[0].pvalue, None);
    let formula_builder = builder.clone().model_frame(model_frame);
    let (_formula_fit, formula_results) = run_results(
        formula_builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let replacement = run_lrt_replacement(
        formula_builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1))
                .cooks_replacement(&CooksReplacementOptions::new(f64::MAX)),
        ),
    )
    .unwrap();

    assert!(formula_results.rows[0].max_cooks.unwrap() > 0.0);
    assert_eq!(generic_results.rows[0].cooks_outlier, Some(true));
    assert_eq!(generic_results.rows[0].pvalue, None);
    assert_eq!(formula_results.rows[0].cooks_outlier, Some(false));
    assert!(formula_results.rows[0].pvalue.is_some());
    assert_eq!(replacement.results.rows[0].cooks_outlier, Some(false));
    assert!(replacement.results.rows[0].pvalue.is_some());
}

#[test]
fn fixed_dispersion_lrt_coefficient_uses_cleaned_stored_reference_for_cooks_gate() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![1, 20, 21, 20, 20, 20]).unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec![
            "Intercept".into(),
            "cell.type_B.cell_vs_A.cell".into(),
        ]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(counts.n_samples()).unwrap();
    // This numerical fixture represents the stated original factor formula.
    let full = full.with_origin(DesignOrigin::formula(vec!["cell type".into()]).unwrap());
    let levels = ["A cell", "A cell", "A cell", "B cell", "B cell", "B cell"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "cell type".to_string(),
            sample_levels: levels,
            levels: Some(vec!["A cell".to_string(), "B cell".to_string()]),
            reference: Some("A.cell".to_string()),
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .cooks_cutoff_threshold(0.0)
        .disable_independent_filtering();

    let (_generic_fit, generic_results) = run_results(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let formula_builder = builder.clone().model_frame(model_frame);
    let (_formula_fit, formula_results) = run_results(
        formula_builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let replacement = run_lrt_replacement(
        formula_builder.run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Coefficient(1))
                .cooks_replacement(&CooksReplacementOptions::new(f64::MAX)),
        ),
    )
    .unwrap();

    assert_eq!(generic_results.rows[0].cooks_outlier, Some(true));
    assert_eq!(generic_results.rows[0].pvalue, None);
    assert_eq!(formula_results.rows[0].cooks_outlier, Some(false));
    assert!(formula_results.rows[0].pvalue.is_some());
    assert_eq!(replacement.results.rows[0].cooks_outlier, Some(false));
    assert!(replacement.results.rows[0].pvalue.is_some());
}

#[test]
fn fixed_dispersion_lrt_named_replacement_uses_stored_formula_low_count_cooks_gate() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![1, 20, 21, 20, 20, 20]).unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(counts.n_samples()).unwrap();
    // This numerical fixture represents the stated original factor formula.
    let full = full.with_origin(DesignOrigin::formula(vec!["condition".into()]).unwrap());
    let levels = ["A", "A", "A", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: levels,
            levels: Some(vec!["A".to_string(), "B".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .cooks_cutoff_threshold(0.0)
        .disable_independent_filtering();
    let contrast = ContrastSpec::coefficient_name("condition_B_vs_A");
    let options = CooksReplacementOptions::new(f64::MAX);

    let generic = run_lrt_replacement(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Spec(&contrast))
                .cooks_replacement(&options),
        ),
    )
    .unwrap();
    let formula = run_lrt_replacement(
        builder.model_frame(model_frame).run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Spec(&contrast))
                .cooks_replacement(&options),
        ),
    )
    .unwrap();

    assert!(formula.results.rows[0].max_cooks.unwrap() > 0.0);
    assert_eq!(generic.results.rows[0].cooks_outlier, Some(true));
    assert_eq!(generic.results.rows[0].pvalue, None);
    assert_eq!(formula.results.rows[0].cooks_outlier, Some(false));
    assert!(formula.results.rows[0].pvalue.is_some());
    assert_eq!(
        formula.results.metadata.comparison.as_deref(),
        Some("coefficient condition_B_vs_A")
    );
}

#[test]
fn fixed_dispersion_lrt_reverse_numeric_replacement_uses_stored_formula_low_count_cooks_gate() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![1, 20, 21, 20, 20, 20]).unwrap();
    let full = DesignMatrix::from_row_major(
        6,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(counts.n_samples()).unwrap();
    // This numerical fixture represents the stated original factor formula.
    let full = full.with_origin(DesignOrigin::formula(vec!["condition".into()]).unwrap());
    let levels = ["A", "A", "A", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: levels,
            levels: Some(vec!["A".to_string(), "B".to_string()]),
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.0; 6])
        .cooks_cutoff_threshold(0.0)
        .disable_independent_filtering();
    let options = CooksReplacementOptions::new(f64::MAX);

    let generic = run_lrt_replacement(
        builder.clone().run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Numeric(&[0.0, -1.0]))
                .cooks_replacement(&options),
        ),
    )
    .unwrap();
    let formula = run_lrt_replacement(
        builder.model_frame(model_frame).run(
            &Analysis::new(&counts, &full)
                .lrt(&reduced)
                .fixed_dispersion(&[0.1])
                .result(ResultColumn::Numeric(&[0.0, -1.0]))
                .cooks_replacement(&options),
        ),
    )
    .unwrap();

    assert!(formula.results.rows[0].max_cooks.unwrap() > 0.0);
    assert_eq!(generic.results.rows[0].cooks_outlier, Some(true));
    assert_eq!(generic.results.rows[0].pvalue, None);
    assert_eq!(formula.results.rows[0].cooks_outlier, Some(false));
    assert!(formula.results.rows[0].pvalue.is_some());
    assert_eq!(
        formula.results.rows[0].stat,
        generic.original_results.rows[0].stat
    );
}

fn replacement_lrt_fixture() -> (
    CountMatrix,
    DesignMatrix,
    DesignMatrix,
    Vec<f64>,
    CooksReplacementOptions,
) {
    let counts = CountMatrix::from_row_major_u32(
        2,
        8,
        vec![
            0, 20, 1, 19, 2, 18, 3, 17, //
            12, 28, 10, 30, 14, 26, 11, 29,
        ],
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        8,
        2,
        vec![
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 0.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced = DesignMatrix::from_row_major(
        8,
        1,
        vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        Some(vec!["Intercept".into()]),
    )
    .unwrap();
    let options = CooksReplacementOptions {
        trim: 0.2,
        cooks_cutoff: 0.0,
        min_replicates: 3,
        which_samples: Some(vec![true, false, false, false, false, false, false, false]),
    };
    (counts, full, reduced, vec![0.1, 0.1], options)
}

#[test]
fn fixed_dispersion_lrt_cooks_replacement_refits_marked_rows() {
    let (counts, full, reduced, dispersions, options) = replacement_lrt_fixture();

    let output = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::Coefficient(1))
                    .cooks_replacement(&options),
            ),
    )
    .unwrap();

    assert!(output.refit_plan.n_refit > 0);
    assert!(output.refit_plan.should_refit);
    assert!(output.refit_fit.is_some());
    assert!(output.refit_results.is_some());

    let refit_results = output.refit_results.as_ref().unwrap();
    for gene in output.refit_plan.refit_rows.iter().copied() {
        assert_eq!(
            output.results.rows[gene].stat,
            refit_results.rows[gene].stat
        );
        assert_eq!(
            output.results.rows[gene].pvalue,
            refit_results.rows[gene].pvalue
        );
        assert_eq!(
            output.results.rows[gene].max_cooks,
            output.refit_plan.post_refit_max_cooks[gene]
        );
    }
}

#[test]
fn fixed_dispersion_lrt_contrast_replacement_preserves_metadata() {
    let (counts, full, reduced, dispersions, options) = replacement_lrt_fixture();

    let named = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::Spec(&ContrastSpec::coefficient_name(
                        "condition_B_vs_A",
                    )))
                    .cooks_replacement(&options),
            ),
    )
    .unwrap();

    assert!(named.refit_plan.n_refit > 0);
    assert_eq!(
        named.results.metadata.result_name.as_deref(),
        Some("condition_B_vs_A")
    );
    assert_eq!(
        named.results.metadata.comparison.as_deref(),
        Some("coefficient condition_B_vs_A")
    );
    assert_eq!(
        named.results.metadata.contrast.as_deref(),
        Some(&[0.0, 1.0][..])
    );
    assert_eq!(
        named.original_results.metadata.contrast.as_deref(),
        Some(&[0.0, 1.0][..])
    );
    assert_eq!(
        named
            .refit_results
            .as_ref()
            .unwrap()
            .metadata
            .contrast
            .as_deref(),
        Some(&[0.0, 1.0][..])
    );
}

#[test]
fn fixed_dispersion_lrt_factor_level_replacement_preserves_metadata() {
    let (counts, full, reduced, dispersions, options) = replacement_lrt_fixture();
    let levels = ["A", "A", "A", "A", "B", "B", "B", "B"]
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();

    let output = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::FactorLevel(FactorLevelContrast::new(
                        "condition",
                        "B",
                        "A",
                        &levels,
                    )))
                    .cooks_replacement(&options),
            ),
    )
    .unwrap();
    let request = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::Results {
                        contrast: &ResultsContrast::character("condition", "B", "A"),
                        sample_levels: Some(&levels),
                        model_frame: None,
                    })
                    .cooks_replacement(&options),
            ),
    )
    .unwrap();
    let model_frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".to_string(),
            sample_levels: levels,
            levels: None,
            reference: None,
        }],
        numeric_covariates: Vec::new(),
    };
    let model_frame_request = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::Results {
                        contrast: &ResultsContrast::character("condition", "B", "A"),
                        sample_levels: None,
                        model_frame: Some(&model_frame),
                    })
                    .cooks_replacement(&options),
            ),
    )
    .unwrap();

    assert!(output.refit_plan.n_refit > 0);
    assert_eq!(request.results, output.results);
    assert_eq!(model_frame_request.results, output.results);
    assert_eq!(
        model_frame_request.original_fit.current_model_frame(),
        Some(&model_frame)
    );
    assert_eq!(
        output.results.metadata.result_name.as_deref(),
        Some("condition_B_vs_A")
    );
    assert_eq!(
        output.results.metadata.comparison.as_deref(),
        Some("factor-level contrast: condition B vs A")
    );
    assert_eq!(
        output.results.metadata.contrast.as_deref(),
        Some(&[0.0, 1.0][..])
    );
    assert_eq!(
        output.original_results.metadata.contrast.as_deref(),
        Some(&[0.0, 1.0][..])
    );
    assert_eq!(
        output
            .refit_results
            .as_ref()
            .unwrap()
            .metadata
            .contrast
            .as_deref(),
        Some(&[0.0, 1.0][..])
    );
}

#[test]
fn lrt_replacement_numeric_contrast_validates_stored_model_frame_metadata() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        2,
        vec![
            10, 20, //
            20, 10,
        ],
    )
    .unwrap();
    let full = DesignMatrix::from_row_major(
        2,
        2,
        vec![
            1.0, 0.0, //
            1.0, 1.0,
        ],
        Some(vec!["Intercept".into(), "condition_B_vs_A".into()]),
    )
    .unwrap();
    let reduced =
        DesignMatrix::from_row_major(2, 1, vec![1.0, 1.0], Some(vec!["Intercept".into()])).unwrap();
    let ambiguous = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "cell type".to_string(),
            sample_levels: vec!["A".to_string(), "B".to_string()],
            levels: None,
            reference: None,
        }],
        numeric_covariates: vec![FormulaNumericColumn {
            name: "cell-type".to_string(),
            values: vec![0.0, 1.0],
        }],
    };
    let options = CooksReplacementOptions::new(f64::MAX);

    let error = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 2])
            .model_frame(ambiguous)
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.1, 0.1])
                    .result(ResultColumn::Results {
                        contrast: &ResultsContrast::numeric(vec![0.0, 1.0]),
                        sample_levels: None,
                        model_frame: None,
                    })
                    .cooks_replacement(&options),
            ),
    )
    .unwrap_err();

    assert_ambiguous_name(
        error,
        ErrorKind::Formula,
        NameScope::FormulaVariable,
        "cell-type",
        &["cell type", "cell-type"],
    );
}

#[test]
fn fixed_dispersion_lrt_replacement_skips_when_no_rows_are_marked() {
    let (counts, full, reduced, dispersions, _options) = replacement_lrt_fixture();

    let output = run_lrt_replacement(
        DeseqBuilder::new()
            .size_factors(vec![1.0; 8])
            .disable_independent_filtering()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&dispersions)
                    .result(ResultColumn::Coefficient(1))
                    .cooks_replacement(&CooksReplacementOptions::new(f64::MAX)),
            ),
    )
    .unwrap();

    assert_eq!(output.refit_plan.n_refit, 0);
    assert!(!output.refit_plan.should_refit);
    assert!(output.refit_fit.is_none());
    assert!(output.refit_results.is_none());
    assert_eq!(
        output.results.rows.len(),
        output.original_results.rows.len()
    );
    for (final_row, original_row) in output
        .results
        .rows
        .iter()
        .zip(&output.original_results.rows)
    {
        assert_eq!(final_row.log2_fold_change, original_row.log2_fold_change);
        assert_eq!(final_row.stat, original_row.stat);
        assert_eq!(final_row.pvalue, original_row.pvalue);
        assert_eq!(final_row.max_cooks, original_row.max_cooks);
        assert_eq!(final_row.cooks_outlier, Some(false));
    }
    assert_eq!(
        output.refit_plan.replacement.replaced_counts.as_slice(),
        counts.as_slice()
    );
}

#[test]
fn fixed_dispersion_lrt_pipeline_validates_inputs() {
    let counts = CountMatrix::from_row_major_u32(1, 4, vec![10, 10, 20, 20]).unwrap();
    let full =
        DesignMatrix::from_row_major(4, 2, vec![1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0], None)
            .unwrap();
    let reduced = DesignMatrix::from_row_major(4, 1, vec![1.0, 1.0, 1.0, 1.0], None).unwrap();
    let same_rank = DesignMatrix::from_row_major(4, 2, vec![1.0; 8], None).unwrap();
    let rank_deficient_reduced =
        DesignMatrix::from_row_major(4, 1, vec![0.0, 0.0, 0.0, 0.0], None).unwrap();
    let bad_samples = DesignMatrix::from_row_major(3, 1, vec![1.0, 1.0, 1.0], None).unwrap();

    assert!(
        DeseqBuilder::new()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[])
                    .result(ResultColumn::Coefficient(1))
            )
            .is_err()
    );
    assert!(
        DeseqBuilder::new()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&same_rank)
                    .fixed_dispersion(&[0.1])
                    .result(ResultColumn::Coefficient(1))
            )
            .is_err()
    );
    assert!(
        DeseqBuilder::new()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&rank_deficient_reduced)
                    .fixed_dispersion(&[0.1])
                    .result(ResultColumn::Coefficient(1))
            )
            .is_err()
    );
    assert!(
        DeseqBuilder::new()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&bad_samples)
                    .fixed_dispersion(&[0.1])
                    .result(ResultColumn::Coefficient(1))
            )
            .is_err()
    );
    assert!(
        DeseqBuilder::new()
            .run(
                &Analysis::new(&counts, &full)
                    .lrt(&reduced)
                    .fixed_dispersion(&[0.1])
                    .result(ResultColumn::Coefficient(2))
            )
            .is_err()
    );
}
