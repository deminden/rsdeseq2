use super::*;
use rcompat_numeric::numeric::math::ProfileMath;

fn prior_result(request: &Analysis<'_>) -> BetaPriorRunOutput {
    let output = DeseqBuilder::new().run(request).unwrap();
    let RunOutput::BetaPrior(output) = output else {
        panic!("expected beta-prior results");
    };
    output
}

#[test]
fn factor_and_matrix_requests_use_the_same_fixed_fit() {
    let counts = CountMatrix::from_row_major_u32_with_names(
        2,
        4,
        vec![10, 12, 20, 24, 30, 33, 45, 54],
        Some(vec!["gene_a".into(), "gene_b".into()]),
        None,
    )
    .unwrap();
    let levels = ["A", "A", "B", "B"].map(str::to_owned);
    let design = expanded_factor_design("condition", &levels, "A").unwrap();
    let matrices = ExpandedModelBetaPriorDesignInput {
        standard_design: &design.standard_design,
        expanded_design: &design.expanded_design,
        coefficient_groups: &design.coefficient_groups,
    };
    let dispersions = [0.05, 0.08];
    let input = SuppliedBetaPrior {
        offsets: Offsets::PerSample(&[1.0; 4]),
        weights: None,
        dispersions: &dispersions,
        base_mean: &[16.5, 40.5],
        dispersion_trend: &dispersions,
        options: &BetaPriorRefitOptions::default(),
    };
    let factor = ExpandedDesign::Factor {
        name: "condition",
        sample_levels: &levels,
        reference: "A",
    };
    let direct = fit_expanded_glms_with_estimated_beta_prior(
        GlmInput::new(&counts, input.offsets, input.dispersions),
        matrices,
        input.base_mean,
        input.dispersion_trend,
        input.options.clone(),
    )
    .unwrap();
    let coefficient = Analysis::expanded_beta_prior(&counts, factor, input)
        .result(ResultColumn::Name("condition_B_vs_A"));
    let out = prior_result(&coefficient);
    assert_eq!(out.expanded_design, design.expanded_design);
    assert_eq!(out.expanded_fit, direct.expanded_prior_fit);
    assert_eq!(out.fit.beta.as_ref(), Some(&direct.prior_fit.beta));
    assert_eq!(out.beta_prior_variance, direct.beta_prior_variance);
    assert_eq!(
        out.results,
        build_wald_results(
            input.base_mean,
            &direct.prior_fit,
            1,
            counts.gene_names(),
            Some(&dispersions),
        )
        .unwrap()
    );

    let contrast = [0.0, 1.0];
    let request = Analysis::expanded_beta_prior(&counts, ExpandedDesign::Matrices(matrices), input)
        .result(ResultColumn::Numeric(&contrast));
    assert_eq!(
        prior_result(&request).results,
        build_wald_contrast_results(
            input.base_mean,
            &direct.prior_fit,
            &wald_test_contrast(&direct.prior_fit, &contrast).unwrap(),
            counts.gene_names(),
            Some(&dispersions),
        )
        .unwrap()
    );
    for precision in [Precision::Compatible, Precision::Converged] {
        let output = prior_result(&request.precision(precision).log_probabilities(true));
        let logs = output.results.log_probabilities.unwrap();
        for (row, log) in output.results.rows.iter().zip(logs.log_pvalue) {
            assert_relative_eq!(row.pvalue.unwrap().ln(), log.unwrap(), epsilon = 1e-14);
        }
    }
}

#[test]
fn formula_and_model_frame_reuse_additive_interactions_and_apply_offsets() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        8,
        vec![
            10, 12, 15, 16, 20, 24, 25, 30, 30, 35, 38, 40, 45, 54, 60, 67,
        ],
    )
    .unwrap();
    let levels = ["A", "A", "A", "A", "B", "B", "B", "B"].map(str::to_owned);
    let dose = [0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0];
    let exposure = [0.3_f64, 0.1, 0.2, 0.0, -0.1, -0.2, 0.0, 0.2];
    let factors = [ExpandedFactorSpec {
        factor: "condition",
        sample_levels: &levels,
        reference: "A",
        levels: None,
    }];
    let numeric = [
        ExpandedNumericSpec {
            name: "dose",
            values: &dose,
        },
        ExpandedNumericSpec {
            name: "exposure",
            values: &exposure,
        },
    ];
    let frame = FormulaModelFrame {
        factors: vec![FormulaFactorColumn {
            name: "condition".into(),
            sample_levels: levels.to_vec(),
            levels: None,
            reference: Some("A".into()),
        }],
        numeric_covariates: numeric
            .iter()
            .map(|column| FormulaNumericColumn {
                name: column.name.into(),
                values: column.values.to_vec(),
            })
            .collect(),
    };
    let formula = "~ condition + dose + condition:dose + offset(exposure)";
    let formula_design = ExpandedDesign::Formula {
        formula,
        factors: &factors,
        numeric: &numeric,
    };
    let frame_design = ExpandedDesign::ModelFrame {
        formula,
        frame: &frame,
    };
    let interactions = [ExpandedFactorNumericInteractionSpec {
        factor: "condition",
        numeric: "dose",
    }];
    let additive = ExpandedDesign::Additive {
        factors: &factors,
        numeric: &numeric[..1],
        factor_interactions: &[],
        factor_numeric_interactions: &interactions,
        numeric_interactions: &[],
    };
    let factors = [1.0, 1.1, 0.9, 1.2, 1.2, 1.1, 0.95, 0.8];
    let adjusted =
        std::array::from_fn::<_, 8, _>(|sample| factors[sample] * exposure[sample].exp_p());
    let assay = RowMajorMatrix::from_row_major(
        2,
        8,
        factors
            .iter()
            .copied()
            .chain(factors.iter().map(|x| x * 1.05))
            .collect(),
    )
    .unwrap();
    let adjusted_assay = RowMajorMatrix::from_row_major(
        2,
        8,
        assay
            .as_slice()
            .iter()
            .zip(exposure.iter().cycle())
            .map(|(value, log)| value * log.exp_p())
            .collect(),
    )
    .unwrap();
    let weights = RowMajorMatrix::from_row_major(
        2,
        8,
        vec![
            1.0, 0.8, 1.0, 1.0, 1.0, 0.9, 1.0, 1.0, 1.0, 0.8, 1.0, 1.0, 0.9, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let options = BetaPriorRefitOptions::default();
    for (offsets, expected_offsets) in [
        (Offsets::PerSample(&factors), Offsets::PerSample(&adjusted)),
        (Offsets::PerCell(&assay), Offsets::PerCell(&adjusted_assay)),
    ] {
        let input = SuppliedBetaPrior {
            offsets,
            weights: Some(&weights),
            dispersions: &[0.05, 0.08],
            base_mean: &[16.5, 40.5],
            dispersion_trend: &[0.05, 0.08],
            options: &options,
        };
        let request = |design, data| {
            Analysis::expanded_beta_prior(&counts, design, data)
                .result(ResultColumn::Coefficient(3))
        };
        let formula_output = prior_result(&request(formula_design, input));
        let framed_output = prior_result(&request(frame_design, input));
        let expected = prior_result(&request(
            additive,
            SuppliedBetaPrior {
                offsets: expected_offsets,
                ..input
            },
        ));
        assert_eq!(
            framed_output.expanded_design,
            formula_output.expanded_design
        );
        assert_eq!(framed_output.expanded_fit, formula_output.expanded_fit);
        assert_eq!(framed_output.results, formula_output.results);
        assert_eq!(formula_output.expanded_design, expected.expanded_design);
        assert_eq!(formula_output.expanded_fit, expected.expanded_fit);
        assert_eq!(formula_output.results, expected.results);
        assert_eq!(formula_output.fit.size_factors, expected.fit.size_factors);
        assert_eq!(
            formula_output.fit.normalization_factors,
            expected.fit.normalization_factors
        );
    }
}

#[test]
fn replacement_merges_only_planned_rows_and_preserves_input_weights() {
    let counts =
        CountMatrix::from_row_major_u32(2, 4, vec![10, 12, 120, 24, 30, 33, 45, 54]).unwrap();
    let levels = ["A", "A", "B", "B"].map(str::to_owned);
    let design = ExpandedDesign::Factor {
        name: "condition",
        sample_levels: &levels,
        reference: "A",
    };
    let weights =
        RowMajorMatrix::from_row_major(2, 4, vec![1.0, 0.8, 1.0, 1.0, 1.0, 0.9, 1.0, 1.0]).unwrap();
    let size_factors = [1.0; 4];
    let assay = RowMajorMatrix::from_row_major(2, 4, vec![1.0; 8]).unwrap();
    let replacement = CooksReplacementOptions {
        trim: 0.2,
        cooks_cutoff: 0.0,
        min_replicates: 3,
        which_samples: Some(vec![false, false, true, false]),
    };
    let skipped = CooksReplacementOptions {
        cooks_cutoff: 1e6,
        ..replacement.clone()
    };
    let builder = DeseqBuilder::new();
    for offsets in [Offsets::PerSample(&size_factors), Offsets::PerCell(&assay)] {
        let input = SuppliedBetaPrior {
            offsets,
            weights: Some(&weights),
            dispersions: &[0.05, 0.08],
            base_mean: &[41.5, 40.5],
            dispersion_trend: &[0.05, 0.08],
            options: &BetaPriorRefitOptions::default(),
        };
        let analysis = Analysis::expanded_beta_prior(&counts, design, input)
            .result(ResultColumn::Numeric(&[0.0, 1.0]));
        let output = prior_result(&analysis.cooks_replacement(&replacement));
        let plan = output.refit_plan.as_ref().unwrap();
        assert!(plan.requires_refit());
        assert_eq!(
            plan.replacement.replaced_counts.as_slice(),
            &[10, 12, 41, 24, 30, 33, 40, 54]
        );
        let refit = Analysis::expanded_beta_prior(
            &plan.replacement.replaced_counts,
            design,
            SuppliedBetaPrior {
                base_mean: &plan.replaced_base_mean,
                ..input
            },
        )
        .result(analysis.result);
        let direct = prior_result(&refit);
        assert_eq!(output.refit_fit.as_deref().unwrap().beta, direct.fit.beta);
        let merged = builder
            .run(&analysis.cooks_replacement(&replacement))
            .unwrap();
        let (fit, results) = merged.into_fit_and_results().unwrap();
        let results = results.unwrap();
        let beta = fit.beta.as_ref().unwrap();
        for &gene in &plan.refit_rows {
            assert_eq!(
                beta.row(gene).unwrap(),
                direct.fit.beta.as_ref().unwrap().row(gene).unwrap()
            );
            assert_eq!(
                results.rows[gene].log2_fold_change,
                direct.results.rows[gene].log2_fold_change
            );
            assert_eq!(results.rows[gene].base_mean, plan.replaced_base_mean[gene]);
        }
        let skipped = prior_result(&analysis.cooks_replacement(&skipped));
        assert!(skipped.refit_fit.is_none());
        assert!(!skipped.refit_plan.unwrap().requires_refit());
    }
}

#[test]
fn supplied_prior_rejects_nondefault_test_and_filter_settings() {
    let counts =
        CountMatrix::from_row_major_u32(2, 4, vec![10, 12, 20, 24, 30, 33, 45, 54]).unwrap();
    let levels = ["A", "A", "B", "B"].map(str::to_owned);
    let options = BetaPriorRefitOptions::default();
    let request = Analysis::expanded_beta_prior(
        &counts,
        ExpandedDesign::Factor {
            name: "condition",
            sample_levels: &levels,
            reference: "A",
        },
        SuppliedBetaPrior {
            offsets: Offsets::PerSample(&[1.0; 4]),
            weights: None,
            dispersions: &[0.05, 0.08],
            base_mean: &[16.5, 40.5],
            dispersion_trend: &[0.05, 0.08],
            options: &options,
        },
    );
    let builder = DeseqBuilder::new();
    let expected = prior_result(&request).results;
    let explicit = builder
        .clone()
        .disable_independent_filtering()
        .run(&request)
        .unwrap();
    assert_eq!(explicit.results(), Some(&expected));

    for invalid in [
        builder
            .clone()
            .wald_lfc_threshold(1., WaldAlternative::GreaterAbs),
        builder
            .clone()
            .wald_lfc_threshold(0., WaldAlternative::Greater),
        builder.clone().wald_t_residual_degrees_of_freedom(),
        builder.clone().wald_t_degrees_of_freedom(4.),
        builder
            .clone()
            .wald_t_per_gene_degrees_of_freedom(vec![3., 5.]),
        builder.clone().independent_filtering_alpha(0.05),
        builder.independent_filtering_theta(vec![0., 0.5]),
    ] {
        for req in [
            request,
            request
                .result(ResultColumn::Numeric(&[0., 1.]))
                .log_probabilities(true),
        ] {
            assert!(
                matches!(invalid.run(&req), Err(DeseqError::InvalidOptions { reason })
                if reason.contains("supplied beta-prior"))
            );
        }
    }
}
