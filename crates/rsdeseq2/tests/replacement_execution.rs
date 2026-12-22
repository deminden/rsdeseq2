//! Execution policy from original DESeq2, shared across fitting/selection routes.
use crate::support::analysis_api::*;
use crate::support::json_prefixed_bits as numbers;
use crate::support::run::run_replacement;
use serde_json::Value;

fn matrix_bits(m: &Option<RowMajorMatrix<f64>>) -> Option<Vec<u64>> {
    m.as_ref()
        .map(|m| m.as_slice().iter().map(|v| v.to_bits()).collect())
}

#[test]
fn ineligible_samples_do_not_refit_or_change_original_fits_and_results() {
    let r: Value =
        serde_json::from_str(include_str!("data/replacement_execution_r462.json")).unwrap();
    let genes = r["genes"].as_u64().unwrap() as usize;
    let samples = r["samples"].as_u64().unwrap() as usize;
    let counts = CountMatrix::from_row_major_u32(
        genes,
        samples,
        r["counts"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap() as u32)
            .collect(),
    )
    .unwrap();
    let design = DesignMatrix::from_row_major(samples, 2, numbers(&r["design"]), None).unwrap();
    let reduced = DesignMatrix::from_row_major(samples, 1, vec![1.0; samples], None).unwrap();
    let dispersions = vec![0.1; genes];
    let contrast = [0.0, 1.0];
    let mut options = CooksReplacementOptions::new(
        resolve_cooks_cutoff(CooksCutoff::Default, samples, 2)
            .unwrap()
            .unwrap(),
    );
    options.min_replicates = 7;
    let mut unexpected_refits = Vec::new();
    let cases = r["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 8);
    for c in cases {
        assert_eq!(c["refit_calls"], 0);
        assert_eq!(c["gene_fit_calls"], 1);
        assert_eq!(c["complete_results_identical_to_disabled"], true);
        let lrt = c["test"] == "LRT";
        let mut builder = DeseqBuilder::new()
            .automatic_dispersion_means()
            .fit_type(FitType::Mean)
            .size_factors(numbers(&r["size_factors"]))
            .disable_cooks_cutoff()
            .disable_independent_filtering();
        let test_request = if lrt {
            TestRequest::Lrt {
                reduced: DesignInput::Matrix(&reduced),
            }
        } else {
            TestRequest::Wald
        };
        if c["normalization_factors"].as_bool().unwrap() {
            builder = builder.normalization_factors(
                RowMajorMatrix::from_row_major(
                    genes,
                    samples,
                    numbers(&r["normalization_factors"]),
                )
                .unwrap(),
            );
        }
        if c["weights"].as_bool().unwrap() {
            builder = builder.observation_weights(
                RowMajorMatrix::from_row_major(genes, samples, numbers(&r["weights"])).unwrap(),
            );
        }
        for fixed in [false, true] {
            for use_contrast in [false, true] {
                let column = if use_contrast {
                    ResultColumn::Numeric(&contrast)
                } else {
                    ResultColumn::Default
                };
                let mut request = Analysis::new(&counts, &design)
                    .test(test_request)
                    .result(column)
                    .cooks_replacement(&options);
                if fixed {
                    request = request.fixed_dispersion(&dispersions);
                }
                let output = run_replacement(builder.run(&request)).unwrap();
                let (original, refit, raw_results, final_results, plan) = match &output {
                    CooksReplacementTestOutput::Wald(o) => (
                        &o.original_fit,
                        &o.refit_fit,
                        &o.original_results,
                        &o.results,
                        &o.refit_plan,
                    ),
                    CooksReplacementTestOutput::Lrt(o) => (
                        &o.original_fit,
                        &o.refit_fit,
                        &o.original_results,
                        &o.results,
                        &o.refit_plan,
                    ),
                };
                assert!(!plan.has_replaceable_samples());
                // A real candidate is essential: a naturally empty plan could pass
                // this test even if every unnecessary fitting branch still ran.
                assert!(
                    plan.n_refit > 0 && plan.should_refit,
                    "{} fixed={fixed}",
                    c["name"]
                );
                assert_eq!(plan.replacement.replaced_counts, counts);
                if refit.is_some() {
                    unexpected_refits.push(format!(
                        "{} fixed={fixed} contrast={use_contrast}",
                        c["name"]
                    ));
                    continue;
                }
                assert_eq!(final_results.rows, raw_results.rows);
                let snapshots = [
                    &original.beta,
                    &original.beta_se,
                    &original.beta_covariance,
                    &original.mu,
                    &original.cooks,
                ]
                .map(matrix_bits);
                let original_zero = original.all_zero.clone();
                let (merged, results, retained) = output.into_merged_fit().unwrap();
                assert_eq!(
                    [
                        &merged.beta,
                        &merged.beta_se,
                        &merged.beta_covariance,
                        &merged.mu,
                        &merged.cooks
                    ]
                    .map(matrix_bits),
                    snapshots
                );
                assert_eq!(merged.all_zero, original_zero);
                let request = ResultRequest::new(
                    ResultsContrast::Numeric(contrast.to_vec()),
                    WaldTestOptions::default(),
                    CooksCutoff::Disabled,
                    IndependentFilteringOptions {
                        enabled: false,
                        ..Default::default()
                    },
                )
                .unwrap();
                let later = merged
                    .results_for_request_with_replacement(&counts, &request, None, &retained)
                    .unwrap();
                for (actual, expected) in later.rows.iter().zip(&results.rows) {
                    assert_eq!(actual.base_mean, expected.base_mean);
                    assert_eq!(actual.stat, expected.stat);
                    assert_eq!(actual.pvalue, expected.pvalue);
                    assert_eq!(actual.padj, expected.padj);
                }
            }
        }
    }
    assert!(
        unexpected_refits.is_empty(),
        "unnecessary refits: {unexpected_refits:?}"
    );
}

#[test]
fn repeated_queries_apply_the_post_refit_cooks_maxima_before_adjustment() {
    // Three groups of four. The second gene has outliers in both B and C,
    // the third only in B. The fourth becomes all-zero after replacement.
    let rows = [
        [11, 12, 13, 14, 11, 12, 13, 14, 11, 12, 13, 14],
        [11, 12, 13, 14, 10000, 12, 13, 14, 10000, 12, 13, 14],
        [11, 12, 13, 14, 10000, 12, 13, 14, 11, 12, 13, 14],
        [0, 0, 0, 0, 10000, 0, 0, 0, 0, 0, 0, 0],
        [0; 12],
        [10, 13, 15, 14, 0, 0, 0, 0, 0, 0, 0, 0],
    ];
    let counts = CountMatrix::from_row_major_u32(rows.len(), 12, rows.concat()).unwrap();
    let design = DesignMatrix::from_row_major(
        12,
        3,
        (0..12)
            .flat_map(|i| [1., f64::from((4..8).contains(&i)), f64::from(i >= 8)])
            .collect(),
        None,
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(12).unwrap();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.; 12])
        .cooks_cutoff_threshold(1.);
    let dispersions = [0.1; 6];
    let contrast = [0., 1., 0.];
    for all_eligible in [false, true] {
        let options = CooksReplacementOptions {
            which_samples: Some(
                (0..12)
                    .map(|i| all_eligible || (4..8).contains(&i))
                    .collect(),
            ),
            ..CooksReplacementOptions::new(1.)
        };
        for test in [
            TestRequest::Wald,
            TestRequest::Lrt {
                reduced: DesignInput::Matrix(&reduced),
            },
        ] {
            let (fit, fresh, plan) = run_replacement(
                builder.run(
                    &Analysis::new(&counts, &design)
                        .fixed_dispersion(&dispersions)
                        .test(test)
                        .result(ResultColumn::Numeric(&contrast))
                        .cooks_replacement(&options),
                ),
            )
            .unwrap()
            .into_merged_fit()
            .unwrap();
            assert_eq!(plan.refit_rows, [1, 2]);
            assert_eq!(plan.new_all_zero_rows, [3]);
            let query = |cutoff| {
                let request = ResultRequest::new(
                    ResultsContrast::Numeric(contrast.to_vec()),
                    WaldTestOptions::default(),
                    cutoff,
                    IndependentFilteringOptions::default(),
                )
                .unwrap();
                fit.results_for_request_with_replacement(&counts, &request, None, &plan)
                    .unwrap()
            };
            let repeated = query(CooksCutoff::Threshold(1.));
            if all_eligible {
                assert_eq!(repeated.rows[1].max_cooks, None);
                assert_eq!(repeated.rows[1].cooks_outlier, None);
            } else {
                let remaining = plan.post_refit_max_cooks[1].unwrap();
                assert!(remaining > 1.);
                assert_eq!(repeated.rows[1].cooks_outlier, Some(true));
                assert_eq!(repeated.rows[1].pvalue, None);
                assert_eq!(repeated.rows[1].padj, None);
                // Later requests use their own strict cutoff, even on refitted rows.
                assert!(
                    query(CooksCutoff::Threshold(remaining)).rows[1]
                        .pvalue
                        .is_some()
                );
                assert!(query(CooksCutoff::Disabled).rows[1].pvalue.is_some());
            }
            assert!(repeated.rows[2].pvalue.is_some());
            assert_eq!(repeated.rows[3].pvalue, Some(1.));
            assert_eq!(repeated.rows[3].dispersion, Some(dispersions[3]));
            assert_eq!(repeated.rows, fresh.rows);
            assert_eq!(repeated.independent_filtering, fresh.independent_filtering);
        }
    }
}

#[test]
fn zero_only_replacement_keeps_its_cooks_diagnostic_and_unit_probability() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        12,
        vec![
            11, 12, 13, 14, 11, 12, 13, 14, 11, 12, 13, 14, //
            0, 0, 0, 0, 10000, 0, 0, 0, 0, 0, 0, 0,
        ],
    )
    .unwrap();
    let design = DesignMatrix::from_row_major(
        12,
        3,
        (0..12)
            .flat_map(|i| [1., f64::from((4..8).contains(&i)), f64::from(i >= 8)])
            .collect(),
        None,
    )
    .unwrap();
    let reduced = DesignMatrix::intercept_only(12).unwrap();
    let builder = DeseqBuilder::new()
        .size_factors(vec![1.; 12])
        .cooks_cutoff_threshold(1.);
    let options = CooksReplacementOptions {
        which_samples: Some((0..12).map(|i| (4..8).contains(&i)).collect()),
        ..CooksReplacementOptions::new(1.)
    };
    let contrast = [0., 1., 0.];
    for test in [
        TestRequest::Wald,
        TestRequest::Lrt {
            reduced: DesignInput::Matrix(&reduced),
        },
    ] {
        let (fit, fresh, plan) = run_replacement(
            builder.run(
                &Analysis::new(&counts, &design)
                    .fixed_dispersion(&[0.1, 0.1])
                    .test(test)
                    .result(ResultColumn::Numeric(&contrast))
                    .cooks_replacement(&options)
                    .log_probabilities(true),
            ),
        )
        .unwrap()
        .into_merged_fit()
        .unwrap();
        assert!(!plan.requires_refit());
        assert_eq!(plan.new_all_zero_rows, [1]);
        // DESeq2 1.54.0 keeps the original maximum when no genes require a
        // refit and assigns p = 1 to new zeros after applying the cutoff.
        let row = &fresh.rows[1];
        assert!(row.max_cooks.unwrap() > 1.);
        assert_eq!(row.cooks_outlier, Some(false));
        assert_eq!(row.pvalue, Some(1.));
        assert_eq!(row.padj, None);
        let logs = fresh.log_probabilities.as_ref().unwrap();
        assert_eq!(logs.log_pvalue[1], Some(0.));
        assert_eq!(logs.log_padj[1], None);
        let request = ResultRequest::new(
            ResultsContrast::Numeric(contrast.to_vec()),
            WaldTestOptions::default(),
            CooksCutoff::Threshold(1.),
            IndependentFilteringOptions::default(),
        )
        .unwrap();
        let later = fit
            .results_for_request_with_replacement(&counts, &request, None, &plan)
            .unwrap();
        assert_eq!(later.rows, fresh.rows);
    }
}
