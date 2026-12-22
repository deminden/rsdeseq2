use super::*;
use crate::support::assert_ambiguous_name;
use rsdeseq2::errors::{FactorLevelRole, NameScope};

#[test]
fn contrast_all_zero_numeric_matches_deseq2_expanded_shape() {
    let counts = CountMatrix::from_row_major_u32(
        3,
        6,
        vec![
            0, 0, 0, 0, 50, 60, //
            10, 12, 0, 0, 50, 60, //
            0, 0, 0, 0, 0, 0,
        ],
    )
    .unwrap();
    let design = DesignMatrix::from_row_major(
        6,
        3,
        vec![
            1.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            0.0, 1.0, 0.0, //
            0.0, 1.0, 0.0, //
            0.0, 0.0, 1.0, //
            0.0, 0.0, 1.0,
        ],
        Some(vec![
            "conditionA".into(),
            "conditionB".into(),
            "conditionC".into(),
        ]),
    )
    .unwrap();

    assert_eq!(
        contrast_all_zero_numeric(&counts, &design, &[-1.0, 1.0, 0.0]).unwrap(),
        vec![true, false, true]
    );
    assert_eq!(
        contrast_all_zero_numeric(&counts, &design, &[0.0, 1.0, 0.0]).unwrap(),
        vec![false, false, false]
    );
}

#[test]
fn contrast_all_zero_numeric_validates_inputs() {
    let counts = CountMatrix::from_row_major_u32(1, 2, vec![0, 0]).unwrap();
    let design = DesignMatrix::from_row_major(2, 2, vec![1.0, 0.0, 0.0, 1.0], None).unwrap();
    let wrong_sample_design = DesignMatrix::from_row_major(1, 2, vec![1.0, 0.0], None).unwrap();

    assert!(contrast_all_zero_numeric(&counts, &design, &[1.0]).is_err());
    assert!(contrast_all_zero_numeric(&counts, &design, &[0.0, 0.0]).is_err());
    assert!(contrast_all_zero_numeric(&counts, &design, &[1.0, f64::NAN]).is_err());
    assert!(contrast_all_zero_numeric(&counts, &wrong_sample_design, &[1.0, -1.0]).is_err());
}

#[test]
fn contrast_all_zero_numeric_rejects_overflowed_design_score() {
    let counts = CountMatrix::from_row_major_u32(1, 1, vec![0]).unwrap();
    let design = DesignMatrix::from_row_major(1, 2, vec![f64::MAX, f64::MAX], None).unwrap();

    let err = contrast_all_zero_numeric(&counts, &design, &[1.0, -1.0]).unwrap_err();

    assert_eq!(err.kind(), rsdeseq2::errors::ErrorKind::Numeric);
    std::assert_matches!(
        err,
        DeseqError::NonFiniteValue { context, index: Some(0), value: f64::INFINITY }
            if context == "contrastAllZero design score"
    );
}

#[test]
fn contrast_all_zero_numeric_keeps_large_cancelling_design_score_finite() {
    let counts = CountMatrix::from_row_major_u32(1, 1, vec![0]).unwrap();
    let design = DesignMatrix::from_row_major(1, 2, vec![f64::MAX, -f64::MAX], None).unwrap();

    let flags = contrast_all_zero_numeric(&counts, &design, &[1.0, -1.0]).unwrap();

    assert_eq!(flags, vec![true]);
}

#[test]
fn contrast_all_zero_factor_levels_matches_deseq2_character_shape() {
    let counts = CountMatrix::from_row_major_u32(
        4,
        6,
        vec![
            0, 0, 0, 0, 50, 60, //
            10, 12, 0, 0, 50, 60, //
            0, 0, 0, 0, 0, 0, //
            0, 0, 0, 4, 50, 60,
        ],
    )
    .unwrap();
    let levels = vec!["A", "A", "B", "B", "C", "C"];

    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "B", "A").unwrap(),
        vec![true, false, true, false]
    );
    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "C", "A").unwrap(),
        vec![false, false, true, false]
    );
}

#[test]
fn contrast_all_zero_factor_levels_resolves_cleaned_level_aliases() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        4,
        vec![
            0, 0, 5, 6, //
            0, 3, 0, 0,
        ],
    )
    .unwrap();
    let levels = vec!["A cell", "A cell", "B-cell", "B-cell"];

    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "B.cell", "A.cell").unwrap(),
        vec![false, false]
    );
    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "B-cell", "A.cell").unwrap(),
        vec![false, false]
    );

    let same_level = contrast_all_zero_factor_levels(&counts, &levels, "A.cell", "A cell")
        .unwrap_err()
        .to_string();
    assert!(same_level.contains("resolve to the same level"));
}

#[test]
fn contrast_all_zero_factor_levels_rejects_ambiguous_cleaned_level_aliases() {
    let counts = CountMatrix::from_row_major_u32(1, 4, vec![0, 0, 0, 0]).unwrap();
    let levels = vec!["A cell", "A-cell", "B", "B"];

    assert_ambiguous_name(
        contrast_all_zero_factor_levels(&counts, &levels, "A.cell", "B").unwrap_err(),
        ErrorKind::Options,
        NameScope::FactorLevel {
            factor: None,
            role: FactorLevelRole::Numerator,
        },
        "A.cell",
        &["A cell", "A-cell"],
    );
}

#[test]
fn original_zero_zero_d_vs_b_contrast_shape_is_preserved() {
    let counts = CountMatrix::from_row_major_u32(
        2,
        8,
        vec![
            100, 110, 0, 0, 100, 110, 0, 0, //
            0, 0, 0, 0, 0, 0, 0, 0,
        ],
    )
    .unwrap();
    let levels = vec!["A", "A", "B", "B", "C", "C", "D", "D"];
    let design = DesignMatrix::from_row_major(
        8,
        4,
        vec![
            1.0, 0.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, 0.0, //
            1.0, 1.0, 0.0, 0.0, //
            1.0, 0.0, 1.0, 0.0, //
            1.0, 0.0, 1.0, 0.0, //
            1.0, 0.0, 0.0, 1.0, //
            1.0, 0.0, 0.0, 1.0,
        ],
        Some(vec![
            "Intercept".into(),
            "condition_B_vs_A".into(),
            "condition_C_vs_A".into(),
            "condition_D_vs_A".into(),
        ]),
    )
    .unwrap();

    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "D", "B").unwrap(),
        vec![true, true]
    );
    assert_eq!(
        contrast_all_zero_numeric(&counts, &design, &[0.0, -1.0, 0.0, 1.0]).unwrap(),
        vec![true, true]
    );
    assert_eq!(
        resolve_contrast(
            &design,
            &ContrastSpec::list(
                vec!["condition_D_vs_A".into()],
                vec!["condition_B_vs_A".into()],
            )
        )
        .unwrap(),
        vec![0.0, -1.0, 0.0, 1.0]
    );
    assert_eq!(
        contrast_all_zero_factor_levels(&counts, &levels, "D", "A").unwrap(),
        vec![false, true]
    );
    assert_eq!(
        contrast_all_zero_numeric(&counts, &design, &[0.0, 0.0, 0.0, 1.0]).unwrap(),
        vec![false, false]
    );
}

#[test]
fn contrast_all_zero_factor_levels_validates_inputs() {
    let counts = CountMatrix::from_row_major_u32(1, 2, vec![0, 0]).unwrap();
    assert!(contrast_all_zero_factor_levels(&counts, &["A"], "B", "A").is_err());
    assert!(contrast_all_zero_factor_levels(&counts, &["A", "B"], "A", "A").is_err());
    assert!(contrast_all_zero_factor_levels(&counts, &["A", "B"], "", "A").is_err());
    assert!(contrast_all_zero_factor_levels(&counts, &["A", "A"], "B", "A").is_err());
    assert!(contrast_all_zero_factor_levels(&counts, &["B", "B"], "B", "A").is_err());
}

#[test]
fn replacement_contrast_all_zero_uses_the_original_sample_counts() {
    use crate::support::run::run_replacement;

    // In the first gene, only the outlier represents groups B and C. The
    // refit uses zeros for those groups, but DESeq2 restores the original
    // counts before testing if a contrast is all zero. In the second gene
    // both groups were already zero. Unequal size factors distinguish them.
    let counts = CountMatrix::from_row_major_u32(
        2,
        12,
        vec![
            11, 0, 0, 0, 10000, 0, 0, 0, 0, 0, 0, 0, // B outlier
            11, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, // B and C empty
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
        .size_factors(vec![1., 1., 1., 1., 2., 2., 2., 2., 1., 1., 1., 1.])
        .disable_cooks_cutoff();
    let options = CooksReplacementOptions {
        which_samples: Some((0..12).map(|i| (4..8).contains(&i)).collect()),
        ..CooksReplacementOptions::new(1.)
    };
    let contrast = [0., 1., -1.];
    let request = ResultRequest::new(
        ResultsContrast::Numeric(contrast.to_vec()),
        WaldTestOptions::default(),
        CooksCutoff::Disabled,
        IndependentFilteringOptions::default(),
    )
    .unwrap();
    // DESeq2 1.54.0, results(contrast=c(0,1,-1), cooksCutoff=FALSE)
    // after replaceOutliers() and a fixed-dispersion refit with replacement limited to B.
    for (test, expected) in [
        (TestRequest::Wald, [0.4987598150470392, 1.0]),
        (
            TestRequest::Lrt {
                reduced: DesignInput::Matrix(&reduced),
            },
            [2.3739680447890313e-6; 2],
        ),
    ] {
        let (fit, fresh, plan) = run_replacement(
            builder.run(
                &Analysis::new(&counts, &design)
                    .fixed_dispersion(&[0.1, 0.1])
                    .test(test)
                    .result(ResultColumn::Numeric(&contrast))
                    .cooks_replacement(&options),
            ),
        )
        .unwrap()
        .into_merged_fit()
        .unwrap();
        let later = fit
            .results_for_request_with_replacement(&counts, &request, None, &plan)
            .unwrap();
        assert_eq!(plan.replacement.replaced_counts.as_slice()[4], 0);
        assert!((fresh.rows[0].log2_fold_change.unwrap() + 0.9999989072824818).abs() < 1e-10);
        assert_eq!(fresh.rows[1].log2_fold_change, Some(0.));
        for (row, p) in fresh.rows.iter().zip(expected) {
            assert!((row.pvalue.unwrap() - p).abs() < 1e-10);
        }
        assert_eq!(fresh.rows, later.rows);
    }
}
