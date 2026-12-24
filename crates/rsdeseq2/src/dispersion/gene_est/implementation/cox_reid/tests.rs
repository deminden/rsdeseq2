use super::*;
use crate::test_allocations;
use rcompat_numeric::math::dense::matmul;

fn assert_same_crossproducts(left: CoxReidDesignMatrices, right: CoxReidDesignMatrices) {
    for (left, right) in [
        (left.xtwx, right.xtwx),
        (left.d_xtwx, right.d_xtwx),
        (left.d2_xtwx, right.d2_xtwx),
    ] {
        assert_eq!(left.shape(), right.shape());
        assert!(
            left.as_slice()
                .iter()
                .map(|x| x.to_bits())
                .eq(right.as_slice().iter().map(|x| x.to_bits()))
        );
    }
}

#[test]
fn prepared_crossproducts_match_checked_sample_order() {
    let design = DesignMatrix::from_row_major(
        5,
        3,
        vec![
            1., 0., -9., 1., 0.125, 3., 1., -42., 0., 0., 0., 0., 1., 0.001, -1.,
        ],
        None,
    )
    .unwrap();
    let mu = [1.25, 4.0e3, 0.125, 3., 9.];
    let prepared = prepare_cox_reid_products(&design).unwrap();
    for alpha in [5e-101, 1e-100, 0.25, 48.0] {
        let mut candidate = CoxReidDesignMatrices::default();
        cox_reid_prepared_design_matrices::<true, true>(
            &design,
            &mu,
            alpha,
            &prepared,
            0..mu.len(),
            &mut candidate,
        )
        .unwrap();
        let mut baseline = CoxReidDesignMatrices::default();
        cox_reid_design_matrices_impl::<true, true>(
            &design,
            &mu,
            alpha,
            None,
            0.0,
            CoxReidPreparation::default(),
            &mut baseline,
        )
        .unwrap();
        assert_same_crossproducts(baseline, candidate);
    }
}

#[test]
fn prepared_crossproduct_overflow_reports_the_first_failing_sample() {
    let invalid_means = [0.0_f64.next_up(), f64::NAN];
    let cases = [
        (
            [1e200, 1.0].as_slice(),
            invalid_means.as_slice(),
            "Cox-Reid weighted design product",
            0,
            f64::INFINITY,
        ),
        (
            [1e154, 1.0].as_slice(),
            [10.0, 1.0].as_slice(),
            "Cox-Reid weighted design xtwx",
            0,
            f64::INFINITY,
        ),
        (
            [1e154, 1e154, 1.0].as_slice(),
            [1.0, 1.0, 1.0].as_slice(),
            "Cox-Reid weighted design xtwx",
            1,
            f64::INFINITY,
        ),
        (
            [5e153, 1.0].as_slice(),
            [10.0, 1.0].as_slice(),
            "Cox-Reid weighted design derivative",
            0,
            f64::NEG_INFINITY,
        ),
        (
            [2e153, 1.0].as_slice(),
            [10.0, 1.0].as_slice(),
            "Cox-Reid weighted design second derivative",
            0,
            f64::INFINITY,
        ),
    ];
    for (column, mu, expected_context, expected_sample, expected_value) in cases {
        let design = DesignMatrix::from_row_major(column.len(), 1, column.to_vec(), None).unwrap();
        let prepared = prepare_cox_reid_products(&design).unwrap();
        let outcome = cox_reid_prepared_design_matrices::<true, true>(
            &design,
            mu,
            0.1,
            &prepared,
            0..mu.len(),
            &mut CoxReidDesignMatrices::default(),
        );
        assert!(matches!(
            outcome,
            Err(DeseqError::NonFiniteValue { context, index: Some(sample), value })
                if context == expected_context && sample == expected_sample && value == expected_value
        ));
    }
}

#[test]
fn curvature_traces_reuse_full_products_without_changing_their_bits() {
    let values = [5.0e8, -9.4, 0.0, -0.0, 3.42e-5, -1.2345e4];
    for order in [1, 4, 6, 8] {
        let matrices = [1, 2, 3].map(|stride| {
            DenseMatrix::try_from_fn(order, order, "Cox-Reid trace test", |i, j| {
                values[(i + stride * j) % values.len()]
            })
            .unwrap()
        });
        let [inverse, derivative, curvature] = &matrices;
        let (expected, before) = test_allocations::count(|| {
            let a = matmul(inverse, derivative).unwrap();
            let b = matmul(&a, inverse).unwrap();
            let c = matmul(&b, derivative).unwrap();
            [
                matrix_trace(&c, "Cox-Reid second trace product").unwrap(),
                matrix_trace(
                    &matmul(inverse, curvature).unwrap(),
                    "Cox-Reid trace product",
                )
                .unwrap(),
                matrix_trace(
                    &matmul(inverse, derivative).unwrap(),
                    "Cox-Reid trace product",
                )
                .unwrap(),
            ]
        });
        let (actual, after) = test_allocations::count(|| {
            let mut first = matmul(inverse, derivative).unwrap();
            curvature_traces(
                inverse,
                derivative,
                curvature,
                &mut first,
                &mut DenseMatrix::default(),
            )
            .unwrap()
        });
        let (second, curvature, first) = actual;
        assert_eq!(
            expected.map(f64::to_bits),
            [second, curvature, first].map(f64::to_bits)
        );
        assert_eq!((before, after), (5, 2));
    }
}

#[test]
fn cox_reid_derivatives_reuse_the_lu_factors_as_product_storage() {
    for order in [5, 6, 8, 9] {
        let mut factors = DenseMatrix::try_from_fn(order, order, "pivoted crossproduct", |i, j| {
            if i == (j + 1) % order {
                12.0 + j as f64
            } else {
                (i as f64 - j as f64) / 17.0
            }
        })
        .unwrap();
        let mut baseline = factors.clone();
        let mut baseline_curvature = factors.clone();
        let derivative = factors.clone();
        let curvature = factors.clone();
        let ((expected_product, expected_curvature), before) = test_allocations::count(|| {
            assert!(try_inverse_in_place(&mut baseline).unwrap());
            assert!(try_inverse_in_place(&mut baseline_curvature).unwrap());
            let mut first = matmul(&baseline_curvature, &derivative).unwrap();
            (
                matmul(&baseline, &derivative).unwrap(),
                curvature_traces(
                    &baseline_curvature,
                    &derivative,
                    &curvature,
                    &mut first,
                    &mut DenseMatrix::default(),
                )
                .unwrap(),
            )
        });
        let mut second_factors = factors.clone();
        let (actual_curvature, after) = test_allocations::count(|| {
            wide_inverse_product(&mut factors, &derivative, &mut DenseMatrix::default(), 0.1)
                .unwrap();
            let mut inverse = DenseMatrix::default();
            wide_inverse_product(&mut second_factors, &derivative, &mut inverse, 0.1).unwrap();
            curvature_traces(
                &inverse,
                &derivative,
                &curvature,
                &mut second_factors,
                &mut DenseMatrix::default(),
            )
            .unwrap()
        });
        assert!(
            expected_product
                .as_slice()
                .iter()
                .map(|x| x.to_bits())
                .eq(factors.as_slice().iter().map(|x| x.to_bits()))
        );
        assert_eq!(
            [
                expected_curvature.0,
                expected_curvature.1,
                expected_curvature.2
            ]
            .map(f64::to_bits),
            [actual_curvature.0, actual_curvature.1, actual_curvature.2].map(f64::to_bits)
        );
        assert_eq!((before, after), (7, 3));
    }

    let mut singular = DenseMatrix::zeros(5, 5).unwrap();
    let derivative = DenseMatrix::identity(5).unwrap();
    assert!(matches!(
        wide_inverse_product(&mut singular, &derivative, &mut DenseMatrix::default(), 0.1),
        Err(DeseqError::InvalidCalculation { message, .. })
            if message.contains("crossproduct is singular at dispersion 1e-1")
    ));
}

#[test]
fn cox_reid_objective_reuses_crossproduct_storage_for_lu() {
    let mut crossproduct = DenseMatrix::from_row_major(
        4,
        4,
        &[
            5.0, 0.1, 0.0, 0.7, 0.1, 3.0, 1.2, 0.3, 0.0, 1.2, 3.4, 0.9, 0.7, 0.3, 0.9, 3.7,
        ],
    )
    .unwrap();
    let (baseline, before) =
        test_allocations::count(|| rcompat_numeric::math::dense::determinant(&crossproduct));
    let (candidate, after) = test_allocations::count(|| determinant_in_place(&mut crossproduct));
    assert_eq!(baseline.unwrap().to_bits(), candidate.unwrap().to_bits());
    assert_eq!((before, after), (2, 0));
}

#[test]
fn weighted_search_reuses_its_selection_and_preserves_each_matrix() {
    let design = DesignMatrix::from_row_major(
        5,
        3,
        vec![1., 0., 0., 1., 1., 0., 1., 1., 0., 1., 0., 1., 1., 0., 1.],
        None,
    )
    .unwrap();
    let weights = [1., 0.6, 0.4, 0.25, 0.];
    let options = GeneWiseDispersionOptions {
        use_cox_reid: true,
        weight_threshold: 0.25,
        ..Default::default()
    };
    let input = DispersionFitInput::new(&[], &[], 0.125, options, weights.len())
        .design(&design)
        .weights(&weights);
    let mut scratch = CoxReidSubset::default();
    let subset = prepare_weighted_cox_reid_subset(input, &mut scratch).unwrap();
    let prepared = CoxReidPreparation {
        subset: Some(subset),
        ..Default::default()
    };
    assert!(subset.samples.iter().eq([0, 1, 2]));
    assert_eq!(subset.columns, [0, 1]);

    let assemble = |alpha, preparation| {
        crossproducts_for_test(
            &design,
            &[0.5, 1.25, 23., 957., 3.],
            alpha,
            Some(&weights),
            options.weight_threshold,
            preparation,
        )
        .unwrap()
    };
    for alpha in [0.125, 3.5] {
        let (baseline, before) =
            test_allocations::count(|| assemble(alpha, CoxReidPreparation::default()));
        let (candidate, after) = test_allocations::count(|| assemble(alpha, prepared));
        assert_eq!((before, after), (6, 3));
        assert_same_crossproducts(baseline, candidate);
    }
}

#[test]
fn weighted_full_columns_use_the_shared_design_products() {
    let design = DesignMatrix::from_row_major(
        5,
        2,
        vec![1., 0., 1., 0.125, 1., -42., 0., 0., 1., 1.],
        None,
    )
    .unwrap();
    let weights = [1., 0.26, 0.25, 0., 0.8];
    let options = GeneWiseDispersionOptions {
        use_cox_reid: true,
        weight_threshold: 0.25,
        ..Default::default()
    };
    let input = DispersionFitInput::new(&[], &[], 0.125, options, weights.len())
        .design(&design)
        .weights(&weights);
    let mut first_scratch = CoxReidSubset::default();
    let mut second_scratch = CoxReidSubset::default();
    let first = prepare_weighted_cox_reid_subset(input, &mut first_scratch).unwrap();
    let (second, allocations) = test_allocations::count(|| {
        prepare_weighted_cox_reid_subset(input, &mut second_scratch).unwrap()
    });
    assert_eq!(allocations, 0);
    assert!(second.samples.iter().eq([0, 1, 4]));
    assert_eq!(second.columns.capacity(), 0);
    assert_eq!(second.active_columns.borrow().capacity(), 0);
    assert!(Arc::ptr_eq(
        first.products.as_ref().unwrap(),
        second.products.as_ref().unwrap(),
    ));

    let assemble = |preparation| {
        crossproducts_for_test(
            &design,
            &[0.5, 1.25, f64::NAN, f64::INFINITY, 3.],
            0.125,
            Some(&weights),
            options.weight_threshold,
            preparation,
        )
        .unwrap()
    };
    let baseline = assemble(CoxReidPreparation::default());
    let prepared = assemble(CoxReidPreparation {
        subset: Some(second),
        ..Default::default()
    });
    assert_same_crossproducts(baseline, prepared);
}

#[test]
fn weighted_sample_mask_and_vector_preserve_threshold_order() {
    let mut weights = [0.0; 65];
    weights[1] = 0.3;
    weights[7] = 0.25;
    weights[63] = 0.8;
    weights[64] = 1.0;
    let mut samples = CoxReidSamples::default();
    let ((), allocations) = test_allocations::count(|| samples.select(&weights[..64], 0.25));
    assert_eq!(allocations, 0);
    let mut mask = samples.iter();
    assert_eq!(mask.len(), 2);
    assert_eq!(mask.next(), Some(1));
    assert_eq!(mask.len(), 1);
    assert!(mask.eq([63]));

    samples.select(&weights, 0.25);
    let kept = samples.iter();
    assert_eq!(kept.len(), 3);
    assert!(kept.eq([1, 63, 64]));
}

#[test]
fn large_weighted_subset_reuses_buffers_across_different_genes() {
    let weights = [0.8; 65];
    let means = [10.0; 65];
    let mut dropped = weights;
    dropped[64] = 0.25;
    let mut changed = weights;
    changed[0] = 0.0;
    changed[64] = 0.0;
    let design = DesignMatrix::from_row_major(
        weights.len(),
        2,
        (0..weights.len())
            .flat_map(|sample| [1.0, f64::from(sample == 64)])
            .collect(),
        None,
    )
    .unwrap();
    let options = GeneWiseDispersionOptions {
        use_cox_reid: true,
        weight_threshold: 0.25,
        ..Default::default()
    };
    let input = DispersionFitInput::new(&[], &means, 0.125, options, weights.len()).design(&design);
    let mut scratch = CoxReidSubset::default();
    prepare_weighted_cox_reid_subset(input.weights(&weights), &mut scratch).unwrap();
    prepare_weighted_cox_reid_subset(input.weights(&dropped), &mut scratch).unwrap();

    for (row, keeps_all_columns) in [(&weights, true), (&changed, false), (&dropped, false)] {
        let cold_selection = || {
            let mut local = CoxReidSubset::default();
            prepare_weighted_cox_reid_subset(input.weights(row), &mut local).unwrap();
            local
        };
        let (_, before) = test_allocations::count(cold_selection);
        let (subset, after) = test_allocations::count(|| {
            prepare_weighted_cox_reid_subset(input.weights(row), &mut scratch).unwrap()
        });
        assert!(before >= if keeps_all_columns { 1 } else { 3 });
        assert_eq!(after, 0);
        assert_eq!(subset.products.is_some(), keeps_all_columns);
        assert!(subset.samples.iter().eq(retained_samples(row, 0.25)));
        let assemble = |preparation| {
            crossproducts_for_test(
                &design,
                &means,
                0.125,
                Some(row),
                options.weight_threshold,
                preparation,
            )
            .unwrap()
        };
        assert_same_crossproducts(
            assemble(CoxReidPreparation::default()),
            assemble(CoxReidPreparation {
                subset: Some(subset),
                ..Default::default()
            }),
        );
    }
}

fn crossproducts_for_test(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    prepared: CoxReidPreparation<'_>,
) -> Result<CoxReidDesignMatrices, DeseqError> {
    let mut matrices = CoxReidDesignMatrices::default();
    cox_reid_design_matrices_impl::<true, true>(
        design,
        mu,
        alpha,
        weights,
        weight_threshold,
        prepared,
        &mut matrices,
    )?;
    Ok(matrices)
}

#[test]
fn cox_reid_matrix_workspace_reuses_all_buffers_across_orders() {
    crate::numeric_profile();
    let means = [0.125, 8.0, 100.0, 17.0, 993.0, 43.125, 6.0, 0.25, 13.0];
    let dense = RefCell::new(CoxReidDenseWorkspace::default());
    for order in [6, 4, 5, 6] {
        let rows = (0..means.len())
            .flat_map(|sample| {
                (0..order).map(move |column| {
                    if sample % order == column {
                        1.0
                    } else {
                        (sample + column) as f64 / 80.0
                    }
                })
            })
            .collect();
        let design = DesignMatrix::from_row_major(means.len(), order, rows, None).unwrap();
        let products = prepare_cox_reid_products(&design).unwrap();
        let evaluate = |log_alpha, prepared| {
            let value = cox_reid_adjustment_weighted_with_threshold_prepared(
                &design, &means, log_alpha, None, 0.0, prepared,
            )?;
            let derivative = cox_reid_adjustment_derivative_weighted_with_threshold_prepared(
                &design, &means, log_alpha, None, 0.0, prepared,
            )?;
            let curvature = cox_reid_adjustment_second_derivative_weighted_with_threshold_prepared(
                &design, &means, log_alpha, None, 0.0, prepared,
            )?;
            Ok::<_, DeseqError>([value, derivative, curvature].map(f64::to_bits))
        };
        let fresh = CoxReidPreparation {
            products: Some(&products),
            ..Default::default()
        };
        let reused = CoxReidPreparation {
            dense: Some(&dense),
            ..fresh
        };
        dense.borrow_mut().clear();
        if dense.borrow().crossproducts.xtwx.is_empty() {
            let (_, first) = test_allocations::count(|| evaluate(-0.75, reused).unwrap());
            assert!(first >= 5);
        }
        for log_alpha in [-0.75, 4.25] {
            let (expected, before) =
                test_allocations::count(|| evaluate(log_alpha, fresh).unwrap());
            let (actual, after) = test_allocations::count(|| evaluate(log_alpha, reused).unwrap());
            assert_eq!(actual, expected);
            // A workspace makes the design products for the first dispersion.
            assert!(after == 0 || log_alpha == -0.75);
            assert!(before >= after + 8);
        }
    }
}

/// With an identity design the crossproduct is diagonal, so the adjustment is
/// exactly `-0.5 * sum(ln(w_i))` with `w_i = 1 / (1 / mu_i + alpha)`.
fn identity_design(order: usize) -> DesignMatrix {
    let mut values = vec![0.0; order * order];
    for i in 0..order {
        values[i * order + i] = 1.0;
    }
    DesignMatrix::from_row_major(order, order, values, None).unwrap()
}

fn exact_identity_adjustment(mu: &[f64], alpha: f64) -> f64 {
    -0.5 * mu
        .iter()
        .map(|mu| (1.0 / (1.0 / mu + alpha)).ln())
        .sum::<f64>()
}

fn adjustment(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    determinant: CoxReidDeterminant,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_weighted_with_threshold_prepared(
        design,
        mu,
        alpha.ln(),
        None,
        0.0,
        CoxReidPreparation {
            determinant,
            ..Default::default()
        },
    )
}

#[test]
fn log_determinant_is_exact_when_the_determinant_leaves_the_range() {
    let design = identity_design(100);
    let mu = |scale: f64| {
        (0..100)
            .map(|i| scale * (1.0 + i as f64))
            .collect::<Vec<_>>()
    };
    // In range, overflow, underflow.
    for (mu, alpha, deseq2) in [
        (mu(0.1), 0.1, None),
        (mu(1.0e4), 1e-8, Some(f64::NEG_INFINITY)),
        (mu(1.0), 2.0e4, Some(f64::INFINITY)),
    ] {
        let expected = exact_identity_adjustment(&mu, alpha);
        let actual = adjustment(&design, &mu, alpha, CoxReidDeterminant::Logarithm).unwrap();
        assert!((actual - expected).abs() <= 1e-12 * expected.abs());
        let reproduced = adjustment(&design, &mu, alpha, CoxReidDeterminant::Deseq2).unwrap();
        assert_eq!(reproduced, deseq2.unwrap_or(actual));
    }
}

#[test]
fn log_determinant_keeps_precision_through_a_subnormal_partial_product() {
    // Working weights near 1e-4, then near 1e4: the product passes through the
    // subnormal range and returns to a normal number.
    let design = identity_design(100);
    let mu: Vec<f64> = (0..100)
        .map(|i| if i < 81 { 1.1e-4 } else { 1.3e4 })
        .collect();
    let alpha = 1e-8;
    let partial: f64 = mu[..81].iter().map(|mu| 1.0 / (1.0 / mu + alpha)).product();
    assert!(partial.is_subnormal());
    let expected = exact_identity_adjustment(&mu, alpha);
    let actual = adjustment(&design, &mu, alpha, CoxReidDeterminant::Logarithm).unwrap();
    assert!((actual - expected).abs() <= 1e-13 * expected.abs());
    let reproduced = adjustment(&design, &mu, alpha, CoxReidDeterminant::Deseq2).unwrap();
    assert!((reproduced - expected).abs() > 1e-10);
}

#[test]
fn unusable_crossproducts_are_errors_that_name_the_problem() {
    let message = |values: &[f64], order: usize, determinant| {
        let mut matrix = DenseMatrix::from_row_major(order, order, values).unwrap();
        ln_determinant_in_place(&mut matrix, 0.5, determinant)
            .unwrap_err()
            .to_string()
    };
    let diagonal = |entries: &[f64]| {
        let order = entries.len();
        let mut values = vec![0.0; order * order];
        for (i, entry) in entries.iter().enumerate() {
            values[i * order + i] = *entry;
        }
        values
    };
    for determinant in [CoxReidDeterminant::Logarithm, CoxReidDeterminant::Deseq2] {
        for order in [2, 5] {
            let mut entries = vec![1e200; order];
            entries[order - 1] = 0.0;
            let singular = message(&diagonal(&entries), order, determinant);
            assert!(singular.contains("crossproduct is singular at dispersion 5e-1"));
            entries[order - 1] = -1e200;
            let negative = message(&diagonal(&entries), order, determinant);
            assert!(negative.contains("is not positive definite"));
            entries[order - 1] = f64::NAN;
            let nan = message(&diagonal(&entries), order, determinant);
            assert!(nan.contains("is not finite"));
        }
    }
    let error = name_cox_reid_gene(crossproduct_error("singular", 0.5, 0.0), 7);
    assert!(error.to_string().ends_with("(gene row 7)"));
}

#[test]
fn closed_form_orders_also_leave_the_range() {
    let mut matrix = DenseMatrix::from_row_major(2, 2, &[1e200, 0.0, 0.0, 1e200]).unwrap();
    let value = ln_determinant_in_place(&mut matrix, 0.5, CoxReidDeterminant::Logarithm).unwrap();
    assert!((value - 400.0 * std::f64::consts::LN_10).abs() < 1e-12 * value);
}

#[test]
fn narrow_crossproducts_match_checked_sample_order() {
    let values = [1.0, 0.0, -9.0, 0.125, 3.0, -42.0, 1.0, 0.001];
    let mu = [1.25, 4.0e3, 0.125, 3.0, 9.0, 1e300];
    for columns in 1..=5 {
        let rows: Vec<f64> = (0..mu.len() * columns)
            .map(|i| values[(i * 5 + i / columns) % values.len()])
            .collect();
        let design = DesignMatrix::from_row_major(mu.len(), columns, rows, None).unwrap();
        let products = prepare_cox_reid_products(&design).unwrap();
        let prepared = CoxReidPreparation {
            products: Some(&products),
            ..CoxReidPreparation::default()
        };
        let mut workspace = CoxReidDenseWorkspace::default();
        for alpha in [1e-100, 0.25, 48.0, 1e10] {
            // The derivative follows a value at the same and at another dispersion.
            for (order, alpha) in [(0, alpha), (1, alpha), (1, alpha * 3.0)] {
                let mut expected = CoxReidDesignMatrices::default();
                let general = |out: &mut _, derivative| {
                    let plain = CoxReidPreparation::default();
                    if derivative {
                        cox_reid_design_matrices_impl::<true, true>(
                            &design, &mu, alpha, None, 0.0, plain, out,
                        )
                    } else {
                        cox_reid_design_matrices_impl::<false, false>(
                            &design, &mu, alpha, None, 0.0, plain, out,
                        )
                    }
                };
                general(&mut expected, order == 1).unwrap();
                if order == 1 {
                    workspace
                        .fill_crossproducts::<true, true>(&design, &mu, alpha, None, 0.0, prepared)
                        .unwrap();
                } else {
                    workspace
                        .fill_crossproducts::<false, false>(
                            &design, &mu, alpha, None, 0.0, prepared,
                        )
                        .unwrap();
                    workspace.crossproducts.d_xtwx = DenseMatrix::default();
                    workspace.crossproducts.d2_xtwx = DenseMatrix::default();
                }
                assert_same_crossproducts(expected, std::mem::take(&mut workspace.crossproducts));
            }
        }
        // An unusable mean is reported by the general path.
        let mut bad = mu;
        bad[2] = 0.0;
        workspace.clear();
        let error = workspace
            .fill_crossproducts::<false, false>(&design, &bad, 0.25, None, 0.0, prepared)
            .unwrap_err();
        assert!(matches!(
            error,
            DeseqError::NonFiniteValue { index: Some(2), .. }
        ));
    }
}
