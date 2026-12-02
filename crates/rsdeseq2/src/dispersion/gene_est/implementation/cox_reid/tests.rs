use super::*;
use crate::test_allocations;

fn assert_same_crossproducts(left: CoxReidDesignMatrices, right: CoxReidDesignMatrices) {
    for (left, right) in [
        (left.xtwx, right.xtwx),
        (left.d_xtwx.unwrap(), right.d_xtwx.unwrap()),
        (left.d2_xtwx.unwrap(), right.d2_xtwx.unwrap()),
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
        let candidate = cox_reid_prepared_design_matrices::<true, true>(
            &design,
            &mu,
            alpha,
            &prepared,
            0..mu.len(),
        )
        .unwrap();
        let baseline = cox_reid_design_matrices_impl::<true, true>(
            &design,
            &mu,
            alpha,
            None,
            0.0,
            CoxReidPreparation::default(),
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
            let first = matmul(inverse, derivative).unwrap();
            curvature_traces(inverse, derivative, curvature, first).unwrap()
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
        let factors = DenseMatrix::try_from_fn(order, order, "pivoted crossproduct", |i, j| {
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
            let first = matmul(&baseline_curvature, &derivative).unwrap();
            (
                matmul(&baseline, &derivative).unwrap(),
                curvature_traces(&baseline_curvature, &derivative, &curvature, first).unwrap(),
            )
        });
        let second_factors = factors.clone();
        let ((actual_product, actual_curvature), after) = test_allocations::count(|| {
            let (_, product) = wide_inverse_product(factors, &derivative, order).unwrap();
            let (inverse, first) =
                wide_inverse_product(second_factors, &derivative, order).unwrap();
            let curvature = curvature_traces(&inverse, &derivative, &curvature, first).unwrap();
            (product, curvature)
        });
        assert!(
            expected_product
                .as_slice()
                .iter()
                .map(|x| x.to_bits())
                .eq(actual_product.as_slice().iter().map(|x| x.to_bits()))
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

    let singular = DenseMatrix::zeros(5, 5).unwrap();
    let derivative = DenseMatrix::identity(5).unwrap();
    assert!(matches!(
        wide_inverse_product(singular, &derivative, 5),
        Err(DeseqError::InvalidDimensions { context, expected: 5, actual: 0 })
            if context == "Cox-Reid weighted design inverse"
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
        cox_reid_weighted_design_matrices_prepared(
            &design,
            &[0.5, 1.25, 23., 957., 3.],
            alpha,
            Some(&weights),
            options.weight_threshold,
            CoxReidMatrixOrder::SecondDerivative,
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
        cox_reid_weighted_design_matrices_prepared(
            &design,
            &[0.5, 1.25, f64::NAN, f64::INFINITY, 3.],
            0.125,
            Some(&weights),
            options.weight_threshold,
            CoxReidMatrixOrder::SecondDerivative,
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
            cox_reid_weighted_design_matrices_prepared(
                &design,
                &means,
                0.125,
                Some(row),
                options.weight_threshold,
                CoxReidMatrixOrder::SecondDerivative,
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
