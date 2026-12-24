//! Private numerical regression tests.
use super::*;
use crate::numeric::math::ProfileMath;
use approx::assert_relative_eq;
use rcompat_numeric::math::dense::{Lu, matmul, try_inverse_in_place};
use serde::Deserialize;

#[test]
fn rank_deficient_start_overwrites_reused_coefficients() {
    let counts = [2.0, 8.0];
    let factors = [2.0, 1.0];
    let x = DenseMatrix::from_element(2, 2, 1.0).unwrap();
    let with_intercept = DesignMatrix::from_row_major(
        2,
        2,
        vec![1.0; 4],
        Some(vec!["duplicate".to_string(), "Intercept".to_string()]),
    )
    .unwrap();
    let unnamed = DesignMatrix::from_row_major(2, 2, vec![1.0; 4], None).unwrap();
    let mut beta = vec![f64::NAN, f64::INFINITY];
    let mut response = vec![f64::NAN; 2];

    InitialBeta::for_design(&with_intercept, &x)
        .unwrap()
        .initialize(&counts, &factors, &mut response, &mut beta)
        .unwrap();
    assert_eq!(beta.as_slice(), &[0.0, 4.5_f64.ln_p()]);

    InitialBeta::for_design(&unnamed, &x)
        .unwrap()
        .initialize(&counts, &factors, &mut response, &mut beta)
        .unwrap();
    assert_eq!(beta.as_slice(), &[1.0, 1.0]);
}

#[test]
fn qr_triangle_keeps_lu_signed_zeros_and_subnormal_pivots() {
    let mut triangular = DenseMatrix::zeros(4, 4).unwrap();
    for first_pivot in [2.0, f64::from_bits(1), 0.0, 2.0] {
        let upper = DenseMatrix::from_row_major(
            4,
            4,
            &[
                first_pivot,
                -2.0,
                -0.0,
                -1.0,
                0.0,
                3.0,
                -0.0,
                -0.0,
                0.0,
                0.0,
                4.0,
                -0.0,
                0.0,
                0.0,
                0.0,
                5.0,
            ],
        )
        .unwrap();
        let diagonal = [first_pivot, 3.0, 4.0, 5.0];
        let mut response = vec![-0.0, -0.0, -6.0, 0.0];
        let mut expected = response.clone();
        let expected = Lu::new(upper.clone())
            .unwrap()
            .solve_in_place(&mut expected)
            .then_some(expected);
        let solved = solve_qr_triangle(&upper, &diagonal, &mut triangular, &mut response);

        assert_eq!(solved, expected.is_some());
        if let Some(expected) = expected {
            for (actual, reference) in response.iter().zip(expected.iter()) {
                assert_eq!(actual.to_bits(), reference.to_bits());
            }
        }
        if first_pivot.is_normal() {
            assert_eq!(triangular[(0, 2)].to_bits(), (-0.0_f64).to_bits());
            assert_eq!(triangular[(1, 2)].to_bits(), 0.0_f64.to_bits());
        }
    }
}

#[test]
fn reduced_outputs_match_inference_including_fallbacks() {
    let counts = CountMatrix::from_row_major_u32(
        3,
        6,
        vec![
            4, 7, 5, 11, 13, 9, 1, 0, 2, 90, 105, 87, 20, 15, 23, 6, 9, 5,
        ],
    )
    .unwrap();
    let design = DesignMatrix::from_row_major(
        6,
        2,
        vec![1., 0., 1., 0., 1., 0., 1., 1., 1., 1., 1., 1.],
        None,
    )
    .unwrap();
    let weights = RowMajorMatrix::from_row_major(
        3,
        6,
        vec![
            1., 0.4, 0.8, 1., 1., 0.9, 0.1, 1., 1., 1., 0.5, 1., 1., 1., 0.6, 1., 1., 1.,
        ],
    )
    .unwrap();
    for weights in [None, Some(&weights)] {
        for force_optim in [false, true] {
            let options = IrlsOptions {
                force_optim,
                ..IrlsOptions::default()
            };
            let full = fit_sf_irls_for_output(
                &counts,
                &design,
                &[0.8, 1., 1.2, 0.9, 1.1, 1.],
                &[0.1, 0.2, 0.3],
                weights,
                options.clone(),
                OutputRequirements::Inference,
            )
            .unwrap()
            .into_inference()
            .unwrap();
            assert!(full.beta_covariance.is_some());
            for requirements in [OutputRequirements::Means, OutputRequirements::Transform] {
                let transient = fit_sf_irls_for_output(
                    &counts,
                    &design,
                    &[0.8, 1., 1.2, 0.9, 1.1, 1.],
                    &[0.1, 0.2, 0.3],
                    weights,
                    options.clone(),
                    requirements,
                )
                .unwrap()
                .into_matrix()
                .unwrap();
                let expected = if requirements == OutputRequirements::Means {
                    &full.mu
                } else {
                    &full.beta
                };
                assert_eq!(
                    &transient, expected,
                    "{requirements:?}, force_optim={force_optim}"
                );
            }
        }
    }
}

#[test]
fn unretained_hat_keeps_the_overflow_check() {
    let design = DenseMatrix::from_row_major(1, 1, &[1e155]).unwrap();
    let inverse = DenseMatrix::from_row_major(1, 1, &[1e-160]).unwrap();
    let mut active = Vec::new();
    let mut validate = |weights: &[f64]| {
        validate_unretained_hat(
            &design,
            weights,
            &inverse,
            Some(1e155),
            Some(1e-160),
            &mut active,
        )
    };
    assert!(validate(&[1e160]).is_none());
    assert!(validate(&[1.0]).is_some());
}

#[test]
fn unretained_covariance_keeps_off_diagonal_overflow_check() {
    let covariance = DenseMatrix::from_row_major(2, 2, &[1.0, f64::MAX, 0.0, 2.0]).unwrap();
    let mut stored = [0.0; 4];
    for destination in [Some(stored.as_mut_slice()), None] {
        assert!(matches!(
            retain_covariance_on_log2_scale(&covariance, destination, 10, "covariance test"),
            Err(DeseqError::NonFiniteValue {index:Some(11), context, ..}) if context == "covariance test"
        ));
    }
}

#[test]
fn reusable_covariance_inverse_matches_a_fresh_inverse_after_singular_fits() {
    let mut scratch = CovarianceScratch::default();
    for p in [4, 5, 9] {
        let samples = p + 3;
        let design = DenseMatrix::try_from_fn(samples, p, "test", |row, col| {
            let spike = if row == col { 3.0 } else { 0.0 };
            let value = spike + ((row * 11 + col * 17) % 29) as f64 / 29.0 - 0.5;
            if col == 0 { value / 32.0 } else { value }
        })
        .unwrap();
        let ridge = (0..p)
            .map(|col| (col + 1) as f64 / 4096.0)
            .collect::<Vec<_>>();
        for pass in 0..2 {
            let weights = (0..samples)
                .map(|sample| 0.5 + (sample + pass) as f64 / 13.0)
                .collect::<Vec<_>>();
            let crossproduct = xtwx_without_ridge(&design, &weights).unwrap();
            let mut regularized = crossproduct.clone();
            for (col, value) in ridge.iter().copied().enumerate() {
                regularized[(col, col)] += value;
            }
            // Partial pivoting exchanges the first row.
            let first = regularized.column(0);
            assert!(first[1..].iter().any(|value| value.abs() > first[0].abs()));
            let mut inverse = regularized.clone();
            assert!(try_inverse_in_place(&mut inverse).unwrap());
            let expected = matmul(&matmul(&inverse, &crossproduct).unwrap(), &inverse).unwrap();
            let computed = covariance_and_hat_diagonal(
                &mut scratch,
                &design,
                &weights,
                &ridge,
                None,
                None,
                true,
            )
            .unwrap();
            let Some(FitCovariance::Full(actual)) = computed else {
                panic!("expected covariance for {p} coefficients");
            };
            for (index, (actual, expected)) in actual.iter().zip(expected.iter()).enumerate() {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "{p} columns, entry {index}"
                );
            }

            let singular = covariance_and_hat_diagonal(
                &mut scratch,
                &design,
                &vec![0.0; samples],
                &vec![0.0; p],
                None,
                None,
                true,
            )
            .unwrap();
            assert!(singular.is_none());
        }
    }
}

#[test]
fn unretained_covariance_checks_positive_diagonals_without_building_the_matrix() {
    let design = DenseMatrix::identity(8).unwrap();
    let mut scratch = CovarianceScratch::default();
    let fitted = covariance_and_hat_diagonal(
        &mut scratch,
        &design,
        &[1.0; 8],
        &[0.1; 8],
        None,
        Some(1.0),
        false,
    );
    assert!(matches!(
        fitted.unwrap(),
        Some(FitCovariance::PositiveDiagonal)
    ));

    let mut product = DenseMatrix::identity(2).unwrap();
    let mut inverse = DenseMatrix::identity(2).unwrap();
    product[(0, 1)] = -1.0;
    inverse[(1, 0)] = 1.0;
    assert!(!covariance_diagonal_is_positive(&product, &inverse, 1.0));

    product[(0, 1)] = f64::MAX;
    assert!(!covariance_diagonal_is_positive(&product, &inverse, 1.0));
}

#[test]
fn selected_glm_fits_match_compacted_rows_with_offsets_and_weights() {
    let first = [4, 7, 5, 11, 13, 9];
    let last = [1, 0, 2, 90, 105, 87];
    let counts = CountMatrix::from_row_major_u32(3, 6, [first, [0; 6], last].concat()).unwrap();
    let compact_counts = CountMatrix::from_row_major_u32(2, 6, [last, first].concat()).unwrap();
    let design = DesignMatrix::from_row_major(
        6,
        2,
        vec![1., 0., 1., 0., 1., 0., 1., 1., 1., 1., 1., 1.],
        None,
    )
    .unwrap();
    let factors = [0.8, 1.0, 1.2, 0.9, 1.1, 1.0];
    let other_factors = [1.2, 1.1, 0.8, 1.0, 1.0, 0.9];
    let weights_first = [1., 0.4, 0.8, 1., 1., 0.9];
    let weights_last = [0.1, 1., 1., 1., 0.5, 1.];
    let per_cell =
        RowMajorMatrix::from_row_major(3, 6, [factors, [f64::NAN; 6], other_factors].concat())
            .unwrap();
    let compact_factors =
        RowMajorMatrix::from_row_major(2, 6, [other_factors, factors].concat()).unwrap();
    let weights =
        RowMajorMatrix::from_row_major(3, 6, [weights_first, [f64::NAN; 6], weights_last].concat())
            .unwrap();
    let compact_weights =
        RowMajorMatrix::from_row_major(2, 6, [weights_last, weights_first].concat()).unwrap();
    let options = IrlsOptions {
        force_optim: true,
        ..IrlsOptions::default()
    };
    let all_zero = fit_selected_irls_means(
        GlmInput::new(&counts, Offsets::PerSample(&factors), &[0.1, 0.2, 0.3]),
        &design,
        options.clone(),
        &[1, 2],
    )
    .unwrap_err();
    std::assert_matches!(
        all_zero,
        DeseqError::AllZeroGene {
            gene: 0,
            source_gene: 1
        }
    );

    // Reverse the selected rows. The fit must return compact output in request
    // order while drawing every input field from the same source row.
    for (selected_offsets, compact_offsets) in [
        (Offsets::PerSample(&factors), Offsets::PerSample(&factors)),
        (
            Offsets::PerCell(&per_cell),
            Offsets::PerCell(&compact_factors),
        ),
    ] {
        let compact_input =
            GlmInput::new(&compact_counts, compact_offsets, &[0.3, 0.1]).weights(&compact_weights);
        let selected_input =
            GlmInput::new(&counts, selected_offsets, &[0.1, f64::NAN, 0.3]).weights(&weights);
        let genes = &[2, 0];
        let compact = fit_fixed_dispersion_glm(compact_input, &design, options.clone()).unwrap();
        let selected = fit_selected_irls(selected_input, &design, options.clone(), genes).unwrap();
        let means =
            fit_selected_irls_means(selected_input, &design, options.clone(), genes).unwrap();
        assert_eq!(means, compact.mu);

        let scales = [2.0, 0.5];
        let scaled_factors = RowMajorMatrix::from_row_major(
            genes.len(),
            counts.n_samples(),
            scales
                .iter()
                .enumerate()
                .flat_map(|(gene, &scale)| {
                    compact_offsets
                        .row(gene)
                        .unwrap()
                        .iter()
                        .map(move |factor| factor * scale)
                })
                .collect(),
        )
        .unwrap();
        let dense = fit_fixed_dispersion_glm(
            GlmInput {
                offsets: Offsets::PerCell(&scaled_factors),
                ..compact_input
            },
            &design,
            options.clone(),
        )
        .unwrap();
        let scaled = fit_irls_with_offset_scales(
            selected_input,
            &design,
            options.clone(),
            Some(genes),
            &scales,
            OutputRequirements::Transform,
        )
        .unwrap()
        .into_matrix()
        .unwrap();
        assert_eq!(scaled, dense.beta);

        let selected_intercept =
            crate::glm::beta::fit_intercept_only_glm_rows(selected_input, Some(genes)).unwrap();
        let compact_intercept = fit_intercept_only_glm(compact_input).unwrap();

        for (selected, compact) in [(selected, compact), (selected_intercept, compact_intercept)] {
            let matrix_bits = |matrix: &RowMajorMatrix<f64>| {
                matrix
                    .as_slice()
                    .iter()
                    .map(|x| x.to_bits())
                    .collect::<Vec<_>>()
            };
            for (actual, expected) in [
                (&selected.beta, &compact.beta),
                (&selected.beta_se, &compact.beta_se),
                (&selected.mu, &compact.mu),
                (&selected.hat_diagonal, &compact.hat_diagonal),
                (
                    selected.beta_covariance.as_ref().unwrap(),
                    compact.beta_covariance.as_ref().unwrap(),
                ),
            ] {
                assert_eq!(matrix_bits(actual), matrix_bits(expected));
            }
            assert_eq!(selected.log_like, compact.log_like);
            assert_eq!(selected.beta_iter, compact.beta_iter);
            assert_eq!(selected.beta_converged, compact.beta_converged);
        }
    }
}

#[test]
fn beta_objective_rebuilds_cached_values_for_each_row() {
    let x = DenseMatrix::from_row_major(2, 1, &[1.0, 1.0]).unwrap();
    let first = BetaOptimInput {
        x: &x,
        counts: &[4, 9],
        nf: &[1.0, 2.0],
        dispersion: 0.15,
        weights: None,
        ridge_lambda: &[0.001],
    };
    let second = BetaOptimInput {
        counts: &[16, 24],
        ..first
    };
    let beta = [2.0];
    let (first_value, first_gradient, _) =
        beta_log2_objective_gradient_hessian(&first, &beta).unwrap();
    let (second_value, second_gradient, _) =
        beta_log2_objective_gradient_hessian(&second, &beta).unwrap();
    assert_ne!(first_value, second_value);
    assert_ne!(first_gradient, second_gradient);

    let mut scratch = BetaObjectiveScratch::new(beta.len()).unwrap();
    {
        let mut row = scratch.for_row(first);
        assert_eq!(row.value(&beta).unwrap(), first_value);
        assert_eq!(row.gradient(&beta).unwrap(), first_gradient);
        assert_eq!(row.gradient(&[f64::INFINITY]).unwrap(), &[0.0]);
        assert_eq!(row.value(&beta).unwrap(), first_value);
        assert_eq!(row.gradient(&beta).unwrap(), first_gradient);
    }
    let mut row = scratch.for_row(second);
    assert_eq!(row.value(&beta).unwrap(), second_value);
    assert_eq!(row.gradient(&beta).unwrap(), second_gradient);
}

#[test]
fn log2_output_scaling_rejects_nonfinite_values() {
    assert!(matches!(
        checked_log2_scale(f64::MAX, 0, "test beta scale"),
        Err(DeseqError::NonFiniteValue { context, index, .. })
            if context == "test beta scale" && index == Some(0)
    ));
    assert!(matches!(
        checked_log2_covariance(f64::MAX, 1, "test covariance scale"),
        Err(DeseqError::NonFiniteValue { context, index, .. })
            if context == "test covariance scale" && index == Some(1)
    ));
}

#[test]
fn optim_start_reinitializes_a_beta_on_the_bounds() {
    let x = DenseMatrix::from_row_major(2, 2, &[1.0, 0.0, 0.0, 1.0]).unwrap();
    let counts = [1_u32, 2_u32];
    let nf = [1.0, 1.0];

    let start = optim_start_beta_log2(&[30.0, -30.0], &x, &counts, &nf, 30.0).unwrap();

    assert_relative_eq!(start[0], 1.1_f64.log2_p(), epsilon = 1e-14);
    assert_relative_eq!(start[1], 2.1_f64.log2_p(), epsilon = 1e-14);
    let interior = [29.5, -29.5];
    assert_eq!(
        optim_start_beta_log2(&interior, &x, &counts, &nf, 30.0).unwrap(),
        interior
    );
}

#[test]
fn optim_start_converts_backup_coefficients_to_log2() {
    let x = DenseMatrix::from_element(2, 1, 1.0).unwrap();
    let counts = [9, 9];
    let nf = [1.0, 1.0];
    let start = optim_start_beta_log2(&[f64::NAN], &x, &counts, &nf, 30.0).unwrap();

    assert_relative_eq!(start[0], 9.1_f64.log2_p(), epsilon = 1e-14);
}

#[test]
fn optim_fallback_control_matches_r_optim_lbfgsb_defaults() {
    let options = IrlsOptions::default();
    assert_eq!(options.max_beta_abs, 30.0);
    let control = optim_fallback_control(3, 100, 0.0);

    assert_eq!(control.maxit, 100);
    assert_eq!(control.factr, 1.0e7);
    assert_eq!(control.pgtol, 0.0);
    assert_eq!(control.lmm, 5);
    assert_eq!(control.fnscale, 1.0);
    assert_eq!(control.parscale, vec![1.0; 3]);
    assert_eq!(control.ndeps, vec![1.0e-3; 3]);
}

#[test]
fn r_optim_candidate_accepts_objective_gap_within_factr_band() {
    let analytic = 427.391043312651;
    let tolerance = 10.0 * 1.0e7 * f64::EPSILON * analytic;

    assert!(r_optim_candidate_within_analytic_tolerance(
        analytic + tolerance,
        analytic,
        1.0e7,
    ));
}

#[test]
fn r_optim_candidate_rejects_material_objective_gap() {
    let analytic = 45.11460017889003;
    let tolerance = 10.0 * 1.0e7 * f64::EPSILON * analytic;

    assert!(!r_optim_candidate_within_analytic_tolerance(
        analytic + 1.01 * tolerance,
        analytic,
        1.0e7,
    ));
    assert!(!r_optim_candidate_within_analytic_tolerance(
        f64::INFINITY,
        analytic,
        1.0e7,
    ));
}

#[test]
fn r_optim_candidate_disagreement_is_scaled_by_numeric_resolution() {
    let ndeps = [1.0e-3, 1.0e-3];
    let parscale = [1.0, 2.0];

    assert!(!r_optim_candidates_materially_disagree(
        &[1.0, 2.0],
        &[1.009, 2.019],
        &ndeps,
        &parscale,
    ));
    assert!(r_optim_candidates_materially_disagree(
        &[1.0, 2.0],
        &[1.010_001, 2.0],
        &ndeps,
        &parscale,
    ));
}

#[test]
fn beta_objective_uses_log2_mu_and_nb_kernel_without_gamma_constants() {
    let x = DenseMatrix::from_row_major(1, 1, &[1.0]).unwrap();
    let counts = [3_u32];
    let nf = [2.0];
    let ridge_lambda = [0.0];
    let input = BetaOptimInput {
        x: &x,
        counts: &counts,
        nf: &nf,
        dispersion: 0.5,
        weights: None,
        ridge_lambda: &ridge_lambda,
    };

    let (objective, gradient, hessian) =
        beta_log2_objective_gradient_hessian(&input, &[1.0]).unwrap();
    let size = 2.0_f64;
    let mu = 4.0_f64;
    let expected = (3.0 + size) * (size + mu).ln_p() - size * size.ln_p() - 3.0 * mu.ln_p();
    let expected_gradient = std::f64::consts::LN_2 * (mu - 3.0) / (1.0 + 0.5 * mu);
    let expected_hessian =
        std::f64::consts::LN_2.powi(2) * mu * (1.0 + 0.5 * 3.0) / (1.0 + 0.5 * mu).powi(2);

    assert_relative_eq!(objective, expected, epsilon = 1e-12);
    assert_relative_eq!(gradient[0], expected_gradient, epsilon = 1e-12);
    assert_relative_eq!(hessian[(0, 0)], expected_hessian, epsilon = 1e-12);
}

#[test]
fn beta_objective_converts_natural_log_ridge_to_log2_penalty() {
    let x = DenseMatrix::from_row_major(1, 1, &[0.0]).unwrap();
    let counts = [0_u32];
    let nf = [1.0];
    let natural_log_ridge = 2.5;
    let ridge_lambda = [natural_log_ridge];
    let input = BetaOptimInput {
        x: &x,
        counts: &counts,
        nf: &nf,
        dispersion: 0.5,
        weights: None,
        ridge_lambda: &ridge_lambda,
    };

    let beta = [3.0];
    let (objective, gradient, hessian) =
        beta_log2_objective_gradient_hessian(&input, &beta).unwrap();
    let base = beta_log2_nb_objective_term(0, 1.0, 0.5).unwrap();
    let ridge_log2 = natural_log_ridge * std::f64::consts::LN_2.powi(2);

    assert_relative_eq!(
        objective,
        base + 0.5 * ridge_log2 * beta[0] * beta[0],
        epsilon = 1e-12
    );
    assert_relative_eq!(gradient[0], ridge_log2 * beta[0], epsilon = 1e-12);
    assert_relative_eq!(hessian[(0, 0)], ridge_log2, epsilon = 1e-12);
}

#[test]
fn beta_numeric_gradient_uses_r_optim_bounded_difference() {
    let x = DenseMatrix::from_row_major(2, 1, &[1.0, 1.0]).unwrap();
    let counts = [1_u32, 8_u32];
    let nf = [1.0, 1.5];
    let ridge_lambda = [0.25];
    let input = BetaOptimInput {
        x: &x,
        counts: &counts,
        nf: &nf,
        dispersion: 0.3,
        weights: None,
        ridge_lambda: &ridge_lambda,
    };
    let beta = [30.0];
    let gradient = beta_log2_numeric_gradient(&input, &beta, -30.0, 30.0).unwrap();
    let forward_value = beta_log2_objective(&input, &[30.0]).unwrap();
    let backward_value = beta_log2_objective(&input, &[29.999]).unwrap();

    assert_relative_eq!(
        gradient[0],
        (forward_value - backward_value) / 0.001,
        epsilon = 1e-5
    );
}

#[test]
fn centered_beta_gradient_matches_high_precision_bounded_difference() {
    let x = DenseMatrix::from_row_major(3, 2, &[1.0, -0.5, 1.0, 1.25, 1.0, 0.0]).unwrap();
    let input = BetaOptimInput {
        x: &x,
        counts: &[5, 900, 4_000_000_000],
        nf: &[0.04, 1.5, 4.0],
        dispersion: 0.3,
        weights: Some(&[0.25, 0.8, 1.0]),
        ridge_lambda: &[0.25, 0.125],
    };
    let gradient =
        beta_log2_r_centered_gradient(&input, &[4.0, -0.75], -4.0, 4.0, &[1e-3; 2]).unwrap();

    // Independently evaluate both endpoint objectives with 80-digit decimal
    // arithmetic. The first stencil is one-sided. The high-count row has the
    // same loss at both endpoints of the second stencil.
    assert_relative_eq!(gradient[0], -137_302_192.856_035_1, max_relative = 3e-15);
    assert_relative_eq!(gradient[1], -129.004_900_349_682_5, max_relative = 3e-15);
}

#[test]
fn optim_fallback_replays_portable_objective_only_r_optim_gtex_cases() {
    let fixture: HardROptimFixture =
        serde_json::from_str(include_str!("fixtures/gtex_optim_reference.json")).unwrap();
    assert_eq!(fixture.contrasts.len(), 1);
    let contrast = &fixture.contrasts[0];
    assert_eq!(contrast.contrast, "GTEx_kidney_blocked");
    assert_eq!(contrast.cases.len(), 6);
    for case in &contrast.cases {
        assert_eq!(case.case_kind, "GTEx_sparse_effect_expression_extreme");
        assert_eq!(case.initial_par.len(), contrast.coefficients);
        assert_eq!(case.result.par.len(), contrast.coefficients);
        assert_eq!(case.lower, vec![-30.0; contrast.coefficients]);
        assert_eq!(case.upper, vec![30.0; contrast.coefficients]);
        assert_eq!(case.control.maxit, 100);
        assert_eq!(case.control.factr, 1.0e7);
        assert_eq!(case.control.pgtol, 0.0);
        assert_eq!(case.control.lmm, 5);
        assert_eq!(case.control.ndeps, vec![1.0e-3; contrast.coefficients]);

        let design_values = contrast
            .design
            .iter()
            .flat_map(|row| row.iter().copied())
            .collect::<Vec<_>>();
        let x =
            DenseMatrix::from_row_major(contrast.samples, contrast.coefficients, &design_values)
                .unwrap();
        let counts = case
            .counts
            .iter()
            .copied()
            .map(|value| {
                assert!(value.fract() == 0.0 && value >= 0.0 && value <= f64::from(u32::MAX));
                value as u32
            })
            .collect::<Vec<_>>();
        let ridge_lambda = vec![0.0; contrast.coefficients];
        let input = BetaOptimInput {
            x: &x,
            counts: &counts,
            nf: &contrast.size_factors,
            dispersion: case.dispersion,
            weights: None,
            ridge_lambda: &ridge_lambda,
        };

        let output = minimize_beta_log2_lbfgsb(
            input,
            &case.initial_par,
            case.lower[0],
            case.upper[0],
            case.control.maxit,
            case.control.pgtol,
            case.r_optim_compat,
        )
        .unwrap();

        assert!(output.converged, "{}", case.fixture);
        assert!(
            output.iterations.abs_diff(case.result.counts.gradient) <= 4,
            "{} optimizer count drift: actual={} expected={}",
            case.fixture,
            output.iterations,
            case.result.counts.gradient
        );
        assert_relative_eq!(output.value, case.result.value, epsilon = 5e-6);
        for (actual, expected) in output.parameters.iter().zip(case.result.par.iter()) {
            assert_relative_eq!(*actual, *expected, epsilon = 2e-3);
        }
    }
}

#[test]
fn bounded_beta_numeric_helpers_reject_nonfinite_accumulation() {
    assert_relative_eq!(
        projected_gradient_norm(&[0.0, 0.0], &[f64::MAX / 2.0, f64::MAX / 2.0], -30.0, 30.0)
            .unwrap(),
        f64::MAX / 2.0 * 2.0_f64.sqrt(),
        epsilon = 1e292
    );
    assert_eq!(
        projected_gradient_norm(&[0.0, 0.0], &[f64::MAX, f64::MAX], -30.0, 30.0),
        None
    );
    assert_eq!(checked::div(1.0, 0.0), None);
    assert_eq!(checked::div(f64::NAN, 1.0), None);
}

#[test]
fn irls_deviance_convergence_stat_rejects_nonfinite_arithmetic() {
    assert_eq!(irls_deviance_convergence_stat(f64::MAX, -f64::MAX), None);
    assert_eq!(irls_deviance_convergence_stat(f64::INFINITY, 1.0), None);
    assert_eq!(irls_deviance_convergence_stat(0.0, 0.0), Some(0.0));
}

#[test]
fn weighted_least_squares_helpers_reject_nonfinite_accumulation() {
    let x = DenseMatrix::from_row_major(1, 1, &[f64::MAX]).unwrap();
    let mut beta = vec![1.0; 1];
    assert!(
        !solve_weighted_least_squares(
            &mut LeastSquaresScratch::default(),
            &x,
            &[2.0],
            &[1.0],
            &[0.0],
            IrlsSolver::NormalEquations,
            &mut beta,
        )
        .unwrap()
    );
    assert_eq!(beta[0], 1.0);
    assert!(xtwx_without_ridge(&x, &[2.0]).is_none());

    let unit_x = DenseMatrix::from_row_major(1, 1, &[1.0]).unwrap();
    assert!(
        !solve_weighted_least_squares_qr(
            &mut QrScratch::default(),
            &unit_x,
            &[4.0],
            &[f64::MAX],
            &[0.0],
            &mut beta,
        )
        .unwrap()
    );
    assert_eq!(beta[0], 1.0);
}

#[test]
fn oversized_solver_workspace_errors_allow_retry() {
    // Zero rows allow an oversized coefficient count without allocating the input.
    let oversized = DenseMatrix::from_column_major(0, usize::MAX, Vec::new()).unwrap();
    let design = DenseMatrix::from_element(1, 1, 1.0).unwrap();
    let mut scratch = LeastSquaresScratch::default();
    let mut beta = vec![-3.0; 1];

    for (solver, allocation) in [
        (
            IrlsSolver::Qr,
            "IRLS QR augmented design allocation overflow",
        ),
        (
            IrlsSolver::NormalEquations,
            "IRLS normal equations crossproduct allocation overflow",
        ),
    ] {
        assert!(matches!(
            solve_weighted_least_squares(
                &mut scratch,
                &oversized,
                &[],
                &[],
                &[],
                solver,
                &mut beta
            ),
            Err(DeseqError::InvalidDimensions { context, actual: usize::MAX, .. })
                if context == allocation
        ));
        assert_eq!(beta[0], -3.0);
        assert!(
            solve_weighted_least_squares(
                &mut scratch,
                &design,
                &[1.0],
                &[-3.0],
                &[0.0],
                solver,
                &mut beta
            )
            .unwrap()
        );
        assert_eq!(beta[0], -3.0);
    }

    let mut scratch = CovarianceScratch::default();
    assert!(matches!(
        covariance_and_hat_diagonal(&mut scratch, &oversized, &[], &[], None, None, true),
        Err(DeseqError::InvalidDimensions { context, actual: usize::MAX, .. })
            if context == "IRLS covariance crossproduct allocation overflow"
    ));
    assert!(matches!(
        covariance_and_hat_diagonal(&mut scratch, &design, &[1.0], &[0.0], None, None, true)
            .unwrap(),
        Some(FitCovariance::Full(matrix)) if matrix[(0, 0)] == 1.0
    ));
}

#[test]
fn reusable_normal_equations_match_pivoted_lu_after_a_failed_solve() {
    let x = DenseMatrix::from_row_major(3, 2, &[1.0, 4.0, 1.0, 5.0, 1.0, 7.0]).unwrap();
    let mut scratch = LeastSquaresScratch::default();
    let mut beta = vec![0.0; 2];
    let crossproduct = DenseMatrix::from_row_major(2, 2, &[4.0, 21.0, 21.0, 115.0]).unwrap();
    let mut expected = vec![11.0, 61.0];
    assert!(Lu::new(crossproduct).unwrap().solve_in_place(&mut expected));

    for (weights, succeeds) in [
        ([1.0, 2.0, 1.0], true),
        ([0.0; 3], false),
        ([1.0, 2.0, 1.0], true),
    ] {
        assert_eq!(
            solve_weighted_least_squares(
                &mut scratch,
                &x,
                &weights,
                &[-0.0, 4.0, 3.0],
                &[0.0; 2],
                IrlsSolver::NormalEquations,
                &mut beta,
            )
            .unwrap(),
            succeeds
        );
        for (value, expected) in beta.iter().zip(expected.iter()) {
            assert_eq!(value.to_bits(), expected.to_bits());
        }
    }
}

#[test]
fn beta_objective_returns_penalty_for_nonfinite_accumulation() {
    let x = DenseMatrix::from_row_major(1, 1, &[f64::MAX]).unwrap();
    let counts = [1_u32];
    let nf = [1.0];
    let ridge_lambda = [0.0];
    let input = BetaOptimInput {
        x: &x,
        counts: &counts,
        nf: &nf,
        dispersion: 0.2,
        weights: None,
        ridge_lambda: &ridge_lambda,
    };

    let (objective, gradient, hessian) =
        beta_log2_objective_gradient_hessian(&input, &[20.0]).unwrap();

    assert_eq!(objective, 1.0e300);
    assert_eq!(gradient, vec![0.0]);
    assert_relative_eq!(hessian[(0, 0)], 1.0, epsilon = 1e-12);
}

#[test]
fn beta_objective_returns_penalty_for_overflowed_ridge_term() {
    let x = DenseMatrix::from_row_major(1, 1, &[1.0]).unwrap();
    let counts = [1_u32];
    let nf = [1.0];
    let ridge_lambda = [f64::MAX];
    let input = BetaOptimInput {
        x: &x,
        counts: &counts,
        nf: &nf,
        dispersion: 0.2,
        weights: None,
        ridge_lambda: &ridge_lambda,
    };

    let (objective, gradient, hessian) =
        beta_log2_objective_gradient_hessian(&input, &[20.0]).unwrap();

    assert_eq!(objective, 1.0e300);
    assert_eq!(gradient, vec![0.0]);
    assert_relative_eq!(hessian[(0, 0)], 1.0, epsilon = 1e-12);
}

#[test]
fn shared_fitted_means_preserve_pair_identity_and_bits() {
    let rows = [1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, -0.0, 1.0, 0.0];
    let design = DesignMatrix::from_row_major(5, 2, rows.to_vec(), None).unwrap();
    let x = DenseMatrix::from_row_major(5, 2, &rows).unwrap();
    let factors = [1.0, 1.0, 2.0, 1.0, 1.0];
    let log_factors = factors.map(f64::ln_p);
    let groups = shared_mean_rows(&design, &factors).unwrap();
    assert_eq!(groups, [0, 1, 2, 3, 0]);
    assert!(shared_mean_rows(&design, &[1.0, 2.0, 3.0, 4.0, 5.0]).is_none());

    let predictors = SharedPredictors::new(&design).unwrap();
    let mut scratch = Vec::new();
    let mut ordinary = Vec::new();
    let mut shared = Vec::new();
    let beta = [-1.0, 2.0];
    for floor in [None, Some(0.5)] {
        let fit = |share: SharedMeans<'_>, output: &mut Vec<f64>| {
            fitted_mu_into(
                &x,
                &beta,
                &factors,
                floor,
                Some(&log_factors),
                share,
                output,
            )
            .unwrap();
        };
        fit(SharedMeans::default(), &mut ordinary);
        for (rows, predictors) in [
            (Some(groups.as_slice()), None),
            (None, Some(Predictors::Repeated(&predictors, &mut scratch))),
        ] {
            fit(SharedMeans { rows, predictors }, &mut shared);
            assert!(
                shared
                    .iter()
                    .zip(&ordinary)
                    .all(|(left, right)| left.to_bits() == right.to_bits())
            );
        }
    }
    // An unusable predictor is reported for its sample, as without sharing.
    let fails = |share: SharedMeans<'_>| {
        let beta = [f64::MAX, f64::MAX];
        fitted_mu_into(&x, &beta, &factors, None, None, share, &mut Vec::new())
            .unwrap_err()
            .to_string()
    };
    let expected = fails(SharedMeans::default());
    let predictors = Some(Predictors::Repeated(&predictors, &mut scratch));
    assert_eq!(
        fails(SharedMeans {
            rows: None,
            predictors
        }),
        expected
    );
}

#[test]
fn fitted_mu_rejects_overflowed_linear_predictor() {
    let x = DenseMatrix::from_row_major(1, 1, &[f64::MAX]).unwrap();
    let beta = vec![2.0];
    let nf = [1.0];

    let err = fitted_mu(&x, &beta, &nf, 0.5).unwrap_err();

    match err {
        DeseqError::NonFiniteValue { context, index, .. } => {
            assert_eq!(context, "IRLS linear predictor");
            assert_eq!(index, Some(0));
        }
        other => panic!("unexpected error: {other:?}"),
    }
}

#[test]
fn fitted_mu_saturates_overflowed_exponential_mean() {
    let x = DenseMatrix::from_row_major(1, 1, &[1000.0]).unwrap();
    let beta = vec![1.0];
    let nf = [1.0];

    let mu = fitted_mu(&x, &beta, &nf, 0.5).unwrap();

    assert_eq!(mu, vec![f64::MAX]);
}

#[test]
fn fitted_mu_avoids_intermediate_exponential_overflow_with_small_factor() {
    let x = DenseMatrix::from_row_major(1, 1, &[1000.0]).unwrap();
    let beta = vec![1.0];
    let nf = [f64::MIN_POSITIVE];

    let mu = fitted_mu(&x, &beta, &nf, 0.5).unwrap();

    assert!(mu[0].is_finite());
    assert!(mu[0] > 1.0e126);
}

#[test]
fn fitted_mu_saturates_final_overflowed_mean_with_small_factor() {
    let x = DenseMatrix::from_row_major(1, 1, &[2000.0]).unwrap();
    let beta = vec![1.0];
    let nf = [f64::MIN_POSITIVE];

    let mu = fitted_mu(&x, &beta, &nf, 0.5).unwrap();

    assert_eq!(mu, vec![f64::MAX]);
}

#[test]
fn fitted_mu_log2_rejects_overflowed_linear_predictor() {
    let x = DenseMatrix::from_row_major(1, 1, &[f64::MAX]).unwrap();
    let nf = [1.0];

    let err = fitted_mu_log2_unfloored(&x, &[2.0], &nf).unwrap_err();

    match err {
        DeseqError::NonFiniteValue { context, index, .. } => {
            assert_eq!(context, "optim fallback linear predictor");
            assert_eq!(index, Some(0));
        }
        other => panic!("unexpected error: {other:?}"),
    }
}

#[test]
fn converged_fallback_uses_information_at_the_smooth_means() {
    let counts = CountMatrix::from_row_major_u32(1, 6, vec![0, 0, 0, 0, 1, 0]).unwrap();
    let design = DesignMatrix::from_row_major(
        6,
        2,
        vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        None,
    )
    .unwrap();
    let fit = fit_fixed_dispersion_glm(
        GlmInput::new(&counts, Offsets::PerSample(&[1.0; 6]), &[61.0]),
        &design,
        IrlsOptions {
            precision: Precision::Converged,
            ..Default::default()
        },
    )
    .unwrap();

    // Independent 80-digit penalized likelihood and sandwich covariance.
    assert!(fit.beta_optim_iter[0].is_finite());
    assert_relative_eq!(
        fit.beta.row(0).unwrap()[1],
        14.469_012_828_826_188,
        max_relative = 1e-12
    );
    assert_relative_eq!(
        fit.beta_se.row(0).unwrap()[1],
        198.722_386_571_554_33,
        max_relative = 1e-12
    );
}

#[test]
fn working_weights_reject_nonfinite_arithmetic() {
    assert_eq!(working_weights(&[f64::MAX], 2.0, None).unwrap(), vec![0.5]);

    let err = working_weights(&[f64::MAX], f64::MIN_POSITIVE, Some(&[10.0])).unwrap_err();
    assert!(matches!(
        err,
        DeseqError::NonFiniteValue { context, index, .. }
            if context == "IRLS weighted working weight" && index == Some(0)
    ));
}

#[test]
fn converged_fallback_corrects_weak_coefficient_directions() {
    #[derive(Deserialize)]
    struct Fixture {
        offsets: Vec<u64>,
        group: Vec<u32>,
        cases: Vec<Case>,
    }
    #[derive(Deserialize)]
    struct Case {
        gene: String,
        counts: Vec<u32>,
        dispersion: u64,
        coefficients: [f64; 2],
        standard_errors: [f64; 2],
        log_pvalue: f64,
    }
    // Exact binary64 inputs and rounded results from the 96-digit GLM oracle.
    let fixture: Fixture =
        serde_json::from_str(include_str!("fixtures/converged_weak_directions.json")).unwrap();
    let offsets = fixture
        .offsets
        .into_iter()
        .map(f64::from_bits)
        .collect::<Vec<_>>();
    let design = DesignMatrix::from_row_major(
        offsets.len(),
        2,
        fixture
            .group
            .into_iter()
            .flat_map(|group| [1.0, f64::from(group)])
            .collect(),
        None,
    )
    .unwrap();
    for case in fixture.cases {
        let counts = CountMatrix::from_row_major_u32(1, offsets.len(), case.counts).unwrap();
        let dispersions = [f64::from_bits(case.dispersion)];
        let fit = fit_fixed_dispersion_glm(
            GlmInput::new(&counts, Offsets::PerSample(&offsets), &dispersions),
            &design,
            IrlsOptions {
                precision: Precision::Converged,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            fit.beta_optim_iter[0].is_finite() && fit.beta_converged[0],
            "{}",
            case.gene
        );
        let beta = fit.beta.row(0).unwrap();
        let se = fit.beta_se.row(0).unwrap();
        for (actual, expected) in [(beta, case.coefficients), (se, case.standard_errors)] {
            for (&actual, expected) in actual.iter().zip(expected) {
                assert_relative_eq!(actual, expected, max_relative = 1e-12);
            }
        }
        let log_pvalue = rcompat_numeric::probability::normal_log_two_sided_tail(beta[1] / se[1]);
        assert_relative_eq!(log_pvalue, case.log_pvalue, max_relative = 1e-12);
    }
}

#[test]
fn working_response_avoids_normalized_mean_overflow() {
    let z = working_response(&[f64::MAX], &[f64::MIN_POSITIVE], &[1.0]).unwrap();

    assert!(z[0].is_finite());
    assert!(z[0] > 1400.0);
}

#[test]
fn working_response_rejects_nonfinite_arithmetic() {
    let err = working_response(&[f64::MIN_POSITIVE], &[1.0], &[f64::MAX]).unwrap_err();
    assert!(matches!(
        err,
        DeseqError::NonFiniteValue { context, index, .. }
            if context == "IRLS working response scaled residual" && index == Some(0)
    ));
}

#[derive(Debug, Deserialize)]
struct HardROptimFixture {
    contrasts: Vec<HardROptimContrast>,
}

#[derive(Debug, Deserialize)]
struct HardROptimContrast {
    contrast: String,
    samples: usize,
    coefficients: usize,
    design: Vec<Vec<f64>>,
    size_factors: Vec<f64>,
    cases: Vec<HardROptimCase>,
}

#[derive(Debug, Deserialize)]
struct HardROptimCase {
    r_optim_compat: bool,
    fixture: String,
    case_kind: String,
    dispersion: f64,
    counts: Vec<f64>,
    initial_par: Vec<f64>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    control: HardROptimControl,
    result: HardROptimResult,
}

#[derive(Debug, Deserialize)]
struct HardROptimControl {
    maxit: usize,
    ndeps: Vec<f64>,
    factr: f64,
    pgtol: f64,
    lmm: usize,
}

#[derive(Debug, Deserialize)]
struct HardROptimResult {
    par: Vec<f64>,
    value: f64,
    counts: HardROptimCounts,
}

#[derive(Debug, Deserialize)]
struct HardROptimCounts {
    gradient: usize,
}

/// The gradient evaluated one sample and one full linear predictor at a time.
fn sample_by_sample_centered_gradient(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    lower: f64,
    upper: f64,
    ndeps: &[f64],
) -> Result<Vec<f64>, DeseqError> {
    let ln2 = std::f64::consts::LN_2;
    let size = input.dispersion.recip();
    let mut candidate = beta.to_vec();
    let mut gradient = try_filled_vec(beta.len(), 0.0, "IRLS refit centered gradient")?;
    for (col, value) in gradient.iter_mut().enumerate() {
        let forward_step = ndeps[col].min(upper - beta[col]);
        let backward_step = ndeps[col].min(beta[col] - lower);
        let denominator = forward_step + backward_step;
        if lower == upper {
            continue;
        }
        let backward = beta[col] - backward_step;
        let forward = beta[col] + forward_step;
        if denominator <= 0.0 || (forward == beta[col] && backward == beta[col]) {
            return Err(DeseqError::UnsupportedFeature {
                feature: format!("optim fallback stencil cannot perturb coordinate {col}"),
            });
        }
        candidate[col] = backward;
        let coordinate_change = (forward - backward) * ln2;
        let precision = input.ridge_lambda[col] * ln2.powi(2);
        let ridge_change = (0.5 * precision) * (forward - backward) * (forward + backward);
        let mut roundoff = 0.0;
        let centered = (0..input.x.nrows())
            .try_fold(0.0, |difference, sample| {
                let term =
                    sample_loss_change(input, &candidate, col, sample, size, coordinate_change)?;
                let weight = input.weights.map_or(1.0, |weights| weights[sample]);
                // The signed sample changes can nearly cancel at an optimum.
                let increment = weight * term - roundoff;
                let next = difference + increment;
                roundoff = (next - difference) - increment;
                Some(next)
            })
            .map(|difference| difference + ridge_change)
            .filter(|difference| difference.is_finite());
        let difference = match centered {
            Some(difference) => difference,
            None => {
                // Keep the R objective's behaviour when a stencil leaves the
                // ordinary floating-point range.
                let before = beta_log2_r_objective(input, &candidate)?;
                candidate[col] = forward;
                beta_log2_r_objective(input, &candidate)? - before
            }
        };
        candidate[col] = beta[col];
        *value = difference / denominator;
    }
    Ok(gradient)
}

fn sample_loss_change(
    input: &BetaOptimInput<'_>,
    backward: &[f64],
    col: usize,
    sample: usize,
    size: f64,
    coordinate_change: f64,
) -> Option<f64> {
    let eta = backward
        .iter()
        .copied()
        .enumerate()
        .fold(0.0, |eta, (j, coefficient)| {
            input.x[(sample, j)].mul_add(coefficient, eta)
        });
    let delta = input.x[(sample, col)] * coordinate_change;
    // Leave room for exp2 and the offset product at the other end of the
    // stencil. The direct R objective handles wider steps and extreme means.
    if eta.abs() > 1020.0 || delta.abs() > 1.0 {
        return None;
    }
    let mu = input.nf[sample] * 2.0_f64.powf_p(eta);
    let total = mu + size;
    if mu < 3.0 * f64::MIN_POSITIVE || mu > f64::MAX / 3.0 || !total.is_finite() {
        return None;
    }
    let share = mu.min(size) / total;
    if !share.is_normal() {
        return None;
    }
    let count = f64::from(input.counts[sample]);
    // The means satisfy mu_forward = mu * exp(delta). Evaluate the change in
    // log(size + mu) after factoring out the larger contribution. Terms that
    // depend only on the count or dispersion cancel exactly.
    let term = if mu <= size {
        let shifted = share * delta.exp_m1_p();
        (count + size).mul_add(shifted.ln_1p_p(), -count * delta)
    } else {
        let shifted = share * (-delta).exp_m1_p();
        (count + size).mul_add(shifted.ln_1p_p(), size * delta)
    };
    Some(term)
}

#[test]
fn centered_gradient_equals_the_sample_by_sample_evaluation() {
    let samples = 57;
    // Dummy columns, a covariate with zeros and negative values, and a large one.
    let mut values = Vec::new();
    let mut counts = Vec::new();
    let mut factors = Vec::new();
    let mut weights = Vec::new();
    for i in 0..samples {
        let u = ((i * 37 + 11) % 101) as f64 / 101.0;
        values.extend([
            1.0,
            f64::from(i % 3 == 1),
            f64::from(i % 3 == 2),
            if i % 5 == 0 { 0.0 } else { u - 0.5 },
            1600.0 * u,
            f64::from(i % 2 == 0),
        ]);
        counts.push(((i * i * 31) % 900) as u32);
        factors.push(0.4 + u);
        weights.push(if i % 7 == 0 { 0.0 } else { u });
    }
    let x = DenseMatrix::from_row_major(samples, 6, &values).unwrap();
    let ridge_lambda = [1e-6, 1e-6, 0.3, 1e-6, 1e-6, 0.0];
    for weights in [None, Some(weights.as_slice())] {
        for dispersion in [1e-8, 0.2, 40.0] {
            for beta in [
                [3.0, -0.5, 0.7, 1.25, 0.001, -0.3],
                [-2.0, 0.0, 0.0, -9.0, -0.004, 4.0],
                // At the bounds, and with predictors beyond the ordinary range.
                [30.0, -30.0, 30.0, 0.1, 0.01, -30.0],
                [1.0, 1.0, 1.0, 1.0, 1.5, 1.0],
                [0.0, 0.0, 0.0, 0.0, -1.5, 0.0],
            ] {
                let input = BetaOptimInput {
                    x: &x,
                    counts: &counts,
                    nf: &factors,
                    dispersion,
                    weights,
                    ridge_lambda: &ridge_lambda,
                };
                let steps = [1e-3; 6];
                let expected =
                    sample_by_sample_centered_gradient(&input, &beta, -30.0, 30.0, &steps).unwrap();
                let actual =
                    beta_log2_r_centered_gradient(&input, &beta, -30.0, 30.0, &steps).unwrap();
                assert!(
                    expected
                        .iter()
                        .zip(&actual)
                        .all(|(expected, actual)| expected.to_bits() == actual.to_bits()),
                    "{expected:?} {actual:?}"
                );
            }
        }
    }
}

#[test]
fn refits_do_not_depend_on_the_workers() {
    let genes = 24;
    let samples = 12;
    let counts: Vec<u32> = (0..genes * samples)
        .map(|i| ((i * 7919) % 613) as u32 * u32::from(i % 5 != 0) + 1)
        .collect();
    let counts = CountMatrix::from_row_major_u32(genes, samples, counts).unwrap();
    let mut design = Vec::new();
    for i in 0..samples {
        design.extend([1.0, f64::from(i % 2 == 0), i as f64 / 4.0]);
    }
    let design = DesignMatrix::from_row_major(samples, 3, design, None).unwrap();
    let factors = vec![1.0; samples];
    let dispersions: Vec<f64> = (0..genes).map(|gene| 0.1 + gene as f64 / 3.0).collect();
    let fit = |workers, options: IrlsOptions| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                fit_fixed_dispersion_glm(
                    GlmInput::new(&counts, Offsets::PerSample(&factors), &dispersions),
                    &design,
                    options,
                )
            })
    };
    for precision in [Precision::Compatible, Precision::Converged] {
        let options = IrlsOptions {
            force_optim: true,
            precision,
            ..Default::default()
        };
        assert_eq!(
            fit(1, options.clone()).unwrap(),
            fit(4, options.clone()).unwrap()
        );
    }
}

#[test]
fn predictors_by_columns_equal_those_of_single_rows() {
    let values = [
        1.0, 0.0, -0.0, 1e-3, -7.25, 1e200, -3e-200, 0.1, 42.0, -1.0, 5e-324,
    ];
    for (samples, columns) in [(3, 2), (8, 1), (29, 3), (40, 7)] {
        let rows: Vec<f64> = (0..samples * columns)
            .map(|i| values[(i * 7 + i / columns) % values.len()])
            .collect();
        let x = DenseMatrix::from_row_major(samples, columns, &rows).unwrap();
        for scale in [1.0, 0.0, -1e-310, 1e100, f64::MAX] {
            let beta: Vec<f64> = (0..columns)
                .map(|col| scale * [1.0, -0.3, 0.0, 0.7][col % 4])
                .collect();
            let expected: Vec<_> = (0..samples)
                .map(|row| checked_row_dot_vector(&x, row, &beta).map(f64::to_bits))
                .collect();
            let mut actual = Vec::new();
            let finite = SeparateColumns::new(&x).evaluate(&x, &beta, &mut actual);
            assert_eq!(finite, expected.iter().all(Result::is_ok));
            if finite {
                for (actual, expected) in actual.iter().zip(expected) {
                    assert_eq!(Ok(actual.to_bits()), expected);
                }
            }
        }
    }
}
