use crate::support::analysis_api::*;
use approx::assert_relative_eq;

#[test]
fn trigamma_matches_known_values() {
    assert_relative_eq!(
        trigamma(0.5).unwrap(),
        std::f64::consts::PI.powi(2) / 2.0,
        epsilon = 1e-12
    );
    assert_relative_eq!(
        trigamma(2.0).unwrap(),
        std::f64::consts::PI.powi(2) / 6.0 - 1.0,
        epsilon = 1e-12
    );
}

#[test]
fn trigamma_keeps_large_finite_recurrence_and_rejects_overflow() {
    let finite = trigamma(1.0e-154).unwrap();
    assert!(finite.is_finite());
    assert!(finite > 1.0e307);

    let err = trigamma(1.0e-200).unwrap_err();
    assert_eq!(
        err.to_string(),
        format!(
            "out-of-range value in trigamma recurrence at index None: {}",
            1.0e-200
        ),
    );
    std::assert_matches!(
        err,
        rcompat_numeric::Error::InvalidCalculation {
            domain: ErrorKind::Numeric,
            operation: "trigamma recurrence",
            location: None,
            value: f64::INFINITY,
            ..
        }
    );
}

#[test]
fn mad_squared_matches_r_default_constant() {
    let residuals = [-2.0, -1.0, 0.0, 1.0, 2.0];
    let expected = 1.4826_f64.powi(2);

    assert_relative_eq!(mad_squared(&residuals).unwrap(), expected, epsilon = 1e-12);
}

#[test]
fn mad_squared_rejects_overflowed_variance() {
    let residuals = [-1.0e308, 0.0, 1.0e308];
    let err = mad_squared(&residuals).unwrap_err();

    std::assert_matches!(
        err,
        DeseqError::InvalidCalculation {
            domain: ErrorKind::Dispersion,
            operation: "MAD squared",
            location: None,
            value: f64::INFINITY,
            ..
        }
    );
}

#[test]
fn dispersion_prior_reports_invalid_gene_wise_and_fitted_dispersions() {
    for (gene_est, fit, operation, rejected) in [
        (0.0, 0.5, "gene-wise dispersion", 0.0),
        (0.5, f64::INFINITY, "fitted dispersion", f64::INFINITY),
    ] {
        let error =
            log_dispersion_residuals_above_min(&[0.5, gene_est], &[0.5, fit], 1e-8).unwrap_err();
        assert_eq!(
            error.to_string(),
            "invalid dispersion: dispersion prior variance row 1 must contain positive finite dispersions",
        );
        std::assert_matches!(
            error,
            DeseqError::InvalidGeneValue { domain: ErrorKind::Dispersion, operation: actual,
                gene: 1, sample: None, value, .. } if actual == operation && value == rejected
        );
    }
}

#[test]
fn log_dispersion_residuals_use_above_min_rule_and_skip_missing_rows() {
    let (residuals, above_min) = log_dispersion_residuals_above_min(
        &[1e-7, 2e-6, f64::NAN, 0.4],
        &[1e-7, 1e-6, 1.0, 0.2],
        1e-8,
    )
    .unwrap();

    assert_eq!(above_min, vec![false, true, false, true]);
    assert_eq!(residuals.len(), 2);
    assert_relative_eq!(residuals[0], 2.0_f64.ln(), epsilon = 1e-12);
    assert_relative_eq!(residuals[1], 2.0_f64.ln(), epsilon = 1e-12);
}

#[test]
fn prior_variance_subtracts_sampling_variance_and_floors_at_quarter() {
    let residuals = [-2.0_f64, -1.0, 0.0, 1.0, 2.0];
    let disp_fit = vec![1.0; residuals.len()];
    let disp_gene_est = residuals
        .iter()
        .map(|residual| residual.exp())
        .collect::<Vec<_>>();

    let output =
        estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 10, 2).unwrap();
    let expected_var_log = 1.4826_f64.powi(2);
    let expected_sampling = std::f64::consts::PI.powi(2) / 6.0 - 1.0 - 0.25 - 1.0 / 9.0;

    assert_eq!(output.residual_degrees_of_freedom, 8);
    assert_relative_eq!(
        output.var_log_disp_estimates,
        expected_var_log,
        epsilon = 1e-12
    );
    assert_relative_eq!(
        output.expected_log_dispersion_variance,
        expected_sampling,
        epsilon = 1e-12
    );
    assert_relative_eq!(
        output.disp_prior_var,
        expected_var_log - expected_sampling,
        epsilon = 1e-12
    );
}

#[test]
fn estimate_dispersion_prior_wraps_prior_variance_stage() {
    let residuals = [-2.0_f64, -1.0, 0.0, 1.0, 2.0];
    let disp_fit = vec![1.0; residuals.len()];
    let disp_gene_est = residuals
        .iter()
        .map(|residual| residual.exp())
        .collect::<Vec<_>>();

    let stage_output = estimate_dispersion_prior(&disp_gene_est, &disp_fit, 1e-8, 10, 2).unwrap();
    let variance_output =
        estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 10, 2).unwrap();

    assert_eq!(stage_output, variance_output);
}

#[test]
fn prior_variance_uses_quarter_floor_when_sampling_variance_is_large() {
    let residuals = [-0.2_f64, 0.0, 0.2, 0.4, -0.4];
    let disp_fit = vec![1.0; residuals.len()];
    let disp_gene_est = residuals
        .iter()
        .map(|residual| residual.exp())
        .collect::<Vec<_>>();

    let output =
        estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 10, 2).unwrap();

    assert_relative_eq!(output.disp_prior_var, 0.25, epsilon = 1e-12);
}

#[test]
fn prior_variance_with_saturated_model_does_not_subtract_or_floor() {
    let residuals = [-0.2_f64, 0.0, 0.2, 0.4, -0.4];
    let disp_fit = vec![1.0; residuals.len()];
    let disp_gene_est = residuals
        .iter()
        .map(|residual| residual.exp())
        .collect::<Vec<_>>();

    let output = estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 5, 5).unwrap();
    let expected = (0.2 * 1.4826_f64).powi(2);

    assert_eq!(output.residual_degrees_of_freedom, 0);
    assert_relative_eq!(
        output.expected_log_dispersion_variance,
        0.0,
        epsilon = 1e-12
    );
    assert_relative_eq!(output.disp_prior_var, expected, epsilon = 1e-12);
}

#[test]
fn low_df_prior_variance_uses_deterministic_histogram_match() {
    let residuals = [-1.0_f64, 0.0, 1.0, 2.0];
    let disp_fit = vec![1.0; residuals.len()];
    let disp_gene_est = residuals
        .iter()
        .map(|residual| residual.exp())
        .collect::<Vec<_>>();

    let output_a = estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 4, 2)
        .expect("df 1..=3 should use the deterministic low-df branch");
    let output_b = estimate_dispersion_prior_variance(&disp_gene_est, &disp_fit, 1e-8, 4, 2)
        .expect("low-df branch should be deterministic");

    assert_eq!(output_a.residual_degrees_of_freedom, 2);
    assert_relative_eq!(
        output_a.expected_log_dispersion_variance,
        trigamma(1.0).unwrap(),
        epsilon = 1e-12
    );
    assert!(output_a.disp_prior_var >= 0.25);
    assert!(output_a.disp_prior_var <= 8.0);
    assert_relative_eq!(
        output_a.disp_prior_var,
        output_b.disp_prior_var,
        epsilon = 0.0
    );
}

#[test]
fn low_df_prior_variance_validates_supported_df_range() {
    let err = estimate_low_df_prior_variance(&[0.0, 1.0], 4).unwrap_err();
    assert!(matches!(err, DeseqError::InvalidDimensions { .. }));
}

#[test]
fn prior_variance_errors_when_no_rows_above_min_disp() {
    let err = estimate_dispersion_prior_variance(&[1e-8, 2e-8], &[1e-8, 2e-8], 1e-8, 10, 2);

    assert!(err.is_err());
}
