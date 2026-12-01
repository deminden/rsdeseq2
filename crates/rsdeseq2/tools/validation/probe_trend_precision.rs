//! Evaluate both parametric trend convergence policies at fixed inputs.

use rsdeseq2::dispersion::{
    ParametricDispersionTrendOptions, estimate_dispersion_prior_variance,
    fit_parametric_dispersion_trend,
};
use rsdeseq2::errors::DeseqError;
use rsdeseq2::options::Precision;
use serde::{Deserialize, Serialize};

#[derive(Deserialize)]
struct Inputs {
    means: Vec<u64>,
    dispersions: Vec<u64>,
    n_samples: usize,
    n_coefficients: usize,
}

#[derive(Serialize)]
struct Fit {
    asymptotic_dispersion: f64,
    extra_poisson: f64,
    prior_variance: f64,
    log_residual_variance: f64,
    fitted: Vec<Option<f64>>,
    outer_iterations: usize,
    irls_iterations: usize,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let input: Inputs = serde_json::from_reader(std::io::stdin().lock())?;
    let means = input
        .means
        .into_iter()
        .map(f64::from_bits)
        .collect::<Vec<_>>();
    let dispersions = input
        .dispersions
        .into_iter()
        .map(f64::from_bits)
        .collect::<Vec<_>>();
    let evaluate = |precision| {
        let fit = fit_parametric_dispersion_trend(
            &means,
            &dispersions,
            ParametricDispersionTrendOptions {
                precision,
                ..Default::default()
            },
        )?;
        let prior = estimate_dispersion_prior_variance(
            &dispersions,
            &fit.disp_fit,
            1e-8,
            input.n_samples,
            input.n_coefficients,
        )?;
        Ok::<Fit, DeseqError>(Fit {
            asymptotic_dispersion: fit.trend.asympt_disp,
            extra_poisson: fit.trend.extra_pois,
            prior_variance: prior.disp_prior_var,
            log_residual_variance: prior.var_log_disp_estimates,
            fitted: fit
                .disp_fit
                .into_iter()
                .map(|value| value.is_finite().then_some(value))
                .collect(),
            outer_iterations: fit.outer_iterations,
            irls_iterations: fit.irls_iterations,
        })
    };
    let results = [
        evaluate(Precision::Compatible)?,
        evaluate(Precision::Converged)?,
    ];
    serde_json::to_writer(std::io::stdout().lock(), &results)?;
    Ok(())
}
