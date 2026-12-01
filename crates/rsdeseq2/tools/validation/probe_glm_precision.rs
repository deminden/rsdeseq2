//! Evaluate both GLM precisions at fixed oracle inputs.

use rayon::prelude::*;
use rcompat_numeric::probability::normal_log_two_sided_tail;
use rsdeseq2::core::CountMatrix;
use rsdeseq2::errors::DeseqError;
use rsdeseq2::glm::{GlmInput, IrlsOptions, fit_fixed_dispersion_glm};
use rsdeseq2::normalization::Offsets;
use rsdeseq2::options::Precision;
use rsdeseq2::prelude::DesignMatrix;
use serde::{Deserialize, Serialize};

#[derive(Deserialize)]
struct Case {
    contrast: String,
    gene: String,
    counts: Vec<u32>,
    offsets: Vec<u64>,
    design: Vec<Vec<u64>>,
    dispersion: u64,
}

#[derive(Serialize)]
struct Fit {
    coefficients: Vec<f64>,
    standard_errors: Vec<f64>,
    fitted_means: Vec<f64>,
    log_pvalue: Option<f64>,
    fallback: bool,
    converged: bool,
    iterations: usize,
    gradient_norm: Option<f64>,
}

#[derive(Serialize)]
struct Results {
    contrast: String,
    gene: String,
    compatible: Fit,
    converged: Fit,
    fallback_polished: Option<Fit>,
}

fn evaluate(case: Case) -> Result<Results, DeseqError> {
    let rows = case.design.len();
    let columns = case.design.first().map_or(0, Vec::len);
    if let Some(row) = case.design.iter().find(|row| row.len() != columns) {
        return Err(DeseqError::InvalidDimensions {
            context: "GLM probe design columns".into(),
            expected: columns,
            actual: row.len(),
        });
    }
    let design = DesignMatrix::from_row_major(
        rows,
        columns,
        case.design
            .into_iter()
            .flatten()
            .map(f64::from_bits)
            .collect(),
        None,
    )?;
    let counts = CountMatrix::from_row_major_u32(1, rows, case.counts)?;
    let dispersions = [f64::from_bits(case.dispersion)];
    let offsets = case
        .offsets
        .into_iter()
        .map(f64::from_bits)
        .collect::<Vec<_>>();
    let input = GlmInput::new(&counts, Offsets::PerSample(&offsets), &dispersions);
    let fit = |precision, force_optim| {
        let output = fit_fixed_dispersion_glm(
            input,
            &design,
            IrlsOptions {
                precision,
                force_optim,
                ..Default::default()
            },
        )?;
        let gradient_norm = output.beta_optim_gradient_norm[0];
        let coefficients = output.beta.row(0)?;
        let standard_errors = output.beta_se.row(0)?;
        let log_pvalue = coefficients
            .last()
            .zip(standard_errors.last())
            .map(|(beta, se)| beta / se)
            .filter(|value| value.is_finite())
            .map(normal_log_two_sided_tail);
        Ok::<_, DeseqError>(Fit {
            coefficients: coefficients.to_vec(),
            standard_errors: standard_errors.to_vec(),
            fitted_means: output.mu.row(0)?.to_vec(),
            log_pvalue,
            fallback: output.beta_optim_iter[0].is_finite(),
            converged: output.beta_converged[0],
            iterations: output.beta_iter[0],
            gradient_norm: gradient_norm.is_finite().then_some(gradient_norm),
        })
    };
    let compatible = fit(Precision::Compatible, false)?;
    let converged = fit(Precision::Converged, false)?;
    let fallback_polished = (compatible.fallback && !converged.fallback)
        .then(|| fit(Precision::Converged, true))
        .transpose()?;
    Ok(Results {
        contrast: case.contrast,
        gene: case.gene,
        compatible,
        converged,
        fallback_polished,
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cases: Vec<Case> = serde_json::from_reader(std::io::stdin().lock())?;
    let fitted: Vec<_> = cases.into_par_iter().map(evaluate).collect();
    let fitted = fitted.into_iter().collect::<Result<Vec<_>, _>>()?;
    serde_json::to_writer(std::io::stdout().lock(), &fitted)?;
    Ok(())
}
