//! Inference from borrowed estimates, without reconstructing a fitted model.

use super::wald::{
    valid_t_df, validate_wald_options, wald_log_pvalue, wald_stat_and_pvalue_with_options,
};
use super::{WaldDegreesOfFreedom, WaldOutput, WaldPvalueType, WaldTestOptions};
use crate::errors::{DeseqError, invalid_dimensions};
use crate::errors::{ErrorKind, missing_prerequisite};

/// Evaluate Wald hypotheses from aligned effect estimates and standard errors.
///
/// Uses the same scalar inference as fitted coefficient and contrast queries.
/// Nonfinite estimates and nonpositive standard errors produce missing rows.
/// Missing or nonpositive t degrees of freedom produce missing p-values while
/// retaining the hypothesis statistic. Residual degrees of freedom require a
/// fitted design; primitive callers must supply scalar or per-row values.
pub fn wald_test_from_estimates(
    beta: &[f64],
    beta_se: &[f64],
    options: &WaldTestOptions,
) -> Result<WaldOutput, DeseqError> {
    if beta.len() != beta_se.len() {
        return Err(invalid_dimensions(
            "Wald estimate standard errors",
            beta.len(),
            beta_se.len(),
        ));
    }
    wald_from_estimate_rows(
        beta.iter().copied().zip(beta_se.iter().copied()),
        options,
        None,
    )
}

pub(super) fn wald_from_estimate_rows(
    rows: impl ExactSizeIterator<Item = (f64, f64)>,
    options: &WaldTestOptions,
    residual_df: Option<f64>,
) -> Result<WaldOutput, DeseqError> {
    let genes = rows.len();
    validate_wald_options(options)?;
    let degrees_of_freedom = inference_degrees_of_freedom(genes, options, residual_df)?;
    let mut stat = Vec::with_capacity(genes);
    let mut pvalue = Vec::with_capacity(genes);
    for (gene, (beta, se)) in rows.enumerate() {
        let result = wald_stat_and_pvalue_with_options(
            beta,
            se,
            gene,
            options,
            degrees_of_freedom.as_deref(),
        )?;
        stat.push(result.map(|(stat, _)| stat));
        pvalue.push(result.and_then(|(_, pvalue)| pvalue));
    }
    Ok(WaldOutput {
        stat,
        pvalue,
        degrees_of_freedom,
    })
}

fn inference_degrees_of_freedom(
    genes: usize,
    options: &WaldTestOptions,
    residual_df: Option<f64>,
) -> Result<Option<Vec<Option<f64>>>, DeseqError> {
    Ok(match &options.pvalue_type {
        WaldPvalueType::Normal => None,
        WaldPvalueType::T { degrees_of_freedom } => Some(match degrees_of_freedom {
            WaldDegreesOfFreedom::Residual => {
                let df = residual_df.ok_or_else(|| {
                    missing_prerequisite(
                        ErrorKind::Options,
                        "primitive Wald inference",
                        "explicit degrees of freedom",
                    )
                })?;
                vec![valid_t_df(df); genes]
            }
            WaldDegreesOfFreedom::Scalar(df) => vec![valid_t_df(*df); genes],
            WaldDegreesOfFreedom::PerGene(df) => {
                if df.len() != genes {
                    return Err(invalid_dimensions(
                        "Wald per-gene degrees of freedom",
                        genes,
                        df.len(),
                    ));
                }
                df.iter().copied().map(valid_t_df).collect()
            }
        }),
    })
}

/// Evaluate Wald log p-values from reported results, including masked rows.
///
/// The supplied statistic and ordinary p-value also identify the all-zero
/// contrast override. Coefficients and standard errors are used directly so
/// ordinary p-values that have rounded to zero still have finite log tails.
pub fn wald_log_pvalues_from_results(
    beta: &[f64],
    standard_errors: &[f64],
    statistics: &[f64],
    pvalues: &[f64],
    options: &WaldTestOptions,
) -> Result<Vec<Option<f64>>, DeseqError> {
    let genes = beta.len();
    for (name, length) in [
        ("Wald standard errors", standard_errors.len()),
        ("Wald statistics", statistics.len()),
        ("Wald p-values", pvalues.len()),
    ] {
        if length != genes {
            return Err(invalid_dimensions(name, genes, length));
        }
    }
    validate_wald_options(options)?;
    let df = inference_degrees_of_freedom(genes, options, None)?;
    (0..genes)
        .map(|gene| {
            if !pvalues[gene].is_finite() {
                return Ok(None);
            }
            wald_result_log_pvalue(
                beta[gene],
                standard_errors[gene],
                Some(statistics[gene]),
                pvalues[gene],
                gene,
                options,
                df.as_deref(),
            )
        })
        .collect()
}

pub(crate) fn wald_result_log_pvalue(
    beta: f64,
    standard_error: f64,
    statistic: Option<f64>,
    pvalue: f64,
    gene: usize,
    options: &WaldTestOptions,
    df: Option<&[Option<f64>]>,
) -> Result<Option<f64>, DeseqError> {
    if pvalue == 1.0 && statistic == Some(0.0) && beta == 0.0 {
        let ordinary = wald_stat_and_pvalue_with_options(beta, standard_error, gene, options, df)?
            .and_then(|(_, probability)| probability);
        if ordinary != Some(1.0) {
            return Ok(Some(0.0));
        }
    }
    wald_log_pvalue(beta, standard_error, gene, options, df)
}
