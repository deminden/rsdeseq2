use crate::cooks::CooksRefitPlan;
use crate::glm::lrt::lrt_log_pvalue;
use crate::glm::{WaldTestOptions, wald_result_log_pvalue};
use crate::multiple_testing::bh_adjust_log;
use crate::results::LogProbabilityColumns;

use super::super::{CooksReplacementTestOutput, DeseqError, DeseqFit, DeseqResults, RunOutput};

pub(super) fn add_log_probabilities(
    output: &mut RunOutput,
    options: &WaldTestOptions,
) -> Result<(), DeseqError> {
    match output {
        RunOutput::Fit(_) => {}
        RunOutput::Results { fit, results } => {
            let values = raw_log_probabilities(fit, results, options)?;
            set_columns(results, values);
        }
        RunOutput::BetaPrior(output) => {
            let values = raw_log_probabilities(&output.fit, &output.results, options)?;
            set_columns(&mut output.results, values);
        }
        RunOutput::Replacement(output) => match output {
            CooksReplacementTestOutput::Wald(output) => add_replacement_columns(
                &output.original_fit,
                &mut output.original_results,
                output.refit_fit.as_ref(),
                output.refit_results.as_mut(),
                &mut output.results,
                &output.refit_plan,
                options,
            )?,
            CooksReplacementTestOutput::Lrt(output) => add_replacement_columns(
                &output.original_fit,
                &mut output.original_results,
                output.refit_fit.as_ref(),
                output.refit_results.as_mut(),
                &mut output.results,
                &output.refit_plan,
                options,
            )?,
        },
    }
    Ok(())
}

fn add_replacement_columns(
    original_fit: &DeseqFit,
    original: &mut DeseqResults,
    refit_fit: Option<&DeseqFit>,
    refit: Option<&mut DeseqResults>,
    merged: &mut DeseqResults,
    plan: &CooksRefitPlan,
    options: &WaldTestOptions,
) -> Result<(), DeseqError> {
    let original_p = raw_log_probabilities(original_fit, original, options)?;
    let mut merged_p = original_p.clone();
    set_columns(original, original_p);
    if let Some((fit, refit)) = refit_fit.zip(refit) {
        let refit_p = raw_log_probabilities(fit, refit, options)?;
        for &gene in &plan.refit_rows {
            merged_p[gene] = refit_p[gene];
        }
        set_columns(refit, refit_p);
    }
    // These rows have no fitted replacement statistics. Their final p = 1
    // supersedes the original tail probability in the log columns as well.
    for &gene in &plan.new_all_zero_rows {
        merged_p[gene] = Some(0.0);
    }
    for (row, value) in merged.rows.iter().zip(&mut merged_p) {
        if row.pvalue.is_none() {
            *value = None;
        } else if value.is_none() && row.pvalue == Some(1.0) {
            // A contrast restored after a weight failure has no original tail.
            *value = Some(0.0);
        }
    }
    set_columns(merged, merged_p);
    Ok(())
}

fn raw_log_probabilities(
    fit: &DeseqFit,
    results: &DeseqResults,
    options: &WaldTestOptions,
) -> Result<Vec<Option<f64>>, DeseqError> {
    let df = fit
        .wald
        .as_ref()
        .and_then(|wald| wald.degrees_of_freedom.as_deref());
    results
        .rows
        .iter()
        .enumerate()
        .map(|(index, row)| {
            let Some(pvalue) = row.pvalue else {
                return Ok(None);
            };
            if let Some(lrt) = &fit.lrt {
                return Ok(row.stat.and_then(|statistic| {
                    lrt_log_pvalue(statistic, lrt.degrees_of_freedom as f64)
                }));
            }
            let Some((beta, se)) = row.log2_fold_change.zip(row.lfc_se) else {
                return Ok(None);
            };
            wald_result_log_pvalue(beta, se, row.stat, pvalue, index, options, df)
        })
        .collect()
}

fn set_columns(results: &mut DeseqResults, log_pvalue: Vec<Option<f64>>) {
    let selected = results
        .rows
        .iter()
        .zip(&log_pvalue)
        .map(|(row, &probability)| row.padj.and(probability))
        .collect::<Vec<_>>();
    results.log_probabilities = Some(LogProbabilityColumns {
        log_pvalue,
        log_padj: bh_adjust_log(&selected),
    });
}

#[cfg(test)]
mod tests {
    use crate::core::CountMatrix;
    use crate::prelude::{Analysis, DeseqBuilder, DesignMatrix};

    #[test]
    fn optional_columns_keep_underflowing_wald_and_lrt_results_rankable() {
        let counts = CountMatrix::from_row_major_u32(
            2,
            6,
            vec![
                3000, 3010, 2990, 20000, 20030, 19970, 3000, 3010, 2990, 12500, 12510, 12490,
            ],
        )
        .unwrap();
        let full = DesignMatrix::from_row_major(
            6,
            2,
            vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
            None,
        )
        .unwrap();
        let reduced = DesignMatrix::from_row_major(6, 1, vec![1.0; 6], None).unwrap();
        let dispersions = [1e-8; 2];
        let request = Analysis::new(&counts, &full).fixed_dispersion(&dispersions);
        let builder = DeseqBuilder::new()
            .size_factors(vec![1.0; 6])
            .disable_cooks_cutoff()
            .disable_independent_filtering();
        for request in [request, request.lrt(&reduced)] {
            let ordinary = builder.run(&request).unwrap();
            let output = builder.run(&request.log_probabilities(true)).unwrap();
            let got = output.results().unwrap();
            assert_eq!(ordinary.results().unwrap().rows, got.rows);
            assert!(got.rows.iter().all(|row| row.pvalue == Some(0.0)));
            let log = got.log_probabilities.as_ref().unwrap();
            assert!(
                log.log_pvalue
                    .iter()
                    .flatten()
                    .all(|value| value.is_finite() && *value < -745.0)
            );
            assert!(log.log_pvalue[0] < log.log_pvalue[1]);
            assert!(log.log_padj[0] < log.log_padj[1]);
            assert!(got.column_names().contains(&"log_pvalue"));
            assert!(got.column_names().contains(&"log_padj"));
        }
    }
}
