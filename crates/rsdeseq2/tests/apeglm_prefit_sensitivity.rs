//! Compiled prefit and refined posterior of the two gtex_compact genes whose
//! refined intercepts are most sensitive to last-bit prefit differences.
use crate::support as common;
use common::hex_bits as bits;
use std::error::Error;
#[allow(dead_code)]
#[path = "../tools/validation/evaluate_r_interface/heavy_tail.rs"]
mod heavy_tail;
#[allow(dead_code)]
#[path = "../tools/validation/evaluate_r_interface/random.rs"]
mod random;
fn parse_numeric_input(s: &str) -> Result<f64, Box<dyn Error>> {
    Ok(if let Some(s) = s.strip_prefix("bits:") {
        f64::from_bits(u64::from_str_radix(s, 16)?)
    } else {
        s.parse()?
    })
}
fn parse_numeric_inputs(v: &[String]) -> Result<Vec<f64>, Box<dyn Error>> {
    v.iter().map(|s| parse_numeric_input(s)).collect()
}
fn expected(c: &serde_json::Value, field: &str) -> Vec<f64> {
    c[field]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| parse_numeric_input(v.as_str().unwrap()).unwrap())
        .collect()
}
/// Native row-major output in the column-major order of the reference.
fn column_major(
    m: &rsdeseq2::matrix::RowMajorMatrix<f64>,
    rows: usize,
    columns: usize,
) -> Vec<f64> {
    (0..columns)
        .flat_map(|j| (0..rows).map(move |i| *m.get(i, j).unwrap()))
        .collect()
}

#[test]
fn sensitive_gtex_prefits_and_refined_posteriors_match_original_apeglm() {
    let _ = bits;
    let reference: serde_json::Value =
        serde_json::from_str(include_str!("data/gtex_apeglm_prefit_r462.json")).unwrap();
    let c = &reference["cases"][0];
    let mut input: heavy_tail::Case = serde_json::from_value(c.clone()).unwrap();
    let (g, p) = (input.counts.rows, input.design.columns);
    let mut failures = vec![];

    // Compiled prefit (apeglm method nbinomC), with the public posterior
    // bound of 0.01 log2 units; the observed differences are below 2e-6.
    let bound = 0.01 * std::f64::consts::LN_2;
    input.map_only = true;
    let prefit = heavy_tail::run(&input).unwrap();
    for (i, (a, b)) in column_major(&prefit.mode, g, p)
        .into_iter()
        .zip(expected(c, "prefit_mode"))
        .enumerate()
    {
        if (a - b).abs() > bound {
            failures.push(format!("prefit[{i}]: {a:.17e} != {b:.17e}"));
        }
    }

    // Refined posterior (nbinomCR). Slopes, standard deviations and the
    // reported coefficient's sign probabilities use the public posterior
    // bound of 0.01 log2 units (0.02 for probabilities). The refined
    // intercept is where the original's numerical refinement turns prefit
    // differences of about 1e-12 into differences of about 1e-2: it is
    // checked against a tenth of its posterior standard deviation and the
    // observed difference is recorded in the report.
    input.map_only = false;
    let refined = heavy_tail::run(&input).unwrap();
    let mode = column_major(&refined.mode, g, p);
    let sd = column_major(refined.standard_deviation.as_ref().unwrap(), g, p);
    let reference_sd = expected(c, "sd");
    for (i, (a, b)) in mode.iter().zip(expected(c, "mode")).enumerate() {
        let intercept = i < g;
        let tolerance = if intercept {
            0.1 * reference_sd[i]
        } else {
            bound
        };
        if (a - b).abs() > tolerance {
            failures.push(format!("mode[{i}]: {a:.17e} != {b:.17e}"));
        }
    }
    for (i, (a, b)) in sd.iter().zip(&reference_sd).enumerate() {
        if (a - b).abs() > bound {
            failures.push(format!("sd[{i}]: {a:.17e} != {b:.17e}"));
        }
    }
    for (field, values) in [
        ("fsr", refined.false_sign_rate.as_ref().unwrap()),
        ("sign_svalues", refined.sign_svalues.as_ref().unwrap()),
    ] {
        for (i, (a, b)) in values.iter().zip(expected(c, field)).enumerate() {
            let a = a.unwrap();
            if (a - b).abs() > 0.02 {
                failures.push(format!("{field}[{i}]: {a:.17e} != {b:.17e}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn converged_negative_binomial_posteriors_match_the_independent_oracle() {
    use rsdeseq2::Precision;

    let report = std::env::var_os("RSDESEQ2_REPORT_APEGLM_PRECISION").is_some();
    let fixture = include_str!("data/converged_apeglm_oracle.tsv");
    let captures = [
        include_str!("data/cauchy_posterior_r462.json"),
        include_str!("data/gtex_apeglm_prefit_r462.json"),
    ];
    let mut failures = Vec::new();
    for capture in captures {
        let capture: serde_json::Value = serde_json::from_str(capture).unwrap();
        for case in capture["cases"].as_array().unwrap() {
            let input: heavy_tail::Case = serde_json::from_value(case.clone()).unwrap();
            let lines = fixture.lines().skip(1).filter_map(|line| {
                let columns = line.split('\t').collect::<Vec<_>>();
                (columns[0] == input.name).then_some((line, columns))
            });
            let mut lines = lines.peekable();
            if lines.peek().is_none() {
                continue;
            }
            let output = heavy_tail::run_with_precision(&input, Precision::Converged).unwrap();
            let compatible = report.then(|| heavy_tail::run(&input).unwrap());
            for (line, columns) in lines {
                let row = columns[1].parse::<usize>().unwrap();
                let coefficient = columns[3].parse::<usize>().unwrap();
                let actual = *output.mode.get(row, coefficient).unwrap();
                let expected = columns[4].parse::<f64>().unwrap();
                let expected_sd = columns[5].parse::<f64>().unwrap();
                let sd = output
                    .standard_deviation
                    .as_ref()
                    .map(|matrix| *matrix.get(row, coefficient).unwrap());
                let mode_tolerance = if expected == 0.0 {
                    8.0 * f64::EPSILON
                } else {
                    1e-10 * expected.abs()
                };
                if !actual.is_finite()
                    || (actual - expected).abs() > mode_tolerance
                    || sd.is_some_and(|sd| {
                        !sd.is_finite() || (sd - expected_sd).abs() > 1e-10 * expected_sd
                    })
                    || output.diagnostics[row].convergence != Some(0)
                {
                    failures.push(format!(
                        "{line}: mode {actual:.17e}, sd {sd:?}, convergence {:?}",
                        output.diagnostics[row].convergence
                    ));
                }
                if let Some(compatible) = &compatible {
                    let before = compatible.mode.get(row, coefficient).unwrap();
                    let index = row + coefficient * input.counts.rows;
                    let r_mode = case["mode"][index].as_str().unwrap();
                    let r_mode = parse_numeric_input(r_mode).unwrap();
                    let old_sd = compatible
                        .standard_deviation
                        .as_ref()
                        .map(|matrix| *matrix.get(row, coefficient).unwrap());
                    let r_sd = case["sd"]
                        .get(index)
                        .and_then(serde_json::Value::as_str)
                        .and_then(|value| parse_numeric_input(value).ok());
                    println!(
                        "apeglm\t{line}\t{before:.17e}\t{actual:.17e}\t{r_mode:.17e}\t{}\t{}\t{}",
                        metric_number(old_sd),
                        metric_number(sd),
                        metric_number(r_sd)
                    );
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn metric_number(value: Option<f64>) -> String {
    value.map_or_else(|| "NA".into(), |value| format!("{value:.17e}"))
}
