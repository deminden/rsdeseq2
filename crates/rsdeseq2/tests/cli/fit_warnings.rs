//! Warnings about covariate units, convergence and overshot dispersions.
use super::*;

pub(super) fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/covariate_scaling")
        .join(name)
}

/// The recorded design with its numeric covariates centred and scaled.
pub(super) fn standardized_design(path: &Path) {
    let text = fs::read_to_string(fixture("design_raw.tsv")).unwrap();
    let mut rows: Vec<Vec<String>> = text
        .lines()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect();
    for name in ["c12", "c13"] {
        let column = rows[0].iter().position(|item| item == name).unwrap();
        let values: Vec<f64> = rows[1..]
            .iter()
            .map(|row| row[column].parse().unwrap())
            .collect();
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        let deviation = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n).sqrt();
        for (row, value) in rows[1..].iter_mut().zip(values) {
            row[column] = ((value - mean) / deviation).to_string();
        }
    }
    let lines: Vec<String> = rows.iter().map(|row| row.join("\t")).collect();
    fs::write(path, lines.join("\n") + "\n").unwrap();
}

fn run(design: &Path, precision: &str, output: &Path) -> String {
    let run = Command::new(env!("CARGO_BIN_EXE_rsdeseq2"))
        .args([
            "wald",
            "--coefficient-name",
            "label",
            "--precision",
            precision,
        ])
        .arg("--counts")
        .arg(fixture("counts.tsv"))
        .arg("--size-factors")
        .arg(fixture("size_factors.tsv"))
        .arg("--design")
        .arg(design)
        .arg("--output")
        .arg(output)
        .output()
        .unwrap();
    let messages = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{messages}");
    messages
}

fn column(path: &Path, name: &str) -> Vec<String> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let index = lines
        .next()
        .unwrap()
        .split('\t')
        .position(|item| item == name)
        .unwrap();
    lines
        .map(|line| line.split('\t').nth(index).unwrap().to_owned())
        .collect()
}

#[test]
fn covariates_in_raw_units_are_reported_with_the_genes_that_fail() {
    let dir = temp_dir("fit-warnings-raw");
    let table = dir.join("raw.tsv");
    let messages = run(&fixture("design_raw.tsv"), "compatible", &table);
    assert!(messages.contains("condition number 11263; 20 with centred and scaled covariates"));
    assert!(messages.contains("Centre and scale c12, c13,"));
    let failed = column(&table, "converged")
        .iter()
        .filter(|value| *value == "FALSE")
        .count();
    assert!(failed > 0);
    assert!(messages.contains(&format!("{failed} of 45 genes did not converge")));
}

#[test]
fn standardized_covariates_converge_and_overshot_dispersions_are_counted() {
    let dir = temp_dir("fit-warnings-standardized");
    let design = dir.join("design.tsv");
    standardized_design(&design);
    let compatible = dir.join("compatible.tsv");
    let messages = run(&design, "compatible", &compatible);
    assert!(!messages.contains("condition number"));
    assert!(!messages.contains("did not converge"));
    let bounded = column(&compatible, "dispersion")
        .iter()
        .filter(|value| value.parse::<f64>().unwrap() <= 1e-7)
        .count();
    assert_eq!(bounded, 7);
    assert!(messages.contains("dispersion search of 7 genes stopped at its lower bound"));

    let converged = dir.join("converged.tsv");
    let messages = run(&design, "converged", &converged);
    for warning in ["condition number", "did not converge", "lower bound"] {
        assert!(!messages.contains(warning), "{messages}");
    }
    assert!(
        column(&converged, "dispersion")
            .iter()
            .all(|value| value.parse::<f64>().unwrap() > 1e-3)
    );
}
