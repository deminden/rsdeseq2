//! The dispersion prior variance for one to three residual degrees of freedom
//! (`docs/provenance/specs/low_df_prior_variance.md`).
//!
//! Each case of `tests/data/low_df_prior_variance.tsv` holds the histogram of
//! log dispersion residuals that DESeq2 1.54.2 saw for a small design, DESeq2's
//! prior variance, and the value of the independent R oracle
//! (`scripts/oracle/low_df_prior_variance.R`). rsdeseq2 must give the oracle's
//! grid point exactly.

use crate::support::analysis_api::*;
use std::path::Path;

fn cases() -> Vec<(String, usize, f64, f64, Vec<usize>)> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/low_df_prior_variance.tsv");
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header = lines.next().unwrap().split('\t').collect::<Vec<_>>();
    let column = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let (case, df, deseq2, oracle, counts) = (
        column("case"),
        column("residual_df"),
        column("deseq2"),
        column("oracle"),
        column("bin_counts"),
    );
    lines
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            (
                fields[case].to_string(),
                fields[df].parse().unwrap(),
                fields[deseq2].parse().unwrap(),
                fields[oracle].parse().unwrap(),
                fields[counts]
                    .split(',')
                    .map(|c| c.parse().unwrap())
                    .collect(),
            )
        })
        .collect()
}

/// Residuals with exactly the recorded histogram: each bin's midpoint,
/// repeated by its count.
fn residuals(counts: &[usize]) -> Vec<f64> {
    counts
        .iter()
        .enumerate()
        .flat_map(|(bin, &count)| std::iter::repeat_n(-10.0 + 0.5 * bin as f64 + 0.25, count))
        .collect()
}

#[test]
fn low_df_prior_variance_matches_the_oracle_on_every_recorded_design() {
    let cases = cases();
    assert_eq!(cases.len(), 18);
    let step = 8.0 / 999.0;
    let mut equal_to_deseq2 = 0;
    for (name, df, deseq2, oracle, counts) in &cases {
        assert_eq!(counts.len(), 40, "{name}");
        let got = estimate_low_df_prior_variance(&residuals(counts), *df).unwrap();
        assert_eq!(got, *oracle, "{name}: rsdeseq2 {got}, oracle {oracle}");
        let steps = ((got - deseq2) / step).round().abs();
        assert!(steps <= 4.0, "{name}: {steps} grid steps from DESeq2");
        equal_to_deseq2 += usize::from(steps == 0.0);
    }
    assert!(
        equal_to_deseq2 >= 11,
        "{equal_to_deseq2} cases equal to DESeq2"
    );
}
