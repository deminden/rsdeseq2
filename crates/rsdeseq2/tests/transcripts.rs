//! Overdispersion, divided counts and length factors against edgeR and DESeq2.
//! The fixture is described in `tests/data/transcripts/README.md`.
use proptest::prelude::*;
use rsdeseq2::errors::DeseqError;
use rsdeseq2::io::{QuantificationSet, QuantificationTool, read_transcript_genes_tsv};
use rsdeseq2::matrix::{CountMatrix, RowMajorMatrix};
use rsdeseq2::options::SizeFactorMethod;
use rsdeseq2::prelude::{Analysis, DeseqBuilder, DesignMatrix, Replacement};
use rsdeseq2::transcript::*;
use std::collections::HashMap;
use std::path::PathBuf;

pub(crate) fn data() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/transcripts")
}

/// Rows of a TSV keyed by their first column.
pub(crate) fn table(name: &str) -> HashMap<String, HashMap<String, String>> {
    let path = data().join(name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().map(|line| line.split('\t').map(String::from));
    let header = lines.next().unwrap().collect::<Vec<_>>();
    lines
        .map(|fields| {
            let row = header
                .iter()
                .cloned()
                .zip(fields)
                .collect::<HashMap<_, _>>();
            (row[&header[0]].clone(), row)
        })
        .collect()
}

pub(crate) fn number(row: &HashMap<String, String>, column: &str) -> Option<f64> {
    match row[column].as_str() {
        "NA" => None,
        value => Some(value.parse().unwrap()),
    }
}

fn paths(tool: &str) -> Vec<PathBuf> {
    let mut paths = std::fs::read_dir(data().join(tool))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect::<Vec<_>>();
    paths.sort();
    paths
}

fn read(tool: &str) -> QuantificationSet {
    let format = match tool {
        name if name.starts_with("kallisto") => QuantificationTool::Kallisto,
        "rsem" => QuantificationTool::Rsem { gibbs_samples: 200 },
        _ => QuantificationTool::Salmon,
    };
    QuantificationSet::read(&paths(tool), format).unwrap()
}

fn pool(summaries: &[Option<ResampleSummary>]) -> RtaOverdispersion {
    let features = summaries[0].as_ref().unwrap().n_features();
    let mut rta = RtaAccumulator::new(features);
    for summary in summaries {
        rta.add(summary.as_ref().unwrap()).unwrap();
    }
    rta.finish().unwrap()
}

pub(crate) fn genes(transcripts: &[String]) -> FeatureGroups {
    let labels = read_transcript_genes_tsv(data().join("tx2gene.tsv"), transcripts).unwrap();
    FeatureGroups::from_labels(&labels).unwrap()
}

/// The fixture's divided counts, imputed lengths and normalization factors.
pub(crate) fn divided_fixture() -> (CountMatrix, RowMajorMatrix<f64>) {
    let mut set = read("salmon_gibbs");
    impute_effective_lengths(&mut set.effective_lengths, &set.lengths).unwrap();
    let rta = pool(&set.resample_summaries(None).unwrap());
    let samples = (1..=6).map(|i| format!("sample{i}")).collect();
    let counts = divided_counts(
        &set.counts,
        &rta.overdispersion,
        Some(set.transcripts),
        Some(samples),
    )
    .unwrap();
    let factors = length_normalization_factors(
        &counts,
        &set.effective_lengths,
        SizeFactorMethod::Ratio,
        None,
    )
    .unwrap();
    (counts, factors)
}

pub(crate) fn design() -> DesignMatrix {
    let rows = (0..6).flat_map(|i| [1.0, f64::from(i >= 3)]).collect();
    let names = vec!["intercept".to_string(), "treated".to_string()];
    DesignMatrix::from_row_major(6, 2, rows, Some(names)).unwrap()
}

fn relative_gap(actual: f64, expected: f64) -> f64 {
    ((actual - expected) / expected).abs()
}

/// kallistors rounds the values of its compact layout to 17 binary digits.
#[test]
fn both_layouts_of_kallistors_give_the_same_overdispersions() {
    let (vectors, matrix) = (read("kallistors_0.11"), read("kallistors_matrix"));
    assert_eq!(vectors.transcripts, matrix.transcripts);
    assert_eq!(vectors.counts, matrix.counts);
    let groups = genes(&vectors.transcripts);
    for groups in [None, Some(&groups)] {
        let [expected, actual] = [&vectors, &matrix]
            .map(|set| pool(&set.resample_summaries(groups).unwrap()).overdispersion);
        assert!(groups.is_some() || expected.iter().any(|&value| value > 2.0));
        for (actual, expected) in actual.into_iter().zip(expected) {
            assert!(relative_gap(actual, expected) < 2e-4, "{actual} {expected}");
        }
    }
}

#[test]
fn overdispersions_equal_those_of_edger() {
    for tool in [
        "kallisto",
        "kallistors",
        "kallistors_0.11",
        "salmon_bootstrap",
        "salmon_gibbs",
        "rsem",
    ] {
        let mut set = read(tool);
        let rta = pool(&set.resample_summaries(None).unwrap());
        let reference = table(&format!("reference/{tool}.tsv"));
        assert_eq!(set.transcripts.len(), reference.len());
        impute_effective_lengths(&mut set.effective_lengths, &set.lengths).unwrap();
        let lengths = length_statistics(&set.effective_lengths).unwrap();
        for (index, name) in set.transcripts.iter().enumerate() {
            let row = &reference[name];
            let expected = number(row, "overdispersion").unwrap();
            assert!(
                relative_gap(rta.overdispersion[index], expected) < 1e-13,
                "{tool} {name}"
            );
            if tool != "rsem" {
                let (average, range) = (number(row, "average"), number(row, "range"));
                assert!(relative_gap(lengths[index].average, average.unwrap()) < 1e-13);
                assert!(relative_gap(lengths[index].max_to_min, range.unwrap()) < 1e-13);
            }
        }
        let groups = genes(&set.transcripts);
        let gene_level = set.resample_summaries(Some(&groups));
        if tool == "rsem" {
            // Moments of single transcripts do not give the variance of a sum.
            assert!(matches!(gene_level, Err(DeseqError::InvalidOptions { .. })));
            continue;
        }
        let rta = pool(&gene_level.unwrap());
        let reference = table(&format!("reference/{tool}_genes.tsv"));
        assert_eq!(groups.n_groups(), reference.len());
        for (value, name) in rta.overdispersion.iter().zip(groups.names()) {
            let expected = number(&reference[name], "overdispersion").unwrap();
            assert!(relative_gap(*value, expected) < 1e-13, "{tool} {name}");
        }
    }
}

#[test]
fn different_kinds_of_resamples_are_not_combined() {
    let mut rta = RtaAccumulator::new(292);
    for tool in ["salmon_gibbs", "salmon_bootstrap"] {
        let result = rta.add(
            read(tool).resample_summaries(None).unwrap()[0]
                .as_ref()
                .unwrap(),
        );
        assert_eq!(result.is_ok(), tool == "salmon_gibbs");
    }
}

#[test]
fn expression_tests_of_divided_counts_equal_those_of_deseq2() {
    let (counts, factors) = divided_fixture();
    let names = counts.gene_names().unwrap().to_vec();
    let expected_factors = table("reference/deseq2_factors.tsv");
    for (row, name) in factors.as_slice().as_chunks::<6>().0.iter().zip(&names) {
        for (sample, value) in row.iter().enumerate() {
            let expected = number(&expected_factors[name], &format!("sample{}", sample + 1));
            assert!(relative_gap(*value, expected.unwrap()) < 1e-13);
        }
    }
    let design = design();
    let reduced = DesignMatrix::intercept_only(6).unwrap();
    let builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .normalization_factors(factors);
    let reference = table("reference/deseq2.tsv");
    let request = Analysis::new(&counts, &design).replacement(Replacement::Off);
    let wald = builder.run(&request).unwrap();
    let lrt = builder.run(&request.lrt(&reduced)).unwrap();
    let compare = |actual: Option<f64>, expected: Option<f64>, bound: f64, label: &str| {
        assert_eq!(actual.is_some(), expected.is_some(), "{label}");
        if let (Some(actual), Some(expected)) = (actual, expected) {
            let gap = (actual - expected).abs() / expected.abs().max(1.0);
            assert!(gap < bound, "{label}: {actual} {expected}");
        }
    };
    let results = wald.results().unwrap();
    for (row, name) in results.rows.iter().zip(&names) {
        let expected = &reference[name];
        compare(
            Some(row.base_mean),
            number(expected, "baseMean"),
            1e-12,
            name,
        );
        compare(
            row.log2_fold_change,
            number(expected, "log2FoldChange"),
            1e-5,
            name,
        );
        compare(row.stat, number(expected, "stat"), 1e-5, name);
        compare(row.pvalue, number(expected, "pvalue"), 1e-5, name);
        compare(row.padj, number(expected, "padj"), 1e-5, name);
    }
    for (row, name) in lrt.results().unwrap().rows.iter().zip(&names) {
        compare(row.stat, number(&reference[name], "lrtStat"), 1e-5, name);
        compare(
            row.pvalue,
            number(&reference[name], "lrtPvalue"),
            1e-5,
            name,
        );
    }
}

fn summaries(samples: &[Vec<f64>], features: usize) -> Vec<Option<ResampleSummary>> {
    samples
        .iter()
        .map(|values| {
            let mut source =
                MatrixResamples::new(values, features, ResampleKind::Bootstrap).unwrap();
            Some(ResampleSummary::from_source(&mut source, None).unwrap())
        })
        .collect()
}

proptest! {
    #![proptest_config(ProptestConfig { failure_persistence: None, ..ProptestConfig::default() })]
    #[test]
    fn overdispersion_is_at_least_one_and_ignores_sample_order(
        samples in proptest::collection::vec(proptest::collection::vec(1_u32..500, 12), 2..5)
    ) {
        let samples = samples
            .iter()
            .map(|values| values.iter().copied().map(f64::from).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let forward = pool(&summaries(&samples, 3));
        let reversed = samples.iter().rev().cloned().collect::<Vec<_>>();
        let backward = pool(&summaries(&reversed, 3));
        for (a, b) in forward.overdispersion.iter().zip(&backward.overdispersion) {
            prop_assert!(*a >= 1.0);
            prop_assert!((a / b - 1.0).abs() < 1e-13);
        }
    }
}

#[test]
fn poisson_resamples_have_no_overdispersion() {
    // Counts of a multinomial-like deterministic sequence with variance = mean.
    let mut state = 12_345_u64;
    let mut uniform = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut poisson = |mean: f64| {
        let (limit, mut product, mut count) = ((-mean).exp(), uniform(), 0.0);
        while product > limit {
            count += 1.0;
            product *= uniform();
        }
        count
    };
    let samples = (0..4)
        .map(|_| {
            (0..200 * 50)
                .map(|i| poisson(5.0 + (i % 50) as f64))
                .collect()
        })
        .collect::<Vec<Vec<f64>>>();
    let rta = pool(&summaries(&samples, 50));
    let mean = rta.raw.iter().flatten().sum::<f64>() / 50.0;
    assert!((mean - 1.0).abs() < 0.02, "{mean}");
    assert!(rta.overdispersion.iter().all(|value| *value < 1.25));
}
