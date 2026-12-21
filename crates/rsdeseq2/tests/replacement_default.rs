//! The default outlier replacement rule
//! (`docs/provenance/specs/replacement_defaults.md`).
//!
//! Below seven samples per design row the default must give the same bits as
//! no replacement, and the explicit replacement path used by the CLI and the
//! R package must give those bits too. With seven or more it must replace.

use crate::support::analysis_api::*;
use proptest::prelude::*;
use proptest::test_runner::FileFailurePersistence;

/// Deterministic counts with one planted outlier in gene 0, sample 0.
fn counts(genes: usize, samples: usize, seed: u64) -> CountMatrix {
    CountMatrix::from_row_major_u32(genes, samples, count_values(genes, samples, seed)).unwrap()
}

fn count_values(genes: usize, samples: usize, seed: u64) -> Vec<u32> {
    let mut state = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
    let mut values = Vec::with_capacity(genes * samples);
    for gene in 0..genes {
        let mean = 20 + (gene as u64 * 37) % 900;
        for _ in 0..samples {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let jitter = (state >> 33) % (mean / 2 + 1);
            values.push((mean / 2 + jitter * 2) as u32);
        }
    }
    values[0] *= 60;
    values
}

fn groups(sizes: &[usize]) -> DesignMatrix {
    let samples = sizes.iter().sum();
    let mut values = Vec::with_capacity(samples * sizes.len());
    for (group, &size) in sizes.iter().enumerate() {
        for _ in 0..size {
            values.push(1.0);
            values.extend((1..sizes.len()).map(|column| f64::from(u8::from(column == group))));
        }
    }
    DesignMatrix::from_row_major(samples, sizes.len(), values, None).unwrap()
}

/// Fit and result rows, compared through their exact debug text (`f64`
/// debug output round-trips, so equal text means equal bits).
fn fingerprint(output: &RunOutput) -> (String, String) {
    (
        format!("{:?}", output.fit().unwrap()),
        format!("{:?}", output.results().unwrap()),
    )
}

fn assert_same_as_off(counts: &CountMatrix, design: &DesignMatrix, reduced: Option<&DesignMatrix>) {
    let builder = DeseqBuilder::new();
    let request = |replacement| {
        let analysis = Analysis::new(counts, design).replacement(replacement);
        match reduced {
            Some(reduced) => analysis.lrt(reduced),
            None => analysis,
        }
    };
    let default = builder.run(&request(Replacement::Default)).unwrap();
    let off = builder.run(&request(Replacement::Off)).unwrap();
    assert!(matches!(default, RunOutput::Results { .. }));
    assert_eq!(fingerprint(&default), fingerprint(&off));
    let options =
        CooksReplacementOptions::deseq2_default(design.n_samples(), design.n_coefficients())
            .unwrap()
            .unwrap();
    let explicit = builder.run(&request(Replacement::Cooks(&options))).unwrap();
    assert_eq!(
        format!("{:?}", explicit.results().unwrap()),
        fingerprint(&off).1,
        "the explicit replacement path must not change results when nothing is replaceable"
    );
}

#[test]
fn three_versus_three_default_equals_no_replacement() {
    let reduced = DesignMatrix::from_row_major(6, 1, vec![1.0; 6], None).unwrap();
    let counts = counts(60, 6, 3);
    let design = groups(&[3, 3]);
    assert_same_as_off(&counts, &design, None);
    assert_same_as_off(&counts, &design, Some(&reduced));
}

#[test]
fn seven_per_group_replaces_the_planted_outlier() {
    let counts = counts(60, 14, 7);
    let design = groups(&[7, 7]);
    let output = DeseqBuilder::new()
        .run(&Analysis::new(&counts, &design))
        .unwrap();
    let RunOutput::Replacement(output) = output else {
        panic!("seven per group should replace");
    };
    let (_, _, plan) = output.into_merged_fit().unwrap();
    assert_eq!(plan.replacement.replace[0], Some(true));
    assert!(plan.replacement.replaceable_samples.iter().all(|&s| s));
}

#[test]
fn rows_left_all_zero_keep_their_original_dispersion() {
    // Gene 1 has one nonzero count; replacing it leaves the row all zero.
    let mut values = count_values(60, 14, 7);
    values[14..28].fill(0);
    values[14] = 500;
    let counts = CountMatrix::from_row_major_u32(60, 14, values).unwrap();
    let design = groups(&[7, 7]);
    let builder = DeseqBuilder::new();
    let default = builder.run(&Analysis::new(&counts, &design)).unwrap();
    let off = builder
        .run(&Analysis::new(&counts, &design).replacement(Replacement::Off))
        .unwrap();
    let RunOutput::Replacement(replaced) = &default else {
        panic!("seven per group should replace");
    };
    assert!(replaced.refit_plan().new_all_zero_rows.contains(&1));
    let (row, original) = (
        &default.results().unwrap().rows[1],
        &off.results().unwrap().rows[1],
    );
    assert_eq!(row.base_mean, 0.0);
    assert_eq!((row.log2_fold_change, row.pvalue), (Some(0.0), Some(1.0)));
    assert_eq!(row.padj, None);
    assert!(original.dispersion.is_some());
    assert_eq!(
        row.dispersion.map(f64::to_bits),
        original.dispersion.map(f64::to_bits)
    );
    assert_eq!(row.converged, original.converged);
}

#[test]
fn early_stages_ignore_the_default() {
    let counts = counts(30, 14, 11);
    let design = groups(&[7, 7]);
    let output = DeseqBuilder::new()
        .run(&Analysis::new(&counts, &design).stop_after(Stage::Map))
        .unwrap();
    assert!(matches!(output, RunOutput::Fit(_)));
}

fn config() -> ProptestConfig {
    ProptestConfig {
        cases: 12,
        failure_persistence: Some(Box::new(FileFailurePersistence::Direct(
            "tests/replacement_default.proptest-regressions",
        ))),
        ..ProptestConfig::default()
    }
}

proptest! {
    #![proptest_config(config())]

    /// No design row with seven samples: default and no replacement agree bit for bit.
    #[test]
    fn below_seven_per_row_default_equals_off(
        sizes in prop::collection::vec(2usize..=6, 2..=3),
        genes in 8usize..40,
        seed in any::<u64>(),
    ) {
        let design = groups(&sizes);
        let counts = counts(genes, design.n_samples(), seed);
        assert_same_as_off(&counts, &design, None);
    }
}
