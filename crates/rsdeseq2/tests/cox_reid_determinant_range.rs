//! Paired designs whose Cox-Reid determinant leaves the `f64` range, against
//! recorded DESeq2 1.54.2 runs (`scripts/provenance/probe_cox_reid_determinant_range.R`).
use rsdeseq2::DeseqError;
use rsdeseq2::Precision;
use rsdeseq2::design::DesignMatrix;
use rsdeseq2::dispersion::CoxReidDeterminant;
use rsdeseq2::matrix::CountMatrix;
use rsdeseq2::options::FitType;
use rsdeseq2::prelude::{Analysis, DeseqBuilder};
use std::path::PathBuf;

struct Case {
    counts: CountMatrix,
    design: DesignMatrix,
    /// dispGeneEst, dispersion, log2FoldChange, lfcSE, pvalue by gene.
    reference: [Vec<f64>; 5],
}

fn table(name: &str) -> Vec<Vec<String>> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../docs/provenance/observations/cox_reid_determinant_range_deseq2_1542")
        .join(name);
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

fn case(name: &str) -> Case {
    let rows = table(&format!("{name}_counts.tsv"));
    let samples = rows[0].len() - 1;
    let pairs = samples / 2;
    let values: Vec<u32> = rows[1..]
        .iter()
        .flat_map(|row| row[1..].iter().map(|value| value.parse().unwrap()))
        .collect();
    let mut design = Vec::new();
    for sample in 0..samples {
        design.push(1.0);
        design.extend((1..pairs).map(|pair| f64::from(sample % pairs == pair)));
        design.push(f64::from(sample >= pairs));
    }
    let reference = table(&format!("{name}_deseq2.tsv"));
    let column = |name: &str| {
        let index = reference[0].iter().position(|item| item == name).unwrap();
        reference[1..]
            .iter()
            .map(|row| row[index].parse().unwrap())
            .collect()
    };
    Case {
        counts: CountMatrix::from_row_major_u32(rows.len() - 1, samples, values).unwrap(),
        design: DesignMatrix::from_row_major(samples, pairs + 1, design, None).unwrap(),
        reference: [
            column("dispGeneEst"),
            column("dispersion"),
            column("log2FoldChange"),
            column("lfcSE"),
            column("pvalue"),
        ],
    }
}

fn fit(
    case: &Case,
    determinant: CoxReidDeterminant,
    precision: Precision,
) -> Result<[Vec<f64>; 5], DeseqError> {
    let analysis = Analysis::new(&case.counts, &case.design).precision(precision);
    let output = DeseqBuilder::new()
        .fit_type(FitType::Mean)
        .cox_reid_determinant(determinant)
        .run_merged(&analysis)?;
    let rows = &output.results.unwrap().rows;
    let result = |value: fn(&rsdeseq2::results::DeseqResultRow) -> Option<f64>| {
        rows.iter().map(|row| value(row).unwrap()).collect()
    };
    Ok([
        output.fit.disp_gene_est.unwrap(),
        output.fit.dispersion.unwrap(),
        result(|row| row.log2_fold_change),
        result(|row| row.lfc_se),
        result(|row| row.pvalue),
    ])
}

fn largest_relative_difference(left: &[f64], right: &[f64]) -> f64 {
    assert_eq!(left.len(), right.len());
    left.iter()
        .zip(right)
        .map(|(left, right)| (left - right).abs() / right.abs())
        .fold(0.0, f64::max)
}

#[test]
fn deseq2_reproduction_matches_deseq2_at_every_size() {
    for name in [
        "pairs60_mean500",
        "pairs80_mean500",
        "pairs90_mean5",
        "pairs150_mean500",
    ] {
        let case = case(name);
        let actual = fit(&case, CoxReidDeterminant::Deseq2, Precision::Compatible).unwrap();
        for (column, (actual, expected)) in actual.iter().zip(&case.reference).enumerate() {
            let difference = largest_relative_difference(actual, expected);
            assert!(
                difference < 1e-6,
                "{name} column {column}: relative difference {difference:e}"
            );
        }
    }
}

#[test]
fn default_fits_agree_with_deseq2_until_its_determinant_leaves_the_range() {
    let logarithm =
        |case: &Case| fit(case, CoxReidDeterminant::Logarithm, Precision::Compatible).unwrap();
    let in_range = case("pairs60_mean500");
    let actual = logarithm(&in_range);
    for (actual, expected) in actual.iter().zip(&in_range.reference) {
        assert!(largest_relative_difference(actual, expected) < 1e-6);
    }
    // Beyond the range DESeq2 takes some estimates from a coarse grid.
    for name in ["pairs80_mean500", "pairs90_mean5"] {
        let case = case(name);
        let actual = logarithm(&case);
        let gene_wise = largest_relative_difference(&actual[0], &case.reference[0]);
        assert!((1e-3..0.1).contains(&gene_wise), "{name}: {gene_wise}");
        assert!(largest_relative_difference(&actual[2], &case.reference[2]) < 0.01);
    }
    // At 150 pairs it returns large dispersions although the true value is 0.1.
    let large = case("pairs150_mean500");
    let actual = logarithm(&large);
    assert!(actual[1].iter().all(|value| (0.05..0.2).contains(value)));
    assert!(large.reference[1].iter().any(|value| *value > 10.0));
}

#[test]
fn converged_fits_ignore_the_deseq2_setting() {
    let case = case("pairs80_mean500");
    let logarithm = fit(&case, CoxReidDeterminant::Logarithm, Precision::Converged).unwrap();
    let deseq2 = fit(&case, CoxReidDeterminant::Deseq2, Precision::Converged).unwrap();
    assert_eq!(logarithm, deseq2);
    let compatible = fit(&case, CoxReidDeterminant::Logarithm, Precision::Compatible).unwrap();
    // The stopping rules differ by up to 3% at 60 pairs as well.
    assert!(largest_relative_difference(&compatible[1], &logarithm[1]) < 0.05);
}
