use crate::support as common;
use crate::support::run::{run_fit, run_results};

use crate::support::analysis_api::*;
use common::*;

fn assert_result_rows_match_reference(results: &DeseqResults, rows: &[TsvRow], label: &str) {
    assert_eq!(rows.len(), results.rows.len());
    for (gene, row) in rows.iter().enumerate() {
        assert_eq!(
            results.rows[gene].gene.as_deref(),
            row.get("gene").map(String::as_str),
            "{label} gene name row {gene}"
        );
        assert_float_close(
            results.rows[gene].base_mean,
            parse_required_f64(row, "baseMean"),
            1e-10,
            1e-10,
            &format!("{label} baseMean gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].log2_fold_change,
            parse_optional_f64(row, "log2FoldChange"),
            1e-4,
            1e-4,
            &format!("{label} log2FoldChange gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].lfc_se,
            parse_optional_f64(row, "lfcSE"),
            1e-4,
            1e-4,
            &format!("{label} lfcSE gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].stat,
            parse_optional_f64(row, "stat"),
            1e-4,
            1e-4,
            &format!("{label} stat gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].pvalue,
            parse_optional_f64(row, "pvalue"),
            1e-4,
            1e-4,
            &format!("{label} pvalue gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].padj,
            parse_optional_f64(row, "padj"),
            1e-4,
            1e-4,
            &format!("{label} padj gene {gene}"),
        );
        assert_option_close(
            results.rows[gene].dispersion,
            parse_optional_f64(row, "dispersion"),
            1e-4,
            1e-4,
            &format!("{label} dispersion gene {gene}"),
        );
        let expected_converged = match row.get("betaConv").map(String::as_str) {
            Some("TRUE") | Some("true") => Some(true),
            Some("FALSE") | Some("false") => Some(false),
            Some("NA") | Some("NaN") | Some("") | None => None,
            Some(value) => panic!("invalid bool in betaConv: {value}"),
        };
        assert_eq!(
            results.rows[gene].converged, expected_converged,
            "{label} beta convergence gene {gene}"
        );
    }
}

#[test]
fn normalization_stage_matches_deseq2_reference() {
    let expected_size_factors = read_size_factors("size_factors_ratio.tsv");
    let expected_base = read_reference_tsv("base_metadata_ratio.tsv");

    let counts = reference_counts();
    let fit = run_fit(DeseqBuilder::new().run(&Analysis::without_design(&counts))).unwrap();

    assert_eq!(fit.size_factors.len(), expected_size_factors.len());
    for (sample, (actual, expected)) in fit
        .size_factors
        .iter()
        .copied()
        .zip(expected_size_factors.iter().copied())
        .enumerate()
    {
        assert_float_close(
            actual,
            expected,
            1e-12,
            1e-12,
            &format!("size factor sample {sample}"),
        );
    }

    assert_eq!(fit.base_mean.len(), expected_base.len());
    for (gene, row) in expected_base.iter().enumerate() {
        assert_eq!(
            row.get("gene").map(String::as_str),
            Some(reference_gene_names()[gene].as_str())
        );
        assert_float_close(
            fit.base_mean[gene],
            parse_required_f64(row, "baseMean"),
            1e-10,
            1e-10,
            &format!("baseMean gene {gene}"),
        );
        assert_float_close(
            fit.base_var[gene],
            parse_required_f64(row, "baseVar"),
            1e-10,
            1e-10,
            &format!("baseVar gene {gene}"),
        );
        assert_eq!(fit.all_zero[gene], parse_required_bool(row, "allZero"));
    }
}

#[test]
fn normalized_counts_match_deseq2_reference() {
    let expected_size_factors = read_size_factors("size_factors_ratio.tsv");
    let expected_counts = read_reference_tsv("normalized_counts_ratio.tsv");

    let counts = reference_counts();
    let normalized = normalized_counts(&counts, &expected_size_factors).unwrap();
    let samples = reference_sample_names();

    assert_eq!(normalized.n_rows(), expected_counts.len());
    for (gene, row) in expected_counts.iter().enumerate() {
        assert_eq!(
            row.get("gene").map(String::as_str),
            Some(reference_gene_names()[gene].as_str())
        );
        for (sample, sample_name) in samples.iter().enumerate() {
            assert_float_close(
                normalized.row(gene).unwrap()[sample],
                parse_required_f64(row, sample_name),
                1e-10,
                1e-10,
                &format!("normalized count gene {gene} sample {sample}"),
            );
        }
    }
}

#[test]
fn normalization_factors_match_deseq2_reference() {
    let factor_rows = read_reference_tsv("normalization_factors.tsv");
    let expected_counts = read_reference_tsv("normalized_counts_nf.tsv");
    let expected_base = read_reference_tsv("base_metadata_nf.tsv");

    let counts = reference_counts();
    let samples = reference_sample_names();
    let factor_values = factor_rows
        .iter()
        .flat_map(|row| samples.iter().map(|sample| parse_required_f64(row, sample)))
        .collect::<Vec<_>>();
    let normalization_factors =
        RowMajorMatrix::from_row_major(factor_rows.len(), samples.len(), factor_values).unwrap();

    let normalized = normalized_counts_with_factors(&counts, &normalization_factors).unwrap();
    for (gene, row) in expected_counts.iter().enumerate() {
        assert_eq!(
            row.get("gene").map(String::as_str),
            Some(reference_gene_names()[gene].as_str())
        );
        for (sample, sample_name) in samples.iter().enumerate() {
            assert_float_close(
                normalized.row(gene).unwrap()[sample],
                parse_required_f64(row, sample_name),
                1e-10,
                1e-10,
                &format!("normalization-factor count gene {gene} sample {sample}"),
            );
        }
    }

    let fit = run_fit(
        DeseqBuilder::new()
            .normalization_factors(normalization_factors)
            .run(&Analysis::without_design(&counts)),
    )
    .unwrap();
    for (gene, row) in expected_base.iter().enumerate() {
        assert_float_close(
            fit.base_mean[gene],
            parse_required_f64(row, "baseMean"),
            1e-10,
            1e-10,
            &format!("normalization-factor baseMean gene {gene}"),
        );
        assert_float_close(
            fit.base_var[gene],
            parse_required_f64(row, "baseVar"),
            1e-10,
            1e-10,
            &format!("normalization-factor baseVar gene {gene}"),
        );
        assert_eq!(fit.all_zero[gene], parse_required_bool(row, "allZero"));
    }
}

#[test]
fn weighted_base_metadata_matches_deseq2_reference() {
    let expected_base = read_reference_tsv("base_metadata_weighted.tsv");
    let expected_weights = read_reference_matrix("observation_weights_normalized.tsv");
    let observation_weights = read_reference_matrix("observation_weights.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");

    let fit = run_fit(
        DeseqBuilder::new()
            .size_factors(size_factors)
            .observation_weights(observation_weights)
            .run(
                &Analysis::new(&reference_counts(), &reference_full_design())
                    .stop_after(Stage::SizeFactors),
            ),
    )
    .unwrap();

    assert_eq!(
        fit.weights_design_rank,
        Some(reference_full_design().n_coefficients())
    );
    assert_eq!(fit.base_mean.len(), expected_base.len());
    for (gene, row) in expected_base.iter().enumerate() {
        assert_float_close(
            fit.base_mean[gene],
            parse_required_f64(row, "baseMean"),
            1e-10,
            1e-10,
            &format!("weighted baseMean gene {gene}"),
        );
        assert_float_close(
            fit.base_var[gene],
            parse_required_f64(row, "baseVar"),
            1e-10,
            1e-10,
            &format!("weighted baseVar gene {gene}"),
        );
        assert_eq!(fit.all_zero[gene], parse_required_bool(row, "allZero"));
        assert_eq!(
            fit.weights_fail.as_ref().unwrap()[gene],
            parse_required_bool(row, "weightsFail")
        );
        for sample in 0..expected_weights.n_cols() {
            assert_float_close(
                fit.observation_weights.as_ref().unwrap().row(gene).unwrap()[sample],
                expected_weights.row(gene).unwrap()[sample],
                1e-12,
                1e-12,
                &format!("normalized observation weight gene {gene} sample {sample}"),
            );
        }
    }
}

#[test]
fn native_glm_mu_mean_wald_results_match_deseq2_reference() {
    let rows = read_reference_tsv("native_glm_mu_mean_results_wald.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");

    let (_, results) = run_results(
        DeseqBuilder::new()
            .size_factors(size_factors)
            .fit_type(FitType::Mean)
            .gene_wise_dispersion_options(GeneWiseDispersionOptions {
                use_cox_reid: false,
                niter: 2,
                ..GeneWiseDispersionOptions::default()
            })
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .run(
                &Analysis::new(&reference_counts(), &reference_full_design())
                    .means(MeanModel::GlmMu)
                    .result(ResultColumn::Coefficient(1)),
            ),
    )
    .unwrap();

    assert_result_rows_match_reference(&results, &rows, "native GLM-mu mean Wald results");
}

#[test]
fn native_glm_mu_mean_lrt_results_match_deseq2_reference() {
    let rows = read_reference_tsv("native_glm_mu_mean_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");

    let (_, results) = run_results(
        DeseqBuilder::new()
            .size_factors(size_factors)
            .fit_type(FitType::Mean)
            .gene_wise_dispersion_options(GeneWiseDispersionOptions {
                use_cox_reid: false,
                niter: 2,
                ..GeneWiseDispersionOptions::default()
            })
            .disable_cooks_cutoff()
            .disable_independent_filtering()
            .run(
                &Analysis::new(&reference_counts(), &reference_full_design())
                    .lrt(&reference_reduced_design())
                    .means(MeanModel::GlmMu)
                    .result(ResultColumn::Coefficient(1)),
            ),
    )
    .unwrap();

    assert_result_rows_match_reference(&results, &rows, "native GLM-mu mean LRT results");
}

#[test]
fn native_glm_mu_local_results_match_deseq2_references() {
    let wald_rows = read_reference_tsv("native_glm_mu_local_results_wald.tsv");
    let lrt_rows = read_reference_tsv("native_glm_mu_local_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");

    let builder = DeseqBuilder::new()
        .size_factors(size_factors)
        .fit_type(FitType::Local)
        .gene_wise_dispersion_options(GeneWiseDispersionOptions {
            use_cox_reid: false,
            niter: 2,
            ..GeneWiseDispersionOptions::default()
        })
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let (_, wald_results) = run_results(
        builder.clone().run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let (_, lrt_results) = run_results(
        builder.run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .lrt(&reference_reduced_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();

    assert_result_rows_match_reference(
        &wald_results,
        &wald_rows,
        "native GLM-mu local Wald results",
    );
    assert_result_rows_match_reference(&lrt_results, &lrt_rows, "native GLM-mu local LRT results");
}

#[test]
fn native_glm_mu_local_cox_reid_results_match_deseq2_references() {
    let wald_rows = read_reference_tsv("native_glm_mu_local_cr_results_wald.tsv");
    let lrt_rows = read_reference_tsv("native_glm_mu_local_cr_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");

    let builder = DeseqBuilder::new()
        .size_factors(size_factors)
        .fit_type(FitType::Local)
        .gene_wise_dispersion_options(GeneWiseDispersionOptions {
            niter: 2,
            ..GeneWiseDispersionOptions::default()
        })
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let (_, wald_results) = run_results(
        builder.clone().run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let (_, lrt_results) = run_results(
        builder.run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .lrt(&reference_reduced_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();

    assert_result_rows_match_reference(
        &wald_results,
        &wald_rows,
        "native GLM-mu Cox-Reid local Wald results",
    );
    assert_result_rows_match_reference(
        &lrt_results,
        &lrt_rows,
        "native GLM-mu Cox-Reid local LRT results",
    );
}

#[test]
fn native_weighted_glm_mu_mean_cox_reid_results_match_deseq2_references() {
    let wald_rows = read_reference_tsv("native_weighted_glm_mu_mean_cr_results_wald.tsv");
    let lrt_rows = read_reference_tsv("native_weighted_glm_mu_mean_cr_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");
    let observation_weights = read_reference_matrix("observation_weights.tsv");

    let builder = DeseqBuilder::new()
        .size_factors(size_factors)
        .observation_weights(observation_weights)
        .fit_type(FitType::Mean)
        .gene_wise_dispersion_options(GeneWiseDispersionOptions {
            niter: 2,
            ..GeneWiseDispersionOptions::default()
        })
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let (_, wald_results) = run_results(
        builder.clone().run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let (_, lrt_results) = run_results(
        builder.run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .lrt(&reference_reduced_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();

    assert_result_rows_match_reference(
        &wald_results,
        &wald_rows,
        "native weighted GLM-mu Cox-Reid Wald results",
    );
    assert_result_rows_match_reference(
        &lrt_results,
        &lrt_rows,
        "native weighted GLM-mu Cox-Reid LRT results",
    );
}

#[test]
fn native_weighted_glm_mu_local_results_match_deseq2_references() {
    let wald_rows = read_reference_tsv("native_weighted_glm_mu_local_results_wald.tsv");
    let lrt_rows = read_reference_tsv("native_weighted_glm_mu_local_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");
    let observation_weights = read_reference_matrix("observation_weights.tsv");

    let builder = DeseqBuilder::new()
        .size_factors(size_factors)
        .observation_weights(observation_weights)
        .fit_type(FitType::Local)
        .gene_wise_dispersion_options(GeneWiseDispersionOptions {
            use_cox_reid: false,
            niter: 2,
            ..GeneWiseDispersionOptions::default()
        })
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let (_, wald_results) = run_results(
        builder.clone().run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let (_, lrt_results) = run_results(
        builder.run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .lrt(&reference_reduced_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();

    assert_result_rows_match_reference(
        &wald_results,
        &wald_rows,
        "native weighted GLM-mu local Wald results",
    );
    assert_result_rows_match_reference(
        &lrt_results,
        &lrt_rows,
        "native weighted GLM-mu local LRT results",
    );
}

#[test]
fn native_weighted_glm_mu_local_cox_reid_results_match_deseq2_references() {
    let wald_rows = read_reference_tsv("native_weighted_glm_mu_local_cr_results_wald.tsv");
    let lrt_rows = read_reference_tsv("native_weighted_glm_mu_local_cr_results_lrt.tsv");
    let size_factors = read_size_factors("size_factors_ratio.tsv");
    let observation_weights = read_reference_matrix("observation_weights.tsv");

    let builder = DeseqBuilder::new()
        .size_factors(size_factors)
        .observation_weights(observation_weights)
        .fit_type(FitType::Local)
        .gene_wise_dispersion_options(GeneWiseDispersionOptions {
            niter: 2,
            ..GeneWiseDispersionOptions::default()
        })
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let (_, wald_results) = run_results(
        builder.clone().run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();
    let (_, lrt_results) = run_results(
        builder.run(
            &Analysis::new(&reference_counts(), &reference_full_design())
                .lrt(&reference_reduced_design())
                .means(MeanModel::GlmMu)
                .result(ResultColumn::Coefficient(1)),
        ),
    )
    .unwrap();

    assert_result_rows_match_reference(
        &wald_results,
        &wald_rows,
        "native weighted GLM-mu Cox-Reid local Wald results",
    );
    assert_result_rows_match_reference(
        &lrt_results,
        &lrt_rows,
        "native weighted GLM-mu Cox-Reid local LRT results",
    );
}
