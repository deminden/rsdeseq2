//! Export public Rust analysis stages for the GTEx precision panel.

use rsdeseq2::core::{DeseqFit, Stage};
use rsdeseq2::dispersion::DispersionTrendFit;
use rsdeseq2::dispersion::gene_est::{DispersionRootDiagnostics, DispersionRootRoute};
use rsdeseq2::io::{
    read_count_matrix_tsv, write_deseq_mcols_diagnostics_tsv, write_deseq_results_tsv,
    write_size_factors_tsv,
};
use rsdeseq2::io::{read_labeled_design_matrix_tsv, write_optional_numeric_matrix_tsv};
use rsdeseq2::matrix::RowMajorMatrix;
use rsdeseq2::options::Precision;
use rsdeseq2::prelude::{Analysis, DeseqBuilder};
use std::collections::HashSet;
use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

fn select_genes(
    panel: &Path,
    contrast: &str,
    genes: &[String],
) -> Result<Vec<usize>, Box<dyn Error>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(panel)?;
    if reader.headers()? != &csv::StringRecord::from(vec!["contrast", "gene", "selection"]) {
        return Err("invalid precision panel header".into());
    }
    let mut selected = HashSet::new();
    for record in reader.records() {
        let record = record?;
        if record.get(0) == Some(contrast) && !selected.insert(record[1].to_owned()) {
            return Err(format!("duplicate precision panel gene {}", &record[1]).into());
        }
    }
    let indexes = genes
        .iter()
        .enumerate()
        .filter_map(|(index, gene)| selected.remove(gene).then_some(index))
        .collect::<Vec<_>>();
    if indexes.is_empty() || !selected.is_empty() {
        return Err(format!("missing precision panel genes for {contrast}").into());
    }
    Ok(indexes)
}

fn write_selected_matrix(
    path: &Path,
    genes: &[String],
    selected: &[usize],
    columns: &[String],
    matrix: &RowMajorMatrix<f64>,
) -> Result<(), Box<dyn Error>> {
    let names = selected
        .iter()
        .map(|&index| genes[index].clone())
        .collect::<Vec<_>>();
    let mut values = Vec::with_capacity(names.len() * columns.len());
    for &index in selected {
        values.extend_from_slice(matrix.row(index)?);
    }
    let subset = RowMajorMatrix::from_row_major(names.len(), columns.len(), values)?;
    write_optional_numeric_matrix_tsv(path, Some(&names), Some(columns), &subset)?;
    Ok(())
}

fn write_root_routes(path: &Path, genes: &[String], fit: &DeseqFit) -> Result<(), Box<dyn Error>> {
    let (Some(gene_wise), Some(map)) = (&fit.gene_wise_root_diagnostics, &fit.map_root_diagnostics)
    else {
        return Ok(());
    };
    let fields = |result: &Option<DispersionRootDiagnostics>| {
        result.map_or(("all_zero", 0), |result| {
            let route = match result.route {
                DispersionRootRoute::LowerBound => "lower_bound",
                DispersionRootRoute::UpperBound => "upper_bound",
                DispersionRootRoute::Interior => "interior_root",
            };
            (route, result.stationary_points)
        })
    };
    let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    writer.write_record([
        "gene",
        "gene_wise",
        "gene_wise_stationary",
        "map",
        "map_stationary",
    ])?;
    for (gene, (first, second)) in genes.iter().zip(gene_wise.iter().zip(map)) {
        let (first_route, first_roots) = fields(first);
        let (second_route, second_roots) = fields(second);
        writer.write_record([
            gene.as_str(),
            first_route,
            &first_roots.to_string(),
            second_route,
            &second_roots.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

fn write_trend_diagnostics(
    output: &Path,
    genes: &[String],
    fit: &DeseqFit,
) -> Result<(), Box<dyn Error>> {
    let trend = fit
        .dispersion_trend
        .as_ref()
        .ok_or("missing dispersion trend")?;
    let (outer, inner) = match trend {
        DispersionTrendFit::Parametric(parametric) => (
            parametric.outer_iterations.to_string(),
            parametric.irls_iterations.to_string(),
        ),
        _ => ("NA".to_owned(), "NA".to_owned()),
    };
    fs::write(
        output.join("dispersion_trend_iterations.tsv"),
        format!(
            "fit_type\touter_iterations\tinner_iterations\n{}\t{outer}\t{inner}\n",
            trend.fit_type_label()
        ),
    )?;
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(output.join("dispersion_thresholds.tsv"))?;
    writer.write_record(["gene", "screen", "value", "threshold", "selected"])?;
    for row in &fit.dispersion_thresholds {
        let gene = row.gene.map_or("NA", |index| &genes[index]);
        writer.write_record([
            gene,
            &format!("{:?}", row.screen),
            &row.value.to_string(),
            &row.threshold.to_string(),
            &row.selected.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

fn capture(
    input: &Path,
    panel: &Path,
    output: &Path,
    precision: Precision,
    threads: usize,
) -> Result<(), Box<dyn Error>> {
    let contrast = input
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or("missing contrast name")?;
    let counts = read_count_matrix_tsv(input.join("counts.tsv"))?;
    let labeled = read_labeled_design_matrix_tsv(input.join("design_matrix.tsv"))?;
    let genes = counts.gene_names().ok_or("count matrix needs gene names")?;
    let samples = counts
        .sample_names()
        .ok_or("count matrix needs sample names")?;
    if labeled.sample_names != samples {
        return Err("count and design sample order differs".into());
    }
    let selected = select_genes(panel, contrast, genes)?;
    let coefficients = labeled
        .design
        .coefficient_names()
        .ok_or("design needs coefficient names")?;
    fs::create_dir(output)?;

    let builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .threads(threads)
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    let request = Analysis::new(&counts, &labeled.design).precision(precision);
    let map = builder.run(&request.stop_after(Stage::Map))?;
    let fit = map.original_fit();
    write_root_routes(&output.join("dispersion_roots.tsv"), genes, fit)?;
    if precision == Precision::Converged {
        write_trend_diagnostics(output, genes, fit)?;
    }
    write_size_factors_tsv(
        output.join("size_factors.tsv"),
        Some(samples),
        &fit.size_factors,
    )?;
    write_selected_matrix(
        &output.join("preliminary_means.tsv"),
        genes,
        &selected,
        samples,
        fit.mu.as_ref().ok_or("MAP fit needs preliminary means")?,
    )?;
    let trend = fit
        .dispersion_trend
        .as_ref()
        .ok_or("MAP fit needs a dispersion trend")?;
    let variance = fit.disp_prior_var.ok_or("MAP fit needs a prior variance")?;
    let residual = fit
        .var_log_disp_estimates
        .ok_or("MAP fit needs a log-residual variance")?;
    fs::write(
        output.join("dispersion_prior.tsv"),
        format!(
            "fit_type\tprior_variance\tlog_residual_variance\n{}\t{variance}\t{residual}\n",
            trend.fit_type_label(),
        ),
    )?;

    let full = builder.run(&request)?;
    let fit = full.original_fit();
    write_deseq_results_tsv(
        output.join("results.tsv"),
        full.results().ok_or("missing results")?,
    )?;
    write_deseq_mcols_diagnostics_tsv(
        output.join("diagnostics.tsv"),
        Some(genes),
        &fit.deseq2_mcols_diagnostics(),
    )?;
    write_selected_matrix(
        &output.join("coefficients.tsv"),
        genes,
        &selected,
        coefficients,
        fit.beta.as_ref().ok_or("Wald fit needs coefficients")?,
    )?;
    write_selected_matrix(
        &output.join("standard_errors.tsv"),
        genes,
        &selected,
        coefficients,
        fit.beta_se
            .as_ref()
            .ok_or("Wald fit needs standard errors")?,
    )?;
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args = std::env::args_os()
        .skip(1)
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    match args.as_slice() {
        [input, panel, output] => capture(input, panel, output, Precision::Compatible, 1),
        [input, panel, output, precision] if precision.as_os_str() == "converged" => {
            capture(input, panel, output, Precision::Converged, 1)
        }
        [input, panel, output, precision, threads] if precision.as_os_str() == "converged" => {
            let threads = threads
                .to_str()
                .ok_or("invalid worker count")?
                .parse::<usize>()?;
            if threads == 0 {
                return Err("worker count must be positive".into());
            }
            capture(input, panel, output, Precision::Converged, threads)
        }
        _ => Err(
            "usage: probe_precision_stages CONTRAST_DIR PANEL_TSV OUTPUT_DIR [converged [WORKERS]]"
                .into(),
        ),
    }
}
