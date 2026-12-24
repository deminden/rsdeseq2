use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use std::fmt::Write as _;
/// Write an assembled DESeq2-shaped result table to a tab-delimited file.
///
/// Gene identifiers are written as the first `gene` column, while statistical
/// columns follow [`DeseqResults::column_names`]. Missing numeric or logical
/// values are written as `NA`, matching R-style result-table exports.
pub fn write_deseq_results_tsv(
    path: impl AsRef<Path>,
    results: &DeseqResults,
) -> Result<(), DeseqError> {
    write_deseq_results_with_row_header_tsv(path, results, "gene", "gene")
}

/// Write a DESeq2 `results(tidy = TRUE)`-style table to a tab-delimited file.
///
/// Row identifiers are written as the first `row` column, matching the tidy
/// result-table shape from DESeq2. Statistical columns follow
/// [`DeseqResults::column_names`], and missing values are written as `NA`.
pub fn write_deseq_results_tidy_tsv(
    path: impl AsRef<Path>,
    results: &DeseqResults,
) -> Result<(), DeseqError> {
    write_deseq_results_with_row_header_tsv(path, results, "row", "row")
}

pub(super) fn write_deseq_results_with_row_header_tsv(
    path: impl AsRef<Path>,
    results: &DeseqResults,
    row_header: &str,
    fallback_prefix: &str,
) -> Result<(), DeseqError> {
    validate_deseq_results_export(results)?;
    let names = results.column_names();
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(std::iter::once(row_header).chain(names.iter().copied()))?;
    write_result_rows(&mut writer, results, &names, fallback_prefix, None)?;
    writer.flush()?;
    Ok(())
}

#[cfg(feature = "cli")]
pub(crate) fn write_contrast_results_tsv(
    path: impl AsRef<Path>,
    tables: impl IntoIterator<Item = Result<(String, DeseqResults), DeseqError>>,
) -> Result<(), DeseqError> {
    let mut writer = TsvWriter::from_path(path)?;
    let mut header = None;
    for table in tables {
        let (label, results) = table?;
        validate_deseq_results_export(&results)?;
        let mut names = results.column_names();
        // A contrast can have only missing p-values while another on the
        // same fit has a nonmissing all-zero comparison. Keep one schema.
        if results
            .independent_filtering
            .as_ref()
            .is_some_and(|f| f.enabled)
            && !names.contains(&"filtered")
        {
            names.push("filtered");
        }
        match &header {
            None => {
                writer.write_record(
                    ["contrast", "gene"]
                        .into_iter()
                        .chain(names.iter().copied()),
                )?;
                header = Some(names.clone());
            }
            Some(columns) if columns != &names => {
                return Err(crate::errors::invalid_options(format!(
                    "result columns for contrast '{label}' differ from the first contrast"
                )));
            }
            Some(_) => {}
        }
        write_result_rows(&mut writer, &results, &names, "gene", Some(&label))?;
    }
    writer.flush()?;
    Ok(())
}

fn write_result_rows(
    writer: &mut TsvWriter,
    results: &DeseqResults,
    names: &[&str],
    fallback_prefix: &str,
    label: Option<&str>,
) -> Result<(), DeseqError> {
    let columns = names
        .iter()
        .map(|name| results.column_view(name))
        .collect::<Vec<_>>();

    writer.write_rows(
        results.rows.len(),
        |row_idx, (fields, fallback): &mut (Vec<String>, String), writer| {
            let row = &results.rows[row_idx];
            let gene = row.gene.as_deref().unwrap_or_else(|| {
                fallback.clear();
                let _ = write!(fallback, "{}{}", fallback_prefix, row_idx + 1);
                fallback
            });
            fields.resize_with(columns.len(), String::new);
            for (column, field) in columns.iter().zip(&mut *fields) {
                format_result_column_value(column, row, row_idx, field);
            }
            writer.write_record(
                label
                    .into_iter()
                    .chain(std::iter::once(gene))
                    .chain(fields.iter().map(String::as_str)),
            )
        },
    )?;
    Ok(())
}

pub(super) fn validate_deseq_results_export(results: &DeseqResults) -> Result<(), DeseqError> {
    for (idx, row) in results.rows.iter().enumerate() {
        if !row.base_mean.is_finite() || row.base_mean < 0.0 {
            return Err(DeseqError::NonFiniteValue {
                context: "result export baseMean".to_string(),
                index: Some(idx),
                value: row.base_mean,
            });
        }
        validate_optional_export_finite(row.log2_fold_change, "result export log2FoldChange", idx)?;
        validate_optional_export_finite(row.lfc_se, "result export lfcSE", idx)?;
        validate_optional_export_finite(row.stat, "result export stat", idx)?;
        validate_optional_export_probability(row.pvalue, "result export pvalue", idx)?;
        validate_optional_export_probability(row.padj, "result export padj", idx)?;
        validate_optional_export_positive(row.dispersion, "result export dispersion", idx)?;
        validate_optional_export_nonnegative(row.max_cooks, "result export maxCooks", idx)?;
    }
    if let Some(columns) = &results.log_probabilities {
        for (name, values) in [
            ("log_pvalue", &columns.log_pvalue),
            ("log_padj", &columns.log_padj),
        ] {
            if values.len() != results.rows.len() {
                return Err(invalid_dimensions(name, results.rows.len(), values.len()));
            }
            if let Some((index, &Some(value))) = values
                .iter()
                .enumerate()
                .find(|(_, value)| value.is_some_and(|p| p.is_nan() || p > 0.0))
            {
                return Err(DeseqError::InvalidPValue {
                    context: name,
                    index,
                    value,
                });
            }
        }
    }
    Ok(())
}

pub(super) fn validate_optional_export_finite(
    value: Option<f64>,
    context: &str,
    idx: usize,
) -> Result<(), DeseqError> {
    if let Some(value) = value
        && !value.is_finite()
    {
        return Err(DeseqError::NonFiniteValue {
            context: context.to_string(),
            index: Some(idx),
            value,
        });
    }
    Ok(())
}

pub(super) fn validate_optional_export_probability(
    value: Option<f64>,
    context: &str,
    idx: usize,
) -> Result<(), DeseqError> {
    if let Some(value) = value
        && (!value.is_finite() || !(0.0..=1.0).contains(&value))
    {
        return Err(invalid_parameter(
            ErrorKind::Options,
            format!("{context} at index {idx}"),
            Requirement::FiniteInUnitInterval,
        ));
    }
    Ok(())
}

pub(super) fn validate_optional_export_positive(
    value: Option<f64>,
    context: &str,
    idx: usize,
) -> Result<(), DeseqError> {
    if let Some(value) = value
        && (!value.is_finite() || value <= 0.0)
    {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            format!("{context} at index {idx}"),
            Requirement::FiniteAndPositive,
        ));
    }
    Ok(())
}

pub(super) fn validate_optional_export_nonnegative(
    value: Option<f64>,
    context: &str,
    idx: usize,
) -> Result<(), DeseqError> {
    if let Some(value) = value
        && (!value.is_finite() || value < 0.0)
    {
        return Err(DeseqError::NonFiniteValue {
            context: context.to_string(),
            index: Some(idx),
            value,
        });
    }
    Ok(())
}

pub(super) fn validate_finite_values(context: &str, values: &[f64]) -> Result<(), DeseqError> {
    for (idx, value) in values.iter().copied().enumerate() {
        if !value.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: context.to_string(),
                index: Some(idx),
                value,
            });
        }
    }
    Ok(())
}

/// Write DESeq2-style result column metadata to a tab-delimited file.
///
/// The output mirrors the `type` and `description` columns available from
/// `mcols(res)`, with an added `name` column for the result-table column name.
pub fn write_deseq_result_column_metadata_tsv(
    path: impl AsRef<Path>,
    results: &DeseqResults,
) -> Result<(), DeseqError> {
    let metadata = results.column_metadata();
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["name", "type", "description"])?;
    for column in metadata {
        writer.write_record([column.name, column.column_type, column.description])?;
    }
    writer.flush()?;
    Ok(())
}

/// Write table-level result metadata to a tab-delimited key/value file.
pub fn write_deseq_result_table_metadata_tsv(
    path: impl AsRef<Path>,
    results: &DeseqResults,
) -> Result<(), DeseqError> {
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["name", "value"])?;
    for entry in results.metadata.scalar_metadata() {
        writer.write_record([entry.name, entry.value])?;
    }
    writer.flush()?;
    Ok(())
}

/// Write Cook's replacement/refit scalar metadata to a tab-delimited key/value file.
pub fn write_cooks_replacement_metadata_tsv(
    path: impl AsRef<Path>,
    refit_plan: &CooksRefitPlan,
) -> Result<(), DeseqError> {
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["name", "value"])?;
    for entry in refit_plan.scalar_metadata() {
        writer.write_record([entry.name, entry.value])?;
    }
    writer.flush()?;
    Ok(())
}

/// Write DESeq2-shaped fit diagnostics to a tab-delimited file.
///
/// The columns follow [`Deseq2McolsDiagnostics::present_column_names`].
/// Missing optional numeric values are written as `NA`; logical values use
/// R-style `TRUE`/`FALSE` strings.
pub fn write_deseq_mcols_diagnostics_tsv(
    path: impl AsRef<Path>,
    gene_names: Option<&[String]>,
    diagnostics: &Deseq2McolsDiagnostics<'_>,
) -> Result<(), DeseqError> {
    let columns: Vec<_> = diagnostics.columns().collect();
    let n_rows = diagnostic_frame_row_count(&columns)?;
    if let Some(names) = gene_names
        && names.len() != n_rows
    {
        return Err(invalid_dimensions(
            "diagnostic gene names",
            n_rows,
            names.len(),
        ));
    }
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(std::iter::once("gene").chain(columns.iter().map(|(name, _)| *name)))?;

    let mut fallback = String::new();
    let mut cells = vec![String::new(); columns.len()];
    for row_idx in 0..n_rows {
        let gene_name = if let Some(names) = gene_names {
            names[row_idx].as_str()
        } else {
            fallback.clear();
            let _ = write!(fallback, "gene{}", row_idx + 1);
            &fallback
        };
        for ((_, values), buffer) in columns.iter().zip(&mut cells) {
            format_diagnostic_column_value(*values, row_idx, buffer);
        }
        writer.write_record(std::iter::once(gene_name).chain(cells.iter().map(String::as_str)))?;
    }
    writer.flush()?;
    Ok(())
}

/// Write DESeq2-style independent-filtering rejection counts.
///
/// The output mirrors `metadata(res)$filterNumRej`, with `theta` and `numRej`
/// columns.
pub fn write_independent_filter_num_rej_tsv(
    path: impl AsRef<Path>,
    filtering: &IndependentFilteringOutput,
) -> Result<(), DeseqError> {
    validate_independent_filtering_export(filtering)?;
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["theta", "numRej"])?;
    for row in filtering.filter_num_rej() {
        writer.write_record([row.theta.to_string(), row.num_rejections.to_string()])?;
    }
    writer.flush()?;
    Ok(())
}

/// Write DESeq2-style independent-filtering lowess metadata.
///
/// The output mirrors `metadata(res)$lo.fit`, with `x` and `y` columns.
pub fn write_independent_filter_lowess_tsv(
    path: impl AsRef<Path>,
    filtering: &IndependentFilteringOutput,
) -> Result<(), DeseqError> {
    validate_independent_filtering_export(filtering)?;
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["x", "y"])?;
    for row in filtering.lowess_fit_table() {
        writer.write_record([row.theta.to_string(), row.fitted_rejections.to_string()])?;
    }
    writer.flush()?;
    Ok(())
}

/// Write scalar DESeq2-style independent-filtering metadata.
///
/// The output contains `name` and `value` columns for scalar entries such as
/// `filterThreshold`, `filterTheta`, and `alpha`.
pub fn write_independent_filter_metadata_tsv(
    path: impl AsRef<Path>,
    filtering: &IndependentFilteringOutput,
) -> Result<(), DeseqError> {
    validate_independent_filtering_export(filtering)?;
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record(["name", "value"])?;
    for entry in filtering.scalar_metadata() {
        writer.write_record([entry.name, entry.value.to_string()])?;
    }
    writer.flush()?;
    Ok(())
}

pub(super) fn validate_independent_filtering_export(
    filtering: &IndependentFilteringOutput,
) -> Result<(), DeseqError> {
    if filtering.theta.len() != filtering.num_rejections.len() {
        return Err(invalid_dimensions(
            "independent-filter numRej rows",
            filtering.theta.len(),
            filtering.num_rejections.len(),
        ));
    }
    for (idx, theta) in filtering.theta.iter().copied().enumerate() {
        if !theta.is_finite() || !(0.0..=1.0).contains(&theta) {
            return Err(DeseqError::InvalidOptions {
                reason: format!("independent-filter theta at index {idx} must be within [0, 1]"),
            });
        }
    }
    if let Some(lowess_fit) = &filtering.lowess_fit {
        if lowess_fit.len() != filtering.theta.len() {
            return Err(invalid_dimensions(
                "independent-filter lowess rows",
                filtering.theta.len(),
                lowess_fit.len(),
            ));
        }
        validate_finite_values("independent-filter lowess export", lowess_fit)?;
    }
    if let Some(selected_index) = filtering.selected_index
        && selected_index >= filtering.theta.len()
    {
        return Err(invalid_dimensions(
            "independent-filter selected index",
            filtering.theta.len().saturating_sub(1),
            selected_index,
        ));
    }
    validate_optional_export_probability(filtering.filter_theta, "independent-filter theta", 0)?;
    validate_optional_export_nonnegative(
        filtering.filter_threshold,
        "independent-filter threshold",
        0,
    )?;
    validate_optional_export_probability(Some(filtering.alpha), "independent-filter alpha", 0)?;
    Ok(())
}
