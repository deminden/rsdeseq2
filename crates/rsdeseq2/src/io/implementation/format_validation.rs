use super::*;
use crate::results::{DeseqResultRow, ResultColumnView};
use std::fmt::Write as _;
pub(super) fn diagnostic_frame_row_count(
    columns: &[Deseq2McolsDiagnosticColumn],
) -> Result<usize, DeseqError> {
    let Some(first) = columns.first() else {
        return Ok(0);
    };
    let expected = diagnostic_column_len(first);
    for column in columns.iter().skip(1) {
        let actual = diagnostic_column_len(column);
        if actual != expected {
            return Err(invalid_dimensions(
                format!("diagnostic column {}", column.name),
                expected,
                actual,
            ));
        }
    }
    Ok(expected)
}

pub(super) fn diagnostic_column_len(column: &Deseq2McolsDiagnosticColumn) -> usize {
    match &column.values {
        Deseq2McolsDiagnosticValues::Numeric(values) => values.len(),
        Deseq2McolsDiagnosticValues::OptionalNumeric(values) => values.len(),
        Deseq2McolsDiagnosticValues::Integer(values) => values.len(),
        Deseq2McolsDiagnosticValues::Logical(values) => values.len(),
    }
}

pub(super) fn format_result_column_value(
    values: &ResultColumnView<'_>,
    row: &DeseqResultRow,
    row_idx: usize,
    buffer: &mut String,
) {
    buffer.clear();
    match values {
        ResultColumnView::Numeric(select) => format_result_number(select(row), buffer),
        ResultColumnView::Logical(select) => buffer.push_str(match select(row) {
            Some(true) => "TRUE",
            Some(false) => "FALSE",
            None => "NA",
        }),
        ResultColumnView::LogProbability(values) => {
            let value = values.get(row_idx).copied().flatten();
            if value == Some(f64::NEG_INFINITY) {
                buffer.push_str("-Inf");
            } else {
                format_result_number(value, buffer);
            }
        }
    }
}

fn format_result_number(value: Option<f64>, buffer: &mut String) {
    match value.filter(|value| value.is_finite()) {
        Some(value) => {
            // Formatting into a String is infallible.
            let _ = write!(buffer, "{value}");
        }
        None => buffer.push_str("NA"),
    }
}

pub(super) fn format_diagnostic_column_value(
    values: &Deseq2McolsDiagnosticValues,
    row_idx: usize,
) -> String {
    match values {
        Deseq2McolsDiagnosticValues::Numeric(values) => values
            .get(row_idx)
            .copied()
            .filter(|value| value.is_finite())
            .map(|value| value.to_string())
            .unwrap_or_else(|| "NA".to_string()),
        Deseq2McolsDiagnosticValues::OptionalNumeric(values) => values
            .get(row_idx)
            .copied()
            .flatten()
            .filter(|value| value.is_finite())
            .map(|value| value.to_string())
            .unwrap_or_else(|| "NA".to_string()),
        Deseq2McolsDiagnosticValues::Integer(values) => values
            .get(row_idx)
            .map(|value| value.to_string())
            .unwrap_or_else(|| "NA".to_string()),
        Deseq2McolsDiagnosticValues::Logical(values) => values
            .get(row_idx)
            .map(|value| {
                if *value {
                    "TRUE".to_string()
                } else {
                    "FALSE".to_string()
                }
            })
            .unwrap_or_else(|| "NA".to_string()),
    }
}
