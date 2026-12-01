use super::*;
use crate::results::{DeseqResultRow, ResultColumnView};
use std::fmt::Write as _;
pub(super) fn diagnostic_frame_row_count(
    columns: &[(&str, DiagnosticColumnView<'_>)],
) -> Result<usize, DeseqError> {
    let Some((_, first)) = columns.first() else {
        return Ok(0);
    };
    let expected = first.len();
    for (name, values) in columns.iter().skip(1) {
        let actual = values.len();
        if actual != expected {
            return Err(invalid_dimensions(
                format!("diagnostic column {name}"),
                expected,
                actual,
            ));
        }
    }
    Ok(expected)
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
    values: DiagnosticColumnView<'_>,
    row_idx: usize,
    buffer: &mut String,
) {
    buffer.clear();
    match values {
        DiagnosticColumnView::Numeric(values) => {
            format_result_number(Some(values[row_idx]), buffer);
        }
        DiagnosticColumnView::OptionalNumeric(values) => {
            format_result_number(values[row_idx], buffer);
        }
        DiagnosticColumnView::Integer(values) => {
            let _ = write!(buffer, "{}", values[row_idx]);
        }
        DiagnosticColumnView::Logical(values) => {
            buffer.push_str(if values[row_idx] { "TRUE" } else { "FALSE" });
        }
    }
}
