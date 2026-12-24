use super::*;

#[derive(Clone, Copy)]
struct TrimmedVariance {
    trim: f64,
    scale: f64,
    mean: &'static str,
    residual_square: &'static str,
    variance_mean: &'static str,
    variance: &'static str,
}

impl TrimmedVariance {
    const ALL_SAMPLES: Self = Self {
        trim: 1.0 / 8.0,
        scale: 1.51,
        mean: "Cook's trimmed mean",
        residual_square: "Cook's trimmed residual square",
        variance_mean: "Cook's trimmed variance mean",
        variance: "Cook's trimmed variance",
    };

    fn for_cell(samples: usize) -> Self {
        let (trim, scale) = if samples <= 3 {
            (1.0 / 3.0, 2.04)
        } else if samples <= 23 {
            (1.0 / 4.0, 1.86)
        } else {
            (1.0 / 8.0, 1.51)
        };
        Self {
            trim,
            scale,
            mean: "Cook's trimmed cell mean",
            residual_square: "Cook's trimmed cell residual square",
            variance_mean: "Cook's trimmed cell variance mean",
            variance: "Cook's trimmed cell variance",
        }
    }

    fn evaluate(
        self,
        values: impl Iterator<Item = f64> + Clone,
        sorted: &mut Vec<f64>,
        gene: usize,
    ) -> Result<f64, DeseqError> {
        sorted.clear();
        sorted.extend(values.clone());
        let mean = trimmed_scaled_mean(sorted, self.trim, self.mean)?;
        if let Some(variance) = self.variance_of_sorted(sorted, mean, gene) {
            return variance;
        }
        sorted.clear();
        // Keep the original sample traversal for residual errors before sorting.
        for (sample, value) in values.enumerate() {
            let residual = value - mean;
            sorted.push(
                checked::try_mul(residual, residual)
                    .nonfinite_at(self.residual_square, Some(sample))?,
            );
        }
        sorted.sort_unstable_by(f64::total_cmp);
        self.scaled_mean(sorted, gene)
    }
}

impl TrimmedVariance {
    /// The variance from the values already sorted for their mean.
    ///
    /// Squared residuals fall towards the value nearest the mean and rise from
    /// there. Taking the larger end again and again therefore gives them in
    /// descending order. `None` when one is not finite: the caller then repeats
    /// the calculation in sample order to name the first.
    fn variance_of_sorted(
        self,
        values: &mut Vec<f64>,
        mean: f64,
        gene: usize,
    ) -> Option<Result<f64, DeseqError>> {
        let n = values.len();
        let mut finite = mean.is_finite();
        for value in values.iter_mut() {
            let residual = *value - mean;
            *value = residual * residual;
            finite &= value.is_finite();
        }
        if !finite {
            return None;
        }
        values.resize(2 * n, 0.0);
        let (squares, ascending) = values.split_at_mut(n);
        let (mut low, mut high) = (0, n);
        for target in ascending.iter_mut().rev() {
            let (first, last) = (squares[low], squares[high - 1]);
            let from_low = first > last;
            *target = if from_low { first } else { last };
            low += usize::from(from_low);
            high -= usize::from(!from_low);
        }
        Some(self.scaled_mean(ascending, gene))
    }

    fn scaled_mean(self, ascending: &[f64], gene: usize) -> Result<f64, DeseqError> {
        let mean = trimmed_mean(ascending, self.trim, self.variance_mean)?;
        Ok(checked::try_mul(self.scale, mean).nonfinite_at(self.variance, Some(gene))?)
    }
}

pub(super) fn trimmed_variances(
    normalized_counts: &RowMajorMatrix<f64>,
    groups: &[Vec<usize>],
) -> Result<Vec<f64>, DeseqError> {
    let mut replicated = try_alloc_matrix(groups.len(), 1, "Cook's replicated cells")?;
    replicated.extend(
        groups
            .iter()
            .filter(|group| group.len() >= 3)
            .map(|group| (group.as_slice(), TrimmedVariance::for_cell(group.len()))),
    );
    let samples = normalized_counts.n_cols();
    let mut variances = try_filled_vec(normalized_counts.n_rows(), f64::NAN, "Cook's variances")?;
    let first_error = variances
        .par_iter_mut()
        .zip(normalized_counts.as_slice().par_chunks(samples))
        .enumerate()
        .map_init(
            || None,
            |scratch, (gene, (variance, row))| -> Result<(), DeseqError> {
                let sorted = cooks_row_buffer(scratch, samples)?;
                *variance = if replicated.is_empty() {
                    TrimmedVariance::ALL_SAMPLES.evaluate(row.iter().copied(), sorted, gene)?
                } else {
                    let mut maximum = f64::NEG_INFINITY;
                    for &(group, rule) in &replicated {
                        let values = group.iter().map(|&sample| row[sample]);
                        maximum = maximum.max(rule.evaluate(values, sorted, gene)?);
                    }
                    maximum
                };
                Ok(())
            },
        )
        .find_map_first(Result::err);
    if let Some(error) = first_error {
        return Err(error);
    }
    Ok(variances)
}

/// Sort the values and take [`trimmed_mean`].
fn trimmed_scaled_mean(values: &mut [f64], trim: f64, context: &str) -> Result<f64, DeseqError> {
    values.sort_unstable_by(f64::total_cmp);
    trimmed_mean(values, trim, context)
}

/// Trim the sorted central values without applying R's full-trim median rule.
fn trimmed_mean(values: &[f64], trim: f64, context: &str) -> Result<f64, DeseqError> {
    if values.is_empty() || values.iter().any(|value| value.is_nan()) {
        return Ok(f64::NAN);
    }
    let trim_count = (values.len() as f64 * trim).floor() as usize;
    let end = values.len().saturating_sub(trim_count);
    if trim_count >= end {
        return Ok(f64::NAN);
    }
    Ok(checked::try_mean(&values[trim_count..end]).nonfinite_at(context, None)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merged_squares_equal_sorted_squares() {
        let values = [
            7.5, 0.0, 3.0, 3.0, 120.0, 0.1, 9.0, 3.0, 55.5, 2.0, 0.0, 8.0,
        ];
        for n in 1..=values.len() {
            for rule in [TrimmedVariance::ALL_SAMPLES, TrimmedVariance::for_cell(n)] {
                let mut sorted = Vec::new();
                let merged = rule
                    .evaluate(values[..n].iter().copied(), &mut sorted, 0)
                    .unwrap();
                sorted.clear();
                sorted.extend(&values[..n]);
                let mean = trimmed_scaled_mean(&mut sorted, rule.trim, "mean").unwrap();
                sorted.clear();
                sorted.extend(values[..n].iter().map(|v| (v - mean) * (v - mean)));
                let expected =
                    rule.scale * trimmed_scaled_mean(&mut sorted, rule.trim, "mean").unwrap();
                assert_eq!(merged.to_bits(), expected.to_bits());
            }
        }
    }

    #[test]
    fn an_overflowing_square_names_its_sample() {
        let values = [1.0, 2.0, 1e200, 3.0];
        let error = TrimmedVariance::ALL_SAMPLES
            .evaluate(values.into_iter(), &mut Vec::new(), 0)
            .unwrap_err();
        assert!(matches!(
            error,
            DeseqError::NonFiniteValue { index: Some(0), .. }
        ));
    }
}
