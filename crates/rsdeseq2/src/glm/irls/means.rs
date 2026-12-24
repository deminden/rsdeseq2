use super::*;
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::dense::{Lu, gemv_to, matmul_to};
use std::collections::HashMap;
// Starting coefficients and stable fitted means.

pub(super) fn initial_beta(x: &DenseMatrix, y: &[f64], nf: &[f64]) -> Result<Vec<f64>, DeseqError> {
    let mut beta = try_zero_vector(x.ncols(), "IRLS starting coefficients")?;
    let mut response = try_alloc_matrix(y.len(), 1, "IRLS starting response")?;
    InitialBeta::least_squares(x)?.initialize(y, nf, &mut response, &mut beta)?;
    Ok(beta)
}

/// Natural-log starting coefficients for IRLS.
pub(super) enum InitialBeta {
    /// Full-rank design (`qr(x)$rank == ncol(x)`): least squares on
    /// `log(normalized count + 0.1)`.
    LeastSquares { transpose: DenseMatrix, lu: Lu },
    /// Rank-deficient design with an `Intercept` column: that coefficient
    /// starts at `log(rowMeans(normalized counts))`, the others at 0.
    LogBaseMeanIntercept(usize),
    /// Rank-deficient design without an intercept: every coefficient is 1.
    Ones,
}

impl InitialBeta {
    pub(super) fn for_design(design: &DesignMatrix, x: &DenseMatrix) -> Result<Self, DeseqError> {
        if design.rank()? == design.n_coefficients() {
            return Self::least_squares(x);
        }
        let intercept = design.coefficient_names().and_then(|names| {
            names
                .iter()
                .position(|name| name == "Intercept" || name == "(Intercept)")
        });
        Ok(intercept.map_or(Self::Ones, Self::LogBaseMeanIntercept))
    }

    fn least_squares(x: &DenseMatrix) -> Result<Self, DeseqError> {
        let coefficients = x.ncols();
        let mut transpose =
            try_zero_matrix(coefficients, x.nrows(), "IRLS starting design transpose")?;
        x.transpose_to(&mut transpose)?;
        let mut crossproduct = try_zero_matrix(
            coefficients,
            coefficients,
            "IRLS starting design crossproduct",
        )?;
        matmul_to(&transpose, x, &mut crossproduct)?;
        let lu = Lu::new(crossproduct)?;
        Ok(Self::LeastSquares { transpose, lu })
    }

    pub(super) fn initialize(
        &self,
        y: &[f64],
        nf: &[f64],
        response: &mut Vec<f64>,
        beta: &mut [f64],
    ) -> Result<(), DeseqError> {
        match self {
            Self::LeastSquares { transpose, lu } => {
                response.clear();
                for (count, factor) in y.iter().copied().zip(nf.iter().copied()) {
                    validate_positive_finite(factor, "normalization factor", 0)?;
                    response.push((count / factor + 0.1).ln_p());
                }
                gemv_to(transpose, response, beta)?;
                if !lu.solve_in_place(beta) {
                    beta.fill(0.0);
                }
            }
            Self::Ones => beta.fill(1.0),
            Self::LogBaseMeanIntercept(intercept) => {
                let mut total = 0.0;
                for (count, factor) in y.iter().copied().zip(nf.iter().copied()) {
                    validate_positive_finite(factor, "normalization factor", 0)?;
                    total += count / factor;
                }
                beta.fill(0.0);
                beta[*intercept] = (total / y.len() as f64).ln_p();
            }
        }
        Ok(())
    }
}

#[cfg(test)]
pub(super) fn fitted_mu(
    x: &DenseMatrix,
    beta: &[f64],
    nf: &[f64],
    min_mu: f64,
) -> Result<Vec<f64>, DeseqError> {
    fitted_mu_impl(x, beta, nf, Some(min_mu))
}

#[cfg(test)]
pub(super) fn fitted_mu_log2_unfloored(
    x: &DenseMatrix,
    beta: &[f64],
    nf: &[f64],
) -> Result<Vec<f64>, DeseqError> {
    let mut output = vec![0.0; x.nrows()];
    fitted_mu_log2_unfloored_into(x, beta, nf, &mut output)?;
    Ok(output)
}

pub(super) fn fitted_mu_log2_unfloored_into(
    x: &DenseMatrix,
    beta: &[f64],
    nf: &[f64],
    output: &mut [f64],
) -> Result<(), DeseqError> {
    if beta.len() != x.ncols() {
        return Err(invalid_dimensions(
            "log2 beta coefficients",
            x.ncols(),
            beta.len(),
        ));
    }
    for (sample, value) in output.iter_mut().enumerate() {
        validate_positive_finite(nf[sample], "normalization factor", sample)?;
        let eta = checked_row_dot_slice(x, sample, beta)
            .nonfinite_at("optim fallback linear predictor", Some(sample))?;
        let mu = nf[sample] * 2.0_f64.powf_p(eta);
        if !mu.is_finite() || mu <= 0.0 {
            return Err(DeseqError::NonFiniteValue {
                context: "optim fallback fitted mean".to_string(),
                index: Some(sample),
                value: mu,
            });
        }
        *value = mu;
    }
    Ok(())
}

#[cfg(test)]
pub(super) fn fitted_mu_impl(
    x: &DenseMatrix,
    beta: &[f64],
    nf: &[f64],
    min_mu: Option<f64>,
) -> Result<Vec<f64>, DeseqError> {
    let mut output = Vec::with_capacity(x.nrows());
    fitted_mu_into(
        x,
        beta,
        nf,
        min_mu,
        None,
        SharedMeans::default(),
        &mut output,
    )?;
    Ok(output)
}

/// Samples with equal design rows, which have equal linear predictors.
pub(super) struct SharedPredictors {
    /// The first sample of every distinct design row.
    samples: Vec<usize>,
    /// The distinct row of every sample.
    rows: Vec<usize>,
}

impl SharedPredictors {
    /// `None` when at most a quarter of the predictors would be saved.
    pub(super) fn new(design: &DesignMatrix) -> Option<Self> {
        let columns = design.n_coefficients();
        if columns == 0 {
            return None;
        }
        let mut distinct = HashMap::new();
        let mut samples = Vec::new();
        let rows: Vec<usize> = design
            .matrix()
            .as_slice()
            .chunks_exact(columns)
            .enumerate()
            .map(|(sample, row)| {
                let key: Vec<u64> = row.iter().map(|value| value.to_bits()).collect();
                *distinct.entry(key).or_insert_with(|| {
                    samples.push(sample);
                    samples.len() - 1
                })
            })
            .collect();
        (samples.len() <= rows.len() / 4 * 3).then_some(Self { samples, rows })
    }

    /// The predictors of the distinct rows, or `None` if one is not finite.
    fn evaluate(&self, x: &DenseMatrix, beta: &[f64], values: &mut Vec<f64>) -> Option<()> {
        values.clear();
        for &sample in &self.samples {
            values.push(checked_row_dot_vector(x, sample, beta).ok()?);
        }
        Some(())
    }
}

pub(super) fn shared_mean_rows(design: &DesignMatrix, offsets: &[f64]) -> Option<Vec<usize>> {
    let columns = design.n_coefficients();
    if columns == 0 {
        return None;
    }
    let mut representatives = HashMap::new();
    let mut repeated = false;
    let rows = design
        .matrix()
        .as_slice()
        .chunks_exact(columns)
        .zip(offsets)
        .enumerate()
        .map(|(sample, (row, offset))| {
            let key = (
                offset.to_bits(),
                row.iter().map(|value| value.to_bits()).collect::<Vec<_>>(),
            );
            let representative = *representatives.entry(key).or_insert(sample);
            repeated |= representative != sample;
            representative
        })
        .collect();
    repeated.then_some(rows)
}

/// What fitted means of one row can share between samples.
#[derive(Default)]
pub(super) struct SharedMeans<'a> {
    /// First sample for each repeated design and size-factor pair.
    pub(super) rows: Option<&'a [usize]>,
    pub(super) predictors: Option<Predictors<'a>>,
}

/// How to calculate linear predictors, with scratch space for them.
pub(super) enum Predictors<'a> {
    /// Once for every distinct design row.
    Repeated(&'a SharedPredictors, &'a mut Vec<f64>),
    /// For every sample.
    Separate(&'a SeparateColumns, &'a mut Vec<f64>),
}

/// What the linear predictors of a design need.
pub(super) enum DesignRows {
    Repeated(SharedPredictors),
    Separate(SeparateColumns),
}

impl DesignRows {
    pub(super) fn new(design: &DesignMatrix, x: &DenseMatrix) -> Self {
        match SharedPredictors::new(design) {
            Some(rows) => Self::Repeated(rows),
            None => Self::Separate(SeparateColumns::new(x)),
        }
    }
}

/// The columns of a design without repeated rows.
pub(super) struct SeparateColumns {
    /// The samples with a nonzero value, for columns with few of them.
    nonzero: Vec<Option<Vec<usize>>>,
}

impl SeparateColumns {
    pub(super) fn new(x: &DenseMatrix) -> Self {
        let nonzero = (0..x.ncols())
            .map(|col| {
                let samples = x.column(col).iter().enumerate();
                let nonzero: Vec<usize> = samples
                    .filter(|&(_, &value)| value != 0.0)
                    .map(|(sample, _)| sample)
                    .collect();
                (nonzero.len() < x.nrows() / 4).then_some(nonzero)
            })
            .collect();
        Self { nonzero }
    }

    /// The predictors of all samples, `checked_row_dot_vector` of every row.
    ///
    /// A zero product leaves a sum as it is. Returns `false` when a predictor
    /// is not finite.
    pub(super) fn evaluate(&self, x: &DenseMatrix, beta: &[f64], values: &mut Vec<f64>) -> bool {
        let samples = x.nrows();
        values.clear();
        values.resize(2 * samples, 0.0);
        let (sums, scales) = values.split_at_mut(samples);
        let mut finite = true;
        let mut add = |sum: &mut f64, scale: &mut f64, value: f64| {
            let size = value.abs();
            finite &= size <= f64::MAX;
            // The larger of the scale and the value becomes the scale.
            let grows = size > *scale;
            let rescaled = *sum * (*scale / size);
            let before = if grows { rescaled } else { *sum };
            let next_scale = if grows { size } else { *scale };
            let next = before + value / next_scale;
            *sum = if size > 0.0 { next } else { *sum };
            *scale = next_scale;
        };
        for ((col, &coefficient), nonzero) in beta.iter().enumerate().zip(&self.nonzero) {
            let column = x.column(col);
            if let Some(nonzero) = nonzero {
                for &sample in nonzero {
                    let value = column[sample] * coefficient;
                    add(&mut sums[sample], &mut scales[sample], value);
                }
            } else {
                for ((sum, scale), design) in sums.iter_mut().zip(&mut *scales).zip(column) {
                    add(sum, scale, design * coefficient);
                }
            }
        }
        // A coefficient that is not finite reaches zero design values too.
        finite &= beta.iter().all(|value| value.is_finite());
        for (sum, scale) in sums.iter_mut().zip(&*scales) {
            *sum *= scale;
            finite &= sum.abs() <= f64::MAX;
        }
        values.truncate(samples);
        finite
    }
}

pub(super) fn fitted_mu_into(
    x: &DenseMatrix,
    beta: &[f64],
    nf: &[f64],
    min_mu: Option<f64>,
    log_nf: Option<&[f64]>,
    shared: SharedMeans<'_>,
    output: &mut Vec<f64>,
) -> Result<(), DeseqError> {
    output.clear();
    // Without them, the loop below reports the first sample that fails.
    let predictors = match shared.predictors {
        Some(Predictors::Repeated(shared, values)) => shared
            .evaluate(x, beta, values)
            .map(|()| (Some(shared.rows.as_slice()), values.as_slice())),
        Some(Predictors::Separate(columns, values)) => columns
            .evaluate(x, beta, values)
            .then_some((None, values.as_slice())),
        None => None,
    };
    if let (Some((rows, values)), Some(log_nf), None) = (predictors, log_nf, shared.rows)
        && !crate::numeric_profile().uses_host_libm()
        && nf
            .iter()
            .fold(true, |valid, &nf| valid & (nf > 0.0) & (nf <= f64::MAX))
    {
        let floor = min_mu.unwrap_or(0.0);
        let mean = |eta: f64, log_factor: &f64| {
            let log_mu = log_factor + eta;
            let mu = if log_mu >= LN_MAX {
                f64::MAX
            } else if log_mu <= LN_MIN_POSITIVE {
                f64::MIN_POSITIVE
            } else {
                libm::exp(log_mu)
            };
            mu.max(floor)
        };
        match rows {
            Some(rows) => output.extend(
                rows.iter()
                    .zip(log_nf)
                    .map(|(&row, log_factor)| mean(values[row], log_factor)),
            ),
            None => output.extend(
                values
                    .iter()
                    .zip(log_nf)
                    .map(|(&eta, log_factor)| mean(eta, log_factor)),
            ),
        }
        if output.iter().fold(true, |valid, &mu| valid & (mu > 0.0)) {
            return Ok(());
        }
        output.clear();
    }
    let value = |sample, factor| -> Result<f64, DeseqError> {
        validate_positive_finite(factor, "normalization factor", sample)?;
        let eta = match predictors {
            Some((rows, values)) => values[rows.map_or(sample, |rows| rows[sample])],
            None => checked_row_dot_vector(x, sample, beta)
                .nonfinite_at("IRLS linear predictor", Some(sample))?,
        };
        let log_factor = log_nf.map(|values| values[sample]);
        let mu = finite_scaled_exp_with_log(factor, eta, log_factor)
            .nonfinite_at("IRLS fitted mean", Some(sample))?;
        if mu <= 0.0 {
            return Err(DeseqError::NonFiniteValue {
                context: "IRLS fitted mean".to_string(),
                index: Some(sample),
                value: mu,
            });
        }
        Ok(min_mu.map_or(mu, |min_mu| mu.max(min_mu)))
    };
    let samples = nf.iter().copied().take(x.nrows()).enumerate();
    if let Some(rows) = shared.rows {
        for ((sample, factor), &representative) in samples.zip(rows) {
            let mean = if representative < sample {
                output[representative]
            } else {
                value(sample, factor)?
            };
            output.push(mean);
        }
    } else {
        for (sample, factor) in samples {
            output.push(value(sample, factor)?);
        }
    }
    Ok(())
}

pub(super) fn checked_row_dot_slice(x: &DenseMatrix, row: usize, beta: &[f64]) -> checked::Checked {
    let mut sum = 0.0;
    for col in 0..x.ncols() {
        sum = x[(row, col)].mul_add(beta[col], sum);
        if !sum.is_finite() {
            return checked::reject(sum);
        }
    }
    Ok(sum)
}

pub(super) fn checked_row_dot_vector(
    x: &DenseMatrix,
    row: usize,
    beta: &[f64],
) -> checked::Checked {
    let mut sum = ScaledSum::default();
    for col in 0..x.ncols() {
        sum.add(checked::try_mul(x[(row, col)], beta[col])?)?;
    }
    sum.finish()
}

#[derive(Default)]
pub(super) struct ScaledSum {
    scale: f64,
    normalized_sum: f64,
}

impl ScaledSum {
    fn add(&mut self, value: f64) -> Result<(), checked::NonFinite> {
        if !value.is_finite() {
            checked::reject(value)?;
        }
        let abs = value.abs();
        if abs == 0.0 {
            return Ok(());
        }
        if self.scale == 0.0 {
            self.scale = abs;
            self.normalized_sum = value / abs;
            return Ok(());
        }
        if abs > self.scale {
            let rescaled = self.normalized_sum * (self.scale / abs);
            self.normalized_sum = checked::try_add(rescaled, value / abs)?;
            self.scale = abs;
        } else {
            self.normalized_sum = checked::try_add(self.normalized_sum, value / self.scale)?;
        }
        Ok(())
    }

    fn finish(self) -> checked::Checked {
        if self.scale == 0.0 {
            return Ok(0.0);
        }
        checked::try_mul(self.normalized_sum, self.scale)
    }
}

/// `ln(f64::MAX)`.
const LN_MAX: f64 = 709.782_712_893_384;
/// `ln(f64::MIN_POSITIVE)`.
const LN_MIN_POSITIVE: f64 = -708.396_418_532_264_1;

#[inline]
pub(super) fn finite_scaled_exp_with_log(
    factor: f64,
    eta: f64,
    log_factor: Option<f64>,
) -> checked::Checked {
    if !factor.is_finite() || factor <= 0.0 {
        return checked::reject(factor);
    }
    if !eta.is_finite() {
        return checked::reject(eta);
    }
    let log_mu = log_factor.unwrap_or_else(|| factor.ln_p()) + eta;
    if log_mu >= LN_MAX {
        return Ok(f64::MAX);
    }
    if log_mu <= LN_MIN_POSITIVE {
        return Ok(f64::MIN_POSITIVE);
    }
    let mu = log_mu.exp_p();
    if mu.is_finite() && mu > 0.0 {
        Ok(mu)
    } else {
        checked::reject(mu)
    }
}

#[cfg(test)]
#[test]
fn exponent_limits_are_the_logarithms_of_the_range() {
    assert_eq!(LN_MAX.to_bits(), f64::MAX.ln_p().to_bits());
    assert_eq!(
        LN_MIN_POSITIVE.to_bits(),
        f64::MIN_POSITIVE.ln_p().to_bits()
    );
}
