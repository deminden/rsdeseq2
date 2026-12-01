use super::*;
use rcompat_numeric::math::dense::dot;
use rcompat_numeric::math::dense::householder::{reduce_column, reflect_with_sign};

/// Buffers for the augmented QR and its projections into observation space.
#[derive(Default)]
pub(super) struct ConvergedCovarianceScratch {
    qr: DenseMatrix,
    projections: DenseMatrix,
    covariance: DenseMatrix,
    diagonal: Vec<f64>,
    sqrt_weights: Vec<f64>,
}

impl ConvergedCovarianceScratch {
    pub(super) fn covariance(
        &mut self,
        design: &DenseMatrix,
        weights: &[f64],
        ridge: &[f64],
    ) -> Result<Option<FitCovariance<'_>>, DeseqError> {
        let n = design.nrows();
        let p = design.ncols();
        let rows = n
            .checked_add(p)
            .ok_or_else(|| invalid_dimensions("Converged covariance rows", usize::MAX - p, n))?;
        if self.qr.shape() != (rows, p) {
            *self = Self {
                qr: try_zero_matrix(rows, p, "Converged covariance augmented design")?,
                projections: try_zero_matrix(rows, p, "Converged covariance projections")?,
                covariance: try_zero_matrix(p, p, "Converged covariance")?,
                diagonal: try_filled_vec(p, 0.0, "Converged covariance QR diagonal")?,
                sqrt_weights: try_filled_vec(n, 0.0, "Converged covariance weight scales")?,
            };
        }
        for (root, weight) in self.sqrt_weights.iter_mut().zip(weights) {
            *root = weight.sqrt();
        }
        for (column, &penalty) in ridge.iter().enumerate() {
            let weighted = self.qr.column_mut(column);
            for ((value, &x), &root) in weighted[..n]
                .iter_mut()
                .zip(design.column(column))
                .zip(&self.sqrt_weights)
            {
                *value = x * root;
            }
            weighted[n..].fill(0.0);
            weighted[n + column] = penalty.sqrt();
        }
        for (column, diagonal) in self.diagonal.iter_mut().enumerate() {
            *diagonal = reduce_column(&mut self.qr, column);
            if *diagonal == 0.0 || !diagonal.is_finite() {
                return Ok(None);
            }
        }

        for column in 0..p {
            let projection = self.projections.column_mut(column);
            projection.fill(0.0);
            // R transposed is lower triangular. Earlier entries are zero up
            // to the nonzero in the right-hand side.
            projection[column] = self.diagonal[column].abs().recip();
            for row in column + 1..p {
                let residual = projection[column..row]
                    .iter()
                    .zip(&self.qr.column(row)[column..row])
                    .fold(0.0, |sum, (&solution, &entry)| {
                        (-solution).mul_add(entry, sum)
                    });
                projection[row] = residual / self.diagonal[row].abs();
            }
            for (step, &diagonal) in self.diagonal.iter().enumerate().rev() {
                reflect_with_sign(
                    &self.qr.column(step)[step..],
                    &mut projection[step..],
                    diagonal.signum(),
                );
            }
        }
        for column in 0..p {
            for row in 0..=column {
                let value = dot(
                    &self.projections.column(row)[..n],
                    &self.projections.column(column)[..n],
                );
                if !value.is_finite() {
                    return Ok(None);
                }
                self.covariance[(row, column)] = value;
                self.covariance[(column, row)] = value;
            }
        }
        Ok(Some(FitCovariance::Full(&self.covariance)))
    }
}
