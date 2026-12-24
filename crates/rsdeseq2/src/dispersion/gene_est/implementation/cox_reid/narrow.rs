//! Crossproducts of designs with up to four columns.

use super::*;
use crate::matrix::try_filled_vec;

/// Working weights and crossproduct at the last dispersion.
///
/// The line search takes the slope where it has just evaluated the objective,
/// and both need them.
#[derive(Default)]
pub(super) struct NarrowCrossproduct {
    products: DistinctProducts,
    /// Whether the products are known to belong to the current design.
    current: bool,
    alpha: Option<f64>,
    weights: Vec<f64>,
    /// One sum for every distinct product.
    xtwx: [f64; 10],
}

impl NarrowCrossproduct {
    /// Forget the previous gene.
    pub(super) fn clear(&mut self) {
        self.alpha = None;
        self.current = false;
    }
}

/// The products of design columns, one row per sample, each distinct one once.
///
/// A group indicator equals its square and its product with the intercept, so
/// most designs need fewer sums than their crossproduct has entries.
#[derive(Default)]
struct DistinctProducts {
    /// The design they were made from.
    rows: Vec<f64>,
    columns: usize,
    /// Values per sample, padded with zeros to an even number.
    width: usize,
    values: Vec<f64>,
    /// The sum of every entry of the upper triangle, by rows.
    entries: Vec<usize>,
}

impl DistinctProducts {
    /// Make the products of `design` unless these already are.
    fn prepare(&mut self, design: &DesignMatrix) -> Result<(), DeseqError> {
        const CONTEXT: &str = "Cox-Reid design products";
        let rows = design.matrix().as_slice();
        let columns = design.n_coefficients();
        if self.columns == columns && self.rows == rows {
            return Ok(());
        }
        *self = Self::default();
        let samples = design.n_samples();
        let mut distinct: Vec<Vec<f64>> = Vec::new();
        for left in 0..columns {
            for right in left..columns {
                let mut product = try_alloc_matrix(samples, 1, CONTEXT)?;
                product.extend(rows.chunks_exact(columns).map(|row| row[left] * row[right]));
                let known = distinct.iter().position(|other| *other == product);
                self.entries.push(known.unwrap_or(distinct.len()));
                if known.is_none() {
                    distinct.push(product);
                }
            }
        }
        self.width = distinct.len().next_multiple_of(2);
        self.values = try_filled_vec(samples * self.width, 0.0, CONTEXT)?;
        for (column, product) in distinct.iter().enumerate() {
            for (sample, value) in product.iter().enumerate() {
                self.values[sample * self.width + column] = *value;
            }
        }
        self.rows = try_alloc_matrix(samples, columns, CONTEXT)?;
        self.rows.extend_from_slice(rows);
        self.columns = columns;
        Ok(())
    }

    fn sums(&self, weights: &[f64], transform: impl Fn(f64) -> f64) -> [f64; 10] {
        match self.width {
            2 => self.sums_of::<2>(weights, transform),
            4 => self.sums_of::<4>(weights, transform),
            6 => self.sums_of::<6>(weights, transform),
            8 => self.sums_of::<8>(weights, transform),
            _ => self.sums_of::<10>(weights, transform),
        }
    }

    fn sums_of<const WIDTH: usize>(
        &self,
        weights: &[f64],
        transform: impl Fn(f64) -> f64,
    ) -> [f64; 10] {
        let mut sums = [0.0; WIDTH];
        for (products, &weight) in self.values.as_chunks::<WIDTH>().0.iter().zip(weights) {
            let weight = transform(weight);
            for (sum, product) in sums.iter_mut().zip(products) {
                *sum += product * weight;
            }
        }
        let mut all = [0.0; 10];
        all[..WIDTH].copy_from_slice(&sums);
        all
    }

    fn store(&self, sums: &[f64; 10], matrix: &mut DenseMatrix) {
        let columns = matrix.ncols();
        let mut entries = self.entries.iter();
        for left in 0..columns {
            for (right, &entry) in (left..columns).zip(&mut entries) {
                matrix[(left, right)] = sums[entry];
                matrix[(right, left)] = sums[entry];
            }
        }
    }
}

/// Fill the crossproduct, and its derivative if asked.
///
/// Every entry is summed in sample order. A product with a zero design value
/// leaves its sum unchanged, so none is skipped. Returns `false`, with the
/// matrices unspecified, when a mean or a sum is unusable; the general path
/// then finds the first failure.
pub(super) fn fill<const DERIVATIVE: bool>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    state: &mut NarrowCrossproduct,
    matrices: &mut CoxReidDesignMatrices,
) -> Result<bool, DeseqError> {
    let finite = |sums: &[f64; 10]| sums.iter().all(|sum| sum.is_finite());
    let columns = design.n_coefficients();
    if !(1..=4).contains(&columns) {
        return Ok(false);
    }
    matrices.prepare::<DERIVATIVE, false>(columns)?;
    if !state.current {
        state.products.prepare(design)?;
        state.current = true;
    }
    if state.alpha != Some(alpha) {
        state.alpha = None;
        if !working_weights(mu, alpha, &mut state.weights) {
            return Ok(false);
        }
        state.xtwx = state.products.sums(&state.weights, |weight| weight);
        if !finite(&state.xtwx) {
            return Ok(false);
        }
        state.alpha = Some(alpha);
    }
    state.products.store(&state.xtwx, &mut matrices.xtwx);
    if DERIVATIVE {
        let sums = state
            .products
            .sums(&state.weights, |weight| -(weight * weight));
        if !finite(&sums) {
            return Ok(false);
        }
        state.products.store(&sums, &mut matrices.d_xtwx);
    }
    Ok(true)
}

/// The weights of `cox_reid_weight_terms_for_order`. Returns `false` when a
/// mean is not positive or its product with `alpha` is not finite.
fn working_weights(mu: &[f64], alpha: f64, weights: &mut Vec<f64>) -> bool {
    let shape = alpha.recip();
    weights.clear();
    weights.extend(mu.iter().map(|&mu| {
        let product = mu * alpha;
        product * (1.0 + product).recip() * shape
    }));
    means_within(mu, f64::MAX / alpha.max(1.0))
}
