//! Crossproducts of designs with up to sixteen columns.

use super::*;
use crate::matrix::try_filled_vec;

/// Columns summed together: as many as the vector registers hold.
const TILE: usize = 12;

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
    xtwx: Vec<f64>,
    d_xtwx: Vec<f64>,
    d2_xtwx: Vec<f64>,
    /// Whether `d_xtwx` belongs to `alpha` too.
    has_derivative: bool,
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
    /// Products with many nonzero values: tiles of up to [`TILE`] columns,
    /// each with one row per sample and an even number of columns.
    values: Vec<f64>,
    /// The nonzero values of the others with their sums, by sample.
    sparse: Vec<(u32, f64)>,
    /// Where the sparse values of every sample end. Empty without any.
    ends: Vec<u32>,
    sums: usize,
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
        let mut entries = Vec::new();
        for left in 0..columns {
            for right in left..columns {
                let mut product = try_alloc_matrix(samples, 1, CONTEXT)?;
                product.extend(rows.chunks_exact(columns).map(|row| row[left] * row[right]));
                let known = distinct.iter().position(|other| *other == product);
                entries.push(known.unwrap_or(distinct.len()));
                if known.is_none() {
                    distinct.push(product);
                }
            }
        }
        let filled = |product: &Vec<f64>| product.iter().filter(|&&value| value != 0.0).count();
        let (dense, sparse): (Vec<usize>, Vec<usize>) = (0..distinct.len())
            .partition(|&index| distinct.len() <= TILE || filled(&distinct[index]) >= samples / 4);
        let width = dense.len().next_multiple_of(2);
        self.sums = width + sparse.len();
        self.values = try_filled_vec(samples * width, 0.0, CONTEXT)?;
        for (tile, products) in dense.chunks(TILE).enumerate() {
            let columns = products.len().next_multiple_of(2);
            let values = &mut self.values[tile * TILE * samples..];
            for (column, &product) in products.iter().enumerate() {
                for (row, &value) in values.chunks_exact_mut(columns).zip(&distinct[product]) {
                    row[column] = value;
                }
            }
        }
        if sparse.iter().any(|&index| filled(&distinct[index]) > 0) {
            let mut columns: Vec<_> = sparse.iter().map(|&index| distinct[index].iter()).collect();
            for _ in 0..samples {
                for (position, column) in columns.iter_mut().enumerate() {
                    let value = column.next().copied().unwrap_or(0.0);
                    if value != 0.0 {
                        self.sparse.push(((width + position) as u32, value));
                    }
                }
                self.ends.push(self.sparse.len() as u32);
            }
        }
        // Where the sum of every distinct product goes.
        let mut position = vec![0; distinct.len()];
        for (sum, &index) in dense.iter().enumerate() {
            position[index] = sum;
        }
        for (sum, &index) in sparse.iter().enumerate() {
            position[index] = width + sum;
        }
        self.entries = entries.into_iter().map(|index| position[index]).collect();
        self.rows = try_alloc_matrix(samples, columns, CONTEXT)?;
        self.rows.extend_from_slice(rows);
        self.columns = columns;
        Ok(())
    }

    fn sum(&self, weights: &[f64], transform: impl Fn(f64) -> f64 + Copy, sums: &mut Vec<f64>) {
        sums.clear();
        for tile in self.values.chunks(TILE * weights.len()) {
            match tile.len() / weights.len() {
                2 => sums.extend(tile_sums::<2>(tile, weights, transform)),
                4 => sums.extend(tile_sums::<4>(tile, weights, transform)),
                6 => sums.extend(tile_sums::<6>(tile, weights, transform)),
                8 => sums.extend(tile_sums::<8>(tile, weights, transform)),
                10 => sums.extend(tile_sums::<10>(tile, weights, transform)),
                _ => sums.extend(tile_sums::<TILE>(tile, weights, transform)),
            }
        }
        sums.resize(self.sums, 0.0);
        let mut start = 0;
        for (&end, &weight) in self.ends.iter().zip(weights) {
            let weight = transform(weight);
            for &(sum, product) in &self.sparse[start..end as usize] {
                sums[sum as usize] += product * weight;
            }
            start = end as usize;
        }
    }

    fn store(&self, sums: &[f64], matrix: &mut DenseMatrix) {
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

fn tile_sums<const COLUMNS: usize>(
    values: &[f64],
    weights: &[f64],
    transform: impl Fn(f64) -> f64,
) -> [f64; COLUMNS] {
    let mut sums = [0.0; COLUMNS];
    for (products, &weight) in values.as_chunks::<COLUMNS>().0.iter().zip(weights) {
        let weight = transform(weight);
        for (sum, product) in sums.iter_mut().zip(products) {
            *sum += product * weight;
        }
    }
    sums
}

/// Fill the crossproduct, and its derivatives if asked.
///
/// Every entry is summed in sample order. A product with a zero design value
/// leaves its sum unchanged, so none is skipped. Returns `false`, with the
/// matrices unspecified, when a mean or a sum is unusable; the general path
/// then finds the first failure.
pub(super) fn fill<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    state: &mut NarrowCrossproduct,
    matrices: &mut CoxReidDesignMatrices,
) -> Result<bool, DeseqError> {
    let finite = |sums: &[f64]| sums.iter().all(|sum| sum.is_finite());
    let columns = design.n_coefficients();
    // Bound the products every worker holds.
    if columns == 0 || mu.is_empty() || design.n_samples() * columns * (columns + 1) / 2 > 200_000 {
        return Ok(false);
    }
    matrices.prepare::<DERIVATIVE, SECOND_DERIVATIVE>(columns)?;
    if !state.current {
        state.products.prepare(design)?;
        state.current = true;
    }
    if state.alpha != Some(alpha) {
        state.alpha = None;
        state.has_derivative = false;
        if !working_weights(mu, alpha, &mut state.weights) {
            return Ok(false);
        }
        state
            .products
            .sum(&state.weights, |weight| weight, &mut state.xtwx);
        if !finite(&state.xtwx) {
            return Ok(false);
        }
        state.alpha = Some(alpha);
    }
    state.products.store(&state.xtwx, &mut matrices.xtwx);
    if DERIVATIVE {
        if !state.has_derivative {
            let square = |weight: f64| -(weight * weight);
            state
                .products
                .sum(&state.weights, square, &mut state.d_xtwx);
            if !finite(&state.d_xtwx) {
                return Ok(false);
            }
            state.has_derivative = true;
        }
        state.products.store(&state.d_xtwx, &mut matrices.d_xtwx);
    }
    if SECOND_DERIVATIVE {
        let cube = |weight: f64| 2.0 * (weight * weight * weight);
        state.products.sum(&state.weights, cube, &mut state.d2_xtwx);
        if !finite(&state.d2_xtwx) {
            return Ok(false);
        }
        state.products.store(&state.d2_xtwx, &mut matrices.d2_xtwx);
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
