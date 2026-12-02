use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use crate::matrix::{try_alloc_matrix, try_zero_matrix};
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::dense::{lu_solve_in_place, matmul_to};
use std::cell::RefCell;
use std::sync::Arc;

#[cfg(test)]
mod tests;
// Fixed design products for the unweighted optimizer path.
type PreparedCoxReidDesign = crate::design::SharedDesignProducts;

#[derive(Clone, Copy, Default)]
pub(super) struct CoxReidPreparation<'a> {
    pub(super) products: Option<&'a PreparedCoxReidDesign>,
    pub(super) subset: Option<&'a CoxReidSubset>,
}

#[derive(Default)]
pub(crate) struct CoxReidSubset {
    samples: CoxReidSamples,
    columns: Vec<usize>,
    products: Option<Arc<PreparedCoxReidDesign>>,
    active_columns: RefCell<Vec<(usize, f64)>>,
}

#[derive(Default)]
struct CoxReidSamples {
    mask: u64,
    indices: Vec<usize>,
}

impl CoxReidSamples {
    fn select(&mut self, weights: &[f64], threshold: f64) {
        self.mask = 0;
        self.indices.clear();
        if weights.len() > u64::BITS as usize {
            self.indices.extend(retained_samples(weights, threshold));
            return;
        }
        for sample in retained_samples(weights, threshold) {
            self.mask |= 1u64 << sample;
        }
    }

    fn iter(&self) -> impl ExactSizeIterator<Item = usize> + Clone + '_ {
        CoxReidSampleIter {
            mask: self.mask,
            indices: &self.indices,
        }
    }
}

#[derive(Clone)]
struct CoxReidSampleIter<'a> {
    mask: u64,
    indices: &'a [usize],
}

impl Iterator for CoxReidSampleIter<'_> {
    type Item = usize;

    fn next(&mut self) -> Option<usize> {
        if self.mask != 0 {
            let sample = self.mask.trailing_zeros() as usize;
            self.mask &= self.mask - 1;
            return Some(sample);
        }
        let (&sample, remaining) = self.indices.split_first()?;
        self.indices = remaining;
        Some(sample)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.mask.count_ones() as usize + self.indices.len();
        (remaining, Some(remaining))
    }
}

impl ExactSizeIterator for CoxReidSampleIter<'_> {}

pub(super) fn prepare_weighted_cox_reid_subset<'a>(
    input: DispersionFitInput<'_>,
    scratch: &'a mut CoxReidSubset,
) -> Option<&'a CoxReidSubset> {
    let options = input.options;
    if !options.use_cox_reid {
        return None;
    }
    let design = input.design?;
    let weights = input.weights?;
    validate_observation_weight_slice(Some(weights), design.n_samples(), "Cox-Reid weights")
        .ok()?;
    scratch.samples.select(weights, options.weight_threshold);
    scratch.products = None;
    let all_columns =
        select_cox_reid_columns(&mut scratch.columns, design, scratch.samples.iter()).ok()?;
    scratch.products = if all_columns {
        design.cached_cox_products(|| prepare_cox_reid_products(design))
    } else {
        None
    };
    let active = scratch.active_columns.get_mut();
    active.clear();
    if scratch.products.is_none() {
        if all_columns {
            scratch.columns.extend(0..design.n_coefficients());
        }
        if active.capacity() < scratch.columns.len() {
            *active = try_alloc_matrix(scratch.columns.len(), 1, "Cox-Reid active columns").ok()?;
        }
    }
    Some(scratch)
}

pub(crate) fn map_dispersion_rows<I, T>(
    rows: I,
    reuse_subset: bool,
    fit: impl Fn(Option<&mut CoxReidSubset>, I::Item) -> T + Sync + Send,
) -> impl IndexedParallelIterator<Item = T>
where
    I: IndexedParallelIterator,
    T: Send,
{
    use rayon::iter::Either;
    if reuse_subset {
        Either::Left(rows.map_init(CoxReidSubset::default, move |subset, row| {
            fit(Some(subset), row)
        }))
    } else {
        Either::Right(rows.map(move |row| fit(None, row)))
    }
}

pub(crate) fn reuse_cox_reid_subset(
    n_samples: usize,
    has_observation_weights: bool,
    use_cox_reid: bool,
) -> bool {
    n_samples > u64::BITS as usize && has_observation_weights && use_cox_reid
}

pub(super) fn prepare_unweighted_cox_reid_design(
    design: Option<&DesignMatrix>,
    weights: Option<&[f64]>,
    use_cox_reid: bool,
) -> Option<Arc<PreparedCoxReidDesign>> {
    if weights.is_some() || !use_cox_reid {
        return None;
    }
    let design = design?;
    design.cached_cox_products(|| prepare_cox_reid_products(design))
}

pub(super) fn prepare_cox_reid_products(design: &DesignMatrix) -> Option<PreparedCoxReidDesign> {
    let p = design.n_coefficients();
    // Bound scratch memory; large designs keep the original streaming path.
    if p > 16 {
        return None;
    }
    let capacity = design.n_samples().checked_mul(p * (p + 1) / 2)?;
    if capacity > 1_000_000 {
        return None;
    }
    let mut offsets =
        try_alloc_matrix(design.n_samples() + 1, 1, "Cox-Reid design cache offsets").ok()?;
    let mut products = try_alloc_matrix(capacity, 1, "Cox-Reid design cache products").ok()?;
    let mut active = try_alloc_matrix(p, 1, "Cox-Reid design cache active columns").ok()?;
    for sample in 0..design.n_samples() {
        offsets.push(products.len());
        let row = design.matrix().row(sample).ok()?;
        active.clear();
        active.extend(
            row.iter()
                .copied()
                .enumerate()
                .filter(|(_, value)| *value != 0.0),
        );
        for (left_pos, (left, left_value)) in active.iter().copied().enumerate() {
            for (right, right_value) in active.iter().copied().skip(left_pos) {
                products.push((left, right, left_value * right_value));
            }
        }
    }
    offsets.push(products.len());
    Some(PreparedCoxReidDesign { offsets, products })
}

/// Cox-Reid adjustment term for one gene and design matrix.
pub fn cox_reid_adjustment(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_weighted(design, mu, log_alpha, None)
}

/// Cox-Reid adjustment term with optional DESeq2-style weighted sample subset.
pub fn cox_reid_adjustment_weighted(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_weighted_with_threshold(
        design,
        mu,
        log_alpha,
        weights,
        GeneWiseDispersionOptions::default().weight_threshold,
    )
}

pub(super) fn cox_reid_adjustment_weighted_with_threshold(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_weighted_with_threshold_prepared(
        design,
        mu,
        log_alpha,
        weights,
        weight_threshold,
        CoxReidPreparation::default(),
    )
}

pub(super) fn cox_reid_adjustment_weighted_with_threshold_prepared(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    prepared: CoxReidPreparation<'_>,
) -> Result<f64, DeseqError> {
    if design.n_samples() != mu.len() {
        return Err(invalid_dimensions(
            "Cox-Reid design samples",
            mu.len(),
            design.n_samples(),
        ));
    }
    validate_observation_weight_slice(weights, mu.len(), "Cox-Reid weights")?;
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    let alpha = log_alpha.exp_p();
    if !alpha.is_finite() || alpha <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "dispersion",
            Requirement::FiniteAndPositive,
        ));
    }
    let mut matrices = cox_reid_weighted_design_matrices_prepared(
        design,
        mu,
        alpha,
        weights,
        weight_threshold,
        CoxReidMatrixOrder::Value,
        prepared,
    )?;
    let determinant = determinant_in_place(&mut matrices.xtwx)?;
    if !determinant.is_finite() || determinant <= 0.0 {
        return Err(DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design determinant".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        });
    }
    Ok(-0.5 * determinant.ln_p())
}

pub(super) struct CoxReidDesignMatrices {
    xtwx: DenseMatrix,
    d_xtwx: Option<DenseMatrix>,
    d2_xtwx: Option<DenseMatrix>,
}

impl CoxReidDesignMatrices {
    fn new<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
        columns: usize,
    ) -> Result<Self, DeseqError> {
        Ok(Self {
            xtwx: try_zero_matrix(columns, columns, "Cox-Reid crossproduct")?,
            d_xtwx: DERIVATIVE
                .then(|| try_zero_matrix(columns, columns, "Cox-Reid derivative"))
                .transpose()?,
            d2_xtwx: SECOND_DERIVATIVE
                .then(|| try_zero_matrix(columns, columns, "Cox-Reid second derivative"))
                .transpose()?,
        })
    }

    #[inline]
    fn add_product<const CHECKED: bool>(
        &mut self,
        left_idx: usize,
        right_idx: usize,
        x_product: f64,
        weight_terms: &CoxReidWeightTerms,
        sample: usize,
    ) -> Result<(), DeseqError> {
        let Self {
            xtwx,
            d_xtwx,
            d2_xtwx,
        } = self;
        let add = |sum: &mut f64, weight, context: &str| {
            if CHECKED {
                let term =
                    checked::try_mul(x_product, weight).nonfinite_at(context, Some(sample))?;
                checked_matrix_add_assign(sum, term, sample, context)
            } else {
                *sum += x_product * weight;
                Ok(())
            }
        };
        add(
            &mut xtwx[(left_idx, right_idx)],
            weight_terms.weight,
            "Cox-Reid weighted design xtwx",
        )?;

        if let Some(d_xtwx) = d_xtwx {
            add(
                &mut d_xtwx[(left_idx, right_idx)],
                weight_terms.d_weight,
                "Cox-Reid weighted design derivative",
            )?;
        }
        if let Some(d2_xtwx) = d2_xtwx {
            add(
                &mut d2_xtwx[(left_idx, right_idx)],
                weight_terms.d2_weight,
                "Cox-Reid weighted design second derivative",
            )?;
        }
        Ok(())
    }

    fn all_finite(&self) -> bool {
        std::iter::once(&self.xtwx)
            .chain(&self.d_xtwx)
            .chain(&self.d2_xtwx)
            .flat_map(DenseMatrix::as_slice)
            .all(|value| value.is_finite())
    }

    fn clear(&mut self) {
        for matrix in std::iter::once(&mut self.xtwx)
            .chain(&mut self.d_xtwx)
            .chain(&mut self.d2_xtwx)
        {
            matrix.as_mut_slice().fill(0.0);
        }
    }

    fn fill_lower_triangle(&mut self) {
        let Self {
            xtwx,
            d_xtwx,
            d2_xtwx,
        } = self;
        let p = xtwx.nrows();
        // Lower-triangle entries are read only after the sample reductions.
        for left in 0..p {
            for right in (left + 1)..p {
                xtwx[(right, left)] = xtwx[(left, right)];
                if let Some(matrix) = d_xtwx {
                    matrix[(right, left)] = matrix[(left, right)];
                }
                if let Some(matrix) = d2_xtwx {
                    matrix[(right, left)] = matrix[(left, right)];
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum CoxReidMatrixOrder {
    Value,
    Derivative,
    SecondDerivative,
}

pub(super) fn cox_reid_weighted_design_matrices_prepared(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    order: CoxReidMatrixOrder,
    prepared: CoxReidPreparation<'_>,
) -> Result<CoxReidDesignMatrices, DeseqError> {
    match order {
        CoxReidMatrixOrder::Value => cox_reid_design_matrices_impl::<false, false>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        ),
        CoxReidMatrixOrder::Derivative => cox_reid_design_matrices_impl::<true, false>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        ),
        CoxReidMatrixOrder::SecondDerivative => cox_reid_design_matrices_impl::<true, true>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        ),
    }
}

pub(super) fn cox_reid_design_matrices_impl<
    const DERIVATIVE: bool,
    const SECOND_DERIVATIVE: bool,
>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    prepared: CoxReidPreparation<'_>,
) -> Result<CoxReidDesignMatrices, DeseqError> {
    if design.n_samples() != mu.len() {
        return Err(invalid_dimensions(
            "Cox-Reid design samples",
            mu.len(),
            design.n_samples(),
        ));
    }
    if !alpha.is_finite() || alpha <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "dispersion",
            Requirement::FiniteAndPositive,
        ));
    }
    validate_observation_weight_slice(weights, mu.len(), "Cox-Reid weights")?;
    validate_weight_threshold(weight_threshold, "Cox-Reid weight threshold")?;
    if let Some(products) = prepared.products {
        return cox_reid_prepared_design_matrices::<DERIVATIVE, SECOND_DERIVATIVE>(
            design,
            mu,
            alpha,
            products,
            0..mu.len(),
        );
    }
    if let Some(subset) = prepared.subset {
        if let Some(products) = subset.products.as_deref() {
            return cox_reid_prepared_design_matrices::<DERIVATIVE, SECOND_DERIVATIVE>(
                design,
                mu,
                alpha,
                products,
                subset.samples.iter(),
            );
        }
        return cox_reid_selected_design_matrices::<DERIVATIVE, SECOND_DERIVATIVE>(
            design,
            mu,
            alpha,
            subset.samples.iter(),
            &subset.columns,
            &mut subset.active_columns.borrow_mut(),
        );
    }
    let selected_samples = cox_reid_sample_indices(weights, mu.len(), weight_threshold);
    let mut selected_columns = Vec::new();
    if weights.is_none()
        || select_cox_reid_columns(
            &mut selected_columns,
            design,
            selected_samples.iter().copied(),
        )?
    {
        selected_columns.extend(0..design.n_coefficients());
    }
    let mut active_columns = Vec::new();
    cox_reid_selected_design_matrices::<DERIVATIVE, SECOND_DERIVATIVE>(
        design,
        mu,
        alpha,
        selected_samples.iter().copied(),
        &selected_columns,
        &mut active_columns,
    )
}

fn cox_reid_selected_design_matrices<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    selected_samples: impl ExactSizeIterator<Item = usize>,
    selected_columns: &[usize],
    active_columns: &mut Vec<(usize, f64)>,
) -> Result<CoxReidDesignMatrices, DeseqError> {
    if selected_samples.len() == 0 || selected_columns.is_empty() {
        return Err(DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design subset".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        });
    }
    // Weighted Cox-Reid drops samples below threshold, then drops columns that
    // are zero on the retained sample subset before building determinant terms.
    let p = selected_columns.len();
    let mut matrices = CoxReidDesignMatrices::new::<DERIVATIVE, SECOND_DERIVATIVE>(p)?;
    if active_columns.capacity() < p {
        *active_columns = try_alloc_matrix(p, 1, "Cox-Reid active columns")?;
    }
    for sample in selected_samples {
        let mu = mu[sample];
        validate_positive_mu(mu, sample)?;

        let row = design.matrix().row(sample)?;
        active_columns.clear();
        active_columns.extend(
            selected_columns
                .iter()
                .copied()
                .enumerate()
                .filter_map(|(idx, col)| (row[col] != 0.0).then_some((idx, row[col]))),
        );
        if active_columns.is_empty() {
            continue;
        }
        let weight_terms =
            cox_reid_weight_terms_for_order::<DERIVATIVE, SECOND_DERIVATIVE>(mu, alpha, sample)?;
        for (left_pos, (left_idx, left_value)) in active_columns.iter().copied().enumerate() {
            for (right_idx, right_value) in active_columns.iter().copied().skip(left_pos) {
                let x_product = checked::try_mul(left_value, right_value)
                    .nonfinite_at("Cox-Reid weighted design product", Some(sample))?;
                matrices.add_product::<true>(
                    left_idx,
                    right_idx,
                    x_product,
                    &weight_terms,
                    sample,
                )?;
            }
        }
    }
    matrices.fill_lower_triangle();
    Ok(matrices)
}

pub(super) fn cox_reid_prepared_design_matrices<
    const DERIVATIVE: bool,
    const SECOND_DERIVATIVE: bool,
>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    prepared: &PreparedCoxReidDesign,
    samples: impl ExactSizeIterator<Item = usize> + Clone,
) -> Result<CoxReidDesignMatrices, DeseqError> {
    // Prepared products keep all the original design columns.
    let p = design.n_coefficients();
    if samples.len() == 0 || p == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design subset".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        });
    }
    let mut matrices = CoxReidDesignMatrices::new::<DERIVATIVE, SECOND_DERIVATIVE>(p)?;
    let defer_checks = alpha >= 1e-100;
    if !defer_checks
        || accumulate_prepared_design::<DERIVATIVE, SECOND_DERIVATIVE, false>(
            &mut matrices,
            mu,
            alpha,
            prepared,
            samples.clone(),
        )
        .is_err()
        || !matrices.all_finite()
    {
        // Replay in sample order to preserve the first failing operation.
        if defer_checks {
            matrices.clear();
        }
        accumulate_prepared_design::<DERIVATIVE, SECOND_DERIVATIVE, true>(
            &mut matrices,
            mu,
            alpha,
            prepared,
            samples,
        )?;
    }
    matrices.fill_lower_triangle();
    Ok(matrices)
}

fn accumulate_prepared_design<
    const DERIVATIVE: bool,
    const SECOND_DERIVATIVE: bool,
    const CHECKED: bool,
>(
    matrices: &mut CoxReidDesignMatrices,
    mu: &[f64],
    alpha: f64,
    prepared: &PreparedCoxReidDesign,
    samples: impl Iterator<Item = usize>,
) -> Result<(), DeseqError> {
    for sample in samples {
        let mu = mu[sample];
        validate_positive_mu(mu, sample)?;
        let products = &prepared.products[prepared.offsets[sample]..prepared.offsets[sample + 1]];
        if products.is_empty() {
            continue;
        }
        let weight_terms =
            cox_reid_weight_terms_for_order::<DERIVATIVE, SECOND_DERIVATIVE>(mu, alpha, sample)?;
        for &(left_idx, right_idx, x_product) in products {
            if CHECKED && !x_product.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "Cox-Reid weighted design product".to_string(),
                    index: Some(sample),
                    value: x_product,
                });
            }
            matrices.add_product::<CHECKED>(
                left_idx,
                right_idx,
                x_product,
                &weight_terms,
                sample,
            )?;
        }
    }
    Ok(())
}

pub(super) fn cox_reid_sample_indices(
    weights: Option<&[f64]>,
    n_samples: usize,
    weight_threshold: f64,
) -> Vec<usize> {
    match weights {
        Some(weights) => retained_samples(weights, weight_threshold).collect(),
        None => (0..n_samples).collect(),
    }
}

fn retained_samples(weights: &[f64], threshold: f64) -> impl Iterator<Item = usize> + '_ {
    weights
        .iter()
        .copied()
        .enumerate()
        .filter_map(move |(sample, weight)| (weight > threshold).then_some(sample))
}

fn select_cox_reid_columns(
    selected: &mut Vec<usize>,
    design: &DesignMatrix,
    selected_samples: impl Iterator<Item = usize> + Clone,
) -> Result<bool, DeseqError> {
    selected.clear();
    let mut all_columns = true;
    for column in 0..design.n_coefficients() {
        let mut sum_abs = 0.0;
        for sample in selected_samples.clone() {
            checked_matrix_add_assign(
                &mut sum_abs,
                design.matrix().row(sample)?[column].abs(),
                sample,
                "Cox-Reid selected design column sum",
            )?;
        }
        if sum_abs > 0.0 {
            if !all_columns {
                selected.push(column);
            }
        } else if all_columns {
            if selected.capacity() < design.n_coefficients() {
                *selected =
                    try_alloc_matrix(design.n_coefficients(), 1, "Cox-Reid selected columns")?;
            }
            selected.extend(0..column);
            all_columns = false;
        }
    }
    Ok(all_columns)
}

#[inline(never)]
fn wide_inverse_product(
    mut crossproduct: DenseMatrix,
    derivative: &DenseMatrix,
    coefficients: usize,
) -> Result<(DenseMatrix, DenseMatrix), DeseqError> {
    let order = crossproduct.nrows();
    let mut inverse = try_zero_matrix(order, order, "LU inverse")?;
    inverse.fill_with_identity();
    if !lu_solve_in_place(&mut crossproduct, inverse.as_mut_slice()) {
        return Err(singular_crossproduct(coefficients));
    }
    matmul_to(&inverse, derivative, &mut crossproduct)?;
    Ok((inverse, crossproduct))
}

fn singular_crossproduct(coefficients: usize) -> DeseqError {
    DeseqError::InvalidDimensions {
        context: "Cox-Reid weighted design inverse".to_string(),
        expected: coefficients,
        actual: 0,
    }
}

fn matrix_trace(product: &DenseMatrix, context: &str) -> Result<f64, DeseqError> {
    checked_sum_indexed(
        (0..product.nrows().min(product.ncols())).map(|i| product[(i, i)]),
        context,
    )
}

/// Derivative of the Cox-Reid adjustment with respect to log alpha.
pub fn cox_reid_adjustment_derivative(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_derivative_weighted(design, mu, log_alpha, None)
}

/// Derivative of the weighted Cox-Reid adjustment with respect to log alpha.
///
/// Observation weights define the DESeq2 `weightThreshold` sample subset for
/// the determinant; they do not multiply the Cox-Reid working weights.
pub fn cox_reid_adjustment_derivative_weighted(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_derivative_weighted_with_threshold(
        design,
        mu,
        log_alpha,
        weights,
        GeneWiseDispersionOptions::default().weight_threshold,
    )
}

pub(super) fn cox_reid_adjustment_derivative_weighted_with_threshold(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_derivative_weighted_with_threshold_prepared(
        design,
        mu,
        log_alpha,
        weights,
        weight_threshold,
        CoxReidPreparation::default(),
    )
}

pub(super) fn cox_reid_adjustment_derivative_weighted_with_threshold_prepared(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    prepared: CoxReidPreparation<'_>,
) -> Result<f64, DeseqError> {
    let alpha = log_alpha.exp_p();
    let matrices = cox_reid_weighted_design_matrices_prepared(
        design,
        mu,
        alpha,
        weights,
        weight_threshold,
        CoxReidMatrixOrder::Derivative,
        prepared,
    )?;
    let mut inverse = matrices.xtwx;
    let d_xtwx = matrices
        .d_xtwx
        .ok_or_else(|| DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design derivative".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        })?;
    let product = if inverse.nrows() > 4 {
        wide_inverse_product(inverse, &d_xtwx, design.n_coefficients())?.1
    } else {
        if !try_inverse_in_place(&mut inverse)? {
            return Err(singular_crossproduct(design.n_coefficients()));
        }
        matmul(&inverse, &d_xtwx)?
    };
    let trace = matrix_trace(&product, "Cox-Reid trace product")?;
    Ok(-0.5 * trace * alpha)
}

/// Second derivative of the Cox-Reid adjustment with respect to log alpha.
pub fn cox_reid_adjustment_second_derivative(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_second_derivative_weighted(design, mu, log_alpha, None)
}

/// Second derivative of the weighted Cox-Reid adjustment with respect to log alpha.
///
/// Observation weights define the DESeq2 `weightThreshold` sample subset for
/// the determinant; they do not multiply the Cox-Reid working weights.
pub fn cox_reid_adjustment_second_derivative_weighted(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_second_derivative_weighted_with_threshold(
        design,
        mu,
        log_alpha,
        weights,
        GeneWiseDispersionOptions::default().weight_threshold,
    )
}

pub(super) fn cox_reid_adjustment_second_derivative_weighted_with_threshold(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
) -> Result<f64, DeseqError> {
    cox_reid_adjustment_second_derivative_weighted_with_threshold_prepared(
        design,
        mu,
        log_alpha,
        weights,
        weight_threshold,
        CoxReidPreparation::default(),
    )
}

pub(super) fn cox_reid_adjustment_second_derivative_weighted_with_threshold_prepared(
    design: &DesignMatrix,
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    weight_threshold: f64,
    prepared: CoxReidPreparation<'_>,
) -> Result<f64, DeseqError> {
    let alpha = log_alpha.exp_p();
    let matrices = cox_reid_weighted_design_matrices_prepared(
        design,
        mu,
        alpha,
        weights,
        weight_threshold,
        CoxReidMatrixOrder::SecondDerivative,
        prepared,
    )?;
    let mut inverse = matrices.xtwx;
    let d_xtwx = matrices
        .d_xtwx
        .ok_or_else(|| DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design derivative".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        })?;
    let d2_xtwx = matrices
        .d2_xtwx
        .ok_or_else(|| DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design second derivative".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        })?;
    let (second_trace, curvature_trace, first_trace) = if inverse.nrows() > 4 {
        let (inverse, product) = wide_inverse_product(inverse, &d_xtwx, design.n_coefficients())?;
        curvature_traces(&inverse, &d_xtwx, &d2_xtwx, product)?
    } else {
        if !try_inverse_in_place(&mut inverse)? {
            return Err(singular_crossproduct(design.n_coefficients()));
        }
        let product = matmul(&inverse, &d_xtwx)?;
        curvature_traces(&inverse, &d_xtwx, &d2_xtwx, product)?
    };
    let second_alpha = 0.5 * (second_trace - curvature_trace);
    let first_log_alpha = -0.5 * first_trace * alpha;
    checked_cox_reid_log_alpha_second_derivative(second_alpha, alpha, first_log_alpha)
}

fn curvature_traces(
    inverse: &DenseMatrix,
    derivative: &DenseMatrix,
    curvature: &DenseMatrix,
    mut product: DenseMatrix,
) -> Result<(f64, f64, f64), DeseqError> {
    let mut intermediate = matmul(&product, inverse)?;
    let first_trace = matrix_trace(&product, "Cox-Reid trace product");
    matmul_to(&intermediate, derivative, &mut product)?;
    let second_trace = matrix_trace(&product, "Cox-Reid second trace product")?;
    matmul_to(inverse, curvature, &mut intermediate)?;
    let curvature_trace = matrix_trace(&intermediate, "Cox-Reid trace product")?;
    Ok((second_trace, curvature_trace, first_trace?))
}

#[inline(always)]
pub(super) fn cox_reid_weight_terms_for_order<
    const DERIVATIVE: bool,
    const SECOND_DERIVATIVE: bool,
>(
    mu: f64,
    alpha: f64,
    index: usize,
) -> Result<CoxReidWeightTerms, DeseqError> {
    // Both matrix loops validate mu first; their prefix validates alpha.
    // For alpha >= 1e-100, 1/alpha < 2e100 and the positive ratio < 2.
    // The omitted curvature is < 8e100, weight square < 16e200,
    // and twice the weight cube < 128e300: all are below f64::MAX.
    // Inverse denominator squared is <= 1 and alpha/denominator <= alpha.
    // Thus every omitted check would succeed. Extreme dispersions retain the
    // complete original checked helper, including its error precedence.
    if alpha < 1e-100 {
        return cox_reid_weight_terms(mu, alpha, index);
    }
    let product = mu * alpha;
    let ratio = if product.is_finite() {
        let one_plus = 1.0 + product;
        let inverse = one_plus.recip();
        product * inverse
    } else {
        1.0
    };
    let weight = checked::try_mul(ratio, alpha.recip())
        .nonfinite_at("Cox-Reid working weight", Some(index))?;
    let square = if DERIVATIVE || SECOND_DERIVATIVE {
        checked::try_mul(weight, weight)
            .nonfinite_at("Cox-Reid working weight square", Some(index))?
    } else {
        0.0
    };
    let d2_weight = if SECOND_DERIVATIVE {
        checked::try_mul(
            2.0,
            checked::try_mul(square, weight)
                .nonfinite_at("Cox-Reid working weight cube", Some(index))?,
        )
        .nonfinite_at("Cox-Reid working second derivative weight", Some(index))?
    } else {
        0.0
    };
    Ok(CoxReidWeightTerms {
        weight,
        d_weight: if DERIVATIVE { -square } else { 0.0 },
        d2_weight,
    })
}
