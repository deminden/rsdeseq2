use super::*;
use crate::errors::{
    CalculationLocation, ErrorKind, Requirement, invalid_calculation, invalid_parameter,
};
use crate::matrix::try_alloc_matrix;
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::dense::{Lu, lu_solve_in_place, matmul_to};
use std::cell::RefCell;
use std::sync::Arc;

mod narrow;
#[cfg(test)]
mod tests;
// Fixed design products for the unweighted optimizer path.
type PreparedCoxReidDesign = crate::design::SharedDesignProducts;

#[derive(Clone, Copy, Default)]
pub(super) struct CoxReidPreparation<'a> {
    pub(super) products: Option<&'a PreparedCoxReidDesign>,
    pub(super) subset: Option<&'a CoxReidSubset>,
    pub(super) dense: Option<&'a RefCell<CoxReidDenseWorkspace>>,
    pub(super) determinant: CoxReidDeterminant,
}

#[derive(Default)]
pub(crate) struct DispersionWorkspace {
    pub(super) subset: CoxReidSubset,
    pub(super) dense: RefCell<CoxReidDenseWorkspace>,
    pub(super) counts: RefCell<super::count_cache::CountCache>,
    pub(super) log_terms: RefCell<super::LogTerms>,
}

#[derive(Default)]
pub(super) struct CoxReidSubset {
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
    reuse_workspace: bool,
    fit: impl Fn(Option<&mut DispersionWorkspace>, I::Item) -> T + Sync + Send,
) -> impl IndexedParallelIterator<Item = T>
where
    I: IndexedParallelIterator,
    T: Send,
{
    use rayon::iter::Either;
    if reuse_workspace {
        Either::Left(
            rows.map_init(DispersionWorkspace::default, move |workspace, row| {
                fit(Some(workspace), row)
            }),
        )
    } else {
        Either::Right(rows.map(move |row| fit(None, row)))
    }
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
    prepared.evaluate(|workspace| {
        workspace.fill_crossproducts::<false, false>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        )?;
        let log_determinant = ln_determinant_in_place(
            &mut workspace.crossproducts.xtwx,
            alpha,
            prepared.determinant,
        )?;
        Ok(-0.5 * log_determinant)
    })
}

/// Largest order whose determinant has a closed form, which leaves the
/// matrix unfactored.
const CLOSED_FORM_ORDER: usize = 3;

/// Logarithm of the determinant of the crossproduct, which is overwritten by
/// its LU factors above order three.
///
/// With tens of coefficients the determinant can leave the `f64` range while
/// its logarithm is an ordinary number. The plain product is used as long as it
/// and every partial product are normal numbers; otherwise the logarithms of
/// the pivots are summed, or `range` asks for DESeq2's infinite logarithm.
fn ln_determinant_in_place(
    xtwx: &mut DenseMatrix,
    alpha: f64,
    range: CoxReidDeterminant,
) -> Result<f64, DeseqError> {
    let mut determinant = determinant_in_place(xtwx)?;
    let order = xtwx.nrows();
    if order <= CLOSED_FORM_ORDER {
        if determinant.is_normal() && determinant > 0.0 {
            return Ok(determinant.ln_p());
        }
        let factorization = Lu::new(xtwx.clone())?;
        determinant = factorization.determinant();
        xtwx.clone_from(factorization.factors());
    }
    // An overflowed or underflowed product keeps its sign, as infinity or zero.
    // Infinity times a zero pivot is NaN.
    let mut partial = 1.0_f64;
    let mut in_range = true;
    let mut singular = false;
    for k in 0..order {
        let pivot = xtwx[(k, k)];
        singular |= pivot == 0.0;
        partial *= pivot;
        in_range &= partial.is_normal();
    }
    if singular || determinant.is_nan() || determinant.is_sign_negative() {
        let reason = if singular {
            "singular"
        } else if determinant.is_nan() {
            "not finite"
        } else {
            "not positive definite"
        };
        return Err(crossproduct_error(reason, alpha, determinant));
    }
    if in_range {
        return Ok(determinant.ln_p());
    }
    if range == CoxReidDeterminant::Deseq2 {
        return Ok(determinant.ln());
    }
    let log_determinant: f64 = (0..order).map(|k| xtwx[(k, k)].abs().ln_p()).sum();
    if !log_determinant.is_finite() {
        return Err(crossproduct_error("not finite", alpha, log_determinant));
    }
    Ok(log_determinant)
}

const CROSSPRODUCT: &str = "Cox-Reid weighted design crossproduct";

fn crossproduct_error(reason: &str, alpha: f64, value: f64) -> DeseqError {
    invalid_calculation(
        ErrorKind::Dispersion,
        CROSSPRODUCT,
        None,
        value,
        format!("the {CROSSPRODUCT} is {reason} at dispersion {alpha:e}"),
    )
}

/// Name the gene in an error about its Cox-Reid crossproduct.
pub(crate) fn name_cox_reid_gene(error: DeseqError, gene: usize) -> DeseqError {
    match error {
        DeseqError::InvalidCalculation {
            domain,
            operation,
            location: None,
            value,
            message,
        } if operation == CROSSPRODUCT => DeseqError::InvalidCalculation {
            domain,
            operation,
            location: Some(CalculationLocation::Gene(gene)),
            value,
            message: format!("{message} (gene row {gene})"),
        },
        other => other,
    }
}

#[derive(Default)]
pub(super) struct CoxReidDenseWorkspace {
    crossproducts: CoxReidDesignMatrices,
    product: DenseMatrix,
    intermediate: DenseMatrix,
    narrow: narrow::NarrowCrossproduct,
}

impl CoxReidDenseWorkspace {
    /// Forget what belongs to the previous gene.
    pub(super) fn clear(&mut self) {
        self.narrow.clear();
    }

    fn fill_crossproducts<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
        &mut self,
        design: &DesignMatrix,
        mu: &[f64],
        alpha: f64,
        weights: Option<&[f64]>,
        weight_threshold: f64,
        prepared: CoxReidPreparation<'_>,
    ) -> Result<(), DeseqError> {
        // Below 1e-100 the terms of the weights need their own checks.
        if prepared.products.is_some()
            && (1e-100..f64::INFINITY).contains(&alpha)
            && design.n_samples() == mu.len()
            && narrow::fill::<DERIVATIVE, SECOND_DERIVATIVE>(
                design,
                mu,
                alpha,
                &mut self.narrow,
                &mut self.crossproducts,
            )?
        {
            return Ok(());
        }
        cox_reid_design_matrices_impl::<DERIVATIVE, SECOND_DERIVATIVE>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
            &mut self.crossproducts,
        )
    }
}

impl CoxReidPreparation<'_> {
    fn evaluate<T>(
        self,
        evaluate: impl FnOnce(&mut CoxReidDenseWorkspace) -> Result<T, DeseqError>,
    ) -> Result<T, DeseqError> {
        if let Some(dense) = self.dense {
            evaluate(&mut dense.borrow_mut())
        } else {
            evaluate(&mut CoxReidDenseWorkspace::default())
        }
    }
}

#[derive(Default)]
pub(super) struct CoxReidDesignMatrices {
    xtwx: DenseMatrix,
    d_xtwx: DenseMatrix,
    d2_xtwx: DenseMatrix,
}

impl CoxReidDesignMatrices {
    fn prepare<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
        &mut self,
        columns: usize,
    ) -> Result<(), DeseqError> {
        self.xtwx
            .try_reset_zeros(columns, columns, "Cox-Reid crossproduct")?;
        if DERIVATIVE {
            self.d_xtwx
                .try_reset_zeros(columns, columns, "Cox-Reid derivative")?;
        }
        if SECOND_DERIVATIVE {
            self.d2_xtwx
                .try_reset_zeros(columns, columns, "Cox-Reid second derivative")?;
        }
        Ok(())
    }

    #[inline]
    fn add_product<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool, const CHECKED: bool>(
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

        if DERIVATIVE {
            add(
                &mut d_xtwx[(left_idx, right_idx)],
                weight_terms.d_weight,
                "Cox-Reid weighted design derivative",
            )?;
        }
        if SECOND_DERIVATIVE {
            add(
                &mut d2_xtwx[(left_idx, right_idx)],
                weight_terms.d2_weight,
                "Cox-Reid weighted design second derivative",
            )?;
        }
        Ok(())
    }

    fn all_finite<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(&self) -> bool {
        fn finite(matrix: &DenseMatrix) -> bool {
            matrix.as_slice().iter().all(|value| value.is_finite())
        }
        finite(&self.xtwx)
            && (!DERIVATIVE || finite(&self.d_xtwx))
            && (!SECOND_DERIVATIVE || finite(&self.d2_xtwx))
    }

    fn clear<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(&mut self) {
        self.xtwx.fill(0.0);
        if DERIVATIVE {
            self.d_xtwx.fill(0.0);
        }
        if SECOND_DERIVATIVE {
            self.d2_xtwx.fill(0.0);
        }
    }

    fn fill_lower_triangle<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(&mut self) {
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
                if DERIVATIVE {
                    d_xtwx[(right, left)] = d_xtwx[(left, right)];
                }
                if SECOND_DERIVATIVE {
                    d2_xtwx[(right, left)] = d2_xtwx[(left, right)];
                }
            }
        }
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
    matrices: &mut CoxReidDesignMatrices,
) -> Result<(), DeseqError> {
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
            matrices,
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
                matrices,
            );
        }
        return cox_reid_selected_design_matrices::<DERIVATIVE, SECOND_DERIVATIVE>(
            design,
            mu,
            alpha,
            subset.samples.iter(),
            &subset.columns,
            &mut subset.active_columns.borrow_mut(),
            matrices,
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
        matrices,
    )
}

fn cox_reid_selected_design_matrices<const DERIVATIVE: bool, const SECOND_DERIVATIVE: bool>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    selected_samples: impl ExactSizeIterator<Item = usize>,
    selected_columns: &[usize],
    active_columns: &mut Vec<(usize, f64)>,
    matrices: &mut CoxReidDesignMatrices,
) -> Result<(), DeseqError> {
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
    matrices.prepare::<DERIVATIVE, SECOND_DERIVATIVE>(p)?;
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
                matrices.add_product::<DERIVATIVE, SECOND_DERIVATIVE, true>(
                    left_idx,
                    right_idx,
                    x_product,
                    &weight_terms,
                    sample,
                )?;
            }
        }
    }
    matrices.fill_lower_triangle::<DERIVATIVE, SECOND_DERIVATIVE>();
    Ok(())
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
    matrices: &mut CoxReidDesignMatrices,
) -> Result<(), DeseqError> {
    // Prepared products keep all the original design columns.
    let p = design.n_coefficients();
    if samples.len() == 0 || p == 0 {
        return Err(DeseqError::InvalidDimensions {
            context: "Cox-Reid weighted design subset".to_string(),
            expected: design.n_coefficients(),
            actual: 0,
        });
    }
    matrices.prepare::<DERIVATIVE, SECOND_DERIVATIVE>(p)?;
    let defer_checks = alpha >= 1e-100;
    if !defer_checks
        || accumulate_prepared_design::<DERIVATIVE, SECOND_DERIVATIVE, false>(
            matrices,
            mu,
            alpha,
            prepared,
            samples.clone(),
        )
        .is_err()
        || !matrices.all_finite::<DERIVATIVE, SECOND_DERIVATIVE>()
    {
        // Replay in sample order to preserve the first failing operation.
        if defer_checks {
            matrices.clear::<DERIVATIVE, SECOND_DERIVATIVE>();
        }
        accumulate_prepared_design::<DERIVATIVE, SECOND_DERIVATIVE, true>(
            matrices, mu, alpha, prepared, samples,
        )?;
    }
    matrices.fill_lower_triangle::<DERIVATIVE, SECOND_DERIVATIVE>();
    Ok(())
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
            matrices.add_product::<DERIVATIVE, SECOND_DERIVATIVE, CHECKED>(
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

fn first_inverse_product<'a>(
    crossproduct: &'a mut DenseMatrix,
    derivative: &DenseMatrix,
    work: &'a mut DenseMatrix,
    alpha: f64,
) -> Result<(&'a DenseMatrix, &'a mut DenseMatrix), DeseqError> {
    let order = crossproduct.nrows();
    if order > 4 {
        wide_inverse_product(crossproduct, derivative, work, alpha)?;
        Ok((work, crossproduct))
    } else {
        if !try_inverse_in_place(crossproduct)? {
            return Err(crossproduct_error("singular", alpha, 0.0));
        }
        work.try_reset_zeros(order, order, "matrix product")?;
        matmul_to(crossproduct, derivative, work)?;
        Ok((crossproduct, work))
    }
}

#[inline(never)]
fn wide_inverse_product(
    crossproduct: &mut DenseMatrix,
    derivative: &DenseMatrix,
    inverse: &mut DenseMatrix,
    alpha: f64,
) -> Result<(), DeseqError> {
    let order = crossproduct.nrows();
    inverse.try_reset_zeros(order, order, "LU inverse")?;
    for column in 0..order {
        inverse[(column, column)] = 1.0;
    }
    if !lu_solve_in_place(crossproduct, inverse.as_mut_slice()) {
        return Err(crossproduct_error("singular", alpha, 0.0));
    }
    matmul_to(inverse, derivative, crossproduct)?;
    Ok(())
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
    prepared.evaluate(|workspace| {
        workspace.fill_crossproducts::<true, false>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        )?;
        let (_, product) = first_inverse_product(
            &mut workspace.crossproducts.xtwx,
            &workspace.crossproducts.d_xtwx,
            &mut workspace.product,
            alpha,
        )?;
        let trace = matrix_trace(product, "Cox-Reid trace product")?;
        Ok(-0.5 * trace * alpha)
    })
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
    prepared.evaluate(|workspace| {
        workspace.fill_crossproducts::<true, true>(
            design,
            mu,
            alpha,
            weights,
            weight_threshold,
            prepared,
        )?;
        let matrices = &mut workspace.crossproducts;
        let (inverse, product) = first_inverse_product(
            &mut matrices.xtwx,
            &matrices.d_xtwx,
            &mut workspace.product,
            alpha,
        )?;
        let (second_trace, curvature_trace, first_trace) = curvature_traces(
            inverse,
            &matrices.d_xtwx,
            &matrices.d2_xtwx,
            product,
            &mut workspace.intermediate,
        )?;
        let second_alpha = 0.5 * (second_trace - curvature_trace);
        let first_log_alpha = -0.5 * first_trace * alpha;
        checked_cox_reid_log_alpha_second_derivative(second_alpha, alpha, first_log_alpha)
    })
}

fn curvature_traces(
    inverse: &DenseMatrix,
    derivative: &DenseMatrix,
    curvature: &DenseMatrix,
    product: &mut DenseMatrix,
    intermediate: &mut DenseMatrix,
) -> Result<(f64, f64, f64), DeseqError> {
    intermediate.try_reset_zeros(product.nrows(), inverse.ncols(), "matrix product")?;
    matmul_to(product, inverse, intermediate)?;
    let first_trace = matrix_trace(product, "Cox-Reid trace product");
    matmul_to(intermediate, derivative, product)?;
    let second_trace = matrix_trace(product, "Cox-Reid second trace product")?;
    matmul_to(inverse, curvature, intermediate)?;
    let curvature_trace = matrix_trace(intermediate, "Cox-Reid trace product")?;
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
