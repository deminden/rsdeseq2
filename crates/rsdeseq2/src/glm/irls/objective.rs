use super::*;
use crate::numeric::math::ProfileMath;
// Optimizer objectives, gradients and Hessians.

pub(super) const INVALID_BETA_OBJECTIVE: f64 = 1.0e300;

pub(super) struct BetaObjectiveScratch {
    last_beta: Vec<f64>,
    gradient: Vec<f64>,
    hessian: DenseMatrix,
    predictors: Vec<f64>,
    means: Vec<f64>,
}

impl BetaObjectiveScratch {
    pub(super) fn new(coefficients: usize) -> Result<Self, DeseqError> {
        Ok(Self {
            last_beta: try_filled_vec(coefficients, 0.0, "IRLS refit objective coefficients")?,
            gradient: try_filled_vec(coefficients, 0.0, "IRLS refit gradient")?,
            hessian: try_zero_matrix(coefficients, coefficients, "IRLS refit Hessian")?,
            predictors: Vec::new(),
            means: Vec::new(),
        })
    }

    pub(super) fn for_row<'row>(&mut self, input: BetaOptimInput<'row>) -> BetaObjective<'row, '_> {
        BetaObjective {
            input,
            scratch: self,
            cached_value: None,
        }
    }
}

/// The objective and gradient callbacks share an evaluation for a single gene.
pub(super) struct BetaObjective<'row, 'scratch> {
    pub(super) input: BetaOptimInput<'row>,
    scratch: &'scratch mut BetaObjectiveScratch,
    cached_value: Option<f64>,
}

impl BetaObjective<'_, '_> {
    pub(super) fn value(&mut self, beta: &[f64]) -> Result<f64, DeseqError> {
        if let Some(value) = self.cached_value
            && beta.len() == self.scratch.last_beta.len()
            && beta
                .iter()
                .zip(&self.scratch.last_beta)
                .all(|(left, right)| left.to_bits() == right.to_bits())
        {
            return Ok(value);
        }
        self.cached_value = None;
        let value = evaluate_beta_log2(&self.input, beta, self.scratch)?;
        self.scratch.last_beta.copy_from_slice(beta);
        self.cached_value = Some(value);
        Ok(value)
    }

    pub(super) fn gradient(&mut self, beta: &[f64]) -> Result<&[f64], DeseqError> {
        self.value(beta)?;
        Ok(&self.scratch.gradient)
    }

    pub(super) fn derivatives(
        &mut self,
        beta: &[f64],
    ) -> Result<(&[f64], &DenseMatrix), DeseqError> {
        self.value(beta)?;
        Ok((&self.scratch.gradient, &self.scratch.hessian))
    }

    /// Linear predictors and means of the last evaluation, which must not
    /// have returned the penalty.
    pub(super) fn last_means(&self) -> (&[f64], &[f64]) {
        (&self.scratch.predictors, &self.scratch.means)
    }
}

#[cfg(test)]
pub(super) fn beta_log2_objective_gradient_hessian(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
) -> Result<(f64, Vec<f64>, DenseMatrix), DeseqError> {
    let mut scratch = BetaObjectiveScratch::new(input.x.ncols())?;
    let value = scratch.for_row(*input).value(beta)?;
    Ok((value, scratch.gradient, scratch.hessian))
}

fn evaluate_beta_log2(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    scratch: &mut BetaObjectiveScratch,
) -> Result<f64, DeseqError> {
    let p = input.x.ncols();
    if beta.len() != p {
        return Err(invalid_dimensions("optim beta coefficients", p, beta.len()));
    }
    if input.ridge_lambda.len() != p {
        return Err(invalid_dimensions(
            "optim ridge coefficients",
            p,
            input.ridge_lambda.len(),
        ));
    }
    if input.counts.len() != input.x.nrows() || input.nf.len() != input.x.nrows() {
        return Err(invalid_dimensions(
            "optim samples",
            input.x.nrows(),
            input.counts.len().min(input.nf.len()),
        ));
    }
    if let Some(weights) = input.weights
        && weights.len() != input.x.nrows()
    {
        return Err(invalid_dimensions(
            "optim weights",
            input.x.nrows(),
            weights.len(),
        ));
    }
    validate_positive_finite(input.dispersion, "dispersion", 0)?;
    if let Some(objective) = sum_samples(input, beta, scratch) {
        return add_ridge(input, beta, objective, scratch);
    }
    check_samples(input, beta, scratch)
}

/// The objective with a check of every operation. A value outside the
/// ordinary range gives the penalty.
fn check_samples(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    scratch: &mut BetaObjectiveScratch,
) -> Result<f64, DeseqError> {
    let p = input.x.ncols();
    let BetaObjectiveScratch {
        gradient,
        hessian,
        predictors,
        means,
        ..
    } = scratch;
    predictors.clear();
    means.clear();
    let mut objective = 0.0;
    gradient.fill(0.0);
    hessian.fill(0.0);
    let ln2 = std::f64::consts::LN_2;
    let ln2_squared = ln2 * ln2;
    for sample in 0..input.x.nrows() {
        validate_positive_finite(input.nf[sample], "normalization factor", sample)?;
        let weight = input.weights.map_or(1.0, |weights| weights[sample]);
        validate_nonnegative_finite(weight, "weight", sample)?;
        let mut eta = 0.0;
        for (col, beta_value) in beta.iter().copied().enumerate().take(p) {
            let next_eta = input.x[(sample, col)].mul_add(beta_value, eta);
            if !next_eta.is_finite() {
                return Ok(beta_optim_penalty(gradient, hessian));
            }
            eta = next_eta;
        }
        let mu = input.nf[sample] * 2.0_f64.powf_p(eta);
        if !mu.is_finite() || mu <= 0.0 {
            return Ok(beta_optim_penalty(gradient, hessian));
        }
        predictors.push(eta);
        means.push(mu);
        let objective_term =
            match beta_log2_nb_objective_term(input.counts[sample], mu, input.dispersion) {
                Some(value) => value,
                None => return Ok(beta_optim_penalty(gradient, hessian)),
            };
        let Some(weighted_objective_term) = checked::mul(weight, objective_term) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(next_objective) = checked::add(objective, weighted_objective_term) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        objective = next_objective;
        let Some(disp_mu) = checked::mul(input.dispersion, mu) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(one_plus_disp_mu) = checked::add(1.0, disp_mu) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        if !one_plus_disp_mu.is_finite() || one_plus_disp_mu <= 0.0 {
            return Ok(beta_optim_penalty(gradient, hessian));
        }
        let inv_one_plus_disp_mu = one_plus_disp_mu.recip();
        let count_residual = f64::from(input.counts[sample]) - mu;
        if !count_residual.is_finite() {
            return Ok(beta_optim_penalty(gradient, hessian));
        }
        let Some(sample_score) =
            checked_product4(weight, ln2, count_residual, inv_one_plus_disp_mu)
        else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        for (col, gradient_value) in gradient.iter_mut().enumerate().take(p) {
            let Some(term) = checked::mul(-input.x[(sample, col)], sample_score) else {
                return Ok(beta_optim_penalty(gradient, hessian));
            };
            let Some(next_gradient) = checked::add(*gradient_value, term) else {
                return Ok(beta_optim_penalty(gradient, hessian));
            };
            *gradient_value = next_gradient;
        }
        let Some(disp_count) = checked::mul(input.dispersion, f64::from(input.counts[sample]))
        else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(one_plus_disp_count) = checked::add(1.0, disp_count) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(sample_hessian_weight) = checked_product6(
            weight,
            ln2_squared,
            mu,
            one_plus_disp_count,
            inv_one_plus_disp_mu,
            inv_one_plus_disp_mu,
        ) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        for row in 0..p {
            for col in 0..p {
                let Some(term) = checked_product3(
                    input.x[(sample, row)],
                    sample_hessian_weight,
                    input.x[(sample, col)],
                ) else {
                    return Ok(beta_optim_penalty(gradient, hessian));
                };
                let Some(next_hessian) = checked::add(hessian[(row, col)], term) else {
                    return Ok(beta_optim_penalty(gradient, hessian));
                };
                hessian[(row, col)] = next_hessian;
            }
        }
    }

    if !objective.is_finite() {
        return Ok(beta_optim_penalty(gradient, hessian));
    }
    add_ridge(input, beta, objective, scratch)
}

/// The sums over the samples without looking for the first failure.
///
/// Every operation and its order are those of the checked loop. `None` leaves
/// an input or a result outside the ordinary range to that loop.
fn sum_samples(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    scratch: &mut BetaObjectiveScratch,
) -> Option<f64> {
    const LN_2: f64 = std::f64::consts::LN_2;
    let BetaObjectiveScratch {
        gradient,
        hessian,
        predictors,
        means,
        ..
    } = scratch;
    let samples = input.x.nrows();
    let dispersion = input.dispersion;
    let size = dispersion.recip();
    let size_term = size * size.ln_p();
    let usable = |value: f64| (value > 0.0) & (value <= f64::MAX);
    if beta.is_empty()
        || !input.nf.iter().fold(true, |all, &nf| all & usable(nf))
        || input.weights.is_some_and(|weights| {
            weights
                .iter()
                .any(|&weight| !(0.0..=f64::MAX).contains(&weight))
        })
    {
        return None;
    }
    predictors.clear();
    predictors.resize(samples, 0.0);
    for (col, &coefficient) in beta.iter().enumerate() {
        add_column(predictors, input.x.column(col), coefficient);
    }
    means.clear();
    means.extend(
        predictors
            .iter()
            .zip(input.nf)
            .map(|(&eta, nf)| nf * 2.0_f64.powf_p(eta)),
    );
    if !means
        .iter()
        .fold(true, |all, &mu| all & usable(mu) & usable(dispersion * mu))
    {
        return None;
    }
    let mut objective = 0.0;
    gradient.fill(0.0);
    hessian.fill(0.0);
    for (sample, (&count, &mu)) in input.counts.iter().zip(&*means).enumerate() {
        let weight = input.weights.map_or(1.0, |weights| weights[sample]);
        let count = f64::from(count);
        let first = (count + size) * (size + mu).ln_p();
        objective += weight * (first - size_term - count * mu.ln_p());
        let inverse = (1.0 + dispersion * mu).recip();
        let score = (weight * LN_2) * ((count - mu) * inverse);
        let curvature =
            (weight * (LN_2 * LN_2) * mu) * ((1.0 + dispersion * count) * inverse * inverse);
        for (col, total) in gradient.iter_mut().enumerate() {
            *total += -input.x[(sample, col)] * score;
        }
        for (col, totals) in hessian
            .as_mut_slice()
            .chunks_exact_mut(beta.len())
            .enumerate()
        {
            let right = input.x[(sample, col)];
            for (row, total) in totals.iter_mut().enumerate() {
                *total += input.x[(sample, row)] * curvature * right;
            }
        }
    }
    let finite = |values: &[f64]| values.iter().all(|value| value.is_finite());
    (objective.is_finite() && finite(gradient) && finite(hessian.as_slice())).then_some(objective)
}

fn add_ridge(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    mut objective: f64,
    scratch: &mut BetaObjectiveScratch,
) -> Result<f64, DeseqError> {
    let BetaObjectiveScratch {
        gradient, hessian, ..
    } = scratch;
    let ln2_squared = std::f64::consts::LN_2 * std::f64::consts::LN_2;
    for col in 0..beta.len() {
        validate_nonnegative_finite(input.ridge_lambda[col], "ridge lambda", col)?;
        let Some(ridge_log2) = checked::mul(input.ridge_lambda[col], ln2_squared) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(objective_term) = checked_product4(0.5, ridge_log2, beta[col], beta[col]) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(gradient_term) = checked::mul(ridge_log2, beta[col]) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(next_objective) = checked::add(objective, objective_term) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(next_gradient) = checked::add(gradient[col], gradient_term) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        let Some(next_hessian) = checked::add(hessian[(col, col)], ridge_log2) else {
            return Ok(beta_optim_penalty(gradient, hessian));
        };
        objective = next_objective;
        gradient[col] = next_gradient;
        hessian[(col, col)] = next_hessian;
    }
    Ok(objective)
}

pub(super) fn beta_log2_nb_objective_term(count: u32, mu: f64, dispersion: f64) -> Option<f64> {
    validate_positive_finite(mu, "optim fallback mean", 0).ok()?;
    validate_positive_finite(dispersion, "dispersion", 0).ok()?;
    let count = f64::from(count);
    let size = dispersion.recip();
    if !size.is_finite() || size <= 0.0 {
        return None;
    }
    let size_plus_mu = checked::add(size, mu)?;
    let count_plus_size = checked::add(count, size)?;
    let first = checked::mul(count_plus_size, size_plus_mu.ln_p())?;
    let second = checked::mul(size, size.ln_p())?;
    let third = checked::mul(count, mu.ln_p())?;
    checked::add(checked::add(first, -second)?, -third)
}

fn beta_optim_penalty(gradient: &mut [f64], hessian: &mut DenseMatrix) -> f64 {
    gradient.fill(0.0);
    hessian.fill(0.0);
    for diagonal in 0..hessian.nrows() {
        hessian[(diagonal, diagonal)] = 1.0;
    }
    INVALID_BETA_OBJECTIVE
}

#[cfg(test)]
pub(super) fn beta_log2_objective(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
) -> Result<f64, DeseqError> {
    beta_log2_objective_gradient_hessian(input, beta).map(|(objective, _, _)| objective)
}

pub(super) fn beta_log2_r_objective(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
) -> Result<f64, DeseqError> {
    ROptimScratch::new(input.x).for_row(input).value(beta)
}

/// Buffers for the objective and gradient that DESeq2's refit minimizes.
pub(super) struct ROptimScratch {
    /// The samples with a nonzero value in every design column.
    nonzero: Vec<Vec<usize>>,
    samples: Vec<NbinomLog>,
    beta: Vec<f64>,
    /// Linear predictors and means at `beta`.
    predictors: Vec<f64>,
    means: Vec<f64>,
    stencil: StencilScratch,
}

/// The objective and gradient of one gene.
pub(super) struct ROptimRow<'row, 'scratch> {
    input: BetaOptimInput<'row>,
    scratch: &'scratch mut ROptimScratch,
    /// The objective at the last `beta`, if there was one.
    value: Option<f64>,
}

impl ROptimScratch {
    pub(super) fn new(x: &DenseMatrix) -> Self {
        let nonzero = (0..x.ncols())
            .map(|col| {
                let column = x.column(col).iter().enumerate();
                column
                    .filter(|&(_, &value)| value != 0.0)
                    .map(|(sample, _)| sample)
                    .collect()
            })
            .collect();
        Self {
            nonzero,
            samples: Vec::new(),
            beta: Vec::new(),
            predictors: Vec::new(),
            means: Vec::new(),
            stencil: StencilScratch::default(),
        }
    }

    pub(super) fn for_row<'row>(&mut self, input: &BetaOptimInput<'row>) -> ROptimRow<'row, '_> {
        self.samples.clear();
        ROptimRow {
            input: *input,
            scratch: self,
            value: None,
        }
    }
}

impl ROptimRow<'_, '_> {
    /// Move the predictors and means to `beta`, unless they are there.
    fn move_to(&mut self, beta: &[f64]) {
        let ROptimScratch {
            beta: last,
            predictors,
            means,
            ..
        } = &mut *self.scratch;
        if self.value.is_some()
            && last.len() == beta.len()
            && last
                .iter()
                .zip(beta)
                .all(|(left, right)| left.to_bits() == right.to_bits())
        {
            return;
        }
        last.clear();
        last.extend_from_slice(beta);
        predictors.clear();
        predictors.resize(self.input.x.nrows(), 0.0);
        for (col, &coefficient) in beta.iter().enumerate() {
            add_column(predictors, self.input.x.column(col), coefficient);
        }
        means.clear();
        means.extend(
            predictors
                .iter()
                .zip(self.input.nf)
                .map(|(&eta, nf)| nf * 2.0_f64.powf_p(eta)),
        );
        if self.scratch.samples.is_empty() {
            let dispersion = self.input.dispersion;
            let terms = |&count: &u32| NbinomLog::new(count, dispersion);
            self.scratch
                .samples
                .extend(self.input.counts.iter().map(terms));
        }
        self.value = Some(self.evaluate(beta));
    }

    fn evaluate(&self, beta: &[f64]) -> f64 {
        let ROptimScratch { samples, means, .. } = &*self.scratch;
        if means.iter().any(|&mu| !mu.is_finite() || mu <= 0.0) {
            return 1e300;
        }
        let mut ll = 0.0;
        for (sample, (terms, &mu)) in samples.iter().zip(means).enumerate() {
            ll += self.input.weights.map_or(1.0, |w| w[sample]) * terms.at(mu);
        }
        let l2 = std::f64::consts::LN_2.powi(2);
        let mut lp = 0.0;
        for (col, b) in beta.iter().copied().enumerate() {
            let precision = self.input.ridge_lambda[col] * l2;
            if precision > 0.0 {
                lp += normal_log(b, precision);
            }
        }
        -(ll + lp)
    }

    pub(super) fn value(&mut self, beta: &[f64]) -> Result<f64, DeseqError> {
        self.move_to(beta);
        self.value
            .ok_or_else(|| crate::errors::invariant("IRLS refit objective"))
    }

    /// The gradient by centered differences.
    ///
    /// Every linear predictor adds the columns in order with fused operations,
    /// so the shared prefix gives the bits of a full evaluation. A sample with
    /// a zero in the perturbed column keeps its unperturbed predictor and
    /// contributes exactly zero, provided that its mean is in the ordinary
    /// range.
    pub(super) fn centered_gradient(
        &mut self,
        beta: &[f64],
        lower: f64,
        upper: f64,
        ndeps: &[f64],
    ) -> Result<Vec<f64>, DeseqError> {
        let ln2 = std::f64::consts::LN_2;
        self.move_to(beta);
        let input = self.input;
        let size = input.dispersion.recip();
        let ROptimScratch {
            nonzero,
            predictors,
            means,
            stencil:
                StencilScratch {
                    candidate,
                    prefix,
                    eta,
                },
            ..
        } = &mut *self.scratch;
        candidate.clear();
        candidate.extend_from_slice(beta);
        prefix.clear();
        prefix.resize(input.x.nrows(), 0.0);
        eta.clear();
        eta.resize(input.x.nrows(), 0.0);
        let ordinary = predictors
            .iter()
            .zip(&*means)
            .all(|(&eta, &mu)| stencil_share(eta, mu, size).is_some());
        let mut gradient = try_filled_vec(beta.len(), 0.0, "IRLS refit centered gradient")?;
        for (col, value) in gradient.iter_mut().enumerate() {
            let column = input.x.column(col);
            if col > 0 {
                add_column(prefix, input.x.column(col - 1), beta[col - 1]);
            }
            let forward_step = ndeps[col].min(upper - beta[col]);
            let backward_step = ndeps[col].min(beta[col] - lower);
            let denominator = forward_step + backward_step;
            if lower == upper {
                continue;
            }
            let backward = beta[col] - backward_step;
            let forward = beta[col] + forward_step;
            if denominator <= 0.0 || (forward == beta[col] && backward == beta[col]) {
                return Err(DeseqError::UnsupportedFeature {
                    feature: format!("optim fallback stencil cannot perturb coordinate {col}"),
                });
            }
            candidate[col] = backward;
            let coordinate_change = (forward - backward) * ln2;
            let precision = input.ridge_lambda[col] * ln2.powi(2);
            let ridge_change = (0.5 * precision) * (forward - backward) * (forward + backward);
            let later = candidate.iter().enumerate().skip(col);
            let few = ordinary && nonzero[col].len() < input.x.nrows() / 2;
            if few {
                for &sample in &nonzero[col] {
                    eta[sample] = prefix[sample];
                }
                for (later, &coefficient) in later {
                    let column = input.x.column(later);
                    for &sample in &nonzero[col] {
                        eta[sample] = column[sample].mul_add(coefficient, eta[sample]);
                    }
                }
            } else {
                eta.copy_from_slice(prefix);
                for (later, &coefficient) in later {
                    add_column(eta, input.x.column(later), coefficient);
                }
            }
            let mut sum = CompensatedSum::default();
            let mut changes = LossChanges::new(size);
            let mut term = |sample: usize| {
                let change = changes.at(
                    f64::from(input.counts[sample]),
                    input.nf[sample],
                    eta[sample],
                    column[sample] * coordinate_change,
                )?;
                Some(input.weights.map_or(1.0, |weights| weights[sample]) * change)
            };
            let complete = if ordinary {
                let mut next = 0;
                let complete = nonzero[col].iter().try_for_each(|&sample| {
                    sum.add_zeros(sample - next);
                    next = sample + 1;
                    sum.add(term(sample)?);
                    Some(())
                });
                sum.add_zeros(input.x.nrows() - next);
                complete
            } else {
                (0..input.x.nrows()).try_for_each(|sample| {
                    sum.add(term(sample)?);
                    Some(())
                })
            };
            let centered = complete
                .map(|()| sum.sum + ridge_change)
                .filter(|difference| difference.is_finite());
            let difference = match centered {
                Some(difference) => difference,
                None => {
                    // Keep the R objective's behaviour when a stencil leaves the
                    // ordinary floating-point range.
                    let before = beta_log2_r_objective(&input, candidate)?;
                    candidate[col] = forward;
                    beta_log2_r_objective(&input, candidate)? - before
                }
            };
            candidate[col] = beta[col];
            *value = difference / denominator;
        }
        Ok(gradient)
    }
}

/// The signed sample changes can nearly cancel at an optimum.
#[derive(Default)]
struct CompensatedSum {
    sum: f64,
    roundoff: f64,
}

impl CompensatedSum {
    fn add(&mut self, term: f64) {
        let increment = term - self.roundoff;
        let next = self.sum + increment;
        self.roundoff = (next - self.sum) - increment;
        self.sum = next;
    }

    /// Add `count` zeros: only the first ones can still move the roundoff.
    fn add_zeros(&mut self, count: usize) {
        for _ in 0..count {
            let before = (self.sum.to_bits(), self.roundoff.to_bits());
            self.add(0.0);
            if before == (self.sum.to_bits(), self.roundoff.to_bits()) {
                break;
            }
        }
    }
}

#[cfg(test)]
pub(super) fn beta_log2_r_centered_gradient(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    lower: f64,
    upper: f64,
    ndeps: &[f64],
) -> Result<Vec<f64>, DeseqError> {
    ROptimScratch::new(input.x)
        .for_row(input)
        .centered_gradient(beta, lower, upper, ndeps)
}

/// Buffers of the centered gradient, reused over the evaluations of a worker.
#[derive(Default)]
struct StencilScratch {
    candidate: Vec<f64>,
    /// Linear predictor of the columns before the perturbed one.
    prefix: Vec<f64>,
    /// Linear predictor at the perturbed point.
    eta: Vec<f64>,
}

fn add_column(eta: &mut [f64], column: &[f64], coefficient: f64) {
    for (eta, &x) in eta.iter_mut().zip(column) {
        *eta = x.mul_add(coefficient, *eta);
    }
}

/// The share of the smaller of mean and size in their sum, or `None` outside the range in
/// which the stencil formula is safe.
fn stencil_share(eta: f64, mu: f64, size: f64) -> Option<f64> {
    // Leave room for exp2 and the offset product at the other end of the
    // stencil. The direct R objective handles wider steps and extreme means.
    if eta.is_nan() || eta.abs() > 1020.0 {
        return None;
    }
    let total = mu + size;
    if mu < 3.0 * f64::MIN_POSITIVE || mu > f64::MAX / 3.0 || !total.is_finite() {
        return None;
    }
    let share = mu.min(size) / total;
    share.is_normal().then_some(share)
}

/// Changes of the loss of single samples of one gene.
struct LossChanges {
    size: f64,
    /// The last change of a linear predictor with its two exponentials.
    delta: f64,
    exponentials: (f64, f64),
}

impl LossChanges {
    fn new(size: f64) -> Self {
        Self {
            size,
            delta: 0.0,
            exponentials: (0.0_f64.exp_m1_p(), (-0.0_f64).exp_m1_p()),
        }
    }

    fn at(&mut self, count: f64, factor: f64, eta: f64, delta: f64) -> Option<f64> {
        if delta.abs() > 1.0 {
            return None;
        }
        let size = self.size;
        let mu = factor * 2.0_f64.powf_p(eta);
        let share = stencil_share(eta, mu, size)?;
        // Group indicators change all their samples by the same amount.
        if delta.to_bits() != self.delta.to_bits() {
            self.delta = delta;
            self.exponentials = (delta.exp_m1_p(), (-delta).exp_m1_p());
        }
        // The means satisfy mu_forward = mu * exp(delta). Evaluate the change
        // in log(size + mu) after factoring out the larger contribution. Terms
        // that depend only on the count or dispersion cancel exactly.
        Some(if mu <= size {
            let shifted = share * self.exponentials.0;
            (count + size).mul_add(shifted.ln_1p_p(), -count * delta)
        } else {
            let shifted = share * self.exponentials.1;
            (count + size).mul_add(shifted.ln_1p_p(), size * delta)
        })
    }
}

#[cfg(test)]
pub(super) fn beta_log2_numeric_gradient(
    input: &BetaOptimInput<'_>,
    beta: &[f64],
    lower: f64,
    upper: f64,
) -> Result<Vec<f64>, DeseqError> {
    const R_OPTIM_NDEPS: f64 = 1.0e-3;
    let mut gradient = Vec::with_capacity(beta.len());
    for col in 0..beta.len() {
        let forward = (beta[col] + R_OPTIM_NDEPS).min(upper);
        let forward_eps = forward - beta[col];
        let backward = (beta[col] - R_OPTIM_NDEPS).max(lower);
        let backward_eps = beta[col] - backward;
        let denominator = forward_eps + backward_eps;
        if !denominator.is_finite() || denominator <= 0.0 {
            return Err(DeseqError::UnsupportedFeature {
                feature: "optim fallback finite-difference gradient at degenerate bounds"
                    .to_string(),
            });
        }
        let mut forward_beta = beta.to_vec();
        forward_beta[col] = forward;
        let mut backward_beta = beta.to_vec();
        backward_beta[col] = backward;
        let forward_value = beta_log2_objective(input, &forward_beta)?;
        let backward_value = beta_log2_objective(input, &backward_beta)?;
        let Some(difference) = checked::add(forward_value, -backward_value) else {
            return Ok(vec![0.0; beta.len()]);
        };
        let Some(value) = checked::div(difference, denominator) else {
            return Ok(vec![0.0; beta.len()]);
        };
        gradient.push(value);
    }
    Ok(gradient)
}

#[cfg(test)]
#[test]
fn plain_sums_equal_the_checked_loop() {
    let x = DenseMatrix::from_row_major(
        5,
        3,
        &[
            1.0, 0.0, 0.3, 1.0, 1.0, -0.7, 1.0, 0.0, 2.0, 1.0, 1.0, 0.0, 1.0, 1.0, -1.5,
        ],
    )
    .unwrap();
    let nf = [0.7, 1.0, 1.4, 0.9, 2.2];
    let weights = [1.0, 0.0, 0.25, 0.9, 1.0];
    for counts in [[0, 3, 900, 1, 40], [0, 0, 0, 0, 0]] {
        for dispersion in [1e-8, 0.3, 40.0, 1e-300] {
            for weights in [None, Some(weights.as_slice())] {
                for beta in [
                    [2.0, -1.0, 0.4],
                    [0.0, 0.0, 0.0],
                    [-500.0, 3.0, 1.0],
                    [1100.0, 0.0, 0.0],
                ] {
                    let input = BetaOptimInput {
                        x: &x,
                        counts: &counts,
                        nf: &nf,
                        dispersion,
                        weights,
                        ridge_lambda: &[0.0, 1e-6, 2.0],
                    };
                    let mut plain = BetaObjectiveScratch::new(3).unwrap();
                    let value = evaluate_beta_log2(&input, &beta, &mut plain).unwrap();
                    let mut checked = BetaObjectiveScratch::new(3).unwrap();
                    let expected = check_samples(&input, &beta, &mut checked).unwrap();
                    assert_eq!(value.to_bits(), expected.to_bits());
                    assert_eq!(plain.gradient, checked.gradient);
                    assert_eq!(plain.hessian.as_slice(), checked.hessian.as_slice());
                    if value < INVALID_BETA_OBJECTIVE {
                        assert_eq!(plain.predictors, checked.predictors);
                        assert_eq!(plain.means, checked.means);
                    }
                }
            }
        }
    }
}
