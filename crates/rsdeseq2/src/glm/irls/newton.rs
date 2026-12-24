use crate::math::elementary::expm1mx;
use crate::probability::log1pmx;
use rcompat_numeric::math::dense::Cholesky;

use super::*;

pub(super) fn polish_beta_log2(
    objective: &mut BetaObjective<'_, '_>,
    output: &mut BoundedOptimizationOutput,
    max_iterations: usize,
) -> Result<(), DeseqError> {
    let input = objective.input;
    let beta = &mut output.parameters;
    let mut trial = beta.clone();
    let mut rounding_scale = vec![0.0; beta.len()];
    let mut start_means = Vec::new();
    output.converged = false;
    for iteration in 0..=max_iterations {
        if objective.value(beta)? >= INVALID_BETA_OBJECTIVE {
            break;
        }
        objective.derivatives(beta)?;
        let (predictors, means) = objective.last_means();
        gradient_roundoff(input, beta, predictors, means, &mut rounding_scale);
        start_means.clear();
        start_means.extend_from_slice(means);
        let (gradient, hessian) = objective.derivatives(beta)?;
        if gradient
            .iter()
            .zip(&rounding_scale)
            .all(|(&grad, &scale)| grad.abs() <= scale)
        {
            output.converged = true;
            break;
        }
        if iteration == max_iterations {
            break;
        }
        let Some(factor) = Cholesky::new(hessian.clone()) else {
            break;
        };
        let mut direction = gradient.iter().map(|&value| -value).collect::<Vec<_>>();
        factor.solve_in_place(&mut direction);
        if direction.iter().any(|value| !value.is_finite()) {
            break;
        }
        let norm = finite_abs_max(gradient);
        output.iterations += 1;
        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..64 {
            for ((target, &value), &change) in trial.iter_mut().zip(beta.iter()).zip(&direction) {
                *target = change.mul_add(step, value);
            }
            if trial == *beta {
                // A full Newton correction below coefficient resolution
                // means the rounded parameters can no longer move.
                output.converged = step == 1.0;
                break;
            }
            let change = objective_change(input, beta, &start_means, &trial);
            if change <= 0.0
                && objective.value(&trial)? < INVALID_BETA_OBJECTIVE
                && (change < 0.0 || finite_abs_max(objective.gradient(&trial)?) < norm)
            {
                std::mem::swap(beta, &mut trial);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    if output.converged
        && coefficient_roundoff_matters(objective.derivatives(beta)?.1, &rounding_scale, beta)
    {
        refine_coefficients::<true>(input, beta)?;
    }
    output.value = objective.value(beta)?;
    Ok(())
}

fn coefficient_roundoff_matters(hessian: &DenseMatrix, score_scale: &[f64], beta: &[f64]) -> bool {
    let Some(factor) = Cholesky::new(hessian.clone()) else {
        return true;
    };
    let mut perturbation = vec![0.0; beta.len()];
    let mut error = vec![0.0; beta.len()];
    for (col, &scale) in score_scale.iter().enumerate() {
        perturbation.fill(0.0);
        perturbation[col] = scale;
        factor.solve_in_place(&mut perturbation);
        for ((bound, change), coefficient) in error.iter_mut().zip(&perturbation).zip(beta) {
            *bound += change.abs();
            if *bound > 1e-13 * coefficient.abs() {
                return true;
            }
        }
    }
    false
}

fn gradient_roundoff(
    input: BetaOptimInput<'_>,
    beta: &[f64],
    predictors: &[f64],
    means: &[f64],
    scale: &mut [f64],
) {
    const LN_2: f64 = std::f64::consts::LN_2;
    scale.fill(0.0);
    for (sample, &count) in input.counts.iter().enumerate() {
        let (eta, mu) = (predictors[sample], means[sample]);
        let count = f64::from(count);
        let weight = input.weights.map_or(1.0, |row| row[sample]);
        let denom = 1.0 + input.dispersion * mu;
        let score = (count - mu) / denom;
        let mean_roundoff = mu / denom * ((1.0 + input.dispersion * count) / denom);
        let row_scale = weight * LN_2 * (score.abs() + mean_roundoff * (2.0 + eta.abs()));
        for (col, total) in scale.iter_mut().enumerate() {
            *total += input.x[(sample, col)].abs() * row_scale;
        }
    }
    for (col, total) in scale.iter_mut().enumerate() {
        *total = 4.0
            * f64::EPSILON
            * (*total + (LN_2 * LN_2 * input.ridge_lambda[col] * beta[col]).abs());
    }
}

/// The change of the objective from `start`, with its `means`, to `end`.
fn objective_change(input: BetaOptimInput<'_>, start: &[f64], means: &[f64], end: &[f64]) -> f64 {
    const LN_2: f64 = std::f64::consts::LN_2;
    let mut sum = 0.0;
    let mut correction = 0.0;
    let mut add = |value: f64| {
        let term = value - correction;
        let next = sum + term;
        correction = (next - sum) - term;
        sum = next;
    };
    for (sample, &count) in input.counts.iter().enumerate() {
        let delta = LN_2 * row_product(input.x, sample, end.iter().zip(start).map(|(a, b)| a - b));
        let mu = means[sample];
        let weight = input.weights.map_or(1.0, |row| row[sample]);
        add(weight * sample_loss_change(f64::from(count), mu, input.dispersion, delta));
    }
    for ((&lambda, &from), &to) in input.ridge_lambda.iter().zip(start).zip(end) {
        add(0.5 * LN_2 * LN_2 * lambda * (to - from) * (to + from));
    }
    sum
}

fn row_product(x: &DenseMatrix, sample: usize, coefficients: impl Iterator<Item = f64>) -> f64 {
    coefficients.enumerate().fold(0.0, |eta, (col, value)| {
        x[(sample, col)].mul_add(value, eta)
    })
}

fn sample_loss_change(count: f64, mu: f64, dispersion: f64, delta: f64) -> f64 {
    let size = dispersion.recip();
    let total = size + mu;
    let share = mu.min(size) / total;
    let (shift, linear) = if mu <= size {
        (delta, -count * delta)
    } else {
        (-delta, size * delta)
    };
    if shift.abs() <= 0.5 {
        let slope = (mu - count) / (1.0 + dispersion * mu);
        let nonlinear = log1pmx(share * shift.exp_m1_p()) + share * expm1mx(shift);
        return (count + size).mul_add(nonlinear, slope * delta);
    }
    let ratio = if shift > 700.0 {
        let weight = mu.min(size).ln_p() - total.ln_p();
        let a = weight + shift;
        let b = (-share).ln_1p_p();
        let high = a.max(b);
        high + (-(a - b).abs()).exp_p().ln_1p_p()
    } else {
        (share * shift.exp_m1_p()).ln_1p_p()
    };
    (count + size).mul_add(ratio, linear)
}
