use crate::math::elementary::expm1mx;
use crate::probability::log1pmx;
use rcompat_numeric::math::dense::Cholesky;

use super::*;

pub(super) fn polish_beta_log2(
    objective: &mut BetaObjective<'_, '_>,
    output: &mut BoundedOptimizationOutput,
    bounds: (f64, f64),
    max_iterations: usize,
) -> Result<(), DeseqError> {
    let input = objective.input;
    let beta = &mut output.parameters;
    let mut trial = beta.clone();
    let mut rounding_scale = vec![0.0; beta.len()];
    output.converged = false;
    for iteration in 0..=max_iterations {
        let (gradient, hessian) = objective.derivatives(beta)?;
        gradient_roundoff(input, beta, &mut rounding_scale);
        let projected = |value, gradient| {
            if active_bound(value, gradient, bounds) {
                0.0
            } else {
                gradient
            }
        };
        if beta
            .iter()
            .zip(gradient)
            .zip(&rounding_scale)
            .all(|((&value, &grad), &scale)| projected(value, grad).abs() <= scale)
        {
            output.converged = true;
            break;
        }
        if iteration == max_iterations {
            break;
        }
        let Some(direction) = newton_direction(beta, gradient, hessian, bounds) else {
            break;
        };
        let norm = gradient
            .iter()
            .zip(beta.iter())
            .map(|(&grad, &value)| projected(value, grad).abs())
            .fold(0.0, f64::max);
        output.iterations += 1;
        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..64 {
            for ((target, &value), &change) in trial.iter_mut().zip(beta.iter()).zip(&direction) {
                *target = change.mul_add(step, value).clamp(bounds.0, bounds.1);
            }
            if trial == *beta {
                // A full, feasible Newton correction below coefficient
                // resolution means the rounded parameters can no longer move.
                output.converged = step == 1.0;
                break;
            }
            let change = objective_change(input, beta, &trial);
            if change < 0.0
                || change == 0.0
                    && objective
                        .gradient(&trial)?
                        .iter()
                        .zip(&trial)
                        .map(|(&grad, &value)| projected(value, grad).abs())
                        .fold(0.0, f64::max)
                        < norm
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
    output.value = objective.value(beta)?;
    Ok(())
}

fn active_bound(value: f64, gradient: f64, (lower, upper): (f64, f64)) -> bool {
    (value <= lower && gradient > 0.0) || (value >= upper && gradient < 0.0)
}

fn newton_direction(
    beta: &[f64],
    gradient: &[f64],
    hessian: &DenseMatrix,
    bounds: (f64, f64),
) -> Option<Vec<f64>> {
    let active = beta
        .iter()
        .zip(gradient)
        .map(|(&value, &grad)| active_bound(value, grad, bounds))
        .collect::<Vec<_>>();
    let mut system = hessian.clone();
    let mut rhs = gradient.iter().map(|&value| -value).collect::<Vec<_>>();
    for (col, &fixed) in active.iter().enumerate() {
        if fixed {
            for row in 0..beta.len() {
                system[(col, row)] = 0.0;
                system[(row, col)] = 0.0;
            }
            system[(col, col)] = 1.0;
            rhs[col] = 0.0;
        }
    }
    let factor = Cholesky::new(system)?;
    factor.solve_in_place(&mut rhs);
    rhs.iter().all(|value| value.is_finite()).then_some(rhs)
}

fn gradient_roundoff(input: BetaOptimInput<'_>, beta: &[f64], scale: &mut [f64]) {
    const LN_2: f64 = std::f64::consts::LN_2;
    scale.fill(0.0);
    for (sample, &count) in input.counts.iter().enumerate() {
        let eta = row_product(input.x, sample, beta.iter().copied());
        let mu = input.nf[sample] * 2.0_f64.powf_p(eta);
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

fn objective_change(input: BetaOptimInput<'_>, start: &[f64], end: &[f64]) -> f64 {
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
        let eta = row_product(input.x, sample, start.iter().copied());
        let delta = LN_2 * row_product(input.x, sample, end.iter().zip(start).map(|(a, b)| a - b));
        let mu = input.nf[sample] * 2.0_f64.powf_p(eta);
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
