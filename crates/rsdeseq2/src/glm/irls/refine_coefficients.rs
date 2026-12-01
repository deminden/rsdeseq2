use rcompat_numeric::math::dense::Cholesky;
use std::ops::{Add, Div, Mul, Neg, Sub};

use super::*;

pub(super) fn refine_small_coefficients(
    input: BetaOptimInput<'_>,
    min_mu: f64,
    beta: &mut Vec<f64>,
) -> Result<bool, DeseqError> {
    if beta.iter().all(|value| value.abs() > 1e-3) {
        return Ok(false);
    }

    let columns = beta.len();
    let mut trial = beta.clone();
    let mut score = vec![Wide::ZERO; columns];
    let mut slopes = vec![0.0; input.x.nrows()];
    let Some(mut norm) = fixed_point_score(input, min_mu, beta, &mut score, &mut slopes) else {
        return Ok(false);
    };
    let mut changed = false;
    for _ in 0..4 {
        let mut hessian = try_zero_matrix(columns, columns, "IRLS residual correction")?;
        for col in 0..columns {
            for row in col..columns {
                let value = slopes
                    .iter()
                    .zip(input.x.column(row))
                    .zip(input.x.column(col))
                    .map(|((&slope, &x), &y)| (x * slope) * y)
                    .sum::<f64>();
                hessian[(row, col)] = value;
            }
            hessian[(col, col)] += input.ridge_lambda[col];
        }
        let value_roundoff = beta
            .iter()
            .map(|&coefficient| coefficient.abs().next_up() - coefficient.abs())
            .sum::<f64>();
        let score_roundoff = value_roundoff
            * hessian
                .as_slice()
                .iter()
                .map(|value| value.abs())
                .fold(0.0, f64::max);
        let Some(factor) = Cholesky::new(hessian) else {
            break;
        };
        for (residual, delta) in score.iter().zip(&mut trial) {
            *delta = residual.rounded();
        }
        factor.solve_in_place(&mut trial);
        if trial
            .iter()
            .any(|change| !change.is_finite() || change.abs() > 1e-10)
        {
            break;
        }
        for (value, &coefficient) in trial.iter_mut().zip(beta.iter()) {
            *value += coefficient;
        }
        if trial == *beta {
            break;
        }
        let Some(trial_norm) = fixed_point_score(input, min_mu, &trial, &mut score, &mut slopes)
        else {
            break;
        };
        if trial_norm >= norm && trial_norm > score_roundoff {
            break;
        }
        std::mem::swap(beta, &mut trial);
        changed = true;
        if trial_norm <= score_roundoff {
            break;
        }
        norm = trial_norm;
    }
    Ok(changed)
}

fn fixed_point_score(
    input: BetaOptimInput<'_>,
    min_mu: f64,
    beta: &[f64],
    score: &mut [Wide],
    slopes: &mut [f64],
) -> Option<f64> {
    let floor = Wide::from(min_mu);
    let dispersion = Wide::from(input.dispersion);
    let mut log_floor = None;
    score.fill(Wide::ZERO);
    for (sample, (&count, slope)) in input.counts.iter().zip(slopes).enumerate() {
        let eta = beta
            .iter()
            .enumerate()
            .fold(Wide::ZERO, |eta, (col, &coefficient)| {
                eta + Wide::from(input.x[(sample, col)]) * Wide::from(coefficient)
            });
        let weight = input.weights.map_or(1.0, |weights| weights[sample]);
        let offset = Wide::from(input.nf[sample]);
        let mean = offset * eta.exp()?;
        if !mean.hi.is_normal() {
            return None;
        }
        let count = Wide::from(f64::from(count));
        let (residual, curvature) = if mean.rounded() < min_mu {
            let log_floor = *log_floor.get_or_insert(floor.ln()?);
            let working_mean = floor / (Wide::ONE + dispersion * floor);
            let residual =
                working_mean * (log_floor - offset.ln()? - eta + count / floor - Wide::ONE);
            (residual, working_mean)
        } else {
            let denominator = Wide::ONE + dispersion * mean;
            let fitted_weight = mean / denominator;
            (
                (count - mean) / denominator,
                fitted_weight * ((Wide::ONE + dispersion * count) / denominator),
            )
        };
        let residual = residual * Wide::from(weight);
        *slope = curvature.rounded() * weight;
        for (col, total) in score.iter_mut().enumerate() {
            *total = *total + Wide::from(input.x[(sample, col)]) * residual;
        }
    }
    for (col, total) in score.iter_mut().enumerate() {
        *total = *total - Wide::from(input.ridge_lambda[col]) * Wide::from(beta[col]);
    }
    score.iter().try_fold(0.0_f64, |norm, total| {
        let value = total.rounded().abs();
        value.is_finite().then_some(norm.max(value))
    })
}

#[derive(Clone, Copy)]
struct Wide {
    hi: f64,
    lo: f64,
}

impl Wide {
    const ZERO: Self = Self { hi: 0.0, lo: 0.0 };
    const ONE: Self = Self { hi: 1.0, lo: 0.0 };
    const LN_2: Self = Self {
        hi: std::f64::consts::LN_2,
        lo: 2.319_046_813_846_299_6e-17,
    };

    fn normalize(a: f64, b: f64) -> Self {
        let hi = a + b;
        let split = hi - a;
        let lo = (a - (hi - split)) + (b - split);
        Self { hi, lo }
    }

    fn rounded(self) -> f64 {
        self.hi + self.lo
    }

    fn exp(self) -> Option<Self> {
        let exponent = (self.hi * std::f64::consts::LOG2_E).round();
        if !(-1022.0..=1023.0).contains(&exponent) {
            return None;
        }
        let remainder = self - Self::LN_2 * Self::from(exponent);
        let mut polynomial = Self::ONE;
        for order in (1..=24).rev() {
            polynomial = Self::ONE + (polynomial * remainder) / Self::from(f64::from(order));
        }
        let bits = ((exponent as i64 + 1023) as u64) << 52;
        Some(polynomial * Self::from(f64::from_bits(bits)))
    }

    fn ln(self) -> Option<Self> {
        let estimate = Self::from(self.hi.ln_p());
        let fitted = estimate.exp()?;
        Some(estimate + (self - fitted) / fitted)
    }
}

impl From<f64> for Wide {
    fn from(hi: f64) -> Self {
        Self { hi, lo: 0.0 }
    }
}

impl Add for Wide {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        let sum = Self::normalize(self.hi, rhs.hi);
        Self::normalize(sum.hi, sum.lo + self.lo + rhs.lo)
    }
}

impl Neg for Wide {
    type Output = Self;

    fn neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

impl Sub for Wide {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for Wide {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        let hi = self.hi * rhs.hi;
        let lo = self.hi.mul_add(rhs.hi, -hi) + self.hi * rhs.lo + self.lo * rhs.hi;
        Self::normalize(hi, lo)
    }
}

impl Div for Wide {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let quotient = Self::from(self.hi / rhs.hi);
        let remainder = self - quotient * rhs;
        Self::normalize(quotient.hi, remainder.hi / rhs.hi)
    }
}
