use rcompat_numeric::math::dense::Cholesky;
use std::ops::{Add, Div, Mul, Neg, Sub};

use super::*;

pub(super) fn refine_coefficients<const LOG2: bool>(
    input: BetaOptimInput<'_>,
    beta: &mut Vec<f64>,
) -> Result<bool, DeseqError> {
    let columns = beta.len();
    let mut trial = beta.clone();
    let mut score = vec![Wide::ZERO; columns];
    let mut slopes = vec![0.0; input.x.nrows()];
    let Some(mut norm) = smooth_score::<LOG2>(input, beta, &mut score, &mut slopes) else {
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
            let scale = if LOG2 { std::f64::consts::LN_2 } else { 1.0 };
            hessian[(col, col)] += input.ridge_lambda[col] * scale * scale;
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
        if trial.iter().zip(beta.iter()).any(|(change, value)| {
            !change.is_finite() || change.abs() > 1e-10 * value.abs().max(1.0)
        }) && !(LOG2 && predictor_step_is_local(input.x, &trial))
        {
            break;
        }
        for (value, &coefficient) in trial.iter_mut().zip(beta.iter()) {
            *value += coefficient;
        }
        if trial == *beta {
            break;
        }
        let Some(trial_norm) = smooth_score::<LOG2>(input, &trial, &mut score, &mut slopes) else {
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

fn predictor_step_is_local(design: &DenseMatrix, change: &[f64]) -> bool {
    let limit = f64::EPSILON.sqrt();
    (0..design.nrows()).all(|sample| {
        checked_row_dot_slice(design, sample, change)
            .is_ok_and(|delta| (std::f64::consts::LN_2 * delta).abs() <= limit)
    })
}

fn smooth_score<const LOG2: bool>(
    input: BetaOptimInput<'_>,
    beta: &[f64],
    score: &mut [Wide],
    slopes: &mut [f64],
) -> Option<f64> {
    let scale = if LOG2 { Wide::LN_2 } else { Wide::ONE };
    let scale_squared = scale * scale;
    let dispersion = Wide::from(input.dispersion);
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
        let mean = offset * (scale * eta).exp()?;
        if !mean.hi.is_normal() {
            return None;
        }
        let count = Wide::from(f64::from(count));
        let denominator = Wide::ONE + dispersion * mean;
        let residual = scale * (count - mean) / denominator * Wide::from(weight);
        let curvature =
            scale_squared * (mean / denominator) * ((Wide::ONE + dispersion * count) / denominator);
        *slope = curvature.rounded() * weight;
        for (col, total) in score.iter_mut().enumerate() {
            *total = *total + Wide::from(input.x[(sample, col)]) * residual;
        }
    }
    for (col, total) in score.iter_mut().enumerate() {
        *total =
            *total - scale_squared * Wide::from(input.ridge_lambda[col]) * Wide::from(beta[col]);
    }
    score.iter().try_fold(0.0_f64, |norm, total| {
        let value = total.rounded().abs();
        value.is_finite().then_some(norm.max(value))
    })
}

// For each exact 1/j!, the nearest binary64 value and the rounded residual.
const EXP_TAYLOR: [(f64, f64); 25] = [
    (1.0, 0.0),
    (1.0, 0.0),
    (0.5, 0.0),
    (0.16666666666666666, 9.25185853854297e-18),
    (0.041666666666666664, 2.3129646346357427e-18),
    (0.008333333333333333, 1.1564823173178714e-19),
    (0.001388888888888889, -5.300543954373577e-20),
    (0.0001984126984126984, 1.7209558293420705e-22),
    (2.48015873015873e-05, 2.1511947866775882e-23),
    (2.7557319223985893e-06, -1.858393274046472e-22),
    (2.755731922398589e-07, 2.3767714622250297e-23),
    (2.505210838544172e-08, -1.448814070935912e-24),
    (2.08767569878681e-09, -1.20734505911326e-25),
    (1.6059043836821613e-10, 1.2585294588752098e-26),
    (1.1470745597729725e-11, 2.0655512752830745e-28),
    (7.647163731819816e-13, 7.03872877733453e-30),
    (4.779477332387385e-14, 4.399205485834081e-31),
    (2.8114572543455206e-15, 1.6508842730861433e-31),
    (1.5619206968586225e-16, 1.1910679660273754e-32),
    (8.22063524662433e-18, 2.2141894119604265e-34),
    (4.110317623312165e-19, 1.4412973378659527e-36),
    (1.9572941063391263e-20, -1.3643503830087908e-36),
    (8.896791392450574e-22, -7.911402614872376e-38),
    (3.868170170630684e-23, -8.843177655482344e-40),
    (1.6117375710961184e-24, -3.6846573564509766e-41),
];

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
        let r_squared = remainder * remainder;
        let degree = EXP_TAYLOR.len() - 1;
        let (hi, lo) = EXP_TAYLOR[degree];
        let mut even = Self { hi, lo };
        let mut odd = Self::ZERO;
        for pair in EXP_TAYLOR[..degree].as_chunks::<2>().0.iter().rev() {
            let (hi, lo) = pair[0];
            even = Self { hi, lo } + even * r_squared;
            let (hi, lo) = pair[1];
            odd = Self { hi, lo } + odd * r_squared;
        }
        let polynomial = even + odd * remainder;
        let bits = ((exponent as i64 + 1023) as u64) << 52;
        Some(polynomial * Self::from(f64::from_bits(bits)))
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
