//! Elementary expression semantics shared by formula and posterior calculations.

use crate::numeric::math::ProfileMath;
// The expression-level exponential rounds its first-order expansion near zero.
// Internal distribution kernels retain their ordinary mathematical exp calls.
#[doc(hidden)]
pub fn language_exp(x: f64) -> f64 {
    if x.abs() <= f64::EPSILON.sqrt() {
        1.0 + x
    } else {
        x.exp_p()
    }
}

// Vector expression evaluation handles exact zero before the small-argument
// branch. Keep these semantics out of distribution and optimizer kernels.
#[doc(hidden)]
pub fn language_log1p(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else if x.abs() <= f64::EPSILON {
        x
    } else {
        x.ln_1p_p()
    }
}
#[doc(hidden)]
pub fn language_expm1(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else if x.abs() <= f64::EPSILON {
        x
    } else {
        x.exp_m1_p()
    }
}

/// The remainder after the constant and linear terms of the exponential.
pub fn expm1mx(x: f64) -> f64 {
    if x == f64::INFINITY {
        return x;
    }
    if x.abs() > 1.0 {
        return x.exp_m1_p() - x;
    }
    let mut term = 0.5 * x * x;
    let mut sum = term;
    for k in 2..128 {
        term *= x / (f64::from(k) + 1.0);
        sum += term;
        if term.abs() <= sum.abs() * f64::EPSILON {
            break;
        }
    }
    sum
}
