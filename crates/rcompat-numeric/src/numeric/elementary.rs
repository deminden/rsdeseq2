//! Stable remainders for profile-aware elementary functions.

use super::math::ProfileMath;

/// Stable remainder log(1+x)-x, needed in gamma and beta log densities.
pub fn log1pmx(x: f64) -> f64 {
    if x.abs() > 0.125 {
        return x.ln_1p_p() - x;
    }
    let mut term = -0.5 * x * x;
    let mut sum = term;
    for k in 2..128 {
        let k = f64::from(k);
        term *= -x * k / (k + 1.0);
        sum += term;
        if term.abs() <= sum.abs() * f64::EPSILON {
            break;
        }
    }
    sum
}
