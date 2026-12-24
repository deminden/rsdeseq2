//! Crossproducts of designs with up to four columns.

use super::*;

/// Working weights and crossproduct at the last dispersion.
///
/// The line search takes the slope where it has just evaluated the objective,
/// and both need them.
#[derive(Default)]
pub(super) struct NarrowCrossproduct {
    alpha: Option<f64>,
    weights: Vec<f64>,
    /// Upper triangle by rows.
    xtwx: [f64; 10],
}

impl NarrowCrossproduct {
    /// Forget the previous gene.
    pub(super) fn clear(&mut self) {
        self.alpha = None;
    }
}

/// Fill the crossproduct, and its derivative if asked.
///
/// Every entry is summed in sample order. A product with a zero design value
/// leaves its sum unchanged, so none is skipped. Returns `false`, with the
/// matrices unspecified, when a mean or a sum is unusable; the general path
/// then finds the first failure.
pub(super) fn fill<const DERIVATIVE: bool>(
    design: &DesignMatrix,
    mu: &[f64],
    alpha: f64,
    state: &mut NarrowCrossproduct,
    matrices: &mut CoxReidDesignMatrices,
) -> Result<bool, DeseqError> {
    let rows = design.matrix().as_slice();
    let columns = design.n_coefficients();
    matrices.prepare::<DERIVATIVE, false>(columns)?;
    Ok(match columns {
        1 => fill_columns::<1, 1, DERIVATIVE>(rows, mu, alpha, state, matrices),
        2 => fill_columns::<2, 3, DERIVATIVE>(rows, mu, alpha, state, matrices),
        3 => fill_columns::<3, 6, DERIVATIVE>(rows, mu, alpha, state, matrices),
        4 => fill_columns::<4, 10, DERIVATIVE>(rows, mu, alpha, state, matrices),
        _ => false,
    })
}

fn fill_columns<const P: usize, const E: usize, const DERIVATIVE: bool>(
    rows: &[f64],
    mu: &[f64],
    alpha: f64,
    state: &mut NarrowCrossproduct,
    matrices: &mut CoxReidDesignMatrices,
) -> bool {
    let (rows, _) = rows.as_chunks::<P>();
    if state.alpha != Some(alpha) {
        state.alpha = None;
        if !working_weights(mu, alpha, &mut state.weights) {
            return false;
        }
        let sums = crossproduct::<P, E>(rows, &state.weights, |weight| weight);
        if !sums.iter().all(|sum| sum.is_finite()) {
            return false;
        }
        state.xtwx[..E].copy_from_slice(&sums);
        state.alpha = Some(alpha);
    }
    store::<P>(&state.xtwx, &mut matrices.xtwx);
    if DERIVATIVE {
        let sums = crossproduct::<P, E>(rows, &state.weights, |weight| -(weight * weight));
        if !sums.iter().all(|sum| sum.is_finite()) {
            return false;
        }
        store::<P>(&sums, &mut matrices.d_xtwx);
    }
    true
}

/// The weights of `cox_reid_weight_terms_for_order`, and whether every mean is
/// positive and finite.
fn working_weights(mu: &[f64], alpha: f64, weights: &mut Vec<f64>) -> bool {
    let shape = alpha.recip();
    let mut valid = true;
    weights.clear();
    weights.extend(mu.iter().map(|&mu| {
        valid &= mu.is_finite() & (mu > 0.0);
        let product = mu * alpha;
        let ratio = if product.is_finite() {
            product * (1.0 + product).recip()
        } else {
            1.0
        };
        ratio * shape
    }));
    valid
}

fn crossproduct<const P: usize, const E: usize>(
    rows: &[[f64; P]],
    weights: &[f64],
    transform: impl Fn(f64) -> f64,
) -> [f64; E] {
    let mut sums = [0.0; E];
    for (row, &weight) in rows.iter().zip(weights) {
        let weight = transform(weight);
        let mut entry = 0;
        for left in 0..P {
            for right in left..P {
                sums[entry] += row[left] * row[right] * weight;
                entry += 1;
            }
        }
    }
    sums
}

fn store<const P: usize>(upper: &[f64], matrix: &mut DenseMatrix) {
    let mut entry = 0;
    for left in 0..P {
        for right in left..P {
            matrix[(left, right)] = upper[entry];
            matrix[(right, left)] = upper[entry];
            entry += 1;
        }
    }
}
