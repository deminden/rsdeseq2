//! The sums of the portable likelihood and score without checks per sample.
//!
//! Terms and their order are those of `compatible_likelihood_sum` and
//! `compatible_score_sum`. A result that is not finite, or `None`, sends the
//! caller to those functions, which name the first failing sample.

use super::*;

const BLOCK: usize = 32;

/// Terms of the counts below 32, calculated once per evaluation.
struct LowCounts([f64; 32]);

impl LowCounts {
    fn new(counts: &[u32], zero: f64, term: impl Fn(f64) -> f64) -> Self {
        let present = counts
            .iter()
            .filter(|&&count| count < 32)
            .fold(0_u32, |mask, &count| mask | 1 << count);
        let mut values = [0.0; 32];
        values[0] = zero;
        let mut rest = present & !1;
        while rest != 0 {
            let count = rest.trailing_zeros();
            values[count as usize] = term(f64::from(count));
            rest &= rest - 1;
        }
        Self(values)
    }

    #[inline]
    fn get(&self, count: u32, term: impl Fn(f64) -> f64) -> f64 {
        match self.0.get(count as usize) {
            Some(&value) => value,
            None => term(f64::from(count)),
        }
    }
}

fn usable(mu: &[f64], largest: f64) -> bool {
    mu.iter()
        .fold(true, |usable, &mu| usable & (mu > 0.0) & (mu <= largest))
}

/// Multiply the terms by their weights and add them in sample order.
#[inline]
fn add_terms(total: &mut f64, terms: &[f64], weights: Option<&[f64]>, start: usize) {
    match weights {
        Some(weights) => {
            for (term, weight) in terms.iter().zip(&weights[start..]) {
                *total += weight * term;
            }
        }
        None => {
            for term in terms {
                *total += term;
            }
        }
    }
}

/// `logs` holds `ln(1 + mu * alpha)`.
pub(super) fn likelihood_sum(
    counts: &[u32],
    mu: &[f64],
    logs: &[f64],
    weights: Option<&[f64]>,
    inv_alpha: f64,
) -> Option<f64> {
    if !usable(mu, f64::MAX - inv_alpha) {
        return None;
    }
    let mut total = 0.0;
    let mut terms = [0.0; BLOCK];
    if inv_alpha > 10.0 {
        let correction = stirling_log_gamma_correction(inv_alpha);
        let gamma = |y: f64| centered_dispersion_gamma(y, inv_alpha, correction);
        let low = LowCounts::new(counts, 0.0, gamma);
        for (block, (counts, logs)) in counts.chunks(BLOCK).zip(logs.chunks(BLOCK)).enumerate() {
            let terms = &mut terms[..counts.len()];
            for ((term, &count), log) in terms.iter_mut().zip(counts).zip(logs) {
                *term = low.get(count, gamma) - (f64::from(count) + inv_alpha) * log;
            }
            add_terms(&mut total, terms, weights, block * BLOCK);
        }
        return Some(total);
    }
    let shape_term = dispersion_lgamma(inv_alpha);
    let gamma = |y: f64| dispersion_lgamma(y + inv_alpha);
    let low = LowCounts::new(counts, shape_term, gamma);
    let blocks = counts
        .chunks(BLOCK)
        .zip(mu.chunks(BLOCK))
        .zip(logs.chunks(BLOCK));
    for (block, ((counts, mu), logs)) in blocks.enumerate() {
        let terms = &mut terms[..counts.len()];
        for (((term, &count), mu), log) in terms.iter_mut().zip(counts).zip(mu).zip(logs) {
            let log_product = if count == 0 {
                0.0
            } else {
                f64::from(count) * libm::log(mu + inv_alpha)
            };
            *term = low.get(count, gamma) - shape_term - log_product - inv_alpha * log;
        }
        add_terms(&mut total, terms, weights, block * BLOCK);
    }
    Some(total)
}

/// `logs` holds `ln(1 + mu * alpha)`.
pub(super) fn score_sum(
    counts: &[u32],
    mu: &[f64],
    logs: &[f64],
    weights: Option<&[f64]>,
    alpha: f64,
    inv_alpha: f64,
) -> Option<f64> {
    if alpha < 1e-100 || !usable(mu, f64::MAX / alpha.max(1.0)) {
        return None;
    }
    let shape_term = dispersion_digamma(inv_alpha);
    let digamma = |y: f64| dispersion_digamma(y + inv_alpha);
    let low = LowCounts::new(counts, shape_term, digamma);
    let mut total = 0.0;
    let mut gamma = [0.0; BLOCK];
    let mut terms = [0.0; BLOCK];
    let blocks = counts
        .chunks(BLOCK)
        .zip(mu.chunks(BLOCK))
        .zip(logs.chunks(BLOCK));
    for (block, ((counts, mu), logs)) in blocks.enumerate() {
        let samples = counts.len();
        for (gamma, &count) in gamma.iter_mut().zip(counts) {
            *gamma = low.get(count, digamma);
        }
        for sample in 0..samples {
            let product = mu[sample] * alpha;
            let inverse = (1.0 + product).recip();
            terms[sample] = shape_term + logs[sample] - product * inverse - gamma[sample]
                + f64::from(counts[sample]) * (alpha * inverse);
        }
        add_terms(&mut total, &terms[..samples], weights, block * BLOCK);
    }
    Some(total)
}
