//! The sums of the portable likelihood and score without checks per sample.
//!
//! Terms and their order are those of `compatible_likelihood_sum` and
//! `compatible_score_sum`. A result that is not finite, or `None`, sends the
//! caller to those functions, which name the first failing sample.

use super::distinct_counts::DistinctCounts;
use super::*;

const BLOCK: usize = 32;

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
    distinct: &mut DistinctCounts,
    mu: &[f64],
    logs: &[f64],
    weights: Option<&[f64]>,
    inv_alpha: f64,
) -> Option<f64> {
    if !means_within(mu, f64::MAX - inv_alpha) {
        return None;
    }
    let mut total = 0.0;
    let mut terms = [0.0; BLOCK];
    if inv_alpha > 10.0 {
        let gammas = distinct.centered_gammas(inv_alpha);
        for (block, (counts, logs)) in counts.chunks(BLOCK).zip(logs.chunks(BLOCK)).enumerate() {
            let terms = &mut terms[..counts.len()];
            let samples = counts.iter().zip(logs).zip(gammas.from(block * BLOCK));
            for (term, ((&count, log), gamma)) in terms.iter_mut().zip(samples) {
                *term = gamma - (f64::from(count) + inv_alpha) * log;
            }
            add_terms(&mut total, terms, weights, block * BLOCK);
        }
        return Some(total);
    }
    let shape_term = dispersion_lgamma(inv_alpha);
    let gammas = distinct.log_gammas(inv_alpha, shape_term);
    let blocks = counts
        .chunks(BLOCK)
        .zip(mu.chunks(BLOCK))
        .zip(logs.chunks(BLOCK));
    for (block, ((counts, mu), logs)) in blocks.enumerate() {
        let terms = &mut terms[..counts.len()];
        let gammas = gammas.from(block * BLOCK);
        let samples = counts.iter().zip(mu).zip(logs).zip(gammas);
        for (term, (((&count, mu), log), gamma)) in terms.iter_mut().zip(samples) {
            let log_product = if count == 0 {
                0.0
            } else {
                f64::from(count) * libm::log(mu + inv_alpha)
            };
            *term = gamma - shape_term - log_product - inv_alpha * log;
        }
        add_terms(&mut total, terms, weights, block * BLOCK);
    }
    Some(total)
}

/// `logs` holds `ln(1 + mu * alpha)`.
pub(super) fn score_sum(
    counts: &[u32],
    distinct: &mut DistinctCounts,
    mu: &[f64],
    logs: &[f64],
    weights: Option<&[f64]>,
    alpha: f64,
) -> Option<f64> {
    let inv_alpha = alpha.recip();
    if alpha < 1e-100 || !means_within(mu, f64::MAX / alpha.max(1.0)) {
        return None;
    }
    let shape_term = dispersion_digamma(inv_alpha);
    let gammas = distinct.digammas(inv_alpha, shape_term);
    let mut total = 0.0;
    let mut gamma = [0.0; BLOCK];
    let mut terms = [0.0; BLOCK];
    let blocks = counts
        .chunks(BLOCK)
        .zip(mu.chunks(BLOCK))
        .zip(logs.chunks(BLOCK));
    for (block, ((counts, mu), logs)) in blocks.enumerate() {
        let samples = counts.len();
        for (gamma, term) in gamma[..samples].iter_mut().zip(gammas.from(block * BLOCK)) {
            *gamma = term;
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
