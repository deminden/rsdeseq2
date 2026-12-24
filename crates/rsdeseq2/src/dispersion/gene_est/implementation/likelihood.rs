use super::distinct_counts::DistinctCounts;
use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use crate::numeric::math::ProfileMath;
use crate::{NumericProfile, numeric_profile};
use std::cell::RefCell;

/// DESeq2's alpha-dependent NB log-likelihood kernel.
///
/// Terms independent of alpha are omitted, matching the objective used inside
/// DESeq2's dispersion optimizer.
pub fn dispersion_nb_log_likelihood_kernel(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    dispersion_nb_log_likelihood_kernel_weighted(counts, mu, log_alpha, None)
}

/// DESeq2's alpha-dependent NB log-likelihood kernel with optional observation weights.
///
/// Terms independent of alpha are omitted, matching the objective used inside
/// DESeq2's dispersion optimizer. When supplied, observation weights multiply
/// the per-sample terms.
pub fn dispersion_nb_log_likelihood_kernel_weighted(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    likelihood_kernel(counts, mu, log_alpha, weights, None)
}

/// `ln(1 + mean * dispersion)` of every sample at the last objective value.
///
/// The line search takes the score where it has just evaluated the objective,
/// and both need these logarithms.
#[derive(Default)]
pub(super) struct LogTerms {
    alpha: Option<f64>,
    values: Vec<f64>,
    /// For slopes between the points of the search.
    between: Vec<f64>,
    distinct: DistinctCounts,
}

impl LogTerms {
    /// Forget the previous gene.
    pub(super) fn clear(&mut self) {
        self.alpha = None;
        self.distinct.clear();
    }

    fn likelihood(
        &mut self,
        counts: &[u32],
        mu: &[f64],
        weights: Option<&[f64]>,
        alpha: f64,
    ) -> Option<f64> {
        self.alpha = Some(alpha);
        fill_logs(&mut self.values, mu, alpha);
        self.distinct.prepare(counts);
        let distinct = &mut self.distinct;
        portable_sums::likelihood_sum(counts, distinct, mu, &self.values, weights, alpha.recip())
    }

    fn score(
        &mut self,
        counts: &[u32],
        mu: &[f64],
        weights: Option<&[f64]>,
        alpha: f64,
    ) -> Option<f64> {
        let logs = if self.alpha == Some(alpha) {
            &self.values
        } else {
            fill_logs(&mut self.between, mu, alpha);
            &self.between
        };
        self.distinct.prepare(counts);
        portable_sums::score_sum(counts, &mut self.distinct, mu, logs, weights, alpha)
    }
}

/// Only the portable profile keeps these terms.
fn fill_logs(logs: &mut Vec<f64>, mu: &[f64], alpha: f64) {
    logs.clear();
    logs.extend(mu.iter().map(|mu| libm::log1p(mu * alpha)));
}

/// The likelihood kernel, which leaves its logarithms in `log_terms`.
pub(super) fn likelihood_kernel(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    log_terms: Option<&RefCell<LogTerms>>,
) -> Result<f64, DeseqError> {
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "dispersion objective mu",
            counts.len(),
            mu.len(),
        ));
    }
    validate_observation_weight_slice(weights, counts.len(), "dispersion objective weights")?;
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    let alpha = log_alpha.exp_p();
    if !alpha.is_finite() || alpha <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "dispersion",
            Requirement::FiniteAndPositive,
        ));
    }
    let inv_alpha = alpha.recip();
    let mut log_terms = log_terms
        .filter(|_| numeric_profile() == NumericProfile::Portable)
        .map(RefCell::borrow_mut);
    if let Some(terms) = &mut log_terms
        && let Some(value) = terms.likelihood(counts, mu, weights, alpha)
        && value.is_finite()
    {
        return Ok(value);
    }
    match compatible_likelihood_sum::<false>(counts, mu, weights, alpha, inv_alpha) {
        Ok(value) if value.is_finite() => Ok(value),
        _ => compatible_likelihood_sum::<true>(counts, mu, weights, alpha, inv_alpha),
    }
}

// One evaluation has one inverse dispersion and one kind of gamma term.
// Cache just the common small counts on the stack, independent of means and
// weights. Larger counts take the scalar path without sorting the row.
const SMALL_COUNTS: usize = 32;

struct SmallCountTerms {
    values: [f64; SMALL_COUNTS],
}

impl SmallCountTerms {
    #[inline]
    fn new(zero: f64) -> Self {
        // NaN marks a miss. A nonfinite result still reaches the caller's
        // checked replay, exactly as in the scalar path.
        let mut values = [f64::NAN; SMALL_COUNTS];
        values[0] = zero;
        Self { values }
    }

    #[inline]
    fn get(&mut self, count: u32, compute: impl FnOnce() -> f64) -> f64 {
        let Some(value) = self.values.get_mut(count as usize) else {
            return compute();
        };
        if value.is_nan() {
            *value = compute();
        }
        *value
    }
}

// Each fast evaluation preserves the sample order. Replay with checked
// arithmetic only on failure to identify the first failing sample and operation.
fn compatible_likelihood_sum<const CHECKED: bool>(
    counts: &[u32],
    mu: &[f64],
    weights: Option<&[f64]>,
    alpha: f64,
    inv_alpha: f64,
) -> Result<f64, DeseqError> {
    let portable = numeric_profile() == NumericProfile::Portable;
    let center_gamma = portable && inv_alpha > 10.0;
    let shape_term = if center_gamma {
        stirling_log_gamma_correction(inv_alpha)
    } else {
        dispersion_lgamma(inv_alpha)
    };
    // At zero count the centered correction cancels exactly.
    let mut gamma = SmallCountTerms::new(if center_gamma { 0.0 } else { shape_term });
    let mut total = 0.0;
    for (sample, (count, mu)) in counts.iter().copied().zip(mu.iter().copied()).enumerate() {
        validate_positive_mu(mu, sample)?;
        let observation_weight = weights.map(|values| values[sample]).unwrap_or(1.0);
        let y = f64::from(count);
        let mu_alpha = mu * alpha;
        let mu_plus_inv_alpha = checked::try_add(mu, inv_alpha)
            .nonfinite_at("dispersion objective mean plus inverse alpha", Some(sample))?;
        let log_mean_factor = if portable {
            mu_alpha.ln_1p_p()
        } else {
            (1.0 + mu_alpha).ln_p()
        };
        let gamma_term = gamma.get(count, || {
            if center_gamma {
                centered_dispersion_gamma(y, inv_alpha, shape_term)
            } else {
                dispersion_lgamma(y + inv_alpha)
            }
        });
        let term = if center_gamma {
            gamma_term - (y + inv_alpha) * log_mean_factor
        } else {
            // The checked sum is finite and positive, so its logarithm
            // contributes nothing for zero counts.
            let log_product = if count == 0 {
                0.0
            } else {
                y * mu_plus_inv_alpha.ln_p()
            };
            gamma_term - shape_term - log_product - inv_alpha * log_mean_factor
        };
        if CHECKED && !term.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: "dispersion objective likelihood term".to_string(),
                index: Some(sample),
                value: term,
            });
        }
        if CHECKED {
            let weighted_term = checked::try_mul(observation_weight, term).nonfinite_at(
                "dispersion objective weighted likelihood term",
                Some(sample),
            )?;
            total = checked::try_add(total, weighted_term)
                .nonfinite_at("dispersion objective likelihood sum", Some(sample))?;
        } else {
            total += observation_weight * term;
        }
    }
    Ok(total)
}

// For shape r and count y, subtract y*log(r) from the log-gamma
// difference before rounding. In the Stirling expansion, combine the
// linear term -y with r*log1p(y/r) using log1p(y/r) - y/r.
pub(super) fn centered_dispersion_gamma(y: f64, shape: f64, correction: f64) -> f64 {
    let relative_y = y / shape;
    let log_relative = relative_y.ln_1p_p();
    (y - 0.5) * log_relative
        + shape * log1p_minus_x(relative_y, log_relative)
        + stirling_log_gamma_correction(y + shape)
        - correction
}

// For small x, the alternating log1p series starts at -x²/2.
// At x <= 1/8 the first omitted term is at most x^25/25.
fn log1p_minus_x(x: f64, log1p: f64) -> f64 {
    if x > 0.125 {
        return log1p - x;
    }
    let mut power = -x * x;
    let mut sum = power / 2.0;
    for degree in 3..=24 {
        power *= -x;
        let next = sum + power / f64::from(degree);
        if next == sum {
            break;
        }
        sum = next;
    }
    sum
}

pub(super) fn dispersion_lgamma(x: f64) -> f64 {
    if x > 10.0 {
        stirling_lgamma_positive(x)
    } else {
        ln_gamma(x)
    }
}

pub(super) fn stirling_lgamma_positive(x: f64) -> f64 {
    const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_7;
    if x > 1.0e17 {
        return x * (x.ln_p() - 1.0);
    }
    let base = LN_SQRT_2PI + (x - 0.5) * x.ln_p() - x;
    if x > 4_934_720.0 {
        base
    } else {
        base + stirling_log_gamma_correction(x)
    }
}

pub(super) fn stirling_log_gamma_correction(x: f64) -> f64 {
    const LGAMMA_COR_COEFFS: [f64; 5] = [
        0.166_638_948_045_186_3,
        -0.000_013_849_481_760_675_638,
        0.000_000_009_810_825_646_924_73,
        -0.000_000_000_018_091_294_755_724_94,
        0.000_000_000_000_062_210_980_418_926_05,
    ];
    let tmp = 10.0 / x;
    chebyshev_eval(tmp * tmp * 2.0 - 1.0, &LGAMMA_COR_COEFFS) / x
}

pub(super) fn chebyshev_eval(x: f64, coeffs: &[f64]) -> f64 {
    let twox = x * 2.0;
    let mut b2 = 0.0;
    let mut b1 = 0.0;
    let mut b0 = 0.0;
    for coeff in coeffs.iter().rev().copied() {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + coeff;
    }
    (b0 - b2) * 0.5
}

/// Bernoulli numbers of the asymptotic digamma series.
pub(super) const DIGAMMA_COEFFICIENTS: [f64; 22] = [
    1.0,
    -0.5,
    0.166_666_666_666_666_66,
    -0.033_333_333_333_333_33,
    0.023_809_523_809_523_808,
    -0.033_333_333_333_333_33,
    0.075_757_575_757_575_76,
    -0.253_113_553_113_553_1,
    1.166_666_666_666_666_7,
    -7.092_156_862_745_098,
    54.971_177_944_862_156,
    -529.124_242_424_242_4,
    6_192.123_188_405_797,
    -86_580.253_113_553_12,
    1_425_517.166_666_666_7,
    -27_298_231.067_816_09,
    601_580_873.900_642_4,
    -15_116_315_767.092_157,
    429_614_643_061.166_7,
    -13_711_655_205_088.332,
    488_332_318_973_593.2,
    -19_296_579_341_940_068.0,
];

pub(super) fn dispersion_digamma(x: f64) -> f64 {
    if x <= 0.0 || !x.is_finite() {
        return digamma(x);
    }
    const WDTOL: f64 = 1.110_223_024_625_156_5e-16;
    if x < WDTOL {
        return -x.recip();
    }

    let rln = (std::f64::consts::LOG10_2 * 53.0).min(18.06);
    let fln = rln.max(3.0) - 3.0;
    let xmin = (3.50 + 0.40 * fln) as i32 + 1;
    let (xdmy, xdmln, xinc) = if x < f64::from(xmin) {
        let lower = x as i32;
        let increment = f64::from(xmin - lower);
        let shifted = x + increment;
        (shifted, shifted.ln_p(), increment as i32)
    } else {
        // Only unshifted arguments can reach the large-x shortcut.
        let xln = x.ln_p();
        if x * xln > 1.0 / (2.0 * f64::EPSILON) {
            return xln;
        }
        (x, xln, 0)
    };

    let tt = 0.5 / xdmy;
    let tst = WDTOL * tt;
    let rxsq = 1.0 / (xdmy * xdmy);
    let ta = 0.5 * rxsq;
    let mut term = ta;
    let mut sum = term * DIGAMMA_COEFFICIENTS[2];
    if sum.abs() >= tst {
        let mut tk = 2.0;
        for coeff in DIGAMMA_COEFFICIENTS.iter().take(22).skip(3).copied() {
            term = term * (tk / (tk + 2.0)) * rxsq;
            let contribution = term * coeff;
            if contribution.abs() < tst {
                break;
            }
            sum += contribution;
            tk += 2.0;
        }
    }
    sum += tt;
    if xinc != 0 {
        for i in 1..=xinc {
            sum += 1.0 / (x + f64::from(xinc - i));
        }
    }
    xdmln - sum
}

/// Derivative of DESeq2's alpha-dependent NB likelihood kernel with respect to log alpha.
pub fn dispersion_nb_log_likelihood_kernel_derivative(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    dispersion_nb_log_likelihood_kernel_derivative_weighted(counts, mu, log_alpha, None)
}

/// Derivative of the weighted NB likelihood kernel with respect to log alpha.
pub fn dispersion_nb_log_likelihood_kernel_derivative_weighted(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    score_kernel(counts, mu, log_alpha, weights, None)
}

/// The score, using the logarithms an objective value at the same dispersion
/// left in `log_terms`.
pub(super) fn score_kernel(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
    log_terms: Option<&RefCell<LogTerms>>,
) -> Result<f64, DeseqError> {
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "dispersion objective derivative mu",
            counts.len(),
            mu.len(),
        ));
    }
    validate_observation_weight_slice(
        weights,
        counts.len(),
        "dispersion objective derivative weights",
    )?;
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    let alpha = log_alpha.exp_p();
    if !alpha.is_finite() || alpha <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "dispersion",
            Requirement::FiniteAndPositive,
        ));
    }
    let inv_alpha = alpha.recip();
    let portable = log_terms
        .filter(|_| numeric_profile() == NumericProfile::Portable)
        .and_then(|terms| terms.borrow_mut().score(counts, mu, weights, alpha))
        .filter(|value| value.is_finite());
    let derivative_alpha = match portable {
        Some(value) => value,
        None => match compatible_score_sum::<false>(counts, mu, weights, alpha, inv_alpha) {
            Ok(value) if value.is_finite() => value,
            _ => compatible_score_sum::<true>(counts, mu, weights, alpha, inv_alpha)?,
        },
    };
    checked_log_alpha_first_derivative(
        inv_alpha,
        derivative_alpha,
        "dispersion objective log-alpha derivative",
    )
}

fn compatible_score_sum<const CHECKED: bool>(
    counts: &[u32],
    mu: &[f64],
    weights: Option<&[f64]>,
    alpha: f64,
    inv_alpha: f64,
) -> Result<f64, DeseqError> {
    let digamma_inv_alpha = dispersion_digamma(inv_alpha);
    let mut digamma = SmallCountTerms::new(digamma_inv_alpha);
    let mut derivative_alpha = 0.0;
    for (sample, (count, mu)) in counts.iter().copied().zip(mu.iter().copied()).enumerate() {
        validate_positive_mu(mu, sample)?;
        let observation_weight = weights.map(|values| values[sample]).unwrap_or(1.0);
        let y = f64::from(count);
        let mu_alpha = mu_alpha_terms(mu, alpha, sample, "dispersion objective derivative")?;
        let digamma_y = digamma.get(count, || dispersion_digamma(y + inv_alpha));
        let term = digamma_inv_alpha + mu_alpha.log1p - mu_alpha.ratio - digamma_y
            + y * mu_alpha.alpha_over_one_plus;
        if CHECKED {
            if !term.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "dispersion objective derivative term".to_string(),
                    index: Some(sample),
                    value: term,
                });
            }
            let weighted_term = checked::try_mul(observation_weight, term).nonfinite_at(
                "dispersion objective weighted derivative term",
                Some(sample),
            )?;
            derivative_alpha = checked::try_add(derivative_alpha, weighted_term)
                .nonfinite_at("dispersion objective derivative sum", Some(sample))?;
        } else {
            derivative_alpha += observation_weight * term;
        }
    }
    Ok(derivative_alpha)
}

/// Second derivative of DESeq2's NB likelihood kernel with respect to log alpha.
pub fn dispersion_nb_log_likelihood_kernel_second_derivative(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
) -> Result<f64, DeseqError> {
    dispersion_nb_kernel_curvature_weighted(counts, mu, log_alpha, None)
}

/// Second derivative of the weighted NB likelihood kernel with respect to log alpha.
pub fn dispersion_nb_kernel_curvature_weighted(
    counts: &[u32],
    mu: &[f64],
    log_alpha: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "dispersion objective second derivative mu",
            counts.len(),
            mu.len(),
        ));
    }
    validate_observation_weight_slice(
        weights,
        counts.len(),
        "dispersion objective second derivative weights",
    )?;
    if !log_alpha.is_finite() {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "log dispersion",
            Requirement::Finite,
        ));
    }
    let alpha = log_alpha.exp_p();
    if !alpha.is_finite() || alpha <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Dispersion,
            "dispersion",
            Requirement::FiniteAndPositive,
        ));
    }
    let inv_alpha = alpha.recip();
    let (first_alpha_sum, second_alpha_sum) =
        match compatible_curvature_sums::<false>(counts, mu, weights, alpha, inv_alpha) {
            Ok((first, second)) if first.is_finite() && second.is_finite() => (first, second),
            _ => compatible_curvature_sums::<true>(counts, mu, weights, alpha, inv_alpha)?,
        };
    let first_log_alpha = checked_log_alpha_first_derivative(
        inv_alpha,
        first_alpha_sum,
        "dispersion objective log-alpha derivative",
    )?;
    checked_log_alpha_second_derivative(
        second_alpha_sum,
        inv_alpha,
        first_alpha_sum,
        first_log_alpha,
        "dispersion objective log-alpha second derivative",
    )
}
fn compatible_curvature_sums<const CHECKED: bool>(
    counts: &[u32],
    mu: &[f64],
    weights: Option<&[f64]>,
    alpha: f64,
    inv_alpha: f64,
) -> Result<(f64, f64), DeseqError> {
    let inv_alpha_squared = inv_alpha * inv_alpha;
    let digamma_inv_alpha = dispersion_digamma(inv_alpha);
    let mut trigamma_inv_alpha = None;
    let mut first_alpha_sum = 0.0;
    let mut second_alpha_sum = 0.0;
    for (sample, (count, mu)) in counts.iter().copied().zip(mu.iter().copied()).enumerate() {
        validate_positive_mu(mu, sample)?;
        let observation_weight = weights.map(|values| values[sample]).unwrap_or(1.0);
        let y = f64::from(count);
        let mu_alpha = mu_alpha_terms(mu, alpha, sample, "dispersion objective second derivative")?;
        let first_term =
            digamma_inv_alpha + mu_alpha.log1p - mu_alpha.ratio - dispersion_digamma(y + inv_alpha)
                + y * mu_alpha.alpha_over_one_plus;
        let base_trigamma = match trigamma_inv_alpha {
            Some(value) => value,
            None => {
                let value = trigamma(inv_alpha)?;
                trigamma_inv_alpha = Some(value);
                value
            }
        };
        let second_term = -inv_alpha_squared * base_trigamma
            + mu_alpha.mu_squared_alpha_over_one_plus_squared
            + inv_alpha_squared * trigamma(y + inv_alpha)?
            + y * mu_alpha.inv_one_plus_squared;
        if CHECKED {
            if !first_term.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "dispersion objective second derivative first term".to_string(),
                    index: Some(sample),
                    value: first_term,
                });
            }
            if !second_term.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "dispersion objective second derivative term".to_string(),
                    index: Some(sample),
                    value: second_term,
                });
            }
            checked_matrix_add_assign(
                &mut first_alpha_sum,
                checked::try_mul(observation_weight, first_term).nonfinite_at(
                    "dispersion objective weighted first derivative term",
                    Some(sample),
                )?,
                sample,
                "dispersion objective first derivative sum",
            )?;
            checked_matrix_add_assign(
                &mut second_alpha_sum,
                checked::try_mul(observation_weight, second_term).nonfinite_at(
                    "dispersion objective weighted second derivative term",
                    Some(sample),
                )?,
                sample,
                "dispersion objective second derivative sum",
            )?;
        } else {
            first_alpha_sum += observation_weight * first_term;
            second_alpha_sum += observation_weight * second_term;
        }
    }
    Ok((first_alpha_sum, second_alpha_sum))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_count_slots_are_lazy_and_local() {
        let mut terms = SmallCountTerms::new(5.0);
        assert_eq!(terms.get(0, || 1.0), 5.0);
        assert_eq!(terms.get(31, || 7.0), 7.0);
        assert_eq!(terms.get(31, || panic!("recomputed value")), 7.0);
        for large in [32, u32::MAX] {
            assert_eq!(terms.get(large, || 2.0), 2.0);
            assert_eq!(terms.get(large, || 3.0), 3.0);
        }
        assert_eq!(SmallCountTerms::new(8.0).get(31, || 9.0), 9.0);
    }

    #[test]
    fn repeated_counts_match_per_sample_likelihood_and_score_bits() {
        // A single-sample evaluation cannot reuse a previous sample's term.
        // Repeated counts must still use the correct mean and weight.
        let counts = [0, 1, 31, 32, 1, 31, 0, 32, 7];
        let means = [6.0, 0.5, 20.0, 7.5, 90.0, 0.125, 2.25, 50.0, 250.0];
        let weights = [0.5, 0.0, 1.0, 2.0, 0.125, 0.75, 1.25, 0.5, 0.25];
        for shape in [0.01_f64, 10.0, 10.0_f64.next_up(), 1.0e6] {
            let alpha = shape.recip();
            for weight in [None, Some(weights.as_slice())] {
                for evaluate in [
                    compatible_likelihood_sum::<false>,
                    compatible_likelihood_sum::<true>,
                    compatible_score_sum::<false>,
                    compatible_score_sum::<true>,
                ] {
                    let mut expected = 0.0_f64;
                    for sample in 0..counts.len() {
                        expected += evaluate(
                            &counts[sample..=sample],
                            &means[sample..=sample],
                            weight.map(|w| &w[sample..=sample]),
                            alpha,
                            shape,
                        )
                        .unwrap();
                    }
                    let actual = evaluate(&counts, &means, weight, alpha, shape).unwrap();
                    assert_eq!(actual.to_bits(), expected.to_bits());
                }
            }
        }
    }

    #[test]
    fn portable_sums_equal_the_checked_sums() {
        let counts: Vec<u32> = (0..70).map(|i| [0, 3, 40, 7, 31, 32, 900][i % 7]).collect();
        let means: Vec<f64> = (0..70).map(|i| 0.01 * 1.3_f64.powi(i)).collect();
        let weights: Vec<f64> = (0..70).map(|i| f64::from(i % 4) * 0.4).collect();
        let terms = RefCell::new(LogTerms::default());
        for log_alpha in [-18.0, -2.4, -2.3, -1.0, 2.0, 9.0] {
            for weights in [None, Some(weights.as_slice())] {
                let value =
                    likelihood_kernel(&counts, &means, log_alpha, weights, Some(&terms)).unwrap();
                let expected =
                    likelihood_kernel(&counts, &means, log_alpha, weights, None).unwrap();
                assert_eq!(value.to_bits(), expected.to_bits());
                // Also where the stored logarithms belong to another dispersion.
                for at in [log_alpha, log_alpha + 0.5] {
                    let score = score_kernel(&counts, &means, at, weights, Some(&terms)).unwrap();
                    let expected = score_kernel(&counts, &means, at, weights, None).unwrap();
                    assert_eq!(score.to_bits(), expected.to_bits());
                }
            }
        }
        // Another gene must not see the logarithms of the last one.
        terms.borrow_mut().clear();
        let means: Vec<f64> = counts.iter().map(|&y| f64::from(y) + 1.0).collect();
        let score = score_kernel(&counts, &means, 9.0, None, Some(&terms));
        let expected = score_kernel(&counts, &means, 9.0, None, None);
        assert_eq!(score.unwrap().to_bits(), expected.unwrap().to_bits());
    }

    #[test]
    fn portable_sums_leave_errors_to_the_checked_sums() {
        let counts = [2, 0, 5];
        let terms = RefCell::new(LogTerms::default());
        for means in [[1.0, 0.0, 2.0], [1.0, f64::NAN, 2.0], [1.0, f64::MAX, 2.0]] {
            for log_alpha in [-1.0, -700.0] {
                let results = [Some(&terms), None].map(|terms| {
                    [likelihood_kernel, score_kernel].map(|kernel| {
                        kernel(&counts, &means, log_alpha, None, terms)
                            .map(f64::to_bits)
                            .map_err(|error| error.to_string())
                    })
                });
                assert_eq!(results[0], results[1]);
            }
        }
    }

    #[test]
    fn repeated_counts_preserve_validation_and_checked_replay() {
        let counts = [2, 2, 2];
        let means = [1.0, 100.0, 0.0];
        let weights = [1.0, f64::MAX, 1.0];
        for evaluate in [
            dispersion_nb_log_likelihood_kernel_weighted,
            dispersion_nb_log_likelihood_kernel_derivative_weighted,
        ] {
            // Checked replay must report the earlier weighted overflow
            // even though the fast path first encounters the invalid mean.
            let error = evaluate(&counts, &means, 0.0, Some(&weights)).unwrap_err();
            assert!(matches!(
                error,
                DeseqError::NonFiniteValue { index: Some(1), .. }
            ));
            let error = evaluate(&counts, &means, 0.0, None).unwrap_err();
            assert!(matches!(
                error,
                DeseqError::NonFiniteValue { index: Some(2), .. }
            ));
        }
    }

    #[test]
    fn centered_likelihood_avoids_small_dispersion_cancellation() {
        // 80-digit reference from sum(log(r + i), i = 0..y-1) and the
        // remaining likelihood terms, using the exact binary64 input means.
        for (y, mu, log_alpha, expected) in [
            (1.0_f64, 0.01_f64, -25.0_f64, -0.010000000000138185_f64),
            (0.0, 43.0, -25.0, -42.9999999871606),
            (7.0, 43.0, -18.0, -42.99999018428271),
            (240.0, 240.0, -3.0, -241.28433345508736),
        ] {
            let alpha = log_alpha.exp_p();
            let shape = alpha.recip();
            let value = centered_dispersion_gamma(y, shape, stirling_log_gamma_correction(shape))
                - (y + shape) * (mu * alpha).ln_1p_p();
            assert!(
                value.to_bits().abs_diff(expected.to_bits()) <= 16,
                "count {y}, mean {mu}, log dispersion {log_alpha}: {value} vs {expected}"
            );
        }
    }
}
