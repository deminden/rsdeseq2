//! Standard truncated-normal moments with finite-arithmetic boundary bounds.
use super::{
    log_f_quadrature::weight_moments,
    uniform_interval::{NarrowInterval, symmetric_log_mass},
};
use crate::numeric::math::ProfileMath;
use crate::{math::elementary::language_exp, math::normal_log_cdf};
use rcompat_numeric::probability::quadrature::GAUSS_LEGENDRE_16;

pub(super) fn log_phi(x: f64) -> f64 {
    // A one-ulp density change is amplified when far-tail posterior
    // variances subtract moments, so the rounding is fixed here.
    -(0.5 * x).mul_add(x, 0.918_938_533_204_672_8)
}

pub(super) fn log_interval_mass(a: f64, b: f64) -> f64 {
    symmetric_log_mass(a, b, normal_log_cdf)
}

pub(super) fn far_tail_cdf(a: f64, t: f64, b: f64, estimate: f64, se: f64) -> Option<f64> {
    let estimate_left = estimate < a;
    let (distance, near_width, far_width) = if estimate_left {
        ((a - estimate) / se, t - a, b - t)
    } else {
        ((estimate - b) / se, b - t, t - a)
    };
    if !distance.is_finite() || distance < 65_536.0 {
        return None;
    }
    // Beyond this distance the leading Mills ratio 1/d gives the relative
    // tail probabilities to f64 precision. Difference the squared distances
    // analytically using the original interval widths.
    let log_tail_ratio = |d: f64, step: f64| -(d + 0.5 * step) * step - (step / d).ln_1p_p();
    let near_step = near_width / se;
    let near_tail = log_tail_ratio(distance, near_step);
    let full_mass = -log_tail_ratio(distance, (b - a) / se).exp_m1_p();
    if full_mass == 0.0 {
        return None;
    }
    let mass = if estimate_left {
        -near_tail.exp_m1_p()
    } else if near_tail == f64::NEG_INFINITY {
        0.0
    } else {
        near_tail.exp_p() * -log_tail_ratio(distance + near_step, far_width / se).exp_m1_p()
    };
    Some((mass / full_mass).clamp(0.0, 1.0))
}

pub(super) fn narrow_interval(a: f64, b: f64, estimate: f64, se: f64) -> Option<NarrowInterval> {
    let half = ((b - a) / se) / 2.0;
    let center = (a.midpoint(b) - estimate) / se;
    let slope = center * half;
    let quadratic = 0.5 * half * half;
    // Bound the log-density variation across the interval. Form the
    // endpoint differences algebraically to preserve tiny widths.
    if slope.abs() + quadratic > 1e-3 {
        return None;
    }
    NarrowInterval::from_log_ratios(log_phi(center), slope - quadratic, -slope - quadratic)
}

fn far_tail_mean_variance(a: f64, b: f64, estimate: f64, se: f64) -> Option<(f64, f64)> {
    let (anchor, direction, distance) = if estimate < a {
        (a, 1.0, (a - estimate) / se)
    } else {
        (b, -1.0, (estimate - b) / se)
    };
    if !distance.is_finite() || distance < 32.0 {
        return None;
    }
    // In units of se/distance from the nearer endpoint the conditional
    // density is proportional to exp(-x - x²/(2*distance²)). The moments
    // beyond 48 contribute less than 4e-18 in these units.
    let end = (distance * ((b - a) / se)).min(48.0);
    let density = |x: f64| (-x - 0.5 * (x / distance).powi(2)).exp_p();
    let mut moments = [0.0; 3];
    let mut left: f64 = 0.0;
    while left < end {
        let right = (left + 4.0).min(end);
        for (moment, value) in moments.iter_mut().zip(weight_moments(density, left, right)) {
            *moment += value;
        }
        left = right;
    }
    let [mass, first, second] = moments;
    if mass <= 0.0 {
        return None;
    }
    let mean = first / mass;
    let variance = second / mass - mean * mean;
    let scale = se / distance;
    Some((
        anchor + direction * scale * mean,
        scale * (scale * variance),
    ))
}

pub(super) fn portable_mean_variance(a: f64, b: f64, estimate: f64, se: f64) -> (f64, f64) {
    if a == b {
        return (a, 0.0);
    }
    if let Some(interval) = narrow_interval(a, b, estimate, se) {
        return interval.mean_variance(a, b);
    }
    if let Some(moments) = far_tail_mean_variance(a, b, estimate, se) {
        return moments;
    }
    let alpha = (a - estimate) / se;
    let beta = (b - estimate) / se;
    let mean = truncated_mean(alpha, beta);
    let variance = truncated_second(alpha, beta) - mean * mean;
    (estimate + se * mean, se * (se * variance))
}

/// Conditional Gaussian moments, integrated relative to the mode on the interval.
pub(super) fn converged_mean_variance(a: f64, b: f64, estimate: f64, se: f64) -> (f64, f64) {
    if a == b || se == 0.0 {
        return (estimate.clamp(a, b), 0.0);
    }
    if a == f64::NEG_INFINITY && b == f64::INFINITY {
        return (estimate, se * se);
    }
    let interval = scaled_gaussian_interval(a, b, estimate, se);
    if interval.scale == 0.0 {
        return (interval.anchor, 0.0);
    }
    let [mass, first, second] = interval.moments;
    let delta = first / mass;
    let variance = second / mass - delta * delta;
    (
        interval.scale.mul_add(delta, interval.anchor),
        interval.scale * (interval.scale * variance),
    )
}

pub(super) fn converged_log_interval_mass(a: f64, b: f64, estimate: f64, se: f64) -> f64 {
    if a == f64::NEG_INFINITY && b == f64::INFINITY {
        return 0.0;
    }
    let interval = scaled_gaussian_interval(a, b, estimate, se);
    log_phi((interval.anchor - estimate) / se)
        + interval.moments[0].ln_p()
        + (interval.scale.ln_p() - se.ln_p())
}

struct ScaledGaussianInterval {
    anchor: f64,
    scale: f64,
    moments: [f64; 3],
}

fn scaled_gaussian_interval(a: f64, b: f64, estimate: f64, se: f64) -> ScaledGaussianInterval {
    let anchor = estimate.clamp(a, b);
    let distance = (anchor - estimate).abs() / se;
    let (natural, cutoff) = if distance <= 1.0 {
        (se, 12.0)
    } else if distance.is_finite() {
        (se / distance, 48.0)
    } else {
        let half_difference = (anchor * 0.5 - estimate * 0.5).abs();
        ((se * 0.5 / half_difference) * se, 48.0)
    };
    let scale = natural.min(b - a);
    if scale == 0.0 {
        return ScaledGaussianInterval {
            anchor,
            scale,
            moments: [0.0; 3],
        };
    }
    let slope = distance.min(1.0) * (scale / natural);
    let curvature = scale / se;
    let left = (anchor - a) / scale;
    let right = (b - anchor) / scale;
    let short = left.min(right);
    let long = left.max(right);
    let shared = scaled_tail_moments(0.0, short.min(cutoff), slope, curvature);
    let excess = scaled_tail_moments(short, long.min(cutoff), slope, curvature);
    let first = if distance == 0.0 && long > cutoff && long != short {
        // The extra Gaussian first moment has an analytic integral. Use
        // it beyond the panel cutoff so a small asymmetry remains visible.
        let log_ratio = -(long - short) * (0.5 * long + 0.5 * short);
        (-0.5 * short * short).exp_p() * -log_ratio.exp_m1_p()
    } else {
        excess[1]
    };
    ScaledGaussianInterval {
        anchor,
        scale,
        moments: [
            2.0 * shared[0] + excess[0],
            if left > right { -first } else { first },
            2.0 * shared[2] + excess[2],
        ],
    }
}

#[derive(Default)]
pub(super) struct GaussianMixtureMoments {
    total: f64,
    mean: f64,
    variance_sum: f64,
}

impl GaussianMixtureMoments {
    pub(super) fn add(&mut self, weight: f64, component_mean: f64, variance: f64) {
        self.variance_sum += weight * variance;
        if self.total == 0.0 {
            self.mean = component_mean;
            self.total = weight;
            return;
        }
        let next_total = self.total + weight;
        let fraction = weight / next_total;
        let spread_scale = (self.total * fraction).sqrt();
        let difference = component_mean - self.mean;
        let spread = if difference.is_finite() {
            self.mean += fraction * difference;
            spread_scale * difference
        } else {
            let separation = spread_scale * component_mean - spread_scale * self.mean;
            self.mean = (self.total / next_total) * self.mean + fraction * component_mean;
            separation
        };
        self.variance_sum += spread * spread;
        self.total = next_total;
    }

    pub(super) fn finish(self) -> (f64, f64) {
        (self.mean, self.variance_sum / self.total)
    }
}

fn scaled_tail_moments(mut left: f64, end: f64, slope: f64, curvature: f64) -> [f64; 3] {
    let mut moments = [0.0; 3];
    while left < end {
        let right = (left + 4.0).min(end);
        let center = left.midpoint(right);
        let half_width = 0.5 * (right - left);
        for (node, weight) in GAUSS_LEGENDRE_16 {
            let offset = half_width * node;
            for t in [center - offset, center + offset] {
                let z = curvature * t;
                let mass = (half_width * weight) * (-slope * t - 0.5 * z * z).exp_p();
                let first = t * mass;
                moments[0] += mass;
                moments[1] += first;
                moments[2] += t * first;
            }
        }
        left = right;
    }
    moments
}

// Finite-arithmetic log difference, including coincident/zero endpoints.
fn log_difference(larger: f64, smaller: f64) -> f64 {
    if larger.is_nan() || smaller.is_nan() {
        return f64::NAN;
    }
    if larger <= smaller {
        return f64::NEG_INFINITY;
    }
    if larger == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    larger + (1.0 - language_exp(smaller - larger)).ln_p()
}
pub(super) fn truncated_mean(mut a: f64, mut b: f64) -> f64 {
    let flipped = (a > 0.0 && b > 0.0) || b > a.abs();
    if flipped {
        (a, b) = (-b, -a);
    }
    let denominator = log_difference(normal_log_cdf(b), normal_log_cdf(a));
    let mut mean = -language_exp(log_difference(log_phi(b), log_phi(a)) - denominator);
    if denominator.is_infinite() {
        mean = (a + b) / 2.0;
    }
    if b < 0.0 {
        let bound = (b + 1.0 / b).max((a + b) / 2.0);
        if mean < bound || mean > b {
            mean = bound;
        }
    }
    if flipped { -mean } else { mean }
}
pub(super) fn truncated_second(mut a: f64, mut b: f64) -> f64 {
    if a > 0.0 && b > 0.0 {
        (a, b) = (-b, -a);
    }
    let denominator = log_difference(normal_log_cdf(b), normal_log_cdf(a));
    let mut moment = 1.0;
    if a.is_finite() {
        moment = 1.0 + a * language_exp(log_phi(a) - denominator);
    }
    if b.is_finite() {
        moment -= b * language_exp(log_phi(b) - denominator);
    }
    if denominator.is_infinite() {
        moment = (a + b).powi(2) / 4.0;
    }
    if b < 0.0 {
        let endpoint = b * b;
        let bound = (endpoint + 2.0 * (1.0 + 1.0 / endpoint)).min((a * a + a * b + b * b) / 3.0);
        if moment < endpoint || moment > bound {
            moment = bound;
        }
    }
    moment
}

pub(super) fn scaled_mean(a: f64, b: f64, mean: f64, sd: f64) -> f64 {
    if sd == 0.0 {
        mean.clamp(a, b)
    } else {
        mean + sd * truncated_mean((a - mean) / sd, (b - mean) / sd)
    }
}
pub(super) fn scaled_sd(a: f64, b: f64, mean: f64, sd: f64) -> f64 {
    let alpha = (a - mean) / sd;
    let beta = (b - mean) / sd;
    let m = truncated_mean(alpha, beta);
    let mut v = truncated_second(alpha, beta) - m * m;
    let nearest = alpha.abs().min(beta.abs());
    if nearest.is_finite() && nearest > 30.0 {
        v = (1.0 / (nearest * nearest)).min((beta - alpha).powi(2) / 12.0);
    }
    if v.is_nan() {
        v = 0.0;
    }
    (sd * sd * v).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Precision,
        shrinkage::{TruncatedNormalMixture, UniformMixture},
    };

    #[test]
    fn converged_moments_match_the_independent_oracle() {
        let fixture = include_str!("../../tests/data/truncated_normal_moments.tsv");
        let report = std::env::var_os("RSDESEQ2_REPORT_TRUNCATED_NORMAL").is_some();
        for line in fixture.lines().skip(1) {
            let values = line
                .split('\t')
                .map(|column| column.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let [a, b, estimate, se, mean, variance] = values[..] else {
                panic!("unexpected oracle record: {line}");
            };
            let (actual_mean, actual_variance) = converged_mean_variance(a, b, estimate, se);
            if report {
                let (old_mean, old_variance) = portable_mean_variance(a, b, estimate, se);
                println!(
                    "moment\t{line}\t{old_mean:.17e}\t{old_variance:.17e}\t{actual_mean:.17e}\t{actual_variance:.17e}"
                );
            }
            for (field, actual, expected) in [
                ("mean", actual_mean, mean),
                ("variance", actual_variance, variance),
            ] {
                assert!(
                    (actual - expected).abs() <= 1e-10 * expected.abs(),
                    "{field} ({a}, {b}, {estimate}, {se}): {actual:e} != {expected:e}"
                );
            }
        }
    }

    #[test]
    fn converged_half_uniform_uses_the_dominant_tail_component_moments() {
        let prior = UniformMixture::new(
            vec![0.05, 0.2, 0.3, 0.3, 0.15],
            vec![0.0, -0.2, -3.0, 0.0, 0.0],
            vec![0.0, 0.0, 0.0, 0.2, 100.0],
        )
        .unwrap();
        if std::env::var_os("RSDESEQ2_REPORT_TRUNCATED_NORMAL").is_some() {
            let before = prior.posterior(-40.0, 0.15).unwrap();
            println!(
                "halfuniform\tCompatible\t{:.17e}\t{:.17e}",
                before.mean(),
                before.standard_deviation()
            );
        }
        let posterior = prior
            .with_precision(Precision::Converged)
            .posterior(-40.0, 0.15)
            .unwrap();
        if std::env::var_os("RSDESEQ2_REPORT_TRUNCATED_NORMAL").is_some() {
            println!(
                "halfuniform\tConverged\t{:.17e}\t{:.17e}",
                posterior.mean(),
                posterior.standard_deviation()
            );
        }
        assert_eq!(posterior.weights(), &[0.0, 0.0, 1.0, 0.0, 0.0]);
        assert!((posterior.mean() + 2.999_391_911_879_194).abs() <= 3e-10);
        assert!((posterior.standard_deviation() - 0.000_608_078_128_058_380_7).abs() <= 6.1e-14);
    }

    #[test]
    fn converged_truncated_normal_conditioning_retains_mass_in_the_far_tail() {
        let prior =
            TruncatedNormalMixture::new(vec![1.0], vec![0.0], vec![1.0], vec![2.0], vec![100.0])
                .unwrap();
        let posterior = prior
            .with_precision(Precision::Converged)
            .posterior(-40.0, 0.15)
            .unwrap();
        assert_eq!(posterior.weights(), &[1.0]);
        assert!((posterior.mean() - 2.000_535_126_992_498).abs() <= 2.1e-10);
        assert!((posterior.standard_deviation() - 0.000_535_120_029_024_395_3).abs() <= 5.4e-14);
    }
}
