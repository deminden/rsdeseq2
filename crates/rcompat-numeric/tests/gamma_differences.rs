//! Independent high-precision reference cases for integer-offset differences.

use rcompat_numeric::numeric::gamma_difference;
use rcompat_numeric::numeric::gamma_difference::{
    centered_ln_gamma_diff, digamma_diff, digamma_integral_remainder, digamma_integral_remainders,
    ln_gamma_diff, trigamma_diff, trigamma_integral_remainder, trigamma_integral_remainders,
};

fn from_hex(bits: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(bits, 16).unwrap())
}

#[test]
fn integral_prefixes_match_scalar_endpoints() {
    let counts = [0, 1, 1, 7, 17, 32, 1, 50, 12, 32, 0];
    for a in [
        f64::NAN,
        0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        1e-14,
        0.67,
        16.0,
        1e12,
        f64::MAX,
    ] {
        let expected = counts.map(|count| digamma_integral_remainder(a, count).to_bits());
        assert!(
            digamma_integral_remainders(a, counts)
                .map(f64::to_bits)
                .eq(expected)
        );
        let expected = counts.map(|count| trigamma_integral_remainder(a, count).to_bits());
        assert!(
            trigamma_integral_remainders(a, counts)
                .map(f64::to_bits)
                .eq(expected)
        );
    }
}

#[test]
fn gamma_differences_are_within_two_ulps_of_the_oracle() {
    let mut failures = [0; 3];
    let mut worst = [(0, 0.0, 0); 3];
    for row in include_str!("data/gamma_differences.tsv").lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let a = from_hex(fields[0]);
        let y = fields[1].parse().unwrap();
        let actual = [ln_gamma_diff(a, y), digamma_diff(a, y), trigamma_diff(a, y)];
        for (index, (got, want)) in actual
            .into_iter()
            .zip(fields[2..].iter().map(|s| from_hex(s)))
            .enumerate()
        {
            let ulps = if got == want {
                0
            } else if got.is_finite() && got.is_sign_negative() == want.is_sign_negative() {
                got.to_bits().abs_diff(want.to_bits())
            } else {
                u64::MAX
            };
            if ulps > 2 {
                failures[index] += 1;
            }
            if ulps > worst[index].0 {
                worst[index] = (ulps, a, y);
            }
        }
    }
    assert_eq!(failures, [0; 3], "worst (ULPs, shape, count): {worst:?}");
}

#[test]
fn shared_recurrences_equal_the_single_differences() {
    let counts = [7, 2, 33, 1, 0, 32, 5, 1000, 17, 16, 5, 4_000_000_000];
    for shape in [
        f64::from_bits(1),
        1e-300,
        1e-9,
        0.03,
        0.5,
        0.999,
        1.0,
        2.5,
        15.9,
        16.0,
        40.0,
        1e9,
        1e300,
        0.0,
        f64::NAN,
    ] {
        let mut shared = gamma_difference::GammaDifferences::new(shape);
        for y in counts {
            for (actual, expected) in [
                (shared.ln_gamma(y), ln_gamma_diff(shape, y)),
                (
                    shared.centered_ln_gamma(y),
                    centered_ln_gamma_diff(shape, y),
                ),
                (shared.digamma(y), digamma_diff(shape, y)),
                (shared.trigamma(y), trigamma_diff(shape, y)),
                (
                    shared.digamma_integral(y),
                    digamma_integral_remainder(shape, y),
                ),
                (
                    shared.trigamma_integral(y),
                    trigamma_integral_remainder(shape, y),
                ),
            ] {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "shape {shape}, count {y}"
                );
            }
        }
    }
}
