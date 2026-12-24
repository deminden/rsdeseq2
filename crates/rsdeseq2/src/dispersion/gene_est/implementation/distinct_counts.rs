//! Gamma-function terms of a gene's distinct counts.
//!
//! The counts of a gene stay the same while its dispersion changes. Listing
//! the distinct ones once lets every evaluation run over that list in blocks,
//! where all but the logarithms use vector instructions. Each term comes from
//! the operations of its scalar function, in the same order.

use super::likelihood::{
    DIGAMMA_COEFFICIENTS, centered_dispersion_gamma, dispersion_digamma, dispersion_lgamma,
    stirling_log_gamma_correction,
};

const LANES: usize = 8;
type Lanes = [f64; LANES];

/// Counts below this share a term; larger ones rarely repeat.
const SHARED: u32 = 64;

#[derive(Default)]
pub(super) struct DistinctCounts {
    prepared: bool,
    has_zero: bool,
    /// Ascending below [`SHARED`], then the larger counts in sample order.
    counts: Vec<f64>,
    /// The entry of every sample.
    slots: Vec<u32>,
    terms: Vec<f64>,
}

/// One term for every sample.
pub(super) struct SampleTerms<'a> {
    slots: &'a [u32],
    terms: &'a [f64],
}

impl SampleTerms<'_> {
    /// The terms of the samples from `start` on.
    pub(super) fn from(&self, start: usize) -> impl Iterator<Item = f64> {
        self.slots[start..]
            .iter()
            .map(|&slot| self.terms[slot as usize])
    }
}

impl DistinctCounts {
    /// Forget the previous gene.
    pub(super) fn clear(&mut self) {
        self.prepared = false;
    }

    /// List the counts unless that was done for this gene.
    pub(super) fn prepare(&mut self, counts: &[u32]) {
        if self.prepared {
            return;
        }
        let present = counts
            .iter()
            .filter(|&&count| count < SHARED)
            .fold(0_u64, |mask, &count| mask | 1 << count);
        self.has_zero = present & 1 == 1;
        self.counts.clear();
        let mut rest = present;
        while rest != 0 {
            self.counts.push(f64::from(rest.trailing_zeros()));
            rest &= rest - 1;
        }
        self.slots.clear();
        self.slots.extend(counts.iter().map(|&count| {
            if count < SHARED {
                (present & ((1 << count) - 1)).count_ones()
            } else {
                self.counts.push(f64::from(count));
                self.counts.len() as u32 - 1
            }
        }));
        self.prepared = true;
    }

    /// `centered_dispersion_gamma` of every sample, zero for a zero count.
    pub(super) fn centered_gammas(&mut self, shape: f64) -> SampleTerms<'_> {
        let correction = stirling_log_gamma_correction(shape);
        self.fill(
            0.0,
            |counts| Some(centered_gamma_lanes(counts, shape, correction)),
            |count| centered_dispersion_gamma(count, shape, correction),
        )
    }

    /// `dispersion_lgamma(count + shape)`, `zero` for a zero count.
    pub(super) fn log_gammas(&mut self, shape: f64, zero: f64) -> SampleTerms<'_> {
        self.fill(
            zero,
            |counts| log_gamma_lanes(counts.map(|count| count + shape)),
            |count| dispersion_lgamma(count + shape),
        )
    }

    /// `dispersion_digamma(count + shape)`, `zero` for a zero count.
    pub(super) fn digammas(&mut self, shape: f64, zero: f64) -> SampleTerms<'_> {
        self.fill(
            zero,
            |counts| digamma_lanes(counts.map(|count| count + shape)),
            |count| dispersion_digamma(count + shape),
        )
    }

    /// Evaluate blocks with `lanes`. Where that returns `None`, and for the
    /// last counts, use `scalar`.
    fn fill(
        &mut self,
        zero: f64,
        lanes: impl Fn(&Lanes) -> Option<Lanes>,
        scalar: impl Fn(f64) -> f64,
    ) -> SampleTerms<'_> {
        self.terms.clear();
        let mut counts = self.counts.as_slice();
        if self.has_zero {
            self.terms.push(zero);
            counts = &counts[1..];
        }
        let (blocks, rest) = counts.as_chunks::<LANES>();
        for block in blocks {
            match lanes(block) {
                Some(terms) => self.terms.extend_from_slice(&terms),
                None => self.terms.extend(block.iter().map(|&count| scalar(count))),
            }
        }
        if rest.len() > LANES / 4 {
            // Fill up the block with its first count.
            let mut block = [rest[0]; LANES];
            block[..rest.len()].copy_from_slice(rest);
            if let Some(terms) = lanes(&block) {
                self.terms.extend_from_slice(&terms[..rest.len()]);
            } else {
                self.terms.extend(rest.iter().map(|&count| scalar(count)));
            }
        } else {
            self.terms.extend(rest.iter().map(|&count| scalar(count)));
        }
        SampleTerms {
            slots: &self.slots,
            terms: &self.terms,
        }
    }
}

#[inline]
fn lanes(value: impl FnMut(usize) -> f64) -> Lanes {
    std::array::from_fn(value)
}

fn all(values: &Lanes, valid: impl Fn(f64) -> bool) -> bool {
    values.iter().fold(true, |all, &value| all & valid(value))
}

/// See `centered_dispersion_gamma` and `log1p_minus_x`.
fn centered_gamma_lanes(counts: &Lanes, shape: f64, correction: f64) -> Lanes {
    let x = lanes(|i| counts[i] / shape);
    let logs = x.map(libm::log1p);
    let mut power = lanes(|i| -x[i] * x[i]);
    let mut sum = lanes(|i| power[i] / 2.0);
    let mut active = x.map(|x| x <= 0.125);
    for degree in 3..=24 {
        if active == [false; LANES] {
            break;
        }
        let degree = f64::from(degree);
        for i in 0..LANES {
            power[i] *= -x[i];
            let next = sum[i] + power[i] / degree;
            active[i] &= next != sum[i];
            sum[i] = if active[i] { next } else { sum[i] };
        }
    }
    let corrections = lanes(|i| stirling_log_gamma_correction(counts[i] + shape));
    lanes(|i| {
        let log1p_minus_x = if x[i] > 0.125 { logs[i] - x[i] } else { sum[i] };
        (counts[i] - 0.5) * logs[i] + shape * log1p_minus_x + corrections[i] - correction
    })
}

/// See `stirling_lgamma_positive`. `None` outside the range of its full form.
fn log_gamma_lanes(x: Lanes) -> Option<Lanes> {
    const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_7;
    if !all(&x, |x| (x > 10.0) & (x <= 4_934_720.0)) {
        return None;
    }
    let logs = x.map(libm::log);
    let corrections = lanes(|i| stirling_log_gamma_correction(x[i]));
    Some(lanes(|i| {
        LN_SQRT_2PI + (x[i] - 0.5) * logs[i] - x[i] + corrections[i]
    }))
}

/// See `dispersion_digamma`. `None` for arguments with their own shortcut.
fn digamma_lanes(x: Lanes) -> Option<Lanes> {
    const TOLERANCE: f64 = 1.110_223_024_625_156_5e-16;
    /// Smaller arguments are shifted to at least this.
    const SHIFTED: f64 = 9.0;
    if !all(&x, |x| (x > 1e-10) & (x < 1e12)) {
        return None;
    }
    let steps = x.map(|x| {
        if x < SHIFTED {
            SHIFTED - x.trunc()
        } else {
            0.0
        }
    });
    let shifted = lanes(|i| x[i] + steps[i]);
    let logs = shifted.map(libm::log);
    let half_inverse = lanes(|i| 0.5 / shifted[i]);
    let tolerance = lanes(|i| TOLERANCE * half_inverse[i]);
    let inverse_square = lanes(|i| 1.0 / (shifted[i] * shifted[i]));
    let mut term = lanes(|i| 0.5 * inverse_square[i]);
    let mut sum = lanes(|i| term[i] * DIGAMMA_COEFFICIENTS[2]);
    let mut active: [bool; LANES] = std::array::from_fn(|i| sum[i].abs() >= tolerance[i]);
    let mut k = 2.0;
    for coefficient in &DIGAMMA_COEFFICIENTS[3..] {
        if active == [false; LANES] {
            break;
        }
        let ratio = k / (k + 2.0);
        for i in 0..LANES {
            term[i] = term[i] * ratio * inverse_square[i];
            let next = term[i] * coefficient;
            active[i] &= next.abs() >= tolerance[i];
            sum[i] = if active[i] { sum[i] + next } else { sum[i] };
        }
        k += 2.0;
    }
    for i in 0..LANES {
        sum[i] += half_inverse[i];
    }
    let most = steps.iter().fold(0.0_f64, |most, &steps| most.max(steps));
    let mut step = 1.0;
    while step <= most {
        for i in 0..LANES {
            let next = sum[i] + 1.0 / (x[i] + (steps[i] - step));
            sum[i] = if step <= steps[i] { next } else { sum[i] };
        }
        step += 1.0;
    }
    Some(lanes(|i| logs[i] - sum[i]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn terms_equal_the_scalar_functions() {
        // Only the portable profile uses these terms; the others have the
        // logarithms of the host.
        if crate::numeric_profile() != crate::NumericProfile::Portable {
            return;
        }
        let samples: Vec<Vec<u32>> = vec![
            vec![],
            vec![0, 0],
            vec![5],
            (0..64).collect(),
            vec![
                3, 0, 900, 3, 64, 63, 65, 64, 12, 7, 1_000_000, 0, 1, 2, 9, 10,
            ],
            (0..40).map(|i| (i * i * 7) % 311).collect(),
            vec![u32::MAX, 4_934_710, 100, 8, 200, 300, 400, 500, 600],
        ];
        let mut distinct = DistinctCounts::default();
        for counts in &samples {
            distinct.clear();
            for shape in [
                1e-12, 1e-3, 0.4, 0.999, 1.0, 1.5, 2.75, 7.9, 8.999, 9.0, 10.0, 10.5, 33.0, 512.0,
                1e5, 3e9, 1e13,
            ] {
                distinct.prepare(counts);
                let correction = stirling_log_gamma_correction(shape);
                let expect = |terms: SampleTerms<'_>, zero: f64, scalar: &dyn Fn(f64) -> f64| {
                    let actual: Vec<u64> = terms.from(0).map(f64::to_bits).collect();
                    let expected: Vec<u64> = counts
                        .iter()
                        .map(|&count| match count {
                            0 => zero.to_bits(),
                            _ => scalar(f64::from(count)).to_bits(),
                        })
                        .collect();
                    assert_eq!(actual, expected, "shape {shape}, counts {counts:?}");
                };
                expect(distinct.log_gammas(shape, -2.0), -2.0, &|count| {
                    dispersion_lgamma(count + shape)
                });
                expect(distinct.digammas(shape, 3.0), 3.0, &|count| {
                    dispersion_digamma(count + shape)
                });
                if shape > 10.0 {
                    expect(distinct.centered_gammas(shape), 0.0, &|count| {
                        centered_dispersion_gamma(count, shape, correction)
                    });
                }
            }
        }
    }
}
