use super::converged_likelihood::LikelihoodOrder;
use crate::numeric::gamma_difference::{digamma_integral_remainders, trigamma_integral_remainders};

#[derive(Clone, Copy)]
pub(super) enum CountTerm {
    LogGamma,
    CenteredLogGamma,
    Digamma,
    DigammaIntegral,
    Trigamma,
    TrigammaIntegral,
}

const TERM_COUNT: usize = 6;
const UNIQUE: usize = usize::MAX;

#[derive(Default)]
struct CountSlot {
    shape_bits: u64,
    values: [Option<f64>; TERM_COUNT],
}

impl CountSlot {
    fn values_at(&mut self, shape: f64) -> &mut [Option<f64>; TERM_COUNT] {
        if self.shape_bits != shape.to_bits() {
            self.shape_bits = shape.to_bits();
            self.values.fill(None);
        }
        &mut self.values
    }
}

#[derive(Default)]
pub(super) struct CountCache {
    ordered: Vec<(usize, u32)>,
    slot_by_sample: Vec<usize>,
    slots: Vec<CountSlot>,
    short_counts: Option<ShortIntegralCounts>,
}

impl CountCache {
    pub(super) fn prepare(&mut self, counts: &[u32], means: &[f64]) -> bool {
        let n = counts.len();
        self.ordered.clear();
        self.slot_by_sample.clear();
        self.slots.clear();
        self.short_counts = None;
        if self.ordered.try_reserve_exact(n).is_err() {
            return false;
        }
        self.ordered.extend(counts.iter().copied().enumerate());
        self.ordered.sort_unstable_by_key(|&(_, count)| count);
        if self.ordered.windows(2).all(|pair| pair[0].1 != pair[1].1)
            || self.slot_by_sample.try_reserve_exact(n).is_err()
            || self.slots.try_reserve_exact(n / 2).is_err()
        {
            return false;
        }
        self.slot_by_sample.resize(n, UNIQUE);
        let mut start = 0;
        let mut short_counts = 0u32;
        let mut short_total = 0;
        while start < n {
            let count = self.ordered[start].1;
            let mut end = start + 1;
            while end < n && self.ordered[end].1 == count {
                end += 1;
            }
            if end - start > 1 {
                if (1..=32).contains(&count) {
                    short_counts |= 1 << (count - 1);
                    short_total += count;
                }
                for &(sample, _) in &self.ordered[start..end] {
                    self.slot_by_sample[sample] = self.slots.len();
                }
                self.slots.push(CountSlot::default());
            }
            start = end;
        }
        self.short_counts =
            ShortIntegralCounts::new(short_counts, short_total, &self.ordered, means);
        true
    }

    pub(super) fn prepare_integrals(&mut self, shape: f64, order: LikelihoodOrder) {
        let Some(short) = &self.short_counts else {
            return;
        };
        if shape < short.minimum_shape || !(shape + short.maximum_mean).is_finite() {
            return;
        }
        let counts = (1..=32).filter(|count| short.mask & (1 << (count - 1)) != 0);
        let slots = &mut self.slots[short.first_slot..];
        match order {
            LikelihoodOrder::Value => {}
            LikelihoodOrder::Score => fill_integral_slots(
                slots,
                shape,
                CountTerm::DigammaIntegral,
                digamma_integral_remainders(shape, counts),
            ),
            LikelihoodOrder::Curvature => fill_integral_slots(
                slots,
                shape,
                CountTerm::TrigammaIntegral,
                trigamma_integral_remainders(shape, counts),
            ),
        }
    }

    pub(super) fn sample(&mut self, sample: usize, shape: f64) -> CountTerms<'_> {
        let index = self.slot_by_sample[sample];
        let cached = self.slots.get_mut(index).map(|slot| slot.values_at(shape));
        CountTerms { cached }
    }
}

fn fill_integral_slots(
    slots: &mut [CountSlot],
    shape: f64,
    term: CountTerm,
    values: impl Iterator<Item = f64>,
) {
    for (slot, value) in slots.iter_mut().zip(values) {
        slot.values_at(shape)[term as usize] = Some(value);
    }
}

struct ShortIntegralCounts {
    mask: u32,
    first_slot: usize,
    minimum_shape: f64,
    maximum_mean: f64,
}

impl ShortIntegralCounts {
    fn new(mask: u32, total: u32, ordered: &[(usize, u32)], means: &[f64]) -> Option<Self> {
        let largest = u32::BITS - mask.leading_zeros();
        if total - largest < 64 {
            return None;
        }
        let mut maximum_mean = 0.0_f64;
        let mut maximum_residual = 0.0_f64;
        for &(sample, count) in ordered.iter().take_while(|&&(_, count)| count <= 32) {
            if count == 0 || mask & (1 << (count - 1)) == 0 {
                continue;
            }
            let mean = *means.get(sample)?;
            if !mean.is_finite() || mean <= 0.0 {
                return None;
            }
            maximum_mean = maximum_mean.max(mean);
            maximum_residual = maximum_residual.max((f64::from(count) - mean).abs());
        }
        Some(Self {
            mask,
            first_slot: usize::from(ordered.get(1).is_some_and(|&(_, count)| count == 0)),
            minimum_shape: 2.0 * maximum_residual,
            maximum_mean,
        })
    }
}

#[derive(Default)]
pub(super) struct CountTerms<'a> {
    cached: Option<&'a mut [Option<f64>; TERM_COUNT]>,
}

impl CountTerms<'_> {
    pub(super) fn value(&mut self, term: CountTerm, calculate: impl FnOnce() -> f64) -> f64 {
        match self.cached.as_deref_mut() {
            Some(values) => *values[term as usize].get_or_insert_with(calculate),
            None => calculate(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_counts_reuse_only_terms_of_the_same_kind_and_shape() {
        let mut cache = CountCache::default();
        let (enabled, allocations) =
            crate::test_allocations::count(|| cache.prepare(&[4, 20, 4, 0, 20], &[1.0; 5]));
        assert!(enabled);
        assert_eq!(allocations, 3);
        let mut first = cache.sample(0, 1.0);
        assert_eq!(first.value(CountTerm::LogGamma, || 2.0), 2.0);
        assert_eq!(first.value(CountTerm::Digamma, || 1.5), 1.5);
        let mut repeated = cache.sample(2, 1.0);
        assert_eq!(repeated.value(CountTerm::LogGamma, || 3.0), 2.0);
        assert_eq!(repeated.value(CountTerm::Digamma, || 3.0), 1.5);
        assert_eq!(cache.sample(1, 1.0).value(CountTerm::LogGamma, || 3.0), 3.0);
        assert_eq!(cache.sample(2, 2.0).value(CountTerm::LogGamma, || 5.0), 5.0);
        let ((enabled, fresh, repeated, unique), allocations) =
            crate::test_allocations::count(|| {
                let enabled = cache.prepare(&[1, 4, 4, 4, 4], &[2.0; 5]);
                let fresh = cache.sample(1, 1.0).value(CountTerm::LogGamma, || 6.0);
                let repeated = cache.sample(2, 1.0).value(CountTerm::LogGamma, || 7.0);
                let unique = cache.sample(0, 1.0).value(CountTerm::LogGamma, || 8.0);
                (enabled, fresh, repeated, unique)
            });
        assert!(enabled);
        assert_eq!((fresh, repeated, unique), (6.0, 6.0, 8.0));
        assert_eq!(allocations, 0);
        assert!(!cache.prepare(&[1, 2, 3], &[1.0; 3]));
    }

    #[test]
    fn short_integral_prefixes_share_repeated_slots_for_their_shape() {
        let counts: Vec<u32> = (0..=17).rev().flat_map(|count| [count; 2]).collect();
        let means: Vec<f64> = counts.iter().map(|count| f64::from(*count) + 3.0).collect();
        let mut cache = CountCache::default();
        assert!(cache.prepare(&counts, &means));
        cache.prepare_integrals(4.0, LikelihoodOrder::Score);
        cache.prepare_integrals(4.0, LikelihoodOrder::Curvature);
        assert!(
            cache
                .slots
                .iter()
                .all(|slot| slot.values.iter().all(Option::is_none))
        );
        cache.prepare_integrals(8.0, LikelihoodOrder::Score);
        cache.prepare_integrals(8.0, LikelihoodOrder::Curvature);
        for (sample, &count) in counts.iter().enumerate().filter(|(_, count)| **count != 0) {
            let mut terms = cache.sample(sample, 8.0);
            let cached = terms.value(CountTerm::DigammaIntegral, || {
                panic!("short score slot for {count} was not filled")
            });
            let expected = crate::numeric::gamma_difference::digamma_integral_remainder(8.0, count);
            assert_eq!(cached.to_bits(), expected.to_bits());
            let cached = terms.value(CountTerm::TrigammaIntegral, || {
                panic!("short curvature slot for {count} was not filled")
            });
            let expected =
                crate::numeric::gamma_difference::trigamma_integral_remainder(8.0, count);
            assert_eq!(cached.to_bits(), expected.to_bits());
        }
    }
}
