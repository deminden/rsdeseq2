use std::cell::RefCell;

use crate::matrix::try_alloc_matrix;
use crate::numeric::gamma_difference::digamma_integral_remainders;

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

pub(super) struct CountCache {
    slot_by_sample: Vec<usize>,
    slots: Vec<CountSlot>,
    short_score: Option<ShortScoreCounts>,
}

impl CountCache {
    pub(super) fn for_solve(counts: &[u32], means: &[f64]) -> Option<RefCell<Self>> {
        let n = counts.len();
        let mut ordered = try_alloc_matrix(n, 1, "dispersion count order").ok()?;
        ordered.extend(counts.iter().copied().enumerate());
        ordered.sort_unstable_by_key(|&(_, count)| count);
        if ordered.windows(2).all(|pair| pair[0].1 != pair[1].1) {
            return None;
        }
        let mut slot_by_sample = try_alloc_matrix(n, 1, "dispersion count slots").ok()?;
        slot_by_sample.resize(n, UNIQUE);
        let mut slots = try_alloc_matrix(n / 2, 1, "dispersion repeated count values").ok()?;
        let mut start = 0;
        let mut short_counts = 0u32;
        let mut short_total = 0;
        while start < n {
            let count = ordered[start].1;
            let mut end = start + 1;
            while end < n && ordered[end].1 == count {
                end += 1;
            }
            if end - start > 1 {
                if (1..=32).contains(&count) {
                    short_counts |= 1 << (count - 1);
                    short_total += count;
                }
                for &(sample, _) in &ordered[start..end] {
                    slot_by_sample[sample] = slots.len();
                }
                slots.push(CountSlot::default());
            }
            start = end;
        }
        let short_score = ShortScoreCounts::new(short_counts, short_total, &ordered, means);
        (!slots.is_empty()).then_some(RefCell::new(Self {
            slot_by_sample,
            slots,
            short_score,
        }))
    }

    pub(super) fn prepare_score(&mut self, shape: f64) {
        let Some(short) = &self.short_score else {
            return;
        };
        if shape < short.minimum_shape || !(shape + short.maximum_mean).is_finite() {
            return;
        }
        let counts = (1..=32).filter(|count| short.mask & (1 << (count - 1)) != 0);
        for (slot, value) in self.slots[short.first_slot..]
            .iter_mut()
            .zip(digamma_integral_remainders(shape, counts))
        {
            slot.values_at(shape)[CountTerm::DigammaIntegral as usize] = Some(value);
        }
    }

    pub(super) fn sample(&mut self, sample: usize, shape: f64) -> CountTerms<'_> {
        let index = self.slot_by_sample[sample];
        let cached = self.slots.get_mut(index).map(|slot| slot.values_at(shape));
        CountTerms { cached }
    }
}

struct ShortScoreCounts {
    mask: u32,
    first_slot: usize,
    minimum_shape: f64,
    maximum_mean: f64,
}

impl ShortScoreCounts {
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
        let cache = CountCache::for_solve(&[4, 20, 4, 0, 20], &[1.0; 5]).unwrap();
        let mut cache = cache.borrow_mut();
        let mut first = cache.sample(0, 1.0);
        assert_eq!(first.value(CountTerm::LogGamma, || 2.0), 2.0);
        assert_eq!(first.value(CountTerm::Digamma, || 1.5), 1.5);
        let mut repeated = cache.sample(2, 1.0);
        assert_eq!(repeated.value(CountTerm::LogGamma, || 3.0), 2.0);
        assert_eq!(repeated.value(CountTerm::Digamma, || 3.0), 1.5);
        assert_eq!(cache.sample(1, 1.0).value(CountTerm::LogGamma, || 3.0), 3.0);
        assert_eq!(cache.sample(2, 2.0).value(CountTerm::LogGamma, || 5.0), 5.0);
        assert!(CountCache::for_solve(&[1, 2, 3], &[1.0; 3]).is_none());
    }

    #[test]
    fn short_score_prefix_fills_repeated_slots_for_its_shape() {
        let counts: Vec<u32> = (0..=17).rev().flat_map(|count| [count; 2]).collect();
        let means: Vec<f64> = counts.iter().map(|count| f64::from(*count) + 3.0).collect();
        let cache = CountCache::for_solve(&counts, &means).unwrap();
        let mut cache = cache.borrow_mut();
        cache.prepare_score(4.0);
        assert!(
            cache
                .slots
                .iter()
                .all(|slot| slot.values.iter().all(Option::is_none))
        );
        cache.prepare_score(8.0);
        for (sample, &count) in counts.iter().enumerate().filter(|(_, count)| **count != 0) {
            let cached = cache
                .sample(sample, 8.0)
                .value(CountTerm::DigammaIntegral, || {
                    panic!("short score slot for {count} was not filled")
                });
            let expected = crate::numeric::gamma_difference::digamma_integral_remainder(8.0, count);
            assert_eq!(cached.to_bits(), expected.to_bits());
        }
    }
}
