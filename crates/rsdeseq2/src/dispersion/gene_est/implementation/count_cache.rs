use std::cell::RefCell;

use crate::matrix::try_alloc_matrix;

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

pub(super) struct CountCache {
    slot_by_sample: Vec<usize>,
    slots: Vec<CountSlot>,
}

impl CountCache {
    pub(super) fn for_solve(counts: &[u32]) -> Option<RefCell<Self>> {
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
        while start < n {
            let count = ordered[start].1;
            let mut end = start + 1;
            while end < n && ordered[end].1 == count {
                end += 1;
            }
            if end - start > 1 {
                for &(sample, _) in &ordered[start..end] {
                    slot_by_sample[sample] = slots.len();
                }
                slots.push(CountSlot::default());
            }
            start = end;
        }
        (!slots.is_empty()).then_some(RefCell::new(Self {
            slot_by_sample,
            slots,
        }))
    }

    pub(super) fn sample(&mut self, sample: usize, shape: f64) -> CountTerms<'_> {
        let index = self.slot_by_sample[sample];
        let cached = self.slots.get_mut(index).map(|slot| {
            if slot.shape_bits != shape.to_bits() {
                slot.shape_bits = shape.to_bits();
                slot.values.fill(None);
            }
            &mut slot.values
        });
        CountTerms { cached }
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
        let cache = CountCache::for_solve(&[4, 20, 4, 0, 20]).unwrap();
        let mut cache = cache.borrow_mut();
        let mut first = cache.sample(0, 1.0);
        assert_eq!(first.value(CountTerm::LogGamma, || 2.0), 2.0);
        assert_eq!(first.value(CountTerm::Digamma, || 1.5), 1.5);
        let mut repeated = cache.sample(2, 1.0);
        assert_eq!(repeated.value(CountTerm::LogGamma, || 3.0), 2.0);
        assert_eq!(repeated.value(CountTerm::Digamma, || 3.0), 1.5);
        assert_eq!(cache.sample(1, 1.0).value(CountTerm::LogGamma, || 3.0), 3.0);
        assert_eq!(cache.sample(2, 2.0).value(CountTerm::LogGamma, || 5.0), 5.0);
        assert!(CountCache::for_solve(&[1, 2, 3]).is_none());
    }
}
