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
}

impl CountCache {
    pub(super) fn prepare(&mut self, counts: &[u32]) -> bool {
        let n = counts.len();
        self.ordered.clear();
        self.slot_by_sample.clear();
        self.slots.clear();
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
        while start < n {
            let count = self.ordered[start].1;
            let mut end = start + 1;
            while end < n && self.ordered[end].1 == count {
                end += 1;
            }
            if end - start > 1 {
                for &(sample, _) in &self.ordered[start..end] {
                    self.slot_by_sample[sample] = self.slots.len();
                }
                self.slots.push(CountSlot::default());
            }
            start = end;
        }
        true
    }

    pub(super) fn sample(&mut self, sample: usize, shape: f64) -> CountTerms<'_> {
        let index = self.slot_by_sample[sample];
        let cached = self.slots.get_mut(index).map(|slot| slot.values_at(shape));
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
        let mut cache = CountCache::default();
        let (enabled, allocations) =
            crate::test_allocations::count(|| cache.prepare(&[4, 20, 4, 0, 20]));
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
                let enabled = cache.prepare(&[1, 4, 4, 4, 4]);
                let fresh = cache.sample(1, 1.0).value(CountTerm::LogGamma, || 6.0);
                let repeated = cache.sample(2, 1.0).value(CountTerm::LogGamma, || 7.0);
                let unique = cache.sample(0, 1.0).value(CountTerm::LogGamma, || 8.0);
                (enabled, fresh, repeated, unique)
            });
        assert!(enabled);
        assert_eq!((fresh, repeated, unique), (6.0, 6.0, 8.0));
        assert_eq!(allocations, 0);
        assert!(!cache.prepare(&[1, 2, 3]));
    }
}
