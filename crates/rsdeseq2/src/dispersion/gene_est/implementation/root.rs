//! Converged maximization of the fixed-mean dispersion objective.

use super::count_cache::CountCache;
use super::*;
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::root::{RootEvaluation, safeguarded_root_from};
use std::cell::RefCell;

const SCORE_GRID_INTERVALS: usize = 32;

fn score_grid(lower: f64, upper: f64) -> impl Iterator<Item = f64> {
    // The validated dispersion bounds give logarithms between -745 and 710.
    let step = (upper - lower) / SCORE_GRID_INTERVALS as f64;
    (1..=SCORE_GRID_INTERVALS).map(move |index| lower + step * index as f64)
}

struct DispersionCandidate {
    point: f64,
    value: f64,
    route: DispersionRootRoute,
}

impl DispersionCandidate {
    fn new(
        input: DispersionObjectiveInput<'_>,
        point: f64,
        route: DispersionRootRoute,
    ) -> Result<Self, DeseqError> {
        Ok(Self {
            point,
            value: dispersion_log_posterior_objective(input, point)?,
            route,
        })
    }

    fn consider(&mut self, candidate: Self) {
        if candidate.value > self.value {
            *self = candidate;
        }
    }
}

struct MapSeed {
    gene_log: f64,
    prior: DispersionPrior,
}

impl MapSeed {
    fn first_trial(&self, left: (f64, f64), right: (f64, f64)) -> f64 {
        if left.1 <= 0.0 || right.1 >= 0.0 {
            return f64::NAN;
        }
        let width = right.0 - left.0;
        let score_drop = left.1 - right.1;
        let fraction = self.prior.variance.recip() / (score_drop / width);
        if !(0.0 < fraction && fraction < 1.0) {
            return f64::NAN;
        }
        let trial = self.gene_log + (self.prior.log_mean - self.gene_log) * fraction;
        let secant = left.0 + width * (left.1 / score_drop);
        if left.0 < trial
            && trial < right.0
            && (trial - secant).abs() < (left.0.midpoint(right.0) - secant).abs()
        {
            trial
        } else {
            f64::NAN
        }
    }
}

pub(super) fn maximize_dispersion(
    input: DispersionObjectiveInput<'_>,
    min_disp: f64,
    max_disp: f64,
    initial: f64,
    count_workspace: &RefCell<CountCache>,
) -> Result<DispersionSolution, DeseqError> {
    let count_cache = count_workspace
        .borrow_mut()
        .prepare(input.counts, input.mu)
        .then_some(count_workspace);
    let input = DispersionObjectiveInput {
        count_cache,
        ..input
    };
    let lower = min_disp.ln_p();
    let upper = max_disp.ln_p();
    let initial_log = initial.clamp(min_disp, max_disp).ln_p();
    let map_seed = input
        .prior
        .filter(|prior| min_disp < initial && initial < max_disp && initial_log != prior.log_mean)
        .map(|prior| MapSeed {
            gene_log: initial_log,
            prior,
        });
    let mut best = DispersionCandidate::new(input, lower, DispersionRootRoute::LowerBound)?;
    best.consider(DispersionCandidate::new(
        input,
        upper,
        DispersionRootRoute::UpperBound,
    )?);

    let mut evaluations = 0;
    let mut stationary_points = 0;
    if lower < upper {
        let mut left = (lower, dispersion_log_posterior_score(input, lower)?.0);
        evaluations += 1;
        for right_point in score_grid(lower, upper) {
            let right = (
                right_point,
                dispersion_log_posterior_score(input, right_point)?.0,
            );
            evaluations += 1;
            let stationary = if right.1 == 0.0 && right_point < upper {
                Some(right_point)
            } else if left.1 != 0.0
                && right.1 != 0.0
                && left.1.is_sign_negative() != right.1.is_sign_negative()
            {
                let first_trial = map_seed
                    .as_ref()
                    .map_or(f64::NAN, |seed| seed.first_trial(left, right));
                let result = safeguarded_root_from([left, right], first_trial, |point| {
                    let (score, rounding_error) = dispersion_log_posterior_score(input, point)?;
                    let derivative = if rounding_error.is_finite() && score.abs() <= rounding_error
                    {
                        f64::NAN
                    } else {
                        dispersion_log_posterior_second_derivative_objective(input, point)?
                    };
                    Ok::<_, DeseqError>(RootEvaluation {
                        score,
                        derivative,
                        rounding_error,
                    })
                })?
                .ok_or_else(|| DeseqError::InvalidDispersion {
                    reason: "Converged refinement of the dispersion score did not converge".into(),
                })?;
                evaluations += result.evaluations;
                (lower < result.location && result.location < upper).then_some(result.location)
            } else {
                None
            };
            if let Some(point) = stationary {
                stationary_points += 1;
                best.consider(DispersionCandidate::new(
                    input,
                    point,
                    DispersionRootRoute::Interior,
                )?);
            }
            left = right;
        }
    }

    let dispersion = match best.route {
        DispersionRootRoute::LowerBound => min_disp,
        DispersionRootRoute::UpperBound => max_disp,
        DispersionRootRoute::Interior => best.point.exp_p(),
    };
    let initial_lp = dispersion_log_posterior_objective(input, initial_log)?;
    Ok(DispersionSolution {
        dispersion,
        log_alpha: best.point,
        iter: evaluations,
        iter_accept: 0,
        initial_log_alpha: initial_log,
        initial_lp,
        initial_dlp: None,
        last_lp: best.value,
        last_change: best.value - initial_lp,
        converged: true,
        root_diagnostics: Some(DispersionRootDiagnostics {
            route: best.route,
            stationary_points,
        }),
    })
}

#[cfg(test)]
mod tests {
    use super::super::grid::linspace;
    use super::*;

    #[test]
    fn map_seed_uses_the_local_mix_of_the_gene_estimate_and_trend() {
        let seed = MapSeed {
            gene_log: 1.0,
            prior: DispersionPrior::new(0.0, 1.0).unwrap(),
        };
        assert_eq!(seed.first_trial((0.0, 3.0), (2.0, -5.0)), 0.75);
        assert!(seed.first_trial((0.0, -3.0), (2.0, 5.0)).is_nan());
        assert!(seed.first_trial((0.0, 1.0), (2.0, -1.0)).is_nan());
        assert!(seed.first_trial((0.0, 4.0), (2.0, -4.0)).is_nan());
    }

    #[test]
    fn streamed_score_grid_preserves_bits_and_uses_no_heap_storage() {
        for (lower, upper) in [(-744.375, 709.3), (-50.0, 0.0001), (-0.0, 0.5)] {
            let (reference, before) = crate::test_allocations::count(|| {
                linspace(lower, upper, SCORE_GRID_INTERVALS + 1).unwrap()
            });
            let (matches, after) = crate::test_allocations::count(|| {
                score_grid(lower, upper)
                    .map(f64::to_bits)
                    .eq(reference.iter().skip(1).map(|point| point.to_bits()))
            });
            assert!(matches && before > 0);
            assert_eq!(after, 0);
        }
    }
}
