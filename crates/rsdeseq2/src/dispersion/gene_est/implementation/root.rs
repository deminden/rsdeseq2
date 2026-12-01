//! Converged maximization of the fixed-mean dispersion objective.

use super::*;
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::root::{RootEvaluation, safeguarded_root};

const SCORE_GRID_INTERVALS: usize = 32;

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

pub(super) fn maximize_dispersion(
    input: DispersionObjectiveInput<'_>,
    min_disp: f64,
    max_disp: f64,
    initial: f64,
) -> Result<DispersionLineSearchOutput, DeseqError> {
    let count_cache = super::count_cache::CountCache::for_solve(input.counts);
    let input = DispersionObjectiveInput {
        count_cache: count_cache.as_ref(),
        ..input
    };
    let lower = min_disp.ln_p();
    let upper = max_disp.ln_p();
    let mut best = DispersionCandidate::new(input, lower, DispersionRootRoute::LowerBound)?;
    best.consider(DispersionCandidate::new(
        input,
        upper,
        DispersionRootRoute::UpperBound,
    )?);

    let mut evaluations = 0;
    let mut stationary_points = 0;
    if lower < upper {
        let grid = linspace(lower, upper, SCORE_GRID_INTERVALS + 1)?;
        let mut left = (lower, dispersion_log_posterior_score(input, lower)?.0);
        evaluations += 1;
        for right_point in grid.into_iter().skip(1) {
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
                let result = safeguarded_root([left, right], |point| {
                    let (score, rounding_error) = dispersion_log_posterior_score(input, point)?;
                    let derivative =
                        dispersion_log_posterior_second_derivative_objective(input, point)?;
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
    let initial_log = initial.clamp(min_disp, max_disp).ln_p();
    let initial_lp = dispersion_log_posterior_objective(input, initial_log)?;
    Ok(DispersionLineSearchOutput {
        dispersion,
        log_alpha: best.point,
        iter: evaluations + 2,
        iter_accept: 0,
        initial_lp,
        initial_dlp: dispersion_log_posterior_score(input, initial_log)?.0,
        last_lp: best.value,
        last_dlp: dispersion_log_posterior_score(input, best.point)?.0,
        last_d2lp: dispersion_log_posterior_second_derivative_objective(input, best.point)?,
        last_change: best.value - initial_lp,
        converged: true,
        root_diagnostics: Some(DispersionRootDiagnostics {
            route: best.route,
            stationary_points,
        }),
    })
}
