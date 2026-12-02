//! Bracketed Newton iteration with bisection safeguards.

/// Score and derivative evaluated at one location.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RootEvaluation {
    /// Function whose zero is sought.
    pub score: f64,
    /// Derivative of the score. A non-finite value requests bisection.
    pub derivative: f64,
    /// Nonnegative, finite estimate of absolute score rounding error.
    pub rounding_error: f64,
}

/// Refined location and the amount of refinement work.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BracketedRoot {
    /// Estimated root within the original bracket.
    pub location: f64,
    /// Number of score evaluations beyond the supplied endpoint values.
    pub evaluations: usize,
}

/// Solve within a finite sign-changing bracket with known endpoint scores.
///
/// The bracket contains `(location, score)` at the lower and upper
/// endpoints in that order. Returns `None` if the bracket or an evaluated
/// score is invalid or if the iteration limit is reached. Evaluation
/// errors are returned directly.
pub fn safeguarded_root<E>(
    bracket: [(f64, f64); 2],
    evaluate: impl FnMut(f64) -> Result<RootEvaluation, E>,
) -> Result<Option<BracketedRoot>, E> {
    safeguarded_root_from(bracket, f64::NAN, evaluate)
}

/// Refine a bracket using a proposed first trial strictly inside it.
///
/// The bracket midpoint supplies the first trial when the proposal is unusable.
#[doc(hidden)]
pub fn safeguarded_root_from<E>(
    mut bracket: [(f64, f64); 2],
    first_trial: f64,
    mut evaluate: impl FnMut(f64) -> Result<RootEvaluation, E>,
) -> Result<Option<BracketedRoot>, E> {
    let [(lower, lower_score), (upper, upper_score)] = bracket;
    if !(lower.is_finite()
        && upper.is_finite()
        && lower < upper
        && lower_score.is_finite()
        && upper_score.is_finite())
    {
        return Ok(None);
    }
    if lower_score == 0.0 || upper_score == 0.0 {
        return Ok(Some(best_endpoint(bracket, 0)));
    }
    if lower_score.is_sign_negative() == upper_score.is_sign_negative() {
        return Ok(None);
    }

    let mut location = if lower < first_trial && first_trial < upper {
        first_trial
    } else {
        lower.midpoint(upper)
    };
    let mut newton_step = false;
    // At most two evaluations per binary exponent lost to bisection,
    // including the subnormal range.
    for evaluations in 0..4300 {
        let [(lower, lower_score), (upper, _)] = bracket;
        if upper - lower <= 4.0 * spacing(lower).max(spacing(upper))
            || location <= lower
            || upper <= location
        {
            return Ok(Some(best_endpoint(bracket, evaluations)));
        }
        let evaluation = evaluate(location)?;
        if !evaluation.score.is_finite()
            || !evaluation.rounding_error.is_finite()
            || evaluation.rounding_error < 0.0
        {
            return Ok(None);
        }
        if evaluation.score.abs() <= evaluation.rounding_error {
            return Ok(Some(BracketedRoot {
                location,
                evaluations: evaluations + 1,
            }));
        }

        let replace_upper = evaluation.score.is_sign_negative() != lower_score.is_sign_negative();
        bracket[usize::from(replace_upper)] = (location, evaluation.score);
        let new_lower = bracket[0].0;
        let new_upper = bracket[1].0;
        let proposal = location - evaluation.score / evaluation.derivative;
        let half_width = 0.5 * upper - 0.5 * lower;
        newton_step = evaluation.derivative.is_finite()
            && new_lower < proposal
            && proposal < new_upper
            && (!newton_step || new_upper - new_lower <= half_width);
        location = if newton_step {
            proposal
        } else {
            new_lower.midpoint(new_upper)
        };
    }
    Ok(None)
}

fn best_endpoint(bracket: [(f64, f64); 2], evaluations: usize) -> BracketedRoot {
    let [(lower, lower_score), (upper, upper_score)] = bracket;
    BracketedRoot {
        location: if lower_score.abs() <= upper_score.abs() {
            lower
        } else {
            upper
        },
        evaluations,
    }
}

fn spacing(value: f64) -> f64 {
    let magnitude = value.abs();
    let next = magnitude.next_up();
    if next.is_finite() {
        next - magnitude
    } else {
        magnitude - magnitude.next_down()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn evaluation(score: f64, derivative: f64) -> Result<RootEvaluation, ()> {
        Ok(RootEvaluation {
            score,
            derivative,
            rounding_error: 0.0,
        })
    }

    #[test]
    fn refines_a_root_with_newton_and_bisection() {
        let root = safeguarded_root([(0.0, -2.0), (2.0, 2.0)], |x| {
            Ok::<_, ()>(RootEvaluation {
                score: x.mul_add(x, -2.0),
                derivative: 2.0 * x,
                rounding_error: 2.0 * f64::EPSILON,
            })
        })
        .unwrap()
        .unwrap();
        assert!(root.location.to_bits().abs_diff(2.0_f64.sqrt().to_bits()) <= 4);
        assert!(root.evaluations < 60);
    }

    #[test]
    fn uses_bisection_with_an_unavailable_derivative() {
        let target = 0.731_f64;
        let root = safeguarded_root([(0.0, -target), (1.0, 1.0 - target)], |x| {
            evaluation(x - target, f64::NAN)
        })
        .unwrap()
        .unwrap();
        assert!(root.location.to_bits().abs_diff(target.to_bits()) <= 4);
        assert!(root.evaluations > 40);
    }

    #[test]
    fn uses_only_strictly_interior_starting_points() {
        for (start, expected) in [(0.25, 0.25), (0.0, 1.0), (3.0, 1.0), (f64::NAN, 1.0)] {
            let root = safeguarded_root_from([(0.0, -1.0), (2.0, 1.0)], start, |trial| {
                assert_eq!(trial, expected);
                evaluation(0.0, f64::NAN)
            })
            .unwrap()
            .unwrap();
            assert_eq!(root.location, expected);
            assert_eq!(root.evaluations, 1);
        }
    }

    #[test]
    fn stops_at_an_endpoint_or_when_the_score_reaches_rounding_error() {
        let endpoint = safeguarded_root([(2.0, 0.0), (3.0, 1.0)], |_| {
            panic!("endpoint roots need no evaluation")
        });
        assert_eq!(
            endpoint,
            Ok::<_, ()>(Some(BracketedRoot {
                location: 2.0,
                evaluations: 0
            }))
        );
        let near = safeguarded_root([(1.0, -1.0), (3.0, 1.0)], |_| {
            Ok::<_, ()>(RootEvaluation {
                score: 2e-17,
                derivative: f64::NAN,
                rounding_error: 1e-16,
            })
        })
        .unwrap()
        .unwrap();
        assert_eq!(near.evaluations, 1);
        assert_eq!(near.location, 2.0);
    }

    #[test]
    fn reports_invalid_brackets_and_propagates_callback_errors() {
        assert_eq!(
            safeguarded_root([(0.0, 1.0), (2.0, 2.0)], |_| evaluation(1.0, 0.0)),
            Ok(None)
        );
        assert_eq!(
            safeguarded_root([(0.0, -1.0), (2.0, 1.0)], |_| Err("score")),
            Err("score")
        );
    }
}
