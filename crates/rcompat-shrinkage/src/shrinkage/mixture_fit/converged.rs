use super::{DenseMatrix, Error, Problem, try_dense_matrix};
use rcompat_numeric::math::{
    dense::Cholesky,
    root::{RootEvaluation, safeguarded_root},
};

pub(super) const TOLERANCE: f64 = 1e-10;

pub(super) struct Solution {
    pub weights: Vec<f64>,
    pub residual: f64,
    pub evaluations: usize,
}

struct Stationarity {
    enter: usize,
    leave: usize,
    residual: f64,
}

impl Stationarity {
    fn new(weights: &[f64], gradient: &[f64]) -> Self {
        let mut enter = 0;
        let mut leave = largest_weight(weights);
        for (index, (&weight, &value)) in weights.iter().zip(gradient).enumerate() {
            if value < gradient[enter] {
                enter = index;
            }
            if weight > 0.0 && value > gradient[leave] {
                leave = index;
            }
        }
        let primal = (weights.iter().sum::<f64>() - 1.0).abs();
        let negative = weights.iter().map(|&w| -w).fold(0.0, f64::max);
        let residual = (gradient[leave] - gradient[enter])
            .max(primal)
            .max(negative);
        Self {
            enter,
            leave,
            residual,
        }
    }
}

fn largest_weight(weights: &[f64]) -> usize {
    let mut largest = 0;
    for (index, &weight) in weights.iter().enumerate().skip(1) {
        if weight > weights[largest] {
            largest = index;
        }
    }
    largest
}

impl Problem {
    fn simplex_residual(&self, weights: &[f64]) -> f64 {
        Stationarity::new(weights, &self.objective_gradient(weights).1).residual
    }

    pub(super) fn polish_simplex(
        &self,
        mut weights: Vec<f64>,
        max_iterations: usize,
    ) -> Result<Solution, Error> {
        let mut hessian = DenseMatrix::default();
        let mut evaluations = 0;
        for _ in 0..max_iterations {
            let (_, gradient) = self.objective_gradient(&weights);
            evaluations += 1;
            let state = Stationarity::new(&weights, &gradient);
            if state.residual <= TOLERANCE {
                return Ok(Solution {
                    weights,
                    residual: state.residual,
                    evaluations,
                });
            }
            if hessian.nrows() == 0 {
                hessian = try_dense_matrix(
                    self.components,
                    self.components,
                    "mixture Hessian",
                    |_, _| 0.0,
                )?;
            }
            self.hessian_into(&weights, &mut hessian);
            let mut next = None;
            if let Some(direction) = face_direction(&weights, &gradient, &hessian, state.enter)? {
                next = self.update_weights(&weights, &direction, &mut evaluations);
            }
            if next.is_none() && state.enter != state.leave {
                let mut direction = vec![0.0; self.components];
                direction[state.enter] = 1.0;
                direction[state.leave] = -1.0;
                next = self.update_weights(&weights, &direction, &mut evaluations);
            }
            let Some(next) = next else { break };
            weights = next;
        }
        let residual = self.simplex_residual(&weights);
        Ok(Solution {
            weights,
            residual,
            evaluations: evaluations + 1,
        })
    }

    fn update_weights(
        &self,
        weights: &[f64],
        direction: &[f64],
        evaluations: &mut usize,
    ) -> Option<Vec<f64>> {
        let edge = |weight: f64, change: f64| {
            if change < 0.0 {
                -weight / change
            } else {
                f64::INFINITY
            }
        };
        let max_step = weights
            .iter()
            .zip(direction)
            .map(|(&w, &d)| edge(w, d))
            .fold(1.0, f64::min);
        if max_step <= 0.0 {
            return None;
        }

        let terms = self.directional_terms(weights, direction);
        let mut evaluate = |step| {
            *evaluations += 1;
            Ok::<_, std::convert::Infallible>(directional_score(&terms, step))
        };
        let start = evaluate(0.0).ok()?.score;
        if start >= 0.0 {
            return None;
        }
        let end = evaluate(max_step).ok()?.score;
        let step = if end <= 0.0 {
            max_step
        } else {
            safeguarded_root([(0.0, start), (max_step, end)], evaluate)
                .ok()??
                .location
        };
        let mut updated = weights
            .iter()
            .zip(direction)
            .map(|(&w, &d)| {
                if step >= edge(w, d) {
                    0.0
                } else {
                    d.mul_add(step, w).max(0.0)
                }
            })
            .collect::<Vec<_>>();
        let largest = largest_weight(&updated);
        let adjustment = 1.0 - updated.iter().sum::<f64>();
        updated[largest] += adjustment;
        (updated != weights).then_some(updated)
    }

    fn directional_terms(&self, weights: &[f64], direction: &[f64]) -> Vec<DirectionalTerm> {
        let rows = self
            .likelihoods
            .chunks_exact(self.components)
            .zip(&self.observation_weights)
            .filter(|(_, count)| **count > 0.0)
            .map(|(row, &count)| DirectionalTerm {
                base: row.iter().zip(weights).map(|(&l, &w)| l * w).sum::<f64>() + self.offset,
                change: row.iter().zip(direction).map(|(&l, &d)| l * d).sum(),
                mass: count / self.mass,
            });
        let prior = self
            .prior_counts
            .iter()
            .zip(weights)
            .zip(direction)
            .filter(|((count, _), _)| **count > 0.0)
            .map(|((&count, &w), &d)| DirectionalTerm {
                base: w + self.offset,
                change: d,
                mass: count / self.mass,
            });
        rows.chain(prior).collect()
    }
}

fn face_direction(
    weights: &[f64],
    gradient: &[f64],
    hessian: &DenseMatrix,
    enter: usize,
) -> Result<Option<Vec<f64>>, Error> {
    let anchor = largest_weight(weights);
    let free = (0..weights.len())
        .filter(|&j| j != anchor && (weights[j] > 0.0 || j == enter))
        .collect::<Vec<_>>();
    if free.is_empty() {
        return Ok(None);
    }
    let reduced = try_dense_matrix(free.len(), free.len(), "mixture face Hessian", |i, j| {
        let (i, j) = (free[i], free[j]);
        (hessian[(i, j)] - hessian[(i, anchor)])
            + (hessian[(anchor, anchor)] - hessian[(anchor, j)])
    })?;
    let Some(factor) = Cholesky::new(reduced) else {
        return Ok(None);
    };
    let mut step = free
        .iter()
        .map(|&j| gradient[anchor] - gradient[j])
        .collect::<Vec<_>>();
    factor.solve_in_place(&mut step);
    if step.iter().any(|d| !d.is_finite()) {
        return Ok(None);
    }
    let mut direction = vec![0.0; weights.len()];
    direction[anchor] = -step.iter().sum::<f64>();
    for (index, delta) in free.into_iter().zip(step) {
        direction[index] = delta;
    }
    Ok(direction[anchor].is_finite().then_some(direction))
}

struct DirectionalTerm {
    base: f64,
    change: f64,
    mass: f64,
}

fn directional_score(terms: &[DirectionalTerm], step: f64) -> RootEvaluation {
    let mut score = 0.0;
    let mut correction = 0.0;
    let mut absolute_score = 0.0;
    let mut derivative = 0.0;
    for term in terms {
        let likelihood = term.change.mul_add(step, term.base);
        if likelihood <= 0.0 {
            return RootEvaluation {
                score: f64::MAX,
                derivative: f64::INFINITY,
                rounding_error: 0.0,
            };
        }
        let ratio = term.change / likelihood;
        let contribution = -term.mass * ratio;
        let corrected = contribution - correction;
        let next = score + corrected;
        correction = (next - score) - corrected;
        score = next;
        absolute_score += contribution.abs();
        derivative += term.mass * ratio * ratio;
    }
    RootEvaluation {
        score,
        derivative,
        rounding_error: 8.0 * f64::EPSILON * absolute_score,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shrinkage::{MixtureFitOptions, MixtureOptimizer, fit_mixture_proportions};
    use crate::{
        Precision,
        matrix::{MatrixOrder, MatrixView},
    };

    #[test]
    fn reports_the_residual_at_returned_boundary_weights_with_an_offset() {
        let absent = f64::NEG_INFINITY;
        let log_likelihoods = [0.0, absent, absent, absent, 0.0, absent];
        let matrix = MatrixView::new(2, 3, &log_likelihoods, MatrixOrder::RowMajor).unwrap();
        let observations = [2.0, 3.0];
        let dirichlet = [2.0, 1.5, 1.0];
        let compatible = MixtureFitOptions {
            likelihood_offset: 0.05,
            ..Default::default()
        };
        let before =
            fit_mixture_proportions(matrix, Some(&observations), &dirichlet, None, compatible)
                .unwrap();
        let after = fit_mixture_proportions(
            matrix,
            Some(&observations),
            &dirichlet,
            None,
            MixtureFitOptions {
                precision: Precision::Converged,
                ..compatible
            },
        )
        .unwrap();
        let expected = (1.0 + 2.0 * 0.05) * 3.0 / 6.5 - 0.05;
        let direct_residual =
            |weights: &[f64]| (3.0 / (weights[0] + 0.05) - 3.5 / (weights[1] + 0.05)).abs() / 6.5;
        let before_residual = direct_residual(&before.weights);
        println!(
            "offset boundary weights: Compatible {:.17e}, Converged {:.17e}, oracle {:.17e}; KKT {:.17e} -> {:.17e}",
            before.weights[0], after.weights[0], expected, before_residual, after.dual_residual
        );
        assert!(before_residual > TOLERANCE);
        assert!(after.converged && after.dual_residual <= TOLERANCE);
        assert!((after.dual_residual - direct_residual(&after.weights)).abs() <= 5e-16);
        assert!((after.weights[0] - expected).abs() <= 2e-13);
        assert_eq!(after.weights[2], 0.0);
    }

    #[test]
    fn polishes_a_weighted_em_interior_solution() {
        let log_likelihoods = [0.8_f64.ln(), 0.2_f64.ln(), 0.2_f64.ln(), 0.8_f64.ln()];
        let matrix = MatrixView::new(2, 2, &log_likelihoods, MatrixOrder::RowMajor).unwrap();
        let fit = fit_mixture_proportions(
            matrix,
            Some(&[6.0, 4.0]),
            &[1.0; 2],
            None,
            MixtureFitOptions {
                precision: Precision::Converged,
                optimizer: MixtureOptimizer::WeightedEm(Default::default()),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(fit.converged && fit.dual_residual <= TOLERANCE);
        assert!((fit.weights[0] - 2.0 / 3.0).abs() <= 2e-13);
    }

    #[test]
    fn transfers_mass_on_a_face_with_identical_columns() {
        let problem = Problem {
            likelihoods: vec![1.0, 1.0, 0.2, 0.2, 0.2, 1.0],
            row_maxima: vec![0.0; 2],
            observation_weights: vec![6.0, 4.0],
            prior_counts: vec![0.0; 3],
            mass: 10.0,
            components: 3,
            offset: 0.0,
            low_rank: false,
        };
        let fit = problem.polish_simplex(vec![0.15, 0.15, 0.70], 30).unwrap();
        assert!(fit.residual <= TOLERANCE);
        assert!((fit.weights[0] + fit.weights[1] - 0.65).abs() <= 2e-13);
        assert!((fit.weights[2] - 0.35).abs() <= 2e-13);
    }
}
