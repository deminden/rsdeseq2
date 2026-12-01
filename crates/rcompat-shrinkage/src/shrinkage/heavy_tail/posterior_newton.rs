use super::{negative_binomial::Row, try_dense_matrix};
use crate::{Error, numeric::math::ProfileMath};
use rcompat_lbfgsb::OptimResult;
use rcompat_numeric::math::dense::{Cholesky, DenseMatrix};

struct Derivatives {
    value: f64,
    gradient: Vec<f64>,
    rounding: Vec<f64>,
    hessian: DenseMatrix,
}

impl Row<'_> {
    pub(super) fn polish_posterior_candidates(
        &self,
        fit: OptimResult,
        alternate: Option<OptimResult>,
        bounds: (f64, f64),
    ) -> Result<OptimResult, Error> {
        let mut best = self.polish_posterior(fit, bounds)?;
        if let Some(alternate) = alternate {
            let candidate = self.polish_posterior(alternate, bounds)?;
            best = better_fit(best, candidate);
        }
        let prior_center = best
            .par
            .iter()
            .enumerate()
            .any(|(j, &b)| b.abs() > self.prior.scale && !self.prior.nuisance.contains(&j));
        if prior_center {
            let mut start = best.clone();
            start.counts = Default::default();
            for (j, b) in start.par.iter_mut().enumerate() {
                if !self.prior.nuisance.contains(&j) {
                    *b = 0.0;
                }
            }
            let candidate = self.polish_posterior(start, bounds)?;
            best = better_fit(best, candidate);
        }
        Ok(best)
    }

    pub(super) fn posterior_hessian(&self, beta: &[f64]) -> Result<DenseMatrix, Error> {
        Ok(self.posterior_derivatives(beta)?.hessian)
    }

    fn posterior_derivatives(&self, beta: &[f64]) -> Result<Derivatives, Error> {
        let p = beta.len();
        let mut value = 0.0;
        let mut gradient = vec![0.0; p];
        let mut corrections = vec![0.0; p];
        let mut rounding = vec![0.0; p];
        let mut hessian = try_dense_matrix(p, p, "analytic posterior Hessian", |_, _| 0.0)?;
        for (j, &coefficient) in beta.iter().enumerate() {
            let (loss, score, curvature) = if self.prior.nuisance.contains(&j) {
                let sd = self.prior.nuisance_scale;
                let ratio = coefficient / sd;
                (0.5 * ratio * ratio, ratio / sd, (1.0 / sd) / sd)
            } else {
                cauchy_derivatives(coefficient, self.prior.scale)
            };
            value += loss;
            gradient[j] = score;
            rounding[j] = score.abs();
            hessian[(j, j)] = curvature;
        }
        let log_size = self.size.ln_p();
        for (i, &y) in self.counts.iter().enumerate() {
            let weight = self.weights[i];
            if weight == 0.0 {
                continue;
            }
            let linear = beta
                .iter()
                .enumerate()
                .map(|(j, b)| self.design.at(i, j) * b)
                .sum::<f64>();
            let centered = linear + self.offsets[i] - log_size;
            let e = (-centered.abs()).exp_p();
            let soft = e.ln_1p_p();
            let major = 1.0 / (1.0 + e);
            let minor = e / (1.0 + e);
            let (p, q, loss) = if centered >= 0.0 {
                (major, minor, self.size * (centered + soft) + y * soft)
            } else {
                (minor, major, self.size * soft + y * (soft - centered))
            };
            value += weight * loss;
            let count_score = y * q;
            let score = weight * self.size.mul_add(p, -count_score);
            let score_magnitude = weight * (self.size * p + count_score);
            let pq = p * q;
            let curvature = weight * self.size.mul_add(pq, y * pq);
            for j in 0..beta.len() {
                let xj = *self.design.at(i, j);
                let term = xj * score - corrections[j];
                let next = gradient[j] + term;
                corrections[j] = (next - gradient[j]) - term;
                gradient[j] = next;
                rounding[j] += xj.abs() * score_magnitude;
                for k in 0..=j {
                    hessian[(j, k)] += xj * curvature * self.design.at(i, k);
                }
            }
        }
        for j in 0..p {
            rounding[j] *= 8.0 * f64::EPSILON;
            for k in 0..j {
                hessian[(k, j)] = hessian[(j, k)];
            }
        }
        Ok(Derivatives {
            value,
            gradient,
            rounding,
            hessian,
        })
    }

    fn polish_posterior(
        &self,
        mut fit: OptimResult,
        bounds: (f64, f64),
    ) -> Result<OptimResult, Error> {
        if self.weights.iter().all(|&weight| weight == 0.0) {
            fit.par.fill(0.0_f64.clamp(bounds.0, bounds.1));
        }
        for coefficient in &mut fit.par {
            *coefficient = coefficient.clamp(bounds.0, bounds.1);
        }
        let mut derivatives = self.posterior_derivatives(&fit.par)?;
        let mut evaluations = 1;
        let mut stationary = false;
        for _ in 0..32 {
            let free = derivatives.free_coordinates(&fit.par, bounds);
            if free
                .iter()
                .all(|&j| derivatives.gradient[j].abs() <= derivatives.rounding[j])
            {
                stationary = true;
                break;
            }
            let Some(direction) = derivatives.newton_direction(&free)? else {
                break;
            };
            let previous_score = derivatives.projected_score(&fit.par, bounds);
            let mut step = 1.0;
            let mut next = None;
            for _ in 0..32 {
                let mut candidate = fit.par.clone();
                for (&j, &delta) in free.iter().zip(&direction) {
                    candidate[j] = delta.mul_add(step, candidate[j]).clamp(bounds.0, bounds.1);
                }
                if candidate == fit.par {
                    stationary = true;
                    break;
                }
                let trial = self.posterior_derivatives(&candidate)?;
                evaluations += 1;
                let trial_score = trial.projected_score(&candidate, bounds);
                let noise = 8.0 * f64::EPSILON * derivatives.value.abs();
                if trial.value < derivatives.value
                    || (trial.value <= derivatives.value + noise && trial_score < previous_score)
                {
                    next = Some((candidate, trial));
                    break;
                }
                step *= 0.5;
            }
            let Some((candidate, trial)) = next else {
                break;
            };
            fit.par = candidate;
            derivatives = trial;
        }
        fit.value = derivatives.value;
        fit.counts.function += evaluations;
        fit.counts.gradient += evaluations;
        fit.convergence = if stationary { 0 } else { 1 };
        fit.message = if stationary {
            "Posterior Newton convergence reached"
        } else {
            "Posterior Newton convergence was not reached"
        }
        .into();
        Ok(fit)
    }
}

fn better_fit(mut first: OptimResult, mut second: OptimResult) -> OptimResult {
    if second.convergence < first.convergence
        || (second.convergence == first.convergence && second.value < first.value)
    {
        std::mem::swap(&mut first, &mut second);
    }
    first.counts.function += second.counts.function;
    first.counts.gradient += second.counts.gradient;
    first
}

fn cauchy_derivatives(beta: f64, scale: f64) -> (f64, f64, f64) {
    let magnitude = beta.abs().max(scale);
    let b = beta / magnitude;
    let s = scale / magnitude;
    let denominator = b * b + s * s;
    let loss = if beta.abs() <= scale {
        (b * b).ln_1p_p()
    } else {
        2.0 * (magnitude.ln_p() - scale.ln_p()) + (s * s).ln_1p_p()
    };
    let gradient = ((2.0 * b) / denominator) / magnitude;
    let curvature = ((2.0 * (s * s - b * b) / (denominator * denominator)) / magnitude) / magnitude;
    (loss, gradient, curvature)
}

impl Derivatives {
    fn free_coordinates(&self, beta: &[f64], (lower, upper): (f64, f64)) -> Vec<usize> {
        beta.iter()
            .zip(&self.gradient)
            .enumerate()
            .filter_map(|(j, (&value, &gradient))| {
                let fixed =
                    (value <= lower && gradient >= 0.0) || (value >= upper && gradient <= 0.0);
                (!fixed).then_some(j)
            })
            .collect()
    }

    fn projected_score(&self, beta: &[f64], bounds: (f64, f64)) -> f64 {
        self.free_coordinates(beta, bounds)
            .iter()
            .map(|&j| self.gradient[j].abs())
            .fold(0.0, f64::max)
    }

    fn newton_direction(&self, free: &[usize]) -> Result<Option<Vec<f64>>, Error> {
        let scale = free
            .iter()
            .map(|&j| self.hessian[(j, j)].abs())
            .fold(f64::MIN_POSITIVE, f64::max);
        let mut damping = 0.0;
        for _ in 0..12 {
            let matrix =
                try_dense_matrix(free.len(), free.len(), "posterior Newton system", |i, j| {
                    self.hessian[(free[i], free[j])] + if i == j { damping } else { 0.0 }
                })?;
            if let Some(factor) = Cholesky::new(matrix) {
                let mut step = free.iter().map(|&j| -self.gradient[j]).collect::<Vec<_>>();
                factor.solve_in_place(&mut step);
                if step.iter().all(|v| v.is_finite())
                    && free
                        .iter()
                        .zip(&step)
                        .map(|(&j, s)| self.gradient[j] * s)
                        .sum::<f64>()
                        < 0.0
                {
                    return Ok(Some(step));
                }
            }
            damping = if damping == 0.0 {
                scale * 1e-6
            } else {
                damping * 8.0
            };
        }
        Ok(None)
    }
}
