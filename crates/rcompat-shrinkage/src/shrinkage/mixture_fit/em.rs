//! Mixture EM and variational-Dirichlet updates with native acceleration.
//! Equations are likelihood responsibilities and the Dirichlet ELBO, not an
//! execution bridge or translation of foreign package source.
use super::{ERROR_SCOPE, MixtureFit, MixtureOptimizer, invalid_mixture_value, squarem};
use crate::Error;
use crate::errors::{CalculationLocation, scoped_invalid_options};
use crate::matrix::{MatrixView, try_alloc_matrix};
use crate::numeric::math::ProfileMath;
use crate::probability::digamma_positive;
use libm::lgamma as ln_gamma;
use std::borrow::Cow;

// Extrapolated coordinates may cross zero before the stabilizing update.
// The source fixed-point map continues digamma across noninteger negatives;
// rejecting those candidates changes sparse variational trajectories.
fn digamma(x: f64) -> f64 {
    if x > 0.0 {
        return digamma_positive(x);
    }
    if !x.is_finite() || x.fract() == 0.0 {
        return f64::NAN;
    }
    let angle = std::f64::consts::PI * x.rem_euclid(1.0);
    digamma_positive(1.0 - x) - std::f64::consts::PI * angle.cos_p() / angle.sin_p()
}
struct Problem<'a> {
    likelihood: Vec<f64>,
    row_maxima: Vec<f64>,
    prior: Vec<f64>,
    weights: &'a [f64],
    k: usize,
    variational: bool,
    compiled: bool,
}
fn normalize(mut v: Vec<f64>) -> Vec<f64> {
    let total = v.iter().sum::<f64>();
    for x in &mut v {
        *x /= total;
    }
    v
}
impl Problem<'_> {
    fn effective(&self, state: &[f64]) -> Vec<f64> {
        if self.variational {
            let total = digamma(state.iter().sum());
            state
                .iter()
                .map(|p| (digamma(*p) - total).exp_p())
                .collect()
        } else if self.compiled {
            state.to_vec()
        } else {
            normalize(state.iter().map(|v| v.max(0.0)).collect())
        }
    }
    fn update(&self, state: &[f64]) -> Result<Vec<f64>, Error> {
        if self.variational && state.iter().any(|v| !v.is_finite()) {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "variational concentrations must be positive finite",
            ));
        }
        let pi = self.effective(state);
        let mut counts = vec![0.0; self.k];
        for (row, &weight) in self.likelihood.chunks_exact(self.k).zip(self.weights) {
            let marginal = row.iter().zip(&pi).map(|(l, p)| l * p).sum::<f64>();
            if !marginal.is_finite() || marginal <= 0.0 {
                return Err(scoped_invalid_options(
                    ERROR_SCOPE,
                    "EM responsibility has no finite positive likelihood",
                ));
            }
            for j in 0..self.k {
                counts[j] += weight * ((row[j] * pi[j]) / marginal);
            }
        }
        for (count, prior) in counts.iter_mut().zip(&self.prior) {
            *count += if self.variational {
                *prior
            } else {
                prior - 1.0
            };
        }
        let next = if self.variational {
            counts
        } else {
            normalize(counts)
        };
        if next.iter().any(|v| !v.is_finite()) {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "EM update returned nonfinite parameters",
            ));
        }
        Ok(next)
    }
    fn log_likelihood(&self, pi: &[f64]) -> f64 {
        self.likelihood
            .chunks_exact(self.k)
            .zip(self.weights)
            .zip(&self.row_maxima)
            .map(|((row, w), max)| {
                if *w == 0.0 {
                    0.0
                } else {
                    w * (max + row.iter().zip(pi).map(|(l, p)| l * p).sum::<f64>().ln_p())
                }
            })
            .sum()
    }
    fn penalty(&self, pi: &[f64]) -> f64 {
        self.prior
            .iter()
            .zip(pi)
            .filter(|(a, _)| **a != 1.0)
            .map(|(a, p)| (a - 1.0) * p.ln_p())
            .sum()
    }
    fn objective(&self, state: &[f64], marginals: &mut [f64]) -> f64 {
        let pi = self.effective(state);
        if !self.variational {
            return -(self
                .likelihood
                .chunks_exact(self.k)
                .zip(self.weights)
                .map(|(row, w)| {
                    if *w == 0.0 {
                        0.0
                    } else {
                        w * row.iter().zip(&pi).map(|(l, p)| l * p).sum::<f64>().ln_p()
                    }
                })
                .sum::<f64>()
                + self.penalty(&pi));
        }
        let mut energy = 0.0;
        let mut entropy = 0.0;
        for (marginal, row) in marginals
            .iter_mut()
            .zip(self.likelihood.chunks_exact(self.k))
        {
            *marginal = row.iter().zip(&pi).map(|(l, p)| l * p).sum::<f64>();
        }
        for (j, &p) in pi.iter().enumerate() {
            for (i, &marginal) in marginals.iter().enumerate() {
                let l = self.likelihood[i * self.k + j];
                let q = l * p / marginal;
                let term = q * (l * p).ln_p();
                if !term.is_nan() {
                    energy += term;
                }
                entropy += q * q.ln_p();
            }
        }
        let sum = state.iter().sum::<f64>();
        let prior_sum = self.prior.iter().sum::<f64>();
        let mut kl = ln_gamma(sum) - ln_gamma(prior_sum);
        kl += state
            .iter()
            .zip(&self.prior)
            .map(|(q, p)| (q - p) * (digamma(*q) - digamma(sum)))
            .sum::<f64>();
        kl += self
            .prior
            .iter()
            .zip(state)
            .map(|(p, q)| ln_gamma(*p) - ln_gamma(*q))
            .sum::<f64>();
        -(energy - kl - entropy)
    }
    fn null_optimal(&self) -> bool {
        if self.variational || self.prior.iter().skip(1).any(|a| *a > 1.0) {
            return false;
        }
        (0..self.k).all(|j| {
            let gradient = self.row_maxima.len() as f64
                - self
                    .likelihood
                    .chunks_exact(self.k)
                    .map(|row| row[j] / row[0])
                    .sum::<f64>()
                + self.prior[0]
                - 1.0;
            gradient.is_nan() || gradient >= 0.0
        })
    }
}
pub(super) fn fit(
    log_likelihoods: MatrixView<'_, f64>,
    weights: Option<&[f64]>,
    prior: &[f64],
    initial: Option<&[f64]>,
    optimizer: MixtureOptimizer,
) -> Result<MixtureFit, Error> {
    let (controls, weighted, variational, compiled) = match optimizer {
        MixtureOptimizer::Em(o) => (o, false, false, false),
        MixtureOptimizer::WeightedEm(o) => (o, true, false, false),
        MixtureOptimizer::VariationalEm(o) => (o, false, true, false),
        MixtureOptimizer::CxxEm(o) => (o, false, false, true),
        _ => {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "EM fitter requires an EM optimizer",
            ));
        }
    };
    controls.validate()?;
    let n = log_likelihoods.n_rows();
    let k = log_likelihoods.n_cols();
    let weights = validate_inputs(n, k, weights, prior, weighted, variational)?;
    let EmLikelihoods {
        mut likelihood,
        row_maxima,
    } = EmLikelihoods::new(log_likelihoods)?;
    let initial = initial_weights(initial, k)?;
    let keep = (0..k)
        .filter(|&j| prior[j] > 1.0 || (0..n).any(|i| likelihood[i * k + j] > 0.0))
        .collect::<Vec<_>>();
    if keep.is_empty() {
        return Err(scoped_invalid_options(
            ERROR_SCOPE,
            "no nonzero likelihood components",
        ));
    }
    if keep.len() != k {
        // The retained columns are in input order. Each destination is at
        // or before its source, so compaction can reuse the likelihood buffer.
        let mut destination = 0;
        for row in 0..n {
            for &column in &keep {
                likelihood[destination] = likelihood[row * k + column];
                destination += 1;
            }
        }
        likelihood.truncate(destination);
    }
    let problem = Problem {
        likelihood,
        row_maxima,
        weights: &weights,
        prior: keep.iter().map(|&j| prior[j]).collect(),
        k: keep.len(),
        variational,
        compiled,
    };
    let start = if variational {
        vec![1.0; keep.len()]
    } else {
        keep.iter().map(|&j| initial[j]).collect()
    };
    let shortcut = keep.len() == 1 || (!weighted && problem.null_optimal());
    let iteration = if shortcut {
        squarem::Iteration {
            state: (0..keep.len())
                .map(|j| if j == 0 { 1.0 } else { 0.0 })
                .collect(),
            converged: true,
            evaluations: 0,
            iterations: 0,
            objective: 0.0,
            residual: 0.0,
        }
    } else {
        let mut marginals = Vec::new();
        if variational {
            marginals = try_alloc_matrix(n, 1, "variational EM marginals")?;
            marginals.resize(n, 0.0);
        }
        squarem::run(
            start,
            controls,
            controls.tolerance.unwrap_or((0.1 / n as f64).min(1e-7)),
            compiled,
            |p| problem.update(p),
            |p| problem.objective(p, &mut marginals),
        )?
    };
    let sum = iteration.state.iter().sum::<f64>();
    let active = normalize(iteration.state.iter().map(|v| v.max(0.0)).collect());
    let mut weights = vec![0.0; k];
    for (&j, &v) in keep.iter().zip(&active) {
        weights[j] = v;
    }
    let posterior_concentrations = if variational && !shortcut {
        let mut concentrations = try_alloc_matrix(k, 1, "variational EM concentrations")?;
        concentrations.resize(k, 0.0);
        for (&j, &v) in keep.iter().zip(&iteration.state) {
            concentrations[j] = v;
        }
        Some(concentrations)
    } else {
        None
    };
    let ll = problem.log_likelihood(&active);
    let pll = ll + problem.penalty(&active);
    if !ll.is_finite() || !pll.is_finite() {
        let (operation, value) = if !ll.is_finite() {
            ("EM fitted log likelihood", ll)
        } else {
            ("EM fitted penalized log likelihood", pll)
        };
        return Err(invalid_mixture_value(
            operation,
            None,
            value,
            "EM fit returned nonfinite likelihood",
        ));
    }
    Ok(MixtureFit {
        weights,
        log_likelihood: ll,
        penalized_log_likelihood: pll,
        converged: iteration.converged,
        dual_residual: iteration.residual,
        optimizer_weight_sum: sum,
        function_evaluations: iteration.evaluations,
        message: if shortcut {
            "gradient check selected first component".into()
        } else if iteration.converged {
            "squared EM converged".into()
        } else {
            "squared EM evaluation budget exhausted".into()
        },
        iterations: (!shortcut).then_some(iteration.iterations),
        posterior_concentrations,
        optimizer_objective: (!shortcut).then_some(iteration.objective),
    })
}

fn validate_inputs<'a>(
    n: usize,
    k: usize,
    weights: Option<&'a [f64]>,
    prior: &[f64],
    weighted: bool,
    variational: bool,
) -> Result<Cow<'a, [f64]>, Error> {
    if let Some(weights) = weights
        && !weighted
    {
        return Err(Error::WeightedEmRequired {
            weights: weights.len(),
        });
    }
    const DIRICHLET: &str = "invalid EM Dirichlet parameters";
    validate_input_length("EM Dirichlet parameters", k, prior.len(), DIRICHLET)?;
    if let Some((component, &value)) = prior
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite() || **value <= 0.0 || (!variational && **value < 1.0))
    {
        return Err(invalid_mixture_value(
            "EM Dirichlet parameter",
            Some(CalculationLocation::Component(component)),
            value,
            DIRICHLET,
        ));
    }
    let weights = if let Some(weights) = weights {
        Cow::Borrowed(weights)
    } else {
        let mut values = try_alloc_matrix(n, 1, "EM observation weights")?;
        values.resize(n, 1.0);
        Cow::Owned(values)
    };
    const WEIGHTS: &str =
        "EM observation weights must be finite nonnegative and row aligned with positive total";
    validate_input_length("EM observation weights", n, weights.len(), WEIGHTS)?;
    if let Some((observation, &value)) = weights
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite() || **value < 0.0)
    {
        return Err(invalid_mixture_value(
            "EM observation weight",
            Some(CalculationLocation::Observation(observation)),
            value,
            WEIGHTS,
        ));
    }
    let weight_sum = weights.iter().sum::<f64>();
    if !weight_sum.is_finite() {
        return Err(invalid_mixture_value(
            "EM observation weight sum",
            None,
            weight_sum,
            WEIGHTS,
        ));
    }
    let total = weight_sum + prior.iter().map(|p| p - 1.0).sum::<f64>();
    if total <= 0.0 {
        return Err(invalid_mixture_value(
            "EM effective weight total",
            None,
            total,
            WEIGHTS,
        ));
    }
    Ok(weights)
}

struct EmLikelihoods {
    likelihood: Vec<f64>,
    row_maxima: Vec<f64>,
}

impl EmLikelihoods {
    fn new(log_likelihoods: MatrixView<'_, f64>) -> Result<Self, Error> {
        let n = log_likelihoods.n_rows();
        let k = log_likelihoods.n_cols();
        let mut likelihood = try_alloc_matrix(n, k, "EM likelihood matrix")?;
        let mut row_maxima = try_alloc_matrix(n, 1, "EM likelihood row maxima")?;
        for i in 0..n {
            let start = likelihood.len();
            likelihood.extend((0..k).map(|j| *log_likelihoods.at(i, j)));
            let row = &mut likelihood[start..];
            if let Some((component, &value)) = row
                .iter()
                .enumerate()
                .find(|(_, value)| value.is_nan() || **value == f64::INFINITY)
            {
                return Err(invalid_mixture_value(
                    "EM log likelihood",
                    Some(CalculationLocation::MixtureLikelihood {
                        observation: i,
                        component,
                    }),
                    value,
                    "EM log likelihoods must be finite or negative infinity",
                ));
            }
            let max = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if !max.is_finite() {
                return Err(invalid_mixture_value(
                    "maximum EM row log likelihood",
                    Some(CalculationLocation::Observation(i)),
                    max,
                    "EM row has no finite likelihood",
                ));
            }
            row_maxima.push(max);
            for value in row {
                *value = (*value - max).exp_p();
            }
        }
        Ok(Self {
            likelihood,
            row_maxima,
        })
    }
}

fn initial_weights(initial: Option<&[f64]>, k: usize) -> Result<Vec<f64>, Error> {
    let mut initial = initial
        .map(<[f64]>::to_vec)
        .unwrap_or_else(|| vec![1.0 / k as f64; k]);
    const INITIAL: &str = "invalid initial EM weights";
    validate_input_length("initial EM weights", k, initial.len(), INITIAL)?;
    if let Some((component, &value)) = initial
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite() || **value < 0.0)
    {
        return Err(invalid_mixture_value(
            "initial EM weight",
            Some(CalculationLocation::Component(component)),
            value,
            INITIAL,
        ));
    }
    if !initial.iter().any(|v| *v > 0.0) {
        let maximum = initial.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        return Err(invalid_mixture_value(
            "maximum initial EM weight",
            None,
            maximum,
            INITIAL,
        ));
    }
    if initial.contains(&0.0) {
        for v in &mut initial {
            *v = v.max(1e-6);
        }
        initial = normalize(initial);
    }
    Ok(initial)
}

fn validate_input_length(
    input: &'static str,
    expected: usize,
    actual: usize,
    reason: &'static str,
) -> Result<(), Error> {
    if actual != expected {
        return Err(Error::MixtureInputLengthMismatch {
            input,
            expected,
            actual,
            reason,
        });
    }
    Ok(())
}
