//! Shared component-family dispatch for standalone prior fitting and summaries.
use super::{
    NormalMixture, NormalMixturePosterior, TruncatedNormalMixture, TruncatedNormalMixturePosterior,
    UniformMixture, UniformMixturePosterior,
};
use crate::{Error, Precision};

/// Fixed-mixture families with a normal observation likelihood by default.
/// Uniform components may explicitly select a Student-t likelihood.
#[derive(Clone, Debug)]
pub enum FixedMixture {
    /// Normal components.
    Normal(NormalMixture),
    /// Uniform components.
    Uniform(UniformMixture),
    /// Truncated-normal components.
    TruncatedNormal(TruncatedNormalMixture),
}
/// A conditioned fixed mixture, retaining its component-specific tail semantics.
#[derive(Clone, Debug)]
pub enum FixedMixturePosterior {
    /// Posterior of a normal mixture.
    Normal(NormalMixturePosterior),
    /// Posterior of a uniform mixture.
    Uniform(UniformMixturePosterior),
    /// Posterior of a truncated-normal mixture.
    TruncatedNormal(TruncatedNormalMixturePosterior),
}
impl FixedMixture {
    pub(super) fn with_precision(self, precision: Precision) -> Self {
        match self {
            Self::Normal(_) => self,
            Self::Uniform(prior) => Self::Uniform(prior.with_precision(precision)),
            Self::TruncatedNormal(prior) => Self::TruncatedNormal(prior.with_precision(precision)),
        }
    }

    pub(super) fn orient_for(
        mut self,
        x: &[f64],
        se: &[f64],
        rows: impl Iterator<Item = usize> + Clone,
    ) -> Result<Self, Error> {
        if let Self::Uniform(p) = &mut self {
            p.orient_for(x, se, rows)?;
        }
        Ok(self)
    }

    /// Component log convolution densities in input component order.
    pub fn log_likelihoods(&self, estimate: f64, standard_error: f64) -> Result<Vec<f64>, Error> {
        match self {
            Self::Normal(p) => p.log_likelihoods(estimate, standard_error),
            Self::Uniform(p) => p.log_likelihoods(estimate, standard_error),
            Self::TruncatedNormal(p) => p.log_likelihoods(estimate, standard_error),
        }
    }
    pub(super) fn log_likelihoods_at(
        &self,
        x: f64,
        s: f64,
        row: usize,
        n: usize,
    ) -> Result<Vec<f64>, Error> {
        if let Self::Uniform(p) = self {
            p.log_likelihoods_at(x, s, row, n)
        } else {
            self.log_likelihoods(x, s)
        }
    }
    /// Condition on the same finite observation through every interface.
    pub fn posterior(
        &self,
        estimate: f64,
        standard_error: f64,
    ) -> Result<FixedMixturePosterior, Error> {
        Ok(match self {
            Self::Normal(p) => {
                FixedMixturePosterior::Normal(p.posterior(estimate, standard_error)?)
            }
            Self::Uniform(p) => {
                FixedMixturePosterior::Uniform(p.posterior(estimate, standard_error)?)
            }
            Self::TruncatedNormal(p) => {
                FixedMixturePosterior::TruncatedNormal(p.posterior(estimate, standard_error)?)
            }
        })
    }
    pub(super) fn posterior_at(
        &self,
        estimate: f64,
        standard_error: f64,
        row: usize,
        observations: usize,
    ) -> Result<FixedMixturePosterior, Error> {
        if let Self::Uniform(p) = self {
            return Ok(FixedMixturePosterior::Uniform(p.posterior_at(
                estimate,
                standard_error,
                row,
                observations,
            )?));
        }
        if let Self::TruncatedNormal(p) = self {
            Ok(FixedMixturePosterior::TruncatedNormal(p.posterior_at(
                estimate,
                standard_error,
                row,
                observations,
            )?))
        } else {
            self.posterior(estimate, standard_error)
        }
    }
    pub(super) fn cdf_values_at(
        &self,
        estimate: f64,
        standard_error: f64,
        thresholds: &[f64],
        row: usize,
        observations: usize,
    ) -> Result<Vec<f64>, Error> {
        if let Self::Uniform(p) = self {
            return p.cdf_values_at(estimate, standard_error, thresholds, row, observations);
        }
        let p = self.posterior_at(estimate, standard_error, row, observations)?;
        Ok(thresholds.iter().map(|&c| p.cdf(c)).collect())
    }
    /// Condition a complete observation vector, retaining any family-specific
    /// batch-shape semantics required by the established numerical contract.
    pub fn posteriors(
        &self,
        estimates: &[f64],
        standard_errors: &[f64],
    ) -> Result<Vec<FixedMixturePosterior>, Error> {
        if let Self::TruncatedNormal(p) = self {
            return Ok(p
                .posteriors(estimates, standard_errors)?
                .into_iter()
                .map(FixedMixturePosterior::TruncatedNormal)
                .collect());
        }
        if estimates.len() != standard_errors.len() {
            return Err(crate::errors::invalid_dimensions(
                "posterior standard errors",
                estimates.len(),
                standard_errors.len(),
            ));
        }
        let prepared = if matches!(self,Self::Uniform(p) if p.has_count_likelihood()) {
            Some(
                self.clone()
                    .orient_for(estimates, standard_errors, 0..estimates.len())?,
            )
        } else {
            None
        };
        let prior = prepared.as_ref().unwrap_or(self);
        estimates
            .iter()
            .zip(standard_errors)
            .enumerate()
            .map(|(row, (&x, &s))| prior.posterior_at(x, s, row, estimates.len()))
            .collect()
    }
}
impl FixedMixturePosterior {
    /// Posterior expectation on the observation scale.
    pub fn mean(&self) -> f64 {
        match self {
            Self::Normal(p) => p.mean(),
            Self::Uniform(p) => p.mean(),
            Self::TruncatedNormal(p) => p.mean(),
        }
    }
    /// Posterior standard deviation.
    pub fn standard_deviation(&self) -> f64 {
        match self {
            Self::Normal(p) => p.standard_deviation(),
            Self::Uniform(p) => p.standard_deviation(),
            Self::TruncatedNormal(p) => p.standard_deviation(),
        }
    }
    /// Normalized component probabilities in prior input order.
    pub fn weights(&self) -> &[f64] {
        match self {
            Self::Normal(p) => p.weights(),
            Self::Uniform(p) => p.weights(),
            Self::TruncatedNormal(p) => p.weights(),
        }
    }
    /// Right-continuous posterior CDF.
    pub fn cdf(&self, threshold: f64) -> f64 {
        match self {
            Self::Normal(p) => p.cdf(threshold),
            Self::Uniform(p) => p.cdf(threshold),
            Self::TruncatedNormal(p) => p.cdf(threshold),
        }
    }
}
