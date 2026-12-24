//! DESeq2-parameterized negative-binomial likelihoods.

use crate::errors::{DeseqError, NegativeBinomialStage, invalid_dimensions, validate_matrix_shape};
use crate::matrix::{CountMatrix, RowMajorMatrix};
use crate::numeric::checked;
use crate::numeric::gamma_difference::ln_gamma_diff;
use crate::numeric::math::ProfileMath;
use crate::numeric::special::ln_gamma;
use crate::options::Precision;
use crate::parallel::try_map_rows;
use std::sync::OnceLock;

/// Negative-binomial log PMF using DESeq2's `mu` and dispersion parameterization.
///
/// This matches R's `dnbinom(x, mu = mu, size = 1 / dispersion, log = TRUE)`.
pub fn nbinom_log_pmf(count: u32, mu: f64, dispersion: f64) -> Result<f64, DeseqError> {
    validate_mu(mu, None, 0)?;
    validate_dispersion(dispersion, None, Some(0))?;
    let term = nbinom_log_pmf_unchecked(count, mu, dispersion);
    validate_log_pmf_term(term, None, 0)?;
    Ok(term)
}

/// Row log likelihood for one gene.
pub fn nbinom_log_likelihood(
    counts: &[u32],
    mu: &[f64],
    dispersion: f64,
) -> Result<f64, DeseqError> {
    nbinom_log_likelihood_weighted(counts, mu, dispersion, None)
}

/// Weighted row log likelihood for one gene.
pub fn nbinom_log_likelihood_weighted(
    counts: &[u32],
    mu: &[f64],
    dispersion: f64,
    weights: Option<&[f64]>,
) -> Result<f64, DeseqError> {
    nbinom_log_likelihood_with_cached_gamma(counts, mu, dispersion, weights, None, None)
}

/// Invariant NB terms for repeated fitted means at fixed counts/dispersion.
/// All likelihood validation and the sample reduction retain the public path.
pub(crate) struct FixedDispersionLikelihood<'a> {
    counts: &'a [u32],
    dispersion: f64,
    gene: usize,
    size: f64,
    gamma_terms: &'a [f64],
}

impl<'a> FixedDispersionLikelihood<'a> {
    pub(crate) fn new(
        counts: &'a [u32],
        dispersion: f64,
        gene: usize,
        gamma_terms: &'a mut Vec<f64>,
        precision: Precision,
    ) -> Self {
        let size = dispersion.recip();
        let gamma_size = ln_gamma(size);
        gamma_terms.clear();
        if precision == Precision::Converged {
            gamma_terms.extend(
                counts
                    .iter()
                    .map(|&count| ln_gamma_diff(size, count) - ln_factorial(count)),
            );
        } else {
            // Low counts repeat within a gene; NaN marks one not seen yet.
            let mut repeated = [f64::NAN; 64];
            repeated[0] = gamma_size;
            gamma_terms.extend(counts.iter().map(|&count| {
                let calculate = || ln_gamma(f64::from(count) + size);
                let gamma_y_size = match repeated.get_mut(count as usize) {
                    Some(value) => {
                        if value.is_nan() {
                            *value = calculate();
                        }
                        *value
                    }
                    None => calculate(),
                };
                // Preserve both subtractions before the mean-dependent terms.
                gamma_y_size - gamma_size - ln_factorial(count)
            }));
        }
        Self {
            counts,
            dispersion,
            gene,
            size,
            gamma_terms,
        }
    }

    pub(crate) fn log_likelihood(
        &self,
        mu: &[f64],
        weights: Option<&[f64]>,
    ) -> Result<f64, DeseqError> {
        if let Some(value) = self.portable_log_likelihood(mu, weights) {
            return Ok(value);
        }
        nbinom_log_likelihood_with_cached_gamma(
            self.counts,
            mu,
            self.dispersion,
            weights,
            Some(self.gene),
            Some((self.gamma_terms, self.size)),
        )
    }
}

impl FixedDispersionLikelihood<'_> {
    /// The same terms in the same order, without looking for the first failing
    /// sample. `None` leaves the calculation to the checked path.
    fn portable_log_likelihood(&self, mu: &[f64], weights: Option<&[f64]>) -> Option<f64> {
        if crate::numeric_profile().uses_host_libm()
            || mu.len() != self.counts.len()
            || !likelihood_is_finite(mu, self.dispersion, weights)
        {
            return None;
        }
        let term = |((&gamma, &count), &mu): ((&f64, &u32), &f64)| {
            let mu_dispersion = mu * self.dispersion;
            let count_term = if count == 0 {
                0.0
            } else {
                -f64::from(count) * libm::log1p(mu_dispersion.recip())
            };
            gamma - self.size * libm::log1p(mu_dispersion) + count_term
        };
        let terms = self.gamma_terms.iter().zip(self.counts).zip(mu).map(term);
        Some(match weights {
            Some(weights) if weights.len() == mu.len() => terms
                .zip(weights)
                .fold(0.0, |sum, (term, weight)| sum + weight * term),
            Some(_) => return None,
            None => terms.fold(0.0, |sum, term| sum + term),
        })
    }
}

fn nbinom_log_likelihood_with_cached_gamma(
    counts: &[u32],
    mu: &[f64],
    dispersion: f64,
    weights: Option<&[f64]>,
    gene: Option<usize>,
    cached_gamma: Option<(&[f64], f64)>,
) -> Result<f64, DeseqError> {
    if counts.len() != mu.len() {
        return Err(invalid_dimensions(
            "NB likelihood mu",
            counts.len(),
            mu.len(),
        ));
    }
    if let Some(weights) = weights
        && weights.len() != counts.len()
    {
        return Err(invalid_dimensions(
            "NB likelihood weights",
            counts.len(),
            weights.len(),
        ));
    }
    validate_dispersion(dispersion, gene, None)?;
    let size = dispersion.recip();
    let gamma_size = cached_gamma.is_none().then(|| ln_gamma(size));
    let mut log_like = 0.0;
    for (idx, (count, mu)) in counts.iter().copied().zip(mu.iter().copied()).enumerate() {
        validate_mu(mu, gene, idx)?;
        let term = match cached_gamma {
            Some((gamma_terms, size)) => {
                let mu_dispersion = mu * dispersion;
                gamma_terms[idx] - size * log1p_mu_dispersion(mu, dispersion, mu_dispersion)
                    + count_log_term(f64::from(count), mu_dispersion)
            }
            None => {
                let y = f64::from(count);
                let mu_dispersion = mu * dispersion;
                let gamma_size = gamma_size.unwrap_or_else(|| ln_gamma(size));
                let gamma_y_size = if count == 0 {
                    gamma_size
                } else {
                    ln_gamma(y + size)
                };
                gamma_y_size
                    - gamma_size
                    - ln_factorial(count)
                    - size * log1p_mu_dispersion(mu, dispersion, mu_dispersion)
                    + count_log_term(y, mu_dispersion)
            }
        };
        validate_log_pmf_term(term, gene, idx)?;
        let weighted_term = match weights {
            Some(weights) => {
                let weight = weights[idx];
                validate_weight(weight, gene, idx)?;
                checked::try_mul(weight, term).map_err(|failure| {
                    invalid_value(
                        NegativeBinomialStage::WeightedTerm,
                        gene,
                        Some(idx),
                        failure.value,
                    )
                })?
            }
            None => term,
        };
        log_like = checked::try_add(log_like, weighted_term).map_err(|failure| {
            invalid_value(
                NegativeBinomialStage::RowSum,
                gene,
                Some(idx),
                failure.value,
            )
        })?;
    }
    Ok(log_like)
}

/// DESeq2-style `-2 * logLik` for one gene.
pub fn nbinom_negative_twice_log_likelihood(
    counts: &[u32],
    mu: &[f64],
    dispersion: f64,
) -> Result<f64, DeseqError> {
    negative_twice_log_likelihood_from_log_like(nbinom_log_likelihood(counts, mu, dispersion)?)
}

/// Row-wise log likelihoods for a count matrix.
///
/// This mirrors DESeq2's `nbinomLogLike`: each row is summed over samples using
/// `dnbinom(..., mu=mu, size=1/disp, log=TRUE)`.
pub fn nbinom_log_likelihood_matrix(
    counts: &CountMatrix,
    mu: &RowMajorMatrix<f64>,
    dispersions: &[f64],
    weights: Option<&RowMajorMatrix<f64>>,
) -> Result<Vec<f64>, DeseqError> {
    validate_matrix_shape(
        "NB likelihood mu matrix",
        (counts.n_genes(), counts.n_samples()),
        (mu.n_rows(), mu.n_cols()),
    )?;
    if dispersions.len() != counts.n_genes() {
        return Err(invalid_dimensions(
            "NB likelihood dispersions",
            counts.n_genes(),
            dispersions.len(),
        ));
    }
    if let Some(weights) = weights {
        validate_matrix_shape(
            "NB likelihood weights matrix",
            (counts.n_genes(), counts.n_samples()),
            (weights.n_rows(), weights.n_cols()),
        )?;
    }

    log_likelihood_rows(counts, mu, dispersions, weights, counts.n_genes(), |gene| {
        gene
    })
}

/// Log likelihoods of already aligned inputs in fit order: row `gene` of `mu`
/// holds the means of row `source(gene)` of the other inputs.
pub(crate) fn log_likelihood_rows(
    counts: &CountMatrix,
    mu: &RowMajorMatrix<f64>,
    dispersions: &[f64],
    weights: Option<&RowMajorMatrix<f64>>,
    genes: usize,
    source: impl Fn(usize) -> usize + Sync,
) -> Result<Vec<f64>, DeseqError> {
    try_map_rows(genes, |gene| {
        row_log_likelihood(gene, source(gene), counts, mu, dispersions, weights)
    })
}

/// [`log_likelihood_rows`] for the rows whose likelihood is not `known` yet.
pub(crate) fn complete_log_likelihood_rows(
    known: &[Option<f64>],
    counts: &CountMatrix,
    mu: &RowMajorMatrix<f64>,
    dispersions: &[f64],
    weights: Option<&RowMajorMatrix<f64>>,
    source: impl Fn(usize) -> usize + Sync,
) -> Result<Vec<f64>, DeseqError> {
    try_map_rows(known.len(), |gene| match known[gene] {
        Some(value) => Ok(value),
        None => row_log_likelihood(gene, source(gene), counts, mu, dispersions, weights),
    })
}

fn row_log_likelihood(
    gene: usize,
    source_gene: usize,
    counts: &CountMatrix,
    mu: &RowMajorMatrix<f64>,
    dispersions: &[f64],
    weights: Option<&RowMajorMatrix<f64>>,
) -> Result<f64, DeseqError> {
    nbinom_log_likelihood_with_cached_gamma(
        counts.row(source_gene)?,
        mu.row(gene)?,
        dispersions[source_gene],
        weights.map(|matrix| matrix.row(source_gene)).transpose()?,
        Some(gene),
        None,
    )
}

/// The error [`log_likelihood_rows`] would report, without computing the
/// likelihoods of ordinary rows.
pub(crate) fn check_log_likelihood_rows(
    counts: &CountMatrix,
    mu: &RowMajorMatrix<f64>,
    dispersions: &[f64],
    weights: Option<&RowMajorMatrix<f64>>,
    genes: usize,
    source: impl Fn(usize) -> usize + Sync,
) -> Result<(), DeseqError> {
    try_map_rows(genes, |gene| {
        let source_gene = source(gene);
        let (mu, dispersion) = (mu.row(gene)?, dispersions[source_gene]);
        let weights = weights.map(|matrix| matrix.row(source_gene)).transpose()?;
        if likelihood_is_finite(mu, dispersion, weights) {
            return Ok(());
        }
        let counts = counts.row(source_gene)?;
        nbinom_log_likelihood_with_cached_gamma(counts, mu, dispersion, weights, Some(gene), None)
            .map(|_| ())
    })
    .map(|_: Vec<()>| ())
}

/// Whether every term and the sum are certain to be finite.
///
/// With means and dispersion between 1e-100 and 1e100, the size is in the same
/// range and `mu * dispersion` and its reciprocal are at most 1e200. The
/// logarithms are then below 461, the gamma terms below 1e103 and a term below
/// 1e104. Weights up to 1e100 and any number of samples leave the sum far below
/// the largest double.
fn likelihood_is_finite(mu: &[f64], dispersion: f64, weights: Option<&[f64]>) -> bool {
    const RANGE: std::ops::RangeInclusive<f64> = 1e-100..=1e100;
    RANGE.contains(&dispersion)
        && mu
            .iter()
            .fold(true, |inside, mu| inside & RANGE.contains(mu))
        && weights.is_none_or(|weights| weights.iter().all(|w| (0.0..=1e100).contains(w)))
}

/// `ln_gamma(count + 1)`, from a table for counts below 4096.
fn ln_factorial(count: u32) -> f64 {
    // The profile of the elementary functions can change between analyses.
    static TABLES: [OnceLock<Vec<f64>>; 2] = [const { OnceLock::new() }; 2];
    let calculate = |count: u32| ln_gamma(f64::from(count) + 1.0);
    let table = &TABLES[usize::from(crate::numeric_profile().uses_host_libm())];
    table
        .get_or_init(|| (0..4096).map(calculate).collect())
        .get(count as usize)
        .copied()
        .unwrap_or_else(|| calculate(count))
}

fn nbinom_log_pmf_unchecked(count: u32, mu: f64, dispersion: f64) -> f64 {
    let y = f64::from(count);
    let size = dispersion.recip();
    let mu_dispersion = mu * dispersion;
    ln_gamma(y + size)
        - ln_gamma(size)
        - ln_gamma(y + 1.0)
        - size * log1p_mu_dispersion(mu, dispersion, mu_dispersion)
        + count_log_term(y, mu_dispersion)
}

fn count_log_term(y: f64, mu_dispersion: f64) -> f64 {
    if y == 0.0 || (mu_dispersion.is_infinite() && mu_dispersion.is_sign_positive()) {
        0.0
    } else {
        -y * mu_dispersion.recip().ln_1p_p()
    }
}

fn log1p_mu_dispersion(mu: f64, dispersion: f64, mu_dispersion: f64) -> f64 {
    if mu_dispersion.is_finite() {
        mu_dispersion.ln_1p_p()
    } else {
        mu.ln_p() + dispersion.ln_p()
    }
}

fn invalid_value(
    stage: NegativeBinomialStage,
    gene: Option<usize>,
    sample: Option<usize>,
    value: f64,
) -> DeseqError {
    DeseqError::InvalidNegativeBinomialValue {
        stage,
        gene,
        sample,
        value,
    }
}

fn validate_mu(mu: f64, gene: Option<usize>, sample: usize) -> Result<(), DeseqError> {
    if !mu.is_finite() || mu <= 0.0 {
        return Err(invalid_value(
            NegativeBinomialStage::Mean,
            gene,
            Some(sample),
            mu,
        ));
    }
    Ok(())
}

fn validate_dispersion(
    dispersion: f64,
    gene: Option<usize>,
    sample: Option<usize>,
) -> Result<(), DeseqError> {
    if !dispersion.is_finite() || dispersion <= 0.0 {
        return Err(invalid_value(
            NegativeBinomialStage::Dispersion,
            gene,
            sample,
            dispersion,
        ));
    }
    Ok(())
}

fn validate_weight(weight: f64, gene: Option<usize>, sample: usize) -> Result<(), DeseqError> {
    if !weight.is_finite() || weight < 0.0 {
        return Err(invalid_value(
            NegativeBinomialStage::Weight,
            gene,
            Some(sample),
            weight,
        ));
    }
    Ok(())
}

fn validate_log_pmf_term(term: f64, gene: Option<usize>, sample: usize) -> Result<(), DeseqError> {
    if !term.is_finite() {
        return Err(invalid_value(
            NegativeBinomialStage::LogPmf,
            gene,
            Some(sample),
            term,
        ));
    }
    Ok(())
}

fn negative_twice_log_likelihood_from_log_like(log_like: f64) -> Result<f64, DeseqError> {
    checked::try_mul(-2.0, log_like).map_err(|failure| {
        invalid_value(NegativeBinomialStage::Deviance, None, None, failure.value)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tabulated_factorials_equal_their_gamma_function() {
        for count in [0, 1, 2, 63, 4095, 4096, 1_000_000, u32::MAX] {
            let expected = ln_gamma(f64::from(count) + 1.0);
            assert_eq!(ln_factorial(count).to_bits(), expected.to_bits());
        }
    }

    #[test]
    fn cached_gamma_terms_give_the_same_likelihood() {
        let counts = [0, 3, 63, 64, 3, 5000, 0, 63];
        let mu = [0.5, 2.0, 60.0, 70.0, 1.0, 4000.0, 9.0, 1e3];
        for dispersion in [1e-8, 0.2, 7.0] {
            let mut terms = Vec::new();
            let cached = FixedDispersionLikelihood::new(
                &counts,
                dispersion,
                0,
                &mut terms,
                Precision::Compatible,
            );
            assert_eq!(
                cached.log_likelihood(&mu, None).unwrap().to_bits(),
                nbinom_log_likelihood(&counts, &mu, dispersion)
                    .unwrap()
                    .to_bits()
            );
        }
    }

    #[test]
    fn unchecked_rows_have_finite_likelihoods() {
        let counts = CountMatrix::from_row_major_u32(1, 3, vec![0, 7, u32::MAX]).unwrap();
        let weights = RowMajorMatrix::from_row_major(1, 3, vec![0.0, 1e100, 1e100]).unwrap();
        for mean in [1e-100, 1.0, 1e100] {
            let mu = RowMajorMatrix::from_row_major(1, 3, vec![mean, 1.0, mean]).unwrap();
            for dispersion in [1e-100, 0.1, 1e100] {
                for weights in [None, Some(&weights)] {
                    let row = weights.map(|w| w.as_slice());
                    assert!(likelihood_is_finite(mu.as_slice(), dispersion, row));
                    let value =
                        nbinom_log_likelihood_matrix(&counts, &mu, &[dispersion], weights).unwrap();
                    assert!(value[0].is_finite());
                }
            }
        }
    }

    #[test]
    fn checking_reports_the_error_of_the_likelihood() {
        let counts = CountMatrix::from_row_major_u32(2, 2, vec![1, 2, 3, 4]).unwrap();
        for bad in [0.0, f64::NAN, f64::INFINITY] {
            let mu = RowMajorMatrix::from_row_major(2, 2, vec![1.0, 2.0, 3.0, bad]).unwrap();
            let expected = log_likelihood_rows(&counts, &mu, &[0.1; 2], None, 2, |g| g);
            let actual = check_log_likelihood_rows(&counts, &mu, &[0.1; 2], None, 2, |g| g);
            assert_eq!(
                actual.unwrap_err().to_string(),
                expected.unwrap_err().to_string()
            );
        }
        let mu = RowMajorMatrix::from_row_major(2, 2, vec![1.0; 4]).unwrap();
        check_log_likelihood_rows(&counts, &mu, &[0.1, 1e-300], None, 2, |g| g).unwrap();
    }

    #[test]
    fn negative_twice_log_likelihood_rejects_nonfinite_scaling() {
        assert_eq!(
            negative_twice_log_likelihood_from_log_like(-2.0).unwrap(),
            4.0
        );
        std::assert_matches!(
            negative_twice_log_likelihood_from_log_like(f64::NAN).unwrap_err(),
            DeseqError::InvalidNegativeBinomialValue {
                stage: NegativeBinomialStage::Deviance, gene: None, sample: None, value,
            } if value.is_nan()
        );
        std::assert_matches!(
            negative_twice_log_likelihood_from_log_like(f64::MAX).unwrap_err(),
            DeseqError::InvalidNegativeBinomialValue {
                stage: NegativeBinomialStage::Deviance,
                gene: None,
                sample: None,
                value: f64::NEG_INFINITY,
            }
        );
    }
}
