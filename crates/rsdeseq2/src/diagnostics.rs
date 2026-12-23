/// Diagnostic counters for future fitting stages.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct DiagnosticSummary {
    /// Number of genes attempted by a fitting stage.
    pub attempted_genes: usize,
    /// Number of genes that converged.
    pub converged_genes: usize,
    /// Number of genes routed through a fallback.
    pub fallback_genes: usize,
}

use crate::core::DeseqFit;
use crate::design::DesignMatrix;

/// Typed values for one DESeq2-shaped fit diagnostic column.
#[derive(Clone, Debug, PartialEq)]
pub enum Deseq2McolsDiagnosticValues {
    /// Numeric values, preserving DESeq2-style `NaN` rows.
    Numeric(Vec<f64>),
    /// Optional numeric values, used for nullable Cook's diagnostics.
    OptionalNumeric(Vec<Option<f64>>),
    /// Integer values.
    Integer(Vec<usize>),
    /// Logical values.
    Logical(Vec<bool>),
}

/// One DESeq2-shaped fit diagnostic column.
#[derive(Clone, Debug, PartialEq)]
pub struct Deseq2McolsDiagnosticColumn {
    /// Stable DESeq2-shaped column name.
    pub name: &'static str,
    /// Column values in gene-row order.
    pub values: Deseq2McolsDiagnosticValues,
}

/// Typed DESeq2-shaped diagnostic data-frame view for `mcols(dds)`-style fields.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Deseq2McolsDiagnosticsDataFrame {
    /// Ordered diagnostic columns.
    pub columns: Vec<Deseq2McolsDiagnosticColumn>,
}

/// DESeq2-style row diagnostics derived from an inspectable [`DeseqFit`].
///
/// These names mirror the metadata columns DESeq2 stores in `mcols(dds)` after
/// Wald and LRT pipelines. The Rust fit state keeps more explicit field names;
/// this view exists to make R and parity wrappers straightforward without
/// duplicating data in the core structs.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Deseq2McolsDiagnostics<'a> {
    /// Stable fit-type label for the fitted dispersion trend, when present.
    pub dispersion_fit_type: Option<&'static str>,
    /// DESeq2 `dispGeneEst` column from gene-wise dispersion fitting.
    pub disp_gene_est: Option<&'a [f64]>,
    /// DESeq2 `dispGeneIter` column from gene-wise dispersion fitting.
    pub disp_gene_iter: Option<&'a [usize]>,
    /// DESeq2 `dispFit` fitted dispersion trend column.
    pub disp_fit: Option<&'a [f64]>,
    /// DESeq2 `dispMAP` MAP dispersion column before outlier replacement.
    pub disp_map: Option<&'a [f64]>,
    /// DESeq2 `dispersion` final dispersion column.
    pub dispersion: Option<&'a [f64]>,
    /// DESeq2 `dispIter` MAP dispersion iteration column.
    pub disp_iter: Option<&'a [usize]>,
    /// DESeq2 `dispOutlier` MAP dispersion outlier column.
    pub disp_outlier: Option<&'a [bool]>,
    /// Rust convergence flags for implemented MAP dispersion fitting.
    pub dispersion_converged: Option<&'a [bool]>,
    /// Wald-style `betaConv` column.
    pub beta_conv: Option<&'a [bool]>,
    /// LRT-style `fullBetaConv` column.
    pub full_beta_conv: Option<&'a [bool]>,
    /// LRT-style `reducedBetaConv` column.
    pub reduced_beta_conv: Option<&'a [bool]>,
    /// DESeq2 `betaIter` column for the full model.
    pub beta_iter: Option<&'a [usize]>,
    /// Rust fallback-optimizer iterations for rows routed after IRLS.
    pub beta_optim_iter: Option<&'a [f64]>,
    /// Rust fallback-optimizer objective at the starting parameter vector.
    pub beta_optim_start_objective: Option<&'a [f64]>,
    /// Final Rust fallback-optimizer objective for rows routed after IRLS.
    pub beta_optim_objective: Option<&'a [f64]>,
    /// Projected gradient norm at the final Rust fallback-optimizer parameters.
    pub beta_optim_gradient_norm: Option<&'a [f64]>,
    /// Reduced-model beta iterations retained for Rust/R parity diagnostics.
    pub reduced_beta_iter: Option<&'a [usize]>,
    /// DESeq2 `deviance` column, equal to `-2 * full logLike`.
    pub deviance: Option<&'a [f64]>,
    /// DESeq2 `maxCooks` column.
    pub max_cooks: Option<&'a [Option<f64>]>,
}

#[derive(Clone, Copy)]
pub(crate) enum DiagnosticColumnView<'a> {
    Numeric(&'a [f64]),
    OptionalNumeric(&'a [Option<f64>]),
    Integer(&'a [usize]),
    Logical(&'a [bool]),
}

impl DiagnosticColumnView<'_> {
    pub(crate) fn len(self) -> usize {
        match self {
            Self::Numeric(values) => values.len(),
            Self::OptionalNumeric(values) => values.len(),
            Self::Integer(values) => values.len(),
            Self::Logical(values) => values.len(),
        }
    }

    fn to_owned_values(self) -> Deseq2McolsDiagnosticValues {
        match self {
            Self::Numeric(values) => Deseq2McolsDiagnosticValues::Numeric(values.to_vec()),
            Self::OptionalNumeric(values) => {
                Deseq2McolsDiagnosticValues::OptionalNumeric(values.to_vec())
            }
            Self::Integer(values) => Deseq2McolsDiagnosticValues::Integer(values.to_vec()),
            Self::Logical(values) => Deseq2McolsDiagnosticValues::Logical(values.to_vec()),
        }
    }
}

impl<'a> Deseq2McolsDiagnostics<'a> {
    /// Stable DESeq2-shaped column names available in this diagnostic view.
    ///
    /// The order follows the usual staged fitting flow: dispersion columns,
    /// GLM convergence/iteration columns, deviance, then Cook's diagnostics.
    pub fn present_column_names(&self) -> Vec<&'static str> {
        self.columns().map(|(name, _)| name).collect()
    }

    /// Assemble present diagnostic fields into an owned DESeq2-shaped data frame.
    pub fn data_frame(&self) -> Deseq2McolsDiagnosticsDataFrame {
        let columns = self
            .columns()
            .map(|(name, values)| Deseq2McolsDiagnosticColumn {
                name,
                values: values.to_owned_values(),
            })
            .collect();
        Deseq2McolsDiagnosticsDataFrame { columns }
    }

    pub(crate) fn columns(&self) -> impl Iterator<Item = (&'static str, DiagnosticColumnView<'a>)> {
        use DiagnosticColumnView::{Integer, Logical, Numeric, OptionalNumeric};
        [
            ("dispGeneEst", self.disp_gene_est.map(Numeric)),
            ("dispGeneIter", self.disp_gene_iter.map(Integer)),
            ("dispFit", self.disp_fit.map(Numeric)),
            ("dispMAP", self.disp_map.map(Numeric)),
            ("dispersion", self.dispersion.map(Numeric)),
            ("dispIter", self.disp_iter.map(Integer)),
            ("dispOutlier", self.disp_outlier.map(Logical)),
            ("betaConv", self.beta_conv.map(Logical)),
            ("fullBetaConv", self.full_beta_conv.map(Logical)),
            ("reducedBetaConv", self.reduced_beta_conv.map(Logical)),
            ("betaIter", self.beta_iter.map(Integer)),
            ("rustBetaOptimIter", self.beta_optim_iter.map(Numeric)),
            (
                "rustBetaOptimStartObjective",
                self.beta_optim_start_objective.map(Numeric),
            ),
            (
                "rustBetaOptimObjective",
                self.beta_optim_objective.map(Numeric),
            ),
            (
                "rustBetaOptimGradientNorm",
                self.beta_optim_gradient_norm.map(Numeric),
            ),
            ("reducedBetaIter", self.reduced_beta_iter.map(Integer)),
            ("deviance", self.deviance.map(Numeric)),
            ("maxCooks", self.max_cooks.map(OptionalNumeric)),
        ]
        .into_iter()
        .filter_map(|(name, values)| values.map(|values| (name, values)))
    }
}

impl DeseqFit {
    /// Number of fitted rows with a non-finite coefficient covariance.
    ///
    /// This is available after a fit that retains covariance. Rows skipped by
    /// the model, including all-zero counts and weight failures, are excluded.
    #[must_use]
    pub fn nonfinite_covariance_rows(&self) -> Option<usize> {
        let covariance = self.beta_covariance.as_ref()?;
        let columns = covariance.n_cols();
        if columns == 0 || covariance.n_rows() != self.all_zero.len() {
            return None;
        }
        Some(
            covariance
                .as_slice()
                .chunks_exact(columns)
                .enumerate()
                .filter(|(gene, row)| {
                    !self.all_zero[*gene]
                        && !self
                            .weights_fail
                            .as_ref()
                            .is_some_and(|flags| flags.get(*gene).copied().unwrap_or(false))
                        && row.iter().any(|value| !value.is_finite())
                })
                .count(),
        )
    }

    /// Borrow DESeq2-metadata-shaped diagnostic columns from this fit.
    ///
    /// For LRT fits, beta convergence is exposed as `fullBetaConv` and
    /// `reducedBetaConv`, matching DESeq2's `nbinomLRT` metadata. For non-LRT
    /// GLM fits, convergence is exposed as Wald-style `betaConv`.
    pub fn deseq2_mcols_diagnostics(&self) -> Deseq2McolsDiagnostics<'_> {
        let is_lrt = self.lrt.is_some();
        let beta_converged = self.beta_converged.as_deref();
        Deseq2McolsDiagnostics {
            dispersion_fit_type: self
                .dispersion_trend
                .as_ref()
                .map(|trend| trend.fit_type_label()),
            disp_gene_est: self.disp_gene_est.as_deref(),
            disp_gene_iter: self.disp_gene_iter.as_deref(),
            disp_fit: self.disp_fit.as_deref(),
            disp_map: self.disp_map.as_deref(),
            dispersion: self.dispersion.as_deref(),
            disp_iter: self.disp_iter.as_deref(),
            disp_outlier: self.disp_outlier.as_deref(),
            dispersion_converged: self.dispersion_converged.as_deref(),
            beta_conv: (!is_lrt).then_some(beta_converged).flatten(),
            full_beta_conv: is_lrt.then_some(beta_converged).flatten(),
            reduced_beta_conv: self.reduced_beta_converged.as_deref().or_else(|| {
                self.lrt
                    .as_ref()
                    .map(|lrt| lrt.reduced_converged.as_slice())
            }),
            beta_iter: self.beta_iter.as_deref(),
            beta_optim_iter: self.beta_optim_iter.as_deref(),
            beta_optim_start_objective: self.beta_optim_start_objective.as_deref(),
            beta_optim_objective: self.beta_optim_objective.as_deref(),
            beta_optim_gradient_norm: self.beta_optim_gradient_norm.as_deref(),
            reduced_beta_iter: self.reduced_beta_iter.as_deref(),
            deviance: self.full_deviance.as_deref(),
            max_cooks: self.max_cooks.as_deref(),
        }
    }
}

impl DeseqFit {
    /// Rows whose MAP dispersion search jumped over its optimum.
    ///
    /// The optimum of the dispersion posterior lies between the gene-wise
    /// estimate and the fitted trend. With hundreds of samples DESeq2's first
    /// step can pass it and stop at the lower bound, more than ten times below
    /// both. Compatible reproduces that; the standard errors of such genes are
    /// too small. Dispersion outliers keep their gene-wise estimate and are not
    /// affected. `None` without a MAP fit.
    #[must_use]
    pub fn overshot_dispersion_rows(&self) -> Option<Vec<usize>> {
        let gene_wise = self.disp_gene_est.as_ref()?;
        let trend = self.disp_fit.as_ref()?;
        let map = self.disp_map.as_ref()?;
        let outlier = self.disp_outlier.as_ref()?;
        Some(
            (0..map.len())
                .filter(|&gene| {
                    !outlier[gene] && map[gene] * 10.0 < gene_wise[gene].min(trend[gene])
                })
                .collect(),
        )
    }
}

/// Numeric covariates whose units make a design badly conditioned.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct UnscaledCovariates {
    /// Condition number of the design as given.
    pub condition_number: f64,
    /// Condition number after centring and scaling the numeric covariates.
    pub standardized_condition_number: f64,
    /// Zero-based design columns of the numeric covariates.
    pub columns: Vec<usize>,
}

/// Condition number from which the coefficient fallback starts to fail
/// (`docs/reports/covariate-scaling-0.11.0.md`).
const CONDITION_LIMIT: f64 = 40.0;

/// Check whether centring and scaling the numeric covariates would make a
/// badly conditioned design a good one.
///
/// Columns with more than two distinct values count as numeric covariates.
/// Returns `None` if there are none, if the condition number is at most 40, or
/// if standardizing would not at least halve it: a design with many pairs has a
/// large condition number from its indicator columns alone.
#[must_use]
pub fn unscaled_covariates(design: &DesignMatrix) -> Option<UnscaledCovariates> {
    let (samples, coefficients) = (design.n_samples(), design.n_coefficients());
    let values = design.matrix().as_slice();
    let mut columns: Vec<Vec<f64>> = (0..coefficients)
        .map(|column| {
            values[column..]
                .iter()
                .step_by(coefficients)
                .copied()
                .collect()
        })
        .collect();
    let numeric: Vec<usize> = (0..coefficients)
        .filter(|&column| {
            let values = &columns[column];
            let first = values.first();
            let second = values.iter().find(|value| Some(*value) != first);
            values
                .iter()
                .any(|value| Some(value) != first && Some(value) != second)
        })
        .collect();
    if numeric.is_empty() || samples == 0 {
        return None;
    }
    let condition_number = condition_number(columns.clone());
    if condition_number <= CONDITION_LIMIT {
        return None;
    }
    for &column in &numeric {
        let values = &mut columns[column];
        let mean = values.iter().sum::<f64>() / samples as f64;
        let deviation = (values
            .iter()
            .map(|value| (value - mean).powi(2))
            .sum::<f64>()
            / samples as f64)
            .sqrt();
        for value in values.iter_mut() {
            *value = (*value - mean) / deviation;
        }
    }
    let standardized_condition_number = self::condition_number(columns);
    (standardized_condition_number * 2.0 <= condition_number).then_some(UnscaledCovariates {
        condition_number,
        standardized_condition_number,
        columns: numeric,
    })
}

/// Ratio of the extreme singular values, by one-sided Jacobi rotations
/// (Golub and Van Loan 2013, section 8.6.3).
fn condition_number(mut columns: Vec<Vec<f64>>) -> f64 {
    let dot = |left: &[f64], right: &[f64]| left.iter().zip(right).map(|(a, b)| a * b).sum::<f64>();
    for _sweep in 0..30 {
        let mut rotated = false;
        for right in 1..columns.len() {
            let (head, tail) = columns.split_at_mut(right);
            let second = &mut tail[0];
            for first in head {
                let (alpha, beta) = (dot(first, first), dot(second, second));
                let gamma = dot(first, second);
                if gamma.abs() <= 1e-10 * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let tangent = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let cosine = 1.0 / (1.0 + tangent * tangent).sqrt();
                let sine = cosine * tangent;
                for (a, b) in first.iter_mut().zip(second.iter_mut()) {
                    (*a, *b) = (cosine * *a - sine * *b, sine * *a + cosine * *b);
                }
            }
        }
        if !rotated {
            break;
        }
    }
    let norms = columns.iter().map(|column| dot(column, column).sqrt());
    let (smallest, largest) = norms.fold((f64::INFINITY, 0.0_f64), |(low, high), norm| {
        (low.min(norm), high.max(norm))
    });
    if smallest > 0.0 {
        largest / smallest
    } else {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn design(columns: &[Vec<f64>]) -> DesignMatrix {
        let samples = columns[0].len();
        let values = (0..samples)
            .flat_map(|sample| columns.iter().map(move |column| column[sample]))
            .collect();
        DesignMatrix::from_row_major(samples, columns.len(), values, None).unwrap()
    }

    #[test]
    fn condition_numbers_of_known_matrices() {
        assert_eq!(condition_number(vec![vec![3.0, 0.0], vec![0.0, 6.0]]), 2.0);
        // Singular values of [[1, 1], [0, 1]] are the golden ratio and its inverse.
        let golden = (1.0 + 5.0_f64.sqrt()) / 2.0;
        let value = condition_number(vec![vec![1.0, 0.0], vec![1.0, 1.0]]);
        assert!((value - golden * golden).abs() < 1e-12);
        assert!(condition_number(vec![vec![1.0, 2.0], vec![2.0, 4.0]]) > 1e15);
    }

    #[test]
    fn only_designs_that_standardizing_repairs_are_reported() {
        let samples = 200;
        let ones = vec![1.0; samples];
        let group: Vec<f64> = (0..samples).map(|i| f64::from(i % 2 == 0)).collect();
        let z: Vec<f64> = (0..samples)
            .map(|i| ((i * 37) % 101) as f64 / 29.0 - 1.7)
            .collect();
        let scaled = |factor: f64, shift: f64| z.iter().map(|z| z * factor + shift).collect();
        assert_eq!(
            unscaled_covariates(&design(&[ones.clone(), group.clone(), z.clone()])),
            None
        );
        for (factor, shift) in [(400.0, 700.0), (1.5, 2018.0), (0.01, 0.0)] {
            let columns = [ones.clone(), scaled(factor, shift), group.clone()];
            let found = unscaled_covariates(&design(&columns)).unwrap();
            assert_eq!(found.columns, [1]);
            assert!(found.condition_number > 40.0);
            assert!(found.standardized_condition_number < 5.0);
        }
        // 100 pairs: a large condition number without a covariate to scale.
        let mut paired = vec![ones, group.clone()];
        for pair in 1..100 {
            paired.push((0..samples).map(|i| f64::from(i / 2 == pair)).collect());
        }
        assert!(condition_number(paired.clone()) > 40.0);
        assert_eq!(unscaled_covariates(&design(&paired)), None);
        paired[2] = z;
        assert_eq!(unscaled_covariates(&design(&paired)), None);
    }
}
