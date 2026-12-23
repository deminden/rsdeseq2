use super::*;
use crate::errors::{ErrorKind, Requirement, invalid_parameter};
use crate::matrix::{try_alloc_matrix, try_dense_from_row_major, try_zero_matrix};
use crate::numeric::math::ProfileMath;
use rcompat_numeric::math::dense::matmul_to;
/// Estimate gene-wise dispersions using DESeq2's linear-mu branch shape.
///
/// This implements a clean Rust subset of `estimateDispersionsGeneEst`:
/// base normalized counts are projected through the supplied design matrix,
/// raw means are reconstructed from size factors or gene/sample normalization
/// factors, rough/moments starts are bounded, and each gene's dispersion is
/// optimized with the configured search and optional Cox-Reid correction.
pub fn estimate_gene_wise_dispersions_linear_mu(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    estimate_gene_wise_dispersions_linear_mu_with_moments(
        input,
        options,
        MomentsScale::Input,
        CoxReidDeterminant::default(),
    )
}

/// Mean inverse normalization factor used by the moments dispersion starts.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) enum MomentsScale {
    /// Taken from the input's size factors or normalization factors.
    #[default]
    Input,
    /// Per-sample factors averaged over genes, as for formula sample offsets.
    SampleFactorColumnMeans,
    /// Known in advance: a refit after outlier replacement averages the
    /// refitted genes alone, whichever rows the fit holds.
    Fixed(f64),
}

/// The moments scale over the genes not `excluded`, when it averages
/// normalization factors over genes; `None` when it depends on the sample
/// factors alone.
pub(crate) fn subset_moments_scale(
    normalization_factors: Option<&RowMajorMatrix<f64>>,
    size_factors: &[f64],
    scale: MomentsScale,
    excluded: &[bool],
) -> Result<Option<f64>, DeseqError> {
    let factors = match (normalization_factors, scale) {
        (_, MomentsScale::Fixed(xim)) => return Ok(Some(xim)),
        (Some(factors), _) => Offsets::PerCell(factors),
        (None, MomentsScale::SampleFactorColumnMeans) => Offsets::PerSample(size_factors),
        (None, MomentsScale::Input) => return Ok(None),
    };
    let samples = size_factors.len();
    normalization_factor_moments_xim(factors, excluded.len(), samples, Some(excluded)).map(Some)
}

pub(crate) fn estimate_gene_wise_dispersions_linear_mu_with_moments(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    scale: MomentsScale,
    determinant: CoxReidDeterminant,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    validate_gene_est_inputs(&input, options)?;
    let max_disp = max_dispersion(options, input.counts.n_samples());
    let normalized_mu = linear_model_mu(input.normalized_counts, input.design)?;
    let residual_df = rough_dispersion_residual_df(input.design)?;
    let rough_disp =
        rough_dispersion_from_means(input.normalized_counts, &normalized_mu, residual_df)?;
    let moments_disp = gene_wise_moments(&input, scale)?;
    let initial_disp =
        initial_dispersion_estimates(&rough_disp, &moments_disp, options.min_disp, max_disp)?;

    let mut mu_values = normalized_mu.into_values();
    let mut disp_gene_est = vec![f64::NAN; input.counts.n_genes()];
    let mut disp_iter = vec![0; input.counts.n_genes()];
    let mut converged = vec![false; input.counts.n_genes()];
    let mut root_diagnostics =
        (options.precision == Precision::Converged).then(|| vec![None; input.counts.n_genes()]);

    for (gene, row_mu) in mu_values
        .chunks_exact_mut(input.counts.n_samples())
        .enumerate()
    {
        if input.all_zero[gene] {
            row_mu.fill(f64::NAN);
            continue;
        }
        let factors = match input.normalization_factors {
            Some(factors) => factors.row(gene)?,
            None => input.size_factors,
        };
        for (value, factor) in row_mu.iter_mut().zip(factors) {
            *value = (*value * factor).max(options.min_mu);
        }
        let fit = fit_dispersion_for_gene_with_scratch(
            DispersionFitInput::new(
                input.counts.row(gene)?,
                row_mu,
                initial_disp[gene],
                options,
                input.counts.n_samples(),
            )
            .design(input.design)
            .determinant(determinant),
            None,
        )
        .map_err(|error| name_cox_reid_gene(error, gene))?;
        disp_gene_est[gene] = fit.estimate.clamp(options.min_disp, max_disp);
        disp_iter[gene] = fit.iterations;
        converged[gene] = fit.converged;
        if let Some(routes) = &mut root_diagnostics {
            routes[gene] = fit.root_diagnostics;
        }
    }

    Ok(GeneWiseDispersionOutput {
        disp_gene_est,
        disp_iter,
        rough_disp,
        moments_disp,
        initial_disp,
        mu: RowMajorMatrix::from_row_major(
            input.counts.n_genes(),
            input.counts.n_samples(),
            mu_values,
        )?,
        converged,
        root_diagnostics,
    })
}

/// Estimate gene-wise dispersions using one or more GLM mean-refit iterations.
///
/// This follows the non-`linearMu` branch shape of DESeq2's
/// `estimateDispersionsGeneEst`: rough/moments estimates initialize
/// `alpha_hat`, non-all-zero rows alternate between fixed-dispersion NB GLM
/// mean fitting and fixed-mean dispersion optimization, and rows stop
/// refitting when the log-dispersion move is at most `0.05`. When
/// row-normalized observation weights are supplied, they are used in the
/// fixed-dispersion IRLS mean fit and the fixed-mean likelihood objective;
/// Cox-Reid terms use DESeq2's thresholded weighted sample subset.
pub fn estimate_gene_wise_dispersions_glm_mu(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    irls_options: IrlsOptions,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    estimate_gene_wise_dispersions_for_workflow(
        input,
        options,
        irls_options,
        false,
        MomentsScale::Input,
        CoxReidDeterminant::default(),
    )
}

/// Estimate dispersions with DESeq2's automatic fitted-mean selection.
///
/// Unweighted designs with as many distinct rows as coefficients use linear
/// fitted means. Other designs and all weighted fits use negative-binomial
/// GLM means. Both branches share the same dispersion optimization, likelihood
/// improvement check, and grid fallback.
pub fn estimate_gene_wise_dispersions_auto(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    irls_options: IrlsOptions,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    estimate_gene_wise_dispersions_for_workflow(
        input,
        options,
        irls_options,
        true,
        MomentsScale::Input,
        CoxReidDeterminant::default(),
    )
}

pub(crate) fn estimate_gene_wise_dispersions_for_workflow(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    irls_options: IrlsOptions,
    automatic_means: bool,
    scale: MomentsScale,
    determinant: CoxReidDeterminant,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    let linear_mu = automatic_means
        && input.observation_weights.is_none()
        && design_uses_linear_dispersion_means(input.design)?;
    estimate_gene_wise_dispersions_with_mean_fit(
        input,
        options,
        irls_options,
        linear_mu,
        scale,
        determinant,
    )
}

/// Whether the design is saturated across its distinct sample groups.
pub fn design_uses_linear_dispersion_means(design: &DesignMatrix) -> Result<bool, DeseqError> {
    design.validate_full_rank("automatic dispersion mean selection")?;
    let mut groups: Vec<&[f64]> = Vec::new();
    for sample in 0..design.n_samples() {
        let row = design.matrix().row(sample)?;
        if !groups.contains(&row) {
            groups.push(row);
            if groups.len() > design.n_coefficients() {
                return Ok(false);
            }
        }
    }
    Ok(groups.len() == design.n_coefficients())
}

fn estimate_gene_wise_dispersions_with_mean_fit(
    input: GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    irls_options: IrlsOptions,
    linear_mu: bool,
    scale: MomentsScale,
    determinant: CoxReidDeterminant,
) -> Result<GeneWiseDispersionOutput, DeseqError> {
    validate_gene_est_inputs(&input, options)?;
    let max_disp = max_dispersion(options, input.counts.n_samples());
    let DispersionMeanPreparation {
        rough_disp,
        moments_disp,
        initial_disp,
        linear_means,
    } = prepare_dispersion_means(&input, options, max_disp, linear_mu, scale)?;

    let mut alpha_hat = initial_disp.clone();
    let mut alpha_hat_new = initial_disp.clone();
    let mut root_diagnostics =
        (options.precision == Precision::Converged).then(|| vec![None; input.counts.n_genes()]);
    let alpha_init = initial_disp.clone();
    let fitting_gene_order = input
        .all_zero
        .iter()
        .copied()
        .enumerate()
        .filter_map(|(gene, all_zero)| (!all_zero).then_some(gene))
        .collect::<Vec<_>>();
    let mut fitidx = input
        .all_zero
        .iter()
        .map(|all_zero| !all_zero)
        .collect::<Vec<_>>();
    let mut mu_values = {
        let mut values = try_alloc_matrix(
            input.counts.n_genes(),
            input.counts.n_samples(),
            "gene-wise dispersion means",
        )?;
        values.resize(input.counts.n_genes() * input.counts.n_samples(), f64::NAN);
        values
    };
    let mut disp_iter = vec![0; input.counts.n_genes()];
    let mut initial_lp = vec![f64::NAN; input.counts.n_genes()];
    let mut last_lp = vec![f64::NAN; input.counts.n_genes()];

    let mut mean_options = irls_options;
    mean_options.min_mu = options.min_mu;

    for _ in 0..options.niter {
        let fit_genes = fitidx
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(gene, should_fit)| should_fit.then_some(gene))
            .collect::<Vec<_>>();
        if fit_genes.is_empty() {
            break;
        }

        let mut irls_means;
        let fit_mu = if let Some(means) = &linear_means {
            means
        } else {
            let offsets = match input.normalization_factors {
                Some(factors) => Offsets::PerCell(factors),
                None => Offsets::PerSample(input.size_factors),
            };
            irls_means = fit_selected_irls_means(
                GlmInput {
                    counts: input.counts,
                    offsets,
                    dispersions: &alpha_hat,
                    weights: input.observation_weights,
                },
                input.design,
                mean_options.clone(),
                &fit_genes,
            )?;
            for value in irls_means.as_mut_slice() {
                *value = value.max(options.min_mu);
            }
            &irls_means
        };

        let updates = map_dispersion_rows(
            fit_genes.par_iter().copied().enumerate(),
            options.use_cox_reid || options.precision == Precision::Converged,
            |scratch, (compact_row, gene)| {
                let mean_row = if linear_means.is_some() {
                    gene
                } else {
                    compact_row
                };
                let fit_mu = fit_mu.row(mean_row)?;
                // The reference refits pair active count and mean rows with
                // weights at the same compact position in the original sequence
                // of nonzero genes.
                let weight_row = input
                    .observation_weights
                    .map(|weights| weights.row(fitting_gene_order[compact_row]))
                    .transpose()?;
                let diagnostics = fit_dispersion_for_gene_with_scratch(
                    DispersionFitInput {
                        counts: input.counts.row(gene)?,
                        mu: fit_mu,
                        design: Some(input.design),
                        initial_dispersion: alpha_hat[gene],
                        options,
                        n_samples: input.counts.n_samples(),
                        prior: None,
                        weights: weight_row,
                        determinant,
                    },
                    scratch,
                )
                .map_err(|error| name_cox_reid_gene(error, gene))?;
                Ok((gene, fit_mu, diagnostics))
            },
        )
        .collect::<Result<Vec<_>, DeseqError>>()?;

        for (gene, fit_mu, diagnostics) in updates {
            let start = gene * input.counts.n_samples();
            mu_values[start..start + input.counts.n_samples()].copy_from_slice(fit_mu);
            alpha_hat_new[gene] = diagnostics.estimate.min(max_disp);
            disp_iter[gene] = diagnostics.iterations;
            initial_lp[gene] = diagnostics.initial_lp;
            last_lp[gene] = diagnostics.last_lp;
            if let Some(routes) = &mut root_diagnostics {
                routes[gene] = diagnostics.root_diagnostics;
            }
        }

        fitidx = input
            .all_zero
            .iter()
            .copied()
            .enumerate()
            .map(|(gene, all_zero)| {
                if all_zero {
                    return false;
                }
                let move_size = (alpha_hat_new[gene] / alpha_hat[gene]).ln_p().abs();
                move_size.is_finite() && move_size > 0.05
            })
            .collect();
        alpha_hat.clone_from(&alpha_hat_new);
        if !fitidx.iter().any(|should_fit| *should_fit) {
            break;
        }
    }

    let mut disp_gene_est = alpha_hat;
    if options.precision == Precision::Compatible && options.niter == 1 {
        for gene in 0..input.counts.n_genes() {
            if input.all_zero[gene] || !initial_lp[gene].is_finite() || !last_lp[gene].is_finite() {
                continue;
            }
            if last_lp[gene] < initial_lp[gene] + initial_lp[gene].abs() / 1.0e6 {
                disp_gene_est[gene] = alpha_init[gene];
            }
        }
    }

    let converged = finalize_gene_wise_dispersions(
        &input,
        options,
        (max_disp, determinant),
        &mu_values,
        &disp_iter,
        &mut disp_gene_est,
    )?;

    Ok(GeneWiseDispersionOutput {
        disp_gene_est,
        disp_iter,
        rough_disp,
        moments_disp,
        initial_disp,
        mu: RowMajorMatrix::from_row_major(
            input.counts.n_genes(),
            input.counts.n_samples(),
            mu_values,
        )?,
        converged,
        root_diagnostics,
    })
}

struct DispersionMeanPreparation {
    rough_disp: Vec<f64>,
    moments_disp: Vec<f64>,
    initial_disp: Vec<f64>,
    linear_means: Option<RowMajorMatrix<f64>>,
}

fn prepare_dispersion_means(
    input: &GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    max_disp: f64,
    linear_mu: bool,
    scale: MomentsScale,
) -> Result<DispersionMeanPreparation, DeseqError> {
    let (rough_disp, linear_means) = if linear_mu {
        let means = linear_model_mu(input.normalized_counts, input.design)?;
        let residual_df = rough_dispersion_residual_df(input.design)?;
        let rough_disp = rough_dispersion_from_means(input.normalized_counts, &means, residual_df)?;
        let mut values = means.into_values();
        let samples = input.counts.n_samples();
        for (gene, row) in values.chunks_exact_mut(samples).enumerate() {
            let factors = match input.normalization_factors {
                Some(factors) => factors.row(gene)?,
                None => input.size_factors,
            };
            for (value, factor) in row.iter_mut().zip(factors) {
                *value = (*value * factor).max(options.min_mu);
            }
        }
        let means = RowMajorMatrix::from_row_major(input.counts.n_genes(), samples, values)?;
        (rough_disp, Some(means))
    } else {
        (
            rough_dispersion_estimates(input.normalized_counts, input.design)?,
            None,
        )
    };
    let moments_disp = gene_wise_moments(input, scale)?;
    let initial_disp =
        initial_dispersion_estimates(&rough_disp, &moments_disp, options.min_disp, max_disp)?;
    Ok(DispersionMeanPreparation {
        rough_disp,
        moments_disp,
        initial_disp,
        linear_means,
    })
}

fn finalize_gene_wise_dispersions(
    input: &GeneWiseDispersionInput<'_>,
    options: GeneWiseDispersionOptions,
    (max_disp, determinant): (f64, CoxReidDeterminant),
    means: &[f64],
    iterations: &[usize],
    dispersions: &mut [f64],
) -> Result<Vec<bool>, DeseqError> {
    let final_rows = map_dispersion_rows(
        (0..input.counts.n_genes()).into_par_iter(),
        options.use_cox_reid,
        |scratch, gene| -> Result<(usize, f64, bool), DeseqError> {
            if input.all_zero[gene] {
                return Ok((gene, f64::NAN, false));
            }
            let converged = options.precision == Precision::Converged
                || (iterations[gene] < options.maxit && iterations[gene] != 1);
            let mut estimate = dispersions[gene];
            if !converged && estimate > options.min_disp * 10.0 {
                let mu = &means[gene * input.counts.n_samples()
                    ..gene * input.counts.n_samples() + input.counts.n_samples()];
                let weight_row = input
                    .observation_weights
                    .map(|weights| weights.row(gene))
                    .transpose()?;
                estimate = grid_search_dispersion_with_scratch(
                    DispersionFitInput {
                        counts: input.counts.row(gene)?,
                        mu,
                        design: Some(input.design),
                        initial_dispersion: estimate,
                        options,
                        n_samples: input.counts.n_samples(),
                        prior: None,
                        weights: weight_row,
                        determinant,
                    },
                    scratch,
                )
                .map_err(|error| name_cox_reid_gene(error, gene))?
                .0;
            }
            Ok((gene, estimate.clamp(options.min_disp, max_disp), converged))
        },
    )
    .collect::<Result<Vec<_>, DeseqError>>()?;

    let mut converged = vec![false; input.counts.n_genes()];
    for (gene, estimate, row_converged) in final_rows {
        dispersions[gene] = estimate;
        converged[gene] = row_converged;
    }
    Ok(converged)
}

/// Project normalized counts onto the supplied design matrix.
///
/// This is the Rust analogue of DESeq2's `linearModelMu` helper for row-wise
/// fitted values, using `Y X (X'X)^-1 X'`.
pub fn linear_model_mu(
    normalized_counts: &RowMajorMatrix<f64>,
    design: &DesignMatrix,
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    if normalized_counts.n_cols() != design.n_samples() {
        return Err(invalid_dimensions(
            "linear mu samples",
            design.n_samples(),
            normalized_counts.n_cols(),
        ));
    }
    let samples = design.n_samples();
    let coefficients = design.n_coefficients();
    let x = try_dense_from_row_major(design.matrix(), "linear mean design")?;
    // The row-major design slice has the column-major layout of its transpose.
    let mut transpose = try_alloc_matrix(coefficients, samples, "linear mean design transpose")?;
    transpose.extend_from_slice(design.matrix().as_slice());
    let xt = DenseMatrix::from_column_major(coefficients, samples, transpose)?;
    let mut xtx = try_zero_matrix(coefficients, coefficients, "linear mean crossproduct")?;
    matmul_to(&xt, &x, &mut xtx)?;
    if !try_inverse_in_place(&mut xtx)? {
        return Err(DeseqError::InvalidDimensions {
            context: "linear mu design rank".to_string(),
            expected: coefficients,
            actual: 0,
        });
    }
    let mut left = try_zero_matrix(samples, coefficients, "linear mean projection left factor")?;
    matmul_to(&x, &xtx, &mut left)?;
    let mut hat = try_zero_matrix(samples, samples, "linear mean projection")?;
    matmul_to(&left, &xt, &mut hat)?;
    // Samples with the same design row have the same column of `hat`, and so
    // the same fitted value: compute one column per distinct row.
    let (distinct, column_of) = distinct_design_rows(design)?;
    // Row `l` holds the weights of sample `l` in every distinct fitted value,
    // contiguously.
    let columns = distinct.len();
    let mut weights = try_alloc_matrix(samples, columns, "linear mean projection rows")?;
    for l in 0..samples {
        weights.extend(distinct.iter().map(|&j| hat[(l, j)]));
    }
    drop(hat);
    let genes = normalized_counts.n_rows();
    let mut values = try_alloc_matrix(genes, samples, "linear fitted means")?;
    values.resize(genes * samples, 0.0);
    // `matmul_to` fuses its products when all three dimensions are at least six.
    let fused = genes >= 6 && samples >= 6;
    values
        .par_chunks_mut(samples)
        .zip(normalized_counts.as_slice().par_chunks(samples))
        .for_each_init(
            || (vec![0.0_f64; columns], vec![0.0_f64; columns]),
            |(entries, partial), (fitted, counts)| {
                if fused {
                    project_row_fused(counts, &weights, partial, entries);
                } else {
                    project_row(counts, &weights, entries);
                }
                for (value, &column) in fitted.iter_mut().zip(&column_of) {
                    *value = entries[column];
                }
            },
        );
    Ok(RowMajorMatrix::from_row_major(genes, samples, values)?)
}

/// The first sample of every distinct design row, and for every sample the
/// position of its row among them. Rows are compared bit for bit.
fn distinct_design_rows(design: &DesignMatrix) -> Result<(Vec<usize>, Vec<usize>), DeseqError> {
    let mut positions = std::collections::HashMap::new();
    let mut distinct = Vec::new();
    let mut column_of = Vec::with_capacity(design.n_samples());
    for sample in 0..design.n_samples() {
        let row = design.matrix().row(sample)?;
        let key = row.iter().map(|value| value.to_bits()).collect::<Vec<_>>();
        column_of.push(*positions.entry(key).or_insert_with(|| {
            distinct.push(sample);
            distinct.len() - 1
        }));
    }
    Ok((distinct, column_of))
}

/// Products that `matmul_to` fuses into one partial sum.
const PROJECTION_BLOCK: usize = 256;

/// One row of `matmul_to(y, hat)` when it fuses its products: the same
/// operations per entry in the same order, with all entries of the row
/// advanced together, four products at a time.
fn project_row_fused(y: &[f64], weights: &[f64], partial: &mut [f64], entries: &mut [f64]) {
    let columns = entries.len();
    let blocks = y
        .chunks(PROJECTION_BLOCK)
        .zip(weights.chunks(PROJECTION_BLOCK * columns));
    for (block, (y, rows)) in blocks.enumerate() {
        partial.fill(0.0);
        let (fours, rest) = y.as_chunks::<4>();
        let (four_rows, rest_rows) = rows.split_at(4 * fours.len() * columns);
        for (y, rows) in fours.iter().zip(four_rows.chunks_exact(4 * columns)) {
            let (first, second) = rows.split_at(2 * columns);
            let (w0, w1) = first.split_at(columns);
            let (w2, w3) = second.split_at(columns);
            let w = w0.iter().zip(w1).zip(w2).zip(w3);
            for (sum, (((&w0, &w1), &w2), &w3)) in partial.iter_mut().zip(w) {
                let two = y[1].mul_add(w1, y[0].mul_add(w0, *sum));
                *sum = y[3].mul_add(w3, y[2].mul_add(w2, two));
            }
        }
        for (&count, row) in rest.iter().zip(rest_rows.chunks_exact(columns)) {
            for (sum, &weight) in partial.iter_mut().zip(row) {
                *sum = count.mul_add(weight, *sum);
            }
        }
        if block == 0 {
            entries.copy_from_slice(partial);
        } else {
            for (entry, &sum) in entries.iter_mut().zip(partial.iter()) {
                *entry += sum;
            }
        }
    }
}

/// One row of `matmul_to(y, hat)` when it rounds every product separately.
fn project_row(y: &[f64], weights: &[f64], entries: &mut [f64]) {
    for (l, (&count, row)) in y
        .iter()
        .zip(weights.chunks_exact(entries.len()))
        .enumerate()
    {
        for (entry, &weight) in entries.iter_mut().zip(row) {
            if l == 0 {
                *entry = count * weight;
            } else {
                *entry += count * weight;
            }
        }
    }
}

/// DESeq2-style rough dispersion estimates from normalized counts.
pub fn rough_dispersion_estimates(
    normalized_counts: &RowMajorMatrix<f64>,
    design: &DesignMatrix,
) -> Result<Vec<f64>, DeseqError> {
    let residual_df = rough_dispersion_residual_df(design)?;
    let mu = linear_model_mu(normalized_counts, design)?;
    rough_dispersion_from_means(normalized_counts, &mu, residual_df)
}

fn rough_dispersion_residual_df(design: &DesignMatrix) -> Result<f64, DeseqError> {
    if design.n_samples() <= design.n_coefficients() {
        return Err(DeseqError::InvalidDimensions {
            context: "dispersion residual degrees of freedom".to_string(),
            expected: design.n_coefficients() + 1,
            actual: design.n_samples(),
        });
    }
    Ok((design.n_samples() - design.n_coefficients()) as f64)
}

fn rough_dispersion_from_means(
    normalized_counts: &RowMajorMatrix<f64>,
    mu: &RowMajorMatrix<f64>,
    residual_df: f64,
) -> Result<Vec<f64>, DeseqError> {
    let mut estimates = Vec::with_capacity(normalized_counts.n_rows());
    for gene in 0..normalized_counts.n_rows() {
        let y = normalized_counts.row(gene)?;
        let mu = mu.row(gene)?;
        let mut sum = 0.0;
        for (sample, (count, fitted)) in y.iter().copied().zip(mu.iter().copied()).enumerate() {
            let fitted = fitted.max(1.0);
            let residual = checked::try_sub(count, fitted)
                .nonfinite_at("rough dispersion residual", Some(sample))?;
            let inv_fitted = fitted.recip();
            let relative_residual = checked::try_mul(residual, inv_fitted)
                .nonfinite_at("rough dispersion relative residual", Some(sample))?;
            let relative_square = checked::try_mul(relative_residual, relative_residual)
                .nonfinite_at("rough dispersion relative residual square", Some(sample))?;
            let term = checked::try_sub(relative_square, inv_fitted)
                .nonfinite_at("rough dispersion term", Some(sample))?;
            checked_matrix_add_assign(&mut sum, term, sample, "rough dispersion row sum")?;
        }
        let average = checked::try_div(sum, residual_df)
            .nonfinite_at("rough dispersion row mean", Some(gene))?;
        estimates.push(average.max(0.0));
    }
    Ok(estimates)
}

/// DESeq2-style moments dispersion estimates.
pub fn moments_dispersion_estimates(
    base_mean: &[f64],
    base_var: &[f64],
    size_factors: &[f64],
) -> Result<Vec<f64>, DeseqError> {
    if base_mean.len() != base_var.len() {
        return Err(invalid_dimensions(
            "moments dispersion base statistics",
            base_mean.len(),
            base_var.len(),
        ));
    }
    validate_size_factor_values(size_factors)?;
    let inverse_sum = checked_sum_indexed(
        size_factors.iter().copied().map(f64::recip),
        "moments dispersion inverse size-factor sum",
    )?;
    let xim = checked::try_div(inverse_sum, size_factors.len() as f64)
        .nonfinite_at("moments dispersion inverse size-factor mean", Some(0))?;
    moments_dispersion_estimates_with_xim(base_mean, base_var, xim)
}

/// DESeq2-style moments dispersion estimates with gene/sample normalization factors.
///
/// This follows `momentsDispEstimate`: when normalization factors are present,
/// `xim = mean(1 / colMeans(normalizationFactors))`. If `all_zero` is supplied,
/// all-zero rows are excluded from the column means, matching the fact that
/// DESeq2 calls the helper on `objectNZ`.
pub fn moments_dispersion_estimates_with_normalization_factors(
    base_mean: &[f64],
    base_var: &[f64],
    normalization_factors: &RowMajorMatrix<f64>,
    all_zero: Option<&[bool]>,
) -> Result<Vec<f64>, DeseqError> {
    if base_mean.len() != base_var.len() {
        return Err(invalid_dimensions(
            "moments dispersion base statistics",
            base_mean.len(),
            base_var.len(),
        ));
    }
    if normalization_factors.n_rows() != base_mean.len() {
        return Err(invalid_dimensions(
            "moments dispersion normalization-factor rows",
            base_mean.len(),
            normalization_factors.n_rows(),
        ));
    }
    if let Some(all_zero) = all_zero
        && all_zero.len() != base_mean.len()
    {
        return Err(invalid_dimensions(
            "moments dispersion allZero",
            base_mean.len(),
            all_zero.len(),
        ));
    }
    let xim = normalization_factor_moments_xim(
        Offsets::PerCell(normalization_factors),
        normalization_factors.n_rows(),
        normalization_factors.n_cols(),
        all_zero,
    )?;
    moments_dispersion_estimates_with_xim(base_mean, base_var, xim)
}

pub(super) fn moments_dispersion_estimates_with_xim(
    base_mean: &[f64],
    base_var: &[f64],
    xim: f64,
) -> Result<Vec<f64>, DeseqError> {
    if base_mean.len() != base_var.len() {
        return Err(invalid_dimensions(
            "moments dispersion base statistics",
            base_mean.len(),
            base_var.len(),
        ));
    }
    if !xim.is_finite() || xim <= 0.0 {
        return Err(invalid_parameter(
            ErrorKind::Normalization,
            "moments dispersion normalization factor summary",
            Requirement::FiniteAndPositive,
        ));
    }
    let mut estimates = Vec::with_capacity(base_mean.len());
    for (gene, (mean, variance)) in base_mean
        .iter()
        .copied()
        .zip(base_var.iter().copied())
        .enumerate()
    {
        if mean > 0.0 {
            let inv_mean = mean.recip();
            let xim_mean = checked::try_mul(xim, mean)
                .nonfinite_at("moments dispersion xim mean", Some(gene))?;
            let centered = variance - xim_mean;
            if !centered.is_finite() {
                return Err(DeseqError::NonFiniteValue {
                    context: "moments dispersion centered variance".to_string(),
                    index: Some(gene),
                    value: centered,
                });
            }
            let inv_square = checked::try_mul(inv_mean, inv_mean)
                .nonfinite_at("moments dispersion inverse mean square", Some(gene))?;
            estimates.push(
                checked::try_mul(centered, inv_square)
                    .nonfinite_at("moments dispersion estimate", Some(gene))?,
            );
        } else {
            estimates.push(f64::NAN);
        }
    }
    Ok(estimates)
}

fn gene_wise_moments(
    input: &GeneWiseDispersionInput<'_>,
    scale: MomentsScale,
) -> Result<Vec<f64>, DeseqError> {
    if let MomentsScale::Fixed(xim) = scale {
        return moments_dispersion_estimates_with_xim(input.base_mean, input.base_var, xim);
    }
    match input.normalization_factors {
        Some(factors) => moments_dispersion_estimates_with_normalization_factors(
            input.base_mean,
            input.base_var,
            factors,
            Some(input.all_zero),
        ),
        None if scale == MomentsScale::SampleFactorColumnMeans => {
            let xim = normalization_factor_moments_xim(
                Offsets::PerSample(input.size_factors),
                input.counts.n_genes(),
                input.counts.n_samples(),
                Some(input.all_zero),
            )?;
            moments_dispersion_estimates_with_xim(input.base_mean, input.base_var, xim)
        }
        None => moments_dispersion_estimates(input.base_mean, input.base_var, input.size_factors),
    }
}

fn normalization_factor_moments_xim(
    factors: Offsets<'_>,
    genes: usize,
    samples: usize,
    all_zero: Option<&[bool]>,
) -> Result<f64, DeseqError> {
    let mut col_sums = vec![0.0; samples];
    let mut n_rows_used = 0_usize;
    for row in 0..genes {
        if all_zero.is_some_and(|flags| flags[row]) {
            continue;
        }
        for (sample, value) in factors.row(row)?.iter().copied().enumerate() {
            validate_normalization_factor_value(value, sample)?;
            checked_matrix_add_assign(
                &mut col_sums[sample],
                value,
                sample,
                "moments dispersion normalization-factor column sum",
            )?;
        }
        n_rows_used += 1;
    }
    if n_rows_used == 0 {
        return Err(DeseqError::InvalidCounts {
            reason: "no non-all-zero rows available for normalization-factor moments estimate"
                .to_string(),
        });
    }
    let mut inverse_col_mean_sum = 0.0;
    for (sample, sum) in col_sums.iter().copied().enumerate() {
        let col_mean = checked::try_div(sum, n_rows_used as f64).nonfinite_at(
            "moments dispersion normalization-factor column mean",
            Some(sample),
        )?;
        if !col_mean.is_finite() || col_mean <= 0.0 {
            return Err(invalid_parameter(
                ErrorKind::Normalization,
                format!("normalization-factor column mean at sample {sample}"),
                Requirement::FiniteAndPositive,
            ));
        }
        checked_matrix_add_assign(
            &mut inverse_col_mean_sum,
            col_mean.recip(),
            sample,
            "moments dispersion inverse normalization-factor mean sum",
        )?;
    }
    Ok(
        checked::try_div(inverse_col_mean_sum, samples as f64).nonfinite_at(
            "moments dispersion inverse normalization-factor mean",
            Some(0),
        )?,
    )
}

#[cfg(test)]
mod projection_tests {
    use super::*;
    use rcompat_numeric::math::dense::matmul;

    /// The projection as one product with the complete projection matrix.
    fn product(y: &RowMajorMatrix<f64>, design: &DesignMatrix) -> Vec<f64> {
        let samples = design.n_samples();
        let x = try_dense_from_row_major(design.matrix(), "design").unwrap();
        let transpose = design.matrix().as_slice().to_vec();
        let xt =
            DenseMatrix::from_column_major(design.n_coefficients(), samples, transpose).unwrap();
        let mut inverse = matmul(&xt, &x).unwrap();
        assert!(try_inverse_in_place(&mut inverse).unwrap());
        let hat = matmul(&matmul(&x, &inverse).unwrap(), &xt).unwrap();
        let fitted = matmul(&try_dense_from_row_major(y, "counts").unwrap(), &hat).unwrap();
        (0..y.n_rows())
            .flat_map(|gene| (0..samples).map(move |sample| (gene, sample)))
            .map(|cell| fitted[cell])
            .collect()
    }

    #[test]
    fn projection_equals_the_dense_product_bit_for_bit() {
        // Around the switch to fused products, the groups of four and the
        // blocks of 256 products.
        for samples in [4, 5, 6, 7, 9, 61, 255, 256, 257, 259, 515] {
            for genes in [1, 5, 6, 13] {
                let y = (0..genes * samples)
                    .map(|i| ((i * 7919 + i / 3 * 104_729) % 100_003) as f64 / 17.)
                    .collect();
                let y = RowMajorMatrix::from_row_major(genes, samples, y).unwrap();
                for covariate in [false, true] {
                    let rows = (0..samples)
                        .flat_map(|i| {
                            let group = f64::from(u8::from(i % 3 == 1));
                            let value = (i * 37 % 101) as f64 / 101. - 0.5;
                            [1., group].into_iter().chain(covariate.then_some(value))
                        })
                        .collect();
                    let coefficients = 2 + usize::from(covariate);
                    let design =
                        DesignMatrix::from_row_major(samples, coefficients, rows, None).unwrap();
                    let (distinct, _) = distinct_design_rows(&design).unwrap();
                    assert_eq!(distinct.len() == 2, !covariate);
                    let fitted = linear_model_mu(&y, &design).unwrap();
                    let bits =
                        |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
                    assert_eq!(
                        bits(fitted.as_slice()),
                        bits(&product(&y, &design)),
                        "{genes} genes, {samples} samples, covariate {covariate}"
                    );
                }
            }
        }
    }
}
