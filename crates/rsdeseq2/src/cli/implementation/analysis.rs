use super::*;
use crate::errors::{ErrorKind, missing_prerequisite};

pub(super) fn cli_normalized_counts(
    counts: &crate::matrix::CountMatrix,
    normalization_factors: Option<PathBuf>,
    size_factors: Option<PathBuf>,
    method: SizeFactorMethodArg,
    geometric_means: Option<PathBuf>,
    control_genes: Option<Vec<usize>>,
) -> Result<crate::matrix::RowMajorMatrix<f64>, DeseqError> {
    if let Some(path) = normalization_factors {
        if size_factors.is_some() {
            return Err(cli_conflicting_normalization_inputs());
        }
        let factors = read_cli_normalization_factors(path, counts)?;
        normalized_counts_with_factors(counts, &factors)
    } else if let Some(path) = size_factors {
        let size_factors = read_cli_size_factors(path, counts)?;
        normalized_counts(counts, &size_factors)
    } else {
        let geometric_means = read_cli_geometric_means(geometric_means, counts)?;
        let size_factors = estimate_size_factors_for_dataset(
            counts,
            method.into(),
            geometric_means.as_deref(),
            control_genes.as_deref(),
        )?;
        normalized_counts(counts, &size_factors)
    }
}

pub(super) fn cli_fit_output((fit, results): (DeseqFit, DeseqResults)) -> CliAnalysisOutput {
    CliAnalysisOutput {
        results,
        fit: Some(fit),
        refit: None,
        cooks: None,
        refit_plan: None,
    }
}

pub(super) fn cli_wald_replacement_output(output: CooksReplacementWaldOutput) -> CliAnalysisOutput {
    CliAnalysisOutput {
        results: output.results,
        fit: Some(output.original_fit),
        refit: output.refit_fit,
        cooks: None,
        refit_plan: Some(output.refit_plan),
    }
}

pub(super) fn cli_lrt_replacement_output(output: CooksReplacementLrtOutput) -> CliAnalysisOutput {
    CliAnalysisOutput {
        results: output.results,
        fit: Some(output.original_fit),
        refit: output.refit_fit,
        cooks: None,
        refit_plan: Some(output.refit_plan),
    }
}

pub(super) fn run_cli_model(
    builder: &DeseqBuilder,
    counts: &crate::matrix::CountMatrix,
    design: &crate::design::DesignMatrix,
    reduced_design: Option<&crate::design::DesignMatrix>,
    (target, contrast): (ResultTargetArgs, ContrastArgs),
    (min_replicates, warn_outliers_fraction): (Option<usize>, f64),
    (mode, table_only): (AnalysisModeArgs, bool),
) -> Result<CliAnalysisOutput, DeseqError> {
    let builder = &builder
        .clone()
        .cox_reid_determinant(mode.precision.determinant());
    if !matches!(mode.precision, PrecisionArg::Converged) {
        report_unscaled_covariates(design);
    }
    let factor_contrast = contrast.has_factor();
    let ResultTargetArgs {
        coefficient,
        coefficient_name,
        contrast: numeric_contrast,
    } = target;
    let ContrastArgs {
        contrast_name,
        contrast_positive,
        contrast_negative,
        contrast_positive_weight,
        contrast_negative_weight,
        contrast_factor,
        contrast_numerator,
        contrast_denominator,
        contrast_reference,
        contrast_sample_levels,
    } = contrast;
    let spec;
    let character;
    let levels;
    let column = if let Some(contrast) = &numeric_contrast {
        ResultColumn::Numeric(contrast)
    } else if let Some(contrast_name) = contrast_name {
        spec = ContrastSpec::coefficient_name(contrast_name);
        ResultColumn::Spec(&spec)
    } else if contrast_positive.is_some() || contrast_negative.is_some() {
        spec = ContrastSpec::list_with_values(
            contrast_positive.unwrap_or_default(),
            contrast_negative.unwrap_or_default(),
            contrast_positive_weight,
            contrast_negative_weight,
        );
        ResultColumn::Spec(&spec)
    } else if factor_contrast {
        let factor_inputs = usize::from(contrast_factor.is_some())
            + usize::from(contrast_numerator.is_some())
            + usize::from(contrast_denominator.is_some());
        let factor = contrast_factor.ok_or_else(|| DeseqError::InvalidDimensions {
            context: "factor-level contrast inputs".to_string(),
            expected: 3,
            actual: factor_inputs,
        })?;
        let numerator = contrast_numerator.ok_or_else(|| DeseqError::InvalidDimensions {
            context: "factor-level contrast inputs".to_string(),
            expected: 3,
            actual: factor_inputs,
        })?;
        let denominator = contrast_denominator.ok_or_else(|| DeseqError::InvalidDimensions {
            context: "factor-level contrast inputs".to_string(),
            expected: 3,
            actual: factor_inputs,
        })?;
        let path = contrast_sample_levels.ok_or_else(|| {
            missing_prerequisite(
                ErrorKind::Options,
                "factor-level results contrast",
                "--contrast-sample-levels",
            )
        })?;
        levels = align_sample_levels_to_samples(
            &read_sample_levels_tsv(path)?,
            counts.sample_names().ok_or_else(|| {
                missing_prerequisite(
                    ErrorKind::Options,
                    "aligning sample levels",
                    "count sample names",
                )
            })?,
        )?;
        character = match contrast_reference {
            Some(reference) => {
                ResultsContrast::character_with_reference(factor, numerator, denominator, reference)
            }
            None => ResultsContrast::character(factor, numerator, denominator),
        };
        ResultColumn::Results {
            contrast: &character,
            sample_levels: Some(&levels),
            model_frame: None,
        }
    } else {
        ResultColumn::Coefficient(match (coefficient, coefficient_name) {
            (Some(coefficient), None) => coefficient,
            (None, Some(name)) => resolve_coefficient_index(design, &name)?,
            (None, None) => default_cli_coefficient(design)?,
            (Some(_), Some(_)) => return Err(invariant("checked above")),
        })
    };
    let replacement = cli_replacement_options(design, min_replicates)?;
    let mut request = Analysis::new(counts, design)
        .replacement(Replacement::Off)
        .means(MeanModel::GlmMu)
        .precision(mode.precision.into())
        .log_probabilities(mode.log_probabilities)
        .result(column);
    if let Some(reduced_design) = reduced_design {
        request = request.lrt(reduced_design);
    }
    if let Some(options) = &replacement {
        request = request.cooks_replacement(options);
    }
    let table_only = table_only && replacement.is_some() && !mode.log_probabilities;
    let output = if table_only {
        builder.run_selected_refit(&request)?
    } else {
        builder.run(&request)?
    };
    report_fit_diagnostics(counts, design, &output, warn_outliers_fraction)?;
    if table_only {
        let results = match output {
            RunOutput::Replacement(CooksReplacementTestOutput::Wald(output)) => output.results,
            RunOutput::Replacement(CooksReplacementTestOutput::Lrt(output)) => output.results,
            _ => {
                return Err(invariant(
                    "replacement run should return replacement results",
                ));
            }
        };
        return Ok(CliAnalysisOutput {
            results,
            fit: None,
            refit: None,
            cooks: None,
            refit_plan: None,
        });
    }
    match (output, reduced_design.is_some()) {
        (RunOutput::Results { fit, results }, _) => Ok(cli_fit_output((fit, results))),
        (RunOutput::Replacement(CooksReplacementTestOutput::Wald(output)), false) => {
            Ok(cli_wald_replacement_output(output))
        }
        (RunOutput::Replacement(CooksReplacementTestOutput::Lrt(output)), true) => {
            Ok(cli_lrt_replacement_output(output))
        }
        (_, false) => Err(invariant("Wald CLI run should return Wald results")),
        (_, true) => Err(invariant("LRT CLI run should return LRT results")),
    }
}

pub(super) fn validate_cli_result_target(
    kind: &str,
    target: &ResultTargetArgs,
    contrast: &ContrastArgs,
) -> Result<(), DeseqError> {
    let provided = usize::from(target.coefficient.is_some())
        + usize::from(target.coefficient_name.is_some())
        + usize::from(target.contrast.is_some())
        + usize::from(contrast.contrast_name.is_some())
        + usize::from(contrast.contrast_positive.is_some() || contrast.contrast_negative.is_some())
        + usize::from(contrast.has_factor());
    if provided > 1 {
        return Err(DeseqError::InvalidDimensions {
            context: format!("{kind} coefficient and contrast inputs"),
            expected: 1,
            actual: provided,
        });
    }
    Ok(())
}

pub(super) fn configure_cli_results(
    mut builder: DeseqBuilder,
    counts: &crate::matrix::CountMatrix,
    normalization: NormalizationArgs,
    filtering: ResultFilteringArgs,
) -> Result<DeseqBuilder, DeseqError> {
    builder = apply_cli_result_options(
        builder,
        filtering.disable_cooks_cutoff,
        filtering.cooks_cutoff,
        filtering.disable_independent_filtering,
        filtering.independent_filtering_alpha,
        filtering.independent_filtering_theta,
    )?;
    builder = apply_cli_normalization_inputs(
        builder,
        counts,
        normalization.normalization_factors,
        normalization.size_factors,
    )?;
    builder = apply_cli_size_factor_controls(
        builder,
        counts,
        normalization.geometric_means,
        normalization.control_genes,
    )?;
    if let Some(path) = normalization.observation_weights {
        builder = builder.observation_weights(read_cli_observation_weights(path, counts)?);
    }
    Ok(builder)
}

pub(super) struct PriorFiles {
    pub(super) dispersions: PathBuf,
    pub(super) base_mean: PathBuf,
    pub(super) trend: PathBuf,
}

pub(super) fn cli_supplied_beta_prior(
    counts: &crate::matrix::CountMatrix,
    design: ExpandedModelBetaPriorDesignInput<'_>,
    files: PriorFiles,
    normalization: NormalizationArgs,
    (target, contrast): (ResultTargetArgs, ContrastArgs),
    replacement: Option<CooksReplacementOptions>,
    mode: AnalysisModeArgs,
) -> Result<CliAnalysisOutput, DeseqError> {
    use crate::core::{ExpandedDesign, SuppliedBetaPrior};
    use crate::normalization::Offsets;

    let NormalizationArgs {
        normalization_factors,
        size_factors,
        observation_weights,
        method,
        geometric_means,
        control_genes,
        ..
    } = normalization;
    let ResultTargetArgs {
        coefficient,
        coefficient_name,
        contrast: numeric_contrast,
    } = target;
    if normalization_factors.is_some() && size_factors.is_some() {
        return Err(cli_conflicting_normalization_inputs());
    }
    let dispersions = read_cli_gene_numeric(files.dispersions, counts, "beta-prior dispersion")?;
    let base_mean = read_cli_gene_numeric(files.base_mean, counts, "beta-prior baseMean")?;
    let disp_fit = read_cli_gene_numeric(files.trend, counts, "beta-prior dispFit")?;
    let weights = observation_weights
        .map(|path| read_cli_observation_weights(path, counts))
        .transpose()?;
    let standard = design.standard_design;
    let contrast = cli_beta_prior_numeric_contrast(standard, numeric_contrast, contrast)?;
    let target = match (coefficient, coefficient_name, contrast.as_deref()) {
        (Some(index), None, None) => ResultColumn::Coefficient(index),
        (None, Some(name), None) => {
            ResultColumn::Coefficient(resolve_coefficient_index(standard, &name)?)
        }
        (None, None, None) => ResultColumn::Coefficient(default_cli_coefficient(standard)?),
        (None, None, Some(values)) => ResultColumn::Numeric(values),
        _ => return Err(invariant("checked above")),
    };

    let factors;
    let samples;
    let offsets = if let Some(path) = normalization_factors {
        factors = read_cli_normalization_factors(path, counts)?;
        Offsets::PerCell(&factors)
    } else {
        samples = if let Some(path) = size_factors {
            read_cli_size_factors(path, counts)?
        } else {
            let geometric_means = read_cli_geometric_means(geometric_means, counts)?;
            estimate_size_factors_for_dataset(
                counts,
                method.into(),
                geometric_means.as_deref(),
                control_genes.as_deref(),
            )?
        };
        Offsets::PerSample(&samples)
    };
    let options = BetaPriorRefitOptions::default();
    let mut analysis = Analysis::expanded_beta_prior(
        counts,
        ExpandedDesign::Matrices(design),
        SuppliedBetaPrior {
            offsets,
            weights: weights.as_ref(),
            dispersions: &dispersions,
            base_mean: &base_mean,
            dispersion_trend: &disp_fit,
            options: &options,
        },
    )
    .result(target)
    .precision(mode.precision.into())
    .log_probabilities(mode.log_probabilities);
    if let Some(options) = &replacement {
        analysis = analysis.cooks_replacement(options);
    }
    let RunOutput::BetaPrior(output) = DeseqBuilder::new().run(&analysis)? else {
        return Err(invariant(
            "supplied beta-prior Wald CLI run should return beta-prior results",
        ));
    };
    Ok(CliAnalysisOutput {
        results: output.results,
        fit: None,
        refit: None,
        cooks: output.fit.cooks,
        refit_plan: output.refit_plan,
    })
}

pub(super) fn cli_beta_prior_factor_design(
    counts: &crate::matrix::CountMatrix,
    standard_design: &crate::design::DesignMatrix,
    factor: &str,
    reference: &str,
    sample_levels: PathBuf,
) -> Result<crate::design::ExpandedFactorDesign, DeseqError> {
    let sample_levels = align_sample_levels_to_samples(
        &read_sample_levels_tsv(sample_levels)?,
        counts.sample_names().ok_or_else(|| {
            missing_prerequisite(
                ErrorKind::Options,
                "aligning beta-prior sample levels",
                "count sample names",
            )
        })?,
    )?;
    let generated_design = expanded_factor_design(factor, &sample_levels, reference)?;
    if &generated_design.standard_design != standard_design {
        return Err(DeseqError::InvalidOptions {
            reason:
                "reported --design does not match the beta-prior factor design generated from sample levels"
                    .to_string(),
        });
    }
    Ok(generated_design)
}

pub(super) fn cli_beta_prior_additive_design(
    counts: &crate::matrix::CountMatrix,
    standard_design: &crate::design::DesignMatrix,
    factor_names: &[String],
    references: &[String],
    sample_level_paths: &[PathBuf],
    numeric_names: &[String],
    numeric_value_paths: &[PathBuf],
) -> Result<crate::design::ExpandedAdditiveFactorDesign, DeseqError> {
    if factor_names.len() != references.len() || factor_names.len() != sample_level_paths.len() {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior additive factor inputs".to_string(),
            expected: factor_names.len(),
            actual: references.len().max(sample_level_paths.len()),
        });
    }
    if numeric_names.len() != numeric_value_paths.len() {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior additive numeric inputs".to_string(),
            expected: numeric_names.len(),
            actual: numeric_value_paths.len(),
        });
    }
    let sample_names = counts.sample_names().ok_or_else(|| {
        missing_prerequisite(
            ErrorKind::Options,
            "aligning beta-prior additive sample levels",
            "count sample names",
        )
    })?;
    let sample_levels = sample_level_paths
        .iter()
        .map(|path| align_sample_levels_to_samples(&read_sample_levels_tsv(path)?, sample_names))
        .collect::<Result<Vec<_>, _>>()?;
    let factors = factor_names
        .iter()
        .zip(sample_levels.iter())
        .zip(references.iter())
        .map(|((factor, sample_levels), reference)| ExpandedFactorSpec {
            factor,
            sample_levels,
            reference,
            levels: None,
        })
        .collect::<Vec<_>>();
    let numeric_values = numeric_value_paths
        .iter()
        .zip(numeric_names.iter())
        .map(|(path, name)| {
            align_sample_numeric_values_to_samples(
                &read_labeled_sample_numeric_tsv(
                    path,
                    &format!("beta-prior additive numeric covariate {name}"),
                )?,
                sample_names,
                &format!("beta-prior additive numeric covariate {name}"),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let numeric_covariates = numeric_names
        .iter()
        .zip(numeric_values.iter())
        .map(|(name, values)| ExpandedNumericSpec { name, values })
        .collect::<Vec<_>>();
    let generated_design = if numeric_covariates.is_empty() {
        expanded_additive_factor_design(&factors)?
    } else {
        expanded_additive_design(&factors, &numeric_covariates)?
    };
    if &generated_design.standard_design != standard_design {
        return Err(DeseqError::InvalidOptions {
            reason:
                "reported --design does not match the beta-prior additive design generated from sample levels"
                    .to_string(),
        });
    }
    Ok(generated_design)
}

pub(super) fn cli_beta_prior_numeric_contrast(
    design: &crate::design::DesignMatrix,
    contrast: Option<Vec<f64>>,
    options: ContrastArgs,
) -> Result<Option<Vec<f64>>, DeseqError> {
    let ContrastArgs {
        contrast_name,
        contrast_positive,
        contrast_negative,
        contrast_positive_weight,
        contrast_negative_weight,
        ..
    } = options;
    if let Some(contrast) = contrast {
        return Ok(Some(contrast));
    }
    if let Some(contrast_name) = contrast_name {
        return resolve_contrast(design, &ContrastSpec::coefficient_name(contrast_name)).map(Some);
    }
    if contrast_positive.is_some() || contrast_negative.is_some() {
        let contrast = ContrastSpec::list_with_values(
            contrast_positive.unwrap_or_default(),
            contrast_negative.unwrap_or_default(),
            contrast_positive_weight,
            contrast_negative_weight,
        );
        return resolve_contrast(design, &contrast).map(Some);
    }
    Ok(None)
}

pub(super) fn parse_cli_coefficient_groups(
    raw: &str,
    n_coefficients: usize,
    n_expanded_coefficients: usize,
) -> Result<Vec<Vec<usize>>, DeseqError> {
    let groups = raw
        .split('|')
        .map(|group| {
            let indices = group
                .split(',')
                .map(|value| {
                    let value = value.trim();
                    value
                        .parse::<usize>()
                        .map_err(|_| DeseqError::InvalidOptions {
                            reason: format!("invalid coefficient group index '{value}'"),
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;
            if indices.is_empty() {
                return Err(DeseqError::InvalidOptions {
                    reason: "coefficient groups must not contain empty groups".to_string(),
                });
            }
            if let Some(index) = indices
                .iter()
                .copied()
                .find(|index| *index >= n_expanded_coefficients)
            {
                return Err(DeseqError::InvalidOptions {
                    reason: format!(
                        "coefficient group index {index} is outside the expanded design columns"
                    ),
                });
            }
            Ok(indices)
        })
        .collect::<Result<Vec<_>, DeseqError>>()?;
    if groups.len() != n_coefficients {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior coefficient groups".to_string(),
            expected: n_coefficients,
            actual: groups.len(),
        });
    }
    let mut seen = HashSet::new();
    if let Some(index) = groups
        .iter()
        .flatten()
        .copied()
        .find(|index| !seen.insert(*index))
    {
        return Err(DeseqError::InvalidOptions {
            reason: format!("coefficient group index {index} appears more than once"),
        });
    }
    Ok(groups)
}

/// Replacement options for a CLI run: DESeq2's default cutoff for `design`
/// with the requested minimum, or `None` for `--min-replicates-for-replace inf`.
///
/// The replacement path runs even when no design row reaches the minimum, so
/// the replacement sidecars are always written; the results then equal a run
/// without replacement.
pub(super) fn cli_replacement_options(
    design: &crate::design::DesignMatrix,
    min_replicates: Option<usize>,
) -> Result<Option<CooksReplacementOptions>, DeseqError> {
    let Some(n) = min_replicates else {
        return Ok(None);
    };
    Ok(
        CooksReplacementOptions::deseq2_default(design.n_samples(), design.n_coefficients())?.map(
            |mut options| {
                options.min_replicates = n;
                options
            },
        ),
    )
}

/// Warn before fitting when the units of the covariates spoil the design.
pub(super) fn report_unscaled_covariates(design: &crate::design::DesignMatrix) {
    let Some(found) = crate::diagnostics::unscaled_covariates(design) else {
        return;
    };
    let names: Vec<String> = found
        .columns
        .iter()
        .map(|&column| match design.coefficient_names() {
            Some(names) => names[column].clone(),
            None => format!("column {}", column + 1),
        })
        .collect();
    eprintln!(
        "warning: the design is badly conditioned (condition number {:.0}; {:.0} with centred and \
         scaled covariates), so genes may not converge. Centre and scale {}, or use --precision \
         converged. Scaling does not change the tests of the other coefficients.",
        found.condition_number,
        found.standardized_condition_number,
        names.join(", ")
    );
}

/// Print the diagnostics DESeq2 1.54.2 reports after fitting
/// (`docs/provenance/specs/deseq2_1542_additions.md`) to standard error.
pub(super) fn report_fit_diagnostics(
    counts: &crate::matrix::CountMatrix,
    design: &crate::design::DesignMatrix,
    output: &RunOutput,
    fraction: f64,
) -> Result<(), DeseqError> {
    if let Some(cooks) = &output.original_fit().cooks {
        let rows = crate::cooks::outlier_rows(
            counts,
            cooks,
            crate::results::default_cooks_cutoff(design.n_samples(), design.n_coefficients())?,
        )?;
        if rows.exceeds(fraction) {
            eprintln!(
                "warning: {} of {} genes with non-zero counts have a sample with a large Cook's \
                 distance, more than --warn-outliers-fraction {fraction}. Check for problem samples, \
                 or model the extra variation; replacement only covers design groups of at least \
                 seven samples.",
                rows.outlier, rows.nonzero
            );
        }
    }
    if let Some(results) = output.results() {
        let fitted = results.rows.iter().filter(|row| row.converged.is_some());
        let (genes, failed) = fitted.fold((0_usize, 0_usize), |(genes, failed), row| {
            (
                genes + 1,
                failed + usize::from(row.converged == Some(false)),
            )
        });
        if failed > 0 {
            eprintln!(
                "warning: {failed} of {genes} genes did not converge (converged = FALSE); their \
                 statistics can be wrong. Centre and scale numeric covariates, or use --precision \
                 converged."
            );
        }
    }
    if let Some(rows) = output.original_fit().overshot_dispersion_rows()
        && !rows.is_empty()
    {
        eprintln!(
            "warning: the dispersion search of {} genes stopped at its lower bound, far below their \
             own estimates, as DESeq2's does. Their standard errors are too small. They have a \
             dispersion near 1e-8 in the results; check them with --precision converged.",
            rows.len()
        );
    }
    if design.n_samples() > 50 && design.n_coefficients() <= 2 {
        eprintln!(
            "note: the design has {} samples but only {} coefficient(s). With many samples, \
             technical variation such as batch or sequencing depth is usually worth adding to \
             the design.",
            design.n_samples(),
            design.n_coefficients()
        );
    }
    Ok(())
}
