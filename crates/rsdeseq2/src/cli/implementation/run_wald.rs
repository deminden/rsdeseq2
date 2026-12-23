use super::*;

// Execute the Wald command after output staging.
pub(super) fn run_wald(args: WaldArgs) -> Result<(), DeseqError> {
    let WaldArgs {
        counts,
        design,
        normalization,
        target,
        beta_prior,
        contrast,
        test,
        filtering,
        mut outputs,
        mode,
    } = args;
    let counts = read_count_matrix_tsv(counts)?;
    let design = read_cli_design_matrix(design, &counts)?;
    let prior_normalization = (beta_prior.supplied_count() > 0).then(|| normalization.clone());
    let min_replicates = filtering.min_replicates_for_replace.0;
    let warn_outliers_fraction = filtering.warn_outliers_fraction;
    check_replacement_outputs(&outputs, &design, min_replicates)?;
    let builder = wald_builder(&counts, normalization, test, filtering)?;
    validate_cli_result_target("Wald", &target, &contrast)?;
    let analysis = if let Some(normalization) = prior_normalization {
        run_supplied_beta_prior(
            &counts,
            &design,
            beta_prior,
            normalization,
            (target, contrast),
            cli_replacement_options(&design, min_replicates)?,
            mode,
        )?
    } else {
        run_cli_model(
            &builder,
            &counts,
            &design,
            None,
            (target, contrast),
            (min_replicates, warn_outliers_fraction),
            (mode, outputs.table_only()),
        )?
    };
    write_cli_analysis_outputs(outputs, &counts, &analysis)
}

pub(super) fn wald_builder(
    counts: &crate::matrix::CountMatrix,
    normalization: NormalizationArgs,
    test: WaldTestArgs,
    filtering: ResultFilteringArgs,
) -> Result<DeseqBuilder, DeseqError> {
    let mut builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .size_factor_method(normalization.method.into())
        .fit_type(normalization.fit_type.into())
        .wald_lfc_threshold(test.lfc_threshold, test.alternative.into());
    builder = apply_cli_wald_t_options(
        builder,
        counts,
        test.use_t,
        test.t_degrees_of_freedom,
        test.t_degrees_of_freedom_file,
    )?;
    configure_cli_results(builder, counts, normalization, filtering)
}

fn run_supplied_beta_prior(
    counts: &crate::matrix::CountMatrix,
    design: &crate::design::DesignMatrix,
    beta_prior: BetaPriorArgs,
    normalization: NormalizationArgs,
    (target, contrast): (ResultTargetArgs, ContrastArgs),
    replacement: Option<CooksReplacementOptions>,
    mode: AnalysisModeArgs,
) -> Result<CliAnalysisOutput, DeseqError> {
    let beta_prior_inputs = beta_prior.supplied_count();
    let BetaPriorArgs {
        beta_prior_expanded_design,
        beta_prior_coefficient_groups,
        beta_prior_dispersions,
        beta_prior_base_mean,
        beta_prior_disp_fit,
        beta_prior_factor,
        beta_prior_reference,
        beta_prior_sample_levels,
        beta_prior_additive_factors,
        beta_prior_additive_references,
        beta_prior_additive_sample_levels,
        beta_prior_additive_numeric,
        beta_prior_additive_numeric_values,
    } = beta_prior;
    let beta_prior_matrix_inputs =
        beta_prior_expanded_design.is_some() || beta_prior_coefficient_groups.is_some();
    let beta_prior_factor_inputs = beta_prior_factor.is_some()
        || beta_prior_reference.is_some()
        || beta_prior_sample_levels.is_some();
    let beta_prior_additive_inputs = beta_prior_additive_factors.is_some()
        || beta_prior_additive_references.is_some()
        || beta_prior_additive_sample_levels.is_some()
        || beta_prior_additive_numeric.is_some()
        || beta_prior_additive_numeric_values.is_some();
    let beta_prior_design_routes = [
        beta_prior_matrix_inputs,
        beta_prior_factor_inputs,
        beta_prior_additive_inputs,
    ]
    .into_iter()
    .filter(|present| *present)
    .count();
    if beta_prior_design_routes > 1 {
        return Err(DeseqError::InvalidOptions {
            reason:
                "beta-prior expanded matrix, one-factor, and additive-factor inputs are mutually exclusive"
                    .to_string(),
        });
    }
    if beta_prior_matrix_inputs && beta_prior_inputs != 5 {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior expanded Wald inputs".to_string(),
            expected: 5,
            actual: beta_prior_inputs,
        });
    }
    if beta_prior_factor_inputs && beta_prior_inputs != 6 {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior factor Wald inputs".to_string(),
            expected: 6,
            actual: beta_prior_inputs,
        });
    }
    if beta_prior_additive_inputs {
        let additive_common_inputs = [
            beta_prior_dispersions.is_some(),
            beta_prior_base_mean.is_some(),
            beta_prior_disp_fit.is_some(),
        ]
        .into_iter()
        .filter(|present| *present)
        .count();
        let additive_factor_inputs = [
            beta_prior_additive_factors.is_some(),
            beta_prior_additive_references.is_some(),
            beta_prior_additive_sample_levels.is_some(),
        ]
        .into_iter()
        .filter(|present| *present)
        .count();
        let additive_numeric_inputs = [
            beta_prior_additive_numeric.is_some(),
            beta_prior_additive_numeric_values.is_some(),
        ]
        .into_iter()
        .filter(|present| *present)
        .count();
        if additive_common_inputs != 3
            || matches!(additive_factor_inputs, 1 | 2)
            || additive_numeric_inputs == 1
            || additive_factor_inputs + additive_numeric_inputs == 0
        {
            return Err(DeseqError::InvalidDimensions {
                context: "beta-prior additive-factor Wald inputs".to_string(),
                expected: 3,
                actual: additive_common_inputs,
            });
        }
    }
    if beta_prior_additive_inputs && beta_prior_inputs < 5 {
        return Err(DeseqError::InvalidDimensions {
            context: "beta-prior additive-factor Wald inputs".to_string(),
            expected: 5,
            actual: beta_prior_inputs,
        });
    }
    if contrast.has_factor() {
        return Err(DeseqError::InvalidOptions {
            reason:
                "beta-prior expanded Wald CLI currently accepts coefficient, named, list, or numeric contrasts"
                    .to_string(),
        });
    }
    let (expanded_design, coefficient_groups) = if beta_prior_factor_inputs {
        let generated = cli_beta_prior_factor_design(
            counts,
            design,
            &required(beta_prior_factor, "--beta-prior-factor")?,
            &required(beta_prior_reference, "--beta-prior-reference")?,
            required(beta_prior_sample_levels, "--beta-prior-sample-levels")?,
        )?;
        (generated.expanded_design, generated.coefficient_groups)
    } else if beta_prior_additive_inputs {
        let generated = cli_beta_prior_additive_design(
            counts,
            design,
            beta_prior_additive_factors.as_deref().unwrap_or_default(),
            beta_prior_additive_references
                .as_deref()
                .unwrap_or_default(),
            beta_prior_additive_sample_levels
                .as_deref()
                .unwrap_or_default(),
            beta_prior_additive_numeric.as_deref().unwrap_or_default(),
            beta_prior_additive_numeric_values
                .as_deref()
                .unwrap_or_default(),
        )?;
        (generated.expanded_design, generated.coefficient_groups)
    } else {
        let expanded = read_cli_design_matrix(
            required(beta_prior_expanded_design, "--beta-prior-expanded-design")?,
            counts,
        )?;
        let groups = parse_cli_coefficient_groups(
            &required(
                beta_prior_coefficient_groups,
                "--beta-prior-coefficient-groups",
            )?,
            design.n_coefficients(),
            expanded.n_coefficients(),
        )?;
        (expanded, groups)
    };

    cli_supplied_beta_prior(
        counts,
        ExpandedModelBetaPriorDesignInput {
            expanded_design: &expanded_design,
            standard_design: design,
            coefficient_groups: &coefficient_groups,
        },
        PriorFiles {
            dispersions: required(beta_prior_dispersions, "--beta-prior-dispersions")?,
            base_mean: required(beta_prior_base_mean, "--beta-prior-base-mean")?,
            trend: required(beta_prior_disp_fit, "--beta-prior-disp-fit")?,
        },
        normalization,
        (target, contrast),
        replacement,
        mode,
    )
}

// Catch explicitly requested controls before reserving output paths or opening
// a degrees-of-freedom file. Supplied priors use a separate fixed test.
pub(super) fn validate_supplied_prior_options(args: &WaldArgs) -> Result<(), DeseqError> {
    let test = &args.test;
    let filter = &args.filtering;
    let outputs = &args.outputs;
    let flag = if test.lfc_threshold != 0.0 {
        "--lfc-threshold"
    } else if !matches!(test.alternative, WaldAlternativeArg::GreaterAbs) {
        "--alternative"
    } else if test.use_t {
        "--use-t"
    } else if test.t_degrees_of_freedom.is_some() {
        "--t-degrees-of-freedom"
    } else if test.t_degrees_of_freedom_file.is_some() {
        "--t-degrees-of-freedom-file"
    } else if filter.independent_filtering_alpha.is_some() {
        "--independent-filtering-alpha"
    } else if filter.independent_filtering_theta.is_some() {
        "--independent-filtering-theta"
    } else if outputs.independent_filter_metadata_output.is_some() {
        "--independent-filter-metadata-output"
    } else if outputs.independent_filter_num_rej_output.is_some() {
        "--independent-filter-num-rej-output"
    } else if outputs.independent_filter_lowess_output.is_some() {
        "--independent-filter-lowess-output"
    } else {
        return Ok(());
    };
    Err(crate::errors::invalid_options(format!(
        "{flag} is unsupported with supplied beta-prior inputs"
    )))
}
