//! Common public imports for users of the `rsdeseq2` crate.
//!
//! Use [`DeseqBuilder::run`] with [`Analysis`] to fit a matrix design,
//! and [`DeseqFit::results_for_request`] with [`ResultRequest`] to query
//! a stored fit. Use [`SizeFactorOptions`], [`DispersionFitInput`],
//! [`GlmInput`] and [`Offsets`] to call individual stages.
//!
//! The prelude still re-exports compatibility methods and low-level helpers.
//! Their availability here does not imply a 1.0 stability commitment.

pub use crate::contrasts::{
    ContrastCounts, ContrastSpec, ContrastZeroPolicy, FactorLevelContrast, ResolvedResultsContrast,
    ResultsContrast, ResultsContrastAllZero, contrast_all_zero_factor_levels,
    contrast_all_zero_numeric, factor_level_contrast_from_model_frame, resolve_coefficient_index,
    resolve_contrast, resolve_results_contrast,
};
pub use crate::cooks::{
    CooksOutput, CooksRefitPlan, CooksReplacementMetadata, CooksReplacementMetadataEntry,
    CooksReplacementOptions, CooksReplacementOutput, calculate_cooks_distance,
    max_cooks_after_replacement_refit, prepare_cooks_replacement_refit, record_max_cooks,
    replace_outlier_counts, robust_method_of_moments_dispersion, samples_for_cooks,
};
pub use crate::core::{
    Analysis, BetaPriorRunOutput, CooksReplacementLrtOutput, CooksReplacementTestOutput,
    CooksReplacementWaldOutput, CountMatrix, CountsSummary, DEFAULT_FAST_VST_NSUB, DeseqBuilder,
    DeseqFit, DesignInput, DispersionRequest, ExpandedDesign, FastVstGlmMuMetadata,
    FastVstGlmMuOutput, FrozenRlogGlmMuMetadata, FrozenRlogGlmMuOutput, MeanModel, Replacement,
    ResultColumn, RlogDesignMode, RlogGlmMuMetadata, RlogGlmMuOutput, RunOutput, Stage,
    SuppliedBetaPrior, TestRequest, VstFullDataReason, VstGlmMuMetadata, VstGlmMuOutput,
    VstTrendSource,
};
pub use crate::design::{
    DesignMatrix, DesignOrigin, ExpandedAdditiveFactorDesign, ExpandedFactorDesign,
    ExpandedFactorInteractionSpec, ExpandedFactorNumericInteractionSpec, ExpandedFactorSpec,
    ExpandedFormulaDesignWithOffsets, ExpandedNumericInteractionSpec, ExpandedNumericSpec,
    FormulaFactorColumn, FormulaModelFrame, FormulaNumericColumn, ResolvedFormulaFactorReference,
    ResolvedFormulaNumericCovariate, expanded_additive_design,
    expanded_additive_design_with_all_interactions, expanded_additive_design_with_interactions,
    expanded_additive_factor_design, expanded_factor_design, expanded_formula_design,
    expanded_formula_design_from_model_frame, expanded_formula_design_with_offsets,
    expanded_formula_design_with_offsets_from_model_frame,
};
pub use crate::diagnostics::{
    Deseq2McolsDiagnosticColumn, Deseq2McolsDiagnosticValues, Deseq2McolsDiagnostics,
    Deseq2McolsDiagnosticsDataFrame, DiagnosticSummary,
};
pub use crate::dispersion::{
    DispersionFitInput, DispersionLineSearchOutput, DispersionPrior, DispersionPriorVarianceOutput,
    DispersionTrendFit, GeneWiseDispersionFitMethod, GeneWiseDispersionInput,
    GeneWiseDispersionOptions, GeneWiseDispersionOutput, LocalDispersionTrend,
    LocalDispersionTrendFit, LocalDispersionTrendOptions, MapDispersionInput, MapDispersionOptions,
    MapDispersionOutput, MeanDispersionTrend, MeanDispersionTrendFit, MeanDispersionTrendOptions,
    ParametricDispersionTrend, ParametricDispersionTrendFit, ParametricDispersionTrendOptions,
    cox_reid_adjustment, cox_reid_adjustment_derivative, cox_reid_adjustment_derivative_weighted,
    cox_reid_adjustment_second_derivative, cox_reid_adjustment_second_derivative_weighted,
    cox_reid_adjustment_weighted, design_uses_linear_dispersion_means, dispersion_log_posterior,
    dispersion_log_posterior_derivative, dispersion_log_posterior_derivative_with_prior,
    dispersion_log_posterior_derivative_with_prior_and_weights,
    dispersion_log_posterior_second_derivative,
    dispersion_log_posterior_second_derivative_with_prior,
    dispersion_log_posterior_second_derivative_with_prior_and_weights,
    dispersion_log_posterior_with_prior, dispersion_log_posterior_with_prior_and_weights,
    dispersion_nb_log_likelihood_kernel, dispersion_nb_log_likelihood_kernel_derivative,
    dispersion_nb_log_likelihood_kernel_derivative_weighted,
    dispersion_nb_log_likelihood_kernel_second_derivative,
    dispersion_nb_log_likelihood_kernel_second_derivative_weighted,
    dispersion_nb_log_likelihood_kernel_weighted, dispersion_prior_derivative,
    dispersion_prior_log_density, dispersion_prior_second_derivative, estimate_dispersion_prior,
    estimate_dispersion_prior_variance, estimate_dispersion_trend,
    estimate_gene_wise_dispersions_auto, estimate_gene_wise_dispersions_glm_mu,
    estimate_gene_wise_dispersions_linear_mu, estimate_low_df_prior_variance,
    estimate_map_dispersions, fit_dispersion_trend, fit_local_dispersion_trend,
    fit_mean_dispersion_trend, fit_parametric_dispersion_trend, grid_search_dispersion,
    initial_dispersion_estimates, line_search_dispersion, linear_model_mu, local_trend_use_for_fit,
    log_dispersion_residuals_above_min, mad_squared, map_dispersion_initial_value,
    map_dispersion_outlier, mean_trend_use_for_fit, mean_trend_use_for_mean,
    moments_dispersion_estimates, moments_dispersion_estimates_with_normalization_factors,
    parametric_trend_use_for_fit, rough_dispersion_estimates,
};
pub use crate::errors::{DeseqError, ErrorKind};
pub use crate::glm::{
    BetaPriorGlmFit, BetaPriorRefitOptions, BetaPriorVarianceMethod, BetaPriorVarianceOptions,
    ContrastInference, ContrastProjection, ContrastZeroRule, CovarianceView,
    ExpandedModelBetaPriorDesignInput, ExpandedModelBetaPriorGlmFit, GlmInput, InferenceEstimates,
    IrlsOptions, IrlsSolver, LrtOutput, NbinomGlmFit, NormalShrinkageRows,
    ObservationWeightOptions, ObservationWeights, OptimFallbackRows, PreparedContrastView,
    WaldAlternative, WaldContrastOutput, WaldDegreesOfFreedom, WaldOutput, WaldPvalueType,
    WaldTestOptions, average_expanded_model_coefficients, average_expanded_model_covariances,
    beta_prior_variance_to_ridge_lambda, collapse_expanded_model_fit, estimate_beta,
    estimate_beta_prior_variance, expanded_model_group_contrast,
    fit_expanded_glms_with_estimated_beta_prior, fit_fixed_dispersion_glm,
    fit_glms_with_beta_prior, fit_glms_with_estimated_beta_prior, fit_intercept_only_glm, fit_irls,
    fit_with_dispersion, lrt_pvalues_from_statistics, lrt_test, match_upper_quantile_for_variance,
    match_weighted_upper_quantile_for_variance, nbinom_log_likelihood,
    nbinom_log_likelihood_matrix, nbinom_log_likelihood_weighted, nbinom_log_pmf,
    nbinom_negative_twice_log_likelihood, optim_fallback_rows, preprocess_observation_weights,
    preprocess_observation_weights_with_options, two_sided_normal_pvalue, two_sided_t_pvalue,
    wald_stat_and_pvalue, wald_stat_and_pvalue_with_options, wald_test, wald_test_coefficient,
    wald_test_coefficient_with_options, wald_test_contrast, wald_test_contrast_from_estimates,
    wald_test_contrast_with_options, wald_test_from_estimates,
};
pub use crate::independent_filtering::{
    IndependentFilterLowessRow, IndependentFilterMetadataEntry, IndependentFilterNumRejRow,
    IndependentFilteringOptions, IndependentFilteringOutput, apply_independent_filtering,
    default_theta, filtered_p_adjustments, lowess_fitted_values, select_filter_index,
    select_filter_index_with_lowess,
};
pub use crate::io::{
    read_count_matrix_tsv, read_count_matrix_tsv_from_reader, write_base_mean_tsv,
    write_base_metadata_tsv, write_cooks_candidate_replacement_counts_tsv,
    write_cooks_distance_matrix_tsv, write_cooks_distance_tsv, write_cooks_outlier_cells_tsv,
    write_cooks_replaced_counts_tsv, write_cooks_replacement_metadata_tsv,
    write_cooks_replacement_row_metadata_tsv, write_cooks_row_metadata_tsv,
    write_cooks_sample_metadata_tsv, write_count_matrix_tsv, write_deseq_mcols_diagnostics_tsv,
    write_deseq_result_column_metadata_tsv, write_deseq_result_table_metadata_tsv,
    write_deseq_results_tidy_tsv, write_deseq_results_tsv, write_independent_filter_lowess_tsv,
    write_independent_filter_metadata_tsv, write_independent_filter_num_rej_tsv,
    write_normalization_factors_tsv, write_normalized_counts_tsv, write_size_factors_tsv,
};
pub use crate::math::{
    NegativeBinomialHelpers, negative_binomial_helpers, negative_binomial_log_likelihood,
    negative_binomial_log_likelihood_matrix, negative_binomial_log_likelihood_weighted,
    negative_binomial_log_pmf, negative_binomial_negative_twice_log_likelihood, trigamma,
};
pub use crate::matrix::RowMajorMatrix;
pub use crate::multiple_testing::{bh_adjust, bh_adjust_f64};
pub use crate::normalization::{
    Offsets, base_mean, base_mean_with_weights, base_variance, base_variance_with_weights,
    estimate_size_factors, estimate_size_factors_for_dataset, estimate_size_factors_poscounts,
    estimate_size_factors_poscounts_with_options, estimate_size_factors_ratio,
    estimate_size_factors_ratio_with_options, estimate_size_factors_with_options,
    normalization_factors_from_size_factors, normalization_factors_with_offsets, normalized_counts,
    normalized_counts_with_factors, validate_normalization_factors,
};
pub use crate::options::{
    ControlGenes, CooksCutoff, FitType, Precision, SizeFactorMethod, SizeFactorOptions, TestType,
};
pub use crate::results::{
    CooksMask, CooksPolicy, DESEQ2_RESULT_CORE_COLUMNS, DeseqResultColumn,
    DeseqResultColumnMetadata, DeseqResultColumnValues, DeseqResultRow, DeseqResults,
    DeseqResultsDataFrame, DeseqResultsMetadata, DeseqResultsTableMetadata,
    DeseqResultsTableMetadataEntry, LowCountHeuristic, RSDESEQ2_RESULT_DIAGNOSTIC_COLUMNS,
    ReplacementRows, ResultRequest, RowFlags, apply_cooks_cutoff,
    apply_cooks_cutoff_with_low_count_heuristic, build_lrt_contrast_results, build_lrt_results,
    build_wald_contrast_results, build_wald_contrast_results_from_expanded_beta_prior_fit,
    build_wald_contrast_results_from_expanded_model_fit, build_wald_results,
    build_wald_results_from_expanded_beta_prior_fit, build_wald_results_from_expanded_model_fit,
    build_wald_results_from_wald, default_cooks_cutoff, deseq2_result_core_column_names,
    low_count_eligible, recompute_padj, resolve_cooks_cutoff,
    rsdeseq2_result_diagnostic_column_names, two_level_design_matches,
};
pub use crate::transform::{
    FastVstSubset, FastVstSubsetMetadata, FrozenLocalDispersion, RLOG_INTERCEPT_PRIOR_VARIANCE,
    RLOG_PRIOR_UPPER_QUANTILE, RlogFitOutput, RlogMetadata, RlogOffsetMode, RlogOutput,
    SavedLocalDispersionFit, estimate_rlog_sample_prior_variance,
    estimate_rlog_sample_prior_variance_with_quantile, fast_vst_eligible_count, fast_vst_subset,
    fast_vst_subset_indices, fast_vst_subset_matrix_rows, fast_vst_subset_normalized_counts,
    frozen_local_vst_grid_from_counts, local_vst_inverse_factor_mean, norm_transform,
    norm_transform_value, rlog_beta_prior_variance, rlog_fit, rlog_frozen, rlog_sample_design,
    rlog_sample_effect_design, rlog_sample_effect_prior_variance, rlog_transform,
    rlog_with_estimated_prior, vst, vst_frozen_local, vst_local, vst_local_from_dispersion_grid,
    vst_mean, vst_mean_value, vst_parametric, vst_parametric_value, vst_with_dispersion_trend,
    vst_with_dispersion_trend_and_offsets,
};

pub use crate::matrix::{CountView, MatrixOrder, MatrixView};
