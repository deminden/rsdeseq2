pub(super) use std::collections::HashSet;
pub(super) use std::path::PathBuf;

pub(super) use clap::{ArgAction, Parser, Subcommand, ValueEnum};

pub(super) use crate::contrasts::{
    ContrastSpec, ResultsContrast, resolve_coefficient_index, resolve_contrast,
};
pub(super) use crate::cooks::{CooksRefitPlan, CooksReplacementOptions};
pub(super) use crate::core::{
    Analysis, CooksReplacementLrtOutput, CooksReplacementTestOutput, CooksReplacementWaldOutput,
    DeseqBuilder, DeseqFit, MeanModel, Replacement, ResultColumn, RunOutput, Stage,
};
pub(super) use crate::design::{
    ExpandedFactorSpec, ExpandedNumericSpec, expanded_additive_design,
    expanded_additive_factor_design, expanded_factor_design,
};
pub(super) use crate::dispersion::CoxReidDeterminant;
pub(super) use crate::errors::DeseqError;
pub(super) use crate::glm::{
    BetaPriorRefitOptions, ExpandedModelBetaPriorDesignInput, WaldAlternative,
};
pub(super) use crate::io::{
    align_design_matrix_to_samples, align_gene_numeric_values_to_genes,
    align_labeled_assay_matrix_to_counts, align_sample_levels_to_samples,
    align_sample_numeric_values_to_samples, read_count_matrix_tsv, read_labeled_design_matrix_tsv,
    read_labeled_gene_numeric_tsv, read_labeled_geometric_means_tsv,
    read_labeled_normalization_factors_tsv, read_labeled_observation_weights_tsv,
    read_labeled_sample_numeric_tsv, read_labeled_size_factors_tsv,
    read_labeled_wald_t_degrees_of_freedom_tsv, read_sample_levels_tsv, write_base_mean_tsv,
    write_cooks_candidate_replacement_counts_tsv, write_cooks_distance_matrix_tsv,
    write_cooks_outlier_cells_tsv, write_cooks_replaced_counts_tsv,
    write_cooks_replacement_metadata_tsv, write_cooks_replacement_row_metadata_tsv,
    write_deseq_mcols_diagnostics_tsv, write_deseq_result_column_metadata_tsv,
    write_deseq_result_table_metadata_tsv, write_deseq_results_tsv,
    write_independent_filter_lowess_tsv, write_independent_filter_metadata_tsv,
    write_independent_filter_num_rej_tsv, write_normalized_counts_tsv,
    write_optional_numeric_matrix_tsv, write_size_factors_tsv,
};
pub(super) use crate::matrix::RowMajorMatrix;
pub(super) use crate::normalization::{
    base_mean, base_mean_with_weights, estimate_size_factors_for_dataset,
    estimate_size_factors_with_options, normalized_counts, normalized_counts_with_factors,
};
pub(super) use crate::options::{CooksCutoff, FitType, Precision, SizeFactorMethod};
pub(super) use crate::results::DeseqResults;

/// Command-line arguments for the `rsdeseq2` analysis CLI.
#[derive(Debug, Parser)]
#[command(name = "rsdeseq2", version)]
#[command(about = "DESeq2-compatible RNA-seq differential expression in Rust")]
pub struct Cli {
    #[command(subcommand)]
    pub(super) command: Commands,
}

/// Size-factor, normalization-factor, weight and dispersion-trend inputs.
#[derive(Clone, Debug, clap::Args)]
#[command(next_help_heading = "Normalization")]
pub(super) struct NormalizationArgs {
    /// Optional gene x sample normalization-factor TSV.
    #[arg(long)]
    pub(super) normalization_factors: Option<PathBuf>,
    /// Optional sample-level size-factor TSV.
    #[arg(long)]
    pub(super) size_factors: Option<PathBuf>,
    /// Optional gene x sample observation-weight TSV.
    #[arg(long)]
    pub(super) observation_weights: Option<PathBuf>,
    /// Size-factor method.
    #[arg(long, default_value = "ratio")]
    pub(super) method: SizeFactorMethodArg,
    /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
    #[arg(long)]
    pub(super) geometric_means: Option<PathBuf>,
    /// Comma-delimited zero-based row indices used to estimate size factors.
    #[arg(long, value_delimiter = ',')]
    pub(super) control_genes: Option<Vec<usize>>,
    /// Dispersion trend fit type.
    #[arg(long, default_value = "parametric")]
    pub(super) fit_type: FitTypeArg,
}

/// Cook's cutoff and independent-filtering controls.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Filtering and outliers")]
pub(super) struct ResultFilteringArgs {
    /// Disable Cook's distance p-value masking. Outlier replacement is set
    /// separately with --min-replicates-for-replace.
    #[arg(long, action = ArgAction::SetTrue)]
    pub(super) disable_cooks_cutoff: bool,
    /// Explicit Cook's distance cutoff for p-value masking. Conflicts with --disable-cooks-cutoff.
    #[arg(long)]
    pub(super) cooks_cutoff: Option<f64>,
    /// Smallest number of samples sharing a design row for their outlier
    /// counts to be replaced and the gene refitted: an integer of at least
    /// 3, or `inf` to fit the counts as given.
    #[arg(long, default_value = "7", value_parser = parse_min_replicates)]
    pub(super) min_replicates_for_replace: MinReplicates,
    /// Warn when more than this fraction of genes with counts have a sample
    /// whose Cook's distance exceeds the replacement cutoff, as DESeq2 does.
    #[arg(long, default_value_t = 0.01, value_parser = parse_fraction)]
    pub(super) warn_outliers_fraction: f64,
    /// Disable independent filtering and use regular BH adjustment.
    #[arg(long, action = ArgAction::SetTrue)]
    pub(super) disable_independent_filtering: bool,
    /// Alpha used for independent-filtering threshold selection.
    #[arg(long)]
    pub(super) independent_filtering_alpha: Option<f64>,
    /// Comma-delimited theta grid for independent filtering.
    #[arg(long, value_delimiter = ',')]
    pub(super) independent_filtering_theta: Option<Vec<f64>>,
}

/// Result table path and optional metadata and diagnostic sidecars.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Diagnostic outputs")]
pub(super) struct DiagnosticOutputArgs {
    /// Optional result column metadata TSV output.
    #[arg(long)]
    pub(super) result_column_metadata_output: Option<PathBuf>,
    /// Optional result table metadata TSV output.
    #[arg(long)]
    pub(super) result_table_metadata_output: Option<PathBuf>,
    /// Optional independent-filtering scalar metadata TSV output.
    #[arg(long)]
    pub(super) independent_filter_metadata_output: Option<PathBuf>,
    /// Optional independent-filtering rejection-count curve TSV output.
    #[arg(long)]
    pub(super) independent_filter_num_rej_output: Option<PathBuf>,
    /// Optional independent-filtering lowess curve TSV output.
    #[arg(long)]
    pub(super) independent_filter_lowess_output: Option<PathBuf>,
    /// Optional DESeq2-shaped fit diagnostics TSV for the original fit.
    #[arg(long)]
    pub(super) fit_diagnostics_output: Option<PathBuf>,
    /// Optional DESeq2-shaped fit diagnostics TSV for the replacement refit.
    #[arg(long)]
    pub(super) refit_diagnostics_output: Option<PathBuf>,
    /// Optional TSV of non-finite covariance row counts for the fit and any refit.
    #[arg(long)]
    pub(super) fit_diagnostics_summary_output: Option<PathBuf>,
    /// Optional GLM beta matrix TSV for the original fit.
    #[arg(long)]
    pub(super) fit_beta_output: Option<PathBuf>,
    /// Optional GLM beta standard-error matrix TSV for the original fit.
    #[arg(long)]
    pub(super) fit_beta_se_output: Option<PathBuf>,
    /// Optional fallback optimizer start beta matrix TSV for the original fit.
    #[arg(long)]
    pub(super) fit_beta_optim_start_output: Option<PathBuf>,
    /// Optional GLM beta matrix TSV for the replacement refit.
    #[arg(long)]
    pub(super) refit_beta_output: Option<PathBuf>,
    /// Optional GLM beta standard-error matrix TSV for the replacement refit.
    #[arg(long)]
    pub(super) refit_beta_se_output: Option<PathBuf>,
    /// Optional fallback optimizer start beta matrix TSV for the replacement refit.
    #[arg(long)]
    pub(super) refit_beta_optim_start_output: Option<PathBuf>,
    /// Optional Cook's distance matrix TSV output.
    #[arg(long)]
    pub(super) cooks_distance_output: Option<PathBuf>,
    /// Optional Cook's replacement scalar metadata TSV output.
    #[arg(long)]
    pub(super) cooks_replacement_metadata_output: Option<PathBuf>,
    /// Optional Cook's replacement row metadata TSV output.
    #[arg(long)]
    pub(super) cooks_replacement_row_metadata_output: Option<PathBuf>,
    /// Optional Cook's replaced-count assay TSV output.
    #[arg(long)]
    pub(super) cooks_replaced_counts_output: Option<PathBuf>,
    /// Optional Cook's candidate replacement-count assay TSV output.
    #[arg(long)]
    pub(super) cooks_candidate_replacement_counts_output: Option<PathBuf>,
    /// Optional Cook's outlier-cell logical assay TSV output.
    #[arg(long)]
    pub(super) cooks_outlier_cells_output: Option<PathBuf>,
    /// Output TSV path.
    #[arg(long, help_heading = "Output")]
    pub(super) output: PathBuf,
}

/// Coefficient and numeric contrast selectors.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Test and contrast")]
pub(super) struct ResultTargetArgs {
    /// Zero-based coefficient index to report. Defaults to the last column.
    #[arg(long)]
    pub(super) coefficient: Option<usize>,
    /// Design coefficient name to report. Defaults to the last column when no coefficient or contrast is supplied.
    #[arg(long)]
    pub(super) coefficient_name: Option<String>,
    /// Numeric contrast vector, comma-delimited in design-column order.
    #[arg(long, value_delimiter = ',')]
    pub(super) contrast: Option<Vec<f64>>,
}

/// Named, list and factor-level contrast selectors.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Test and contrast")]
pub(super) struct ContrastArgs {
    /// Design coefficient name to report as a contrast.
    #[arg(long)]
    pub(super) contrast_name: Option<String>,
    /// Comma-delimited positive coefficient names for a list contrast.
    #[arg(long, value_delimiter = ',')]
    pub(super) contrast_positive: Option<Vec<String>>,
    /// Comma-delimited negative coefficient names for a list contrast.
    #[arg(long, value_delimiter = ',')]
    pub(super) contrast_negative: Option<Vec<String>>,
    /// Weight applied to positive list-contrast coefficients.
    #[arg(long, default_value_t = 1.0)]
    pub(super) contrast_positive_weight: f64,
    /// Weight applied to negative list-contrast coefficients.
    #[arg(long, default_value_t = -1.0, allow_hyphen_values = true)]
    pub(super) contrast_negative_weight: f64,
    /// Factor or variable name for a coefficient-name factor-level contrast.
    #[arg(long)]
    pub(super) contrast_factor: Option<String>,
    /// Numerator level for a coefficient-name factor-level contrast.
    #[arg(long)]
    pub(super) contrast_numerator: Option<String>,
    /// Denominator level for a coefficient-name factor-level contrast.
    #[arg(long)]
    pub(super) contrast_denominator: Option<String>,
    /// Optional reference level for a coefficient-name factor-level contrast.
    #[arg(long)]
    pub(super) contrast_reference: Option<String>,
    /// Sample x level TSV required for DESeq2-style factor-level contrast handling.
    #[arg(long)]
    pub(super) contrast_sample_levels: Option<PathBuf>,
}

impl ContrastArgs {
    pub(super) fn has_factor(&self) -> bool {
        self.contrast_factor.is_some()
            || self.contrast_numerator.is_some()
            || self.contrast_denominator.is_some()
            || self.contrast_reference.is_some()
            || self.contrast_sample_levels.is_some()
    }
}

/// Supplied-dispersion and expanded-design inputs for Wald beta priors.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Beta prior")]
pub(super) struct BetaPriorArgs {
    /// Expanded design matrix TSV for the supplied-dispersion beta-prior Wald workflow.
    #[arg(long)]
    pub(super) beta_prior_expanded_design: Option<PathBuf>,
    /// Collapse groups for beta-prior expanded columns, e.g. `0|1,2|3`.
    #[arg(long)]
    pub(super) beta_prior_coefficient_groups: Option<String>,
    /// Gene x final-dispersion TSV for the beta-prior fixed-dispersion workflow.
    #[arg(long)]
    pub(super) beta_prior_dispersions: Option<PathBuf>,
    /// Gene x baseMean TSV for beta-prior result rows and prior weights.
    #[arg(long)]
    pub(super) beta_prior_base_mean: Option<PathBuf>,
    /// Gene x fitted-dispersion TSV for beta-prior prior weights.
    #[arg(long)]
    pub(super) beta_prior_disp_fit: Option<PathBuf>,
    /// Factor name for internally building a one-factor expanded beta-prior design.
    #[arg(long)]
    pub(super) beta_prior_factor: Option<String>,
    /// Reference level for internally building a one-factor expanded beta-prior design.
    #[arg(long)]
    pub(super) beta_prior_reference: Option<String>,
    /// Optional sample x level TSV for internally building a one-factor expanded beta-prior design.
    #[arg(long)]
    pub(super) beta_prior_sample_levels: Option<PathBuf>,
    /// Comma-delimited factor names for internally building an additive expanded beta-prior design.
    #[arg(long, value_delimiter = ',')]
    pub(super) beta_prior_additive_factors: Option<Vec<String>>,
    /// Comma-delimited reference levels for additive beta-prior factors.
    #[arg(long, value_delimiter = ',')]
    pub(super) beta_prior_additive_references: Option<Vec<String>>,
    /// Comma-delimited sample x level TSV paths for additive beta-prior factors.
    #[arg(long, value_delimiter = ',')]
    pub(super) beta_prior_additive_sample_levels: Option<Vec<PathBuf>>,
    /// Comma-delimited numeric covariate names for additive beta-prior designs.
    #[arg(long, value_delimiter = ',')]
    pub(super) beta_prior_additive_numeric: Option<Vec<String>>,
    /// Comma-delimited sample x value TSV paths for additive beta-prior numeric covariates.
    #[arg(long, value_delimiter = ',')]
    pub(super) beta_prior_additive_numeric_values: Option<Vec<PathBuf>>,
}

impl BetaPriorArgs {
    pub(super) fn supplied_count(&self) -> usize {
        [
            self.beta_prior_expanded_design.is_some(),
            self.beta_prior_coefficient_groups.is_some(),
            self.beta_prior_dispersions.is_some(),
            self.beta_prior_base_mean.is_some(),
            self.beta_prior_disp_fit.is_some(),
            self.beta_prior_factor.is_some(),
            self.beta_prior_reference.is_some(),
            self.beta_prior_sample_levels.is_some(),
            self.beta_prior_additive_factors.is_some(),
            self.beta_prior_additive_references.is_some(),
            self.beta_prior_additive_sample_levels.is_some(),
            self.beta_prior_additive_numeric.is_some(),
            self.beta_prior_additive_numeric_values.is_some(),
        ]
        .into_iter()
        .filter(|&present| present)
        .count()
    }
}

/// Wald effect-size threshold and sampling-distribution options.
#[derive(Debug, clap::Args)]
#[command(next_help_heading = "Test and contrast")]
pub(super) struct WaldTestArgs {
    /// Non-negative log2 fold-change threshold for Wald p-values.
    #[arg(long, default_value_t = 0.0)]
    pub(super) lfc_threshold: f64,
    /// Alternative hypothesis for thresholded Wald p-values.
    #[arg(long, default_value = "greater-abs")]
    pub(super) alternative: WaldAlternativeArg,
    /// Use Student t Wald p-values with residual degrees of freedom.
    #[arg(long, action = ArgAction::SetTrue)]
    pub(super) use_t: bool,
    /// Use Student t Wald p-values with one scalar degrees-of-freedom value.
    #[arg(long)]
    pub(super) t_degrees_of_freedom: Option<f64>,
    /// Gene x degrees-of-freedom TSV for Student t Wald p-values.
    #[arg(long)]
    pub(super) t_degrees_of_freedom_file: Option<PathBuf>,
}

/// Arguments for the Wald command.
#[derive(Debug, clap::Args)]
#[command(mut_arg("contrast", |arg| arg.help("Numeric Wald contrast vector, comma-delimited in design-column order")))]
#[command(mut_arg("contrast_name", |arg| arg.help("Design coefficient name to report as a Wald contrast")))]
pub(super) struct WaldArgs {
    /// Tab-delimited count matrix with gene IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) counts: PathBuf,
    /// Numeric design matrix TSV with sample IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) design: PathBuf,
    #[command(flatten)]
    pub(super) normalization: NormalizationArgs,
    #[command(flatten)]
    pub(super) target: ResultTargetArgs,
    #[command(flatten)]
    pub(super) beta_prior: BetaPriorArgs,
    #[command(flatten)]
    pub(super) contrast: ContrastArgs,
    #[command(flatten)]
    pub(super) test: WaldTestArgs,
    #[command(flatten)]
    pub(super) filtering: ResultFilteringArgs,
    #[command(flatten)]
    pub(super) outputs: DiagnosticOutputArgs,
    #[command(flatten)]
    pub(super) mode: AnalysisModeArgs,
}

/// Arguments for multiple numeric Wald contrasts on a common fit.
#[derive(Debug, clap::Args)]
#[command(mut_arg("size_factors", |arg| arg.conflicts_with_all(["method", "control_genes", "geometric_means"])))]
#[command(mut_arg("normalization_factors", |arg| arg.conflicts_with_all(["method", "control_genes", "geometric_means"])))]
#[command(mut_arg("disable_independent_filtering", |arg| arg.conflicts_with_all(["independent_filtering_alpha", "independent_filtering_theta"])))]
pub(super) struct WaldBatchArgs {
    /// Tab-delimited count matrix with gene IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) counts: PathBuf,
    /// Numeric design matrix TSV with sample IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) design: PathBuf,
    /// TSV with a contrast label column named "contrast" followed by the design coefficients in order.
    #[arg(long, help_heading = "Inputs")]
    pub(super) contrasts: PathBuf,
    #[command(flatten)]
    pub(super) normalization: NormalizationArgs,
    #[command(flatten)]
    pub(super) test: WaldTestArgs,
    #[command(flatten)]
    pub(super) filtering: ResultFilteringArgs,
    /// Fitting precision for the shared model. deseq2 reproduces DESeq2 in designs with about 80
    /// coefficients or more too.
    #[arg(
        long,
        value_enum,
        default_value = "compatible",
        help_heading = "Test and contrast"
    )]
    pub(super) precision: PrecisionArg,
    /// Output TSV with one row per contrast and gene.
    #[arg(long, help_heading = "Output")]
    pub(super) output: PathBuf,
}

/// Arguments for the LRT command.
#[derive(Debug, clap::Args)]
#[command(mut_arg("coefficient", |arg| arg.help("Zero-based full-design coefficient index to report. Defaults to the last column")))]
#[command(mut_arg("coefficient_name", |arg| arg.help("Full-design coefficient name to report")))]
#[command(mut_arg("contrast", |arg| arg.help("Numeric full-model contrast vector to report, comma-delimited in design-column order")))]
#[command(mut_arg("contrast_name", |arg| arg.help("Full-design coefficient name to report as an LRT effect-size contrast")))]
#[command(mut_arg("contrast_positive", |arg| arg.help("Comma-delimited positive full-design coefficient names for a list contrast")))]
#[command(mut_arg("contrast_negative", |arg| arg.help("Comma-delimited negative full-design coefficient names for a list contrast")))]
pub(super) struct LrtArgs {
    /// Tab-delimited count matrix with gene IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) counts: PathBuf,
    /// Full numeric design matrix TSV with sample IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) design: PathBuf,
    /// Reduced numeric design matrix TSV with sample IDs in the first column.
    #[arg(long, help_heading = "Inputs")]
    pub(super) reduced_design: PathBuf,
    #[command(flatten)]
    pub(super) normalization: NormalizationArgs,
    #[command(flatten)]
    pub(super) target: ResultTargetArgs,
    #[command(flatten)]
    pub(super) contrast: ContrastArgs,
    #[command(flatten)]
    pub(super) filtering: ResultFilteringArgs,
    #[command(flatten)]
    pub(super) outputs: DiagnosticOutputArgs,
    #[command(flatten)]
    pub(super) mode: AnalysisModeArgs,
}

#[derive(Clone, Copy, Debug, clap::Args)]
#[command(next_help_heading = "Test and contrast")]
pub(super) struct AnalysisModeArgs {
    /// Fitting precision. Use converged for numerical validation and investigating unusual fits,
    /// and deseq2 to reproduce DESeq2 in designs with about 80 coefficients or more too.
    #[arg(long, value_enum, default_value = "compatible")]
    pub(super) precision: PrecisionArg,
    /// Include natural log p-value and adjusted p-value columns.
    #[arg(long)]
    pub(super) log_probabilities: bool,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub(super) enum PrecisionArg {
    Compatible,
    Converged,
    Deseq2,
}

impl PrecisionArg {
    pub(super) fn determinant(self) -> CoxReidDeterminant {
        match self {
            Self::Deseq2 => CoxReidDeterminant::Deseq2,
            Self::Compatible | Self::Converged => CoxReidDeterminant::Logarithm,
        }
    }
}

impl From<PrecisionArg> for Precision {
    fn from(value: PrecisionArg) -> Self {
        match value {
            PrecisionArg::Compatible | PrecisionArg::Deseq2 => Self::Compatible,
            PrecisionArg::Converged => Self::Converged,
        }
    }
}

#[derive(Debug, Subcommand)]
#[allow(clippy::large_enum_variant)]
pub(super) enum Commands {
    /// Estimate sample size factors.
    SizeFactors {
        /// Tab-delimited count matrix with gene IDs in the first column.
        #[arg(long)]
        counts: PathBuf,
        /// Size-factor method.
        #[arg(long, default_value = "ratio")]
        method: SizeFactorMethodArg,
        /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
        #[arg(long)]
        geometric_means: Option<PathBuf>,
        /// Comma-delimited zero-based row indices used to estimate size factors.
        #[arg(long, value_delimiter = ',')]
        control_genes: Option<Vec<usize>>,
        /// Output TSV path.
        #[arg(long)]
        output: PathBuf,
    },
    /// Estimate size factors, normalized counts, and base means.
    BaseMean {
        /// Tab-delimited count matrix with gene IDs in the first column.
        #[arg(long)]
        counts: PathBuf,
        /// Optional gene x sample normalization-factor TSV.
        #[arg(long)]
        normalization_factors: Option<PathBuf>,
        /// Optional sample-level size-factor TSV.
        #[arg(long)]
        size_factors: Option<PathBuf>,
        /// Optional gene x sample observation-weight TSV.
        #[arg(long)]
        observation_weights: Option<PathBuf>,
        /// Size-factor method.
        #[arg(long, default_value = "ratio")]
        method: SizeFactorMethodArg,
        /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
        #[arg(long)]
        geometric_means: Option<PathBuf>,
        /// Comma-delimited zero-based row indices used to estimate size factors.
        #[arg(long, value_delimiter = ',')]
        control_genes: Option<Vec<usize>>,
        /// Output TSV path.
        #[arg(long)]
        output: PathBuf,
    },
    /// Write DESeq2-style normalized counts.
    NormalizedCounts {
        /// Tab-delimited count matrix with gene IDs in the first column.
        #[arg(long)]
        counts: PathBuf,
        /// Optional gene x sample normalization-factor TSV.
        #[arg(long)]
        normalization_factors: Option<PathBuf>,
        /// Optional sample-level size-factor TSV.
        #[arg(long)]
        size_factors: Option<PathBuf>,
        /// Size-factor method.
        #[arg(long, default_value = "ratio")]
        method: SizeFactorMethodArg,
        /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
        #[arg(long)]
        geometric_means: Option<PathBuf>,
        /// Comma-delimited zero-based row indices used to estimate size factors.
        #[arg(long, value_delimiter = ',')]
        control_genes: Option<Vec<usize>>,
        /// Output TSV path.
        #[arg(long)]
        output: PathBuf,
    },
    /// Write a variance-stabilized count matrix.
    Vst {
        /// Tab-delimited count matrix with gene IDs in the first column.
        #[arg(long)]
        counts: PathBuf,
        /// Numeric design matrix TSV. Required with --blind false.
        #[arg(long)]
        design: Option<PathBuf>,
        /// Ignore the design and use an intercept-only trend fit.
        #[arg(long, default_value_t = true, action = ArgAction::Set)]
        blind: bool,
        /// Optional gene x sample normalization-factor TSV.
        #[arg(long)]
        normalization_factors: Option<PathBuf>,
        /// Optional sample-level size-factor TSV.
        #[arg(long)]
        size_factors: Option<PathBuf>,
        /// Optional gene x sample observation-weight TSV.
        #[arg(long)]
        observation_weights: Option<PathBuf>,
        /// Size-factor method.
        #[arg(long, default_value = "ratio")]
        method: SizeFactorMethodArg,
        /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
        #[arg(long)]
        geometric_means: Option<PathBuf>,
        /// Comma-delimited zero-based row indices used to estimate size factors.
        #[arg(long, value_delimiter = ',')]
        control_genes: Option<Vec<usize>>,
        /// Dispersion trend fit type.
        #[arg(long, default_value = "parametric")]
        fit_type: FitTypeArg,
        /// Fast-VST subset size.
        #[arg(long, default_value_t = 1000)]
        nsub: usize,
        /// Output TSV path.
        #[arg(long)]
        output: PathBuf,
    },
    /// Write a regularized-log count matrix.
    Rlog {
        /// Tab-delimited count matrix with gene IDs in the first column.
        #[arg(long)]
        counts: PathBuf,
        /// Numeric design matrix TSV. Required with --blind false.
        #[arg(long)]
        design: Option<PathBuf>,
        /// Ignore the design and use an intercept-only dispersion workflow.
        #[arg(long, default_value_t = true, action = ArgAction::Set)]
        blind: bool,
        /// Optional gene x sample normalization-factor TSV.
        #[arg(long)]
        normalization_factors: Option<PathBuf>,
        /// Optional sample-level size-factor TSV.
        #[arg(long)]
        size_factors: Option<PathBuf>,
        /// Optional gene x sample observation-weight TSV for dispersion estimation.
        #[arg(long)]
        observation_weights: Option<PathBuf>,
        /// Size-factor method.
        #[arg(long, default_value = "ratio")]
        method: SizeFactorMethodArg,
        /// Optional gene x geometric-mean TSV used for frozen size-factor estimation.
        #[arg(long)]
        geometric_means: Option<PathBuf>,
        /// Comma-delimited zero-based row indices used to estimate size factors.
        #[arg(long, value_delimiter = ',')]
        control_genes: Option<Vec<usize>>,
        /// Dispersion trend fit type.
        #[arg(long, default_value = "parametric")]
        fit_type: FitTypeArg,
        /// Optional gene x frozen rlog intercept TSV for a frozen-intercept transform.
        #[arg(long)]
        frozen_intercept: Option<PathBuf>,
        /// Sample-effect prior variance to use with --frozen-intercept.
        #[arg(long)]
        rlog_prior_variance: Option<f64>,
        /// Output TSV path.
        #[arg(long)]
        output: PathBuf,
    },
    /// Wald test: estimate size factors and dispersions, fit the model and write a results table.
    Wald(WaldArgs),
    /// Wald tests of several numeric contrasts from one fit, written as one table.
    WaldBatch(WaldBatchArgs),
    /// Likelihood-ratio test of the full against a reduced design; writes a results table.
    Lrt(LrtArgs),
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub(super) enum SizeFactorMethodArg {
    Ratio,
    Poscounts,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub(super) enum FitTypeArg {
    Parametric,
    Local,
    Mean,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub(super) enum WaldAlternativeArg {
    GreaterAbs,
    GreaterAbsUpshot,
    GreaterAbs2014,
    LessAbs,
    Greater,
    Less,
}

pub(super) struct CliAnalysisOutput {
    pub(super) results: DeseqResults,
    pub(super) fit: Option<DeseqFit>,
    pub(super) refit: Option<DeseqFit>,
    pub(super) cooks: Option<RowMajorMatrix<f64>>,
    pub(super) refit_plan: Option<CooksRefitPlan>,
}

pub(super) struct CliCooksOutputPaths {
    pub(super) cooks_distance: Option<PathBuf>,
    pub(super) replacement_metadata: Option<PathBuf>,
    pub(super) replacement_row_metadata: Option<PathBuf>,
    pub(super) replaced_counts: Option<PathBuf>,
    pub(super) candidate_replacement_counts: Option<PathBuf>,
    pub(super) outlier_cells: Option<PathBuf>,
}

pub(super) struct CliResultSidecarPaths {
    pub(super) column_metadata: Option<PathBuf>,
    pub(super) table_metadata: Option<PathBuf>,
    pub(super) independent_filter_metadata: Option<PathBuf>,
    pub(super) independent_filter_num_rej: Option<PathBuf>,
    pub(super) independent_filter_lowess: Option<PathBuf>,
    pub(super) fit_diagnostics: Option<PathBuf>,
    pub(super) refit_diagnostics: Option<PathBuf>,
    pub(super) fit_beta: Option<PathBuf>,
    pub(super) fit_beta_se: Option<PathBuf>,
    pub(super) fit_beta_optim_start: Option<PathBuf>,
    pub(super) refit_beta: Option<PathBuf>,
    pub(super) refit_beta_se: Option<PathBuf>,
    pub(super) refit_beta_optim_start: Option<PathBuf>,
}

impl From<SizeFactorMethodArg> for SizeFactorMethod {
    fn from(value: SizeFactorMethodArg) -> Self {
        match value {
            SizeFactorMethodArg::Ratio => Self::Ratio,
            SizeFactorMethodArg::Poscounts => Self::PosCounts,
        }
    }
}

impl From<FitTypeArg> for FitType {
    fn from(value: FitTypeArg) -> Self {
        match value {
            FitTypeArg::Parametric => Self::Parametric,
            FitTypeArg::Local => Self::Local,
            FitTypeArg::Mean => Self::Mean,
        }
    }
}

impl From<WaldAlternativeArg> for WaldAlternative {
    fn from(value: WaldAlternativeArg) -> Self {
        match value {
            WaldAlternativeArg::GreaterAbs => Self::GreaterAbs,
            WaldAlternativeArg::GreaterAbsUpshot => Self::GreaterAbsUpshot,
            WaldAlternativeArg::GreaterAbs2014 => Self::GreaterAbs2014,
            WaldAlternativeArg::LessAbs => Self::LessAbs,
            WaldAlternativeArg::Greater => Self::Greater,
            WaldAlternativeArg::Less => Self::Less,
        }
    }
}

/// Parsed `--min-replicates-for-replace`: `None` disables replacement.
#[derive(Clone, Copy, Debug)]
pub(super) struct MinReplicates(pub(super) Option<usize>);

fn parse_min_replicates(value: &str) -> Result<MinReplicates, String> {
    if value.eq_ignore_ascii_case("inf") || value.eq_ignore_ascii_case("infinity") {
        return Ok(MinReplicates(None));
    }
    match value.parse::<usize>() {
        Ok(n) if n >= 3 => Ok(MinReplicates(Some(n))),
        _ => Err("expected an integer of at least 3, or inf".to_string()),
    }
}

fn parse_fraction(value: &str) -> Result<f64, String> {
    match value.parse::<f64>() {
        Ok(fraction) if (0.0..=1.0).contains(&fraction) => Ok(fraction),
        _ => Err("expected a number between 0 and 1".to_string()),
    }
}
