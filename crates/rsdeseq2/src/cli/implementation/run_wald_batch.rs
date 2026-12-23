use super::*;
use crate::errors::invalid_options;
use crate::io::{read_numeric_contrasts_tsv, write_contrast_results_tsv};
use crate::results::ResultRequest;

pub(super) fn run_wald_batch(args: WaldBatchArgs) -> Result<(), DeseqError> {
    let counts = read_count_matrix_tsv(args.counts)?;
    let design = read_cli_design_matrix(args.design, &counts)?;
    // Validate the entire contrast table before doing any fitting.
    let mut contrasts = read_numeric_contrasts_tsv(&args.contrasts, &design)?.into_iter();
    let (label, first) = contrasts
        .next()
        .ok_or_else(|| invalid_options("expected at least one contrast row"))?;
    let min_replicates = args.filtering.min_replicates_for_replace.0;
    let warn_outliers_fraction = args.filtering.warn_outliers_fraction;
    let builder = run_wald::wald_builder(&counts, args.normalization, args.test, args.filtering)?
        .cox_reid_determinant(args.precision.determinant());
    let replacement = cli_replacement_options(&design, min_replicates)?;
    let mut analysis = Analysis::new(&counts, &design)
        .replacement(Replacement::Off)
        .means(MeanModel::GlmMu)
        .precision(args.precision.into())
        .result(ResultColumn::Numeric(&first));
    if let Some(options) = &replacement {
        analysis = analysis.cooks_replacement(options);
    }
    if !matches!(args.precision, PrecisionArg::Converged) {
        report_unscaled_covariates(&design);
    }
    let output = builder.run_selected_refit(&analysis)?;
    report_fit_diagnostics(&counts, &design, &output, warn_outliers_fraction)?;
    let (fit, results, plan) = match output {
        RunOutput::Results { fit, results } => (fit, results, None),
        RunOutput::Replacement(output) => {
            let (fit, results, plan) = output.into_merged_fit()?;
            (fit, results, Some(plan))
        }
        _ => return Err(invariant("Wald batch should return Wald results")),
    };

    // Each request has its own all-zero mask, independent filter and BH family.
    // Evaluate lazily so only one result table needs to be held at a time.
    let later = contrasts.map(|(name, values)| {
        let request = ResultRequest::new(
            ResultsContrast::Numeric(values),
            builder.current_wald_test_options().clone(),
            builder.current_cooks_cutoff(),
            builder.current_independent_filtering_options().clone(),
        )?;
        let results = match &plan {
            Some(plan) => fit.results_for_request_with_replacement(
                &counts,
                &request,
                counts.gene_names(),
                plan,
            )?,
            None => fit.results_for_request(&counts, &request, counts.gene_names())?,
        };
        Ok((name, results))
    });
    write_contrast_results_tsv(
        args.output,
        std::iter::once(Ok((label, results))).chain(later),
    )
}
