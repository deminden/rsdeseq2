//! Builder trends stages.
use super::*;
use crate::errors::{ErrorKind, missing_prerequisite};

impl DeseqBuilder {
    /// DESeq2 `estimateDispersionsFit`: shared row rule, parametric-to-local
    /// fallback and local fit on `useForFit` rows only.
    pub(super) fn attach_estimated_dispersion_trend(
        &self,
        mut fit: DeseqFit,
        fit_type: FitType,
    ) -> Result<DeseqFit, DeseqError> {
        let disp_gene_est = fit.disp_gene_est.as_ref().ok_or_else(|| {
            missing_prerequisite(
                ErrorKind::Dispersion,
                "trend fitting",
                "gene-wise dispersions",
            )
        })?;
        let trend = crate::dispersion::estimate_dispersion_trend_with_precision(
            &fit.base_mean,
            disp_gene_est,
            fit_type,
            self.gene_wise_dispersion_options.min_disp,
            self.gene_wise_dispersion_options.precision,
        )?;
        fit.disp_fit = Some(trend.disp_fit().to_vec());
        if self.gene_wise_dispersion_options.precision == crate::Precision::Converged {
            fit.dispersion_thresholds = crate::dispersion::trend_thresholds(
                &fit.base_mean,
                disp_gene_est,
                self.gene_wise_dispersion_options.min_disp,
                &trend,
            );
        }
        fit.dispersion_trend = Some(trend);
        Ok(fit)
    }

    pub(super) fn attach_existing_dispersion_trend(
        &self,
        mut fit: DeseqFit,
        trend: &DispersionTrendFit,
    ) -> Result<DeseqFit, DeseqError> {
        fit.disp_fit = Some(trend.evaluate_many_allow_missing(&fit.base_mean)?);
        fit.dispersion_trend = Some(trend.clone());
        Ok(fit)
    }

    pub(super) fn estimate_dispersions_through(
        &self,
        counts: &CountMatrix,
        design: &DesignMatrix,
        means: MeanModel,
        fit_type: FitType,
        stop_after: Stage,
    ) -> Result<FitWithNormalizedCounts, DeseqError> {
        if stop_after == Stage::SizeFactors {
            return self.normalize_for_fit(counts, Some(design));
        }
        let FitWithNormalizedCounts {
            mut fit,
            normalized,
        } = self.fit_gene_wise_dispersions(counts, design, means)?;
        if stop_after != Stage::GeneWise {
            fit = self.attach_estimated_dispersion_trend(fit, fit_type)?;
        }
        if matches!(stop_after, Stage::Map | Stage::Results) {
            fit = self.attach_map_dispersions(counts, design, fit)?;
        }
        Ok(FitWithNormalizedCounts { fit, normalized })
    }

    pub(super) fn fit_dispersion_trend(
        &self,
        counts: &CountMatrix,
        design: &DesignMatrix,
    ) -> Result<DeseqFit, DeseqError> {
        self.estimate_dispersions_through(
            counts,
            design,
            MeanModel::GlmMu,
            self.fit_type,
            Stage::Trend,
        )
        .map(|stage| stage.fit)
    }
}
