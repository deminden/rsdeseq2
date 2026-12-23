//! Builder gene-wise dispersion stage.
use super::*;
use crate::dispersion::gene_est::{
    estimate_gene_wise_dispersions_for_workflow,
    estimate_gene_wise_dispersions_linear_mu_with_moments,
};

impl DeseqBuilder {
    pub(super) fn fit_gene_wise_dispersions(
        &self,
        counts: &CountMatrix,
        design: &DesignMatrix,
        means: MeanModel,
    ) -> Result<FitWithNormalizedCounts, DeseqError> {
        let stages = if means == MeanModel::LinearMu {
            self.ensure_no_observation_weights("native linear-mu dispersion estimation")?;
            design.validate_full_rank("linear-mu dispersion")?;
            self.normalization_stages(counts)?
        } else {
            design.validate_full_rank("GLM-mu dispersion")?;
            self.normalization_stages_for_design(counts, design)?
        };
        let input = GeneWiseDispersionInput {
            counts,
            design,
            size_factors: &stages.size_factors,
            normalization_factors: stages.normalization_factors.as_ref(),
            normalized_counts: &stages.normalized,
            base_mean: &stages.base_mean,
            base_var: &stages.base_var,
            all_zero: &stages.all_zero,
            observation_weights: stages.observation_weights.as_ref(),
        };
        let dispersion = if means == MeanModel::LinearMu {
            estimate_gene_wise_dispersions_linear_mu_with_moments(
                input,
                self.gene_wise_dispersion_options,
                self.moments_scale,
                self.cox_reid_determinant,
            )?
        } else {
            estimate_gene_wise_dispersions_for_workflow(
                input,
                self.gene_wise_dispersion_options,
                self.irls_options.clone(),
                self.automatic_dispersion_means,
                self.moments_scale,
                self.cox_reid_determinant,
            )?
        };
        let (base, normalized) = stages.into_base_fit_and_normalized();
        let mut fit = self.base_fit(counts, Some(design.clone()), base);
        fit.disp_gene_est = Some(dispersion.disp_gene_est);
        fit.disp_gene_iter = Some(dispersion.disp_iter);
        fit.gene_wise_root_diagnostics = dispersion.root_diagnostics;
        fit.dispersion_converged = Some(dispersion.converged);
        fit.mu = Some(dispersion.mu);
        Ok(FitWithNormalizedCounts { fit, normalized })
    }
}
