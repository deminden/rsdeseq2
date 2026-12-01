//! Builder normalization stages.
use super::*;

impl DeseqBuilder {
    pub(super) fn normalize_for_fit(
        &self,
        counts: &CountMatrix,
        design: Option<&DesignMatrix>,
    ) -> Result<FitWithNormalizedCounts, DeseqError> {
        let stages = match design {
            Some(design) => self.normalization_stages_for_design(counts, design)?,
            None => self.normalization_stages(counts)?,
        };
        let (base, normalized) = stages.into_base_fit_and_normalized();
        let fit = self.base_fit(counts, design.cloned(), base);
        Ok(FitWithNormalizedCounts { fit, normalized })
    }
}
