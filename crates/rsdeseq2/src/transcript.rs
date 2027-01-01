//! Transcript-level analysis: quantification uncertainty and differential usage.
//!
//! Reads that match several transcripts are assigned to them by estimation, so
//! transcript counts vary more than counts of uniquely assigned reads. Kallisto,
//! Salmon and RSEM measure this with bootstrap or Gibbs resamples.
//!
//! 1. [`ResampleSummary`] and [`RtaAccumulator`] estimate one variance
//!    inflation per transcript from the resamples: the read-to-transcript
//!    ambiguity (RTA) overdispersion of Baldoni et al. (2024),
//!    <https://doi.org/10.1093/nar/gkad1167>.
//! 2. [`divided_counts`] divides the transcript counts by it. The rounded
//!    result is an ordinary [`CountMatrix`](crate::matrix::CountMatrix) for
//!    [`DeseqBuilder`](crate::core::DeseqBuilder), which then tests
//!    differential transcript expression.
//! 3. [`length_normalization_factors`] turns effective transcript lengths into
//!    normalization factors.
//! 4. [`DeseqFit::differential_usage`](crate::core::DeseqFit::differential_usage)
//!    tests whether the transcripts of a gene share one fold change.
//! 5. [`gene_effective_lengths`], [`sum_by_group`] and grouped resample
//!    summaries give gene-level counts with a gene-level overdispersion.

mod divide;
mod gene_level;
mod groups;
mod lengths;
mod resamples;
mod rta;
pub mod usage;

pub use divide::{divided_counts, divided_values};
pub use gene_level::{gene_effective_lengths, sum_by_group, transcript_abundance};
pub use groups::FeatureGroups;
pub use lengths::{
    LengthStatistics, impute_effective_lengths, length_normalization_factors, length_statistics,
};
#[cfg(feature = "quantification")]
pub(crate) use resamples::RowVisitor;
pub use resamples::{MatrixResamples, ResampleKind, ResampleSource, ResampleSummary};
pub use rta::{PRIOR_DF, RtaAccumulator, RtaOverdispersion};
pub use usage::{
    GeneUsageRow, TranscriptUsageRow, UsageInput, UsageMethod, UsageOptions, UsageResults,
    UsageStatus, differential_usage,
};
