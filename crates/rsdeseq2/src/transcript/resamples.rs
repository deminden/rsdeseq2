//! Technical resamples of one sample, reduced to one statistic per transcript.
use super::FeatureGroups;
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};
#[cfg(feature = "quantification")]
use crate::matrix::try_alloc_matrix;

/// How the quantification tool drew its resamples.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum ResampleKind {
    /// Bootstrap resamples of the reads.
    Bootstrap,
    /// Gibbs samples of the posterior distribution.
    Gibbs,
}

impl ResampleKind {
    /// Lower-case label.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Bootstrap => "bootstrap",
            Self::Gibbs => "gibbs",
        }
    }
}

/// The technical resamples of one sample, one at a time.
pub trait ResampleSource {
    /// Number of transcripts in each resample.
    fn n_transcripts(&self) -> usize;
    /// Number of resamples.
    fn n_resamples(&self) -> usize;
    /// How the resamples were drawn.
    fn kind(&self) -> ResampleKind;
    /// Call `visit` once per resample with one count per transcript.
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError>;
}

/// Takes a transcript and all its resamples.
#[cfg(feature = "quantification")]
pub(crate) type RowVisitor<'a> = dyn FnMut(usize, &[f32]) -> Result<(), DeseqError> + 'a;

/// Resamples held in memory, one after the other.
#[derive(Clone, Copy, Debug)]
pub struct MatrixResamples<'a> {
    values: &'a [f64],
    n_transcripts: usize,
    kind: ResampleKind,
}

impl<'a> MatrixResamples<'a> {
    /// Use each run of `n_transcripts` values as one resample.
    pub fn new(
        values: &'a [f64],
        n_transcripts: usize,
        kind: ResampleKind,
    ) -> Result<Self, DeseqError> {
        if n_transcripts == 0 || !values.len().is_multiple_of(n_transcripts) {
            return Err(invalid_dimensions(
                "resampled values",
                n_transcripts,
                values.len(),
            ));
        }
        Ok(Self {
            values,
            n_transcripts,
            kind,
        })
    }
}

impl ResampleSource for MatrixResamples<'_> {
    fn n_transcripts(&self) -> usize {
        self.n_transcripts
    }
    fn n_resamples(&self) -> usize {
        self.values.len() / self.n_transcripts
    }
    fn kind(&self) -> ResampleKind {
        self.kind
    }
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError> {
        self.values
            .chunks_exact(self.n_transcripts)
            .try_for_each(visit)
    }
}

/// One sample's Pearson sums, `sum((u - mean)^2) / mean` over its resamples.
///
/// A transcript whose resamples are all zero has no information in this
/// sample and is marked by a missing sum.
#[derive(Clone, Debug, PartialEq)]
pub struct ResampleSummary {
    pub(super) pearson: Vec<Option<f64>>,
    pub(super) df: u64,
    pub(super) kind: ResampleKind,
}

/// Welford's update of means and centred sums of squares with the `count`-th
/// value of each.
fn update_moments(mean: &mut [f64], squares: &mut [f64], values: &[f64], count: f64) {
    for ((mean, squares), &value) in mean.iter_mut().zip(squares).zip(values) {
        update_moment(mean, squares, value, count);
    }
}

#[inline(always)]
fn update_moment(mean: &mut f64, squares: &mut f64, value: f64, count: f64) {
    let before = value - *mean;
    let after = *mean + before / count;
    *mean = after;
    *squares += before * (value - after);
}

/// The Pearson sum of one feature, missing if all its resamples are zero.
fn pearson(mean: f64, squares: f64) -> Option<f64> {
    (mean > 0.0).then_some(squares / mean)
}

/// The Pearson sum of one feature from all its resamples.
#[cfg(feature = "quantification")]
fn pearson_of(values: impl Iterator<Item = f64>) -> Option<f64> {
    let (mut mean, mut squares) = (0.0, 0.0);
    for (index, value) in values.enumerate() {
        update_moment(&mut mean, &mut squares, value, (index + 1) as f64);
    }
    pearson(mean, squares)
}

fn is_valid(value: f64) -> bool {
    (0.0..=f64::MAX).contains(&value)
}

fn invalid_count(transcript: usize) -> DeseqError {
    DeseqError::InvalidCounts {
        reason: format!(
            "resampled count of transcript {transcript} must be finite and non-negative"
        ),
    }
}

fn check_groups(groups: Option<&FeatureGroups>, transcripts: usize) -> Result<(), DeseqError> {
    match groups {
        Some(groups) if groups.n_features() != transcripts => Err(invalid_dimensions(
            "transcripts in the gene map",
            transcripts,
            groups.n_features(),
        )),
        _ => Ok(()),
    }
}

fn check_resamples(resamples: u64) -> Result<(), DeseqError> {
    if resamples < 2 {
        return Err(invalid_options(
            "at least two resamples per sample are needed to estimate the overdispersion",
        ));
    }
    Ok(())
}

impl ResampleSummary {
    /// Summarize the resamples of one sample.
    ///
    /// With `groups`, each resample is first summed over the transcripts of a
    /// gene and the summary has one value per gene. Memory use is two values
    /// per feature, whatever the number of resamples.
    pub fn from_source(
        source: &mut dyn ResampleSource,
        groups: Option<&FeatureGroups>,
    ) -> Result<Self, DeseqError> {
        let transcripts = source.n_transcripts();
        let kind = source.kind();
        check_groups(groups, transcripts)?;
        let features = groups.map_or(transcripts, FeatureGroups::n_groups);
        let mut mean = vec![0.0_f64; features];
        let mut squares = vec![0.0_f64; features];
        let mut sums = vec![0.0_f64; if groups.is_some() { features } else { 0 }];
        let mut seen = 0_u64;
        source.visit(&mut |resample| {
            if resample.len() != transcripts {
                return Err(invalid_dimensions(
                    "transcripts in a resample",
                    transcripts,
                    resample.len(),
                ));
            }
            // Looks at all values, so that it runs on several at once.
            let all_valid = resample
                .iter()
                .fold(true, |valid_so_far, &value| valid_so_far & is_valid(value));
            if !all_valid && let Some(index) = resample.iter().position(|&value| !is_valid(value)) {
                return Err(invalid_count(index));
            }
            seen += 1;
            let values = match groups {
                Some(groups) => {
                    sums.fill(0.0);
                    for (transcript, value) in resample.iter().enumerate() {
                        if let Some(group) = groups.group_of(transcript) {
                            sums[group] += value;
                        }
                    }
                    &sums
                }
                None => resample,
            };
            update_moments(&mut mean, &mut squares, values, seen as f64);
            Ok(())
        })?;
        check_resamples(seen)?;
        Ok(Self {
            pearson: mean
                .iter()
                .zip(&squares)
                .map(|(&mean, &squares)| pearson(mean, squares))
                .collect(),
            df: seen - 1,
            kind,
        })
    }

    /// Summarize resamples that are stored transcript by transcript.
    ///
    /// `read` hands each transcript with all its resamples to its argument, in
    /// rising order. Transcripts that it leaves out are zero in all. The result is
    /// that of [`Self::from_source`], bit for bit, without a second copy of the
    /// resamples; `groups` needs one value per gene and resample.
    #[cfg(feature = "quantification")]
    pub(crate) fn from_rows(
        (transcripts, resamples): (usize, usize),
        kind: ResampleKind,
        groups: Option<&FeatureGroups>,
        read: impl FnOnce(&mut RowVisitor<'_>) -> Result<(), DeseqError>,
    ) -> Result<Self, DeseqError> {
        check_groups(groups, transcripts)?;
        check_resamples(resamples as u64)?;
        let check = |transcript: usize, row: &[f32]| {
            if transcript >= transcripts || row.len() != resamples {
                return Err(invalid_dimensions(
                    "resamples of a transcript",
                    resamples,
                    row.len(),
                ));
            }
            // Looks at all values, so that it runs on several at once.
            let valid = row
                .iter()
                .fold(true, |valid, &value| valid & is_valid(f64::from(value)));
            valid.then_some(()).ok_or_else(|| invalid_count(transcript))
        };
        let pearson = match groups {
            None => {
                let mut pearson = vec![None; transcripts];
                read(&mut |transcript, row| {
                    check(transcript, row)?;
                    pearson[transcript] = pearson_of(row.iter().map(|&value| f64::from(value)));
                    Ok(())
                })?;
                pearson
            }
            Some(groups) => {
                let mut sums = try_alloc_matrix(groups.n_groups(), resamples, "resampled sums")?;
                sums.resize(groups.n_groups() * resamples, 0.0_f64);
                read(&mut |transcript, row| {
                    check(transcript, row)?;
                    if let Some(group) = groups.group_of(transcript) {
                        for (sum, &value) in sums[group * resamples..].iter_mut().zip(row) {
                            *sum += f64::from(value);
                        }
                    }
                    Ok(())
                })?;
                sums.chunks_exact(resamples)
                    .map(|sums| pearson_of(sums.iter().copied()))
                    .collect()
            }
        };
        Ok(Self {
            pearson,
            df: resamples as u64 - 1,
            kind,
        })
    }

    /// Summarize a sample known only by the mean and standard deviation of its
    /// Gibbs samples, as RSEM reports them.
    pub fn from_moments(mean: &[f64], sd: &[f64], n_resamples: u64) -> Result<Self, DeseqError> {
        if mean.len() != sd.len() {
            return Err(invalid_dimensions(
                "resample standard deviations",
                mean.len(),
                sd.len(),
            ));
        }
        if n_resamples < 2 {
            return Err(invalid_options(
                "the number of resamples must be at least 2",
            ));
        }
        if mean
            .iter()
            .chain(sd)
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(DeseqError::InvalidCounts {
                reason: "resample means and standard deviations must be finite and non-negative"
                    .to_string(),
            });
        }
        let df = n_resamples - 1;
        Ok(Self {
            pearson: mean
                .iter()
                .zip(sd)
                .map(|(&mean, &sd)| (mean > 0.0).then_some(df as f64 * sd * sd / mean))
                .collect(),
            df,
            kind: ResampleKind::Gibbs,
        })
    }

    /// Number of transcripts or genes.
    pub fn n_features(&self) -> usize {
        self.pearson.len()
    }

    /// How the resamples were drawn.
    pub fn kind(&self) -> ResampleKind {
        self.kind
    }

    /// Number of resamples.
    pub fn n_resamples(&self) -> u64 {
        self.df + 1
    }
}

#[cfg(all(test, feature = "quantification"))]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn rows_give_the_summary_of_resamples(
            (transcripts, resamples, values) in (1_usize..12, 2_usize..9).prop_flat_map(|(t, r)| {
                let value = prop_oneof![Just(0.0_f32), 0.0_f32..1e6];
                (Just(t), Just(r), proptest::collection::vec(value, t * r))
            }),
            labels in proptest::collection::vec(proptest::option::of(0_u8..4), 12),
        ) {
            let labels = labels[..transcripts]
                .iter()
                .map(|label| label.map(|label| label.to_string()))
                .collect::<Vec<_>>();
            let groups = FeatureGroups::from_labels(&labels).ok();
            let kind = ResampleKind::Bootstrap;
            let by_resample = (0..resamples)
                .flat_map(|r| values.iter().skip(r).step_by(resamples).map(|&v| f64::from(v)))
                .collect::<Vec<_>>();
            for groups in [None, groups.as_ref()] {
                let mut source = MatrixResamples::new(&by_resample, transcripts, kind).unwrap();
                let expected = ResampleSummary::from_source(&mut source, groups).unwrap();
                let shape = (transcripts, resamples);
                let actual = ResampleSummary::from_rows(shape, kind, groups, |visit| {
                    for (transcript, row) in values.chunks_exact(resamples).enumerate() {
                        // kallistors leaves out transcripts without counts.
                        if row.iter().any(|&value| value != 0.0) {
                            visit(transcript, row)?;
                        }
                    }
                    Ok(())
                });
                prop_assert_eq!(actual.unwrap(), expected);
            }
        }
    }

    #[test]
    fn rows_are_checked() {
        let kind = ResampleKind::Bootstrap;
        for (transcript, row) in [
            (0, &[1.0, -1.0][..]),
            (0, &[1.0, f32::NAN]),
            (0, &[1.0, f32::INFINITY]),
            (0, &[1.0]),
            (2, &[1.0, 1.0]),
        ] {
            let result =
                ResampleSummary::from_rows((2, 2), kind, None, |visit| visit(transcript, row));
            assert!(result.is_err(), "{transcript} {row:?}");
        }
        assert!(ResampleSummary::from_rows((2, 1), kind, None, |_| Ok(())).is_err());
    }
}
