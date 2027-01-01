//! Transcript quantifications of kallisto, kallistors, Salmon and RSEM.
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};
use crate::matrix::{RowMajorMatrix, try_alloc_matrix};
use crate::transcript::{FeatureGroups, ResampleSummary};
use names::Names;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{self, Read};
use std::path::{Path, PathBuf};

#[path = "quant/inflate.rs"]
mod inflate;
#[path = "quant/kallisto.rs"]
mod kallisto;
#[path = "quant/names.rs"]
mod names;
#[path = "quant/rsem.rs"]
mod rsem;
#[path = "quant/salmon.rs"]
mod salmon;

/// The program that wrote a quantification.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum QuantificationTool {
    /// Output directory of kallisto or kallistors: `abundance.h5`, or
    /// `abundance.tsv` with `bs_abundance_*.tsv`.
    Kallisto,
    /// Output directory of Salmon.
    Salmon,
    /// RSEM's `isoforms.results` file.
    Rsem {
        /// Number of Gibbs samples RSEM drew; its output does not say.
        gibbs_samples: u64,
    },
}

/// One sample's transcript quantification.
#[derive(Debug)]
pub struct Quantification {
    /// Transcript names as the tool wrote them.
    pub transcripts: Vec<String>,
    /// Annotated transcript lengths.
    pub lengths: Vec<f64>,
    /// Effective transcript lengths.
    pub effective_lengths: Vec<f64>,
    /// Estimated counts.
    pub counts: Vec<f64>,
    resamples: Resamples,
}

/// A quantification as the readers return it.
struct Sample {
    names: Names,
    lengths: Vec<f64>,
    effective_lengths: Vec<f64>,
    counts: Vec<f64>,
    resamples: Resamples,
}

#[derive(Debug)]
enum Resamples {
    None,
    Kallisto(kallisto::Bootstraps),
    KallistorsMatrix(kallisto::BootstrapMatrix),
    Salmon(salmon::Draws),
    Moments {
        mean: Vec<f64>,
        sd: Vec<f64>,
        draws: u64,
    },
}

impl Quantification {
    /// Read one sample. Resamples stay on disk until
    /// [`Self::resample_summary`].
    pub fn read(path: &Path, tool: QuantificationTool) -> Result<Self, DeseqError> {
        let sample = Sample::read(path, tool)?;
        Ok(Self {
            transcripts: sample.names.to_strings(),
            lengths: sample.lengths,
            effective_lengths: sample.effective_lengths,
            counts: sample.counts,
            resamples: sample.resamples,
        })
    }

    /// Whether the output has bootstrap or Gibbs resamples.
    pub fn has_resamples(&self) -> bool {
        !matches!(self.resamples, Resamples::None)
    }

    /// Read the resamples and reduce them to one statistic per transcript, or
    /// per gene with `groups`. `None` if the output has no resamples.
    pub fn resample_summary(
        &self,
        groups: Option<&FeatureGroups>,
    ) -> Result<Option<ResampleSummary>, DeseqError> {
        self.resamples.summary(groups)
    }
}

impl Sample {
    fn read(path: &Path, tool: QuantificationTool) -> Result<Self, DeseqError> {
        let result = match tool {
            QuantificationTool::Kallisto => kallisto::read(path),
            QuantificationTool::Salmon => salmon::read(path),
            QuantificationTool::Rsem { gibbs_samples } => rsem::read(path, gibbs_samples),
        }?;
        let expected = result.names.len();
        if expected == 0 {
            return Err(invalid_data(path, "no transcripts"));
        }
        for (context, actual) in [
            ("transcript lengths", result.lengths.len()),
            ("effective lengths", result.effective_lengths.len()),
            ("estimated counts", result.counts.len()),
        ] {
            if actual != expected {
                return Err(invalid_dimensions(context, expected, actual));
            }
        }
        Ok(result)
    }
}

impl Resamples {
    fn summary(
        &self,
        groups: Option<&FeatureGroups>,
    ) -> Result<Option<ResampleSummary>, DeseqError> {
        match self {
            Self::None => Ok(None),
            Self::Kallisto(source) => {
                ResampleSummary::from_source(&mut source.clone(), groups).map(Some)
            }
            Self::KallistorsMatrix(source) => source.summary(groups).map(Some),
            Self::Salmon(source) => {
                ResampleSummary::from_source(&mut source.clone(), groups).map(Some)
            }
            Self::Moments { .. } if groups.is_some() => Err(invalid_options(
                "RSEM reports no resamples, only their mean and deviation for each transcript, \
                 so no gene-level overdispersion can be estimated from its output",
            )),
            Self::Moments { mean, sd, draws } => {
                ResampleSummary::from_moments(mean, sd, *draws).map(Some)
            }
        }
    }
}

/// Quantifications of several samples with the same transcripts.
#[derive(Debug)]
pub struct QuantificationSet {
    /// Transcript names.
    pub transcripts: Vec<String>,
    /// Annotated transcript lengths.
    pub lengths: Vec<f64>,
    /// Effective lengths, transcripts by samples.
    pub effective_lengths: RowMajorMatrix<f64>,
    /// Estimated counts, transcripts by samples.
    pub counts: RowMajorMatrix<f64>,
    resamples: Vec<Resamples>,
}

impl QuantificationSet {
    /// Read the samples at `paths`, which must list the same transcripts in
    /// the same order.
    pub fn read(paths: &[PathBuf], tool: QuantificationTool) -> Result<Self, DeseqError> {
        let mut samples = paths
            .par_iter()
            .map(|path| Sample::read(path, tool))
            .collect::<Vec<_>>()
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?;
        let Some((first, others)) = samples.split_first_mut() else {
            return Err(invalid_options("at least one quantification is needed"));
        };
        // One copy of the names is enough.
        for (sample, path) in others.iter_mut().zip(&paths[1..]) {
            if sample.names != first.names {
                return Err(invalid_data(
                    path,
                    "its transcripts differ from those of the first sample",
                ));
            }
            sample.names = Names::default();
        }
        let transcripts = std::mem::take(&mut first.names).to_strings();
        let lengths = std::mem::take(&mut first.lengths);
        let mut matrix = |column: fn(&mut Sample) -> &mut Vec<f64>| {
            let columns = samples
                .iter_mut()
                .map(|sample| std::mem::take(column(sample)))
                .collect::<Vec<_>>();
            let rows = transcripts.len();
            let mut cells = try_alloc_matrix(rows, columns.len(), "quantification matrix")?;
            for row in 0..rows {
                cells.extend(columns.iter().map(|column| column[row]));
            }
            Ok::<_, DeseqError>(RowMajorMatrix::from_row_major(rows, columns.len(), cells)?)
        };
        Ok(Self {
            effective_lengths: matrix(|sample| &mut sample.effective_lengths)?,
            counts: matrix(|sample| &mut sample.counts)?,
            transcripts,
            lengths,
            resamples: samples.into_iter().map(|sample| sample.resamples).collect(),
        })
    }

    /// Reduce the resamples of every sample that has them, in sample order.
    pub fn resample_summaries(
        &self,
        groups: Option<&FeatureGroups>,
    ) -> Result<Vec<Option<ResampleSummary>>, DeseqError> {
        self.resamples
            .par_iter()
            .map(|resamples| resamples.summary(groups))
            .collect::<Vec<_>>()
            .into_iter()
            .collect()
    }
}

/// Transcript and gene identifiers of a GENCODE FASTA name, which separates
/// its fields with `|`.
pub fn split_gencode_name(name: &str) -> Option<(&str, &str)> {
    let mut fields = name.split('|');
    let (transcript, gene) = (fields.next()?, fields.next()?);
    // Fields: transcript, gene, Havana gene, Havana transcript, names, ...
    (fields.count() >= 4 && !transcript.is_empty() && !gene.is_empty())
        .then_some((transcript, gene))
}

/// Read a two-column table of transcripts and their genes, with a header.
///
/// Returns the gene of each name in `transcripts`, `None` for a transcript
/// that the table does not list.
pub fn read_transcript_genes_tsv(
    path: impl AsRef<Path>,
    transcripts: &[String],
) -> Result<Vec<Option<String>>, DeseqError> {
    let path = path.as_ref();
    let text = std::fs::read(path)?;
    let mut genes = HashMap::new();
    for (line, text) in table(path, &text)?.skip(1) {
        let mut fields = text.split('\t');
        let (Some(transcript), Some(gene)) = (fields.next(), fields.next()) else {
            return Err(invalid_data(
                path,
                &format!("line {line} needs a transcript and a gene"),
            ));
        };
        if transcript.is_empty() || gene.is_empty() {
            return Err(invalid_data(
                path,
                &format!("line {line} has an empty name"),
            ));
        }
        if let Some(previous) = genes.insert(transcript, gene)
            && previous != gene
        {
            return Err(invalid_data(
                path,
                &format!("transcript {transcript} is listed with two genes"),
            ));
        }
    }
    Ok(transcripts
        .iter()
        .map(|name| genes.get(name.as_str()).map(ToString::to_string))
        .collect())
}

fn invalid_data(path: &Path, problem: &str) -> DeseqError {
    DeseqError::Io(io::Error::new(
        io::ErrorKind::InvalidData,
        format!("{}: {problem}", path.display()),
    ))
}

/// Non-empty lines of a text table with their one-based numbers.
fn table<'a>(
    path: &Path,
    text: &'a [u8],
) -> Result<impl Iterator<Item = (usize, &'a str)>, DeseqError> {
    let text = std::str::from_utf8(text).map_err(|_| invalid_data(path, "not valid UTF-8"))?;
    Ok(text
        .lines()
        .enumerate()
        .filter(|(_, line)| !line.is_empty())
        .map(|(index, line)| (index + 1, line)))
}

/// The named columns of a table: the first as text, the others as numbers.
struct Columns {
    names: Names,
    values: Vec<Vec<f64>>,
}

fn read_columns(path: &Path, text: &[u8], columns: &[&str]) -> Result<Columns, DeseqError> {
    let mut rows = table(path, text)?;
    let Some((_, header)) = rows.next() else {
        return Err(invalid_data(path, "the table is empty"));
    };
    let header = header.split('\t').collect::<Vec<_>>();
    let positions = columns
        .iter()
        .map(|column| {
            header
                .iter()
                .position(|field| field == column)
                .ok_or_else(|| invalid_data(path, &format!("no column {column}")))
        })
        .collect::<Result<Vec<_>, _>>()?;
    // Place of each column of the file among the wanted ones.
    let mut wanted = vec![None; header.len()];
    for (place, &position) in positions.iter().enumerate() {
        wanted[position] = Some(place);
    }
    let lines = text.iter().filter(|&&byte| byte == b'\n').count();
    let mut names = Names::with_capacity(lines);
    let mut values = (1..columns.len())
        .map(|_| Vec::with_capacity(lines))
        .collect::<Vec<_>>();
    let mut found = vec![""; columns.len()];
    for (line, text) in rows {
        let mut width = 0;
        for field in text.split('\t') {
            if let Some(&Some(place)) = wanted.get(width) {
                found[place] = field;
            }
            width += 1;
        }
        if width != header.len() {
            return Err(DeseqError::InvalidTableWidth {
                line: line as u64,
                expected: header.len(),
                actual: width,
            });
        }
        names.push(found[0]);
        for (target, field) in values.iter_mut().zip(&found[1..]) {
            let value = field
                .parse::<f64>()
                .ok()
                .filter(|value| value.is_finite() && *value >= 0.0)
                .ok_or_else(|| DeseqError::ParseFloat {
                    context: format!("{} line {line}", path.display()),
                    value: field.to_string(),
                })?;
            target.push(value);
        }
    }
    Ok(Columns { names, values })
}

/// Read a file, decompressed if it is gzipped.
fn read_gzip(path: &Path) -> Result<Vec<u8>, DeseqError> {
    let mut bytes = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?).read_to_end(&mut bytes)?;
    Ok(bytes)
}

/// Fuzz target: write `data` as one of the input files and read it.
#[cfg(any(test, feature = "fuzzing"))]
#[doc(hidden)]
pub fn fuzz_quantification(directory: &Path, data: &[u8]) {
    let Some((&kind, data)) = data.split_first() else {
        return;
    };
    let write = |name: &str| {
        let path = directory.join(name);
        std::fs::create_dir_all(path.parent().unwrap_or(directory))
            .and_then(|()| std::fs::write(&path, data))
            .is_ok()
    };
    let read = |path: &Path, tool| {
        if let Ok(sample) = Quantification::read(path, tool) {
            let _ = sample.resample_summary(None);
        }
    };
    match kind % 6 {
        0 if write("k/abundance.tsv") => {
            read(&directory.join("k"), QuantificationTool::Kallisto);
        }
        1 if write("h/abundance.h5") => {
            read(&directory.join("h"), QuantificationTool::Kallisto);
        }
        2 if write("s/quant.sf") => read(&directory.join("s"), QuantificationTool::Salmon),
        3 if write("isoforms.results") => read(
            &directory.join("isoforms.results"),
            QuantificationTool::Rsem { gibbs_samples: 10 },
        ),
        5 if write("b/aux_info/bootstrap/bootstraps.gz") => {
            let sample = directory.join("b");
            let header = "Name\tLength\tEffectiveLength\tNumReads\n";
            let info = r#"{"num_bootstraps": 2, "samp_type": "gibbs"}"#;
            if std::fs::write(sample.join("quant.sf"), format!("{header}t1\t9\t9\t1\n")).is_ok()
                && std::fs::write(sample.join("aux_info/meta_info.json"), info).is_ok()
            {
                read(&sample, QuantificationTool::Salmon);
            }
        }
        4 if write("map.tsv") => {
            let names = ["t1".to_string()];
            let _ = read_transcript_genes_tsv(directory.join("map.tsv"), &names);
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn scratch(name: &str) -> PathBuf {
        let path =
            std::env::temp_dir().join(format!("rsdeseq2-quant-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn gencode_names_give_transcript_and_gene() {
        let name = "ENST01.2|ENSG01.5|OTTG|OTTT|GENE-201|GENE|1657|lncRNA|";
        assert_eq!(split_gencode_name(name), Some(("ENST01.2", "ENSG01.5")));
        assert_eq!(split_gencode_name("ENST01.2"), None);
        assert_eq!(split_gencode_name("a|b"), None);
    }

    #[test]
    fn names_keep_their_boundaries() {
        let names = |list: &[&str]| {
            let mut names = Names::default();
            list.iter().for_each(|name| names.push(name));
            names
        };
        let kept = names(&["tx1", "", "tx\u{e9}2"]);
        assert_eq!(kept.len(), 3);
        assert_eq!(kept.to_strings(), ["tx1", "", "tx\u{e9}2"]);
        assert_ne!(names(&["ab", "c"]), names(&["a", "bc"]));
        assert_eq!(names(&[]).iter().count(), 0);
    }

    #[test]
    fn gene_maps_are_checked() {
        let directory = scratch("map");
        let path = directory.join("map.tsv");
        let names = ["t1".to_string(), "t9".to_string()];
        let read = |text: &str| {
            std::fs::write(&path, text).unwrap();
            read_transcript_genes_tsv(&path, &names)
        };
        let genes = read("tx\tgene\nt1\tg1\r\nt2\tg1\n\nt1\tg1\n").unwrap();
        assert_eq!(genes, [Some("g1".to_string()), None]);
        for broken in [
            "tx\tgene\nt1\n",
            "tx\tgene\nt1\t\n",
            "tx\tgene\nt1\ta\nt1\tb\n",
        ] {
            assert!(matches!(read(broken), Err(DeseqError::Io(_))), "{broken}");
        }
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn plain_text_bootstraps_are_read_in_order() {
        let directory = scratch("plain");
        let table = |a: f64, b: f64| {
            format!(
                "target_id\tlength\teff_length\test_counts\ttpm\nt1\t100\t50.5\t{a}\t1\nt2\t90\t40\t{b}\t2\n"
            )
        };
        std::fs::write(directory.join("abundance.tsv"), table(6.0, 0.0)).unwrap();
        let read = || Quantification::read(&directory, QuantificationTool::Kallisto).unwrap();
        assert!(!read().has_resamples());
        assert!(read().resample_summary(None).unwrap().is_none());
        for (index, value) in [4.0, 6.0, 8.0].into_iter().enumerate() {
            let name = directory.join(format!("bs_abundance_{index}.tsv"));
            std::fs::write(name, table(value, 0.0)).unwrap();
        }
        let sample = read();
        assert_eq!(sample.effective_lengths, [50.5, 40.0]);
        let summary = sample.resample_summary(None).unwrap().unwrap();
        assert_eq!(summary.n_resamples(), 3);
        assert_eq!(summary, {
            let values = vec![4.0, 0.0, 6.0, 0.0, 8.0, 0.0];
            let kind = crate::transcript::ResampleKind::Bootstrap;
            let mut source = crate::transcript::MatrixResamples::new(&values, 2, kind).unwrap();
            ResampleSummary::from_source(&mut source, None).unwrap()
        });
        std::fs::remove_dir_all(directory).unwrap();
    }

    /// An `abundance.h5` of three transcripts with a bootstrap matrix.
    fn write_matrix(path: &Path, count: i32, rows: &[i32], shape: [u64; 2], values: &[f32]) {
        let mut file = hdf5_pure::FileBuilder::new();
        file.create_dataset("est_counts")
            .with_data(&[5.0, 0.0, 7.0]);
        let mut aux = file.create_group("aux");
        aux.create_dataset("ids")
            .with_strings(&["a", "b", "c"])
            .unwrap();
        aux.create_dataset("lengths").with_data(&[100, 90, 80]);
        aux.create_dataset("eff_lengths")
            .with_data(&[50.0, 40.0, 30.0]);
        aux.create_dataset("num_bootstrap").with_data(&[count]);
        file.add_group(aux.finish());
        let mut matrix = file.create_group("bootstrap_matrix");
        matrix.create_dataset("transcripts").with_data(rows);
        matrix
            .create_dataset("est_counts")
            .with_data(values)
            .with_shape(&shape);
        file.add_group(matrix.finish());
        file.write(path).unwrap();
    }

    #[test]
    fn bootstrap_matrices_are_checked() {
        let directory = scratch("matrix");
        let path = directory.join("abundance.h5");
        let summary = || {
            Quantification::read(&directory, QuantificationTool::Kallisto)?.resample_summary(None)
        };
        let values = [4.0, 6.0, 7.0, 9.0];
        write_matrix(&path, 2, &[0, 2], [2, 2], &values);
        assert_eq!(summary().unwrap().unwrap(), {
            let values = [4.0, 0.0, 7.0, 6.0, 0.0, 9.0];
            let kind = crate::transcript::ResampleKind::Bootstrap;
            let mut source = crate::transcript::MatrixResamples::new(&values, 3, kind).unwrap();
            ResampleSummary::from_source(&mut source, None).unwrap()
        });
        // A library without any count.
        write_matrix(&path, 2, &[], [0, 2], &[]);
        assert_eq!(summary().unwrap().unwrap().n_features(), 3);
        for (count, rows, shape) in [
            (2, &[2, 0][..], [2, 2]),
            (2, &[1, 1], [2, 2]),
            (2, &[0, 3], [2, 2]),
            (2, &[-1, 0], [2, 2]),
            (3, &[0, 2], [2, 2]),
            (2, &[0], [2, 2]),
            (4, &[0, 2], [1, 4]),
        ] {
            write_matrix(&path, count, rows, shape, &values);
            assert!(
                matches!(summary(), Err(DeseqError::Io(_))),
                "{count} {rows:?} {shape:?}"
            );
        }
        write_matrix(&path, 2, &[0, 2], [2, 2], &[4.0, 6.0, -7.0, 9.0]);
        assert!(matches!(summary(), Err(DeseqError::InvalidCounts { .. })));
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn class_files_are_named_in_the_error() {
        let directory = scratch("classes");
        let message = |path: &Path| {
            Quantification::read(path, QuantificationTool::Kallisto)
                .unwrap_err()
                .to_string()
        };
        assert!(message(&directory).contains("neither abundance.h5"));
        let file = directory.join("classes.kec");
        std::fs::write(&file, b"KALLCLS1 and more").unwrap();
        for path in [&directory, &file] {
            assert!(message(path).contains("--from-classes"));
        }
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn malformed_tables_are_errors() {
        let path = Path::new("x");
        let read = |text: &str| read_columns(path, text.as_bytes(), &["a", "b"]);
        assert!(read("").is_err());
        assert!(read("a\tc\n1\t2\n").is_err());
        std::assert_matches!(
            read("a\tb\n1\n").err().unwrap(),
            DeseqError::InvalidTableWidth {
                line: 2,
                expected: 2,
                actual: 1
            }
        );
        for value in ["x", "NaN", "-1", "inf"] {
            std::assert_matches!(
                read(&format!("a\tb\n1\t{value}\n")).err().unwrap(),
                DeseqError::ParseFloat { .. }
            );
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig {
            cases: 64, failure_persistence: None, ..ProptestConfig::default()
        })]
        #[test]
        fn arbitrary_files_do_not_panic(data in proptest::collection::vec(any::<u8>(), 0..300)) {
            let directory = scratch("fuzz");
            fuzz_quantification(&directory, &data);
        }
    }
}
