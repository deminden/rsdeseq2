//! Output directories of kallisto and kallistors.
use super::inflate::DeflatedDoubles;
use super::{Columns, Names, Resamples, Sample, invalid_data, read_columns};
use crate::errors::DeseqError;
use crate::transcript::{FeatureGroups, ResampleKind, ResampleSource, ResampleSummary, RowVisitor};
use hdf5_pure::{Dataset, Datatype, File, StringPadding};
use std::io::Read;
use std::path::{Path, PathBuf};

const TABLE_COLUMNS: [&str; 4] = ["target_id", "length", "eff_length", "est_counts"];

/// Bootstrap estimates in `abundance.h5` or in `bs_abundance_*.tsv`.
#[derive(Clone, Debug)]
pub(super) struct Bootstraps {
    location: Location,
    transcripts: usize,
    count: usize,
}

/// Where `kallistors quant --bootstrap-matrix` puts all bootstrap estimates:
/// 32-bit floats with a row for each transcript that is not zero in all of
/// them and a column for each bootstrap sample.
const MATRIX: &str = "bootstrap_matrix/est_counts";
/// The transcripts of its rows: rising positions in `aux/ids`, from zero.
const MATRIX_ROWS: &str = "bootstrap_matrix/transcripts";
/// Values read together, if the file has smaller chunks.
const BATCH: usize = 1 << 18;

/// Bootstrap estimates of kallistors in one matrix.
#[derive(Debug)]
pub(super) struct BootstrapMatrix {
    path: PathBuf,
    transcripts: usize,
    count: usize,
}

impl BootstrapMatrix {
    pub(super) fn summary(
        &self,
        groups: Option<&FeatureGroups>,
    ) -> Result<ResampleSummary, DeseqError> {
        ResampleSummary::from_rows(
            (self.transcripts, self.count),
            ResampleKind::Bootstrap,
            groups,
            |visit| self.visit_rows(visit),
        )
    }

    fn visit_rows(&self, visit: &mut RowVisitor<'_>) -> Result<(), DeseqError> {
        let failed = |error: hdf5_pure::Error| invalid_data(&self.path, &error.to_string());
        let file = File::open(&self.path).map_err(failed)?;
        let rows = file
            .dataset(MATRIX_ROWS)
            .and_then(|data| data.read::<i32>())
            .map_err(failed)?;
        let rising = rows.iter().is_sorted_by(|a, b| a < b);
        let inside = |&row: &i32| usize::try_from(row).is_ok_and(|row| row < self.transcripts);
        if !rising || !rows.iter().all(inside) {
            return Err(invalid_data(
                &self.path,
                "the transcripts of the bootstrap matrix do not rise or are not in aux/ids",
            ));
        }
        let data = file.dataset(MATRIX).map_err(failed)?;
        if data.shape().map_err(failed)? != [rows.len() as u64, self.count as u64] {
            return Err(invalid_data(
                &self.path,
                "the bootstrap matrix does not have the size that the file says",
            ));
        }
        // Whole chunks, so that none is decompressed twice.
        let chunk = match data.chunk_shape().map_err(failed)?.as_deref() {
            Some(&[rows, _]) => usize::try_from(rows).unwrap_or(usize::MAX).max(1),
            _ => 1,
        };
        let batch = chunk.saturating_mul((BATCH / self.count / chunk).max(1));
        for (index, rows) in rows.chunks(batch).enumerate() {
            let first = (index * batch) as u64;
            let values = data
                .read_rows::<f32>(first..first + rows.len() as u64)
                .map_err(failed)?;
            for (&row, values) in rows.iter().zip(values.chunks_exact(self.count)) {
                visit(row as usize, values)?;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
enum Location {
    Hdf5(PathBuf),
    Tables(PathBuf),
}

pub(super) fn read(directory: &Path) -> Result<Sample, DeseqError> {
    let hdf5 = directory.join("abundance.h5");
    if hdf5.is_file() {
        read_hdf5(hdf5)
    } else if directory.join("abundance.tsv").is_file() {
        read_tables(directory)
    } else if is_class_file(directory) || is_class_file(&directory.join("classes.kec")) {
        Err(invalid_data(
            directory,
            "this is a class file of kallistors, which has no abundances yet. Estimate them with \
             `kallistors quant --from-classes FILE -i INDEX -o DIRECTORY -b 50` and give the \
             output directory",
        ))
    } else {
        Err(invalid_data(
            directory,
            "neither abundance.h5 nor abundance.tsv is in this directory",
        ))
    }
}

/// Whether a file starts like the class files of kallistors.
fn is_class_file(path: &Path) -> bool {
    let mut start = [0; 8];
    std::fs::File::open(path)
        .and_then(|mut file| file.read_exact(&mut start))
        .is_ok()
        && start == *b"KALLCLS1"
}

fn read_hdf5(path: PathBuf) -> Result<Sample, DeseqError> {
    let failed = |error: hdf5_pure::Error| invalid_data(&path, &error.to_string());
    let file = File::open(&path).map_err(failed)?;
    let names = file
        .dataset("aux/ids")
        .and_then(|data| read_names(&data))
        .map_err(failed)?;
    let numbers = |name: &str| -> Result<Vec<f64>, DeseqError> {
        checked(
            &path,
            file.dataset(name)
                .and_then(|data| data.read::<f64>())
                .map_err(failed)?,
        )
    };
    let lengths = file
        .dataset("aux/lengths")
        .and_then(|data| data.read::<i32>())
        .map_err(failed)?;
    let effective_lengths = numbers("aux/eff_lengths")?;
    let counts = numbers("est_counts")?;
    let count = file
        .dataset("aux/num_bootstrap")
        .and_then(|data| data.read::<i32>())
        .map_err(failed)?
        .first()
        .and_then(|&count| usize::try_from(count).ok())
        .ok_or_else(|| invalid_data(&path, "no valid aux/num_bootstrap"))?;
    let resamples = if count == 0 {
        Resamples::None
    } else if file.dataset(MATRIX).is_ok() {
        Resamples::KallistorsMatrix(BootstrapMatrix {
            transcripts: names.len(),
            count,
            path,
        })
    } else {
        Resamples::Kallisto(Bootstraps {
            transcripts: names.len(),
            count,
            location: Location::Hdf5(path),
        })
    };
    Ok(Sample {
        names,
        lengths: lengths.into_iter().map(f64::from).collect(),
        effective_lengths,
        counts,
        resamples,
    })
}

/// Read a string dataset. kallisto writes strings of a fixed width.
fn read_names(data: &Dataset) -> Result<Names, hdf5_pure::Error> {
    let mut names = Names::default();
    if let Datatype::String(text) = data.datatype()? {
        for name in data.read_raw()?.chunks(text.size().get() as usize) {
            let end = match text.padding() {
                StringPadding::NullTerminate => name.iter().position(|&byte| byte == 0),
                StringPadding::NullPad => trimmed(name, 0),
                StringPadding::SpacePad => trimmed(name, b' '),
            };
            names.push(&String::from_utf8_lossy(&name[..end.unwrap_or(name.len())]));
        }
    } else {
        for name in data.read_string()? {
            names.push(&name);
        }
    }
    Ok(names)
}

fn trimmed(name: &[u8], padding: u8) -> Option<usize> {
    Some(
        name.iter()
            .rposition(|&byte| byte != padding)
            .map_or(0, |last| last + 1),
    )
}

fn read_tables(directory: &Path) -> Result<Sample, DeseqError> {
    let path = directory.join("abundance.tsv");
    let Columns { names, values } = read_columns(&path, &std::fs::read(&path)?, &TABLE_COLUMNS)?;
    let count = (0..)
        .take_while(|index| bootstrap_table(directory, *index).is_file())
        .count();
    let [lengths, effective_lengths, counts] =
        <[Vec<f64>; 3]>::try_from(values).map_err(|_| invalid_data(&path, "missing columns"))?;
    Ok(Sample {
        resamples: if count == 0 {
            Resamples::None
        } else {
            Resamples::Kallisto(Bootstraps {
                transcripts: names.len(),
                count,
                location: Location::Tables(directory.to_path_buf()),
            })
        },
        names,
        lengths,
        effective_lengths,
        counts,
    })
}

fn bootstrap_table(directory: &Path, index: usize) -> PathBuf {
    directory.join(format!("bs_abundance_{index}.tsv"))
}

fn checked(path: &Path, values: Vec<f64>) -> Result<Vec<f64>, DeseqError> {
    if values
        .iter()
        .any(|value| !value.is_finite() || *value < 0.0)
    {
        return Err(invalid_data(path, "negative or non-finite values"));
    }
    Ok(values)
}

impl ResampleSource for Bootstraps {
    fn n_transcripts(&self) -> usize {
        self.transcripts
    }
    fn n_resamples(&self) -> usize {
        self.count
    }
    fn kind(&self) -> ResampleKind {
        ResampleKind::Bootstrap
    }
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError> {
        match &self.location {
            Location::Hdf5(path) => {
                let failed = |error: hdf5_pure::Error| invalid_data(path, &error.to_string());
                let file = File::open(path).map_err(failed)?;
                let mut reader = DeflatedDoubles::open(path)?;
                let mut values = vec![0.0; self.transcripts];
                for index in 0..self.count {
                    let data = file
                        .dataset(&format!("bootstrap/bs{index}"))
                        .map_err(failed)?;
                    if reader.read(&data, &mut values)? {
                        visit(&values)?;
                    } else {
                        visit(&data.read::<f64>().map_err(failed)?)?;
                    }
                }
            }
            Location::Tables(directory) => {
                for index in 0..self.count {
                    let path = bootstrap_table(directory, index);
                    let columns = [TABLE_COLUMNS[0], TABLE_COLUMNS[3]];
                    let table = read_columns(&path, &std::fs::read(&path)?, &columns)?;
                    visit(&table.values[0])?;
                }
            }
        }
        Ok(())
    }
}
