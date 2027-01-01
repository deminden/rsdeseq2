//! Fast decompression of the resamples in Salmon's and kallisto's output.
use super::invalid_data;
use crate::errors::DeseqError;
use fdeflate::Decompressor;
use hdf5_pure::{Dataset, Datatype, DatatypeByteOrder, FilterDisposition, FilterId};
use hdf5_pure::{FloatingPointLayout, FloatingPointType};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

/// Output that a deflate stream may refer back to.
const HISTORY: usize = 32 * 1024;
const WINDOW: usize = HISTORY + 128 * 1024;
const INPUT: usize = 128 * 1024;

fn corrupt(problem: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, problem.to_string())
}

fn corrupt_deflate(error: fdeflate::DecompressionError) -> io::Error {
    corrupt(format_args!("damaged deflate data ({error:?})"))
}

/// Little-endian doubles of a gzip file, one member after the other.
pub(super) struct GzipDoubles<R> {
    input: R,
    /// The member being read; `None` before the first and after the last one.
    member: Option<Member>,
    window: Vec<u8>,
    /// Part of the window that has not been handed out.
    start: usize,
    end: usize,
}

struct Member {
    decoder: Decompressor,
    checksum: flate2::Crc,
    /// The last bytes taken from the input.
    recent: [u8; 8],
}

impl GzipDoubles<BufReader<File>> {
    pub(super) fn open(path: &Path) -> io::Result<Self> {
        Self::new(BufReader::with_capacity(INPUT, File::open(path)?))
    }
}

impl<R: BufRead> GzipDoubles<R> {
    fn new(mut input: R) -> io::Result<Self> {
        let member = Some(Member::start(&mut input)?);
        Ok(Self {
            input,
            member,
            window: vec![0; WINDOW],
            start: 0,
            end: 0,
        })
    }

    pub(super) fn read(&mut self, values: &mut [f64]) -> io::Result<()> {
        let mut filled = 0;
        while filled < values.len() {
            let (cells, _) = self.window[self.start..self.end].as_chunks::<8>();
            let targets = &mut values[filled..];
            let count = cells.len().min(targets.len());
            for (target, cell) in targets.iter_mut().zip(cells) {
                *target = f64::from_le_bytes(*cell);
            }
            filled += count;
            self.start += 8 * count;
            if filled < values.len() && !self.fill()? {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
        }
        Ok(())
    }

    /// Whether all data have been handed out.
    pub(super) fn at_end(&mut self) -> io::Result<bool> {
        Ok(self.start == self.end && !self.fill()?)
    }

    /// Decompress more data behind the fewer than eight bytes that are left.
    /// Returns false at the end of the file.
    fn fill(&mut self) -> io::Result<bool> {
        loop {
            let Some(member) = &mut self.member else {
                return Ok(false);
            };
            if member.decoder.is_done() {
                member.finish(&mut self.input)?;
                self.member = if self.input.fill_buf()?.is_empty() {
                    None
                } else {
                    Some(Member::start(&mut self.input)?)
                };
                continue;
            }
            // Room for the longest match, with the history kept in front.
            if self.window.len() - self.end < 1024 {
                let keep = self.end - HISTORY;
                self.window.copy_within(keep..self.end, 0);
                self.start -= keep;
                self.end = HISTORY;
            }
            let written = member.inflate(&mut self.input, &mut self.window, self.end)?;
            self.end += written;
            if written > 0 {
                return Ok(true);
            }
        }
    }
}

impl Member {
    fn start(input: &mut impl BufRead) -> io::Result<Self> {
        // This reads the header and nothing more.
        let mut header = flate2::bufread::GzDecoder::new(input);
        if header.header().is_none() {
            return Err(match header.read(&mut [0]) {
                Err(error) => error,
                Ok(_) => corrupt("no gzip header"),
            });
        }
        let mut decoder = Decompressor::new();
        // The decoder expects zlib's framing around the same compressed data:
        // a header, and a checksum in the place of gzip's.
        decoder.ignore_adler32();
        decoder
            .read(&[0x78, 0x9c], &mut [], 0, false)
            .map_err(corrupt_deflate)?;
        Ok(Self {
            decoder,
            checksum: flate2::Crc::new(),
            recent: [0; 8],
        })
    }

    fn inflate(
        &mut self,
        input: &mut impl BufRead,
        window: &mut [u8],
        end: usize,
    ) -> io::Result<usize> {
        let available = input.fill_buf()?;
        let last = available.is_empty();
        let (consumed, written) = self
            .decoder
            .read(available, window, end, last)
            .map_err(corrupt_deflate)?;
        if last && written == 0 && !self.decoder.is_done() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let taken = &available[consumed.saturating_sub(8)..consumed];
        self.recent.rotate_left(taken.len());
        self.recent[8 - taken.len()..].copy_from_slice(taken);
        input.consume(consumed);
        self.checksum.update(&window[end..end + written]);
        Ok(written)
    }

    /// Compare the data with the checksum and size at the end of the member.
    ///
    /// The decoder took the four bytes of the checksum and up to three of the
    /// size that follows it. How many it took shows in their values.
    fn finish(&self, input: &mut impl BufRead) -> io::Result<()> {
        if self.checksum.amount() == 0 {
            // Both are zero. The rest of the size is the zeros before the next
            // member, which starts with another byte.
            let mut rest = 0;
            while input.fill_buf()?.first() == Some(&0) {
                input.consume(1);
                rest += 1;
            }
            return if self.recent[4..] == [0; 4] && (1..=4).contains(&rest) {
                Ok(())
            } else {
                Err(corrupt("the gzip checksum does not match"))
            };
        }
        let checksum = self.checksum.sum().to_le_bytes();
        let size = self.checksum.amount().to_le_bytes();
        let taken = (0..4)
            .find(|&taken| {
                self.recent[4 - taken..8 - taken] == checksum
                    && self.recent[8 - taken..] == size[..taken]
            })
            .ok_or_else(|| corrupt("the gzip checksum does not match"))?;
        let mut rest = [0; 4];
        input.read_exact(&mut rest[taken..])?;
        if rest[taken..] != size[taken..] {
            return Err(corrupt("the gzip size does not match"));
        }
        Ok(())
    }
}

/// Reads one-dimensional datasets of doubles that are stored in deflated
/// chunks, as kallisto writes them.
pub(super) struct DeflatedDoubles<'a> {
    path: &'a Path,
    file: File,
    size: u64,
    compressed: Vec<u8>,
    raw: Vec<u8>,
}

impl<'a> DeflatedDoubles<'a> {
    pub(super) fn open(path: &'a Path) -> Result<Self, DeseqError> {
        let file = File::open(path)?;
        Ok(Self {
            path,
            size: file.metadata()?.len(),
            file,
            compressed: Vec::new(),
            raw: Vec::new(),
        })
    }

    /// Read a dataset into `values`. Returns false, with `values` undefined,
    /// if it has another shape or another way of storage.
    pub(super) fn read(&mut self, data: &Dataset, values: &mut [f64]) -> Result<bool, DeseqError> {
        let Some(chunks) = self.plan(data, values.len()).unwrap_or(None) else {
            return Ok(false);
        };
        for (values, (address, size)) in values.chunks_mut(chunks.length).zip(chunks.stored) {
            self.compressed.resize(size, 0);
            self.file.seek(SeekFrom::Start(address))?;
            self.file.read_exact(&mut self.compressed)?;
            self.raw.resize(8 * chunks.length, 0);
            inflate_chunk(&self.compressed, &mut self.raw)
                .map_err(|error| invalid_data(self.path, &error.to_string()))?;
            for (value, cell) in values.iter_mut().zip(self.raw.as_chunks::<8>().0) {
                *value = f64::from_le_bytes(*cell);
            }
        }
        Ok(true)
    }

    fn plan(&self, data: &Dataset, length: usize) -> Result<Option<Chunks>, hdf5_pure::Error> {
        let little_endian_doubles = match data.datatype()? {
            Datatype::FloatingPoint(numeric) => {
                FloatingPointType::from_layout(
                    8,
                    DatatypeByteOrder::LittleEndian,
                    FloatingPointLayout::IEEE754_BINARY64,
                )
                .ok()
                    == Some(numeric)
            }
            _ => false,
        };
        if !little_endian_doubles || data.shape()? != [length as u64] || !data.is_chunked() {
            return Ok(None);
        }
        let Some(&[chunk]) = data.chunk_shape()?.as_deref() else {
            return Ok(None);
        };
        if chunk == 0 || chunk > length as u64 {
            return Ok(None);
        }
        let stored = data.chunks()?;
        if stored.len() as u64 != (length as u64).div_ceil(chunk) {
            return Ok(None);
        }
        let mut places = Vec::with_capacity(stored.len());
        for (index, stored) in stored.iter().enumerate() {
            let deflated = stored
                .filters()
                .dispositions()
                .map(|(filter, disposition)| (filter.id(), disposition))
                .eq([(FilterId::Deflate, FilterDisposition::Applied)]);
            let (address, size) = (stored.address().get(), stored.storage_size());
            let inside = address
                .checked_add(size)
                .is_some_and(|end| end <= self.size);
            if !deflated || !inside || stored.offset() != [index as u64 * chunk] {
                return Ok(None);
            }
            places.push((address, size as usize));
        }
        Ok(Some(Chunks {
            length: chunk as usize,
            stored: places,
        }))
    }
}

/// Where a dataset's chunks of `length` values lie in the file.
struct Chunks {
    length: usize,
    stored: Vec<(u64, usize)>,
}

/// Decompress zlib data that must fill `output`.
fn inflate_chunk(input: &[u8], output: &mut [u8]) -> io::Result<()> {
    let mut decoder = Decompressor::new();
    let (mut taken, mut filled) = (0, 0);
    loop {
        let (consumed, written) = decoder
            .read(&input[taken..], output, filled, true)
            .map_err(corrupt_deflate)?;
        taken += consumed;
        filled += written;
        if decoder.is_done() {
            break;
        }
        if consumed == 0 && written == 0 {
            return Err(corrupt("a chunk is larger than its dataset says"));
        }
    }
    if filled == output.len() {
        Ok(())
    } else {
        Err(corrupt("a chunk is smaller than its dataset says"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use proptest::prelude::*;
    use std::io::Write;

    fn compress(bytes: &[u8], level: u32) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::new(level));
        encoder.write_all(bytes).unwrap();
        encoder.finish().unwrap()
    }

    fn bytes(values: &[f64]) -> Vec<u8> {
        values
            .iter()
            .flat_map(|value| value.to_le_bytes())
            .collect()
    }

    fn read_all(file: &[u8], count: usize, input: usize) -> io::Result<Vec<f64>> {
        let mut reader = GzipDoubles::new(BufReader::with_capacity(input, file))?;
        let mut values = vec![0.0; count];
        // Two parts, so that a request ends inside the window.
        let (first, second) = values.split_at_mut(count / 3);
        reader.read(first)?;
        reader.read(second)?;
        if reader.at_end()? {
            Ok(values)
        } else {
            Err(corrupt("more data"))
        }
    }

    fn sample(count: usize) -> Vec<f64> {
        let mut state = 7_u64;
        (0..count)
            .map(|index| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                match index % 5 {
                    0 | 1 => 0.0,
                    2 => (state >> 58) as f64,
                    _ => state as f64 * 1e-15,
                }
            })
            .collect()
    }

    #[test]
    fn members_of_any_size_are_read() {
        let values = sample(60_000);
        let data = bytes(&values);
        for level in [0, 1, 4, 9] {
            for input in [1, 7, 4096, INPUT] {
                if input == 1 && level != 4 {
                    continue;
                }
                assert_eq!(
                    read_all(&compress(&data, level), values.len(), input).unwrap(),
                    values
                );
                // Members that split a number.
                let mut file = compress(&data[..100_003], level);
                for _ in 0..3 {
                    file.extend(compress(&[], level));
                }
                file.extend(compress(&data[100_003..], level));
                assert_eq!(read_all(&file, values.len(), input).unwrap(), values);
            }
        }
    }

    #[test]
    fn damaged_files_are_errors() {
        let values = sample(20_000);
        let file = compress(&bytes(&values), 6);
        assert!(read_all(&file, values.len() - 1, INPUT).is_err());
        assert!(read_all(&file, values.len() + 1, INPUT).is_err());
        for cut in [
            0,
            5,
            12,
            file.len() / 2,
            file.len() - 9,
            file.len() - 5,
            file.len() - 1,
        ] {
            assert!(
                read_all(&file[..cut], values.len(), INPUT).is_err(),
                "{cut}"
            );
        }
        // Checksum, size, then places all over the data.
        for place in [file.len() - 6, file.len() - 2]
            .into_iter()
            .chain((20..file.len() - 8).step_by(997))
        {
            let mut damaged = file.clone();
            damaged[place] ^= 0x10;
            assert!(read_all(&damaged, values.len(), INPUT).is_err(), "{place}");
        }
        let mut trailing = file.clone();
        trailing.extend([1, 2, 3]);
        assert!(read_all(&trailing, values.len(), INPUT).is_err());
    }

    #[test]
    fn chunks_must_have_their_size() {
        let data = bytes(&sample(5_000));
        let mut encoder = flate2::write::ZlibEncoder::new(Vec::new(), Compression::new(6));
        encoder.write_all(&data).unwrap();
        let chunk = encoder.finish().unwrap();
        let read = |chunk: &[u8], size: usize| {
            let mut output = vec![0; size];
            inflate_chunk(chunk, &mut output).map(|()| output)
        };
        assert_eq!(read(&chunk, data.len()).unwrap(), data);
        assert!(read(&chunk, data.len() - 8).is_err());
        assert!(read(&chunk, data.len() + 8).is_err());
        assert!(read(&chunk[..chunk.len() - 1], data.len()).is_err());
        let mut damaged = chunk.clone();
        *damaged.last_mut().unwrap() ^= 1;
        assert!(read(&damaged, data.len()).is_err());
    }

    #[test]
    fn only_plainly_deflated_datasets_take_the_fast_path() {
        let values = sample(1_000);
        let mut builder = hdf5_pure::FileBuilder::new();
        for (name, chunk) in [("whole", 1_000), ("parts", 300)] {
            builder
                .create_dataset(name)
                .with_data(&values)
                .with_chunks(&[chunk])
                .with_deflate(6_u8.try_into().unwrap());
        }
        builder
            .create_dataset("shuffled")
            .with_data(&values)
            .with_chunks(&[1_000])
            .with_shuffle()
            .with_deflate(6_u8.try_into().unwrap());
        builder.create_dataset("plain").with_data(&values);
        let path = std::env::temp_dir().join(format!("rsdeseq2-chunks-{}.h5", std::process::id()));
        builder.write(&path).unwrap();
        let file = hdf5_pure::File::open(&path).unwrap();
        let mut reader = DeflatedDoubles::open(&path).unwrap();
        for (name, fast) in [
            ("whole", true),
            ("parts", true),
            ("shuffled", false),
            ("plain", false),
        ] {
            let data = file.dataset(name).unwrap();
            let mut read = vec![0.0; values.len()];
            assert_eq!(reader.read(&data, &mut read).unwrap(), fast, "{name}");
            assert_eq!(data.read::<f64>().unwrap(), values);
            if fast {
                assert_eq!(read, values, "{name}");
            }
            // Another length than the dataset's is left to the caller.
            assert!(!reader.read(&data, &mut read[1..]).unwrap());
        }
        std::fs::remove_file(path).unwrap();
    }

    proptest! {
        #![proptest_config(ProptestConfig {
            cases: 200, failure_persistence: None, ..ProptestConfig::default()
        })]
        #[test]
        fn arbitrary_data_do_not_panic(
            mut data in proptest::collection::vec(any::<u8>(), 0..400),
            framed in any::<bool>(),
        ) {
            let mut output = [0; 256];
            let _ = inflate_chunk(&data, &mut output);
            if framed {
                data.splice(0..0, compress(&[], 1)[..10].iter().copied());
            }
            let _ = read_all(&data, 40, 16);
        }
    }
}
