//! The index scan of FASTA input (docs/web/abi_v2.md §9, plan TD-8). It exists only so
//! that the application can extract original records; every search reads its input
//! with the program's own reader, and `register` checks that the scan agrees with it.
//!
//! The scan reads the input with the reader of a program's input (`ReaderConfig`: kind 1 for
//! nucleotide input, kind 2 for protein input, NCBI's data loaders on or off) and gives the
//! records of NCBI BLAST+'s reader as the engine reads them (`ncbi.rs`), with the reader's errors
//! in the command line's words. Kind 0, the `bio::io::fasta` 1.6.0 reader that BLASTP, TBLASTN,
//! BLASTN and TBLASTX used before session SF, was removed after the application switched to kinds
//! 1 and 2 (plan DW-38).

mod list;
mod ncbi;

use std::cell::RefCell;
use std::io::{self, Read};

use losat::web_adapter::{BytesReader, InputBytes, ReaderConfig, MAX_RECORD_LETTERS};

use crate::input::{Input, InputReader};

pub use list::RecordList;
pub(crate) use ncbi::Tally;
pub use ncbi::{DeflineLines, NcbiScanner, ReaderStop, Residues, Scanned, Sink, WithDeflines};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScanRecord {
    /// The title up to its first space (empty without a title), with bytes that are not
    /// UTF-8 replaced.
    pub id: String,
    /// Offset of the defline's `>` (0 for a first record without a defline).
    pub header_offset: u64,
    /// Offset of the first byte after the defline (0 for a first record without a defline).
    pub sequence_offset: u64,
    /// Offset of the next defline, or the end of the input.
    pub end_offset: u64,
    /// The number of letters that the reader stores (a gap line's too).
    pub length: u64,
    /// Count of every stored letter, upper-cased.
    pub residue_counts: ResidueCounts,
}

/// The count of each letter that a record stores: the letters present, in byte order, each with
/// its count (never 0), so a record keeps as many counts as it has distinct letters. A count has 32
/// bits, which hold the letters of every record that LOSAT reads (`MAX_RECORD_LETTERS`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResidueCounts(Box<[(u8, u32)]>);

impl ResidueCounts {
    /// The counts of the bytes from `first` on, those that are not 0, which are `present` of them. The
    /// scan refuses a record of more than `MAX_RECORD_LETTERS` letters at the end of the line that
    /// passes them (`Records::line_end`), before it takes the counts, and the engine's reader does too.
    fn new<const N: usize>(first: u8, counts: &[u64; N], present: usize) -> Self {
        let mut kept = Vec::with_capacity(present);
        for (at, &count) in counts.iter().enumerate() {
            if count != 0 {
                let count = u32::try_from(count).expect("a record's letters fit in 32 bits");
                kept.push((first + at as u8, count));
            }
        }
        debug_assert_eq!(kept.len(), present);
        Self(kept.into_boxed_slice())
    }

    /// The count of `letter` (0 when the record does not store it).
    pub fn get(&self, letter: u8) -> u64 {
        self.0
            .binary_search_by_key(&letter, |&(byte, _)| byte)
            .map_or(0, |at| u64::from(self.0[at].1))
    }

    /// The letters present, in byte order, with their counts.
    pub fn iter(&self) -> impl Iterator<Item = (u8, u64)> + '_ {
        self.0
            .iter()
            .map(|&(letter, count)| (letter, u64::from(count)))
    }

    /// The number of letters present.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the record stores no letter.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The count of every byte.
    pub fn to_counts(&self) -> [u64; 256] {
        let mut counts = [0; 256];
        for (letter, count) in self.iter() {
            counts[letter as usize] = count;
        }
        counts
    }

    /// The counts of the bytes whose count is not 0 (tests build records with it; the scan's tally is the one producer).
    #[cfg(test)]
    pub fn from_counts(counts: &[u64; 256]) -> Self {
        let present = counts.iter().filter(|&&count| count != 0).count();
        Self::new(0, counts, present)
    }
}

/// Why a scan failed: the reader's refusal, which the reading of the input with the same reader
/// gives too, as the command line's reading of the file does. The reader's error (`CheckDataLine`)
/// does not fail the scan: it ends the records before it (`Scanned::stop`, line WQA's D10,
/// 2026-11-19).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ScanError {
    /// The reader's refusal of the input in the command line's words: a first line that NCBI's
    /// data loaders would fetch as a Seq-id, or a record longer than LOSAT reads. `record` is the
    /// offset where the refused record starts; the records before it are whole.
    Refused { message: String, record: u64 },
}

impl ScanError {
    /// The message, as `scan_end` reports it.
    pub fn message(&self) -> &str {
        match self {
            ScanError::Refused { message, .. } => message,
        }
    }
}

impl std::fmt::Display for ScanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.message())
    }
}

/// A streaming scan of one input with the reader of a program's input.
pub struct Scanner(NcbiScanner);

impl Scanner {
    /// A scan with the reader `config` (`store::reader_config`).
    pub fn new(config: ReaderConfig) -> Self {
        Self(NcbiScanner::new(config))
    }

    /// Scans the next chunk of the input.
    pub fn feed(&mut self, chunk: &[u8]) {
        self.0.feed(chunk);
    }

    /// Ends the input and returns the records and the reader's error that ended them, or the
    /// reader's refusal.
    pub fn finish(self) -> Result<Scanned, ScanError> {
        self.0.finish()
    }
}

/// Scans a whole input with the reader `config`.
pub fn scan_ncbi<'a>(
    input: impl Into<Input<'a>>,
    config: ReaderConfig,
) -> Result<Scanned, ScanError> {
    ScannedReading::new(input.into(), NcbiScanner::new(config))
        .end()
        .map(|(records, stop)| Scanned { records, stop })
}

/// The refusal of a record longer than LOSAT reads, before a reader holds what it read of it (such
/// a record does not fit in the browser). Only an input of more bytes than that has one, but for
/// the letters of a gap line, which have no bytes: no other input is read here.
fn long_record_refused(
    input: Input<'_>,
    config: ReaderConfig,
) -> Result<Result<(), ScanError>, String> {
    if input.len() as u64 <= MAX_RECORD_LETTERS {
        return Ok(Ok(()));
    }
    input.whole(scan_ncbi(input, config).map(|_| ()))
}

/// What a scan's sink holds, the reader's error that ended the records, and what a reading beside the
/// scan gave; or the scan's refusal.
pub type ScannedRead<S, T> = Result<(S, Option<ReaderStop>, T), ScanError>;

/// What the scan with the reader `config` and `read` make of `input`, which the host gives once: the
/// scan's records, the reader's error that ended them, and what `read` gave. A refusal goes before
/// what `read` says, and the host's failure before both.
pub fn read_scanned<'a, S: Sink, T>(
    input: Input<'a>,
    config: ReaderConfig,
    sink: S,
    read: impl FnOnce(&ScannedReading<'a, S>) -> T,
) -> Result<ScannedRead<S, T>, String> {
    if let Err(refusal) = long_record_refused(input, config)? {
        return Ok(Err(refusal));
    }
    let reading = ScannedReading::new(input, NcbiScanner::with_sink(config, sink));
    let made = read(&reading);
    let scanned = input.whole(reading.end())?;
    Ok(scanned.map(|(sink, stop)| (sink, stop, made)))
}

/// An input whose first reading gives its bytes to a scan too. A scan that refuses the input ends
/// the reading.
pub struct ScannedReading<'a, S> {
    input: Input<'a>,
    scan: RefCell<Scan<S>>,
}

struct Scan<S> {
    scanner: NcbiScanner<S>,
    /// How many bytes of the input the scanner has had.
    fed: usize,
}

impl<S: Sink> Scan<S> {
    /// Takes `bytes`, which are at `offset` of the input and not past `fed`.
    fn take(&mut self, offset: usize, bytes: &[u8]) {
        if let Some(next) = bytes.get(self.fed - offset..) {
            self.scanner.feed(next);
            self.fed += next.len();
        }
    }
}

impl<'a, S: Sink> ScannedReading<'a, S> {
    fn new(input: Input<'a>, scanner: NcbiScanner<S>) -> Self {
        let scan = RefCell::new(Scan { scanner, fed: 0 });
        Self { input, scan }
    }

    /// Scans the bytes that no reading has had, and ends the scan.
    fn end(self) -> Result<(S, Option<ReaderStop>), ScanError> {
        let Scan { mut scanner, fed } = self.scan.into_inner();
        if scanner.failure().is_none() {
            self.input.pieces_from(fed, |piece| {
                scanner.feed(piece);
                scanner.failure().is_none()
            });
        }
        scanner.end()
    }
}

impl<S: Sink> InputBytes for ScannedReading<'_, S> {
    type Reader<'r>
        = ScannedReader<'r, S>
    where
        Self: 'r;

    fn reader(&self) -> ScannedReader<'_, S> {
        ScannedReader {
            reader: self.input.reader(),
            offset: 0,
            scan: &self.scan,
        }
    }
}

pub struct ScannedReader<'r, S> {
    reader: InputReader<'r>,
    offset: usize,
    scan: &'r RefCell<Scan<S>>,
}

impl<S: Sink> BytesReader for ScannedReader<'_, S> {
    type Growth = <InputReader<'static> as BytesReader>::Growth;

    fn left(&self) -> usize {
        self.reader.left()
    }
}

impl<S: Sink> Read for ScannedReader<'_, S> {
    fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
        let read = self.reader.read(into)?;
        let mut scan = self.scan.borrow_mut();
        scan.take(self.offset, &into[..read]);
        if scan.scanner.refused() {
            return Err(io::Error::other("the scan refused the input"));
        }
        self.offset += read;
        Ok(read)
    }
}

/// Writes the *scan* answer (docs/web/abi_v2.md §9, version 23): the records as columns 0 to 7 of
/// input 0 on stream 16 (`columns::ColumnWriter`: IDs, lengths, the three offsets, and the letter
/// counts as count ends, letters and values), and returns the JSON of stream 2, the number of
/// records and the reader's error that ended them (`reader_error`, line WQA's D10, 2026-11-19).
pub fn write_answer(scanned: &Scanned) -> Result<String, String> {
    use crate::columns::*;
    use std::fmt::Write as _;
    let records = &scanned.records;
    let mut columns = ColumnWriter::new();
    columns.ids(0, IDS, records.iter().map(|record| &record.id))?;
    columns.numbers(0, LENGTHS, records.iter().map(|record| record.length));
    columns.numbers(0, HEADER_OFFSETS, records.iter().map(|r| r.header_offset));
    columns.numbers(
        0,
        SEQUENCE_OFFSETS,
        records.iter().map(|r| r.sequence_offset),
    );
    columns.numbers(0, END_OFFSETS, records.iter().map(|r| r.end_offset));
    let count_ends = records.iter().scan(0, |end, record| {
        *end += record.residue_counts.len() as u64;
        Some(*end)
    });
    columns.numbers(0, COUNT_ENDS, count_ends);
    let counts = || {
        records
            .iter()
            .flat_map(|record| record.residue_counts.iter())
    };
    columns.bytes(0, COUNT_LETTERS, counts().map(|(letter, _)| letter));
    columns.numbers(0, COUNT_VALUES, counts().map(|(_, count)| count));
    let mut out = format!("{{\"record_count\":{}", records.len());
    if let Some(stop) = &scanned.stop {
        let _ = write!(
            out,
            ",\"reader_error\":{{\"offset\":{},\"defline\":{},\"message\":",
            stop.offset, stop.defline
        );
        crate::json::string(&mut out, &stop.message);
        out.push('}');
    }
    out.push('}');
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record whose defline starts at `at`.
    fn record(id: &str, at: u64, residue_counts: ResidueCounts) -> ScanRecord {
        ScanRecord {
            id: id.to_string(),
            header_offset: at,
            sequence_offset: at + 3,
            end_offset: at + 40,
            length: residue_counts.iter().map(|(_, count)| count).sum(),
            residue_counts,
        }
    }

    // The *scan* answer gives a record's counts in byte order, every byte, the letter on column 6
    // and the count on column 7, with the number of counts up to each record on column 5; a record
    // without letters has none. Rendered as version 20 wrote them, the records are the same:
    // printable ASCII (0x21..0x7e) its own key, in JSON's escapes, and every other byte "0xNN".
    #[test]
    fn residue_counts_are_keyed_by_letter_or_by_the_byte_in_hex() {
        let mut counts = [0u64; 256];
        for (byte, count) in [
            (0x00, 1),
            (0x20, 2),
            (0x21, 3),
            (b'"', 4),
            (b'\\', 5),
            (0x7e, 6),
            (0x7f, 7),
            (0xff, 8),
        ] {
            counts[byte as usize] = count;
        }
        let residue_counts = ResidueCounts::from_counts(&counts);
        assert_eq!(residue_counts.iter().count(), 8);
        assert_eq!(residue_counts.len(), 8);
        assert_eq!(residue_counts.to_counts(), counts);
        assert_eq!(residue_counts.get(0x7f), 7);
        assert_eq!(residue_counts.get(b'A'), 0);
        let empty = ResidueCounts::from_counts(&[0; 256]);
        assert_eq!(empty.iter().count(), 0);
        assert!(empty.is_empty());
        let scanned = Scanned {
            records: [
                record("a", 0, residue_counts.clone()),
                record("b", 40, empty),
                record("c", 80, residue_counts),
            ]
            .into_iter()
            .collect(),
            stop: None,
        };
        crate::columns::captured::take();
        let answer = write_answer(&scanned).unwrap();
        assert_eq!(answer, r#"{"record_count":3}"#);
        let columns = crate::columns::captured::take();
        assert_eq!(columns.numbers(0, crate::columns::COUNT_ENDS), [8, 8, 16]);
        let letters = [0x00, 0x20, 0x21, b'"', b'\\', 0x7e, 0x7f, 0xff];
        assert_eq!(
            columns.bytes(0, crate::columns::COUNT_LETTERS),
            [letters, letters].concat()
        );
        assert_eq!(
            columns.numbers(0, crate::columns::COUNT_VALUES),
            [[1, 2, 3, 4, 5, 6, 7, 8], [1, 2, 3, 4, 5, 6, 7, 8]].concat()
        );
        assert_eq!(columns.ids(0, crate::columns::IDS), ["a", "b", "c"]);
        assert_eq!(columns.numbers(0, crate::columns::LENGTHS), [36, 0, 36]);
        assert_eq!(
            columns.numbers(0, crate::columns::HEADER_OFFSETS),
            [0, 40, 80]
        );
        assert_eq!(
            columns.numbers(0, crate::columns::SEQUENCE_OFFSETS),
            [3, 43, 83]
        );
        assert_eq!(
            columns.numbers(0, crate::columns::END_OFFSETS),
            [40, 80, 120]
        );
        assert_eq!(
            columns.scan_json(&answer),
            concat!(
                r#"{"records":[{"index":0,"id":"a","header_offset":0,"sequence_offset":3,"#,
                r#""end_offset":40,"length":36,"residue_counts":{"0x00":1,"0x20":2,"!":3,"\"":4,"#,
                r#""\\":5,"~":6,"0x7f":7,"0xff":8}},{"index":1,"id":"b","header_offset":40,"#,
                r#""sequence_offset":43,"end_offset":80,"length":0,"residue_counts":{}},"#,
                r#"{"index":2,"id":"c","header_offset":80,"sequence_offset":83,"#,
                r#""end_offset":120,"length":36,"residue_counts":{"0x00":1,"0x20":2,"!":3,"\"":4,"#,
                r#""\\":5,"~":6,"0x7f":7,"0xff":8}}]}"#
            )
        );
    }

    // Counts up to that of the longest record come back as they were, and one past 32 bits is not cut to
    // them.
    #[test]
    fn residue_counts_hold_the_letters_of_the_longest_record() {
        let mut counts = [0u64; 256];
        counts[0x00] = 1;
        counts[b'A' as usize] = MAX_RECORD_LETTERS;
        counts[0xff] = u64::from(u16::MAX) + 1;
        let kept = ResidueCounts::from_counts(&counts);
        assert_eq!(kept.to_counts(), counts);
        assert_eq!(kept.get(b'A'), MAX_RECORD_LETTERS);
        let present = [(0x00, 1), (b'A', MAX_RECORD_LETTERS), (0xff, 65_536)];
        assert!(kept.iter().eq(present));
        counts[b'A' as usize] = 1 << 32;
        assert!(std::panic::catch_unwind(|| ResidueCounts::from_counts(&counts)).is_err());
    }

    // An input without records: the number 0, no frame, and the reader's error that ended the
    // input before its first record, as version 20 gave it.
    #[test]
    fn an_answer_without_records_sends_no_frame() {
        crate::columns::captured::take();
        let mut scanned = Scanned {
            records: RecordList::default(),
            stop: None,
        };
        assert_eq!(write_answer(&scanned).unwrap(), r#"{"record_count":0}"#);
        let columns = crate::columns::captured::take();
        assert!(columns.fields().is_empty());
        assert_eq!(
            columns.scan_json(r#"{"record_count":0}"#),
            r#"{"records":[]}"#
        );
        scanned.stop = Some(ReaderStop {
            offset: 0,
            defline: false,
            message: "a \"line\"".to_string(),
        });
        let answer = write_answer(&scanned).unwrap();
        assert_eq!(
            answer,
            r#"{"record_count":0,"reader_error":{"offset":0,"defline":false,"message":"a \"line\""}}"#
        );
        assert_eq!(
            crate::columns::captured::take().scan_json(&answer),
            r#"{"records":[],"reader_error":{"offset":0,"defline":false,"message":"a \"line\""}}"#
        );
    }
}
