//! The letters of records of a FASTA input (docs/web/abi_v2.md §4, §5): the index scan
//! (`scan/ncbi.rs`, the engine's reader of the input) over the bytes that the host gives, with the
//! letters that the reader stores for the records of the wanted numbers going out on stream 14.
//! The letters are those that the scan counts (`length`, `residue_counts`): upper-cased, `T` for
//! `U` in nucleotide input, the `N` or `X` of a `>?` gap line. LOSAT Web extracts sequences with
//! it, so that the application has no reader of FASTA of its own.
//!
//! The host gives the bytes of one record alone (the index's `header_offset` to `end_offset`,
//! record 0), or, for an input that has both a CR without its LF and an LF, the whole input and the
//! numbers of the records in it: NCBI's line reader carries what it learnt of the line ends from
//! record to record, and joins or drops bytes there (`tests/scan_ncbi_properties.rs` holds this
//! rule against the reader). One reading gives them all, as it passes every record before the last.

use losat::web_adapter::ReaderConfig;

use crate::emit::{emit, CHUNK, STREAM_LETTERS};
use crate::scan::{NcbiScanner, Residues, ScanRecord, Sink};

/// The bytes of a record's number at the start of a frame of stream 14.
const NUMBER: usize = 4;

/// The sink of the scan that keeps the letters of the wanted records only.
struct Letters {
    /// The numbers of the wanted records, rising.
    wanted: Vec<u32>,
    /// How many of them have ended.
    ended: usize,
    /// The records still to come before the next wanted one: 0 while its letters come.
    before: u32,
    /// The next frame of stream 14: the wanted record's number, then its letters not sent yet;
    /// shorter than `CHUNK` between two calls.
    frame: Vec<u8>,
}

impl Letters {
    /// Starts the frames of the next wanted record, `before` records from here.
    fn expect(&mut self, record: u32, before: u32) {
        self.before = before;
        self.frame.clear();
        self.frame.extend_from_slice(&record.to_le_bytes());
    }

    /// Sends the letters that are there, if any.
    fn send(&mut self) {
        if self.frame.len() > NUMBER {
            emit(STREAM_LETTERS, &self.frame);
            self.frame.truncate(NUMBER);
        }
    }
}

impl Sink for Letters {
    fn data(&mut self, mut bytes: &[u8], residues: &Residues) {
        while self.before == 0 && !bytes.is_empty() {
            let (now, later) = bytes.split_at(bytes.len().min(CHUNK - self.frame.len()));
            let stored = now.iter().filter_map(|&byte| residues.stored(byte));
            self.frame.extend(stored);
            if self.frame.len() == CHUNK {
                self.send();
            }
            bytes = later;
        }
    }

    fn letters(&mut self, letter: u8, count: u32) {
        if self.before != 0 {
            return;
        }
        let mut count = count as usize;
        // A gap line is a run of up to 2,147,483,647 letters: the frames send it in pieces.
        while count > 0 {
            let take = count.min(CHUNK - self.frame.len());
            self.frame.resize(self.frame.len() + take, letter);
            count -= take;
            if self.frame.len() == CHUNK {
                self.send();
            }
        }
    }

    fn record(&mut self, _record: ScanRecord) {
        if self.before != 0 {
            self.before -= 1;
            return;
        }
        self.send();
        let record = self.wanted[self.ended];
        self.ended += 1;
        if let Some(&next) = self.wanted.get(self.ended) {
            self.expect(next, next - record - 1);
        }
    }

    fn done(&self) -> bool {
        self.ended == self.wanted.len()
    }
}

/// The reading of the letters of an input's records, from `begin` to `end`.
pub struct LetterReading {
    scanner: NcbiScanner<Letters>,
}

impl LetterReading {
    /// The reading of the letters of the records `records` (0-based numbers, each above the one
    /// before it) of an input read with the reader `config` (`store::reader_config`).
    pub fn begin(config: ReaderConfig, records: Vec<u32>) -> Result<Self, String> {
        if let Some(pair) = records.windows(2).find(|pair| pair[0] >= pair[1]) {
            return Err(format!(
                "the records to read are not in rising order: {} comes after {}",
                pair[1], pair[0]
            ));
        }
        let first = records.first().copied();
        let mut letters = Letters {
            wanted: records,
            ended: 0,
            before: 0,
            frame: Vec::new(),
        };
        if let Some(first) = first {
            letters.expect(first, first);
        }
        Ok(Self {
            scanner: NcbiScanner::with_sink(config, letters),
        })
    }

    /// Reads the next bytes of the input; the letters of the wanted records go out on stream 14,
    /// each time a frame is full and at a record's end. Gives whether the last of them has ended
    /// (the reading needs no more of the input), or fails in the reader's words when the reader
    /// refuses the input or meets its error at that record or before it.
    pub fn chunk(&mut self, bytes: &[u8]) -> Result<bool, String> {
        self.scanner.feed(bytes);
        match self.scanner.failure() {
            Some(message) => Err(message.to_string()),
            None => Ok(self.scanner.sink().done()),
        }
    }

    /// The end of the input: sends the letters that are left, or fails in the reader's words, or
    /// when the input lacks a wanted record.
    pub fn end(self) -> Result<(), String> {
        let (letters, stop) = self
            .scanner
            .end()
            .map_err(|error| error.message().to_string())?;
        let Some(record) = letters.wanted.get(letters.ended) else {
            return Ok(());
        };
        Err(match stop {
            Some(stop) => stop.message,
            None => format!(
                "record {record} is not in the input, which has {} records",
                record - letters.before
            ),
        })
    }
}
