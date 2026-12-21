//! The letters of one record of a FASTA input (docs/web/abi_v2.md §4, §5, §9): the index scan
//! (`scan/ncbi.rs`, the engine's reader of the input) over the bytes that the host gives, with the
//! letters that the reader stores for the record of a number going out on stream 14. The letters
//! are those that the scan counts (`length`, `residue_counts`): upper-cased, `T` for `U` in
//! nucleotide input, the `N` or `X` of a `>?` gap line. LOSAT Web extracts a sequence with it, so
//! that the application has no reader of FASTA of its own.
//!
//! The host gives the bytes of the record alone (the index's `header_offset` to `end_offset`,
//! record 0), or, for an input that has both a CR without its LF and an LF, the whole input and the
//! record's number in it: NCBI's line reader carries what it learnt of the line ends from record to
//! record, and joins or drops bytes there (`tests/scan_ncbi_properties.rs` holds
//! this rule against the reader).

use losat::web_adapter::ReaderConfig;

use crate::emit::{emit, CHUNK, STREAM_LETTERS};
use crate::scan::{NcbiScanner, ScanRecord, Sink};

/// The sink of the scan that keeps the letters of the record `record` only.
struct Letters {
    /// The records still to come before the wanted one ends, itself included: 1 while its letters
    /// come, 0 once it has ended.
    remaining: u64,
    /// The letters not sent yet, less than `CHUNK` between two calls.
    buffer: Vec<u8>,
    /// The number of letters of the record, once it has ended.
    length: u64,
}

impl Letters {
    fn send(&mut self) {
        emit(STREAM_LETTERS, &self.buffer);
        self.buffer.clear();
    }
}

impl Sink for Letters {
    fn letters(&mut self, letter: u8, count: u32) {
        if self.remaining != 1 {
            return;
        }
        let mut count = count as usize;
        // A gap line is a run of up to 2,147,483,647 letters: the buffer sends it in pieces.
        while count > 0 {
            let take = count.min(CHUNK - self.buffer.len());
            self.buffer.resize(self.buffer.len() + take, letter);
            count -= take;
            if self.buffer.len() == CHUNK {
                self.send();
            }
        }
    }

    fn record(&mut self, record: ScanRecord) {
        self.remaining -= 1;
        if self.remaining == 0 {
            self.length = record.length;
            self.send();
        }
    }

    fn done(&self) -> bool {
        self.remaining == 0
    }
}

/// The reading of one record's letters, from `begin` to `end`.
pub struct LetterReading {
    scanner: NcbiScanner<Letters>,
    record: u32,
}

impl LetterReading {
    /// The reading of the letters of record `record` (0-based) of an input read with the reader
    /// `config` (`store::reader_config`).
    pub fn begin(config: ReaderConfig, record: u32) -> Self {
        let letters = Letters {
            remaining: u64::from(record) + 1,
            buffer: Vec::new(),
            length: 0,
        };
        Self {
            scanner: NcbiScanner::with_sink(config, letters),
            record,
        }
    }

    /// Reads the next bytes of the input; the record's letters go out on stream 14, each time
    /// `CHUNK` of them are there and at the record's end. Gives whether the record has ended (the
    /// reading needs no more of the input), or fails in the reader's words when the reader refuses
    /// the input or meets its error at the record or before it.
    pub fn chunk(&mut self, bytes: &[u8]) -> Result<bool, String> {
        self.scanner.feed(bytes);
        match self.scanner.failure() {
            Some(message) => Err(message.to_string()),
            None => Ok(self.scanner.sink().done()),
        }
    }

    /// The end of the input: sends the letters that are left and gives the record's number of
    /// letters, or fails in the reader's words, or when the input has no such record.
    pub fn end(self) -> Result<u64, String> {
        let record = self.record;
        let (letters, stop) = self
            .scanner
            .end()
            .map_err(|error| error.message().to_string())?;
        if letters.done() {
            return Ok(letters.length);
        }
        Err(match stop {
            Some(stop) => stop.message,
            None => format!(
                "record {record} is not in the input, which has {} records",
                u64::from(record) + 1 - letters.remaining
            ),
        })
    }
}
