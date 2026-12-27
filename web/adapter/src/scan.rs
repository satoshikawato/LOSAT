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

mod ncbi;

use losat::web_adapter::ReaderConfig;

pub(crate) use ncbi::Tally;
pub use ncbi::{NcbiScanner, ReaderStop, Residues, Scanned, Sink};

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
/// its count (never 0), so a record keeps as many counts as it has distinct letters.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResidueCounts(Box<[(u8, u64)]>);

impl ResidueCounts {
    /// The count of `letter` (0 when the record does not store it).
    pub fn get(&self, letter: u8) -> u64 {
        self.0
            .binary_search_by_key(&letter, |&(byte, _)| byte)
            .map_or(0, |at| self.0[at].1)
    }

    /// The letters present, in byte order, with their counts.
    pub fn iter(&self) -> impl Iterator<Item = (u8, u64)> + '_ {
        self.0.iter().copied()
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
        Self(
            (0..=u8::MAX)
                .zip(counts)
                .filter(|&(_, &count)| count != 0)
                .map(|(letter, &count)| (letter, count))
                .collect(),
        )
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

/// Scans a whole input at once with the reader `config`.
pub fn scan_ncbi(input: &[u8], config: ReaderConfig) -> Result<Scanned, ScanError> {
    let mut scanner = NcbiScanner::new(config);
    scanner.feed(input);
    scanner.finish()
}

/// The *scan* response (docs/web/abi_v2.md §9): the records, and the reader's error that ended
/// them (`reader_error`, line WQA's D10, 2026-11-19).
pub fn to_json(scanned: &Scanned) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("{\"records\":[");
    for (index, record) in scanned.records.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        let _ = write!(out, "{{\"index\":{index},\"id\":");
        crate::json::string(&mut out, &record.id);
        let _ = write!(
            out,
            ",\"header_offset\":{},\"sequence_offset\":{},\"end_offset\":{},\"length\":{}",
            record.header_offset, record.sequence_offset, record.end_offset, record.length
        );
        out.push_str(",\"residue_counts\":{");
        for (at, (byte, count)) in record.residue_counts.iter().enumerate() {
            if at > 0 {
                out.push(',');
            }
            // Printable ASCII residues are their own keys; other bytes are "0xNN".
            let key = if (0x21..=0x7e).contains(&byte) {
                (byte as char).to_string()
            } else {
                format!("0x{byte:02x}")
            };
            crate::json::string(&mut out, &key);
            let _ = write!(out, ":{count}");
        }
        out.push_str("}}");
    }
    out.push(']');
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
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(id: &str, residue_counts: ResidueCounts) -> ScanRecord {
        ScanRecord {
            id: id.to_string(),
            header_offset: 0,
            sequence_offset: 3,
            end_offset: 40,
            length: 36,
            residue_counts,
        }
    }

    // The *scan* JSON keys a count by its byte: printable ASCII (0x21..0x7e) is its own key, in
    // JSON's escapes, and every other byte is "0xNN"; a record without letters has no key.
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
        assert_eq!(residue_counts.to_counts(), counts);
        assert_eq!(residue_counts.get(0x7f), 7);
        assert_eq!(residue_counts.get(b'A'), 0);
        let empty = ResidueCounts::from_counts(&[0; 256]);
        assert_eq!(empty.iter().count(), 0);
        let scanned = Scanned {
            records: vec![record("a", residue_counts), record("b", empty)],
            stop: None,
        };
        assert_eq!(
            to_json(&scanned),
            concat!(
                r#"{"records":[{"index":0,"id":"a","header_offset":0,"sequence_offset":3,"#,
                r#""end_offset":40,"length":36,"residue_counts":{"0x00":1,"0x20":2,"!":3,"\"":4,"#,
                r#""\\":5,"~":6,"0x7f":7,"0xff":8}},{"index":1,"id":"b","header_offset":0,"#,
                r#""sequence_offset":3,"end_offset":40,"length":36,"residue_counts":{}}]}"#
            )
        );
    }
}
