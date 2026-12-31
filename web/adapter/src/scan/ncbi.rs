//! The index scan (docs/web/abi_v2.md §9): the records that NCBI BLAST+'s FASTA input source reads,
//! as the engine reads them (the engine's `fasta_reader`, the port of `CBlastFastaInputSource`,
//! `CFastaReader` and `CStreamLineReader`), from the bytes of a file
//! (`losat::web_adapter::FastaInputSource::from_bytes`), with the reader of a program's input
//! (`ReaderConfig`: the program, the role, its flags and whether NCBI's data loaders are on).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:319-345
//! Kind 1 has the flags of nucleotide input (`fAssumeNuc`: BLASTN, TBLASTX, the TBLASTN
//! subject, the BLASTX query), kind 2 those of protein input (`fAssumeProt`: BLASTP, the TBLASTN
//! query, the BLASTX subject).
//!
//! The scan takes the input in chunks of any size and holds only a header's first word, the first
//! line of an input whose first line may be a Seq-id (with the data loaders on), the line of a `>?`
//! gap line, at most 70 bytes of a record's first data line and at most 257 bytes whose loss is not
//! yet decided; the scan of `register` also holds each defline while it reads it, and keeps those
//! that may not be `>` and the title (`WithDeflines`). The line reader hands the record reader the
//! bytes of a line in runs, as long as the chunk and the line give them (`Lines::feed`), so that a
//! line's letters are counted together and not a byte at a time. It writes no messages. Each record
//! is reported with every record that the reader returns (records without residues too): the ID is
//! the title up to its first space (empty without a title), the length is the number of letters
//! that the reader stores (a gap line's letters too, counted by the reader's own parser of gap
//! lines, `losat::web_adapter::gap_line_letters`), and `residue_counts` counts them upper-cased
//! (`U` is `T` for kind 1, as the reader stores it; a gap's letters are `N` for kind 1, `X` for
//! kind 2).
//!
//! The scan fails with the reader's errors, in the reader's order and words: `CheckDataLine`, and
//! the refusals of the reader of the program's input, which the command line makes too: a first
//! line that NCBI's data loaders would read as a Seq-id (with the data loaders on), and a record
//! longer than 2147483647 letters (`losat::web_adapter::record_too_long`, which the scan gives
//! because such a record does not fit in the reader's memory in the browser). Until line WQA's
//! D13 (2026-11-20) the scan also reported where each residue was (`line_layout`), which no
//! application read, and refused a `>?` gap line and lines that NCBI's line reader joins for it:
//! inputs that the command line reads.

use losat::web_adapter::{
    defline_named_molecule, gap_letter, gap_line_letters, losat_text, record_too_long,
    DataLineAlphabet, FastaInputSource, ReadError, ReaderConfig, MAX_RECORD_LETTERS,
};

use super::{ResidueCounts, ScanError, ScanRecord};

/// Bytes of a regular file that an `ifstream` buffers at once (`FastaStream::new` in
/// `LOSAT/src/blastinput/fasta_reader/stream.rs`, checked against an independent C++ oracle).
const FILE_WINDOW: u64 = 8191;

// NCBI reference (598d8ae6): c++/src/corelib/stream_utils.cpp:117
const MIN_BUF_SIZE: u64 = 4096;

// NCBI reference (598d8ae6): c++/src/corelib/stream_utils.cpp:413-417
const STEP_BACK_MAX: usize = (MIN_BUF_SIZE >> 4) as usize;

/// `CheckDataLine`'s window.
const CHECK_WINDOW: usize = 70;

/// The letter that the reader stores for each byte of a record's data, upper-case (`A` to `Z` or
/// `*`), and 0 for a byte that it does not store.
pub struct Residues([u8; 256]);

impl Residues {
    /// The letter stored for `byte`, if any.
    #[inline]
    pub fn stored(&self, byte: u8) -> Option<u8> {
        let letter = self.0[byte as usize];
        (letter != 0).then_some(letter)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:854-935
// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1444-1448
// NCBI reference (598d8ae6): c++/src/util/sequtil/sequtil_tables.cpp:392-457
// `bIsNuc` is `fAssumeNuc`; `bAllowLetterGaps` is false (no `fParseGaps`); `-`, white space
// and bad bytes are not stored (`fHyphensIgnoreAndWarn`), and `;` ends a line's data.
// When `program_protein` is false: `U`/`u` maps to `b'T'`, and if `parse_protein` is true
// (`CFastaReader::xSetSeqMol` named protein), non-IUPACna protein letters map to `b'N'`
// (`pack_protein_read_nucleotide`). When `program_protein` is true, kept letters are stored
// upper-cased (`U` stays `b'U'`).
const fn residue_table(parse_protein: bool, program_protein: bool) -> Residues {
    let mut table = [0; 256];
    let nucleotide = b"ABCDGHKMRSTUVWYN";
    let mut index = 0;
    while index < nucleotide.len() {
        let upper = nucleotide[index];
        let stored = if !program_protein && upper == b'U' {
            b'T'
        } else {
            upper
        };
        table[upper as usize] = stored;
        table[upper.to_ascii_lowercase() as usize] = stored;
        index += 1;
    }
    if parse_protein {
        let protein_only = b"EFIJLOPQZX";
        let mut index = 0;
        while index < protein_only.len() {
            let upper = protein_only[index];
            let stored = if program_protein { upper } else { b'N' };
            table[upper as usize] = stored;
            table[upper.to_ascii_lowercase() as usize] = stored;
            index += 1;
        }
        table[b'*' as usize] = if program_protein { b'*' } else { b'N' };
    }
    Residues(table)
}

static NUC_FOR_NUC: Residues = residue_table(false, false);
static PROT_FOR_NUC: Residues = residue_table(true, false);
static NUC_FOR_PROT: Residues = residue_table(false, true);
static PROT_FOR_PROT: Residues = residue_table(true, true);

fn select_residue_table(parse_protein: bool, program_protein: bool) -> &'static Residues {
    match (parse_protein, program_protein) {
        (false, false) => &NUC_FOR_NUC,
        (true, false) => &PROT_FOR_NUC,
        (false, true) => &NUC_FOR_PROT,
        (true, true) => &PROT_FOR_PROT,
    }
}

/// `isspace` of the C locale (`TruncateSpaces_Unsafe`, `ParseDefline`); CR and LF never
/// reach a line's content.
const fn space(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:167-173
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Eol {
    Unknown,
    Cr,
    Lf,
    CrLf,
    Mixed,
}

/// The pushback of a line's tail after a CR in the CRLF style (the first pushback of a
/// file that can be followed by a second one).
struct FirstPush {
    /// Offset of the first pushed-back byte.
    start: u64,
    /// Offset of the LF that ended the physical line (consumed, not pushed back).
    lf: Option<u64>,
}

/// NCBI's `CStreamLineReader` over the bytes of a file, pushed in chunks: the bytes of the lines
/// (`Records::content`) and their ends of line (`Records::delimiter`, `Records::line_end`) go to
/// the record reader in the order of the input. The line reader's states are those of
/// `FastaStream` and `LineReader` in the engine; a pushed-back tail is read again in the input's
/// order, so the pushback is the end-of-line byte that it skips and the style that reads the tail.
/// The bytes that end no line and are in none do not reach the record reader: the end-of-line byte
/// that the line reader consumes without ending a line (the LF after a CR that it pushed back, the
/// CR after an LF that it pushed back), and the tail lost to the pushback's end-of-file state.
struct Lines {
    eol: Eol,
    /// Offset of the next byte.
    offset: u64,
    /// A CR ended the line (`Unknown`, `Cr`, `Mixed`): an LF next is part of its end of line.
    cr_end: bool,
    /// The line has a CR (`Lf`, `CrLf`): an LF next makes it a CRLF.
    lf_cr: bool,
    drop_lf: bool,
    drop_cr: bool,
    first_push: Option<FirstPush>,
    /// The bytes after an LF of a CR-style line read through the pushback buffer (the
    /// second pushback, whose bytes may be lost) and the offset of the first.
    held: Option<(u64, Vec<u8>)>,
}

impl Lines {
    fn new() -> Self {
        Self {
            eol: Eol::Unknown,
            offset: 0,
            cr_end: false,
            lf_cr: false,
            drop_lf: false,
            drop_cr: false,
            first_push: None,
            held: None,
        }
    }

    /// Reads the next chunk of the input, until the record reader needs no more of it.
    fn feed<S: Sink>(&mut self, mut chunk: &[u8], records: &mut Records<S>) {
        while !chunk.is_empty() && !records.halted() {
            // The bytes before the next CR or LF are the line's, whatever the style, unless a CR
            // before them is still to be judged or they may be lost. A CR or LF goes alone.
            let end = |byte: u8| (byte == b'\n') | (byte == b'\r');
            let run = if self.cr_end || self.lf_cr || self.held.is_some() || end(chunk[0]) {
                0
            } else {
                before(chunk, end)
            };
            if run > 0 {
                records.content(&chunk[..run], self.offset);
                self.offset += run as u64;
                chunk = &chunk[run..];
            } else {
                self.byte(chunk[0], records);
                chunk = &chunk[1..];
            }
        }
    }

    /// The next byte of the input.
    fn byte<S: Sink>(&mut self, byte: u8, records: &mut Records<S>) {
        let offset = self.offset;
        self.offset += 1;
        if let Some((_, held)) = self.held.as_mut() {
            if byte != b'\r' {
                held.push(byte);
                if held.len() > STEP_BACK_MAX {
                    // More than 256 bytes are pushed back into a new buffer, which clears
                    // the end-of-file state: nothing is lost.
                    self.release(records);
                }
                return;
            }
            // The CR that ends the line: the second pushback is not at the end of the input.
            self.release(records);
        }
        self.visible(byte, offset, records);
    }

    fn release<S: Sink>(&mut self, records: &mut Records<S>) {
        if let Some((start, held)) = self.held.take() {
            for (index, &byte) in held.iter().enumerate() {
                self.visible(byte, start + index as u64, records);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:219-243
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:245-268
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:271-281
    // NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:90-102
    /// One byte that the line reader reads (not held). A CR in the LF or CRLF style that
    /// is not followed by its LF ends the line and pushes the rest of the physical line
    /// back: the LF that ended the physical line was consumed (`drop_lf`), and the rest is
    /// read in the mixed style (from LF) or in the CR style (from CRLF). An LF inside a
    /// CR-style line ends the line and pushes the rest back: the CR that ended the read was
    /// consumed (`drop_cr`), and the rest is read in the mixed style.
    fn visible<S: Sink>(&mut self, byte: u8, offset: u64, records: &mut Records<S>) {
        if byte == b'\n' && self.drop_lf {
            self.drop_lf = false;
            if let Some(push) = self.first_push.as_mut() {
                push.lf = Some(offset);
            }
            return;
        }
        if byte == b'\r' && self.drop_cr {
            self.drop_cr = false;
            return;
        }
        if std::mem::take(&mut self.cr_end) {
            if self.eol == Eol::Unknown {
                self.eol = if byte == b'\n' { Eol::CrLf } else { Eol::Cr };
            }
            if byte == b'\n' {
                records.delimiter(offset);
                records.line_end();
                return;
            }
            records.line_end();
        }
        if std::mem::take(&mut self.lf_cr) {
            if byte == b'\n' {
                // CR LF: the style does not change.
                records.delimiter(offset);
                records.line_end();
                return;
            }
            // A CR inside the line: it ends the line; this byte starts the pushed-back rest.
            records.line_end();
            self.drop_lf = true;
            if self.eol == Eol::CrLf {
                self.eol = Eol::Cr;
                self.first_push = Some(FirstPush {
                    start: offset,
                    lf: None,
                });
            } else {
                self.eol = Eol::Mixed;
            }
        }
        match (self.eol, byte) {
            (Eol::Unknown | Eol::Mixed | Eol::Cr, b'\r') => {
                records.delimiter(offset);
                self.cr_end = true;
            }
            (Eol::Unknown | Eol::Mixed, b'\n') => {
                records.delimiter(offset);
                records.line_end();
                if self.eol == Eol::Unknown {
                    self.eol = Eol::CrLf;
                }
            }
            (Eol::Cr, b'\n') => {
                // The first LF of a CR-style line.
                records.delimiter(offset);
                records.line_end();
                self.eol = Eol::Mixed;
                self.drop_cr = true;
                if self.first_push.is_some() {
                    // A second pushback: its bytes go back into the first one's buffer when
                    // they fit, and the end-of-file state stays if the read ended there.
                    self.held = Some((offset + 1, Vec::new()));
                }
            }
            (Eol::Lf | Eol::CrLf, b'\r') => {
                records.delimiter(offset);
                self.lf_cr = true;
            }
            (Eol::Lf | Eol::CrLf, b'\n') => {
                records.delimiter(offset);
                records.line_end();
                if self.eol == Eol::CrLf {
                    self.eol = Eol::Lf;
                }
            }
            _ => records.content(&[byte], offset),
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/stream_utils.cpp:418-434
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
    /// The end of the input. A second pushback at the end of the input (the CR-style line
    /// ended there) whose bytes all step back into the current pushback buffer keeps the
    /// stream's end-of-file state: `AtEOF` is true and those bytes are lost. A new buffer
    /// (more than 256 bytes, or more than the buffer has read) clears the state.
    fn finish<S: Sink>(&mut self, records: &mut Records<S>) {
        if let Some((start, held)) = self.held.take() {
            let lost = match &self.first_push {
                Some(FirstPush {
                    start: first,
                    lf: Some(lf),
                }) => {
                    !held.is_empty()
                        && last_refill(lf + 1, lf - first, self.offset) >= held.len() as u64
                }
                _ => false,
            };
            if !lost {
                self.held = Some((start, held));
                self.release(records);
            }
        }
        // A CR at the end ends the line (in the LF and CRLF styles too: `pos` is the size of
        // `m_Line`, nothing is pushed back).
        self.cr_end = false;
        self.lf_cr = false;
        records.line_end();
    }
}

/// The number of bytes of `bytes` before the first one that is an end (all of them without one),
/// looked for in blocks that the compiler compares at once.
#[inline]
fn before(bytes: &[u8], ends: impl Fn(u8) -> bool) -> usize {
    const BLOCK: usize = 16;
    let mut blocks = bytes.chunks_exact(BLOCK);
    let mut passed = 0;
    for block in &mut blocks {
        if block.iter().fold(false, |found, &byte| found | ends(byte)) {
            return passed + block.iter().position(|&byte| ends(byte)).unwrap_or(BLOCK);
        }
        passed += BLOCK;
    }
    let rest = blocks.remainder();
    passed
        + rest
            .iter()
            .position(|&byte| ends(byte))
            .unwrap_or(rest.len())
}

// NCBI reference (598d8ae6): c++/src/corelib/stream_utils.cpp:224-236
// NCBI reference (598d8ae6): c++/src/corelib/stream_utils.cpp:306-327
/// The length of the last refill of the first pushback buffer before the end of a file of
/// `total` bytes: the buffer holds the `pushed` bytes of the first pushback, which ended
/// with the LF before `resume`, and then refills with `in_avail()` bytes, at most its size
/// (at least 4096). `in_avail()` of the file's stream is the rest of its 8191-byte window,
/// or the rest of the file when the window is used up; a read of a whole window or more
/// with the window used up bypasses it (`FastaStream::raw_peek` in the engine, whose
/// windows start at multiples of 8191 until the first pushback).
fn last_refill(resume: u64, pushed: u64, total: u64) -> u64 {
    let capacity = pushed.max(MIN_BUF_SIZE);
    let mut position = resume;
    let mut window = if resume.is_multiple_of(FILE_WINDOW) {
        0
    } else {
        ((resume / FILE_WINDOW + 1) * FILE_WINDOW).min(total) - resume
    };
    let mut last = pushed;
    loop {
        let read = if window > 0 {
            let read = capacity.min(window);
            window -= read;
            read
        } else {
            let rest = total - position;
            if rest == 0 {
                return last;
            }
            let read = capacity.min(rest);
            if read < FILE_WINDOW {
                window = FILE_WINDOW.min(rest) - read;
            }
            read
        };
        position += read;
        last = read;
    }
}

/// How a line that starts with `>` begins (at most 4 bytes).
#[derive(Clone, Copy)]
struct Prefix {
    bytes: [u8; 4],
    len: usize,
}

impl Prefix {
    fn new(byte: u8) -> Self {
        Self {
            bytes: [byte; 4],
            len: 1,
        }
    }

    fn push(&mut self, byte: u8) {
        self.bytes[self.len] = byte;
        self.len += 1;
    }

    /// The bytes after the `>` and its `?_` (`skip` 3), or after the `>` alone (`skip` 1).
    fn after(&self, skip: usize) -> &[u8] {
        &self.bytes[skip..self.len]
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:350-374
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:402-409
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:774-779
    /// What the line is once enough of it is known (`at_end`: the line has no more bytes):
    /// `Some(None)` a gap line, `Some(Some(skip))` not a gap line whose `>?_` (when
    /// `skip` is 3) becomes `>`, `None` not known yet.
    fn kind(&self, at_end: bool) -> Option<Option<usize>> {
        let byte = |index: usize| (index < self.len).then(|| self.bytes[index]);
        match (byte(1), byte(2), byte(3)) {
            (None, ..) => at_end.then_some(Some(1)),
            (Some(b'?'), None, _) => at_end.then_some(None),
            (Some(b'?'), Some(b'_'), None) => at_end.then_some(Some(3)),
            (Some(b'?'), Some(b'_'), Some(b'?')) => Some(None),
            (Some(b'?'), Some(b'_'), Some(_)) => Some(Some(3)),
            (Some(b'?'), Some(_), _) => Some(None),
            (Some(_), ..) => Some(Some(1)),
        }
    }
}

/// The ID of a defline being read: the title's first word.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:157-165
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:168-180
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:209-225
/// `x_ApplyMods` then drops the title's white space at both ends (its first byte is not
/// white space, and a space ends the first word anyway). The ID is the title up to its
/// first space (`FastaRecord::shown_id`, plan §1).
#[derive(Default)]
struct Title {
    started: bool,
    /// The first word ended, at a space or with the title, which a control byte ends.
    word_done: bool,
}

impl Title {
    /// The next bytes of the defline: those of the first word go to `id`.
    fn bytes(&mut self, bytes: &[u8], id: &mut Vec<u8>) {
        for &byte in bytes {
            if self.word_done {
                return;
            }
            if !self.started {
                if !space(byte) {
                    self.started = true;
                    id.push(byte);
                }
            } else if byte <= b' ' {
                self.word_done = true;
            } else {
                id.push(byte);
            }
        }
    }
}

/// `CheckDataLine` of a record's first data lines (no residue stored yet): the first 70
/// bytes of the line (after `TruncateSpaces_Unsafe` and the `>?_` change) and how long
/// the line is up to its last byte other than white space.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:710-760
/// The warning about ambiguous nucleotides is never written (`bIsNuc` is false before
/// `AssembleSeq`).
struct Check {
    bytes: [u8; CHECK_WINDOW],
    len: usize,
    /// One past the last byte other than white space, at most 71.
    end: usize,
}

impl Check {
    fn new() -> Self {
        Self {
            bytes: [0; CHECK_WINDOW],
            len: 0,
            end: 0,
        }
    }

    /// The next bytes of the line.
    fn bytes(&mut self, bytes: &[u8]) {
        let (window, past) = bytes.split_at(bytes.len().min(CHECK_WINDOW - self.len));
        self.bytes[self.len..self.len + window.len()].copy_from_slice(window);
        if let Some(last) = window.iter().rposition(|&byte| !space(byte)) {
            self.end = self.len + last + 1;
        }
        self.len += window.len();
        if self.end <= CHECK_WINDOW && past.iter().any(|&byte| !space(byte)) {
            self.end = CHECK_WINDOW + 1;
        }
    }

    fn plausible(&self) -> bool {
        let len_to_check = self.end.min(CHECK_WINDOW);
        let (mut good, mut bad) = (0usize, 0usize);
        for &c in &self.bytes[..len_to_check] {
            if c.is_ascii_alphabetic() || c == b'*' {
                good += 1;
            } else if c == b'-' || space(c) || c.is_ascii_digit() {
            } else if c == b';' {
                break;
            } else {
                bad += 1;
            }
        }
        !(bad >= good / 3 && (len_to_check > 3 || good == 0 || bad > good))
    }
}

/// The state of the line being read.
enum LineState {
    /// No byte of the line yet.
    Fresh,
    /// The line starts with `>`: a defline or a gap line.
    Angle(Prefix),
    /// The defline of the current record.
    Title(Title),
    /// White space at the start of a line that does not start with `>`.
    Leading,
    /// A data line whose first byte other than white space is `>` (a gap line or not),
    /// with its `CheckDataLine`.
    DataAngle(Prefix, Option<Check>),
    /// A data line: whether a `;` ended its data, and its `CheckDataLine`.
    Data {
        semicolon: bool,
        check: Option<Check>,
    },
    /// A `>?` gap line: the line as `ParseGapLine` reads it (after `>?_` became `>`), whose
    /// letters are counted at its end.
    Gap(Vec<u8>),
    /// A comment line.
    Skip,
}

/// A record being read.
struct Builder {
    id: Vec<u8>,
    header_offset: u64,
    /// Whether the record starts with a defline (`>`), not the input's first record without one.
    defline: bool,
    sequence_offset: u64,
    /// The letters of the gap lines.
    gaps: u64,
    /// The bytes of the data lines before a `;` (`Tally`): the reader stores no more letters than
    /// these from them.
    data: u64,
    /// The letters that the reader stores for `data`, counted from the first line end where
    /// `gaps + data` passed a record's letters (the length check), and from then on by run.
    stored: Option<u64>,
    /// Whether a data line stored a residue (the reader's `m_SeqData` is not empty): until then, a
    /// data line gets `CheckDataLine`.
    residues: bool,
}

impl Builder {
    fn new(header_offset: u64, sequence_offset: u64, defline: bool) -> Self {
        Self {
            id: Vec::new(),
            header_offset,
            defline,
            sequence_offset,
            gaps: 0,
            data: 0,
            stored: None,
            residues: false,
        }
    }

    /// The record with the counts of the letters that the reader stores, a gap line's too.
    fn finish(self, end_offset: u64, residue_counts: ResidueCounts) -> ScanRecord {
        ScanRecord {
            id: String::from_utf8_lossy(&self.id).into_owned(),
            header_offset: self.header_offset,
            sequence_offset: self.sequence_offset,
            end_offset,
            length: residue_counts.iter().map(|(_, count)| count).sum(),
            residue_counts,
        }
    }
}

/// The bytes that the reader can store as letters (`Residues`).
const LETTERS: [u8; 53] = *b"*ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";

/// The bytes of a record's data, counted as they are in the input, in a table that a scan reuses
/// for each record (and `check_scan` for each record's letters, through `letters`): `take` gives
/// the counts of the letters that the reader stores for them. A byte has four counts side by side,
/// that the bytes take in turn, so that in a run of one letter an addition does not wait for the
/// one before.
pub(crate) struct Tally(Box<[[u64; 4]; 256]>);

/// The most bytes that one call counts.
const TALLY_BYTES: usize = 64 * 1024;

impl Tally {
    pub fn new() -> Self {
        Self(Box::new([[0; 4]; 256]))
    }

    /// Counts `bytes`.
    pub fn add(&mut self, bytes: &[u8]) {
        for stretch in bytes.chunks(TALLY_BYTES) {
            self.add_stretch(stretch);
        }
    }

    /// Not inlined: a browser runs a function that is new in slow code until it is called again.
    #[inline(never)]
    fn add_stretch(&mut self, bytes: &[u8]) {
        let counts = &mut *self.0;
        let mut fours = bytes.chunks_exact(4);
        for four in &mut fours {
            counts[four[0] as usize][0] += 1;
            counts[four[1] as usize][1] += 1;
            counts[four[2] as usize][2] += 1;
            counts[four[3] as usize][3] += 1;
        }
        for &byte in fours.remainder() {
            counts[byte as usize][0] += 1;
        }
    }

    /// How many letters the reader stores for the bytes.
    fn stored(&self, residues: &Residues) -> u64 {
        LETTERS
            .iter()
            .filter(|&&byte| residues.stored(byte).is_some())
            .map(|&byte| self.0[byte as usize].iter().sum::<u64>())
            .sum()
    }

    /// The counts of the letters that the reader stores for the bytes, and of `more` letters
    /// `letter`; the next record's bytes are counted from 0.
    fn take(&mut self, residues: &Residues, letter: u8, more: u64) -> ResidueCounts {
        // The letters from `*` to `Z`, in byte order.
        const FIRST: u8 = b'*';
        let mut counts = [0u64; (b'Z' - FIRST) as usize + 1];
        counts[(letter - FIRST) as usize] = more;
        for byte in LETTERS {
            // The counts of the other bytes are never read.
            let count: u64 = std::mem::take(&mut self.0[byte as usize]).iter().sum();
            if count != 0 {
                if let Some(stored) = residues.stored(byte) {
                    counts[(stored - FIRST) as usize] += count;
                }
            }
        }
        let mut letters = Vec::with_capacity(counts.iter().filter(|&&count| count != 0).count());
        letters.extend((FIRST..).zip(counts).filter(|&(_, count)| count != 0));
        ResidueCounts(letters.into_boxed_slice())
    }

    /// The counts of the letters of `bytes`, upper-cased.
    pub fn letters(&mut self, bytes: &[u8]) -> ResidueCounts {
        self.add(bytes);
        self.take(&PROT_FOR_PROT, b'*', 0)
    }
}

/// What takes the records that the record reader closes and the letters that it stores: the index
/// scan keeps every record and no letter (`Vec<ScanRecord>`), the reading of records' letters
/// (`letters.rs`) keeps the wanted records' letters and no record.
pub trait Sink {
    /// The next bytes of the data of the record being read: the reader stores the letters that
    /// `residues` gives for them.
    fn data(&mut self, bytes: &[u8], residues: &Residues);
    /// `count` letters `letter`, the next that the reader stores in the record being read: the
    /// letters of a gap line (those of a data line go to `data`).
    fn letters(&mut self, letter: u8, count: u32);
    /// The record being read ended.
    fn record(&mut self, record: ScanRecord);
    /// Whether the sink needs nothing more of the input, which ends the reading.
    fn done(&self) -> bool;

    /// The next bytes of the defline of the record that comes next (`record`), as the reader parses
    /// it: without its end of line, and `>` for a `>?_`.
    #[inline]
    fn defline(&mut self, _bytes: &[u8]) {}
}

impl Sink for Vec<ScanRecord> {
    #[inline]
    fn data(&mut self, _bytes: &[u8], _residues: &Residues) {}

    #[inline]
    fn letters(&mut self, _letter: u8, _count: u32) {}

    fn record(&mut self, record: ScanRecord) {
        self.push(record);
    }

    #[inline]
    fn done(&self) -> bool {
        false
    }
}

/// The lines of the deflines that may not be `>` and the record's title, by record index, in the
/// order of the records.
pub type DeflineLines = Vec<(usize, Box<[u8]>)>;

/// The records, with the deflines that the archive may need besides the titles
/// (`store::archive_deflines`).
pub struct WithDeflines {
    pub records: Vec<ScanRecord>,
    pub lines: DeflineLines,
    /// Whether the lines are kept.
    keep: bool,
    /// The line of the record that comes next.
    line: Vec<u8>,
}

impl WithDeflines {
    /// The sink of a reading with `config`. A reading with `-parse_deflines` keeps no line: no run
    /// takes its handle (`store::with_inputs`).
    pub fn of(config: &ReaderConfig) -> Self {
        Self {
            records: Vec::new(),
            lines: DeflineLines::new(),
            keep: !config.parse_deflines,
            line: Vec::new(),
        }
    }
}

/// Whether the reader's title of the defline `line`, read without its ids, is surely what follows
/// the `>`: the title goes to the first control byte and has no white space at its ends.
fn is_title(line: &[u8]) -> bool {
    let title = &line[1..];
    title.first() != Some(&b' ')
        && title.last() != Some(&b' ')
        && !title
            .iter()
            .fold(false, |found, &byte| found | (byte < b' '))
}

impl Sink for WithDeflines {
    #[inline]
    fn data(&mut self, _bytes: &[u8], _residues: &Residues) {}

    #[inline]
    fn letters(&mut self, _letter: u8, _count: u32) {}

    fn record(&mut self, record: ScanRecord) {
        if !self.line.is_empty() && !is_title(&self.line) {
            self.lines
                .push((self.records.len(), self.line.as_slice().into()));
        }
        self.line.clear();
        self.records.push(record);
    }

    #[inline]
    fn done(&self) -> bool {
        false
    }

    #[inline]
    fn defline(&mut self, bytes: &[u8]) {
        if self.keep {
            self.line.extend_from_slice(bytes);
        }
    }
}

/// The record reader (`CFastaReader::ReadOneSeq` as `CBlastInputReader` calls it), fed
/// with the line reader's bytes.
struct Records<S> {
    /// The reader of the program's input whose records these are.
    config: ReaderConfig,
    /// Residue mapping table for the current record, decided once at `Records::new` for the
    /// default path and updated once per record at defline end when `-parse_deflines` is active.
    residues: &'static Residues,
    line_number: u64,
    in_line: bool,
    line_start: u64,
    state: LineState,
    /// The first line from its first byte other than white space, held while it may be a
    /// Seq-id.
    first_line: Option<Vec<u8>>,
    /// No record has started (`need_defline` of the first `ReadOneSeq`).
    need_defline: bool,
    current: Option<Builder>,
    /// The bytes of the current record's data lines.
    tally: Tally,
    /// The current record's `sequence_offset` is the next byte that the line reader
    /// reads after its defline.
    awaiting_sequence: bool,
    sink: S,
    error: Option<ScanError>,
    /// The reader's own error that ended the records.
    stop: Option<ReaderStop>,
}

impl<S: Sink> Records<S> {
    fn new(config: ReaderConfig, sink: S) -> Self {
        Self {
            config,
            residues: select_residue_table(config.protein, config.protein),
            line_number: 0,
            in_line: false,
            line_start: 0,
            state: LineState::Fresh,
            first_line: None,
            need_defline: true,
            current: None,
            tally: Tally::new(),
            awaiting_sequence: false,
            sink,
            error: None,
            stop: None,
        }
    }

    /// Whether the scan has ended: at a refusal, at the reader's error, or where the sink needs no
    /// more.
    fn halted(&self) -> bool {
        self.error.is_some() || self.stop.is_some() || self.sink.done()
    }

    fn fail(&mut self, error: ScanError) {
        if !self.halted() {
            self.error = Some(error);
        }
    }

    /// The reader's error `message` on the current record: the records read before it are the
    /// input's records, and the error ends them (`ReaderStop`).
    fn stop(&mut self, message: String) {
        if !self.halted() {
            let (offset, defline) = self.current.as_ref().map_or((0, false), |current| {
                (current.header_offset, current.defline)
            });
            self.stop = Some(ReaderStop {
                offset,
                defline,
                message,
            });
        }
    }

    /// The line reader reads the byte at `offset`: the first one of a line starts the line.
    fn read(&mut self, offset: u64) {
        if std::mem::take(&mut self.awaiting_sequence) {
            if let Some(current) = self.current.as_mut() {
                current.sequence_offset = offset;
            }
        }
        if !self.in_line {
            // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:154-161
            self.in_line = true;
            self.line_number += 1;
            self.line_start = offset;
            self.state = LineState::Fresh;
        }
    }

    /// The byte at `offset` is one of the current line's end of line.
    fn delimiter(&mut self, offset: u64) {
        if !self.halted() {
            self.read(offset);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:339-340
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:376-389
    /// The next bytes of the current line, the first at `offset`: the bytes that tell what the line
    /// is one at a time, the bytes after them at once.
    fn content(&mut self, bytes: &[u8], offset: u64) {
        if self.halted() {
            return;
        }
        self.read(offset);
        let mut rest = bytes;
        while let Some(&byte) = rest.first() {
            let told = !matches!(
                self.state,
                LineState::Fresh
                    | LineState::Leading
                    | LineState::Angle(_)
                    | LineState::DataAngle(..)
            );
            let (now, later) = rest.split_at(if told { rest.len() } else { 1 });
            if let Some(line) = self.first_line.as_mut() {
                line.extend_from_slice(now);
            }
            match &mut self.state {
                LineState::Title(title) => {
                    if let Some(current) = self.current.as_mut() {
                        title.bytes(now, &mut current.id);
                    }
                    self.sink.defline(now);
                }
                LineState::Data { check, .. } => {
                    if let Some(check) = check {
                        check.bytes(now);
                    }
                    self.data(now);
                }
                LineState::Gap(line) => line.extend_from_slice(now),
                LineState::Skip => {}
                _ => {
                    self.start_of_line(byte);
                    if self.halted() {
                        return;
                    }
                }
            }
            rest = later;
        }
    }

    /// A byte of the current line while it is not known what the line is.
    fn start_of_line(&mut self, byte: u8) {
        match std::mem::replace(&mut self.state, LineState::Skip) {
            LineState::Fresh if byte == b'>' => self.state = LineState::Angle(Prefix::new(byte)),
            LineState::Fresh | LineState::Leading => self.leading(byte),
            LineState::Angle(mut prefix) => {
                prefix.push(byte);
                self.angle(prefix, false);
            }
            LineState::DataAngle(mut prefix, check) => {
                prefix.push(byte);
                self.data_angle(prefix, check, false);
            }
            told => self.state = told,
        }
    }

    /// The first byte other than white space of a line that does not start with `>`.
    fn leading(&mut self, byte: u8) {
        if space(byte) {
            self.state = LineState::Leading;
            return;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:132-133
        if self.config.data_loaders && self.line_number == 1 && byte.is_ascii_alphanumeric() {
            self.first_line = Some(vec![byte]);
        }
        if matches!(byte, b'!' | b'#' | b';') {
            return;
        }
        self.start_headerless();
        // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:715-717
        let check = self
            .current
            .as_ref()
            .is_some_and(|current| !current.residues)
            .then(Check::new);
        if byte == b'>' {
            self.state = LineState::DataAngle(Prefix::new(byte), check);
            return;
        }
        let mut check = check;
        if let Some(check) = check.as_mut() {
            check.bytes(&[byte]);
        }
        self.state = LineState::Data {
            semicolon: false,
            check,
        };
        self.data(&[byte]);
    }

    /// A data line that comes before any defline: the reader parses an empty defline there
    /// (`ParseDefLine`), so the input's first record has no title (`fDLOptional`). Every later
    /// record starts at the defline that ended the one before.
    fn start_headerless(&mut self) {
        if self.need_defline {
            self.need_defline = false;
            self.current = Some(Builder::new(0, 0, false));
        }
    }

    /// A line that starts with `>`, once its kind is known: a defline starts a record (and ends
    /// the current one), a gap line is a data line.
    fn angle(&mut self, prefix: Prefix, at_end: bool) {
        match prefix.kind(at_end) {
            None => self.state = LineState::Angle(prefix),
            Some(None) => {
                self.start_headerless();
                self.state = LineState::Gap(gap_line(&prefix));
            }
            Some(Some(skip)) => {
                if let Some(current) = self.current.take() {
                    self.close(current, self.line_start);
                }
                self.need_defline = false;
                let mut current = Builder::new(self.line_start, self.line_start, true);
                let mut title = Title::default();
                title.bytes(prefix.after(skip), &mut current.id);
                self.sink.defline(b">");
                self.sink.defline(prefix.after(skip));
                self.current = Some(current);
                self.state = LineState::Title(title);
            }
        }
    }

    /// A data line whose first byte other than white space is `>`, once its kind is known.
    fn data_angle(&mut self, prefix: Prefix, check: Option<Check>, at_end: bool) {
        match prefix.kind(at_end) {
            None => self.state = LineState::DataAngle(prefix, check),
            Some(None) => self.state = LineState::Gap(gap_line(&prefix)),
            Some(Some(skip)) => {
                let mut check = check;
                if let Some(check) = check.as_mut() {
                    check.bytes(&prefix.bytes[..1]);
                    check.bytes(prefix.after(skip));
                }
                self.state = LineState::Data {
                    semicolon: false,
                    check,
                };
                // `>`, `?` and `_` are not residues: only the line's last byte, when this
                // byte decided the kind, can be one.
                match (at_end, prefix.len) {
                    (false, len) if len > 1 => self.data(&prefix.bytes[len - 1..len]),
                    _ => {}
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:809-814
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:938-950
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:970-973
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1444-1448
    /// The next bytes of a data line's data, whose letters the current record's `self.residues`
    /// table tells (the record's alphabet, upper-casing, `U`→`T`, and nucleotide packing for
    /// protein-named records); `;` ends the data.
    fn data(&mut self, bytes: &[u8]) {
        let LineState::Data { semicolon, .. } = &mut self.state else {
            return;
        };
        if *semicolon {
            return;
        }
        let end = before(bytes, |byte| byte == b';');
        *semicolon = end < bytes.len();
        let bytes = &bytes[..end];
        if let Some(current) = self.current.as_mut() {
            current.residues = current.residues
                || bytes
                    .iter()
                    .any(|&byte| self.residues.stored(byte).is_some());
            current.data += bytes.len() as u64;
            if let Some(stored) = current.stored.as_mut() {
                *stored += bytes
                    .iter()
                    .filter(|&&byte| self.residues.stored(byte).is_some())
                    .count() as u64;
            }
            self.tally.add(bytes);
            self.sink.data(bytes, self.residues);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:774-779
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1386-1389
    // `ParseDataLine` hands a line that starts with `>?` to the parser of gap lines before any
    // check of data; without `fParseGaps` (BLAST's reader) the record's gaps are then stored as
    // runs of `X` in protein and `N` in nucleotide data (line WQA's D13 round 3, L2; license
    // rule 1 of 2026-11-20).
    /// The end of a gap line: its letters, as the reader's parser of gap lines counts them
    /// (`gap_line_letters`), are a run of `N` (kind 1) or `X` (kind 2) in the record (the run
    /// that `AssembleSeq` puts in the record's place of the line). A gap line gets no
    /// `CheckDataLine` and stores no residue in `m_SeqData`, so the next data line is checked as
    /// the record's first.
    fn gap(&mut self, line: &[u8]) {
        let letters = gap_line_letters(line).expect("a gap line starts with >?");
        if let Some(current) = self.current.as_mut() {
            current.gaps += u64::from(letters);
            self.sink.letters(self.gap_letter(), letters);
        }
    }

    /// The letter of a gap line's letters, the reader's (`losat::web_adapter::gap_letter`).
    fn gap_letter(&self) -> u8 {
        gap_letter(self.config.protein)
    }

    /// The end of the current line, if one is open.
    fn line_end(&mut self) {
        if !std::mem::take(&mut self.in_line) || self.halted() {
            return;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:130-162
        // `CBlastInputReader` reads only with the data loaders on (`first_line` is held only
        // then). Every later record starts at the `>` line that ended the one before, so only the
        // input's first line is tried.
        if let Some(line) = self.first_line.take() {
            if let Some(message) = seq_id_refusal(&line, self.config) {
                self.fail(ScanError::Refused { message, record: 0 });
                return;
            }
        }
        match std::mem::replace(&mut self.state, LineState::Fresh) {
            LineState::Angle(prefix) => self.angle(prefix, true),
            LineState::DataAngle(prefix, check) => self.data_angle(prefix, check, true),
            state => self.state = state,
        }
        match std::mem::replace(&mut self.state, LineState::Fresh) {
            LineState::Title(_) => {
                if self.config.parse_deflines {
                    if let Some(current) = self.current.as_ref() {
                        let mut defline = Vec::with_capacity(1 + current.id.len());
                        defline.push(b'>');
                        defline.extend_from_slice(&current.id);
                        let named = defline_named_molecule(&defline, self.config.protein);
                        let parse_protein =
                            DataLineAlphabet::new(named, self.config.protein).is_protein();
                        self.residues = select_residue_table(parse_protein, self.config.protein);
                    }
                }
                self.awaiting_sequence = true;
            }
            LineState::Data {
                check: Some(check), ..
            } if !check.plausible() => {
                let line = self.line_number;
                // NCBI's text in LOSAT's words, as the command line's reader writes it (`FASTA
                // input: Near line ...`; PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12).
                self.stop(
                    losat_text(&format!(
                        "CFastaReader: Near line {line}, there's a line that doesn't look like plausible data, but it's not marked as defline or comment."
                    ))
                    .into_owned(),
                );
                return;
            }
            LineState::Gap(line) => self.gap(&line),
            _ => {}
        }
        // The reader checks the record's length after each data line and gap line, after
        // `CheckDataLine` (`FastaReader::check_length`). The letters are counted only where the
        // bytes read are more than a record's letters can be: once from the Tally, then by run.
        let too_long = self.current.as_mut().is_some_and(|current| {
            current.gaps + current.data > MAX_RECORD_LETTERS && {
                let stored = *current
                    .stored
                    .get_or_insert_with(|| self.tally.stored(self.residues));
                current.gaps + stored > MAX_RECORD_LETTERS
            }
        });
        if let Some(current) = self.current.as_ref().filter(|_| too_long) {
            let record = current.header_offset;
            self.fail(ScanError::Refused {
                message: reader_error(record_too_long(&self.config)),
                record,
            });
        }
    }

    fn close(&mut self, current: Builder, end_offset: u64) {
        let gaps = current.gaps;
        let counts = self.tally.take(self.residues, self.gap_letter(), gaps);
        let record = current.finish(end_offset, counts);
        self.sink.record(record);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:428-432
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:203-208
    /// The end of the input (`total` bytes): the current record ends there; an input with
    /// only white space and comment lines has no record. The reader's own error ends the records
    /// before it (`ReaderStop`); the reader's refusals fail the scan.
    fn finish(mut self, total: u64) -> Result<(S, Option<ReaderStop>), ScanError> {
        if !self.halted() {
            if let Some(mut current) = self.current.take() {
                if self.awaiting_sequence {
                    current.sequence_offset = total;
                }
                self.close(current, total);
            }
        }
        match self.error {
            Some(error) => Err(error),
            None => Ok((self.sink, self.stop)),
        }
    }
}

/// The line of a gap line that starts with `prefix`, as `ParseGapLine` reads it: `>?_` (at the
/// start of a line, after its white space) becomes `>`.
fn gap_line(prefix: &Prefix) -> Vec<u8> {
    let skip = if prefix.after(1).starts_with(b"?_") {
        3
    } else {
        1
    };
    let mut line = vec![b'>'];
    line.extend_from_slice(prefix.after(skip));
    line
}

/// An error of the engine's reader as the command line reports it, without its line end
/// (`store::reader_error`).
fn reader_error(error: ReadError) -> String {
    crate::store::reader_error(error)
}

/// The refusal of the reader of `config` (with NCBI's data loaders on) of an input whose first
/// line is `line` (from its first byte other than white space), when NCBI would read that line as
/// a Seq-id: the engine's reader decides and words it (`ReadError::Unsupported` for such a line,
/// `seq_id.rs`), as `register` and the command line refuse the input.
fn seq_id_refusal(line: &[u8], config: ReaderConfig) -> Option<String> {
    let mut bytes = Vec::with_capacity(line.len() + 1);
    bytes.extend_from_slice(line);
    bytes.push(b'\n');
    let mut source = FastaInputSource::from_bytes(&bytes, config);
    match source.next_sequence(&mut |_| Ok(())) {
        Err(error @ ReadError::Unsupported(_)) => Some(reader_error(error)),
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-152
/// The records of a scan, and the reader's own error that ended them (`CheckDataLine`): the
/// command line's query batches search the records before it and end with the error in the batch
/// that reads the record (line WQA's D10, 2026-11-19).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Scanned {
    pub records: Vec<ScanRecord>,
    pub stop: Option<ReaderStop>,
}

/// The reader's error on the record after the records of a scan (`Scanned::stop`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReaderStop {
    /// The offset of the record that the reader fails on: its defline's `>` (0 for a first record
    /// without a defline). The bytes from there on are read by no record.
    pub offset: u64,
    /// Whether that record starts with a defline. One without (the input's first line, read as
    /// letters: a byte-order mark, a line of other text) cannot follow another input, whose last
    /// record would read it (review M2, 2026-11-20).
    pub defline: bool,
    /// The reader's message in LOSAT's words (`FASTA input: Near line …`, NCBI's `CFastaReader: Near
    /// line …`).
    pub message: String,
}

/// A streaming scan with the reader of a program's input (`config`: kind 1 for nucleotide
/// input, 2 for protein input, NCBI's data loaders on or off), whose records and letters go to a
/// sink (`Sink`; the index scan's is the list of the records).
pub struct NcbiScanner<S = Vec<ScanRecord>> {
    lines: Lines,
    records: Records<S>,
}

impl NcbiScanner {
    pub fn new(config: ReaderConfig) -> Self {
        Self::with_sink(config, Vec::new())
    }

    /// Ends the input and returns the records and the reader's error that ended them, or the
    /// reader's refusal.
    pub fn finish(self) -> Result<Scanned, ScanError> {
        let (records, stop) = self.end()?;
        Ok(Scanned { records, stop })
    }
}

impl<S: Sink> NcbiScanner<S> {
    /// A scan whose records and letters go to `sink`.
    pub fn with_sink(config: ReaderConfig, sink: S) -> Self {
        Self {
            lines: Lines::new(),
            records: Records::new(config, sink),
        }
    }

    /// Scans the next chunk of the input.
    pub fn feed(&mut self, chunk: &[u8]) {
        self.lines.feed(chunk, &mut self.records);
    }

    /// The sink, while the input is read.
    pub fn sink(&self) -> &S {
        &self.records.sink
    }

    /// Whether the scan has refused the input.
    pub fn refused(&self) -> bool {
        self.records.error.is_some()
    }

    /// The message of the reader's refusal of the input or of its error, once it met one.
    pub fn failure(&self) -> Option<&str> {
        let refusal = self.records.error.as_ref().map(ScanError::message);
        refusal.or(self.records.stop.as_ref().map(|stop| stop.message.as_str()))
    }

    /// Ends the input and returns the sink and the reader's error that ended the records, or the
    /// reader's refusal.
    pub fn end(mut self) -> Result<(S, Option<ReaderStop>), ScanError> {
        if !self.records.halted() {
            self.lines.finish(&mut self.records);
        }
        let total = self.lines.offset;
        self.records.finish(total)
    }
}
