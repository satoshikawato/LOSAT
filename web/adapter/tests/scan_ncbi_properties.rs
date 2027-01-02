//! Property tests of the index scan with the reader of nucleotide input and of protein input,
//! NCBI's data loaders on and off, against the engine's reader (`FastaInputSource::from_bytes`,
//! NCBI BLAST+'s `CFastaReader`): the records, IDs, lengths and residue counts (a `>?` gap
//! line's letters included), the reader's errors and its refusals (a first line that may be a
//! Seq-id, with the loaders on) agree with the reader; the offsets agree with a reference walk
//! (a pull-based model of NCBI's line reader over the same bytes, itself checked against the
//! reader's records); scanning in chunks of any size gives the same result as scanning at
//! once; and the *scan* answer (the records as columns on stream 16 with the JSON of stream 2,
//! rendered as the JSON of ABI version 20) is byte for byte the one written from a 256-entry count
//! array per record, while a record keeps one count per letter it has. The letters of every record
//! (`LetterReading`) are those of the engine's reader of the whole input, read with any others from
//! the whole input, and from the record's bytes alone where the host gives those,
//! `-parse_deflines` on and off.
//!
//! Inputs cover LF, CRLF, CR only and mixed line ends (a CR inside an LF file, an LF
//! inside a CR file, the tail that a file loses after a second pushback), no final line
//! end, comment and blank lines, a first record without a defline, `>?` gap lines,
//! `-`, `;`, interior white space, invalid residues, non-ASCII and non-UTF-8 bytes, empty
//! records, a BOM, Seq-id first lines, implausible first data lines, and long records.

use losat::api::FastaRecord;
use losat::web_adapter::{FastaInputSource, ParseErrorCode, ReadError, ReaderConfig};
use losat_web_adapter::columns::captured;
use losat_web_adapter::emit::{EMITTED, STREAM_LETTERS};
use losat_web_adapter::letters::LetterReading;
use losat_web_adapter::scan::{
    scan_ncbi, write_answer, NcbiScanner, ReaderStop, ScanError, ScanRecord, Scanned,
};

/// A long record's length in the generated inputs (the old checkpoint spacing of the index's
/// line layout, which line WQA's D13 removed on 2026-11-20).
const LONG: u64 = 65_536;

/// A small deterministic generator (xorshift64*).
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, bound: u64) -> u64 {
        self.next() % bound
    }
    fn chance(&mut self, percent: u64) -> bool {
        self.below(100) < percent
    }
    fn pick<'a, T>(&mut self, items: &'a [T]) -> &'a T {
        &items[self.below(items.len() as u64) as usize]
    }
    fn bytes(&mut self, items: &[&'static [u8]]) -> &'static [u8] {
        items[self.below(items.len() as u64) as usize]
    }
}

// ---------------------------------------------------------------------------------------
// The engine's reader.

#[derive(Debug)]
enum EngineEnd {
    Done,
    Parse { message: String, line: u64 },
    Unsupported(String),
}

/// The reader that the scan models: the subject reader of a program, with NCBI's data loaders on
/// or off.
fn config(protein: bool, data_loaders: bool) -> ReaderConfig {
    ReaderConfig::subject("SCAN", protein, data_loaders)
}

fn engine(input: &[u8], config: ReaderConfig) -> (Vec<FastaRecord>, EngineEnd) {
    let mut source = FastaInputSource::from_bytes(input, config);
    let mut records = Vec::new();
    loop {
        if source.end() {
            return (records, EngineEnd::Done);
        }
        match source.next_sequence(&mut |_| Ok(())) {
            Ok(record) => records.push(record),
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => return (records, EngineEnd::Done),
            Err(ReadError::Parse { message, line, .. }) => {
                return (records, EngineEnd::Parse { message, line })
            }
            Err(error @ ReadError::Unsupported(_)) => {
                let message = format!("{:#}", error.into_app_error());
                return (
                    records,
                    EngineEnd::Unsupported(message.trim_end_matches('\n').to_string()),
                );
            }
            Err(ReadError::Write(error)) => panic!("{error}"),
        }
    }
}

// ---------------------------------------------------------------------------------------
// The reference walk: NCBI's line reader (CStreamLineReader over the pushback streambuf of
// an ifstream, line_reader.cpp:154-281, stream_utils.cpp:224-443) and record reader
// (fasta.cpp:312-440), one byte at a time over offsets into the input.

const WINDOW: usize = 8191;
const MIN_BUF: usize = 4096;

struct Pushback {
    offsets: Vec<usize>,
    position: usize,
    capacity: usize,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Eol {
    Unknown,
    Cr,
    Lf,
    CrLf,
    Mixed,
}

struct Lines<'a> {
    input: &'a [u8],
    /// The file's window: the bytes `cursor..filled` are buffered; `filled` is the
    /// position of the file.
    cursor: usize,
    filled: usize,
    pushback: Vec<Pushback>,
    failed: bool,
    eol: Eol,
    line: Vec<usize>,
    line_number: u64,
    unget: bool,
    /// Bytes were pushed back (NCBI joins lines).
    pushed: bool,
    /// Pushed-back bytes stepped back into the buffer at the end of the input.
    lost: bool,
}

impl<'a> Lines<'a> {
    fn new(input: &'a [u8]) -> Self {
        Self {
            input,
            cursor: 0,
            filled: 0,
            pushback: Vec::new(),
            failed: false,
            eol: Eol::Unknown,
            line: Vec::new(),
            line_number: 0,
            unget: false,
            pushed: false,
            lost: false,
        }
    }

    fn fill(&mut self) {
        if self.cursor == self.filled {
            self.filled = (self.filled + WINDOW).min(self.input.len());
        }
    }

    fn raw_peek(&mut self) -> Option<usize> {
        loop {
            let Some(top) = self.pushback.last() else {
                self.fill();
                return (self.cursor < self.filled).then_some(self.cursor);
            };
            if top.position < top.offsets.len() {
                return Some(top.offsets[top.position]);
            }
            if self.pushback.len() > 1 {
                let below = self.pushback.remove(self.pushback.len() - 2);
                if below.position < below.offsets.len() {
                    *self.pushback.last_mut().unwrap() = below;
                }
                continue;
            }
            // `x_FillBuffer` requests at most the buffer's size (at least 4096) based on `in_avail`.
            let buffered = self.filled - self.cursor;
            let available = if buffered != 0 {
                buffered
            } else {
                self.input.len() - self.filled
            };
            let capacity = top.capacity.max(MIN_BUF);
            let requested = capacity.min(available.max(1));
            let mut offsets = Vec::new();
            while offsets.len() < requested {
                let want = requested - offsets.len();
                if self.cursor == self.filled && want >= WINDOW {
                    // A read of a whole window or more bypasses the empty window.
                    let n = want.min(self.input.len() - self.filled);
                    if n == 0 {
                        break;
                    }
                    offsets.extend(self.filled..self.filled + n);
                    self.filled += n;
                    self.cursor = self.filled;
                } else {
                    self.fill();
                    let n = want.min(self.filled - self.cursor);
                    if n == 0 {
                        break;
                    }
                    offsets.extend(self.cursor..self.cursor + n);
                    self.cursor += n;
                }
            }
            if offsets.is_empty() {
                return None;
            }
            let top = self.pushback.last_mut().unwrap();
            top.capacity = capacity;
            top.offsets = offsets;
            top.position = 0;
        }
    }

    fn raw_take(&mut self) -> Option<usize> {
        let offset = self.raw_peek()?;
        match self.pushback.last_mut() {
            Some(top) => top.position += 1,
            None => self.cursor += 1,
        }
        Some(offset)
    }

    fn push_back(&mut self, offsets: &[usize]) {
        let mut remaining = offsets.len();
        if let Some(top) = self.pushback.last_mut() {
            if offsets.len() <= MIN_BUF >> 4 {
                let take = top.position.min(remaining);
                top.position -= take;
                remaining -= take;
                top.offsets[top.position..top.position + take]
                    .copy_from_slice(&offsets[remaining..]);
            }
        }
        if remaining != 0 {
            self.pushback.push(Pushback {
                offsets: offsets[..remaining].to_vec(),
                position: 0,
                capacity: remaining,
            });
            self.failed = false;
        } else if !offsets.is_empty() && self.failed {
            self.lost = true;
        }
        self.pushed |= !offsets.is_empty();
    }

    fn stream_at_eof(&mut self) -> bool {
        if !self.failed && self.raw_peek().is_none() {
            self.failed = true;
        }
        self.failed
    }

    fn next_byte(&mut self) -> Option<usize> {
        if self.failed {
            return None;
        }
        let offset = self.raw_take();
        if offset.is_none() {
            self.failed = true;
        }
        offset
    }

    fn peek(&mut self) -> Option<usize> {
        if self.failed {
            return None;
        }
        let offset = self.raw_peek();
        if offset.is_none() {
            self.failed = true;
        }
        offset
    }

    fn byte(&self, offset: usize) -> u8 {
        self.input[offset]
    }

    /// NcbiGetline with one or two delimiters; the last byte read.
    fn getline(&mut self, delimiters: &[u8]) -> Option<u8> {
        self.line.clear();
        loop {
            let offset = if delimiters.len() == 1 {
                self.next_byte()
            } else {
                self.raw_take()
            };
            let Some(offset) = offset else {
                self.failed = true;
                return self.line.last().map(|&offset| self.byte(offset));
            };
            let byte = self.byte(offset);
            if let Some(position) = delimiters.iter().position(|&d| d == byte) {
                let mut last = Some(byte);
                if delimiters.len() > 1 {
                    if let Some(next) = self.raw_peek() {
                        if delimiters[position + 1..].contains(&self.byte(next)) {
                            last = self.raw_take().map(|offset| self.byte(offset));
                        }
                    }
                }
                return last;
            }
            self.line.push(offset);
        }
    }

    fn advance_simple(&mut self, eol: u8, alternate: u8) -> Eol {
        self.line.clear();
        let mut watched = None;
        loop {
            let Some(offset) = self.next_byte() else {
                self.failed = true;
                break;
            };
            let byte = self.byte(offset);
            if byte == eol {
                break;
            }
            if byte == alternate && watched.is_none() {
                watched = Some(self.line.len());
            }
            self.line.push(offset);
        }
        if let Some(position) = watched {
            let position = position + 1;
            if eol != b'\n' || position != self.line.len() {
                let rest = self.line[position..].to_vec();
                self.push_back(&rest);
                self.eol = Eol::Mixed;
            }
            self.line.truncate(position - 1);
            return if self.eol == Eol::Mixed {
                Eol::Mixed
            } else {
                Eol::CrLf
            };
        }
        if eol == b'\r' && !self.failed {
            if let Some(next) = self.raw_peek() {
                if self.byte(next) == alternate {
                    self.raw_take();
                    return Eol::CrLf;
                }
            }
        }
        if eol == b'\r' {
            Eol::Cr
        } else {
            Eol::Lf
        }
    }

    fn advance(&mut self) {
        match self.eol {
            Eol::Unknown => {
                let last = self.getline(b"\r\n");
                if self.failed && !self.line.is_empty() {
                    self.failed = false;
                }
                match last {
                    Some(b'\r') => self.eol = Eol::Cr,
                    Some(b'\n') => self.eol = Eol::CrLf,
                    _ => {}
                }
            }
            Eol::Cr => {
                self.advance_simple(b'\r', b'\n');
            }
            Eol::Lf => {
                self.advance_simple(b'\n', b'\r');
            }
            Eol::CrLf => {
                let style = self.advance_simple(b'\n', b'\r');
                if style == Eol::Mixed {
                    self.eol = Eol::Cr;
                } else if style != Eol::CrLf {
                    self.eol = Eol::Lf;
                }
            }
            Eol::Mixed => {
                self.getline(b"\r\n");
            }
        }
    }

    fn at_eof(&mut self) -> bool {
        !self.unget && self.stream_at_eof()
    }

    fn peek_char(&mut self) -> Option<u8> {
        if self.at_eof() {
            return self.peek().map(|offset| self.byte(offset));
        }
        if self.unget {
            return Some(self.line.first().map_or(0, |&offset| self.byte(offset)));
        }
        match self.peek().map(|offset| self.byte(offset)) {
            Some(b'\n' | b'\r') => Some(0),
            other => other,
        }
    }

    fn unget_line(&mut self) {
        if !self.unget && self.line_number != 0 {
            self.line_number -= 1;
            self.unget = true;
        }
    }

    fn next_line(&mut self) -> Vec<usize> {
        if self.at_eof() {
            self.line.clear();
            return Vec::new();
        }
        self.line_number += 1;
        if self.unget {
            self.unget = false;
        } else {
            self.advance();
        }
        self.line.clone()
    }
}

fn space(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

fn residue_type(byte: u8, protein: bool) -> bool {
    let upper = byte.to_ascii_uppercase();
    if protein {
        byte.is_ascii_alphabetic() || byte == b'*'
    } else {
        b"ABCDGHKMRSTUVWYN".contains(&upper)
    }
}

fn stored(byte: u8, protein: bool) -> u8 {
    let upper = byte.to_ascii_uppercase();
    if !protein && upper == b'U' {
        b'T'
    } else {
        upper
    }
}

#[derive(Debug, Clone)]
struct RefRecord {
    title: Vec<u8>,
    header_offset: usize,
    sequence_offset: usize,
    end_offset: usize,
    /// Stored residues (upper-cased), a gap's letters included.
    residues: Vec<u8>,
    /// The number of the line that ended the record (`u64::MAX` at the end of the input).
    close_line: u64,
}

#[derive(Debug, Default)]
struct Reference {
    records: Vec<RefRecord>,
    /// A gap line was read.
    gap: bool,
    joins: bool,
    lost: bool,
}

fn trim(line: &[usize], input: &[u8]) -> Vec<usize> {
    let start = line
        .iter()
        .position(|&o| !space(input[o]))
        .unwrap_or(line.len());
    let end = line
        .iter()
        .rposition(|&o| !space(input[o]))
        .map_or(start, |p| p + 1);
    line[start..end.max(start)].to_vec()
}

/// `>?_` at the start becomes `>` (its offset is the `>`'s).
fn modify(line: Vec<usize>, input: &[u8]) -> Vec<usize> {
    if line.len() >= 3
        && line[..3]
            .iter()
            .map(|&o| input[o])
            .eq(b">?_".iter().copied())
    {
        let mut modified = vec![line[0]];
        modified.extend_from_slice(&line[3..]);
        modified
    } else {
        line
    }
}

fn starts_with(line: &[usize], input: &[u8], prefix: &[u8]) -> bool {
    line.len() >= prefix.len()
        && line[..prefix.len()]
            .iter()
            .map(|&o| input[o])
            .eq(prefix.iter().copied())
}

/// ParseGapLine's length (fasta.cpp:1094-1349): leading digits after `>?` (and `unk`).
fn gap_length(line: &[u8]) -> usize {
    let mut rest: &[u8] = &line[2..];
    while rest.first().is_some_and(|&b| space(b)) {
        rest = &rest[1..];
    }
    if let Some(after) = rest.strip_prefix(b"unk") {
        rest = after;
        while rest.first().is_some_and(|&b| space(b)) {
            rest = &rest[1..];
        }
    }
    let digits = rest.iter().take_while(|b| b.is_ascii_digit()).count();
    std::str::from_utf8(&rest[..digits])
        .ok()
        .and_then(|text| text.parse::<u32>().ok())
        .filter(|&size| size > 0)
        .map_or(1, |size| size as usize)
}

/// The title of a defline (ParseDefline with fNoParseID, then x_ApplyMods' trim).
fn title(defline: &[u8]) -> Vec<u8> {
    let len = defline.len();
    if len <= 1 || defline[1..].iter().all(|&b| space(b)) {
        return Vec::new();
    }
    let start = 1 + defline[1..].iter().position(|&b| !space(b)).unwrap();
    let end = start
        + 1
        + defline[start + 1..]
            .iter()
            .position(|&b| b < b' ')
            .unwrap_or(len - start - 1);
    let text = &defline[start..end];
    let last = text.iter().rposition(|&b| !space(b)).map_or(0, |p| p + 1);
    text[..last].to_vec()
}

fn reference(input: &[u8], protein: bool, data_loaders: bool) -> Reference {
    let mut lines = Lines::new(input);
    let mut out = Reference::default();
    let total = input.len();
    let bytes = |line: &[usize]| line.iter().map(|&o| input[o]).collect::<Vec<u8>>();
    while !lines.at_eof() {
        // ReadOneSeq of CBlastInputReader: with the data loaders on, the first line is tried as
        // a Seq-id.
        if data_loaders {
            lines.next_line();
            lines.unget_line();
        }
        let mut need_defline = true;
        let mut record = RefRecord {
            title: Vec::new(),
            header_offset: 0,
            sequence_offset: 0,
            end_offset: total,
            residues: Vec::new(),
            close_line: u64::MAX,
        };
        while !lines.at_eof() {
            let c = lines.peek_char();
            assert!(!lines.at_eof(), "unexpected end of file");
            if c == Some(b'>') {
                let raw = lines.next_line();
                let modified = modify(raw.clone(), input);
                if starts_with(&modified, input, b">?") {
                    lines.unget_line();
                } else if need_defline {
                    record.title = title(&bytes(&modified));
                    record.header_offset = raw[0];
                    record.sequence_offset = lines.peek().unwrap_or(total);
                    need_defline = false;
                    continue;
                } else {
                    record.end_offset = raw[0];
                    record.close_line = lines.line_number;
                    lines.unget_line();
                    break;
                }
            }
            let raw = lines.next_line();
            let line = trim(&raw, input);
            if line.is_empty() || matches!(input[line[0]], b'!' | b'#' | b';') {
                continue;
            }
            if need_defline {
                need_defline = false;
            }
            let line = modify(line, input);
            if starts_with(&line, input, b">?") {
                out.gap = true;
                let gap = if protein { b'X' } else { b'N' };
                for _ in 0..gap_length(&bytes(&line)) {
                    record.residues.push(gap);
                }
                continue;
            }
            for &offset in &line {
                let byte = input[offset];
                if byte == b';' {
                    break;
                }
                if residue_type(byte, protein) {
                    record.residues.push(stored(byte, protein));
                }
            }
        }
        if need_defline {
            break;
        }
        out.records.push(record);
    }
    out.joins = lines.pushed;
    out.lost = lines.lost;
    out
}

// ---------------------------------------------------------------------------------------
// The expected scan.

#[derive(Debug)]
enum Expected {
    Records(Vec<RefRecord>),
    SeqId(String),
    /// The reader's error: the records before it, and the offset of the record that it fails on
    /// (`Scanned::stop`, line WQA's D10, 2026-11-19).
    Parse(String, Vec<RefRecord>, u64),
}

/// What the generated inputs exercised.
#[derive(Default, Debug)]
struct Coverage {
    records: usize,
    large: usize,
    empty: usize,
    headerless: usize,
    seq_id: usize,
    /// A first line that the reader refuses as a Seq-id with the data loaders on, read with them
    /// off.
    seq_id_read: usize,
    /// Records read with a gap line's letters.
    gap: usize,
    parse: usize,
    joins: usize,
    lost: usize,
    crlf: usize,
    cr_only: usize,
    non_utf8: usize,
}

fn expected(
    input: &[u8],
    config: ReaderConfig,
    context: &str,
    coverage: &mut Coverage,
) -> Expected {
    let (records, end) = engine(input, config);
    let reference = reference(input, config.protein, config.data_loaders);
    // The reference reads the reader's records (titles and residues).
    for (index, record) in records.iter().enumerate() {
        let want = &reference.records[index];
        assert_eq!(record.title, want.title, "{context}: title {index}");
        assert_eq!(
            record.sequence.to_ascii_uppercase(),
            want.residues,
            "{context}: residues {index}"
        );
    }
    if matches!(end, EngineEnd::Done) {
        assert_eq!(records.len(), reference.records.len(), "{context}: count");
    }
    let stop_line = match &end {
        EngineEnd::Unsupported(message) => {
            assert!(
                config.data_loaders && message.contains("may be a sequence identifier"),
                "{context}: {message}"
            );
            coverage.seq_id += 1;
            return Expected::SeqId(message.clone());
        }
        EngineEnd::Parse { line, .. } => *line,
        EngineEnd::Done => u64::MAX,
    };
    coverage.joins += reference.joins as usize;
    coverage.lost += reference.lost as usize;
    coverage.gap += reference.gap as usize;
    let closed: Vec<RefRecord> = reference
        .records
        .iter()
        .take_while(|record| {
            record.close_line < stop_line
                || (stop_line == u64::MAX && record.close_line == u64::MAX)
        })
        .cloned()
        .collect();
    if let EngineEnd::Parse { message, .. } = end {
        coverage.parse += 1;
        assert_eq!(
            closed.len(),
            records.len(),
            "{context}: records before the error"
        );
        let offset = reference.records[records.len()].header_offset as u64;
        return Expected::Parse(message, closed, offset);
    }
    Expected::Records(closed)
}

fn check(input: &[u8], random: &mut Random, context: &str, coverage: &mut Coverage) {
    let mut refused_with_loaders = [false; 2];
    for data_loaders in [true, false] {
        for protein in [false, true] {
            let context = format!(
                "{context} {} loaders {}",
                if protein { "protein" } else { "nucleotide" },
                if data_loaders { "on" } else { "off" }
            );
            let config = config(protein, data_loaders);
            let want = expected(input, config, &context, coverage);
            let scanned = scan_ncbi(input, config);
            match (&want, &scanned) {
                (Expected::Records(records), Ok(scanned))
                | (Expected::Parse(_, records, _), Ok(scanned)) => {
                    assert_eq!(
                        scanned.records.len(),
                        records.len(),
                        "{context}: record count"
                    );
                    match &want {
                        Expected::Parse(message, _, offset) => assert_eq!(
                            scanned.stop,
                            Some(ReaderStop {
                                offset: *offset,
                                // The record starts with a defline unless it is the input's first,
                                // read without one (review M2, 2026-11-20).
                                defline: input.get(*offset as usize) == Some(&b'>'),
                                // The reader's NCBI text as it leaves LOSAT, in LOSAT's words.
                                message: losat::web_adapter::losat_text(message).into_owned()
                            }),
                            "{context}: reader error"
                        ),
                        _ => assert_eq!(scanned.stop, None, "{context}: no reader error"),
                    }
                    if refused_with_loaders[protein as usize] {
                        coverage.seq_id_read += 1;
                    }
                    for (index, (record, got)) in
                        records.iter().zip(scanned.records.iter()).enumerate()
                    {
                        check_record(record, got, &context, index);
                        coverage.records += 1;
                        if got.length == 0 {
                            coverage.empty += 1;
                        }
                        if got.length > LONG {
                            coverage.large += 1;
                        }
                        if index == 0 && got.header_offset == got.sequence_offset {
                            coverage.headerless += 1;
                        }
                    }
                    let counts: Vec<[u64; 256]> = records.iter().map(dense_counts).collect();
                    captured::take_frames();
                    let answer = write_answer(scanned).unwrap();
                    assert_eq!(
                        captured::take().scan_json(&answer),
                        dense_json(scanned, &counts),
                        "{context}: scan answer"
                    );
                }
                (Expected::SeqId(message), Err(error)) => {
                    refused_with_loaders[protein as usize] = true;
                    assert_eq!(
                        error,
                        &ScanError::Refused {
                            message: message.clone(),
                            record: 0
                        },
                        "{context}: refusal"
                    )
                }
                _ => panic!("{context}: expected {want:?}, scanned {scanned:?}"),
            }
            // Chunked scans give the same result.
            for chunking in 0..3 {
                let mut scanner = NcbiScanner::new(config);
                let mut at = 0;
                while at < input.len() {
                    let size = match chunking {
                        0 => 1,
                        1 => 1 + random.below(7) as usize,
                        _ => 1 + random.below(9000) as usize,
                    };
                    let end = (at + size).min(input.len());
                    scanner.feed(&input[at..end]);
                    at = end;
                }
                assert_eq!(scanner.finish(), scanned, "{context}: chunking {chunking}");
            }
        }
    }
}

fn check_record(record: &RefRecord, got: &ScanRecord, context: &str, index: usize) {
    let first_word = record
        .title
        .split(|&b| b == b' ')
        .next()
        .unwrap_or_default();
    assert_eq!(
        got.id,
        String::from_utf8_lossy(first_word),
        "{context}: id {index}"
    );
    assert_eq!(
        got.header_offset, record.header_offset as u64,
        "{context}: header offset {index}"
    );
    assert_eq!(
        got.sequence_offset, record.sequence_offset as u64,
        "{context}: sequence offset {index}"
    );
    assert_eq!(
        got.end_offset, record.end_offset as u64,
        "{context}: end offset {index}"
    );
    assert_eq!(
        got.length,
        record.residues.len() as u64,
        "{context}: length {index}"
    );
    let counts = dense_counts(record);
    assert_eq!(
        got.residue_counts.to_counts(),
        counts,
        "{context}: residue counts {index}"
    );
    // A record keeps one count per letter it has.
    assert_eq!(
        got.residue_counts.iter().count(),
        counts.iter().filter(|&&count| count != 0).count(),
        "{context}: residue count storage {index}"
    );
}

/// The count of every byte among a record's stored residues.
fn dense_counts(record: &RefRecord) -> [u64; 256] {
    let mut counts = [0u64; 256];
    for &residue in &record.residues {
        counts[residue as usize] += 1;
    }
    counts
}

/// The *scan* JSON of ABI version 20 as the scan wrote it while each record kept the count of every
/// byte (`counts[index]`, a 256-entry array per record), before the records kept only the counts of
/// their letters (line WUX, 2026-12-01): the answer, its columns rendered in this form
/// (`captured::Captured::scan_json`), must stay byte for byte the same.
fn dense_json(scanned: &Scanned, counts: &[[u64; 256]]) -> String {
    use losat_web_adapter::json::string;
    use std::fmt::Write as _;
    let mut out = String::from("{\"records\":[");
    for (index, record) in scanned.records.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        let _ = write!(out, "{{\"index\":{index},\"id\":");
        string(&mut out, &record.id);
        let _ = write!(
            out,
            ",\"header_offset\":{},\"sequence_offset\":{},\"end_offset\":{},\"length\":{}",
            record.header_offset, record.sequence_offset, record.end_offset, record.length
        );
        out.push_str(",\"residue_counts\":{");
        let mut first = true;
        for (byte, &count) in counts[index].iter().enumerate() {
            if count == 0 {
                continue;
            }
            if !first {
                out.push(',');
            }
            first = false;
            let key = if (0x21..=0x7e).contains(&byte) {
                (byte as u8 as char).to_string()
            } else {
                format!("0x{byte:02x}")
            };
            string(&mut out, &key);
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
        string(&mut out, &stop.message);
        out.push('}');
    }
    out.push('}');
    out
}

// ---------------------------------------------------------------------------------------
// Inputs.

const TITLES: [&[u8]; 14] = [
    b"seq1",
    b"chr_2 two words",
    b"gi|123|ref|NC_1.1| desc",
    b" leading",
    b"\ttab\tinside",
    b"\xc3\xa9t\xc3\xa9 caf\xc3\xa9",
    b"bad\xff\xfeutf8 x",
    b"",
    b"   ",
    b"x\x01ctl",
    b"ACGTACGTACGTACGTACGTACGTACGT",
    b"?_odd",
    b"q;semi",
    b"\xef\xbb\xbfbom",
];
/// Titles with a Seq-id that names a molecule under `-parse_deflines` (protein, nucleotide, none).
const ID_TITLES: [&[u8]; 6] = [
    b"sp|P99995.1|NAME_W protein",
    b"gnl|TI|12345 trace",
    b"ref|NC_000001.11| nucleotide",
    b"ref|NP_000001.1| protein",
    b"local1 words",
    b"?_sp|P99996.1|NAME_X",
];
const NUCLEOTIDES: &[u8] = b"ACGTACGTACGTNacgtnRYKMSWBDHVuU";
const PROTEINS: &[u8] = b"ACDEFGHIKLMNPQRSTVWYXacdefghiklmnpqrstvwy*UOBZJ";
const NOISE: &[&[u8]] = &[
    b" ",
    b"\t",
    b"-",
    b"--",
    b"1",
    b"9",
    b".",
    b"@",
    b"\x0b",
    b"\x0c",
    b"\xc3\xa9",
    b"\xff",
    b"*",
    b"e",
    b"E",
    b"x",
    b"X",
    b"\xa0",
    b">",
    b"!",
    b"#",
];
const COMMENTS: &[&[u8]] = &[
    b"# comment",
    b"!bang",
    b";semi colon",
    b"  # indented",
    b"\t;tab",
    b"",
    b"   ",
];
const FIRST_LINES: &[&[u8]] = &[
    b"AB123456",
    b"gb|X|",
    b"NC_000001.1",
    b"ACGTACGTAC",
    b"contig1",
    b"0123",
    b"1abc",
    b"\xef\xbb\xbfACGT",
];

#[derive(Clone, Copy)]
enum Style {
    Lf,
    CrLf,
    Cr,
    Mixed,
}

fn eol(style: Style, random: &mut Random) -> &'static [u8] {
    match style {
        Style::Lf => b"\n",
        Style::CrLf => b"\r\n",
        Style::Cr => b"\r",
        Style::Mixed => random.bytes(&[b"\n", b"\r\n", b"\r", b"\n\r", b"\r\r\n"]),
    }
}

fn generate(random: &mut Random) -> Vec<u8> {
    generate_with(random, &TITLES)
}

fn generate_with(random: &mut Random, titles: &[&'static [u8]]) -> Vec<u8> {
    let style = *random.pick(&[Style::Lf, Style::Lf, Style::CrLf, Style::Cr, Style::Mixed]);
    let protein_letters = random.chance(40);
    let letters = if protein_letters {
        PROTEINS
    } else {
        NUCLEOTIDES
    };
    let noisy = random.chance(40);
    let mut text: Vec<u8> = Vec::new();
    if random.chance(3) {
        text.extend_from_slice(b"\xef\xbb\xbf");
    }
    if random.chance(4) {
        text.extend_from_slice(random.bytes(FIRST_LINES));
        text.extend_from_slice(eol(style, random));
    }
    if random.chance(10) {
        text.extend_from_slice(random.bytes(COMMENTS));
        text.extend_from_slice(eol(style, random));
    }
    let records = random.below(6);
    let headerless = random.chance(10);
    // At most one gap line, in a random record.
    let gap_record = random.chance(8).then(|| random.below(records.max(1)));
    for record in 0..records {
        if !(record == 0 && headerless) {
            text.push(b'>');
            if random.chance(3) {
                text.extend_from_slice(b"?_");
            }
            text.extend_from_slice(random.bytes(titles));
            text.extend_from_slice(eol(style, random));
        }
        let length = match random.below(12) {
            0 => 0,
            1 => LONG * 2 + random.below(LONG),
            _ => random.below(400),
        };
        let uniform = random.chance(50);
        let width = 1 + random.below(80);
        let mut written = 0;
        if random.chance(10) {
            text.extend_from_slice(eol(style, random)); // a blank line before the sequence
        }
        while written < length {
            let line = if uniform { width } else { 1 + random.below(90) }.min(length - written);
            for position in 0..line {
                if noisy && position > 0 && random.chance(3) {
                    text.extend_from_slice(random.bytes(NOISE));
                }
                text.push(*random.pick(letters));
            }
            written += line;
            if noisy && random.chance(5) {
                text.push(b';');
                text.extend_from_slice(b"ACGT note");
            }
            if !uniform && random.chance(3) {
                // A line end of another style inside the line (NCBI joins lines there),
                // sometimes before a comment mark or after a `;`.
                text.extend_from_slice(random.bytes(&[
                    b"\r", b"\n", b"\r#c", b"\n#c", b"\r!", b"\r;c", b";c\r", b"\r  #",
                ]));
            }
            text.extend_from_slice(eol(style, random));
            if !uniform && random.chance(4) {
                text.extend_from_slice(random.bytes(COMMENTS));
                text.extend_from_slice(eol(style, random));
            }
            if gap_record == Some(record) && random.chance(20) {
                // A gap line.
                text.extend_from_slice(random.bytes(&[
                    b">?5",
                    b">?",
                    b">?unk100",
                    b" >?3",
                    b">?_?2",
                ]));
                text.extend_from_slice(eol(style, random));
            }
        }
        if random.chance(10) {
            text.extend_from_slice(eol(style, random)); // a blank line after the sequence
        }
        if noisy && random.chance(5) {
            text.extend_from_slice(b"@@@@ junk");
            text.extend_from_slice(eol(style, random));
        }
    }
    if random.chance(15) && !text.is_empty() {
        text.pop(); // no final line end, or a cut CRLF
    }
    if random.chance(10) {
        // A tail after a late line end of the other style.
        text.extend_from_slice(random.bytes(&[
            b"\nACGT",
            b"\rACGT",
            b"\nAC-GT\n",
            b"\r\nGG",
            b"\rAC\nGGGG",
            b"\rAC\nGG\nTT",
        ]));
    }
    text
}

/// A file whose line 2 has a CR inside a CRLF-style line, whose last CR-style line has an
/// LF `offset` bytes before the end of 8191-byte window `window`, followed by `tail` bytes
/// and `end` (the engine's `window_boundary_input`: a tail of 2 to 256 bytes can be lost).
fn window_boundary_input(window: usize, offset: usize, tail: usize, end: &[u8]) -> Vec<u8> {
    let lf = 8191 * window - offset;
    let mut text = b">first\r\nAC-GT\rACGT\n".to_vec();
    while text.len() + 53 < lf - 10 {
        text.extend_from_slice(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\r");
    }
    while text.len() < lf {
        text.push(b'C');
    }
    text.push(b'\n');
    text.extend(std::iter::repeat_n(b'G', tail));
    text.extend_from_slice(end);
    text
}

fn note(input: &[u8], coverage: &mut Coverage) {
    let crlf = input.windows(2).any(|pair| pair == b"\r\n");
    if crlf {
        coverage.crlf += 1;
    }
    if input.contains(&b'\r') && !input.contains(&b'\n') {
        coverage.cr_only += 1;
    }
    if std::str::from_utf8(input).is_err() {
        coverage.non_utf8 += 1;
    }
}

#[test]
fn ncbi_scan_agrees_with_the_reader_on_generated_inputs() {
    let mut random = Random(0x5eed_2026_1009_0009);
    let mut coverage = Coverage::default();
    let cases = std::env::var("SCAN_NCBI_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1500);
    for case in 0..cases {
        let input = generate(&mut random);
        note(&input, &mut coverage);
        check(&input, &mut random, &format!("case {case}"), &mut coverage);
    }
    eprintln!("{coverage:?}");
    let Coverage {
        records,
        large,
        empty,
        headerless,
        seq_id,
        seq_id_read,
        gap,
        parse,
        joins,
        lost,
        crlf,
        cr_only,
        non_utf8,
    } = coverage;
    assert!(
        records >= 3000
            && large >= 50
            && empty >= 50
            && headerless >= 50
            && seq_id >= 20
            && seq_id_read >= 10
            && gap >= 20
            && parse >= 50
            && joins >= 300
            && lost >= 5
            && crlf >= 300
            && cr_only >= 100
            && non_utf8 >= 100,
        "{coverage:?}"
    );
}

fn edge_cases() -> Vec<Vec<u8>> {
    let mut cases: Vec<Vec<u8>> = [
        &b""[..],
        b"\n",
        b"   \n\t\n",
        b"# only a comment\n;another\n",
        b">",
        b">\n",
        b"> \n",
        b">\n>b\nAC\n",
        b">a\nACGT\nAC",
        b">a\r\nACGT\r\nAC\r\n",
        b">a\rACGT\rAC\r",
        b">a\nACGT\r\nAC\rGT\n",
        b">a\nAC GT  \n-AC;GT\nAC\t\n",
        b"ACGT\nACGT\n>b\nAC\n",
        b"# c\nACGT\n",
        b"\n\nACGT\n",
        b">a\n>?5\nACGT\n",
        b">a\nACGT\n>?\n",
        b">a\nACGT\n  >?3\n",
        b">a\nACGT\n>?_?2\n",
        b">?_x desc\nACGT\n",
        b">?_\nACGT\n",
        b">a\n >x\nACGT\n",
        b">a\n@@@@\n",
        b">a\nAC;@@@@@@@@\n",
        b">a\n---\n",
        b">a\n12345\n",
        b">a\nACGT\n@@@@\n",
        b"AB123456\nACGT\n",
        b"gb|X|\n",
        b"  NC_000001.1\n",
        b"contig1\nACGT\n",
        b"\xef\xbb\xbfACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        b"\xef\xbb\xbf>q1\nACGT\n",
        b">\xc3\xa9t\xc3\xa9 d\nACGT\n",
        b">bad\xff id\nACGT\n",
        b">a\nAC\xc3\xa9GT\xffAC\n",
        // Joins: a CR inside an LF file, an LF inside a CR file.
        b">q1 first\nACGTACGT\r\nCTTAAG\r>q2 second\nTGGCATTTTTATTACACTCAGAAACAG\n",
        b">f\rAC-GTACGTAGGC\rGG-ACACGTAGG\nATTAC-CAGACG\rTT-GGACGT\r",
        b">first\r\nTC-TTGGCTCAAT\rTT-TTTAACGTGAGG\r\r\nACGTACGT\n-ACGTACGTACGTAC",
        b">first\r\nTC-TTGGCTCAAT\rTT-TTTAACGTGAGG\r\r\nACGTACGT\n-ACGTACGTACGTAC\n",
        b">f\nAC\r#c\nACGT\nGG\n",
        b">f\nAC\rGT;x\nACGT\nGG\n",
        b">f\r\nA\r#cmt\nACGT\n",
        b">f\nAC\r>g\nGT\n",
        b">f\r\nAC\rGT\nTT\nAA",
        b">f\r\nAC\rGT\nTT\nAA\n",
        b">f\r\nAC\rGT\nTT\n>?5",
        b">f\r\nAC\rGT\nTT\n@@@@",
        b">f\nAC\r#c\nACGT\nGG\nG\n",
        b">f\nAC\rGT;x\nACGT\nGG\nG\n",
        b">f\r\nA\r#cmt\nACGT\nGG\nG\n",
        b">f\nAC\nGT\r!x\nACGT\nG\n",
        b">f\rAC\rGT\n#x\rACGT\rG\r",
    ]
    .iter()
    .map(|case| case.to_vec())
    .collect();
    // A record's first data line of more than 70 bytes, white space after its third: whether a
    // byte after the 70th is other than white space decides the check (`CheckDataLine`).
    for tail in [&b"\n"[..], b" X\n", b"X\n"] {
        let mut case = b">a\nAB!".to_vec();
        case.extend(std::iter::repeat_n(
            b' ',
            if tail == b"X\n" { 67 } else { 68 },
        ));
        case.extend_from_slice(tail);
        cases.push(case);
    }
    for window in 1..=2 {
        for offset in 1..=4 {
            for tail in [0, 1, 2, 23, 255, 256, 257, 4100] {
                for end in [&b""[..], b"\r", b"\n", b"\r\n"] {
                    cases.push(window_boundary_input(window, offset, tail, end));
                }
            }
        }
    }
    // Long records with irregular lines, and a uniform one.
    let mut long = b">long\n".to_vec();
    for line in 0..3000 {
        long.extend(std::iter::repeat_n(b'A', 40 + line % 50));
        long.extend_from_slice(if line % 7 == 0 { b"\r\n" } else { b"\n" });
    }
    cases.push(long);
    let mut long = b">long\r\n".to_vec();
    for _ in 0..3000 {
        long.extend_from_slice(&[b'C'; 60]);
        long.extend_from_slice(b"\r\n");
    }
    cases.push(long);
    cases
}

#[test]
fn ncbi_scan_agrees_with_the_reader_on_edge_cases() {
    let mut random = Random(9);
    let mut coverage = Coverage::default();
    for (index, input) in edge_cases().iter().enumerate() {
        note(input, &mut coverage);
        check(input, &mut random, &format!("edge {index}"), &mut coverage);
    }
    eprintln!("{coverage:?}");
}

/// What the checks of the letters exercised.
#[derive(Default, Debug)]
struct LetterCoverage {
    records: usize,
    /// Records read from their own bytes.
    alone: usize,
    /// Records of an input with a CR without its LF and an LF, read from the whole input.
    whole: usize,
    /// Of those, the records whose own bytes give other letters.
    joined: usize,
    /// Readings of several of an input's records, some left out.
    several: usize,
    /// Records with a gap line in their bytes.
    gap: usize,
    /// Records whose Seq-id names the other molecule than the program's input.
    other_molecule: usize,
}

/// Whether the input has a CR that no LF follows and an LF: the host then gives the reader the
/// whole input (`recordReadings` of web/packages/losat states the same rule).
fn mixes_line_ends(input: &[u8]) -> bool {
    let lone_cr =
        (0..input.len()).any(|at| input[at] == b'\r' && input.get(at + 1) != Some(&b'\n'));
    lone_cr && input.contains(&b'\n')
}

/// The letters of the records `records` of `input`, given in pieces of up to `piece` bytes until
/// the last of these records has ended.
fn letters_of(
    input: &[u8],
    config: ReaderConfig,
    records: Vec<u32>,
    piece: usize,
) -> Result<Vec<Vec<u8>>, String> {
    EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let mut letters = vec![Vec::new(); records.len()];
    let mut reading = LetterReading::begin(config, records.clone())?;
    for piece in input.chunks(piece) {
        if reading.chunk(piece)? {
            break;
        }
    }
    reading.end()?;
    let mut last = 0;
    for (stream, frame) in EMITTED.with(|emitted| std::mem::take(&mut *emitted.borrow_mut())) {
        assert_eq!(stream, STREAM_LETTERS);
        let number = u32::from_le_bytes(frame[..4].try_into().unwrap());
        let at = records.binary_search(&number).unwrap();
        assert!(
            at >= last,
            "the frames of a record come before the next one's"
        );
        last = at;
        letters[at].extend_from_slice(&frame[4..]);
    }
    Ok(letters)
}

/// The letters of the first record of `own`.
fn first_letters(own: &[u8], config: ReaderConfig, piece: usize) -> Result<Vec<u8>, String> {
    letters_of(own, config, vec![0], piece).map(|mut letters| letters.remove(0))
}

/// The letters of every record of `input` are those that the engine's reader of the whole input
/// stores, as a search of the input sees them.
fn check_letters(input: &[u8], random: &mut Random, context: &str, coverage: &mut LetterCoverage) {
    let whole = mixes_line_ends(input);
    for (protein, parse_deflines) in [(false, false), (true, false), (false, true), (true, true)] {
        let context = format!("{context} protein {protein} -parse_deflines {parse_deflines}");
        let config = config(protein, false).with_parse_deflines(parse_deflines);
        let (records, _) = engine(input, config);
        let scanned = scan_ncbi(input, config).unwrap().records;
        assert!(scanned.len() >= records.len(), "{context}");
        let want: Vec<Vec<u8>> = records
            .iter()
            .map(|record| record.sequence.to_ascii_uppercase())
            .collect();
        // One reading of the whole input, whatever its line ends, gives all the records, and any
        // of them.
        let all: Vec<u32> = (0..want.len() as u32).collect();
        let some: Vec<u32> = all.iter().copied().filter(|_| random.chance(50)).collect();
        for wanted in [&all, &some] {
            let piece = 1 + random.below(9000) as usize;
            let got = letters_of(input, config, wanted.clone(), piece).unwrap();
            let want = wanted.iter().map(|&at| &want[at as usize]);
            assert!(got.iter().eq(want), "{context}: records {wanted:?}");
        }
        coverage.several += usize::from(some.len() > 1);
        for (index, (want, place)) in want.iter().zip(scanned.iter()).enumerate() {
            let context = format!("{context} record {index}");
            let own = &input[place.header_offset as usize..place.end_offset as usize];
            let piece = 1 + random.below(9000) as usize;
            assert_eq!(place.length, want.len() as u64, "{context}: length");
            let alone = first_letters(own, config, piece);
            if whole {
                coverage.whole += 1;
                coverage.joined += usize::from(alone.as_ref() != Ok(want));
            } else {
                assert!(
                    alone.as_ref() == Ok(want),
                    "{context}: letters from its own bytes"
                );
                coverage.alone += 1;
            }
            coverage.records += 1;
            coverage.gap += usize::from(own.windows(2).any(|pair| pair == b">?"));
            let plain = config_letters(own, protein);
            coverage.other_molecule += usize::from(parse_deflines && plain != place.length);
        }
    }
}

/// The number of letters of the record of `own` without `-parse_deflines` (0 when it is refused).
fn config_letters(own: &[u8], protein: bool) -> u64 {
    first_letters(own, config(protein, false), own.len().max(1))
        .map_or(0, |letters| letters.len() as u64)
}

#[test]
fn letters_are_those_of_the_reader_of_the_whole_input() {
    let mut random = Random(0x5eed_2026_1221_0014);
    let mut coverage = LetterCoverage::default();
    let cases = std::env::var("SCAN_NCBI_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1500);
    for case in 0..cases {
        let titles: &[&[u8]] = if case % 2 == 0 { &TITLES } else { &ID_TITLES };
        let input = generate_with(&mut random, titles);
        check_letters(&input, &mut random, &format!("case {case}"), &mut coverage);
    }
    for (index, input) in edge_cases().iter().enumerate() {
        check_letters(input, &mut random, &format!("edge {index}"), &mut coverage);
    }
    eprintln!("{coverage:?}");
    assert!(
        coverage.records >= 3000
            && coverage.alone >= 1000
            && coverage.whole >= 1000
            && coverage.joined >= 50
            && coverage.several >= 1000
            && coverage.gap >= 100
            && coverage.other_molecule >= 100,
        "{coverage:?}"
    );
}

// A record longer than LOSAT reads (2,147,483,647 letters, gaps included) is refused in the CLI's
// words, at the record, and the records before it are whole (line WQA's D13 (d), 2026-11-20). A
// gap line gives the letters without the bytes: the scan does not hold them, so no 2 GiB input is
// made.
#[test]
fn a_record_longer_than_losat_reads_is_refused_in_the_cli_words() {
    let at_limit = b">a\nACGT\n>b\n>?2147483647\n>c\nGG\n";
    let scanned = scan_ncbi(at_limit, ReaderConfig::query("BLASTN", false, true))
        .unwrap()
        .records;
    let lengths: Vec<u64> = scanned.iter().map(|record| record.length).collect();
    assert_eq!(lengths, [4, 2_147_483_647, 2]);
    assert_eq!(scanned[1].residue_counts.get(b'N'), 2_147_483_647);
    // The bytes that the reader does not store are no letters of the record.
    let more_bytes = b">b\n>?2147483640\nACG 12--\ntacg;ACGT\n--\n>c\nGG\n";
    let scanned = scan_ncbi(more_bytes, ReaderConfig::query("BLASTN", false, true))
        .unwrap()
        .records;
    assert_eq!(scanned[0].length, 2_147_483_647);
    assert_eq!(scanned[0].residue_counts.get(b'N'), 2_147_483_640);
    assert_eq!(scanned[0].residue_counts.get(b'A'), 2);
    for (input, config, message) in [
        (
            &b">a\nACGT\n>b\n>?2147483640\nACG 12--\ntacg;ACGT\n--\nA\n>c\nGG\n"[..],
            ReaderConfig::query("BLASTN", false, true),
            "a query record longer than 2147483647 letters is not supported by LOSAT's BLASTN",
        ),
        (
            b">a\nACGT\n>b\n>?2147483647\nA\n>c\nGG\n",
            ReaderConfig::query("BLASTN", false, true),
            "a query record longer than 2147483647 letters is not supported by LOSAT's BLASTN",
        ),
        (
            b">a\nACGT\n>b\nMK\n>?2147483646\n",
            ReaderConfig::subject("BLASTP", true, false),
            "a subject record longer than 2147483647 letters is not supported by LOSAT's BLASTP",
        ),
    ] {
        let refused = ScanError::Refused {
            message: message.to_string(),
            record: 8,
        };
        assert_eq!(scan_ncbi(input, config), Err(refused.clone()));
        let mut scanner = NcbiScanner::new(config);
        for byte in input {
            scanner.feed(std::slice::from_ref(byte));
        }
        assert_eq!(scanner.finish(), Err(refused));
    }
}
