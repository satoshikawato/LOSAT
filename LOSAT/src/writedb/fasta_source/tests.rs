//! Tests of the FASTA source against makeblastdb 2.17.0 (`-blastdb_version 4`, no
//! `-parse_seqids`).
//!
//! The expected values are what makeblastdb printed and what its databases hold
//! (`LOSAT/tests/unit/makeblastdb_cases/fasta.tsv`, and the values cited in the tests). The
//! tests add the part of `CBuildDatabase::AddSequences` that decides whether a sequence is
//! stored (`run`), so that a whole input compares with makeblastdb's messages and database.

use crate::utils::random_tests::Random;
use std::io::Read;

use super::line_reader::BUFFER_SIZE;
use super::*;
use crate::seqdb::{SeqDb, SeqType};
use crate::writedb::tests::case_files::CaseFile;

/// A sequence of a makeblastdb database.
struct Rec {
    /// The title of the header file.
    title: Vec<u8>,
    length: u64,
    /// The residues as letters (NCBIstdaa or the bases with their ambiguity codes).
    residues: String,
    /// Whether the sequence has an ambiguity block (possibly an empty one).
    ambiguity: bool,
}

/// One input and what makeblastdb made of it.
struct Case {
    name: String,
    protein: bool,
    input: Vec<u8>,
    /// The reader's warnings, in order.
    warnings: Vec<String>,
    /// `Ignoring sequence '<id>' as it has no sequence data`.
    ignored: Vec<String>,
    /// The text after `BLAST Database creation error: `.
    error: Option<String>,
    /// The sequences of the database; `None` when makeblastdb wrote none.
    records: Option<Vec<Rec>>,
}

/// The cases of `fasta.tsv`; `none<TAB>title` stands for no database.
fn makeblastdb_cases() -> Vec<Case> {
    let text = include_str!("../../../tests/unit/makeblastdb_cases/fasta.tsv");
    CaseFile::new("fasta.tsv", text).cases(|file, name| Case {
        name,
        protein: file.parsed("protein"),
        input: file.bytes("input"),
        warnings: file.list("warning", CaseFile::text),
        ignored: file.list("ignored", CaseFile::text),
        error: file.optional("error", CaseFile::text),
        records: Some(file.list("title", |file, key| Rec {
            title: file.bytes(key),
            length: file.parsed("length"),
            residues: file.text("residues"),
            ambiguity: file.parsed("ambiguity"),
        }))
        .filter(|records| !records.is_empty()),
    })
}

/// What makeblastdb reports for an input, and the sequences it stores.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    warnings: Vec<Vec<u8>>,
    ignored: Vec<String>,
    error: Option<String>,
    added: Vec<Bioseq>,
}

/// What `CBuildDatabase::AddSequences` and the writer do with a sequence of the source,
/// as far as it decides what is stored.
enum Fate {
    Stored,
    /// `Ignoring sequence '<id>' as it has no sequence data`.
    Ignored(String),
    /// The text after `BLAST Database creation error: `.
    Error(String),
}

/// The tests of `AddSequences` (build_db.cpp:864-876: the length limit, then
/// `Ignoring sequence` for a length of 0 or when `x_EditAndAddBioseq` finds no sequence
/// data) and the writer's error for sequence data it cannot read
/// (writedb_impl.cpp:1032-1038).
fn fate(bioseq: &Bioseq) -> Fate {
    if bioseq.length > 0x7fff_ffff {
        return Fate::Error(format!(
            "Sequences longer than 2,147,483,647 bases are not supported.  Offending sequence is lcl|{}",
            bioseq.local_id
        ));
    }
    if bioseq.length == 0 || bioseq.seq_data.is_none() {
        return Fate::Ignored(format!("lcl|{}", bioseq.local_id));
    }
    if bioseq.seq_data == Some(SeqData::Other) {
        return Fate::Error(format!(
            "Unable to process sequence for entry [{}].",
            bioseq.local_id
        ));
    }
    Fate::Stored
}

/// `bioseq` with the length that `s_FixBioseqDeltas` gives its data, as
/// `CBuildDatabase::delta_fix` sets it after `fate`'s tests (`Bioseq::delta_fix`).
fn fixed(mut bioseq: Bioseq) -> Bioseq {
    if let Some(DeltaFix::Length(length)) = bioseq.delta_fix {
        bioseq.length = length;
        bioseq.delta_fix = None;
    }
    bioseq
}

/// Reads `input` to its end as `CBuildDatabase::AddFasta` does: the source, `fate` for
/// each sequence, and `No sequences added` (build_db.cpp:1410-1412).
fn run<R: Read>(input: R, protein: bool) -> Outcome {
    let mut source = FastaBioseqSource::with_parse_ids(input, protein, false);
    let mut outcome = Outcome {
        warnings: Vec::new(),
        ignored: Vec::new(),
        error: None,
        added: Vec::new(),
    };
    loop {
        let warnings = &mut outcome.warnings;
        let bioseq = match source.next_bioseq(&mut |line: &[u8]| warnings.push(line.to_vec())) {
            Ok(Some(bioseq)) => bioseq,
            Ok(None) => break,
            Err(error) => {
                outcome.error = Some(String::from_utf8(error.message).unwrap());
                return outcome;
            }
        };
        assert_eq!(bioseq.is_aa, protein);
        match fate(&bioseq) {
            Fate::Stored => outcome.added.push(fixed(bioseq)),
            Fate::Ignored(id) => outcome.ignored.push(id),
            Fate::Error(message) => {
                outcome.error = Some(message);
                return outcome;
            }
        }
    }
    assert_eq!(source.next_bioseq(&mut |_| ()), Ok(None));
    if outcome.added.is_empty() {
        outcome.error = Some("No sequences added".to_string());
    }
    outcome
}

/// A reader that returns at most a few bytes for each call.
struct ShortReads<'a> {
    rest: &'a [u8],
    step: usize,
}

impl Read for ShortReads<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        self.step = self.step % 7 + 1;
        let count = self.step.min(buffer.len()).min(self.rest.len());
        buffer[..count].copy_from_slice(&self.rest[..count]);
        self.rest = &self.rest[count..];
        Ok(count)
    }
}

/// The residues of a stored sequence as letters, with the checks of the packed forms: the
/// number of bytes, and zero bits after the last base.
fn residues(bioseq: &Bioseq) -> String {
    let length = bioseq.length as usize;
    let letters: Vec<u8> = match bioseq.seq_data.as_ref().expect("sequence data") {
        SeqData::Ncbieaa(bytes) => {
            assert_eq!(bytes.len(), length);
            bytes.clone()
        }
        SeqData::Ncbi2na(bytes) => {
            assert_eq!(bytes.len(), length.div_ceil(4));
            if !length.is_multiple_of(4) {
                assert_eq!(bytes[length / 4] << (2 * (length % 4)), 0);
            }
            (0..length)
                .map(|i| b"ACGT"[usize::from(bytes[i / 4] >> (6 - 2 * (i % 4)) & 3)])
                .collect()
        }
        SeqData::Ncbi4na(bytes) => {
            assert_eq!(bytes.len(), length.div_ceil(2));
            if !length.is_multiple_of(2) {
                assert_eq!(bytes[length / 2] & 15, 0);
            }
            (0..length)
                .map(|i| b"-ACMGRSVTWYHKDBN"[usize::from(bytes[i / 2] >> (4 - 4 * (i % 2)) & 15)])
                .collect()
        }
        other => panic!("unexpected sequence data {other:?}"),
    };
    String::from_utf8(letters).expect("letters")
}

/// Whether the writer gives the sequence an ambiguity block (`WriteDB_Ncbi4naToBinary`).
fn has_ambiguity_block(bioseq: &Bioseq) -> bool {
    matches!(bioseq.seq_data, Some(SeqData::Ncbi4na(_)))
}

/// The title as the header file has it: the ASN.1 writer replaces the bytes that a
/// VisibleString cannot hold by `#`.
fn header_title(title: &[u8]) -> Vec<u8> {
    title
        .iter()
        .map(|&byte| {
            if (0x20..=0x7e).contains(&byte) {
                byte
            } else {
                b'#'
            }
        })
        .collect()
}

/// The differences between an outcome and makeblastdb's.
fn differences(case: &Case, outcome: &Outcome) -> Vec<String> {
    let mut found = Vec::new();
    let warnings: Vec<String> = outcome
        .warnings
        .iter()
        .map(|line| String::from_utf8_lossy(line).into_owned())
        .collect();
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    let expected: Vec<String> = case
        .warnings
        .iter()
        .map(|line| crate::wording::losat_text(line).into_owned())
        .collect();
    if warnings != expected {
        found.push(format!(
            "warnings {warnings:?}, makeblastdb {:?}",
            case.warnings
        ));
    }
    if outcome.ignored != case.ignored {
        found.push(format!(
            "ignored {:?}, makeblastdb {:?}",
            outcome.ignored, case.ignored
        ));
    }
    if outcome.error != case.error {
        found.push(format!(
            "error {:?}, makeblastdb {:?}",
            outcome.error, case.error
        ));
    }
    // A database is written only without an error.
    let Some(records) = &case.records else {
        return found;
    };
    if outcome.added.len() != records.len() {
        found.push(format!(
            "{} sequences, makeblastdb {}",
            outcome.added.len(),
            records.len()
        ));
        return found;
    }
    for (index, (bioseq, record)) in outcome.added.iter().zip(records).enumerate() {
        if header_title(&bioseq.title) != record.title {
            found.push(format!(
                "sequence {index}: title {:?}, makeblastdb {:?}",
                String::from_utf8_lossy(&bioseq.title),
                String::from_utf8_lossy(&record.title)
            ));
        }
        if bioseq.length != record.length {
            found.push(format!(
                "sequence {index}: length {}, makeblastdb {}",
                bioseq.length, record.length
            ));
            continue;
        }
        let letters = residues(bioseq);
        if letters != record.residues {
            found.push(format!(
                "sequence {index}: residues {letters}, makeblastdb {}",
                record.residues
            ));
        }
        if has_ambiguity_block(bioseq) != record.ambiguity {
            found.push(format!(
                "sequence {index}: ambiguity block {}, makeblastdb {}",
                has_ambiguity_block(bioseq),
                record.ambiguity
            ));
        }
    }
    found
}

/// Every small case of the probe (`db2_edge_probe.py` and `db2_fs_cases.py`): the
/// warnings, the ignored sequences, the error, and each sequence of the database.
#[test]
fn makeblastdb_cases_match() {
    let mut failures = Vec::new();
    let cases = makeblastdb_cases();
    assert_eq!(cases.len(), 178);
    for case in &cases {
        let outcome = run(case.input.as_slice(), case.protein);
        for difference in differences(case, &outcome) {
            failures.push(format!("{}: {difference}", case.name));
        }
        let short = run(
            ShortReads {
                rest: &case.input,
                step: 0,
            },
            case.protein,
        );
        if short != outcome {
            failures.push(format!("{}: short reads change the result", case.name));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A gap line's modifier value or name that a warning quotes stays as it is, also where it reads
/// like an NCBI text that LOSAT writes in its own words (the one table's kept piece,
/// `crate::wording::quoted_modifier`, which `internal_names_bytes` applies): makeblastdb 2.17.0
/// wrote these two warnings for this input (task folder remaining-gaps-20261112, F3 TAG-C,
/// 2026-12-05).
#[test]
fn quoted_gap_modifiers_stay_as_they_are() {
    let found = outcome(
        b">q\nACGTACGTACGTACGTACGTACGT\n>?5 [gap-type=CFastaReader: x]\n>?5 [gap-type=centromere] [linkage-evidence=map] [CFastaReader: y=1]\nACGTACGTACGTACGTACGT\n",
        false,
    );
    assert_eq!(found.error, None);
    assert_eq!(
        found.warnings,
        [
            &b"Unknown gap-type: CFastaReader: x"[..],
            b"Unknown gap modifier name(s): CFastaReader: y",
        ]
    );
}

fn one(input: &[u8], protein: bool) -> Bioseq {
    let mut source = FastaBioseqSource::with_parse_ids(input, protein, false);
    let bioseq = source
        .next_bioseq(&mut |_| ())
        .expect("no error")
        .expect("a sequence");
    assert_eq!(source.next_bioseq(&mut |_| ()), Ok(None));
    bioseq
}

/// The `Seq-data` that reaches the writer: its choice and bytes.
#[test]
fn seq_data_choice_and_bytes() {
    let data = |input: &[u8], protein| {
        let bioseq = fixed(one(input, protein));
        (bioseq.length, bioseq.seq_data)
    };
    // One or two unambiguous bases are NCBI4na (the writer adds an empty ambiguity block:
    // makeblastdb's `G` is `81 00000000`), three or more NCBI2na.
    assert_eq!(
        data(b">a\nG\n", false),
        (1, Some(SeqData::Ncbi4na(vec![0x40])))
    );
    assert_eq!(
        data(b">a\nGA\n", false),
        (2, Some(SeqData::Ncbi4na(vec![0x41])))
    );
    assert_eq!(
        data(b">a\nGAT\n", false),
        (3, Some(SeqData::Ncbi2na(vec![0x8c])))
    );
    assert_eq!(
        data(b">a\nacgt\n", false),
        (4, Some(SeqData::Ncbi2na(vec![0x1b])))
    );
    // `U` is `T`.
    assert_eq!(
        data(b">a\nACGUUu\n", false),
        (6, Some(SeqData::Ncbi2na(vec![0x1b, 0xf0])))
    );
    // Any ambiguity code or gap makes the whole sequence NCBI4na.
    assert_eq!(
        data(b">a\nACGTN\n", false),
        (5, Some(SeqData::Ncbi4na(vec![0x12, 0x48, 0xf0])))
    );
    assert_eq!(
        data(b">a\nAC-GT\n", false),
        (5, Some(SeqData::Ncbi4na(vec![0x12, 0xf4, 0x80])))
    );
    assert_eq!(
        data(b">a\nAC\n>?3\nGT\n", false),
        (7, Some(SeqData::Ncbi4na(vec![0x12, 0xff, 0xf4, 0x80])))
    );
    // A lone hyphen at the end of a line is a gap of unknown length: one `N`, and the
    // sequence is one longer than the reader's.
    assert_eq!(
        data(b">a\nACGT-\n", false),
        (5, Some(SeqData::Ncbi4na(vec![0x12, 0x48, 0xf0])))
    );
    // ... but first in the record it leaves a delta that `s_FixBioseqDeltas` does not
    // read: no sequence data (makeblastdb: "Ignoring sequence").
    assert_eq!(data(b">a\n-\nACGT\n", false), (4, None));
    assert_eq!(
        data(b">a\n-\n ACGT\n", false),
        (5, Some(SeqData::Ncbi4na(vec![0xf1, 0x24, 0x80])))
    );
    // A record that is one gap has sequence data without a choice (makeblastdb: "Unable
    // to process sequence for entry"), of length 0 for a lone hyphen (ignored).
    assert_eq!(data(b">a\n>?10\n", false), (10, Some(SeqData::Other)));
    assert_eq!(data(b">a\n--\n", false), (2, Some(SeqData::Other)));
    assert_eq!(data(b">a\n-\n", false), (0, Some(SeqData::Other)));
    assert_eq!(
        data(b">a\n>?1\n>?1\n", false),
        (2, Some(SeqData::Ncbi4na(vec![0xff])))
    );
    // No residues: no sequence data.
    assert_eq!(data(b">a\n", false), (0, None));
    assert_eq!(data(b">a\n", true), (0, None));
    // Protein: NCBIeaa as read, in upper case; `-` and `*` are residues, a `>?` gap a
    // run of `X`.
    assert_eq!(
        data(b">a\nmk*V-l\n", true),
        (6, Some(SeqData::Ncbieaa(b"MK*V-L".to_vec())))
    );
    assert_eq!(
        data(b">a\nMK\n>?3\nVL\n", true),
        (7, Some(SeqData::Ncbieaa(b"MKXXXVL".to_vec())))
    );
    assert_eq!(
        data(b">a\n>?2\n", true),
        (2, Some(SeqData::Ncbieaa(b"XX".to_vec())))
    );
}

/// The local IDs count the records of the input from 1, the empty ones too.
#[test]
fn local_ids_and_titles() {
    let mut source =
        FastaBioseqSource::with_parse_ids(&b">a one\nMKV\n>b two\n>\nGG\n"[..], true, false);
    let mut read = Vec::new();
    while let Some(bioseq) = source.next_bioseq(&mut |_| ()).unwrap() {
        read.push((bioseq.local_id, bioseq.title, bioseq.is_aa, bioseq.length));
    }
    assert_eq!(
        read,
        [
            ("1".to_string(), b"a one".to_vec(), true, 3),
            ("2".to_string(), b"b two".to_vec(), true, 0),
            ("3".to_string(), b"".to_vec(), true, 2),
        ]
    );
    // The title is the definition line after `>`: its bytes, with a tab as three spaces
    // and a ctrl-A as one (`title`).
    assert_eq!(
        one(b">  a\ttab \x01ctl \xc3\xa9 \x7f  \nACGT\n", false).title,
        b"  a   tab  ctl \xc3\xa9 \x7f  "
    );
    assert_eq!(one(b">?_gap t\nACGT\n", false).title, b"gap t");
    assert_eq!(one(b">a", false).title, b"a");
}

/// `prefix`, then lines of 60 `A` and a shorter last line, so that the input has `total`
/// bytes and ends with `tail_eol`.
fn pad_lines(prefix: &[u8], total: usize, eol: &[u8], tail_eol: &[u8]) -> Vec<u8> {
    let mut out = prefix.to_vec();
    while out.len() + 60 + eol.len() + 1 + tail_eol.len() <= total {
        out.extend_from_slice(&[b'A'; 60]);
        out.extend_from_slice(eol);
    }
    let rest = total - out.len() - tail_eol.len();
    assert!(rest >= 1);
    out.extend(std::iter::repeat_n(b'A', rest));
    out.extend_from_slice(tail_eol);
    assert_eq!(out.len(), total);
    out
}

/// The outcome of `input`, read at once and in short reads.
fn outcome(input: &[u8], protein: bool) -> Outcome {
    let outcome = run(input, protein);
    let short = run(
        ShortReads {
            rest: input,
            step: 0,
        },
        protein,
    );
    assert_eq!(short, outcome);
    outcome
}

/// The lengths of the stored sequences and the error.
fn lengths_and_error(input: &[u8], protein: bool) -> (Vec<u64>, Option<String>) {
    let outcome = outcome(input, protein);
    assert!(outcome.warnings.is_empty(), "{:?}", outcome.warnings);
    (
        outcome.added.iter().map(|bioseq| bioseq.length).collect(),
        outcome.error,
    )
}

/// Lines and the 32 KiB buffer of `CBufferedLineReader` (the probe cases `fs_p_buf_*`:
/// the lengths are those of makeblastdb's databases).
#[test]
fn lines_across_buffers() {
    let buffer = BUFFER_SIZE;
    assert_eq!(buffer, 32768);
    // A line feed that is the last byte of a buffer, and the first of the next.
    assert_eq!(
        lengths_and_error(&pad_lines(b">a\n", buffer, b"\n", b"\n"), true),
        (vec![32227], None)
    );
    assert_eq!(
        lengths_and_error(&pad_lines(b">a\n", buffer + 1, b"\n", b"\n"), true),
        (vec![32228], None)
    );
    // CR LF inside the end of a buffer; CR as its last byte.
    assert_eq!(
        lengths_and_error(&pad_lines(b">>a\r\n", buffer, b"\r\n", b"\r\n"), true),
        (vec![31705], None)
    );
    assert_eq!(
        lengths_and_error(&pad_lines(b">>a\r", buffer, b"\r", b"\r"), true),
        (vec![32226], None)
    );
    // CR LF across two buffers with more input after it.
    let mut more = pad_lines(b">>a\r\n", buffer + 1, b"\r\n", b"\r\n");
    more.extend_from_slice(b">b\r\nGG\r\n");
    assert_eq!(lengths_and_error(&more, true), (vec![31706, 2], None));
    // A definition line across two buffers.
    let mut straddle = pad_lines(b">a\n", buffer - 2, b"\n", b"\n");
    straddle.extend_from_slice(b">bcdef g\nGG\n");
    let read = outcome(&straddle, true);
    assert_eq!(read.added.len(), 2);
    assert_eq!(read.added[0].length, 32225);
    assert_eq!(read.added[1].title, b"bcdef g");
    // Lines longer than a buffer (`x_LoadLong`).
    let mut long = b">a\n".to_vec();
    long.extend(b"MKVLAAGG".repeat(20000));
    long.extend_from_slice(b"\n>b\nGG\n");
    assert_eq!(lengths_and_error(&long, true), (vec![160000, 2], None));
    let mut long = b">a\n".to_vec();
    long.extend(std::iter::repeat_n(b'M', 2 * buffer - 4));
    long.push(b'\n');
    assert_eq!(lengths_and_error(&long, true), (vec![65532], None));
    let mut no_eol = b">a\n".to_vec();
    no_eol.extend(std::iter::repeat_n(b'M', buffer - 3));
    assert_eq!(lengths_and_error(&no_eol, true), (vec![32765], None));
    // A title longer than a buffer.
    let mut title = b">".to_vec();
    title.extend(std::iter::repeat_n(b't', buffer + 100));
    title.extend_from_slice(b"\nMKV\n>b\nGG\n");
    let read = run(&title[..], true);
    assert_eq!(read.added[0].title.len(), buffer + 100);
    assert_eq!(read.warnings.len(), 1);
    assert_eq!(read.added[1].title, b"b");
}

/// After a CR that is the last byte of a buffer, when the next read brings only the LF
/// that follows it and the input ends there, NCBI's `PeekChar` returns the second byte
/// of the buffer before (`line_reader`): a `>` there makes the reader take the end of
/// the input for an empty line that starts a record, and the next `GetNext` fails.
/// makeblastdb (probe cases `fs_p_buf_crlf_straddle_eof*`, `fs_p_buf_cr_then_lf_only`,
/// `fs_p_buf_long_line_cr_straddle*`, `fs_n_buf_crlf_straddle_eof_gt`).
#[test]
fn stale_peek_after_cr_lf_across_buffers() {
    let buffer = BUFFER_SIZE;
    // The second byte of the input is `a`: nothing happens.
    assert_eq!(
        lengths_and_error(&pad_lines(b">a\r\n", buffer + 1, b"\r\n", b"\r\n"), true),
        (vec![31707], None)
    );
    // The second byte of the input is `>`.
    let input = pad_lines(b">>a\r\n", buffer + 1, b"\r\n", b"\r\n");
    for protein in [true, false] {
        let read = outcome(&input, protein);
        assert_eq!(
            read.error.as_deref(),
            Some("Expected defline around line 531")
        );
        assert_eq!(read.added.len(), 1);
        assert_eq!(read.added[0].length, 31706);
        assert_eq!(read.added[0].title, b">a");
    }
    // CR line ends, and CR LF at the end.
    assert_eq!(
        lengths_and_error(&pad_lines(b">>a\r", buffer + 1, b"\r", b"\r\n"), true).1,
        Some("Expected defline around line 540".to_string())
    );
    // Two buffers: the byte is the second one of the second buffer, an `A`.
    assert_eq!(
        lengths_and_error(
            &pad_lines(b">>a\r\n", 2 * buffer + 1, b"\r\n", b"\r\n"),
            true
        ),
        (vec![63418], None)
    );
    // The same at the end of a line longer than a buffer (`x_LoadLong`).
    let mut long = b">>a\r\n".to_vec();
    long.extend(std::iter::repeat_n(b'M', 2 * buffer - 6));
    long.extend_from_slice(b"\r\n");
    assert_eq!(long.len(), 2 * buffer + 1);
    assert_eq!(lengths_and_error(&long, true), (vec![65530], None));
    let mut long = b">>a\r\n".to_vec();
    long.extend(std::iter::repeat_n(b'M', buffer + 1 - 5));
    long.push(b'>');
    long.extend(std::iter::repeat_n(b'M', buffer - 3));
    long.extend_from_slice(b"\r\n");
    assert_eq!(long.len(), 2 * buffer + 1);
    let read = outcome(&long, true);
    assert_eq!(
        read.warnings,
        [b"FASTA-Reader: Ignoring invalid residues at position(s): On line 2: 32765".to_vec()]
    );
    assert_eq!(
        read.error.as_deref(),
        Some("Expected defline around line 3")
    );
    // With a record after it the input does not end there.
    long.extend_from_slice(b">b\r\nGG\r\n");
    let read = outcome(&long, true);
    assert_eq!(read.error, None);
    assert_eq!(
        read.added
            .iter()
            .map(|bioseq| bioseq.length)
            .collect::<Vec<_>>(),
        [65529, 2]
    );
}

fn random_bases(count: usize, seed: u64) -> Vec<u8> {
    Random::xorshift(seed).picks(b"ACGT", count)
}

fn fasta_lines(sequence: &[u8], width: usize) -> Vec<u8> {
    let mut out = b">r\n".to_vec();
    for line in sequence.chunks(width) {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
    out
}

/// Long sequences: unambiguous bases are NCBI2na whatever their number (makeblastdb:
/// no ambiguity block for 1 Mb and 10 Mb of random bases, probe cases
/// `fs_n_random_*`), and one `N` makes the whole sequence NCBI4na.
#[test]
fn long_nucleotide_sequences() {
    let bases = random_bases(1_000_003, 0x9e37_79b9_7f4a_7c15);
    for input in [fasta_lines(&bases, 80), fasta_lines(&bases, bases.len())] {
        let bioseq = one(&input, false);
        assert_eq!(bioseq.length, 1_000_003);
        assert!(matches!(bioseq.seq_data, Some(SeqData::Ncbi2na(_))));
        assert_eq!(residues(&bioseq).as_bytes(), bases);
    }
    let mut one_n = bases.clone();
    one_n[500_000] = b'N';
    let bioseq = one(&fasta_lines(&one_n, 80), false);
    assert!(has_ambiguity_block(&bioseq));
    assert_eq!(residues(&bioseq).as_bytes(), one_n);
    // Runs of `N` between long unambiguous runs: `Pack` makes several literals, and
    // `s_FixBioseqDeltas` one NCBI4na sequence of them (probe cases `n_n_runs`, `fs_n_mix`).
    let mut runs = Vec::new();
    for run in [15, 16, 4095, 4096, 4097] {
        runs.extend_from_slice(&bases[..3000]);
        runs.extend(std::iter::repeat_n(b'N', run));
    }
    runs.extend_from_slice(&bases[..7]);
    let bioseq = one(&fasta_lines(&runs, 70), false);
    assert_eq!(bioseq.length, runs.len() as u64);
    assert!(has_ambiguity_block(&bioseq));
    assert_eq!(residues(&bioseq).as_bytes(), runs);
}

/// A record above 2,147,483,647 residues comes with its length and no sequence data
/// (makeblastdb, probe case `fs_n_gap_too_long`: "Sequences longer than 2,147,483,647
/// bases are not supported.  Offending sequence is lcl|1").
#[test]
fn record_above_the_length_limit() {
    for (input, protein) in [
        (&b">a\nA\n>?2147483647\n"[..], false),
        (&b">a\nM\n>?2147483647\n"[..], true),
        (&b">a\n>?4294967295\n>?4294967295\n"[..], false),
    ] {
        let bioseq = one(input, protein);
        assert!(bioseq.length > 0x7fff_ffff);
        assert_eq!(bioseq.seq_data, None);
        assert!(matches!(fate(&bioseq), Fate::Error(_)));
    }
    assert_eq!(one(b">a\nA\n>?2147483647\n", false).length, 2_147_483_648);
    // At the limit a record that is one gap is not built either way.
    let bioseq = one(b">a\n>?2147483647\n", false);
    assert_eq!(
        (bioseq.length, bioseq.seq_data),
        (2_147_483_647, Some(SeqData::Other))
    );
}

/// A record of 4,294,967,296 residues or more (gaps included) comes with NCBI's length, its
/// count modulo 2^32, and the data that NCBI builds of it (line RG DECISIONS K3-6, K3-8,
/// KC-11d): makeblastdb's checks test that length; nucleotide gaps stay delta pieces, of which
/// `s_FixBioseqDeltas` converts the first (sum of the pieces modulo 2^32) letters; a protein's
/// gap lines become runs of `X` cut to the length, or stay a delta (sum wrapped to 0), which
/// throws; a delta that starts with `Seq-loc null` stays without data. Only the letters kept
/// are made (here a few, where NCBI makes 4 GiB).
#[test]
fn record_past_32_bits() {
    let ncbi4na = |letters: &[u8]| Some(SeqData::Ncbi4na(pack::iupacna_to_ncbi4na(letters)));
    for (input, protein, length, seq_data, fix) in [
        // Length 0 (makeblastdb ignores it) and no letters of the pieces.
        (&b">a\nA\n>?4294967295\n"[..], false, 0, ncbi4na(b""), None),
        (
            b">a\nACGT\n>?4294967295\n>?4294967295\nAC\n",
            false,
            4,
            ncbi4na(b"ACGT"),
            None,
        ),
        // The first survey's mk1 (makeblastdb 2.17.0 stores `ACGTACGT`).
        (
            b">a\nACGTACGTAC\n>?4294967290\nACGT\n",
            false,
            8,
            ncbi4na(b"ACGTACGT"),
            None,
        ),
        // The gap's letters within the length are `N`.
        (
            b">a\nAC\n>?4294967295\n>?3\nACGT\n",
            false,
            8,
            ncbi4na(b"ACNNNNNN"),
            None,
        ),
        // A lone hyphen first: `Seq-loc null`, no data.
        (b">a\n-\n>?4294967295\n>?1\nA\n", false, 1, None, None),
        // Protein gaps that sum to 2^32 are kept (`m_TotalGapLength` is 0): a protein delta.
        (
            b">a\nM\n>?4294967295\n>?1\nK\n",
            true,
            2,
            None,
            Some(DeltaFix::ProteinDelta),
        ),
        // Other sums are runs of `X`, cut to the length.
        (
            b">a\nM\n>?4294967295\n>?2\nK\n",
            true,
            3,
            Some(SeqData::Ncbieaa(b"MXX".to_vec())),
            None,
        ),
    ] {
        let bioseq = one(input, protein);
        assert_eq!(
            (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
            (length, seq_data, fix),
            "{}",
            String::from_utf8_lossy(input)
        );
    }
    // NCBI's length 4,294,967,294 is above the limit: its error, as without the wrap.
    let bioseq = one(b">a\n>?4294967295\n>?4294967295\n", false);
    assert_eq!(
        (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
        (4_294_967_294, None, None)
    );
}

/// The NCBI4na bytes of a delta whose literals are of both codings (`pack_ncbi4na`: NCBI2na for a
/// run of `A`, `C`, `G`, `T`, `U` long enough to be a segment of its own, NCBI4na for runs with
/// other letters) and whose gaps put the literals at even and odd places (copied from the
/// reader's codes with and without a shift, `Ncbi4naBuilder::push_ncbi4na`): those of the table
/// for the letters, each gap as `N`.
#[test]
fn delta_literals_of_both_codings_are_the_table() {
    let mut random = Random::xorshift(0x2545_f491_4f6c_dd1d);
    let mut next = move || random.next();
    for round in 0..300 {
        let mut input = format!(">r{round}\n").into_bytes();
        let mut letters = Vec::new();
        let parts = 2 + next() % 5;
        for part in 0..parts {
            let length = 1 + (next() % 1500) as usize;
            let ambiguity = [0u64, 0, 2, 64][(next() % 4) as usize];
            let run: Vec<u8> = (0..length)
                .map(|_| {
                    let r = next();
                    if r % 128 < ambiguity {
                        b"NRYKMSWBDHV"[((r >> 8) % 11) as usize]
                    } else {
                        b"ACGTU"[((r >> 16) % 5) as usize]
                    }
                })
                .collect();
            for line in run.chunks(60) {
                input.extend_from_slice(line);
                input.push(b'\n');
            }
            letters.extend_from_slice(&run);
            if part + 1 < parts {
                let gap = 1 + next() % 300;
                input.extend_from_slice(format!(">?{gap}\n").as_bytes());
                letters.extend(std::iter::repeat_n(b'N', gap as usize));
            }
        }
        let bioseq = one(&input, false);
        assert_eq!(
            (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
            (
                letters.len() as u64,
                Some(SeqData::Ncbi4na(pack::iupacna_to_ncbi4na(&letters))),
                None
            ),
            "round {round}"
        );
    }
}

/// Past 2^32 residues (here past 64, `with_seq_pos_modulus`) the record keeps those since its
/// position last wrapped, and its gaps are at their wrapped positions (line RG DECISIONS
/// KC-11d): a nucleotide's pieces then repeat or skip residues and `s_FixBioseqDeltas` gives
/// the sum of them as the length; a protein's runs of `X` go where `AssembleSeq`'s appends put
/// them, and an append from past the residues is `std::out_of_range`.
#[test]
fn residues_past_32_bits() {
    let read = |input: &[u8], protein| {
        let mut source =
            FastaBioseqSource::with_parse_ids(input, protein, false).with_seq_pos_modulus(64);
        source.next_bioseq(&mut |_| ())
    };
    let ncbi4na = |letters: &[u8]| Some(SeqData::Ncbi4na(pack::iupacna_to_ncbi4na(letters)));
    let record = |parts: &[(&[u8], usize)]| {
        let mut input = b">a\n".to_vec();
        for &(part, count) in parts {
            if part.starts_with(b">?") {
                input.extend_from_slice(part);
            } else {
                input.extend(
                    part.repeat(count)
                        .chunks(10)
                        .flat_map(|line| [line, b"\n"].concat()),
                );
            }
            if part.starts_with(b">?") {
                input.push(b'\n');
            }
        }
        input
    };
    // 70 residues: the last 6.
    let bioseq = read(&record(&[(b"A", 60), (b"ACGTAC", 1), (b"GGGG", 1)]), false)
        .unwrap()
        .unwrap();
    assert_eq!(
        (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
        (
            6,
            Some(SeqData::Ncbi2na(pack::iupacna_to_ncbi2na(b"ACGGGG"))),
            None
        )
    );
    // Exactly 64: no residues (makeblastdb ignores the record).
    let bioseq = read(&record(&[(b"A", 64)]), false).unwrap().unwrap();
    assert_eq!((bioseq.length, bioseq.seq_data), (0, None));
    // A gap at 20, past the 12 residues kept, and one at 71 (7): the residues, the first gap,
    // the second, and residues 7..12 again; `Seq-inst.length` is 17, the data 22.
    let input = record(&[(b"A", 20), (b">?3", 1), (b"C", 51), (b">?2", 1), (b"G", 5)]);
    let bioseq = read(&input, false).unwrap().unwrap();
    assert_eq!(
        (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
        (
            17,
            ncbi4na(b"CCCCCCCGGGGGNNNNNGGGGG"),
            Some(DeltaFix::Length(22))
        )
    );
    // The protein of that shape: the residues, then both runs.
    let input = record(&[(b"M", 20), (b">?3", 1), (b"K", 51), (b">?2", 1), (b"W", 5)]);
    let bioseq = read(&input, true).unwrap().unwrap();
    assert_eq!(
        (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
        (
            17,
            Some(SeqData::Ncbieaa(b"KKKKKKKWWWWWXXXXX".to_vec())),
            None
        )
    );
    // Gaps at 20 and 30, both past the 6 residues kept: a nucleotide's pieces skip them, a
    // protein's second append starts past the residues.
    let shape = |letter: &'static [u8]| {
        record(&[
            (letter, 20),
            (b">?3", 1),
            (letter, 10),
            (b">?4", 1),
            (b"G", 40),
        ])
    };
    let bioseq = read(&shape(b"A"), false).unwrap().unwrap();
    assert_eq!(
        (bioseq.length, bioseq.seq_data, bioseq.delta_fix),
        (13, ncbi4na(b"GGGGGGNNNNNNN"), None)
    );
    let error = read(&shape(b"M"), true).unwrap_err();
    assert_eq!(error.kind, SourceErrorKind::Std);
    assert_eq!(
        error.message,
        b"basic_string::append: __pos (which is 20) > this->size() (which is 6)"
    );
    // A piece of 61 unambiguous bases packs into 0 bytes of NCBI2na (`(61 + 3) / 4` modulo
    // 2^6), on which NCBI crashes (makeblastdb 2.17.0 on ws, p11d/p3 b4n: SIGSEGV), whatever
    // the record's length (here 7 with its gap); 60 are read.
    let error = read(&record(&[(b"ACGT", 15), (b"A", 1), (b">?10", 1)]), false).unwrap_err();
    assert_eq!(error.kind, SourceErrorKind::Refused);
    assert_eq!(
        error.message,
        format!(
            "{} is not supported by LOSAT's makeblastdb",
            reader::pack_overflow_what()
        )
        .into_bytes()
    );
    let bioseq = read(&record(&[(b"ACGT", 15), (b">?10", 1)]), false)
        .unwrap()
        .unwrap();
    assert_eq!(bioseq.length, 6);
}

/// A reader that fails after its bytes.
struct FailingRead<'a>(&'a [u8]);

impl Read for FailingRead<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        if self.0.is_empty() {
            return Err(std::io::Error::other("the disk is gone"));
        }
        let count = buffer.len().min(self.0.len());
        buffer[..count].copy_from_slice(&self.0[..count]);
        self.0 = &self.0[count..];
        Ok(count)
    }
}

#[test]
fn read_error_ends_the_reading() {
    let mut source =
        FastaBioseqSource::with_parse_ids(FailingRead(b">a\nMKV\n>b\nGG\n"), true, false);
    let first = source.next_bioseq(&mut |_| ());
    assert_eq!(
        first,
        Err(SourceError {
            message: b"Read error: the disk is gone".to_vec(),
            kind: SourceErrorKind::Creation,
        })
    );
    assert_eq!(source.next_bioseq(&mut |_| ()), Ok(None));
}

/// The letters of a delta, and the error that makeblastdb reports as "BLAST ran out of
/// memory" (not an abort) where they cannot be allocated; of a sum of pieces past 2^32 the
/// letters modulo 2^32 are made.
#[test]
fn a_delta_that_cannot_be_allocated_is_an_error() {
    let delta = |gap: u64| SeqInst::Delta {
        length: 1 + gap,
        residues: {
            let mut codes = Ncbi4naBuilder::default();
            codes.push_letters(b"A");
            codes
        },
        pieces: vec![
            DeltaSeq::Literal(pack::Segment {
                coding: pack::Coding::Ncbi4na,
                start: 0,
                length: 1,
            }),
            DeltaSeq::Gap { length: gap },
        ],
    };
    assert_eq!(
        fix_bioseq_deltas(delta(2)).unwrap(),
        (3, Some(SeqData::Ncbi4na(vec![0x1f, 0xf0])), None)
    );
    // NCBI converts as many letters as the `TSeqPos` of the size of `seq8na`, the sum modulo 2^32,
    // and makes it the length; LOSAT makes only those letters.
    assert_eq!(
        fix_bioseq_deltas(delta((1 << 32) + 1)).unwrap(),
        (
            (1 << 32) + 2,
            Some(SeqData::Ncbi4na(vec![0x1f])),
            Some(DeltaFix::Length(2))
        )
    );
    let error = SourceError::out_of_memory();
    assert_eq!(error.kind, SourceErrorKind::OutOfMemory);
    assert_eq!(error.message, b"BLAST ran out of memory");
}

/// NCBIstdaa: the residue at position `i` has the code `i`
/// (c++/src/algo/blast/core/blast_encoding.c:115-118, `NCBISTDAA_TO_AMINOACID`).
const NCBISTDAA: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
/// BLASTNA: the base at position `i` has the code `i`
/// (c++/src/algo/blast/core/blast_encoding.c:89-106, `BLASTNA_TO_IUPACNA`).
const BLASTNA: &[u8; 16] = b"ACGTRYMKWSBDHVN-";

/// Compares FASTA files outside the repository with the databases that makeblastdb
/// (`-blastdb_version 4`, no `-parse_seqids`) built from them.
///
/// `LOSAT_FASTA_SOURCE_CHECK` names a list: one line for each input, with the
/// tab-separated columns name, `prot` or `nucl`, the FASTA file, the database (`-` when
/// makeblastdb wrote none) and a file for the transcript. The source reads each FASTA
/// file; every sequence that makeblastdb stores (`fate`) is compared with the sequence
/// of the same position in the database: the title (with `#` for the bytes outside
/// 0x20..0x7E), the length, the residues, and whether there is an ambiguity block. The
/// transcript gets the warnings, the ignored sequences and the error, for the
/// comparison with makeblastdb's messages (`db2_fs_check.py` of the task folder).
#[test]
#[ignore = "needs LOSAT_FASTA_SOURCE_CHECK (FASTA files and databases outside the repository)"]
fn fasta_files_match_their_makeblastdb_databases() {
    use std::io::Write;

    let list = std::env::var("LOSAT_FASTA_SOURCE_CHECK").expect("LOSAT_FASTA_SOURCE_CHECK");
    let text = std::fs::read_to_string(&list).expect("the list");
    let mut failed = Vec::new();
    for line in text.lines().filter(|line| !line.is_empty()) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(
            columns.len(),
            5,
            "name, prot|nucl, FASTA, database, transcript"
        );
        let (name, protein) = (columns[0], columns[1] == "prot");
        let started = std::time::Instant::now();
        let file = std::fs::File::open(columns[2]).unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut source = FastaBioseqSource::with_parse_ids(file, protein, false);
        let seqtype = if protein {
            SeqType::Protein
        } else {
            SeqType::Nucleotide
        };
        let db = (columns[3] != "-")
            .then(|| SeqDb::open(columns[3], seqtype).unwrap_or_else(|e| panic!("{name}: {e}")));
        let mut transcript = std::io::BufWriter::new(
            std::fs::File::create(columns[4]).unwrap_or_else(|e| panic!("{name}: {e}")),
        );
        let mut warnings: Vec<Vec<u8>> = Vec::new();
        let mut mismatches = Vec::new();
        let mut block = None;
        let mut block_end = 0u32;
        let (mut added, mut letters, mut with_ambiguity) = (0u32, 0u64, 0u32);
        let mut error = None;
        loop {
            let next = source.next_bioseq(&mut |line: &[u8]| warnings.push(line.to_vec()));
            for warning in warnings.drain(..) {
                transcript.write_all(b"warning\t").unwrap();
                transcript.write_all(&warning).unwrap();
                transcript.write_all(b"\n").unwrap();
            }
            let bioseq = match next {
                Ok(Some(bioseq)) => bioseq,
                Ok(None) => break,
                Err(source_error) => {
                    error = Some(String::from_utf8(source_error.message).unwrap());
                    break;
                }
            };
            match fate(&bioseq) {
                Fate::Stored => {}
                Fate::Ignored(id) => {
                    writeln!(transcript, "ignored\t{id}").unwrap();
                    continue;
                }
                Fate::Error(message) => {
                    error = Some(message);
                    break;
                }
            }
            let ordinal = added;
            added += 1;
            letters += bioseq.length;
            with_ambiguity += u32::from(has_ambiguity_block(&bioseq));
            let Some(db) = &db else {
                continue;
            };
            if ordinal >= db.num_seqs() {
                continue;
            }
            if ordinal >= block_end {
                let range = db.next_block(ordinal, 16 << 20).expect("a block");
                block_end = range.end_ordinal();
                block = Some(db.read_block(range).expect("read block"));
            }
            let block = block.as_ref().expect("a block");
            let i = (ordinal - block.first_ordinal()) as usize;
            let deflines = db.deflines(ordinal).expect("deflines");
            if deflines.len() != 1 || deflines[0].title != header_title(&bioseq.title) {
                mismatches.push(format!("sequence {ordinal}: title"));
            }
            let (stored, stored_ambiguity): (Vec<u8>, bool) = if protein {
                (
                    block
                        .protein(i)
                        .iter()
                        .map(|&code| NCBISTDAA[usize::from(code)])
                        .collect(),
                    false,
                )
            } else {
                let blastna = block.nucleotide_blastna(i).expect("bases");
                (
                    blastna[1..blastna.len() - 1]
                        .iter()
                        .map(|&code| BLASTNA[usize::from(code)])
                        .collect(),
                    !block.ambiguity_bytes(i).is_empty(),
                )
            };
            if stored.len() as u64 != bioseq.length {
                mismatches.push(format!(
                    "sequence {ordinal}: length {}, database {}",
                    bioseq.length,
                    stored.len()
                ));
            } else if residues(&bioseq).as_bytes() != stored {
                mismatches.push(format!("sequence {ordinal}: residues"));
            }
            if has_ambiguity_block(&bioseq) != stored_ambiguity {
                mismatches.push(format!(
                    "sequence {ordinal}: ambiguity block {}, database {stored_ambiguity}",
                    has_ambiguity_block(&bioseq)
                ));
            }
        }
        if error.is_none() && added == 0 {
            error = Some("No sequences added".to_string());
        }
        if let Some(error) = &error {
            writeln!(transcript, "error\t{error}").unwrap();
        }
        match &db {
            // makeblastdb leaves a database only when it ends without an error.
            Some(db) => {
                if db.num_seqs() != added {
                    mismatches.push(format!("{added} sequences, database {}", db.num_seqs()));
                }
                if db.total_length() != letters {
                    mismatches.push(format!("{letters} letters, database {}", db.total_length()));
                }
                if error.is_some() {
                    mismatches.push(format!("error {error:?} with a database"));
                }
            }
            None => {
                if error.is_none() {
                    mismatches.push("no error without a database".to_string());
                }
            }
        }
        for mismatch in mismatches.iter().take(20) {
            writeln!(transcript, "mismatch\t{mismatch}").unwrap();
        }
        writeln!(
            transcript,
            "summary\t{added} sequences\t{letters} letters\t{with_ambiguity} with ambiguity block\t{} mismatches\t{:.2} s",
            mismatches.len(),
            started.elapsed().as_secs_f64()
        )
        .unwrap();
        transcript.flush().unwrap();
        if !mismatches.is_empty() {
            failed.push(format!("{name}: {}", mismatches[0]));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// `s_FixBioseqDeltas` of a nucleotide sequence read into letters (the IUPACna residues of
/// `SeqInst::Delta`): each literal's letters converted through the table one at a time
/// (`Ncbi4naBuilder::push_letters_by_table`), each gap as `N`, the letters modulo 2^32. The
/// reference that `fix_bioseq_deltas` over the reader's NCBI4na codes is compared with
/// (`FastaBioseqSource::nucleotide_letters`); the form makeblastdb had before its reader
/// stored codes.
pub(super) fn fix_bioseq_deltas_of_letters(
    inst: SeqInst,
) -> Result<Fixed, std::collections::TryReserveError> {
    Ok(match inst {
        SeqInst::Virtual => (0, None, None),
        SeqInst::TooLong { length } => (length, None, None),
        SeqInst::Raw { length, seq_data } => (length, Some(seq_data), None),
        SeqInst::Delta {
            length,
            residues,
            pieces,
        } => {
            if pieces.first() == Some(&DeltaSeq::LocNull) {
                return Ok((length, None, None));
            }
            let size = pieces.iter().fold(0u64, |size, piece| {
                size + match piece {
                    DeltaSeq::LocNull => 1,
                    DeltaSeq::Gap { length } => *length,
                    DeltaSeq::Literal(segment) => u64::from(segment.length),
                }
            });
            let letters = (size % (1 << 32)) as usize;
            let mut seq4na = Ncbi4naBuilder::with_letters(letters)?;
            let mut room = letters;
            for piece in pieces {
                if room == 0 {
                    break;
                }
                room -= match piece {
                    DeltaSeq::LocNull => {
                        seq4na.push_run(0x0f, 1);
                        1
                    }
                    DeltaSeq::Gap { length } => {
                        let run = (length as usize).min(room);
                        seq4na.push_run(0x0f, run);
                        run
                    }
                    DeltaSeq::Literal(segment) => {
                        let start = segment.start as usize;
                        let run = (segment.length as usize).min(room);
                        seq4na.push_letters_by_table(&residues[start..start + run]);
                        run
                    }
                };
            }
            assert_eq!(seq4na.letters(), letters - room);
            let fix = (letters as u64 != length).then_some(DeltaFix::Length(letters as u64));
            (length, Some(SeqData::Ncbi4na(seq4na.into_bytes())), fix)
        }
    })
}

/// Every call of `next_bioseq` on `source` to the end of the input: the warnings it posted and
/// what it returned.
type Calls = Vec<(Vec<Vec<u8>>, Result<Option<Bioseq>, SourceError>)>;

fn calls<R: Read>(mut source: FastaBioseqSource<R>) -> Calls {
    let mut calls = Vec::new();
    loop {
        let mut warnings = Vec::new();
        let next = source.next_bioseq(&mut |line: &[u8]| warnings.push(line.to_vec()));
        let end = !matches!(next, Ok(Some(_)));
        calls.push((warnings, next));
        if end {
            return calls;
        }
    }
}

/// The positions counted modulo 2^32 (`None`) and modulo 16, 64, 256 and 4,096
/// (`with_seq_pos_modulus`).
const MODULI: [Option<u64>; 5] = [None, Some(16), Some(64), Some(256), Some(4096)];

/// The nucleotide source (residues as NCBI4na codes) against the same reader keeping the
/// letters with the fix from letters (`fix_bioseq_deltas_of_letters`) on `input`, with and
/// without `-parse_seqids` and with the positions counted modulo each of `moduli`: every
/// sequence, warning and error equal.
fn assert_same_as_letters(input: &[u8], moduli: &[Option<u64>]) {
    for parse_ids in [false, true] {
        for &modulus in moduli {
            let (codes, letters) = (
                FastaBioseqSource::with_parse_ids(input, false, parse_ids),
                FastaBioseqSource::nucleotide_letters(input, parse_ids),
            );
            let (codes, letters) = match modulus {
                Some(modulus) => (
                    codes.with_seq_pos_modulus(modulus),
                    letters.with_seq_pos_modulus(modulus),
                ),
                None => (codes, letters),
            };
            let (codes, letters) = (calls(codes), calls(letters));
            if codes != letters {
                let first = codes
                    .iter()
                    .zip(&letters)
                    .position(|(c, l)| c != l)
                    .unwrap_or(codes.len().min(letters.len()));
                panic!(
                    "parse_ids {parse_ids} modulus {modulus:?}, call {first}:\ncodes   {:?}\nletters {:?}\ninput {:?}",
                    codes.get(first),
                    letters.get(first),
                    String::from_utf8_lossy(&input[..input.len().min(2000)])
                );
            }
        }
    }
}

/// A random FASTA input for `assert_same_as_letters`: records of runs of residues (only `A`,
/// `C`, `G`, `T`; with `U` and `N`; every IUPAC letter; in either case or mixed; runs of `N` up
/// to 5,000), hyphens (at a line's start, middle and end, in runs, at the record's end), `>?`
/// lines (sizes, `unk`, 0, modifiers, `>?_`), comment lines, spaces, tabs and digits in lines,
/// now and then a byte of any value, empty records and records of gaps only; written in lines
/// of a width around the blocks' sizes (1, 2, 3, 10, 59-65, 4,095-4,097, or a record on one
/// line), with `\n` or `\r\n`.
fn random_fasta(next: &mut impl FnMut(u64) -> u64, records: usize) -> Vec<u8> {
    const WIDTHS: [usize; 15] = [1, 2, 3, 10, 59, 60, 61, 63, 64, 65, 4095, 4096, 4097, 0, 60];
    const IUPAC: &[u8] = b"ACGTUMRWSYKVHDBNacgtumrwsykvhdbn";
    let mut out = Vec::new();
    for record in 0..records {
        let eol: &[u8] = if next(4) == 0 { b"\r\n" } else { b"\n" };
        out.extend_from_slice(format!(">r{record} title {}", next(1000)).as_bytes());
        out.extend_from_slice(eol);
        let width = WIDTHS[next(WIDTHS.len() as u64) as usize];
        // The record's data as lines: runs of letters and hyphens are cut at `width` (0: one
        // line), other lines stand alone.
        let mut data: Vec<u8> = Vec::new();
        let flush = |data: &mut Vec<u8>, out: &mut Vec<u8>| {
            let width = if width == 0 { data.len().max(1) } else { width };
            for line in data.chunks(width) {
                out.extend_from_slice(line);
                out.extend_from_slice(eol);
            }
            data.clear();
        };
        let parts = next(12);
        for _ in 0..parts {
            match next(16) {
                0..=6 => {
                    let length = match next(4) {
                        0 => 1 + next(5) as usize,
                        1 => 1 + next(130) as usize,
                        2 => 1 + next(9000) as usize,
                        _ => [63, 64, 65, 4095, 4096, 4097][next(6) as usize],
                    };
                    let alphabet: &[u8] = match next(5) {
                        0 => b"ACGT",
                        1 => b"acgtACGTuUnN",
                        2 => IUPAC,
                        3 => b"N",
                        _ => b"acgt",
                    };
                    data.extend(
                        (0..length).map(|_| alphabet[next(alphabet.len() as u64) as usize]),
                    );
                }
                7 => {
                    let hyphens = 1 + next(3) as usize;
                    data.extend(std::iter::repeat_n(b'-', hyphens));
                }
                8 => {
                    // A hyphen alone at the start or the end of a line.
                    flush(&mut data, &mut out);
                    out.extend_from_slice(if next(2) == 0 { b"-ACG" } else { b"ACG-" });
                    out.extend_from_slice(eol);
                }
                9 => {
                    flush(&mut data, &mut out);
                    let line: &[u8] = match next(8) {
                        0 => b">?unk 7",
                        1 => b">?0",
                        2 => b">?5 [gap-type=short-arm]",
                        3 => b">?_12",
                        4 => b">? 1",
                        _ => b">?",
                    };
                    out.extend_from_slice(line);
                    if line == b">?" {
                        out.extend_from_slice(format!("{}", 1 + next(300)).as_bytes());
                    }
                    out.extend_from_slice(eol);
                }
                10 => {
                    flush(&mut data, &mut out);
                    out.extend_from_slice(b"; a comment");
                    out.extend_from_slice(eol);
                }
                11 => {
                    // Spaces, tabs and digits between residues, and a comment after them.
                    flush(&mut data, &mut out);
                    out.extend_from_slice(b"AC GT\tNN 12 acgu ;x");
                    out.extend_from_slice(eol);
                }
                12 => {
                    // A byte of any value among residues (after the record's first line, so
                    // that the check of that line passes).
                    flush(&mut data, &mut out);
                    out.extend_from_slice(b"ACGTACGTACGTACGTACGTAC");
                    out.push(next(256) as u8);
                    out.extend_from_slice(b"GT");
                    out.extend_from_slice(eol);
                }
                13 => {
                    let run = 1 + next(5000) as usize;
                    data.extend(std::iter::repeat_n(b'N', run));
                }
                _ => {
                    data.extend_from_slice(b"ACGTN");
                }
            }
        }
        flush(&mut data, &mut out);
    }
    out
}

/// makeblastdb's nucleotide reader, which keeps the residues as NCBI4na codes, gives the
/// sequences, warnings and errors of the reader that keeps letters with the fix from letters
/// (the form before it), on random inputs (`random_fasta`) and on the edge cases: every byte
/// value in a data line, a hyphen as a line's first or last byte, records past 2^32 residues
/// (`>?4294967295`), sizes at the length limit, empty records and gaps only.
#[test]
fn the_nucleotide_reader_is_the_reader_of_letters() {
    let mut random = Random::xorshift(0x5851_f42d_4c95_7f2d);
    let mut next = move |bound: u64| random.below(bound);
    for _ in 0..60 {
        let records = 1 + next(6) as usize;
        assert_same_as_letters(&random_fasta(&mut next, records), &MODULI);
    }
    let mut every_byte = b">a\nACGTACGTACGTACGTACGTACGTACGT\n".to_vec();
    for byte in 0..=u8::MAX {
        every_byte.extend_from_slice(b"ACGT");
        every_byte.push(byte);
        every_byte.extend_from_slice(b"TTGCA\n");
    }
    every_byte.extend_from_slice(b">b\nAC\n");
    for input in [
        &every_byte[..],
        b">a\n-\nACGT\n",
        b">a\n-\n ACGT\n",
        b">a\nACGT-\n>b\n--\n>c\n-\n>d\n",
        b">a\n>?10\n>b\n>?1\n>?1\n>c\n\n>d\nACGTN-\n",
        b">a\nacgtnACGTN\r\n>b\r\nRYKM\r\nSWBDHV\r\n",
        b"ACGT\n",
        b">a\n",
        b"",
    ] {
        assert_same_as_letters(input, &MODULI);
    }
    // Gaps that wrap NCBI's 32-bit positions, counted modulo 2^32 only (with a smaller modulus
    // they would leave deltas of up to 2^31 letters to make).
    for input in [
        &b">a\nA\n>?4294967295\n"[..],
        b">a\nACGT\n>?4294967295\n>?4294967295\nAC\n",
        b">a\nACGTACGTAC\n>?4294967290\nACGT\n",
        b">a\nAC\n>?4294967295\n>?3\nACGT\n",
        b">a\n-\n>?4294967295\n>?1\nA\n",
        b">a\nA\n>?2147483647\n>b\n>?2147483647\n>c\n>?4294967295\n>?4294967295\n",
    ] {
        assert_same_as_letters(input, &[None]);
    }
}

/// The reader's codes past its buffer of letters: a record on one line of every length around
/// whole buffers (each converted where it is, `Ncbi4naResidues::push_past_staging`) and lines
/// that fill the buffer to every count of letters left, with an `N` placed to make a delta.
#[test]
fn records_across_the_buffer_of_letters() {
    let bases = random_bases(3 * 4096 + 200, 0x1234_5678_9abc_def1);
    for length in [4095, 4096, 4097, 8191, 8192, 8193, 3 * 4096 + 1] {
        for width in [length, 61, 4096] {
            for n_at in [None, Some(0), Some(length / 2), Some(length - 1)] {
                let mut sequence = bases[..length].to_vec();
                if let Some(at) = n_at {
                    sequence[at] = b'N';
                }
                let mut input = fasta_lines(&sequence, width);
                input.extend_from_slice(b">s\nACGTN\n");
                assert_same_as_letters(&input, &MODULI);
            }
        }
    }
}
