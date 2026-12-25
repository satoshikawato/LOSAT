//! The tables of the database search path (`tests/seqdb/expected/search_path/*.tsv`: what NCBI's
//! blastp and blastdbcmd 2.17.0 did with the name given to `-db`) and the check of one row against
//! what LOSAT's reader does with it. The shared layer's tests of the search path
//! (`seqdb/tests.rs`) and the program side's test of the relative directories, which reads the
//! working directory, `LOSAT/` (`dispatch/core_tests/seqdb.rs`), both use them, read by both
//! through `#[path]`: one copy, outside the source directory of either crate once the shared
//! layer and the programs are two crates. The tables lie in the fixture tree of the module that
//! reads this file (`super::fixture_dir`), which each crate names from its own manifest directory.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use std::path::Path;

use crate::seqdb::{db_argument_name, SearchPath, SeqDb, SeqDbError, SeqType};

/// A field of the tables: backslash escapes, `\s` for a space at either end
/// and `\e` for an empty field.
#[cfg(unix)]
fn unescape(field: &str) -> String {
    let mut out = String::with_capacity(field.len());
    let mut chars = field.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('r') => out.push('\r'),
            Some('s') => out.push(' '),
            Some('e') => {}
            Some(other) => out.push(other),
            None => out.push('\\'),
        }
    }
    out
}

/// The rows of `expected/search_path/NAME` (`header`: the first line names the
/// columns and is left out).
#[cfg(unix)]
pub(super) fn search_path_table(name: &str, header: bool) -> Vec<Vec<String>> {
    let path = super::fixture_dir().join("expected/search_path").join(name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{name}: {e}"));
    text.split('\n')
        .skip(usize::from(header))
        .filter(|line| !line.is_empty())
        .map(|line| line.split('\t').map(unescape).collect())
        .collect()
}

/// The search path of a table row: `<unset>` and `<none>` stand for a
/// variable that is not set and a registry without the entry.
#[cfg(unix)]
pub(super) fn row_search_path(cwd: &Path, blastdb: &str, registry: &str) -> SearchPath {
    SearchPath::new(
        cwd,
        (blastdb != "<unset>").then(|| std::ffi::OsStr::new(blastdb)),
        (registry != "<none>").then_some(registry.as_bytes()),
    )
}

/// Compares what LOSAT does with one row with what NCBI did.
/// `row`: NCBI's outcome, title, sequences, volumes, error, exit status.
#[cfg(unix)]
pub(super) fn check_search_path_row(
    id: &str,
    name: &str,
    search: &SearchPath,
    row: &[String],
    losat: &str,
    place: &dyn Fn(&str) -> String,
) {
    let (ncbi, title, sequences, volumes, error, status) =
        (&row[0], &row[1], &row[2], &row[3], &row[4], &row[5]);
    // The tables hold the value of blastp's `-db`, which the program trims. A
    // search program reads the first header of each volume where NCBI makes its formatter,
    // after the check of the XInclude formats (`blastinput::database::FormatterReads`).
    let name = db_argument_name(name);
    let opened = SeqDb::open_in(name.as_bytes(), SeqType::Protein, search)
        .and_then(|db| db.has_parsed_seqids().map(|parsed| (db, parsed)));
    // A database with parsed Seq-ids, which the search programs read (line DBID); NCBI's
    // outcome is that of its formatters (an `other` row).
    if losat == "parsed" {
        let (_, parsed) = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        assert!(parsed, "{id}: parsed Seq-ids");
        return;
    }
    let opened = opened.map(|(db, parsed)| {
        assert!(!parsed, "{id}: parsed Seq-ids");
        db
    });

    // A volume without its sequence file: NCBI's search fails when it reads
    // the first sequence, with the search stage's own text and exit status.
    if let Some(text) = losat.strip_prefix("search:") {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        let read = db.read_sequence(0).expect_err("the first read fails");
        assert_eq!(read.ncbi_search_message(), Some(text), "{id}: {read:?}");
        assert_eq!(*error, format!("BLAST engine error: {text}"), "{id}");
        assert_eq!(status, "3", "{id}: exit status of an engine error");
        return;
    }
    // A volume without its header file: NCBI opens the file at the first read of
    // a header, which a search makes after its search (`SeqDb::open_in`); the
    // error is the reader's.
    if losat == "header" {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        db.read_sequence(0)
            .unwrap_or_else(|e| panic!("{id}: the sequence file: {e:?}"));
        let read = db.deflines(0).expect_err("the first header read fails");
        assert_eq!(
            read.ncbi_message(),
            Some(place(error).into_bytes()),
            "{id}: {read:?}"
        );
        assert_eq!(status, "2", "{id}: exit status of a database error");
        return;
    }
    // A cut index inside the first 4 KiB page that NCBI opens with 0 sequences (`blastp` then
    // reports `BLAST engine error: Database memory map file error`, exit 3).
    if losat == "zero_oids" {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        assert_eq!(db.num_seqs(), 0, "{id}: expected 0 sequences");
        return;
    }
    // Databases LOSAT refuses on purpose, whatever NCBI does with them.
    if let Some((kind, text)) = losat.split_once(':') {
        let error = match opened {
            Ok(_) => panic!("{id}: opened, expected {losat}"),
            Err(error) => error,
        };
        let matches = match (kind, &error) {
            ("unsupported", SeqDbError::Unsupported { message, .. })
            | ("ncbi_crashes", SeqDbError::NcbiCrashes { message, .. })
            | ("format", SeqDbError::Format { message, .. }) => message.contains(text),
            _ => false,
        };
        assert!(matches, "{id}: expected {losat}, got {error:?}");
        assert_eq!(error.ncbi_message(), None, "{id}: a refusal of LOSAT");
        return;
    }

    match ncbi.as_str() {
        "ok" => {
            let db = opened.unwrap_or_else(|e| panic!("{id}: NCBI opens it, LOSAT: {e:?}"));
            assert_eq!(String::from_utf8_lossy(db.title()), *title, "{id}: title");
            // blastdbcmd -info prints `GetNumSeqs`: the walk of NSEQ (line RG, D1a).
            assert_eq!(
                db.printed_num_seqs().to_string(),
                *sequences,
                "{id}: sequences"
            );
            let listed = SeqDb::info_volumes(name.as_bytes(), SeqType::Protein, search).unwrap();
            let expected: Vec<Vec<u8>> = volumes
                .split(" | ")
                .map(|v| place(v).into_bytes())
                .collect();
            assert_eq!(listed, expected, "{id}: volumes");
        }
        "error" => {
            assert_eq!(status, "2", "{id}: exit status of a database error");
            let error_text = match opened {
                Ok(_) => panic!("{id}: LOSAT opens it, NCBI: {error}"),
                Err(e) => e
                    .ncbi_message()
                    .unwrap_or_else(|| panic!("{id}: not an NCBI error: {e:?}")),
            };
            assert_eq!(error_text, place(error).into_bytes(), "{id}: error text");
        }
        other => panic!("{id}: outcome {other} needs a `losat` column"),
    }
}
