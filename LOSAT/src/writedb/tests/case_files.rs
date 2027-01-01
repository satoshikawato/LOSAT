//! Reads the recorded makeblastdb runs of `LOSAT/tests/unit/makeblastdb_cases/*.tsv`. The form of
//! the lines is in `utils/case_file_tests.rs`; the fields of a case follow in the order of its
//! struct: here, and for `fasta.tsv` in `fasta_source/tests.rs`.

use crate::utils::case_file_tests::CaseFile;

impl CaseFile {
    /// A file of the output directory: its name, then `bytes`, or `digest`: size and FNV-1a.
    fn file(&mut self, key: &str) -> (String, Expected) {
        let name = self.text(key);
        if self.value("digest").is_none() {
            return (name, Expected::Bytes(self.bytes("bytes")));
        }
        let text = self.text("digest");
        let digest = text.split_once(" 0x").and_then(|(size, hash)| {
            let hash = u64::from_str_radix(hash, 16).ok()?;
            Some(Expected::Digest(size.parse().ok()?, hash))
        });
        let digest = digest.unwrap_or_else(|| self.fail(self.at - 1, "a bad digest"));
        (name, digest)
    }
}

/// A file of the output directory.
pub(super) enum Expected {
    Bytes(Vec<u8>),
    /// Size and FNV-1a digest.
    Digest(usize, u64),
}

/// One run of `makeblastdb -blastdb_version 4` (`app.tsv`).
pub(super) struct AppCase {
    pub name: String,
    pub protein: bool,
    /// The FASTA file.
    pub input: Vec<u8>,
    /// `-max_file_sz`, when given.
    pub max_file_sz: Option<String>,
    /// `-title`.
    pub title: String,
    /// The exit status.
    pub status: i32,
    /// The date stored in the database; empty when none was written.
    pub date: String,
    pub stdout: Vec<u8>,
    pub stderr: Vec<u8>,
    /// The files, as (name after the base name, bytes).
    pub files: Vec<(String, Vec<u8>)>,
}

pub(super) fn app_cases() -> Vec<AppCase> {
    let text = include_str!("../../../tests/unit/makeblastdb_cases/app.tsv");
    CaseFile::new("app.tsv", text).cases(|file, name| AppCase {
        name,
        protein: file.parsed("protein"),
        input: file.bytes("input"),
        max_file_sz: file.optional("max_file_sz", CaseFile::text),
        title: file.text("title"),
        status: file.parsed("status"),
        date: file.text("date"),
        stdout: file.bytes("stdout"),
        stderr: file.bytes("stderr"),
        files: file.list("file", |file, key| (file.text(key), file.bytes("bytes"))),
    })
}

/// One run of makeblastdb on an input of its own (`fix.tsv`).
pub(super) struct FixCase {
    pub name: String,
    /// The FASTA text of `<D>/in.fa`.
    pub input: Vec<u8>,
    /// The standard input.
    pub stdin: Vec<u8>,
    /// Whether the directory `<D>/mapdir` is made.
    pub mapdir: bool,
    /// Every word after `makeblastdb`.
    pub words: Vec<String>,
    pub status: i32,
    pub stdout: Vec<u8>,
    pub stderr: Vec<u8>,
    /// The date stored in the database (empty when none was written).
    pub date: String,
    /// The files of `<D>` but the inputs, sorted by name (exit status 0 only).
    pub files: Vec<(String, Expected)>,
}

pub(super) fn fix_cases() -> Vec<FixCase> {
    let text = include_str!("../../../tests/unit/makeblastdb_cases/fix.tsv");
    CaseFile::new("fix.tsv", text).cases(|file, name| FixCase {
        name,
        input: file.bytes("input"),
        stdin: file.bytes("stdin"),
        mapdir: file.parsed("mapdir"),
        words: file.list("word", CaseFile::text),
        status: file.parsed("status"),
        stdout: file.bytes("stdout"),
        stderr: file.bytes("stderr"),
        date: file.text("date"),
        files: file.list("file", CaseFile::file),
    })
}

/// One run of makeblastdb on an input of its own (`parse.tsv`).
pub(super) struct ParseCase {
    pub name: String,
    /// The FASTA text of `<D>/in.fa`.
    pub input: Vec<u8>,
    /// The text of `<D>/in.taxmap`, when the case has one.
    pub taxmap: Option<Vec<u8>>,
    /// The words after `-in <D>/in.fa`.
    pub words: Vec<String>,
    pub status: i32,
    pub stdout: Vec<u8>,
    pub stderr: Vec<u8>,
    /// The date stored in the database.
    pub date: String,
    /// The files of `<D>` but the inputs, sorted by name.
    pub files: Vec<(String, Expected)>,
}

pub(super) fn parse_cases() -> Vec<ParseCase> {
    let text = include_str!("../../../tests/unit/makeblastdb_cases/parse.tsv");
    CaseFile::new("parse.tsv", text).cases(|file, name| ParseCase {
        name,
        input: file.bytes("input"),
        taxmap: file.optional("taxmap", CaseFile::bytes),
        words: file.list("word", CaseFile::text),
        status: file.parsed("status"),
        stdout: file.bytes("stdout"),
        stderr: file.bytes("stderr"),
        date: file.text("date"),
        files: file.list("file", CaseFile::file),
    })
}

/// One run of makeblastdb.
pub(super) struct V5Run {
    pub words: Vec<String>,
    pub status: i32,
    pub stdout: Vec<u8>,
    pub stderr: Vec<u8>,
}

/// One case: its runs in one output directory, then what the directory holds (`v5.tsv`).
pub(super) struct V5Case {
    pub name: String,
    /// The line `run` opens each.
    pub runs: Vec<V5Run>,
    /// The date stored in the database; empty when none was written.
    pub date: String,
    /// The `-logfile` file `<D>/mk.log`, when one was written.
    pub log: Option<Vec<u8>>,
    /// The files of `<D>` but `mk.log`, sorted by name.
    pub files: Vec<(String, Expected)>,
}

pub(super) fn v5_cases() -> Vec<V5Case> {
    let text = include_str!("../../../tests/unit/makeblastdb_cases/v5.tsv");
    CaseFile::new("v5.tsv", text).cases(|file, name| {
        let mut runs = Vec::new();
        while file.line("run") {
            runs.push(V5Run {
                words: file.list("word", CaseFile::text),
                status: file.parsed("status"),
                stdout: file.bytes("stdout"),
                stderr: file.bytes("stderr"),
            });
        }
        V5Case {
            name,
            runs,
            date: file.text("date"),
            log: file.optional("log", CaseFile::bytes),
            files: file.list("file", CaseFile::file),
        }
    })
}
