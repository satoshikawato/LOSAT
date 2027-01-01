//! Reads the recorded makeblastdb runs of `LOSAT/tests/unit/makeblastdb_cases/*.tsv`.
//!
//! A line is `<key><TAB><value>`, one field; a line that starts with `#` is a comment. `case` opens
//! a case, and its fields follow in the order of its struct: here, and for `fasta.tsv` in
//! `fasta_source/tests.rs`. A list is one line for each element. A value has printable ASCII as it
//! is and `\n`, `\t`, `\r`, `\\` and `\xNN` for the other bytes; a blank at the end is `\x20`, so
//! that no line ends in one. `empty<TAB><key>` is an empty value, `none<TAB><key>` no value: `None`,
//! or a list without an element. A line that is not the next field stops the test with the file and
//! the line number.

use std::str::FromStr;

/// The lines of one file, read from the first to the last.
pub(in crate::writedb) struct CaseFile {
    file: &'static str,
    /// (number, text) of the lines but the comments; the last one is the empty end of the file.
    lines: Vec<(usize, &'static str)>,
    at: usize,
    names: Vec<String>,
}

impl CaseFile {
    pub(in crate::writedb) fn new(file: &'static str, text: &'static str) -> Self {
        assert!(text.ends_with('\n'), "{file}: no newline at the end");
        let lines = (1..).zip(text.split('\n'));
        Self {
            file,
            lines: lines.filter(|(_, line)| !line.starts_with('#')).collect(),
            at: 0,
            names: Vec::new(),
        }
    }

    /// Every case of the file: `read` takes the fields after the line `case`, whose value it gets.
    pub(in crate::writedb) fn cases<T>(mut self, read: fn(&mut Self, String) -> T) -> Vec<T> {
        let mut cases = Vec::new();
        while self.at + 1 < self.lines.len() {
            let name = self.text("case");
            if self.names.contains(&name) {
                self.fail(self.at - 1, "a name given twice");
            }
            self.names.push(name.clone());
            cases.push(read(&mut self, name));
        }
        cases
    }

    fn fail(&self, at: usize, what: &str) -> ! {
        let (number, line) = self.lines[at];
        let start: String = line.chars().take(80).collect();
        panic!("{}:{number}: {what}: {start:?}", self.file)
    }

    /// Whether the next line is `line`, which is then read.
    fn line(&mut self, line: &str) -> bool {
        let found = self.lines[self.at].1 == line;
        self.at += usize::from(found);
        found
    }

    fn none(&mut self, key: &str) -> bool {
        self.line(&format!("none\t{key}"))
    }

    /// The value of the next line when that is a line of `key`; `empty<TAB><key>` has the value "".
    fn value(&self, key: &str) -> Option<&'static str> {
        match self.lines[self.at].1.split_once('\t')? {
            ("empty", of) if of == key => Some(""),
            (of, value) if of == key && !value.is_empty() => Some(value),
            _ => None,
        }
    }

    pub(in crate::writedb) fn bytes(&mut self, key: &str) -> Vec<u8> {
        let Some(value) = self.value(key) else {
            self.fail(self.at, &format!("`{key}` expected"));
        };
        let Some(bytes) = unescaped(value.as_bytes()) else {
            self.fail(self.at, "a bad escape or byte");
        };
        self.at += 1;
        bytes
    }

    pub(in crate::writedb) fn text(&mut self, key: &str) -> String {
        let text = String::from_utf8(self.bytes(key));
        text.unwrap_or_else(|_| self.fail(self.at - 1, "not UTF-8"))
    }

    /// A number, `true` or `false`.
    pub(in crate::writedb) fn parsed<T: FromStr>(&mut self, key: &str) -> T {
        let value = self.text(key).parse();
        value.unwrap_or_else(|_| self.fail(self.at - 1, "a bad value"))
    }

    pub(in crate::writedb) fn optional<T>(
        &mut self,
        key: &str,
        read: fn(&mut Self, &str) -> T,
    ) -> Option<T> {
        (!self.none(key)).then(|| read(self, key))
    }

    /// A list whose elements start with a line of `key`.
    pub(in crate::writedb) fn list<T>(
        &mut self,
        key: &str,
        read: fn(&mut Self, &str) -> T,
    ) -> Vec<T> {
        let mut list = Vec::new();
        if !self.none(key) {
            list.push(read(self, key));
            while self.value(key).is_some() {
                list.push(read(self, key));
            }
        }
        list
    }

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

/// The bytes of a value; `None` for an unknown escape or a byte that has to be escaped.
fn unescaped(mut rest: &[u8]) -> Option<Vec<u8>> {
    let mut bytes = Vec::with_capacity(rest.len());
    while let [first, tail @ ..] = rest {
        let (byte, tail) = match (first, tail) {
            (b'\\', [b'n', tail @ ..]) => (b'\n', tail),
            (b'\\', [b't', tail @ ..]) => (b'\t', tail),
            (b'\\', [b'r', tail @ ..]) => (b'\r', tail),
            (b'\\', [b'\\', tail @ ..]) => (b'\\', tail),
            (b'\\', [b'x', high, low, tail @ ..]) => {
                let digit = |&byte: &u8| char::from(byte).to_digit(16);
                let byte = u8::try_from(digit(high)? * 16 + digit(low)?).ok()?;
                (byte, tail)
            }
            (b' '..=b'[' | b']'..=b'~', tail) => (*first, tail),
            _ => return None,
        };
        bytes.push(byte);
        rest = tail;
    }
    Some(bytes)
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
