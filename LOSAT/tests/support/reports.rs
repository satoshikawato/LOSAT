//! What the files share that compare whole runs of the search programs with frozen ones: NCBI's
//! bytes in LOSAT's words, both standard streams as one, queries on a pipe that a run closes, and
//! a test of the same binary as a child process.

use std::ffi::OsStr;
use std::io::{Read, Write};
use std::path::Path;
use std::process::{Command, Output, Stdio};

use super::{clean, temp::expected_losat_bytes};

#[path = "../short_btd_support/mod.rs"]
pub mod short_btd;

/// The frozen NCBI file `path` in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
#[track_caller]
pub fn in_losat_words(path: &Path) -> Vec<u8> {
    expected_losat_bytes(
        std::fs::read(path).unwrap_or_else(|error| panic!("{}: {error}", path.display())),
    )
}

/// The exit status of `command` and the bytes of its standard output and standard error in one
/// pipe (as `2>&1 | cat`).
pub fn merged_on_pipe(mut command: Command) -> (Option<i32>, Vec<u8>) {
    let (mut reader, writer) = std::io::pipe().unwrap();
    command
        .stdout(Stdio::from(writer.try_clone().unwrap()))
        .stderr(Stdio::from(writer));
    let mut child = command.spawn().expect("run losat");
    // The parent's ends of the pipe go with the command.
    drop(command);
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes).unwrap();
    (child.wait().unwrap().code(), bytes)
}

/// The exit status of `command` and the bytes of its standard output and standard error in the one
/// new file `path` (as `> path 2>&1`).
pub fn merged_in_file(command: &mut Command, path: &Path) -> (Option<i32>, Vec<u8>) {
    let file = std::fs::File::create(path).unwrap();
    let status = command
        .stdout(Stdio::from(file.try_clone().unwrap()))
        .stderr(Stdio::from(file))
        .status()
        .expect("run losat");
    (status.code(), std::fs::read(path).unwrap())
}

/// NCBI's stop of the run where a lookup reads a database without an accession table (LOSAT's
/// words).
pub const NO_ACCESSION_STOP: &[u8] = b"LOSAT database error: DB contains no accession info.\n";

/// NCBI BLAST+ 2.17.0's post of the title `w1 fam\xE9one` of `tc_v5` (`program`'s prefix; in
/// LOSAT's words where they differ).
pub fn w1_title_post(program: &str) -> Vec<u8> {
    let mut post = format!("Error: (803.7) [{program}] Blast-def-line-set.E.title\n").into_bytes();
    post.extend_from_slice(b"Bad char [0xE9] in string at byte 18\nw1 fam\xe9one\n");
    post
}

/// NCBI BLAST+ 2.17.0's posts of the titles `f00 fam\xE9` to `f05 fam\xE9` of `tc_fam5`'s family
/// A, as a batch's Seq-aligns read them in `program`.
pub fn fam5_title_posts(program: &str) -> Vec<u8> {
    let mut posts = Vec::new();
    for oid in 0..6 {
        let post = format!("Error: (803.7) [{program}] Blast-def-line-set.E.title\n");
        posts.extend_from_slice(post.as_bytes());
        posts.extend_from_slice(b"Bad char [0xE9] in string at byte 16\n");
        posts.extend_from_slice(format!("f{oid:02} fam").as_bytes());
        posts.extend_from_slice(b"\xe9\n");
    }
    posts
}

/// The letters of made nucleotide queries ([`many_records`]).
pub const NUCLEOTIDES: &str = "ACGT";
/// The letters of made protein queries ([`many_records`]).
pub const RESIDUES: &str = "ACDEFGHIKLMNPQRSTVWY";

/// 4 MiB of records of `letters`, 960 letters each: more than a pipe holds (64 KiB on Linux by
/// default, 1 MiB at most for a process without privileges).
pub fn many_records(letters: &str) -> String {
    let line = format!("{}\n", letters.repeat(80 / letters.len()));
    let mut records = String::new();
    let mut ordinal = 0;
    while records.len() < 4 << 20 {
        ordinal += 1;
        records.push_str(&format!(">q{ordinal}\n{}", line.repeat(12)));
    }
    records
}

/// The run of `command` with `records` written to its standard input, a pipe: its output, and the
/// number of bytes that the pipe's writer wrote before the run closed it.
pub fn run_on_pipe(command: &mut Command, records: &str) -> (Output, usize) {
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run losat");
    let mut input = child.stdin.take().expect("the queries' pipe");
    let bytes = records.as_bytes().to_vec();
    let writer = std::thread::spawn(move || {
        let mut written = 0;
        for chunk in bytes.chunks(4096) {
            if input.write_all(chunk).is_err() {
                break;
            }
            written += chunk.len();
        }
        written
    });
    let output = child.wait_with_output().expect("wait for losat");
    let written = writer.join().expect("the queries' writer");
    (output, written)
}

/// The SAM document `document` without the CL tag of its `@PG` line (the program's path and
/// arguments): the bytes from the `\tCL:` after `\n@PG\tID:0\tVN:` up to the line's `\tPN:` tag
/// (the rule of `freeze_b3.py` `without_sam_cl`).
pub fn without_sam_cl(document: &[u8]) -> Vec<u8> {
    let find = |needle: &[u8], from: usize| {
        document
            .get(from..)?
            .windows(needle.len())
            .position(|window| window == needle)
            .map(|at| at + from)
    };
    let Some(pg) = find(b"\n@PG\tID:0\tVN:", 0) else {
        return document.to_vec();
    };
    let line_end = find(b"\n", pg + 1).unwrap_or(document.len());
    let Some(cl) = find(b"\tCL:", pg + 1).filter(|&at| at < line_end) else {
        return document.to_vec();
    };
    let Some(pn) = find(b"\tPN:", cl).filter(|&at| at < line_end) else {
        return document.to_vec();
    };
    [&document[..cl], &document[pn..]].concat()
}

/// The test `name` (`<file>::<function>`) of this test binary alone, as a child process in `dir`:
/// a library call that reads its environment or the current directory gets its own there, without
/// the caller's variables ([`clean`]).
pub fn this_test(name: impl AsRef<OsStr>, dir: &Path) -> Command {
    let mut command = Command::new(std::env::current_exe().unwrap());
    clean(&mut command);
    command
        .arg(name)
        .args(["--exact", "--nocapture", "--test-threads", "1"])
        .current_dir(dir);
    command
}
