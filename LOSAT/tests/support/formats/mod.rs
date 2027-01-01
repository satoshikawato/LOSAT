//! What the files share that test the output formats: a run without a `.ncbirc`, queries on standard
//! input, FASTA files with titles in any bytes, the sequences of their small searches, and the
//! comparison with a frozen NCBI run. The bodies of the tests that the programs' files
//! `outfmt<N>_<program>.rs` repeat are in `archive` (outfmt 11), `xml` (5) and `xml2_json` (16 and
//! 15): a program's file keeps its `#[test]` functions and gives a body its files and texts.

use std::borrow::Cow;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

use super::temp::TempPath;
use super::{losat_with_home, reports::in_losat_words};

pub mod archive;
pub mod xml;
pub mod xml2_json;

/// The thread counts of a comparison with frozen NCBI bytes, which are the same at every one.
pub const THREADS: [&str; 4] = ["1", "4", "8", "16"];

/// A title of punctuation alone, on which NCBI BLAST+ 2.17.0 crashes and which LOSAT refuses.
pub const PUNCTUATION: &[u8] = b", ,";

/// The protein that the files' queries and subjects are made of (the nucleotide ones are its
/// back-translation).
pub const PROTEIN: &str = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";

/// A protein that has no hit with [`PROTEIN`].
pub const OTHER_PROTEIN: &str = "WQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNM";

/// A nucleotide sequence that the files' queries do not hit.
pub const OTHER_NUCLEOTIDE: &str = "TCATGCTATCTATGGCACAAATGGACATTATTTTTGGAAGGTCGTTAGTGTCCGAGGGTCTCATAGATCCAGTTTAACGCCTTGGATTGATCATGCTATCTATGGCACAAATGGACATTATTTT";

/// `losat args...` in `dir` with an empty home and `variables`: the command, and the home, which
/// has to live until the run has ended.
pub fn command_in(dir: &Path, args: &[&str], variables: &[(&str, &str)]) -> (Command, TempPath) {
    let (mut command, home) = losat_with_home("losat_formats", dir, args);
    command.envs(variables.iter().copied());
    (command, home)
}

/// What the run of [`command_in`] gave.
pub fn run_in(dir: &Path, args: &[&str], variables: &[(&str, &str)]) -> Output {
    let (mut command, _home) = command_in(dir, args, variables);
    command.output().expect("run losat")
}

/// [`run_in`] with `input` on standard input, a pipe that ends after it.
pub fn run_with_stdin(dir: &Path, args: &[&str], input: &[u8]) -> Output {
    let (mut command, _home) = command_in(dir, args, &[]);
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run losat");
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().expect("wait for losat")
}

/// Writes `records` (title, letters), each with its letters on one line. Titles are bytes: some
/// tests write ones that are not UTF-8.
pub fn fasta_bytes(path: &Path, records: &[(&[u8], &[u8])]) {
    let mut text = Vec::new();
    for (title, letters) in records {
        text.extend([b">", *title, b"\n", *letters, b"\n"].concat());
    }
    std::fs::write(path, text).expect("write FASTA");
}

/// The frozen NCBI file `path` in LOSAT's words, and no bytes when it is not there: a run that
/// wrote nothing on standard error has no `.err` file.
pub fn frozen_or_empty(path: &Path) -> Vec<u8> {
    if path.exists() {
        in_losat_words(path)
    } else {
        Vec::new()
    }
}

/// `output` has the exit status `rc` and the bytes of `<stem>.out` and `<stem>.err` in `dir`, what
/// NCBI BLAST+ 2.17.0 wrote, in LOSAT's words.
#[track_caller]
pub fn equals_frozen(output: &Output, dir: &Path, stem: &str, rc: i32, case: &str) {
    let text = |bytes: &[u8]| -> String { String::from_utf8_lossy(bytes).into_owned() };
    let (out, err) = (
        in_losat_words(&dir.join(format!("{stem}.out"))),
        frozen_or_empty(&dir.join(format!("{stem}.err"))),
    );
    assert_eq!(
        output.status.code(),
        Some(rc),
        "{case}: {}",
        text(&output.stderr)
    );
    assert_eq!(text(&output.stdout), text(&out), "{case}: stdout");
    assert!(
        output.stdout == out,
        "{case}: stdout differs in bytes that are not UTF-8"
    );
    assert_eq!(text(&output.stderr), text(&err), "{case}: stderr");
}

/// The run was refused for a title of [`PUNCTUATION`] (`what`: "a query title" or "a subject
/// title") by LOSAT's `program` (`BLASTP`), after it had written `written`.
#[track_caller]
pub fn refused_for_punctuation(
    output: &Output,
    program: &str,
    what: &str,
    written: &[u8],
    case: &str,
) {
    let stderr: Cow<str> = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{case} {what}: {stderr}");
    assert!(
        output.stdout == written,
        "{case} {what}: wrote {} bytes, not the {} before the report",
        output.stdout.len(),
        written.len()
    );
    assert!(
        stderr.contains(&format!(
            "{what} with punctuation that NCBI BLAST+ 2.17.0 crashes on when it makes the definition line is not supported by LOSAT's {program}"
        )),
        "{case}: {stderr}"
    );
}

/// The codons of the tests' translated sequences: `protein` as the nucleotides that code for it.
pub fn back_translate(protein: &str) -> String {
    protein.chars().map(codon).collect()
}

fn codon(letter: char) -> &'static str {
    match letter {
        'A' => "GCT",
        'C' => "TGC",
        'D' => "GAT",
        'E' => "GAA",
        'F' => "TTC",
        'G' => "GGT",
        'H' => "CAC",
        'I' => "ATC",
        'K' => "AAA",
        'L' => "CTG",
        'M' => "ATG",
        'N' => "AAC",
        'P' => "CCT",
        'Q' => "CAG",
        'R' => "CGT",
        'S' => "TCT",
        'T' => "ACC",
        'V' => "GTG",
        'W' => "TGG",
        'Y' => "TAC",
        other => panic!("no codon for {other}"),
    }
}

/// Repeats of a short sequence, at least 10,003 letters: BLASTX's query batch of 10,002 bases is
/// closed by this query alone.
pub fn batch_of_its_own() -> String {
    "ACGTTGCAAGCTTGCA".repeat(10_003_usize.div_ceil(16))
}
