//! ASN.1 archives (outfmt 11): the bodies of the tests in `outfmt11_<program>.rs`, and what the
//! two files of the titles' tests (`outfmt11_titles.rs`, `outfmt13_16_titles.rs`) share.
//!
//! A program's file keeps its `#[test]` functions and gives a body its [`Program`] (the names of
//! its files) and its table of [`Case`]s. NCBI's bytes are `tests/fixtures/outfmt11/<prefix><case>.out`
//! and `.err` (the freezing scripts are named in each file's header).

use std::path::{Path, PathBuf};
use std::process::Output;

use crate::support::formats::fasta_bytes;
use crate::support::temp::expected_losat_bytes;
use crate::support::{argument, crate_dir, fixture, losat, LosatCommand};

/// The files of one search program's tests (`tests/fasta/outfmt11/`, `tests/fixtures/outfmt11/`).
pub struct Program {
    /// The program: `blastx`.
    pub name: &'static str,
    /// The beginning of the names of NCBI's frozen files: `bx_` (none for `blastn`).
    pub frozen: &'static str,
    /// The plain query and subject files of the program's archives.
    pub query: &'static str,
    pub subject: &'static str,
    /// A query file that does not exist.
    pub missing_query: &'static str,
    /// The kind of the subjects' database in the message of a database that does not exist:
    /// `protein` or `nucleotide`.
    pub database_kind: &'static str,
    /// The plain file that is the query where the subject is the titled one and where `-db` names
    /// a database that does not exist. The tests of BLASTN, BLASTX and BLASTP name their subject
    /// file there (as they always did), those of TBLASTN and TBLASTX their query file.
    pub plain_query: &'static str,
}

/// A case: the frozen NCBI bytes of `name`, the run's environment and arguments, the exit status.
#[derive(Clone, Copy)]
pub struct Case {
    pub name: &'static str,
    pub env: &'static [(&'static str, &'static str)],
    /// Files by name in `tests/fasta/outfmt11`; `subject` may be a name that does not exist.
    pub query: &'static str,
    pub subject: &'static str,
    /// Arguments after `-query` and the subject (or `-db`).
    pub extra: &'static [&'static str],
    pub outfmt: &'static str,
    pub rc: i32,
    /// `-db tests/db_search/<name>` in place of `-subject`.
    pub db: Option<&'static str>,
}

impl Case {
    /// The fields that most cases leave as they are, for `..Case::PLAIN`.
    pub const PLAIN: Case = Case {
        name: "",
        env: &[],
        query: "",
        subject: "",
        extra: &[],
        outfmt: "11",
        rc: 0,
        db: None,
    };
}

/// A file of `tests/fasta/outfmt11/` as the runs name it (from `LOSAT/`).
pub fn input(name: &str) -> String {
    format!("tests/fasta/outfmt11/{name}")
}

/// NCBI's frozen file `<prefix><name>.<ext>` in LOSAT's words, and no bytes where it is not there.
pub fn frozen(program: &Program, name: &str, ext: &str) -> Vec<u8> {
    expected_losat_bytes(
        std::fs::read(fixture("outfmt11").join(format!("{}{name}.{ext}", program.frozen)))
            .unwrap_or_default(),
    )
}

/// One run of `losat <program>` from `LOSAT/` in a clean environment plus `env`.
pub fn run(program: &Program, env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    losat()
        .current_dir(crate_dir())
        .arg(program.name)
        .args(args)
        .threads(threads)
        .vars(env)
        .output()
        .expect("run losat")
}

/// What the panic of a stdout mismatch says: how many bytes differ, where the first difference is,
/// and about 100 bytes of both sides around it (control bytes escaped), so that a difference seen
/// only on one platform can be read from its log. Empty when the bytes are equal.
pub fn first_difference(got: &[u8], want: &[u8]) -> String {
    let offset = got
        .iter()
        .zip(want)
        .position(|(a, b)| a != b)
        .unwrap_or(got.len().min(want.len()));
    let differing =
        got.iter().zip(want).filter(|(a, b)| a != b).count() + got.len().abs_diff(want.len());
    let context = |bytes: &[u8]| {
        let from = offset.saturating_sub(50).min(bytes.len());
        let to = (offset + 50).min(bytes.len());
        String::from_utf8_lossy(&bytes[from..to])
            .escape_debug()
            .to_string()
    };
    format!(
        "{differing} bytes differ, first at offset {offset}\n  LOSAT (bytes {}..{}): {}\n  NCBI  (bytes {}..{}): {}",
        offset.saturating_sub(50).min(got.len()),
        (offset + 50).min(got.len()),
        context(got),
        offset.saturating_sub(50).min(want.len()),
        (offset + 50).min(want.len()),
        context(want),
    )
}

/// The run of `case` with its environment and `extra_env` at `threads`: the exit status, the
/// bytes of standard output and of standard error are NCBI's.
#[track_caller]
pub fn check(program: &Program, case: &Case, extra_env: &[(&str, &str)], threads: &str) {
    let mut env: Vec<(&str, &str)> = case.env.to_vec();
    env.extend_from_slice(extra_env);
    let query = input(case.query);
    let subject = input(case.subject);
    let db = case.db.map(|name| format!("tests/db_search/{name}"));
    let mut args = vec!["-query", &query];
    match &db {
        Some(db) => args.extend_from_slice(&["-db", db]),
        None => args.extend_from_slice(&["-subject", &subject]),
    }
    args.extend_from_slice(case.extra);
    args.extend_from_slice(&["-outfmt", case.outfmt]);
    let output = run(program, &env, &args, threads);
    let label = format!(
        "{} {} threads {threads} {extra_env:?}",
        program.name, case.name
    );
    assert_eq!(output.status.code(), Some(case.rc), "{label}: exit status");
    let want = frozen(program, case.name, "out");
    assert!(
        output.stdout == want,
        "{label}: stdout differs ({} bytes, NCBI wrote {}): {}",
        output.stdout.len(),
        want.len(),
        first_difference(&output.stdout, &want)
    );
    let want_err = frozen(program, case.name, "err");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&want_err),
        "{label}: stderr"
    );
    assert!(
        output.stderr == want_err,
        "{label}: stderr differs in bytes that are not UTF-8"
    );
}

/// Every case of `cases` at each of `threads` equals NCBI's archive.
#[track_caller]
pub fn archives_equal_ncbis(program: &Program, cases: &[Case], threads: &[&str]) {
    for case in cases {
        for &threads in threads {
            check(program, case, &[], threads);
        }
    }
}

/// The runs `(case, switch)` of the strict set write the archives their `=0` side writes: each is
/// compared with NCBI's bytes with the switch turned off, at 4 threads.
#[track_caller]
pub fn strict_set_does_not_change_the_archives(
    program: &Program,
    cases: &[Case],
    runs: &[(&str, &str)],
) {
    for &(name, switch) in runs {
        let case = cases
            .iter()
            .find(|case| case.name == name)
            .unwrap_or_else(|| panic!("{}: no case {name}", program.name));
        check(program, case, &[(switch, "0")], "4");
    }
}

/// `-out FILE` receives the bytes of the standard output: for `ARCHIVE_FORMAT` `` (the text
/// archive), `foo` (nothing is written, the file is still made) and `bin`, then for each of
/// `more`, `(format, the frozen case whose bytes it writes)`.
#[track_caller]
pub fn out_file_receives_the_archive(program: &Program, more: &[(&str, &str)]) {
    let dir = crate::support::scratch("outfmt11_out");
    let query = input(program.query);
    let subject = input(program.subject);
    let mut formats = vec![
        ("", frozen(program, "env_empty", "out")),
        ("foo", Vec::new()),
        ("bin", frozen(program, "env_bin_upper", "out")),
    ];
    for &(format, case) in more {
        formats.push((format, frozen(program, case, "out")));
    }
    for (format, want) in formats {
        let file = dir.join(format!("out_{format}.asn"));
        let _ = std::fs::remove_file(&file);
        let output = run(
            program,
            &[("ARCHIVE_FORMAT", format)],
            &[
                "-query",
                &query,
                "-subject",
                &subject,
                "-outfmt",
                "11",
                "-out",
                file.to_str().unwrap(),
            ],
            "1",
        );
        assert_eq!(output.status.code(), Some(0), "{} {format}", program.name);
        assert!(
            output.stdout.is_empty(),
            "{} {format}: nothing on standard output",
            program.name
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            want,
            "{}: -out file with ARCHIVE_FORMAT={format:?}",
            program.name
        );
    }
}

/// The bytes of the titles of [`TITLES`].
const UTF8: &[u8] = b"caf\xc3\xa9";
const DEL: &[u8] = b"ti\x7ftle";

/// The two titles of the tests of the archive that replaces bytes: `(bytes, name)`. `utf8` is
/// `café` (0xC3 0xA9), `del` has 0x7F.
pub const TITLES: [(&[u8], &str); 2] = [(UTF8, "utf8"), (DEL, "del")];

/// Each of `TITLES` as the title of the record `query_letters` (a file in `dir` named for it) and
/// of the record `subject_letters`, as the title of the query (beside `-subject` of the program's
/// plain subject) and of the subject (beside the program's `plain_query`): the run with
/// `-outfmt 11` ends with status 0 and its archive and standard error are NCBI's replacements of
/// the bytes. Each role named in `also_in_outfmt_8` is run with `-outfmt 8` after it: the same
/// title is plain text there, no report of a byte.
#[track_caller]
pub fn titled_queries_and_subjects(
    program: &Program,
    dir: &Path,
    query_letters: &str,
    subject_letters: &str,
    also_in_outfmt_8: &[&str],
) {
    let plain_query = argument(&crate_dir().join(input(program.plain_query)));
    let plain_subject = argument(&crate_dir().join(input(program.subject)));
    for (title, name) in TITLES {
        let title = [b"t ".as_slice(), title].concat();
        let titled_query = dir.join(format!("titled_query_{name}.fa"));
        let titled_subject = dir.join(format!("titled_subject_{name}.fa"));
        fasta_bytes(
            &titled_query,
            &[(title.as_slice(), query_letters.as_bytes())],
        );
        fasta_bytes(
            &titled_subject,
            &[(title.as_slice(), subject_letters.as_bytes())],
        );
        let titled_query = argument(&titled_query);
        let titled_subject = argument(&titled_subject);
        for (args, role) in [
            (
                ["-query", &titled_query, "-subject", &plain_subject],
                "query",
            ),
            (
                ["-query", &plain_query, "-subject", &titled_subject],
                "subject",
            ),
        ] {
            let label = format!("{} {name} {role}", program.name);
            let mut full = args.to_vec();
            full.extend_from_slice(&["-outfmt", "11"]);
            let output = run(program, &[], &full, "1");
            assert_eq!(output.status.code(), Some(0), "{label}");
            assert_replaced(name, &output, &label);
            if also_in_outfmt_8.contains(&role) {
                let mut plain = args.to_vec();
                plain.extend_from_slice(&["-outfmt", "8"]);
                plain_in_outfmt_8(program, &[], &plain, &format!("{label}: outfmt 8"), 0);
            }
        }
    }
}

/// The run of `program` with `args` (a title that the archives replace, `-outfmt 8`) ends with
/// status `status` and reports no byte: the title is plain text in that format.
#[track_caller]
pub fn plain_in_outfmt_8(
    program: &Program,
    env: &[(&str, &str)],
    args: &[&str],
    label: &str,
    status: i32,
) {
    let output = run(program, env, args, "1");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(status), "{label}: {stderr}");
    assert!(!stderr.contains("Bad char"), "{label}: {stderr}");
}

/// A `-db` name with a byte that the stream replaces names a database that does not exist: the
/// error archive and the error line of any missing database.
#[track_caller]
pub fn missing_database_names(program: &Program) {
    let query = argument(&crate_dir().join(input(program.plain_query)));
    for database in ["caf\u{e9}", "d\u{7f}b"] {
        let output = run(
            program,
            &[],
            &["-query", &query, "-db", database, "-outfmt", "11"],
            "1",
        );
        assert_missing_database(&output, &format!("{} {database}", program.name));
    }
}

/// A title with `café` (`utf8`: the bytes 0xC3 0xA9) or with DEL (`del`: 0x7F) in a text archive
/// is written as NCBI writes it (line RG item K4b; the other outfmt 11 tests call this): the
/// archive holds `#` for each byte and standard error one `Error: (803.7)` / `Bad char` report
/// for each byte, with the string. NCBI's bytes are frozen in `tests/archive_replaced/`.
#[track_caller]
pub fn assert_replaced(kind: &str, output: &Output, label: &str) {
    let (written, bytes): (&str, &[&str]) = if kind == "utf8" {
        ("caf##", &["0xC3", "0xA9"])
    } else {
        ("ti#tle", &["0x7F"])
    };
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stdout.contains(written),
        "{label}: no `{written}` in the archive"
    );
    assert_eq!(
        stderr.matches("Bad char [").count(),
        bytes.len(),
        "{label}: reports: {stderr}"
    );
    for byte in bytes {
        assert!(
            stderr.contains(&format!("Bad char [{byte}] in string at line ")),
            "{label}: {stderr}"
        );
    }
    assert!(
        stderr.contains("Error: (803.7) ["),
        "{label}: no report: {stderr}"
    );
    assert!(
        !stderr.contains("cannot write as NCBI does") && !stderr.contains("visible ASCII"),
        "{label}: refused: {stderr}"
    );
}

/// A `-db` name with a byte that the stream replaces names a database that does not exist: the
/// error archive and the error line of any missing database (status 2), not a refusal of the name.
#[track_caller]
pub fn assert_missing_database(output: &Output, label: &str) {
    assert_eq!(output.status.code(), Some(2), "{label}");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.starts_with("LOSAT database error: No alias or index file found for"),
        "{label}: {stderr}"
    );
    assert!(
        output.stdout.starts_with(b"Blast4-archive ::= {"),
        "{label}: standard output"
    );
    assert!(!stderr.contains("-db name"), "{label}: {stderr}");
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[track_caller]
pub fn missing_database_gives_an_error_archive(program: &Program) {
    let query = input(program.query);
    let output = run(
        program,
        &[],
        &[
            "-query",
            &query,
            "-db",
            "tests/fasta/outfmt11/no_such_db",
            "-outfmt",
            "11",
        ],
        "1",
    );
    let name = program.name;
    assert_eq!(output.status.code(), Some(2), "{name}");
    let stderr = String::from_utf8(output.stderr).unwrap();
    let line = stderr.trim_end();
    assert!(
        line.starts_with(&format!(
            "LOSAT database error: No alias or index file found for {} database [",
            program.database_kind
        )),
        "{name}: {line}"
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let head = "Blast4-archive ::= {\n  request {\n    body get-request-info {\n      request-id \"Error\"\n    }\n  },\n  results {\n  },\n  messages {\n    {\n      code 2,\n      message \"";
    assert!(text.starts_with(head), "{name}: {text}");
    let rest = &text[head.len()..];
    let end = rest
        .find("\"\n    }\n  }\n}\n")
        .expect("end of the message");
    assert_eq!(rest[..end].replace('\n', ""), line, "{name}");
    assert_eq!(&rest[end..], "\"\n    }\n  }\n}\n", "{name}");
    // Every line of the message but the first starts with a space (the wrap goes before the blank).
    assert!(
        rest[..end]
            .lines()
            .skip(1)
            .all(|line| line.starts_with(' ')),
        "{name}: {line}"
    );
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. With a
/// missing `-query` the run ends with rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, and
/// with the error archive of `noquery_sub` for ` 11 `.
#[track_caller]
pub fn outfmt_spec_gets_no_error_archive(program: &Program) {
    for threads in ["1", "4", "8", "16"] {
        for (outfmt, written) in [("11 qseqid", false), (" 11 qseqid", false), (" 11 ", true)] {
            let label = format!("{} {outfmt:?} threads {threads}", program.name);
            let output = run(
                program,
                &[],
                &[
                    "-query",
                    &input(program.missing_query),
                    "-subject",
                    &input(program.subject),
                    "-outfmt",
                    outfmt,
                ],
                threads,
            );
            assert_eq!(output.status.code(), Some(1), "{label}");
            if written {
                assert_eq!(
                    output.stdout,
                    frozen(program, "noquery_sub", "out"),
                    "{label}"
                );
            } else {
                assert!(
                    output.stdout.is_empty(),
                    "{label}: {} bytes",
                    output.stdout.len()
                );
            }
            assert_eq!(
                output.stderr,
                frozen(program, "noquery_sub", "err"),
                "{label}"
            );
        }
    }
}

// ---------------------------------------------------------------------------------------------
// What the two files of the titles' tests share
// ---------------------------------------------------------------------------------------------

/// The five programs: the kind of their queries and of their subjects.
pub const PROGRAMS: [(&str, &str, &str); 5] = [
    ("blastn", "nuc", "nuc"),
    ("blastp", "prot", "prot"),
    ("blastx", "nuc", "prot"),
    ("tblastn", "prot", "nuc"),
    ("tblastx", "nuc", "nuc"),
];

/// A file of `tests/fixtures/fasta_input/`.
pub fn fasta_input(name: &str) -> PathBuf {
    fixture("fasta_input").join(name)
}

/// The extension of the files of `kind` (`prot` or `nuc`).
pub fn extension(kind: &str) -> &'static str {
    if kind == "prot" {
        "faa"
    } else {
        "fa"
    }
}

/// `<name>.<kind>.<extension>` of `tests/fixtures/fasta_input/`.
pub fn file(name: &str, kind: &str) -> PathBuf {
    fasta_input(&format!("{name}.{kind}.{}", extension(kind)))
}

/// The subject file of the titles' tests for subjects of `subject_kind`.
pub fn base_subject(subject_kind: &str) -> PathBuf {
    fasta_input(&format!(
        "base.s.{subject_kind}.{}",
        extension(subject_kind)
    ))
}

/// `count` proteins of `length` residues (without X or a stop) from a fixed linear congruential
/// generator started at `seed`, so that each hits only itself.
pub fn random_proteins(seed: u64, count: usize, length: usize) -> Vec<String> {
    const RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = seed;
    (0..count)
        .map(|_| {
            (0..length)
                .map(|_| {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407);
                    RESIDUES[(state >> 33) as usize % RESIDUES.len()] as char
                })
                .collect()
        })
        .collect()
}

/// One codon of each residue of `protein`. (Not the table of `support::formats::back_translate`:
/// the files of the titles' tests were frozen with these codons.)
pub fn back_translate(protein: &str) -> String {
    protein
        .chars()
        .map(|residue| match residue {
            'A' => "GCT",
            'C' => "TGT",
            'D' => "GAT",
            'E' => "GAA",
            'F' => "TTT",
            'G' => "GGT",
            'H' => "CAT",
            'I' => "ATT",
            'K' => "AAA",
            'L' => "CTG",
            'M' => "ATG",
            'N' => "AAT",
            'P' => "CCG",
            'Q' => "CAG",
            'R' => "CGT",
            'S' => "TCT",
            'T' => "ACC",
            'V' => "GTT",
            'W' => "TGG",
            'Y' => "TAT",
            _ => unreachable!("a residue of `random_proteins`"),
        })
        .collect()
}
