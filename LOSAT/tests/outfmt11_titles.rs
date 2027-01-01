//! Consistency checks of outfmt 11 (the BLAST archive) with a title that NCBI's serial stream
//! replaces bytes of (`café`: `#` for each byte in the archive and a `Bad char` report on
//! standard error per byte, as NCBI BLAST+ 2.17.0 writes it; line NP, series SM, DECISIONS 24
//! and 25, whose refusal of such a title is gone, line RG item K4b).
//!
//! NCBI's bytes of the plain command-line runs are frozen elsewhere: the `arch_title*` rows of
//! `tests/fasta_input_fixtures.py` (`-subject`, BLASTN, BLASTP, TBLASTN, TBLASTX), `db.archtitle.*`
//! of `tests/db_search_manifest/` (`-db`, all five programs), `tests/fixtures/strategy/cases.tsv`
//! (the search strategy) and `tests/archive_replaced_bytes.rs`. This file keeps what those do not
//! run, each as the same bytes (standard output, standard error and exit status) as the plain
//! command-line run of the same arguments:
//!
//! - BLASTX `-subject` (no frozen row has it): the archive of each batch that NCBI completes holds
//!   the title as `caf##` with its two `Bad char` reports, the batch that stops the run (a reader
//!   error, a last batch without letters, `Empty CBlastQueryVector` with `BATCH_SIZE=0`) writes
//!   neither, with `-num_threads` 1 and 4 alike;
//! - BLASTN's experimental reading and report paths (`LOSAT_X_QSTREAM=0`, `LOSAT_X_RPTSTREAM=0`)
//!   and BLASTP's block search (`LOSAT_X_BPQBLOCK`) give the plain run's bytes;
//! - the library API's `-subject` searches with a batch size (`examples/library_command_line`,
//!   which reads the whole query before it searches and ends a failure with status 1) give the
//!   command line's bytes where the command line meets no reader error;
//! - `-db` without its header file, whose batch with hits NCBI fails (DECISIONS 25; the message
//!   holds the absolute path, so no frozen row has it): a title in the batch that fails, or after
//!   it, is never written and changes no byte of the run, and a title in the first batch is written.
//!
//! The query files (`tests/fixtures/fasta_input/`): `batch_title_late` (record 5 has `café` in its
//! title, record 6 a data line that NCBI's reader refuses), `batch_title_first` (`café` on record
//! 1), `batch_title_lastempty` (records 5 to 7 without letters, record 7 with `café`),
//! `batch_late_bad` and `batch_clean`; the subject file `batch_title.s` has `café` on its second
//! record. A nucleotide record has 180 letters and a protein record 60: `BATCH_SIZE=100` (50)
//! makes a batch of each record, 200 (100) of two.

use std::path::{Path, PathBuf};
use std::process::Command;

use crate::library_examples::example_binary;
pub use crate::support::formats::archive::{assert_missing_database, assert_replaced};
use crate::support::formats::archive::{
    back_translate, base_subject, file, random_proteins, PROGRAMS,
};
use crate::support::reports::merged_in_file;
use crate::support::{clean, losat, scratch, write_fasta};
use crate::support::{LosatCommand, Run};

/// The batch sizes of one record a batch and of two (`each`, `two`).
fn sizes(kind: &str) -> (&'static str, &'static str) {
    if kind == "prot" {
        ("50", "100")
    } else {
        ("100", "200")
    }
}

fn run(program: &str, query: &Path, subject: &Path, env: &[(&str, &str)], threads: &str) -> Run {
    losat()
        .arg(program)
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(["-outfmt", "11", "-num_threads", threads])
        .vars(env)
        .run()
}

/// The standard output, standard error and exit status of two runs are the same.
fn same(what: &str, left: &Run, right: &Run) {
    assert_eq!(left.code, right.code, "{what}: status");
    assert!(
        left.stdout == right.stdout,
        "{what}: standard output ({} and {} bytes)",
        left.stdout.len(),
        right.stdout.len()
    );
    assert_eq!(left.stderr, right.stderr, "{what}: standard error");
}

/// How many times the archive of `run` holds the title `café` (`caf##`) and how many `Bad char`
/// reports the run made (two for each written title, one for each byte of `é`).
fn titles(run: &Run) -> (usize, usize) {
    (
        String::from_utf8_lossy(&run.stdout)
            .matches("caf##")
            .count(),
        run.stderr.matches("Bad char [").count(),
    )
}

/// The batch sizes and files of a run: `(case, query file, subject file, env)`.
type Case<'a> = (&'a str, PathBuf, PathBuf, Vec<(&'a str, &'a str)>);

/// The runs of one program that put the title of `batch_title_*` or of `batch_title.s` in a batch
/// that NCBI completes (`written`) or does not, with NCBI's exit status (the frozen rows of
/// `tests/fasta_input_fixtures/` have them): `(case, status, titles written)`.
const BLASTX_EXPECTED: [(&str, i32, usize); 11] = [
    ("late two", 1, 0),
    ("late each", 1, 1),
    ("late default", 1, 0),
    ("first two", 1, 1),
    ("first default", 1, 0),
    ("first zero", 3, 0),
    ("lastempty each", 3, 0),
    ("lastempty default", 0, 1),
    ("subject after error", 1, 0),
    ("subject clean", 0, 1),
    ("subject zero", 3, 0),
];

fn cases<'a>(
    query_kind: &str,
    subject_kind: &str,
    subject: &Path,
    each: &'a str,
    two: &'a str,
) -> Vec<Case<'a>> {
    let bad_subject = file("batch_title.s", subject_kind);
    let subject = subject.to_path_buf();
    let q = |name: &str| file(name, query_kind);
    vec![
        (
            "late two",
            q("batch_title_late"),
            subject.clone(),
            vec![("BATCH_SIZE", two)],
        ),
        (
            "late each",
            q("batch_title_late"),
            subject.clone(),
            vec![("BATCH_SIZE", each)],
        ),
        (
            "late default",
            q("batch_title_late"),
            subject.clone(),
            vec![],
        ),
        (
            "first two",
            q("batch_title_first"),
            subject.clone(),
            vec![("BATCH_SIZE", two)],
        ),
        (
            "first default",
            q("batch_title_first"),
            subject.clone(),
            vec![],
        ),
        (
            "first zero",
            q("batch_title_first"),
            subject.clone(),
            vec![("BATCH_SIZE", "0")],
        ),
        (
            "lastempty each",
            q("batch_title_lastempty"),
            subject.clone(),
            vec![("BATCH_SIZE", each)],
        ),
        (
            "lastempty default",
            q("batch_title_lastempty"),
            subject,
            vec![],
        ),
        (
            "subject after error",
            q("batch_late_bad"),
            bad_subject.clone(),
            vec![],
        ),
        (
            "subject clean",
            q("batch_clean"),
            bad_subject.clone(),
            vec![],
        ),
        (
            "subject zero",
            q("batch_clean"),
            bad_subject,
            vec![("BATCH_SIZE", "0")],
        ),
    ]
}

#[test]
fn blastx_subject_writes_the_titles_of_the_batches_that_ncbi_completes() {
    let (_, query_kind, subject_kind) = PROGRAMS[2];
    let (each, two) = sizes(query_kind);
    let subject = base_subject(subject_kind);
    let cases = cases(query_kind, subject_kind, &subject, each, two);
    assert_eq!(cases.len(), BLASTX_EXPECTED.len());
    for ((name, query, subject, env), (expected, status, written)) in
        cases.iter().zip(BLASTX_EXPECTED)
    {
        assert_eq!(*name, expected);
        let what = |threads: &str| format!("blastx {name} threads {threads}");
        let one = run("blastx", query, subject, env, "1");
        assert_eq!(one.code, Some(status), "{}: {}", what("1"), one.stderr);
        assert_eq!(titles(&one), (written, 2 * written), "{}", what("1"));
        assert!(
            !one.stderr.contains("cannot write as NCBI does"),
            "{}: {}",
            what("1"),
            one.stderr
        );
        same(&what("4"), &one, &run("blastx", query, subject, env, "4"));
    }
}

/// The experimental reading and report paths of BLASTN write the plain run's bytes (the title of
/// record 5 is written after four other batches, whether the reading keeps the records or reads
/// them again batch by batch, and whether the reports are written batch by batch or after the
/// loop), and so does BLASTP's block search (`LOSAT_X_BPQBLOCK`, here a block of each batch,
/// which writes each block's archive before it searches the next).
#[test]
fn experimental_paths_write_the_plain_runs_bytes() {
    let (program, query_kind, subject_kind) = PROGRAMS[0];
    let (each, two) = sizes(query_kind);
    let subject = base_subject(subject_kind);
    for threads in ["1", "4"] {
        for (name, query, subject, env) in cases(query_kind, subject_kind, &subject, each, two) {
            let plain = run(program, &query, &subject, &env, threads);
            for switch in ["LOSAT_X_QSTREAM", "LOSAT_X_RPTSTREAM"] {
                let mut with = env.clone();
                with.push((switch, "0"));
                same(
                    &format!("{program} {name} {switch}=0 threads {threads}"),
                    &plain,
                    &run(program, &query, &subject, &with, threads),
                );
            }
        }
    }
    let (program, query_kind, subject_kind) = PROGRAMS[1];
    let (each, _) = sizes(query_kind);
    let subject = base_subject(subject_kind);
    let query = file("batch_title.s", query_kind);
    for threads in ["1", "4"] {
        let plain = run(program, &query, &subject, &[("BATCH_SIZE", each)], threads);
        let blocks = run(
            program,
            &query,
            &subject,
            &[("BATCH_SIZE", each), ("LOSAT_X_BPQBLOCK", "60")],
            threads,
        );
        assert_eq!(titles(&plain).0, 1, "blastp blocks: the title is written");
        same(&format!("blastp blocks threads {threads}"), &plain, &blocks);
    }
}

/// The library API (`examples/library_command_line`, the command line's arguments through
/// `losat::api::run`; a failure ends with status 1) reads the whole query before it searches, so
/// its batches meet no reader error; where the command line meets none either, the two give the
/// same bytes (and a failing command line a failing library run).
#[test]
fn the_library_writes_the_command_lines_bytes() {
    let example = example_binary("library_command_line");
    let library = |program: &str, query: &Path, subject: &Path, env: &[(&str, &str)]| -> Run {
        let mut command = Command::new(&example);
        clean(&mut command);
        command
            .arg(program)
            .arg("-query")
            .arg(query)
            .arg("-subject")
            .arg(subject);
        command.args(["-outfmt", "11", "-num_threads", "1"]);
        command.vars(env).run()
    };
    // The cases whose command line meets no reader error.
    const NO_READER_ERROR: [&str; 5] = [
        "lastempty each",
        "lastempty default",
        "subject clean",
        "subject zero",
        "second batch",
    ];
    for (program, query_kind, subject_kind) in PROGRAMS {
        let (each, two) = sizes(query_kind);
        let subject = base_subject(subject_kind);
        let mut cases = cases(query_kind, subject_kind, &subject, each, two);
        // The second batch's title (`batch_title.s` read as the query, one record a batch).
        cases.push((
            "second batch",
            file("batch_title.s", query_kind),
            subject.clone(),
            vec![("BATCH_SIZE", each)],
        ));
        for (name, query, subject, env) in cases {
            if !NO_READER_ERROR.contains(&name) {
                continue;
            }
            let what = format!("library {program} {name}");
            let line = run(program, &query, &subject, &env, "1");
            let api = library(program, &query, &subject, &env);
            assert_eq!(
                api.code,
                Some(if line.code == Some(0) { 0 } else { 1 }),
                "{what}: status ({:?} on the command line), stderr {}",
                line.code,
                api.stderr
            );
            assert!(
                api.stdout == line.stdout,
                "{what}: standard output ({} and {} bytes)",
                api.stdout.len(),
                line.stdout.len()
            );
            assert_eq!(api.stderr, line.stderr, "{what}: standard error");
        }
    }
}

/// The version 4 database `name` of the sequences `sequences` (`s0`, `s1`, ...) made by
/// `LOSAT makeblastdb` in `dir`, without its header file (`.phr` or `.nhr`).
fn database_without_headers(dir: &Path, name: &str, dbtype: &str, sequences: &[String]) -> PathBuf {
    let fasta = dir.join(format!("{name}.fa"));
    let ids = ["s0", "s1", "s2"];
    let records: Vec<(String, &String)> = sequences
        .iter()
        .enumerate()
        .map(|(index, sequence)| (format!("{} subject {index}", ids[index]), sequence))
        .collect();
    write_fasta(fasta.clone(), &records, usize::MAX);
    let db = dir.join(name);
    losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(&fasta)
        .args(["-dbtype", dbtype, "-blastdb_version", "4", "-out"])
        .arg(&db)
        .ok();
    let headers = dir.join(format!("{name}.{}hr", &dbtype[..1]));
    std::fs::remove_file(&headers).expect("remove the header file");
    db
}

/// `-db` without its header file (line NP, series SM, DECISIONS 25): NCBI reads a definition
/// line first where it makes the Seq-aligns of a batch with hits, and fails that batch (`BLAST
/// Database error: Error: File (<path>) not found.`, status 2; the path is absolute, so no row of
/// `tests/db_search_manifest/` freezes it) after the archives of the batches before. The query
/// files hold two records of X (protein) or N (nucleotide) only, which have no valid context (NCBI
/// does not search their batch, reads no definition line for it and writes its archive), then two
/// records that hit the database, the first with a hyphen (the reader's warning, read with its
/// batch); `BATCH_SIZE` 60 (180) makes a batch of the first two and one of each record after. A
/// title with a byte that the archive replaces, in the batch that fails or in the batch after it,
/// is never written: the run's bytes are those of the run without that title (no `#` and no `Bad
/// char` post; the first batch's archive comes before the warning in a stream that both go to).
/// One in the first batch is written, with its `Bad char` reports. The command line (`-num_threads` 1 and 4, apart and merged) and the library API
/// (`examples/library_command_line`, whose formats and diagnostics are separate streams of the
/// caller).
#[test]
fn a_title_in_the_batch_that_a_missing_header_file_fails_is_not_written() {
    let dir = scratch("outfmt11_titles_nohdr");
    let proteins = random_proteins(20_261_108, 2, 150);
    let nucleotides: Vec<String> = proteins
        .iter()
        .map(|protein| back_translate(protein))
        .collect();
    let protein_db = database_without_headers(&dir, "sp", "prot", &proteins);
    let nucleotide_db = database_without_headers(&dir, "sn", "nucl", &nucleotides);
    // The query files of each kind: `café` on no record, on u1 (the first batch) or on q3 (the
    // batch that fails).
    let query = |kind: &str, bad: &str| -> PathBuf {
        let (letter, length, hits) = if kind == "prot" {
            ('X', 30, &proteins)
        } else {
            ('N', 90, &nucleotides)
        };
        let title = |id: &str| {
            if id == bad {
                "query café".to_string()
            } else {
                "query".to_string()
            }
        };
        let unsearched: String = std::iter::repeat_n(letter, length).collect();
        // A hyphen in the middle of q3: the reader warns and ignores it.
        let (head, tail) = hits[0].split_at(hits[0].len() / 2);
        let hyphened = format!("{head}-{tail}");
        write_fasta(
            dir.join(format!("q.{kind}.{bad}.fa")),
            &[
                (format!("u1 {}", title("u1")), unsearched.clone()),
                (format!("u2 {}", title("u2")), unsearched),
                (format!("q3 {}", title("q3")), hyphened),
                (format!("q4 {}", title("q4")), hits[1].clone()),
            ],
            usize::MAX,
        )
    };
    let example = example_binary("library_command_line");
    for (program, query_kind, subject_kind) in PROGRAMS {
        let db = if subject_kind == "prot" {
            &protein_db
        } else {
            &nucleotide_db
        };
        let batch_size = if query_kind == "prot" { "60" } else { "180" };
        for arm in ["1", "4", "library"] {
            let what = |case: &str| format!("{program} {case} ({arm})");
            let command = |bad: &str| -> Command {
                let mut command = if arm == "library" {
                    let mut command = Command::new(&example);
                    clean(&mut command);
                    command
                } else {
                    losat()
                };
                command
                    .arg(program)
                    .arg("-query")
                    .arg(query(query_kind, bad))
                    .arg("-db")
                    .arg(db)
                    .args(["-outfmt", "11", "-num_threads"])
                    .arg(if arm == "library" { "1" } else { arm })
                    .env("BATCH_SIZE", batch_size);
                command
            };
            let search = |bad: &str| -> Run { command(bad).run() };
            // Standard output and standard error into one file, as `2>&1` writes them.
            let merged = |bad: &str| -> Vec<u8> {
                let path = dir.join(format!("merged.{program}.{arm}.{bad}"));
                let (code, bytes) = merged_in_file(&mut command(bad), &path);
                assert!(
                    code != Some(0),
                    "{program} {bad} ({arm}): the run succeeded"
                );
                bytes
            };
            let clean = search("none");
            // The library API ends a failure with status 1.
            let status = if arm == "library" { 1 } else { 2 };
            assert_eq!(
                clean.code,
                Some(status),
                "{}: {}",
                what("no title"),
                clean.stderr
            );
            assert!(
                clean.stderr.contains("LOSAT database error: Error: File ("),
                "{}: stderr {}",
                what("no title"),
                clean.stderr
            );
            assert_eq!(titles(&clean), (0, 0), "{}", what("no title"));
            // The first batch's archive and the error archive.
            assert!(
                String::from_utf8_lossy(&clean.stdout)
                    .matches("Blast4-archive ::=")
                    .count()
                    > 1,
                "{}: no archive of the first batch",
                what("no title")
            );
            assert!(
                clean.stderr.contains("Hyphens are invalid"),
                "{}: no warning of the reader: {}",
                what("no title"),
                clean.stderr
            );
            for bad in ["q3", "q4"] {
                let failed = search(bad);
                assert_eq!(
                    (failed.code, &failed.stdout, &failed.stderr),
                    (clean.code, &clean.stdout, &clean.stderr),
                    "{}: a title in the batch that fails, or after it, changed the run",
                    what(bad)
                );
                if arm != "library" {
                    assert!(
                        merged(bad) == merged("none"),
                        "{}: the merged stream changed",
                        what(bad)
                    );
                }
            }
            let first = search("u1");
            assert_eq!(first.code, clean.code, "{}: status", what("u1"));
            assert_eq!(titles(&first), (1, 2), "{}: {}", what("u1"), first.stderr);
        }
    }
}
