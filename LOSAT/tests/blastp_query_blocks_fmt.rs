//! The blastp search in blocks of whole query batches (`LOSAT_X_BPQBLOCK`) for outfmt 0, 5, 7, 8,
//! 9, 11, 12 and 13 to 16 (`src/algorithm/blastp/x_query_blocks.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on by default, off with `0`.
//! With it on, a search whose one report is
//! outfmt 0, 5, 6, 7, 8, 9 or 12 searches its queries block by block and writes each block's report
//! before it searches the next block: the outfmt 0 prolog and the XML header with the first block,
//! the epilog, the XML end and outfmt 7's count of the queries with the last. A `-subject` run
//! that the block search could not report as the search of all queries does (an XML name NCBI
//! cannot write) takes the search of all queries; with `-db` each block's call checks the subjects
//! it reports before its own first byte (decision X-98-1), and NCBI's failure of a later batch (a
//! definition line that does not read) is written as the search of all queries writes it. These
//! tests compare the standard output and the standard
//! error (without its `[TIMING]` lines) with the search of all queries (`LOSAT_X_BPQBLOCK=0`), and
//! count the `[TIMING] blastp_total` lines (one per search of a query set) to tell whether the
//! blocks ran. The tests on the fixture pair (`MeenMJNV.faa` against `MejoMJNV.faa`) search four
//! of its 101 queries (`queries`; a search of all of them costs CI seconds), which `BATCH_SIZE`
//! (NCBI's query batch size, `BATCH`) makes three batches, so that they have several blocks. The
//! default block of 50,000 letters is more than they hold: it is run in `blastp_query_blocks.rs`
//! (`the_default_searches_in_blocks_of_50000_letters`; one value, `x_bp_qblock`, for every
//! format).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-295

use std::ffi::{OsStr, OsString};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

mod manifest_support;
mod reach_support;
mod short_btd_support;
mod temp_support;
use manifest_support::{frozen_stderr, frozen_stdout, manifest_row, row_run};
use short_btd_support::expected_short_btd;
use temp_support::TempPath;
use temp_support::{empty_home, InLosatWords};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

const THREADS: [u32; 2] = [1, 4];
/// The batches of `queries`: {BDT62581.1}, {BDT62582.1, BDT62583.1}, {BDT62584.1} (a batch takes
/// records while it holds fewer letters).
const BATCH: (&str, &str) = ("BATCH_SIZE", "500");
const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BPQBLOCK", "0");

/// One blastp run.
struct Run {
    success: bool,
    /// The exit status (`None` when a signal ended the process).
    code: Option<i32>,
    stdout: Vec<u8>,
    /// Standard error without the `[TIMING]` lines.
    stderr: String,
    /// The `[TIMING] blastp_total` lines: one per search of a query set.
    searches: usize,
    /// The `[TIMING] x_bppfree` lines: one per search of a query set, also of a run that failed
    /// (the `blastp_total` line comes only from a run that ended well).
    frees: usize,
    /// The run's empty home and worker log: they live as long as the `Run`, so the test's
    /// assertions on it are done before they are removed, and the log is kept when one fails.
    _files: (TempPath, Option<TempPath>),
}

/// Gives `command` an empty `HOME` (no `~/.ncbirc` names a taxonomy database or a BLASTDB:
/// outfmt 15 and 16 look for one) and, when the test's environment names no worker log, a worker
/// log: files of this run alone, removed when the returned guards are dropped (the log is kept
/// when the test panics).
fn run_files(command: &mut Command) -> (TempPath, Option<TempPath>) {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let tag = format!(
        "{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    );
    let home = TempPath::new(std::env::temp_dir().join(format!("losat-bpqblockfmt-home-{tag}")));
    std::fs::create_dir_all(&home).expect("empty home");
    empty_home(command, &home);
    let log = std::env::var_os("LOSAT_BLASTX_WORKER_LOG")
        .is_none()
        .then(|| {
            let log = TempPath::keep_on_failure(
                std::env::temp_dir().join(format!("losat-bpqblockfmt-worker-{tag}.log")),
            );
            command.env("LOSAT_BLASTX_WORKER_LOG", &log);
            log
        });
    (home, log)
}

/// `blastp -query <query> <subject...> -evalue 0.001 -num_threads <threads> <extra...>` with the
/// given variables as its only `LOSAT_*` variables that choose a code path (`BATCH_SIZE` of the
/// test's environment is dropped too). `LOSAT_BLASTX_WORKER_LOG` stays: a
/// binary built with the `blastx-worker-probe` feature (`cargo test --all-features`, as in CI) needs
/// that file name as soon as a search has more than one thread, and it selects nothing.
fn blastp(
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&OsStr],
) -> Run {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || text == "BATCH_SIZE"
            || text == "ARCHIVE_FORMAT"
            || text == "CHUNK_SIZE"
            || text == "OVERLAP_CHUNK_SIZE"
            || text.starts_with("NCBI")
            || text == "BLASTDB"
        {
            command.env_remove(name);
        }
    }
    // No `~/.ncbirc` names a taxonomy database or a BLASTDB (outfmt 15 and 16 look for one).
    let _files = run_files(&mut command);
    let output = command
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("blastp")
        .arg("-query")
        .arg(query)
        .args(subject)
        .args(if extra.contains(&OsStr::new("-evalue")) {
            [].as_slice()
        } else {
            ["-evalue", "0.001"].as_slice()
        })
        .args(["-num_threads", &threads.to_string()])
        .args(extra)
        .env("LOSAT_TIMING", "1")
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let all = String::from_utf8_lossy(&output.stderr).into_owned();
    let searches = all
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total:"))
        .count();
    let frees = all
        .lines()
        .filter(|line| line.starts_with("[TIMING] x_bppfree:"))
        .count();
    let stderr = all
        .split_inclusive('\n')
        .filter(|line| !line.starts_with("[TIMING]"))
        .collect();
    Run {
        success: output.status.success(),
        code: output.status.code(),
        stdout: output.stdout,
        stderr,
        searches,
        frees,
        _files,
    }
}

/// The subject of the first-hit row of the latest query in `rows` (outfmt 6 of the search of
/// all queries, in the order of the queries): a subject that no query of block 0 hits.
/// Returns the subject and the number (from 1) of its first-hit query in `query`'s file. The
/// refusal of a title that is made for that subject can only come after the earlier blocks'
/// bytes, so a check that is missing from the block plan changes the run's output.
fn subject_first_hit_late(query: &Path, rows: &str) -> (String, usize) {
    let text = std::fs::read_to_string(query).unwrap();
    let ids: Vec<&str> = text
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(|line| line.split_whitespace().next().unwrap())
        .collect();
    let mut first: Vec<(&str, usize)> = Vec::new();
    for row in rows.lines() {
        let mut cells = row.split('\t');
        let (id, subject) = (cells.next().unwrap(), cells.next().unwrap());
        if first.iter().all(|(seen, _)| *seen != subject) {
            let number = ids.iter().position(|name| *name == id).unwrap() + 1;
            first.push((subject, number));
        }
    }
    let (subject, number) = first.into_iter().max_by_key(|(_, number)| *number).unwrap();
    // With `LOSAT_X_BPQBLOCK=1`, which every caller sets, block 0 holds the first record of
    // `queries` (a batch of `BATCH`); BDT62584.1, the fourth, is the first to hit its five
    // subjects.
    assert!(number > 1, "the latest first hit is by record {number}");
    (subject.to_string(), number)
}

/// The four records of `queries`, each from its `>`.
fn query_records() -> Vec<String> {
    let text = std::fs::read_to_string(fixture("MeenMJNV.faa")).unwrap();
    let records: Vec<String> = text
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| format!(">{record}"))
        .collect();
    let first = records
        .iter()
        .position(|record| record.starts_with(">BDT62581.1 "))
        .expect("the record is in the fixture");
    records[first..first + 4].to_vec()
}

/// The queries of the tests on the fixture pair, in a file of the test's directory `dir`: four
/// consecutive records of `MeenMJNV.faa`, BDT62581.1 (698 letters, one subject), BDT62582.1 (268,
/// another), BDT62583.1 (629, no hits) and BDT62584.1 (944, five subjects that no other of them
/// hits), three batches of `BATCH`. A subject hit in a later block has another rank among the
/// block's subjects than among all (outfmt 0 with `-db` numbers the reported sequences).
fn queries(dir: &Path) -> PathBuf {
    write_file(dir, "queries.faa", &query_records().concat())
}

/// The (outfmt, threads) runs of one case of a test.
type Runs = &'static [(&'static str, u32)];

fn outfmt(spec: &str) -> [OsString; 2] {
    [OsString::from("-outfmt"), OsString::from(spec)]
}

fn os(args: &[OsString]) -> Vec<&OsStr> {
    args.iter().map(OsString::as_os_str).collect()
}

/// A protein database of the subject proteome, made with `losat makeblastdb` in a directory of the
/// test (`tag` names it); returns the database name.
fn subject_database(tag: &str) -> PathBuf {
    subject_database_with(tag, &[])
}

/// [`subject_database`] made with the further `makeblastdb` options `options`.
fn subject_database_with(tag: &str, options: &[&str]) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("losat-bpqblockfmt-db-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let name = dir.join("MejoMJNV");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(fixture("MejoMJNV.faa"))
        .args(["-dbtype", "prot"])
        .args(options)
        .arg("-out")
        .arg(&name)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    name
}

/// Asserts that `run` wrote what `reference` wrote, and that it searched in blocks (more searches
/// than the reference) when `blocks` is set, else in one search.
fn assert_same(run: &Run, reference: &Run, blocks: bool, what: &str) {
    assert!(
        reference.success,
        "{what}: the reference failed: {}",
        reference.stderr
    );
    assert!(run.success, "{what}: {}", run.stderr);
    assert!(run.stdout == reference.stdout, "{what}: the report differs");
    assert_eq!(
        run.stderr, reference.stderr,
        "{what}: standard error differs"
    );
    assert_eq!(
        run.searches > reference.searches,
        blocks,
        "{what}: {} searches, the reference {}",
        run.searches,
        reference.searches
    );
    if !blocks {
        assert_eq!(run.searches, reference.searches, "{what}");
    }
}

/// `LOSAT_X_BPQBLOCK` of two blocks of `queries`: blocks of at least 1,000 letters end at the
/// first batch end past the size, so the first holds two batches (BDT62581.1 to BDT62583.1, 1,595
/// letters) and the second BDT62584.1. `1` makes a block per batch, three.
const TWO_BLOCKS: &str = "1000";

/// The variables of a block run of `queries`: `BATCH` and `LOSAT_X_BPQBLOCK=<letters>`.
fn block_vars(letters: &'static str) -> [(&'static str, &'static str); 2] {
    [BATCH, ("LOSAT_X_BPQBLOCK", letters)]
}

/// Asserts what `assert_same` asserts for a block run of `queries` at `letters` (`block_vars`),
/// and the number of its blocks: two with `TWO_BLOCKS`, three with `1`.
fn assert_blocks(run: &Run, reference: &Run, letters: &str, what: &str) {
    let what = format!("{what} blocks of {letters}");
    assert_same(run, reference, true, &what);
    let blocks = match letters {
        TWO_BLOCKS => 2,
        "1" => 3,
        _ => unreachable!("no other block size is run"),
    };
    assert_eq!(run.searches, blocks, "{what}: blocks");
}

// outfmt 0, 7 and a custom outfmt 7 (whose fields need the alignment) with `-subject` and `-db`:
// the blocks write the bytes of the search of all queries. One case per path (CI time): outfmt 0
// with each subject source, its serial writer at one thread (`-db`, whose reported sequences are
// numbered per block; a block per query batch) and the writer on the pool at four
// (`LOSAT_X_PAIRWISEPAR`) in two blocks; outfmt 7 with `-db` in two blocks; the custom fields.
#[test]
fn outfmt_0_and_7_blocks_write_the_report_of_the_search_of_all_queries() {
    let fasta = fixture("MejoMJNV.faa");
    let db = subject_database("reports");
    let query = queries(db.parent().unwrap());
    let with_fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    // (subject, outfmt, threads, block letters)
    let cases = [
        (&with_fasta, "0", 4, TWO_BLOCKS),
        (&with_db, "0", 1, "1"),
        (&with_db, "7", 4, TWO_BLOCKS),
        (
            &with_fasta,
            "7 qseqid sseqid pident evalue bitscore btop",
            1,
            "1",
        ),
    ];
    for (subject, spec, threads, letters) in cases {
        let fmt = outfmt(spec);
        let what = format!("{:?} outfmt {spec} threads {threads}", subject[0]);
        let reference = blastp(&query, subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(
            !reference.stdout.is_empty(),
            "{what}: the fixture pair has a report"
        );
        let run = blastp(&query, subject, threads, &block_vars(letters), &os(&fmt));
        assert_blocks(&run, &reference, letters, &what);
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
}

// outfmt 5, 8, 9, 11, 12, 15 and 16 with `-subject` and `-db`: the blocks write the bytes of the
// search of all queries (BER and the XML are compared as bytes). One case per path (CI time): every format
// once; each family (XML 5; Seq-annot 8, 9 and 12, and the archive 11; XML2 15 and 16) at both
// thread counts, in blocks of one query batch at one thread and in two blocks at four (the archive,
// one document per batch, in two blocks at one thread: a block of two batches); XML and
// Seq-annot with both subject sources; outfmt 15 and 16 with `-subject`, as JSON joins the
// documents and a `-subject` run holds each document until the next (across a block's end); with
// `-db`, where each document is written at once, they are searched in blocks in
// `taxonomy_names_for_outfmt_15_and_16_keep_the_bytes_and_the_refusals` (its variant `None`: 30
// queries in two NCBI batches, two blocks), `queries_without_hits_at_the_edges_of_blocks` (16) and
// `a_punctuation_database_title_stops_outfmt_6_blocks_but_not_the_others` (16).
#[test]
fn outfmt_5_8_9_12_15_16_blocks_write_the_report_of_the_search_of_all_queries() {
    let fasta = fixture("MejoMJNV.faa");
    let db = subject_database("sareports");
    let query = queries(db.parent().unwrap());
    let with_fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    // (subject, outfmt, threads, block letters)
    let cases = [
        (&with_fasta, "5", 1, "1"),
        (&with_db, "5", 4, TWO_BLOCKS),
        (&with_fasta, "8", 4, TWO_BLOCKS),
        (&with_db, "9", 1, "1"),
        (&with_db, "11", 1, TWO_BLOCKS),
        (&with_fasta, "12", 1, "1"),
        (&with_fasta, "15", 1, "1"),
        (&with_fasta, "16", 4, TWO_BLOCKS),
    ];
    for (subject, spec, threads, letters) in cases {
        let fmt = outfmt(spec);
        let what = format!("{:?} outfmt {spec} threads {threads}", subject[0]);
        let reference = blastp(&query, subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(
            !reference.stdout.is_empty(),
            "{what}: the fixture pair has a report"
        );
        let run = blastp(&query, subject, threads, &block_vars(letters), &os(&fmt));
        assert_blocks(&run, &reference, letters, &what);
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
}

/// A file of the test's directory `dir` holding `text`.
fn write_file(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

// Queries with warnings (O read as X, a record without letters) in several blocks: each query's
// warnings come before its report, in the same bytes, in every kind of writer: outfmt 0's serial
// writer (one thread) and the one on the pool (four), the tabular writer (7; 6 is the same
// function), the XML and JSON messages (5, 15; 16 writes a query's message through the same
// `write_search` as 15, `report/blast_xml2/writer.rs`, generic over the encoder), and a Seq-annot
// format (8) and the archive (11), which write none to standard error.
#[test]
fn query_warnings_keep_their_place_before_each_report() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-warn-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // The four records of `queries`, with a record without letters and a copy of the query before
    // with O letters after the second and the fourth: batches of `BATCH` {BDT62581.1},
    // {BDT62582.1, empty, withO}, {BDT62583.1}, {BDT62584.1}, {empty, withO}, a block each.
    let mut text = String::new();
    let mut number = 0;
    for record in query_records() {
        text.push_str(&record);
        number += 1;
        if number % 2 == 0 {
            text.push_str(&format!(
                ">empty{number} no letters\n>withO{number} O letters\n"
            ));
            let sequence: String = record.lines().skip(1).collect();
            text.push_str(&sequence.replacen('L', "O", 3));
            text.push('\n');
        }
    }
    assert_eq!(number, 4);
    let query = write_file(&dir, "queries.faa", &text);
    let fasta = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), fasta.as_os_str()];
    // The search of all queries writes the same bytes at every thread count, so outfmt 0's two
    // writers are compared with one reference, made at four threads.
    let outfmt_0 = blastp(&query, &subject, 4, &[BATCH, SWITCH_OFF], &os(&outfmt("0")));
    for (spec, threads) in [
        ("0", 1),
        ("0", 4),
        ("7", 1),
        ("5", 4),
        ("8", 1),
        ("11", 4),
        ("15", 4),
    ] {
        let fmt = outfmt(spec);
        let what = format!("outfmt {spec} threads {threads}");
        let own;
        let reference = if spec == "0" {
            &outfmt_0
        } else {
            own = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
            &own
        };
        // Outfmt 0 and 7 write a query's warnings to standard error, the XML report in the
        // Iteration_message of the query; the Seq-annot format (8) and the archive (11) write none
        // (as NCBI), so there the equality below only shows that the blocks add none.
        match spec {
            "5" | "15" => {
                let report = String::from_utf8_lossy(&reference.stdout);
                assert!(
                    report.contains("O characters replaced")
                        && report.contains("Sequence contains no data"),
                    "{what}: the warnings in the Iteration_message"
                );
                assert!(reference.stderr.is_empty(), "{what}: {}", reference.stderr);
            }
            "8" | "11" => {
                assert!(reference.stderr.is_empty(), "{what}: {}", reference.stderr);
            }
            _ => assert!(
                reference.stderr.contains("O characters replaced")
                    && reference.stderr.contains("Sequence contains no data"),
                "{what}: the queries have warnings: {}",
                reference.stderr
            ),
        }
        let run = blastp(
            &query,
            &subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        assert_same(&run, reference, true, &what);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// A subject title that LOSAT refuses where the outfmt 0 report shows the subject (a definition line
// of punctuation that NCBI's x_CleanAndCompress reads past the end of), on a subject with hits
// that no query of block 0 hits (`subject_first_hit_late`; a block that hits it would refuse after
// the earlier blocks' bytes): the search of all queries refuses it before it writes anything, so
// with outfmt 0 the blocks are not searched and the run fails as without them; the tabular formats
// show the subject's id only, and are searched in blocks.
#[test]
fn a_refused_outfmt_0_title_leaves_the_search_of_all_queries() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-title-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = queries(&dir);
    let fasta = fixture("MejoMJNV.faa");
    let rows = blastp(
        &query,
        &[OsStr::new("-subject"), fasta.as_os_str()],
        1,
        &[BATCH, SWITCH_OFF],
        &os(&outfmt("6")),
    );
    let rows = String::from_utf8(rows.stdout).unwrap();
    let (hit, _) = subject_first_hit_late(&query, &rows);
    let subjects = std::fs::read_to_string(&fasta).unwrap();
    let defline = subjects
        .lines()
        .find(|line| line.starts_with(&format!(">{hit} ")))
        .unwrap()
        .to_string();
    let fasta = write_file(
        &dir,
        "subjects.faa",
        &subjects.replacen(&defline, ">, ,", 1),
    );
    let subject = [OsStr::new("-subject"), fasta.as_os_str()];
    for (spec, blocks) in [("0", false), ("7", true)] {
        let fmt = outfmt(spec);
        let reference = blastp(&query, &subject, 4, &[BATCH, SWITCH_OFF], &os(&fmt));
        let run = blastp(
            &query,
            &subject,
            4,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        if blocks {
            assert_same(&run, &reference, true, &format!("outfmt {spec}"));
            continue;
        }
        assert!(
            !reference.success,
            "outfmt {spec}: the reference refuses the title"
        );
        assert!(
            reference
                .stderr
                .contains("definition line generator reads past the end"),
            "outfmt {spec}: {}",
            reference.stderr
        );
        assert!(!run.success, "outfmt {spec}");
        assert!(
            run.stdout == reference.stdout,
            "outfmt {spec}: the report differs"
        );
        assert_eq!(run.stderr, reference.stderr, "outfmt {spec}");
        assert_eq!(
            run.searches, reference.searches,
            "outfmt {spec}: not in blocks"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// The report written to a `-out` file by the blocks is the report of the search of all queries
// (`LOSAT_X_BPQBLOCK=0`, on standard output). The case without `-out` runs the blocks to standard
// output. One case per family (CI time), with both subject sources and both thread counts; outfmt 6 has its `-out` file in
// `blastp_query_blocks.rs`.
#[test]
fn the_out_file_is_written_by_the_blocks() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-out-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = queries(&dir);
    let fasta = fixture("MejoMJNV.faa");
    let db = subject_database("out");
    let with_fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    // (subject, outfmt, threads, also to a `-out` file)
    let cases = [
        (&with_fasta, "0", 1, true),
        (&with_db, "6", 4, false),
        (&with_db, "9", 4, true),
        (&with_fasta, "5", 1, true),
        (&with_fasta, "15", 4, true),
    ];
    for (subject, spec, threads, out) in cases {
        let fmt = outfmt(spec);
        let what = format!("{:?} outfmt {spec} threads {threads}", subject[0]);
        let reference = blastp(&query, subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        if out {
            let path = dir.join(format!("report{spec}.txt"));
            let mut extra = fmt.to_vec();
            extra.extend([OsString::from("-out"), path.clone().into_os_string()]);
            let run = blastp(
                &query,
                subject,
                threads,
                &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                &os(&extra),
            );
            assert!(
                run.success && run.stdout.is_empty(),
                "{what}: {}",
                run.stderr
            );
            assert!(run.searches > reference.searches, "{what}: blocks");
            assert!(
                std::fs::read(&path).unwrap() == reference.stdout,
                "{what}: the -out file differs"
            );
        } else {
            let run = blastp(
                &query,
                subject,
                threads,
                &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                &os(&fmt),
            );
            assert_same(&run, &reference, true, &what);
        }
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A protein of `length` random letters (a query or a subject that has no hit).
fn random_protein(state: &mut u64, length: usize) -> String {
    const LETTERS: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    (0..length)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            LETTERS[(*state % 20) as usize] as char
        })
        .collect()
}

/// Asserts that `run` ended as `reference` did (the same status, standard output and standard
/// error), in blocks (more searches) when `blocks` is set, else in one search.
fn assert_same_outcome(run: &Run, reference: &Run, blocks: bool, what: &str) {
    assert_eq!(run.success, reference.success, "{what}: the status differs");
    assert!(run.stdout == reference.stdout, "{what}: the output differs");
    assert_eq!(
        run.stderr, reference.stderr,
        "{what}: standard error differs"
    );
    if blocks {
        assert!(
            run.searches > reference.searches,
            "{what}: {} searches, the reference {}",
            run.searches,
            reference.searches
        );
    } else {
        assert_eq!(run.searches, reference.searches, "{what}: not in blocks");
    }
}

// Queries without hits at the edges of the blocks: the first query (the XML header is written from
// it), a run of six queries that fills whole batches (three of `BATCH`; outfmt 8, 9 and 12 write
// nothing for them; the XML writes Iterations with "No hits found"), the last query (the XML end
// after a no-hit Iteration), and a query of X only (invalid). One case per path (CI time): outfmt
// 5, outfmt 8 with `-db` and 12 with `-subject`, outfmt 15 and 16 holding the documents of a
// `-subject` run across the blocks of no-hit queries, outfmt 16 with `-db`; one and four threads.
#[test]
fn queries_without_hits_at_the_edges_of_blocks() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-nohit-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // The first record of `queries` ends the first batch (with "first"), so the run starts a batch.
    let real = query_records();
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut text = String::new();
    let mut none = |text: &mut String, name: &str| {
        text.push_str(&format!(
            ">{name} no hits\n{}\n",
            random_protein(&mut state, 300)
        ));
    };
    none(&mut text, "first");
    text.push_str(&real[0]);
    for index in 0..6 {
        none(&mut text, &format!("run{index}"));
    }
    text.push_str(&real[1..].concat());
    text.push_str(">allx all X\nXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX\n");
    none(&mut text, "last");
    let query = write_file(&dir, "queries.faa", &text);
    let fasta = fixture("MejoMJNV.faa");
    let db = subject_database("nohit");
    let with_fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    // (subject, outfmt, threads)
    let cases = [
        (&with_fasta, "5", 1),
        (&with_db, "8", 1),
        (&with_fasta, "12", 4),
        (&with_fasta, "15", 4),
        (&with_fasta, "16", 1),
        (&with_db, "16", 4),
    ];
    for (subject, spec, threads) in cases {
        let fmt = outfmt(spec);
        let what = format!("{:?} outfmt {spec} threads {threads}", subject[0]);
        let reference = blastp(&query, subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(reference.success, "{what}: {}", reference.stderr);
        if matches!(spec, "5" | "15" | "16") {
            let xml = String::from_utf8_lossy(&reference.stdout);
            assert!(xml.contains("No hits found"), "{what}: no-hit Iterations");
            // The element of a hit in XML (5, 16) and JSON (15).
            assert!(
                xml.contains("<Hit>") || xml.contains("\"description\""),
                "{what}: hits too"
            );
        }
        let run = blastp(
            &query,
            subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        assert_same(&run, &reference, true, &what);
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}

// Refusals that the block search could meet in a later block, with the one title that NCBI cannot
// make (`>, ,`: `x_CleanAndCompress` reads past its end):
// - outfmt 5, 15 and 16, a query title in the last record (the last block): the search of all
//   queries refuses before it writes a byte, so the blocks are not used and the run fails as
//   without them (outfmt 8, 9 and 12 write no title and are searched in blocks);
// - outfmt 5, 15 and 16, a `-subject` title on a subject with hits: refused the same way;
// - outfmt 8, 9 and 12 take the same subjects in blocks.
// A title with a byte >= 0x80 on a subject without hits is no refusal (NCBI writes it when a hit
// reaches it, and none does): the document is the ordinary one and the blocks write it.
// One case per path (CI time; the checks' thread counts are unit tests in `x_query_blocks.rs`):
// the query title with outfmt 5 and 16 (the checks before the first block, `blast_engine.rs`
// `search`, read the queries' names for either XML family, `x_block_xml_run_allowed`); the
// `-subject` titles, which one check reads for both families (`x_block_xml_subjects_allowed`), with
// outfmt 5 and 15 on the subject with hits and the XML2 formats on the subject without hits (16);
// outfmt 9 with the query title and 8 with a subject title.
#[test]
fn xml_titles_that_ncbi_cannot_make_leave_the_search_of_all_queries() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-names-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = queries(&dir);
    let fasta = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), fasta.as_os_str()];
    // (a) the last query's title.
    let mut records = query_records();
    let (_, rest) = records[3].split_once('\n').unwrap();
    records[3] = format!(">, ,\n{rest}");
    let punctuation_query = write_file(&dir, "queries_punctuation.faa", &records.concat());
    for (spec, threads) in [("5", 1), ("16", 4)] {
        let fmt = outfmt(spec);
        let what = format!("a query title, outfmt {spec}, threads {threads}");
        let reference = blastp(
            &punctuation_query,
            &subject,
            threads,
            &[BATCH, SWITCH_OFF],
            &os(&fmt),
        );
        assert!(!reference.success && reference.stdout.is_empty(), "{what}");
        let run = blastp(
            &punctuation_query,
            &subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        assert_same_outcome(&run, &reference, false, &what);
    }
    let (spec, threads) = ("9", 4);
    let fmt = outfmt(spec);
    let what = format!("a query title, outfmt {spec}, threads {threads}");
    let reference = blastp(
        &punctuation_query,
        &subject,
        threads,
        &[BATCH, SWITCH_OFF],
        &os(&fmt),
    );
    let run = blastp(
        &punctuation_query,
        &subject,
        threads,
        &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
        &os(&fmt),
    );
    assert_same(&run, &reference, true, &what);
    // (b), (c), (d): subjects with a title that NCBI cannot make, and one with a title it writes.
    let rows = blastp(&query, &subject, 1, &[BATCH, SWITCH_OFF], &os(&outfmt("6")));
    let rows = String::from_utf8(rows.stdout).unwrap();
    let (hit, _) = subject_first_hit_late(&query, &rows);
    let subjects = std::fs::read_to_string(&fasta).unwrap();
    let defline = subjects
        .lines()
        .find(|line| line.starts_with(&format!(">{hit} ")))
        .unwrap()
        .to_string();
    let mut state = 0x1234_5678_9abc_def1u64;
    let without_hit = write_file(
        &dir,
        "subjects_nohit.faa",
        &format!(
            "{subjects}>nohit caf\u{e9}\n{}\n",
            random_protein(&mut state, 200)
        ),
    );
    let punctuation = write_file(
        &dir,
        "subjects_punct.faa",
        &subjects.replacen(&defline, ">, ,", 1),
    );
    // (subject file, name, whether the XML report completes, its (outfmt, threads), the
    // Seq-annot (outfmt, threads))
    let cases: [(&PathBuf, &str, bool, Runs, Runs); 2] = [
        (
            &without_hit,
            "a title on a subject without hits",
            true,
            &[("16", 1)],
            &[],
        ),
        (
            &punctuation,
            "the >, , title on a subject with hits",
            false,
            &[("5", 4), ("15", 4)],
            &[("8", 1)],
        ),
    ];
    for (file, name, xml_succeeds, xml, seqalign) in cases {
        let subject = [OsStr::new("-subject"), file.as_os_str()];
        for &(spec, threads) in xml {
            let fmt = outfmt(spec);
            let what = format!("{name}, outfmt {spec}, threads {threads}");
            let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
            assert_eq!(
                reference.success, xml_succeeds,
                "{what}: {}",
                reference.stderr
            );
            if !xml_succeeds {
                assert!(
                    reference.stdout.is_empty(),
                    "{what}: no byte before the refusal"
                );
            }
            let run = blastp(
                &query,
                &subject,
                threads,
                &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                &os(&fmt),
            );
            // A title NCBI writes is no reason to leave the blocks; the refused one is.
            assert_same_outcome(&run, &reference, xml_succeeds, &what);
        }
        for &(spec, threads) in seqalign {
            let fmt = outfmt(spec);
            let what = format!("{name}, outfmt {spec}, threads {threads}");
            let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
            let run = blastp(
                &query,
                &subject,
                threads,
                &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                &os(&fmt),
            );
            assert_same(&run, &reference, true, &what);
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// `-db`: one stored title with a Latin-1 byte, on a subject with hits (outfmt 5, 15 and 16 write
// NCBI's 803.7 posts of the prefetch's load and of the Hit's read, line RG-KB 9b-2, which
// `the_frozen_ncbi_rows_of_titles_outside_the_printable_range_are_written_with_blocks_on` checks
// against NCBI's bytes; outfmt 8 those of its Seq-aligns, 9(b)) and on one without (all complete):
// the blocks write the bytes of the search of all queries, the posts once, from the block that
// reports the subject (decision X-98-1: no check of the whole database before the first block).
// One case per path (CI time): with hits outfmt 5, 8 and 15, without hits 8 and 16.
#[test]
fn a_database_title_outside_the_printable_range_is_written_in_blocks_as_in_one_search() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-dbt-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = queries(&dir);
    let fasta = fixture("MejoMJNV.faa");
    let rows = blastp(
        &query,
        &[OsStr::new("-subject"), fasta.as_os_str()],
        1,
        &[BATCH, SWITCH_OFF],
        &os(&outfmt("6")),
    );
    let rows = String::from_utf8(rows.stdout).unwrap();
    let (hit, _) = subject_first_hit_late(&query, &rows);
    // `makeblastdb` stores a byte outside ' ' ..= '~' as '#', so the title is made with four letters
    // that the test then replaces by a Latin-1 one in the header file (the same length).
    let subjects = std::fs::read_to_string(&fasta).unwrap();
    let defline = subjects
        .lines()
        .find(|line| line.starts_with(&format!(">{hit} ")))
        .unwrap()
        .to_string();
    let mut state = 0x0fed_cba9_8765_4321u64;
    let with_hit = subjects.replacen(&defline, &format!(">{hit} cafX"), 1);
    let without_hit = format!(
        "{subjects}>nohit cafY\n{}\n",
        random_protein(&mut state, 200)
    );
    // (database text, marker, name, whether the search of all queries completes, its (outfmt,
    // threads))
    let cases: [(&String, &str, &str, bool, Runs); 3] = [
        (
            &with_hit,
            "cafX",
            "a title on a subject with hits",
            true,
            &[("5", 1), ("15", 1)],
        ),
        (
            &with_hit,
            "cafX",
            "a title on a subject with hits in its Seq-aligns",
            true,
            &[("8", 4)],
        ),
        (
            &without_hit,
            "cafY",
            "a title on a subject without hits",
            true,
            &[("8", 1), ("16", 4)],
        ),
    ];
    for (text, marker, name, completes, runs) in cases {
        let fasta = dir.join(format!("{}.faa", name.replace(' ', "_")));
        std::fs::write(&fasta, text).unwrap();
        let db = dir.join(name.replace(' ', "_"));
        let output = Command::new(env!("CARGO_BIN_EXE_losat"))
            .arg("makeblastdb")
            .arg("-in")
            .arg(&fasta)
            .args(["-dbtype", "prot"])
            .arg("-out")
            .arg(&db)
            .output()
            .expect("run LOSAT makeblastdb");
        assert!(
            output.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let header = db.with_extension("phr");
        let stored = std::fs::read(&header).unwrap();
        let at = stored
            .windows(4)
            .position(|window| window == marker.as_bytes())
            .expect("the title is stored once");
        let mut latin = stored.clone();
        latin[at + 3] = 0xe9;
        std::fs::write(&header, latin).unwrap();
        let subject = [OsStr::new("-db"), db.as_os_str()];
        for &(spec, threads) in runs {
            let fmt = outfmt(spec);
            let what = format!("{name}, outfmt {spec}, threads {threads}");
            let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
            assert_eq!(reference.success, completes, "{what}: {}", reference.stderr);
            let run = blastp(
                &query,
                &subject,
                threads,
                &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                &os(&fmt),
            );
            assert_same_outcome(&run, &reference, true, &what);
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// The NCBI-frozen rows `db.tchar.blastp.{5,15,16}` (`tests/db_search_manifest/blastp.tchar.tsv`,
// line RG-KB 9b-2): titles with bytes outside the printable range, whose 803.7 posts NCBI writes at
// the prefetch's loads and at each `Hit`'s read. With `LOSAT_X_BPQBLOCK=1` LOSAT must write NCBI's
// bytes, standard error included, at one and four threads (review 5 of 9b-2, R5b-N3: the posts are
// checked against NCBI's, not against LOSAT's search of all queries).
#[test]
fn the_frozen_ncbi_rows_of_titles_outside_the_printable_range_are_written_with_blocks_on() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest =
        std::fs::read_to_string(engine.join("tests/db_search_manifest/blastp.tchar.tsv")).unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (id, db, query, extra, format) = (
        column("row_id"),
        column("db"),
        column("query"),
        column("extra_args"),
        column("outfmt"),
    );
    let frozen = engine.join("tests/fixtures/db_search");
    let mut rows = 0;
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let row = cells[id];
        if !matches!(
            row,
            "db.tchar.blastp.5" | "db.tchar.blastp.15" | "db.tchar.blastp.16"
        ) {
            continue;
        }
        assert_eq!(
            cells[extra], "",
            "{row}: no variable or argument of its own"
        );
        // The messages hold the titles' own bytes, which are not UTF-8: compared as bytes.
        let expected_err = temp_support::expected_losat_bytes(
            std::fs::read(frozen.join(format!("{row}.err"))).unwrap(),
        );
        let post = b"Error: (803.7) [blastp] ";
        assert!(
            expected_err.windows(post.len()).any(|at| at == post),
            "{row}"
        );
        let expected_out = temp_support::expected_losat_bytes(
            std::fs::read(frozen.join(format!("{row}.out"))).unwrap(),
        );
        for threads in THREADS {
            let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
            for (name, _) in std::env::vars_os() {
                let text = name.to_string_lossy();
                if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
                    || text == "BATCH_SIZE"
                    || text == "PRE_FETCH_SEQS_LIMIT"
                    || text.starts_with("NCBI")
                    || text.starts_with("BLAST")
                {
                    command.env_remove(name);
                }
            }
            // No `~/.ncbirc` names a taxonomy database or a BLASTDB.
            let _files = run_files(&mut command);
            let output = command
                .current_dir(engine)
                .arg("blastp")
                .args(["-db", cells[db], "-query", cells[query]])
                .args(["-outfmt", cells[format]])
                .args(["-num_threads", &threads.to_string()])
                .env("LOSAT_X_BPQBLOCK", "1")
                .output()
                .expect("run LOSAT");
            let stderr = String::from_utf8_lossy(&output.stderr);
            let what = format!("{row} threads {threads}");
            assert!(output.status.success(), "{what}: {stderr}");
            assert!(
                output.stdout == expected_out,
                "{what}: the bytes of NCBI differ"
            );
            assert!(
                output.stderr == expected_err,
                "{what}: standard error differs: {stderr}"
            );
        }
        rows += 1;
    }
    assert_eq!(rows, 3);
}

// outfmt 5, 16 and 8 with a `-db` path in a directory whose name is outside US-ASCII: the database
// name is written as `BlastOutput_db` (NCBI's XML stream cannot write the byte: outfmt 5 writes
// nothing and exits 255, outfmt 16 is cut at the name), which the blocks write as the search of all
// queries does. One case per path (CI time).
#[cfg(unix)]
#[test]
fn a_database_name_outside_us_ascii_is_written_by_the_blocks_as_by_the_search_of_all_queries() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-dbn-{}", std::process::id()));
    let named = dir.join("d\u{e9}");
    std::fs::create_dir_all(&named).unwrap();
    let db = named.join("MejoMJNV");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(fixture("MejoMJNV.faa"))
        .args(["-dbtype", "prot"])
        .arg("-out")
        .arg(&db)
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let query = queries(&dir);
    let subject = [OsStr::new("-db"), db.as_os_str()];
    // A database of these queries' subjects under an ASCII name takes the blocks with outfmt 5
    // (the `-db` case of
    // `outfmt_5_8_9_12_15_16_blocks_write_the_report_of_the_search_of_all_queries`) and 16
    // (`a_punctuation_database_title_stops_outfmt_6_blocks_but_not_the_others`), and so does this one.
    for (spec, threads) in [("5", 4), ("16", 1), ("8", 4)] {
        let fmt = outfmt(spec);
        let what = format!("outfmt {spec} threads {threads}");
        let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        let run = blastp(
            &query,
            &subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        if spec == "5" {
            // The header fails (rc 255 in NCBI): nothing is written, and no search is made.
            assert!(!reference.success && reference.stdout.is_empty(), "{what}");
            assert_same_outcome(&run, &reference, false, &what);
        } else {
            assert_same(&run, &reference, true, &what);
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// The eight NCBI-frozen rows `db.sa.bpqb.{5,8,9,12,15,16}`, `db.sa.bpqb.taxdb.16` and
// `db.sa.bpqb.taxdb.lastoff.15` (`tests/db_search_manifest/blastp.tsv`; the last two have a taxonomy
// database on `BLASTDB`): their 30
// queries have 11,940 letters, which is one block at the default `LOSAT_X_BPQBLOCK` (the fixture
// script drops `LOSAT_*`, so CI's db_search check never leaves the search of all queries for
// them). With `LOSAT_X_BPQBLOCK=1` the block search runs two searches (one per NCBI batch) and
// must write the bytes that NCBI froze, standard error included, at one and four threads.
#[test]
fn the_frozen_ncbi_rows_of_two_query_batches_are_written_by_two_blocks() {
    let manifest = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search_manifest/blastp.tsv"),
    )
    .unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (id, db, query, extra, format) = (
        column("row_id"),
        column("db"),
        column("query"),
        column("extra_args"),
        column("outfmt"),
    );
    let frozen = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/db_search");
    let mut rows = 0;
    for line in lines.filter(|line| line.starts_with("db.sa.bpqb.")) {
        let cells: Vec<&str> = line.split('\t').collect();
        // Outfmt 13 and 14 write side files: `the_frozen_ncbi_rows_of_outfmt_13_and_14_...` below.
        if matches!(cells[format], "13" | "14") {
            continue;
        }
        let row = cells[id];
        let mut expected_err = String::new();
        if let Ok(text) = std::fs::read_to_string(frozen.join(format!("{row}.err"))) {
            expected_err = text.in_losat_words();
        }
        let expected_out = temp_support::expected_losat_bytes(
            std::fs::read(frozen.join(format!("{row}.out"))).unwrap(),
        );
        for threads in THREADS {
            let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
            for (name, _) in std::env::vars_os() {
                let text = name.to_string_lossy();
                if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
                    || text == "BATCH_SIZE"
                    || text.starts_with("NCBI")
                    || text.starts_with("BLAST")
                {
                    command.env_remove(name);
                }
            }
            // No `~/.ncbirc` names a taxonomy database or a BLASTDB.
            let _files = run_files(&mut command);
            // A `BLASTDB=DIR` token is the environment variable of the run (a `taxdb.bti`'s
            // directory, relative to LOSAT/, where the run starts), not an argument.
            let (variables, arguments): (Vec<&str>, Vec<&str>) = cells[extra]
                .split_whitespace()
                .partition(|token| token.starts_with("BLASTDB="));
            for variable in variables {
                command.env("BLASTDB", variable.trim_start_matches("BLASTDB="));
            }
            let output = command
                .current_dir(env!("CARGO_MANIFEST_DIR"))
                .arg("blastp")
                .args(["-db", cells[db], "-query", cells[query]])
                .args(arguments)
                .args(["-outfmt", cells[format]])
                .args(["-num_threads", &threads.to_string()])
                .env("LOSAT_TIMING", "1")
                .env("LOSAT_X_BPQBLOCK", "1")
                .output()
                .expect("run LOSAT");
            let all = String::from_utf8_lossy(&output.stderr).into_owned();
            let searches = all
                .lines()
                .filter(|line| line.starts_with("[TIMING] blastp_total:"))
                .count();
            let stderr: String = all
                .split_inclusive('\n')
                .filter(|line| !line.starts_with("[TIMING]"))
                .collect();
            let what = format!("{row} threads {threads}");
            assert!(output.status.success(), "{what}: {stderr}");
            assert!(searches >= 2, "{what}: {searches} searches, not in blocks");
            assert!(
                output.stdout == expected_out,
                "{what}: the bytes of NCBI differ"
            );
            let expected_err = expected_short_btd(expected_err.as_bytes(), stderr.as_bytes());
            assert_eq!(
                stderr,
                String::from_utf8_lossy(&expected_err),
                "{what}: standard error differs"
            );
        }
        rows += 1;
    }
    assert_eq!(rows, 8);
}

// The NCBI-frozen rows `db.cnt.l0paja.*` (`tests/db_search_manifest/blastp.tsv` and
// `psiblast.tsv`, line RG D1a-3): blastp's and psiblast's query blocks over
// `tests/db_search/dbcounts/l0paja.pal` (`LENGTH 0`: NCBI computes the statistics of each subject, in
// each block's call). Their query `bpqb5.faa` (59,700 letters) makes two blocks only at the default
// `LOSAT_X_BPQBLOCK` of 50,000 letters, on which the rows alone depend (the fixture script drops
// `LOSAT_*`). Here `LOSAT_X_BPQBLOCK=1` makes each of its six NCBI batches a block whatever the
// default, so that the blocks of the preliminary stage (outfmt 10, `PrelimOnly::Block`) and the block
// search (outfmt 6: blastp, and psiblast's one round) run, and each run must write the bytes NCBI
// froze, standard error included, at one and four threads. Both block paths record the switch's
// new side (`LOSAT_X_REACH`), so each row's pair of sides is pinned: an outfmt 6 row records the
// new side only (the block search ran and did not leave it: a blastp call that leaves it records
// the reference side, then runs the preliminary stage in blocks, which records the new side); the
// outfmt 10 row records both (the block search takes the reference path for outfmt 10,
// `x_query_block_plan`, then the preliminary stage runs in blocks).
#[test]
fn the_frozen_rows_of_a_database_length_of_0_are_written_by_blocks() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let frozen = root.join("tests/fixtures/db_search");
    let mut rows = 0;
    for manifest in ["blastp.tsv", "psiblast.tsv"] {
        let text =
            std::fs::read_to_string(root.join("tests/db_search_manifest").join(manifest)).unwrap();
        let mut lines = text.lines().filter(|line| !line.starts_with('#'));
        let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
        let (id, program, db, query, extra, format) = (
            column("row_id"),
            column("program"),
            column("db"),
            column("query"),
            column("extra_args"),
            column("outfmt"),
        );
        for line in lines.filter(|line| line.starts_with("db.cnt.l0paja.")) {
            let cells: Vec<&str> = line.split('\t').collect();
            let row = cells[id];
            let expected_out = temp_support::expected_losat_bytes(
                std::fs::read(frozen.join(format!("{row}.out"))).unwrap(),
            );
            let expected_err = std::fs::read_to_string(frozen.join(format!("{row}.err")))
                .unwrap_or_default()
                .in_losat_words();
            // The sides (new, ref) of LOSAT_X_BPQBLOCK the row records (above).
            let sides = match cells[format].split_whitespace().next() {
                Some("6") => (true, false),
                Some("10") => (true, true),
                other => panic!("{row}: no sides for outfmt {other:?}"),
            };
            for threads in THREADS {
                let reach = reach_support::Reach::new("l0paja");
                let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
                for (name, _) in std::env::vars_os() {
                    let text = name.to_string_lossy();
                    if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
                        || text == "BATCH_SIZE"
                        || text.starts_with("NCBI")
                        || text.starts_with("BLAST")
                    {
                        command.env_remove(name);
                    }
                }
                // No `~/.ncbirc` names a taxonomy database or a BLASTDB.
                let _files = run_files(&mut command);
                let (reach_name, reach_dir) = reach.var();
                let output = command
                    .current_dir(root)
                    .arg(cells[program])
                    .args(["-db", cells[db], "-query", cells[query]])
                    .args(cells[extra].split_whitespace())
                    .args(["-outfmt", cells[format]])
                    .args(["-num_threads", &threads.to_string()])
                    .env("LOSAT_X_BPQBLOCK", "1")
                    .env(reach_name, reach_dir)
                    .output()
                    .expect("run LOSAT");
                let stderr = String::from_utf8_lossy(&output.stderr);
                let what = format!("{row} threads {threads}");
                assert!(output.status.success(), "{what}: {stderr}");
                assert_eq!(
                    reach.sides("LOSAT_X_BPQBLOCK"),
                    sides,
                    "{what}: the sides (new, ref) of LOSAT_X_BPQBLOCK"
                );
                assert!(
                    output.stdout == expected_out,
                    "{what}: the bytes of NCBI differ"
                );
                assert_eq!(stderr, expected_err, "{what}: standard error differs");
            }
            rows += 1;
        }
    }
    assert_eq!(rows, 3);
}

// `-db` with a stored title of punctuation (`, ,`) on a subject with hits: outfmt 6 cannot make the
// tabular id NCBI writes from it and refuses in the block that reports it, after the rows of the
// blocks before (decision X-98-1); outfmt 8, 9, 12 and 5 write no id and write the bytes of the
// search of all queries in blocks, as do 15 and 16. One case per path (CI time).
#[test]
fn a_punctuation_database_title_refuses_outfmt_6_in_its_block_but_not_the_others() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-punct-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = queries(&dir);
    let fasta = fixture("MejoMJNV.faa");
    let rows = blastp(
        &query,
        &[OsStr::new("-subject"), fasta.as_os_str()],
        1,
        &[BATCH, SWITCH_OFF],
        &os(&outfmt("6")),
    );
    let rows = String::from_utf8(rows.stdout).unwrap();
    let (hit, number) = subject_first_hit_late(&query, &rows);
    let subjects = std::fs::read_to_string(&fasta).unwrap();
    let defline = subjects
        .lines()
        .find(|line| line.starts_with(&format!(">{hit} ")))
        .unwrap()
        .to_string();
    // `makeblastdb` stores the whole definition line as the title, so the title is `, ,` itself.
    let source = write_file(
        &dir,
        "subjects.faa",
        &subjects.replacen(&defline, ">, ,", 1),
    );
    let db = dir.join("punct");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(&source)
        .args(["-dbtype", "prot"])
        .arg("-out")
        .arg(&db)
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let threads = 1;
    let fmt = outfmt("6");
    let what = format!("outfmt 6, threads {threads}");
    let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
    assert!(
        !reference.success && reference.stdout.is_empty(),
        "{what}: the title of punctuation is refused: {}",
        reference.stderr
    );
    let run = blastp(
        &query,
        &subject,
        threads,
        &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
        &os(&fmt),
    );
    // Decision X-98-1: the block that reports the subject refuses it before its own first byte,
    // after the rows of the blocks before, with the status and the standard error of the search
    // of all queries (each message once). Those rows are a prefix, in whole lines, of the rows of
    // the same database with a title that makes an id (`ok`): no query before the refusing block
    // reports the subject (`subject_first_hit_late`), so every other row is the same.
    assert_eq!(run.code, reference.code, "{what}: the status differs");
    assert_eq!(
        run.stderr, reference.stderr,
        "{what}: standard error differs"
    );
    assert!(run.searches > 1, "{what}: {} searches", run.searches);
    let plain = write_file(
        &dir,
        "plain.faa",
        &subjects.replacen(&defline, &format!(">{hit} ok"), 1),
    );
    let plain_db = dir.join("plain");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(&plain)
        .args(["-dbtype", "prot"])
        .arg("-out")
        .arg(&plain_db)
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(output.status.success());
    let plain_rows = blastp(
        &query,
        &[OsStr::new("-db"), plain_db.as_os_str()],
        threads,
        &[BATCH, SWITCH_OFF],
        &os(&fmt),
    );
    assert!(plain_rows.success, "{what}: {}", plain_rows.stderr);
    // The refusing block is the batch of record `number` (BDT62584.1), which starts it (three
    // batches of `BATCH`: BDT62581.1 | BDT62582.1, BDT62583.1 | BDT62584.1): the rows before it are
    // those of the records before, each byte as the search of all queries writes them.
    let before: Vec<String> = query_records()[..number - 1]
        .iter()
        .map(|record| record[1..].split_whitespace().next().unwrap().to_string())
        .collect();
    let expected: String = String::from_utf8(plain_rows.stdout.clone())
        .unwrap()
        .lines()
        .filter(|row| {
            before
                .iter()
                .any(|id| row.split('\t').next() == Some(id.as_str()))
        })
        .map(|row| format!("{row}\n"))
        .collect();
    assert!(
        !expected.is_empty()
            && run.stdout == expected.as_bytes()
            && plain_rows.stdout.starts_with(&run.stdout)
            && !String::from_utf8_lossy(&run.stdout).contains(&format!("\t{hit}\t")),
        "{what}: the rows of the blocks before the refusal: {}",
        String::from_utf8_lossy(&run.stdout)
    );
    for (spec, threads) in [("5", 4), ("9", 1), ("16", 4)] {
        let fmt = outfmt(spec);
        let what = format!("outfmt {spec}, threads {threads}");
        let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(reference.success, "{what}: {}", reference.stderr);
        let run = blastp(
            &query,
            &subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
            &os(&fmt),
        );
        assert_same(&run, &reference, true, &what);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Outfmt 15 and 16 with `-db` taxids (`tests/db_search/paja_taxid`: taxid 10090 in every definition
// line but BDT63547.1's 9606, a subject that only the second NCBI query batch of `bpqb_q.faa` hits)
// and a taxonomy database on `BLASTDB`. The taxonomy database's refusals come in the search of all
// queries (an empty `taxdb.btd`: at the first batch, whose loads look 10090 up, after the prolog;
// line DBID item rf-1), so an unreadable `taxdb.btd` leaves the block search; its
// messages on standard error (the open, the volume's lookup once per taxid, each `Hit`'s lookup) are
// written by the blocks as by the search of all queries, at the `Hit` that first needs them. A
// scientific name of 9606 with bytes >= 0x80 is no refusal: outfmt 15 copies it, outfmt 16 is cut at
// it with NCBI's post (`Frame type= eFrameNamed`), and the blocks write the same bytes. At one and
// four threads: the check's pass over the headers runs on the pool (at both in `database.rs`
// `titles_and_taxids_in_one_pass_give_the_answers_of_the_two_checks`), `taxdb_may_refuse` takes no
// pool.
#[test]
fn taxonomy_names_for_outfmt_15_and_16_keep_the_bytes_and_the_refusals() {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = manifest_dir.join("tests/db_search/bpqb_q.faa");
    let db = manifest_dir.join("tests/db_search/paja_taxid");
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let extra = ["-max_target_seqs", "2", "-max_hsps", "1", "-evalue", "0.1"];
    let taxdb = |variant: &str| manifest_dir.join("tests/seqdb").join(variant);
    // The same queries without BDT62609.1, the one query that hits BDT63547.1 (taxid 9606), so that
    // no subject with hits carries 9606.
    let dir = std::env::temp_dir().join(format!("losat-bpqblockxml2-tax-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let text = std::fs::read_to_string(&query).unwrap();
    let mut kept = String::new();
    let mut skipping = false;
    for line in text.split_inclusive('\n') {
        if line.starts_with('>') {
            skipping = line.starts_with(">BDT62609.1 ");
        }
        if !skipping {
            kept.push_str(line);
        }
    }
    let query_without_9606 = write_file(&dir, "q_without_9606.faa", &kept);
    assert!(kept.len() < text.len() && kept.matches('>').count() == 29);
    // (taxonomy database variant, whether the search of all queries completes, whether it writes
    // to standard error, whether the queries are the reduced ones)
    let cases = [
        (None, true, false, false),
        (Some("taxdb/good"), true, false, false),
        // 9606's scientific name has UTF-8 bytes: written as NCBI's streams write it (outfmt 16 is
        // cut at the name, with NCBI's post on standard error).
        (Some("taxdb/high_bytes_utf8"), true, false, false),
        // An empty `taxdb.btd`: refused.
        (Some("taxdb/btd_empty"), false, false, false),
        // Messages only: the magic number (once, at the first `Hit`), and 10090's offset past the
        // end of the file (the volume's lookup once for the whole run, each `Hit`'s lookup).
        (Some("taxdb/bad_magic"), true, true, false),
        (Some("taxdb_xml2/last_10090_past_end"), true, true, false),
        // 9606's name has UTF-8 bytes, but no subject with hits has it: nothing is cut.
        (Some("taxdb/high_bytes_utf8"), true, false, true),
    ];
    for spec in ["15", "16"] {
        let mut fmt = outfmt(spec).to_vec();
        fmt.extend(extra.map(OsString::from));
        for threads in THREADS {
            // The report of the search without a taxonomy database, which begins with the prolog.
            let mut complete: Option<Vec<u8>> = None;
            for (variant, completes, messages, reduced) in cases {
                let query = if reduced { &query_without_9606 } else { &query };
                // The block search is taken where the search of all queries completes.
                let blocks = completes;
                // NCBI's post of the XML2 document cut at 9606's name.
                let messages = messages
                    || (variant == Some("taxdb/high_bytes_utf8") && !reduced && spec == "16");
                let what = format!(
                    "outfmt {spec}, taxdb {variant:?}, reduced {reduced}, threads {threads}"
                );
                let mut vars: Vec<(&str, String)> = Vec::new();
                if let Some(variant) = variant {
                    vars.push(("BLASTDB", taxdb(variant).to_str().unwrap().to_string()));
                }
                let run_with = |extra_vars: &[(&str, &str)]| {
                    let mut all: Vec<(&str, &str)> =
                        vars.iter().map(|(n, v)| (*n, v.as_str())).collect();
                    all.extend_from_slice(extra_vars);
                    blastp(query, &subject, threads, &all, &os(&fmt))
                };
                let reference = run_with(&[SWITCH_OFF]);
                assert_eq!(reference.success, completes, "{what}: {}", reference.stderr);
                // (LOSAT writes NCBI's "Examining 5 or more matches" line for `-max_target_seqs 2`.)
                assert_eq!(
                    reference.stderr.lines().count() > 1,
                    messages || !completes,
                    "{what}: {}",
                    reference.stderr
                );
                if !completes {
                    // The prolog of the run whose taxonomy database reads, then the refusal at the
                    // first batch, whose loads make the lookup (line DBID item rf-1): NCBI BLAST+
                    // 2.17.0 on these arguments dies there (SIGSEGV) with its prolog unflushed;
                    // with `taxdb/good` its output begins with the same 20 (outfmt 15) or 275
                    // (outfmt 16) bytes, up to the first report.
                    let complete = complete.as_ref().expect("the search without a taxdb");
                    let prolog = if spec == "15" { 20 } else { 275 };
                    assert_eq!(
                        reference.stdout,
                        complete[..prolog],
                        "{what}: the prolog before the refusal"
                    );
                } else if variant.is_none() {
                    complete = Some(reference.stdout.clone());
                }
                let run = run_with(&[("LOSAT_X_BPQBLOCK", "1")]);
                assert_same_outcome(&run, &reference, blocks, &what);
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Queries of a batch that NCBI did not search (every query in it is invalid): outfmt 15 and 16
// write them with no `query-masking` and a message that ends with "No hits found" (a property of
// the query's batch, and a block holds whole batches; outfmt 5 is compared too). Two all-X records
// of 450 letters after the first record of `queries` (which ends a batch) fill a whole batch of
// `BATCH`, so they sit in a block of their own (the second of four) and in a later block than the
// first query; `-seg yes` gives the real queries a mask to list.
#[test]
fn queries_of_an_unsearched_batch_are_written_by_the_block_that_holds_them() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-unsrch-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let real = query_records();
    let mut text = real[0].clone();
    for index in 0..2 {
        text.push_str(&format!(">allx{index} all X\n{}\n", "X".repeat(450)));
    }
    text.push_str(&real[1..].concat());
    let query = write_file(&dir, "queries.faa", &text);
    let fasta = fixture("MejoMJNV.faa");
    let db = subject_database("unsearched");
    for subject in [
        [OsStr::new("-subject"), fasta.as_os_str()],
        [OsStr::new("-db"), db.as_os_str()],
    ] {
        for spec in ["5", "15", "16"] {
            let mut fmt = outfmt(spec).to_vec();
            fmt.extend(["-seg", "yes"].map(OsString::from));
            for threads in THREADS {
                let what = format!("{:?} outfmt {spec} threads {threads}", subject[0]);
                let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
                assert!(reference.success, "{what}: {}", reference.stderr);
                let report = String::from_utf8_lossy(&reference.stdout);
                // (Outfmt 5 lists no masks.)
                assert_eq!(
                    report.contains("query-masking") || report.contains("query_masking"),
                    spec != "5",
                    "{what}: the searched queries list a mask"
                );
                // The message of a query of the unsearched batch ends with a second "No hits
                // found" (a searched query's has one); outfmt 5 writes the same message for both.
                if spec != "5" {
                    let unsearched = if spec == "15" {
                        r"No hits found \u000ANo hits found"
                    } else {
                        "No hits found &#xa;No hits found"
                    };
                    assert!(report.contains(unsearched), "{what}: an unsearched batch");
                }
                let run = blastp(
                    &query,
                    &subject,
                    threads,
                    &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
                    &os(&fmt),
                );
                assert_same(&run, &reference, true, &what);
            }
        }
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}

// The BLAST archive (outfmt 11) in blocks, on the fixture pair of the frozen `db.sa.bpqb.*` rows
// (`tests/db_search/paja`, 30 queries of 11,940 letters): `db.sa.arch.bp.paja.11` (two NCBI batches,
// two archives) and `db.sa.arch.bp.pajab.11` (`BATCH_SIZE=3000`, several). With `LOSAT_X_BPQBLOCK=80`
// every NCBI batch is a block of its own: the blocks' bytes equal the search of all queries
// (`LOSAT_X_BPQBLOCK=0`) and NCBI's frozen bytes (standard error included, the option warning of
// `-max_target_seqs 2` in the first archive), and `ARCHIVE_FORMAT=bin` gives the same documents
// as ASN.1 binary in blocks and out of them.
#[test]
fn the_archive_of_two_or_more_batches_is_written_by_blocks_as_by_the_search_of_all_queries() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR"));
    let frozen = engine.join("tests/fixtures/db_search");
    // Relative to LOSAT/ (the helper runs there): the archive writes the `-db` name as typed.
    let query = PathBuf::from("tests/db_search/bpqb_q.faa");
    let database = PathBuf::from("tests/db_search/paja");
    let extra: Vec<OsString> = ["-evalue", "0.1", "-max_target_seqs", "2", "-max_hsps", "1"]
        .iter()
        .map(OsString::from)
        .collect();
    let mut fmt = outfmt("11").to_vec();
    fmt.extend(extra.iter().cloned());
    let subject = [OsStr::new("-db"), database.as_os_str()];
    let rows = [
        ("db.sa.arch.bp.paja.11", None),
        ("db.sa.arch.bp.pajab.11", Some(("BATCH_SIZE", "3000"))),
    ];
    for (row, batch) in rows {
        let want = temp_support::expected_losat_bytes(
            std::fs::read(frozen.join(format!("{row}.out"))).unwrap(),
        );
        let want_err = std::fs::read_to_string(frozen.join(format!("{row}.err")))
            .unwrap()
            .in_losat_words();
        for threads in THREADS {
            let what = format!("{row} threads {threads}");
            let mut vars: Vec<(&str, &str)> = batch.into_iter().collect();
            // The -evalue of the helper is the fixture's: the row's own arguments follow.
            let reference_vars: Vec<(&str, &str)> =
                vars.iter().copied().chain([SWITCH_OFF]).collect();
            let reference = blastp(&query, &subject, threads, &reference_vars, &os(&fmt));
            assert!(reference.success, "{what}: {}", reference.stderr);
            assert!(
                reference.stdout == want,
                "{what}: the search of all queries is not NCBI's"
            );
            assert_eq!(reference.stderr, want_err, "{what}: standard error");
            vars.push(("LOSAT_X_BPQBLOCK", "80"));
            let blocks = blastp(&query, &subject, threads, &vars, &os(&fmt));
            assert_same(&blocks, &reference, true, &format!("{what} blocks"));
            assert!(
                blocks.stdout == want,
                "{what}: blocks differ from NCBI's bytes"
            );
            // The binary archive: blocks and search of all queries agree.
            vars.push(("ARCHIVE_FORMAT", "bin"));
            let binary = blastp(&query, &subject, threads, &vars, &os(&fmt));
            vars.retain(|(name, _)| *name != "LOSAT_X_BPQBLOCK");
            let binary_reference = blastp(&query, &subject, threads, &vars, &os(&fmt));
            assert_same(&binary, &binary_reference, true, &format!("{what} binary"));
        }
    }
}

// ---- outfmt 13 and 14 (OF-BPQB3): side files and a master file ----

/// What a run with `-out` left in its directory: the file name and bytes of every regular file, a
/// directory as `<directory>` and a link as `-> target` (a link to `/dev/full` must not be read).
type Files = std::collections::BTreeMap<String, Vec<u8>>;

/// A run of outfmt `spec` (13 or 14) whose `-out` is `<dir>/rep.json` (13) or `<dir>/rep.xml` (14),
/// in a fresh directory `dir` that `prepare` may fill first; the side files are `dir/rep_<n>.json`
/// or `.xml` and the master is `dir/rep.json` / `dir/rep.xml`.
#[allow(clippy::too_many_arguments)]
fn files_run(
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    spec: &str,
    dir: &Path,
    extra: &[&str],
    prepare: &dyn Fn(&Path),
) -> (Run, Files) {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    prepare(dir);
    let extension = if spec == "13" { "json" } else { "xml" };
    let mut args = outfmt(spec).to_vec();
    args.extend([
        OsString::from("-out"),
        dir.join(format!("rep.{extension}")).into_os_string(),
    ]);
    args.extend(extra.iter().map(OsString::from));
    let run = blastp(query, subject, threads, vars, &os(&args));
    let mut files = Files::new();
    for entry in std::fs::read_dir(dir).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().to_string_lossy().into_owned();
        let kind = entry.path().symlink_metadata().unwrap().file_type();
        let bytes = if kind.is_symlink() {
            format!("-> {}", entry.path().read_link().unwrap().display()).into_bytes()
        } else if kind.is_dir() {
            b"<directory>".to_vec()
        } else {
            std::fs::read(entry.path()).unwrap()
        };
        files.insert(name, bytes);
    }
    (run, files)
}

/// Asserts that two runs left the same files, the same status and the same standard error, and
/// that `first` searched in blocks (more searches) when `blocks` is set, else in one search.
fn assert_same_files(
    first: &(Run, Files),
    reference: &(Run, Files),
    blocks: Option<bool>,
    what: &str,
) {
    assert_eq!(first.0.code, reference.0.code, "{what}: the status differs");
    assert_eq!(
        first.0.stderr, reference.0.stderr,
        "{what}: standard error differs"
    );
    let names = |files: &Files| files.keys().cloned().collect::<Vec<_>>();
    assert_eq!(
        names(&first.1),
        names(&reference.1),
        "{what}: the files differ"
    );
    for (name, bytes) in &first.1 {
        assert!(
            *bytes == reference.1[name],
            "{what}: {name} differs ({} bytes, the reference {})",
            bytes.len(),
            reference.1[name].len()
        );
    }
    // The searches of a query set: `blastp_total` lines, or `x_bppfree` lines when the run failed.
    let searches = |run: &Run| run.searches.max(run.frees);
    match blocks {
        Some(true) => assert!(
            searches(&first.0) > searches(&reference.0),
            "{what}: {} searches, the reference {}",
            searches(&first.0),
            searches(&reference.0)
        ),
        Some(false) => assert_eq!(
            searches(&first.0),
            searches(&reference.0),
            "{what}: not in blocks"
        ),
        None => {}
    }
}

/// The reports of 13 and 14 are written serially after each block's search, so the thread count does
/// not reach the side-file code: the cases that look at the files alone run at one thread.
const ONE_THREAD: [u32; 1] = [1];
/// The side file of a report in the second block (queries 27-30) of `bpqb_q.faa` at `LOSAT_X_BPQBLOCK=80`.
#[cfg(target_os = "linux")]
const SECOND_BLOCK: [usize; 1] = [28];
const BLOCK_80: (&str, &str) = ("LOSAT_X_BPQBLOCK", "80");
const NO_PREPARE: &dyn Fn(&Path) = &|_| {};
/// The options of the frozen `db.sa.bpqb.*` rows.
const PAJA_OPTIONS: [&str; 6] = ["-evalue", "0.1", "-max_target_seqs", "2", "-max_hsps", "1"];

fn test_dir(tag: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("losat-bpqblockfiles-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn paja() -> (PathBuf, PathBuf) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    (root.join("bpqb_q.faa"), root.join("paja"))
}

// Outfmt 13 and 14 with `-db`: the 30 queries of `bpqb_q.faa` are two NCBI batches, so with
// `LOSAT_X_BPQBLOCK=80` two blocks (queries 1-26, 27-30) write the master and the 30 side files
// that the search of all queries writes (`LOSAT_X_BPQBLOCK=0`); the default run writes the
// blocks' files, which are compared with the reference's (two searches, 30 side files).
// The reports are written serially after each block's search, so the thread count does not reach
// the side-file code; both thread counts are run here once, for the files to show it.
#[test]
fn outfmt_13_and_14_blocks_write_the_side_files_and_master_of_the_search_of_all_queries() {
    let (query, db) = paja();
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let dir = test_dir("db");
    for spec in ["13", "14"] {
        for threads in THREADS {
            let what = format!("outfmt {spec} threads {threads}");
            let run = |vars: &[(&str, &str)], at: &str| {
                files_run(
                    &query,
                    &subject,
                    threads,
                    vars,
                    spec,
                    &dir.join(at),
                    &PAJA_OPTIONS,
                    NO_PREPARE,
                )
            };
            let reference = run(&[SWITCH_OFF], "ref");
            assert!(reference.0.success, "{what}: {}", reference.0.stderr);
            assert_eq!(
                reference.1.len(),
                31,
                "{what}: the master and 30 side files"
            );
            // The default switch.
            let blocks = run(&[BLOCK_80], "blocks");
            assert_same_files(&blocks, &reference, Some(true), &what);
            assert_eq!(blocks.0.searches, 2, "{what}: blocks");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Outfmt 14 with `-subject` (a FASTA subject file): the last report of a block is held until the
// next report arrives, which is in the next block, and is written as the next number. The default
// run writes the blocks' files, which are compared with the reference's. Outfmt 13 holds a report
// through the same `Xml2Document`, `Xml2Carry` and `FsSideFiles` (the db test above and the cases
// below run both), and the search runs at one thread (the reports are written serially).
#[test]
fn outfmt_13_and_14_with_subject_hold_a_report_across_blocks() {
    let fasta = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), fasta.as_os_str()];
    let dir = test_dir("subject");
    let query = queries(&dir);
    for spec in ["14"] {
        for threads in ONE_THREAD {
            let what = format!("outfmt {spec} threads {threads}");
            let run = |vars: &[(&str, &str)], at: &str| {
                files_run(
                    &query,
                    &subject,
                    threads,
                    vars,
                    spec,
                    &dir.join(at),
                    &[],
                    NO_PREPARE,
                )
            };
            let reference = run(&[BATCH, SWITCH_OFF], "ref");
            assert!(reference.0.success, "{what}: {}", reference.0.stderr);
            // A side file per query of `queries` and the master.
            assert_eq!(reference.1.len(), 5, "{what}: files");
            let blocks = run(&[BATCH, ("LOSAT_X_BPQBLOCK", "1")], "blocks");
            assert_same_files(&blocks, &reference, Some(true), &what);
            assert_eq!(blocks.0.searches, 3, "{what}: blocks");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Outfmt 13 and 14 with taxids and a taxonomy database: the names in the side files and the
// messages on standard error are those of the search of all queries; 9606's name with UTF-8 bytes
// is copied by the JSON side file and cuts the XML2 one (outfmt 14: NCBI's exception on standard
// error, exit status 255, the master file empty), the same with the blocks. Both formats are run
// (names render differently in JSON and XML), at one thread; the default run writes the blocks'
// files.
#[test]
fn outfmt_13_and_14_with_taxids_and_a_taxonomy_database_keep_the_files_and_messages() {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = manifest_dir.join("tests/db_search/bpqb_q.faa");
    let db = manifest_dir.join("tests/db_search/paja_taxid");
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let dir = test_dir("taxdb");
    // (taxonomy database variant, whether the search of all queries completes, whether it writes
    // messages to standard error)
    let cases = [
        (None, true, false),
        (Some("taxdb/good"), true, false),
        (Some("taxdb/bad_magic"), true, true),
        (Some("taxdb_xml2/last_10090_past_end"), true, true),
        (Some("taxdb/high_bytes_utf8"), true, false),
    ];
    for spec in ["13", "14"] {
        for threads in ONE_THREAD {
            for (variant, completes, messages) in cases {
                // The XML2 side file that holds 9606's name is cut: NCBI exits 255 there.
                let cut = variant == Some("taxdb/high_bytes_utf8") && spec == "14";
                let completes = completes && !cut;
                let what = format!("outfmt {spec}, taxdb {variant:?}, threads {threads}");
                let blastdb = variant
                    .map(|variant| manifest_dir.join("tests/seqdb").join(variant))
                    .map(|path| path.to_str().unwrap().to_string());
                let mut vars: Vec<(&str, &str)> = vec![BLOCK_80];
                if let Some(path) = &blastdb {
                    vars.push(("BLASTDB", path));
                }
                let run = |extra_vars: &[(&str, &str)], at: &str| {
                    let mut all = vars.clone();
                    all.extend_from_slice(extra_vars);
                    files_run(
                        &query,
                        &subject,
                        threads,
                        &all,
                        spec,
                        &dir.join(at),
                        &PAJA_OPTIONS,
                        NO_PREPARE,
                    )
                };
                let reference = run(&[SWITCH_OFF], "ref");
                assert_eq!(
                    reference.0.success, completes,
                    "{what}: {}",
                    reference.0.stderr
                );
                assert_eq!(
                    reference.0.stderr.lines().count() > 1,
                    messages || !completes,
                    "{what}: {}",
                    reference.0.stderr
                );
                if completes {
                    assert_eq!(reference.1.len(), 31, "{what}");
                    let blocks = run(&[], "blocks");
                    assert_same_files(&blocks, &reference, Some(true), &what);
                    assert_eq!(blocks.0.searches, 2, "{what}: blocks");
                } else {
                    // The cut side file: the files up to it, the master empty; the blocks write
                    // the same.
                    let blocks = run(&[], "blocks");
                    assert_same_files(&blocks, &reference, None, &what);
                    assert!(reference.1.len() < 31, "{what}: the run stopped");
                }
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `bpqb_q.faa` with an O letter in queries `with_o` (numbers from 1), whose "O characters
/// replaced" warning goes to standard error before the query's report.
fn queries_with_warnings(dir: &Path, with_o: &[usize]) -> PathBuf {
    let text = std::fs::read_to_string(paja().0).unwrap();
    let mut out = String::new();
    let mut number = 0;
    for record in text.split('>').filter(|record| !record.is_empty()) {
        number += 1;
        let (head, body) = record.split_once('\n').unwrap();
        let body = if with_o.contains(&number) {
            body.replacen('L', "O", 2)
        } else {
            body.to_string()
        };
        out.push('>');
        out.push_str(head);
        out.push('\n');
        out.push_str(&body);
    }
    write_file(dir, "q_warn.faa", &out)
}

// A side file that cannot be opened (its name is a directory), in the first block, at the first and
// last query of the second block and at its middle: NCBI stops at that report with "Cannot open
// output file" (status 1), the side files before it stay and the master stays empty. The blocks
// stop at the same report with the same files and the same standard error, where queries after
// the failing one (and one in the first block) have warnings. Outfmt 13 only, at one thread, at the
// first block's first report and at a later block's: outfmt 14 opens its side files through the
// same `FsSideFiles`, and the reports are written serially.
#[test]
fn an_unopenable_side_file_stops_the_blocks_where_it_stops_the_search_of_all_queries() {
    let dir = test_dir("open");
    let query = queries_with_warnings(&dir, &[5, 29, 30]);
    let (_, db) = paja();
    let subject = [OsStr::new("-db"), db.as_os_str()];
    for spec in ["13"] {
        let extension = if spec == "13" { "json" } else { "xml" };
        for threads in ONE_THREAD {
            for n in [1usize, 28] {
                let what = format!("outfmt {spec}, side file {n}, threads {threads}");
                let prepare = |at: &Path| {
                    std::fs::create_dir(at.join(format!("rep_{n}.{extension}"))).unwrap();
                };
                let run = |vars: &[(&str, &str)], at: &str| {
                    files_run(
                        &query,
                        &subject,
                        threads,
                        vars,
                        spec,
                        &dir.join(at),
                        &PAJA_OPTIONS,
                        &prepare,
                    )
                };
                let reference = run(&[SWITCH_OFF], "ref");
                assert_eq!(reference.0.code, Some(1), "{what}: {}", reference.0.stderr);
                assert!(
                    reference
                        .0
                        .stderr
                        .contains("Command line argument error: Cannot open output file"),
                    "{what}: {}",
                    reference.0.stderr
                );
                // The side files before n, the directory and an empty master.
                assert_eq!(reference.1.len(), n + 1, "{what}");
                assert!(
                    reference.1[&format!("rep.{extension}")].is_empty(),
                    "{what}: the master is not empty"
                );
                assert_eq!(
                    reference.1[&format!("rep_{n}.{extension}")],
                    b"<directory>",
                    "{what}"
                );
                let blocks = run(&[BLOCK_80], "blocks");
                // A failure in the first block (26 queries) is reached by its search alone.
                assert_same_files(&blocks, &reference, (n > 26).then_some(true), &what);
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// A side file that is a link to `/dev/full`, in the second block: the write fails
// after the file was opened. As NCBI's (line RG item T6a), a document that the file's buffer writes
// before its end fails there (802.5 `write fault`): the run stops with an empty master; one that
// the buffer holds to its end fails at its last flush and the run goes on. Both end with
// `BLAST failed to write output`, status 6, where NCBI's end with status 0 (the Owner's decision
// RGCUT-1, 2026-12-04; line RG-T item W2c). The blocks do
// the same at the same report with the same files. Outfmt 14 only, at one thread, in the second block (the first block's
// stop is that of the test above, and outfmt 13 writes through the same `FsSideFiles`).
// Linux only: macOS has no `/dev/full`, so the link cannot be opened and the run ends with status 1.
#[cfg(target_os = "linux")]
#[test]
fn a_side_file_that_cannot_be_written_stops_the_blocks_where_it_stops_the_search_of_all_queries() {
    let dir = test_dir("full");
    let query = queries_with_warnings(&dir, &[5, 29, 30]);
    let (_, db) = paja();
    let subject = [OsStr::new("-db"), db.as_os_str()];
    for spec in ["14"] {
        let extension = if spec == "13" { "json" } else { "xml" };
        for threads in ONE_THREAD {
            for n in SECOND_BLOCK {
                let what = format!("outfmt {spec}, side file {n}, threads {threads}");
                let prepare = |at: &Path| {
                    std::os::unix::fs::symlink(
                        "/dev/full",
                        at.join(format!("rep_{n}.{extension}")),
                    )
                    .unwrap();
                };
                let run = |vars: &[(&str, &str)], at: &str| {
                    files_run(
                        &query,
                        &subject,
                        threads,
                        vars,
                        spec,
                        &dir.join(at),
                        &PAJA_OPTIONS,
                        &prepare,
                    )
                };
                let reference = run(&[SWITCH_OFF], "ref");
                assert_eq!(reference.0.code, Some(6), "{what}: {}", reference.0.stderr);
                assert!(
                    reference
                        .0
                        .stderr
                        .ends_with("BLAST failed to write output\n"),
                    "{what}: {}",
                    reference.0.stderr
                );
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    reference.0.stderr.contains(&*losat::wording::losat_text(
                        "Error: (802.5) [blastp] CObjectOStream: error at byte "
                    )),
                    "{what}: {}",
                    reference.0.stderr
                );
                if reference
                    .0
                    .stderr
                    .contains(": stack is empty: write fault\n")
                {
                    assert_eq!(reference.1.len(), n + 1, "{what}");
                    assert!(
                        reference.1[&format!("rep.{extension}")].is_empty(),
                        "{what}"
                    );
                }
                let blocks = run(&[BLOCK_80], "blocks");
                // A failure in the first block (26 queries) is reached by its search alone.
                assert_same_files(&blocks, &reference, (n > 26).then_some(true), &what);
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Queries without a hit and an empty query file: the blocks write what the search of all queries
// writes (a side file per query, even one without hits; for an empty query file the plan is not
// taken and the master lists nothing). Both formats and both inputs, at one thread; the default
// run writes the files, which are compared with the reference's, in one search.
#[test]
fn outfmt_13_and_14_without_hits_and_without_queries_are_unchanged() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let (_, db) = paja();
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let dir = test_dir("nohit");
    for spec in ["13", "14"] {
        for name in ["nohit.faa", "empty.faa"] {
            let query = root.join(name);
            for threads in ONE_THREAD {
                let what = format!("outfmt {spec}, {name}, threads {threads}");
                let run = |vars: &[(&str, &str)], at: &str| {
                    files_run(
                        &query,
                        &subject,
                        threads,
                        vars,
                        spec,
                        &dir.join(at),
                        &PAJA_OPTIONS,
                        NO_PREPARE,
                    )
                };
                let reference = run(&[SWITCH_OFF], "ref");
                let run = run(&[BLOCK_80], "default");
                // One block or no query: the search of all queries, in one search, so that the
                // plan of blocks is not taken.
                assert_same_files(&run, &reference, Some(false), &what);
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// The frozen NCBI rows `db.sa.bpqb.{13,14,taxdb.13,taxdb.14}` (`tests/db_search_manifest/blastp.tsv`; the
// last two have a taxonomy database on `BLASTDB`): 30 queries are one block at the default
// `LOSAT_X_BPQBLOCK`, so with `LOSAT_X_BPQBLOCK=1` the two blocks (one per NCBI batch) must write the
// master and the 30 side files that NCBI froze, and its standard error, at one thread (the reports
// are written serially, so the thread count does not reach the files).
#[test]
fn the_frozen_ncbi_rows_of_outfmt_13_and_14_are_written_by_two_blocks() {
    let manifest = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search_manifest/blastp.tsv"),
    )
    .unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (id, db, query, extra, format) = (
        column("row_id"),
        column("db"),
        column("query"),
        column("extra_args"),
        column("outfmt"),
    );
    let frozen = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/db_search");
    let dir = test_dir("frozen");
    let mut rows = 0;
    for line in lines.filter(|line| line.starts_with("db.sa.bpqb.")) {
        let cells: Vec<&str> = line.split('\t').collect();
        if !matches!(cells[format], "13" | "14") {
            continue;
        }
        let (row, spec) = (cells[id], cells[format]);
        let extension = if spec == "13" { "json" } else { "xml" };
        let expected_err = std::fs::read_to_string(frozen.join(format!("{row}.err")))
            .unwrap_or_default()
            .in_losat_words();
        let (variables, arguments): (Vec<&str>, Vec<&str>) = cells[extra]
            .split_whitespace()
            .partition(|token| token.starts_with("BLASTDB="));
        // The side files are `<row>.out_<n>.<ext>` next to the master `<row>.out`.
        let mut expected: Vec<(String, Vec<u8>)> = vec![(
            format!("{row}.out"),
            temp_support::expected_losat_bytes(
                std::fs::read(frozen.join(format!("{row}.out"))).unwrap(),
            ),
        )];
        for n in 1.. {
            let name = format!("{row}.out_{n}.{extension}");
            match std::fs::read(frozen.join(&name)) {
                Ok(bytes) => expected.push((name, temp_support::expected_losat_bytes(bytes))),
                Err(_) => break,
            }
        }
        assert_eq!(expected.len(), 31, "{row}");
        for threads in ONE_THREAD {
            let what = format!("{row} threads {threads}");
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let out = dir.join(format!("{row}.out"));
            let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
            for (name, _) in std::env::vars_os() {
                let text = name.to_string_lossy();
                if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
                    || text == "BATCH_SIZE"
                    || text.starts_with("NCBI")
                    || text.starts_with("BLAST")
                {
                    command.env_remove(name);
                }
            }
            // No `~/.ncbirc` names a taxonomy database or a BLASTDB.
            let _files = run_files(&mut command);
            for variable in &variables {
                command.env("BLASTDB", variable.trim_start_matches("BLASTDB="));
            }
            let output = command
                .current_dir(env!("CARGO_MANIFEST_DIR"))
                .arg("blastp")
                .args(["-db", cells[db], "-query", cells[query]])
                .args(&arguments)
                .args(["-outfmt", spec, "-out"])
                .arg(&out)
                .args(["-num_threads", &threads.to_string()])
                .env("LOSAT_TIMING", "1")
                .env("LOSAT_X_BPQBLOCK", "1")
                .output()
                .expect("run LOSAT");
            let all = String::from_utf8_lossy(&output.stderr).into_owned();
            let searches = all
                .lines()
                .filter(|line| line.starts_with("[TIMING] blastp_total:"))
                .count();
            let stderr: String = all
                .split_inclusive('\n')
                .filter(|line| !line.starts_with("[TIMING]"))
                .collect();
            assert!(output.status.success(), "{what}: {stderr}");
            assert!(searches >= 2, "{what}: {searches} searches, not in blocks");
            assert!(output.stdout.is_empty(), "{what}: standard output");
            assert_eq!(stderr, expected_err, "{what}: standard error differs");
            for (name, bytes) in &expected {
                // `<row>.out_<n>.<ext>` is written as `<row>.out_<n>.<ext>` next to `-out`.
                let written = std::fs::read(dir.join(name)).unwrap_or_default();
                assert!(written == *bytes, "{what}: {name} differs from NCBI's");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 4);
    std::fs::remove_dir_all(&dir).unwrap();
}

// The queries are read before the first block, so a side file that has the name of the query file
// (`rep_1.json` for `-out rep.json`) truncates it only after it was read: the blocks write what the
// search of all queries writes.
#[test]
fn a_side_file_named_like_the_query_file_changes_nothing() {
    let (query, db) = paja();
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let dir = test_dir("alias");
    let text = std::fs::read(&query).unwrap();
    let prepare = |at: &Path| std::fs::write(at.join("rep_1.json"), &text).unwrap();
    let run = |vars: &[(&str, &str)], at: &str| {
        let at = dir.join(at);
        let (run, files) = files_run(
            &at.join("rep_1.json"),
            &subject,
            1,
            vars,
            "13",
            &at,
            &PAJA_OPTIONS,
            &prepare,
        );
        (run, files)
    };
    let reference = run(&[SWITCH_OFF], "ref");
    assert!(reference.0.success, "{}", reference.0.stderr);
    let blocks = run(&[BLOCK_80], "blocks");
    assert_same_files(&blocks, &reference, Some(true), "side file 1 is the query");
    std::fs::remove_dir_all(&dir).unwrap();
}

// Decision X-98-1, NCBI's failure of a later batch (`ErrorAfterBatchReports`): a `-dbsize` that
// only the last query's effective search space passes NCBI's `Int8` with (a query of three
// copies of the others, `call_setup::overflow_failure`) fails that query's batch after the
// reports of the batches before. The block search takes the run back to the failing block's start
// (`BlastpDatabase::run_mark`), searches its batches before the failed one again and writes the
// failure: the status, the report and standard error (each message once) are those of the search
// of all queries, and the run is searched in more than one block. Outfmt 6 and 7 (whose comment
// lines count the queries) at one thread, outfmt 7 at four.
#[test]
fn a_later_batch_failure_writes_the_bytes_of_the_search_of_all_queries() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-late-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let records = query_records();
    let letters: String = records
        .iter()
        .flat_map(|record| record.lines().skip(1))
        .collect();
    let long = format!(">long three copies\n{}\n", letters.repeat(3));
    let query = write_file(&dir, "late.faa", &(records.concat() + &long));
    let dbsize = (i64::MAX as f64 / (1.5 * letters.len() as f64)) as i64;
    let db = dir.join("mejo");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(fixture("MejoMJNV.faa"))
        .args(["-dbtype", "prot"])
        .arg("-out")
        .arg(&db)
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(output.status.success());
    let dbsize = OsString::from(dbsize.to_string());
    let subject = [
        OsStr::new("-db"),
        db.as_os_str(),
        OsStr::new("-dbsize"),
        dbsize.as_os_str(),
    ];
    // Blocks of one batch, and of 1,200 letters, where the failing batch comes after another
    // batch of its block, which is searched again. The batches of `BATCH` are [BDT62581.1],
    // [BDT62582.1, BDT62583.1], [BDT62584.1] and [long] (698, 897, 944 and 7,617 letters); a block
    // closes at the first batch end where it reaches 1,200 letters (`x_query_blocks`; its word
    // count, of about 10,000 letters, stays below the floor of 2^22), so the blocks are the first
    // two batches (1,595 letters) and the last two. The failed call ends before its search (an
    // overflow of the call's setup) and writes no `blastp_total` line: the run searches three
    // query sets in blocks of one batch (the first three batches) and two in blocks of 1,200
    // letters (the first block, then BDT62584.1's batch again).
    for (spec, threads, block, searches) in [
        ("6", 1, "1", 3),
        ("7", 1, "1", 3),
        ("7", 4, "1", 3),
        ("6", 1, "1200", 2),
    ] {
        let fmt = outfmt(spec);
        let what = format!("outfmt {spec}, threads {threads}, blocks of {block}");
        let reference = blastp(&query, &subject, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(
            !reference.success && !reference.stdout.is_empty(),
            "{what}: the last batch fails after the reports before it: {}",
            reference.stderr
        );
        let run = blastp(
            &query,
            &subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", block)],
            &os(&fmt),
        );
        assert_eq!(run.code, reference.code, "{what}: the status differs");
        assert_same_outcome(&run, &reference, true, &what);
        assert_eq!(run.searches, searches, "{what}: the searched query sets");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Line RG-X item BP-MANYQ-MEM: a database with parsed Seq-ids (`makeblastdb -parse_seqids`, whose
// reports read the subjects' Seq-ids and definition lines) is searched in blocks, each block's
// call checking the subjects it reports before its own first byte; before, such a `-db` search
// took the search of all queries (a pass over all headers). The blocks write the bytes of the
// search of all queries: the queries of `queries` and BDT62581.1 again last, so its subject is
// reported in the first block and in the last; outfmt 0, 5, 7, 11, 15, 16, a custom tabular
// report of the definition lines' fields, 13 and 14 (side files and master); one case per path
// (CI time) in blocks of one batch or in two blocks at one or four threads, and the block search
// at eight threads writes what it writes at one.
#[test]
fn a_database_with_parsed_seqids_is_searched_in_blocks_as_in_one_search() {
    let db = subject_database_with("parsed", &["-parse_seqids"]);
    let dir = db.parent().unwrap().to_path_buf();
    let mut records = query_records();
    records.push(records[0].clone());
    let query = write_file(&dir, "again.faa", &records.concat());
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    // (outfmt, threads, block letters)
    let cases = [
        ("0", 1, "1"),
        ("0", 4, TWO_BLOCKS),
        ("5", 4, "1"),
        ("7", 1, TWO_BLOCKS),
        (
            "6 qseqid sseqid sallseqid sacc sallacc stitle salltitles evalue bitscore",
            4,
            "1",
        ),
        ("11", 1, TWO_BLOCKS),
        ("15", 1, "1"),
        ("16", 4, TWO_BLOCKS),
    ];
    for (spec, threads, letters) in cases {
        let fmt = outfmt(spec);
        let what = format!("parsed -db outfmt {spec} threads {threads} blocks of {letters}");
        let reference = blastp(&query, &with_db, threads, &[BATCH, SWITCH_OFF], &os(&fmt));
        assert!(
            !reference.stdout.is_empty(),
            "{what}: the fixture pair has a report"
        );
        assert!(
            reference.stdout.windows(3).any(|bytes| bytes == b"BDT"),
            "{what}: the report names the parsed Seq-ids"
        );
        let run = blastp(&query, &with_db, threads, &block_vars(letters), &os(&fmt));
        assert_same(&run, &reference, true, &what);
    }
    let fmt = outfmt("0");
    let one = blastp(&query, &with_db, 1, &block_vars("1"), &os(&fmt));
    let eight = blastp(&query, &with_db, 8, &block_vars("1"), &os(&fmt));
    assert_same(
        &eight,
        &one,
        false,
        "parsed -db outfmt 0 in blocks: 8 threads",
    );
    for spec in ["13", "14"] {
        let run = |vars: &[(&str, &str)], at: &str| {
            let at = dir.join(format!("files{spec}{at}"));
            files_run(&query, &with_db, 1, vars, spec, &at, &[], NO_PREPARE)
        };
        let reference = run(&[BATCH, SWITCH_OFF], "ref");
        assert!(reference.0.success, "{}", reference.0.stderr);
        let blocks = run(&block_vars("1"), "blocks");
        let what = format!("parsed -db outfmt {spec}");
        assert_same_files(&blocks, &reference, Some(true), &what);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// A `-parse_deflines` self-search of a database with parsed Seq-ids: the queries are the first six
// records of the database's own FASTA, so each query's parsed Seq-id is a reported subject's (the
// queries' ids that the reports and their checks read, `refuse_display_ids_of_queries`), in blocks
// of one batch as in one search; outfmt 0, 5, 6 and a custom outfmt 7 of the query's and the
// subject's ids, at one and four threads.
#[test]
fn a_parse_deflines_self_search_of_a_parsed_database_is_searched_in_blocks_as_in_one_search() {
    let db = subject_database_with("self", &["-parse_seqids"]);
    let dir = db.parent().unwrap().to_path_buf();
    let text = std::fs::read_to_string(fixture("MejoMJNV.faa")).unwrap();
    let records: String = text
        .split('>')
        .filter(|record| !record.is_empty())
        .take(6)
        .map(|record| format!(">{record}"))
        .collect();
    let query = write_file(&dir, "self.faa", &records);
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    for (spec, threads) in [
        ("0", 1),
        ("5", 4),
        ("6", 1),
        ("7 qseqid qacc sseqid sacc evalue bitscore", 4),
    ] {
        let mut args = outfmt(spec).to_vec();
        args.push(OsString::from("-parse_deflines"));
        let what = format!("-parse_deflines self-search outfmt {spec} threads {threads}");
        let reference = blastp(&query, &with_db, threads, &[BATCH, SWITCH_OFF], &os(&args));
        assert!(
            !reference.stdout.is_empty(),
            "{what}: every query hits itself"
        );
        let run = blastp(&query, &with_db, threads, &block_vars("1"), &os(&args));
        assert_same(&run, &reference, true, &what);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Line RG-X item BP-MANYQ-MEM (audit of PR #2201, 2026-12-23, "blastp-fast with parsed Seq-ids"):
// `-task blastp-fast` at word sizes 5, 6 and 7 with a database of parsed Seq-ids, searched in
// blocks, writes the bytes of the search of all queries: a self-search of the first nine records
// of the database's FASTA (one batch each, `BATCH_SIZE=1`) in nine blocks at one thread and in two
// blocks (of 4,000 letters: the first eight records, 6,720 letters, then the last, 926) at two;
// outfmt 6, and outfmt 0 (its descriptions of the parsed Seq-ids) at word size 6.
#[test]
fn blastp_fast_with_parsed_seqids_is_searched_in_blocks_as_in_one_search() {
    let db = subject_database_with("fast", &["-parse_seqids"]);
    let dir = db.parent().unwrap().to_path_buf();
    let text = std::fs::read_to_string(fixture("MejoMJNV.faa")).unwrap();
    let records: String = text
        .split('>')
        .filter(|record| !record.is_empty())
        .take(9)
        .map(|record| format!(">{record}"))
        .collect();
    let query = write_file(&dir, "fast.faa", &records);
    let with_db = [OsStr::new("-db"), db.as_os_str()];
    const ONE_EACH: (&str, &str) = ("BATCH_SIZE", "1");
    // (word size, outfmt, threads, block letters, blocks)
    let cases = [
        ("5", "6", 1, "1", 9),
        ("5", "6", 2, "4000", 2),
        ("6", "6", 1, "1", 9),
        ("6", "0", 2, "4000", 2),
        ("7", "6", 1, "1", 9),
        ("7", "6", 2, "4000", 2),
    ];
    for (word_size, spec, threads, letters, blocks) in cases {
        let mut args = outfmt(spec).to_vec();
        args.extend(["-task", "blastp-fast", "-word_size", word_size].map(OsString::from));
        let what = format!(
            "blastp-fast -word_size {word_size} parsed -db outfmt {spec} threads {threads} \
             blocks of {letters}"
        );
        let reference = blastp(
            &query,
            &with_db,
            threads,
            &[ONE_EACH, SWITCH_OFF],
            &os(&args),
        );
        assert!(
            reference.stdout.windows(3).any(|bytes| bytes == b"BDT"),
            "{what}: the report names the parsed Seq-ids: {}",
            reference.stderr
        );
        let run = blastp(
            &query,
            &with_db,
            threads,
            &[ONE_EACH, ("LOSAT_X_BPQBLOCK", letters)],
            &os(&args),
        );
        assert_same(&run, &reference, true, &what);
        assert_eq!(run.searches, blocks, "{what}: blocks");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A query of `tests/db_search/tchar/tc_big_p` (the audit of PR #2201, `in/a_small.faa`) whose
/// only hit is OID 258, whose title is clean.
const QS4: &str =
    "IAWVNEHKHMIMYMRLIMYCDHREEMIKREYVPRCVQNECQYFDQDMSLMQQRGIEFGNIPVELPIAMTYICFDVRHNCN";

// Audit A of PR #2201 (2026-12-23; exit 0 -> 1 at the defaults): with `-db tc_big_p` a block
// reports only OID 258, whose title is clean, and a later block's batch reports OID 2, whose title
// holds a byte 0xff (the first title that posts), and OID 258, which share slot 2 of NCBI's cache
// of 256 released header blobs. The prefetch of the earlier block released OID 258 into that cache
// before the first title that posts, which the model of the cache meets as the prefetch of any
// batch (`seqdb::SeqDb::prefetch_blobs`): it is known to be held (`seqdb::BlobCache`), as in
// the search of all queries, which ends well, as NCBI does. The blocks write its bytes: queries qs4
// (OID 258) and qsu2 (OIDs 2 and 258) in blocks of one batch of 50 letters, outfmt 5 (whose
// formatter's scope holds every load to the run's end), outfmt 6, a custom outfmt 6 of the titles
// and outfmt 0; and at the defaults (no variable: blocks of 50,000 letters,
// batches of 10,000), 625 copies of qs4 (five batches, the first block) then qsu2, outfmt 6.
#[test]
fn a_subject_released_before_the_first_title_that_posts_is_known_to_the_blocks() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-aud-a-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let qsu2 = format!(
        ">qsu2 cee dee\nKMPYVDCETQYISITQHYDTPYSEPFPTTLVSTKAFCDGNFEQGKQHHWLCLEKRPPTFQLHCLYEPDLMVIGEFEVVVH\
         {QS4}\n"
    );
    let small = write_file(&dir, "a_small.faa", &format!(">qs4\n{QS4}\n{qsu2}"));
    let copies: String = (0..625).map(|copy| format!(">c{copy}\n{QS4}\n")).collect();
    let default = write_file(&dir, "a_default.faa", &(copies + &qsu2));
    let db = [
        OsStr::new("-db"),
        OsStr::new("tests/db_search/tchar/tc_big_p"),
    ];
    let evalue = ["-evalue", "1e-10"].map(OsString::from);
    const BATCH_50: (&str, &str) = ("BATCH_SIZE", "50");
    let cases: [(&Path, &str, &[(&str, &str)], &[(&str, &str)]); 5] = [
        (
            &small,
            "5",
            &[BATCH_50, ("LOSAT_X_BPQBLOCK", "1")],
            &[BATCH_50, SWITCH_OFF],
        ),
        (
            &small,
            "6",
            &[BATCH_50, ("LOSAT_X_BPQBLOCK", "1")],
            &[BATCH_50, SWITCH_OFF],
        ),
        (
            &small,
            "6 qseqid sseqid stitle",
            &[BATCH_50, ("LOSAT_X_BPQBLOCK", "1")],
            &[BATCH_50, SWITCH_OFF],
        ),
        (
            &small,
            "0",
            &[BATCH_50, ("LOSAT_X_BPQBLOCK", "1")],
            &[BATCH_50, SWITCH_OFF],
        ),
        (&default, "6", &[], &[SWITCH_OFF]),
    ];
    for (query, spec, vars, reference_vars) in cases {
        let mut args = outfmt(spec).to_vec();
        args.extend(evalue.iter().cloned());
        let what = format!("{} outfmt {spec}", query.display());
        let reference = blastp(query, &db, 1, reference_vars, &os(&args));
        assert!(
            !reference.stdout.is_empty(),
            "{what}: the queries have hits: {}",
            reference.stderr
        );
        let run = blastp(query, &db, 1, vars, &os(&args));
        assert_same(&run, &reference, true, &what);
        assert_eq!(run.searches, 2, "{what}: blocks");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Audit B of PR #2201 (2026-12-23; a warning from a query never reached): with three databases
// (`multidb/pa`, `ids/noacc_v5`, `t5/pdo5_same`) the prefetch of a batch fails (exit 2), and a
// batch after it in the same block reads a UTF8String title. The failure names its batch and the
// batch of a UTF8String read in the run's numbering (`ErrorAfterBatchReports::in_run_from`), so
// the blocks write NCBI's messages of the queries before the failure only, as the search of all
// queries: the status, stdout and stderr of `=0`. Queries `in/b_small.faa` of the audit, a batch
// each, in blocks of 200 letters (two queries each), outfmt 6 and 5.
#[test]
fn a_failed_block_batch_writes_no_message_of_a_later_query() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-aud-b-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    const G: &str =
        "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLH\
                     MSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    const F: &str =
        "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSAL\
                     SDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";
    const U: &str =
        "CFNKPDIMGHQNASQQWTCNQRLIYDMMFPYWDRQCFYQAWTSMSRYIFVGNPAVKTCVRKVRHFYKVALDRGMIWIRNMTAKSW\
                     PLQKGQCMQENRSRSYGRATHGHCDEIENFTTYIL";
    let query = write_file(
        &dir,
        "b_small.faa",
        &format!(">g1\n{G}\n>g2\n{G}\n>f3\n{F}\n>u4\n{U}\n"),
    );
    let db = [
        OsStr::new("-db"),
        OsStr::new(
            "tests/db_search/multidb/pa tests/db_search/ids/noacc_v5 tests/db_search/t5/pdo5_same",
        ),
    ];
    const ONE_EACH: (&str, &str) = ("BATCH_SIZE", "1");
    for spec in ["6", "5"] {
        let mut args = outfmt(spec).to_vec();
        args.extend(["-evalue", "1e-10"].map(OsString::from));
        let what = format!("audit B outfmt {spec}");
        let reference = blastp(&query, &db, 1, &[ONE_EACH, SWITCH_OFF], &os(&args));
        assert_eq!(
            reference.code,
            Some(2),
            "{what}: the prefetch fails: {}",
            reference.stderr
        );
        let run = blastp(
            &query,
            &db,
            1,
            &[ONE_EACH, ("LOSAT_X_BPQBLOCK", "200")],
            &os(&args),
        );
        assert_eq!(
            run.code, reference.code,
            "{what}: the status differs: {}",
            run.stderr
        );
        assert!(run.stdout == reference.stdout, "{what}: the output differs");
        assert_eq!(
            run.stderr, reference.stderr,
            "{what}: standard error differs"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// Review 4 of PR #2201, H5: LOSAT refuses a batch of a later block (the search space of 3,000
// letters with `-dbsize 6100000000000000` is past `Int8`), so the block's batches before it are
// searched again, and with them the taxonomy database is opened again. NCBI writes the text of
// opening one with a wrong magic number once a run, and so do the blocks, as the search of all
// queries (queries N have no hits; A is the first to open it). One to three queries a block.
#[test]
fn a_block_searched_again_writes_the_text_of_opening_the_taxonomy_database_once() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-magic-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // Letters without a hit in `tm_psi` (a linear congruential generator).
    let letters = |seed: u32, len: usize| -> String {
        let mut state = seed;
        std::iter::repeat_with(|| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACDEFGHIKLMNPQRSTVWY"[(state >> 16) as usize % 20])
        })
        .take(len)
        .collect()
    };
    // The first 60 letters of the query q1 of `tm_psi_q.faa`, which `tm_psi` holds.
    let hit = "MNQDKEFGQDAYVPTEFFDNGDCRSWSFHGWHTYDTLKGWIYECMPHEKRKEWAFLNAWH".to_owned();
    let db = [OsStr::new("-db"), OsStr::new("tests/db_search/tm_psi")];
    let mut args = outfmt("6 qseqid sseqid sscinames").to_vec();
    args.extend(["-evalue", "1e-10", "-dbsize", "6100000000000000"].map(OsString::from));
    for order in ["NNAL", "NNNAL", "NNNNAL"] {
        let records: String = (1u32..)
            .zip(order.chars())
            .map(|(number, kind)| {
                let record = match kind {
                    'A' => hit.clone(),
                    'L' => letters(number, 3000),
                    _ => letters(number, 60),
                };
                format!(">q{number}\n{record}\n")
            })
            .collect();
        let query = write_file(&dir, "q.faa", &records);
        let run = |block: &str| {
            let vars = [
                ("BATCH_SIZE", "1"),
                ("BLASTDB", "tests/seqdb/taxdb/bad_magic"),
                ("LOSAT_X_BPQBLOCK", block),
            ];
            blastp(&query, &db, 1, &vars, &os(&args))
        };
        let reference = run("0");
        assert!(!reference.success, "{order}: the search space overflows");
        assert!(!reference.stdout.is_empty(), "{order}: A is reported");
        for block in ["1", "61", "121"] {
            let blocks = run(block);
            let what = format!("{order}, LOSAT_X_BPQBLOCK={block}: {}", blocks.stderr);
            assert_eq!(blocks.code, reference.code, "{what}");
            assert!(blocks.stdout == reference.stdout, "{what}");
            assert_eq!(blocks.stderr, reference.stderr, "{what}");
            let opened = blocks.stderr.matches("wrong magic number").count();
            assert_eq!(opened, 1, "{what}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The multi-batch blastp rows (`BATCH_SIZE`) where blocks of one batch (`LOSAT_X_BPQBLOCK=1`)
/// wrote other bytes than the search of all queries before review 1 of PR #2201 (line RG-X item
/// BP-MANYQ-MEM, F1 and F2) or after its first fix (fix round 1, the probe on ws of f4273493cc:
/// `db.o4b2_10.bp.pshare.6qe.b1`), and whose blocks write the bytes of the search of all queries,
/// with their manifest files: the run record of the blocks before (NCBI's data loader `m_Ids`,
/// outfmt 5's run scope, the loads before a prefetch stop) and the run's numbering of the found
/// queries (X7). Every blastp row with `BATCH_SIZE` (454 at this writing) is the probe that found
/// them; it runs on ws through `db_search_fixtures.check_row`, its debug runs being too long for CI.
/// The last row is not of that probe: its second batch loads, after the title that posts, a subject
/// that NCBI's data source may still hold from the first batch (`seqdb::BlobCache`).
const PROBE_ROWS: [(&str, &str); 24] = [
    ("blastp.hlb.tsv", "db.hlb.bp.o3.b1.0"),
    ("blastp.hr2.tsv", "db.hr2.bp.f1.0"),
    ("blastp.ldo.tsv", "db.ldo.bp.query2.5"),
    ("blastp.o4b2_10.tsv", "db.o4b2_10.bp.pshare.6qe.b1"),
    ("blastp.x7.tsv", "db.x7.bp.qid2.b1.f5.reject"),
    ("blastp.x7.tsv", "db.x7.bp.b2.bs1.f6.reject"),
    ("blastp.x7.tsv", "db.x7.bp.case2.b1.f6.reject"),
    ("blastp.x7.tsv", "db.x7.bp.tax.b1.f5.reject"),
    ("blastp.x7.tsv", "db.x7.bp.tax.n2.f5"),
    ("blastp.tchar.tsv", "db.tchar.blastp.slot.6t"),
    // Rows that LOSAT refused in a later block until line RG-ID item S1 (`X_98_1_ROWS`), for the
    // posts of a short `taxdb.btd` alone.
    ("blastp.bptg.tsv", "db.bptg.pc.q1A.b1"),
    ("blastp.bptg.tsv", "db.bptg.cp.q1A.b1"),
    ("blastp.bptg.tsv", "db.bptg.pc.q1B.b1"),
    ("blastp.bptg.tsv", "db.bptg.cp.q1B.b1"),
    ("blastp.bptg.tsv", "db.bptg.pc.q1C.b1"),
    ("blastp.bptg.tsv", "db.bptg.cp.q1C.b1"),
    ("blastp.bptg.tsv", "db.bptg.pbc.q1B.b1"),
    ("blastp.pfb.tsv", "db.pfb.bp.h2.6"),
    ("blastp.pfb.tsv", "db.pfb.bp.h2ctl.6"),
    ("blastp.tsv", "db.tm.bp.cachegi.q2b1.6"),
    ("blastp.tsv", "db.tm.bp.cachegi.q2b1.lim0.6"),
    ("blastp.tsv", "db.tm.bp.gi21.q2b1.6"),
    ("blastp.o4b2_10.tsv", "db.o4b2_10.bp.pslotscope.b1.5"),
    ("blastp.tchar.tsv", "db.tchar.blastp.h1.vol.r6t"),
];

/// The rejection rows of the same probe whose blocks of one batch write, by decision X-98-1, the
/// reports and messages of the blocks before the refusing block, where the search of all queries
/// refuses before its first byte (review 1 of PR #2201, "X-98-1 visible change", and the rows whose
/// refusal the first fix of F1 brought back in a later block, or the run's record of how the
/// scopes of the blocks before find a reported subject, `BlastpDatabase::finds_after_calls`, or
/// of what their loads gave it, `BlastpDatabase::shown_after_calls`, or of the subjects that the
/// prefetches of the blocks before released into NCBI's cache of released blobs,
/// `seqdb::BlobCache`), with the number of the row's query records before the refusing batch: the
/// search of all queries of those records alone writes the blocks' reports and messages (the
/// probe of review 2 of PR #2201, `x981.py`).
const X_98_1_ROWS: [(&str, &str, usize); 8] = [
    ("blastp.hr2.tsv", "db.hr2.bp.gmi3.b1.6.reject", 2),
    ("blastp.ldo.tsv", "db.ldo.bp.loaded.6", 1),
    ("blastp.ldo.tsv", "db.ldo.bp.offread.6", 1),
    ("blastp.pfo.tsv", "db.pfo.bp.xml.scope.21.5", 1),
    ("blastp.pfo.tsv", "db.pfo.bp.xml.held.weak.b1.5", 1),
    ("blastp.pfo.tsv", "db.pfo.bp.xml.held.type.b1.5", 1),
    ("blastp.tchar.tsv", "db.tchar.blastp.fam.aba.r6t", 2),
    ("blastp.tchar.tsv", "db.tchar.blastp.slot.r6t", 2),
];

// The rows of `PROBE_ROWS` and `X_98_1_ROWS` in blocks of one batch (`LOSAT_X_BPQBLOCK=1`) and in
// the search of all queries (`=0`, which `db_search_fixtures.py check` compares with the rows'
// expectations on ws), at one thread: each run exits with the row's status. A row of `PROBE_ROWS`
// writes in blocks the stdout and stderr of the search of all queries, and a row of kind `ncbi`
// also NCBI's frozen stdout and stderr. A row of `X_98_1_ROWS` writes in blocks the stdout of the
// search of all queries of its query records before the refusing batch (`=0`, which ends well;
// outfmt 5 without the XML end that the refusal leaves unwritten), and the stderr of that search
// followed by the refusal of the search of all queries.
#[test]
fn blocks_of_one_batch_write_the_multi_batch_rows_as_the_search_of_all_queries() {
    let probe = PROBE_ROWS
        .iter()
        .map(|&(manifest, row_id)| (manifest, row_id, None));
    let x_98_1 = X_98_1_ROWS
        .iter()
        .map(|&(manifest, row_id, before)| (manifest, row_id, Some(before)));
    let dir = std::env::temp_dir().join(format!("losat-bpqblockfmt-x981-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (manifest, row_id, x_98_1) in probe.chain(x_98_1) {
        let row = manifest_row(manifest, row_id);
        let all = row_run(&row, 1, &[SWITCH_OFF]);
        let blocks = row_run(&row, 1, &[("LOSAT_X_BPQBLOCK", "1")]);
        let stderr =
            |run: &(Option<i32>, Vec<u8>, Vec<u8>)| String::from_utf8_lossy(&run.2).into_owned();
        assert_eq!(all.0, Some(row.rc), "{row_id} =0: {}", stderr(&all));
        assert_eq!(blocks.0, Some(row.rc), "{row_id} =1: {}", stderr(&blocks));
        if let Some(before) = x_98_1 {
            // `=0` of the query records before the refusing batch (the row's other words and
            // variables unchanged), which ends well.
            let records =
                std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(&row.query)).unwrap();
            let starts: Vec<usize> = (0..records.len())
                .filter(|&at| records[at] == b'>' && (at == 0 || records[at - 1] == b'\n'))
                .collect();
            assert!(
                starts.len() > before,
                "{row_id}: records after the {before} before"
            );
            let query = dir.join(format!("{row_id}.faa"));
            std::fs::write(&query, &records[..starts[before]]).unwrap();
            let prefix_row = manifest_support::ManifestRow {
                query: query.display().to_string(),
                ..row.clone()
            };
            let prefix = row_run(&prefix_row, 1, &[SWITCH_OFF]);
            assert_eq!(prefix.0, Some(0), "{row_id} =0 before: {}", stderr(&prefix));
            assert!(!blocks.1.is_empty(), "{row_id}: the blocks before report");
            // The refusal leaves the XML end of outfmt 5 unwritten.
            let end: &[u8] = if row.outfmt == "5" {
                b"\n</BlastOutput_iterations>\n</BlastOutput>\n\n"
            } else {
                b""
            };
            assert!(
                prefix.1 == [blocks.1.as_slice(), end].concat(),
                "{row_id}: the stdout of the blocks is not that of =0 of the {before} query \
                 records before the refusing batch"
            );
            // The refusal is `=0`'s stderr from its last line that starts with `Error: `; the
            // lines before it are the run's messages before any batch (such as the warning of a
            // `-max_target_seqs` below 5), which the search of the records before writes first
            // too, then the messages of their batches (such as their prefetches' taxonomy texts).
            let refusal_at = all
                .2
                .windows(8)
                .rposition(|line| line == b"\nError: ")
                .map_or(0, |at| at + 1);
            let (messages, refusal) = all.2.split_at(refusal_at);
            assert!(
                refusal.starts_with(b"Error: ")
                    && prefix.2.starts_with(messages)
                    && blocks.2 == [prefix.2.as_slice(), refusal].concat(),
                "{row_id}: the stderr of the blocks is not that of =0 of the records before the \
                 refusing batch followed by the refusal of =0: {}",
                stderr(&blocks)
            );
            continue;
        }
        assert!(
            blocks.1 == all.1,
            "{row_id}: the stdout of the blocks differs from =0"
        );
        assert_eq!(
            stderr(&blocks),
            stderr(&all),
            "{row_id}: the stderr of the blocks"
        );
        if row.kind == "ncbi" {
            assert!(
                blocks.1 == frozen_stdout(&row),
                "{row_id}: the frozen NCBI stdout"
            );
            assert_eq!(
                stderr(&blocks),
                String::from_utf8_lossy(&expected_short_btd(&frozen_stderr(&row), &blocks.2)),
                "{row_id}: the frozen NCBI stderr"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Rows of `blastp.sortjoin.tsv` (`tests/db_search/README.md`) in which following hits have ids that
/// NCBI BLAST+ takes for one sequence, and another query's batch loads the sequence that decides
/// whether LOSAT writes the report: the call of a block of one batch cannot tell, and the run is
/// handed to the search of all queries (decision X-166-1).
const HANDED_OVER_ROWS: [&str; 9] = [
    "db.sortjoin.blastp.found.b1.sp2.0",
    "db.sortjoin.blastp.found.first.b1.0",
    "db.sortjoin.blastp.found.first.b1.6.qcov",
    "db.sortjoin.blastp.found.hr.b1.0",
    "db.sortjoin.blastp.found.hr.b1.6.qcov",
    "db.sortjoin.blastp.found.fl.b1.6",
    "db.sortjoin.blastp.found.hs.b1.0",
    "db.sortjoin.blastp.found.two.b1.0",
    "db.sortjoin.blastp.pf2.two.b1.1",
];

// Review 13 of PR #2201: the rows of `HANDED_OVER_ROWS` in the search of all queries, in blocks of
// one batch and in the default blocks, at one and four threads: each run writes the frozen stdout
// and stderr of NCBI BLAST+ 2.17.0 and exits with its status.
#[test]
fn a_hit_that_another_batch_of_the_run_decides_is_written_by_the_blocks() {
    assert_sortjoin_rows_in_blocks(&HANDED_OVER_ROWS);
}

/// Rows of `blastp.sortjoin.tsv` (`tests/db_search/README.md`) in which a batch's loads change what
/// the lookup of a subject's id gives in the next batch (review 14b of PR #2201, H1): a query four
/// times, whose first block loads no blob by the first subject's id though it reports the subject,
/// alone and with a query without hits between.
const LOADS_BEFORE_ROWS: [&str; 4] = [
    "db.sortjoin.blastp.w.b1.5",
    "db.sortjoin.blastp.w.b1.6",
    "db.sortjoin.blastp.w.gap.b1.5",
    "db.sortjoin.blastp.w.gap.b1.6",
];

// The rows of `LOADS_BEFORE_ROWS` as those of `HANDED_OVER_ROWS`: a block of one batch starts from
// the state that the walk of the block before ended with, not from the subjects that it reported.
#[test]
fn a_block_starts_from_the_loads_that_the_block_before_made() {
    assert_sortjoin_rows_in_blocks(&LOADS_BEFORE_ROWS);
}

/// Rows of `blastp.sortjoin.tsv` (`tests/db_search/README.md`) in which the lookup of a subject's id
/// gives another record of the databases: one that has a line of the id is shown by its first line
/// that matches it (`v`, `y`), one whose first line that matches it is another id gives an empty
/// handle, which NCBI writes as `Unknown` and whose hit has no row in the query-anchored formats
/// (`z`, `e`, `c`).
const OTHER_RECORD_ROWS: [&str; 11] = [
    "db.sortjoin.blastp.v.b1.6",
    "db.sortjoin.blastp.y.b300.6",
    "db.sortjoin.blastp.z.pf0.1",
    "db.sortjoin.blastp.e.b1.0",
    "db.sortjoin.blastp.e.b1.1",
    "db.sortjoin.blastp.e.b1.5",
    "db.sortjoin.blastp.e.b1.15",
    "db.sortjoin.blastp.c.b1.0",
    "db.sortjoin.blastp.c.b1.1",
    "db.sortjoin.blastp.c.b1.5",
    "db.sortjoin.blastp.c.b1.15",
];

// The rows of `OTHER_RECORD_ROWS` as those of `HANDED_OVER_ROWS`.
#[test]
fn a_hit_whose_id_finds_another_record_has_its_line_or_no_row() {
    assert_sortjoin_rows_in_blocks(&OTHER_RECORD_ROWS);
}

// The databases of `db.sortjoin.blastp.e.b1.15` with `psort_qk.faa`: the first query reports
// gb|JHT00001.2| with its own record, the third, after the second loaded the other database's
// record, with an empty handle. The search of all queries refuses that (outfmt 15 reads one place
// of a sequence for all its batches), so no manifest row holds it; blocks of one batch write the
// bytes of NCBI BLAST+ 2.17.0 (run 2026-12-29 with the row's arguments and `-num_threads 1`).
#[test]
fn a_block_writes_an_empty_handle_of_a_sequence_that_another_block_wrote_with_its_record() {
    let mut row = manifest_row("blastp.sortjoin.tsv", "db.sortjoin.blastp.e.b1.15");
    row.query = "tests/db_search/ids/psort_qk.faa".to_owned();
    let ncbi = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/blastp_query_blocks/psort_e.qk.b1.15.out"),
    )
    .expect("read NCBI's stdout");
    for threads in THREADS {
        let (rc, stdout, stderr) = row_run(&row, threads as usize, &[("LOSAT_X_BPQBLOCK", "1")]);
        assert_eq!(rc, Some(0), "threads {threads}");
        assert_eq!(String::from_utf8_lossy(&stderr), "", "threads {threads}");
        assert!(
            stdout == losat::wording::losat_output_bytes(&ncbi).as_ref(),
            "threads {threads}: {} bytes of stdout are not NCBI's",
            stdout.len()
        );
    }
}

/// Each of the rows `row_ids` of `blastp.sortjoin.tsv` writes NCBI's frozen stdout and stderr and
/// exits with its status in the search of all queries, in blocks of one batch and in the default
/// blocks, at one and four threads.
fn assert_sortjoin_rows_in_blocks(row_ids: &[&str]) {
    let switches: [&[(&str, &str)]; 3] = [&[SWITCH_OFF], &[("LOSAT_X_BPQBLOCK", "1")], &[]];
    let mut differing = Vec::new();
    for &row_id in row_ids {
        let row = manifest_row("blastp.sortjoin.tsv", row_id);
        assert_eq!(row.kind, "ncbi", "{row_id}");
        for switch in switches {
            for threads in THREADS {
                let (rc, stdout, stderr) = row_run(&row, threads as usize, switch);
                if rc != Some(row.rc)
                    || stdout != frozen_stdout(&row)
                    || stderr != frozen_stderr(&row)
                {
                    let stderr = String::from_utf8_lossy(&stderr);
                    differing.push(format!(
                        "{row_id} {switch:?} threads {threads}: rc {rc:?}, {} bytes of stdout, \
                         {stderr}",
                        stdout.len()
                    ));
                }
            }
        }
    }
    assert!(
        differing.is_empty(),
        "{} runs do not write NCBI's bytes:\n{}",
        differing.len(),
        differing.join("\n")
    );
}

// The NCBI-frozen rows `db.hr2.bp.f1.big.{0,5,6}` (`tests/db_search_manifest/blastp.hr2.tsv`, PR
// #2201 review 1 F1): the pcnc case of `db.hr2.bp.f1.*` (`tests/db_search/pcnc/README.md`) at the
// default `BATCH_SIZE` and query block size, which search `qbig.faa` (63,160 letters) in two blocks
// of 50,000 letters: qX's batch in the second block reports X, whose Seq-align id NCBI's places
// give to H through the data loader's `m_Ids`, where qH's batch in the first block registered it.
// At one and four threads each run searches two query sets (`[TIMING] blastp_total` lines) and
// writes NCBI's frozen stdout and stderr (without the `[TIMING]` lines).
#[test]
fn the_second_default_block_holds_the_loaders_ids_of_the_first() {
    for format in ["0", "5", "6"] {
        let row = manifest_row("blastp.hr2.tsv", &format!("db.hr2.bp.f1.big.{format}"));
        let row_id = &row.row_id;
        for threads in THREADS {
            let run = row_run(&row, threads as usize, &[("LOSAT_TIMING", "1")]);
            let all = String::from_utf8_lossy(&run.2).into_owned();
            let searches = all
                .lines()
                .filter(|line| line.starts_with("[TIMING] blastp_total:"))
                .count();
            let stderr: String = all
                .split_inclusive('\n')
                .filter(|line| !line.starts_with("[TIMING]"))
                .collect();
            let what = format!("{row_id} threads {threads}");
            assert_eq!(run.0, Some(row.rc), "{what}: {stderr}");
            assert_eq!(searches, 2, "{what}: {searches} searches, not two blocks");
            assert!(
                run.1 == frozen_stdout(&row),
                "{what}: the frozen NCBI stdout"
            );
            assert_eq!(
                stderr,
                String::from_utf8_lossy(&frozen_stderr(&row)),
                "{what}: the frozen NCBI stderr"
            );
        }
    }
}

// Review 3 of PR #2201, G3 (exit 0 -> 1 at the defaults): a sequence whose Seq-align id gives
// another sequence of an earlier volume (`Q1` in both), reported under `-parse_deflines` by the
// query Q1x, whose scope finds no query for the id, so that the other sequence is loaded, and by
// the query Q1, whose scope finds Q1 itself, so that nothing is loaded. In two blocks, in either
// order, each block asks its own queries' scopes (`BlastpDatabase::finds_after_calls`) and writes
// the rows of NCBI BLAST+ 2.17.0 (run 2026-12-27), as the search of all queries does.
#[test]
fn a_subject_that_a_later_block_finds_as_its_own_query_is_written() {
    let dir = test_dir("g3");
    for (volume, records) in [
        (
            "v0",
            ">x0 f\nGG\n>x1 clean\nGGGGGSGGGGKKIHGLDDDG\n>Q1 cleanC\nGG\n",
        ),
        ("v1", ">y0 f\nGG\n>Q1 cleanD\nHCDWNNHCWKDE\n"),
    ] {
        let input = write_file(&dir, &format!("{volume}.faa"), records);
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        let _files = run_files(&mut command);
        let made = command
            .args(["makeblastdb", "-dbtype", "prot", "-parse_seqids"])
            .args(["-blastdb_version", "4", "-in"])
            .arg(&input)
            .arg("-out")
            .arg(dir.join(volume))
            .output()
            .expect("run losat makeblastdb");
        assert!(
            made.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&made.stderr)
        );
    }
    let db = format!("{} {}", dir.join("v0").display(), dir.join("v1").display());
    let db = [OsStr::new("-db"), OsStr::new(&db)];
    let mut state = 0x2201_0003_u64;
    let filler: String = (0..70)
        .map(|n| format!(">f{n}\n{}\n", random_protein(&mut state, 1000)))
        .collect();
    let [other, own] = ["Q1x", "Q1"].map(|id| format!(">{id}\nHCDWNNHCWKDE\n"));
    let titles = "6 qseqid sseqid evalue stitle";
    let rows = [
        (
            titles,
            "Q1x\tQ1\t6.33e-09\tcleanC\n",
            "Q1\tQ1\t6.33e-09\tN/A\n",
        ),
        (
            "6",
            "Q1x\tQ1\t0.000\t12\t12\t0\t1\t12\t1\t12\t6.33e-09\t29.3\n",
            "Q1\tQ1\t100.000\t12\t0\t0\t1\t12\t1\t12\t6.33e-09\t29.3\n",
        ),
    ];
    for own_last in [true, false] {
        let order = |a: &str, b: &str, between: &str| match own_last {
            true => format!("{a}{between}{b}"),
            false => format!("{b}{between}{a}"),
        };
        let query = write_file(
            &dir,
            &format!("q{own_last}.faa"),
            &order(&other, &own, &filler),
        );
        for (spec, other_row, own_row) in rows {
            let mut args = outfmt(spec).to_vec();
            args.extend(["-parse_deflines", "-seg", "no"].map(OsString::from));
            for (vars, blocks) in [
                (&[][..], true),
                (&[("LOSAT_X_BPQBLOCK", "1")][..], true),
                (&[SWITCH_OFF][..], false),
            ] {
                let run = blastp(&query, &db, 1, vars, &os(&args));
                let what = format!("own query last: {own_last}, outfmt {spec}, {vars:?}");
                assert_eq!(run.code, Some(0), "{what}: {}", run.stderr);
                assert_eq!(run.stderr, "", "{what}");
                assert_eq!(
                    String::from_utf8_lossy(&run.stdout),
                    order(other_row, own_row, ""),
                    "{what}"
                );
                assert_eq!(
                    run.searches > 1,
                    blocks,
                    "{what}: {} searches",
                    run.searches
                );
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
