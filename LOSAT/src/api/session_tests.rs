//! A session's opening and its calls against the one-shot entries (`api::session`; line
//! LIB-SESSION, PR B): each program's calls over one opening, the messages and errors of the
//! opening, and the files that it leaves alone.

use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering::Relaxed;

use super::*;
use crate::algorithm::common::database::SEARCH_OPENINGS;
use crate::api::{
    read_fasta, run_batches_written, run_collect, run_collect_written, validate, Program, Role,
};
use crate::lib_child_support::in_child;
use crate::seqdb::held::HELD_SEARCHES;

/// The openings of a database by this process's searches, and the searches that read a held one.
fn counts() -> [usize; 2] {
    [SEARCH_OPENINGS.load(Relaxed), HELD_SEARCHES.load(Relaxed)]
}

/// The file `name` under `tests`.
fn tests_path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name)
}

fn text(path: &Path) -> &str {
    path.to_str().unwrap()
}

/// The queries of `t5/hd_q.faa` (or `.fna`), of which the n-th finds the n-th sequence of the
/// databases `t5/phd_utf8` and `t5/nhd_utf8`.
fn header_queries(program: Program) -> Vec<FastaRecord> {
    let file = match program {
        Program::Blastp | Program::Psiblast | Program::Tblastn => "db_search/t5/hd_q.faa",
        _ => "db_search/t5/hd_q.fna",
    };
    let bytes = std::fs::read(tests_path(file)).unwrap();
    read_fasta(program, Role::Query, &bytes).unwrap()
}

/// The database that `header_queries` of `program` search.
fn header_database(program: Program) -> PathBuf {
    tests_path(match program {
        Program::Blastp | Program::Psiblast | Program::Blastx => "db_search/t5/phd_utf8",
        _ => "db_search/t5/nhd_utf8",
    })
}

/// Two calls of a session of `program` with different queries give `run_collect`'s outcome, with a
/// warning of the options in the diagnostics of each, over the one opening that `open_session`
/// made. In a child process of its own, whose openings the counters count.
fn two_calls_over_one_opening(program: Program, test: &str) {
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let search = validate(program, &["-max_target_seqs", "3"]).unwrap();
    let database = header_database(program);
    let queries = header_queries(program);
    let mut diagnostics = Vec::<u8>::new();
    let mut session = open_session(&search, text(&database), &mut diagnostics).unwrap();
    assert_eq!(counts(), [1, 0], "the opening opens the database");
    assert!(
        diagnostics.is_empty(),
        "each call writes the option's warning"
    );
    let calls = [&queries[..1], &queries[1..]];
    let formats = ["6", "0"];
    let outcomes = calls.map(|query| session.run_collect(Queries::new(query), &formats).unwrap());
    let [opened, held] = counts();
    assert_eq!(opened, 1, "no call opens the database");
    assert!(held >= calls.len(), "each call reads the open database");
    for (query, outcome) in calls.into_iter().zip(outcomes) {
        let alone =
            run_collect(&search, Inputs::database(query, text(&database)), &formats).unwrap();
        assert!(!alone.hsps.is_empty(), "the queries find something");
        assert!(!alone.diagnostics.is_empty(), "the option warns");
        assert_eq!(outcome, alone);
    }
}

#[test]
fn blastp_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Blastp,
        "blastp_searches_two_queries_over_one_opening",
    );
}

#[test]
fn psiblast_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Psiblast,
        "psiblast_searches_two_queries_over_one_opening",
    );
}

#[test]
fn blastn_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Blastn,
        "blastn_searches_two_queries_over_one_opening",
    );
}

#[test]
fn blastx_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Blastx,
        "blastx_searches_two_queries_over_one_opening",
    );
}

#[test]
fn tblastn_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Tblastn,
        "tblastn_searches_two_queries_over_one_opening",
    );
}

#[test]
fn tblastx_searches_two_queries_over_one_opening() {
    two_calls_over_one_opening(
        Program::Tblastx,
        "tblastx_searches_two_queries_over_one_opening",
    );
}

// The opening parses psiblast's options of an alignment with an alignment as the query and reads
// none (`Search::opening`), also where `-logfile` has the name that the parse gives it; it makes no
// PSSM file. A call names the alignment.
#[test]
fn a_psiblast_opening_reads_no_alignment_and_writes_no_pssm() {
    let test = "a_psiblast_opening_reads_no_alignment_and_writes_no_pssm";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = crate::utils::test_dir::TempDir::unique("api-session-msa");
    std::env::set_current_dir(&*dir).unwrap();
    let database = tests_path("db_search/paja");
    let alignment = tests_path("fixtures/msa/ps6_b_db_0.aln");
    let search = validate(
        Program::Psiblast,
        &[
            "-msa_master_idx",
            "2",
            "-logfile",
            "alignment",
            "-out_ascii_pssm",
            "matrix.txt",
        ],
    )
    .unwrap();
    let mut session = open_session(&search, text(&database), &mut Vec::<u8>::new()).unwrap();
    assert_eq!(counts(), [1, 0]);
    assert!(!Path::new("matrix.txt").exists());
    let queries = Queries::msa(&alignment);
    let outcome = session.run_collect(queries, &["6"]).unwrap();
    let matrix = std::fs::read("matrix.txt").unwrap();
    assert_eq!(counts()[0], 1);
    std::fs::remove_file("matrix.txt").unwrap();
    let inputs = Inputs::msa_database(&alignment, text(&database));
    let alone = run_collect(&search, inputs, &["6"]).unwrap();
    assert!(!alone.hsps.is_empty());
    assert_eq!(outcome, alone);
    assert_eq!(matrix, std::fs::read("matrix.txt").unwrap());
}

// The opening's checks refuse what `run` refuses for every format, with its messages and its error:
// a database that is not there after an option's warning, an empty hit list. Options that only a
// format above 4 refuses (`-num_alignments 0`: no hit is saved) are left to the calls.
#[test]
fn an_opening_fails_as_run_and_only_where_every_format_does() {
    let query = header_queries(Program::Blastp);
    let there = header_database(Program::Blastp);
    let missing = tests_path("db_search/no_such_database");
    for (argv, database) in [
        (&["-max_target_seqs", "3"][..], &missing),
        (&["-num_alignments", "0", "-num_descriptions", "0"], &there),
    ] {
        let search = validate(Program::Blastp, argv).unwrap();
        let mut diagnostics = Vec::<u8>::new();
        let error = open_session(&search, text(database), &mut diagnostics)
            .err()
            .expect("the opening fails");
        let inputs = Inputs::database(&query, text(database));
        let alone = run_collect_written(&search, inputs, &["0"]).unwrap_err();
        assert_eq!(error, alone.error, "{argv:?}");
        assert_eq!(diagnostics, alone.diagnostics, "{argv:?}");
    }
    let search = validate(Program::Blastp, &["-num_alignments", "0"]).unwrap();
    let mut session = open_session(&search, text(&there), &mut Vec::<u8>::new()).unwrap();
    let inputs = Inputs::database(&query, text(&there));
    for format in ["6", "0"] {
        let call = session.run_collect_written(Queries::new(&query), &[format]);
        let alone = run_collect_written(&search, inputs, &[format]);
        assert_eq!(alone.is_ok(), format == "0");
        match (call, alone) {
            (Ok(call), Ok(alone)) => assert_eq!(call, alone),
            (Err(call), Err(alone)) => {
                assert_eq!(call.error, alone.error);
                assert_eq!(call.diagnostics, alone.diagnostics);
            }
            _ => panic!("the call ends as the search alone, -outfmt {format}"),
        }
    }
}

// The post about a registry file of the working directory that NCBI cannot read (a `.ncbirc` of one
// byte, `start_tests`) comes once, with the opening; a call has the messages of its own.
#[test]
fn the_start_s_messages_come_once_with_the_opening() {
    let test = "the_start_s_messages_come_once_with_the_opening";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = crate::utils::test_dir::TempDir::unique("api-session-rc");
    std::env::set_current_dir(&*dir).unwrap();
    let registry = if cfg!(windows) { "ncbi.ini" } else { ".ncbirc" };
    std::fs::write(registry, b"\xef").unwrap();
    let search = validate(Program::Blastp, &["-max_target_seqs", "3"]).unwrap();
    let database = header_database(Program::Blastp);
    let query = header_queries(Program::Blastp);
    let inputs = Inputs::database(&query, text(&database));
    let mut start = Vec::<u8>::new();
    let mut session = open_session(&search, text(&database), &mut start).unwrap();
    assert!(!start.is_empty(), "the registry file is reported");
    let alone = run_collect(&search, inputs, &["6"]).unwrap();
    assert!(alone.diagnostics.len() > start.len());
    for _ in 0..2 {
        let call = session.run_collect(Queries::new(&query), &["6"]).unwrap();
        assert_eq!([&start[..], &call.diagnostics].concat(), alone.diagnostics);
        assert_eq!(call.reports, alone.reports);
    }
}

// A dry run ends before the database: the opening opens none, and the calls end as `run`'s.
#[test]
fn a_dry_run_opens_no_database() {
    let search = validate(Program::Blastp, &["-dryrun"]).unwrap();
    let missing = "no_such_database";
    let mut session = open_session(&search, missing, &mut Vec::<u8>::new()).unwrap();
    let query = header_queries(Program::Blastp);
    let alone = run_collect(&search, Inputs::database(&query, missing), &["6"]).unwrap();
    assert_eq!(
        session.run_collect(Queries::new(&query), &["6"]).unwrap(),
        alone
    );
}

// The size of a query batch is read from the environment by each call, not by the opening.
#[test]
fn each_call_reads_the_query_batch_size() {
    let test = "each_call_reads_the_query_batch_size";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "x")]) {
        return;
    }
    let search = validate(Program::Blastp, &[]).unwrap();
    let database = header_database(Program::Blastp);
    let query = header_queries(Program::Blastp);
    let inputs = Inputs::database(&query, text(&database));
    let mut session = open_session(&search, text(&database), &mut Vec::<u8>::new()).unwrap();
    let refused = session.run_collect(Queries::new(&query), &["6"]).err();
    assert!(refused.is_some(), "`BATCH_SIZE=x` is no size");
    assert_eq!(refused, run_collect(&search, inputs, &["6"]).err());
    for size in ["10", "100000"] {
        std::env::set_var("BATCH_SIZE", size);
        let batches: Vec<_> = session.batches(Queries::new(&query)).unwrap().collect();
        let alone: Vec<_> = run_batches_written(&search, inputs).unwrap().collect();
        assert_eq!(batches.len(), if size == "10" { query.len() } else { 1 });
        assert_eq!(batches, alone);
    }
}
