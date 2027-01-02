//! What a query batch of `run_batches` takes from the other batches, against the command line,
//! whose one run searches every batch. A later batch starts without the record of the run's loads
//! (`common::database::TaxdbRun::begin_search`) and without the queries before it. A program that
//! writes every hit with the record of the sequence that was hit reads neither, so its batches
//! are the run's; psiblast and tblastn still read the loads.

use super::columns::check_columns;
use super::*;

/// Set in the child process of a case.
const BATCH_STATE_CHILD: &str = "LOSAT_TEST_BATCH_STATE_CHILD";

/// The test `name` of this file in a child process with the variables `set`.
fn in_a_child(name: &str, set: &[(&str, &str)]) {
    let set: Vec<_> = (set.iter().copied())
        .chain([(BATCH_STATE_CHILD, "1")])
        .collect();
    run_in_child(&format!("batch_state::{name}"), &set);
}

/// The search of a case where this process is its child: two batches over `-db`, and the rows of
/// the command line.
fn check_in_the_child(program: Program, query: &str, db: &str, column: &str, options: &[&str]) {
    if std::env::var_os(BATCH_STATE_CHILD).is_none() {
        return;
    }
    let db: Vec<String> = db.split(' ').map(engine_tests).collect();
    let query = PathBuf::from(engine_tests(query));
    let (report, batches) = check_columns(
        &[column],
        program,
        &query,
        Err(&db.join(" ")),
        None,
        options,
    );
    assert_eq!(batches, 2);
    assert!(!report.is_empty());
}

/// Row `db.id.prd.ms.r2.pf1`: query 1's read of T loads S, whose ids NCBI then knows, so query 2's
/// PSSM reads S; a later batch looks the id up and reads O.
#[test]
#[ignore = "psiblast still reads the loads of the batches before, which a later batch lacks"]
fn a_pssm_reads_the_sequence_that_an_earlier_batch_loaded() {
    in_a_child("pssm_read_child", &[("PRE_FETCH_SEQS_LIMIT", "1")]);
}

#[test]
fn pssm_read_child() {
    check_in_the_child(
        Program::Psiblast,
        "db_search/ids/prd_mq12.faa",
        "db_search/ids/prd_mst",
        "stitle",
        &["-num_iterations", "2"],
    );
}

/// Row `db.x7.bp.tax.n2.f5`: the database holds `Query_2`, the id that NCBI gives query 2. The hit
/// has its own title in the run and in the batch.
#[test]
fn a_sequence_named_as_a_later_query_keeps_its_title() {
    let taxdb = engine_tests("seqdb/taxdb/bad_magic");
    in_a_child(
        "query_number_child",
        &[("BATCH_SIZE", "1"), ("BLASTDB", &taxdb)],
    );
}

#[test]
fn query_number_child() {
    check_in_the_child(
        Program::Blastp,
        "db_search/x7r/r4qna.fa",
        "db_search/x7r/r4ptax",
        "stitle",
        &[],
    );
}

/// Row `db.sortjoin.blastp.found.first.b1.6.qcov`: NCBI's reports join two sequences
/// whose ids match to one hit. Before #2709 LOSAT wrote that only where the batch after this one
/// loaded both; now each has its own coverage.
#[test]
fn the_coverage_of_two_sequences_does_not_read_the_batch_after() {
    in_a_child("joined_hit_child", &[("BATCH_SIZE", "1")]);
}

#[test]
fn joined_hit_child() {
    check_in_the_child(
        Program::Blastp,
        "db_search/ids/psort_ql.faa",
        "db_search/ids/psort_h2",
        "qcovs",
        &["-evalue", "1e-3", "-parse_deflines"],
    );
}

/// Row `db.bptg.cp.q1A.b1`: two sequences hold one id, and a later batch does not know which of
/// them the run loaded.
#[test]
fn a_later_batch_writes_an_id_that_two_sequences_hold() {
    let taxdb = engine_tests("seqdb/taxdb/offset_last_past_end");
    in_a_child(
        "shared_id_child",
        &[("BATCH_SIZE", "1"), ("BLASTDB", &taxdb)],
    );
}

#[test]
fn shared_id_child() {
    check_in_the_child(
        Program::Blastp,
        "db_search/bptg/q1A.faa",
        "db_search/bptg/pc db_search/bptg/pa",
        "stitle",
        &[],
    );
}
