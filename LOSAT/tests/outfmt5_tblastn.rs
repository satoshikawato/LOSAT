//! BLAST XML (outfmt 5) of TBLASTN: the one title that NCBI BLAST+ 2.17.0 cannot make (punctuation
//! alone, such as `, ,`, on which `x_CleanAndCompress` reads past the end of the string) is refused
//! before the first byte of stdout or `-out` at 1, 4, 8 and 16 threads, also in a later batch, and the
//! document across several query batches (one header, global Iteration numbers, one trailer: TBLASTN
//! renders once per run). The titles NCBI does write (a byte >= 0x80, a control byte, a title whose
//! encoding it cannot guess, the `-db` name) are the rows `db.xb.tblastn.*` of
//! `tests/db_search_manifest/tblastn.tsv` and `tests/xml_dbname.rs`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:725-733

use std::path::Path;

use losat::api::{read_fasta, run_batches, validate, Inputs, Program, Role};

use crate::support::formats::xml::{self, plain_queries};
use crate::support::formats::{back_translate, fasta_bytes, PROTEIN, PUNCTUATION};
use crate::support::scratch;

/// Queries in the file of `many_queries`: 150 of `PROTEIN.len()` (140) letters are 21,000
/// letters, so the first batch (TBLASTN's query batch takes queries until 20,000 letters are
/// read) holds 143 and the second the other 7.
const QUERIES: usize = 150;

/// The query batches of `many_queries` as the search makes them: the ranges of query numbers that
/// `losat::api::run_batches` gives for the same queries against one subject.
fn query_batches() -> Vec<std::ops::Range<usize>> {
    let mut text = Vec::new();
    for n in 0..QUERIES {
        text.extend(format!(">q{n} plain\n{PROTEIN}\n").bytes());
    }
    let queries = read_fasta(Program::Tblastn, Role::Query, &text).unwrap();
    let subject = format!(">s1 subject\n{}\n", back_translate(PROTEIN));
    let subjects = read_fasta(Program::Tblastn, Role::Subject, subject.as_bytes()).unwrap();
    let search = validate(Program::Tblastn, &[]).unwrap();
    run_batches(&search, Inputs::new(&queries, &subjects))
        .unwrap()
        .map(|batch| batch.unwrap().query_indices)
        .collect()
}

/// 150 queries of `PROTEIN.len()` letters: more than a query batch holds, so two batches
/// (`query_batches`, asserted here).
fn many_queries(path: &Path, bad_title: Option<(usize, &[u8])>) {
    let batches = query_batches();
    assert!(batches.len() >= 2, "{batches:?}");
    if let Some((index, _)) = bad_title {
        assert!(index >= batches[0].end, "the title is in a later batch");
    }
    plain_queries(path, QUERIES, |_| PROTEIN, bad_title);
}

#[test]
fn several_batches_make_one_document_with_global_iteration_numbers() {
    let dir = scratch("outfmt5_tblastn_batches");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, None);
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::several_batches_make_one_document_with_global_iteration_numbers(
        "tblastn", &query, &subject, QUERIES,
    );
}

#[test]
fn a_refusal_in_a_later_batch_writes_nothing() {
    let dir = scratch("outfmt5_tblastn_later");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, Some((148, PUNCTUATION)));
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::a_refusal_in_a_later_batch_writes_nothing("tblastn", &query, &subject);
}

#[test]
fn an_empty_seekable_query_input_writes_nothing() {
    let dir = scratch("outfmt5_tblastn_empty");
    let subject = dir.join("s.fa");
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::an_empty_seekable_query_input_writes_nothing("tblastn", &subject);
}
