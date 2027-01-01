//! BLAST XML (outfmt 5) of TBLASTX: the one title that NCBI BLAST+ 2.17.0 cannot make (punctuation
//! alone, such as `, ,`, on which `x_CleanAndCompress` reads past the end of the string) is refused
//! before the first byte of stdout or `-out` at 1, 4, 8 and 16 threads, also in a later batch, the
//! document across several query batches (one header, global Iteration numbers, one trailer: TBLASTX
//! renders once per run, after every batch is searched), and the run that stops at a failing batch
//! (the earlier batches' Iterations, no trailer). The titles NCBI does write (a byte >= 0x80, a
//! control byte, a title whose encoding it cannot guess, the `-db` name) are the rows `db.xb.tblastx.*`
//! of `tests/db_search_manifest/tblastx.tsv` and `tests/xml_dbname.rs`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:725-733

use std::fs;
use std::path::Path;

use crate::support::formats::xml::{self, plain_queries};
use crate::support::formats::{back_translate, fasta_bytes, run_in, PROTEIN, PUNCTUATION, THREADS};
use crate::support::{crate_dir, scratch};

fn many_queries(path: &Path, bad_title: Option<(usize, &[u8])>) {
    let nucleotide = back_translate(PROTEIN);
    plain_queries(path, 120, |_| nucleotide.as_str(), bad_title);
}

#[test]
fn several_batches_make_one_document_with_global_iteration_numbers() {
    let dir = scratch("outfmt5_tblastx_batches");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, None);
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::several_batches_make_one_document_with_global_iteration_numbers(
        "tblastx", &query, &subject, 120,
    );
}

#[test]
fn a_refusal_in_a_later_batch_writes_nothing() {
    let dir = scratch("outfmt5_tblastx_later");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, Some((110, PUNCTUATION)));
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::a_refusal_in_a_later_batch_writes_nothing("tblastx", &query, &subject);
}

#[test]
fn an_empty_seekable_query_input_writes_nothing() {
    let dir = scratch("outfmt5_tblastx_empty");
    let subject = dir.join("s.fa");
    fasta_bytes(
        &subject,
        &[(b"s1 subject", back_translate(PROTEIN).as_bytes())],
    );
    xml::an_empty_seekable_query_input_writes_nothing("tblastx", &subject);
}

#[test]
fn a_failing_batch_ends_the_run_after_the_earlier_iterations_without_the_trailer() {
    // A reader error in the second query batch (BATCH_SIZE 500 letters: q1 and q2 fill the
    // first batch) comes after the first batch's report, and PrintEpilog is never reached: the
    // document ends after the second Iteration, as NCBI's does (checked against NCBI BLAST+
    // 2.17.0 by hand, RESULTS4.md). A reader error in the first batch writes nothing.
    let dir = scratch("outfmt5_tblastx_failing");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    let nucleotide = back_translate(PROTEIN);
    fasta_bytes(&subject, &[(b"s1 subject", nucleotide.as_bytes())]);
    let mut text = Vec::new();
    for title in ["q1 plain", "q2 plain"] {
        text.extend_from_slice(format!(">{title}\n{nucleotide}\n").as_bytes());
    }
    let good = text.clone();
    text.extend_from_slice(b">q3\nACGT%%%%\n");
    for threads in THREADS {
        let run = |batch_size: &str| {
            run_in(
                crate_dir(),
                &[
                    "tblastx",
                    "-query",
                    query.to_str().unwrap(),
                    "-subject",
                    subject.to_str().unwrap(),
                    "-outfmt",
                    "5",
                    "-num_threads",
                    threads,
                ],
                &[("BATCH_SIZE", batch_size)],
            )
        };
        fs::write(&query, &good).expect("write query");
        let complete = run("500");
        assert_eq!(complete.status.code(), Some(0));
        let complete = String::from_utf8(complete.stdout).expect("ASCII");
        assert_eq!(complete.matches("<Iteration>").count(), 2);
        assert!(complete.ends_with("</Iteration>\n</BlastOutput_iterations>\n</BlastOutput>\n\n"));
        fs::write(&query, &text).expect("write query");
        let failed = run("500");
        let stderr = String::from_utf8_lossy(&failed.stderr);
        assert_eq!(failed.status.code(), Some(1), "{stderr}");
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert!(
            stderr.starts_with(&*losat::wording::losat_text(
                "LOSAT query error: CFastaReader: "
            )),
            "{stderr}"
        );
        let partial = String::from_utf8(failed.stdout).expect("ASCII");
        // The same document without its trailer.
        let trailer = "\n</BlastOutput_iterations>\n</BlastOutput>\n\n";
        assert_eq!(partial, complete.strip_suffix(trailer).expect("trailer"));
        // A reader error in the first batch (BATCH_SIZE 5000: q1, q2 and the bad record share
        // the batch) writes nothing.
        let first = run("5000");
        assert_eq!(first.status.code(), Some(1));
        assert!(first.stdout.is_empty());
    }
}
