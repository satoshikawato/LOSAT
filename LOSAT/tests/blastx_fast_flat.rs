//! BLASTX's compressed lookup table (`-word_size 5`, the table of `-task blastx-fast`) built flat
//! (`LOSAT_X_BPCLUT`, `src/algorithm/blastx/seed.rs` `x_compressed_lookup`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
//! The flat table lists each cell's hits in the order of the reference table's scan (the lib tests
//! of `x_clut_direct.rs`), so the property under test is that the report does not depend on the
//! switch, for subjects read from FASTA (`-subject`) and from a database (`-db`), on one thread
//! and on several. That reports equal NCBI's is the business of the BLASTX fixtures. The same for
//! the units searched at a time with this table (`LOSAT_X_BXW4CAP`, one at a time with any number
//! of subjects: Owner, 2026-11-30; `blastx/x_bx_mem.rs`), which is scheduling only, and that its K
//! holds with many subjects and with one; and the memory of the tables and of
//! a batch's end (`LOSAT_X_BXCLUTPOOL`, `LOSAT_X_BXENDMEM`), and the chunks of a split query made
//! without a copy of it (`LOSAT_X_BXCHUNKSLICE`).
//!
//! The query is long enough to be split into chunks, and a batch of short records follows it, so
//! that several tables are built in one search.

use std::path::{Path, PathBuf};

use crate::support::{
    argument, fasta, first_records, letters, losat, makeblastdb, scratch, write_fasta,
    LosatCommand, Reach,
};

const REFERENCE_TABLE: (&str, &str) = ("LOSAT_X_BPCLUT", "0");
const NO_UNIT_RULE: (&str, &str) = ("LOSAT_X_BXW4CAP", "0");
const NO_KEPT_VECTORS: (&str, &str) = ("LOSAT_X_BXCLUTPOOL", "0");
const COPY_OF_THE_QUERY: (&str, &str) = ("LOSAT_X_BXCHUNKSLICE", "0");
const WORD_TABLE_AND_COPY: (&str, &str) = ("LOSAT_X_BXENDMEM", "0");

/// The search's stdout, after checking that it succeeded.
fn search(env: &[(&str, &str)], query: &Path, target: &[&str], threads: &str) -> Vec<u8> {
    losat()
        .args([
            "blastx",
            "-word_size",
            "5",
            "-outfmt",
            "6",
            "-num_threads",
            threads,
            "-query",
        ])
        .arg(query)
        .args(target)
        .vars(env)
        .ok()
        .stdout
}

/// The query: a long record (split into chunks) and short ones (several batches).
fn write_query(dir: &Path) -> PathBuf {
    let residues = letters(&fasta("AP027133.fasta"));
    let mut records = vec![("long".to_string(), &residues[..60_000])];
    for k in 0..16 {
        let at = 60_000 + 6_000 * k;
        records.push((format!("short{k}"), &residues[at..at + 5_500]));
    }
    // A width of 60,000 writes every record on one line.
    write_fasta(dir.join("query.fna"), &records, 60_000)
}

/// The database of `subject`, in `dir`.
fn make_db(dir: &Path, subject: &Path) -> String {
    makeblastdb(subject, "prot", &dir.join("db"), &[])
}

/// The sides of `LOSAT_X_BXW4CAP` a search recorded: (its own K, the reference side, which this
/// rule no longer has).
fn unit_rule_sides(query: &Path, target: &[&str], threads: &str) -> (bool, bool) {
    let reach = Reach::new("blastx-fast-flat");
    search(&[reach.var()], query, target, threads);
    reach.sides("LOSAT_X_BXW4CAP")
}

// The tables built on kept vectors (`LOSAT_X_BXCLUTPOOL`), the batch's end without the word-hash
// tables and the copy of the residues (`LOSAT_X_BXENDMEM`) and the chunks of the long query made
// without a copy of it (`LOSAT_X_BXCHUNKSLICE`) give the same report. The subjects are
// the query's own proteins, so that composition-based statistics runs its near-identical test.
#[test]
fn kept_vectors_and_the_batch_end_give_the_same_report() {
    let dir = scratch("blastx-fast-flat-kept");
    let subject = fasta("AP027133.faa");
    let db = make_db(&dir, &subject);
    let query = write_query(&dir);
    let subject = argument(&subject);
    let (subject, db) = (subject.as_str(), db.as_str());
    for target in [["-subject", subject], ["-db", db]] {
        for threads in ["1", "4"] {
            let new = search(&[], &query, &target, threads);
            assert!(!new.is_empty(), "{target:?} n{threads}: no hits");
            for off in [NO_KEPT_VECTORS, WORD_TABLE_AND_COPY, COPY_OF_THE_QUERY] {
                let other = search(&[off], &query, &target, threads);
                assert_eq!(new, other, "{target:?} n{threads} {off:?}");
            }
        }
    }
}

#[test]
fn the_flat_table_gives_the_reference_tables_report() {
    let dir = scratch("blastx-fast-flat-report");
    let subject = fasta("AP027133.faa");
    let db = make_db(&dir, &subject);
    let query = write_query(&dir);
    let subject = argument(&subject);
    let (subject, db) = (subject.as_str(), db.as_str());
    for target in [["-subject", subject], ["-db", db]] {
        for threads in ["1", "4"] {
            let flat = search(&[], &query, &target, threads);
            let reference = search(&[REFERENCE_TABLE], &query, &target, threads);
            assert!(!flat.is_empty(), "{target:?} n{threads}: no hits");
            assert_eq!(flat, reference, "{target:?} n{threads}");
        }
    }
}

#[test]
fn the_units_at_a_time_do_not_change_the_report() {
    let dir = scratch("blastx-fast-flat-units");
    let subject = fasta("AP027133.faa");
    let db = make_db(&dir, &subject);
    let query = write_query(&dir);
    let subject = argument(&subject);
    let (subject, db) = (subject.as_str(), db.as_str());
    for target in [["-subject", subject], ["-db", db]] {
        let reference = search(&[NO_UNIT_RULE], &query, &target, "1");
        assert!(!reference.is_empty(), "{target:?}: no hits");
        for threads in ["3", "4", "8"] {
            for env in [
                &[][..],
                &[REFERENCE_TABLE][..],
                &[NO_UNIT_RULE][..],
                &[("LOSAT_X_BXW4CAP", "3")][..],
            ] {
                let got = search(env, &query, &target, threads);
                assert_eq!(got, reference, "{target:?} n{threads} {env:?}");
            }
        }
    }
    // Many subjects and one subject: the rule's own K (no `ceil(threads / subjects)` clause since
    // the Owner's 2026-11-30 answer).
    assert_eq!(unit_rule_sides(&query, &["-db", db], "4"), (true, false));
    let one = dir.join("one.faa");
    std::fs::write(&one, first_records(Path::new(subject), 1)).unwrap();
    assert_eq!(
        unit_rule_sides(&query, &["-subject", one.to_str().unwrap()], "4"),
        (true, false)
    );
}

#[test]
fn k1_reports_match_one_thread_at_4_and_32_threads() {
    let dir = scratch("blastx-fast-flat-k1_threads");
    let subject = fasta("AP027133.faa");
    let db = make_db(&dir, &subject);
    let query = write_query(&dir);
    let subject = argument(&subject);
    let (subject, db) = (subject.as_str(), db.as_str());
    for target in [["-subject", subject], ["-db", db]] {
        let serial = search(&[], &query, &target, "1");
        assert!(!serial.is_empty(), "{target:?}: no hits");
        for threads in ["4", "32"] {
            let got = search(&[], &query, &target, threads);
            assert_eq!(got, serial, "{target:?} n{threads}");
        }
    }
}
