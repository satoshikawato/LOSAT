//! The merge of a subject's unit lists without full sorts (`LOSAT_X_TBXKMERGE`,
//! `src/algorithm/tblastx/x_kmerge.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_TBXKMERGE`
//! is `0`. With it on, each unit of the unit path
//! sorts its own list, a chunk's init list is the k-way merge of its units' lists, the conversion
//! sorts only the runs of HSPs equal in score and subject range, and each frame list is merged into
//! the subject's list. `[X_STATS] TBXKMERGE` (printed while the switch is on) counts
//! the subjects, chunks, sorted tie runs and the two fallbacks, which must stay zero.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2758-2766
//! The switch changes how LOSAT orders the same lists, not a value. For the fixture pair the
//! expected output (`tests/fixtures/tblastx_link_fast/short_hsp.ncbi_2.17.0.fmt6.out`) was produced
//! by NCBI BLAST+ 2.17.0. The search with tied HSPs is compared with the same LOSAT search with the
//! switch off: the property under test is that the report does not depend on it.

use std::path::Path;

use crate::support::{
    expect_counts, fasta, letters, scratch, tabular_search, write_fasta, ShortHsp,
};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_TBXKMERGE", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const THREADS: [u32; 5] = [1, 2, 4, 8, 16];

/// One TBLASTX search on standard output (`-outfmt 6`); returns the report and the standard
/// error.
fn tblastx(
    query: &Path,
    subject: &Path,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    tabular_search("tblastx", query, subject, &[], threads, switches)
}

fn line<'a>(stderr: &'a str, prefix: &str) -> Option<&'a str> {
    stderr.lines().find(|line| line.starts_with(prefix))
}

/// The five counters of `[X_STATS] TBXKMERGE`: subjects, chunks, tie_runs, k1_fallback,
/// frame_unsorted.
fn kmerge(stderr: &str) -> [u64; 5] {
    expect_counts(
        stderr,
        "[X_STATS] TBXKMERGE ",
        [
            "subjects",
            "chunks",
            "tie_runs",
            "k1_fallback",
            "frame_unsorted",
        ],
    )
}

/// Checks that the switch merged `subjects` subjects, the subjects of `[X_STATS] PAIRPAR`, with
/// no fallback; returns the sorted tie runs.
fn assert_kmerge_ran(stderr: &str, subjects: u64, what: &str) -> u64 {
    let [merged, chunks, tie_runs, k1_fallback, frame_unsorted] = kmerge(stderr);
    let [pairpar_subjects] = expect_counts(stderr, "[X_STATS] PAIRPAR ", ["subjects"]);
    assert_eq!(
        (merged, pairpar_subjects),
        (subjects, subjects),
        "{what}:\n{stderr}"
    );
    assert!(chunks >= 6 * subjects, "{what}:\n{stderr}");
    assert_eq!((k1_fallback, frame_unsorted), (0, 0), "{what}:\n{stderr}");
    tie_runs
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1374-1381
// With no variable for the switch (it is on by default) the fixture pair is merged by the switch
// at 1, 2, 4, 8 and 16 threads, and the report is NCBI's.
#[test]
fn the_switch_merges_the_lists_and_gives_ncbis_report() {
    let expected = ShortHsp::ncbi_report();
    for threads in THREADS {
        let what = format!("threads {threads}");
        let (report, stderr) = ShortHsp::tblastx(threads, &[STATS]);
        assert_eq!(report, expected, "{what}");
        assert_kmerge_ran(&stderr, 1, &what);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2766
// `LOSAT_X_TBXKMERGE=0` turns the switch off: no TBXKMERGE line, the same report.
#[test]
fn the_switch_follows_its_variable() {
    let expected = ShortHsp::ncbi_report();
    for threads in [1, 4, 8, 16] {
        let what = format!("{SWITCH_OFF:?} threads {threads}");
        let (report, stderr) = ShortHsp::tblastx(threads, &[STATS, SWITCH_OFF]);
        assert_eq!(report, expected, "{what}");
        assert_eq!(
            line(&stderr, "[X_STATS] TBXKMERGE "),
            None,
            "{what}:\n{stderr}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:844
// The switch on the other form of the units' lists (`LOSAT_X_SEEDCOMPACT=0`; the compact records are
// the default, tested above): the merge ran, the report is NCBI's.
#[test]
fn the_switch_gives_ncbis_report_with_the_units_full_lists() {
    let expected = ShortHsp::ncbi_report();
    for threads in [1, 4, 16] {
        let what = format!("full lists, threads {threads}");
        let (report, stderr) = ShortHsp::tblastx(threads, &[STATS, ("LOSAT_X_SEEDCOMPACT", "0")]);
        assert_eq!(report, expected, "{what}");
        assert_kmerge_ran(&stderr, 1, &what);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1347-1355
// Ties that the conversion's sort reorders: query 1 is 900 bases of MjeNMV followed by the 600
// bases X (bases 2,000-2,600), query 2 is X alone, and the subject is the first 6 kb of MjeNMV
// (short enough for the first exactness guard that the unit path applies without LOSAT_X_TBXBAND:
// the queries' 4.2 k residues leave a slack of 4 k cells in the 8,192-cell diagonal table, more
// than a context's 500 residues). Every
// subject hit of X is found in both queries with the same score and subject range; in the
// concatenated query (the init order) query 1 comes first, in the context (the HSP order) query
// 2's offset is 300 residues (900 bases) lower. The switch sorts those runs (`tie_runs` > 0) and the
// report, at 1, 2, 4, 8 and 16 threads, without the statistics (the units' scan without a probe),
// is the report of the search with the switch off. With
// `LOSAT_TBLASTX_TEST_CHUNK_SIZE=700` (debug builds) each 2,000-residue subject frame is searched as
// three chunks, merged by `merge_tblastx_subject_chunk_hits`: the report is that of the switch off
// with the same chunks.
#[test]
fn tied_hsps_of_two_queries_give_the_report_of_the_switch_off() {
    let dir = scratch("losat-tblastx-kmerge");
    let genome = letters(&fasta("MjeNMV.fasta"));
    let x = &genome[2000..2600];
    let query = write_fasta(
        dir.join("q.fna"),
        &[
            ("q1 900 bases then X", genome[9000..9900].to_string() + x),
            ("q2 X", x.to_string()),
        ],
        70,
    );
    let subject = write_fasta(
        dir.join("s.fna"),
        &[("s first 6 kb of MjeNMV", &genome[..6000])],
        70,
    );
    let (expected, off_stderr) = tblastx(&query, &subject, 1, &[STATS, SWITCH_OFF]);
    assert!(!expected.is_empty(), "no hits");
    assert_eq!(line(&off_stderr, "[X_STATS] TBXKMERGE "), None);
    for threads in THREADS {
        let what = format!("threads {threads}");
        let (report, stderr) = tblastx(&query, &subject, threads, &[STATS]);
        assert_eq!(report, expected, "{what}");
        let tie_runs = assert_kmerge_ran(&stderr, 1, &what);
        assert!(tie_runs > 0, "{what}:\n{stderr}");
    }
    for threads in [1, 4, 16] {
        let (report, _) = tblastx(&query, &subject, threads, &[]);
        assert_eq!(report, expected, "no statistics, threads {threads}");
    }
    // `LOSAT_TBLASTX_TEST_CHUNK_SIZE` acts in debug builds only (`tblastx_max_dbseq_len_for_run`,
    // under `cfg(debug_assertions)`): a release build searches each subject frame whole, so it
    // merges no chunks and the chunked half applies to debug builds alone.
    if cfg!(debug_assertions) {
        let chunks = ("LOSAT_TBLASTX_TEST_CHUNK_SIZE", "700");
        let (chunked, _) = tblastx(&query, &subject, 1, &[chunks, SWITCH_OFF]);
        assert!(!chunked.is_empty(), "no hits with chunks");
        for threads in [1, 4, 8, 16] {
            let what = format!("chunks, threads {threads}");
            let (report, stderr) = tblastx(&query, &subject, threads, &[STATS, chunks]);
            assert_eq!(report, chunked, "{what}");
            assert_kmerge_ran(&stderr, 1, &what);
            let [_, chunks_merged, _, _, _] = kmerge(&stderr);
            assert!(chunks_merged >= 18, "{what}:\n{stderr}");
        }
    }
}
