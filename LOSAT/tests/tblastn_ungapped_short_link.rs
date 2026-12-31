//! TBLASTN `-ungapped` (sum statistics with the even-gap linking) of a short query against one short
//! subject (line RG item X-short-tbx-link). NCBI's expected length of the linking cutoffs is then 0
//! (the logarithm of K times 3, NCBI's average query length of `WWWW`, times 4, the subject's 12
//! bases in protein letters, over H, rounds to 0), and with one subject the database's length is
//! the subject's, so `y_variable` and `x_variable` are 0, the
//! logarithm is -inf and the big-gap cutoff is one more than `INT_MIN`; the linking's `Int4` sums
//! (each score less the cutoff) overflow
//! and NCBI BLAST+ 2.17.0 crashes in `BLAST_LinkHsps` (SIGSEGV, exit status 139, no output), as in
//! approved exception 20 of PD-LOSAT-NCBI-DEFECTS. LOSAT computes the same cutoff
//! (`core::link_hsps::calculate_link_hsp_cutoffs`) and adds the sums in 64 bits. The expected file
//! is NCBI's own output for the nearest search it completes: the subject with a second one of 12 N,
//! which has no hits and makes the database longer than the subject (a finite cutoff), and
//! `-dbsize 12` (the subject's length), frozen from the official 2.17.0 binary
//! (`tblastn -query p4.faa -subject s12_pad.fna -ungapped -outfmt 6 -seg no -evalue 1e10
//! -comp_based_stats 0 -word_size 2 -threshold 1 -dbsize 12`, from `tests/fixtures/tblastn_short_link`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:1036-1072
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:868,931-932

use std::path::PathBuf;

use crate::support::{fixture, losat, LosatCommand};

fn input(name: &str) -> PathBuf {
    fixture("tblastn_short_link").join(name)
}

/// `losat tblastn` of `p4.faa` against the one subject `s12.fna`; returns the report of a run that
/// wrote nothing on standard error.
fn tblastn(threads: &str) -> Vec<u8> {
    losat()
        .arg("tblastn")
        .query(input("p4.faa"))
        .subject(input("s12.fna"))
        .args([
            "-ungapped",
            "-outfmt",
            "6",
            "-seg",
            "no",
            "-evalue",
            "1e10",
            "-comp_based_stats",
            "0",
            "-word_size",
            "2",
            "-threshold",
            "1",
        ])
        .threads(threads)
        .silent()
        .stdout
}

#[test]
fn a_short_query_against_one_short_subject_gives_ncbis_nearest_completed_output() {
    let expected = std::fs::read(input("p4_s12.ncbi_pad_dbsize12.out")).expect("expected output");
    assert!(!expected.is_empty());
    for threads in ["1", "4"] {
        assert_eq!(
            String::from_utf8_lossy(&tblastn(threads)),
            String::from_utf8_lossy(&expected),
            "threads {threads}"
        );
    }
}
