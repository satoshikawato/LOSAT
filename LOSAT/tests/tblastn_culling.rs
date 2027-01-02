//! TBLASTN `-culling_limit` (NCBI's culling writer of the preliminary stage and its culling
//! pipe after the traceback) on a whole run of the binary.
//!
//! The properties under test are LOSAT's own: the option is read as NCBI reads it (checked on
//! the parser in `src/algorithm/tblastn/tblastn_culling_tests.rs`), and a
//! search with a limit keeps a subset of the HSPs of the search without it, at every thread
//! count the same. That the bytes equal NCBI BLAST+ `tblastn -culling_limit` is the business
//! of the NCBI parity probe (`ncbi-parity-20261019/O3b`).

use crate::support::{fasta, losat, LosatCommand};

fn search(cbs: &str, extra: &[&str], threads: u32) -> Vec<String> {
    let run = losat()
        .arg("tblastn")
        .query(fasta("outfmt0/e2e_many_query.faa"))
        .subject(fasta("outfmt0/e2e_many_subject.fna"))
        .args(["-outfmt", "6"])
        .args(["-evalue", "1000", "-comp_based_stats", cbs])
        .threads(threads)
        .args(extra)
        .ok();
    String::from_utf8(run.stdout)
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect()
}

#[test]
fn a_limit_keeps_a_subset_of_the_hsps_at_every_thread_count() {
    let all = search("0", &[], 1);
    assert!(!all.is_empty());
    let zero = search("0", &["-culling_limit", "0"], 1);
    assert_eq!(zero, all, "a limit of 0 is no culling");
    let culled = search("0", &["-culling_limit", "1"], 1);
    assert!(!culled.is_empty());
    assert!(
        culled.len() < all.len(),
        "limit 1 keeps {} of {} HSPs",
        culled.len(),
        all.len()
    );
    for row in &culled {
        assert!(all.contains(row), "culling made a row of its own: {row}");
    }
    // A limit above the number of overlapping HSPs culls nothing.
    assert_eq!(search("0", &["-culling_limit", "100000"], 1), all);
    // The same rows at other thread counts.
    for threads in [2, 4] {
        assert_eq!(
            search("0", &["-culling_limit", "1"], threads),
            culled,
            "{threads} threads"
        );
    }
    // CBS 2 runs the pipe after the redo.
    let cbs2_all = search("2", &[], 1);
    let cbs2 = search("2", &["-culling_limit", "1"], 1);
    assert!(cbs2.len() <= cbs2_all.len());
    for row in &cbs2 {
        assert!(
            cbs2_all.contains(row),
            "culling made a row of its own: {row}"
        );
    }
}
