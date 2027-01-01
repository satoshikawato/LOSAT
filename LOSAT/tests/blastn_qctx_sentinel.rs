//! Whole `-task blastn` searches whose approximate ungapped extension starts left of its query
//! context, run by the binary of the test profile, which keeps debug assertions (M-32).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:286,294
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2390-2391
//! The left loop of the approximate extension runs over the concatenated query and reads the
//! sentinel between contexts as bases, so a result kept below the reduced cutoff (and then
//! rejected) may start in the previous context; NCBI checks the start against the context only
//! for saved hits. In both searches below such a result starts two letters left of the minus
//! strand; a build that asserted it before the cutoff test stopped there: `qctx.assert` at one
//! thread in `search_query_batch`, `qctx.pairpar` (a query longer than 8000) at four threads in
//! the search pool's seed stage (`x_pair_seed.rs`). Each report must equal the NCBI BLAST+
//! 2.17.0 output frozen in `tests/fixtures/blastn_regression/` (`blastn_regression_fixtures.py`).

use crate::support::{fasta, fixture, losat, LosatCommand};

/// One search of a `qctx_*` query against LC738868 at `threads` threads; the report must be the
/// frozen NCBI output of `case`, with nothing on standard error.
fn check(case: &str, query: &str, threads: u32) {
    let run = losat()
        .arg("blastn")
        .query(fixture("blastn_regression/inputs").join(query))
        .subject(fasta("LC738868.fasta"))
        .args(["-task", "blastn", "-outfmt", "6"])
        .threads(threads)
        .silent();
    let expected = std::fs::read(fixture("blastn_regression").join(format!("{case}.out")))
        .expect("read the frozen NCBI output");
    assert!(!expected.is_empty(), "{case}: the frozen output has hits");
    assert!(
        run.stdout == expected,
        "{case}: the report differs from the frozen NCBI output"
    );
}

#[test]
fn a_rejected_result_left_of_the_minus_strand_at_one_thread() {
    check("qctx.assert", "qctx_assert_query.fa", 1);
}

#[test]
fn a_rejected_result_left_of_the_minus_strand_in_the_search_pool() {
    check("qctx.pairpar", "qctx_pairpar_query.fa", 4);
}
