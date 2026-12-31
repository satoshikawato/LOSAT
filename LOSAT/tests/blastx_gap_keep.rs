//! `LOSAT_X_BXGAPKEEP`: BLASTX's workers keep the interval tree and the DP memory of the gapped
//! stage from one subject to the next. The reports are the frozen NCBI BLAST+ 2.17.0 ones
//! (`tests/db_search_manifest/blastx.tsv`) with it and with `=0`, at 1 and 4 threads, and the count
//! of scratches made (`LOSAT_X_STATS`) shows which of the two ran.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:289-323

use crate::support::{crate_dir, fixture, losat, LosatCommand};

/// The search's report and the counts of its `[X_STATS] BXGAPKEEP` line: the gapped stages and
/// ordinary tracebacks started, and the scratches made for them.
fn blastx(options: &[&str], threads: &str, keep: bool) -> (Vec<u8>, u64, u64) {
    let off: &[(&str, &str)] = if keep {
        &[]
    } else {
        &[("LOSAT_X_BXGAPKEEP", "0")]
    };
    let run = losat()
        .current_dir(crate_dir())
        .vars(off)
        .vars(&[("LOSAT_X_STATS", "1")])
        .args(["blastx", "-db", "tests/db_search/bslice"])
        .args(["-query", "tests/db_search/bslice_q.fna", "-outfmt", "6"])
        .args(options)
        .args(["-num_threads", threads])
        .ok();
    let count = |name| run.number("[X_STATS] BXGAPKEEP ", name);
    let (started, made) = (count("started"), count("made"));
    (run.stdout, started, made)
}

#[test]
fn the_kept_scratch_gives_the_frozen_ncbi_reports() {
    for (frozen, options) in [
        ("db.blastx.default.6.out", &[][..]),
        // The ordinary traceback, and many HSPs.
        (
            "db.sp.blastx.cbs0.6.out",
            &["-searchsp", "1000", "-comp_based_stats", "0"][..],
        ),
    ] {
        let ncbi = std::fs::read(fixture("db_search").join(frozen)).unwrap();
        for threads in ["1", "4"] {
            let (report, started, made) = blastx(options, threads, true);
            assert!(report == ncbi, "{frozen}, {threads} threads");
            assert!(
                made > 0 && made < started,
                "{frozen}, {threads} threads: {made} scratches for {started} starts"
            );
            let (report, started, made) = blastx(options, threads, false);
            assert!(report == ncbi, "{frozen}, {threads} threads, =0");
            assert_eq!(made, started, "{frozen}, {threads} threads, =0");
        }
    }
}
