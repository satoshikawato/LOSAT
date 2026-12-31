//! blastp's two-hit test in batches with `LOSAT_X_BPDIAG` (`src/algorithm/blastp/x_seed_fused.rs`)
//! on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`) since 2026-10-17: on unless
//! `LOSAT_X_BPDIAG=0`. It acts in the fused seed loop (every two-hit blastp search). With it on, the hits of one lookup cell are tested in
//! batches of eight in AVX2 registers where the CPU has AVX2 and POPCNT; without them in 128-bit vectors
//! where `LOSAT_X_BPCELL128` runs (x86-64 with SSSE3, SSE4.1 and POPCNT;
//! `tests/blastp_diag_defer.rs`) and otherwise the per-hit loop runs, and
//! `LOSAT_X_BPDIAG_SIMD=0` forces the scalar batch. `LOSAT_X_BPDEFER` (in the set too since
//! 2026-10-17; `tests/blastp_diag_defer.rs`) calls the candidates of the AVX2 batches after a
//! cell's last batch, so the default's line names `avx2-defer` where the CPU has AVX2 and POPCNT; the AVX2
//! batch with the calls per batch (`avx2`) runs with `LOSAT_X_BPDEFER=0`. These tests compare the
//! reports of the batched loops with the per-hit fused loop (`LOSAT_X_BPDIAG=0`), on a generated
//! pair (long lookup cells from repeats, related proteins for two-hit extensions) at one and four
//! threads and on the fixture pair at four (that the reports equal NCBI's is the business of the
//! frozen fixtures), and check from the
//! `[TIMING] x_bpdiag: mode=<m> cells=<n> batched_hits=<h> candidates=<k>` lines which path ran and
//! that cells were tested in batches, not only that the report is equal. Each search states the
//! default it runs with: no variable (the default) or the switches it sets to `0`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552

use crate::support::{diag_search, fasta, repeat_proteins, DiagCounts};

/// Checks one search's `[TIMING] x_bpdiag` line: `LOSAT_X_BPDIAG_SIMD=0` runs the scalar batch,
/// otherwise the AVX2 batch where this CPU has AVX2 and POPCNT (`avx2-defer` when the search runs with
/// `LOSAT_X_BPDEFER` on, `defer`); where it has not, the 128-bit
/// batches of `LOSAT_X_BPCELL128` where it has SSSE3, SSE4.1 and POPCNT, and the per-hit loop
/// (nothing counted) elsewhere. A batched run has tested cells and passed candidates on.
fn check_counts(counts: &[DiagCounts], simd: &str, defer: bool, what: &str) {
    assert_eq!(counts.len(), 1, "{what}: {counts:?}");
    let c = &counts[0];
    #[cfg(target_arch = "x86_64")]
    let (avx2, w128) = (
        std::arch::is_x86_feature_detected!("avx2")
            && std::arch::is_x86_feature_detected!("popcnt"),
        std::arch::is_x86_feature_detected!("ssse3")
            && std::arch::is_x86_feature_detected!("sse4.1")
            && std::arch::is_x86_feature_detected!("popcnt"),
    );
    #[cfg(not(target_arch = "x86_64"))]
    let (avx2, w128) = (false, false);
    let expected = if simd == "0" {
        "scalar"
    } else if avx2 && defer {
        "avx2-defer"
    } else if avx2 {
        "avx2"
    } else if w128 {
        "w128"
    } else {
        "per-hit"
    };
    assert_eq!(c.mode, expected, "{what}: {c:?}");
    if expected == "per-hit" {
        assert!(
            c.cells == 0 && c.hits == 0 && c.candidates == 0,
            "{what}: {c:?}"
        );
    } else {
        assert!(
            c.cells > 0 && c.hits >= c.cells && c.candidates > 0 && c.candidates <= c.hits,
            "{what}: {c:?}"
        );
    }
}

/// The per-hit fused loop: the loop without the batches and without their line.
const PER_HIT: &[(&str, &str)] = &[("LOSAT_X_BPDIAG", "0")];

/// The variables of one search.
type Vars = &'static [(&'static str, &'static str)];

#[test]
fn batched_cells_give_the_reports_of_the_per_hit_loop() {
    let (_dir, query, subject) = repeat_proteins("blastp_diag_batch_per_hit_loop");
    // The generated pair (0.01 CPU s a search) at one and four threads with every run below. The
    // fixture pair (7-12 CPU s a search) at four threads with the per-hit loop, the default and
    // the scalar batch: the same pair's run of `LOSAT_X_BPDEFER=0` (`BATCHES`) and its pairwise
    // reports (outfmt 0) of the per-hit loop and the default are made by
    // `deferred_calls_give_the_reports_and_counts_of_the_batches` in
    // `tests/blastp_diag_defer.rs`.
    let pairs = [
        (query, subject, &[1, 4][..], true),
        (
            fasta("MeenMJNV.faa"),
            fasta("MejoMJNV.faa"),
            &[4][..],
            false,
        ),
    ];
    // The batches, with the `LOSAT_X_BPDIAG_SIMD` value each runs with and whether
    // `LOSAT_X_BPDEFER` is on: the default (the CPU's path, the AVX2 batch with the deferred calls,
    // or without AVX2 the 128-bit batches or the per-hit loop), its
    // scalar batch, and its AVX2
    // batch without the deferred
    // calls (`LOSAT_X_BPDEFER=0`).
    let batched: [(Vars, &str, bool); 3] = [
        (&[], "1", true),
        (&[("LOSAT_X_BPDIAG_SIMD", "0")], "0", true),
        (&[("LOSAT_X_BPDEFER", "0")], "1", false),
    ];
    for (query, subject, thread_counts, every_run) in &pairs {
        let every_run = *every_run;
        for &threads in *thread_counts {
            let (reference, reference_counts) =
                diag_search(query, subject, threads, PER_HIT, &["-outfmt", "6"]);
            assert!(!reference.is_empty(), "the pair has a report");
            assert!(
                reference_counts.is_empty(),
                "{PER_HIT:?}: no line with the switch off"
            );
            // The fixture pair without the run of `LOSAT_X_BPDEFER=0`.
            for &(vars, simd, defer) in batched.iter().filter(|run| every_run || run.2) {
                let (rows, counts) = diag_search(query, subject, threads, vars, &["-outfmt", "6"]);
                let what = format!("{} threads {threads} {vars:?}", query.display());
                assert!(rows == reference, "{what}: rows differ");
                check_counts(&counts, simd, defer, &what);
            }
        }
    }
}
