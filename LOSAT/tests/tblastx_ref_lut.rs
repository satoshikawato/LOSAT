//! `LOSAT_X_TBXLUT` (in the strict set: on unless `=0`) on whole runs of the binary: the full
//! lookup table of a TBLASTX query batch, the table of the reference frame loop, filled in place
//! from per-cell counts (`x_tbx_build_ncbi_lookup` in `src/algorithm/tblastx/lookup/backbone.rs`,
//! `x_build_direct` in `x_lut_direct.rs`) instead of being copied out of one chain per cell.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:356-360
//! The table must be the same, so the report must be: the tests run the reference frame loop
//! (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, whose gate sends every batch to the frame loop at any
//! threshold and thread count) and compare the report with the switch (the default; a unit
//! test of `x_lut_direct.rs` shows that the in-place builder declines none of three matrices at
//! word sizes 2 to 4) against the report with `LOSAT_X_TBXLUT=0`, at the default threshold (13) and
//! at 11 at one, four, eight and sixteen threads, and at `+inf` (NCBI's INT_MIN: every word enters
//! every cell it can) at one thread. On the default path the unit path builds its own tables and
//! the switch acts only on a batch a gate or the guard sends back.

use std::path::Path;

use crate::support::{fasta, letters, losat, scratch, write_fasta, LosatCommand, Run};

/// One run (outfmt 6 on standard output).
fn tblastx(
    query: &Path,
    subject: &Path,
    threshold: Option<&str>,
    threads: u32,
    switches: &[(&str, &str)],
) -> Run {
    let options: &[&str] = match threshold {
        Some(threshold) => &["-threshold", threshold],
        None => &[],
    };
    tblastx_with(query, subject, options, threads, switches)
}

/// [`tblastx`] with the search options `options`.
fn tblastx_with(
    query: &Path,
    subject: &Path,
    options: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> Run {
    let run = losat()
        .arg("tblastx")
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .threads(threads)
        .args(options)
        .vars(switches)
        .env("LOSAT_X_STATS", "1")
        .ok();
    if switches.contains(&REFERENCE) {
        // The chunk-switch gate sends every batch to the reference frame loop: no unit runs.
        let [units, fallback_gate] = pair_par(&run);
        assert_eq!(
            (units, fallback_gate >= 1),
            (0, true),
            "{switches:?} {options:?} threads {threads}: the frame loop:\n{}",
            run.stderr
        );
    }
    run
}

/// `[X_STATS] PAIRPAR`: units, fallback_gate.
fn pair_par(run: &Run) -> [u64; 2] {
    ["units", "fallback_gate"].map(|name| run.number("[X_STATS] PAIRPAR ", name))
}

const REFERENCE: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");
const SWITCH_OFF: (&str, &str) = ("LOSAT_X_TBXLUT", "0");

/// Two queries in one batch (1,500 and 2,000 bases of MjeNMV) against two subjects (40 kb of
/// MelaMJNV, 30 kb of PemoMJNVA), threshold 13 and 11, one, four, eight and sixteen threads.
#[test]
fn the_reference_loop_reports_the_same_with_the_table_filled_in_place() {
    let dir = scratch("losat-tblastx-ref-lut");
    let mje = letters(&fasta("MjeNMV.fasta"));
    let query = write_fasta(
        dir.join("q.fna"),
        &[("mje_a", &mje[..1_500]), ("mje_b", &mje[20_000..22_000])],
        70,
    );
    let subject = write_fasta(
        dir.join("s.fna"),
        &[
            ("mela", &letters(&fasta("MelaMJNV.fasta"))[..40_000]),
            ("pemo", &letters(&fasta("PemoMJNVA.fasta"))[..30_000]),
        ],
        70,
    );
    for threshold in [None, Some("11")] {
        for threads in [1, 4, 8, 16] {
            let base = tblastx(
                &query,
                &subject,
                threshold,
                threads,
                &[REFERENCE, SWITCH_OFF],
            )
            .stdout;
            assert!(
                !base.is_empty(),
                "threshold {threshold:?}: no hits to compare"
            );
            let with = tblastx(&query, &subject, threshold, threads, &[REFERENCE]).stdout;
            assert_eq!(
                base, with,
                "LOSAT_X_TBXLUT, threshold {threshold:?}, threads {threads}"
            );
        }
    }
}

/// `-threshold +inf` (every word in every cell): a 450-base query against 3 kb, one thread.
#[test]
fn every_word_threshold_gives_the_same_report() {
    let dir = scratch("losat-tblastx-ref-lut");
    let query = write_fasta(
        dir.join("q.fna"),
        &[("mje", &letters(&fasta("MjeNMV.fasta"))[..450])],
        70,
    );
    let subject = write_fasta(
        dir.join("s.fna"),
        &[("mela", &letters(&fasta("MelaMJNV.fasta"))[..3_000])],
        70,
    );
    let base = tblastx(&query, &subject, Some("+inf"), 1, &[REFERENCE, SWITCH_OFF]).stdout;
    let with = tblastx(&query, &subject, Some("+inf"), 1, &[REFERENCE]).stdout;
    assert_eq!(base, with, "LOSAT_X_TBXLUT at -threshold +inf");
}

/// The one-hit word finder (`-window_size 0`, which runs in the reference frame loop) with words of
/// 4 and 2 letters and another matrix than BLOSUM62 (item X2e of line RG: the table of 4-letter
/// words from the joint builder, the others from the direct builder; before, the chain builder,
/// which held 1.3x NCBI's memory at `-word_size 4 -threshold 1`): the report is the chain
/// builder's (`=0`), at one and four threads. A 450-base query against 3 kb.
#[test]
fn the_one_hit_loop_reports_the_same_at_other_word_sizes_and_matrices() {
    let dir = scratch("losat-tblastx-ref-lut");
    let query = write_fasta(
        dir.join("q.fna"),
        &[("mje", &letters(&fasta("MjeNMV.fasta"))[..450])],
        70,
    );
    let subject = write_fasta(
        dir.join("s.fna"),
        &[("mela", &letters(&fasta("MelaMJNV.fasta"))[..3_000])],
        70,
    );
    for options in [
        &["-window_size", "0", "-word_size", "4", "-threshold", "7"][..],
        &["-window_size", "0", "-word_size", "2", "-threshold", "9"][..],
        &["-window_size", "0", "-matrix", "BLOSUM45"][..],
    ] {
        for threads in [1, 4] {
            let base = tblastx_with(&query, &subject, options, threads, &[SWITCH_OFF]);
            assert!(!base.stdout.is_empty(), "{options:?}: no hits to compare");
            let with = tblastx_with(&query, &subject, options, threads, &[]);
            assert_eq!(
                base.stdout, with.stdout,
                "LOSAT_X_TBXLUT, {options:?}, threads {threads}"
            );
            // Both runs took the reference frame loop, whose table the switch builds.
            for stats in [&base, &with] {
                let [units, fallback_gate] = pair_par(stats);
                assert_eq!(
                    (units, fallback_gate >= 1),
                    (0, true),
                    "{options:?} threads {threads}: the frame loop:\n{}",
                    stats.stderr
                );
            }
        }
    }
}
