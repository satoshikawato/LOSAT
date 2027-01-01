//! `LOSAT_X_TBXBAND` on whole runs of the binary: the unit path takes a query
//! batch whose longest context and longest subject chunk are both longer than the slack of the
//! reference's diagonal table (`guard` in `src/algorithm/tblastx/x_pair_par.rs`, which the switch no
//! longer applies; module doc item 3 for why the units stay exact), when the subject chunks have at
//! most as many letters as that table has cells (`x_band_fits`, a memory rule), or, with
//! `LOSAT_X_TBXUNITMASK` (also in the strict set), when the units whose chunks are longer take
//! masked tables. The query is the first 1,900 bases of MjeNMV (six frames of 632-633 letters, a
//! table of 4,096 cells, a slack of about 290); the subject is MjeNMV's first 9,000 bases (frames of
//! about 3,000 letters: the band) or the PemoMJNVA genome (frames of about 99,000 letters: the
//! memory rule keeps the guard without `LOSAT_X_TBXUNITMASK`, masked units with it).
//! The units take the batch at one thread as at several.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-63
//! The switch is in the strict set (on unless `LOSAT_X_TBXBAND=0`). The tests compare the reports
//! of the default and of `LOSAT_X_TBXBAND=0`, read `[X_STATS] PAIRPAR ... units= fallback_guard=
//! band=`.

use std::path::Path;

use crate::support::{expect_counts, fasta, letters, tabular_search, write_fasta, Reach, TempFile};

/// A new file of one record, the first `length` bases of `name`. Every call writes its own file: the
/// tests of this binary run in parallel, and a shared name let one test read the file while another
/// was writing it again (an empty or cut query).
/// The file is in a directory of its own, removed with it when the value is dropped.
fn query(name: &str, length: usize) -> TempFile {
    let file = TempFile::new("losat-tblastx-band", &format!("q{length}.fna"));
    let letters = letters(&fasta(name));
    write_fasta(file.to_path_buf(), &[("q", &letters[..length])], 70);
    file
}

/// One run: the report (`-outfmt 6`) and the whole stderr.
fn tblastx(
    query: &Path,
    subject: &Path,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    tabular_search("tblastx", query, subject, &[], threads, switches)
}

const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const BAND_OFF: (&str, &str) = ("LOSAT_X_TBXBAND", "0");
const PAIRPAR_LINE: &str = "[X_STATS] PAIRPAR ";
const PAIRPAR_FIELDS: [&str; 3] = ["units", "fallback_guard", "band"];

// No NCBI counterpart: LOSAT_X_TBXBAND chooses between two LOSAT paths with the same result.
#[test]
fn a_band_batch_takes_the_units_at_several_threads_with_the_same_report() {
    let q = query("MjeNMV.fasta", 1_900);
    let s = query("MjeNMV.fasta", 9_000);
    for threads in [2, 4] {
        let (reference, off) = tblastx(&q, &s, threads, &[STATS, BAND_OFF]);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 5,
            "the search finds hits"
        );
        assert_eq!(
            expect_counts(&off, PAIRPAR_LINE, PAIRPAR_FIELDS),
            [0, 1, 0],
            "threads {threads}: without the switch the guard sends the batch to the reference loop"
        );
        let (report, on) = tblastx(&q, &s, threads, &[STATS]);
        assert!(
            tblastx(&q, &s, threads, &[]).0 == reference,
            "the report differs without the counters"
        );
        assert!(
            report == reference,
            "threads {threads}: the report differs with the switch"
        );
        let [units, guard, band] = expect_counts(&on, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(units > 0, "threads {threads}: the units run\n{on}");
        assert_eq!(
            (guard, band),
            (0, 1),
            "threads {threads}: the batch of the band"
        );
    }
}

// At one thread too: the reference loop with `=0`, the units by default.
#[test]
fn the_units_take_the_band_batch_at_one_thread() {
    let q = query("MjeNMV.fasta", 1_900);
    let s = query("MjeNMV.fasta", 9_000);
    let (reference, off) = tblastx(&q, &s, 1, &[STATS, BAND_OFF]);
    assert_eq!(expect_counts(&off, PAIRPAR_LINE, PAIRPAR_FIELDS), [0, 1, 0]);
    let (report, on) = tblastx(&q, &s, 1, &[STATS]);
    assert!(
        tblastx(&q, &s, 1, &[]).0 == reference,
        "the report differs without the counters"
    );
    assert!(report == reference, "the report differs with the switch");
    let [units, guard, band] = expect_counts(&on, PAIRPAR_LINE, PAIRPAR_FIELDS);
    assert!(units > 0, "{on}");
    assert_eq!((guard, band), (0, 1), "{on}");
}

const MASK_OFF: (&str, &str) = ("LOSAT_X_TBXUNITMASK", "0");
/// The size rule's tables of at most 2 KiB (512 cells): below this query's group tables (1,024
/// cells or more), so only the band batch's rule masks them.
const MASK_BAND_ONLY: (&str, &str) = ("LOSAT_X_TBXUNITMASK", "2");
/// Slices of at most 100 letters: this query's groups are longer.
const SLICES: (&str, &str) = ("LOSAT_X_TBXQSLICE", "100");

// A subject longer than the reference table's cells (the PemoMJNVA genome): without
// `LOSAT_X_TBXUNITMASK` the memory rule keeps the guard (the reference loop);
// with it (the default) the units take the batch, every one on a masked table, with the same
// report.
#[test]
fn a_subject_longer_than_the_table_takes_masked_units() {
    let q = query("MjeNMV.fasta", 1_900);
    let genome = fasta("PemoMJNVA.fasta");
    let (reference, off) = tblastx(&q, &genome, 2, &[STATS, BAND_OFF]);
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 5,
        "the search finds hits"
    );
    assert_eq!(expect_counts(&off, PAIRPAR_LINE, PAIRPAR_FIELDS), [0, 1, 0]);
    let (report, unmasked) = tblastx(&q, &genome, 2, &[STATS, MASK_OFF]);
    assert!(
        tblastx(&q, &genome, 2, &[MASK_OFF]).0 == reference,
        "the report differs without the counters"
    );
    assert!(
        report == reference,
        "the report differs without the masked tables"
    );
    assert_eq!(
        expect_counts(&unmasked, PAIRPAR_LINE, PAIRPAR_FIELDS),
        [0, 1, 0]
    );
    for threads in [2, 4] {
        let (report, on) = tblastx(&q, &genome, threads, &[STATS]);
        assert!(
            tblastx(&q, &genome, threads, &[]).0 == reference,
            "the report differs without the counters"
        );
        assert!(
            report == reference,
            "threads {threads}: the report differs with the masked tables"
        );
        let [units, guard, band] = expect_counts(&on, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(units > 0, "threads {threads}: the units run\n{on}");
        assert_eq!((guard, band), (0, 1), "threads {threads}");
        assert_eq!(
            expect_counts(&on, "[X_STATS] TBXUNITMASK ", ["units_masked"]),
            [units],
            "threads {threads}: every unit's chunk is longer than the reference table"
        );
        // The band batch's rule alone (chunks longer than the reference table) masks every unit.
        let (report, band_only) = tblastx(&q, &genome, threads, &[STATS, MASK_BAND_ONLY]);
        assert!(
            tblastx(&q, &genome, threads, &[MASK_BAND_ONLY]).0 == reference,
            "the report differs without the counters"
        );
        assert!(
            report == reference,
            "threads {threads}: the report differs with the band rule alone"
        );
        let [units, ..] = expect_counts(&band_only, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert_eq!(
            expect_counts(
                &band_only,
                "[X_STATS] TBXUNITMASK ",
                ["kib", "units_masked"]
            ),
            [2, units],
            "threads {threads}"
        );
        // `LOSAT_X_TBXQSLICE` does not cut the groups of such a batch: the slices cannot use the
        // masked tables, and the batch does not go to the reference loop either.
        let (report, sliced) = tblastx(&q, &genome, threads, &[STATS, SLICES]);
        assert!(
            report == reference,
            "threads {threads}: the report differs with the slices asked for"
        );
        let [units, guard, _] = expect_counts(&sliced, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(units > 0 && guard == 0, "threads {threads}:\n{sliced}");
        assert_eq!(
            expect_counts(&sliced, "[X_STATS] TBXUNITMASK ", ["units_masked"]),
            [units],
            "threads {threads}: every unit masked with the slices asked for"
        );
        // Without the counters, which stop the slicing by themselves.
        let reach = Reach::new("band-slices");
        let (report, _) = tblastx(&q, &genome, threads, &[SLICES, reach.var()]);
        assert!(
            report == reference,
            "threads {threads}: the report differs with the slices asked for, no counters"
        );
        let (cut, masked) = (
            reach.sides("LOSAT_X_TBXQSLICE"),
            reach.sides("LOSAT_X_TBXUNITMASK"),
        );
        assert!(!cut.0, "threads {threads}: a group was cut");
        assert!(masked.0, "threads {threads}: no masked table");
    }
}
