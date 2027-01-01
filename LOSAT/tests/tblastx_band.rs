//! Band batches on whole runs of the binary: TBLASTX query batches whose longest context and longest
//! subject chunk are both longer than the slack of the reference's diagonal table (`x_band` in
//! `src/algorithm/tblastx/x_pair_par.rs`; module doc item 3 for why the unit path is exact there).
//! The units take them like any other batch; those whose subject chunk is longer than that table has
//! cells take a masked table (`LOSAT_X_TBXUNITMASK`, in the strict set). The query is the first 1,900
//! bases of MjeNMV (six frames of 632-633 letters, a table of 4,096 cells, a slack of about 290); the
//! subject is MjeNMV's first 9,000 bases (frames of about 3,000 letters) or the PemoMJNVA genome
//! (frames of about 99,000 letters: longer than the table).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-63
//! The tests compare the reports with those of the reference frame loop
//! (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, a gate of the unit path at every thread count) and read
//! `[X_STATS] PAIRPAR ... units= fallback_gate= fallback_guard= band=`.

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
/// The reference frame loop.
const REFERENCE: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");
const PAIRPAR_LINE: &str = "[X_STATS] PAIRPAR ";
const PAIRPAR_FIELDS: [&str; 4] = ["units", "fallback_gate", "fallback_guard", "band"];

/// The report of the reference frame loop, which the batch takes by the gate.
fn reference(query: &Path, subject: &Path, threads: u32) -> Vec<u8> {
    let (report, stderr) = tblastx(query, subject, threads, &[STATS, REFERENCE]);
    assert!(
        report.iter().filter(|&&b| b == b'\n').count() > 5,
        "the search finds hits"
    );
    assert_eq!(
        expect_counts(&stderr, PAIRPAR_LINE, PAIRPAR_FIELDS),
        [0, 1, 0, 0],
        "threads {threads}: the gate sends the batch to the reference loop"
    );
    report
}

// No NCBI counterpart: the unit path and the reference frame loop are two LOSAT paths with the same
// result. At one thread too.
#[test]
fn a_band_batch_takes_the_units_with_the_same_report() {
    let q = query("MjeNMV.fasta", 1_900);
    let s = query("MjeNMV.fasta", 9_000);
    for threads in [1, 2, 4] {
        let reference = reference(&q, &s, threads);
        let (report, on) = tblastx(&q, &s, threads, &[STATS]);
        assert!(
            tblastx(&q, &s, threads, &[]).0 == reference,
            "the report differs without the counters"
        );
        assert!(
            report == reference,
            "threads {threads}: the report differs on the units"
        );
        let [units, gate, guard, band] = expect_counts(&on, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(units > 0, "threads {threads}: the units run\n{on}");
        assert_eq!(
            (gate, guard, band),
            (0, 0, 1),
            "threads {threads}: the batch of the band"
        );
    }
}

const MASK_OFF: (&str, &str) = ("LOSAT_X_TBXUNITMASK", "0");
/// The size rule's tables of at most 2 KiB (512 cells): below this query's group tables (1,024
/// cells or more), so only the band batch's rule masks them.
const MASK_BAND_ONLY: (&str, &str) = ("LOSAT_X_TBXUNITMASK", "2");
/// Slices of at most 100 letters: this query's groups are longer.
const SLICES: (&str, &str) = ("LOSAT_X_TBXQSLICE", "100");

// A subject longer than the reference table's cells (the PemoMJNVA genome): the units take the
// batch, every one on a masked table, with the same report; without `LOSAT_X_TBXUNITMASK` they take
// it on unmasked tables.
#[test]
fn a_subject_longer_than_the_table_takes_masked_units() {
    let q = query("MjeNMV.fasta", 1_900);
    let genome = fasta("PemoMJNVA.fasta");
    let reference = reference(&q, &genome, 2);
    let (report, unmasked) = tblastx(&q, &genome, 2, &[STATS, MASK_OFF]);
    assert!(
        tblastx(&q, &genome, 2, &[MASK_OFF]).0 == reference,
        "the report differs without the counters"
    );
    assert!(
        report == reference,
        "the report differs without the masked tables"
    );
    let [units, gate, guard, band] = expect_counts(&unmasked, PAIRPAR_LINE, PAIRPAR_FIELDS);
    assert!(units > 0, "the units run\n{unmasked}");
    assert_eq!((gate, guard, band), (0, 0, 1));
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
        let [units, gate, guard, band] = expect_counts(&on, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(units > 0, "threads {threads}: the units run\n{on}");
        assert_eq!((gate, guard, band), (0, 0, 1), "threads {threads}");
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
        // masked tables.
        let (report, sliced) = tblastx(&q, &genome, threads, &[STATS, SLICES]);
        assert!(
            report == reference,
            "threads {threads}: the report differs with the slices asked for"
        );
        let [units, gate, guard, _] = expect_counts(&sliced, PAIRPAR_LINE, PAIRPAR_FIELDS);
        assert!(
            units > 0 && gate == 0 && guard == 0,
            "threads {threads}:\n{sliced}"
        );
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
