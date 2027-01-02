//! Which query batches TBLASTX searches on its unit path (`decide` in
//! `src/algorithm/tblastx/x_pair_par.rs`): every batch, whatever its length, the thread count, the
//! lookup threshold, the matrix and the subjects, except those of a gate or the guard. The gates
//! keep the reference frame loop for the diagnostics, for `-window_size 0`, for a masked `-db`
//! whose scans go back (`ResolvedMask::translated_scans_ascend`), for masks with a threshold beyond
//! `Int4`, for the two scan-chunk variables (`LOSAT_TBLASTX_PARALLEL_CHUNKS` at two or more threads)
//! and for threaded Wasm with a subject of more than one chunk. Masked subjects on the units:
//! tblastx_soft_units.rs.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-505
//! Both paths give NCBI's list of each subject (module doc of x_pair_par.rs), so a report may not
//! depend on the path. The tests compare the default's reports with those of the reference frame
//! loop (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, a gate) and read `[X_STATS] PAIRPAR ... units=` and
//! `fallback_gate=` to see which path ran. That reports equal NCBI's is the business of the TBLASTX
//! fixtures.

use std::path::{Path, PathBuf};

use crate::support::dbfiles::fnv1a64;
use crate::support::{
    fasta, letters, losat, scratch, tblastx_path, test_file, write_fasta, LosatCommand,
};

/// A file of one record, the first `length` bases of `name`.
fn query(dir: &Path, name: &str, length: usize) -> PathBuf {
    write_fasta(
        dir.join(format!("q{length}.fna")),
        &[("q", &letters(&fasta(name))[..length])],
        70,
    )
}

/// 40 pieces of 1,500 bases of the MelaMJNV and PemoMJNVA genomes (many short subjects).
fn pieces(dir: &Path) -> PathBuf {
    let mela = letters(&fasta("MelaMJNV.fasta"));
    let pemo = letters(&fasta("PemoMJNVA.fasta"));
    let mut set = Vec::new();
    for piece in 0..40 {
        let source = if piece % 2 == 0 { &mela } else { &pemo };
        let start = (piece * 7_919) % (source.len() - 1_500);
        set.push((format!("piece{piece}"), &source[start..start + 1_500]));
    }
    write_fasta(dir.join("pieces.fna"), &set, 70)
}

/// The report (`-outfmt 6`) and the counters of `[X_STATS] PAIRPAR`: (units, fallback_gate).
fn tblastx(
    query: &Path,
    subject: &Path,
    threads: u32,
    extra: &[&str],
    switches: &[(&str, &str)],
) -> (Vec<u8>, u64, u64) {
    let run = losat()
        .env("LOSAT_X_STATS", "1")
        .vars(switches)
        .arg("tblastx")
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .threads(threads)
        .args(extra)
        .ok();
    let [units, gate] = tblastx_path(&run.stderr);
    (run.stdout, units, gate)
}

/// The reference frame loop, for every batch.
const REFERENCE: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");

/// The report (`-outfmt 6`) of the default, without a diagnostics variable: LOSAT_X_STATS clears the
/// units' diagonal table before every unit, the default keeps it (`XScratch::table`).
fn plain(query: &Path, subject: &Path, threads: u32, extra: &[&str]) -> Vec<u8> {
    losat()
        .arg("tblastx")
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .threads(threads)
        .args(extra)
        .ok()
        .stdout
}

/// The default's report at each of `threads` is the reference frame loop's, with and without
/// LOSAT_X_STATS, and its units ran. Returns the report.
fn units_give_the_reference_report(
    query: &Path,
    subject: &Path,
    threads: &[u32],
    extra: &[&str],
) -> Vec<u8> {
    let (reference, units, gate) = tblastx(query, subject, 1, extra, &[REFERENCE]);
    assert_eq!((units, gate), (0, 1), "the reference frame loop");
    for &threads in threads {
        let what = format!("{} {extra:?} threads {threads}", query.display());
        let (report, units, gate) = tblastx(query, subject, threads, extra, &[]);
        assert!(report == reference, "{what}: the report differs");
        assert!(units > 0, "{what}: no unit ran");
        assert_eq!(gate, 0, "{what}");
        let report = plain(query, subject, threads, extra);
        assert!(report == reference, "{what}: the plain report differs");
    }
    reference
}

// Short queries (600 and 2,000 letters) against many short subjects and against one genome, at the
// default threshold, below it, and with another matrix.
#[test]
fn a_short_query_takes_the_units() {
    let dir = scratch("losat-tblastx-unit-gate-short");
    let set = pieces(&dir);
    let genome = fasta("PemoMJNVA.fasta");
    for length in [300, 1_000] {
        let q = query(&dir, "MelaMJNV.fasta", length);
        for extra in [&[][..], &["-threshold", "11"], &["-matrix", "BLOSUM45"]] {
            for subject in [&set, &genome] {
                let report = units_give_the_reference_report(&q, subject, &[1, 2, 8], extra);
                assert!(!report.is_empty(), "{length} {extra:?}: no hits");
            }
        }
    }
}

// Queries of 6 kb (12,000 letters) and of 70 kb (a reference table of 2^18 cells).
#[test]
fn a_longer_query_takes_the_units() {
    let dir = scratch("losat-tblastx-unit-gate-longer");
    let set = pieces(&dir);
    let q = query(&dir, "MjeNMV.fasta", 6_000);
    for subject in [&set, &fasta("PemoMJNVA.fasta")] {
        let report = units_give_the_reference_report(&q, subject, &[1, 2, 4], &[]);
        assert!(!report.is_empty());
    }
    let q = query(&dir, "MelaMJNV.fasta", 70_000);
    assert!(!units_give_the_reference_report(&q, &set, &[1], &[]).is_empty());
}

// Batches with little or nothing to search: a query with no word of three codons, one of N alone,
// each by itself and before a query with hits, and a subject too short to search. The exit code
// and the report are those of the reference frame loop.
#[test]
fn a_batch_with_nothing_to_search_ends_as_on_the_reference_loop() {
    let dir = scratch("losat-tblastx-unit-gate-nothing");
    let hits = &letters(&fasta("MelaMJNV.fasta"))[..300];
    let hits_file = write_fasta(dir.join("hits.fna"), &[("hits", hits)], 70);
    let long = std::fs::read_to_string(hits_file).unwrap();
    let set = pieces(&dir);
    let tiny = write_fasta(dir.join("tiny.fna"), &[("tiny", "ACGTACG")], 7);
    let run = |q: &Path, s: &Path, threads: &str, switches: &[(&str, &str)]| {
        losat()
            .vars(switches)
            .arg("tblastx")
            .query(q)
            .subject(s)
            .args(["-outfmt", "7"])
            .threads(threads)
            .run()
    };
    let q = dir.join("q.fna");
    for head in ["ACGTACG", "AC", &"N".repeat(200), &"N".repeat(5)] {
        for tail in ["", &long] {
            std::fs::write(&q, format!(">head\n{head}\n{tail}")).unwrap();
            if !tail.is_empty() {
                // The units take the batch, not the frame loop.
                let (_, units, gate) = tblastx(&q, &set, 1, &[], &[]);
                assert_eq!((units > 0, gate), (true, 0), "{} letters", head.len());
            }
            for subject in [&set, &tiny] {
                let reference = run(&q, subject, "1", &[REFERENCE]);
                for threads in ["1", "2", "8"] {
                    assert!(
                        run(&q, subject, threads, &[]) == reference,
                        "{} letters {:.1}, {} more, {}, threads {threads}",
                        head.len(),
                        head,
                        tail.len(),
                        subject.display()
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:503-509
// Two of the gates run in the reference frame loop: the one-hit word finder, and `-lcase_masking`
// with a threshold beyond `Int4`, which NCBI turns into `INT4_MIN`: every word is then a hit, also
// one on the sentinel after a frame, where a range can end. The same subject without one of the two
// options takes the units.
#[test]
fn the_gates_keep_the_reference_loop() {
    let dir = scratch("losat-tblastx-unit-gate-gates");
    // A short query: at INT4_MIN every query word is in every cell of the lookup table.
    let q = query(&dir, "MelaMJNV.fasta", 150);
    let mut bases = letters(&fasta("MelaMJNV.fasta")).into_bytes();
    bases.truncate(1_000);
    bases[60..90].make_ascii_lowercase();
    let subject = write_fasta(dir.join("lower.fna"), &[("lower", bases)], 70);
    for (extra, gate) in [
        (&["-window_size", "0"][..], 1),
        (&["-lcase_masking", "-threshold", "3e9"], 1),
        (&["-lcase_masking"], 0),
        (&["-threshold", "3e9"], 0),
    ] {
        for threads in [1, 4] {
            let (report, units, gates) = tblastx(&q, &subject, threads, extra, &[]);
            assert!(!report.is_empty(), "{extra:?} threads {threads}: no hits");
            if extra.len() == 3 {
                // The report of NCBI BLAST+ 2.17.0 (`tblastx -lcase_masking -threshold 3e9
                // -outfmt 6` on the same files): its length and digest.
                let digest = (report.len(), fnv1a64(&report));
                assert_eq!(digest, (7_219, 0x3365_92e9_3cd2_dff5), "threads {threads}");
            }
            assert_eq!(
                (units == 0, gates),
                (gate == 1, gate),
                "{extra:?} threads {threads}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443
// A database whose alias file says LENGTH 0 has the word cutoffs of each subject. The rows
// db.cnt.l0txr.tx and .tx.e1 of the database manifest hold NCBI's reports, which the units give
// now; the two-hit word finder of the frame loop reads the same cutoffs.
#[test]
fn the_frame_loop_reads_each_subjects_cutoffs() {
    let tests = test_file("db_search");
    let run = |evalue: &str, switches: &[(&str, &str)]| {
        let searched = losat()
            .env("LOSAT_X_STATS", "1")
            .vars(switches)
            .arg("tblastx")
            .query(tests.join("taxfilter/q.fna"))
            .db(tests.join("dbcounts/l0txr"))
            .args(["-evalue", evalue, "-num_threads", "1"])
            .args(["-outfmt", "6 std score"])
            .ok();
        let [units, _] = tblastx_path(&searched.stderr);
        (searched.stdout, units == 0)
    };
    for evalue in ["10", "1"] {
        let (report, frame_loop) = run(evalue, &[]);
        assert!(!report.is_empty() && !frame_loop, "-evalue {evalue}");
        assert_eq!(
            run(evalue, &[REFERENCE]),
            (report, true),
            "-evalue {evalue}"
        );
    }
}
