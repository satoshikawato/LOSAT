//! TBLASTX's unit path on masked subjects (`-lcase_masking`, `-db_soft_mask`, `-db_hard_mask`):
//! `XMasks` and "Masked subjects" in the module doc of `src/algorithm/tblastx/x_pair_par.rs`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-311
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-516
//! NCBI scans the ranges that the masks leave of a chunk. The units scan the same ranges, so a
//! report may not depend on the path: the tests compare the default's reports with those of the
//! reference frame loop (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, a gate) and read
//! `[X_STATS] PAIRPAR ... units= fallback_gate=` to see that each arm took its path. That the
//! reports are NCBI's is the business of the fixtures (`db_search_manifest/tblastx.tmask.tsv`,
//! the `-lcase_masking` rows, `tblastx_db_soft_lead.rs`).

use std::path::{Path, PathBuf};

use crate::support::{
    expect_counts, fasta, letters, losat, manifest::manifest_rows, manifest::row_run, scratch,
    tblastx_path, write_fasta, LosatCommand, Reach,
};

const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
/// The reference frame loop, for every batch.
const REFERENCE: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");
const LCASE: &str = "-lcase_masking";

/// The report of a `-subject` search and its stderr.
fn tblastx(
    query: &Path,
    subject: &Path,
    threads: u32,
    extra: &[&str],
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .vars(switches)
        .arg("tblastx")
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6 std score qframe sframe"])
        .threads(threads)
        .args(extra)
        .ok();
    (run.stdout, run.stderr)
}

/// The default's report at 1 and 4 threads is the reference frame loop's, with and without
/// LOSAT_X_STATS (which clears the units' diagonal table before every unit); the units took the
/// default's batch and not the reference's. Returns the report.
#[track_caller]
fn units_give_the_reference_report(query: &Path, subject: &Path, extra: &[&str]) -> Vec<u8> {
    let (reference, stderr) = tblastx(query, subject, 1, extra, &[STATS, REFERENCE]);
    assert_eq!(tblastx_path(&stderr), [0, 1], "the reference frame loop");
    assert!(!reference.is_empty(), "{extra:?}: no hits");
    for threads in [1, 4] {
        let what = format!("{} {extra:?} threads {threads}", subject.display());
        let (report, stderr) = tblastx(query, subject, threads, extra, &[STATS]);
        assert!(report == reference, "{what}: the report differs");
        let [units, gate] = tblastx_path(&stderr);
        assert!(units > 0 && gate == 0, "{what}: units {units} gate {gate}");
        let (report, _) = tblastx(query, subject, threads, extra, &[]);
        assert!(report == reference, "{what}: the plain report differs");
    }
    reference
}

/// Lengths that vary without a pattern (a linear congruential generator).
struct Lengths(u32);

impl Lengths {
    fn next(&mut self, from: usize, to: usize) -> usize {
        self.0 = self.0.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        from + (self.0 >> 16) as usize % (to - from + 1)
    }
}

/// `bases` with runs of `masked` lower-case letters between `open` upper-case ones.
fn many_masks(
    bases: &str,
    lengths: &mut Lengths,
    open: (usize, usize),
    masked: (usize, usize),
) -> Vec<u8> {
    let mut bases = bases.as_bytes().to_vec();
    let mut at = 0;
    while at < bases.len() {
        at += lengths.next(open.0, open.1);
        let end = (at + lengths.next(masked.0, masked.1)).min(bases.len());
        if at < end {
            bases[at..end].make_ascii_lowercase();
        }
        at = end.max(at);
    }
    bases
}

/// Three queries: a batch of several query groups.
fn queries(dir: &Path) -> PathBuf {
    let mela = letters(&fasta("MelaMJNV.fasta"));
    let pemo = letters(&fasta("PemoMJNVA.fasta"));
    write_fasta(
        dir.join("queries.fna"),
        &[
            ("q1", &mela[..3_000]),
            ("q2", &mela[9_000..10_100]),
            ("q3", &pemo[2_000..3_301]),
        ],
        70,
    )
}

// Subjects of every length modulo 3 (the frames of a strand differ by a letter, so the shorter
// ones' last range can end on the NULLB after them):
// - ranges of 1 to 60 bases, many of them shorter than a word, and longer ones a two-hit pair fits;
// - a first and a last range of 1 to 12 bases, so a first range below a word at the start of the
//   frames of both strands, which the scan raises to one word;
// - wholly lower case, lower case at both ends, and no lower case beside them in the same search.
#[test]
fn masked_subjects_take_the_units() {
    let dir = scratch("losat-tblastx-soft-units");
    let queries = queries(&dir);
    let mela = letters(&fasta("MelaMJNV.fasta"));
    let pemo = letters(&fasta("PemoMJNVA.fasta"));
    let mut lengths = Lengths(1);
    let mut set: Vec<(String, Vec<u8>)> = Vec::new();
    for (i, open) in [(1, 60), (1, 14), (40, 200)].into_iter().enumerate() {
        for length in [3_000, 3_001, 3_002] {
            for (name, source) in [("mela", &mela[..]), ("pemo", &pemo[2_000..])] {
                let letters = many_masks(&source[..length], &mut lengths, open, (1, 20));
                set.push((format!("{name}{i}.{length}"), letters));
            }
        }
    }
    for edge in 1..=12 {
        let mut letters = mela.as_bytes()[9_000..10_100 + edge % 3].to_vec();
        let end = letters.len();
        letters[edge..edge + 50].make_ascii_lowercase();
        letters[end - edge - 40..end - edge].make_ascii_lowercase();
        set.push((format!("edge{edge}"), letters));
    }
    let piece = &mela.as_bytes()[500..2_500];
    set.push(("lower".to_owned(), piece.to_ascii_lowercase()));
    let mut ends = piece.to_vec();
    ends[..100].make_ascii_lowercase();
    ends[1_900..].make_ascii_lowercase();
    set.push(("ends".to_owned(), ends));
    set.push(("plain".to_owned(), piece.to_vec()));
    let subjects = write_fasta(dir.join("masked.fna"), &set, 70);
    for extra in [
        &[LCASE][..],
        &[LCASE, "-seg", "no", "-threshold", "10"],
        &[LCASE, "-window_size", "12"],
        &[LCASE, "-subject_besthit"],
        &[LCASE, "-matrix", "BLOSUM45"],
    ] {
        let report = units_give_the_reference_report(&queries, &subjects, extra);
        let (unmasked, _) = tblastx(&queries, &subjects, 1, &extra[1..], &[]);
        assert!(report != unmasked, "{extra:?}: the masks change the report");
    }
    // The subjects one by one, so that none hides behind another's hits.
    for (name, letters) in &set {
        let subject = write_fasta(dir.join("one.fna"), &[(name, letters)], 70);
        let extra = [LCASE, "-seg", "no"];
        let (reference, stderr) = tblastx(&queries, &subject, 1, &extra, &[STATS, REFERENCE]);
        assert_eq!(tblastx_path(&stderr), [0, 1], "{name}");
        let (report, stderr) = tblastx(&queries, &subject, 1, &extra, &[STATS]);
        let [units, gate] = tblastx_path(&stderr);
        assert!(units > 0 && gate == 0, "{name}: units {units} gate {gate}");
        assert!(report == reference, "{name}: the report differs");
    }
}

// The forms of a unit's scan: a masked diagonal table (a chunk longer than the reference table,
// LOSAT_X_TBXUNITMASK), slices of the query group (LOSAT_X_TBXQSLICE), extensions in batches
// (LOSAT_X_TBXEXTBATCH) and the full init HSP lists (LOSAT_X_SEEDCOMPACT=0).
#[test]
fn every_form_of_the_unit_scan_takes_the_ranges() {
    let dir = scratch("losat-tblastx-soft-units-forms");
    let genome = letters(&fasta("PemoMJNVA.fasta"));
    let masked = many_masks(&genome, &mut Lengths(7), (1, 400), (1, 60));
    let genome = write_fasta(dir.join("genome.fna"), &[("genome", masked)], 70);

    let short = letters(&fasta("MjeNMV.fasta"));
    let short = write_fasta(dir.join("short.fna"), &[("short", &short[..1_900])], 70);
    units_give_the_reference_report(&short, &genome, &[LCASE]);
    let (_, stderr) = tblastx(&short, &genome, 1, &[LCASE], &[STATS]);
    let [units, _] = tblastx_path(&stderr);
    assert_eq!(
        expect_counts(&stderr, "[X_STATS] TBXUNITMASK ", ["units_masked"]),
        [units],
        "every unit on a masked table"
    );

    let long = letters(&fasta("MelaMJNV.fasta"));
    let long = write_fasta(dir.join("long.fna"), &[("long", &long[..45_000])], 70);
    let reference = units_give_the_reference_report(&long, &genome, &[LCASE]);
    let slices = ("LOSAT_X_TBXQSLICE", "4096");
    let batched = ("LOSAT_X_TBXEXTBATCH", "2");
    let full_lists = ("LOSAT_X_SEEDCOMPACT", "0");
    for switches in [
        &[slices][..],
        &[batched],
        &[slices, batched],
        &[full_lists],
        &[slices, full_lists],
    ] {
        for threads in [1, 4] {
            let reach = Reach::new("soft-units");
            let mut arm = switches.to_vec();
            arm.push(reach.var());
            let (report, _) = tblastx(&long, &genome, threads, &[LCASE], &arm);
            assert!(report == reference, "{switches:?} threads {threads}");
            if cfg!(any(target_arch = "x86_64", target_arch = "aarch64")) {
                for (name, _) in switches.iter().filter(|&&(_, value)| value != "0") {
                    assert!(
                        reach.sides(name).0,
                        "{switches:?} threads {threads}: {name}"
                    );
                }
            }
        }
    }
}

/// A query protein's coding DNA (that of `tblastx_db_soft_lead.rs`) and its residues' number.
const QX: &str = concat!(
    "GGTATGCTTCATGTGTGGTGTCACATGTTTCTACTTGAAATGAAGTTTGAAAAGTTGTACCAAATAAAGTACATACGCGTGTACGTAATCAT",
    "GATCAAGAGATACTACCGCTATTGGATGTGCATACATGCCTTGTTAAAAGAACTGCCGGTTTGCTGGAAAATGTACTACTATCGTGAT"
);

/// `residues` codons of A with QX at the residues `copies` of frame +1, the residues `masks`
/// (from, past the end) in lower case, and `tail` more letters.
fn long_subject(
    residues: usize,
    tail: usize,
    copies: &[usize],
    masks: &[(usize, usize)],
) -> Vec<u8> {
    let mut letters = vec![b'A'; 3 * residues + tail];
    for copy in copies {
        letters[3 * copy..3 * copy + QX.len()].copy_from_slice(QX.as_bytes());
    }
    for &(from, to) in masks {
        letters[3 * from..3 * to].make_ascii_lowercase();
    }
    letters
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:286-307
// Frames longer than a chunk (MAX_DBSEQ_LEN, 5,000,000 residues; chunks start at 0, 4,999,900 and
// 9,999,800). Frames of A read K and F, which give no word hit with the query.
// - `inner`: the one range of the second of three chunks starts at its last letter, inside a copy
//   of the query: the word raised there reads the frame's next letters, which the units leave out,
//   and the third chunk finds the copy.
// - `last`: the last chunk's one range starts at the frame's last letter (a word on the NULLB); the
//   copies lie in the first chunk and, cut by a mask, across the chunks' overlap.
// - `gone`: a mask over the whole second and last chunk but the letters both chunks share.
#[test]
fn chunks_of_a_long_frame_take_their_ranges() {
    let dir = scratch("losat-tblastx-soft-units-chunks");
    let query = write_fasta(dir.join("q.fna"), &[("q", QX)], 70);
    let inner = long_subject(
        10_000_500,
        1,
        &[1_000, 9_999_890],
        &[(4_999_850, 9_999_899)],
    );
    let last = long_subject(
        5_100_000,
        0,
        &[2_000, 4_999_870],
        &[
            (3_000, 3_100),
            (4_999_893, 4_999_895),
            (4_999_899, 5_099_999),
        ],
    );
    let gone = long_subject(
        5_100_000,
        2,
        &[4_999_935, 5_050_000],
        &[(5_000_000, 5_100_000)],
    );
    let subjects = write_fasta(
        dir.join("long.fna"),
        &[("inner", inner), ("last", last), ("gone", gone)],
        80,
    );
    let report = units_give_the_reference_report(&query, &subjects, &[LCASE, "-seg", "no"]);
    let report = String::from_utf8(report).expect("a text report");
    // The copy at 9,999,890 from the third chunk, found right of the mask and extended to its start.
    for (subject, from) in [("inner", 9_999_890), ("last", 2_000), ("gone", 4_999_935)] {
        let start = (3 * from + 1).to_string();
        assert!(
            report.lines().any(|line| {
                let cells: Vec<&str> = line.split('\t').collect();
                cells[1] == subject && cells[8] == start
            }),
            "{subject}: no HSP from {start}\n{report}"
        );
    }
    assert!(!report.contains(&(3 * 5_050_000 + 1).to_string()));
}

/// The rows of tblastx.tmask.tsv whose masks only the frame loop can follow.
/// ([600, 700) before [300, 390), and [600, 750) with [700, 800)).
const FRAME_LOOP_ROWS: [&str; 2] = ["db.tmask.tx.soft.th2.11.6", "db.tmask.tx.hard.th1.15.6"];

// The masked databases of the TBLASTX manifest: soft masks in the order of their start and hard
// masks apart take the units, soft masks out of order and overlapping hard ones the frame loop.
#[test]
fn masked_databases_take_the_units_unless_their_scans_go_back() {
    let mut frame_loop = Vec::new();
    let mut units_rows = 0;
    for row in manifest_rows("tblastx.tmask.tsv", "db.tmask.tx.") {
        if row.rc != 0 || row.kind != "ncbi" || row.extra.contains("-window_size 0") {
            continue;
        }
        let what = &row.row_id;
        let (rc, reference, stderr) = row_run(&row, 1, &[STATS, REFERENCE]);
        assert_eq!(rc, Some(0), "{what}");
        let stderr = String::from_utf8(stderr).expect("a text stderr");
        assert_eq!(tblastx_path(&stderr)[0], 0, "{what}: the reference arm");
        for threads in [1, 4] {
            let (rc, report, stderr) = row_run(&row, threads, &[STATS]);
            assert_eq!(rc, Some(0), "{what}");
            assert!(report == reference, "{what} threads {threads}: differs");
            let stderr = String::from_utf8(stderr).expect("a text stderr");
            match tblastx_path(&stderr) {
                [0, gate] if gate > 0 => frame_loop.push(format!("{what} {threads}")),
                [units, 0] if units > 0 => units_rows += 1,
                path => panic!("{what} threads {threads}: units, gate {path:?}"),
            }
        }
    }
    let expected: Vec<String> = FRAME_LOOP_ROWS
        .iter()
        .flat_map(|row| [1, 4].map(|threads| format!("{row} {threads}")))
        .collect();
    assert_eq!(frame_loop, expected);
    assert!(units_rows > 0);
}
