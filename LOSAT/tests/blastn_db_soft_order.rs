//! BLASTN's `-db_soft_mask` with masks stored out of order: the scan ranges of a sequence step
//! back, and which hits NCBI still finds there depends on the dead cells that every earlier insert
//! of the search left in its diagonal hash (`s_BlastDiagHashInsert`, na_ungapped.c:396-449).
//!
//! The databases are made here by `losat makeblastdb -mask_data`; the expected rows are NCBI
//! BLAST+ 2.17.0's with `-num_threads 1` (`tests/fixtures/db_soft_order/`, README.md there). No
//! test runs NCBI's programs.
//! - `two_subjects`: a sequence whose ranges ascend leaves two cells in a bucket; the next one's
//!   ranges are 1000-1499, then 100-599. The dc-megablast stage must keep every chunk of such a
//!   search on NCBI's chains (`LOSAT_X_DCLATEST`'s maps leave no cells there), also when the two
//!   sequences are two databases of one search and only the last one's masks are out of order.
//! - `in_order`: the same sequences with masks in the order of their start (nested, touching and
//!   overlapping ones too): every chunk stays on the maps.
//! - `short_subject`: a sequence shorter than a word lies between the two. It has no hits, but it
//!   moves the diagonal offset on, which decides with `-off_diagonal_range` whether the last
//!   sequence's first inserts take over the first one's cells.
//! - `small_window`: `-window_size` below the word size, where a single word's insert takes over
//!   cells more than window + 1 behind.
//! - `one_long` (generated): the letters of `two_subjects` in one sequence of 200,000 letters. At
//!   four threads its seeds go through the partitioned stage, whose tables must take the chains
//!   over as one thread does.
//! - `two_chunks` (generated): the same in one sequence of 5,200,000 letters, which is searched in
//!   two chunks. The second chunk steps back and reads the cells that the first one left, so the two
//!   must be searched in order on one table at any thread count.
//! - `several_subjects` (generated): `two_subjects`' first sequence, made long so that it keeps one
//!   thread busy, then its second one twelve times. A thread that searched any of those on a table
//!   without the first one's cells would report other rows. With the masks in order
//!   (`several_in_order`) the same database is searched in parallel.

use std::path::{Path, PathBuf};

use crate::support::{argument, losat, makeblastdb, scratch, LosatCommand, Reach, RunDir};

fn fixture(name: &str) -> PathBuf {
    crate::support::fixture("db_soft_order").join(name)
}

/// `losat makeblastdb` of `fasta` with the masks of `masks` (algorithm 11) as `dir/<case>`.
fn make_db(dir: &Path, case: &str, fasta: &Path, masks: &Path) -> PathBuf {
    let db = dir.join(case);
    makeblastdb(fasta, "nucl", &db, &["-mask_data", &argument(masks)]);
    db
}

/// The report (`-outfmt 6`) of `query` against `db` with `-db_soft_mask 11`.
fn search(query: &Path, db: &Path, args: &[&str], threads: &str, vars: &[(&str, &str)]) -> Vec<u8> {
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg("-db")
        .arg(db)
        .args(["-db_soft_mask", "11", "-dust", "no", "-evalue", "1000"])
        .args(args)
        .args(["-outfmt", "6", "-num_threads", threads])
        .vars(vars)
        .silent();
    output.stdout
}

/// Each search of `(rows file, options)` of a frozen case at one thread against NCBI's rows.
fn check(case: &str, searches: &[(&str, &str)]) {
    let dir = scratch(&format!("losat-soft-order-{case}"));
    let fasta = fixture(&format!("{case}.fna"));
    let db = make_db(&dir, case, &fasta, &fixture(&format!("{case}.asnt")));
    let query = fixture(&format!("{case}.q.fna"));
    let mut failed = Vec::new();
    for (rows, options) in searches {
        let expected = std::fs::read(fixture(&format!("{case}.{rows}.6.out"))).unwrap();
        assert!(!expected.is_empty(), "{rows}: no rows");
        let args: Vec<&str> = options.split(' ').collect();
        let report = search(&query, &db, &args, "1", &[]);
        if report != expected {
            failed.push(format!("{options}:\n{}", String::from_utf8_lossy(&report)));
        }
    }
    assert!(
        failed.is_empty(),
        "{case}: rows differ from NCBI's: {failed:#?}"
    );
}

#[test]
fn a_step_back_reads_the_cells_an_ascending_sequence_left() {
    check(
        "two_subjects",
        &[
            ("dc", "-task dc-megablast"),
            ("dc_ungapped", "-task dc-megablast -ungapped"),
        ],
    );
}

#[test]
fn a_sequence_shorter_than_a_word_moves_the_offset_on() {
    check(
        "short_subject",
        &[
            (
                "megablast_range80",
                "-task megablast -word_size 16 -window_size 100 -off_diagonal_range 80",
            ),
            (
                "dc_range80",
                "-task dc-megablast -window_size 100 -off_diagonal_range 80",
            ),
        ],
    );
}

#[test]
fn a_window_below_the_word_size_takes_over_cells_as_ncbi() {
    check(
        "small_window",
        &[
            (
                "megablast_20_12",
                "-task megablast -word_size 20 -window_size 12",
            ),
            (
                "megablast_20_12_ungapped",
                "-task megablast -ungapped -word_size 20 -window_size 12",
            ),
            ("blastn_15_10", "-task blastn -word_size 15 -window_size 10"),
            (
                "blastn_15_10_ungapped",
                "-task blastn -ungapped -word_size 15 -window_size 10",
            ),
        ],
    );
}

/// The sides of `LOSAT_X_DCLATEST` (the maps, the chains) in a dc-megablast search of
/// `two_subjects`' query, and its report.
fn dc_sides(db: &Path, threads: &str) -> ((bool, bool), Vec<u8>) {
    let reach = Reach::new("soft-order");
    let query = fixture("two_subjects.q.fna");
    let task = ["-task", "dc-megablast"];
    let report = search(&query, db, &task, threads, &[reach.var()]);
    (reach.sides("LOSAT_X_DCLATEST"), report)
}

#[test]
fn masks_in_order_stay_on_the_maps() {
    let dir = scratch("losat-soft-order-in_order");
    let fasta = fixture("two_subjects.fna");
    let db = make_db(&dir, "in_order", &fasta, &fixture("in_order.asnt"));
    let expected = std::fs::read(fixture("in_order.dc.6.out")).unwrap();
    assert!(!expected.is_empty());
    let (sides, report) = dc_sides(&db, "1");
    assert_eq!(
        String::from_utf8_lossy(&report),
        String::from_utf8_lossy(&expected),
        "rows differ from NCBI's"
    );
    assert_eq!(sides, (true, false), "a chunk left the maps");
}

/// `two_subjects` as two databases, `volume_1` with its masks in order and `volume_2` with the masks
/// that step back.
#[test]
fn one_sequence_out_of_order_in_the_last_volume_moves_every_chunk_to_the_chains() {
    let dir = scratch("losat-soft-order-volumes");
    let text = std::fs::read_to_string(fixture("two_subjects.fna")).unwrap();
    let second = text[1..].find('>').unwrap() + 1;
    let names: Vec<String> = [("volume_1", &text[..second]), ("volume_2", &text[second..])]
        .into_iter()
        .map(|(name, letters)| {
            let fasta = dir.join(format!("{name}.fna"));
            std::fs::write(&fasta, letters).unwrap();
            let db = make_db(&dir, name, &fasta, &fixture(&format!("{name}.asnt")));
            db.to_str().unwrap().to_owned()
        })
        .collect();
    let both = PathBuf::from(names.join(" "));
    let (sides, report) = dc_sides(&both, "1");
    assert_eq!(sides, (false, true), "a chunk stayed on the maps");
    let expected = std::fs::read(fixture("volumes.dc.6.out")).unwrap();
    assert_eq!(
        String::from_utf8_lossy(&report),
        String::from_utf8_lossy(&expected),
        "rows differ from NCBI's"
    );
}

/// The two sequences of `two_subjects`.
fn two_sequences() -> [String; 2] {
    let text = std::fs::read_to_string(fixture("two_subjects.fna")).unwrap();
    let mut sequences = text.lines().filter(|line| !line.starts_with('>'));
    [(); 2].map(|()| sequences.next().unwrap().to_owned())
}

/// Writes `masks` (from, to and the sequence's number from 1, the masks of a sequence together) as
/// algorithm 11's into `path`.
fn write_masks(path: &Path, masks: &[(usize, usize, usize)]) {
    let sequences: Vec<String> = masks
        .chunk_by(|a, b| a.2 == b.2)
        .map(|masks| {
            let masks: Vec<String> = masks
                .iter()
                .map(|(from, to, id)| format!("{{ from {from}, to {to}, id local id {id} }}"))
                .collect();
            format!(" packed-int {{\n{}\n }}", masks.join(",\n"))
        })
        .collect();
    std::fs::write(
        path,
        format!(
            "Blast-db-mask-info ::= {{\n algo-id 2,\n algo-program dust,\n algo-options \"step \
             back\",\n masks {{\n masks {{\n{}\n }},\n more FALSE\n }}\n}}\n",
            sequences.join(",\n")
        ),
    )
    .unwrap();
}

/// The masks that leave `ranges` of the first `length` letters of sequence `id` as its scan ranges, in
/// this order (between two pairs of masks the complement leaves nothing).
fn masks_around(ranges: &[(usize, usize)], length: usize, id: usize) -> Vec<(usize, usize, usize)> {
    ranges
        .iter()
        .flat_map(|&(from, to)| [(0, from - 1, id), (to + 1, length - 1, id)])
        .collect()
}

/// Writes `<case>.fna` and `<case>.asnt` into `dir`: `length` letters of a fixed generator with
/// `two_subjects`' first sequence at 0 and its second at `second` (a multiple of 512 after the start
/// of its chunk: its diagonals keep their buckets), and masks that leave the ranges 900-1199, and
/// 1000-1499 and 100-599 from `second`, in this order. The last letter has no mask: the list of a
/// chunk's ranges ends at the first one that starts at the chunk's end or after
/// (`SubjectSplitState::next_chunk`), as one after a mask up to the last letter would.
fn write_one_sequence(dir: &Path, case: &str, length: usize, second: usize) {
    let mut state = 0x5EED_0006_u64;
    let mut letters: Vec<u8> = (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect();
    for (at, sequence) in [0, second].into_iter().zip(two_sequences()) {
        letters[at..at + sequence.len()].copy_from_slice(sequence.as_bytes());
    }
    let fasta = format!(">one\n{}\n", String::from_utf8(letters).unwrap());
    std::fs::write(dir.join(format!("{case}.fna")), fasta).unwrap();
    let ranges = [
        (900, 1_199),
        (second + 1_000, second + 1_499),
        (second + 100, second + 599),
    ];
    write_masks(
        &dir.join(format!("{case}.asnt")),
        &masks_around(&ranges, length - 1, 1),
    );
}

/// `DB_SOFT_ORDER_DIR=<dir>` keeps the generated inputs there.
#[test]
fn the_partitions_keep_the_cells_of_one_long_sequence() {
    let run_dir = RunDir::new("DB_SOFT_ORDER_DIR", "losat-soft-order-one_long");
    let dir: &Path = &run_dir;
    write_one_sequence(dir, "one_long", 200_000, 102_400);
    let fasta = dir.join("one_long.fna");
    let db = make_db(dir, "one_long", &fasta, &dir.join("one_long.asnt"));
    let query = fixture("two_subjects.q.fna");
    let expected = std::fs::read(fixture("one_long.dc.6.out")).unwrap();
    for threads in ["1", "4"] {
        let reach = Reach::new("soft-order");
        let report = search(
            &query,
            &db,
            &["-task", "dc-megablast"],
            threads,
            &[reach.var()],
        );
        assert!(
            report == expected,
            "{threads} threads: rows differ from NCBI's:\n{}",
            String::from_utf8_lossy(&report)
        );
        assert_eq!(
            reach.sides("LOSAT_X_DCLATEST"),
            (false, true),
            "{threads} threads: not on the chains"
        );
        assert_eq!(
            reach.sides("LOSAT_X_PAIRPARFOLD").0,
            threads == "4",
            "{threads} threads: the partitioned stage"
        );
    }
}

#[test]
fn the_chunks_of_a_sequence_that_steps_back_are_searched_in_order() {
    let run_dir = RunDir::new("DB_SOFT_ORDER_DIR", "losat-soft-order-two_chunks");
    let dir: &Path = &run_dir;
    // The second chunk starts at 5,000,000 less the chunks' overlap.
    write_one_sequence(dir, "two_chunks", 5_200_000, 4_999_900 + 102_400);
    let db = make_db(
        dir,
        "two_chunks",
        &dir.join("two_chunks.fna"),
        &dir.join("two_chunks.asnt"),
    );
    let query = fixture("two_subjects.q.fna");
    let expected = std::fs::read(fixture("two_chunks.dc.6.out")).unwrap();
    for threads in ["1", "2", "4"] {
        let report = search(&query, &db, &["-task", "dc-megablast"], threads, &[]);
        assert!(
            report == expected,
            "{threads} threads: rows differ from NCBI's:\n{}",
            String::from_utf8_lossy(&report)
        );
    }
}

/// `several_subjects` at 1, 2 and 4 threads, with the masks out of order and in order: NCBI's rows,
/// and the sequences searched one after another only where the masks are out of order
/// (`LOSAT_X_BNDBSTREAM`'s sides: the parallel stage, the one-thread loop).
#[test]
fn sequences_that_step_back_are_searched_in_order_and_others_in_parallel() {
    const FIRST: usize = 2_000_000;
    const LENGTH: usize = 20_000;
    let run_dir = RunDir::new("DB_SOFT_ORDER_DIR", "losat-soft-order-several_subjects");
    let dir: &Path = &run_dir;
    let [first, second] = two_sequences();
    let padded =
        |sequence: &str, length| sequence.to_owned() + &"A".repeat(length - sequence.len());
    let mut fasta = format!(">p\n{}\n", padded(&first, FIRST));
    for i in 1..=12 {
        fasta.push_str(&format!(">t{i}\n{}\n", padded(&second, LENGTH)));
    }
    let letters = dir.join("several_subjects.fna");
    std::fs::write(&letters, fasta).unwrap();
    let query = fixture("two_subjects.q.fna");
    let ranges = [(1_000, 1_499), (100, 599)];
    for (case, in_order) in [("several_subjects", false), ("several_in_order", true)] {
        let masks: Vec<_> = (2..=13)
            .flat_map(|id| {
                if in_order {
                    vec![(0, 99, id), (600, 999, id), (1_500, LENGTH - 1, id)]
                } else {
                    masks_around(&ranges, LENGTH, id)
                }
            })
            .collect();
        let asnt = dir.join(format!("{case}.asnt"));
        write_masks(&asnt, &masks);
        let db = make_db(dir, case, &letters, &asnt);
        let expected = std::fs::read(fixture(&format!("{case}.dc.6.out"))).unwrap();
        for threads in ["1", "2", "4"] {
            let reach = Reach::new("soft-order");
            let report = search(
                &query,
                &db,
                &["-task", "dc-megablast"],
                threads,
                &[reach.var()],
            );
            assert!(
                report == expected,
                "{case}, {threads} threads: rows differ from NCBI's:\n{}",
                String::from_utf8_lossy(&report)
            );
            if threads != "1" {
                assert_eq!(
                    reach.sides("LOSAT_X_BNDBSTREAM"),
                    (in_order, !in_order),
                    "{case}, {threads} threads: the schedule of the sequences"
                );
            }
        }
    }
}
