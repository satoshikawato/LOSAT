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
//!   over and give them back as one thread does.
//!
//! Several sequences at two threads or more are not tested: each worker's table then starts from
//! its own sequences, so such a search can differ from one thread.

use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `blastn_db_search.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/db_soft_order")
        .join(name)
}

/// A directory of its own per test and process.
fn test_dir(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("losat-soft-order-{test}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// `losat makeblastdb` of `fasta` with the masks of `masks` (algorithm 11) as `dir/<case>`.
fn make_db(dir: &Path, case: &str, fasta: &Path, masks: &Path) -> PathBuf {
    let db = dir.join(case);
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(fasta)
        .args(["-dbtype", "nucl", "-out"])
        .arg(&db)
        .arg("-mask_data")
        .arg(masks)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb {case}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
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
        .envs(vars.iter().copied())
        .output()
        .expect("run losat blastn");
    assert!(
        output.status.success() && output.stderr.is_empty(),
        "{args:?} at {threads} threads: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

/// Each search of `(rows file, options)` of a frozen case at one thread against NCBI's rows.
fn check(case: &str, searches: &[(&str, &str)]) {
    let dir = test_dir(case);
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
    std::fs::remove_dir_all(&dir).unwrap();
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
    let reach = reach_support::Reach::new("soft-order");
    let query = fixture("two_subjects.q.fna");
    let task = ["-task", "dc-megablast"];
    let report = search(&query, db, &task, threads, &[reach.var()]);
    (reach.sides("LOSAT_X_DCLATEST"), report)
}

#[test]
fn masks_in_order_stay_on_the_maps() {
    let dir = test_dir("in_order");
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
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `two_subjects` as two databases, `volume_1` with its masks in order and `volume_2` with the masks
/// that step back.
#[test]
fn one_sequence_out_of_order_in_the_last_volume_moves_every_chunk_to_the_chains() {
    let dir = test_dir("volumes");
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
    // The rows of several sequences at two threads or more are not compared (see the top).
    assert!(!dc_sides(&both, "4").0 .0, "4 threads: a chunk on the maps");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Writes `one_long.fna` and `one_long.asnt` into `dir`: 200,000 letters of a fixed generator with
/// `two_subjects`' first sequence at 0 and its second at 102,400 (200 x 512: its diagonals keep
/// their buckets), and masks that leave the ranges 900-1199, 103,400-103,899 and 102,500-102,999
/// in this order (between two pairs of masks the complement leaves nothing).
fn write_one_long(dir: &Path) {
    const LENGTH: usize = 200_000;
    const SECOND: usize = 102_400;
    let mut state = 0x5EED_0006_u64;
    let mut letters: Vec<u8> = (0..LENGTH)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect();
    let text = std::fs::read_to_string(fixture("two_subjects.fna")).unwrap();
    let sequences: Vec<&str> = text.lines().filter(|line| !line.starts_with('>')).collect();
    assert_eq!(sequences.len(), 2);
    for (at, sequence) in [0, SECOND].into_iter().zip(sequences) {
        letters[at..at + sequence.len()].copy_from_slice(sequence.as_bytes());
    }
    let fasta = format!(">one\n{}\n", String::from_utf8(letters).unwrap());
    std::fs::write(dir.join("one_long.fna"), fasta).unwrap();
    let ranges = [
        (900, 1_199),
        (SECOND + 1_000, SECOND + 1_499),
        (SECOND + 100, SECOND + 599),
    ];
    let masks: Vec<String> = ranges
        .iter()
        .flat_map(|&(from, to)| [(0, from - 1), (to + 1, LENGTH - 1)])
        .map(|(from, to)| format!("{{ from {from}, to {to}, id local id 1 }}"))
        .collect();
    std::fs::write(
        dir.join("one_long.asnt"),
        format!(
            "Blast-db-mask-info ::= {{\n algo-id 2,\n algo-program dust,\n algo-options \"step \
             back\",\n masks {{\n masks {{\n packed-int {{\n{}\n }}\n }},\n more FALSE\n }}\n}}\n",
            masks.join(",\n")
        ),
    )
    .unwrap();
}

/// `DB_SOFT_ORDER_DIR=<dir>` keeps the generated inputs there.
#[test]
fn the_partitions_keep_the_cells_of_one_long_sequence() {
    let keep = std::env::var_os("DB_SOFT_ORDER_DIR").map(PathBuf::from);
    let dir = keep.clone().unwrap_or_else(|| test_dir("one_long"));
    std::fs::create_dir_all(&dir).unwrap();
    write_one_long(&dir);
    let fasta = dir.join("one_long.fna");
    let db = make_db(&dir, "one_long", &fasta, &dir.join("one_long.asnt"));
    let query = fixture("two_subjects.q.fna");
    let expected = std::fs::read(fixture("one_long.dc.6.out")).unwrap();
    for threads in ["1", "4"] {
        let reach = reach_support::Reach::new("soft-order");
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
    if keep.is_none() {
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
