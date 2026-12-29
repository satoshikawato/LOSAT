use super::super::{search_rounds, BlastnDatabase};
use super::*;
use crate::algorithm::common::database::one_batch;
use std::sync::atomic::AtomicU64;

fn open(name: &str) -> BlastnDatabase {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/db")
        .join(name);
    BlastnDatabase::open(
        path.to_str().expect("fixture path is UTF-8"),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

/// A new directory with the files of `nucl_mv`, which a test damages.
fn copy_of_nucl_mv(label: &str) -> std::path::PathBuf {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-bndbstream-{label}-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    for entry in std::fs::read_dir(&fixtures).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        if name.starts_with("nucl_mv.") {
            std::fs::copy(entry.path(), dir.join(&name)).unwrap();
        }
    }
    dir
}

// LOSAT_X_BNDBSMALL: the window keeps its bytes.
#[test]
fn the_wide_window_keeps_its_bytes() {
    assert_eq!(x_wide_blocks_per_thread(BLOCK_BYTES), 16);
    assert_eq!(x_wide_blocks_per_thread(BLOCK_BYTES - 1), 16);
    assert_eq!(x_wide_blocks_per_thread(256 << 10), 64);
    assert_eq!(x_wide_blocks_per_thread(1), 16 << 20);
    assert_eq!(x_wide_blocks_per_thread(0), 16 << 20);
}

// Uneven work per sequence, so that the blocks end out of order.
// The bytes that wait are the results' lists and the list of the block's kept results.
#[test]
fn the_kept_bytes_are_the_capacities_of_the_lists() {
    let mut kept: Vec<(u32, Vec<u64>)> = Vec::with_capacity(3);
    kept.push((0, Vec::with_capacity(100)));
    kept.push((1, Vec::with_capacity(1000)));
    let outer = kept.capacity() * std::mem::size_of::<(u32, Vec<u64>)>();
    let inner = (kept[0].1.capacity() + kept[1].1.capacity()) * std::mem::size_of::<u64>();
    assert_eq!(kept_bytes(&kept), outer + inner);
}

fn work(ordinal: u32) -> u64 {
    let rounds = if ordinal % 5 == 1 { 200_000 } else { 100 };
    (0..rounds).fold(u64::from(ordinal), |acc, x| {
        acc.wrapping_mul(31).wrapping_add(x)
    })
}

// Every sequence is searched once, the kept results reach `merge` once each in ordinal
// order, and a thread makes one scratch at most: at 1 to 8 threads, blocks of one sequence
// (1 byte) to the whole database.
#[test]
fn the_window_merges_in_ordinal_order_once() {
    let database = open("nucl_mv");
    let db = &database.db;
    let sequences = db.num_seqs();
    assert_eq!(sequences, 12);
    let want: Vec<(u32, u64)> = (0..sequences)
        .filter(|ordinal| ordinal % 3 != 2)
        .map(|ordinal| (ordinal, work(ordinal)))
        .collect();
    for threads in 1..=8 {
        for block_bytes in [1u64, 40, 1 << 20] {
            let searched = AtomicU64::new(0);
            let scratches = AtomicU64::new(0);
            let mut merged: Vec<(u32, u64)> = Vec::new();
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                x_search_blocks_stream(
                    &database,
                    pool,
                    BlockCut::all(block_bytes),
                    &|_| {
                        scratches.fetch_add(1, Ordering::Relaxed);
                        Vec::<u32>::new()
                    },
                    &|seen: &mut Vec<u32>, ordinal: u32, subject: BlastnSubjectRef<'_>| {
                        assert!(subject.length > 0);
                        // a scratch sees its sequences in increasing order
                        assert!(seen.last().is_none_or(|&last| last < ordinal));
                        seen.push(ordinal);
                        searched.fetch_add(1, Ordering::Relaxed);
                        (ordinal % 3 != 2).then(|| work(ordinal))
                    },
                    &mut |ordinal, kept| merged.push((ordinal, kept)),
                )
            })
            .unwrap();
            let case = format!("threads {threads} block_bytes {block_bytes}");
            assert_eq!(merged, want, "{case}");
            assert_eq!(
                searched.load(Ordering::Relaxed),
                u64::from(sequences),
                "{case}"
            );
            assert!(
                (1..=threads as u64).contains(&scratches.load(Ordering::Relaxed)),
                "{case}: {} scratches",
                scratches.load(Ordering::Relaxed)
            );
        }
    }
}

/// The ordinals whose results wait in the scratch of the test below.
#[derive(Debug, PartialEq, Eq)]
struct Waited(Vec<u32>);

impl XWaitingBytes for Waited {
    fn x_waiting_bytes(&self) -> usize {
        self.0.x_waiting_bytes()
    }
}

impl KeptResult<Vec<u32>> for Waited {
    fn end_of_block(waits: &mut Vec<u32>) -> Option<Self> {
        (!waits.is_empty()).then(|| Self(std::mem::take(waits)))
    }
}

// What a scratch still holds after a block's last sequence is merged as that sequence's result,
// before the next block: at blocks of one sequence to the whole database, in the window and in the
// rounds. Every third sequence takes with it what waits, as the hand-over of the diagonal hash's
// lengths does (`subject_passes.rs`, `DbSequence`).
#[test]
fn the_end_of_a_block_is_merged_once_after_its_last_sequence() {
    let database = open("nucl_mv");
    let db = &database.db;
    let kernel = |waits: &mut Vec<u32>, ordinal: u32, _: BlastnSubjectRef<'_>| {
        waits.push(ordinal);
        (ordinal % 3 == 2).then(|| Waited(std::mem::take(waits)))
    };
    for block_bytes in [1u64, 40, 100, 1 << 20] {
        let mut want: Vec<(u32, Waited)> = Vec::new();
        for range in blocks_of(db, 0, BlockCut::all(block_bytes), usize::MAX) {
            let mut waits = Vec::new();
            for ordinal in range.first_ordinal..range.end_ordinal() {
                waits.push(ordinal);
                if ordinal % 3 == 2 || ordinal + 1 == range.end_ordinal() {
                    want.push((ordinal, Waited(std::mem::take(&mut waits))));
                }
            }
        }
        for threads in 2..=4 {
            let (mut window, mut rounds) = (Vec::new(), Vec::new());
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                stream_blocks(
                    &database,
                    pool,
                    BlockCut::all(block_bytes),
                    3,
                    &|_| Vec::new(),
                    &kernel,
                    &mut |ordinal, kept| window.push((ordinal, kept)),
                )?;
                search_rounds(
                    &database,
                    pool,
                    BlockCut::all(block_bytes),
                    2,
                    &|_| Vec::new(),
                    &kernel,
                    &mut |ordinal, kept| rounds.push((ordinal, kept)),
                )
            })
            .unwrap();
            let case = format!("threads {threads} block_bytes {block_bytes}");
            assert_eq!(window, want, "{case}");
            assert_eq!(rounds, want, "{case}");
        }
    }
}

// The list of blocks is the order `next_block` gives: consecutive, every sequence once.
#[test]
fn the_blocks_cover_the_database_in_order() {
    let database = open("nucl_mv");
    let db = &database.db;
    for block_bytes in [1u64, 40, 100, 1 << 20] {
        let blocks = blocks_of(db, 0, BlockCut::all(block_bytes), usize::MAX);
        let mut next = 0u32;
        for range in &blocks {
            assert_eq!(range.first_ordinal, next, "{block_bytes}");
            assert!(range.end_ordinal() > next, "{block_bytes}");
            next = range.end_ordinal();
        }
        assert_eq!(next, db.num_seqs(), "{block_bytes}");
    }
    assert_eq!(blocks_of(db, 0, BlockCut::all(1), usize::MAX).len(), 12);
    // Segments: up to `max` blocks from the given ordinal id on.
    let first = blocks_of(db, 0, BlockCut::all(1), 5);
    assert_eq!(first.len(), 5);
    let rest = blocks_of(db, first[4].end_ordinal(), BlockCut::all(1), usize::MAX);
    assert_eq!(rest.len(), 7);
    assert_eq!(rest[0].first_ordinal, 5);
}

// The list of a search that ends at `end` (`BlockCut::end`) holds the sequences before it alone, in
// the blocks of `BlockCut::next_block`, whatever the length of the list.
#[test]
fn the_blocks_end_at_the_end_of_the_search() {
    let database = open("nucl_mv");
    let db = &database.db;
    for bytes in [1u64, 40, 100, 1 << 20] {
        for end in 0..=db.num_seqs() {
            let cut = BlockCut { bytes, end };
            let mut want = Vec::new();
            let mut next = 0u32;
            while let Some(range) = cut.next_block(db, next) {
                next = range.end_ordinal();
                want.push((range.first_ordinal, next));
            }
            assert_eq!(next, end, "{bytes} {end}");
            for max in [1usize, 3, usize::MAX] {
                let mut got = Vec::new();
                let mut next = 0u32;
                loop {
                    let blocks = blocks_of(db, next, cut, max);
                    let Some(last) = blocks.last() else { break };
                    next = last.end_ordinal();
                    got.extend(blocks.iter().map(|b| (b.first_ordinal, b.end_ordinal())));
                }
                assert_eq!(got, want, "{bytes} {end} {max}");
            }
        }
    }
}

// Segments of 1, 5 and 64 blocks: every kept result once, in ordinal order.
#[test]
fn segments_merge_in_ordinal_order_once() {
    let database = open("nucl_mv");
    let db = &database.db;
    let want: Vec<u32> = (0..db.num_seqs()).filter(|o| o % 2 == 0).collect();
    for threads in [2usize, 5] {
        for segment in [1usize, 5, 64] {
            let mut merged = Vec::new();
            let result = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                Ok(stream_blocks(
                    &database,
                    pool,
                    BlockCut::all(1),
                    segment,
                    &|_| (),
                    &|_: &mut (), ordinal: u32, _: BlastnSubjectRef<'_>| {
                        ordinal.is_multiple_of(2).then_some(ordinal)
                    },
                    &mut |ordinal, kept| {
                        assert_eq!(ordinal, kept);
                        merged.push(ordinal);
                    },
                ))
            })
            .unwrap();
            result.unwrap();
            assert_eq!(merged, want, "threads {threads} segment {segment}");
        }
    }
}

// A volume in the middle of the database cut short: the window returns the rounds' error (the
// first failing block in ordinal order) after merging the same blocks before it, and nothing
// after it, at 2 to 8 threads with blocks of one sequence, of 40 bytes and of 1 MiB.
#[test]
fn a_failing_block_in_the_middle_stops_the_window_as_it_stops_the_rounds() {
    let dir = copy_of_nucl_mv("middle");
    let nsq = dir.join("nucl_mv.02.nsq");
    // Empty `.nsq` (0 bytes, `mapped_length(0) == 0`) fails past the mapped file.
    std::fs::write(&nsq, []).unwrap();
    let database = BlastnDatabase::open(
        dir.join("nucl_mv").to_str().unwrap(),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap();
    let db = &database.db;
    let kernel = |_: &mut (), ordinal: u32, _: BlastnSubjectRef<'_>| Some(ordinal);
    for threads in 2..=8 {
        for block_bytes in [1u64, 40, 1 << 20] {
            let (mut rounds, mut window) = (Vec::new(), Vec::new());
            let (rounds_result, window_result) =
                crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                    let rounds_result = search_rounds(
                        &database,
                        pool,
                        BlockCut::all(block_bytes),
                        2,
                        &|_| (),
                        &kernel,
                        &mut |o, k| {
                            assert_eq!(o, k);
                            rounds.push(o);
                        },
                    );
                    let window_result = stream_blocks(
                        &database,
                        pool,
                        BlockCut::all(block_bytes),
                        3,
                        &|_| (),
                        &kernel,
                        &mut |o, k| {
                            assert_eq!(o, k);
                            window.push(o);
                        },
                    );
                    Ok((rounds_result, window_result))
                })
                .unwrap();
            let case = format!("threads {threads} block_bytes {block_bytes}");
            let rounds_error = format!("{:#}", rounds_result.expect_err(&case));
            let window_error = format!("{:#}", window_result.expect_err(&case));
            assert_eq!(window_error, rounds_error, "{case}");
            assert_eq!(window, rounds, "{case}");
            assert!(window.len() < db.num_seqs() as usize, "{case}");
            assert_eq!(
                window,
                (0..window.len() as u32).collect::<Vec<_>>(),
                "{case}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
// A sequence of negative length in the middle of the database: every driver merges the sequences
// before it, counts what their blocks counted and says where the scan stopped, also where it had
// searched later sequences by then (the rounds of 100 blocks per thread have). At 1 to 8 threads
// with blocks of one sequence, of 40 bytes and of 1 MiB, and windows of 1, 3 and 64 blocks.
#[test]
fn a_negative_length_ends_the_scan_and_its_count_in_every_driver() {
    let dir = copy_of_nucl_mv("negative");
    let open_copy = || {
        BlastnDatabase::open(
            dir.join("nucl_mv").to_str().unwrap(),
            &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        )
        .unwrap()
    };
    let volumes = blocks_of(&open_copy().db, 0, BlockCut::all(1 << 20), usize::MAX);
    assert_eq!(volumes.len(), 6);
    // The last sequence of the third volume: its letters end where they start. The offsets of the
    // headers, the letters and the ambiguity data end a nucleotide index.
    let negative = volumes[2].end_ordinal() - 1;
    let nin = dir.join("nucl_mv.02.nin");
    let mut index = std::fs::read(&nin).unwrap();
    let sequences = volumes[2].len() as usize;
    let offsets = 4 * (sequences + 1);
    let place = 4 * (sequences - 1);
    let letters = index.len() - 2 * offsets + place;
    let ambiguities = index.len() - offsets + place;
    index.copy_within(letters..letters + 4, ambiguities);
    std::fs::write(&nin, &index).unwrap();
    let mut database = open_copy();
    database.db.set_mt_stop_at_negative(true);

    let searched = AtomicU64::new(0);
    let kernel = |_: &mut (), ordinal: u32, subject: BlastnSubjectRef<'_>| {
        searched.fetch_add(1, Ordering::Relaxed);
        let block = subject.block.expect("a database lends its block");
        block
            .extensions
            .of(0)
            .fetch_add(u64::from(ordinal) + 1, Ordering::Relaxed);
        Some(ordinal)
    };
    let before: Vec<u32> = (0..negative).collect();
    for block_bytes in [1u64, 40, 1 << 20] {
        let expected = ScanEnd {
            stopped_at: Some(negative),
            counted: one_batch(before.iter().map(|&ordinal| u64::from(ordinal) + 1).sum()),
        };
        for threads in 1..=8 {
            let case = format!("threads {threads} block_bytes {block_bytes}");
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                let mut merged = Vec::new();
                let end = super::super::search_blocks_of(
                    &database,
                    pool,
                    threads > 1,
                    BlockCut::all(block_bytes),
                    2,
                    &|_| (),
                    &kernel,
                    &mut |ordinal, _| merged.push(ordinal),
                )?;
                assert_eq!((end, &merged), (expected, &before), "{case}");
                searched.store(0, Ordering::Relaxed);
                let mut merged = Vec::new();
                let end = search_rounds(
                    &database,
                    pool,
                    BlockCut::all(block_bytes),
                    100,
                    &|_| (),
                    &kernel,
                    &mut |ordinal, _| merged.push(ordinal),
                )?;
                assert_eq!((end, &merged), (expected, &before), "rounds, {case}");
                assert!(
                    searched.load(Ordering::Relaxed) > u64::from(negative),
                    "the round searched later sequences, {case}"
                );
                for segment in [1usize, 3, 64] {
                    let mut merged = Vec::new();
                    let end = stream_blocks(
                        &database,
                        pool,
                        BlockCut::all(block_bytes),
                        segment,
                        &|_| (),
                        &kernel,
                        &mut |ordinal, _| merged.push(ordinal),
                    )?;
                    assert_eq!(
                        (end, &merged),
                        (expected, &before),
                        "segment {segment}, {case}"
                    );
                }
                Ok(())
            })
            .unwrap();
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
