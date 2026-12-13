use super::*;
use crate::seqdb::{DbList, SeqType, SeqidList, TaxidList};
use crate::utils::threading::SearchPool;
use std::path::Path;
use std::sync::Barrier;

fn fixture(path: &str, seqtype: SeqType) -> SeqDb {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(path);
    SeqDb::open(path.to_str().unwrap(), seqtype).unwrap()
}

fn nucleotides(name: &str) -> SeqDb {
    fixture(&format!("seqdb/db/{name}"), SeqType::Nucleotide)
}

/// The nucleotide fixture of parsed ids without the sequence `mynuc6`, in the middle of it: a
/// block is cut there as a volume ends (`SeqDb::included_end`).
fn listed() -> SeqDb {
    without_mynuc6(fixture("db_search/ids/nucl_v5", SeqType::Nucleotide)).unwrap()
}

/// `db` without the sequence `mynuc6`, as `listed` cuts its fixture; `None` where the list
/// cannot cut it (a damaged copy).
fn without_mynuc6(mut db: SeqDb) -> Option<SeqDb> {
    let mut warnings = Vec::new();
    let list = SeqidList {
        negative: true,
        file: crate::seqdb::seqidlist::read_si_list(b"mynuc6\n", &mut warnings).unwrap(),
    };
    db.restrict(&DbList::Seqids(list), &mut Vec::new()).ok()?;
    Some(db)
}

/// The fixture with NCBI's OIDs of a taxid list (`tests/seqdb/lmdb/expected/tx_oracle.txt`:
/// 0 1 2, 4 5 6, 9, 11 12 13), which the grid reads as it reads any other list (proteins here:
/// the grid does not read the sequences).
fn taxids() -> SeqDb {
    let mut db = fixture("seqdb/lmdb/tx", SeqType::Protein);
    db.restrict_taxids(&TaxidList::Positive([100, 200].into_iter().collect()))
        .unwrap();
    db
}

/// The database of several volumes without every third OID: runs of two OIDs, some across
/// the end of a volume.
fn volumes_and_list() -> SeqDb {
    let mut db = nucleotides("nucl_mv");
    db.x_keep_oids(|oid| oid % 3 != 2);
    db
}

/// `db`'s stream with the blocks of `max_bytes`: the fixtures are smaller than a block of the
/// search.
fn stream_of(db: &SeqDb, threads: usize, max_bytes: u64) -> XDbStream<'_> {
    let mut stream = XDbStream::new(db, threads, "TBLASTN").unwrap();
    stream.grid = x_block_grid(db, max_bytes);
    stream
}

/// The bytes and the length of sequence `oid` that a store gives.
fn stored(stream: &XDbStream<'_>, oid: usize) -> (Vec<u8>, usize) {
    let store = stream.read(oid).unwrap();
    (store.packed().to_vec(), store.len())
}

/// The blocks of more than one sequence, which `with_block` reads as blocks.
fn read_blocks(stream: &XDbStream<'_>) -> usize {
    stream.grid.windows(2).filter(|b| b[1] - b[0] > 1).count()
}

/// The grid is the chain of `next_block` from the first sequence, whatever cuts its blocks,
/// and each of its blocks is found again from its two ends, without the index: both give one
/// read of the same bytes. The check's blocks are such a chain too.
fn check_grid(db: &SeqDb, max_bytes: u64, what: &str) -> Vec<u32> {
    let grid = x_block_grid(db, max_bytes);
    assert_eq!(grid[0], 0, "{what}");
    assert_eq!(*grid.last().unwrap(), db.num_seqs(), "{what}");
    for block in grid.windows(2) {
        let range = db.next_block(block[0], max_bytes).unwrap();
        assert_eq!(range.first_ordinal, block[0], "{what}");
        assert_eq!(range.end_ordinal(), block[1], "{what}");
        assert_eq!(db.x_block_range(block[0], block[1]), Some(range), "{what}");
    }
    grid
}

#[test]
fn the_grid_is_the_chain_of_the_blocks_from_the_first_sequence() {
    for max_bytes in [0, 16, 64, 128, 256, 1024, PLAN_BLOCK_BYTES] {
        for name in ["nucl_v4", "nucl_v5", "nucl_mv"] {
            check_grid(&nucleotides(name), max_bytes, name);
        }
        check_grid(&listed(), max_bytes, "listed");
        check_grid(&taxids(), max_bytes, "taxids");
        check_grid(&volumes_and_list(), max_bytes, "volumes and list");
        // A volume without sequences, first in the order.
        check_grid(
            &fixture("seqdb/db/alias_emptyvol", SeqType::Protein),
            max_bytes,
            "empty volume",
        );
    }
    // Every volume of several starts a block, and with no limit on the bytes its last sequence
    // is in the block of its volume; with a tight one that sequence is alone.
    let db = nucleotides("nucl_mv");
    let grid = check_grid(&db, u64::MAX, "nucl_mv");
    assert!(grid.len() > 2, "several volumes: {grid:?}");
    assert!(grid.windows(2).any(|block| block[1] - block[0] > 1));
    let tight = check_grid(&db, 0, "nucl_mv");
    assert_eq!(tight, (0..=db.num_seqs()).collect::<Vec<u32>>());
    // A sequence that a list excludes cuts the block.
    let whole = check_grid(
        &fixture("db_search/ids/nucl_v5", SeqType::Nucleotide),
        u64::MAX,
        "whole",
    );
    assert_eq!(whole.len(), 2);
    assert_eq!(check_grid(&listed(), u64::MAX, "listed").len(), 3);
    // With several volumes and a list, a block ends where its run of OIDs or its volume does.
    let db = volumes_and_list();
    let mut starts = Vec::new();
    let mut volume_start = 0;
    for volume in db.volumes() {
        starts.push(volume_start);
        volume_start += volume.num_oids();
    }
    let oids: Vec<u32> = (0..db.num_seqs())
        .map(|ordinal| db.oid(ordinal).get())
        .collect();
    let want: Vec<u32> = (0..db.num_seqs())
        .filter(|&ordinal| {
            let oid = oids[ordinal as usize];
            ordinal == 0 || oids[ordinal as usize - 1] + 1 != oid || starts.contains(&oid)
        })
        .chain([db.num_seqs()])
        .collect();
    assert!(want.len() > 2);
    assert_eq!(check_grid(&db, u64::MAX, "volumes and list"), want);
    // The empty volume adds no block.
    let empty = fixture("seqdb/db/alias_emptyvol", SeqType::Protein);
    assert_eq!(
        check_grid(&empty, u64::MAX, "empty volume"),
        [0, empty.num_seqs()]
    );
    // The stream's blocks are the search's.
    let db = nucleotides("nucl_mv");
    assert_eq!(
        XDbStream::new(&db, 1, "TBLASTN").unwrap().grid,
        x_block_grid(&db, PLAN_BLOCK_BYTES)
    );
    assert_eq!(check_grid(&taxids(), u64::MAX, "taxids"), [0, 3, 6, 7, 10]);
}

/// The bytes and the length of `with_block` are those of the sequence's store, for a thread
/// that goes up, comes down, or starts anywhere; a long sequence (a block of its own) too.
#[test]
fn a_block_gives_the_bytes_of_the_stores() {
    for db in [
        nucleotides("nucl_v4"),
        nucleotides("nucl_v5"),
        nucleotides("nucl_mv"),
        listed(),
        volumes_and_list(),
    ] {
        for max_bytes in [0, 64, 256, u64::MAX] {
            let stream = stream_of(&db, 1, max_bytes);
            let count = stream.count();
            let oids = (0..count)
                .chain((0..count).rev())
                .chain((0..count).step_by(3));
            for oid in oids {
                let (packed, length) = stored(&stream, oid);
                assert_eq!(length, stream.length(oid).unwrap(), "{oid}");
                assert_eq!(length, stream.read_length(oid).unwrap(), "{oid}");
                stream
                    .with_block(oid, |sequence| {
                        assert_eq!(sequence.len(), length, "{oid}");
                        assert_eq!(sequence.packed(), packed, "{oid}");
                        Ok(())
                    })
                    .unwrap();
            }
        }
    }
}

/// A nested call replaces the thread's block; the outer call's bytes are its own, and what
/// the outer call puts back is the block of its sequence.
#[test]
fn a_nested_call_does_not_disturb_the_block_of_the_outer_one() {
    let db = nucleotides("nucl_mv");
    let stream = stream_of(&db, 1, u64::MAX);
    let blocks: Vec<&[u32]> = stream.grid.windows(2).filter(|b| b[1] - b[0] > 1).collect();
    assert!(blocks.len() > 1, "two blocks of several sequences");
    let (first, other) = (blocks[0][0] as usize, blocks[1][0] as usize);
    let (packed, _) = stored(&stream, first);
    let (inner, _) = stored(&stream, other);
    stream
        .with_block(first, |sequence| {
            stream.with_block(other, |nested| {
                assert_eq!(nested.packed(), inner);
                Ok(())
            })?;
            assert_eq!(sequence.packed(), packed);
            Ok(())
        })
        .unwrap();
    let reads = stream.block_reads.load(Ordering::Relaxed);
    stream.with_block(first, |_| Ok(())).unwrap();
    assert_eq!(stream.block_reads.load(Ordering::Relaxed), reads);
}

/// A thread that searches a chunk of subjects lets its block go with the chunk, and so does an
/// inner chunk; the block is the grid's whole block wherever the chunk ends, and while another
/// thread holds it a chunk takes it again without a read.
#[test]
fn a_block_goes_with_the_chunk_of_its_thread() {
    let db = nucleotides("nucl_v4");
    let stream = stream_of(&db, 2, u64::MAX);
    let block = stream
        .grid
        .windows(2)
        .find(|block| block[1] - block[0] > 2)
        .expect("a block of three sequences or more");
    let (first, end) = (block[0], block[1]);
    let ask = |ordinal: u32| stream.with_block(ordinal as usize, |_| Ok(())).unwrap();
    let held = || {
        let kept = X_PLAN_BLOCK.with(std::cell::Cell::take);
        let seen = kept.as_ref().map(|kept| {
            assert_eq!(
                (kept.first, kept.block.len() as u32),
                (first, end - first),
                "the grid's block"
            );
            Arc::clone(&kept.block)
        });
        X_PLAN_BLOCK.with(|cell| cell.set(kept));
        seen
    };
    let reads = || stream.block_reads.load(Ordering::Relaxed);
    // Outside a chunk the block stays.
    ask(first);
    assert!(held().is_some());
    X_PLAN_BLOCK.with(std::cell::Cell::take);
    // `None` with LOSAT_X_TBNPLANCUT=0, as in the gate's arm of the switches off.
    let Some(chunk) = x_plan_chunk() else {
        return;
    };
    let before = reads();
    ask(first);
    let other = held().expect("the chunk's block");
    {
        let _inner = x_plan_chunk();
        ask(first + 1);
        assert!(held().is_some());
    }
    assert!(held().is_none(), "the inner chunk's end lets the block go");
    ask(first + 2);
    assert!(Arc::ptr_eq(&held().unwrap(), &other));
    drop(chunk);
    assert!(held().is_none());
    assert_eq!(X_PLAN_CHUNKS.with(std::cell::Cell::get), 0);
    assert_eq!(reads(), before + 1, "taken from the thread that holds it");
    drop(other);
    ask(first);
    assert_eq!(reads(), before + 2, "read again once nothing holds it");
    X_PLAN_BLOCK.with(std::cell::Cell::take);
}

/// Threads that ask for the same sequences at once read each block once: the one that comes
/// first reads it, and the others wait for that read or take what it holds.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn threads_that_ask_together_read_each_block_once() {
    let db = nucleotides("nucl_v5");
    let stream = stream_of(&db, 4, 256);
    assert!(read_blocks(&stream) > 1);
    let together = Barrier::new(4);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                for oid in 0..stream.count() {
                    together.wait();
                    stream.with_block(oid, |_| Ok(())).unwrap();
                }
            });
        }
    });
    assert_eq!(
        stream.block_reads.load(Ordering::Relaxed),
        read_blocks(&stream)
    );
}

/// Threads that take the next sequence of one counter (TBLASTX's hand-out) get the same bytes
/// and read about one block each per pass. It is a limit, not the number: a thread held up
/// after it took its sequence reads a block again when the others have let it go.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn threads_that_take_the_next_sequence_read_each_block_about_once() {
    let db = nucleotides("nucl_v5");
    let stream = stream_of(&db, 4, 256);
    let stores: Vec<_> = (0..stream.count())
        .map(|oid| stored(&stream, oid))
        .collect();
    const PASSES: usize = 16;
    for _ in 0..PASSES {
        let next = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| {
                    loop {
                        let oid = next.fetch_add(1, Ordering::Relaxed);
                        if oid >= stream.count() {
                            break;
                        }
                        stream
                            .with_block(oid, |sequence| {
                                assert_eq!(
                                    (sequence.packed(), sequence.len()),
                                    (&*stores[oid].0, stores[oid].1)
                                );
                                Ok(())
                            })
                            .unwrap();
                    }
                    // `scope` can return before the destructors of its threads' locals run: the
                    // block goes now, so that no thread's block serves the next pass.
                    drop(X_PLAN_BLOCK.with(std::cell::Cell::take));
                });
            }
        });
    }
    let reads = stream.block_reads.load(Ordering::Relaxed);
    assert!(reads >= PASSES * read_blocks(&stream), "{reads}");
    assert!(reads <= 2 * PASSES * read_blocks(&stream), "{reads}");
}

#[test]
fn the_stream_holds_the_longest_length_and_their_sum() {
    for db in [
        nucleotides("nucl_v4"),
        nucleotides("nucl_v5"),
        nucleotides("nucl_mv"),
        listed(),
        volumes_and_list(),
    ] {
        let stream = XDbStream::new(&db, 1, "TBLASTN").unwrap();
        let lengths: Vec<usize> = shared::read_nucleotide_stores(&db, "TBLASTN")
            .unwrap()
            .0
            .iter()
            .map(PackedNucleotide::len)
            .collect();
        assert_eq!(stream.count(), lengths.len());
        assert_eq!(stream.first_length(), lengths[0]);
        assert_eq!(
            stream.longest_and_total(),
            (
                lengths.iter().copied().max().unwrap(),
                lengths.iter().map(|&length| length as u64).sum()
            )
        );
    }
}

/// The index's lengths (`x_approx_lengths`) are those of NCBI's scan: one per sequence in
/// ordinal order (a list's included ones: a seqid list and OIDs kept as a taxid list keeps
/// them, `SeqDb::x_keep_oids`), at most 3 bases off the stored length, exact in the bits
/// above the last byte's. When the index cannot be read, the sequences from there on
/// are given by the blocks of the grid.
#[test]
fn the_index_gives_a_length_near_the_stored_one_for_every_sequence() {
    for db in [
        nucleotides("nucl_v4"),
        nucleotides("nucl_v5"),
        nucleotides("nucl_mv"),
        listed(),
        volumes_and_list(),
    ] {
        let stream = XDbStream::new(&db, 1, "TBLASTN").unwrap();
        let mut approx = Vec::new();
        stream.x_approx_lengths(|length| approx.push(length as usize));
        assert_eq!(approx.len(), stream.count());
        for (oid, &length) in approx.iter().enumerate() {
            let stored = stream.read_length(oid).unwrap();
            assert_eq!(length / 4, stored / 4, "{oid}: {length} for {stored}");
        }
        let mut given = Vec::new();
        db.x_approx_lengths(|length| given.push(length as usize))
            .unwrap();
        assert_eq!(approx, given);
    }
    // An index read that fails after `visited` sequences: the grid's blocks give the rest,
    // a whole block's bases at the first sequence of each.
    let db = nucleotides("nucl_mv");
    let whole = PLAN_BLOCK_BYTES * 4;
    for max_bytes in [0, 64, u64::MAX] {
        let stream = stream_of(&db, 1, max_bytes);
        let count = stream.count() as u32;
        for visited in 0..=count {
            let mut lengths = Vec::new();
            stream.x_grid_lengths(visited, |length| lengths.push(length));
            assert_eq!(lengths.len() as u32, count - visited, "{visited}");
            assert!(lengths.iter().all(|&length| length == whole || length == 0));
            let starts: Vec<u32> = stream.grid[..stream.grid.len() - 1]
                .iter()
                .copied()
                .filter(|&first| first >= visited)
                .collect();
            let given: Vec<u32> = (visited..count)
                .filter(|ordinal| lengths[(ordinal - visited) as usize] == whole)
                .collect();
            assert_eq!(given, starts, "{max_bytes} {visited}");
        }
    }
}

/// A cut is made once for its key and kept; another key makes its own.
#[test]
fn a_cut_is_made_once_for_its_key() {
    let db = nucleotides("nucl_v4");
    let stream = XDbStream::new(&db, 1, "TBLASTN").unwrap();
    let first = stream.x_kept_cut(7, || vec![1, 2]);
    let again = stream.x_kept_cut(7, || panic!("made again"));
    assert!(Arc::ptr_eq(&first, &again));
    assert_eq!(&*stream.x_kept_cut(8, || vec![3]), [3]);
    assert_eq!(&*stream.x_kept_cut(7, || panic!("made again")), [1, 2]);
}

/// A short sequence's length is read with its block, which the `with_block` that follows
/// uses: the lengths add no read of a block; a long one's is read from the index.
#[test]
fn a_length_reads_the_block_that_its_sequence_reads() {
    for db in [
        nucleotides("nucl_v4"),
        nucleotides("nucl_mv"),
        volumes_and_list(),
    ] {
        for max_bytes in [64, 256, u64::MAX] {
            let stream = stream_of(&db, 1, max_bytes);
            for oid in 0..stream.count() {
                stream.length(oid).unwrap();
                stream.with_block(oid, |_| Ok(())).unwrap();
            }
            assert_eq!(
                stream.block_reads.load(Ordering::Relaxed),
                read_blocks(&stream),
                "{max_bytes}"
            );
        }
    }
}

/// A value is read once while something holds it and again when nothing does.
#[test]
fn a_shared_read_lives_as_long_as_what_holds_it() {
    let reads = XSharedReads::<u32>::new();
    let held = reads.read_once(7, || Ok(1)).unwrap();
    let again = reads
        .read_once(7, || panic!("read while it is held"))
        .unwrap();
    assert!(Arc::ptr_eq(&held, &again));
    assert_eq!(*reads.read_once(8, || Ok(2)).unwrap(), 2);
    drop((held, again));
    assert_eq!(*reads.read_once(7, || Ok(3)).unwrap(), 3);
}

/// A thread that asks while another reads waits for that read, and takes its value.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_shared_read_is_waited_for() {
    let reads = XSharedReads::<u32>::new();
    let (started, asked) = (Barrier::new(2), Barrier::new(2));
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let value = reads
                .read_once(1, || {
                    started.wait();
                    Ok(5)
                })
                .unwrap();
            asked.wait();
            drop(value);
        });
        started.wait();
        let value = reads.read_once(1, || panic!("read twice")).unwrap();
        assert_eq!(*value, 5);
        asked.wait();
    });
}

/// A read that fails or unwinds frees its key: the next thread reads, and nobody is left
/// waiting.
#[test]
#[cfg_attr(panic = "abort", ignore = "catches a panic: the build aborts on panic")]
fn a_failed_read_leaves_the_next_thread_to_read() {
    let reads = XSharedReads::<u32>::new();
    let error = reads.read_once(1, || anyhow::bail!("no")).unwrap_err();
    assert_eq!(error.to_string(), "no");
    assert_eq!(*reads.read_once(1, || Ok(1)).unwrap(), 1);
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _ = reads.read_once(2, || panic!("unwound"));
    }));
    assert!(unwound.is_err());
    assert_eq!(*reads.read_once(2, || Ok(2)).unwrap(), 2);
}

/// A thread that waits for a read that fails makes the read itself, whenever it comes.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_failed_read_wakes_the_thread_that_waits_for_it() {
    let reads = XSharedReads::<u32>::new();
    let started = Barrier::new(2);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let error = reads
                .read_once(1, || {
                    started.wait();
                    std::thread::sleep(std::time::Duration::from_millis(20));
                    anyhow::bail!("no")
                })
                .unwrap_err();
            assert_eq!(error.to_string(), "no");
        });
        started.wait();
        assert_eq!(*reads.read_once(1, || Ok(9)).unwrap(), 9);
    });
}

/// Dead entries do not pile up in the table of a long pass over a database.
#[test]
fn a_table_lets_go_of_what_nothing_holds() {
    let reads = XSharedReads::<u32>::new();
    for key in 0..10_000 {
        reads.read_once(key, || Ok(0)).unwrap();
    }
    assert!(reads.table.lock().unwrap().held.len() <= 64);
}

/// The files of the fixture `seqdb/db/{name}` copied into a directory of their own (`tag`), for
/// a test that damages them.
fn copied(name: &str, tag: &str) -> std::path::PathBuf {
    copied_from("seqdb/db", name, tag)
}

/// The files of the fixture `{from}/{name}` (under `tests`) copied into a directory of their own
/// (`tag`), for a test that damages them.
fn copied_from(from: &str, name: &str, tag: &str) -> std::path::PathBuf {
    let from = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(from);
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-x-db-stream-{tag}-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    for entry in std::fs::read_dir(&from).unwrap() {
        let path = entry.unwrap().path();
        let file = path.file_name().unwrap().to_str().unwrap();
        if file.starts_with(&format!("{name}.")) {
            std::fs::copy(&path, dir.join(file)).unwrap();
        }
    }
    dir
}

/// The check of a stream fails where the copy of the database
/// (`common::database::read_nucleotide_stores`) fails, with its error: a sequence file
/// missing, cut at every length or with any byte changed, and an index with any byte changed,
/// in one volume and in several. Where the copy cannot read a sequence's ambiguity data, the
/// stream's read of that sequence keeps the error for the fetch of its letters
/// (`XDbStream::fetched`), and of no other sequence.
#[test]
fn the_check_fails_where_the_copy_fails_with_its_error() {
    let (mut failed, mut deferred) = (0, 0);
    for (name, files) in [
        ("nucl_v4", &["nucl_v4.nsq", "nucl_v4.nin"][..]),
        ("nucl_mv", &["nucl_mv.01.nsq", "nucl_mv.05.nsq"][..]),
    ] {
        let dir = copied(name, &format!("check-{name}"));
        let path = dir.join(name);
        for file in files {
            let file = dir.join(file);
            let original = std::fs::read(&file).unwrap();
            let mut damaged = vec![None];
            damaged.extend((0..original.len()).map(|cut| Some(original[..cut].to_vec())));
            damaged.extend((0..original.len()).map(|at| {
                let mut bytes = original.clone();
                bytes[at] ^= 0xFF;
                Some(bytes)
            }));
            for (number, bytes) in damaged.iter().enumerate() {
                match bytes {
                    None => std::fs::remove_file(&file).unwrap(),
                    Some(bytes) => std::fs::write(&file, bytes).unwrap(),
                }
                let Ok(db) = SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide) else {
                    continue;
                };
                let what = format!("{} damage {number}", file.display());
                let check = XDbStream::new(&db, 1, "TBLASTX").map(|_| ());
                let copy = shared::read_nucleotide_stores(&db, "TBLASTX");
                let faults = copy.as_ref().map_or(Vec::new(), |(_, faults)| {
                    faults.iter().map(|(ordinal, _)| *ordinal).collect()
                });
                match (check, copy.map(|_| ())) {
                    (Ok(()), Ok(())) if faults.is_empty() => {}
                    (Ok(()), Ok(())) => {
                        let stream = XDbStream::new(&db, 1, "TBLASTX").unwrap();
                        let unread: Vec<usize> = (0..stream.count())
                            .filter(|&ordinal| {
                                stream.read(ordinal).unwrap();
                                stream.ambiguity_unread(ordinal)
                            })
                            .collect();
                        assert_eq!(unread, faults, "{what}");
                        for ordinal in unread {
                            stream
                                .fetched(ordinal, shared::AmbiguityFetch::Preliminary)
                                .unwrap_err();
                        }
                        deferred += 1;
                    }
                    (Err(check), Err(copy)) => {
                        assert_eq!(format!("{check:#}"), format!("{copy:#}"), "{what}");
                        assert_eq!(
                            check.is::<shared::PreliminaryReadError>(),
                            copy.is::<shared::PreliminaryReadError>(),
                            "{what}"
                        );
                        failed += 1;
                    }
                    (check, copy) => panic!("{what}: check {check:?}, copy {copy:?}"),
                }
            }
            std::fs::write(&file, &original).unwrap();
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
    assert!(failed > 100, "{failed} damaged databases fail");
    assert!(deferred > 0, "no damage of the ambiguity data");
}

/// NCBI's scan of a database with a sequence of negative length (its ambiguity offset at its
/// start): with threads (`SeqDb::set_mt_stop_at_negative`, NCBI's multithreaded scan) the stream
/// ends before it (`count`); at one thread it is a sequence of no bases. The other sequences read
/// as without the damage, in blocks of several sequences and of one. An ambiguity offset past
/// the next sequence passes the check; the read keeps its error for the fetch of the sequence's
/// letters (`XDbStream::fetched`).
#[test]
fn a_negative_length_ends_the_stream_with_threads_and_is_empty_without() {
    let intact = nucleotides("nucl_v4");
    let count = intact.num_seqs() as usize;
    let dir = copied("nucl_v4", "negative");
    let name = dir.join("nucl_v4");
    let nin = dir.join("nucl_v4.nin");
    let original = std::fs::read(&nin).unwrap();
    // Nucleotide `.nin` ends with 3 arrays of (num_oids + 1) u32s: header, sequence, ambiguity.
    let stride = 4 * (count + 1);
    let seq_at = |ordinal: usize| original.len() - 2 * stride + 4 * ordinal;
    let amb_at = |ordinal: usize| original.len() - stride + 4 * ordinal;
    for ordinal in [3, count - 1] {
        let mut bytes = original.clone();
        let start = original[seq_at(ordinal)..seq_at(ordinal) + 4].to_vec();
        bytes[amb_at(ordinal)..amb_at(ordinal) + 4].copy_from_slice(&start);
        std::fs::write(&nin, &bytes).unwrap();
        for stop in [false, true] {
            let mut db = SeqDb::open(name.to_str().unwrap(), SeqType::Nucleotide).unwrap();
            db.set_mt_stop_at_negative(stop);
            for max_bytes in [0, 64] {
                let what = format!("negative at {ordinal}, stop {stop}, blocks of {max_bytes}");
                let stream = stream_of(&db, 2, max_bytes);
                let whole = stream_of(&intact, 2, max_bytes);
                assert_eq!(stream.count(), if stop { ordinal } else { count }, "{what}");
                for oid in 0..stream.count() {
                    let length = stream.with_block(oid, |sequence| Ok(sequence.len()));
                    if oid == ordinal {
                        assert_eq!(length.unwrap(), 0, "{what}");
                        assert_eq!(stream.length(oid).unwrap(), 0, "{what}");
                        assert_eq!(stream.read_length(oid).unwrap(), 0, "{what}");
                        assert_eq!(stored(&stream, oid).1, 0, "{what}");
                    } else {
                        assert_eq!(length.unwrap(), whole.length(oid).unwrap(), "{what} {oid}");
                        assert_eq!(stored(&stream, oid), stored(&whole, oid), "{what} {oid}");
                    }
                }
            }
        }
        let next = u32::from_be_bytes(original[seq_at(ordinal + 1)..][..4].try_into().unwrap());
        bytes[amb_at(ordinal)..amb_at(ordinal) + 4].copy_from_slice(&(next + 4).to_be_bytes());
        std::fs::write(&nin, &bytes).unwrap();
        // NCBI reads the ambiguity data where it fetches the letters of a sequence with hits:
        // the check passes, and the read of the sequence keeps the error for that fetch.
        for stop in [false, true] {
            let mut db = SeqDb::open(name.to_str().unwrap(), SeqType::Nucleotide).unwrap();
            db.set_mt_stop_at_negative(stop);
            let what = format!("amb > next at {ordinal}, stop {stop}");
            let stream = XDbStream::new(&db, 2, "TBLASTX").unwrap();
            assert_eq!(stream.count(), count, "{what}");
            for oid in 0..count {
                stream.read(oid).unwrap();
                assert_eq!(stream.ambiguity_unread(oid), oid == ordinal, "{what} {oid}");
            }
            // The preliminary stage's fetch gives NCBI's engine error of the search, the
            // traceback's at one thread NCBI's database error.
            let error = stream
                .fetched(ordinal, shared::AmbiguityFetch::Preliminary)
                .unwrap_err();
            assert!(error.is::<XReadError>(), "{what}");
            assert!(
                format!("{error:#}").contains("Database memory map file error"),
                "{what}: {error:#}"
            );
            let error = stream
                .fetched(ordinal, shared::AmbiguityFetch::Traceback { mt_threads: 1 })
                .unwrap_err();
            assert!(
                format!("{error:#}").contains("could not get ambiguity data"),
                "{what}: {error:#}"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A read that fails after the check (`x_failing`) is the error of every thread that asks for
/// it, the one that reads and those that wait for its read, for a block of several sequences
/// and for a sequence alone, with NCBI's read error and with LOSAT's refusal; the other blocks
/// are read.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_read_that_fails_fails_the_reader_and_the_threads_that_wait() {
    let db = nucleotides("nucl_v4");
    for max_bytes in [0, 64] {
        let grid = x_block_grid(&db, max_bytes);
        let block = grid
            .windows(2)
            .find(|block| block[1] - block[0] > 1 || max_bytes == 0)
            .expect("a block of several sequences");
        let (first, failing) = (block[0] as usize, block[1] as usize - 1);
        for refusal in [false, true] {
            let what = format!("blocks of {max_bytes} refusal {refusal}");
            let stream = stream_of(&db, 4, max_bytes).x_failing(&[failing], refusal);
            let together = Barrier::new(4);
            let errors: Vec<String> = std::thread::scope(|scope| {
                let threads: Vec<_> = (0..4)
                    .map(|_| {
                        scope.spawn(|| {
                            together.wait();
                            let error = stream.with_block(first, |_| Ok(())).unwrap_err();
                            let XReadError(error) = error.downcast::<XReadError>().unwrap();
                            assert_eq!(
                                error.is::<shared::PreliminaryReadError>(),
                                !refusal,
                                "{what}"
                            );
                            error.to_string()
                        })
                    })
                    .collect();
                threads.into_iter().map(|t| t.join().unwrap()).collect()
            });
            assert!(errors.iter().all(|error| *error == errors[0]), "{what}");
            assert!(stream.read_shared(failing).is_err(), "{what}");
            for oid in block[1] as usize..stream.count() {
                stream.with_block(oid, |_| Ok(())).unwrap();
            }
        }
    }
}

/// `XDbStream::lead_start` returns an internal error on an unmasked or hard-masked stream, and
/// when asked for an ordinal that the one-thread walk did not record as a lead sequence.
#[test]
fn lead_start_rejects_unmasked_and_non_lead_ordinals() {
    use crate::algorithm::common::db_mask_search::SearchMask;
    use crate::blastinput::db_mask::MaskKind;

    let db = nucleotides("nucl_v4");
    for mask in [
        None,
        Some(SearchMask {
            algo_id: 11,
            kind: MaskKind::Hard,
        }),
    ] {
        let stream = XDbStream::new(&db, 1, "TBLASTN").unwrap().with_mask(mask);
        let err = stream.lead_start(0, 3, 0).unwrap_err();
        assert!(
            err.to_string().contains("LOSAT internal error"),
            "unexpected error for {mask:?}: {err}"
        );
    }

    let soft = XDbStream::new(&db, 1, "TBLASTN")
        .unwrap()
        .with_mask(Some(SearchMask {
            algo_id: 11,
            kind: MaskKind::Soft,
        }));
    let err = soft.lead_start(0, 3, 0).unwrap_err();
    assert!(
        err.to_string()
            .contains("not recorded as a soft-mask lead sequence"),
        "unexpected error: {err}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:804-832, 1565-1595
/// A sequence whose ambiguity data hold one word fewer than their count, on a database that NCBI
/// fetches in parts (`SeqDb::supports_partial_fetching`; `pf_base8k`, its runs reversed): the
/// stream's store and views keep every stored entry and its slices are read (`x_descending`); a
/// fetch of the bases before an end fails exactly where NCBI's rebuild reads past the data
/// (`fetched_to`, `AmbiguityReach::reads_past`), with the error of the fetch of the whole
/// sequence (`fetched`), and so do its slices at the last one's end (`slices`).
#[test]
fn an_overrun_fails_only_the_reads_that_pass_its_reach() {
    let from = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/blastdbcheck/nonasc_xprog/pf_base8k");
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-x-db-stream-overrun-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    for ext in ["nhr", "nin", "nsq"] {
        std::fs::copy(
            from.join(format!("swap.{ext}")),
            dir.join(format!("swap.{ext}")),
        )
        .unwrap();
    }
    // `.nin` ends with the ambiguity offsets (one sequence: 2 words); the data start with their
    // count.
    let nin = std::fs::read(dir.join("swap.nin")).unwrap();
    let amb = u32::from_be_bytes(nin[nin.len() - 8..][..4].try_into().unwrap()) as usize;
    let nsq_path = dir.join("swap.nsq");
    let mut nsq = std::fs::read(&nsq_path).unwrap();
    let count = u32::from_be_bytes(nsq[amb..amb + 4].try_into().unwrap());
    nsq[amb..amb + 4].copy_from_slice(&(count + 1).to_be_bytes());
    std::fs::write(&nsq_path, &nsq).unwrap();

    let db = SeqDb::open(dir.join("swap").to_str().unwrap(), SeqType::Nucleotide).unwrap();
    assert!(db.supports_partial_fetching().unwrap());
    let block = db.read_nucleotide_search_sequence(0).unwrap();
    let length = block.nucleotide_len(0).unwrap();
    let (runs, reach) = block.ambiguity_runs_reach(0, length).unwrap();
    let reach = reach.expect("the data hold fewer entries than their count");
    assert!(!runs.is_empty());
    let first = (1..=length).find(|&end| reach.reads_past(end)).unwrap();
    assert!(first > 2 && first <= length, "reach {first} of {length}");

    let stream = XDbStream::new(&db, 1, "TBLASTN").unwrap();
    let store = stream.read(0).unwrap();
    assert!(stream.ambiguity_unread(0));
    assert!(stream.x_descending(0).unwrap());
    let held = PackedNucleotide::from_stored(block.nucleotide_packed(0), length, &runs);
    assert_eq!(store.ambiguity_runs(), held.ambiguity_runs());
    assert!(!store.ambiguity_runs().is_empty());
    let fetch = stream.traceback_fetch();
    let whole = format!("{:#}", stream.fetched(0, fetch).unwrap_err());
    for end in [0, 1, first - 1, first, first + 1, length] {
        let end = end.min(length);
        match stream.fetched_to(0, end, fetch) {
            Ok(()) => assert!(!reach.reads_past(end), "end {end}"),
            Err(error) => {
                assert!(reach.reads_past(end), "end {end}");
                assert_eq!(format!("{error:#}"), whole, "end {end}");
            }
        }
    }
    let before = stream.slices(0, &[(0, 1), (2, first - 1)]).unwrap();
    assert_eq!(before.map(|sliced| sliced.len()), Some(length));
    for ranges in [vec![(0, first)], vec![(0, 1), (first - 1, length + 5)]] {
        let error = stream.slices(0, &ranges).unwrap_err();
        assert_eq!(format!("{error:#}"), whole, "{ranges:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// The check on the run's threads (`common::database::x_check_nucleotide_stores_in`).

/// The thread counts of the check's tests: one (no pool), and runs of 2, 3 and 8 threads.
const CHECK_THREADS: [usize; 4] = [1, 2, 3, 8];

/// The bytes of the check's blocks in its tests: one sequence each, a few, every sequence of a
/// fixture's volume.
const CHECK_BLOCK_BYTES: [u64; 3] = [0, 64, 1 << 20];

/// Runs `work` inside a run of `threads` (`utils::threading::with_run_pool`) with the pool that a
/// `-db` search's check takes there (`x_with_installed_run_pool`): the run's pool, none at one
/// thread.
fn on_run_pool<R>(threads: usize, work: impl FnOnce(&SearchPool<'_>) -> R) -> R {
    crate::utils::threading::with_run_pool(threads, "TBLASTX", || {
        crate::utils::threading::x_with_installed_run_pool(threads, |pool| {
            assert_eq!(
                pool.enabled(),
                threads > 1 && cfg!(feature = "parallel"),
                "the run's pool of {threads}"
            );
            work(pool)
        })
    })
}

/// The check of `db` on `pool` in blocks of `block_bytes`, `window` blocks listed at a time.
fn check_in(
    db: &SeqDb,
    pool: &SearchPool<'_>,
    block_bytes: u64,
    window: usize,
) -> Result<shared::XChecked> {
    shared::x_check_nucleotide_stores_in(
        db,
        "TBLASTX",
        pool,
        block_bytes,
        window,
        &shared::XCheckBuffers::default(),
    )
}

/// Asserts that `check` is `reference`: the same sums, or the same error (its text, and whether
/// it is a preliminary read error).
fn assert_same_check<T: PartialEq + std::fmt::Debug>(
    check: &Result<T>,
    reference: &Result<T>,
    what: &str,
) {
    match (check, reference) {
        (Ok(check), Ok(reference)) => assert_eq!(check, reference, "{what}"),
        (Err(check), Err(reference)) => {
            assert_eq!(format!("{check:#}"), format!("{reference:#}"), "{what}");
            assert_eq!(
                check.is::<shared::PreliminaryReadError>(),
                reference.is::<shared::PreliminaryReadError>(),
                "{what}"
            );
        }
        (check, reference) => panic!("{what}: check {check:?}, reference {reference:?}"),
    }
}

/// Asserts that the check of `db` on `pool` is dev's check of one thread
/// (`x_check_nucleotide_stores_reference`), with NCBI's scan stopping at a negative length and
/// without, in blocks of each size of `CHECK_BLOCK_BYTES`, with windows of one block, of three
/// (which cut a fixture's blocks) and of the pass (`X_CHECK_WINDOW_PER_THREAD` blocks for each
/// thread); and that a stream opened in the run (`XDbStream::new`, which checks on the run's pool
/// and lists its grid meanwhile) has that check and dev's grid. Returns whether the check fails.
fn assert_check_on_pool(db: &mut SeqDb, pool: &SearchPool<'_>, what: &str) -> bool {
    let mut fails = false;
    for stop in [false, true] {
        db.set_mt_stop_at_negative(stop);
        for block_bytes in CHECK_BLOCK_BYTES {
            let reference = shared::x_check_nucleotide_stores_reference(db, "TBLASTX", block_bytes);
            fails |= reference.is_err();
            for window in [1, 3, 8 * pool.threads()] {
                let what = format!("{what}, stop {stop}, blocks of {block_bytes}, window {window}");
                assert_same_check(&check_in(db, pool, block_bytes, window), &reference, &what);
            }
        }
        let stream = XDbStream::new(db, pool.threads(), "TBLASTX")
            .map(|stream| (stream.checked, stream.grid.clone()));
        let reference = shared::x_check_nucleotide_stores_reference(db, "TBLASTX", 1 << 20)
            .map(|checked| (checked, x_block_grid(db, PLAN_BLOCK_BYTES)));
        assert_same_check(&stream, &reference, &format!("{what}, stop {stop}, stream"));
    }
    fails
}

/// The nucleotide fixture of taxids, cut by a list of two of them (`tests/windowmasker/in/
/// tx_taxid.txt`: OIDs 0, 1, 5, 7, 8 and 9 of its 11).
fn nucleotide_taxids() -> SeqDb {
    let db = of_two_taxids(fixture("windowmasker/db/wm_tx", SeqType::Nucleotide)).unwrap();
    assert_eq!(db.num_seqs(), 6, "OIDs 0, 1, 5, 7, 8 and 9");
    db
}

/// `db` cut by the two taxids of `nucleotide_taxids`; `None` where the list cannot cut it (a
/// damaged copy).
fn of_two_taxids(mut db: SeqDb) -> Option<SeqDb> {
    db.restrict_taxids(&TaxidList::Positive([100001, 100003].into_iter().collect()))
        .ok()?;
    Some(db)
}

/// On the threads of a run, the check of a database is dev's check of one thread whatever the
/// order in which the threads check its blocks: the same sums, or the same first error with its
/// text and type, for every damage of `the_check_fails_where_the_copy_fails_with_its_error` (a
/// sequence file missing, cut at every length or with any byte changed, an index with any byte
/// changed) in one volume and in several (also without every third OID), and for the databases
/// that a list of ids, of taxids or of OIDs cuts (their damages: the next test).
#[test]
fn the_check_on_threads_is_the_check_of_one_thread() {
    for threads in CHECK_THREADS {
        on_run_pool(threads, |pool| {
            for (mut db, what) in [
                (nucleotides("nucl_v4"), "nucl_v4"),
                (nucleotides("nucl_mv"), "nucl_mv"),
                (listed(), "nucl_v5 without mynuc6"),
                (nucleotide_taxids(), "wm_tx with two taxids"),
                (volumes_and_list(), "nucl_mv without every third OID"),
            ] {
                assert!(!assert_check_on_pool(&mut db, pool, what), "{what}");
            }
            let mut fails = 0;
            for (name, files) in [
                ("nucl_v4", &["nucl_v4.nsq", "nucl_v4.nin"][..]),
                ("nucl_mv", &["nucl_mv.01.nsq", "nucl_mv.05.nsq"][..]),
            ] {
                let dir = copied(name, &format!("threads-{threads}-{name}"));
                let path = dir.join(name);
                let open = || SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide);
                for file in files {
                    let file = dir.join(file);
                    let original = std::fs::read(&file).unwrap();
                    let mut damaged = vec![None];
                    damaged.extend((0..original.len()).map(|cut| Some(original[..cut].to_vec())));
                    damaged.extend((0..original.len()).map(|at| {
                        let mut bytes = original.clone();
                        bytes[at] ^= 0xFF;
                        Some(bytes)
                    }));
                    for (number, bytes) in damaged.iter().enumerate() {
                        match bytes {
                            None => std::fs::remove_file(&file).unwrap(),
                            Some(bytes) => std::fs::write(&file, bytes).unwrap(),
                        }
                        let Ok(mut db) = open() else {
                            continue;
                        };
                        let what = format!("{threads} threads, {} damage {number}", file.display());
                        fails += usize::from(assert_check_on_pool(&mut db, pool, &what));
                        if name == "nucl_mv" {
                            let mut db = open().unwrap();
                            db.x_keep_oids(|oid| oid % 3 != 2);
                            let what = format!("{what}, without every third OID");
                            assert_check_on_pool(&mut db, pool, &what);
                        }
                    }
                    std::fs::write(&file, &original).unwrap();
                }
                std::fs::remove_dir_all(&dir).unwrap();
            }
            assert!(fails > 100, "{fails} damaged databases fail");
        });
    }
}

/// The damages that reach the check of a database that a list of ids or of taxids cuts (any byte
/// of the index changed, the sequence file missing or of no bytes; a cut of the sequence file
/// that keeps a byte leaves its reads in the mapped last page, which NCBI reads as zeros, and
/// fails no read), on the fixtures of `listed` and `nucleotide_taxids` cut as they are: on the
/// threads of a run, the check is dev's check of one thread. A list of OIDs on several volumes
/// takes every damage of the test above (`volumes_and_list`, nucl_mv without every third OID).
#[test]
fn the_check_on_threads_of_a_damaged_list_is_the_check_of_one_thread() {
    let lists: [(&str, &str, fn(SeqDb) -> Option<SeqDb>); 2] = [
        ("db_search/ids", "nucl_v5", without_mynuc6),
        ("windowmasker/db", "wm_tx", of_two_taxids),
    ];
    for threads in CHECK_THREADS {
        on_run_pool(threads, |pool| {
            let mut fails = 0;
            for (from, name, cut) in lists {
                let dir = copied_from(from, name, &format!("list-threads-{threads}-{name}"));
                let path = dir.join(name);
                let open = || {
                    SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide)
                        .ok()
                        .and_then(cut)
                };
                let nin = dir.join(format!("{name}.nin"));
                let nsq = dir.join(format!("{name}.nsq"));
                let index = std::fs::read(&nin).unwrap();
                let sequences = std::fs::read(&nsq).unwrap();
                let mut damaged: Vec<(&Path, Option<Vec<u8>>)> = (0..index.len())
                    .map(|at| {
                        let mut bytes = index.clone();
                        bytes[at] ^= 0xFF;
                        (nin.as_path(), Some(bytes))
                    })
                    .collect();
                damaged.extend([(nsq.as_path(), None), (nsq.as_path(), Some(Vec::new()))]);
                for (number, (file, bytes)) in damaged.iter().enumerate() {
                    match bytes {
                        None => std::fs::remove_file(file).unwrap(),
                        Some(bytes) => std::fs::write(file, bytes).unwrap(),
                    }
                    if let Some(mut db) = open() {
                        let what = format!("{threads} threads, {} damage {number}", file.display());
                        fails += usize::from(assert_check_on_pool(&mut db, pool, &what));
                    }
                    std::fs::write(&nin, &index).unwrap();
                    std::fs::write(&nsq, &sequences).unwrap();
                }
                std::fs::remove_dir_all(&dir).unwrap();
            }
            assert!(
                fails > 50,
                "{threads} threads: {fails} damaged databases fail"
            );
        });
    }
}

/// Two blocks far apart that fail (the sequence files of the second volume and of the last one
/// emptied: NCBI maps a file of no bytes as a null pointer, `Volume::x_empty_file_crash`; a cut
/// that keeps a byte leaves the reads in the mapped last page, which NCBI reads as zeros and the
/// check passes): the check fails with the error of the first of them, as the check of one thread
/// does, also on 8 threads that check the later block at the same time or before, again and
/// again. The later block's error is another (it names its own file).
#[test]
fn of_two_failing_blocks_the_first_ones_error_is_the_checks() {
    let dir = copied("nucl_mv", "two-failing");
    let path = dir.join("nucl_mv");
    let open = || SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let empty = |file: &str| std::fs::write(dir.join(file), b"").unwrap();
    empty("nucl_mv.05.nsq");
    let later = shared::x_check_nucleotide_stores_reference(&open(), "TBLASTX", 64).unwrap_err();
    empty("nucl_mv.01.nsq");
    let mut db = open();
    let first = shared::x_check_nucleotide_stores_reference(&db, "TBLASTX", 64).unwrap_err();
    assert_ne!(format!("{first:#}"), format!("{later:#}"));
    for threads in CHECK_THREADS {
        on_run_pool(threads, |pool| {
            for round in 0..if threads == 8 { 20 } else { 1 } {
                let what = format!("{threads} threads, round {round}");
                assert!(assert_check_on_pool(&mut db, pool, &what), "{what}");
            }
        });
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A block where NCBI's scan stops at a negative length (the fourth sequence's ambiguity offset
/// at its start) and a block after it that fails (the index's end of the last sequence moved
/// past the sequence file's mapped last page; a cut of the file inside that page fails no read):
/// the check of one thread stops before the failing block and passes with the sequences before
/// the stop, and so does the check on threads, which may read the failing block first. Without
/// the stop the check fails: one thread skips the negative length and reads the failing block.
#[test]
fn a_stop_before_a_failing_block_passes() {
    let count = nucleotides("nucl_v4").num_seqs() as usize;
    let dir = copied("nucl_v4", "stop-then-fail");
    let name = dir.join("nucl_v4");
    let nin = dir.join("nucl_v4.nin");
    let original = std::fs::read(&nin).unwrap();
    // Nucleotide `.nin` ends with 3 arrays of (num_oids + 1) u32s: header, sequence, ambiguity.
    let stride = 4 * (count + 1);
    let seq_at = |ordinal: usize| original.len() - 2 * stride + 4 * ordinal;
    let amb_at = |ordinal: usize| original.len() - stride + 4 * ordinal;
    let start =
        |ordinal: usize| u32::from_be_bytes(original[seq_at(ordinal)..][..4].try_into().unwrap());
    let mut bytes = original.clone();
    bytes[amb_at(3)..amb_at(3) + 4].copy_from_slice(&start(3).to_be_bytes());
    bytes[seq_at(count)..seq_at(count) + 4].copy_from_slice(&(1u32 << 16).to_be_bytes());
    std::fs::write(&nin, &bytes).unwrap();
    let mut db = SeqDb::open(name.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    for block_bytes in CHECK_BLOCK_BYTES {
        shared::x_check_nucleotide_stores_reference(&db, "TBLASTX", block_bytes).unwrap_err();
    }
    db.set_mt_stop_at_negative(true);
    for block_bytes in [0, 64] {
        let reference = shared::x_check_nucleotide_stores_reference(&db, "TBLASTX", block_bytes);
        assert_eq!(reference.unwrap().count, 3, "blocks of {block_bytes}");
    }
    for threads in CHECK_THREADS {
        on_run_pool(threads, |pool| {
            for round in 0..if threads == 8 { 20 } else { 1 } {
                for block_bytes in [0, 64] {
                    for window in [1, 3, 8 * threads] {
                        let what = format!(
                            "{threads} threads, round {round}, blocks of {block_bytes}, window {window}"
                        );
                        let checked = check_in(&db, pool, block_bytes, window).unwrap();
                        assert_eq!(checked.count, 3, "{what}");
                    }
                }
                let what = format!("{threads} threads, round {round}");
                assert!(assert_check_on_pool(&mut db, pool, &what), "{what}");
            }
        });
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// With NCBI's scan stopping at a negative length on a database that a list cuts, a stop in the
/// second volume ends the check before the reads that fail after it, in a later volume whose
/// sequence file is missing: the scan's reads of the excluded OIDs before a later block
/// (`SeqDb::mt_gap_stopped_before_at`; without every third OID) and of those after the last
/// included one (`SeqDb::mt_check_trailing_excluded`; without the last volume). The check passes
/// on threads that may check the later blocks first, as on one thread; without the negative
/// length it fails.
#[test]
fn a_stop_before_the_scans_failing_reads_of_excluded_oids_passes() {
    let volume = nucleotides("nucl_mv.01").num_seqs() as usize;
    let last_volume = nucleotides("nucl_mv.05").num_seqs();
    let num_oids = nucleotides("nucl_mv").num_seqs();
    let dir = copied("nucl_mv", "stop-then-excluded");
    let path = dir.join("nucl_mv");
    let nin = dir.join("nucl_mv.01.nin");
    let original = std::fs::read(&nin).unwrap();
    let stride = 4 * (volume + 1);
    let seq_at = original.len() - 2 * stride + 4;
    let amb_at = original.len() - stride + 4;
    let mut negative = original.clone();
    negative.copy_within(seq_at..seq_at + 4, amb_at);
    std::fs::remove_file(dir.join("nucl_mv.05.nsq")).unwrap();
    let lists: [(&str, &dyn Fn(u32) -> bool); 2] = [
        ("without every third OID", &|oid| oid % 3 != 2),
        ("without the last volume", &|oid| {
            oid < num_oids - last_volume
        }),
    ];
    for (list, keep) in lists {
        let open = |index: &[u8]| {
            std::fs::write(&nin, index).unwrap();
            let mut db = SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide).unwrap();
            db.set_mt_stop_at_negative(true);
            db.x_keep_oids(keep);
            db
        };
        let unstopped = open(&original);
        for block_bytes in CHECK_BLOCK_BYTES {
            shared::x_check_nucleotide_stores_reference(&unstopped, "TBLASTX", block_bytes)
                .unwrap_err();
        }
        let db = open(&negative);
        for threads in CHECK_THREADS {
            on_run_pool(threads, |pool| {
                for round in 0..if threads == 8 { 20 } else { 1 } {
                    for block_bytes in CHECK_BLOCK_BYTES {
                        let reference = shared::x_check_nucleotide_stores_reference(
                            &db,
                            "TBLASTX",
                            block_bytes,
                        );
                        assert!(reference.is_ok(), "{list}, blocks of {block_bytes}");
                        for window in [1, 3, 8 * threads] {
                            let what = format!(
                                "{list}, {threads} threads, round {round}, blocks of \
                                 {block_bytes}, window {window}"
                            );
                            let check = check_in(&db, pool, block_bytes, window);
                            assert_same_check(&check, &reference, &what);
                        }
                    }
                }
            });
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Writes the version-4 nucleotide volume `{dir}/{name}` of sequences of `bytes` 2-bit bytes
/// each, every byte 0 (`4 * (bytes - 1)` bases), without ambiguity data, its header file empty.
fn write_v4_nucleotides(dir: &Path, name: &str, bytes: &[u32]) {
    let mut offsets = vec![0u32];
    for &length in bytes {
        offsets.push(offsets.last().unwrap() + length);
    }
    let bases: Vec<u32> = bytes.iter().map(|&length| 4 * (length - 1)).collect();
    let mut index = Vec::new();
    // Version 4, nucleotide.
    for word in [4u32, 0] {
        index.extend_from_slice(&word.to_be_bytes());
    }
    for text in [&b"unit"[..], b"Jan 1, 2026  12:00 PM"] {
        index.extend_from_slice(&(text.len() as u32).to_be_bytes());
        index.extend_from_slice(text);
    }
    index.extend_from_slice(&(bytes.len() as u32).to_be_bytes());
    let total: u64 = bases.iter().map(|&length| u64::from(length)).sum();
    index.extend_from_slice(&total.to_le_bytes());
    index.extend_from_slice(&bases.iter().max().unwrap().to_be_bytes());
    // The header, sequence and ambiguity offsets (the ambiguity data of each sequence end where
    // they start, at the next sequence).
    let ambiguity: Vec<u32> = offsets[1..].iter().chain(offsets.last()).copied().collect();
    for word in std::iter::repeat_n(0, offsets.len())
        .chain(offsets.iter().copied())
        .chain(ambiguity)
    {
        index.extend_from_slice(&word.to_be_bytes());
    }
    std::fs::write(dir.join(format!("{name}.nin")), index).unwrap();
    let sequences = vec![0u8; *offsets.last().unwrap() as usize];
    std::fs::write(dir.join(format!("{name}.nsq")), sequences).unwrap();
    std::fs::write(dir.join(format!("{name}.nhr")), b"").unwrap();
}

/// The check reads the blocks of several sequences into buffers of its own (`XCheckBuffers`),
/// at most one for each thread, each made with room for a whole block as a buffer that glibc maps
/// apart (`utils::x_mapped::x_unthresholded_capacity`), and gives none to the pool of
/// `utils::x_mapped::X_BYTES`: also the buffer of a block of exactly 1 MiB (two sequences of
/// 512 KiB), the size from which a worker's read gives its buffer to that pool. What carries the
/// claim: after the pass the check's list holds between one buffer and one for each thread (a
/// read that kept the block's bytes elsewhere, in that pool or dropped, leaves the list empty:
/// `XCheckBuffers::give` keeps only a buffer with room for a block), each of the capacity the
/// check makes. The pool's idle count is not read: other tests use the pool at the same time.
#[test]
fn the_check_reads_into_its_own_buffers_and_gives_none_to_the_pool() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-x-db-stream-check-buffers-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    write_v4_nucleotides(&dir, "mib", &[1 << 19, 1 << 19]);
    let db = SeqDb::open(dir.join("mib").to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let block = db.next_block(0, 1 << 20).unwrap();
    assert_eq!(block.len(), 2, "one block of 1 MiB");
    let capacity = crate::utils::x_mapped::x_unthresholded_capacity(1 << 20, 1);
    for threads in CHECK_THREADS {
        on_run_pool(threads, |pool| {
            for window in [1, 8 * threads] {
                let what = format!("{threads} threads, window {window}");
                let buffers = shared::XCheckBuffers::default();
                let checked = shared::x_check_nucleotide_stores_in(
                    &db,
                    "TBLASTX",
                    pool,
                    1 << 20,
                    window,
                    &buffers,
                )
                .unwrap();
                assert_eq!(
                    checked,
                    shared::x_check_nucleotide_stores_reference(&db, "TBLASTX", 1 << 20).unwrap(),
                    "{what}"
                );
                assert_eq!(checked.count, 2, "{what}");
                let held = buffers.x_held();
                assert!((1..=threads).contains(&held.len()), "{what}: {held:?}");
                for held_capacity in held {
                    assert_eq!(held_capacity, capacity, "{what}");
                }
            }
        });
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
