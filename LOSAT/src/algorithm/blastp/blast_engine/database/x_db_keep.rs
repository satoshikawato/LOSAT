//! EXPERIMENT (LOSAT_X_BPDBKEEP): the preliminary stage of a `-db` search with one search scratch
//! and one block buffer per worker for the whole stage.
//!
//! Without the switch, every task of a round of `search_blocks_of` makes a search scratch
//! (`new_scratch`: the offset pairs, 256 KiB, the diagonal table, up to 512 KiB with a query block
//! of 50,000 letters, and smaller vectors) and reads its block into a new buffer (up to 1 MiB), and
//! drops both when it ends. glibc maps an allocation of 128 KiB or more, and raises its mmap
//! threshold to the size of each mapped block that is freed (up to 32 MiB on 64-bit): after the
//! first such free the scratches and blocks of the worker threads come from their arenas, and the
//! space they leave there stays resident (the check of `IndexFile::open`, which read 1 MiB at a
//! time, raised it 0.8 s into the search). BLASTP of 100 UniRef50 queries against UniRef50 at 32
//! threads peaked at 208.7 MiB, against 136 MiB with the threshold held at 128 KiB (a diagnostic
//! `GLIBC_TUNABLES` run; v4-MF t3, v4-D12 s15).
//!
//! With the switch, each worker of the pool keeps one scratch and one block buffer for the whole
//! stage (`x_db_window.rs`, builds with threads), and the one-thread loop here, which is also the
//! whole stage of a build without threads, keeps one of each: it reads every block into one buffer
//! (below 1 MiB: a block of 1 MiB or more, a protein of a million residues or more, takes a
//! buffer of `utils::x_mapped::X_BYTES` and gives it back, `SeqDb::x_read_block_into`, as BLASTN's
//! blocks; without 64-bit glibc, as on wasm32, that buffer is a plain one and is freed). The check
//! of `IndexFile::open` reads 64 KiB at a time (`seqdb/index.rs`). NCBI's threads allocate their
//! search structures once each (`BlastCoreAuxStruct`, `aux_struct->offset_pairs`, cited at
//! `BlastpSubjectScratch`) and read the sequences in the mapped files.
//!
//! Why the reports do not change: the blocks, their reads and checks are those of
//! `search_blocks_of`, searched in ordinal order by the loop of `search_blocks_made`, which differs
//! only in the buffer and in how it reads the index entries that cut the blocks (`BlockLister`);
//! the window's argument is in its header. No floating-point operation changes
//! order.
//!
//! `LOSAT_X_BPDBKEEP` is a switch of the strict set: on unless it is `0`, with no rule of its own:
//! the preliminary stage of every BLASTP search with `-db` takes this path, in every build and at
//! every thread count (`-subject` has no blocks). The chains of BLASTP's lookup builds
//! (`tblastx/lookup/backbone.rs`) follow it with `-subject` too; the index check and the header
//! pieces of the title checks for every program that opens a database.

use anyhow::Result;

use crate::algorithm::common::database::ScanEnd;
use crate::seqdb::{BlockLister, BlockRange, SeqDb, SequenceBlock};
use crate::utils::threading::SearchPool;

use super::{
    block_subject, prepare_search_block, BlastpDatabase, BlastpSubjectRef, BlastpSubjectResult,
    BlastpSubjectScratch, PrelimSink,
};

// No NCBI counterpart: the size of the blocks (scheduling); it changes no value NCBI computes.
/// The largest block of the preliminary stage with the switch (`x_db_cut.rs`
/// `x_db_cut_block_bytes`): a worker's kept block buffer stays below glibc's first mmap threshold
/// (128 KiB) and so in the worker's arena, where the space it takes is the space a task's block
/// took without the switch, instead of a mapping of its own beside the arena (1 MiB per worker:
/// BLASTP of 100 UniRef50 queries against UniRef50 at 32 threads peaked 12 MiB above the search
/// without the switch with blocks of 1 MiB, v4-D12 s17).
pub(super) const X_KEEP_BLOCK_BYTES: u64 = 96 << 10;

// No NCBI counterpart: reads the LOSAT_X_BPDBKEEP switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPDBKEEP): a strict-set switch, on unless it is `0`.
pub(super) fn x_bp_db_keep() -> bool {
    crate::seqdb::x_bp_db_keep()
}

/// `read_search_block` with the bytes in the worker's buffer `kept` (`SeqDb::x_read_block_into`;
/// `SequenceBlock::x_into_kept` gives it back); the errors name `program`.
pub(super) fn x_read_search_block_into(
    db: &SeqDb,
    range: BlockRange,
    kept: &mut Vec<u8>,
    program: &str,
) -> Result<SequenceBlock> {
    let block = db
        .x_read_protein_search_block_into(range, kept)
        .map_err(|error| crate::algorithm::common::database::search_read_error(error, program))?;
    prepare_search_block(&block, db.oid_map(), program)?;
    Ok(block)
}

#[cfg(test)]
thread_local! {
    /// The stages that this thread ran in `x_search_blocks_kept` (tests only).
    pub(super) static X_KEPT_STAGES: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

// No NCBI counterpart: scheduling of the preliminary loop and where its buffers are kept (NCBI's
// loop is cited above `search_blocks`); it changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPDBKEEP): `search_blocks_of` (the same blocks of at most `block_bytes`)
/// with one scratch and one block buffer per worker for the whole stage: in the window of
/// `x_db_window.rs` where the pool has threads, else in the loop here (module header).
#[allow(clippy::too_many_arguments)]
pub(super) fn x_search_blocks_kept<S, K, P>(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    window: i32,
    block_bytes: u64,
    blocks_per_thread: usize,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    #[cfg(test)]
    X_KEPT_STAGES.set(X_KEPT_STAGES.get() + 1);
    let db = &database.db;
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        if super::super::blastp_should_parallelize_stage(
            "prelim",
            pool.threads(),
            pool.threads(),
            db.num_seqs() as usize,
            db.num_seqs() as usize,
        ) && pool.enabled()
        {
            return super::x_db_window::x_search_blocks_windowed(
                database,
                pool,
                window,
                block_bytes,
                blocks_per_thread,
                new_scratch,
                process_subject,
                sink,
            );
        }
        if super::x_db_window::x_bp_db_wide() {
            // The blocks are searched one after another, no window.
            crate::utils::xreach::x_reach!("LOSAT_X_BPDBWIDE", false);
        }
    }
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let _ = (window, blocks_per_thread);

    let mut scratch = new_scratch();
    let mut subject_result = BlastpSubjectResult::new(0);
    let mut bytes = Vec::new();
    let mut end = ScanEnd::default();
    let mut next_ordinal = 0u32;
    let mut blocks = BlockLister::new();
    let stop = pool.stop();
    #[cfg(test)]
    stop.note("database blocks");
    'blocks: while let Some(range) = blocks.next(db, next_ordinal, block_bytes) {
        let block = x_read_search_block_into(db, range, &mut bytes, database.program)?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        let (read, stopped) = (block.len(), block.stopped_at_negative());
        for i in 0..block.len() {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1580-1583
            if stop.asked() {
                break 'blocks;
            }
            process_subject(
                &mut scratch,
                range.first_ordinal as usize + i,
                block_subject(&block, i),
                &mut subject_result,
            );
            sink.add(&mut subject_result);
        }
        next_ordinal = range.end_ordinal();
        block.x_into_kept(&mut bytes);
        let counted = std::mem::take(&mut scratch.counted);
        if end.extend(ScanEnd::of_block(range, read, stopped, counted)) {
            break;
        }
    }
    Ok(end)
}
