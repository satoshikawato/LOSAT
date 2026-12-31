//! EXPERIMENT (LOSAT_X_PAIRPARFOLD; a strict-set switch since 2026-10-17): the
//! diagonal-hash fold of the strips paths of PAIRPAR (blastn's one-hit fold, the
//! parent's `fold`) and `LOSAT_X_PAIRPARDISC` (dc-megablast's two-hit fold,
//! `disc::fold_two_hit`) split by diagonal-hash bucket over the threads of the search pool,
//! instead of done by the owner thread alone. No NCBI counterpart (scheduling only).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-381
//! (`s_BlastDiagHashRetrieve`)
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449
//! (`s_BlastDiagHashInsert`)
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:825-841,853-858,939-941
//! (`s_BlastnDiagHashExtendInitialHit`)
//!
//! How the stage runs (`seed_stage_part`): the participants are the owner (the thread that
//! searches the chunk) and up to `threads - 1` jobs of an `in_place_scope` (one per helper,
//! EXPERIMENT LOSAT_X_BNUNITS: a claimant of the chunk's subject that offered itself or an idle
//! thread; `threads - 1` without a count). With a count the stage starts with the helpers it finds
//! (at most as many as it has strips less one), and while strips are not handed out a participant
//! that finished a unit starts one more for each helper that came since (`Late`), at the next seat
//! never used, until `threads` seats are taken. Who scans or folds changes nothing below. Each
//! participant claims
//! the next strip of the scan (`plan_strips`; the parent's `scan_strip` or
//! `disc::scan_strip_disc`) when it lies within `ahead` strips of the slowest partition, cuts
//! the strip's seeds by partition (`bucket % parts`, `bucket` NCBI's hash of the seed's
//! diagonal; a stable counting sort, so each partition keeps the seeds in scan order) and folds
//! partition p of the next strip of any partition p it can lock (`try_lock`), into a table of
//! that partition (`PartState::hash`). The owner alone can scan every strip and fold every
//! partition, so no participant waits for a job that may never start. A helper job that starts
//! on a participant's thread (a thread that waits inside a nested parallel call of its own scan
//! or fold) returns at once; a helper on any other thread that finds nothing to do leaves once
//! the whole stage has made no progress (no strip scanned, no partition folded; with
//! LOSAT_X_PAIRPARHOME no strip handed out, no strip folded by any partition) for
//! `HELPER_STALL` (the owner never leaves). A thread that waits inside a piece of a
//! participant's nested call that it stole may run a helper job above the work it interrupted;
//! that helper waits for the stage while the stage waits for that work (the pattern that hung
//! LOSAT_X_BNSTREAM, #218; test `a_nested_parallel_call_in_every_participant_does_not_hang`)
//! until the stall exit releases it. At the end the hits are put in the order of their seeds'
//! keys (strip, position in the strip's scan order) and the changed buckets of every partition
//! are written into the stage's table with the reference's cell numbers (`merge`).
//! EXPERIMENT (`seed_stage_part_lists`: LOSAT_X_DCSEEDLEAN for dc-megablast's stages,
//! LOSAT_X_BNSEEDLISTS for those of `x_pair_seed.rs` and `na`): the home loop's strips are
//! scanned straight into the partitions' lists (`PartSink`: each seed in the partition of the
//! cut, numbered in scan order, so the lists are those of the stable cut), and the folds do not
//! record the buckets they change, so the merge writes back every bucket of each partition (an
//! unchanged one has the stage's chain, its cells below the stage's occupancy, so writing it
//! back changes nothing).
//! With LOSAT_X_PAIRPARHOME (on by default) the participants share the folds otherwise: each
//! partition has a home participant that folds it run by run of ready strips, and the others
//! fold it only in the cases `seed_stage_home` lists; the argument below needs only that each
//! partition folds its strips in order with one folder at a time, which both ways keep.
//!
//! Every stage on the chains copies the stage's table into every partition's table
//! (`rebuild`), so the partition tables never carry anything from one stage to the next; only
//! their allocations (and those of the strip and merge buffers) stay, in the batch's free list
//! (`PartPool`, LOSAT_X_BNUNITS) or, without the batch's registry, in the subject scratch
//! (`PartScratch`, a field of `run.rs` `SubjectScratch`). With LOSAT_X_DCLATEST the strips stage
//! folds on the maps instead and copies no table (`rebuild` calls `DiagLatest::begin` on each
//! partition's map): the maps (`PartState::latest`) carry their entries from stage to stage,
//! all dead at the next stage's start (module comment (vii) of `x_dc_latest.rs`), and are emptied
//! where they may not be (after the offset's clear, or on another thread's table). A stage from a
//! later point of its chunk gives each map the live cells of its buckets (module comment (viii)
//! there).
//!
//! Why the output is the same:
//! - A seed's fold reads and writes the table only through its own diagonal's bucket: the
//!   retrieve walks `backbone[bucket]`'s chain, the insert walks the same chain and changes a
//!   cell of it (the cell of the diagonal, or a stale cell it takes over) or appends a cell and
//!   links it at that bucket's head, and `LOSAT_X_DIAGLV` reads and raises `max_level[bucket]`.
//!   The append also reads and writes `occupancy` and `capacity`, the only state shared by the
//!   buckets (below). `s_TypeOfWord` (the lookup table, the query masks, the subject) and the
//!   ungapped extension (the query, the subject, the matrix) read only the inputs, and with
//!   `scan_range == 0` (in the scope of both strips paths) `Delta` is 0 and the off-diagonal
//!   loop, the only reader of other diagonals, runs no iteration. The hit list is only appended
//!   to.
//! - So the chain a seed reads is changed only by seeds of its bucket, all of which are in its
//!   partition, and a partition folds its seeds in the reference order (the strips in order, a
//!   strip's seeds in the scan order). Since partition p's table starts with the stage's chains
//!   of p's buckets, every seed makes the reference's decisions (the `last_hit` test, the
//!   window test, `s_TypeOfWord`, the extension and the cutoff) and the reference's changes to
//!   its chain, by induction over the reference order.
//! - The reference numbers an appended cell `occupancy` at the time of the append, so the
//!   appends of the stage get the numbers occ0, occ0 + 1, ... in the reference order of the
//!   appending seeds, which is the order of their keys (one insert per seed). The merge gives
//!   the append of rank r among all partitions' appends the number occ0 + r and maps the
//!   `next` links and the heads that point to appended cells; a cell's contents and its place in
//!   its chain are those of its partition. The capacity: the reference doubles it before an
//!   append when `occupancy == capacity`, so from c0 at the stage's start it ends at the
//!   smallest c0 * 2^k that holds the final occupancy, which the merge sets. The bounds of
//!   `LOSAT_X_DIAGLV` are per bucket. The table is therefore the reference's cell for cell.
//! - The reference pushes a seed's hit when the seed is folded and each seed pushes at most
//!   one, so the hits in key order are the reference's list element for element.
//! - No floating-point value is computed in the fold, so no order of floating-point
//!   operations changes.
//! - A one-hit table searched without the one-thread history (`diag_spec.rs`, "Where it is used")
//!   keeps, beside the chains, a state per bucket for the check in ordinal order. The folds without
//!   `HISTORY` keep it in the partition's table, by the steps of the reference scan, and the merge
//!   takes the state of each partition's buckets instead of the chains, which nothing reads again:
//!   no cell needs its number, so the appends are not recorded.

use super::super::query_batches::{StageHashes, TableBatches};
use super::super::{DiagHashCell, DiagHashTable, UngappedHit, DIAGHASH_NUM_BUCKETS};
use super::latest::DiagLatest;
use super::{FoldCounts, Resume, Seed, SeedOut};
use crate::algorithm::common::database::PASS_BATCHES;

// EXPERIMENT (LOSAT_X_SEEDPIECE): the home stage of `seed_stage_part_lists` in seed pieces of a
// fixed size (`x_pair_seed_piece.rs`).
#[path = "x_pair_seed_piece.rs"]
mod piece;
pub(super) use piece::PieceSink;
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, PoisonError, RwLock};

/// No NCBI counterpart: reads LOSAT_X_PAIRPARFOLD once (a strict-set switch: on unless it is `0`).
/// It does not change any value NCBI computes.
fn switch_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_PAIRPARFOLD"))
}

/// No NCBI counterpart: the number of partitions of a stage on `threads` threads (one per
/// thread, at most one per bucket), or `None` when the switch is off or the pool has one
/// thread (the owner folds).
///
/// The hashes of several NCBI batches (`several`) are folded in partitions always, those of each
/// batch apart (`SeedParts`): then the count is the partitions of each batch, at least one.
pub(super) fn partitions(threads: usize, several: bool) -> Option<usize> {
    if switch_on() {
        // A stage on a pool has two threads or more; one thread in the dc-megablast stages
        // without a pool (LOSAT_X_BNDCONE).
        crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARFOLD", threads >= 2);
    }
    let parts = (switch_on() && threads >= 2).then(|| threads.min(DIAGHASH_NUM_BUCKETS));
    if several {
        parts.or(Some(1))
    } else {
        parts
    }
}

/// No NCBI counterpart: reads LOSAT_X_PAIRPARHOME once (a strict-set switch: on unless it is
/// `0`): the participants of a partitioned stage fold their home partitions (`seed_stage_home`)
/// instead of any partition they can lock. It does not change any value NCBI computes.
fn home_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_PAIRPARHOME"))
}

/// No NCBI counterpart: reads LOSAT_X_PAIRPARMERGE once (a strict-set switch: on unless it is
/// `0`): the merge of a partitioned stage puts the stage's hits in key order strip by strip, on a
/// pool in ranges of strips (`hits_by_strips`), instead of with one sort of all of them. It does
/// not change any value NCBI computes.
fn merge_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_PAIRPARMERGE"))
}

/// No NCBI counterpart (scheduling only, LOSAT_X_PAIRPARMERGE): the ranges of strips per thread of
/// the pool that `hits_by_strips` asks for (more ranges than threads, so that a range with many hits
/// does not hold the others back); a stage of many hits asks for more, one per `MERGE_BACK` hits.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
const MERGE_RANGES_PER_THREAD: usize = 2;

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:368
#[inline(always)]
fn bucket_of_diag(diag: i32) -> usize {
    ((diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32) as usize
}

/// The bucket of a seed's diagonal, with the diagonal as the folds compute it (`diag = s_off -
/// q_off`, as `i32`).
#[inline(always)]
fn bucket_of(seed: &Seed) -> usize {
    bucket_of_diag((seed.s as isize - seed.q as isize) as i32)
}

/// No NCBI counterpart: the partitions of a stage: `per_batch` of the diagonal-hash buckets
/// (`bucket % per_batch`) for each NCBI batch searched now, batch after batch. A partition so has
/// the seeds of one batch and folds them into a copy of that batch's hash.
pub(super) struct SeedParts {
    /// The partition of each bucket among those of its batch.
    table: [u16; DIAGHASH_NUM_BUCKETS],
    per_batch: usize,
    /// The partitions of the stage.
    count: usize,
    /// Of several batches (`SEVERAL`): where each one's letters end in the concatenated query, and
    /// its first partition, `NO_PART` for a batch that is not searched now.
    places: [(u32, u16); PASS_BATCHES],
}

const NO_PART: u16 = u16::MAX;
const _: () = assert!(DIAGHASH_NUM_BUCKETS * PASS_BATCHES < NO_PART as usize);

impl SeedParts {
    pub(super) fn new(
        per_batch: usize,
        hashes: &StageHashes<'_>,
        query_batches: &TableBatches,
    ) -> Self {
        assert!(
            (1..=DIAGHASH_NUM_BUCKETS).contains(&per_batch),
            "LOSAT_X_PAIRPARFOLD: {per_batch} partitions"
        );
        let mut places = query_batches.letter_ends().map(|end| (end, NO_PART));
        let mut count = 0;
        for batch in hashes.searched() {
            places[batch].1 = count as u16;
            count += per_batch;
        }
        Self {
            table: std::array::from_fn(|b| (b % per_batch) as u16),
            per_batch,
            count,
            places,
        }
    }

    /// The partition of `seed`; `None` when its batch is not searched now. With one batch
    /// (`SEVERAL` false) nothing is asked but the bucket.
    #[inline(always)]
    pub(super) fn of<const SEVERAL: bool>(&self, seed: &Seed) -> Option<usize> {
        let part = self.table[bucket_of(seed)] as usize;
        if !SEVERAL {
            return Some(part);
        }
        // (A seed's word lies in its context, so in its batch's letters.)
        let (_, first) = *self.places.iter().find(|&&(end, _)| seed.q < end)?;
        (first != NO_PART).then_some(first as usize + part)
    }
}

/// What a fold call of one partition writes besides the table and the hit list: the keys of
/// its hits and of its inserts that appended a cell, the buckets its inserts changed, and its
/// time in ungapped extensions (LOSAT_TIMING, flushed once per stage). A fold without
/// partitions (`PT` false) writes nothing here.
#[derive(Default)]
pub(super) struct PartOut {
    /// The strip being folded (the high half of the keys).
    pub(super) strip: u64,
    pub(super) hit_keys: Vec<u64>,
    appends: Vec<(u64, u32)>,
    touched: Vec<bool>,
    dirty: Vec<u16>,
    /// EXPERIMENT (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): the stage's folds do not record the
    /// buckets they change
    /// (`touched`, `dirty`; `insert_t` without `TRACK`), and the merge writes back every bucket of
    /// the partition.
    all_dirty: bool,
    /// EXPERIMENT (LOSAT_X_DCLATEST, `x_dc_latest.rs`): the stage's folds keep the partition's map
    /// of the latest inserts (`PartState::latest`) instead of its table, and the merge writes
    /// back no bucket (the stage's table is not read again before it is dead, module comment
    /// (vii) of `x_dc_latest.rs`).
    latest: bool,
    pub(super) ungapped_ns: u64,
    pub(super) ungapped_calls: u64,
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl PartOut {
    /// Tests of the folds with partitions (`PT`): an `out` as a partition's has it, for the
    /// stage of strip 3 whose folds record their buckets (`track`) or not (`all_dirty`).
    pub(super) fn of_test_strip(track: bool) -> Self {
        PartOut {
            strip: 3,
            touched: vec![false; DIAGHASH_NUM_BUCKETS],
            all_dirty: !track,
            ..PartOut::default()
        }
    }

    /// Everything a fold wrote here: the keys of its hits and of its appending inserts, the
    /// buckets it changed, and its count of ungapped extensions.
    pub(super) fn recorded(&self) -> (Vec<u64>, Vec<(u64, u32)>, Vec<u16>, u64) {
        (
            self.hit_keys.clone(),
            self.appends.clone(),
            self.dirty.clone(),
            self.ungapped_calls,
        )
    }
}

impl PartOut {
    /// The key of seed `k` of a fold call: (strip, the seed's position in the strip's scan
    /// order).
    #[inline(always)]
    pub(super) fn key(&self, pos: &[u32], k: usize) -> u64 {
        (self.strip << 32) | u64::from(pos[k])
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:939-941
/// A fold's insert (`DiagHashTable::insert_memo`; with `LEAN`, LOSAT_X_FOLDLEAN, the same statements
/// inlined, `insert_inl`). Without `MEMO` the table has no memo (LOSAT_X_DIAGLV2) and the insert
/// does not test for one: `insert_history`, the statements before that switch (with `LEAN` inlined,
/// `insert_inl` without `MEMO`). With partitions (`PT`) it also records
/// the diagonal's bucket and, when the insert appended a cell, the seed's key with the cell's
/// number in the partition's table.
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) fn insert<const PT: bool, const LEAN: bool, const MEMO: bool>(
    hash: &mut DiagHashTable,
    out: &mut PartOut,
    key: u64,
    diag: i32,
    level: i32,
    hit_len: i32,
    hit_saved: bool,
    s_off: i32,
    window_size: i32,
) {
    insert_t::<PT, LEAN, MEMO, true, true>(
        hash,
        out,
        key,
        diag,
        level,
        hit_len,
        hit_saved,
        s_off,
        window_size,
    );
}

/// `insert`; EXPERIMENT (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): without `TRACK` a partition's
/// insert does not record the diagonal's bucket (`PartOut::all_dirty`). Without `HISTORY` the table
/// is a one-hit one searched without the one-thread history (`diag_spec.rs`): the insert keeps the
/// bucket's state, and a partition records nothing (`merge`).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) fn insert_t<
    const PT: bool,
    const LEAN: bool,
    const MEMO: bool,
    const TRACK: bool,
    const HISTORY: bool,
>(
    hash: &mut DiagHashTable,
    out: &mut PartOut,
    key: u64,
    diag: i32,
    level: i32,
    hit_len: i32,
    hit_saved: bool,
    s_off: i32,
    window_size: i32,
) {
    if !HISTORY {
        debug_assert!(!LEAN && !MEMO, "a two-hit fold without the history");
        debug_assert!(hash.is_spec());
        hash.insert_plain(diag, level, hit_len, hit_saved, s_off, window_size);
        return;
    }
    if PT {
        // a stage whose folds do not record their buckets merges every bucket
        debug_assert!(
            TRACK || out.all_dirty,
            "an untracked fold outside its stage"
        );
        debug_assert!(
            !out.latest,
            "LOSAT_X_DCLATEST: a table insert in a map stage"
        );
        let occupancy = hash.occupancy;
        if LEAN {
            hash.insert_inl::<MEMO, true>(diag, level, hit_len, hit_saved, s_off, window_size);
        } else if MEMO {
            hash.insert_memo(diag, level, hit_len, hit_saved, s_off, window_size);
        } else {
            hash.insert_history(diag, level, hit_len, hit_saved, s_off, window_size);
        }
        if TRACK {
            let bucket = bucket_of_diag(diag);
            if !out.touched[bucket] {
                out.touched[bucket] = true;
                out.dirty.push(bucket as u16);
            }
        }
        if hash.occupancy != occupancy {
            out.appends.push((key, occupancy));
        }
    } else if LEAN {
        hash.insert_inl::<MEMO, true>(diag, level, hit_len, hit_saved, s_off, window_size);
    } else if MEMO {
        hash.insert_memo(diag, level, hit_len, hit_saved, s_off, window_size);
    } else {
        hash.insert_history(diag, level, hit_len, hit_saved, s_off, window_size);
    }
}

/// No NCBI counterpart (scheduling only): a partition's state during a stage, on cache lines of
/// its own. The participants poll every partition's lock (`try_lock`) while one of them folds
/// into it; without the alignment the lock word and the first fields shared a line with the
/// fields the folding thread writes, or with the neighbouring partition's, as the size of
/// `PartState` placed them (DiagHashTable's memo of LOSAT_X_DIAGLV2 made DQ n16 x1.028 slower
/// with both switches off: memory-ordering machine clears x1.37, same instructions). With
/// LOSAT_X_PAIRPARHOME (`seed_stage_home`) also each partition's next strip, which its folder
/// writes after every strip and the others read.
#[repr(align(128))]
struct OwnLines<T>(T);

/// The fold state of one partition (its allocations kept in the `PartScratch` between stages; its contents set by `rebuild` at the start of every stage).
pub(super) struct PartState {
    /// The NCBI batch whose seeds the partition has (`SeedParts`; 0 with one batch).
    batch: usize,
    /// The partition's table: a copy of the stage's table at the start of the stage, of which
    /// the partition reads and changes only the chains of its own buckets.
    pub(super) hash: DiagHashTable,
    pub(super) hits: Vec<UngappedHit>,
    pub(super) out: PartOut,
    pub(super) counts: FoldCounts,
    /// the time in ungapped extensions of the folds of this partition (LOSAT_TIMING)
    pub(super) scan_pause_ns: u64,
    fold_ns: u64,
    /// The next strip this partition folds.
    next: usize,
    /// The numbers of the partition's appended cells in the stage's table.
    map: Vec<u32>,
    /// EXPERIMENT (LOSAT_X_DCLATEST): the partition's map of the latest inserts, in a stage
    /// whose folds keep it (`PartOut::latest`) instead of `hash`; carried from stage to stage
    /// (`DiagLatest::begin`).
    pub(super) latest: DiagLatest,
}

impl PartState {
    fn new() -> Self {
        PartState {
            batch: 0,
            hash: DiagHashTable {
                num_buckets: 0,
                occupancy: 0,
                capacity: 0,
                backbone: Vec::new(),
                chain: Vec::new(),
                offset: 0,
                window: 0,
                max_level: Vec::new(),
                x_last: Vec::new(),
                x_memo_left: false,
                #[cfg(debug_assertions)]
                x_last_fresh: true,
                spec: None,
                handed_over: None,
            },
            hits: Vec::new(),
            out: PartOut {
                touched: vec![false; DIAGHASH_NUM_BUCKETS],
                ..PartOut::default()
            },
            counts: FoldCounts::default(),
            scan_pause_ns: 0,
            fold_ns: 0,
            next: 0,
            map: Vec::new(),
            latest: DiagLatest::default(),
        }
    }

    /// The per-stage fields back to the start of a stage.
    fn reset(&mut self) {
        self.hits.clear();
        self.out.strip = 0;
        self.out.hit_keys.clear();
        self.out.appends.clear();
        for &bucket in &self.out.dirty {
            self.out.touched[bucket as usize] = false;
        }
        self.out.dirty.clear();
        self.out.ungapped_ns = 0;
        self.out.ungapped_calls = 0;
        self.counts = FoldCounts::default();
        self.scan_pause_ns = 0;
        self.fold_ns = 0;
        self.next = 0;
        self.map.clear();
    }

    /// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): room for the keys of the hits of `seeds`
    /// more seeds (one hit per seed at most), before they are folded: a long list of keys is
    /// mapped, as the hits are (`x_push_ungapped`), so that `give_back` returns it to the system.
    #[inline(always)]
    fn room_for_keys(&mut self, seeds: usize) {
        let keys = &mut self.out.hit_keys;
        if keys.capacity() - keys.len() < seeds && super::super::x_bnunits::on() {
            crate::utils::x_mapped::x_reserve_mapped(keys, seeds);
        }
    }

    /// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): the partition's hits and their keys freed
    /// where they are long (`X_MAPPED_FROM` bytes: mapped buffers), once the merge has copied the
    /// hits into the chunk's list. A chunk of 5 Mb with a million hits left 40 to 70 MB of them in
    /// each free scratch, the longest list each partition ever had, while the chunk's gapped
    /// stage and other chunks' stages ran; the short lists of a stage of few hits stay for the
    /// next one.
    fn give_back(&mut self) {
        fn free_long<T>(list: &mut Vec<T>) {
            if list.capacity() * size_of::<T>() >= crate::utils::x_mapped::X_MAPPED_FROM {
                *list = Vec::new();
            }
        }
        free_long(&mut self.hits);
        free_long(&mut self.out.hit_keys);
    }
}

/// The seeds of one strip cut by partition: partition p's seeds are `seeds[offs[p]..offs[p +
/// 1]]`, in scan order, with their positions in the strip's scan order in `pos`; or, where the
/// scan filled the partitions' lists (`split`, EXPERIMENT LOSAT_X_DCSEEDLEAN /
/// LOSAT_X_BNSEEDLISTS), `lists[p]`.
#[derive(Default)]
struct StripBuf {
    seeds: Vec<Seed>,
    pos: Vec<u32>,
    offs: Vec<u32>,
    lists: Vec<PartSeeds>,
    split: bool,
}

impl StripBuf {
    /// Partition p's seeds of the strip and their positions in the strip's scan order.
    #[inline(always)]
    fn part(&self, p: usize) -> (&[Seed], &[u32]) {
        if self.split {
            let list = &self.lists[p];
            (&list.seeds, &list.pos)
        } else {
            let (a, b) = (self.offs[p] as usize, self.offs[p + 1] as usize);
            (&self.seeds[a..b], &self.pos[a..b])
        }
    }
}

/// No NCBI counterpart (scheduling only, LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): one
/// partition's seeds of a strip, in scan order, with their positions in the strip's scan order.
#[derive(Default)]
struct PartSeeds {
    seeds: Vec<Seed>,
    pos: Vec<u32>,
}

/// No NCBI counterpart (scheduling only, LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): the receiver
/// of a strip's seeds that puts each seed in its partition's list (`parts`), numbering them in scan
/// order, so the strip needs no cut: the lists are those of the stable counting sort of
/// `seed_stage_home`'s `produce`.
pub(super) struct PartSink<'a, const SEVERAL: bool = false> {
    parts: &'a SeedParts,
    lists: &'a mut [PartSeeds],
    k: u32,
}

impl<const SEVERAL: bool> SeedOut for PartSink<'_, SEVERAL> {
    #[inline(always)]
    fn push(&mut self, seed: Seed) {
        let Some(p) = self.parts.of::<SEVERAL>(&seed) else {
            return;
        };
        debug_assert!(p < self.lists.len());
        // SAFETY: `of` gives a partition below `SeedParts::count`, the number of lists
        // (`produce`).
        let list = unsafe { self.lists.get_unchecked_mut(p) };
        list.seeds.push(seed);
        list.pos.push(self.k);
        self.k += 1;
    }
}

/// No NCBI counterpart (scheduling only): the allocations of the partitioned fold's partition
/// tables and buffers, kept from one stage to the next in the batch's free list (`PartPool`) or
/// the subject scratch (`run.rs` `SubjectScratch`). No content is carried over: every stage copies the stage's table into the
/// partition tables (`rebuild`); only the maps of LOSAT_X_DCLATEST go on to the next stage,
/// whose entries are all dead there, or the map is emptied (`begin`; `x_dc_latest.rs`, module
/// comment (vii)).
#[derive(Default)]
pub(in super::super) struct PartScratch {
    parts: Vec<PartState>,
    spare: Vec<StripBuf>,
    raw: Vec<Vec<Seed>>,
    order: Vec<(u64, u32, u32)>,
    apps: Vec<(u64, u32, u32)>,
    /// EXPERIMENT (LOSAT_X_SEEDPIECE): the chains of the pool's slots (allocated when first
    /// used) and the pool's seeds (`piece::Store`).
    arenas: Vec<piece::Links>,
    store: piece::Store,
    /// (tests) LOSAT_X_SEEDPIECE's stage as a test asks for it: `None` as the switch says,
    /// `Some(0)` the strips' lists, `Some(k)` pieces of `k` seeds.
    #[cfg(test)]
    pub(super) x_pieces: Option<usize>,
    /// EXPERIMENT (LOSAT_X_DCLATEST): the owner's map of the latest inserts in a stage without
    /// partitions (`x_pair_seed_disc.rs` `seed_stage_latest`); carried from stage to stage.
    pub(super) latest: DiagLatest,
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): the free scratches of a
/// batch's partitioned stages (`x_bnunits::XUnits::folds`), the last given back taken first. A
/// stage holds one while it runs (`FoldScratch::take`), so a batch keeps as many as stages ran at
/// once, not one per thread that ran a stage (about 100 MB each on a chunk of 5 Mb).
#[derive(Default)]
pub(in super::super) struct PartPool(Mutex<Vec<PartScratch>>);

impl PartPool {
    /// The free scratches freed: the batch has no more stages.
    pub(in super::super) fn clear(&self) {
        let free = std::mem::take(&mut *lock(&self.0));
        drop(free);
    }
}

/// No NCBI counterpart (scheduling only): where a chunk's stage gets its `PartScratch`: from the
/// batch's free list `pool` if the batch has its registry (LOSAT_X_BNUNITS), else the subject
/// scratch's `own`, which stays empty with a pool.
pub(in super::super) struct FoldScratch<'a> {
    pub(in super::super) own: &'a mut PartScratch,
    pub(in super::super) pool: Option<&'a PartPool>,
}

impl<'a> FoldScratch<'a> {
    /// The scratch of a stage that runs (a chunk that goes to the reference scan takes none, and no
    /// lock), given back when the stage ends.
    pub(super) fn take(self) -> StageScratch<'a> {
        if let Some(pool) = self.pool {
            let free = lock(&pool.0).pop();
            *self.own = free.unwrap_or_default();
        }
        StageScratch(self)
    }
}

/// No NCBI counterpart (scheduling only): the scratch a stage holds (`FoldScratch::take`); its
/// drop gives the pool's back, without the partitions' long lists (`PartState::give_back`) and
/// without the pieces' seeds (`PartScratch::store`, whose pages the pieces of every stage add to: a
/// free scratch of a megablast `-db` search at 16 threads held 5 to 10 MB of them). A stage that
/// unwinds frees it: its partitions are gone and the owner's map may be half written.
pub(super) struct StageScratch<'a>(FoldScratch<'a>);

impl std::ops::Deref for StageScratch<'_> {
    type Target = PartScratch;

    fn deref(&self) -> &PartScratch {
        self.0.own
    }
}

impl std::ops::DerefMut for StageScratch<'_> {
    fn deref_mut(&mut self) -> &mut PartScratch {
        self.0.own
    }
}

impl Drop for StageScratch<'_> {
    fn drop(&mut self) {
        if let Some(pool) = self.0.pool {
            let mut scratch = std::mem::take(self.0.own);
            if !std::thread::panicking() {
                scratch.parts.iter_mut().for_each(PartState::give_back);
                scratch.store = piece::Store::default();
                lock(&pool.0).push(scratch);
            }
        }
    }
}

/// How a strips stage folds when the switch is on: the scratch and the partition count; with
/// `latest` (EXPERIMENT LOSAT_X_DCLATEST, how the stage's maps start: `latest::Start`) the
/// partitions fold into their maps of the latest inserts instead of copies of the table.
pub(super) struct FoldPart<'a> {
    pub(super) scratch: &'a mut PartScratch,
    /// The partitions of each NCBI batch searched (`partitions`).
    pub(super) parts: usize,
    /// EXPERIMENT (LOSAT_X_DCLATEST): the partitions fold into their maps, which start so.
    pub(super) latest: Option<super::latest::Start>,
    /// EXPERIMENT (LOSAT_X_BNUNITS): the offers of the subject's claimants and the
    /// tokens of the idle threads that help the stage (`Inputs::helpers`): one participant job for
    /// each (`run_participants`).
    pub(super) helpers: Option<&'a crate::utils::threading::XHelpers<'a>>,
}

/// What one partitioned stage did.
#[derive(Default)]
pub(super) struct PartStats {
    pub(super) counts: FoldCounts,
    /// the owner's time in ungapped extensions (in the partitions it folded): the strips paths
    /// take it off the stage's wall time for `[TIMING] scan_lookup`, which so stays a figure of
    /// the owner's wall time as without the switch
    pub(super) scan_pause_ns: u64,
    /// the time in folds summed over the participants (CPU time, not wall time)
    pub(super) fold_ns: u64,
    pub(super) owner_scan_ns: u64,
    pub(super) wait_ns: u64,
    pub(super) ungapped_ns: u64,
    pub(super) ungapped_calls: u64,
    pub(super) merge_ns: u64,
    /// helpers that left a stalled stage before its end
    pub(super) helpers_left: u64,
    /// LOSAT_X_PAIRPARHOME: the runs folded (locks of a partition that went through one strip
    /// or more, empty partitions of strips included), and the strips of partitions folded by a
    /// participant whose home the partition is not (a partition without a participant at home,
    /// the slowest partition, any partition once every strip was handed out; EXPERIMENT
    /// LOSAT_X_SEEDPIECE: the pieces of partitions so folded)
    pub(super) runs: u64,
    pub(super) away: u64,
    /// the partitions of strips of the stage (strips x partitions; EXPERIMENT LOSAT_X_SEEDPIECE:
    /// the pieces made, empty ones included, x partitions)
    pub(super) units: u64,
}

thread_local! {
    // No NCBI counterpart: whether this thread runs a participant of a partitioned stage.
    static IN_STAGE: Cell<bool> = const { Cell::new(false) };
}

/// No NCBI counterpart: marks this thread as a participant while it lives.
struct InStage(bool);

impl InStage {
    fn enter() -> Self {
        InStage(IN_STAGE.with(|flag| flag.replace(true)))
    }
}

impl Drop for InStage {
    fn drop(&mut self) {
        IN_STAGE.with(|flag| flag.set(self.0));
    }
}

/// No NCBI counterpart: marks the stage as failed if a participant unwinds, so that the owner
/// stops (and panics) and the helpers stop.
struct Failing<'a> {
    failed: &'a AtomicBool,
    done: bool,
}

impl Drop for Failing<'_> {
    fn drop(&mut self) {
        if !self.done {
            self.failed.store(true, Ordering::Release);
        }
    }
}

/// No NCBI counterpart (scheduling only): how long a helper that finds nothing to do waits for
/// the stage to make progress (a strip scanned or a partition's strip folded; with
/// LOSAT_X_PAIRPARHOME a strip handed out or a partition's strip folded) before it leaves. A helper waits while a partition that lags
/// holds back the window of strips; as long as the stage makes progress, the helper stays.
/// The stage stops making progress for this long in three cases:
/// - the work it needs runs below a waiting helper on that helper's own thread: a thread that
///   is not a participant stole a piece of a participant's nested parallel call and then,
///   while waiting inside it, a helper job (on a participant's own thread the guard `IN_STAGE`
///   makes the job return at once). Only the stall exit ends this wait, so the helper has to
///   leave;
/// - the OS deschedules the owner (or the participant that holds the lagging partition) on a
///   loaded machine;
/// - one long fold unit (a partition of a strip with much work) holds back the window.
///
/// In the last two cases the idle helpers leave for good, and the rest of the stage runs on
/// fewer threads. The output does not change (any participant can stop at any time and the
/// owner finishes the stage), but the stage is slower.
const HELPER_STALL: std::time::Duration = std::time::Duration::from_millis(10);

/// No NCBI counterpart (scheduling only): the turns without work in a row that a participant
/// spends spinning (`pause`) before it yields or sleeps; a helper watches the stage for a stall
/// (`Stall`) from the turn after them on.
const SPIN_TURNS: u32 = 64;

/// No NCBI counterpart (scheduling only): a helper's watch for a stalled stage, one form for the
/// three stages (`seed_stage_part`, `seed_stage_home`, `piece::seed_stage_pieces`). On every turn
/// without work after the `SPIN_TURNS` spinning ones (each such turn then yields or sleeps in
/// `pause`) the helper reads the stage's progress, and it leaves once the progress has not
/// changed for `HELPER_STALL` by the clock. It looks on every such turn, not on every 64th: a
/// turn that yields can take up to a scheduler quantum on a loaded machine (macOS's
/// `sched_yield`, libpthread's `swtch_pri` with 0, lowers the thread's priority for up to
/// `thread_depress_time`, one quantum of 10 ms: XNU osfmk/kern/syscall_subr.c `swtch_pri`,
/// osfmk/kern/sched_prim.c `sched_timeshare_timebase_init`), so 64 turns can take longer than
/// a stall, the next look finds the stage moving again, and a stall of many times
/// `HELPER_STALL` goes unseen. A look costs a clock read and the loads of the progress, beside
/// the yield or the 50 us sleep of its turn; turns with work do not look.
#[derive(Default)]
struct Stall(Option<(std::time::Instant, u64)>);

impl Stall {
    /// The participant did some work: the stage moves, so the watch starts again.
    #[inline]
    fn reset(&mut self) {
        self.0 = None;
    }

    /// After `idle` turns without work in a row: whether the stage, whose progress `progress`
    /// reads (only on the turns that look), has made no progress for `HELPER_STALL`.
    #[inline]
    fn leaves(&mut self, idle: u32, progress: impl FnOnce() -> u64) -> bool {
        if idle < SPIN_TURNS {
            return false;
        }
        let now = progress();
        match self.0 {
            Some((since, seen)) if seen == now => since.elapsed() >= HELPER_STALL,
            _ => {
                self.0 = Some((std::time::Instant::now(), now));
                false
            }
        }
    }
}

/// No NCBI counterpart: a participant's wait when it found nothing to do. It spins a little,
/// then yields; a native helper that keeps finding nothing sleeps 50 us between looks. On
/// wasm32 it only yields: `std::thread::sleep` panics under the browser's WASI shim.
#[inline]
fn pause(idle: u32, owner: bool) {
    if idle < SPIN_TURNS {
        std::hint::spin_loop();
        return;
    }
    #[cfg(not(target_arch = "wasm32"))]
    if !owner && idle >= 4096 {
        std::thread::sleep(std::time::Duration::from_micros(50));
        return;
    }
    let _ = owner;
    std::thread::yield_now();
}

fn lock<T>(m: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
/// The seed stage of `n` strips on `threads` threads (this one and up to `threads - 1` jobs of
/// an `in_place_scope`, one per helper: `run_participants`) with the fold cut into `parts`
/// partitions (module comment): `scan` makes the seeds of a strip, `fold` folds a partition's seeds
/// of one strip (`PartOut::strip` set) into the partition's state; the hits go to `hits` and the
/// table changes to the hash of their batch (`hashes`), both as the reference fold makes them.
#[allow(clippy::too_many_arguments)]
pub(super) fn seed_stage_part<const SEVERAL: bool, FS, FF>(
    n: usize,
    threads: usize,
    ahead: usize,
    hashes: StageHashes<'_>,
    query_batches: &TableBatches,
    hits: &mut Vec<UngappedHit>,
    fold_part: FoldPart<'_>,
    scan: &FS,
    fold: &FF,
    timed: bool,
) -> PartStats
where
    FS: Fn(usize, &mut Vec<Seed>) + Sync,
    FF: Fn(&mut PartState, &[Seed], &[u32]) + Sync,
{
    // EXPERIMENT (LOSAT_X_PAIRPARHOME): home partitions, folded run by run of ready strips.
    let home = home_on();
    if home {
        // every partitioned stage takes the switch's path
        crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARHOME", true);
    }
    seed_stage_in(
        home,
        n,
        threads,
        ahead,
        hashes,
        query_batches,
        hits,
        fold_part,
        scan,
        None::<&NoLists<SEVERAL>>,
        fold,
        timed,
    )
}

/// No NCBI counterpart (scheduling only): a stage without a scan into the partitions' lists.
type NoLists<const SEVERAL: bool = false> = fn(usize, &mut PartSink<'_, SEVERAL>);

/// No NCBI counterpart (scheduling only): EXPERIMENT (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS)
/// `seed_stage_part` of
/// a caller whose `fold` does not record the buckets it changes (`insert_t` without `TRACK`):
/// the merge writes back every bucket of each partition (`PartOut::all_dirty`; a bucket no fold
/// changed has the stage's chain, cells below the stage's occupancy, so writing it back changes
/// nothing). With LOSAT_X_PAIRPARHOME the strips are scanned by `scan_lists` into their
/// partitions' lists (`PartSink`) instead of by `scan` into one list that `produce` cuts.
/// EXPERIMENT (LOSAT_X_SEEDPIECE): with LOSAT_X_PAIRPARHOME the strips are scanned by
/// `scan_piece` in pieces of a fixed size (`piece::seed_stage_pieces`) instead.
#[allow(clippy::too_many_arguments)]
pub(super) fn seed_stage_part_lists<const SEVERAL: bool, FS, FL, FP, FF>(
    n: usize,
    threads: usize,
    ahead: usize,
    mut hashes: StageHashes<'_>,
    query_batches: &TableBatches,
    hits: &mut Vec<UngappedHit>,
    fold_part: FoldPart<'_>,
    scan: &FS,
    scan_lists: &FL,
    scan_piece: &FP,
    fold: &FF,
    timed: bool,
) -> PartStats
where
    FS: Fn(usize, &mut Vec<Seed>) + Sync,
    FL: Fn(usize, &mut PartSink<'_, SEVERAL>) + Sync,
    FP: Fn(usize, Option<Resume>, &mut PieceSink<'_, SEVERAL>) -> Option<Resume> + Sync,
    FF: Fn(&mut PartState, &[Seed], &[u32]) + Sync,
{
    let home = home_on();
    if home {
        crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARHOME", true);
    }
    #[cfg(test)]
    let pieces = match fold_part.scratch.x_pieces {
        None => piece::seeds(),
        Some(0) => None,
        k => k,
    };
    #[cfg(not(test))]
    let pieces = piece::seeds();
    if let (true, Some(piece_seeds)) = (home, pieces) {
        let FoldPart {
            scratch,
            parts,
            latest,
            helpers,
        } = fold_part;
        let parts = SeedParts::new(parts, &hashes, query_batches);
        rebuild(scratch, &mut hashes, &parts, true, latest);
        return piece::seed_stage_pieces(
            n,
            threads,
            ahead.max(1),
            hashes,
            hits,
            scratch,
            &parts,
            piece_seeds,
            scan_piece,
            fold,
            timed,
            helpers,
        );
    }
    seed_stage_in(
        home,
        n,
        threads,
        ahead,
        hashes,
        query_batches,
        hits,
        fold_part,
        scan,
        Some(scan_lists),
        fold,
        timed,
    )
}

/// No NCBI counterpart (scheduling only): `seed_stage_part` with the sharing of the folds given
/// (`home`: LOSAT_X_PAIRPARHOME, `seed_stage_home`; else any participant folds any partition it
/// can lock). EXPERIMENT (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): with `scan_lists`
/// (`seed_stage_part_lists`) the folds do not record their buckets, and the home stage scans
/// into the partitions' lists.
#[allow(clippy::too_many_arguments)]
fn seed_stage_in<const SEVERAL: bool, FS, FL, FF>(
    home: bool,
    n: usize,
    threads: usize,
    ahead: usize,
    mut hashes: StageHashes<'_>,
    query_batches: &TableBatches,
    hits: &mut Vec<UngappedHit>,
    fold_part: FoldPart<'_>,
    scan: &FS,
    scan_lists: Option<&FL>,
    fold: &FF,
    timed: bool,
) -> PartStats
where
    FS: Fn(usize, &mut Vec<Seed>) + Sync,
    FL: Fn(usize, &mut PartSink<'_, SEVERAL>) + Sync,
    FF: Fn(&mut PartState, &[Seed], &[u32]) + Sync,
{
    let FoldPart {
        scratch,
        parts,
        latest,
        helpers,
    } = fold_part;
    let seed_parts = SeedParts::new(parts, &hashes, query_batches);
    let ahead = ahead.max(1);
    rebuild(
        scratch,
        &mut hashes,
        &seed_parts,
        scan_lists.is_some(),
        latest,
    );
    if home {
        return seed_stage_home(
            n,
            threads,
            ahead,
            hashes,
            hits,
            scratch,
            &seed_parts,
            scan,
            scan_lists,
            fold,
            timed,
            helpers,
        );
    }
    let parts = seed_parts.count;

    let states: Vec<Mutex<OwnLines<PartState>>> = scratch
        .parts
        .drain(..)
        .map(|st| Mutex::new(OwnLines(st)))
        .collect();
    let spare = Mutex::new(std::mem::take(&mut scratch.spare));
    let raw_spare = Mutex::new(std::mem::take(&mut scratch.raw));
    let part_next: Vec<AtomicUsize> = (0..parts).map(|_| AtomicUsize::new(0)).collect();
    let slots: Vec<Mutex<Option<Arc<StripBuf>>>> = (0..n).map(|_| Mutex::new(None)).collect();
    let ready: Vec<AtomicBool> = (0..n).map(|_| AtomicBool::new(false)).collect();
    let done: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
    let cursor = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    // strips scanned plus partitions of strips folded, and the helpers that left a stalled stage
    let progress = AtomicUsize::new(0);
    let left = AtomicUsize::new(0);

    // A strip's seeds, cut by partition with a stable counting sort.
    let produce = |i: usize, raw: &mut Vec<Seed>, fill: &mut Vec<u32>| {
        raw.clear();
        scan(i, raw);
        let mut buf = lock(&spare).pop().unwrap_or_default();
        buf.split = false;
        let StripBuf {
            seeds, pos, offs, ..
        } = &mut buf;
        if SEVERAL {
            raw.retain(|seed| seed_parts.of::<SEVERAL>(seed).is_some());
        }
        let part_of = |seed: &Seed| {
            (seed_parts.of::<SEVERAL>(seed)).expect("a seed of a batch that is not searched")
        };
        offs.clear();
        offs.resize(parts + 1, 0);
        for seed in raw.iter() {
            offs[part_of(seed) + 1] += 1;
        }
        for p in 0..parts {
            offs[p + 1] += offs[p];
        }
        fill.clear();
        fill.extend_from_slice(&offs[..parts]);
        let zero = Seed {
            context: 0,
            q: 0,
            s: 0,
            s_range: 0,
        };
        seeds.clear();
        seeds.resize(raw.len(), zero);
        pos.clear();
        pos.resize(raw.len(), 0);
        for (k, seed) in raw.iter().enumerate() {
            let p = part_of(seed);
            let at = fill[p] as usize;
            fill[p] += 1;
            seeds[at] = *seed;
            pos[at] = k as u32;
        }
        *lock(&slots[i]) = Some(Arc::new(buf));
        ready[i].store(true, Ordering::Release);
    };

    // (the owner's time in scans, in waits and in the ungapped extensions of its folds)
    let participant = |me: usize, owner: bool, late: &dyn Fn(usize)| -> (u64, u64, u64) {
        // A helper job that this thread steals while it waits inside a participant (a nested
        // parallel call) does not join: it could wait for the partition that participant holds.
        if !owner && IN_STAGE.with(Cell::get) {
            return (0, 0, 0);
        }
        let _in_stage = InStage::enter();
        let mut failing = Failing {
            failed: &failed,
            done: false,
        };
        let mut raw = lock(&raw_spare).pop().unwrap_or_default();
        let mut fill: Vec<u32> = Vec::with_capacity(parts);
        let (mut scan_ns, mut wait_ns, mut pause_ns) = (0u64, 0u64, 0u64);
        let mut wait_start: Option<std::time::Instant> = None;
        let mut idle = 0u32;
        let mut stall = Stall::default();
        loop {
            if failed.load(Ordering::Acquire) {
                if owner {
                    panic!("LOSAT_X_PAIRPARFOLD: a participant of the partitioned fold failed");
                }
                failing.done = true;
                return (scan_ns, wait_ns, pause_ns);
            }
            let mut did = false;
            for k in 0..parts {
                let p = (me + k) % parts;
                let i = part_next[p].load(Ordering::Acquire);
                if i >= n || !ready[i].load(Ordering::Acquire) {
                    continue;
                }
                let Ok(mut guard) = states[p].try_lock() else {
                    continue;
                };
                let st = &mut guard.0;
                let i = st.next;
                if i >= n || !ready[i].load(Ordering::Acquire) {
                    continue;
                }
                let strip = lock(&slots[i]).clone().expect("a ready strip");
                let (a, b) = (strip.offs[p] as usize, strip.offs[p + 1] as usize);
                if a < b {
                    st.out.strip = i as u64;
                    let t0 = timed.then(std::time::Instant::now);
                    let pause0 = st.scan_pause_ns;
                    st.room_for_keys(b - a);
                    fold(st, &strip.seeds[a..b], &strip.pos[a..b]);
                    if let Some(t0) = t0 {
                        st.fold_ns += t0.elapsed().as_nanos() as u64;
                    }
                    if owner {
                        pause_ns += st.scan_pause_ns - pause0;
                    }
                }
                drop(strip);
                st.next = i + 1;
                part_next[p].store(i + 1, Ordering::Release);
                drop(guard);
                progress.fetch_add(1, Ordering::Relaxed);
                if done[i].fetch_add(1, Ordering::AcqRel) + 1 == parts {
                    if let Some(buf) = lock(&slots[i]).take() {
                        if let Ok(buf) = Arc::try_unwrap(buf) {
                            lock(&spare).push(buf);
                        }
                    }
                }
                did = true;
            }
            let min_next = part_next
                .iter()
                .map(|next| next.load(Ordering::Acquire))
                .min()
                .unwrap_or(n);
            if min_next >= n {
                failing.done = true;
                if let Some(t0) = wait_start {
                    wait_ns += t0.elapsed().as_nanos() as u64;
                }
                lock(&raw_spare).push(raw);
                return (scan_ns, wait_ns, pause_ns);
            }
            let c = cursor.load(Ordering::Relaxed);
            if c < n && c < min_next + ahead {
                let i = cursor.fetch_add(1, Ordering::Relaxed);
                if i < n {
                    let t0 = (timed && owner).then(std::time::Instant::now);
                    produce(i, &mut raw, &mut fill);
                    progress.fetch_add(1, Ordering::Relaxed);
                    if let Some(t0) = t0 {
                        scan_ns += t0.elapsed().as_nanos() as u64;
                    }
                    did = true;
                }
            }
            if did {
                idle = 0;
                stall.reset();
                late(n.saturating_sub(cursor.load(Ordering::Relaxed)));
                if let Some(t0) = wait_start.take() {
                    wait_ns += t0.elapsed().as_nanos() as u64;
                }
            } else {
                if timed && owner && wait_start.is_none() {
                    wait_start = Some(std::time::Instant::now());
                }
                idle = idle.saturating_add(1);
                // (the owner can finish the stage alone)
                if !owner && stall.leaves(idle, || progress.load(Ordering::Relaxed) as u64) {
                    left.fetch_add(1, Ordering::Relaxed);
                    failing.done = true;
                    lock(&raw_spare).push(raw);
                    return (scan_ns, wait_ns, pause_ns);
                }
                pause(idle, owner);
            }
        }
    };

    let (owner_scan_ns, wait_ns, owner_pause_ns) =
        run_participants(n, threads, helpers, &participant);

    let mut states: Vec<PartState> = states
        .into_iter()
        .map(|m| m.into_inner().unwrap_or_else(PoisonError::into_inner).0)
        .collect();
    let t_merge = timed.then(std::time::Instant::now);
    let mut stats = PartStats {
        scan_pause_ns: owner_pause_ns,
        owner_scan_ns,
        wait_ns,
        helpers_left: left.into_inner() as u64,
        ..PartStats::default()
    };
    for st in &states {
        stats.counts.seeds += st.counts.seeds;
        stats.counts.skipped += st.counts.skipped;
        stats.fold_ns += st.fold_ns;
        stats.ungapped_ns += st.out.ungapped_ns;
        stats.ungapped_calls += st.out.ungapped_calls;
    }
    merge(
        hashes,
        hits,
        &mut states,
        n,
        &mut scratch.order,
        &mut scratch.apps,
    );
    if let Some(t0) = t_merge {
        stats.merge_ns = t0.elapsed().as_nanos() as u64;
    }
    // (the allocations only: the next stage's `rebuild` sets every partition's contents)
    scratch.parts = states;
    scratch.spare = spare.into_inner().unwrap_or_else(PoisonError::into_inner);
    scratch.raw = raw_spare
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    stats
}

/// No NCBI counterpart (scheduling only, LOSAT_X_PAIRPARHOME): marks the home partitions of a
/// participant (`p % threads == me`) as having their participant in the stage while it lives,
/// so that a helper that leaves a stalled stage (or unwinds) hands them to every participant.
/// (The flags change twice per participant and stage, so they share lines; the partitions'
/// next strips, which change with every strip folded, have lines of their own.)
struct AtHome<'a> {
    homes: &'a [AtomicBool],
    me: usize,
    threads: usize,
}

impl<'a> AtHome<'a> {
    fn enter(homes: &'a [AtomicBool], me: usize, threads: usize) -> Self {
        for home in homes.iter().skip(me).step_by(threads) {
            home.store(true, Ordering::Relaxed);
        }
        AtHome { homes, me, threads }
    }
}

impl Drop for AtHome<'_> {
    fn drop(&mut self) {
        for home in self.homes.iter().skip(self.me).step_by(self.threads) {
            home.store(false, Ordering::Relaxed);
        }
    }
}

fn read<T>(m: &RwLock<T>) -> std::sync::RwLockReadGuard<'_, T> {
    m.read().unwrap_or_else(PoisonError::into_inner)
}

fn write<T>(m: &RwLock<T>) -> std::sync::RwLockWriteGuard<'_, T> {
    m.write().unwrap_or_else(PoisonError::into_inner)
}

/// No NCBI counterpart (scheduling only, LOSAT_X_PAIRPARHOME): why a participant folds a
/// partition, which says how far its run goes (`seed_stage_home`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Run {
    /// its home: every ready strip
    Home,
    /// a partition without a participant at home in the stage: until its participant comes
    Orphan,
    /// the slowest partition, by a participant with nothing else to do: one strip
    Slowest,
    /// any partition once every strip is handed out: every ready strip
    Tail,
}

/// No NCBI counterpart (scheduling only, LOSAT_X_PAIRPARHOME): the stage of `seed_stage_part`
/// after `rebuild`, with the folds shared by home partitions. Partition p is the home of
/// participant `p % threads`, which folds p's strips as they become ready, every ready strip
/// from p's next one on in one lock (a run); it scans a strip within the window between runs.
/// Another participant folds p only (`Run`) while p has no participant at home in the stage
/// (its helper job has not started, started on a participant's thread and returned, or left a
/// stalled stage), until that participant comes; one strip when p is the slowest partition
/// and the participant has nothing else to do (the window is closed); and every ready strip
/// when the participant has nothing else to do once every strip is handed out. Partition p keeps its strips' order and one folder at a time
/// (its lock) as in the stage without the switch, so the output is the same (module comment);
/// only who folds which run changes. A strip's buffer is given back once every partition has
/// folded it (the slowest partition's next strip is past it; `freed`), without a count per
/// strip; the strips are read under a read lock instead of a shared pointer per fold unit; the
/// helpers' stall test sums the cursor and the partitions' next strips instead of a shared
/// count per fold unit; and each partition's next strip and state are on lines of their own.
/// The owner alone can still scan every strip and fold every partition. EXPERIMENT
/// (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): with `scan_lists` a strip is scanned into its
/// partitions' lists (`PartSink`) instead of by `scan` into one list cut by partition (the same
/// seeds of each partition in the same order, with the same positions).
#[allow(clippy::too_many_arguments)]
fn seed_stage_home<const SEVERAL: bool, FS, FL, FF>(
    n: usize,
    threads: usize,
    ahead: usize,
    hashes: StageHashes<'_>,
    hits: &mut Vec<UngappedHit>,
    scratch: &mut PartScratch,
    seed_parts: &SeedParts,
    scan: &FS,
    scan_lists: Option<&FL>,
    fold: &FF,
    timed: bool,
    helpers: Option<&crate::utils::threading::XHelpers<'_>>,
) -> PartStats
where
    FS: Fn(usize, &mut Vec<Seed>) + Sync,
    FL: Fn(usize, &mut PartSink<'_, SEVERAL>) + Sync,
    FF: Fn(&mut PartState, &[Seed], &[u32]) + Sync,
{
    let threads = threads.max(1);
    let parts = seed_parts.count;
    let states: Vec<Mutex<OwnLines<PartState>>> = scratch
        .parts
        .drain(..)
        .map(|st| Mutex::new(OwnLines(st)))
        .collect();
    let spare = Mutex::new(std::mem::take(&mut scratch.spare));
    let raw_spare = Mutex::new(std::mem::take(&mut scratch.raw));
    // per partition: the next strip it folds (set under its lock by the participant that folded
    // the strip before) and whether a participant whose home it is takes part in the stage
    let lanes: Vec<OwnLines<AtomicUsize>> =
        (0..parts).map(|_| OwnLines(AtomicUsize::new(0))).collect();
    let homes: Vec<AtomicBool> = (0..parts).map(|_| AtomicBool::new(false)).collect();
    let slots: Vec<RwLock<Option<StripBuf>>> = (0..n).map(|_| RwLock::new(None)).collect();
    let ready: Vec<AtomicBool> = (0..n).map(|_| AtomicBool::new(false)).collect();
    let cursor = AtomicUsize::new(0);
    // the strips below it have been given back (every partition folded them)
    let freed = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let left = AtomicUsize::new(0);
    let runs = AtomicU64::new(0);
    let away = AtomicU64::new(0);

    // The slowest partition's next strip (every partition has folded the strips below it); the
    // strips below it go back to the spare buffers, by the participant that moves `freed`.
    let slowest = || -> usize {
        let min_next = lanes
            .iter()
            .map(|lane| lane.0.load(Ordering::Acquire))
            .min()
            .unwrap_or(n);
        // (a load first: idle participants call this in every turn, and a write would take the
        // line from all of them; `freed` moves only under the spare lock, and the buffers move
        // into the spare list under it, so that a producer that waits for the lock finds them;
        // lock order: the spare list, then a slot)
        if freed.load(Ordering::Relaxed) < min_next {
            let mut spare = lock(&spare);
            let f = freed.load(Ordering::Relaxed);
            if f < min_next {
                freed.store(min_next, Ordering::Relaxed);
                for slot in &slots[f..min_next] {
                    if let Some(buf) = write(slot).take() {
                        spare.push(buf);
                    }
                }
            }
        }
        min_next
    };

    // A strip's seeds, cut by partition with a stable counting sort (or scanned into the
    // partitions' lists).
    let produce = |i: usize, raw: &mut Vec<Seed>, fill: &mut Vec<u32>| {
        if scan_lists.is_none() {
            raw.clear();
            scan(i, raw);
        }
        // (no spare buffer: first the strips every partition has passed, which wait for the
        // next participant that reads the slowest partition)
        let mut buf = lock(&spare).pop();
        if buf.is_none() {
            slowest();
            buf = lock(&spare).pop();
        }
        let mut buf = buf.unwrap_or_default();
        if let Some(scan_lists) = scan_lists {
            buf.lists.resize_with(parts, PartSeeds::default);
            for list in &mut buf.lists {
                list.seeds.clear();
                list.pos.clear();
            }
            scan_lists(
                i,
                &mut PartSink {
                    parts: seed_parts,
                    lists: &mut buf.lists,
                    k: 0,
                },
            );
            buf.split = true;
            *write(&slots[i]) = Some(buf);
            ready[i].store(true, Ordering::Release);
            return;
        }
        buf.split = false;
        let StripBuf {
            seeds, pos, offs, ..
        } = &mut buf;
        if SEVERAL {
            raw.retain(|seed| seed_parts.of::<SEVERAL>(seed).is_some());
        }
        let part_of = |seed: &Seed| {
            (seed_parts.of::<SEVERAL>(seed)).expect("a seed of a batch that is not searched")
        };
        offs.clear();
        offs.resize(parts + 1, 0);
        for seed in raw.iter() {
            offs[part_of(seed) + 1] += 1;
        }
        for p in 0..parts {
            offs[p + 1] += offs[p];
        }
        fill.clear();
        fill.extend_from_slice(&offs[..parts]);
        let zero = Seed {
            context: 0,
            q: 0,
            s: 0,
            s_range: 0,
        };
        seeds.clear();
        seeds.resize(raw.len(), zero);
        pos.clear();
        pos.resize(raw.len(), 0);
        for (k, seed) in raw.iter().enumerate() {
            let p = part_of(seed);
            let at = fill[p] as usize;
            fill[p] += 1;
            seeds[at] = *seed;
            pos[at] = k as u32;
        }
        *write(&slots[i]) = Some(buf);
        ready[i].store(true, Ordering::Release);
    };

    // (the owner's time in scans, in waits and in the ungapped extensions of its folds)
    let participant = |me: usize, owner: bool, late: &dyn Fn(usize)| -> (u64, u64, u64) {
        // A helper job that this thread steals while it waits inside a participant (a nested
        // parallel call) does not join: it could wait for the partition that participant holds.
        if !owner && IN_STAGE.with(Cell::get) {
            return (0, 0, 0);
        }
        let _in_stage = InStage::enter();
        let mut failing = Failing {
            failed: &failed,
            done: false,
        };
        let _at_home = AtHome::enter(&homes, me, threads);
        let mut raw = lock(&raw_spare).pop().unwrap_or_default();
        let mut fill: Vec<u32> = Vec::with_capacity(parts);
        let (mut scan_ns, mut wait_ns, mut pause_ns) = (0u64, 0u64, 0u64);
        let (mut my_runs, mut my_away) = (0u64, 0u64);
        let mut wait_start: Option<std::time::Instant> = None;
        let mut idle = 0u32;
        let mut stall = Stall::default();
        // the slowest partition's next strip as this participant last read it (it only grows)
        let mut seen = 0usize;

        // Folds partition p's ready strips from its next one on, in order, if it can lock p, and
        // returns how many: every ready strip (`Run::Home`, `Run::Tail`), while p has no
        // participant at home (`Run::Orphan`), or one strip (`Run::Slowest`: the window opens and
        // p stays with its home).
        let mut run = |p: usize, kind: Run, pause_ns: &mut u64| -> u64 {
            let lane = &lanes[p].0;
            let i = lane.load(Ordering::Acquire);
            if i >= n || !ready[i].load(Ordering::Acquire) {
                return 0;
            }
            let Ok(mut guard) = states[p].try_lock() else {
                return 0;
            };
            let st = &mut guard.0;
            let mut i = st.next;
            let mut folded = 0u64;
            while i < n && ready[i].load(Ordering::Acquire) {
                let slot = read(&slots[i]);
                let strip = slot.as_ref().expect("a ready strip");
                let (seeds, pos) = strip.part(p);
                if !seeds.is_empty() {
                    st.out.strip = i as u64;
                    let t0 = timed.then(std::time::Instant::now);
                    let pause0 = st.scan_pause_ns;
                    st.room_for_keys(seeds.len());
                    fold(st, seeds, pos);
                    if let Some(t0) = t0 {
                        st.fold_ns += t0.elapsed().as_nanos() as u64;
                    }
                    if owner {
                        *pause_ns += st.scan_pause_ns - pause0;
                    }
                }
                drop(slot);
                i += 1;
                st.next = i;
                lane.store(i, Ordering::Release);
                folded += 1;
                match kind {
                    Run::Home | Run::Tail => {}
                    Run::Orphan if !homes[p].load(Ordering::Relaxed) => {}
                    Run::Orphan | Run::Slowest => break,
                }
            }
            if folded > 0 {
                my_runs += 1;
                if kind != Run::Home {
                    my_away += folded;
                }
            }
            folded
        };

        loop {
            if failed.load(Ordering::Acquire) {
                if owner {
                    panic!("LOSAT_X_PAIRPARFOLD: a participant of the partitioned fold failed");
                }
                failing.done = true;
                break;
            }
            let mut did = false;
            // its home partitions, and those without a participant at home in the stage
            for k in 0..parts {
                let p = (me + k) % parts;
                let kind = if p % threads == me {
                    Run::Home
                } else if !homes[p].load(Ordering::Relaxed) {
                    Run::Orphan
                } else {
                    continue;
                };
                did |= run(p, kind, &mut pause_ns) > 0;
            }
            let c = cursor.load(Ordering::Relaxed);
            if c >= n || c >= seen + ahead || !did {
                seen = slowest();
                if seen >= n {
                    failing.done = true;
                    break;
                }
            }
            if c < n && c < seen + ahead {
                let i = cursor.fetch_add(1, Ordering::Relaxed);
                if i < n {
                    let t0 = (timed && owner).then(std::time::Instant::now);
                    produce(i, &mut raw, &mut fill);
                    if let Some(t0) = t0 {
                        scan_ns += t0.elapsed().as_nanos() as u64;
                    }
                    did = true;
                }
            }
            if !did {
                // nothing of its own: a strip of the slowest partition, or once every strip is
                // handed out every ready strip of any partition
                let tail = cursor.load(Ordering::Relaxed) >= n;
                for k in 0..parts {
                    let p = (me + k) % parts;
                    if p % threads == me {
                        continue;
                    }
                    let kind = if tail { Run::Tail } else { Run::Slowest };
                    if (tail || lanes[p].0.load(Ordering::Acquire) == seen)
                        && run(p, kind, &mut pause_ns) > 0
                    {
                        did = true;
                        break;
                    }
                }
            }
            if did {
                idle = 0;
                stall.reset();
                late(n.saturating_sub(cursor.load(Ordering::Relaxed)));
                if let Some(t0) = wait_start.take() {
                    wait_ns += t0.elapsed().as_nanos() as u64;
                }
            } else {
                if timed && owner && wait_start.is_none() {
                    wait_start = Some(std::time::Instant::now());
                }
                idle = idle.saturating_add(1);
                // (the owner can finish the stage alone; the stage's progress: strips handed out
                // plus strips folded by each partition)
                if !owner
                    && stall.leaves(idle, || {
                        (cursor.load(Ordering::Relaxed)
                            + lanes
                                .iter()
                                .map(|lane| lane.0.load(Ordering::Relaxed))
                                .sum::<usize>()) as u64
                    })
                {
                    left.fetch_add(1, Ordering::Relaxed);
                    failing.done = true;
                    break;
                }
                pause(idle, owner);
            }
        }
        if let Some(t0) = wait_start {
            wait_ns += t0.elapsed().as_nanos() as u64;
        }
        runs.fetch_add(my_runs, Ordering::Relaxed);
        away.fetch_add(my_away, Ordering::Relaxed);
        lock(&raw_spare).push(raw);
        (scan_ns, wait_ns, pause_ns)
    };

    let (owner_scan_ns, wait_ns, owner_pause_ns) =
        run_participants(n, threads, helpers, &participant);

    let mut states: Vec<PartState> = states
        .into_iter()
        .map(|m| m.into_inner().unwrap_or_else(PoisonError::into_inner).0)
        .collect();
    let t_merge = timed.then(std::time::Instant::now);
    let mut stats = PartStats {
        scan_pause_ns: owner_pause_ns,
        owner_scan_ns,
        wait_ns,
        helpers_left: left.into_inner() as u64,
        runs: runs.into_inner(),
        away: away.into_inner(),
        units: (n * parts) as u64,
        ..PartStats::default()
    };
    for st in &states {
        stats.counts.seeds += st.counts.seeds;
        stats.counts.skipped += st.counts.skipped;
        stats.fold_ns += st.fold_ns;
        stats.ungapped_ns += st.out.ungapped_ns;
        stats.ungapped_calls += st.out.ungapped_calls;
    }
    merge(
        hashes,
        hits,
        &mut states,
        n,
        &mut scratch.order,
        &mut scratch.apps,
    );
    if let Some(t0) = t_merge {
        stats.merge_ns = t0.elapsed().as_nanos() as u64;
    }
    // (the allocations only: the next stage's `rebuild` sets every partition's contents; the
    // participant that saw every partition past the last strip gave every strip back)
    debug_assert!(slots.iter().all(|slot| read(slot).is_none()));
    scratch.parts = states;
    scratch.spare = spare.into_inner().unwrap_or_else(PoisonError::into_inner);
    scratch.raw = raw_spare
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    stats
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): the seats of a stage that runs
/// with `helpers` on a pool of `threads` threads. Participant `h` is the home of the partitions
/// `p % threads == h` (`AtHome`), so a late one takes the next seat never used. The one form of
/// the late helpers, for the partitioned stages (`run_participants`) and the owner's fold
/// (`run_strips`, whose helpers have no seat of their own but are counted the same).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) struct Late<'s, 'h, P> {
    threads: usize,
    helpers: &'s crate::utils::threading::XHelpers<'h>,
    /// what participant `h` runs, with its call after each unit (`join`; the strips not handed out)
    participant: &'s P,
    /// the seats used (the owner's is 0); it grows under `seating`
    seats: AtomicUsize,
    seating: Mutex<()>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<'s, 'h, P: Fn(usize, &dyn Fn(usize)) + Sync> Late<'s, 'h, P> {
    pub(super) fn new(
        threads: usize,
        helpers: &'s crate::utils::threading::XHelpers<'h>,
        participant: &'s P,
    ) -> Self {
        Late {
            threads,
            helpers,
            participant,
            seats: AtomicUsize::new(1),
            seating: Mutex::new(()),
        }
    }

    /// The jobs of a stage of `n` strips at its start: one per helper held, at most one per strip
    /// but the owner's and one per seat.
    pub(super) fn start<'scope>(&'scope self, scope: &rayon::Scope<'scope>, n: usize) {
        let jobs = self.helpers.keep(self.threads.min(n).saturating_sub(1));
        self.seats.store(jobs + 1, Ordering::Relaxed);
        for h in 1..=jobs {
            self.spawn(scope, h);
        }
        if jobs + 1 >= self.threads {
            // (after the jobs, as in `join`)
            self.helpers.close();
        }
        // the threads asleep in `x_flow_wait` run these jobs
        if jobs > 0 {
            crate::utils::threading::x_flow_wake();
        }
    }

    fn spawn<'scope>(&'scope self, scope: &rayon::Scope<'scope>, h: usize) {
        scope.spawn(move |scope| {
            // the job takes up its helper (one that lands on a participant's own thread returns
            // at once, `IN_STAGE`)
            let _x_helping = self.helpers.take_up();
            (self.participant)(h, &|left| self.join(scope, left));
        });
    }

    /// After a participant's unit, with `left` strips not handed out: a job for each helper that
    /// came since, at most `left` and while a seat is free; with none left the chunk takes no more
    /// threads. (While another participant seats one, this one goes on.)
    pub(super) fn join<'scope>(&'scope self, scope: &rayon::Scope<'scope>, left: usize) {
        if left == 0 {
            self.helpers.close();
            return;
        }
        if self.seats.load(Ordering::Relaxed) >= self.threads {
            return;
        }
        let Ok(_seating) = self.seating.try_lock() else {
            return;
        };
        let mut joined = 0usize;
        while joined < left {
            let h = self.seats.load(Ordering::Relaxed);
            if h >= self.threads || !self.helpers.late() {
                break;
            }
            self.seats.store(h + 1, Ordering::Relaxed);
            self.spawn(scope, h);
            if h + 1 >= self.threads {
                // (the last seat: no claimant offers itself in vain. After the job, so that a
                // claimant that sees the chunk closed finds the job its offer was taken for)
                self.helpers.close();
            }
            joined += 1;
        }
        if joined > 0 {
            crate::utils::threading::x_flow_wake();
        }
    }
}

/// No NCBI counterpart (scheduling only): `participant(0, true, ..)` on this thread (the owner)
/// and `participant(h, false, ..)` for `h` in `1..threads` as jobs of an `in_place_scope` of its
/// pool; outside a pool, only the owner. Returns the owner's result. EXPERIMENT
/// (LOSAT_X_BNUNITS): with `helpers` the jobs of a stage of `n` strips are those of its helpers at
/// its start (`XHelpers::keep`) and those that come while it has strips to hand out (`Late`), and
/// each counts its thread helping; a participant calls its third argument with the strips not
/// handed out after each turn in which it did something (without `helpers` that call does
/// nothing). The owner alone can do the whole stage (module comment), so a participant that never
/// comes only leaves its home partitions to the others.
fn run_participants(
    n: usize,
    threads: usize,
    helpers: Option<&crate::utils::threading::XHelpers<'_>>,
    participant: &(impl Fn(usize, bool, &dyn Fn(usize)) -> (u64, u64, u64) + Sync),
) -> (u64, u64, u64) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if threads > 1 && rayon::current_thread_index().is_some() {
        if let Some(helpers) = helpers {
            let helper = |h: usize, late: &dyn Fn(usize)| {
                participant(h, false, late);
            };
            let late = Late::new(threads, helpers, &helper);
            let late = &late;
            return rayon::in_place_scope(|scope| {
                late.start(scope, n);
                participant(0, true, &|left| late.join(scope, left))
            });
        }
        return rayon::in_place_scope(|scope| {
            for h in 1..threads {
                scope.spawn(move |_| {
                    participant(h, false, &|_| {});
                });
            }
            participant(0, true, &|_| {})
        });
    }
    let _ = (n, threads, helpers);
    participant(0, true, &|_| {})
}

/// No NCBI counterpart: every partition's table made a copy of its batch's hash, and its
/// per-stage fields reset (at the start of every stage; only the allocations are reused).
/// On a one-hit table searched without the one-thread history the copies have its state too
/// (`DiagHashTable::x_begin_part`).
/// EXPERIMENT (LOSAT_X_DCLATEST): with `latest` the partitions fold into their maps instead, which
/// start the stage (`DiagLatest::begin`; from a later point of the chunk with the live cells of
/// their buckets, `take_over_live`), and the tables are not copied.
fn rebuild(
    scratch: &mut PartScratch,
    hashes: &mut StageHashes<'_>,
    seed_parts: &SeedParts,
    all_dirty: bool,
    latest: Option<super::latest::Start>,
) {
    scratch.parts.truncate(seed_parts.count);
    while scratch.parts.len() < seed_parts.count {
        scratch.parts.push(PartState::new());
    }
    let of_hashes = scratch.parts.chunks_exact_mut(seed_parts.per_batch);
    for (batch, states) in hashes.searched().zip(of_hashes) {
        rebuild_batch(states, batch, hashes.table(batch), all_dirty, latest);
    }
}

/// `rebuild` for the partitions `states` of NCBI batch `batch`, whose hash is `hash`.
fn rebuild_batch(
    states: &mut [PartState],
    batch: usize,
    hash: &DiagHashTable,
    all_dirty: bool,
    latest: Option<super::latest::Start>,
) {
    for st in &mut *states {
        st.reset();
        st.batch = batch;
        st.out.all_dirty = all_dirty;
        st.out.latest = latest.is_some();
        if let Some(start) = latest {
            st.latest.begin(start.bound0);
            continue;
        }
        let t = &mut st.hash;
        t.num_buckets = hash.num_buckets;
        t.occupancy = hash.occupancy;
        t.backbone.clone_from(&hash.backbone);
        t.chain.clear();
        t.chain
            .extend_from_slice(&hash.chain[..hash.occupancy as usize]);
        t.chain
            .resize(hash.capacity as usize, DiagHashCell::default());
        t.capacity = hash.capacity;
        t.offset = hash.offset;
        t.window = hash.window;
        t.max_level.clone_from(&hash.max_level);
        t.x_last.clone_from(&hash.x_last);
        t.x_begin_part(hash);
        #[cfg(debug_assertions)]
        {
            t.x_last_fresh = hash.x_last_fresh;
        }
    }
    if let Some(start) = latest {
        let parts = states.len();
        super::latest::take_over_live(hash, start, |bucket, cell, s0| {
            states[bucket % parts]
                .latest
                .take_over(cell, s0, start.bound0);
        });
    }
}

/// No NCBI counterpart (scheduling only, LOSAT_X_PAIRPARMERGE): the stage's hits appended to
/// `hits` in the order of their keys, as `merge`'s sort puts them, without that sort: the keys
/// of a partition ascend (it folds the strips in order, and a strip's seeds of the partition in
/// their scan order, the counting sort of `produce` being stable; one hit per seed at most), and
/// a key is (strip, position in the strip's scan order), so the hits of strip i are one run per
/// partition, after those of the strips before i. Strip by strip, the runs are gathered (in
/// `runs`) and the few hits sorted (`hits_of_strips`). On a pool of two threads or more, the
/// strips of a stage of two strips or more are cut into ranges that the pool orders side by side,
/// each range writing the slice of the output after the hits of the ranges before it; otherwise
/// this thread goes through the strips. Every stage takes this path, whatever its number of hits:
/// the stages of a search are either large (the blastn and blastn-short folds, tens to hundreds
/// of thousands of hits, where the ranges on the pool take a third to a fifth of the sort's time)
/// or small (the two-hit fold of dc-megablast and megablast's, at most a few thousand hits,
/// where the pool's start costs tens of microseconds per stage, a ten-thousandth of the search).
/// The partitions' lists are read once, from their start to their end in each range, and their pages
/// go back as they are read (`PartHits`): the partitions' lists are empty after it.
/// Returns `false`, having changed nothing, where the switch is off (`merge` sorts the hits then).
fn hits_by_strips(
    hits: &mut Vec<UngappedHit>,
    states: &mut [PartState],
    strips: usize,
    runs: &mut Vec<(u64, u32, u32)>,
) -> bool {
    if !merge_on() {
        return false;
    }
    // every stage takes the switch's path (once per stage)
    crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARMERGE", true);
    let lists: Vec<PartHits> = states
        .iter_mut()
        .map(|st| {
            PartHits::of(
                std::mem::take(&mut st.hits),
                std::mem::take(&mut st.out.hit_keys),
            )
        })
        .collect();
    hits_of_lists(hits, &lists, strips, runs);
    // (their room for the next stage)
    for (st, list) in states.iter_mut().zip(lists) {
        (st.hits, st.out.hit_keys) = (list.hits, list.keys);
    }
    true
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): `hits_by_strips` for the partitions' lists `lists`,
/// on the pool or on this thread.
fn hits_of_lists(
    hits: &mut Vec<UngappedHit>,
    lists: &[PartHits],
    strips: usize,
    runs: &mut Vec<(u64, u32, u32)>,
) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        // (the pool's size only on a pool: off one, `current_num_threads` would start rayon's
        // global pool)
        let threads = if rayon::current_thread_index().is_some() {
            rayon::current_num_threads()
        } else {
            1
        };
        if threads >= 2 && strips >= 2 {
            let total: usize = lists.iter().map(|list| list.n).sum();
            let ranges = (threads * MERGE_RANGES_PER_THREAD).max(total / MERGE_BACK);
            hits_by_strips_on_pool(hits, lists, strips, ranges);
            return;
        }
    }
    hits_by_strips_here(hits, lists, strips, runs);
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the hits of a partition that the merge has read when
/// it gives their pages back (128 KiB of hits, 32 KiB of keys; the rest at its end), and the hits of
/// a range of the merge on the pool in a stage of many hits, about (at least a strip): the ranges
/// are taken in order, so the hits held twice are those of the ranges in work, one per thread, those
/// of the ranges that ended after one still in work, and at most a sixteenth of the stage's
/// (`RangesRead::STEPS`).
const MERGE_BACK: usize = 4096;

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the hits of one partition of a stage and their keys
/// while the merge reads them, each once: both `Vec`s are empty, their `n` elements still in place
/// behind that length, so that the pages of those read can go back (`give_back`). The merge writes as
/// many bytes of hits as it reads: with the lists held to its end a chunk of a million hits held them
/// twice (pyani's fragments of a genome against another at 2 to 8 threads: 35 to 42 MiB of 104 to 117).
struct PartHits {
    hits: Vec<UngappedHit>,
    keys: Vec<u64>,
    n: usize,
}

impl PartHits {
    fn of(mut hits: Vec<UngappedHit>, mut keys: Vec<u64>) -> Self {
        assert_eq!(hits.len(), keys.len(), "one key per hit");
        let n = hits.len();
        hits.clear();
        keys.clear();
        PartHits { hits, keys, n }
    }

    /// The keys, before any of them is given back.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn all_keys(&self) -> &[u64] {
        // SAFETY: `of` had `n` elements in the list, which nothing has pushed to since.
        unsafe { std::slice::from_raw_parts(self.keys.as_ptr(), self.n) }
    }

    /// The key of hit `j`, not given back yet.
    #[inline(always)]
    fn key(&self, j: usize) -> u64 {
        assert!(j < self.n);
        // SAFETY: `j` is below the `n` elements `of` had in the list, which nothing has pushed to
        // since; a page given back reads as zeros, a value of the type.
        unsafe { self.keys.as_ptr().add(j).read() }
    }

    /// Hit `j`, not given back yet.
    #[inline(always)]
    fn hit(&self, j: usize) -> UngappedHit {
        assert!(j < self.n);
        // SAFETY: as `key`; an `UngappedHit` is integers only.
        unsafe { self.hits.as_ptr().add(j).read() }
    }

    /// Gives back the pages that lie whole inside hits `read` and their keys, which are not read
    /// again, where the lists are mapped (LOSAT_X_BNMAPPED). The caller has read the hits from
    /// `first` on, up to `read.start` in other calls (or other threads have): the page that those
    /// ended in goes back with this one.
    fn give_back(&self, first: usize, read: std::ops::Range<usize>) {
        /// The largest page of the systems LOSAT runs on.
        const PAGE: usize = 1 << 16;
        fn pages<T>(list: &Vec<T>, first: usize, read: std::ops::Range<usize>) {
            if crate::utils::x_mapped::x_is_mapped(list.capacity() * size_of::<T>()) {
                let from = read.start.saturating_sub(PAGE / size_of::<T>()).max(first);
                let base = list.as_ptr().wrapping_add(from).cast();
                crate::utils::x_mapped::x_return_pages(base, (read.end - from) * size_of::<T>());
            }
        }
        if super::super::x_bn_mapped() {
            pages(&self.hits, first, read.clone());
            pages(&self.keys, first, read);
        }
    }
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): `hits_by_strips` on this thread, the strips in
/// order from each partition's first hit.
fn hits_by_strips_here(
    hits: &mut Vec<UngappedHit>,
    lists: &[PartHits],
    strips: usize,
    runs: &mut Vec<(u64, u32, u32)>,
) {
    let mut cur = vec![0usize; lists.len()];
    let ends: Vec<usize> = lists.iter().map(|list| list.n).collect();
    super::super::x_reserve_ungapped(hits, ends.iter().sum(), super::super::x_bn_mapped());
    hits_of_strips(lists, 0..strips, &mut cur, &ends, runs, |hit| {
        hits.push(hit)
    });
    // (the pages that `hits_of_strips` has not given back)
    for (list, &end) in lists.iter().zip(&ends) {
        list.give_back(0, 0..end);
    }
    // every key is of one of the stage's strips
    assert!(cur == ends);
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): `hits_by_strips` on the current pool with the
/// strips cut into about `ranges` ranges (`range_bounds`). A range starts
/// each partition's cursor at its first key of the range's first strip (binary search) and
/// writes its hits into its own slice of the spare capacity of `hits`. A job per thread takes the
/// ranges in order, and the pages of the partitions' lists go back when every range before a point
/// has ended (`RangesRead`): a range's hits of one partition are often less than a page, which only
/// the ranges on both sides of it can give back together.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn hits_by_strips_on_pool(
    hits: &mut Vec<UngappedHit>,
    lists: &[PartHits],
    strips: usize,
    ranges: usize,
) {
    // per range boundary, each partition's first hit at or after it, and the hits before it
    let (bounds, starts) = range_bounds(lists, strips, ranges);
    let ranges = bounds.len() - 1;
    let before: Vec<usize> = starts.iter().map(|c| c.iter().sum()).collect();
    let total = before[ranges];
    // every key is of one of the stage's strips
    assert_eq!(total, lists.iter().map(|list| list.n).sum::<usize>());
    let len0 = hits.len();
    super::super::x_reserve_ungapped(hits, total, super::super::x_bn_mapped());
    let mut rest = &mut hits.spare_capacity_mut()[..total];
    let mut slices = Vec::with_capacity(ranges);
    for r in 0..ranges {
        let (slice, tail) = rest.split_at_mut(before[r + 1] - before[r]);
        slices.push(slice);
        rest = tail;
    }
    let jobs = rayon::current_num_threads().min(ranges);
    let (todo, read) = (
        Mutex::new(slices.into_iter().enumerate()),
        Mutex::new(RangesRead::new(ranges)),
    );
    rayon::scope(|scope| {
        for _ in 0..jobs {
            scope.spawn(|_| {
                let mut runs = Vec::new();
                loop {
                    let next = lock(&todo).next();
                    let Some((r, slice)) = next else { break };
                    let mut cur = starts[r].clone();
                    let mut k = 0usize;
                    hits_of_strips(
                        lists,
                        bounds[r]..bounds[r + 1],
                        &mut cur,
                        &starts[r + 1],
                        &mut runs,
                        |hit| {
                            slice[k].write(hit);
                            k += 1;
                        },
                    );
                    // the range wrote every element of its slice, and only those
                    assert!(k == slice.len() && cur == starts[r + 1]);
                    let back = lock(&read).take_back(r, &before);
                    if let Some(back) = back {
                        let ends = starts[back.start].iter().zip(&starts[back.end]);
                        for (list, (&start, &end)) in lists.iter().zip(ends) {
                            list.give_back(0, start..end);
                        }
                    }
                }
            });
        }
        // EXPERIMENT (LOSAT_X_BNUNITS): the threads asleep in `x_flow_wait` run these jobs.
        if super::super::x_bnunits::on() {
            crate::utils::threading::x_flow_wake();
        }
    });
    // SAFETY: the slices cover `len0 .. len0 + total` of the allocation (`reserve(total)`), and
    // every range wrote each element of its slice (the assert above; a range that panics ends
    // the scope with its panic before this line).
    unsafe { hits.set_len(len0 + total) };
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the first strips of the ranges of
/// `hits_by_strips_on_pool`, ascending, and `strips` after them, each with every partition's first hit
/// at or after it. The strips are cut into `ranges` ranges of equal strip counts (at most one per
/// strip), and a range with more than twice the mean hits of `ranges` ranges is cut again in the same
/// way, down to one strip: a repeat gives a few strips most of a stage's hits, and the ranges that
/// end after such a range wait for it to give their pages back (`RangesRead`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn range_bounds(lists: &[PartHits], strips: usize, ranges: usize) -> (Vec<usize>, Vec<Vec<usize>>) {
    let first_hits = |strip: usize| -> Vec<usize> {
        let key = (strip as u64) << 32;
        lists
            .iter()
            .map(|list| list.all_keys().partition_point(|&k| k < key))
            .collect()
    };
    let ranges = ranges.clamp(1, strips.max(1));
    let total: usize = lists.iter().map(|list| list.n).sum();
    let most = 2 * total.div_ceil(ranges);
    let (mut bounds, mut starts) = (vec![0], vec![first_hits(0)]);
    // (the ends of the ranges to come, the next one last)
    let mut ends: Vec<(usize, Vec<usize>)> = (1..=ranges)
        .rev()
        .map(|r| r * strips / ranges)
        .map(|end| (end, first_hits(end)))
        .collect();
    while let Some((end, end_hits)) = ends.pop() {
        let (from, from_hits) = (bounds[bounds.len() - 1], &starts[starts.len() - 1]);
        let hits = end_hits.iter().sum::<usize>() - from_hits.iter().sum::<usize>();
        if hits <= most || end - from <= 1 {
            bounds.push(end);
            starts.push(end_hits);
            continue;
        }
        let (width, pieces) = (end - from, (2 * hits).div_ceil(most).min(end - from));
        ends.push((end, end_hits));
        for piece in (1..pieces).rev() {
            let end = from + piece * width / pieces;
            ends.push((end, first_hits(end)));
        }
    }
    (bounds, starts)
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): which ranges of `hits_by_strips_on_pool` have ended,
/// and up to which one the pages of the partitions' lists have gone back.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct RangesRead {
    ended: Vec<bool>,
    /// every range before this one has ended
    all_before: usize,
    /// the pages of the ranges before this one have gone back
    back: usize,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl RangesRead {
    /// The hits of a stage that has any are given back in at most this many steps, and one more at
    /// the end (a step is two system calls per partition).
    const STEPS: usize = 16;

    fn new(ranges: usize) -> Self {
        RangesRead {
            ended: vec![false; ranges],
            all_before: 0,
            back: 0,
        }
    }

    /// Range `r` has ended: the ranges whose pages its thread gives back now, each once and only
    /// when every range before them has ended too, a `STEPS`th of the stage's hits or the rest at
    /// its end; `before[i]` counts the hits of the ranges before range `i`.
    fn take_back(&mut self, r: usize, before: &[usize]) -> Option<std::ops::Range<usize>> {
        self.ended[r] = true;
        while self.ended.get(self.all_before) == Some(&true) {
            self.all_before += 1;
        }
        let (from, to) = (self.back, self.all_before);
        let (hits, total) = (before[to] - before[from], before[self.ended.len()]);
        let last = to == self.ended.len();
        if from == to || (!last && hits < total.div_ceil(Self::STEPS)) {
            return None;
        }
        self.back = to;
        Some(from..to)
    }
}

/// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the hits of strips `strips` in key order, passed
/// to `put`: for each strip, every partition's run of keys below the next strip's from `cur[p]`
/// on (which moves past it) is gathered in `runs` and sorted (`hits_by_strips`). The strips' hits of
/// partition p end at `ends[p]`: no key from there on is read, as the range that has it may have
/// given its page back. The hits read are given back, `MERGE_BACK` of a partition at a time; the
/// caller gives back the rest, with the pages at both ends.
fn hits_of_strips(
    lists: &[PartHits],
    strips: std::ops::Range<usize>,
    cur: &mut [usize],
    ends: &[usize],
    runs: &mut Vec<(u64, u32, u32)>,
    mut put: impl FnMut(UngappedHit),
) {
    // (each partition's first hit of these strips, and its first one not given back)
    let first = cur.to_vec();
    let mut held = first.clone();
    for strip in strips {
        let end = ((strip as u64) + 1) << 32;
        runs.clear();
        for (p, list) in lists.iter().enumerate() {
            let mut j = cur[p];
            while j < ends[p] {
                let key = list.key(j);
                if key >= end {
                    break;
                }
                debug_assert!(
                    j == cur[p] || list.key(j - 1) < key,
                    "a partition's keys ascend"
                );
                runs.push((key, p as u32, j as u32));
                j += 1;
            }
            cur[p] = j;
        }
        if runs.len() > 1 {
            runs.sort_unstable();
        }
        for &(_, p, j) in runs.iter() {
            put(lists[p as usize].hit(j as usize));
        }
        for (p, list) in lists.iter().enumerate() {
            if cur[p] - held[p] >= MERGE_BACK {
                list.give_back(first[p], held[p]..cur[p]);
                held[p] = cur[p];
            }
        }
    }
}

/// No NCBI counterpart: the hits of a stage that would fill the list (`merge`), put after `hits`
/// until it is full (`x_push_ungapped`).
#[cold]
#[inline(never)]
fn fill_hits(hits: &mut Vec<UngappedHit>, states: &[PartState]) {
    for st in states {
        for &hit in &st.hits {
            super::super::x_push_ungapped(hits, hit);
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:428-447
/// The end of a partitioned stage of `strips` strips (module comment): the hits in key order
/// after `hits`; the appended cells numbered `occ0 + rank` of their keys (`occ0`: the hash's cells
/// before the stage); the chains of the changed buckets of every partition (of all its buckets where
/// its folds did not record them, `PartOut::all_dirty`) written into the hash with those numbers
/// (each cell at its number, its link and the bucket's head mapped; the partition tables themselves
/// are left as they are); the capacity of the reference's doublings. EXPERIMENT (LOSAT_X_DCLATEST): in a
/// stage whose partitions folded into their maps (`PartOut::latest`) the hits only. On a one-hit table
/// searched without the one-thread history (`diag_spec.rs`) the hits, the state of the buckets and
/// their level bounds, no chain: the chunk's end empties them. The partitions of each NCBI batch
/// (`SeedParts`) give their batch's hash (`merge_table`).
fn merge(
    mut hashes: StageHashes<'_>,
    hits: &mut Vec<UngappedHit>,
    states: &mut [PartState],
    strips: usize,
    order: &mut Vec<(u64, u32, u32)>,
    apps: &mut Vec<(u64, u32, u32)>,
) {
    // No NCBI counterpart: hits that would fill the list (`X_HITS_MAX`; also a full partition's,
    // whose later keys have no hit) go through `x_push_ungapped`, which stops at the bound; the
    // chunk then ends the search (`prelim_subject::chunk_hsp_list`), so their order is not kept.
    // EXPERIMENT (LOSAT_X_PAIRPARMERGE): else the same order strip by strip (on the pool in
    // ranges).
    let total: usize = states.iter().map(|st| st.hits.len()).sum();
    if hits.len().saturating_add(total) >= super::super::x_hits_max() {
        fill_hits(hits, states);
    } else if !hits_by_strips(hits, states, strips, order) {
        order.clear();
        for (p, st) in states.iter().enumerate() {
            debug_assert_eq!(st.hits.len(), st.out.hit_keys.len());
            order.extend(
                st.out
                    .hit_keys
                    .iter()
                    .enumerate()
                    .map(|(j, &key)| (key, p as u32, j as u32)),
            );
        }
        order.sort_unstable();
        super::super::x_reserve_ungapped(hits, order.len(), super::super::x_bn_mapped());
        for &(_, p, j) in order.iter() {
            hits.push(states[p as usize].hits[j as usize]);
        }
    }
    // EXPERIMENT (LOSAT_X_DCLATEST): no table write-back.
    let latest = states.first().is_some_and(|st| st.out.latest);
    debug_assert!(states.iter().all(|st| st.out.latest == latest));
    if latest {
        debug_assert!(states.iter().all(|st| st.out.appends.is_empty()));
        return;
    }
    for of_batch in states.chunk_by_mut(|a, b| a.batch == b.batch) {
        merge_table(hashes.table(of_batch[0].batch), of_batch, apps);
    }
}

/// `merge`'s table: the partitions `states` of one NCBI batch written into its hash.
fn merge_table(
    hash: &mut DiagHashTable,
    states: &mut [PartState],
    apps: &mut Vec<(u64, u32, u32)>,
) {
    let parts = states.len();
    let occ0 = hash.occupancy;
    if hash.is_spec() {
        debug_assert!(states.iter().all(|st| st.out.appends.is_empty()));
        for (p, st) in states.iter().enumerate() {
            hash.x_end_part(&st.hash, |bucket| bucket % parts == p);
            let bounds = hash.max_level.iter_mut().zip(&st.hash.max_level);
            for (bound, &of_part) in bounds.skip(p).step_by(parts) {
                *bound = of_part;
            }
        }
        return;
    }

    apps.clear();
    for (p, st) in states.iter().enumerate() {
        apps.extend(
            st.out
                .appends
                .iter()
                .map(|&(key, local)| (key, p as u32, local)),
        );
    }
    apps.sort_unstable();
    for st in states.iter_mut() {
        st.map.clear();
        st.map.resize(st.out.appends.len(), 0);
    }
    for (rank, &(_, p, local)) in apps.iter().enumerate() {
        // a partition numbers its appends occ0, occ0 + 1, ... in its key order
        states[p as usize].map[(local - occ0) as usize] = occ0 + rank as u32;
    }
    let occ_final = occ0 + apps.len() as u32;
    let mut capacity = hash.capacity;
    while capacity < occ_final {
        capacity = capacity.saturating_mul(2);
    }
    if capacity as usize > hash.chain.len() {
        hash.chain
            .resize(capacity as usize, DiagHashCell::default());
    }
    hash.capacity = capacity;
    hash.occupancy = occ_final;
    let levels = hash.x_lv_on();
    for (p, st) in states.iter().enumerate() {
        let PartState {
            hash: t, out, map, ..
        } = st;
        // a cell's number in the stage: the cells below occ0 keep theirs
        let remap = |index: u32| -> u32 {
            if index < occ0 {
                index
            } else {
                map[(index - occ0) as usize]
            }
        };
        let mut put = |b: usize| {
            debug_assert_eq!(b % parts, p);
            let mut local = t.backbone[b];
            hash.backbone[b] = remap(local);
            while local != 0 {
                let mut cell = t.chain[local as usize];
                let next = cell.next;
                cell.next = remap(next);
                hash.chain[remap(local) as usize] = cell;
                local = next;
            }
            if levels {
                hash.max_level[b] = t.max_level[b];
            }
            // EXPERIMENT (LOSAT_X_DIAGLV2): the bucket's memo is its partition's.
            if let Some(last) = hash.x_last.get_mut(b) {
                *last = t.x_last[b];
            }
        };
        if out.all_dirty {
            // EXPERIMENT (LOSAT_X_DCSEEDLEAN, LOSAT_X_BNSEEDLISTS): every bucket of the partition
            // (an unchanged one has the stage's chain, its cells below occ0, so writing it back
            // changes nothing).
            for b in (p..DIAGHASH_NUM_BUCKETS).step_by(parts) {
                put(b);
            }
        } else {
            for &bucket in &out.dirty {
                put(bucket as usize);
            }
        }
        #[cfg(debug_assertions)]
        {
            hash.x_last_fresh &= t.x_last_fresh;
        }
    }
}

// No NCBI counterpart: the counters of the summary fields, per fold (0: one hit, 1: two hits,
// 2: one hit of a direct or Na table, the child module `na`).
pub(super) const ONE_HIT: usize = 0;
pub(super) const TWO_HITS: usize = 1;
pub(super) const NA_ONE_HIT: usize = 2;
static MERGES: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
// (the stages that folded a table of several NCBI batches)
static BATCHED: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static PARTS: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static MERGE_NS: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static LEFT: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static RUNS: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static AWAY: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];
static UNITS: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];

/// No NCBI counterpart: counts one partitioned stage of `kind` (once per stage).
pub(super) fn record(kind: usize, parts: usize, several: bool, stats: &PartStats) {
    MERGES[kind].fetch_add(1, Ordering::Relaxed);
    BATCHED[kind].fetch_add(u64::from(several), Ordering::Relaxed);
    PARTS[kind].fetch_max(parts as u64, Ordering::Relaxed);
    MERGE_NS[kind].fetch_add(stats.merge_ns, Ordering::Relaxed);
    LEFT[kind].fetch_add(stats.helpers_left, Ordering::Relaxed);
    RUNS[kind].fetch_add(stats.runs, Ordering::Relaxed);
    AWAY[kind].fetch_add(stats.away, Ordering::Relaxed);
    UNITS[kind].fetch_add(stats.units, Ordering::Relaxed);
}

/// No NCBI counterpart: the fields the LOSAT_TIMING lines of `kind` end with when the switch is
/// on: the partition count of the stages, the number of partitioned stages merged, the time in
/// merges and the number of helpers that left a stalled stage; with LOSAT_X_PAIRPARHOME also the
/// runs folded and the partitions of strips folded away from home (`PartStats::runs`, `away`), and
/// the partitions of strips of the stages (`units`: strips x partitions; with LOSAT_X_SEEDPIECE pieces x
/// partitions). Without the
/// switch the lines are those of the strips paths alone.
pub(super) fn timing_fields(kind: usize) -> String {
    if !switch_on() {
        return String::new();
    }
    let load = |c: &AtomicU64| c.load(Ordering::Relaxed);
    let home = if home_on() {
        format!(
            " runs={} away={} units={}",
            load(&RUNS[kind]),
            load(&AWAY[kind]),
            load(&UNITS[kind])
        )
    } else {
        String::new()
    };
    format!(
        " partitions={} merges={} batched={} merge={:.3}s helpers_left={}{home}",
        load(&PARTS[kind]),
        load(&MERGES[kind]),
        load(&BATCHED[kind]),
        load(&MERGE_NS[kind]) as f64 / 1e9,
        load(&LEFT[kind])
    )
}

// (every test runs stages in a pool of its own)
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_pair_seed_part_tests.rs"]
mod tests;
