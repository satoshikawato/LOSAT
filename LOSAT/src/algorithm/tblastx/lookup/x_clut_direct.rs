//! EXPERIMENT (LOSAT_X_BPCLUT; BPCLUT is a strict-set switch): the compressed lookup table of
//! blastp-fast (`CompressedAaLookupTable`) built flat, in three passes (count, layout, fill): each
//! cell's hits lie in one contiguous slice, already in the order NCBI's compressed scan copies them,
//! and the scans read a cell as that slice.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:787-849
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:348-396
//!
//! The reference (`try_build_blosum62_compressed_lookup`) runs `add_word_hits` for every query offset
//! of every lookup segment, in order: each call appends the offset to the cells of its words (the word
//! itself, then its neighbors in the order of the `add_word_hits_core` recursion) with `add_word_hit`,
//! which keeps a cell's first offsets in the backbone and the rest in a list of overflow cells. Here:
//! - count pass: the same appends in the same order (with `LOSAT_X_CLUTPAIRS`, a query offset's
//!   cells in another order, below) (`XWords::for_each_word`: the statements of
//!   `add_word_hits` and `add_word_hits_core`, the index of a neighbor formed as its letters are
//!   chosen, `sum c[i] * A^i` as `compute_encoded_compressed_index` forms it), recorded as the cell of
//!   each append and the number of appends of each query offset; then each cell's count goes up by
//!   one per recorded append, in order.
//! - layout: the cells' slices one after the other in index order (`starts`, the prefix sums of the
//!   counts), and the PV array and `longest_chain` from the counts by `finalize`'s statements.
//! - fill: the recorded appends again in order, each written at its cell's cursor (the cell's start,
//!   moved on by one per append), so that a cell's slice holds its offsets in the order of their
//!   appends; then the offset of rank k (0-based) of a cell whose count n is above 5 is moved to slot
//!   `x_emission_position(k, n)` (for n <= 5 that slot is k), in place (`x_to_scan_order`).
//!
//! The permutation. Let a cell take the offsets o_0, ..., o_{n-1} in this order (o_k is appended when
//! `num_used` is k). By `add_word_hit` (above): o_0 is `query_offset` and o_1..o_4 are
//! `payload.query_offsets[0..4]`; when n >= 6, o_5 makes the first overflow cell, which takes o_3, o_4
//! and o_5 in slots 0, 1, 2 while o_1, o_2 stay as `overflow_list.query_offsets[0..2]`; each o_k with
//! k >= 6 goes to slot (k - 3) & 3 of the head, and a new head is put in front when that slot is 0.
//! So for n >= 6 the offset o_k with k >= 3 lies in the g-th overflow cell of the cell, g = (k - 3) >> 2,
//! at slot s = (k - 3) & 3, the list runs from the newest cell (g = G - 1) to the first (g = 0, whose
//! `next` is NULL), G = ceil((n - 3) / 4) = floor(n / 4) cells, and the newest holds
//! m = n - 3 - 4 (G - 1) offsets, 1 <= m <= 4. The scan (above) writes o_0 at `dest[0]`; for n <= 5 it
//! writes o_k at `dest[k]`. For n >= 6 it writes o_1, o_2 at `dest[1]`, `dest[2]`, then
//! f = (n - 3) & 3 slots of the head; n - 3 = m (mod 4), so f = m when f != 0, and the walk then moves
//! to the next cell, while for f = 0 (m = 4) the walk starts at the head: either way the head's m
//! slots come first, then cells G - 2, ..., 0 with 4 slots each. Hence the emission position of o_k:
//! - k when n <= 5 or k < 3;
//! - 3 + s when g = G - 1 (the head);
//! - 3 + m + 4 (G - 2 - g) + s = n - 4 (g + 1) + s when g < G - 1.
//!
//! The head's positions are 3..3 + m and cell g's are n - 4 (g + 1)..n - 4 g, so the positions are a
//! permutation of 0..n. For n = 6 and 7 there is one cell and every position is k.
//!
//! Identity. The count pass makes the reference's appends in the reference's order:
//! `for_each_word` returns at a letter without a compressed letter, appends the word itself when
//! `threshold == 0 || self_score < threshold` at the index of `compute_compressed_index` (when its
//! `skip` is 0, as `add_unencoded`), stops when `threshold == 0`, and otherwise enumerates the
//! neighbors with the recursion's statements and break tests; the loop over segments and offsets is
//! `add_location_words`' (the same `end <= query.len()` guard). So each cell gets the
//! reference's o_0..o_{n-1}, `num_used` is n, and its slice holds o_k at the scan's position of o_k:
//! the slice is the sequence the reference's scan copies for the cell. The PV bits, `pv_array_bts`
//! and `longest_chain` are `finalize`'s functions of the counts, computed by its statements.
//!
//! `LOSAT_X_CLUTPAIRS` (a strict-set switch, on unless it is `0`) takes the cells of the two
//! innermost positions of the recursion from a row per pair of query letters (`XPairRow`,
//! `XWords::neighbors_paired`): the same cells of each query offset, those of the last two positions
//! in the row's order instead of the loops'. A cell gets at most one append per query offset (its
//! cells are distinct, `XWords::for_each_word_in`), so each cell still gets o_0..o_{n-1}, and every
//! test of the passes (the count chunks, the bounds on the appends (`x_max_appends` and those of
//! the bucket fills), the bucket and piece cuts) runs at the end of a query offset: the order
//! within an offset changes no value.
//!
//! The overflow banks. The reference's overflow cells grow without NCBI's limit of 1024 banks
//! (PD-LOSAT-NCBI-DEFECTS approved exception Q-BANK, stated at `compressed_list_get_new_cell` in
//! `compressed.rs`), so it refuses no table, and neither do the builders here; their only bounds
//! are `x_max_appends`, `x_max_bucket_appends` and `x_max_bx_bucket_appends` (`TooLarge`, below),
//! past which the reference builder makes the table.
//!
//! The scans. `scan_subject` is the reference's `scan_subject` (NCBI's `s_BlastCompressedAaScanSubject`)
//! statement for statement, with a cell's hits copied from its slice: the same `numhits` (the slice's
//! length, `num_used`), the same order. `for_each_cell` is the scan of the fused loop of
//! `blastp/x_seed_fused_compressed.rs` (`x_scan_cells`, exactness argument in that file's header) with
//! the slice in place of `x_cell_hits`.
//!
//! The bucket fill (`LOSAT_X_BPFFILL`, `x_try_build_flat_by_buckets`, a strict-set switch: on
//! unless `=0`) makes the same table with the count pass's random updates of the counts and the fill
//! pass's random writes replaced by passes within buckets of 2^10 cells:
//! - appends: the count pass's appends, in its order, recorded as it records them (the cell of each
//!   append and the appends of each query offset), not counted. The bound `x_max_bucket_appends` is
//!   tested after each query offset, as the count pass tests its own; past it the reference builder
//!   makes the table.
//! - partition: the appends sorted by bucket (the cell's index over 2^10), stably (a counting sort),
//!   each packed as `query_offset << 10 | index & (2^10 - 1)` (the bucket fill declines a query of
//!   2^22 letters or more, whose offsets would not fit). A bucket's cells are consecutive, so its
//!   appends take the slots of `hits` that its cells' slices will take, and they are written there:
//!   from the last append to the first, each bucket's from its last slot back, which is the same
//!   order, so that each block of the record is freed once read (`XRecord`).
//! - per bucket, in order: each cell's count n (the number of its appends), the starts as the counts'
//!   prefix sums from the bucket's first slot (the count-and-fill builder's starts, which are the
//!   prefix sums in index order), the PV bits at shift `PV_ARRAY_BTS` and the count of non-empty
//!   cells and longest chain; then the fill from a copy of the bucket's
//!   packed appends (the record of the appends is not read again) in their order, each at its cell's
//!   cursor, so a cell's slice holds o_0..o_{n-1} as the fill pass leaves it; then o_k goes to slot
//!   `x_emission_position(k, n)` in each cell of more than 5 offsets, the fill pass's statements.
//! - the PV array at the shift `finalize` chose from the counts (blast_aalookup.c:1213-1222; larger
//!   than `PV_ARRAY_BTS` only for word sizes 6 and 7 with few non-empty cells): each of its words
//!   the OR of the words at `PV_ARRAY_BTS` that hold the same cells (`x_pv_at_shift`).
//!
//! In parts (`XRecordFill::parts`, the tasks of the pool the build runs on), the same table slot for
//! slot: the query offsets in order cut into runs (`x_offset_parts`), each run's appends recorded
//! and partitioned by its own task into the slots that follow the runs before it in each bucket (a
//! bucket's appends are then the serial fill's in order), and the buckets filled in ranges of whole
//! buckets, each range into its own slices of the vectors.
//!
//! The table is the count-and-fill builder's slot for slot; only the order of the memory accesses
//! differs.
//!
//! BLASTX's tables hold `u16` query offsets (`XBxCompressedLookup::Flat`; its query batches of more
//! than 2^16 letters keep `i32` ones), so an offset above a cell's index in its bucket does not fit
//! a slot of `hits`. Its bucket fill (`x_bx_buckets_on`) keeps no record and no partition: each
//! append goes, as the count pass makes it, to the chunks of its bucket (`XBucketChunks`) as
//! `query_offset << 16 | index & (2^10 - 1)`, and each bucket is filled from its chunks in the same
//! order and by the same statements.
//!
//! With more than one thread BLASTP's searches build the same table on their pool: the bucket fill
//! in parts (including every block of a block search and its build ahead, reusing kept `XRecord`
//! buffers via `XSegmentPool` when the block's appends fit within `X_MAPPED_BYTES`), or where it
//! declines (a query of 2^22 letters or more) or does not run (LOSAT_X_BPFFILL off) the
//! count-and-fill builder in parts (`x_clut_par.rs`, about 8 bytes per
//! append; exactness argument in its header). BLASTX's search builds its table so on its pool only
//! where `blastx/x_bx_mem.rs` gives it more than one part, with LOSAT_X_BXBUILDPAR on (`build_parts`: a unit the cap holds,
//! or a reader batch searched whole; `cross_build_parts`: every chunk's table in the flow across
//! chunks, on the flow's build board, `x_clut_par.rs`), else in one part. TBLASTN builds its
//! table in one part (`tblastn/search_seed.rs`). At one part (and in builds without threads) the
//! serial builder runs: the bucket fill, or the count-and-fill builder where it declines or does
//! not run (LOSAT_X_BPFFILL off).
//!
//! A strict-set switch (`utils/xswitch.rs`): on unless `LOSAT_X_BPCLUT=0`.
//!
//! `LOSAT_X_BPLKPFLAT` (also a strict-set switch, and it acts only where the flat table is built) changes only how the pool's build is
//! scheduled and where its vectors come from (`x_clut_par.rs`, exactness argument in its header): one
//! latch per pass, the table's `starts`, `pv`, and arena-sized `hits` taken from the previous table of a block search
//! (`XFlatSpare`), and tasks of another computation (the contexts' Karlin blocks of
//! `blastp/x_query_blocks.rs`) run by the appends pass after its chunks (`XExtraTasks`).
//! `LOSAT_X_BPLKPAHEAD` (a strict-set switch since 2026-10-17) runs
//! the same build for the next query block after the current block's preliminary stage.

use super::*;
use crate::algorithm::tblastx::scan::OffsetPair;
use crate::utils::threading::SearchPool;
use crate::utils::x_mapped::{x_mapped_growth, x_pool_idle_bytes, X_MAPPED_BYTES};
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

// EXPERIMENT (LOSAT_X_BPCLUT at more than one thread): the same table built by the search's pool
// (exactness argument in the file's header).
#[path = "x_clut_block.rs"]
mod x_clut_block;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_clut_par.rs"]
mod x_clut_par;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use x_clut_par::{x_take_on_board, XBuildBoard};
// EXPERIMENT (LOSAT_X_CLUTBLOCK): the scan of tblastn's and blastx's flat tables of word sizes 5
// to 7 by blocks, `XFlatCompressedLookup::x_scan_by_blocks` (module text), and its line at exit.
#[path = "x_clut_scan.rs"]
mod x_clut_scan;
pub(crate) use x_clut_scan::x_clutblock_print_summary;

// No NCBI counterpart: scheduling only. Without the pool's threads there is no board to post on: the
// build runs on its thread as it would without one (`x_clut_par.rs`, build board). Its one user,
// BLASTX's subject flow (`x_subject_flow.rs`), is compiled only with `parallel`, so the stub is
// compiled only where `parallel` is on and `x_clut_par` is not (single-threaded Wasm).
#[cfg(all(
    feature = "parallel",
    target_arch = "wasm32",
    not(feature = "wasm-threads")
))]
pub(crate) struct XBuildBoard;

#[cfg(all(
    feature = "parallel",
    target_arch = "wasm32",
    not(feature = "wasm-threads")
))]
impl XBuildBoard {
    pub(crate) fn new() -> Self {
        Self
    }

    pub(crate) fn join(&self, _drained: &mut usize) -> bool {
        false
    }

    pub(crate) fn build<R>(&self, f: impl FnOnce() -> R) -> R {
        f()
    }

    pub(crate) fn generation(&self) -> usize {
        0
    }

    // No thread waits on a board without the pool's threads.
    pub(crate) fn wait(&self, _seen: usize) {}

    pub(crate) fn wake(&self) {}

    pub(crate) fn posted_passes(&self) -> usize {
        0
    }
}
pub(crate) use x_clut_block::{
    x_bp_build_compressed_block, x_bp_compressed_block_finish, x_bp_compressed_block_pass1,
    XBlockCarry, XCompressedBlockPass1,
};

// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPCLUT): a strict-set switch, on unless it is `0`: the flat table
/// (`true`) or the reference builder (`false`).
pub(crate) fn x_bpclut_on() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPCLUT"))
}

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the mode the variable selects.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum XLkpFlat {
    #[default]
    Off,
    On,
}

// No NCBI counterpart: reads the LOSAT_X_BPLKPFLAT switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPLKPFLAT): a strict-set switch (on unless it is `0`).
pub(crate) fn x_bplkpflat_mode() -> XLkpFlat {
    use std::sync::OnceLock;
    static MODE: OnceLock<XLkpFlat> = OnceLock::new();
    *MODE.get_or_init(|| {
        if crate::utils::xswitch::on("LOSAT_X_BPLKPFLAT") {
            XLkpFlat::On
        } else {
            XLkpFlat::Off
        }
    })
}

// No NCBI counterpart: counters of the `[X_STATS] BPLKPFLAT` line at exit (LOSAT_X_STATS); they do
// not change any value NCBI computes.
static X_LKPFLAT_TABLES: AtomicU64 = AtomicU64::new(0);
static X_LKPFLAT_RECYCLED: AtomicU64 = AtomicU64::new(0);
static X_LKPFLAT_RECYCLED_HITS: AtomicU64 = AtomicU64::new(0);

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): with `LOSAT_X_STATS`, the line at exit (printed by `main`) when
/// the pool built a table: `tables` the flat tables the switch's build made; `recycled` and
/// `recycled_hits` the builds whose `starts`, and whose `hits`, are the buffer of an earlier table
/// (`hits` only where it had the room).
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub fn x_bplkpflat_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let load = |counter: &AtomicU64| counter.load(Ordering::Relaxed);
        let tables = load(&X_LKPFLAT_TABLES);
        let recycled = load(&X_LKPFLAT_RECYCLED);
        let recycled_hits = load(&X_LKPFLAT_RECYCLED_HITS);
        if tables != 0 || recycled != 0 || recycled_hits != 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BPLKPFLAT tables={tables} recycled={recycled} recycled_hits={recycled_hits}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1318-1320,1359-1373
// NCBI allocates a zeroed table for each search and frees it with the search; a block search makes
// a table per block. Buffer reuse only: the parallel build writes every entry of the vectors it keeps
// before any entry is read (`x_clut_par.rs`), so the values left in them do not matter.
/// EXPERIMENT (LOSAT_X_BPLKPFLAT): the `starts`, `hits`, and `pv` of a flat table that its search
/// no longer reads, kept by the block search (`blastp/x_query_blocks.rs` `XBlockSubjects`) for the
/// next parallel build so the vectors are recycled instead of reallocated and refaulted per block.
#[derive(Default)]
pub(crate) struct XFlatSpare<H = i32>(Mutex<(Vec<u32>, Vec<H>, Vec<u32>)>);

impl XFlatSpare {
    // No NCBI counterpart: buffer reuse only (above).
    /// Keeps `table`'s `starts`, `hits`, and `pv` (in place of any vectors kept before); the rest
    /// of the table is dropped. The lend of the hits dropped here, if any, ends first (`dead`, the
    /// block search's lender beside this spare, `XDeadHits`).
    pub(crate) fn give(&self, table: XFlatCompressedLookup, dead: Option<&XDeadHits>) {
        let mut kept = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(dead) = dead {
            let _ = dead.close(kept.1.as_ptr() as usize);
        }
        *kept = (table.starts, table.hits, table.pv);
    }
}

impl<H> XFlatSpare<H> {
    // No NCBI counterpart: buffer reuse only (`XFlatSpare`).
    /// The vectors kept (empty ones when none are); the spare then keeps none. The lend of the
    /// hits taken, if any, ends first (`dead`, the block search's lender beside this spare).
    pub(super) fn take(&self, dead: Option<&XDeadHits>) -> (Vec<u32>, Vec<H>, Vec<u32>) {
        self.take_lent(dead).0
    }

    // No NCBI counterpart: buffer reuse only (`XFlatSpare`, `XDeadHits`).
    /// `take`, with the bytes of the hits taken, from their start, whose pages are still resident
    /// when their lend ends (`XDeadHits::close`; 0 when they were not lent).
    pub(super) fn take_lent(
        &self,
        dead: Option<&XDeadHits>,
    ) -> ((Vec<u32>, Vec<H>, Vec<u32>), usize) {
        let mut kept = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        let resident = dead.map_or(0, |dead| dead.close(kept.1.as_ptr() as usize));
        (std::mem::take(&mut *kept), resident)
    }
}

// No NCBI counterpart: memory placement only (line RG-X item 3a); NCBI frees the vectors. It changes
// no value NCBI computes: it decides only which pages are returned to the system, never which
// entries are written or read.
/// The hits of the block search's spare (`XFlatSpare`), lent to the next block's Pass 1 from the
/// give of the last table (`x_lookup_ahead.rs` `give_table`) to the take of the spare by Phase 2
/// (`x_bp_compressed_block_finish`). The rule: a page is returned to the system only to pay for a
/// page that must be faulted. Pass 1 pays for each fresh page its records write (one past the
/// extent their buffer kept, `XRecord::pay`) by returning one page of these hits, from the top of
/// their written prefix; the hits pages that Phase 2 must fault are paid by the partition, which
/// returns that many read record pages (`XHitsDebt`). What the hits hold is not needed: the next
/// build writes every entry before it reads one. A lend covers the whole pages of the hits'
/// written prefix (the entries the last table wrote; the pages past it are returned when they are
/// lent), and it never outlives the buffer: it ends (`close`) when the hits are taken from the
/// spare or replaced in it (`XFlatSpare::take`, `give`), before a build writes, moves, or frees
/// them; the spare and this lender are fields of one block search (`x_query_blocks.rs`
/// `XBlockSubjects`), dropped together. A field of the block search's `XSegmentPool`.
#[derive(Default)]
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
pub(crate) struct XDeadHits {
    /// The lent hits' address and the address of their first lent page (both 0: none is lent).
    /// Payers hold it for reading around their page return; `lend` and `close` for writing.
    lent: std::sync::RwLock<(usize, usize)>,
    /// The lent pages still resident, from the first lent page.
    pages: std::sync::atomic::AtomicUsize,
}

#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
impl XDeadHits {
    // No NCBI counterpart: memory placement only (above).
    /// Lends `hits` (the spare's, which no search reads any more) in place of any hits lent
    /// before: the pages past their written prefix are returned now (a later block may have
    /// written fewer entries than an earlier one), and the whole pages of the prefix are lent.
    /// Lends nothing where pages are not returned (`x_release_pages`: an allocation glibc does not
    /// map, or another system).
    pub(crate) fn lend(&self, hits: &Vec<i32>) {
        let mut lent = self.lent.write().unwrap_or_else(PoisonError::into_inner);
        *lent = (0, 0);
        self.pages.store(0, Ordering::Relaxed);
        let _ = x_release_pages(hits, hits.len(), usize::MAX);
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            let bytes = hits.capacity() * std::mem::size_of::<i32>();
            if crate::utils::x_mapped::x_is_mapped(bytes) && !hits.is_empty() {
                let page = rustix::param::page_size();
                let base = hits.as_ptr() as usize;
                let first = base.next_multiple_of(page);
                let end = (base + hits.len() * std::mem::size_of::<i32>()) / page * page;
                if end > first {
                    *lent = (base, first);
                    self.pages.store((end - first) / page, Ordering::Relaxed);
                }
            }
        }
    }

    // No NCBI counterpart: memory placement only (above).
    /// Returns `bytes` (rounded up to whole pages) of the lent hits from the top of their resident
    /// pages, as far as they last: a record of Pass 1 wrote that many fresh bytes. Nothing where
    /// none is lent (before the give, or after the take).
    fn pay(&self, bytes: usize) {
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            let lent = self.lent.read().unwrap_or_else(PoisonError::into_inner);
            if lent.1 == 0 || bytes == 0 {
                return;
            }
            let page = rustix::param::page_size();
            let want = bytes.div_ceil(page);
            let taken = self
                .pages
                .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |pages| {
                    (pages != 0).then(|| pages.saturating_sub(want))
                });
            if let Ok(old) = taken {
                let new = old.saturating_sub(want);
                // SAFETY: the range lies in the lent hits (pages `new..old` of the lent pages,
                // which this payer alone took), an allocation of this process that no search reads
                // and no build writes, moves, or frees while lent: `close` ends the lend before
                // any of these (it waits for this read lock). MADV_DONTNEED on private anonymous
                // memory only drops its pages, which read as zeros if they are touched again.
                let _ = unsafe {
                    rustix::mm::madvise(
                        (lent.1 + new * page) as *mut std::ffi::c_void,
                        (old - new) * page,
                        rustix::mm::Advice::LinuxDontNeed,
                    )
                };
            }
        }
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        let _ = bytes;
    }

    // No NCBI counterpart: memory placement only (above).
    /// Ends the lend of the hits at address `hits` (taken from the spare, replaced in it, or about
    /// to be dropped): the bytes from their start whose pages are still resident (0 when they are
    /// not the hits lent, or none are). Waits for the payers that are returning pages.
    pub(crate) fn close(&self, hits: usize) -> usize {
        let mut lent = self.lent.write().unwrap_or_else(PoisonError::into_inner);
        let (base, first) = *lent;
        if first == 0 || base != hits {
            return 0;
        }
        *lent = (0, 0);
        let pages = self.pages.swap(0, Ordering::Relaxed);
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            first + pages * rustix::param::page_size() - base
        }
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        {
            let _ = pages;
            0
        }
    }
}

// No NCBI counterpart: memory placement only (`XDeadHits`); it changes no value NCBI computes.
/// The bytes of hits pages that a one-wave partition must fault (`x_bp_compressed_block_finish`:
/// the hits it writes past the resident pages of the lent hits), which it pays for by returning
/// as many bytes of the record pages it has read (`XReadPages`); the rest of what it
/// reads stays resident, and the next block's records write those pages again instead of
/// faulting fresh ones (`XRecord::into_first`). Pages freed or returned for other reasons during
/// the partition (a block freed once read, the pages past a record's writes) pay their share.
/// Every one-wave block of the block search has an account, whether or not hits were lent (line RG
/// item X 3a-nits): with no resident hits pages (nothing lent: the block search's first block; or
/// hits `x_room_on` replaced) it owes every hits page, as many bytes as its records' entries. What
/// it returns runs past a record's entries to the end of their last page (up to the block's
/// capacity) and pays from the debt too, so the debt ends up to about a page per record before
/// every page read is returned: those stay resident, in the extent the record keeps
/// (`into_first`). With no account (`None`: a waved build, and the builds outside the block
/// search's one-wave blocks) every page read is returned.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
pub(super) struct XHitsDebt(std::sync::atomic::AtomicUsize);

#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
impl XHitsDebt {
    pub(super) fn new(bytes: usize) -> Self {
        Self(std::sync::atomic::AtomicUsize::new(bytes))
    }

    /// The debt left (bytes).
    #[cfg(all(test, target_os = "linux", target_env = "gnu"))]
    pub(super) fn left(&self) -> usize {
        self.0.load(Ordering::Relaxed)
    }

    /// Takes up to `bytes` of `debt` and returns what it took; with no account (`None`: a waved
    /// build, a build outside the block search's one-wave blocks) every byte is taken (returned).
    fn claim(debt: Option<&Self>, bytes: usize) -> usize {
        let Some(debt) = debt else {
            return bytes;
        };
        let mut taken = 0;
        let _ = debt
            .0
            .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                taken = left.min(bytes);
                (taken != 0).then(|| left - taken)
            });
        taken
    }
}

/// Entries of fresh record pages written between two payments of Pass 1 (`XRecord::pay`): the
/// least range of read record pages the partition returns at once (`XReadPages`).
const X_PAY_ENTRIES: usize = crate::utils::x_mapped::X_MAPPED_FROM / std::mem::size_of::<u32>();

/// A kept record first block (`XSegmentPool::keep_records`) and its extent: the entries from its
/// start that its last records wrote and whose pages are still resident. A record that takes it
/// (`XRecord::from_first`) writes over them before it faults fresh pages, and pays for none of them.
pub(super) type XFirst = (Vec<u32>, usize);

// No NCBI counterpart: buffer reuse between the builds of a block search (memory placement only); it
// changes no value NCBI computes.
/// Item SC2d-2: segments of packed appends (`x_clut_par.rs` `XSegmentOut`) kept by the block search
/// (`blastp/x_query_blocks.rs` `XBlockSubjects`) from one build's stripes pass to the next build's
/// appends pass, at most as many as the build's threads, each cut to the entries that build wrote (the
/// pages past them returned), so that the next build writes their pages, which the last build
/// touched, instead of faulting the pages of fresh mappings. A kept segment's values are not read: a
/// piece writes every entry of its range before any is read. What the pool holds is at most the last
/// build's appends (as many as the hits of the table that build made), or the last build's record
/// first blocks (`keep_records`), in a list of their own: each was mapped with the advice that
/// `x_no_huge_pages` gives (`x_record_block`), so a record takes it back with no system call
/// (`take_all`), while a segment of appends is given that advice when a record takes it.
#[derive(Default)]
pub(crate) struct XSegmentPool {
    /// Segments of packed appends (`take`, `keep`, `keep_whole`).
    segments: Mutex<Vec<Vec<u32>>>,
    /// Record first blocks with their extents (`keep_records`).
    records: Mutex<Vec<XFirst>>,
    /// The spare's hits lent to the next block's Pass 1 (`XDeadHits`).
    pub(crate) dead: XDeadHits,
}

impl XSegmentPool {
    // No NCBI counterpart: buffer reuse only (above).
    /// A kept segment of at least `n` entries, if any (the pool then keeps it no more).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn take(&self, n: usize) -> Option<Vec<u32>> {
        // The lock is held only around a move.
        let mut kept = x_lock(&self.segments);
        let at = kept.iter().position(|segment| segment.len() >= n)?;
        Some(kept.swap_remove(at))
    }

    // No NCBI counterpart: buffer reuse only (above).
    /// Keeps at most `at_most` of `segments` (a build's, each cut to its entries) in place of what the
    /// pool holds: segments of earlier builds that this build did not take (none long enough for its
    /// pieces, or more than it needed) are dropped, so the pool holds at most the last build's.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn keep(&self, segments: Vec<Vec<u32>>, at_most: usize) {
        let new: Vec<Vec<u32>> = segments
            .into_iter()
            .filter(|segment| !segment.is_empty())
            .take(at_most)
            .map(|mut segment| {
                // The capacity past the entries written is returned (their pages too).
                segment.shrink_to_fit();
                segment
            })
            .collect();
        self.replace(new, Vec::new());
    }

    // No NCBI counterpart: buffer reuse only (item SC9i of line NP).
    /// Keeps at most `at_most` of `segments` (a wave's) for the next wave of the same build, in place
    /// of what the pool holds, each whole: at the length it was made with, so that the next wave
    /// writes the pages this one touched and no mapping is cut, freed or made between the waves of a
    /// build. A cut or freed mapping stops every thread of the process for its TLB: cut after each
    /// wave (`keep`), BLASTX `-word_size 6` with 800 cDNAs at 32 threads made 16,318 `mremap` and
    /// 13,784 `munmap` calls instead of dev's 71 and 2,412. The last wave's segments are cut
    /// (`keep`).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn keep_whole(&self, segments: Vec<Vec<u32>>, at_most: usize) {
        let new: Vec<Vec<u32>> = segments
            .into_iter()
            .filter(|segment| segment.capacity() != 0)
            .take(at_most)
            .map(|mut segment| {
                // SAFETY: a segment is made as `vec![0u32; n]` (capacity n, every entry written) and
                // cut since only by `truncate` (`XSegmentOut::finish`), which leaves the entries past
                // its length written, or by `keep` (`shrink_to_fit`: capacity = length).
                unsafe { segment.set_len(segment.capacity()) };
                segment
            })
            .collect();
        self.replace(new, Vec::new());
    }

    /// Puts `segments` and `records` in place of what the pool holds (one build's buffers).
    fn replace(&self, segments: Vec<Vec<u32>>, records: Vec<XFirst>) {
        // Each lock is held only around a move; the old buffers are dropped after both.
        let old_segments = std::mem::replace(&mut *x_lock(&self.segments), segments);
        let old_records = std::mem::replace(&mut *x_lock(&self.records), records);
        drop((old_segments, old_records));
    }

    // No NCBI counterpart: buffer reuse for `x_buckets_with`'s per-worker `XRecord` first blocks.
    /// Takes every kept buffer out of the pool (leaving it empty), each as a record first block
    /// that `XRecord::from_first` takes with no system call: the kept records' as they are (mapped
    /// with the advice, `x_record_block`), the largest extent last (`x_new_worker_record` pops
    /// from the back), and segments of appends emptied and given it here, with no extent.
    fn take_all(&self) -> Vec<XFirst> {
        let segments = std::mem::take(&mut *x_lock(&self.segments));
        let records = std::mem::take(&mut *x_lock(&self.records));
        segments
            .into_iter()
            .map(|mut segment| {
                segment.clear();
                x_no_huge_pages(&segment);
                (segment, 0)
            })
            .chain(records)
            .collect()
    }

    // No NCBI counterpart: buffer reuse for `x_buckets_with`'s per-worker `XRecord` first blocks.
    /// Keeps every non-zero-capacity record buffer of `segments` with its extent (`XFirst`: the
    /// entries its last records or fill wrote whose pages are resident) in place of what the pool
    /// holds; `x_new_worker_record` takes those of the largest extents first, so the next records
    /// write those pages before they fault fresh ones (and pay for none of them, `XDeadHits`).
    /// The partition returns the pages of a record's first block that it read only as far as the
    /// hits it writes must fault pages (`XHitsDebt`), so a buffer keeps at most what its last block
    /// wrote: the kept extents hold at most one block's records (and fill parts), never a high
    /// water mark of many. The next block takes a kept buffer instead of mapping a new one, and
    /// this block does not unmap it (each map or unmap of a 32 MiB block takes the process's
    /// `mmap_lock` for writing, and an unmap stops every thread for its TLB).
    fn keep_records(&self, segments: Vec<XFirst>) {
        let mut new: Vec<XFirst> = segments
            .into_iter()
            .filter(|(segment, _)| segment.capacity() != 0)
            .collect();
        new.sort_by_key(|&(_, extent)| extent);
        self.replace(Vec::new(), new);
    }
}

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): tasks of another computation that the parallel build's appends
/// pass runs after its chunks (`x_clut_par.rs`), each once; the caller of the build runs those the
/// build did not run (the serial builder runs none). A task does not read the table.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
pub(crate) trait XExtraTasks: Sync {
    /// The number of tasks.
    fn count(&self) -> usize;
    /// Runs task `index` (below `count`).
    fn run(&self, index: usize);
}

/// EXPERIMENT (LOSAT_X_BPLKPFLAT): what the pool's build of a flat table gets besides its inputs:
/// the switch's mode (`Off`: the `par_iter` passes on fresh vectors; `spare` and `extra` are not
/// used), the vectors of an earlier table, and the extra tasks.
#[derive(Clone, Copy, Default)]
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
pub(crate) struct XFlatArgs<'a> {
    pub(crate) mode: XLkpFlat,
    /// The vectors of an earlier table (`XFlatSpare`).
    pub(crate) spare: Option<&'a XFlatSpare>,
    pub(crate) extra: Option<&'a dyn XExtraTasks>,
    /// Item SC2d-2: the block search's kept buffers (`XSegmentPool`).
    pub(crate) segments: Option<&'a XSegmentPool>,
    /// The most appends the build makes, as its caller counted them (0 where it did not): the
    /// serial builders reserve their record of the appends once (`x_try_build_flat_reserving`).
    pub(crate) appends: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1189
const X_TARGET_PV_BYTES: usize = 262_144;

// No NCBI counterpart: the callers of `XFlatCompressedLookup::scan_subject` and
// `XFlatCompressedLookup::x_list_pairs_lean`, one copy each.
/// BLASTP's caller of `XFlatCompressedLookup::scan_subject` and `x_list_pairs_lean` (BLOSUM62's
/// scans, `blastp/x_seed_fused_clut.rs`; and the tests').
pub(crate) const X_BLASTP: u8 = 0;
/// TBLASTN's caller of `XFlatCompressedLookup::scan_subject` (`tblastn/search_seed.rs`).
pub(crate) const X_TBLASTN: u8 = 1;
/// BLASTX's caller of `XFlatCompressedLookup::scan_subject` (`blastx/seed.rs`, `x_seed_scan.rs`).
pub(crate) const X_BLASTX: u8 = 2;
/// BLASTP's scan of a `-subject` with lower-case letters (`-lcase_masking`), a copy of its own so
/// that `X_BLASTP` keeps its one caller.
pub(crate) const X_BLASTP_SOFT: u8 = 3;
/// BLASTP's scans with a matrix other than BLOSUM62 (item SC2b; `scan_subject` and
/// `x_list_pairs_lean`), copies of their own so that `X_BLASTP` keeps its one caller.
pub(crate) const X_BLASTP_MATRIX: u8 = 4;

/// EXPERIMENT (LOSAT_X_BPCLUT): the compressed lookup table with each cell's hits in one slice of
/// `hits` (`starts[index]..starts[index + 1]`), in NCBI's scan order. The other fields are those of
/// `BlastCompressedAaLookupTable` that the scans read.
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:236-267
pub(crate) struct XFlatCompressedLookup<H: XQueryOffset = i32> {
    pub(crate) word_length: i32,
    pub(crate) compressed_alphabet_size: i32,
    pub(crate) reciprocal_alphabet_size: i32,
    pub(crate) longest_chain: i32,
    pub(crate) pv: Vec<u32>,
    pub(crate) pv_array_bts: i32,
    pub(crate) scaled_compress_table_u8: [i32; 256],
    /// `backbone_size + 1` entries: cell `index`'s hits are `hits[starts[index]..starts[index + 1]]`.
    pub(crate) starts: Vec<u32>,
    pub(crate) hits: Vec<H>,
}

// No NCBI counterpart: NCBI's cells hold Int4 query offsets.
/// The type of a flat table's query offsets: `i32` as NCBI's (BLASTP, TBLASTN), or `u16` for
/// BLASTX, whose query batches of at most 2 x 10002 letters have fewer than 2^16 letters in their
/// contexts (`X_U16_LETTERS`); the offsets are the same numbers.
pub(crate) trait XQueryOffset: Copy + Default + Ord + Send + Sync {
    fn from_offset(offset: u32) -> Self;
    fn offset(self) -> u32;
    /// `table` (of `i32` offsets) with offsets of this type, the same numbers.
    fn x_from_wide(table: XFlatCompressedLookup) -> XFlatCompressedLookup<Self>;
}

impl XQueryOffset for i32 {
    #[inline(always)]
    fn from_offset(offset: u32) -> Self {
        offset as i32
    }

    #[inline(always)]
    fn offset(self) -> u32 {
        self as u32
    }

    fn x_from_wide(table: XFlatCompressedLookup) -> XFlatCompressedLookup<Self> {
        table
    }
}

impl XQueryOffset for u16 {
    #[inline(always)]
    fn from_offset(offset: u32) -> Self {
        offset as u16
    }

    #[inline(always)]
    fn offset(self) -> u32 {
        u32::from(self)
    }

    fn x_from_wide(table: XFlatCompressedLookup) -> XFlatCompressedLookup<Self> {
        x_narrow_flat(table)
    }
}

/// The most letters a query of a `u16` flat table has (its offsets are below 2^16).
pub(crate) const X_U16_LETTERS: usize = 1 << 16;

/// What the flat builder made.
#[expect(
    clippy::large_enum_variant,
    reason = "boxing a variant changes the layout and the memory; that needs an RSS and time measurement"
)]
pub(crate) enum XFlatBuild<H: XQueryOffset = i32> {
    Table(XFlatCompressedLookup<H>),
    /// More appends than the slices' `u32` offsets take: the reference builder runs instead.
    TooLarge,
    /// The allocator refused a vector of the table or of its build's record (`XRefused`): the
    /// search ends out of memory (`NativeError::out_of_memory`), as where the reference builder's
    /// cells cannot grow; no other builder runs.
    OutOfMemory,
}

impl XFlatBuild {
    /// The same outcome, a table's offsets of type `H` (`XQueryOffset::x_from_wide`).
    pub(crate) fn x_offsets<H: XQueryOffset>(self) -> XFlatBuild<H> {
        match self {
            XFlatBuild::Table(table) => XFlatBuild::Table(H::x_from_wide(table)),
            XFlatBuild::TooLarge => XFlatBuild::TooLarge,
            XFlatBuild::OutOfMemory => XFlatBuild::OutOfMemory,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1197-1235 (`finalize`'s
// calloc of the backbone and the pv), :763-767 (a bank's malloc)
// NCBI's release build writes through the null pointer of a refused calloc or malloc; LOSAT's
// builders of the flat table take their vectors from these functions, and a refusal ends the build
// with `XFlatBuild::OutOfMemory`. Each costs one check per allocation, none per append.
/// The allocator's refusal of a vector of a flat table or of its build's record.
#[derive(Debug)]
pub(crate) struct XRefused;

/// The element types whose all-zero bytes are a valid value (`x_try_zeroed`): the one trait of
/// `utils/x_regions.rs`, which `XStore::x_zeroed` takes too.
pub(crate) use crate::utils::x_regions::XZeroed;

/// `vec![0; n]` (calloc'd as that, so that a large one is mapped and its pages are touched only
/// when written), or `XRefused` where the allocator refuses it.
pub(crate) fn x_try_zeroed<T: XZeroed>(n: usize) -> Result<Vec<T>, XRefused> {
    let layout = std::alloc::Layout::array::<T>(n).map_err(|_| XRefused)?;
    if layout.size() == 0 {
        return Ok(Vec::new());
    }
    #[cfg(test)]
    x_test_refuses(layout.size())?;
    // SAFETY: `layout` has a non-zero size (above).
    let block = unsafe { std::alloc::alloc_zeroed(layout) };
    if block.is_null() {
        return Err(XRefused);
    }
    // SAFETY: `block` is the global allocator's block of `layout`: `n` entries of `T` at `T`'s
    // alignment, each all-zero bytes, which is a value of `T` (`XZeroed`).
    Ok(unsafe { Vec::from_raw_parts(block.cast::<T>(), n, n) })
}

/// `vector.reserve_exact(additional)`, or `XRefused` where the allocator refuses it.
pub(crate) fn x_try_reserve_exact<T>(
    vector: &mut Vec<T>,
    additional: usize,
) -> Result<(), XRefused> {
    // A test's allocator is asked for the new capacity's block.
    #[cfg(test)]
    if vector.capacity() - vector.len() < additional {
        let capacity = vector.len().saturating_add(additional);
        x_test_refuses(capacity.saturating_mul(std::mem::size_of::<T>()))?;
    }
    vector.try_reserve_exact(additional).map_err(|_| XRefused)
}

/// `vector.reserve(additional)` (the same growth), or `XRefused` where the allocator refuses it.
pub(crate) fn x_try_reserve<T>(vector: &mut Vec<T>, additional: usize) -> Result<(), XRefused> {
    // A test's allocator is asked for the new capacity's block (`Vec::reserve` doubles it, at least).
    #[cfg(test)]
    if vector.capacity() - vector.len() < additional {
        let capacity =
            (vector.len().saturating_add(additional)).max(vector.capacity().saturating_mul(2));
        x_test_refuses(capacity.saturating_mul(std::mem::size_of::<T>()))?;
    }
    vector.try_reserve(additional).map_err(|_| XRefused)
}

/// `Vec::with_capacity(n)`, or `XRefused` where the allocator refuses it.
pub(crate) fn x_try_with_capacity<T>(n: usize) -> Result<Vec<T>, XRefused> {
    let mut vector = Vec::new();
    x_try_reserve_exact(&mut vector, n)?;
    Ok(vector)
}

// No NCBI counterpart: why a flat build ends without its table (item X-wasmcell of line RG-X); it
// changes no value NCBI computes.
/// The end of a flat build before its table: `XFlatBuild::TooLarge` or `XFlatBuild::OutOfMemory`.
#[derive(Clone, Copy)]
enum XFlatStop {
    /// The appends pass the build's bound.
    TooLarge,
    /// The allocator refused a vector (`XRefused`).
    OutOfMemory,
}

impl From<XRefused> for XFlatStop {
    fn from(_: XRefused) -> Self {
        XFlatStop::OutOfMemory
    }
}

impl XFlatStop {
    /// The build's outcome.
    fn x_built<H: XQueryOffset>(self) -> XFlatBuild<H> {
        match self {
            XFlatStop::TooLarge => XFlatBuild::TooLarge,
            XFlatStop::OutOfMemory => XFlatBuild::OutOfMemory,
        }
    }
}

/// `vector.push(value)` (the same growth); `false`, with nothing pushed, where the allocator
/// refuses the room.
#[inline(always)]
pub(crate) fn x_try_push<T>(vector: &mut Vec<T>, value: T) -> bool {
    if vector.len() == vector.capacity() && x_try_reserve(vector, 1).is_err() {
        return false;
    }
    vector.push(value);
    true
}

// No NCBI counterpart: a test's refusal of the flat builders' allocations made on its thread of
// at least this many bytes (`usize::MAX`: none), so that a test on a 64-bit target meets the
// allocator's refusal (`x_try_zeroed`, `x_try_reserve_exact`, `x_try_reserve`).
#[cfg(test)]
thread_local! {
    pub(crate) static X_TEST_REFUSED_BYTES: std::cell::Cell<usize> =
        const { std::cell::Cell::new(usize::MAX) };
}

// No NCBI counterpart: where set, a test's builds on this thread run as with an allocator other
// than 64-bit glibc's (WebAssembly's): no mapped first room (`x_mapped_entries` 0), so that a
// record's first block, the hits of a build in waves and BLASTX's arena grow from their first
// appends and a test meets the refusal of that growth (`X_TEST_REFUSED_BYTES`).
#[cfg(test)]
thread_local! {
    pub(crate) static X_TEST_UNMAPPED: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
}

// No NCBI counterpart: where set, the idle bound of `X_BX_ARENAS` for a test's builds on this thread
// (0: the pool keeps no arena that holds a chunk).
#[cfg(all(
    test,
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
))]
thread_local! {
    static X_TEST_BX_IDLE: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// `XRefused` where a test refuses an allocation of `bytes` (`X_TEST_REFUSED_BYTES`).
#[cfg(test)]
fn x_test_refuses(bytes: usize) -> Result<(), XRefused> {
    if bytes >= X_TEST_REFUSED_BYTES.with(std::cell::Cell::get) {
        Err(XRefused)
    } else {
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:787-849 and
// c++/src/algo/blast/core/blast_aascan.c:348-396 (module header)
/// The position in NCBI's scan order of the offset appended with rank `k` (0-based) to a cell that
/// ends with `n` offsets (module header). The builders put a cell in that order with
/// `x_to_scan_order`; this is the statement of the order that the unit tests check it against.
#[cfg(test)]
pub(crate) fn x_emission_position(k: u32, n: u32) -> u32 {
    if n <= (COMPRESSED_HITS_PER_BACKBONE_CELL as u32 + 1) || k < 3 {
        return k;
    }
    let cells = n >> 2;
    let g = (k - 3) >> 2;
    let s = (k - 3) & COMPRESSED_HITS_CELL_MASK as u32;
    if g + 1 == cells {
        3 + s
    } else {
        n - 4 * (g + 1) + s
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:787-849 and
// c++/src/algo/blast/core/blast_aascan.c:348-396 (module header, `x_emission_position`)
/// A cell's offsets, given in the order of their appends (o_0..o_{n-1}), put in NCBI's scan order in
/// place: o_k at `x_emission_position(k, n)`. That order keeps o_0..o_2 and takes the n >> 2 groups
/// after them (groups of four, the last one of (n & 3) + 1 offsets) last group first, each group in
/// its own order. The moves have no NCBI counterpart: tail = cell[3..] = G_0..G_{m-1} (4 offsets
/// each) + L (r = 1..=4 offsets); scan order = o_0..o_2, L, G_{m-1}, .., G_0: G_k goes to
/// tail[r + 4 (m - 1 - k)], L to tail[0..r]. Constant-size moves only: no memcpy call, no shuffle,
/// no branch on r or on the parity of m. No copy of the cell is made (the unit test
/// `scan_order_in_place_is_the_emission_positions` compares it with `x_emission_position` for 0 to
/// 300 offsets).
#[inline(always)]
pub(crate) fn x_to_scan_order<T: Copy>(cell: &mut [T]) {
    // `x_emission_position`'s `cells`: with one group (n <= 7, the cells of 5 or fewer offsets
    // among them) the order is the order of the appends.
    let n = cell.len();
    let groups = n >> 2;
    if groups < 2 {
        return;
    }
    let m = groups - 1;
    let r = n - 3 - 4 * m;
    debug_assert!((1..=4).contains(&r));
    let p = cell.as_mut_ptr();
    // SAFETY: n >= 8 (groups >= 2), so m >= 1 and 1 <= r <= 4, and n = 3 + 4m + r. Every access is
    // a 4-element window (the head a 3-element one) inside cell[0..n]: reads at 3 + 4k for
    // k <= m - 1 (end 3 + 4m <= n - 1) and at n - 4 >= 4; writes at 3 + r + 4k for k <= m - 1
    // (end 3 + r + 4m = n) and at r - 1 >= 0 (end r + 3 <= 7 < n); the head at 0..3. Unaligned
    // reads/writes of `[T; 4]` from a `*mut T` into the slice are valid for any `T: Copy`. Order:
    // the head and L's window are read before any write; in the pair loop (i, j) G_j and G_{i+1}
    // are read before the two writes, the write at tail[r + 4i] covers only G_i (held in `front`)
    // and the head of G_{i+1} (just read), the write at tail[r + 4j] covers only the end of G_j
    // (just read) and the head of G_{j+1} (read at the previous step; for j = m - 1 the head of L,
    // read first); the final writes cover only groups already moved or o_0..o_2 (restored last).
    // Why unsafe: the bounds-checked form of the same moves loses the gain at larger cells (line RG
    // item X 3a R5, C1 microbench: at a mean cell size of 60, 1.02x of the previous form's cycles
    // against 0.68x for this one).
    unsafe {
        let ld = |a: usize| (p.add(a) as *const [T; 4]).read_unaligned();
        let st = |a: usize, v: [T; 4]| (p.add(a) as *mut [T; 4]).write_unaligned(v);
        let head = (p as *const [T; 3]).read_unaligned();
        let last = ld(n - 4);
        let mut front = ld(3);
        let (mut i, mut j) = (0usize, m - 1);
        while i < j {
            let back = ld(3 + 4 * j);
            let next = ld(3 + 4 * i + 4);
            st(3 + r + 4 * i, back);
            st(3 + r + 4 * j, front);
            front = next;
            i += 1;
            j -= 1;
        }
        // Odd m: the middle group; even m: rewrites G_{m/2} where the last pair put it.
        st(3 + r + 4 * j, front);
        // L to tail[0..r]: a 4-wide window ending there (its first 4 - r lanes land on
        // o_{r-1}..o_2), then o_0..o_2 back.
        st(r - 1, last);
        (p as *mut [T; 3]).write_unaligned(head);
    }
}

/// Where `XWords` puts the cells of the appends, in order.
trait XSink {
    fn one(&mut self, index: u32);
    /// The cells `partial + last[i]`, i in order.
    fn many(&mut self, partial: u32, last: &[u32]) {
        for &letter in last {
            self.one(partial + letter);
        }
    }
    /// The cells `partial + codes[i] * scale`, i in order (the pairs of `XPairRow`).
    fn many_coded(&mut self, partial: u32, scale: u32, codes: &[u8]) {
        for &code in codes {
            self.one(partial + u32::from(code) * scale);
        }
    }
}

// No NCBI counterpart: the count pass's record of the appends (`x_flat_of`), whose growth the
// allocator may refuse.
/// The cells of the appends, in order, and whether the allocator refused their room (`refused`:
/// the appends after that are not recorded, and the build ends out of memory).
pub(super) struct XFlatTargets {
    pub(super) entries: Vec<u32>,
    pub(super) refused: bool,
}

impl XFlatTargets {
    /// Room for `n` more entries (`Vec::reserve`'s growth); `false` once the allocator refused it.
    #[cold]
    #[inline(never)]
    fn grow(&mut self, n: usize) -> bool {
        self.refused = self.refused || x_try_reserve(&mut self.entries, n).is_err();
        !self.refused
    }
}

// No NCBI counterpart: the count pass's record of the appends; one check of the room per append
// or neighbour list, as `Vec::push` and `Vec::extend` make.
impl XSink for XFlatTargets {
    #[inline(always)]
    fn one(&mut self, index: u32) {
        if self.entries.len() == self.entries.capacity() && !self.grow(1) {
            return;
        }
        self.entries.push(index);
    }

    #[inline(always)]
    fn many(&mut self, partial: u32, last: &[u32]) {
        if self.entries.capacity() - self.entries.len() < last.len() && !self.grow(last.len()) {
            return;
        }
        self.entries
            .extend(last.iter().map(|&letter| partial + letter));
    }

    #[inline(always)]
    fn many_coded(&mut self, partial: u32, scale: u32, codes: &[u8]) {
        if self.entries.capacity() - self.entries.len() < codes.len() && !self.grow(codes.len()) {
            return;
        }
        self.entries
            .extend(codes.iter().map(|&code| partial + u32::from(code) * scale));
    }
}

// No NCBI counterpart: the count pass's record of the appends.
impl XSink for Vec<u32> {
    #[inline(always)]
    fn one(&mut self, index: u32) {
        self.push(index);
    }

    #[inline(always)]
    fn many(&mut self, partial: u32, last: &[u32]) {
        self.extend(last.iter().map(|&letter| partial + letter));
    }

    #[inline(always)]
    fn many_coded(&mut self, partial: u32, scale: u32, codes: &[u8]) {
        self.extend(codes.iter().map(|&code| partial + u32::from(code) * scale));
    }
}

// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_CLUTPAIRS): a strict-set switch, on unless it is `0`: `XWords` takes the
/// cells of the two innermost positions it chooses from the pair table of their query letters
/// (`XPairTable`; `true`), or from the two loops of `add_word_hits` (`false`).
fn x_clutpairs_on() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_CLUTPAIRS"))
}

/// The pairs of a group of a row of `XPairTable` (`XPairGroup`), which `XPairRow::emit` compares at
/// a time (32 bytes of sums).
const X_PAIR_GROUP: usize = 16;
/// The largest compressed alphabet (word sizes 5 and 6), and the groups of its 15 x 15 pairs.
const X_PAIR_ALPHABET: usize = 15;
const X_PAIR_GROUPS: usize = (X_PAIR_ALPHABET * X_PAIR_ALPHABET).div_ceil(X_PAIR_GROUP);

// No NCBI counterpart: the pairs of letters of `add_word_hits`' two innermost loops (`XWords`).
/// The pairs of ranks g * 16 .. g * 16 + 15 of a row (`XPairRow`), as their sums and codes; the
/// slots past the alphabet's pairs hold `i16::MIN` and 0.
struct XPairGroup {
    sums: [i16; X_PAIR_GROUP],
    codes: [u8; X_PAIR_GROUP],
}

// No NCBI counterpart: the pairs of letters of `add_word_hits`' two innermost loops (`XWords`).
/// The row of `XPairTable` of query letters (a, b): the pairs (i, j) of ranks in their sorted rows
/// (`row_a = matrix_sorted[a]`, `row_b = matrix_sorted[b]`) in the order of `row_a[i] + row_b[j]`
/// descending, then of k = i * alphabet + j ascending (the stable sort by sum of the pairs in k
/// order), with the codes `matrix_sorted_char[a][i] + alphabet * matrix_sorted_char[b][j]` of their
/// two compressed letters (below alphabet^2), in groups of 16 (`XPairGroup`), made in order as they
/// are first read: the pairs a node reaches are a prefix of the row (`XWords::neighbors_paired`),
/// and most nodes read the first group only.
/// The row holds what its merge reads (`alphabet`, the sorted rows of a and b and their letters):
/// `make` and `emit` take no table, so nothing of the table is loaded on `emit`'s path (with the
/// table as an argument, the link-time optimizer moved `make`'s loads of its fields into `emit`'s
/// loop).
struct XPairRow {
    a: u8,
    b: u8,
    alphabet: u8,
    row_a: [i32; X_PAIR_ALPHABET],
    row_b: [i32; X_PAIR_ALPHABET],
    char_a: [u8; X_PAIR_ALPHABET],
    char_b: [u8; X_PAIR_ALPHABET],
    groups: [std::sync::OnceLock<XPairGroup>; X_PAIR_GROUPS],
    /// The merge of `XPairRow::make` after the groups made (`next`, see there; `made` groups).
    merge: Mutex<XPairMerge>,
}

/// The state of a row's merge between its groups: `next[i]` the rank j of row i's next pair,
/// `keys[i]` the key of that pair while row i is a candidate of the merge (`XPairRow::make`), else
/// `i32::MIN`, `made` the groups made.
struct XPairMerge {
    next: [u8; X_PAIR_ALPHABET],
    keys: [i32; X_PAIR_ALPHABET + 1],
    made: u8,
}

/// The merge's key of pair (i, j) of sum `sum` (`XPairRow::make`): the sum, then the smaller i, in
/// one i32 (the sums lie in i16, below 15 rows).
#[inline(always)]
fn x_pair_key(sum: i32, i: usize) -> i32 {
    (sum << 4) | (X_PAIR_ALPHABET - i) as i32
}

impl XPairRow {
    /// Group `g` (and the groups before it that are not made yet): the merge takes the row's pairs in
    /// order from the two sorted rows (the rows i of the pairs (i, j), j ascending), continuing from
    /// the last group made. `next[i]` is the rank j of row i's next pair. Row i's next pair is the
    /// next of the merge only when row i - 1 has gone past j (`next[i - 1] > next[i]`): else (i - 1,
    /// next[i - 1]) has a sum at least as large and comes first on a tie (the smaller k), so `next`
    /// never increases with i. These candidates hold their pair's key (`x_pair_key`: the sum, then
    /// the smaller i) in `keys`, the other rows `i32::MIN`, and the largest key is the next pair.
    /// Taking (i, j) changes only rows i (its next pair, or no candidate once row i - 1's next is
    /// j + 1 or its pairs end) and i + 1 (a candidate once row i passes its next rank j). One thread
    /// at a time (`merge`); a group is read only once it is set.
    #[cold]
    #[inline(never)]
    fn make(&self, g: usize) -> &XPairGroup {
        let mut merge = self.merge.lock().unwrap_or_else(PoisonError::into_inner);
        let merge = &mut *merge;
        // Copied once: the row's other fields share it with the merge's (a `Mutex`) and groups,
        // which the merge writes.
        let alphabet = usize::from(self.alphabet);
        let (a, b) = (usize::from(self.a), usize::from(self.b));
        let (row_a, row_b) = (self.row_a, self.row_b);
        let (row_a, row_b) = (&row_a[..alphabet], &row_b[..alphabet]);
        let (char_a, char_b) = (self.char_a, self.char_b);
        let made = merge.made;
        if made == 0 {
            // Every sum of the row lies between its first and last pair's (the rows are sorted):
            // `x_pair_table` checked them for the letters inside the compressed alphabet, the only
            // rows `XWords` reads; here for this row, so the keys and sums below fit.
            let (high, low) = (
                row_a[0] + row_b[0],
                row_a[alphabet - 1] + row_b[alphabet - 1],
            );
            assert!(
                low > i32::from(i16::MIN) && high <= i32::from(i16::MAX),
                "the pair sums {low}..={high} of letters ({a}, {b}) leave the pair table's i16"
            );
            merge.keys[0] = x_pair_key(high, 0);
        }
        while usize::from(merge.made) <= g {
            let first = usize::from(merge.made) * X_PAIR_GROUP;
            let end = (first + X_PAIR_GROUP).min(alphabet * alphabet);
            let mut group = XPairGroup {
                sums: [i16::MIN; X_PAIR_GROUP],
                codes: [0; X_PAIR_GROUP],
            };
            for slot in 0..end.saturating_sub(first) {
                let key = merge.keys.iter().fold(i32::MIN, |max, &key| max.max(key));
                let i = X_PAIR_ALPHABET - (key & 15) as usize;
                let j = usize::from(merge.next[i]);
                merge.next[i] = j as u8 + 1;
                merge.keys[i] =
                    if j + 1 < alphabet && (i == 0 || usize::from(merge.next[i - 1]) > j + 1) {
                        x_pair_key(row_a[i] + row_b[j + 1], i)
                    } else {
                        i32::MIN
                    };
                if i + 1 < alphabet && usize::from(merge.next[i + 1]) == j {
                    merge.keys[i + 1] = x_pair_key(row_a[i + 1] + row_b[j], i + 1);
                }
                group.sums[slot] = (key >> 4) as i16;
                group.codes[slot] = char_a[i] + alphabet as u8 * char_b[j];
            }
            let at = usize::from(merge.made);
            assert!(
                self.groups[at].set(group).is_ok(),
                "a pair group made twice"
            );
            merge.made += 1;
        }
        X_PAIR_GROUPS_MADE.fetch_add(u64::from(merge.made - made), Ordering::Relaxed);
        self.groups[g].get().expect("made above")
    }

    /// Gives `sink` the cells `partial + code * scale` of the row's pairs with a sum of at least
    /// `key`, a prefix of the row, in the row's order. The sums lie in (i16::MIN, i16::MAX]
    /// (`x_pair_table`), so a key above i16::MAX takes none, and one at or below i16::MIN + 1 takes
    /// all and no slot past them. A group at a time, without a branch inside a group; the last
    /// group of an alphabet's pairs is not full, so the loop ends there.
    #[inline(always)]
    fn emit(&self, key: i32, partial: u32, scale: u32, sink: &mut impl XSink) {
        if key > i32::from(i16::MAX) {
            return;
        }
        let key = key.max(i32::from(i16::MIN) + 1) as i16;
        for (g, group) in self.groups.iter().enumerate() {
            let group = match group.get() {
                Some(group) => group,
                None => self.make(g),
            };
            let reached: usize = group.sums.iter().map(|&sum| usize::from(sum >= key)).sum();
            sink.many_coded(partial, scale, &group.codes[..reached]);
            if reached < X_PAIR_GROUP {
                break;
            }
        }
    }
}

// No NCBI counterpart: the pairs of letters of `add_word_hits`' two innermost loops (`XWords`),
// for one compressed matrix; it changes no value NCBI computes.
/// The rows (`XPairRow`) of every pair of query letters for a compressed matrix (`alphabet`,
/// `matrix_sorted` and `matrix_sorted_char` of its `CompressedNeighborInfo`: the table's key),
/// each row made when first read (`XPairTable::row`, about 1,020 bytes on x86-64, its groups as
/// they are read). One table per matrix for the builds that run at once (`x_pair_table`: BLASTX's
/// query batches build on the pool's tasks side by side), freed when the last of them ends: a
/// table of each build kept the rows of each (blastx-fast, 800 queries, 16 threads: max RSS +5.2
/// MiB), and a table kept for the process the rows after its builds (UniRef50 at one thread:
/// +292 KiB). At most the 23 x 23 rows of the letters inside the 15-letter alphabet (0.52 MiB),
/// and 12.25 KiB for the table's `OnceLock`s.
pub(crate) struct XPairTable {
    alphabet: usize,
    matrix_sorted: [[i32; BLASTAA_SIZE]; BLASTAA_SIZE],
    matrix_sorted_char: [[u8; BLASTAA_SIZE]; BLASTAA_SIZE],
    rows: Vec<std::sync::OnceLock<Box<XPairRow>>>,
}

impl XPairTable {
    /// The row of query letters (a, b).
    #[inline(always)]
    fn row(&self, a: usize, b: usize) -> &XPairRow {
        self.rows[a * BLASTAA_SIZE + b].get_or_init(|| {
            X_PAIR_ROWS.fetch_add(1, Ordering::Relaxed);
            let alphabet = self.alphabet;
            let mut row = Box::new(XPairRow {
                a: a as u8,
                b: b as u8,
                alphabet: alphabet as u8,
                row_a: [0; X_PAIR_ALPHABET],
                row_b: [0; X_PAIR_ALPHABET],
                char_a: [0; X_PAIR_ALPHABET],
                char_b: [0; X_PAIR_ALPHABET],
                groups: [const { std::sync::OnceLock::new() }; X_PAIR_GROUPS],
                merge: Mutex::new(XPairMerge {
                    next: [0; X_PAIR_ALPHABET],
                    keys: [i32::MIN; X_PAIR_ALPHABET + 1],
                    made: 0,
                }),
            });
            row.row_a[..alphabet].copy_from_slice(&self.matrix_sorted[a][..alphabet]);
            row.row_b[..alphabet].copy_from_slice(&self.matrix_sorted[b][..alphabet]);
            row.char_a[..alphabet].copy_from_slice(&self.matrix_sorted_char[a][..alphabet]);
            row.char_b[..alphabet].copy_from_slice(&self.matrix_sorted_char[b][..alphabet]);
            row
        })
    }
}

// No NCBI counterpart: the pair tables of the builds that run (`x_pair_table`); it changes no
// value NCBI computes.
static X_PAIR_SHARED: Mutex<Vec<std::sync::Weak<XPairTable>>> = Mutex::new(Vec::new());

// No NCBI counterpart: counters of the `[X_STATS] CLUTPAIRS` line at exit (LOSAT_X_STATS); they
// do not change any value NCBI computes.
static X_PAIR_TABLES: AtomicU64 = AtomicU64::new(0);
static X_PAIR_ROWS: AtomicU64 = AtomicU64::new(0);
static X_PAIR_GROUPS_MADE: AtomicU64 = AtomicU64::new(0);

/// EXPERIMENT (LOSAT_X_CLUTPAIRS): with `LOSAT_X_STATS`, the line at exit (printed by `main`) when
/// `XWords` read a pair table: `tables` the pair tables made (one per matrix for the builds that
/// run at once, `x_pair_table`), `rows` their rows made (one per pair of query letters read), `groups` the rows'
/// groups of 16 pairs made.
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub fn x_clutpairs_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let tables = X_PAIR_TABLES.load(Ordering::Relaxed);
        let rows = X_PAIR_ROWS.load(Ordering::Relaxed);
        let groups = X_PAIR_GROUPS_MADE.load(Ordering::Relaxed);
        if tables != 0 || rows != 0 || groups != 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] CLUTPAIRS tables={tables} rows={rows} groups={groups}"
            );
        }
    }
}

/// The pair table of the compressed matrix of `info` for the alphabet of `header` (`XWords::new`):
/// a running build's table of the same key (`X_PAIR_SHARED`), else a new one. Every sum of two
/// letters that `XWords` reads (letters inside the compressed alphabet) lies in (i16::MIN,
/// i16::MAX] for every matrix of NCBI's (test `pair_tables_hold_every_matrix`): checked here.
fn x_pair_table(header: &XHeader, info: &CompressedNeighborInfo) -> Arc<XPairTable> {
    let alphabet = header.alphabet;
    let mut shared = X_PAIR_SHARED.lock().unwrap_or_else(PoisonError::into_inner);
    shared.retain(|table| table.strong_count() > 0);
    let same = |table: &XPairTable| {
        table.alphabet == alphabet
            && table.matrix_sorted == info.matrix_sorted
            && table.matrix_sorted_char == info.matrix_sorted_char
    };
    if let Some(table) = shared
        .iter()
        .filter_map(std::sync::Weak::upgrade)
        .find(|table| same(table))
    {
        return table;
    }
    // A row's groups, and a code below alphabet^2 (one byte).
    assert!(
        alphabet <= X_PAIR_ALPHABET,
        "alphabet {alphabet} too large for the pair table"
    );
    let (mut high, mut low) = (i64::MIN, i64::MAX);
    for (c, &compressed) in header.compress_table.iter().enumerate() {
        if usize::from(compressed) < alphabet {
            high = high.max(i64::from(info.matrix_sorted[c][0]));
            low = low.min(i64::from(info.matrix_sorted[c][alphabet - 1]));
        }
    }
    assert!(
        2 * high <= i64::from(i16::MAX) && 2 * low > i64::from(i16::MIN),
        "the compressed matrix's pair sums ({}..={}) leave the pair table's i16",
        2 * low,
        2 * high
    );
    X_PAIR_TABLES.fetch_add(1, Ordering::Relaxed);
    let table = Arc::new(XPairTable {
        alphabet,
        matrix_sorted: info.matrix_sorted,
        matrix_sorted_char: info.matrix_sorted_char,
        rows: (0..BLASTAA_SIZE * BLASTAA_SIZE)
            .map(|_| std::sync::OnceLock::new())
            .collect(),
    });
    shared.push(Arc::downgrade(&table));
    table
}

/// No NCBI counterpart: a query word as `XWords` reads it: a slice of the table's word length
/// (`[u8]`, read at run time) or an array of a word length fixed by the build's instance
/// (`[u8; W]`, BLASTX's `x_bx_buckets_on`, item SC9 of line NP), whose length and checks the
/// compiler then folds, as it did for `-word_size 5` when that was BLASTX's only compressed one.
trait XQueryWord {
    /// The word length of the type, `None` for a slice.
    const LEN: Option<usize>;
    /// The letters.
    fn letters(&self) -> &[u8];
}

impl XQueryWord for [u8] {
    const LEN: Option<usize> = None;
    #[inline(always)]
    fn letters(&self) -> &[u8] {
        self
    }
}

impl<const W: usize> XQueryWord for [u8; W] {
    const LEN: Option<usize> = Some(W);
    #[inline(always)]
    fn letters(&self) -> &[u8] {
        self
    }
}

/// The words of one query offset, as `add_word_hits` adds them (module header).
struct XWords<'a> {
    word_length: usize,
    alphabet: usize,
    threshold: i32,
    compress_table: &'a [u8; BLASTAA_SIZE],
    scaled_compress_table: &'a [i32; BLASTAA_SIZE],
    matrix: &'a CompressedScoreMatrix,
    info: &'a CompressedNeighborInfo,
    /// `A^i` for the letter at position i of a word.
    power: [u32; 8],
    /// `matrix_sorted_char[c][i] * A^(word_length - 1)`: the last letter's term of a neighbor's index.
    last: [[u32; BLASTAA_SIZE]; BLASTAA_SIZE],
    /// `matrix_sorted_char[c][i] * A^(word_length - 2)`: the term of the letter before the last, the
    /// one that `for_each_word_in` chooses last (the parallel builder's, `x_clut_par.rs`).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    below_last: [[u32; BLASTAA_SIZE]; BLASTAA_SIZE],
    /// EXPERIMENT (LOSAT_X_CLUTPAIRS): the pair table of the matrix (`XPairTable`), from which
    /// `neighbors_paired` and `neighbors_below_last_paired` take the cells of the two innermost
    /// positions; `None` with the switch off (`neighbors`, `neighbors_below_last`).
    /// A pointer: `XWords`' other fields keep the places they have without it.
    pairs: Option<Arc<XPairTable>>,
}

// No NCBI counterpart: the order of the build's work (item SC9i of line NP).
/// What `XWords::word_start` reads of a query offset's word: the offset, `row_max` of the positions
/// before the last (`bound`: the sum that the last letter's loop adds a letter's score to), the
/// word's own cell (`NO_CELL` when `add_word_hits` adds none: the word reaches the threshold or is
/// skipped), and the query's residue at the last position.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
#[derive(Clone, Copy, Debug)]
struct XWordStart {
    offset: i32,
    bound: i32,
    own: u32,
    last: u8,
}

impl XWordStart {
    /// `own` when the word has no cell of its own (a backbone has fewer than 2^32 cells).
    const NO_CELL: u32 = u32::MAX;
}

// No NCBI counterpart: the work space of `XWords::words_from`; it changes no value NCBI computes.
/// The suffix counts of `XWords::words_from`'s right halves (`at_least[k]`: the right halves whose
/// sum is at least `low + k`), kept between offsets so that a count allocates no memory.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
#[derive(Default)]
struct XWordsScratch {
    at_least: Vec<u32>,
}

impl<'a> XWords<'a> {
    /// No NCBI counterpart: the word length of a word of type `Q` (`XQueryWord`): the type's, or
    /// the table's.
    #[inline(always)]
    fn length_of<Q: XQueryWord + ?Sized>(&self) -> usize {
        debug_assert!(Q::LEN.is_none_or(|w| w == self.word_length));
        Q::LEN.unwrap_or(self.word_length)
    }

    fn new(
        header: &'a XHeader,
        threshold: i32,
        matrix: &'a CompressedScoreMatrix,
        info: &'a CompressedNeighborInfo,
    ) -> Self {
        Self::with_pairs(header, threshold, matrix, info, x_clutpairs_on())
    }

    /// `new`, with the pair table (`pairs`, LOSAT_X_CLUTPAIRS) or without it.
    fn with_pairs(
        header: &'a XHeader,
        threshold: i32,
        matrix: &'a CompressedScoreMatrix,
        info: &'a CompressedNeighborInfo,
        pairs: bool,
    ) -> Self {
        let mut power = [0u32; 8];
        let mut scale = 1u32;
        for p in power.iter_mut().take(header.word_length) {
            *p = scale;
            scale *= header.alphabet as u32;
        }
        let mut last = [[0u32; BLASTAA_SIZE]; BLASTAA_SIZE];
        let mut below_last = [[0u32; BLASTAA_SIZE]; BLASTAA_SIZE];
        for (c, (row, below_row)) in last.iter_mut().zip(below_last.iter_mut()).enumerate() {
            for (i, (term, below_term)) in row
                .iter_mut()
                .zip(below_row.iter_mut())
                .enumerate()
                .take(header.alphabet)
            {
                *term = u32::from(info.matrix_sorted_char[c][i]) * power[header.word_length - 1];
                *below_term =
                    u32::from(info.matrix_sorted_char[c][i]) * power[header.word_length - 2];
            }
            // `neighbors` takes the last letters as the prefix of the sorted row whose scores reach
            // the threshold; the recursion's loop stops at the first that does not, the same prefix
            // when the row does not increase (the sort of `CompressedNeighborInfo::new`).
            assert!(
                info.matrix_sorted[c][..header.alphabet]
                    .windows(2)
                    .all(|pair| pair[0] >= pair[1]),
                "the sorted compressed matrix rows do not increase"
            );
        }
        Self {
            word_length: header.word_length,
            alphabet: header.alphabet,
            threshold,
            compress_table: &header.compress_table,
            scaled_compress_table: &header.scaled_compress_table,
            matrix,
            info,
            power,
            last,
            below_last,
            pairs: pairs.then(|| x_pair_table(header, info)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1075-1121
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:919-929
    /// Gives `sink` every cell that `add_word_hits` appends the offset of `word` to, in its order
    /// (with `pairs`, the cells of the last two positions in their pair row's order: module
    /// header).
    #[inline]
    fn for_each_word<Q: XQueryWord + ?Sized>(&self, query_word: &Q, sink: &mut impl XSink) {
        let word = query_word.letters();
        let mut self_score = 0i32;
        for &residue in word {
            let compressed = self.compress_table[residue as usize] as usize;
            if compressed >= self.alphabet {
                return;
            }
            self_score += self.matrix[residue as usize][compressed];
        }
        if self.threshold == 0 || self_score < self.threshold {
            let (index, skip) = compute_compressed_index(
                self.length_of::<Q>(),
                word,
                self.alphabet,
                self.scaled_compress_table,
            );
            if skip == 0 {
                sink.one(index as u32);
            }
        }
        if self.threshold == 0 {
            return;
        }
        let mut score = self.info.row_max[word[0] as usize];
        for &residue in &word[1..] {
            score += self.info.row_max[residue as usize];
        }
        match &self.pairs {
            Some(pairs) => {
                // The row of the query letters at the last two positions, read once for the word.
                let last = self.length_of::<Q>() - 1;
                let row = pairs.row(word[last - 1] as usize, word[last] as usize);
                self.neighbors_paired(row, query_word, score, 0, 0, sink);
            }
            None => self.neighbors(query_word, score, 0, 0, sink),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1019-1053
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:894-896
    // `partial` is the index of the letters chosen so far, sum c[i] * A^i over i < current_pos (the
    // terms of `compute_encoded_compressed_index`). At the last position the loop's letters are the
    // prefix of the sorted row up to the first score below the threshold (`partition_point`; the row
    // does not increase, checked in `new`).
    fn neighbors<Q: XQueryWord + ?Sized>(
        &self,
        word: &Q,
        mut score: i32,
        current_pos: usize,
        partial: u32,
        sink: &mut impl XSink,
    ) {
        let query_word = word.letters();
        let curr_query_char = query_word[current_pos] as usize;
        score -= self.info.row_max[curr_query_char];
        let row_sorted = &self.info.matrix_sorted[curr_query_char][..self.alphabet];
        let threshold = self.threshold;

        if current_pos == self.length_of::<Q>() - 1 {
            let count =
                row_sorted.partition_point(|&letter_score| score + letter_score >= threshold);
            sink.many(partial, &self.last[curr_query_char][..count]);
            return;
        }

        let char_sorted = &self.info.matrix_sorted_char[curr_query_char];
        let scale = self.power[current_pos];
        if current_pos + 2 == self.length_of::<Q>() {
            // The call for the last position, inline: the same statements as the branch above.
            let last_char = query_word[current_pos + 1] as usize;
            let last_row = &self.info.matrix_sorted[last_char][..self.alphabet];
            let last = &self.last[last_char];
            let last_max = self.info.row_max[last_char];
            for (i, &letter_score) in row_sorted.iter().enumerate() {
                if score + letter_score < threshold {
                    break;
                }
                let next_score = score + letter_score - last_max;
                let count =
                    last_row.partition_point(|&last_score| next_score + last_score >= threshold);
                sink.many(partial + u32::from(char_sorted[i]) * scale, &last[..count]);
            }
            return;
        }
        for (i, &letter_score) in row_sorted.iter().enumerate() {
            if score + letter_score < threshold {
                break;
            }
            self.neighbors(
                word,
                score + letter_score,
                current_pos + 1,
                partial + u32::from(char_sorted[i]) * scale,
                sink,
            );
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1075-1121 and :1019-1053
    // (`for_each_word`, `neighbors`)
    /// Item SC9i of line NP: the cells of `for_each_word` whose last letter (the index's most
    /// significant digit, of weight `A^(word_length - 1)`) is in `letters`, each once, in another
    /// order: the last letter first, only among `letters`, then the others as `neighbors` chooses
    /// them (from position 0 to the one before the last, whose loop is the innermost, so that
    /// consecutive cells lie `A^(word_length - 2)` apart, in different stripes of the parallel
    /// builder as `neighbors`' consecutive cells are). Each is given less the first cell of
    /// `letters`, `letters.start * A^(word_length - 1)` (the index in the parallel builder's wave,
    /// `x_clut_par.rs`).
    ///
    /// The same cells. `neighbors` gives every compressed word `c` with `sum_i matrix[w[i]][c_i] >=
    /// threshold` once: each position's loop runs the letters of a row sorted by score down to the
    /// first whose score with the best of the positions after it (`row_max`) misses the threshold, so
    /// the bound never drops a word that reaches it, and the words are the leaves of a tree of
    /// distinct letter choices. Choosing the positions in another order gives the same set (the sum
    /// and the bound do not depend on the order), and so does testing the last position's letters
    /// one by one, in any order, against the same bound (the sorted loop's break only skips letters
    /// that fail it). The word itself is appended (`threshold == 0 || self_score < threshold`) at
    /// its index, which no neighbor has (a neighbor's sum reaches the threshold, the word's is
    /// `self_score`).
    ///
    /// The order does not matter to the table. For one query offset the cells are distinct (above),
    /// so a cell's appends are one per offset, in the order of the offsets, whatever the order of
    /// the cells within an offset; where an append's offset goes in the reference's cell (the
    /// backbone or an overflow cell, and which slot) depends only on its cell's count before it,
    /// its rank among the cell's appends.
    #[cfg(test)]
    fn for_each_word_in<Q: XQueryWord + ?Sized>(
        &self,
        query_word: &Q,
        letters: &std::ops::Range<u32>,
        sink: &mut impl XSink,
    ) {
        if let Some(start) = self.word_start(query_word, 0) {
            self.for_each_word_from(&start, query_word, letters, sink);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1075-1121 (as
    // `for_each_word`)
    /// What `for_each_word_in` reads of the word at `offset` before its last letter's loop, the same
    /// for every range of last letters (item SC9i of line NP: the parallel builder's first wave keeps
    /// it for the later waves, `x_clut_par.rs`); `None` when the word has a letter outside the
    /// alphabet (`add_word_hits` adds nothing for it).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    #[inline]
    fn word_start<Q: XQueryWord + ?Sized>(
        &self,
        query_word: &Q,
        offset: i32,
    ) -> Option<XWordStart> {
        let word = query_word.letters();
        let last = self.length_of::<Q>() - 1;
        let mut self_score = 0i32;
        for &residue in word {
            let compressed = self.compress_table[residue as usize] as usize;
            if compressed >= self.alphabet {
                return None;
            }
            self_score += self.matrix[residue as usize][compressed];
        }
        let mut own = XWordStart::NO_CELL;
        if self.threshold == 0 || self_score < self.threshold {
            let (index, skip) = compute_compressed_index(
                self.length_of::<Q>(),
                word,
                self.alphabet,
                self.scaled_compress_table,
            );
            if skip == 0 {
                own = index as u32;
            }
        }
        let mut bound = 0i32;
        if self.threshold != 0 {
            for &residue in &word[..last] {
                bound += self.info.row_max[residue as usize];
            }
        }
        Some(XWordStart {
            offset,
            bound,
            own,
            last: word[last],
        })
    }

    /// `for_each_word_in` from the word's `start` (`word_start`): the word's own cell when its last
    /// letter (the index's most significant digit) is in `letters`, then the last position's loop
    /// over `letters` (`neighbors`' statements) and the positions below it.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    #[inline]
    fn for_each_word_from<Q: XQueryWord + ?Sized>(
        &self,
        start: &XWordStart,
        query_word: &Q,
        letters: &std::ops::Range<u32>,
        sink: &mut impl XSink,
    ) {
        let last = self.length_of::<Q>() - 1;
        let last_char = start.last as usize;
        if start.own != XWordStart::NO_CELL
            && letters.contains(&u32::from(self.compress_table[last_char]))
        {
            debug_assert_eq!(
                start.own / self.power[last],
                u32::from(self.compress_table[last_char])
            );
            sink.one(start.own - letters.start * self.power[last]);
        }
        if self.threshold == 0 {
            return;
        }
        let score = start.bound;
        // EXPERIMENT (LOSAT_X_CLUTPAIRS): the row of the query letters at the two innermost
        // positions of `neighbors_below_last` (w - 3, w - 2), read once for the word.
        let row = self.pairs.as_ref().map(|pairs| {
            let word = query_word.letters();
            pairs.row(word[last - 2] as usize, word[last - 1] as usize)
        });
        for letter in letters.clone() {
            let letter_score = self.matrix[last_char][letter as usize];
            if score + letter_score < self.threshold {
                continue;
            }
            let partial = (letter - letters.start) * self.power[last];
            match row {
                Some(row) => self.neighbors_below_last_paired(
                    row,
                    query_word,
                    score + letter_score,
                    0,
                    partial,
                    sink,
                ),
                None => {
                    self.neighbors_below_last(query_word, score + letter_score, 0, partial, sink)
                }
            }
        }
    }

    /// No NCBI counterpart: the number of cells that `for_each_word_from` gives the word of `start`
    /// over every last letter (all waves'), counted without making them: its own cell, and the
    /// compressed words c with `sum_i matrix[w_i][c_i] >= threshold`. Counted by halves: the right
    /// half is positions w - 4 ..= w - 2, the left half the last position and 0 .. w - 4; every
    /// left half that can still reach the threshold adds the right halves whose sum reaches what
    /// it leaves (`XWordsScratch::at_least`, the suffix counts of the right halves' sums). Word
    /// lengths 5 to 7.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn words_from<Q: XQueryWord + ?Sized>(
        &self,
        start: &XWordStart,
        query_word: &Q,
        scratch: &mut XWordsScratch,
    ) -> usize {
        let own = usize::from(start.own != XWordStart::NO_CELL);
        let threshold = self.threshold;
        if threshold == 0 {
            return own;
        }
        let word = query_word.letters();
        let len = self.length_of::<Q>();
        debug_assert!((5..=7).contains(&len), "word length {len}");
        let last = len - 1;
        let alphabet = self.alphabet;
        let info = self.info;
        let right = [
            usize::from(word[len - 4]),
            usize::from(word[len - 3]),
            usize::from(word[len - 2]),
        ];
        let max_r: i32 = right.iter().map(|&c| info.row_max[c]).sum();
        let min_r: i32 = right
            .iter()
            .map(|&c| info.matrix_sorted[c][alphabet - 1])
            .sum();
        // `start.bound` is `row_max` of the positions before the last: the left half's largest sum
        // is that less the right half's, plus the last position's.
        let max_l = start.bound - max_r + info.row_max[usize::from(word[last])];
        if max_l + max_r < threshold {
            return own;
        }
        // The right sums that can count: at least what the largest left half leaves.
        let low = (threshold - max_l).max(min_r);
        let span = (max_r - low) as usize + 1;
        let at_least = &mut scratch.at_least;
        at_least.clear();
        at_least.resize(span + 1, 0);
        let rows = right.map(|c| &info.matrix_sorted[c][..alphabet]);
        let (m1, m2) = (info.row_max[right[1]], info.row_max[right[2]]);
        for &s0 in rows[0] {
            if s0 + m1 + m2 < low {
                break;
            }
            for &s1 in rows[1] {
                let s01 = s0 + s1;
                if s01 + m2 < low {
                    break;
                }
                for &s2 in rows[2] {
                    let sum = s01 + s2;
                    if sum < low {
                        break;
                    }
                    at_least[(sum - low) as usize] += 1;
                }
            }
        }
        for k in (0..span).rev() {
            at_least[k] += at_least[k + 1];
        }
        let mut positions = [0usize; 4];
        positions[0] = last;
        for (i, slot) in positions.iter_mut().enumerate().take(len - 3).skip(1) {
            *slot = i - 1;
        }
        own + self.left_halves(
            word,
            &positions[..len - 3],
            max_l + max_r,
            max_r,
            low,
            at_least,
        )
    }

    /// No NCBI counterpart: `words_from`'s left halves from `positions` on (`bound`: the scores of
    /// the left letters chosen, `row_max` of the left positions left, and `max_r`, the right
    /// half's largest sum), each adding the right halves that reach the threshold with it.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn left_halves(
        &self,
        word: &[u8],
        positions: &[usize],
        bound: i32,
        max_r: i32,
        low: i32,
        at_least: &[u32],
    ) -> usize {
        let threshold = self.threshold;
        let (&pos, rest) = positions.split_first().expect("a left position");
        let c = usize::from(word[pos]);
        let bound = bound - self.info.row_max[c];
        let row = &self.info.matrix_sorted[c][..self.alphabet];
        let mut words = 0usize;
        if rest.is_empty() {
            for &s in row {
                if bound + s < threshold {
                    break;
                }
                // The right sum this left half needs (at most `max_r`); below `low` every right
                // half counts.
                let key = threshold - (bound + s - max_r);
                words += at_least[(key - low).max(0) as usize] as usize;
            }
            return words;
        }
        for &s in row {
            if bound + s < threshold {
                break;
            }
            words += self.left_halves(word, rest, bound + s, max_r, low, at_least);
        }
        words
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1019-1053 (`neighbors`)
    /// `for_each_word_in`'s recursion: `neighbors` with the last letter chosen (in `partial`, the
    /// index of the letters chosen, and in `score`, the bound of the word: the letters chosen, and
    /// `row_max` of the positions left), its positions from `pos` to the one before the last.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn neighbors_below_last<Q: XQueryWord + ?Sized>(
        &self,
        word: &Q,
        mut score: i32,
        pos: usize,
        partial: u32,
        sink: &mut impl XSink,
    ) {
        let query_word = word.letters();
        let below_last = self.length_of::<Q>() - 2;
        let curr_query_char = query_word[pos] as usize;
        score -= self.info.row_max[curr_query_char];
        let row_sorted = &self.info.matrix_sorted[curr_query_char][..self.alphabet];
        let threshold = self.threshold;

        if pos == below_last {
            let count =
                row_sorted.partition_point(|&letter_score| score + letter_score >= threshold);
            sink.many(partial, &self.below_last[curr_query_char][..count]);
            return;
        }

        let char_sorted = &self.info.matrix_sorted_char[curr_query_char];
        let scale = self.power[pos];
        if pos + 1 == below_last {
            // The call for the position before the last, inline: the same statements as the branch
            // above.
            let next_char = query_word[below_last] as usize;
            let next_row = &self.info.matrix_sorted[next_char][..self.alphabet];
            let terms = &self.below_last[next_char];
            let next_max = self.info.row_max[next_char];
            for (i, &letter_score) in row_sorted.iter().enumerate() {
                if score + letter_score < threshold {
                    break;
                }
                let next_score = score + letter_score - next_max;
                let count =
                    next_row.partition_point(|&next_letter| next_score + next_letter >= threshold);
                sink.many(partial + u32::from(char_sorted[i]) * scale, &terms[..count]);
            }
            return;
        }
        for (i, &letter_score) in row_sorted.iter().enumerate() {
            if score + letter_score < threshold {
                break;
            }
            self.neighbors_below_last(
                word,
                score + letter_score,
                pos + 1,
                partial + u32::from(char_sorted[i]) * scale,
                sink,
            );
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1019-1053 (`neighbors`)
    /// EXPERIMENT (LOSAT_X_CLUTPAIRS): `neighbors` with the cells of the last two positions (w - 2
    /// and w - 1) from `row`, the row of their query letters (a, b) (`XPairTable::row`, read by
    /// `for_each_word` once for the word). `neighbors`' two loops
    /// there give, for the bound `score` (less `row_max[a]`), the letters i of a's sorted row with
    /// `score + row_a[i] >= threshold`, and for each the letters j of b's with `score + row_a[i] -
    /// row_max[b] + row_b[j] >= threshold`: the pairs with `row_a[i] + row_b[j] >= threshold -
    /// (score - row_max[b])` (the second test implies the first, `row_b[j] <= row_max[b]`), a
    /// prefix of the row. Their cells `partial + char_a[i] * A^(w-2) + char_b[j] * A^(w-1)` are
    /// `partial + code * A^(w-2)`. The same cells in another order within the offset, which does
    /// not change the table (`for_each_word_in`).
    fn neighbors_paired<Q: XQueryWord + ?Sized>(
        &self,
        row: &XPairRow,
        word: &Q,
        mut score: i32,
        current_pos: usize,
        partial: u32,
        sink: &mut impl XSink,
    ) {
        let query_word = word.letters();
        // The compressed word sizes are 5 to 7 (`XHeader::new`): the recursion stops at w - 2.
        debug_assert!(current_pos + 2 <= self.length_of::<Q>());
        let curr_query_char = query_word[current_pos] as usize;
        score -= self.info.row_max[curr_query_char];
        let threshold = self.threshold;
        let scale = self.power[current_pos];
        if current_pos + 2 == self.length_of::<Q>() {
            let last_char = query_word[current_pos + 1] as usize;
            let key = threshold.saturating_sub(score - self.info.row_max[last_char]);
            row.emit(key, partial, scale, sink);
            return;
        }
        let row_sorted = &self.info.matrix_sorted[curr_query_char][..self.alphabet];
        let char_sorted = &self.info.matrix_sorted_char[curr_query_char];
        for (i, &letter_score) in row_sorted.iter().enumerate() {
            if score + letter_score < threshold {
                break;
            }
            self.neighbors_paired(
                row,
                word,
                score + letter_score,
                current_pos + 1,
                partial + u32::from(char_sorted[i]) * scale,
                sink,
            );
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1019-1053 (`neighbors`)
    /// EXPERIMENT (LOSAT_X_CLUTPAIRS): `neighbors_below_last` with the cells of its two innermost
    /// positions (w - 3 and w - 2) from `row`, the row of their query letters (read by
    /// `for_each_word_from` once for the word), as `neighbors_paired` takes the last two: the
    /// cells `partial + code * A^(w-3)`.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn neighbors_below_last_paired<Q: XQueryWord + ?Sized>(
        &self,
        row: &XPairRow,
        word: &Q,
        mut score: i32,
        pos: usize,
        partial: u32,
        sink: &mut impl XSink,
    ) {
        let query_word = word.letters();
        let below_last = self.length_of::<Q>() - 2;
        // The compressed word sizes are 5 to 7 (`XHeader::new`): the recursion stops at w - 3.
        debug_assert!(pos < below_last);
        let curr_query_char = query_word[pos] as usize;
        score -= self.info.row_max[curr_query_char];
        let threshold = self.threshold;
        let scale = self.power[pos];
        if pos + 1 == below_last {
            let next_char = query_word[below_last] as usize;
            let key = threshold.saturating_sub(score - self.info.row_max[next_char]);
            row.emit(key, partial, scale, sink);
            return;
        }
        let row_sorted = &self.info.matrix_sorted[curr_query_char][..self.alphabet];
        let char_sorted = &self.info.matrix_sorted_char[curr_query_char];
        for (i, &letter_score) in row_sorted.iter().enumerate() {
            if score + letter_score < threshold {
                break;
            }
            self.neighbors_below_last_paired(
                row,
                word,
                score + letter_score,
                pos + 1,
                partial + u32::from(char_sorted[i]) * scale,
                sink,
            );
        }
    }
}

/// The parameters of `BlastCompressedAaLookupTable::new` without its backbone.
struct XHeader {
    word_length: usize,
    alphabet: usize,
    reciprocal_alphabet_size: i32,
    backbone_size: usize,
    compress_table: [u8; BLASTAA_SIZE],
    scaled_compress_table: [i32; BLASTAA_SIZE],
}

impl XHeader {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1294-1317
    // The expressions of `BlastCompressedAaLookupTable::new`.
    fn new(word_size: usize) -> Option<Self> {
        let (alphabet, reciprocal_alphabet_size) = compressed_lookup_parameters(word_size)?;
        let compress_table = build_compressed_translation(alphabet)?;
        let scaled_compress_table =
            build_scaled_compress_table(&compress_table, alphabet, word_size);
        let backbone_size = alphabet.checked_pow(word_size as u32)?.checked_add(1)?;
        Some(Self {
            word_length: word_size,
            alphabet,
            reciprocal_alphabet_size,
            backbone_size,
            compress_table,
            scaled_compress_table,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175
/// The loop of `add_location_words`: calls `visit(query_offset, word)` for every query offset that it
/// passes to `add_word_hits`, in order, and stops when `visit` returns `false` (then `false`).
#[inline]
fn x_for_each_offset(
    word_length: usize,
    query: &[u8],
    locations: &[(i32, i32)],
    mut visit: impl FnMut(i32, &[u8]) -> bool,
) -> bool {
    let word_size = word_length as i32;
    for &(left, right) in locations {
        let to = right - word_size + 1;
        for offset in left..=to {
            let start = usize::try_from(offset)
                .expect("NCBI BLAST compressed query offset must be non-negative");
            let end = start + word_length;
            if end <= query.len() && !visit(offset, &query[start..end]) {
                return false;
            }
        }
    }
    true
}

// No NCBI counterpart: the most appends a flat table takes; past it the reference builder runs
// (`TooLarge`, the same table, in NCBI's cells: as many as the words need, each of NCBI's size).
// The bound of each builder is the most its types hold where its peak stays at or below the
// reference table's (6 bytes per append in the cells of 4 offsets, NCBI's 24-byte cell):
// - The count-and-fill builders (`x_flat_of`, `x_clut_par.rs`) hold the record of the appends and
//   the hits together, 8 bytes per append, so they keep the bound `X_APPENDS_LIMIT`: past it the
//   reference table is smaller than their peak. A query offset appends to each cell at most twice
//   (its word and a neighbor), and the bound is tested after each query offset, so the counts and
//   the slices' `u32` offsets stay below `i32::MAX` (`num_used` is an Int4) and the record holds at
//   most the bound plus `2 * backbone_size` appends.
// - The bucket fills (`x_buckets_with`, which frees each block of its record once read, 4 bytes
//   per append, and BLASTX's `x_bx_buckets_with`, 4 bytes of chunks and 2 of `u16` hits) take
//   `X_BUCKET_APPENDS_LIMIT`, as many appends as the slices' `u32` offsets and the chunks' `u32`
//   counts hold: the record plus one query offset's appends (`2 * backbone_size`,
//   `x_max_bucket_appends`) and, in BLASTX's arenas of chunks (one per part, each tested on its
//   own appends after each query offset), their unfilled ends (fewer than `X_BX_CHUNK` entries per
//   bucket of 2^`X_BUCKET_SHIFT` cells, `x_max_bx_bucket_appends`). A
//   cell's count stays below 2^23 there: they take queries of fewer than 2^22 letters
//   (`x_bucket_packs`, `X_U16_LETTERS`), two appends per query offset.
// And a `Vec` of `u32` grows by doubling: a full capacity `c` asks for `2c`, which panics
// ("capacity overflow") when `2c * 4` bytes pass `isize::MAX`, so a 32-bit target (isize::MAX =
// 2^31 - 1) must take the fallback before the record gets there: both bounds are 268,435,455 there,
// and on a 64-bit target `i32::MAX` and `u32::MAX`.
const X_APPENDS_LIMIT: usize = x_appends_limit(i32::MAX as usize);
const X_BUCKET_APPENDS_LIMIT: usize = x_appends_limit(u32::MAX as usize);

// No NCBI counterpart: `types`, or less where the record's doubling would pass `isize::MAX` bytes.
const fn x_appends_limit(types: usize) -> usize {
    let growth = isize::MAX as usize / (2 * core::mem::size_of::<u32>());
    if types < growth {
        types
    } else {
        growth
    }
}

fn x_max_appends(backbone_size: usize) -> usize {
    X_APPENDS_LIMIT.saturating_sub(2 * backbone_size)
}

fn x_max_bucket_appends(backbone_size: usize) -> usize {
    X_BUCKET_APPENDS_LIMIT.saturating_sub(2 * backbone_size)
}

// BLASTX's chunks also hold each bucket's unfilled chunk end.
fn x_max_bx_bucket_appends(backbone_size: usize) -> usize {
    let chunk_ends = backbone_size.div_ceil(1 << X_BUCKET_SHIFT) * (X_BX_CHUNK as usize - 1);
    x_max_bucket_appends(backbone_size).saturating_sub(chunk_ends)
}

/// EXPERIMENT (LOSAT_X_BPCLUT): `try_build_blosum62_compressed_lookup` as a flat table. With
/// LOSAT_X_BPFFILL the bucket fill builds it (the count-and-fill builder where it declines).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
// The builds use `x_try_build_flat_reserving`; the tests build without a count.
#[cfg(test)]
pub(crate) fn x_try_build_flat_compressed_lookup(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
) -> Option<XFlatBuild> {
    x_try_build_flat_reserving(word_size, scaled_threshold, query, locations, 0)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354 (see
// `x_try_build_flat_compressed_lookup`)
/// `x_try_build_flat_compressed_lookup` with `appends`, the most appends the build makes as its
/// caller counted them (0 where it did not): the builders reserve their record of the appends
/// once instead of growing it (the same table).
fn x_try_build_flat_reserving(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    appends: usize,
) -> Option<XFlatBuild> {
    if x_bpffill_on() {
        match x_try_build_flat_by_buckets(word_size, scaled_threshold, query, locations, appends) {
            XBucketBuild::Built(built) => {
                crate::utils::xreach::x_reach!("LOSAT_X_BPFFILL", true);
                return built;
            }
            XBucketBuild::Declined => crate::utils::xreach::x_reach!("LOSAT_X_BPFFILL", false),
        }
    }
    x_try_build_flat_in_chunks(
        word_size,
        scaled_threshold,
        query,
        locations,
        X_COUNT_CHUNK,
        appends,
    )
}

// No NCBI counterpart: how many appends ahead the count pass reads the count of a cell, and the fill
// pass the cursor of a cell and then the slot it points to (cache hints only, `x_prefetch`).
const X_COUNT_AHEAD: usize = 32;
const X_FILL_STARTS_AHEAD: usize = 32;
const X_FILL_HITS_AHEAD: usize = 16;
// The fill reads a cursor for the hits hint after the starts hint has fetched its line.
const _: () = assert!(X_FILL_HITS_AHEAD <= X_FILL_STARTS_AHEAD);

// No NCBI counterpart: how many appends the count pass records before it counts them, so that the
// counts read the cells of recent appends while those are in cache. Scheduling only.
const X_COUNT_CHUNK: usize = 1 << 20;

/// The count pass's state: the cell of each append in order, (query offset, appends) of each query
/// offset with any, and each cell's count of the appends counted so far.
struct XCount {
    targets: XFlatTargets,
    per_offset: Vec<(i32, u32)>,
    counts: Vec<u32>,
    counted: usize,
}

impl XCount {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:787-849 (module header)
    /// Counts the appends recorded since the last call, in order.
    fn count_new(&mut self) {
        let new = &self.targets.entries[self.counted..];
        for (k, &index) in new.iter().enumerate() {
            if let Some(&ahead) = new.get(k + X_COUNT_AHEAD) {
                x_prefetch(self.counts.as_ptr().wrapping_add(ahead as usize));
            }
            self.counts[index as usize] += 1;
        }
        self.counted = self.targets.entries.len();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (the loop, see
// `x_for_each_offset`), :787-849 (the appends, module header), :1182-1242 (`finalize`, below)
// The passes of the module header, the appends counted after each `count_chunk` of them.
fn x_try_build_flat_in_chunks(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    count_chunk: usize,
    appends: usize,
) -> Option<XFlatBuild> {
    x_flat_of(
        Blosum62Compressed,
        word_size,
        scaled_threshold,
        query,
        locations,
        count_chunk,
        appends,
        None,
    )
}

/// `x_try_build_flat_in_chunks` with the words of the search matrix `matrix`
/// (`build_compressed_score_matrix`). `None` also for IDENTITY, whose table NCBI cannot build.
fn x_try_build_flat_of(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    count_chunk: usize,
) -> Option<XFlatBuild> {
    x_flat_of(
        matrix,
        word_size,
        scaled_threshold,
        query,
        locations,
        count_chunk,
        0,
        None,
    )
}

// The body of both builders above, so that BLOSUM62's keeps its constant matrix. `max_appends` is
// the bound on the appends (`None`: `x_max_appends`, the count-and-fill builders' bound; a unit
// test takes smaller ones, as the parallel builder's `XParallelCuts::max_appends`).
#[inline(always)]
fn x_flat_of<S: CompressedScores>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    count_chunk: usize,
    appends: usize,
    max_appends: Option<usize>,
) -> Option<XFlatBuild> {
    let header = XHeader::new(word_size)?;
    let matrix = scores.score_matrix(header.alphabet)?;
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let backbone_size = header.backbone_size;
    let max_appends = max_appends.unwrap_or_else(|| x_max_appends(backbone_size));

    // Count pass, over the segments in order.
    // With `appends` (the caller's count), the record is reserved once; an offset has at most one
    // entry of `per_offset`.
    let count = || -> Result<XCount, XRefused> {
        Ok(XCount {
            targets: XFlatTargets {
                entries: x_try_with_capacity(appends.min(max_appends + 1))?,
                refused: false,
            },
            per_offset: x_try_with_capacity(if appends > 0 { query.len() } else { 0 })?,
            // One more entry: the counts become the slices' starts.
            counts: x_try_zeroed(backbone_size + 1)?,
            counted: 0,
        })
    };
    let Ok(mut st) = count() else {
        return Some(XFlatBuild::OutOfMemory);
    };
    let completed = x_for_each_offset(word_size, query, locations, |offset, word| {
        let before = st.targets.entries.len();
        words.for_each_word(word, &mut st.targets);
        let appends = st.targets.entries.len() - before;
        if appends != 0 && !x_try_push(&mut st.per_offset, (offset, appends as u32)) {
            st.targets.refused = true;
        }
        if st.targets.entries.len() > max_appends || st.targets.refused {
            return false;
        }
        if st.targets.entries.len() - st.counted >= count_chunk {
            st.count_new();
        }
        true
    });
    if !completed {
        return Some(if st.targets.refused {
            XFlatBuild::OutOfMemory
        } else {
            XFlatBuild::TooLarge
        });
    }
    st.count_new();
    let XCount {
        targets: XFlatTargets {
            entries: targets, ..
        },
        per_offset,
        counts: mut starts,
        ..
    } = st;

    // Layout.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1197-1235
    // The statements of `finalize` on the counts (`num_used`); then each cell's start (the sum of the
    // counts before it) goes to the entry after the cell's, where the fill pass uses it as the cell's
    // cursor, and the first entry becomes 0.
    let nonempty_count = starts[..backbone_size]
        .iter()
        .filter(|&&count| count > 0)
        .count();
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    let Ok(mut pv) = x_try_zeroed::<u32>((backbone_size >> pv_array_bts) + 1) else {
        return Some(XFlatBuild::OutOfMemory);
    };
    let mut longest_chain = 0i32;
    // The cells whose scan order is not the order of their appends (more than 5 offsets).
    let mut overflowed: Vec<u32> = Vec::new();
    let mut total = 0u32;
    // Entry `index + 1` holds cell `index + 1`'s count until cell `index`'s start replaces it.
    let mut count = std::mem::take(&mut starts[0]);
    for index in 0..backbone_size {
        let next = std::mem::replace(&mut starts[index + 1], total);
        if count > 0 {
            compressed_pv_set(&mut pv, index, pv_array_bts);
            longest_chain = longest_chain.max(count as i32);
            if count > COMPRESSED_HITS_PER_BACKBONE_CELL as u32 + 1
                && !x_try_push(&mut overflowed, index as u32)
            {
                return Some(XFlatBuild::OutOfMemory);
            }
        }
        total += count;
        count = next;
    }

    // Fill pass: the appends again in order, each at the next slot of its cell (the cursor of cell
    // `index` is entry `index + 1`), so each cell holds o_0..o_{n-1}; a cursor ends at the next cell's
    // start, so then entry `index` is cell `index`'s start and the last entry the number of hits. Then
    // each cell of more than 5 offsets puts o_k at `x_emission_position(k, n)` (cells of 5 or fewer:
    // position k).
    let Ok(mut hits) = x_try_zeroed::<i32>(total as usize) else {
        return Some(XFlatBuild::OutOfMemory);
    };
    let mut at = 0usize;
    for &(query_offset, appends) in &per_offset {
        let end = at + appends as usize;
        for (k, &index) in targets[at..end].iter().enumerate() {
            if let Some(&ahead) = targets.get(at + k + X_FILL_STARTS_AHEAD) {
                x_prefetch(starts.as_ptr().wrapping_add(ahead as usize + 1));
            }
            if let Some(&near) = targets.get(at + k + X_FILL_HITS_AHEAD) {
                if let Some(&slot) = starts.get(near as usize + 1) {
                    x_prefetch(hits.as_ptr().wrapping_add(slot as usize));
                }
            }
            let cursor = &mut starts[index as usize + 1];
            hits[*cursor as usize] = query_offset;
            *cursor += 1;
        }
        at = end;
    }
    drop(targets);
    drop(per_offset);
    for &index in &overflowed {
        let index = index as usize;
        x_to_scan_order(&mut hits[starts[index] as usize..starts[index + 1] as usize]);
    }

    Some(XFlatBuild::Table(XFlatCompressedLookup {
        word_length: header.word_length as i32,
        compressed_alphabet_size: header.alphabet as i32,
        reciprocal_alphabet_size: header.reciprocal_alphabet_size,
        longest_chain,
        pv,
        pv_array_bts: pv_array_bts as i32,
        scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
        starts,
        hits,
    }))
}

// No NCBI counterpart: reads the LOSAT_X_BPFFILL switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPFFILL): a strict-set switch, on unless it is `0`: the builder of the
/// flat table fills it by buckets of cells (`x_try_build_flat_by_buckets`, `x_bp_buckets_in_pool`).
pub(crate) fn x_bpffill_on() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPFFILL"))
}

// No NCBI counterpart: the width of the bucket fill's buckets (LOSAT_X_BPFFILL), 2^10 cells: a
// bucket's counts and cursors (4 KiB) stay in L1 and the partition writes 742 streams for word
// size 5 (2^8 to 2^14 timed the same or slower, v4-BPF K2-2). Scheduling only.
const X_BUCKET_SHIFT: u32 = 10;

/// The cells of a bucket.
const X_BUCKET_CELLS: usize = 1 << X_BUCKET_SHIFT;

// No NCBI counterpart: scheduling only.
/// A bucket's counts or cursors, one per cell: indexed by a cell's index in its bucket
/// (`index & (X_BUCKET_CELLS - 1)`), which the type's length bounds, so the bucket fills' loops
/// test no bound.
type XCellSlots = [u32; X_BUCKET_CELLS];

// No NCBI counterpart: the bucket fill's partition (`x_buckets_with`), scheduling only.
/// Per bucket of `X_BUCKET_CELLS` cells: the first slot of its appends (`records`, the blocks of
/// cell indices in order) after those of the buckets before, and one entry more (all the appends).
/// Out of line, so that its loop keeps its registers.
#[inline(never)]
fn x_bucket_starts<'a>(records: impl Iterator<Item = &'a [u32]>, buckets: usize) -> Vec<u32> {
    let mut starts = vec![0u32; buckets + 1];
    let counts = &mut starts[1..];
    let counts_ptr = counts.as_mut_ptr();
    for block in records {
        let mut chunks = block.chunks_exact(4);
        for chunk in &mut chunks {
            let b0 = (chunk[0] >> X_BUCKET_SHIFT) as usize;
            let b1 = (chunk[1] >> X_BUCKET_SHIFT) as usize;
            let b2 = (chunk[2] >> X_BUCKET_SHIFT) as usize;
            let b3 = (chunk[3] >> X_BUCKET_SHIFT) as usize;
            debug_assert!(b0 < buckets && b1 < buckets && b2 < buckets && b3 < buckets);
            // SAFETY: every recorded cell index in `XRecord` is strictly below `wave_cells <=
            // (buckets << X_BUCKET_SHIFT)`, so `index >> X_BUCKET_SHIFT < buckets == counts.len()`:
            // `XWords::for_each_word` emits indices below A^w < backbone cells, and
            // `for_each_word_from` below (letters.end - letters.start) * A^(w-1) <= the wave's
            // cells; callers pass the buckets of the wave whose letters made the records.
            unsafe {
                *counts_ptr.add(b0) += 1;
                *counts_ptr.add(b1) += 1;
                *counts_ptr.add(b2) += 1;
                *counts_ptr.add(b3) += 1;
            }
        }
        for &index in chunks.remainder() {
            let b = (index >> X_BUCKET_SHIFT) as usize;
            debug_assert!(b < buckets);
            // SAFETY: same bound as above.
            unsafe { *counts_ptr.add(b) += 1 };
        }
    }
    for b in 0..buckets {
        starts[b + 1] += starts[b];
    }
    starts
}

// No NCBI counterpart: memory only (line RG item X-bxmem); it changes no value NCBI computes.
/// The entries of a block of `XRecord`, on every platform: more than glibc's largest dynamic mmap
/// threshold (`x_mapped_record_entries`).
const X_RECORD_BLOCK: usize = X_MAPPED_BYTES / std::mem::size_of::<u32>();

// No NCBI counterpart: memory only (line RG item X-bxmem-r); it changes no value NCBI computes.
/// Returns to the system the pages of `buffer` between entries `from` and `to` that lie whole inside, where
/// `buffer` is a block glibc maps (`x_is_mapped`); their entries are never read again. glibc frees
/// a mapped block only whole, and a record's first block (up to `X_MAPPED_BYTES`) is the whole record
/// of a worker at the sizes of most builds, so without this the partition holds its record and the
/// hits it writes from it at once (two appends of 4 bytes each, not one). Elsewhere (another allocator,
/// a block in an arena) nothing is returned. Returns the entries from which the pages are returned.
fn x_release_pages<T>(buffer: &Vec<T>, from: usize, to: usize) -> usize {
    x_release_raw::<T>(buffer.as_ptr() as usize, buffer.capacity(), from, to)
}

// No NCBI counterpart: memory only (`x_release_pages`).
/// `x_release_pages` on the buffer at address `base` of `capacity` entries (a record block read by
/// the partition's run items, `XReadBlock`).
fn x_release_raw<T>(base: usize, capacity: usize, from: usize, to: usize) -> usize {
    let size = std::mem::size_of::<T>();
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        let to = to.min(capacity);
        if !crate::utils::x_mapped::x_is_mapped(capacity * size) || from >= to {
            return from;
        }
        let page = rustix::param::page_size();
        let start = (base + from * size).next_multiple_of(page);
        let end = (base + to * size) / page * page;
        if end > start {
            #[cfg(test)]
            X_PAGES_RETURNED.with(|log| log.borrow_mut().push((start, end)));
            // SAFETY: the range lies inside `buffer`, an allocation of this process, and no entry
            // in it is read or written again, by the caller or any other thread: other tasks may
            // read other entries of the same allocation meanwhile (the blocks of BLASTX's bucket
            // fill, `XBxChunkStore::release_group`), through references that cover only those
            // entries (`XBxChunkStore::entries`); MADV_DONTNEED on private anonymous memory only
            // drops its pages, which read as zeros if they are touched again.
            let _ = unsafe {
                rustix::mm::madvise(
                    start as *mut std::ffi::c_void,
                    end - start,
                    rustix::mm::Advice::LinuxDontNeed,
                )
            };
        }
        (start - base).div_ceil(size)
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        let _ = (base, capacity, size, to);
        from
    }
}

// No NCBI counterpart: memory only (line RG item X-bxmem-r); it changes no value NCBI computes.
/// A record block (`XRecord`) with room for `cap` entries, its pages faulted one by one, not as
/// transparent huge pages (`x_no_huge_pages`); `XRefused` where the allocator refuses the room
/// (item X-wasmcell of line RG-X).
fn x_record_block(cap: usize) -> Result<Vec<u32>, XRefused> {
    let block = x_try_with_capacity(cap)?;
    x_no_huge_pages(&block);
    Ok(block)
}

// No NCBI counterpart: a test's hook, which `x_no_huge_pages` calls on its thread each time a
// step asks for the advice, so that a test can pin which steps ask and that they hold no lock as
// they do.
#[cfg(test)]
thread_local! {
    static X_ADVICE_HOOK: std::cell::RefCell<Option<Box<dyn Fn()>>> =
        const { std::cell::RefCell::new(None) };
}

// No NCBI counterpart: memory only (line RG item X-bxmem-r); it changes no value NCBI computes.
/// Asks the system (`x_mapped::x_advise_block_no_huge_pages`) to fault the pages of `buffer`, a
/// record block or a slab of a bucket fill's arena glibc maps (`x_is_mapped`), one by one and not as
/// transparent huge pages of 2 MiB; elsewhere (another allocator, a smaller block) nothing is
/// asked. The advice covers the block's whole mapping, so that a growth of a block glibc maps alone
/// (`XRecord::grow`) stays glibc's `mremap` and not a copy. A worker fills
/// its last record block only in part and the partition returns a block's pages as it reads them
/// (`x_release_pages`): with huge pages, each block would hold up to 2 MiB that no entry uses (at
/// 16 threads some 50 worker records, up to ~90 MiB beside the table the records are written into)
/// and each return would split one. The advice changes how the pages are faulted, never what they
/// hold. The advice is a system call that takes the process's `mmap_lock` for writing, so it waits
/// for any page return another thread makes (as the give of the last block's table does while
/// Pass 1 starts): a record block is given it once, when it is mapped or grown, and a kept one is
/// taken back without it (`XSegmentPool`).
fn x_no_huge_pages<T>(buffer: &Vec<T>) {
    #[cfg(test)]
    X_ADVICE_HOOK.with_borrow(|hook| {
        if let Some(hook) = hook {
            hook();
        }
    });
    let bytes = buffer.capacity() * std::mem::size_of::<T>();
    if crate::utils::x_mapped::x_is_mapped(bytes) {
        crate::utils::x_mapped::x_advise_block_no_huge_pages(buffer.as_ptr().cast(), bytes);
    }
}

// No NCBI counterpart: the room a refused record writes over (item X-wasmcell of line RG-X).
/// The most entries an `XSink` call makes: `many`'s row of `BLASTAA_SIZE` letters or `many_coded`'s
/// group of `X_PAIR_GROUP` pairs (`XRecord::void_room`).
const X_SINK_MOST: usize = if BLASTAA_SIZE > X_PAIR_GROUP {
    BLASTAA_SIZE
} else {
    X_PAIR_GROUP
};

// No NCBI counterpart: memory only (line RG item X-wasmcell). The least room of a record's first
// block: at least a sink call's (`X_SINK_MOST`, the room `void_room` writes over) and a power of
// two, so that a record whose first room is 0 (a wasm build: the caller's count, not a mapped
// block) grows 32, 64, 128, ... entries, dev's powers of two from 32 on (`XRecord::grow`), and not
// 28, 56, 112, ... (0.875 to 1.75 times dev's capacity). Where the first room is not 0 (a 64-bit
// glibc build maps a whole block) the floor changes nothing.
const X_RECORD_FIRST_FLOOR: usize = X_SINK_MOST.next_power_of_two();
const _: () = assert!(
    X_RECORD_FIRST_FLOOR.is_power_of_two() && X_RECORD_FIRST_FLOOR >= X_SINK_MOST,
    "the first block's floor is a power of two that holds a sink call"
);

// No NCBI counterpart: memory only (line RG item X-bxmem); it changes no value NCBI computes.
/// The record of the bucket fill's appends (`x_buckets_with`), in blocks of `BLOCK` entries, each
/// its own allocation: the first is allocated for the entries its builder gives it (a whole block
/// where glibc maps one, `x_mapped_record_entries`; elsewhere the caller's count) and grows as a
/// vector up to `BLOCK` entries past them, the others are allocated whole, `BLOCK` entries each,
/// the last one too (the pages of a block's capacity that no entry reaches are never touched, so
/// they are not resident), so that a block is never copied and no block smaller than the others can
/// move glibc's mmap threshold when it is freed. The partition reads it by runs, each from its last
/// entry to its first (`XReadRecord`), returns each page once all its entries are read, and frees
/// each block but the first once the record is read, so that the record left and the hits written
/// hold one append each (4 bytes). glibc unmaps a freed block of
/// `X_RECORD_BLOCK` entries (and its free leaves the mmap threshold as it is); other allocators
/// return large blocks on their own; a wasm memory keeps them. A unit test takes smaller blocks.
struct XRecord<const BLOCK: usize = X_RECORD_BLOCK> {
    /// The blocks before the last, in order.
    full: Vec<Vec<u32>>,
    /// The last block, which the appends are made to (and the partition reads first).
    last: Vec<u32>,
    /// Emptied blocks kept between waves so later waves reuse already-faulted pages without
    /// unmapping and remapping them.
    kept_blocks: Vec<Vec<u32>>,
    /// The entries of `full`.
    before: usize,
    /// After the partition's read (`read_end`): the entry of the first block from which its pages
    /// went back to the system (`XReadPages`); `usize::MAX`: none.
    released_from: usize,
    /// The allocator refused a block's room (`XRefused`): the record is void. Later appends are
    /// written over its own room (`void_room`) and never read; its run stops
    /// (`XRunAppendState::record_offset`, `finish`) and the build ends out of memory.
    refused: bool,
    /// The entries of `last`, from its start, whose pages were resident when the record took it
    /// (a kept first block's extent, `from_first`; a kept block's capacity, `grow`; 0 for a new
    /// one): the record writes them without paying (`pay`).
    resident: usize,
    /// The entries of `last` below which every fresh page written is paid for (`pay`).
    paid_to: usize,
    /// Entries written to blocks before `last` and not yet paid for (`grow`).
    owed: usize,
    /// After the partition's read (`read_end`): the entries the first block held (`usize::MAX`:
    /// not read).
    top: usize,
}

// No NCBI counterpart: a test's count of the blocks the partition has freed (`XRecord::read_end`), on
// the thread that ended the record, so that a test can pin that `x_buckets_with` frees them.
#[cfg(test)]
thread_local! {
    static X_RECORD_BLOCKS_FREED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// No NCBI counterpart: a test's log of the moves (address from, to) of records' first blocks as
// they grow (`XRecord::grow`), in the order they were made, on every thread, while a test holds it
// (`Some`), so that a test can follow a kept first block (`XSegmentPool::keep_records`) through the
// moves of its growth. A first block grows from the caller's count, and its allocator may move it,
// where no whole block is mapped first (`x_mapped_record_entries` 0: every allocator but 64-bit
// glibc's, `X_TEST_UNMAPPED`).
#[cfg(test)]
static X_FIRST_BLOCK_MOVES: Mutex<Option<Vec<(usize, usize)>>> = Mutex::new(None);

// No NCBI counterpart: a growth of a record's first block that `X_FIRST_BLOCK_MOVES` logs.
/// The log, locked from before the growth to after its entry (so that a block the allocator places
/// later where this one was logs its moves after this one's), and the block's address before it.
#[cfg(test)]
struct XFirstMove(
    std::sync::MutexGuard<'static, Option<Vec<(usize, usize)>>>,
    usize,
);

#[cfg(test)]
impl XFirstMove {
    fn start(first: &[u32]) -> Self {
        Self(x_lock(&X_FIRST_BLOCK_MOVES), first.as_ptr() as usize)
    }

    /// Logs the move, if the block moved and a test holds the log.
    fn end(self, first: &[u32]) {
        let Self(mut log, from) = self;
        let to = first.as_ptr() as usize;
        if let Some(moves) = log.as_mut().filter(|_| to != from) {
            moves.push((from, to));
        }
    }
}

// No NCBI counterpart: a test's log of the page ranges (address from, to) returned to the system
// (`x_release_raw`), on the thread that returned them, so that a test can pin that each record page
// goes back once, after all its entries are read.
#[cfg(all(test, target_os = "linux", target_env = "gnu"))]
thread_local! {
    static X_PAGES_RETURNED: std::cell::RefCell<Vec<(usize, usize)>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

// No NCBI counterpart: a test's count of the appends that the runs of a bucket fill
// (`x_buckets_with`, `x_bx_buckets_with`) had made when it returned `TooLarge` (0: none since the
// test took it), on the thread that called it, so that a test can pin where the runs stop before the
// build's end.
#[cfg(test)]
thread_local! {
    static X_APPENDS_AT_TOO_LARGE: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// No NCBI counterpart: records `record_pool.len()` when the final partition pass starts (`!KEEP`),
// so a unit test can pin that `x_buckets_waves` empties `record_pool` before the last partition.
#[cfg(test)]
thread_local! {
    static X_LAST_PARTITION_POOL_LEN: std::cell::Cell<usize> =
        const { std::cell::Cell::new(usize::MAX) };
}

impl<const BLOCK: usize> XRecord<BLOCK> {
    /// An empty record whose first block holds `first` entries (at most `BLOCK`, at least
    /// `X_RECORD_FIRST_FLOOR`, a sink call's room `X_SINK_MOST` rounded up to a power of two)
    /// before it grows; `refused` where the allocator refuses that block (its run then makes no
    /// appends, `record_offset`).
    fn new(first: usize) -> Self {
        let room = first.min(BLOCK).max(X_RECORD_FIRST_FLOOR.min(BLOCK));
        let (last, refused) = match x_record_block(room) {
            Ok(last) => (last, false),
            Err(XRefused) => (Vec::new(), true),
        };
        Self {
            full: Vec::new(),
            last,
            kept_blocks: Vec::new(),
            before: 0,
            released_from: usize::MAX,
            refused,
            resident: 0,
            paid_to: 0,
            owed: 0,
            top: usize::MAX,
        }
    }

    /// An empty record reusing a kept first block (`XSegmentPool::take_all`), which already has
    /// the advice of `x_no_huge_pages`: the take makes no system call. The entries below its extent
    /// (`XFirst`) are resident: the record writes them before it faults (and pays for) fresh ones.
    fn from_first((mut first, extent): XFirst) -> Self {
        let resident = extent.min(first.capacity());
        first.clear();
        Self {
            full: Vec::new(),
            last: first,
            kept_blocks: Vec::new(),
            before: 0,
            released_from: usize::MAX,
            refused: false,
            resident,
            paid_to: resident,
            owed: 0,
            top: usize::MAX,
        }
    }

    /// Pays for the fresh pages written since the last payment (`XDeadHits::pay`: one page of the
    /// lent hits returned per page faulted) once `X_PAY_ENTRIES` of them are written: one compare
    /// per query offset (`XRunAppendState::record_offset`, `x_record_capped_batch`).
    #[inline(always)]
    fn pay(&mut self, dead: Option<&XDeadHits>) {
        if self.last.len() + self.owed >= self.paid_to + X_PAY_ENTRIES {
            self.pay_rest(dead);
        }
    }

    /// Pays for every fresh page written since the last payment (Pass 1's end,
    /// `x_pass1_close_block`). With no lend (`XDeadHits`: before the give, or none) nothing is
    /// paid: the pages written are not paid for later.
    #[cold]
    #[inline(never)]
    fn pay_rest(&mut self, dead: Option<&XDeadHits>) {
        let len = self.last.len();
        let fresh = len.saturating_sub(self.paid_to) + self.owed;
        if let Some(dead) = dead {
            dead.pay(fresh * std::mem::size_of::<u32>());
        }
        self.paid_to = self.paid_to.max(len);
        self.owed = 0;
    }

    fn len(&self) -> usize {
        self.before + self.last.len()
    }

    /// Position in the record before a run appends to it (`blocks_from`).
    fn mark(&self) -> (usize, usize) {
        (self.full.len(), self.last.len())
    }

    /// The blocks, in order.
    fn blocks(&self) -> impl Iterator<Item = &[u32]> {
        self.full
            .iter()
            .map(Vec::as_slice)
            .chain(std::iter::once(self.last.as_slice()))
    }

    /// The slices of entries appended since `mark` (`(full_idx, last_len)`), in order.
    fn blocks_from(&self, (full_idx, last_len): (usize, usize)) -> impl Iterator<Item = &[u32]> {
        debug_assert!(!self.refused, "a refused record is void (`void_room`)");
        let (first, middle, tail) = if full_idx == self.full.len() {
            (&self.last[last_len..], &[][..], None)
        } else {
            (
                &self.full[full_idx][last_len..],
                &self.full[full_idx + 1..],
                Some(self.last.as_slice()),
            )
        };
        std::iter::once(first)
            .chain(middle.iter().map(Vec::as_slice))
            .chain(tail)
    }

    /// The slices of entries `start..end` (in the record's order), in order: the part of each block
    /// the range covers (a carried run of `x_clut_block.rs`'s `XCarriedRecord`).
    fn blocks_range(&self, start: usize, end: usize) -> impl Iterator<Item = &[u32]> {
        let mut block_end = 0usize;
        self.blocks().filter_map(move |block| {
            let block_start = block_end;
            block_end += block.len();
            let (from, to) = (start.max(block_start), end.min(block_end));
            (from < to).then(|| &block[from - block_start..to - block_start])
        })
    }

    /// Drops any emptied blocks kept from earlier waves.
    fn drop_kept_blocks(&mut self) {
        self.kept_blocks.clear();
        self.kept_blocks.shrink_to_fit();
    }

    /// The room of `n` more entries in the last block: one check per neighbour list.
    #[inline(always)]
    fn spare(&mut self, n: usize) -> &mut [std::mem::MaybeUninit<u32>] {
        if self.last.capacity() - self.last.len() < n {
            self.more(n);
        }
        self.last.spare_capacity_mut()
    }

    /// The room of `n` more entries: the first block grown (up to `BLOCK` entries), or a new block
    /// (taken from `kept_blocks` when one with room is kept from an earlier wave). Where the
    /// allocator refuses it (or refused one before), `refused` is set and the room is the record's
    /// own (`void_room`): the sinks write on as with room, so that the neighbour loops test no
    /// refusal, and the run stops at its next offset (`XRunAppendState::record_offset`).
    #[cold]
    #[inline(never)]
    fn more(&mut self, n: usize) {
        if self.refused || self.grow(n).is_err() {
            self.refused = true;
            self.void_room(n);
        }
    }

    /// `more`'s growth, or `XRefused` with the record's entries unchanged.
    fn grow(&mut self, n: usize) -> Result<(), XRefused> {
        let len = self.last.len();
        if self.full.is_empty() && len + n <= BLOCK {
            let grown = (2 * self.last.capacity()).max(len + n).max(8).min(BLOCK);
            #[cfg(test)]
            let moving = XFirstMove::start(&self.last);
            x_try_reserve_exact(&mut self.last, grown - len)?;
            #[cfg(test)]
            moving.end(&self.last);
            x_no_huge_pages(&self.last);
            return Ok(());
        }
        // The room of the last block's entry in `full` (one per block: it grows with the hits).
        x_try_reserve(&mut self.full, 1)?;
        let need = BLOCK.max(n);
        // A kept block was written to (about) its capacity before the wave that read it
        // (`read_end::<true>`); a new block's pages are all fresh.
        let (next, resident) = match self.kept_blocks.pop() {
            Some(mut reused) if reused.capacity() >= need => {
                reused.clear();
                let resident = reused.capacity();
                (reused, resident)
            }
            _ => (x_record_block(need)?, 0),
        };
        // The fresh entries of the block left that are not paid for yet are owed (`pay`).
        self.owed += len.saturating_sub(self.paid_to);
        self.resident = resident;
        self.paid_to = resident;
        let block = std::mem::replace(&mut self.last, next);
        self.before += block.len();
        self.full.push(block);
        Ok(())
    }

    /// The room of `n` entries in a refused record, without an allocation: its last block's
    /// entries are dropped and written over. The record is void: its run stops, the build ends out
    /// of memory and reads none of it (`blocks_from`, `x_buckets_partition_wave`); `before` takes the dropped
    /// entries so that `len` still counts every append (`record_offset`).
    fn void_room(&mut self, n: usize) {
        self.before += self.last.len();
        self.last.clear();
        if self.last.capacity() < n {
            // `new` gave the first block `X_RECORD_FIRST_FLOOR` entries and later blocks hold
            // `BLOCK`; `from_first` a kept segment cut to its entries (`XSegmentPool::keep`, at
            // least one). So a unit test's record of fewer entries per block, a record refused
            // when made (which makes no appends) and one on a kept segment shorter than a sink
            // call's room are short of it: this room is at most `X_SINK_MOST` entries.
            self.last.reserve_exact(n);
        }
    }

    /// Before the partition's run items read the record (`XReadRecord::new`): unless `KEEP`, returns
    /// the pages of the last block past its entries, which hold none of them (an earlier block's
    /// records wrote them, below `resident`, or none did; those resident pay their share of
    /// `debt`); gives each block's place, address, entries and capacity, in order
    /// (`XReadBlock`), and the entries of the first block.
    fn read_start<const KEEP: bool>(
        &mut self,
        debt: Option<&XHitsDebt>,
    ) -> (Vec<XReadBlock>, usize) {
        debug_assert!(!self.refused, "a refused record is void (`void_room`)");
        if !KEEP {
            let top = self.last.len();
            let _ = XHitsDebt::claim(
                debt,
                self.resident.saturating_sub(top) * std::mem::size_of::<u32>(),
            );
            let _ = x_release_pages(&self.last, top, usize::MAX);
        }
        let mut start = 0;
        let blocks = self
            .full
            .iter()
            .chain(std::iter::once(&self.last))
            .map(|block| {
                let read = XReadBlock::new(start, block);
                start += block.len();
                read
            })
            .collect();
        let first = self.full.first().unwrap_or(&self.last).len();
        (blocks, first)
    }

    /// After the partition's run items read the whole record (`x_read_record_end`). `KEEP`: every
    /// block emptied, those after the first into `kept_blocks` (the last first), which the next
    /// wave's records take back (`grow`); else every block but the first freed, and the first left
    /// with the entries it held (`first`) as read, its pages returned from `released` up
    /// (`into_first`'s extent).
    fn read_end<const KEEP: bool>(&mut self, first: usize, released: usize) {
        let mut blocks = std::mem::take(&mut self.full);
        if blocks.is_empty() {
            if KEEP {
                self.last.clear();
            }
        } else {
            blocks.push(std::mem::take(&mut self.last));
            let mut rest = blocks.split_off(1);
            self.last = blocks.pop().expect("the first block");
            if KEEP {
                self.last.clear();
                while let Some(mut block) = rest.pop() {
                    block.clear();
                    let _ = x_try_push(&mut self.kept_blocks, block);
                }
            } else {
                #[cfg(test)]
                X_RECORD_BLOCKS_FREED.with(|freed| freed.set(freed.get() + rest.len()));
                drop(rest);
            }
        }
        self.before = 0;
        if KEEP {
            self.released_from = usize::MAX;
        } else {
            self.top = first;
            self.resident = first;
            self.released_from = released;
        }
    }

    /// The first block, emptied (the blocks after it and any kept spares are freed), with its
    /// extent (`XFirst`): the entries from its start written whose pages are still resident.
    fn into_first(self) -> XFirst {
        if let Some(mut first) = self.full.into_iter().next() {
            // Not read: a full block was written whole.
            let extent = first.len();
            first.clear();
            return (first, extent);
        }
        let mut first = self.last;
        let extent = if self.top == usize::MAX {
            // Not read by the partition (`read_end::<false>`): written below its length, and
            // resident below the extent it was taken with.
            self.resident.max(first.len())
        } else {
            // Read: the pages from `released_from` up were returned (`XReadPages`); pages above
            // it that the debt left resident are not counted (`XReadRecord`).
            self.released_from.min(self.top)
        };
        first.clear();
        let extent = extent.min(first.capacity());
        (first, extent)
    }
}

// No NCBI counterpart: memory only (line RG-X 85, the partition's run items); it changes no value
// NCBI computes.
/// The bytes of a page (`XReadBlock`'s counts): the system's where `x_release_pages` returns pages.
fn x_read_page_bytes() -> usize {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        rustix::param::page_size()
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        4096
    }
}

// No NCBI counterpart: memory only (line RG-X 85); it changes no value NCBI computes.
/// One block of a record read by the partition's run items (`x_buckets_partition_wave`): its first
/// entry's place in the record, address, entries and capacity, and per page of its entries the
/// entries not read yet. The item that reads a page's last entry returns the page (`XReadPages`),
/// so that a record's pages go back as they are read whichever item reads them.
struct XReadBlock {
    start: usize,
    addr: usize,
    len: usize,
    cap: usize,
    /// The page of entry 0 (address / page bytes).
    page0: usize,
    unread: Vec<std::sync::atomic::AtomicU32>,
}

impl XReadBlock {
    fn new(start: usize, block: &Vec<u32>) -> Self {
        const SIZE: usize = std::mem::size_of::<u32>();
        let page = x_read_page_bytes();
        let addr = block.as_ptr() as usize;
        let len = block.len();
        let page0 = addr / page;
        let pages = if len == 0 {
            0
        } else {
            (addr + len * SIZE - 1) / page - page0 + 1
        };
        let unread = (0..pages)
            .map(|p| {
                let (lo, hi) = Self::span(addr, page, p);
                std::sync::atomic::AtomicU32::new((hi.min(len) - lo) as u32)
            })
            .collect();
        Self {
            start,
            addr,
            len,
            cap: block.capacity(),
            page0,
            unread,
        }
    }

    /// The entries `lo..hi` of page `p` of the block at `addr` (`hi` may pass its entries).
    fn span(addr: usize, page: usize, p: usize) -> (usize, usize) {
        const SIZE: usize = std::mem::size_of::<u32>();
        let base = (addr / page + p) * page;
        (
            base.saturating_sub(addr) / SIZE,
            (base + page - addr) / SIZE,
        )
    }

    /// The page of entry `i`.
    fn page_of(&self, i: usize, page: usize) -> usize {
        (self.addr + i * std::mem::size_of::<u32>()) / page - self.page0
    }
}

// No NCBI counterpart: memory only (line RG-X 85); it changes no value NCBI computes.
/// One run item's page accounting (`x_buckets_partition_wave`): the entries it read on the page it
/// reads (block, page, count), and the pages whose last entry it read and has not returned yet
/// (block, pages `lo..hi`), returned once they span `X_PAY_ENTRIES` entries, at a page not next to
/// them, or at the item's end (`finish`).
struct XReadPages<'a> {
    blocks: &'a [XReadBlock],
    page: usize,
    debt: Option<&'a XHitsDebt>,
    /// The lowest entry of the record's first block from which its pages were returned.
    first_released: &'a std::sync::atomic::AtomicUsize,
    at: Option<(usize, usize, u32)>,
    free: Option<(usize, usize, usize)>,
}

impl<'a> XReadPages<'a> {
    /// Entries `lo..hi` of block `b` were read (in descending order of pages over the item).
    #[inline(always)]
    fn read(&mut self, b: usize, lo: usize, hi: usize) {
        let blocks = self.blocks;
        let block = &blocks[b];
        let mut p = block.page_of(hi - 1, self.page);
        let mut hi = hi;
        loop {
            let (page_lo, _) = XReadBlock::span(block.addr, self.page, p);
            let from = page_lo.max(lo);
            let n = (hi - from) as u32;
            match self.at {
                Some((at_b, at_p, count)) if at_b == b && at_p == p => {
                    self.at = Some((b, p, count + n));
                }
                _ => {
                    self.flush_page();
                    self.at = Some((b, p, n));
                }
            }
            if from == lo {
                break;
            }
            hi = from;
            p -= 1;
        }
    }

    /// Counts the entries read on the current page; returns the page once all of them are read.
    #[inline(never)]
    fn flush_page(&mut self) {
        let Some((b, p, count)) = self.at.take() else {
            return;
        };
        let left = self.blocks[b].unread[p].fetch_sub(count, Ordering::AcqRel);
        debug_assert!(left >= count, "a page's entries read once");
        if left != count {
            return;
        }
        match self.free {
            Some((free_b, lo, hi)) if free_b == b && lo == p + 1 => self.free = Some((b, p, hi)),
            _ => {
                self.release();
                self.free = Some((b, p, p + 1));
            }
        }
        if let Some((_, lo, hi)) = self.free {
            if (hi - lo) * self.page >= X_PAY_ENTRIES * std::mem::size_of::<u32>() {
                self.release();
            }
        }
    }

    /// Returns the pages read (`free`): those of a block after the first all (the block is freed
    /// once the record is read, `read_end`; they pay their share of `debt`), those of the first as
    /// many as `debt` claims, from the top of the range, so that the rest stay resident for the
    /// next block's records (`into_first`, `first_released`).
    fn release(&mut self) {
        const SIZE: usize = std::mem::size_of::<u32>();
        let Some((b, lo, hi)) = self.free.take() else {
            return;
        };
        let blocks = self.blocks;
        let block = &blocks[b];
        let from = XReadBlock::span(block.addr, self.page, lo).0;
        let to = XReadBlock::span(block.addr, self.page, hi - 1)
            .1
            .min(block.cap);
        let claimed = XHitsDebt::claim(self.debt, (to - from) * SIZE) / SIZE;
        if b == 0 {
            if claimed == 0 {
                return;
            }
            let from = x_release_raw::<u32>(block.addr, block.cap, to - claimed, to).min(to);
            self.first_released.fetch_min(from, Ordering::Relaxed);
        } else {
            let _ = x_release_raw::<u32>(block.addr, block.cap, from, to);
        }
    }

    /// The item's end: counts its last page and returns the pages left.
    fn finish(&mut self) {
        self.flush_page();
        self.release();
    }
}

// No NCBI counterpart: the count pass's record of the appends, in blocks.
impl<const BLOCK: usize> XSink for XRecord<BLOCK> {
    #[inline(always)]
    fn one(&mut self, index: u32) {
        self.spare(1)[0].write(index);
        // SAFETY: the entry past the length is written above, within the capacity (`spare`).
        unsafe { self.last.set_len(self.last.len() + 1) };
    }

    #[inline(always)]
    fn many(&mut self, partial: u32, last: &[u32]) {
        for (to, &letter) in self.spare(last.len()).iter_mut().zip(last) {
            to.write(partial + letter);
        }
        // SAFETY: the `last.len()` entries past the length are written above, within the capacity
        // (`spare` holds at least as many).
        unsafe { self.last.set_len(self.last.len() + last.len()) };
    }

    #[inline(always)]
    fn many_coded(&mut self, partial: u32, scale: u32, codes: &[u8]) {
        for (to, &code) in self.spare(codes.len()).iter_mut().zip(codes) {
            to.write(partial + u32::from(code) * scale);
        }
        // SAFETY: as `many`'s.
        unsafe { self.last.set_len(self.last.len() + codes.len()) };
    }
}

// No NCBI counterpart: whether a query of `letters` letters fits the bucket fill's packed append,
// the query offset above the cell's index in its bucket (offsets below 2^(32 - X_BUCKET_SHIFT)).
fn x_bucket_packs(letters: usize) -> bool {
    usize::BITS - letters.leading_zeros() + X_BUCKET_SHIFT <= u32::BITS
}

/// What the bucket fill made.
#[expect(
    clippy::large_enum_variant,
    reason = "boxing a variant changes the layout and the memory; that needs an RSS and time measurement"
)]
enum XBucketBuild<H: XQueryOffset = i32> {
    /// `x_try_build_flat_in_chunks`' outcome: its table, its `TooLarge`, or `None` where the
    /// table's header cannot be made.
    Built(Option<XFlatBuild<H>>),
    /// The count-and-fill builder decides (`x_try_build_flat_by_buckets`).
    Declined,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (the loop, see
// `x_for_each_offset`), :787-849 (the appends, module header), :1182-1242 (`finalize`, below)
/// EXPERIMENT (LOSAT_X_BPFFILL): `x_try_build_flat_in_chunks`' outcome with the appends sorted by
/// buckets of 2^`X_BUCKET_SHIFT` cells before they are counted and placed (module header).
/// Declined where the query has 2^22 letters or more (the packed append). Out of line, so that the
/// count-and-fill builder keeps its code.
#[inline(never)]
fn x_try_build_flat_by_buckets(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    appends: usize,
) -> XBucketBuild {
    x_buckets_on(
        word_size,
        scaled_threshold,
        query,
        locations,
        XRecordFill {
            appends,
            ..XRecordFill::default()
        },
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1318-1320,1359-1373
// NCBI allocates a zeroed table for each query chunk and frees it with the chunk. Buffer reuse only:
// the kept pv is cleared and zero-filled as calloc gives it; the kept starts and hits, every entry of
// which the bucket fill writes before any is read, are only sized (`x_sized_on`).
/// EXPERIMENT (LOSAT_X_BXCLUTPOOL): whether BLASTX builds its flat compressed tables on vectors kept
/// between builds. Every thread that built a table kept a table's worth and its build's record of
/// the appends in its glibc arena after they were freed, about 20 MiB per thread on a split query.
pub(crate) fn x_bx_clut_pool() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXCLUTPOOL"))
}

/// No NCBI counterpart: the vectors of a flat table kept for the next build (LOSAT_X_BXCLUTPOOL).
#[derive(Default)]
struct XFlatTableVectors<H = i32> {
    starts: Vec<u32>,
    hits: Vec<H>,
    pv: Vec<u32>,
}

impl<H> XFlatTableVectors<H> {
    /// Of a table's vectors, those an arena would keep (`x_take_arena_sized`), taken; the others
    /// stay with the caller, which drops them.
    fn arena_sized(starts: &mut Vec<u32>, hits: &mut Vec<H>, pv: &mut Vec<u32>) -> Self {
        Self {
            starts: x_take_arena_sized(starts),
            hits: x_take_arena_sized(hits),
            pv: x_take_arena_sized(pv),
        }
    }
}

// No NCBI counterpart: the kept sets and the number of sets lent to pooled builds whose tables have
// not come back. A set comes back only against one lent, so a table built without the pool
// (`LOSAT_X_BPFFILL=0`, a fill declined before it took a set) adds nothing, and the pool never holds
// more sets than pooled builds and their tables were alive at once.
struct XFlatPool<H = i32> {
    kept: Vec<XFlatTableVectors<H>>,
    lent: usize,
}

impl<H: Default> XFlatPool<H> {
    fn lend(&mut self) -> XFlatTableVectors<H> {
        self.lent += 1;
        self.kept.pop().unwrap_or_default()
    }

    /// Keeps `vectors` against a set lent; with none lent they are refused (and dropped by the caller).
    fn take_back(&mut self, vectors: XFlatTableVectors<H>) -> Result<(), XFlatTableVectors<H>> {
        if self.lent == 0 {
            return Err(vectors);
        }
        self.lent -= 1;
        self.kept.push(vectors);
        Ok(())
    }
}

// No NCBI counterpart: one pool per offset type: BLASTX's `u16` tables, and its `i32` ones of query
// batches of more than `X_U16_LETTERS` letters.
static X_FLAT_TABLES: Mutex<XFlatPool> = Mutex::new(XFlatPool {
    kept: Vec::new(),
    lent: 0,
});
static X_NARROW_FLAT_TABLES: Mutex<XFlatPool<u16>> = Mutex::new(XFlatPool {
    kept: Vec::new(),
    lent: 0,
});

/// The pool of the tables of query offsets `Self`.
trait XPooledOffset: Sized + 'static {
    fn x_pool() -> &'static Mutex<XFlatPool<Self>>;
}

impl XPooledOffset for i32 {
    fn x_pool() -> &'static Mutex<XFlatPool<Self>> {
        &X_FLAT_TABLES
    }
}

impl XPooledOffset for u16 {
    fn x_pool() -> &'static Mutex<XFlatPool<Self>> {
        &X_NARROW_FLAT_TABLES
    }
}

fn x_flat_pool<H: XPooledOffset>() -> std::sync::MutexGuard<'static, XFlatPool<H>> {
    H::x_pool().lock().unwrap_or_else(PoisonError::into_inner)
}

// No NCBI counterpart for the size: the record of a bucket fill's appends, one entry per hit of the
// table, is needed only during the build. Kept between builds, three builds side by side held three
// records through the search (ABRicate's call at 8 threads: 48 MiB instead of 40); freed from a
// thread's arena, it stayed resident there, as the tables did. glibc maps an allocation of at least
// its mmap threshold, but it raises the threshold to the size of each mapped block that is freed
// (up to 32 MiB), so its capacity is above that ceiling: it is always mapped and returned when
// dropped, and the pages beyond its length are never touched and are not resident (as
// `tblastn/x_subject_translate.rs` `x_frame_capacity`). A build not pooled starts its record there
// too: grown from empty by doubling in glibc's heap (TBLASTN's build counts no appends; 256 KiB to
// 8 MiB in a TBLASTN search measured at its default threshold), each copy left a hole there, and
// whether a small allocation then kept the heap's top decided about 2 MiB of its maximum RSS. Other
// allocators return large blocks on their own, and a wasm memory would keep the capacity (there the
// record starts at the caller's count). BLASTX's `u16` fill keeps no record; the chunks of its
// appends (`XBucketChunks`, at most 63 entries more per bucket and a unit per group) are cut
// from slabs of about this capacity for the same reason, kept between builds by a pool
// (`X_BX_ARENAS`) up to its bound.
/// The capacity, in entries, of the first block of a bucket fill's record (`XRecord`), pooled or
/// not.
fn x_mapped_record_entries() -> usize {
    x_mapped_entries::<u32>()
}

// No NCBI counterpart: the most entries a worker may have recorded in its 32 MiB `XRecord` first
// block for that buffer to be kept in `XSegmentPool` across blocks: a quarter of `X_MAPPED_BYTES`
// (8 MiB) of entries over all `parts` workers. The buffer keeps its capacity, never below
// `X_MAPPED_BYTES` (which would move glibc's dynamic mmap threshold). The partition has returned
// the pages of a kept buffer (`XReadPages`), so what the cap decides is which workers' buffers
// are pooled, not resident memory.
fn x_pool_keep_max_entries(parts: usize) -> usize {
    if parts <= 1 {
        usize::MAX
    } else {
        (X_MAPPED_BYTES / 4) / (std::mem::size_of::<u32>() * parts)
    }
}

/// The fewest entries of type `T` that glibc maps whatever its dynamic mmap threshold (above), 0
/// with another allocator (and in a test that builds as with one, `X_TEST_UNMAPPED`).
fn x_mapped_entries<T>() -> usize {
    #[cfg(test)]
    if X_TEST_UNMAPPED.with(std::cell::Cell::get) {
        return 0;
    }
    if cfg!(all(target_os = "linux", target_env = "gnu")) {
        X_MAPPED_BYTES / std::mem::size_of::<T>()
    } else {
        0
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1217-1219 (`finalize`)
// Buffer reuse (LOSAT_X_BPLKPAHEAD, LOSAT_X_BXCLUTPOOL): the PV array is zeroed as `calloc` zeroes
// NCBI's.
/// `vector` cleared and zero-filled to `n` entries (as calloc gives them: a build ahead's,
/// `XFlatSpare::x_room_for`, or a lent set's); one short of room is replaced by a zeroed one of `n`
/// entries (`x_try_zeroed`), or `XRefused` where the allocator refuses that one.
fn x_zeroed_on<T: XZeroed + Default>(mut vector: Vec<T>, n: usize) -> Result<Vec<T>, XRefused> {
    if vector.capacity() < n {
        return x_try_zeroed(n);
    }
    vector.clear();
    vector.resize(n, T::default());
    Ok(vector)
}

// No NCBI counterpart: `vector` with `n` entries for a fill that writes every entry before any is
// read (the bucket fill's starts and hits): the values the table before left are not cleared, only
// entries added past them are zeroed. One short of room is replaced by a zeroed one (calloc'd, so
// that a large one is mapped and its pages are touched only when the fill writes them) of `n`
// entries, or with `slack` (the hits, whose number changes from table to table) of `n + n / 4`
// entries cut to `n`. Zero-filling them again cost the small searches 1-5 % of their user cycles.
// That holds at every size: glibc clears no block it maps (from its dynamic mmap threshold on,
// 128 KiB until a larger mapped block is freed, where no free chunk or the heap's top holds it), and
// clears one from a heap as `resize` would, but for top memory past the arena's high-water mark,
// which it skips, and with `slack` the last `n / 4` entries, whose pages the fill never writes (as
// on dev). Filling a block of room instead wrote word size 5's starts (15^5 + 2 entries, 2.9 MiB)
// twice: 0.2 ms on each blastp-fast run (line RG-X 3a). The vector it replaces is freed first, so
// that the two are not held at once.
// `S` is the bucket fill's matrix type (`x_buckets_with`), so that BLOSUM62's builders keep the
// callers, and the inlining, of their own instances.
#[expect(
    clippy::extra_unused_type_parameters,
    reason = "S only keeps one instance per bucket-fill matrix type (see above)"
)]
fn x_sized_on<S, T: XZeroed + Default>(
    mut vector: Vec<T>,
    n: usize,
    slack: bool,
) -> Result<Vec<T>, XRefused> {
    if vector.capacity() < n {
        drop(vector);
        let mut fresh = x_try_zeroed(if slack { n + n / 4 } else { n })?;
        fresh.truncate(n);
        return Ok(fresh);
    }
    vector.resize(n, T::default());
    Ok(vector)
}

// No NCBI counterpart: memory only (RG-X 3a R5, F3); it changes no value NCBI computes.
// `vector` emptied, with room for `n` hits, for a fill that writes each of them before any is read
// and then sets the length (the one-wave block's partition, `x_finish_block_one_wave`): nothing is
// written here, so the pages are faulted where the parallel fill writes them, not one by one on
// this thread. One short of room is replaced by one of `n` entries, or with `slack` of `n + n / 4`
// (`x_try_with_capacity`: glibc maps a large one as calloc would, `X_MAPPED_BYTES`), or `XRefused`
// where the allocator refuses that one (item X-wasmcell of line RG-X). In the tests the room holds
// -1 (no hit of a test is at that query offset), so that a slot the fill skips fails the table
// equality.
fn x_room_on(mut vector: Vec<i32>, n: usize, slack: bool) -> Result<Vec<i32>, XRefused> {
    vector.clear();
    if !x_room_keeps(&vector, n) {
        drop(vector);
        vector = x_try_with_capacity(if slack { n + n / 4 } else { n })?;
    }
    #[cfg(test)]
    {
        vector
            .spare_capacity_mut()
            .fill(std::mem::MaybeUninit::new(-1));
    }
    Ok(vector)
}

// No NCBI counterpart: line RG item X 3a-nits (memory placement only; it changes no value NCBI
// computes).
/// Whether `x_room_on` keeps `vector` (the same buffer, emptied) for `n` hits: its room holds them.
/// The one owner of that rule, so that a caller decides before the call whether the buffer it
/// passes is the one it gets back (`x_bp_compressed_block_finish`: its resident pages), not from
/// the address of the buffer it gets, which a new mapping may share with a freed one.
fn x_room_keeps(vector: &Vec<i32>, n: usize) -> bool {
    vector.capacity() >= n
}

// No NCBI counterpart: buffer reuse (LOSAT_X_BXCLUTPOOL); NCBI frees the vectors.
/// Keeps the vectors of a flat `table` for the next pooled build (the table is left empty), if a set
/// is lent ([`XFlatPool`]); otherwise the table keeps them.
pub(crate) fn x_give_back_flat(table: &mut XFlatCompressedLookup<u16>) {
    x_give_back_to_pool(table);
}

/// `x_give_back_flat` for a table of `i32` offsets.
pub(crate) fn x_give_back_wide_flat(table: &mut XFlatCompressedLookup) {
    x_give_back_to_pool(table);
}

fn x_give_back_to_pool<H: XQueryOffset + XPooledOffset>(table: &mut XFlatCompressedLookup<H>) {
    let mut pool = x_flat_pool::<H>();
    if pool.lent == 0 {
        return;
    }
    let vectors = XFlatTableVectors::arena_sized(&mut table.starts, &mut table.hits, &mut table.pv);
    let kept = pool.take_back(vectors);
    debug_assert!(kept.is_ok());
}

// No NCBI counterpart: main-thread buffer sizing for two-phase build-ahead (`x_lookup_ahead.rs`)
// so `hits` growth below `X_MAPPED_BYTES` stays on the main thread's heap rather than trapping
// freed buffers in Rayon worker glibc arenas. Room only, as `x_room_on` (RG-X 3a R5, F3): the
// build sizes the hits it fills, so no page is faulted here. Where the allocator refuses the room
// (item X-wasmcell of line RG-X), the table keeps none and the build asks for it again: its own
// refusal ends it out of memory (`x_room_on`, `x_finish_block_waves`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) fn x_ensure_hits_room(table: &mut XFlatCompressedLookup, next_hits: usize) {
    if next_hits == 0 || table.hits.capacity() >= next_hits {
        return;
    }
    table.hits = Vec::new();
    table.hits = x_try_with_capacity(next_hits.saturating_add(next_hits / 4)).unwrap_or_default();
}

// No NCBI counterpart: memory placement only (line NP, SC9d); NCBI frees the vectors.
/// `vector`'s buffer taken for the pool (`vector` left empty), unless glibc maps a block of its
/// capacity whatever its dynamic mmap threshold (more than its largest one,
/// DEFAULT_MMAP_THRESHOLD_MAX on 64-bit): then nothing is taken (an empty vector), and the buffer,
/// dropped with its table, goes back to the system. The pool is for the vectors that a pool thread's
/// arena would keep after they are freed; kept, the larger ones stayed resident between builds
/// (word size 7's 40 MB of starts per table: 800 cDNAs x scer_pep at 8 threads, 1.41-1.46 GB of
/// maximum RSS with them in the pool, 1.06-1.15 GB without the pool).
fn x_take_arena_sized<T>(vector: &mut Vec<T>) -> Vec<T> {
    let bytes = vector.capacity().saturating_mul(std::mem::size_of::<T>());
    if cfg!(all(target_os = "linux", target_env = "gnu")) && bytes > 32 << 20 {
        return Vec::new();
    }
    std::mem::take(vector)
}

// No NCBI counterpart: what a build gives the record fill besides its inputs; it changes no value
// NCBI computes.
/// What the record fill (`x_buckets_with`) gets besides its inputs.
#[derive(Clone, Copy, Default)]
struct XRecordFill<'a> {
    /// LOSAT_X_BXCLUTPOOL: the table on vectors kept between builds.
    pooled: bool,
    /// The most appends the build makes, as its caller counted them (0 where it did not): the
    /// record's first block at one part holds no more.
    appends: usize,
    /// The tasks of the pool the build runs on (line RG item X-bxmem-r); 0 or 1: on this thread.
    parts: usize,
    /// LOSAT_X_BPLKPFLAT: tasks of another computation, run by the appends pass after the runs at
    /// more than one part (`XExtraTasks`; the caller runs those it did not run).
    extra: Option<&'a dyn XExtraTasks>,
    /// LOSAT_X_BPLKPFLAT: the vectors of an earlier table: `starts`, `pv`, and arena-sized `hits`
    /// kept for reuse.
    spare: Option<&'a XFlatSpare>,
    /// Item SC2d-2: per-worker `XRecord` first blocks recycled between small blocks (`<= X_MAPPED_BYTES`).
    segments: Option<&'a XSegmentPool>,
    /// The pages of hits the one-wave partition must fault, which it pays for with read record
    /// pages (`XHitsDebt`; `None`: no account, every read page is returned).
    hits_debt: Option<&'a XHitsDebt>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (see
// `x_try_build_flat_by_buckets`)
/// `x_try_build_flat_by_buckets`, with what `fill` gives (`XRecordFill`: vectors kept between
/// builds, the caller's count, the parts); the table is the same.
fn x_buckets_on(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    fill: XRecordFill<'_>,
) -> XBucketBuild {
    x_buckets_with::<_, X_RECORD_BLOCK, X_COUNT_CHUNK>(
        Blosum62Compressed,
        word_size,
        scaled_threshold,
        query,
        locations,
        fill,
        None,
    )
}

/// `x_buckets_on` with the words of the search matrix `matrix` (`build_compressed_score_matrix`), as
/// `x_try_build_flat_of` builds them.
fn x_buckets_of(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    fill: XRecordFill<'_>,
) -> XBucketBuild {
    x_buckets_with::<_, X_RECORD_BLOCK, X_COUNT_CHUNK>(
        matrix,
        word_size,
        scaled_threshold,
        query,
        locations,
        fill,
        None,
    )
}

// No NCBI counterpart: the order of the build's work (item SC9i of line NP, shared by the record
// fill and the parallel flat builder in `x_clut_par.rs`).
/// The cells of a wave, about: a backbone's waves are the most of `ceil(backbone_size /
/// X_WAVE_CELLS)` with as many last letters each (`x_wave_letters`): one wave for word size 5's
/// 15^5 + 1 cells, 8 waves of 2 letters (1,518,750 cells) for word size 6's 15^6 + 1, 10 of one
/// letter (10^6 cells) for word size 7's 10^7 + 1.
const X_WAVE_CELLS: usize = 1 << 20;

/// The cells of one last letter: `A^(word_length - 1)`.
fn x_top_cells(header: &XHeader) -> usize {
    (header.backbone_size - 1) / header.alphabet
}

// No NCBI counterpart: the order of the build's work (item SC9i of line NP).
/// The last letters of a wave: as many as make `ceil(backbone_size / wave_cells)` waves, or the
/// fewest waves with that many letters each.
fn x_wave_letters(header: &XHeader, wave_cells: usize) -> usize {
    header
        .alphabet
        .div_ceil(header.backbone_size.div_ceil(wave_cells.max(1)))
}

// No NCBI counterpart: one wave of the waved record fill (`x_buckets_waves`).
struct XBucketWave {
    letters: std::ops::Range<u32>,
    cells: std::ops::Range<usize>,
    buckets: usize,
}

// No NCBI counterpart: wave `wave` of the record fill's waves of `letters` last letters each, with
// the smaller remainder wave placed first so the last wave is a full wave (and every wave before
// the last keeps `hits + targets <= 1.0x` of the final table without freeing `targets` blocks
// between waves).
fn x_bucket_wave(wave: usize, letters: usize, header: &XHeader) -> XBucketWave {
    let rem = header.alphabet % letters;
    let (first, end) = if rem == 0 {
        let first = wave * letters;
        (first, first + letters)
    } else if wave == 0 {
        (0, rem)
    } else {
        let first = rem + (wave - 1) * letters;
        (first, first + letters)
    };
    let top = x_top_cells(header);
    let cells_start = first * top;
    let cells_end = if end == header.alphabet {
        header.backbone_size
    } else {
        end * top
    };
    XBucketWave {
        letters: first as u32..end as u32,
        cells: cells_start..cells_end,
        buckets: (cells_end - cells_start).div_ceil(1 << X_BUCKET_SHIFT),
    }
}

// No NCBI counterpart: locks a mutex without propagating poison.
fn x_lock<T>(mutex: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

// No NCBI counterpart: unwraps a mutex without propagating poison.
fn x_into_inner<T>(mutex: Mutex<T>) -> T {
    mutex.into_inner().unwrap_or_else(PoisonError::into_inner)
}

// No NCBI counterpart: scheduling only (runs a pass on this thread, a one-latch pass, or a gang).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod x_bucket_passes {
    use super::{x_clut_par, XExtraTasks};

    #[derive(Clone, Copy)]
    pub(super) enum XBucketPasses<'a> {
        Single,
        Latched(usize, Option<&'a dyn XExtraTasks>),
        Gang(&'a x_clut_par::XGang, Option<&'a dyn XExtraTasks>),
    }

    impl<'a> XBucketPasses<'a> {
        pub(super) fn latched(threads: usize, extra: Option<&'a dyn XExtraTasks>) -> Self {
            if threads > 1 {
                Self::Latched(threads, extra)
            } else {
                Self::Single
            }
        }

        /// These passes with `extra` as the extra tasks of each pass run (`run`): a block's Pass 1
        /// gives its batch 0 pass the contexts' Karlin blocks (`x_pass1_close_block`). A pass on
        /// this thread alone runs none (the build's caller runs those the build did not run).
        pub(super) fn with_extra(self, extra: Option<&'a dyn XExtraTasks>) -> Self {
            match self {
                Self::Single => Self::Single,
                Self::Latched(threads, _) => Self::Latched(threads, extra),
                Self::Gang(gang, _) => Self::Gang(gang, extra),
            }
        }

        pub(super) fn run<T, R: Send + Sync>(
            self,
            items: usize,
            last: bool,
            init: impl Fn() -> T + Sync,
            item: impl Fn(&mut T, usize) -> R + Sync,
        ) -> Vec<R> {
            match self {
                Self::Single => {
                    let mut scratch = init();
                    (0..items).map(|index| item(&mut scratch, index)).collect()
                }
                Self::Latched(threads, extra) => {
                    x_clut_par::x_items_in_parts(threads, items, extra, init, item)
                }
                Self::Gang(gang, extra) => gang.pass_with(items, last, extra, init, item),
            }
        }

        pub(super) fn with_gang<R: Send>(
            parts: usize,
            body: impl FnOnce(XBucketPasses<'_>) -> R + Send,
        ) -> R {
            if parts > 1 {
                x_clut_par::x_with_gang(parts, |gang| body(XBucketPasses::Gang(gang, None)))
            } else {
                body(XBucketPasses::Single)
            }
        }
    }
}

#[cfg(not(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
)))]
mod x_bucket_passes {
    use super::XExtraTasks;

    #[derive(Clone, Copy)]
    pub(super) struct XBucketPasses<'a>(std::marker::PhantomData<&'a ()>);

    impl<'a> XBucketPasses<'a> {
        pub(super) fn latched(_threads: usize, _extra: Option<&'a dyn XExtraTasks>) -> Self {
            Self(std::marker::PhantomData)
        }

        pub(super) fn with_extra(self, _extra: Option<&'a dyn XExtraTasks>) -> Self {
            self
        }

        pub(super) fn run<T, R: Send + Sync>(
            self,
            items: usize,
            _last: bool,
            init: impl Fn() -> T + Sync,
            item: impl Fn(&mut T, usize) -> R + Sync,
        ) -> Vec<R> {
            let mut scratch = init();
            (0..items).map(|index| item(&mut scratch, index)).collect()
        }

        pub(super) fn with_gang<R: Send>(
            _parts: usize,
            body: impl FnOnce(XBucketPasses<'_>) -> R + Send,
        ) -> R {
            body(Self(std::marker::PhantomData))
        }
    }
}

use x_bucket_passes::XBucketPasses;

// No NCBI counterpart: one claimed run inside a worker's record (`x_buckets_with`).
struct XClaimedRun {
    /// Run index in `0..run_count`.
    part: usize,
    /// Range in the worker's `per_offset` holding this run's `(query_offset, appends)`.
    offsets_start: usize,
    offsets_end: usize,
    /// The run's first slot in each bucket within its appends (`x_bucket_starts`), then the end of
    /// the run's slots of `hits` in each bucket.
    cursors: Vec<u32>,
}

// No NCBI counterpart: one worker's combined record across all runs it claimed (`x_buckets_with`).
// Keeping one `XRecord` per worker (at most `parts`, rather than one per `8 * parts` run) bounds
// mapped record allocations to `parts` and lets later waves reuse the already-faulted blocks.
struct XWorkerRecord<const BLOCK: usize> {
    targets: XRecord<BLOCK>,
    per_offset: Vec<(i32, u32)>,
    runs: Vec<XClaimedRun>,
    stop: bool,
}

// No NCBI counterpart: the room of a worker's record (`x_buckets_with`).
/// A worker's empty record: its first block of `first` entries (`XRecord::new`) and the room of
/// `offsets` offsets' appends; where the allocator refuses either, the record is `refused`.
fn x_worker_record<const BLOCK: usize>(
    first: usize,
    offsets: usize,
) -> (XRecord<BLOCK>, Vec<(i32, u32)>) {
    let mut targets = XRecord::new(first);
    let mut per_offset = Vec::new();
    targets.refused |= x_try_reserve_exact(&mut per_offset, offsets).is_err();
    (targets, per_offset)
}

// No NCBI counterpart: why the runs of a record fill stopped (`x_buckets_one_wave`,
// `x_buckets_waves`).
/// `OutOfMemory` where the allocator refused a worker's record its room, else `TooLarge`.
fn x_workers_stop<const BLOCK: usize>(workers: &[XWorkerRecord<BLOCK>]) -> XFlatStop {
    if workers.iter().any(|worker| worker.targets.refused) {
        XFlatStop::OutOfMemory
    } else {
        XFlatStop::TooLarge
    }
}

type XRecordPool<const BLOCK: usize> = Mutex<Vec<(XRecord<BLOCK>, Vec<(i32, u32)>)>>;
type XWorkerOut<const BLOCK: usize> = Mutex<Vec<XWorkerRecord<BLOCK>>>;
type XFillScratchPool = Mutex<Vec<(XFirst, Box<XCellSlots>, Vec<u32>)>>;

// No NCBI counterpart: collects each worker's `XWorkerRecord` when its pass task ends.
struct XWorkerCollector<'a, const BLOCK: usize> {
    worker: Option<XWorkerRecord<BLOCK>>,
    pool: &'a XRecordPool<BLOCK>,
    out: &'a XWorkerOut<BLOCK>,
}

impl<'a, const BLOCK: usize> XWorkerCollector<'a, BLOCK> {
    fn new(
        pool: &'a XRecordPool<BLOCK>,
        out: &'a XWorkerOut<BLOCK>,
        first_cap: usize,
        per_offset_cap: usize,
    ) -> Self {
        let (targets, per_offset) = x_lock(pool)
            .pop()
            .unwrap_or_else(|| x_worker_record(first_cap, per_offset_cap));
        Self {
            worker: Some(XWorkerRecord {
                targets,
                per_offset,
                runs: Vec::new(),
                stop: false,
            }),
            pool,
            out,
        }
    }

    fn record_mut(&mut self) -> &mut XWorkerRecord<BLOCK> {
        self.worker.as_mut().expect("worker present until drop")
    }
}

impl<const BLOCK: usize> Drop for XWorkerCollector<'_, BLOCK> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            return;
        }
        let Some(worker) = self.worker.take() else {
            return;
        };
        if worker.runs.is_empty() && !worker.stop {
            x_lock(self.pool).push((worker.targets, worker.per_offset));
        } else {
            x_lock(self.out).push(worker);
        }
    }
}

// No NCBI counterpart: lends and returns Pass 3's per-worker scratch across waves.
struct XFillScratchSlot<'a> {
    scratch: Option<(Vec<u32>, Box<XCellSlots>, Vec<u32>)>,
    pool: &'a XFillScratchPool,
    keep: bool,
    /// The allocator refused the room of the largest bucket (`x_buckets_fill_wave` fills none).
    refused: bool,
    /// The part's extent when taken (`XFirst`: a kept record first block's, or an earlier wave's
    /// part's; 0 for a new one).
    extent: usize,
    /// The most entries of the part one bucket wrote (`x_buckets_fill_wave`).
    written: usize,
}

impl<'a> XFillScratchSlot<'a> {
    fn new(
        pool: &'a XFillScratchPool,
        firsts: &Mutex<Vec<XFirst>>,
        largest: usize,
        keep: bool,
    ) -> Self {
        let ((part, mut extent), cell_slots, overflowed) =
            x_lock(pool).pop().unwrap_or_else(|| {
                let first = x_lock(firsts).pop().unwrap_or_default();
                (first, Box::new([0u32; X_BUCKET_CELLS]), Vec::new())
            });
        let mut scratch = (part, cell_slots, overflowed);
        let mut refused = false;
        if scratch.0.capacity() < largest {
            scratch.0 = Vec::new();
            extent = 0;
            refused = x_try_reserve_exact(&mut scratch.0, largest).is_err();
        }
        Self {
            scratch: Some(scratch),
            pool,
            keep,
            refused,
            extent,
            written: 0,
        }
    }

    fn parts_mut(&mut self) -> (&mut Vec<u32>, &mut Box<XCellSlots>, &mut Vec<u32>) {
        let (part, cell_slots, overflowed) =
            self.scratch.as_mut().expect("scratch present until drop");
        (part, cell_slots, overflowed)
    }
}

impl Drop for XFillScratchSlot<'_> {
    fn drop(&mut self) {
        if self.keep && !std::thread::panicking() {
            if let Some((part, cell_slots, overflowed)) = self.scratch.take() {
                // The part's extent: what the bucket fills or its earlier records wrote.
                let extent = self.extent.max(self.written).min(part.capacity());
                x_lock(self.pool).push(((part, extent), cell_slots, overflowed));
            }
        }
    }
}

// No NCBI counterpart: scheduling only.
/// The slots of `hits` that the workers of a record fill write at once (`x_buckets_with`).
#[derive(Clone, Copy)]
struct XSlotsOut(*mut i32);

// SAFETY: each worker's runs write disjoint slots of a vector that outlives their pass, and nothing
// else reads or writes it during the pass (`x_buckets_with`).
unsafe impl Send for XSlotsOut {}
unsafe impl Sync for XSlotsOut {}

impl XSlotsOut {
    /// Writes `value` to slot `slot`.
    ///
    /// # Safety
    /// `slot` is below the vector's capacity/length, and no other write or read of it runs at the
    /// same time.
    #[inline(always)]
    unsafe fn write(self, slot: usize, value: i32) {
        // SAFETY: the caller's.
        unsafe { self.0.add(slot).write(value) };
    }
}

// No NCBI counterpart: scheduling only (line RG item X 3a, R5 F5).
/// The cursor prefix of `x_cursor_prefix` in ranges of whole buckets, one task each. Range i writes
/// every run's cursors of its buckets `bounds[i]..bounds[i + 1]` and `bucket_starts` inside them;
/// the one value past its buckets that it reads, each run's cursor at `bounds[i + 1]` (the next
/// range's first bucket, which that range writes), is in `columns`. `new` copies every boundary
/// column and writes every boundary start (`bucket_starts[bounds[i]]`, the sum of the column there,
/// `bucket_starts[buckets]` included) before any range runs.
struct XCursorPrefix<'a> {
    /// Each run's cursors (more than `buckets` entries), in slot order.
    runs: Vec<*mut u32>,
    /// `bucket_starts` (`buckets + 1` entries).
    starts: *mut u32,
    /// The ranges' first buckets, then `buckets`.
    bounds: Vec<usize>,
    /// Per range i, each run's cursor at `bounds[i + 1]` as `new` found it (ranges x runs).
    columns: Vec<u32>,
    _borrows: std::marker::PhantomData<&'a mut [u32]>,
}

// SAFETY: the ranges write disjoint entries (range i only buckets `bounds[i]..bounds[i + 1]` of the
// runs' cursors and `bucket_starts[bounds[i] + 1..bounds[i + 1]]`; `new` wrote the boundary starts)
// and read no entry another range writes (the one read past its buckets is in `columns`). The
// pass's end (`XBucketPasses::run` returns after every range) orders the writes before the
// partition reads them, and the borrows `'a` keep the runs and `bucket_starts` alive and unaliased.
unsafe impl Sync for XCursorPrefix<'_> {}

impl<'a> XCursorPrefix<'a> {
    /// The ranges (`ranges` of nearly equal bucket counts, at most one per bucket, one at least),
    /// with their boundary columns and starts.
    fn new(
        runs: impl IntoIterator<Item = &'a mut [u32]>,
        bucket_starts: &'a mut [u32],
        ranges: usize,
    ) -> Self {
        let buckets = bucket_starts.len() - 1;
        let runs: Vec<*mut u32> = runs
            .into_iter()
            .map(|cursors| {
                assert!(cursors.len() > buckets);
                cursors.as_mut_ptr()
            })
            .collect();
        let ranges = ranges.min(buckets).max(1);
        let bounds: Vec<usize> = (0..=ranges).map(|i| i * buckets / ranges).collect();
        let mut columns = Vec::with_capacity(ranges * runs.len());
        for (i, &bound) in bounds.iter().enumerate() {
            let mut start = 0u32;
            for &cursors in &runs {
                // SAFETY: `bound <= buckets`, below every run's length (asserted above).
                let cursor = unsafe { *cursors.add(bound) };
                start += cursor;
                if i > 0 {
                    columns.push(cursor);
                }
            }
            bucket_starts[bound] = start;
        }
        Self {
            runs,
            starts: bucket_starts.as_mut_ptr(),
            bounds,
            columns,
            _borrows: std::marker::PhantomData,
        }
    }

    fn ranges(&self) -> usize {
        self.bounds.len() - 1
    }

    /// Range `range`: each bucket's start follows the bucket before (its end), each run's cursor
    /// there becomes the end of its slots after the runs before it, in slot order. Returns the
    /// range's largest bucket (entries).
    ///
    /// # Safety
    /// No other call with the same `range` runs at the same time.
    unsafe fn range(&self, range: usize) -> usize {
        let (first, end) = (self.bounds[range], self.bounds[range + 1]);
        let column = &self.columns[range * self.runs.len()..][..self.runs.len()];
        // SAFETY (each access below): `first..=end` lie within `bucket_starts` and below every
        // run's length (`new`); this range alone writes `first..end` (and starts inside them),
        // the caller runs it once at a time, and `bucket_starts[first]`, `[end]` were written by
        // `new` before the pass.
        let mut start = unsafe { *self.starts.add(first) };
        let mut largest = 0usize;
        for bucket in first..end {
            let last = bucket + 1 == end;
            let mut slots_end = start;
            for (run, &cursors) in self.runs.iter().enumerate() {
                // The next range writes `end`: its value before any write is in `column`.
                let next = if last {
                    column[run]
                } else {
                    unsafe { *cursors.add(bucket + 1) }
                };
                let cursor = unsafe { &mut *cursors.add(bucket) };
                slots_end += next - *cursor;
                *cursor = slots_end;
            }
            largest = largest.max((slots_end - start) as usize);
            if !last {
                unsafe { *self.starts.add(bucket + 1) = slots_end };
            }
            start = slots_end;
        }
        debug_assert_eq!(
            start,
            unsafe { *self.starts.add(end) },
            "a range's buckets end at the next range's start"
        );
        largest
    }
}

// No NCBI counterpart: Pass 2's cursor prefix (`x_buckets_partition_wave`), in `ranges` bucket
// ranges on `passes` (line RG item X 3a, R5 F5: the serial loop over all buckets and runs held the
// gang idle on short blocks).
/// `bucket_starts[b]` becomes the entries of all runs in the buckets below b
/// (`bucket_starts[buckets]` all of them), and each run's cursors (`XClaimedRun::cursors`, its own
/// prefix) the end of its slots of `hits` in each bucket, the runs (`runs`) in slot order. Returns
/// the largest bucket.
fn x_cursor_prefix<'a>(
    runs: impl IntoIterator<Item = &'a mut [u32]>,
    bucket_starts: &'a mut [u32],
    ranges: usize,
    passes: XBucketPasses<'_>,
) -> usize {
    let prefix = XCursorPrefix::new(runs, bucket_starts, ranges);
    let largest = passes.run(
        prefix.ranges(),
        false,
        || (),
        |(), range| {
            // SAFETY: `passes.run` runs each range once.
            unsafe { prefix.range(range) }
        },
    );
    largest.into_iter().max().unwrap_or(0)
}

// No NCBI counterpart: Pass 2 of one wave (counting sort from per-worker `XRecord`s into `hits`).
// Computes `bucket_starts` and each run's `cursors` in strict `0..run_count` run order so every
// bucket's entries lie in serial order (`x_cursor_prefix`, in `parts` bucket ranges); then one item
// per run, from the last slot down (line RG-X 85), reads the run's entries from its worker's `XRecord` from
// the last to the first (`KEEP = true` keeps the blocks for later waves; `KEEP = false` returns
// their pages as they are read, `XReadPages`).
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn x_buckets_partition_wave<const BLOCK: usize, const KEEP: bool>(
    mut workers: Vec<XWorkerRecord<BLOCK>>,
    run_count: usize,
    wave_buckets: usize,
    out: XSlotsOut,
    keep_first_max: usize,
    parts: usize,
    passes: XBucketPasses<'_>,
    record_pool: &XRecordPool<BLOCK>,
    debt: Option<&XHitsDebt>,
) -> (Vec<u32>, usize, Mutex<Vec<XFirst>>) {
    const MASK: u32 = (1 << X_BUCKET_SHIFT) - 1;
    #[cfg(any(debug_assertions, test))]
    if !KEEP {
        let pool_len = x_lock(record_pool).len();
        debug_assert_eq!(pool_len, 0, "record_pool must be empty on final partition");
        #[cfg(test)]
        X_LAST_PARTITION_POOL_LEN.with(|len| len.set(pool_len));
    }
    // The runs that exist, in slot order: each run is counted once, and a slot with no run cannot be
    // read (it would add nothing). Every slot `0..run_count` has exactly one run.
    let mut run_loc: Vec<(usize, &mut [u32])> = Vec::with_capacity(run_count);
    for worker in &mut workers {
        for run in &mut worker.runs {
            run_loc.push((run.part, &mut run.cursors[..]));
        }
    }
    run_loc.sort_unstable_by_key(|&(part, _)| part);
    debug_assert!(
        run_loc.len() == run_count && run_loc.iter().enumerate().all(|(i, &(p, _))| p == i),
        "every run slot holds exactly one run"
    );
    let mut bucket_starts = vec![0u32; wave_buckets + 1];
    let largest = x_cursor_prefix(
        run_loc.into_iter().map(|(_, cursors)| cursors),
        &mut bucket_starts,
        parts,
        passes,
    );
    // The pass's items are the runs (line RG-X 85), not the workers' records, whose sizes Pass 1's
    // split decides (the largest record was the pass's wall, a tail on one thread). A run's cursors
    // and slots are its own, so any thread may read any run; its entries are its range of its
    // worker's record (the runs in claim order, the last on top). A record's pages go back as they
    // are read (`XReadPages`), and the item that reads its last run ends it (`x_read_record_end`).
    let page = x_read_page_bytes();
    let mut records: Vec<XReadRecord<BLOCK>> = Vec::with_capacity(workers.len());
    let mut runs: Vec<(usize, XClaimedRun, usize, usize)> = Vec::with_capacity(run_count);
    let mut firsts: Vec<XFirst> = Vec::new();
    for XWorkerRecord {
        targets,
        per_offset,
        runs: worker_runs,
        ..
    } in workers
    {
        let r = records.len();
        let read = XReadRecord::new::<KEEP>(targets, per_offset, worker_runs.len(), debt);
        let mut end = read.entries;
        for run in worker_runs.into_iter().rev() {
            let entries: usize = read.offsets()[run.offsets_start..run.offsets_end]
                .iter()
                .map(|&(_, appends)| appends as usize)
                .sum();
            runs.push((r, run, end - entries, end));
            end -= entries;
        }
        debug_assert_eq!(end, 0, "a record's runs tile its entries");
        if read.runs_left.load(Ordering::Relaxed) == 0 {
            firsts.extend(x_read_record_end::<BLOCK, KEEP>(
                &read,
                record_pool,
                keep_first_max,
            ));
        }
        records.push(read);
    }
    // From the last slot down (line RG-X 85), as each worker read its own runs before: the runs read
    // at the same time write neighbouring slots of each bucket, so the pages of `hits` they touch
    // fill as they are touched, and those of a record go back together. Largest first had runs far
    // apart in slot order touch their own pages of `hits` in every bucket at once (q20k 4 t, max
    // RSS +6 %).
    runs.sort_by(|a, b| b.1.part.cmp(&a.1.part));
    let items: Vec<Mutex<Option<(usize, XClaimedRun, usize, usize)>>> =
        runs.into_iter().map(|run| Mutex::new(Some(run))).collect();
    let (records, items) = (&records, &items);
    let ended = passes.run(
        items.len(),
        false,
        || (),
        |(), i| {
            let (r, mut run, start, end) = x_lock(&items[i]).take().expect("each run read once");
            let record = &records[r];
            assert!(run.cursors.len() > wave_buckets);
            let cursors_ptr = run.cursors.as_mut_ptr();
            // Local copies of raw pointers (the loop would otherwise reload `out` from memory at
            // each write due to raw-pointer aliasing).
            let out_ptr = out;
            let mut read = record.run_read::<KEEP>(end, page, debt);
            for &(query_offset, appends) in record.offsets()[run.offsets_start..run.offsets_end]
                .iter()
                .rev()
            {
                debug_assert!((query_offset as u32) < 1 << (u32::BITS - X_BUCKET_SHIFT));
                let high = (query_offset as u32) << X_BUCKET_SHIFT;
                read.pop(appends as usize, |index| {
                    // SAFETY: every entry is a cell index below the wave's cells, which are at
                    // most `wave_buckets << X_BUCKET_SHIFT` (`XWords::for_each_word`: an index
                    // below A^w < backbone cells; `for_each_word_from`: below (letters.end -
                    // letters.start) * A^(w-1) <= the wave's cells; the wave is fixed by the word
                    // size). So `index >> X_BUCKET_SHIFT < wave_buckets < run.cursors.len()`
                    // (asserted above).
                    let cursor = unsafe {
                        let c = cursors_ptr.add((index >> X_BUCKET_SHIFT) as usize);
                        let next = *c - 1;
                        *c = next;
                        next
                    };
                    // SAFETY: the offsets' appends are the run's record in order, and the run's
                    // cursor in bucket b starts at the end of its slots there and moves back once
                    // per append of the run to the bucket, staying within the run's disjoint slots
                    // of `hits`.
                    unsafe { out_ptr.write(cursor as usize, (high | (index & MASK)) as i32) };
                });
            }
            let read_to = read.finish();
            debug_assert_eq!(read_to, start, "a run reads its entries");
            drop(run);
            if record.run_done() {
                x_read_record_end::<BLOCK, KEEP>(record, record_pool, keep_first_max)
            } else {
                None
            }
        },
    );
    firsts.extend(ended.into_iter().flatten());
    (bucket_starts, largest, Mutex::new(firsts))
}

// No NCBI counterpart: memory only (line RG-X 85); it changes no value NCBI computes.
/// One worker's record read by the partition's run items (`x_buckets_partition_wave`), each run
/// read by one item on any thread (`XRunRead`), the runs in any order and at once.
///
/// When a record page goes back (`KEEP` false, the last wave): the pages past the record's entries
/// at the start (`XRecord::read_start`); a page of entries once the last of them is read, by the
/// item that reads it (`XReadBlock::unread`, `XReadPages`): a page that two runs share waits for
/// both. A block after the first returns every page as it is read (the block is freed at the
/// record's end, `read_end`); the first block only as many as the hits debt claims (`XHitsDebt`),
/// from the top of each range read, and the rest stay resident for the next block's records
/// (`into_first`). Its extent is the lowest entry from which a page went back (`first_released`):
/// the pages below it are resident. As items return ranges out of order, a page above that entry
/// that the debt left resident is not in the extent: the next record that writes it pays for it as
/// fresh (`XRecord::pay`), so the account errs only toward returning more. `KEEP` (a wave before
/// the last): no page goes back; the emptied blocks are kept for the next wave.
struct XReadRecord<const BLOCK: usize> {
    /// The record's blocks, in order (`XRecord::read_start`).
    blocks: Vec<XReadBlock>,
    /// The entries of the first block.
    first: usize,
    /// The record's entries (`XRecord::len` before the read).
    entries: usize,
    /// The runs' offsets (address, length): the `Vec` in `owned`, whose buffer stays in place until
    /// the record ends.
    offsets: (usize, usize),
    /// The runs not read yet: the item that reads the last ends the record (`run_done`).
    runs_left: std::sync::atomic::AtomicUsize,
    /// The lowest entry of the first block from which pages went back (`usize::MAX`: none).
    first_released: std::sync::atomic::AtomicUsize,
    owned: Mutex<Option<(XRecord<BLOCK>, Vec<(i32, u32)>)>>,
}

impl<const BLOCK: usize> XReadRecord<BLOCK> {
    /// The record `targets` with its runs' `per_offset`, to be read by `runs` run items. Unless
    /// `KEEP`, its kept spare blocks are dropped and the pages past its entries go back
    /// (`XRecord::read_start`).
    fn new<const KEEP: bool>(
        mut targets: XRecord<BLOCK>,
        per_offset: Vec<(i32, u32)>,
        runs: usize,
        debt: Option<&XHitsDebt>,
    ) -> Self {
        if !KEEP {
            targets.drop_kept_blocks();
        }
        let entries = targets.len();
        let (blocks, first) = targets.read_start::<KEEP>(debt);
        Self {
            blocks,
            first,
            entries,
            offsets: (per_offset.as_ptr() as usize, per_offset.len()),
            runs_left: std::sync::atomic::AtomicUsize::new(runs),
            first_released: std::sync::atomic::AtomicUsize::new(usize::MAX),
            owned: Mutex::new(Some((targets, per_offset))),
        }
    }

    /// The runs' `(query offset, appends)`, in claim order.
    fn offsets(&self) -> &[(i32, u32)] {
        // SAFETY: the buffer of the `Vec` in `owned`, which no item writes, moved in with it (a move
        // keeps a `Vec`'s buffer in place); it is dropped or reused only once the record has ended
        // (`x_read_record_end`, after every item that reads the record, `runs_left`), and the
        // record outlives every borrow of it.
        unsafe { std::slice::from_raw_parts(self.offsets.0 as *const (i32, u32), self.offsets.1) }
    }

    /// A run item's read of the entries below `end` (`XRunRead`).
    fn run_read<'a, const KEEP: bool>(
        &'a self,
        end: usize,
        page: usize,
        debt: Option<&'a XHitsDebt>,
    ) -> XRunRead<'a, KEEP> {
        debug_assert!(end <= self.entries);
        XRunRead {
            blocks: &self.blocks,
            pos: end,
            b: self.blocks.len() - 1,
            pages: XReadPages {
                blocks: &self.blocks,
                page,
                debt,
                first_released: &self.first_released,
                at: None,
                free: None,
            },
        }
    }

    /// Counts a run read (its `XRunRead::finish` done): whether it was the record's last, whose
    /// item ends the record (`x_read_record_end`).
    fn run_done(&self) -> bool {
        self.runs_left.fetch_sub(1, Ordering::AcqRel) == 1
    }
}

// No NCBI counterpart: memory only (line RG-X 85); it changes no value NCBI computes.
/// A run item's read of its range of a record (`XReadRecord::run_read`): the entries below `pos`,
/// from the last to the first, across the record's blocks; unless `KEEP`, the entries read are
/// counted per page (`XReadPages`), so that a page goes back once all its entries are read.
struct XRunRead<'a, const KEEP: bool> {
    blocks: &'a [XReadBlock],
    /// The entry of the record above the last one read (the run's end before the first).
    pos: usize,
    /// The block of entry `pos - 1`, or one after it.
    b: usize,
    pages: XReadPages<'a>,
}

impl<const KEEP: bool> XRunRead<'_, KEEP> {
    /// Hands the `n` entries below `pos` to `each`, from the last to the first.
    #[inline(always)]
    fn pop(&mut self, mut n: usize, mut each: impl FnMut(u32)) {
        while n > 0 {
            while self.blocks[self.b].start >= self.pos {
                self.b -= 1;
            }
            let block = &self.blocks[self.b];
            let hi = self.pos - block.start;
            debug_assert!(hi <= block.len, "a run's entries lie in its record");
            let lo = hi - n.min(hi);
            let src = block.addr as *const u32;
            let mut k = hi;
            while k > lo {
                k -= 1;
                // SAFETY: `k < block.len`, an entry of a block of the record, which stays in place
                // until the record ends (`x_read_record_end`, after every run read) and whose
                // pages go back only once all their entries are read (`XReadPages`).
                each(unsafe { *src.add(k) });
            }
            if !KEEP {
                self.pages.read(self.b, lo, hi);
            }
            n -= hi - lo;
            self.pos -= hi - lo;
        }
    }

    /// The run's end: its last page counted and the pages it holds returned (`XReadPages::finish`).
    /// Returns the entry it read down to.
    fn finish(mut self) -> usize {
        if !KEEP {
            self.pages.finish();
        }
        self.pos
    }
}

// No NCBI counterpart: the end of a worker's record once every run of it is read
// (`x_buckets_partition_wave`), on the thread that read its last run, as the worker's item ended it
// before line RG-X 85: `KEEP` keeps it for the next wave (`record_pool`), else its first block is
// kept (`XFirst`, for a record of at most `keep_first_max` entries) or it is freed.
fn x_read_record_end<const BLOCK: usize, const KEEP: bool>(
    record: &XReadRecord<BLOCK>,
    record_pool: &XRecordPool<BLOCK>,
    keep_first_max: usize,
) -> Option<XFirst> {
    let (mut targets, mut per_offset) = x_lock(&record.owned).take().expect("a record ended once");
    targets.read_end::<KEEP>(record.first, record.first_released.load(Ordering::Relaxed));
    if KEEP {
        per_offset.clear();
        x_lock(record_pool).push((targets, per_offset));
        None
    } else if keep_first_max != 0 && record.entries <= keep_first_max {
        drop(per_offset);
        Some(targets.into_first())
    } else {
        drop(per_offset);
        drop(targets);
        None
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1197-1235
// Pass 3 of one wave: counts, layouts, fills and orders every bucket of the wave into its slices
// of `starts`, `hits` (global base `hits_base`), and `pv` (when `SET_PV` is true).
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn x_buckets_fill_wave<const SET_PV: bool>(
    wave_cells: usize,
    hits_base: usize,
    bucket_starts: &[u32],
    largest: usize,
    starts: &mut [u32],
    hits: &mut [i32],
    pv: &mut [u32],
    parts: usize,
    passes: XBucketPasses<'_>,
    last_pass: bool,
    firsts: &Mutex<Vec<XFirst>>,
    fill_pool: &XFillScratchPool,
    keep_scratch: bool,
) -> Result<(usize, i32), XRefused> {
    let ranges = x_bucket_ranges(parts, bucket_starts, starts, hits, pv);
    let statistics = passes.run(
        ranges.len(),
        last_pass,
        || XFillScratchSlot::new(fill_pool, firsts, largest, keep_scratch),
        |slot, range| {
            // A part without the room of the largest bucket fills none (its slices are not read:
            // the build ends out of memory).
            if slot.refused {
                return None;
            }
            let (part, cell_slots, overflowed) = slot.parts_mut();
            let (range_buckets, starts, hits, pv) = x_lock(&ranges[range])
                .take()
                .expect("each bucket range taken once");
            let first_cell = range_buckets.start << X_BUCKET_SHIFT;
            let range_start = bucket_starts[range_buckets.start];
            let mut nonempty_count = 0usize;
            let mut longest_chain = 0i32;
            let mut written = 0usize;
            for b in range_buckets {
                let first = (b << X_BUCKET_SHIFT) - first_cell;
                let cells = (wave_cells - (b << X_BUCKET_SHIFT)).min(X_BUCKET_CELLS);
                let lo = (bucket_starts[b] - range_start) as usize;
                let hi = (bucket_starts[b + 1] - range_start) as usize;
                written = written.max(hi - lo);
                part.clear();
                let (nonempty, longest) = x_record_bucket::<SET_PV>(
                    &mut part.spare_capacity_mut()[..hi - lo],
                    cell_slots,
                    overflowed,
                    &mut starts[first..first + cells],
                    pv,
                    first,
                    &mut hits[lo..hi],
                    hits_base as u32 + bucket_starts[b],
                );
                nonempty_count += nonempty;
                longest_chain = longest_chain.max(longest);
            }
            slot.written = slot.written.max(written);
            Some((nonempty_count, longest_chain))
        },
    );
    if statistics.iter().any(Option::is_none) {
        return Err(XRefused);
    }
    let nonempty_count: usize = statistics.iter().flatten().map(|&(count, _)| count).sum();
    let longest_chain = statistics
        .iter()
        .flatten()
        .map(|&(_, chain)| chain)
        .max()
        .unwrap_or(0);
    Ok((nonempty_count, longest_chain))
}

// The body of both builders above, so that BLOSUM62's keeps its constant matrix; `BLOCK` is the
// record's (`XRecord`; a unit test takes smaller blocks), `CHUNK` the least appends a run makes
// between its reports to `appended` (`X_COUNT_CHUNK`; a unit test takes 1, so that the runs'
// stops before the build's end show), `max_appends` the bound on the appends (`None`:
// `x_max_bucket_appends`; a unit test takes smaller ones, as `x_flat_of`).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (the loop),
// :787-849 (the appends), :1182-1242 (`finalize`)
// NCBI builds a query chunk's table on one thread before the search threads start
// (c++/src/algo/blast/api/prelim_stage.cpp:145-188 starts them for the search).
/// In `fill.parts` (line RG item X-bxmem-r; 1: on this thread), the same table slot for slot: the
/// query offsets in order cut into runs (`x_offset_parts`), each worker recording the runs it takes
/// into its own `XRecord` (`<= parts` records rather than one per run); when the backbone exceeds
/// `X_WAVE_CELLS` (word sizes 6 and 7), the build proceeds in waves of last letters (reusing the
/// workers' `XRecord` blocks and growing `hits` wave-by-wave so intermediate buffers stay one wave
/// wide instead of the whole table, cutting page faults and unmaps). A run stops where the build's
/// appends pass `x_max_bucket_appends` (`TooLarge` at any part or wave) or where the allocator
/// refuses the room it needs (`OutOfMemory`). On the final wave
/// (or the sole wave for word size 5), each run is read from its last append back and the records'
/// pages go back as they are read (`x_buckets_partition_wave`).
#[inline(always)]
fn x_buckets_with<S: CompressedScores, const BLOCK: usize, const CHUNK: usize>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    fill: XRecordFill<'_>,
    max_appends: Option<usize>,
) -> XBucketBuild {
    if !x_bucket_packs(query.len()) {
        return XBucketBuild::Declined;
    }
    let Some(header) = XHeader::new(word_size) else {
        return XBucketBuild::Built(None);
    };
    let backbone_size = header.backbone_size;
    let Some(matrix) = scores.score_matrix(header.alphabet) else {
        return XBucketBuild::Built(None);
    };
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let max_appends = max_appends.unwrap_or_else(|| x_max_bucket_appends(backbone_size));
    let pooled = fill.pooled;

    // The vectors in the count-and-fill builder's order: the starts (its counts) first, the hits
    // after the appends; the record of the appends is freed block by block in the partition (its
    // first block after the fill), the offsets' appends after the partition (they bound the list
    // of a cell's offsets moved to the scan order: a query offset appends to a cell at most twice).
    let kept = if pooled {
        x_flat_pool::<i32>().lend()
    } else if let Some(spare) = fill.spare {
        let (starts, hits, pv) = spare.take(fill.segments.map(|pool| &pool.dead));
        // `[X_STATS] BPLKPFLAT`'s `recycled` (`x_bplkpflat_print_summary`): the earlier table's
        // `starts` are reused when they have room for `backbone_size + 1` entries (`x_sized_on`).
        X_LKPFLAT_RECYCLED.fetch_add(
            u64::from(starts.capacity() > backbone_size),
            Ordering::Relaxed,
        );
        XFlatTableVectors { starts, hits, pv }
    } else {
        XFlatTableVectors::default()
    };
    // One more entry: the number of hits.
    let Ok(starts) = x_sized_on::<S, _>(kept.starts, backbone_size + 1, false) else {
        x_buckets_give_back(pooled, Vec::new(), kept.hits, kept.pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };
    let Ok(cuts) = XBucketCuts::new(word_size, locations, fill.parts) else {
        x_buckets_give_back(pooled, starts, kept.hits, kept.pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };
    let parts = fill.parts.min(cuts.len());
    let tasks = if fill.extra.is_some() {
        fill.parts.max(parts)
    } else {
        parts
    };

    let wave_letters = x_wave_letters(&header, X_WAVE_CELLS);
    let waves = header.alphabet.div_ceil(wave_letters);
    if waves == 1 {
        x_buckets_one_wave::<S, BLOCK, CHUNK>(
            &header,
            &words,
            word_size,
            query,
            cuts,
            fill,
            parts,
            tasks,
            max_appends,
            starts,
            kept.hits,
            kept.pv,
        )
    } else {
        x_buckets_waves::<BLOCK, CHUNK>(
            &header,
            &words,
            word_size,
            query,
            cuts,
            fill,
            parts,
            tasks,
            max_appends,
            wave_letters,
            waves,
            starts,
            kept.hits,
            kept.pv,
        )
    }
}

// No NCBI counterpart: avoids allocating a copy of `locations` for one-part builds (`fill.parts <= 1`).
enum XBucketCuts<'a> {
    Single(&'a [(i32, i32)]),
    Parts(Vec<Vec<(i32, i32)>>),
}

impl<'a> XBucketCuts<'a> {
    /// `XRefused` where the allocator refuses the room of the runs (`x_offset_parts`).
    fn new(word_size: usize, locations: &'a [(i32, i32)], parts: usize) -> Result<Self, XRefused> {
        Ok(if parts > 1 {
            Self::Parts(x_offset_parts(
                word_size,
                locations,
                x_bucket_pieces(parts),
            )?)
        } else {
            Self::Single(locations)
        })
    }

    fn len(&self) -> usize {
        match self {
            Self::Single(_) => 1,
            Self::Parts(parts) => parts.len(),
        }
    }

    fn part(&self, index: usize) -> &[(i32, i32)] {
        match self {
            Self::Single(locations) => locations,
            Self::Parts(parts) => &parts[index],
        }
    }
}

// No NCBI counterpart: Pass-1 append accounting shared by `x_buckets_one_wave`, `x_buckets_waves`
// wave 0, and `x_buckets_waves` later waves.
struct XRunAppendState<'a, const BLOCK: usize, const CHUNK: usize> {
    worker: &'a mut XWorkerRecord<BLOCK>,
    mark: (usize, usize),
    offsets_start: usize,
    prior: usize,
    max_appends: usize,
    parts: usize,
    appended: &'a std::sync::atomic::AtomicUsize,
    stopped: &'a std::sync::atomic::AtomicBool,
    /// The lender that the record pays for its fresh pages (`XRecord::pay`).
    dead: Option<&'a XDeadHits>,
    run_appends: usize,
    reported: usize,
    stop: bool,
}

impl<'a, const BLOCK: usize, const CHUNK: usize> XRunAppendState<'a, BLOCK, CHUNK> {
    fn new(
        worker: &'a mut XWorkerRecord<BLOCK>,
        prior: usize,
        max_appends: usize,
        parts: usize,
        appended: &'a std::sync::atomic::AtomicUsize,
        stopped: &'a std::sync::atomic::AtomicBool,
        dead: Option<&'a XDeadHits>,
    ) -> Self {
        let mark = worker.targets.mark();
        let offsets_start = worker.per_offset.len();
        Self {
            worker,
            mark,
            offsets_start,
            prior,
            max_appends,
            parts,
            appended,
            stopped,
            dead,
            run_appends: 0,
            reported: 0,
            stop: false,
        }
    }

    #[inline(always)]
    fn record_offset(&mut self, offset: i32, emit: impl FnOnce(&mut XRecord<BLOCK>)) -> bool {
        // One check per offset of the allocator's refusal (`XRecord::refused`), before its appends:
        // a record refused its room when made, or at an earlier offset (whose appends it wrote over
        // its own entries, `XRecord::void_room`), makes no more; its run stops, and so do the others
        // (`stopped`); the build ends out of memory (`x_workers_stop`).
        if self.worker.targets.refused {
            self.stop = true;
            return false;
        }
        let before = self.worker.targets.len();
        emit(&mut self.worker.targets);
        self.worker.targets.pay(self.dead);
        let appends = self.worker.targets.len() - before;
        if appends != 0 {
            if !x_try_push(&mut self.worker.per_offset, (offset, appends as u32)) {
                self.worker.targets.refused = true;
            }
            self.run_appends += appends;
        }
        if self.prior + self.run_appends > self.max_appends {
            self.stop = true;
            return false;
        }
        if self.parts > 1 && self.run_appends - self.reported >= CHUNK {
            let more = self.run_appends - std::mem::replace(&mut self.reported, self.run_appends);
            if self.appended.fetch_add(more, Ordering::Relaxed) + more > self.max_appends
                || self.stopped.load(Ordering::Relaxed)
            {
                self.stop = true;
                return false;
            }
        }
        true
    }

    /// Stops the run where the allocator refused the room of a value it keeps (`false`, as
    /// `record_offset` returns where the run stops).
    fn refuse(&mut self) -> bool {
        self.worker.targets.refused = true;
        self.stop = true;
        false
    }

    fn finish(mut self, part: usize, buckets: usize) {
        // A refusal at the run's last offset (`record_offset` checks before each offset's appends).
        self.stop |= self.worker.targets.refused;
        if self.stop {
            self.stopped.store(true, Ordering::Relaxed);
        } else if self.parts > 1 && self.run_appends > self.reported {
            let more = self.run_appends - self.reported;
            if self.appended.fetch_add(more, Ordering::Relaxed) + more > self.max_appends {
                self.stopped.store(true, Ordering::Relaxed);
                self.stop = true;
            }
        }
        if self.stop {
            self.worker.stop = true;
        } else {
            let cursors = x_bucket_starts(self.worker.targets.blocks_from(self.mark), buckets);
            self.worker.runs.push(XClaimedRun {
                part,
                offsets_start: self.offsets_start,
                offsets_end: self.worker.per_offset.len(),
                cursors,
            });
        }
    }
}

// No NCBI counterpart: gives pooled vectors back on `TooLarge` or `OutOfMemory` (`x_buckets_with`,
// `x_buckets_one_wave`, `x_buckets_waves`, `x_bx_buckets_with`). The hits are dropped, not pooled:
// past the bound they hold the earlier waves' hits (up to the bound x 4 B), and on targets where
// the pool keeps large vectors they would stay resident while the reference table is built.
fn x_buckets_give_back<H: XPooledOffset + Default>(
    pooled: bool,
    mut starts: Vec<u32>,
    hits: Vec<H>,
    mut pv: Vec<u32>,
) {
    drop(hits);
    if pooled {
        let vectors = XFlatTableVectors::arena_sized(&mut starts, &mut Vec::<H>::new(), &mut pv);
        let refused = x_flat_pool::<H>().take_back(vectors).err();
        drop(refused);
    }
}

// No NCBI counterpart: seeds a build's `record_pool` with any buffers kept in `segments`.
fn x_seed_record_pool<const BLOCK: usize>(segments: Option<&XSegmentPool>) -> XRecordPool<BLOCK> {
    let seeded = segments
        .map(|pool| {
            pool.take_all()
                .into_iter()
                .map(|seg| (XRecord::from_first(seg), Vec::new()))
                .collect()
        })
        .unwrap_or_default();
    Mutex::new(seeded)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Single-wave record fill (word size 5: `backbone_size <= X_WAVE_CELLS`).
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn x_buckets_one_wave<S: CompressedScores, const BLOCK: usize, const CHUNK: usize>(
    header: &XHeader,
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    cuts: XBucketCuts<'_>,
    fill: XRecordFill<'_>,
    parts: usize,
    tasks: usize,
    max_appends: usize,
    mut starts: Vec<u32>,
    kept_hits: Vec<i32>,
    kept_pv: Vec<u32>,
) -> XBucketBuild {
    let backbone_size = header.backbone_size;
    let buckets = backbone_size.div_ceil(1 << X_BUCKET_SHIFT);
    let run_count = cuts.len();
    let pooled = fill.pooled;
    let appended = std::sync::atomic::AtomicUsize::new(0);
    let stopped = std::sync::atomic::AtomicBool::new(false);
    let first_cap = if parts > 1 {
        x_mapped_record_entries()
    } else {
        x_mapped_record_entries().max(fill.appends.min(max_appends + 1))
    };
    let per_offset_cap = if fill.appends > 0 { query.len() } else { 0 };
    let record_pool: XRecordPool<BLOCK> = x_seed_record_pool(fill.segments);
    let workers_out: XWorkerOut<BLOCK> = Mutex::new(Vec::new());
    let _ = XBucketPasses::latched(tasks, fill.extra).run(
        run_count,
        false,
        || XWorkerCollector::new(&record_pool, &workers_out, first_cap, per_offset_cap),
        |collector, part| {
            let worker = collector.record_mut();
            let prior = if parts > 1 { 0 } else { worker.targets.len() };
            let mut state = XRunAppendState::<BLOCK, CHUNK>::new(
                worker,
                prior,
                max_appends,
                parts,
                &appended,
                &stopped,
                fill.segments.map(|pool| &pool.dead),
            );
            for &segment in cuts.part(part) {
                let complete = x_for_each_offset(word_size, query, &[segment], |offset, word| {
                    state.record_offset(offset, |targets| words.for_each_word(word, targets))
                });
                if !complete {
                    break;
                }
            }
            state.finish(part, buckets);
        },
    );
    drop(cuts);
    let workers = x_into_inner(workers_out);
    let total: usize = workers.iter().map(|w| w.targets.len()).sum();
    let keep_segments = parts > 1
        && fill.segments.is_some()
        && total.saturating_mul(std::mem::size_of::<u32>()) <= X_MAPPED_BYTES;
    let mut unused_segments: Vec<XFirst> = if keep_segments {
        std::mem::take(&mut *x_lock(&record_pool))
            .into_iter()
            .map(|(targets, _)| targets.into_first())
            .collect()
    } else {
        drop(std::mem::take(&mut *x_lock(&record_pool)));
        Vec::new()
    };
    if workers.iter().any(|w| w.stop) || total > max_appends {
        let stop = x_workers_stop(&workers);
        #[cfg(test)]
        if let XFlatStop::TooLarge = stop {
            X_APPENDS_AT_TOO_LARGE.with(|made| made.set(total));
        }
        drop(workers);
        drop(unused_segments);
        x_buckets_give_back(pooled, starts, kept_hits, kept_pv);
        return XBucketBuild::Built(Some(stop.x_built()));
    }

    let pv = x_zeroed_on(kept_pv, (backbone_size >> PV_ARRAY_BTS) + 1);
    if fill.spare.is_some() && kept_hits.capacity() != 0 && kept_hits.capacity() >= total {
        X_LKPFLAT_RECYCLED_HITS.fetch_add(1, Ordering::Relaxed);
    }
    let (mut pv, mut hits) = match pv {
        Ok(pv) => match x_sized_on::<S, _>(kept_hits, total, pooled) {
            Ok(hits) => (pv, hits),
            Err(XRefused) => {
                drop(workers);
                drop(unused_segments);
                x_buckets_give_back(pooled, starts, Vec::<i32>::new(), pv);
                return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
            }
        },
        Err(XRefused) => {
            drop(workers);
            drop(unused_segments);
            x_buckets_give_back(pooled, starts, kept_hits, Vec::new());
            return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
        }
    };
    let passes = XBucketPasses::latched(parts, None);
    let keep_first_max = if parts == 1 {
        usize::MAX
    } else if keep_segments {
        x_pool_keep_max_entries(parts)
    } else {
        0
    };
    let (bucket_starts, largest, firsts) = x_buckets_partition_wave::<BLOCK, false>(
        workers,
        run_count,
        buckets,
        XSlotsOut(hits.as_mut_ptr()),
        keep_first_max,
        parts,
        passes,
        &record_pool,
        None,
    );
    let fill_firsts = if keep_segments {
        unused_segments.extend(x_into_inner(firsts));
        if let Some(pool) = fill.segments {
            pool.keep_records(unused_segments);
        }
        Mutex::new(Vec::new())
    } else {
        firsts
    };
    let fill_pool: XFillScratchPool = Mutex::new(Vec::new());
    let filled = x_buckets_fill_wave::<true>(
        backbone_size,
        0,
        &bucket_starts,
        largest,
        &mut starts[..backbone_size],
        &mut hits[..],
        &mut pv[..],
        parts,
        passes,
        true,
        &fill_firsts,
        &fill_pool,
        false,
    );
    drop(fill_firsts);
    let Ok((nonempty_count, longest_chain)) = filled else {
        x_buckets_give_back(pooled, starts, hits, pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };
    starts[backbone_size] = total as u32;
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    x_pv_at_shift(&mut pv, backbone_size, pv_array_bts);

    XBucketBuild::Built(Some(XFlatBuild::Table(XFlatCompressedLookup {
        word_length: header.word_length as i32,
        compressed_alphabet_size: header.alphabet as i32,
        reciprocal_alphabet_size: header.reciprocal_alphabet_size,
        longest_chain,
        pv,
        pv_array_bts: pv_array_bts as i32,
        scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
        starts,
        hits,
    })))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Waved record fill (word sizes 6 and 7: `backbone_size > X_WAVE_CELLS`): processes last-letter
// waves in order, keeping each worker's `XRecord` blocks across waves `0..waves-1` and freeing them
// during the last wave's partition, while growing `hits` wave-by-wave via `reserve_exact` (`mremap`
// on Linux) without zero-filling or touching intermediate pages more than one wave wide.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn x_buckets_waves<const BLOCK: usize, const CHUNK: usize>(
    header: &XHeader,
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    cuts: XBucketCuts<'_>,
    fill: XRecordFill<'_>,
    parts: usize,
    tasks: usize,
    max_appends: usize,
    wave_letters: usize,
    waves: usize,
    mut starts: Vec<u32>,
    kept_hits: Vec<i32>,
    kept_pv: Vec<u32>,
) -> XBucketBuild {
    let backbone_size = header.backbone_size;
    let run_count = cuts.len();
    let pooled = fill.pooled;
    let appended = std::sync::atomic::AtomicUsize::new(0);
    let stopped = std::sync::atomic::AtomicBool::new(false);
    let first_cap = x_mapped_record_entries();
    let record_pool: XRecordPool<BLOCK> = x_seed_record_pool(fill.segments);
    let fill_pool: XFillScratchPool = Mutex::new(Vec::new());
    let empty_firsts: Mutex<Vec<XFirst>> = Mutex::new(Vec::new());

    // Wave 0 Pass 1: compute `XWordStart` once per query offset and record wave 0's appends,
    // running any `fill.extra` tasks (Karlin blocks) on the same one-latch pass.
    let wave0 = x_bucket_wave(0, wave_letters, header);
    let workers_out: Mutex<Vec<XWorkerRecord<BLOCK>>> = Mutex::new(Vec::new());
    let word_starts: Vec<Vec<XWordStart>> = XBucketPasses::latched(tasks, fill.extra).run(
        run_count,
        false,
        || XWorkerCollector::new(&record_pool, &workers_out, first_cap, 0),
        |collector, part| {
            let mut run_starts = Vec::new();
            let mut state = XRunAppendState::<BLOCK, CHUNK>::new(
                collector.record_mut(),
                0,
                max_appends,
                parts,
                &appended,
                &stopped,
                fill.segments.map(|pool| &pool.dead),
            );
            for &segment in cuts.part(part) {
                let complete = x_for_each_offset(word_size, query, &[segment], |offset, word| {
                    let Some(start) = words.word_start(word, offset) else {
                        return true;
                    };
                    if !x_try_push(&mut run_starts, start) {
                        return state.refuse();
                    }
                    state.record_offset(offset, |targets| {
                        words.for_each_word_from(&start, word, &wave0.letters, targets);
                    })
                });
                if !complete {
                    break;
                }
            }
            state.finish(part, wave0.buckets);
            run_starts
        },
    );
    drop(cuts);
    let wave0_workers = x_into_inner(workers_out);
    let wave0_total: usize = wave0_workers.iter().map(|w| w.targets.len()).sum();
    if wave0_workers.iter().any(|w| w.stop) || wave0_total > max_appends {
        let stop = x_workers_stop(&wave0_workers);
        #[cfg(test)]
        if let XFlatStop::TooLarge = stop {
            X_APPENDS_AT_TOO_LARGE.with(|made| made.set(wave0_total));
        }
        drop(wave0_workers);
        drop(word_starts);
        drop(record_pool);
        x_buckets_give_back(pooled, starts, kept_hits, kept_pv);
        return XBucketBuild::Built(Some(stop.x_built()));
    }

    // Hits vector: reuse pooled/spare buffer if it fits wave 0, else allocate a mapped block so later
    // waves' `reserve_exact` moves pages in place (`mremap`) without copying or zeroing.
    let hits = if kept_hits.capacity() != 0 && kept_hits.capacity() >= wave0_total {
        if fill.spare.is_some() {
            X_LKPFLAT_RECYCLED_HITS.fetch_add(1, Ordering::Relaxed);
        }
        let mut reused = kept_hits;
        reused.clear();
        Ok(reused)
    } else {
        drop(kept_hits);
        x_try_with_capacity(wave0_total.max(x_mapped_entries::<i32>()))
    };
    let Ok(mut hits) = hits else {
        drop(wave0_workers);
        drop(word_starts);
        drop(record_pool);
        x_buckets_give_back(pooled, starts, Vec::<i32>::new(), kept_pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };

    let mut word_starts = Some(word_starts);
    let mut first_wave = Some((wave0, wave0_workers, wave0_total));
    let mut hits_base = 0usize;
    let mut nonempty_count = 0usize;
    let mut longest_chain = 0i32;

    let run_waves = |passes: XBucketPasses<'_>| -> Result<(), XFlatStop> {
        for wave_index in 0..waves {
            let is_last = wave_index + 1 == waves;
            let (wave, workers, wave_total) = match first_wave.take() {
                Some(first) => first,
                None => {
                    let wave = x_bucket_wave(wave_index, wave_letters, header);
                    let prior = hits_base;
                    let workers_out: Mutex<Vec<XWorkerRecord<BLOCK>>> = Mutex::new(Vec::new());
                    let starts_ref = word_starts
                        .as_deref()
                        .expect("word_starts live until last wave");
                    let _ = passes.run(
                        run_count,
                        false,
                        || XWorkerCollector::new(&record_pool, &workers_out, first_cap, 0),
                        |collector, part| {
                            let mut state = XRunAppendState::<BLOCK, CHUNK>::new(
                                collector.record_mut(),
                                prior,
                                max_appends,
                                parts,
                                &appended,
                                &stopped,
                                fill.segments.map(|pool| &pool.dead),
                            );
                            for start in &starts_ref[part] {
                                let off = start.offset as usize;
                                let word = &query[off..off + word_size];
                                if !state.record_offset(start.offset, |targets| {
                                    words.for_each_word_from(start, word, &wave.letters, targets);
                                }) {
                                    break;
                                }
                            }
                            state.finish(part, wave.buckets);
                        },
                    );
                    if is_last {
                        drop(word_starts.take());
                        drop(std::mem::take(&mut *x_lock(&record_pool)));
                    }
                    let workers = x_into_inner(workers_out);
                    let wave_total: usize = workers.iter().map(|w| w.targets.len()).sum();
                    if workers.iter().any(|w| w.stop) || prior + wave_total > max_appends {
                        let stop = x_workers_stop(&workers);
                        #[cfg(test)]
                        if let XFlatStop::TooLarge = stop {
                            X_APPENDS_AT_TOO_LARGE.with(|made| made.set(prior + wave_total));
                        }
                        return Err(stop);
                    }
                    x_try_reserve_exact(&mut hits, wave_total)?;
                    (wave, workers, wave_total)
                }
            };
            if is_last {
                drop(word_starts.take());
                drop(std::mem::take(&mut *x_lock(&record_pool)));
            }
            debug_assert_eq!(hits.len(), hits_base);
            let out = XSlotsOut(hits.spare_capacity_mut().as_mut_ptr().cast::<i32>());
            let keep_last_segments = is_last
                && parts > 1
                && fill.segments.is_some()
                && (hits_base + wave_total).saturating_mul(std::mem::size_of::<u32>())
                    <= X_MAPPED_BYTES;
            let (bucket_starts, largest, firsts) = if is_last {
                x_buckets_partition_wave::<BLOCK, false>(
                    workers,
                    run_count,
                    wave.buckets,
                    out,
                    if keep_last_segments {
                        x_pool_keep_max_entries(parts)
                    } else {
                        0
                    },
                    parts,
                    passes,
                    &record_pool,
                    None,
                )
            } else {
                x_buckets_partition_wave::<BLOCK, true>(
                    workers,
                    run_count,
                    wave.buckets,
                    out,
                    0,
                    parts,
                    passes,
                    &record_pool,
                    None,
                )
            };
            if keep_last_segments {
                if let Some(pool) = fill.segments {
                    pool.keep_records(x_into_inner(firsts));
                }
            } else {
                drop(firsts);
            }
            // SAFETY: Pass 2 wrote every slot in `hits_base..hits_base + wave_total`.
            unsafe { hits.set_len(hits_base + wave_total) };
            let (wave_nonempty, wave_longest) = x_buckets_fill_wave::<false>(
                wave.cells.len(),
                hits_base,
                &bucket_starts,
                largest,
                &mut starts[wave.cells.start..wave.cells.end],
                &mut hits[hits_base..hits_base + wave_total],
                &mut [],
                parts,
                passes,
                is_last,
                &empty_firsts,
                &fill_pool,
                !is_last,
            )?;
            nonempty_count += wave_nonempty;
            longest_chain = longest_chain.max(wave_longest);
            hits_base += wave_total;
        }
        Ok(())
    };

    let waved = XBucketPasses::with_gang(parts, run_waves);

    drop(record_pool);
    drop(fill_pool);
    drop(word_starts);
    if let Err(stop) = waved {
        x_buckets_give_back(pooled, starts, hits, kept_pv);
        return XBucketBuild::Built(Some(stop.x_built()));
    }
    starts[backbone_size] = hits_base as u32;
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1213-1222 (`finalize`)
    let Ok(pv) = x_set_pv_from_starts(kept_pv, &starts, backbone_size, pv_array_bts) else {
        x_buckets_give_back(pooled, starts, hits, Vec::new());
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };

    XBucketBuild::Built(Some(XFlatBuild::Table(XFlatCompressedLookup {
        word_length: header.word_length as i32,
        compressed_alphabet_size: header.alphabet as i32,
        reciprocal_alphabet_size: header.reciprocal_alphabet_size,
        longest_chain,
        pv,
        pv_array_bts: pv_array_bts as i32,
        scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
        starts,
        hits,
    })))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1197-1235
// (`x_buckets_with`'s layout and fill of one bucket)
/// One bucket of the record fill (`x_buckets_with`): `hits` holds the bucket's partitioned appends
/// in order (`query offset << X_BUCKET_SHIFT | the cell's index in the bucket`) and receives the
/// bucket's final query offsets in cell order; `part` is scratch of the same length (`hits.len()`)
/// populated while counting each cell in one pass over `hits` (avoiding a separate copy pass before
/// counting); `starts` holds its cells' global starts from `slot`; `pv` holds its range's PV words
/// at `PV_ARRAY_BTS` (`first`: the bucket's first cell in the range; set when `SET_PV` is true).
/// Returns the bucket's non-empty cells and its longest chain.
/// A function of its slices (not inlined into the caller's closure, whose scratch comes from the
/// task's state): the compiler then knows that `part`, `slots` and `hits` do not alias, and keeps
/// the copy-and-count and fill loops unrolled.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn x_record_bucket<const SET_PV: bool>(
    part: &mut [std::mem::MaybeUninit<u32>],
    slots: &mut XCellSlots,
    overflowed: &mut Vec<u32>,
    starts: &mut [u32],
    pv: &mut [u32],
    first: usize,
    hits: &mut [i32],
    slot: u32,
) -> (usize, i32) {
    const MASK: u32 = (1 << X_BUCKET_SHIFT) - 1;
    assert_eq!(part.len(), hits.len());
    // Copy the bucket's partitioned appends into `part` and count each cell in a single pass so
    // `part` is not read twice before the scatter fill.
    slots.fill(0);
    for (dst, &from) in part.iter_mut().zip(hits.iter()) {
        let packed = from as u32;
        dst.write(packed);
        slots[(packed & MASK) as usize] += 1;
    }
    // SAFETY: `part.len() == hits.len()`, so the loop above initialized every entry of `part`.
    let part: &[u32] =
        unsafe { std::slice::from_raw_parts(part.as_ptr().cast::<u32>(), part.len()) };
    overflowed.clear();
    let mut nonempty_count = 0usize;
    let mut longest_chain = 0i32;
    let bucket_start = slot;
    let mut slot = slot;
    if SET_PV {
        debug_assert_eq!(first & PV_ARRAY_MASK, 0);
        let pv_base = first >> PV_ARRAY_BTS;
        let full_words = starts.len() >> PV_ARRAY_BTS;
        for w in 0..full_words {
            let base = w << PV_ARRAY_BTS;
            let mut pv_bits = 0u32;
            for bit in 0..32 {
                let cell = base + bit;
                let n = slots[cell];
                starts[cell] = slot;
                if n > 0 {
                    nonempty_count += 1;
                    longest_chain = longest_chain.max(n as i32);
                    pv_bits |= 1u32 << bit;
                    if n >= 8 {
                        overflowed.push(cell as u32);
                    }
                    slots[cell] = slot - bucket_start;
                    slot += n;
                }
            }
            if pv_bits != 0 {
                pv[pv_base + w] |= pv_bits;
            }
        }
        let rem_base = full_words << PV_ARRAY_BTS;
        let mut tail_bits = 0u32;
        for bit in 0..(starts.len() - rem_base) {
            let cell = rem_base + bit;
            let n = slots[cell];
            starts[cell] = slot;
            if n > 0 {
                nonempty_count += 1;
                longest_chain = longest_chain.max(n as i32);
                tail_bits |= 1u32 << bit;
                if n >= 8 {
                    overflowed.push(cell as u32);
                }
                slots[cell] = slot - bucket_start;
                slot += n;
            }
        }
        if tail_bits != 0 {
            pv[pv_base + full_words] |= tail_bits;
        }
    } else {
        for (cell, (start, count)) in starts.iter_mut().zip(slots.iter_mut()).enumerate() {
            let n = *count;
            *start = slot;
            if n > 0 {
                nonempty_count += 1;
                longest_chain = longest_chain.max(n as i32);
                if n >= 8 {
                    overflowed.push(cell as u32);
                }
                *count = slot - bucket_start;
                slot += n;
            }
        }
    }
    let out = hits.as_mut_ptr();
    for &packed in part {
        let at = &mut slots[(packed & MASK) as usize];
        let dst_slot = *at;
        *at = dst_slot + 1;
        // SAFETY: a cell's cursor starts at `starts[cell] - bucket_start` and moves on once per
        // append to the cell, which the counts counted, so it stays within `0..hits.len()`.
        unsafe {
            out.add(dst_slot as usize)
                .write((packed >> X_BUCKET_SHIFT) as i32)
        };
    }
    // A cursor ends at the cell's end.
    for &cell in overflowed.iter() {
        let cell = cell as usize;
        let begin = (starts[cell] - bucket_start) as usize;
        let end = slots[cell] as usize;
        x_to_scan_order(&mut hits[begin..end]);
    }
    (nonempty_count, longest_chain)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1213-1222
// NCBI sets each non-empty cell's bit at the shift `finalize` chose from the counts; the bucket
// fills set the bits as they lay out the cells, before all the counts are known, at `PV_ARRAY_BTS`.
/// `pv`, the bits of a backbone of `backbone_size` cells at shift `PV_ARRAY_BTS` (cell i: word
/// `i >> PV_ARRAY_BTS`, bit `i & PV_ARRAY_MASK`), made the array at shift `pv_array_bts` (word
/// `i >> pv_array_bts`, the same bit): word w the OR of the words `w << d` to `(w + 1) << d` (d the
/// shifts' difference; whole words, as the shifts are), in place (word w reads only words at or past
/// it), cut to `(backbone_size >> pv_array_bts) + 1` words. Unchanged at `PV_ARRAY_BTS`.
fn x_pv_at_shift(pv: &mut Vec<u32>, backbone_size: usize, pv_array_bts: usize) {
    let d = pv_array_bts - PV_ARRAY_BTS;
    if d == 0 {
        return;
    }
    let words = (backbone_size >> pv_array_bts) + 1;
    for w in 0..words {
        let to = ((w + 1) << d).min(pv.len());
        pv[w] = pv[w << d..to].iter().fold(0, |bits, &word| bits | word);
    }
    pv.truncate(words);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1213-1222 (`finalize`)
// Builds the presence vector one 32-bit word per 32 backbone cells from `starts`, then folds it
// to `pv_array_bts` when the table is sparse; `XRefused` where the allocator refuses its vector.
fn x_set_pv_from_starts(
    kept_pv: Vec<u32>,
    starts: &[u32],
    backbone_size: usize,
    pv_array_bts: usize,
) -> Result<Vec<u32>, XRefused> {
    let mut pv = x_zeroed_on(kept_pv, (backbone_size >> PV_ARRAY_BTS) + 1)?;
    let full_words = backbone_size >> PV_ARRAY_BTS;
    for w in 0..full_words {
        let base = w << PV_ARRAY_BTS;
        let slice = &starts[base..base + 33];
        let mut bits = 0u32;
        for bit in 0..32 {
            bits |= u32::from(slice[bit + 1] > slice[bit]) << bit;
        }
        pv[w] = bits;
    }
    let rem_base = full_words << PV_ARRAY_BTS;
    let mut tail_bits = 0u32;
    for bit in 0..(backbone_size - rem_base) {
        tail_bits |= u32::from(starts[rem_base + bit + 1] > starts[rem_base + bit]) << bit;
    }
    pv[full_words] = tail_bits;
    x_pv_at_shift(&mut pv, backbone_size, pv_array_bts);
    Ok(pv)
}

// No NCBI counterpart: the entries of a chunk of `XBucketChunks`, and its bytes.
const X_BX_CHUNK: u32 = 64;
const X_BX_CHUNK_BYTES: usize = X_BX_CHUNK as usize * std::mem::size_of::<u32>();

// No NCBI counterpart: memory only (line RG-X item M8-FIX-W6HSAP); it changes no value NCBI
// computes.
/// The groups of consecutive buckets of BLASTX's bucket fill (`XBucketChunks`) whose chunks are
/// cut from units of their own, so that where the hits are made anew an arena the pool would not
/// keep goes back to the system while the fill places its buckets (`XBxReturns`), not all of it at
/// the fill's end: a layout size, the same for every input, thread count and part count (word size
/// 5: 47 buckets a group, 6: 62, 7: 611). A part holds up to a partly filled page per group, about
/// 1 MiB with pages of 64 KiB (some aarch64 kernels).
const X_BX_GROUPS: usize = 16;

// No NCBI counterpart: memory only (`X_BX_GROUPS`).
/// The chunks of a slot of the block table (`XBxSlot`; 4 KiB), as a power of two.
const X_BX_SLOT_SHIFT: u32 = 4;
const X_BX_SLOT_CHUNKS: usize = 1 << X_BX_SLOT_SHIFT;
const X_BX_SLOT: usize = X_BX_SLOT_CHUNKS * X_BX_CHUNK_BYTES;
/// The least of an arena that goes back at once (`XBxReturns`): a group's runs of units end where
/// such a block does, so that few blocks wait for two groups.
const X_BX_BLOCK: usize = 1 << 20;
/// The most blocks of a slab, and those of each whose pages can be returned: 32 MiB, which glibc
/// maps unless a heap has the room free (`XBxArena::add_slab`).
const X_BX_SLAB_BLOCKS: usize = 32;
const X_BX_SLAB_SLOTS: usize = X_BX_SLAB_BLOCKS * X_BX_BLOCK / X_BX_SLOT;

const _: () = assert!(X_BX_SLAB_BLOCKS * X_BX_BLOCK + 4096 == X_MAPPED_BYTES);

// No NCBI counterpart: memory only (`XBxArena::units`).
/// What a unit of an arena holds: no page; pages of an earlier build; from `X_BX_CUT` on, chunks of
/// this build's group `state - X_BX_CUT`.
const X_BX_HOLE: u8 = 0;
const X_BX_RESIDENT: u8 = 1;
const X_BX_CUT: u8 = 2;

const _: () = assert!(X_BX_GROUPS + X_BX_CUT as usize <= u8::MAX as usize + 1);

// No NCBI counterpart: memory only (`X_BX_GROUPS`).
/// How BLASTX's bucket fill (`x_bx_buckets_with`) cuts its parts' chunks (`XBucketChunks`), decided
/// once per build on the build's thread.
#[derive(Clone, Copy)]
struct XBxLayout {
    /// The buckets of a group (the last group may have fewer) and the number of groups.
    per_group: usize,
    groups: usize,
    /// The bytes of a page where a slab's pages can be returned, else 0.
    page: usize,
    /// The bytes of a unit, the least a group cuts: a page, so that a unit holds pages whole or
    /// not at all, or a slot where no page can be returned.
    unit: usize,
}

impl XBxLayout {
    /// `X_BX_GROUPS` groups where a slab is a block glibc maps, whose pages can be returned.
    /// Elsewhere (WebAssembly, musl, macOS, Windows, 32-bit glibc; a test's `X_TEST_UNMAPPED`) one
    /// group, so that the chunks lie in the order they are opened: a WebAssembly memory keeps every
    /// page it grows by.
    fn new(buckets: usize) -> Self {
        let buckets = buckets.max(1);
        let page = if x_mapped_record_entries() == 0 {
            0
        } else {
            x_bx_page()
        };
        let per_group = if page == 0 {
            buckets
        } else {
            buckets.div_ceil(X_BX_GROUPS)
        };
        Self {
            per_group,
            groups: buckets.div_ceil(per_group),
            page,
            unit: if page == 0 { X_BX_SLOT } else { page },
        }
    }

    /// Whether the pages of a unit can be returned, and an arena is kept between builds.
    fn returns_pages(&self) -> bool {
        self.page != 0
    }

    /// The first units of an arena, each one group's own (its home), which no other group cuts, so
    /// that a kept arena's resident pages do not drift from one group's place to another's.
    fn homes(&self) -> usize {
        if self.returns_pages() {
            X_BX_GROUPS
        } else {
            1
        }
    }

    fn unit_chunks(&self) -> u32 {
        (self.unit / X_BX_CHUNK_BYTES) as u32
    }

    fn block_units(&self) -> usize {
        X_BX_BLOCK / self.unit
    }

    /// Per bucket: its group, so that a chunk's opening divides by no `per_group`.
    fn group_of(&self, buckets: usize) -> Vec<u8> {
        (0..buckets).map(|b| (b / self.per_group) as u8).collect()
    }
}

// No NCBI counterpart: memory only (`XBxLayout::page`).
/// The bytes of a page where glibc maps a slab and a page is whole slots, else 0.
fn x_bx_page() -> usize {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        let page = rustix::param::page_size();
        if crate::utils::x_mapped::x_is_mapped(X_MAPPED_BYTES)
            && page.is_multiple_of(X_BX_SLOT)
            && X_BX_BLOCK.is_multiple_of(page)
        {
            return page;
        }
    }
    0
}

// A bucket's first cell starts a PV word (`x_bx_fill_run`).
const _: () = assert!(X_BUCKET_SHIFT as usize >= PV_ARRAY_BTS);

// No NCBI counterpart: memory only; the room of one part's chunks (`XBucketChunks`).
/// The slabs a part's chunks are cut from, in units (`XBxLayout::unit`): it grows by a slab, and
/// no unit moves. Where pages can be returned it is kept between builds (`X_BX_ARENAS`) with the
/// units that hold pages.
#[derive(Default)]
struct XBxArena {
    slabs: Vec<XBxSlab>,
    /// Per unit that a group's home or run has covered, in any build: what it holds (`X_BX_HOLE`).
    units: Vec<u8>,
    /// The units of the slabs.
    room: usize,
    /// The most bytes of chunks that one build opened here: what the pool counts it as.
    used: usize,
}

// No NCBI counterpart: memory only (`XBxArena`).
/// A slab of an arena: its room (empty: its entries are written and read by address), the address
/// of its first unit, exposed (`std::ptr::with_exposed_provenance`), and that unit's number.
struct XBxSlab {
    room: Vec<u32>,
    at: usize,
    first: usize,
}

impl XBxArena {
    /// An arena of one slab, its homes covered.
    fn new(layout: XBxLayout) -> Result<Self, XRefused> {
        let mut arena = Self::default();
        arena.add_slab(layout)?;
        arena.units.resize(layout.homes(), X_BX_HOLE);
        Ok(arena)
    }

    /// One more slab: of `X_BX_SLAB_BLOCKS` blocks off transparent huge pages (a unit's first entry
    /// would fault 2 MiB), no page of them resident (glibc may serve the block from a heap's room
    /// that earlier blocks wrote); where no page can be returned, as many units as the arena has, at
    /// most that many blocks.
    fn add_slab(&mut self, layout: XBxLayout) -> Result<(), XRefused> {
        let (units, align) = if layout.returns_pages() {
            (X_BX_SLAB_BLOCKS * layout.block_units(), layout.page)
        } else {
            let most = X_BX_SLAB_BLOCKS * layout.block_units();
            (self.room.clamp(1, most), X_BX_CHUNK_BYTES)
        };
        x_try_reserve(&mut self.slabs, 1)?;
        // The whole slab's at once: `grow` allocates nothing between two growths of the block
        // table (`XBxChunkStore::slots`), which can then grow in place at a heap's end.
        let more = self.room + units - self.units.len();
        x_try_reserve(&mut self.units, more)?;
        let mut room: Vec<u32> =
            x_try_with_capacity((units * layout.unit + align) / std::mem::size_of::<u32>())?;
        if layout.returns_pages() {
            x_no_huge_pages(&room);
            let bytes = room.capacity() * std::mem::size_of::<u32>();
            crate::utils::x_mapped::x_return_pages(room.as_ptr().cast(), bytes);
        }
        let at = room
            .as_mut_ptr()
            .expose_provenance()
            .next_multiple_of(align);
        self.slabs.push(XBxSlab {
            room,
            at,
            first: self.room,
        });
        self.room += units;
        Ok(())
    }

    /// The place of unit `unit`'s first slot (`XBxSlot::place`).
    fn place(&self, unit: usize, layout: XBxLayout) -> u32 {
        let slab = self.slabs.partition_point(|slab| slab.first <= unit) - 1;
        let slot = (unit - self.slabs[slab].first) * (layout.unit / X_BX_SLOT);
        (slab * X_BX_SLAB_SLOTS + slot) as u32
    }

    #[inline(always)]
    fn at(&self, place: u32) -> usize {
        let place = place as usize;
        self.slabs[place / X_BX_SLAB_SLOTS].at + place % X_BX_SLAB_SLOTS * X_BX_SLOT
    }

    /// Covers the units past the covered ones up to a block's end (fewer where a small slab ends).
    fn grow(&mut self, layout: XBxLayout) -> Result<std::ops::Range<usize>, XRefused> {
        if self.units.len() == self.room {
            self.add_slab(layout)?;
        }
        let from = self.units.len();
        let block = layout.block_units();
        self.units
            .resize(self.room.min((from / block + 1) * block), X_BX_HOLE);
        Ok(from..self.units.len())
    }

    /// Returns to the system the pages of `blocks` (ascending), one call a run of adjacent blocks
    /// of a slab. The caller reads none of their entries again.
    fn release(&self, blocks: &[u32]) {
        const ENTRIES: usize = X_BX_BLOCK / std::mem::size_of::<u32>();
        let slab = |block: u32| block as usize / X_BX_SLAB_BLOCKS;
        for run in blocks.chunk_by(|&a, &b| a + 1 == b && slab(a) == slab(b)) {
            let XBxSlab { room, at, .. } = &self.slabs[slab(run[0])];
            let base = room.as_ptr().addr();
            let from = (at - base) / std::mem::size_of::<u32>()
                + run[0] as usize % X_BX_SLAB_BLOCKS * ENTRIES;
            x_release_raw::<u32>(base, room.capacity(), from, from + run.len() * ENTRIES);
        }
    }
}

// No NCBI counterpart: memory only (`X_BX_GROUPS`).
/// What the fill still reads of an arena that the pool would not keep (`x_bx_pay`), whose pages go
/// back as it places the buckets.
struct XBxReturns {
    /// Per block of `X_BX_BLOCK` bytes: its units whose group is not placed yet.
    left: Vec<AtomicU32>,
    /// Per group: the blocks that hold its units, ascending, with their number in each.
    groups: Vec<Vec<(u32, u32)>>,
}

// No NCBI counterpart: the idle arenas of `XBucketChunks`, kept between builds.
/// The idle arenas of BLASTX's bucket fill, shared by all threads (`utils/x_mapped.rs` module
/// header, idle bound `x_pool_idle_bytes`): a run takes its arena from here and gives it back
/// when it is dropped, after the fill (where the hits are made anew, one that this bound would free
/// then returns its pages during the fill instead, `x_bx_pay`), so that a build maps, touches and
/// unmaps no arena an earlier build left. Each mapped once per build (a run per thread, all threads
/// on one table at K = 1), they cost BLASTX-fast of 800 cDNAs x 8 yeast proteins at 32 threads
/// 1.46 s against 0.86 s with glibc's arenas reused (node 1, 2026-12-01): each map and unmap waits
/// for every thread's page faults and stops them (sys 2.73 s against 1.89).
static X_BX_ARENAS: Mutex<crate::utils::x_mapped::XIdle<XBxArena>> =
    Mutex::new(crate::utils::x_mapped::XIdle::new());

// No NCBI counterpart: memory only.
/// The idle bound of `X_BX_ARENAS` (`x_pool_idle_bytes`; a test's `X_TEST_BX_IDLE`).
fn x_bx_idle_bytes() -> usize {
    #[cfg(all(
        test,
        target_os = "linux",
        target_env = "gnu",
        target_pointer_width = "64"
    ))]
    if let Some(bytes) = X_TEST_BX_IDLE.get() {
        return bytes;
    }
    x_pool_idle_bytes()
}

// No NCBI counterpart: memory only (`X_BX_GROUPS`).
/// A group of buckets of `XBucketChunks`, whose chunks fill its units in the order they are opened.
struct XBxGroup {
    /// Its next chunk; at a unit's start (0 at first) it cuts a unit instead.
    next: u32,
    /// The address of `next`'s first entry, exposed (none at a unit's start), so that opening a
    /// chunk does not read the block table for it.
    at: usize,
    /// The units it cuts next, reserved for it.
    run: std::ops::Range<usize>,
}

// No NCBI counterpart: memory only (`XBxChunkStore::slots`).
/// A slot of the block table: its place in the arena (slab `place / X_BX_SLAB_SLOTS`, that slab's
/// slot `place % X_BX_SLAB_SLOTS`), and per chunk the next chunk of its bucket (`u32::MAX` after its
/// last). One table, so that no second one that grows keeps it from growing in place.
#[derive(Clone, Copy)]
struct XBxSlot {
    place: u32,
    link: [u32; X_BX_SLOT_CHUNKS],
}

// No NCBI counterpart: BLASTX's bucket fill (`x_bx_buckets_on`) keeps no record of the appends.
/// The appends of BLASTX's bucket fill, each written as it is made into the chunks of its bucket
/// of 2^`X_BUCKET_SHIFT` cells, as `query offset << 16 | the cell's index in its bucket`. A
/// bucket's chunks (`XBxChunkStore`) are linked in the order of their entries, which is the order
/// of the appends.
struct XBucketChunks {
    /// Per bucket: the address its next entry takes, exposed. One at a chunk's start (0 before the
    /// bucket's first entry; chunks are aligned to their size) opens a chunk: a bucket's next entry
    /// is never the first of the chunk it fills.
    next: Vec<usize>,
    /// The buckets' chunks, apart from `next`: opening a chunk (`XBxChunkStore::open`) reaches no
    /// `next`.
    store: XBxChunkStore,
    /// The query offset of the appends being made, above the cells' indices.
    high: u32,
    total: usize,
}

// No NCBI counterpart: the arena and the chunks of `XBucketChunks`.
/// The buckets' chunks of BLASTX's bucket fill, those of a group of buckets (`X_BX_GROUPS`) cut
/// from units of its own (`XBxLayout`). Chunk `slot << X_BX_SLOT_SHIFT | k` is the `k`th of the
/// slot at `slots[slot].place`. A unit is zeroed when it is cut (`cut`), not before, so that only the
/// pages the chunks use are touched.
struct XBxChunkStore {
    arena: XBxArena,
    /// The block table.
    slots: Vec<XBxSlot>,
    /// Per bucket: its first and last chunks (`u32::MAX` before the first) and its number of
    /// chunks.
    first: Vec<u32>,
    last: Vec<u32>,
    chunks: Vec<u32>,
    /// Per group of buckets: its units.
    groups: Vec<XBxGroup>,
    /// Per bucket: its group (`XBxLayout::group_of`).
    group_of: Vec<u8>,
    /// The arena's covered units when the build began: only these hold an earlier build's pages, or
    /// are holes no group reserves.
    kept: usize,
    /// Of these, past the homes: the resident units from here on are in no group's run yet.
    resident: usize,
    /// The resident units before this one are all cut.
    uncut: usize,
    /// The holes from here on are in no group's run yet.
    holes: usize,
    /// What the fill still reads, where the arena's pages go back during it (`x_bx_pay`).
    returns: Option<XBxReturns>,
    layout: XBxLayout,
    /// The allocator refused the room of a chunk (`XRefused`): the appends that need one are
    /// written over the arena's first chunk (`void_entry`), and the build ends out of memory
    /// (`x_bx_buckets_with`, one check per query offset).
    refused: bool,
}

impl XBucketChunks {
    /// A cell's index in its bucket (`cell & MASK`).
    const MASK: u32 = (1 << X_BUCKET_SHIFT) - 1;

    /// No buckets' chunks yet, cut as `layout` says from an idle arena of `X_BX_ARENAS`, else from
    /// a new one; `refused` where the allocator refuses it (its part then makes no appends,
    /// `x_bx_buckets_with`).
    fn new(buckets: usize, layout: XBxLayout) -> Self {
        let idle = if layout.returns_pages() {
            x_lock(&X_BX_ARENAS).take::<false>(X_BX_SLAB_BLOCKS * X_BX_BLOCK, |_, _| true)
        } else {
            None
        };
        let arena = match idle {
            Some((arena, _)) => Ok(arena),
            None => XBxArena::new(layout),
        };
        Self::on(arena, buckets, layout)
    }

    /// No buckets' chunks yet, in `arena`; `refused` where the allocator refused it.
    fn on(arena: Result<XBxArena, XRefused>, buckets: usize, layout: XBxLayout) -> Self {
        let refused = arena.is_err();
        let arena = arena.unwrap_or_default();
        let homes = layout.homes();
        let groups = (0..layout.groups)
            .map(|_| XBxGroup {
                next: 0,
                at: 0,
                run: 0..0,
            })
            .collect();
        Self {
            next: vec![0; buckets],
            store: XBxChunkStore {
                kept: arena.units.len(),
                arena,
                slots: Vec::new(),
                first: vec![u32::MAX; buckets],
                last: vec![u32::MAX; buckets],
                chunks: vec![0; buckets],
                groups,
                group_of: layout.group_of(buckets),
                resident: homes,
                uncut: homes,
                holes: homes,
                returns: None,
                layout,
                refused,
            },
            high: 0,
            total: 0,
        }
    }

    /// The appends of `cell_of(item)` for `items`, in order: each written as `high | its index in
    /// its bucket` into its bucket's next entry. The loop ends at the first append that opens a
    /// chunk and leaves the rest to `append_opening`: V8 keeps no register across a Wasm call, so
    /// a loop that called `open` stored and reloaded its values for each append (more cycles than
    /// reading them from `self`).
    #[inline(always)]
    fn append<T: Copy>(&mut self, items: &[T], cell_of: impl Fn(T) -> u32 + Copy) {
        self.total += items.len();
        let rest = self.write::<false, T>(items, cell_of);
        if !rest.is_empty() {
            self.append_opening(rest, cell_of);
        }
    }

    /// `append`'s appends from the first that opens a chunk. Out of line, so that `append`'s loop
    /// keeps no value across a call; a bucket's first append and every 64th after it open a chunk.
    #[cold]
    #[inline(never)]
    fn append_opening<T: Copy>(&mut self, items: &[T], cell_of: impl Fn(T) -> u32) {
        self.write::<true, T>(items, cell_of);
    }

    /// Writes the appends of `items` in order, up to the first that opens a chunk unless `OPENS`;
    /// returns those left.
    #[inline(always)]
    fn write<'a, const OPENS: bool, T: Copy>(
        &mut self,
        items: &'a [T],
        cell_of: impl Fn(T) -> u32,
    ) -> &'a [T] {
        let high = self.high;
        let next = &mut self.next[..];
        for (i, &item) in items.iter().enumerate() {
            let cell = cell_of(item);
            let b = (cell >> X_BUCKET_SHIFT) as usize;
            let mut at = next[b];
            if at & (X_BX_CHUNK_BYTES - 1) == 0 {
                if !OPENS {
                    return &items[i..];
                }
                at = self.store.open(b);
            }
            // SAFETY: `at` is the entry `open` returned, or follows an entry written in the same
            // chunk (it is not at a chunk's start). A chunk lies in a unit of a slab this part's
            // arena owns, which neither moves nor is freed while the part is, at an address
            // exposed when the slab was made; no reference covers the slab's room, and no other
            // thread reaches it while the part appends (`&mut self`).
            unsafe {
                std::ptr::with_exposed_provenance_mut::<u32>(at).write(high | (cell & Self::MASK));
            }
            next[b] = at + std::mem::size_of::<u32>();
        }
        &[]
    }

    /// The entries of bucket `b`.
    fn count(&self, b: usize) -> u32 {
        const SIZE: u32 = std::mem::size_of::<u32>() as u32;
        match self.store.chunks[b] {
            0 => 0,
            // The address's low bits alone, in 32-bit steps: the fill asks this of each bucket and
            // part. A full chunk's next entry is at the next chunk's start.
            n => {
                let last = (self.next[b] as u32 / SIZE).wrapping_sub(1) % X_BX_CHUNK;
                (n - 1) * X_BX_CHUNK + last + 1
            }
        }
    }

    /// `visit(entry)` for the entries of bucket `b`, in order.
    #[inline(always)]
    fn for_each(&self, b: usize, mut visit: impl FnMut(u32)) {
        let store = &self.store;
        let mut left = self.count(b);
        let mut chunk = store.first[b];
        while left != 0 {
            let n = left.min(X_BX_CHUNK);
            store.entries(chunk, 0, n, &mut visit);
            left -= n;
            chunk = store.link(chunk);
        }
    }

    /// The entries of each bucket so far (`counts[b]`, in place).
    fn counts_into(&self, counts: &mut Vec<u32>) {
        counts.clear();
        counts.extend((0..self.next.len()).map(|b| self.count(b)));
    }

    /// `visit(entry)` for the next `n` entries of bucket `b` from `cursor` (its chunk and the index
    /// in that chunk of its next entry: `(first chunk, 0)` before the bucket's first), in order; the
    /// cursor moves past them. The bucket holds at least `n` entries from the cursor on.
    #[inline(always)]
    fn take(&self, b: usize, cursor: &mut (u32, u32), mut n: u32, mut visit: impl FnMut(u32)) {
        let store = &self.store;
        let (mut chunk, mut at) = *cursor;
        if chunk == u32::MAX {
            chunk = store.first[b];
        }
        while n != 0 {
            if at == X_BX_CHUNK {
                chunk = store.link(chunk);
                at = 0;
            }
            let m = n.min(X_BX_CHUNK - at);
            store.entries(chunk, at, m, &mut visit);
            at += m;
            n -= m;
        }
        *cursor = (chunk, at);
    }
}

impl XBxChunkStore {
    /// A new chunk for bucket `b`, the next of its group's last unit, else the first of a unit the
    /// group cuts: the address of its first entry. Where the allocator refuses that unit its room,
    /// or refused one before, `refused` is set and the address is `void_entry`'s, the chunks
    /// unchanged: the caller writes on as into a chunk, so that the neighbour loops test no
    /// refusal, and the part stops at its offset's end (`x_bx_buckets_with`).
    #[cold]
    #[inline(never)]
    fn open(&mut self, b: usize) -> usize {
        let g = usize::from(self.group_of[b]);
        let mut chunk = self.groups[g].next;
        if chunk & (self.layout.unit_chunks() - 1) == 0 {
            match self.cut(g) {
                Ok(first) => {
                    chunk = first;
                    self.groups[g].at = self.at(first);
                }
                Err(XRefused) => return self.void_entry(),
            }
        }
        let group = &mut self.groups[g];
        let at = group.at;
        group.next = chunk + 1;
        group.at = at + X_BX_CHUNK_BYTES;
        match self.last[b] {
            u32::MAX => self.first[b] = chunk,
            last => {
                let k = last as usize % X_BX_SLOT_CHUNKS;
                self.slots[(last >> X_BX_SLOT_SHIFT) as usize].link[k] = chunk;
            }
        }
        self.last[b] = chunk;
        self.chunks[b] += 1;
        at
    }

    #[inline(always)]
    fn at(&self, chunk: u32) -> usize {
        let k = chunk as usize % X_BX_SLOT_CHUNKS;
        let place = self.slots[(chunk >> X_BX_SLOT_SHIFT) as usize].place;
        self.arena.at(place) + k * X_BX_CHUNK_BYTES
    }

    /// The chunk after `chunk` of its bucket (`u32::MAX` after the last).
    #[inline(always)]
    fn link(&self, chunk: u32) -> u32 {
        self.slots[(chunk >> X_BX_SLOT_SHIFT) as usize].link[chunk as usize % X_BX_SLOT_CHUNKS]
    }

    /// Group `g` cuts a unit, which takes the block table's next slots: its first chunk.
    #[cold]
    #[inline(never)]
    fn cut(&mut self, g: usize) -> Result<u32, XRefused> {
        if self.refused {
            return Err(XRefused);
        }
        let slots = self.layout.unit / X_BX_SLOT;
        // `x_reserve_mapped`'s growth maps the table once it reaches `X_MAPPED_FROM` bytes, so that
        // large builds strand no freed tables of some MiB in per-thread glibc arenas.
        let growth = x_mapped_growth(&self.slots, slots);
        x_try_reserve_exact(&mut self.slots, growth)?;
        let unit = self.next_unit(g)?;
        self.arena.units[unit] = X_BX_CUT + g as u8;
        let chunk = (self.slots.len() << X_BX_SLOT_SHIFT) as u32;
        let place = self.arena.place(unit, self.layout);
        // Speed only: zeroing takes the unit's cache lines for writing in one go; without it the
        // appends wait for each line on its own.
        // SAFETY: the unit lies in a slab the arena owns, at an address exposed when the slab was
        // made; this build has opened no chunk in it, so it holds no entry that is read, and
        // `&mut self` excludes other access.
        unsafe {
            std::ptr::with_exposed_provenance_mut::<u8>(self.arena.at(place))
                .write_bytes(0, self.layout.unit);
        }
        self.slots.extend((0..slots as u32).map(|slot| XBxSlot {
            place: place + slot,
            link: [u32::MAX; X_BX_SLOT_CHUNKS],
        }));
        Ok(chunk)
    }

    /// The unit group `g` cuts next, one that holds pages before one that would fault them: its
    /// home if that holds pages, the next of its run of resident units, else of a new such run, a
    /// resident unit of another group's run, its home, else the next of its run of holes (a kept
    /// arena's units without a page), or, with no hole left, of new units.
    fn next_unit(&mut self, g: usize) -> Result<usize, XRefused> {
        let units = &self.arena.units[..];
        if units[g] == X_BX_RESIDENT {
            return Ok(g);
        }
        let run = &mut self.groups[g].run;
        // Another group may have cut units of a resident run.
        if let Some(unit) = run.find(|&unit| units[unit] < X_BX_CUT) {
            return Ok(unit);
        }
        let block = self.layout.block_units();
        let kept = &units[..self.kept];
        *run = x_bx_run(kept, X_BX_RESIDENT, &mut self.resident, block);
        if let Some(unit) = run.next() {
            return Ok(unit);
        }
        while self.uncut < self.resident {
            let unit = self.uncut;
            self.uncut += 1;
            if units[unit] == X_BX_RESIDENT {
                return Ok(unit);
            }
        }
        if units[g] == X_BX_HOLE {
            return Ok(g);
        }
        *run = x_bx_run(kept, X_BX_HOLE, &mut self.holes, block);
        if let Some(unit) = run.next() {
            return Ok(unit);
        }
        *run = self.arena.grow(self.layout)?;
        Ok(run.next().expect("a run of a unit or more"))
    }

    /// The address a refused part's appends are written to, without an allocation: the last entry
    /// of the arena's first chunk, so that a bucket's next append opens a chunk again and its count
    /// (`XBucketChunks::count`) stays as it was. The part's chunks are void: the build ends out of
    /// memory and reads none of them. (A part refused its arena makes no appends.)
    fn void_entry(&mut self) -> usize {
        self.refused = true;
        self.arena.units[0] = self.arena.units[0].max(X_BX_RESIDENT);
        self.arena.slabs[0].at + X_BX_CHUNK_BYTES - std::mem::size_of::<u32>()
    }

    /// `visit(entry)` for the `n` entries of chunk `chunk` from its entry `from`, all appended (a
    /// bucket's first `count`).
    #[inline(always)]
    fn entries(&self, chunk: u32, from: u32, n: u32, mut visit: impl FnMut(u32)) {
        assert!(from + n <= X_BX_CHUNK, "entries of a chunk");
        let at = self.at(chunk) + from as usize * std::mem::size_of::<u32>();
        // SAFETY: the range lies in one chunk (above) of a unit of a slab the arena owns, at an
        // address exposed when the slab was made; the caller reads only a bucket's appended
        // entries, which `write` set. Nothing writes the arena while `self` is shared, and the
        // slice covers these entries only: another task may return the pages of blocks whose
        // groups are placed meanwhile (`release_group`).
        let entries = unsafe {
            std::slice::from_raw_parts(std::ptr::with_exposed_provenance::<u32>(at), n as usize)
        };
        for &entry in entries {
            visit(entry);
        }
    }

    /// The bytes the pool counts the arena as: the most that a build's chunks took of it, this one's
    /// included.
    fn used(&self) -> usize {
        let chunks: usize = self.chunks.iter().map(|&n| n as usize).sum();
        self.arena.used.max(chunks * X_BX_CHUNK_BYTES)
    }

    /// Takes the arena as this build leaves it to the next.
    fn end_build(&mut self) -> XBxArena {
        let used = self.used();
        let mut arena = std::mem::take(&mut self.arena);
        arena.used = used;
        for unit in &mut arena.units {
            *unit = (*unit).min(X_BX_RESIDENT);
        }
        arena
    }

    /// The arena's pages go back as the fill places the groups (`release_group`): at once those of
    /// the blocks that hold only an earlier build's. Called once every append is made.
    fn return_as_placed(&mut self) {
        let mut returns = XBxReturns {
            left: Vec::new(),
            groups: vec![Vec::new(); self.layout.groups],
        };
        let mut unread = Vec::new();
        let blocks = self.arena.units.chunks(self.layout.block_units());
        for (block, units) in (0u32..).zip(blocks) {
            let mut cut = [0u32; X_BX_GROUPS];
            for &unit in units.iter().filter(|&&unit| unit >= X_BX_CUT) {
                cut[usize::from(unit - X_BX_CUT)] += 1;
            }
            for (group, &n) in returns.groups.iter_mut().zip(&cut) {
                if n != 0 {
                    group.push((block, n));
                }
            }
            let left = cut.iter().sum();
            returns.left.push(AtomicU32::new(left));
            if left == 0 && units.contains(&X_BX_RESIDENT) {
                unread.push(block);
            }
        }
        self.arena.release(&unread);
        self.returns = Some(returns);
    }

    /// Returns to the system the blocks whose last units are group `g`'s, where the arena's pages go
    /// back during the fill (`return_as_placed`). Called once a group and build, after the last
    /// read of its entries.
    fn release_group(&self, g: usize) {
        let Some(returns) = &self.returns else {
            return;
        };
        // Each group's reads of a block come before its units leave the count (release), and the
        // block's return after the last of them left (acquire).
        let read: Vec<u32> = returns.groups[g]
            .iter()
            .filter(|&&(block, n)| returns.left[block as usize].fetch_sub(n, Ordering::AcqRel) == n)
            .map(|&(block, _)| block)
            .collect();
        self.arena.release(&read);
    }
}

// No NCBI counterpart: memory only (`XBxChunkStore::next_unit`).
/// The first unit of `units` from `from` on that is in state `state` and those that follow it in
/// it, up to the end of its block of `block` units; `from` then starts past them (empty where there
/// is none).
fn x_bx_run(units: &[u8], state: u8, from: &mut usize, block: usize) -> std::ops::Range<usize> {
    let rest = &units[*from..];
    let start = *from + rest.iter().position(|&u| u == state).unwrap_or(rest.len());
    let end = units.len().min((start / block + 1) * block);
    let run = &units[start..end];
    *from = start + run.iter().position(|&u| u != state).unwrap_or(run.len());
    start..*from
}

// No NCBI counterpart: memory only (`X_BX_GROUPS`).
/// Before pass 2 of a build whose hits are made anew: the arenas that `X_BX_ARENAS` would free when
/// they are given back after it return their pages while it fills the hits, so that the build's
/// peak is not all the chunks and all the hits; the idle ones that those gives would free are freed
/// now, before it. The pool's own rule decides, on the gives in their order (`XBucketChunks`' drop,
/// in task order), so that the arenas it lends the next build are those it would keep anyway.
/// Another build's give or take in between can change what the pool keeps: memory only.
fn x_bx_pay(workers: &mut [Option<XBxWorker>]) {
    let mut stores: Vec<&mut XBxChunkStore> = workers
        .iter_mut()
        .flatten()
        .map(|worker| &mut worker.appends.store)
        .filter(|store| store.layout.returns_pages())
        .collect();
    let used: Vec<usize> = stores.iter().map(|store| store.used()).collect();
    let (kept, freed) = x_lock(&X_BX_ARENAS).make_room(&used, x_bx_idle_bytes());
    drop(freed);
    for (store, kept) in stores.iter_mut().zip(kept) {
        if !kept {
            store.return_as_placed();
        }
    }
}

// No NCBI counterpart: the arena goes back to its pool.
impl Drop for XBucketChunks {
    /// The arena goes to `X_BX_ARENAS`, which frees it beyond its idle bound; one whose pages went
    /// back during the fill (`x_bx_pay`), or cannot be returned, is freed.
    fn drop(&mut self) {
        let store = &mut self.store;
        if !store.layout.returns_pages() || store.arena.slabs.is_empty() || store.returns.is_some()
        {
            return;
        }
        let arena = store.end_build();
        let used = arena.used;
        let freed = x_lock(&X_BX_ARENAS).give(arena, used, x_bx_idle_bytes());
        drop(freed);
    }
}

impl XSink for XBucketChunks {
    #[inline(always)]
    fn one(&mut self, index: u32) {
        self.many(index, &[0]);
    }

    // Inlined into `XWords`' neighbour lists: with the bucket fill's several
    // instances (word sizes, offset types, runs) the compiler kept it a call per list, 1.3 % more
    // instructions of BLASTX word size 5 at 1 thread than dev's one instance (line NP, SC9e).
    #[inline(always)]
    fn many(&mut self, partial: u32, last: &[u32]) {
        self.append(last, move |letter| partial + letter);
    }

    // As `many`, inlined (LOSAT_X_CLUTPAIRS).
    #[inline(always)]
    fn many_coded(&mut self, partial: u32, scale: u32, codes: &[u8]) {
        self.append(codes, move |code| partial + u32::from(code) * scale);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (see
// `x_try_build_flat_by_buckets`)
/// BLASTX's bucket fill: `x_buckets_on`'s table with `u16` offsets, with `pooled` on vectors kept
/// between builds (`LOSAT_X_BXCLUTPOOL`), in `parts` (`x_bx_buckets_with`). `WORD` is the word
/// length (`x_bx_build_compressed_lookup`'s), a constant of the instance down to the neighbouring
/// words (`XQueryWord`).
fn x_bx_buckets_on<const WORD: usize>(
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pooled: bool,
    parts: usize,
) -> XBucketBuild<u16> {
    x_bx_buckets_with::<_, u16, [u8; WORD], X_COUNT_CHUNK>(
        Blosum62Compressed,
        WORD,
        scaled_threshold,
        query,
        locations,
        pooled,
        parts,
        None,
        |word| word.try_into().expect("a word of the word length"),
    )
}

// No NCBI counterpart: a run of the query offsets of a build in parts (`x_bx_buckets_with`); it
// changes no value NCBI computes.
/// The query offsets of `locations` cut into `parts` runs of about as many offsets each (fewer runs
/// where there are fewer offsets; one empty run where there are none), in order: each run's
/// segments. One run is the offsets of `locations` in the serial builders' order. `XRefused` where
/// the allocator refuses the room of the runs or of their segments (one check per run or segment,
/// `x_try_push`; as `x_chunks` of the count-and-fill builder in parts).
fn x_offset_parts(
    word_size: usize,
    locations: &[(i32, i32)],
    parts: usize,
) -> Result<Vec<Vec<(i32, i32)>>, XRefused> {
    let word = word_size as i64;
    let offsets = |&(left, right): &(i32, i32)| {
        usize::try_from(i64::from(right) - word + 2 - i64::from(left)).unwrap_or(0)
    };
    let total: usize = locations.iter().map(offsets).sum();
    let parts = parts.clamp(1, total.max(1));
    // The first offset (in order) of run `part`.
    let bound = |part: usize| (part * total).div_ceil(parts);
    let mut runs: Vec<Vec<(i32, i32)>> = x_try_with_capacity(parts)?;
    runs.resize_with(parts, Vec::new);
    let (mut part, mut placed) = (0usize, 0usize);
    for &(left, right) in locations {
        let to = i64::from(right) - word + 1;
        let mut from = i64::from(left);
        while from <= to {
            while placed >= bound(part + 1) {
                part += 1;
            }
            let take = ((bound(part + 1) - placed) as i64).min(to - from + 1);
            // Offsets from..=from + take - 1: the segment's right end less what follows them.
            if !x_try_push(
                &mut runs[part],
                (from as i32, (from + take - 1 + word - 1) as i32),
            ) {
                return Err(XRefused);
            }
            placed += take as usize;
            from += take;
        }
    }
    Ok(runs)
}

// No NCBI counterpart: one piece of the query offsets of a bucket fill in parts (`x_bx_buckets_with`).
struct XBucketPiece {
    /// The worker whose chunks hold the piece's appends (after those of its pieces before).
    task: usize,
    /// Start index in `XBxWorker::piece_counts` of this piece's per-bucket counts (empty when
    /// there is only one piece).
    offset: usize,
    /// Whether the piece stopped: its worker's appends, or the workers' together, passed the
    /// table's most (`x_max_bx_bucket_appends`), or another piece stopped.
    stop: bool,
}

// No NCBI counterpart: one Pass-1 worker's chunks and flat piece-count buffer (`x_bx_buckets_with`).
struct XBxWorker {
    task: usize,
    appends: XBucketChunks,
    piece_counts: Vec<u32>,
}

// No NCBI counterpart: collects each Pass-1 worker's `XBxWorker` once when its pass task ends,
// avoiding a mutex lock per piece (`x_bx_buckets_with`).
struct XBxChainCollector<'a> {
    worker: Option<XBxWorker>,
    before: Vec<u32>,
    out: &'a Mutex<Vec<XBxWorker>>,
}

impl Drop for XBxChainCollector<'_> {
    fn drop(&mut self) {
        if let Some(worker) = self.worker.take() {
            self.out
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .push(worker);
        }
    }
}

// No NCBI counterpart: runs `items` on this thread (`parts` 1, or a build without threads), or on
// `parts` tasks of the pool the build runs on (`x_clut_par::x_items_in_parts`, with the `extra`
// tasks after the items), each with its own scratch from `init`; the results in item order. On this
// thread it runs no extra task (the caller runs those not run).
fn x_bucket_items<T, R: Send + Sync>(
    parts: usize,
    items: usize,
    extra: Option<&dyn XExtraTasks>,
    init: impl Fn() -> T + Sync,
    item: impl Fn(&mut T, usize) -> R + Sync,
) -> Vec<R> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if parts > 1 {
        return x_clut_par::x_items_in_parts(parts, items, extra, init, item);
    }
    let _ = (parts, extra);
    let mut scratch = init();
    (0..items).map(|index| item(&mut scratch, index)).collect()
}

// No NCBI counterpart: scheduling only (the bucket fills in parts, line NP SC9e).
/// A range of whole buckets of a bucket fill, with its slices of the table's `starts`, `hits` and
/// `pv`, taken once by the task that fills it.
type XBucketRange<'v, H> = Mutex<
    Option<(
        std::ops::Range<usize>,
        &'v mut [u32],
        &'v mut [H],
        &'v mut [u32],
    )>,
>;

// No NCBI counterpart: scheduling only (line NP SC9e, line RG item X-bxmem-r).
/// The bucket fills' ranges of whole buckets (whole PV words at `PV_ARRAY_BTS`: 2^`X_BUCKET_SHIFT`
/// cells) of about as many appends each, `X_BUCKET_PIECES_PER_PART` per part (one at one part), in
/// order, each with its slices of the cells' `starts`, of `hits` and of `pv`; `bucket_starts` holds
/// each bucket's first slot and then the number of hits.
fn x_bucket_ranges<'v, H>(
    parts: usize,
    bucket_starts: &[u32],
    starts: &'v mut [u32],
    hits: &'v mut [H],
    pv: &'v mut [u32],
) -> Vec<XBucketRange<'v, H>> {
    const { assert!(X_BUCKET_SHIFT as usize >= PV_ARRAY_BTS) };
    let backbone_size = starts.len();
    let buckets = bucket_starts.len() - 1;
    let total = bucket_starts[buckets] as usize;
    let pieces = x_bucket_pieces(parts).min(buckets);
    let mut bounds = vec![0usize; pieces + 1];
    for (piece, bound) in bounds.iter_mut().enumerate().skip(1) {
        let target = (piece * total).div_ceil(pieces) as u32;
        *bound = bucket_starts
            .partition_point(|&start| start < target)
            .min(buckets);
    }
    bounds[pieces] = buckets;
    let mut slices = Vec::with_capacity(pieces);
    let (mut starts_left, mut hits_left, mut pv_left) = (starts, hits, pv);
    for piece in 0..pieces {
        let (b0, b1) = (bounds[piece], bounds[piece + 1].max(bounds[piece]));
        let cells =
            (b1 << X_BUCKET_SHIFT).min(backbone_size) - (b0 << X_BUCKET_SHIFT).min(backbone_size);
        let slots = (bucket_starts[b1] - bucket_starts[b0]) as usize;
        // The last range's words end with the array's (one past the last cell's).
        let words = if piece + 1 == pieces {
            pv_left.len()
        } else {
            ((b1 - b0) << (X_BUCKET_SHIFT as usize - PV_ARRAY_BTS)).min(pv_left.len())
        };
        let (s, rest) = std::mem::take(&mut starts_left).split_at_mut(cells);
        starts_left = rest;
        let (h, rest) = std::mem::take(&mut hits_left).split_at_mut(slots);
        hits_left = rest;
        let (p, rest) = std::mem::take(&mut pv_left).split_at_mut(words);
        pv_left = rest;
        slices.push(Mutex::new(Some((b0..b1, s, h, p))));
    }
    slices
}

/// No NCBI counterpart: the items per part of a pass of the bucket fills in parts (line NP, SC9e),
/// in both uses: the ranges of whole buckets of the layout and fill (`x_bucket_ranges`, BLASTX's
/// fill and the record fill), and the runs of query offsets of the record fill's appends
/// (`x_buckets_with`, line RG item X-bxmem-r); several per part, taken in turn, so that the tasks
/// end close together.
/// The record fill's runs, cut at equal query offsets, differ in their appends: at 4 threads
/// (blastp-fast, 20 000 letters, threshold 8) the fill's tasks waited 83 ms of its 297 at one run
/// per part, 26 ms at 4 and 7 ms at 8.
const X_BUCKET_PIECES_PER_PART: usize = 8;

// No NCBI counterpart: scheduling only (line NP SC9e, line RG item X-bxmem-r).
/// The items of a pass of a bucket fill in `parts` parts (its bucket ranges, or the record fill's
/// runs): `X_BUCKET_PIECES_PER_PART` per part, one at one part.
fn x_bucket_pieces(parts: usize) -> usize {
    if parts > 1 {
        parts * X_BUCKET_PIECES_PER_PART
    } else {
        1
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (the loop),
// :787-849 (the appends), :1182-1242 (`finalize`; see `x_buckets_with`)
// NCBI builds a query chunk's table on one thread before the search threads start
// (c++/src/algo/blast/api/prelim_stage.cpp:145-188 starts them for the search).
/// BLASTX's bucket fill: `x_buckets_with`'s table with offsets of type `H`, the words of `scores`,
/// with `pooled` on vectors kept between builds (`LOSAT_X_BXCLUTPOOL`), its chunks cut from mapped
/// arenas kept between builds (`X_BX_ARENAS`). An offset above a cell's
/// index in its bucket no longer fits 32 bits of a `u16` table's hits, so there is no packed copy of
/// the appends in `hits`: each append goes as it is made to its bucket's chunks (`XBucketChunks`),
/// in place of the record of the appends and its partition, and each bucket's cells are filled from
/// them. The fill declines a query of more than `X_U16_LETTERS` letters.
///
/// In `parts` (line NP, SC9e: a BLASTX unit under the cap, `LOSAT_X_BXBUILDPAR`, `blastx/x_bx_mem.rs`;
/// 1: on this thread), the same table slot for slot: the query offsets in order cut into pieces
/// (`x_offset_parts`, `x_bucket_pieces`) that the parts take in turn, each part's appends in chunks
/// of its own (its pieces' appends in order, with each piece's count per bucket); a bucket's
/// appends are then its pieces' in piece order, the appends of the serial fill in order, and its
/// slots follow those of the buckets before. The buckets, in ranges of whole buckets (whole PV
/// words: 2^`X_BUCKET_SHIFT` cells), are counted, laid out and filled as on one thread, each range
/// into its own slices of `starts`, `hits` and `pv` (`x_bucket_ranges`). The work is the serial
/// fill's but for a pass over each bucket's pieces. A piece stops where the build's appends pass
/// `x_max_bx_bucket_appends` (its part's chunks', the parts' together, or another piece's stop,
/// which follows one of those), where the serial fill stops: `TooLarge` at any part; or where the
/// allocator refused its part's chunks their room: `OutOfMemory`.
/// `max_appends` is that bound (`None`: `x_max_bx_bucket_appends`; a unit test takes smaller ones,
/// as `x_buckets_with`), `CHUNK` the least appends a piece makes between its reports to `appended`
/// (as `x_buckets_with`'s).
/// `word_of` gives `scores`' query word type of a word of the word length.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn x_bx_buckets_with<S, H, Q, const CHUNK: usize>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pooled: bool,
    parts: usize,
    max_appends: Option<usize>,
    word_of: impl Fn(&[u8]) -> &Q + Sync,
) -> XBucketBuild<H>
where
    S: CompressedScores,
    H: XQueryOffset + XPooledOffset + XZeroed,
    Q: XQueryWord + ?Sized,
{
    if query.len() > X_U16_LETTERS {
        return XBucketBuild::Declined;
    }
    let Some(header) = XHeader::new(word_size) else {
        return XBucketBuild::Built(None);
    };
    let backbone_size = header.backbone_size;
    let Some(matrix) = scores.score_matrix(header.alphabet) else {
        return XBucketBuild::Built(None);
    };
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let max_appends = max_appends.unwrap_or_else(|| x_max_bx_bucket_appends(backbone_size));
    let buckets = backbone_size.div_ceil(1 << X_BUCKET_SHIFT);
    let layout = XBxLayout::new(buckets);

    // Appends, over the segments in order, in the count-and-fill builder's order, into their
    // buckets' chunks; not counted. The query offsets in order are cut into `x_bucket_pieces`
    // pieces, taken by the parts in turn (a part that is slower, or whose pieces have more appends,
    // takes fewer): each part appends its pieces to chunks of its own, so that a bucket's chunks
    // of a part hold its pieces' appends in piece order, and each piece keeps its number of appends
    // per bucket. A piece stops where the serial fill would: after the query offset at which its
    // part's chunks (the appends of all the part's pieces so far) pass `max_appends`, or the parts'
    // appends together do (`appended`, at more than one), or where the allocator refused its part's
    // chunks their room (one check per query offset); a part whose chunks passed it, or were
    // refused, makes no more appends (its later pieces stop at once). So each part's chunks hold at
    // most `max_appends` and one query offset's appends, on one part or more
    // (`x_max_bx_bucket_appends` keeps their `u32` counts). The parts' chunks and the pieces in
    // order, or `XFlatStop::TooLarge` where the build's appends pass `max_appends`,
    // `XFlatStop::OutOfMemory` where the allocator refused a part's chunks.
    let fill = |parts: usize| -> Result<(Vec<Option<XBxWorker>>, Vec<XBucketPiece>), XFlatStop> {
        let cuts = x_offset_parts(word_size, locations, x_bucket_pieces(parts))?;
        let parts = parts.min(cuts.len());
        let multi_piece = cuts.len() > 1;
        let appended = std::sync::atomic::AtomicUsize::new(0);
        let stopped = std::sync::atomic::AtomicBool::new(false);
        let tasks = std::sync::atomic::AtomicUsize::new(0);
        let workers_out: Mutex<Vec<XBxWorker>> = Mutex::new(Vec::with_capacity(parts));
        let pieces = x_bucket_items(
            parts,
            cuts.len(),
            None,
            || XBxChainCollector {
                worker: Some(XBxWorker {
                    task: tasks.fetch_add(1, Ordering::Relaxed),
                    appends: XBucketChunks::new(buckets, layout),
                    piece_counts: Vec::new(),
                }),
                before: Vec::new(),
                out: &workers_out,
            },
            |collector, piece| {
                let worker = collector.worker.as_mut().expect("active worker");
                let appends = &mut worker.appends;
                if multi_piece {
                    appends.counts_into(&mut collector.before);
                }
                // The part's chunks passed `max_appends`, or the allocator refused them their room,
                // in an earlier piece (which stopped).
                let mut stop = appends.total > max_appends || appends.store.refused;
                // The part's appends up to its last report to `appended` in this piece (from the
                // piece's start: an earlier piece's appends after its last report are not added).
                let mut reported = appends.total;
                for &segment in &cuts[piece] {
                    if stop {
                        break;
                    }
                    let complete =
                        x_for_each_offset(word_size, query, &[segment], |offset, word| {
                            appends.high = (offset as u32) << 16;
                            words.for_each_word(word_of(word), appends);
                            if appends.total > max_appends || appends.store.refused {
                                return false;
                            }
                            if parts > 1 && appends.total - reported >= CHUNK {
                                let more =
                                    appends.total - std::mem::replace(&mut reported, appends.total);
                                if appended.fetch_add(more, Ordering::Relaxed) + more > max_appends
                                    || stopped.load(Ordering::Relaxed)
                                {
                                    return false;
                                }
                            }
                            true
                        });
                    if !complete {
                        stopped.store(true, Ordering::Relaxed);
                        stop = true;
                    }
                }
                let offset = if multi_piece {
                    let offset = worker.piece_counts.len();
                    worker.piece_counts.extend(
                        collector
                            .before
                            .iter()
                            .enumerate()
                            .map(|(b, &n)| appends.count(b) - n),
                    );
                    offset
                } else {
                    0
                };
                XBucketPiece {
                    task: worker.task,
                    offset,
                    stop,
                }
            },
        );
        // A worker that took no piece has no chunks.
        let mut workers: Vec<Option<XBxWorker>> = (0..parts).map(|_| None).collect();
        for worker in workers_out
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner)
        {
            let task = worker.task;
            workers[task] = Some(worker);
        }
        // A stop shows that the build's appends pass `max_appends` or that the allocator refused a
        // part's chunks (`OutOfMemory`, checked first); else the workers' appends together are the
        // serial fill's at its end.
        let total: usize = workers.iter().flatten().map(|w| w.appends.total).sum();
        if pieces.iter().any(|piece| piece.stop) || total > max_appends {
            if workers.iter().flatten().any(|w| w.appends.store.refused) {
                return Err(XFlatStop::OutOfMemory);
            }
            #[cfg(test)]
            X_APPENDS_AT_TOO_LARGE.with(|made| made.set(total));
            return Err(XFlatStop::TooLarge);
        }
        Ok((workers, pieces))
    };
    let (mut workers, pieces) = match fill(parts) {
        Ok(filled) => filled,
        Err(stop) => return XBucketBuild::Built(Some(stop.x_built())),
    };

    // Per bucket: its first slot of `hits`, after those of the buckets before.
    let mut bucket_starts = vec![0u32; buckets + 1];
    for b in 0..buckets {
        let appends: u32 = workers.iter().flatten().map(|w| w.appends.count(b)).sum();
        bucket_starts[b + 1] = bucket_starts[b] + appends;
    }
    let total = bucket_starts[buckets] as usize;

    let kept = if pooled {
        x_flat_pool::<H>().lend()
    } else {
        XFlatTableVectors::default()
    };
    // One more entry: the number of hits. Where the allocator refuses one of the vectors, the
    // others go back (`x_buckets_give_back`) and the build ends out of memory.
    let Ok(mut starts) = x_sized_on::<S, _>(kept.starts, backbone_size + 1, false) else {
        x_buckets_give_back(pooled, Vec::new(), kept.hits, kept.pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };
    // Whether the fill faults the hits' pages. Lent hits with the room hold theirs before it (what
    // lies past their length `x_sized_on` zeroes): a page of the chunks returned meanwhile would
    // lower no peak.
    let hits_anew = kept.hits.capacity() < total;
    let Ok(mut hits) = x_sized_on::<S, _>(kept.hits, total, pooled) else {
        x_buckets_give_back(pooled, starts, Vec::<H>::new(), kept.pv);
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };
    let Ok(mut pv) = x_zeroed_on(kept.pv, (backbone_size >> PV_ARRAY_BTS) + 1) else {
        x_buckets_give_back(pooled, starts, hits, Vec::new());
        return XBucketBuild::Built(Some(XFlatBuild::OutOfMemory));
    };

    // Ranges of whole buckets of about as many appends each, with their slices of the vectors.
    let slices = x_bucket_ranges(
        parts,
        &bucket_starts,
        &mut starts[..backbone_size],
        &mut hits[..],
        &mut pv[..],
    );

    // Per group of buckets (`X_BX_GROUPS`): its buckets not yet placed. The range that places the
    // last of them returns the blocks that no other group still reads, in the arenas that
    // `x_bx_pay` chose (`release_group`), so that the chunks shrink as `hits` fills.
    if hits_anew {
        x_bx_pay(&mut workers);
    }
    let unplaced: Vec<AtomicU32> = (0..layout.groups)
        .map(|g| {
            let from = g * layout.per_group;
            AtomicU32::new(buckets.min(from + layout.per_group).saturating_sub(from) as u32)
        })
        .collect();

    // Per bucket, as `x_buckets_on`: the counts of its cells (its parts' chunks), their starts,
    // the PV bits and `finalize`'s statistics, the fill from the chunks (the pieces in order), then
    // the scan order of the cells of more than 5 offsets.
    let multi_piece = pieces.len() > 1;
    let statistics = x_bucket_items(
        parts,
        slices.len(),
        None,
        || {
            (
                Box::new([0u32; X_BUCKET_CELLS]),
                Vec::<u32>::new(),
                Vec::<(u32, u32)>::new(),
                Vec::<Vec<(usize, u32)>>::new(),
            )
        },
        |(cell_slots, overflowed, cursors, by_bucket), range| {
            let (piece_buckets, starts, hits, pv) = slices[range]
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .take()
                .expect("each bucket range taken once");
            let first_cell = piece_buckets.start << X_BUCKET_SHIFT;
            let first_slot = bucket_starts[piece_buckets.start];
            let range_start = piece_buckets.start;
            let range_end = piece_buckets.end;
            let range_len = range_end - range_start;
            if multi_piece && range_len > 0 {
                if by_bucket.len() < range_len {
                    by_bucket.resize_with(range_len, Vec::new);
                }
                for runs in &mut by_bucket[..range_len] {
                    runs.clear();
                }
                for piece in &pieces {
                    let worker = workers[piece.task].as_ref().expect("a piece's worker");
                    let counts = &worker.piece_counts
                        [piece.offset + range_start..piece.offset + piece_buckets.end];
                    for (idx, &n) in counts.iter().enumerate() {
                        if n != 0 {
                            by_bucket[idx].push((piece.task, n));
                        }
                    }
                }
            }
            let fill = XBxRangeFill {
                workers: &workers,
                by_bucket,
                bucket_starts: &bucket_starts,
                backbone_size,
                multi_piece,
                first_cell,
                first_slot,
                range_start,
            };
            let mut nonempty_count = 0usize;
            let mut longest_chain = 0i32;
            let mut b = range_start;
            while b < range_end {
                // The range's buckets of one group, then the group's release.
                let group = b / layout.per_group;
                let segment = b..range_end.min((group + 1) * layout.per_group);
                let scratch = (&mut **cell_slots, &mut *overflowed, &mut *cursors);
                let (nonempty, longest) =
                    x_bx_fill_run(&fill, segment.clone(), scratch, starts, hits, pv);
                nonempty_count += nonempty;
                longest_chain = longest_chain.max(longest);
                // The group's buckets of this range are placed. Each range's reads of the group's
                // chunks come before its count falls (release), and the release after the count's
                // last fall (acquire).
                let placed = segment.len() as u32;
                if unplaced[group].fetch_sub(placed, Ordering::AcqRel) == placed {
                    for worker in workers.iter().flatten() {
                        worker.appends.store.release_group(group);
                    }
                }
                b = segment.end;
            }
            (nonempty_count, longest_chain)
        },
    );
    drop(slices);
    starts[backbone_size] = total as u32;
    // The workers' arenas go back to `X_BX_ARENAS`, in task order, or are freed (`x_bx_pay`).
    drop(workers);
    drop(pieces);
    let nonempty_count: usize = statistics.iter().map(|&(count, _)| count).sum();
    let longest_chain = statistics
        .iter()
        .map(|&(_, chain)| chain)
        .max()
        .unwrap_or(0);
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    x_pv_at_shift(&mut pv, backbone_size, pv_array_bts);

    XBucketBuild::Built(Some(XFlatBuild::Table(XFlatCompressedLookup {
        word_length: header.word_length as i32,
        compressed_alphabet_size: header.alphabet as i32,
        reciprocal_alphabet_size: header.reciprocal_alphabet_size,
        longest_chain,
        pv,
        pv_array_bts: pv_array_bts as i32,
        scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
        starts,
        hits,
    })))
}

// No NCBI counterpart: what pass 2 of `x_bx_buckets_with` reads in the fill of a bucket range.
/// The build's and one bucket range's values that `x_bx_fill_run` reads: the workers' chunks,
/// per bucket of the range its pieces' appends (`multi_piece`), the buckets' first slots, and the
/// range's first cell and slot.
struct XBxRangeFill<'a> {
    workers: &'a [Option<XBxWorker>],
    by_bucket: &'a [Vec<(usize, u32)>],
    bucket_starts: &'a [u32],
    backbone_size: usize,
    multi_piece: bool,
    first_cell: usize,
    first_slot: u32,
    range_start: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1182-1242 (`finalize`: pass 2
// of `x_bx_buckets_with`, whose loop over a range's buckets this is)
/// Pass 2 of `x_bx_buckets_with` over the buckets `run` of a range (`fill`), into the range's
/// slices `starts`, `hits` and `pv`, with the range's scratch (`scratch`: the cells' slots, the
/// cells of more than 5 offsets, the workers' cursors): the number of cells with an offset and the
/// most offsets of a cell. A function of its own, called once per group of the range's buckets:
/// the group's release after it (`XBxChunkStore::release_group`) keeps no value of the caller's
/// in the registers of the per-cell loop (inlined, that loop stored and loaded a register for
/// each cell with an offset: 16 instructions there instead of 14).
#[inline(never)]
fn x_bx_fill_run<H: XQueryOffset>(
    fill: &XBxRangeFill<'_>,
    run: std::ops::Range<usize>,
    scratch: (&mut XCellSlots, &mut Vec<u32>, &mut Vec<(u32, u32)>),
    starts: &mut [u32],
    hits: &mut [H],
    pv: &mut [u32],
) -> (usize, i32) {
    // A cell's index in its bucket, which `XCellSlots`' length bounds (a constant, as in the other
    // bucket fills: a value read from the caller kept a bound test in each append's loop).
    const MASK: u32 = (1 << X_BUCKET_SHIFT) - 1;
    let XBxRangeFill {
        workers,
        by_bucket,
        bucket_starts,
        backbone_size,
        multi_piece,
        first_cell,
        first_slot,
        range_start,
    } = *fill;
    let (slots, overflowed, cursors) = scratch;
    let mut nonempty_count = 0usize;
    let mut longest_chain = 0i32;
    for b in run {
        let first = (b << X_BUCKET_SHIFT) - first_cell;
        let cells = (backbone_size - (b << X_BUCKET_SHIFT)).min(X_BUCKET_CELLS);
        // Each cell's count, then its cursor (in the range's slots; the bucket's `cells` cells,
        // the slots past them, of the last bucket, are never indexed).
        slots.fill(0);
        for worker in workers.iter().flatten() {
            worker
                .appends
                .for_each(b, |entry| slots[(entry & MASK) as usize] += 1);
        }
        overflowed.clear();
        // The bucket's PV words: its first cell starts one (`X_BUCKET_SHIFT` >= `PV_ARRAY_BTS`), so
        // that a cell's bit is found from its index in the bucket.
        let bucket_pv = &mut pv[first >> PV_ARRAY_BTS..];
        let mut slot = bucket_starts[b];
        for (cell, (start, count)) in starts[first..first + cells]
            .iter_mut()
            .zip(slots[..cells].iter_mut())
            .enumerate()
        {
            let n = *count;
            *start = slot;
            if n > 0 {
                nonempty_count += 1;
                longest_chain = longest_chain.max(n as i32);
                compressed_pv_set(bucket_pv, cell, PV_ARRAY_BTS);
                if n > COMPRESSED_HITS_PER_BACKBONE_CELL as u32 + 1 {
                    overflowed.push(cell as u32);
                }
            }
            *count = slot - first_slot;
            slot += n;
        }
        let mut place = |entry: u32| {
            let at = &mut slots[(entry & MASK) as usize];
            hits[*at as usize] = H::from_offset(entry >> 16);
            *at += 1;
        };
        if multi_piece {
            // The pieces' appends in piece order: each from its worker's chunks, after those of
            // the worker's pieces before.
            cursors.clear();
            cursors.resize(workers.len(), (u32::MAX, 0));
            for &(task, n) in &by_bucket[b - range_start] {
                let chain = &workers[task].as_ref().expect("a piece's worker").appends;
                chain.take(b, &mut cursors[task], n, &mut place);
            }
        } else {
            for worker in workers.iter().flatten() {
                worker.appends.for_each(b, &mut place);
            }
        }
        // A cursor ends at the cell's end.
        for &cell in overflowed.iter() {
            let cell = cell as usize;
            let begin = (starts[first + cell] - first_slot) as usize;
            let end = slots[cell] as usize;
            x_to_scan_order(&mut hits[begin..end]);
        }
    }
    (nonempty_count, longest_chain)
}

// No NCBI counterpart: the count-and-fill builder's table (where the bucket fill declines at one
// part) with the `u16` offsets of BLASTX's (the query has at most `X_U16_LETTERS` letters).
fn x_narrow_flat(table: XFlatCompressedLookup) -> XFlatCompressedLookup<u16> {
    XFlatCompressedLookup {
        word_length: table.word_length,
        compressed_alphabet_size: table.compressed_alphabet_size,
        reciprocal_alphabet_size: table.reciprocal_alphabet_size,
        longest_chain: table.longest_chain,
        pv: table.pv,
        pv_array_bts: table.pv_array_bts,
        scaled_compress_table_u8: table.scaled_compress_table_u8,
        starts: table.starts,
        hits: table
            .hits
            .iter()
            .map(|&q| {
                debug_assert!(q as u32 <= u32::from(u16::MAX));
                u16::from_offset(q as u32)
            })
            .collect(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:343-384
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:403-404
/// The copy of a found cell of `XFlatCompressedLookup::scan_subject` and of its scan by blocks
/// (`x_clut_scan.rs`): the cell's `numhits` hits go whole to `offset_pairs` from `totalhits`, each
/// with subject offset `s`, when `numhits <= array_size - totalhits`; else the array is full:
/// `s_range[1]` becomes `s` and it returns false (the call returns `totalhits`, and the next call
/// starts at `s`). An empty cell copies nothing.
#[inline(always)]
fn x_copy_cell<H: XQueryOffset>(
    cell: &[H],
    s: usize,
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    totalhits: &mut i32,
    s_range: &mut [i32; 3],
) -> bool {
    // `num_used` of the cell.
    let numhits = cell.len() as i32;
    if numhits != 0 {
        if numhits <= array_size - *totalhits {
            let dest_base =
                usize::try_from(*totalhits).expect("NCBI BLAST compressed total hits fit usize");
            let s_off = s as u32;
            for (pair, &q_off) in offset_pairs[dest_base..dest_base + cell.len()]
                .iter_mut()
                .zip(cell)
            {
                *pair = OffsetPair {
                    q_off: q_off.offset(),
                    s_off,
                };
            }
            *totalhits += numhits;
        } else {
            s_range[1] = i32::try_from(s).expect("NCBI BLAST compressed subject offset fits Int4");
            return false;
        }
    }
    true
}

impl<H: XQueryOffset> XFlatCompressedLookup<H> {
    /// The hits of cell `index`, in NCBI's scan order.
    #[inline(always)]
    pub(crate) fn cell(&self, index: usize) -> &[H] {
        &self.hits[self.starts[index] as usize..self.starts[index + 1] as usize]
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    /// `BlastCompressedAaLookupTable::scan_subject` on the flat table: the same statements, a cell's
    /// hits copied from its slice. `CALLER` gives each caller a copy of its own (`X_BLASTP`,
    /// `X_TBLASTN`, `X_BLASTX`, `X_BLASTP_SOFT`, `X_BLASTP_MATRIX`), so that the compiler inlines
    /// BLASTP's as it did when that was the only caller.
    pub(crate) fn scan_subject<const CALLER: u8>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> i32 {
        let mut totalhits = 0i32;
        let word_length = usize::try_from(self.word_length)
            .expect("NCBI BLAST compressed word length must fit usize");
        let compressed_alphabet_size = usize::try_from(self.compressed_alphabet_size)
            .expect("NCBI BLAST compressed alphabet size must fit usize");
        let recip = i64::from(self.reciprocal_alphabet_size);
        let pv_array_bts = usize::try_from(self.pv_array_bts)
            .expect("NCBI BLAST compressed PV shift must fit usize");

        while determine_compressed_scanning_offsets(
            seq_ranges,
            self.word_length,
            self.word_length,
            s_range,
        ) {
            let s_first = usize::try_from(s_range[1])
                .expect("NCBI BLAST compressed scan start must be non-negative");
            let s_last = usize::try_from(s_range[2])
                .expect("NCBI BLAST compressed scan end must be non-negative");
            let mut s = s_first;
            let mut index = 0i32;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:496-500
            // As in `scan_subject`: letters past the subject are read as NULLB.
            let mut padded_word = [0u8; 8];
            while s <= s_last {
                let end = s + word_length - 1;
                let word = match subject.get(s..end) {
                    Some(word) => word,
                    None => {
                        let available = subject.get(s..).unwrap_or(&[]);
                        let word = &mut padded_word[..word_length - 1];
                        word.fill(0);
                        word[..available.len()].copy_from_slice(available);
                        &padded_word[..word_length - 1]
                    }
                };
                let computed = compute_compressed_index_u8(
                    word_length - 1,
                    word,
                    compressed_alphabet_size,
                    &self.scaled_compress_table_u8,
                );
                index = computed.0;
                let skip = computed.1;
                if skip == 0 {
                    break;
                }
                s += 1;
            }

            let mut next_char = if s <= s_last {
                subject.get(s + word_length - 1).copied().unwrap_or(0)
            } else {
                0
            };
            let mut preshift = compressed_reciprocal_divide(index, recip);
            let scaled_compress_table = &self.scaled_compress_table_u8;

            while s <= s_last {
                let mut compressed_char = scaled_compress_table[usize::from(next_char)];
                next_char = subject.get(s + word_length).copied().unwrap_or(0);

                if compressed_char < 0 {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:293-312
                    preshift = 0;
                    s += 1;
                    let mut skip = self.word_length - 1;
                    while skip != 0 && s <= s_last {
                        compressed_char = scaled_compress_table[usize::from(next_char)];
                        next_char = subject.get(s + word_length).copied().unwrap_or(0);
                        if compressed_char < 0 {
                            skip = self.word_length - 1;
                            preshift = 0;
                            s += 1;
                            continue;
                        }
                        index = preshift + compressed_char;
                        preshift = compressed_reciprocal_divide(index, recip);
                        skip -= 1;
                        s += 1;
                    }
                    continue;
                }

                index = preshift + compressed_char;
                preshift = compressed_reciprocal_divide(index, recip);

                let index_usize = usize::try_from(index)
                    .expect("NCBI BLAST compressed scan index must be non-negative");
                if compressed_pv_test(&self.pv, index_usize, pv_array_bts)
                    && !x_copy_cell(
                        self.cell(index_usize),
                        s,
                        offset_pairs,
                        array_size,
                        &mut totalhits,
                        s_range,
                    )
                {
                    return totalhits;
                }
                s += 1;
            }

            s_range[1] = i32::try_from(s).expect("NCBI BLAST compressed subject offset fits Int4");
        }

        totalhits
    }
}

impl XFlatCompressedLookup {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-503
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
    /// The scan of `x_seed_fused_compressed::x_scan_cells` (the rounds of the two-hit scan of a
    /// subject's one range, without the offset-pair array) on the flat table: calls
    /// `visit(subject_offset, hits)` for every cell found, with its slice. `cells` is scratch.
    ///
    /// EXPERIMENT (LOSAT_X_BPCLUTSCANBF): with `BRANCH_FREE` the offsets are listed without a branch on
    /// the presence bit, as `x_seed_fused::x_scan_cells_bf` lists them: every offset that reaches
    /// `PV_TEST` is written at the list's end, and the list's length advances by the bit. The list
    /// holds the same offsets and indices in the same order, so the calls are the same; `cells`
    /// then reserves a place for every offset of the subject.
    pub(crate) fn for_each_cell<const BRANCH_FREE: bool, V>(
        &self,
        subject: &[u8],
        subject_length: usize,
        cells: &mut Vec<(i32, u32)>,
        mut visit: V,
    ) where
        V: FnMut(i32, &[i32]),
    {
        let word_length = usize::try_from(self.word_length)
            .expect("NCBI BLAST compressed word length must fit usize");
        let compressed_alphabet_size = usize::try_from(self.compressed_alphabet_size)
            .expect("NCBI BLAST compressed alphabet size must fit usize");
        let recip = i64::from(self.reciprocal_alphabet_size);
        let pv_array_bts = usize::try_from(self.pv_array_bts)
            .expect("NCBI BLAST compressed PV shift must fit usize");
        let scaled_compress_table = &self.scaled_compress_table_u8;
        let pv = &self.pv;
        cells.clear();

        let mut s_last =
            i32::try_from(subject_length).expect("subject length must fit Int4") - self.word_length;
        if s_last < 0 {
            s_last = 0;
        }
        let s_last = s_last as usize;
        // A letter past the subject's buffer (a subject shorter than a word) is read as NULLB.
        let byte_at = |i: usize| subject.get(i).copied().unwrap_or(0);

        let mut s = 0usize;
        let mut index = 0i32;
        let mut padded_word = [0u8; 8];
        while s <= s_last {
            let end = s + word_length - 1;
            let word = match subject.get(s..end) {
                Some(word) => word,
                None => {
                    let available = subject.get(s..).unwrap_or(&[]);
                    let word = &mut padded_word[..word_length - 1];
                    word.fill(0);
                    word[..available.len()].copy_from_slice(available);
                    &padded_word[..word_length - 1]
                }
            };
            let (computed, skip) = compute_compressed_index_u8(
                word_length - 1,
                word,
                compressed_alphabet_size,
                scaled_compress_table,
            );
            index = computed;
            if skip == 0 {
                break;
            }
            s += 1;
        }

        let mut next_char = if s <= s_last {
            byte_at(s + word_length - 1)
        } else {
            0
        };
        let mut preshift = compressed_reciprocal_divide(index, recip);

        // EXPERIMENT (LOSAT_X_BPCLUTSCANBF): a place for every offset from `s` to `s_last` (`s <=
        // s_last + 1` here), written through `list`; `listed` of them are the list.
        let list = if BRANCH_FREE {
            cells.reserve(s_last + 1 - s);
            cells.as_mut_ptr()
        } else {
            std::ptr::null_mut()
        };
        let mut listed = 0usize;
        while s <= s_last {
            let mut compressed_char = scaled_compress_table[usize::from(next_char)];
            next_char = byte_at(s + word_length);

            if compressed_char < 0 {
                preshift = 0;
                s += 1;
                let mut skip = self.word_length - 1;
                while skip != 0 && s <= s_last {
                    compressed_char = scaled_compress_table[usize::from(next_char)];
                    next_char = byte_at(s + word_length);
                    if compressed_char < 0 {
                        skip = self.word_length - 1;
                        preshift = 0;
                        s += 1;
                        continue;
                    }
                    index = preshift + compressed_char;
                    preshift = compressed_reciprocal_divide(index, recip);
                    skip -= 1;
                    s += 1;
                }
                continue;
            }

            index = preshift + compressed_char;
            preshift = compressed_reciprocal_divide(index, recip);

            // index = preshift + compressed_char >= 0: both terms are (from) non-negative letters.
            if BRANCH_FREE {
                // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
                let ix = index as usize;
                let bit = (pv[ix >> pv_array_bts] >> (ix & PV_ARRAY_MASK)) & 1;
                // SAFETY: each offset tested adds at most one to `listed`, so with `s0` the offset
                // at the reserve, `listed <= s - s0 < s_last + 1 - s0`: inside the reserve of the
                // empty `cells`.
                unsafe { list.add(listed).write((s as i32, index as u32)) };
                listed += bit as usize;
            } else if compressed_pv_test(pv, index as usize, pv_array_bts) {
                cells.push((s as i32, index as u32));
            }
            s += 1;
        }
        if BRANCH_FREE {
            // SAFETY: the first `listed` places were written above, within the reserve.
            unsafe { cells.set_len(listed) };
        }

        let starts = &self.starts;
        for (n, &(s, index)) in cells.iter().enumerate() {
            // Cache hints only: the slice bounds of a cell X_STARTS_AHEAD cells ahead, and the hits of
            // the cell X_HITS_AHEAD ahead (whose bounds were read ahead before).
            if let Some(&(_, later)) = cells.get(n + X_STARTS_AHEAD) {
                x_prefetch(starts.as_ptr().wrapping_add(later as usize));
            }
            if let Some(&(_, later)) = cells.get(n + X_HITS_AHEAD) {
                let start = starts[later as usize] as usize;
                x_prefetch(self.hits.as_ptr().wrapping_add(start));
            }
            let cell = self.cell(index as usize);
            if !cell.is_empty() {
                visit(s, cell);
            }
        }
    }

    // No NCBI counterpart: the range of LOSAT's two-offsets-per-step scan; it does not change any
    // value NCBI computes.
    /// EXPERIMENT (LOSAT_X_BPCLUTSCANBF): whether [`Self::x_list_pairs_lean`] lists the offsets of
    /// `subject` (`subject_length` residues): the compressed alphabet has 15 letters (NCBI's
    /// reciprocal for 15), the word length is 2 to 6 (the indices stay below 15^6, where the
    /// divisions by 15 and by 225 are exact), the presence bits are one per cell (shift
    /// `PV_ARRAY_BTS`: only this two-offset step needs one bit per cell, `for_each_cell::<true, _>`
    /// handles any shift; the tables of words of 5 letters, over a backbone of 15^5 cells, below
    /// NCBI's 8 x 262,144 for a coarser shift, always have one bit per cell, while those of 6 letters
    /// (15^6 cells) have the shift 7, so this scan declines them) and they and the
    /// slice bounds cover every index, and the subject keeps a byte
    /// past its last word (the sentinel, which a search's subjects of a word or more keep), so that
    /// the scan reads no letter out of bounds.
    pub(crate) fn x_pairs_fit(&self, subject: &[u8], subject_length: usize) -> bool {
        let Ok(word_length) = usize::try_from(self.word_length) else {
            return false;
        };
        if self.compressed_alphabet_size != 15
            || self.reciprocal_alphabet_size != 286_331_154
            || !(2..=6).contains(&word_length)
            || subject_length > subject.len()
        {
            return false;
        }
        let s_last = subject_length.saturating_sub(word_length);
        let indices = 15u64.pow(word_length as u32);
        subject.len() > s_last + word_length
            && self.starts.len() as u64 > indices
            && self.pv_array_bts == PV_ARRAY_BTS as i32
            && (self.pv.len() as u64) << PV_ARRAY_BTS >= indices
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341 (cited at
    // `for_each_cell`)
    /// EXPERIMENT (LOSAT_X_BPCLUTSCANBF): the list of `for_each_cell::<true, _>` (each offset whose
    /// index has its presence bit, with the index, in order) for a subject where
    /// [`Self::x_pairs_fit`] holds, made two offsets per step. With both new letters `c0` and `c1`
    /// in the alphabet (scaled values `C0`, `C1`, multiples of 15^(word length - 1)) and `p` the
    /// preshift before offset `s`, the index of `s` is `i0 = p + C0`, the index of `s + 1` is
    /// `i0 / 15 + C1` (NCBI's step), and the preshift after `s + 1` is
    /// `(i0 / 15 + C1) / 15 = i0 / 225 + C1 / 15` (as `C1` is a multiple of 15), so the chain from
    /// preshift to preshift takes one multiply per two offsets; `C1 / 15` is off the chain. The
    /// divisions are NCBI's reciprocal multiply and, for 225, `x * 19,088,744 >> 32`, exact below
    /// 15^6 (lib test); `C1 / 15`, an exact division, is `C1` times the inverse of 15 modulo 2^32.
    /// The two-offset steps are a loop of their own, out of line ([`x_pairs_loop`]), so that their
    /// state (the offset, the list's length, the preshift and the next letter) stays in registers:
    /// in one loop with the other steps, the list's length was kept on the stack, loaded and stored
    /// at every pair. That loop takes NCBI's reciprocal for 15 as the constant `x_pairs_fit` asks
    /// for, computes in `u32` (every index is below 15^6) and reads the subject through a pointer a
    /// word length in. The first word, a letter outside the alphabet (NCBI's step and its skip, as
    /// in `for_each_cell`) and the last offset take one offset per step. `cells` reserves
    /// [`X_STARTS_AHEAD`] places past the list.
    ///
    /// # Safety
    ///
    /// [`Self::x_pairs_fit`]`(subject, subject_length)` holds: the scan reads the subject's bytes
    /// and the presence bits without bounds checks. `CALLER` gives each caller a copy of its own,
    /// as in [`Self::scan_subject`] (`X_BLASTP`, `X_BLASTP_MATRIX`).
    #[inline(never)]
    pub(crate) unsafe fn x_list_pairs_lean<const CALLER: u8>(
        &self,
        subject: &[u8],
        subject_length: usize,
        cells: &mut Vec<(i32, u32)>,
    ) {
        debug_assert!(self.x_pairs_fit(subject, subject_length));
        // The scaled letters are at most 14 * 15^(word length - 1), so every index and preshift
        // below stays under 15^word length.
        let word_length = self.word_length as usize;
        let recip = i64::from(self.reciprocal_alphabet_size);
        let table = &self.scaled_compress_table_u8;
        let pv = &self.pv;
        cells.clear();
        let s_last = subject_length.saturating_sub(word_length);
        // SAFETY: the loops read up to s_last + word length, below subject.len() (x_pairs_fit, the
        // caller's contract).
        let byte_at = |i: usize| unsafe { *subject.get_unchecked(i) };
        let bit_of = |index: i32| {
            let ix = index as usize;
            // SAFETY: an index is below 15^word length (the scaled letters, above), which the bits
            // cover (x_pairs_fit, the caller's contract).
            let word = unsafe { *pv.get_unchecked(ix >> PV_ARRAY_BTS) };
            (word >> (ix & PV_ARRAY_MASK)) & 1
        };

        let mut s = 0usize;
        let mut index = 0i32;
        while s <= s_last {
            let (computed, skip) = compute_compressed_index_u8(
                word_length - 1,
                &subject[s..s + word_length - 1],
                15,
                table,
            );
            index = computed;
            if skip == 0 {
                break;
            }
            s += 1;
        }
        let mut next_char = if s <= s_last {
            byte_at(s + word_length - 1)
        } else {
            0
        };
        let mut preshift = compressed_reciprocal_divide(index, recip);
        cells.reserve(s_last + 1 - s + X_STARTS_AHEAD);
        let list = cells.as_mut_ptr();
        let mut listed = 0usize;
        // SAFETY: word length < subject.len() (x_pairs_fit), so the pointer is inside the subject.
        let sub_w = unsafe { subject.as_ptr().add(word_length) };
        loop {
            let mut at = XPairsAt {
                s,
                listed,
                preshift,
                next_char,
            };
            // SAFETY: x_pairs_fit holds (the caller's contract), `next_char` is the letter at
            // s + word length - 1 and `list` has the reserve above, `listed` places of it written.
            unsafe { x_pairs_loop(sub_w, table, pv.as_ptr(), list, &mut at, s_last) };
            XPairsAt {
                s,
                listed,
                preshift,
                next_char,
            } = at;
            if s > s_last {
                break;
            }
            // Offset s_last, or a pair with a letter outside the alphabet: one offset's step.
            let mut compressed_char = table[usize::from(next_char)];
            next_char = byte_at(s + word_length);
            if compressed_char < 0 {
                preshift = 0;
                s += 1;
                let mut skip = self.word_length - 1;
                while skip != 0 && s <= s_last {
                    compressed_char = table[usize::from(next_char)];
                    next_char = byte_at(s + word_length);
                    if compressed_char < 0 {
                        skip = self.word_length - 1;
                        preshift = 0;
                        s += 1;
                        continue;
                    }
                    index = preshift + compressed_char;
                    preshift = compressed_reciprocal_divide(index, recip);
                    skip -= 1;
                    s += 1;
                }
                continue;
            }
            index = preshift + compressed_char;
            preshift = compressed_reciprocal_divide(index, recip);
            let bit = bit_of(index);
            // SAFETY: each offset adds at most one to `listed`, so `listed` stays below the
            // reserve (as in `for_each_cell`).
            unsafe { list.add(listed).write((s as i32, index as u32)) };
            listed += bit as usize;
            s += 1;
        }
        // SAFETY: the first `listed` places were written above, within the reserve.
        unsafe { cells.set_len(listed) };
    }
}

// No NCBI counterpart: the state of LOSAT's list around its two-offset steps.
/// EXPERIMENT (LOSAT_X_BPCLUTSCANBF): where [`x_pairs_loop`] starts and stops: the next offset `s`,
/// the list's length `listed`, the preshift before `s` and the letter at `s + word length - 1`.
struct XPairsAt {
    s: usize,
    listed: usize,
    preshift: i32,
    next_char: u8,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341 (cited at
// `XFlatCompressedLookup::for_each_cell`)
/// EXPERIMENT (LOSAT_X_BPCLUTSCANBF): the two-offset steps of
/// [`XFlatCompressedLookup::x_list_pairs_lean`] from `at`, until fewer than two offsets up to
/// `s_last` are left or a pair has a letter outside the alphabet; `at` then holds that pair's first
/// offset, for the caller's step. `sub_w` points a word length into the subject, `table` holds the
/// scaled letters and `pv` the presence bits. The divisions are those of `x_list_pairs_lean`'s
/// header with NCBI's reciprocal for 15, 286,331,154, as a constant.
///
/// # Safety
///
/// `sub_w`, `table` and `pv` are those of a table and subject where
/// [`XFlatCompressedLookup::x_pairs_fit`] holds (the loop reads up to `sub_w[s_last]` and the
/// bits of indices below 15^word length without bounds checks), `at.next_char` is the letter at
/// `at.s + word length - 1`, and `list` has room for an entry per offset from `at.listed`.
#[inline(never)]
unsafe fn x_pairs_loop(
    sub_w: *const u8,
    table: &[i32; 256],
    pv: *const u32,
    list: *mut (i32, u32),
    at: &mut XPairsAt,
    s_last: usize,
) {
    let (mut s, mut listed, mut preshift, mut next_char) =
        (at.s, at.listed, at.preshift, at.next_char);
    let bit_of = |index: u32| {
        let ix = index as usize;
        // SAFETY: an index is below 15^word length, which the bits cover (this function's
        // contract).
        let word = unsafe { *pv.add(ix >> PV_ARRAY_BTS) };
        (word >> (ix & PV_ARRAY_MASK)) & 1
    };
    while s < s_last {
        // SAFETY: s + word length < s_last + word length < subject.len() (x_pairs_fit).
        let c1 = unsafe { *sub_w.add(s) };
        let scaled0 = table[usize::from(next_char)];
        let scaled1 = table[usize::from(c1)];
        if (scaled0 | scaled1) < 0 {
            break;
        }
        let i0 = (preshift + scaled0) as u32;
        let i1 = ((u64::from(i0) * 286_331_154) >> 32) as u32 + scaled1 as u32;
        // i0 / 225 + C1 / 15, as in x_list_pairs_lean's header.
        preshift = (((u64::from(i0) * 19_088_744) >> 32) as u32)
            .wrapping_add((scaled1 as u32).wrapping_mul(0xEEEE_EEEF)) as i32;
        // SAFETY: s + 1 + word length <= s_last + word length < subject.len() (x_pairs_fit).
        next_char = unsafe { *sub_w.add(s + 1) };
        let bit0 = bit_of(i0);
        // SAFETY: each offset adds at most one to `listed`, within `list`'s room (this function's
        // contract).
        unsafe { list.add(listed).write((s as i32, i0)) };
        listed += bit0 as usize;
        let bit1 = bit_of(i1);
        // SAFETY: as above.
        unsafe { list.add(listed).write((s as i32 + 1, i1)) };
        listed += bit1 as usize;
        s += 2;
    }
    *at = XPairsAt {
        s,
        listed,
        preshift,
        next_char,
    };
}

// No NCBI counterpart: how many cells ahead `for_each_cell` reads the slice bounds and the hits.
// Tuning only. blastp-fast's lean loop after the branch-free list (`x_scan_flat_lean` in
// `blastp/x_seed_fused_clut.rs`) reads ahead as far, over X_STARTS_AHEAD entries past its list, so
// the hits must not be read further ahead than the bounds.
pub(crate) const X_STARTS_AHEAD: usize = 16;
pub(crate) const X_HITS_AHEAD: usize = 8;
const _: () = assert!(X_HITS_AHEAD <= X_STARTS_AHEAD);

// No NCBI counterpart: a cache hint; it reads nothing and changes no value. `ptr` may point anywhere
// (a prefetch does not fault).
#[inline(always)]
pub(crate) fn x_prefetch<T>(ptr: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch has no effect on program state and does not fault.
    unsafe {
        std::arch::x86_64::_mm_prefetch(ptr.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = ptr;
}

/// EXPERIMENT (LOSAT_X_BPCLUT): blastp-fast's compressed lookup table as the reference builds it or
/// flat.
pub(crate) enum XCompressedLookup {
    Reference(BlastCompressedAaLookupTable),
    Flat(XFlatCompressedLookup),
}

/// BLASTX's compressed lookup table: the reference table, or flat with `u16` query offsets, or flat
/// with `i32` offsets for a query batch of more than `X_U16_LETTERS` letters (several queries in
/// one batch are not split, so a batch that reaches 10002 letters with a long last query keeps it
/// whole). Matched only out of line (`blastx/seed.rs`).
pub(crate) enum XBxCompressedLookup {
    Reference(BlastCompressedAaLookupTable),
    Flat(XFlatCompressedLookup<u16>),
    Wide(XFlatCompressedLookup),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
/// EXPERIMENT (LOSAT_X_BPCLUT): `try_build_blosum62_compressed_lookup` for BLASTP. With the switch
/// off it calls it; on, it builds the flat table (the reference builder where it declines), on
/// `pool`'s threads when it has more than one (`x_bp_buckets_in_pool` or `x_clut_par.rs`).
/// `x_flat_args` goes to the pool's build (LOSAT_X_BPLKPFLAT).
pub(crate) fn x_bp_build_compressed_lookup(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<Result<XCompressedLookup, NativeError>> {
    let reference = || {
        try_build_blosum62_compressed_lookup(word_size, scaled_threshold, query, locations)
            .map(|built| built.map(XCompressedLookup::Reference))
    };
    if !x_bpclut_on() {
        return reference();
    }
    match x_build_flat_in_pool(
        word_size,
        scaled_threshold,
        query,
        locations,
        pool,
        x_flat_args,
    )? {
        XFlatBuild::Table(table) => Some(Ok(XCompressedLookup::Flat(table))),
        XFlatBuild::TooLarge => reference(),
        XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
/// TBLASTN's compressed lookup table (word sizes 5 to 7, `tblastn/search_seed.rs`): what
/// `x_bp_build_compressed_lookup` builds on one thread, the reference table with the switch off and
/// otherwise the flat one (the bucket fill, the count-and-fill builder where it declines, the
/// reference builder where that declines). A function of its own, which calls only the builders
/// that blastp-fast's build calls out of line, so that blastp-fast's build keeps its code.
#[inline(never)]
pub(crate) fn x_tbn_build_compressed_lookup(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
) -> Option<Result<XCompressedLookup, NativeError>> {
    x_build_compressed_on(word_size, scaled_threshold, query, locations, false, 1)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310,1352-1354
/// `x_tbn_build_compressed_lookup` with the words of the search matrix `matrix`, any but BLOSUM62
/// (`build_compressed_score_matrix`): the same builders in the same order, the reference table with
/// the switch off. Out of line, so that BLOSUM62's build keeps its code.
#[inline(never)]
pub(crate) fn x_tbn_build_compressed_lookup_of(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    parts: usize,
) -> Option<Result<XCompressedLookup, NativeError>> {
    let reference = || {
        try_build_compressed_lookup(matrix, word_size, scaled_threshold, query, locations)
            .map(|built| built.map(XCompressedLookup::Reference))
    };
    if !x_bpclut_on() {
        return reference();
    }
    // The bucket fill in `parts` (1: on this thread), and where it declines the count-and-fill
    // builder's table in `parts` (`x_flat_in_parts`, BLASTX's past `X_U16_LETTERS` letters).
    let bucket = if x_bpffill_on() {
        x_buckets_of(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            XRecordFill {
                parts,
                ..XRecordFill::default()
            },
        )
    } else {
        XBucketBuild::Declined
    };
    let built = match bucket {
        XBucketBuild::Built(built) => built,
        XBucketBuild::Declined => x_flat_in_parts::<i32>(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
            false,
        )
        .unwrap_or_else(|| {
            x_try_build_flat_of(
                matrix,
                word_size,
                scaled_threshold,
                query,
                locations,
                X_COUNT_CHUNK,
            )
        }),
    };
    match built? {
        XFlatBuild::Table(table) => Some(Ok(XCompressedLookup::Flat(table))),
        XFlatBuild::TooLarge => reference(),
        XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310,1352-1354 (see
// `x_tbn_build_compressed_lookup_of`)
/// BLASTX's compressed table of a query batch with the words of the search matrix `matrix`, any but
/// BLOSUM62 (items SC2b, SC9 of line NP): as `x_bx_build_compressed_lookup`, its bucket fill
/// (`x_bx_buckets_with`, word sizes 5 to 7, line RG item X-bxmem-r) in `parts`, with `u16` offsets
/// as BLOSUM62's (line RG item X-bxmem: with `Int4` ones a table's build held 8 bytes per append
/// against NCBI's 6), and with the switch LOSAT_X_BPFFILL off the count-and-fill builder's table in
/// `parts` (`x_flat_in_parts`; 1: on this thread) with `Int4` offsets, on fresh vectors as in dev
/// (line NP SC9e: lent by the pool of BLASTX's tables, BLOSUM45 word size 6's tables of 50 cDNAs x
/// scer_pep at 8 threads took about 5 % more maximum RSS, 2,756 against 2,632-2,646 MB over 20 runs
/// each, in the same time); `x_tbn_build_compressed_lookup_of` past `X_U16_LETTERS` letters. Out of
/// line, so that BLOSUM62's build keeps its code.
#[inline(never)]
pub(crate) fn x_bx_build_compressed_lookup_of(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    parts: usize,
) -> Option<Result<XBxCompressedLookup, NativeError>> {
    let wide = |built: Option<Result<XCompressedLookup, NativeError>>| {
        built.map(|built| {
            built.map(|table| match table {
                XCompressedLookup::Reference(table) => XBxCompressedLookup::Reference(table),
                XCompressedLookup::Flat(table) => XBxCompressedLookup::Wide(table),
            })
        })
    };
    if query.len() > X_U16_LETTERS || !x_bpclut_on() {
        return wide(x_tbn_build_compressed_lookup_of(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
        ));
    }
    let bucket = if x_bpffill_on() {
        x_bx_buckets_with::<_, u16, [u8], X_COUNT_CHUNK>(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            false,
            parts,
            None,
            |word| word,
        )
    } else {
        XBucketBuild::Declined
    };
    let reference = || {
        try_build_compressed_lookup(matrix, word_size, scaled_threshold, query, locations)
            .map(|built| built.map(XBxCompressedLookup::Reference))
    };
    let wide_built = match bucket {
        XBucketBuild::Built(built) => {
            return match built? {
                XFlatBuild::Table(table) => Some(Ok(XBxCompressedLookup::Flat(table))),
                XFlatBuild::TooLarge => reference(),
                XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
            };
        }
        XBucketBuild::Declined => x_flat_in_parts::<i32>(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
            false,
        )
        .unwrap_or_else(|| {
            x_try_build_flat_of(
                matrix,
                word_size,
                scaled_threshold,
                query,
                locations,
                X_COUNT_CHUNK,
            )
        }),
    };
    match wide_built? {
        XFlatBuild::Table(table) => Some(Ok(XBxCompressedLookup::Wide(table))),
        XFlatBuild::TooLarge => reference(),
        XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310,1352-1354 (see
// `x_tbn_build_compressed_lookup_of`)
/// blastp-fast's compressed lookup table with the words of the search matrix `matrix`, any but
/// BLOSUM62 (items SC2b, SC2d-2): `x_bp_build_compressed_lookup` with the matrix's words. The flat
/// table by `pool`'s threads where `x_pool_builds` (the bucket fill in parts,
/// `x_bp_buckets_in_pool`, or `x_try_build_flat_in_pool_of`, with `x_flat_args`: the spare vectors
/// and kept segments, as BLOSUM62's; the reference builder where it declines), else
/// `x_tbn_build_compressed_lookup_of` on this thread; the reference table with the switch off.
/// Out of line, so that BLOSUM62's build keeps its code.
#[inline(never)]
pub(crate) fn x_bp_build_compressed_lookup_of(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<Result<XCompressedLookup, NativeError>> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if x_bpclut_on() && x_pool_builds(pool) {
        let built = x_bp_buckets_in_pool(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            pool,
            x_flat_args,
        )
        .unwrap_or_else(|| {
            x_clut_par::x_try_build_flat_in_pool_of(
                matrix,
                word_size,
                scaled_threshold,
                query,
                locations,
                pool,
                x_flat_args,
            )
        });
        return match built? {
            XFlatBuild::Table(table) => Some(Ok(XCompressedLookup::Flat(table))),
            XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
            XFlatBuild::TooLarge => {
                try_build_compressed_lookup(matrix, word_size, scaled_threshold, query, locations)
                    .map(|built| built.map(XCompressedLookup::Reference))
            }
        };
    }
    let _ = (pool, x_flat_args);
    x_tbn_build_compressed_lookup_of(matrix, word_size, scaled_threshold, query, locations, 1)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354 (see
// `x_tbn_build_compressed_lookup`)
/// BLASTX's compressed lookup table: `x_tbn_build_compressed_lookup`'s with `u16` offsets
/// (`x_bx_buckets_on`; the count-and-fill builder's table narrowed with LOSAT_X_BPFFILL off),
/// on vectors kept between builds with `LOSAT_X_BXCLUTPOOL` (`blastx::seed::Lookup`'s drop gives
/// them back). A query of more than `X_U16_LETTERS` letters gets `x_tbn_build_compressed_lookup`'s
/// table, also on kept vectors. One instance per word length `WORD` (`-word_size` 5 to 7, chosen
/// once per query batch by `blastx::seed`), so that the bucket fill's walk of the neighbouring
/// words takes its length as a constant, as it did when 5 was the only one (item SC9 of line NP;
/// 6 and 7 too since line RG item X-bxmem-r, which sets the PV bits at the shift `finalize`
/// chooses, `x_pv_at_shift`). A unit under the cap (`parts` above 1, `LOSAT_X_BXBUILDPAR`) builds
/// its table in that many parts: the bucket fill in parts (`x_bx_buckets_on`, line NP SC9e) and
/// where it declines the count-and-fill builder's table in parts, the stripes writing the `u16`
/// offsets into vectors the pool lends (`x_flat_in_parts`, items SC9b (2) and SC9d of line NP).
#[inline(never)]
pub(crate) fn x_bx_build_compressed_lookup<const WORD: usize>(
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    parts: usize,
) -> Option<Result<XBxCompressedLookup, NativeError>> {
    let word_size = WORD;
    if query.len() > X_U16_LETTERS {
        return x_build_compressed_on(
            word_size,
            scaled_threshold,
            query,
            locations,
            x_bx_clut_pool(),
            parts,
        )
        .map(|built| {
            built.map(|table| match table {
                XCompressedLookup::Reference(table) => XBxCompressedLookup::Reference(table),
                XCompressedLookup::Flat(table) => XBxCompressedLookup::Wide(table),
            })
        });
    }
    let reference = || {
        try_build_blosum62_compressed_lookup(word_size, scaled_threshold, query, locations)
            .map(|built| built.map(XBxCompressedLookup::Reference))
    };
    if !x_bpclut_on() {
        return reference();
    }
    // The bucket fill in `parts`, and where it declines the count-and-fill builder's table in
    // `parts` (`x_flat_in_parts`; 1: on this thread), on the pool's vectors.
    let pooled = x_bx_clut_pool();
    let bucket = if x_bpffill_on() {
        x_bx_buckets_on::<WORD>(scaled_threshold, query, locations, pooled, parts)
    } else {
        XBucketBuild::Declined
    };
    let built = match bucket {
        XBucketBuild::Built(built) => built,
        XBucketBuild::Declined => x_flat_in_parts::<u16>(
            ScoringMatrix::Blosum62,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
            pooled,
        )
        .unwrap_or_else(|| {
            x_try_build_flat_in_chunks(
                word_size,
                scaled_threshold,
                query,
                locations,
                X_COUNT_CHUNK,
                0,
            )
            .map(XFlatBuild::x_offsets)
        }),
    };
    match built? {
        XFlatBuild::Table(table) => Some(Ok(XBxCompressedLookup::Flat(table))),
        XFlatBuild::TooLarge => reference(),
        XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
// NCBI builds a query chunk's table on one thread before the search threads start
// (c++/src/algo/blast/api/prelim_stage.cpp:145-188 starts them for the search).
/// Item SC9b (2) of line NP: the count-and-fill builder's table of `matrix`'s words built by `parts`
/// tasks of the pool the build runs on (`x_clut_par::x_try_build_flat_in_parts`, the same table slot
/// for slot), with offsets of type `H` written by the stripes and, with `pooled`
/// (`LOSAT_X_BXCLUTPOOL`), on vectors the pool of BLASTX's tables lends: a BLASTX unit under the cap
/// (`LOSAT_X_BXBUILDPAR`, `blastx/x_bx_mem.rs`) where the bucket fill declines (LOSAT_X_BPFFILL off,
/// a query of 2^22 letters or more).
/// `None` where the builder runs on this thread: `parts` 1, or a build without threads.
#[inline(always)]
fn x_flat_in_parts<H: XQueryOffset + XPooledOffset>(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    parts: usize,
    pooled: bool,
) -> Option<Option<XFlatBuild<H>>> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if parts > 1 {
        // LOSAT_X_BXCLUTPOOL: the table on a set of vectors the pool lends (allocated by the
        // build's caller once, not by the pool's threads for each table: freed there, glibc's
        // raised mmap threshold left them in those threads' arenas); a build that makes no table
        // drops them and gives an empty set back against the one lent.
        let lent = pooled.then(|| x_flat_pool::<H>().lend());
        let built = x_clut_par::x_try_build_flat_in_parts(
            matrix,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
            lent,
        );
        if pooled && !matches!(built, Some(XFlatBuild::Table(_))) {
            drop(x_flat_pool::<H>().take_back(XFlatTableVectors::default()));
        }
        return Some(built);
    }
    let _ = (
        matrix,
        word_size,
        scaled_threshold,
        query,
        locations,
        parts,
        pooled,
    );
    None
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354 (see
// `x_tbn_build_compressed_lookup`)
/// `x_tbn_build_compressed_lookup`, with `pooled` the builds on vectors kept between builds
/// (`LOSAT_X_BXCLUTPOOL`), in `parts` (1: on this thread): the bucket fill, or where it declines the
/// count-and-fill builder's table (`x_flat_in_parts`).
fn x_build_compressed_on(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pooled: bool,
    parts: usize,
) -> Option<Result<XCompressedLookup, NativeError>> {
    let reference = || {
        try_build_blosum62_compressed_lookup(word_size, scaled_threshold, query, locations)
            .map(|built| built.map(XCompressedLookup::Reference))
    };
    if !x_bpclut_on() {
        return reference();
    }
    // The bucket fill in `parts` (1: on this thread), and where it declines the count-and-fill
    // builder's table in `parts` (`x_flat_in_parts`), on the pool's vectors.
    let bucket = if x_bpffill_on() {
        x_buckets_on(
            word_size,
            scaled_threshold,
            query,
            locations,
            XRecordFill {
                pooled,
                parts,
                ..XRecordFill::default()
            },
        )
    } else {
        XBucketBuild::Declined
    };
    let built = match bucket {
        XBucketBuild::Built(built) => built,
        XBucketBuild::Declined => x_flat_in_parts::<i32>(
            ScoringMatrix::Blosum62,
            word_size,
            scaled_threshold,
            query,
            locations,
            parts,
            pooled,
        )
        .unwrap_or_else(|| {
            x_try_build_flat_in_chunks(
                word_size,
                scaled_threshold,
                query,
                locations,
                X_COUNT_CHUNK,
                0,
            )
        }),
    };
    match built? {
        XFlatBuild::Table(table) => Some(Ok(XCompressedLookup::Flat(table))),
        XFlatBuild::TooLarge => reference(),
        XFlatBuild::OutOfMemory => Some(Err(NativeError::out_of_memory())),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-149
/// Whether the flat table is built by `pool`'s threads: a pool of more than one thread, in a build
/// with threads.
pub(crate) fn x_pool_builds(pool: &SearchPool<'_>) -> bool {
    cfg!(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )) && pool.enabled()
        && pool.threads() > 1
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
// NCBI builds a query chunk's table on one thread before the search threads start
// (c++/src/algo/blast/api/prelim_stage.cpp:145-188 starts them for the search).
/// Line RG item X-bxmem-r: blastp-fast's flat table of `matrix`'s words (BLOSUM62's: its constant
/// matrix) by the bucket fill in parts on `pool`'s threads (`x_buckets_with`: about 4 bytes per
/// append, against the 8 of the count-and-fill builder in parts, `x_clut_par.rs`), with
/// LOSAT_X_BPLKPFLAT's extra tasks, spare vectors, and kept record buffers (`x_flat_args`; mode
/// `Off`: none). `None` where it does not run (LOSAT_X_BPFFILL off) or declines (a query of 2^22
/// letters or more): the count-and-fill builder in parts then builds the table.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_bp_buckets_in_pool(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<Option<XFlatBuild>> {
    if !x_bpffill_on() {
        return None;
    }
    let on = x_flat_args.mode != XLkpFlat::Off;
    let fill = XRecordFill {
        parts: pool.threads(),
        extra: x_flat_args.extra.filter(|_| on),
        spare: x_flat_args.spare.filter(|_| on),
        segments: x_flat_args.segments.filter(|_| on),
        ..XRecordFill::default()
    };
    let bucket = pool.install(|| {
        if matrix == ScoringMatrix::Blosum62 {
            x_buckets_on(word_size, scaled_threshold, query, locations, fill)
        } else {
            x_buckets_of(matrix, word_size, scaled_threshold, query, locations, fill)
        }
    });
    match bucket {
        XBucketBuild::Built(built) => {
            if on && matches!(built, Some(XFlatBuild::Table(_))) {
                X_LKPFLAT_TABLES.fetch_add(1, Ordering::Relaxed);
            }
            Some(built)
        }
        XBucketBuild::Declined => None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
/// EXPERIMENT (LOSAT_X_BPCLUT): the flat table, by `pool`'s threads when `x_pool_builds` (the same
/// table: the bucket fill in parts, `x_bp_buckets_in_pool`, or `x_clut_par.rs`; `x_flat_args` as
/// LOSAT_X_BPLKPFLAT gives it), else by the serial builder
/// (which uses only `x_flat_args.appends`: it runs none of the extra tasks and takes no vectors).
pub(crate) fn x_build_flat_in_pool(
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<XFlatBuild> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if x_pool_builds(pool) {
        if let Some(built) = x_bp_buckets_in_pool(
            ScoringMatrix::Blosum62,
            word_size,
            scaled_threshold,
            query,
            locations,
            pool,
            x_flat_args,
        ) {
            return built;
        }
        return x_clut_par::x_try_build_flat_in_pool(
            word_size,
            scaled_threshold,
            query,
            locations,
            pool,
            x_flat_args,
        );
    }
    let _ = pool;
    x_try_build_flat_reserving(
        word_size,
        scaled_threshold,
        query,
        locations,
        x_flat_args.appends,
    )
}

// No NCBI counterpart: compares two of LOSAT's flat tables (the tests' check).
/// Panics unless the two flat tables are equal, field by field and slot by slot.
#[cfg(test)]
pub(crate) fn x_assert_same_flat_tables(got: &XFlatCompressedLookup, want: &XFlatCompressedLookup) {
    x_assert_same_flat_tables_as("flat tables:", got, want);
}

// No NCBI counterpart: compares two of LOSAT's flat tables (the tests' check).
/// `x_assert_same_flat_tables` with the messages starting with `what`.
#[cfg(test)]
pub(crate) fn x_assert_same_flat_tables_as(
    what: &str,
    got: &XFlatCompressedLookup,
    want: &XFlatCompressedLookup,
) {
    assert!(
        got.word_length == want.word_length
            && got.compressed_alphabet_size == want.compressed_alphabet_size
            && got.reciprocal_alphabet_size == want.reciprocal_alphabet_size
            && got.longest_chain == want.longest_chain
            && got.pv_array_bts == want.pv_array_bts
            && got.scaled_compress_table_u8 == want.scaled_compress_table_u8,
        "{what} table header differs"
    );
    assert!(got.pv == want.pv, "{what} pv differs");
    if let Some(index) = got
        .starts
        .iter()
        .zip(&want.starts)
        .position(|(got, want)| got != want)
        .or((got.starts.len() != want.starts.len()).then_some(0))
    {
        panic!("{what} starts differ at cell {index}");
    }
    if let Some(slot) = got
        .hits
        .iter()
        .zip(&want.hits)
        .position(|(got, want)| got != want)
        .or((got.hits.len() != want.hits.len()).then_some(0))
    {
        panic!("{what} hits differ at slot {slot}");
    }
}

/// Panics unless `flat` is `reference` (every cell's hits in the reference's scan order, the PV
/// array, the scan's parameters).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:337-348
#[cfg(test)]
pub(crate) fn x_assert_same_compressed_table(
    flat: &XFlatCompressedLookup,
    reference: &BlastCompressedAaLookupTable,
) {
    assert!(
        flat.word_length == reference.word_length
            && flat.compressed_alphabet_size == reference.compressed_alphabet_size
            && flat.reciprocal_alphabet_size == reference.reciprocal_alphabet_size
            && flat.longest_chain == reference.longest_chain
            && flat.pv_array_bts == reference.pv_array_bts
            && flat.scaled_compress_table_u8 == reference.scaled_compress_table_u8,
        "compressed table: table header differs"
    );
    assert!(flat.pv == reference.pv, "compressed table: pv differs");
    assert_eq!(
        flat.starts.len(),
        reference.backbone.len() + 1,
        "compressed table: backbone size differs"
    );
    for (index, cell) in reference.backbone.iter().enumerate() {
        let hits = flat.cell(index);
        assert!(
            hits.len() == cell.num_used as usize,
            "compressed table: cell {index} count differs ({} vs {})",
            hits.len(),
            cell.num_used
        );
        if cell.num_used > 0 {
            let order = reference.query_offsets_in_scan_order(index);
            assert!(
                hits == order.as_slice(),
                "compressed table: cell {index} differs ({hits:?} vs {order:?})"
            );
        }
    }
}

#[cfg(test)]
#[path = "x_clut_direct_tests.rs"]
mod tests;
