//! EXPERIMENT (LOSAT_X_BPLKPAHEAD): in the blastp block search
//! (`LOSAT_X_BPQBLOCK`, `x_query_blocks.rs`), the next block's query frames, lookup table and query
//! contexts are built during the block before it, by a task on the search's pool, instead of at the
//! start of the next block's own search.
//!
//! Without the switch each block's search (`run_resolved_in_pool`) encodes its queries
//! (`blastp_query_frames`) and builds its table and contexts (`blastp_compressed_lookup` for
//! blastp-fast, `blastp_aa_lookup` for exact blastp) before it scans the subjects, and its serial
//! stages (set-up, final traceback, output) and the tail of its redo windows leave the pool's other
//! threads idle. Exact blastp's table is built on the block's thread alone (11-15 ms per block of
//! 50,000 letters at 16 threads on the workstation, line R `REPORT_R3.md` §5.2), while the other 15
//! threads wait. In the human x yeast blastp-fast job at 16
//! threads (workstation, `LOSAT_X_BPQBLOCK=50000`, with `LOSAT_X_BPLKPFLAT` and
//! `LOSAT_X_BPSUBJRUN`) the lookup stage took 1.91 s of the 6.88 s, with 1.87 s of idle pool time in
//! the job (perf-mb-20261014 `logs/split2_report.md`). With the switch on, block i's search starts
//! block i + 1's build as soon as block i's own table is ready (at the block's start when it was
//! itself built ahead), as one task spawned in a `rayon::in_place_scope` around block i's search
//! (`XLookupAhead::run_block`); block i + 1's search then takes the values instead of computing them.
//!
//! Item SC2d: blastp-fast's flat table is built ahead in two phases via the 4-byte-per-append
//! record fill in parts (`x_bp_compressed_block_pass1` + `x_bp_compressed_block_finish`):
//! 1. Phase 1 starts when block i's table is ready (`lookup_ready`), overlapping with block i's
//!    preliminary scan: it encodes block i + 1's query frames, runs its Karlin tasks and Pass 1
//!    record fill (closing at an NCBI batch boundary without pre-counting), holding only ~4 B per
//!    append plus kept `XSegmentPool` buffers without touching `XFlatSpare`.
//! 2. Phase 2 starts after block i's preliminary stage (`after_prelim`): block i's thread returns
//!    its flat table's vectors (`starts`, `hits`, `pv`) to `x_bp_lookup_spare` (`XFlatSpare::give`)
//!    and hands off to Pass 2/3 (`x_bp_compressed_block_finish`), which recycles `XFlatSpare` and
//!    runs beside block i's redo tail, traceback and report formatting.
//!
//! Where a searched batch of block i is split, block i's last table is that of the batch's last
//! query chunk (`XAheadBlock::x_last_table`), which starts Phase 1 and Phase 2 for block i + 1.
//!
//! Why the reports do not change: block i + 1's frames, table and contexts are functions of block i +
//! 1's query records and the search's arguments only. The task computes them by the calls the
//! block's own search makes, with the same inputs: `blastp_query_frames` of the block's records,
//! and `blastp_compressed_lookup` with the block's batches (the block's part of the search's input,
//! `QueryInput::slice`, whose repeats count their earlier records' letters, cut by the search's
//! batch size, as the block loop gives them to `run_resolved_in_pool`) and lengths,
//! and the same pool (the flat table and the Karlin blocks do not depend on the threads that
//! compute them, `tblastx/lookup/x_clut_par.rs` and `x_query_blocks.rs`); for exact blastp the call
//! of `blastp_aa_lookup` (`blastp_aa_lookup_ahead`: the same threshold, matrix, word length and
//! `check_ideal`), the in-place builder on the block search's spare vectors
//! (`tblastx/lookup/x_lut_direct.rs` `XAaSpares`: cleared and zero-filled to the table's sizes, as
//! the C `calloc` gives them) with neighbour lists memoised under the same key (each list is a
//! function of the word, the matrix, the threshold, the word length and the alphabet; a list
//! memoised by another thread is the list the recursion gives again). It is a leaf task: no rayon
//! inside, no lock but its spare's, held around a move. Nothing of block i reads them, and they
//! read nothing that block i writes: the only shared state is the block search's spare vectors,
//! whose values no build reads (`x_clut_direct.rs`, `x_clut_par.rs`; the exact build writes every
//! entry it keeps), the kept record buffers (`XSegmentPool`), and the exact build's neighbour
//! lists, which only one build uses at a time. For blastp-fast, block i + 1's build starts only
//! after block i's thread has given its flat table to `x_bp_lookup_spare` after block i's
//! preliminary stage, so nothing of block i reads or writes the spare or segment pool while block
//! i + 1's build runs. No floating-point operation changes order: each context's Karlin block is
//! the same call on the same letters. The search of block i + 1 checks that the values are those
//! of its own records (address and count of the slice).
//!
//! Where it acts: the block search, with `-subject` or `-db` (the block loop and the lookup region
//! are the same; `blast_engine/database.rs` only reads the subjects), on a pool of more than one
//! thread: for blastp-fast (`CompressedAaLookupTable`) where `LOSAT_X_BPLKPFLAT` acts on the flat
//! table of `LOSAT_X_BPCLUT` (on, `x_query_blocks::x_bp_lookup_spare`) and `LOSAT_X_BPFFILL` is on
//! (the blocks close in their build, `x_cut_in_build`; at `LOSAT_X_BPFFILL=0` each block builds its
//! own table and nothing is built ahead; before case 3a the next block's table was built ahead with
//! either setting, case 3a removed that build); for exact blastp
//! (`AaLookupTable`) where its table is built in place (`x_query_blocks::x_bp_aa_spares`), not
//! with `LOSAT_DIAGNOSTICS` (whose reference builder prints its phases, which would come earlier).
//! Not at one thread or for the search of all queries. The query chunks of a split batch build their
//! own tables inside their block's search; for blastp-fast the last of a block's chunks starts the
//! next block's build (above); exact blastp's build ahead, sized on the block's own table
//! (`x_make_room`), starts when that table is ready, as where no batch is split. The last block starts
//! no build.
//!
//! Errors: the task keeps nothing but a table (the compressed blocks' task also gives back, on a
//! refused build, the state that block's own build starts from). A build that fails (its `Err` is
//! dropped), that the reference builder would make (`TooLarge`), or whose vectors lack the room
//! (below) gives no values, and block i + 1 builds inline as without the switch, so its error is
//! raised by the same call at the same point of its search: after block i's rows, before any of
//! block i + 1's.
//!
//! Panics: the task catches a panic of its build (`catch_unwind`) and keeps it, and the block loop
//! resumes it (`resume_unwind`) when block i + 1's search would start, after block i's rows, at the
//! point where block i + 1's inline build would have raised it (nothing is written in between), so
//! the run ends with the same payload and exit status (101). The panic hook prints its message when
//! the panic happens, on the pool thread that ran the task, so that line can come earlier in standard
//! error (during block i) and name another thread. If block i itself fails, its error ends the run and
//! the kept panic is dropped (its message was printed). With `panic = "abort"` (the release profile)
//! a panic cannot be kept: it ends the process when it happens, as a panic of any pool task does
//! today, possibly before block i's rows are written.
//!
//! No deadlock: the task waits for nothing but its own nested parallel passes (the one-latch passes
//! of the flat table and its Karlin tasks; the exact build has none), which wait for nothing else,
//! and block i's search waits for nothing of the task until the scope ends, after block i's search
//! has returned. A thread that waits inside block i's nested parallel work may steal and run the
//! task (or one of its passes) to the end, and a thread that waits inside the task's passes may run
//! one of block i's jobs to the end; neither waits for the frame it interrupted, so both waits end
//! (memory `rayon-waiting-helper-deadlock`: the hazard there was a spawned loop that waited for
//! progress made elsewhere). The scope's owner, the block's thread, runs the task itself if no
//! other thread took it. The locks the task takes (the spare's, the result's slot) are held only
//! around a move.
//!
//! Memory: for exact blastp two tables are alive at once (block i's, which its search scans, and
//! block i + 1's), so the peak holds one more table's backbone (0.44 MiB), overflow (about 7-8 MiB
//! at `LOSAT_X_BPQBLOCK=50000`) and PV array (3.5 KiB), plus block i + 1's query frames and
//! contexts. For blastp-fast (item SC2d) block i + 1's Phase 1 overlaps with block i's preliminary
//! stage holding only 4 B per append (reusing `x_bp_segments`), and Phase 2 starts only after block
//! i's thread gives its flat table's vectors (`starts`, `hits`, `pv`) back to `x_bp_lookup_spare`,
//! so only one flat table is alive at once while recycling both table vectors and record buffers.
//! For exact blastp, all of the table's
//! vectors are allocated by the block search's thread (`XAaSpares::x_make_room` when block i's
//! table is ready, with the zero hits `XCell::PAD_HITS`; each block's table is given back at the
//! end of its search, unless a searched batch of the block is split: then it is freed before the
//! chunks), and its neighbour lists (about 1.5-1.9 MiB) are moved to `XAaSpares` once.
//!
//! `LOSAT_X_BPLKPAHEAD` is a switch of the strict set (on by default since 2026-10-17): on unless it is `0`.
//!
//! With `LOSAT_X_STATS`, `main` prints `[X_STATS] BPLKPAHEAD blocks= prebuilt= dropped=` at exit
//! when a counter is not zero (`blocks`: blocks searched where the switch acts; `prebuilt`: blocks
//! that took values built ahead; `dropped`: builds ahead that gave no values). The unit tests
//! `values_built_ahead_are_the_values_the_block_builds_itself` (exact blastp: a block's values
//! built ahead and inline), `blocks_closed_in_the_build_hold_the_values_each_block_builds_itself`
//! (blastp-fast: the blocks of `run_compressed_blocks`) and
//! `values_built_in_two_phases_in_each_order_are_the_values_the_block_builds_itself` (blastp-fast:
//! the block's table back after Phase 1 ended, while it runs and before it starts) compare the
//! query frames, the table and the contexts (the Karlin blocks bit for bit).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215
//! NCBI makes each batch's lookup table when that batch's search is set up, after the previous
//! batch's report. The table is a function of the batch's queries and the options only, so building
//! it earlier, beside the previous block's search, gives the same table. Scheduling only.

use crate::cli::NativeError;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::utils::x_mapped::X_MAPPED_BYTES;
use std::cell::Cell;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use std::sync::{Mutex, PoisonError};

use super::{blastp_aa_lookup_ahead, blastp_query_frames, BlastpRuntimeLookup};
use crate::algorithm::blastp::args::{BlastpLookupTableType, ResolvedBlastpArgs};
use crate::algorithm::blastp::x_query_blocks::{
    x_bp_aa_block_spare, x_bp_aa_spares, x_bp_lkreuse, x_bp_lookup_spare, XLookupFlat, XLookupFor,
};
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
    x_bp_build_compressed_block, x_bp_compressed_block_finish, x_bp_compressed_block_pass1,
    x_bpclut_on, XBlockCarry, XCompressedBlockPass1, XCompressedLookup, XFlatCompressedLookup,
    XPairTable,
};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
    x_bp_with_build_gang, x_ensure_hits_room,
};
use crate::algorithm::tblastx::lookup::{
    BackboneCell, BackboneCell16, QueryContext, XAaSpares, XCell,
};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range;
use crate::utils::threading::SearchPool;

// No NCBI counterpart: reads the LOSAT_X_BPLKPAHEAD switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): a strict-set switch, on unless it is `0`.
pub(crate) fn x_bp_lkp_ahead() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPLKPAHEAD"))
}

// No NCBI counterpart: counters of the `[X_STATS] BPLKPAHEAD` line; they change no value NCBI
// computes.
static X_BLOCKS: AtomicU64 = AtomicU64::new(0);
static X_PREBUILT: AtomicU64 = AtomicU64::new(0);
static X_DROPPED: AtomicU64 = AtomicU64::new(0);

// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): with `LOSAT_X_STATS`, the counters' line at exit (printed by
/// `main`) when a counter is not zero: `[X_STATS] BPLKPAHEAD blocks= prebuilt= dropped=`.
pub(crate) fn x_bp_lkp_ahead_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let load = |counter: &AtomicU64| counter.load(Ordering::Relaxed);
        let (blocks, prebuilt, dropped) = (load(&X_BLOCKS), load(&X_PREBUILT), load(&X_DROPPED));
        if blocks != 0 || prebuilt != 0 || dropped != 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BPLKPAHEAD blocks={blocks} prebuilt={prebuilt} dropped={dropped}"
            );
        }
    }
}

// No NCBI counterpart: identifies a block's records; it changes no value NCBI computes.
/// The address and count of a block's query records (the slice the block loop gives its search).
fn x_key(query_records: &[FastaRecord]) -> (usize, usize) {
    (query_records.as_ptr() as usize, query_records.len())
}

/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): a block's query frames, lookup table (blastp-fast's flat table
/// or exact blastp's table) and query contexts, built ahead of its search (`x_build_ahead`).
pub(super) struct XAheadLookup {
    /// The block's query records (`x_key`).
    key: (usize, usize),
    query_frames: Vec<Vec<QueryFrame>>,
    table: BlastpRuntimeLookup,
    contexts: Vec<QueryContext>,
}

impl XAheadLookup {
    // No NCBI counterpart: hands over values built ahead; it changes no value NCBI computes.
    /// The query frames (taken; the search keeps them as its own).
    pub(super) fn take_query_frames(&mut self) -> Vec<Vec<QueryFrame>> {
        std::mem::take(&mut self.query_frames)
    }
}

/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): what a block's search (`run_resolved_in_pool`) gets from the block
/// loop: the values built ahead for it, if any, and the start of the next block's build, called
/// once on the block's thread when the block's lookup table is ready (`lookup_ready`). Every other
/// search gets `none()`.
pub(super) struct XAheadBlock<'a> {
    prebuilt: Option<XAheadLookup>,
    /// Whether `prebuilt` came from a `LOSAT_X_BPLKPAHEAD` task (`X_PREBUILT`/`X_DROPPED` counted)
    /// rather than an inline initial block built before the search loop.
    counted_prebuilt: bool,
    start_next: Option<&'a dyn Fn(&BlastpRuntimeLookup)>,
    /// Item SC2d: called once on the block's thread after the block's preliminary stage with the
    /// block's flat table, whose vectors go to the spare before the next block's build starts.
    after_prelim_flat: Option<&'a dyn Fn(XFlatCompressedLookup)>,
    /// EXPERIMENT (LOSAT_X_BPLKDROP): whether a later block's build may take the vectors of this
    /// block's table from the block search's spares (`x_table_taken_later`).
    table_taken_later: bool,
}

impl<'a> XAheadBlock<'a> {
    // No NCBI counterpart: chooses LOSAT's path; it changes no value NCBI computes.
    /// Nothing built ahead and nothing to start: the search as without the switch.
    pub(super) fn none() -> Self {
        Self {
            prebuilt: None,
            counted_prebuilt: false,
            start_next: None,
            after_prelim_flat: None,
            table_taken_later: true,
        }
    }

    // No NCBI counterpart: the initial block lookup left in `slot` (`x_resolve_block_mode`), or none.
    pub(super) fn from_initial(slot: &std::sync::Mutex<Option<XAheadLookup>>) -> Self {
        match slot.lock().unwrap_or_else(|e| e.into_inner()).take() {
            Some(initial) => Self::with_initial(initial),
            None => Self::none(),
        }
    }

    // No NCBI counterpart: hands an already-built initial block lookup to a single-block search
    // without incrementing `LOSAT_X_BPLKPAHEAD` counters.
    pub(super) fn with_initial(prebuilt: XAheadLookup) -> Self {
        Self {
            prebuilt: Some(prebuilt),
            counted_prebuilt: false,
            start_next: None,
            after_prelim_flat: None,
            table_taken_later: false,
        }
    }

    // No NCBI counterpart: hands over values built ahead (module header); it changes no value NCBI
    // computes.
    /// The values built ahead for `query_records` (the same slice), counted as taken when from a
    /// build-ahead task; values built for another slice are dropped and the search builds its own.
    pub(super) fn take_prebuilt(&mut self, query_records: &[FastaRecord]) -> Option<XAheadLookup> {
        let prebuilt = self.prebuilt.take()?;
        if prebuilt.key != x_key(query_records) {
            if self.counted_prebuilt {
                X_DROPPED.fetch_add(1, Ordering::Relaxed);
            }
            return None;
        }
        if self.counted_prebuilt {
            X_PREBUILT.fetch_add(1, Ordering::Relaxed);
        }
        Some(prebuilt)
    }

    // No NCBI counterpart: starts the next block's build (module header); it changes no value NCBI
    // computes.
    /// The block's lookup table is `lookup`: starts the next block's build, if the block loop gave
    /// one to start.
    pub(super) fn lookup_ready(&self, lookup: &BlastpRuntimeLookup) {
        if let Some(start_next) = self.start_next {
            start_next(lookup);
        }
    }

    // No NCBI counterpart: hands the vectors of a table that nothing reads any more to the next
    // block's build (module header, item SC2d); it changes no value NCBI computes.
    /// The block's preliminary stage has ended and nothing reads its lookup table `lookup` any more:
    /// where the block loop gave the second part of the next block's flat table to start, a flat
    /// table's vectors go to it (`None`: the table was taken); otherwise the table is given back.
    pub(super) fn after_prelim(&self, lookup: BlastpRuntimeLookup) -> Option<BlastpRuntimeLookup> {
        match (lookup, self.after_prelim_flat) {
            (BlastpRuntimeLookup::CompressedFlat(table), Some(after_prelim_flat)) => {
                after_prelim_flat(table);
                None
            }
            (lookup, _) => Some(lookup),
        }
    }

    // No NCBI counterpart: scheduling and memory only (module header, item SC2d); it changes no
    // value NCBI computes.
    /// What the search of the block's last table gets where that table is not the block's own: the
    /// last query chunk of a split batch of the block (`search_split_query_batches`), whose table is
    /// ready after the block's scan and the other chunks' builds. Where the next block's build takes
    /// the vectors of the block's last table (blastp-fast's flat table in two parts, item SC2d): the
    /// start of that build (`lookup_ready`) and its second part's vectors (`after_prelim`). Exact
    /// blastp's build ahead takes vectors sized on the block's own table (`x_make_room`, of the
    /// block's width of hits, which a chunk's table does not have): the block's own table starts it
    /// (`x_starts_at_own_table`), and the chunk gets nothing. Nothing built ahead.
    pub(super) fn x_last_table(&self) -> XAheadBlock<'a> {
        XAheadBlock {
            prebuilt: None,
            counted_prebuilt: false,
            start_next: self.after_prelim_flat.and(self.start_next),
            after_prelim_flat: self.after_prelim_flat,
            table_taken_later: self.table_taken_later,
        }
    }

    // No NCBI counterpart: scheduling only; it changes no value NCBI computes.
    /// Whether the block's own table, when ready, starts the next block's build where a searched
    /// batch of the block is split (`chunks_follow`): exact blastp's (its build ahead is sized on the
    /// block's own table); blastp-fast's flat table waits for the block's last table, its last query
    /// chunk's (`x_last_table`). Where no batch is split the block's own table is its last.
    pub(super) fn x_starts_at_own_table(&self, chunks_follow: bool) -> bool {
        !chunks_follow || self.after_prelim_flat.is_none()
    }

    // No NCBI counterpart: scheduling only; it changes no value NCBI computes.
    /// Whether this search's table starts the next block's build (`lookup_ready` or `after_prelim`).
    pub(super) fn x_starts_next(&self) -> bool {
        self.start_next.is_some() || self.after_prelim_flat.is_some()
    }

    // No NCBI counterpart: memory only (LOSAT_X_BPLKDROP); it changes no value NCBI computes.
    /// Whether a later block's build may take the vectors of this block's lookup table, which the
    /// search gives to the block search's spares at its end (`x_query_blocks::x_bp_lookup_spare`,
    /// `x_bp_aa_spares`): the next block's own build where the switch does not act, the build
    /// ahead of the block after the next where it does (`x_make_room`, called when the next block's
    /// table is ready). True for `none()` (a search that is not a block of the block loop; outside
    /// the block search there are no spares).
    pub(super) fn x_table_taken_later(&self) -> bool {
        self.table_taken_later
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215 (module header)
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the lookup table and contexts of the lookup region from values
/// built ahead (`prebuilt`, whose query frames the search took with `take_query_frames`). They are
/// the values the block's own build gives (module header; its unit tests compare them).
pub(super) fn x_use_prebuilt(prebuilt: XAheadLookup) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    let XAheadLookup {
        table, contexts, ..
    } = prebuilt;
    (table, contexts)
}

/// What the build ahead of a block gave (`V`: its values).
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    expect(
        dead_code,
        reason = "Values, Dropped and Panicked are constructed only by x_run_with_build_ahead (used only with `parallel` threads)"
    )
)]
enum XBuilt<V> {
    Values(V),
    /// No values: the block builds inline (module header).
    Dropped,
    /// The build panicked: resumed where the block's search would start.
    Panicked(Box<dyn std::any::Any + Send>),
}

// No NCBI counterpart: hands over the outcome of a build ahead (module header); it changes no value
// NCBI computes.
/// The values that the outcome of the build ahead of a block gives that block: its values; none for
/// a build that gave none (counted), so that the block builds inline; a kept panic is resumed here,
/// before the block's search (module header).
fn x_take_built<V>(built: Option<XBuilt<V>>) -> Option<V> {
    match built? {
        XBuilt::Values(values) => Some(values),
        XBuilt::Dropped => {
            X_DROPPED.fetch_add(1, Ordering::Relaxed);
            None
        }
        XBuilt::Panicked(payload) => std::panic::resume_unwind(payload),
    }
}

// No NCBI counterpart: hands over the outcome of a build ahead (module header); it changes no value
// NCBI computes.
/// The outcome of a build ahead from its result under `catch_unwind`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_built_of<V>(outcome: std::thread::Result<Option<V>>) -> XBuilt<V> {
    match outcome {
        Ok(Some(values)) => XBuilt::Values(values),
        Ok(None) => XBuilt::Dropped,
        Err(payload) => XBuilt::Panicked(payload),
    }
}

// No NCBI counterpart: scheduling only (module header: why the scope cannot deadlock); it changes no
// value NCBI computes.
/// Lock-only handoff state between Phase 1 (4 B record pass during block i's preliminary scan) and
/// Phase 2 (Pass 2/3 recycling `XFlatSpare` after block i's preliminary scan). Zero blocking waits
/// inside spawned tasks: whichever side finishes second launches Phase 2.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
enum XPhase2Hand<P> {
    NotStarted,
    Running,
    Pass1Done(std::thread::Result<Option<P>>),
    PrelimDone,
    Done,
}

// No NCBI counterpart: scheduling only (module header: why the scope cannot deadlock); it changes no
// value NCBI computes.
/// Two-phase build-ahead scheduling for compressed-table blocks inside one `rayon::in_place_scope`:
/// `start_phase1` spawns `phase1` (4 B record Pass 1 + Karlin, touching neither `XFlatSpare` nor
/// block i's table); `start_phase2` signals that block i has returned its flat table to
/// `XFlatSpare`, launching `phase2` as soon as `phase1` is ready (or letting `phase1`'s task run
/// `phase2` directly when `phase1` finishes after `prelim`). If `run` succeeds without invoking
/// `start_phase2` (e.g. a reference fallback table) after `phase1` completed, `phase2` runs once
/// the scope exits so no prepared block is lost.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[allow(clippy::too_many_arguments)]
fn x_run_with_two_phase_ahead<P: Send, V: Send, R>(
    pool: &SearchPool<'_>,
    largest_hits: &Cell<usize>,
    next_hits_of: fn(&P) -> usize,
    phase1: impl FnOnce() -> Option<P> + Send,
    phase2: impl FnOnce(P) -> Option<V> + Send,
    run: impl FnOnce(&dyn Fn(), &dyn Fn(XFlatCompressedLookup)) -> anyhow::Result<R>,
) -> (anyhow::Result<R>, Option<XBuilt<V>>) {
    let hand: Mutex<XPhase2Hand<P>> = Mutex::new(XPhase2Hand::NotStarted);
    let phase2_slot: Mutex<Option<_>> = Mutex::new(Some(phase2));
    let built: Mutex<Option<XBuilt<V>>> = Mutex::new(None);
    let run_finish = |outcome: std::thread::Result<Option<P>>| {
        let final_outcome = match outcome {
            Ok(Some(prep)) => {
                if let Some(f2) = phase2_slot
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .take()
                {
                    x_built_of(std::panic::catch_unwind(std::panic::AssertUnwindSafe(
                        move || f2(prep),
                    )))
                } else {
                    XBuilt::Dropped
                }
            }
            Ok(None) => XBuilt::Dropped,
            Err(payload) => XBuilt::Panicked(payload),
        };
        *built.lock().unwrap_or_else(PoisonError::into_inner) = Some(final_outcome);
    };
    let spare_hits_cap = AtomicUsize::new(0);
    let needs_main_hits_grow = |outcome: &std::thread::Result<Option<P>>| -> bool {
        outcome
            .as_ref()
            .ok()
            .and_then(|o| o.as_ref())
            .is_some_and(|p| {
                let next_hits = next_hits_of(p);
                let cap = next_hits.saturating_add(next_hits / 4);
                next_hits > spare_hits_cap.load(Ordering::Acquire)
                    && cap.saturating_mul(std::mem::size_of::<i32>()) < X_MAPPED_BYTES
            })
    };
    // The hits are lent to the next block's Pass 1 (`XDeadHits`, the block search's lender), whether
    // its records are complete or not: its records pay for each fresh page they write with one page
    // of them, and its partition pays for each hits page it faults with one read record page, so a
    // page is returned only to pay for one that must be faulted.
    let give_table = |mut table: XFlatCompressedLookup, next_hits: usize| {
        let seen = next_hits.max(table.hits.len());
        largest_hits.set(largest_hits.get().max(seen));
        x_ensure_hits_room(&mut table, next_hits);
        spare_hits_cap.store(table.hits.capacity(), Ordering::Release);
        if let Some(spare) = x_bp_lookup_spare(pool) {
            let dead = crate::algorithm::blastp::x_query_blocks::x_bp_segments(pool)
                .map(|segments| &segments.dead);
            if let Some(dead) = dead {
                dead.lend(&table.hits);
            }
            spare.give(table, dead);
        }
    };
    let result = rayon::in_place_scope(|scope| {
        let phase1_cell = Cell::new(Some(phase1));
        let hand_ref = &hand;
        let run_finish_ref = &run_finish;
        let needs_main_ref = &needs_main_hits_grow;
        let start_phase1 = || {
            if let Some(f1) = phase1_cell.take() {
                {
                    let mut guard = hand_ref.lock().unwrap_or_else(PoisonError::into_inner);
                    if matches!(*guard, XPhase2Hand::NotStarted) {
                        *guard = XPhase2Hand::Running;
                    }
                }
                scope.spawn(move |_| {
                    // Pass 1's helpers go on into Phase 2 where the search has given its table
                    // when Pass 1 ends (line RG-X 85, `x_bp_with_build_gang`).
                    let given = || {
                        matches!(
                            *hand_ref.lock().unwrap_or_else(PoisonError::into_inner),
                            XPhase2Hand::PrelimDone
                        )
                    };
                    x_bp_with_build_gang(pool, &given, move || {
                        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f1));
                        let run_now = {
                            let mut guard = hand_ref.lock().unwrap_or_else(PoisonError::into_inner);
                            match std::mem::replace(&mut *guard, XPhase2Hand::Done) {
                                XPhase2Hand::PrelimDone if !needs_main_ref(&outcome) => true,
                                _ => {
                                    *guard = XPhase2Hand::Pass1Done(outcome);
                                    return;
                                }
                            }
                        };
                        if run_now {
                            run_finish_ref(outcome);
                        }
                    });
                });
            }
        };
        let start_phase2 = |table: XFlatCompressedLookup| {
            if let Some(f1) = phase1_cell.take() {
                give_table(table, 0);
                *hand_ref.lock().unwrap_or_else(PoisonError::into_inner) = XPhase2Hand::Done;
                scope.spawn(move |_| {
                    // The table is given: Phase 2 follows Pass 1 at once, on its gang.
                    x_bp_with_build_gang(pool, &|| true, move || {
                        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f1));
                        if needs_main_ref(&outcome) {
                            *hand_ref.lock().unwrap_or_else(PoisonError::into_inner) =
                                XPhase2Hand::Pass1Done(outcome);
                        } else {
                            run_finish_ref(outcome);
                        }
                    });
                });
                return;
            }
            let ready = {
                let mut guard = hand_ref.lock().unwrap_or_else(PoisonError::into_inner);
                if matches!(*guard, XPhase2Hand::Pass1Done(_)) {
                    match std::mem::replace(&mut *guard, XPhase2Hand::Done) {
                        XPhase2Hand::Pass1Done(outcome) => Some(outcome),
                        _ => None,
                    }
                } else {
                    None
                }
            };
            if let Some(outcome) = ready {
                let next_hits = outcome
                    .as_ref()
                    .ok()
                    .and_then(|o| o.as_ref())
                    .map_or(0, next_hits_of);
                give_table(table, next_hits);
                scope.spawn(move |_| {
                    run_finish_ref(outcome);
                });
                return;
            }
            give_table(table, 0);
            let raced = {
                let mut guard = hand_ref.lock().unwrap_or_else(PoisonError::into_inner);
                match std::mem::replace(&mut *guard, XPhase2Hand::Done) {
                    XPhase2Hand::Pass1Done(outcome) => {
                        if needs_main_ref(&outcome) {
                            *guard = XPhase2Hand::Pass1Done(outcome);
                            None
                        } else {
                            Some(outcome)
                        }
                    }
                    XPhase2Hand::Running | XPhase2Hand::NotStarted => {
                        *guard = XPhase2Hand::PrelimDone;
                        None
                    }
                    XPhase2Hand::PrelimDone | XPhase2Hand::Done => None,
                }
            };
            if let Some(outcome) = raced {
                scope.spawn(move |_| {
                    run_finish_ref(outcome);
                });
            }
        };
        run(&start_phase1, &start_phase2)
    });
    if result.is_ok() {
        let leftover = hand.into_inner().unwrap_or_else(PoisonError::into_inner);
        if let XPhase2Hand::Pass1Done(outcome) = leftover {
            run_finish(outcome);
        }
    }
    (
        result,
        built.into_inner().unwrap_or_else(PoisonError::into_inner),
    )
}

// No NCBI counterpart: scheduling only (module header: why the scope cannot deadlock); it changes no
// value NCBI computes.
/// The scheduling of `XLookupAhead::run_block`: runs `run` on this thread inside a
/// `rayon::in_place_scope` of the current pool, giving it `spawn`, which `run` calls on this thread
/// when the next block's build may start: the first call spawns `build` as one task of the scope
/// (later calls do nothing). Returns `run`'s result and, once every task of the scope has ended, the
/// build's outcome: its values, none, or its panic (caught; `None` if it was never spawned).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_run_with_build_ahead<V: Send, R>(
    build: impl FnOnce() -> Option<V> + Send,
    run: impl FnOnce(&dyn Fn()) -> R,
) -> (R, Option<XBuilt<V>>) {
    let built: Mutex<Option<XBuilt<V>>> = Mutex::new(None);
    let result = rayon::in_place_scope(|scope| {
        let build = Cell::new(Some(build));
        let built = &built;
        let spawn = || {
            if let Some(build) = build.take() {
                scope.spawn(move |_| {
                    let outcome = x_built_of(std::panic::catch_unwind(
                        std::panic::AssertUnwindSafe(build),
                    ));
                    *built.lock().unwrap_or_else(PoisonError::into_inner) = Some(outcome);
                });
            }
        };
        run(&spawn)
    });
    (
        result,
        built.into_inner().unwrap_or_else(PoisonError::into_inner),
    )
}

// No NCBI counterpart: the floor of the room for the next table's hits (module header); untouched
// capacity is not resident. It changes no value NCBI computes.
/// The fewest overflow entries the room made for exact blastp's next table holds (`x_make_room`):
/// 2^18 (1 MiB).
const X_MIN_HITS_ROOM: usize = 1 << 18;

// No NCBI counterpart: the room for the next table's hits (module header); it changes no value NCBI
// computes.
/// The room for the next block's exact table, from a table of `hits` overflow entries, the most of a
/// table so far (`largest_hits`, raised to `hits`) and the next block's words
/// (`next_words`: the most hits or overflow entries its table can hold, as the block plan counted
/// them, `x_query_blocks::x_block_appends`; 0 where it counted none): the room asked (the next
/// block's words, and at least the largest plus a half and `X_MIN_HITS_ROOM`) and the capacity a
/// vector short of it is given (twice the largest, at least the room). The next block's words bound
/// its table whatever the tables before it hold: a block whose batch is split holds none of that
/// batch's words in its own table (`CallTableWords`), so the next block's table can pass the
/// largest so far by more than a half.
fn x_room_of(largest_hits: &Cell<usize>, hits: usize, next_words: usize) -> (usize, usize) {
    let largest = largest_hits.get().max(hits);
    largest_hits.set(largest);
    let room = (largest + largest / 2).max(X_MIN_HITS_ROOM).max(next_words);
    (room, (2 * largest).max(room))
}

// No NCBI counterpart: which thread allocates the next table's vectors (module header); it changes
// no value NCBI computes.
/// On the block's thread, when its exact table `lookup` is ready: makes `XAaSpares` hold vectors with
/// the room for the next block's table (`x_room_of`, of the next block's `next_words` and the zero
/// hits that the table's width keeps after its overflow, `XCell::PAD_HITS`, which the lengths of
/// `lookup`'s vectors count too), allocating here what is short. `false` where
/// the block's table is not an exact one with its spares (no build ahead then; a flat table's room is
/// made after the block's preliminary stage, `x_ensure_hits_room`).
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    expect(
        dead_code,
        reason = "called only by run_block's build ahead (used only with `parallel` threads)"
    )
)]
fn x_make_room(
    pool: &SearchPool<'_>,
    lookup: &BlastpRuntimeLookup,
    largest_hits: &Cell<usize>,
    next_words: usize,
) -> bool {
    match lookup {
        // Exact blastp: the backbone and the pv array have the sizes of the block's own table (fixed
        // by the word length and the alphabet).
        BlastpRuntimeLookup::Aa(table) => {
            // A table of 4-letter words (item SC8b) is never built ahead (`blastp_aa_lookup_ahead`):
            // no room for it.
            if !super::x_bp_aa_vectors_reused(table) {
                return false;
            }
            let Some(spares) = x_bp_aa_spares(pool) else {
                return false;
            };
            let next_hits = next_words.saturating_add(BackboneCell::PAD_HITS);
            let (room, grown) = x_room_of(largest_hits, table.overflow.len(), next_hits);
            spares.x_make_room(table.backbone.len(), table.pv.len(), room, grown);
            true
        }
        // EXPERIMENT (LOSAT_X_BPLK16): the same for a table of 16-bit hits; the lengths of its
        // vectors count their padding, which the next table of that width has as well: its overflow
        // vector holds its words and `PAD_HITS` zero hits.
        BlastpRuntimeLookup::Aa16(table) => {
            let Some(spares) = x_bp_aa_spares(pool) else {
                return false;
            };
            let next_hits = next_words.saturating_add(BackboneCell16::PAD_HITS);
            let (room, grown) = x_room_of(largest_hits, table.overflow.len(), next_hits);
            spares.x_make_room16(table.backbone.len(), table.pv.len(), room, grown);
            true
        }
        BlastpRuntimeLookup::CompressedFlat(_) | BlastpRuntimeLookup::Compressed(_) => false,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215 (module header)
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the query frames, table and contexts of a block of
/// `query_records` for exact blastp, as its search builds them (module header: the same calls with
/// the same inputs; `batch_size` is the search's query batch size, whose batches decide the
/// queries whose words the table holds, `CallTableWords`), its table on the spare vectors of
/// `XAaSpares`. `None` where the build fails or makes no table on the spare's vectors, and for
/// blastp-fast (its blocks are built in two phases, `x_run_with_two_phase_ahead`).
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    expect(
        dead_code,
        reason = "called only by run_block's build ahead (used only with `parallel` threads)"
    )
)]
fn x_build_ahead(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batch_size: u32,
    pool: &SearchPool<'_>,
) -> Option<XAheadLookup> {
    if args.lookup_table_type != BlastpLookupTableType::AaLookupTable {
        return None;
    }
    let query_frames = blastp_query_frames(args, query_records);
    // The block's batches and the queries whose words its table holds, as `call_lookup` makes them
    // (`CallTableWords`).
    let query_lengths: Vec<usize> = query_records
        .iter()
        .map(|record| record.seq().len())
        .collect();
    let query_batches = query_input.batches(batch_size);
    let words = super::CallTableWords::of(args, &query_batches, &query_lengths, false).ok()?;
    // `blastp_aa_lookup`'s call on the block search's spare vectors.
    let (table, contexts) =
        blastp_aa_lookup_ahead(args, &query_frames, words.words(), x_bp_aa_spares(pool)?)?;
    Some(XAheadLookup {
        key: x_key(query_records),
        query_frames,
        table,
        contexts,
    })
}

// No NCBI counterpart: remaining portion of a letter-window after an in-build compressed block cut
// (case 3a of line RG item X-bxmem-r), carrying pre-encoded frames, Karlin-completed contexts,
// query/locations, and `XBlockCarry` to the next block without re-encoding or re-enumerating.
pub(super) struct XCompressedWindow {
    queries_range: std::ops::Range<usize>,
    batches: Vec<seq_range::RangedBatch>,
    query_frames: Vec<Vec<QueryFrame>>,
    query: Vec<u8>,
    locations: Vec<(i32, i32)>,
    contexts: Vec<QueryContext>,
    carry: Option<XBlockCarry>,
}

// No NCBI counterpart: cursor over whole query batches plus any active partial window.
// `_pairs` keeps the shared `XPairTable` alive across all blocks of a search so later blocks hit
// `X_PAIR_SHARED` instead of rebuilding the pair table.
#[derive(Default)]
pub(super) struct XCompressedBlockState {
    active: Option<XCompressedWindow>,
    next_batch: usize,
    max_batch_words: usize,
    _pairs: Option<Arc<XPairTable>>,
}

impl XCompressedBlockState {
    pub(super) fn has_more(&self, all_batches: &[seq_range::RangedBatch]) -> bool {
        self.active.is_some() || self.next_batch < all_batches.len()
    }
}

// No NCBI counterpart: one dynamically closed compressed block ready to search.
pub(super) struct XCompressedBlockBuilt {
    pub(super) block_range: std::ops::Range<usize>,
    pub(super) lookup: XAheadLookup,
    pub(super) next_state: XCompressedBlockState,
}

// No NCBI counterpart: the allocator's refusal of a block's build (item X-wasmcell of line RG-X).
/// A refused build of a compressed-table block (`x_finish_compressed_block`): the error (out of
/// memory) and the state that the block's own build starts from again (`state`): the window that
/// Phase 1 made (its query frames, Karlin blocks, locations and batches) and the state's
/// `next_batch`, `max_batch_words` and pair table, without the records carried into the window
/// from the block before it, which that build enumerates again from the window's locations (they
/// hold the carried batch whole, `x_split_window_after_block`). Nothing is kept for it beside a
/// build that the allocator does not refuse: the build's own vectors become the state.
struct XRefusedBuild {
    error: NativeError,
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        expect(
            dead_code,
            reason = "read only by run_compressed_block's build ahead (used only with `parallel` threads)"
        )
    )]
    state: XCompressedBlockState,
}

// No NCBI counterpart: exclusive query-offset end of each batch in `query` (monotonically
// non-decreasing, matching `contexts[batch.searched.end].frame_base` or `query.len()`).
fn x_batch_offset_ends(
    ranged: &[seq_range::RangedBatch],
    contexts: &[QueryContext],
    query_len: usize,
) -> Vec<i32> {
    let mut ends = Vec::with_capacity(ranged.len());
    let mut prev = 0i32;
    for item in ranged {
        let end = if item.searched.is_empty() {
            prev
        } else if item.searched.end < contexts.len() {
            contexts[item.searched.end].frame_base
        } else {
            query_len as i32
        };
        ends.push(end);
        prev = end;
    }
    ends
}

// No NCBI counterpart: splits an active window after `accepted_batches` batches into the closed
// block's `(frames, contexts)` and the rebased remaining `Option<XCompressedWindow>`.
#[allow(clippy::too_many_arguments)]
fn x_split_window_after_block(
    queries_range: std::ops::Range<usize>,
    batches: Vec<seq_range::RangedBatch>,
    mut query_frames: Vec<Vec<QueryFrame>>,
    mut query: Vec<u8>,
    locations: Vec<(i32, i32)>,
    mut contexts: Vec<QueryContext>,
    accepted_batches: usize,
    carry: Option<XBlockCarry>,
) -> (
    std::ops::Range<usize>,
    Vec<Vec<QueryFrame>>,
    Vec<QueryContext>,
    Option<XCompressedWindow>,
) {
    let accepted_queries = batches[accepted_batches - 1].searched.end;
    let block_range = queries_range.start..queries_range.start + accepted_queries;
    if accepted_batches >= batches.len() {
        return (block_range, query_frames, contexts, None);
    }
    let base_offset = contexts[accepted_queries].frame_base;
    let rest_frames = query_frames.split_off(accepted_queries);
    let mut rest_contexts = contexts.split_off(accepted_queries);
    for ctx in &mut rest_contexts {
        ctx.q_idx -= accepted_queries as u32;
        ctx.frame_base -= base_offset;
    }
    let rest_query = query.split_off(base_offset as usize);
    let rest_locations: Vec<(i32, i32)> = locations
        .into_iter()
        .filter(|&(left, _)| left >= base_offset)
        .map(|(left, right)| (left - base_offset, right - base_offset))
        .collect();
    let rest_batches: Vec<seq_range::RangedBatch> = batches[accepted_batches..]
        .iter()
        .map(|batch| seq_range::RangedBatch {
            input: batch.input.start - accepted_queries..batch.input.end - accepted_queries,
            searched: batch.searched.start - accepted_queries
                ..batch.searched.end - accepted_queries,
        })
        .collect();
    let mut rest_carry = carry;
    if let Some(ref mut c) = rest_carry {
        c.rebase(base_offset);
    }
    let next_window = XCompressedWindow {
        queries_range: block_range.end..queries_range.end,
        batches: rest_batches,
        query_frames: rest_frames,
        query: rest_query,
        locations: rest_locations,
        contexts: rest_contexts,
        carry: rest_carry,
    };
    (block_range, query_frames, contexts, Some(next_window))
}

// No NCBI counterpart: packs whole batches from `all_batches[start_batch..]` until the cumulative
// letter count (starting from `initial_letters`) reaches `block_letters` (matching `x_query_blocks`).
fn x_take_letter_window(
    all_batches: &[seq_range::RangedBatch],
    start_batch: usize,
    searched_queries: &[FastaRecord],
    block_letters: usize,
    initial_letters: usize,
) -> Option<(std::ops::Range<usize>, usize)> {
    if start_batch >= all_batches.len() {
        return None;
    }
    let start_q = all_batches[start_batch].searched.start;
    let mut end_q = start_q;
    let mut letters = initial_letters;
    let mut next_batch = start_batch;
    while next_batch < all_batches.len() {
        let item = &all_batches[next_batch];
        end_q = item.searched.end;
        letters += searched_queries[item.searched.clone()]
            .iter()
            .map(|r| r.seq().len())
            .sum::<usize>();
        next_batch += 1;
        if letters >= block_letters {
            break;
        }
    }
    Some((start_q..end_q, next_batch))
}

// No NCBI counterpart: prepared window plus Phase 1 record result (`x_bp_compressed_block_pass1`),
// ready to run Phase 2 (`x_bp_compressed_block_finish`) once `XFlatSpare` is available.
struct XCompressedBlockPass1Ready {
    queries_range: std::ops::Range<usize>,
    batches: Vec<seq_range::RangedBatch>,
    query_frames: Vec<Vec<QueryFrame>>,
    query: Vec<u8>,
    locations: Vec<(i32, i32)>,
    contexts: Vec<QueryContext>,
    next_batch: usize,
    /// The state's `max_batch_words` that Phase 1 started from (`XRefusedBuild`).
    max_batch_words: usize,
    prev_pairs: Option<Arc<XPairTable>>,
    pass1: XCompressedBlockPass1,
}

// No NCBI counterpart: fallback prepared window when `x_bp_compressed_block_pass1` declines (e.g.
// query longer than packed bucket coordinates), finished via `x_bp_build_compressed_block`.
struct XCompressedBlockFallback {
    queries_range: std::ops::Range<usize>,
    batches: Vec<seq_range::RangedBatch>,
    query_frames: Vec<Vec<QueryFrame>>,
    query: Vec<u8>,
    locations: Vec<(i32, i32)>,
    contexts: Vec<QueryContext>,
    next_batch: usize,
    max_batch_words: usize,
    carry: Option<XBlockCarry>,
    prev_pairs: Option<Arc<XPairTable>>,
}

enum XPreparedCompressedBlock {
    Pass1(Box<XCompressedBlockPass1Ready>),
    Fallback(Box<XCompressedBlockFallback>),
}

impl XPreparedCompressedBlock {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn next_hits_len(&self) -> usize {
        match self {
            Self::Pass1(ready) => ready.pass1.total_appends(),
            Self::Fallback(_) => 0,
        }
    }
}

// No NCBI counterpart: appends additional whole batches from `all_batches[old_nb..new_nb]` onto an
// active leftover window (`win`) so a block closed on words never leaves a stunted short window.
// Runs Pass 1 + Karlin tasks on the topped-up window and merges `extra_frames`.
#[allow(clippy::too_many_arguments)]
fn x_prepare_topped_up_window(
    args: &ResolvedBlastpArgs,
    searched_queries: &[FastaRecord],
    ab: &[seq_range::RangedBatch],
    old_nb: usize,
    new_nb: usize,
    extra_range: std::ops::Range<usize>,
    scaled_threshold: i32,
    mut win: XCompressedWindow,
    max_batch_words: usize,
    prev_pairs: Option<Arc<XPairTable>>,
    pool: &SearchPool<'_>,
) -> Option<XPreparedCompressedBlock> {
    let extra_queries = &searched_queries[extra_range.clone()];
    let extra_frames = blastp_query_frames(args, extra_queries);
    let extra_lengths: Vec<usize> = extra_queries.iter().map(|r| r.seq().len()).collect();
    let extra_batches: Vec<seq_range::RangedBatch> = ab[old_nb..new_nb]
        .iter()
        .map(|item| seq_range::RangedBatch {
            input: item.input.start - extra_range.start..item.input.end - extra_range.start,
            searched: item.searched.start - extra_range.start
                ..item.searched.end - extra_range.start,
        })
        .collect();
    let (x_flat, extra_query, mut extra_locs, mut extra_ctxs) = XLookupFlat::lookup_query(
        &extra_frames,
        args.word_size,
        args.scoring.matrix,
        pool,
        XLookupFor::Search,
    );
    super::call_table_segments(
        args,
        &extra_batches,
        &extra_lengths,
        &extra_ctxs,
        &mut extra_locs,
        false,
    )
    .ok()?;
    let q_shift = win.query_frames.len();
    let off_shift = win.query.len() as i32;
    win.query.extend_from_slice(&extra_query);
    for ctx in &mut extra_ctxs {
        ctx.q_idx += q_shift as u32;
        ctx.frame_base += off_shift;
    }
    for (left, right) in &mut extra_locs {
        *left += off_shift;
        *right += off_shift;
    }
    win.locations.extend(extra_locs);
    win.contexts.extend(extra_ctxs);
    win.batches.extend(
        extra_batches
            .into_iter()
            .map(|item| seq_range::RangedBatch {
                input: item.input.start + q_shift..item.input.end + q_shift,
                searched: item.searched.start + q_shift..item.searched.end + q_shift,
            }),
    );
    win.queries_range.end = extra_range.end;
    let batch_ends = x_batch_offset_ends(&win.batches, &win.contexts, win.query.len());
    let carry = win.carry.take();
    let pass1 = x_bp_compressed_block_pass1(
        args.scoring.matrix,
        args.word_size,
        scaled_threshold,
        &win.query,
        &win.locations,
        &batch_ends,
        max_batch_words,
        carry,
        pool,
        x_flat.build_args(0),
    );
    x_flat.finish(&mut win.contexts[q_shift..]);
    win.query_frames.extend(extra_frames);
    match pass1 {
        Some(pass1) => Some(XPreparedCompressedBlock::Pass1(Box::new(
            XCompressedBlockPass1Ready {
                queries_range: win.queries_range,
                batches: win.batches,
                query_frames: win.query_frames,
                query: win.query,
                locations: win.locations,
                contexts: win.contexts,
                next_batch: new_nb,
                max_batch_words,
                prev_pairs,
                pass1,
            },
        ))),
        None => Some(XPreparedCompressedBlock::Fallback(Box::new(
            XCompressedBlockFallback {
                queries_range: win.queries_range,
                batches: win.batches,
                query_frames: win.query_frames,
                query: win.query,
                locations: win.locations,
                contexts: win.contexts,
                next_batch: new_nb,
                max_batch_words,
                carry: None,
                prev_pairs,
            },
        ))),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215 (module header)
/// Phase 1 of building the next compressed-table block from `state`: encodes any new query window,
/// computes Karlin blocks, and runs the 4 B record Pass 1 (closing at an NCBI batch boundary
/// without pre-counting or touching `XFlatSpare`).
#[allow(clippy::too_many_arguments)]
fn x_prepare_compressed_block(
    args: &ResolvedBlastpArgs,
    searched_queries: &[FastaRecord],
    all_batches: &[seq_range::RangedBatch],
    block_letters: usize,
    pool: &SearchPool<'_>,
    mut state: XCompressedBlockState,
) -> Option<XPreparedCompressedBlock> {
    if args.lookup_table_type != BlastpLookupTableType::CompressedAaLookupTable {
        return None;
    }
    let scaled_threshold = crate::core::blast_util::ncbi_int4_from_double(100.0 * args.threshold);
    let prev_pairs = state._pairs.take();
    if let Some(mut win) = state.active.take() {
        let win_letters: usize = searched_queries[win.queries_range.clone()]
            .iter()
            .map(|r| r.seq().len())
            .sum();
        let old_nb = state.next_batch;
        let top_up = if win_letters < block_letters {
            x_take_letter_window(
                all_batches,
                old_nb,
                searched_queries,
                block_letters,
                win_letters,
            )
        } else {
            None
        };
        if let Some((extra_range, new_nb)) = top_up {
            return x_prepare_topped_up_window(
                args,
                searched_queries,
                all_batches,
                old_nb,
                new_nb,
                extra_range,
                scaled_threshold,
                win,
                state.max_batch_words,
                prev_pairs,
                pool,
            );
        }
        let batch_ends = x_batch_offset_ends(&win.batches, &win.contexts, win.query.len());
        let carry = win.carry.take();
        let pass1 = x_bp_compressed_block_pass1(
            args.scoring.matrix,
            args.word_size,
            scaled_threshold,
            &win.query,
            &win.locations,
            &batch_ends,
            state.max_batch_words,
            carry,
            pool,
            XLookupFlat::reuse_args(pool),
        );
        return match pass1 {
            Some(pass1) => Some(XPreparedCompressedBlock::Pass1(Box::new(
                XCompressedBlockPass1Ready {
                    queries_range: win.queries_range,
                    batches: win.batches,
                    query_frames: win.query_frames,
                    query: win.query,
                    locations: win.locations,
                    contexts: win.contexts,
                    next_batch: state.next_batch,
                    max_batch_words: state.max_batch_words,
                    prev_pairs,
                    pass1,
                },
            ))),
            None => Some(XPreparedCompressedBlock::Fallback(Box::new(
                XCompressedBlockFallback {
                    queries_range: win.queries_range,
                    batches: win.batches,
                    query_frames: win.query_frames,
                    query: win.query,
                    locations: win.locations,
                    contexts: win.contexts,
                    next_batch: state.next_batch,
                    max_batch_words: state.max_batch_words,
                    carry: None,
                    prev_pairs,
                },
            ))),
        };
    }

    let first_batch = state.next_batch;
    let (win_range, new_nb) =
        x_take_letter_window(all_batches, first_batch, searched_queries, block_letters, 0)?;
    state.next_batch = new_nb;
    let win_queries = &searched_queries[win_range.clone()];
    let query_frames = blastp_query_frames(args, win_queries);
    let query_lengths: Vec<usize> = win_queries.iter().map(|r| r.seq().len()).collect();
    // The window's batches are the search's (`all_batches`, which count repeated queries as the
    // reader does), from the window's first record on.
    let input_start = all_batches[first_batch].input.start;
    let batches: Vec<seq_range::RangedBatch> = all_batches[first_batch..new_nb]
        .iter()
        .map(|item| seq_range::RangedBatch {
            input: item.input.start - input_start..item.input.end - input_start,
            searched: item.searched.start - win_range.start..item.searched.end - win_range.start,
        })
        .collect();
    let (x_flat, query, mut locations, mut contexts) = XLookupFlat::lookup_query(
        &query_frames,
        args.word_size,
        args.scoring.matrix,
        pool,
        XLookupFor::Search,
    );
    super::call_table_segments(
        args,
        &batches,
        &query_lengths,
        &contexts,
        &mut locations,
        false,
    )
    .ok()?;
    let batch_ends = x_batch_offset_ends(&batches, &contexts, query.len());
    let pass1 = x_bp_compressed_block_pass1(
        args.scoring.matrix,
        args.word_size,
        scaled_threshold,
        &query,
        &locations,
        &batch_ends,
        state.max_batch_words,
        None,
        pool,
        x_flat.build_args(0),
    );
    x_flat.finish(&mut contexts);
    match pass1 {
        Some(pass1) => Some(XPreparedCompressedBlock::Pass1(Box::new(
            XCompressedBlockPass1Ready {
                queries_range: win_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                next_batch: state.next_batch,
                max_batch_words: state.max_batch_words,
                prev_pairs,
                pass1,
            },
        ))),
        None => Some(XPreparedCompressedBlock::Fallback(Box::new(
            XCompressedBlockFallback {
                queries_range: win_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                next_batch: state.next_batch,
                max_batch_words: state.max_batch_words,
                carry: None,
                prev_pairs,
            },
        ))),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215 (module header)
/// Phase 2 of building the next compressed-table block: finishes Pass 2/3 on `XFlatSpare` (now
/// recycled from the preceding block's table after its preliminary scan) and splits any remaining
/// window into `next_state`. `None`: no values (the queries left are one block that builds its own
/// table); `Some(Err)`: the allocator refused the build (out of memory, item X-wasmcell of line
/// RG-X), with the state that the block's own build starts from again (`XRefusedBuild`).
fn x_finish_compressed_block(
    prepared: XPreparedCompressedBlock,
    args: &ResolvedBlastpArgs,
    searched_queries: &[FastaRecord],
    pool: &SearchPool<'_>,
) -> Option<Result<XCompressedBlockBuilt, XRefusedBuild>> {
    let (window, next_batch, max_batch_words, prev_pairs, built) = match prepared {
        XPreparedCompressedBlock::Pass1(ready) => {
            let XCompressedBlockPass1Ready {
                queries_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                next_batch,
                max_batch_words,
                prev_pairs,
                pass1,
            } = *ready;
            let built =
                x_bp_compressed_block_finish(pass1, &query, pool, XLookupFlat::reuse_args(pool))?;
            let window = XCompressedWindow {
                queries_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                carry: None,
            };
            (window, next_batch, max_batch_words, prev_pairs, built)
        }
        XPreparedCompressedBlock::Fallback(fb) => {
            let XCompressedBlockFallback {
                queries_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                next_batch,
                max_batch_words,
                carry,
                prev_pairs,
            } = *fb;
            let scaled_threshold =
                crate::core::blast_util::ncbi_int4_from_double(100.0 * args.threshold);
            let batch_ends = x_batch_offset_ends(&batches, &contexts, query.len());
            let built = x_bp_build_compressed_block(
                args.scoring.matrix,
                args.word_size,
                scaled_threshold,
                &query,
                &locations,
                &batch_ends,
                max_batch_words,
                carry,
                pool,
                XLookupFlat::reuse_args(pool),
            )?;
            let window = XCompressedWindow {
                queries_range,
                batches,
                query_frames,
                query,
                locations,
                contexts,
                carry: None,
            };
            (window, next_batch, max_batch_words, prev_pairs, built)
        }
    };
    let built = match built {
        Ok(built) => built,
        Err(error) => {
            return Some(Err(XRefusedBuild {
                error,
                state: XCompressedBlockState {
                    active: Some(window),
                    next_batch,
                    max_batch_words,
                    _pairs: prev_pairs,
                },
            }));
        }
    };
    let XCompressedWindow {
        queries_range,
        batches,
        query_frames,
        query,
        locations,
        contexts,
        ..
    } = window;
    let table = match built.table {
        XCompressedLookup::Flat(flat) => {
            crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", true);
            BlastpRuntimeLookup::CompressedFlat(flat)
        }
        XCompressedLookup::Reference(reference) => {
            if x_bpclut_on() {
                crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", false);
            }
            BlastpRuntimeLookup::Compressed(reference)
        }
    };
    let (block_range, block_frames, block_contexts, next_active) = x_split_window_after_block(
        queries_range,
        batches,
        query_frames,
        query,
        locations,
        contexts,
        built.accepted_batches,
        built.carry,
    );
    let key = x_key(&searched_queries[block_range.clone()]);
    Some(Ok(XCompressedBlockBuilt {
        block_range,
        lookup: XAheadLookup {
            key,
            query_frames: block_frames,
            table,
            contexts: block_contexts,
        },
        next_state: XCompressedBlockState {
            active: next_active,
            next_batch,
            max_batch_words: built.max_batch_words,
            _pairs: built.pairs.or(prev_pairs),
        },
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215 (module header)
/// Builds the next compressed-table block inline from `state` (`XCompressedBlockState`), closing
/// inside the 4 B record fill with zero pre-count and carrying over any recorded appends past the
/// cut for the following block (`None` as `x_finish_compressed_block`'s; `Some(Err)`: the allocator
/// refused the build, which ends the run out of memory).
#[allow(clippy::too_many_arguments)]
pub(super) fn x_build_next_compressed_block(
    args: &ResolvedBlastpArgs,
    searched_queries: &[FastaRecord],
    all_batches: &[seq_range::RangedBatch],
    block_letters: usize,
    pool: &SearchPool<'_>,
    state: XCompressedBlockState,
) -> Option<Result<XCompressedBlockBuilt, NativeError>> {
    let prepared = x_prepare_compressed_block(
        args,
        searched_queries,
        all_batches,
        block_letters,
        pool,
        state,
    )?;
    x_finish_compressed_block(prepared, args, searched_queries, pool)
        .map(|built| built.map_err(|refused| refused.error))
}

/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the block loop's side of the switch (module header): whether it
/// acts for this block search, and what the build ahead of the next block gave.
pub(super) struct XLookupAhead<'a, 'p> {
    args: &'a ResolvedBlastpArgs,
    pool: &'a SearchPool<'p>,
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        expect(
            dead_code,
            reason = "read only by run_block's build ahead (used only with `parallel` threads)"
        )
    )]
    batch_size: u32,
    acts: bool,
    next: Option<XBuilt<XAheadLookup>>,
    /// The most hits of a table so far (`x_make_room`).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        expect(
            dead_code,
            reason = "read only by run_block's build ahead (used only with `parallel` threads)"
        )
    )]
    largest_hits: Cell<usize>,
}

impl<'a, 'p> XLookupAhead<'a, 'p> {
    // No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
    /// The block loop's state for the block search of `args` on `pool` (the pool with the block
    /// search's subjects, `x_query_blocks::XBlockSubjects`); `batch_size` is the search's query
    /// batch size. It acts where the module header says.
    pub(super) fn new(
        args: &'a ResolvedBlastpArgs,
        pool: &'a SearchPool<'p>,
        batch_size: u32,
    ) -> Self {
        let acts = cfg!(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )) && x_bp_lkp_ahead()
            && match args.lookup_table_type {
                // The flat table's, of any search matrix (item SC2d-2), built ahead by the 4 B
                // record fill only where the block search closes its blocks in their build
                // (`x_cut_in_build`: LOSAT_X_BPCLUT and LOSAT_X_BPFFILL on); with either off each
                // block builds its own table, by the count-and-fill builder at LOSAT_X_BPFFILL=0.
                BlastpLookupTableType::CompressedAaLookupTable => {
                    super::x_cut_in_build(args) && x_bp_lookup_spare(pool).is_some()
                }
                BlastpLookupTableType::AaLookupTable => x_bp_aa_spares(pool).is_some(),
            };
        if x_bp_lkp_ahead() {
            crate::utils::xreach::x_reach!("LOSAT_X_BPLKPAHEAD", acts);
        }
        // EXPERIMENT (LOSAT_X_BPLKREUSE): where exact blastp's tables are not built ahead, each
        // block's build takes the vectors of the block before (`x_bp_aa_block_spare`).
        if x_bp_lkreuse()
            && matches!(args.lookup_table_type, BlastpLookupTableType::AaLookupTable)
            && XAaSpares::x_applies()
        {
            crate::utils::xreach::x_reach!(
                "LOSAT_X_BPLKREUSE",
                x_bp_aa_block_spare(pool).is_some()
            );
        }
        Self {
            args,
            pool,
            batch_size,
            acts,
            next: None,
            largest_hits: Cell::new(0),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276 (module header)
    /// Searches a block with `run` (its `run_resolved_in_pool`), giving it the values built ahead for
    /// it (its search checks that they are its records', `XAheadBlock::take_prebuilt`); with `next`
    /// (the next block's records and its part of the search's input, which the block loop gives
    /// that block's search) and where the switch acts,
    /// the next block's build is spawned in a `rayon::in_place_scope` around the search when the
    /// block's table is ready, and its outcome kept for the next call. A kept panic of the build for
    /// this block is resumed here, before its search (module header). `later_blocks` is the number
    /// of blocks after this one (`XAheadBlock::x_table_taken_later`).
    pub(super) fn run_block<R>(
        &mut self,
        next: Option<(&[FastaRecord], seq_range::QueryInput)>,
        later_blocks: usize,
        run: impl FnOnce(XAheadBlock<'_>) -> anyhow::Result<R>,
    ) -> anyhow::Result<R> {
        let prebuilt = x_take_built(self.next.take());
        if !self.acts {
            return run(XAheadBlock {
                prebuilt,
                counted_prebuilt: true,
                start_next: None,
                after_prelim_flat: None,
                table_taken_later: later_blocks >= 1,
            });
        }
        X_BLOCKS.fetch_add(1, Ordering::Relaxed);
        // Exact blastp: where this block's thread may build its table itself (nothing built ahead
        // for it) and at the last block (after which that thread may search again), the neighbour
        // lists kept for the builds ahead go back to it; at the last block (no build ahead follows)
        // the spare vectors are dropped.
        if prebuilt.is_none() || next.is_none() {
            if let (BlastpLookupTableType::AaLookupTable, Some(spares)) =
                (self.args.lookup_table_type, x_bp_aa_spares(self.pool))
            {
                spares.x_home(next.is_none());
            }
        }
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if let Some((next, next_input)) = next {
            let (args, pool, batch_size, largest_hits) =
                (self.args, self.pool, self.batch_size, &self.largest_hits);
            // The most hits (exact blastp: overflow entries) of the next block's table (`x_room_of`).
            let next_words = crate::algorithm::blastp::x_query_blocks::x_block_appends(pool, next);
            // Only exact blastp's tables are built ahead here: a compressed table is built ahead only
            // where its blocks close in their build (`acts`), whose blocks `run_compressed_block`
            // searches.
            let (result, built) = x_run_with_build_ahead(
                move || x_build_ahead(args, next, &next_input, batch_size, pool),
                |spawn| {
                    // On this thread, when the block's own table is ready: the next table's vectors
                    // are made ready here, then its build is spawned.
                    let start_next = |lookup: &BlastpRuntimeLookup| {
                        if x_make_room(pool, lookup, largest_hits, next_words) {
                            spawn();
                        }
                    };
                    run(XAheadBlock {
                        prebuilt,
                        counted_prebuilt: true,
                        start_next: Some(&start_next),
                        after_prelim_flat: None,
                        table_taken_later: later_blocks >= 2,
                    })
                },
            );
            self.next = built;
            return result;
        }
        let _ = next;
        run(XAheadBlock {
            prebuilt,
            counted_prebuilt: true,
            start_next: None,
            after_prelim_flat: None,
            table_taken_later: later_blocks >= 2,
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
    /// Searches one dynamically closed compressed block (`current`), spawning the next compressed
    /// block's build (`x_build_next_compressed_block`) after `prelim` when `self.acts` and more
    /// queries remain. Returns `(result, next_prebuilt_or_state)` so the block loop advances
    /// seamlessly whether `LOSAT_X_BPLKPAHEAD` is on or off.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn run_compressed_block<R>(
        &mut self,
        current: XCompressedBlockBuilt,
        searched_queries: &[FastaRecord],
        all_batches: &[seq_range::RangedBatch],
        block_letters: usize,
        built_ahead: bool,
        run: impl FnOnce(std::ops::Range<usize>, XAheadBlock<'_>) -> anyhow::Result<R>,
    ) -> (
        anyhow::Result<R>,
        Option<Result<XCompressedBlockBuilt, XCompressedBlockState>>,
    ) {
        let XCompressedBlockBuilt {
            block_range,
            lookup,
            next_state,
        } = current;
        let has_next = next_state.has_more(all_batches);
        if !self.acts {
            let result = run(
                block_range,
                XAheadBlock {
                    prebuilt: Some(lookup),
                    counted_prebuilt: false,
                    start_next: None,
                    after_prelim_flat: None,
                    table_taken_later: has_next,
                },
            );
            return (result, has_next.then_some(Err(next_state)));
        }
        X_BLOCKS.fetch_add(1, Ordering::Relaxed);
        let counted_prebuilt = built_ahead;
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if has_next {
            let (args, pool, largest_hits) = (self.args, self.pool, &self.largest_hits);
            let pending_state: Mutex<Option<XCompressedBlockState>> = Mutex::new(Some(next_state));
            let (result, built) = x_run_with_two_phase_ahead(
                pool,
                largest_hits,
                XPreparedCompressedBlock::next_hits_len,
                || {
                    let st = pending_state
                        .lock()
                        .unwrap_or_else(PoisonError::into_inner)
                        .take()?;
                    x_prepare_compressed_block(
                        args,
                        searched_queries,
                        all_batches,
                        block_letters,
                        pool,
                        st,
                    )
                },
                |prepared| x_finish_compressed_block(prepared, args, searched_queries, pool),
                |start_phase1, start_phase2| {
                    let start_next = |_: &BlastpRuntimeLookup| start_phase1();
                    run(
                        block_range,
                        XAheadBlock {
                            prebuilt: Some(lookup),
                            counted_prebuilt,
                            start_next: Some(&start_next),
                            after_prelim_flat: Some(start_phase2),
                            table_taken_later: true,
                        },
                    )
                },
            );
            if result.is_err() {
                return (result, None);
            }
            match x_take_built(built) {
                Some(Ok(next_built)) => return (result, Some(Ok(next_built))),
                // The allocator refused the build ahead of the next block, which ran beside this
                // block's search and its table: as item SC2d's rule for a refused build ahead, the
                // next block builds its table itself once this block is done and its table is
                // given back (the block loop, `x_build_next_compressed_block`), from the state that
                // the refused build gave back (`XRefusedBuild`); only the refusal of that build
                // ends the run out of memory. Counted as a build ahead that gave none
                // (`X_DROPPED`), as `x_take_built` counts one.
                Some(Err(refused)) => {
                    X_DROPPED.fetch_add(1, Ordering::Relaxed);
                    return (result, Some(Err(refused.state)));
                }
                None => {}
            }
            let fallback = pending_state
                .into_inner()
                .unwrap_or_else(PoisonError::into_inner);
            return (result, fallback.map(Err));
        }
        let _ = (searched_queries, all_batches, block_letters);
        let result = run(
            block_range,
            XAheadBlock {
                prebuilt: Some(lookup),
                counted_prebuilt,
                start_next: None,
                after_prelim_flat: None,
                table_taken_later: false,
            },
        );
        (result, has_next.then_some(Err(next_state)))
    }

    // No NCBI counterpart: runs every block of a pre-planned static block list through `run_block`.
    /// Where the build ahead acts, the next block's records and its part of the search's input
    /// (`input_of`, the block loop's) go to `run_block`.
    pub(super) fn run_static_blocks(
        &mut self,
        blocks: &[std::ops::Range<usize>],
        searched_queries: &[FastaRecord],
        input_of: impl Fn(&std::ops::Range<usize>) -> seq_range::QueryInput,
        mut run_one_block: impl FnMut(
            usize,
            std::ops::Range<usize>,
            bool,
            XAheadBlock<'_>,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        for (index, block) in blocks.iter().enumerate() {
            let x_next = self
                .acts
                .then(|| blocks.get(index + 1))
                .flatten()
                .map(|next| (&searched_queries[next.clone()], input_of(next)));
            let x_later_blocks = blocks.len() - index - 1;
            let is_last = index + 1 == blocks.len();
            self.run_block(x_next, x_later_blocks, |x_block| {
                run_one_block(index, block.clone(), is_last, x_block)
            })?;
        }
        Ok(())
    }

    // No NCBI counterpart: runs every dynamically closed compressed-table block across
    // `all_batches`, overlapping the next block's 4 B record-fill build with each block's
    // post-preliminary stage.
    pub(super) fn run_compressed_blocks(
        &mut self,
        initial: Option<XCompressedBlockBuilt>,
        searched_queries: &[FastaRecord],
        all_batches: &[seq_range::RangedBatch],
        block_letters: usize,
        mut run_one_block: impl FnMut(
            usize,
            std::ops::Range<usize>,
            bool,
            XAheadBlock<'_>,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let mut next_step = Some(match initial {
            Some(first) => Ok(first),
            None => Err(XCompressedBlockState::default()),
        });
        let mut index = 0usize;
        // The first query of the blocks not searched yet.
        let mut searched_to = 0usize;
        while searched_to < searched_queries.len() {
            // Whether the block's table was built ahead (`[X_STATS] BPLKPAHEAD`): not the first
            // block's (the block search's probe) and not one built here.
            let (built, built_ahead) = match next_step.take() {
                Some(Ok(built)) => (Some(Ok(built)), index != 0),
                Some(Err(state)) => (
                    x_build_next_compressed_block(
                        self.args,
                        searched_queries,
                        all_batches,
                        block_letters,
                        self.pool,
                        state,
                    ),
                    false,
                ),
                None => (None, false),
            };
            let current = match built {
                Some(Ok(current)) => current,
                // The allocator refused the block's own build (also the one after a refused build
                // ahead, `run_compressed_block`): the run ends here out of memory.
                Some(Err(error)) => return Err(error.into()),
                None => {
                    // A build that gave no values: the queries left are one block whose own search
                    // builds its table, so that every query is searched and an error is raised by
                    // the same call at the same point as without the build.
                    let rest = searched_to..searched_queries.len();
                    return run_one_block(index, rest, true, XAheadBlock::none());
                }
            };
            debug_assert_eq!(current.block_range.start, searched_to);
            searched_to = current.block_range.end;
            let is_last = searched_to == searched_queries.len();
            let (res, after) = self.run_compressed_block(
                current,
                searched_queries,
                all_batches,
                block_letters,
                built_ahead,
                |block, x_block| run_one_block(index, block, is_last, x_block),
            );
            res?;
            next_step = after;
            index += 1;
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "x_lookup_ahead_tests.rs"]
mod tests;
