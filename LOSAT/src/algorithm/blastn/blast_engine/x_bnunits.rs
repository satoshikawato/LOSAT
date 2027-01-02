//! No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): the walk of a blastn subject
//! chunk's scan ranges in segments, with a hook (`ScanHook`) that may stop the walk before any
//! segment and that says where a later walk starts (`ScanPoint`). The reference scans
//! (`scan_subject_kmers_with_ranges`, `scan_subject_disc_words_with_ranges`) and the kernels of one
//! chunk that call them (`two_stage_scan::scan_two_stage_lookup`, `na_scan::scan_na_lookup`) take
//! the hook as a generic parameter: `()`, the hook that never splits, whose walk is the
//! reference's (`x_scan_segments`), or, for a chunk whose stage found no idle thread at its start,
//! `Split` (`two_stage_scan::scan_two_stage_with`, `na_scan::scan_na_with`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684 (the loop of
//! `BlastNaWordFinder`): when the offset array is full, the scanner returns with the next offset
//! to scan in `scan_range[1]`, any point of the range's grid, and the loop extends the batch and
//! calls the scanner again from there. A segment's start is such a point.
//!
//! Exactness. A walk that does not stop calls the range's kernel once per segment, with the
//! segment's first and last grid points and the range's `s_range`; the kernels already start at
//! any grid point (the strips of PAIRPAR do), so the words are the same, in the same order, passed
//! to the same closures, and the pipelines and the pending batch of offset pairs carry over from
//! one segment to the next as from one word to the next. A walk that stops does so before a
//! segment: the words before it went to the closures as in the reference, the kernel's existing
//! tail drains the pipelines and extends the last batch, and a batch's boundary does not change
//! the steps of a pair (`pair_extend::extend_offset_pairs`), so the state is the reference's after
//! the words before the stop. A walk from that point (`ScanHook::from`) visits the rest: the ranges
//! before it are skipped, its range starts at the point, the later ranges whole.
//!
//! Stage entries from a point. The seed stages of the strips (`x_pair_seed::run`, `na::run`,
//! `disc::run` and `disc::run_array`) take the point in their inputs (`Inputs::from`,
//! `NaInputs::from`; `ScanPoint::START` for a whole chunk, else where `Split` stopped its scan):
//! `plan_strips` cuts only the walk from
//! the point (`ScanPoint::clip` again, ranges by ordinal), with the strips on the grid of their
//! ranges, and the stages fold those strips on the table and after the hits the reference prefix
//! left (the partitioned folds copy the table and append after the hits there). A discontiguous
//! table's chunk without an idle thread does not take the reference scan but its stage on one thread
//! (LOSAT_X_BNDCONE, `x_pair_seed::run_ranges_alone`), whose walk has the same hook, and goes on
//! inside `disc::run` from where that stops, on the table or the array it left, or on the maps of
//! LOSAT_X_DCLATEST, whose live entries the partitions' maps take over (`x_dc_latest.rs` (viii)). So
//! the reference walk stopped at a point, then a stage from it, leaves the table and hits of the
//! stage from `START`, which is the reference's (the strips' exactness). (On a one-hit table searched
//! without the one-thread history: the hits and what the chunk hands over, `diag_spec.rs`.)
//!
//! The switch (`on`, a strict-set switch). On a pool of two threads or more every chunk asks for
//! its stage (`prelim_subject::x_stage_wanted`, a discontiguous table's in `disc::run`), one in a stage's scope for helpers, claimants of
//! its subject and idle threads (`XHelpers::top_up`; a scan of one strip for none), and its
//! subjects and chunks stay tasks of the pool (not in a search on one table,
//! `ScanBatch::one_table`). With `=0`, and at one thread with either setting,
//! the stages take only a chunk that one subject's owner searches by itself, with every other
//! thread of the pool and no split, in LOSAT_X_BNFEWSUBJ's shapes
//! (`x_few_subj.rs`): the scans and stages before the switch (any other dc-megablast chunk its
//! stage on one thread, LOSAT_X_BNDCONE). The switch's own side is a chunk in
//! the scope of a strips or partitioned stage on a pool, where `count_chunk` counts where its
//! stage ran (`[X_STATS] BNUNITS`): from its start, or after a scan on the chunk's thread alone
//! whose stage asked for idle threads (`XHelpers::wanted`); its reference side a dc-megablast chunk in the scope of
//! PAIRPARDISC / PAIRPARDISCARR without a pool (LOSAT_X_BNDCONE's one-thread stage, `disc::run`
//! and `disc::run_array`).
//!
//! The ordered claim of a subject's chunks (stage D1). With the switch on a pool, a subject whose
//! chunks go to the pool (`prelim_subject::collect_subject_prelim`, a batch of more than one job)
//! hands them, from that batch to its last chunk, to the claims of `x_claim_chunks`: its own
//! thread and claimant jobs of the pool claim the jobs in chunk order, and the thread that stores
//! the list the merge waits for merges the lists in chunk order (`XChunkClaims::store`) by the
//! batches' statements, so the subject's list is the batches' (NCBI's one-thread loop merges the
//! chunks' lists in that order; a worker's subject on a one-hit diagonal hash keeps them apart, in
//! that order, for its hand-over, `diag_spec.rs`). A list leaves at its merge, or where it is kept
//! apart; `live_max=` of the line above counts the lists between their claim and that. The batch's registry (`XUnits`, attached to its pool) makes the
//! threads of a pass over the subjects (`x_bnstream`) run a pending job of the pool (such a
//! claimant, or another job queued with it) before a new subject while one is spawned and not yet
//! started (`XUnits::claims_open`). Each claiming thread, the subject's own too, joins its own
//! subject before it claims (stage D2c, `XChunkClaims::next_claim`): it offers itself to the oldest
//! claimed chunk whose seed scan can still take a thread (`utils::threading::XOffers`: from the
//! chunk's claim until its stage's seats are taken, its last strip is handed out or its scan
//! ends), and the chunk's stage, at its start, at a split or between two of its units, starts a
//! participant job for it; with no such chunk it claims the next one at once. One thread chooses at
//! a time and a claimed chunk is open at once, so that threads that leave a scan together join
//! the next chunk instead of claiming one each, and few lists are alive at once. No other
//! subject's chunk holds a claim up, and the thread stays counted busy while it chooses: a thread is
//! idle (`XIdle`), and may help any chunk's stage, only when it has nothing to claim. While the
//! pass over the subjects has a subject to claim (`XUnits::pass_source`) no chunk is shared: no
//! thread counts as idle (`XIdle::claimable`) and a claimant claims the next chunk without a look at
//! the open ones, because a chunk in strips takes about 1.5 times the reference scan's work and
//! every thread has whole work left (a database of genomes of 5 to 10 Mb was 3 % slower). The subject's
//! first claim does not offer, nor do those of a subject whose search was stolen in another's
//! wait. With `=0`, and at one thread, the batches run as before.
//!
//! Look-ahead on a board (stages D2a and D2d). With the switch on a pool, the look-ahead helpers
//! of a chunk's ordered loops (the preliminary gapped loop, `prelim_hsp_list`, and the traceback
//! loop, `traceback_list`) run on the batch's look-ahead board (`XUnits::board`, `x_ahead_loop`,
//! `utils::xahead_board`, the board of BLASTX's composition redo): each loop registers its
//! look-ahead there while it runs. Look-ahead is for threads that have nothing to claim: a chunk
//! and a subject are shared without loss, a value made ahead may be dropped. So a loop's owner,
//! when it opens new indexes, spawns a helper job only for a thread idle in the batch's count (one
//! token each, `XIdle::try_take`), and none while a source has an item to claim (`XUnits::to_claim`,
//! the count of the sources, `XSource`: a subject whose chunks are not all claimed,
//! `x_claim_chunks`, and the pass's window, off while it has been found full for a while and once
//! its last item is claimed, `x_bnstream`). A
//! helper stays on one loop, counted helping, and evaluates the indexes it claims there, waiting
//! while none is open, until the loop ends or
//! until a source has an item (then its job ends: the thread is back in the pass's loop, the claims'
//! loop or the pool that ran the job, which looks for work before it sleeps, so no wakeup is lost;
//! a source read a moment late costs time only). The owner never waits for a helper to start (an
//! index nobody took it evaluates itself), and while a helper produces the index it needs it
//! evaluates later ones of its own loop. A helper makes its scratch when it enters a loop and frees
//! it when it leaves, as without the board, so the scratches alive are those of the threads that
//! help at that moment (`ahead_scratch_max=` of the line above: the most of them at once). With
//! `=0`, and at one thread, the helpers are as before (`utils::xahead::with_blocking_helpers`). The
//! values evaluated ahead are the same function of the index, and the owner takes them in the
//! loop's order.

use super::x_pair_seed::ScanLeft;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::utils::threading::{XOffers, XOffersHeld};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use std::{
    collections::VecDeque,
    sync::{
        atomic::{fence, AtomicBool, AtomicIsize, AtomicUsize},
        Arc, Mutex, PoisonError,
    },
};

// No NCBI counterpart: reads the LOSAT_X_BNUNITS switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BNUNITS): a strict-set switch, on unless it is `0`. With `=0` the batch has
/// no idle count (`PrelimBatch::x_idle`), so the stages take only a chunk that one subject's owner
/// searches by itself, and LOSAT_X_BNFEWSUBJ (`x_few_subj::on`) gives a search its shapes.
pub(super) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNUNITS"))
}

/// Where the seed stage of a chunk in the scope of a strips or partitioned stage on a pool ran
/// (`count_chunk`; the `[X_STATS] BNUNITS` line, `print_summary`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ChunkStage {
    /// From the chunk's start (`ScanPoint::START`): idle threads were there.
    Start,
    /// From the point where the scan on the chunk's thread alone stopped (`Split`).
    Split,
    /// On the chunk's thread alone to its end, no thread came: the reference scan, or for a
    /// discontiguous table the stage on one thread (LOSAT_X_BNDCONE).
    Alone,
}

/// The chunks counted by `count_chunk`, by `ChunkStage` (with LOSAT_X_STATS).
static CHUNK_STAGES: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];

/// Records the switch's own side and counts, once per chunk, where the stage of a chunk of subject
/// `s_id` in the scope of a strips or partitioned stage on a pool ran (`x_count_stage` in
/// `prelim_subject.rs`: the chunk took its stage at the start, or the scan on its thread alone, the
/// reference scan or a discontiguous table's stage, ran with helpers that asked for idle threads,
/// `XHelpers::wanted`): with LOSAT_X_STATS
/// (`crate::utils::xstats::on`), and in the tests' record of the subject when a test follows it
/// (`TestRecord::stages`).
pub(super) fn count_chunk(s_id: &str, stage: ChunkStage) {
    crate::utils::xreach::x_reach!("LOSAT_X_BNUNITS", true);
    if crate::utils::xstats::on() {
        CHUNK_STAGES[stage as usize].fetch_add(1, Ordering::Relaxed);
    }
    #[cfg(test)]
    if let Some((_, record)) = test_splits()
        .iter_mut()
        .find(|(id, _)| s_id.contains(id.as_str()))
    {
        record.stages.push(stage);
    }
    #[cfg(not(test))]
    let _ = s_id;
}

/// The `[X_STATS] BNUNITS` line (printed by `main` at exit) with LOSAT_X_STATS, when a chunk was
/// counted, a subject's chunks were claimed in order or a look-ahead board made a scratch: the
/// chunks in the scope of a strips or partitioned stage on a pool (`count_chunk`), those whose stage
/// ran with helpers from their start (`at_start`), from a later point (`splits`) or not at all
/// (`none`: the chunk's thread scanned it alone, `ChunkStage::Alone`), the most
/// chunk hit lists alive at once across one query batch's subjects, the largest over the run
/// (`live_max`, `XUnits`), and the most look-ahead scratches of one query batch's board alive at
/// once, the largest over the run (`ahead_scratch_max`, `XBoardScratch`: fewer than the batch's
/// threads, since a loop's owner is one and makes none);
/// then, over the run, the participants that joined a stage after its start (`joined`,
/// `XHelpers::late`) and the offers of claimants that a stage took up (`offers`, `XOffers`).
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub(super) fn print_summary() {
    if crate::utils::xstats::on() {
        let [at_start, splits, none] = CHUNK_STAGES
            .each_ref()
            .map(|count| count.load(Ordering::Relaxed));
        let live_max = LIVE_MAX.load(Ordering::Relaxed);
        let ahead_scratch_max = AHEAD_SCRATCH_MAX.load(Ordering::Relaxed);
        let joined = crate::utils::threading::X_JOINED.load(Ordering::Relaxed);
        let offers = crate::utils::threading::X_OFFERS_TAKEN.load(Ordering::Relaxed);
        let chunks = at_start + splits + none;
        if chunks + live_max + ahead_scratch_max > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BNUNITS chunks={chunks} at_start={at_start} splits={splits} none={none} \
                 live_max={live_max} ahead_scratch_max={ahead_scratch_max} joined={joined} offers={offers}"
            );
        }
    }
}

/// A point of a chunk's walk: the ordinal of a scan range (the count of the ranges that
/// `scan_subject_kmers_with_offsets` hands to its closure before it, the count `plan_strips`'
/// `ranges` closure keeps too) and the first grid point of that range not scanned. `START` is the
/// walk from its first range's start.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct ScanPoint {
    pub(super) range: usize,
    pub(super) s: usize,
}

impl ScanPoint {
    pub(super) const START: ScanPoint = ScanPoint { range: 0, s: 0 };

    /// Where a walk from this point starts in the range of ordinal `ordinal`, whose grid starts at
    /// `start` and whose last word starts at or before `end`: `None` for a range before the point
    /// (and for the point's range when the point is past its end), the point itself in its range
    /// (or the range's start, if the point is before it), and `start` in a later range. The one
    /// owner of what a walk "from" a point scans.
    #[inline(always)]
    pub(super) fn clip(self, ordinal: usize, start: usize, end: usize) -> Option<usize> {
        if ordinal < self.range {
            None
        } else if ordinal == self.range {
            let first = self.s.max(start);
            (first <= end).then_some(first)
        } else {
            Some(start)
        }
    }
}

/// The hook of a chunk's walk. `SPLITS` false (`()`): the walk is the reference's, one call of the
/// range's kernel per range, and nothing below is asked. Otherwise each range (from `from()`) is
/// walked in segments of `seg()` grid points, and `split(left)` is asked before every segment, the
/// first one included, with what the walk has left from there (`ScanLeft`); `true` stops the walk
/// before that segment, and `out` turns where it stopped (`None`: it walked to the end) into what
/// the kernel returns, of which `stopped` tells whether it stopped.
pub(super) trait ScanHook {
    const SPLITS: bool;
    type Out;
    fn seg(&self) -> usize;
    fn from(&self) -> ScanPoint;
    fn split(&mut self, left: ScanLeft) -> bool;
    fn out(stop: Option<ScanPoint>) -> Self::Out;
    fn stopped(out: &Self::Out) -> bool;
}

/// The hook of every caller: the reference walk, no segments, nothing returned.
impl ScanHook for () {
    const SPLITS: bool = false;
    type Out = ();
    #[inline(always)]
    fn seg(&self) -> usize {
        usize::MAX
    }
    #[inline(always)]
    fn from(&self) -> ScanPoint {
        ScanPoint::START
    }
    #[inline(always)]
    fn split(&mut self, _left: ScanLeft) -> bool {
        false
    }
    #[inline(always)]
    fn out(_stop: Option<ScanPoint>) -> Self::Out {}
    #[inline(always)]
    fn stopped(_out: &Self::Out) -> bool {
        false
    }
}

/// The walk of a chunk's scan ranges (from the scan range `scan_range`, `first_scan_range`'s) with
/// `hook`, calling `scan_fn(seg_start, seg_end, range_end)` for each part scanned: its first and
/// last grid points and the range's end (`s_range` is the range's, not the segment's). Without
/// `H::SPLITS` it is `scan_subject_kmers_with_offsets` with each range whole (`seg_end` =
/// `range_end`) and returns `None`. With it, the ranges before `hook.from()` are skipped, the
/// point's range starts at the point (`ScanPoint::clip`), and each range is cut, from where it
/// starts, into segments of `hook.seg()` grid points as `plan_strips` cuts its strips (the last
/// segment ends at the range's end). `hook.split()` is asked before each segment; on `true` the walk
/// returns the point of that segment's start and scans nothing more. A segment starts a whole
/// number of segments after where its range's walk started, so a walk from a stop point cuts the
/// rest of that range where the walk that stopped would have cut it.
#[inline(always)]
pub(super) fn x_scan_segments<H: ScanHook, G: FnMut(usize, usize, usize)>(
    seq_ranges: &[(i32, i32)],
    word_length: usize,
    lut_word_length: usize,
    scan_range: [i32; 3],
    scan_step: usize,
    hook: &mut H,
    mut scan_fn: G,
) -> Option<ScanPoint> {
    if !H::SPLITS {
        super::scan_subject_kmers_with_offsets(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            |start, end| scan_fn(start, end, end),
        );
        return None;
    }
    let seg = hook.seg().max(1);
    let from = hook.from();
    let step = scan_step.max(1);
    let mut ordinal = 0usize;
    let mut stop = None;
    let mut left = ScanLeft::walk(
        seq_ranges,
        word_length,
        lut_word_length,
        scan_range,
        step,
        from,
    );
    super::scan_subject_kmers_with_offsets(
        seq_ranges,
        word_length,
        lut_word_length,
        scan_range,
        |start, end| {
            let range = ordinal;
            ordinal += 1;
            if stop.is_some() {
                return;
            }
            let Some(first) = from.clip(range, start, end) else {
                return;
            };
            debug_assert_eq!((first - start) % step, 0, "a point off the range's grid");
            let n = if first > end {
                0
            } else {
                (end - first) / step + 1
            };
            let mut j = 0usize;
            while j < n {
                let seg_start = first + j * step;
                if hook.split(left) {
                    stop = Some(ScanPoint {
                        range,
                        s: seg_start,
                    });
                    return;
                }
                let next = j.saturating_add(seg);
                let seg_end = if next >= n {
                    end
                } else {
                    first + (next - 1) * step
                };
                scan_fn(seg_start, seg_end, end);
                left.points -= seg.min(n - j);
                j = next;
            }
            left.ranges -= 1;
        },
    );
    stop
}

/// The segment of `Split`'s walk: 16,384 grid points, so a chunk of 5 M letters asks about 300
/// times at scan step 1 (dc-megablast, the na tables; megablast's step 18 at word 28: about 17)
/// with one load of its offers and one of the idle count each while no thread is there, and one
/// that comes waits at most one segment for its part of the chunk.
pub(super) const SPLIT_SEG: usize = 1 << 14;

/// The hook of the scan of a chunk on its thread alone (the reference scan, or a discontiguous
/// table's stage) whose stage found no idle thread at its start (`XHelpers::wanted`): before each segment of `SPLIT_SEG` grid points it asks the stage's
/// helpers for one more (`XHelpers::split`: a claimant of the chunk's subject or an idle thread),
/// unless one strip is left, which has nothing to share; with one, the scan stops there and the
/// stage takes the rest of the chunk from that point (`Inputs::from`, `NaInputs::from`) with it
/// and any other there then. A chunk of one of several sequences of a block (`XItemOfMany`) that no
/// claimant took takes idle threads only once a segment is behind it (`XHelpers::waits`).
/// From the last segment on the chunk's offers are closed. The tests choose the segment and the
/// stop (`TestSplit`).
pub(super) struct Split<'h, 'a> {
    helpers: &'h crate::utils::threading::XHelpers<'a>,
    /// the grid points left at the first check
    at_first: Option<usize>,
    #[cfg(test)]
    test: Option<TestSplit>,
}

impl<'h, 'a> Split<'h, 'a> {
    /// The hook of a chunk of subject `s_id` whose stage holds `helpers` (with the tests' split
    /// of that subject, `test_split`).
    pub(super) fn new(helpers: &'h crate::utils::threading::XHelpers<'a>, s_id: &str) -> Self {
        #[cfg(not(test))]
        let _ = s_id;
        Split {
            helpers,
            at_first: None,
            #[cfg(test)]
            test: test_split(s_id),
        }
    }
}

impl ScanHook for Split<'_, '_> {
    const SPLITS: bool = true;
    type Out = Option<ScanPoint>;
    fn seg(&self) -> usize {
        #[cfg(test)]
        if let Some(test) = &self.test {
            return test.seg;
        }
        SPLIT_SEG
    }
    fn from(&self) -> ScanPoint {
        ScanPoint::START
    }
    fn split(&mut self, left: ScanLeft) -> bool {
        #[cfg(test)]
        if let Some(test) = &mut self.test {
            let hit = test.checks == test.at;
            test.checks += 1;
            if hit {
                self.helpers.force();
            }
            return hit;
        }
        // (a chunk that waits, `XHelpers::waits`, takes idle threads once a segment is behind it)
        if *self.at_first.get_or_insert(left.points) - left.points >= self.seg() {
            self.helpers.wait_over();
        }
        if left.strips() > 1 && self.helpers.split() {
            return true;
        }
        if left.ranges <= 1 && left.points <= self.seg() {
            self.helpers.close();
        }
        false
    }
    fn out(stop: Option<ScanPoint>) -> Self::Out {
        stop
    }
    fn stopped(out: &Self::Out) -> bool {
        out.is_some()
    }
}

/// The tests' split of the chunks of one subject (by its id, `test_splits`): the stage takes no
/// token at the chunk's start (`XHelpers::held`), the scan on the chunk's thread walks segments of `seg` grid
/// points and stops at the check numbered `at` (from 0; `usize::MAX`: never) with a token taken
/// without the idle test. `checks` counts the checks of the chunk being scanned.
#[cfg(test)]
#[derive(Clone, Copy, Debug)]
pub(super) struct TestSplit {
    pub(super) seg: usize,
    pub(super) at: usize,
    pub(super) checks: usize,
}

/// What the tests' splits record of one subject: its split, the stops made, and for each chunk in
/// the chunks' order the kernel that scanned it (`"two_stage"`, `"na"`) and its initial hits after
/// its scan (context, seed offsets, keys, ordinal); and for each chunk in the scope of a stage on a
/// pool where its stage ran (`count_chunk`).
#[cfg(test)]
#[derive(Default)]
pub(super) struct TestRecord {
    pub(super) split: Option<TestSplit>,
    pub(super) stops: usize,
    pub(super) kinds: Vec<&'static str>,
    pub(super) hits: Vec<Vec<(u32, u32, u32, u64, u64, u32)>>,
    pub(super) stages: Vec<ChunkStage>,
}

/// The tests' splits by a part of the subject's id (`s_id` contains it).
#[cfg(test)]
pub(super) static TEST_SPLITS: std::sync::Mutex<Vec<(String, TestRecord)>> =
    std::sync::Mutex::new(Vec::new());

#[cfg(test)]
fn test_splits() -> std::sync::MutexGuard<'static, Vec<(String, TestRecord)>> {
    TEST_SPLITS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// The tests' split of subject `s_id`, if a test set one (`TEST_SPLITS`).
#[cfg(test)]
pub(super) fn test_split(s_id: &str) -> Option<TestSplit> {
    test_splits()
        .iter()
        .find(|(id, _)| s_id.contains(id.as_str()))
        .and_then(|(_, record)| record.split)
}

/// Records a chunk of subject `s_id` that a test follows: the kernel that scanned it, whether its
/// scan stopped and its initial hits after the chunk's scan.
#[cfg(test)]
pub(super) fn test_record(s_id: &str, kind: &'static str, stop: bool, hits: &[super::UngappedHit]) {
    if let Some((_, record)) = test_splits()
        .iter_mut()
        .find(|(id, _)| s_id.contains(id.as_str()))
    {
        record.stops += usize::from(stop);
        record.kinds.push(kind);
        record.hits.push(
            hits.iter()
                .map(|h| {
                    (
                        h.context_idx,
                        h.seed_q_off,
                        h.seed_s_off,
                        h.k1,
                        h.k2,
                        h.ordinal,
                    )
                })
                .collect(),
        );
    }
}

/// The tests' hook: segments of `seg` grid points from `from`, stopping at the check numbered `at`
/// (from 0; `usize::MAX`: never). `checks` counts the checks asked.
#[cfg(test)]
pub(super) struct SplitAt {
    pub(super) seg: usize,
    pub(super) at: usize,
    pub(super) from: ScanPoint,
    pub(super) checks: usize,
}

#[cfg(test)]
impl ScanHook for SplitAt {
    const SPLITS: bool = true;
    type Out = Option<ScanPoint>;
    fn seg(&self) -> usize {
        self.seg
    }
    fn from(&self) -> ScanPoint {
        self.from
    }
    fn split(&mut self, _left: ScanLeft) -> bool {
        let hit = self.checks == self.at;
        self.checks += 1;
        hit
    }
    fn out(stop: Option<ScanPoint>) -> Self::Out {
        stop
    }
    fn stopped(out: &Self::Out) -> bool {
        out.is_some()
    }
}

// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS, stage D1): the batch's
// registry and the ordered claim of a subject's chunks. NCBI's threads take whole subjects; these
// only say which thread searches a chunk and when its list is merged, which is in chunk order, as
// NCBI's one-thread loop merges them.
/// The registry of one query batch's search (`PrelimBatch::x_units`), made for a search on a pool
/// of two threads or more, none with `=0` (`on`). It holds the batch's idle count (`XIdle`,
/// `PrelimBatch::x_idle`: one count), is attached to the batch's pool
/// (`SearchPool::x_with_ext`) so that the passes over the subjects find it, and counts the chunk
/// hit lists alive at once (`live_max=` of `print_summary`'s line). A subject whose chunks go to
/// the pool (`x_claim_chunks`) counts its claimant jobs from their spawn to their start (`open`)
/// and wakes the threads that wait in a pass (`wake`); while one is open, a thread of a pass takes
/// a pending job of the pool before a new subject (`claims_open`,
/// `x_bnstream::Window::participant`), and with none, a new subject first, as before.
pub(super) struct XUnits {
    /// (shared with the look-ahead helper jobs, which may start after the batch has ended)
    idle: std::sync::Arc<crate::utils::threading::XIdle>,
    /// the free scratches of the batch's partitioned stages (`x_pair_seed::FoldScratch::take`),
    /// freed when its preliminary pass is over (`SubjectPasses::traceback_pass`)
    pub(super) folds: super::x_pair_seed::PartPool,
    /// the chunk hit lists alive: from the claim of a chunk to its list's merge (or drop)
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    live: AtomicUsize,
    /// the claimant jobs of `x_claim_chunks` spawned and not yet started
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    open: AtomicUsize,
    /// a pass over the subjects runs (`enter_pass`)
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    in_pass: AtomicBool,
    /// the sources that have an item to claim now (`XSource`, stage D2d); below 0 for a moment
    /// where two threads change one source at once
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    sources: AtomicIsize,
    /// the look-ahead board of the batch's loops (stages D2a and D2d, `x_ahead_loop`)
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    board: std::sync::Arc<crate::utils::xahead_board::XAheadBoard<()>>,
    /// the scratches of the board's helpers alive now (`XBoardScratch`)
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    ahead_live: AtomicUsize,
}

impl XUnits {
    /// The registry of a pool of `threads` threads.
    pub(super) fn new(threads: usize) -> Self {
        XUnits {
            idle: std::sync::Arc::new(crate::utils::threading::XIdle::new(threads)),
            folds: super::x_pair_seed::PartPool::default(),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            live: AtomicUsize::new(0),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            open: AtomicUsize::new(0),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            in_pass: AtomicBool::new(false),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            sources: AtomicIsize::new(0),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            board: std::sync::Arc::new(crate::utils::xahead_board::XAheadBoard::new()),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            ahead_live: AtomicUsize::new(0),
        }
    }

    /// The batch's idle count.
    pub(super) fn idle(&self) -> &crate::utils::threading::XIdle {
        &self.idle
    }

    /// A registry event: wakes the threads waiting in a pass (`x_flow_wake`, which a thread of a
    /// pass waits for in place of the window's sleep while the batch has a registry,
    /// `x_bnstream::Window::participant`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn wake(&self) {
        crate::utils::threading::x_flow_wake();
    }

    /// The registry's wakeup generation (`wake`), which a pass's thread reads before it looks for
    /// work (`x_bnstream::Window::participant`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn seq(&self) -> u64 {
        crate::utils::threading::x_flow_seq()
    }

    /// Whether a claimant job of `x_claim_chunks` was spawned and has not yet started: only then
    /// does a thread of a pass run a pending job of the pool before it claims a new subject
    /// (`x_bnstream::Window::participant`; the job its steal finds: the claimant, or another job
    /// queued with it, a look-ahead helper included). With none open it runs a pending job only
    /// where it finds no subject to claim.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn claims_open(&self) -> bool {
        self.open.load(Ordering::SeqCst) > 0
    }

    /// A pass over the subjects while the guard lives (`x_bnstream::drive`; one at a time per
    /// pool): each of its threads holds a busy guard of its own around the subjects it searches.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn enter_pass(&self) -> InPass<'_> {
        self.in_pass.store(true, Ordering::SeqCst);
        InPass(self)
    }

    /// Whether this thread is in more than its subject's own search: its busy guards are the
    /// subject's (`SubjectPasses::search_subject`) and, in a pass, the pass's; one more is the
    /// search, stage or job below which this subject was started (stolen in a wait there).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn nested_here(&self) -> bool {
        self.idle.depth_here() > 1 + u32::from(self.in_pass.load(Ordering::SeqCst))
    }

    /// Waits for a `wake` after `seen`, or until `woken` (the pass moved), at most 1 ms
    /// (`x_flow_wait`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn wait(&self, seen: u64, woken: impl FnMut() -> bool) {
        crate::utils::threading::x_flow_wait(seen, woken);
    }

    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    /// Runs one piece of another chunk's work on this thread, if there is one (`true`): a pending
    /// job of the pool (a helper job of a stage or of a loop; a loop's owner spawns one for this
    /// thread while it is idle, `x_ahead_loop`).
    fn help(&self) -> bool {
        super::x_bnstream::run_pending_job()
    }

    /// A source of items to claim that has one now (stage D2d).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn source(&self) -> XSource<'_> {
        self.x_source(false)
    }

    /// `source` for the window of a pass over the subjects: while it has a subject to claim no
    /// thread counts as idle (`XIdle::claimable`), and the claimants of a subject's chunks claim
    /// the next chunk instead of sharing one (`XChunkClaims::choose`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn pass_source(&self) -> XSource<'_> {
        self.x_source(true)
    }

    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn x_source(&self, pass: bool) -> XSource<'_> {
        let source = XSource {
            units: self,
            pass,
            on: AtomicBool::new(false),
        };
        source.set(true);
        source
    }

    /// Whether a source has an item to claim now: then no look-ahead helper starts, and those on a
    /// loop leave it before their next index (`x_ahead_loop`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn to_claim(&self) -> bool {
        self.sources.load(Ordering::Acquire) > 0
    }

    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn live_add(&self) {
        let now = self.live.fetch_add(1, Ordering::Relaxed) + 1;
        LIVE_MAX.fetch_max(now as u64, Ordering::Relaxed);
    }

    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn live_sub(&self) {
        self.live.fetch_sub(1, Ordering::Relaxed);
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// A pass over the subjects (`XUnits::enter_pass`).
pub(super) struct InPass<'u>(&'u XUnits);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for InPass<'_> {
    fn drop(&mut self) {
        self.0.in_pass.store(false, Ordering::SeqCst);
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// A source of items to claim (`XUnits::source`): a subject's chunks (`x_claim_chunks`) or the
/// window of a pass (`x_bnstream`), counted in `XUnits::sources` while it has an item to claim;
/// not after it drops (also when its scope unwinds).
pub(super) struct XSource<'u> {
    units: &'u XUnits,
    /// the window of a pass (`XUnits::pass_source`)
    pass: bool,
    on: AtomicBool,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl XSource<'_> {
    /// Whether it counts as having an item to claim.
    pub(super) fn is_on(&self) -> bool {
        self.on.load(Ordering::SeqCst)
    }

    /// Counts it as having an item to claim (`on`) or none. (The swaps of one source alternate, so
    /// the count is right once they are done.)
    pub(super) fn set(&self, on: bool) {
        if self.on.swap(on, Ordering::SeqCst) != on {
            let change = if on { 1 } else { -1 };
            self.units.sources.fetch_add(change, Ordering::SeqCst);
            if self.pass {
                self.units.idle.claimable_add(change);
            }
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XSource<'_> {
    fn drop(&mut self) {
        self.set(false);
    }
}

/// The most chunk hit lists alive at once in a batch (`XUnits::live`), over the run.
static LIVE_MAX: AtomicU64 = AtomicU64::new(0);

/// The most look-ahead scratches of one batch's board alive at once (`XUnits::ahead_live`), over
/// the run.
static AHEAD_SCRATCH_MAX: AtomicU64 = AtomicU64::new(0);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// No NCBI counterpart (scheduling only): the scratch of one helper's stay on a loop of the batch's
/// board (`x_ahead_loop`), counted while it is alive (`XUnits::ahead_live`).
struct XBoardScratch<'a> {
    scratch: (super::GapAlignScratch, super::GreedyAlignScratch),
    units: &'a XUnits,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<'a> XBoardScratch<'a> {
    fn new(units: &'a XUnits) -> Self {
        let now = units.ahead_live.fetch_add(1, Ordering::Relaxed) + 1;
        AHEAD_SCRATCH_MAX.fetch_max(now as u64, Ordering::Relaxed);
        XBoardScratch {
            scratch: new_ahead_scratch(),
            units,
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XBoardScratch<'_> {
    fn drop(&mut self) {
        self.units.ahead_live.fetch_sub(1, Ordering::Relaxed);
    }
}

// No NCBI counterpart: the buffers a helper's alignment calls fill (`x_ahead_loop`).
fn new_ahead_scratch() -> (super::GapAlignScratch, super::GreedyAlignScratch) {
    (
        super::GapAlignScratch::new(),
        super::GreedyAlignScratch::new(),
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,4087-4088
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375,600-601
/// Runs `body`, the port of one of these ordered loops of a chunk (`prelim_hsp_list`,
/// `traceback_list`), on this thread with its look-ahead `ahead` (`None`: no look-ahead), whose
/// alignment call `compute` evaluates an index with a scratch. EXPERIMENT (LOSAT_X_BNUNITS, stages
/// D2a and D2d): with the batch's registry (`units`) the loop runs on the batch's look-ahead board
/// (`utils::xahead_board::XAheadBoard::x_run_loop`): its helpers are threads idle in the batch's
/// count (`XUnits::idle`) while no source has an item to claim (`XUnits::to_claim`), each stays on
/// one loop until it ends or there is something to claim; without it (`=0`, one thread)
/// `threads - 1` helpers at most (`utils::xahead::with_blocking_helpers`), as before the switch. On
/// both sides a helper makes its scratch when it starts on the loop and frees it when it leaves.
/// `body` gets the offer, which it calls when it opened new indexes; without units the offer does
/// nothing. Returns what `body` returns. Scheduling only: values evaluated ahead are the same
/// function of the index.
pub(super) fn x_ahead_loop<R: Send, T>(
    units: Option<&XUnits>,
    ahead: Option<&crate::utils::xahead::Ahead<R>>,
    threads: usize,
    compute: &(impl Fn(usize, &mut super::XAheadScratch<'_>) -> R + Sync),
    body: impl FnOnce(&dyn Fn()) -> T,
) -> T {
    let compute =
        |index: usize, (gap, greedy): &mut (super::GapAlignScratch, super::GreedyAlignScratch)| {
            compute(index, &mut super::XAheadScratch { gap, greedy })
        };
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if let (Some(units), Some(ahead)) = (units, ahead) {
        return units.board.x_run_loop(
            ahead,
            &units.idle,
            &|| units.to_claim(),
            &|| XBoardScratch::new(units),
            &|index: usize, own: &mut XBoardScratch<'_>| compute(index, &mut own.scratch),
            body,
        );
    }
    let _ = units;
    crate::utils::xahead::with_blocking_helpers(
        ahead,
        threads.saturating_sub(1),
        &new_ahead_scratch,
        &compute,
        || body(&|| {}),
    )
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// What a claimant does next (`XChunkClaims::choose`).
enum Next {
    /// offer itself to a claimed chunk
    Join(Arc<XOffers>),
    /// search a job's chunks, the first with these offers
    Claim(std::ops::Range<usize>, Arc<XOffers>),
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// The claims of one subject's chunks (`x_claim_chunks`): jobs `0..job_ends.len()` (job `j` =
/// chunks `job_ends[j - 1]..job_ends[j]`, one chunk each but for a hard-masked subject's runs of
/// short chunks), each claimed once in order; a slot per chunk for its list; the count of chunks
/// merged, in chunk order, into `state` by the thread that holds the merge (`merging`). A claimant
/// joins an open chunk before it claims another (`next_claim`, stage D2c), but while the pass has a
/// subject to claim it claims at once (`choose`).
struct XChunkClaims<'u, L, M> {
    units: &'u XUnits,
    job_ends: &'u [usize],
    next_job: AtomicUsize,
    /// the claimed chunks whose scan may still take a thread, with their offers, in chunk order;
    /// its lock is held to choose (`choose`)
    scans: Mutex<VecDeque<(usize, Arc<XOffers>)>>,
    slots: Vec<Mutex<Option<L>>>,
    ready: Vec<AtomicBool>,
    merged: AtomicUsize,
    merging: AtomicBool,
    /// a merge was refused, or a chunk's search unwound: no claim after it, no merge
    stopped: AtomicBool,
    /// on while a job is left to claim (`XUnits::to_claim`)
    source: XSource<'u>,
    /// the claimant jobs the next claim spawns: at first one per other thread of the pool, so that
    /// the subject's own thread has the first chunk before another claims; then those that started
    /// where they must not claim (`spawn`)
    roles: AtomicUsize,
    state: Mutex<M>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
thread_local! {
    // No NCBI counterpart: whether this thread is in a claimant's run (`XChunkClaims::claimant`),
    // for a subject's own thread its whole scope (`x_claim_chunks`).
    static X_IN_CLAIMANT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
// Marks this thread as in a claimant's run or a subject's claim scope while it lives; `outer`: it
// already was.
struct InClaimant {
    outer: bool,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl InClaimant {
    fn enter() -> Self {
        InClaimant {
            outer: X_IN_CLAIMANT.with(|inside| inside.replace(true)),
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for InClaimant {
    fn drop(&mut self) {
        X_IN_CLAIMANT.with(|inside| inside.set(self.outer));
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
// Stops the claims if a chunk's search unwinds (its list never comes).
struct Claimed<'c, 'u, L, M> {
    claims: &'c XChunkClaims<'u, L, M>,
    done: bool,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<L, M> Drop for Claimed<'_, '_, L, M> {
    fn drop(&mut self) {
        if !self.done {
            self.claims.stopped.store(true, Ordering::SeqCst);
            self.claims.source.set(false);
            self.claims.units.live_sub();
            self.claims.units.wake();
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
// Stops the claims if a merge unwinds; the merge stays held, so no thread merges again.
struct Merging<'c, 'u, L, M> {
    claims: &'c XChunkClaims<'u, L, M>,
    done: bool,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<L, M> Drop for Merging<'_, '_, L, M> {
    fn drop(&mut self) {
        if !self.done {
            self.claims.stopped.store(true, Ordering::SeqCst);
            self.claims.source.set(false);
            self.claims.units.wake();
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<'u, L, M> XChunkClaims<'u, L, M> {
    fn new(units: &'u XUnits, job_ends: &'u [usize], threads: usize, state: M) -> Self {
        let chunks = job_ends.last().copied().unwrap_or(0);
        XChunkClaims {
            units,
            job_ends,
            next_job: AtomicUsize::new(0),
            scans: Mutex::new(VecDeque::new()),
            slots: (0..chunks).map(|_| Mutex::new(None)).collect(),
            ready: (0..chunks).map(|_| AtomicBool::new(false)).collect(),
            merged: AtomicUsize::new(0),
            merging: AtomicBool::new(false),
            stopped: AtomicBool::new(false),
            source: units.source(),
            roles: AtomicUsize::new(threads.saturating_sub(1)),
            state: Mutex::new(state),
        }
    }

    /// The chunks of the next job, unless none is left or the claims stopped.
    fn claim(&self) -> Option<std::ops::Range<usize>> {
        if self.stopped.load(Ordering::SeqCst) {
            return None;
        }
        let job = self.next_job.fetch_add(1, Ordering::Relaxed);
        if job + 1 >= self.job_ends.len() {
            self.source.set(false);
        }
        let end = *self.job_ends.get(job)?;
        let start = job.checked_sub(1).map_or(0, |before| self.job_ends[before]);
        Some(start..end)
    }

    /// The jobs not yet claimed (0 once the claims stopped).
    fn jobs_left(&self) -> usize {
        if self.stopped.load(Ordering::SeqCst) {
            return 0;
        }
        self.job_ends
            .len()
            .saturating_sub(self.next_job.load(Ordering::SeqCst))
    }

    /// Chunk `i` open from now on: its offers, kept in chunk order in `scans`.
    fn open_scan(scans: &mut VecDeque<(usize, Arc<XOffers>)>, i: usize) -> Arc<XOffers> {
        let offers = XOffers::new();
        let at = scans.partition_point(|(chunk, _)| *chunk < i);
        scans.insert(at, (i, offers.clone()));
        offers
    }

    /// The offers of chunk `i`, which its claimant searches next (a later chunk of a job).
    fn open_later(&self, i: usize) -> Arc<XOffers> {
        Self::open_scan(
            &mut self.scans.lock().unwrap_or_else(PoisonError::into_inner),
            i,
        )
    }

    /// What a claimant does next, `None` with no job left. With `offers` the oldest claimed chunk
    /// whose scan can still take a thread, if there is one; else the next job, whose first chunk is
    /// open from here. While the pass has a subject to claim (`XIdle::claimable`) it takes the next
    /// job at once: with whole work left for every thread, a shared scan only costs more. One
    /// claimant chooses at a time (no wait but for that), so one that comes next
    /// sees the chunk that this one claimed.
    fn choose(&self, offers: bool) -> Option<Next> {
        let mut scans = self.scans.lock().unwrap_or_else(PoisonError::into_inner);
        if self.jobs_left() == 0 {
            return None;
        }
        // (a closed chunk never opens again)
        scans.retain(|(_, scan)| scan.is_open());
        if offers && !self.units.idle.claimable() {
            if let Some((_, scan)) = scans.front() {
                return Some(Next::Join(scan.clone()));
            }
        }
        let job = self.claim()?;
        let scan = Self::open_scan(&mut scans, job.start);
        Some(Next::Claim(job, scan))
    }

    /// The next claim of a claimant and its first chunk's offers, or `None` with no job left. With
    /// `offers` (every claim but a subject's own first one and a nested subject's, `claimant`) the
    /// thread joins its subject first: while a claimed chunk's scan can take a thread it offers
    /// itself there (`join`), and it claims at once when none can or while the pass has a subject to
    /// claim (`choose`). It is counted busy meanwhile
    /// (`claimant`), and no chunk of another subject holds it up.
    fn next_claim(&self, offers: bool) -> Option<(std::ops::Range<usize>, Arc<XOffers>)> {
        loop {
            match self.choose(offers)? {
                Next::Join(scan) => self.join(&scan),
                Next::Claim(job, scan) => return Some((job, scan)),
            }
        }
    }

    /// Offers this thread to the chunk of `scan` until one pending job of the pool ran here (the
    /// participant job started for the offer, or one queued with it), the chunk is closed or the pass
    /// has a subject to claim again (`choose`). The
    /// offer stands only while the thread sleeps for a wakeup (`x_flow_wait`, at most 1 ms, so a
    /// missed one costs time only), never while it runs a job: a stage that took it then would
    /// start a job for a thread that is not free. The stage wakes it after it starts the job, and
    /// the chunk when it closes.
    fn join(&self, scan: &XOffers) {
        let units = self.units;
        loop {
            let seen = units.seq();
            if super::x_bnstream::run_pending_job() || units.idle.claimable() {
                return;
            }
            if !scan.is_open() {
                // (the job of an offer is there before its stage closes the chunk, `Late::join`, unless
                // no strip is left)
                super::x_bnstream::run_pending_job();
                return;
            }
            // (goes back at the end of this turn unless it was taken up)
            let _offer = scan.offer();
            units.wait(seen, || !scan.is_open() || scan.standing() == 0);
        }
    }

    /// Whether the chunk after the last one merged has its list stored.
    fn head_is_ready(&self) -> bool {
        let merged = self.merged.load(Ordering::SeqCst);
        merged < self.slots.len() && self.ready[merged].load(Ordering::SeqCst)
    }

    /// Stores chunk `i`'s list, then, while the list of the chunk after the last one merged is
    /// there, takes the merge (if another thread holds it, that thread merges this list) and
    /// merges the lists in chunk order while they are there (`merge`; `false`: the merge was
    /// refused, which stops the claims and drops the lists after it), and looks again after
    /// letting go. No list is left behind, by the argument of `x_bnstream::Window::
    /// hand_over_ready` (the same sequentially consistent store, fence, swap and letting go).
    fn store(&self, i: usize, list: L, merge: &impl Fn(&mut M, usize, L) -> bool) {
        if self.stopped.load(Ordering::SeqCst) {
            drop(list);
            self.units.live_sub();
            return;
        }
        *self.slots[i].lock().unwrap_or_else(PoisonError::into_inner) = Some(list);
        self.ready[i].store(true, Ordering::SeqCst);
        fence(Ordering::SeqCst);
        while self.head_is_ready() {
            if self
                .merging
                .compare_exchange(false, true, Ordering::SeqCst, Ordering::SeqCst)
                .is_err()
            {
                return;
            }
            let mut guard = Merging {
                claims: self,
                done: false,
            };
            {
                let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
                loop {
                    // Only the holder moves `merged`.
                    let m = self.merged.load(Ordering::SeqCst);
                    if m >= self.slots.len() || !self.ready[m].load(Ordering::SeqCst) {
                        break;
                    }
                    let list = self.slots[m]
                        .lock()
                        .unwrap_or_else(PoisonError::into_inner)
                        .take()
                        .expect("x_claim_chunks: a ready slot holds its list");
                    self.merged.store(m + 1, Ordering::SeqCst);
                    if !self.stopped.load(Ordering::SeqCst) && !merge(&mut *state, m, list) {
                        self.stopped.store(true, Ordering::SeqCst);
                        self.source.set(false);
                    }
                    self.units.live_sub();
                }
            }
            guard.done = true;
            self.merging.store(false, Ordering::SeqCst);
            // the subject's own thread waits for the last merge (`wait_for_merges`)
            self.units.wake();
        }
    }

    /// The subject's own thread after its last claim: idle, it helps the live chunks of any subject
    /// (`XUnits::help`) until every list is merged or the claims stopped.
    fn wait_for_merges(&self) {
        let units = self.units;
        let ended = || {
            self.stopped.load(Ordering::SeqCst)
                || self.merged.load(Ordering::SeqCst) == self.slots.len()
        };
        while !ended() {
            let seen = units.seq();
            if !units.help() {
                units.wait(seen, ended);
            }
        }
    }

    /// Spawns a claimant job, counted open from its spawn to its start (`XUnits::claims_open`). A
    /// job that starts inside a chunk or a claimant's wait (a thread of either runs pending jobs)
    /// would hold what is below it up for its whole loop: it gives its role back (`roles`), and
    /// the next claim spawns it again.
    fn spawn<'scope, S>(
        &'scope self,
        scope: &rayon::Scope<'scope>,
        new_state: &'scope (impl Fn() -> S + Sync),
        search: &'scope (impl Fn(&mut S, usize) -> L + Sync),
        merge: &'scope (impl Fn(&mut M, usize, L) -> bool + Sync),
    ) where
        L: Send,
        M: Send,
    {
        self.units.open.fetch_add(1, Ordering::SeqCst);
        scope.spawn(move |scope| {
            self.units.open.fetch_sub(1, Ordering::SeqCst);
            if X_IN_CLAIMANT.with(std::cell::Cell::get) || self.units.idle.depth_here() > 0 {
                self.roles.fetch_add(1, Ordering::SeqCst);
                return;
            }
            let _inside = InClaimant::enter();
            self.claimant(scope, false, false, new_state, search, merge);
        });
    }

    /// One claimant: the jobs it claims (`next_claim`), each job's chunks in order with its state (made
    /// at its first claim), each chunk counted alive from its claim, its list stored (`store`). The
    /// thread is counted busy from here to its last claim, also while it offers itself to a chunk:
    /// it is idle only when it has nothing to claim.
    /// `own`: the subject's own thread, whose first claim offers nothing (no chunk of its
    /// subject is live) and which stays until the lists are merged. `nested`: the subject's search
    /// started on a thread already in a chunk or a claimant's run (stolen in a wait there); its own
    /// thread never waits to claim: what it would wait for could be below it on its own thread.
    fn claimant<'scope, S>(
        &'scope self,
        scope: &rayon::Scope<'scope>,
        own: bool,
        nested: bool,
        new_state: &'scope (impl Fn() -> S + Sync),
        search: &'scope (impl Fn(&mut S, usize) -> L + Sync),
        merge: &'scope (impl Fn(&mut M, usize, L) -> bool + Sync),
    ) where
        L: Send,
        M: Send,
    {
        let mut offers = !own;
        let mut state: Option<S> = None;
        let busy = self.units.idle.busy();
        while let Some((job, scan)) = self.next_claim(offers) {
            offers = !nested;
            // (closed also if this unwinds before the chunk's search)
            let mut first = Some(XOffersHeld::hold(scan));
            let roles = self.roles.swap(0, Ordering::SeqCst);
            let roles = roles.min(self.jobs_left());
            for _ in 0..roles {
                self.spawn(scope, new_state, search, merge);
            }
            if roles > 0 {
                self.units.wake();
            }
            let state = state.get_or_insert_with(new_state);
            for i in job {
                self.units.live_add();
                let mut guard = Claimed {
                    claims: self,
                    done: false,
                };
                let held = first
                    .take()
                    .unwrap_or_else(|| XOffersHeld::hold(self.open_later(i)));
                let list = search(state, i);
                // (closed here if no stage's helpers took them over)
                drop(held);
                guard.done = true;
                self.store(i, list, merge);
            }
        }
        drop(busy);
        if own {
            self.wait_for_merges();
        }
    }
}

/// The search of a subject's chunks by the ordered claim (stage D1): `job_ends` as in
/// `XChunkClaims`, claimed in order by this thread (the subject's) and by up to `threads - 1`
/// claimant jobs of the pool (a scope's: they borrow this frame, which the scope outlives,
/// `XChunkClaims::spawn`), each claimant with a state
/// of its own (`new_state`, made at its first claim) for the chunks it claims (`search`: chunk
/// index to list); each list merged into `merged` in chunk order by the thread that stores the
/// list the merge waits for (`XChunkClaims::store`). Before a claim a thread joins the subject's
/// oldest chunk whose scan can still take one (`XChunkClaims::next_claim`), so the lists alive at
/// once stay few; while the pass has a subject to claim it claims at once instead
/// (`XChunkClaims::choose`), and the lists that wait for an earlier chunk's have no bound but the
/// subject's chunks.
/// A thread with no job left leaves, this one once every list is merged; the
/// scope's end waits for the claimants, running pending jobs of the pool meanwhile, never a
/// pass's loop (those started before any item, `x_bnstream`). A panic in a chunk stops the
/// claims, and the scope passes it on once the claimants have left. Returns `merged` and whether
/// every list was merged (`false`: the claims stopped at a refused merge; a list left behind
/// without that is a panic).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn x_claim_chunks<S, L: Send, M: Send>(
    units: &XUnits,
    job_ends: &[usize],
    threads: usize,
    new_state: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> L + Sync),
    merged: M,
    merge: &(impl Fn(&mut M, usize, L) -> bool + Sync),
) -> (M, bool) {
    let claims = XChunkClaims::new(units, job_ends, threads, merged);
    let nested = units.nested_here();
    let inside = InClaimant::enter();
    let nested = nested || inside.outer;
    // Idle once it has nothing to claim (`XChunkClaims::claimant` counts it busy until then), also
    // while the scope's end waits for the claimants.
    let _pause = units.idle.pause();
    rayon::scope(|scope| {
        let claims = &claims;
        // Its first claim spawns the claimant jobs; the scope runs every job spawned in it, so
        // `XUnits::claims_open`'s count is back to where it was when the scope ends.
        claims.claimant(scope, true, nested, new_state, search, merge);
    });
    // The lists left in their slots (stored after a refused merge, never merged) leave now.
    for slot in &claims.slots {
        if slot
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .take()
            .is_some()
        {
            units.live_sub();
        }
    }
    let stopped = claims.stopped.load(Ordering::SeqCst);
    // Every list is merged unless the claims stopped (`XChunkClaims::store`); a list left behind
    // would end the subject without its hits and without a word.
    assert!(
        stopped || claims.merged.load(Ordering::SeqCst) == claims.slots.len(),
        "x_claim_chunks: every list is merged"
    );
    (
        claims
            .state
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner),
        !stopped,
    )
}

#[cfg(test)]
#[path = "x_bnunits_tests.rs"]
mod tests;
