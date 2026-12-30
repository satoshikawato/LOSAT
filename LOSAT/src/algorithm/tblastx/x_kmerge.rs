//! EXPERIMENT (LOSAT_X_TBXKMERGE): the merge of a subject's unit lists
//! (`XPairPar::merge_subject`) without its full sorts. A child module of x_pair_par.rs.
//!
//! With the switch off, `merge_subject_listed` builds the subject's `combined_ungapped_hits` as the
//! reference frame loop does: for each subject frame and chunk it appends the lists of the chunk's
//! units in unit order and sorts the chunk's init list (`Blast_InitHitListSortByScore`), converts
//! it (`BLAST_GetUngappedHSPList`, which ends with `Blast_HSPListSortByScore`), adjusts the offsets
//! and merges the chunk list into the frame list; then it appends the frame list to the combined
//! list and sorts that (`Blast_HSPListAppend`). Each of these sorts is a full stable sort of a list
//! made of pieces that are already sorted, or nearly so.
//!
//! What the switch changes (read once per process, `on`; in the strict set):
//! 1. Each unit sorts its own list, in its task on the pool, after its scan (`run_units`), by the
//!    comparator of the chunk's init sort (`XRecord::cmp`); a compact list with the task's scratch
//!    vector as the buffer (`x_stable_sort_with`, no allocation; each split of the pool's work has
//!    the scratch of its thread, `XPoolScratch`).
//! 2. A chunk's init list is the k-way merge of its units' sorted lists (`XKway`): the smallest head
//!    by the comparator, ties to the lower unit. No sort of the chunk list, and no list of it: the
//!    conversion takes each init HSP as the merge gives it. A subject without an init HSP returns
//!    before any chunk is merged (`x_merge`).
//! 3. The conversion runs the ported loop (`convert_init_hsps_unsorted`); its final sort is a stable
//!    sort of each maximal run of HSPs equal in K1 = (score desc, subject start asc, subject end
//!    desc), the first three keys of `ScoreCompareHSPs` (`x_sort_k1_runs`). A list that is not in
//!    K1 order (never expected) gets the final sort of the ported conversion instead.
//! 4. Each frame list is merged into the combined list by a backward two-way merge (`x_merge_frame`),
//!    ties to the combined list, instead of being appended and the whole list sorted. A frame list
//!    that is not sorted (never expected) is sorted first.
//!
//! The merges of the chunks of one frame (`merge_tblastx_subject_chunk_hits`, subjects with more
//! than 5 M residues in a frame) are unchanged from the second chunk on; the first chunk's list
//! becomes the empty frame list, as `merge_subject_compact` does in both forms, which is what the
//! empty-list branch of `merge_tblastx_subject_chunk_hits` (`combined.append`) computes.
//!
//! Why `combined_ungapped_hits` is the list of the switch off:
//! a. Every sort involved is a stable sort by a lexicographic comparator over integers, so its
//!    result is unique: the elements in comparator order, equal elements in input order. Hence, for
//!    lists A and B, stable_sort(A ++ B) is the merge of stable_sort(A) and stable_sort(B) that takes
//!    from A on ties (the equal elements of A come before those of B in A ++ B, in A's order), and
//!    for k lists the merge with ties to the lower list.
//! b. Items 1 and 2: the chunk's init list of the switch off is stable_sort(U_1 ++ ... ++ U_k) of
//!    its units' lists in unit order; the units' sorts are stable_sort(U_i) (`XRecord::cmp` on a
//!    compact record is `score_compare_init_hsps_ncbi` on its `InitHSP`: the record's `len` is
//!    `s_end - s_start` and its `q_start` is `q_start_absolute`), and `XKway` is the merge of (a).
//!    The records are expanded by the statements of `x_expand_unit` (`XExpand`).
//! c. Item 3: the conversion keeps the init order and assigns `hsp_list_order` in it. The init list
//!    is sorted by (score, s_start, length), so the converted list is sorted by K1: before the
//!    offset adjustment `raw_score` is the score, `s_aa_start` is `s_start` and `s_aa_end` is
//!    `s_start + length`. A stable sort of a K1-sorted list by a comparator that begins with K1
//!    moves no element across the boundary of a K1 run and orders each run stably by the rest of
//!    the comparator: the run-wise sort. Without K1 order the ported sort runs, so the result does
//!    not rest on this argument.
//! d. Item 4: the combined list of the switch off after frame f is stable_sort(C ++ F) where C,
//!    the list after the frames before f, is sorted (from the empty list on) and F, the frame list,
//!    is sorted (it leaves a sort: the conversion's, or that of `merge_tblastx_subject_chunk_hits`;
//!    `adjust_tblastx_chunk_subject_offsets` between them adds one offset to the subject start and
//!    end of every HSP, which keeps the order); the backward merge with ties to C is the merge of
//!    (a).
//!
//! Memory: a subject of a large set has a few init HSPs in a few of its units, and every list made
//! for it would go through the allocator, which threaded WebAssembly has one of behind one lock.
//! So the merge reads the units' lists where they are, and the lists it needs between them and the
//! combined list belong to the worker, which fills them again for its next subject
//! (`XSubjectUnits`): the units' lists and the list of a frame that is merged into a combined list
//! with HSPs. The first frame with HSPs is converted into the combined list itself, which is made
//! once, at the length of all the subject's records. On the search's board (LOSAT_X_TBXBOARD) each
//! frame has a list of its own.
//! What a worker keeps stays through the subject's linking call, where a search's memory peaks, so
//! it is less than 64 KiB a kind (`X_KEPT_BELOW`): units' lists that together have more go as soon as
//! their chunk is merged, and a frame list of that size when the subject's merge ends. A subject
//! with so many init HSPs makes a few allocations for much work. Lists of HSPs get glibc's mapped
//! capacity from 1 MiB on (`x_frame_capacity`): they are made and freed by whichever thread merges
//! the frame, and a block of 1 to 32 MiB freed in a thread's arena stays resident there.
//!
//! With `LOSAT_X_STATS` the counters of the items above are printed (`print_summary`) whenever the
//! switch is on, with zeros where no unit path ran.

use super::*;
use crate::algorithm::tblastx::blast_gapalign::{
    convert_init_hsps_unsorted, score_compare_init_hsps_ncbi, score_compare_ungapped_hits_ncbi,
    sort_ungapped_hits_by_score_ncbi, ungapped_hits_is_sorted_by_score_ncbi,
};
use std::cmp::Ordering;

// No NCBI counterpart: counters of LOSAT_X_TBXKMERGE (LOSAT_X_STATS); they do not change any value
// NCBI computes.
static KM_SUBJECTS: AtomicU64 = AtomicU64::new(0);
static KM_CHUNKS: AtomicU64 = AtomicU64::new(0);
static KM_TIE_RUNS: AtomicU64 = AtomicU64::new(0);
static KM_K1_FALLBACK: AtomicU64 = AtomicU64::new(0);
static KM_FRAME_UNSORTED: AtomicU64 = AtomicU64::new(0);

// No NCBI counterpart: chooses how LOSAT orders the same lists; it does not change any value NCBI
// computes. Read once per process, as the other modes of x_pair_par.rs.
/// LOSAT_X_TBXKMERGE: a strict-set switch (on unless `LOSAT_X_TBXKMERGE` is `0`;
/// `utils/xswitch.rs`).
pub(super) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXKMERGE"))
}

/// A saved init HSP of a unit, in either form of the units' lists (`XUnitOutputs`).
pub(super) trait XRecord: Sized {
    /// The order of the chunk's init sort (`score_compare_init_hsps_ncbi` on the `InitHSP`).
    fn cmp(a: &Self, b: &Self) -> Ordering;
    /// The `InitHSP` the switch off puts into the chunk's init list for this record.
    fn init_hsp(&self, unit: &XExpand<'_, '_>) -> InitHSP;
}

impl XRecord for InitHSP {
    fn cmp(a: &Self, b: &Self) -> Ordering {
        score_compare_init_hsps_ncbi(a, b)
    }

    fn init_hsp(&self, _unit: &XExpand<'_, '_>) -> InitHSP {
        *self
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:274-304
// `score_compare_init_hsps_ncbi` on the record's own fields, which are NCBI's `BlastUngappedData`
// (section above `XUnitHsp` in x_pair_par.rs): `len` is `s_end - s_start` of the `InitHSP` and
// `q_start` its `q_start_absolute`.
impl XRecord for XUnitHsp {
    fn cmp(a: &Self, b: &Self) -> Ordering {
        b.score
            .cmp(&a.score)
            .then_with(|| a.s_start.cmp(&b.s_start))
            .then_with(|| b.len.cmp(&a.len))
            .then_with(|| a.q_start.cmp(&b.q_start))
    }

    fn init_hsp(&self, unit: &XExpand<'_, '_>) -> InitHSP {
        unit.init_hsp(self)
    }
}

/// A unit's list, sorted in its task (item 1).
pub(super) trait XUnitSort: Default {
    // No NCBI counterpart: vectors used again, of which only the capacity is read.
    /// The unit lists that `taker`'s scratch keeps from the worker's last subject
    /// (`XSubjectUnits::keep_lists`), or none.
    fn x_kept(_taker: &mut XTaker) -> Vec<Self> {
        Vec::new()
    }
    /// Gives the list to the unit that runs next with `scratch`, which writes its records into it.
    fn x_reuse(self, _scratch: &mut XScratch) {}
    /// The sort of the tests (`slice::sort_by`), also that of an uncompacted list in its task.
    fn x_sort(&mut self);
    /// The sort of the unit's task, which may use the task's scratch as its buffer.
    fn x_sort_in(&mut self, scratch: &mut XScratch);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310
// The comparator of the chunk's sort on one unit's part of the chunk's list; `slice::sort_by` is
// stable, as `sort_init_hsps_by_score_ncbi` is.
impl XUnitSort for Vec<InitHSP> {
    fn x_sort(&mut self) {
        self.sort_by(<InitHSP as XRecord>::cmp);
    }

    fn x_sort_in(&mut self, _scratch: &mut XScratch) {
        self.x_sort();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310
// The compact records of a unit are its list twice when its task ends: the copy the task
// returns and the scratch vector it was copied from (`run_unit_compact`; the scratch, one per
// thread that takes units, is cleared at the start of its next unit). In the task the stable sort runs
// between the two (`x_stable_sort_with`), so it allocates nothing; `slice::sort_by` allocates a
// buffer of up to the list's length in each of the pool's tasks at once.
impl XUnitSort for Vec<XUnitHsp> {
    fn x_kept(taker: &mut XTaker) -> Vec<Self> {
        XScratch::kept(taker).map_or_else(Vec::new, |kept| std::mem::take(&mut kept.outputs))
    }

    fn x_reuse(self, scratch: &mut XScratch) {
        scratch.list = self;
    }

    fn x_sort(&mut self) {
        self.sort_by(<XUnitHsp as XRecord>::cmp);
    }

    fn x_sort_in(&mut self, scratch: &mut XScratch) {
        x_stable_sort_with(self, &mut scratch.records, <XUnitHsp as XRecord>::cmp);
    }
}

/// Length of the runs `x_stable_sort_with` sorts by insertion before it merges.
const X_SORT_RUN: usize = 16;

/// A stable sort of `v` by `cmp` with `buf` as the merge buffer (its capacity is used, its contents
/// are overwritten): runs of `X_SORT_RUN` sorted by insertion, then merged bottom-up between `v`
/// and `buf`, taking from the left run unless the right element is smaller.
fn x_stable_sort_with<T: Copy>(v: &mut [T], buf: &mut Vec<T>, cmp: impl Fn(&T, &T) -> Ordering) {
    let n = v.len();
    if n <= 1 {
        return;
    }
    for run in v.chunks_mut(X_SORT_RUN) {
        for i in 1..run.len() {
            let x = run[i];
            let mut j = i;
            while j > 0 && cmp(&run[j - 1], &x) == Ordering::Greater {
                run[j] = run[j - 1];
                j -= 1;
            }
            run[j] = x;
        }
    }
    if n <= X_SORT_RUN {
        return;
    }
    buf.clear();
    buf.extend_from_slice(v);
    let mut in_v = true;
    let mut width = X_SORT_RUN;
    while width < n {
        if in_v {
            x_merge_pass(v, buf, width, &cmp);
        } else {
            x_merge_pass(buf, v, width, &cmp);
        }
        in_v = !in_v;
        width *= 2;
    }
    if !in_v {
        v.copy_from_slice(&buf[..n]);
    }
}

/// One bottom-up pass of `x_stable_sort_with`: merges the neighbouring runs of `width` of `src`
/// into `dst`.
fn x_merge_pass<T: Copy>(
    src: &[T],
    dst: &mut [T],
    width: usize,
    cmp: &impl Fn(&T, &T) -> Ordering,
) {
    let n = src.len();
    let mut start = 0;
    while start < n {
        let mid = (start + width).min(n);
        let end = (start + 2 * width).min(n);
        let (mut i, mut j, mut k) = (start, mid, start);
        while i < mid && j < end {
            if cmp(&src[j], &src[i]) == Ordering::Less {
                dst[k] = src[j];
                j += 1;
            } else {
                dst[k] = src[i];
                i += 1;
            }
            k += 1;
        }
        dst[k..k + (mid - i)].copy_from_slice(&src[i..mid]);
        k += mid - i;
        dst[k..k + (end - j)].copy_from_slice(&src[j..end]);
        start = end;
    }
}

/// No NCBI counterpart: the bytes from which a worker does not keep a merge's lists for its next
/// subject (module documentation, "Memory").
pub(super) const X_KEPT_BELOW: usize = 64 << 10;

/// No NCBI counterpart: the capacity of a list of `n` HSPs, mapped by glibc from 1 MiB on so that
/// its free returns it to the OS whichever thread made it (module documentation, "Memory";
/// `utils/x_mapped.rs`). It chooses only the capacity; every list keeps its length and elements.
fn x_frame_capacity(n: usize) -> usize {
    x_mapped::x_mapped_capacity(n, std::mem::size_of::<UngappedHit>())
}

/// The stable merge of the lists of a chunk's units, each sorted by `R::cmp`, ties to the lower
/// list (item 2), each record expanded by `unit`.
struct XKway<'a, 'b, 'c, R> {
    /// What is left of each list, `heads[..live]`: none of them empty, in the units' order.
    heads: [&'a [R]; X_MAX_GROUPS],
    live: usize,
    unit: &'a XExpand<'b, 'c>,
}

impl<'a, 'b, 'c, R: XRecord> XKway<'a, 'b, 'c, R> {
    /// The merge of `lists`, one of each unit of a chunk (at most `X_MAX_GROUPS`).
    fn new(lists: &'a [Vec<R>], unit: &'a XExpand<'b, 'c>) -> Self {
        let mut heads: [&[R]; X_MAX_GROUPS] = [&[]; X_MAX_GROUPS];
        let mut live = 0;
        // The empty lists are left out; the others keep their order, so a tie still goes to the
        // lower unit.
        for list in lists.iter().filter(|list| !list.is_empty()) {
            heads[live] = list;
            live += 1;
        }
        Self { heads, live, unit }
    }
}

impl<R: XRecord> Iterator for XKway<'_, '_, '_, R> {
    type Item = InitHSP;

    fn next(&mut self) -> Option<InitHSP> {
        let heads = &mut self.heads[..self.live];
        let mut best = 0;
        for i in 1..heads.len() {
            if R::cmp(&heads[i][0], &heads[best][0]) == Ordering::Less {
                best = i;
            }
        }
        let (record, rest) = heads.get(best)?.split_first()?;
        heads[best] = rest;
        if rest.is_empty() {
            heads[best..].rotate_left(1);
            self.live -= 1;
        }
        Some(record.init_hsp(self.unit))
    }
}

/// K1: the first three keys of `score_compare_ungapped_hits_ncbi` (score, subject start, subject end).
fn x_k1(a: &UngappedHit, b: &UngappedHit) -> Ordering {
    b.raw_score
        .cmp(&a.raw_score)
        .then_with(|| a.s_aa_start.cmp(&b.s_aa_start))
        .then_with(|| b.s_aa_end.cmp(&a.s_aa_end))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1374-1381
// The final sort of the conversion as the stable sort of each K1 run (item 3, argument c); a list
// out of K1 order gets the ported sort.
/// Sorts a converted chunk list as `Blast_HSPListSortByScore` does.
fn x_sort_k1_runs(hits: &mut [UngappedHit]) {
    if hits
        .windows(2)
        .any(|pair| x_k1(&pair[0], &pair[1]) == Ordering::Greater)
    {
        KM_K1_FALLBACK.fetch_add(1, AtomicOrdering::Relaxed);
        sort_ungapped_hits_by_score_ncbi(hits);
        return;
    }
    let mut runs = 0u64;
    let mut start = 0usize;
    while start < hits.len() {
        let mut end = start + 1;
        while end < hits.len() && x_k1(&hits[end - 1], &hits[end]) == Ordering::Equal {
            end += 1;
        }
        if end - start > 1 {
            hits[start..end].sort_by(score_compare_ungapped_hits_ncbi);
            runs += 1;
        }
        start = end;
    }
    if counting() {
        KM_TIE_RUNS.fetch_add(runs, AtomicOrdering::Relaxed);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2758-2766
// The append and the sort as one backward merge of the sorted frame list into the sorted combined
// list, ties to the combined list (item 4, argument d). The frame list's elements are first copied
// onto the end of the combined list as place holders, so that every step is a swap.
/// Appends `frame` to the sorted `combined` and sorts the result as `Blast_HSPListAppend` does.
/// `frame` is sorted (`x_merge_one_frame`); its elements are not read after this.
fn x_merge_frame(combined: &mut Vec<UngappedHit>, frame: &mut [UngappedHit]) {
    let (mut i, mut j) = (combined.len(), frame.len());
    combined.reserve_exact(j);
    combined.extend_from_slice(frame);
    // combined[..i] are the combined elements not yet placed, combined[i + j..] the merged tail,
    // frame[..j] the frame elements not yet placed.
    while j > 0 {
        let k = i + j - 1;
        if i > 0
            && score_compare_ungapped_hits_ncbi(&combined[i - 1], &frame[j - 1])
                == Ordering::Greater
        {
            combined.swap(i - 1, k);
            i -= 1;
        } else {
            std::mem::swap(&mut combined[k], &mut frame[j - 1]);
            j -= 1;
        }
    }
}

/// The units of one subject frame that saved init HSPs, and their lists, both in unit order.
struct XFrameUnits<'a, R> {
    units: &'a [XUnit],
    lists: &'a mut [Vec<R>],
    /// The records of `lists`.
    records: usize,
}

/// The frames of `units` (listed frame by frame) with init HSPs in `lists`, the units' lists.
fn x_frames<'a, R>(
    units: &'a [XUnit],
    mut lists: &'a mut [Vec<R>],
) -> impl Iterator<Item = XFrameUnits<'a, R>> {
    units.chunk_by(|a, b| a.f == b.f).filter_map(move |units| {
        let (own, rest) = std::mem::take(&mut lists).split_at_mut(units.len());
        lists = rest;
        let records = x_records(own);
        (records > 0).then_some(XFrameUnits {
            units,
            lists: own,
            records,
        })
    })
}

/// The number of records of `lists`.
fn x_records<R>(lists: &[Vec<R>]) -> usize {
    lists.iter().map(Vec::len).sum()
}

/// `combined_ungapped_hits` of one subject from its units' sorted lists (items 2-4); adds the init
/// HSPs to the `[X_STATS] PAIRPAR` counter. `frame_hits` is the worker's list for a frame that is
/// merged into others; it and `lists` keep only their memory.
fn x_merge<R: XRecord + Send>(
    units: &[XUnit],
    lists: &mut [Vec<R>],
    frame_hits: &mut Vec<UngappedHit>,
    inp: &XSubject<'_>,
) -> Vec<UngappedHit> {
    assert_eq!(units.len(), lists.len(), "one output per unit");
    let records = x_records(lists);
    // No NCBI counterpart: a subject without an init HSP has an empty list. Most short subjects end
    // here, without a visit to the board.
    if records == 0 {
        return Vec::new();
    }
    if counting() {
        INIT_HSPS.fetch_add(records as u64, AtomicOrdering::Relaxed);
    }
    let kept: usize = lists.iter().map(Vec::capacity).sum();
    let free = kept * std::mem::size_of::<R>() >= X_KEPT_BELOW;
    // EXPERIMENT (LOSAT_X_TBXBOARD): the frames on the search's board (tblastx/x_work_board.rs).
    // No NCBI counterpart: a frame's list depends on that frame's units only, and the frames are
    // put together below in frame order as in the loop after this, so the list is the same.
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    if let Some((board, _)) = crate::algorithm::tblastx::x_work_board::current() {
        if x_frames(units, lists).nth(1).is_some() {
            let frames: Vec<_> = x_frames(units, lists)
                .map(|frame| std::sync::Mutex::new((frame, Vec::new())))
                .collect();
            let run = |i: usize, _: &mut XTaker| {
                let mut frame = frames[i].lock().unwrap_or_else(|e| e.into_inner());
                let (frame, hits) = &mut *frame;
                x_merge_one_frame(frame, free, inp, hits);
            };
            board.run_groups(frames.len(), &run);
            let mut combined_ungapped_hits: Vec<UngappedHit> = Vec::new();
            for frame in frames {
                let (_, mut hits) = frame.into_inner().unwrap_or_else(|e| e.into_inner());
                if combined_ungapped_hits.is_empty() {
                    combined_ungapped_hits = hits;
                    combined_ungapped_hits
                        .reserve_exact(x_frame_capacity(records) - combined_ungapped_hits.len());
                } else {
                    x_merge_frame(&mut combined_ungapped_hits, &mut hits);
                }
            }
            return combined_ungapped_hits;
        }
    }
    let mut combined_ungapped_hits = Vec::with_capacity(x_frame_capacity(records));
    for mut frame in x_frames(units, lists) {
        if combined_ungapped_hits.is_empty() {
            x_merge_one_frame(&mut frame, free, inp, &mut combined_ungapped_hits);
        } else {
            frame_hits.clear();
            x_merge_one_frame(&mut frame, free, inp, frame_hits);
            x_merge_frame(&mut combined_ungapped_hits, frame_hits);
        }
    }
    x_mapped::x_keep_small(frame_hits, X_KEPT_BELOW);
    combined_ungapped_hits
}

/// The list of one subject frame in `frame_hits`, which is empty: its chunks' k-way merges,
/// converted, and the chunks put together. With `free` the units' lists of a chunk are freed when it
/// is merged.
fn x_merge_one_frame<R: XRecord>(
    frame: &mut XFrameUnits<'_, R>,
    free: bool,
    inp: &XSubject<'_>,
    frame_hits: &mut Vec<UngappedHit>,
) {
    debug_assert!(frame_hits.is_empty());
    let unit = XExpand::new(frame.units[0].f, inp);
    frame_hits.reserve_exact(x_frame_capacity(frame.records));
    let mut lists = &mut *frame.lists;
    // A chunk without an init HSP, or without units, adds nothing to the frame's list.
    for units in frame.units.chunk_by(|a, b| a.k == b.k) {
        let (own, rest) = lists.split_at_mut(units.len());
        lists = rest;
        let records = x_records(own);
        if records == 0 {
            continue;
        }
        let chunk = &units[0].chunk;
        // The first chunk's list is made in the frame's list.
        let first = frame_hits.is_empty();
        let exact = if first {
            std::mem::take(frame_hits)
        } else {
            Vec::with_capacity(x_frame_capacity(records))
        };
        let mut hits = convert_init_hsps_unsorted::<false>(
            XKway::new(own, &unit),
            inp.contexts,
            inp.s_frames,
            exact,
        );
        if free {
            own.fill_with(Vec::new);
        }
        x_sort_k1_runs(&mut hits);
        adjust_tblastx_chunk_subject_offsets(&mut hits, chunk.offset);
        if first {
            *frame_hits = hits;
        } else {
            merge_tblastx_subject_chunk_hits(frame_hits, hits, chunk.offset, chunk.overlap)
                .expect(TWO_HIT_CHUNK_MERGE_IS_DEFINED);
        }
        if inp.subject_besthit {
            frame_subject_besthit(frame_hits);
        }
    }
    // The frame's own sort before `x_merge_frame` (a no-op when sorted), here so that it runs with
    // the frame on the board.
    if !ungapped_hits_is_sorted_by_score_ncbi(frame_hits) {
        KM_FRAME_UNSORTED.fetch_add(1, AtomicOrdering::Relaxed);
        sort_ungapped_hits_by_score_ncbi(frame_hits);
    }
}

// No NCBI counterpart: counts; it does not change any value NCBI computes.
/// Counts a subject and its chunks.
pub(super) fn count_subject(frame_chunks: &XFrameChunks) {
    if on() {
        KM_SUBJECTS.fetch_add(1, AtomicOrdering::Relaxed);
        KM_CHUNKS.fetch_add(frame_chunks.chunks.len() as u64, AtomicOrdering::Relaxed);
    }
}

/// `XPairPar::merge_subject` with the switch on (the units sorted their lists).
pub(super) fn merge_subject(x_units: &mut XSubjectUnits, inp: &XSubject<'_>) -> Vec<UngappedHit> {
    let t_merge = timing().then(Instant::now);
    let XSubjectUnits {
        frame_chunks: _,
        units,
        outputs,
        frame_hits,
    } = x_units;
    let combined = match outputs {
        XUnitOutputs::Full(lists) => x_merge(units, lists, frame_hits, inp),
        XUnitOutputs::Compact(records) => x_merge(units, records, frame_hits, inp),
    };
    add_ns(&NS_MERGE, t_merge);
    combined
}

/// The summary lines of the switch (printed by `x_pair_par::print_summary`).
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(super) fn print_summary() {
    let load = |c: &AtomicU64| c.load(AtomicOrdering::Relaxed);
    if on() && std::env::var_os("LOSAT_X_STATS").is_some() {
        crate::report::ostream::diag_line!(
            "[X_STATS] TBXKMERGE subjects={} chunks={} tie_runs={} k1_fallback={} frame_unsorted={}",
            load(&KM_SUBJECTS),
            load(&KM_CHUNKS),
            load(&KM_TIE_RUNS),
            load(&KM_K1_FALLBACK),
            load(&KM_FRAME_UNSORTED)
        );
    }
}

#[cfg(test)]
#[path = "x_kmerge_tests.rs"]
mod tests;
