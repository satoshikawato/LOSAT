//! The fence sentries that this thread's alignments met: traceback alignments of a sequence
//! decoded in ranges (EXPERIMENT LOSAT_X_BNTBRANGE), the re-evaluation's extension of their HSPs
//! over identical letters (`filtering::purge_endpoints`), and preliminary greedy alignments on a
//! window of the subject (`x_greedy_prelim`).
//!
//! No NCBI counterpart: NCBI's kernels set `fence_hit` for `Blast_TracebackFromHSPList`, which
//! breaks its loop, and the caller fetches the whole sequence and traces the HSP list again
//! (blast_traceback.c:516-520, 1651-1688). LOSAT's kernels return as before and count the fence
//! here; a caller compares the count before and after its call (`x_fenced`, `x_fence_count`).
//! Only a sequence decoded in ranges (`database::traceback_listed`, `traceback_subject::trace_record`)
//! and a preliminary window have fences; letters that the first one's buffer does not hold count as one
//! (`TracedLetters::around`). NCBI's extension (blast_hits.c:617-638) stops at the fence of its
//! partial fetch and sets no `fence_hit`; LOSAT counts that stop and drops the count where NCBI has
//! the same fence.
//!
//! After a fence a database's sequence is traced again on second ranges. The alignments meet no
//! fence there; only the extension over identical letters can leave them, and then the sequence is
//! decoded whole. A subject set's record is traced on the second ranges at once.
//! NCBI traces the query lists of a sequence in turn, those before the first fenced one on its
//! partial fetch alone: with several lists, an extension on the second ranges over an end of that
//! fetch's ranges (`x_walk_crosses`) counts as a fence too.

use std::cell::Cell;
use std::sync::atomic::{AtomicBool, Ordering};

thread_local! {
    static X_FENCE_HITS: Cell<u64> = const { Cell::new(0) };
}

/// This thread's alignment, or its HSP's extension, met a fence or letters that no piece holds.
#[cold]
#[inline(never)]
pub(crate) fn x_fence_met() {
    X_FENCE_HITS.with(|hits| hits.set(hits.get() + 1));
}

/// The fences this thread's tracebacks met so far, when `fenced` is the flag of a
/// sequence decoded in ranges (`None` otherwise: nothing to note).
pub(crate) fn x_fence_mark(fenced: Option<&AtomicBool>) -> Option<u64> {
    fenced.map(|_| X_FENCE_HITS.with(Cell::get))
}

/// Sets `fenced` when this thread met a fence since `mark` (`x_fence_mark`): the call between
/// them read a fence of the sequence, and the sequence must be traced again on more of its
/// letters.
pub(crate) fn x_fence_note(fenced: Option<&AtomicBool>, mark: Option<u64>) {
    if x_fence_since(mark) {
        x_fence_set(fenced);
    }
}

/// Whether this thread met a fence since `mark` (`x_fence_mark`).
pub(crate) fn x_fence_since(mark: Option<u64>) -> bool {
    mark.is_some_and(|mark| X_FENCE_HITS.with(Cell::get) != mark)
}

/// Marks the sequence of `fenced`: an alignment that its traceback needs met a fence.
pub(crate) fn x_fence_set(fenced: Option<&AtomicBool>) {
    if let Some(fenced) = fenced {
        fenced.store(true, Ordering::Relaxed);
    }
}

/// No NCBI counterpart: whether the re-evaluation's extension of an HSP from the subject span
/// `before` to `after` (`[from, to)`) passed an end of one of `ranges` (sorted and disjoint:
/// `database::x_partial_ranges`), where a sequence decoded in them has a fence that would have
/// stopped it: the letter before a range, or the one after it, is in `after` and outside `before`.
pub(crate) fn x_walk_crosses(
    ranges: &[(usize, usize)],
    before: (usize, usize),
    after: (usize, usize),
) -> bool {
    if ranges.is_empty() || (after.0 >= before.0 && after.1 <= before.1) {
        return false;
    }
    let start = ranges.partition_point(|range| range.0 <= after.0);
    let end = ranges.partition_point(|range| range.1 < before.1);
    ranges.get(start).is_some_and(|range| range.0 <= before.0)
        || ranges.get(end).is_some_and(|range| range.1 < after.1)
}

/// Whether the sequence of `fenced` met a fence: its traceback stops (`x_fence_note`).
pub(crate) fn x_fenced(fenced: Option<&AtomicBool>) -> bool {
    fenced.is_some_and(|fenced| fenced.load(Ordering::Relaxed))
}

/// The fences this thread's alignments met so far; a caller that reads it before and after a call
/// on a window knows whether the call stopped at a fence.
pub(crate) fn x_fence_count() -> u64 {
    X_FENCE_HITS.with(Cell::get)
}
