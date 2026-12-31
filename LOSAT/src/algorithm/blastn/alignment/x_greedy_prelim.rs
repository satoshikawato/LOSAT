//! No NCBI counterpart: the preliminary (score-only) greedy gapped alignment of megablast run on
//! the packed ncbi2na subject widened to one base per byte, with `compressed_subject` off, so
//! that the uncompressed scans of `BLAST_GreedyAlign` serve the preliminary stage too. A
//! score-only call on those bytes runs `x_greedy_fused`, and `x_greedy_row` only where the fused
//! loop declines the call.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4019-4025
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2786-2794,2833-2834
//! NCBI runs the preliminary greedy alignment on the compressed subject (`rem` = `s_off % 4` to the
//! right, 0 to the left) and the traceback on the uncompressed one (`rem` = 4). LOSAT gives the
//! preliminary call the uncompressed form too, and has no packed form of the call (it was checked
//! against the packed form when the copy was introduced and deleted at graduation, switch-tidy D2):
//! byte `i` of the copy is the base that `NCBI2NA_UNPACK_BASE` takes from the packed byte at index
//! `i` divided by 4 (rounded down), at position 3 minus the remainder of `i` divided by 4: the base
//! the compressed scan reads. The scan predicate is the same (a query byte `>= 4` never matches, a
//! byte below 4 matches iff it equals the base); the copy holds only 0..3, so it never reports a
//! fence, and the compressed scan has none. To the right the call starts at base `s_off` of the
//! chunk (the chunk starts at a multiple of 4, `next_chunk` in `run.rs`), to the left it reads base
//! `s_off - 1 - i` of the whole chunk slice. The traceback blocks and `reduce_gaps`, which read
//! subject bytes, run only with `do_traceback`, which is false here.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:516-520,701-705,1651-1684
//! A call widens only the bases around its ungapped hit (`X_WINDOW_MARGIN` on each side, into
//! the worker's `GreedyAlignScratch::x_window`), with NCBI's fence sentry before and after them
//! where the window does not reach an end of the chunk, as NCBI's partial fetch places it
//! (seqdbvol.cpp:1565-1595, `x_nucleotide_blastna_ranges`); the next call of the same chunk on
//! that worker reads the same window when its hit and margins lie inside it (a chunk shorter than
//! the margins is widened once per worker). The scans test the sentry where a slide stops
//! (greedy_align.c), so a call that does not meet it read only bases of the window, the same bytes
//! as the chunk's whole copy holds, at the same offsets less the window's start, and its result is
//! the whole copy's. No state of the scans starts past a sentry without one meeting it: a slide
//! that starts at the sentry reads it, and an affine deletion run, which passes subject bases
//! without reading them, reaches the sentry's offset or beyond only in states the X-drop test drops
//! (each further base lowers the run's score by the extension cost while the best score does not
//! fall); with no sentry on a side, that side's length is the whole copy's. A call that meets it
//! returns no result (as NCBI's traceback stops and restores its input HSP list) and runs again on
//! the one-byte copy of the whole chunk (`XPrelimChunkCopy`), made on the chunk's first such call
//! and shared by every call of that chunk, from the `max_dist` it started with (the fenced call may
//! have doubled it). `max_dist` is sized by the chunk's length in both calls
//! (`greedy_gapped_alignment_internal`). The aligner reads the subject only below the chunk's
//! length (`SeqPointer::right_of`, `left_of`), so the copy of the chunk gives the result of a copy
//! that runs on to the subject's end.
//!
//! With LOSAT_X_BNMAPPED (`blast_engine/run.rs` `x_bn_mapped`) the copy is one of BLASTN's large
//! per-subject buffers that `utils/x_mapped.rs` keeps: from 1 MiB on with 64-bit glibc it is a
//! buffer of the pool `X_BYTES` (an idle one with its pages resident, or one glibc maps), and it
//! is given to the pool when the chunk's gapped stage drops it, instead of leaving its space in
//! the arena of the thread that made it: `XPool::give` keeps it while the bytes it touched are
//! within the pool's idle bound (`LOSAT_X_POOLIDLE`; older idle buffers past the bound are freed)
//! and frees it at once otherwise (with `LOSAT_X_POOLIDLE=0`, every one). Its bytes are written
//! whole before they are read (`x_unpack_ncbi2na_into`, no zero pass), so what a pooled buffer
//! held before is never read.
//! With `=0`, below 1 MiB and with other allocators it is a `Vec` of its bytes, freed when dropped.

use super::greedy::{greedy_gapped_alignment_internal, GreedyAlignScratch, FENCE_SENTRY};
use super::x_fence;
use super::{ContextQuery, SeqPointer};
use crate::core::blast_encoding::COMPRESSION_RATIO;
use crate::utils::x_mapped::XPool;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

/// No NCBI counterpart: the bases on each side of its ungapped hit that a preliminary call's
/// window holds. A size, not a threshold: a call that reads past it meets a fence and runs again
/// on the whole chunk (module doc), so the result does not depend on it.
const X_WINDOW_MARGIN: usize = 1024;

/// No NCBI counterpart: the last number given to an `XPrelimSubject` that made a window, so that
/// a worker's window names the subject it holds.
static X_LAST_SUBJECT: AtomicU64 = AtomicU64::new(0);

/// No NCBI counterpart: a worker's window (`XPrelimSubject::score_only`): bases `from..to` of the
/// chunk that starts at base `chunk_offset` of subject number `subject` (0: none), one per byte,
/// at `bytes[lead..lead + to - from]`, between fence sentries; `len` bytes in all. `bytes` only
/// grows; bytes past `len` are left from earlier windows. The subject and the chunk's offset fix
/// the chunk's length (both callers pass the chunk's `length`), so they fix where the sentries
/// stand.
#[derive(Default)]
pub(crate) struct XPrelimWindow {
    bytes: Vec<u8>,
    subject: u64,
    chunk_offset: usize,
    from: usize,
    to: usize,
    lead: usize,
    len: usize,
}

/// The four bases of each packed byte, first base first.
const X_UNPACKED: [[u8; COMPRESSION_RATIO]; 256] = {
    let mut table = [[0u8; COMPRESSION_RATIO]; 256];
    let mut byte = 0usize;
    while byte < 256 {
        let b = byte as u8;
        table[byte] = [(b >> 6) & 3, (b >> 4) & 3, (b >> 2) & 3, b & 3];
        byte += 1;
    }
    table
};

/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_util.h:52-55
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/greedy_align.c:365-368
/// Makes `unpacked` hold the first `len` bases of `packed` (what it held is dropped): byte `i` is
/// the base that `NCBI2NA_UNPACK_BASE` takes from the packed byte at index `i` divided by 4
/// (rounded down), at position 3 minus the remainder of `i` divided by 4 (the remainder count in
/// the last packed byte is not a base and is not copied). The four bases of each packed byte are
/// written into the buffer's room for `4 * ceil(len / 4)` bytes (the caller's reserve; with less
/// room it panics), which is not zeroed first, then the buffer is cut to `len`.
fn x_unpack_ncbi2na_into(unpacked: &mut Vec<u8>, packed: &[u8], len: usize) {
    let bytes = len.div_ceil(COMPRESSION_RATIO);
    let need = bytes * COMPRESSION_RATIO;
    assert!(
        packed.len() >= bytes,
        "packed subject shorter than its length"
    );
    unpacked.clear();
    for (bases, &byte) in unpacked.spare_capacity_mut()[..need]
        .chunks_exact_mut(COMPRESSION_RATIO)
        .zip(&packed[..bytes])
    {
        for (base, &b) in bases.iter_mut().zip(&X_UNPACKED[byte as usize]) {
            base.write(b);
        }
    }
    // SAFETY: `unpacked` is empty, so its spare room starts at index 0, and the loop wrote every
    // one of its first `need` bytes: `[..need]` (a slice of the room, which panics without
    // `need` bytes of room) is `bytes` chunks of 4, each zipped with one of the `bytes` packed
    // bytes (`packed[..bytes]`, checked above) and written whole from its 4-base row.
    unsafe { unpacked.set_len(need) };
    unpacked.truncate(len);
}

/// No NCBI counterpart: one chunk's packed bases, from the chunk's first byte (the bytes its search
/// holds, `SubjectChunk::packed_range`), and their one-byte copy (`XPrelimSubject::chunk`), made on
/// the chunk's first score-only call that meets a fence and shared by every call of that chunk: the
/// owner's loop, its look-ahead helpers and its query group tasks on the pool (each with a scratch
/// of its own). It belongs to the chunk's gapped stage (`prelim_subject::chunk_hsp_list`) and ends
/// with it. With a pool (LOSAT_X_BNMAPPED: `X_BYTES`; module doc) the copy's buffer is reserved from
/// it (`XPool::reserve`: from 1 MiB on an idle buffer of the pool, or one glibc maps) and given back
/// to it when the copy is dropped, after every call that borrowed it ended; without one it is a
/// `Vec` of exactly its bytes, freed when dropped.
pub(crate) struct XPrelimChunkCopy<'c> {
    packed: &'c [u8],
    copy: OnceLock<Vec<u8>>,
    pool: Option<&'static XPool<u8>>,
}

impl<'c> XPrelimChunkCopy<'c> {
    /// The chunk whose packed bases from its first byte are `packed`; its copy, not made yet, takes
    /// its buffer from `pool` and gives it back when it is dropped (`None`: a `Vec` of its bytes).
    pub(crate) fn new(packed: &'c [u8], pool: Option<&'static XPool<u8>>) -> Self {
        Self {
            packed,
            copy: OnceLock::new(),
            pool,
        }
    }

    /// The copy of the chunk's first `len` bases, made on the first call (later calls return it as
    /// it is).
    fn x_made(&self, len: usize) -> &[u8] {
        self.copy.get_or_init(|| {
            let need = len.div_ceil(COMPRESSION_RATIO) * COMPRESSION_RATIO;
            let mut unpacked = Vec::new();
            match self.pool {
                Some(pool) => pool.reserve(&mut unpacked, need),
                None => unpacked.reserve_exact(need),
            }
            x_unpack_ncbi2na_into(&mut unpacked, self.packed, len);
            unpacked
        })
    }
}

impl Drop for XPrelimChunkCopy<'_> {
    /// Gives the copy, if one was made, to the pool (`XPool::give`): with 64-bit glibc a buffer of
    /// 1 MiB or more is kept while the bytes it touched are within the pool's idle bound
    /// (`LOSAT_X_POOLIDLE`) and freed at once otherwise (with `LOSAT_X_POOLIDLE=0`, every one); a
    /// buffer below 1 MiB, or any buffer elsewhere, stays as it is, to be freed here.
    fn drop(&mut self) {
        if let (Some(pool), Some(mut copy)) = (self.pool, self.copy.take()) {
            pool.give(&mut copy);
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
/// One subject's preliminary greedy calls: windows of a chunk of its packed sequence
/// (`score_only`) and the one-byte copy of a chunk (`XPrelimChunkCopy`), made on the chunk's
/// first call that meets a fence; the chunk's bytes are the chunk's (`XPrelimChunkCopy`). Off
/// unless this is the preliminary stage of a search that uses the greedy aligner. No NCBI
/// counterpart for the windows and the copy: NCBI reads the packed bytes.
pub(crate) struct XPrelimSubject {
    enabled: bool,
    number: OnceLock<u64>,
}

impl XPrelimSubject {
    /// `greedy_prelim`: the preliminary stage of a search that uses the greedy aligner.
    pub(crate) fn new(greedy_prelim: bool) -> Self {
        Self {
            enabled: greedy_prelim,
            number: OnceLock::new(),
        }
    }

    /// The copy of the chunk `chunk` that starts at base `chunk_offset` (a multiple of 4) and has
    /// `subject_len` bases: the bases of its packed bytes up to `subject_len`, made on the first
    /// call. `None` when the copy is off.
    fn chunk<'c>(
        &self,
        chunk: &'c XPrelimChunkCopy<'_>,
        chunk_offset: usize,
        subject_len: usize,
    ) -> Option<&'c [u8]> {
        if !self.enabled {
            return None;
        }
        debug_assert_eq!(chunk_offset % COMPRESSION_RATIO, 0);
        let unpacked = chunk.x_made(subject_len);
        debug_assert_eq!(unpacked.len(), subject_len, "one copy per chunk");
        Some(unpacked)
    }

    /// Writes bases `from..to` of the chunk `chunk` that starts at base `chunk_offset` (a
    /// multiple of 4, as `from` is; `to <= subject_len`, the chunk's length) into `window`, one per
    /// byte, after `FENCE_SENTRY` when `from > 0` and followed by it when `to < subject_len`.
    fn x_fill_window(
        &self,
        window: &mut XPrelimWindow,
        chunk: &XPrelimChunkCopy<'_>,
        chunk_offset: usize,
        from: usize,
        to: usize,
        subject_len: usize,
    ) {
        debug_assert_eq!(chunk_offset % COMPRESSION_RATIO, 0);
        debug_assert_eq!(from % COMPRESSION_RATIO, 0);
        let lead = usize::from(from > 0);
        let first = from / COMPRESSION_RATIO;
        let bytes = (to - from).div_ceil(COMPRESSION_RATIO);
        let needed = lead + bytes * COMPRESSION_RATIO + 1;
        if window.bytes.len() < needed {
            window.bytes.resize(needed, 0);
        }
        if lead == 1 {
            window.bytes[0] = FENCE_SENTRY;
        }
        for (bases, &byte) in window.bytes[lead..lead + bytes * COMPRESSION_RATIO]
            .chunks_exact_mut(COMPRESSION_RATIO)
            .zip(&chunk.packed[first..first + bytes])
        {
            bases.copy_from_slice(&X_UNPACKED[byte as usize]);
        }
        let mut len = lead + (to - from);
        if to < subject_len {
            window.bytes[len] = FENCE_SENTRY;
            len += 1;
        }
        window.subject = *self
            .number
            .get_or_init(|| X_LAST_SUBJECT.fetch_add(1, Ordering::Relaxed) + 1);
        window.chunk_offset = chunk_offset;
        window.from = from;
        window.to = to;
        window.lead = lead;
        window.len = len;
    }

    /// The preliminary greedy alignment (`x_greedy_gapped_alignment_score_only`) seeded at
    /// `(q_off, s_off)` of the chunk that starts at base `chunk_offset` (a multiple of 4) and has
    /// `subject_len` bases, for the ungapped hit at `hit` (subject offsets of the chunk): first on
    /// a window that holds the hit and `X_WINDOW_MARGIN` bases on each side, again on the copy of
    /// the whole chunk, `chunk_copy` (the chunk's), when that call meets a fence (module doc).
    /// Subject offsets of the result are offsets of the chunk; query offsets are NCBI's `Int4`
    /// offsets in the context `query`, as `q_off` is (`greedy_gapped_alignment_internal`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn score_only(
        &self,
        chunk_copy: &XPrelimChunkCopy<'_>,
        chunk_offset: usize,
        subject_len: usize,
        hit: (usize, usize),
        query: ContextQuery<'_>,
        q_off: i32,
        s_off: usize,
        reward: i32,
        penalty: i32,
        gap_open: i32,
        gap_extend: i32,
        x_drop: i32,
        scratch: &mut GreedyAlignScratch,
    ) -> Option<GreedyPrelim> {
        assert!(
            self.enabled,
            "a score-only greedy call runs only in the preliminary stage of a greedy search"
        );
        // Not reached: NCBI's seed is the middle of its ungapped hit (blast_gapalign.c:4012-4017),
        // and every word that is scanned starts inside the chunk: a soft range ends less than a
        // word past the last letter, or the search is refused
        // (`blastinput::db_mask::first_past_scan`). The window below holds `s_off` only inside the
        // chunk; a test build stops here rather than drop the hit without a word.
        debug_assert!(
            s_off < subject_len,
            "a greedy seed past the subject's end ({s_off} >= {subject_len})"
        );
        if s_off >= subject_len {
            return None;
        }
        let from = hit.0.min(s_off).saturating_sub(X_WINDOW_MARGIN) & !(COMPRESSION_RATIO - 1);
        let to = (hit.1.max(s_off + 1) + X_WINDOW_MARGIN).min(subject_len);
        let mut window = std::mem::take(&mut scratch.x_window);
        let held = self.number.get().is_some_and(|&n| n == window.subject)
            && window.chunk_offset == chunk_offset
            && window.from <= from
            && to <= window.to;
        if !held {
            self.x_fill_window(&mut window, chunk_copy, chunk_offset, from, to, subject_len);
        }
        let max_dist = scratch.max_dist;
        let fences = x_fence::x_fence_count();
        let core = greedy_gapped_alignment_internal(
            query,
            SeqPointer {
                buf: &window.bytes[..window.len],
                start: 0,
                len: window.len as i32,
            },
            subject_len,
            q_off,
            (s_off - window.from + window.lead) as i32,
            reward,
            penalty,
            gap_open,
            gap_extend,
            x_drop,
            scratch,
            false,
        );
        let shift = window.from - window.lead;
        scratch.x_window = window;
        if x_fence::x_fence_count() == fences {
            return x_score_only_result(core, shift);
        }
        scratch.max_dist = max_dist;
        x_greedy_gapped_alignment_score_only(
            self.chunk(chunk_copy, chunk_offset, subject_len)
                .expect("the copy is on wherever a score-only greedy call runs"),
            query,
            subject_len,
            q_off,
            s_off,
            reward,
            penalty,
            gap_open,
            gap_extend,
            x_drop,
            scratch,
        )
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2762-2794
/// The preliminary greedy alignment (the call at blast_gapalign.c:4019-4025), on the one-byte
/// copy of the chunk (`XPrelimSubject::chunk`, or any copy of the subject from the chunk's start:
/// the call reads its first `subject_len` bytes) with `compressed_subject` false (module doc:
/// same result as the packed call). LOSAT has no packed form of this call. `score_only` runs it
/// on a window first.
#[allow(clippy::too_many_arguments)]
pub fn x_greedy_gapped_alignment_score_only(
    subject_unpacked: &[u8],
    query: ContextQuery<'_>,
    subject_len: usize,
    q_off: i32,
    s_off: usize,
    reward: i32,
    penalty: i32,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    scratch: &mut GreedyAlignScratch,
) -> Option<GreedyPrelim> {
    let core = greedy_gapped_alignment_internal(
        query,
        SeqPointer {
            buf: subject_unpacked,
            start: 0,
            len: subject_len as i32,
        },
        subject_len,
        q_off,
        s_off as i32,
        reward,
        penalty,
        gap_open,
        gap_extend,
        x_drop,
        scratch,
        false,
    );
    x_score_only_result(core, 0)
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2539-2569
/// (s_BlastGreedyGapAlignStructFill: query_start/stop, subject_start/stop, score)
/// What a preliminary greedy alignment gives (`s_BlastGreedyGapAlignStructFill`): its query start
/// and end, subject start and end, score, and the query and subject offsets of NCBI's estimate of
/// its best start (`greedy_query_seed_start`, `greedy_subject_seed_start`). The query offsets are
/// NCBI's `Int4` offsets in the context, outside it where the alignment is; the subject offsets
/// are offsets of the chunk.
pub(crate) type GreedyPrelim = (i32, i32, usize, usize, i32, i32, usize);

/// The result of a score-only call whose subject bytes start `shift` bases into the chunk (a
/// window's start less its sentry, 0 for the whole copy), in offsets of the chunk. A window call
/// that did not meet a fence starts at or after the window's first base, so the shift never
/// turns a negative start into a valid one.
fn x_score_only_result(
    core: Option<super::greedy::GreedyGappedCore>,
    shift: usize,
) -> Option<GreedyPrelim> {
    let core = core?;
    if core.s_start < 0 {
        return None;
    }
    Some((
        core.q_start,
        core.q_end,
        core.s_start as usize + shift,
        core.s_end as usize + shift,
        core.score,
        core.q_seed_start,
        core.s_seed_start as usize + shift,
    ))
}

#[cfg(test)]
#[path = "x_greedy_prelim_tests.rs"]
mod tests;
