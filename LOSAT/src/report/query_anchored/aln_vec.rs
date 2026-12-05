//! NCBI's `CAlnMap` and `CAlnVec` (`c++/src/objtools/alnmgr/alnmap.cpp`, `c++/src/objtools/alnmgr/alnvec.cpp`) over the merged
//! Dense-seg of a query's section (`aln_mix::merge`), as the query-anchored reports read it:
//! the anchor (`SetAnchor`), the alignment coordinates of the segments and of each row
//! (`GetAlnStart`, `GetAlnStop`, `GetSeqAlnRange`, `GetSeqStart`, `GetSeqStop`),
//! `GetAlnPosFromSeqPos` with `eBackwards` and `try_reverse_dir` (the masks, `x_FillLocList`)
//! and `GetWholeAlnSeqString` with its insertions and per-line coordinates.
//!
//! A row is on the plus or the minus strand and has a width of 1, or of 3 (a TBLASTN subject's
//! nucleotides, translated: `GetSeqString`, `TranslateNAToAA`); `aln_mix` module doc.

use std::collections::VecDeque;
use std::io;

use super::{Denseg, SeqKey, Sequences, DENSEG_GAP, DENSEG_WIDE};
use crate::core::subject_pos::AlignRow;

/// Sentinel in [`RowString::lefts`] / [`RowString::rights`] for a subject row's `-1` (`u64::MAX`).
const SCREEN_NONE: u32 = u32::MAX;

/// Sentinel in [`RowString::lefts`], [`RowString::rights`], and [`RowString::inserts`] when a
/// subject coordinate does not fit in `< SCREEN_WIDE` relative to `RowString::base`; the full
/// 64-bit position is stored in FIFO order in [`WideRowCoords`].
const SCREEN_WIDE: u32 = u32::MAX - 1;

/// Full 64-bit overflow queues for a [`RowString`] whose subject coordinates span `>= 2^32 - 1`
/// from `RowString::base`. Never allocated on ordinary inputs.
#[derive(Default)]
struct WideRowCoords {
    lefts: VecDeque<u64>,
    rights: VecDeque<u64>,
    inserts: VecDeque<u64>,
}

#[derive(Clone, Copy)]
enum WideSlot {
    Left,
    Right,
    Insert,
}

/// Encodes a 64-bit screen position `val` for row `row` into a `u32` relative to `base`, pushing
/// to `wide` only when a subject position lies outside `base..base + SCREEN_WIDE`.
#[inline(always)]
fn encode_screen_pos(
    row: usize,
    base: u64,
    val: u64,
    wide: &mut Option<Box<WideRowCoords>>,
    slot: WideSlot,
) -> u32 {
    if row == 0 || (base == 0 && val.wrapping_add(1) <= u64::from(SCREEN_WIDE)) {
        val as u32
    } else {
        encode_screen_pos_shifted(base, val, wide, slot)
    }
}

#[cold]
#[inline(never)]
fn encode_screen_pos_shifted(
    base: u64,
    val: u64,
    wide: &mut Option<Box<WideRowCoords>>,
    slot: WideSlot,
) -> u32 {
    if val == u64::MAX {
        SCREEN_NONE
    } else {
        let delta = val.wrapping_sub(base);
        if val >= base && delta < u64::from(SCREEN_WIDE) {
            delta as u32
        } else {
            push_wide_coord(wide, slot, val);
            SCREEN_WIDE
        }
    }
}

#[cold]
#[inline(never)]
fn push_wide_coord(wide: &mut Option<Box<WideRowCoords>>, slot: WideSlot, val: u64) {
    let w = wide.get_or_insert_with(Default::default);
    match slot {
        WideSlot::Left => w.lefts.push_back(val),
        WideSlot::Right => w.rights.push_back(val),
        WideSlot::Insert => w.inserts.push_back(val),
    }
}

/// Sink for per-line `(left, right)` screen coordinates emitted by `AlnMap::aln_seq_string`.
trait ScreenSink {
    fn emit(&mut self, left: u64, right: u64);
    fn emit_repeat(&mut self, left: u64, right: u64, count: usize);
}

struct RowScreens<'a> {
    row: usize,
    base: u64,
    lefts: &'a mut VecDeque<u32>,
    rights: &'a mut VecDeque<u32>,
    wide: &'a mut Option<Box<WideRowCoords>>,
}

impl ScreenSink for RowScreens<'_> {
    #[inline(always)]
    fn emit(&mut self, left: u64, right: u64) {
        self.lefts.push_back(encode_screen_pos(
            self.row,
            self.base,
            left,
            self.wide,
            WideSlot::Left,
        ));
        self.rights.push_back(encode_screen_pos(
            self.row,
            self.base,
            right,
            self.wide,
            WideSlot::Right,
        ));
    }

    #[inline(always)]
    fn emit_repeat(&mut self, left: u64, right: u64, count: usize) {
        if count == 0 {
            return;
        }
        let enc_l = encode_screen_pos(self.row, self.base, left, self.wide, WideSlot::Left);
        let enc_r = encode_screen_pos(self.row, self.base, right, self.wide, WideSlot::Right);
        if self.row == 0 || (enc_l != SCREEN_WIDE && enc_r != SCREEN_WIDE) {
            let new_l = self.lefts.len() + count;
            self.lefts.resize(new_l, enc_l);
            let new_r = self.rights.len() + count;
            self.rights.resize(new_r, enc_r);
        } else {
            self.lefts.push_back(enc_l);
            self.rights.push_back(enc_r);
            for _ in 1..count {
                self.emit(left, right);
            }
        }
    }
}

struct FnScreenSink<F>(F);

impl<F: FnMut(u64, u64)> ScreenSink for FnScreenSink<F> {
    #[inline(always)]
    fn emit(&mut self, left: u64, right: u64) {
        (self.0)(left, right);
    }

    #[inline(always)]
    fn emit_repeat(&mut self, left: u64, right: u64, count: usize) {
        for _ in 0..count {
            (self.0)(left, right);
        }
    }
}

/// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:321-325
#[derive(Clone, Copy)]
struct SegWithOffset {
    aln_seg: i32,
    offset: i32,
}

/// The CAlnMap of a Dense-seg (`ds`: a section's merged one, or one HSP's in outfmt 0,
/// `super::HspAlnVec`), with the anchor when set, in the vectors `b` (`MapBuffers`).
pub(crate) struct AlnMap<'d> {
    ds: &'d Denseg,
    num_rows: usize,
    num_segs: usize,
    anchor: Option<usize>,
    b: &'d mut MapBuffers,
}

/// The vectors of an `AlnMap`, which the caller keeps from map to map to reuse them
/// (`AlnMap::new_in`: outfmt 0 makes one map per HSP, `super::HspAlnVec`; the query-anchored
/// section one per group of frames). No NCBI counterpart: NCBI makes a new `CAlnVec` per HSP
/// (showalign.cpp:1857-1860).
#[derive(Default)]
pub(crate) struct MapBuffers {
    /// `m_AlnSegIdx`: the raw segment of each alignment segment (anchored).
    aln_seg_idx: Vec<usize>,
    /// `m_NumSegWithOffsets`: the alignment segment of each raw segment (anchored).
    num_seg_with_offsets: Vec<SegWithOffset>,
    /// `m_AlnStarts`.
    aln_starts: Vec<u32>,
    /// `x_GetSeqLeftSeg` and `x_GetSeqRightSeg` of each row (raw segments).
    left_segs: Vec<usize>,
    right_segs: Vec<usize>,
}

/// What `GetWholeAlnSeqString` makes besides the per-line coordinates when asked for it
/// (`AlnMap::aln_seq_string`): the row's letters (`buffer`, read by `GetSeqString` from
/// `sequences`) and, in an anchored map, its insertions (`insert_aln_starts`, `insert_starts` and
/// `insert_lens`: `RowString::inserts`).
struct Letters<'a> {
    sequences: &'a dyn Sequences,
    buffer: &'a mut Vec<u8>,
    base: u64,
    inserts: &'a mut VecDeque<(u32, u32, u32)>,
    wide: &'a mut Option<Box<WideRowCoords>>,
}

/// The letters, insertions and per-line coordinates of one row (`GetWholeAlnSeqString`).
pub(crate) struct RowString {
    pub(crate) buffer: Vec<u8>,
    /// 64-bit base position subtracted from subject-row entries of `inserts`, `lefts`, `rights`
    /// (`0` for row 0, the query).
    pub(crate) base: u64,
    /// `insert_aln_starts`, `insert_starts` (relative to `base`, or `SCREEN_WIDE` in `wide`) and
    /// `insert_lens`: each insertion's alignment position (the anchor's columns before it), its
    /// first letter and its length.
    pub(crate) inserts: VecDeque<(u32, u32, u32)>,
    /// `scrn_lefts` and `scrn_rights`: the row's first and last position on each line, stored as
    /// `u32` offsets relative to `base` (`SCREEN_NONE` is `-1`, `SCREEN_WIDE` is stored in
    /// `wide`).
    pub(crate) lefts: VecDeque<u32>,
    pub(crate) rights: VecDeque<u32>,
    /// Overflow 64-bit coordinates for rows whose subject span reaches `2^32 - 1` or more.
    wide: Option<Box<WideRowCoords>>,
}

impl RowString {
    /// Decodes the current line's left coordinate without removing it.
    #[inline(always)]
    pub(crate) fn front_left(&self, row: usize) -> Option<u64> {
        let &rel = self.lefts.front()?;
        Some(self.decode_coord(row, rel, WideSlot::Left))
    }

    /// Decodes the current line's right coordinate without removing it.
    #[inline(always)]
    pub(crate) fn front_right(&self, row: usize) -> Option<u64> {
        let &rel = self.rights.front()?;
        Some(self.decode_coord(row, rel, WideSlot::Right))
    }

    /// Removes the current line's left and right coordinates.
    #[inline(always)]
    pub(crate) fn pop_line(&mut self, row: usize) {
        // Fast path: when no overflow coordinate was recorded (every ordinary input), discard
        // the `pop_front` values so LLVM does not load the `VecDeque` buffers on empty rows.
        if self.wide.is_none() {
            let _ = self.lefts.pop_front();
            let _ = self.rights.pop_front();
            return;
        }
        self.pop_wide_line(row);
    }

    #[cold]
    #[inline(never)]
    fn pop_wide_line(&mut self, row: usize) {
        let left = self.lefts.pop_front();
        let right = self.rights.pop_front();
        if row > 0 {
            if let Some(wide) = self.wide.as_mut() {
                if left == Some(SCREEN_WIDE) {
                    wide.lefts.pop_front();
                }
                if right == Some(SCREEN_WIDE) {
                    wide.rights.pop_front();
                }
            }
        }
    }

    /// Pops the next insertion if its alignment position is `< line_aln_stop`, returning
    /// `(aln_pos, full_seq_start, insert_len)`.
    #[inline(always)]
    pub(crate) fn pop_insert_before(
        &mut self,
        row: usize,
        line_aln_stop: i64,
    ) -> Option<(u32, u64, u32)> {
        let &(aln, rel, insert_len) = self.inserts.front()?;
        if i64::from(aln as i32) >= line_aln_stop {
            return None;
        }
        self.inserts.pop_front();
        let seq_start = if row == 0 {
            u64::from(rel)
        } else if rel == SCREEN_WIDE {
            self.pop_wide_insert()
        } else {
            self.base + u64::from(rel)
        };
        Some((aln, seq_start, insert_len))
    }

    #[cold]
    #[inline(never)]
    fn pop_wide_insert(&mut self) -> u64 {
        self.wide
            .as_mut()
            .and_then(|w| w.inserts.pop_front())
            .expect("wide insert position recorded")
    }

    #[inline(always)]
    fn decode_coord(&self, row: usize, rel: u32, slot: WideSlot) -> u64 {
        if row == 0 {
            u64::from(rel)
        } else if rel < SCREEN_WIDE {
            self.base + u64::from(rel)
        } else if rel == SCREEN_NONE {
            u64::MAX
        } else {
            self.decode_wide_coord(slot)
        }
    }

    #[cold]
    #[inline(never)]
    fn decode_wide_coord(&self, slot: WideSlot) -> u64 {
        let w = self.wide.as_deref().expect("wide screen position recorded");
        match slot {
            WideSlot::Left => w.lefts.front().copied(),
            WideSlot::Right => w.rights.front().copied(),
            WideSlot::Insert => w.inserts.front().copied(),
        }
        .expect("wide screen position recorded")
    }
}

impl<'d> AlnMap<'d> {
    /// `CAlnMap` of `ds` in the vectors `b`: no anchor (`x_CreateAlnStarts`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:49-60
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-755 (`x_GetSeqLeftSeg`,
    /// `x_GetSeqRightSeg`: the first and the last segment of the row with a start; "Invalid
    /// Dense-seg: Row ... contains gaps only." for a row of none, which `x_CreateDenseg` removed,
    /// and which an HSP's own Dense-seg does not have).
    /// A Dense-seg without segments is an internal error (the merge of an HSP makes at least one,
    /// as does every producer of an HSP's segments, `report::serial::seqalign`, and `GetAlnStop`
    /// would read `m_AlnStarts[-1]`).
    pub(crate) fn new_in(ds: &'d Denseg, b: &'d mut MapBuffers) -> Result<Self, &'static str> {
        let num_rows = ds.ids.len();
        let num_segs = ds.lens.len();
        if num_segs == 0 {
            return Err("a Dense-seg without segments");
        }
        b.aln_seg_idx.clear();
        b.num_seg_with_offsets.clear();
        b.aln_starts.clear();
        b.aln_starts.reserve(num_segs);
        let mut start = 0u32;
        let mut len = 0u32;
        for &seg_len in &ds.lens {
            start = start.wrapping_add(len);
            b.aln_starts.push(start);
            len = seg_len;
        }
        b.left_segs.clear();
        b.right_segs.clear();
        let starts = &ds.starts[..num_segs * num_rows];
        for row in 0..num_rows {
            let present = |seg: &usize| starts[seg * num_rows + row] != DENSEG_GAP;
            b.left_segs.push((0..num_segs).find(present).unwrap_or(0));
            b.right_segs
                .push((0..num_segs).rev().find(present).unwrap_or(0));
        }
        Ok(Self {
            ds,
            num_rows,
            num_segs,
            anchor: None,
            b,
        })
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:79-121
    /// (The query row, the anchor, has the letters of every query segment; NCBI's throw is an
    /// internal error here.)
    pub(crate) fn set_anchor(&mut self, anchor: usize) -> Result<(), &'static str> {
        self.b.aln_seg_idx.clear();
        self.b.aln_starts.clear();
        self.b.num_seg_with_offsets.clear();
        let (mut start, mut len, mut aln_seg, mut offset) = (0u32, 0u32, -1i32, 0i32);
        self.anchor = Some(anchor);
        for seg in 0..self.num_segs {
            if self.ds.starts[seg * self.num_rows + anchor] != DENSEG_GAP {
                aln_seg += 1;
                offset = 0;
                self.b.aln_seg_idx.push(seg);
                self.b
                    .num_seg_with_offsets
                    .push(SegWithOffset { aln_seg, offset: 0 });
                start = start.wrapping_add(len);
                self.b.aln_starts.push(start);
                len = self.ds.lens[seg];
            } else {
                offset += 1;
                self.b
                    .num_seg_with_offsets
                    .push(SegWithOffset { aln_seg, offset });
            }
        }
        if self.b.aln_seg_idx.is_empty() {
            return Err("no sequence on the anchor row");
        }
        Ok(())
    }

    pub(crate) fn num_rows(&self) -> usize {
        self.num_rows
    }

    pub(crate) fn seq_key(&self, row: usize) -> SeqKey {
        self.ds.ids[row]
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:559-581,599-603
    /// `GetWidth`.
    pub(crate) fn width(&self, row: usize) -> u32 {
        self.ds.widths.get(row).copied().unwrap_or(1)
    }

    /// `IsPositiveStrand`.
    pub(crate) fn is_positive_strand(&self, row: usize) -> bool {
        self.ds.plus[row]
    }

    /// `x_GetLen`: segment `seg`'s length in the row's letters.
    fn x_get_len(&self, row: usize, seg: usize) -> u32 {
        self.ds.lens[seg].wrapping_mul(self.width(row))
    }

    /// `GetNumSegs`.
    fn aln_num_segs(&self) -> usize {
        if self.anchor.is_some() {
            self.b.aln_seg_idx.len()
        } else {
            self.num_segs
        }
    }

    /// `x_GetRawSegFromSeg`.
    fn raw_seg_from_seg(&self, seg: usize) -> usize {
        if self.anchor.is_some() {
            self.b.aln_seg_idx[seg]
        } else {
            seg
        }
    }

    /// `x_GetSegFromRawSeg`.
    fn seg_from_raw_seg(&self, raw_seg: usize) -> SegWithOffset {
        if self.anchor.is_some() {
            self.b.num_seg_with_offsets[raw_seg]
        } else {
            SegWithOffset {
                aln_seg: raw_seg as i32,
                offset: 0,
            }
        }
    }

    #[inline(always)]
    fn raw_start(&self, row: usize, seg: usize) -> i64 {
        self.ds.raw_start(row, seg)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:481-498
    fn aln_start(&self, seg: usize) -> u32 {
        self.b.aln_starts[seg]
    }

    fn seg_aln_stop(&self, seg: usize) -> u32 {
        self.b.aln_starts[seg]
            .wrapping_add(self.ds.lens[self.raw_seg_from_seg(seg)])
            .wrapping_sub(1)
    }

    /// `GetAlnStop()`. There is a segment: `new` and `set_anchor` refuse a map of none.
    #[inline(always)]
    pub(crate) fn aln_stop(&self) -> u32 {
        self.seg_aln_stop(self.aln_num_segs() - 1)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-681
    /// `GetSeqStart` (the row's lowest position).
    #[inline]
    pub(crate) fn seq_start(&self, row: usize) -> u64 {
        let seg = if self.is_positive_strand(row) {
            self.b.left_segs[row]
        } else {
            self.b.right_segs[row]
        };
        self.raw_start(row, seg) as u64
    }

    /// `GetSeqStop` (the row's highest position).
    #[inline]
    pub(crate) fn seq_stop(&self, row: usize) -> u64 {
        let seg = if self.is_positive_strand(row) {
            self.b.right_segs[row]
        } else {
            self.b.left_segs[row]
        };
        (self.raw_start(row, seg) as u64)
            .wrapping_add(u64::from(self.x_get_len(row, seg)))
            .wrapping_sub(1)
    }

    /// `GetSeqAlnRange`: the row's first and last alignment position.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:969-998
    #[inline(always)]
    pub(crate) fn seq_aln_range(&self, row: usize) -> (i64, i64) {
        if self.anchor.is_some() {
            let present = |seg: &usize| self.raw_start(row, self.b.aln_seg_idx[*seg]) >= 0;
            let start = (0..self.b.aln_seg_idx.len())
                .find(present)
                .map_or(-1, |seg| i64::from(self.aln_start(seg) as i32));
            let stop = (0..self.b.aln_seg_idx.len())
                .rev()
                .find(present)
                .map_or(-1, |seg| i64::from(self.seg_aln_stop(seg) as i32));
            (start, stop)
        } else {
            (
                i64::from(self.aln_start(self.b.left_segs[row]) as i32),
                i64::from(self.seg_aln_stop(self.b.right_segs[row]) as i32),
            )
        }
    }

    /// `GetRawSeg` of `row` and `seq_pos` with `eBackwards` and true: on a minus-strand row the segments are searched
    /// from the last (`last - cur`), whose positions are the lowest.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:400-524
    fn raw_seg_backwards(&self, row: usize, seq_pos: u64) -> usize {
        let sseq_pos = seq_pos as i64;
        let plus = self.is_positive_strand(row);
        let present = |seg: i64| self.raw_start(row, seg as usize) >= 0;
        let num_segs = self.num_segs as i64;
        let last = num_segs - 1;
        let index = |cur: i64| if plus { cur } else { last - cur };
        if sseq_pos < self.seq_start(row) as i64 {
            let found = if plus {
                (0..num_segs).find(|&seg| present(seg))
            } else {
                (0..num_segs).rev().find(|&seg| present(seg))
            };
            if let Some(seg) = found {
                return seg as usize;
            }
        } else if sseq_pos > self.seq_stop(row) as i64 {
            let found = if plus {
                (0..num_segs).rev().find(|&seg| present(seg))
            } else {
                (0..num_segs).find(|&seg| present(seg))
            };
            if let Some(seg) = found {
                return seg as usize;
            }
        }
        let (mut btm, mut top, mut cur_btm) = (0i64, last, 0i64);
        while btm <= top {
            let mid = (top + btm) / 2;
            let mut cur = mid;
            let mut start = -1;
            while cur <= top && {
                start = self.raw_start(row, index(cur) as usize);
                start < 0
            } {
                cur += 1;
            }
            if cur <= top && start >= 0 {
                let len = self.x_get_len(row, index(cur) as usize);
                if sseq_pos >= start && seq_pos < start as u64 + u64::from(len) {
                    return index(cur) as usize;
                }
                if sseq_pos > start {
                    btm = cur + 1;
                    cur_btm = cur;
                } else {
                    top = mid - 1;
                }
                continue;
            }
            cur = mid - 1;
            while cur >= btm && {
                start = self.raw_start(row, index(cur) as usize);
                start < 0
            } {
                cur -= 1;
            }
            if cur >= btm && start >= 0 {
                let len = self.x_get_len(row, index(cur) as usize);
                if sseq_pos >= start && seq_pos < start as u64 + u64::from(len) {
                    return index(cur) as usize;
                }
                if sseq_pos > start {
                    btm = mid + 1;
                    cur_btm = cur;
                } else {
                    top = cur - 1;
                }
                continue;
            }
            return index(cur_btm) as usize;
        }
        index(cur_btm) as usize
    }

    /// `GetAlnPosFromSeqPos` of `row` and `seq_pos` with `eBackwards` and true. Within an insertion a plus-strand
    /// row takes the column on its left, a minus-strand row (`eBackwards` is its `eForward`) the
    /// column on its right.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-596
    pub(crate) fn aln_pos_from_seq_pos(&self, row: usize, seq_pos: u64) -> i32 {
        let raw_seg = self.raw_seg_backwards(row, seq_pos);
        let start = self.raw_start(row, raw_seg) as u64;
        let stop = start
            .wrapping_add(u64::from(self.x_get_len(row, raw_seg)))
            .wrapping_sub(1);
        let plus = self.is_positive_strand(row);
        let seg = self.seg_from_raw_seg(raw_seg);
        let edge = |aln_seg: i32, stop: bool| -> i32 {
            let aln_seg = aln_seg as usize;
            (if stop {
                self.seg_aln_stop(aln_seg)
            } else {
                self.aln_start(aln_seg)
            }) as i32
        };
        if if plus {
            seq_pos < start
        } else {
            seq_pos > stop
        } {
            return edge(seg.aln_seg, false);
        }
        if if plus {
            seq_pos > stop
        } else {
            seq_pos < start
        } {
            return edge(seg.aln_seg, true);
        }
        if seg.offset != 0 && !plus {
            return if (seg.aln_seg as i64) < self.aln_num_segs() as i64 - 1 {
                edge(seg.aln_seg + 1, false)
            } else {
                edge(seg.aln_seg, true)
            };
        }
        if seg.offset != 0 && plus {
            return if seg.aln_seg >= 0 {
                edge(seg.aln_seg, true)
            } else {
                edge(seg.aln_seg + 1, false)
            };
        }
        // Below the segment's length: a 32-bit alignment offset.
        let delta = ((seq_pos - start) / u64::from(self.width(row))) as u32;
        let delta = if plus {
            delta
        } else {
            self.ds.lens[raw_seg] - 1 - delta
        };
        self.b.aln_starts[seg.aln_seg as usize].wrapping_add(delta) as i32
    }

    /// `GetAlnPosFromSeqPos` of `row` and `seq_pos` with its defaults (`eNone`): the alignment
    /// position of the row's letter `seq_pos`, -1 where no segment of the row holds it (outside
    /// the row's letters, or between two of its segments). A map without an anchor has no
    /// insertions, so the letter's segment is its alignment segment.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-541
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:589-596
    /// `GetRawSeg` with `eNone` (alnmap.cpp:400-524) runs the search of `raw_seg_backwards` and
    /// returns -1 where that search gives a segment that does not hold `seq_pos` (out of the
    /// row's range, or the closest segment of an unaligned letter): the segment it gives where one
    /// holds the letter is the same, as both return from the same loop there.
    pub(crate) fn aln_pos_from_seq_pos_none(&self, row: usize, seq_pos: u64) -> i32 {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        let sseq_pos = seq_pos as i64;
        if sseq_pos < self.seq_start(row) as i64 || sseq_pos > self.seq_stop(row) as i64 {
            return -1;
        }
        let raw_seg = self.raw_seg_backwards(row, seq_pos);
        let start = self.raw_start(row, raw_seg);
        let holds = start >= 0
            && sseq_pos >= start
            && seq_pos < start as u64 + u64::from(self.x_get_len(row, raw_seg));
        if !holds {
            return -1;
        }
        // Below the segment's length: a 32-bit alignment offset.
        let delta = ((seq_pos - start as u64) / u64::from(self.width(row))) as u32;
        let delta = if self.is_positive_strand(row) {
            delta
        } else {
            self.ds.lens[raw_seg].wrapping_sub(1).wrapping_sub(delta)
        };
        self.b.aln_starts[raw_seg].wrapping_add(delta) as i32
    }

    /// `GetSeg`: the alignment segment of the alignment position `aln_pos`, which is at most
    /// `aln_stop` (a map without an anchor: the raw segment).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:373-396
    fn seg_of(&self, aln_pos: u32) -> usize {
        let (mut btm, mut top) = (0usize, self.b.aln_starts.len() - 1);
        while btm < top {
            let mid = (top + btm) / 2;
            if self.b.aln_starts[mid] as i32 == aln_pos as i32 {
                return mid;
            }
            if self.b.aln_starts[mid + 1] as i32 <= aln_pos as i32 {
                btm = mid + 1;
            } else {
                top = mid;
            }
        }
        top
    }

    /// `GetSeqPosFromAlnPos` of `row` and `aln_pos` with its defaults (`eNone`): the row's letter
    /// in the column `aln_pos` (a position past the alignment's end taken as its last column),
    /// -1 where the row has a gap there.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:663-686
    pub(crate) fn seq_pos_from_aln_pos(&self, row: usize, aln_pos: u32) -> i64 {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        let aln_pos = aln_pos.min(self.aln_stop());
        let seg = self.seg_of(aln_pos);
        let pos = self.raw_start(row, seg);
        if pos < 0 {
            return -1;
        }
        let delta = aln_pos
            .wrapping_sub(self.aln_start(seg))
            .wrapping_mul(self.width(row));
        let (pos, delta) = (pos as u64, u64::from(delta));
        (if self.is_positive_strand(row) {
            pos.wrapping_add(delta)
        } else {
            pos.wrapping_add(u64::from(self.x_get_len(row, seg)))
                .wrapping_sub(1)
                .wrapping_sub(delta)
        }) as i64
    }

    /// `CAlignFormatUtil::GetAlignLengths` of the map (no anchor): the alignment's length (the
    /// columns of row 0's chunks), its gap letters and its gap openings (the gap chunks of every
    /// row), over `GetAlnChunks` of the row in row 0's `GetSeqAlnRange`, with the default flags
    /// (`fAlnSegsOnly`). A chunk is a run of adjacent segments that all hold letters of the row
    /// or all hold none, cut where its first segment has unaligned letters of the row on its
    /// right or the next segment has some on its left (`x_SetRawSegTypes`); without an anchor no
    /// segment is skipped, and row 0's range starts and ends at whole segments.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1098-1121
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:1000-1031
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:1081-1208
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:234-367
    pub(crate) fn align_lengths(&self) -> (i64, i64, i64) {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        const SEQ: u8 = 1;
        const UNALIGNED_LEFT: u8 = 2;
        const UNALIGNED_RIGHT: u8 = 4;
        let (left, right) = (self.b.left_segs[0], self.b.right_segs[0]);
        let (mut length, mut gaps, mut gap_opens) = (0i64, 0i64, 0i64);
        let mut types = vec![0u8; self.num_segs];
        for row in 0..self.num_rows {
            let plus = self.is_positive_strand(row);
            types.fill(0);
            let mut left_seq_pos: i64 = -1;
            for (seg, flags) in types.iter_mut().enumerate() {
                let start = self.raw_start(row, seg);
                if start >= 0 {
                    *flags |= SEQ;
                    let len = self.x_get_len(row, seg);
                    if left_seq_pos > 0
                        && if plus {
                            start > left_seq_pos
                        } else {
                            (start as u64).wrapping_add(u64::from(len)) < left_seq_pos as u64
                        }
                    {
                        *flags |= UNALIGNED_LEFT;
                    }
                    left_seq_pos = if plus {
                        (start as u64).wrapping_add(u64::from(len)) as i64
                    } else {
                        start
                    };
                }
            }
            let mut right_seq_pos: i64 = -1;
            for (seg, flags) in types.iter_mut().enumerate().rev() {
                let start = self.raw_start(row, seg);
                if start >= 0 {
                    let len = self.x_get_len(row, seg);
                    if right_seq_pos > 0
                        && if plus {
                            (start as u64).wrapping_add(u64::from(len)) < right_seq_pos as u64
                        } else {
                            start > right_seq_pos
                        }
                    {
                        *flags |= UNALIGNED_RIGHT;
                    }
                    right_seq_pos = if plus {
                        start
                    } else {
                        (start as u64).wrapping_add(u64::from(len)) as i64
                    };
                }
            }
            let mut seg = left;
            while seg <= right {
                let first = types[seg];
                let mut stop = seg;
                while stop < right {
                    let next = types[stop + 1];
                    if (first & SEQ) != (next & SEQ)
                        || first & UNALIGNED_RIGHT != 0
                        || next & UNALIGNED_LEFT != 0
                    {
                        break;
                    }
                    stop += 1;
                }
                let chunk = i64::from(self.seg_aln_stop(stop) as i32)
                    - i64::from(self.aln_start(seg) as i32)
                    + 1;
                let chunk = chunk.max(0);
                if first & SEQ == 0 {
                    gap_opens += 1;
                    gaps += chunk;
                }
                if row == 0 {
                    length += chunk;
                }
                seg = stop + 1;
            }
        }
        (length, gaps, gap_opens)
    }

    /// The step `aln_seq_string` advances `row`'s screens by: `scrn_width` columns in the row's
    /// letters (times its width, wrapping like NCBI's `TSeqPos`; 0 records no screens).
    #[inline(always)]
    fn screen_unit(&self, row: usize, scrn_width: u32) -> u32 {
        scrn_width.wrapping_mul(self.width(row))
    }

    /// The number of screens `aln_seq_string` emits for `row`: its `aln_pos` after the last
    /// segment, `(aln_stop + 1) * width` (the same wrapping sum), over `screen_unit`, rounded up;
    /// its steps keep `scrn_pos` at whole units and its last block fills to the end. Exact while
    /// that sum is below 2^31 letters. Past it NCBI's sum can wrap and the screen count it keeps
    /// in an int be cut, and the count then depends on where the segments fall, which no count
    /// made before the walk sees: so it sizes the screen deques only, where a wrong count costs
    /// a regrow, never output.
    fn screen_count(&self, row: usize, scrn_width: u32) -> usize {
        match self.screen_unit(row, scrn_width) {
            0 => 0,
            unit => self
                .aln_stop()
                .wrapping_add(1)
                .wrapping_mul(self.width(row))
                .div_ceil(unit) as usize,
        }
    }

    /// `GetWholeAlnSeqString` of `row` and `buffer`, with the insert alignment starts, starts and
    /// lengths, `scrn_width`, and the screen lefts and rights (`whole_aln_seq_string`, outfmt 1-4), the
    /// letters read by `seq_string` (`GetSeqString`), or, without `letters`, its per-line
    /// coordinates alone (`screen_coords`, outfmt 0): the one owner of the coordinates of a
    /// row's lines. The gap character is `-` and the end character a space (`x_PrepareRowData`,
    /// showalign.cpp:1209-1215). `emit(left, right)` gets each screen's entries of `scrn_lefts`
    /// and `scrn_rights`, in order.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:199-405
    /// (The arithmetic is that of NCBI's types: `TSeqPos` (`u32`) wraps, `TSignedSeqPos` and
    /// `int` are `i32`, and a quotient stored in an `int` is cut to 32 bits. The positions are the
    /// row's (`AlignRow`): the query's `stop` and screen edges NCBI's `TSignedSeqPos`, its reads
    /// and `scrn_lefts` / `scrn_rights` NCBI's `TSeqPos`; a subject's their values.) A row of
    /// width 3 counts its alignment positions and screens in its nucleotides (`scrn_width`
    /// multiplied by `width`). Without `letters` the insert pointers are null (`record_inserts` is
    /// false) and no letter is read: the coordinates do not depend on them. Inlined into its two
    /// callers, so that the one without letters (`screen_coords`) has no code of theirs.
    #[inline(always)]
    fn aln_seq_string(
        &self,
        row: usize,
        scrn_width: u32,
        mut letters: Option<Letters<'_>>,
        mut sink: impl ScreenSink,
    ) -> io::Result<()> {
        let (mut aln_pos, mut scrn_pos, mut prev_len, mut ttl_len) = (0u32, 0u32, 0u32, 0u32);
        let (mut scrn_lft_seq_pos, mut scrn_rgt_seq_pos) = (-1i64, -1i64);
        let (mut prev_aln_pos, mut prev_start) = (-1i32, -1i64);
        let kind = AlignRow::of(row);
        macro_rules! emit_screen {
            ($left:expr, $right:expr) => {
                sink.emit(kind.seq_pos($left as u64), kind.seq_pos($right as u64))
            };
        }
        let plus = self.is_positive_strand(row);
        let width = self.width(row);
        let scrn_width = self.screen_unit(row, scrn_width);
        let record_coords = scrn_width != 0;
        if let Some(letters) = letters.as_mut() {
            letters.buffer.clear();
            letters
                .buffer
                .reserve(self.aln_stop().wrapping_add(1) as usize);
        }
        let (left_seg, right_seg) = (self.b.left_segs[row], self.b.right_segs[row]);
        let num_rows = self.num_rows;
        let starts = &self.ds.starts[..self.num_segs * num_rows];
        let lens = &self.ds.lens[..self.num_segs];
        let row_origin = self.ds.origins[row];
        let anchor = self.anchor;
        let mut buff = Vec::new();
        for seg in 0..self.num_segs {
            let row_base = seg * num_rows;
            let seg_len = lens[seg];
            let rel = starts[row_base + row];
            let len = seg_len.wrapping_mul(width);
            if let Some(a) = anchor {
                if starts[row_base + a] == DENSEG_GAP {
                    if let (true, Some(letters)) = (rel != DENSEG_GAP, letters.as_mut()) {
                        let start = if rel < DENSEG_WIDE {
                            (row_origin + u64::from(rel)) as i64
                        } else {
                            self.ds.wide_start(row_base + row)
                        };
                        let adjacent = if plus {
                            prev_start.wrapping_add(i64::from(prev_len))
                        } else {
                            prev_start.wrapping_sub(i64::from(len))
                        };
                        let abs_start = kind.seq_pos(start as u64);
                        if prev_aln_pos == (aln_pos / width) as i32 && start == adjacent {
                            ttl_len = ttl_len.wrapping_add(len);
                            let last = letters.inserts.back_mut().expect("the insert before");
                            last.2 = ttl_len;
                            if !plus {
                                if row == 0 {
                                    last.1 = abs_start as u32;
                                } else if last.1 == SCREEN_WIDE {
                                    *letters
                                        .wide
                                        .as_mut()
                                        .and_then(|w| w.inserts.back_mut())
                                        .expect("wide insert position recorded") = abs_start;
                                } else if let Some(delta) = abs_start
                                    .checked_sub(letters.base)
                                    .filter(|&d| d < u64::from(SCREEN_WIDE))
                                {
                                    last.1 = delta as u32;
                                } else {
                                    push_wide_coord(letters.wide, WideSlot::Insert, abs_start);
                                    last.1 = SCREEN_WIDE;
                                }
                            }
                        } else {
                            prev_aln_pos = (aln_pos / width) as i32;
                            ttl_len = len;
                            let rel_start = encode_screen_pos(
                                row,
                                letters.base,
                                abs_start,
                                letters.wide,
                                WideSlot::Insert,
                            );
                            letters
                                .inserts
                                .push_back((prev_aln_pos as u32, rel_start, len));
                        }
                        prev_start = start;
                        prev_len = len;
                    }
                    continue;
                }
            }
            if rel == DENSEG_GAP {
                if let Some(letters) = letters.as_mut() {
                    let fill_ch = if seg < left_seg || seg > right_seg {
                        b' '
                    } else {
                        b'-'
                    };
                    let new_len = letters.buffer.len() + seg_len as usize;
                    letters.buffer.resize(new_len, fill_ch);
                }
                aln_pos = aln_pos.wrapping_add(len);
                continue;
            }
            let fill_ch = if seg < left_seg || seg > right_seg {
                b' '
            } else {
                b'-'
            };
            let start = if rel < DENSEG_WIDE {
                (row_origin + u64::from(rel)) as i64
            } else {
                self.ds.wide_start(row_base + row)
            };
            let stop = seg_stop(kind, start, len);
            if let Some(letters) = letters.as_mut() {
                buff.clear();
                let (from, to) = (kind.seq_pos(start as u64), kind.seq_pos(stop as u64));
                self.seq_string(row, from, to, letters.sequences, &mut buff)?;
                let buf_len = (buff.len() as u32).min(seg_len);
                letters.buffer.extend_from_slice(&buff);
                if buf_len < seg_len {
                    let new_len = letters.buffer.len() + (seg_len - buf_len) as usize;
                    letters.buffer.resize(new_len, fill_ch);
                }
            }
            if record_coords {
                let near = if plus { start } else { stop };
                if scrn_lft_seq_pos < 0 {
                    scrn_lft_seq_pos = near;
                    if scrn_rgt_seq_pos < 0 {
                        scrn_rgt_seq_pos = scrn_lft_seq_pos;
                    }
                }
                let nscrns = (aln_pos.wrapping_sub(scrn_pos) / scrn_width) as i32;
                if nscrns > 0 {
                    emit_screen!(scrn_lft_seq_pos, scrn_rgt_seq_pos);
                    scrn_lft_seq_pos = near;
                    if nscrns > 1 {
                        sink.emit_repeat(
                            kind.seq_pos(near as u64),
                            kind.seq_pos(scrn_rgt_seq_pos as u64),
                            (nscrns - 1) as usize,
                        );
                    }
                    scrn_pos = scrn_pos.wrapping_add(scrn_width.wrapping_mul(nscrns as u32));
                }
                let nscrns = (aln_pos.wrapping_add(len).wrapping_sub(scrn_pos) / scrn_width) as i32;
                let step = if plus { -1 } else { 1 };
                let mut curr_pos = aln_pos;
                for _ in 0..nscrns {
                    let delta = if plus {
                        scrn_width.wrapping_sub(curr_pos.wrapping_sub(scrn_pos))
                    } else {
                        curr_pos.wrapping_sub(scrn_pos).wrapping_sub(scrn_width)
                    } as i32;
                    let left = scrn_lft_seq_pos;
                    if if plus {
                        scrn_lft_seq_pos < start
                    } else {
                        scrn_lft_seq_pos > stop
                    } {
                        scrn_lft_seq_pos = kind.signed_pos(near.wrapping_add(i64::from(delta)));
                        scrn_rgt_seq_pos = kind.signed_pos(scrn_lft_seq_pos.wrapping_add(step));
                    } else {
                        scrn_rgt_seq_pos = kind.signed_pos(
                            scrn_lft_seq_pos
                                .wrapping_add(step)
                                .wrapping_add(i64::from(delta)),
                        );
                        scrn_lft_seq_pos =
                            kind.signed_pos(scrn_lft_seq_pos.wrapping_add(i64::from(delta)));
                    }
                    if seg == left_seg && scrn_lft_seq_pos == scrn_rgt_seq_pos {
                        scrn_rgt_seq_pos = kind.signed_pos(scrn_rgt_seq_pos.wrapping_add(step));
                    }
                    emit_screen!(left, scrn_rgt_seq_pos);
                    scrn_pos = scrn_pos.wrapping_add(scrn_width);
                    curr_pos = scrn_pos;
                }
                if aln_pos.wrapping_add(len) <= scrn_pos {
                    scrn_lft_seq_pos = -1;
                }
                scrn_rgt_seq_pos = if plus { stop } else { start };
            }
            aln_pos = aln_pos.wrapping_add(len);
        }
        if record_coords {
            let pos_diff = aln_pos.wrapping_sub(scrn_pos);
            if pos_diff > 0 {
                let mut nscrns = (pos_diff / scrn_width) as i32;
                if pos_diff % scrn_width != 0 {
                    nscrns += 1;
                }
                if nscrns > 0 {
                    emit_screen!(scrn_lft_seq_pos, scrn_rgt_seq_pos);
                    if nscrns > 1 {
                        let rgt = kind.seq_pos(scrn_rgt_seq_pos as u64);
                        sink.emit_repeat(rgt, rgt, (nscrns - 1) as usize);
                    }
                }
            }
        }
        Ok(())
    }

    /// `GetWholeAlnSeqString` of the query-anchored reports (`aln_seq_string` with the letters
    /// and the insertions): the row's `RowString`.
    pub(crate) fn whole_aln_seq_string(
        &self,
        row: usize,
        scrn_width: u32,
        sequences: &dyn Sequences,
    ) -> io::Result<RowString> {
        let base = if row == 0 || self.ds.origins[row] < u64::from(SCREEN_WIDE) / 2 {
            0
        } else {
            self.ds.origins[row].saturating_sub(1)
        };
        // Each screen deque allocated once, at the row's screen count.
        let screens = self.screen_count(row, scrn_width);
        let mut buffer = Vec::new();
        let mut inserts = VecDeque::new();
        let mut lefts = VecDeque::with_capacity(screens);
        let mut rights = VecDeque::with_capacity(screens);
        let mut wide_inserts: Option<Box<WideRowCoords>> = None;
        let mut wide_screens: Option<Box<WideRowCoords>> = None;
        let letters = Letters {
            sequences,
            buffer: &mut buffer,
            base,
            inserts: &mut inserts,
            wide: &mut wide_inserts,
        };
        let sink = RowScreens {
            row,
            base,
            lefts: &mut lefts,
            rights: &mut rights,
            wide: &mut wide_screens,
        };
        self.aln_seq_string(row, scrn_width, Some(letters), sink)?;
        let wide = match (wide_screens, wide_inserts) {
            (None, None) => None,
            (Some(w), None) | (None, Some(w)) => Some(w),
            (Some(mut ws), Some(wi)) => {
                ws.inserts = wi.inserts;
                Some(ws)
            }
        };
        Ok(RowString {
            buffer,
            base,
            inserts,
            lefts,
            rights,
            wide,
        })
    }

    /// The letters of `GetWholeAlnSeqString` of row `row` without per-line coordinates
    /// (`whole_aln_seq_string`'s `buffer` where `scrn_width` is 0), into `out`, which the caller
    /// keeps to reuse: the rows of the tabular formats and of blast_formatter's pairwise and
    /// structured HSPs, which read nothing else of the `RowString` (in an anchored map its
    /// insertions are not kept).
    pub(crate) fn whole_aln_letters(
        &self,
        row: usize,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        let mut inserts = VecDeque::new();
        let mut wide = None;
        let letters = Letters {
            sequences,
            buffer: out,
            base: 0,
            inserts: &mut inserts,
            wide: &mut wide,
        };
        self.aln_seq_string(row, 0, Some(letters), FnScreenSink(|_, _| {}))
    }

    /// The reads of `GetWholeAlnSeqString` of row `row` of a map without an anchor (the tabular
    /// formats'): `GetSeqString` of each segment that the row is in, in order, from its start to
    /// its start plus its length less 1 (`seq_from - 1` for a segment of 0 letters, in the
    /// unsigned `TSeqPos`), in the row's positions (`AlignRow`), given to `read`
    /// (`aln_seq_string`'s calls of `seq_string`).
    pub(crate) fn seq_string_reads<E>(
        &self,
        row: usize,
        mut read: impl FnMut(u64, u64) -> Result<(), E>,
    ) -> Result<(), E> {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        let width = self.width(row);
        let kind = AlignRow::of(row);
        for seg in 0..self.num_segs {
            let start = self.raw_start(row, seg);
            if start >= 0 {
                let len = self.ds.lens[seg].wrapping_mul(width);
                let stop = seg_stop(kind, start, len);
                read(kind.seq_pos(start as u64), kind.seq_pos(stop as u64))?;
            }
        }
        Ok(())
    }

    /// The per-line coordinates of row `row` alone (`aln_seq_string` without the letters): each
    /// screen's `scrn_lefts` and `scrn_rights` entries of `GetWholeAlnSeqString`, given in order
    /// to `emit(left, right)`. Outfmt 0 reads them (`x_PrepareRowData` calls `GetWholeAlnSeqString`
    /// with the same `m_LineLen` cast to `int`, showalign.cpp:1281-1283; `super::HspAlnVec`).
    pub(crate) fn screen_coords(
        &self,
        row: usize,
        scrn_width: u32,
        emit: impl FnMut(u64, u64),
    ) -> io::Result<()> {
        self.aln_seq_string(row, scrn_width, None, FnScreenSink(emit))
    }

    /// `GetSeqString` of `buffer`, `row`, `seq_from` and `seq_to`: the letters `seq_from..=seq_to` of the row's
    /// sequence (`Sequences::letters`, its plus strand; where the sequence's vector has a size,
    /// `Sequences::size`, those that `GetSeqData` reads of it, `row_letters::seq_string_range`:
    /// none on a minus-strand row whose `seq_to` is at or past its end), reverse-complemented on a minus-strand row
    /// (the `eStrand_Minus` sequence vector, `x_GetSeqVector`), translated on a row of width 3
    /// with the row's genetic code (`Sequences::genetic_code`; `SetGenCode`, showalign.cpp:
    /// 2100-2101).
    ///
    /// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:554-557
    /// (A row's positions lie in its sequence and a row of width 3 has whole codons: the
    /// `TranslateNAToAA` throw is an internal error here.) A segment of length 0 (an HSP of length
    /// 0, `serial::seqalign::empty_row_segments`) reads `seq_from` to `seq_from - 1`, whose
    /// `GetSeqData` interval is empty (`seq_to + 1` is `seq_from` in the unsigned `TSeqPos`, also
    /// at position 0: the query row's 2^32 - 1, a subject row's `u64::MAX`, `AlignRow`): no
    /// letter, and still a translation, which `GetTransTable` makes of the row's genetic code
    /// (`Sequences::genetic_code`, row 0's or the database's): without one (`None`: BLASTX's
    /// database code 0; the XML2 and JSON reports' code 0 of a side that the program does not
    /// translate) it throws (`UnknownGeneticCode`).
    pub(crate) fn seq_string(
        &self,
        row: usize,
        seq_from: u64,
        seq_to: u64,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        let key = self.ds.ids[row];
        let plus = self.is_positive_strand(row);
        let read = if AlignRow::of(row).seq_pos(seq_to.wrapping_add(1)) == seq_from {
            None
        } else {
            match sequences.size(key) {
                Some(size) => {
                    crate::report::row_letters::seq_string_range(size, !plus, seq_from, seq_to)
                        .map(|(from, end)| (from, end - 1))
                }
                None => Some((seq_from, seq_to)),
            }
        };
        if self.width(row) == 3 {
            let mut nucleotides = Vec::new();
            if let Some((from, to)) = read {
                sequences.letters(key, from, to, &mut nucleotides);
            }
            if nucleotides.len() % 3 != 0 {
                return Err(io::Error::other(TranslateNaToAa));
            }
            let Some(code) = sequences.genetic_code(row == 0) else {
                return Err(io::Error::other(UnknownGeneticCode));
            };
            code.translate(&nucleotides, !plus, out);
        } else if let Some((from, to)) = read {
            let first = out.len();
            sequences.letters(key, from, to, out);
            if !plus {
                // NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:532-556
                // NCBI reference (598d8ae6): c++/src/objmgr/seq_vector.cpp:1150-1158
                // A minus segment is read reversed; its table complements only a coding with a
                // complement (`GetIndexComplement` throws for a protein coding: no complement).
                if sequences.is_protein(key) {
                    out[first..].reverse();
                } else {
                    crate::algorithm::blastn::lookup::reverse_complement_in_place(
                        &mut out[first..],
                    );
                }
            }
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-283
/// NCBI's `stop = start + len - 1` of a segment of a row of kind `kind` that starts at `start`
/// with `len` letters (`TSignedSeqPos` plus `TSeqPos`, stored in a `TSignedSeqPos`): the query
/// row's `int`, a subject row's value (`AlignRow::signed_pos`). The stop of `aln_seq_string` and
/// of `seq_string_reads`, which mirrors its reads.
#[inline]
fn seg_stop(kind: AlignRow, start: i64, len: u32) -> i64 {
    kind.signed_pos(start.wrapping_add(i64::from(len)).wrapping_sub(1))
}

/// NCBI's `Unable to find genetic code number 0` (`CGen_code_table_imp::GetTransTable`), which a
/// translation of a BLASTX row after row 0 throws (the database's code 0,
/// `Sequences::genetic_code`): the error of `AlnMap::seq_string`, which `super::write_section`
/// catches as `DisplaySeqalign`'s `try` does.
#[derive(Debug)]
pub(crate) struct UnknownGeneticCode;

impl UnknownGeneticCode {
    /// Whether `error` is this one.
    pub(crate) fn is(error: &io::Error) -> bool {
        error.get_ref().is_some_and(|inner| inner.is::<Self>())
    }
}

impl std::fmt::Display for UnknownGeneticCode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Unable to find genetic code number 0")
    }
}

impl std::error::Error for UnknownGeneticCode {}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:895-900
/// NCBI's `CAlnVec::TranslateNAToAA(): NA size expected to be divisible by 3`, thrown when a
/// translated row's clamped nucleotide slice is not a multiple of 3 (TBLASTN `-in_pssm
/// -window_size 0` alignment starting on a frame's NULLB when `rem in {1, 2}`): caught by
/// `super::write_section` as `DisplaySeqalign`'s `try` does.
#[derive(Debug)]
pub(crate) struct TranslateNaToAa;

impl TranslateNaToAa {
    /// Whether `error` is this one.
    pub(crate) fn is(error: &io::Error) -> bool {
        error.get_ref().is_some_and(|inner| inner.is::<Self>())
    }
}

impl std::fmt::Display for TranslateNaToAa {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("CAlnVec::TranslateNAToAA(): NA size expected to be divisible by 3")
    }
}

impl std::error::Error for TranslateNaToAa {}
