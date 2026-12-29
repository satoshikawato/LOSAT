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

use super::{Denseg, SeqKey, Sequences, DENSEG_GAP};
use crate::core::subject_pos::{narrow, widen, AlignRow, NARROW_ESCAPE};
use crate::report::row_letters::ColumnRuns;

/// The positions of a subject row's per-line coordinates and insertions that 32 bits do not
/// hold (`subject_pos::narrow`; stored as `NARROW_ESCAPE` in its `RowString`), each list in the
/// order the row stores them, which is the order it reads them.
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

/// The `WideRowCoords` of a section's rows, by row (`super::RowData`; one list for the section,
/// empty for every ordinary input).
#[derive(Default)]
pub(crate) struct WideRows(Vec<(usize, WideRowCoords)>);

impl WideRows {
    #[inline(always)]
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Adds row `row`'s list (rows in order), when it holds a position.
    fn push(&mut self, row: usize, coords: Option<Box<WideRowCoords>>) {
        if let Some(coords) = coords {
            self.0.push((row, *coords));
        }
    }

    fn row_mut(&mut self, row: usize) -> Option<&mut WideRowCoords> {
        let index = self.0.binary_search_by_key(&row, |&(held, _)| held).ok()?;
        Some(&mut self.0[index].1)
    }

    /// The first position of row `row`'s list `slot` (one its `RowString` stores escaped).
    #[cold]
    #[inline(never)]
    fn front(&self, row: usize, slot: WideSlot) -> u64 {
        self.0
            .binary_search_by_key(&row, |&(held, _)| held)
            .ok()
            .and_then(|index| {
                let coords = &self.0[index].1;
                match slot {
                    WideSlot::Left => coords.lefts.front(),
                    WideSlot::Right => coords.rights.front(),
                    WideSlot::Insert => coords.inserts.front(),
                }
            })
            .copied()
            .expect("an escaped screen position is held")
    }
}

/// A screen position `val` of row `row` as its `RowString` stores it: the query's NCBI's
/// `TSeqPos`, a subject's by `subject_pos::narrow` (one that 32 bits do not hold in `wide`).
#[inline(always)]
fn encode_screen_pos(
    row: usize,
    val: u64,
    wide: &mut Option<Box<WideRowCoords>>,
    slot: WideSlot,
) -> u32 {
    if row == 0 {
        return val as u32;
    }
    match narrow(val) {
        Some(stored) => stored,
        None => push_wide_coord(wide, slot, val),
    }
}

#[cold]
#[inline(never)]
fn push_wide_coord(wide: &mut Option<Box<WideRowCoords>>, slot: WideSlot, val: u64) -> u32 {
    let w = wide.get_or_insert_with(Default::default);
    match slot {
        WideSlot::Left => w.lefts.push_back(val),
        WideSlot::Right => w.rights.push_back(val),
        WideSlot::Insert => w.inserts.push_back(val),
    }
    NARROW_ESCAPE
}

/// The screen position of row `row` that its `RowString` stores as `stored` (`encode_screen_pos`),
/// an escaped one read by `held`.
#[inline(always)]
fn decode_screen_pos(row: usize, stored: u32, held: impl FnOnce() -> u64) -> u64 {
    if row == 0 {
        u64::from(stored)
    } else {
        widen(stored).unwrap_or_else(held)
    }
}

/// Sink for per-line `(left, right)` screen coordinates emitted by `AlnMap::aln_seq_string`.
trait ScreenSink {
    fn emit(&mut self, left: u64, right: u64);
    fn emit_repeat(&mut self, left: u64, right: u64, count: usize);
}

struct RowScreens<'a> {
    row: usize,
    lefts: &'a mut VecDeque<u32>,
    rights: &'a mut VecDeque<u32>,
    wide: &'a mut Option<Box<WideRowCoords>>,
}

impl ScreenSink for RowScreens<'_> {
    #[inline(always)]
    fn emit(&mut self, left: u64, right: u64) {
        self.lefts
            .push_back(encode_screen_pos(self.row, left, self.wide, WideSlot::Left));
        self.rights.push_back(encode_screen_pos(
            self.row,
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
        let enc_l = encode_screen_pos(self.row, left, self.wide, WideSlot::Left);
        let enc_r = encode_screen_pos(self.row, right, self.wide, WideSlot::Right);
        if self.row == 0 || (enc_l != NARROW_ESCAPE && enc_r != NARROW_ESCAPE) {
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
/// `sequences`; none read and `buffer` left as it is without `sequences`: `AlnMap::row_inserts`),
/// in an anchored map its insertions (`insert_aln_starts`, `insert_starts` and `insert_lens`:
/// `RowString::inserts`), which no read gives, and, where asked (`fills`), the columns of the
/// row's segments that the gap character fills past the letters that its sequence holds
/// (`AlnMap::whole_aln_row`).
struct Letters<'a, F> {
    sequences: Option<&'a dyn Sequences>,
    buffer: &'a mut Vec<u8>,
    inserts: &'a mut VecDeque<(u32, u32, u32)>,
    wide: &'a mut Option<Box<WideRowCoords>>,
    fills: F,
}

/// Where `aln_seq_string` notes the columns of a segment that the gap character fills past the
/// letters that its sequence holds (`Letters::fills`): nowhere (`()`: every caller but
/// `AlnMap::whole_aln_row`; theirs is the instance of the body without it), or a row's
/// `ColumnRuns`.
trait FillSink {
    /// Notes the `count` columns from `first` on (counted from the buffer's first byte).
    fn fill(&mut self, first: u32, count: u32);
}

impl FillSink for () {
    #[inline(always)]
    fn fill(&mut self, _first: u32, _count: u32) {}
}

impl FillSink for &mut ColumnRuns {
    // Out of the segment loop's line: a segment is filled only past the end of its record.
    #[cold]
    #[inline(never)]
    fn fill(&mut self, first: u32, count: u32) {
        self.push_run(first, count);
    }
}

/// The letters, insertions and per-line coordinates of one row (`GetWholeAlnSeqString`); a
/// subject row's positions that 32 bits do not hold are in the section's `WideRows`.
pub(crate) struct RowString {
    pub(crate) buffer: Vec<u8>,
    /// `insert_aln_starts`, `insert_starts` (`encode_screen_pos`) and `insert_lens`: each
    /// insertion's alignment position (the anchor's columns before it), its first letter and its
    /// length.
    pub(crate) inserts: VecDeque<(u32, u32, u32)>,
    /// `scrn_lefts` and `scrn_rights`: the row's first and last position on each line
    /// (`encode_screen_pos`; a subject row's `-1` is `NARROW_NONE`).
    pub(crate) lefts: VecDeque<u32>,
    pub(crate) rights: VecDeque<u32>,
}

impl RowString {
    /// The current line's left coordinate of row `row` (`wide`: the section's), not removed.
    #[inline(always)]
    pub(crate) fn front_left(&self, row: usize, wide: &WideRows) -> Option<u64> {
        let &stored = self.lefts.front()?;
        Some(decode_screen_pos(row, stored, || {
            wide.front(row, WideSlot::Left)
        }))
    }

    /// The current line's right coordinate of row `row` (`wide`: the section's), not removed.
    #[inline(always)]
    pub(crate) fn front_right(&self, row: usize, wide: &WideRows) -> Option<u64> {
        let &stored = self.rights.front()?;
        Some(decode_screen_pos(row, stored, || {
            wide.front(row, WideSlot::Right)
        }))
    }

    /// Removes the current line's left and right coordinates of row `row`.
    #[inline(always)]
    pub(crate) fn pop_line(&mut self, row: usize, wide: &mut WideRows) {
        // Fast path: when the section holds no escaped position (every ordinary input), discard
        // the `pop_front` values so LLVM does not load the `VecDeque` buffers on empty rows.
        if wide.is_empty() {
            let _ = self.lefts.pop_front();
            let _ = self.rights.pop_front();
            return;
        }
        self.pop_wide_line(row, wide);
    }

    #[cold]
    #[inline(never)]
    fn pop_wide_line(&mut self, row: usize, wide: &mut WideRows) {
        let left = self.lefts.pop_front();
        let right = self.rights.pop_front();
        if row > 0 {
            if let Some(coords) = wide.row_mut(row) {
                if left == Some(NARROW_ESCAPE) {
                    coords.lefts.pop_front();
                }
                if right == Some(NARROW_ESCAPE) {
                    coords.rights.pop_front();
                }
            }
        }
    }

    /// Pops the next insertion of row `row` if its alignment position is `< line_aln_stop`,
    /// returning `(aln_pos, seq_start, insert_len)`.
    #[inline(always)]
    pub(crate) fn pop_insert_before(
        &mut self,
        row: usize,
        line_aln_stop: i64,
        wide: &mut WideRows,
    ) -> Option<(u32, u64, u32)> {
        let &(aln, stored, insert_len) = self.inserts.front()?;
        if i64::from(aln as i32) >= line_aln_stop {
            return None;
        }
        self.inserts.pop_front();
        let seq_start = decode_screen_pos(row, stored, || pop_wide_insert(wide, row));
        Some((aln, seq_start, insert_len))
    }
}

/// The first escaped insertion position of row `row`, removed.
#[cold]
#[inline(never)]
fn pop_wide_insert(wide: &mut WideRows, row: usize) -> u64 {
    wide.row_mut(row)
        .and_then(|coords| coords.inserts.pop_front())
        .expect("an escaped insert position is held")
}

impl<'d> AlnMap<'d> {
    /// `CAlnMap` of `ds` in the vectors `b`: no anchor (`x_CreateAlnStarts`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:49-60
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-755 (`x_GetSeqLeftSeg`,
    /// `x_GetSeqRightSeg`: the first and the last segment of the row with a start; "Invalid
    /// Dense-seg: Row ... contains gaps only." for a row of none, which `x_CreateDenseg` removed).
    /// A row of none (the converted Std-seg of the Seq-align of a gap's Std-seg that
    /// `PrepareBlastUngappedSeqalign` makes of a TBLASTX HSP) has 0 for its first and last
    /// segment, which only the reads that do not search that row see (the other row's, and the
    /// lengths' chunks of row 1): the reports raise NCBI's exception at each read of the row's
    /// first or last segment (`tabular_seqalign::GapsOnlyRows::first_read`; the XML and JSON
    /// reports before, at the Std-seg's range, "Row is empty").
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
    /// the row's letters, or between two of its segments) or where the letter is in an insertion
    /// of an anchored map (its segment has an offset, `x_GetSegFromRawSeg`). A map without an
    /// anchor has no insertions, so the letter's segment is its alignment segment.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-547
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:589-596
    /// `GetRawSeg` with `eNone` (alnmap.cpp:400-524) runs the search of `raw_seg_backwards` and
    /// returns -1 where that search gives a segment that does not hold `seq_pos` (out of the
    /// row's range, or the closest segment of an unaligned letter): the segment it gives where one
    /// holds the letter is the same, as both return from the same loop there.
    pub(crate) fn aln_pos_from_seq_pos_none(&self, row: usize, seq_pos: u64) -> i32 {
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
        let seg = self.seg_from_raw_seg(raw_seg);
        if seg.offset != 0 {
            return -1;
        }
        // Below the segment's length: a 32-bit alignment offset.
        let delta = ((seq_pos - start as u64) / u64::from(self.width(row))) as u32;
        let delta = if self.is_positive_strand(row) {
            delta
        } else {
            self.ds.lens[raw_seg].wrapping_sub(1).wrapping_sub(delta)
        };
        self.b.aln_starts[seg.aln_seg as usize].wrapping_add(delta) as i32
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
        let range = (self.b.left_segs[0], self.b.right_segs[0]);
        let (mut length, mut gaps, mut gap_opens) = (0i64, 0i64, 0i64);
        let mut types = vec![0u8; self.num_segs];
        for row in 0..self.num_rows {
            let (columns, row_gaps, row_gap_opens) = self.row_chunks(row, range, &mut types);
            if row == 0 {
                length += columns;
            }
            gaps += row_gaps;
            gap_opens += row_gap_opens;
        }
        (length, gaps, gap_opens)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2576-2598
    /// The `Gaps` of `x_GetNumGaps` where the first Seq-align is `type global`: the gap letters
    /// of each row's `GetAlnChunks` in the other row's `GetSeqAlnRange` (row 1's in row 0's, every
    /// other row's in row 1's), with the default flags (`align_lengths`): a row's end gaps count
    /// where the other row has letters, and a segment without letters in either row where either
    /// row's range holds it.
    pub(crate) fn global_gaps(&self) -> i64 {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        let mut types = vec![0u8; self.num_segs];
        (0..self.num_rows)
            .map(|row| {
                let antirow = usize::from(row != 1);
                let range = (self.b.left_segs[antirow], self.b.right_segs[antirow]);
                self.row_chunks(row, range, &mut types).1
            })
            .sum()
    }

    /// `GetAlnChunks` of `row` over the segments `range.0..=range.1` with the default flags
    /// (`align_lengths`), `types` a buffer of a flag a segment: the columns of its chunks, those
    /// of its gap chunks, and its gap chunks.
    fn row_chunks(
        &self,
        row: usize,
        (left, right): (usize, usize),
        types: &mut [u8],
    ) -> (i64, i64, i64) {
        const SEQ: u8 = 1;
        const UNALIGNED_LEFT: u8 = 2;
        const UNALIGNED_RIGHT: u8 = 4;
        let (mut length, mut gaps, mut gap_opens) = (0i64, 0i64, 0i64);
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
            length += chunk;
            seg = stop + 1;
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
    /// letters read by `seq_string` (`GetSeqString`, added after the bytes `buffer` holds:
    /// `aln_letters_into`), or, without `letters`, its per-line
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
    /// false) and no letter is read: the coordinates do not depend on them; with `letters` but
    /// without their `sequences` (`row_inserts`) the insertions are recorded and no letter is
    /// read: neither depends on the letters. Inlined into its callers, so that the one without
    /// letters (`screen_coords`) has no code of theirs, and those with `sequences` no test of it.
    #[inline(always)]
    fn aln_seq_string(
        &self,
        row: usize,
        scrn_width: u32,
        mut letters: Option<Letters<'_, impl FillSink>>,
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
        if let Some(Letters {
            sequences: Some(_),
            buffer,
            ..
        }) = letters.as_mut()
        {
            buffer.reserve(self.aln_stop().wrapping_add(1) as usize);
        }
        let (left_seg, right_seg) = (self.b.left_segs[row], self.b.right_segs[row]);
        let num_rows = self.num_rows;
        let starts = &self.ds.starts[..self.num_segs * num_rows];
        let lens = &self.ds.lens[..self.num_segs];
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
                        let start = self.ds.wide.decode(row_base + row, rel) as i64;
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
                                if row > 0 && last.1 == NARROW_ESCAPE {
                                    // The insertion's escaped start is the last one held.
                                    if let Some(coords) = letters.wide.as_mut() {
                                        coords.inserts.pop_back();
                                    }
                                }
                                last.1 = encode_screen_pos(
                                    row,
                                    abs_start,
                                    letters.wide,
                                    WideSlot::Insert,
                                );
                            }
                        } else {
                            prev_aln_pos = (aln_pos / width) as i32;
                            ttl_len = len;
                            let rel_start =
                                encode_screen_pos(row, abs_start, letters.wide, WideSlot::Insert);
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
                if let Some(Letters {
                    sequences: Some(_),
                    buffer,
                    ..
                }) = letters.as_mut()
                {
                    let fill_ch = if seg < left_seg || seg > right_seg {
                        b' '
                    } else {
                        b'-'
                    };
                    let new_len = buffer.len() + seg_len as usize;
                    buffer.resize(new_len, fill_ch);
                }
                aln_pos = aln_pos.wrapping_add(len);
                continue;
            }
            let fill_ch = if seg < left_seg || seg > right_seg {
                b' '
            } else {
                b'-'
            };
            let start = self.ds.wide.decode(row_base + row, rel) as i64;
            let stop = seg_stop(kind, start, len);
            if let Some(Letters {
                sequences: Some(sequences),
                buffer,
                fills,
                ..
            }) = letters.as_mut()
            {
                buff.clear();
                let (from, to) = (kind.seq_pos(start as u64), kind.seq_pos(stop as u64));
                self.seq_string(row, from, to, *sequences, &mut buff)?;
                let buf_len = (buff.len() as u32).min(seg_len);
                buffer.extend_from_slice(&buff);
                if buf_len < seg_len {
                    fills.fill(buffer.len() as u32, seg_len - buf_len);
                    let new_len = buffer.len() + (seg_len - buf_len) as usize;
                    buffer.resize(new_len, fill_ch);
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
    /// and the insertions): the row's `RowString`, its positions that 32 bits do not hold added
    /// to `wide` (the section's; rows in order).
    pub(crate) fn whole_aln_seq_string(
        &self,
        row: usize,
        scrn_width: u32,
        sequences: &dyn Sequences,
        wide: &mut WideRows,
    ) -> io::Result<RowString> {
        // Each screen deque allocated once, at the row's screen count.
        let screens = self.screen_count(row, scrn_width);
        let mut buffer = Vec::new();
        let mut inserts = VecDeque::new();
        let mut lefts = VecDeque::with_capacity(screens);
        let mut rights = VecDeque::with_capacity(screens);
        let mut wide_inserts: Option<Box<WideRowCoords>> = None;
        let mut wide_screens: Option<Box<WideRowCoords>> = None;
        let letters = Letters {
            sequences: Some(sequences),
            buffer: &mut buffer,
            inserts: &mut inserts,
            wide: &mut wide_inserts,
            fills: (),
        };
        let sink = RowScreens {
            row,
            lefts: &mut lefts,
            rights: &mut rights,
            wide: &mut wide_screens,
        };
        self.aln_seq_string(row, scrn_width, Some(letters), sink)?;
        wide.push(
            row,
            match (wide_screens, wide_inserts) {
                (None, None) => None,
                (Some(w), None) | (None, Some(w)) => Some(w),
                (Some(mut ws), Some(wi)) => {
                    ws.inserts = wi.inserts;
                    Some(ws)
                }
            },
        );
        Ok(RowString {
            buffer,
            inserts,
            lefts,
            rights,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:244-276
    /// The insertions of row `row` that `GetWholeAlnSeqString` records in an anchored map
    /// (`RowString::inserts`, as `whole_aln_seq_string` records them; none without an anchor),
    /// with no letter read and no per-line coordinate (`buffer`, `lefts` and `rights` empty): the
    /// insertions whose reads the display makes block by block (`super::display_reads`). Their
    /// positions that 32 bits do not hold are added to `wide` (rows in order).
    pub(crate) fn row_inserts(&self, row: usize, wide: &mut WideRows) -> io::Result<RowString> {
        let mut buffer = Vec::new();
        let mut inserts = VecDeque::new();
        let mut wide_inserts: Option<Box<WideRowCoords>> = None;
        let letters = Letters {
            sequences: None,
            buffer: &mut buffer,
            inserts: &mut inserts,
            wide: &mut wide_inserts,
            fills: (),
        };
        self.aln_seq_string(row, 0, Some(letters), FnScreenSink(|_, _| {}))?;
        wide.push(row, wide_inserts);
        Ok(RowString {
            buffer,
            inserts,
            lefts: VecDeque::new(),
            rights: VecDeque::new(),
        })
    }

    /// The letters of `GetWholeAlnSeqString` of row `row` without per-line coordinates
    /// (`whole_aln_seq_string`'s `buffer` where `scrn_width` is 0), in place of the bytes `out`
    /// holds (`aln_letters_into` of `out` emptied), which the caller keeps to reuse: the rows of
    /// the tabular formats, which read nothing else of the `RowString` (in an anchored map its
    /// insertions are not kept).
    pub(crate) fn whole_aln_letters(
        &self,
        row: usize,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        out.clear();
        self.aln_letters_into(row, sequences, out)
    }

    /// The letters of `GetWholeAlnSeqString` of row `row` (`whole_aln_seq_string`'s `buffer`, of
    /// screens of width 0: the XML reports'), added to `out` after the bytes it holds, so that the
    /// rows of many HSPs share one buffer (`blast_formatter::structured`'s made `Hit`s).
    pub(crate) fn aln_letters_into(
        &self,
        row: usize,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        self.letters_into(row, sequences, out, ())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-299
    /// `whole_aln_letters` of row `row`, with the columns of its segments where it has letters
    /// that the gap character fills past the letters that its sequence holds (`GetSeqString`
    /// gives fewer than the segment's length: a record shorter than the Seq-align's row) added to
    /// `fills` (columns from the row's first, the first byte of `out`, which it empties; at most
    /// one run a segment, as a run that starts where the one before ends extends it, after the
    /// runs that `fills` holds): the rows of `read_aln_rows`, blast_formatter's pairwise HSPs and
    /// TBLASTN's of a found query, whose `-` there is a residue of the row (blast_formatter's
    /// stored gaps, `residue_gaps`; the columns where TBLASTN's masks go, `found_query_rows`).
    pub(crate) fn whole_aln_row(
        &self,
        row: usize,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
        fills: &mut ColumnRuns,
    ) -> io::Result<()> {
        out.clear();
        self.letters_into(row, sequences, out, fills)
    }

    /// `aln_letters_into`, with the columns that the gap character fills past the sequence's
    /// letters noted in `fills` (`whole_aln_row`, whose `out` is empty: its columns count from
    /// its first byte; `()` notes none): one body, whose instance without fills is
    /// `aln_letters_into`'s, and whose `fills` is called only where a segment is filled.
    fn letters_into(
        &self,
        row: usize,
        sequences: &dyn Sequences,
        out: &mut Vec<u8>,
        fills: impl FillSink,
    ) -> io::Result<()> {
        let mut inserts = VecDeque::new();
        let mut wide = None;
        let letters = Letters {
            sequences: Some(sequences),
            buffer: out,
            inserts: &mut inserts,
            wide: &mut wide,
            fills,
        };
        self.aln_seq_string(row, 0, Some(letters), FnScreenSink(|_, _| {}))
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:481-485
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:612-624
    /// The segments of a map without an anchor where row `row` has letters (`GetStart` is not
    /// -1), in the map's order: each one's first column (`GetAlnStart`) and its columns
    /// (`GetLen`).
    pub(crate) fn letter_segments(&self, row: usize) -> impl Iterator<Item = (u32, u32)> + '_ {
        debug_assert!(self.anchor.is_none(), "a map without an anchor");
        (0..self.num_segs)
            .filter(move |&seg| self.raw_start(row, seg) >= 0)
            .map(move |seg| (self.aln_start(seg), self.ds.lens[seg]))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:244-283
    /// The reads of `GetWholeAlnSeqString` of row `row`: `GetSeqString` of each segment that the
    /// row is in, in order, from its start to its start plus its length less 1 (`seq_from - 1`
    /// for a segment of 0 letters, in the unsigned `TSeqPos`), in the row's positions
    /// (`AlignRow`), given to `read` (`aln_seq_string`'s calls of `seq_string`). A map with an
    /// anchor (`set_anchor`, the anchored query-anchored views) reads no segment where the anchor
    /// row has none: there the row's letters are an insertion, which `GetWholeAlnSeqString`
    /// records without reading them.
    pub(crate) fn seq_string_reads<E>(
        &self,
        row: usize,
        mut read: impl FnMut(u64, u64) -> Result<(), E>,
    ) -> Result<(), E> {
        let width = self.width(row);
        let kind = AlignRow::of(row);
        for seg in 0..self.num_segs {
            if self
                .anchor
                .is_some_and(|anchor| self.ds.starts[seg * self.num_rows + anchor] == DENSEG_GAP)
            {
                continue;
            }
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
        self.aln_seq_string(row, scrn_width, None::<Letters<'_, ()>>, FnScreenSink(emit))
    }

    /// `GetSeqString` of `buffer`, `row`, `seq_from` and `seq_to`: the letters `seq_from..=seq_to` of the row's
    /// sequence (`Sequences::letters`, its plus strand; where the sequence's vector has a size,
    /// `Sequences::size`, those that `GetSeqData` reads of it, `row_letters::seq_string_range`:
    /// none on a minus-strand row whose `seq_to` is at or past its end), reverse-complemented on a minus-strand row
    /// (the `eStrand_Minus` sequence vector, `x_GetSeqVector`; a protein's reversed alone),
    /// translated on a row of width 3
    /// with the row's genetic code (`Sequences::genetic_code`; `SetGenCode`, showalign.cpp:
    /// 2100-2101).
    ///
    /// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:554-557
    /// A row of width 3 whose slice is not whole codons (one clipped at the end of a protein
    /// Bioseq that NCBI's scope finds for a nucleotide row, `blast_formatter`'s archive) throws
    /// `TranslateNAToAA` (`TranslateNaToAa`): outfmt 0 skips its HSP (`read_aln_rows`,
    /// `PairwiseEdge::NullbSkipTranslate`) and `super::write_section` its group, as NCBI's `try`
    /// does. A segment of length 0 (an HSP of length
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
        let read = letter_range(row, plus, seq_from, seq_to, || sequences.size(key));
        if self.width(row) == 3 {
            let mut nucleotides = Vec::new();
            if let Some((from, to)) = read {
                sequences.letters(key, from, to, &mut nucleotides);
            }
            let (_, code) = translation(nucleotides.len(), || sequences.genetic_code(row == 0))?;
            let reversed = !plus && sequences.is_protein(key);
            if reversed {
                // NCBI reference (598d8ae6): c++/src/objmgr/seq_vector.cpp:1150-1158
                // A protein Bioseq read as nucleotides (one that NCBI's scope finds for a
                // nucleotide row): its minus strand is reversed, not complemented, then
                // translated codon by codon in order.
                nucleotides.reverse();
            }
            // One call for both strands, so that `translate` stays inlined here.
            code.translate(&nucleotides, !plus && !reversed, out);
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

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
/// The plus-strand letters `from..=to` that `GetSeqString` of row `row` (on the plus strand
/// where `plus`, else the minus) reads from `seq_from` to `seq_to`: none for a segment of 0
/// letters (`seq_to + 1` is `seq_from` in the row's positions, `AlignRow`); where the row's
/// sequence vector has a size (`size()`), those that `GetSeqData` reads of it
/// (`row_letters::seq_string_range`); else all of them. One owner for the letters' read
/// (`AlnMap::seq_string`) and the reads of the display that blast_formatter replays before the
/// report (`LetterCache::display_end`), whose letters' number places the next insertion.
#[inline(always)]
pub(crate) fn letter_range(
    row: usize,
    plus: bool,
    seq_from: u64,
    seq_to: u64,
    size: impl FnOnce() -> Option<u64>,
) -> Option<(u64, u64)> {
    if AlignRow::of(row).seq_pos(seq_to.wrapping_add(1)) == seq_from {
        None
    } else {
        match size() {
            Some(size) => {
                crate::report::row_letters::seq_string_range(size, !plus, seq_from, seq_to)
                    .map(|(from, end)| (from, end - 1))
            }
            None => Some((seq_from, seq_to)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:554-557
/// The translation that `GetSeqString` makes of the `nucleotides` letters a row of width 3 reads:
/// the number of its amino acids and the row's code (`code()`, asked after the length passes),
/// or its throw: `TranslateNaToAa` where they are not whole codons, `UnknownGeneticCode` without
/// a code. One owner for the letters' read (`AlnMap::seq_string`) and the reads of the display
/// that blast_formatter replays before the report (`super::display_reads`,
/// `LetterCache::display_end`).
#[inline(always)]
pub(crate) fn translation<C>(
    nucleotides: usize,
    code: impl FnOnce() -> Option<C>,
) -> io::Result<(usize, C)> {
    if !nucleotides.is_multiple_of(3) {
        return Err(io::Error::other(TranslateNaToAa));
    }
    let Some(code) = code() else {
        return Err(io::Error::other(UnknownGeneticCode));
    };
    Ok((nucleotides / 3, code))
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1281-1283
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
/// Decodes the two rows of `aln` in order as outfmt 0's `CAlnVec::GetWholeAlnSeqString` over
/// `letters` (a translated row in the genetic codes that `letters` gives), each with the columns
/// of its segments that the gap character fills past the letters that its Bioseq holds
/// (`AlnMap::whole_aln_row`): the row (`Err`) of width 3 that throws `TranslateNAToAA` (a slice
/// clipped at the end of its Bioseq that is not whole codons, as a protein Bioseq that NCBI's
/// scope finds for a nucleotide row gives), whose HSP outfmt 0 skips
/// (`report::pairwise::PairwiseEdge::NullbSkipTranslate`); another error is a row whose letters
/// do not read. The one reader of such rows: blast_formatter's and those of TBLASTN's subjects
/// whose Bioseq NCBI's scope finds as a query (line RG item X7-3).
pub(crate) fn read_aln_rows(
    aln: &AlnMap<'_>,
    letters: &dyn Sequences,
) -> io::Result<Result<AlnRows, usize>> {
    let mut rows = AlnRows::default();
    for (row, (out, fills)) in rows.letters.iter_mut().zip(&mut rows.fills).enumerate() {
        match aln.whole_aln_row(row, letters, out, fills) {
            Ok(()) => {}
            Err(error) if TranslateNaToAa::is(&error) => return Ok(Err(row)),
            Err(error) => return Err(error),
        }
    }
    Ok(Ok(rows))
}

/// The two rows of an HSP's map (`read_aln_rows`): each row's letters and the columns of its
/// segments that the gap character fills past the letters that its Bioseq holds.
#[derive(Default)]
pub(crate) struct AlnRows {
    pub(crate) letters: [Vec<u8>; 2],
    pub(crate) fills: [ColumnRuns; 2],
}
