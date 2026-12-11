//! The one owner of a subject position that outlives a chunk: [`SubjectPos`], a position or a
//! length in the full subject (the full frame in the translated programs), and [`ChunkOrigin`],
//! the first letter of a chunk in that subject, whose [`ChunkOrigin::to_full`] and
//! [`ChunkOrigin::to_local`] are the only additions and subtractions of a chunk's origin.
//!
//! NCBI keeps these values in `Int4` (core/blast_hits.h `BlastSeg`, core/blast_engine.c's
//! `SubjectSplitStruct`), so its searches stop at subjects of `INT4_MAX` letters. LOSAT widens
//! them to `i64`: every value NCBI computes for a shorter subject is the same, and a longer
//! subject (2^31 letters or more) gets the exact value NCBI's `Int4` cannot hold. Signed, as
//! NCBI's: some intermediates (an HSP of length 0 or less of the one-hit word finder, the frame
//! arithmetic of the translated programs) go below 0 before their final adjustment.
//!
//! Positions inside one chunk stay `i32` (every scan, extension, lookup and alignment kernel):
//! a chunk holds at most `MAX_DBSEQ_LEN` letters ([`super::subject_split::MAX_DBSEQ_LEN`]).

/// A position or length in the full subject (the full frame of a translated subject); see the
/// module documentation.
pub type SubjectPos = i64;

/// The first letter of a subject chunk in the full subject (NCBI's `backup->offset`,
/// core/blast_engine.c `s_GetNextSubjectChunk`; the split offset of `Blast_HSPListsMerge`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ChunkOrigin(u64);

impl ChunkOrigin {
    /// The origin of a chunk that starts at letter `offset` of the full subject.
    #[inline]
    pub const fn new(offset: u64) -> Self {
        ChunkOrigin(offset)
    }

    /// The origin of a chunk that starts at letter `offset` (an in-memory index) of the full
    /// subject.
    #[inline]
    pub fn from_index(offset: usize) -> Self {
        Self::new(offset as u64)
    }

    /// The origin as a full-subject position.
    #[inline]
    pub const fn pos(self) -> SubjectPos {
        self.0 as SubjectPos
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3037-3051
    /// The full-subject position of the chunk-local position `local` (`Blast_HSPListAdjustOffsets`
    /// adds the chunk's offset to an HSP's subject offset, end and gapped start). `local` may be
    /// negative (NCBI's `Int4` offsets before the chunk), as the result may be.
    #[inline]
    pub const fn to_full(self, local: i32) -> SubjectPos {
        self.pos() + local as SubjectPos
    }

    /// The chunk-local position of the full-subject position `full`: the inverse of
    /// [`ChunkOrigin::to_full`], for a position within `i32` of the origin (a chunk holds at most
    /// `MAX_DBSEQ_LEN` letters). Its callers arrive with the engines' full-subject positions
    /// (step P2 of line RG-D2: BLASTN's traceback windows); the round trips are tested now.
    #[cfg_attr(not(test), allow(dead_code))]
    #[inline]
    pub fn to_local(self, full: SubjectPos) -> i32 {
        let local = full - self.pos();
        debug_assert!(
            i32::try_from(local).is_ok(),
            "a position within i32 of its chunk's origin"
        );
        local as i32
    }
}

/// A bound that a chunk merge sets from the merged HSPs' own bounds (their minimum start, their
/// maximum end, the gapped start of one of them), for an HSP whose subject field is still `i32`:
/// such a bound is one of that HSP type's own values, so it fits.
#[inline]
pub(crate) fn merged_bound_i32(pos: SubjectPos) -> i32 {
    debug_assert!(
        i32::try_from(pos).is_ok(),
        "a merged bound is one of the merged HSPs' own i32 bounds"
    );
    pos as i32
}

/// A row of a pairwise Seq-align (`CSeq_align::TDim`): the query's, 0, and the subject's, 1
/// (any row after 0). The formatters hold its positions (Owner 2026-11-30 Q-LS-OUT=A): the
/// query's in NCBI's types, `TSeqPos` (`u32`) and `TSignedSeqPos` or `int` (`i32`), so that they
/// wrap where NCBI's do (a query row that ends at 2^31 or past it); a subject's at their values,
/// also past 2^31 and 2^32. The one owner of that rule: the archive reader's ranges
/// (`report::serial::seqalign_read`), the aligned-row strings (`AlnMap::aln_seq_string`) and the
/// printed positions of every archive output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AlignRow {
    /// Row 0.
    Query,
    /// Row 1 (any row after 0).
    Subject,
}

impl AlignRow {
    /// The kind of row `row` (0 the query).
    #[inline]
    pub(crate) const fn of(row: usize) -> Self {
        if row == 0 {
            AlignRow::Query
        } else {
            AlignRow::Subject
        }
    }

    /// A position of the row computed in 64 bits, as the row holds it: the query's low 32 bits
    /// (NCBI's `TSeqPos`: a stop of 0 less 1 is 2^32 - 1), a subject's value.
    #[inline]
    pub(crate) const fn seq_pos(self, pos: u64) -> u64 {
        match self {
            AlignRow::Query => pos & u32::MAX as u64,
            AlignRow::Subject => pos,
        }
    }

    /// The highest position of the row (`GetSeqStop`) computed in 64 bits from a start and a
    /// length, as the row holds it: where an interval of the row runs backwards (`wrapped`: a
    /// Std-seg interval whose `to` is below its `from`, every position of the row below 2^32, so
    /// that NCBI's `TSeqPos` length wraps), NCBI's `TSeqPos` in either row (the low 32 bits: that
    /// interval's `to`), else [`AlignRow::seq_pos`].
    #[inline]
    pub(crate) const fn seq_stop(self, stop: u64, wrapped: bool) -> u64 {
        if wrapped {
            AlignRow::Query.seq_pos(stop)
        } else {
            self.seq_pos(stop)
        }
    }

    /// A signed position of the row computed in 64 bits, as the row holds it: the query's low 32
    /// bits as NCBI's `TSignedSeqPos` or `int` (2^31 is -2^31), a subject's value.
    #[inline]
    pub(crate) const fn signed_pos(self, pos: i64) -> i64 {
        match self {
            AlignRow::Query => pos as i32 as i64,
            AlignRow::Subject => pos,
        }
    }

    /// The printed position of the zero-based position `pos` of the row: the query's
    /// [`query_one_based`], a subject's `pos + 1` (the -1 sentinel, `u64::MAX`, gives 0 as
    /// NCBI's 2^32 - 1 does).
    #[inline]
    pub(crate) const fn one_based(self, pos: u64) -> i64 {
        match self {
            AlignRow::Query => query_one_based(pos) as i64,
            AlignRow::Subject => pos.wrapping_add(1) as i64,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1595-1627
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1031-1062
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:228-259
/// The printed position of the zero-based position `pos` of the query row: NCBI's `TSeqPos`
/// plus 1 stored in an `int` (a line's first and last of outfmt 0-4, the tabular `qstart` and
/// `qend`, the XML `query-from` and `query-to`), wrapping where the row ends at 2^31 or past it.
#[inline]
pub(crate) const fn query_one_based(pos: u64) -> i32 {
    (pos as u32).wrapping_add(1) as i32
}

/// NCBI's -1 (`u64::MAX` in 64 bits) stored by [`narrow`]: 2^32 - 1, NCBI's `TSeqPos` -1 (a gap's
/// start in a Dense-seg, a row without a position on a line).
pub(crate) const NARROW_NONE: u32 = u32::MAX;

/// What [`narrow`] stores for a position that 32 bits do not hold (2^32 - 2 or more): the table
/// keeps the position in its side list ([`WidePositions`], or a row's queues).
pub(crate) const NARROW_ESCAPE: u32 = u32::MAX - 1;

/// The one owner of a position stored in 32 bits in a table of many, as the query-anchored
/// reports keep them (an HSP's segments, the matches of a merge, the cells of a Dense-seg, a
/// row's per-line coordinates and insertions): every position below [`NARROW_ESCAPE`] is stored
/// as its own `u32` value (dev's `u32` tables: no origin, nothing added) and NCBI's -1
/// (`u64::MAX`) as [`NARROW_NONE`]; any other position, `None`, is stored as [`NARROW_ESCAPE`]
/// with its value in the table's side list. Every ordinary input fits, so its side lists stay
/// empty. One comparison: `pos + 1` takes -1 to 0.
#[inline(always)]
pub(crate) const fn narrow(pos: u64) -> Option<u32> {
    if pos.wrapping_add(1) <= NARROW_ESCAPE as u64 {
        Some(pos as u32)
    } else {
        None
    }
}

/// The position that [`narrow`] stored as `stored`: `None` for [`NARROW_ESCAPE`], whose value the
/// table's side list holds.
#[inline(always)]
pub(crate) const fn widen(stored: u32) -> Option<u64> {
    match stored {
        NARROW_ESCAPE => None,
        NARROW_NONE => Some(u64::MAX),
        _ => Some(stored as u64),
    }
}

/// The side list of a table of positions stored by [`narrow`], read by cell: the position of each
/// cell stored as [`NARROW_ESCAPE`], in the order of the cells. Empty for every ordinary input.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct WidePositions(Vec<(usize, u64)>);

impl WidePositions {
    /// `pos` as cell `cell` of the table stores it ([`narrow`]), held here when escaped.
    #[inline(always)]
    pub(crate) fn encode(&mut self, cell: usize, pos: u64) -> u32 {
        match narrow(pos) {
            Some(stored) => stored,
            None => self.hold(cell, pos),
        }
    }

    /// The position of cell `cell`, which the table stores as `stored` ([`widen`]).
    #[inline(always)]
    pub(crate) fn decode(&self, cell: usize, stored: u32) -> u64 {
        match widen(stored) {
            Some(pos) => pos,
            None => self.held(cell),
        }
    }

    #[cold]
    #[inline(never)]
    fn hold(&mut self, cell: usize, pos: u64) -> u32 {
        match self.0.binary_search_by_key(&cell, |&(held, _)| held) {
            Ok(index) => self.0[index].1 = pos,
            Err(index) => self.0.insert(index, (cell, pos)),
        }
        NARROW_ESCAPE
    }

    #[cold]
    #[inline(never)]
    fn held(&self, cell: usize) -> u64 {
        let index = self
            .0
            .binary_search_by_key(&cell, |&(held, _)| held)
            .expect("an escaped position is held");
        self.0[index].1
    }

    pub(crate) fn clear(&mut self) {
        self.0.clear();
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Appends `positions` to the table's `cells`, each stored as [`WidePositions::encode`]
    /// stores it at the cell it takes.
    #[inline]
    pub(crate) fn push_cells(
        &mut self,
        cells: &mut Vec<u32>,
        positions: impl IntoIterator<Item = u64>,
    ) {
        let first = cells.len();
        cells.extend(
            positions
                .into_iter()
                .enumerate()
                .map(|(index, pos)| self.encode(first + index, pos)),
        );
    }

    /// Stores each held position that is a negative `SubjectPos` (one below -1: [`narrow`] stores
    /// -1 itself as [`NARROW_NONE`]) as [`NARROW_NONE`] in `cells`, the table's, and drops it
    /// from the side list: for a table whose gaps are every negative start (the report's
    /// Dense-seg of an HSP, `query_anchored::Denseg::set_pair`).
    #[cold]
    #[inline(never)]
    pub(crate) fn negatives_to_none(&mut self, cells: &mut [u32]) {
        self.0.retain(|&(cell, pos)| {
            let negative = (pos as SubjectPos) < 0;
            if negative {
                cells[cell] = NARROW_NONE;
            }
            !negative
        });
    }

    /// Moves each held position to the cell `to` gives for its cell, for a table whose cells
    /// move (a Dense-seg reversed, or without its empty rows).
    pub(crate) fn move_cells(&mut self, to: impl Fn(usize) -> usize) {
        if self.0.is_empty() {
            return;
        }
        for (cell, _) in &mut self.0 {
            *cell = to(*cell);
        }
        self.0.sort_unstable_by_key(|&(cell, _)| cell);
    }
}

/// Appends the cells of `starts`, a Dense-seg's starts in NCBI's `Int4` (`TSignedSeqPos`), to
/// `cells`, or nothing where a start is below -1 (false: the caller refuses it). A start of -1
/// to 2^31 - 1 stored by [`narrow`] is its own 32 bits (-1 is [`NARROW_NONE`]), so the cells are
/// a copy of the starts' bits and need no side list.
#[inline]
pub(crate) fn int4_cells(starts: &[i32], cells: &mut Vec<u32>) -> bool {
    if starts.iter().fold(0, |low, &start| low.min(start)) < -1 {
        return false;
    }
    cells.extend(starts.iter().map(|&start| start as u32));
    true
}

/// The starts of a table stored by [`narrow`] (`cells`, one a start) with their side list
/// (`wide`): what a table of starts copies from another (a Dense-seg's into a report's) and
/// compares with another, slice to slice.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct StoredStarts<'a> {
    pub(crate) cells: &'a [u32],
    pub(crate) wide: &'a WidePositions,
}

impl<'a> StoredStarts<'a> {
    /// The start of cell `cell` (NCBI's -1, `u64::MAX` as a `SubjectPos` -1, for a gap).
    #[inline(always)]
    pub(crate) fn get(self, cell: usize) -> SubjectPos {
        self.wide.decode(cell, self.cells[cell]) as SubjectPos
    }

    /// The starts of a two-row Dense-seg by segment, the query's then the subject's, each as
    /// [`get`](Self::get) gives it: the cells two at a time, each decoded in place (an escaped
    /// start read from the side list, cold). A last cell without its pair is not given.
    #[inline(always)]
    pub(crate) fn pairs(self) -> impl ExactSizeIterator<Item = [SubjectPos; 2]> + 'a {
        let wide = self.wide;
        self.cells
            .as_chunks::<2>()
            .0
            .iter()
            .enumerate()
            .map(move |(segment, &[query, subject])| {
                [
                    wide.decode(2 * segment, query) as SubjectPos,
                    wide.decode(2 * segment + 1, subject) as SubjectPos,
                ]
            })
    }

    /// Sets a table's `cells` and side list `wide` to these starts, reusing their room: the cells
    /// a slice copy, the side list (empty for every ordinary input) replaced whole, so no entry
    /// of the table's earlier starts stays.
    #[inline]
    pub(crate) fn copy_into(self, cells: &mut Vec<u32>, wide: &mut WidePositions) {
        cells.clear();
        cells.extend_from_slice(self.cells);
        wide.0.clone_from(&self.wide.0);
    }
}

/// The lengths of a report's subjects by subject (a subject index or a slot), as many as the
/// report has subjects, each stored as dev's 4-byte tables held it: by [`narrow`] (NCBI's -1 of a
/// subject that no Bioseq holds as [`NARROW_NONE`]), a length of 2^32 - 2 letters or more in the
/// side list ([`WidePositions`]), empty for every ordinary input. [`SubjectLengths::get`] gives
/// each length back as it was stored, any [`SubjectPos`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SubjectLengths {
    stored: Vec<u32>,
    wide: WidePositions,
}

impl SubjectLengths {
    /// No lengths, with room for `capacity` subjects.
    pub(crate) fn with_capacity(capacity: usize) -> Self {
        SubjectLengths {
            stored: Vec::with_capacity(capacity),
            wide: WidePositions::default(),
        }
    }

    /// `count` subjects of length 0, each set later (`SubjectLengths::set`).
    pub(crate) fn zeroed(count: usize) -> Self {
        SubjectLengths {
            stored: vec![0; count],
            wide: WidePositions::default(),
        }
    }

    /// Adds the length of the next subject.
    #[inline]
    pub(crate) fn push(&mut self, length: SubjectPos) {
        let stored = self.wide.encode(self.stored.len(), length as u64);
        self.stored.push(stored);
    }

    /// Sets the length of the subject `index`.
    #[inline]
    pub(crate) fn set(&mut self, index: usize, length: SubjectPos) {
        self.stored[index] = self.wide.encode(index, length as u64);
    }

    /// The length of the subject `index`.
    #[inline]
    pub(crate) fn get(&self, index: usize) -> SubjectPos {
        self.wide.decode(index, self.stored[index]) as SubjectPos
    }
}

#[cfg(test)]
#[path = "subject_pos_tests.rs"]
mod tests;
