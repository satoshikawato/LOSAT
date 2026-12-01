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

#[cfg(test)]
#[path = "subject_pos_tests.rs"]
mod tests;
