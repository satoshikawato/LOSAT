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

#[cfg(test)]
#[path = "subject_pos_tests.rs"]
mod tests;
