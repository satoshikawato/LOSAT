//! The chunks of a database sequence searched with hard ranges (`-db_hard_mask`): NCBI's
//! `SubjectSplitStruct` and `s_GetNextSubjectChunk` (core/blast_engine.c:122-310) with
//! `mask_type` equal to `eHardSubjMasking`, and the overlap of the merge after each chunk
//! (blast_engine.c:579-584), as arithmetic on the hard ranges.
//!
//! The one owner of the hard chunks (series NP, M4a-2b review S1): BLASTN's preliminary stage
//! searches these chunks (`algorithm::blastn::blast_engine::run::next_hard_chunk` turns each into
//! the engine's chunk), and LOSAT's refusals of `-db_hard_mask` read them
//! (`blastinput::db_mask::HardMaskShape::of_scan`), so the two cannot disagree. The chunks of a subject
//! without hard ranges (unmasked or soft-masked, `run::SubjectSplitState::next_chunk`) keep their
//! own copy of the same arithmetic on `&full_range`, for the default path's code: the one
//! function for both cost the chunk loop's closure 280,200 more instructions (14 per subject) in
//! a 20,000-subject megablast search (callgrind, release builds; review 2 S1 of M4a-2b), and
//! `run::tests::hard_masked_chunks_follow_ncbi_s_get_next_subject_chunk` holds both copies to one
//! C model of `s_GetNextSubjectChunk`. [`MAX_DBSEQ_LEN`] and [`DBSEQ_CHUNK_OVERLAP`] are the one
//! copy of NCBI's two macros for every program.

use crate::core::blast_encoding::COMPRESSION_RATIO;

use crate::core::subject_pos::SubjectPos;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54
/// The longest chunk of a subject (NCBI's `MAX_DBSEQ_LEN`).
pub const MAX_DBSEQ_LEN: usize = 5_000_000;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:190-192
/// The overlap of a subject's consecutive chunks within one range (NCBI's `DBSEQ_CHUNK_OVERLAP`).
pub const DBSEQ_CHUNK_OVERLAP: usize = 100;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:197-218
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:280-306
// `get_data()` starts one `TSeqPos` before the first mask, so its `SSeqRange` pairs are
// (the spare value, start 0), (end 0, start 1), ..., (end n-1, the spare value after the
// last): with `tmp[0].left` at 0 and the last `right` the length, the complement of the
// masks in the order they are stored, the `TSeqPos` values read as `Int4`. Unsorted or
// overlapping masks give inverted members, which the scan skips (`masksubj.inl:43-60`);
// nothing is sorted or merged (decision D3 of M4a-2).
/// The `seq_ranges` of a database sequence of `length` letters with the stored masks `masks`
/// (`[start, end)`, in the order stored): their complement in that order, one range more than
/// the masks, into `ranges`, which it replaces. A search with `-db_soft_mask` takes them as the
/// sequence's soft ranges, one with `-db_hard_mask` as its hard ranges (blast_engine.c:165-176).
pub fn complement_masks(masks: &[(u32, u32)], length: usize, ranges: &mut Vec<(i32, i32)>) {
    ranges.clear();
    let mut left = 0i32;
    for &(start, end) in masks {
        ranges.push((left, start as i32));
        left = end as i32;
    }
    ranges.push((left, length as i32));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
// The scan reads the ranges in the order of the list and passes over an inverted one
// (`s_DetermineScanningOffsets`).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:279-308
// The cut of the ranges for a chunk raises the left of the first one only.
/// Whether the masks are stored in the order of their start, each ending where it starts or after.
/// Then no scan of the ranges of [`complement_masks`] goes back, whether the masks are apart,
/// touch, overlap or nest: a range between two masks that overlap is inverted, and every range
/// starts at a mask's end, at or past every start so far. The same holds in every chunk of a
/// sequence over [`MAX_DBSEQ_LEN`], where the start order is needed: masks out of it whose ranges
/// ascend in the whole sequence can still give a chunk after the first a range that starts before
/// the chunk. Out of this order a scan can go back.
pub fn masks_in_start_order(masks: &[(u32, u32)]) -> bool {
    masks.iter().all(|&(start, end)| start <= end)
        && masks.windows(2).all(|pair| pair[0].0 <= pair[1].0)
}

/// One chunk of a subject's hard ranges ([`HardSplitState::next_chunk`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HardChunk {
    /// `backup->offset`: the chunk's first letter in the subject, a multiple of
    /// `COMPRESSION_RATIO` in BLASTN (`next` itself in the protein programs).
    pub offset: usize,
    /// `subject->length`: NCBI's `Int4` `right - offset`, the chunk's letters where its hard range
    /// is in order, 0 for a range of no letters (a mask at 0, masks that touch) and negative for an
    /// inverted range (the end of a mask past the start of the next: masks that overlap or nest,
    /// searched by the protein programs in any order, series NP M4b-3b, and by the translated
    /// programs in start order, M4b-3c part 2). [`HardChunk::letters`] is the
    /// letters a chunk holds.
    pub length: i32,
    /// `residual`: the letters before the chunk's hard range (`next % COMPRESSION_RATIO`),
    /// where its scan starts (`seq_ranges[0].left`).
    pub residual: usize,
    /// NCBI's "no chunking" branch: NCBI's `seq_ranges` of the chunk are the soft ranges, the
    /// full range `[0, subject length)`, also where the chunk is shorter (a mask that runs to the
    /// end after a chunk from the start, SURVEY §7.1 of M4a-2). LOSAT's search scans every chunk
    /// from its residual (`[0, length)` here): where the chunk is shorter than the subject that
    /// is the approved NCBI defect of `blastinput::db_mask::TAIL_MASK_SEARCHED_WORD`, below whose
    /// word `HardMaskShape::TailMask` refuses the sequence in BLASTN (series NP, M4a-2c; the
    /// protein and translated programs at every word, M4b-3).
    pub full_range: bool,
    /// The hard range the chunk is cut from (`hm_index` when it is cut).
    pub range: usize,
    /// The overlap that the merge after the chunk takes: 0 where the chunk starts at the left of
    /// the hard range at `hm_index`, else `chunk_overlap`.
    pub overlap: usize,
    /// The chunk ends the last hard range: NCBI reads the overlap's range one past the list
    /// (blast_engine.c:579-580; another sequence's mask end, or unset memory, SURVEY §7.3 of
    /// M4a-2). The overlap is then LOSAT's: the full range's end, which no chunk starts at, gives
    /// `chunk_overlap`, as the unmasked search's `(&full_range)[1]`.
    pub overlap_past_list: bool,
}

impl HardChunk {
    /// The letters of the chunk: its length, or none where the length is negative.
    pub fn letters(&self) -> usize {
        usize::try_from(self.length).unwrap_or(0)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:122-143
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:171-179
/// `SubjectSplitStruct` of a subject with hard ranges: its full range's end, its hard ranges
/// (the complement of its masks in the order stored, [`complement_masks`]), `hm_index` and
/// `next`. Its soft ranges are the full range (blast_engine.c:162-164). The first hard range
/// starts at 0 (`BlastSeqBlkSetSeqRanges` sets `tmp[0].left` to 0), so `next` starts at 0. A
/// search's worker keeps one, its ranges empty outside a hard-masked sequence.
#[derive(Debug, Default)]
pub struct HardSplitState {
    /// The full range's end: the subject's length ([`SubjectPos`], NCBI's `Int4` widened).
    full_right: SubjectPos,
    /// The hard ranges of the sequence being cut (empty outside one; the buffer is kept).
    pub ranges: Vec<(i32, i32)>,
    hm_index: usize,
    /// The next chunk's first letter in the subject ([`SubjectPos`]).
    next: SubjectPos,
    /// `is_nucleotide` (`Blast_ProgramIsNucleotide`): BLASTN's chunks start at a multiple of
    /// `COMPRESSION_RATIO`, those of the protein programs (`residual` 0) at the range's left.
    nucleotide: bool,
}

impl HardSplitState {
    /// The hard ranges `ranges` (never empty: the complement has one range more than the masks)
    /// of a subject of `subject_len` letters, from its first chunk; `nucleotide` is NCBI's
    /// `is_nucleotide` of the program (BLASTN; not the protein programs, whose letters are not
    /// packed: blast_engine.c:448, `Blast_ProgramIsNucleotide`).
    pub fn start(&mut self, subject_len: usize, ranges: Vec<(i32, i32)>, nucleotide: bool) {
        debug_assert!(!ranges.is_empty());
        self.full_right = subject_len as SubjectPos;
        self.ranges = ranges;
        self.hm_index = 0;
        self.next = 0;
        self.nucleotide = nucleotide;
    }

    /// The end of the subject's chunks: no hard ranges (the buffer is kept).
    pub fn end(&mut self) {
        self.ranges.clear();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, with
    // `mask_type` equal to `eHardSubjMasking`
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-584
    /// The next chunk of the subject (`None`: `SUBJECT_SPLIT_DONE`): one chunk per hard range (a
    /// range above `MAX_DBSEQ_LEN` in overlapping chunks of `MAX_DBSEQ_LEN` letters), from `next -
    /// next % 4` (from `next` in a protein program), of `right - offset` letters (0 for a hard
    /// range of no letters: a mask at 0, masks that touch), scanned from the residual (NCBI scans
    /// the full range in the "no chunking" branch, [`HardChunk::full_range`]); with the overlap of
    /// the merge after it ([`HardChunk::overlap`], [`HardChunk::overlap_past_list`]). NCBI's
    /// `Int4` arithmetic: the hard range of masks that overlap or nest, or are out of the order of
    /// their start, runs from the end of one mask back to the start of the next, and its chunk's
    /// length is negative, as NCBI's (the word finders then move the diagonal offset back by it;
    /// BLASTN refuses every overlap and the translated programs refuse masks out of start order,
    /// `HardMaskShape::Unsorted`).
    pub fn next_chunk(&mut self, chunk_overlap: usize) -> Option<HardChunk> {
        if self.next >= self.full_right {
            return None;
        }
        let residual = if self.nucleotide {
            self.next % COMPRESSION_RATIO as SubjectPos
        } else {
            0
        };
        let offset = self.next - residual;
        let range = self.hm_index;
        let hard_right = SubjectPos::from(self.ranges[range].1);
        let length = if offset + (MAX_DBSEQ_LEN as SubjectPos) < hard_right {
            self.next = offset + MAX_DBSEQ_LEN as SubjectPos - chunk_overlap as SubjectPos;
            MAX_DBSEQ_LEN as i32
        } else {
            self.hm_index += 1;
            self.next = self
                .ranges
                .get(self.hm_index)
                .map_or(self.full_right, |&(left, _)| SubjectPos::from(left));
            // NCBI's `Int4` `right - offset` (negative for an inverted range).
            (hard_right - offset) as i32
        };
        let full_range = offset == 0 && residual == 0 && self.next == self.full_right;
        let next_left = self
            .ranges
            .get(self.hm_index)
            .map(|&(left, _)| SubjectPos::from(left));
        Some(HardChunk {
            offset: offset as usize,
            length,
            residual: residual as usize,
            full_range,
            range,
            overlap: if offset == next_left.unwrap_or(self.full_right) {
                0
            } else {
                chunk_overlap
            },
            overlap_past_list: next_left.is_none(),
        })
    }
}

#[cfg(test)]
#[path = "subject_split_tests.rs"]
mod tests;
