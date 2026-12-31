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
/// Whether the masks are stored in the order of their start, each ending where it starts or after
/// (as the `i32` that the ranges hold).
/// Then no scan of the ranges of [`complement_masks`] goes back, whether the masks are apart,
/// touch, overlap or nest: a range between two masks that overlap is inverted, and every range
/// starts at a mask's end, at or past every start so far. The same holds in every chunk of a
/// sequence over [`MAX_DBSEQ_LEN`], where the start order is needed: masks out of it whose ranges
/// ascend in the whole sequence can still give a chunk after the first a range that starts before
/// the chunk. Out of this order a scan can go back.
pub fn masks_in_start_order(masks: &[(u32, u32)]) -> bool {
    let mut last = 0;
    masks.iter().all(|&(start, end)| {
        let in_order = last <= start as i32 && start as i32 <= end as i32;
        last = start as i32;
        in_order
    })
}

/// The letters that the scan of a sequence (or of one frame of it) may read: its own data.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScanData {
    /// A BLASTN sequence of `letters` letters, four to a byte: `letters / 4 + 1` bytes, the last
    /// one holding the remainder (`[0, 4 * (letters / 4 + 1))` as letters).
    Packed {
        letters: usize,
        /// The letters before 0 that a scanned range may start at with the narrowest lookup word
        /// of the search ([`ScanReach::Before`]).
        lead: i64,
        /// The letters past the last one that a range may end at, inside the last byte at most:
        /// 1 where the hits are evaluated again on the unpacked letters (`-ungapped` with
        /// `-db_hard_mask`), which hold one sentinel past the last; the two-hit window with
        /// `-db_soft_mask` (0 in the one-hit search), because the diagonal table moves on by
        /// `letters` plus the window after the sequence, and a word that ends further would hide
        /// hits of the next sequence that the thread searches, and less than a word, because a
        /// word that starts past the last letter (`-word_size 4`) counts there as the first of
        /// two hits; else 4.
        past: usize,
    },
    /// A protein sequence or a translated frame of `length` residues, with the sentinel (`NULLB`)
    /// at `-1` and at `length`; `zero_words`: the query's lookup table can hold a word with the
    /// residue 0, the sentinel (`blastinput::db_mask::HardScan`); `readable`: the bytes around it
    /// that NCBI has set or mapped, `[first, end)` in the sequence's (or frame's) coordinates.
    Residues {
        length: usize,
        zero_words: bool,
        readable: (i64, i64),
    },
}

/// Where the scan of a range reads ([`scan_reach`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScanReach {
    /// The range is not scanned, or its words lie in the sequence's own data.
    Own,
    /// A protein or translated range whose words past `[0, length + 1)` each hold a sentinel and
    /// cannot hit: searched as [`clip_to_residues`] cuts it, with the same hits.
    Clipped,
    /// A BLASTN range that starts before the sequence by no more than `lead` letters: its scan
    /// finds the sequence's own matches where the lookup word of the query batch is short enough
    /// (`blastinput::db_mask::ResolvedMask::check_batch_scan`), and is then searched from 0.
    Before,
    /// A word of the range lies wholly outside the sequence's data (another sequence's letters,
    /// another frame's, or outside the buffer), or holds a sentinel that can hit: refused.
    Past,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
// NCBI scans a range `[left, right)` only where `right - left` is at least the word (computed
// here in `i64`: NCBI's `Int4` view of the stored values, widened, never wraps), and reads its
// letters `[left, right)`. A BLASTN sequence is the packed bytes of the mapped volume
// (seqsrc_seqdb.cpp:375): past its last byte lie its ambiguity data and the next sequence's.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:525-526
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1098-1101
// A protein sequence (one `NULLB` before and after each in the `.psq`) and a translated frame
// (frames adjacent, one `NULLB` between) hold one sentinel on each side, which scores
// `BLAST_SCORE_MIN` (blast_stat.c:1559-1578): a word holding it hits only through a query word
// with the residue 0 (blast_aalookup.c:503-509), `zero_words`.
/// Where the scan of the range `[left, right)` (`i64`: NCBI's `Int4` values of a stored mask,
/// widened) of words of `word` letters reads in `data`: a range shorter than a word is not
/// scanned. BLASTN: [`ScanReach::Past`] iff `left < -lead` or `right` past the last byte's letters
/// or more than `past` letters after the last one, else [`ScanReach::Before`] iff
/// `left < 0`. Protein and translated: `Past` iff a word lies wholly outside `[-1, length + 1)`
/// (`left < -word` or `right > length + word`), the range leaves `readable`, or with `zero_words`
/// it reads past `[0, length + 1)` (a sentinel word that can hit before the sequence or one past
/// its end sentinel); else [`ScanReach::Clipped`] iff it reads past `[0, length + 1)`.
pub fn scan_reach(left: i64, right: i64, word: usize, data: ScanData) -> ScanReach {
    let word = word as i64;
    if right - left < word {
        return ScanReach::Own;
    }
    match data {
        ScanData::Packed {
            letters,
            lead,
            past,
        } => {
            let end = (letters + past).min(4 * (letters / 4 + 1)) as i64;
            if left < -lead || right > end {
                ScanReach::Past
            } else if left < 0 {
                ScanReach::Before
            } else {
                ScanReach::Own
            }
        }
        ScanData::Residues {
            length,
            zero_words,
            readable: (first, end),
        } => {
            let length = length as i64;
            let outside = left < 0 || right > length + 1;
            if left < first.max(-word) || right > end.min(length + word) || (zero_words && outside)
            {
                ScanReach::Past
            } else if outside {
                ScanReach::Clipped
            } else {
                ScanReach::Own
            }
        }
    }
}

/// The letters that [`clip_to_residues`] leaves of the range `[left, right)` of a protein sequence
/// or a frame of `length` residues (below 1: none).
pub fn clipped_letters(left: i64, right: i64, length: usize) -> i64 {
    right.min(length as i64 + 1) - left.max(0)
}

/// The range `range` of a chunk at `offset` (chunk coordinates) of a protein sequence or a frame of
/// `length` residues, clamped to the residues and their end sentinel, `[0, length + 1]` of the
/// sequence ([`clamp_to_data`]): the search of a [`ScanReach::Clipped`] range (each word it drops
/// holds a sentinel and `zero_words` is false, so no hit changes; the extensions' bounds are the
/// sequence's, not the range's), and of every other range as NCBI scans it.
pub fn clip_to_residues(range: (i32, i32), offset: usize, length: usize) -> (i32, i32) {
    clamp_to_data(range, offset, length as i64 + 1)
}

/// The soft range `range` of a BLASTN sequence of `letters` letters, clamped to the letters of its
/// packed bytes, `[0, 4 * (letters / 4 + 1)]` ([`clamp_to_data`]): a range NCBI scans ends there
/// (else the search is refused, [`ScanReach::Past`]) and starts there or finds no other match
/// before it ([`ScanReach::Before`]), so no hit changes, and
/// the scan's `Int4` sums of their ends (`left + word`, `right - word`) cannot wrap.
pub fn clip_to_packed(range: (i32, i32), letters: usize) -> (i32, i32) {
    clamp_to_data(range, 0, 4 * (letters as i64 / 4 + 1))
}

/// `range` (coordinates of a chunk at `offset`) with its left clamped into `[0, end]` and its
/// right into `[-1, end]` of the sequence (`end` past its last letter), in `i64`. A range inside
/// stays as it is, one that is not scanned stays not scanned (both clamps are monotone and shrink
/// `right - left` or leave it below 1), and NCBI's choice of a chunk's ranges does not change: its
/// tests `right < start` and `left < end` of a chunk inside the sequence give the same answer for
/// each clamped value (a right below 0 stays below the first chunk's start, which a right of 0
/// would not).
fn clamp_to_data(range: (i32, i32), offset: usize, end: i64) -> (i32, i32) {
    let offset = offset as i64;
    let end = end - offset;
    let left = i64::from(range.0).clamp(-offset, end);
    let right = i64::from(range.1).clamp(-offset - 1, end);
    // Each lies between the range's own value and a bound inside the chunk's sequence, which
    // fits `i32` where the range's value does not lie inside.
    (
        i32::try_from(left).unwrap_or(range.0),
        i32::try_from(right).unwrap_or(range.1),
    )
}

/// The scanned range of a searched sequence that reads past its letters or past its chunk
/// (`blastinput::db_mask::first_past_scan`): the frame (`None` for BLASTN and the protein
/// programs) and the range `[left, right)` before any cut, in the sequence's (or frame's)
/// coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PastScan {
    pub frame: Option<i8>,
    pub left: i64,
    pub right: i64,
    /// The end of the range's chunk that it reads past, for a range inside the sequence.
    pub past_chunk: Option<ChunkSide>,
}

/// The end of a chunk that a range of [`PastScan`] reads past, in the sequence's (or frame's)
/// coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChunkSide {
    /// The range starts before the chunk, which starts here.
    Start(i64),
    /// The range ends past the chunk, which ends here.
    End(i64),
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
