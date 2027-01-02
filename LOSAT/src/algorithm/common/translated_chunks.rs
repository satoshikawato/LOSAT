//! The chunks of a translated subject frame and the scan ranges of each (`TranslatedChunk`,
//! `translated_chunk_scan_ranges`): the schedule of NCBI's `MAX_DBSEQ_LEN` subject chunks.
//!
//! Moved from `tblastn/search_seed.rs` (SW6 item 3) so that `tblastx` and `tblastn` both use it
//! without `tblastx` depending on `tblastn`.

use anyhow::{bail, Result};
use std::borrow::Cow;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:804-805
/// The six translated subject reading frames in NCBI's search order (+1, +2, +3, -1, -2, -3).
pub(crate) const NCBI_FRAMES: [i8; 6] = [1, 2, 3, -1, -2, -3];

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1216-1218
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
/// The number of residues of frame `frame` (+1..+3, -1..-3) of a nucleotide sequence of `len`
/// bases, or `None` where the sequence has no codon in that frame (or `frame` is invalid).
pub(crate) fn frame_length(len: usize, frame: i8) -> Option<usize> {
    let i = usize::from(frame.unsigned_abs()).checked_sub(1)?;
    (i < 3 && i + 3 <= len).then(|| (len - i) / 3)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-264:
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:54:
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:192:
// This schedule covers the unmasked translated frame's single hard range.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct TranslatedChunk {
    pub offset: usize,
    pub length: usize,
    /// The overlap that the merge after the chunk reads (`Blast_HSPListsMerge`'s
    /// `chunk_overlap_size`): 0 where the chunk starts the hard range at `hm_index`, else
    /// `DBSEQ_CHUNK_OVERLAP` ([`TranslatedChunk::new`] for a frame without hard ranges;
    /// `core::subject_split::HardChunk::overlap` for one with `-db_hard_mask`).
    pub overlap: usize,
    /// The chunk's length as NCBI's `Int4` (`core::subject_split::HardChunk::length`): negative
    /// for the inverted range between two masks that overlap in the order of their start, and
    /// equal to `length` elsewhere.
    pub ncbi_length: i32,
    /// Whether NCBI reads the merge overlap past its list of hard ranges
    /// (`core::subject_split::HardChunk::overlap_past_list`).
    pub overlap_past_list: bool,
    /// Whether this chunk took NCBI's "no chunking" branch (`core::subject_split::HardChunk::
    /// full_range`: offset 0 and the next range starts at the frame's end).
    pub full_range: bool,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-584
// After each chunk the merge takes no overlap when the chunk's offset is the left of the hard
// range at `hm_index`, else the chunk overlap. A frame without hard ranges has one, the frame
// itself: its first chunk starts it, and the later chunks of a long frame do not (the last one
// reads the range after the frame's only one, which LOSAT takes as not that chunk's offset, as
// `core::subject_split::HardChunk::overlap_past_list` does).
impl TranslatedChunk {
    /// A chunk `[offset, offset + length)` of a frame without hard ranges (no `-db_hard_mask`).
    pub(crate) const fn new(offset: usize, length: usize) -> Self {
        use crate::core::subject_split::DBSEQ_CHUNK_OVERLAP;
        TranslatedChunk {
            offset,
            length,
            overlap: if offset == 0 { 0 } else { DBSEQ_CHUNK_OVERLAP },
            ncbi_length: length as i32,
            overlap_past_list: false,
            full_range: false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-264:
// Advance through overlapping subject chunks via `s_GetNextSubjectChunk` until the full range ends.
/// The chunks of a frame of `frame_length` residues in NCBI's order: the one chunk schedule
/// (`unmasked_translated_chunks` lists it).
pub(crate) fn x_unmasked_chunks(
    frame_length: usize,
) -> impl Iterator<Item = TranslatedChunk> + Clone {
    use crate::core::subject_split::{DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN};
    let mut offset = Some(0usize);
    std::iter::from_fn(move || {
        let at = offset.filter(|&at| at < frame_length)?;
        if at + MAX_DBSEQ_LEN < frame_length {
            offset = Some(at + MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP);
            Some(TranslatedChunk::new(at, MAX_DBSEQ_LEN))
        } else {
            offset = None;
            Some(TranslatedChunk::new(at, frame_length - at))
        }
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-264 (cited at
// `x_unmasked_chunks`)
/// The chunks of `x_unmasked_chunks`, as a list.
pub(crate) fn unmasked_translated_chunks(frame_length: usize) -> Vec<TranslatedChunk> {
    x_unmasked_chunks(frame_length).collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:813-826
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:489-502:
// Apply lowercase masking to both strands via `PackedSeqLocToMaskedQueryRegions`.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:436-454:
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:689-707,825-826:
// both mask copies enter masked_ranges before BlastSeqBlkSetSeqRanges.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:211-215
// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:51-59
/// The ranges in bases of a nucleotide subject with `-lcase_masking`, as NCBI holds them: the
/// complement of its lower-case runs, each run taken once per strand, so an inverted range lies
/// between the two; `None` for a subject without a lower-case letter. Their starts and ends never
/// go down.
pub(crate) fn lower_case_ranges(subject: &[u8]) -> Option<Vec<(i32, i32)>> {
    let mut index = subject.iter().position(u8::is_ascii_lowercase)?;
    let mut nucleotide_ranges = Vec::new();
    let mut left = 0;
    while index < subject.len() {
        if subject[index].is_ascii_lowercase() {
            let start = index;
            while index < subject.len() && subject[index].is_ascii_lowercase() {
                index += 1;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:436-454:
            for _ in 0..2 {
                nucleotide_ranges.push((left as i32, start as i32));
                left = index - 1;
            }
        } else {
            index += 1;
        }
    }
    nucleotide_ranges.push((left as i32, subject.len() as i32));
    Some(nucleotide_ranges)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:814-830 and :79
// The nucleotide ranges of a translated subject (`seq_ranges`, the complement of its masks) are
// mapped to protein ranges once per strand, by integer division by the codon length and with no
// frame offset: at the first positive context for the three positive frames, and at the first
// negative context for the three negative ones, in reverse order and reflected by the length of
// frame -1, which frames -2 and -3 keep even where they are one residue shorter.
/// The protein ranges of frame `frame` (+1..+3, -1..-3) of a subject whose nucleotide ranges are
/// `nucleotide_ranges` (in the order NCBI holds them), where `negative_first_length` is the number
/// of residues of frame -1: `[left / 3, right / 3)` each for a positive frame, and for a negative
/// one `[n - right / 3, n - left / 3)` with `n = negative_first_length`, last range first.
pub(crate) fn translated_frame_ranges(
    nucleotide_ranges: &[(i32, i32)],
    frame: i8,
    negative_first_length: usize,
) -> Vec<(i32, i32)> {
    if frame > 0 {
        nucleotide_ranges
            .iter()
            .map(|&(left, right)| (left / 3, right / 3))
            .collect()
    } else {
        let length = negative_first_length as i32;
        nucleotide_ranges
            .iter()
            .rev()
            .map(|&(left, right)| (length - right / 3, length - left / 3))
            .collect()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:259-310:
// unsplit subjects keep backup.soft_ranges; split soft-masked subjects
// advance sm_index while right < chunk start, include ranges with left < end,
// clamp only the first left and last right, and skip SUBJECT_SPLIT_NO_RANGE.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:261-274:
// without soft masking, each chunk has one range [0, subject->length].
pub(crate) fn translated_chunk_scan_ranges(
    subject: &[u8],
    frame: i8,
    frame_length: usize,
    negative_first_length: usize,
    mask_lowercase: bool,
) -> Result<Vec<(TranslatedChunk, Vec<(i32, i32)>)>> {
    let masked = mask_lowercase.then(|| lower_case_ranges(subject)).flatten();
    let Some(nucleotide_ranges) = masked else {
        return unmasked_translated_chunks(frame_length)
            .into_iter()
            .map(|chunk| Ok((chunk, vec![(0, i32::try_from(chunk.length)?)])))
            .collect();
    };
    let frame_ranges = translated_frame_ranges(&nucleotide_ranges, frame, negative_first_length);
    soft_chunk_scan_ranges(&frame_ranges, frame_length)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:259-310 (cited at
// `translated_chunk_scan_ranges`)
/// The chunks of a frame of `frame_length` residues whose soft ranges are `frame_ranges`, each with
/// the soft ranges it scans (a chunk without one, NCBI's `SUBJECT_SPLIT_NO_RANGE`, is left out):
/// those of [`soft_chunk_cuts`] in the chunk's coordinates.
pub(crate) fn soft_chunk_scan_ranges(
    frame_ranges: &[(i32, i32)],
    frame_length: usize,
) -> Result<Vec<(TranslatedChunk, Vec<(i32, i32)>)>> {
    soft_chunk_cuts(frame_ranges, frame_length)?
        .into_iter()
        .map(|(chunk, cuts)| {
            let start = chunk.offset as i64;
            let ranges = cuts
                .into_iter()
                .map(|(left, right)| {
                    Ok((i32::try_from(left - start)?, i32::try_from(right - start)?))
                })
                .collect::<Result<Vec<_>>>()?;
            Ok((chunk, ranges))
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:259-310 (cited at
// `translated_chunk_scan_ranges`)
/// The soft ranges that each chunk of a frame (or of a protein or BLASTN subject) of
/// `frame_length` letters scans, in the frame's coordinates and in `i64` (NCBI's `Int4` values
/// of `frame_ranges`, never wrapped): all of them as they are for a frame of one chunk; else
/// the ranges from the first whose right is not below the chunk's start (from the last range of
/// the chunk before on) while their left is below the chunk's end, the first left raised to the
/// chunk's start and the last right lowered to its end. A chunk without one is left out. The
/// translated searches read them in the chunk's coordinates (`soft_chunk_scan_ranges`), the
/// past-end refusal as they are (`blastinput::db_mask::first_past_scan`).
pub(crate) fn soft_chunk_cuts(
    frame_ranges: &[(i32, i32)],
    frame_length: usize,
) -> Result<Vec<(TranslatedChunk, Vec<(i64, i64)>)>> {
    let wide = |&(left, right): &(i32, i32)| (i64::from(left), i64::from(right));
    let mut sm_index = 0usize;
    let mut calls = Vec::new();
    for chunk in unmasked_translated_chunks(frame_length) {
        if chunk.offset == 0 && chunk.length == frame_length {
            calls.push((chunk, frame_ranges.iter().map(wide).collect()));
            continue;
        }
        let start = i32::try_from(chunk.offset)?;
        let end = i32::try_from(chunk.offset + chunk.length)?;
        let mut i = sm_index;
        while i < frame_ranges.len() && frame_ranges[i].1 < start {
            i += 1;
        }
        if i == frame_ranges.len() {
            bail!("NCBI translated soft-range sentinel is missing");
        }
        let first = i;
        while i < frame_ranges.len() && frame_ranges[i].0 < end {
            i += 1;
        }
        if i == 0 {
            bail!("NCBI translated soft-range index underflow");
        }
        sm_index = i - 1;
        if i == first {
            continue;
        }
        let mut ranges: Vec<_> = frame_ranges[first..i].iter().map(wide).collect();
        ranges[0].0 = ranges[0].0.max(i64::from(start));
        let last = ranges.len() - 1;
        ranges[last].1 = ranges[last].1.min(i64::from(end));
        calls.push((chunk, ranges));
    }
    Ok(calls)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:300-306 and
// c++/src/algo/blast/core/blast_aascan.c:76-77
// NCBI moves each range of a chunk to the chunk's offsets and raises only the first range's left
// to 0, so with masks stored out of order (a range's left below the one before it) a later range
// can start before its chunk. NCBI's scan then reads the frame's letters there, at negative
// offsets of the chunk, which its hits keep (as Uint4).
/// The letters before its chunk that the scan of a chunk's `ranges` reads: how far the lowest
/// left lies below the chunk's start (0 for ranges in order). The scans read the frame from that
/// many letters before the chunk, on the ranges moved by as many, and give their hits back at the
/// chunk's offsets (`tblastx::blast_engine::word_finder`, `tblastn::search_seed::x_scan_unit_of`).
pub(crate) fn scan_lead(ranges: &[(i32, i32)]) -> usize {
    ranges
        .iter()
        .map(|&(left, _)| left)
        .min()
        .map_or(0, |left| left.min(0).unsigned_abs() as usize)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158, :897 and :841
// NCBI's extensions read the word and start the walks wherever the scan's hit lies, also before
// the chunk (a later range of masks stored out of order): their subject is the chunk's, so the left
// walks stop at the chunk's first letter and the right walks at its last, and the word and the
// letters between are the frame's.
/// The letters of a chunk's frame around it, as NCBI's extensions read them for a hit that lies
/// before the chunk: `letters` holds the frame from `lead` letters before the chunk on, at least to
/// the chunk's end, and the chunk has `length` letters. Offsets are the chunk's, as NCBI's (`Int4`,
/// below 0 before the chunk).
#[derive(Clone, Copy)]
pub(crate) struct ChunkLetters<'a> {
    pub(crate) letters: &'a [u8],
    pub(crate) lead: usize,
    pub(crate) length: usize,
}

impl<'a> ChunkLetters<'a> {
    /// The frame's letter at offset `s` of the chunk.
    #[inline]
    pub(crate) fn at(self, s: i32) -> u8 {
        self.letters[(self.lead as i32 + s) as usize]
    }

    /// The letters from the chunk's first one on: the subject of the left walks, which stop there.
    #[inline]
    pub(crate) fn chunk_onward(self) -> &'a [u8] {
        &self.letters[self.lead..]
    }

    /// The letters up to the chunk's last one: the subject of the right walks from `lead`
    /// letters before the chunk, which stop at its end.
    #[inline]
    pub(crate) fn to_chunk_end(self) -> &'a [u8] {
        &self.letters[..self.lead + self.length]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-321, 398-405 and
// c++/src/algo/blast/core/blast_engine.c:757-762, 814-830, 476-486, 221-311
// A database sequence of a search with `-db_soft_mask` or `-db_hard_mask` comes with the complement
// of its stored masks as its ranges (one range, the whole sequence, where it has none) and the mask
// kind. The frames of a translated subject map those ranges (`translated_frame_ranges`) and each
// frame is cut by them as a protein subject is: with soft masks, the ranges are the scan ranges of
// the frame's chunks of `MAX_DBSEQ_LEN`; with hard masks, each range is a chunk of its own (cut
// again past `MAX_DBSEQ_LEN`) that scans its letters from its start. NCBI's "no chunking" branch
// scans the whole frame, `[0, frame_length)`, from the chunk at the frame's start
// (blast_engine.c:150-152, 162, 264-268), so a whole frame one residue shorter than its strand's
// first frame, whose one chunk ends on its end sentinel, scans no word there. Where that chunk ends
// before the frame's end at a mask, LOSAT scans the chunk alone, as NCBI's normal chunks do for the
// near input, the mask shortened by the fewest bases after which a letter follows the chunk in
// every frame; the masked bases stay masked in the traceback and the statistics (an approved NCBI
// defect, PD-LOSAT-NCBI-DEFECTS exception 21: the Owner's answers Q1 = B and Q2 = B of M4b,
// 2026-11-21; NCBI's scan past the chunk gives rows that differ from the near input's, in TBLASTX
// the same row once for each word it reads in the mask, or a crash).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:145-215, 264-276
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-500, 525-545
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// Where the masks leave a frame an empty first part (a mask within the sequence's first two bases
// for the plus frames, or within the one or two bases after its last whole codon for the minus
// frames, with no other mask in the frame but at its other end; or an empty mask at 0), the empty
// part's chunk takes the hard branch, which allocates the subject's list of ranges, and the chunk
// from 0 after it takes the "no chunking" branch, which points that list at the backup's full
// range: NCBI searches the frame whole (or, shorter than the frame, as above), then frees that
// pointer when it restores the subject and crashes, in every run. The empty chunk adds nothing (its
// one word, if any, is a window or more behind every later hit on its diagonal), so LOSAT searches
// the frame's chunks as they come, the masked bases masked as for every other mask (an approved
// NCBI defect, PD-LOSAT-NCBI-DEFECTS exception 27: the Owner's answers Q4 = B of M4b, 2026-11-22,
// and Q6 = B, 2026-11-23).
/// The chunks of frame `frame` (+1..+3, -1..-3, of `frame_length` residues) of a database sequence
/// with the nucleotide ranges `nucleotide_ranges` (the complement of its stored masks,
/// `core::subject_split::complement_masks`), each with its scan ranges, in a search with
/// `-db_hard_mask` (`hard`) or `-db_soft_mask`. `negative_first_length` is the number of residues
/// of frame -1; `split` is the chunker, whose buffer of ranges is reused. A chunk of a hard range
/// may end one residue past a frame that is one residue shorter than its strand's first frame (the
/// frame's end sentinel), as NCBI's does. A hard chunk scans its own letters, `[0, length)`, and
/// the chunk of a whole frame the frame's, `[0, frame_length)`.
pub(crate) fn translated_db_mask_chunks(
    nucleotide_ranges: &[(i32, i32)],
    hard: bool,
    frame: i8,
    frame_length: usize,
    negative_first_length: usize,
    split: &mut crate::core::subject_split::HardSplitState,
) -> Result<Vec<(TranslatedChunk, Vec<(i32, i32)>)>> {
    use crate::core::subject_split::DBSEQ_CHUNK_OVERLAP;
    let frame_ranges = translated_frame_ranges(nucleotide_ranges, frame, negative_first_length);
    if !hard {
        // The one clamp of the chunks' soft ranges to the frame's residues and its end sentinel
        // (`core::subject_split::clip_to_residues`; the searched sequences whose scan would read
        // further are refused before the search, `blastinput::db_mask::first_past_scan`).
        let mut calls = soft_chunk_scan_ranges(&frame_ranges, frame_length)?;
        for (chunk, ranges) in &mut calls {
            for range in ranges.iter_mut() {
                *range = crate::core::subject_split::clip_to_residues(
                    *range,
                    chunk.offset,
                    frame_length,
                );
            }
        }
        return Ok(calls);
    }
    let mut calls = Vec::new();
    if frame_length == 0 {
        return Ok(calls);
    }
    split.start(frame_length, frame_ranges, false);
    while let Some(chunk) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
        // The protein programs' chunks have no residual: the scan starts at the chunk's start. The
        // "no chunking" chunk of a whole frame stops at the frame's end, not on its sentinel.
        let right = if chunk.full_range {
            chunk.letters().min(frame_length)
        } else {
            chunk.letters()
        };
        calls.push((
            TranslatedChunk {
                offset: chunk.offset,
                length: chunk.letters(),
                overlap: chunk.overlap,
                ncbi_length: chunk.length,
                overlap_past_list: chunk.overlap_past_list,
                full_range: chunk.full_range,
            },
            vec![(0, i32::try_from(right)?)],
        ));
    }
    split.end();
    Ok(calls)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-310,478-483,804-830,
// 1318-1331,1368-1369,1429
// A subject shorter than three times the word size plus two bases is skipped without entering the
// frame loop (no word-finder exits). For any other subject, a frame of at most `MAX_DBSEQ_LEN`
// residues is not chunked (`s_GetNextSubjectChunk` takes the unchunked branch and never returns
// `SUBJECT_SPLIT_NO_RANGE`), so it always has one exit of its full frame length and no negative
// scan lead. Longer frames are chunked by `translated_db_mask_chunks` (which omits
// `SUBJECT_SPLIT_NO_RANGE` chunks) and a chunk whose scan range begins before it has `scan_lead`
// above zero.
/// The chunk lengths that NCBI's word finder exits on across the six frames of a `-db_soft_mask`
/// translated subject of `length` bases in a search of word size `word` (pushed onto `exits`,
/// cleared first), and whether any chunk's scan reads letters before the chunk (`scan_lead` above
/// zero).
///
/// For a subject shorter than `3 * word + 2` bases, `exits` is left empty and `false` is returned
/// without calling `nucleotide_ranges`. For a subject whose frame +1 has at most `MAX_DBSEQ_LEN`
/// (5,000,000) residues, `exits` receives the six frame lengths and `false` is returned without
/// calling `nucleotide_ranges`. Otherwise `nucleotide_ranges` supplies the complement ranges of
/// the subject's stored masks (as `XDbStream::mask_ranges`), and each frame's chunks come from
/// [`translated_db_mask_chunks`].
pub(crate) fn translated_soft_mask_exits<'a, E>(
    length: usize,
    word: usize,
    exits: &mut Vec<usize>,
    split: &mut crate::core::subject_split::HardSplitState,
    nucleotide_ranges: impl FnOnce() -> std::result::Result<Cow<'a, [(i32, i32)]>, E>,
) -> std::result::Result<bool, E>
where
    E: From<anyhow::Error>,
{
    exits.clear();
    let min_length = word.saturating_mul(3).saturating_add(2);
    if length < min_length {
        return Ok(false);
    }
    let neg_first = length / 3;
    if neg_first <= crate::core::subject_split::MAX_DBSEQ_LEN {
        for frame in NCBI_FRAMES {
            if let Some(fl) = frame_length(length, frame) {
                exits.push(fl);
            }
        }
        return Ok(false);
    }
    let ranges = nucleotide_ranges()?;
    let mut lead = false;
    for frame in NCBI_FRAMES {
        let Some(fl) = frame_length(length, frame) else {
            continue;
        };
        let calls = translated_db_mask_chunks(&ranges, false, frame, fl, neg_first, split)?;
        for (chunk, scan) in calls {
            exits.push(chunk.length);
            lead |= scan_lead(&scan) > 0;
        }
    }
    Ok(lead)
}

#[cfg(test)]
#[path = "translated_chunks_tests.rs"]
mod tests;
