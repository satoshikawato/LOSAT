//! `-lcase_masking` with a `-subject` that has lower-case letters: the subject's word scan over
//! NCBI's scan ranges, and its masked letters in the outfmt 0 rows. The case of a subject changes
//! nothing else, so a subject without lower-case letters keeps the search's loops, and only this
//! scan knows about ranges. Everything here is out
//! of line and not generic over the kernels (no NCBI counterpart: code placement only), so that the
//! loops of the default path keep their code. It reads the cells and the buffer in the order of
//! NCBI's scanners; the buffer's rounds change no order (`x_seed_fused_compressed.rs` header).

use super::ShownSubjects;
use crate::blastinput::coded_subjects::FastaSubjects;
use std::collections::HashMap;

use super::super::x_seed_fused::x_test_hit;
use super::BlastpRuntimeLookup;
use crate::algorithm::common::diag_entry::{batch_context_distance, DiagTable};
use crate::algorithm::common::masks::lowercase_runs;
use crate::algorithm::tblastx::blast_aascan::BlastOffsetPair as OffsetPair;
use crate::algorithm::tblastx::blast_extend::DiagStruct;
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::X_BLASTP_SOFT;
use crate::algorithm::tblastx::lookup::{
    BlastAaLookupTable, XCell, XHit, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::{KeptSearched, Placements};
use crate::report::pairwise::PairwiseHit;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:817-826
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:211-213
/// The scan ranges of a subject of `length` letters as it is searched (cut to `-subject_loc`),
/// whose lower-case runs are `runs`: `(left, right)`, one more than the runs. The array of pairs is
/// read one place along, so each range runs from the last letter of a run (inclusive) to the first
/// letter of the next. Empty without lower-case letters.
fn scan_ranges(runs: impl Iterator<Item = (i32, i32)>, length: usize) -> Vec<(i32, i32)> {
    let mut ranges = Vec::new();
    let mut left = 0;
    for (from, to) in runs {
        ranges.push((left, from));
        left = to;
    }
    if !ranges.is_empty() {
        ranges.push((left, length as i32));
    }
    ranges
}

/// [`scan_ranges`] of each subject of a FASTA set.
#[cold]
#[inline(never)]
pub(super) fn x_subject_scan_ranges(subjects: FastaSubjects<'_>) -> Vec<Vec<(i32, i32)>> {
    (0..subjects.records().len())
        .map(|subject| scan_ranges(subjects.lowercase(subject), subjects.length(subject)))
        .collect()
}

/// Makes `FastaRecord::cut` keep each record's whole letters (`archive_letters`) as well for a
/// `-subject_loc`: the outfmt 0 rows show the runs of the whole record (`set_row_masks`).
pub(super) fn x_keep_whole_letters(records: &mut [FastaRecord]) {
    for record in records {
        record.source.get_or_insert_with(Default::default);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-59
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (`s_BlastAaScanSubject`)
/// The scan of the standard table over `ranges`, from `range` on: each hit in the order of NCBI's
/// buffer. A clamped first range can hold a word that runs past the sentinel, whose letters are read
/// as sentinels (as `x_seed_fused::x_scan_cells`).
fn scan_standard<K: XCell>(
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    ranges: &[(i32, i32)],
    range: &mut [i32; 3],
    visit: &mut dyn FnMut(OffsetPair),
) {
    let word_length = lookup.word_length;
    let charsize = lookup.charsize as usize;
    let mask = lookup.mask as usize;
    let byte_at = |i: usize| subject.get(i).copied().unwrap_or(0) as usize;
    while range[1] <= range[2] {
        let mut index = 0usize;
        for i in 0..word_length as usize - 1 {
            index = (index << charsize) | byte_at(range[1] as usize + i);
        }
        for s in range[1]..=range[2] {
            let new_char = byte_at(s as usize + word_length as usize - 1);
            index = ((index << charsize) | new_char) & mask;
            if lookup.pv[index >> PV_ARRAY_BTS] & (1u32 << (index & PV_ARRAY_MASK)) == 0 {
                continue;
            }
            for hit in lookup.backbone[index].hits(&lookup.overflow) {
                visit(OffsetPair {
                    q_off: hit.q() as u32,
                    s_off: s as u32,
                });
            }
        }
        range[1] = range[2] + 1;
        while range[1] > range[2] {
            range[0] += 1;
            let Some(&(left, right)) = ranges.get(range[0] as usize) else {
                return;
            };
            range[1] = left;
            range[2] = right - word_length;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-505 (`s_BlastAaWordFinder_TwoHit`)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:762-769 (`s_BlastAaWordFinder_OneHit`)
/// The word finders' scan over `ranges`: each word hit in NCBI's order. `clamps_scan_end` is the
/// two-hit search's raise of the first range's end, which scans one word of a first range too short
/// for it; the one-hit search scans nothing at all then, later ranges included. A subject longer
/// than `MAX_DBSEQ_LEN` is scanned over the words of NCBI's chunks ([`chunk_scans`]);
/// `visit(pair, fresh)` then says whether the pair's word is the raised word of a chunk after the
/// first, which NCBI tests on that chunk's fresh diagonals.
#[cold]
#[inline(never)]
pub(super) fn x_for_each_hit(
    lookup: &BlastpRuntimeLookup,
    subject: &[u8],
    subject_length: usize,
    ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    clamps_scan_end: bool,
    visit: &mut dyn FnMut(OffsetPair, bool),
) {
    let word_size = lookup.word_length();
    if subject_length > MAX_DBSEQ_LEN {
        let (scans, raised) =
            chunk_scans(ranges, subject_length as i32, word_size, clamps_scan_end);
        for (first, last) in scans {
            scan(
                lookup,
                subject,
                &[(first, last + word_size)],
                [0, first, last],
                offset_pairs,
                &mut |pair| visit(pair, raised.contains(&(pair.s_off as i32))),
            );
        }
        return;
    }
    let mut scan_range = [0, ranges[0].0, ranges[0].1 - word_size];
    if clamps_scan_end && scan_range[2] < scan_range[1] {
        scan_range[2] = scan_range[1];
    }
    scan(
        lookup,
        subject,
        ranges,
        scan_range,
        offset_pairs,
        &mut |pair| visit(pair, false),
    );
}

/// The scanner of `lookup` over `ranges` from `scan_range` on, as the word finders call it until
/// the ranges end.
fn scan(
    lookup: &BlastpRuntimeLookup,
    subject: &[u8],
    ranges: &[(i32, i32)],
    mut scan_range: [i32; 3],
    offset_pairs: &mut [OffsetPair],
    visit: &mut dyn FnMut(OffsetPair),
) {
    let array_size =
        i32::try_from(offset_pairs.len()).expect("NCBI BLAST offset pair array size must fit Int4");
    match lookup {
        BlastpRuntimeLookup::Aa(table) => {
            scan_standard(table, subject, ranges, &mut scan_range, visit)
        }
        BlastpRuntimeLookup::Aa16(table) => {
            scan_standard(table, subject, ranges, &mut scan_range, visit)
        }
        BlastpRuntimeLookup::Compressed(table) => {
            while scan_range[1] <= scan_range[2] {
                let hits =
                    table.scan_subject(subject, ranges, offset_pairs, array_size, &mut scan_range);
                offset_pairs[..hits as usize]
                    .iter()
                    .for_each(|&pair| visit(pair));
            }
        }
        BlastpRuntimeLookup::CompressedFlat(table) => {
            while scan_range[1] <= scan_range[2] {
                let hits = table.scan_subject::<X_BLASTP_SOFT>(
                    subject,
                    ranges,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                offset_pairs[..hits as usize]
                    .iter()
                    .for_each(|&pair| visit(pair));
            }
        }
    }
}

// NCBI's longest subject chunk (`MAX_DBSEQ_LEN`, c++/include/algo/blast/core/blast_gapalign.h:54), the overlap of two
// subject chunks (`DBSEQ_CHUNK_OVERLAP`, blast_hits.h:192), and the one owner of `s_GetNextSubjectChunk` (`HardSplitState`).
use crate::core::subject_split::{HardSplitState, DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:280-310 (`s_GetNextSubjectChunk`)
/// Cuts soft-mask scan ranges `ranges` (subject coordinates) to the chunk `[offset, offset +
/// chunk_length)` in chunk-local coordinates into `out`, advancing `sm_index` as NCBI's
/// `s_GetNextSubjectChunk` does (saturating at 0 when the first chunk has no overlapping range).
/// Returns `false` when no range overlaps the chunk (`SUBJECT_SPLIT_NO_RANGE`).
pub(super) fn cut_chunk_soft_ranges(
    ranges: &[(i32, i32)],
    sm_index: &mut usize,
    offset: i32,
    chunk_length: i32,
    out: &mut Vec<(i32, i32)>,
) -> bool {
    let end_pos = offset + chunk_length;
    let mut i = *sm_index;
    while i < ranges.len() && ranges[i].1 < offset {
        i += 1;
    }
    let first = i;
    while i < ranges.len() && ranges[i].0 < end_pos {
        i += 1;
    }
    *sm_index = i.saturating_sub(1);
    out.clear();
    if i == first {
        return false;
    }
    for &(left, right) in &ranges[first..i] {
        out.push((left - offset, right - offset));
    }
    out[0].0 = out[0].0.max(0);
    let last = out.len() - 1;
    out[last].1 = out[last].1.min(chunk_length);
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-310 (`s_GetNextSubjectChunk`)
/// The words that NCBI's word finder scans in the chunks of a subject of `length` letters with the
/// scan ranges `ranges`, as `(first, last)` word starts of the subject, in order and merged, and the
/// raised words of the chunks after the first. Each chunk takes its own ranges and its own start of
/// the scan (the two-hit raise, or nothing at all for the one-hit search when its first range is
/// shorter than a word). The words of the overlap of two chunks are scanned once here, as LOSAT
/// scans a subject without lower case once. A raised word is never a word of the chunk before
/// (that chunk's scan ends a word before the run that makes the range short).
fn chunk_scans(
    ranges: &[(i32, i32)],
    length: i32,
    word_size: i32,
    clamps_scan_end: bool,
) -> (Vec<(i32, i32)>, Vec<i32>) {
    let mut raised = Vec::new();
    let mut scans: Vec<(i32, i32)> = Vec::new();
    let mut push = |first: i32, last: i32| match scans.last_mut() {
        Some(previous) if first <= previous.1 + 1 => previous.1 = previous.1.max(last),
        _ => scans.push((first, last)),
    };
    let mut split = HardSplitState::default();
    split.start(length as usize, vec![(0, length)], false);
    let mut sm_index = 0usize;
    let mut chunk: Vec<(i32, i32)> = Vec::new();
    while let Some(hard) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
        let offset = hard.offset as i32;
        let chunk_length = hard.length;
        if !cut_chunk_soft_ranges(ranges, &mut sm_index, offset, chunk_length, &mut chunk) {
            continue;
        }
        let mut range = [0, chunk[0].0, chunk[0].1 - word_size];
        if clamps_scan_end && range[2] < range[1] {
            range[2] = range[1];
            if offset > 0 {
                raised.push(range[1] + offset);
            }
        }
        if range[1] > range[2] {
            continue;
        }
        loop {
            push(range[1] + offset, range[2] + offset);
            range[1] = range[2] + 1;
            while range[1] > range[2] {
                range[0] += 1;
                let Some(&(left, right)) = chunk.get(range[0] as usize) else {
                    break;
                };
                range[1] = left;
                range[2] = right - word_size;
            }
            if range[1] > range[2] {
                break;
            }
        }
    }
    (scans, raised)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:560-606
/// `candidate(..)`, never inlined: [`x_scan_two_hit_ranges`] tests each hit in a call of its own,
/// and an extension inlined there would make every hit save and restore the registers of its walks.
#[inline(never)]
fn call_candidate<F>(
    candidate: &mut F,
    query_offset: i32,
    subject_offset: i32,
    last_hit: i32,
    diff: i32,
    entry: &mut DiagStruct,
) where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    candidate(query_offset, subject_offset, last_hit, diff, entry);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-552 (cited at
// `x_seed_fused::x_test_hit`)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:566-573
/// The two-hit test of each hit of [`x_for_each_hit`], in scan order, on the diagonal table
/// `table` at the offset `diag_offset`: the scan's one ring (`common::diag_entry::DiagRing`), or
/// NCBI's ring of each query batch (`common::query_batch_tables::QueryBatchTables`, a
/// `-db_hard_mask` sequence that `db_masked.rs` keeps apart). `candidate(query_offset,
/// subject_offset, last_hit, diff, entry)` as for `x_seed_fused::x_scan_two_hit`, with the
/// distance as its context test reads it in the offsets of the hit's batch
/// (`common::diag_entry::batch_context_distance`; as it is on one ring, whose batch starts at 0).
#[allow(clippy::too_many_arguments)]
pub(super) fn x_scan_two_hit_ranges<T, F>(
    lookup: &BlastpRuntimeLookup,
    subject: &[u8],
    subject_length: usize,
    ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    table: &mut T,
    diag_offset: i32,
    window: i32,
    word_size: i32,
    mut candidate: F,
) where
    T: DiagTable<Cell = DiagStruct>,
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    x_for_each_hit(
        lookup,
        subject,
        subject_length,
        ranges,
        offset_pairs,
        true,
        &mut |pair, fresh| {
            let query_offset = pair.q_off as i32;
            let subject_offset = pair.s_off as i32;
            let (entry, batch_start) = table.two_hit_entry(query_offset, subject_offset);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:172
            // A chunk's diagonals start past every hit of the chunk before, so the raised word of
            // a later chunk only becomes its diagonal's last hit (`x_test_hit` with a hit a window
            // or more back, or a flag that it clears).
            if fresh {
                entry.set_last_hit(subject_offset.wrapping_add(diag_offset));
                entry.set_flag(0);
                return;
            }
            if let Some((last_hit, diff)) =
                x_test_hit(entry, subject_offset, diag_offset, window, word_size)
            {
                let diff = batch_context_distance(query_offset, diff, batch_start);
                call_candidate(
                    &mut candidate,
                    query_offset,
                    subject_offset,
                    last_hit,
                    diff,
                    entry,
                );
            }
        },
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1588-1600
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqvec.cpp:115-122
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2518-2521
/// The subject masks of each query's hits (`GetSubjectMasks` of the query's results, by (query,
/// subject)): the lower-case runs of the subject's record (record coordinates, inclusive) that
/// meet the closed range `[offset, end]` of one of the query's HSPs with it in the searched letters
/// (the end is one past the HSP): with `-subject_loc` the two coordinates differ by the interval's
/// start where the remap moves the pair (`Placements::remap_offset` of `(placements, kept)`, line
/// WUX item D-59-3), so a run is kept by where it would lie in the interval and shown where it
/// lies in the record; a pair that the remap keeps has its HSP at the searched coordinates, which
/// its rows read from the record's own start (the found Bioseq). A `-db` subject has no records
/// here: a masked database search's masks are `db_mask_search::shown_db_subject_masks`'s. The
/// outfmt 0 rows show them (`set_row_masks`), the query-anchored reports map them to their columns
/// (`report::query_anchored`).
#[cold]
#[inline(never)]
pub(super) fn x_subject_masks(
    hits: &[PairwiseHit],
    shown_subjects: ShownSubjects<'_>,
    (placements, kept): (&Placements, &KeptSearched),
) -> HashMap<(u32, u32), Vec<(i32, i32)>> {
    let ShownSubjects::Set(subjects) = shown_subjects else {
        return HashMap::new();
    };
    let mut hsp_ranges: HashMap<(u32, u32), Vec<(i32, i32)>> = HashMap::new();
    for hit in hits {
        let shift = placements.remap_offset(kept, hit.hit.q_idx as usize, hit.hit.s_idx as usize);
        hsp_ranges
            .entry((hit.hit.q_idx, hit.hit.s_idx))
            .or_default()
            .push((
                (hit.hit.s_start - 1 - shift) as i32,
                (hit.hit.s_end - shift) as i32,
            ));
    }
    hsp_ranges
        .into_iter()
        .filter_map(|(key, ranges)| {
            let subject = key.1 as usize;
            let source = subjects.records().get(subject)?.source.as_ref();
            // The runs of the whole record, which a `-subject_loc` cut keeps beside it.
            let runs = match source.and_then(|source| source.uncut_letters()) {
                Some(whole) => lowercase_runs(whole),
                None => subjects.lowercase(subject).collect(),
            };
            let runs: Vec<(i32, i32)> = (runs.into_iter())
                .filter(|&(from, to)| {
                    ranges
                        .iter()
                        .any(|&(offset, end)| from <= end && offset <= to)
                })
                .collect();
            (!runs.is_empty()).then_some((key, runs))
        })
        .collect()
}

#[cfg(test)]
#[path = "x_soft_subject_tests.rs"]
mod tests;
