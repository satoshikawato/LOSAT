//! Main run() function for backbone mode
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c

use super::*;
use crate::algorithm::common::database::{batch_loads_error, prefetch_off, PrefetchQueries};
use crate::algorithm::common::translated_chunks::{translated_chunk_scan_ranges, TranslatedChunk};
use crate::algorithm::common::x_db_stream::XReadError;
use crate::algorithm::tblastx::database::DatabaseTitles;
use crate::algorithm::tblastx::hit_collector::HitCollector;
use crate::algorithm::tblastx::subjects::{SubjectSetNumbers, Subjects, SubjectsUnreadable};
use crate::blastinput::report_counts::ReportCounts;
use crate::report::diag_log::Posts;
use crate::report::tabular::SubjectFetch;
use std::sync::Arc;

use crate::algorithm::blastn::blast_engine::{QueryReading, NO_DATA_MESSAGE};
use crate::blastinput::fasta_reader::{
    read_queries, read_subjects, FastaInputSource, FastaRecord, QueryEnd, QueryRecords,
    ReaderConfig,
};
use crate::blastinput::query_batch::{BatchCount, LoopBatchSizes, QueryScopes};
use crate::blastinput::seq_range::{
    cut_queries, cut_subjects, parse_optional_range, subjects_read, Placements, QueryInput,
    RangeRole, SequenceRange,
};

// EXPERIMENT (PAIRPAR, graduated on 2026-10-22: no variable): the seed stage of a subject as units
// of (subject frame, chunk, query context) on the search pool; a child module of this file so that
// it uses the chunk helpers below unchanged (see tblastx/x_pair_par.rs).
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-516
// The module ports the per-hit body of this loop and runs it per query context; it is used
// where its rule (`x_pair_par::decide`) takes the batch.
#[path = "../x_pair_par.rs"]
mod x_pair_par;
pub use x_pair_par::print_summary as x_pair_par_print_summary;

// The seed-stage tables of a query batch are held by two
// per-batch states (the lookup table; the unit path with its group tables) and reached only
// through one stage of each per subject; they are freed when the batch's
// last stage of that kind ends, before the last subject's HSP list is merged and linked (see
// tblastx/x_seed_release.rs). A child module of this file, as x_pair_par is.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1604-1605
// NCBI frees its diagonal table after the subject loop and its lookup table with the search's
// internal data; when LOSAT frees its copies is not a value NCBI computes.
#[path = "../x_seed_release.rs"]
mod x_seed_release;
pub use x_seed_release::print_summary as x_seed_release_print_summary;

// Diagnostic (LOSAT_TIMING): the stage times of a batch search and of its subjects, two
// `[TIMING]` lines after the ones this file prints (see tblastx/x_search_timing.rs). A child
// module of this file, as x_seed_release is.
// No NCBI counterpart: a timer; it computes no value NCBI computes and none the search reads.
#[path = "../x_search_timing.rs"]
mod x_search_timing;
// EXPERIMENT (LOSAT_X_TBXQFRAMES): the SEG of a query batch's frames on the search pool, one task
// per frame (see tblastx/x_query_frames.rs). A child module of this file, as x_seed_release is.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1280-1281
// NCBI filters the contexts one after the other; each context's filtering reads and writes only
// that context, so where it runs is scheduling only.
#[path = "../x_query_frames.rs"]
mod x_query_frames;
// EXPERIMENT (LOSAT_X_TBXNEXT): the subjects of the subject loop handed to its threads (or to the
// calling thread alone) one at a time, each thread taking the next subject when it is free, with
// one worker state per thread (see tblastx/x_subject_next.rs). A child module of this file, as
// x_seed_release is.
// No NCBI counterpart: scheduling only; NCBI's threads take the next subjects from the database
// when they are free (blast_engine.c:1411-1413), which is what the module does.
#[path = "../x_subject_next.rs"]
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
mod x_subject_next;
// EXPERIMENT (LOSAT_X_TBXPIPE): the next query batch starts when the batch before has ended its
// seed stage, while that batch still links its subjects; the batch loop takes the results in its
// order (see tblastx/x_batch_pipe.rs). A child module of this file, as x_subject_next is.
// No NCBI counterpart: scheduling only; NCBI searches its query batches one after the other
// (tblastx_app.cpp:176-195), and each batch's result is the same whenever it is searched.
#[path = "../x_batch_pipe.rs"]
#[cfg_attr(
    not(all(feature = "parallel", not(target_arch = "wasm32"))),
    allow(dead_code)
)]
mod x_batch_pipe;
// The reports of each query batch written when the batch loop takes it (line DBID, ID4t fix 2b;
// see tblastx/report_stream.rs). A child module of this file, as x_batch_pipe is.
#[path = "../report_stream.rs"]
mod report_stream;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:484-658
// (`SetupQueries_OMF`) and c++/src/algo/blast/core/lookup_wrap.c:61-195 (`LookupTableWrapInit_MT`).
// The flags, the query frames and the lookup table of a query batch (a child module, so that it
// uses the private modules of this file).
#[path = "batch_setup.rs"]
mod batch_setup;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:279-419
// (`BlastInitialWordParametersUpdate`) and c++/src/algo/blast/core/blast_setup.c:699-850
// (`BLAST_CalcEffLengths`).
// The cutoffs, length adjustments and search spaces of a query batch's contexts (a child module,
// so that it uses the private error type of this file).
#[path = "context_cutoffs.rs"]
mod context_cutoffs;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:41-67 (`s_BlastDiagTableNew`)
// and c++/src/algo/blast/core/lookup_wrap.c:255-289 (`GetOffsetArraySize`).
// The diagonal table and offset-array sizes and the seed-stage tables of a query batch (a child
// module, so that it uses the private modules of this file).
#[path = "seed_tables.rs"]
mod seed_tables;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1584 (the subject loop of
// `BLAST_PreliminarySearchEngine`) and c++/src/algo/blast/api/prelim_stage.cpp:145-188 (its
// threads).
// The worker states, the writer thread and the subject loop of a query batch (a child module, so
// that it uses the private modules of this file).
#[path = "subject_loop.rs"]
mod subject_loop;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1577 (in
// `BlastHitList2SeqAlign_OMF`).
// The hit lists and the `LOSAT_TIMING` lines at the end of a query batch's search (a child module,
// so that it uses the private timer of this file).
#[path = "batch_finish.rs"]
mod batch_finish;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899 and :1492-1520 (the
// linking calls, the reap and the re-evaluation of a subject's HSP list).
// The end of a subject's search up to its linked HSP list (a child module, so that it uses the
// private modules of this file).
#[path = "subject_link.rs"]
mod subject_link;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1535-1541 (the reap and the
// bit scores of a subject's final HSPs).
// The report hits of a subject (a child module, so that it uses the private timer of this file).
#[path = "subject_report.rs"]
mod subject_report;
// No NCBI counterpart: the diagnostics at the end of a subject's search (a child module, as
// subject_link is).
#[path = "subject_debug.rs"]
mod subject_debug;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 and :1429-1432 (the
// translation of a subject and the test of its length).
// The preliminary frames and the unit path of a subject (a child module, so that it uses the
// private modules of this file).
#[path = "subject_prep.rs"]
mod subject_prep;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-593 and :844 (the chunk
// loop of a subject frame and the append of the frame's list).
// The chunks of a subject frame (a child module, so that it uses the private chunk helpers of
// this file).
#[path = "frame_chunks.rs"]
mod frame_chunks;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:440-619
// (`s_BlastAaWordFinder_TwoHit`).
// The word finder that the two chunk scans of the frame loop share (a child module, so that it
// uses the private chunk types and helpers of this file).
#[path = "word_finder.rs"]
mod word_finder;
use x_search_timing::XStage;
// Diagnostic (LOSAT_TIMING): the stage times of the two linking calls, two more `[TIMING]`
// lines after those (see tblastx/x_link_timing.rs).
use crate::algorithm::tblastx::x_link_timing::{LinkCall, XLinkTimer};

/// The queries of a search: the input records, the searched queries (each cut to its
/// `-query_loc` interval), the query input (where each searched query lies in its record,
/// its input position, the skipped records), where each subject's searched letters
/// lie in its record, and the query range that cut them (`-query_loc`, or an imported strategy's).
pub(crate) struct QueryRuns<'a> {
    pub input_records: &'a [FastaRecord],
    pub records: &'a [FastaRecord],
    pub input: &'a QueryInput,
    pub subject_placements: &'a Placements,
    pub query_range: Option<SequenceRange>,
}

/// The subjects of the batches of a search, the numbers its statistics read, and what its
/// reports show of them.
struct RunSubjects<'a> {
    subjects: Subjects<'a>,
    numbers: SubjectSetNumbers,
    shown: ShownSubjects<'a>,
}

/// The subject set as the reports show it.
enum ShownSubjects<'a> {
    /// `-subject`: `User specified sequence set (Input: PATH)`; the records are the whole set.
    /// EXPERIMENT (LOSAT_X_TBXSTORE): with `x_stored`, the records hold no letters; the stores
    /// hold them, by record (the ordinals `0..n`, which the reports' `SubjectLetters::Stored`
    /// reads).
    Fasta {
        records: &'a [FastaRecord],
        x_stored: Option<(
            &'a [crate::sequence::packed_subject::PackedNucleotide],
            &'a [u32],
        )>,
    },
    /// `-db`: the `-db` value (outfmt 7's `# Database:` line), the database's `Database:` lines
    /// (outfmt 0), and the stream of its sequences (`None` when they could not be read: nothing
    /// is reported), from which the batch loop reads the reported ones (`database::read_reported`)
    /// that the reports show by rank (`database::reported_subjects`).
    Database {
        database: &'a super::super::database::TblastxDatabase,
        pairwise: crate::report::pairwise::PairwiseDatabase,
        stream: Option<&'a crate::algorithm::common::x_db_stream::XDbStream<'a>>,
    },
}

/// Where the subjects of a search come from.
enum SubjectSource<'a> {
    /// The records of `-subject`, and where `-subject_loc` cut them.
    Fasta {
        records: &'a [FastaRecord],
        placements: &'a Placements,
        /// EXPERIMENT (LOSAT_X_TBXSTORE): the records' letters, packed as read (the records
        /// hold none).
        x_stores: Option<&'a [crate::sequence::packed_subject::PackedNucleotide]>,
    },
    /// A `-db` database (`tblastx/database.rs`).
    Database(&'a super::super::database::TblastxDatabase),
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:54
// The one copy of the macro (`core::subject_split`).
use crate::core::subject_split::MAX_DBSEQ_LEN;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:54
#[inline]
fn tblastx_max_dbseq_len_for_run() -> usize {
    #[cfg(debug_assertions)]
    {
        if let Ok(value) = std::env::var("LOSAT_TBLASTX_TEST_CHUNK_SIZE") {
            if let Ok(parsed) = value.parse::<usize>() {
                return parsed.max(DBSEQ_CHUNK_OVERLAP + 3);
            }
        }
    }
    MAX_DBSEQ_LEN
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:492-505
#[inline]
fn tblastx_scan_chunk_size_for_run(search_unit_len: usize, num_threads: usize) -> usize {
    #[cfg(debug_assertions)]
    {
        if let Ok(value) = std::env::var("LOSAT_TBLASTX_TEST_SCAN_CHUNK_SIZE") {
            if let Ok(parsed) = value.parse::<usize>() {
                return parsed.max(1);
            }
        }
    }

    if num_threads <= 1 {
        search_unit_len.max(1)
    } else {
        search_unit_len.div_ceil(num_threads).max(1)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-255
fn tblastx_estimated_aa_chunks(aa_len: usize, max_dbseq_len: usize) -> usize {
    if aa_len == 0 {
        return 0;
    }
    if aa_len <= max_dbseq_len {
        return 1;
    }
    let stride = max_dbseq_len.saturating_sub(DBSEQ_CHUNK_OVERLAP).max(1);
    1 + aa_len.saturating_sub(max_dbseq_len).div_ceil(stride)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1296-1308
fn tblastx_estimated_subject_chunk_work_items(
    subject_nucl_len: usize,
    max_dbseq_len: usize,
) -> usize {
    let mut max_frame_chunks = 0usize;
    for frame_offset in 0..3usize {
        let aa_len = subject_nucl_len.saturating_sub(frame_offset) / 3;
        let frame_chunks = tblastx_estimated_aa_chunks(aa_len, max_dbseq_len);
        max_frame_chunks = max_frame_chunks.max(frame_chunks);
    }
    max_frame_chunks
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
fn tblastx_scan_interiors(
    search_unit_len: usize,
    scan_chunk_size: Option<usize>,
) -> Vec<(usize, usize)> {
    let chunk_size = scan_chunk_size.unwrap_or(search_unit_len).max(1);
    let mut interiors = Vec::new();
    let mut start = 0usize;
    while start < search_unit_len {
        let end = start.saturating_add(chunk_size).min(search_unit_len);
        interiors.push((start, end));
        start = end;
    }
    interiors
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:281-308
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-123
fn clip_tblastx_seq_ranges_for_scan_interior(
    seq_ranges: &[(i32, i32)],
    interior_start: usize,
    interior_end: usize,
    wordsize: usize,
    subject_len: usize,
) -> Vec<(i32, i32)> {
    if interior_start >= interior_end || subject_len < wordsize {
        return Vec::new();
    }

    let emit_left = interior_start.min(subject_len);
    let emit_right = interior_end.min(subject_len);
    let read_right = emit_right
        .saturating_add(wordsize.saturating_sub(1))
        .min(subject_len);
    let mut clipped = Vec::with_capacity(seq_ranges.len());
    for &(left, right) in seq_ranges {
        let range_left = (left.max(emit_left as i32)) as usize;
        let range_right = (right.min(read_right as i32)) as usize;
        if range_right.saturating_sub(range_left) >= wordsize {
            clipped.push((range_left as i32, range_right as i32));
        }
    }
    clipped
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:816-831 (the ranges of context 0 serve the
// positive frames, those of context 3, by `subject->length` of frame -1, the negative ones) and
// :259-310 (one list per chunk; SUBJECT_SPLIT_NO_RANGE skips the chunk's WordFinder). The same
// ranges as TBLASTN's (`translated_chunk_scan_ranges`): a nucleotide subject's lower-case runs in
// `seq_ranges`, entered for both strands (blast_aux_priv.cpp:436-454).
/// The chunks of one frame of subject `s_idx` that have ranges, with their ranges, when the subject
/// has a lower-case letter. Cold and out of line (no NCBI counterpart: code placement only).
#[cold]
#[inline(never)]
fn x_soft_subject_calls(
    subjects: Subjects<'_>,
    s_idx: usize,
    frame: &QueryFrame,
    frames: &[QueryFrame],
) -> Option<Vec<(TranslatedChunk, Vec<(i32, i32)>)>> {
    let Subjects::Fasta(records) = subjects else {
        return None;
    };
    let letters = records[s_idx].seq();
    if !letters.iter().any(u8::is_ascii_lowercase) {
        return None;
    }
    // `translated_chunk_scan_ranges` lists the chunks of NCBI's MAX_DBSEQ_LEN.
    debug_assert_eq!(tblastx_max_dbseq_len_for_run(), MAX_DBSEQ_LEN);
    let negative_first_length = frames
        .iter()
        .find(|frame| frame.frame == -1)
        .map_or(0, |frame| frame.aa_len);
    Some(
        translated_chunk_scan_ranges(
            letters,
            frame.frame,
            frame.aa_len,
            negative_first_length,
            true,
        )
        .expect("the ranges of a soft-masked subject have their sentinel"),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-830 (the frames' ranges
// mapped once per strand from the sequence's ranges in bases) and :221-311 (each frame chunked as
// a protein subject; with soft masks the ranges cut per chunk of the whole frame).
/// A masked `-db` search (`-db_soft_mask`, `-db_hard_mask`; series NP, M4b PR 2): the chunks of
/// frame `frame` of a subject whose ranges in bases are `ranges`, with their scan ranges
/// (`translated_db_mask_chunks`). Cold and out of line (no NCBI counterpart: code placement only).
#[cold]
#[inline(never)]
fn x_db_mask_calls(
    ranges: &[(i32, i32)],
    hard: bool,
    frame: &QueryFrame,
    frames: &[QueryFrame],
) -> Vec<(TranslatedChunk, Vec<(i32, i32)>)> {
    debug_assert_eq!(tblastx_max_dbseq_len_for_run(), MAX_DBSEQ_LEN);
    let negative_first_length = frames
        .iter()
        .find(|frame| frame.frame == -1)
        .map_or(0, |frame| frame.aa_len);
    crate::algorithm::common::translated_chunks::translated_db_mask_chunks(
        ranges,
        hard,
        frame.frame,
        frame.aa_len,
        negative_first_length,
        &mut crate::core::subject_split::HardSplitState::default(),
    )
    .expect("the ranges of a masked subject have their sentinel")
}

// No NCBI counterpart: looks up what `x_soft_subject_calls` computed.
/// The ranges of `chunk`; `None` for a chunk without ranges (SUBJECT_SPLIT_NO_RANGE).
#[cold]
#[inline(never)]
fn x_soft_chunk<'a>(
    calls: &'a [(TranslatedChunk, Vec<(i32, i32)>)],
    chunk: &SubjectChunk,
) -> Option<&'a [(i32, i32)]> {
    calls
        .iter()
        .find(|(call, _)| call.offset == chunk.offset)
        .map(|(_, ranges)| ranges.as_slice())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:816-831. A shorter frame takes the ranges
// of the longest frame of its strand, so the last word NCBI scans can end on the NULLB after the
// frame (blast_util.c:438-453, BLAST_GetAllTranslations).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:300-306,
// c++/src/algo/blast/core/blast_aascan.c:76-77 and c++/src/algo/blast/core/aa_ungapped.c:499-500
// NCBI's scan reads the subject's buffer wherever a range points: before the chunk for a later
// range of masks stored out of order, and past its last letter for a first range raised to one
// word at its left (the frame's next letters there, on a chunk that is not the frame's last).
/// The letters the scan of a chunk reads, and how many of them lie before the chunk: `subject`
/// alone; with `x_soft` ranges the frame from `common::translated_chunks::scan_lead` letters
/// before the chunk, to `wordsize - 1` letters (at least 1) after it or to the furthest right of
/// the ranges if that lies further, or to the sentinel after the frame. The extensions of the hits
/// read the same letters (`word_finder::ChunkCx`).
#[inline(always)]
fn x_soft_scan_letters<'a>(
    x_soft: Option<&[(i32, i32)]>,
    subject: &'a [u8],
    subject_full: &'a [u8],
    chunk: &SubjectChunk,
    wordsize: usize,
) -> (&'a [u8], usize) {
    match x_soft {
        Some(ranges) => {
            let lead = crate::algorithm::common::translated_chunks::scan_lead(ranges);
            // A range before the last one can run further into the frame than the chunk (masks
            // stored out of order in a chunked frame): the letters reach its right too.
            let reach = ranges
                .iter()
                .map(|&(_, right)| usize::try_from(right).unwrap_or(0))
                .max()
                .unwrap_or(0);
            let end =
                (1 + chunk.offset + (chunk.length + wordsize.saturating_sub(1).max(1)).max(reach))
                    .min(subject_full.len());
            (&subject_full[1 + chunk.offset - lead..end], lead)
        }
        None => (subject, 0),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:76-77 and :110
// NCBI scans from a range's left, which can lie before the chunk, and keeps each hit's offset
// from the chunk's first letter.
/// The ranges of a chunk as the scan of its letters from `lead` letters before it reads them
/// (`x_soft_scan_letters`): each moved by `lead`.
#[inline(always)]
fn x_scan_ranges(ranges: &[(i32, i32)], lead: usize) -> Vec<(i32, i32)> {
    let lead = lead as i32;
    ranges
        .iter()
        .map(|&(left, right)| (left + lead, right + lead))
        .collect()
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:190-192
// The one copy of the macro (`core::subject_split`).
use crate::core::subject_split::DBSEQ_CHUNK_OVERLAP;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:122-143
struct SubjectSplitState {
    full_right: i32,
    hard_ranges: [(i32, i32); 1],
    hm_index: usize,
    offset: i32,
    next: i32,
    /// `-db_hard_mask` (series NP, M4b PR 2): the frame's chunks, listed in order
    /// (`x_db_mask_calls`), given instead of the cut of the whole frame.
    x_listed: Option<std::vec::IntoIter<SubjectChunk>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SubjectChunk {
    offset: usize,
    length: usize,
    overlap: usize,
    /// NCBI's `Int4` chunk length (`TranslatedChunk::ncbi_length`, negative between overlapping
    /// hard masks).
    ncbi_length: i32,
    /// Whether NCBI reads the merge overlap past its list of hard ranges
    /// (`TranslatedChunk::overlap_past_list`).
    overlap_past_list: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SubjectChunkStatus {
    Done,
    Ok(SubjectChunk),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:452-584
#[derive(Default)]
struct TblastxChunkScanStats {
    hsp_saved: usize,
    hsp_filtered_by_cutoff: usize,
    score_distribution: Vec<i32>,
}

struct TblastxChunkScanResult {
    chunk: SubjectChunk,
    hits: Vec<UngappedHit>,
    stats: TblastxChunkScanStats,
    /// Whether NCBI's word finder exited on this chunk (false for a soft-masked chunk without
    /// scan ranges, `SUBJECT_SPLIT_NO_RANGE`, blast_engine.c:478-483).
    #[cfg_attr(
        any(
            not(feature = "parallel"),
            all(target_arch = "wasm32", not(feature = "wasm-threads"))
        ),
        allow(dead_code)
    )]
    exited: bool,
}

impl SubjectSplitState {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:146-184
    fn new(subject_len: usize) -> Self {
        let full_right = subject_len as i32;
        Self {
            full_right,
            hard_ranges: [(0, full_right)],
            hm_index: 0,
            offset: 0,
            next: 0,
            x_listed: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-311 (the hard chunks
    // of `s_GetNextSubjectChunk`, cut in `translated_db_mask_chunks`) and :578-584 (the merge's
    // overlap of each).
    /// The state of a frame of `subject_len` residues whose chunks are `calls`' (a hard-masked
    /// frame), each cut to the frame: a chunk that runs onto the frame's end sentinel (a shorter
    /// frame reads its strand's ranges, mapped by the longest frame) scans and extends as the chunk
    /// that ends at the frame's end, since a word or an extension stops at the sentinel
    /// (`BLAST_SCORE_MIN`).
    fn listed(subject_len: usize, calls: &[(TranslatedChunk, Vec<(i32, i32)>)]) -> Self {
        let chunks: Vec<SubjectChunk> = calls
            .iter()
            .map(|(chunk, _)| SubjectChunk {
                offset: chunk.offset,
                length: chunk.length.min(subject_len.saturating_sub(chunk.offset)),
                overlap: chunk.overlap,
                ncbi_length: chunk.ncbi_length,
                overlap_past_list: chunk.overlap_past_list,
            })
            .collect();
        let mut state = Self::new(subject_len);
        state.x_listed = Some(chunks.into_iter());
        state
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310
    fn next_chunk(&mut self, max_dbseq_len: usize, chunk_overlap: usize) -> SubjectChunkStatus {
        if let Some(listed) = &mut self.x_listed {
            return listed
                .next()
                .map_or(SubjectChunkStatus::Done, SubjectChunkStatus::Ok);
        }
        if self.next >= self.full_right {
            return SubjectChunkStatus::Done;
        }

        let residual = 0;
        self.offset = self.next - residual;
        let offset = self.offset;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-584
        //
        // Preserve the current hard-range start before `hm_index` advances in the
        // final-chunk branch below; the first chunk in a hard range has no prior
        // chunk to overlap.
        let hard_left = self.hard_ranges[self.hm_index].0;
        let hard_right = self.hard_ranges[self.hm_index].1;
        let length = if offset + (max_dbseq_len as i32) < hard_right {
            self.next = offset + max_dbseq_len as i32 - chunk_overlap as i32;
            max_dbseq_len
        } else {
            let length = (hard_right - offset).max(0) as usize;
            self.hm_index = self.hm_index.saturating_add(1);
            self.next = if self.hm_index < self.hard_ranges.len() {
                self.hard_ranges[self.hm_index].0
            } else {
                self.full_right
            };
            length
        };

        let overlap = if offset == hard_left {
            0
        } else {
            chunk_overlap
        };

        SubjectChunkStatus::Ok(SubjectChunk {
            offset: offset as usize,
            length,
            overlap,
            ncbi_length: length as i32,
            overlap_past_list: false,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1377 and
// c++/src/algo/blast/core/blast_extend.c:87-107,162-173
// Initializes a worker's diagonal table to `start` (NCBI's one-thread start for a `-db_soft_mask`
// lead subject or a `-db_hard_mask` walked/new subject, or the apart start for a walked subject
// that does not meet unwritten entries).
#[cold]
#[inline(never)]
fn x_apply_diag_start(
    start: crate::algorithm::common::hard_chunk_walk::NcbiStart,
    window: i32,
    diag_array: &mut [DiagStruct],
    diag_offset: &mut i32,
) {
    *diag_offset = start.offset;
    let fill = if start.cleared {
        DiagStruct::clear(window)
    } else {
        DiagStruct::default()
    };
    diag_array.fill(fill);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-483,804-855,1377 and
// c++/src/algo/blast/core/blast_extend.c:87-107,162-173
// For a `-db_soft_mask` stream subject whose out-of-order masks make a chunk's scan read letters
// before it, initializes this worker's diagonal table to NCBI's one-thread start at this subject
// (`XDbStream::lead_start`, series NP, M4b-T3), so clears at INT4_MAX / 4 fall where NCBI's do at
// every thread count. Returns `Ok(true)` when this subject is a lead subject.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn x_apply_lead_subject_start(
    stream: &crate::algorithm::common::x_db_stream::XDbStream<'_>,
    s_idx: usize,
    s_len: usize,
    ranges: &[(i32, i32)],
    wordsize: i32,
    window: i32,
    diag_array: &mut [DiagStruct],
    diag_offset: &mut i32,
) -> anyhow::Result<bool> {
    let mut exits = Vec::new();
    let mut split = crate::core::subject_split::HardSplitState::default();
    let lead = crate::algorithm::common::translated_chunks::translated_soft_mask_exits(
        s_len,
        wordsize as usize,
        &mut exits,
        &mut split,
        || Ok::<_, anyhow::Error>(std::borrow::Cow::Borrowed(ranges)),
    )?;
    if !lead {
        return Ok(false);
    }
    let start = stream.lead_start(s_idx, wordsize as usize, window)?;
    x_apply_diag_start(start, window, diag_array, diag_offset);
    Ok(true)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// Takes NCBI's signed `Int4` subject chunk length (`subject_len` is negative between overlapping
// hard masks, moving `diag_offset` back by that length plus `window`).
#[inline]
fn advance_tblastx_diag_offset(
    diag_offset: &mut i32,
    diag_array: &mut [DiagStruct],
    window: i32,
    subject_len: i32,
) {
    if *diag_offset >= i32::MAX / 4 {
        *diag_offset = window;
        for d in diag_array.iter_mut() {
            *d = DiagStruct::clear(window);
        }
    } else {
        *diag_offset = diag_offset.wrapping_add(subject_len).wrapping_add(window);
    }
}

use crate::core::blast_hits::{
    merge_subject_chunk_hsps_with_sort, ChunkMergeHsp, ChunkMergeUndefined,
};
use crate::core::subject_pos::{merged_bound_i32, ChunkOrigin, SubjectPos};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1464-1537,2857-3035
impl ChunkMergeHsp for UngappedHit {
    fn merge_context(&self) -> i32 {
        self.ctx_idx as i32
    }
    fn merge_subject_frame(&self) -> i32 {
        i32::from(self.s_frame)
    }
    fn merge_q_start(&self) -> i32 {
        self.q_aa_start as i32
    }
    fn merge_q_end(&self) -> i32 {
        self.q_end_int4()
    }
    fn merge_s_start(&self) -> SubjectPos {
        SubjectPos::from(self.s_start_int4())
    }
    fn merge_s_end(&self) -> SubjectPos {
        SubjectPos::from(self.s_end_int4())
    }
    fn merge_score(&self) -> i32 {
        self.raw_score
    }
    fn merge_q_gapped_start(&self) -> i32 {
        self.q_seed_off as i32
    }
    fn merge_s_gapped_start(&self) -> SubjectPos {
        SubjectPos::from(self.s_seed_int4())
    }
    fn set_merge_bounds(
        &mut self,
        q_start: i32,
        q_end: i32,
        s_start: SubjectPos,
        s_end: SubjectPos,
    ) {
        self.q_aa_start = q_start as u32;
        self.s_aa_start = merged_bound_i32(s_start) as u32;
        self.set_int4_ends(q_end, merged_bound_i32(s_end));
    }
    fn set_merge_gapped_start(&mut self, q_gapped_start: i32, s_gapped_start: SubjectPos) {
        self.q_seed_off = q_gapped_start as u32;
        self.s_seed_off = merged_bound_i32(s_gapped_start) as u32;
    }
    fn set_merge_score(&mut self, score: i32) {
        self.raw_score = score;
    }
}

/// Why the chunk merge of a list of the two-hit word finder never returns `ChunkMergeUndefined`.
/// A merge never shortens an HSP: the merged HSP takes the minimum start and the maximum end, so its
/// length is at least the longer input's. A two-hit HSP merged again in a third chunk therefore
/// still has a positive length, and the lengths of two HSPs of any chunk add up to at least 2.
const TWO_HIT_CHUNK_MERGE_IS_DEFINED: &str = concat!(
    "the two-hit word finder saves HSPs of positive length only (`convert_init_hsps_unsorted` ",
    "asserts a positive span), so the lengths of two of them add up to at least 2 in a chunk merge"
);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2857-3035, 2749-2807
// Delegates to the shared `core::blast_hits::merge_subject_chunk_hsps_with_sort` using TBLASTX's
// `Int4` score comparator and in-place stable sort (`sort_ungapped_hits_by_score_int4`), ungapped
// (no gapped merges), with no HSP count cap (`BlastHspNumMax` returns `INT4_MAX`).
fn merge_tblastx_subject_chunk_hits(
    combined: &mut Vec<UngappedHit>,
    mut incoming: Vec<UngappedHit>,
    split_offset: usize,
    chunk_overlap_size: usize,
) -> Result<(), ChunkMergeUndefined> {
    let split = ChunkOrigin::from_index(split_offset);
    let overlap = i32::try_from(chunk_overlap_size)
        .expect("the chunk overlap fits i32 (NCBI's overlap is Int4)");
    merge_subject_chunk_hsps_with_sort(
        combined,
        &mut incoming,
        split,
        overlap,
        i32::MAX as usize,
        false,
        crate::algorithm::tblastx::blast_gapalign::score_compare_ungapped_hits_int4,
        sort_ungapped_hits_by_score_int4,
    )
}

/// `-subject_besthit` on a subject frame's list after the merge of a chunk that had HSPs, in every
/// merge of the frame's chunks (the frame loop's `frame_chunks::add_chunk_result` and the unit
/// path's merges, `x_pair_par` and `x_kmerge`): before the frame's list joins the subject's and
/// before the linking. The contexts are the query frames; the end of an HSP of length 0 or less is
/// NCBI's `Int4`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:564,586-591
fn frame_subject_besthit(frame_hits: &mut Vec<UngappedHit>) {
    crate::core::blast_hits::subject_besthit(frame_hits, false, |hit| {
        crate::core::blast_hits::BestHitExtent {
            context: i64::from(hit.ctx_idx),
            query_frame: i32::from(hit.q_frame),
            offset: i64::from(hit.q_aa_start),
            end: i64::from(hit.q_end_int4()),
            query_length: 0,
        }
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3037-3051 (`Blast_HSPListAdjustOffsets`)
// For every TBLASTX chunk list; the subject's offset, end and seed are NCBI's `Int4`
// (`UngappedHit::s_start_int4`, `s_end_int4`, `s_seed_int4`): an HSP or a seed before its chunk
// (masks stored out of order) starts below 0, and an HSP of the one-hit word finder of length 0 or
// less may end before its start, below 0 in a frame's first chunk. Such a start lies in the frame
// (a range starts at the frame's first letter or after it), so the moved start is 0 or more.
fn adjust_tblastx_chunk_subject_offsets(hits: &mut [UngappedHit], offset: usize) {
    if offset == 0 {
        return;
    }
    let offset_int4 = i32::try_from(offset)
        .expect("a subject chunk's offset fits i32 (NCBI's BlastSeg offset is Int4)");
    let moved = |chunk_offset: i32, what: &str| -> i32 {
        chunk_offset
            .checked_add(offset_int4)
            .unwrap_or_else(|| panic!("{what}: a subject offset fits i32 (NCBI's Int4)"))
    };
    for hit in hits {
        let q_end = hit.q_end_int4();
        let s_end = moved(hit.s_end_int4(), "s_aa_end");
        hit.s_aa_start = u32::try_from(moved(hit.s_start_int4(), "s_aa_start"))
            .expect("s_aa_start: an HSP starts in its frame (NCBI's BlastSeg offset)");
        hit.set_int4_ends(q_end, s_end);
        hit.s_seed_off = u32::try_from(moved(hit.s_seed_int4(), "s_seed_off"))
            .expect("s_seed_off: a seed lies in its frame (NCBI's gapped_start)");
    }
}

/// Where a chunk merge of the one-hit word finder (`-window_size 0` or less) reports a refusal: the
/// search's failure, the subject's ordinal id and the window the refusal names
/// (`frame_chunks::ChunkSums::one_hit`).
#[derive(Clone, Copy)]
struct OneHitChunkMerge<'a> {
    failure: &'a crate::algorithm::tblastx::subjects::XReadFailure,
    s_idx: usize,
    window: i32,
}

impl OneHitChunkMerge<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:581-584
    // A chunk merge of a frame of the one-hit word finder whose result NCBI leaves undefined
    // (`merge_tblastx_subject_chunk_hits`) fails the search (PD-LOSAT-NCBI-DEFECTS 1.21, rule 3),
    // as the earliest such subject's error (`XReadFailure`).
    /// Refuses the search of this subject.
    #[cold]
    #[inline(never)]
    fn refuse(self, _undefined: ChunkMergeUndefined) {
        // After the reports of the batches before (`ErrorAfterBatchReports`).
        self.failure.fail(
            self.s_idx,
            anyhow::Error::new(ErrorAfterBatchReports::new(anyhow::anyhow!(
                "{} -window_size {}: a one-hit ungapped alignment whose length is 0 or less meets another in the overlap of two 5,000,000-letter parts of a subject frame, and their lengths add up to 0 (NCBI BLAST+ divides by that sum when it merges them; its result is undefined), which LOSAT does not support",
                self.failure.program(),
                self.window
            ))),
        );
    }
}

/// `settings` are the NCBI application settings that LOSAT reproduces
/// (`ncbi_environment::ApplicationSettings`): the input readers use them once
/// the program reads with `fasta_reader` (steps S3-S8 of the port plan).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:67-72
pub fn run(
    mut args: TblastxArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    // An `-import_search_strategy` was imported by the caller (`import::apply`), before the run.
    // A `-subject` record that the scope finds as a query with other contents is read, and the
    // batches resolve it (`resolve_subject_finds`, line RG-XT item X7-6).
    args.id_scope = args
        .parse_deflines
        .then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
    // NCBI's score block looks for the file of a `-matrix` that its tables do not have when it
    // sets up a batch (`TblastxArgs::find_matrix_file`); the run refuses it there, as the name
    // that NCBI aborts on (`batch_matrix_error`).
    args.find_matrix_file(&settings.matrix_search)?;
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:106-111
    // NCBI's option handlers read the subjects first, then open the query and the output,
    // then process the formatting options (blast_args.cpp:3631-3636). The thread count is
    // checked before the inputs are read, as before. LOSAT's own debug and timing output
    // (LOSAT_WASI_THREADS_DEBUG, LOSAT_TIMING, LOSAT_DEBUG_SCAN_SOFF) follows the reads and
    // does not count their time.
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
    // `ArchiveFormatRequested` parses `-outfmt` (blast_args.cpp:2745-2748) before the
    // option handlers run; a format that NCBI runs and LOSAT does not write is rejected
    // there too. `GetExportSearchStrategyStream` comes first: it creates the search strategy
    // file (`strategy::open_strategy_file`), which an error after it leaves empty; with it,
    // or with an imported strategy, a value that does not parse is left to the formatting
    // handler (`app::early_format_choice`).
    let strategy_file = crate::report::archive::strategy::open_strategy_file(
        args.export_search_strategy.as_deref(),
        args.app().name(),
    )?;
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt).into_owned();
    let choice = crate::blastinput::app::early_format_choice(
        &outfmt_bytes,
        strategy_file.is_some() || args.import.is_some(),
    )?;
    let format = choice.report_format(
        crate::blastinput::app::Program::Tblastx,
        args.out.as_deref(),
    )?;
    // The BLAST archive (outfmt 11): its request, before anything is read or written.
    // The error archives follow the `-outfmt` text (`writes_error_archive`).
    // The run's options handle, which its archive and its search strategy share.
    let options = crate::report::archive::OptionsHandle::default();
    args.archive = super::super::archive::handle_for(
        &args,
        format == Some(crate::blastinput::app::ReportFormat::ArchiveFormat),
        &options,
    )
    .map(|handle| handle.with_outfmt_text(&outfmt_bytes));
    // The search strategy's request, with the archive's options handle.
    args.strategy = strategy_file.map(|file| {
        crate::report::archive::strategy::StrategyExport::for_args(
            &args,
            file,
            choice.number(),
            &options,
        )
    });
    let archive = args.archive.clone();
    crate::utils::threading::validate_threads(args.num_threads)?;
    // The diagnostics stream: with the archive it also saves what it writes as the messages of
    // the next archive.
    let mut stderr = crate::cli::CliStderr::process();
    let mut archive_tee;
    let diagnostics: &mut (dyn std::io::Write + Send) = match &archive {
        Some(handle) => {
            archive_tee = crate::report::archive::DiagTee::new(&mut stderr, handle.clone());
            &mut archive_tee
        }
        None => &mut stderr,
    };
    // The run of an imported strategy takes `-query_loc`, `-query`, `-out` and the formatting
    // options here, before the database arguments (`import::before_database`).
    let early = match crate::report::archive::read::import::before_database(
        &args,
        &mut *diagnostics,
        archive.as_ref(),
    ) {
        Ok(early) => early,
        Err(error) => {
            write_run_error_archive(&args, archive.as_ref(), &error);
            return Err(error);
        }
    };
    let (early_query, early_out) = early.map(|files| (files.query, files.out)).unzip();
    // The taxid or seqid list (line DI-8): NCBI's handler of the database arguments
    // (`s_GetTaxIDList`, `CSeqDBFileGiList`) comes before the other option handlers
    // (`m_BlastDbArgs` is among the first of `CBlastpAppArgs`' `m_Args`, blastp_args.cpp:61-65)
    // and before `CStdCmdLineArgs`, which opens the query and the output: its warning before
    // theirs (probe F04 of line DI-8), and a list error leaves no `-out`, only the error archive
    // that NCBI's `PrintErrorArchive` writes for outfmt 11 (probe E of line DI-8).
    let list = match args.database_name() {
        Some(_) => {
            match args.db_filter.resolve(
                &settings,
                args.app().ncbi_name(),
                &mut crate::report::archive::RunDiagnostics::new(
                    &mut *diagnostics,
                    archive.as_ref(),
                ),
            ) {
                Ok(list) => list,
                Err(error) => {
                    write_run_error_archive(&args, archive.as_ref(), &error);
                    return Err(error);
                }
            }
        }
        None => None,
    };
    // `-db`: no subject file; the database is opened after the options are processed
    // (`search_cli`), where NCBI's `InitializeSubject` opens it (tblastx_app.cpp:113-119).
    let subjects_read = if args.db.is_some() {
        Ok((Vec::new(), Placements::default(), None))
    } else {
        read_subject_set(&args, settings.clone(), &mut *diagnostics)
    };
    // NCBI reads the `-subject` file inside `Run`, after the diagnostics handler that saves the
    // messages is set: an error archive follows the error.
    let (subjects, subject_placements, x_stores) = match subjects_read {
        Ok(read) => read,
        Err(error) => {
            write_run_error_archive(&args, archive.as_ref(), &error);
            return Err(error);
        }
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3456-3481
    // The query is opened, then the output file is created (`-` is standard output); the
    // query is read after both, so an output file that is the query file reads empty.
    // NCBI opens the query file inside `Run` too: its error is saved and an error archive
    // follows.
    let query_file = match early_query.map_or_else(
        || crate::blastinput::input_files::open_input(&args.query, "query", args.app().name()),
        Ok,
    ) {
        Ok(file) => file,
        Err(error) => {
            write_run_error_archive(&args, archive.as_ref(), &error);
            return Err(error);
        }
    };
    let out_file = early_out.map_or_else(|| open_out_file(&args), Ok)?;
    // LOSAT's reports read the format number that NCBI reads: the number and the custom fields,
    // or the value as given when it has a delimiter, which `normalized` drops and the custom
    // tabular report reads (`report::output_format`, which parses it again as NCBI does).
    // A value not read yet (`EarlyFormat::Deferred`) fails at the options' handlers (`search_cli`).
    let outfmt: Vec<u8> = match choice.parsed() {
        Some(parsed) if parsed.delimiter.is_empty() => parsed.normalized(),
        _ => outfmt_bytes.clone(),
    };
    // NCBI's posts of the stream carry the running application's prefix (`SetDiagPostPrefix`),
    // also where it runs another program's strategy.
    let mut stream = crate::cli::ReportStream::of_cli(
        out_file,
        args.app().ncbi_name(),
        &outfmt_bytes,
        args.strategy.as_ref(),
    );
    let strategy = args.strategy.clone();
    let result = {
        let mut outputs =
            ReportOutputs::single(&outfmt, OutputSink::Report(&mut stream), &mut *diagnostics);
        search_cli(
            args,
            list,
            query_file,
            &subjects,
            &subject_placements,
            x_stores.as_deref(),
            &mut outputs,
            settings,
        )
    };
    // A post of the search strategy left unwritten is LOSAT's internal error (`end_run`).
    let result = crate::report::archive::strategy::end_run(
        strategy.as_ref(),
        &mut *diagnostics,
        archive.as_ref(),
        result,
    );
    // `~CBlastFormat` and `CATCH_ALL`: a failed report ends the run as NCBI's does.
    let result = stream.finish(result);
    // NCBI writes an error archive after the archives of the batches before when the
    // application stops with one of its own errors, and when the run ends with messages that
    // no archive carried (`PrintErrorArchive` after its `CATCH_ALL`, whatever the status).
    if let Some(handle) = &archive {
        match &result {
            Err(error) => {
                if let Some(lines) = super::super::archive::error_lines(error, false) {
                    let _ = crate::report::archive::write_error_archive_after_post(
                        handle,
                        error,
                        &lines,
                        &mut stream,
                    );
                } else if let Some(lines) = crate::report::archive::silent_end_lines(handle, error)
                {
                    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:218-221
                    // A run that `CATCH_ALL` ended without a post (`cli::NativeError::silent_end`,
                    // such as a database header record's `CEofException`): write the error archive
                    // of the messages saved before it.
                    let _ =
                        crate::report::archive::write_error_archive(handle, &lines, &mut stream);
                }
            }
            Ok(()) => {
                if handle.has_messages() {
                    let _ = crate::report::archive::write_error_archive(handle, &[], &mut stream);
                }
            }
        }
    }
    // What was written before an error (such as the outfmt 0 prolog) stays in the file.
    // The run's end: a failed write of the report that the run went on after (SAM's records,
    // outfmt 11's 802.4 post, a write NCBI makes unchecked) ends it with exit status 6
    // (`ReportStream::end`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    stream.end(result)
}

/// The error archive of a run that stopped in `Run` with `error` before its search wrote
/// anything, when NCBI writes one (`PrintErrorArchive`): into `-out`, or nothing when that
/// cannot be opened (NCBI's call swallows that).
fn write_run_error_archive(
    args: &TblastxArgs,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    error: &anyhow::Error,
) {
    crate::report::archive::write_run_error_archive(
        archive,
        error,
        args.out.as_deref(),
        args.app().ncbi_name(),
        &args.outfmt,
    );
}

/// The `-out` file, created (`-`: standard output).
fn open_out_file(args: &TblastxArgs) -> Result<Option<std::fs::File>> {
    args.out
        .as_deref()
        .filter(|path| path.as_os_str() != "-")
        .map(crate::cli::create_out_file)
        .transpose()
}

/// The subjects of `-subject` (after `-subject_loc`) as NCBI's option handlers read them, with
/// their messages.
fn read_subject_set(
    args: &TblastxArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    diagnostics: &mut dyn std::io::Write,
) -> Result<(
    Vec<FastaRecord>,
    Placements,
    Option<Vec<crate::sequence::packed_subject::PackedNucleotide>>,
)> {
    use crate::blastinput::input_files;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2553-2557
    // The first handler opens and reads the subjects (an empty subject set fails there),
    // as BLASTN's `run`.
    // An imported strategy's subject Bioseqs (`import::apply`) stand for `-subject`.
    let subject_file = match (
        args.import.as_ref().and_then(|run| run.subjects.as_ref()),
        &args.subject,
    ) {
        (Some(text), _) => {
            crate::report::archive::read::import::ImportRun::input_of("subject", text)?
        }
        (None, Some(subject_path)) => {
            input_files::open_input(subject_path, "subject", args.app().name())?
        }
        (None, None) => return Err(crate::blastinput::app::missing_subject_error()),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2537-2545
    // The subject range is read after the subject file is opened, before it is read.
    let subject_range = parse_optional_range(args.subject_loc.as_deref(), RangeRole::Subject)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:242-246
    // NCBI reads the records one at a time, writes each one's messages as it reads it, and
    // checks each one's range after reading it: a range that starts past the end of a
    // record stops the reading there (`read_subjects`). Records without residues (and
    // intervals without letters) are read without a message and reported when the search
    // is set up (`make_formatter`).
    let mut subject_source = FastaInputSource::from_file(
        subject_file,
        ReaderConfig::subject(args.app().name(), false, settings.data_loaders)
            .with_record_files(crate::api::input::RecordFiles::new(
                args.archive.is_some(),
                args.strategy.is_some(),
            ))
            .with_parse_deflines(args.parse_deflines),
    );
    subject_source.set_id_scope(args.id_scope.clone());
    // Diagnostic (LOSAT_TIMING): the subject FASTA for the common line (utils/xtiming.rs); with
    // LOSAT_X_TBXSTORE the packing of each record is in this interval too. No NCBI counterpart.
    let t_read_fasta = crate::utils::xtiming::clock();
    // EXPERIMENT (LOSAT_X_TBXSTORE): each record's letters packed as it is read
    // (`x_read_packed_subjects`, cut to `-subject_loc` first); the search reads the stores as
    // a database's (`Subjects::Stored`), the reports by record. A set with a byte without an
    // ncbi4na code (the FASTA reader gives none: it reads `U` as `T`) or a record over `u32::MAX`
    // bases keeps every record's letters. The archive of `-subject` writes every subject's whole
    // letters (and its deflines) in every batch, which the packed stores do not keep (they hold
    // the interval of a `-subject_loc` and no letters), so a run that writes it (or the search
    // strategy's requests, which hold the same Bioseqs) reads the records as the switch's `=0`
    // side does (as TBLASTN's `x_tbn_store`). So does `-lcase_masking`: the
    // scan reads the case of the letters (`x_soft_subject_calls`).
    let mut warn = |message: &[u8]| std::io::Write::write_all(&mut *diagnostics, message);
    let (subjects, subject_placements, stores) = if super::super::subjects::x_tbx_store()
        && args.archive.is_none()
        && args.strategy.is_none()
        && !args.lcase_masking
    {
        let (subjects, stores, placements) =
            crate::blastinput::x_packed_subjects::x_read_packed_subjects(
                &mut subject_source,
                subject_range.as_ref(),
                &mut warn,
                args.num_threads,
                args.app().name(),
            )?;
        crate::utils::xreach::x_reach!("LOSAT_X_TBXSTORE", stores.is_some());
        (subjects, placements, stores)
    } else {
        let read_subject_records =
            read_subjects(&mut subject_source, subject_range.as_ref(), &mut warn)?;
        match cut_subjects(&read_subject_records, subject_range.as_ref())? {
            Some((cut, placements)) => (cut, placements, None),
            None => (read_subject_records, Placements::default(), None),
        }
    };
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
    drop(subject_source);
    check_subjects_not_empty(&subjects)?;
    Ok((subjects, subject_placements, stores))
}

/// NCBI's error for a subject file without records, raised when it reads the subjects.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
fn check_subjects_not_empty(subjects: &[FastaRecord]) -> Result<()> {
    if subjects.is_empty() {
        return Err(crate::blastinput::app::engine_error(
            "Empty CBlastQueryVector",
        ));
    }
    Ok(())
}

/// NCBI's processing of the options of tblastx after the files are opened: the handlers in
/// the order of `CTblastxAppArgs` (the -seg value; the formats of other programs and the
/// warning for a hit list size below 5), then `Validate` (the threshold and the word size
/// of the lookup table, then the e-value), with NCBI's errors.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2975-2977
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1303-1310,1358-1364
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1518-1523
/// TBLASTX has no cutoff score option, so an `-evalue` of 0 (or one that reads as 0) fails.
fn check_ncbi_options(
    args: &TblastxArgs,
    choices: &[crate::blastinput::app::EarlyFormat],
    diagnostics: &mut dyn std::io::Write,
) -> Result<(
    Option<SequenceRange>,
    ReportCounts,
    Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>,
)> {
    use crate::blastinput::app::{formatting_handler_check_of_run, options_error, Program};
    args.seg_spec()?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1975-1991 (the
    // query options handler reads the strand before the range)
    // The command line's parser has checked the value, a caller of `run_local` has not: a value
    // other than `both`, `plus` and `minus` is the parser's argument error.
    crate::algorithm::blastn::args::QueryStrand::parse(&args.strand)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1995-1999
    // The query options handler comes after the filtering handler and before the
    // formatting handler (tblastx_args.cpp:44-125).
    // An imported strategy's query range stands for `-query_loc`'s (`import::apply`).
    let query_range = match args.import.as_ref().and_then(|import| import.query_range) {
        Some(range) => Some(range),
        None => crate::blastinput::seq_range::parse_optional_range(
            args.query_loc.as_deref(),
            crate::blastinput::seq_range::RangeRole::Query,
        )?,
    };
    // Each requested format's (the library's `-outfmt` values are its outputs', not `args.outfmt`).
    let mut outfmts = Vec::with_capacity(choices.len());
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt);
    for choice in choices {
        let choice = choice.at_formatting_handler(&outfmt_bytes)?;
        formatting_handler_check_of_run(&choice, args.app(), Program::Tblastx)?;
        outfmts.push(choice.number);
    }
    // The hit list size and the counts of the pairwise report
    // (`blastinput::report_counts`), with the handler's warnings: the diagnostics get the first
    // format's lines, the run's archive saves those of the archive alone (`HandlerLines`).
    let html = crate::blastinput::app::html_links(
        args.html,
        crate::report::archive::options::RequestKind::from(args.app()),
        crate::report::archive::options::RequestKind::Tblastx,
        args.database_name().as_deref(),
        &outfmts,
    )?;
    let (counts, lines) = crate::blastinput::report_counts::run_report_counts_with(
        args.app().ncbi_name(),
        &outfmts,
        args.max_target_seqs,
        args.num_descriptions,
        args.num_alignments,
        &args.formatting,
    )?;
    crate::report::archive::read::import::ImportRun::write_handler_lines(
        args.import.as_ref(),
        &lines,
        &mut *diagnostics,
        args.archive.as_ref(),
    )?;
    // The index arguments' error and the warnings for the options that an imported strategy
    // replaces come after the formatting handler's (`ImportRun::after_database`).
    crate::report::archive::read::import::ImportRun::after_database(
        args.import.as_ref(),
        &mut *diagnostics,
    )?;
    // (`threshold <= 0` is false for NaN, as in C.)
    if args.word_threshold() <= 0.0 {
        return Err(options_error("Non-zero threshold required"));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1312-1318
    // The command line's `-word_size` is at least 2 (`protein_word_size`); a caller of
    // `run_local` sets the field itself.
    if args.word_size() <= 0 {
        return Err(options_error("Word-size must be greater than zero"));
    }
    if args.word_size() > 4 {
        return Err(options_error(
            "Word-size must be less than 6 for protein comparison",
        ));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:608-618 (the initial
    // word options' check, after the lookup table's and before the hit saving options')
    // (`<= 0.0` is false for NaN, as in C.)
    if args.x_drop_ungapped_bits() <= 0.0 {
        return Err(options_error("x_dropoff must be greater than zero"));
    }
    // The hit saving options' check of the hit list size comes before the e-value's.
    counts.validate()?;
    if args.evalue <= 0.0 {
        return Err(options_error(
            "expect value or cutoff score must be greater than zero",
        ));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1525-1534 (after the
    // e-value's check, before the culling limit's)
    // `-max_intron_length` (blast_args.cpp:949-958 sets it, 0 when omitted); the culling limit is
    // at least 0 (`nonnegative_ncbi_integer`).
    if args.max_intron_length.unwrap_or(0) != 0 {
        return Err(options_error(
            "Uneven gap linking of HSPs is allowed for blastx, tblastn, and psitblastn only",
        ));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1543-1548 (the HSP
    // filtering options, the last check of the hit saving options)
    crate::blastinput::app::check_hsp_filtering(
        args.culling_limit,
        args.best_hit_overhang,
        args.best_hit_score_edge,
    )?;
    Ok((query_range, counts, html))
}

/// The `-outfmt` of the command line (`check_ncbi_options`), as `app::early_format_choice` reads
/// it: where the argv names a search strategy file a value that does not parse is
/// `check_ncbi_options`' to reject, at its formatting handler (the command line's run has made the
/// file then; the checks of the options alone, `check_options`, read the argv as that run).
fn cli_outfmts(args: &TblastxArgs) -> Result<[crate::blastinput::app::EarlyFormat; 1]> {
    Ok([crate::blastinput::app::early_format_choice(
        crate::utils::os_bytes::os_str_bytes(&args.outfmt),
        args.export_search_strategy.is_some(),
    )?])
}

/// The requested formats as NCBI parses `-outfmt` (`check_ncbi_options`), as the command line's
/// (`cli_outfmts`): where the argv names a search strategy file a value that does not parse is
/// left to the formatting handler, which reads the arguments' `-outfmt` again (LOSAT Web gives
/// such a value as the run's one format and as the arguments' `-outfmt`).
fn output_choices(
    outputs: &ReportOutputs<'_>,
    args: &TblastxArgs,
) -> Result<Vec<crate::blastinput::app::EarlyFormat>> {
    outputs
        .formats
        .iter()
        .map(|format| {
            crate::blastinput::app::early_format_choice(
                format.outfmt,
                args.export_search_strategy.is_some(),
            )
        })
        .collect()
}

/// The checks of the options alone, without the inputs (the `validate` of web ABI v2):
/// NCBI's processing of the options and LOSAT's limits.
pub fn check_options(args: &TblastxArgs) -> Result<()> {
    // `-db` is checked as the command line checks it: the database is opened by the run
    // (`run_local_database`, which LOSAT Web's host gives the run's files; line WQA D12a).
    check_ncbi_options(args, &cli_outfmts(args)?, &mut std::io::sink())?;
    // The host validates the argv it runs, with its `-num_threads` (docs/web/abi_v2.md).
    crate::utils::threading::validate_threads(args.num_threads)
}

/// What `search_cli` and `run_local_database` do after the options are processed and before the
/// query: the opening of the database of `-db` (`list`: its taxid or seqid list, `None` for a
/// search without `-db`; `opened`: its opening made before, `library_batch_sizes_opened`, which
/// the search takes, its error here too), and what the requested reports ask of it.
fn open_search_database(
    args: &mut TblastxArgs,
    list: Option<&crate::seqdb::DbList>,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
    opened: Option<crate::algorithm::common::database::OpenedDatabase>,
) -> Result<Option<super::super::database::TblastxDatabase>> {
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:113-119
    // `-db`: the database opens after the options are processed, before `Query is Empty!`
    // (`TblastxDatabase::open`).
    let database = match args.database_name() {
        Some(name) => {
            let (keeps_scope, separate_xml2) = crate::report::db_subject::FormatThrow::scope_flags(
                outputs.formats.first().map(|format| format.outfmt),
            );
            let database = super::super::database::TblastxDatabase::open_restricted(
                &name,
                settings,
                list,
                args.db_mask.option().as_ref(),
                &mut crate::report::archive::RunDiagnostics::new(
                    &mut *outputs.diagnostics,
                    args.archive.as_ref(),
                ),
                args.app(),
                opened,
            )?
            .reading_tax_names(
                crate::algorithm::common::database::TaxNameReads::NONE
                    .of_formats(outputs.formats.iter().map(|format| format.outfmt)),
            )
            .showing_gis(args.show_gis)
            .after_calls(args.first_query_ordinal > 0)
            .keeping_scope(
                keeps_scope,
                separate_xml2,
                crate::report::db_subject::FormatThrow::record_keeps_scope(
                    outputs.formats.iter().map(|format| format.outfmt),
                ),
            )
            // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:191-194
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:142-154
            // NCBI's tblastx has no `-mt_mode`: its search runs `-num_threads` (capped at the
            // host's CPUs) on the database, so at more than one its scan stops at the first
            // sequence of negative length.
            .with_mt_stop_at_negative(
                crate::algorithm::common::database::ncbi_effective_threads(args.num_threads) > 1,
            );
            crate::algorithm::common::database::note_archive_database_filter(
                args.archive.as_ref(),
                args.strategy.as_ref(),
                &args.db_filter,
                database.list_gis(),
                database.list_taxids(),
                database.db.request_numbers(),
                true,
                args.searchsp.is_some_and(|space| space != 0),
                args.dbsize.is_some_and(|size| size > 0),
                args.app().name(),
            )?;
            Some(database)
        }
        None => None,
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-133
    // A tabular field list that looks every taxid up (the plural names of the taxonomy database,
    // the organism report) asks whether `taxdb.bti` is on the search path: the plural names'
    // formatters warn without it (`tabular`), as BLASTN and TBLASTN. A `-db` search asks its
    // database, a `-subject` search the search path of NCBI's databases (`subject_taxonomy`).
    match database.as_ref() {
        Some(database) => {
            if outputs.formats.iter().any(|format| {
                matches!(
                    report::output_format(format.outfmt),
                    report::TblastxOutputFormat::CustomTabular(spec) if spec.looks_up_every_taxid()
                )
            }) {
                args.tabular_taxdb = Some(database.taxdb_found());
            }
        }
        None => subject_taxonomy(
            args,
            Some(&crate::algorithm::common::database::TaxdbSetting::of(
                settings,
            )),
            outputs,
        ),
    }
    // LOSAT's refusal of a database name for the Seq-annot formats, before the search
    // (`report::serial::seqalign::check_database`).
    if let Some(database) = database.as_ref() {
        for format in &outputs.formats {
            if let report::TblastxOutputFormat::Seqalign(serial) =
                report::output_format(format.outfmt)
            {
                crate::report::serial::seqalign::check_database(
                    serial,
                    database.name(),
                    args.app(),
                )?;
            }
        }
    }
    Ok(database)
}

/// What the reports of `outputs` of a `-subject` search ask of the taxonomy database, through
/// `setting` (`common::database::subject_taxonomy`): asked by the command line
/// (`open_search_database`) and by a search of records (`run_local`) at the same point, after the
/// options are processed.
fn subject_taxonomy(
    args: &mut TblastxArgs,
    setting: Option<&crate::algorithm::common::database::TaxdbSetting>,
    outputs: &ReportOutputs<'_>,
) {
    let taxonomy = crate::algorithm::common::database::subject_taxonomy(
        setting,
        outputs
            .formats
            .iter()
            .filter_map(|format| match report::output_format(format.outfmt) {
                report::TblastxOutputFormat::CustomTabular(spec) => Some(spec),
                _ => None,
            }),
    );
    args.subject_taxdb = taxonomy.taxdb;
    args.tabular_taxdb = taxonomy.found;
}

/// The part of `run` after the output is opened: the options, `Query is Empty!`, the formatter
/// (`make_formatter`), the prologs, the reading of the queries and the search
/// (`search_after_formatter`).
fn search_cli(
    mut args: TblastxArgs,
    list: Option<crate::seqdb::DbList>,
    query_file: crate::blastinput::input_files::InputFile,
    subjects: &[FastaRecord],
    subject_placements: &Placements,
    x_stores: Option<&[crate::sequence::packed_subject::PackedNucleotide]>,
    outputs: &mut ReportOutputs<'_>,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    let (query_range, counts, html_links) =
        check_ncbi_options(&args, &cli_outfmts(&args)?, outputs.diagnostics)?;
    args.report_counts = counts;
    args.html_links = html_links;
    let database = open_search_database(&mut args, list.as_ref(), &settings, outputs, None)?;
    let source = match &database {
        Some(database) => SubjectSource::Database(database),
        None => SubjectSource::Fasta {
            records: subjects,
            placements: subject_placements,
            x_stores,
        },
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:125-135
    //
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-860
    // The query's data loaders are those of the subjects (`SDataLoaderConfig`). The position
    // is taken on the opened file, before it is read (`stream_is_empty`), as BLASTN's
    // `search_cli`. When the subjects were read from standard input too, `cin` has reached
    // its end (a failed stream), so NCBI gets no position for the query either, and its
    // reader is at its end: no query batch is read.
    let shared_standard_input = args.query.as_os_str() == "-"
        && args
            .subject
            .as_deref()
            .is_some_and(|path| path.as_os_str() == "-");
    let mut query_source = FastaInputSource::from_file(
        query_file,
        ReaderConfig::query(args.app().name(), false, settings.data_loaders)
            .with_record_files(crate::api::input::RecordFiles::new(
                args.archive.is_some(),
                args.strategy.is_some(),
            ))
            .with_parse_deflines(args.parse_deflines)
            .with_strand(&args.strand),
    );
    query_source.set_id_scope(args.id_scope.clone());
    if !shared_standard_input && query_source.stream_is_empty() {
        outputs.diagnostics.write_all(
            format!("Warning: [{}] Query is Empty!\n", args.app().ncbi_name()).as_bytes(),
        )?;
        // NCBI returns from `Run` here, before its `PrintErrorArchive`: the message is not an
        // archive's.
        if let Some(handle) = &args.archive {
            handle.take_messages();
        }
        return Ok(());
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-178
    // NCBI makes its formatter after `Query is Empty!` and the batch size, and before it reads
    // the first batch of queries (`make_formatter`): a search that ends there has read no query
    // record.
    let formatter = make_formatter(&args, &source, outputs)?;
    // The queries are read after the prologs (`search_after_formatter`).
    search_after_formatter(
        args,
        formatter,
        QueryInputs::Source(Box::new(query_source)),
        query_range,
        source,
        outputs,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI formats one result set without searching again; several requested formats
// are several CBlastFormat printers over the same result set.
/// Runs one TBLASTX search over already parsed records and writes every requested
/// output format from the same result (the shared entry of the CLI, web ABI v1 and
/// v2), and gives the caller the final hit list (`ReportOutputs::hits`).
///
/// Each requested `-outfmt` is validated as on the command line, before the search
/// starts. The `-query` and `-subject` values of `args` are used only as display names.
/// The records are those of NCBI's reader (`blastinput::fasta_reader`; their messages
/// are written where NCBI reads them): queries without a record are NCBI's
/// `Query is Empty!`.
pub fn run_local(
    mut args: TblastxArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // The command line checks `-strand` when it reads it (NCBI's argument reader), before anything
    // else; a caller of `run_local` has not (blastn's `run_local` does the same).
    crate::algorithm::blastn::args::QueryStrand::parse(&args.strand)?;
    // The file of an unknown `-matrix`, then, as the command line's `run` looks it up.
    if let Some(search) = args.matrix_search.take() {
        args.find_matrix_file(&search)?;
    }
    // `run_local` searches subject records; a `-db` search runs through `run_local_database`.
    if args.db.is_some() {
        anyhow::bail!(crate::api::local_blast::RUN_LOCAL_DB_REFUSAL);
    }
    // NCBI parses -outfmt before its option handlers read the subjects (BLASTN's
    // `run_local`), with LOSAT's refusals; `check_ncbi_options` and `search` check the formats
    // again, after `-out` is opened, as on the command line.
    report_formats(outputs, &args)?;
    // The BLAST archive (outfmt 11) among the formats: its request and a diagnostics stream that
    // saves the messages. The records' deflines are
    // those the caller's reader kept; records without one get `>` and their title.
    let archive_requested = outputs
        .formats
        .iter()
        .any(|format| report::output_format(format.outfmt) == report::TblastxOutputFormat::Archive);
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    if archive_requested && args.archive.is_none() {
        args.archive = super::super::archive::handle_for(
            &args,
            true,
            &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
        )
        .map(|handle| outputs.with_archive_outfmt(handle));
    }
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input();
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| run_local_formats(args, query_records, query_end, subject_records, outputs),
    )
}

/// `run_local` from the thread count on, with its archive and its search strategy set up.
fn run_local_formats(
    mut args: TblastxArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The thread count is checked before the inputs are read, as on the command line (`run`).
    crate::utils::threading::validate_threads(args.num_threads)?;
    // The subject range and its record checks come where NCBI reads the subjects (`run`):
    // the messages of each record read, up to a record whose range starts past its end.
    let subject_range = parse_optional_range(args.subject_loc.as_deref(), RangeRole::Subject)?;
    for record in &subject_records[..subjects_read(subject_records, subject_range.as_ref())] {
        outputs.diagnostics.write_all(&record.warnings)?;
    }
    let ranged_subjects = cut_subjects(subject_records, subject_range.as_ref())?;
    check_subjects_not_empty(subject_records)?;
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    let (query_range, counts, html_links) =
        check_ncbi_options(&args, &output_choices(outputs, &args)?, outputs.diagnostics)?;
    args.report_counts = counts;
    args.html_links = html_links;
    // The taxonomy database of the reports, where the command line asks (`open_search_database`).
    let setting = args.taxdb_setting.take();
    subject_taxonomy(&mut args, setting.as_ref(), outputs);
    let whole_subjects = Placements::default();
    let (searched_subjects, subject_placements) = match &ranged_subjects {
        Some((cut, placements)) => (cut.as_slice(), placements),
        None => (subject_records, &whole_subjects),
    };
    search(
        args,
        query_records,
        query_end.reading(),
        query_range,
        SubjectSource::Fasta {
            records: searched_subjects,
            placements: subject_placements,
            x_stores: None,
        },
        outputs,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:113-119
/// Runs one TBLASTX search of the records `query_records` against the database of `args` and
/// writes every requested output format from the same result (the library API's entry; the
/// command line's is `run`). `settings` are the NCBI application settings, which find the
/// database. The steps are `run`'s and `search_cli`'s, in their order; what differs is what they
/// read: the records are read already, and the outputs are the caller's. An archive (outfmt 11)
/// ends as the command line's does (`ReportOutputs::finish_archive`).
/// Outfmt 5 and the formats whose scope holds one query batch are searched apart where a later
/// batch reads a record that meets an earlier batch's (`ReportOutputs::search_spans_apart`).
pub fn run_local_database(
    args: TblastxArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // Outfmt 5 and the formats of one batch's scope read the queries apart where a later batch
    // meets an earlier batch's query (line RG-XT item X7-2h V1). The database that BLASTN's
    // application running a TBLASTX strategy opened for its mixer's first size is the first
    // search's, as BLASTN's own (`blastn::blast_engine::run_local_database`): the call opens it
    // once more only for a later search.
    let opened = std::cell::Cell::new(None);
    outputs.search_spans_apart(
        (args, settings),
        |(args, settings)| {
            crate::blastinput::query_batch::BatchCount::later_batch_meets_earlier(
                "TBLASTX",
                args.parse_deflines,
                query_records,
                crate::report::archive::read::import::ImportRun::query_range_of(
                    args.import.as_ref(),
                    args.query_loc.as_deref(),
                ),
                || {
                    let (sizes, database) = library_batch_sizes_opened(args, &[], settings)?;
                    opened.set(database);
                    Ok(sizes)
                },
            )
        },
        |(args, _)| {
            crate::report::archive::strategy::StrategyExport::later_search(&mut args.strategy)
        },
        |(args, settings), outputs| {
            let database = opened.take();
            search_formats_database(args, query_records, query_end, settings, database, outputs)
        },
    )
}

/// `run_local_database` of the formats of one search, which takes the database's opening made
/// before (`opened`, `open_search_database`).
fn search_formats_database(
    mut args: TblastxArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    opened: Option<crate::algorithm::common::database::OpenedDatabase>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // The command line checks `-strand` when it reads it (NCBI's argument reader), before anything
    // else; a caller of `run_local` has not (blastn's `run_local` does the same).
    crate::algorithm::blastn::args::QueryStrand::parse(&args.strand)?;
    // The file of an unknown `-matrix`, then, as the command line's `run` looks it up.
    args.find_matrix_file(&settings.matrix_search)?;
    // NCBI parses -outfmt before its option handlers run, with LOSAT's refusals;
    // `check_ncbi_options` and `search` check the formats again, after `-out` is opened.
    report_formats(outputs, &args)?;
    let archive_requested = outputs
        .formats
        .iter()
        .any(|format| report::output_format(format.outfmt) == report::TblastxOutputFormat::Archive);
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    args.archive = super::super::archive::handle_for(
        &args,
        archive_requested,
        &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
    )
    .map(|handle| outputs.with_archive_outfmt(handle));
    crate::utils::threading::validate_threads(args.num_threads)?;
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input();
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| search_database(args, query_records, query_end, settings, opened, outputs),
    )
}

/// `run_local_database` from the taxid or seqid list on, with the database's opening made before
/// (`opened`, `open_search_database`).
fn search_database(
    mut args: TblastxArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    opened: Option<crate::algorithm::common::database::OpenedDatabase>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The handler of the database arguments reads the list before the other handlers (`run`).
    let list = args.db_filter.resolve(
        &settings,
        args.app().ncbi_name(),
        &mut crate::report::archive::RunDiagnostics::new(
            &mut *outputs.diagnostics,
            args.archive.as_ref(),
        ),
    )?;
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    let (query_range, counts, html_links) =
        check_ncbi_options(&args, &output_choices(outputs, &args)?, outputs.diagnostics)?;
    args.report_counts = counts;
    args.html_links = html_links;
    let database = open_search_database(&mut args, list.as_ref(), &settings, outputs, opened)?
        .ok_or_else(crate::blastinput::app::missing_subject_error)?;
    search(
        args,
        query_records,
        query_end.reading(),
        query_range,
        SubjectSource::Database(&database),
        outputs,
    )
}

/// Each requested format as NCBI parses `-outfmt` before its option handlers run, and LOSAT's
/// rejection of a format that its TBLASTX does not write (`ReportOutputs::early_choices`): the
/// command line's checks before it opens `-out` (`run`). NCBI's formatting handler comes after
/// (`check_ncbi_options`, `check_report_formats`), and so does the error of a value left to it
/// with a search strategy file.
fn report_formats(outputs: &ReportOutputs<'_>, args: &TblastxArgs) -> Result<()> {
    outputs
        .early_choices(
            crate::blastinput::app::Program::Tblastx,
            args.out.as_deref(),
            args.export_search_strategy.is_some() || args.import.is_some(),
        )
        .map(drop)
}

/// Each requested format as NCBI reads `-outfmt`: NCBI's errors, and a rejection of a
/// format that LOSAT's TBLASTX does not write.
///
/// `out` is the run's `-out` (a format with the caller's receiver of side files takes that
/// receiver's, `FormatOutput::side_out`): outfmt 13 and 14 write side files next to it, and fail
/// on standard output (`xinclude_check_for`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2887
/// The formatting handler checks the custom delimiter of each format that LOSAT writes too
/// (`formatting_handler_check`; the command line's comes before, in `check_ncbi_options`).
fn check_report_formats(
    outputs: &ReportOutputs<'_>,
    out: Option<&std::path::Path>,
    running: crate::blastinput::app::Program,
) -> Result<()> {
    use crate::blastinput::app;
    for format in &outputs.formats {
        let choice = app::parse_formatting_string(format.outfmt)?;
        app::report_format(&choice, app::Program::Tblastx, format.side_out(out))?;
        app::formatting_handler_check_of_run(&choice, running, app::Program::Tblastx)?;
    }
    // The XInclude formats without a file, the one check of every program (`ReportOutputs`).
    outputs.xinclude_check(out)
}

/// The search of the records handed in by `run_local`'s entries (`run_local_formats`,
/// `search_database`), read before, after NCBI's checks of the options and the reading of the
/// subjects: `Query is Empty!` for records without a query, the formatter (`make_formatter`) and
/// the search (`search_after_formatter`). The command line makes its formatter and writes its
/// prologs before it reads its queries (`search_cli`).
fn search(
    args: TblastxArgs,
    query_records: &[FastaRecord],
    reading: QueryReading,
    query_range: Option<SequenceRange>,
    source: SubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // NCBI reads the subjects before the queries (`run`); the records are those of NCBI's
    // reader (`fasta_reader`; `run_local`'s callers read them so). The CLI has already
    // reported an empty query file (`search_cli`); the records of the other callers get NCBI's
    // warning for an input without records.
    if query_records.is_empty() && matches!(reading, QueryReading::Records) {
        outputs.diagnostics.write_all(
            format!("Warning: [{}] Query is Empty!\n", args.app().ncbi_name()).as_bytes(),
        )?;
        return Ok(());
    }
    let formatter = make_formatter(&args, &source, outputs)?;
    search_after_formatter(
        args,
        formatter,
        QueryInputs::Records(query_records, reading),
        query_range,
        source,
        outputs,
    )
}

/// What the formatter leaves the search (`make_formatter`).
struct Formatter {
    /// The query batch size of the running application (`None`: BLASTN's, read after the prolog
    /// and before the queries, `search_after_formatter`).
    batch_size: Option<u32>,
    /// The database masking that the formatter resolved (`TblastxDatabase::open_at_formatter`).
    db_mask: Option<crate::blastinput::db_mask::ResolvedMask>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-173
/// The steps of a search from `Query is Empty!` to the point where NCBI reads its first batch of
/// queries: the batch size, NCBI's formatter (the empty subjects' warnings, the database masking
/// and each name opened again, the `-db` list's sums), the checks of the report formats (the
/// XInclude formats among them) and the reads of the database there
/// (`TblastxDatabase::read_at_formatter`). None reads the queries: the command line reads them
/// after the prologs (`search_after_formatter`), as NCBI does; `search`'s callers read theirs
/// before.
fn make_formatter(
    args: &TblastxArgs,
    source: &SubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<Formatter> {
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-137
    // The batch size of the running application is read before the formatter is made and before
    // the queries, which NCBI reads one batch at a time after the outfmt 0 prolog (`run_in_pool`):
    // tblastx's and blastx's (running this strategy) `BATCH_SIZE` or 10002. BLASTN's application,
    // running a TBLASTX strategy, reads its sizes after the prolog, before the queries (`None`:
    // `search_after_formatter`, `blastn_app_batch_sizes`). The library's batch is one batch
    // (`one_query_batch`), sized by the library as the application's loop sizes it.
    let batch_size = if args.one_query_batch {
        Some(i32::MAX as u32)
    } else {
        args.app()
            .fixed_query_batch_size()
            .map(crate::blastinput::app::query_batch_size)
            .transpose()?
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-136
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-789
    // The formatter, made after the query batch size and before the outfmt 0 prolog, sets
    // up the subjects (as BLASTN's `make_formatter`): a subject without letters (a record without
    // residues, or an interval that starts just past its record's end) gets its warning,
    // stays in the database statistics with no letters, and is never searched
    // (`process_subject` skips subjects shorter than a word).
    // A database has no such warnings (its sequences are not set up by the formatter).
    match source {
        SubjectSource::Fasta {
            records,
            x_stores: Some(stores),
            ..
        } => crate::blastinput::input_files::write_empty_subject_warnings_by_length(
            records,
            |index| stores[index].len(),
            args.app().ncbi_name(),
            outputs.diagnostics,
        )?,
        SubjectSource::Fasta { records, .. } => {
            crate::blastinput::input_files::write_empty_subject_warnings(
                records,
                args.app().ncbi_name(),
                outputs.diagnostics,
            )?
        }
        SubjectSource::Database(_) => {}
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:170-173
    // The XInclude formats written to standard output fail after the formatter is made
    // (`check_report_formats`: `xinclude_check`), as the other format checks of each
    // requested format.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153 (cited at
    // `algorithm::common::database::open_names_at_formatter`)
    // The formatter resolves the database masking (`-db_soft_mask`, `-db_hard_mask`; series NP,
    // M4b PR 2) and opens each name of the database again (line D35-E1 step 3b) before its other
    // work: its warning (one message of the archive), its lines, its database errors; the archive
    // and the search strategy write the result's program options. Then LOSAT's refusal of the
    // `-db` list's sums that the report formats 0 to 4 print, which NCBI computes at that opening
    // (`GetBlastDbInfo`; before step 3b, at the open, an empty query ended at it in place of
    // `Query is Empty!`): formats that have all failed alone at it end the call here, before the
    // search, as each one's run alone ended with its refusal (`ReportOutputs::end_if_all_failed`;
    // line RG item X7-2h PR 1, docs check FC2H-7 3).
    let db_mask = match source {
        SubjectSource::Database(database) => {
            let option = args.db_mask.option();
            let mask = database.open_at_formatter(
                option.as_ref(),
                args.app().ncbi_name(),
                args.archive.as_ref(),
                args.strategy.as_ref(),
                &mut *outputs.diagnostics,
            )?;
            crate::algorithm::common::database::check_formats_report_sums(
                || database.pairwise_database(),
                outputs
                    .formats
                    .iter_mut()
                    .map(|format| (format.outfmt, &mut format.refusal)),
                args.app().name(),
            )?;
            outputs.end_if_all_failed()?;
            mask
        }
        _ => None,
    };
    check_report_formats(outputs, args.out.as_deref(), args.app())?;
    // Where NCBI makes the formatter, LOSAT reads the first headers of the database
    // (`TblastxDatabase::read_at_formatter`): a search that ended before reads none (line D35-E1).
    if let SubjectSource::Database(database) = source {
        database.read_at_formatter()?;
    }
    Ok(Formatter {
        batch_size,
        db_mask,
    })
}

/// The queries of a search (`search_after_formatter`).
enum QueryInputs<'q> {
    /// The command line's query input (`search_cli`), read after the prologs (boxed: the reader
    /// is far larger than the records' variant).
    Source(Box<FastaInputSource<crate::blastinput::input_files::InputFile>>),
    /// The records of `search`'s callers, read before, and how their reading ended.
    Records(&'q [FastaRecord], QueryReading),
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173-178
/// The search after its formatter (`formatter`, `make_formatter`), of the queries `queries`:
/// LOSAT's limits and environment, the subjects as the run searches and shows them, the prologs
/// (`write_pairwise_prologs`, where NCBI writes them: before its first `GetNextSeqBatch`), the
/// loop's batch sizes, the reading of the command line's queries (a run that ends at the prologs
/// or at the batch sizes reads none of them, as NCBI's), then the query batches.
fn search_after_formatter(
    args: TblastxArgs,
    formatter: Formatter,
    mut queries: QueryInputs<'_>,
    query_range: Option<SequenceRange>,
    source: SubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let Formatter {
        batch_size,
        db_mask,
    } = formatter;
    // LOSAT's refusals of the masked search (`-db_hard_mask`) come where NCBI starts the search,
    // after its checks.
    if let (SubjectSource::Database(database), Some(mask)) = (&source, db_mask.as_ref()) {
        database.check_mask_limits(mask, args.word_size(), args.window())?;
    }
    crate::blastinput::app::check_search_environment(
        args.app().name(),
        !matches!(source, SubjectSource::Database(_)),
    )?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1426
    // `-db`: the database checked once before the first batch (`TblastxDatabase::x_stream`), as a
    // copy of its sequences would be read, and its sequences read where each batch searches them
    // (`Subjects::Stream`); NCBI reads them first in the preliminary search of the first batch
    // with a valid context (a batch without one is not searched, `CheckInternalData`). A
    // database without sequences (BLASTN's `Database memory map file error`) or a sequence file
    // that cannot be read fails that batch, after the reports of the batches before
    // (`run_in_pool`), and LOSAT's refusal of a damaged file stops the run there; a run without
    // such a batch never searches the file. A read that fails during a batch's search (a database
    // changed after the check) fails that batch in the same way (`XReadFailure`).
    let whole_subjects = Placements::default();
    let (stream, stores_error) = match &source {
        SubjectSource::Database(database) => {
            let opened = if database.first_oid_read_fails() {
                Err(
                    crate::algorithm::common::database::PreliminaryReadError::from_static(
                        "Database memory map file error",
                    )
                    .into(),
                )
            } else {
                database.x_stream(args.num_threads, db_mask.as_ref())
            };
            match opened {
                Ok(stream) => (Some(stream), None),
                Err(error) => (None, Some(error)),
            }
        }
        SubjectSource::Fasta { .. } => (None, None),
    };
    // EXPERIMENT (LOSAT_X_TBXSTORE): the reports read the stores by record.
    let x_ordinals: Vec<u32> = match &source {
        SubjectSource::Fasta {
            x_stores: Some(stores),
            ..
        } => (0..stores.len() as u32).collect(),
        _ => Vec::new(),
    };
    let (run_subjects, subject_placements) = match source {
        SubjectSource::Fasta {
            records,
            placements,
            x_stores: Some(stores),
        } => (
            RunSubjects {
                subjects: Subjects::Stored(stores),
                numbers: SubjectSetNumbers {
                    total: stores.iter().map(|store| store.len() as i64).sum(),
                    count: records.len() as i64,
                    link_total: stores.iter().map(|store| store.len() as i64).sum(),
                    average: None,
                    dbsize: args.dbsize,
                    searchsp: args.searchsp,
                    statistics: None,
                    program: args.app().name(),
                },
                shown: ShownSubjects::Fasta {
                    records,
                    x_stored: Some((stores, &x_ordinals)),
                },
            },
            placements,
        ),
        SubjectSource::Fasta {
            records,
            placements,
            x_stores: None,
        } => (
            RunSubjects {
                subjects: Subjects::Fasta(records),
                numbers: SubjectSetNumbers::of_records(records, args.dbsize, args.app().name())
                    .with_searchsp(args.searchsp),
                shown: ShownSubjects::Fasta {
                    records,
                    x_stored: None,
                },
            },
            placements,
        ),
        SubjectSource::Database(database) => (
            RunSubjects {
                subjects: match &stream {
                    Some(stream) => Subjects::Stream(stream),
                    None => Subjects::Unreadable,
                },
                numbers: database.numbers(args.dbsize).with_searchsp(args.searchsp),
                shown: ShownSubjects::Database {
                    database,
                    pairwise: database.pairwise_database_masked(db_mask.as_ref()),
                    stream: stream.as_ref(),
                },
            },
            &whole_subjects,
        ),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
    // What the run writes before its query batches ends here.
    if let Some(observer) = outputs.observer.as_deref_mut() {
        observer.queries_begin();
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173
    crate::report::query_warnings::unsaved(args.archive.as_ref(), || {
        write_pairwise_prologs(outputs, &args, &run_subjects.shown)
    })?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-275
    // The loop's batch sizes: the running application's fixed size, or BLASTN's application's,
    // read here, after the prolog and before any query is read, where a value of its environment
    // that NCBI cannot take stops the run (`blastn_app_batch_sizes`).
    let sizes = match batch_size {
        Some(size) => LoopBatchSizes::Fixed(size),
        None => match blastn_app_batch_sizes(db_total_length(&run_subjects.shown)) {
            Ok(sizes) => sizes,
            Err(error) => {
                write_document_starts(outputs)?;
                return Err(error);
            }
        },
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-178
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:135-143
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
    // A batch size of 0 (`BATCH_SIZE=0` of TBLASTX's or BLASTX's application; BLASTN's mixer
    // never starts at 0 here: its maximum is 0 only at a `CHUNK_SIZE` of 1000, which is not a
    // multiple of 3) reads no record: NCBI's loop asks the reader whether it is at its end
    // (`End()`, a peek), and the first batch, read up to a size of 0, has no query, whose query
    // factory fails before the batch's set-up (the matrix errors, `batch_matrix_error`). A reader with
    // input fails that batch after the prologs without a query read; a reader at its end reads no
    // batch (`run_in_pool`: the report of no query).
    if sizes.current() == 0 {
        let at_end = match &mut queries {
            QueryInputs::Source(query_source) => query_source.end(),
            QueryInputs::Records(records, reading) => {
                records.is_empty() && matches!(reading, QueryReading::End)
            }
        };
        if !at_end {
            write_document_starts(outputs)?;
            return Err(crate::blastinput::app::engine_error(
                "Empty CBlastQueryVector",
            ));
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-178
    // The command line's records are read here, after the prologs and the batch sizes, and their
    // messages are written batch by batch (`run_in_pool`). What ends the reading (the end of the
    // input, an `eEOF`, a reader error or LOSAT's rejection of a Seq-id line) comes in the batch
    // that NCBI reads it in, after the reports of the batches before (`run_in_pool`).
    let read_records;
    let (query_records, reading) = match queries {
        QueryInputs::Source(mut query_source) => {
            // Diagnostic (LOSAT_TIMING): the query FASTA for the common line (utils/xtiming.rs).
            // No NCBI counterpart.
            let t_read_fasta = crate::utils::xtiming::clock();
            let QueryRecords { records, end } = read_queries(&mut *query_source);
            crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
            drop(query_source);
            read_records = records;
            let reading = match end {
                QueryEnd::Input => QueryReading::End,
                QueryEnd::EofError => QueryReading::BlankLines,
                QueryEnd::Error { error, warnings } => QueryReading::Error { error, warnings },
            };
            (&read_records[..], reading)
        }
        QueryInputs::Records(records, reading) => (records, reading),
    };
    // The query range applies to every query record as NCBI's batch reader reads it
    // (`seq_range::cut_queries`): a record is searched cut, and one whose interval starts
    // just past its end is a query without data (`run_in_pool`).
    let input_records = query_records;
    let (query_records, query_input) = match query_range.as_ref() {
        Some(range) => {
            let ranged = cut_queries(query_records, range);
            (std::borrow::Cow::Owned(ranged.records), ranged.input)
        }
        None => (
            std::borrow::Cow::Borrowed(query_records),
            QueryInput::whole(query_records),
        ),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
    crate::utils::threading::with_search_pool(args.num_threads, "tblastx", |pool| {
        let _letters = crate::algorithm::tblastx::translation::XWindowLettersOfRun;
        run_in_pool(
            args,
            &QueryRuns {
                input_records,
                records: &query_records,
                input: &query_input,
                subject_placements,
                query_range,
            },
            reading,
            &run_subjects,
            stores_error,
            outputs,
            pool,
            sizes,
        )
    })
}

/// What every report of a run needs besides its HSPs.
pub(crate) struct TblastxReportRun<'a> {
    /// The `-subject` records with hits in the batches before these, these added by their
    /// reports (`db_subject::refuse_weak_batches`).
    pub record_hits: &'a std::cell::RefCell<crate::report::db_subject::RecordHits>,
    /// The archive's listing of the `-subject` records (`db_subject::archive_listed`), made once
    /// by the run before its search (`BatchReports::listing`).
    pub listing: &'a crate::report::db_subject::ArchiveListing,
    /// The queries whose Bioseqs the archive writes in the places of the `-subject` records that
    /// NCBI's scope finds as them (`BatchReports::archived`, line RG-XT item X7-6c).
    pub found: crate::report::archive::requests::FoundQueries<'a>,
    pub args: &'a TblastxArgs,
    /// The queries reported (those of the batches searched so far) and the subjects.
    pub queries: &'a [FastaRecord],
    pub subjects: &'a [FastaRecord],
    /// The subjects' letters that the displayed rows read (`-db`: the stored codes of the
    /// reported sequences; `-subject` with LOSAT_X_TBXSTORE: the stores of the records; their
    /// records hold none).
    pub subject_letters: report::SubjectLetters<'a>,
    /// `-db`: the database and its reported sequences (`subjects` are their records, by rank).
    pub database: Option<ReportDatabase<'a>>,
    /// The tabular query IDs (`FastaRecord::shown_id`), by query.
    pub query_ids: &'a [Arc<[u8]>],
    /// The per-query statistics and whether the query's batch was searched.
    pub query_stats: &'a [TblastxQueryStats],
    pub searched: &'a [bool],
    /// A list kept no sequence of the database: the messages of the queries of the searched
    /// batches have `EMPTY_DATABASE_MESSAGE` (`SeqDb::filtered_empty`).
    pub filtered_empty: bool,
    /// The posts written before each query's report (`QueryWarnings`): the reader's messages of
    /// the query's batch and NCBI's posts of the bytes replaced in its search strategy request
    /// (before its first query), and the query's own warnings.
    pub warnings: &'a [Posts],
    /// The texts of the subjects that each query's report reads one by one (its batch's
    /// prefetch off), by query, which the first format's writer places where it reads them
    /// (`QueryWarnings::subject_read`).
    pub query_reads: &'a [crate::report::query_warnings::QueryReads],
    /// The queries' input and ranges.
    pub ranges: &'a QueryRuns<'a>,
    /// The pairs of `queries` and `-subject`'s records whose Seq-aligns `-subject_loc`'s remap
    /// keeps at the searched coordinates (`serial::seqalign::subject_remap_kept_pairs`, line WUX
    /// item D-59-3), which the reports' subject coordinates read (`Placements::remap_offset`);
    /// empty for `-db`.
    pub subject_kept: crate::blastinput::seq_range::KeptSearched,
    /// Whether the reports end with the epilog (not when the search stops at a batch).
    pub epilog: bool,
    /// The queries whose reports earlier calls wrote, which outfmt 7's epilog counts too
    /// (NCBI's `m_QueriesFormatted`): the batches that the loop wrote when it took them
    /// (`report_stream`); 0 otherwise.
    pub queries_before: usize,
    /// The subject set's numbers (the BLAST XML computes a query's length adjustment again
    /// from them).
    pub numbers: &'a SubjectSetNumbers,
    /// `-db`, XML2 and JSON: the taxid of each reported sequence by rank and what the taxonomy
    /// database says about it (empty for the other formats).
    pub xml_taxa: &'a super::super::database::XmlTaxa,
    /// `-db`, a custom tabular report that shows a taxonomy field: the taxonomy of each reported
    /// sequence by rank (`TblastxDatabase::tabular_taxonomy`; empty otherwise).
    pub tabular_taxonomy: &'a [crate::report::tabular::TabularTaxonomy],
    /// `-db`: the names of the taxonomy database that the rows of the run's custom report (the
    /// command line's one `-outfmt`) look up (`TblastxDatabase::tabular_names`); `None`: every
    /// lookup fails (no name field, no `taxdb.bti`, `-subject`).
    pub tabular_names: Option<&'a crate::report::tabular::TabularNames>,
    /// `-db`, a custom tabular report whose fields read the definition line: NCBI's posts of each
    /// read of a reported sequence's by a row, by rank (`TblastxDatabase::title_decodes`,
    /// `QueryWarnings::title_read`).
    pub title_decodes: &'a crate::report::query_warnings::TitleDecodes,
    /// The queries of each batch searched, in order (the documents of the BLAST archive).
    pub archive_spans: &'a [std::ops::Range<usize>],
    /// EXPERIMENT (LOSAT_X_TBXRPTPAR): the pool the report stage runs on (tblastx/x_rpt_par.rs),
    /// `None` for the serial stage.
    pub x_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
    /// EXPERIMENT (LOSAT_X_PAIRWISEPAR): the pool that formats the outfmt 0 text
    /// (`report::x_pairwise_par`), `None` for the serial writer.
    pub x_pairwise_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
    /// Under `-parse_deflines`, the run's scopes of the reported queries: how NCBI's XML family
    /// formats show each query's result (`query_batch::QueryScopesFrom::xml_show`).
    pub query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'a>>,
    /// The length of each reported query's Bioseq (`query_bioseq_length`, `bioseq_lengths`):
    /// empty when no query has a `-query_loc` range and none repeats an earlier record's ids.
    pub query_lengths: &'a [usize],
    /// The query Bioseqs that NCBI's scope finds for the reported sequences
    /// (`report::query_bioseq`), by the report's query and the ordinal id of a `-db` search's
    /// sequence (`ReportDatabase`), or the subject index of a `-subject` record (line RG-XT item
    /// X7-6).
    pub seen: crate::report::query_bioseq::FoundFrom<'a>,
}

impl TblastxReportRun<'_> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:742-744
    /// The `Length=` of the reported query `q_idx` (`searched`: its searched letters) under its
    /// `Query=` line (outfmt 0 to 4, 18: the length of the Bioseq that NCBI's scope finds for its
    /// id): its record's, also with `-query_loc`, or for a query read past its earlier record that
    /// earlier record's (`query_batch::RepeatQuery::first_length`).
    pub(crate) fn query_bioseq_length(&self, q_idx: usize, searched: usize) -> usize {
        self.query_lengths.get(q_idx).copied().unwrap_or(searched)
    }
}

/// `TblastxReportRun::query_lengths` of the reported `queries` (`placements`: their ranges,
/// `scopes`: their scopes, `None` without `-parse_deflines`): each query's record length
/// (`Placements::length`), then for a query whose ids repeat an earlier record's that record's
/// (`query_batch::call_repeats`); empty when no query has a range and none repeats, each query
/// then showing its searched length, so that no query tests its scope.
fn bioseq_lengths(
    queries: &[FastaRecord],
    placements: &Placements,
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
) -> Vec<usize> {
    let mut repeats =
        crate::blastinput::query_batch::call_repeats(scopes, queries.len()).peekable();
    if !placements.ranged() && repeats.peek().is_none() {
        return Vec::new();
    }
    let mut lengths: Vec<usize> = queries
        .iter()
        .enumerate()
        .map(|(q_idx, query)| placements.length(q_idx, query.seq().len()))
        .collect();
    for (q_idx, repeat) in repeats {
        lengths[q_idx] = repeat.first_length;
    }
    lengths
}

/// The database of a `-db` search as its reports show it.
#[derive(Clone, Copy)]
pub(crate) struct ReportDatabase<'a> {
    /// The `-db` value (outfmt 7's `# Database:` line).
    pub name: &'a [u8],
    /// The `Database:` lines of outfmt 0.
    pub pairwise: &'a crate::report::pairwise::PairwiseDatabase,
    /// The reported sequences by rank (their tabular ids).
    pub reported: &'a super::super::database::ReportedSubjects,
    /// The OID of each ordinal id, which names a sequence without parsed Seq-ids.
    pub oids: crate::seqdb::OidMap<'a>,
}

impl<'a> ReportDatabase<'a> {
    /// The finds `seen` of the reported sequences (`reported`'s ordinal ids and records, by rank):
    /// the one owner of what the reports write for a sequence that the scope finds or describes
    /// as a query (`report::pairwise::ReportedFinds`, line RG item X7-3); `seen` is the run's
    /// (`TblastxReportRun::seen`).
    pub(crate) fn reported_finds(
        &self,
        seen: crate::report::query_bioseq::FoundFrom<'a>,
    ) -> crate::report::pairwise::ReportedFinds<'a> {
        crate::report::pairwise::ReportedFinds::new(
            seen,
            Some(&self.reported.ordinals),
            &self.reported.parsed,
        )
    }
}

/// The finds of the reported sequences of `run`'s `-db` search (line RG item X7-2b), or of its
/// `-subject` records (line RG-XT item X7-6).
fn reported_finds<'a>(run: &TblastxReportRun<'a>) -> crate::report::pairwise::ReportedFinds<'a> {
    match run.database {
        Some(database) => database.reported_finds(run.seen),
        None => crate::report::pairwise::ReportedFinds::new(run.seen, None, &[]),
    }
}

/// The query Bioseqs that NCBI's scope finds for the reported sequences of `run`
/// (`reported_finds`, `report::FoundIds`).
fn found_ids<'a>(run: &TblastxReportRun<'a>) -> report::FoundIds<'a> {
    report::FoundIds::of(reported_finds(run))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The records that the pairwise report (outfmt 0) writes in the places of the reported database
/// sequences of `hits` (`report::pairwise::FoundRecords`, line RG item X7-3), by (the call's
/// query, rank), ascending: those of the one owner, `report::pairwise::ReportedFinds::records`,
/// of the pairs of `hits` (a nucleotide query's; the found query's rows and `Length=`,
/// `report::PairwiseRows::hit`). Empty for a subject set (whose finds the pairwise formats refuse,
/// `report::query_bioseq::FoundWriters::pairwise_reads_subject_finds`) and where the scope finds
/// and describes none, which costs one test.
fn found_records(
    run: &TblastxReportRun<'_>,
    hits: &[TblastxHsp],
    show_gis: bool,
) -> Vec<crate::report::pairwise::FoundRecord> {
    run.database.map_or_else(Vec::new, |database| {
        database.reported_finds(run.seen).records(
            hits.iter().map(|hsp| (hsp.hit.q_idx, hsp.hit.s_idx)),
            show_gis,
        )
    })
}

/// The `# Database:` text of the tabular reports of a local `-subject` search: `(Input: )` stays
/// for the subjects of an imported strategy, which name no input (an empty label).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-799
fn tblastx_database_name(args: &TblastxArgs) -> Vec<u8> {
    let mut out = b"User specified sequence set (Input: ".to_vec();
    match &args.subject {
        Some(path) => {
            out.extend_from_slice(&crate::utils::os_bytes::os_str_bytes(path.as_os_str()))
        }
        None => out.extend_from_slice(args.subject_label().to_string().as_bytes()),
    }
    out.push(b')');
    out
}

/// The `Database:` text of the pairwise reports of a local `-subject` search: the subjects of an
/// imported strategy name no input (`report::pairwise::scan_mode_definition_bytes`).
fn tblastx_pairwise_database_name(args: &TblastxArgs) -> Vec<u8> {
    match &args.subject {
        Some(path) => crate::report::pairwise::subject_set_definition(path),
        None => crate::report::pairwise::scan_mode_definition_bytes(
            args.subject_label().to_string().as_bytes(),
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-140
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:338-345
/// The database's total length that BLASTN's application gives its batch sizes
/// (`GetDbTotalLength`, the sum of the formatter's `m_DbInfo`): a database's `Int8` total; the
/// subjects of `-subject` (the formatter's scan mode) through the `int` of their total.
fn db_total_length(subjects: &ShownSubjects<'_>) -> i64 {
    match subjects {
        ShownSubjects::Fasta { records, x_stored } => {
            let total: i64 = match x_stored {
                Some((stores, _)) => stores.iter().map(|store| store.len() as i64).sum(),
                None => records.iter().map(|record| record.seq().len() as i64).sum(),
            };
            i64::from(total as i32)
        }
        ShownSubjects::Database { pairwise, .. } => pairwise.total_letters,
    }
}

/// The query batch sizes of a search of TBLASTX's options for a caller that hands over one batch
/// at a time (`api::run_batches`, `TblastxArgs::one_query_batch`), as the running application's
/// loop takes them (`make_formatter`, `run_in_pool`): its fixed size, or BLASTN's application's
/// (`blastn_app_batch_sizes`) over the database's total (a database's `Int8`; the subject
/// records `subjects` through the `int` of the formatter's scan mode, `db_total_length`).
pub(crate) fn library_batch_sizes(
    args: &TblastxArgs,
    subjects: &[FastaRecord],
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<LoopBatchSizes> {
    library_batch_sizes_opened(args, subjects, settings).map(|(sizes, _)| sizes)
}

/// `library_batch_sizes` and the opening of the database whose total BLASTN's application read
/// for them (`common::database::open_for_total`, the reports' total, `names_total_length`, with
/// the names' masks where the search has a database mask; `None` for fixed sizes and for the
/// subject records, which open none), which the search takes (`open_search_database`): a call
/// opens its database once, as BLASTN's (`blastn::blast_engine::QueryBatchSizes::
/// of_opened_database`).
fn library_batch_sizes_opened(
    args: &TblastxArgs,
    subjects: &[FastaRecord],
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<(
    LoopBatchSizes,
    Option<crate::algorithm::common::database::OpenedDatabase>,
)> {
    if let Some(size) = args.app().fixed_query_batch_size() {
        return Ok((
            LoopBatchSizes::Fixed(crate::blastinput::app::query_batch_size(size)?),
            None,
        ));
    }
    let (total_length, opened) = match args.database_name() {
        Some(name) => {
            let (total_length, opened) = crate::algorithm::common::database::open_for_total(
                &name,
                crate::seqdb::SeqType::Nucleotide,
                settings,
                args.db_mask.option().is_some(),
            );
            (total_length, Some(opened))
        }
        None => (
            i64::from(crate::blastinput::seq_range::subject_letters(
                args.subject_loc.as_deref(),
                subjects,
            )? as i32),
            None,
        ),
    };
    Ok((blastn_app_batch_sizes(total_length)?, opened))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-273
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:54-104
/// The batch sizes of BLASTN's application running a TBLASTX strategy (`LoopBatchSizes::
/// of_blastn_app`), read after the prolog and before the loop: the mixer's maximum is the chunk
/// size of the options' program less 1000 (`SplitQuery_GetChunkSize` of TBLASTX: `CHUNK_SIZE`,
/// else 10002, so 9002), where a `CHUNK_SIZE` that `NStr::StringToInt` cannot convert is its
/// `CStringException` and one that is not divisible by 3 NCBI's engine error (a translated query),
/// then `BATCH_SIZE` (`get_query_batch_size`), whose size, when it is set and not 0, is fixed.
/// `total_length` is the database's (`db_total_length`).
pub(crate) fn blastn_app_batch_sizes(total_length: i64) -> Result<LoopBatchSizes> {
    let chunk_size = match crate::blastinput::app::read_query_split_variable("CHUNK_SIZE")? {
        Some(chunk_size) => {
            if !(i64::from(chunk_size) as u64).is_multiple_of(3) {
                return Err(crate::blastinput::app::engine_error(
                    "Split query chunk size must be divisible by 3",
                ));
            }
            chunk_size
        }
        None => 10002,
    };
    let fixed_batch_size = crate::blastinput::query_batch::get_query_batch_size(
        std::env::var_os("BATCH_SIZE").as_deref(),
    )
    .map_err(|e| crate::cli::NativeError::exception(&e))?;
    // `SplitQuery_GetChunkSize` is a `size_t` (a negative value converted) less 1000, given to the
    // mixer's `Int4`.
    let max_batch_size = (i64::from(chunk_size) as u64).wrapping_sub(1000) as u32 as i32;
    Ok(LoopBatchSizes::of_blastn_app(
        fixed_batch_size,
        max_batch_size,
        total_length,
    ))
}

/// Writes the start of every XML2 and JSON document (outfmt 13 to 16; `blast_xml2::framing::
/// prolog_bytes`), which a run that ends before its first batch's reports writes after the prologs
/// (`write_pairwise_prologs`) and before its error: one whose batch sizes BLASTN's application
/// cannot take or whose first batch has no query (`search_after_formatter`), or one whose first
/// batch fails (`BatchReports::write_before_failed_batch`). A format that failed alone before has
/// none, as its run alone ended there.
fn write_document_starts(outputs: &mut ReportOutputs<'_>) -> Result<()> {
    for format in outputs.formats.iter_mut() {
        if format.refusal.refused() {
            continue;
        }
        if let report::TblastxOutputFormat::Xml2(kind) = report::output_format(format.outfmt) {
            let mut writer = format.sink.open()?;
            writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
            writer.flush()?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173-178
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
/// Writes and flushes the outfmt 0 prolog of every outfmt 0 sink and outfmt 20's line of the field
/// names with its formatter's warning (`tabular::write_tabular_prolog`) before the search (a
/// library `File` sink is kept for the run, `api::local_blast::KeptFile`), before NCBI reads the
/// first query batch (a failed write stops the run there). A format that failed alone before (the
/// `-db` list's sums) has none, as its run alone ended there.
fn write_pairwise_prologs(
    outputs: &mut ReportOutputs<'_>,
    args: &TblastxArgs,
    subjects: &ShownSubjects<'_>,
) -> Result<()> {
    let (first, later_search) = (outputs.lead(), outputs.later_search());
    for (index, format) in outputs.formats.iter_mut().enumerate() {
        if format.refusal.refused() {
            continue;
        }
        if let report::TblastxOutputFormat::CustomTabular(spec) =
            report::output_format(format.outfmt)
        {
            super::super::tabular::write_tabular_prolog(
                spec,
                args.tabular_taxdb.unwrap_or(false),
                args.app().ncbi_name(),
                &mut format.sink,
                &mut crate::api::local_blast::run_part_stderr(
                    (&mut outputs.later_warnings, index, later_search),
                    Some(index) == first,
                    &mut *outputs.diagnostics,
                ),
            )?;
        } else if report::output_format(format.outfmt).is_pairwise() {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            match subjects {
                ShownSubjects::Fasta { records, x_stored } => {
                    crate::report::pairwise::write_tblastx_pairwise_prolog(
                        &mut writer,
                        crate::wording::REPORT_VERSION,
                        &tblastx_pairwise_database_name(args),
                        records.len() as i64,
                        // NCBI's `Int8` sum (c++/src/algo/blast/api/seqsrc_multiseq.cpp:175-181: `m_iTotalLength` grows by
                        // the `length` of each element, cast to `Int8`).
                        match x_stored {
                            Some((stores, _)) => {
                                stores.iter().map(|store| store.len() as i64).sum()
                            }
                            None => records.iter().map(|r| r.seq().len() as i64).sum(),
                        },
                        None,
                        args.html_links.as_deref().map(|links| {
                            let posts = crate::report::query_warnings::html_posts_sink(
                                outputs.html_posts.as_deref_mut(),
                                &mut *outputs.diagnostics,
                            );
                            (links, posts as &mut dyn std::io::Write)
                        }),
                    )?
                }
                ShownSubjects::Database { pairwise, .. } => {
                    crate::report::pairwise::write_tblastx_pairwise_prolog(
                        &mut writer,
                        crate::wording::REPORT_VERSION,
                        b"",
                        0,
                        0,
                        Some(pairwise),
                        args.html_links.as_deref().map(|links| {
                            let posts = crate::report::query_warnings::html_posts_sink(
                                outputs.html_posts.as_deref_mut(),
                                &mut *outputs.diagnostics,
                            );
                            (links, posts as &mut dyn std::io::Write)
                        }),
                    )?
                }
            }
            std::io::Write::flush(&mut writer)?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:203-209
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1574-1577
/// Writes the final hits (already filtered by e-value) to every requested format, and
/// gives the caller the same final list (`ReportOutputs::hits`).
/// The subjects of a call's Seq-aligns (the archive's).
fn seqalign_subjects<'a>(
    run: &'a TblastxReportRun<'_>,
) -> crate::algorithm::tblastx::seqalign::SeqalignSubjects<'a> {
    match &run.database {
        Some(database) => crate::algorithm::tblastx::seqalign::SeqalignSubjects::Database {
            ordinals: &database.reported.ordinals,
            oids: database.oids,
            title: &database.pairwise.definition,
            parsed: &database.reported.parsed,
        },
        None => crate::algorithm::tblastx::seqalign::SeqalignSubjects::Records {
            records: run.subjects,
            placements: run.ranges.subject_placements,
            kept: &run.subject_kept,
        },
    }
}

/// What the archive reads of a call's report data.
fn archive_data<'a>(
    run: &'a TblastxReportRun<'_>,
    hits: &'a [TblastxHsp],
    engine_counts: &'a [(u32, u32)],
    subjects: &'a crate::algorithm::tblastx::seqalign::SeqalignSubjects<'a>,
) -> crate::algorithm::tblastx::archive::ArchiveData<'a> {
    crate::algorithm::tblastx::archive::ArchiveData {
        queries: run.queries,
        query_stats: run.query_stats,
        searched: run.searched,
        subject_records: match &run.database {
            Some(_) => &[],
            None => run.subjects,
        },
        subject_listing: run.listing,
        found: run.found,
        hits,
        engine: engine_counts,
        subjects,
        subject_letters: run.subject_letters,
        query_placements: &run.ranges.input.placements,
        numbers: run.numbers,
        spans: run.archive_spans,
        lcase_masking: run.args.lcase_masking,
    }
}

fn write_tblastx_outputs(
    mut hits: Vec<TblastxHsp>,
    outputs: &mut ReportOutputs<'_>,
    run: &TblastxReportRun<'_>,
) -> Result<()> {
    let args = run.args;
    let query_code = GeneticCode::from_id(args.query_gencode);
    let db_code = GeneticCode::from_id(args.db_gencode);
    let output_formats: Vec<report::TblastxOutputFormat> = outputs
        .formats
        .iter()
        .map(|format| report::output_format(format.outfmt))
        .collect();
    // The records of a subject set whose ids `-parse_deflines` read, by subject index.
    let records_parsed = if args.parse_deflines && run.database.is_none() {
        crate::report::db_subject::parsed_records(
            run.subjects
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            args.show_gis,
        )
    } else {
        Vec::new()
    };
    // LOSAT's refusals of these records in outfmt 0 to 4, and those of the records that NCBI's
    // scope takes for one where it looks them up one by one (`db_subject::refuse_weak_batches`),
    // each such format's (`FormatRefusal`): of each query batch of these (`run.archive_spans`)
    // whose prefetch is off (`shared::BatchPrefetch`, of the batch's Seq-aligns; a record's
    // prefetch never fails, `ParsedSubject::of_record`), of the records with hits in that batch,
    // against those of the run's earlier batches (`TblastxReportRun::record_hits`, the earlier
    // calls'). The batches before were written (`BatchReports::queries_written`), as before the
    // stream's other refusals.
    if !records_parsed.is_empty() {
        let believed: Vec<_> = run
            .subjects
            .iter()
            .map(|record| record.believed())
            .collect();
        // The hits are in report order, queries in input order (`write_tblastx_outputs`'s
        // pairwise reports), so each batch's Seq-aligns and their reads in NCBI's order are those
        // of its queries' hits (`database::subject_hsps`, one for each subject of each query: the
        // search is ungapped).
        debug_assert!(hits.is_sorted_by_key(|hsp| hsp.hit.q_idx));
        let of_queries =
            |queries: std::ops::Range<usize>| super::super::database::query_hits(&hits, queries);
        let batches_of = |format| {
            crate::algorithm::common::database::BatchPrefetch::of(
                format,
                run.queries.len(),
                0,
                run.archive_spans,
                |span| super::super::database::seq_aligns_of(of_queries(span)),
                |_| false,
            )
        };
        let prefetch = batches_of(super::super::database::prefetch_format(&outputs.formats));
        // Each format's batches as its own command line's run prefetches them, a later format's
        // where it answers otherwise than the first (`common::database::FormatBatches`; review 3
        // of the s7dl merge, S1: an archive after outfmt 6).
        let format_batches = crate::algorithm::common::database::FormatBatches::of(
            &output_formats
                .iter()
                .map(|format| format.prefetch_format())
                .collect::<Vec<_>>(),
            prefetch.limit(),
            batches_of,
        );
        for (index, (format, output_format)) in
            outputs.formats.iter_mut().zip(&output_formats).enumerate()
        {
            if output_format.is_pairwise() {
                format
                    .refusal
                    .check(crate::report::db_subject::check_pairwise_records(
                        &records_parsed,
                        false,
                        args.app().name(),
                    ))?;
            }
            if let Some(lookups) = crate::report::db_subject::RecordLookups::of(
                format.report_format(),
                output_format.tabular_spec(),
                crate::blastinput::app::Program::Tblastx,
            ) {
                // A batch's reads in its reports' order (`SeqAlignReads::of_batch`): a pairwise
                // report that sorts its hits, in the sorted order of each query's hits (in report
                // order, by the model of the `-db` reports' loads,
                // `database::pairwise_read_order`), the others in the Seq-aligns' (one for each
                // subject of each query, `database::subject_hsps`).
                let reading = super::super::database::pairwise_reading(
                    std::slice::from_ref(&*format),
                    args.formatting.report_sort(),
                    args.report_counts,
                );
                format
                    .refusal
                    .check(crate::report::db_subject::refuse_weak_batches(
                        &believed,
                        lookups,
                        run.listing,
                        &mut run.record_hits.borrow_mut(),
                        format_batches
                            .format(index, &prefetch)
                            .report_batches()
                            .map(|(batch, one_by_one)| {
                                (
                                    one_by_one,
                                    crate::report::db_subject::SeqAlignReads::of_batch(
                                        reading,
                                        one_by_one,
                                        batch.clone(),
                                        super::super::database::subject_hsps(of_queries(batch))
                                            .map(|hsps| hsps[0].hit.s_idx as usize),
                                        |query, reading| {
                                            Ok(super::super::database::pairwise_read_order(
                                                of_queries(query..query + 1),
                                                |subject| {
                                                    records_parsed
                                                        .get(subject)
                                                        .and_then(Option::as_deref)
                                                },
                                                reading,
                                            ))
                                        },
                                    ),
                                )
                            }),
                        args.app().name(),
                    ))?;
            }
        }
        run.record_hits
            .borrow_mut()
            .add(hits.iter().map(|hsp| hsp.hit.s_idx as usize));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1220
    // The Seq-aligns (outfmt 8, 12) show the engine's identities and positives
    // (`report::engine_counts`), read before the display counts replace the identities.
    // The positives of the reports are the search matrix's (a name without a table stops the
    // search before any report has a hit, `run_batch_loop`); BLOSUM62's counts keep their
    // constant matrix (`Blosum62Score`).
    let matrix = match run.args.scoring_matrix() {
        TblastxMatrix::Table(matrix) => matrix,
        TblastxMatrix::Unknown | TblastxMatrix::Aborts => ScoringMatrix::Blosum62,
    };
    let (engine_counts, seqalign_identities, pairwise, pairwise_masks) =
        if matrix == ScoringMatrix::Blosum62 {
            report_counts(
                Blosum62Score,
                &mut hits,
                outputs,
                run,
                &output_formats,
                &query_code,
                &db_code,
            )
        } else {
            report_counts(
                matrix,
                &mut hits,
                outputs,
                run,
                &output_formats,
                &query_code,
                &db_code,
            )
        };
    // The tabular rows print record coordinates (`report::shift_to_records`); the outfmt 0
    // rows above were read from the searched letters first.
    report::shift_to_records(
        &mut hits,
        &run.ranges.input.placements,
        (run.ranges.subject_placements, &run.subject_kept),
    );
    let pairwise = pairwise.map(std::sync::Arc::new);
    if let (Some(hits_sink), Some(pairwise)) = (outputs.hits.as_mut(), pairwise.as_ref()) {
        hits_sink(std::sync::Arc::clone(pairwise));
        if let Some(observer) = outputs.observer.as_deref_mut() {
            if observer.wants_subject_scores() {
                observer.subject_scores(crate::report::subject_scores::SubjectScores::of_hits(
                    pairwise,
                    &crate::report::subject_scores::TableReport {
                        sort: args.formatting.report_sort(),
                        tblastx: true,
                        reads: crate::report::subject_scores::RowReads::All,
                        parsed: match &run.database {
                            Some(database) => &database.reported.parsed,
                            None => &records_parsed,
                        },
                    },
                    |q_idx| run.query_bioseq_length(q_idx, run.queries[q_idx].seq().len()),
                ));
            }
        }
    }
    // Built before any format is written, so that a report that cannot be made fails the
    // run without output (`tabular_subject_ids`).
    let subject_ids = if output_formats.iter().any(|format| format.is_tabular()) {
        match &run.database {
            Some(database) => database.reported.tabular_subject_ids(
                database.oids,
                output_formats
                    .iter()
                    .any(|format| format.tabular_reads_subject()),
                run.args.app().name(),
            )?,
            None => tabular_subject_ids(run.subjects),
        }
    } else {
        Vec::new()
    };
    // What the reports do at each subject (`report::db_subject::HitLoads`); a subject set's
    // subjects are all loaded.
    let every_loaded = crate::report::db_subject::HitLoads::default();
    let loads = run
        .database
        .as_ref()
        .map_or(&every_loaded, |database| &database.reported.loads);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
    //
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
    // The outfmt 0 descriptions and headings are made from the subjects' title bytes
    // (`report::defline::generate_defline`), by subject index, as BLASTN's.
    let subject_titles: Vec<Arc<[u8]>> = if output_formats.iter().any(|format| format.is_pairwise())
    {
        run.subjects
            .iter()
            .map(|subject| Arc::from(subject.title.as_slice()))
            .collect()
    } else {
        Vec::new()
    };
    // The pairwise formats (outfmt 0 to 4): their refusals before any format of the call is
    // written (`anchored::refuse_pairwise_reports`: the description lines', and the query-anchored
    // formats' of line RG T3c), each such format's (`FormatRefusal`,
    // `query_bioseq::refuse_pairwise_formats`, as BLASTN's and TBLASTN's); then the sequences of
    // the query-anchored sections, made once.
    let anchored_view = |format: &report::TblastxOutputFormat| match format {
        report::TblastxOutputFormat::Pairwise(view)
            if *view != crate::report::pairwise::PairwiseView::Pairwise =>
        {
            Some(*view)
        }
        _ => None,
    };
    // The records that the pairwise formats write in the places of the reported sequences that
    // NCBI's scope finds as queries (`found_records`, line RG item X7-3), made once where one is
    // written.
    let found_list = if output_formats.iter().any(|format| format.is_pairwise()) {
        found_records(run, &hits, args.show_gis)
    } else {
        Vec::new()
    };
    let found = crate::report::pairwise::FoundRecords::new(&found_list);
    crate::report::query_bioseq::refuse_pairwise_formats(
        &mut outputs.formats,
        output_formats.iter().map(|format| match format {
            report::TblastxOutputFormat::Pairwise(view) => Some(*view),
            _ => None,
        }),
        |view| {
            super::super::anchored::refuse_pairwise_reports(
                run,
                &hits,
                seqalign_identities.as_deref(),
                view.report_sort(args.formatting.report_sort()),
                args.report_counts.num_descriptions,
                &records_parsed,
                found,
            )
        },
    )?;
    let anchored = output_formats
        .iter()
        .any(|format| anchored_view(format).is_some())
        .then(|| super::super::anchored::AnchoredSequences {
            queries: run.queries,
            query_placements: &run.ranges.input.placements,
            subjects: run.subjects,
            subject_letters: run.subject_letters,
            names: seqalign_subjects(run),
            show_gis: args.show_gis,
            query_masks: run
                .query_stats
                .iter()
                .zip(run.queries)
                .enumerate()
                .map(|(q_idx, (stats, query))| {
                    report::query_frame_masks(
                        stats,
                        query.seq().len(),
                        run.ranges.input.placements.offset(q_idx),
                    )
                })
                .collect(),
            query_code: report::DisplayCode::new(&query_code),
            db_code: report::DisplayCode::new(&db_code),
            found: crate::report::pairwise::AnchoredFinds::new(
                run.queries.len(),
                found,
                run.database
                    .map(|database| database.reported_finds(run.seen))
                    .unwrap_or_default(),
                false,
            ),
        });
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    // Before the report's first byte, a query whose own Bioseq NCBI's scope finds for a reported
    // sequence that its section aligns (line RG item X7-3): its merge keeps that sequence's rows
    // on the query's (`fForceTranslation`) and NCBI BLAST+ aborts on some
    // (`pairwise::AnchoredFinds::refuse_aborts`, blast_formatter's too; one that throws is written
    // by the section, NCBI's prefix and then its exception), at each query-anchored format.
    // Asked only where the scope finds a reported sequence, so an ordinary run asks nothing.
    if let (Some(sequences), Some(database)) = (
        anchored
            .as_ref()
            .filter(|sequences| !sequences.found.is_empty()),
        run.database,
    ) {
        // The rows of the hits in report order as the report's section reads them, each with its
        // Seq-align's identities: the report's hits in the records, their frames there and the
        // subjects' lengths (`PairwiseRows::section_hit`), by which the section groups the HSPs.
        let shown = report::PairwiseRows::new(
            run.queries,
            run.subjects,
            run.subject_letters,
            found_ids(run),
            run.query_stats,
            &query_code,
            &db_code,
            &run.ranges.input.placements,
            run.query_lengths,
            (run.ranges.subject_placements, &run.subject_kept),
            || report::row_pairs(&hits, run.queries, &seqalign_subjects(run)),
        );
        let rows: Vec<crate::report::pairwise::PairwiseHit> = hits
            .iter()
            .enumerate()
            .map(|(index, hsp)| {
                shown.section_hit(
                    hsp,
                    seqalign_identities
                        .as_deref()
                        .map(|identities| identities[index]),
                )
            })
            .collect();
        for view in output_formats.iter().filter_map(anchored_view) {
            sequences.found.refuse_aborts(
                (
                    sequences,
                    args.formatting.line_length(),
                    args.html_links.is_some(),
                ),
                view,
                args.formatting.report_sort(),
                args.report_counts.num_alignments,
                |q_idx| crate::report::pairwise::SectionRows::Tblastx {
                    query_length: run.query_bioseq_length(q_idx, run.queries[q_idx].seq().len()),
                },
                (
                    &rows,
                    &subject_titles,
                    &database.reported.parsed,
                    Some(loads),
                ),
                |q_idx| run.queries[q_idx].seq_loc_believed(),
                run.args.app().name(),
            )?;
        }
    }
    let database: Vec<u8> = match &run.database {
        Some(database) => database.name.to_vec(),
        None => tblastx_database_name(args),
    };
    // The `Query=` and `# Query:` text of each query: its title bytes.
    let query_lines: Vec<std::borrow::Cow<'_, [u8]>> =
        run.queries.iter().map(|query| query.query_line()).collect();
    let query_titles: Vec<&[u8]> = query_lines.iter().map(|line| line.as_ref()).collect();
    let unsearched: Vec<bool> = run.searched.iter().map(|&searched| !searched).collect();
    // The warnings of each query are written before its report, once, with the first format
    // (`QueryWarnings`); the taxonomy database's messages of XML2 and JSON go to the format's
    // standard error (the diagnostics, or a later format's receiver, or nowhere where the caller
    // gives none) at every format.
    // A format whose batches prefetch by the other answer than the call's first format's (the
    // BLAST archive after outfmt 6) makes none of its reads, so it writes none of their texts,
    // neither the prefetch's (`lead_posts`) nor those of the reads one by one
    // (`QueryWarnings::with_reads_of_first`), also as the first written format, where those before
    // it failed alone.
    let by_other = crate::algorithm::common::database::FormatBatches::answers_by_other(
        (output_formats.iter()).map(|format| format.prefetch_format()),
    );
    let lead_posts = outputs.lead_posts(run.warnings, |format| by_other[format]);
    let mut warning_lines = Some(&*lead_posts);
    // What each format's reports write to standard error also goes to the caller's receiver of
    // the format (`ReportOutputs::later_warnings`, `local_blast::later_receivers`).
    let later_search = outputs.later_search();
    let observer = &mut outputs.observer;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
    // The statistics of each query for the observer, the values of the XML reports.
    if let Some(observer) = observer.as_deref_mut() {
        for (q_idx, stats) in run.query_stats.iter().enumerate() {
            observer.query_stats(
                run.queries_before + q_idx,
                super::super::blast_xml::query_stats(stats, run.numbers),
            );
        }
    }
    // Every structured format of the call is XML2 or JSON: none writes the report that a
    // `-subject` document holds back (`blast_xml::write_tblastx_xml`).
    let xml_only_xml2 = !output_formats.contains(&report::TblastxOutputFormat::Xml);
    // The formats mute the archive's handle in turn; their end, or an error that returns before
    // it, drops the posts held for the archive that it did not reach (`SearchFormats`).
    let search_formats = run
        .args
        .archive
        .as_ref()
        .map(crate::report::archive::ArchiveHandle::formats);
    for (format_index, (format, &output_format)) in
        outputs.formats.iter_mut().zip(&output_formats).enumerate()
    {
        // A format that failed alone writes nothing more; the next takes the warnings.
        if format.refusal.refused() {
            continue;
        }
        // The warnings that a format other than the archive writes are not the archive's
        // messages (a call with several formats, `run_local`), except the posts of its queries
        // that the first format writes and a run of the archive alone writes too, which the
        // archive saves where it reaches each query (`ArchiveHandle::at_query`).
        if let Some(handle) = &run.args.archive {
            handle.set_format(
                format_index,
                output_format == report::TblastxOutputFormat::Archive,
            );
        }
        let mut probe = observer
            .as_deref_mut()
            .map(|observer| FormatProbe::new(observer, format_index));
        // So do the warnings of the formatters of a tabular field list that shows a taxonomy
        // name (`x_CheckTaxDB`, `tabular`), and NCBI's posts of the bytes that the archive's
        // and the Seq-annots' streams replace (`write_tblastx_archives`,
        // `seqalign::write_query_to`).
        // NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
        let receivers = format.later_receivers(
            &mut outputs.later_warnings,
            format_index,
            later_search,
            warning_lines.is_some(),
        );
        // On while the first format writes the search's posts before a query's report, which
        // its receiver's copy leaves out (`LaterReceivers::stderr`).
        let shared_posts = std::cell::Cell::new(false);
        let received = receivers.received();
        let (mut stderr, later_lines, diagnostics) = receivers.stderr(
            &mut *outputs.diagnostics,
            (
                output_format == report::TblastxOutputFormat::Archive,
                by_other[format_index],
            ),
            &shared_posts,
            run.args.archive.as_ref(),
        );
        let mut warnings = (warning_lines.is_some()
            || received
            || !run.title_decodes.is_empty()
            || crate::report::query_warnings::report_posts(
                format.report_format(),
                args.html_links.is_some(),
            )
            || matches!(
                output_format,
                report::TblastxOutputFormat::CustomTabular(spec) if spec.looks_up_every_taxid()
            )
            // The posts of the Seq-aligns that SAM's formatter cannot convert (`tblastx::sam`).
            || matches!(output_format, report::TblastxOutputFormat::Sam(_)))
        .then(|| {
            let first = warning_lines.take();
            let warnings = crate::report::query_warnings::QueryWarnings::of_posts(
                first.unwrap_or(&[]),
                run.args.archive.as_ref(),
                &mut stderr,
            )
            .with_later_lines(run.warnings, later_lines)
            .with_shared_posts(&shared_posts)
            .for_report(format_index)
            .with_html_posts(
                outputs
                    .html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut dyn std::io::Write)
                    .or(diagnostics),
            )
            .with_title_decodes(Some(run.title_decodes));
            let of = (first.is_some(), by_other[format_index]);
            warnings.with_reads_of_first(run.query_reads, of)
        });
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68-93
        // The caller's receiver of the side files of outfmt 13 and 14, if it gives one.
        let side_sink = format.sink.side_files().cloned();
        // The format's report, whose error goes to its refusal (below).
        let written = (|| -> anyhow::Result<()> {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            match output_format {
                report::TblastxOutputFormat::Pairwise(view) => {
                    let queries: Vec<crate::report::pairwise::TblastxPairwiseQuery> = run
                        .queries
                        .iter()
                        .zip(run.query_stats)
                        .zip(&query_titles)
                        .enumerate()
                        .map(|(q_idx, ((query, stats), title))| {
                            crate::report::pairwise::TblastxPairwiseQuery {
                                query_name: title.to_vec(),
                                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:742-744
                                // The query record's length, also with `-query_loc`, or the
                                // earlier record's for a query read past it.
                                query_length: run.query_bioseq_length(q_idx, query.seq().len()),
                                ancillary: crate::report::pairwise::TblastxPairwiseQuery::of_search(
                                    stats.karlin,
                                    stats.eff_searchsp,
                                ),
                            }
                        })
                        .collect();
                    let (num_descriptions, num_alignments) = (
                        args.report_counts.num_descriptions,
                        args.report_counts.num_alignments,
                    );
                    let pairwise_report = crate::report::pairwise::TblastxPairwiseReport {
                        database_name: match &run.database {
                            Some(_) => database.clone(),
                            None => tblastx_pairwise_database_name(args),
                        },
                        // `-db`: the `Database:` lines are the database's (`database` below).
                        // NCBI's `Int8` counts (`PairwiseDatabase`); a FASTA set's records are
                        // held in memory.
                        database_num_sequences: match &run.database {
                            Some(database) => database.pairwise.num_sequences,
                            None => run.subjects.len() as i64,
                        },
                        database_total_letters: match &run.database {
                            Some(database) => database.pairwise.total_letters,
                            None => (0..run.subjects.len())
                                .map(|s_idx| run.subject_letters.length(s_idx) as i64)
                                .sum(),
                        },
                        matrix_name: Some(args.matrix_name().to_string()),
                        word_threshold: args.word_threshold(),
                        // The window as given, signed: an imported strategy can carry a
                        // negative one, which the footer prints (`Window for multiple hits: -1`).
                        window_size: args.window(),
                        num_descriptions,
                        num_alignments,
                        unsearched: unsearched.clone(),
                        // A search that stops at a query batch (`Empty CBlastQueryVector` with
                        // `-query_loc`) writes no epilog (tblastx_app.cpp:209, `PrintEpilog`).
                        epilog: run.epilog,
                        parsed_subjects: match &run.database {
                            Some(database) => database.reported.parsed.clone(),
                            None => records_parsed.clone(),
                        },
                        subject_sources: match &run.database {
                            Some(database) => database.reported.sources.clone(),
                            None => Vec::new(),
                        },
                        // Not a search's (`TblastxPairwiseReport::subject_oids`).
                        subject_oids: None,
                        sum_stats: args.sum_stats(),
                    };
                    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:166-168
                    let config = crate::report::pairwise::PairwiseConfig {
                        program: "tblastx".to_string(),
                        protein_matrix: matrix,
                        line_length: args.formatting.line_length(),
                        // `-sorthits` for every view, `-sorthsps` for outfmt 0 only (NCBI's warning
                        // for the others, `PairwiseView::report_sort`).
                        sort: view.report_sort(args.formatting.report_sort()),
                        view,
                        html: args.html_links.as_ref().map(|links| {
                            crate::report::html_ids::HtmlReport::new(
                                links,
                                run.database.into_iter().flat_map(|database| {
                                    database
                                        .reported
                                        .ordinals
                                        .iter()
                                        .map(move |&o| database.oids.oid(o))
                                }),
                            )
                        }),
                        ..crate::report::pairwise::PairwiseConfig::default()
                    };
                    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:248-251 (quoted
                    // at `cli::NativeError::exception`)
                    // An exception of NCBI's merge in a query-anchored section ends the report after
                    // what it wrote before (`query_anchored::write_section`) with `CATCH_ALL`'s report
                    // (`NativeError::of_writer`), without the epilog or the later batches.
                    // A subject set's subjects are all loaded.
                    let every_loaded = crate::report::db_subject::HitLoads::default();
                    let mut write = |rows: &[crate::report::pairwise::PairwiseHit],
                                     masks: Option<&[crate::report::query_anchored::HspMasks]>,
                                     range: std::ops::Range<usize>|
                     -> Result<()> {
                        crate::report::pairwise::write_tblastx_pairwise_report(
                            rows,
                            &mut writer,
                            &config,
                            &queries,
                            range,
                            &subject_titles,
                            found,
                            &pairwise_report,
                            run.database.map(|database| database.pairwise),
                            probe.as_mut(),
                            warnings.as_mut(),
                            run.x_pairwise_pool,
                            anchored.as_ref().map(|sequences| {
                                sequences as &dyn crate::report::query_anchored::ReportSequences
                            }),
                            masks,
                            run.database
                                .map_or(&every_loaded, |database| &database.reported.loads),
                        )
                        .map_err(crate::cli::NativeError::of_writer)
                    };
                    match pairwise.as_deref() {
                        Some(rows) => write(rows, pairwise_masks.as_deref(), 0..queries.len())?,
                        None => {
                            // The rows of a window of queries (`report::pairwise_windows`), written
                            // and dropped before the next window's (line DBID, ID4t): the same rows
                            // as `report_counts` makes for all queries, from the same hits
                            // (`shift_to_records` leaves them as they are here, `rows_up_front`).
                            // Making a row cannot fail, so no window's rows stop the report after
                            // the windows before were written.
                            let shown = report::PairwiseRows::new(
                                run.queries,
                                run.subjects,
                                run.subject_letters,
                                found_ids(run),
                                run.query_stats,
                                &query_code,
                                &db_code,
                                &run.ranges.input.placements,
                                run.query_lengths,
                                (run.ranges.subject_placements, &run.subject_kept),
                                || report::row_pairs(&hits, run.queries, &seqalign_subjects(run)),
                            );
                            // The final list is in report order, queries in input order: each batch's
                            // lists come in query order (`HitCollector::finish`, `culled_hit_order`)
                            // and the batches follow each other (`run_batch_loop`); `-db` renumbers
                            // the subjects only (`reported_subjects`).
                            debug_assert!(hits.is_sorted_by_key(|hsp| hsp.hit.q_idx));
                            let windows = report::pairwise_windows(
                                &hits,
                                queries.len(),
                                run.x_pairwise_pool,
                                config.line_length,
                            );
                            if windows.is_empty() {
                                // No query: the prolog and the epilog alone.
                                write(&[], None, 0..0)?;
                            }
                            for range in windows {
                                let first = hits
                                    .partition_point(|hsp| (hsp.hit.q_idx as usize) < range.start);
                                let end = hits
                                    .partition_point(|hsp| (hsp.hit.q_idx as usize) < range.end);
                                let window = &hits[first..end];
                                let identities = seqalign_identities
                                    .as_deref()
                                    .map(|identities| &identities[first..end]);
                                // Under `-html` the rows' masks (`HtmlRowMasks`).
                                let mut masks = config.html.is_some().then(Vec::new);
                                // EXPERIMENT (LOSAT_X_TBXRPTPAR): the rows as an indexed map on
                                // the pool.
                                let mut rows = match run.x_pool {
                                    Some(pool) => {
                                        crate::algorithm::tblastx::x_rpt_par::pairwise_hits(
                                            pool,
                                            window,
                                            identities,
                                            &shown,
                                            masks.as_mut(),
                                        )
                                    }
                                    None => {
                                        let mut buffer = Vec::new();
                                        let mut row_masks =
                                            crate::report::query_anchored::HspMasks::default();
                                        window
                                            .iter()
                                            .enumerate()
                                            .map(|(index, hsp)| {
                                                let hit = shown.hit(
                                                    hsp,
                                                    identities.map(|identities| identities[index]),
                                                    &mut buffer,
                                                    &mut row_masks,
                                                );
                                                if let Some(table) = masks.as_mut() {
                                                    table.push(row_masks.copy_rows());
                                                }
                                                hit
                                            })
                                            .collect()
                                    }
                                };
                                // The rows count BLOSUM62's positives (`report::set_row_positives`).
                                if matrix != ScoringMatrix::Blosum62 {
                                    report::set_row_positives(&mut rows, matrix);
                                }
                                write(&rows, masks.as_deref(), range)?;
                            }
                        }
                    }
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
                // The Seq-annot of each query with alignments.
                report::TblastxOutputFormat::Seqalign(serial) => {
                    crate::algorithm::tblastx::seqalign::write_tblastx_seqalign(
                        serial,
                        &mut writer,
                        &hits,
                        &engine_counts,
                        run.queries,
                        &run.ranges.input.placements,
                        &match &run.database {
                            Some(database) => {
                                crate::algorithm::tblastx::seqalign::SeqalignSubjects::Database {
                                    ordinals: &database.reported.ordinals,
                                    oids: database.oids,
                                    title: &database.pairwise.definition,
                                    parsed: &database.reported.parsed,
                                }
                            }
                            None => {
                                crate::algorithm::tblastx::seqalign::SeqalignSubjects::Records {
                                    records: run.subjects,
                                    placements: run.ranges.subject_placements,
                                    kept: &run.subject_kept,
                                }
                            }
                        },
                        run.subject_letters,
                        warnings
                            .as_mut()
                            .expect("a Seq-annot writes its posts to the diagnostics"),
                        run.args.app().ncbi_name(),
                    )?
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-199
                // One BLAST archive per query batch (`archive`), from the Seq-aligns of outfmt 8.
                report::TblastxOutputFormat::Archive => {
                    let handle = run
                        .args
                        .archive
                        .as_ref()
                        .expect("a BLAST archive request has its handle");
                    let subjects = seqalign_subjects(run);
                    crate::algorithm::tblastx::archive::write_tblastx_archives(
                        handle,
                        &archive_data(run, &hits, &engine_counts, &subjects),
                        warnings
                            .as_mut()
                            .expect("the BLAST archive writes its posts to the diagnostics"),
                        &mut writer,
                    )?
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-744
                // The document of every query; the hits are the final list after `shift_to_records`
                // (record coordinates), the rows are read from the searched letters.
                report::TblastxOutputFormat::Xml => super::super::blast_xml::write_tblastx_xml(
                    &mut crate::report::blast_xml::BlastXmlWriter::new(0),
                    false,
                    xml_only_xml2,
                    &mut writer,
                    (&hits, seqalign_identities.as_deref()),
                    run,
                    warnings.as_mut(),
                )?,
                // The XML2 and JSON documents (outfmt 16 and 15, and 14 and 13 as side files next to
                // `-out` with this output as the master file): the same records, written by
                // `Xml2Writer`.
                report::TblastxOutputFormat::Xml2(kind) => {
                    super::super::blast_xml::write_tblastx_xml(
                        &mut crate::report::blast_xml2::Xml2Writer::for_run(
                            kind,
                            super::super::blast_xml::xml2_run(run),
                            run.args.out.as_deref(),
                            side_sink.as_ref(),
                        ),
                        true,
                        xml_only_xml2,
                        &mut writer,
                        (&hits, None),
                        run,
                        warnings.as_mut(),
                    )?
                }
                // The tabular reports with a field list or a delimiter, and outfmt 10 and 20
                // (`tabular`); never the default 6 and 7 below.
                report::TblastxOutputFormat::CustomTabular(spec) => {
                    super::super::tabular::write_tblastx_tabular(
                        &super::super::tabular::TblastxTabular {
                            spec,
                            hits: &hits,
                            run,
                            query_titles: &query_titles,
                            database: &database,
                            subject_ids: &subject_ids,
                            unsearched: &unsearched,
                        },
                        &mut writer,
                        warnings.as_mut(),
                        probe.as_mut(),
                    )?
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755
                // The records of the queries with alignments, and the document at the end (BLASTN's
                // application running a TBLASTX search strategy, `tblastx::sam`).
                report::TblastxOutputFormat::Sam(spec) => {
                    // The query Bioseqs that the scopes find for the reported sequences, by
                    // either id (line RG item X7-2b; `ReportedFinds::row_query`).
                    let found = reported_finds(run);
                    let found_of = |q_idx, s_idx| found.row_query(q_idx, s_idx);
                    let finds = crate::report::sam::SamFinds { of: &found_of };
                    crate::algorithm::tblastx::sam::write_tblastx_sam(
                        spec,
                        run.args.command_line.clone(),
                        &mut writer,
                        &hits,
                        run.queries,
                        &run.ranges.input.placements,
                        run.queries_before,
                        (&seqalign_subjects(run), finds),
                        run.subject_letters,
                        warnings
                            .as_mut()
                            .expect("a SAM report writes its posts to the diagnostics"),
                        run.args.app().ncbi_name(),
                    )?
                }
                // Refused before the search (`TblastxOutputFormat::Unsupported`).
                report::TblastxOutputFormat::Unsupported => {
                    anyhow::bail!(
                        "LOSAT internal error: an output format that TBLASTX does not write"
                    )
                }
                report::TblastxOutputFormat::Tabular
                | report::TblastxOutputFormat::TabularWithComments => match run.x_pool {
                    // EXPERIMENT (LOSAT_X_TBXRPTPAR): the rows formatted on the pool; with the format
                    // observer (which flushes around every row) the serial writer, which also
                    // writes the rows of subjects whose load throws or whose id fails, and the rows
                    // that stop (`report::write_tabular`).
                    Some(pool)
                        if probe.is_none()
                            && !loads.any_throws()
                            && !subject_ids.iter().any(Option::is_none)
                            && !found_ids(run).any() =>
                    {
                        crate::algorithm::tblastx::x_rpt_par::write_tabular(
                            pool,
                            &hits,
                            &mut writer,
                            output_format == report::TblastxOutputFormat::TabularWithComments,
                            &query_titles,
                            &database,
                            run.query_ids,
                            &subject_ids,
                            &unsearched,
                            run.epilog.then_some(run.queries_before),
                            warnings.as_mut(),
                        )?
                    }
                    _ => {
                        if let Some(stop) = report::write_tabular(
                            &hits,
                            &mut writer,
                            output_format == report::TblastxOutputFormat::TabularWithComments,
                            &query_titles,
                            &database,
                            run.query_ids,
                            &subject_ids,
                            found_ids(run),
                            loads,
                            &unsearched,
                            run.epilog.then_some(run.queries_before),
                            probe.as_mut(),
                            warnings.as_mut(),
                        )? {
                            // A row where NCBI has no result ends the run after the bytes before
                            // its stop.
                            return Err(crate::report::tabular::row_stop_end(
                                &mut writer,
                                &[],
                                stop,
                                stopped_subject(run, stop.subject),
                                run.args.app().name(),
                                || {
                                    if let Some(warnings) = warnings.as_mut() {
                                        warnings.end_run();
                                    }
                                },
                            ));
                        }
                    }
                },
            }
            std::io::Write::flush(&mut writer)?;
            Ok(())
        })();
        // An error of the format's report fails the call, or this format alone (`FormatRefusal`):
        // the formats after it are written then.
        format.refusal.check(written)?;
        // The archive after a first format that stopped alone has the posts of every query.
        if let (true, Some(warnings)) = (format.refusal.refused(), warnings.as_mut()) {
            warnings.hold_unreached()?;
        }
    }
    if let Some(formats) = search_formats {
        formats.end();
    }
    // Without an output format the warnings are written all at once.
    if let Some(posts) = warning_lines {
        for query_posts in posts {
            query_posts.write(&mut *outputs.diagnostics, run.args.archive.as_ref())?;
        }
    }
    Ok(())
}

/// How the end of the run at a row of subject `s_idx` where NCBI has no result
/// (`report::tabular::RowStop`, the default fields' rows) names it
/// (`report::tabular::StoppedSubject`): a database sequence and the load that throws
/// (`report::tabular::failed_database_subject`), or a `-subject` record's title
/// (`report::tabular::failed_record_title`).
#[cold]
fn stopped_subject(
    run: &TblastxReportRun<'_>,
    s_idx: usize,
) -> crate::report::tabular::StoppedSubject {
    match &run.database {
        Some(database) => crate::report::tabular::StoppedSubject::database(
            database.oids.oid(database.reported.ordinals[s_idx]),
            database.reported.loads.thrown(s_idx),
            database
                .reported
                .parsed
                .get(s_idx)
                .and_then(Option::as_deref),
            false,
        ),
        None => {
            crate::report::tabular::StoppedSubject::record(s_idx, run.subjects[s_idx].shown_id())
        }
    }
}

/// Whether the outfmt 0 rows of every query are made before any format is written
/// (`report_counts`): for the caller's hit records, for a format observer with outfmt 0 (its HSP
/// numbers count over the whole report), and for outfmt 0 where the hits move into the records
/// (`-query_loc`, `-subject_loc`: `report::shift_to_records` moves the hits that the rows are
/// read from). Otherwise outfmt 0 makes the rows of a window of queries, writes them and drops
/// them before the next window's (`write_tblastx_outputs`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1585
/// NCBI makes and prints the alignments of one query's result set at a time.
fn rows_up_front(
    outputs: &ReportOutputs<'_>,
    run: &TblastxReportRun<'_>,
    output_formats: &[report::TblastxOutputFormat],
) -> bool {
    outputs.hits.is_some()
        || (output_formats.iter().any(|format| format.is_pairwise())
            && (outputs.observer.is_some()
                || run.ranges.input.placements.ranged()
                || run.ranges.subject_placements.ranged()))
}

/// The Seq-aligns' engine counts (outfmt 8, 12), their identities for the outfmt 0 rows and BLAST
/// XML's thrown HSPs when the reports read them (`report::seqalign_identities`), the display
/// counts of `hits` and the
/// outfmt 0 rows made up front (`rows_up_front`), with the positives of the search's matrix
/// `sc` (`write_tblastx_outputs`).
#[allow(clippy::too_many_arguments)]
fn report_counts<S: TbxScore>(
    sc: S,
    hits: &mut [TblastxHsp],
    outputs: &mut ReportOutputs<'_>,
    run: &TblastxReportRun<'_>,
    output_formats: &[report::TblastxOutputFormat],
    query_code: &GeneticCode,
    db_code: &GeneticCode,
) -> (
    Vec<(u32, u32)>,
    Option<Vec<u32>>,
    Option<Vec<crate::report::pairwise::PairwiseHit>>,
    // Under `-html`, the rows' masks of those rows (`HtmlRowMasks`, the spans of outfmt 0).
    Option<Vec<crate::report::query_anchored::HspMasks>>,
) {
    // The BLAST archive (outfmt 11) writes the same Seq-aligns.
    let seqalign = output_formats.iter().any(|format| {
        matches!(
            format,
            report::TblastxOutputFormat::Seqalign(_) | report::TblastxOutputFormat::Archive
        )
    });
    let engine_counts = if seqalign {
        // EXPERIMENT (LOSAT_X_TBXRPTPAR): the counts over chunks of the list on the pool.
        match run.x_pool {
            Some(pool) => crate::algorithm::tblastx::x_rpt_par::engine_counts(
                pool,
                hits,
                run.queries,
                run.subject_letters,
                query_code,
                db_code,
                sc,
            ),
            None => report::engine_counts(
                hits,
                run.queries,
                run.subject_letters,
                query_code,
                db_code,
                sc,
            ),
        }
    } else {
        Vec::new()
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:518-522,1522-1530
    // (cited at `ReportSort::reads_hsp_scores`): only `-sorthits` and a `-sorthsps` above 0
    // read the HSPs' Seq-align scores in the pairwise report.
    // The rows of outfmt 0 and of the caller's hit records keep the engine's identities, read
    // before the display counts replace them, when the report reads them.
    // The caller's values of the description table read them whatever the sort is
    // (`FormatObserver::subject_scores`).
    let rows_read = run.args.formatting.report_sort().reads_hsp_scores()
        && (outputs.hits.is_some() || output_formats.iter().any(|format| format.is_pairwise()))
        || crate::api::local_blast::wants_subject_scores(
            outputs.hits.is_some(),
            outputs.observer.as_deref(),
        );
    // BLAST XML's `catch` of an HSP whose subject's lookup throws writes them too
    // (`XmlHsp::alignment_identities`): where the run writes BLAST XML and the load of some
    // subject of its database throws (`HitLoads::any_throws`). The one producer of both (review 1
    // of line DBID pfoff-4, L2).
    let xml_thrown = output_formats.contains(&report::TblastxOutputFormat::Xml)
        && run
            .database
            .as_ref()
            .is_some_and(|database| database.reported.loads.any_throws());
    let seqalign_identities = (rows_read || xml_thrown).then(|| report::seqalign_identities(hits));
    // The rows of a sequence whose Bioseq the scope finds as a query read that query's letters
    // (line RG item X7-2b, `report::found_rows_into`), at the record coordinates that the reports
    // show although the hits are still at the searched ones here (line WUX item D-59-3): the
    // display counts and the caller's hit records (line RG-XT item X7-6).
    let found = found_ids(run);
    let finds = found.any();
    // The display counts are read by the outfmt 0, 6 and 7 reports and the caller's hit
    // records only.
    if outputs.hits.is_some()
        || output_formats
            .iter()
            .any(|format| format.reads_displayed_counts())
    {
        // EXPERIMENT (LOSAT_X_TBXRPTPAR): the identities over chunks of the list on the pool.
        match run.x_pool {
            Some(pool) => crate::algorithm::tblastx::x_rpt_par::set_displayed_identities(
                pool,
                hits,
                run.queries,
                run.subject_letters,
                query_code,
                db_code,
                sc,
            ),
            None => report::set_displayed_identities(
                hits,
                run.queries,
                run.subject_letters,
                query_code,
                db_code,
                sc,
            ),
        }
        if finds {
            report::set_found_identities(
                hits,
                run.queries,
                found,
                (run.ranges.subject_placements, &run.subject_kept),
                (query_code, db_code),
                sc,
            );
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // The caller receives the final result that the formatters of one batch's scope print, with
    // the displayed rows of outfmt 0 (in a call that keeps the run's scope apart, outfmt 5 alone
    // prints the run's finds, `FoundShown::keeps_scopes_apart`; review rv2011b L2). Otherwise
    // outfmt 0 makes its rows a window of queries at a time (`rows_up_front`).
    let up_front = rows_up_front(outputs, run, output_formats);
    // Under `-html` the rows' masks of those rows (`HtmlRowMasks`).
    let mut pairwise_masks = (up_front && run.args.html_links.is_some()).then(Vec::new);
    let mut pairwise = up_front
        // EXPERIMENT (LOSAT_X_TBXRPTPAR): the rows as an indexed map on the pool.
        .then(|| match run.x_pool {
            Some(pool) => crate::algorithm::tblastx::x_rpt_par::pairwise_hits(
                pool,
                hits,
                seqalign_identities.as_deref(),
                &report::PairwiseRows::new(
                    run.queries,
                    run.subjects,
                    run.subject_letters,
                    found_ids(run),
                    run.query_stats,
                    query_code,
                    db_code,
                    &run.ranges.input.placements,
                    run.query_lengths,
                    (run.ranges.subject_placements, &run.subject_kept),
                    || report::row_pairs(hits, run.queries, &seqalign_subjects(run)),
                ),
                pairwise_masks.as_mut(),
            ),
            None => report::pairwise_hits(
                hits,
                seqalign_identities.as_deref(),
                run.queries,
                run.subjects,
                run.subject_letters,
                found_ids(run),
                run.query_stats,
                query_code,
                db_code,
                &run.ranges.input.placements,
                run.query_lengths,
                (run.ranges.subject_placements, &run.subject_kept),
                || report::row_pairs(hits, run.queries, &seqalign_subjects(run)),
                pairwise_masks.as_mut(),
            ),
        });
    // The caller's hit records of such a sequence are the tables' columns: its rows read the
    // query's letters at the record coordinates (`report::PairwiseRows::hit`, one producer,
    // review rvM70 L1) and its id and length are the query's (`FormatObserver::found_subjects`,
    // line RG-XT item X7-6).
    if let (true, Some(rows)) = (finds, pairwise.as_deref()) {
        if let (Some(_), Some(observer)) = (outputs.hits.as_ref(), outputs.observer.as_deref_mut())
        {
            let subjects =
                crate::api::local_blast::FoundSubject::of_hits(rows, |q, s| found.of_pair(q, s));
            if !subjects.is_empty() {
                observer.found_subjects(subjects);
            }
        }
    }
    // The rows count BLOSUM62's positives (`report::set_row_positives`).
    if !S::BLOSUM62 {
        if let Some(rows) = pairwise.as_mut() {
            report::set_row_positives(rows, sc.matrix());
        }
    }
    (engine_counts, seqalign_identities, pairwise, pairwise_masks)
}

/// The subject ID of the tabular formats of the subject record `subject`, `None` where
/// `GenerateDefline` throws (`tabular_subject_ids`).
fn subject_tabular_id(subject: &FastaRecord) -> Option<Arc<[u8]>> {
    subject
        .subject_tabular_id(false)
        .ok()
        .flatten()
        .map(Arc::from)
}

/// The subject ID of the tabular formats of every subject, by subject index
/// (`report::defline::tabular_subject_id`: the title's first word, or the local ID, and
/// for `lcl|Subject_...` the first word of `GenerateDefline`), as BLASTN's; `None` where
/// `GenerateDefline` throws (`common::tabular::SubjectId`), whose rows NCBI writes with its catch's values
/// (`report::tabular::SubjectLookup::Failed`) or stops at (`report::tabular::row_stop_end`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:863-870
fn tabular_subject_ids(
    subjects: &[FastaRecord],
) -> Vec<crate::algorithm::common::tabular::SubjectId> {
    subjects.iter().map(subject_tabular_id).collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:85-91
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:130-134

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-137
// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-207
// Each query batch is searched on its own: the linking cutoffs use the average length
// and the smallest Lambda of the batch's contexts (blast_parameters.c:1023-1026), so the
// batches change the HSPs of a run with several queries. NCBI writes the reports of a
// batch after its search; LOSAT searches the batches one at a time and writes the reports
// of each batch when the loop takes it where no refusal of LOSAT's can come after the first
// batch (`report_stream`), else of all of them once after the loop (`write_tblastx_outputs`),
// so that what stops the run at a batch comes after the reports of the batches before
// (without the epilog).
#[allow(clippy::too_many_arguments)]
fn run_in_pool(
    args: TblastxArgs,
    query_runs: &QueryRuns<'_>,
    reading: QueryReading,
    subjects: &RunSubjects<'_>,
    stores_error: Option<anyhow::Error>,
    outputs: &mut ReportOutputs<'_>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    sizes: LoopBatchSizes,
) -> Result<()> {
    let query_records = query_runs.records;
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let input = query_runs.input;
    let filtered_empty = match &subjects.shown {
        ShownSubjects::Database { database, .. } => database.filtered_empty(),
        ShownSubjects::Fasta { .. } => false,
    };
    // The archive's listing of the `-subject` records, made once before the search
    // (`db_subject::archive_listed`); the reports' refusal of the archive raises its refusal.
    let listing = match &subjects.shown {
        ShownSubjects::Fasta { records, .. } => crate::report::db_subject::ArchiveListing::of_run(
            records.iter().map(FastaRecord::believed),
            outputs.writes_archive(),
            crate::report::db_subject::ArchiveQueries::Unknown,
        ),
        ShownSubjects::Database { .. } => crate::report::db_subject::ArchiveListing::default(),
    };
    let reports = BatchReports {
        record_hits: std::cell::RefCell::default(),
        listing,
        archived: std::cell::RefCell::default(),
        filtered_empty,
        args: &args,
        query_runs,
        subjects: &subjects.shown,
        numbers: &subjects.numbers,
        titles: std::cell::RefCell::new(DatabaseTitles::new()),
        stores: std::cell::RefCell::default(),
        lengths: std::cell::RefCell::default(),
        reads_letters: outputs.hits.is_some()
            || outputs.observer.is_some()
            || outputs
                .formats
                .iter()
                .any(|format| match report::output_format(format.outfmt) {
                    report::TblastxOutputFormat::CustomTabular(spec) => {
                        super::super::tabular::reads_letters(&spec.fields)
                    }
                    _ => true,
                }),
        x_search_pool: parallel_pool,
        queries_written: std::cell::Cell::new(0),
        writes: std::cell::Cell::default(),
        reads: std::cell::RefCell::default(),
        seen: std::cell::RefCell::new(crate::report::query_bioseq::FoundShown::of_run(outputs)),
        lookups: std::cell::RefCell::default(),
        query_scopes: std::cell::RefCell::default(),
        repeat_views: std::cell::RefCell::default(),
        prefetch_limit: crate::algorithm::common::database::prefetch_seqs_limit(),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-178
    // A reader at the end of its input reads no batch (its `End()` is true): the report of no
    // query, the prolog and the epilog (an empty pipe, or `-query -` after `-subject -`).
    if query_runs.input_records.is_empty() && matches!(reading, QueryReading::End) {
        return reports.write(outputs, SearchedBatches::default(), &[], true);
    }
    // EXPERIMENT (LOSAT_X_TBXPIPE), dispatch: the batches the loop below will search, planned
    // before it (`x_pipe_plan`), when the pipe may run (`x_pipe_wanted`); `None` keeps the loop's
    // own searches.
    // The pipe plans the batches before the loop: never where their sizes follow the extensions
    // of the batches before (`LoopBatchSizes::mixes`).
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let x_plan = (x_pipe_wanted(parallel_pool) && !sizes.mixes()).then(|| {
        x_pipe_plan(
            input,
            &reading,
            sizes.current(),
            query_records,
            query_runs.input_records,
            batch_count(&args, subjects, outputs),
        )
    });
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:193-195
    // The search of one batch, the queries `range`; with LOSAT_X_TBXPIPE its seed-stage end
    // (`seed_end`) may start the next batch (tblastx/x_batch_pipe.rs).
    let search_subjects = subjects.subjects;
    let numbers = &subjects.numbers;
    // The search's matrix, chosen once (`scoring.rs`): BLOSUM62's instance of the search, or
    // the other matrices' with the table of `-matrix` (a name without a table stops the first
    // batch with letters before its search, `batch_matrix_error`).
    // A word length other than 3 (`-word_size` 2 or 4) takes the other instance, BLOSUM62 too
    // (`TbxScore::word`).
    let word = args.word_size() as usize;
    let matrix_scores = match args.scoring_matrix() {
        TblastxMatrix::Unknown | TblastxMatrix::Aborts => None,
        TblastxMatrix::Table(ScoringMatrix::Blosum62) if word == 3 => None,
        TblastxMatrix::Table(matrix) => Some(MatrixScore::with_word(matrix, word)),
    };
    // EXPERIMENT (LOSAT_X_TBXBOARD): one board for the search's batches (tblastx/x_work_board.rs).
    // Only when the batches use it (`search_query_batch`, `x_board_batch`): with the serial chunk
    // scan, or several subjects without TBXNEXT's loop, the batches and the pipe run as before.
    let x_board = (crate::algorithm::tblastx::x_work_board::on()
        && parallel_pool.enabled()
        && parallel_pool.threads() > 1
        && std::env::var_os("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS").is_none()
        && (search_subjects.count() == 1 || x_subject_next::on()))
    .then(crate::algorithm::tblastx::x_work_board::XBoard::default);
    let search: &x_batch_pipe::XSearch<'_, TblastxBatch> = &|range, seed_end| match &matrix_scores {
        None => search_query_batch(
            Blosum62Score,
            &args,
            &query_records[range],
            search_subjects,
            numbers,
            parallel_pool,
            seed_end,
            x_board.as_ref(),
            false,
        ),
        Some(scores) => search_query_batch(
            *scores,
            &args,
            &query_records[range],
            search_subjects,
            numbers,
            parallel_pool,
            seed_end,
            x_board.as_ref(),
            false,
        ),
    };
    // The search of `records` on the loop, without the pipe and the board: with `setup_only`, the
    // set-up alone of the records of a refused batch that are first in their scope (line WQA D10
    // round 5, 2026-11-20); else a batch of NCBI's view of the run's queries, from the first batch
    // with a query that NCBI reads past its earlier record (`BatchReports::note_repeats`).
    let search_records = |records: &[FastaRecord], setup_only: bool| match &matrix_scores {
        None => search_query_batch(
            Blosum62Score,
            &args,
            records,
            search_subjects,
            numbers,
            parallel_pool,
            None,
            None,
            setup_only,
        ),
        Some(scores) => search_query_batch(
            *scores,
            &args,
            records,
            search_subjects,
            numbers,
            parallel_pool,
            None,
            None,
            setup_only,
        ),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:203-209
    // The loop writes each batch's reports when it takes the batch where one format of the
    // command line's kind is written (`report_stream`); otherwise after the loop, one batch at a
    // time where only the debugging output keeps them there (`report_stream::Writes::Held`,
    // `BatchReports::write_batches`).
    let x_check = Instant::now();
    let stream = report_stream::check(outputs, query_runs.input, sizes.current());
    reports.writes.set(report_stream::Writes::of(stream));
    // Diagnostic (LOSAT_X_STATS): whether the loop writes each batch's reports, or why not. No NCBI
    // counterpart.
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        crate::report::ostream::diag_line!(
            "[X_STATS] TBXRPTSTREAM off={} check_s={:.6}",
            stream.map_or_else(report_stream::Off::name, |()| "none"),
            x_check.elapsed().as_secs_f64()
        );
    }
    let stream = stream.is_ok();
    // The loop's result of the batch of queries `start..end`: the search above, or with
    // LOSAT_X_TBXPIPE the pipe's (`XPipe::take`).
    let batch_loop = |take: &mut dyn FnMut(std::ops::Range<usize>) -> Result<TblastxBatch>| {
        run_batch_loop(
            &args,
            query_runs,
            reading,
            subjects,
            stores_error,
            outputs,
            sizes,
            &reports,
            stream,
            take,
            &search_records,
        )
    };
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    if let Some(plan) = x_plan {
        if let Some(pipe) =
            x_batch_pipe::XPipe::new(plan, search_subjects.count(), search, x_board.as_ref())
        {
            let result = rayon::in_place_scope(|scope| {
                let _closer = pipe.closer();
                batch_loop(&mut |range| pipe.take(scope, range))
            });
            for line in pipe.lines() {
                crate::report::ostream::diag_line!("{line}");
            }
            return result;
        }
    }
    batch_loop(&mut |range| search(range, None))
}

// EXPERIMENT (LOSAT_X_TBXPIPE): whether the pipe may run in this search (tblastx/x_batch_pipe.rs,
// "Off"). No NCBI counterpart.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn x_pipe_wanted(parallel_pool: &crate::utils::threading::SearchPool<'_>) -> bool {
    if !x_batch_pipe::on() {
        return false;
    }
    let wanted = parallel_pool.enabled()
        && parallel_pool.threads() > 1
        && rayon::current_thread_index().is_some()
        && !writes_debug_output();
    // The batches that start early are marked where they start (`XPipe::seed_ended`).
    if !wanted {
        crate::utils::xreach::x_reach!("LOSAT_X_TBXPIPE", false);
    }
    wanted
}

// No NCBI counterpart: LOSAT's debugging output, which keeps the batches searched one at a time
// (LOSAT_X_TBXPIPE) and the reports after the batch loop (`report_stream`).
/// Whether the search writes debugging output while it searches a batch (`LOSAT_DEBUG*`, the HSP
/// trace, the diagnostics, the stage dumps).
fn writes_debug_output() -> bool {
    std::env::vars_os().any(|(name, _)| {
        name.to_str()
            .is_some_and(|name| name.starts_with("LOSAT_DEBUG"))
    }) || trace_hsp_target().is_some()
        || diagnostics_enabled()
        || crate::utils::threading::diagnostics_enabled()
        || stage_dump::enabled()
}

/// NCBI's reader's count of the query records into the batches of a run (`BatchCount`), with
/// the scope of `run_batch_loop`'s `QueryScopes` (`None` without `-parse_deflines`). The pipe's
/// plan (`x_pipe_plan`) reads it.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn batch_count(
    args: &TblastxArgs,
    subjects: &RunSubjects<'_>,
    outputs: &ReportOutputs<'_>,
) -> Option<BatchCount> {
    let subject_records = matches!(subjects.shown, ShownSubjects::Fasta { .. });
    let xml = crate::blastinput::query_batch::outfmts_have_xml(
        outputs.formats.iter().map(|format| format.outfmt),
    );
    let span = crate::blastinput::query_batch::QueryScopeSpan::of(subject_records, xml);
    args.parse_deflines
        .then(|| BatchCount::new(span, "TBLASTX"))
}

// EXPERIMENT (LOSAT_X_TBXPIPE): the batches `run_batch_loop` will search unless a search fails, in
// its order: its batch boundaries and the checks of a batch that need no search (the reader's
// error where the reading ends, a batch without a query, a batch whose queries all lack a codon
// with one without letters). The check of the query splitter's environment concerns the first
// batch only, which the loop starts itself after it. The plan ends before the first batch with a
// record that meets an earlier record of its scope (`BatchCount::met_earlier`): only the loop's
// scopes find there a query that NCBI reads past its earlier record, whose batch and the batches
// after it the loop searches as NCBI's view of them (`BatchReports::note_repeats`). No NCBI
// counterpart (scheduling only; the statements are the loop's, see there).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn x_pipe_plan(
    input: &QueryInput,
    reading: &QueryReading,
    batch_size: u32,
    query_records: &[FastaRecord],
    input_records: &[FastaRecord],
    mut count: Option<BatchCount>,
) -> Vec<std::ops::Range<usize>> {
    let mut plan = Vec::new();
    let reads_past_records = reading.reads_past_records();
    let reading_fails = matches!(reading, QueryReading::Error { .. });
    let mut reading_ended = false;
    let mut input_start = 0;
    while input_start < input.input_lengths.len() || (reads_past_records && !reading_ended) {
        // The plan's count alone: no scopes take its batches.
        let (input_end, reached_size) = BatchCount::next_batch(
            count.as_mut(),
            &|record| input_records[record].believed_shared(),
            &input.input_lengths,
            &input.skipped,
            input_start,
            batch_size,
            None,
        );
        if count.as_ref().is_some_and(BatchCount::met_earlier) {
            break;
        }
        let std::ops::Range { start, end } = input.searched_in(input_start..input_end);
        if input_end == input.input_lengths.len() && !reached_size && reads_past_records {
            reading_ended = true;
            if reading_fails {
                break;
            }
        }
        if start == end {
            break;
        }
        let batch_queries = &query_records[start..end];
        if batch_queries.iter().any(|record| record.seq().is_empty())
            && batch_queries
                .iter()
                .all(|record| record.seq().len() < CODON_LENGTH)
        {
            break;
        }
        plan.push(start..end);
        input_start = input_end;
    }
    plan
}

/// The reports `formats` as line RG item X7 sorts them (`report::query_bioseq::FoundWriters`):
/// its check (`check_found_queries`, `check_found_records`) and the holders
/// (`database::reported_subjects`); `subject_records`: a `-subject` search's
/// (`TblastxOutputFormat::found_writer`).
fn found_writers(
    formats: &[report::TblastxOutputFormat],
    subject_records: bool,
) -> crate::report::query_bioseq::FoundWriters<'_> {
    crate::report::query_bioseq::FoundWriters {
        program: crate::blastinput::app::Program::Tblastx,
        writers: formats
            .iter()
            .map(|format| format.found_writer(subject_records))
            .collect(),
        search_reads: crate::report::query_bioseq::SearchReads::None,
        finds: crate::report::query_bioseq::WrittenFinds::All,
        alone: false,
        split: false,
    }
}

/// The check of line RG item X7 (`common::database::refuse_reported_ids_of_queries`) of the
/// reported sequences of the batch of the searched queries `start..end` (`query_records`, the
/// run's searched query records; `input_records`, its input records, whole, `skipped` by input
/// record whether a `-query_loc` range skips it, `SeenRun::skipped`) whose hits are `ordered`,
/// against the queries that NCBI's scope holds for the batch: under `-parse_deflines` the run's
/// scopes (`BatchReports::query_scopes`), else the generated ids of the batch's input records
/// (`generated`, with the number of the last that the scope at the batch's prefetch holds,
/// `GeneratedQueries::new`), whose refusal is held (`Ok(Some)`) for the caller to give after the
/// batch's prefetch (`BatchQueries::held`); then, for both, `refuse_rows_past_found_query_len`
/// of the walk's formats. `scope_first` is the input record of the generated scope's first
/// number. Each format of the call is judged as its command line alone, the rows too
/// (`query_bioseq::per_format`, line RG item X7-2h, review RV2H-1 F2): `outputs` fail the call or
/// the format alone.
fn check_found_queries(
    database: &super::super::database::TblastxDatabase,
    outputs: &mut [crate::api::local_blast::FormatOutput<'_>],
    reports: &BatchReports<'_>,
    (start, end, query_records, (input_records, scope_first), skipped): (
        usize,
        usize,
        &[FastaRecord],
        (&[FastaRecord], usize),
        &[bool],
    ),
    (generated, batch): (
        &dyn Fn() -> crate::seqid::relation::QueryIndex,
        std::ops::Range<usize>,
    ),
    ordered: &[super::TblastxHsp],
    prefetch_format: crate::algorithm::common::database::PrefetchFormat,
) -> Result<Option<anyhow::Error>> {
    let query_scopes = reports.query_scopes.borrow();
    let scopes = query_scopes.as_ref();
    // Without `-parse_deflines`, only for a batch that reports a sequence with parsed Seq-ids.
    if scopes.is_none()
        && !crate::algorithm::common::database::reports_parsed(
            &reports.titles.borrow(),
            ordered.iter().map(|hsp| hsp.hit.s_idx),
        )
    {
        return Ok(None);
    }
    let formats: Vec<report::TblastxOutputFormat> = outputs
        .iter()
        .map(|format| report::output_format(format.outfmt))
        .collect();
    let writers = found_writers(&formats, false);
    // The searched queries up to the batch's (`..end`) in the scope's span of the batch
    // (`QueryScopes::span_of`): the batch's, or from the run's first where the scope holds the
    // whole run (outfmt 5 against a database): a later batch then finds an earlier batch's
    // query, as NCBI's scope keeps the queries of the batches before, and not a later batch's
    // (refused, `Found::Later`; `FoundShown` reads a span's holders as far as `record` gives
    // them).
    let span = scopes.map(|scopes| scopes.span_of(start));
    let record = |query: usize| {
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            query_records.get(query).filter(|_| query < end)?,
        ))
    };
    // How the found query's record compares with the sequence (`compare_found`): the run's input
    // record, whole under `-query_loc` too (the searched records are cut), as NCBI's reader adds
    // the whole record to its scope and searches its range (`blast_fasta_input.cpp:395, 458-460`).
    // Decoded database sequences are cached per ordinal so checking HSP by HSP stays O(length)
    // when a generated-id subject has many HSPs; length-only checks read `SeqDb`'s stored length
    // without decoding letters.
    let decoded: std::cell::RefCell<std::collections::HashMap<u32, Option<Vec<u8>>>> =
        std::cell::RefCell::new(std::collections::HashMap::new());
    let found = |subject: &crate::report::db_subject::ParsedSubject,
                 ordinal: u32,
                 ranges: &[std::ops::Range<usize>],
                 need_letters: bool| {
        let Some(record) = crate::report::query_bioseq::found_record(subject, input_records) else {
            return crate::report::query_bioseq::FoundMatch::default();
        };
        if !need_letters {
            return crate::report::query_bioseq::compare_found_length(
                record.sequence.len(),
                crate::report::query_bioseq::found_length(&database.db, ordinal),
                ranges,
            );
        }
        let mut cache = decoded.borrow_mut();
        let letters = cache
            .entry(ordinal)
            .or_insert_with(|| crate::report::query_bioseq::found_letters(&database.db, ordinal));
        crate::report::query_bioseq::compare_found_letters(
            &record.sequence,
            record.sequence.len(),
            letters.as_deref(),
            ranges,
        )
    };
    let known = match span {
        Some(span) if span.end != usize::MAX => start..end,
        Some(span) => span.start..usize::MAX,
        None => start..usize::MAX,
    };
    // The record of each number of the generated scope, whose Bioseq the reports write for a
    // sequence that it finds (line RG item X7-2b, `GeneratedQueries::with_records`): the input
    // record, whole under `-query_loc`.
    let found_record = |item: usize| {
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            input_records.get(scope_first + item)?,
        ))
    };
    // The input records that the `-query_loc` range skips in the scope of a span, as far as the
    // batch holds them (in outfmt 5's scope of the run, those of the batches before too), which
    // the scope finds as it finds the searched ones (`query_bioseq::batch_skipped`).
    let batch_input = batch.clone();
    let read_skipped = |first: usize, read: std::ops::Range<usize>| {
        crate::report::query_bioseq::batch_skipped(
            (first, read),
            (start..end, batch_input.clone()),
            (input_records, skipped),
        )
    };
    let skipped = crate::report::query_bioseq::SkippedOf {
        end: batch_input.end,
        read: &read_skipped,
    };
    let queries = crate::blastinput::query_batch::BatchQueries::of(scopes, generated, None, batch)
        .with_records(&found_record, false);
    // A query of another batch that outfmt 5's scope of the whole run finds (its numbers are the
    // run's input records, `with_whole_run_of`), with the reported sequence's letters
    // (`SeenRun::other_batches`).
    let other_record = |item: usize| {
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            input_records.get(item)?,
        ))
    };
    let other_letters =
        |ordinal: u32| crate::report::query_bioseq::found_letters(&database.db, ordinal);
    let other_batches = crate::report::query_bioseq::OtherBatches {
        record: &other_record,
        letters: &other_letters,
        domain: &crate::report::query_bioseq::no_domain,
    };
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`): the ids,
    // then the rows of these formats.
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        let run = crate::report::query_bioseq::SeenRun {
            can_show: true,
            known: known.clone(),
            record: &record,
            skipped: Some(skipped),
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: database.taxdb_found(),
            // The walk leaves a found sequence out (`CallReads::found`).
            loads_found: false,
            load_texts: database.loads_write_texts(),
            found: &found,
            other_batches: Some(other_batches),
        };
        crate::algorithm::common::database::refuse_reported_ids_of_queries(
            &reports.titles.borrow(),
            ordered.iter().map(|hsp| {
                let range = hsp.hit.s_start.min(hsp.hit.s_end).saturating_sub(1)
                    ..hsp.hit.s_start.max(hsp.hit.s_end);
                (
                    start + hsp.hit.q_idx as usize,
                    hsp.hit.s_idx,
                    move || vec![range.clone()],
                    hsp.subject_frame < 0,
                )
            }),
            database.oid_map(),
            &queries,
            super::super::database::parsed_shown(&formats, prefetch_format, reports.prefetch_limit),
            &mut reports.seen.borrow_mut(),
            &run,
            database.program,
        )?;
        refuse_rows_past_found_query_len(
            writers,
            reports,
            ordered.iter().map(|hsp| {
                (
                    start + hsp.hit.q_idx as usize,
                    hsp.hit.s_idx,
                    hsp.subject_frame > 0,
                    hsp.hit.s_start.min(hsp.hit.s_end).saturating_sub(1),
                    hsp.hit.s_start.max(hsp.hit.s_end),
                )
            }),
            scopes,
            |ordinal| database.oid_map().oid(ordinal),
        )
    };
    // A refusal of the call (`FailsCall`) is held as the union's was; a format that fails alone
    // (`FailsAlone`) is dropped at once. A call whose formats have then all failed alone at a
    // `-parse_deflines` check ends here, before the batch's prefetch (`BatchQueries::held`).
    let checked = crate::report::query_bioseq::per_format(&writers, &mut *outputs, walk);
    queries.held(checked, &*outputs)
}

/// The `-subject` records of the run (line RG-XT item X7-6), read under `-parse_deflines`, as the
/// reports name them (`db_subject::parsed_records`), by subject index.
type ParsedRecords = Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>;

/// Line RG-XT item X7-6: the `-subject` records (`subjects`) that the run's scope finds as a
/// query with other contents, resolved once the batch whose first searched query is `start` has
/// joined the run's scope (`query_batch::SubjectFinds::resolve`, for the reports `formats`):
/// LOSAT's refusal where NCBI cannot place such a find or LOSAT's writer does not write it, else
/// the records found. Empty, with nothing made or looked up, where no read found a record as
/// another (`IdScope::differs`): an ordinary run, a `-db` search. The scope's numbers are the
/// run's input records (`input_records`); the records' parsed ids (`parsed`) are made once.
fn resolve_subject_finds(
    args: &TblastxArgs,
    subjects: &ShownSubjects<'_>,
    outputs: &mut [crate::api::local_blast::FormatOutput<'_>],
    reports: &BatchReports<'_>,
    (input_records, start): (&[FastaRecord], usize),
    parsed: &std::cell::OnceCell<ParsedRecords>,
) -> Result<crate::blastinput::query_batch::SubjectFinds> {
    let (Some(scope), ShownSubjects::Fasta { records, .. }) = (args.id_scope.as_deref(), subjects)
    else {
        return Ok(Default::default());
    };
    if !scope.differs() {
        return Ok(Default::default());
    }
    let query_scopes = reports.query_scopes.borrow();
    let Some(scopes) = query_scopes.as_ref() else {
        return Ok(Default::default());
    };
    let parsed = parsed.get_or_init(|| {
        crate::report::db_subject::parsed_records(
            records
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            args.show_gis,
        )
    });
    let formats: Vec<report::TblastxOutputFormat> = outputs
        .iter()
        .map(|format| report::output_format(format.outfmt))
        .collect();
    let record = |item: usize| {
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            input_records.get(item)?,
        ))
    };
    let moved = reports.query_runs.subject_placements.moves_records();
    // Each format of the call resolves the finds as its command line alone (line RG item X7-2h,
    // `query_bioseq::per_format`): the finds of the formats that pass, a format that fails alone
    // dropped (`FailsAlone`) or the call's refusal (`FailsCall`). Where every format has now
    // failed alone, the call ends here (`query_bioseq::ended_if_all_failed`), by the refusal's
    // exit, as each format's run alone did: before the batch's request and search (line RG item
    // X7-2h PR 1, audit of the `-subject` finds checks).
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk| {
        crate::blastinput::query_batch::SubjectFinds::resolve(
            scope,
            scopes.read_finds(start, true, moved),
            parsed.iter().enumerate().filter_map(|(index, subject)| {
                Some((u32::try_from(index).ok()?, subject.as_deref()?))
            }),
            &record,
            writers,
            args.app().name(),
        )
        .map_err(|refused| refused.error)
    };
    let writers = found_writers(&formats, true);
    let judged = crate::report::query_bioseq::per_format(&writers, &mut *outputs, walk);
    crate::report::query_bioseq::ended_if_all_failed(judged, &*outputs)
}

/// Line RG-XT item X7-6: the check of the batch of the searched queries `start..end`
/// (`query_records`, the run's searched query records; the run's input records `input_records`,
/// `skipped` by input record whether a `-query_loc` range skips it, the batch's `input`) whose
/// hits are `ordered`, for the `-subject` records that the run's scope finds as a query
/// (`finds`, `parsed` their parsed ids by subject index): as a database's reported sequences
/// (`check_found_queries`), each reported pair goes through `report::query_bioseq::check`, by
/// the subject index and naming the record (`Named::Record`), which notes the found query's
/// Bioseq that the reports write (`BatchReports::seen`); then a report that translates the rows
/// (a table that reads them, XML or JSON) refuses a plus-strand HSP that NCBI cannot translate
/// past that Bioseq's length (`refuse_rows_past_found_query_len`), each format as its command
/// line alone (`query_bioseq::per_format`, line RG item X7-2h, review RV2H-1 F2). The records that
/// the batch's reports show are noted for the finds of the later batches.
fn check_found_records(
    outputs: &mut [crate::api::local_blast::FormatOutput<'_>],
    reports: &BatchReports<'_>,
    (finds, parsed): (
        &crate::blastinput::query_batch::SubjectFinds,
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
    (start, end, query_records): (usize, usize, &[FastaRecord]),
    (input_records, skipped, input): (&[FastaRecord], &[bool], std::ops::Range<usize>),
    ordered: &[super::TblastxHsp],
) -> Result<()> {
    let query_scopes = reports.query_scopes.borrow();
    let Some(scopes) = query_scopes.as_ref() else {
        return Ok(());
    };
    let formats: Vec<report::TblastxOutputFormat> = outputs
        .iter()
        .map(|format| report::output_format(format.outfmt))
        .collect();
    let writers = found_writers(&formats, true);
    let span = scopes.span_of(start);
    let record = |query: usize| {
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            query_records.get(query).filter(|_| query < end)?,
        ))
    };
    // The input records that the `-query_loc` range skips in the scope of a span, as far as the
    // batch holds them (in outfmt 5's scope of the run, those of the batches before too), which
    // the scope finds as it finds the searched ones (`query_bioseq::batch_skipped`).
    let read_skipped = |first: usize, read: std::ops::Range<usize>| {
        crate::report::query_bioseq::batch_skipped(
            (first, read),
            (start..end, input.clone()),
            (input_records, skipped),
        )
    };
    let skipped = crate::report::query_bioseq::SkippedOf {
        end: input.end,
        read: &read_skipped,
    };
    // As a database's, with nothing loaded and the found query's letters read by the rows
    // themselves (`report::found_rows_into`).
    let known = if span.end != usize::MAX {
        start..end
    } else {
        span.start..usize::MAX
    };
    let queries = crate::blastinput::query_batch::BatchQueries::Shown(scopes);
    let program = reports.args.app().name();
    let shown = || (ordered.iter()).map(|hsp| (start + hsp.hit.q_idx as usize, hsp.hit.s_idx));
    let shown_before = |record: u32| reports.seen.borrow().may_have_shown(start, record);
    let unfollowed = finds.unfollowed(shown(), shown_before, scopes, program);
    (reports.seen.borrow_mut()).note_reported_records(start, shown().map(|(_, record)| record));
    if let Some(refusal) = unfollowed {
        return Err(refusal);
    }
    if finds.is_empty() {
        return Ok(());
    }
    let found_hsps = || {
        ordered.iter().filter_map(|hsp| {
            let named = finds.check_name(hsp.hit.s_idx)?;
            Some((hsp, named))
        })
    };
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`, line RG
    // item X7-2h): `outputs` fail the call or the format alone.
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        if !finds.asked_by(writers) {
            return Ok(());
        }
        let run = crate::report::query_bioseq::SeenRun {
            can_show: true,
            known: known.clone(),
            record: &record,
            skipped: Some(skipped),
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: crate::report::query_bioseq::NOT_COMPARED,
            other_batches: None,
        };
        let mut seen = reports.seen.borrow_mut();
        crate::report::query_bioseq::check_replaced_queries(
            &seen,
            finds.records(parsed),
            (scopes, start),
            &run,
            program,
        )?;
        for (hsp, named) in found_hsps() {
            let Some(subject) = parsed
                .get(hsp.hit.s_idx as usize)
                .and_then(Option::as_deref)
            else {
                continue;
            };
            let range = hsp.hit.s_start.min(hsp.hit.s_end).saturating_sub(1)
                ..hsp.hit.s_start.max(hsp.hit.s_end);
            crate::report::query_bioseq::check(
                &mut seen,
                subject,
                named,
                (start + hsp.hit.q_idx as usize, hsp.hit.s_idx),
                &crate::report::query_bioseq::ReportedHsps {
                    num_ident: 1,
                    ranges: &|| vec![range.clone()],
                    minus: hsp.subject_frame < 0,
                },
                &queries,
                &run,
                program,
            )?;
        }
        // The rows of these formats (`refuse_rows_past_found_query_len`).
        if !writers.writers.iter().any(report::translates_found_rows) {
            return Ok(());
        }
        let throws = crate::report::query_bioseq::first_rows_throw(
            seen.numbered_from(0),
            found_hsps().map(|(hsp, _)| {
                (
                    start + hsp.hit.q_idx as usize,
                    hsp.hit.s_idx,
                    hsp.subject_frame > 0,
                    hsp.hit.s_start.min(hsp.hit.s_end).saturating_sub(1),
                    hsp.hit.s_start.max(hsp.hit.s_end),
                )
            }),
        );
        match throws.and_then(|(_, ordinal)| finds.named(ordinal)) {
            Some(named) => Err(crate::seqid::id_scope::subject_find_refusal(named, program)),
            None => Ok(()),
        }
    };
    crate::report::query_bioseq::per_format(&writers, outputs, walk)
}

/// The checks after a batch's search of its reported sequences that the run's scope finds as a
/// query: the `-subject` records' (`check_found_records`, line RG-XT item X7-6; `finds` is empty
/// in an ordinary run, `parsed` their parsed ids) and a database's (`check_found_queries`), for
/// the batch of the searched queries `start..end` (`query_records`) read from the input records
/// `batch_input` of `query_runs` (the records that a `-query_loc` range skips among them
/// included), whose hits are `ordered`. A database's generated ids are those of the batch's input
/// records, or of the run's from its first with outfmt 5, whose scope NCBI keeps (`xml_scope`,
/// the scope `batch_scope` of a run of input records). Gives the held refusal of a generated id
/// (`check_found_queries`), which the caller gives after the batch's prefetch; every other
/// refusal is the error.
fn check_batch_found(
    (subjects, outputs, reports): (
        &ShownSubjects<'_>,
        &mut [crate::api::local_blast::FormatOutput<'_>],
        &BatchReports<'_>,
    ),
    (finds, parsed): (
        &crate::blastinput::query_batch::SubjectFinds,
        &std::cell::OnceCell<ParsedRecords>,
    ),
    (start, end, query_records): (usize, usize, &[FastaRecord]),
    (query_runs, batch_input, xml_scope): (&QueryRuns<'_>, std::ops::Range<usize>, bool),
    batch_scope: &dyn Fn(std::ops::Range<usize>) -> crate::seqid::relation::QueryIndex,
    (ordered, prefetch_format): (
        &[super::TblastxHsp],
        crate::algorithm::common::database::PrefetchFormat,
    ),
) -> Result<Option<anyhow::Error>> {
    let (input_records, skipped) = (query_runs.input_records, &query_runs.input.skipped[..]);
    if matches!(subjects, ShownSubjects::Fasta { .. }) && reports.query_scopes.borrow().is_some() {
        // Which records the batch reports, for the finds of the later batches: NCBI's scope keeps
        // what a record's first report resolved its Seq-align id to
        // (`query_bioseq::FirstReports`); no description line writes a found query's title. SAM
        // looks the display id up at each record that it writes, and it writes none of a Seq-align
        // that it cannot convert (`tblastx::sam::write_tblastx_sam`).
        let looked = crate::report::query_bioseq::Looked {
            rows: crate::report::query_bioseq::Described::Maybe,
            ..crate::report::query_bioseq::Looked::NONE
        };
        let reported = ordered
            .iter()
            .map(|hsp| (start + hsp.hit.q_idx as usize, hsp.hit.s_idx, looked));
        let parsed = parsed.get().map(Vec::as_slice);
        let mut seen = reports.seen.borrow_mut();
        let mut lookups = reports.lookups.borrow_mut();
        let displays = outputs.iter().any(|format| {
            crate::blastinput::app::parse_formatting_string(format.outfmt)
                .is_ok_and(|choice| choice.number == crate::blastinput::app::output_format::SAM)
        });
        lookups.note(&mut seen, parsed, reported, displays);
    }
    // NCBI reads the next batch by what the scope found for the sequences reported.
    let hand_finds =
        || (reports.seen.borrow_mut()).hand_finds_to(reports.query_scopes.borrow_mut().as_mut());
    // The records that the batch shows are noted in a batch without a find too
    // (`IdScope::differs`: none in an ordinary run).
    if (reports.args.id_scope.as_deref()).is_some_and(|scope| scope.differs()) {
        check_found_records(
            outputs,
            reports,
            (finds, parsed.get().map_or(&[][..], Vec::as_slice)),
            (start, end, query_records),
            (input_records, skipped, batch_input.clone()),
            ordered,
        )?;
        hand_finds();
    }
    let ShownSubjects::Database { database, .. } = subjects else {
        return Ok(None);
    };
    let (scope_first, scope_records) = match xml_scope {
        true => (0, 0..input_records.len()),
        false => (batch_input.start, batch_input.clone()),
    };
    let held = check_found_queries(
        database,
        outputs,
        reports,
        (
            start,
            end,
            query_records,
            (input_records, scope_first),
            skipped,
        ),
        (&|| batch_scope(scope_records.clone()), batch_input),
        ordered,
        prefetch_format,
    )?;
    hand_finds();
    Ok(held)
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:288-310
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-644,720-728
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-901
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:970-986
/// The check of the batch's HSPs `spans` (`report::query_bioseq::first_rows_throw`) against the
/// found queries' Bioseqs that the reports write (`BatchReports::seen`), for the reports `writers`
/// of a walk of `query_bioseq::per_format` (all of the call's, or one format alone: line RG item
/// X7-2h, review RV2H-1 F2), each against the finds of the scope that it keeps
/// (`FoundShown::views_read`: outfmt 5 the run's where the call keeps them apart, decision
/// KB-65-PERFMT): a table that reads the alignment's rows, and BLAST XML, XML2 and
/// JSON, which write them (`report::translates_found_rows`), translate the found query's Bioseq
/// for the subject row with `CAlnVec`, which throws `eTranslateFailure` where a plus-strand HSP
/// straddles that Bioseq's length with a clipped length not divisible by 3
/// (`report::query_bioseq::tblastx_rows_throw`): NCBI's run ends (the tables, outfmt 13 and 14),
/// or the query's XML or JSON report is written without its hits after an error message
/// (outfmt 5, 15 and 16), which LOSAT does not write. LOSAT refuses the sequence there (`Err`),
/// as the command line of such a format alone: found by the query's own Seq-align id under
/// `-parse_deflines` (`scopes`), with `common::database::refuse_id_of_a_query`'s refusal; found
/// by a generated id, with the generated id's, which `check_found_queries` holds
/// (`BatchQueries::held`). A walk of writers that translate no rows checks nothing.
fn refuse_rows_past_found_query_len(
    writers: &crate::report::query_bioseq::FoundWriters<'_>,
    reports: &BatchReports<'_>,
    spans: impl IntoIterator<Item = (usize, u32, bool, usize, usize)> + Clone,
    scopes: Option<&crate::blastinput::query_batch::QueryScopes>,
    oid: impl Fn(u32) -> crate::seqdb::Oid,
) -> Result<()> {
    if !writers.writers.iter().any(report::translates_found_rows) {
        return Ok(());
    }
    // Each scope's translating reports check the finds of that scope (outfmt 5 the run's where
    // the call keeps them apart, `FoundShown::views_read`; review rv2011b M1).
    let seen = reports.seen.borrow();
    let Some((query, ordinal)) = seen
        .views_read(writers, report::translates_found_rows)
        .find_map(|view| crate::report::query_bioseq::first_rows_throw(view, spans.clone()))
    else {
        return Ok(());
    };
    drop(seen);
    let titles = reports.titles.borrow();
    let Some(crate::algorithm::common::database::ReportedHeader::Parsed(subject)) =
        titles.get(&ordinal)
    else {
        return Ok(());
    };
    let program = reports.args.app().name();
    match scopes {
        Some(scopes) => crate::algorithm::common::database::refuse_id_of_a_query(
            subject,
            || oid(ordinal),
            scopes.of_query(query).found(subject.reported_keys()),
            program,
            None,
        ),
        None => Err(crate::report::query_bioseq::generated_refusal(
            subject,
            oid(ordinal),
            program,
            crate::report::query_bioseq::ROWS_EFFECT,
        )),
    }
}

/// The error that ends the run where a batch's search meets an unreadable `-db`: the first batch
/// with a valid context of a search whose sequences could not be read (`search_after_formatter`,
/// with the check's kept error `stores_error`), or a read of the database that failed during the
/// batch's search (`XReadFailure`, with the error that the check gives for the same read). NCBI's
/// read error is an engine error; LOSAT's refusal (a truncated sequence file, unreadable ambiguity
/// data) is its own. Both come where NCBI's read error of the batch comes, after the reports of the
/// batches before and the batch's reader messages (line RG series D, D-SO-5;
/// `database::batch_read_error`, as TBLASTN's).
fn unreadable_batch_error(
    error: anyhow::Error,
    stores_error: &mut Option<anyhow::Error>,
) -> anyhow::Error {
    let error = match error.downcast::<XReadError>() {
        Ok(XReadError(error)) => error,
        Err(_) => stores_error
            .take()
            .expect("unreadable subjects keep their read error"),
    };
    crate::algorithm::common::database::batch_read_error(error)
}

/// The batch's records join the run's scopes (`QueryScopes::add_counted_batch`, `start` its first
/// searched query): LOSAT's refusal of the batch (`run_batch_loop`), and whether, with
/// `-export_search_strategy` (`export`), the refused batch is one whose set-up NCBI fails after its
/// request (`QueryScopes::view_failing_batch`): its repeats join the scopes, so that the views hold
/// them and the request is written, and the set-up's error comes after (`refused_batch_error`).
/// `count`: the run's count of the records into the batches (`BatchCount`), what it read of the
/// batch's records the add takes (`BatchCount::take_counted`: they are read once), with or without
/// scopes.
fn add_batch_to_scopes(
    query_scopes: &std::cell::RefCell<Option<QueryScopes>>,
    records: &[FastaRecord],
    skipped: &[bool],
    start: usize,
    (export, count): (bool, Option<&mut BatchCount>),
    asks: Option<&crate::blastinput::query_batch::DustAsks<'_>>,
) -> (Option<anyhow::Error>, bool) {
    let mut counted = count.map(BatchCount::take_counted);
    let mut scopes = query_scopes.borrow_mut();
    let Some(scopes) = scopes.as_mut() else {
        return (None, false);
    };
    // A query that the scope takes for another one is a repeat of that one.
    if let (Some(counted), Some(asks)) = (counted.as_mut(), asks) {
        scopes.bind_dusted(counted, records, skipped, asks);
    }
    let refusal = scopes
        .add_counted_batch(records, skipped, start, counted)
        .err();
    let viewed = export
        && refusal
            .as_ref()
            .is_some_and(|refusal| scopes.view_failing_batch(refusal).is_some());
    (refusal, viewed)
}

/// Under `-parse_deflines`, the scopes of the run's query batches (`QueryScopes`): with outfmt 5
/// against a database every input record's ids from the start (`with_whole_run_of`), with what
/// NCBI's set-up of a batch reads (the run's query range, `-query_loc` or an imported strategy's;
/// `-strand minus`: `ScopeRefusal`, `RepeatQuery`) and the run's XML failure for its matrix name
/// (`xml_matrix`). Beside outfmt 5, the other formats of a database search keep one batch's
/// scope: outfmt 5 finds a later batch's query (`QueryScopes::with_batch_starts`), and the
/// description lines look a display id up in their batch's scope alone
/// (`QueryScopes::with_batch_keys`). A call of outfmt 5 alone reads each batch by the finds of the
/// reports before it (`FoundShown::hand_finds_to`), and so does a `-subject` search, by the finds of
/// its records (`QueryScopes::with_record_finds`).
fn tblastx_query_scopes(
    args: &TblastxArgs,
    query_runs: &QueryRuns<'_>,
    subjects: &ShownSubjects<'_>,
    outputs: &ReportOutputs<'_>,
    xml_matrix: Option<crate::report::blast_xml::matrix::XmlMatrixFailure>,
) -> Option<QueryScopes> {
    use crate::blastinput::query_batch::{
        outfmts_describe_beside_xml, outfmts_have_both_spans, outfmts_have_xml,
        outfmts_look_records_up, outfmts_write_found_queries,
    };
    let outfmts = || outputs.formats.iter().map(|format| format.outfmt);
    let xml = args.parse_deflines && outfmts_have_xml(outfmts());
    let subjects = match subjects {
        ShownSubjects::Fasta { records, .. } => Some(*records),
        ShownSubjects::Database { .. } => None,
    };
    let subject_records = subjects.is_some();
    let strand = crate::algorithm::blastn::args::QueryStrand::from_option(&args.strand);
    QueryScopes::of_search(args.parse_deflines, subject_records, xml, "TBLASTX").map(|scopes| {
        let formats = outfmts().map(report::output_format).collect::<Vec<_>>();
        let records = args.strategy.is_some() || outputs.hits.is_some();
        let types = found_writers(&formats, true).types_written(args.show_gis, records);
        let scopes = scopes.named(args.app().name());
        if xml && !subject_records {
            scopes.with_whole_run_of(query_runs.input_records)
        } else {
            scopes
        }
        .with_subject_types(
            types,
            subjects.into_iter().flatten().map(FastaRecord::believed),
        )
        .with_batch_scope(args.batch_scope.clone())
        .after_calls(args.first_query_ordinal > 0)
        .with_query_range(query_runs.query_range)
        .with_strand(strand)
        .with_xml_matrix_failure(xml_matrix)
        .with_batch_starts(!subject_records)
        .with_finds_kept(!subject_records && xml && !outfmts_have_both_spans(outfmts()))
        .with_batch_keys(!subject_records && outfmts_describe_beside_xml(outfmts()))
        .with_record_finds(subject_records, outfmts_look_records_up(outfmts()), false)
        .with_held_reports(outfmts().any(crate::report::db_subject::FormatThrow::is_xml2))
        .with_queries_as_found(args.strategy.is_none() && outfmts_write_found_queries(outfmts()))
    })
}

/// The error of a query batch (of the input records from `input_start`) before its queries are
/// set up, in NCBI's order: the query splitter reads its environment variables for every batch
/// (`check_query_split_environment`), and the first batch meets an error there; then, for a batch
/// that LOSAT refuses (`scope_refusal`), `SetupQueries_OMF`'s failure with `CSeqVector_CI` /
/// `Sequence contains no data` (`ScopeRefusal::setup_queries_error`), which comes before
/// `BLAST_MainSetUp` checks the matrix name (`TblastxMatrix::Unknown`, line RG-KB item 7b).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-652
fn batch_error_before_setup(
    input_start: usize,
    scope_refusal: Option<&anyhow::Error>,
) -> Option<anyhow::Error> {
    if input_start == 0 {
        if let Err(error) = crate::blastinput::app::check_query_split_environment(true, true) {
            return Some(error);
        }
    }
    scope_refusal
        .and_then(crate::blastinput::query_batch::ScopeRefusal::of)
        .and_then(crate::blastinput::query_batch::ScopeRefusal::setup_queries_error)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:158-182 (the score block of
// the batch: a name that the matrix loader does not know fails with -1,
// blast_stat.c:1679-1680, posted for all queries, blast_setup.c:498-501)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:246 (the text of -1)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3103-3105, 3136 (the length
// adjustment's tables of a name that the matrix loader read as IDENTITY,
// raw_scoremat.c:157-161)
/// The error of the query batch `batch` of `query_records` for its `-matrix`, `None` for a matrix
/// that LOSAT searches with. NCBI loads the matrix when it makes the batch's score block: after its
/// checks that the batch has a query (`Empty CBlastQueryVector`) and that a batch without a valid
/// context has no query without letters (`Sequence contains no data`, blast_setup_cxx.cpp:650-652),
/// and after the batch's search strategy request, so the first batch that passes them stops the run,
/// and a run without such a batch reads no matrix. LOSAT's refusals are a name that the loader reads
/// as IDENTITY without IDENTITY's statistics table (NCBI 2.17.0 crashes at the length adjustment of
/// the batch's first valid context; a batch without one, such as queries of `N` only, it searches
/// and reports with a warning, which LOSAT refuses too: row D35-E1-IDMX) and a file that NCBI reads
/// for a name that its tables do not have (`ApplicationSettings::matrix_file`); any other name
/// without a table is NCBI's error.
///
/// That error has one message per query of the batch (`TSearchMessages::ToString`, after
/// `RemoveDuplicates` in each query's list), `Error: ` first (`GetMessage`). A query keeps the
/// messages of its set-up (`Sequence contains no data`, or the failure of a read past its earlier
/// record, `scopes`; blast_setup_cxx.cpp:615-640, id is the query's index) after the error (context
/// id `kBlastMessageNoContext`, -1), which `RemoveDuplicates` sorts first
/// (`CSearchMessage::operator<`, blast_types.hpp:295-304).
fn batch_matrix_error(
    args: &TblastxArgs,
    query_records: &[FastaRecord],
    batch: std::ops::Range<usize>,
    scopes: Option<&QueryScopes>,
) -> Option<anyhow::Error> {
    let matrix = args.scoring_matrix();
    if matrix == TblastxMatrix::Aborts {
        return Some(
            crate::algorithm::tblastx::args::identity_named_matrix_refusal(
                args.matrix_name().as_bytes(),
                args.app().name(),
            ),
        );
    }
    if let Some(file) = args.matrix_file.as_deref() {
        return Some(anyhow::anyhow!(
            "{}",
            crate::blastinput::ncbi_environment::matrix_file_refusal(
                &args.matrix_name(),
                file,
                args.app().name()
            )
        ));
    }
    if matrix != TblastxMatrix::Unknown {
        return None;
    }
    let text =
        crate::algorithm::common::unknown_matrix::unknown_matrix_message_of(batch.map(|query| {
            super::super::blast_xml::setup_messages(
                &query_records[query],
                QueryScopes::repeat(scopes, query),
            )
        }));
    Some(crate::blastinput::app::engine_error(&text))
}

/// `-db`: the definition lines of the batch's reported sequences (`batch`, of the queries from
/// `start`), read where NCBI makes the batch's Seq-aligns (`database::read_titles`, in report
/// order), and NCBI's posts of those reads, added to the posts before the batch's first report
/// (`warnings[start]`) and to the batch's own (`batch_warnings`, the Seq-aligns' alone, below). A
/// header file that NCBI cannot read fails this batch, after the reports of the batches before
/// (`done`, taken there); LOSAT's refusals come after them too
/// (`BatchReports::write_before_refusal`), as the batch loop's `refused!` writes them. Returned:
/// the posts of the batch's prefetch loads, also added to the posts before its first report, or
/// LOSAT's refusal of them (`shared::TitlePosts`), which the batch loop writes where that
/// prefetch does not stop. A part of `run_batch_loop`, whose length the function size limit caps.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
fn read_batch_titles(
    args: &TblastxArgs,
    database: &super::super::database::TblastxDatabase,
    (batch, start, title_prefetch): (&mut TblastxBatch, usize, bool),
    reports: &BatchReports<'_>,
    outputs: &mut ReportOutputs<'_>,
    done: &mut SearchedBatches,
    warnings: &mut [Posts],
    batch_warnings: &mut Posts,
) -> Result<Result<Posts>> {
    let refused = |outputs: &mut ReportOutputs<'_>,
                   done: &mut SearchedBatches,
                   warnings: &[Posts],
                   error: anyhow::Error|
     -> Result<Result<Posts>> {
        reports.write_before_refusal(outputs, std::mem::take(done), warnings)?;
        Err(error)
    };
    let aligned = super::super::database::drop_unaligned(database, &mut batch.hits);
    let earlier = crate::algorithm::common::database::EarlierUtf8::of_batch(
        start,
        batch.fetched_utf8,
        aligned,
    );
    let ordered = batch.hits.as_slice();
    let read = super::super::database::read_titles(
        database,
        ordered,
        start,
        earlier,
        &mut reports.titles.borrow_mut(),
    );
    // NCBI's reads of the titles where it makes the batch's Seq-aligns: each run of HSPs
    // of one query and subject is one Seq-align set's subject, in `read_titles`' order.
    let aligned = || {
        let mut previous = None;
        ordered.iter().filter_map(move |hsp| {
            let key = (hsp.hit.q_idx, hsp.hit.s_idx);
            (previous.replace(key) != Some(key)).then_some(hsp.hit.s_idx)
        })
    };
    match read {
        // NCBI's warning of its first read of a UTF8String header follows the batch's
        // reader messages and request posts (`warnings[start]`), before its prefetch.
        Ok(read) => {
            let utf8 = crate::algorithm::common::database::Utf8Read::post_of(
                read.as_ref(),
                &database.db,
                Some(args.app().ncbi_name()),
            );
            if let Some(posts) = &utf8 {
                warnings[start].append(posts);
                batch_warnings.append(posts);
            }
            // NCBI's posts of the titles that the batch's Seq-aligns read, then those of its
            // prefetch's loads, except in the batch's own posts, which its failure writes: a stop
            // of the prefetch comes before every load that posts (`shared::TitlePosts`; LOSAT's
            // refusal where NCBI crashes at a load takes them as a stop does), the failures before
            // it before any load, and a failed read of a reported sequence after the loads
            // (`run_batch_loop`).
            // Whether the batch posted it on the diagnostics (not for the archive alone).
            let utf8_posted = utf8.as_ref().is_some_and(Posts::has_text);
            let titled = match database.batch_title_parts(aligned(), utf8_posted, title_prefetch) {
                Ok(titled) => titled,
                Err(error) => return refused(outputs, done, warnings, error),
            };
            warnings[start].append(&titled.seq_aligns);
            batch_warnings.append(&titled.seq_aligns);
            if let Ok(loads) = &titled.loads {
                warnings[start].append(loads);
            }
            Ok(titled.loads)
        }
        Err(error) => {
            use crate::blastinput::app::ErrorAfterBatchReports;
            match ErrorAfterBatchReports::after_seq_aligns(error, aligned())
                .downcast::<ErrorAfterBatchReports>()
            {
                Ok(failure) => {
                    // NCBI's warning of its first read of a UTF8String header, then the
                    // posts of the titles that the Seq-aligns read before the failure.
                    let utf8 = crate::algorithm::common::database::Utf8Read::post_of(
                        failure.utf8.as_ref(),
                        &database.db,
                        Some(args.app().ncbi_name()),
                    );
                    let titled = match failure.title_posts(
                        &database.db,
                        utf8.as_ref().is_some_and(Posts::has_text),
                        args.app().name(),
                    ) {
                        Ok(titled) => titled,
                        Err(error) => return refused(outputs, done, warnings, error),
                    };
                    reports.write_before_failed_batch(outputs, std::mem::take(done), warnings)?;
                    batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                    for posts in utf8.iter().chain([&titled]) {
                        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                    }
                    Err(failure.error)
                }
                Err(error) => refused(outputs, done, warnings, error),
            }
        }
    }
}

/// The posts of the loads of a batch whose read of a reported sequence fails (`loads`,
/// `read_batch_titles`; the read is placed at NCBI's fetch before the batch's reports,
/// `BlastFormatter_PreFetchSequenceData`): NCBI's prefetch makes its loads before it reads the
/// sequences (`LoadSequencesToScope`), so their posts come before NCBI's error, after the
/// batch's own. LOSAT's refusal of those loads comes first, as before the prefetch's own refusal
/// (`run_batch_loop`'s `prefetch_failed!`), after the reports of the batches before (`done`). A
/// part of `run_batch_loop`, whose length the function size limit caps.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:755-772
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1111-1113
#[cold]
#[inline(never)]
fn read_failure_loads(
    reports: &BatchReports<'_>,
    outputs: &mut ReportOutputs<'_>,
    done: &mut SearchedBatches,
    warnings: &[Posts],
    loads: Result<Posts>,
) -> Result<Posts> {
    loads.or_else(|refusal| {
        reports.write_before_refusal(outputs, std::mem::take(done), warnings)?;
        Err(refusal)
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-313
/// The posts of the search start of a batch taken by `run_batch_loop` (`taken`): the search's first
/// request of the database's OIDs, NCBI's lines of the alias files' id lists where it builds the
/// OID list there (the run's first batch NCBI searches, `TblastxBatch::searched`; a failed one
/// where its search made the request, `common::database::failed_search_posts`: `search_query_batch`
/// marks it after the set-up, whose failures come without them, NCBI 2.17.0 probe `tx.nsh` of line
/// DBID dlz-alias-sl; none after; `common::database::batch_search_start`). A database whose
/// sequences could not be read (`Subjects::Unreadable`) has them where its batch fails at the
/// search's read (`SubjectsUnreadable`: a sequence file that cannot be opened, after the request),
/// not where the setup's read of OID 0's length fails it (`first_oid_read_fails`, before the
/// request), nor at a setup check before (NCBI 2.17.0, probes of line DBID dlz-alias-sl). None
/// without a database.
fn batch_search_start(subjects: &RunSubjects<'_>, taken: &Result<TblastxBatch>) -> Posts {
    use crate::algorithm::common::database::{batch_search_start, failed_search_posts};
    let db = match (subjects.subjects, &subjects.shown) {
        (Subjects::Unreadable, ShownSubjects::Database { database, .. }) => {
            let reached = (taken.as_ref().err()).is_some_and(|error| {
                error.is::<SubjectsUnreadable>() && !database.first_oid_read_fails()
            });
            if !reached {
                return Posts::new();
            }
            database.db.set_up_search_oid_list();
            Some(&database.db)
        }
        (other, _) => other.seqdb(),
    };
    match (db, taken) {
        (None, _) => Posts::new(),
        (Some(db), Ok(batch)) => batch_search_start(db, batch.searched),
        (Some(db), Err(_)) => failed_search_posts(db),
    }
}

/// Whether what NCBI wrote before the messages of the batch that starts at the input record
/// `input_start` is written when `run_batch_loop` comes to the batch's search: for the first batch
/// the prologs, unless an XML2 or JSON document's comes with the first report; for a later batch
/// the reports of the batches before.
fn written_before_batch(
    input_start: usize,
    reports: &BatchReports<'_>,
    outputs: &ReportOutputs<'_>,
) -> bool {
    match input_start {
        0 => !outputs.formats.iter().any(|format| {
            matches!(
                report::output_format(format.outfmt),
                report::TblastxOutputFormat::Xml2(_)
            )
        }),
        _ => reports.writes.get() == report_stream::Writes::Each,
    }
}

/// Writes the search start's posts of a batch (`batch_search_start`) after the wait for its search
/// (`taken`), before the search's errors: at once where what came before the batch's messages is
/// written (`written_before`); else with the messages in `warnings`, the posts written before the
/// batch's first report, and with the batch's own (`batch_warnings`), which a failure of the batch
/// writes before its error (the Seq-aligns' posts' rule, `read_batch_titles`).
fn place_search_start(
    subjects: &RunSubjects<'_>,
    taken: &Result<TblastxBatch>,
    written_before: bool,
    (warnings, batch_warnings): (&mut Posts, &mut Posts),
    args: &TblastxArgs,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let search_start = batch_search_start(subjects, taken);
    if written_before {
        search_start.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    } else {
        warnings.append(&search_start);
        batch_warnings.append(&search_start);
    }
    Ok(())
}

/// Reads the reported sequences (or their lengths alone when no report reads letters) of one
/// TBLASTX database batch from `stream`: `Ok(None)` on success, `Ok(Some(err))` on a database
/// read error (written after earlier batches' reports and this batch's reader messages), `Err` on
/// a refusal.
fn read_batch_reported(
    stream: &crate::algorithm::common::x_db_stream::XDbStream<'_>,
    ordered: &[TblastxHsp],
    reports: &BatchReports<'_>,
) -> Result<Option<crate::algorithm::common::database::PreliminaryReadError>> {
    let read = if reports.reads_letters {
        super::super::database::read_reported(stream, ordered, &mut reports.stores.borrow_mut())
    } else {
        super::super::database::read_reported_lengths(
            stream,
            ordered,
            &mut reports.lengths.borrow_mut(),
        )
    };
    let Err(error) = read else {
        return Ok(None);
    };
    match error
        .downcast::<XReadError>()
        .and_then(|XReadError(error)| {
            error.downcast::<crate::algorithm::common::database::PreliminaryReadError>()
        }) {
        Ok(read_error) => Ok(Some(read_error)),
        Err(error) => Err(error),
    }
}

/// The end of the loop's batch from the input record `input_start` on, of at most `batch_size`
/// letters, and whether it reached that size (`BatchCount::next_dusted_batch`, with the records read
/// against the run's scopes, as the reports of the batches before have them, `with_scope_asks`).
fn next_loop_batch(
    count: Option<&mut BatchCount>,
    query_runs: &QueryRuns<'_>,
    input_start: usize,
    batch_size: u32,
    (reports, subjects, orders): (
        &BatchReports<'_>,
        &ShownSubjects<'_>,
        &[crate::report::lookup_order::Lookups],
    ),
) -> (usize, bool) {
    with_scope_asks(reports, subjects, orders, |asks| {
        BatchCount::next_dusted_batch(
            reports.query_scopes.borrow_mut().as_mut(),
            count,
            &|record| query_runs.input_records[record].believed_shared(),
            (&query_runs.input.input_lengths, &query_runs.input.skipped),
            input_start,
            batch_size,
            asks,
        )
    })
}

/// What the reports of the formats `outputs` ask NCBI's scope, by format.
fn report_orders(
    args: &TblastxArgs,
    subjects: &ShownSubjects<'_>,
    outputs: &ReportOutputs<'_>,
) -> Vec<crate::report::lookup_order::Lookups> {
    crate::report::lookup_order::Lookups::of_call(
        outputs.formats.iter().map(|format| format.outfmt),
        crate::report::lookup_order::CallShape {
            subject: matches!(subjects, ShownSubjects::Fasta { .. }),
            iterative: false,
            archive_after_prefetch: false,
            sorted: args.formatting.report_sort().sorts_hits(),
        },
    )
}

/// `f` of what the run's scopes ask of the loop (`query_batch::DustAsks`), whose reports ask NCBI's
/// scope as `orders` tells; `None` without `-parse_deflines`. No DUST reads TBLASTX's queries
/// before their set-up.
fn with_scope_asks<R>(
    reports: &BatchReports<'_>,
    subjects: &ShownSubjects<'_>,
    orders: &[crate::report::lookup_order::Lookups],
    f: impl FnOnce(Option<&crate::blastinput::query_batch::DustAsks<'_>>) -> R,
) -> R {
    use crate::blastinput::query_batch::{give_loaded, DustAsks, EarlierQuery, ScopeSubjects};
    let args = reports.args;
    if !args.parse_deflines {
        return f(None);
    }
    f(Some(&DustAsks {
        masks: None,
        masks_wait: true,
        requested: args.strategy.is_some(),
        archive: false,
        earlier: &|records, masked| {
            let input = reports.query_runs.input_records;
            (records.iter())
                .map(|&record| EarlierQuery::of(input.get(record)?, masked))
                .collect()
        },
        subjects: match subjects {
            ShownSubjects::Fasta { records, x_stored } => ScopeSubjects {
                records,
                placements: reports.query_runs.subject_placements,
                stores: x_stored.map(|(stores, _)| stores),
                listed_by_others: reports.listing.finds_others(),
            },
            ShownSubjects::Database { .. } => ScopeSubjects::of(&[]),
        },
        id_scope: args.id_scope.as_deref(),
        orders,
        loaded: &|give| {
            give_loaded(&reports.titles.borrow(), &reports.seen.borrow(), None, give);
        },
    }))
}

/// Tells the run's scopes, where they follow the reports (`QueryScopes::tell_reports`: none does in
/// an ordinary run), what those of the batch of the searched queries `batch` ask, whose hits are
/// `ordered`: NCBI reads the later batches by it. The warnings that its scope writes meanwhile, or
/// LOSAT's refusal of the batch.
fn tell_batch_reports(
    reports: &BatchReports<'_>,
    subjects: &ShownSubjects<'_>,
    orders: &[crate::report::lookup_order::Lookups],
    batch: std::ops::Range<usize>,
    ordered: &[super::TblastxHsp],
) -> Result<Vec<u8>> {
    use crate::blastinput::query_batch::ToldLines;
    let mut scopes = reports.query_scopes.borrow_mut();
    let Some(scopes) = scopes.as_mut().filter(|scopes| scopes.follows_reports()) else {
        return Ok(Vec::new());
    };
    let args = reports.args;
    let mut hits = super::super::database::subject_hsps(ordered).peekable();
    let start = batch.start;
    let queries = batch.map(|query| {
        let mut subjects = Vec::new();
        while let Some(hsps) = hits.next_if(|hsps| start + hsps[0].hit.q_idx as usize == query) {
            subjects.push(hsps[0].hit.s_idx);
        }
        (query, subjects)
    });
    let lines = ToldLines {
        descriptions: args.report_counts.num_descriptions,
        alignments: args.report_counts.num_alignments,
        sorted: args.formatting.report_sort().sorts_hits(),
    };
    let titles = reports.titles.borrow();
    let database = matches!(subjects, ShownSubjects::Database { .. });
    let prefetch = (
        reports.prefetch_limit,
        super::super::database::seq_aligns_of(ordered),
    );
    let told = scopes.told_results(queries, database.then_some(&*titles), lines, prefetch);
    with_scope_asks(reports, subjects, orders, |asks| {
        asks.map_or_else(|| Ok(Vec::new()), |asks| scopes.tell_reports(asks, &[told]))
    })
}

/// The batch loop of `run_in_pool`: reads the batches, checks them, takes each one's search
/// result from `take` (or searches it with `search_records`: the set-up of a refused batch, NCBI's
/// view of a batch, `BatchReports::note_repeats`), and writes the reports: each batch's when
/// the loop takes it with `stream` (`report_stream`), else all of them after the loop.
#[allow(clippy::too_many_arguments)]
fn run_batch_loop(
    args: &TblastxArgs,
    query_runs: &QueryRuns<'_>,
    reading: QueryReading,
    subjects: &RunSubjects<'_>,
    mut stores_error: Option<anyhow::Error>,
    outputs: &mut ReportOutputs<'_>,
    mut sizes: LoopBatchSizes,
    reports: &BatchReports<'_>,
    stream: bool,
    take: &mut dyn FnMut(std::ops::Range<usize>) -> Result<TblastxBatch>,
    search_records: &dyn Fn(&[FastaRecord], bool) -> Result<TblastxBatch>,
) -> Result<()> {
    let query_records = query_runs.records;
    let input = query_runs.input;
    let mut done = SearchedBatches::default();
    // The posts written before each query's report (`QueryWarnings`).
    let mut warnings: Vec<Posts> = vec![Posts::new(); query_records.len()];
    // Under `-parse_deflines`, the scopes of the batches' queries (`QueryScopes`), added as the
    // loop reads the batches; a batch's refusal comes after the reports of the batches before.
    // With outfmt 5 against a database, every query's ids from the start (`with_whole_run_of`).
    let query_scopes = &reports.query_scopes;
    *query_scopes.borrow_mut() = tblastx_query_scopes(
        args,
        query_runs,
        &subjects.shown,
        outputs,
        reports.xml_matrix_failure(outputs),
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1431-1452
    // A structured format (outfmt 5, 8, 9, 12) writes none of a query's own warnings
    // (`ReportFormat::writes_query_warnings`; outfmt 5 puts them in the Iteration's message,
    // `blast_xml`); the warnings go with the first written format where it writes them, and are
    // also kept for the later formats that write them, each to the caller's receiver of its own,
    // where the caller takes them (`Posts::later`, `ReportOutputs::later_warnings`).
    let result_warnings = outputs.first_writes_query_warnings();
    let keeps_later = outputs.keeps_later_query_warnings();
    // Whether the batches' prefetch of a `-db` search writes the taxonomy database's messages
    // with the query warnings: the first format is outfmt 0, 5, 6 or 7, or with
    // `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 or 12 (`TblastxOutputFormat::prefetches_subjects`;
    // see the batch's prefetch below).
    let prefetch_limit = reports.prefetch_limit;
    let prefetches = outputs.formats.first().is_some_and(|format| {
        report::output_format(format.outfmt).prefetches_subjects(prefetch_limit)
    });
    // The first format, whose prefetch each batch asks (`database::prefetch_format`).
    let prefetch_format = super::super::database::prefetch_format(&outputs.formats);
    // Whether a batch's prefetch loads the subjects where LOSAT writes the title reads.
    let title_prefetch =
        super::super::database::titles_prefetched(&outputs.formats, prefetch_limit);
    // The query records that NCBI's scope holds at the prefetch of the batch of the input records
    // `input` (`shared::PrefetchQueries`, made only where the batch stops): those that NCBI's
    // reader added for the batch (the records that `-query_loc` drops included, numbered in the
    // run, `FastaRecord::local_id`), and in outfmt 5, whose scope the formatter keeps
    // (`ResetScopeHistory`, cited at `shared::stop_lookup_unsure`), those of the batches before.
    let xml_scope = crate::blastinput::query_batch::outfmts_have_xml(
        outputs.formats.iter().map(|format| format.outfmt),
    );
    let batch_scope = |input: std::ops::Range<usize>| {
        let input = if xml_scope { 0..input.end } else { input };
        crate::blastinput::query_batch::index_of_shown_records(&query_runs.input_records[input])
    };
    // Whether the first format writes the texts of the subjects that a query's report reads one
    // by one where it reads each (`ReportFormat::places_subject_reads`).
    let first_report = outputs
        .formats
        .first()
        .and_then(crate::api::local_blast::FormatOutput::report_format);
    let places_reads =
        first_report.is_some_and(crate::blastinput::app::ReportFormat::places_subject_reads);
    // The pairwise reports (outfmt 0 to 4) read the subjects that they show as their writers read
    // them (for the loads); the first format places the texts in the order of its reads.
    let pairwise = super::super::database::pairwise_reading(
        &outputs.formats,
        args.formatting.report_sort(),
        args.report_counts,
    );
    let pairwise_first = first_report
        .and_then(crate::report::pairwise::PairwiseView::of)
        .is_some();
    // Where a query's report of a batch whose prefetch is off ends the run at a subject whose
    // load throws, no report and no batch's prefetch after it loads anything
    // (`database::report_loads`).
    let run_loads = crate::report::db_subject::RunLoads::new(super::super::database::after_throw(
        outputs.formats.iter().map(|format| format.outfmt),
        outputs.other_outfmts,
        args.html_links.is_some(),
    ));
    // Whether the reports write the same where every load of a subject with a positive taxid throws
    // (`db_subject::unchanged_by_load_throws`).
    let reports_unchanged_by_load_throws =
        crate::report::db_subject::unchanged_by_load_throws_outfmts(
            outputs.formats.iter().map(|format| format.outfmt),
            crate::blastinput::app::Program::Tblastx,
            crate::report::archive::options::RequestKind::Tblastx,
        );
    let (query_code, db_code) = (
        crate::utils::genetic_code::GeneticCode::from_id(args.query_gencode),
        crate::utils::genetic_code::GeneticCode::from_id(args.db_gencode),
    );
    // A custom tabular report with a plural name looks every taxid of its rows up, taxid 0 too,
    // and the XML2 and JSON `Hit`s each taxid that is not 0, which the prefetch does not: the rows
    // of a batch with hits may open the taxonomy database before a later batch's prefetch
    // (`shared::RowLookups`).
    let row_lookups = crate::algorithm::common::database::RowLookups::of_first_format(
        outputs
            .formats
            .first()
            .and_then(crate::api::local_blast::FormatOutput::report_format),
        outputs.formats.first().is_some_and(|format| {
            matches!(
                report::output_format(format.outfmt),
                report::TblastxOutputFormat::CustomTabular(spec) if spec.looks_up_every_taxid()
            )
        }),
    );
    // Which rows of the first format's report read the subjects' Bioseqs (`first_format_rows`).
    let rows = first_format_rows(outputs);
    // Where the run's BLAST XML family formats fail for a matrix name that NCBI's XML does not
    // know (`BatchReports::xml_matrix_failure`; `None` for a name it knows).
    let xml_matrix_failure = reports.xml_matrix_failure(outputs);
    // The search strategy's requests of the batches (`-export_search_strategy`), with every
    // `-subject` record.
    let requests = args.strategy.as_ref().map(|_| {
        super::super::archive::requests(
            match &subjects.shown {
                ShownSubjects::Fasta { records, .. } => Some(*records),
                ShownSubjects::Database { .. } => None,
            },
            args.lcase_masking,
        )
    });
    // A batch is read from the input records (`input_start..input_end`); its searched
    // queries are `start..end` (all of them without `-query_loc`). A batch size counts the
    // whole records, and a record whose range starts past its end is skipped
    // (`next_ranged_batch`).
    let mut reading = reading;
    // The `-subject` records' parsed ids where the run's scope finds one as a query
    // (`resolve_subject_finds`, line RG-XT item X7-6).
    let parsed_records = std::cell::OnceCell::new();
    // Whether what ended the reading after the records (`reading`) has come.
    let mut reading_ended = false;
    let mut input_start = 0;
    // What the reports ask NCBI's scope, and the warnings that it wrote in those of the batch before.
    let orders = report_orders(args, &subjects.shown, outputs);
    let mut asked_warnings = Vec::new();
    // NCBI's reader's count of the records into the batches (`BatchCount`).
    let mut count =
        BatchCount::of(query_scopes.borrow().as_ref()).map(|count| count.with_sizes(&sizes));
    // The reader is at the end of its input after the last record, unless an `eEOF` or an
    // error ends the reading there; that comes in the batch being read when the records
    // run out before the batch reaches its size, and otherwise in a batch of its own.
    while input_start < input.input_lengths.len()
        || (reading.reads_past_records() && !reading_ended)
    {
        let (input_end, reached_size) = next_loop_batch(
            count.as_mut(),
            query_runs,
            input_start,
            sizes.current(),
            (reports, &subjects.shown, &orders),
        );
        let std::ops::Range { start, end } = input.searched_in(input_start..input_end);
        let reading_ends_here =
            input_end == input.input_lengths.len() && !reached_size && reading.reads_past_records();
        // `CFastaReader` writes its messages about a batch's queries (their lines and
        // titles) when it reads them, after the report of the batch before: before the
        // report of the batch's first query (`QueryWarnings`). Skipped records are read too.
        // NCBI's posts of the bytes replaced in the batch's search strategy request follow them
        // (below), so every error of the batch writes both.
        let batch_input = &query_runs.input_records[input_start..input_end];
        if let ShownSubjects::Fasta { records, .. } = &subjects.shown {
            let believed = records.iter().map(FastaRecord::believed);
            (reports.listing).read_first_batch(believed, batch_input, args.app().name())?;
        }
        let read_warnings = (batch_input.iter()).flat_map(|record| record.warnings.iter().copied());
        asked_warnings.extend(read_warnings);
        let mut batch_warnings = Posts::of_lines(std::mem::take(&mut asked_warnings));
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-152
        // An `eEOF` ends the batch with the records read so far. A reader error (or LOSAT's
        // rejection of a Seq-id line) stops the run while the batch is read: after the
        // reports of the batches before (without the epilog) and the messages of the
        // batch's records, which are neither searched nor reported.
        if reading_ends_here {
            reading_ended = true;
            if let QueryReading::Error {
                error,
                warnings: error_warnings,
            } = std::mem::replace(&mut reading, QueryReading::End)
            {
                reports.write_before_failed_batch(outputs, done, &warnings)?;
                batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                outputs.diagnostics.write_all(&error_warnings)?;
                return Err(error.into_app_error());
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:378-380
        // A batch without a query (a batch of skipped records only with `-query_loc`, or a
        // batch that an `eEOF` ends before its first record; a size of 0 ends the run before
        // the loop, `search_after_formatter`) fails after the reports of the batches before
        // (without the epilog), when NCBI has read that batch (its records' messages).
        if start == end {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(crate::blastinput::app::engine_error(
                "Empty CBlastQueryVector",
            ));
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:178-181
        // LOSAT's refusal of two queries of the batch's scope with one id, in the one form of every
        // program (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20): with
        // `-export_search_strategy` before the batch's request, which NCBI writes with the earlier
        // record's letters for the repeated id (no request of the batch is written), but for a
        // batch whose set-up NCBI fails after that request (`QueryScopes::view_failing_batch`: the
        // request holds the views of its repeats, then the set-up's error comes); else after the
        // batch's checks before its set-up (the query splitter's environment, queries without
        // letters, the matrix name), where NCBI's error of the batch's set-up, or the set-up of the
        // batch's records that are first in the scope gives NCBI's error of the subjects, or the
        // refusal comes, before the search. The stop is written in the form the Owner chose for
        // TBLASTX's X2c refusal (Q-X2c, 2026-11-16; here by drop-in survey DECISIONS 44, the
        // Owner's 2026-11-03 (b): no check before the search, extended to TBLASTX,
        // Owner-delegated, by line RG series D's D-SO-5): after the reports of the batches before
        // (for the first batch, the prologs) and the messages of the batch's records. (Round 4
        // refused after the search, and wrote the
        // batch's request.)
        let (mut scope_refusal, viewed) =
            with_scope_asks(reports, &subjects.shown, &orders, |asks| {
                add_batch_to_scopes(
                    query_scopes,
                    &query_runs.input_records[input_start..input_end],
                    &input.skipped[input_start..input_end],
                    start,
                    (args.strategy.is_some(), count.as_mut()),
                    asks,
                )
            });
        // The `-subject` records that the run's scope finds as a query with other contents, once
        // the batch's records joined it (line RG-XT item X7-6): LOSAT's refusal of one comes where
        // the read's refusal of such a record came, after the reports of the batches before and
        // the messages of the batch's records.
        let subject_finds = match resolve_subject_finds(
            args,
            &subjects.shown,
            &mut outputs.formats,
            reports,
            (query_runs.input_records, start),
            &parsed_records,
        ) {
            Ok(finds) => {
                reports.note_archived(&finds);
                finds
            }
            Err(refusal) => {
                reports.write_before_failed_batch(outputs, done, &warnings)?;
                batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                return Err(refusal);
            }
        };
        // NCBI's view of the run's queries, from the batch that holds the first query that NCBI
        // reads past its earlier record (`BatchReports::note_repeats`).
        let repeat_views = reports.note_repeats(start..end);
        let query_records = repeat_views.as_deref().unwrap_or(query_records);
        if let Some(refusal) = scope_refusal.take_if(|_| args.strategy.is_some() && !viewed) {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(refusal);
        }
        // The batch's search strategy request (`-export_search_strategy`): once its query factory
        // is made, before its set-up and search, so every error of the batch from here on follows
        // it (the file is apart from the reports). Its `EffectiveSearchSpace` option is the one
        // the batch before left (`note_searched` below). NCBI's posts of the bytes replaced in it
        // follow the reader's messages of the batch (`batch_warnings`).
        if let (Some(strategy), Some(requests)) = (args.strategy.as_ref(), requests.as_ref()) {
            requests.write(
                strategy,
                start,
                &query_records[start..end],
                input.placements.get(start),
            )?;
            batch_warnings.append(&strategy.take_all_posts());
        }
        // The errors of the batch before its queries' set-up (`batch_error_before_setup`).
        if let Some(error) = batch_error_before_setup(input_start, scope_refusal.as_ref()) {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(error);
        }
        let batch_queries = &query_records[start..end];
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1013-1025
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:923-929
        // A query's contexts are its six frames, of length 0 (invalid,
        // `s_QueryInfo_SetContext`) below one codon. A query without letters
        // (`Sequence contains no data`, blast_setup.hpp:190-198) gets a message and its
        // contexts are invalidated; a query of one or two letters gets none. A batch whose
        // queries all lack a valid context stops NCBI only when one of them has a message:
        // one message per query without letters (`GetMessage` puts the severity first),
        // after the reports of the batches before (`CATCH_ALL`: `BLAST engine error: `,
        // exit 3). Any other batch is set up.
        let no_data_queries = batch_queries
            .iter()
            .filter(|record| record.seq().is_empty())
            .count();
        if no_data_queries > 0
            && batch_queries
                .iter()
                .all(|record| record.seq().len() < CODON_LENGTH)
        {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(crate::report::query_warnings::each_query_error(
                NO_DATA_MESSAGE.as_bytes(),
                no_data_queries,
            )
            .into());
        }
        // The error of the batch's `-matrix` (`batch_matrix_error`), where NCBI makes the score block.
        let matrix_error = batch_matrix_error(
            args,
            query_records,
            start..end,
            query_scopes.borrow().as_ref(),
        );
        if let Some(error) = matrix_error {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(error);
        }
        // The batch of LOSAT's refusal (`scope_refusal` above): NCBI's error of the set-up of its
        // records that are first in the scope (`search_records`, which ends before the search; the
        // database's kept read error where its sequences could not be read, as `take` fails such a
        // batch below), else the batch's search where that set-up passes and the run's XML failure
        // for its matrix name takes the refusal (`ScopeRefusal::xml_takes`; the failure comes
        // below), else the refusal.
        if let Some(refusal) = scope_refusal.take() {
            use crate::blastinput::query_batch::BatchSetUp;
            let refused = crate::blastinput::query_batch::refused_batch_error(
                refusal,
                false,
                |first| {
                    let records: Vec<FastaRecord> = (start..end)
                        .filter(|&query| first[input.ordinal(query) - input_start])
                        .map(|query| query_records[query].clone())
                        .collect();
                    match search_records(&records, true) {
                        Ok(batch) if batch.searched => BatchSetUp::Searched,
                        // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
                        // None of the given records has a valid context (review 2 B1/B2): whether
                        // the subjects pass the checks of a batch with one (`subject_setup_checks`).
                        Ok(_) => BatchSetUp::NoValidContext {
                            subjects_pass: subject_setup_checks(
                                subjects.subjects,
                                &subjects.numbers,
                                args.app().name(),
                            )
                            .is_ok(),
                        },
                        Err(error) if error.is::<SubjectsUnreadable>() => stores_error
                            .take()
                            .and_then(|error| {
                                error
                                    .downcast::<crate::algorithm::common::database::PreliminaryReadError>()
                                    .ok()
                            })
                            .map(|read_error| {
                                crate::blastinput::app::engine_error(read_error.as_bytes())
                            })
                            .into(),
                        Err(error) => error
                            .downcast::<ErrorAfterBatchReports>()
                            .ok()
                            .map(|failure| failure.error)
                            .into(),
                    }
                },
            );
            if let Err(error) = refused {
                reports.write_before_failed_batch(outputs, done, &warnings)?;
                batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                return Err(error);
            }
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:178-194
        // The batch's search follows (or its search ahead is taken, in the batch order): where
        // what NCBI wrote before the batch's messages is written (for the first batch the prologs,
        // unless an XML2 or JSON document's comes with the first report; for a later batch the
        // reports of the batches before, written as the loop takes each batch,
        // `report_stream::Writes::Each`), what NCBI wrote before the search is made now, the
        // batch's messages and its search strategy request with them (`ostream::before_wait`).
        // Else they come before the batch's first report, after what comes before them.
        let written_before = written_before_batch(input_start, reports, outputs);
        if written_before {
            crate::report::ostream::before_wait(
                &std::mem::take(&mut batch_warnings),
                &mut *outputs.diagnostics,
                args.archive.as_ref(),
            )?;
        } else {
            warnings[start].append(&batch_warnings);
        }
        let taken = match repeat_views {
            Some(_) => search_records(batch_queries, false),
            None => take(start..end),
        };
        place_search_start(
            subjects,
            &taken,
            written_before,
            (&mut warnings[start], &mut batch_warnings),
            args,
            outputs,
        )?;
        let mut batch = match taken {
            Ok(batch) => {
                // LOSAT_TIMING: the batch's block, kept in its result by a search of the pipe
                // (LOSAT_X_TBXPIPE), in the batch order.
                for line in &batch.x_timing {
                    crate::report::ostream::diag_line!("{line}");
                }
                // The batch's set-up has written its `EffectiveSearchSpace` option, which the next
                // batch's search strategy request holds.
                if let Some(strategy) = args.strategy.as_ref() {
                    strategy.note_searched(
                        start..end,
                        super::super::archive::batch_searched_space(
                            batch.searched,
                            &batch.queries[0],
                        ),
                    )?;
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:298-300
                // BLASTN's application sizes the next batch from the batch's successful initial
                // extensions after its search (`LoopBatchSizes::searched`); a caller that sizes
                // the batches itself takes them (`api::run_batches`).
                let extensions = batch.good_init_extends as u32 as i32;
                sizes.searched(extensions);
                if let Some(observer) = outputs.observer.as_deref_mut() {
                    observer.batch_extensions(extensions);
                }
                batch
            }
            Err(error) if error.is::<SubjectsUnreadable>() || error.is::<XReadError>() => {
                // NCBI's read error or LOSAT's refusal of an unreadable database
                // (`unreadable_batch_error`): after the batches before and the batch's messages.
                let error = unreadable_batch_error(error, &mut stores_error);
                reports.write_before_failed_batch(outputs, done, &warnings)?;
                batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                return Err(error);
            }
            Err(error) => match error.downcast::<ErrorAfterBatchReports>() {
                // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:203-209
                // The reports of the batches before are written (for the first batch, the
                // outfmt 0 prolog), then the messages of the failing batch's records (read
                // before its search), then the error, which skips `PrintEpilog`.
                Ok(ErrorAfterBatchReports { error, .. }) => {
                    reports.write_before_failed_batch(outputs, done, &warnings)?;
                    batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                    return Err(error);
                }
                // LOSAT's other refusals of the batch's search: after the reports of the batches
                // before (`write_before_refusal`).
                Err(error) => {
                    reports.write_before_refusal(outputs, done, &warnings)?;
                    return Err(error);
                }
            },
        };
        // LOSAT's refusals that the batch meets from here to its reports (the titles' posts, the
        // ids of the queries, the reported sequences' reads, the prefetch, the reports' loads and
        // texts): after the reports of the batches before (`write_before_refusal`), as the report
        // call of the batch refuses where the loop writes each batch's reports (`report_stream`).
        macro_rules! refused {
            ($result:expr) => {{
                let result = $result;
                match result {
                    Ok(value) => value,
                    Err(error) => {
                        reports.write_before_refusal(outputs, done, &warnings)?;
                        return Err(error);
                    }
                }
            }};
        }
        // `-db`: the definition lines of the batch's reported sequences and NCBI's posts of their
        // reads (`read_batch_titles`). The taxonomy database's messages of each query's own
        // fetches, where the batch's prefetch is off (below), by query of the batch.
        let mut query_fetches: Vec<Vec<u8>> = Vec::new();
        let mut title_loads = Ok(Posts::default());
        if let ShownSubjects::Database { database, .. } = &subjects.shown {
            title_loads = read_batch_titles(
                args,
                database,
                (&mut batch, start, title_prefetch),
                reports,
                outputs,
                &mut done,
                &mut warnings,
                &mut batch_warnings,
            )?;
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-202
        // The prefetch before the batch's reports reads `PRE_FETCH_SEQS_LIMIT` before it reads any
        // sequence, after the batch's search (a database's titles are read in its traceback,
        // above): a value that NCBI cannot convert stops the first batch here, after the
        // messages of its records and before its query warnings
        // (`app::check_prefetch_environment`).
        if let Err(error) =
            crate::blastinput::app::check_prefetch_environment(outputs.only_archive())
        {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            return Err(error);
        }
        // The batch's reported sequences that the run's scope finds as a query, `-subject` records
        // (line RG-XT item X7-6; none in an ordinary run) or a database's (`check_batch_found`):
        // the refusals made now (`-parse_deflines` ids, `qseq` past the found query) come after
        // the reports of the batches before (`refused!`, D-SO-5); a generated id's is held until
        // after the batch's prefetch (`found_refusal`, below).
        let found_refusal = refused!(check_batch_found(
            (&subjects.shown, &mut outputs.formats, reports),
            (&subject_finds, &parsed_records),
            (start, end, query_records),
            (query_runs, input_start..input_end, xml_scope),
            &batch_scope,
            (batch.hits.as_slice(), prefetch_format),
        ));
        asked_warnings = refused!(tell_batch_reports(
            reports,
            &subjects.shown,
            &orders,
            start..end,
            batch.hits.as_slice(),
        ));
        if let ShownSubjects::Database { database, .. } = &subjects.shown {
            let ordered = batch.hits.as_slice();
            // The sequences that the batch reports, read once each where NCBI fetches them before
            // the batch's reports (`BlastFormatter_PreFetchSequenceData`, below), when a report
            // reads their letters, else their lengths alone (the index and the last byte of each):
            // with the reports of each batch (`report_stream`) they go after
            // them, else they stay to the reports after the loop, as the titles do. A read that
            // fails fails this batch as a read of its search does (above).
            if let ShownSubjects::Database {
                stream: Some(stream),
                ..
            } = &subjects.shown
            {
                if let Some(read_error) = refused!(read_batch_reported(stream, ordered, reports)) {
                    // After the posts of the batch's loads, or with their refusal.
                    let loads =
                        read_failure_loads(reports, outputs, &mut done, &warnings, title_loads)?;
                    batch_warnings.append(&loads);
                    reports.write_before_failed_batch(outputs, done, &warnings)?;
                    batch_warnings.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                    return Err(crate::blastinput::app::engine_error(read_error.as_bytes()));
                }
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-205
            // Before the reports of a batch NCBI fetches every subject that the batch reports
            // (the sequences of `ordered`), and with `taxdb.bti` on the search path the taxonomy
            // database writes its messages there (`database::prefetch_messages`: the texts of
            // opening it at the run's first lookup, a volume's lookup of a taxid once per run):
            // after the reader's messages of the batch and before the warnings of its first
            // query, which are added below. They go with the warnings, where the first format is
            // outfmt 0, 5, 6 or 7, or with `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 or 12, which write
            // the reader's messages only (`prefetches`), so every writer of the reports writes them
            // there (the reports after the loop, the error paths that write the reports of the
            // batches before). Without `taxdb.bti` nothing is read. A refusal (a taxonomy
            // database or a taxid that LOSAT cannot read as NCBI does) comes after the reports of
            // the batches before (`BatchReports::write_before_refusal`), as the refusals of the
            // titles above and XML2's lookups (`read_taxids`) do; one where NCBI crashes fails
            // the batch (below).
            // Where the prefetch fails at a subject with parsed Seq-ids, NCBI writes its warning
            // after those messages (`database::batch_prefetch`), with or without `taxdb.bti`.
            let taxdb_found = database.taxdb_found();
            // A lookup that fails on a file stops the run in the prefetch (`shared::batch_prefetch`),
            // and a load where NCBI crashes in the batch's loads (`shared::batch_loads_error`): after
            // the reports of the batches before and this batch's reader messages.
            macro_rules! prefetch_failed {
                ($error:expr) => {{
                    match $error.downcast::<crate::blastinput::app::ErrorAfterBatchReports>() {
                        Ok(failure) => {
                            reports.write_before_failed_batch(outputs, done, &warnings)?;
                            batch_warnings
                                .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                            return Err(failure.error);
                        }
                        // LOSAT's refusal of the batch's loads (`read_batch_titles`) first.
                        Err(error) => {
                            reports.write_before_refusal(outputs, done, &warnings)?;
                            return Err(title_loads.err().unwrap_or(error));
                        }
                    }
                }};
            }
            if prefetches && !run_loads.ended() && (taxdb_found || database.parsed_seqids()) {
                if let Err(error) = (|| -> Result<()> {
                    // The batch's Seq-aligns (`database::seq_aligns_of`).
                    let seq_aligns = super::super::database::seq_aligns_of(ordered);
                    // Where `PRE_FETCH_SEQS_LIMIT` turns the batch's prefetch off
                    // (`shared::prefetch_off`), each query's report fetches the subjects it shows,
                    // after the query's own warnings (`query_fetches`, added after them below), where
                    // the first format's rows read their Bioseqs (`rows`; for `nident` alone the rows
                    // of HSPs with the engine's identities, counted from the batch's stores, which a
                    // report with `nident` reads above). NCBI looks the taxonomy up only where it
                    // fetches a subject: in such a report, or in the prefetch of a batch with
                    // Seq-aligns (one without them loads no id, `BlastFormatter_PreFetchSequenceData`).
                    // The run's refusal of NCBI's taxonomy cache (`shared::TaxdbRun::cache_collision`)
                    // is asked only there, in the batch that fetches: after the reports of the
                    // batches before (the end of this block, `prefetch_failed!`,
                    // `BatchReports::write_before_refusal`).
                    // The reports load the batch's subjects one by one where its prefetch is off or
                    // fails at a subject whose lookup throws on the id (the one answer,
                    // `shared::BatchPrefetch::loads_one_by_one`): after such a prefetch, its posts,
                    // then the texts of the reads of the loads that it did not make (review 1 of line
                    // DBID pf7, H1). Its queries are the run's from `start` (finds: `finding`).
                    let batch_read = super::super::database::batches_prefetch(
                        prefetch_format,
                        (
                            ordered,
                            &reports.titles.borrow(),
                            reports.seen.borrow().numbered_from(start),
                        ),
                        end - start,
                        &[],
                    )
                    // Numbered by the batch's first query in the run, as the walk names it
                    // (`database::walk`'s base; RG-D pf-batch D3).
                    .report_read(0, start);
                    if !prefetch_off(prefetch_format, seq_aligns) && !ordered.is_empty() {
                        // Outfmt 5 first: whether NCBI's XML stream cut a report of the batches
                        // before (`shared::XmlCuts`), asked only where the batch's prefetch stops, by
                        // the record of their loads (`LoadedBefore`: a cut report loads nothing) and
                        // the texts that the cut reports left (`shared::XmlReportsBefore`).
                        // The record that the report shows (`query_batch::xml_shown_of`).
                        let shown_scopes = query_scopes.borrow();
                        let xml_cut = |query: usize| {
                            crate::algorithm::common::database::XmlCuts::record_cut(
                                query_records,
                                shown_scopes.as_ref().map(|s| s.numbered_from(0)),
                                query,
                            )
                        };
                        let reads = reports.reads.borrow();
                        // The posts before each query's report: those of the prefetch of the batch
                        // it begins (`warnings`, the batches before this one).
                        let prefetched = |query: usize| warnings.get(query);
                        let xml_cuts = crate::algorithm::common::database::XmlCuts::of(
                            first_report == Some(crate::blastinput::app::ReportFormat::Xml),
                            &xml_cut,
                        );
                        let xml_before = xml_cuts.reports_before(&reads, &prefetched);
                        let scope = || batch_scope(input_start..input_end);
                        // A subject that the batch's scope finds as a query
                        // (`report::query_bioseq::FoundShown`, by the run's searched query) is
                        // neither looked up nor loaded by its prefetch.
                        let seen = reports.seen.borrow();
                        let queries = PrefetchQueries::new(start, batch_read.batch, &scope)
                            .after_xml_reports(xml_before.as_ref())
                            .where_reports_unchanged_by_load_throws(
                                reports_unchanged_by_load_throws,
                            )
                            .finding(seen.numbered_from(0), start..end);
                        let prefetch = super::super::database::batch_prefetch(
                            (database, &run_loads),
                            super::super::database::LoadedBefore {
                                hits: &done.hits,
                                spans: &done.spans,
                                format: prefetch_format,
                                limit: reports.prefetch_limit,
                                rows,
                                cuts: xml_cuts,
                            },
                            ordered,
                            &reports.titles.borrow(),
                            &queries,
                        );
                        let messages = prefetch?;
                        // The rows of a batch whose reports load one by one open it with each
                        // query's reads (below); the row of a subject that the batch's scope
                        // finds as a query, which the prefetch left out, is the query's and
                        // looks nothing up.
                        if !batch_read.one_by_one {
                            super::super::database::open_for_rows(
                                database,
                                row_lookups,
                                ordered.iter().filter(|hsp| !queries.finds(hsp.hit.s_idx)),
                                &reports.titles.borrow(),
                            )?;
                        }
                        drop((reads, seen));
                        // The prefetch follows the first format: its posts are the first
                        // format's own (`Posts::first_format`).
                        warnings[start].first_format(&messages);
                    }
                    if batch_read.one_by_one {
                        // Without `taxdb.bti` the reports' fetches look nothing up, but a lookup that
                        // reads a UTF8String header posts a warning (`load_read_texts`).
                        if taxdb_found || database.db.scope_utf8_seen() {
                            debug_assert!(ordered.is_sorted_by_key(|hsp| hsp.hit.q_idx));
                            let stores = reports.stores.borrow();
                            for query in 0..(end - start) as u32 {
                                let from = ordered.partition_point(|hsp| hsp.hit.q_idx < query);
                                let to = ordered.partition_point(|hsp| hsp.hit.q_idx <= query);
                                let query_letters = query_records[start + query as usize].seq();
                                let identities = |hsp: &TblastxHsp| {
                                    super::super::database::hit_identities(
                                        &stores,
                                        hsp,
                                        query_letters,
                                        &query_code,
                                        &db_code,
                                    )
                                };
                                // The first HSP of each subject whose row reads it, in report order (a
                                // subject's HSPs follow each other): the engine's identities are counted
                                // only for `nident` alone, until one of the subject's rows reads it.
                                // Not a subject that no report reaches after one whose load throws
                                // (`HitLoads::reached`; `database::report_loads`, after the reports
                                // before it).
                                // The scope of the batch finds a reported subject as a query
                                // (`report::query_bioseq::FoundShown`, by the run's searched query).
                                let seen = reports.seen.borrow();
                                let loads = super::super::database::report_loads(
                                    (database, &run_loads, seen.numbered_from(start)),
                                    &ordered[from..to],
                                    &reports.titles.borrow(),
                                    (pairwise, start, batch_read.prefetch_fails),
                                    identities,
                                );
                                let shown: Vec<&TblastxHsp> = match rows {
                                    SubjectFetch::Every => ordered[from..to]
                                        .iter()
                                        .filter(|hsp| loads.reached(hsp.hit.s_idx as usize))
                                        .collect(),
                                    SubjectFetch::Never => Vec::new(),
                                    SubjectFetch::WithIdentities => {
                                        let mut read = std::collections::HashSet::new();
                                        ordered[from..to]
                                            .iter()
                                            .filter(|hsp| {
                                                loads.reached(hsp.hit.s_idx as usize)
                                                    && !read.contains(&hsp.hit.s_idx)
                                                    && identities(hsp) > 0
                                                    && read.insert(hsp.hit.s_idx)
                                            })
                                            .collect()
                                    }
                                };
                                // The first format writes the texts where it reads each subject
                                // (`ReportFormat::places_subject_reads`), else before the
                                // report.
                                query_fetches.push(if shown.is_empty() {
                                    Vec::new()
                                } else if places_reads {
                                    let titles = reports.titles.borrow();
                                    let ordinals = super::super::database::read_ordinals(
                                        &shown,
                                        &ordered[from..to],
                                        &titles,
                                        pairwise.filter(|_| pairwise_first),
                                        &loads,
                                        first_report.is_some_and(
                                            crate::blastinput::app::ReportFormat::joins_adjacent_copies,
                                        ),
                                    );
                                    let texts = super::super::database::subject_read_texts(
                                        database,
                                        (ordinals, &loads),
                                        &titles,
                                        row_lookups,
                                    )?;
                                    drop(titles);
                                    let mut reads = reports.reads.borrow_mut();
                                    let index = start + query as usize;
                                    if reads.len() <= index {
                                        reads.resize_with(index + 1, Vec::new);
                                    }
                                    reads[index] = texts;
                                    Vec::new()
                                } else {
                                    // A subject that the scope finds as a query loads nothing
                                    // (`HitLoads::found`).
                                    super::super::database::prefetch_messages(
                                        database,
                                        shown.into_iter().filter(|hsp| {
                                            !loads.found(0, hsp.hit.s_idx as usize)
                                        }),
                                        &reports.titles.borrow(),
                                    )?
                                });
                                // Only a row whose subject a report loads looks a name up: a row
                                // whose load throws keeps the names of the rows before (review 1 of
                                // line DBID pfoff-2, H1).
                                super::super::database::open_for_rows(
                                    database,
                                    row_lookups,
                                    ordered[from..to]
                                        .iter()
                                        .filter(|hsp| loads.loaded(hsp.hit.s_idx as usize)),
                                    &reports.titles.borrow(),
                                )?;
                            }
                        }
                    }
                    Ok(())
                })() {
                    prefetch_failed!(batch_loads_error(start, error))
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
                database.reset_scope();
            }
            // The prefetch did not stop: LOSAT's refusal of its loads (`read_batch_titles`).
            if let Err(refusal) = title_loads {
                reports.write_before_refusal(outputs, done, &warnings)?;
                return Err(refusal);
            }
            // The held refusal of a sequence found by a generated id (above), after the prefetch's
            // error or refusal: after the reports of the batches before, the batch's reader
            // messages and its prefetch's posts (`warnings[start]`), where NCBI formats the batch
            // (review 2 of line RG item X7-1, S4).
            if let Some(refusal) = found_refusal {
                reports.write_before_failed_batch(outputs, done, &warnings)?;
                warnings[start].write(&mut *outputs.diagnostics, args.archive.as_ref())?;
                return Err(refusal);
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218 (the
        // BLAST XML report data of a query that NCBI formats: the matrix of its formatting table,
        // found by the name as typed with `strcmp`)
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-205 (cited above: the
        // batch's prefetch, then `PrintOneResultSet` of each of its results)
        // NCBI fails where it formats the batch of the run's first searched query, or where the
        // report is held of NCBI's next query of another Seq-id (`BatchReports::xml_matrix_failure`;
        // `XmlMatrixFailure::SecondQueryOrEnd`, of the batches' scopes so far:
        // `QueryScopes::xml_failing_query`): after the batch's
        // search, the read of its titles (and LOSAT's refusal of two queries of one id, above) and
        // its prefetch, whose errors come first. It writes nothing of the batch's reports or of
        // the batches' before (the XML2 and JSON documents only their start, `PrintProlog`): the
        // reader messages and posts of the batches before (`write_before_failed_batch`), then
        // those of this batch up to the failing query, with its prefetch's messages. A run whose
        // held report has no such query fails after the loop. TBLASTX writes each batch's
        // search strategy request at the batch's start (above), so no request follows the
        // failing batch's.
        let failing = xml_matrix_failure
            .and_then(|failure| {
                crate::blastinput::query_batch::QueryScopes::xml_failing_query(
                    query_scopes.borrow().as_ref(),
                    failure,
                )
                .query()
            })
            .filter(|query| (start..end).contains(query));
        if let Some(failing) = failing {
            reports.write_before_failed_batch(outputs, done, &warnings)?;
            for posts in &warnings[start..=failing] {
                posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
            }
            return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2815-2821
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:197-201,221
        // The warnings of a query come with its report (`PrintOneResultSet`), before its
        // preamble (`QueryWarnings`), the messages of its result (`blast_xml::query_messages`):
        // those of its set-up, and the message of a batch that is not searched.
        if result_warnings || keeps_later {
            let scopes = query_scopes.borrow();
            for (offset, query) in batch_queries.iter().enumerate() {
                let index = start + offset;
                let repeat = QueryScopes::repeat(scopes.as_ref(), index);
                if batch.searched
                    && !reports.filtered_empty
                    && !query.seq().is_empty()
                    && repeat.is_none()
                {
                    continue;
                }
                let messages = super::super::blast_xml::query_messages(
                    query,
                    repeat,
                    batch.searched,
                    reports.filtered_empty,
                );
                let text = crate::report::query_warnings::query_warning(
                    reports.args.app().ncbi_name(),
                    reports.args.first_query_ordinal + input.ordinal(index),
                    query,
                    &messages,
                );
                warnings[index].query_result_lines(&text, result_warnings, keeps_later);
            }
        }
        // The texts of the first format's fetches one by one are its own, as its result
        // warnings (`Posts::first_format`).
        for (offset, messages) in query_fetches.into_iter().enumerate() {
            warnings[start + offset].first_format_lines(&messages);
        }
        if stream {
            // The batch's reports, written now, as NCBI's loop prints a batch's result sets
            // (`report_stream`), from its lists numbered from its first query as it made them.
            // Its lists and its queries' warnings are not kept: a later batch's stop does not find
            // its hits among those the loop holds (the prefetches' `before`), so the report call
            // records what NCBI's data loader loaded for the batch after its walk
            // (`database::batch_loads_before`, `database::reported_subjects`).
            debug_assert_eq!(reports.queries_written.get(), start);
            let count = end - start;
            let batch_done = SearchedBatches {
                hits: batch.hits,
                query_stats: batch.queries,
                searched: vec![batch.searched; count],
                spans: vec![0..count],
            };
            reports.write(outputs, batch_done, &warnings, false)?;
            // Formats that have all failed alone, in this batch's reports or before, end the call
            // here: no later batch is read, searched or prefetched, as each one's run alone ended
            // with its refusal (`ReportOutputs::end_if_all_failed`; line RG item X7-2h, review
            // RV2H-1 A3).
            outputs.end_if_all_failed()?;
            reports.stores.borrow_mut().clear();
            reports.lengths.borrow_mut().clear();
            for query_warnings in &mut warnings[start..end] {
                *query_warnings = Posts::new();
            }
        } else {
            // The batch numbers its queries from 0.
            done.hits.extend(batch.hits.into_iter().map(|mut hsp| {
                hsp.hit.q_idx += start as u32;
                hsp
            }));
            done.query_stats.extend(batch.queries);
            done.searched
                .extend(std::iter::repeat_n(batch.searched, end - start));
            done.spans.push(start..end);
        }
        input_start = input_end;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2204-2212 (cited at
    // `blast_xml::matrix::XmlMatrixFailure`: `PrintEpilog` makes the held report of the run's one
    // query)
    // A run whose held report has no query of another Seq-id fails at its end, instead of the
    // epilog, after what the batch loop wrote before a failing batch (the prologs, the batches'
    // reader messages and posts).
    if xml_matrix_failure.is_some_and(|failure| {
        crate::blastinput::query_batch::QueryScopes::xml_failing_query(
            query_scopes.borrow().as_ref(),
            failure,
        )
        .fails_at_end(done.searched.len())
    }) {
        reports.write_before_failed_batch(outputs, done, &warnings)?;
        return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
    }
    reports.write_batches(outputs, done, &warnings, true)?;
    if let Some(scopes) = query_scopes.borrow_mut().as_mut() {
        asked_warnings.extend(scopes.end_reports());
    }
    Ok(outputs.diagnostics.write_all(&asked_warnings)?)
}

/// Which rows of the first format's report of `outputs` read the subjects' Bioseqs, which NCBI's
/// formatters fetch one by one where `PRE_FETCH_SEQS_LIMIT` turns a batch's prefetch off: a custom
/// tabular report's only for fields that read them (`TabularSpec::subject_fetch`).
fn first_format_rows(outputs: &ReportOutputs<'_>) -> SubjectFetch {
    outputs
        .formats
        .first()
        .map_or(SubjectFetch::Every, |format| {
            match report::output_format(format.outfmt) {
                report::TblastxOutputFormat::CustomTabular(spec) => {
                    spec.subject_fetch(crate::blastinput::app::Program::Tblastx)
                }
                _ => SubjectFetch::Every,
            }
        })
}

/// NCBI's `CODON_LENGTH`: a query shorter than one codon has no frame of positive length.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:62-64
const CODON_LENGTH: usize = 3;

/// The results of the query batches searched so far, by query.
#[derive(Default)]
struct SearchedBatches {
    hits: Vec<TblastxHsp>,
    query_stats: Vec<TblastxQueryStats>,
    searched: Vec<bool>,
    /// The queries of each batch searched, in order: the batches of the BLAST archive (outfmt 11).
    spans: Vec<std::ops::Range<usize>>,
}

impl SearchedBatches {
    /// These results one batch at a time (`spans`, in order), each numbered from its first query
    /// as the batch made them (as the loop's stream takes them, `run_batch_loop`): the hits of a
    /// batch follow those of the batch before, numbered from the first span's start.
    fn into_batches(self) -> Vec<SearchedBatches> {
        let Some(base) = self.spans.first().map(|span| span.start) else {
            return Vec::new();
        };
        let mut hits = self.hits.into_iter().peekable();
        let mut query_stats = self.query_stats.into_iter();
        let mut searched = self.searched.into_iter();
        self.spans
            .into_iter()
            .map(|span| {
                let count = span.len();
                let first = u32::try_from(span.start - base).expect("a query index fits u32");
                let end = u32::try_from(span.end - base).expect("a query index fits u32");
                let mut batch_hits = Vec::new();
                while let Some(mut hsp) = hits.next_if(|hsp| hsp.hit.q_idx < end) {
                    hsp.hit.q_idx -= first;
                    batch_hits.push(hsp);
                }
                SearchedBatches {
                    hits: batch_hits,
                    query_stats: query_stats.by_ref().take(count).collect(),
                    searched: searched.by_ref().take(count).collect(),
                    spans: vec![0..count],
                }
            })
            .collect()
    }
}

/// What the reports of the batches searched so far need besides their results.
struct BatchReports<'a> {
    filtered_empty: bool,
    args: &'a TblastxArgs,
    query_runs: &'a QueryRuns<'a>,
    subjects: &'a ShownSubjects<'a>,
    numbers: &'a SubjectSetNumbers,
    /// `-db`: the stored titles of the batches' reported sequences (`run_in_pool`).
    titles: std::cell::RefCell<DatabaseTitles>,
    /// `-db`: the stores of the reported sequences of the batches not yet reported
    /// (`database::read_reported`), read when a report reads letters (`reads_letters`).
    stores: std::cell::RefCell<super::super::database::ReportedStores>,
    /// `-db`: the lengths of the reported sequences of the batches not yet reported
    /// (`database::read_reported_lengths`), read when no report reads letters.
    lengths: std::cell::RefCell<super::super::database::ReportedLengths>,
    /// Whether a report reads the letters of the subjects: every format but a custom tabular
    /// report without a field that reads them (`tabular::reads_letters`), and the hits and the
    /// observer of a library caller (`report_counts`).
    reads_letters: bool,
    /// EXPERIMENT (LOSAT_X_TBXRPTPAR): the search's pool, for the report stage
    /// (`TblastxReportRun::x_pool`).
    x_search_pool: &'a crate::utils::threading::SearchPool<'a>,
    /// The queries whose reports were written: those of the batches that the loop wrote when it
    /// took them (`report_stream`), or one batch at a time after it (`write_batches`), which the
    /// next call follows.
    queries_written: std::cell::Cell<usize>,
    /// The `-subject` records with hits in the batches written so far
    /// (`db_subject::RecordHits`, `TblastxReportRun::record_hits`).
    record_hits: std::cell::RefCell<crate::report::db_subject::RecordHits>,
    /// The archive's listing of the `-subject` records (`db_subject::archive_listed`), made once
    /// in `run_in_pool` before the search; each its own for a database.
    listing: crate::report::db_subject::ArchiveListing,
    /// The finds whose found query's Bioseq the archive writes in the record's place
    /// (`SubjectFinds::archived`, line RG-XT item X7-6c), those of the batch resolved last
    /// (`note_archived`): the queries are of the run's first batch, which every batch's archive
    /// lists; empty in an ordinary run.
    archived: std::cell::RefCell<Vec<(u32, usize)>>,
    /// How the loop writes the batches' reports (`report_stream::Writes`, set before the loop).
    writes: std::cell::Cell<report_stream::Writes>,
    /// The texts of the subjects that each query's report reads one by one (its batch's prefetch
    /// off), by query, where the first format places them (`TblastxReportRun::query_reads`).
    reads: std::cell::RefCell<Vec<crate::report::query_warnings::QueryReads>>,
    /// `-db`: the query Bioseqs that NCBI's scope finds for reported sequences, by the run's
    /// searched query (`report::query_bioseq`), noted at each batch's refusal of a sequence with
    /// the id of a query of its scope.
    seen: std::cell::RefCell<crate::report::query_bioseq::FoundShown>,
    /// The run's first reports of the `-subject` records (`check_batch_found`).
    lookups: std::cell::RefCell<crate::report::query_bioseq::RecordLookups>,
    /// Under `-parse_deflines`, the scopes of the batches' queries, which the loop adds to as it
    /// reads the batches (`run_batch_loop`) and the reports read (`TblastxReportRun::query_scopes`).
    query_scopes: std::cell::RefCell<Option<crate::blastinput::query_batch::QueryScopes>>,
    /// The run's searched queries as NCBI's set-up of the batches added holds them, made where a
    /// batch holds a query that NCBI reads past its earlier record (`note_repeats`), which the
    /// reports show in place of the records read (`query_runs.records`); `None` in a run without
    /// such a query.
    repeat_views: std::cell::RefCell<Option<Vec<FastaRecord>>>,
    /// The run's `PRE_FETCH_SEQS_LIMIT` (`common::database::prefetch_seqs_limit`), read once for
    /// the run: the loaded-before record and the reports take it (review 3 of line RG-KB item
    /// 9b-2, R3-L2; review 4, R4-N1). The readers that run at each batch (`BatchPrefetch::of`,
    /// `prefetch_off`) still read the environment per batch, as dev does.
    prefetch_limit: Option<i32>,
}

impl BatchReports<'_> {
    /// Notes the finds of the batch just resolved whose found query's Bioseq the archive writes
    /// (`SubjectFinds::archived`, `archived`).
    fn note_archived(&self, finds: &crate::blastinput::query_batch::SubjectFinds) {
        let mut archived = self.archived.borrow_mut();
        archived.clear();
        archived.extend_from_slice(finds.archived());
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-640
    /// NCBI's view of the run's searched queries after the add of the batch of the searched queries
    /// `batch` to the scopes, where a batch added holds a query whose set-up NCBI reads past its
    /// earlier record (`query_batch::RepeatQuery`; `None` in a run without one: nothing is
    /// copied). Where `batch` holds one, its views are set up in `repeat_views`
    /// (`query_batch::add_repeat_views`: the query takes the title of its earlier record, which
    /// may be a record of an earlier batch where the scope spans the run, and every input record
    /// of the run stays in `query_runs`), cut again as the searched queries are (`query_range`). The loop searches the batches from the first such batch in
    /// the views, all invalid contexts of the query kept in the batch's lengths (the average query
    /// length of the linking cutoffs and the total length read them), and the reports show them.
    fn note_repeats(
        &self,
        batch: std::ops::Range<usize>,
    ) -> Option<std::cell::Ref<'_, [FastaRecord]>> {
        let runs = self.query_runs;
        crate::blastinput::query_batch::add_repeat_views(
            &mut self.repeat_views.borrow_mut(),
            self.query_scopes.borrow().as_ref(),
            (runs.input_records, runs.records),
            |query| runs.input.ordinal(query),
            runs.query_range.as_ref(),
            (batch, true),
        );
        std::cell::Ref::filter_map(self.repeat_views.borrow(), |views| views.as_deref()).ok()
    }

    /// Writes the reports of the queries of the batches searched (`done`), with NCBI's
    /// epilog (`PrintEpilog`) when `epilog`. `done` numbers its queries from the first query
    /// not yet written (`queries_written`: 0 unless the loop writes each batch's reports,
    /// `report_stream`). `warnings` are by query (at least those of `done`).
    fn write(
        &self,
        outputs: &mut ReportOutputs<'_>,
        done: SearchedBatches,
        warnings: &[Posts],
        epilog: bool,
    ) -> Result<()> {
        self.write_reports(outputs, done, warnings, epilog, false)
    }

    /// [`BatchReports::write`], and with `run_end_only` only where NCBI's run ends in these
    /// reports (a report's load that throws, `HitLoads::prefetches` of the query after them):
    /// otherwise nothing is written (`write_before_refusal`).
    fn write_reports(
        &self,
        outputs: &mut ReportOutputs<'_>,
        done: SearchedBatches,
        warnings: &[Posts],
        epilog: bool,
        run_end_only: bool,
    ) -> Result<()> {
        // No load of a `-subject` record ends the run.
        if run_end_only && matches!(self.subjects, ShownSubjects::Fasta { .. }) {
            return Ok(());
        }
        // Diagnostic (LOSAT_TIMING): the report for the common line (utils/xtiming.rs); written
        // after the batches are searched. No NCBI counterpart.
        let t_output = crate::utils::xtiming::clock();
        let first = self.queries_written.get();
        let reported = first..first + done.searched.len();
        // The texts of the reads of the reported queries (`BatchReports::reads`; a query after
        // the last one that reads a subject has none).
        let mut query_reads: Vec<crate::report::query_warnings::QueryReads> = {
            let reads = self.reads.borrow();
            reported
                .clone()
                .map(|query| reads.get(query).cloned().unwrap_or_default())
                .collect()
        };
        // NCBI's view of the queries where a batch holds a query read past its earlier record.
        let repeat_views = self.repeat_views.borrow();
        let queries = &repeat_views.as_deref().unwrap_or(self.query_runs.records)[reported.clone()];
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-504
        // (`s_ReplaceLocalId`)
        // The query ID of the tabular formats is the title's first word, or the local ID
        // (`FastaRecord::shown_id`), as BLASTN's: that of the query as the reports show it, so a
        // repeat's view shows its earlier record's (`query_batch::RepeatQuery`, line RG-KB item 7e).
        let query_ids: Vec<Arc<[u8]>> = queries
            .iter()
            .map(|record| Arc::from(record.shown_id()))
            .collect();
        // The queries' input and ranges, numbered from `first` as `done` (`report_stream`).
        let batch_input;
        let batch_runs;
        let ranges = if first == 0 {
            self.query_runs
        } else {
            batch_input = report_stream::batch_input(self.query_runs.input, reported.clone());
            batch_runs = QueryRuns {
                input_records: self.query_runs.input_records,
                records: queries,
                input: &batch_input,
                subject_placements: self.query_runs.subject_placements,
                query_range: self.query_runs.query_range,
            };
            &batch_runs
        };
        let mut hits = done.hits;
        // The query Bioseqs that the scope finds for reported sequences (`-db`) or records
        // (`-subject`, line RG-XT item X7-6).
        let seen = self.seen.borrow();
        // The finds that the archive writes (`note_archived`).
        let archived = self.archived.borrow();
        // `-db`: the reported sequences by rank (their records hold the stored titles, their
        // letters are read from the stored codes).
        let reported_subjects;
        let (subjects, subject_letters, database) = match self.subjects {
            ShownSubjects::Fasta { records, x_stored } => (
                *records,
                match x_stored {
                    Some((stores, ordinals)) => report::SubjectLetters::Stored { stores, ordinals },
                    None => report::SubjectLetters::Records(records),
                },
                None,
            ),
            ShownSubjects::Database {
                database,
                pairwise,
                stream,
            } => {
                let formats: Vec<report::TblastxOutputFormat> = outputs
                    .formats
                    .iter()
                    .map(|format| report::output_format(format.outfmt))
                    .collect();
                // The first format, whose prefetch the batches ask (`database::prefetch_format`).
                let prefetch_format = super::super::database::prefetch_format(&outputs.formats);
                let shown = super::super::database::parsed_shown(
                    &formats,
                    prefetch_format,
                    self.prefetch_limit,
                );
                // The queries of each batch (`done.spans`, in the numbering of `hits`), whose
                // prefetch decides the subjects that only the prefetch reads; the hits' engine
                // identities tell which rows of `nident` alone read a subject.
                let (query_code, db_code) = (
                    crate::utils::genetic_code::GeneticCode::from_id(self.args.query_gencode),
                    crate::utils::genetic_code::GeneticCode::from_id(self.args.db_gencode),
                );
                // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-205
                // The loads of NCBI's data loader before this call's reports: those of the
                // batches before where each batch's reports are a call of their own (the stream,
                // or the held writes), which this call then records for the next
                // (`database::batch_loads_before`).
                let before = super::super::database::batch_loads_before(
                    database,
                    first,
                    (self.prefetch_limit, first_format_rows(outputs)),
                    self.writes.get() != report_stream::Writes::Whole,
                );
                reported_subjects = super::super::database::reported_subjects(
                    database,
                    &self.titles.borrow(),
                    &mut hits,
                    (
                        self.reads_letters.then_some(&*self.stores.borrow()),
                        &self.lengths.borrow(),
                        *stream,
                    ),
                    (shown, prefetch_format, &found_writers(&formats, false)),
                    (
                        super::super::database::after_throw(
                            outputs.formats.iter().map(|format| format.outfmt),
                            outputs.other_outfmts,
                            self.args.html_links.is_some(),
                        ),
                        // The pairwise reports' reads (as `run_batch_loop`'s).
                        super::super::database::pairwise_reading(
                            &outputs.formats,
                            self.args.formatting.report_sort(),
                            self.args.report_counts,
                        ),
                    ),
                    &|hsp| {
                        super::super::database::hit_identities(
                            &self.stores.borrow(),
                            hsp,
                            queries[hsp.hit.q_idx as usize].seq(),
                            &query_code,
                            &db_code,
                        )
                    },
                    (done.searched.len(), first),
                    &done.spans,
                    seen.numbered_from(first),
                    before,
                )?;
                // The run passes every report: nothing is written where only its end is.
                if run_end_only && reported_subjects.loads.prefetches(reported.len()) {
                    return Ok(());
                }
                // The texts of the reads, made before the hits named the subjects by rank, by
                // rank as the writers name them.
                query_reads = crate::report::query_warnings::reads_by_rank(
                    &query_reads,
                    &reported_subjects.ordinals,
                );
                // The library's records name a database's sequences through this event.
                if outputs.hits.is_some() {
                    if let Some(observer) = outputs.observer.as_deref_mut() {
                        observer.database_subjects(
                            reported_subjects.library_subjects(database)?,
                            database.db.is_restricted(),
                        );
                    }
                }
                (
                    reported_subjects.records.as_slice(),
                    report::SubjectLetters::Database {
                        lengths: &reported_subjects.lengths,
                        own_lengths: &reported_subjects.own_lengths,
                        stores: &reported_subjects.stores,
                        bioseqs: &reported_subjects.bioseqs,
                    },
                    Some(ReportDatabase {
                        name: database.name(),
                        pairwise,
                        reported: &reported_subjects,
                        oids: database.oid_map(),
                    }),
                )
            }
        };
        // `-db`, XML2 and JSON: the taxid of each reported sequence, and what the taxonomy
        // database says about it (the refusals of both come before any byte).
        let xml_taxa = match (&self.subjects, &database) {
            (ShownSubjects::Database { database, .. }, Some(shown))
                if outputs.formats.iter().any(|format| {
                    matches!(
                        report::output_format(format.outfmt),
                        report::TblastxOutputFormat::Xml2(_)
                    )
                }) =>
            {
                database.read_taxids(shown.reported)?
            }
            _ => Default::default(),
        };
        // `-db`, a custom tabular report that shows `staxid`, `staxids` or a taxonomy name: the
        // taxonomy of each reported sequence (a header that does not decode is refused before
        // any byte, `tabular`).
        let tabular_taxonomy = match (&self.subjects, &database) {
            (ShownSubjects::Database { database, .. }, Some(shown))
                if outputs.formats.iter().any(|format| {
                    matches!(
                        report::output_format(format.outfmt),
                        report::TblastxOutputFormat::CustomTabular(spec) if spec.needs().taxonomy
                    )
                }) =>
            {
                database.tabular_taxonomy(shown.reported)?
            }
            _ => Vec::new(),
        };
        // And the names of the taxonomy database that its rows look up (with their refusals,
        // before any byte).
        let custom_tabular = outputs
            .formats
            .iter()
            .find_map(|format| match report::output_format(format.outfmt) {
                report::TblastxOutputFormat::CustomTabular(spec) => Some(spec),
                _ => None,
            });
        // A `-subject` search's organism report (outfmt 18) looks names up in the run's
        // database.
        let tabular_names = match (&self.subjects, custom_tabular) {
            (ShownSubjects::Database { database, .. }, Some(spec)) => {
                database.tabular_names(spec, &tabular_taxonomy)?
            }
            (_, Some(_)) => self
                .args
                .subject_taxdb
                .as_ref()
                .map(|taxdb| taxdb.report_names(Some(self.args.app().ncbi_name()))),
            _ => None,
        };
        // NCBI's posts of each read of a reported sequence's definition line by the rows or the
        // pairwise report, made where the database has a title that posts (`shared::title_decodes`);
        // each reader asks whether its read posts (`TabularWriter::title_posts`,
        // `QueryWarnings::title_read`).
        let title_decodes = match (&self.subjects, &database) {
            (ShownSubjects::Database { database, .. }, Some(shown)) => {
                database.title_decodes(shown.reported)
            }
            _ => Default::default(),
        };
        let query_scopes = self.query_scopes.borrow();
        let call_scopes = query_scopes
            .as_ref()
            .map(|scopes| scopes.numbered_from(first));
        let query_lengths = bioseq_lengths(queries, &ranges.input.placements, call_scopes);
        let written = write_tblastx_outputs(
            hits,
            outputs,
            &TblastxReportRun {
                record_hits: &self.record_hits,
                listing: &self.listing,
                found: crate::report::archive::requests::FoundQueries {
                    archived: &archived,
                    records: crate::report::archive::requests::FoundRecords::From(
                        self.query_runs.input_records,
                        0,
                    ),
                },
                args: self.args,
                queries,
                subjects,
                subject_letters,
                database,
                query_ids: &query_ids,
                query_stats: &done.query_stats,
                searched: &done.searched,
                filtered_empty: self.filtered_empty,
                warnings: &warnings[reported.clone()],
                query_reads: &query_reads,
                ranges,
                subject_kept: match self.subjects {
                    ShownSubjects::Fasta { records, .. } => {
                        crate::report::serial::seqalign::subject_remap_kept_pairs(
                            queries,
                            records,
                            ranges.subject_placements,
                        )
                    }
                    ShownSubjects::Database { .. } => Default::default(),
                },
                epilog,
                queries_before: first,
                numbers: self.numbers,
                xml_taxa: &xml_taxa,
                tabular_taxonomy: &tabular_taxonomy,
                tabular_names: tabular_names.as_ref(),
                title_decodes: &title_decodes,
                archive_spans: &done.spans,
                x_pool: crate::algorithm::tblastx::x_rpt_par::pool(self.x_search_pool),
                x_pairwise_pool: crate::report::x_pairwise_par::pool(self.x_search_pool),
                query_scopes: call_scopes,
                query_lengths: &query_lengths,
                seen: seen.numbered_from(first),
            },
        );
        crate::utils::xtiming::add(crate::utils::xtiming::Phase::Output, t_output);
        self.queries_written.set(reported.end);
        written
    }

    /// Writes what NCBI has written when a query batch fails, before its error: the reports
    /// of the batches before (`done`; without the epilog), or, for the first batch, the
    /// prologs that come with the reports (outfmt 0's and outfmt 20's came before the search,
    /// `write_pairwise_prologs`). Where the loop wrote the batches before
    /// when it took them (`report_stream`), nothing remains. (The failing batch's search strategy
    /// request, when NCBI made its query factory, was written before its search,
    /// `run_batch_loop`.)
    fn write_before_failed_batch(
        &self,
        outputs: &mut ReportOutputs<'_>,
        done: SearchedBatches,
        warnings: &[Posts],
    ) -> Result<()> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389 (quoted
        // at `blast_xml::matrix::XmlMatrixFailure`)
        // With a matrix name that NCBI's XML does not know, the batches before a failing batch
        // wrote no report: the XML formats are not streamed (`report_stream`), and their queries
        // come before the failing query (`xml_matrix_failure`), the one query of a run whose
        // report is held, which NCBI never writes. What they wrote is their reader messages and
        // posts, after the prologs.
        let xml_matrix_failed = self.xml_matrix_failure(outputs).is_some();
        if self.queries_written.get() > 0 {
            Ok(())
        } else if done.searched.is_empty() || xml_matrix_failed {
            write_document_starts(outputs)?;
            for posts in &warnings[..done.searched.len()] {
                posts.write(&mut *outputs.diagnostics, self.args.archive.as_ref())?;
            }
            Ok(())
        } else {
            self.write_batches(outputs, done, warnings, false)?;
            // Formats that have all failed alone in those reports end the call there, without
            // the batch's messages and error (`ReportOutputs::end_if_all_failed`; line RG item
            // X7-2h, review RV2H-1 A3).
            outputs.end_if_all_failed()
        }
    }

    /// Writes what comes before LOSAT's refusal of a query batch that met it in its search or
    /// between its search and its reports (`run_batch_loop`): the reports of the batches before
    /// (`done`), where the loop writes each batch's reports as its own call (the stream wrote them
    /// already; the held writes write them now, `write_batches`), so that the refusal comes after
    /// them in both, as NCBI's error of a later batch (drop-in survey DECISIONS 44, the Owner's
    /// 2026-11-03 (b), extended to TBLASTX, Owner-delegated, by line RG series D's D-SO-5; the form
    /// the Owner chose for TBLASTX's X2c refusal, Q-X2c). Nothing of the refused batch, and in a
    /// search whose reports are one call after the loop (`report_stream::Writes::Whole`), whose
    /// refusals come before its first byte, nothing but where NCBI's run ends in the reports of
    /// the batches before: a report's load that throws ends NCBI's application before it reads
    /// the refused batch, so those reports are written up to that load, which ends the run with
    /// NCBI's error (`write_reports`; line RG-XT item X7-2h-U12, K-X).
    fn write_before_refusal(
        &self,
        outputs: &mut ReportOutputs<'_>,
        done: SearchedBatches,
        warnings: &[Posts],
    ) -> Result<()> {
        if self.queries_written.get() > 0 || done.searched.is_empty() {
            return Ok(());
        }
        match self.writes.get() {
            report_stream::Writes::Held => self.write_batches(outputs, done, warnings, false)?,
            report_stream::Writes::Whole => {
                self.write_reports(outputs, done, warnings, false, true)?
            }
            report_stream::Writes::Each => return Ok(()),
        }
        // Not the refusal after formats that have all failed alone in those reports
        // (`ReportOutputs::end_if_all_failed`): in the one call too, where the load that ends
        // NCBI's run in them failed each format alone (`FormatRefusal::check`), whose run alone
        // ended there (line RG-XT item X7-2h-U12, review RVU12C N9).
        outputs.end_if_all_failed()
    }

    /// Writes the reports of the batches searched (`done`, numbered from the first query not yet
    /// written), with the epilog when `epilog`: one batch at a time where the loop held them
    /// (`report_stream::Writes::Held`: the calls the stream makes, the epilog with the last), so
    /// that a batch whose report call refuses comes after the reports of the batches before, as
    /// with the stream; else in one call.
    fn write_batches(
        &self,
        outputs: &mut ReportOutputs<'_>,
        done: SearchedBatches,
        warnings: &[Posts],
        epilog: bool,
    ) -> Result<()> {
        if self.writes.get() != report_stream::Writes::Held || done.spans.len() < 2 {
            return self.write(outputs, done, warnings, epilog);
        }
        let batches = done.into_batches();
        let last = batches.len() - 1;
        for (index, batch) in batches.into_iter().enumerate() {
            self.write(outputs, batch, warnings, epilog && index == last)?;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:121 (cited at
    // `blast_xml2::reports_held`)
    /// Where the run of the formats of `outputs` stops for a matrix name that NCBI's BLAST XML
    /// report data does not know (`blast_xml::matrix::xml_formatting_failure`), with the facts of
    /// the search: subject records (`-subject`, `m_IsBl2Seq`); TBLASTX does not iterate. The one
    /// decision of the batch loop's error (`run_batch_loop`).
    fn xml_matrix_failure(
        &self,
        outputs: &ReportOutputs<'_>,
    ) -> Option<crate::report::blast_xml::matrix::XmlMatrixFailure> {
        crate::report::blast_xml::matrix::xml_formatting_failure(
            outputs.formats.iter().map(|format| format.outfmt),
            self.args.matrix_name().as_bytes(),
            matches!(self.subjects, ShownSubjects::Fasta { .. }),
            false,
        )
    }
}

/// TBLASTX's errors of a query batch's search that come after the reports of the batches before
/// (`blastinput::app::ErrorAfterBatchReports`, which TBLASTN shares): NCBI's (`run_in_pool`), the
/// average subject length (`context_cutoffs::context_cutoffs`); and LOSAT's refusals of what the
/// search meets, a statistics count of 0 (`common::database::check_setup_count`), a search space
/// that overflows NCBI's `Int8` (`context_cutoffs::search_space_overflow`), an ungapped extension
/// that scores higher past the end of its query frame
/// (`extension::query_batch::refusal`, the Owner's decision of 2026-11-16 on line RG's Q-X2c: "the
/// results of the query batches before are written"), a one-hit merge of lengths that add up to 0
/// (`OneHitChunkMerge::refuse`), the ungapped re-evaluation of HSPs on a subject (or its
/// `-subject_loc` range) of fewer than 12 bases (`subject_loop::SubjectEmit::refuse_untranslated_frame`,
/// PD-LOSAT-NCBI-DEFECTS 1.51) and the re-evaluation's fetch of a subject whose header cannot be read
/// under a negative seqid list (`subject_loop::x_fetch_keeps`, NCBI's engine error there; the inner
/// error stays a `FetchRefusal`). The run then writes the same bytes whether its reports are
/// streamed or held (`report_stream`).
pub(crate) use crate::blastinput::app::ErrorAfterBatchReports;

// EXPERIMENT (LOSAT_X_TBXBOARD): closes subject `.1`'s units on the board when its search returns
// (a no-op once it put its units there). No NCBI counterpart.
struct XCloseUnits<'a>(&'a crate::algorithm::tblastx::x_work_board::XBatch, usize);

impl Drop for XCloseUnits<'_> {
    fn drop(&mut self) {
        self.0.close_without_units(self.1);
    }
}

// EXPERIMENT (LOSAT_X_TBXBOARD): the batch leaves the board on every return of its search. No NCBI
// counterpart.
struct XEndBatch<'a>(
    &'a crate::algorithm::tblastx::x_work_board::XBoard,
    &'a std::sync::Arc<crate::algorithm::tblastx::x_work_board::XBatch>,
);

impl Drop for XEndBatch<'_> {
    fn drop(&mut self) {
        self.0.end_batch(self.1);
    }
}

/// A subject set without sequences or letters that is not an unreadable database
/// (`search_query_batch` searches it with nothing, before any check of its set-up).
fn no_subjects(subjects: Subjects<'_>, numbers: &SubjectSetNumbers) -> bool {
    subjects.count() == 0 && numbers.total == 0 && !matches!(subjects, Subjects::Unreadable)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
/// The checks of the set-up of a batch with a valid context that read the subjects alone
/// (`search_query_batch`, before `context_cutoffs::context_cutoffs`), in NCBI's order. A count of
/// 0 (of a positive total) is the division by 0 where NCBI's setup of this first batch with a
/// valid context crashes, before it reads a sequence: LOSAT's refusal
/// (`common::database::check_setup_count`, D1a-5 of line RG), after the reports of the batches
/// before, also where the sequences could not be read (NCBI 2.17.0: `NSEQ 0` over a volume without
/// its `.nsq`, SIGFPE; review A of D1a-5, F1). A run whose batches have no valid context does not
/// reach them and is reported as NCBI's. Then the average subject length
/// (`context_cutoffs::subject_length_check`; where the totals are 0, after the read of OID 0's
/// length) and a `-db` whose sequences could not be read (this first batch with a valid context
/// fails: `run_in_pool` raises the kept read error, `SubjectsUnreadable`; where the totals are 0,
/// at that read, before the length check). A refused batch without a valid context asks them
/// for a context that NCBI's letters of its repeats may have (`BatchSetUp::NoValidContext`).
fn subject_setup_checks(
    subjects: Subjects<'_>,
    numbers: &SubjectSetNumbers,
    program: &str,
) -> Result<()> {
    if no_subjects(subjects, numbers) {
        return Ok(());
    }
    crate::algorithm::common::database::check_setup_count(
        numbers.total,
        i32::try_from(numbers.count).unwrap_or(i32::MAX),
        false,
        program,
    )
    .map_err(ErrorAfterBatchReports::new)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-937
    // Without totals NCBI's setup reads the length of OID 0, which fails where the sequences
    // cannot be read (`Database memory map file error`), before the average length check.
    let unreadable = matches!(subjects, Subjects::Unreadable);
    if unreadable && numbers.total <= 0 {
        return Err(SubjectsUnreadable.into());
    }
    // The average length check of NCBI's setup comes before its search reads a sequence: an
    // unreadable `-db` whose average length is 0 fails with the length error (NCBI 2.17.0,
    // probe `tx.nqh` of line DBID dlz-alias-sl: `NSEQ 100`, `LENGTH 72` over a volume without
    // its `.nsq`).
    context_cutoffs::subject_length_check(numbers.total, numbers.count, subjects)?;
    if unreadable {
        return Err(SubjectsUnreadable.into());
    }
    Ok(())
}

/// Searches one query batch against the subjects and returns its hits and query statistics: the
/// set-up of the batch (the flags, the queries' frames, the lookup table: `batch_setup.rs`; the
/// diagonal table, the offset arrays and the seed release: `seed_tables.rs`; the cutoffs, length
/// adjustments and search spaces of the contexts: `context_cutoffs.rs`), then `process_subject`
/// for every subject (`subject_loop.rs`, with the end of each subject, `SubjectEmit`; the
/// statistics each subject reads: `context_cutoffs.rs`; its linking parameters, the linking, the
/// reap and the re-evaluation of its HSP list: `subject_link.rs`; the stages after the
/// re-evaluation and its report hits: `subject_report.rs`, with the diagnostics of
/// `subject_debug.rs`) and the collection of their hits (`batch_finish.rs`).
/// These preliminary hit lists are the final ones: without gapped calculation NCBI's traceback
/// stage aligns nothing, it only computes bit scores
/// (c++/src/algo/blast/core/blast_traceback.c:1526, 1691-1696; `hit_collector.rs`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1334-1607
/// (`BLAST_PreliminarySearchEngine`), with the set-up of
/// c++/src/algo/blast/api/blast_setup_cxx.cpp:484-658 (`SetupQueries_OMF`),
/// c++/src/algo/blast/core/lookup_wrap.c:61-195 (`LookupTableWrapInit_MT`),
/// c++/src/algo/blast/core/blast_parameters.c:279-419 (`BlastInitialWordParametersUpdate`) and
/// c++/src/algo/blast/core/blast_setup.c:699-850 (`BLAST_CalcEffLengths`).
fn search_query_batch<S: TbxScore>(
    // The scores of the search's matrix (`scoring.rs`).
    sc: S,
    args: &TblastxArgs,
    query_records: &[FastaRecord],
    subjects: Subjects<'_>,
    numbers: &SubjectSetNumbers,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    // EXPERIMENT (LOSAT_X_TBXPIPE): the batch pipe's view of this search's seed stage, `None`
    // without the pipe (tblastx/x_batch_pipe.rs).
    x_seed_end: Option<&x_batch_pipe::XSeedEnd<'_>>,
    // EXPERIMENT (LOSAT_X_TBXBOARD): the search's board of units and link groups, `None` without it
    // (tblastx/x_work_board.rs).
    x_board: Option<&crate::algorithm::tblastx::x_work_board::XBoard>,
    // The set-up of the batch alone, up to its checks of the subjects (`context_cutoffs`): a batch
    // that passes them with a valid context returns without hits, `searched` (NCBI searches it).
    // The set-up of a batch that LOSAT refuses (`query_batch::refused_batch_error`; line WQA D10
    // round 5, 2026-11-20).
    setup_only: bool,
) -> Result<TblastxBatch> {
    // The search's flags, threads, genetic codes, window and word size, and the ungapped block of
    // the X-dropoffs (`batch_setup::batch_flags`).
    let batch_setup::BatchFlags {
        extension_debug_enabled,
        timing_enabled,
        t_total,
        num_threads,
        requested_parallel,
        use_serial_scan_chunks,
        query_code,
        db_code,
        window,
        wordsize,
        ungapped_params_for_xdrop,
        diag_enabled,
        debug_cutoffs_all,
        debug_output_filter,
        debug_hsp_saving,
        diagnostics,
        scan_debug_range,
    } = batch_setup::batch_flags(sc, args, parallel_pool);

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-651
    let queries_raw: &[FastaRecord] = query_records;
    // The six frames of the batch's queries with their masks (`batch_setup::query_frames`).
    let batch_setup::QueryFrames {
        query_frames,
        t_read_queries,
    } = batch_setup::query_frames(args, queries_raw, &query_code, parallel_pool)?;

    // The batch's lookup table, its contexts and their X-dropoffs (`batch_setup::batch_lookup`).
    let batch_setup::BatchLookup {
        x_soft_subjects,
        x_pair_lut_batch,
        x_pair_lut_is_stub,
        lookup,
        contexts,
        t_build_lookup,
        x_dropoff_per_context,
    } = batch_setup::batch_lookup(&batch_setup::LookupInputs {
        args,
        subjects,
        query_frames: &query_frames,
        window,
        scan_debug_range,
        extension_debug_enabled,
        diag_enabled,
        debug_hsp_saving,
        requested_parallel,
        use_serial_scan_chunks,
        parallel_pool,
        sc,
        ungapped_params_for_xdrop,
    });

    let t_phase_read_subjects = Instant::now();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1427
    // An unreadable database is not empty: its first batch with a valid context fails
    // (`SubjectsUnreadable`, below). A database that a list left without sequences has
    // statistics (`SeqDb::statistics`) and its queries are reported with them.
    if queries_raw.is_empty() || no_subjects(subjects, numbers) {
        return Ok(TblastxBatch {
            hits: Vec::new(),
            searched: true,
            queries: vec![TblastxQueryStats::default(); queries_raw.len()],
            x_timing: Vec::new(),
            good_init_extends: 0,
            fetched_utf8: None,
        });
    }
    let t_read_subjects = t_phase_read_subjects.elapsed();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1475
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:452-584
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
    let use_parallel = requested_parallel;
    let use_parallel_chunks = requested_parallel
        && !use_serial_scan_chunks
        && (std::env::var_os("LOSAT_TBLASTX_PARALLEL_CHUNKS").is_some()
            || (cfg!(all(target_arch = "wasm32", feature = "wasm-threads"))
                && tblastx_estimated_subject_chunk_work_items(
                    subjects.longest_and_total().0,
                    tblastx_max_dbseq_len_for_run(),
                ) > 1));
    crate::utils::threading::report_stage(
        "tblastx",
        "subjects",
        subjects.count(),
        use_parallel && !use_serial_scan_chunks && subjects.count() > 1,
    );

    // NCBI BLAST Karlin params for TBLASTX (ungapped-only algorithm):
    //
    // TBLASTX is explicitly ungapped-only (blast_options.c line 869-873):
    //   "Gapped search is not allowed for tblastx"
    //
    // For bit score and E-value calculation, NCBI uses the ungapped `kbp` table on `sbp`:
    //   blast_hits.c line 1833 selects `kbp_gap` when gapped or `kbp` when ungapped;
    //   blast_hits.c line 1918 follows the same selection in `Blast_HSPListGetBitScores`.
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:768
    // For tblastx, `gapped_calculation` is false, so `kbp_ptr` points to the ungapped `kbp` table on `sbp`.
    // Therefore, ALL calculations (eff_searchsp, cutoff, bit score, E-value) use UNGAPPED params
    //
    // (the contexts' blocks, `QueryContext::karlin_params`).

    // Compute NCBI-style average query length for linking cutoffs
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:998-1082
    // NCBI uses average over ALL contexts including zero-length (frame restriction via strand)
    let query_nucl_lengths: Vec<usize> = queries_raw.iter().map(|r| r.seq().len()).collect();
    let avg_query_length = compute_avg_query_length_ncbi(
        &query_nucl_lengths,
        crate::algorithm::blastn::args::QueryStrand::from_option(&args.strand).searched(),
    );

    let t_search_start = Instant::now();
    let scan_ns = AtomicU64::new(0);
    let scan_calls = AtomicU64::new(0);
    let ungapped_ns = AtomicU64::new(0);
    let ungapped_calls = AtomicU64::new(0);
    let reeval_ns = AtomicU64::new(0);
    let reeval_calls = AtomicU64::new(0);
    let linking_ns = AtomicU64::new(0);
    let linking_calls = AtomicU64::new(0);
    // NCBI's `good_init_extends` of the batch (`word_finder::WordFinderCx::extensions`), counted
    // where the running application sizes its batches by it: BLASTN's.
    let extensions = AtomicU64::new(0);
    // No NCBI counterpart: the stage timer of LOSAT_TIMING (x_search_timing.rs). It reads the
    // clock only when `timing_enabled`, and the search reads nothing from it.
    let x_times = x_search_timing::XSearchTimes::new(timing_enabled);
    // No NCBI counterpart: the linking timer of LOSAT_TIMING (x_link_timing.rs). It arms a
    // linking call only when `timing_enabled`, and the search reads nothing from it.
    let x_link_timer = XLinkTimer::new(timing_enabled);

    // NCBI verbose CLI flag is only present under _BLAST_DEBUG builds.
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3265-3274
    let bar = ProgressBar::hidden();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1475
    // NCBI iterates subjects before reducing results. Only the parallel subject
    // traversal sends to this queue; a single-subject caller retains its hits
    // directly and must not keep a sender alive while joining the writer.
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let use_channel = use_parallel && !use_serial_scan_chunks && subjects.count() > 1;
    #[cfg(any(not(feature = "parallel"), target_arch = "wasm32"))]
    let use_channel = false;

    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let (tx_opt, mut rx_opt) = if use_channel {
        let (tx, rx) = channel::<(usize, Vec<TblastxHsp>)>();
        (Some(tx), Some(rx))
    } else {
        (None, None)
    };
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let tx_opt: Option<std::sync::mpsc::Sender<(usize, Vec<TblastxHsp>)>> = None;
    let evalue_threshold = args.evalue;
    // The hit lists of the batch's queries (tblastx/hit_collector.rs). Each subject's final HSPs
    // reach them as one message at the end of the subject (`subject_loop::SubjectEmit::emit`):
    // through the channel to the writer thread, or, without one (a serial search, the WASI
    // targets), into the collector the subject loop keeps here.
    let local_collector: std::sync::Mutex<Option<HitCollector>> =
        std::sync::Mutex::new(if use_channel {
            None
        } else {
            Some(HitCollector::new(
                args,
                query_records,
                numbers.link_total > 0,
            ))
        });

    // The sizes of the diagonal table and the offset arrays, the batch's unit path (PAIRPAR,
    // dispatch point 1) and its batch on the board (`seed_tables::scan_tables`).
    let seed_tables::ScanTables {
        diag_array_size,
        diag_mask,
        offset_array_size,
        offset_pairs_len,
        x_scan_bf,
        x_pair_par_batch,
        x_board_batch,
    } = seed_tables::scan_tables(
        &seed_tables::ScanInputs {
            contexts: &contexts,
            lookup: &lookup,
            window,
            subjects,
            scan_debug_range,
            extension_debug_enabled,
            diag_enabled,
            debug_hsp_saving,
            x_soft_subjects,
            use_serial_scan_chunks,
            use_parallel_chunks,
            use_parallel,
            parallel_pool,
            args,
            sc,
        },
        x_pair_lut_batch,
        x_board,
    )
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-57
    // LOSAT's refusal of a diagonal table that NCBI never sizes (`check_diag_table_window`), in
    // the batch whose concatenated query is too long: after the reports of the batches before and
    // the batch's reader messages (`ErrorAfterBatchReports`), as blastn's (line RG series D,
    // D-SO-5).
    .map_err(ErrorAfterBatchReports::new)?;
    // EXPERIMENT (LOSAT_X_TBXBOARD): the batch leaves the board on every return of this search
    // (`XEndBatch`).
    let _x_board_end = x_board_batch
        .as_ref()
        .map(|(board, batch)| XEndBatch(board, batch));
    // The holders of the seed release, which take the lookup table and the unit path, the size of
    // the workers' diagonal tables and the extensions' sentinel walks (`seed_tables::seed_batch`).
    let seed_tables::SeedBatch {
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        x_board_unit_path,
        x_seed_batch,
        x_worker_diag_cells,
        tbx_sent,
    } = seed_tables::seed_batch(
        &seed_tables::SeedInputs {
            x_board_batch: &x_board_batch,
            subjects,
            diag_array_size,
            contexts: &contexts,
            sc,
            extension_debug_enabled,
        },
        lookup,
        x_pair_par_batch,
    );

    let contexts_ref = &contexts;

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:175-180,261-264;
    // c++/src/algo/blast/core/blast_engine.c:1372-1374,1434-1443
    // When total database length is zero, NCBI updates parameters per subject via `BLAST_OneSubjectUpdateParameters`.
    // The set's numbers are read once per run (`SubjectSetNumbers`: the records' sums, or the
    // database index's numbers).
    let db_length_nucl = numbers.total;
    let db_num_seqs = numbers.count;
    // The linking cutoffs read `BlastSeqSrcGetTotLen`, not the statistics' total
    // (`SubjectSetNumbers::link_total`).
    let link_db_length_nucl = numbers.link_total;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:535-560
    // NCBI returns success only when at least one valid query context exists.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-178,206-208
    // A batch without a valid context is not searched; each of its queries is reported
    // with the `-1` statistics.
    if !contexts_ref.iter().any(|ctx| ctx.is_valid) {
        return Ok(TblastxBatch {
            hits: Vec::new(),
            searched: false,
            queries: vec![TblastxQueryStats::default(); queries_raw.len()],
            x_timing: Vec::new(),
            good_init_extends: 0,
            fetched_utf8: None,
        });
    }
    subject_setup_checks(subjects, numbers, args.app().name())?;
    // `-db`: the read of the database that failed in this batch's search, if one does (a database
    // changed or damaged after the check, an error of the file system): the batch fails with it
    // once every subject before it is searched (`XReadFailure`, whose refusals name the running
    // application).
    let x_read_failure =
        crate::algorithm::tblastx::subjects::XReadFailure::named(args.app().name());
    // The average subject length check, then the cutoffs, length adjustments and search spaces of
    // every context, the queries' report statistics and the smallest-Lambda block of the linking
    // cutoffs (`context_cutoffs::context_cutoffs`).
    let context_cutoffs::ContextCutoffs {
        cutoff_scores,
        cutoff_score_min,
        length_adj_per_context,
        eff_searchsp_per_context,
        query_stats,
        linking_params_for_cutoff,
        option_spaces,
    } = context_cutoffs::context_cutoffs(&context_cutoffs::CutoffInputs {
        contexts_ref,
        numbers,
        db_length_nucl,
        db_num_seqs,
        evalue_threshold,
        diag_enabled,
        debug_cutoffs_all,
        query_frames: &query_frames,
    })?;
    // The set-up passed with a valid context: NCBI searches the batch (`searched`).
    if setup_only {
        return Ok(TblastxBatch {
            hits: Vec::new(),
            searched: true,
            queries: vec![TblastxQueryStats::default(); queries_raw.len()],
            x_timing: Vec::new(),
            good_init_extends: 0,
            fetched_utf8: None,
        });
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1426
    // The search's first request of OIDs, after the set-up (`GetNextOIDChunk`): it builds NCBI's
    // OID list, so a batch that fails from here on has the lines of the alias files' id lists
    // before its error (`batch_search_start`); one whose set-up failed above has none.
    if let Some(db) = subjects.seqdb() {
        db.set_up_search_oid_list();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:82-88
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let writer = if use_channel {
        let rx = rx_opt.take().expect("rx must be available for writer");
        // The writer thread (`subject_loop::spawn_writer`).
        Some(subject_loop::spawn_writer(
            rx,
            args,
            query_records,
            numbers.link_total > 0,
        ))
    } else {
        None
    };

    // The negative seqid list's check of the re-evaluation's fetch, one for the batch
    // (`FetchExcluded`), which each subject with HSPs left for the re-evaluation reads
    // (`subject_loop::SubjectEmit::reevaluation_fetch_keeps`).
    let fetch_excluded = subjects
        .seqdb()
        .and_then(crate::algorithm::common::database::FetchExcluded::of);
    // One message per subject of the loop, with its final HSPs or none
    // (`subject_loop::SubjectEmit::emit`).
    let subject_emit = subject_loop::SubjectEmit {
        fetch_excluded: fetch_excluded.as_ref(),
        x_read_failure: &x_read_failure,
        local_collector: &local_collector,
    };

    // A negative window's table offset, which lives for the batch (`word_finder::WideOffset`).
    let wide_offset = word_finder::WideOffset::new(window);
    // What the word finder of the frame loop reads of this batch (`word_finder::WordFinderCx`),
    // in the batch's statistics below; `process_subject` makes a copy with the subject's
    // `cutoff_scores` where NCBI computes the statistics of each subject.
    let word_finder_cx = word_finder::WordFinderCx {
        window,
        wordsize,
        diag_mask,
        diag_array_size,
        diag_enabled,
        diagnostics: &diagnostics,
        timing_enabled,
        extension_debug_enabled,
        contexts_ref,
        cutoff_scores: &cutoff_scores,
        x_dropoff_per_context: &x_dropoff_per_context,
        scan_ns: &scan_ns,
        scan_calls: &scan_calls,
        ungapped_ns: &ungapped_ns,
        ungapped_calls: &ungapped_calls,
        x_scan_bf,
        offset_array_size,
        tbx_sent,
        scan_debug_range,
        x_read_failure: &x_read_failure,
        query_batch: QueryBatch::new(contexts_ref, &x_read_failure),
        subject_besthit: args.subject_besthit,
        extensions: (args.app() == crate::blastinput::app::Program::Blastn).then_some(&extensions),
        wide_offset: (window < 0).then_some(&wide_offset),
    };
    // The batch's statistics (`SubjectStatistics`); `per_subject`: NCBI computes the statistics
    // of each subject (a database length of 0) with the preliminary stage's option spaces.
    let batch_statistics = context_cutoffs::SubjectStatistics {
        cutoff_scores: &cutoff_scores,
        cutoff_score_min,
        length_adj_per_context: &length_adj_per_context,
        eff_searchsp_per_context: &eff_searchsp_per_context,
        word_finder_cx,
    };
    let subject_option_spaces = option_spaces.as_deref().filter(|_| numbers.per_subject());

    let process_subject = |st: &mut WorkerState<S>, s_idx: usize| {
        // No NCBI counterpart: the clock of this subject for LOSAT_TIMING. The first local of
        // the closure, so it is dropped last and its last stage includes the drops of the rest.
        let mut x_lap = x_times.subject();
        // EXPERIMENT (LOSAT_X_TBXBOARD): this thread searches a subject of the board's batch; a
        // subject that returns before its units puts none on the board.
        let _x_board_subject = x_board_batch.as_ref().map(|(board, batch)| {
            (
                crate::algorithm::tblastx::x_work_board::enter(board, batch),
                XCloseUnits(batch, s_idx),
            )
        });
        // The scores of the search's matrix, an argument of the frame loop below.
        let sc = st.sc;
        // EXPERIMENT (LOSAT_X_TBXPIPE): this subject's part of the batch's seed-stage end, ended at
        // dispatch point 5 (`subject_link::end_subject_seed_stage`) with the subject's HSPs, or
        // with none when the closure returns before it (tblastx/x_batch_pipe.rs). Nothing
        // without the pipe.
        let mut x_pipe_seed = x_batch_pipe::XSeedGuard::new(x_seed_end);
        // Dispatch point 2 of the seed release (per subject): the seed stage of
        // this subject holds the batch's lookup table through `x_seed_stage` and the unit path
        // through `x_units_stage`. `lookup_ref` borrows from the first and `x_pair_par_ref`
        // (`subject_prep::run_unit_path`, which takes the stage by value) from the second, so
        // neither can be used after its stage has ended (`x_units_stage` at dispatch point 3,
        // `x_seed_stage` at dispatch point 5). A stage that is dropped (the return just below)
        // ends there. The run stops here if tables were already released.
        //
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:503-505
        // `lookup_ref` is NCBI's `lookup_wrap`, the one table every subject is scanned with.
        let x_seed_stage = x_seed_batch.lookup.enter(s_idx);
        let x_units_stage = x_seed_batch.units.enter(s_idx);
        let lookup_ref: &crate::algorithm::tblastx::lookup::BlastAaLookupTable =
            x_seed_stage.tables();
        // A subject after a read of the database that failed is not searched; it leaves through
        // the stages above, as a subject too short to search does.
        if x_read_failure.skips(s_idx) {
            subject_emit.emit(st, s_idx);
            return;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1002,1376-1378
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-180
        // NCBI makes the diagonal table once per thread and query batch (`BlastExtendWordNew` in
        // `s_BlastSetUpAuxStructures` with `calloc`, `diag_offset` = `window`), which each call of
        // the word finder moves on (`Blast_ExtendWordExit`). With a window of 0 or more a fresh
        // table per subject gives the same rows for every subject without a scan lead
        // (order-independent across threads); a `-db_soft_mask` lead subject starts at NCBI's
        // one-thread table below (`x_apply_lead_subject_start`). With a negative window the cells
        // an earlier subject leaves can block a later subject's words (`word_finder::WideOffset`),
        // so the batch's one worker (`batch_setup::batch_flags`) keeps its table and offset from
        // subject to subject in NCBI's order.
        if window >= 0 {
            for d in st.diag_array.iter_mut() {
                *d = DiagStruct::default();
            }
            st.diag_offset = window;
        }
        x_lap.lap(XStage::Enter);

        // The preliminary frames of the subject (`subject_prep::subject_frames`). A subject too
        // short to search gets none, and a subject whose read failed is not searched: either
        // leaves here.
        let subject_prep::SubjectFrames {
            x_letter_frames_later,
            mut x_kept,
            s_len,
            s_frames,
            s_frames_preliminary_owned,
            x_db_mask,
        } = match subject_prep::subject_frames(subjects, s_idx, &db_code, wordsize, parallel_pool) {
            Ok(Some(made)) => made,
            Ok(None) => {
                subject_emit.emit(st, s_idx);
                return;
            }
            Err(error) => {
                x_read_failure.fail(s_idx, error);
                subject_emit.emit(st, s_idx);
                return;
            }
        };
        let s_frames_report = &s_frames;
        // The statistics the rest of this closure reads (`SubjectStatistics`), once per subject
        // that passed the length check above: the subject's own where NCBI computes the
        // statistics of each subject (`context_cutoffs::per_subject_cutoffs`), else the batch's.
        // An overflow of the search space fails the batch as a failed read does.
        let x_own_cutoffs = match context_cutoffs::per_subject_cutoffs(
            subject_option_spaces,
            contexts_ref,
            numbers,
            s_len as i64,
            evalue_threshold,
        ) {
            Ok(cutoffs) => cutoffs,
            Err(overflow) => {
                x_read_failure.fail(s_idx, context_cutoffs::search_space_overflow(overflow));
                subject_emit.emit(st, s_idx);
                return;
            }
        };
        let x_own_statistics = x_own_cutoffs
            .as_ref()
            .map(|own| batch_statistics.of_subject(own));
        let statistics = x_own_statistics.as_ref().unwrap_or(&batch_statistics);
        let x_lead_subject = if window >= 0 && s_len / 3 > crate::core::subject_split::MAX_DBSEQ_LEN
        {
            match (subjects, x_db_mask.as_deref()) {
                (Subjects::Stream(stream), Some(ranges))
                    if stream.mask().is_some_and(|mask| !mask.hard()) =>
                {
                    match x_apply_lead_subject_start(
                        stream,
                        s_idx,
                        s_len,
                        ranges,
                        wordsize,
                        window,
                        &mut st.diag_array,
                        &mut st.diag_offset,
                    ) {
                        Ok(lead) => lead,
                        Err(error) => {
                            x_read_failure.fail(s_idx, error);
                            subject_emit.emit(st, s_idx);
                            return;
                        }
                    }
                }
                _ => false,
            }
        } else {
            false
        };
        let x_hard_start = if window >= 0 {
            match subjects {
                Subjects::Stream(stream) => match stream.hard_start(s_idx) {
                    Some(start) => {
                        x_apply_diag_start(start, window, &mut st.diag_array, &mut st.diag_offset);
                        true
                    }
                    None => false,
                },
                _ => false,
            }
        } else {
            false
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1492-1497
        // The preliminary search scans and extends the translation of the compressed
        // subject, whose ambiguous bases NCBI replaced by compatible bases drawn from
        // `CRandom` (`preliminary_subject_bases`); the re-evaluation and the identities
        // read the frames of the ncbi4na subject (`s_frames`, ambiguous codons are X).
        let s_frames_preliminary: &[QueryFrame] =
            s_frames_preliminary_owned.as_deref().unwrap_or(&s_frames);
        // The frames the HSP lists of the seed stage index (`get_ungapped_hsp_list`, the frame
        // bases of the first linking call): only their number and lengths are read, which the
        // frames of the letters and the preliminary frames share.
        let s_frames_listed: &[QueryFrame] = if x_letter_frames_later {
            s_frames_preliminary
        } else {
            &s_frames
        };
        x_lap.lap(XStage::Translate);

        // Reusable buffer for scanned word offset pairs (NCBI `BlastOffsetPair`).
        let offset_pairs = &mut st.offset_pairs;

        // Diagonal tracking array for hit extension (NCBI `diag->hit_level_array`).
        let diag_array = &mut st.diag_array;

        // Diagonal offset for this subject (NCBI `diag->offset`, reset to `window` per subject).
        let mut diag_offset: i32 = st.diag_offset;

        // The subject's linking parameters (`subject_link::subject_linking_params`), computed once
        // before scanning; both linking passes read the same state.
        let subject_len_nucl = s_len as i64;
        let linking_params = subject_link::subject_linking_params(
            args.sum_stats(),
            avg_query_length,
            subject_len_nucl,
            link_db_length_nucl,
            statistics.cutoff_score_min,
            &linking_params_for_cutoff,
        );

        // NCBI: Each subject frame gets its own init_hitlist that is reset between frames.
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:491
        // Resets `init_hitlist` via `BlastInitHitListReset` between frames.
        // After each frame, init_hsps are converted and merged into combined_ungapped_hits.

        // Statistics for HSP saving analysis (long sequences only)
        let is_long_sequence = subject_len_nucl > 600_000;
        let collect_hsp_saving_stats = is_long_sequence && (debug_hsp_saving || diag_enabled);
        let mut stats_hsp_saved = 0usize;
        let mut stats_hsp_filtered_by_cutoff = 0usize;
        let mut stats_hsp_filtered_by_reeval = 0usize;
        let stats_hsp_filtered_by_hsp_test = 0usize;
        let mut stats_score_distribution: Vec<i32> = Vec::new();

        // NCBI: Combined HSP list across all subject frames (`combined_hsp_list`).
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:438
        let mut combined_ungapped_hits: Vec<UngappedHit> = Vec::new();

        // EXPERIMENT (PAIRPAR), dispatch points 2 and 3 (per subject): the unit path, when the
        // batch has one, takes the subject and fills `combined_ungapped_hits`, and the frame loop
        // gets no frame; the units stage ends in it (`subject_prep::run_unit_path`).
        let s_frames_preliminary: &[QueryFrame] = subject_prep::run_unit_path(
            &subject_prep::UnitPathArgs {
                s_frames_preliminary,
                s_frames_listed,
                contexts_ref,
                cutoff_scores: statistics.cutoff_scores,
                x_dropoff_per_context: &x_dropoff_per_context,
                window,
                wordsize,
                s_idx,
                s_len,
                parallel_pool,
                x_board_batch: &x_board_batch,
                x_seed_end,
                x_pair_lut_is_stub,
                x_read_failure: &x_read_failure,
                subject_besthit: statistics.word_finder_cx.subject_besthit,
                extensions: statistics.word_finder_cx.extensions,
            },
            x_units_stage,
            &mut x_lap,
            &mut x_pipe_seed,
            &mut combined_ungapped_hits,
        );
        // Dispatch point 4 of the seed release (per subject): the frame loop below
        // indexes the worker's diagonal table through a raw pointer with `diag_mask`. A worker
        // of a batch that the unit path takes has a table of zero cells, and the worker that ended
        // the batch's last lookup stage has dropped its table. The loop must then run zero times;
        // anything else stops the run here.
        //
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-516
        assert!(
            s_frames_preliminary.is_empty() || diag_array.len() == diag_array_size as usize,
            "the reference frame loop would run without the worker's diagonal table (subject {s_idx})"
        );

        // The frame loop of the subject (`frame_chunks::search_subject_frames`): each preliminary
        // frame's chunks, scanned by the word finder (`word_finder::scan_chunk`) and merged into
        // the frame's list, which joins `combined_ungapped_hits`.
        frame_chunks::search_subject_frames(
            &statistics.word_finder_cx,
            &frame_chunks::SubjectScan {
                subjects,
                x_soft_subjects,
                x_db_mask: x_db_mask.as_deref(),
                x_lead_subject,
                x_hard_start,
                use_serial_scan_chunks,
                use_parallel_chunks,
                num_threads,
                #[cfg(all(
                    feature = "parallel",
                    any(not(target_arch = "wasm32"), feature = "wasm-threads")
                ))]
                offset_pairs_len,
                lookup_ref,
                s_idx,
                s_len,
                s_frames_preliminary,
                s_frames_listed,
                is_long_sequence,
                collect_hsp_saving_stats,
            },
            offset_pairs,
            diag_array,
            &mut diag_offset,
            frame_chunks::SubjectSums {
                stats_hsp_saved: &mut stats_hsp_saved,
                stats_hsp_filtered_by_cutoff: &mut stats_hsp_filtered_by_cutoff,
                stats_score_distribution: &mut stats_score_distribution,
                combined_ungapped_hits: &mut combined_ungapped_hits,
            },
            sc,
        );
        x_lap.lap(XStage::FrameLoop);

        // Dispatch point 5 of the seed release, the batch pipe's seed-stage end and the helped
        // mode of the linking calls (`subject_link::end_subject_seed_stage`). The guard
        // `_x_helped` ends with the subject.
        let (x_link_on_pool, _x_helped) = subject_link::end_subject_seed_stage(
            x_seed_stage,
            &mut st.diag_array,
            &mut x_pipe_seed,
            combined_ungapped_hits.len(),
            use_parallel,
            x_board_batch.is_some(),
        );
        x_lap.lap(XStage::SeedRelease);

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:561-584
        // This snapshot records internal frame-relative HSPs immediately after
        // the ungapped extension list is materialized. TBLASTX has no active
        // common-endpoint purge in this ungapped path, so the post-purge
        // diagnostic intentionally records the same NCBI-stage boundary.
        if stage_dump::enabled() {
            stage_dump::dump_ungapped_hits(
                "after_initial_ungapped_extension",
                &combined_ungapped_hits,
            );
            stage_dump::dump_ungapped_hits("after_common_endpoint_purge", &combined_ungapped_hits);
        }

        // NCBI-style subject frame base offsets for sum-statistics linking
        // (`subject_link::subject_frame_bases`).
        let subject_frame_bases = subject_link::subject_frame_bases(s_frames_listed);
        // Nothing after this reads the preliminary frames (the seed stage has ended); they are
        // freed before the first linking call, where the heap peaks.
        drop(s_frames_preliminary_owned);

        // What the two linking calls and the stages between and after them read
        // (subject_link.rs).
        let link_args = subject_link::SubjectLinkArgs {
            linking_params_for_cutoff: &linking_params_for_cutoff,
            linking_params: linking_params.as_ref(),
            contexts_ref,
            subject_frame_bases: &subject_frame_bases,
            length_adj_per_context: statistics.length_adj_per_context,
            eff_searchsp_per_context: statistics.eff_searchsp_per_context,
            x_link_on_pool,
        };
        let stage_args = subject_link::SubjectStageArgs {
            contexts_ref,
            cutoff_scores: statistics.cutoff_scores,
            evalue_threshold,
            timing_enabled,
            reeval_ns: &reeval_ns,
            reeval_calls: &reeval_calls,
            linking_ns: &linking_ns,
            linking_calls: &linking_calls,
            diag_enabled,
            diagnostics: &diagnostics,
            debug_output_filter,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899
        // NCBI links and prelim-evalue-reaps the raw ungapped HSP list inside
        // s_BlastSearchEngineCore before the outer translated-subject path
        // reevaluates ambiguities and calls BLAST_LinkHsps again.
        //
        // A list of the one-hit word finder (`-window_size 0`) that holds an HSP of length 0 or
        // less links with NCBI's `Int4` ends and keeps those HSPs up to the re-evaluation's fetch;
        // without sum statistics the HSPs get their own E-values
        // (`subject_link::first_link_subject_hits`).
        x_link_timer.arm(LinkCall::First);
        let prelinked_ungapped_hits =
            subject_link::first_link_subject_hits(&link_args, combined_ungapped_hits, window);
        x_link_timer.disarm();
        x_lap.lap(XStage::Link1);
        // The sort after the first linking call and the reap by the preliminary E-value
        // (`subject_link::sort_and_reap_after_first_link`).
        let mut prelinked_ungapped_hits = subject_link::sort_and_reap_after_first_link(
            prelinked_ungapped_hits,
            &link_args,
            &stage_args,
            window,
            &mut x_lap,
        );
        // The re-evaluation's fetch of a subject with HSPs, which the negative seqid list may
        // exclude before its letters are read (`subject_loop::SubjectEmit::reevaluation_fetch_keeps`).
        if !prelinked_ungapped_hits.is_empty() && !subject_emit.reevaluation_fetch_keeps(s_idx) {
            prelinked_ungapped_hits.clear();
        }

        // A subject with ambiguous bases gets the frames of its letters here, after its
        // preliminary frames were freed, when HSPs are left for the re-evaluation (none are read
        // otherwise).
        let x_letter_frames: Vec<QueryFrame>;
        let (s_frames, s_frames_report): (&[QueryFrame], &[QueryFrame]) = if x_letter_frames_later {
            x_letter_frames = if prelinked_ungapped_hits.is_empty() {
                Vec::new()
            } else {
                match subjects.x_letter_frames(s_idx, &db_code, x_kept.take(), parallel_pool) {
                    Ok(frames) => frames,
                    Err(error) => {
                        x_read_failure.fail(s_idx, error);
                        st.hits.clear();
                        subject_emit.emit(st, s_idx);
                        return;
                    }
                }
            };
            x_lap.lap(XStage::Translate);
            (&x_letter_frames, &x_letter_frames)
        } else {
            (&s_frames, s_frames_report)
        };
        // The HSPs of length 0 or less, which NCBI's re-evaluation deletes without reading them
        // (`subject_link::drop_unread_int4_inverted`).
        subject_link::drop_unread_int4_inverted(window, &mut prelinked_ungapped_hits);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2699-2705
        // The re-evaluation of HSPs on a subject (its `-subject_loc` range) of fewer than 12 bases
        // reads a frame NCBI never translates (`subject_loop::SubjectEmit::refuse_untranslated_frame`):
        // the batch fails, and the subject goes on without HSPs to its end, which emits it.
        if !prelinked_ungapped_hits.is_empty()
            && crate::core::blast_hits::target_translation_never_made(s_len)
        {
            subject_emit.refuse_untranslated_frame(s_idx);
            prelinked_ungapped_hits.clear();
        }
        // The re-evaluation with the subject's letters (`subject_link::reevaluate_subject_hits`).
        let ungapped_hits = subject_link::reevaluate_subject_hits(
            sc,
            prelinked_ungapped_hits,
            (s_frames, s_frames_report),
            &stage_args,
            collect_hsp_saving_stats,
            &mut stats_hsp_filtered_by_reeval,
            &mut x_lap,
        );

        if !ungapped_hits.is_empty() {
            // The stages after the re-evaluation, up to the subject's final HSPs in `st.hits`
            // (`subject_report::report_subject_hits`).
            subject_report::report_subject_hits(
                sc,
                ungapped_hits,
                subject_debug::HspSavingStats {
                    collect_hsp_saving_stats,
                    stats_hsp_saved,
                    stats_hsp_filtered_by_cutoff,
                    stats_hsp_filtered_by_reeval,
                    stats_hsp_filtered_by_hsp_test,
                    stats_score_distribution: &mut stats_score_distribution,
                    subject_len_nucl,
                    cutoff_score_min: statistics.cutoff_score_min,
                },
                &subject_report::SubjectReportArgs {
                    link: &link_args,
                    stage: &stage_args,
                    x_link_timer: &x_link_timer,
                    s_frames,
                    s_frames_report,
                    s_len,
                },
                &mut x_lap,
                &mut st.hits,
            );
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1475
        bar.inc(1);
        st.diag_offset = diag_offset;
        subject_emit.emit(st, s_idx);
    };
    // No NCBI counterpart: LOSAT_TIMING, the clock before the subject loop (x_search_timing.rs).
    let x_t_subjects = x_times.now();

    // The subject loop: `process_subject` for every subject of the batch, on the pool's threads
    // or on this one (`subject_loop::run_subject_loop`).
    subject_loop::run_subject_loop(
        &subject_loop::SubjectLoop {
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            use_parallel,
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            use_serial_scan_chunks,
            subjects,
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            parallel_pool,
            offset_pairs_len,
            x_worker_diag_cells,
            window,
            sc,
            tx_opt: &tx_opt,
            #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
            x_board_batch: &x_board_batch,
            #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
            x_board_unit_path,
            x_seed_end,
            x_board,
        },
        process_subject,
    );

    // EXPERIMENT (LOSAT_X_TBXBOARD): the batch leaves the board once its subject loop has ended
    // (`XEndBatch` removes it again when the search returns, which then finds nothing).
    if let Some((board, batch)) = &x_board_batch {
        board.end_batch(batch);
    }
    // No NCBI counterpart: LOSAT_TIMING, the clock after the subject loop (x_search_timing.rs).
    let x_t_collect = x_times.now();
    // Close channel so the writer can exit.
    if let Some(tx) = tx_opt {
        drop(tx);
    }

    bar.finish();
    // The batch's hit lists in report order (`batch_finish::collect_hits`).
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let hits = batch_finish::collect_hits(writer, local_collector);
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let hits = batch_finish::collect_hits(local_collector);
    if diag_enabled {
        print_diagnostics_summary(&diagnostics);
    }

    // EXPERIMENT (LOSAT_X_TBXPIPE): the block's lines, printed here, or kept in the batch's result
    // for the batch loop when the pipe runs this search (`x_seed_end`).
    let mut x_timing = batch_finish::timing_lines(&batch_finish::TimingInputs {
        timing_enabled,
        t_search_start,
        scan_ns: &scan_ns,
        scan_calls: &scan_calls,
        ungapped_ns: &ungapped_ns,
        ungapped_calls: &ungapped_calls,
        reeval_ns: &reeval_ns,
        reeval_calls: &reeval_calls,
        linking_ns: &linking_ns,
        linking_calls: &linking_calls,
        t_read_queries,
        t_build_lookup,
        t_read_subjects,
        t_total,
        x_times: &x_times,
        x_t_subjects,
        x_t_collect,
        x_link_timer: &x_link_timer,
    });
    if let Some(error) = x_read_failure.take() {
        return Err(error);
    }
    if x_seed_end.is_none() {
        for line in x_timing.drain(..) {
            crate::report::ostream::diag_line!("{line}");
        }
    }
    Ok(TblastxBatch {
        hits,
        searched: true,
        queries: query_stats,
        x_timing,
        good_init_extends: extensions.load(AtomicOrdering::Relaxed),
        fetched_utf8: fetch_excluded
            .as_ref()
            .and_then(crate::algorithm::common::database::FetchExcluded::take_utf8),
    })
}

#[cfg(test)]
#[path = "run_impl_tests.rs"]
mod tests;
