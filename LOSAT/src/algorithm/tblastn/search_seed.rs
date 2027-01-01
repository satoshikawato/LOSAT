//! Internal TBLASTN protein lookup and translated-subject seed stage: the scan plan and the
//! per-unit scan of the preliminary search.

use crate::algorithm::blastp::encoding::{
    encode_protein_query_frame_with_seg, encode_protein_query_frame_with_seg_timed,
};
use crate::algorithm::common::translated_chunks::{
    frame_length, x_unmasked_chunks, TranslatedChunk, NCBI_FRAMES,
};
use crate::algorithm::tblastx::blast_aascan::BlastOffsetPair;
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
    x_bx_build_compressed_lookup, x_s4, XBxCompressedLookup, XCompressedLookup, XS4Table, X_TBLASTN,
};

/// PROBE TBN-C6-S4: dev's table, or BLASTX's.
pub(super) enum XTbnTable {
    Dev(XCompressedLookup),
    S4(XS4Table),
}
#[cfg(test)]
use crate::algorithm::tblastx::lookup::{build_ncbi_lookup, build_ncbi_lookup_for_profile};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::cli::NativeError;
use crate::config::ScoringMatrix;
#[cfg(test)]
use crate::stats::lookup_protein_params_ungapped;
use crate::utils::genetic_code::GeneticCode;
use crate::utils::matrix::ncbistdaa;
use crate::utils::seg::SegParams;
use anyhow::Result;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:486-502;
// c++/src/algo/blast/api/blast_setup_cxx.cpp:655-657;
// c++/src/algo/blast/core/blast_filter.c:1241-1256;
// c++/src/algo/blast/core/blast_setup.c:614-638:
// query lowercase spans join the filtering locations; their complement
// defines lookup segments, and hard masking replaces those residues with X.
// Keep the unmasked copy for identity calculation after traceback.
pub(super) fn encode_tblastn_lookup_query(
    query: &[u8],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
) -> QueryFrame {
    encode_tblastn_lookup_query_with(query, seg, mask_lowercase, false)
}

/// `encode_tblastn_lookup_query`; with LOSAT_TIMING the encoding and the SEG go to the common
/// line (utils/xtiming.rs). For the driver's query preparation on the calling thread only.
pub(super) fn encode_tblastn_lookup_query_timed(
    query: &[u8],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
) -> QueryFrame {
    encode_tblastn_lookup_query_with(query, seg, mask_lowercase, true)
}

fn encode_tblastn_lookup_query_with(
    query: &[u8],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
    timed: bool,
) -> QueryFrame {
    let mut frame = if timed {
        encode_protein_query_frame_with_seg_timed(query, seg)
    } else {
        encode_protein_query_frame_with_seg(query, seg)
    };
    if !mask_lowercase {
        return frame;
    }
    let mut start = None;
    for (index, &residue) in query.iter().enumerate() {
        if residue.is_ascii_lowercase() {
            start.get_or_insert(index);
        } else if let Some(left) = start.take() {
            frame.seg_masks.push((left, index));
        }
    }
    if let Some(left) = start {
        frame.seg_masks.push((left, query.len()));
    }
    if frame.seg_masks.is_empty() {
        return frame;
    }
    frame.seg_masks.sort_unstable_by_key(|&(left, _)| left);
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (left, right) in frame.seg_masks.drain(..) {
        if let Some(last) = merged.last_mut() {
            if left <= last.1 {
                last.1 = last.1.max(right);
                continue;
            }
        }
        merged.push((left, right));
    }
    frame.seg_masks = merged;
    if frame.aa_seq_nomask.is_none() {
        frame.aa_seq_nomask = Some(frame.aa_seq.clone());
    }
    let mut letters = frame.aa_seq.to_vec();
    for &(left, right) in &frame.seg_masks {
        letters[1 + left..1 + right].fill(ncbistdaa::X);
    }
    frame.aa_seq = letters.into();
    frame
}

/// The runs of lower-case letters of `query`, as half-open intervals, appended to `out`.
fn push_lowercase_runs(query: &[u8], out: &mut Vec<(usize, usize)>) {
    let mut start = None;
    for (index, &residue) in query.iter().enumerate() {
        if residue.is_ascii_lowercase() {
            start.get_or_insert(index);
        } else if let Some(left) = start.take() {
            out.push((left, index));
        }
    }
    if let Some(left) = start {
        out.push((left, query.len()));
    }
}

/// The SEG intervals of `query` and, with `mask_lowercase`, its lower-case runs (half-open,
/// unsorted, not joined), for the masks of the BLAST XML report, which joins them as NCBI's
/// `BlastSeqLocCombine` of `filter_out` with 0 does: overlapping intervals only. The search's list
/// (`encode_tblastn_lookup_query`) also joins adjacent ones; that changes no masked letter,
/// but NCBI's XML mask loop (`s_MaskQuerySeq`) leaves a letter unmasked where one interval
/// ends on the second-last column of an alignment segment and the next begins on its last.
pub(super) fn tblastn_report_mask_intervals(
    query: &[u8],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
) -> Vec<(usize, usize)> {
    let mut intervals = encode_protein_query_frame_with_seg(query, seg).seg_masks;
    if mask_lowercase {
        push_lowercase_runs(query, &mut intervals);
    }
    intervals
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:141-150
// Pairs the query and subject seed offsets (`q_off`, `s_off`) of `qs_offsets`.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:808-812:
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Seed {
    pub frame: i8,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:241-250:
    // backup.offset identifies this chunk before WordFinder returns local offsets.
    pub chunk_offset: u32,
    pub query_offset: u32,
    pub subject_offset: u32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
// NCBI translates the subject into its six frames once, then calls WordFinder for each frame and
// chunk with a read-only lookup table. XScanPlan holds what those calls need (the lookup table and
// the translated frames with their chunks and scan ranges) so that every unit can be scanned on its
// own.
// The scan state of the preliminary search, built once.  NCBI c++/src/algo/blast/core/
// blast_engine.c:478-500, 804-841 calls WordFinder once per unit; the lookup table is read-only
// there.
pub(super) struct XScanPlan {
    pub lookup: XPlanLookup,
    pub subject: std::sync::Arc<XSubjectPlan>,
    pub pair_capacity: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:93-108
/// The lookup table of a scan plan: the standard table (`eAaLookupTable`), or the compressed
/// table of word sizes 5 to 7 (`eCompressedAaLookupTable`, tblastn-fast).
pub(super) enum XPlanLookup {
    Aa(std::sync::Arc<crate::algorithm::tblastx::lookup::BlastAaLookupTable>),
    Compressed(std::sync::Arc<XTbnTable>),
}

/// The compressed lookup table of a query set (word sizes 5 to 7), kept for all its subjects as
/// `XQuerySide` keeps the standard table: the first subject that needs it builds it while the
/// others wait. A build that fails with LOSAT's own failure (`NativeError`: out of memory, where
/// the table's cells cannot grow) keeps that failure, and every later subject returns it without
/// building again. A refusal (no table of these options) is returned to that subject and leaves
/// nothing behind.
#[derive(Default)]
pub(super) struct XCompressedSide {
    /// The outcome of the query set's one build: the table, or the build's `NativeError`.
    table: std::sync::OnceLock<Result<std::sync::Arc<XTbnTable>, NativeError>>,
    /// Held while `table` is being built (on the builder's thread alone: no pool task waits on
    /// it while it runs others).
    in_progress: std::sync::Mutex<()>,
}

// No NCBI counterpart: builds the table once for the subjects of a query batch, as NCBI builds it
// once before them (blast_aux_priv.cpp:206-213); it does not change any value NCBI computes.
impl XCompressedSide {
    fn table(
        &self,
        build: impl FnOnce() -> Result<XTbnTable>,
    ) -> Result<std::sync::Arc<XTbnTable>> {
        if let Some(outcome) = self.table.get() {
            return Ok(outcome.clone()?);
        }
        let _in_progress = self
            .in_progress
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(outcome) = self.table.get() {
            return Ok(outcome.clone()?);
        }
        let outcome = match build() {
            Ok(built) => Ok(std::sync::Arc::new(built)),
            Err(error) => Err(error.downcast::<NativeError>()?),
        };
        Ok(self.table.get_or_init(|| outcome).clone()?)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:104-108
/// The compressed lookup table of the query set (word sizes 5 to 7, `threshold` in its units,
/// `stage_d_pipeline::lookup_threshold`): the masked query frames of the standard table
/// (`x_scan_plan`), their concatenation and lookup segments as the standard table takes them (the
/// coordinates of the word finder's query, `x_lookup_query_for_profile`), and
/// blastp-fast's builders of NCBI's one table of the query batch (`x_tbn_build_compressed_lookup`:
/// the flat table, or the reference one with `LOSAT_X_BPCLUT=0`) on this thread, with as many
/// overflow banks as its words need (approved exception Q-BANK, `compressed_list_get_new_cell`). A
/// matrix other than BLOSUM62 takes the same builders with its own words
/// (`x_tbn_build_compressed_lookup_of`).
fn x_build_compressed(
    queries: &[&[u8]],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
    threshold: i32,
    matrix: ScoringMatrix,
    word_length: usize,
    // The query set's frames as the table's query, made once for the batch (`x_scan_plan`).
    x_frames: Option<&[QueryFrame]>,
) -> Result<XTbnTable> {
    use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
        x_tbn_build_compressed_lookup, x_tbn_build_compressed_lookup_of,
    };
    let query_frames: Vec<_> = match x_frames {
        Some(frames) => frames.iter().map(|frame| vec![frame.clone()]).collect(),
        None => queries
            .iter()
            .map(|query| vec![encode_tblastn_lookup_query(query, seg, mask_lowercase)])
            .collect(),
    };
    let (query, locations) =
        crate::algorithm::tblastx::lookup::x_lookup_query_for_profile(&query_frames, word_length);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310
    // Dispatch point: the words of BLOSUM62 (the default) or of the search's other matrix.
    if x_s4() > 0 && matrix == ScoringMatrix::Blosum62 {
        let built = match word_length {
            5 => x_bx_build_compressed_lookup::<5>(threshold, &query, &locations, 1),
            6 => x_bx_build_compressed_lookup::<6>(threshold, &query, &locations, 1),
            _ => x_bx_build_compressed_lookup::<7>(threshold, &query, &locations, 1),
        };
        return Ok(XTbnTable::S4(XS4Table(built.expect("word sizes 5 to 7")?)));
    }
    let built = if matrix == ScoringMatrix::Blosum62 {
        x_tbn_build_compressed_lookup(word_length, threshold, &query, &locations)
    } else {
        x_tbn_build_compressed_lookup_of(matrix, word_length, threshold, &query, &locations, 1)
    };
    Ok(XTbnTable::Dev(built.ok_or_else(|| {
        anyhow::anyhow!(
            "-word_size {word_length} (the compressed lookup table) is not supported by LOSAT's TBLASTN"
        )
    })??))
}

/// The compressed table of a scan plan (`x_scan_plan`, word sizes 5 to 7) and its longest chain,
/// built once for the query set (`XCompressedSide`). Cold and not inlined, so that the standard
/// table's plan keeps its code.
#[cold]
#[inline(never)]
fn x_compressed_plan_lookup(
    x_compressed: &XCompressedSide,
    queries: &[&[u8]],
    seg: Option<&SegParams>,
    mask_lowercase: bool,
    threshold: i32,
    matrix: ScoringMatrix,
    word_length: usize,
    x_frames: Option<&[QueryFrame]>,
) -> Result<(XPlanLookup, i32)> {
    let table = x_compressed.table(|| {
        x_build_compressed(
            queries,
            seg,
            mask_lowercase,
            threshold,
            matrix,
            word_length,
            x_frames,
        )
    })?;
    let longest_chain = match &*table {
        XTbnTable::Dev(XCompressedLookup::Reference(table)) => table.longest_chain,
        XTbnTable::Dev(XCompressedLookup::Flat(table)) => table.longest_chain,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Reference(table))) => table.longest_chain,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Flat(table))) => table.longest_chain,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Wide(table))) => table.longest_chain,
    };
    Ok((XPlanLookup::Compressed(table), longest_chain))
}

/// The word length of a compressed table (`BlastCompressedAaLookupTable::word_length`).
fn x_compressed_word_length(table: &XTbnTable) -> i32 {
    match table {
        XTbnTable::Dev(XCompressedLookup::Reference(table)) => table.word_length,
        XTbnTable::Dev(XCompressedLookup::Flat(table)) => table.word_length,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Reference(table))) => table.word_length,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Flat(table))) => table.word_length,
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Wide(table))) => table.word_length,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1058,1063-1064,1080-1090
// NCBI writes the six frames of a subject one after another into one buffer of about two bytes per
// base, `frame_offsets` telling where each starts.
/// One translated frame of a subject plan: its residues and a sentinel at both ends are
/// `aa_len + 2` bytes, in the plan's one buffer from `start` on, or a buffer of their own in the plan
/// of a long subject (`XPlanBuffers::long`; `XSubjectPlan::aa_seq` reads either).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct XFrame {
    pub frame: i8,
    pub aa_len: usize,
    pub orig_len: usize,
    pub start: usize,
}

impl XFrame {
    /// The frame's bytes in the one buffer of a plan (`XPlanBuffers::residues`).
    pub(super) fn bytes(&self) -> std::ops::Range<usize> {
        self.start..self.start + self.aa_len + 2
    }
}

/// The frames of a subject in NCBI's order (six; fewer for a subject of 3 or 4 bases, none for a
/// shorter one).
#[derive(Default)]
pub(super) struct XFrames {
    list: [XFrame; 6],
    count: usize,
}

impl std::ops::Deref for XFrames {
    type Target = [XFrame];

    fn deref(&self) -> &[XFrame] {
        &self.list[..self.count]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1080-1090
impl XFrames {
    /// The frames of a subject of `length` bases.
    pub(super) fn of(length: usize) -> Self {
        let mut frames = Self::default();
        for frame in NCBI_FRAMES {
            if let Some(aa_len) = frame_length(length, frame) {
                frames.list[frames.count] = XFrame {
                    frame,
                    aa_len,
                    orig_len: length,
                    start: frames.residue_bytes(),
                };
                frames.count += 1;
            }
        }
        frames
    }

    /// The bytes of the frames with their sentinels.
    pub(super) fn residue_bytes(&self) -> usize {
        self.last().map_or(0, |frame| frame.bytes().end)
    }

    /// The length of frame -1 (0 without one), which the ranges of the negative frames are
    /// reflected by (`translated_frame_ranges`).
    pub(super) fn negative_first_length(&self) -> usize {
        self.iter()
            .find(|frame| frame.frame == -1)
            .map_or(0, |frame| frame.aa_len)
    }
}

/// One (frame, chunk) unit of a plan.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct XUnit {
    /// Index into the plan's frames.
    pub frame: usize,
    pub chunk: TranslatedChunk,
    ranges: XScanRanges,
}

/// The scan ranges of a unit.
#[derive(Clone, Debug, PartialEq, Eq)]
enum XScanRanges {
    /// The one range [0, the chunk's length] of a chunk without soft masking, no block of the heap.
    Whole((i32, i32)),
    Masked(Vec<(i32, i32)>),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:261-274
// Without soft masking each chunk has one range, [0, subject->length].
impl XUnit {
    fn whole(frame: usize, chunk: TranslatedChunk) -> Self {
        let ranges = XScanRanges::Whole((0, chunk.ncbi_length));
        Self {
            frame,
            chunk,
            ranges,
        }
    }

    /// The unit that scans `ranges`, which it keeps.
    pub(super) fn masked(frame: usize, chunk: TranslatedChunk, ranges: Vec<(i32, i32)>) -> Self {
        if ranges == [(0, chunk.ncbi_length)] {
            return Self::whole(frame, chunk);
        }
        Self {
            frame,
            chunk,
            ranges: XScanRanges::Masked(ranges),
        }
    }

    /// Its scan ranges.
    #[inline]
    pub(super) fn ranges(&self) -> &[(i32, i32)] {
        match &self.ranges {
            XScanRanges::Whole(range) => std::slice::from_ref(range),
            XScanRanges::Masked(ranges) => ranges,
        }
    }
}

/// The heap buffers of a plan.
#[derive(Default)]
pub(super) struct XPlanBuffers {
    /// The frames' bytes one after another (`XFrame::start`); empty for a plan without residues
    /// (`x_subject_translate::x_packed_lean_plan`) and for a long one.
    pub residues: Vec<u8>,
    /// The frames' bytes of a long subject's plan, a buffer per frame
    /// (`x_subject_translate::X_JOINED_BYTES`); empty for the others.
    pub long: Vec<Vec<u8>>,
    /// The units in NCBI call order.
    pub units: Vec<XUnit>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500,805-812
// NCBI calls WordFinder frame by frame and, within a frame, chunk by chunk.
impl XPlanBuffers {
    pub(super) const EMPTY: Self = Self {
        residues: Vec::new(),
        long: Vec::new(),
        units: Vec::new(),
    };

    /// The bytes of each of `frames`, the frames of the plan, to be written.
    pub(super) fn parts(&mut self, frames: &XFrames) -> [&mut [u8]; 6] {
        let mut rest = self.residues.as_mut_slice();
        let mut long = self.long.iter_mut();
        std::array::from_fn(|index| match (frames.get(index), long.next()) {
            (None, _) => Default::default(),
            (Some(_), Some(frame)) => frame.as_mut_slice(),
            (Some(frame), None) => {
                let (part, after) = std::mem::take(&mut rest).split_at_mut(frame.aa_len + 2);
                rest = after;
                part
            }
        })
    }

    /// The units of `frames` without soft masking, after those the plan has (none).
    pub(super) fn set_unmasked_units(&mut self, frames: &XFrames) {
        let units = || {
            frames.iter().enumerate().flat_map(|(index, frame)| {
                x_unmasked_chunks(frame.aa_len).map(move |chunk| XUnit::whole(index, chunk))
            })
        };
        self.units.reserve_exact(units().count());
        self.units.extend(units());
    }

    /// The units of `frames` whose chunks and scan ranges `calls` gives, frame by frame.
    pub(super) fn set_masked_units(
        &mut self,
        frames: &XFrames,
        mut calls: impl FnMut(&XFrame) -> Result<Vec<(TranslatedChunk, Vec<(i32, i32)>)>>,
    ) -> Result<()> {
        for (index, frame) in frames.iter().enumerate() {
            let calls = calls(frame)?;
            // The masks of a subject give each frame about as many units: room for this frame's
            // and those to come, so that the list does not move as it grows.
            self.units
                .reserve_exact(calls.len() * (frames.len() - index));
            self.units.extend(
                calls
                    .into_iter()
                    .map(|(chunk, ranges)| XUnit::masked(index, chunk, ranges)),
            );
        }
        self.units.shrink_to_fit();
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
// The six translated frames of one subject and the (frame, chunk, scan range) units in NCBI call
// order.
/// Graduated 2026-10-22 (was `LOSAT_X_TBNSSIDE`): the part of a scan plan that depends on the
/// subject only.
pub(super) struct XSubjectPlan {
    pub frames: XFrames,
    pub(super) buffers: XPlanBuffers,
    /// Made for one use (`x_scan_plan`): its buffers go back to its thread when it is dropped
    /// (`x_subject_translate::x_drop_buffers`).
    pub(super) own: bool,
}

/// Who holds a plan, and so where its buffers come from (`x_subject_translate::x_plan_buffers`).
pub(super) enum XPlanHome {
    /// Made for one use (`x_scan_plan`): the buffers its thread keeps for that.
    Once,
    /// Kept by a store that replaces no page, or whose large buffers are not mapped
    /// (`X_MAPPED_ALLOCATOR`): buffers of its own.
    Search,
    /// Kept by a page of a ring that replaces its pages: large buffers from those of the page it
    /// replaced, others of its own.
    Page(super::x_subject_translate::XPageSpares),
}

// No NCBI counterpart: reads the parts of a plan; it changes no value NCBI computes.
impl XSubjectPlan {
    /// The bytes of frame `index`, its sentinels included; empty in a plan without residues.
    #[inline]
    pub(super) fn aa_seq(&self, index: usize) -> &[u8] {
        if let Some(frame) = self.buffers.long.get(index) {
            return frame;
        }
        if self.buffers.residues.is_empty() {
            return &[];
        }
        &self.buffers.residues[self.frames[index].bytes()]
    }

    /// The units in NCBI call order.
    #[inline]
    pub(super) fn units(&self) -> &[XUnit] {
        &self.buffers.units
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631
// NCBI frees a subject's translation after the subject; a dropped plan made for one use gives its
// buffers to the next such plan of the thread instead.
impl Drop for XSubjectPlan {
    fn drop(&mut self) {
        super::x_subject_translate::x_drop_buffers(std::mem::take(&mut self.buffers), self.own);
    }
}

// No NCBI counterpart: reads LOSAT_X_TBNPAGES once; it changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNPAGES): a switch of the strict set (`utils/xswitch.rs`), on unless it is
/// `0`. With it a search that keeps subject plans (`XSubjectSide::for_batches`: the same searches)
/// keeps them in a ring of pages of `PAGE_SUBJECTS` consecutive subjects
/// (`TranslationPages::Ring`, `ring_pages`), and a reader keeps the page of its previous subject
/// (`TranslationPages::read`). `=0` keeps every plan to the end of the search
/// (`TranslationPages::Whole`).
pub(super) fn x_pages_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNPAGES"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631,772-775
// An NCBI query batch makes its own subject translation and frees it after the subject. Batches
// searched at the same time can share the same values. Sharing is advisory: a reader that falls
// behind translates again, never waits for another batch to advance, and never drops an input
// sequence.
/// EXPERIMENT (LOSAT_X_TBNPAGES): subjects of one page of the ring. With `PAGE_COUNT` and
/// `RING_BYTES` it sizes the ring and chooses no path (`TranslationPages::ring_pages`).
pub(super) const PAGE_SUBJECTS: usize = 32;
/// EXPERIMENT (LOSAT_X_TBNPAGES): the fewest pages of the ring (512 subjects) of a search of more
/// subjects whose plans are more than its threads have in flight.
const PAGE_COUNT: usize = 16;
/// EXPERIMENT (LOSAT_X_TBNPAGES): the bytes of plans such a ring holds where `PAGE_COUNT` pages
/// hold less: short subjects.
const RING_BYTES: u64 = 8 << 20;

type Page = std::sync::Arc<XSubjectSide>;

/// EXPERIMENT (LOSAT_X_TBNPAGES): one cell of the ring.
#[derive(Default)]
pub(super) struct XPageCell {
    /// The page in the ring.
    page: Option<Page>,
    /// The first subjects and handles of the pages replaced here while a reader pinned them. A
    /// batch that comes to such a page puts it back instead of making it again, so the search
    /// never holds two copies of one plan. At most one per reader of the ring; one no reader pins
    /// any more goes at the next replacement in the cell.
    read: Vec<(usize, std::sync::Weak<XSubjectSide>)>,
}

type PageCell = std::sync::Mutex<XPageCell>;

/// The subject plans of one search (`TranslationPages::for_batches`): one store for all its
/// subjects (`LOSAT_X_TBNPAGES=0`), or (EXPERIMENT, LOSAT_X_TBNPAGES) a ring of pages of
/// `PAGE_SUBJECTS` consecutive subjects (page `oid / PAGE_SUBJECTS` in cell `page % cells`). A
/// reader pins the page of its subject (`acquire`, `read`) through the subject's length, plan
/// decision, translation and scan; a page that a later one replaced in its cell is freed when its
/// last reader drops it, and gives its kept bytes back to the search's budget. A batch that comes
/// to a replaced page while a reader still pins it takes that page (`XPageCell::read`), so every
/// page is alive at most once and the ring holds no plan twice: never more plans than the store of
/// the whole search. The ring's live pages (at most the cells and the pages the threads pin) share
/// the search's `KEEP_LIMIT`.
pub(super) enum TranslationPages {
    Whole(XSubjectSide),
    Ring {
        /// The ring's own number in the process (`X_RINGS`): a page a thread kept from another
        /// ring is never read for this one (`read`).
        id: u64,
        subjects: usize,
        gencode: u8,
        mask_lowercase: bool,
        cells: Box<[PageCell]>,
        /// Kept bytes of the live pages of the search, within `limit`.
        budget: std::sync::Arc<std::sync::atomic::AtomicUsize>,
        limit: usize,
        /// Whether the ring has fewer pages than the subjects fill, so that it replaces them.
        replaces: bool,
    },
}

/// The store of one subject as `TranslationPages::acquire` and `read` hand it out.
pub(super) enum XPage<'a> {
    Whole(&'a XSubjectSide),
    Ring(Page),
    /// `TranslationPages::read`: the page of a reader, which the thread keeps for its next subject
    /// when the handle is dropped.
    Read(XReadPage),
}

/// EXPERIMENT (LOSAT_X_TBNPAGES): a reader's page of ring `ring`; dropped, it becomes the page this
/// thread keeps (`X_READER_PAGE`).
pub(super) struct XReadPage {
    ring: u64,
    /// `Some` until the handle is dropped.
    page: Option<Page>,
}

// No NCBI counterpart: keeps a handle of a cached store for the thread's next subject; it changes
// no value NCBI computes.
impl Drop for XReadPage {
    fn drop(&mut self) {
        if let Some(page) = self.page.take() {
            let ring = self.ring;
            // A page the thread kept meanwhile (a subject searched inside this one's) is
            // dropped here, outside any lock; a thread that is ending keeps nothing.
            let replaced = X_READER_PAGE.try_with(|kept| kept.replace(Some((ring, page))));
            drop(replaced);
        }
    }
}

thread_local! {
    /// EXPERIMENT (LOSAT_X_TBNPAGES): the page of this thread's previous subject and its ring.
    static X_READER_PAGE: std::cell::Cell<Option<(u64, Page)>> =
        const { std::cell::Cell::new(None) };
}

/// The number of the next ring of the process (`TranslationPages::Ring::id`).
static X_RINGS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

// No NCBI counterpart: releases a cached store at the end of a thread's loop over subjects; it
// changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNPAGES): drops the page this thread kept from its previous subject, at the
/// end of its loop over the subjects of a batch or over the chunks of a flow. A thread that read no
/// ring keeps none, and this does nothing.
pub(super) fn x_leave_page() {
    if let Ok(Some((_, page))) = X_READER_PAGE.try_with(std::cell::Cell::take) {
        page.left();
    }
}

/// Calls `x_leave_page` when it goes out of scope.
pub(super) struct XLeavePage;

// No NCBI counterpart: see `x_leave_page`.
impl Drop for XLeavePage {
    fn drop(&mut self) {
        x_leave_page();
    }
}

impl std::ops::Deref for XPage<'_> {
    type Target = XSubjectSide;

    fn deref(&self) -> &XSubjectSide {
        match self {
            Self::Whole(side) => side,
            Self::Ring(page) => page,
            Self::Read(read) => read
                .page
                .as_deref()
                .expect("a reader's page is held until its handle is dropped"),
        }
    }
}

// No NCBI counterpart: the methods below keep and hand out the stores of cached subject plans (a
// memo of x_build_subject); they change no value NCBI computes.
impl TranslationPages {
    /// The store of a search of `batches` query batches, or `None` where it keeps none: exactly
    /// where `XSubjectSide::for_batches` gives none. With `LOSAT_X_TBNPAGES` the store is the
    /// ring (of `ring_pages`; `in_flight` is `XSubjectSide::kept_within_threads` of the search),
    /// `=0` the store of the whole search.
    pub(super) fn for_batches(
        on: bool,
        in_flight: bool,
        batches: usize,
        subjects: usize,
        total_bases: usize,
        gencode: u8,
        mask_lowercase: bool,
    ) -> Option<Self> {
        let pages = x_pages_on().then(|| Self::ring_pages(in_flight, subjects, total_bases));
        Self::for_batches_in(pages, on, batches, subjects, gencode, mask_lowercase)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631
    // NCBI holds the translations of the subjects its threads are on. No NCBI counterpart for the
    // number of pages: it decides how long a translation is kept, not its values.
    /// EXPERIMENT (LOSAT_X_TBNPAGES): the pages of the ring of a search of `subjects` subjects of
    /// `total_bases` bases, never more than one for every `PAGE_SUBJECTS` subjects.
    /// Where the plans of all of them are no more than the threads of the search could have in
    /// flight (`in_flight`, `XSubjectSide::kept_within_threads`, the rule by which the store is
    /// kept between batches searched one after another), the ring has that many and evicts none:
    /// it keeps what the store of the whole search keeps, in as much memory. A genome whose long
    /// sequences are most of its bases holds their plans at its peak either way, and evicting
    /// would make them again in every batch. Otherwise the ring has the pages that hold
    /// `RING_BYTES` of plans of the mean length, at least `PAGE_COUNT`.
    fn ring_pages(in_flight: bool, subjects: usize, total_bases: usize) -> usize {
        // What a plan holds beside its residues of two bytes per base: twelve sentinels, its
        // records, one unit per frame, and its slot.
        const FIXED: usize =
            12 + size_of::<XSubjectPlan>() + 6 * size_of::<XUnit>() + size_of::<XSubjectSlot>();
        let every = subjects.div_ceil(PAGE_SUBJECTS);
        if in_flight || every <= PAGE_COUNT {
            return every;
        }
        // In u64: two bytes per base can pass usize where it has 32 bits.
        let mean_plan = 2 * total_bases as u64 / subjects as u64 + FIXED as u64;
        let pages = RING_BYTES / (mean_plan * PAGE_SUBJECTS as u64);
        usize::try_from(pages).map_or(every, |pages| pages.clamp(PAGE_COUNT, every))
    }

    /// `for_batches` with the ring of `pages` pages, or (`None`) the store of the whole search.
    fn for_batches_in(
        pages: Option<usize>,
        on: bool,
        batches: usize,
        subjects: usize,
        gencode: u8,
        mask_lowercase: bool,
    ) -> Option<Self> {
        let pages = match pages {
            Some(pages) if on && batches >= XSubjectSide::KEEP_FROM_BATCHES => pages,
            // Dev's store, or none (with dev's reach marks).
            _ => {
                return XSubjectSide::for_batches(on, batches, subjects, gencode, mask_lowercase)
                    .map(Self::Whole)
            }
        };
        // The ring is the only store wherever a store exists (no rule of its own).
        crate::utils::xreach::x_reach!("LOSAT_X_TBNPAGES", true);
        Some(Self::ring(
            pages,
            subjects,
            gencode,
            mask_lowercase,
            XSubjectSide::KEEP_LIMIT,
        ))
    }

    /// A ring of `pages` empty cells for `subjects` subjects, its live pages within `limit` bytes
    /// of kept plans.
    pub(super) fn ring(
        pages: usize,
        subjects: usize,
        gencode: u8,
        mask_lowercase: bool,
        limit: usize,
    ) -> Self {
        let pages = pages.max(1);
        Self::Ring {
            id: X_RINGS.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            subjects,
            gencode,
            mask_lowercase,
            cells: (0..pages).map(|_| PageCell::default()).collect(),
            budget: std::sync::Arc::default(),
            limit,
            replaces: pages < subjects.div_ceil(PAGE_SUBJECTS),
        }
    }

    // Keep this handle through the length check, lean/full decision, translation and scan of the
    // same subject: they must all see the same reservation even when a later page has replaced
    // the directory entry. Only the publication of a page is locked; no database access, plan
    // construction, wait on a OnceLock or destruction of a plan takes place with the lock held.
    /// The store of subject `oid`, or `None` past the subjects of the search.
    pub(super) fn acquire(&self, oid: usize) -> Option<XPage<'_>> {
        let (subjects, gencode, mask_lowercase, cells, budget, limit, replaces) = match self {
            Self::Whole(side) => return (oid < side.slots.len()).then_some(XPage::Whole(side)),
            Self::Ring {
                subjects,
                gencode,
                mask_lowercase,
                cells,
                budget,
                limit,
                replaces,
                ..
            } => (
                *subjects,
                *gencode,
                *mask_lowercase,
                cells,
                budget,
                *limit,
                *replaces,
            ),
        };
        if oid >= subjects {
            return None;
        }
        let number = oid / PAGE_SUBJECTS;
        let first = number * PAGE_SUBJECTS;
        let mut entry = cells[number % cells.len()]
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(page) = entry.page.as_ref().filter(|page| page.first == first) {
            return Some(XPage::Ring(Page::clone(page)));
        }
        // The page itself where a reader still pins it (only its own handle is upgraded: another
        // page's last handle must not be dropped with the lock held), else a new one.
        let pinned = entry
            .read
            .iter()
            .find(|(replaced, _)| *replaced == first)
            .and_then(|(_, page)| page.upgrade());
        let page = pinned.unwrap_or_else(|| {
            let length = (subjects - first).min(PAGE_SUBJECTS);
            let mut side =
                XSubjectSide::with_limit(length, gencode, mask_lowercase, limit).sharing(budget);
            side.first = first;
            if replaces {
                side.home = XPlanHome::of_page();
            }
            Page::new(side)
        });
        entry
            .read
            .retain(|(replaced, page)| *replaced != first && page.strong_count() > 0);
        let old = entry.page.replace(Page::clone(&page));
        // A handle beside the cell's is a reader's: new ones are made only from the cell, under its
        // lock, or by the reader itself.
        if let Some(old) = old.as_ref().filter(|old| Page::strong_count(old) > 1) {
            entry.read.push((old.first, Page::downgrade(old)));
        }
        drop(entry);
        // The page it replaced goes (when no reader pins it) after the lock is released.
        if let Some(old) = old.and_then(Page::into_inner) {
            page.replacing(old);
        }
        Some(XPage::Ring(page))
    }

    /// The store of subject `oid` for a reader that searches the subjects of its batch in order:
    /// `acquire`, but the page the thread kept from its previous subject while `oid` is on it,
    /// without the cell's lock or a new handle (one lock and one handle per page instead of per
    /// subject). A page another batch replaced in its cell meanwhile stays the reader's: the rest
    /// of its subjects' plans are made in it (the bound of the pages readers pin), also for a batch
    /// that comes to the page later (`XPageCell::read`). The whole store
    /// is read as `acquire` reads it.
    pub(super) fn read(&self, oid: usize) -> Option<XPage<'_>> {
        let Self::Ring { id, .. } = self else {
            return self.acquire(oid);
        };
        let id = *id;
        let kept = X_READER_PAGE.try_with(std::cell::Cell::take).ok().flatten();
        let page = match kept {
            Some((ring, page)) if ring == id && page.has_subject(oid) => page,
            other => {
                // The page of the previous subject goes before the cell is locked.
                if let Some((_, page)) = other {
                    page.left();
                }
                match self.acquire(oid)? {
                    XPage::Ring(page) => page,
                    other => return Some(other),
                }
            }
        };
        Some(XPage::Read(XReadPage {
            ring: id,
            page: Some(page),
        }))
    }

    /// The budget the pages of a ring share, for tests.
    #[cfg(test)]
    fn budget(&self) -> Option<std::sync::Arc<std::sync::atomic::AtomicUsize>> {
        match self {
            Self::Whole(_) => None,
            Self::Ring { budget, .. } => Some(std::sync::Arc::clone(budget)),
        }
    }

    /// Kept bytes of the store (the whole one), or of the pages in the cells, for tests.
    #[cfg(test)]
    fn directory_kept_bytes(&self) -> usize {
        match self {
            Self::Whole(side) => side.kept_bytes(),
            Self::Ring { cells, .. } => cells
                .iter()
                .filter_map(|cell| {
                    let cell = cell.lock().unwrap();
                    cell.page.as_ref().map(|page| page.kept_bytes())
                })
                .sum(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
// NCBI translates a subject once per query batch (BLAST_GetAllTranslations in
// s_BlastSearchEngineCore). The translation depends only on the subject, the genetic code and the
// lowercase-masking option, so XSubjectSide keeps it for later batches. A reuse of the same value;
// no value is computed differently.
/// Graduated 2026-10-22 (was `LOSAT_X_TBNSSIDE`; its rule stays: plans are kept from
/// `KEEP_FROM_BATCHES` batches on, up to `KEEP_LIMIT`): the subject plans of one search, by
/// subject index.
///
/// A plan (the six translated frames and their chunks) is a function of the
/// subject, the genetic code and the lowercase-masking option. The search
/// consists of one preliminary stage per query batch, and each of them made
/// the plan of every subject again. The owner of the search creates one value
/// for its fixed list of subjects and options; the first batch that reaches a
/// subject computes its plan, as before, and the later ones read it. Plans are
/// kept only up to a total size (`keeps`: decided from the subject's length by
/// the first batch that reaches it), beyond which they are made per use as the
/// plans of a search without a side are: without residues when the subject is
/// long (LOSAT_X_TBNUNITXLATE, `x_scan_plan`), so that four batches over a
/// genome hold the frames of the chromosomes they are on no more than one does.
/// A search of fewer than `KEEP_FROM_BATCHES` batches gets no value
/// (`for_batches`): one batch has no later reader, and two or three give the
/// time their later readers would save for the memory of the plans. With
/// `LOSAT_X_TBNKEEPFEW` (`keep_few`) a search of more batches that searches them
/// one after another gets none either unless its plans hold no more than its
/// threads could have in flight (`kept_within_threads`): many subjects are
/// translated again for each batch, as NCBI translates them, and few long ones
/// are kept. A search that searches batches side by side keeps them
/// (`stage_d_pipeline::x_searched_side_by_side`).
///
/// With `LOSAT_X_TBNPAGES` (EXPERIMENT) this value is a page of `PAGE_SUBJECTS` subjects of a ring
/// (`TranslationPages::Ring`, `first`), and its plans live while the page is in the ring or a
/// reader pins it (to the end of the search only where every page has a cell); the pages share the
/// search's limit (`budget`).
///
/// Batches can reach a subject at the same time. Whether its plan is kept is
/// decided by one of them while the others wait, and its bytes are added to
/// `kept_bytes` once; the kept plan is then made by one of them while the
/// others wait, so a plan is made once: `kept_bytes` is always the size of the
/// plans the cells hold.
pub(super) struct XSubjectSide {
    gencode: u8,
    mask_lowercase: bool,
    /// The index of the first subject of the cells (a page of `TranslationPages`; 0 for the
    /// whole search).
    first: usize,
    /// One cell per subject.
    slots: Vec<XSubjectSlot>,
    kept_bytes: std::sync::atomic::AtomicUsize,
    /// `KEEP_LIMIT` (a smaller limit in tests).
    limit: usize,
    /// The kept bytes of all live pages of the search (LOSAT_X_TBNPAGES), held within `limit`
    /// (`None`: `kept_bytes` is). A page gives its bytes back when it is dropped.
    budget: Option<std::sync::Arc<std::sync::atomic::AtomicUsize>>,
    /// Where the kept plans' buffers come from: `XPlanHome::Search` or `Page`.
    home: XPlanHome,
}

// No NCBI counterpart: gives a page's reservation back to the search; it changes no value NCBI
// computes.
impl Drop for XSubjectSide {
    fn drop(&mut self) {
        if let Some(budget) = &self.budget {
            budget.fetch_sub(
                *self.kept_bytes.get_mut(),
                std::sync::atomic::Ordering::Relaxed,
            );
        }
    }
}

/// The cell of one subject of `XSubjectSide`: unset until a batch reaches the
/// subject.
#[derive(Default)]
struct XSubjectSlot {
    /// Whether the plan is kept (its bytes reserved within the limit), decided
    /// by the first batch that reaches the subject (`XSubjectSide::keeps`), and the subject's
    /// length (`XSubjectSlot::KEPT` and the bits below it): the later batches do not read the
    /// length of a `-db` sequence (`XSubjectSide::length`).
    kept: std::sync::OnceLock<u32>,
    /// The kept plan, made by the first batch that reaches the subject, or
    /// `None` when it could not be prepared (every later use then makes its
    /// own).
    plan: std::sync::OnceLock<Option<std::sync::Arc<XSubjectPlan>>>,
}

impl XSubjectSlot {
    /// The bit of `kept` that keeps the plan; a length (NCBI's `Int4`) is below it.
    const KEPT: u32 = 1 << 31;
}

// No NCBI counterpart: the methods below keep, count and hand out the cached subject plans (a memo
// of x_build_subject); it does not change any value NCBI computes.
impl XSubjectSide {
    /// Translated residues kept at most (two bytes per subject base).
    pub(super) const KEEP_LIMIT: usize = 256 << 20;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631
    // NCBI frees a subject's translation when the subject has been searched, in every query
    // batch. Below this number of batches the search does the same.
    /// Query batches (20,000 query residues each) from which a search keeps its
    /// subject plans. A kept plan saves the later batches the translation of
    /// its subject and holds the translated residues until the search ends (with
    /// `LOSAT_X_TBNPAGES` while its page is in the ring, `TranslationPages`).
    /// Timed on 28,036 subjects (40.6 Mb) at 4 and 8 threads: the plans hold
    /// 115 MiB, and a search of two, three or four batches without them took a
    /// median of 1.03 to 1.11 of the time with them. The saving does not start
    /// at this number; below it the search gives that time for the memory.
    pub(super) const KEEP_FROM_BATCHES: usize = 4;

    /// EXPERIMENT (LOSAT_X_TBNKEEPFEW): a switch of the strict set (`utils/xswitch.rs`), on
    /// unless it is `0`. With it a search of
    /// `KEEP_FROM_BATCHES` or more batches keeps its plans only when `kept_within_threads`
    /// holds or it searches batches side by side (`stage_d_pipeline::x_searched_side_by_side`).
    pub(super) fn keep_few() -> bool {
        use std::sync::OnceLock;
        static ON: OnceLock<bool> = OnceLock::new();
        *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNKEEPFEW"))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631
    // NCBI frees each subject's translation after the subject, so a search holds the
    // translations of the subjects its threads are on. The kept plans are held where they are no
    // more than that.
    /// EXPERIMENT (LOSAT_X_TBNKEEPFEW): true when the plans of subjects of these lengths hold
    /// no more than `threads` plans of the longest one: no more than the threads of a search
    /// that keeps none can have in flight, each on one subject. A few long subjects (one
    /// genome, a few chromosomes) are kept, and batches searched at the same time share one
    /// plan of each instead of making one per batch. Many subjects searched one batch after
    /// another are not: without the plans the search held 115 MiB less on 28,036 16S subjects
    /// (40.6 Mb) and 309 MiB less on 57,775 zebrafish cDNAs (122 Mb), with five query batches,
    /// and took 0.980-0.994 of the time at 4, 8 and 16 threads (workstation, 2026-10-19:
    /// translating a packed subject again, `LOSAT_X_TBNXLATESIMD`, costs less than holding its
    /// plan; with the frame reuse 0.998 at one thread).
    pub(super) fn kept_within_threads(longest: usize, total: usize, threads: usize) -> bool {
        total <= longest.saturating_mul(threads.max(1))
    }

    pub(super) fn new(subjects: usize, gencode: u8, mask_lowercase: bool) -> Self {
        Self::with_limit(subjects, gencode, mask_lowercase, Self::KEEP_LIMIT)
    }

    /// `new`, with `limit` bytes of kept plans instead of `KEEP_LIMIT`.
    fn with_limit(subjects: usize, gencode: u8, mask_lowercase: bool, limit: usize) -> Self {
        Self {
            gencode,
            mask_lowercase,
            first: 0,
            slots: (0..subjects).map(|_| XSubjectSlot::default()).collect(),
            kept_bytes: std::sync::atomic::AtomicUsize::new(0),
            limit,
            budget: None,
            home: XPlanHome::Search,
        }
    }

    /// This page's plans reserved within the search's `budget` (LOSAT_X_TBNPAGES).
    fn sharing(mut self, budget: &std::sync::Arc<std::sync::atomic::AtomicUsize>) -> Self {
        self.budget = Some(std::sync::Arc::clone(budget));
        self
    }

    /// Takes the large buffers of the plans of `old`, the page this one replaced, which no reader
    /// holds, for its own plans, and drops the rest.
    fn replacing(&self, mut old: Self) {
        if let XPlanHome::Page(spares) = &self.home {
            let plans = old.slots.iter_mut().filter_map(|slot| slot.plan.take()?);
            spares.fill(plans.filter_map(std::sync::Arc::into_inner));
        }
    }

    /// A reader leaves this page: the buffers that still wait are freed. The first of several
    /// readers that make its plans together can leave before the others: theirs are then new ones.
    fn left(&self) {
        if let XPlanHome::Page(spares) = &self.home {
            spares.free();
        }
    }

    /// Reserves `bytes` of a kept plan within the limit (the search's budget for a page of a
    /// ring).
    fn reserve_plan(&self, bytes: usize) -> bool {
        match &self.budget {
            None => Self::reserve(&self.kept_bytes, bytes, self.limit),
            Some(budget) => {
                let kept = Self::reserve(budget, bytes, self.limit);
                if kept {
                    self.kept_bytes
                        .fetch_add(bytes, std::sync::atomic::Ordering::Relaxed);
                }
                kept
            }
        }
    }

    /// Gives back the `bytes` of a plan `reserve_plan` reserved.
    fn release_plan(&self, bytes: usize) {
        self.kept_bytes
            .fetch_sub(bytes, std::sync::atomic::Ordering::Relaxed);
        if let Some(budget) = &self.budget {
            budget.fetch_sub(bytes, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// The subject plans of a search of `batches` query batches, or `None`
    /// when the search keeps none: `on` is false (`LOSAT_X_TBNKEEPFEW` keeps
    /// none, `kept_within_threads`), or there are
    /// fewer than `KEEP_FROM_BATCHES` batches. A kept plan is read by
    /// the batches after the first one that reaches its subject. A search of
    /// fewer batches makes its plans per use and drops them after the subject,
    /// like those `keeps` refuses.
    pub(super) fn for_batches(
        on: bool,
        batches: usize,
        subjects: usize,
        gencode: u8,
        mask_lowercase: bool,
    ) -> Option<Self> {
        // The own side is recorded where a plan is kept or refused (KEEP_LIMIT).
        if on && batches < Self::KEEP_FROM_BATCHES {
            crate::utils::xreach::x_reach!("LOSAT_X_TBNSSIDE", false);
        }
        (on && batches >= Self::KEEP_FROM_BATCHES)
            .then(|| Self::new(subjects, gencode, mask_lowercase))
    }

    /// The cell of subject `oid`, when the side is one of this genetic code
    /// and masking option.
    fn slot(&self, oid: usize, gencode: u8, mask_lowercase: bool) -> Option<&XSubjectSlot> {
        if self.gencode != gencode || self.mask_lowercase != mask_lowercase {
            return None;
        }
        self.slots.get(oid.checked_sub(self.first)?)
    }

    /// Whether subject `oid` is one of the subjects of this store (a page of the ring).
    fn has_subject(&self, oid: usize) -> bool {
        oid.checked_sub(self.first)
            .is_some_and(|index| index < self.slots.len())
    }

    /// Translated residues of a plan: what `KEEP_LIMIT` counts
    /// (`plan_bytes_of`, from the length; this one checks it in tests).
    #[cfg(test)]
    fn plan_bytes(plan: &XSubjectPlan) -> usize {
        plan.buffers.residues.len() + plan.buffers.long.iter().map(Vec::len).sum::<usize>()
    }

    /// `plan_bytes` of the plan of a subject of `length` bases, from the
    /// length alone: the frames `i + 1` and `-(i + 1)` (`i + 3 <= length`)
    /// hold `(length - i) / 3` residues and two sentinels each
    /// (`XFrames::residue_bytes`).
    fn plan_bytes_of(length: usize) -> usize {
        (0..3)
            .filter(|&i| i + 3 <= length)
            .map(|i| ((length - i) / 3 + 2).saturating_mul(2))
            .fold(0usize, usize::saturating_add)
    }

    /// Whether the plan of the subject in `slot`, of `length` bases, is kept:
    /// decided by the first batch that reaches the subject, which reserves
    /// the plan's bytes within the limit (`plan_bytes_of`). A plan that does
    /// not fit is made per use, as the plans of a search without a side are
    /// (`x_scan_plan`; `x_lean_subject` reads the decision before a `-db`
    /// sequence is read for its units).
    fn keeps(&self, slot: &XSubjectSlot, length: usize) -> bool {
        let decided = slot.kept.get_or_init(|| {
            let kept = self.reserve_plan(Self::plan_bytes_of(length));
            // The own side is recorded where a plan is kept or refused.
            crate::utils::xreach::x_reach!("LOSAT_X_TBNSSIDE", kept);
            // A `-db` sequence's length (NCBI's `Int4`) is below the bit; a longer record's is
            // kept saturated (`length` reads `-db` sequences only).
            let length = u32::try_from(length)
                .unwrap_or(u32::MAX)
                .min(XSubjectSlot::KEPT - 1);
            length | if kept { XSubjectSlot::KEPT } else { 0 }
        });
        decided & XSubjectSlot::KEPT != 0
    }

    /// The length of subject `oid` that an earlier search of it gave `keeps` (none before), for
    /// the search's genetic code and masking option: a `-db` sequence whose plan the side keeps
    /// is not read again, not even for its length.
    pub(super) fn length(&self, oid: usize, gencode: u8, mask_lowercase: bool) -> Option<usize> {
        let decided = *self.slot(oid, gencode, mask_lowercase)?.kept.get()?;
        Some((decided & !XSubjectSlot::KEPT) as usize)
    }

    /// True when the plans of subjects of these lengths are all kept: a plan
    /// has six frames of at most `length / 3` residues and two sentinels, so
    /// `2 * length + 12` bounds `plan_bytes`.
    #[cfg(any(feature = "parallel", test))]
    pub(super) fn all_fit(total: usize, subjects: usize) -> bool {
        total
            .saturating_mul(2)
            .saturating_add(subjects.saturating_mul(12))
            <= Self::KEEP_LIMIT
    }

    /// Size of the plans held, for tests.
    #[cfg(test)]
    fn kept_bytes(&self) -> usize {
        self.kept_bytes.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Adds `bytes` to `kept` if the total stays within `limit`. The total
    /// only changes when the plan fits, so a plan that does not fit never
    /// makes another one look too large.
    fn reserve(kept: &std::sync::atomic::AtomicUsize, bytes: usize, limit: usize) -> bool {
        use std::sync::atomic::Ordering;
        kept.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |held| {
            held.checked_add(bytes).filter(|&total| total <= limit)
        })
        .is_ok()
    }

    /// The kept plan of the subject in `slot` (`keeps`, of `length` bases):
    /// made by the first caller and read by the others. When it could not be
    /// made, the first caller gets the error, its bytes are given back, and
    /// every later caller makes its own.
    fn plan(
        &self,
        slot: &XSubjectSlot,
        length: usize,
        build: impl Fn() -> Result<std::sync::Arc<XSubjectPlan>>,
    ) -> Result<std::sync::Arc<XSubjectPlan>> {
        let mut failed = None;
        let kept = slot.plan.get_or_init(|| match build() {
            Ok(plan) => Some(plan),
            Err(error) => {
                self.release_plan(Self::plan_bytes_of(length));
                failed = Some(error);
                None
            }
        });
        if let Some(error) = failed {
            return Err(error);
        }
        match kept {
            Some(plan) => Ok(std::sync::Arc::clone(plan)),
            None => build(),
        }
    }
}

// No NCBI counterpart: the rule of LOSAT_X_TBNUNITXLATE in `x_scan_plan` (its packed arm) for a
// subject that is not read yet; it computes no value NCBI computes.
/// Whether `x_scan_plan` makes the plan of a packed subject of
/// `length` bases without residues (LOSAT_X_TBNUNITXLATE): `x_units_translate` and the plan is
/// made for its use alone (`x_own_plan`). The length is read first, so only a subject long enough
/// for a plan without residues decides here whether its plan is kept; the others decide in
/// `x_scan_plan`, after its check of the subject's length (a subject too short to be searched
/// charges nothing).
pub(super) fn x_lean_subject(
    x_subject: Option<(&XSubjectSide, usize)>,
    length: usize,
    db_gencode: u8,
    mask_lowercase: bool,
) -> bool {
    super::x_subject_translate::x_units_translate(length)
        && x_own_plan(x_subject, length, db_gencode, mask_lowercase)
}

// No NCBI counterpart: where a plan is made for one use (NCBI makes every plan so); it computes
// no value NCBI computes.
/// Whether the plan of subject `oid` of `x_subject`, of `length` bases, is made for its use
/// alone: the search keeps no plans (no side, or one of another genetic code or masking
/// option), or none of this subject (`XSubjectSide::keeps`, decided once per subject).
fn x_own_plan(
    x_subject: Option<(&XSubjectSide, usize)>,
    length: usize,
    db_gencode: u8,
    mask_lowercase: bool,
) -> bool {
    x_subject.is_none_or(|(side, oid)| {
        side.slot(oid, db_gencode, mask_lowercase)
            .is_none_or(|slot| !side.keeps(slot, length))
    })
}

/// No NCBI counterpart: the offset array of `LOSAT_X_TBNPAIRCAP` holds this many entries more
/// than the longest chain, eight times NCBI's OFFSET_ARRAY_SIZE (lookup_wrap.h:119). A scan call
/// that stops on a full array starts again in the next call at the word that did not fit
/// (`x_scan_byte.rs` builds that word's block of candidates again), which costs little per call
/// but adds up at NCBI's size: dmel_b4.faa x zebrafish cDNAs (`-db`) at one thread took 1.0041 of
/// the instructions with 4096 + the longest chain, 1.0016 with 8192 +, 1.0004 with 16384 + and
/// 1.0001 with 32768 + (against 1024 x the longest chain; D14 s1 c1, 2026-10-26). With
/// `LOSAT_X_TBNSCANRESUME` a stopped call keeps its block, and the units that take its scan have
/// NCBI's size (`OFFSET_ARRAY_SIZE`).
const X_PAIR_ROOM: usize = 8 * 4096;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/lookup_wrap.h:119
// NCBI reference (598d8ae6): c++/include/algo/blast/core/lookup_wrap.h:119-119
/// NCBI's OFFSET_ARRAY_SIZE: the offset array of a unit scanned with `LOSAT_X_TBNSCANRESUME` holds
/// this many entries more than the longest chain (GetOffsetArraySize, lookup_wrap.c:264-266).
const OFFSET_ARRAY_SIZE: usize = 4096;

// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes.
/// Whether a plan's offset array holds `X_PAIR_ROOM` + the longest chain entries (at most
/// 1024 x the longest chain, the size without the switch) (`LOSAT_X_TBNPAIRCAP`, read once).
fn x_pair_cap_on() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNPAIRCAP"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
// x_scan_plan does the setup that precedes NCBI's WordFinder calls for one subject (translation,
// scan ranges) and attaches the lookup table of the query set.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:91-100
/// `None` when the subject is too short to be searched.
pub(super) fn x_scan_plan(
    queries: &[&[u8]],
    // EXPERIMENT (LOSAT_X_TBNSTORE): the subject's letters, or its packed store; or a `-db`
    // sequence, read here when its plan is made.
    subject: super::x_subject_store::XPrelimSubject<'_>,
    db_gencode: u8,
    seg: Option<&SegParams>,
    threshold: i32,
    mask_lowercase: bool,
    matrix: ScoringMatrix,
    word_length: usize,
    // Where the table of this query set is kept (`XQuerySide`).
    x_lookup: &std::sync::OnceLock<
        std::sync::Arc<crate::algorithm::tblastx::lookup::BlastAaLookupTable>,
    >,
    // Where the compressed table of this query set is kept (word sizes 5 to 7, `XQuerySide`).
    x_compressed: &XCompressedSide,
    // The search's subject plans and this subject's index among them.
    x_subject: Option<(&XSubjectSide, usize)>,
    // The query set's frames as the table's query (`encode_tblastn_lookup_query` of each query
    // with `seg` and `mask_lowercase`), made once for the batch (`XQuerySide`), when the caller
    // has them.
    x_frames: Option<&[QueryFrame]>,
) -> Result<Option<XScanPlan>> {
    // An unknown genetic code is refused before the subject length is looked at.
    GeneticCode::try_from_id(db_gencode).map_err(anyhow::Error::msg)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1318-1334,1429-1432
    let length = subject.len();
    if length < word_length * 3 + 2 {
        return Ok(None);
    }
    // Everything below that reads the subject.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
    // Translation and chunking of the subject (the shared plan memoises them).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
    // What the shared plan memoises: the subject becomes ncbi2na in one pass and each frame is read
    // from the codon table of its strand, as BLAST_GetAllTranslations does for the compressed
    // subject (tblastn/x_subject_translate.rs). Graduated 2026-10-22 (was LOSAT_X_TBNXLATE).
    // EXPERIMENT (LOSAT_X_TBNSTORE): a packed subject is translated from its packed bases
    // (x_packed_subject_plan); a stage that reads the case of a subject with lower-case letters
    // gets the letters instead. The letters of a subject searched from its letters (the records
    // `run_local` is given, or a set that keeps its letters for a byte without an ncbi4na code)
    // are packed for the plan (`x_plan_store`), and the plan is made from them as for a packed
    // subject.
    // The slot of the subject's kept plan when the search keeps them (the dispatch point below);
    // a plan made for this use only may have no residues (LOSAT_X_TBNUNITXLATE).
    let x_slot = x_subject.and_then(|(side, oid)| {
        side.slot(oid, db_gencode, mask_lowercase)
            .map(|slot| (side, slot))
    });
    // Whether the plan is made for this use alone: the search keeps no plans, or none of this
    // subject (`XSubjectSide::keeps`, decided once per subject; `x_lean_subject` read the same
    // decision before a `-db` sequence was read for its units).
    let x_own = x_slot.is_none_or(|(side, slot)| !side.keeps(slot, length));
    let x_home = match x_slot {
        Some((side, _)) if !x_own => &side.home,
        _ => &XPlanHome::Once,
    };
    let x_build_subject = || -> Result<std::sync::Arc<XSubjectPlan>> {
        use super::x_subject_store::XPrelimSubject;
        use crate::sequence::packed_subject::SubjectNt;
        match subject {
            // The plan is made from the sequence's bytes, read
            // for it (a database sequence has no lower-case letters).
            // In a masked search (`-db_soft_mask`, `-db_hard_mask`; series NP, M4b PR 2) every
            // sequence's units follow from its ranges in bases (`XDbStream::mask_ranges`).
            XPrelimSubject::Stream(stream, oid, _) => stream.with_block(oid, |sequence| {
                let length = sequence.len();
                let ranges = stream.mask_ranges(oid, length)?;
                let db_mask =
                    ranges
                        .as_deref()
                        .map(|ranges| super::x_subject_translate::XDbMaskRanges {
                            ranges,
                            hard: stream.mask().is_some_and(|mask| mask.hard()),
                        });
                super::x_subject_translate::x_packed_bytes_plan(
                    sequence.packed(),
                    length,
                    db_gencode,
                    db_mask,
                    x_home,
                )
            }),
            XPrelimSubject::Nt(SubjectNt::Letters(letters)) => {
                match super::x_subject_store::x_plan_store(letters, mask_lowercase) {
                    Some(store) => super::x_subject_translate::x_packed_subject_plan(
                        &store, db_gencode, x_home,
                    ),
                    None => super::x_subject_translate::x_subject_plan(
                        letters,
                        db_gencode,
                        mask_lowercase,
                        x_home,
                    ),
                }
            }
            XPrelimSubject::Nt(SubjectNt::Packed(store)) => {
                anyhow::ensure!(
                    !mask_lowercase || store.lowercase().is_empty(),
                    "TBLASTN: a packed subject with lower-case letters searched with lowercase masking"
                );
                // EXPERIMENT (LOSAT_X_TBNUNITXLATE): the plan of a long subject made for this
                // use only (no side, or a plan the side does not keep) has no residues; each
                // unit translates those it reads.
                if x_own {
                    let lean = super::x_subject_translate::x_units_translate(store.len());
                    crate::utils::xreach::x_reach!("LOSAT_X_TBNUNITXLATE", lean);
                    if lean {
                        return super::x_subject_translate::x_packed_lean_plan(store, db_gencode);
                    }
                }
                super::x_subject_translate::x_packed_subject_plan(store, db_gencode, x_home)
            }
        }
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
    // Dispatch point: with the search's subject plans the plan is the shared one (made by the
    // first batch that reaches the subject); a search of fewer than four batches makes it here,
    // and so does every use of a plan the side does not keep (`XSubjectSide::keeps`).
    let subject_plan = match x_slot {
        Some((side, slot)) if !x_own => side.plan(slot, length, x_build_subject)?,
        _ => x_build_subject()?,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:91-100
    // The query-side lookup table: BlastAaLookupTableNew and BlastAaLookupIndexQuery on the masked
    // query. The table-only variant (`x_lookup_table_for_profile`, graduated 2026-10-22, was
    // LOSAT_X_LUTSPLIT) skips the per-context Karlin blocks, which the table does not read.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:227-245:
    let x_build_lookup = || {
        let query_frames: Vec<_> = match x_frames {
            Some(frames) => frames.iter().map(|frame| vec![frame.clone()]).collect(),
            None => queries
                .iter()
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1241-1255 merges lowercase query and SEG masks.
                .map(|query| vec![encode_tblastn_lookup_query(query, seg, mask_lowercase)])
                .collect(),
        };
        std::sync::Arc::new(
            crate::algorithm::tblastx::lookup::x_lookup_table_for_profile(
                &query_frames,
                threshold,
                matrix,
                word_length,
            ),
        )
    };
    // The table depends on the query set and the word-finder options only; the first subject that
    // gets here builds it (`XQuerySide`, was LOSAT_X_TBNQSIDE), unless the batch built it before
    // its subjects (`XQuerySide::x_build_lookup_on`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:91-100
    // NCBI builds the lookup table once per query batch: the first subject builds it and the
    // others read it.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:612-619
    // Dispatch point: word sizes 5 to 7 take the compressed table (`x_build_compressed`).
    let (lookup, longest_chain) = if word_length > 4 {
        x_compressed_plan_lookup(
            x_compressed,
            queries,
            seg,
            mask_lowercase,
            threshold,
            matrix,
            word_length,
            x_frames,
        )?
    } else {
        let lookup = std::sync::Arc::clone(x_lookup.get_or_init(x_build_lookup));
        let longest_chain = lookup.longest_chain;
        (XPlanLookup::Aa(lookup), longest_chain)
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:264-270
    // blast_engine.c:992,1040-1041 allocates each thread's offset array of that size and
    // aa_ungapped.c:504-505 passes it to scansub (OFFSET_ARRAY_SIZE 4096, lookup_wrap.h:119).
    // The size only decides where a scan call stops; the next call resumes there, so the pairs
    // reach the caller in the same order at any size. With `LOSAT_X_TBNPAIRCAP` the array has
    // NCBI's form with `X_PAIR_ROOM` for OFFSET_ARRAY_SIZE, never more entries than without it
    // (1024 x the longest chain, which a table whose longest chain is below 33 keeps).
    let longest_chain = longest_chain.max(1) as usize;
    let pair_capacity = if x_pair_cap_on() {
        (X_PAIR_ROOM + longest_chain).min(longest_chain.saturating_mul(1024))
    } else {
        longest_chain * 1024
    };
    i32::try_from(pair_capacity).expect("NCBI offset array fits Int4");
    Ok(Some(XScanPlan {
        lookup,
        subject: subject_plan,
        pair_capacity,
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-515
// x_scan_unit runs the scansub() calls of one unit and passes every filled offset array to the
// caller in scan order, as the loop at line 506 consumes it.
/// Scan one unit and hand every filled offset
/// array to `on_pairs` in scan order, as NCBI c++/src/algo/blast/core/
/// aa_ungapped.c:492-516 consumes it (a loop of `i` from 0 while it is below `hits`).
/// `subject` holds the unit's frame from `lead` residues before the chunk's first one on (the
/// frame's `aa_seq` from `1 + chunk.offset - lead`, or the residues the unit translated,
/// `x_unit_residues`), `lead` being `common::translated_chunks::scan_lead` of the unit's ranges
/// (0 for ranges in order); the pairs are at the chunk's offsets.
#[inline(always)]
pub(super) fn x_scan_unit(
    plan: &XScanPlan,
    unit: usize,
    subject: &[u8],
    lead: usize,
    pairs: &mut Vec<BlastOffsetPair>,
    on_pairs: impl FnMut(&[BlastOffsetPair]),
) {
    x_scan_unit_of::<true>(plan, unit, subject, lead, pairs, on_pairs)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:494-502 and 760-764
/// `x_scan_unit` of the two-hit word finder (`CLAMP`: a first range shorter than a word scans
/// the word at its left end, aa_ungapped.c:499-500) or of the one-hit word finder (`-window_size
/// 0`, `s_BlastAaWordFinder_OneHit`: no such clamp, so a unit whose first range is shorter than
/// a word is not scanned at all).
pub(super) fn x_scan_unit_of<const CLAMP: bool>(
    plan: &XScanPlan,
    unit: usize,
    subject: &[u8],
    lead: usize,
    pairs: &mut Vec<BlastOffsetPair>,
    mut on_pairs: impl FnMut(&[BlastOffsetPair]),
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:300-306 and
    // c++/src/algo/blast/core/blast_aascan.c:76-77, :110
    // A later range of masks stored out of order can start before the chunk: NCBI scans the
    // frame's letters there and keeps the hits at the chunk's offsets (below 0, as Uint4). The
    // scan reads `subject` from `lead` residues before the chunk on the ranges moved by `lead`,
    // and the pairs are moved back (`x_pairs_at_chunk`) before `on_pairs` takes them.
    debug_assert_eq!(
        lead,
        crate::algorithm::common::translated_chunks::scan_lead(plan.subject.units()[unit].ranges())
    );
    let lead_i32 = lead as i32;
    let mut on_pairs = |pairs: &mut [BlastOffsetPair]| {
        if lead > 0 {
            crate::algorithm::tblastx::blast_aascan::x_pairs_at_chunk(pairs, lead);
        }
        on_pairs(&*pairs)
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1018-1019
    // The scan variant of the unit is chosen once per table, as NCBI picks one scansub: the
    // compressed table's (`x_scan_compressed_call`, range by range as below), or one of the
    // standard table's below.
    let lookup = match &plan.lookup {
        XPlanLookup::Aa(lookup) => lookup,
        XPlanLookup::Compressed(table) => {
            let ranges = plan.subject.units()[unit].ranges();
            if pairs.len() < plan.pair_capacity {
                pairs.resize(plan.pair_capacity, BlastOffsetPair::default());
            }
            let pair_capacity = plan.pair_capacity as i32;
            let word_length = x_compressed_word_length(table);
            for (range_index, &(left, right)) in ranges.iter().enumerate() {
                let (left, right) = (left + lead_i32, right + lead_i32);
                let mut end = right - word_length;
                if range_index == 0 && end < left {
                    if !CLAMP {
                        break;
                    }
                    end = left;
                }
                let mut scan_range = [0, left, end];
                while scan_range[1] <= scan_range[2] {
                    let hits = x_scan_compressed_call(
                        table,
                        subject,
                        (left, right),
                        pairs,
                        pair_capacity,
                        &mut scan_range,
                    );
                    on_pairs(&mut pairs[..hits as usize]);
                }
            }
            return;
        }
    };
    let ranges = plan.subject.units()[unit].ranges();
    //
    // EXPERIMENT (LOSAT_X_TBNSCANBYTE): the scan on presence bytes, for a table of tblastn's shape
    // (without the scan's vector forms a sparse one); it writes up to X_SCAN_BYTE_SLACK entries
    // after the capacity.
    let scan_byte = crate::algorithm::tblastx::x_scan_byte::x_scan_byte();
    let presence = crate::algorithm::tblastx::x_scan_byte::x_presence(scan_byte, lookup);
    // EXPERIMENT (LOSAT_X_TBNSCANRESUME): a call of the scan on presence bytes that stops on a full
    // offset array leaves its block in `held`, and the next call copies on from there instead of
    // making the block's candidates again; the array then has NCBI's size (OFFSET_ARRAY_SIZE + the
    // longest chain, lookup_wrap.c:264-266), never more entries than the plan's.
    let resume = presence.is_some() && crate::algorithm::tblastx::x_scan_byte::x_scan_resume();
    let capacity = if resume {
        let longest_chain = lookup.longest_chain.max(1) as usize;
        (OFFSET_ARRAY_SIZE + longest_chain).min(plan.pair_capacity)
    } else {
        plan.pair_capacity
    };
    // The branch-free scan writes up to X_SCAN_BF_SLACK entries after the capacity.
    let pairs_len = if presence.is_some() {
        capacity + crate::algorithm::tblastx::x_scan_byte::X_SCAN_BYTE_SLACK
    } else {
        capacity + crate::algorithm::tblastx::x_aascan_bf::X_SCAN_BF_SLACK
    };
    if pairs.len() < pairs_len {
        pairs.resize(pairs_len, BlastOffsetPair::default());
    }
    let pair_capacity = capacity as i32;
    // The resumed scan's table and presence bytes, checked once for the unit (`XByteTable`), and
    // its held block, made once for the unit in place: in `positions` or `offsets` by its list
    // entry (LOSAT_X_COPYHOLD, `x_list_offsets`), which `held` refers to. No block is made in a
    // temporary and moved (`XScanHeldRef`).
    let mut positions;
    let mut offsets;
    let mut held = match presence.as_ref().filter(|_| resume) {
        Some(presence) => {
            use crate::algorithm::tblastx::x_scan_byte::{
                x_list_offsets, XByteTable, XOff, XScanHeldOf, XScanHeldRef,
            };
            let table = XByteTable::new(lookup, presence);
            Some(if x_list_offsets(scan_byte) {
                offsets = XScanHeldOf::<XOff>::new(table);
                XScanHeldRef::Offsets(&mut offsets)
            } else {
                positions = XScanHeldOf::<u16>::new(table);
                XScanHeldRef::Positions(&mut positions)
            })
        }
        None => None,
    };
    // The scan calls of the unit, for LOSAT_X_STATS.
    let mut x_calls = 0u64;
    for (range_index, &(left, right)) in ranges.iter().enumerate() {
        let (left, right) = (left + lead_i32, right + lead_i32);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:496-501
        let mut end = right - lookup.word_length;
        if range_index == 0 && end < left {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:762-769 and
            // c++/src/algo/blast/core/masksubj.inl:50-57
            // The one-hit word finder's loop does not start on a first range shorter than a
            // word, so `scansub`, which would step to the next ranges, is never called: the unit
            // has no hit.
            if !CLAMP {
                break;
            }
            end = left;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1098-1101 and
            // c++/src/algo/blast/core/blast_stat.c:1559-1575
            // A raised first range on the last letter of a frame's last chunk (a soft-masked
            // subject split into chunks) gives a word past `subject`, which ends at the frame's
            // closing NULLB. NCBI's word there holds that NULLB and the next byte of its buffer of
            // the six frames. NULLB is NCBIstdaa '-', whose scores are BLAST_SCORE_MIN, so no
            // neighbor word holds it, and no query word does (NCBI's FASTA reader drops hyphens;
            // TBLASTN takes no PSSM): NCBI's scan finds no hit, and the word is not scanned here
            // (TBLASTX does the same, tblastx/blast_engine/word_finder.rs).
            if left as usize + lookup.word_length as usize > subject.len() {
                continue;
            }
        }
        let mut scan_range = [0, left, end];
        while scan_range[1] <= scan_range[2] {
            let hits = if let Some(held) = &mut held {
                crate::algorithm::tblastx::x_scan_byte::x_scan_one_range_held(
                    scan_byte,
                    subject,
                    pairs,
                    pair_capacity,
                    &mut scan_range,
                    held,
                )
            } else if let Some(presence) = &presence {
                crate::algorithm::tblastx::x_scan_byte::x_scan_one_range_byte(
                    scan_byte,
                    lookup,
                    presence,
                    subject,
                    pairs,
                    pair_capacity,
                    &mut scan_range,
                )
            } else {
                crate::algorithm::tblastx::x_aascan_bf::x_scan_one_range_bf(
                    lookup,
                    subject,
                    pairs,
                    pair_capacity,
                    &mut scan_range,
                )
            };
            on_pairs(&mut pairs[..hits as usize]);
            x_calls += 1;
        }
    }
    if presence.is_some() {
        crate::algorithm::tblastx::x_scan_byte::x_count_unit(x_calls);
    } else if crate::algorithm::tblastx::x_aascan_bf::x_stats() {
        crate::algorithm::tblastx::x_aascan_bf::x_count_unit(x_calls);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:487-500 and
// c++/src/algo/blast/core/blast_aascan.c:564-568
/// One scansub call of `s_BlastCompressedAaScanSubject` (the table's `scan_subject`, which writes
/// no entry past `array_size`) on the range `(left, right)` from `scan_range`, for the compressed
/// arm of `x_scan_unit` (`s_DetermineScanningOffsets` of a list of one range ends after it, and a
/// call that stops at a full array resumes in it). Not inlined, and it takes no closure, so that
/// the standard table's scan keeps its code.
#[inline(never)]
fn x_scan_compressed_call(
    table: &XTbnTable,
    subject: &[u8],
    (left, right): (i32, i32),
    pairs: &mut [BlastOffsetPair],
    pair_capacity: i32,
    scan_range: &mut [i32; 3],
) -> i32 {
    let range = [(left, right)];
    match table {
        XTbnTable::Dev(XCompressedLookup::Reference(table))
        | XTbnTable::S4(XS4Table(XBxCompressedLookup::Reference(table))) => {
            table.scan_subject(subject, &range, pairs, pair_capacity, scan_range)
        }
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Flat(table))) => {
            table.x_scan_by_blocks::<X_TBLASTN>(subject, &range, pairs, pair_capacity, scan_range)
        }
        XTbnTable::S4(XS4Table(XBxCompressedLookup::Wide(table))) => {
            table.x_scan_by_blocks::<X_TBLASTN>(subject, &range, pairs, pair_capacity, scan_range)
        }
        // EXPERIMENT (LOSAT_X_CLUTBLOCK): by blocks on CPUs with vector forms, the same pairs.
        XTbnTable::Dev(XCompressedLookup::Flat(table)) => {
            table.x_scan_by_blocks::<X_TBLASTN>(subject, &range, pairs, pair_capacity, scan_range)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-505
/// Scans the single word at the start of a hard chunk shorter than the word (`word_letters` holds
/// `word_size` residues followed by a sentinel 0) against `lookup` and returns the matching query
/// offsets in NCBI's scan order.
#[cold]
#[inline(never)]
pub(super) fn x_one_word_hits(
    lookup: &XPlanLookup,
    word_letters: &[u8],
    word_size: i32,
    pairs: &mut Vec<BlastOffsetPair>,
    pair_capacity: usize,
) -> Vec<i32> {
    let min_cap = match lookup {
        XPlanLookup::Aa(aa) => pair_capacity.max(aa.longest_chain.max(1) as usize),
        XPlanLookup::Compressed(_) => pair_capacity.max(1),
    };
    if pairs.len() < min_cap {
        pairs.resize(min_cap, BlastOffsetPair::default());
    }
    let cap_i32 = min_cap as i32;
    let mut out = Vec::new();
    let range = [(0i32, word_size)];
    let mut scan_range = [0i32, 0, 0];
    while scan_range[1] <= scan_range[2] {
        let hits = match lookup {
            XPlanLookup::Aa(aa) => {
                crate::algorithm::tblastx::blast_aascan::s_blast_aa_scan_subject(
                    aa,
                    word_letters,
                    &range,
                    pairs,
                    cap_i32,
                    &mut scan_range,
                )
            }
            XPlanLookup::Compressed(table) => x_scan_compressed_call(
                table,
                word_letters,
                (0, word_size),
                pairs,
                cap_i32,
                &mut scan_range,
            ),
        };
        out.extend(pairs[..hits as usize].iter().map(|p| p.q_off as i32));
    }
    out
}

#[cfg(test)]
#[path = "search_seed_tests.rs"]
mod tests;
