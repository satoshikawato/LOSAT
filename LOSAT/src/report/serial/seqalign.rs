//! The Seq-annot of Seq-aligns that NCBI writes for each query in outfmt 8 (ASN.1 text) and
//! 12 (JSON): NCBI's conversion of a query's final hit list to Seq-aligns
//! (algo/blast/api/blast_seqalign.cpp) and its wrapping in a Seq-annot
//! (algo/blast/format/blastfmtutil.cpp), written through an `Encoder` in the member order of
//! the ASN.1 modules.
//!
//! The documents are made by `write_query`, one per query with alignments, from the report
//! records of `report::record`; `write_query_to` and `write_hit_list_seqaligns` are the
//! per-query write step and hit-list loop the programs' writers share. The segment computation is that of `s_CollectSeqAlignData`
//! for every program; the forms are NCBI's:
//! - a gapped search whose rows are not translated (BLASTN, BLASTP): one Seq-align per HSP
//!   with a Dense-seg (`write_dense_seg`, `s_CreateDenseg`);
//! - a gapped search with a translated row (BLASTX, TBLASTN): one Seq-align per HSP with one
//!   Std-seg per segment (`write_std_segs`, `s_CreateStdSegs`): Seq-intervals in nucleotides
//!   on the translated row, `empty` for a gap row;
//! - an ungapped translated search (TBLASTX, BLASTX `-ungapped`): one `diags` Seq-align per
//!   subject, one Std-seg with its scores per HSP (`write_seq_align_diags`,
//!   `BLASTUngappedHspListToSeqAlign` / `x_UngappedHSPToStdSeg`).
//!
//! - an ungapped search whose rows are not translated (BLASTN `-ungapped`, BLASTP `-ungapped`): one
//!   `diags` Seq-align per subject, one Dense-diag with its scores per HSP
//!   (`write_seq_align_dendiag`, `BLASTUngappedHspListToSeqAlign` / `x_UngappedHSPToDenseDiag`).
//!
//! A `-subject` search's Seq-aligns go through NCBI's mapper of `s_RemapToSubjectLoc`
//! (`remap_strands` for a Dense-seg; for Std-segs `mapped_script`, which BLASTX and TBLASTN apply
//! to their report records once, so that every format reads the mapped HSP).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:676-707
//! `PruneSeqalign` keeps the Seq-aligns of the first `m_HitlistSize` subjects, which is the
//! search's own hit list size for these formats, so it keeps every Seq-align of the search's
//! hit lists (outfmt-20261019 S/DESIGN_OF3.md §2.1).

use std::io::Write;

use crate::blastinput::app::Program;
use crate::common::GapEditOp;
use crate::core::subject_pos::{StoredStarts, SubjectPos, WidePositions, NARROW_NONE};
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::archive::options::RequestKind;
use crate::report::archive::writer::FLUSH_BYTES;
use crate::report::ostream::{HeldPieces, ReportWrite, Site};
use crate::report::query_warnings::QueryWarnings;
use crate::report::record::{HspRecord, QueryNames, QueryRecord, RunRecord, SubjectRecord};
use crate::report::seqid::SeqId;
use crate::report::serial::seqalign_read::PairDenseg;

use super::asn_ber::AsnBinaryEncoder;
use super::asn_text::AsnTextEncoder;
use super::encoder::{
    BufferPiece, Encoder, FailedWindow, PassSink, ReplacedChar, SerialError, Traced,
};
use super::json::{JsonEncoder, JsonThrow};

/// The serialized formats of a Seq-annot of Seq-aligns.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SerialFormat {
    /// outfmt 8: `MSerial_AsnText`.
    AsnText,
    /// outfmt 9: `MSerial_AsnBinary`.
    AsnBinary,
    /// outfmt 12: `MSerial_Json`.
    Json,
}

impl SerialFormat {
    /// The Seq-annot format of a report format (`x_PrintStructuredReport` above: `eAsnText`
    /// and `eJsonSeqalign`), `None` for the others.
    pub fn of(format: crate::blastinput::app::ReportFormat) -> Option<Self> {
        use crate::blastinput::app::ReportFormat;
        match format {
            ReportFormat::AsnText => Some(SerialFormat::AsnText),
            ReportFormat::AsnBinary => Some(SerialFormat::AsnBinary),
            ReportFormat::JsonSeqalign => Some(SerialFormat::Json),
            _ => None,
        }
    }

    /// The `-outfmt` number of the format: 8, 9 or 12.
    pub fn outfmt(self) -> i32 {
        match self {
            SerialFormat::AsnText => 8,
            SerialFormat::AsnBinary => 9,
            SerialFormat::Json => 12,
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:60-71
const SMALLEST_EVALUE: f64 = 1.0e-180;

/// The e-value of a Seq-align score list: 0 below `SMALLEST_EVALUE` (shared with BLAST XML,
/// which reads the same Seq-align, `s_SeqAlignSetToXMLHsps`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1186
pub(crate) fn seqalign_evalue(evalue: f64) -> f64 {
    if evalue < SMALLEST_EVALUE {
        0.0
    } else {
        evalue
    }
}
/// The E-value and the bit score that a Seq-align of an HSP whose search made `evalue` and
/// `bit_score` carries: the E-value after `seqalign_evalue` (every value below 1e-180, a negative
/// one too, is 0), which leaves a NaN, the E-value the Seq-align lacks (`seqalign_evalue_absent`),
/// and the bit score where the Seq-align carries it (`seqalign_bit_score_present`), else the
/// readers' default -1 (`CAlignFormatUtil::GetAlnScores`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1185-1197
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:820-826
pub(crate) fn seqalign_scores(evalue: f64, bit_score: f64) -> (f64, f64) {
    (
        seqalign_evalue(evalue),
        if seqalign_bit_score_present(bit_score) {
            bit_score
        } else {
            -1.0
        },
    )
}

/// Whether the Seq-align of an HSP carries its bit score `bit_score`: NCBI writes one of 0 or
/// above only, so a negative one and a NaN are absent (the readers' -1 of `seqalign_scores`). The
/// one test of `seqalign_scores`, of the writers that omit it (the ASN.1 scores) and of the merge
/// of RPS volumes, whose `GetNamedScore` leaves its variable where the score is absent.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1192-1197
pub(crate) fn seqalign_bit_score_present(bit_score: f64) -> bool {
    bit_score >= 0.0
}

/// Whether the Seq-align of an HSP lacks its E-value `evalue`, a NaN (NCBI writes a value of 0 or
/// above only, and every other value is 0 or above after `seqalign_evalue`). The lists of every
/// program carry the absent E-value as the NaN that the search made (a PSSM whose gapped block
/// is not valid gives it), so a list's value means the same whatever filled it: the one test of
/// the writers that omit it (the ASN.1 scores) and of `seqalign_evalue_read`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1185-1190
pub(crate) fn seqalign_evalue_absent(evalue: f64) -> bool {
    evalue.is_nan()
}

/// The E-value that a reader of an HSP's Seq-align takes (`GetAlnScores`, the XML's `Hsp_evalue`,
/// the report's columns and comparators): -1 where the Seq-align lacks it
/// (`seqalign_evalue_absent`), else `seqalign_evalue`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:820-826
pub(crate) fn seqalign_evalue_read(evalue: f64) -> f64 {
    if seqalign_evalue_absent(evalue) {
        -1.0
    } else {
        seqalign_evalue(evalue)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1203, 1490-1496
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-172
/// The `num_ident` score of an HSP's Seq-align (`s_AddScoresToSeqAlign`), from the engine's
/// identities `num_ident` of a search of `program_type` (`RunRecord::program_type`): the count,
/// none where it is below 0, and none for psiblast's and deltablast's (`ProgramType::PsiBlast` and
/// `ProgramType::DeltaBlast`, every round) count of 0, which NCBI sets to -1 before it adds the
/// scores of a gapped HSP (both execute `eBlastTypePsiBlast` gapped searches; PSI-TBLASTN's keep
/// their 0). The one owner of that rule: the Seq-annot formats and the archive write the score
/// (`write_seq_align_gapped`), BLAST XML's `catch` reads it back (`read_num_ident`).
pub(crate) fn seq_align_num_ident(
    num_ident: i64,
    program_type: Option<crate::report::record::ProgramType>,
) -> Option<i32> {
    let psiblast = matches!(
        program_type,
        Some(
            crate::report::record::ProgramType::PsiBlast
                | crate::report::record::ProgramType::DeltaBlast
        )
    );
    if num_ident < 0 || (psiblast && num_ident == 0) {
        None
    } else {
        Some(i32::try_from(num_ident).unwrap_or(i32::MAX))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:810-849
/// The `num_ident` of an HSP's Seq-align as `GetAlnScores` reads it back (BLAST XML's `catch` of
/// an HSP whose subject's lookup throws, `blast_xml::XmlHsp::alignment_identities`): the score
/// that the Seq-align has (`seq_align_num_ident`), or -1 where it has none.
pub(crate) fn read_num_ident(
    num_ident: i64,
    program_type: Option<crate::report::record::ProgramType>,
) -> i32 {
    seq_align_num_ident(num_ident, program_type).unwrap_or(-1)
}

pub(crate) const GAP_VALUE: SubjectPos = -1;
const BLAST_ALIGNMENT_DIM: i32 = 2;

/// `CODON_LENGTH` (include/algo/blast/core/blast_def.h:62-63: `#define CODON_LENGTH 3`).
const CODON_LENGTH: SubjectPos = 3;

/// The values of `Na-strand` that BLAST writes.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:115-121
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Unknown,
    Plus,
    Minus,
}

impl Strand {
    fn name(self) -> &'static str {
        match self {
            Strand::Unknown => "unknown",
            Strand::Plus => "plus",
            Strand::Minus => "minus",
        }
    }

    fn value(self) -> i32 {
        match self {
            Strand::Unknown => 0,
            Strand::Plus => 1,
            Strand::Minus => 2,
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:73-83
    fn of_frame(frame: i8) -> Self {
        if frame > 0 {
            Strand::Plus
        } else if frame < 0 {
            Strand::Minus
        } else {
            Strand::Unknown
        }
    }

    /// The strand after `CDense_seg::Reverse` (outfmt 0's minus-strand query row,
    /// `report::query_anchored::HspAlnVec::set`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:647-654
    pub(crate) fn reversed(self) -> Self {
        match self {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
            Strand::Unknown => Strand::Unknown,
        }
    }
}

/// The segments of one HSP: `starts` (2 per segment, query then subject, `GAP_VALUE` for a
/// gap), `lens` and `strands` (2 per segment), as `s_CollectSeqAlignData` fills them, in the
/// searched letters (before the remap of `RemapToQueryLoc` / `s_RemapToSubjectLoc`, which
/// `write_dense_seg` adds). Kept from HSP to HSP to reuse the vectors.
#[derive(Default)]
pub struct Segments {
    /// The starts, cell `2 * segment + row`, each in 4 bytes as dev's `i32` starts by the one
    /// owner [`subject_pos::narrow`](crate::core::subject_pos::narrow) (a start of 2^32 - 2 or
    /// more, or below -1, in `wide`): a reused scratch keeps the capacity of the longest HSP it
    /// held, 4 bytes a start.
    starts: Vec<u32>,
    /// The starts of `starts` that 32 bits do not hold, by cell: empty for every ordinary input,
    /// cleared with the cells.
    wide: WidePositions,
    lens: Vec<i32>,
    strands: Vec<Strand>,
}

impl Segments {
    /// The starts (2 per segment, query then subject, `GAP_VALUE` for a gap; in the searched
    /// letters, before the remaps of the query's and the subject's ranges) in their cells with
    /// their side list (`subject_pos::StoredStarts`): what a report's Dense-seg copies
    /// (`query_anchored::HspAlnVec::set`) and compares with an archive's, and what the Dense-seg
    /// writer and the query-anchored HSPs read by segment (`StoredStarts::pairs`).
    #[inline(always)]
    pub(crate) fn stored_starts(&self) -> StoredStarts<'_> {
        StoredStarts {
            cells: &self.starts,
            wide: &self.wide,
        }
    }

    /// The start of cell `cell` (`2 * segment + row`; `GAP_VALUE` for a gap).
    #[inline]
    pub(crate) fn start(&self, cell: usize) -> SubjectPos {
        self.wide.decode(cell, self.starts[cell]) as SubjectPos
    }

    /// Whether cell `cell` is a gap (its start `GAP_VALUE`, which `narrow` stores as
    /// `NARROW_NONE`).
    #[inline]
    pub(crate) fn is_gap(&self, cell: usize) -> bool {
        self.starts[cell] == NARROW_NONE
    }

    /// Empties the segments (their vectors kept).
    fn clear(&mut self) {
        self.starts.clear();
        self.wide.clear();
        self.lens.clear();
        self.strands.clear();
    }

    /// Appends the starts of one segment, the query's and the subject's.
    #[inline]
    fn push_starts(&mut self, pair: [SubjectPos; 2]) {
        for start in pair {
            let stored = self.wide.encode(self.starts.len(), start as u64);
            self.starts.push(stored);
        }
    }

    pub(crate) fn lens(&self) -> &[i32] {
        &self.lens
    }

    pub(crate) fn strands(&self) -> &[Strand] {
        &self.strands
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1823-1861
    /// Puts back the segments of an archive's Dense-seg without letters in either row that its
    /// edit script left out (`unlettered`: each with its HSP's index, its index among the
    /// Dense-seg's segments but those of length 0, which have no column, and its length, in their
    /// order; `PairwiseConfig::unlettered_of`), between these segments, which are the Dense-seg's
    /// others: outfmt 0's `CAlnVec` is of the Seq-align's own segments. Each is a gap in both rows
    /// with the strands of the segments (the rows' first, as `set_dense_seg`'s). No segment for
    /// every search's HSP: nothing is moved.
    #[inline]
    pub(crate) fn insert_unlettered(&mut self, unlettered: &[(u32, u32, u32)]) {
        if !unlettered.is_empty() {
            self.insert_unlettered_segments(unlettered);
        }
    }

    /// `insert_unlettered` of a non-empty `unlettered`.
    #[cold]
    #[inline(never)]
    fn insert_unlettered_segments(&mut self, unlettered: &[(u32, u32, u32)]) {
        let pairs: Vec<[SubjectPos; 2]> = self.stored_starts().pairs().collect();
        let lens = std::mem::take(&mut self.lens);
        let strands = std::mem::take(&mut self.strands);
        let gap_strands = [
            strands.first().copied().unwrap_or(Strand::Plus),
            strands.get(1).copied().unwrap_or(Strand::Plus),
        ];
        self.clear();
        let mut kept = pairs.into_iter().zip(lens).zip(strands.chunks_exact(2));
        let mut gaps = unlettered.iter().peekable();
        loop {
            let segment = self.lens.len();
            if let Some(&(_, _, len)) = gaps.next_if(|&&(_, at, _)| at as usize == segment) {
                self.push_starts([GAP_VALUE, GAP_VALUE]);
                self.lens.push(len as i32);
                self.strands.extend(gap_strands);
            } else if let Some(((pair, len), pair_strands)) = kept.next() {
                self.push_starts(pair);
                self.lens.push(len);
                self.strands.extend_from_slice(pair_strands);
            } else {
                // (A segment of `unlettered` past the Dense-seg's segments is not put back: the
                // rows' columns then differ from the segments', `write_hsp_rows`' internal error.)
                break;
            }
        }
    }

    /// The segments of a Dense-seg of two rows read from a BLAST archive (`ds`): its starts (2
    /// per segment), its lengths (each below 2^31) and the rows' strands in the first segment,
    /// which every segment takes (the SAM formatter reads the first segment's).
    pub(crate) fn set_dense_seg(&mut self, ds: &PairDenseg) {
        self.clear();
        // The same cells and side list as `push_starts` of each start (both by
        // `subject_pos::narrow`, cell by cell): a slice copy.
        ds.stored_starts()
            .copy_into(&mut self.starts, &mut self.wide);
        self.lens.extend(ds.lens().iter().map(|&len| len as i32));
        for _ in ds.lens() {
            self.strands.extend(ds.strands);
        }
    }
}

/// The Dense-seg segments of a gapped HSP of a non-translated search as the Seq-align holds
/// them after `RemapToQueryLoc` and `s_RemapToSubjectLoc` (for a `-subject` search), minus the
/// range starts that the caller adds (`QueryRecord::offset`, `SubjectRecord::offset`): what
/// `write_seq_align_gapped` writes into the Dense-seg. The SAM formatter reads them
/// (`report::sam`).
pub(crate) fn gapped_segments(
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsp: &HspRecord<'_>,
    segments: &mut Segments,
) {
    let translate1 = query_is_translated(run.program);
    let translate2 = subject_is_translated(run.program);
    collect_seq_align_data(
        hsp,
        query.searched_length.into(),
        subject.searched_length,
        translate1,
        translate2,
        segments,
    );
    if run.remaps_subjects() && !(translate1 || translate2) {
        remap_strands(segments);
    }
}

/// The Dense-seg segments of a hit of a protein search without translation (BLASTP) whose
/// coordinates are in its records (`Hit::q_start` and `s_start`, 1-based, after the shift to the
/// records): `collect_seq_align_data` of the HSP at those coordinates. NCBI makes the segments in
/// the searched letters and `RemapToQueryLoc` and `s_RemapToSubjectLoc` add the starts of the
/// ranges to the rows: the same starts, as a protein row has no strand to remap (the query-anchored
/// reports, `report::query_anchored`). `put_back`: the columns of the HSP's segments without
/// letters in either row that its writer puts back (`Segments::insert_unlettered`; 0 for every
/// search), which `hit.length` holds and the edit script does not.
pub(crate) fn protein_row_segments(
    hit: &crate::common::Hit,
    put_back: usize,
    segments: &mut Segments,
) {
    let record = HspRecord {
        subject: 0,
        q_offset: hit.q_start as i32 - 1,
        q_end: hit.q_end as i32,
        q_left_out: 0,
        s_offset: hit.s_start as SubjectPos - 1,
        s_end: hit.s_end as SubjectPos,
        q_frame: 0,
        s_frame: 0,
        score: hit.raw_score,
        num: 0,
        evalue: hit.e_value,
        bit_score: hit.bit_score,
        num_ident: hit.num_ident as i32,
        num_positives: hit.num_positives as i32,
        comp_adjust: 0,
        ops: hit.gap_info.as_deref().unwrap_or(&[]),
        std_seg_nullb: None,
    };
    // A protein row's strand is unknown: the lengths are not read.
    collect_seq_align_data(&record, 0, 0, false, false, segments);
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1138-1229,1378-1406
    // A `-subject` PHI-BLAST HSP whose trailing `Del` crossed the subject's end has its scores
    // invalidated (`raw_score < 0`) and a trailing all-gap segment (`starts = [-1, -1]`) of
    // `hit.length - ops_len` columns after the edit script's segments, those put back left out.
    if hit.raw_score < 0 {
        append_trailing_both_gap_segment(hit, put_back, segments);
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1209-1229,1378-1406
/// Appends a trailing all-gap Dense-seg segment (`starts = [-1, -1]`) when a remapped `-subject`
/// PHI-BLAST HSP (`raw_score < 0`) carries trailing columns past its edit script and the
/// `put_back` columns (`protein_row_segments`).
#[cold]
#[inline(never)]
fn append_trailing_both_gap_segment(
    hit: &crate::common::Hit,
    put_back: usize,
    segments: &mut Segments,
) {
    let Some(ops) = hit.gap_info.as_deref() else {
        return;
    };
    let ops_len: usize = ops.iter().map(|op| op.num() as usize).sum();
    let extra = hit.length.saturating_sub(ops_len + put_back);
    if extra > 0 {
        segments.push_starts([GAP_VALUE, GAP_VALUE]);
        segments.lens.push(extra as i32);
        segments.strands.extend([Strand::Unknown, Strand::Unknown]);
    }
}

/// The Dense-seg segment of a BLASTN `-db` HSP whose Seq-align query start `query_start` lies
/// below 0 in record coordinates (`CreateDensegFromDendiag`, align_format_util.cpp:1149-1208):
/// one segment with the negative query start (which `CAlnMix` treats as a gap on row 0) and the
/// positive subject start.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1149-1208
pub(crate) fn nucleotide_left_of_record_segments(
    hit: &crate::common::Hit,
    (query_start, query_len): (i32, u32),
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    let minus = hit.query_frame < 0;
    let s_low = hit.s_start.min(hit.s_end) as SubjectPos - 1;
    segments.clear();
    segments.push_starts([SubjectPos::from(query_start), s_low]);
    segments.lens.push(query_len as i32);
    segments.strands.extend([
        if minus { Strand::Minus } else { Strand::Plus },
        Strand::Plus,
    ]);
    crate::report::query_anchored::HspStrands {
        query_minus: minus,
        ..Default::default()
    }
}

/// The Dense-seg segments of a BLASTN hit whose coordinates are in its records (`Hit::q_start` to
/// `q_end` on the query's plus strand; `s_start` above `s_end` for a minus-strand HSP), and whether
/// its rows' strands differ (a minus-strand HSP: the query row on the minus strand, the subject's
/// on the plus strand). NCBI counts a minus-strand query row's starts from the end of the searched
/// query (`s_GetAlignmentStart`: `length - curr_pos - num`, the HSP's offset in its minus-strand
/// context) and `RemapToQueryLoc` moves them by the start of the `-query_loc` interval: the same
/// starts as counted from the HSP's end in the record, which `collect_seq_align_data` gives with
/// that end as the length and an offset of 0. The plus-strand subject row's starts are the
/// record's (`s_RemapToSubjectLoc` adds the `-subject_loc` start). The query-anchored reports read
/// them (`report::query_anchored`).
pub(crate) fn nucleotide_row_segments(
    hit: &crate::common::Hit,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:114-140
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1541-1547
    // (The query row of an archive may end at 2^31 or past it, `blast_formatter`: its end is then
    // NCBI's `int`, wrapped (`AlignRow`), whose difference with the start `collect_seq_align_data`
    // takes in `int`; a minus row's starts count from that end, its 64-bit value.)
    let minus = hit.query_frame < 0;
    let (q_offset, q_end, query_length) = if minus {
        (
            0,
            (hit.q_end + 1 - hit.q_start) as i32,
            hit.q_end as SubjectPos,
        )
    } else {
        (hit.q_start as i32 - 1, hit.q_end as i32, 0)
    };
    let (s_low, s_high) = (hit.s_start.min(hit.s_end), hit.s_start.max(hit.s_end));
    let record = HspRecord {
        subject: 0,
        q_offset,
        q_end,
        q_left_out: 0,
        s_offset: s_low as SubjectPos - 1,
        s_end: s_high as SubjectPos,
        q_frame: if minus { -1 } else { 1 },
        s_frame: 1,
        score: hit.raw_score,
        num: 0,
        evalue: hit.e_value,
        bit_score: hit.bit_score,
        num_ident: hit.num_ident as i32,
        num_positives: hit.num_positives as i32,
        comp_adjust: 0,
        ops: hit.gap_info.as_deref().unwrap_or(&[]),
        std_seg_nullb: None,
    };
    collect_seq_align_data(&record, query_length, 0, false, false, segments);
    crate::report::query_anchored::HspStrands {
        query_minus: minus,
        ..Default::default()
    }
}

/// The Dense-seg segments of a hit of a translated search (`CreateDensegFromStdseg` of its
/// Std-segs: the starts of `s_CollectSeqAlignData`, a translated row's in nucleotides, and the
/// lengths in residues) whose coordinates are in its records, and its rows' strands and query
/// frame. A translated row is given by its frame in its record and the record's length in
/// nucleotides (`seq_range::record_frame`, the frame the report shows): the query's of BLASTX and
/// TBLASTX (`query`), the subject's of TBLASTN and TBLASTX (`subject`); an untranslated row is a
/// protein's (`None`), whose positions are the hit's. NCBI makes them in the searched letters and
/// the frame of the search and `RemapToQueryLoc` / `s_RemapToSubjectLoc` add the starts of the
/// `-query_loc` / `-subject_loc` intervals: the same nucleotides as `s_GetAlignmentStart` counts
/// in the record's frame (on the minus strand from the record's end, `original_length - 3 *
/// (curr_pos + num) + frame + 1`), where the HSP's offset in that frame's residues is exact (the
/// frame is that of the row's first nucleotide). A row of a minus frame is on the minus strand
/// (`s_Frame2Strand`); the query frame is the query's group (`query_anchored::Hsps`).
///
/// A row of a plus frame whose start lies above its end runs from its high end
/// (`blast_formatter`'s row of a strand other than minus whose segments are in the order of a
/// minus-strand HSP's, gapped or not, `descending_row`): its segments are a minus-strand row's
/// over the same nucleotides, with the plus strand that NCBI gives such a row
/// (`IsPositiveStrand`, `high_end_row_segments`), and a query row keeps the hit's frame as its
/// group. A search's rows run up (the hit's frames and ends tell it, `plus_row_descends`) and
/// are made as they always were (`rows_segments`), but the empty row of a length-0 BLASTX
/// `-window_size 0` HSP, whose values are the same there.
pub(crate) fn translated_row_segments(
    hit: &crate::common::Hit,
    query: Option<(i8, usize)>,
    subject: Option<(i8, usize)>,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    let plus = |translated: Option<(i8, usize)>| translated.is_some_and(|(frame, _)| frame > 0);
    if plus_row_descends((hit.q_start, hit.q_end), plus(query))
        || plus_row_descends((hit.s_start, hit.s_end), plus(subject))
    {
        return high_end_row_segments(hit, query, subject, segments);
    }
    rows_segments(
        hit,
        ((hit.q_start, hit.q_end), query),
        ((hit.s_start, hit.s_end), subject),
        None,
        segments,
    )
}

/// `translated_row_segments` of the hit `hit` whose query and subject rows are given by their
/// shown start and end and their translation (`query`, `subject`): the hit's own, or those of a
/// row that runs from its high end in the minus frame of that end (`high_end_row_segments`). The
/// HSP's query-anchored group is the shown frame of the query row (`HspStrands::master_frame`),
/// in the frame `group` where the row is given in another than the hit's (the hit's own frame of
/// a query row given from its high end), else in the row's frame.
#[inline(always)]
fn rows_segments(
    hit: &crate::common::Hit,
    (query_ends, query): ((usize, usize), Option<(i8, usize)>),
    (subject_ends, subject): ((usize, usize), Option<(i8, usize)>),
    group: Option<i8>,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:114-140
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1541-1547
    // A row's offset and end in its frame's residues (`HspRecord::q_offset`, `q_end`): the
    // residue of the HSP's first codon is `(start - (frame - 1)) / 3` on the plus strand, where
    // `frame - 1 + 3 * offset` is its first nucleotide, and `(length + frame + 1 - high) / 3` on
    // the minus strand, where `length - 3 * offset + frame + 1` is its end; an untranslated row's
    // positions are its residues. A row that runs past the end of the record it is given in
    // (`blast_formatter`'s row of a protein Bioseq that NCBI's scope finds for a nucleotide row,
    // shorter than the searched record) is taken in a record that ends with it, the one whose
    // frame it carries (`blast_formatter::pairwise::hsp_core`): the searched record's starts count
    // down from the row's high end whatever its length past it.
    let row = |start: usize, end: usize, translated: Option<(i8, usize)>| {
        let (low, high) = (start.min(end) as SubjectPos, start.max(end) as SubjectPos);
        match translated {
            Some((frame, length)) => {
                let (frame, length) = (
                    SubjectPos::from(frame),
                    length.max(start.max(end)) as SubjectPos,
                );
                let offset = if frame > 0 {
                    (low - 1 - (frame - 1)) / CODON_LENGTH
                } else {
                    (length + frame + 1 - high) / CODON_LENGTH
                };
                (
                    offset,
                    offset + (high - low + 1) / CODON_LENGTH,
                    frame as i8,
                    length,
                )
            }
            None => (low - 1, high, 0, 0),
        }
    };
    let (q_offset, q_end, q_frame, query_length) = row(query_ends.0, query_ends.1, query);
    let (s_offset, s_end, s_frame, subject_length) = row(subject_ends.0, subject_ends.1, subject);
    // A query's positions are below 2^31 (`HspRecord::q_offset`).
    let record = HspRecord {
        subject: 0,
        q_offset: q_offset as i32,
        q_end: q_end as i32,
        q_left_out: 0,
        s_offset,
        s_end,
        q_frame,
        s_frame,
        score: hit.raw_score,
        num: 0,
        evalue: hit.e_value,
        bit_score: hit.bit_score,
        num_ident: hit.num_ident as i32,
        num_positives: hit.num_positives as i32,
        comp_adjust: 0,
        ops: hit.gap_info.as_deref().unwrap_or(&[]),
        std_seg_nullb: None,
    };
    collect_seq_align_data(
        &record,
        query_length,
        subject_length,
        query.is_some(),
        subject.is_some(),
        segments,
    );
    dense_seg_strands(segments);
    // A query row that starts with a gap (`-db`'s; `-subject`'s mapping drops such a first
    // segment, `mapped_script`) gives its first Std-seg an empty query interval, whose frame is
    // the record's length's (`HspStrands::master_frame`). `s_GetStdsegMasterFrame` reads the frame
    // in the query's record as given (`GetBioseqLength`), not in the record that ends with a row
    // past its end above: such a minus row's group is its shown frame (`pairwise::shown_frame`:
    // -1, 0 or +1, where 0 is in no group; blast_formatter's query read now from a database whose
    // record is shorter than the one searched). A plus row's is the plus frame of its first
    // Std-seg's start (`GetStart`), the hit's frame, whether the row runs up or from its high end
    // (`group`), in every record; a row of another strand is regrouped by its first segment's
    // stop (`HspStrands::strandless_query`).
    let leading_gap = query.is_some() && row_end_gaps(record.ops, AlignRow::Query).leading > 0;
    let (master_frame, record_length) = match query {
        Some((frame, length)) => (
            crate::report::pairwise::shown_frame(
                group.unwrap_or(frame),
                query_ends,
                Some(length),
                AlignRow::Query,
            ),
            length,
        ),
        None => (q_frame, query_length as usize),
    };
    crate::report::query_anchored::HspStrands {
        query_minus: q_frame < 0,
        subject_minus: s_frame < 0,
        query_frame: crate::report::query_anchored::HspStrands::master_frame(
            master_frame,
            leading_gap,
            record_length,
        ),
        no_widths: false,
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:599-603
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:428-438
/// `translated_row_segments` of a hit with a translated row of a plus frame whose start lies above
/// its end (`plus_row_descends`; `blast_formatter`'s, never a search's): a row that runs from its
/// high end (`descending_row`) is made as a minus-strand row over the same nucleotides, in the
/// minus frame of that end, with the plus strand in every segment that NCBI gives it; it is not a
/// minus row of the query-anchored groups. A query row's group is the frame that
/// `s_GetStdsegMasterFrame` reads of its first Std-seg, which holds the row's start and high end:
/// for a row of strand plus, the plus frame of that start (`GetStart`), the hit's frame `query`
/// (`rows_segments`' `group`), in every record (NCBI BLAST+ 2.17.0 merges the row from 246 of a
/// record of 61 residues, where the minus frame of its high end 470 is 0, no group, and stops in
/// the merge, exit 255); for a row of another strand, the minus frame of that end (`GetStop`),
/// which `HspStrands::strandless_query` gives it. Every other row is the hit's own
/// (`rows_segments`).
#[cold]
#[inline(never)]
fn high_end_row_segments(
    hit: &crate::common::Hit,
    query: Option<(i8, usize)>,
    subject: Option<(i8, usize)>,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    let ops = hit.gap_info.as_deref().unwrap_or(&[]);
    let query_high = descending_row(ops, AlignRow::Query, (hit.q_start, hit.q_end), query);
    let subject_high = descending_row(ops, AlignRow::Subject, (hit.s_start, hit.s_end), subject);
    let given = |high: Option<(usize, usize, i8)>,
                 ends: (usize, usize),
                 translated: Option<(i8, usize)>| {
        match high {
            Some((high, low, frame)) => {
                ((high, low), translated.map(|(_, length)| (frame, length)))
            }
            None => (ends, translated),
        }
    };
    let mut strands = rows_segments(
        hit,
        given(query_high, (hit.q_start, hit.q_end), query),
        given(subject_high, (hit.s_start, hit.s_end), subject),
        query.map(|(frame, _)| frame),
        segments,
    );
    for (row, high) in [query_high, subject_high].into_iter().enumerate() {
        if high.is_some() {
            for strand in segments.strands.iter_mut().skip(row).step_by(2) {
                *strand = Strand::Plus;
            }
        }
    }
    strands.query_minus &= query_high.is_none();
    strands.subject_minus &= subject_high.is_none();
    strands
}

/// Whether a row whose shown start and end are `ends` can run from its high end
/// (`high_end_row`): a row of a plus frame (`plus_frame`) whose start lies above its end. A
/// search's row of a plus frame runs up but the empty row of a length-0 BLASTX `-window_size 0`
/// HSP (`(from + 1, from)`; the same values on either path); `blast_formatter`'s archives can.
#[inline(always)]
pub(crate) fn plus_row_descends(ends: (usize, usize), plus_frame: bool) -> bool {
    ends.0 > ends.1 && plus_frame
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-680
/// The nucleotides of a translated row (`translated`: its frame and its record's length) of a plus
/// frame whose shown start `ends.0` lies above its shown end `ends.1` (`high_end_row`): `(high,
/// low, frame)` (1-based) with the minus frame of the high end in the record that holds the row
/// (`minus_frame_of_high_end` in the record raised to the high end, as `rows_segments` takes a row
/// past its record's end), in which the row's segments are a minus-strand row's. `None` for any
/// other row.
fn descending_row(
    ops: &[GapEditOp],
    row: AlignRow,
    ends: (usize, usize),
    translated: Option<(i8, usize)>,
) -> Option<(usize, usize, i8)> {
    let (frame, length) = translated?;
    let (high, low) = high_end_row(ends, frame > 0, row_residues(ops, row))?;
    let minus = minus_frame_of_high_end(high, length.max(high), row);
    Some((high, low, minus))
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-680
/// The high and low ends `(high, low)` (1-based) of a translated row of a plus frame (`plus_frame`)
/// whose shown start `ends.0` lies above its shown end `ends.1`: `blast_formatter`'s row of a
/// strand other than minus (plus, unknown, both, both-rev, other or none, which an archive can
/// hold) whose segments run from its high end (the order of a minus-strand HSP's), gapped or not,
/// whose start and end are `CAlnMap::GetSeqStart` and `GetSeqStop` of a row on the plus strand,
/// its first segment's start and its last segment's stop (no search makes such a row; a protein
/// row never runs from its high end, as the rebuild of its segments in
/// `blast_formatter::pairwise`'s `HspCore::check_edit_script` refuses it). Its high end is its
/// first segment's stop, the start and that segment's codons past it, and its low end lies its
/// codons below; `residues` are the row's residues in each segment (`row_residues`), 0 where it
/// has a gap. `None` for any other row (and for a row without residues).
fn high_end_row(
    ends: (usize, usize),
    plus_frame: bool,
    residues: impl Iterator<Item = usize> + Clone,
) -> Option<(usize, usize)> {
    if !plus_row_descends(ends, plus_frame) {
        return None;
    }
    let high = first_segment_stop(ends.0, residues.clone())?;
    let total: usize = residues.sum();
    let low = (high + 1).checked_sub(CODON_LENGTH as usize * total)?;
    Some((high, low))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:428-438
/// The stop (1-based) of the first segment of a translated row whose shown start is `start` and
/// whose residues in each segment are `residues` (`row_residues`): `start - 1` and a codon for
/// each residue of its first segment with residues, the last nucleotide of the row's first
/// Std-seg interval (`GetStop` of the first Std-seg's location, which `s_GetStdsegMasterFrame`
/// reads of a query row of any strand but plus). A row that runs up has it in its first segment,
/// below its high end where it has more segments; a row that runs from its high end starts with
/// it (`high_end_row`). A row that starts with a gap has an empty first interval and this is the
/// stop of the first that holds residues (its query-anchored group is the record length's,
/// `HspStrands::master_frame`). `None` for a row without residues.
pub(crate) fn first_segment_stop(
    start: usize,
    mut residues: impl Iterator<Item = usize>,
) -> Option<usize> {
    let first = residues.find(|&n| n > 0)?;
    Some(start - 1 + CODON_LENGTH as usize * first)
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1460
/// The 1-based range `(from, to)` of a row of a report's `Hit` whose shown start and end are
/// `ends`: what NCBI's sorts and coverage read of the row of the Seq-align
/// (`CSeq_align::GetSeqRange`, `GetSeqStart` and `GetSeqStop`), for a row that a search wrote
/// or whose archive's segments `blast_formatter::pairwise`'s `HspCore::check_edit_script` rebuilt
/// and checked, whose Dense-seg covers the row's intervals (where it does not,
/// `seqalign_read::PairDenseg::truncated`, the report reads the row as stored,
/// `hit_sort::GivenScores`; `blast_formatter`'s other reads of a Seq-align read its rows as
/// stored, `blast_formatter::pairwise::row_ranges`). A translated row
/// of a plus frame (`plus_frame`) that runs from its high end (`high_end_row`, `residues` its
/// residues in each segment, `row_residues`) is the Std-seg's, whose range is the least and
/// greatest nucleotide of its intervals: `(low, high)`, where its ends say only its first and
/// last segments' starts. Every other row's range lies between its ends, from the lower to the
/// higher (a minus-strand row's start is its high end).
pub(crate) fn row_seq_range(
    ends: (usize, usize),
    plus_frame: bool,
    residues: impl Iterator<Item = usize> + Clone,
) -> (usize, usize) {
    match high_end_row(ends, plus_frame, residues) {
        Some((high, low)) => (low, high),
        None => (ends.0.min(ends.1), ends.0.max(ends.1)),
    }
}

/// The residues of row `row` in each operation of the edit script `ops`: both rows' in a `Sub`,
/// the query's in an `Ins`, the subject's in a `Del`, 0 where the row has a gap.
pub(crate) fn row_residues(
    ops: &[GapEditOp],
    row: AlignRow,
) -> impl Iterator<Item = usize> + Clone + '_ {
    ops.iter().map(move |op| match (op, row) {
        (GapEditOp::Sub(n), _)
        | (GapEditOp::Ins(n), AlignRow::Query)
        | (GapEditOp::Del(n), AlignRow::Subject) => *n as usize,
        _ => 0,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-438
/// The minus frame of the high end `high` (1-based) of a translated row `row` read as minus in a
/// record of `length` nucleotides, the length as given (`tabular_seqalign::frame`, `s_GetFrame`):
/// -1, -2 or -3 where the record holds the row, and -1, 0 or +1 past its end (the `int`
/// remainder of a negative distance). It is the one formula of the row's high-end minus frame:
/// the frame in which a row that runs from its high end is made a minus-strand row
/// (`descending_row`, in the record raised to that end, which holds it), the frame that the
/// reports show of a minus row past its Bioseq's end (`report::pairwise::shown_frame`:
/// blast_formatter's protein Bioseq that NCBI's scope finds for a nucleotide row, a database
/// record now shorter than the one searched), and the query-anchored group of a strandless query
/// row inside its Bioseq or past it, of its first segment's stop (`first_segment_stop`, the high
/// end of that segment: `HspStrands::strandless_query`, `s_GetStdsegMasterFrame`).
pub(crate) fn minus_frame_of_high_end(high: usize, length: usize, row: AlignRow) -> i8 {
    crate::report::tabular_seqalign::frame(high as i64 - 1, Strand::Minus, length as i64, row) as i8
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:820-842
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:937-942
/// The strands of the Dense-seg that `CreateDensegFromStdseg` makes of the Std-segs `segments`
/// (`collect_seq_align_data`): each row takes, in every segment, the strand of its first
/// segment with one; a first segment's gap row has none (`Strand::Unknown`, the Std-seg's empty
/// location), so a Smith-Waterman alignment of `-use_sw_tback` that starts with a gap in a minus
/// row is shown on the minus strand. Each X-drop row has one strand already.
fn dense_seg_strands(segments: &mut Segments) {
    for row in 0..2 {
        let mut row_strands = segments.strands.iter().skip(row).step_by(2);
        let Some(&strand) = row_strands.find(|&&strand| strand != Strand::Unknown) else {
            continue;
        };
        for known in segments.strands.iter_mut().skip(row).step_by(2) {
            *known = strand;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:779-791
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:909-935
/// The Dense-seg that `CreateDensegFromStdseg` makes of the empty rows of a BLASTX HSP of length 0
/// (`ungapped_rows_empty`) as the engine made them (`-db`, and `-subject`'s Seq-aligns that the
/// Seq-loc mapper leaves, `mapper_rewrites_empty_rows`): each row `(from, from - 1)` has the length
/// `to - from + 1` of 0 in the unsigned `TSeqPos`, so its one segment has length 0 and starts at
/// the rows' `from`, and no width is determined (both are 0), which resets the widths
/// (`HspStrands::no_widths`). The query row keeps the strand of its frame `query_frame`, the protein
/// row has none (`write_empty_rows`). The rows' `from` in the records are the lower of each row's
/// shown ends (the query's `(from + 1, from)` on a plus frame, `(from, from + 1)` on a minus frame,
/// `blastx::report::query_endpoints`; the subject's `(from + 1, from)`), which hold the
/// `-query_loc` and `-subject_loc` starts that `RemapToQueryLoc` and the mapper add.
pub(crate) fn empty_row_segments(
    hit: &crate::common::Hit,
    query_frame: i8,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    let q_from = hit.q_start.min(hit.q_end);
    let s_from = hit.s_start.min(hit.s_end);
    segments.clear();
    segments.push_starts([q_from as SubjectPos, s_from as SubjectPos]);
    segments.lens.push(0);
    segments
        .strands
        .extend([Strand::of_frame(query_frame), Strand::Unknown]);
    crate::report::query_anchored::HspStrands {
        query_minus: query_frame < 0,
        subject_minus: false,
        query_frame,
        no_widths: true,
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:783-786,834-836
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:126-140
/// The Dense-seg segments of a TBLASTN `-in_pssm -window_size 0` `-db` negative-frame NULLB-start
/// HSP whose every subject segment has a negative start (`-3`, `-2`, or `-1`): `CAlnMixMatches::Add`
/// treats row 1 as a gap-only segment and merges only the query row.
pub(crate) fn empty_subject_row_segments(
    hit: &crate::common::Hit,
    subject_frame: i8,
    segments: &mut Segments,
) -> crate::report::query_anchored::HspStrands {
    let q_from = hit.q_start.min(hit.q_end).saturating_sub(1) as i32;
    let len = (hit.q_end.abs_diff(hit.q_start) + 1) as i32;
    segments.clear();
    segments.push_starts([SubjectPos::from(q_from), GAP_VALUE]);
    segments.lens.push(len);
    segments.strands.extend([Strand::Unknown, Strand::Unknown]);
    crate::report::query_anchored::HspStrands {
        query_minus: false,
        subject_minus: subject_frame < 0,
        query_frame: 0,
        no_widths: false,
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:89-100
fn get_curr_pos(pos: &mut SubjectPos, pos2advance: SubjectPos) -> SubjectPos {
    let retval = if *pos < 0 {
        -(*pos + pos2advance - 1)
    } else {
        *pos
    };
    *pos += pos2advance;
    retval
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:114-145
/// (The result, a `TSeqPos`, is stored in a `TSignedSeqPos`; it is not negative.)
#[allow(clippy::too_many_arguments)]
fn get_alignment_start(
    curr_pos: &mut SubjectPos,
    num: SubjectPos,
    strand: Strand,
    translate: bool,
    length: SubjectPos,
    original_length: SubjectPos,
    frame: i8,
) -> SubjectPos {
    let frame = SubjectPos::from(frame);
    if strand == Strand::Minus {
        if translate {
            original_length - CODON_LENGTH * (get_curr_pos(curr_pos, num) + num) + frame + 1
        } else {
            length - get_curr_pos(curr_pos, num) - num
        }
    } else if translate {
        frame - 1 + CODON_LENGTH * get_curr_pos(curr_pos, num)
    } else {
        get_curr_pos(curr_pos, num)
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:147-151
fn get_protein_frame_length(nuc_length: SubjectPos, frame: i8) -> SubjectPos {
    (nuc_length - (SubjectPos::from(frame).abs() - 1) % CODON_LENGTH) / CODON_LENGTH
}

/// The segments of `hsp` (`s_CollectSeqAlignData` over the whole edit script): one per
/// edit-script operation, in script order.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:168-268
/// An empty script (no NCBI counterpart: every gapped `BlastHSP` has one) stands for one
/// substitution over the query's extent (`HspRecord::ops`).
fn collect_seq_align_data(
    hsp: &HspRecord<'_>,
    query_length: SubjectPos,
    subject_length: SubjectPos,
    translate1: bool,
    translate2: bool,
    segments: &mut Segments,
) {
    segments.clear();
    let mut start1 = SubjectPos::from(hsp.q_offset);
    let mut start2 = hsp.s_offset;
    let mut length1 = query_length;
    let mut length2 = subject_length;
    if translate1 {
        length1 = get_protein_frame_length(length1, hsp.q_frame);
    }
    if translate2 {
        length2 = get_protein_frame_length(length2, hsp.s_frame);
    }
    let m_strand = Strand::of_frame(hsp.q_frame);
    let s_strand = Strand::of_frame(hsp.s_frame);
    // (In `int`: the end of an archive's query row past 2^31 is wrapped,
    // `nucleotide_row_segments`.)
    let whole = [GapEditOp::Sub(hsp.q_end.wrapping_sub(hsp.q_offset) as u32)];
    let ops = if hsp.ops.is_empty() {
        &whole[..]
    } else {
        hsp.ops
    };
    for (esp_index, op) in ops.iter().enumerate() {
        let num = SubjectPos::from(op.num() as i32);
        match *op {
            GapEditOp::Sub(_) => {
                let m_start = get_alignment_start(
                    &mut start1,
                    num,
                    m_strand,
                    translate1,
                    length1,
                    query_length,
                    hsp.q_frame,
                );
                let s_start = get_alignment_start(
                    &mut start2,
                    num,
                    s_strand,
                    translate2,
                    length2,
                    subject_length,
                    hsp.s_frame,
                );
                segments.strands.extend([m_strand, s_strand]);
                segments.push_starts([m_start, s_start]);
            }
            GapEditOp::Ins(_) => {
                let m_start = get_alignment_start(
                    &mut start1,
                    num,
                    m_strand,
                    translate1,
                    length1,
                    query_length,
                    hsp.q_frame,
                );
                segments.strands.extend([
                    m_strand,
                    if esp_index == 0 {
                        Strand::Unknown
                    } else {
                        s_strand
                    },
                ]);
                segments.push_starts([m_start, GAP_VALUE]);
            }
            GapEditOp::Del(_) => {
                let s_start = get_alignment_start(
                    &mut start2,
                    num,
                    s_strand,
                    translate2,
                    length2,
                    subject_length,
                    hsp.s_frame,
                );
                segments.strands.extend([
                    if esp_index == 0 {
                        Strand::Unknown
                    } else {
                        m_strand
                    },
                    s_strand,
                ]);
                segments.push_starts([GAP_VALUE, s_start]);
            }
        }
        segments.lens.push(num as i32);
    }
}

/// `query_length` of the HSP coverage score (`BLASTHspListToSeqAlign` passes a translated
/// query's length in protein letters, Int4 division; the ungapped conversion passes the
/// length itself).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1497-1503
pub fn coverage_query_length(run: &RunRecord<'_>, searched_length: i32) -> i32 {
    if run.gapped && query_is_translated(run.program) {
        searched_length / 3
    } else {
        searched_length
    }
}

/// `Blast_QueryIsTranslated` of the program (blastx, tblastx).
fn query_is_translated(program: Program) -> bool {
    matches!(program, Program::Blastx | Program::Tblastx)
}

/// `Blast_SubjectIsTranslated` of the program (tblastn, tblastx).
fn subject_is_translated(program: Program) -> bool {
    matches!(program, Program::Tblastn | Program::Tblastx)
}

/// The HSP's coverage of the query, in percent (`hsp_percent_coverage`; NCBI's tabular
/// `qcovhsp` is this value cut to an integer).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1034-1043
pub fn query_coverage(q_offset: i32, q_end: i32, query_length: i32) -> f64 {
    let mut pct = 0.0;
    if query_length > 0 {
        pct = 100.0 * f64::from(q_end - q_offset) / f64::from(query_length);
        if pct < 99.0 {
            pct += 0.5;
        }
    }
    pct
}

/// The "Blast Type" of the run's program: `EProgramToTaskName` of `ProgramNameToEnum` of the
/// program name and the `EProgram` value (`RunRecord::program_type` where the program does not
/// name it: psiblast, PSI-TBLASTN, rpsblast, rpstblastn). The program name of every BLASTN task
/// is "blastn" (`Blast_ProgramNameFromType`, blast_format.cpp:94), and of every BLASTP task
/// "blastp".
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:56-72
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:676-700
fn blast_type(run: &RunRecord<'_>) -> (&'static str, i32) {
    use crate::report::record::ProgramType;
    match run.program_type {
        Some(program_type) => (
            program_type.name(),
            match program_type {
                ProgramType::RpsBlast => 6,
                ProgramType::RpsTblastn => 7,
                ProgramType::PsiBlast => 10,
                ProgramType::PsiTblastn => 11,
                ProgramType::DeltaBlast => 14,
            },
        ),
        None => match run.program {
            Program::Blastn => ("blastn", 1),
            Program::Blastp => ("blastp", 2),
            Program::Blastx => ("blastx", 3),
            Program::Tblastn => ("tblastn", 4),
            Program::Tblastx => ("tblastx", 5),
        },
    }
}

/// The value of a `User-field`'s `data` that BLAST sets.
enum UserData {
    Bool(bool),
    Int(i32),
}

/// A `user` Annotdesc with one field (`CUser_object::AddField`).
///
/// NCBI reference (598d8ae6): c++/src/objects/general/general.asn:128-136
/// (`data`: `str` 0, `int` 1, `real` 2, `bool` 3, general.asn:136-140.)
fn write_user_object<E: Encoder>(enc: &mut E, type_str: &[u8], label: &[u8], data: UserData) {
    // `Annotdesc` choice variant `user` (`User-object`, index 4;
    // objects/seq/seq.asn:440-445).
    enc.variant("Annotdesc", "user", 4);
    enc.begin_sequence("User-object");
    enc.member("type", 1);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(type_str);
    enc.end_variant();
    enc.end_member();
    enc.member("data", 2);
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("User-field");
    enc.member("label", 0);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(label);
    enc.end_variant();
    enc.end_member();
    enc.member("data", 2);
    match data {
        UserData::Int(value) => {
            enc.variant("User-field_data", "int", 1);
            enc.int(value);
        }
        UserData::Bool(value) => {
            enc.variant("User-field_data", "bool", 3);
            enc.boolean(value);
        }
    }
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
    enc.end_variant();
}

/// The Seq-annot's `desc` (an Annot-descr, SET OF Annotdesc): the three user objects.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:330-381
/// A `-subject` search has no database name (`n/a`). A `-db` named `n/a` or `SRA` is
/// refused by the search programs (`check_database`), so their title is written (a byte that
/// NCBI's ASN.1 text or binary stream replaces is written as `#` with NCBI's post,
/// `write_query_to`); blast_formatter's database name is the archive's (`DatabaseDesc::of_name`).
fn write_desc<E: Encoder>(enc: &mut E, desc: &AnnotDesc<'_>) {
    enc.member("desc", 3);
    enc.begin_list(true);
    enc.element();
    write_user_object(
        enc,
        b"Hist Seqalign",
        b"Hist Seqalign",
        UserData::Bool(true),
    );
    enc.element();
    write_user_object(
        enc,
        b"Blast Type",
        desc.task.as_bytes(),
        UserData::Int(desc.program),
    );
    enc.element();
    match desc.database {
        DatabaseDesc::None => {
            write_user_object(enc, b"Blast Database Title", b"n/a", UserData::Bool(false))
        }
        DatabaseDesc::Sra(name) => {
            write_user_object(enc, b"Blast Database Title", name, UserData::Bool(true))
        }
        DatabaseDesc::Title { title, nucleotide } => write_user_object(
            enc,
            b"Blast Database Title",
            title,
            UserData::Bool(nucleotide),
        ),
    }
    enc.end_list();
    enc.end_member();
}

/// What the Seq-annot's `desc` says of a search: `CreateSeqAnnotFromSeqAlignSet`'s `program`
/// and its database (cited at `write_desc`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AnnotDesc<'a> {
    /// The task name of `program` (`EProgramToTaskName`) and its number (`EProgram`): the label and
    /// value of the "Blast Type" user object.
    pub(crate) task: &'static str,
    pub(crate) program: i32,
    /// The "Blast Database Title" user object.
    pub(crate) database: DatabaseDesc<'a>,
}

impl<'a> AnnotDesc<'a> {
    /// The `desc` of a search program's run `run`: its program's type, and its database's title
    /// (`RunRecord::db_title`), or `n/a` for `-subject`.
    pub(crate) fn of_run(run: &RunRecord<'a>) -> Self {
        let (task, program) = blast_type(run);
        AnnotDesc {
            task,
            program,
            database: match run.db_title {
                None => DatabaseDesc::None,
                Some(title) => DatabaseDesc::Title {
                    title,
                    nucleotide: RequestKind::from(run.program).subject_is_nucleotide(),
                },
            },
        }
    }
}

/// The value of the "Blast Database Title" user object (`CreateSeqAnnotFromSeqAlignSet`, cited
/// at `write_desc`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DatabaseDesc<'a> {
    /// No database name (a search of `-subject` sequences), or the name `n/a`: `n/a`, false.
    None,
    /// The database name `SRA` (any case): the name, true.
    Sra(&'a [u8]),
    /// Another database: its title (`db_title`: the titles of the names of its list, each its
    /// name when it has none, joined by `; `) and whether the program's subjects are nucleotide
    /// (`Blast_SubjectIsNucleotide`).
    Title { title: &'a [u8], nucleotide: bool },
}

impl<'a> DatabaseDesc<'a> {
    /// The value for the database name `name` (`m_DbName`, empty for `-subject` sequences) whose
    /// title is `title`, with nucleotide subjects or not: NCBI's comparisons of the name.
    pub(crate) fn of_name(name: &'a [u8], title: &'a [u8], nucleotide: bool) -> Self {
        if name.is_empty() || name.eq_ignore_ascii_case(b"n/a") {
            DatabaseDesc::None
        } else if name.eq_ignore_ascii_case(b"SRA") {
            DatabaseDesc::Sra(name)
        } else {
            DatabaseDesc::Title { title, nucleotide }
        }
    }
}

/// LOSAT's refusal of a database search (`-db name`) for a Seq-annot format, made before the
/// search: a database named `n/a` or `SRA` (compared without case), for which NCBI writes another
/// third user object (`CreateSeqAnnotFromSeqAlignSet` above). The title of any other database is
/// written as NCBI writes it, also with a byte that NCBI's stream replaces (`write_query_to`).
pub fn check_database(
    format: SerialFormat,
    name: impl AsRef<[u8]>,
    program: Program,
) -> anyhow::Result<()> {
    let name = name.as_ref();
    if name.eq_ignore_ascii_case(b"n/a") || name.eq_ignore_ascii_case(b"SRA") {
        let shown = String::from_utf8_lossy(name);
        anyhow::bail!(
            "a database named \"{shown}\" (which NCBI BLAST+ describes as no database or as SRA in output format {}) is not supported by LOSAT's {}",
            format.outfmt(),
            program.name()
        );
    }
    Ok(())
}

/// A Score with an integer value.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1098-1110
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:283-289
fn write_score_int<E: Encoder>(enc: &mut E, name: &str, value: i32) {
    write_score_id(enc, name);
    enc.member("value", 1);
    enc.variant("Score_value", "int", 1);
    enc.int(value);
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
}

/// A Score with a real value (`s_MakeScore` with `false`, see `write_score_int`).
fn write_score_real<E: Encoder>(enc: &mut E, name: &str, value: f64) {
    write_score_id(enc, name);
    enc.member("value", 1);
    enc.variant("Score_value", "real", 0);
    enc.real(value);
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
}

/// The start of a Score: its `id str`.
fn write_score_id<E: Encoder>(enc: &mut E, name: &str) {
    enc.element();
    enc.begin_sequence("Score");
    enc.member("id", 0);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(name.as_bytes());
    enc.end_variant();
    enc.end_member();
}

/// The scores of an HSP, in NCBI's order and under its conditions, as the elements of a
/// SET OF Score that the caller has opened (`score` of a gapped Seq-align, `scores` of an
/// ungapped Std-seg).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1162-1231
/// Every caller passes an empty `seqid_list` (`emptyList` in the callers below; the list goes to
/// `write_use_this_seqid`).
fn write_score_list<E: Encoder>(enc: &mut E, hsp: &HspRecord<'_>, query_length: i32) {
    if hsp.score != 0 {
        write_score_int(enc, "score", hsp.score);
        write_score_int(enc, "blast_score", hsp.score);
    }
    if hsp.num > 1 {
        write_score_int(enc, "sum_n", hsp.num);
    }
    if !seqalign_evalue_absent(hsp.evalue) {
        let score_type = if hsp.num <= 1 { "e_value" } else { "sum_e" };
        write_score_real(enc, score_type, seqalign_evalue(hsp.evalue));
    }
    if seqalign_bit_score_present(hsp.bit_score) {
        write_score_real(enc, "bit_score", hsp.bit_score);
    }
    if hsp.num_ident >= 0 {
        write_score_int(enc, "num_ident", hsp.num_ident);
    }
    if hsp.comp_adjust > 0 {
        write_score_int(enc, "comp_adjustment_method", i32::from(hsp.comp_adjust));
    }
    if hsp.num_positives > 0 {
        write_score_int(enc, "num_positives", hsp.num_positives);
    }
    if query_length > 0 {
        write_score_real(
            enc,
            "hsp_percent_coverage",
            query_coverage(hsp.q_offset, hsp.q_end + hsp.q_left_out, query_length),
        );
    }
}

/// The Dense-seg of an HSP of a non-translated search, with the remap of the query row
/// (`RemapToQueryLoc`: the `-query_loc` start added to every start that is not a gap) and
/// of the subject row (`s_RemapToSubjectLoc` of a `-subject` search: the `-subject_loc`
/// start, on the plus strand that LOSAT's ranges have).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:271-301
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:890-918
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:74-81
fn write_dense_seg<E: Encoder>(
    enc: &mut E,
    query_id: &SeqId<'_>,
    subject_id: &SeqId<'_>,
    segments: &Segments,
    offsets: [SubjectPos; 2],
) {
    enc.begin_sequence("Dense-seg");
    enc.member("dim", 0);
    enc.int(BLAST_ALIGNMENT_DIM);
    enc.end_member();
    enc.member("numseg", 1);
    enc.int(segments.lens.len() as i32);
    enc.end_member();
    enc.member("ids", 2);
    enc.begin_list(false);
    enc.element();
    query_id.write(enc);
    enc.element();
    subject_id.write(enc);
    enc.end_list();
    enc.end_member();
    enc.member("starts", 3);
    enc.begin_list(false);
    // Query starts (even indices) are NCBI's 32-bit `TSignedSeqPos`; subject starts (odd
    // indices) use `big_int` so positions >= 2^31 are written as their values.
    let q_off = offsets[0];
    let s_off = offsets[1];
    for [q, s] in segments.stored_starts().pairs() {
        enc.element();
        enc.int(if q >= 0 { (q + q_off) as i32 } else { q as i32 });
        enc.element();
        enc.big_int(if s >= 0 { s + s_off } else { s });
    }
    enc.end_list();
    enc.end_member();
    enc.member("lens", 4);
    enc.begin_list(false);
    for &len in &segments.lens {
        enc.element();
        enc.int(len);
    }
    enc.end_list();
    enc.end_member();
    enc.member("strands", 5);
    enc.begin_list(false);
    for &strand in &segments.strands {
        enc.element();
        enc.begin_named("Na-strand");
        enc.enumerated(strand.name(), strand.value());
        enc.end_named();
    }
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
}

/// The strands of a Dense-seg after `s_RemapToSubjectLoc` of a `-subject` search: NCBI maps
/// every Seq-align of a subject whose source can return partial sequences through a
/// `CSeq_loc_Mapper` (the subject's location: the record or its `-subject_loc` interval),
/// which rebuilds the Dense-seg. A row that is not a gap keeps its strand, `unknown` becoming
/// `plus`; a gap takes the strand of the row's first segment that is not a gap (`unknown`
/// becoming `plus`). (The starts move by the interval's start, `write_dense_seg`.)
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1541-1547
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1242-1269
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1397-1402
/// A `-subject` record's location is an interval with the reader's strand
/// (blast_fasta_input.cpp:418-430: `unknown` for a protein, `both` for a nucleotide), so the
/// mapping keeps the strand of a mapped plus or minus row.
fn remap_strands(segments: &mut Segments) {
    let numseg = segments.lens.len();
    let mut known = [Strand::Plus; 2];
    for (row, known) in known.iter_mut().enumerate() {
        if let Some(seg) = (0..numseg).find(|&seg| !segments.is_gap(2 * seg + row)) {
            let strand = segments.strands[2 * seg + row];
            *known = if strand == Strand::Unknown {
                Strand::Plus
            } else {
                strand
            };
        }
    }
    for index in 0..segments.strands.len() {
        let strand = segments.strands[index];
        segments.strands[index] = if !segments.is_gap(index) {
            if strand == Strand::Unknown {
                Strand::Plus
            } else {
                strand
            }
        } else {
            known[index % 2]
        };
    }
}

/// A Seq-loc `int`: the Seq-interval `from`..`to` on `strand` of `id` (BLAST sets the strand
/// of every interval it makes, `unknown` included, so it is always written).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:79-99
fn write_seq_interval<E: Encoder>(
    enc: &mut E,
    id: &SeqId<'_>,
    from: SubjectPos,
    to: SubjectPos,
    strand: Strand,
) {
    enc.variant("Seq-loc", "int", 3);
    enc.begin_sequence("Seq-interval");
    enc.member("from", 0);
    enc.big_int(from);
    enc.end_member();
    enc.member("to", 1);
    enc.big_int(to);
    enc.end_member();
    enc.member("strand", 2);
    enc.begin_named("Na-strand");
    enc.enumerated(strand.name(), strand.value());
    enc.end_named();
    enc.end_member();
    enc.member("id", 3);
    id.write(enc);
    enc.end_member();
    enc.end_sequence();
    enc.end_variant();
}

/// A Seq-loc `empty`: the gap row of a Std-seg (`master_loc`'s `SetEmpty` of `master`, see
/// `write_std_segs`).
fn write_seq_loc_empty<E: Encoder>(enc: &mut E, id: &SeqId<'_>) {
    enc.variant("Seq-loc", "empty", 1);
    id.write(enc);
    enc.end_variant();
}

/// The start of a Std-seg (an element of the caller's SEQUENCE OF Std-seg): `dim` and `ids`,
/// then `loc` opened for its two Seq-locs (closed by `end_std_seg_locs`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:94-98
/// (BLAST sets `dim` to `kBlastAlignmentDim`, so it is written.)
fn begin_std_seg<E: Encoder>(enc: &mut E, query_id: &SeqId<'_>, subject_id: &SeqId<'_>) {
    enc.element();
    enc.begin_sequence("Std-seg");
    enc.member("dim", 0);
    enc.int(BLAST_ALIGNMENT_DIM);
    enc.end_member();
    enc.member("ids", 1);
    enc.begin_list(false);
    enc.element();
    query_id.write(enc);
    enc.element();
    subject_id.write(enc);
    enc.end_list();
    enc.end_member();
    enc.member("loc", 2);
    enc.begin_list(false);
}

/// The end of a Std-seg's `loc` (`begin_std_seg`).
fn end_std_seg_locs<E: Encoder>(enc: &mut E) {
    enc.end_list();
    enc.end_member();
}

/// Whether the Std-seg of segment `seg` (of `numseg`, `gap` telling whether a segment has a
/// gap row) is kept by the mapper of `s_RemapToSubjectLoc` (a `-subject` search; see
/// `remap_strands`), which rebuilds the Std-segs and leaves out the first and the last segment
/// when it has fewer than two aligned rows (once each: a segment that becomes first or last
/// stays). An X-drop edit script starts and ends with a substitution, so this keeps its every
/// segment; a Smith-Waterman alignment of `-use_sw_tback` can start with a gap (line PS item
/// PS12d, line RG item X4b-gap), whose first segment the mapper leaves out.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1568-1580
fn std_seg_kept(seg: usize, numseg: usize, gap: impl Fn(usize) -> bool) -> bool {
    (seg != 0 || !gap(0)) && (seg + 1 != numseg || !gap(seg))
}

/// What `-subject`'s Seq-loc mapper keeps of a gapped translated HSP whose edit script is `ops`
/// (one Std-seg per operation, `collect_seq_align_data`; `std_seg_kept`): the operations `kept`,
/// and the letters of the operations it leaves out before them (`start`) and after them (`end`),
/// each `[query, subject]` in the rows' letters (a `Del` has the subject's, an `Ins` the
/// query's). The mapped HSP starts `start` letters later in each row and ends `end` letters
/// earlier; its scores are the HSP's, its coverage too (`MappedScript::query_left_out`). BLASTX
/// and TBLASTN apply it once to the records of a `-subject` report
/// (`algorithm::blastx::runtime::BatchResults::put_in_report_order`,
/// `algorithm::tblastn::stage_d_results::KappaResultHitList::put_in_report_order`, which refuse
/// a second mapping), so that every format, the Seq-aligns (`write_std_segs`) among them, reads
/// the mapped HSP. An empty script (an ungapped HSP) keeps everything.
pub(crate) fn mapped_script(ops: &[GapEditOp]) -> MappedScript {
    let numseg = ops.len();
    let gap = |seg: usize| !ops[seg].is_sub();
    let first = usize::from(numseg > 0 && !std_seg_kept(0, numseg, gap));
    let last = if numseg > first && !std_seg_kept(numseg - 1, numseg, gap) {
        numseg - 1
    } else {
        numseg
    };
    let letters = |dropped: &[GapEditOp]| {
        dropped.iter().fold([0u32; 2], |[q, s], op| match *op {
            GapEditOp::Sub(n) => [q + n, s + n],
            GapEditOp::Ins(n) => [q + n, s],
            GapEditOp::Del(n) => [q, s + n],
        })
    };
    MappedScript {
        kept: first..last,
        start: letters(&ops[..first]),
        end: letters(&ops[last..]),
    }
}

/// The part of an edit script that `-subject`'s Seq-loc mapper keeps (`mapped_script`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct MappedScript {
    /// The kept operations' indices.
    pub(crate) kept: std::ops::Range<usize>,
    /// The `[query, subject]` letters of the operations left out before `kept`.
    pub(crate) start: [u32; 2],
    /// The `[query, subject]` letters of the operations left out after `kept`.
    pub(crate) end: [u32; 2],
}

impl MappedScript {
    /// Whether the mapper leaves out an operation.
    pub(crate) fn drops(&self, ops: &[GapEditOp]) -> bool {
        self.kept != (0..ops.len())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1221-1225
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:184-189
    /// The query letters that the mapper leaves out (of an end `Ins`), which the HSP's
    /// `hsp_percent_coverage` (`query_coverage`, the tables' `qcovhsp`) still counts: NCBI
    /// computes that score on the BlastHSP before `s_RemapToSubjectLoc`, whose mapper keeps the
    /// Seq-align's scores (`HspRecord::q_left_out`).
    pub(crate) fn query_left_out(&self) -> u32 {
        self.start[0] + self.end[0]
    }
}

/// The Std-segs of an HSP of a gapped translated search (`segs std`), one per segment, with
/// the remap of the query row (`RemapToQueryLoc`, `CStd_seg::OffsetRow`: the `-query_loc`
/// start added to an interval's ends) and of the subject row (`s_RemapToSubjectLoc` of a
/// `-subject` search: the `-subject_loc` start of `offsets`, on the plus strand that LOSAT's
/// ranges have; the mapper keeps each interval's strand, `CMappingRange::Map_Strand` with
/// the strand set). The records of a `-subject` report come mapped (`mapped_script`, which
/// leaves out the end segments that the mapper drops): every segment is written.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:306-368
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Std_seg.cpp:170-189
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_mapper_base.cpp:312-327
fn write_std_segs<E: Encoder>(
    enc: &mut E,
    query_id: &SeqId<'_>,
    subject_id: &SeqId<'_>,
    segments: &Segments,
    translate: [bool; 2],
    offsets: [SubjectPos; 2],
    last_seg_fuzz: Option<(u32, bool)>,
) {
    let numseg = segments.lens.len();
    let ids = [query_id, subject_id];
    enc.begin_list(false);
    for seg in 0..numseg {
        let is_last = seg + 1 == numseg;
        begin_std_seg(enc, query_id, subject_id);
        for row in 0..2 {
            enc.element();
            let start = segments.start(2 * seg + row);
            if start == GAP_VALUE {
                write_seq_loc_empty(enc, ids[row]);
            } else {
                let len = SubjectPos::from(segments.lens[seg]);
                let mut stop = if translate[row] {
                    start + CODON_LENGTH * len - 1
                } else {
                    start + len - 1
                };
                // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1565
                if is_last && row == 0 {
                    if let Some((_, query_to_sub)) = last_seg_fuzz {
                        stop -= SubjectPos::from(query_to_sub);
                    }
                }
                // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1565
                let fuzz = if is_last && row == 1 {
                    last_seg_fuzz.map(|(alt, _)| alt.wrapping_add(offsets[1] as u32))
                } else {
                    None
                };
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:344-355
                // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1565
                if start < 0 || fuzz.is_some() {
                    write_seq_interval_pos(
                        enc,
                        ids[row],
                        (
                            start.wrapping_add(offsets[row]) as u32,
                            stop.wrapping_add(offsets[row]) as u32,
                        ),
                        segments.strands[2 * seg + row],
                        (None, fuzz),
                    );
                } else {
                    write_seq_interval(
                        enc,
                        ids[row],
                        start + offsets[row],
                        stop + offsets[row],
                        segments.strands[2 * seg + row],
                    );
                }
            }
        }
        end_std_seg_locs(enc);
        enc.end_sequence();
    }
    enc.end_list();
}

/// The interval `(from, to)` of one row of an ungapped HSP (`offset`, `end` exclusive, in
/// the frame's letters; `length` the row's searched nucleotide length for a frame).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1348-1361
/// (The subject's interval, :1363-1377, is the same with `subject_length`.)
pub(crate) fn ungapped_interval(
    offset: SubjectPos,
    end: SubjectPos,
    frame: i8,
    length: SubjectPos,
) -> (SubjectPos, SubjectPos) {
    let frame = SubjectPos::from(frame);
    if frame == 0 {
        (offset, end - 1)
    } else if frame > 0 {
        (
            CODON_LENGTH * offset + frame - 1,
            CODON_LENGTH * end + frame - 2,
        )
    } else {
        (
            length - CODON_LENGTH * end + frame + 1,
            length - CODON_LENGTH * offset + frame,
        )
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:226-230
/// Whether the Std-seg rows of an ungapped HSP from `offset` to `end` (exclusive, in its frame's
/// letters) are empty: an HSP of length 0, whose rows `ungapped_interval` ends one before they
/// start (a `CRange` from `from` to one less than `from` is empty, so `CSeq_align::GetSeqRange`
/// throws on them). BLASTX's one-hit word finder with `-window_size 0` reports such HSPs
/// (`algorithm::blastx::empty_rows`); every other reported HSP has rows of its letters. The one
/// predicate of every writer (`HspRecord::rows_empty`, `PairwiseHit::rows_empty`,
/// `empty_rows::rows_empty`).
#[inline]
pub(crate) fn ungapped_rows_empty(offset: i64, end: i64) -> bool {
    end == offset
}

/// A row of a pairwise Seq-align (`CSeq_align::TDim`): the query's, 0, and the subject's, 1;
/// its owner, which also owns how the formatters hold the rows' positions, is
/// `core::subject_pos`.
pub(crate) use crate::core::subject_pos::AlignRow;

/// Why `CSeq_align::GetSeqRange` throws on a row of a translated search's Seq-align (`segs std`,
/// one Std-seg per segment of an HSP's edit script, `write_std_segs`): the exceptions of
/// `Seq_align.cpp`, which `row_range_exception` makes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RowRangeError {
    /// `Row is empty` (Seq_align.cpp:227): no segment has a location of letters in the row, the
    /// rows of an ungapped HSP of length 0 (`ungapped_rows_empty`).
    Empty,
    /// `Row seqids not consistent. Cannot determine range.` (Seq_align.cpp:186): the row's first
    /// Std-seg has no location of letters (`empty`, the gap row of a segment), so the row takes no
    /// Seq-id there, and the first segment with an interval compares its Seq-id with that unset
    /// one. A gapped HSP whose edit script starts with a gap in the row: an alignment of the
    /// Smith-Waterman redo (`-use_sw_tback`), which `ALIGN_EX` runs from the Smith-Waterman start;
    /// an X-drop alignment starts with a substitution. A gap at the row's end is read as any.
    SeqidsNotConsistent,
}

/// The `__FILE__` of `Seq_align.cpp` in BLAST+'s build (the `seq` library compiles it from
/// `src/objects/seq`), as NCBI's reports name it.
const SEQ_ALIGN_CPP: &str = "src/objects/seq/../seqalign/Seq_align.cpp";

/// `CSeq_align::GetSeqRange`'s exception `error` (`RowRangeError`) where a formatter asks for the
/// range of such a row: `Row is empty` (Seq_align.cpp:227; the deflines of outfmt 0, `qcovs`, BLAST
/// XML with `-db`), `Row seqids not consistent. Cannot determine range.` (Seq_align.cpp:186; the
/// same readers of a row that starts with a gap, and the prefetch).
pub(crate) fn row_range_exception(error: RowRangeError) -> NcbiException {
    let (line, kind, message) = match error {
        RowRangeError::Empty => (
            227,
            "CSeqalignException::eInvalidAlignment",
            "CSeq_align::GetSeqRange(): Row is empty",
        ),
        RowRangeError::SeqidsNotConsistent => (
            186,
            "CSeqalignException::eInvalidRowNumber",
            "CSeq_align::GetSeqRange(): Row seqids not consistent. Cannot determine range.",
        ),
    };
    seq_align_exception(line, kind, message)
}

/// A `CSeqalignException` that `Seq_align.cpp` throws at `line`, of the error code `kind`
/// (`CSeqalignException::eInvalidAlignment` ...), with `message` (no function in the report:
/// `CSeq_align`'s methods throw with the method's name in the message).
pub(crate) fn seq_align_exception(
    line: u32,
    kind: &'static str,
    message: impl Into<Vec<u8>>,
) -> NcbiException {
    NcbiException::new(
        ThrowSite {
            file: SEQ_ALIGN_CPP,
            line,
            kind,
            function: None,
        },
        message,
    )
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:788-803
/// `CreateDensegFromStdseg(): Std-seg segment lengths not accurate!` (Seq_align.cpp:801): the
/// Std-seg of `-subject` that the Seq-loc mapper rewrote, a query row of one
/// nucleotide and an empty subject row (0 is neither 3 nor a third of 1, nor 1), where a formatter
/// makes a Dense-seg of it (the tabular rows' alignment block, BLAST XML).
pub(crate) fn std_seg_lengths_not_accurate() -> NcbiException {
    seq_align_exception(
        801,
        "CSeqalignException::eInvalidInputAlignment",
        "CreateDensegFromStdseg(): Std-seg segment lengths not accurate!",
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1540-1546,1630-1637
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:1403-1436
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:453-478
/// `-subject`'s remap of a BLASTX or TBLASTN Seq-align (`s_RemapToSubjectLoc`, `RemapAlignToLoc`)
/// whose query and subject ids the mapper takes for one sequence
/// (`seqid::relation::mapper_synonyms`): the mapper, which has no scope, gives the subject's
/// molecule type to the query row too, whose segment lengths, of the other molecule type,
/// contradict it, and `CSeq_align_Mapper_Base::x_Init` throws `CAnnotMapperException::
/// eBadAlignment` (`subject_remap_stop`).
pub(crate) fn subject_remap_exception() -> NcbiException {
    NcbiException::new(
        ThrowSite {
            file: "src/objects/seq/seq_align_mapper_base.cpp",
            line: 478,
            kind: "CAnnotMapperException::eBadAlignment",
            function: Some("ncbi::objects::CSeq_align_Mapper_Base::x_Init"),
        },
        "Segment lengths in std-seg alignment are inconsistent with sequence types",
    )
}

/// The Seq-align id of record `index` of `records` (queries, or `-subject`'s records) read with
/// `-parse_deflines`, whose `CSeq_loc_Mapper_Base::CollectSynonyms` `subject_remap_stop` asks
/// (`seqid::relation::mapper_synonyms`): its best id (`FindBestChoice` with `BestRank`; a PSSM's
/// first id; a repeated query's own record's, `RecordNames::seq_loc`). `None` without the option
/// (a generated id): the batch goes on.
fn record_alignment_id<R: crate::blastinput::fasta_reader::NamedRecord>(
    records: &[R],
    index: usize,
) -> Option<&crate::seqid::model::ParsedSeqId> {
    records
        .get(index)
        .and_then(|record| record.names().seq_loc)
        .map(|ids| &ids.best)
}

/// The stop of a BLASTX or TBLASTN query batch searched against `-subject`'s records
/// (`subject_remap_exception`): `aligned_by_query` names each query (index of `queries`) and the
/// subjects (indices of `subjects`) of its hit lists that get a Seq-align, and the batch stops
/// where one of them has a query and a subject whose Seq-align ids (`record_alignment_id`) the
/// remap's mapper takes for one sequence (`seqid::relation::mapper_synonyms`; not every pair that
/// `CSeq_id::Match`es: `tr||N` and `sp||N` run). Each aligned pair is screened without heap
/// allocation by `handle_tree` equality and stack-only `MapperHandleHashes::may_match`, and every
/// flagged pair is confirmed by exact `mapper_synonyms`. NCBI makes a batch's Seq-aligns at the
/// end of its search, so the run ends there, rc 255, before any byte of the batch's reports, after
/// those of the batches before (no epilog). A pair that NCBI's scope takes for one sequence is
/// refused before (`seqid::id_scope::IdScope::add_record`). `None`: the batch goes on.
pub(crate) fn subject_remap_stop<R, S>(
    queries: &[R],
    subjects: &[R],
    aligned_by_query: impl IntoIterator<Item = (usize, S)>,
) -> Option<anyhow::Error>
where
    R: crate::blastinput::fasta_reader::NamedRecord,
    S: IntoIterator<Item = usize>,
{
    for (query, aligned_subjects) in aligned_by_query {
        let Some(query_id) = record_alignment_id(queries, query) else {
            continue;
        };
        let query_tree = crate::seqid::mask_handle::handle_tree(query_id);
        let mut query_hashes: Option<Option<crate::seqid::relation::MapperHandleHashes>> = None;
        for subject in aligned_subjects {
            let Some(subject_id) = record_alignment_id(subjects, subject) else {
                continue;
            };
            if crate::seqid::mask_handle::handle_tree(subject_id) != query_tree {
                continue;
            }
            let Some(qh) = *query_hashes
                .get_or_insert_with(|| crate::seqid::relation::mapper_handle_hashes(query_id))
            else {
                break;
            };
            if crate::seqid::relation::mapper_handle_hashes(subject_id)
                .is_some_and(|sh| qh.may_match(&sh))
                && crate::seqid::relation::mapper_synonyms(query_id, subject_id)
            {
                return Some(crate::cli::NativeError::exception(&subject_remap_exception()).into());
            }
        }
    }
    None
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637,1855-1860
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:459-463
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:1403-1437
/// Whether `s_RemapToSubjectLoc` keeps the Seq-align of query `q` of `queries` (the call's) and
/// record `s` of `subjects` (`-subject`'s) at the searched coordinates
/// (`seqid::relation::subject_remap_kept` of their Seq-align ids, `record_alignment_id`; line WUX
/// items D-59-3, D-59-11). NCBI remaps every `-subject` pair: a subject's location is an interval
/// also without `-subject_loc` or with one from the first letter, so the mapper is built, and
/// keeps such a pair, there too. Asked by the cold paths that a kept pair escapes at any interval
/// start (`empty_alignments::subject_start_exception`, PHI's `remap_subject_past_end`), of the
/// one pair whose HSP they flag. False without `-parse_deflines` (generated ids match nothing).
pub(crate) fn subject_remap_keeps<Q, S>(queries: &[Q], subjects: &[S], q: usize, s: usize) -> bool
where
    Q: crate::blastinput::fasta_reader::NamedRecord,
    S: crate::blastinput::fasta_reader::NamedRecord,
{
    match (
        record_alignment_id(queries, q),
        record_alignment_id(subjects, s),
    ) {
        (Some(query_id), Some(subject_id)) => {
            crate::seqid::relation::subject_remap_kept(query_id, subject_id)
        }
        _ => false,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637,1855-1860
/// The pairs of `queries` (the call's, by index) and `subjects` (`-subject`'s records, by index)
/// whose Seq-align `-subject_loc`'s remap keeps at the searched coordinates
/// (`seqid::relation::subject_remap_kept` of their Seq-align ids, `record_alignment_id`), asked
/// only of the subjects whose interval starts past their first letter (`placements`): the set
/// decides the pairs' shifts (`Placements::remap_offset`), which are 0 for the other subjects
/// whether the remap keeps a pair or not. The remap keeps such a pair there too: the cold paths
/// that depend on that ask [`subject_remap_keeps`] of the pair they flag (line WUX item
/// D-59-11). Screened as `subject_remap_stop` screens, then confirmed exactly. Empty without
/// `-parse_deflines` (generated ids match nothing). The screen's handle hashes are made for the
/// queries once, and for a subject only where a query's id lies in the subject's id tree (no other
/// pair passes the screen): a call without queries (the last call that only ends the reports) or
/// without a moved subject makes none.
pub(crate) fn subject_remap_kept_pairs<Q, S>(
    queries: &[Q],
    subjects: &[S],
    placements: &crate::blastinput::seq_range::Placements,
) -> crate::blastinput::seq_range::KeptSearched
where
    Q: crate::blastinput::fasta_reader::NamedRecord,
    S: crate::blastinput::fasta_reader::NamedRecord,
{
    use crate::seqid::{mask_handle::handle_tree, relation};
    let moved = || (0..subjects.len()).filter(|&s| placements.offset(s) > 0);
    if !placements.ranged() || queries.is_empty() || moved().next().is_none() {
        return crate::blastinput::seq_range::KeptSearched::default();
    }
    let query_ids: Vec<_> = (0..queries.len())
        .filter_map(|q| {
            let id = record_alignment_id(queries, q)?;
            Some((
                q as u32,
                id,
                handle_tree(id),
                relation::mapper_handle_hashes(id)?,
            ))
        })
        .collect();
    let mut pairs = Vec::new();
    for s in moved() {
        let Some(subject_id) = record_alignment_id(subjects, s) else {
            continue;
        };
        let subject_tree = handle_tree(subject_id);
        if !query_ids
            .iter()
            .any(|(_, _, tree, _)| *tree == subject_tree)
        {
            continue;
        }
        let Some(subject_hashes) = relation::mapper_handle_hashes(subject_id) else {
            continue;
        };
        for (q, query_id, tree, query_hashes) in &query_ids {
            if *tree == subject_tree
                && query_hashes.may_match(&subject_hashes)
                && relation::subject_remap_kept(query_id, subject_id)
            {
                pairs.push((*q, s as u32));
            }
        }
    }
    crate::blastinput::seq_range::KeptSearched::of(pairs)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:895-900
/// `CAlnVec::TranslateNAToAA(): NA size expected to be divisible by 3` (alnvec.cpp:898): thrown
/// when a translated alignment extends past the end of its nucleotide sequence and the clamped
/// slice length is not a multiple of 3 (TBLASTN `-in_pssm -window_size 0` NULLB-start alignment
/// with `rem in {1, 2}`).
pub(crate) fn translate_na_to_aa_exception() -> NcbiException {
    NcbiException::new(
        ThrowSite {
            file: "src/objtools/alnmgr/alnvec.cpp",
            line: 898,
            kind: "CAlnException::eTranslateFailure",
            function: Some("ncbi::objects::CAlnVec::TranslateNAToAA"),
        },
        "CAlnVec::TranslateNAToAA(): NA size expected to be divisible by 3",
    )
}

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:507-557
/// `CGen_code_table_imp::GetTransTable(): Unable to find genetic code number <code>`
/// (Genetic_code_table.cpp:555, `CException::eUnknown`): the translation of a row with a genetic
/// code that NCBI's table does not have (BLASTX's database code 0 on a nucleotide row of an
/// archive's other object, blast_formatter's tabular formats).
pub(crate) fn unknown_genetic_code_exception(code: i32) -> NcbiException {
    NcbiException::new(
        ThrowSite {
            file: "src/objects/seq/../seqfeat/Genetic_code_table.cpp",
            line: 555,
            kind: "CException::eUnknown",
            function: Some("ncbi::objects::CGen_code_table_imp::GetTransTable"),
        },
        format!("Unable to find genetic code number {code}"),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
/// `CAlnVec::x_GetSeqLeftSeg()` / `x_GetSeqRightSeg(): Invalid Dense-seg: Row <row> contains
/// gaps only.` (`alnmap.cpp:732,753`): thrown when every segment of `row` in a Dense-seg has a
/// negative start (row 0 for BLASTN `-db` left-of-query alignments; row 1 for TBLASTN `-in_pssm
/// -window_size 0` `-db` negative-frame alignments whose entire alignment lies in the trailing
/// NULLB segment with `s_from` in `{-3, -2, -1}`).
#[cold]
#[inline(never)]
pub(crate) fn aln_vec_row_gaps_only(row: usize, left: bool) -> NcbiException {
    let (line, method) = if left {
        (732, "x_GetSeqLeftSeg")
    } else {
        (753, "x_GetSeqRightSeg")
    };
    NcbiException::new(
        ThrowSite {
            file: "src/objtools/alnmgr/alnmap.cpp",
            line,
            kind: "CAlnException::eInvalidDenseg",
            function: None,
        },
        format!("CAlnVec::{method}(): Invalid Dense-seg: Row {row} contains gaps only."),
    )
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-191
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:226-230
/// What `CSeq_align::GetSeqRange` of the row finds on the Std-segs of a translated search's HSP from the
/// query offset `offset` to `end` (exclusive, in its frame's letters) whose edit script is `ops`
/// (empty for an ungapped HSP): the exception it throws (`RowRangeError`), `None` where it gives
/// the range. An `Ins` keeps the query's letters against a gap of the subject's row, a `Del` the
/// subject's against a gap of the query's (`collect_seq_align_data`). The one predicate of the
/// writers that read a row's range (BLASTX's and RPSTBLASTN's reports through
/// `algorithm::blastx::empty_rows::row_range`, the pairwise report's `PairwiseHit::row_range`).
pub(crate) fn std_seg_row_range(
    offset: i64,
    end: i64,
    ops: &[GapEditOp],
    row: AlignRow,
) -> Option<RowRangeError> {
    if ungapped_rows_empty(offset, end) {
        return Some(RowRangeError::Empty);
    }
    gapped_row_range(ops, row)
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-191
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:226-230
/// What `CSeq_align::GetSeqRange` of `row` finds on a reported (already `-subject`-mapped,
/// `mapped_script`) Std-seg from `offset` to `end` with edit script `ops`: an empty row
/// (`RowRangeError::Empty`) unless `empty_query_rewritten` holds for `AlignRow::Query`
/// (`-subject`'s Seq-loc mapper rewrote the empty query row into a non-empty nucleotide,
/// `mapper_rewrites_empty_rows`), and any leading gap left in the reported script
/// (`RowRangeError::SeqidsNotConsistent`, for `-db` and `-subject` alike). The one owner of
/// what the formatters read on a reported Std-seg row (`report::pairwise::seen_row_range`,
/// `blastx::empty_rows::{reported_row_range, reported_rows_range}`, `tblastn::blast_xml`,
/// `tblastn::tabular`).
#[inline]
pub(crate) fn reported_std_seg_row_range(
    offset: i64,
    end: i64,
    ops: &[GapEditOp],
    row: AlignRow,
    empty_query_rewritten: bool,
) -> Option<RowRangeError> {
    let error = std_seg_row_range(offset, end, ops, row)?;
    match (error, row) {
        (RowRangeError::Empty, AlignRow::Query) if empty_query_rewritten => None,
        _ => Some(error),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2907-2930
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:243-245
/// What a formatter that reads the query row's range of a reported Std-seg and then the
/// subject's finds (`reported_std_seg_row_range`), query first: the description table of
/// outfmt 0 to 4 (`s_ProcessAlignSet`) and BLAST XML (`s_SeqAlignToXMLHsp`).
#[inline]
pub(crate) fn reported_std_seg_rows_range(
    offset: i64,
    end: i64,
    ops: &[GapEditOp],
    empty_query_rewritten: bool,
) -> Option<RowRangeError> {
    reported_std_seg_row_range(offset, end, ops, AlignRow::Query, empty_query_rewritten).or_else(
        || reported_std_seg_row_range(offset, end, ops, AlignRow::Subject, empty_query_rewritten),
    )
}

/// Whether `op` places at least one sequence letter (not a gap) on `row`.
#[inline]
fn op_has_row_letter(op: &GapEditOp, row: AlignRow) -> bool {
    !matches!(
        (op, row),
        (GapEditOp::Del(_), AlignRow::Query) | (GapEditOp::Ins(_), AlignRow::Subject)
    )
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-191,226-230
/// `std_seg_row_range` of a gapped HSP whose edit script is `ops`: `RowRangeError::Empty` when
/// `ops` is non-empty and has no letter on `row` (for example, TBLASTN `-in_pssm -window_size 0`
/// `-db` negative frame `rem == 2` whose sole segment is `Ins(k)`), or
/// `RowRangeError::SeqidsNotConsistent` when the script starts with a gap on `row` before a letter.
#[inline]
pub(crate) fn gapped_row_range(ops: &[GapEditOp], row: AlignRow) -> Option<RowRangeError> {
    if !ops.is_empty() && !ops.iter().any(|op| op_has_row_letter(op, row)) {
        return Some(RowRangeError::Empty);
    }
    (row_end_gaps(ops, row).leading > 0).then_some(RowRangeError::SeqidsNotConsistent)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:969-995
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2576-2613
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-297
/// The end gaps of the row `row` of an HSP whose edit script is `ops`: the gap operations of the
/// row (a `Del` in the query's, an `Ins` in the subject's) before the script's first operation
/// with a letter of the row and after its last, the columns outside the row's aligned range
/// (`CAlnMap::GetSeqAlnRange`). NCBI's readers of an alignment see them so:
/// - the tables' `length`, `gaps` and `gapopen` (`GetAlignLengths`) and outfmt 0's `Gaps`
///   (`x_GetNumGaps`) count the columns inside the query row's range only (`RowEndGaps::columns`
///   and `RowEndGaps::opens` of `AlignRow::Query` come off the alignment's counts);
/// - the rows' strings (`GetWholeAlnSeqString`) show them as the end character, a space (outfmt 0,
///   the tables' `qseq`/`sseq`/`btop`, BLAST XML and the XML2 and JSON documents);
/// - a Std-seg row that starts with one has no Seq-id there (`gapped_row_range`).
///
/// Only a Smith-Waterman alignment of `-use_sw_tback` has them (`ALIGN_EX` from the
/// Smith-Waterman start may start with a gap); an X-drop alignment starts and ends with a
/// substitution. A script without a letter of the row has none.
/// Whether `ops` starts or ends with a gap operation on either row. An X-drop alignment starts
/// and ends with `Sub`, so this cheap two-element check skips `row_end_gaps` on the default path.
#[inline(always)]
pub(crate) fn has_any_end_gaps(ops: &[GapEditOp]) -> bool {
    matches!(ops.first(), Some(GapEditOp::Del(_) | GapEditOp::Ins(_)))
        || matches!(ops.last(), Some(GapEditOp::Del(_) | GapEditOp::Ins(_)))
}

/// The columns spanned by `ops` when `ops` is non-empty, capped to `row_len` for `RowEndGaps::span`.
/// For a remapped `-subject` PHI-BLAST HSP with trailing all-gap columns (`ops_len < row_len`),
/// passing `ops_len` rather than `row_len` keeps any trailing `Del` before the all-gap columns
/// outside the query span.
#[inline]
pub(crate) fn ops_span_len(ops: &[GapEditOp], row_len: usize) -> usize {
    if ops.is_empty() {
        return row_len;
    }
    ops.iter()
        .map(|op| op.num() as usize)
        .sum::<usize>()
        .min(row_len)
}

pub(crate) fn row_end_gaps(ops: &[GapEditOp], row: AlignRow) -> RowEndGaps {
    let has_letter = |op: &GapEditOp| op_has_row_letter(op, row);
    let (Some(first), Some(last)) = (
        ops.iter().position(has_letter),
        ops.iter().rposition(has_letter),
    ) else {
        return RowEndGaps::default();
    };
    let columns = |gaps: &[GapEditOp]| gaps.iter().map(|op| op.num() as usize).sum();
    RowEndGaps {
        leading: columns(&ops[..first]),
        trailing: columns(&ops[last + 1..]),
        opens: first + (ops.len() - 1 - last),
    }
}

/// The columns, gap letters and gap openings of an alignment (`length`, `gaps` and `gapopen` of
/// NCBI's tables).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AlignLengths {
    pub(crate) length: usize,
    pub(crate) gaps: usize,
    pub(crate) gap_opens: usize,
}

impl AlignLengths {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:960-968
    /// The counts of the whole alignment of an HSP whose edit script is `ops` as NCBI's tables
    /// count them (`GetAlignLengths` over the query row's aligned range): the query row's end
    /// gaps (`row_end_gaps`, a Smith-Waterman alignment of `-use_sw_tback`) come off the three.
    /// The one count of every table writer (`report::tabular::TabularHsp::within_query_range`, the
    /// default fields of BLASTP and TBLASTN), of outfmt 0's `Gaps` and of the library's
    /// `HspRecord` (`report::pairwise::PairwiseHit::query_range_lengths`); an X-drop alignment
    /// has no end gaps.
    #[inline]
    pub(crate) fn within_query_range(self, ops: &[GapEditOp]) -> Self {
        if !has_any_end_gaps(ops) {
            return self;
        }
        self.within_query_range_end_gaps(ops)
    }

    #[cold]
    #[inline(never)]
    fn within_query_range_end_gaps(self, ops: &[GapEditOp]) -> Self {
        let end_gaps = row_end_gaps(ops, AlignRow::Query);
        Self {
            length: self.length.saturating_sub(end_gaps.columns()),
            gaps: self.gaps.saturating_sub(end_gaps.columns()),
            gap_opens: self.gap_opens.saturating_sub(end_gaps.opens),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1209-1229
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
    /// [`Self::within_query_range`] also removing any trailing all-gap segment of a remapped
    /// `-subject` PHI-BLAST HSP (`raw_score < 0`, `length > sum(ops) + put_back`). `put_back`: the
    /// columns of the segments without letters in either row that the HSP's writer puts back
    /// (`protein_row_segments`; 0 for every search), which `length` and `gaps` hold.
    #[inline]
    pub(crate) fn within_query_range_for_score(
        self,
        ops: &[GapEditOp],
        raw_score: i32,
        put_back: usize,
    ) -> Self {
        if raw_score < 0 {
            return self.within_query_range_remapped(ops, put_back);
        }
        self.within_query_range(ops)
    }

    #[cold]
    #[inline(never)]
    fn within_query_range_remapped(self, ops: &[GapEditOp], put_back: usize) -> Self {
        let mut adjusted = self;
        if !ops.is_empty() {
            let ops_len: usize = ops.iter().map(|op| op.num() as usize).sum();
            let both_gaps = adjusted.length.saturating_sub(ops_len + put_back);
            if both_gaps > 0 {
                adjusted.length = adjusted.length.saturating_sub(both_gaps);
                adjusted.gaps = adjusted.gaps.saturating_sub(both_gaps);
                adjusted.gap_opens = adjusted.gap_opens.saturating_sub(1);
            }
        }
        adjusted.within_query_range(ops)
    }
}

/// The end gaps of a row of an alignment (`row_end_gaps`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RowEndGaps {
    /// The columns before the row's first letter.
    pub(crate) leading: usize,
    /// The columns after the row's last letter.
    pub(crate) trailing: usize,
    /// The gap operations among them (each one gap opening).
    pub(crate) opens: usize,
}

impl RowEndGaps {
    /// The columns of the end gaps.
    pub(crate) fn columns(self) -> usize {
        self.leading + self.trailing
    }

    /// The columns of the row of `len` columns between its end gaps (`lo..hi`).
    pub(crate) fn span(self, len: usize) -> (usize, usize) {
        let lo = self.leading.min(len);
        (lo, len.saturating_sub(self.trailing).max(lo))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
    /// These end gaps of `row` (`row_end_gaps` of `ops`) with the segments without letters in
    /// either row put back between the edit script's (`unlettered`, in their order, each with its
    /// index among all the segments: `Segments::insert_unlettered`) that lie before the row's
    /// first letter or after its last: `GetWholeAlnSeqString` fills every segment outside the
    /// row's first and last segments with letters with the end character. A row without letters
    /// keeps none.
    pub(crate) fn with_unlettered(
        mut self,
        ops: &[GapEditOp],
        unlettered: &[(u32, u32, u32)],
        row: AlignRow,
    ) -> Self {
        let has_letter = |op: &GapEditOp| op_has_row_letter(op, row);
        let (Some(first), Some(last)) = (
            ops.iter().position(has_letter),
            ops.iter().rposition(has_letter),
        ) else {
            return self;
        };
        for (earlier, &(_, at, len)) in unlettered.iter().enumerate() {
            // The segments of the edit script before it.
            let ops_before = (at as usize).saturating_sub(earlier);
            if ops_before <= first {
                self.leading += len as usize;
                self.opens += 1;
            } else if ops_before > last {
                self.trailing += len as usize;
                self.opens += 1;
            }
        }
        self
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:453-460
/// Whether `-subject`'s Seq-loc mapper (`remaps`, `RunRecord::remaps_subjects`) rewrites the
/// empty rows of a Seq-align whose Std-segs' rows are empty or not (`rows_empty`, one per Std-seg)
/// into the query nucleotide of `write_empty_rows` (`mapped_empty_query_nucleotide`): it learns
/// the sequence types from a Std-seg with rows of letters only (`x_Init`'s first pass, above;
/// an empty row's length 0 is skipped). A Seq-align of empty rows only gets no type and keeps its
/// rows where their stop does not wrap (`algorithm::blastx::empty_rows::SubjectLoc::of_list`;
/// where it does, BLASTX refused the report before). The one rule of the pairwise report
/// (`pairwise::mapper_rewrites`) and the Seq-aligns (`write_seq_align_diags`).
pub(crate) fn mapper_rewrites_empty_rows(
    remaps: bool,
    mut rows_empty: impl Iterator<Item = bool>,
) -> bool {
    remaps && rows_empty.any(|empty| !empty)
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1559
/// The query row of the Std-seg that `-subject`'s Seq-loc mapper makes of an HSP of length 0
/// (`ungapped_rows_empty`) at a subject offset above 0, whose raw query row starts at `from`
/// (`ungapped_interval`, in the searched letters): the one nucleotide `from` on a plus frame,
/// `from - 1` on a minus frame (the mapper takes the frames from the empty protein row and pads
/// the nucleotide row to codons, `x_GetDstStd`); the subject row stays empty. Probes: c0054 and
/// P1's p0017, p0077, p0095, p0106 (`X/SURVEY_X2g_formats.md` 1). The one owner of that row
/// (`write_empty_rows`, BLASTX's `qcovs`).
pub(crate) fn mapped_empty_query_nucleotide(from: i32, frame: i8) -> i32 {
    if frame > 0 {
        from
    } else {
        from - 1
    }
}

/// The `diags` Seq-align of one subject's HSPs in an ungapped translated search: no `dim`, no
/// `score`, one Std-seg per HSP with the HSP's scores (the coverage over the query length
/// of the construction, a translated query's in nucleotides), and the remaps of
/// `write_std_segs` (an ungapped Std-seg has no gap row, so the mapper keeps them all).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1323-1346,1379-1386
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1406-1447
/// (`write_use_this_seqid` is `s_AddUserObjectToSeqAlign`.)
fn write_seq_align_diags<E: Encoder>(
    enc: &mut E,
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsps: &[HspRecord<'_>],
    remaps: bool,
    after_each: &mut impl FnMut(&mut E),
) {
    enc.element();
    enc.begin_sequence("Seq-align");
    enc.member("type", 0);
    enc.enumerated("diags", 2);
    enc.end_member();
    enc.member("segs", 3);
    enc.variant("Seq-align_segs", "std", 2);
    enc.begin_list(false);
    let remaps = mapper_rewrites_empty_rows(remaps, hsps.iter().map(HspRecord::rows_empty));
    for hsp in hsps {
        let (q_from, q_to) = ungapped_interval(
            hsp.q_offset.into(),
            hsp.q_end.into(),
            hsp.q_frame,
            query.searched_length.into(),
        );
        let (s_from, s_to) = ungapped_interval(
            hsp.s_offset,
            hsp.s_end,
            hsp.s_frame,
            subject.searched_length,
        );
        begin_std_seg(enc, &query.id, &subject.id);
        if hsp.rows_empty() {
            write_empty_rows(
                enc,
                query,
                subject,
                hsp,
                remaps,
                (
                    q_from + SubjectPos::from(query.offset),
                    s_from + subject.offset,
                ),
            );
        } else {
            enc.element();
            write_seq_interval(
                enc,
                &query.id,
                q_from + SubjectPos::from(query.offset),
                q_to + SubjectPos::from(query.offset),
                Strand::of_frame(hsp.q_frame),
            );
            enc.element();
            write_seq_interval(
                enc,
                &subject.id,
                s_from + subject.offset,
                s_to + subject.offset,
                Strand::of_frame(hsp.s_frame),
            );
        }
        end_std_seg_locs(enc);
        enc.member("scores", 3);
        enc.begin_list(true);
        write_score_list(enc, hsp, query.searched_length);
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        // A subject's HSPs are one Seq-align: hand the final bytes over after each Std-seg.
        after_each(enc);
        if enc.error().is_some() {
            break;
        }
    }
    enc.end_list();
    enc.end_variant();
    enc.end_member();
    write_use_this_seqid(enc, subject.use_this_seqid);
    enc.end_sequence();
}

/// The `diags` Seq-align of one subject's HSPs in an ungapped search whose rows are not
/// translated (BLASTN `-ungapped`, BLASTP `-ungapped`): no `dim`, no `score`, one Dense-diag per
/// HSP with the HSP's scores (the coverage over the query length of the construction), and the
/// starts that `RemapToQueryLoc` and `s_RemapToSubjectLoc` leave (see below).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1273-1311
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1406-1431
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:51-59
/// A BLASTN HSP's subject row is on the plus strand (frame +1), so its start is the offset;
/// the query row of a minus-strand HSP starts at `query_length - end` (the searched length:
/// `query.searched_length`, with `-query_loc` the interval's). A BLASTP HSP has frame 0 on both
/// rows, so both strands are `unknown` and both starts are the offsets.
///
/// The starts after `RemapToQueryLoc` (`CDense_diag::OffsetRow`: the `-query_loc` start added to
/// the query row) and, where the subject source can return partial sequences,
/// `s_RemapToSubjectLoc` (the `-subject_loc` start added to the subject row, `remaps`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_diag.cpp:72-96
fn write_seq_align_dendiag<E: Encoder>(
    enc: &mut E,
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsps: &[HspRecord<'_>],
    after_each: &mut impl FnMut(&mut E),
) {
    enc.element();
    enc.begin_sequence("Seq-align");
    enc.member("type", 0);
    enc.enumerated("diags", 2);
    enc.end_member();
    enc.member("segs", 3);
    enc.variant("Seq-align_segs", "dendiag", 0);
    enc.begin_list(false);
    for hsp in hsps {
        let DendiagSegment {
            starts: [q_start, s_start],
            len,
            strands,
        } = dendiag_segment(query, subject, hsp);
        enc.element();
        enc.begin_sequence("Dense-diag");
        enc.member("dim", 0);
        enc.int(BLAST_ALIGNMENT_DIM);
        enc.end_member();
        enc.member("ids", 1);
        enc.begin_list(false);
        enc.element();
        query.id.write(enc);
        enc.element();
        subject.id.write(enc);
        enc.end_list();
        enc.end_member();
        enc.member("starts", 2);
        enc.begin_list(false);
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:51-59
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_diag.cpp:72-90
        // `Dense-diag.starts` stores unsigned `TSeqPos` (`u32`): a start below 0 after
        // `OffsetRow` wraps modulo 2^32. A start of 2^32 or more (a subject that long) is
        // written as it is (Owner 2026-11-30 Q-LS-OUT=A: every output gives the real value).
        for pos in [
            q_start + SubjectPos::from(query.offset),
            s_start + subject.offset,
        ] {
            enc.element();
            enc.big_int(if pos < 0 { i64::from(pos as u32) } else { pos });
        }
        enc.end_list();
        enc.end_member();
        enc.member("len", 3);
        enc.int(len);
        enc.end_member();
        enc.member("strands", 4);
        enc.begin_list(false);
        for strand in strands {
            enc.element();
            enc.begin_named("Na-strand");
            enc.enumerated(strand.name(), strand.value());
            enc.end_named();
        }
        enc.end_list();
        enc.end_member();
        enc.member("scores", 5);
        enc.begin_list(true);
        write_score_list(enc, hsp, query.searched_length);
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        // A subject's HSPs are one Seq-align: hand the final bytes over after each Dense-diag.
        after_each(enc);
        if enc.error().is_some() {
            break;
        }
    }
    enc.end_list();
    enc.end_variant();
    enc.end_member();
    write_use_this_seqid(enc, subject.use_this_seqid);
    enc.end_sequence();
}

/// The Dense-diag of an ungapped HSP of an untranslated search, without its ids and scores.
struct DendiagSegment {
    /// Query, subject: in the searched letters, minus the range starts that the caller adds
    /// (`QueryRecord::offset`, `SubjectRecord::offset`).
    starts: [SubjectPos; 2],
    len: i32,
    /// Query, subject.
    strands: [Strand; 2],
}

/// The Dense-diag of an ungapped HSP (`x_UngappedHSPToDenseDiag`): a row of a plus frame (or of
/// no frame) starts at its offset, a row of a minus frame at `searched_length - end`; the length
/// is the query row's; each row's strand is its frame's. The one source of the Dense-diags that
/// outfmt 8, 9, 11 and 12 write (`write_seq_align_dendiag`) and of the segments that SAM joins
/// (`ungapped_segments`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1289-1306
fn dendiag_segment(
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsp: &HspRecord<'_>,
) -> DendiagSegment {
    let q_start = SubjectPos::from(if hsp.q_frame >= 0 {
        hsp.q_offset
    } else {
        query.searched_length - hsp.q_end
    });
    let s_start = if hsp.s_frame >= 0 {
        hsp.s_offset
    } else {
        subject.searched_length - hsp.s_end
    };
    DendiagSegment {
        starts: [q_start, s_start],
        len: hsp.q_end - hsp.q_offset,
        strands: [Strand::of_frame(hsp.q_frame), Strand::of_frame(hsp.s_frame)],
    }
}

/// The Dense-seg that NCBI's SAM formatter makes of the Seq-align of an ungapped search's
/// subject (`CreateDensegFromDendiag`): one segment per HSP in the Seq-align's order, each the
/// HSP's Dense-diag (`dendiag_segment`), minus the range starts that the caller adds. The SAM
/// formatter reads them as it reads a gapped HSP's (`gapped_segments`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:67-82
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1149-1208
pub(crate) fn ungapped_segments(
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsps: &[HspRecord<'_>],
    segments: &mut Segments,
) {
    segments.clear();
    for hsp in hsps {
        let segment = dendiag_segment(query, subject, hsp);
        segments.push_starts(segment.starts);
        segments.lens.push(segment.len);
        segments.strands.extend(segment.strands);
    }
}

/// A subject's Std-segs whose rows change a strand from one Std-seg to the next, which
/// `CreateDensegFromStdseg` cannot make into a Dense-seg (`translated_segments`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct InconsistentStrands;

/// The Dense-seg that NCBI's SAM formatter makes of the Seq-align of a translated ungapped
/// search's subject (`CreateDensegFromStdseg`): one segment per Std-seg (the HSPs, in the Seq-align's
/// order), whose rows' starts and lengths are the Std-segs' nucleotide intervals
/// (`ungapped_interval`, as `write_seq_align_diags` writes them) minus the range starts that the
/// caller adds, and whose rows' strands are the first Std-seg's. Both rows of a segment have the
/// same length, so no width is determined. The conversion throws where a row's strand differs from
/// one Std-seg to the next (the HSPs of one subject lie on different strands of the same
/// sequence): `Err`, with `segments` left unfinished. The SAM formatter reads the segments as it
/// reads those of the other searches (`report::sam`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:740-900
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:815-830
pub(crate) fn translated_segments(
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsps: &[HspRecord<'_>],
    segments: &mut Segments,
) -> Result<(), InconsistentStrands> {
    segments.clear();
    let mut row_strands = [Strand::Unknown; 2];
    for (seg, hsp) in hsps.iter().enumerate() {
        let (q_from, q_to) = ungapped_interval(
            hsp.q_offset.into(),
            hsp.q_end.into(),
            hsp.q_frame,
            query.searched_length.into(),
        );
        let (s_from, _) = ungapped_interval(
            hsp.s_offset,
            hsp.s_end,
            hsp.s_frame,
            subject.searched_length,
        );
        for (row, frame) in [hsp.q_frame, hsp.s_frame].into_iter().enumerate() {
            let strand = Strand::of_frame(frame);
            if seg == 0 || row_strands[row] == Strand::Unknown {
                row_strands[row] = strand;
            } else if row_strands[row] != strand {
                return Err(InconsistentStrands);
            }
        }
        segments.push_starts([q_from, s_from]);
        segments.lens.push((q_to - q_from + 1) as i32);
    }
    for _ in hsps {
        segments.strands.extend(row_strands);
    }
    Ok(())
}

/// The two Seq-intervals of the Std-seg of an ungapped HSP of length 0 (BLASTX's one-hit word
/// finder with `-window_size 0`, `algorithm::blastx::empty_rows`), whose rows start at `from`
/// (query, subject) and end one before (`to = from - 1`, in NCBI's unsigned `TSeqPos`: a row
/// starting at 0 ends at 4294967295). With `-subject` (`remaps`, a Seq-align with rows of letters
/// too) NCBI's Seq-loc mapper rewrites the query row to one nucleotide with a fuzz
/// (`mapped_empty_query_nucleotide`); the mapper's form of a subject row starting at 0 is refused
/// before (`algorithm::blastx::empty_rows`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1559
/// Probes (`X/SURVEY_X2g_formats.md` 1): a plus frame gives the query row `(Q, Q)` with
/// `fuzz-to alt {Q-2}`, a minus frame `(Q-1, Q-1)` with `fuzz-from alt {Q}`
/// (`mapped_empty_query_nucleotide`); the subject row stays.
#[cold]
#[inline(never)]
fn write_empty_rows<E: Encoder>(
    enc: &mut E,
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsp: &HspRecord<'_>,
    remaps: bool,
    (q_from, s_from): (SubjectPos, SubjectPos),
) {
    let q_strand = Strand::of_frame(hsp.q_frame);
    let q_from = q_from as u32;
    enc.element();
    if remaps {
        let at = mapped_empty_query_nucleotide(q_from as i32, hsp.q_frame) as u32;
        let fuzz = if hsp.q_frame > 0 {
            (None, Some(q_from.wrapping_sub(2)))
        } else {
            (Some(q_from), None)
        };
        write_seq_interval_pos(enc, &query.id, (at, at), q_strand, fuzz);
    } else {
        write_seq_interval_pos(
            enc,
            &query.id,
            (q_from, q_from.wrapping_sub(1)),
            q_strand,
            (None, None),
        );
    }
    let s_from = s_from as u32;
    enc.element();
    write_seq_interval_pos(
        enc,
        &subject.id,
        (s_from, s_from.wrapping_sub(1)),
        Strand::of_frame(hsp.s_frame),
        (None, None),
    );
}

/// A Seq-interval whose `from` and `to` are NCBI's unsigned `TSeqPos`, with the `alt` fuzzes
/// `fuzz` (`fuzz-from`, `fuzz-to`) of the Seq-loc mapper (`write_empty_rows`).
///
/// NCBI reference (598d8ae6): c++/src/objects/general/general.asn:106-120
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:93-99
fn write_seq_interval_pos<E: Encoder>(
    enc: &mut E,
    id: &SeqId<'_>,
    (from, to): (u32, u32),
    strand: Strand,
    fuzz: (Option<u32>, Option<u32>),
) {
    enc.variant("Seq-loc", "int", 3);
    enc.begin_sequence("Seq-interval");
    enc.member("from", 0);
    enc.big_int(i64::from(from));
    enc.end_member();
    enc.member("to", 1);
    enc.big_int(i64::from(to));
    enc.end_member();
    enc.member("strand", 2);
    enc.begin_named("Na-strand");
    enc.enumerated(strand.name(), strand.value());
    enc.end_named();
    enc.end_member();
    enc.member("id", 3);
    id.write(enc);
    enc.end_member();
    for (name, tag, alt) in [("fuzz-from", 4, fuzz.0), ("fuzz-to", 5, fuzz.1)] {
        let Some(alt) = alt else { continue };
        enc.member(name, tag);
        enc.variant("Int-fuzz", "alt", 4);
        enc.begin_list(true);
        enc.element();
        enc.big_int(i64::from(alt));
        enc.end_list();
        enc.end_variant();
        enc.end_member();
    }
    enc.end_sequence();
    enc.end_variant();
}

/// The `ext` of a Seq-align under a positive list (`seqids`, `SubjectRecord::use_this_seqid`):
/// nothing when `seqids` is empty.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1233-1245
/// (`num` is the number of the strings, `CUser_field::SetValue`; `data`: `strs` 6,
/// general.asn:136-147.)
fn write_use_this_seqid<E: Encoder>(enc: &mut E, seqids: &[Vec<u8>]) {
    if seqids.is_empty() {
        return;
    }
    enc.member("ext", 6);
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("User-object");
    enc.member("type", 1);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(b"use_this_seqid");
    enc.end_variant();
    enc.end_member();
    enc.member("data", 2);
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("User-field");
    enc.member("label", 0);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(b"SEQIDS");
    enc.end_variant();
    enc.end_member();
    enc.member("num", 1);
    enc.int(seqids.len() as i32);
    enc.end_member();
    enc.member("data", 2);
    enc.variant_string_list("User-field_data", "strs", 6, seqids);
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
}

/// The Seq-align of one HSP of a gapped search, or nothing for an HSP of score 0.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:627-656
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:659-690
/// (No LOSAT edit script has `eGapAlignDecline`, so the `disc` branch does not occur.)
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:22-40
fn write_seq_align_gapped<E: Encoder>(
    enc: &mut E,
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subject: &SubjectRecord<'_>,
    hsp: &HspRecord<'_>,
    segments: &mut Segments,
) {
    let translate1 = query_is_translated(run.program);
    let translate2 = subject_is_translated(run.program);
    collect_seq_align_data(
        hsp,
        query.searched_length.into(),
        subject.searched_length,
        translate1,
        translate2,
        segments,
    );
    let translated = translate1 || translate2;
    // The mapper of `s_RemapToSubjectLoc` rebuilds a Dense-seg's strands (`remap_strands`);
    // it keeps a Std-seg's (`write_std_segs`).
    if run.remaps_subjects() && !translated {
        remap_strands(segments);
    }
    enc.element();
    enc.begin_sequence("Seq-align");
    enc.member("type", 0);
    enc.enumerated("partial", 3);
    enc.end_member();
    enc.member("dim", 1);
    enc.int(BLAST_ALIGNMENT_DIM);
    enc.end_member();
    let nullb = hsp.std_seg_nullb;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1252-1260
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:3083-3094
    if !nullb.is_some_and(|n| n.omit_scores) {
        enc.member("score", 2);
        enc.begin_list(true);
        // psiblast's Seq-aligns leave out a `num_ident` of 0 (`seq_align_num_ident`).
        let hsp = HspRecord {
            num_ident: seq_align_num_ident(i64::from(hsp.num_ident), run.program_type)
                .unwrap_or(-1),
            ..*hsp
        };
        write_score_list(enc, &hsp, coverage_query_length(run, query.searched_length));
        enc.end_list();
        enc.end_member();
    }
    enc.member("segs", 3);
    if translated {
        enc.variant("Seq-align_segs", "std", 2);
        write_std_segs(
            enc,
            &query.id,
            &subject.id,
            segments,
            [translate1, translate2],
            [query.offset.into(), subject.offset],
            nullb.and_then(|n| n.last_seg_fuzz),
        );
    } else {
        enc.variant("Seq-align_segs", "denseg", 1);
        write_dense_seg(
            enc,
            &query.id,
            &subject.id,
            segments,
            [query.offset.into(), subject.offset],
        );
    }
    enc.end_variant();
    enc.end_member();
    write_use_this_seqid(enc, subject.use_this_seqid);
    enc.end_sequence();
}

/// Whether neither row of the program's searches is translated (BLASTN, BLASTP): the programs
/// whose ungapped Seq-aligns are Dense-diags (`Blast_QueryIsTranslated`, `Blast_SubjectIsTranslated`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1417-1431
/// (Every other program, `else // Translated search`, makes Std-segs. RPS-BLAST, which LOSAT's
/// reports of this writer do not include, makes Dense-diags too.)
pub(crate) fn untranslated(program: Program) -> bool {
    !query_is_translated(program) && !subject_is_translated(program)
}

/// Whether the HSPs of a query make a Seq-align (`results.HasAlignments()`): in a gapped
/// search an HSP of score 0 makes none (`s_BlastHSP2SeqAlign`); an ungapped search makes one
/// Seq-align of every subject's HSPs.
fn has_alignments(run: &RunRecord<'_>, hsps: &[HspRecord<'_>]) -> bool {
    if run.gapped {
        hsps.iter()
            .any(|hsp| crate::core::blast_hits::has_seqalign(hsp.score))
    } else {
        !hsps.is_empty()
    }
}

/// A query's Seq-aligns as runs of its HSPs (`hsps` grouped by subject in the Seq-align order):
/// in a gapped search each HSP of score other than 0 alone (`s_BlastHSP2SeqAlign` makes no
/// Seq-align of an HSP of score 0), in an ungapped search a subject's HSPs together (one `diags`
/// Seq-align per HSP list). The one grouping of the Seq-aligns that outfmt 8, 9, 11 and 12 write
/// (`write_seq_aligns`) and that SAM formats (`report::sam`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:672-674
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1397-1446
pub(crate) fn seq_align_hsps<'h, 'a>(
    run: &RunRecord<'_>,
    hsps: &'h [HspRecord<'a>],
) -> impl Iterator<Item = &'h [HspRecord<'a>]> {
    let gapped = run.gapped;
    hsps.chunk_by(move |a, b| !gapped && a.subject == b.subject)
        .filter(move |align| !gapped || crate::core::blast_hits::has_seqalign(align[0].score))
}

/// The Seq-aligns of one query's HSPs, as the elements of the list that the caller opened
/// (`Seq-annot` `data align` of outfmt 8, `alignments` of the archive of outfmt 11).
/// `after_each` is called after each Seq-align, and after each Std-seg of an ungapped search's
/// Seq-align (it holds all of a subject's HSPs); the archive hands the encoder's final bytes to
/// its sink there. Where the encoder has an error there (the document is not written past it:
/// NCBI's JSON stream throws at a NaN or an infinity), the Seq-aligns stop, so that the bytes
/// after the error are at most one Seq-align's, or one segment's.
pub(crate) fn write_seq_aligns<E: Encoder>(
    enc: &mut E,
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
    segments: &mut Segments,
    mut after_each: impl FnMut(&mut E),
) {
    if run.gapped {
        for align in seq_align_hsps(run, hsps) {
            let hsp = &align[0];
            let subject = &subjects[hsp.subject as usize];
            write_seq_align_gapped(enc, run, query, subject, hsp, segments);
            after_each(enc);
            if enc.error().is_some() {
                break;
            }
        }
    } else if untranslated(run.program) {
        for list in seq_align_hsps(run, hsps) {
            write_seq_align_dendiag(
                enc,
                query,
                &subjects[list[0].subject as usize],
                list,
                &mut after_each,
            );
            after_each(enc);
            if enc.error().is_some() {
                break;
            }
        }
    } else {
        for list in seq_align_hsps(run, hsps) {
            write_seq_align_diags(
                enc,
                query,
                &subjects[list[0].subject as usize],
                list,
                run.remaps_subjects(),
                &mut after_each,
            );
            after_each(enc);
            if enc.error().is_some() {
                break;
            }
        }
    }
}

/// The Seq-annot of one query's Seq-aligns: the `desc` user objects and `data align` with,
/// subject by subject in the order of `hsps`, one Seq-align per HSP of score other than 0
/// (a gapped search) or one `diags` Seq-align per subject (an ungapped search).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1606-1626
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:460-476
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:381-386
///
/// `hand_on` is called where the encoder's bytes so far may be handed on
/// (`SeqAnnotDocument::write_aligns`).
pub(crate) fn write_seq_annot<E: Encoder, D: SeqAnnotDocument, H: FnMut(&mut E)>(
    enc: &mut E,
    document: &D,
    hand_on: &mut H,
) {
    enc.begin_document("Seq-annot");
    enc.begin_sequence("Seq-annot");
    write_desc(enc, &document.desc());
    enc.member("data", 4);
    enc.variant("Seq-annot_data", "align", 1);
    enc.begin_list(true);
    document.write_aligns(enc, hand_on);
    enc.end_list();
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_document();
}

/// An error of `write_query`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqAlignError {
    /// NCBI's object stream raised an error (the document is not written).
    Serial(SerialError),
}

impl std::fmt::Display for SeqAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SeqAlignError::Serial(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for SeqAlignError {}

/// Appends to `buf` the document of one query (`format`): the Seq-annot of its Seq-aligns,
/// from `hsps` (in NCBI's Seq-align order: subject by subject in hit-list order, each
/// subject's HSPs sorted by e-value) and the `subjects` they index. Returns false and
/// appends nothing when the query has no Seq-align (`results.HasAlignments()` is false:
/// NCBI writes nothing for it). On an error, `buf` is left as it was. The tests' document of a
/// query (the programs write it with `write_query_to`).
#[cfg(test)]
pub fn write_query(
    format: SerialFormat,
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
    buf: &mut Vec<u8>,
) -> Result<bool, SeqAlignError> {
    if !has_alignments(run, hsps) {
        return Ok(false);
    }
    let document = QueryDocument {
        run,
        query,
        subjects,
        hsps,
    };
    write_document(format, &document, buf).map_err(SeqAlignError::Serial)?;
    Ok(true)
}

/// Appends to `buf` the Seq-annot of `document` in `format` (the one wrapper: `write_seq_annot`).
/// On an error of NCBI's object stream, `buf` is left as it was (also where the JSON stream threw
/// at a NaN or an infinity: `SerialError::JsonDouble`; `write_document_thrown` keeps its bytes).
/// The tests' plain encoding (`write_query`); the programs write through `Traced`
/// (`write_query_to`).
#[cfg(test)]
pub(crate) fn write_document<D: SeqAnnotDocument>(
    format: SerialFormat,
    document: &D,
    buf: &mut Vec<u8>,
) -> Result<(), SerialError> {
    let start = buf.len();
    match write_document_thrown(format, document, buf)? {
        None => Ok(()),
        Some(thrown) => {
            buf.truncate(start);
            Err(SerialError::JsonDouble(thrown.error))
        }
    }
}

/// `write_document`, but where NCBI's JSON stream threw at a NaN or an infinity (`JsonThrow`,
/// outfmt 12) `buf` keeps the bytes that the stream wrote before the value, and the throw is
/// returned. On another error of NCBI's object stream, `buf` is left as it was. The tests' plain
/// encoding of the throw (`json_throw` hands its bytes on).
#[cfg(test)]
pub(crate) fn write_document_thrown<D: SeqAnnotDocument>(
    format: SerialFormat,
    document: &D,
    buf: &mut Vec<u8>,
) -> Result<Option<Box<JsonThrow>>, SerialError> {
    let start = buf.len();
    let (error, thrown) = match format {
        SerialFormat::AsnText => {
            let mut enc = AsnTextEncoder::new(buf);
            write_seq_annot(&mut enc, document, &mut |_| {});
            (enc.error(), None)
        }
        SerialFormat::AsnBinary => {
            let mut enc = AsnBinaryEncoder::new(buf);
            write_seq_annot(&mut enc, document, &mut |_| {});
            (enc.error(), None)
        }
        SerialFormat::Json => {
            let mut enc = JsonEncoder::new(buf);
            write_seq_annot(&mut enc, document, &mut |_| {});
            (enc.error(), enc.take_thrown())
        }
    };
    match (error, thrown) {
        (Some(SerialError::JsonDouble(_)), Some(thrown)) => {
            buf.truncate(start + thrown.at);
            Ok(Some(thrown))
        }
        (Some(error), _) => {
            buf.truncate(start);
            Err(error)
        }
        (None, _) => Ok(None),
    }
}

/// Writes the document of one query to `writer` through `buf`, which is cleared first: what
/// `write_query` makes, or nothing when the query has no Seq-align. The document is written
/// through `Traced`: a string byte that NCBI's ASN.1 text or binary stream writes as `#` with an
/// error message (the default `eFNP_ReplaceAndWarn`: a database title, a `-parse_deflines` local
/// id with DEL, ...) is written so, with NCBI's posts of those bytes (the prefix of the running
/// application `app`) on `diagnostics`. Where NCBI's JSON stream throws at a NaN or an infinity
/// (outfmt 12: a PSSM whose Lambda is infinite gives infinite bit scores), the bytes before the
/// value reach the report (`hand_on_thrown`), then the stream's post and `Close` (`post_thrown`:
/// NCBI's bytes come first on a shared pipe), and the exception ends the run (`CATCH_ALL`, exit
/// status 255; `JsonThrow::exception`).
///
/// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:268-279
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:695-698
///
/// Each document is one object of NCBI's object stream on the report's stream
/// (`ostream::Site::Serial`): its bytes, then `~CObjectOStream`'s flush. It is inserted as NCBI's
/// pieces (`write_query_object`); where a device write fails, NCBI's pieces of it
/// (`document_pass`) decide NCBI's end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_query_to(
    format: SerialFormat,
    run: &RunRecord<'_>,
    app: &str,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
    buf: &mut Vec<u8>,
    writer: &mut dyn ReportWrite,
    diagnostics: &mut dyn Write,
) -> anyhow::Result<()> {
    if !has_alignments(run, hsps) {
        return Ok(());
    }
    let document = QueryDocument {
        run,
        query,
        subjects,
        hsps,
    };
    buf.clear();
    let post = |replaced: &ReplacedChar| {
        diagnostics.write_all(&replaced.post(Some(app)))?;
        diagnostics.flush()
    };
    let (written, thrown) = match format {
        SerialFormat::AsnText => write_query_object(
            Traced::new(AsnTextEncoder::new(buf), 0).posting(post),
            &document,
            writer,
        ),
        SerialFormat::AsnBinary => write_query_object(
            Traced::new(AsnBinaryEncoder::new(buf), 0).posting(post),
            &document,
            writer,
        ),
        SerialFormat::Json => write_query_object(
            Traced::new(JsonEncoder::new(buf), 0).posting(post),
            &document,
            writer,
        ),
    }?;
    match written {
        Err(error) if crate::report::ostream::is_undecided_report_write_failure(&error) => {
            writer.resolve_object(&mut |sink: &mut dyn PassSink| {
                document_pass(format, &document, sink)
            })?;
        }
        written => written?,
    }
    if let Some(thrown) = thrown {
        post_thrown(
            &thrown,
            crate::ncbi_exception::program_prefix(app),
            writer,
            diagnostics,
        )?;
        return Err(crate::report::blast_xml::writer::run_ending_exception(
            &thrown.exception(),
        ));
    }
    writer.site(Site::Report)?;
    Ok(())
}

/// Finalized pieces of a query's Seq-annot handed to `writer` during `write_seq_aligns` once the
/// encoder holds `FLUSH_BYTES`, keeping single-query output memory bounded like NCBI's streaming
/// `COStreamBuffer`.
struct QuerySpill<'w> {
    writer: &'w mut dyn ReportWrite,
    error: Option<std::io::Error>,
}

impl<'w> QuerySpill<'w> {
    /// After a failed hand-on the final bytes are dropped (`Encoder::drop_final`): NCBI's stream
    /// writes nothing more, and the rest of the document holds no more memory than before.
    fn flush<E: Encoder>(&mut self, enc: &mut E) {
        if enc.error().is_some() {
            return;
        }
        if self.error.is_some() {
            enc.drop_final();
        } else if let Err(error) = enc.flush_to(&mut *self.writer, false) {
            self.error = Some(error);
        }
    }
}

/// One query's document written through `enc` (`Traced` with its post function): nothing on an
/// error of the encoder (the error); else the object's site, then each write of NCBI's object
/// stream's buffer (its pieces) handed to `writer` by itself, one insertion into the report's
/// stream, with the posts where NCBI posts them, and `~CObjectOStream`'s flush (the write's
/// result). Finalized pieces are spilled every `FLUSH_BYTES` during `write_seq_aligns` so a large
/// single-query Seq-annot uses bounded memory. NCBI writes each query's Seq-annot with an object
/// stream of its own, so the positions of its posts (`line N`, `byte N`) and its buffer start
/// again with each query's document; the JSON stream escapes such a byte (objostrjson.cpp:731-760)
/// and posts nothing. Where the JSON stream threw at a NaN or an infinity (`json_throw`), the
/// bytes before the value are written as NCBI writes them (`hand_on_thrown`), and the throw is
/// returned with the write's result.
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-444
/// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:843-861
/// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
fn write_query_object<E, P>(
    mut enc: Traced<E, P>,
    document: &QueryDocument<'_, '_>,
    writer: &mut dyn ReportWrite,
) -> anyhow::Result<(std::io::Result<()>, Option<Box<JsonThrow>>)>
where
    E: Encoder,
    P: FnMut(&ReplacedChar) -> std::io::Result<()>,
{
    writer.site(Site::Serial)?;
    let mut spill = QuerySpill {
        writer: &mut *writer,
        error: None,
    };
    write_seq_annot(&mut enc, document, &mut |enc: &mut Traced<E, P>| {
        if enc.buffered() >= FLUSH_BYTES {
            spill.flush(enc);
        }
    });
    if let Some(error) = spill.error {
        return Ok((Err(error), None));
    }
    let thrown = match enc.error() {
        None => None,
        Some(error @ SerialError::JsonDouble(_)) => match json_throw(document) {
            Some(thrown) => Some(thrown),
            None => return Err(SeqAlignError::Serial(error).into()),
        },
        Some(error) => return Err(SeqAlignError::Serial(error).into()),
    };
    let written = match &thrown {
        None => enc
            .flush_to(&mut *writer, true)
            .and_then(|()| writer.ncbi_flush()),
        Some(thrown) => hand_on_thrown(&mut enc, thrown.at, document, writer),
    };
    Ok((written, thrown))
}

/// The writes of NCBI's object stream of `document` where its JSON stream threw at a NaN or an
/// infinity (at `at`, `JsonThrow::at`), from `enc`, which encoded it, into `writer`, in the
/// object's region (`Site::Serial`) declared: each write of its buffer before the value by itself
/// (a failed one is the object's, decided by NCBI's pieces of it before the throw,
/// `document_pass`, and the value is not reached); then `ThrowError1`'s `DefaultFlush` in its
/// region (`Site::SerialThrow`): the bytes that the buffer holds (`FailedWindow::tail`), one
/// insertion, and the stream's flush, whose failure NCBI swallows (`ReportWrite::resolve_object`
/// keeps what `Close` writes again). The stream's post and `Close` follow (`post_thrown`). The
/// search programs' documents (`write_query_object`) and blast_formatter's
/// (`blast_formatter::archive`).
///
/// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-530
pub(crate) fn hand_on_thrown<E, F, D>(
    enc: &mut Traced<E, F>,
    at: usize,
    document: &D,
    writer: &mut dyn ReportWrite,
) -> std::io::Result<()>
where
    E: Encoder,
    F: FnMut(&ReplacedChar) -> std::io::Result<()>,
    D: SeqAnnotDocument,
{
    let resolve = |writer: &mut dyn ReportWrite,
                   res: std::io::Result<()>,
                   tail_only: bool|
     -> std::io::Result<()> {
        let Err(error) = res else {
            return Ok(());
        };
        if !crate::report::ostream::is_undecided_report_write_failure(&error) {
            return Err(error);
        }
        if tail_only {
            let mut tail = FailedWindow::tail(at as u64);
            document_pass(SerialFormat::Json, document, &mut tail)?;
            let rest = tail.into_bytes().unwrap_or_default();
            writer.resolve_object(&mut HeldPieces {
                pieces: &[BufferPiece::new(rest.len(), 0)],
                object: &rest,
            })
        } else {
            writer.resolve_object(&mut |sink: &mut dyn PassSink| {
                document_pass(SerialFormat::Json, document, sink)
            })
        }
    };
    let before = enc.hand_before_throw(&mut *writer, at);
    resolve(writer, before, false)?;
    writer.site(Site::SerialThrow)?;
    let flushed = enc
        .flush_before_throw(&mut *writer, at)
        .and_then(|()| writer.ncbi_flush());
    resolve(writer, flushed, true)
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354
/// After `hand_on_thrown`: the stream's post of the throw `thrown` (`JsonThrow::post`, 802.5,
/// with the application's prefix `prefix`) on `diagnostics`, whose tie to a failed standard
/// output throws (`std::terminate`), then `~CObjectOStream`'s `Close` (`ReportWrite::ncbi_flush`:
/// it writes again what the failed `DefaultFlush` left and posts 802.4 where that fails too). The
/// caller ends the run with the throw's exception.
pub(crate) fn post_thrown(
    thrown: &JsonThrow,
    prefix: Option<&str>,
    writer: &mut dyn ReportWrite,
    diagnostics: &mut dyn Write,
) -> std::io::Result<()> {
    diagnostics.write_all(&thrown.post(prefix))?;
    writer.ncbi_flush()
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-530
/// Where NCBI's JSON stream throws at a NaN or an infinity in `document` (`JsonThrow`; outfmt 12),
/// from a second encoding of it: the throw's position, line and stack read every byte before the
/// value, which a document handed on while it is written no longer holds (`blast_formatter::
/// archive`'s `Spill`), so that encoding scans its bytes as it hands them on
/// (`JsonEncoder::scanning`), where the document's own encoding does (`FLUSH_BYTES`), and keeps
/// as little of them. Before it throws, `ThrowError1` writes what the stream's buffer holds
/// (`DefaultFlush`), so NCBI's bytes of the document are those before the value.
#[cold]
#[inline(never)]
pub(crate) fn json_throw<D: SeqAnnotDocument>(document: &D) -> Option<Box<JsonThrow>> {
    json_throw_through(document, &mut std::io::sink())
}

/// `json_throw`, the bytes that its encoding hands on written to `passed` (nowhere outside the
/// tests, which count them).
pub(crate) fn json_throw_through<D: SeqAnnotDocument>(
    document: &D,
    passed: &mut dyn Write,
) -> Option<Box<JsonThrow>> {
    let mut bytes = Vec::new();
    let mut enc = JsonEncoder::scanning(&mut bytes);
    write_seq_annot(&mut enc, document, &mut |enc: &mut JsonEncoder<'_>| {
        if enc.buffered() >= FLUSH_BYTES {
            // A write that fails leaves its bytes in the encoder, whose throw reads them there.
            enc.flush_to(&mut *passed, false).ok();
        }
    });
    enc.take_thrown()
}

/// `json_throw` of one query's document, and the throw of its plain encoding
/// (`write_document_thrown`), the bytes that `json_throw` hands on written to `passed` (for the
/// tests).
#[cfg(test)]
pub(super) fn query_json_throws(
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
    passed: &mut dyn Write,
) -> (Option<Box<JsonThrow>>, Option<Box<JsonThrow>>) {
    let document = QueryDocument {
        run,
        query,
        subjects,
        hsps,
    };
    let plain = write_document_thrown(SerialFormat::Json, &document, &mut Vec::new())
        .ok()
        .flatten();
    (json_throw_through(&document, passed), plain)
}

/// What one Seq-annot document holds (`CreateSeqAnnotFromSeqAlignSet`'s arguments): its `desc`
/// and its Seq-aligns. The one wrapper (`write_seq_annot`) writes the search programs' records
/// (`QueryDocument`) and blast_formatter's Seq-aligns as the archive holds them
/// (`blast_formatter::archive`).
pub(crate) trait SeqAnnotDocument {
    /// The Seq-annot's `desc`.
    fn desc(&self) -> AnnotDesc<'_>;
    /// The Seq-aligns, as the elements of the list `data align` that the wrapper opened;
    /// `hand_on` called after each Seq-align, inside one where it is long, where the encoder's
    /// bytes so far may be handed on (the caller hands them on once the encoder holds
    /// `FLUSH_BYTES`).
    fn write_aligns<E: Encoder, H: FnMut(&mut E)>(&self, enc: &mut E, hand_on: &mut H);
}

/// NCBI's pieces of one query's document and its bytes (`document_pass`, held; for the tests).
#[cfg(test)]
pub(super) fn query_pieces(
    format: SerialFormat,
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
) -> (Vec<BufferPiece>, Vec<u8>) {
    let held = query_pass(format, run, query, subjects, hsps).0;
    (held.pieces, held.bytes)
}

/// A pass over one query's document (`document_pass`, held), and NCBI's pieces of it and its
/// bytes from one encoding that holds them all (`held_document_pieces`; for the tests).
#[cfg(test)]
pub(super) fn query_pass(
    format: SerialFormat,
    run: &RunRecord<'_>,
    query: &QueryRecord<'_>,
    subjects: &[SubjectRecord<'_>],
    hsps: &[HspRecord<'_>],
) -> (super::out_buffer::HeldPass, (Vec<BufferPiece>, Vec<u8>)) {
    let mut held = super::out_buffer::HeldPass::default();
    let document = QueryDocument {
        run,
        query,
        subjects,
        hsps,
    };
    document_pass(format, &document, &mut held).expect("a pass held in memory is written");
    (held, held_document_pieces(format, &document))
}

/// NCBI's pieces of `document` and its bytes from one encoding that holds them all, cut where
/// NCBI's JSON stream throws (`json_throw`): what a pass over the document (`document_pass`)
/// must give (for the tests).
#[cfg(test)]
pub(crate) fn held_document_pieces<D: SeqAnnotDocument>(
    format: SerialFormat,
    document: &D,
) -> (Vec<BufferPiece>, Vec<u8>) {
    fn pieces<E: Encoder, D: SeqAnnotDocument>(
        mut enc: Traced<E>,
        document: &D,
    ) -> (Vec<BufferPiece>, Option<SerialError>) {
        write_seq_annot(&mut enc, document, &mut |_| {});
        (enc.pieces().to_vec(), enc.error())
    }
    let mut bytes = Vec::new();
    let (mut pieces, error) = match format {
        SerialFormat::AsnText => pieces(Traced::new(AsnTextEncoder::new(&mut bytes), 0), document),
        SerialFormat::AsnBinary => {
            pieces(Traced::new(AsnBinaryEncoder::new(&mut bytes), 0), document)
        }
        SerialFormat::Json => pieces(Traced::new(JsonEncoder::new(&mut bytes), 0), document),
    };
    if let Some(SerialError::JsonDouble(_)) = error {
        if let Some(thrown) = json_throw(document) {
            let mut end = 0;
            pieces.retain(|piece| {
                end += piece.size;
                end <= thrown.at
            });
            bytes.truncate(thrown.at);
        }
    }
    (pieces, bytes)
}

/// NCBI's insertions of `document` into the report's stream (`Traced::pieces`), given to `sink`
/// (`PassSink`): the writes of its object stream's buffer, from a second encoding of it, each
/// before its bytes (NCBI's bytes of the document, a byte that NCBI's stream replaces written as
/// its `#`); no writes for a stream without a model of its buffer. The encoding hands them on
/// where the document's own encoding does (`FLUSH_BYTES`, `Traced::pass_to`), so it holds as
/// little as that one. Where NCBI's JSON stream throws at a NaN or an infinity (`json_throw`),
/// the object ends before the value (`PassSink::cut`). The search programs' documents and
/// blast_formatter's (`blast_formatter::archive`).
#[cold]
#[inline(never)]
pub(crate) fn document_pass<D: SeqAnnotDocument>(
    format: SerialFormat,
    document: &D,
    sink: &mut dyn PassSink,
) -> std::io::Result<()> {
    fn pass<E: Encoder, D: SeqAnnotDocument>(
        enc: Traced<E>,
        document: &D,
        sink: &mut dyn PassSink,
    ) -> std::io::Result<Option<SerialError>> {
        let mut enc = enc.passing();
        let mut failed = None;
        write_seq_annot(&mut enc, document, &mut |enc: &mut Traced<E>| {
            if failed.is_none() && enc.error().is_none() && enc.buffered() >= FLUSH_BYTES {
                failed = enc.pass_to(&mut *sink, false).err();
            }
        });
        if let Some(error) = failed {
            return Err(error);
        }
        enc.pass_to(&mut *sink, true)?;
        Ok(enc.error())
    }
    let mut bytes = Vec::new();
    let error = match format {
        SerialFormat::AsnText => pass(
            Traced::new(AsnTextEncoder::new(&mut bytes), 0),
            document,
            &mut *sink,
        ),
        SerialFormat::AsnBinary => pass(
            Traced::new(AsnBinaryEncoder::new(&mut bytes), 0),
            document,
            &mut *sink,
        ),
        SerialFormat::Json => pass(
            Traced::new(JsonEncoder::new(&mut bytes), 0),
            document,
            &mut *sink,
        ),
    }?;
    if let Some(SerialError::JsonDouble(_)) = error {
        if let Some(thrown) = json_throw(document) {
            sink.cut(thrown.at as u64);
        }
    }
    Ok(())
}

/// The records of one query's Seq-annot.
struct QueryDocument<'r, 'a> {
    run: &'r RunRecord<'a>,
    query: &'r QueryRecord<'a>,
    subjects: &'r [SubjectRecord<'a>],
    hsps: &'r [HspRecord<'a>],
}

impl SeqAnnotDocument for QueryDocument<'_, '_> {
    fn desc(&self) -> AnnotDesc<'_> {
        AnnotDesc::of_run(self.run)
    }

    /// `write_seq_aligns`: subject by subject in the order of `hsps`, one Seq-align per HSP of
    /// score other than 0 (a gapped search) or one `diags` Seq-align per subject (an ungapped
    /// search).
    fn write_aligns<E: Encoder, H: FnMut(&mut E)>(&self, enc: &mut E, hand_on: &mut H) {
        let mut segments = Segments::default();
        write_seq_aligns(
            enc,
            self.run,
            self.query,
            self.subjects,
            self.hsps,
            &mut segments,
            hand_on,
        );
    }
}

/// Writes the documents of every query of `hit_lists` (indexed by query) to `writer`, each
/// query's warnings before it and NCBI's posts of the bytes that its stream replaces in the query's
/// document after them (`write_query_to`, on the warnings' sink). `records` fills the subject and
/// HSP records of the hit list of query `q_idx` (replacing their contents) for `write_query_to`; a
/// query without a hit list writes nothing but its warnings.
pub(crate) fn write_hit_list_seqaligns<'a, L>(
    format: SerialFormat,
    run: &RunRecord<'_>,
    app: &str,
    hit_lists: &'a [Option<L>],
    queries: &QueryNames<'_>,
    writer: &mut dyn ReportWrite,
    warnings: &mut QueryWarnings<'_>,
    mut records: impl FnMut(usize, &'a L, &mut Vec<SubjectRecord<'a>>, &mut Vec<HspRecord<'a>>),
) -> anyhow::Result<()> {
    let mut subject_records: Vec<SubjectRecord<'a>> = Vec::new();
    let mut hsp_records: Vec<HspRecord<'a>> = Vec::new();
    let mut buf: Vec<u8> = Vec::new();
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        // The query's warnings come before its document (`QueryWarnings`).
        warnings.before_query(q_idx, &mut *writer)?;
        let Some(hit_list) = hit_list else {
            continue;
        };
        records(q_idx, hit_list, &mut subject_records, &mut hsp_records);
        write_query_to(
            format,
            run,
            app,
            &queries.record(q_idx),
            &subject_records,
            &hsp_records,
            &mut buf,
            &mut *writer,
            &mut *warnings.sink,
        )?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "seqalign_segments_tests.rs"]
mod segments_tests;
