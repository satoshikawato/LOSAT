//! Pairwise alignment output (outfmt 0)
//!
//! This module implements the traditional BLAST pairwise alignment output format.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp

use super::html_ids::{HeadingPosts, HtmlHeading};
use super::outfmt6::{format_bitscore_ncbi, format_evalue_ncbi, format_total_bitscore_ncbi};
use super::serial::asn_text::format_i64;
use super::serial::seqalign::{AlignRow, RowRangeError};
use super::x_pairwise_par::{DisplayAt, HitKey, HspOfSubject};
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::common::{GapEditOp, Hit};
use crate::config::ScoringMatrix;
use crate::ncbi_str::truncate_spaces;
use crate::stats::{BlastGumbelBlk, KarlinParams};
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3563-3581
use crate::report::ostream::ReportWrite;
use crate::utils::matrix::protein_display_score;
use std::borrow::Cow;
use std::io::{self, Write};
use std::sync::Arc;

// psiblast's report of one round (line PS, PS5a): a child of this module, which writes through
// its parts.
#[path = "psiblast_round.rs"]
pub(crate) mod psiblast_round;

// =============================================================================
// NCBI Pairwise Output Format (outfmt 0)
// =============================================================================

/// Line length for alignment display (NCBI default: 60)
pub const DEFAULT_LINE_LENGTH: usize = 60;

/// Configuration for pairwise output
#[derive(Debug, Clone)]
pub struct PairwiseConfig {
    /// Line length for sequence display
    pub line_length: usize,
    /// Show frame information (for translated searches)
    pub show_frame: bool,
    /// Program type for proper formatting
    pub program: String,
    /// Protein scoring matrix for positives/midline rendering.
    pub protein_matrix: ScoringMatrix,
    /// `-sorthits` and `-sorthsps` (NCBI's `m_HitsSortOption`, `m_HspsSortOption`): the order of
    /// each query's hits and HSPs (`hit_sort::sort_query_hits`) and, with `-sorthits`, the
    /// columns of the description table (`SortColumns`). None for psiblast and rpsblast, whose
    /// applications do not hand them to the formatter.
    pub sort: super::hit_sort::ReportSort,
    /// The alignment section: outfmt 0's alignments, or the query-anchored section of outfmt 1
    /// to 4. The rest of the report is the same.
    pub view: PairwiseView,
    /// `-html` (NCBI's `CBlastFormat::m_IsHTML`, blast_format.cpp:90,224): the HTML form of the
    /// report, with the run's links and the report's OIDs (`html_ids::HtmlReport`, made only with
    /// `-html`); `None`: the plain report.
    pub html: Option<super::html_ids::HtmlReport>,
    /// A query whose sequence NCBI's alignment display cannot read (psiblast's and tblastn's PSSM
    /// query of the molecule `other`): the alignments of outfmt 0 are one line each, the
    /// query-anchored section of outfmt 1 to 4 a line feed where NCBI's merge of its HSPs
    /// returns, fails with NCBI's `CAlnException` where that merge throws, and is refused where
    /// that merge reads past a row's end, crashes, reads freed memory, or wraps a segment length
    /// (`query_anchored::write_unreadable_section`).
    /// `None` for every other report.
    pub unreadable_query: Option<UnreadableQuery>,
    /// The line that starts each query's report (`SectionHeading`): deltablast's domain search
    /// section (`-show_domain_hits`); `None` otherwise (psiblast's first round then writes its
    /// round's heading, `BlastpSections::head`).
    pub section: Option<SectionHeading>,
    /// The exception of NCBI's conversion to a Dense-seg (`CreateDensegFromStdseg`) of the query's
    /// HSPs that LOSAT's `blast_formatter` read from an archive and could not convert
    /// (`PairwiseEdge::unconverted`): the alignment display throws it at the first of them that it
    /// converts (`x_pairwise_par::unconverted_at`). `None` for every other report.
    pub(crate) unconverted: Option<Box<crate::ncbi_exception::NcbiException>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:556-566
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1555
    /// Whether the first of the query's Seq-aligns, after the split of ungapped ones and the sort
    /// of `-sorthits` or `-sorthsps`, is `type global` (`s_IsGlobalSeqAlign`, which no BLAST
    /// program writes: `blast_formatter` of a crafted archive): the query's report has no
    /// description table, each HSP's score line is its `NW Score` (`write_score_line`) and its
    /// `Gaps` counts each row's gap columns in the other row's range (`PairwiseHit::header_gaps`,
    /// `AlnMap::global_gaps`). False for every search.
    pub(crate) global: bool,
    /// The values of the query's HSPs, by index in the query's hits (`HspIndex`) in increasing
    /// order, whose Seq-align of an archive carries a `seq_hspnum` other than 0 (`TableValues`;
    /// `blast_formatter`): the description table takes a subject's row from them where its first
    /// HSP is one of them (`GivenRows`). Empty for every search.
    pub(crate) table_values: Vec<(u32, super::serial::seqalign_read::TableValues)>,
    /// The length that `-sorthits`' query covers are of (`sort_columns`), where an archive's
    /// Seq-aligns give it (`blast_formatter`); `None` for every search: the report's query's.
    pub(crate) table_query_length: Option<usize>,
    /// The `seq_evalue` and `seq_percent_identity` of the query's HSPs, by index in the query's
    /// hits (`HspIndex`) in increasing order, whose Seq-align of an archive carries either
    /// (`blast_formatter` under `-sorthits 3`, which compares the hits by those of their first
    /// HSPs: `hit_sort::HspScores::seq_evalue`); -1 for the others. Empty for every search.
    pub(crate) seq_scores: Vec<(u32, [f64; 2])>,
    /// The 1-based ranges of the rows of the query's HSPs, by index in the query's hits
    /// (`HspIndex`) in increasing order, whose Seq-align of an archive stores other ranges than
    /// their rows' ends say (`blast_formatter` of a Std-seg whose Dense-seg drops a translated
    /// row's nucleotides past its last whole codon, `seqalign_read::PairDenseg::truncated`, which
    /// the alignment display does not show): the sorts and the query cover read these, as NCBI's
    /// read `GetSeqRange` of the Seq-align (`hit_sort::GivenScores`). Empty for every search.
    pub(crate) row_ranges: Vec<(u32, super::hit_sort::GivenRowRanges)>,
    /// The query's HSPs, by index in the query's hits (`HspIndex`) in increasing order, whose
    /// translated query row has a strand other than plus and minus in its archive's Seq-align
    /// (unknown, both, both-rev, other or none: `blast_formatter` of a crafted archive of BLASTX
    /// or TBLASTX): their rows show the plus frame of the row's low end (as a plus row's), and
    /// the query-anchored formats group them under the minus frame of its first segment's stop
    /// (`query_anchored::HspStrands::strandless_query`). Empty for every search.
    pub(crate) strandless_query_rows: Vec<u32>,
    /// The segments without letters in either row of the query's HSPs that have columns, each
    /// the index of its HSP in the query's hits (`HspIndex`), in increasing order, its index
    /// among the segments of the HSP's Dense-seg but those of length 0 and its length, in their
    /// order (`blast_formatter` of a crafted archive's Seq-align, whose edit script leaves them
    /// out): outfmt 0 shows the Seq-align's own segments (`unlettered_of`,
    /// `Segments::insert_unlettered`). Empty for every search.
    pub(crate) unlettered_segments: Vec<(u32, u32, u32)>,
    /// The Seq-align ids of the query's HSPs, by index in the query's hits (`HspIndex`): each
    /// entry the id of the HSPs from its index to the next entry's, in increasing order
    /// (`seq_align_ids_match`). NCBI's alignment display asks whether each alignment's id
    /// `Match`es that of the alignment it showed last (`x_pairwise_par::AlignmentDisplay`),
    /// and after a sort whether two runs that it puts next to each other are one
    /// hit (`reread`): `blast_formatter` gives them for a query where a run of its Seq-aligns has
    /// an id that can `Match` one of an earlier run (a later, non-adjacent run of a subject of an
    /// archive, each its own subject), and for a query where a Seq-align's id is another text
    /// than its subject's (`AlignIds`: NCBI's line in place of each alignment names its
    /// Seq-align's own id). Empty for its other queries and for every search, where each subject's
    /// id is its Seq-aligns' and the display compares the ids of the subjects
    /// (`QuerySections::rejoins`, by `SortReread::same_ids`).
    pub(crate) seq_align_ids: Vec<(u32, crate::seqid::ParsedSeqId)>,
    /// Whether a sort's hits of the query stand as they are (`SortReread::Stands`):
    /// `blast_formatter`'s queries whose ids join and part none (`IdMatches::regroup`). False for
    /// every search, whose hits are read again by the subjects (`QuerySections::rejoins`), which
    /// would join two of `blast_formatter`'s runs of one sequence under ids that do not `Match`.
    pub(crate) sorted_hits_stand: bool,
    /// Whether the rows of the HSPs are nucleotide rows of an untranslated query (BLASTN's
    /// segments and strands), where NCBI's display of the HSPs (the flags of the program of
    /// `program`: `nucleotide_display`) is not the program of the rows: `blast_formatter` shows
    /// each Seq-align of an archive by its own rows' widths and the first object's program (two
    /// archives in one file). `None`: the rows are those of the program (every search).
    pub(crate) rows_nucleotide: Option<bool>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1470-1476
/// The line before a result set's outfmt 0 report (`PrintOneResultSet`): `Results from domain
/// search` for deltablast's report of a query's domain search (`-show_domain_hits`), `Results
/// from round N` for a round of psiblast's or deltablast's rounds. The tabular formats write
/// neither.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SectionHeading {
    Round(u32),
    DomainSearch,
}

impl SectionHeading {
    /// Writes the heading's line.
    pub fn write<W: Write + ?Sized>(self, writer: &mut W) -> io::Result<()> {
        match self {
            SectionHeading::Round(number) => writeln!(writer, "Results from round {number}"),
            SectionHeading::DomainSearch => writeln!(writer, "Results from domain search"),
        }
    }
}

impl Default for PairwiseConfig {
    fn default() -> Self {
        Self {
            line_length: DEFAULT_LINE_LENGTH,
            show_frame: true,
            program: "tblastx".to_string(),
            protein_matrix: ScoringMatrix::Blosum62,
            sort: Default::default(),
            view: PairwiseView::Pairwise,
            html: None,
            unreadable_query: None,
            section: None,
            unconverted: None,
            global: false,
            table_values: Vec::new(),
            table_query_length: None,
            seq_scores: Vec::new(),
            row_ranges: Vec::new(),
            strandless_query_rows: Vec::new(),
            unlettered_segments: Vec::new(),
            seq_align_ids: Vec::new(),
            sorted_hits_stand: false,
            rows_nucleotide: None,
        }
    }
}

/// Whether the Seq-align ids of the query's HSPs `a` and `b` (by index in its hits) of `ids`
/// (`PairwiseConfig::seq_align_ids`) `Match` (`CSeq_id::Match`, which `compare` finds the same):
/// false where either has none.
pub(crate) fn seq_align_ids_match(
    ids: &[(u32, crate::seqid::ParsedSeqId)],
    a: HspIndex,
    b: HspIndex,
) -> bool {
    use crate::seqid::defline_set::{compare, Sic};
    let ids = AlignIds(ids);
    matches!((ids.of(a), ids.of(b)), (Some(a), Some(b)) if compare(a, b) == Sic::Yes)
}

impl PairwiseConfig {
    /// The segments without letters in either row of the query's HSP `hsp` (by index in its
    /// hits), from `unlettered_segments`: each its index among the Dense-seg's segments but those
    /// of length 0 and its length; none for every search's HSP.
    #[inline]
    pub(crate) fn unlettered_of(&self, hsp: HspIndex) -> &[(u32, u32, u32)] {
        if self.unlettered_segments.is_empty() {
            return &[];
        }
        let from = self
            .unlettered_segments
            .partition_point(|&(at, ..)| (at as usize) < hsp);
        let to = self
            .unlettered_segments
            .partition_point(|&(at, ..)| at as usize <= hsp);
        &self.unlettered_segments[from..to]
    }

    /// How the query's hits are read again after a sort (`QuerySections::reread`).
    pub(crate) fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        use super::x_pairwise_par::SortReread;
        if self.sorted_hits_stand {
            SortReread::Stands
        } else {
            SortReread::Read(&self.seq_align_ids)
        }
    }

    /// Whether the `-html` registry's read throws (`html_ids::id_url`): each heading's id links
    /// read it, so every heading throws and NCBI's display tries one at each alignment it shows
    /// (`HeadingStarts::EachAlignment`, `SubjectHeading::starts`); `blast_formatter`'s plan asks
    /// it for the headings that read definition lines (`pairwise::note_shown_subjects_read`).
    pub(crate) fn html_registry_throws(&self) -> bool {
        self.html
            .as_ref()
            .is_some_and(|report| report.links.registry.throws())
    }

    /// The Seq-align ids that the config holds (`seq_align_ids`), for NCBI's lines in place of
    /// the alignments.
    pub(crate) fn align_ids(&self) -> AlignIds<'_> {
        AlignIds(&self.seq_align_ids)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:300-335
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1570-1573
    /// Whether the program's display is a nucleotide alignment's (`m_AlignType`,
    /// `m_MidLineStyle`): the Identities line without Positives, the `Strand=` line, and bars in
    /// the middle line; BLASTN's alone.
    pub(crate) fn nucleotide_display(&self) -> bool {
        self.program == "blastn"
    }

    /// Whether the HSPs' rows are those of an untranslated nucleotide query (`rows_nucleotide`).
    pub(crate) fn nucleotide_rows(&self) -> bool {
        self.rows_nucleotide
            .unwrap_or_else(|| self.nucleotide_display())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:108-140
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3966
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// A query whose sequence NCBI's alignment display cannot read: a PSSM query of the molecule
/// `other` has the sequence data of a protein under a molecule that is none, so the sequence
/// vector of its row, which the display reads before it writes anything of the alignment
/// (`x_PrepareRowData`), cannot convert its letters and throws. The catch of the display writes
/// `Sequence with id <id> no longer exists in database...alignment skipped` for each HSP, no
/// heading and no score lines: the same line as where a heading's title cannot be made
/// (`write_skipped_alignment`), for every subject, so the Seq-id text of each subject's
/// Seq-align id is the one thing to know of it (`skipped_id`), each HSP's that of its own
/// subject (`write_part`).
#[derive(Clone, Debug, Default)]
pub struct UnreadableQuery {
    /// The OIDs of a database's listed subjects by subject index (`ListedSubjects::ordinals` in
    /// the opened database), for the ones without parsed Seq-ids, whose id is
    /// `gnl|BL_ORD_ID|<oid>`. `None` for `-subject` records.
    pub oids: Option<Arc<[u32]>>,
    /// The program that LOSAT's refusal of a failed merge of the query's query-anchored sections
    /// names (`query_anchored::write_unreadable_section`): the search's own, in LOSAT's words, as
    /// its other refusals name it (`PSIBLAST`, `TBLASTN`; blast_formatter names itself,
    /// `query_anchored::Hsps::set_unreadable_program`).
    pub program: Box<str>,
}

impl UnreadableQuery {
    /// The Seq-id text of the Seq-align id of the subject `s_idx` (`CSeq_id::GetSeqIdString`):
    /// its parsed id; else `BL_ORD_ID:<oid>` of a database sequence, whose only id is the
    /// general one of its OID; else the local id `Subject_N` of a `-subject` record
    /// (`subject_skipped_id`).
    fn skipped_id(
        &self,
        parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        s_idx: u32,
    ) -> Vec<u8> {
        subject_skipped_id(parsed, self.oids.as_deref(), s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
    /// The lines in place of the alignments of the HSPs `part` of a hit (`hits`, `hsp_indices`;
    /// `protein`: BLASTP's and PSIBLAST's, not TBLASTN's): each HSP's line names the Seq-id text of
    /// its own Seq-align (the catch writes the subject row's Seq-id of the alignment that threw):
    /// the Seq-align id that the report holds (`align_ids`, `PairwiseConfig::align_ids`; none in a
    /// search), else the id of its own subject (`skipped_id` of `hit.s_idx`), so that in a hit of
    /// sequences whose ids `Match` (`QuerySections::joins`, `rejoins`) the HSPs of each sequence
    /// name that sequence.
    /// Written by `write_subject_alignments_part` with each subject's `DatabaseHeading::Skipped`
    /// (no heading started, `HeadingStarts::Never`), so the probe marks one empty heading for each
    /// subject tried, as for a load that throws.
    #[allow(clippy::too_many_arguments)]
    fn write_part<W: Write>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        protein: bool,
        (align_ids, parsed): (AlignIds<'_>, ParsedSubjects<'_>),
        (hits, hsp_indices): (&[&PairwiseHit], &[HspIndex]),
        part: std::ops::Range<usize>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let mut ids = std::collections::BTreeMap::new();
        for s_idx in hits.iter().map(|hit| hit.hit.s_idx) {
            ids.entry(s_idx)
                .or_insert_with(|| self.skipped_id(parsed, s_idx));
        }
        write_subject_alignments_part(
            writer,
            probe,
            &|s_idx| SubjectHeading::Database(DatabaseHeading::Skipped(&ids[&s_idx])),
            protein,
            (parsed, self.oids.as_deref()),
            align_ids,
            (hits, hsp_indices),
            part,
            None,
            // No HSP is shown, so none continues another.
            (
                &mut super::x_pairwise_par::AlignmentDisplay::new(),
                |_, _| false,
            ),
            place,
            |_, _, _| unreachable!("a skipped alignment is written by its line"),
        )
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1410-1590
// (`PrintOneResultSet`: formats 0 to 4 write the same query header, description table and
// footer; `s_SetFlags`, :633-649, gives formats 1 to 4 `eMergeAlign` in place of outfmt 0's
// alignments, cited at `report::query_anchored`.)
/// What a pairwise report (outfmt 0 to 4) writes after each query's description table: outfmt
/// 0's alignment of each HSP, or one query-anchored section of all of them
/// (`report::query_anchored`): 1 with identities (`.` for a letter equal to the query's) and only
/// the query's columns, 2 without identities, 3 and 4 likewise with every column ("flat").
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PairwiseView {
    #[default]
    Pairwise,
    QueryAnchored {
        /// `eShowIdentity` (formats 1 and 3).
        identity: bool,
        /// `eMasterAnchored` (formats 1 and 2).
        anchored: bool,
    },
}

impl PairwiseView {
    /// The view of a report format: outfmt 0 to 4; `None` for the others.
    pub fn of(format: crate::blastinput::app::ReportFormat) -> Option<Self> {
        use crate::blastinput::app::ReportFormat;
        Some(match format {
            ReportFormat::Pairwise => Self::Pairwise,
            ReportFormat::QueryAnchoredIdentities => Self::QueryAnchored {
                identity: true,
                anchored: true,
            },
            ReportFormat::QueryAnchoredNoIdentities => Self::QueryAnchored {
                identity: false,
                anchored: true,
            },
            ReportFormat::FlatQueryAnchoredIdentities => Self::QueryAnchored {
                identity: true,
                anchored: false,
            },
            ReportFormat::FlatQueryAnchoredNoIdentities => Self::QueryAnchored {
                identity: false,
                anchored: false,
            },
            _ => return None,
        })
    }

    /// The format's number (0 to 4).
    pub fn outfmt(self) -> i32 {
        match self {
            Self::Pairwise => 0,
            Self::QueryAnchored {
                identity: true,
                anchored: true,
            } => 1,
            Self::QueryAnchored {
                identity: false,
                anchored: true,
            } => 2,
            Self::QueryAnchored {
                identity: true,
                anchored: false,
            } => 3,
            Self::QueryAnchored {
                identity: false,
                anchored: false,
            } => 4,
        }
    }

    /// What the format's report does after a subject whose lookup throws where its batch's
    /// prefetch is off (`report::db_subject::AfterThrow`), with `-html` where `html`: outfmt 0
    /// skips the alignments of such a subject (or ends the run at its first alignment), 1 to 4 end
    /// the run at the first; with `-html` the run ends at its description line
    /// (`AfterThrow::description_end`). The one answer of the model of the loads
    /// (`db_subject::FormatThrow::of`) and of the writers (`PairwiseConfig::after_throw`).
    pub fn after_throw(self, html: bool) -> crate::report::db_subject::AfterThrow {
        use crate::report::db_subject::AfterThrow;
        match self {
            Self::Pairwise => AfterThrow::SkipsAlignment { html },
            Self::QueryAnchored { .. } => AfterThrow::EndsAtAlignment { html },
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2009
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2081-2083
    /// Whether a query's report in this view whose alignment display meets a Seq-align that it
    /// cannot convert (`unconverted`, `PairwiseConfig::unconverted`) ends there before it reads
    /// any of the query's letters: a query-anchored display (outfmt 1 to 4) converts every
    /// Seq-align that it shows to a Dense-seg (`CreateDensegFromStdseg`) before its merge reads
    /// any letter or frees any segment, so it throws after the description table, before any
    /// read of its letters, its merge or a later query's. The pairwise view (outfmt 0) shows the
    /// alignments before that Seq-align first. The one rule of blast_formatter's check before the
    /// object's first byte (`PlannedQuery::reads_no_letters`) and of the BLASTX writer's free
    /// check (`PairwiseConfig::ends_before_letters`).
    pub(crate) fn ends_before_letters(self, unconverted: bool) -> bool {
        self != Self::Pairwise && unconverted
    }

    /// How a report of this view reads its subjects (`PairwiseReading`): `sort` as it reads it
    /// (`report_sort`) and what it shows of each query (`shown`, `-num_descriptions` and
    /// `-num_alignments`).
    pub fn reading(
        self,
        sort: super::hit_sort::ReportSort,
        shown: crate::report::db_subject::Shown,
    ) -> PairwiseReading {
        let sort = self.report_sort(sort);
        // A query-anchored view shows which hits are joined in its description table alone.
        let hits = match self {
            Self::Pairwise => usize::MAX,
            Self::QueryAnchored { .. } => shown.descriptions,
        };
        PairwiseReading {
            sort,
            joining_sorts: [Some(JoiningSort { sort, hits }), None],
            shown,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2980-2987
    /// `sort` as this format reads it: `-sorthits` for every view (formats 0 to 4), `-sorthsps`
    /// for outfmt 0 only.
    pub fn report_sort(self, sort: super::hit_sort::ReportSort) -> super::hit_sort::ReportSort {
        match self {
            Self::Pairwise => sort,
            Self::QueryAnchored { .. } => super::hit_sort::ReportSort {
                hits: sort.hits,
                hsps: None,
            },
        }
    }
}

/// The sort of a pairwise report and how many of the hits it puts in order show what is joined
/// in them: all in outfmt 0 (a heading at each hit's alignments), those of the description table
/// (`-num_descriptions`) in outfmt 1 to 4 (`PairwiseView::reading`); fewer in a report whose load
/// ended the run (`db_subject::HitLoads::joining_hits`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JoiningSort {
    pub sort: super::hit_sort::ReportSort,
    pub hits: usize,
}

/// How a pairwise report (outfmt 0 to 4) reads the subjects of each query, for the models of its
/// reads made before it is written (`x_pairwise_par::QueryGroup::read_order`): the order of its
/// sorted hits (`sort`, `PairwiseView::report_sort` of `-sorthits` and `-sorthsps`) and what it
/// shows of them (`shown`, `-num_descriptions` and `-num_alignments`), as its view's writer reads
/// them (`PairwiseView::reading`). Where `-html`'s description lines end the run is what the
/// report does after a throw (`PairwiseView::after_throw`, `AfterThrow::description_end`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PairwiseReading {
    pub sort: super::hit_sort::ReportSort,
    /// The sorts of the call's pairwise formats, each once (`sorts`).
    pub joining_sorts: [Option<JoiningSort>; 2],
    pub shown: crate::report::db_subject::Shown,
}

impl PairwiseReading {
    /// The reading of a call of several pairwise formats: this one, the first format's, with the
    /// sort of `later`, a later format's, where it differs; of two formats with one sort, the
    /// larger number of hits holds. A call has at most two sorts: outfmt 0's, and that of outfmt 1
    /// to 4, which do not read `-sorthsps` (`PairwiseView::report_sort`).
    pub(crate) fn with_later(self, later: Self) -> Self {
        let mut joining_sorts = self.joining_sorts;
        for JoiningSort { sort, hits } in later.joining_sorts.into_iter().flatten() {
            // The place of the same sort, else the first free one.
            let place = joining_sorts
                .iter_mut()
                .find(|own| own.is_none_or(|own| own.sort == sort));
            if let Some(place) = place {
                let hits = place.map_or(hits, |own| own.hits.max(hits));
                *place = Some(JoiningSort { sort, hits });
            }
        }
        Self {
            joining_sorts,
            ..self
        }
    }

    /// The sorts of the call's pairwise reports, each once, with the hits that show what is joined
    /// in them, for the check of those hits (`common::database::check_joined_hits`).
    pub(crate) fn sorts(self) -> [Option<JoiningSort>; 2] {
        self.joining_sorts
    }
}

impl PairwiseConfig {
    /// The run's `-html` data of the report's prolog (`write_prolog`), `None` for the plain report.
    pub(crate) fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.html.as_ref().map(|report| &*report.links)
    }

    /// What the report does after a subject whose lookup throws (`PairwiseView::after_throw` of
    /// its view, with `-html` where it has its links).
    pub(crate) fn after_throw(&self) -> crate::report::db_subject::AfterThrow {
        self.view.after_throw(self.html.is_some())
    }

    /// Whether the report's display throws at a Seq-align that it cannot convert before it reads
    /// any letter or frees any segment (`PairwiseView::ends_before_letters` of its view, with
    /// `unconverted`; blast_formatter writes one query per call).
    pub(crate) fn ends_before_letters(&self) -> bool {
        self.view.ends_before_letters(self.unconverted.is_some())
    }

    /// The `-html` report with what it does after a throw (`after_throw`), for its description
    /// table (`HtmlRows`); `None` for the plain report.
    pub(crate) fn html_rows(
        &self,
    ) -> Option<(
        &super::html_ids::HtmlReport,
        crate::report::db_subject::AfterThrow,
    )> {
        self.html
            .as_ref()
            .map(|report| (report, self.after_throw()))
    }
}

impl PairwiseConfig {
    /// What the query's Seq-aligns of an archive give of its HSPs that their rows do not hold
    /// (`seq_scores`, `row_ranges`), which the sorts and the description table's columns read
    /// (`hit_sort::GivenScores::scores`): none for every search.
    pub(crate) fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        super::hit_sort::GivenScores {
            seq_scores: &self.seq_scores,
            row_ranges: &self.row_ranges,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1525-1528
    /// Whether the report is TBLASTX's (`m_Program` is "tblastx"): the sorts and the description
    /// table's identities read its alignment lengths in nucleotides (`HspScores::alignment_length`).
    pub(crate) fn tblastx(&self) -> bool {
        self.program == "tblastx"
    }

    /// The columns that `-sorthits` adds to the description table of a query of `query_length`
    /// letters (`ReportSort::shows_columns`; `table_query_length` before it), or `None`.
    pub(crate) fn sort_columns(&self, query_length: usize) -> Option<SortColumns> {
        self.sort.shows_columns().then(|| SortColumns {
            query_length: self.table_query_length.unwrap_or(query_length),
            tblastx: self.tblastx(),
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:518-522
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1527-1530
/// The columns of a description table with `-sorthits` (NCBI's `eShowTotalScore`,
/// `eShowQueryCoverage` and `eShowPercentIdent`): the length of the query (`m_QueryLength`, the
/// query Bioseq's) and whether the report is TBLASTX's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SortColumns {
    pub(crate) query_length: usize,
    pub(crate) tblastx: bool,
}

/// The size of an HSP's linked set as the producer of its row holds it (`PairwiseHit::sum_n`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SumN {
    /// A search's `BlastHSP::num`: the size of the linked set that sum statistics put the HSP
    /// in, 1 for an HSP on its own; 0 where the HSP was not linked (NCBI's HSPs start at 0,
    /// blast_hits.c:143).
    Linked(i32),
    /// The "sum_n" score of an archive's Seq-align (`blast_formatter`), above 0.
    Score(i32),
}

impl SumN {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1180-1183
    /// The Seq-align's "sum_n" score: a search writes it only for a linked set of two or more;
    /// an archive's as read.
    #[inline]
    pub fn score(self) -> Option<i32> {
        match self {
            Self::Linked(num) => (num > 1).then_some(num),
            Self::Score(score) => Some(score),
        }
    }

    /// The number itself: the library's `HspRecord::sum_n`.
    #[inline]
    pub fn value(self) -> i32 {
        match self {
            Self::Linked(value) | Self::Score(value) => value,
        }
    }
}

/// Extended hit information for pairwise display
///
/// For full pairwise output, we need the actual aligned sequences.
/// This struct extends Hit with optional sequence data.
#[derive(Debug, Clone)]
pub struct PairwiseHit {
    /// Base hit information
    pub hit: Hit,
    /// Aligned query sequence (if available)
    pub query_seq: Option<String>,
    /// Aligned subject sequence (if available)
    pub subject_seq: Option<String>,
    /// Query frame (for translated searches)
    pub query_frame: Option<i8>,
    /// Subject frame (for translated searches)
    pub subject_frame: Option<i8>,
    /// Number of positive matches (for protein/translated)
    pub positives: Option<usize>,
    /// Number of gaps
    pub gaps: Option<usize>,
    /// Subject sequence length
    pub subject_length: Option<usize>,
    /// Subject description/title
    pub subject_title: Option<String>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:331-342;
    // c++/src/objtools/align_format/showalign.cpp:3599-3604:
    // eCompoScaleOldMatrix => Method 1; other adjusted matrices => Method 2.
    pub comp_adjust_method: Option<u8>,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3595-3598
    /// The size of the HSP's linked set, where the program links HSPs (a search's), or the
    /// "sum_n" score of its Seq-align (`blast_formatter`'s): the number in parentheses after
    /// the score line's `Expect` is its Seq-align's score (`SumN::score`, `write_score_line`).
    pub sum_n: Option<SumN>,
    /// The columns (0-based) of `subject_seq` whose letter is a stored gap character (`-`,
    /// NCBIstdaa 0, which makeblastdb stores for a `-` of a protein FASTA): residues of the
    /// subject that the row shows as the letter of a gap. In blast_formatter and BLASTX's search
    /// also a column that the Seq-align gives the row past the end of the Bioseq read for it,
    /// which the row shows as `-`. blast_formatter takes them from the fills of
    /// `AlnMap::whole_aln_row` for a row of width 1 whose letters cannot hold `-`
    /// (`RowSequence::gap_letters` unset), else from the scan of its letters (`stored_gap_columns`
    /// there, `row_letters::shown_gap_columns`). BLASTX's search marks them column by column as it
    /// builds the row (`row_letters::shown_subject_letter` past a shorter holder's end,
    /// `blastx::report`). Empty when the subject holds none. BLASTN's search leaves them empty:
    /// only its rows' masks read such columns, which it scans for as it places them
    /// (`blastn::pairwise::shown_rows_gaps`: a found query's letters, a shorter holder's, a
    /// database subject's NCBI4na 0 in the HSP's range). NCBI counts the coordinates of the rows
    /// by the Dense-seg, where these columns are residues (`write_hsp_rows`).
    pub subject_stored_gaps: crate::report::row_letters::ColumnRuns,
    /// The columns (0-based) of `query_seq` whose letter is the gap residue of the query (`-` of
    /// ncbieaa, 0 of ncbistdaa, which a PSSM query of `-in_pssm` can hold): residues of the query
    /// that the row shows as the letter of a gap, as `subject_stored_gaps` are the subject's.
    /// In blast_formatter also a column that the Seq-align gives the row past the end of the
    /// Bioseq read for it, as for `subject_stored_gaps` (the fills of `AlnMap::whole_aln_row`, or
    /// `stored_gap_columns` there). Empty when the query holds none; in BLASTN's search, as for
    /// `subject_stored_gaps` (`shown_rows_gaps` there: also the query record's end, for an HSP
    /// outside its context).
    pub query_stored_gaps: crate::report::row_letters::ColumnRuns,
    /// How the reports compare the letters of `query_seq` (`row_letters::QueryCase`): a record's
    /// row, whose lower case is a mask, or a PSSM query's Bioseq letters as they are.
    pub(crate) query_case: super::row_letters::QueryCase,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1203
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:828-830
    /// The Seq-align's `num_ident` score of the HSP: the engine's identities (`BlastHSP::num_ident`),
    /// the value that the program's Seq-align writer (outfmt 8, 11, 12) writes, which the report
    /// reads back with `GetAlnScores` for the sorts of `-sorthits` and `-sorthsps` and the
    /// description table's "Max ident" (`hit_sort::HspScores`). It can differ from `hit.num_ident`,
    /// the identities of the displayed rows: TBLASTN's engine counts a SEG-masked query letter
    /// as a mismatch; BLASTP's display recount (pyrrolysine, stored gap characters), BLASTX's and
    /// TBLASTX's rows translated by the display's tables count others. When an archive's Seq-align
    /// carries no `num_ident` score, `blast_formatter` stores `-1` (`seqalign_read::Scores` default);
    /// `hit_sort::HspScores` and Max ident read it as signed.
    pub(crate) seqalign_num_ident: i64,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1982
    // NCBI reference (598d8ae6): c++/include/objects/seqalign/Dense_diag.hpp:98-121
    /// Program-specific report edge marker packed into one byte so `PairwiseHit` stays at 376
    /// bytes: [`PairwiseEdge::QueryLeftOfRecord`] for BLASTN `-db` class N HSPs (carrying record
    /// query start/len in `hit.sort_query_offset`/`hit.sort_query_end`), or the two TBLASTN
    /// `-in_pssm -window_size 0` NULLB-start stop/skip markers. [`PairwiseEdge::Normal`] for all
    /// ordinary HSPs.
    pub(crate) edge: PairwiseEdge,
}

/// One-byte mutually exclusive report edge marker for [`PairwiseHit::edge`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum PairwiseEdge {
    /// Ordinary HSP.
    #[default]
    Normal,
    /// BLASTN `-db` HSP whose Seq-align query start lies below 0 in record coordinates (class N):
    /// outfmt 0 skips it at `x_PrepareRowData` without starting a heading or changing `previousId`,
    /// outfmt 1-4 feeds its negative query start into `CAlnMix` (`alnmerger.cpp:372`), and
    /// `HspScores` uses its unsigned `TSeqPos` query range for coverage and signed minimum
    /// coordinate for `-sorthsps 2`.
    QueryLeftOfRecord,
    /// TBLASTN `-in_pssm -window_size 0` `-subject`, positive frame, `rem in {1, 2}`, `k >= 2`:
    /// `CreateDensegFromStdseg` throws `Std-seg segment lengths not accurate!`
    /// (`EmptyRowsStop::StdSegLengths`).
    NullbStdSegLengths,
    /// TBLASTN `-in_pssm -window_size 0`, positive frame, `rem in {1, 2}`, `-db` or (`-subject`
    /// with `k == 1`), or the formatter's row of a protein Bioseq that NCBI's scope finds for a
    /// nucleotide row, clipped at its end to a slice that is not whole codons:
    /// `CAlnVec::TranslateNAToAA` throws inside outfmt 0's per-HSP `try` block, writing
    /// `alignment skipped` with `subject_skipped_id` without emitting the heading yet.
    /// `blast_formatter` sets it where the same `try` throws for an archive's Seq-align: its
    /// scores do not read (`GetAlnScores`, showalign.cpp:1941-1984; `hsp_scores` `None`), or the
    /// display cannot translate its row (`untranslatable`).
    NullbSkipTranslate,
    /// TBLASTN `-in_pssm -window_size 0` `-db`, negative frame, every subject residue in the
    /// trailing `Sub` segment (`NullbReport::subject_row_empty`): `GetSeqRange` on row 1 throws
    /// `Row is empty` (`EmptyRowsStop::RowRange(RowRangeError::Empty)`) in `-sorthsps 4` and the
    /// description table; with `-num_descriptions 0`, `-html` outfmt 0 throws
    /// `CAlnException::eInvalidDenseg` in `x_PreProcessSeqAlign` (`left` true for `rem == 2` /
    /// `x_GetSeqLeftSeg`, false for `rem in {0, 1}` / `x_GetSeqRightSeg`), plain outfmt 0 skips
    /// the HSP inside its per-HSP `try` block, and outfmt 1-4 merges the query segment without a
    /// subject row.
    NullbEmptySubjectRow { left: bool },
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
    /// `blast_formatter`: a Std-seg Seq-align of an archive that NCBI cannot convert to a Dense-seg
    /// (`PairwiseConfig::unconverted`), past the description table, or one that no part of the
    /// report reads: the hit carries its query and subject only. The alignment display throws at
    /// the first such HSP of its aligned subjects (`x_pairwise_par::unconverted_at`).
    Unconverted,
    /// `blast_formatter`: an `Unconverted` HSP whose Std-seg converts to a Dense-seg where only
    /// TBLASTX's translation of that Dense-seg throws (`hit_sort::HspScores::untranslated`).
    /// A unit variant, not a field of `Unconverted`: a second variant with data would end the
    /// enum's one-byte layout and grow `PairwiseHit` by 8 bytes.
    UnconvertedUntranslated,
}

impl PairwiseEdge {
    /// Whether outfmt 0 skips an HSP of this edge before `x_PrintDefLine`
    /// (`PairwiseHit::skips_pairwise_hsp`; `blast_formatter`'s plan asks it of the Seq-aligns
    /// that it reads before the report, `pairwise::validate_object_hits`).
    #[inline]
    pub(crate) fn skips_pairwise_hsp(self) -> bool {
        matches!(
            self,
            PairwiseEdge::QueryLeftOfRecord
                | PairwiseEdge::NullbSkipTranslate
                | PairwiseEdge::NullbEmptySubjectRow { .. }
        )
    }

    /// The edge of a `blast_formatter` HSP that the report never converts: `untranslated` when
    /// only TBLASTX's translation of its Dense-seg throws.
    pub(crate) fn unconverted(untranslated: bool) -> Self {
        if untranslated {
            Self::UnconvertedUntranslated
        } else {
            Self::Unconverted
        }
    }

    /// `Some(untranslated)` for an HSP that the report never converts (`unconverted`), `None`
    /// for every other HSP.
    pub(crate) fn as_unconverted(self) -> Option<bool> {
        match self {
            Self::Unconverted => Some(false),
            Self::UnconvertedUntranslated => Some(true),
            _ => None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-441
/// The frame that the reports show of a translated row of `row` in the frame `frame` with the
/// record positions `ends` (start and end, 1-based) in its Bioseq of `length` nucleotides
/// (`None`: not known): `s_GetFrame` of its start, its high end on the minus strand, which is the
/// row's frame where the row lies inside the Bioseq. A minus-strand row that runs past the
/// Bioseq's end (blast_formatter's: a protein Bioseq that NCBI's scope finds for a nucleotide
/// row, a database record now shorter than the one searched) shows the minus frame of its high
/// end in the Bioseq (`seqalign::minus_frame_of_high_end`), the frame of the `int` remainder of
/// a negative distance: -1, 0 or +1 (the row keeps the frame of its strand in a record that ends
/// with it, `blast_formatter::pairwise::hsp_core`).
pub(crate) fn shown_frame(
    frame: i8,
    ends: (usize, usize),
    length: Option<usize>,
    row: AlignRow,
) -> i8 {
    // A plus-strand frame does not depend on the length (the row's start alone).
    let Some(length) = length.filter(|_| frame < 0) else {
        return frame;
    };
    let high = ends.0.max(ends.1);
    if high <= length {
        return frame;
    }
    crate::report::serial::seqalign::minus_frame_of_high_end(high, length, row)
}

impl PairwiseHit {
    /// Whether this is a BLASTN `-db` class N HSP (`PairwiseEdge::QueryLeftOfRecord`).
    #[inline]
    pub(crate) fn query_left_of_record(&self) -> bool {
        self.edge == PairwiseEdge::QueryLeftOfRecord
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-423
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1273-1279
    /// The frame that outfmt 0 shows of the subject row of frame `subject_frame` (`None` without
    /// one) in the subject's Bioseq of `subject_length` letters (`shown_frame`).
    pub(crate) fn shown_subject_frame(&self) -> Option<i8> {
        let frame = self.subject_frame?;
        Some(shown_frame(
            frame,
            (self.hit.s_start, self.hit.s_end),
            self.subject_length,
            AlignRow::Subject,
        ))
    }

    /// The frame that the reports show of the translated query row (`None` without one), as
    /// `shown_subject_frame` does of the subject row, in the query's record of `query_length`
    /// nucleotides: blast_formatter's query read now from a database whose record is shorter
    /// than the one searched has a minus-strand row past its end (line RG-F3 item 6i).
    pub(crate) fn shown_query_frame(&self, query_length: usize) -> Option<i8> {
        let frame = self.query_frame?;
        Some(shown_frame(
            frame,
            (self.hit.q_start, self.hit.q_end),
            Some(query_length),
            AlignRow::Query,
        ))
    }

    /// Whether outfmt 0 skips this HSP inside NCBI's per-HSP `try` block before `x_PrintDefLine`
    /// (`PairwiseEdge::QueryLeftOfRecord` for BLASTN class N, or `PairwiseEdge::NullbSkipTranslate`
    /// / `PairwiseEdge::NullbEmptySubjectRow` for TBLASTN `-in_pssm -window_size 0`;
    /// `NullbSkipTranslate` also for `blast_formatter`'s Seq-aligns whose scores do not read or
    /// whose row the display cannot translate).
    #[inline]
    pub(crate) fn skips_pairwise_hsp(&self) -> bool {
        self.edge.skips_pairwise_hsp()
    }

    /// Record-coordinate `(query_start, query_len)` of a BLASTN `-db` class N HSP
    /// (`query_left_of_record`), or `None` for normal in-context HSPs.
    #[inline]
    pub(crate) fn left_of_record(&self) -> Option<(i32, u32)> {
        self.query_left_of_record().then_some((
            self.hit.sort_query_offset as u32 as i32,
            self.hit.sort_query_end as u32,
        ))
    }
    /// Whether the rows of the HSP are empty: BLASTX's ungapped HSPs of length 0
    /// (`algorithm::blastx::empty_rows::rows_empty`), the only ones without a column, whose
    /// `CSeq_align::GetSeqRange` throws `Row is empty` (Seq_align.cpp:227). It reads the hit's
    /// offsets, which a BLASTX hit takes from its Seq-align (`Hsp::seqalign_ends`).
    pub(crate) fn rows_empty(&self) -> bool {
        self.hit.has_sort_offsets
            && super::serial::seqalign::ungapped_rows_empty(
                self.hit.sort_query_offset as i64,
                self.hit.sort_query_end as i64,
            )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2576-2613
    /// The HSP's columns, gap letters and gap openings inside the query row's aligned range
    /// (`serial::seqalign::AlignLengths::within_query_range`: the query row's end gaps of a
    /// Smith-Waterman alignment left out), as NCBI's tables count them (`GetAlignLengths`) and
    /// outfmt 0's HSP header its `Gaps` (`x_GetNumGaps`, in `write_hsp_identities` and
    /// `write_tblastn_hsp_info`; the line's denominators stay the alignment's columns). The
    /// library's `HspRecord` holds them (`api::run::records`). `put_back`: the columns of the
    /// HSP's segments without letters in either row (`PairwiseConfig::unlettered_of`; 0 for every
    /// search), in the counts and not in the edit script.
    pub(crate) fn query_range_lengths(
        &self,
        put_back: usize,
    ) -> super::serial::seqalign::AlignLengths {
        super::serial::seqalign::AlignLengths {
            length: self.hit.length,
            gaps: self.gaps.unwrap_or_else(|| self.hit.gap_letters()),
            gap_opens: self.hit.gapopen,
        }
        .within_query_range_for_score(
            self.hit.gap_info.as_deref().unwrap_or_default(),
            self.hit.raw_score,
            put_back,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2576-2613
    /// The `Gaps` of the HSP's header (`x_GetNumGaps`): where the query's first Seq-align is
    /// `type global` (`PairwiseConfig::global`, blast_formatter's alone) the hit's count, each
    /// row's gap columns in the other row's range (`AlnMap::global_gaps`), else those inside the
    /// query row's aligned range (`query_range_lengths` with the `put_back` columns).
    pub(crate) fn header_gaps(&self, global: bool, put_back: usize) -> usize {
        if global {
            self.gaps.unwrap_or_else(|| self.hit.gap_letters())
        } else {
            self.query_range_lengths(put_back).gaps
        }
    }
}

/// What `CSeq_align::GetSeqRange` of the row finds on the Seq-align of `hit`, of the subject whose hits are
/// `hits`, as NCBI's formatters read it (`serial::seqalign::reported_std_seg_row_range`):
/// `-subject`'s Seq-loc mapper (`remaps`) rewrites the empty query row of a subject with rows of
/// letters into one nucleotide (`mapper_rewrites`; the empty subject row stays). Its leaving out of
/// an end segment with a gap row is in the hit already (`serial::seqalign::mapped_script`). The
/// hits that keep their Seq-align's offsets (`has_sort_offsets`: BLASTX, TBLASTN and TBLASTX) have
/// Std-segs; the others' Dense-seg has a range in every row.
fn seen_row_range(
    remaps: bool,
    hits: &[&PairwiseHit],
    hit: &PairwiseHit,
    row: AlignRow,
) -> Option<RowRangeError> {
    if !hit.hit.has_sort_offsets {
        return None;
    }
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:176-230
    // A TBLASTN `-db` negative-frame NULLB-start HSP with no backed subject residues has an empty
    // subject range (`Row is empty`), even when `rem in {0, 1}` keeps its trailing `Sub` op.
    if row == AlignRow::Subject && matches!(hit.edge, PairwiseEdge::NullbEmptySubjectRow { .. }) {
        return Some(RowRangeError::Empty);
    }
    super::serial::seqalign::reported_std_seg_row_range(
        hit.hit.sort_query_offset as i64,
        hit.hit.sort_query_end as i64,
        hit.hit.gap_info.as_deref().unwrap_or_default(),
        row,
        mapper_rewrites(remaps, hits),
    )
}

/// The first exception of `GetSeqRange` where a formatter reads the ranges of `row` of every HSP of
/// the subjects `oids` (their hits in `grouped`), in their order (`seen_row_range`).
fn read_row_range<'a>(
    remaps: bool,
    mut oids: impl Iterator<Item = &'a HitKey>,
    grouped: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
    row: AlignRow,
) -> Option<RowRangeError> {
    oids.find_map(|oid| {
        let hits = &grouped[oid];
        hits.iter()
            .find_map(|hit| seen_row_range(remaps, hits, hit, row))
    })
}

/// Where `write_blastx_pairwise_report` stopped a query's report at an HSP with empty rows
/// (`PairwiseHit::rows_empty`) or a row that starts with a gap (`PairwiseHit::row_range`), as the
/// error of its writes: which of NCBI's exceptions ends the report there
/// (`algorithm::blastx::empty_rows`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EmptyRowsStop {
    /// `CSeq_align::GetSeqRange`'s exception (`Row is empty`, Seq_align.cpp:227; `Row seqids not
    /// consistent`, Seq_align.cpp:186): the description table, or a sort's comparator, reads a
    /// row whose range it cannot take (after the query's `Length=`).
    RowRange(RowRangeError),
    /// `CreateDensegFromStdseg(): Std-seg segment lengths not accurate!` (Seq_align.cpp:801): a
    /// sort's comparator or the alignment section makes a Dense-seg of `-subject`'s mapped
    /// Std-seg (before anything of the HSP), also the query-anchored section of outfmt 1 to 4
    /// (before its first byte).
    StdSegLengths,
    /// Not an exception: the merge of a query-anchored section (outfmt 1 to 4) frees a segment
    /// that it still reads (`blastx_anchored_stop`), which LOSAT refuses before the call's first
    /// byte (`unported_anchored_free`).
    MergeFreesSegment,
}

/// The error of outfmt 0's writer (and of outfmt 1 to 4's): its stop at an HSP of length 0 or at a
/// row that starts with a gap (`EmptyRowsStop`) is NCBI's exception, `CSeq_align::GetSeqRange`'s
/// where the sorts or the description table read such a row (after the query's `Length=`;
/// `serial::seqalign::row_range_exception`), `CreateDensegFromStdseg` where they or
/// `-subject`'s alignment section make a Dense-seg of the Seq-loc mapper's rows, or LOSAT's
/// refusal of a query-anchored section whose merge NCBI frees a segment in (before the call's
/// first byte); the exception of a subject's load that ends the run (`cli::NativeError::of_writer`,
/// `x_pairwise_par::alignment_end`); a write error stays. The one map of the writers' stops: BLASTX's
/// and TBLASTN's outfmt 0 to 4 map their writer's errors with it, `app` the running application's
/// name in LOSAT's refusal (`Program::name`: TBLASTX where it runs a BLASTX strategy).
pub(crate) fn empty_rows_stop(error: std::io::Error, app: &str) -> anyhow::Error {
    match error
        .get_ref()
        .and_then(|e| e.downcast_ref::<EmptyRowsStop>())
    {
        Some(EmptyRowsStop::RowRange(error)) => crate::cli::NativeError::exception(
            &super::serial::seqalign::row_range_exception(*error),
        )
        .into(),
        Some(EmptyRowsStop::StdSegLengths) => crate::cli::NativeError::exception(
            &super::serial::seqalign::std_seg_lengths_not_accurate(),
        )
        .into(),
        Some(EmptyRowsStop::MergeFreesSegment) => {
            EmptyRowsRefusal(unported_anchored_free(app)).into()
        }
        None => crate::cli::NativeError::of_writer(error),
    }
}

/// LOSAT's refusal of a report of an ungapped HSP of length 0 whose form LOSAT does not
/// reproduce: not an error of NCBI's engine or formatters.
#[derive(Debug)]
pub(crate) struct EmptyRowsRefusal(pub(crate) String);

impl std::fmt::Display for EmptyRowsRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for EmptyRowsRefusal {}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:598-606 (cited at
// `report::query_anchored::aln_mix::Mix::place`), c++/src/objtools/alnmgr/alnsegments.cpp:
// 310-327 (cited at `report::query_anchored::aln_mix::Mix::fill_unaligned_regions`)
/// The refusal of a query-anchored report (outfmt 1 to 4) whose section NCBI's merge frees a
/// segment in (`EmptyRowsStop::MergeFreesSegment`,
/// `report::query_anchored::aln_mix::MixError::NcbiFreesSegment`): the Dense-seg of an HSP of
/// length 0 has no widths, so `DisplaySeqalign` merges it with the HSPs of the query's frame +1
/// (`report::query_anchored::HspStrands::no_widths`), as a segment of length 0 of a query row.
/// One whose query row starts at a codon of one of those HSPs splits that HSP's segment at a
/// length of 0, which replaces every reference to the segment while the merge still walks it
/// (`Mix::place`). One that its query row's next segment does not follow at once is where
/// `FillUnalignedRegions` starts to fill the row, which replaces the row's reference to its
/// segment: the last one unless the segment is the last that the merge made (`x_Merge`'s local
/// `CRef`), so the segment is freed while `m_Segments` still lists it and `x_CreateDenseg`
/// reads it (`Mix::fill_unaligned_regions`). PD-LOSAT-NCBI-DEFECTS rule 3. `app` is the running
/// application (`Program::name`: BLASTX, or TBLASTX where it runs a BLASTX strategy).
pub(crate) fn unported_anchored_free(app: &str) -> String {
    format!("{app} -ungapped -window_size 0 with -outfmt 1 to 4: a one-hit ungapped alignment of length 0 among the alignments shown where NCBI BLAST+'s merge of the query-anchored alignments frees memory that it still reads (it crashed in our runs): one whose query row starts at the first nucleotide of a codon of an alignment in the query's reading frame +1, whose segment the merge splits at a length of 0, or one followed on its query row by unaligned letters, whose segment of length 0 the merge replaces where it fills in the unaligned letters, unless it is the last segment the merge made, which LOSAT does not support")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3074-3094
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4334-4335
/// The exception at which NCBI's sorts of outfmt 0 (`-sorthits`, `-sorthsps` above 0, before the
/// description table) stop a query's report whose hit list (`order`, the subjects' hits in
/// `grouped`) holds an HSP with a row whose range they cannot take (`seen_row_range`: empty rows,
/// a row that starts with a gap); `remaps`: `-subject`, whose Seq-loc mapper gives an HSP of length
/// 0 a query row of one nucleotide in a subject with rows of letters (`mapper_rewrites`; the rows
/// of a subject of empty rows only stay as `-db`'s). `std::list::sort` compares every element of a
/// list of two or more, so a comparator that reads an HSP's ranges reaches it:
/// - the subjects by percent identity (`-sorthits 3`: `GetSeqAlignSetCalcPercentIdent` makes a
///   Dense-seg of every HSP, `GetAlignmentLength`): `-subject`'s mapped Std-seg throws (801), the
///   raw empty rows of `-db` give a length of 0;
/// - the subjects by query coverage (`-sorthits 4`: `GetMasterCoverage`): the query row (`-db`'s
///   empty one, 227; one that starts with a gap, 186), `-subject`'s nucleotide is not empty;
/// - then each subject's HSPs, a list of two or more: by query start (`-sorthsps 2`,
///   `GetSeqStart` of row 0) the query row as `-sorthits 4`; by percent identity (`-sorthsps 3`)
///   `-subject`'s Dense-seg (801); by subject start (`-sorthsps 4`, `GetSeqStart` of row 1) the
///   subject row (the empty one of both, 227; one that starts with a gap, 186).
///
/// The scores' sorts (`-sorthits 1` and `2`, `-sorthsps 1`) read no range. Probes: survey set K
/// (`X/SURVEY_X2g_formats.md` 6), and line PS item PS12d's (`PR/ps12d/scripts/gcmp.sh`).
fn sort_stop(
    sort: super::hit_sort::ReportSort,
    remaps: bool,
    order: &[HitKey],
    grouped: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
) -> Option<EmptyRowsStop> {
    // Whether the subject holds an HSP with empty rows that the mapper rewrote: its Dense-seg
    // throws.
    let mapped_empty = |oid: &HitKey| {
        let hits = &grouped[oid];
        hits.iter().any(|hit| hit.rows_empty()) && mapper_rewrites(remaps, hits)
    };
    if order.len() >= 2 {
        match sort.hits {
            Some(3) if order.iter().any(mapped_empty) => return Some(EmptyRowsStop::StdSegLengths),
            Some(4) => {
                if let Some(error) = read_row_range(remaps, order.iter(), grouped, AlignRow::Query)
                {
                    return Some(EmptyRowsStop::RowRange(error));
                }
            }
            _ => {}
        }
    }
    let listed = || order.iter().filter(|oid| grouped[*oid].len() >= 2);
    let row = match sort.hsps {
        Some(2) => AlignRow::Query,
        Some(3) if listed().any(mapped_empty) => return Some(EmptyRowsStop::StdSegLengths),
        Some(4) => AlignRow::Subject,
        _ => return None,
    };
    read_row_range(remaps, listed(), grouped, row).map(EmptyRowsStop::RowRange)
}

/// Whether `-subject`'s Seq-loc mapper (`remaps`) rewrote the empty rows of the subject whose
/// hits are `hits` (`serial::seqalign::mapper_rewrites_empty_rows`, whose frames make an empty
/// query row one nucleotide, `x_GetDstStd`, seq_align_mapper_base.cpp:1419-1446); otherwise they
/// stay as `-db`'s.
fn mapper_rewrites(remaps: bool, hits: &[&PairwiseHit]) -> bool {
    super::serial::seqalign::mapper_rewrites_empty_rows(
        remaps,
        hits.iter().map(|hit| hit.rows_empty()),
    )
}

impl std::fmt::Display for EmptyRowsStop {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for EmptyRowsStop {}

impl From<Hit> for PairwiseHit {
    fn from(hit: Hit) -> Self {
        let positives = hit.num_positives;
        let gaps = hit.gap_letters();
        let seqalign_num_ident = hit.num_ident;
        Self {
            hit,
            query_seq: None,
            subject_seq: None,
            query_frame: None,
            subject_frame: None,
            positives: Some(positives),
            gaps: Some(gaps),
            subject_length: None,
            subject_title: None,
            comp_adjust_method: None,
            sum_n: None,
            subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
            query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
            query_case: Default::default(),
            seqalign_num_ident: seqalign_num_ident as i64,
            edge: PairwiseEdge::Normal,
        }
    }
}

/// NCBI BLASTP pairwise per-query ancillary data.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:72-115
#[derive(Debug, Clone)]
pub struct BlastpPairwiseQuery {
    /// BLASTX's `Query=` text (the others read their queries' title bytes by query index).
    pub query_name: Vec<u8>,
    pub query_length: usize,
    pub ungapped_karlin: KarlinParams,
    pub effective_search_space: i64,
    /// Whether the query's Karlin-Altschul parameters could be computed (`is_valid`).
    pub valid: bool,
    /// Whether every query of the query's batch is invalid, so NCBI did not search the
    /// batch (local_blast.cpp:177-207: -1 parameters and no Seq-align set).
    pub batch_skipped: bool,
}

impl BlastpPairwiseQuery {
    /// The footer's values of the query: `report_ancillary` where the caller has the object's
    /// footer whole (blast_formatter's of an archive, `Ancillary::of_archive`), else the search's
    /// of its blocks, the report's gapped block `gapped_karlin` and Gumbel block `gumbel`, in a
    /// gapped search where `gapped`.
    fn footer(
        &self,
        report_ancillary: Option<&Ancillary>,
        gapped_karlin: KarlinParams,
        gumbel: Option<BlastGumbelBlk>,
        gapped: bool,
    ) -> Ancillary {
        report_ancillary.copied().unwrap_or_else(|| {
            Ancillary::of_search(
                Some((self.ungapped_karlin, gapped_karlin)),
                gumbel,
                gapped,
                self.effective_search_space,
            )
        })
    }
}

/// NCBI BLASTP pairwise run-level footer/header data.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2248-2285
#[derive(Debug, Clone)]
pub struct BlastpPairwiseReport {
    pub version: String,
    pub database_name: Vec<u8>,
    /// The `Database:` lines' counts of a FASTA subject set (its records and letters), NCBI's
    /// `Int8` (`tot_num_seqs`, `tot_length`); a `-db` search prints `PairwiseDatabase` and keeps
    /// its sums here (an alias file's `LENGTH` can pass 2^32 on a 32-bit target).
    pub database_num_sequences: i64,
    pub database_total_letters: i64,
    /// `options.GetMatrixName()`; `None` where NCBI's options name no matrix (a null `const
    /// char*`: an RPS search that set up no query batch, `write_matrix_line`).
    pub matrix_name: Option<String>,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `GetWordThreshold()`, a double.
    pub word_threshold: f64,
    pub window_size: i32,
    pub gapped_karlin: KarlinParams,
    /// None with `-searchsp` (`PrintKAParameters` without `gbp`).
    pub gumbel: Option<BlastGumbelBlk>,
    /// The options' gapped mode: an ungapped search's footers print the ungapped Karlin block
    /// only and its epilog no `Gap Penalties` line (`gapped_karlin` is then unused).
    pub gapped: bool,
    /// NCBI's `m_ShowLinkedSetSize` (sum statistics in an ungapped search): the description
    /// table's `N` column.
    pub show_linked_set_size: bool,
    /// Subjects in the description table and with alignments, per query (NCBI's
    /// `m_NumDescriptions` and `m_NumAlignments`).
    pub num_descriptions: usize,
    pub num_alignments: usize,
    /// The footer's values where the caller has them whole for the report (`blast_formatter`'s of
    /// an archive, `Ancillary::of_archive`); `None` for the search programs, which compute each
    /// query's footer from its own Karlin-Altschul fields (`BlastpPairwiseQuery::footer`). Kept on
    /// the run-level report (boxed) rather than per query so search query vectors pay zero bytes.
    pub ancillary: Option<Box<Ancillary>>,
}

/// One database of a `-db` list as the reports show it (NCBI's `SDbInfo` of a BLAST
/// database, `seqdb::NameRecord`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:385-391
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DatabaseInfo {
    /// `definition`: the title of the database, or its name for an empty title.
    pub definition: Vec<u8>,
    /// `date`.
    pub date: String,
    /// `number_seqs`: NCBI's `int` of `GetNumSeqs` (negative for an alias file's negative
    /// `NSEQ`, or one of 2^31 or more).
    pub num_sequences: i32,
    /// `total_length`: NCBI's `Int8` of `GetTotalLength` (negative for an alias file's `LENGTH`
    /// of 2^63 or more).
    pub total_letters: i64,
    /// `filt_algorithm_name`: the database masking's algorithm (`Masked using:`), empty for a
    /// search without it.
    pub filt_algorithm_name: String,
    /// `filt_algorithm_options`: its options, empty for its defaults.
    pub filt_algorithm_options: String,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:511-523
/// The database of a `-db` search as the pairwise report shows it: one `DatabaseInfo` per
/// name of the list (NCBI's `m_DbInfo`), and the values that the `Database:` line of the
/// prolog, the database counts of XML and JSON and the title of the Seq-annot formats take
/// of them all. A search of a FASTA subject set has none: its `Database:` lines are
/// `BlastpPairwiseReport::database_name` with a period, and its date is `Unknown`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PairwiseDatabase {
    /// The definitions of the databases joined with `"; "`.
    pub definition: Vec<u8>,
    /// The sum of their numbers of sequences, NCBI's `Int8` (`tot_num_seqs`).
    pub num_sequences: i64,
    /// The sum of their total lengths, NCBI's `Int8` (`tot_length`). A sum that overflows the
    /// `Int8` (`total_letters_overflow`) is refused where NCBI's formatter would sum it
    /// (`common::database::report_sum_refusal`).
    pub total_letters: i64,
    /// Whether the sum of the total lengths passes NCBI's `Int8` (a signed overflow).
    pub total_letters_overflow: bool,
    /// The databases in the order of the list, a name given twice twice: the blocks of the
    /// epilog.
    pub databases: Vec<DatabaseInfo>,
    /// deltablast `-show_domain_hits`: the domain database (`-rpsdb`, NCBI's `m_DomainDbInfo`),
    /// whose report the prolog and the epilog show before this one's
    /// (`write_blast_database_header`, `write_final_database_block`); `None` elsewhere.
    pub domain: Option<Arc<PairwiseDatabase>>,
    /// The lines that the opening of each name of the list writes to NCBI's standard error stream
    /// (`seqdb::NameRecord::open_cerr`, in the order of the list): BLAST XML's report data of
    /// each query reads the names again and writes them again (`XmlRun::db_lines`).
    pub reopen_cerr: Vec<Vec<u8>>,
}

impl PairwiseDatabase {
    /// The report's database for the databases `databases` of the list.
    pub fn new(databases: Vec<DatabaseInfo>) -> Self {
        let mut definition = Vec::new();
        for (at, database) in databases.iter().enumerate() {
            if at > 0 {
                definition.extend_from_slice(b"; ");
            }
            definition.extend_from_slice(&database.definition);
        }
        Self {
            definition,
            num_sequences: databases
                .iter()
                .map(|database| i64::from(database.num_sequences))
                .fold(0, i64::wrapping_add),
            total_letters: databases
                .iter()
                .map(|database| database.total_letters)
                .fold(0, i64::wrapping_add),
            total_letters_overflow: databases
                .iter()
                .try_fold(0i64, |sum, database| {
                    sum.checked_add(database.total_letters)
                })
                .is_none(),
            databases,
            domain: None,
            reopen_cerr: Vec::new(),
        }
    }
}

// =============================================================================
// Pairwise Output Writers
// =============================================================================

/// Write database/subject information header
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp
///
/// Format:
/// ```text
/// >subject_id subject_description
/// Length=XXXX
/// ```
pub fn write_subject_header<W: Write>(
    writer: &mut W,
    subject_id: &[u8],
    subject_title: Option<&[u8]>,
    subject_length: Option<usize>,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2385-2388,2461-2471,340-359
    // `s_WrapOutputLine` counts and writes bytes (`str[i]`, `isspace` of `str[i]` cast to
    // `unsigned char`), so a line can end inside a UTF-8 sequence.
    let mut title = subject_id.to_vec();
    if let Some(subject_title) = subject_title.filter(|title| !title.is_empty()) {
        title.push(b' ');
        title.extend_from_slice(subject_title);
    }
    writer.write_all(b"> ")?;
    write_wrapped(writer, &title)?;
    writeln!(writer)?;

    // Length line
    if let Some(len) = subject_length {
        writeln!(writer, "Length={}", len)?;
    }

    writeln!(writer)?;
    Ok(())
}

/// The alignments of one subject in outfmt 0: NCBI's `x_DisplayAlnvecInfo` for each HSP,
/// the first one with the subject's heading (`GenerateDefline` of its title with flags 0,
/// `defline.rs`). `write_hsp` writes the rest of one call (the score lines, the alignment
/// and what follows it) of an HSP and its index in the report's hits (`HspIndex`). `probe`
/// marks the heading and each HSP without changing the written bytes.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3613-3632
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
/// Where `GenerateDefline` throws (a title whose encoding NCBI cannot guess,
/// `UnknownEncoding`), NCBI catches the exception for that HSP and writes one line in its
/// place. `previousId` is not set then, so the next HSP of the subject tries the heading
/// again: every HSP of the subject gets the line. `GetSeqIdString` of the local ID
/// `lcl|Subject_N` is `Subject_N`, N being the subject's position in the input, which is
/// `s_idx + 1` (every subject record keeps its index). The probe gets an empty heading.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// The alignments of the HSPs `part` of the hit's (`hits`, `hsp_indices`; the heading with the
/// first); the parts of `0..hits.len()` in order write its bytes (`x_pairwise_par`'s pieces). The
/// heading of each subject is `heading_of` of its index (a `-subject` record's, as above, or a
/// database sequence's, `write_database_subject_heading`). Each HSP tries the heading of its own
/// subject unless its Seq-align id `Match`es that of the HSP shown last (`display`, NCBI's
/// display as the HSPs before `part` leave it, and whether two HSPs' ids `Match`;
/// `x_pairwise_par::AlignmentDisplay`, the one owner of the headings): so in a hit of subjects
/// whose ids `Match` (`QuerySections::joins`), the HSPs of another subject after a heading that
/// throws try that subject's heading, which may be made; one that would be shown without a heading
/// and whose load throws is NCBI's line alone; and one whose id does not `Match` that of the HSP
/// shown last, the one between them not shown, has a second heading in the hit.
/// An HSP skipped before the display (`PairwiseHit::skips_pairwise_hsp`: BLASTN class N
/// `QueryLeftOfRecord`, TBLASTN `NullbSkipTranslate`, or `blast_formatter`'s `NullbSkipTranslate`
/// where `GetAlnScores` throws or the row cannot be translated; showalign.cpp:3956-3981) tries
/// none and writes NCBI's line (`write_hsp_skipped`). `probe` marks the heading of each subject
/// tried (an empty one where it or the load throws), not the same subject's tries again; an empty
/// one for the HSPs that try none, unless the one marked last is such or their subject's; and where
/// an HSP is shown without a heading and the heading marked last is not known to be the one above
/// it (the first of a hit, or after a throw), the heading of the HSP shown last again
/// (`FormatObserver::subject_begin`).
///
/// With `-html` (`html`: the report's data and where its headings' posts are kept) the
/// heading is `>`, the link of `lcl|Subject_N` (the registry's `[LOCAL_ID] TOOL_URL`, if any) and
/// `</a>` after one, `<a name=Subject_N></a>`, a space and the HTML-encoded title wrapped
/// (`HtmlHeading::unparsed_start`; the link precedes the title, `x_FillAlnDispParams` with the
/// Bioseq's handle), and where the registry throws NCBI's line is written in place of each
/// alignment too (`HtmlHeading::skips`). Each try is made with its subject and its rank (NCBI's
/// `m_cur_align`, one more for each heading started before it), and the reads of the registries
/// that its links make are written at `place` before it (`place_heading_posts`).
#[allow(clippy::too_many_arguments)]
fn write_subject_alignments_part<'h, W: Write>(
    writer: &mut W,
    mut probe: Option<&mut FormatProbe<'_>>,
    heading_of: &dyn Fn(u32) -> SubjectHeading<'h>,
    protein: bool,
    (parsed, oids): (ParsedSubjects<'_>, Option<&[u32]>),
    align_ids: AlignIds<'_>,
    (hits, hsp_indices): (&[&PairwiseHit], &[HspIndex]),
    part: std::ops::Range<usize>,
    html: Option<(&super::html_ids::HtmlReport, &HeadingPosts)>,
    (display, same_ids): (
        &mut super::x_pairwise_par::AlignmentDisplay<HspOfSubject>,
        impl Fn(HspOfSubject, HspOfSubject) -> bool,
    ),
    place: super::query_warnings::ReportHook<'_, '_, W>,
    mut write_hsp: impl FnMut(&mut W, &PairwiseHit, HspIndex) -> io::Result<()>,
) -> io::Result<()> {
    use super::x_pairwise_par::HeadingStarts;
    /// The heading that `probe` marked last.
    #[derive(PartialEq)]
    enum Marked {
        /// That of a hit before.
        Earlier,
        /// The one above the HSP shown last.
        Above,
        /// The empty one of this subject, which cannot be shown.
        Empty(u32),
        /// The empty one of HSPs skipped before their heading.
        Skipped,
    }
    let html_throws = html.is_some_and(|(report, _)| report.links.registry.throws());
    // The subject that the display loaded last (the hit's first at the start of its alignments,
    // `x_pairwise_par::alignment_start`).
    let mut loaded = hits[..part.start]
        .iter()
        .rev()
        .find(|hit| !hit.skips_pairwise_hsp())
        .or(hits.first())
        .map(|hit| hit.hit.s_idx);
    // The subject whose load was asked last, and the Seq-id text of its line where that throws.
    let mut thrown: Option<(u32, Option<&[u8]>)> = None;
    let mut marked = Marked::Earlier;
    for (&hit, &hsp_index) in hits[part.clone()].iter().zip(&hsp_indices[part]) {
        let s_idx = hit.hit.s_idx;
        if hit.skips_pairwise_hsp() {
            if let Some(probe) = probe.as_mut() {
                writer.flush()?;
                if marked != Marked::Skipped && marked != Marked::Empty(s_idx) {
                    probe.subject_begin(hsp_index);
                    probe.subject_end(hsp_index);
                    marked = Marked::Skipped;
                }
                probe.begin(hsp_index);
            }
            write_hsp_skipped(writer, (align_ids, (parsed, oids)), (hit, hsp_index))?;
            if let Some(probe) = probe.as_mut() {
                writer.flush()?;
                probe.end(hsp_index);
            }
            continue;
        }
        // Another subject of the hit loads at its own alignment.
        if loaded.replace(s_idx) != Some(s_idx) {
            place.load(s_idx, writer)?;
        }
        let hsp = (s_idx, hsp_index);
        let continues = display.continues(hsp, &same_ids);
        let (skipped, starts) = if continues {
            // Where the load throws, NCBI's `catch` writes its line in place of the alignment too.
            let id = match thrown {
                Some((asked, id)) if asked == s_idx => id,
                _ => {
                    let id = match heading_of(s_idx) {
                        SubjectHeading::Database(DatabaseHeading::Skipped(id)) => Some(id),
                        _ => None,
                    };
                    thrown.insert((s_idx, id)).1
                }
            };
            let (above, mark) = match id {
                None => (
                    display.shown_last().map_or(hsp_index, |last| last.1),
                    Marked::Above,
                ),
                Some(_) => (hsp_index, Marked::Empty(s_idx)),
            };
            if marked != mark {
                if let Some(probe) = probe.as_mut() {
                    writer.flush()?;
                    probe.subject_begin(above);
                    probe.subject_end(above);
                }
                marked = mark;
            }
            match id {
                None => (None, HeadingStarts::Once),
                Some(id) => (Some(id.to_vec()), HeadingStarts::Never),
            }
        } else {
            let heading = heading_of(s_idx);
            let marks = marked != Marked::Empty(s_idx);
            if let Some(probe) = probe.as_mut().filter(|_| marks) {
                writer.flush()?;
                probe.subject_begin(hsp_index);
            }
            let html = html.map(|(report, posts)| HtmlHeading {
                report,
                s_idx,
                rank: display.rank(),
                posts,
            });
            let skipped = heading.write_heading(
                writer,
                protein,
                hit.subject_length,
                html,
                parsed,
                s_idx,
                &mut *place,
            )?;
            if let Some(probe) = probe.as_mut().filter(|_| marks) {
                writer.flush()?;
                probe.subject_end(hsp_index);
            }
            marked = match skipped {
                None => Marked::Above,
                Some(_) => Marked::Empty(s_idx),
            };
            let starts = match skipped {
                None => {
                    thrown = Some((s_idx, None));
                    HeadingStarts::Once
                }
                Some(_) => match heading.starts(protein, html_throws) {
                    HeadingStarts::Never => HeadingStarts::Never,
                    _ => HeadingStarts::EachAlignment,
                },
            };
            (skipped, starts)
        };
        display.take(hsp, continues, starts);
        if let Some(probe) = probe.as_mut() {
            writer.flush()?;
            probe.begin(hsp_index);
        }
        match &skipped {
            None => write_hsp(writer, hit, hsp_index)?,
            Some(id) => write_skipped_alignment(writer, (align_ids, hsp_index), id)?,
        }
        if let Some(probe) = probe.as_mut() {
            writer.flush()?;
            probe.end(hsp_index);
        }
    }
    Ok(())
}

/// Writes at `place` the reads of NCBI's formatter registries that the heading links of `html`
/// made (`HtmlHeading::take_posts`, `ReportPlace::Html`), before the heading's bytes or NCBI's
/// line in place of its alignment.
fn place_heading_posts<W: Write>(
    html: HtmlHeading<'_>,
    writer: &mut W,
    place: super::query_warnings::ReportHook<'_, '_, W>,
) -> io::Result<()> {
    for post in html.take_posts() {
        place.at(super::query_warnings::ReportPlace::Html(post), writer)?;
    }
    Ok(())
}

/// HTML heading lines of a `-subject` record without parsed Seq-ids or of a record shown by its
/// title (`titled_record`, whose own id the heading's link and anchor take), or the Seq-id text of
/// NCBI's `alignment skipped` line when the heading's title or HTML link throws.
fn record_html_lines(
    heading: &RecordHeading<'_>,
    html: HtmlHeading<'_>,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> io::Result<Result<Vec<u8>, Vec<u8>>> {
    if matches!(heading, Ok(None)) {
        return Ok(Ok(Vec::new()));
    }
    let shown =
        titled_record(parsed, s_idx).map(crate::report::db_subject::ParsedSubject::alignment_id);
    let mut lines = Vec::new();
    if let Err(error) = html.unparsed_start(shown, &mut lines) {
        return HtmlHeading::skips(error, || html.unparsed_skipped_id(shown)).map(Err);
    }
    Ok(match heading {
        Ok(heading) => {
            let title = heading.as_deref().unwrap_or_default();
            super::db_subject::wrap_title(&super::html::html_encode(title), &mut lines);
            lines.push(b'\n');
            Ok(lines)
        }
        Err(super::defline::UnknownEncoding) => Err(subject_skipped_id(parsed, None, s_idx)),
    })
}

/// The title in the alignment heading of a `-subject` record (`RecordTitle::heading`).
type RecordHeading<'a> = Result<Option<Cow<'a, [u8]>>, super::defline::UnknownEncoding>;

/// Writes the heading of a `-subject` record titled `title`, or the length alone for a record
/// whose line the hit's list leaves out (`None`).
fn write_record_heading<W: Write>(
    writer: &mut W,
    title: Option<&[u8]>,
    length: Option<usize>,
) -> io::Result<()> {
    match title {
        Some(title) => write_subject_header(writer, title, None, length),
        None => write_heading_lines(writer, &[], length),
    }
}

type ParsedSubjects<'a> = &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>];

/// The alignment heading of one subject of a report: a database sequence's or a `-subject`
/// record's with parsed Seq-ids (`DatabaseHeading`), or a `-subject` record's without them, with
/// its title (`write_subject_alignments_part`).
#[derive(Clone, Copy)]
enum SubjectHeading<'a> {
    Database(DatabaseHeading<'a>),
    Record(RecordTitle<'a>),
}

/// The title of a `-subject` record without parsed Seq-ids: its FASTA title (`title`), or for a
/// Bioseq of a BLAST archive's request the titles that NCBI generates of the whole Bioseq
/// (`bioseq`, `ParsedSubject::bioseq_titles`: its source, its own descriptors).
#[derive(Clone, Copy)]
struct RecordTitle<'a> {
    title: &'a [u8],
    bioseq: Option<&'a super::defline::BioseqTitles>,
    /// Whether the alignment heading has the record's line
    /// (`ParsedSubject::heading_shown`).
    headed: bool,
}

impl<'a> RecordTitle<'a> {
    /// The record of subject `s_idx` with the title `title`, and its Bioseq's titles where its
    /// parsed record (`parsed`) has them.
    fn of(title: &'a [u8], parsed: ParsedSubjects<'a>, s_idx: u32) -> Self {
        Self::of_record(title, parsed.get(s_idx as usize).and_then(Option::as_deref))
    }

    /// [`Self::of`] of the parsed record `record` in the subject's place (`None`: it has none).
    fn of_record(
        title: &'a [u8],
        record: Option<&'a crate::report::db_subject::ParsedSubject>,
    ) -> Self {
        RecordTitle {
            title,
            bioseq: record.and_then(crate::report::db_subject::ParsedSubject::bioseq_titles),
            headed: record
                .filter(|record| record.shown_as_record())
                .is_none_or(|record| record.heading_shown(true)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498
    /// `GenerateDefline` of the record: for the alignment heading (`leave_prefix_suffix` false,
    /// flags 0) or for the description table (true, `fLeavePrefixSuffix`), a FASTA title's with
    /// the facts of its source `facts`; a Bioseq's titles are borrowed.
    fn defline(
        self,
        protein: bool,
        leave_prefix_suffix: bool,
        facts: &super::defline::BioseqFacts,
    ) -> Result<Cow<'a, [u8]>, super::defline::UnknownEncoding> {
        match self.bioseq {
            Some(titles) => titles
                .title(leave_prefix_suffix)
                .map(|title| Cow::Borrowed(title.text)),
            None => super::defline::generate_bioseq_defline(
                self.title,
                protein,
                leave_prefix_suffix,
                facts,
            )
            .map(|defline| Cow::Owned(defline.text)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2192-2206
    /// The record's title in its alignment heading; `None` where the hit's list leaves the line
    /// out, whose title and link NCBI then does not make.
    fn heading(self, protein: bool) -> RecordHeading<'a> {
        if !self.headed {
            return Ok(None);
        }
        self.defline(protein, false, &super::defline::BioseqFacts::default())
            .map(Some)
    }
}

impl SubjectHeading<'_> {
    /// What the subject's heading does where NCBI tries it (`HeadingStarts`): none starts where its
    /// load throws (`DatabaseHeading::Skipped`), one for each alignment where the heading's title
    /// cannot be made or where the `-html` registry's read throws (`html_throws`: each heading's
    /// id links read it, `html_ids::id_url`; NCBI's line in place of each alignment), else one.
    fn starts(self, protein: bool, html_throws: bool) -> super::x_pairwise_par::HeadingStarts {
        use super::x_pairwise_par::HeadingStarts;
        // A heading without a line makes neither a title nor a link.
        let links = || match self {
            SubjectHeading::Record(record) => record.headed,
            SubjectHeading::Database(DatabaseHeading::Parsed(subject, every_line)) => {
                subject.heading_shown(every_line)
            }
            SubjectHeading::Database(_) => true,
        };
        let throws = match self {
            SubjectHeading::Database(DatabaseHeading::Skipped(_)) => return HeadingStarts::Never,
            _ if html_throws && links() => true,
            SubjectHeading::Database(heading) => heading.skipped_id(protein).is_some(),
            SubjectHeading::Record(record) => record.heading(protein).is_err(),
        };
        if throws {
            HeadingStarts::EachAlignment
        } else {
            HeadingStarts::Once
        }
    }

    /// Writes the subject heading (`Database` or `Record`), returning `Some(id)` when the
    /// heading itself throws and each alignment is skipped instead.
    #[allow(clippy::too_many_arguments)]
    fn write_heading<W: Write>(
        self,
        writer: &mut W,
        protein: bool,
        subject_length: Option<usize>,
        html: Option<HtmlHeading<'_>>,
        parsed: ParsedSubjects<'_>,
        s_idx: u32,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<Option<Vec<u8>>> {
        match self {
            SubjectHeading::Database(db_heading) => write_database_subject_heading(
                writer,
                db_heading,
                protein,
                (s_idx, subject_length),
                html,
                place,
            ),
            SubjectHeading::Record(record) => {
                let defline = record.heading(protein);
                match html {
                    Some(html) => {
                        let attempted = record_html_lines(&defline, html, parsed, s_idx);
                        place_heading_posts(html, writer, place)?;
                        match attempted? {
                            Ok(lines) => {
                                write_heading_lines(writer, &lines, subject_length)?;
                                Ok(None)
                            }
                            Err(id) => Ok(Some(id)),
                        }
                    }
                    None => match defline {
                        Ok(defline) => {
                            write_record_heading(writer, defline.as_deref(), subject_length)?;
                            Ok(None)
                        }
                        Err(super::defline::UnknownEncoding) => {
                            Ok(Some(subject_skipped_id(parsed, None, s_idx)))
                        }
                    },
                }
            }
        }
    }
}

/// The heading of subject `s_idx`, one that hit `key` of `group` shows (its title,
/// `QueryGroup::subject_title`), in a report whose subjects' parsed Seq-ids are `parsed` (by
/// subject index), with the records `found` in the places of some for the group's query
/// (`FoundRecords::record_in`, for each subject asked: the rank of a heading counts the headings
/// of every hit before it, `QueryGroup::display_before`): the definition lines of one with them
/// (`DatabaseHeading::loaded` with `gapped`, `Skipped` where its load throws: `thrown` of the
/// subject, `QuerySections::thrown`), else a database sequence's stored title (`database`, the
/// sources `sources`) or a `-subject` record's title; a record shown as one (`titled_record`: a
/// found query's, under `-subject` or `-db`) by its own title.
fn group_heading<'g>(
    group: &'g super::x_pairwise_par::QueryGroup<'_>,
    (parsed, found): (ParsedSubjects<'g>, FoundRecords<'g>),
    sources: &'g [super::defline::SourceTaxname],
    database: bool,
    gapped: bool,
    thrown: impl FnOnce(u32) -> bool,
    (key, s_idx): (HitKey, u32),
) -> SubjectHeading<'g> {
    let title = group.subject_title(key, s_idx);
    match found.record_in(parsed, group, s_idx) {
        Some(subject) => SubjectHeading::of_parsed(subject, gapped, || {
            (group.shows_several(key, s_idx), thrown(s_idx))
        }),
        None if database => {
            SubjectHeading::Database(DatabaseHeading::Title(title, stored_source(sources, s_idx)))
        }
        None => SubjectHeading::Record(RecordTitle::of_record(title, None)),
    }
}

impl<'a> SubjectHeading<'a> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2308-2310, 2368-2377
    /// The heading of a subject with the parsed record `subject` (`group_heading`): a record shown
    /// as one (`ParsedSubject::shown_as_record`, `titled_record`) whose Bioseq holds no binary
    /// definition lines (`ParsedSubject::heading_of_bioseq`) by its first title and its Bioseq's
    /// titles (`RecordTitle::of`), else its definition lines (`DatabaseHeading::loaded` in a
    /// search that is `gapped` or not, with `loaded`: whether its hit shows several of its
    /// HSPs and whether its load throws, asked only there): `x_PrintDefLine` writes the label of a
    /// `lcl|Subject_N` that holds them before the title (`ParsedSubject::heading`).
    fn of_parsed(
        subject: &'a crate::report::db_subject::ParsedSubject,
        gapped: bool,
        loaded: impl FnOnce() -> (bool, bool),
    ) -> Self {
        if subject.shown_as_record() && subject.heading_of_bioseq() {
            return SubjectHeading::Record(RecordTitle::of_record(
                subject.first_title(),
                Some(subject),
            ));
        }
        let (several, thrown) = loaded();
        SubjectHeading::Database(DatabaseHeading::loaded(subject, gapped, several, thrown))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2302
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// How many headings NCBI's display starts for a subject with the parsed record `subject` whose
/// load does not throw (a query Bioseq or `-subject` Bioseq of a BLAST archive's request), as the
/// writer's heading of it says (`SubjectHeading::of_parsed`, `SubjectHeading::starts`):
/// `EachAlignment` where its title cannot be made, so that the next Seq-align of its hit tries a
/// heading again (`x_pairwise_par::AlignmentDisplay`), after `x_PrintDefLine` extracted the
/// subject's definition lines. Asked by `blast_formatter`'s plan of the Bioseqs whose definition
/// lines the display extracts (`pairwise::note_shown_subjects_read`), with one HSP in a gapped
/// search: the HSPs of an ungapped one (`DatabaseHeading::parsed`'s `every_line`) choose among
/// several definition lines, which only a Bioseq that holds binary ones has, whose first try
/// extracts them.
pub(crate) fn parsed_heading_starts(
    subject: &crate::report::db_subject::ParsedSubject,
    protein: bool,
    html_throws: bool,
) -> super::x_pairwise_par::HeadingStarts {
    SubjectHeading::of_parsed(subject, true, || (false, false)).starts(protein, html_throws)
}

/// The alignments of the HSPs `part` of hit `key` of `group` (`write_subject_alignments_part`),
/// each by `write_hsp`, with the headings that they have: `heading_of(key, s_idx)` of an HSP's own
/// subject `s_idx` (a database heading or a `-subject` record's; `records`: the `-subject`
/// records' parsed Seq-ids). `display`: NCBI's display before the part and the report's
/// `QuerySections::rejoins`, by which a search compares the ids of two HSPs
/// (`SortReread::same_ids`). Where the part does not know the display (`DisplayAt::Hit`), the HSPs
/// before it say it (`QueryGroup::display_before` with `heading_of`), all of them for the rank of
/// a heading of `-html` (`config.html`, the report's links).
#[allow(clippy::too_many_arguments)]
fn write_subject_part<'h, W: Write>(
    writer: &mut W,
    probe: Option<&mut FormatProbe<'_>>,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    key: HitKey,
    part: std::ops::Range<usize>,
    protein: bool,
    config: &PairwiseConfig,
    records: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    oids: Option<&[u32]>,
    heading_of: impl Fn(HitKey, u32) -> SubjectHeading<'h>,
    (display, rejoins): (&mut DisplayAt, impl Fn(u32, u32) -> bool),
    place: super::query_warnings::ReportHook<'_, '_, W>,
    write_hsp: impl FnMut(&mut W, &PairwiseHit, HspIndex) -> io::Result<()>,
) -> io::Result<()> {
    let reread = config.reread();
    let same_ids = |shown, next| reread.same_ids(shown, next, &rejoins);
    let display = display.known(|position| {
        group.display_before(
            (position, part.start),
            config.html.is_some(),
            same_ids,
            |hit, s_idx| heading_of(hit, s_idx).starts(protein, config.html_registry_throws()),
        )
    });
    let posts = HeadingPosts::default();
    write_subject_alignments_part(
        writer,
        probe,
        &|s_idx| heading_of(key, s_idx),
        protein,
        (records, oids),
        config.align_ids(),
        (&group.subject_hits[&key], &group.subject_hit_indices[&key]),
        part,
        config.html.as_ref().map(|report| (report, &posts)),
        (display, same_ids),
        place,
        write_hsp,
    )
}

/// One subject's alignments in a BLASTP, PSIBLAST, or PHI-BLAST pairwise report
/// (`BlastpSections::subject`, `psiblast_round::RoundSections::subject`, and
/// `psiblast_round::RoundSections::phi_subject`): an unreadable query's skipped lines, or the
/// subject's heading (`group_heading`) and HSPs (`write_hsp_info` + `write_decorated_alignment`).
/// The subjects' parsed records come with those of the queries that write another in their places
/// (`FoundRecords`). `oids`: the OIDs of a database's subjects by subject index, which name a
/// sequence without parsed Seq-ids in NCBI's line in place of one of its alignments
/// (`BL_ORD_ID:<oid>`, `subject_skipped_id`; `BlastxDatabaseSubjects`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1557,2142-2189
#[allow(clippy::too_many_arguments)]
fn write_blastp_subject_part<W: crate::report::ostream::ReportWrite, D: RowDecoration>(
    writer: &mut W,
    probe: Option<&mut FormatProbe<'_>>,
    config: &PairwiseConfig,
    database: bool,
    (parsed_subjects, found): (ParsedSubjects<'_>, FoundRecords<'_>),
    oids: Option<&[u32]>,
    subject_sources: &[super::defline::SourceTaxname],
    loads: &crate::report::db_subject::HitLoads,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    key: HitKey,
    part: std::ops::Range<usize>,
    row_masks: HtmlRowMasks<'_>,
    display: (&mut DisplayAt, impl Fn(u32, u32) -> bool),
    place: super::query_warnings::ReportHook<'_, '_, W>,
    decoration: &D,
) -> io::Result<()> {
    let own_parsed = parsed_subjects;
    let parsed = found.parsed_in_hit(own_parsed, group, key);
    let parsed_subjects = &parsed[..];
    if let Some(query) = &config.unreadable_query {
        return query.write_part(
            writer,
            probe,
            true,
            (config.align_ids(), parsed_subjects),
            (&group.subject_hits[&key], &group.subject_hit_indices[&key]),
            part,
            place,
        );
    }
    write_subject_part(
        writer,
        probe,
        group,
        key,
        part,
        true,
        config,
        parsed_subjects,
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1977-1980
        oids,
        |key, s_idx| {
            group_heading(
                group,
                (own_parsed, found),
                subject_sources,
                database,
                true,
                // In the scope of this query's batch (`HitLoads::thrown_in`).
                |subject| group_thrown_load(loads, group, parsed_subjects, subject).is_some(),
                (key, s_idx),
            )
        },
        display,
        place,
        |writer, hit, hsp_index| {
            write_hsp_info(writer, hit, config, false, config.unlettered_of(hsp_index))?;
            write_decorated_alignment(
                writer,
                hit,
                row_masks.of(hsp_index),
                config.unlettered_of(hsp_index),
                config,
                decoration,
            )
        },
    )
}

/// The heading `lines` of a subject (each line ending with a newline), `Length=` when the length
/// is known, and one blank line.
fn write_heading_lines<W: Write>(
    writer: &mut W,
    lines: &[u8],
    length: Option<usize>,
) -> io::Result<()> {
    writer.write_all(lines)?;
    if let Some(length) = length {
        writeln!(writer, "Length={length}")?;
    }
    writeln!(writer)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
/// The Seq-align ids of a query's HSPs that a report holds (`PairwiseConfig::seq_align_ids`):
/// NCBI's line in place of an alignment (`write_skipped_alignment`) names the subject row of
/// that alignment's own Seq-align (`GetSeqIdString`), which in an archive can be another text
/// than its subject's parsed id (`lcl|AB` in a run of `lcl|ab`; `gi|900011` of a database
/// sequence parsed as `gb|AB000011.1|`). None for a search, whose Seq-aligns are made of their
/// subjects' ids.
#[derive(Clone, Copy, Debug)]
pub(crate) struct AlignIds<'a>(&'a [(u32, crate::seqid::ParsedSeqId)]);

impl<'a> AlignIds<'a> {
    /// No ids held (a search's report), for the tests: the report's own come of its
    /// `PairwiseConfig`, whose list is then empty.
    #[cfg(test)]
    pub(crate) const NONE: AlignIds<'static> = AlignIds(&[]);

    /// The Seq-align id of the HSP `hsp` (by index in the query's hits), where held.
    pub(crate) fn of(self, hsp: HspIndex) -> Option<&'a crate::seqid::ParsedSeqId> {
        let after = self.0.partition_point(|&(first, _)| first as usize <= hsp);
        after.checked_sub(1).map(|at| &self.0[at].1)
    }
}

/// NCBI's line in place of the alignment of `hit` (the HSP `hsp_index`), an HSP skipped before
/// the display (`PairwiseHit::skips_pairwise_hsp`): `write_skipped_alignment` with the id of
/// the HSP's own subject (`hit.s_idx`, `subject_skipped_id` of the report's parsed subjects and
/// OIDs) where the report holds no Seq-align id of it (`align_ids`). In a hit of sequences
/// whose ids `Match` (`QuerySections::joins`, `rejoins`) that subject can be another than the
/// heading's above it.
fn write_hsp_skipped<W: Write>(
    writer: &mut W,
    (align_ids, (parsed, oids)): (AlignIds<'_>, (ParsedSubjects<'_>, Option<&[u32]>)),
    (hit, hsp_index): (&PairwiseHit, HspIndex),
) -> io::Result<()> {
    write_skipped_alignment(
        writer,
        (align_ids, hsp_index),
        &subject_skipped_id(parsed, oids, hit.hit.s_idx),
    )
}

/// NCBI's line in place of the alignment of the HSP `hsp` whose heading it cannot make
/// (showalign.cpp:1976-1981, cited at `write_subject_alignments_part`), the one owner of its id:
/// NCBI names the subject row of that alignment's own Seq-align (`CAlnVec::GetSeqId` of row 1,
/// `GetSeqIdString`), so the line names the Seq-align id where the report holds it
/// (`align_ids`), else `id`, the Seq-id text of the HSP's own subject: for an HSP skipped before
/// the display (`write_hsp_skipped`), for one whose try of its own subject's heading throws
/// (`write_subject_alignments_part`, `DatabaseHeading::skipped_id`, `Subject_N` of a `-subject`
/// record), or for every HSP where the query cannot be read (`UnreadableQuery::write_part`).
fn write_skipped_alignment<W: Write>(
    writer: &mut W,
    (align_ids, hsp): (AlignIds<'_>, HspIndex),
    id: &[u8],
) -> io::Result<()> {
    writer.write_all(b"Sequence with id ")?;
    match align_ids.of(hsp) {
        Some(own) => {
            let mut text = Vec::new();
            crate::seqid::label::content(own, false, &mut text);
            writer.write_all(&text)?;
        }
        None => writer.write_all(id)?,
    }
    writer.write_all(b" no longer exists in database...alignment skipped\n")
}

/// The definition lines of a database sequence's alignment heading: the stored title of a
/// sequence without parsed Seq-ids, with the source from which NCBI makes an empty one
/// (`report::defline::SourceTaxname`), or the definition lines of one with them
/// (`ParsedSubject::heading`).
#[derive(Clone, Copy)]
pub enum DatabaseHeading<'a> {
    Title(&'a [u8], &'a super::defline::SourceTaxname),
    /// With whether every definition line is shown (`ParsedSubject::heading`).
    Parsed(&'a crate::report::db_subject::ParsedSubject, bool),
    /// No heading and one line in place of each alignment, whose Seq-id text this is: where the
    /// query cannot be read (`UnreadableQuery`), or the subject's load throws where the alignment
    /// loads it (its batch's prefetch is off, `report::db_subject::HitLoad::Throws`;
    /// `ParsedSubject::skipped_id`).
    Skipped(&'a [u8]),
}

impl<'a> DatabaseHeading<'a> {
    /// The Seq-id text that outfmt 0 writes in place of the subject's alignments (`Sequence with
    /// id <id> no longer exists in database...alignment skipped`, showalign.cpp:1976-1981, quoted
    /// at `ParsedSubject::heading_skipped_id`) where the heading's generated title throws: an empty
    /// stored title made from a name that NCBI cannot decode (`SourceTaxname::undecodable_id`), or
    /// the generated title of a sequence with parsed Seq-ids (`heading_skipped_id`). With `-html`
    /// the heading's id links come first and the registry can throw too (`SubjectHeading::starts`).
    fn skipped_id(self, protein: bool) -> Option<Vec<u8>> {
        match self {
            DatabaseHeading::Title([], source) => source.undecodable_id().map(<[u8]>::to_vec),
            DatabaseHeading::Title(..) => None,
            DatabaseHeading::Parsed(subject, every_line) => {
                subject.heading_skipped_id(protein, every_line)
            }
            DatabaseHeading::Skipped(id) => Some(id.to_vec()),
        }
    }

    /// The `-html` heading's lines (`write_lines`' with links, anchors and HTML-encoded titles),
    /// or the Seq-id text of NCBI's line in place of each alignment: the definition lines of a
    /// sequence with parsed Seq-ids (`ParsedSubject::heading`), else `>`, `<a name=BL_ORD_ID:N></a>`,
    /// a space and the stored title (`HtmlHeading::unparsed_start`; `bp.dp.f0.h`).
    fn html_lines(
        self,
        protein: bool,
        html: HtmlHeading<'_>,
    ) -> io::Result<Result<Vec<u8>, Vec<u8>>> {
        let (title, source) = match self {
            DatabaseHeading::Parsed(subject, every_line) => {
                return subject.heading(protein, every_line, Some(html));
            }
            // The heading is not made (`UnreadableQuery`), so neither are its links.
            DatabaseHeading::Skipped(id) => return Ok(Err(id.to_vec())),
            DatabaseHeading::Title(title, source) => (title, source),
        };
        let mut lines = Vec::new();
        if let Err(error) = html.unparsed_start(None, &mut lines) {
            return HtmlHeading::skips(error, || html.unparsed_skipped_id(None)).map(Err);
        }
        Ok(match stored_heading_title(title, source, protein) {
            Ok(title) => {
                super::db_subject::wrap_title(&super::html::html_encode(&title), &mut lines);
                lines.push(b'\n');
                Ok(lines)
            }
            Err(id) => Err(id.to_vec()),
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:340-359
    /// Writes the definition-line lines of the heading (each ending with a newline; `Length=`
    /// follows): `>` and the stored title wrapped as `s_WrapOutputLine` wraps it, an empty one
    /// made by `GenerateDefline` from the source (`showalign.cpp:2250-2255`), or of a sequence with
    /// parsed Seq-ids the line of each definition line (`ParsedSubject::heading`). Where the title
    /// made for the heading throws it writes nothing and gives the Seq-id text of NCBI's line in
    /// place of each alignment (`skipped_id`). The title is made once.
    /// With `-html` (`html`) the lines are `html_lines`.
    fn write_lines<W: Write>(
        self,
        writer: &mut W,
        protein: bool,
        html: Option<HtmlHeading<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<Option<Vec<u8>>> {
        let lines = match (self, html) {
            (_, Some(html)) => {
                let lines = self.html_lines(protein, html);
                place_heading_posts(html, writer, place)?;
                lines?
            }
            (DatabaseHeading::Parsed(subject, every_line), None) => {
                subject.heading(protein, every_line, None)?
            }
            (DatabaseHeading::Title(title, source), None) => {
                return match stored_heading_title(title, source, protein) {
                    Ok(heading) => {
                        writer.write_all(b">")?;
                        write_wrapped(writer, &heading)?;
                        writer.write_all(b"\n").map(|()| None)
                    }
                    Err(id) => Ok(Some(id.to_vec())),
                };
            }
            (DatabaseHeading::Skipped(id), None) => return Ok(Some(id.to_vec())),
        };
        match lines {
            Ok(lines) => writer.write_all(&lines).map(|()| None),
            Err(id) => Ok(Some(id)),
        }
    }

    /// The heading of a subject with parsed Seq-ids, whose hit shows `several` of its HSPs or
    /// not, in a search that is `gapped` or not (`ParsedSubject::heading`): the subject's own
    /// HSPs, not those of the copies shown in its hit (`QueryGroup::shows_several`), as the
    /// Seq-align of each subject's HSPs is split.
    fn parsed(
        subject: &'a crate::report::db_subject::ParsedSubject,
        gapped: bool,
        several: bool,
    ) -> Self {
        DatabaseHeading::Parsed(subject, !gapped && several)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1952-1981
    /// The heading of a subject with parsed Seq-ids as `parsed` makes it, or `Skipped` with its
    /// Seq-align id where its load throws (`thrown`, `x_pairwise_par::QuerySections::thrown`) or
    /// its scope gets no Bioseq (`ParsedSubject::empty_handle`: the alignment's handle throws
    /// before any heading starts, so that none counts in the ranks of the headings after it).
    fn loaded(
        subject: &'a crate::report::db_subject::ParsedSubject,
        gapped: bool,
        several: bool,
        thrown: bool,
    ) -> Self {
        if thrown || subject.empty_handle() {
            return DatabaseHeading::Skipped(subject.skipped_id());
        }
        Self::parsed(subject, gapped, several)
    }
}

/// `x_pairwise_par::QuerySections::thrown` of a report whose subjects' loads are `loads` and whose
/// subjects with parsed Seq-ids are `parsed`, by subject index: the exception of subject `s_idx`'s
/// load where it throws (`ScopeLoads::thrown`), and whether its Seq-align id is local
/// (`ParsedSubject::alignment_id_is_local`). `loads` is the call's record (`HitLoads::merged`),
/// each report's answer in a call of one query batch (BLASTN's, TBLASTX's and BLASTX's) and in
/// TBLASTN's, whose reports that read loads refuse a found subject whose lookup throws
/// (`FoundWriters::reads_found_loads`); in `group_thrown_load`, the call's record asked first and
/// then the query's report's (`HitLoads::in_report`).
fn thrown_load<'l>(
    loads: crate::report::db_subject::ScopeLoads<'l>,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> Option<(&'l crate::ncbi_exception::NcbiException, bool)> {
    let exception = loads.thrown(s_idx as usize)?;
    Some((exception, alignment_id_local(parsed, s_idx)))
}

/// `thrown_load` in the report of the query of `group` (`HitLoads::thrown_in`), for the writers
/// whose call is of every batch (BLASTP's, psiblast's and deltablast's). A report's throw is a
/// throw of the call (`HitLoads::thrown_in` asks the call's answer first), which is asked here
/// (`thrown_load` of `HitLoads::merged`: its Seq-align id's answer is read only for a subject that
/// throws, and LOSAT/tests/owner_sites.tsv counts no second call of `thrown` here) before the
/// query is read (`group_query`, a lookup of the hits of the group's first subject): a report
/// where no load throws reads it here for no subject (line DBID dlz-thr-f0 fix 3).
fn group_thrown_load<'l>(
    loads: &'l crate::report::db_subject::HitLoads,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> Option<(&'l crate::ncbi_exception::NcbiException, bool)> {
    thrown_load(loads.merged(), parsed, s_idx)?;
    thrown_load(loads.in_report(group_query(group)), parsed, s_idx)
}

/// Whether subject `s_idx` of a report whose subjects with parsed Seq-ids are `parsed` (by subject
/// index) has a local Seq-align id (`ParsedSubject::alignment_id_is_local`; one without parsed
/// Seq-ids has `gnl|BL_ORD_ID|n` or, a `-subject` record, no load to order).
fn alignment_id_local(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> bool {
    parsed
        .get(s_idx as usize)
        .and_then(Option::as_deref)
        .is_some_and(crate::report::db_subject::ParsedSubject::alignment_id_is_local)
}

/// The title of the heading of a database sequence without parsed Seq-ids: its stored `title`, or
/// of an empty one the title that NCBI makes from the Bioseq's `source`
/// (`c++/src/objtools/align_format/showalign.cpp:2250-2255`, cited at
/// `ParsedSubject::generated_title_fetched`; LOSAT refuses a source that it refuses
/// before the report, `StoredTitle::check_shown_source`); `Err` with the Seq-id text of NCBI's
/// line in place of each alignment where that throws (`SourceTaxname::undecodable_id`).
fn stored_heading_title<'t>(
    title: &'t [u8],
    source: &'t super::defline::SourceTaxname,
    protein: bool,
) -> Result<std::borrow::Cow<'t, [u8]>, &'t [u8]> {
    if !title.is_empty() {
        return Ok(title.into());
    }
    if let Some(id) = source.undecodable_id() {
        return Err(id);
    }
    let facts = super::defline::BioseqFacts::of_source(source.name().ok().flatten());
    Ok(
        super::defline::generate_bioseq_defline(title, protein, false, &facts)
            .map(|defline| defline.text)
            .unwrap_or_default()
            .into(),
    )
}

/// The source of the subject `s_idx` without parsed Seq-ids among `sources`, the sources of a
/// report's database sequences by subject index (`algorithm::common::database::keep_source`;
/// empty where none has one).
pub fn stored_source(
    sources: &[super::defline::SourceTaxname],
    s_idx: u32,
) -> &super::defline::SourceTaxname {
    sources
        .get(s_idx as usize)
        .unwrap_or(&super::defline::UNNAMED_SOURCE)
}

/// The heading `heading` of database sequence `s_idx`'s alignments (a `-db` search's subject,
/// `SubjectHeading::Database`, written by `write_subject_alignments_part` before the first HSP
/// shown): its definition-line lines (`DatabaseHeading::write_lines`), then `Length=` when the
/// length (`length`) is known, and one blank line; or nothing, and the Seq-id text of NCBI's line
/// in place of each alignment, where NCBI cannot make the heading's title. The heading of a
/// sequence that has a BLAST definition line with the id `gnl|BL_ORD_ID|n` is `>` and the stored
/// title (no id and no space), or the title that `GenerateDefline` makes when the stored one is
/// empty, wrapped as every heading.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2249-2254
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2383-2386
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2421-2422
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2461-2479
/// Nothing was written after `>` for a `BL_ORD_ID` id, so `tellp()` is 1 and no space
/// follows it. A stored title is a VisibleString (bytes from ' ' to '~'); the title that
/// `GenerateDefline` makes of an empty one from a name of the taxonomy database that NCBI
/// cannot decode throws, and NCBI's line in place of each alignment is written instead
/// (`DatabaseHeading::skipped_id`). `protein` is the database's molecule type (BLASTP and
/// BLASTN share this heading).
fn write_database_subject_heading<W: Write>(
    writer: &mut W,
    heading: DatabaseHeading<'_>,
    protein: bool,
    (s_idx, length): (u32, Option<usize>),
    html: Option<HtmlHeading<'_>>,
    place: super::query_warnings::ReportHook<'_, '_, W>,
) -> io::Result<Option<Vec<u8>>> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2296-2303
    // The heading of a loaded subject (`x_PrintDefLine`) reads its definition line once, before
    // its bytes and the reads of its links, posting for the bytes of its title that NCBI replaces
    // (the formatter reads at `common::database::check_reported_title`).
    if place.takes_titles() && !matches!(heading, DatabaseHeading::Skipped(_)) {
        place.at(super::query_warnings::ReportPlace::Titles(s_idx, 1), writer)?;
    }
    if let Some(id) = heading.write_lines(writer, protein, html, place)? {
        return Ok(Some(id));
    }
    if let Some(length) = length {
        writeln!(writer, "Length={length}")?;
    }
    writeln!(writer).map(|()| None)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
fn ncbi_percent_match(numerator: usize, denominator: usize) -> usize {
    if numerator == denominator {
        100
    } else {
        ((0.5 + 100.0 * numerator as f64 / denominator as f64) as usize).min(99)
    }
}

/// The `Expect` label of an HSP's header: `Expect` followed by n in parentheses for an HSP whose
/// Seq-align has the "sum_n" score n above 0 (`SumN::score`: a search's linked set of n > 1
/// HSPs, an archive's value), else `Expect` (showalign.cpp:3593-3598, cited at
/// `write_score_line`). Written into the score line as it is formatted (no string of its own).
struct ExpectLabel(Option<i32>);

impl std::fmt::Display for ExpectLabel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0.filter(|&count| count > 0) {
            Some(count) => write!(f, "Expect({count})"),
            None => f.write_str("Expect"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3578-3606
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1554-1555
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:654-655
/// The score line of an HSP's header (`x_DisplayAlignInfo`), the one writer of it for every
/// program: where the query's first Seq-align is `type global` (`PairwiseConfig::global`, first
/// in NCBI's test) the raw score as `NW Score`, ended by one line feed; else under BLASTN's
/// matrix-only scoring (`raw_only`: NCBI's `m_DisableKAStats`, which sets `eShowRawScoreOnly`)
/// the raw score and an empty line; else the bit score, the raw score, `Expect` with the
/// Seq-align's "sum_n" score above 0 (`ExpectLabel`), the E-value and the method of the HSP's
/// "comp_adjustment_method" score.
fn write_score_line<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    (global, raw_only): (bool, bool),
) -> io::Result<()> {
    let h = &hit.hit;
    if global {
        return writeln!(writer, " NW Score = {}", h.raw_score);
    }
    if raw_only {
        writeln!(writer, " Score = {}", h.raw_score)?;
        return writeln!(writer);
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3600-3603
    // The method of the HSP's "comp_adjustment_method" score (1 and 2 name one), whatever the
    // program: a search's where its HSP has one, blast_formatter's where the archive's Seq-align
    // holds it.
    let method = match hit.comp_adjust_method {
        Some(1) => ", Method: Composition-based stats.",
        Some(2) => ", Method: Compositional matrix adjust.",
        _ => "",
    };
    writeln!(
        writer,
        " Score = {} bits ({}),  {} = {}{method}",
        format_bitscore_ncbi(h.bit_score),
        h.raw_score,
        ExpectLabel(hit.sum_n.and_then(SumN::score)),
        format_evalue_ncbi(h.e_value),
    )
}

/// Write HSP score information
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp x_DisplayAlignInfo()
///
/// Format:
/// ```text
///  Score = XXX bits (YYY),  Expect = Z.Ze-NN
///  Identities = AA/BB (CC%), Positives = DD/BB (EE%), Gaps = FF/BB (GG%)
///  Frame = +X/+Y
/// ```
/// `raw_only`: BLASTN's matrix-only scoring (reward 0, penalty 0), whose score line is the raw
/// score alone and an empty line (`write_score_line`). `unlettered`: the HSP's segments without
/// letters in either row (`PairwiseConfig::unlettered_of`), whose columns the counts hold.
pub fn write_hsp_info<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    config: &PairwiseConfig,
    raw_only: bool,
    unlettered: &[(u32, u32, u32)],
) -> io::Result<()> {
    write_score_line(writer, hit, (config.global, raw_only))?;
    write_hsp_identities(writer, hit, config, put_back_columns(unlettered))
}

/// The columns of the segments without letters in either row `unlettered` that outfmt 0 puts back
/// (`Segments::insert_unlettered`).
#[inline]
fn put_back_columns(unlettered: &[(u32, u32, u32)]) -> usize {
    unlettered.iter().map(|&(_, _, len)| len as usize).sum()
}

/// The lines of an HSP's header after its score line: identities (and positives), gaps, the
/// strand or the frames, and the empty line before the alignment (`write_hsp_info`).
fn write_hsp_identities<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    config: &PairwiseConfig,
    put_back: usize,
) -> io::Result<()> {
    let h = &hit.hit;
    // Identity/Positives/Gaps line
    let align_len = h.length;
    let num_ident = h.num_ident;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
    let ident_pct = ncbi_percent_match(num_ident, align_len);

    let positives = hit.positives.unwrap_or(h.num_positives.max(num_ident));
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
    let pos_pct = ncbi_percent_match(positives, align_len);

    let gaps = hit.header_gaps(config.global, put_back);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
    let gap_pct = ncbi_percent_match(gaps, align_len);

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:300-335
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1570-1573
    // For protein/translated: show Identities, Positives, Gaps.
    // For nucleotide (`blastn`, `nucleotide_display()`): show Identities, Gaps (no Positives)
    // and Strand.
    if !config.nucleotide_display() {
        writeln!(
            writer,
            " Identities = {}/{} ({}%), Positives = {}/{} ({}%), Gaps = {}/{} ({}%)",
            num_ident,
            align_len,
            ident_pct,
            positives,
            align_len,
            pos_pct,
            gaps,
            align_len,
            gap_pct
        )?;
    } else {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1794-1805,2131-2141
        // The displayed counts come from the two rows (before the lowercase masking of
        // the display), and the gaps are the gap columns of the alignment (`x_GetNumGaps`'s
        // chunks): `gaps` above, the hit's count of its edit script's gaps, which BLASTN's rows
        // always give (`algorithm::blastn::pairwise::Rows`; a query letter past the query's
        // record shows the gap character too, remaining-gaps X1b-p).
        let (query_row, subject_row) = (
            hit.query_seq.as_deref().unwrap_or_default().as_bytes(),
            hit.subject_seq.as_deref().unwrap_or_default().as_bytes(),
        );
        let columns = query_row.len();
        let matches = query_row
            .iter()
            .zip(subject_row)
            .filter(|(q, s)| q.eq_ignore_ascii_case(s))
            .count();
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:310-320
        // The query is always shown on its plus strand (showalign.cpp:1852-1858).
        writeln!(
            writer,
            " Identities = {}/{} ({}%), Gaps = {}/{} ({}%)",
            matches,
            columns,
            ncbi_percent_match(matches, columns),
            gaps,
            columns,
            ncbi_percent_match(gaps, columns)
        )?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4011-4018
        // The strand is the HSP's (its query frame; the shown query is on its plus
        // strand), not the order of the coordinates, which is the same for an HSP of one
        // letter.
        let subject_strand = if h.query_frame < 0 { "Minus" } else { "Plus" };
        writeln!(writer, " Strand=Plus/{subject_strand}")?;
    }

    // Frame line (for translated searches)
    if config.show_frame {
        if let (Some(qf), Some(sf)) = (hit.query_frame, hit.subject_frame) {
            let qf_str = if qf > 0 {
                format!("+{}", qf)
            } else {
                format!("{}", qf)
            };
            let sf_str = if sf > 0 {
                format!("+{}", sf)
            } else {
                format!("{}", sf)
            };
            writeln!(writer, " Frame = {}/{}", qf_str, sf_str)?;
        }
    }

    writeln!(writer)?;
    Ok(())
}

/// Write alignment rows
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp x_DisplayRowData()
///
/// Format:
/// ```text
/// Query  1    MVLSPADKTN VKAAWGKVGA HAGEYGAEAL ERMFLSFPTT KTYFPHFDLS H  60
///             MVLSPADKTN VKAAWGKVGA HAGEYGAEAL ERMFLSFPTT KTYFPHFDLS H
/// Sbjct  1    MVLSPADKTN VKAAWGKVGA HAGEYGAEAL ERMFLSFPTT KTYFPHFDLS H  60
/// ```
///
/// `masks`: the rows' masks under `-html` (`HtmlRowMasks`), `None` without; `unlettered`: the
/// segments of the HSP's Dense-seg without letters in either row (`PairwiseConfig::unlettered_of`);
/// `decoration`: the query's feature (`write_hsp_rows`; `PlainRows`: none).
pub(crate) fn write_decorated_alignment<W: Write, D: RowDecoration>(
    writer: &mut W,
    hit: &PairwiseHit,
    masks: Option<&super::query_anchored::HspMasks>,
    unlettered: &[(u32, u32, u32)],
    config: &PairwiseConfig,
    decoration: &D,
) -> io::Result<()> {
    let h = &hit.hit;

    // If we have actual sequences, display them
    if let (Some(ref qseq), Some(ref sseq)) = (&hit.query_seq, &hit.subject_seq) {
        write_alignment_with_sequences(
            writer,
            h,
            qseq,
            sseq,
            hit.query_case,
            masks,
            unlettered,
            config,
            decoration,
        )?;
    } else {
        // No sequences available - show placeholder
        writeln!(
            writer,
            "Query  {}  [... {} aa ...]  {}",
            h.q_start, h.length, h.q_end
        )?;
        writeln!(writer)?;
        writeln!(
            writer,
            "Sbjct  {}  [... {} aa ...]  {}",
            h.s_start, h.length, h.s_end
        )?;
    }

    writeln!(writer)?;
    Ok(())
}

/// Write alignment with actual sequences: the rows of BLASTP, RPSBLAST, PSIBLAST and DELTABLAST
/// (`seqalign::protein_row_segments`) and of BLASTN (`seqalign::nucleotide_row_segments`; a
/// minus-strand HSP's Dense-seg is reversed, `query_anchored::HspAlnVec`, so its subject row runs
/// from high to low), rows of letters (`write_hsp_rows`), the columns of `hit`'s edit script.
/// `query_case` is how the query row's letters compare (`PairwiseHit::query_case`), `masks` the
/// rows' masks under `-html` (`write_hsp_rows`), `unlettered` the segments of the Seq-align
/// without letters in either row, which the edit script leaves out
/// (`Segments::insert_unlettered`), `decoration` the query's feature (`RowDecoration`).
#[allow(clippy::too_many_arguments)]
fn write_alignment_with_sequences<W: Write, D: RowDecoration>(
    writer: &mut W,
    hit: &Hit,
    query_seq: &str,
    subject_seq: &str,
    query_case: super::row_letters::QueryCase,
    masks: Option<&super::query_anchored::HspMasks>,
    unlettered: &[(u32, u32, u32)],
    config: &PairwiseConfig,
    decoration: &D,
) -> io::Result<()> {
    let line_len = config.line_length;
    let q_chars: Vec<char> = query_seq.chars().collect();
    let s_chars: Vec<char> = subject_seq.chars().collect();

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:96-98
    //
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1600-1625
    let max_start_len = coordinate_width(hit);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1570-1573
    let display_nucleotide = config.nucleotide_display();
    let nucleotide = config.rows_nucleotide.unwrap_or(display_nucleotide);
    // The rows' end gaps (`row_spans`). A BLASTN alignment (X-drop or greedy) starts and ends
    // with a substitution and has none: a `-` at the end of its query row fills a segment past the
    // query's end, the gap character (alnvec.cpp:288-297, cited at `row_spans`;
    // `algorithm::blastn::pairwise::context_letters`).
    let ops = match nucleotide {
        true => &[][..],
        false => hit.gap_info.as_deref().unwrap_or_default(),
    };
    let [query_span, subject_span] = row_spans(ops, unlettered, [q_chars.len(), s_chars.len()]);

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2131-2155
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
    // The rows may carry lowercase masking, which NCBI applies only when it prints a
    // row (showalign.cpp:2495-2521), so they are compared without case, and the protein
    // middle line shows the uppercase residue; a PSSM query's Bioseq letters compare as they are
    // (`row_letters::QueryCase`), and a row's end gaps are spaces (`query_span`, `subject_span`).
    let compared = query_case.compared_letters();
    let has_end_gaps = query_span != (0, q_chars.len()) || subject_span != (0, s_chars.len());
    let write_middle = |writer: &mut W, columns: std::ops::Range<usize>| {
        if has_end_gaps {
            return write_middle_end_gaps(
                writer,
                &q_chars,
                &s_chars,
                columns,
                query_span,
                subject_span,
                compared,
                display_nucleotide,
                config.protein_matrix,
            );
        }
        let middle = q_chars[columns.clone()]
            .iter()
            .zip(s_chars[columns].iter())
            .map(|(&q, s)| {
                let q = char::from(compared[usize::from(q as u8)]);
                let s = s.to_ascii_uppercase();
                if display_nucleotide {
                    if q == s {
                        '|'
                    } else {
                        ' '
                    }
                } else if q == s {
                    q // Identity: show the character
                } else if is_positive_match(q, s, config.protein_matrix) {
                    '+' // Positive: show +
                } else {
                    ' ' // Mismatch: show space
                }
            });
        write_buffered(writer, middle)
    };

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1497-1579
    // A row is written on a line that meets its columns between its end gaps
    // (`rowRng` is set from `m_AV->GetSeqAlnRange` of the row, showalign.cpp:1272; `write_hsp_rows`), the middle
    // line with the query's; its end gaps are NCBI's end character (`row_string`).
    write_hsp_rows(
        writer,
        |segments| {
            let strands = if nucleotide {
                super::serial::seqalign::nucleotide_row_segments(hit, segments)
            } else {
                blastp_row_segments(hit, put_back_columns(unlettered), segments)
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1823-1861
            // The display's `CAlnVec` is of the Seq-align's own segments.
            segments.insert_unlettered(unlettered);
            strands
        },
        [1, 1],
        line_len,
        [
            &row_string(query_seq, &q_chars, query_span),
            &row_string(subject_seq, &s_chars, subject_span),
        ],
        masks,
        max_start_len,
        write_middle,
        decoration,
        hit.s_idx,
    )
}

/// The rows' masks of a report's HSPs under `-html` (`HspMasks` by HSP, the masked regions of
/// NCBI's row information of each HSP): `query_anchored::output_seq` puts each mask
/// of a row's line in NCBI's span. The rows' builders keep them only then (the rows hold the
/// masks' letters in lower case in every report, and `PairwiseHit` holds no list: the plain
/// report reads none). `masks[i]` is that of HSP `first + i` of the run's hits (`HspIndex`);
/// without `-html` the table is empty.
#[derive(Clone, Copy, Default)]
pub(crate) struct HtmlRowMasks<'a> {
    masks: &'a [super::query_anchored::HspMasks],
    first: HspIndex,
}

impl<'a> HtmlRowMasks<'a> {
    /// The table of the masks `masks` (`None` without `-html`) of the hits from HSP `first` on.
    pub(crate) fn new(
        masks: Option<&'a [super::query_anchored::HspMasks]>,
        first: HspIndex,
    ) -> Self {
        Self {
            masks: masks.unwrap_or_default(),
            first,
        }
    }

    /// The masks of the rows of HSP `hsp_index`; `None` without `-html`.
    #[inline]
    pub(crate) fn of(self, hsp_index: HspIndex) -> Option<&'a super::query_anchored::HspMasks> {
        self.masks.get(hsp_index.checked_sub(self.first)?)
    }
}

thread_local! {
    /// The vectors of outfmt 0's rows (`write_hsp_rows`): an HSP's segments and its `CAlnVec`,
    /// kept from HSP to HSP of the thread's reports. No NCBI counterpart: NCBI makes a new
    /// Seq-align and `CAlnVec` per HSP (showalign.cpp:1823-1861).
    static HSP_ROWS: std::cell::RefCell<(
        super::serial::seqalign::Segments,
        super::query_anchored::HspAlnVec,
        Vec<u8>,
    )> = std::cell::RefCell::default();
}

/// The labels of an HSP's rows in outfmt 0 (`eShowBlastStyleId`, `x_FillSeqid`).
const ROW_LABELS: [&str; 2] = ["Query", "Sbjct"];

/// Writes an HSP's rows in outfmt 0, `line_length` columns a line: each line's query row, the
/// middle line, the subject row and a blank line. The rows' coordinates come from the HSP's
/// `CAlnVec` (`query_anchored::HspAlnVec`) of its Seq-align's segments, which `segments_of` makes
/// (the producer of the program, `report::serial::seqalign`, as the query-anchored reports'
/// `section_hsps`), of row widths `widths` (`HspStrands::no_widths`: none); `letters` are the rows'
/// letters (NCBI's row strings: an end gap is the end character, a space; a mask's letters in
/// lower case), a line of a row written through `x_OutputSeq` (`query_anchored::write_output_seq`):
/// under `-html` with the row's masks of `masks` (`HtmlRowMasks`), each in NCBI's span, else as
/// the letters are (`masks` is `None`), and `write_middle(writer, columns)` writes the middle
/// line's. `width` is the width
/// of the coordinates (`maxStartLen`, `coordinate_width`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1435-1438,1452-1453
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1486-1497
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1538-1543,1550-1551
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1781-1783
/// The lines are those of the HSP's Dense-seg (`GetAlnStop`), whose columns the rows' letters
/// are: a difference is an internal error. An HSP of length 0 (BLASTX's empty rows) has none
/// (`aln_stop` cast to `int` is -1). `prev_stop` starts at 0 (`vector<int>`).
///
/// `decoration` adds the query's feature (`RowDecoration`; `PlainRows`: none): its row above the
/// query row of each line that meets it, and below the subject row where the Seq-id of the HSP's
/// subject `subject` (`Hit::s_idx`) matches the query's (`RowDecoration::subject_feature`), and
/// the labels' width (`maxIdLen`) of its id where a row has it.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1365-1373
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1518-1521
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1534-1537
#[allow(clippy::too_many_arguments)]
fn write_hsp_rows<W: Write, D: RowDecoration>(
    writer: &mut W,
    segments_of: impl FnOnce(
        &mut super::serial::seqalign::Segments,
    ) -> super::query_anchored::HspStrands,
    widths: [u32; 2],
    line_length: usize,
    letters: [&[u8]; 2],
    masks: Option<&super::query_anchored::HspMasks>,
    width: usize,
    mut write_middle: impl FnMut(&mut W, std::ops::Range<usize>) -> io::Result<()>,
    decoration: &D,
    subject: u32,
) -> io::Result<()> {
    let columns = letters[0].len();
    HSP_ROWS.with_borrow_mut(|(segments, rows, buffer)| {
        let strands = segments_of(segments);
        let widths = if strands.no_widths { [1, 1] } else { widths };
        rows.set(
            segments.stored_starts(),
            segments.lens(),
            segments.strands(),
            widths,
            line_length,
        )?;
        let aln_len = usize::try_from(rows.aln_stop() as i32).map_or(0, |stop| stop + 1);
        if aln_len != columns {
            return Err(io::Error::other(
                "LOSAT internal error in the pairwise report: an HSP's rows and its Dense-seg \
                 have different lengths",
            ));
        }
        // The query's feature where it meets the HSP on each row (`x_GetQueryFeatureList`: the
        // query's, the subject's of the query's Seq-id), whose id widens the labels.
        let features = [
            decoration.feature(rows),
            decoration.subject_feature(rows, subject),
        ];
        let padded: [String; 2];
        let labels: [&str; 2] = match features {
            [None, None] => ROW_LABELS,
            _ => {
                padded = ROW_LABELS.map(|label| format!("{label:<0$}", D::FEATURE_ID.len()));
                [&padded[0], &padded[1]]
            }
        };
        let mut prev_stop = [0i64; 2];
        for (index, aln_start) in (0..aln_len).step_by(line_length).enumerate() {
            let line = aln_start..(aln_start + line_length).min(aln_len);
            let cur_range = (aln_start as i64, line.end as i64 - 1);
            for (row, label) in labels.into_iter().enumerate() {
                let Some((left, right)) = rows.line(row, index, cur_range.0, cur_range.1)? else {
                    continue;
                };
                let feature =
                    features[row].filter(|&(from, to)| from < line.end && line.start <= to);
                if let (0, Some(columns)) = (row, feature) {
                    write_feature_row::<W, D>(
                        writer,
                        label.len() + 2 + width + 2,
                        line.clone(),
                        columns,
                    )?;
                }
                let kind = AlignRow::of(row);
                let (start, end) = (kind.one_based(left), kind.one_based(right));
                write_sequence_row(
                    writer,
                    label,
                    start,
                    end,
                    aln_start,
                    prev_stop[row],
                    width,
                    |writer| {
                        super::query_anchored::write_output_seq(
                            writer,
                            buffer,
                            letters[row],
                            aln_start,
                            line.len(),
                            masks.and_then(|masks| masks.row(row)),
                            masks.is_some(),
                        )
                    },
                )?;
                if row == 0 {
                    write_spaces(writer, label.len() + 2 + width + 2)?;
                    write_middle(writer, line.clone())?;
                    writer.write_all(b"\n")?;
                } else if let Some(columns) = feature {
                    write_feature_row::<W, D>(
                        writer,
                        label.len() + 2 + width + 2,
                        line.clone(),
                        columns,
                    )?;
                }
                prev_stop[row] = end;
            }
            writer.write_all(b"\n")?;
        }
        Ok(())
    })
}

/// What an HSP's rows show besides them in outfmt 0 (`write_hsp_rows`): a feature of the query
/// (`CDisplaySeqalign`'s `m_QueryFeature`), which only PHI-BLAST's report gives (the pattern
/// occurrence, `phi_round::PatternRow`). `PlainRows` shows none.
pub(crate) trait RowDecoration {
    /// The feature's id, the label of its row (`feature_id`).
    const FEATURE_ID: &'static str;
    /// The letter over the feature's columns (`feature_char`).
    const FEATURE_CHAR: u8;
    /// The first and last alignment columns of the feature on the HSP of rows `rows`, `None`
    /// where it has none there.
    fn feature(&self, rows: &super::query_anchored::HspAlnVec) -> Option<(usize, usize)>;
    /// The first and last alignment columns of the feature on the subject's row of the HSP of
    /// rows `rows`, an HSP of subject `subject` (`Hit::s_idx`), which has it where that subject's
    /// Seq-id matches the query's (`x_GetQueryFeatureList` tests every row of the HSP's own
    /// `CAlnVec`), `None` where it has none there.
    fn subject_feature(
        &self,
        rows: &super::query_anchored::HspAlnVec,
        subject: u32,
    ) -> Option<(usize, usize)>;
    /// The query positions `from..=to` (0-based) of the feature, which a query-anchored section
    /// takes to its columns (`query_anchored::write_decorated_section`); `None` without one.
    fn query_positions(&self) -> Option<(u32, u32)>;
}

/// The rows of every report but PHI-BLAST's: no feature.
#[derive(Clone, Copy)]
pub(crate) struct PlainRows;

impl RowDecoration for PlainRows {
    const FEATURE_ID: &'static str = "";
    const FEATURE_CHAR: u8 = b' ';

    #[inline(always)]
    fn feature(&self, _rows: &super::query_anchored::HspAlnVec) -> Option<(usize, usize)> {
        None
    }

    #[inline(always)]
    fn subject_feature(
        &self,
        _rows: &super::query_anchored::HspAlnVec,
        _subject: u32,
    ) -> Option<(usize, usize)> {
        None
    }

    #[inline(always)]
    fn query_positions(&self) -> Option<(u32, u32)> {
        None
    }
}

/// Writes the feature row of a line of columns `line` (`x_PrintFeatures` of row 0): the id, the
/// spaces up to the letters' column `margin` (no start is shown), the line's columns of the
/// feature string (its letter over `columns`, spaces elsewhere) and a line feed.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:900-916
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2955-2962
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:857-877
#[cold]
fn write_feature_row<W: Write, D: RowDecoration>(
    writer: &mut W,
    margin: usize,
    line: std::ops::Range<usize>,
    (from, to): (usize, usize),
) -> io::Result<()> {
    writer.write_all(D::FEATURE_ID.as_bytes())?;
    write_spaces(writer, margin.saturating_sub(D::FEATURE_ID.len()))?;
    let letters: Vec<u8> = line
        .map(|column| {
            if (from..=to).contains(&column) {
                D::FEATURE_CHAR
            } else {
                b' '
            }
        })
        .collect();
    writer.write_all(&letters)?;
    writer.write_all(b"\n")
}

/// Writes one row of one line of an HSP (`write_hsp_rows`): its label, its first and last
/// position on the line (`start` and `end`, 1-based) and its letters (`write_letters`), on the
/// line of first column `j`; `prev_stop` is the row's `end` on its last line shown.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1597-1626
/// A later line without residues ends where the row's previous line ended (`end == prev_stop`).
/// `AddSpace` takes a `size_t`, so an omitted start gives two more than `maxStartLen` spaces. The
/// labels of the pairwise rows are equally long (`maxIdLen`): two spaces follow. A first line of
/// one residue at 1 of a row of letters shows no coordinates (the `-line_length 1` rows of an HSP
/// from a sequence's first letter); a translated row's first residue spans a codon, so its start
/// and end differ.
#[allow(clippy::too_many_arguments)]
fn write_sequence_row<W: Write>(
    writer: &mut W,
    label: &str,
    start: i64,
    end: i64,
    j: usize,
    prev_stop: i64,
    width: usize,
    write_letters: impl FnOnce(&mut W) -> io::Result<()>,
) -> io::Result<()> {
    let empty = (j > 0 && end == prev_stop) || (j == 0 && start == 1 && end == 1);
    let mut start_buf = [0u8; 20];
    let mut end_buf = [0u8; 20];
    let (start_text, end_text): (&[u8], &[u8]) = if empty {
        (b"", b"")
    } else {
        (
            format_i64(start, &mut start_buf),
            format_i64(end, &mut end_buf),
        )
    };
    // `startLen`: the length of the start's text (the size of `NStr::IntToString` of `start`), 0 without.
    write_joined(
        writer,
        &[label.as_bytes(), b"  ", start_text],
        width + 2 - start_text.len(),
    )?;
    write_letters(writer)?;
    write_joined(writer, &[b"  ", end_text, b"\n"], 0)
}

/// Writes `parts` and then `spaces` spaces (a row's label, start and the spaces before its
/// letters, or the spaces, end and line end after them, `write_sequence_row`), in one write
/// where they fit in a buffer of 128 bytes.
fn write_joined<W: Write>(writer: &mut W, parts: &[&[u8]], spaces: usize) -> io::Result<()> {
    let mut buffer = [b' '; 128];
    let total = parts.iter().map(|part| part.len()).sum::<usize>() + spaces;
    if total > buffer.len() {
        for part in parts {
            writer.write_all(part)?;
        }
        return write_spaces(writer, spaces);
    }
    let mut used = 0;
    for part in parts {
        buffer[used..used + part.len()].copy_from_slice(part);
        used += part.len();
    }
    writer.write_all(&buffer[..total])
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2491-2493
/// A letter that `write_buffered` writes: a `char` of a row kept as `char`s (in UTF-8) or a byte
/// of a middle line of rows kept as bytes.
trait RowLetter: Copy {
    /// The most bytes of one letter.
    const MAX_LEN: usize;
    /// Writes its bytes into `buffer` from `at` (`at + MAX_LEN` is at most its length) and gives
    /// their number.
    fn encode_at(self, buffer: &mut [u8], at: usize) -> usize;
}

impl RowLetter for char {
    const MAX_LEN: usize = 4;

    #[inline(always)]
    fn encode_at(self, buffer: &mut [u8], at: usize) -> usize {
        self.encode_utf8(&mut buffer[at..]).len()
    }
}

impl RowLetter for u8 {
    const MAX_LEN: usize = 1;

    #[inline(always)]
    fn encode_at(self, buffer: &mut [u8], at: usize) -> usize {
        buffer[at] = self;
        1
    }
}

/// Writes `letters` (a middle line,
/// `write_alignment_with_sequences` and `write_protein_middle`) a buffer of 256 bytes at a time
/// (written when a letter of the most bytes might not fit), in its caller's loop.
#[inline(always)]
fn write_buffered<W: Write, L: RowLetter>(
    writer: &mut W,
    letters: impl IntoIterator<Item = L>,
) -> io::Result<()> {
    let mut buffer = [0u8; 256];
    let mut used = 0;
    for letter in letters {
        if used > buffer.len() - L::MAX_LEN {
            writer.write_all(&buffer[..used])?;
            used = 0;
        }
        used += letter.encode_at(&mut buffer, used);
    }
    writer.write_all(&buffer[..used])
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2132-2155
/// Writes the protein middle line of the columns `columns` of the rows of bytes `query` and
/// `subject` (BLASTX's, TBLASTN's and TBLASTX's rows, `write_hsp_rows`): a column's residue where
/// the rows' residues are equal, `+` where `matrix` scores them above 0 (`is_positive_match`),
/// else a space. The rows may carry lower case, which NCBI applies only when it prints a row
/// (showalign.cpp:2495-2521), so the residues are compared in upper case: the query row's (its
/// masks), and the subject row's where `upper_subject` (BLASTX's row of letters: a `-subject`'s
/// lower case with `-lcase_masking`, `blastx/x_soft_subject.rs`). TBLASTN's and TBLASTX's
/// subject rows are translations (`tblastx::report::DisplayCode`), in upper case.
#[inline(always)]
fn write_protein_middle<W: Write>(
    writer: &mut W,
    query: &[u8],
    subject: &[u8],
    columns: std::ops::Range<usize>,
    matrix: ScoringMatrix,
    upper_subject: bool,
    query_case: super::row_letters::QueryCase,
) -> io::Result<()> {
    // A record's mask compares as its capital, a PSSM query's Bioseq letter as it is
    // (`row_letters::QueryCase`).
    let compared = query_case.compared_letters();
    let middle = query[columns.clone()]
        .iter()
        .zip(&subject[columns])
        .map(|(&q, &s)| {
            let q = compared[usize::from(q)];
            let s = if upper_subject {
                s.to_ascii_uppercase()
            } else {
                s
            };
            if q == s {
                q
            } else if is_positive_match(q as char, s as char, matrix) {
                b'+'
            } else {
                b' '
            }
        });
    write_buffered(writer, middle)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:340-359
/// Writes a subject's heading `text` as `s_WrapOutputLine` does: after the 60th byte, a line ends
/// at the next space (`isspace`: also a vertical tab, 11), a run of bytes at a time.
fn write_wrapped<W: Write>(writer: &mut W, text: &[u8]) -> io::Result<()> {
    let mut do_wrap = false;
    let mut from = 0;
    for (i, &c) in text.iter().enumerate() {
        if i > 0 && i % 60 == 0 {
            do_wrap = true;
        }
        if do_wrap && (c.is_ascii_whitespace() || c == 11) {
            writer.write_all(&text[from..=i])?;
            writer.write_all(b"\n")?;
            from = i + 1;
            do_wrap = false;
        }
    }
    writer.write_all(&text[from..])
}

/// The row `row` (`text`, its `char`s `chars`) as NCBI's row string (`GetWholeAlnSeqString`):
/// its end gaps (the columns outside `span`, `row_spans`) the end character, a space. A row
/// of ASCII letters without end gaps is its text as it is.
fn row_string<'a>(
    text: &'a str,
    chars: &[char],
    span: (usize, usize),
) -> std::borrow::Cow<'a, [u8]> {
    if text.is_ascii() {
        return ascii_row_string(text.as_bytes(), span);
    }
    let mut row = String::with_capacity(text.len());
    for (column, &letter) in chars.iter().enumerate() {
        row.push(if column < span.0 || column >= span.1 {
            ' '
        } else {
            letter
        });
    }
    std::borrow::Cow::Owned(row.into_bytes())
}

/// The row `row` of ASCII letters as NCBI's row string (`row_string`): its columns outside `span`
/// (`row_spans`) a space.
fn ascii_row_string(row: &[u8], span: (usize, usize)) -> std::borrow::Cow<'_, [u8]> {
    if span == (0, row.len()) {
        return std::borrow::Cow::Borrowed(row);
    }
    let mut owned = row.to_vec();
    owned[..span.0].fill(b' ');
    owned[span.1..].fill(b' ');
    std::borrow::Cow::Owned(owned)
}

/// The rows `[query, subject]` of ASCII letters of a translated program's HSP (BLASTX's,
/// TBLASTN's), the columns of its edit script `ops`, as NCBI's row strings (`ascii_row_string`):
/// a Smith-Waterman alignment that starts with a gap (`-use_sw_tback`, line PS item PS12d) shows
/// it as spaces, as the end gaps of BLASTP's rows (`write_alignment_with_sequences`).
fn ascii_row_strings<'a>(
    rows: [&'a [u8]; 2],
    ops: &[GapEditOp],
) -> [std::borrow::Cow<'a, [u8]>; 2] {
    // (A translated row has no segment without letters in either row to put back:
    // `blast_formatter::pairwise::hsp_core`.)
    let spans = row_spans(ops, &[], rows.map(<[u8]>::len));
    [0, 1].map(|row| ascii_row_string(rows[row], spans[row]))
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:386-393
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:362-370 (`GetWholeAlnSeqString`)
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-297
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1209-1216
// (`eShowEndGaps` is set by the query-anchored views only, blast_format.cpp:1754-1758; the
// tabular writer sets the gap character alone, tabular.cpp:982-986.)
/// The columns `lo..hi` of the query's and the subject's rows (of `lens` columns) of an HSP whose
/// edit script is `ops` between their end gaps (`serial::seqalign::row_end_gaps`): a row's gap
/// operations before its first letter and after its last, which NCBI's alignment strings fill
/// with the end character (a space in the pairwise view and in the tabular `qseq`, `sseq` and
/// `btop`, `report::tabular::push_alignment_row`) where an inner gap is `-`. NCBI decides by where
/// a `-` comes from: a `-` that is a residue (a database's stored `-`, a PSSM query's gap
/// residue) is a letter of the script, as is the gap character that fills a segment past a
/// sequence's end (BLASTN's query row of an HSP that NCBI keeps outside its query context,
/// `algorithm::blastn::pairwise::context_letters`, whose rows are shown without a script,
/// remaining-gaps X1b-p). Only a Smith-Waterman alignment has end gaps (`-use_sw_tback`:
/// `ALIGN_EX` runs from the Smith-Waterman start over a rectangle whose best path may start with
/// a gap); an X-drop alignment starts and ends with a substitution.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2131-2155
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
/// Cold path of `write_alignment_with_sequences`'s middle line when either row has end gaps
/// (rendered as spaces rather than `-` before comparison).
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn write_middle_end_gaps<W: Write>(
    writer: &mut W,
    q_chars: &[char],
    s_chars: &[char],
    columns: std::ops::Range<usize>,
    query_span: (usize, usize),
    subject_span: (usize, usize),
    compared: &[u8; 256],
    nucleotide: bool,
    protein_matrix: ScoringMatrix,
) -> io::Result<()> {
    let start = columns.start;
    let middle = q_chars[columns.clone()]
        .iter()
        .zip(s_chars[columns].iter())
        .enumerate()
        .map(|(offset, (&q, &s))| {
            let col = start + offset;
            let q = if col < query_span.0 || col >= query_span.1 {
                ' '
            } else {
                char::from(compared[usize::from(q as u8)])
            };
            let s = if col < subject_span.0 || col >= subject_span.1 {
                ' '
            } else {
                s.to_ascii_uppercase()
            };
            if nucleotide {
                if q == s {
                    '|'
                } else {
                    ' '
                }
            } else if q == s {
                q
            } else if is_positive_match(q, s, protein_matrix) {
                '+'
            } else {
                ' '
            }
        });
    write_buffered(writer, middle)
}

/// The columns of the query's and the subject's rows (of `lens` columns) between their end gaps
/// (`write_middle_end_gaps`): those of the edit script `ops` with the segments without letters in
/// either row that outfmt 0 puts back between its segments (`unlettered`,
/// `Segments::insert_unlettered`), whose columns before a row's first letter or after its last
/// are end gaps of the row too. Where `ops` starts and ends with a substitution, every row's first
/// and last segments have letters, and a segment put back before or after them is already the end
/// character in blast_formatter's rows, the only ones with such segments (`AlnMap::whole_aln_row`).
#[inline]
fn row_spans(
    ops: &[GapEditOp],
    unlettered: &[(u32, u32, u32)],
    lens: [usize; 2],
) -> [(usize, usize); 2] {
    if !super::serial::seqalign::has_any_end_gaps(ops) {
        return [(0, lens[0]), (0, lens[1])];
    }
    row_spans_end_gaps(ops, unlettered, lens)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1823-1861
#[cold]
#[inline(never)]
fn row_spans_end_gaps(
    ops: &[GapEditOp],
    unlettered: &[(u32, u32, u32)],
    lens: [usize; 2],
) -> [(usize, usize); 2] {
    use super::serial::seqalign::{ops_span_len, row_end_gaps};
    let put_back = put_back_columns(unlettered);
    let span = |row: AlignRow, len: usize| {
        row_end_gaps(ops, row)
            .with_unlettered(ops, unlettered, row)
            .span(ops_span_len(ops, len.saturating_sub(put_back)) + put_back)
    };
    [
        span(AlignRow::Query, lens[0]),
        span(AlignRow::Subject, lens[1]),
    ]
}

/// Check if two amino acids are a positive match (similar)
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2122-2149
fn is_positive_match(a: char, b: char, matrix: ScoringMatrix) -> bool {
    if a == b {
        return true;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3563-3581
    protein_display_score(matrix, a as u8, b as u8) > 0
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:75-83
// `kBits` is a static initialized when the program starts, from whether the
// environment has CTOOLKIT_COMPATIBLE (any value, also an empty one).
fn ncbi_k_bits() -> &'static str {
    static K_BITS: std::sync::OnceLock<&'static str> = std::sync::OnceLock::new();
    K_BITS.get_or_init(|| ncbi_k_bits_for(std::env::var_os("CTOOLKIT_COMPATIBLE").is_some()))
}

fn ncbi_k_bits_for(ctoolkit_compatible: bool) -> &'static str {
    if ctoolkit_compatible {
        "(bits)"
    } else {
        "(Bits)"
    }
}

/// BLASTX's description table: `subject_labels` holds each subject's line (`database_description_label`
/// of a database sequence or a `-subject` record).
#[allow(clippy::too_many_arguments)]
fn write_subject_summary_table_with_sum_n<W: Write>(
    writer: &mut W,
    subject_order: (&[HitKey], &dyn Fn(HitKey) -> u32),
    last_row_counted: bool,
    subject_hits: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
    // The rows taken from their first Seq-align's scores (`GivenRows`).
    given: GivenRows<'_>,
    subject_labels: &[DescriptionLabel],
    show_sum_n: bool,
    columns: Option<SortColumns>,
    place: super::query_warnings::ReportHook<'_, '_, W>,
    // `-html`: the rows' links with what the report does after a throw, the subjects with parsed
    // Seq-ids by subject index and what the report's loads do at each subject (`HtmlRows`).
    html: Option<(
        (
            &super::html_ids::HtmlReport,
            crate::report::db_subject::AfterThrow,
        ),
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        &crate::report::db_subject::HitLoads,
    )>,
    // Where the rows' ranges throw (`write_description_table`).
    rows_throw: Option<EmptyRowsStop>,
) -> io::Result<()> {
    write_description_table(
        writer,
        subject_order,
        last_row_counted,
        subject_hits,
        given,
        show_sum_n,
        columns,
        |key| {
            subject_labels
                .get(subject_order.1(key) as usize)
                .map_or_else(
                    || DescriptionLabel::title_only(b"unknown".to_vec()),
                    DescriptionLabel::clone,
                )
        },
        place,
        // The call's record (`HitLoads::merged`): BLASTX's call is of one query batch.
        html.map(|((report, after), parsed, loads)| HtmlRows {
            report,
            after,
            parsed,
            loads: loads.merged(),
        }),
        rows_throw,
    )
}

/// The number of decimal digits of `value` (the length of `value.to_string()`).
#[inline]
fn digit_count(value: u64) -> usize {
    value.checked_ilog10().map_or(1, |log| log as usize + 1)
}

/// Width of the start-coordinate column of an alignment block.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1366-1367
/// `GetSeqStart` and `GetSeqStop` are 0-based, so the width is that of the largest
/// 1-based coordinate minus one, and a printed 1-based start can have one digit
/// more. NCBI then pads with the `size_t` value of `maxStartLen` less `startLen`, plus
/// `k_StartSequenceMargin`, which is one space in that case; callers write
/// `width + 2 - digits` (showalign.cpp:1614; align_format_util.cpp:932-936).
fn coordinate_width(hit: &Hit) -> usize {
    digit_count((hit.q_start.max(hit.q_end).max(hit.s_start).max(hit.s_end) - 1) as u64)
}

#[inline]
fn write_spaces<W: Write>(writer: &mut W, count: usize) -> io::Result<()> {
    const SPACES: [u8; 64] = [b' '; 64];
    let mut left = count;
    while left > 0 {
        let chunk = left.min(SPACES.len());
        writer.write_all(&SPACES[..chunk])?;
        left -= chunk;
    }
    Ok(())
}

#[inline]
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-801
/// The database name of a search of a `-subject` file (`m_IsDbScan`): `User specified sequence
/// set (Input: <name>)` with the bytes of the file's name (`utils::os_bytes::path_bytes`), as
/// NCBI keeps the `std::string` of the command line (a name that is not UTF-8, BLASTX's
/// `-subject`: probe R2 of line LIB-B).
pub(crate) fn subject_set_name(subject: &std::path::Path) -> Vec<u8> {
    [
        b"User specified sequence set (Input: ".as_slice(),
        &crate::utils::os_bytes::path_bytes(subject),
        b")",
    ]
    .concat()
}

/// The definition of a subject set in the pairwise report: [`subject_set_name`], or, for the
/// subjects of an imported strategy (an empty path: they name no input), [`scan_mode_definition`]'s
/// definition without an input.
pub(crate) fn subject_set_definition(subject: &std::path::Path) -> Vec<u8> {
    if subject.as_os_str().is_empty() {
        return scan_mode_definition("").into_bytes();
    }
    subject_set_name(subject)
}

fn ensure_trailing_period(text: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    if text.ends_with(b".") {
        std::borrow::Cow::Borrowed(text)
    } else {
        std::borrow::Cow::Owned([text, b"."].concat())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:584-603
// C's `%#.3g` (C99 7.21.6.1): with precision P = 3 and X the exponent of the
// `%e` conversion (after rounding to P digits), `%f` with precision P - 1 - X
// when P > X >= -4, otherwise `%e` with precision P - 1 and an exponent of a
// sign and at least two digits; `#` keeps the decimal point and the trailing
// zeros. Rust's precision formatting rounds the exact binary value half to
// even, as glibc does.
fn format_ncbi_ka_value(value: f64) -> String {
    const PRECISION: i32 = 3;
    if !value.is_finite() {
        let text = if value.is_nan() { "nan" } else { "inf" };
        return if value.is_sign_negative() {
            format!("-{text}")
        } else {
            text.to_string()
        };
    }
    let e_style = format!("{:.*e}", (PRECISION - 1) as usize, value);
    let (mantissa, exponent) = e_style
        .split_once('e')
        .expect("Rust exponent formatting has an 'e'");
    let exponent: i32 = exponent
        .parse()
        .expect("Rust exponent formatting has an integer exponent");
    if (-4..PRECISION).contains(&exponent) {
        let mut formatted = format!("{:.*}", (PRECISION - 1 - exponent) as usize, value);
        if !formatted.contains('.') {
            formatted.push('.');
        }
        formatted
    } else {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{mantissa}e{sign}{:02}", exponent.unsigned_abs())
    }
}

#[inline]
fn write_ncbi_ka_field<W: Write>(writer: &mut W, value: f64) -> io::Result<()> {
    write!(writer, "{:>8} ", format_ncbi_ka_value(value))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:391-395
/// The two `NcbiEndl` after the version line of `PrintProlog`'s references: two line feeds,
/// each a flush of NCBI's (`ReportWrite::ncbi_flush`).
fn write_prolog_endl(writer: &mut (impl ReportWrite + ?Sized)) -> io::Result<()> {
    writeln!(writer)?;
    writer.ncbi_flush()?;
    writeln!(writer)?;
    writer.ncbi_flush()
}

/// `CBlastFormat::PrintProlog` of the reports of formats 0-4 of every program (the one place of
/// the start of their output): the version line (`reference::write_version_line`), the `NcbiEndl`
/// pair (`write_prolog_endl`) and the references (`reference::write_prolog_references`: the
/// Gapped BLAST or, for `megablast`, the megablast reference and, with `indexed_megablast`, the
/// database indexing one after it, psiblast's compositionally adjusted matrices and the
/// composition-based statistics of psiblast and blastp). `program` is NCBI's `m_Program` (any
/// case; `blastp_family_program` for blastp's driver).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-395
/// NCBI writes no prolog for the XML formats and those after them (they write their own
/// headers); an HTML report starts with the HTML prefix line; then comes the version line, and,
/// unless a bl2seq search without a database scan ends there, the two `NcbiEndl`. (The callers
/// are those of formats 0-4 that write the references.) `disable_ka_stats` is
/// NCBI's `m_DisableKAStats` (blastn's matrix-only scoring, `BlastnIntro::matrix_only`): a
/// blastn search then names `rmblastn` in the version line and writes RMBlast's reference, three
/// lines with no line end after the last, in NCBI's four insertions, before the `NcbiEndl` pair;
/// the references after it are blastn's. Every program (including blastp's driver and tblastn)
/// writes its prolog before its search, for every sink. `NcbiEndl` is `std::endl`, which flushes
/// in every NCBI program: each is a flush of NCBI's here, in every program and also in an `-html`
/// prolog (line RG item T6a: the flush is where these bytes reach the device and where a failed
/// write shows). The references and the database lines after the pair stay in NCBI's buffer
/// (`ReportStream`) until a post on `cerr` (tied to `cout`) or its buffer writes them.
/// `html`: the run's `-html` data (`html_ids::HtmlLinks`; `None`: the plain report) and the run's
/// diagnostics: the HTML head and `<PRE>` (`HTML_PREFIX`) first, the version line in bold, and the
/// references with their links, each with its own read of `./.ncbirc`, whose posts go to the
/// diagnostics (`HtmlLinks::ncbirc`); a malformed file ends the prolog after the version line and
/// its two newlines with NCBI's exception (line RG T4 probes `bp.di.f0.rc_bad.h`,
/// `rc_bad_dontuse.h`: exit status 255).
pub(crate) fn write_prolog<W: ReportWrite + ?Sized>(
    writer: &mut W,
    program: &str,
    version: &str,
    megablast: bool,
    indexed_megablast: bool,
    disable_ka_stats: bool,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    if html.is_some() {
        writer.write_all(HTML_PREFIX)?;
    }
    if disable_ka_stats && program.eq_ignore_ascii_case("blastn") {
        super::reference::write_version_line(writer, html.is_some(), "rmblastn", version)?;
        for insertion in [
            &b"\n\n"[..],
            b"Reference: Robert M. Hubley, Arian Smit\n",
            b"RMBlast - RepeatMasker Search Engine\n",
            b"2010 <http://www.repeatmasker.org>",
        ] {
            writer.write_all(insertion)?;
        }
    } else {
        super::reference::write_version_line(writer, html.is_some(), program, version)?;
    }
    write_prolog_endl(writer)?;
    super::reference::write_prolog_references(
        writer,
        html.map(|(links, diagnostics)| (&links.ncbirc, diagnostics)),
        program,
        megablast,
        indexed_megablast,
    )
}

/// The start of an HTML report of formats 0-4 (`kHTML_Prefix`, its four lines, and the newline
/// that `PrintProlog` writes after it), before the version line.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:326-330
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:371-373
const HTML_PREFIX: &[u8] = b"<HTML>\n<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n<BODY BGCOLOR=\"#FFFFFF\" LINK=\"#0000FF\" VLINK=\"#660099\" ALINK=\"#660099\">\n<PRE>\n\n";

/// The end of an HTML report of formats 0-4 (`kHTML_Suffix`, its three lines, and the newline that
/// `PrintEpilog` writes after it), after the epilog's last line.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:332-335
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2290-2292
const HTML_SUFFIX: &[u8] = b"</PRE>\n</BODY>\n</HTML>\n";

/// NCBI's `m_Program` of a report of blastp's driver: `psiblast`, `deltablast`, `rpsblast`,
/// `phiblastp` (PHI-BLAST's formatter: its version line and the Gapped BLAST reference), or
/// `blastp` for any other name (its tasks).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:94
pub(crate) fn blastp_family_program(program: &str) -> &str {
    match program {
        "psiblast" | "deltablast" | "rpsblast" | "phiblastp" => program,
        _ => "blastp",
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:125-138
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:5088-5340 (WrapIt, fWrap_FlatFile)
// Breakpoint priority (`EScore`): forced < punctuation < comma < space < newline;
// keep the rightmost candidate position past the line start with score at least the best seen.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:288-293
// `NStr::Wrap` measures the `std::string` in bytes, so a line can end inside a UTF-8
// sequence (`\xe6\xbc` and `\xa2` on two lines). Each line and its newline are NCBI's
// insertions (`cli::insert`).
fn write_flatfile_wrapped<W: Write + ?Sized>(
    writer: &mut W,
    text: &[u8],
    width: usize,
) -> io::Result<()> {
    write_flatfile_wrapped_with(writer, text, width, TextFacts::of(text))
}

/// Whether a text holds a newline or a backspace, which `write_flatfile_wrapped_with` needs to know (a text
/// without either has a column for each byte and no line of its own).
#[derive(Clone, Copy)]
pub(crate) struct TextFacts {
    /// The text holds a `\n`.
    pub(crate) newlines: bool,
    /// The text holds a backspace (8).
    pub(crate) backspaces: bool,
}

impl TextFacts {
    /// The facts of `text`.
    pub(crate) fn of(text: &[u8]) -> Self {
        TextFacts {
            newlines: text.contains(&b'\n'),
            backspaces: text.contains(&8),
        }
    }
}

/// `write_flatfile_wrapped` of a text whose facts (`TextFacts`) are `facts`: the caller of a
/// constant text knows them (`report::reference`).
pub(crate) fn write_flatfile_wrapped_with<W: Write + ?Sized>(
    writer: &mut W,
    text: &[u8],
    width: usize,
    facts: TextFacts,
) -> io::Result<()> {
    let bytes = text;
    let mut pos = 0;
    // NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:5100,5153-5157,5137
    let mut newline = 0;
    while pos < bytes.len() {
        let mut has_backspace = false;
        if newline <= pos {
            newline = if facts.newlines {
                bytes[pos..]
                    .iter()
                    .position(|&c| c == b'\n')
                    .map_or(bytes.len(), |n| pos + n)
            } else {
                bytes.len()
            };
        }
        let (best, best_score) = if !facts.backspaces && width > 0 && newline - pos > width {
            // The scan below on a text without backspaces, from a line start whose next newline
            // is past `width` columns: it reads the columns `pos..=pos + width`, which hold no
            // newline, and ends past them (`column > width`); its break is the last of the
            // highest score, which `last_break` finds from the end.
            last_break(bytes, pos, pos + width)
        } else {
            let pos0 = if newline - pos <= width { newline } else { pos };
            let mut scan = pos0;
            let mut column = 0;
            let mut best = pos;
            let mut best_score = 0;
            while scan < bytes.len() && column <= width {
                let c = bytes[scan];
                let mut score = 0;
                let mut score_pos = scan;
                if c == b'\n' {
                    best = scan;
                    best_score = 4;
                    break;
                }
                if c.is_ascii_whitespace() || c == 11 {
                    score = 3;
                } else if c == b',' && column < width && scan + 1 < bytes.len() {
                    score = 2;
                    score_pos += 1;
                } else if c == b'-' && column < width && scan + 1 < bytes.len() {
                    score = 1;
                    score_pos += 1;
                }
                if score >= best_score && score_pos > pos0 {
                    best = score_pos;
                    best_score = score;
                }
                while scan + 1 < bytes.len() && bytes[scan + 1] == 8 {
                    scan += 1;
                    column = column.saturating_sub(1);
                    has_backspace = true;
                }
                scan += 1;
                column += 1;
            }
            // NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:5260-5266,5277-5300
            // When the remaining bytes fit on the line, extend the break to the end and mark
            // backspace processing so backspaces erase their preceding characters.
            if best_score != 4 && column <= width && best != bytes.len() {
                best = bytes.len();
                has_backspace = true;
            }
            (best, best_score)
        };
        // Eating backspaces leaves a line without them as it is.
        if has_backspace && facts.backspaces {
            let mut line = Vec::with_capacity(best - pos);
            for &c in &bytes[pos..best] {
                if c == 8 {
                    line.pop();
                } else {
                    line.push(c);
                }
            }
            crate::cli::insert(writer, &line)?;
        } else {
            crate::cli::insert(writer, &bytes[pos..best])?;
        }
        crate::cli::insert(writer, b"\n")?;
        pos = best;
        if best_score == 3 {
            while pos < bytes.len() && bytes[pos] == b' ' {
                pos += 1;
            }
            if pos < bytes.len() && bytes[pos] == b'\n' {
                pos += 1;
            }
        }
        if best_score == 4 {
            pos += 1;
        }
        while pos < bytes.len() && bytes[pos] == 8 {
            pos += 1;
        }
    }
    Ok(())
}

/// The break of the line from `pos` of `write_flatfile_wrapped_with`'s scan where its columns
/// `pos..=end` hold no newline and no backspace and the scan ends past `end`: the last of the
/// highest score, the running maximum of `score >= best_score && score_pos > pos0` (`pos0` is
/// `pos`): a blank after `pos` (score 3, the line ends before it), else a `,` or else a `-` before
/// `end` (scores 2 and 1, the line ends after it), else `end` itself (score 0: every column after
/// `pos` scores 0, `end` last).
fn last_break(bytes: &[u8], pos: usize, end: usize) -> (usize, i32) {
    let blank = |c: &u8| c.is_ascii_whitespace() || *c == 11;
    if let Some(at) = bytes[pos + 1..=end].iter().rposition(blank) {
        return (pos + 1 + at, 3);
    }
    if let Some(at) = bytes[pos..end].iter().rposition(|&c| c == b',') {
        return (pos + at + 1, 2);
    }
    if let Some(at) = bytes[pos..end].iter().rposition(|&c| c == b'-') {
        return (pos + at + 1, 1);
    }
    (end, 0)
}

/// The outfmt 0 prolog of blastp (the version, the references and the database), which
/// NCBI writes before it reads the first query batch (c++/src/algo/blast/format/blast_format.cpp, `PrintProlog`).
pub fn write_blastp_pairwise_prolog<W: ReportWrite>(
    writer: &mut W,
    version: &str,
    program: &str,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
    database: Option<&PairwiseDatabase>,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    write_prolog(
        writer,
        blastp_family_program(program),
        version,
        false,
        false,
        false,
        html,
    )?;
    if let Some(database) = database {
        return write_blast_database_header(writer, database);
    }
    // The blank lines before the first query are the query's (as TBLASTX's prolog).
    write_blastp_database_header_spacing(
        writer,
        database_name,
        database_num_sequences,
        database_total_letters,
        1,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:511-538
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:428-436
/// The `Database:` lines of the prolog for the database of a `-db` search: the titles of the
/// databases of its list joined with `; ` (`PairwiseDatabase::new`), wrapped at 68, then the
/// summed counts and one blank line. Before them, the domain database's lines of deltablast's
/// `-show_domain_hits` (`PairwiseDatabase::domain`), after two more blank lines and
/// `Conserved Domain `.
fn write_blast_database_header<W: ReportWrite>(
    writer: &mut W,
    database: &PairwiseDatabase,
) -> io::Result<()> {
    if let Some(domain) = database.domain.as_deref() {
        write!(writer, "\n\nConserved Domain ")?;
        write_blast_database_header(writer, domain)?;
    }
    write!(writer, "Database: ")?;
    write_flatfile_wrapped(writer, &database.definition, 68)?;
    if let Some(first) = database.databases.first() {
        write_masked_using(writer, "", first)?;
    }
    writeln!(
        writer,
        "           {} sequences; {} total letters",
        crate::ncbi_str::int8_with_commas(database.num_sequences),
        crate::ncbi_str::int8_with_commas(database.total_letters)
    )?;
    writeln!(writer)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:525-553
/// The `Masked using:` line of a database searched with database masking (`indent` before it:
/// none in the prolog, two spaces in the epilog), not wrapped; nothing without it.
fn write_masked_using<W: ReportWrite>(
    writer: &mut W,
    indent: &str,
    database: &DatabaseInfo,
) -> io::Result<()> {
    if database.filt_algorithm_name.is_empty() {
        return Ok(());
    }
    write!(
        writer,
        "{indent}Masked using: '{}'",
        database.filt_algorithm_name
    )?;
    if !database.filt_algorithm_options.is_empty() {
        write!(writer, ", options: '{}'", database.filt_algorithm_options)?;
    }
    // An insertion of `endl` (align_format_util.cpp:531, :551): a flush.
    crate::report::ostream::ncbi_endl(writer)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:541-574
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2250-2267
/// The database blocks of the epilog, one per database of the list, and the blank lines
/// before the matrix line (as `write_final_database_report`). Before them, `Conserved Domain`
/// and the blocks of the domain database of deltablast's `-show_domain_hits`
/// (`PairwiseDatabase::domain`).
fn write_final_database_block<W: ReportWrite>(
    writer: &mut W,
    database: &PairwiseDatabase,
) -> io::Result<()> {
    if let Some(domain) = database.domain.as_deref() {
        write!(writer, "Conserved Domain")?;
        write_epilog_databases(writer, domain)?;
    }
    write_epilog_databases(writer, database)?;
    writeln!(writer)?;
    writeln!(writer)
}

/// The epilog's block of each database of the list of `database`, each with a blank line after
/// it (`write_final_database_block`).
fn write_epilog_databases<W: ReportWrite>(
    writer: &mut W,
    database: &PairwiseDatabase,
) -> io::Result<()> {
    for database in &database.databases {
        write!(writer, "  Database: ")?;
        write_flatfile_wrapped(writer, &database.definition, 68)?;
        write_masked_using(writer, "  ", database)?;
        writeln!(writer, "    Posted date:  {}", database.date)?;
        writeln!(
            writer,
            "  Number of letters in database: {}",
            crate::ncbi_str::int8_with_commas(database.total_letters)
        )?;
        writeln!(
            writer,
            "  Number of sequences in database:  {}",
            crate::ncbi_str::int_with_commas(database.num_sequences)
        )?;
        writeln!(writer)?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:533-538
fn write_blastp_database_header_spacing<W: Write>(
    writer: &mut W,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
    trailing: usize,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:513-525
    write!(writer, "Database: ")?;
    write_flatfile_wrapped(writer, &ensure_trailing_period(database_name), 68)?;
    writeln!(
        writer,
        "           {} sequences; {} total letters",
        crate::ncbi_str::int8_with_commas(database_num_sequences),
        crate::ncbi_str::int8_with_commas(database_total_letters)
    )?;
    for _ in 0..trailing {
        writeln!(writer)?;
    }
    Ok(())
}

/// The `Query=` block of a query of title `query_title` and length `query_length`, as NCBI's
/// insertions (`cli::insert`; the organism report's stream counts them, outfmt 0's buffers them).
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:729
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:741-745
pub(crate) fn write_blastp_query_header<W: Write + ?Sized>(
    writer: &mut W,
    query_title: &[u8],
    query_length: usize,
    html: bool,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:732-734
    // The ID of a local query is not shown (`believe_query` false), so the line is the
    // title, raw (no decoding), without the white space at its ends.
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:724-731
    // `-html` (D4 of the T4 survey): the label in bold and the line HTML-encoded and wrapped
    // with `fWrap_HTMLPre` (`x_WrapOutputLine`, `report::html::write_html_wrapped`).
    if html {
        crate::cli::insert(writer, b"<b>Query=</b> ")?;
        super::html::write_html_wrapped(writer, truncate_spaces(query_title), 68)?;
    } else {
        crate::cli::insert(writer, b"Query")?;
        crate::cli::insert(writer, b"= ")?;
        write_flatfile_wrapped(writer, truncate_spaces(query_title), 68)?;
    }
    crate::cli::insert(writer, b"\nLength=")?;
    crate::cli::insert(writer, query_length.to_string().as_bytes())?;
    crate::cli::insert(writer, b"\n")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1470-1476
/// The result set's heading line that starts a query's report in outfmt 0 to 4
/// (`PrintOneResultSet`), before the query's Bioseq is looked up: psiblast's and deltablast's
/// `Results from round N`, deltablast's `Results from domain search`; nothing for `None`. The one
/// writer of it, for the preamble (`write_query_preamble`) and for a query that the scope does not
/// resolve, whose report ends after it.
pub(crate) fn write_section_heading<W: Write + ?Sized>(
    writer: &mut W,
    section: Option<SectionHeading>,
) -> io::Result<()> {
    match section {
        Some(section) => section.write(writer),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1476
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1489-1494
/// The start of a query's report in outfmt 0 to 4 (`PrintOneResultSet`), the one writer of it:
/// the result set's heading line (`write_section_heading`), two line feeds and the query's
/// `Query=` block (`write_blastp_query_header`).
pub(crate) fn write_query_preamble<W: Write + ?Sized>(
    writer: &mut W,
    section: Option<SectionHeading>,
    query_title: &[u8],
    query_length: usize,
    html: bool,
) -> io::Result<()> {
    write_section_heading(writer, section)?;
    writer.write_all(b"\n\n")?;
    write_blastp_query_header(writer, query_title, query_length, html)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1510-1514
fn write_no_hits_found<W: Write>(writer: &mut W) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1510-1514
    // Write `kNoHitsFound` between `"***** "` and `" *****"`, after two newlines and followed by three newlines.
    writeln!(writer)?;
    writeln!(writer)?;
    writeln!(writer, "***** No hits found *****")?;
    writeln!(writer)?;
    writeln!(writer)?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-477
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180,204-208:
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:451-478 and
// c++/src/objtools/align_format/align_format_util.cpp:581-613:
// PrintKAParameters emits both -1 Karlin blocks with no Gumbel columns.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:477-478
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1491-1491
fn write_tblastn_unsearched_query_footer_spacing<W: crate::report::ostream::ReportWrite>(
    writer: &mut W,
    trailing: bool,
) -> io::Result<()> {
    // `x_PrintOneQueryFooter`'s first `NcbiEndl` flushes the stream.
    crate::report::ostream::ncbi_endl(writer)?;
    writeln!(writer, "Lambda      K        H")?;
    for _ in 0..3 {
        write_ncbi_ka_field(writer, -1.0)?;
    }
    writeln!(writer)?;
    writeln!(writer)?;
    writeln!(writer, "Gapped")?;
    writeln!(writer, "Lambda      K        H")?;
    for _ in 0..3 {
        write_ncbi_ka_field(writer, -1.0)?;
    }
    writeln!(writer)?;
    writeln!(writer)?;
    writeln!(writer, "Effective search space used: 0")?;
    if trailing {
        writeln!(writer)?;
        writeln!(writer)?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2266-2268
// Observed, not taken from a library's source: inserting a null `const char*` into NCBI's
// stream sets `badbit` (see `write_matrix_line`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:96-103
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:73-83 (cited at
// `rps_search::volumes::search_sets`: `CreateRpsStructures` names the database's matrix in the
// options of each RPS query batch it sets up)
/// The epilog's matrix line after its blank lines (`options.GetMatrixName()`). `None`: the
/// options name no matrix, as RPS-BLAST's (`CBlastRPSOptionsHandle` sets none) before a query
/// batch's set-up names the database's; the null `const char*` sets `badbit` on the formatter's
/// stream, which throws (`ReportWrite::badbit`): the report ends after `Matrix: ` (NCBI BLAST+
/// 2.17.0: rpsblast and rpstblastn with an empty pipe, outfmt 0 to 4, exit status 6).
fn write_matrix_line(writer: &mut impl ReportWrite, matrix_name: Option<&str>) -> io::Result<()> {
    writer.write_all(b"Matrix: ")?;
    let Some(name) = matrix_name else {
        return writer.badbit();
    };
    writeln!(writer, "{name}")
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:503-579
//
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2258-2285
fn write_blastp_final_footer<W: ReportWrite>(
    writer: &mut W,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    match database {
        Some(database) => write_final_database_block(writer, database)?,
        None => write_final_database_report(
            writer,
            &report.database_name,
            report.database_num_sequences,
            report.database_total_letters,
        )?,
    }
    write_matrix_line(writer, report.matrix_name.as_deref())?;
    if report.gapped {
        write_gap_penalties(writer, report.gap_open, 2 * i64::from(report.gap_extend))?;
    }
    write_epilog_end(
        writer,
        report.word_threshold,
        report.window_size as i64,
        html,
    )
}

/// The `Gap Penalties` line of `CBlastFormat::PrintEpilog` of formats 0-4, the one place of it for
/// every program, which writes it in a gapped search (`GetGappedMode()`): the existence cost, an
/// `int`, then the extension, a double (the extension cost, or BLASTN's value for an extension
/// cost of 0, `write_blastn_final_footer`) written with the stream's default format (`%g` with
/// precision 6, `cpp_default_double`): an extension cost of 999999 is `999999`, one of 1000000
/// `1e+06`, one of 1234567 `1.23457e+06` (NCBI BLAST+ 2.17.0: rows `db.gpx.*` for 1000000 and
/// 1234567, a probe for 999999). The protein programs take only the costs of their matrix's table
/// (`Blast_KarlinBlkGappedLoadFromTables`), all below 1000000, which both forms write alike.
/// The extension is a whole or half number, given in halves (`extension_halves`, twice it) and
/// written from its exact digits (`g_of_halves`), the same text without float formatting.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2270-2280
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_options.hpp:415-418
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3576-3646
fn write_gap_penalties<W: Write + ?Sized>(
    writer: &mut W,
    gap_open: i32,
    extension_halves: i64,
) -> io::Result<()> {
    let extension = g_of_halves(extension_halves);
    write!(writer, "Gap Penalties: Existence: {gap_open}, Extension: ")?;
    writer.write_all(extension.bytes())?;
    writer.write_all(b"\n")
}

/// The end of `CBlastFormat::PrintEpilog` of formats 0-4, the one place of the end of their output
/// for every program: the word threshold's and the window's lines, each when it is not 0
/// (BLASTN's threshold is 0 for every task, BLAST_WORD_THRESHOLD_BLASTN and
/// BLAST_WORD_THRESHOLD_MEGABLAST, blast_options.h). `GetWordThreshold()` is a double, written
/// with the stream's default format (`cpp_default_double`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2281-2292
/// The two lines, then, for an HTML report (`html`, `-html`), the end of its `<PRE>`, body and
/// document (`HTML_SUFFIX`).
fn write_epilog_end<W: Write + ?Sized>(
    writer: &mut W,
    word_threshold: f64,
    window_size: i64,
    html: bool,
) -> io::Result<()> {
    if word_threshold != 0.0 {
        writeln!(
            writer,
            "Neighboring words threshold: {}",
            cpp_default_double(word_threshold)
        )?;
    }
    if window_size != 0 {
        writeln!(writer, "Window for multiple hits: {window_size}")?;
    }
    if html {
        writer.write_all(HTML_SUFFIX)?;
    }
    Ok(())
}

/// The database block of the epilog and the blank lines before the matrix line
/// (align_format_util.cpp:503-579 and blast_format.cpp:2258-2262, cited at
/// `write_blastp_final_footer`).
fn write_final_database_report<W: Write>(
    writer: &mut W,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:543-544
    write!(writer, "  Database: ")?;
    write_flatfile_wrapped(writer, &ensure_trailing_period(database_name), 68)?;
    writeln!(writer, "    Posted date:  Unknown")?;
    writeln!(
        writer,
        "  Number of letters in database: {}",
        crate::ncbi_str::int8_with_commas(database_total_letters)
    )?;
    writeln!(
        writer,
        "  Number of sequences in database:  {}",
        crate::ncbi_str::int_with_commas(i32::try_from(database_num_sequences).unwrap_or(0))
    )?;
    writeln!(writer)?;
    writeln!(writer)?;
    writeln!(writer)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:387-441
//
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1520-1589
/// The report of `queries`: each query's section and the epilog when `epilog` is set. The prolog
/// is not part of it: the search writes it before the first query batch, as NCBI does
/// (`write_blastp_pairwise_prolog`, the driver's `write_pairwise_prologs`). `query_gapped_k` is
/// rpsblast's gapped K of each query's footer (`rps_search::engine::batch_gapped_k`), `None` for
/// blastp and psiblast (the report's `gapped_karlin`).
pub fn write_blastp_pairwise_report<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    writer: &mut W,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: &[Arc<[u8]>],
    parsed_subjects: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    subject_sources: &[super::defline::SourceTaxname],
    report: &BlastpPairwiseReport,
    query_gapped_k: Option<&[f64]>,
    database: Option<&PairwiseDatabase>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    epilog: bool,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    loads: &crate::report::db_subject::HitLoads,
) -> io::Result<()> {
    write_blastp_pairwise_window(
        hits,
        0..queries.len(),
        writer,
        config,
        queries,
        query_titles,
        subject_titles,
        parsed_subjects,
        subject_sources,
        // A search's HSPs skip none (`BlastpSections::subject_oids`).
        None,
        report,
        query_gapped_k,
        database,
        probe,
        warnings,
        epilog,
        x_pool,
        None,
        None,
        loads,
        FoundRecords::default(),
    )
}

/// The queries `query_range` of a BLASTP pairwise report, whose `hits` are those queries' (the
/// rows of a caller that makes them a window of queries at a time, as BLASTN's and TBLASTX's
/// do, `x_pairwise_par::query_windows`): the epilog with its last query (the prolog is the
/// search's, `write_blastp_pairwise_report`). `anchored`: the sequences of the query-anchored
/// sections (`config.view` of outfmt 1 to 4; `None` for outfmt 0).
#[allow(clippy::too_many_arguments)]
pub fn write_blastp_pairwise_window<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    query_range: std::ops::Range<usize>,
    writer: &mut W,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: &[Arc<[u8]>],
    parsed_subjects: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    subject_sources: &[super::defline::SourceTaxname],
    // The OIDs of a database's subjects by subject index (`BlastpSections::subject_oids`).
    subject_oids: Option<&[u32]>,
    report: &BlastpPairwiseReport,
    query_gapped_k: Option<&[f64]>,
    database: Option<&PairwiseDatabase>,
    probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    epilog: bool,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    // The rows' masks of `hits` under `-html` (`HtmlRowMasks`; `None` without).
    row_masks: Option<&[super::query_anchored::HspMasks]>,
    loads: &crate::report::db_subject::HitLoads,
    // The found queries' records in their subjects' places (`FoundRecords`; empty without).
    found: FoundRecords<'_>,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(writer);
    let writer = &mut buffered;

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // Each hit keeps its index in `hits` (the final result order), which identifies it
    // to the probe.
    let mut hits_by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); query_range.len()];
    for (hsp_index, hit) in hits.iter().enumerate() {
        if let Some(bucket) = (hit.hit.q_idx as usize)
            .checked_sub(query_range.start)
            .and_then(|offset| hits_by_query.get_mut(offset))
        {
            bucket.push((hsp_index, hit));
        }
    }

    // The queries' reports, on `x_pool` with LOSAT_X_PAIRWISEPAR (`x_pairwise_par`).
    super::x_pairwise_par::write(
        writer,
        &BlastpSections {
            config,
            queries,
            query_titles,
            report,
            query_gapped_k,
            database,
            parsed_subjects,
            subject_sources,
            subject_oids,
            anchored,
            row_masks: HtmlRowMasks::new(row_masks, 0),
            loads,
            found,
        },
        query_range.start,
        &hits_by_query,
        subject_titles,
        probe,
        warnings.as_deref_mut(),
        x_pool,
    )?;
    // The warnings after the last query's report (`QueryWarnings::after_last_query`).
    if let Some(warnings) = warnings.filter(|_| query_range.end == queries.len()) {
        warnings.after_last_query(queries.len(), writer)?;
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:294-295
    // A search that stops at a query batch (`Empty CBlastQueryVector` with `-query_loc`)
    // writes no epilog.
    if !(epilog && query_range.end == queries.len()) {
        return writer.flush();
    }

    write_blastp_epilog(writer, report, database, config.html.is_some())?;
    writer.flush()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2249-2285
/// The epilog of BLASTP's and TBLASTN's reports: the blank lines before it (two insertions of
/// `NcbiEndl`, each a flush), then the footer.
pub(crate) fn write_blastp_epilog<W: ReportWrite>(
    writer: &mut W,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    crate::report::ostream::ncbi_endl(writer)?;
    crate::report::ostream::ncbi_endl(writer)?;
    write_blastp_final_footer(writer, report, database, html)
}

/// The parts of one query's BLASTP pairwise report (`x_pairwise_par::QuerySections`).
struct BlastpSections<'a> {
    config: &'a PairwiseConfig,
    queries: &'a [BlastpPairwiseQuery],
    query_titles: &'a [Arc<[u8]>],
    report: &'a BlastpPairwiseReport,
    /// rpsblast's gapped K by query (`write_blastp_pairwise_report`).
    query_gapped_k: Option<&'a [f64]>,
    database: Option<&'a PairwiseDatabase>,
    /// The subjects with parsed Seq-ids by subject (empty without them).
    parsed_subjects: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// The sources of the others' Bioseqs by subject (`stored_source`; empty without them).
    subject_sources: &'a [super::defline::SourceTaxname],
    /// The OIDs of a database's subjects by subject: a sequence without parsed Seq-ids is
    /// `BL_ORD_ID:<oid>` in the line in place of an alignment (`write_blastp_subject_part`) and in
    /// the `-html` Dense-segs' Seq-id texts (`alignment_id_texts`). blast_formatter's (its runs'
    /// OIDs, `run_values`); `None` for a search, whose HSPs skip none and convert.
    subject_oids: Option<&'a [u32]>,
    /// The sequences of the query-anchored sections (outfmt 1 to 4).
    anchored: Option<&'a dyn super::query_anchored::ReportSequences>,
    /// The rows' masks of the HSPs under `-html` (outfmt 0).
    row_masks: HtmlRowMasks<'a>,
    /// What the reports' loads do at each subject, by subject (`thrown_load`).
    loads: &'a crate::report::db_subject::HitLoads,
    /// The found queries' records in their subjects' places (`FoundRecords`).
    found: FoundRecords<'a>,
}

/// The HSPs of a query-anchored section (outfmt 1 to 4), added to `hsps`: the first
/// `num_alignments` subjects of the query's sorted hits (`QueryGroup::aligned`), each with all its
/// HSPs in their order. An HSP's Dense-seg is its Seq-align's, which `segments_of` makes and gives
/// its rows' strands and query frame of (`seqalign::protein_row_segments`,
/// `nucleotide_row_segments`, `translated_row_segments`); `is_query` tells the subject that is the
/// query's own Bioseq. An HSP of a subject whose Bioseq NCBI's scope does not get (`parsed`, by
/// subject index: `ParsedSubject::empty_handle`) is left out, its hit counted among the first
/// `num_alignments`. Each HSP is in the row of its own subject's Bioseq (`CAlnMix` tells its
<<<<<<< ours
/// sequences apart by Bioseq handle; `HitRows`): the subjects shown in one hit (`joins`) share
/// the hit's row where they are copies of one record (one Bioseq for NCBI's scope), but a
/// `-subject` record and a subject of blast_formatter's hits are each their own
/// (`db_subject::rank_is_own_bioseq`), and so is a database sequence whose loads give a Bioseq of
/// its own (a Seq-align id of its own handle, `loads`); a subject whose load gives the Bioseq that
/// another subject loads as its own (`HitLoads::anchored_row`) puts its HSPs in that subject's
/// row. `found`: the records that the report of the section's query
||||||| base
/// sequences apart by Bioseq handle; `HitRows`): the subjects shown in one hit (`joins`) share
/// the hit's row where they are copies of one record (one Bioseq for NCBI's scope), but a
/// `-subject` record is its own (`db_subject::joins_in_hit`), and so is a database sequence whose
/// loads give a Bioseq of its own (a Seq-align id of its own handle, `loads`); a subject whose
/// load gives the Bioseq that another subject loads as its own (`HitLoads::anchored_row`) puts
/// its HSPs in that subject's row. `found`: the records that the report of the section's query
=======
/// sequences apart by Bioseq handle; `HitRows`): the subjects shown in one hit (`joins`, and the
/// reread after a sort, `rejoins`) share the hit's row where they are copies of one record (one
/// Bioseq for NCBI's scope), but a `-subject` record is its own (`db_subject::joins_in_hit`), and
/// so is a database sequence whose record or loads give a Bioseq of its own (a Seq-align id of
/// its own handle, `db_subject::rank_own_bioseq_in_hit`, `loads`); a subject whose
/// load gives the Bioseq that another subject loads as its own (`HitLoads::anchored_row`) puts
/// its HSPs in that subject's row. `found`: the records that the report of the section's query
>>>>>>> theirs
/// writes in its subjects' places (`FoundRecords`, as `section_hsps_of` reads them): a subject
/// whose own record finds no Bioseq but whose Seq-align id the scope of the query finds as a query
/// is that query's Bioseq there, and is not left out.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
fn section_hsps(
    hsps: super::query_anchored::Hsps,
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    (parsed, found, loads): (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    segments_of: impl FnMut(
        HspIndex,
        &PairwiseHit,
        &mut super::serial::seqalign::Segments,
    ) -> super::query_anchored::HspStrands,
) -> super::query_anchored::Hsps {
    section_hsps_of(
        hsps,
        num_alignments,
        group,
        (parsed, found, loads),
        is_query,
        |_| super::query_anchored::SeqKey::Query,
        segments_of,
    )
}

/// `section_hsps` whose HSPs' query rows are the sequences `query_of` gives by the HSPs' indices
/// in the report's hits (`query_anchored::Hsp::query`, `ReportSequences::hsp_query`). `found`:
/// the records that the report of the section's query reads in their subjects' places in
/// `parsed` (`FoundRecords::parsed_of`: a found query's, or the holder's whose record that
/// query's batch writes, line DBID hlb), which the writer and the models asked before the
/// reports read alike (`blastp_section_aborts`, `blastp_section_frees`, BLASTN's
/// `section_aborts` of `blastn_section_hsps`, and the translated sections'
/// `anchored_section_stop`); `loads`: the loads of the writer's call (`HitLoads::anchored_row_in`
/// in the scope of the section's query). The subjects that the scope finds as one query Bioseq
/// (the section's own query or another) have one row, the first aligned one's, as a holder's
/// copies do.
#[allow(clippy::too_many_arguments)]
fn section_hsps_of(
    mut hsps: super::query_anchored::Hsps,
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    (parsed, found, loads): (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    query_of: impl Fn(HspIndex) -> super::query_anchored::SeqKey,
    mut segments_of: impl FnMut(
        HspIndex,
        &PairwiseHit,
        &mut super::serial::seqalign::Segments,
    ) -> super::query_anchored::HspStrands,
) -> super::query_anchored::Hsps {
    let mut segments = super::serial::seqalign::Segments::default();
    let aligned = group.aligned(num_alignments);
    // The records that the report of the section's query writes (a found query's, or a
    // holder's where its batch's scope gives one, line DBID hlb), and the loads of that scope.
    let q_idx = group_query(group);
    let shown = if found.is_empty() {
        std::borrow::Cow::Borrowed(parsed)
    } else {
        found.parsed_of(parsed, q_idx)
    };
    // The row of the query row's subject (blast_formatter's query of a subject's Bioseq), kept
    // for the HSPs after it.
    let mut query_row: Option<(u32, u32)> = None;
    // The one row of the subjects that are the query's own Bioseq: the first of them.
    let mut query_bioseq_row: Option<u32> = None;
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:226-258
    // The first aligned subject of each query Bioseq that NCBI's scope finds in subjects' places
    // (by its Seq-ids, `ParsedSubject::record_bioseq_ids`): `x_IdentifyAlnMixSeq` keys a row's
    // `CAlnMixSeq` by its Bioseq handle, so every subject found as one query, a joined one too,
    // is that one sequence, its `m_SeqId` the first's (line RG-KB item X7-3 PR-D review D6b
    // MEDIUM-1). Empty, and asked one test per subject, where the scope finds none
    // (`FoundRecords::record`).
    let mut found_rows: rustc_hash::FxHashMap<&[crate::seqid::ParsedSeqId], u32> =
        rustc_hash::FxHashMap::default();
    let is_found = |s_idx: u32| found.query_ids(q_idx, s_idx).is_some();
    let rows = HitRows {
        group,
        aligned,
        parsed,
        loads: loads.map(|loads| (loads, q_idx)),
        found: &is_found,
    };
<<<<<<< ours
    for &s_idx in aligned {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
        if finds_no_bioseq(&shown, s_idx) {
            continue;
        }
        debug_assert!(
            rows.loads.is_none_or(
                |(loads, query)| loads.anchored_row_in(query, s_idx as usize) != Some(None)
            ),
            "a subject whose row LOSAT does not name is refused before the report"
        );
        // The hit's row: that of the Bioseq of its subject's own HSPs.
        let bioseq = rows.bioseq(s_idx, s_idx);
        let mut row = match found_ids(s_idx) {
            Some(ids) => *found_rows.entry(ids).or_insert(s_idx),
            None if bioseq == s_idx => s_idx,
            None => rows.row(bioseq),
        };
        // The query's own Bioseq is one sequence too, whichever subjects are found as it.
        if is_query(s_idx) {
            row = *query_bioseq_row.get_or_insert(row);
            hsps.set_query_bioseq(row);
        }
||||||| base
    for &s_idx in aligned {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
        if finds_no_bioseq(&shown, s_idx) {
            continue;
        }
        debug_assert!(
            rows.loads.is_none_or(
                |(loads, query)| loads.anchored_row_in(query, s_idx as usize) != Some(None)
            ),
            "a subject whose row LOSAT does not name is refused before the report"
        );
        // The hit's row: that of the Bioseq of its subject's own HSPs.
        let bioseq = rows.bioseq(s_idx, s_idx);
        let row = match found_ids(s_idx) {
            Some(ids) => *found_rows.entry(ids).or_insert(s_idx),
            None if bioseq == s_idx => s_idx,
            None => rows.row(bioseq),
        };
        // The query's own Bioseq is one sequence too, whichever subjects are found as it.
        if is_query(s_idx) {
            hsps.set_query_bioseq(row);
        }
=======
    for &key in aligned {
        let hit_subject = group.description_subject(key);
>>>>>>> theirs
        // The subject of the hit that NCBI's scope loads first, kept for the HSPs after it.
        let mut loaded: Option<u32> = None;
        // The last HSP's subject with its row (`None`: the scope finds no Bioseq for it).
        let mut last: Option<(u32, Option<u32>)> = None;
        for (hit, &hsp) in group.subject_hits[&key]
            .iter()
            .zip(&group.subject_hit_indices[&key])
        {
            let own = hit.hit.s_idx;
            let row = match last {
                Some((before, row)) if before == own => row,
                _ => {
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
                    let row = (!finds_no_bioseq(&shown, own)).then(|| {
                        debug_assert!(
                            rows.loads.is_none_or(|(loads, query)| {
                                loads.anchored_row_in(query, own as usize) != Some(None)
                            }),
                            "a subject whose row LOSAT does not name is refused before the report"
                        );
                        if let Some(ids) = found.query_ids(q_idx, own) {
                            return *found_rows.entry(ids).or_insert(own);
                        }
                        let head = *loaded.get_or_insert_with(|| rows.first_loaded(key));
                        match rows.bioseq(head, own) {
                            // The hit's own row (no walk over the section's hits).
                            bioseq if bioseq == head && head == hit_subject => bioseq,
                            bioseq => rows.row(bioseq),
                        }
                    });
                    // The query's own Bioseq is one sequence too, whichever subjects are found as
                    // it, in whichever hit.
                    if let Some(row) = row.filter(|_| is_query(own)) {
                        hsps.set_query_bioseq(row);
                    }
                    last = Some((own, row));
                    row
                }
            };
            let Some(row) = row else {
                continue;
            };
            let strands = segments_of(hsp, hit, &mut segments);
            // A query row that is a subject's Bioseq has that subject's row (as a subject does).
            let query = match query_of(hsp) {
                super::query_anchored::SeqKey::Subject(subject) => {
                    super::query_anchored::SeqKey::Subject(match query_row {
                        Some((of, row)) if of == subject => row,
                        _ => {
                            let row = rows.row(rows.bioseq(subject, subject));
                            query_row = Some((subject, row));
                            row
                        }
                    })
                }
                query => query,
            };
<<<<<<< ours
            // An HSP of another subject shown in this hit (`QueryGroup::new`'s `joins`) is in the
            // hit's row where its Bioseq is the hit's, else in that of its own Bioseq, which can
            // be the query's (rows `wkfl3_dbself_1` and `wkfl3_subself_1`: a hit that names
            // another sequence, then the query's by a matching id).
            let own = hit.hit.s_idx;
            let row = match shown_row {
                _ if own == s_idx => row,
                Some((of, row)) if of == own => row,
                _ => {
                    let mut own_row = match found_ids(own) {
                        Some(ids) => *found_rows.entry(ids).or_insert(own),
                        None => {
                            let head = *loaded.get_or_insert_with(|| rows.first_loaded(s_idx));
                            match rows.bioseq(head, own) {
                                of_own if head == s_idx && of_own == bioseq => row,
                                of_own => rows.row(of_own),
                            }
                        }
                    };
                    if is_query(own) {
                        own_row = *query_bioseq_row.get_or_insert(own_row);
                        hsps.set_query_bioseq(own_row);
                    }
                    shown_row = Some((own, own_row));
                    own_row
                }
            };
||||||| base
            // An HSP of another subject shown in this hit (`QueryGroup::new`'s `joins`) is in the
            // hit's row where its Bioseq is the hit's, else in that of its own Bioseq.
            let own = hit.hit.s_idx;
            let row = match shown_row {
                _ if own == s_idx => row,
                Some((of, row)) if of == own => row,
                _ => {
                    let own_row = match found_ids(own) {
                        Some(ids) => *found_rows.entry(ids).or_insert(own),
                        None => {
                            let head = *loaded.get_or_insert_with(|| rows.first_loaded(s_idx));
                            match rows.bioseq(head, own) {
                                of_own if head == s_idx && of_own == bioseq => row,
                                of_own => rows.row(of_own),
                            }
                        }
                    };
                    if is_query(own) {
                        hsps.set_query_bioseq(own_row);
                    }
                    shown_row = Some((own, own_row));
                    own_row
                }
            };
=======
>>>>>>> theirs
            hsps.push_dense_seg(
                query,
                row,
                segments.stored_starts(),
                segments.lens(),
                0,
                0,
                strands,
            );
        }
    }
    hsps
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// The rows of a query-anchored section (`aligned`, the hits that it shows): `CAlnMix` tells its
/// sequences apart by Bioseq handle, so the HSPs of one Bioseq share a row, whichever hit shows
/// them, and a hit's HSPs of two Bioseqs are two rows (`section_hsps_of`).
struct HitRows<'g, 'h> {
    group: &'g super::x_pairwise_par::QueryGroup<'h>,
<<<<<<< ours
    aligned: &'g [u32],
    /// The subjects' own records (`db_subject::rank_is_own_bioseq`), by subject.
||||||| base
    aligned: &'g [u32],
    /// The subjects' own records (`db_subject::rank_is_record`), by subject.
=======
    aligned: &'g [HitKey],
    /// The subjects' own records (`db_subject::rank_own_bioseq_in_hit`), by subject.
>>>>>>> theirs
    parsed: &'g [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// The loads of the writer's call with the section's query (`HitLoads::anchored_row_in` in
    /// the scope of that query's batch, line DBID hlb).
    loads: Option<(&'g crate::report::db_subject::HitLoads, usize)>,
    /// Whether the scope finds the subject as a query (`section_hsps_of`'s `found_rows`: that
    /// query's Bioseq, whatever row the loads note for the subject).
    found: &'g dyn Fn(u32) -> bool,
}

impl HitRows<'_, '_> {
    /// The Bioseq of the HSPs of the subject `own` shown in the hit whose first subject that the
<<<<<<< ours
    /// scope loads is `head` (`own` itself for that one), as the subject whose row holds them: a
    /// `-subject` record, or a subject of blast_formatter's hits, shown in another's hit is its own
    /// Bioseq for NCBI's scope (`db_subject::rank_is_own_bioseq`; whether a subject is one is its
    /// own record's: a found query's record in a database subject's place,
    /// `ParsedSubject::of_record`, stands for the one Bioseq that its copies' Seq-align id gives,
    /// and a holder's is a database sequence's); else the one its loads give
    /// (`HitLoads::anchored_bioseq_in`: the row they note, else its own where the batch's
    /// prefetch loaded the subjects, else the hit's where they were read one by one); without
    /// loads, the hit's.
||||||| base
    /// scope loads is `head` (`own` itself for that one), as the subject whose row holds them: a `-subject` record shown in
    /// another record's hit is its own Bioseq for NCBI's scope (`db_subject::joins_in_hit`;
    /// whether a subject is one is its own record's: a found query's record in a database
    /// subject's place, `ParsedSubject::of_record`, stands for the one Bioseq that its copies'
    /// Seq-align id gives, and a holder's is a database sequence's); else the one its loads give
    /// (`HitLoads::anchored_bioseq_in`: the row they note, else its own where the batch's
    /// prefetch loaded the subjects, else the hit's where they were read one by one); without
    /// loads, the hit's.
=======
    /// scope loads is `head` (`own` itself for that one), as the subject whose row holds them: a
    /// `-subject` record shown in another record's hit is its own Bioseq for NCBI's scope
    /// (`db_subject::joins_in_hit`; whether a subject is one is its own record's: a found query's
    /// record in a database subject's place, `ParsedSubject::of_record`, stands for the one
    /// Bioseq that its copies' Seq-align id gives, and a holder's is a database sequence's); else
    /// the one whose row its loads note (`HitLoads::anchored_row_in`: every subject of an aligned
    /// hit loads by its own Seq-align id, so a copy of one handle has one); else its own where its
    /// record is another Bioseq than `head`'s (`db_subject::rank_own_bioseq_in_hit`: a database
    /// sequence that is no copy of it or has another Seq-align id, which a load of its own
    /// handle gives, or a Bioseq that blast_formatter finds by a Seq-align's own id); else that of
    /// `head`, whose copies are one.
>>>>>>> theirs
    fn bioseq(&self, head: u32, own: u32) -> u32 {
        if own != head && crate::report::db_subject::rank_is_own_bioseq(self.parsed, own as usize) {
            return own;
        }
        let noted = |subject: u32| {
            let (loads, query) = self.loads?;
            let row = loads.anchored_row_in(query, subject as usize).flatten()?;
            u32::try_from(row).ok()
        };
        noted(own).unwrap_or_else(|| {
            let is_own = own == head
                || crate::report::db_subject::rank_own_bioseq_in_hit(
                    self.parsed,
                    head as usize,
                    own as usize,
                );
            if is_own {
                own
            } else {
                noted(head).unwrap_or(head)
            }
        })
    }

    /// The subject of the hit `key` that NCBI's scope loads first: that of its first HSP
    /// (`QueryGroup::description_subject`), or, where the scope finds that one as a query and
    /// loads nothing for it, the first other one that it loads (the first HSP's where it finds
    /// them all).
    fn first_loaded(&self, key: HitKey) -> u32 {
        let first = self.group.description_subject(key);
        if !(self.found)(first) {
            return first;
        }
        self.group.subject_hits[&key]
            .iter()
            .map(|shown| shown.hit.s_idx)
            .find(|&own| !(self.found)(own))
            .unwrap_or(first)
    }

    /// The subject whose row holds the HSPs of the Bioseq `bioseq` (`HitRows::bioseq`) in the
    /// section: `bioseq` where one of its hits starts with it, else the row of the first HSP that
    /// the section shows of `bioseq` itself, else of the first of that Bioseq (the section does
    /// not show `bioseq`: a `-num_alignments` cut, or another query's or batch's row), where an
    /// HSP's row is its hit's where its Bioseq is that of the hit's first subject, else its own
    /// subject. A subject that the scope finds as a query (`found`) is that query's Bioseq and
    /// has none of these rows, also where the loads note one for it.
    fn row(&self, bioseq: u32) -> u32 {
        let starts = |&key: &HitKey| self.group.description_subject(key) == bioseq;
        if !(self.found)(bioseq) && self.aligned.iter().any(starts) {
            return bioseq;
        }
        let first = |of: &dyn Fn(u32, u32) -> bool| {
            self.aligned.iter().find_map(|&key| {
                let head = self.first_loaded(key);
                self.group.subject_hits[&key]
                    .iter()
                    .map(|shown| shown.hit.s_idx)
                    .find(|&own| !(self.found)(own) && of(head, own))
                    .map(|own| {
                        // The hit's own row is not the found query's.
                        let of_hit = head == self.group.description_subject(key)
                            && self.bioseq(head, own) == self.bioseq(head, head);
                        if of_hit {
                            head
                        } else {
                            own
                        }
                    })
            })
        };
        first(&|head, own| own == bioseq && self.bioseq(head, own) == bioseq)
            .or_else(|| first(&|head, own| self.bioseq(head, own) == bioseq))
            .unwrap_or(bioseq)
    }
}

/// `section_hsps` of a BLASTP section (`seqalign::protein_row_segments`: no strands).
pub(crate) fn blastp_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    query_of: impl Fn(HspIndex) -> super::query_anchored::SeqKey,
    nucleotide: bool,
) -> super::query_anchored::Hsps {
    section_hsps_of(
        if nucleotide {
            super::query_anchored::Hsps::of_nucleotides()
        } else {
            super::query_anchored::Hsps::default()
        },
        num_alignments,
        group,
        parsed,
        is_query,
        query_of,
        |_, hit, segments| {
            if nucleotide {
                blastn_row_segments(hit, segments)
            } else {
                // The query-anchored formats leave every segment without letters in either row
                // out (`hsp_core`), the trailing one of a remapped HSP too: none is put back.
                blastp_row_segments(&hit.hit, 0, segments)
            }
        },
    )
}

/// The Dense-seg segments of a BLASTP, RPSBLAST, PSIBLAST or DELTABLAST HSP, for its rows in
/// outfmt 0 (`write_alignment_with_sequences`) and 1 to 4 (`blastp_section_hsps`):
/// `seqalign::protein_row_segments`, whose rows have no strands.
fn blastp_row_segments(
    hit: &Hit,
    put_back: usize,
    segments: &mut super::serial::seqalign::Segments,
) -> super::query_anchored::HspStrands {
    super::serial::seqalign::protein_row_segments(hit, put_back, segments);
    super::query_anchored::HspStrands::default()
}

/// `section_hsps` of a BLASTN section (`seqalign::nucleotide_row_segments`), `parsed` the
/// subjects' records, the records that the report of the section's query writes in their places
/// (`FoundRecords`: a found query's, `report_write::found_records`; the writer
/// `BlastnSections::alignments` and the model asked before the reports,
/// `report_write::refuse_pairwise_reports`, read the one list) and the loads of the writer's call,
/// as `section_hsps_of` takes them.
pub(crate) fn blastn_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    query_of: impl Fn(HspIndex) -> super::query_anchored::SeqKey,
) -> super::query_anchored::Hsps {
    section_hsps_of(
        super::query_anchored::Hsps::of_nucleotides(),
        num_alignments,
        group,
        parsed,
        is_query,
        query_of,
        |_, hit, segments| blastn_row_segments(hit, segments),
    )
}

/// The Dense-seg segments of a BLASTN HSP, for its rows in outfmt 1 to 4 (`blastn_section_hsps`):
/// `seqalign::nucleotide_row_segments`. `blast_formatter` also gives them to the rows of a BLASTN
/// Seq-align that the BLASTP writer shows (a file whose first archive is another program's:
/// `blastp_section_hsps`).
fn blastn_row_segments(
    hit: &PairwiseHit,
    segments: &mut super::serial::seqalign::Segments,
) -> super::query_anchored::HspStrands {
    match hit.left_of_record() {
        Some(left) if hit.hit.gap_info.is_none() => {
            super::serial::seqalign::nucleotide_left_of_record_segments(&hit.hit, left, segments)
        }
        _ => super::serial::seqalign::nucleotide_row_segments(&hit.hit, segments),
    }
}

/// `section_hsps` of a BLASTX section (`seqalign::translated_row_segments`: a nucleotide query row
/// of width 3 in the hit's frame of the query's record, a protein subject row; an HSP of length 0,
/// whose rows the writer reaches as the engine made them, `blastx_mapped_empty_rows`: one segment
/// of length 0 without widths, `seqalign::empty_row_segments`), for the report
/// (`BlastxSections::alignments`) and the checks of the search and of the archive
/// (`anchored_section_stop`). NCBI adds BLASTX's HSPs of a plus query frame, and one of length 0
/// (no widths) in any frame, with `fPreserveRows`, so a subject whose Seq-id names the query's own
/// record (`is_query`: a database sequence of an archive, read by blast_formatter, or of the
/// search, for which the scope finds the query's own Bioseq, line RG item X7-3) is merged there as
/// the query's `m_AnotherRow`; those of a minus frame that have letters, with `fNegativeStrand`
/// (`Hsps::add_flags`), which puts it on the query's own row. `parsed`: the subjects' records, the
/// records that the report of the section's query writes in their places (`FoundRecords`: the
/// writer's and the search's check read the one list, `AnchoredFinds::refuse_aborts`; none for an
/// archive) and the loads of the writer's call, as `section_hsps_of` takes them.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
pub(crate) fn blastx_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    strandless: &[u32],
) -> super::query_anchored::Hsps {
    // The query's record, in which `blastx_row_segments` makes each HSP's rows (the hits' own).
    section_hsps(
        super::query_anchored::Hsps::of_translated_query(group_query_length(group)),
        num_alignments,
        group,
        parsed,
        is_query,
        |hsp, hit, segments| {
            let strands = blastx_row_segments(hit, segments);
            query_row_strands(strandless, hsp, hit, hit.hit.query_length, strands)
        },
    )
}

/// The strands of the HSP `hit` of a translated query (by index `hsp` in the query's hits), as
/// its row segments give them (`strands`): `HspStrands::strandless_query` where its query row
/// has a strand other than plus and minus (`strandless`: `PairwiseConfig::strandless_query_rows`),
/// in the query's record of `query_length` nucleotides, of the stop of the query row's first
/// segment (`seqalign::first_segment_stop` of its start and its residues in the hit's edit
/// script, the same nucleotide as the high end of a row that runs from it, `high_end_row`).
fn query_row_strands(
    strandless: &[u32],
    hsp: HspIndex,
    hit: &PairwiseHit,
    query_length: usize,
    strands: super::query_anchored::HspStrands,
) -> super::query_anchored::HspStrands {
    // A search lists none: its HSPs' strands are their rows'.
    if strandless.is_empty() {
        return strands;
    }
    if u32::try_from(hsp).is_ok_and(|hsp| strandless.binary_search(&hsp).is_ok()) {
        let ops = hit.hit.gap_info.as_deref().unwrap_or(&[]);
        // A hit without an edit script (none of `strandless`, whose HSPs come with their
        // Dense-seg's) is one segment, which stops at its high end.
        let stop = super::serial::seqalign::first_segment_stop(
            hit.hit.q_start,
            super::serial::seqalign::row_residues(ops, AlignRow::Query),
        )
        .unwrap_or(hit.hit.q_start.max(hit.hit.q_end));
        strands.strandless_query(stop, query_length)
    } else {
        strands
    }
}

/// The Dense-seg segments of a BLASTX HSP, for its rows in outfmt 0 (`write_blastx_alignment`)
/// and 1 to 4 (`blastx_section_hsps`): `seqalign::translated_row_segments` of a nucleotide query
/// row of width 3 in the hit's frame of the query's record and a protein subject row; an HSP of
/// length 0, whose rows the writer reaches as the engine made them (`blastx_mapped_empty_rows`):
/// one segment of length 0 without widths (`seqalign::empty_row_segments`).
fn blastx_row_segments(
    hit: &PairwiseHit,
    segments: &mut super::serial::seqalign::Segments,
) -> super::query_anchored::HspStrands {
    let frame = hit.query_frame.unwrap_or(1);
    if hit.rows_empty() {
        super::serial::seqalign::empty_row_segments(&hit.hit, frame, segments)
    } else {
        super::serial::seqalign::translated_row_segments(
            &hit.hit,
            Some((frame, hit.hit.query_length)),
            None,
            segments,
        )
    }
}

/// The Dense-seg segments of a TBLASTN HSP, for its rows in outfmt 0 (`write_tblastn_alignment`)
/// and 1 to 4 (`TblastnSections::alignments`): `seqalign::translated_row_segments` of a protein
/// query row and a nucleotide subject row of width 3 in the hit's frame of the subject's record.
fn tblastn_row_segments(
    hit: &PairwiseHit,
    segments: &mut super::serial::seqalign::Segments,
) -> super::query_anchored::HspStrands {
    if matches!(hit.edge, PairwiseEdge::NullbEmptySubjectRow { .. }) {
        return super::serial::seqalign::empty_subject_row_segments(
            &hit.hit,
            hit.subject_frame.unwrap_or(1),
            segments,
        );
    }
    super::serial::seqalign::translated_row_segments(
        &hit.hit,
        None,
        Some((
            hit.subject_frame.unwrap_or(1),
            hit.subject_length.unwrap_or(0),
        )),
        segments,
    )
}

/// The Dense-seg segments of a TBLASTX HSP of a query whose record has `query_length`
/// nucleotides, for its rows in outfmt 0 (`write_tblastx_alignment`) and 1 to 4
/// (`TblastxSections::alignments`): `seqalign::translated_row_segments` of two nucleotide rows of
/// width 3 in the hit's frames of their records.
fn tblastx_row_segments(
    hit: &PairwiseHit,
    query_length: usize,
    segments: &mut super::serial::seqalign::Segments,
) -> super::query_anchored::HspStrands {
    super::serial::seqalign::translated_row_segments(
        &hit.hit,
        Some((hit.query_frame.unwrap_or(1), query_length)),
        Some((
            hit.subject_frame.unwrap_or(1),
            hit.subject_length.unwrap_or(0),
        )),
        segments,
    )
}

/// The exception at which the description table of the subjects `descriptions` (their hits in
/// `grouped`; `remaps`: `-subject`) stops: it reads the query and then the subject range of every
/// HSP of each described subject before its first line (`x_InitDeflineTable` ->
/// `GetSeqAlignSetCalcParams` -> `s_ProcessAlignSet`), which throw on a row whose range they cannot
/// take (`seen_row_range`): `Row is empty` on an HSP with empty rows, `Row seqids not consistent` on
/// one that starts with a gap (RPSTBLASTN's `-use_sw_tback`). A subject whose row the table takes
/// from its first Seq-align's scores (`given`: an archive's `seq_hspnum` other than 0,
/// blast_formatter's) reads none (`x_GetScoreInfoForTable` computes nothing then).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2913-2921
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1527-1530
fn described_row_range(
    remaps: bool,
    given: GivenRows<'_>,
    descriptions: &[HitKey],
    grouped: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
) -> Option<RowRangeError> {
    descriptions.iter().find_map(|key| {
        if given.of_subject(*key).is_some() {
            return None;
        }
        let hits = &grouped[key];
        hits.iter().find_map(|hit| {
            seen_row_range(remaps, hits, hit, AlignRow::Query)
                .or_else(|| seen_row_range(remaps, hits, hit, AlignRow::Subject))
        })
    })
}

/// Whether the description table's reads of the HSPs of hit `key` (in `grouped`) throw, so that
/// NCBI writes no row for it: the predicates of the writers' stops, of one hit (BLASTX's and
/// TBLASTN's `described_row_range` and Std-segs without lengths, BLASTN's
/// `query_left_of_record`).
pub(super) fn table_reads_throw(
    reads: super::subject_scores::RowReads,
    key: HitKey,
    grouped: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
) -> bool {
    use super::subject_scores::RowReads;
    match reads {
        RowReads::All => false,
        RowReads::DenseSegs => reads_left_of_record(&grouped[&key]),
        RowReads::StdSegs { remaps } => {
            described_row_range(remaps, GivenRows::none(), &[key], grouped).is_some()
                || std_seg_lengths_throw(&grouped[&key])
        }
    }
}

/// Whether a subject's HSPs `hits` hold a BLASTN one whose query row lies left of the record
/// (`PairwiseHit::query_left_of_record`), whose gapped Dense-seg throws where its range is read.
fn reads_left_of_record(hits: &[&PairwiseHit]) -> bool {
    hits.iter().any(|hit| hit.query_left_of_record())
}

/// Whether a subject's HSPs `hits` hold a TBLASTN one whose Std-seg's lengths are not accurate
/// (`PairwiseEdge::NullbStdSegLengths`), on which the description table throws.
fn std_seg_lengths_throw(hits: &[&PairwiseHit]) -> bool {
    hits.iter()
        .any(|hit| hit.edge == PairwiseEdge::NullbStdSegLengths)
}

/// Whether a BLASTX subject's HSPs `hits` hold one with empty rows whose Std-seg `-subject`'s
/// Seq-loc mapper (`remaps`) rewrote (`mapper_rewrites`): its query row of one nucleotide against
/// the empty subject row, on which `CreateDensegFromStdseg` throws (`EmptyRowsStop::StdSegLengths`).
fn blastx_mapped_empty_rows(remaps: bool, hits: &[&PairwiseHit]) -> bool {
    hits.iter().any(|hit| hit.rows_empty()) && mapper_rewrites(remaps, hits)
}

/// Where NCBI BLAST+'s report of a BLASTX query whose hits are `group` (`BlastxSections`' group) in
/// the query-anchored view of `config` stops at an HSP with empty rows, in the order it meets them:
/// its sorts (`sort_stop`), its description table (`described_row_range`), the Dense-segs of its
/// aligned subjects (`blastx_mapped_empty_rows`, with `-subject`, `remaps`), all of which throw
/// (`write_blastx_pairwise_report` writes NCBI's report up to there and its exception), and the
/// merge of its section, which frees a segment that it still reads
/// (`EmptyRowsStop::MergeFreesSegment`, `query_anchored::section_frees`: the split of a segment at
/// an HSP of length 0 at a codon of an alignment in the query's reading frame +1, or
/// `FillUnalignedRegions` after a segment of length 0). `None` for a report without such an
/// HSP among its aligned subjects, or whose display throws before its merge at a Seq-align that it
/// cannot convert (`PairwiseConfig::ends_before_letters`, blast_formatter's: one query per
/// call), which the writer meets there. What NCBI writes before the crash is what its stream had flushed
/// (no prefix of it is NCBI's, as for `query_anchored::merge_stop`): the program refuses the
/// report before the call's first byte (`unported_anchored_free`), unless a query
/// before it ends the run with an exception. The rows that the table takes from their first
/// Seq-align's scores read no range (`GivenRows`, blast_formatter's).
fn blastx_anchored_stop(
    config: &PairwiseConfig,
    options: &BlastxPairwiseOptions,
    group: &super::x_pairwise_par::QueryGroup<'_>,
) -> io::Result<Option<EmptyRowsStop>> {
    let (grouped, order) = (&group.subject_hits, &group.subject_order);
    let remaps = options.subject_mapper;
    if let Some(stop) = sort_stop(config.sort, remaps, order, grouped) {
        return Ok(Some(stop));
    }
    if let Some(error) = described_row_range(
        remaps,
        GivenRows::of(config, &group.subject_hit_indices),
        &order[..order.len().min(options.num_descriptions)],
        grouped,
    ) {
        return Ok(Some(EmptyRowsStop::RowRange(error)));
    }
    if group
        .aligned(options.num_alignments)
        .iter()
        .any(|s_idx| blastx_mapped_empty_rows(remaps, &grouped[s_idx]))
    {
        return Ok(Some(EmptyRowsStop::StdSegLengths));
    }
    // A display that throws at a Seq-align that it cannot convert does so before its merge
    // (`PairwiseConfig::ends_before_letters`): the report ends there with NCBI's exception, and
    // no free is asked of its section.
    if config.ends_before_letters() {
        return Ok(None);
    }
    blastx_section_frees(options.num_alignments, group, &config.strandless_query_rows)
}

/// Where the merge of the query-anchored section of a BLASTX query whose hits are `group` frees a
/// segment that it still reads (`EmptyRowsStop::MergeFreesSegment`, `query_anchored::section_frees`
/// of its aligned subjects, the first `num_alignments`): only a section with an HSP of length 0
/// (`PairwiseHit::rows_empty`) gets there. The free of the BLASTX writer's check
/// (`blastx_anchored_stop`) and of blast_formatter's (`blastx_archive_section_frees`).
/// `strandless`: the HSPs whose translated query row has neither strand
/// (`PairwiseConfig::strandless_query_rows`).
fn blastx_section_frees(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    strandless: &[u32],
) -> io::Result<Option<EmptyRowsStop>> {
    let frees = group
        .aligned(num_alignments)
        .iter()
        .any(|s_idx| group.subject_hits[s_idx].iter().any(|hit| hit.rows_empty()))
        && super::query_anchored::section_frees(&blastx_section_hsps(
            num_alignments,
            group,
            (&[], FoundRecords::default(), None),
            |_| false,
            strandless,
        ))?;
    Ok(frees.then_some(EmptyRowsStop::MergeFreesSegment))
}

/// `blastx_section_frees` of the query-anchored section (`view`) of query `q_idx` of a BLASTX
/// archive, asked by blast_formatter before its object's first byte (`validate_object_hits`), so
/// that the section NCBI's merge frees a segment in is refused before any byte, as NCBI's crash
/// leaves only what its stream had flushed; where its report stops before the merge is the plan's
/// (`print_object`). `rows` the rows of the call's hits in the final order (`ReportRows`, with what
/// an archive gives of them, which the sorts read, and the Seq-align ids by which the sort reads
/// them again), grouped by the report's joins of `parsed` (`db_subject::rank_search_joins`) and
/// sorted by `sort` (`PairwiseView::report_sort`) as the writer's group
/// (`QueryGroup::for_sections`); `None` in the pairwise view (outfmt 0). `strandless` the
/// HSPs whose translated query row has neither strand (`PairwiseConfig::strandless_query_rows`),
/// as `refuse_anchored_aborts`' HSPs.
#[allow(clippy::too_many_arguments)]
pub(crate) fn blastx_archive_section_frees(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    strandless: &[u32],
) -> io::Result<Option<EmptyRowsStop>> {
    if view == PairwiseView::Pairwise {
        return Ok(None);
    }
    let Some(group) = blastp_report_group(
        (view.report_sort(sort), false),
        q_idx,
        rows,
        subject_titles,
        crate::report::db_subject::rank_search_joins(parsed),
    ) else {
        return Ok(None);
    };
    blastx_section_frees(num_alignments, &group, strandless)
}

/// Whether NCBI BLAST+ aborts on the query-anchored section (`view`) of query `q_idx` of a
/// BLASTP `-subject` or database search (`section_aborts` of `blastp_section_hsps`), `found` the
/// records that the query's report writes in its subjects' places, which the writer reads
/// (`report_prep`'s `HeldLetters::found_section_records`: a subject whose Bioseq the query's
/// scope finds as the query is the query's Bioseq there, though its own record finds none).
#[allow(clippy::too_many_arguments)]
pub(crate) fn blastp_section_aborts(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: &[PairwiseHit],
    subject_titles: &[Arc<[u8]>],
    (parsed, found): (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
    ),
    is_query: impl Fn(u32) -> bool,
    query_of: impl Fn(HspIndex) -> super::query_anchored::SeqKey,
) -> io::Result<bool> {
    section_aborts(
        view,
        sort,
        num_alignments,
        q_idx,
        (
            rows,
            super::hit_sort::GivenScores::NONE,
            super::x_pairwise_par::SortReread::BY_SUBJECTS,
        ),
        subject_titles,
        parsed,
        &is_query,
        |group| {
            blastp_section_hsps(
                num_alignments,
                group,
                (parsed, found, None),
                &is_query,
                &query_of,
                false,
            )
        },
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
/// `section_hsps` of a TBLASTN section (`tblastn_row_segments`: a protein query row and a
/// nucleotide subject row of width 3), for the report (`TblastnSections::alignments`) and the
/// checks of the search and of the archive (`anchored_section_stop`). NCBI adds TBLASTN's HSPs
/// with `fPreserveRows`, so a subject whose Seq-id names the query's own record (`is_query`: a
/// database sequence of an archive, read by blast_formatter, or of the search, for which the
/// scope finds the query's own Bioseq) is merged as the query's `m_AnotherRow`. `parsed` as
/// `blastx_section_hsps` takes it.
pub(crate) fn tblastn_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
) -> super::query_anchored::Hsps {
    section_hsps(
        super::query_anchored::Hsps::of_translated_subjects(),
        num_alignments,
        group,
        parsed,
        is_query,
        |_, hit, segments| tblastn_row_segments(hit, segments),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
/// `section_hsps` of a TBLASTX section of a query whose record has `query_length` nucleotides
/// (`tblastx_row_segments`), for the report (`TblastxSections::alignments`) and the checks of
/// the search and of the archive (`anchored_section_stop`): NCBI adds TBLASTX's HSPs to the merge
/// with `fForceTranslation`, so a subject that is the query's own record (`is_query`) is merged as
/// the query's row (`Hsps::of_translated_nucleotides`). `parsed` as `blastx_section_hsps` takes
/// it.
pub(crate) fn tblastx_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    query_length: usize,
    strandless: &[u32],
) -> super::query_anchored::Hsps {
    section_hsps(
        super::query_anchored::Hsps::of_translated_nucleotides(query_length),
        num_alignments,
        group,
        parsed,
        is_query,
        |hsp, hit, segments| {
            let strands = tblastx_row_segments(hit, query_length, segments);
            query_row_strands(strandless, hsp, hit, query_length, strands)
        },
    )
}

/// Whether the merge of the query-anchored section (`view`) of query `q_idx` of a BLASTP
/// `-ungapped` search frees a segment that it still reads (`query_anchored::section_frees`, which
/// NCBI BLAST+ crashes on): an HSP of length 0 among the section's aligned subjects, `rows` the
/// rows of the call's hits in the final order (with what an archive gives of them, which the
/// sorts read: `PairwiseConfig::given_scores`), `parsed` the subjects with parsed Seq-ids
/// by subject index, whose hits join as the report's (`db_subject::rank_search_joins`), and
/// `found` the records that the query's report writes in its subjects' places (as
/// `blastp_section_aborts`').
pub(crate) fn blastp_section_frees(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    (parsed, found): (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
    ),
) -> io::Result<bool> {
    if view == PairwiseView::Pairwise {
        return Ok(false);
    }
    let Some(group) = blastp_report_group(
        (view.report_sort(sort), false),
        q_idx,
        rows,
        subject_titles,
        crate::report::db_subject::rank_search_joins(parsed),
    ) else {
        return Ok(false);
    };
    super::query_anchored::section_frees(&blastp_section_hsps(
        num_alignments,
        &group,
        (parsed, found, None),
        |_| false,
        |_| super::query_anchored::SeqKey::Query,
        false,
    ))
}

/// Whether NCBI BLAST+ aborts on the query-anchored section (`view`) of query `q_idx`
/// (`query_anchored::merge_stop`: `MergeStop::Aborts`), `rows` the rows of its hits in the final
/// order: the section of the report (`QuerySections::alignments`), whose group is sorted by
/// `sort` (`PairwiseView::report_sort`), whose aligned subjects are the first `num_alignments`
/// and whose HSPs `hsps_of` makes from it (the program's `section_hsps`). Asked before any format of the
/// search's call is written, for a query whose own record is one of the subjects (`is_query`,
/// `-parse_deflines`: a `-subject` record, or a database sequence for which the scope of the query
/// finds the query's own Bioseq, line RG item X7-3), so that the refusal comes before the first
/// byte of the call's reports (in a block search, of the query's block). The hits
/// join as the report's (`db_subject::rank_search_joins` of `parsed`, the subjects with parsed
/// Seq-ids by subject index, which `hsps_of` passes on to the section's HSPs as the report does).
#[allow(clippy::too_many_arguments)]
pub(crate) fn section_aborts(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    is_query: impl Fn(u32) -> bool,
    hsps_of: impl FnOnce(&super::x_pairwise_par::QueryGroup<'_>) -> super::query_anchored::Hsps,
) -> io::Result<bool> {
    let stop = section_merge_stop(
        view,
        sort,
        num_alignments,
        q_idx,
        rows,
        subject_titles,
        parsed,
        is_query,
        hsps_of,
    )?;
    Ok(stop == Some(super::query_anchored::MergeStop::Aborts))
}

/// The merged groups of the query-anchored section (`view`) of query `q_idx` whose display ends
/// at a read of its rows' letters that throws, with where (`query_anchored::group_ends`,
/// `group_end` asked of each group's map as the view's display reads it, anchored in outfmt 1
/// and 2): the section of `section_merge_stop`, with the arguments it takes, its HSPs
/// `hsps_of` makes from it (the program's `section_hsps`). None for the pairwise view and a query
/// without hits.
#[allow(clippy::too_many_arguments)]
pub(crate) fn section_group_ends<E>(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    hsps_of: impl FnOnce(&super::x_pairwise_par::QueryGroup<'_>) -> super::query_anchored::Hsps,
    group_end: impl FnMut(
        &super::query_anchored::aln_vec::AlnMap<'_>,
    ) -> Result<Option<super::query_anchored::GroupEnd>, E>,
) -> Result<Vec<(usize, super::query_anchored::GroupEnd)>, E> {
    if view == PairwiseView::Pairwise {
        return Ok(Vec::new());
    }
    let Some(group) = blastp_report_group(
        (view.report_sort(sort), false),
        q_idx,
        rows,
        subject_titles,
        crate::report::db_subject::rank_search_joins(parsed),
    ) else {
        return Ok(Vec::new());
    };
    let anchored = matches!(view, PairwiseView::QueryAnchored { anchored: true, .. });
    super::query_anchored::group_ends(&hsps_of(&group), anchored, group_end)
}

/// `section_aborts`'s section, where NCBI BLAST+'s merge stops (`query_anchored::merge_stop`):
/// `None` without a merge where its hits show no subject that `merged` names (the query's own
/// Bioseq, or one found of the other molecule, `anchored_section_stop`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn section_merge_stop(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    merged: impl Fn(u32) -> bool,
    hsps_of: impl FnOnce(&super::x_pairwise_par::QueryGroup<'_>) -> super::query_anchored::Hsps,
) -> io::Result<Option<super::query_anchored::MergeStop>> {
    if view == PairwiseView::Pairwise {
        return Ok(None);
    }
    let Some(group) = blastp_report_group(
        (view.report_sort(sort), false),
        q_idx,
        rows,
        subject_titles,
        crate::report::db_subject::rank_search_joins(parsed),
    ) else {
        return Ok(None);
    };
    if !group.aligned(num_alignments).iter().any(|&key| {
        // The HSPs' own subjects too: a hit can show those of another Bioseq
        // (`section_hsps_of`).
        merged(group.subject(key))
            || group.subject_hits[&key]
                .iter()
                .any(|hit| merged(hit.hit.s_idx))
    }) {
        return Ok(None);
    }
    super::query_anchored::merge_stop(&hsps_of(&group))
}

/// The translated program whose section HSPs `anchored_section_stop` makes (`section_hsps` of
/// each, `translated_section_hsps`): TBLASTX's of the query of `query_length` letters, BLASTX's
/// and TBLASTN's. The untranslated sections of blast_formatter's archive take
/// `archive_section_hsps`. `Hsps::set_found` marks the query rows of the other molecule of both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SectionRows {
    Blastx,
    Tblastn,
    Tblastx { query_length: usize },
}

impl SectionRows {
    /// Whether the program's subjects are proteins (BLASTX's and RPSTBLASTN's), the molecule of
    /// their Dense-seg rows.
    fn subjects_protein(self) -> bool {
        self == SectionRows::Blastx
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
/// Where NCBI BLAST+'s merge of the query-anchored section of query `q_idx` stops
/// (`section_merge_stop`), its HSPs made as the report of `rows` makes them (NCBI merges
/// TBLASTX's with `fForceTranslation`, every other program's with `fPreserveRows`): the one
/// owner, for the translated searches and blast_formatter's translated archive, of which section
/// a program's merge reads. `is_query` tells which subjects are the query's own Bioseq and `found`
/// whether the Bioseqs that NCBI's scope finds for the query and each subject are proteins
/// (`OfQuery::molecules`, which the section's merge reads as the report does, `Hsps::set_found`).
/// `hits` holds the section's hits with what the archive's Seq-aligns give of them for its sorts
/// (`GivenScores`: blast_formatter's archive; none for a search) and `strandless`
/// those whose translated query row has neither strand (`PairwiseConfig::strandless_query_rows`:
/// blast_formatter's archive of BLASTX or TBLASTX; a search has none). `parsed` holds
/// the subjects with parsed Seq-ids by subject index and the records that the query's report
/// writes in their places (`FoundRecords`: the search's, `AnchoredFinds::refuse_aborts`; none
/// for an archive), with the loads of a database's subjects, which the section's HSPs read as the
/// writer's do (`section_hsps_of`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn anchored_section_stop(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    num_alignments: usize,
    q_idx: usize,
    rows: SectionRows,
    hits: ReportRows<'_>,
    strandless: &[u32],
    subject_titles: &[Arc<[u8]>],
    (parsed, records, loads): (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool + Copy,
    found: super::query_anchored::FoundMolecules<'_>,
) -> io::Result<Option<super::query_anchored::MergeStop>> {
    // A subject whose found Bioseq is of the other molecule than the program's subjects mixes the
    // widths of the merge as the query's own Bioseq can end it (`query_anchored::merge_stop`).
    let merged = |s_idx: u32| {
        is_query(s_idx)
            || found
                .subjects
                .and_then(|proteins| proteins.get(s_idx as usize))
                .is_some_and(|&protein| protein != rows.subjects_protein())
    };
    section_merge_stop(
        view,
        sort,
        num_alignments,
        q_idx,
        hits,
        subject_titles,
        parsed,
        merged,
        |group| {
            translated_section_hsps(
                num_alignments,
                group,
                rows,
                (parsed, records, loads),
                is_query,
                strandless,
                found,
            )
        },
    )
}

/// The HSPs of the query-anchored section `group` of a query of the translated program `rows`
/// as its report makes them (`tblastx_section_hsps`, `blastx_section_hsps`,
/// `tblastn_section_hsps`): `parsed` holds the subjects with parsed Seq-ids, the records that
/// the query's report writes in their places (`FoundRecords`) and the loads of a database's
/// subjects, `is_query` tells which subjects
/// are the query's own Bioseq, `strandless` lists the HSPs whose translated query row has neither
/// strand, and the rows take the molecules of the Bioseqs that NCBI's scope finds `found`
/// (`Hsps::set_found`). The one producer of a translated section's HSPs for the checks before a
/// report's first byte: the searches' and blast_formatter's merge stop (`anchored_section_stop`)
/// and blast_formatter's groups whose display throws (`archive_hsps`, `section_group_ends`).
pub(crate) fn translated_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    rows: SectionRows,
    parsed: (
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
        FoundRecords<'_>,
        Option<&crate::report::db_subject::HitLoads>,
    ),
    is_query: impl Fn(u32) -> bool,
    strandless: &[u32],
    found: super::query_anchored::FoundMolecules<'_>,
) -> super::query_anchored::Hsps {
    let mut hsps = match rows {
        SectionRows::Tblastx { query_length } => tblastx_section_hsps(
            num_alignments,
            group,
            parsed,
            is_query,
            query_length,
            strandless,
        ),
        SectionRows::Blastx => {
            blastx_section_hsps(num_alignments, group, parsed, is_query, strandless)
        }
        SectionRows::Tblastn => tblastn_section_hsps(num_alignments, group, parsed, is_query),
    };
    hsps.set_found(found);
    hsps
}

/// The refusal of the query-anchored section (`view`) of query `q_idx` of a blast_formatter
/// archive that has a query row of the other molecule than the subjects' or the section's rows'
/// (psiblast's PSSM query of the molecule `other` among them), where NCBI's merge of the section
/// fails without a checkable result (`query_anchored::refuse_other_row_merge`). The
/// section is the report's, as for `section_aborts`: `rows` the rows of its hits in the final
/// order, sorted by `sort`, joined by `parsed`; its HSPs are those of the writer's section with its
/// rows' molecules marked (`hsps_of`: blast_formatter's `archive_hsps`). Asked before the object's
/// first byte, of such a section only.
pub(crate) fn refuse_other_row_section(
    view: PairwiseView,
    sort: super::hit_sort::ReportSort,
    q_idx: usize,
    rows: ReportRows<'_>,
    subject_titles: &[Arc<[u8]>],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    hsps_of: impl FnOnce(&super::x_pairwise_par::QueryGroup<'_>) -> super::query_anchored::Hsps,
) -> io::Result<()> {
    if view == PairwiseView::Pairwise {
        return Ok(());
    }
    let Some(group) = blastp_report_group(
        (view.report_sort(sort), false),
        q_idx,
        rows,
        subject_titles,
        crate::report::db_subject::rank_search_joins(parsed),
    ) else {
        return Ok(());
    };
    super::query_anchored::refuse_other_row_merge(&hsps_of(&group))
}

/// The HSPs of the query-anchored section `group` of an untranslated blast_formatter archive as
/// its writer makes them (`blastn_section_hsps` where `nucleotide`, else `blastp_section_hsps`
/// with `rows_nucleotide`), with the subjects that are the query's own record `is_query`, each
/// HSP's query row `query_of` and the molecules `found` of the rows' Bioseqs (`Hsps::set_found`):
/// the sections of blast_formatter's `archive_hsps` that `translated_section_hsps` does not make.
pub(crate) fn archive_section_hsps(
    num_alignments: usize,
    group: &super::x_pairwise_par::QueryGroup<'_>,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    (nucleotide, rows_nucleotide): (bool, bool),
    (is_query, query_of): (
        impl Fn(u32) -> bool,
        impl Fn(HspIndex) -> super::query_anchored::SeqKey,
    ),
    found: super::query_anchored::FoundMolecules<'_>,
) -> super::query_anchored::Hsps {
    let mut hsps = if nucleotide {
        blastn_section_hsps(
            num_alignments,
            group,
            (parsed, FoundRecords::default(), None),
            is_query,
            query_of,
        )
    } else {
        blastp_section_hsps(
            num_alignments,
            group,
            (parsed, FoundRecords::default(), None),
            is_query,
            query_of,
            rows_nucleotide,
        )
    };
    hsps.set_found(found);
    hsps
}

/// The rows of the call's hits that a model of a report reads (`blastp_report_group`), in the
/// final order, with what an archive's writer sorts and reads them by (none of either for a
/// search's): the values that the sorts read of an archive's Seq-aligns
/// (`PairwiseConfig::given_scores`) and how the hits are read again after a sort
/// (`PairwiseConfig::reread`).
pub(crate) type ReportRows<'r> = (
    &'r [PairwiseHit],
    super::hit_sort::GivenScores<'r>,
    super::x_pairwise_par::SortReread<'r>,
);

/// The group of query `q_idx` of a report (`QueryGroup::sorted`, which `for_sections` also
/// calls; BLASTP's and BLASTN's, and for the described subjects every program's), `rows` the rows
/// of the call's hits (`ReportRows`, as the writer's): its subjects grouped by `joins` (copies of a
/// database record, `QuerySections::joins`), sorted by `sort` (`PairwiseConfig::sort`; with
/// `tblastx`, TBLASTX's alignment lengths in nucleotides, `QuerySections::sort`) and read again as
/// hits after the sort (`reread`, `rejoins`: `QuerySections::rejoins`). `None` for a query without
/// hits.
fn blastp_report_group<'h>(
    (sort, tblastx): (super::hit_sort::ReportSort, bool),
    q_idx: usize,
    (rows, given, reread): ReportRows<'h>,
    subject_titles: &[Arc<[u8]>],
    joins: (impl Fn(u32, u32) -> bool, impl Fn(u32, u32) -> bool),
) -> Option<super::x_pairwise_par::QueryGroup<'h>> {
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = rows
        .iter()
        .enumerate()
        .filter(|(_, hit)| hit.hit.q_idx as usize == q_idx)
        .collect();
    super::x_pairwise_par::QueryGroup::sorted(
        &query_hits,
        subject_titles,
        joins,
        sort,
        (tblastx, given, reread),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700
/// The subjects (by subject index) whose description lines the report of query `q_idx` of a
/// search shows (outfmt 0 to 4, psiblast's rounds), `rows` the rows of the call's hits in
/// the final order, in the order of the lines: `QueryGroup::described_subjects` of the report's
/// group, grouped by `joins` (before the sort; the second, `QuerySections::rejoins`, in its
/// reread and in the parts of the two-part table) and sorted by `sort` as the writer's (with
/// `tblastx`, TBLASTX's: its alignment lengths in nucleotides; the first `num_descriptions`
/// subjects, or with `found_before`, a psiblast round with the previous round's set,
/// `psiblast_round`, those of the lines of its two-part table), each line's subject the one that
/// titles it (`QueryGroup::description_subject`: under a sort, the subject of the hit's first HSP,
/// which may be another subject shown in the hit; line WQA D63-sh1; in the two-part table the
/// subject of the line's own first HSP). The description line of each
/// looks its title up again by its display id (`common::database::refuse_display_id_of_a_query`);
/// asked before any format of the call is written, only for a query that reports a sequence whose
/// display id a query of its batch has. The one model of the described subjects of every
/// program's refusals (BLASTP's, BLASTN's, TBLASTN's, BLASTX's and TBLASTX's,
/// `tblastx::anchored::refuse_pairwise_reports`).
pub(crate) fn blastp_described_subjects(
    (sort, tblastx): (super::hit_sort::ReportSort, bool),
    found_before: Option<&[bool]>,
    num_descriptions: usize,
    q_idx: usize,
    rows: &[PairwiseHit],
    joins: (impl Fn(u32, u32) -> bool, impl Fn(u32, u32) -> bool),
) -> Vec<u32> {
    blastp_report_group(
        (sort, tblastx),
        q_idx,
        (
            rows,
            super::hit_sort::GivenScores::NONE,
            super::x_pairwise_par::SortReread::BY_SUBJECTS,
        ),
        &[],
        (&joins.0, &joins.1),
    )
    .map_or_else(Vec::new, |group| {
        let described = group.described_subjects(num_descriptions, found_before, &joins.1);
        described.into_iter().map(|(_, s_idx)| s_idx).collect()
    })
}

impl BlastpSections<'_> {
    /// The gapped Karlin block of query `q_idx`'s footer: the report's, with rpsblast's K of
    /// the query (the first query of a batch has the K that the RPS traceback wrote).
    fn gapped_karlin(&self, q_idx: usize) -> KarlinParams {
        query_gapped_karlin(self.report, self.query_gapped_k, q_idx)
    }
}

/// The gapped Karlin block of query `q_idx`'s footer: the report's, with the query's K where
/// the search gives each query its own (`query_gapped_k`: rpsblast's and RPSTBLASTN's).
fn query_gapped_karlin(
    report: &BlastpPairwiseReport,
    query_gapped_k: Option<&[f64]>,
    q_idx: usize,
) -> KarlinParams {
    match query_gapped_k {
        Some(gapped_k) => KarlinParams {
            k: gapped_k[q_idx],
            ..report.gapped_karlin
        },
        None => report.gapped_karlin,
    }
}

impl super::x_pairwise_par::QuerySections for BlastpSections<'_> {
    fn num_alignments(&self) -> usize {
        self.report.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    fn sort(&self) -> (super::hit_sort::ReportSort, bool) {
        (self.config.sort, self.config.tblastx())
    }

    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        joins(previous, s_idx)
    }

    /// After a sort, the subjects' Seq-align ids match (`db_subject::rank_search_joins`).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        rejoins(previous, s_idx)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&super::x_pairwise_par::QueryGroup<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let (query, report) = (&self.queries[q_idx], self.report);
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1470-1476
        // psiblast's results carry their round (`PrintOneResultSet` with
        // `itr.GetIterationNumber()`, psiblast_app.cpp:283-285); LOSAT's psiblast runs its
        // first round only here. deltablast's domain search section carries its own heading
        // (`PairwiseConfig::section`).
        let section = self
            .config
            .section
            .or_else(|| (self.config.program == "psiblast").then_some(SectionHeading::Round(1)));
        // The title's bytes by query index (`query_name` is BLASTX's).
        let query_title = self
            .query_titles
            .get(q_idx)
            .map_or(&b""[..], |title| title.as_ref());
        write_query_preamble(
            writer,
            section,
            query_title,
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180,204-208:
            // The all-invalid batch uses -1 sentinel blocks. An invalid query
            // within a searched batch has null blocks (blast_results.cpp:82-103),
            // so only the blank lines and the zero search space are written
            // (blast_format.cpp:445-477), as TBLASTN does.
            if query.batch_skipped {
                write_tblastn_unsearched_query_footer_spacing(writer, false)?;
            } else if !query.valid {
                // `x_PrintOneQueryFooter`'s first `NcbiEndl` flushes the stream.
                crate::report::ostream::ncbi_endl(writer)?;
                writeln!(writer)?;
                writeln!(writer)?;
                writeln!(writer, "Effective search space used: 0")?;
            } else {
                write_query_footer(
                    writer,
                    &query.footer(
                        report.ancillary.as_deref(),
                        self.gapped_karlin(q_idx),
                        report.gumbel,
                        report.gapped,
                    ),
                    false,
                )?;
            }
            return Ok(());
        };
        // The records of the subjects as this query's report reads them, a found query's in its
        // subject's place (line RG item X7-3, `FoundRecords`).
        let parsed = self.found.parsed_of(self.parsed_subjects, q_idx);
        let parsed = &parsed[..];
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // No description table for a query whose first Seq-align is `type global`
        // (`PairwiseConfig::global`); the line feed before the alignments stays.
        if self.config.global {
            return writeln!(writer);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:606-611
        // The table follows `x_InitDeflineTable` (`write_blastn_description_table`): the
        // subject's highest bit score and that HSP's E-value, and the protein title of the
        // record read (by subject index), as TBLASTN's.
        write_description_table(
            writer,
            (group.described(report.num_descriptions), &|key| {
                group.description_subject(key)
            }),
            group.subject_order.len() <= report.num_descriptions,
            &group.subject_hits,
            GivenRows::of(self.config, &group.subject_hit_indices),
            false,
            self.config.sort_columns(query.query_length),
            |key| {
                let (title, s_idx) = (
                    group
                        .subject_titles
                        .get(&key)
                        .map_or(&[][..], Vec::as_slice),
                    group.description_subject(key),
                );
                subject_description_label(
                    title,
                    stored_source(self.subject_sources, s_idx),
                    parsed,
                    s_idx,
                    true,
                    // In the scope of this query's batch (line DBID hlb).
                    self.loads.describes_thrown_in(q_idx, s_idx as usize),
                )
            },
            place,
            // In the scope of this query's batch (`HitLoads::thrown_in`).
            self.config.html_rows().map(|(report, after)| HtmlRows {
                report,
                after,
                parsed,
                loads: self.loads.in_report(q_idx),
            }),
            None,
        )?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1520-1589
        writeln!(writer)
    }

    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        write_blastp_subject_part(
            writer,
            probe,
            self.config,
            self.database.is_some(),
            (self.parsed_subjects, self.found),
            self.subject_oids,
            self.subject_sources,
            self.loads,
            group,
            key,
            part,
            self.row_masks,
            (display, |previous, s_idx| self.rejoins(previous, s_idx)),
            place,
            &PlainRows,
        )
    }

    // In the scope of the query's batch (`HitLoads::thrown_in`): BLASTP's call is of every batch.
    fn thrown(
        &self,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        group_thrown_load(self.loads, group, self.parsed_subjects, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // Only a report with HSPs that NCBI cannot convert (`unconverted`) throws in the `-html`
    // Dense-segs, so ordinary reports skip allocating Seq-id texts.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        self.config
            .unconverted
            .is_some()
            .then(|| subject_alignment_id_texts(self.parsed_subjects, self.subject_oids, s_idx))
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(self.parsed_subjects, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects (`blastp_section_hsps`).
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &super::x_pairwise_par::QueryGroup<'_>,
    ) -> io::Result<()> {
        write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            blastp_section_hsps(
                self.report.num_alignments,
                group,
                (self.parsed_subjects, self.found, Some(self.loads)),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
                |hsp| sequences.hsp_query(q_idx, hsp),
                self.config.nucleotide_rows(),
            )
        })
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        let query = &self.queries[q_idx];
        write_query_footer(
            writer,
            &query.footer(
                self.report.ancillary.as_deref(),
                self.gapped_karlin(q_idx),
                self.report.gumbel,
                self.report.gapped,
            ),
            false,
        )
    }
}

// =============================================================================
// BLASTN pairwise report
// =============================================================================

/// What the BLASTN prolog's program line and references follow: `-task megablast` (NCBI's
/// `m_Megablast`; the program name stays `blastn`), a search with a MegaBLAST database index
/// (`m_IndexedMegablast`, the `-use_index true` that NCBI's loader kept), and matrix-only scoring
/// (the option reward and penalty both 0, NCBI's `m_DisableKAStats`), which also leaves out the
/// description table, the query footers and the bit scores and e-values of the HSP headers.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:168-177
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BlastnIntro {
    pub megablast: bool,
    pub indexed_megablast: bool,
    pub matrix_only: bool,
}

/// One BLASTN query of the pairwise report (NCBI `CBlastAncillaryData` and the query's
/// validity).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-104
#[derive(Debug, Clone)]
pub struct BlastnPairwiseQuery {
    /// The query's title bytes (`Query=`; empty without a title).
    pub query_name: Vec<u8>,
    pub query_length: usize,
    /// The ungapped and the gapped block of the query's first valid context; `None` for
    /// an invalid query.
    pub karlin: Option<(KarlinParams, KarlinParams)>,
    pub effective_search_space: i64,
}

impl BlastnPairwiseQuery {
    /// The footer's values of the query (`report_ancillary`, else the search's of `karlin` in a
    /// gapped search where `gapped`).
    fn footer(&self, report_ancillary: Option<&Ancillary>, gapped: bool) -> Ancillary {
        report_ancillary.copied().unwrap_or_else(|| {
            Ancillary::of_search(self.karlin, None, gapped, self.effective_search_space)
        })
    }
}

/// Run-level data of the BLASTN pairwise report.
#[derive(Debug, Clone)]
pub struct BlastnPairwiseReport {
    /// The task and its scoring (`BlastnIntro`), of which the report follows matrix-only scoring
    /// (the prolog, which follows the rest too, is the search's: `write_blastn_pairwise_prolog`).
    pub intro: BlastnIntro,
    pub database_name: Vec<u8>,
    /// NCBI's `Int8` (`BlastpPairwiseReport::database_num_sequences`).
    pub database_num_sequences: i64,
    pub database_total_letters: i64,
    /// The database of a `-db` search (its `Database:` lines); `None` for a subject set,
    /// whose lines are `database_name` with a period and the counts.
    pub database: Option<PairwiseDatabase>,
    pub reward: i32,
    pub penalty: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// The task is megablast or blastn, for which a gap extension cost of 0 is printed as
    /// the PMID 10890397 value (NCBI compares the task name, `m_Program`).
    pub zero_gap_extension_formula: bool,
    /// The two-hit window (`options.GetWindowSize()`): 40 for dc-megablast.
    pub window_size: i32,
    /// A gapped search (the options' gapped mode); an ungapped (`-ungapped`) search has no
    /// Gapped Karlin block in a query's footer and no `Gap Penalties` line in the epilog.
    pub gapped: bool,
    /// Subjects in the description table and with alignments, per query.
    pub num_descriptions: usize,
    pub num_alignments: usize,
    /// Every query of the batch is invalid, so NCBI did not search it (all queries of such
    /// a batch get the `-1` footer, local_blast.cpp:177-207). Indexed like the queries.
    pub unsearched: Vec<bool>,
    /// Whether NCBI's epilog (the database and statistics footer, `PrintEpilog`) ends the
    /// report.
    pub epilog: bool,
    /// The database sequences with parsed Seq-ids by subject index (empty without them): their
    /// descriptions and headings come from their definition lines (`db_subject::ParsedSubject`).
    pub parsed_subjects: Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>,
    /// The sources of the others' Bioseqs by subject index, from which NCBI makes an empty stored
    /// title (`stored_source`; empty where none has one).
    pub subject_sources: Vec<super::defline::SourceTaxname>,
    /// The OIDs of a database search's listed subjects by subject index (`BL_ORD_ID:<oid>` for
    /// outfmt 0 `...alignment skipped` lines on unparsed database subjects); `None` for `-subject`.
    pub subject_oids: Option<Arc<[u32]>>,
    /// The footer's values where the caller has them whole (`BlastpPairwiseReport::ancillary`).
    pub ancillary: Option<Box<Ancillary>>,
}

/// The HSP of a subject's HSPs `hits` whose values the description table shows
/// (`GetSeqAlignSetCalcParams`): NCBI keeps the highest bit score from 0 and takes the bit score,
/// E-value, identities and length of each HSP that raises it, so the HSP is the first of the
/// highest bit score above 0, and a subject whose HSPs all have a bit score of 0 or less or NaN (a
/// PSSM whose gapped Karlin-Altschul block is not valid gives -1 or NaN) has none. The one
/// predicate of the table's scores (`table_scores`) and of `-sorthits`' identity
/// (`SortColumnValues::of`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
pub(super) fn shown_hsp<'a>(hits: &[&'a PairwiseHit]) -> Option<&'a PairwiseHit> {
    shown_hsp_at(hits).map(|at| hits[at])
}

/// The position in `hits` of their shown HSP (`shown_hsp`).
fn shown_hsp_at(hits: &[&PairwiseHit]) -> Option<usize> {
    let mut shown: Option<usize> = None;
    for (at, hit) in hits.iter().enumerate() {
        if hit.hit.bit_score > shown.map_or(0.0, |shown| hits[shown].hit.bit_score) {
            shown = Some(at);
        }
    }
    shown
}

/// The bit score and E-value that the description table shows for a subject whose shown HSP is
/// `shown` (`shown_hsp`): 0.0 and 0.0 without one.
pub(super) fn table_scores(shown: Option<&PairwiseHit>) -> (f64, f64) {
    shown.map_or((0.0, 0.0), |hit| (hit.hit.bit_score, hit.hit.e_value))
}

/// The total bit score that the description table shows for a subject whose HSPs are `hits`
/// (`GetSeqAlignSetCalcParams`' `total_bits`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
pub(super) fn total_bits(hits: &[&PairwiseHit]) -> f64 {
    hits.iter()
        .fold(0.0, |total, hit| total + hit.hit.bit_score)
}

// The description table of a report: BLASTN's, BLASTP's, TBLASTN's and TBLASTX's
// (`write_blastn_description_table`), BLASTX's
// (`write_subject_summary_table_with_sum_n`), which differ only in the line that names a
// subject (`label_of`).
//
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1011
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1100-1142
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4285-4310
// A row shows the highest bit score of the subject's HSPs and that HSP's E-value. The
// widths start from "(Bits)" and "Value" (showdefline.cpp:1059-1062). The last row's
// total score sets the score width when it is wider than every earlier total (the
// width that NCBI assigns there is the score width). The last row exists only when the
// subjects fit in the table: otherwise the loop stops with an empty last group. A total
// is wider than "Total" only above 99999 bits (`%5.3le`), which `format_bitscore_ncbi`
// formats alike. The highest bit score is the first of equal maxima (`>`), and the
// subject's first HSP (the first by E-value) can have a lower one: sum statistics give a
// linked set of lower scores a lower E-value than a single HSP of a higher score.
//
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4229-4230,4259
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1061,1118-1120
// With `show_sum_n` (NCBI's `eShowSumN`: ungapped sum statistics, blast_format.cpp:165-167,
// 503-504) a last column shows the linked-set size of the subject's first HSP; the HSP
// without a "sum_n" score (`num` of 1) shows 1.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:771-794
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:809-840
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:66-104,1051-1065
// With `-sorthits` (`columns`, NCBI's `eShowTotalScore`, `eShowQueryCoverage` and
// `eShowPercentIdent`) the header and the rows add the total score, the query cover and the
// identity of the subject's best HSP. `m_MaxPercentIdentityLen` starts at the 9 letters of
// "Max ident" and grows to the widest identity of a row that NCBI computes (not a given row's,
// below): one at or below -100000000 (`SortColumnValues::width`). A computed identity whose value
// plus one half lies outside `int` (identities other than 0 over an alignment length of 0 are
// infinite) has no defined value as the `int` that NCBI shows and pads with, nor has a computed
// cover of a query of length 0: refused (`SortColumnValues::checked`).
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1110-1113,1143-1146
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4470-4525
// A subject of `given` (its first HSP, after the sorts, is an archive's Seq-align with a
// `seq_hspnum` other than 0) shows the values of its `seq_` scores instead, -1 where it has none
// (bits `-1.0`, E-value `0.0`), and its `sum_n` (1 for -1). With `-sorthits` a cover or an
// identity of those values wider than its column, or an identity outside `int`, is refused
// (`SortColumnValues::given`).
// The rows are of the hits `described` (`HitKey`), each with its HSPs `subject_hits` and the
// subject `subject_of(hit)` whose line it shows (two rows of one subject where a sort split it).
#[allow(clippy::too_many_arguments)]
fn write_description_table<W: Write>(
    writer: &mut W,
    (described, subject_of): (&[HitKey], &dyn Fn(HitKey) -> u32),
    last_row_counted: bool,
    subject_hits: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
    given: GivenRows<'_>,
    show_sum_n: bool,
    columns: Option<SortColumns>,
    mut label_of: impl FnMut(HitKey) -> DescriptionLabel,
    place: super::query_warnings::ReportHook<'_, '_, W>,
    // `-html`: the rows' links (`HtmlRows`); `None`: the plain table.
    html: Option<HtmlRows<'_>>,
    // Where the table's read of its rows' ranges throws (`described_row_range`: BLASTX's HSPs with
    // empty rows, BLASTX's and TBLASTN's rows that start with a gap): that exception; `None` for
    // every other table.
    rows_throw: Option<EmptyRowsStop>,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1068-1070
    // An `-html` table reads `./.ncbirc` first (`x_InitDeflineTable`), also one without rows
    // (`-num_descriptions 0`): its posts come before the table's bytes (line RG T4a2 probes
    // `bp_nd0`, `bx`: after the query's `Length=` line).
    if html.is_some() {
        place.at(
            super::query_warnings::ReportPlace::Html(super::html_ids::HtmlPost::Ncbirc),
            writer,
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1080-1100
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:225-228
    // Then its rows' scores read the ranges of every HSP of each described subject
    // (`x_GetScoreInfoForTable`), where an empty row throws (`Row is empty`), before the table's
    // bytes and after that read (line RG T4b review a B2).
    if let Some(stop) = rows_throw {
        writer.flush()?;
        return Err(io::Error::other(stop));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:513-514
    // c++/src/objtools/align_format/showdefline.cpp:757,848: with `-num_descriptions 0`
    // the header block (the two header lines and the blank line) and the rows are not written;
    // the blank line that closes the table is (a line feed written to `out` at blast_format.cpp:613).
    if described.is_empty() {
        return writeln!(writer);
    }
    // A row of HSPs: the hit, its shown HSP, its total, its `sum_n` and its columns, or their
    // refusal (`SortColumnValues::checked`). A given row (`GivenRows::of_subject`) keeps only its
    // hit: each pass reads its values from its scores (`row_values`), so that a row stays
    // this size.
    type Columns = Option<Result<SortColumnValues, SortColumnRefusal>>;
    type Row<'h> = (HitKey, Option<&'h PairwiseHit>, f64, i32, Columns);
    let rows: Vec<Row<'_>> = described
        .iter()
        .filter_map(|s_idx| {
            let hits = subject_hits.get(s_idx)?;
            let first = *hits.first()?;
            if given.of_subject(*s_idx).is_some() {
                return Some((*s_idx, None, 0.0, 0, None));
            }
            let best = shown_hsp(hits);
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1502
            // A Seq-align without a "sum_n" score (`SumN::score`) counts 1.
            let sum_n = first.sum_n.and_then(SumN::score).unwrap_or(1);
            Some((
                *s_idx,
                best,
                total_bits(hits),
                sum_n,
                columns.map(|columns| given.sort_columns(*s_idx, hits, columns)),
            ))
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1110-1113,1143-1146
    // `m_MaxPercentIdentityLen`: "Max ident", or the widest identity of the computed rows.
    let max_ident = rows
        .iter()
        .filter_map(|row| row.4?.ok())
        .map(|values| values.width())
        .fold("Max ident".len(), usize::max);
    // A row's bits and E-value, its total, its `sum_n` and its columns, or the refusal of a
    // row's column that NCBI cannot write (`SortColumnValues::checked`, `SortColumnValues::given`;
    // returned below, before the header, in the order of NCBI's writes).
    let row_values =
        |&(s_idx, best, total, sum_n, values): &Row<'_>| -> ((f64, f64), f64, i64, Columns) {
            match given.of_subject(s_idx) {
                Some(scores) => (
                    (scores.bit_score, scores.evalue),
                    scores.total_bit_score,
                    if scores.sum_n == -1 { 1 } else { scores.sum_n },
                    columns.map(|_| SortColumnValues::given(scores, max_ident)),
                ),
                None => (table_scores(best), total, i64::from(sum_n), values),
            }
        };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1059
    let mut max_score = ncbi_k_bits().len();
    let mut max_evalue = "Value".len();
    let mut max_total = "Total".len();
    let mut max_sum_n = 1;
    for (index, row) in rows.iter().enumerate() {
        let ((bits, evalue), total, sum_n, values) = row_values(row);
        max_score = max_score.max(format_bitscore_ncbi(bits).len());
        max_evalue = max_evalue.max(format_evalue_ncbi(evalue).len());
        // The length of `sum_n.to_string()`, without the string.
        max_sum_n = max_sum_n.max(usize::from(sum_n < 0) + digit_count(sum_n.unsigned_abs()));
        let total_len = format_total_bitscore_ncbi(total).len();
        if index + 1 == rows.len() && last_row_counted {
            if max_total < total_len {
                max_score = total_len;
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:940-944
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:932-938
                // The last row's total, wider than the column (above 99999 bits, `%5.3le`),
                // pads with as many spaces as `m_MaxTotalScoreLen` less `size`, a `size_t` below 0: NCBI
                // writes spaces without end. No valid report exists to match, so the run stops
                // with an error (an NCBI failure is an explicit rejection, AGENTS.md rule 3).
                if columns.is_some() {
                    return Err(SortColumnRefusal::Total.error());
                }
            }
        } else {
            max_total = max_total.max(total_len);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954,966-973
        // A given row's cover or identity wider than its column, written after the row's total,
        // or an identity outside `int`: refused as the total above.
        if let Some(Err(refusal)) = values {
            return Err(refusal.error());
        }
    }
    write_spaces(writer, 70)?;
    write!(writer, "{:<max_score$}  ", "Score")?;
    if columns.is_some() {
        write!(writer, "{:<max_total$}  Query  ", "Total")?;
    }
    write!(writer, "  E")?;
    if columns.is_some() {
        write_spaces(writer, max_evalue - "Value".len() + 5)?;
        write!(writer, "Max")?;
    }
    writeln!(writer)?;
    write!(
        writer,
        "{:<69}",
        "Sequences producing significant alignments:"
    )?;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:811-813
    write!(writer, "{:<max_score$}  ", ncbi_k_bits())?;
    if columns.is_some() {
        write!(writer, " {:<max_total$}  cover   ", "Score")?;
    }
    write!(writer, "Value")?;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:829-836
    if show_sum_n || columns.is_some() {
        write_spaces(writer, max_evalue - "Value".len() + 2)?;
    }
    if show_sum_n {
        write!(writer, "N")?;
    }
    if columns.is_some() {
        write!(writer, "Ident")?;
    }
    writeln!(writer)?;
    writeln!(writer)?;
    // Where the `-html` rows end the run (`HtmlRows::end`).
    let end = html
        .and_then(|html| html.end(&rows.iter().map(|row| subject_of(row.0)).collect::<Vec<_>>()));
    for (index, row) in rows.iter().enumerate() {
        let s_idx = subject_of(row.0);
        let ((bits, evalue), total, sum_n, values) = row_values(row);
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
        // Each line loads its subject (`x_GetDeflineInfo` of `x_DisplayDeflineTableBody`) after
        // the lines before it are written (`QueryWarnings::subject_read`).
        place.load(s_idx, writer)?;
        super::x_pairwise_par::end_here(end, index)?;
        let bits = format_bitscore_ncbi(bits);
        write_description_row_start(
            writer,
            &label_of(row.0),
            (s_idx, index + 1),
            &bits,
            max_score,
            html,
            &mut *place,
        )?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:940-956
        // (A row's `Err` returned before the header.)
        if let Some(Ok(values)) = values {
            write!(
                writer,
                "   {:<max_total$}",
                format_total_bitscore_ncbi(total)
            )?;
            let coverage = query_cover_text(Some(values.percent_coverage));
            write!(writer, "  {coverage:<5}")?;
        }
        write!(writer, "  {:<max_evalue$}", format_evalue_ncbi(evalue))?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:961-965
        if show_sum_n {
            write!(writer, "  {sum_n:<max_sum_n$}")?;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:966-974
        if let Some(Ok(values)) = values {
            let identity = values.shown_identity().to_string();
            write!(writer, "  {identity}%")?;
            write_spaces(writer, max_ident.saturating_sub(identity.len()))?;
        }
        writeln!(writer)?;
    }
    writeln!(writer)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:940-954,966-973
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:932-938
/// LOSAT's refusal of a `-sorthits` description table with a value wider than its column
/// (`write_description_table`), where NCBI BLAST+ pads the column with spaces less the value's
/// width, a `size_t` below 0, and writes spaces without end: no error of NCBI's, so no program
/// reports it as NCBI's "BLAST failed to write output". It travels as the `io::Error` of the
/// report's writes (`SortColumnRefusal::error`), and a program that turns its report's write
/// errors into NCBI's passes it on unchanged (`is_sort_column_refusal`, BLASTX's
/// `report_error`), so every program stops with this text and exit status 1.
#[derive(Clone, Copy, Debug)]
pub(crate) enum SortColumnRefusal {
    /// The last row's total score, above 99999 bits (`%5.3le`; showdefline.cpp:940-944).
    Total,
    /// A given row's `seq_percent_coverage` of more than 4 characters, which with its `%` is
    /// wider than `kQueryCov_size` (5; showdefline.cpp:947-954).
    QueryCover(i64),
    /// A given row's `seq_percent_identity` whose shown value, the identity plus one half cast to
    /// an `int`, has more characters than `m_MaxPercentIdentityLen` (9, "Max ident", or the
    /// widest computed row's): at or below -100000000 where no computed row is as wide, or outside
    /// `int`, where the C++ cast has no defined value (x86-64: `INT_MIN`, 11 characters), NaN too
    /// (showdefline.cpp:966-973).
    MaxIdent(f64),
    /// A computed row's identity (its best HSP's identities over its alignment length, infinite
    /// over a length of 0) whose value plus one half lies outside `int`, NaN too: the `int` that
    /// NCBI shows and that `GetPercentMatch` gives the column's width has no defined value
    /// (x86-64: `INT_MIN`; showdefline.cpp:966-973,1110-1113,1143-1146, align_format_util.cpp:3152-3161).
    Identity(f64),
    /// A computed row's cover of a query of length 0 (a query without letters in an archive): NCBI
    /// divides by that length and casts to an `int`, which has no defined value (x86-64:
    /// `INT_MIN`, whose text with its `%` is wider than `kQueryCov_size`, so spaces without end;
    /// align_format_util.cpp:4272-4275, showdefline.cpp:947-954).
    NoQueryCover,
}

impl SortColumnRefusal {
    /// The refusal as the error of the report's writes.
    pub(crate) fn error(self) -> io::Error {
        io::Error::new(io::ErrorKind::Unsupported, self)
    }
}

impl std::fmt::Display for SortColumnRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Total => f.write_str(
                "-sorthits: the total score of the description table's last subject is wider than its column (more than 99999 bits), where NCBI BLAST+ 2.17.0 writes spaces without end (it pads the column with a negative width); run without -sorthits",
            ),
            Self::QueryCover(value) => write!(
                f,
                "-sorthits: the query cover of a subject of the description table is wider than its column (seq_percent_coverage {value} of the BLAST archive: more than 4 characters), where NCBI BLAST+ 2.17.0 writes spaces without end; run without -sorthits"
            ),
            Self::MaxIdent(value) => write!(
                f,
                "-sorthits: the max identity of a subject of the description table is wider than its column (seq_percent_identity {value} of the BLAST archive: more characters as an int than the column has, or no int), where NCBI BLAST+ 2.17.0 writes spaces without end; run without -sorthits"
            ),
            Self::Identity(value) => write!(
                f,
                "-sorthits: the max identity of a subject of the description table ({value}%, the identities of its best HSP over its alignment length) is outside an int, where NCBI BLAST+ 2.17.0 shows a value that its conversion to an int does not define; run without -sorthits"
            ),
            Self::NoQueryCover => f.write_str(
                "-sorthits: the query cover of a subject of the description table has no value for a query of length 0, where NCBI BLAST+ 2.17.0 divides by that length and writes spaces without end; run without -sorthits",
            ),
        }
    }
}

impl std::error::Error for SortColumnRefusal {}

/// Whether `error` is the report's `SortColumnRefusal` (an `io::Error` that holds it).
pub(crate) fn is_sort_column_refusal(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<io::Error>()
        .and_then(io::Error::get_ref)
        .is_some_and(|inner| inner.is::<SortColumnRefusal>())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3100
/// The rows of a description table that NCBI takes from the scores of a subject's first Seq-align
/// (`x_GetScoreInfoForTable`): `values`, the query's `PairwiseConfig::table_values` by HSP index,
/// and `first`, each subject's HSP indices in the table's order (`QueryGroup::subject_hit_indices`,
/// after `-sorthits` and `-sorthsps`, whose `SortSeqalignForSortableFormat` comes before the table);
/// `scores`, what the archive gives of the HSPs that the other rows' columns read
/// (`PairwiseConfig::given_scores`, by the same indices).
#[derive(Clone, Copy)]
pub(crate) struct GivenRows<'a> {
    values: &'a [(u32, super::serial::seqalign_read::TableValues)],
    scores: super::hit_sort::GivenScores<'a>,
    first: Option<&'a rustc_hash::FxHashMap<HitKey, Vec<HspIndex>>>,
}

impl<'a> GivenRows<'a> {
    /// No row of `seq_` scores and no values given (searches' reports, phiblast's rounds).
    pub(crate) fn none() -> Self {
        Self {
            values: &[],
            scores: super::hit_sort::GivenScores::NONE,
            first: None,
        }
    }

    /// The rows that `config` gives the query's table, `values` and `scores` both read of it
    /// (`PairwiseConfig::table_values`, `PairwiseConfig::given_scores`: its one owner of what an
    /// archive gives), with each subject's HSP indices `first`.
    pub(crate) fn of(
        config: &'a PairwiseConfig,
        first: &'a rustc_hash::FxHashMap<HitKey, Vec<HspIndex>>,
    ) -> Self {
        Self {
            values: &config.table_values,
            scores: config.given_scores(),
            first: Some(first),
        }
    }

    /// The columns of `-sorthits` (`columns`) of hit `key`, whose HSPs are `hits` in the
    /// table's order: `SortColumnValues::of` with what the archive gives of them, or the refusal
    /// of a cover of a query of length 0 or of an identity outside `int`
    /// (`SortColumnValues::checked`).
    fn sort_columns(
        &self,
        key: HitKey,
        hits: &[&PairwiseHit],
        columns: SortColumns,
    ) -> Result<SortColumnValues, SortColumnRefusal> {
        let indices = self
            .first
            .and_then(|first| first.get(&key))
            .map(Vec::as_slice);
        SortColumnValues::of(hits, columns, (self.scores, indices)).checked()
    }

    /// The values of hit `key`'s row where its first HSP gives them (read in each pass of the
    /// table, `write_description_table`: none without values).
    #[inline]
    fn of_subject(&self, key: HitKey) -> Option<&'a super::serial::seqalign_read::TableValues> {
        if self.values.is_empty() {
            return None;
        }
        let index = u32::try_from(*self.first?.get(&key)?.first()?).ok()?;
        let at = self
            .values
            .binary_search_by_key(&index, |(index, _)| *index)
            .ok()?;
        Some(&self.values[at].1)
    }
}

/// The values of one row's columns of `-sorthits` (`SortColumns`): as computed, with a `Cover` that
/// a query of length 0 does not have (`SortColumnValues::of`), or as the table writes them, with a
/// cover in every row (`given`, `checked`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct SortColumnValues<Cover = i64> {
    /// `percent_coverage`.
    pub(super) percent_coverage: Cover,
    /// `percent_identity`, not rounded (`shown_identity`).
    pub(super) percent_identity: f64,
}

impl SortColumnValues {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1540-1541,966-970
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954,971-973
    /// The columns of a subject whose row NCBI takes from its first Seq-align's `seq_` scores
    /// (`PairwiseConfig::table_values`): its `seq_percent_coverage` and `seq_percent_identity`,
    /// or the refusal of the first that is wider than its column (`SortColumnRefusal`; the cover
    /// is written first). The shown identity, the identity plus one half cast to an `int`, is 99
    /// above 100; it is wider than its column where it has more characters than `max_ident`
    /// (`m_MaxPercentIdentityLen`, which only the computed rows widen: at least 9, so at or below
    /// -100000000), and outside `int` (from 2147483648 on, NaN) the C++ cast has no defined value.
    fn given(
        values: &super::serial::seqalign_read::TableValues,
        max_ident: usize,
    ) -> Result<Self, SortColumnRefusal> {
        // At most 4 characters.
        if !(-999..=9999).contains(&values.percent_coverage) {
            return Err(SortColumnRefusal::QueryCover(values.percent_coverage));
        }
        let columns = Self {
            percent_coverage: values.percent_coverage,
            percent_identity: values.percent_identity,
        };
        if !columns.identity_in_int() || columns.width() > max_ident {
            return Err(SortColumnRefusal::MaxIdent(values.percent_identity));
        }
        Ok(columns)
    }

    /// Whether the identity plus one half is inside `int` (its truncation from -2147483648 to
    /// 2147483647), where NCBI's cast of it to `int` is defined: not NaN.
    fn identity_in_int(&self) -> bool {
        let shown = 0.5 + self.percent_identity;
        -2_147_483_649.0 < shown && shown < 2_147_483_648.0
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1110-1113,1143-1146
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
    /// The characters of `shown_identity`, which `m_MaxPercentIdentityLen` grows to: that of
    /// `GetPercentMatch` of the same identities wherever either passes 9 (an identity inside
    /// `int`: the two differ only from 99.5 to below 100.5, where `GetPercentMatch` gives 99 for
    /// identities that are not all the columns and this 100).
    fn width(&self) -> usize {
        let shown = self.shown_identity();
        usize::from(shown < 0) + digit_count(shown.unsigned_abs())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:966-970
    /// The identity that the table shows: `percent_identity` plus 0.5, cast to `int`, 99 above 100.
    fn shown_identity(&self) -> i64 {
        let shown = (0.5 + self.percent_identity) as i64;
        if shown > 100 {
            99
        } else {
            shown
        }
    }
}

impl SortColumnValues<Option<i64>> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954,966-973,1110-1113,1143-1146
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161,4272-4275
    /// These computed columns as the table writes them, or the refusal of a value that NCBI casts
    /// to an `int` that cannot hold it, a cast with no defined value: the cover of a query of
    /// length 0, which NCBI writes first (`SortColumnRefusal::NoQueryCover`, decision D-86-Q1),
    /// or an identity whose value plus one half lies outside `int` (NaN too), the `int` that it
    /// shows (`shown_identity`) and that gives the column's width (`GetPercentMatch`; identities
    /// other than 0 over an alignment length of 0 are infinite; x86-64 gives `INT_MIN`). An
    /// explicit rejection (AGENTS.md rule 3).
    fn checked(self) -> Result<SortColumnValues, SortColumnRefusal> {
        let columns = SortColumnValues {
            percent_coverage: self
                .percent_coverage
                .ok_or(SortColumnRefusal::NoQueryCover)?,
            percent_identity: self.percent_identity,
        };
        if columns.identity_in_int() {
            Ok(columns)
        } else {
            Err(SortColumnRefusal::Identity(columns.percent_identity))
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4306
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1525-1530
    /// The columns of the subject whose HSPs are `hits`, the values of each those of its row with
    /// what an archive gives of it (`given`, by its index in `indices`: `GivenScores::scores`),
    /// and whose shown HSP is the best (`shown_hsp`; without one NCBI's identities 0 over a
    /// length of 1): `GetSeqAlignSetCalcParams` with `m_TranslatedNucAlignment` false (TBLASTX's
    /// identities over its nucleotide lengths). The cover is computed without NCBI's `int` product
    /// `100*master_covered_length`, which overflows above about 21 million covered letters; for a
    /// query of length 0 there is none.
    pub(super) fn of(
        hits: &[&PairwiseHit],
        columns: SortColumns,
        (given, indices): (super::hit_sort::GivenScores<'_>, Option<&[HspIndex]>),
    ) -> Self {
        use super::hit_sort::{percent_identity, query_coverage, HspScores};
        let scores: Vec<HspScores> = hits
            .iter()
            .enumerate()
            .map(|(k, hit)| given.scores(hit, || indices?.get(k).copied()))
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:596-610
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:150-151,450-456
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4272-4275
        // A query of length 0 has no cover (decision D-78-Q2): the table's own arithmetic divides
        // by that 0, an `(int)` cast that C++ leaves undefined. LOSAT Web's table has such a query
        // (`SubjectScores::of_occurrences`: psiblast's PHI-BLAST results under a record without
        // letters, whose report NCBI heads `Length=0`) and shows `N/A` (`query_cover_text`), as
        // NCBI's tabular writes `qcovs` (query coverage per subject) of these subjects without
        // `-query_loc`: `InsertSubjectScores` returns at a query length of 0 or less, without a
        // `seq_percent_coverage` (with `-query_loc` it counts against the interval's length). The
        // reports' table refuses it (`SortColumnValues::checked`): `blast_formatter -sorthits` of
        // an archive whose query has no letters.
        let percent_coverage = (columns.query_length > 0).then(|| {
            let covered = query_coverage(&scores);
            let percent_coverage =
                (0.5 + (100 * covered) as f64 / columns.query_length as f64) as i64;
            if percent_coverage > 100 {
                percent_coverage.min(99)
            } else {
                percent_coverage
            }
        });
        let (num_ident, length) = shown_hsp_at(hits).map_or((0, 1), |best| {
            (
                scores[best].num_ident,
                scores[best].alignment_length(columns.tblastx, false),
            )
        });
        Self {
            percent_coverage,
            percent_identity: percent_identity(num_ident, length),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:450-456
/// The text of a Query Cover (`SortColumnValues::percent_coverage`): `N%`, or in LOSAT Web's table
/// (`SubjectScores`) for a query of length 0, which has none, `N/A`, as NCBI's tabular writes
/// `qcovs` there without `-query_loc`.
pub(crate) fn query_cover_text(percent_coverage: Option<i64>) -> String {
    match percent_coverage {
        Some(cover) => format!("{cover}%"),
        None => super::tabular::NA_TEXT.to_string(),
    }
}

/// The subject of `s_idx` among `parsed` when it has parsed Seq-ids (not a `-subject` record shown
/// as one without `-parse_deflines`, `ParsedSubject::shown_as_record`).
/// Whether NCBI's scope gets no Bioseq for subject `s_idx` of a report whose subjects with parsed
/// Seq-ids are `parsed` (by subject index; `ParsedSubject::empty_handle`).
fn finds_no_bioseq(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> bool {
    parsed_subject(parsed, s_idx)
        .is_some_and(crate::report::db_subject::ParsedSubject::empty_handle)
}

/// The call's query of the hits of `group` (one query's), read from its first subject's first
/// hit (`QueryGroup::subject_hits`): which `FoundRecords` asks for where a writer has the group
/// and not the query.
pub(crate) fn group_query(group: &super::x_pairwise_par::QueryGroup<'_>) -> usize {
    group_first_hit(group).map_or(0, |hit| hit.hit.q_idx as usize)
}

/// The length of the query's record that the hits of `group` give (`Hit::query_length`, one
/// query's: BLASTX's, the Bioseq that NCBI's scope finds for the query), read as `group_query`
/// reads the query.
fn group_query_length(group: &super::x_pairwise_par::QueryGroup<'_>) -> usize {
    group_first_hit(group).map_or(0, |hit| hit.hit.query_length)
}

/// The first hit of the first subject of `group` (`QueryGroup::subject_hits`).
fn group_first_hit<'h>(group: &super::x_pairwise_par::QueryGroup<'h>) -> Option<&'h PairwiseHit> {
    group
        .subject_order
        .first()
        .and_then(|s_idx| group.subject_hits.get(s_idx))
        .and_then(|hits| hits.first().copied())
}

/// A record by (the call's query, subject index), ascending (`FoundRecords`).
pub(crate) type FoundRecord = ((u32, u32), Arc<crate::report::db_subject::ParsedSubject>);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
/// The record that the pairwise report writes for a subject whose Bioseq NCBI's scope finds as
/// the query `bioseq` by its Seq-align id (`FoundRecords`): that query's record, with its GIs
/// under `-show_gis` (`show_gis`; the subjects' own records carry it already), and with the
/// subject's Seq-align id `alignment_id` (`subject_alignment_id`), which NCBI's description line
/// shows where the query's title throws and which its line in place of an alignment names
/// (`ParsedSubject::in_place_of`; the query's own record where the scope finds it by that very
/// id, a copy only where it finds it by another one, as `gb|AAA00001|` finds `gb|AAA00001.1|`).
pub(crate) fn found_record(
    bioseq: &crate::report::shown_bioseq::FoundBioseq,
    show_gis: bool,
    alignment_id: &crate::seqid::ParsedSeqId,
) -> Arc<crate::report::db_subject::ParsedSubject> {
    if !show_gis && bioseq.record.is_alignment_id(alignment_id) {
        return Arc::clone(&bioseq.record);
    }
    let record = crate::report::db_subject::ParsedSubject::clone(&bioseq.record);
    let record = if show_gis {
        record.showing_gis(true)
    } else {
        record
    };
    Arc::new(record.in_place_of(alignment_id))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
/// The record that the pairwise report writes for the subject `subject` whose description line
/// writes the title of the query `bioseq` that NCBI's scope finds by the subject's display id
/// (`report::query_bioseq::FoundShown::note_described`), by the rules of that query Bioseq's
/// molecule (`FoundBioseq::protein`): the subject's own record with that title
/// (`ParsedSubject::set_described_as`; its id, heading, `Length=` and rows stay the subject's).
pub(crate) fn described_record(
    subject: &crate::report::db_subject::ParsedSubject,
    bioseq: &crate::report::shown_bioseq::FoundBioseq,
) -> crate::report::db_subject::ParsedSubject {
    let mut record = subject.clone();
    record.set_described_as(std::sync::Arc::clone(&bioseq.record));
    record
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The records that the pairwise report of a query writes for its subjects whose Bioseq NCBI's
/// scope of that query finds as a query (line RG item X7-3; `report::query_bioseq::FoundShown`):
/// the found query's record (`report::shown_bioseq::FoundBioseq::record`), which the description
/// line and the heading read in the subject's place (the rows, their counts and `Length=` read
/// the found letters, `PairwiseHit`). Empty where no reported subject is found, so an ordinary
/// report pays one test per query.
#[derive(Clone, Copy, Default)]
pub(crate) struct FoundRecords<'a>(&'a [FoundRecord]);

impl<'a> FoundRecords<'a> {
    /// The records `records`, by (the call's query, subject index), ascending.
    pub(crate) fn new(records: &'a [FoundRecord]) -> Self {
        debug_assert!(records.windows(2).all(|pair| pair[0].0 < pair[1].0));
        Self(records)
    }

    /// Whether no reported subject is found (or described) as a query: the reports write every
    /// subject's own record.
    pub(crate) fn is_empty(self) -> bool {
        self.0.is_empty()
    }

    /// The parsed subjects `parsed` (by subject index) as the report of the call's query `q_idx`
    /// reads them: borrowed where the scope of that query finds none of them, else a copy with
    /// the found queries' records in their places.
    pub(crate) fn parsed_of<'p>(
        self,
        parsed: &'p [Option<Arc<crate::report::db_subject::ParsedSubject>>],
        q_idx: usize,
    ) -> std::borrow::Cow<'p, [Option<Arc<crate::report::db_subject::ParsedSubject>>]> {
        if self.0.is_empty() {
            return std::borrow::Cow::Borrowed(parsed);
        }
        self.parsed_of_found(parsed, q_idx)
    }

    /// The record in the place of the subject `s_idx` in the report of the call's query `q_idx`,
    /// if any: one test where the scope finds no reported subject, as every row label of the
    /// query-anchored formats asks it.
    #[inline]
    pub(crate) fn record(
        self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<&'a Arc<crate::report::db_subject::ParsedSubject>> {
        if self.0.is_empty() {
            return None;
        }
        let key = (u32::try_from(q_idx).ok()?, s_idx);
        self.0
            .binary_search_by_key(&key, |&(pair, _)| pair)
            .ok()
            .map(|index| &self.0[index].1)
    }

    /// The Seq-ids of the query Bioseq that the scope of the call's query `q_idx` finds in the
    /// place of the subject `s_idx` (`ParsedSubject::record_bioseq_ids`); `None` where it finds
    /// none.
    fn query_ids(self, q_idx: usize, s_idx: u32) -> Option<&'a [crate::seqid::ParsedSeqId]> {
        self.record(q_idx, s_idx)
            .and_then(|record| record.record_bioseq_ids())
    }

    /// The record that the report of the query of `group` writes for the subject `s_idx`: the one
    /// in its place for that query (`record`), else the subject's own among `parsed` (by subject
    /// index). Nothing is copied, and the query is read (`group_query`) only where some subject
    /// has a record here. A heading asks it for every subject of the query
    /// (`QueryGroup::display_before`), which `parsed_in_hit`, the copy for one hit, does not
    /// answer.
    fn record_in<'r>(
        self,
        parsed: ParsedSubjects<'r>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<&'r crate::report::db_subject::ParsedSubject>
    where
        'a: 'r,
    {
        if !self.0.is_empty() {
            if let Some(record) = self.record(group_query(group), s_idx) {
                return Some(record.as_ref());
            }
        }
        parsed.get(s_idx as usize).and_then(Option::as_deref)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
    /// `parsed` as the alignments of the hit `key` of `group` and its description line read it: a
    /// copy with the records of the group's query in their places (`parsed_of`) only where one is
    /// in the place of a subject whose HSPs the hit shows. In a hit of several subjects (whose ids
    /// `Match`) a line in place of an alignment names that HSP's own subject.
    pub(crate) fn parsed_in_hit<'p>(
        self,
        parsed: &'p [Option<Arc<crate::report::db_subject::ParsedSubject>>],
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
    ) -> std::borrow::Cow<'p, [Option<Arc<crate::report::db_subject::ParsedSubject>>]> {
        if self.0.is_empty() {
            return std::borrow::Cow::Borrowed(parsed);
        }
        let q_idx = group_query(group);
        let mut last = None;
        let shows_found = group.subject_hits[&key].iter().any(|hit| {
            let s_idx = hit.hit.s_idx;
            last.replace(s_idx) != Some(s_idx) && self.record(q_idx, s_idx).is_some()
        });
        if shows_found {
            self.parsed_of_found(parsed, q_idx)
        } else {
            std::borrow::Cow::Borrowed(parsed)
        }
    }

    #[cold]
    #[inline(never)]
    fn parsed_of_found<'p>(
        self,
        parsed: &'p [Option<Arc<crate::report::db_subject::ParsedSubject>>],
        q_idx: usize,
    ) -> std::borrow::Cow<'p, [Option<Arc<crate::report::db_subject::ParsedSubject>>]> {
        let query = q_idx as u32;
        let start = self.0.partition_point(|&((q, _), _)| q < query);
        let end = self.0.partition_point(|&((q, _), _)| q <= query);
        if start == end {
            return std::borrow::Cow::Borrowed(parsed);
        }
        let mut shown = parsed.to_vec();
        for ((_, s_idx), record) in &self.0[start..end] {
            let s_idx = *s_idx as usize;
            if shown.len() <= s_idx {
                shown.resize(s_idx + 1, None);
            }
            shown[s_idx] = Some(Arc::clone(record));
        }
        std::borrow::Cow::Owned(shown)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The reported sequences of a search as its reports ask which of them NCBI's scope finds or
/// describes as a query (line RG item X7-3): the finds of the call's queries (`seen`), the
/// sequences' ordinal ids (`ordinals`: a `-db` search's; `None` for a subject set, whose finds
/// are numbered by subject index, line RG-XT item X7-6) and the records that the reports write
/// for them (`parsed`), by rank. The one owner, for BLASTN, BLASTX (with RPSTBLASTN) and TBLASTX,
/// of the find of a (query, rank) pair ([`ReportedFinds::of`]), of whether a rank's record is a
/// holder's ([`ReportedFinds::holds_other`]) and of the records that the pairwise report writes
/// in the subjects' places ([`ReportedFinds::records`], [`FoundRecords`]); each program only says
/// where its pairs come from. The default finds nothing.
#[derive(Clone, Copy, Default)]
pub(crate) struct ReportedFinds<'a> {
    seen: crate::report::query_bioseq::FoundFrom<'a>,
    ordinals: Option<&'a [u32]>,
    parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
}

impl<'a> ReportedFinds<'a> {
    /// The finds `seen` of the reported sequences of ordinal ids `ordinals` (`None`: a subject
    /// set's, by subject index), whose records the reports write as `parsed` (both by rank;
    /// `parsed` empty where none has parsed Seq-ids).
    pub(crate) fn new(
        seen: crate::report::query_bioseq::FoundFrom<'a>,
        ordinals: Option<&'a [u32]>,
        parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ) -> Self {
        Self {
            seen,
            ordinals,
            parsed,
        }
    }

    /// The number that `seen` knows rank `rank` by: its ordinal id in a `-db` search, its subject
    /// index in a subject set.
    #[inline]
    fn ordinal(self, rank: usize) -> Option<u32> {
        match self.ordinals {
            Some(ordinals) => ordinals.get(rank).copied(),
            None => u32::try_from(rank).ok(),
        }
    }

    /// Whether some reported sequence is found as a query by its Seq-align id (not only
    /// described as one, `FoundFrom::any`).
    #[inline]
    pub(crate) fn any(self) -> bool {
        self.seen.any()
    }

    /// The query Bioseq that the scope of the call's query `q_idx` finds for the sequence of rank
    /// `rank` by its Seq-align id (`FoundFrom::of`).
    #[inline]
    pub(crate) fn of(
        self,
        q_idx: usize,
        rank: usize,
    ) -> Option<&'a crate::report::shown_bioseq::FoundBioseq> {
        self.seen.of(q_idx, self.ordinal(rank)?)
    }

    /// The query Bioseq of [`ReportedFinds::of`], with whether it is the call's query `q_idx`'s
    /// own (`FoundFrom::of_with_own`): the query-anchored formats give a query's own Bioseq the
    /// query's row.
    #[inline]
    pub(crate) fn of_with_own(
        self,
        q_idx: usize,
        rank: usize,
    ) -> Option<(&'a crate::report::shown_bioseq::FoundBioseq, bool)> {
        self.seen.of_with_own(q_idx, self.ordinal(rank)?)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    /// The molecules of the Bioseqs that NCBI's scope of each of the `queries` queries finds for
    /// the subjects of the pairs `found_pairs` (the call's query, rank: the pairs of the found
    /// records, `FoundRecords`), by query index (`ReportSequences::subject_proteins`, which the
    /// query-anchored sections' merge reads as `CAlnMixSeq::m_IsAA`): the found query's Bioseq's
    /// (`FoundBioseq::protein`) where the scope finds one for the subject's Seq-align id
    /// ([`ReportedFinds::of`]), else `subject_protein`, the program's subjects'. A query with none
    /// has an empty vector, so that only a section with a find reads one; none at all where no
    /// pair has a find.
    pub(crate) fn found_proteins(
        self,
        queries: usize,
        found_pairs: impl IntoIterator<Item = (u32, u32)>,
        subject_protein: bool,
    ) -> Vec<Vec<bool>> {
        let mut proteins: Vec<Vec<bool>> = Vec::new();
        for (q_idx, rank) in found_pairs {
            let (q_idx, rank) = (q_idx as usize, rank as usize);
            let Some(found) = self.of(q_idx, rank) else {
                continue;
            };
            if proteins.is_empty() {
                proteins = vec![Vec::new(); queries];
            }
            let of_query = &mut proteins[q_idx];
            if of_query.len() <= rank {
                of_query.resize(rank + 1, subject_protein);
            }
            of_query[rank] = found.protein();
        }
        proteins
    }

    /// Whether the record that the reports write for the sequence of rank `rank` is another
    /// sequence's, a holder's (`common::database::ShownHolders::shown`, line DBID hr-2): its
    /// letters and display id are the holder's.
    pub(crate) fn holds_other(self, rank: usize) -> bool {
        self.parsed
            .get(rank)
            .and_then(Option::as_deref)
            .and_then(crate::report::db_subject::ParsedSubject::database_sequence)
            .is_some_and(|holder| Some(holder.ordinal()) != self.ordinal(rank))
    }

    /// The records that the pairwise report writes in the places of the reported sequences of
    /// the pairs `pairs` (the call's query, rank), by pair, ascending ([`FoundRecords::new`]):
    /// the record of the query Bioseq that the scope finds by a sequence's Seq-align id
    /// ([`found_record`], with its GIs under `-show_gis`, `show_gis`, and the sequence's Seq-align
    /// id, `subject_alignment_id` of its record or ordinal id), or the sequence's own with
    /// the title of the query that its display id names ([`described_record`], by that query's
    /// molecule; not where the record written is a holder's, [`Self::holds_other`]). Empty,
    /// without a walk of `pairs`, where the scope finds and describes none, which costs one test.
    pub(crate) fn records(
        self,
        pairs: impl IntoIterator<Item = (u32, u32)>,
        show_gis: bool,
    ) -> Vec<FoundRecord> {
        use crate::report::query_bioseq::ShownQuery;
        if !self.seen.shows_any() {
            return Vec::new();
        }
        let mut records = Vec::new();
        let mut previous = None;
        for pair in pairs {
            if previous.replace(pair) == Some(pair) {
                continue;
            }
            let (q_idx, rank) = (pair.0 as usize, pair.1 as usize);
            let Some(ordinal) = self.ordinal(rank) else {
                continue;
            };
            let record = match self.seen.shown_query(q_idx, ordinal) {
                None => continue,
                Some(ShownQuery::Found(bioseq)) => found_record(
                    bioseq,
                    show_gis,
                    &subject_alignment_id(self.parsed, self.ordinals, pair.1),
                ),
                Some(ShownQuery::Described(bioseq)) => {
                    let Some(subject) = self
                        .parsed
                        .get(rank)
                        .and_then(Option::as_deref)
                        .filter(|_| !self.holds_other(rank))
                    else {
                        continue;
                    };
                    Arc::new(described_record(subject, bioseq))
                }
            };
            records.push((pair, record));
        }
        records.sort_unstable_by_key(|&(pair, _)| pair);
        records.dedup_by_key(|&mut (pair, _)| pair);
        records
    }
}

/// The part of the query-anchored sections' sequences that NCBI's scope finds as queries (line RG
/// item X7-3): the one owner, for BLASTX's, TBLASTN's and TBLASTX's sections
/// (`AnchoredSequences` of each), of the records written for the found sequences (`found`), the
/// found query Bioseqs (`finds`) and their molecules (`proteins`, [`ReportedFinds::found_proteins`]).
/// Every lookup asks first whether the scope finds anything (`found`'s emptiness), so an ordinary
/// run asks nothing more per row.
pub(crate) struct AnchoredFinds<'a> {
    found: FoundRecords<'a>,
    finds: ReportedFinds<'a>,
    /// The molecules of the found Bioseqs by query and rank; empty where `found` is.
    proteins: Vec<Vec<bool>>,
    /// Whether the program's subjects are proteins (the molecule of a rank without a find).
    subject_protein: bool,
}

impl<'a> AnchoredFinds<'a> {
    /// The finds of a report of `queries` queries: `found` the records written for the found
    /// sequences, `finds` the reported sequences' finds, `subject_protein` whether the program's
    /// subjects are proteins (the molecule of a rank without a find).
    pub(crate) fn new(
        queries: usize,
        found: FoundRecords<'a>,
        finds: ReportedFinds<'a>,
        subject_protein: bool,
    ) -> Self {
        let proteins = if found.is_empty() {
            Vec::new()
        } else {
            finds.found_proteins(
                queries,
                found.0.iter().map(|&(pair, _)| pair),
                subject_protein,
            )
        };
        Self {
            found,
            finds,
            proteins,
            subject_protein,
        }
    }

    /// Whether the scope finds no reported sequence as a query: nothing then reads a find.
    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.proteins.is_empty()
    }

    /// The query Bioseq that the scope of the call's query `q_idx` finds for the reported
    /// sequence of rank `s_idx`, with whether it is that query's own
    /// ([`ReportedFinds::of_with_own`]); asked only where the scope finds one for some sequence.
    #[inline]
    fn at(
        &self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<(&'a crate::report::shown_bioseq::FoundBioseq, bool)> {
        if self.found.is_empty() {
            return None;
        }
        self.finds.of_with_own(q_idx, s_idx as usize)
    }

    /// Whether the scope of query `q_idx` finds the query's own Bioseq for the reported sequence
    /// of rank `s_idx` (`ReportSequences::subject_is_query`).
    #[inline]
    pub(crate) fn is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        self.at(q_idx, s_idx).is_some_and(|(_, own)| own)
    }

    /// Whether the scope of query `q_idx` finds the query's own Bioseq for some reported
    /// sequence: its section's merge then keeps that sequence's rows on the query's, and NCBI
    /// BLAST+ aborts on or throws in some ([`anchored_section_stop`]).
    pub(crate) fn has_own_find(&self, q_idx: usize) -> bool {
        self.proteins.get(q_idx).is_some_and(|proteins| {
            (0..proteins.len()).any(|rank| self.is_query(q_idx, rank as u32))
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
    /// Whether the scope of query `q_idx` finds a Bioseq of the other molecule than the program's
    /// subjects for some reported sequence (a protein query as a TBLASTN subject, a nucleotide
    /// one as a BLASTX or RPSTBLASTN subject): `CAlnMix` reads that row at the width of its
    /// Bioseq's molecule (`m_IsAA`), not of its Dense-seg's, so its section's merge mixes the
    /// widths as a PSSM query of the molecule other does (`query_anchored::aln_mix` module doc)
    /// and can end where NCBI has no checkable result ([`Self::refuse_aborts`]).
    pub(crate) fn has_other_molecule_find(&self, q_idx: usize) -> bool {
        self.proteins
            .get(q_idx)
            .is_some_and(|proteins| proteins.iter().any(|&p| p != self.subject_protein))
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:304-305
    /// Appends the letters `from..=to` of the query Bioseq that the scope of query `q_idx` finds
    /// for the reported sequence of rank `s_idx` (`shown_bioseq::FoundBioseq::letters`), its
    /// `CSeqVector` stopping at its end; `false`, appending nothing, where it finds none.
    pub(crate) fn letters(
        &self,
        q_idx: usize,
        s_idx: u32,
        from: u64,
        to: u64,
        out: &mut Vec<u8>,
    ) -> bool {
        let Some((found, _)) = self.at(q_idx, s_idx) else {
            return false;
        };
        let letters = found.letters();
        let end = (to as usize + 1).min(letters.len());
        let start = (from as usize).min(end);
        out.extend_from_slice(&letters[start..end]);
        true
    }

    /// The length of the query Bioseq that the scope of query `q_idx` finds for the reported
    /// sequence of rank `s_idx`, whose rows can read past its end (`ReportSequences::subject_size`).
    pub(crate) fn size(&self, q_idx: usize, s_idx: u32) -> Option<u64> {
        self.at(q_idx, s_idx)
            .map(|(found, _)| u64::try_from(found.letters().len()).unwrap_or(u64::MAX))
    }

    /// The molecules of the Bioseqs that the scope of query `q_idx` finds for the subjects, by
    /// rank (`ReportSequences::subject_proteins`); `None` for a query without a find.
    pub(crate) fn proteins(&self, q_idx: usize) -> Option<&[bool]> {
        self.proteins
            .get(q_idx)
            .filter(|proteins| !proteins.is_empty())
            .map(Vec::as_slice)
    }

    /// The record written for the reported sequence of rank `s_idx` of query `q_idx`'s section
    /// where the scope finds a query Bioseq for it ([`FoundRecords::record`]).
    #[inline]
    pub(crate) fn record(
        &self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<&'a Arc<crate::report::db_subject::ParsedSubject>> {
        self.found.record(q_idx, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    /// Before the report's first byte, each query whose own Bioseq the scope finds for a reported
    /// sequence that its section aligns ([`Self::has_own_find`]): its merge keeps that sequence's
    /// rows on the query's (`fPreserveRows`) and NCBI BLAST+ aborts on some
    /// ([`anchored_section_stop`] with the section rows `rows` of each query, the report's `hits`,
    /// `titles`, `parsed` and `loads`, and the records that the report writes in the subjects'
    /// places, `found`, as the section's writer reads them); the error of the first that aborts
    /// (`query_anchored::aborted_section`, of `program`, named by the query's Seq-align ids that
    /// `believed` gives: `FastaRecord::seq_loc_believed`). One that throws is written by its
    /// section, NCBI's prefix and then its exception. Asks nothing where the scope finds no
    /// reported sequence.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn refuse_aborts<'b>(
        &self,
        view: PairwiseView,
        sort: super::hit_sort::ReportSort,
        num_alignments: usize,
        rows: impl Fn(usize) -> SectionRows,
        (hits, titles, parsed, loads): (
            &[PairwiseHit],
            &[Arc<[u8]>],
            &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
            Option<&crate::report::db_subject::HitLoads>,
        ),
        believed: impl Fn(usize) -> Option<&'b crate::blastinput::fasta_reader::believed::BelievedIds>,
        program: &str,
    ) -> anyhow::Result<()> {
        for q_idx in 0..self.proteins.len() {
            if !self.has_own_find(q_idx) && !self.has_other_molecule_find(q_idx) {
                continue;
            }
            let stop = anchored_section_stop(
                view,
                sort,
                num_alignments,
                q_idx,
                rows(q_idx),
                (
                    hits,
                    super::hit_sort::GivenScores::NONE,
                    super::x_pairwise_par::SortReread::BY_SUBJECTS,
                ),
                &[],
                titles,
                (parsed, self.found, loads),
                |s_idx| self.is_query(q_idx, s_idx),
                super::query_anchored::FoundMolecules {
                    subjects: self.proteins(q_idx),
                    ..Default::default()
                },
            )?;
            if stop == Some(super::query_anchored::MergeStop::Aborts) {
                return Err(super::query_anchored::aborted_section(
                    believed(q_idx),
                    program,
                ));
            }
        }
        Ok(())
    }
}

fn parsed_subject(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> Option<&crate::report::db_subject::ParsedSubject> {
    parsed
        .get(s_idx as usize)
        .and_then(Option::as_deref)
        .filter(|subject| !subject.shown_as_record())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
/// The record in the place of the subject `s_idx` among `parsed` that the reports show as a record
/// read without `-parse_deflines` (`ParsedSubject::shown_as_record`, which `parsed_subject` leaves
/// out): a `-subject` record's own, or a found query's (`FoundRecords`, under `-subject` or `-db`),
/// whose Bioseq NCBI shows by its title (`GetSeqIdList` puts the title's first word in the place
/// of its `lcl|Subject_` id). Its heading and description line take that record's title, never
/// the subject's own or stored one (line RG item X7-6, review RR-a3 N1 and N4).
fn titled_record(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
) -> Option<&crate::report::db_subject::ParsedSubject> {
    parsed
        .get(s_idx as usize)
        .and_then(Option::as_deref)
        .filter(|record| record.shown_as_record())
}

/// The description-table label of the subject `s_idx` whose record `parsed` holds (by subject
/// index; a found query's in its subject's place, `FoundRecords`), `title` and `source` the
/// `-subject` record's title or the database sequence's stored title and source:
/// `database_description_label` of that record, or of a record shown as one (`titled_record`) by
/// its own title and source (a Bioseq of a BLAST archive's request by the titles of the whole
/// Bioseq, `RecordTitle::of`, `record_description_label`). `thrown`: the report reads the subject
/// where its load throws.
pub(crate) fn subject_description_label(
    title: &[u8],
    source: &super::defline::SourceTaxname,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    s_idx: u32,
    protein: bool,
    thrown: bool,
) -> DescriptionLabel {
    let (title, source) = titled_record(parsed, s_idx).map_or((title, source), |record| {
        (record.first_title(), record.source())
    });
    record_description_label(
        RecordTitle::of(title, parsed, s_idx),
        source,
        parsed_subject(parsed, s_idx),
        protein,
        thrown,
    )
}

/// The id of NCBI's line in place of each alignment of the subject `s_idx` whose alignment NCBI
/// cannot write (`write_subject_alignments_part`, `UnreadableQuery`): `GetSeqIdString` of the
/// Seq-align id (`subject_alignment_id`): of a parsed id `ParsedSubject::skipped_id` (`Subject_9`
/// of `lcl|Subject_9`), `BL_ORD_ID:<oid>` or `Subject_N` of a subject without one.
pub(crate) fn subject_skipped_id(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    oids: Option<&[u32]>,
    s_idx: u32,
) -> Vec<u8> {
    if let Some(subject) = parsed.get(s_idx as usize).and_then(Option::as_deref) {
        return subject.skipped_id().to_vec();
    }
    let mut text = Vec::new();
    let id = subject_alignment_id(parsed, oids, s_idx);
    crate::seqid::label::content(&id, false, &mut text);
    text
}

/// The Seq-align id of the subject `s_idx`: its parsed id (`ParsedSubject::alignment_id`); of a
/// database sequence without one (`oids`, the OIDs of the listed subjects) the general id
/// `gnl|BL_ORD_ID|<oid>`; of a `-subject` record without one the local id `lcl|Subject_N`
/// (N = `s_idx` + 1).
pub(crate) fn subject_alignment_id<'p>(
    parsed: &'p [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    oids: Option<&[u32]>,
    s_idx: u32,
) -> std::borrow::Cow<'p, crate::seqid::ParsedSeqId> {
    use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};
    use std::borrow::Cow;
    match (parsed.get(s_idx as usize).and_then(Option::as_deref), oids) {
        (Some(subject), _) => Cow::Borrowed(subject.alignment_id()),
        (None, Some(oids)) => Cow::Owned(ParsedSeqId::General(Dbtag {
            db: b"BL_ORD_ID".to_vec(),
            tag: ObjectId::Id(i32::try_from(oids[s_idx as usize]).expect("an OID is NCBI's int")),
        })),
        (None, None) => Cow::Owned(ParsedSeqId::Local(ObjectId::Str(
            format!("Subject_{}", u64::from(s_idx) + 1).into_bytes(),
        ))),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2145-2154
/// The Seq-id text of the Seq-align id of subject `s_idx` without and with its version
/// (`CSeq_id::GetSeqIdString` with false and true, `x_pairwise_par::QuerySections::
/// alignment_id_texts`): `subject_skipped_id`, and with the version the label of a parsed id
/// (`seqid::label::content`); `BL_ORD_ID:<oid>` (`oids = Some`) and `Subject_N` (`oids = None`)
/// have no version.
fn subject_alignment_id_texts(
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    oids: Option<&[u32]>,
    s_idx: u32,
) -> [Vec<u8>; 2] {
    let id = subject_skipped_id(parsed, oids, s_idx);
    let versioned = match parsed.get(s_idx as usize).and_then(Option::as_deref) {
        Some(subject) => {
            let mut text = Vec::new();
            crate::seqid::label::content(subject.alignment_id(), true, &mut text);
            text
        }
        None => id.clone(),
    };
    [id, versioned]
}

/// A description line's label in NCBI's two parts (`x_DisplayDeflineTableBody`): the id text
/// (`gi|N|` and the id, the `line_length` that NCBI counts before the title; under `-html` the
/// text of the sequence's link) and the title (`line_component`: the defline, after two spaces
/// where a gi was written; under `-html` HTML-encoded). The plain line writes them as one string
/// (`write_cut`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:883-913
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DescriptionLabel {
    /// The id text (`ParsedSubject::description`'s start; empty for a title alone).
    pub id: Vec<u8>,
    /// The title.
    pub title: Vec<u8>,
    /// Whether the line is that of NCBI's `catch` (`x_GetDeflineInfo`: the subject's title or its
    /// load throws; the id text is the Seq-align id's and the title `Unknown`): its `-html` row
    /// has no score link and links the Seq-align id (`HtmlReport::description_links`).
    pub caught: bool,
}

impl DescriptionLabel {
    /// A label of a title alone (a generated defline).
    pub fn title_only(title: Vec<u8>) -> Self {
        DescriptionLabel {
            id: Vec::new(),
            title,
            caught: false,
        }
    }

    /// The plain label on the description line: the id text and the title as one string cut to
    /// 68 columns (a longer one is its first 65 bytes and `...`), or padded to them.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:915-918,930
    /// String widths are byte counts, including non-ASCII FASTA titles. (NCBI cuts the title
    /// alone, which is the same cut for an id text of up to 65 bytes; a longer id is refused
    /// before any output (`common/database.rs`, `report/db_subject.rs`), so the cut of the
    /// whole label below never cuts the id.)
    fn write_cut<W: Write>(&self, writer: &mut W) -> io::Result<()> {
        // A label of a title alone is written as the joined label was: one write of its letters.
        let (id, title, cut) = self.cut();
        if id > 0 {
            writer.write_all(&self.id[..id])?;
        }
        writer.write_all(&self.title[..title])?;
        if cut {
            writer.write_all(b"...")
        } else {
            write_spaces(writer, 68 - id - title)
        }
    }

    /// The bytes of the id text and of the title that the line keeps and whether `...` follows
    /// (`write_cut`): a label longer than 68 columns keeps 65 bytes.
    fn cut(&self) -> (usize, usize, bool) {
        if self.id.len() + self.title.len() > 68 {
            let id = self.id.len().min(65);
            (id, 65 - id, true)
        } else {
            (self.id.len(), self.title.len(), false)
        }
    }

    /// The `-html` label (`write_cut` with `eHtml`): the link `link` (the line's id URL), the id
    /// text, `</a>` after a link, then the cut title `HTMLEncode`d; the cut and the padding count
    /// the raw bytes (`line_length`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:883-885, 909-931
    fn write_html<W: Write>(&self, writer: &mut W, link: &[u8]) -> io::Result<()> {
        let (id, title, cut) = self.cut();
        writer.write_all(link)?;
        writer.write_all(&self.id[..id])?;
        if !link.is_empty() {
            writer.write_all(b"</a>")?;
        }
        let mut encoded = Vec::new();
        super::html::html_encode_into(&self.title[..title], &mut encoded);
        writer.write_all(&encoded)?;
        if cut {
            writer.write_all(b"...")
        } else {
            write_spaces(writer, 68 - id - title)
        }
    }
}

/// The label and bit-score columns of one description row (`write_description_table` and
/// `psiblast_round::RoundSections::write_part`): plain (`DescriptionLabel::write_cut` and the
/// score), or `-html` (`HtmlRows::write_start`).
fn write_description_row_start<W: Write>(
    writer: &mut W,
    label: &DescriptionLabel,
    rank: (u32, usize),
    bits: &str,
    max_score: usize,
    html: Option<HtmlRows<'_>>,
    place: super::query_warnings::ReportHook<'_, '_, W>,
) -> io::Result<()> {
    match html {
        None => {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:396-397
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
            // The line's subject (`x_FillDeflineAndId`, not on the row of NCBI's `catch`) reads
            // its definition line twice before the line, each read posting for the bytes of its
            // title that NCBI replaces (the formatter reads at
            // `common::database::check_reported_title`).
            if place.takes_titles() && !label.caught {
                place.at(
                    super::query_warnings::ReportPlace::Titles(rank.0, 2),
                    writer,
                )?;
            }
            label.write_cut(writer)?;
            write!(writer, "  {bits:<max_score$}")
        }
        Some(html) => html.write_start(writer, label, rank, bits, max_score, place),
    }
}

/// The `-html` inputs of a description table (`write_description_table`): the report's links and
/// OIDs (`PairwiseConfig::html`) and the subjects with parsed Seq-ids by subject index (those of
/// the labels).
#[derive(Clone, Copy)]
struct HtmlRows<'a> {
    report: &'a super::html_ids::HtmlReport,
    /// What the report does after a throw (`PairwiseConfig::after_throw`), where its description
    /// lines end the run (`AfterThrow::description_end`).
    after: crate::report::db_subject::AfterThrow,
    parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// What the report's loads do at each subject, by subject (`ScopeLoads::thrown`): those of the
    /// query's report (`HitLoads::in_report`) where the call is of several batches (BLASTP's,
    /// psiblast's), else the call's record (`HitLoads::merged`).
    loads: crate::report::db_subject::ScopeLoads<'a>,
}

impl<'a> HtmlRows<'a> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1588-1611
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3904-3907
    /// Where the `-html` rows of the subjects `described` (in their order) end the run: the
    /// position of the first whose load throws (`ScopeLoads::thrown`) and its exception, as the
    /// report's answer says (`AfterThrow::description_end`, which the model of the loads asks
    /// too): the `catch` of the row's load makes the row's link, whose `GetIDUrl` loads the
    /// subject again with the scope, and that throw leaves the report. The writer returns the
    /// exception there as its error (`x_pairwise_par::end_here`), after the rows before it and the
    /// row's own read; the plain row is the `catch`'s `Unknown`.
    fn end(self, described: &[u32]) -> Option<(usize, &'a crate::ncbi_exception::NcbiException)> {
        let at = self.after.description_end(described.iter(), |&s_idx| {
            self.loads.thrown(s_idx as usize).is_some()
        })?;
        Some((at, self.loads.thrown(described[at] as usize)?))
    }

    /// The start of the `-html` description row of rank `rank` (from 1) for the subject `s_idx`
    /// with the label `label` and the bit score `bits` (in a column of `max_score`): the label
    /// (`DescriptionLabel::write_html`), two spaces, then the bit score inside the score link (none
    /// on the row of NCBI's `catch`, `DescriptionLabel::caught`). The row's links read NCBI's
    /// formatter registry (`HtmlPost`), which `place` writes before the row's bytes, also before
    /// the registry's exception.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:932-939
    fn write_start<W: Write>(
        self,
        writer: &mut W,
        label: &DescriptionLabel,
        (s_idx, rank): (u32, usize),
        bits: &str,
        max_score: usize,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let parsed = self.parsed.get(s_idx as usize).and_then(Option::as_deref);
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:396-397
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:494-498
        // The two reads of the subject's definition line (`write_description_row_start`) come
        // before and after the id link's reads of the registry (`GetIDUrl`).
        let title_read = |place: super::query_warnings::ReportHook<'_, '_, W>, writer: &mut W| {
            if place.takes_titles() && !label.caught {
                place.at(super::query_warnings::ReportPlace::Titles(s_idx, 1), writer)
            } else {
                Ok(())
            }
        };
        title_read(&mut *place, writer)?;
        let mut posts = Vec::new();
        let links = self
            .report
            .description_links(parsed, s_idx, rank, label.caught, &mut posts);
        for post in posts {
            place.at(super::query_warnings::ReportPlace::Html(post), writer)?;
        }
        title_read(&mut *place, writer)?;
        let (link, score) = links?;
        label.write_html(writer, &link)?;
        writer.write_all(b"  ")?;
        writer.write_all(&score)?;
        writer.write_all(bits.as_bytes())?;
        if !score.is_empty() {
            writer.write_all(b"</a>")?;
        }
        write_spaces(writer, max_score.saturating_sub(bits.len()))
    }
}

/// The description-table label of a database sequence or a `-subject` record (before the cut to
/// the line): the title that `GenerateDefline` makes of the stored title `title` and the source
/// `source` of the Bioseq, which an empty title is made from, or for a sequence with parsed
/// Seq-ids its id and title (`ParsedSubject::description_line`); where the title throws
/// (`Unknown`: NCBI's `HtmlDecode` cannot decode it) or the load does (`thrown`), the line of
/// NCBI's `catch` (`DescriptionLabel::caught`; the Seq-align id of a sequence with parsed Seq-ids,
/// `ParsedSubject::thrown_description`; none is shown of one without).
pub fn database_description_label(
    title: &[u8],
    source: &super::defline::SourceTaxname,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    protein: bool,
    thrown: bool,
) -> DescriptionLabel {
    let record = RecordTitle {
        title,
        bioseq: None,
        headed: true,
    };
    record_description_label(record, source, parsed, protein, thrown)
}

/// `database_description_label` of a subject whose title is `record`'s (a Bioseq of a BLAST
/// archive's request has the titles of the whole Bioseq, `RecordTitle::of`).
fn record_description_label(
    record: RecordTitle<'_>,
    source: &super::defline::SourceTaxname,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    protein: bool,
    thrown: bool,
) -> DescriptionLabel {
    if let Some(subject) = parsed {
        let (id, title, caught) = if thrown {
            let (id, title) = subject.thrown_description();
            (id, title, true)
        } else {
            subject.description_line(protein)
        };
        return DescriptionLabel {
            id,
            title: title.text,
            caught,
        };
    }
    let facts = super::defline::BioseqFacts::of_source(source.name().ok().flatten());
    match record.defline(protein, true, &facts) {
        Ok(defline) => DescriptionLabel::title_only(defline.into_owned()),
        Err(super::defline::UnknownEncoding) => DescriptionLabel {
            id: Vec::new(),
            title: b"Unknown".to_vec(),
            caught: true,
        },
    }
}

// The description table of BLASTN, BLASTP, TBLASTN and TBLASTX: a subject's line is the
// title of its record (`write_description_table`).
fn write_blastn_description_table<W: Write>(
    writer: &mut W,
    described: (&[HitKey], &dyn Fn(HitKey) -> u32),
    last_row_counted: bool,
    subject_hits: &rustc_hash::FxHashMap<HitKey, Vec<&PairwiseHit>>,
    // The rows taken from their first Seq-align's scores (`GivenRows`).
    given: GivenRows<'_>,
    subject_titles: &rustc_hash::FxHashMap<HitKey, Vec<u8>>,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    sources: &[super::defline::SourceTaxname],
    show_sum_n: bool,
    protein: bool,
    columns: Option<SortColumns>,
    place: super::query_warnings::ReportHook<'_, '_, W>,
    // `-html`: the report's links and OIDs (`PairwiseConfig::html`), with what it does after a
    // throw (`PairwiseConfig::html_rows`).
    html: Option<(
        &super::html_ids::HtmlReport,
        crate::report::db_subject::AfterThrow,
    )>,
    // The reports' loads, and the call's query whose report this is: a description reads the
    // loads of that query batch's scope (`HitLoads::describes_thrown_in`, line DBID hlb).
    (loads, report): (&crate::report::db_subject::HitLoads, usize),
    // Where the rows' ranges throw (`write_description_table`; TBLASTN's, `described_row_range`).
    rows_throw: Option<EmptyRowsStop>,
) -> io::Result<()> {
    write_description_table(
        writer,
        described,
        last_row_counted,
        subject_hits,
        given,
        show_sum_n,
        columns,
        |key| {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498
            // The description keeps the prefixes (`fLeavePrefixSuffix`, `defline.rs`).
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1579-1592
            // A subject whose load throws where the report reads it (`loads`,
            // `HitLoads::describes_thrown_in`, `thrown_description`) takes the `catch` of that line
            // too: its description is the Seq-align id and `Unknown`.
            let (title, s_idx) = (
                subject_titles.get(&key).map_or(&[][..], Vec::as_slice),
                described.1(key),
            );
            subject_description_label(
                title,
                stored_source(sources, s_idx),
                parsed,
                s_idx,
                protein,
                loads.describes_thrown_in(report, s_idx as usize),
            )
        },
        place,
        // The call's record (`HitLoads::merged`): BLASTN's and TBLASTX's calls are of one query
        // batch; TBLASTN refuses a found subject whose lookup throws before its reports (open case
        // and owner: `common::database::BatchPrefetch::prefetch_fails_among`).
        html.map(|(report, after)| HtmlRows {
            report,
            after,
            parsed,
            loads: loads.merged(),
        }),
        rows_throw,
    )
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_results.hpp:58-160
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:60-148
/// NCBI's `CBlastAncillaryData` of one query as the footer prints it
/// (`CBlastFormat::x_PrintOneQueryFooter`): the Karlin blocks that the results keep in the
/// slots the footer reads, the Gumbel block, and the search space. The one value of every
/// footer of the pairwise reports (`write_query_footer`); the search programs make it from
/// their statistics (`of_search`), blast_formatter from the archive (`of_archive`).
#[derive(Debug, Clone, Copy)]
pub struct Ancillary {
    /// The ungapped block (`GetUngappedKarlinBlock`), `None` where the results have none.
    pub ungapped: Option<KarlinParams>,
    /// The gapped block (`GetGappedKarlinBlock`), `None` where the results have none.
    pub gapped: Option<KarlinParams>,
    /// The Gumbel block (`GetGumbelBlock`): its columns follow each block's.
    pub gumbel: Option<BlastGumbelBlk>,
    /// `GetSearchSpace`.
    pub search_space: i64,
}

impl Ancillary {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:72-115
    /// The search's constructor of the query whose Karlin blocks are `karlin` (ungapped,
    /// gapped; `None` for an invalid query, which has neither) in a gapped search (`gapped`):
    /// a block whose Lambda is below 0 is left out (`stats::tables::ancillary_kept`), an
    /// ungapped search has no gapped block and no Gumbel block, a gapped one the Gumbel block
    /// `gumbel` where the program makes it.
    pub fn of_search(
        karlin: Option<(KarlinParams, KarlinParams)>,
        gumbel: Option<BlastGumbelBlk>,
        gapped: bool,
        search_space: i64,
    ) -> Self {
        let kept = |block: KarlinParams| {
            crate::stats::tables::ancillary_kept(block.lambda).then_some(block)
        };
        Ancillary {
            ungapped: karlin.and_then(|(ungapped, _)| kept(ungapped)),
            gapped: karlin
                .filter(|_| gapped)
                .and_then(|(_, gapped_block)| kept(gapped_block)),
            gumbel: gumbel.filter(|_| gapped && karlin.is_some()),
            search_space,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:117-148
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2238-2250
    /// The formatter's constructor (`GetResultSet` of an archive): both blocks as the archive
    /// gives them (`(lambda, K, H)`, 0 where it has none of the kind), whatever their values,
    /// and no Gumbel block. In the Psi slots where the run's task is psiblast; a footer that
    /// reads the other slots (`psi_slots_read` differs from `psi_task`: a deltablast archive
    /// without the psiblast parameters) finds none.
    pub fn of_archive(
        ungapped: (f64, f64, f64),
        gapped: (f64, f64, f64),
        search_space: i64,
        psi_task: bool,
        psi_slots_read: bool,
    ) -> Self {
        let block = |(lambda, k, h): (f64, f64, f64)| KarlinParams {
            lambda,
            k,
            h,
            alpha: 0.0,
            beta: 0.0,
        };
        let found = psi_task == psi_slots_read;
        Ancillary {
            ungapped: found.then(|| block(ungapped)),
            gapped: found.then(|| block(gapped)),
            gumbel: None,
            search_space,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:444-478
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:585-619
/// `x_PrintOneQueryFooter` of `ancillary`: the first `NcbiEndl` (a flush), each block present
/// (`PrintKAParameters`, with the Gumbel block's columns where it has one), the search space,
/// and the two blank lines that follow it (the next query's preamble or the epilog) when
/// `trailing`.
fn write_query_footer<W: crate::report::ostream::ReportWrite>(
    writer: &mut W,
    ancillary: &Ancillary,
    trailing: bool,
) -> io::Result<()> {
    crate::report::ostream::ncbi_endl(writer)?;
    if let Some(ungapped) = ancillary.ungapped {
        match ancillary.gumbel {
            Some(_) => writeln!(writer, "Lambda      K        H        a         alpha")?,
            None => writeln!(writer, "Lambda      K        H")?,
        }
        write_ncbi_ka_field(writer, ungapped.lambda)?;
        write_ncbi_ka_field(writer, ungapped.k)?;
        write_ncbi_ka_field(writer, ungapped.h)?;
        if let Some(gumbel) = ancillary.gumbel {
            write_ncbi_ka_field(writer, gumbel.a_un)?;
            write_ncbi_ka_field(writer, gumbel.alpha_un)?;
        }
        writeln!(writer)?;
    }
    writeln!(writer)?;
    if let Some(gapped_block) = ancillary.gapped {
        writeln!(writer, "Gapped")?;
        match ancillary.gumbel {
            Some(_) => writeln!(
                writer,
                "Lambda      K        H        a         alpha    sigma"
            )?,
            None => writeln!(writer, "Lambda      K        H")?,
        }
        write_ncbi_ka_field(writer, gapped_block.lambda)?;
        write_ncbi_ka_field(writer, gapped_block.k)?;
        write_ncbi_ka_field(writer, gapped_block.h)?;
        if let Some(gumbel) = ancillary.gumbel {
            write_ncbi_ka_field(writer, gumbel.a)?;
            write_ncbi_ka_field(writer, gumbel.alpha)?;
            write_ncbi_ka_field(writer, gumbel.sigma)?;
        }
        writeln!(writer)?;
    }
    writeln!(writer)?;
    writeln!(
        writer,
        "Effective search space used: {}",
        ancillary.search_space
    )?;
    if trailing {
        writeln!(writer)?;
        writeln!(writer)?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2261-2279
// The word threshold and the window size are 0 for blastn (blast_format.cpp:2281-2288),
// so those lines are not printed. The extension is the extension cost, or for a cost of 0
// in the tasks megablast and blastn (`zero_gap_extension_formula`) the reward less twice the
// penalty, halved; `write_gap_penalties` takes it in halves and writes it as the stream writes
// a double (`2.5`, `1e+06`).
fn write_blastn_final_footer<W: ReportWrite>(
    writer: &mut W,
    report: &BlastnPairwiseReport,
    html: bool,
) -> io::Result<()> {
    match report.database.as_ref() {
        Some(database) => write_final_database_block(writer, database)?,
        None => write_final_database_report(
            writer,
            &report.database_name,
            report.database_num_sequences,
            report.database_total_letters,
        )?,
    }
    writeln!(
        writer,
        "Matrix: blastn matrix {} {}",
        report.reward, report.penalty
    )?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2270-2288
    let extension_halves = if report.zero_gap_extension_formula && report.gap_extend == 0 {
        i64::from(report.reward) - 2 * i64::from(report.penalty)
    } else {
        2 * i64::from(report.gap_extend)
    };
    if report.gapped {
        write_gap_penalties(writer, report.gap_open, extension_halves)?;
    }
    write_epilog_end(writer, 0.0, report.window_size as i64, html)
}

/// The start of the BLASTN report, which NCBI writes before it searches: the program
/// and its reference, then the subjects (the subject set's name and counts, or the
/// `Database:` lines of a database, `write_blast_database_header`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-261
pub fn write_blastn_pairwise_prolog<W: ReportWrite>(
    writer: &mut W,
    version: &str,
    intro: BlastnIntro,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
    database: Option<&PairwiseDatabase>,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    if intro.matrix_only {
        write_prolog(
            writer,
            "blastn",
            version,
            intro.megablast,
            intro.indexed_megablast,
            true,
            html,
        )?;
    } else if intro.megablast {
        write_prolog(
            writer,
            "blastn",
            version,
            true,
            intro.indexed_megablast,
            false,
            html,
        )?;
    } else {
        write_prolog(writer, "blastn", version, false, false, false, html)?;
    }
    if let Some(database) = database {
        return write_blast_database_header(writer, database);
    }
    write_blastp_database_header_spacing(
        writer,
        database_name,
        database_num_sequences,
        database_total_letters,
        1,
    )
}

/// Writes the BLASTN pairwise report (outfmt 0) of the queries `query_range` of `queries`.
///
/// `hits` is the final hit list of those queries in its order (queries in input order, then
/// subjects and HSPs in result order); each hit's index in it identifies it to the probe. The
/// epilog comes with the last query of `queries`: the reports of consecutive ranges written in
/// turn are the report of all of them. The prolog is not part of it: the search writes it before
/// the first query batch, as NCBI does (`write_blastn_pairwise_prolog`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1491-1589
// Kept out of line: this runs only for outfmt 0 or hit records, and inlining it into the
// shared post-processing makes every BLASTN run compile it in Wasm hosts.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub fn write_blastn_pairwise_report<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    writer: &mut W,
    config: &PairwiseConfig,
    queries: &[BlastnPairwiseQuery],
    query_range: std::ops::Range<usize>,
    subject_titles: &[Arc<[u8]>],
    report: &BlastnPairwiseReport,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    // The rows' masks of `hits` under `-html` (`HtmlRowMasks`; `None` without).
    row_masks: Option<&[super::query_anchored::HspMasks]>,
    loads: &crate::report::db_subject::HitLoads,
    // The found queries' records in their subjects' places (`FoundRecords`; the default writes
    // the subjects' own).
    found: FoundRecords<'_>,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(writer);
    let writer = &mut buffered;

    // The epilog with the report's last query (`query_range` is all of `queries`, or one window
    // of a caller that makes the rows a window at a time, `x_pairwise_par::query_windows`).
    let mut hits_by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); query_range.len()];
    for (hsp_index, hit) in hits.iter().enumerate() {
        if let Some(bucket) = (hit.hit.q_idx as usize)
            .checked_sub(query_range.start)
            .and_then(|offset| hits_by_query.get_mut(offset))
        {
            bucket.push((hsp_index, hit));
        }
    }
    // The queries' reports, on `x_pool` with LOSAT_X_PAIRWISEPAR (`x_pairwise_par`).
    super::x_pairwise_par::write(
        writer,
        &BlastnSections {
            config,
            queries,
            report,
            anchored,
            row_masks: HtmlRowMasks::new(row_masks, 0),
            loads,
            found,
        },
        query_range.start,
        &hits_by_query,
        subject_titles,
        probe,
        warnings,
        x_pool,
    )?;

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:317-318
    // An error in a later query batch skips the epilog, and nothing follows the last
    // query's footer. The epilog starts with two blank lines (blast_format.cpp:2249).
    if report.epilog && query_range.end == queries.len() {
        crate::report::ostream::ncbi_endl(writer)?;
        crate::report::ostream::ncbi_endl(writer)?;
        write_blastn_final_footer(writer, report, config.html.is_some())?;
    }
    writer.flush()
}

/// The parts of one query's BLASTN pairwise report (`x_pairwise_par::QuerySections`).
struct BlastnSections<'a> {
    config: &'a PairwiseConfig,
    queries: &'a [BlastnPairwiseQuery],
    report: &'a BlastnPairwiseReport,
    /// The sequences of the query-anchored sections (outfmt 1 to 4; `None` for outfmt 0).
    anchored: Option<&'a dyn super::query_anchored::ReportSequences>,
    /// The rows' masks of the HSPs under `-html` (outfmt 0).
    row_masks: HtmlRowMasks<'a>,
    /// What the reports' loads do at each subject, by subject (`thrown_load`).
    loads: &'a crate::report::db_subject::HitLoads,
    /// The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3).
    found: FoundRecords<'a>,
}

impl super::x_pairwise_par::QuerySections for BlastnSections<'_> {
    fn num_alignments(&self) -> usize {
        self.report.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    fn sort(&self) -> (super::hit_sort::ReportSort, bool) {
        (self.config.sort, self.config.tblastx())
    }

    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(&self.report.parsed_subjects);
        joins(previous, s_idx)
    }

    /// After a sort, the subjects' Seq-align ids match (`db_subject::rank_search_joins`).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) =
            crate::report::db_subject::rank_search_joins(&self.report.parsed_subjects);
        rejoins(previous, s_idx)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&super::x_pairwise_par::QueryGroup<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let (query, report) = (&self.queries[q_idx], self.report);
        write_query_preamble(
            writer,
            None,
            &query.query_name,
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-449
            if report.intro.matrix_only {
                return Ok(());
            }
            if report.unsearched.get(q_idx).copied().unwrap_or(false) {
                write_tblastn_unsearched_query_footer_spacing(writer, false)?;
            } else {
                write_query_footer(
                    writer,
                    &query.footer(report.ancillary.as_deref(), report.gapped),
                    false,
                )?;
            }
            return Ok(());
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3074-3096
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:235-237
        // For gapped alignments (`Dense-seg`), `-sorthits 4` (`SortHitByMasterCoverageDescending`
        // over >= 2 hits) and `-sorthsps 2` (`SortHspByMasterStartAscending` over a hit with >= 2
        // HSPs) read row 0 via `GetSeqRange` or `GetSeqStop` before the description table and
        // throw `Row is empty` on a class N HSP, even with `-num_descriptions 0` or matrix-only.
        if report.gapped {
            let sort = self.config.sort;
            let hits_throw = sort.hits == Some(4)
                && group.subject_order.len() >= 2
                && group.subject_order.iter().any(|s| {
                    group.subject_hits[s]
                        .iter()
                        .any(|h| h.query_left_of_record())
                });
            let hsps_throw = sort.hsps == Some(2)
                && group.subject_order.iter().any(|s| {
                    let hsps = &group.subject_hits[s];
                    hsps.len() >= 2 && hsps.iter().any(|h| h.query_left_of_record())
                });
            if hits_throw || hsps_throw {
                writer.flush()?;
                return Err(
                    crate::algorithm::blastn::left_of_query::dense_seg_empty_row_stop()
                        .into_io_error(),
                );
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:606-611
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // Neither the table nor its read of the rows below under matrix-only scoring or for a
        // query whose first Seq-align is `type global` (`PairwiseConfig::global`).
        if report.intro.matrix_only || self.config.global {
            return writeln!(writer);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1068-1155
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2914,4271
        // `CShowBlastDefline::x_InitDeflineTable` reads row 0 via `GetSeqRange` for every HSP of
        // the first `num_descriptions` subjects before writing the table; a gapped (`Dense-seg`)
        // class N HSP throws `CDense_seg::GetSeqStop(): Row is empty` after `-html`'s `.ncbirc`
        // lookup.
        let described = group.described(report.num_descriptions);
        if report.gapped
            && described
                .iter()
                .any(|s| reads_left_of_record(&group.subject_hits[s]))
        {
            if self.config.html.is_some() {
                place.at(
                    super::query_warnings::ReportPlace::Html(super::html_ids::HtmlPost::Ncbirc),
                    writer,
                )?;
            }
            writer.flush()?;
            return Err(
                crate::algorithm::blastn::left_of_query::dense_seg_empty_row_stop().into_io_error(),
            );
        }
        // The titles of the subjects of the records read (by subject index), a found query's in
        // its subject's place (line RG item X7-3, `FoundRecords`).
        let parsed = self.found.parsed_of(&report.parsed_subjects, q_idx);
        write_blastn_description_table(
            writer,
            (described, &|key| group.description_subject(key)),
            group.subject_order.len() <= report.num_descriptions,
            &group.subject_hits,
            GivenRows::of(self.config, &group.subject_hit_indices),
            &group.subject_titles,
            &parsed,
            &report.subject_sources,
            false,
            false,
            self.config.sort_columns(query.query_length),
            place,
            self.config.html_rows(),
            (self.loads, q_idx),
            None,
        )?;
        writeln!(writer)
    }

    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let config = self.config;
        // The HSP header: the raw score alone under matrix-only scoring (`write_score_line`).
        let raw_only = self.report.intro.matrix_only;
        // A database sequence's heading is its stored title after `>` (a `BL_ORD_ID`
        // id is not shown), as BLASTP's (`write_database_subject_heading`), or the lines
        // of the definition lines of one with parsed Seq-ids.
        let report = self.report;
        // A found query's record in its subject's place (line RG item X7-3, `FoundRecords`).
        let parsed = self
            .found
            .parsed_in_hit(&report.parsed_subjects, group, key);
        let (parsed, sources) = (&parsed[..], &report.subject_sources[..]);
        let (database, gapped) = (report.database.is_some(), report.gapped);
        write_subject_part(
            writer,
            probe,
            group,
            key,
            part,
            false,
            config,
            parsed,
            report.subject_oids.as_deref(),
            |key, s_idx| {
                group_heading(
                    group,
                    (&report.parsed_subjects[..], self.found),
                    sources,
                    database,
                    gapped,
                    |subject| self.thrown(group, subject).is_some(),
                    (key, s_idx),
                )
            },
            (display, |previous, s_idx| self.rejoins(previous, s_idx)),
            place,
            |writer, hit, hsp_index| {
                write_hsp_info(
                    writer,
                    hit,
                    config,
                    raw_only,
                    config.unlettered_of(hsp_index),
                )?;
                write_decorated_alignment(
                    writer,
                    hit,
                    self.row_masks.of(hsp_index),
                    config.unlettered_of(hsp_index),
                    config,
                    &PlainRows,
                )
            },
        )
    }

    // The call's record (`HitLoads::merged`): the call is of one query batch.
    fn thrown(
        &self,
        _group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        thrown_load(self.loads.merged(), &self.report.parsed_subjects, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // Only a report with HSPs that NCBI cannot convert (`unconverted`) throws in the `-html`
    // Dense-segs, so ordinary reports skip allocating Seq-id texts.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        self.config.unconverted.is_some().then(|| {
            subject_alignment_id_texts(
                &self.report.parsed_subjects,
                self.report.subject_oids.as_deref(),
                s_idx,
            )
        })
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(&self.report.parsed_subjects, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects (`blastn_section_hsps`), with
    /// the found queries' records in their subjects' places (`found`), as the model asked before
    /// the reports reads them.
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &super::x_pairwise_par::QueryGroup<'_>,
    ) -> io::Result<()> {
        write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            blastn_section_hsps(
                self.report.num_alignments,
                group,
                (&self.report.parsed_subjects, self.found, Some(self.loads)),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
                |hsp| sequences.hsp_query(q_idx, hsp),
            )
        })
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-449
        if self.report.intro.matrix_only {
            return Ok(());
        }
        let query = &self.queries[q_idx];
        write_query_footer(
            writer,
            &query.footer(self.report.ancillary.as_deref(), self.report.gapped),
            false,
        )
    }
}

/// The query-anchored section (`query_anchored::write_section`) of query `q_idx` in the view of
/// `config` (outfmt 1 to 4; with `-html`, `PairwiseConfig::html`, the rows' mask spans), of the
/// HSPs that `hsps_of` makes with the report's sequences `anchored` (`QuerySections::alignments`
/// of each program).
fn write_anchored_section<W: Write>(
    writer: &mut W,
    config: &PairwiseConfig,
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    q_idx: usize,
    hsps_of: impl FnOnce(&dyn super::query_anchored::ReportSequences) -> super::query_anchored::Hsps,
) -> io::Result<()> {
    let (PairwiseView::QueryAnchored { identity, anchored }, Some(sequences)) =
        (config.view, anchored)
    else {
        return Err(io::Error::other(
            "LOSAT internal error: a query-anchored report without its sequences",
        ));
    };
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    // The query's and each subject's rows take the molecule of the Bioseq that NCBI's scope finds
    // for its Seq-id (`ReportSequences::other_query_rows`, `subject_proteins`,
    // `CAlnMixSeq::m_IsAA`), read once for the section; the searches' query keeps the program's.
    // The merge of a section with a row of the other molecule mixes both kinds
    // (`query_anchored::aln_mix::merge`).
    let mut of_query = super::query_anchored::OfQuery::new(sequences, q_idx);
    let mut hsps = hsps_of(sequences);
    of_query.set_query_bioseq(&hsps);
    hsps.set_found(of_query.molecules());
    // A query whose sequence the display cannot read (`UnreadableQuery`): NCBI merges its HSPs
    // as a nucleotide query's (its Bioseq is not a protein), then each merged frame's display
    // throws and is caught; where the merge throws `CAlnException`, LOSAT reproduces it, and where
    // it hits undefined behavior, crashes, or wraps a segment length, LOSAT refuses in the name of
    // the program run (`UnreadableQuery::program`, `query_anchored::write_unreadable_section`).
    if let Some(unreadable) = &config.unreadable_query {
        hsps.set_query_unreadable(&unreadable.program);
        return super::query_anchored::write_unreadable_section(writer, &hsps);
    }
    super::query_anchored::write_section(
        writer,
        super::query_anchored::View {
            identity,
            anchored,
            html: config.html.is_some(),
        },
        config.line_length,
        &hsps,
        &of_query,
    )
}

// =============================================================================
// TBLASTX pairwise report (outfmt 0)
// =============================================================================

/// Per-query data of the TBLASTX pairwise report.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-100
#[derive(Debug, Clone)]
pub struct TblastxPairwiseQuery {
    /// The query's title bytes (`Query=`; empty without a title).
    pub query_name: Vec<u8>,
    pub query_length: usize,
    /// The query's footer (`write_query_footer`): the search's of the ungapped block of the
    /// query's first valid context (`TblastxPairwiseQuery::of_search`), blast_formatter's of
    /// the archive (`Ancillary::of_archive`).
    pub ancillary: Ancillary,
}

impl TblastxPairwiseQuery {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-100
    /// The search's footer of a query whose first valid context has the ungapped block
    /// `karlin` (`None` for an invalid query): TBLASTX is ungapped and has no Gumbel block, and
    /// a query without a valid context in a searched batch prints neither block and a search
    /// space of 0 (blast_results.cpp:92-94).
    pub fn of_search(karlin: Option<KarlinParams>, effective_search_space: i64) -> Ancillary {
        Ancillary::of_search(
            karlin.map(|block| (block, block)),
            None,
            false,
            if karlin.is_some() {
                effective_search_space
            } else {
                0
            },
        )
    }
}

/// Run-level data of the TBLASTX pairwise report.
#[derive(Debug, Clone)]
pub struct TblastxPairwiseReport {
    pub database_name: Vec<u8>,
    /// NCBI's `Int8` (`BlastpPairwiseReport::database_num_sequences`).
    pub database_num_sequences: i64,
    pub database_total_letters: i64,
    /// The `-matrix` name as typed (`options.GetMatrixName()`), BLOSUM62 when omitted; `None`
    /// where the options of an archive name none (blast_formatter's), whose matrix line sets
    /// badbit (`write_matrix_line`).
    pub matrix_name: Option<String>,
    /// `-threshold` and `-window_size` (the epilog prints them when they are not 0).
    pub word_threshold: f64,
    pub window_size: i32,
    /// Subjects in the description table and with alignments, per query.
    pub num_descriptions: usize,
    pub num_alignments: usize,
    /// The queries of the batches without a valid context, which NCBI does not search
    /// (local_blast.cpp:177-208). Indexed like the queries.
    pub unsearched: Vec<bool>,
    /// Whether NCBI's epilog (`PrintEpilog`) ends the report.
    pub epilog: bool,
    /// The database sequences with parsed Seq-ids by subject index (empty without them), as
    /// BLASTN's (`BlastnPairwiseReport::parsed_subjects`).
    pub parsed_subjects: Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>,
    /// The sources of the others' Bioseqs by subject index, as BLASTN's
    /// (`BlastnPairwiseReport::subject_sources`).
    pub subject_sources: Vec<super::defline::SourceTaxname>,
    /// The OIDs of a database's subjects by subject index, as BLASTN's
    /// (`BlastnPairwiseReport::subject_oids`; `TblastxSections::subject` and
    /// `alignment_id_texts`): blast_formatter's (its runs' OIDs, `run_values`), whose rows can
    /// skip an HSP (`PairwiseEdge::NullbSkipTranslate`, a row past the end of a record now
    /// shorter than the one searched) on a line that names the subject's `BL_ORD_ID:<oid>`;
    /// `None` for a search: the line of an HSP that a found query's rows skip names the Seq-align
    /// id (`subject_skipped_id`).
    pub subject_oids: Option<Arc<[u32]>>,
    /// Whether the search linked its HSPs with sum statistics (`-sum_stats`, true by default):
    /// the description table then has its `N` column (`TblastxSections::head`).
    pub sum_stats: bool,
}

/// The start of the TBLASTX report, which NCBI writes before it searches: the program and
/// its reference, then the subjects.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173-178
pub fn write_tblastx_pairwise_prolog<W: ReportWrite>(
    writer: &mut W,
    version: &str,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
    database: Option<&PairwiseDatabase>,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    write_prolog(writer, "tblastx", version, false, false, false, html)?;
    if let Some(database) = database {
        return write_blast_database_header(writer, database);
    }
    write_blastp_database_header_spacing(
        writer,
        database_name,
        database_num_sequences,
        database_total_letters,
        1,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3593-3606
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:310-332
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4229-4230
// The score line is `write_score_line`'s (`Expect` with a Seq-align's "sum_n" score n above 0
// in parentheses). The counts are those of the displayed rows (`x_FillIdentityInfo`), which the caller puts
// in the record; a TBLASTX search's HSP has no gaps.
/// `global`: the query's first Seq-align is `type global` (`PairwiseConfig::global`); the query's
/// record has `query_length` nucleotides.
fn write_tblastx_hsp_info<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    global: bool,
    query_length: usize,
) -> io::Result<()> {
    let h = &hit.hit;
    write_score_line(writer, hit, (global, false))?;
    let length = h.length;
    let positives = hit.positives.unwrap_or(h.num_positives);
    let gaps = hit.header_gaps(global, 0);
    writeln!(
        writer,
        " Identities = {}/{length} ({}%), Positives = {positives}/{length} ({}%), Gaps = {gaps}/{length} ({}%)",
        h.num_ident,
        ncbi_percent_match(h.num_ident, length),
        ncbi_percent_match(positives, length),
        ncbi_percent_match(gaps, length),
    )?;
    let frame = |frame: i8| {
        if frame > 0 {
            format!("+{frame}")
        } else {
            frame.to_string()
        }
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:321-331
    // A shown frame of 0 (`PairwiseHit::shown_query_frame`, `shown_subject_frame`) leaves its
    // row's frame out.
    match (
        hit.shown_query_frame(query_length).unwrap_or(1),
        hit.shown_subject_frame().unwrap_or(1),
    ) {
        (0, 0) => {}
        (shown, 0) | (0, shown) => writeln!(writer, " Frame = {}", frame(shown))?,
        (query, subject) => writeln!(writer, " Frame = {}/{}", frame(query), frame(subject))?,
    }
    writeln!(writer)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1598-1626
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:230,305,358
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1776-1784
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2131-2150
// Both rows are translated (widths 3, `CreateTranslatedDensegFromNADenseg`): a 60-residue line
// spans 180 nucleotides, each row runs in the direction of its frame, and a minus-frame row is
// not reversed (showalign.cpp:1852-1858 applies only without widths; `write_hsp_rows`). The
// query's record has `query_length` nucleotides. The coordinate width is that of the largest
// 0-based nucleotide coordinate (`coordinate_width`). The query row may carry lowercase masks,
// which NCBI applies only when it prints the row (showalign.cpp:2495-2521), so the middle line
// compares the uppercase residues.
fn write_tblastx_alignment<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    masks: Option<&super::query_anchored::HspMasks>,
    query_length: usize,
    config: &PairwiseConfig,
) -> io::Result<()> {
    let (Some(qseq), Some(sseq)) = (&hit.query_seq, &hit.subject_seq) else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing TBLASTX alignment strings",
        ));
    };
    let q = qseq.as_bytes();
    let s = sseq.as_bytes();
    if q.len() != s.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "TBLASTX alignment string lengths differ",
        ));
    }
    let width = coordinate_width(&hit.hit);
    write_hsp_rows(
        writer,
        |segments| tblastx_row_segments(hit, query_length, segments),
        [3, 3],
        config.line_length,
        [q, s],
        masks,
        width,
        |writer, columns| {
            write_protein_middle(
                writer,
                q,
                s,
                columns,
                config.protein_matrix,
                false,
                hit.query_case,
            )
        },
        &PlainRows,
        hit.hit.s_idx,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:451-478
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2249,2256-2259
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2266-2288
// TBLASTX is ungapped, so the gap penalties are not printed.
fn write_tblastx_epilog<W: crate::report::ostream::ReportWrite>(
    writer: &mut W,
    report: &TblastxPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    // Two insertions of `NcbiEndl`, each a flush.
    crate::report::ostream::ncbi_endl(writer)?;
    crate::report::ostream::ncbi_endl(writer)?;
    match database {
        Some(database) => write_final_database_block(writer, database)?,
        None => write_final_database_report(
            writer,
            &report.database_name,
            report.database_num_sequences,
            report.database_total_letters,
        )?,
    }
    write_matrix_line(writer, report.matrix_name.as_deref())?;
    write_epilog_end(
        writer,
        report.word_threshold,
        report.window_size as i64,
        html,
    )
}

/// A `double` written to a C++ stream with the default flags: `%g` with precision 6
/// (`1e+06` for 1000000, `1.23457e+06` for 1234567).
pub(crate) fn cpp_default_double(value: f64) -> String {
    // glibc's `%g` keeps the sign of a zero (segmasker's `-locut -0` in `algo-options`).
    if value == 0.0 {
        return if value.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    // glibc's `%g` of an infinity or a NaN.
    if value.is_infinite() {
        return if value < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    if value.is_nan() {
        return if value.is_sign_negative() {
            "-nan"
        } else {
            "nan"
        }
        .to_string();
    }
    match g_of_shortest(value) {
        Some(text) => text,
        None => g_exact(value),
    }
}

/// `%g` with precision 6 of a normal `value`, from the shortest decimal `S` that reads back as
/// `value` (`{:e}`), where `S` decides it; `None` where it may not (`g_exact` decides). `S` and
/// `value` lie in an interval of the decimals that read back as `value`, a few units of
/// `value`'s 16th significant digit wide, in which no decimal has fewer digits than `S`. With at
/// most 6 significant digits, `S` is the 6-digit decimal nearest `value`: `%g`'s. With 8 or more,
/// no decimal of 7 digits or fewer lies between `value` and `S` (it would lie in the interval), so
/// rounding either at its 6th digit gives the same digits, and neither is a midpoint of 6-digit
/// decimals (a midpoint has 7 digits). With 7, `S` may be such a midpoint, which `value` itself
/// lies above, on or below.
fn g_of_shortest(value: f64) -> Option<String> {
    if !value.is_normal() {
        return None;
    }
    let mut shortest = Bytes32::default();
    std::fmt::Write::write_fmt(&mut shortest, format_args!("{:e}", value.abs())).ok()?;
    let text = shortest.bytes();
    let e = text.iter().position(|&c| c == b'e')?;
    let mut exponent: i32 = std::str::from_utf8(&text[e + 1..]).ok()?.parse().ok()?;
    // The first 6 significant digits (0 past the last), the 7th, and how many there are.
    let mut kept = [0u8; 6];
    let mut seventh = 0;
    let mut count = 0;
    for &c in text[..e].iter().filter(|&&c| c != b'.') {
        match count {
            0..=5 => kept[count] = c - b'0',
            6 => seventh = c - b'0',
            _ => {}
        }
        count += 1;
    }
    if count == 7 {
        return None;
    }
    // 8 digits or more: up from a 7th digit of 5 or more (one of 5 has nonzero digits after it).
    if count > 7 && seventh >= 5 {
        round_up_at_sixth_digit(&mut kept, &mut exponent);
    }
    let out = g_layout(value < 0.0, &kept, exponent);
    std::str::from_utf8(out.bytes()).ok().map(String::from)
}

/// `%g` with precision 6 (`cpp_default_double`) of the double `halves / 2`, from its exact
/// decimal, without float formatting: the digits of the whole part, then a 5 for an odd `halves`,
/// rounded at the 6th significant digit to the nearest, a tie to an even 6th digit as glibc's
/// `printf` rounds an exact decimal (1234565 is `1.23456e+06`, 999999.5 is `1e+06`), then laid
/// out as `%g` lays out every double (`g_layout`): a whole value below 1000000 is its digits
/// (`999999`), one of 1000000 `1e+06`. Every `halves` up to 2^53 in magnitude is exact as a
/// double, whose `cpp_default_double` is the same text.
fn g_of_halves(halves: i64) -> Bytes32 {
    if halves == 0 {
        // No significant digit: glibc's `%g` of 0 (a positive zero; `halves` has no sign of 0).
        let mut out = Bytes32::default();
        out.push(b'0');
        return out;
    }
    let magnitude = halves.unsigned_abs();
    // The exact decimal's digits, the first the most significant: the whole part's (at most 19),
    // then the half's 5. `exponent` is the power of ten of the first.
    let mut digits = [0u8; 20];
    let mut count = 0;
    let mut whole = magnitude / 2;
    while whole > 0 {
        digits[count] = (whole % 10) as u8;
        whole /= 10;
        count += 1;
    }
    digits[..count].reverse();
    let mut exponent = count as i32 - 1;
    if magnitude % 2 == 1 {
        digits[count] = 5;
        count += 1;
    }
    // The first 6 significant digits (0 past the last). Past them: up from a 7th digit above 5,
    // or of 5 with a nonzero digit after it or an odd 6th digit (a tie goes to the even digit).
    let mut kept = [0u8; 6];
    kept.copy_from_slice(&digits[..6]);
    if count > 6 {
        let seventh = digits[6];
        let after = digits[7..count].iter().any(|&d| d != 0);
        if seventh > 5 || (seventh == 5 && (after || kept[5] % 2 == 1)) {
            round_up_at_sixth_digit(&mut kept, &mut exponent);
        }
    }
    g_layout(halves < 0, &kept, exponent)
}

/// Adds 1 at the 6th of the significant digits `kept`, the first of which is at the power of ten
/// `exponent`: a carry out of the first (999999 up) makes them 100000 at the next power.
fn round_up_at_sixth_digit(kept: &mut [u8; 6], exponent: &mut i32) {
    let mut i = 5;
    loop {
        if kept[i] < 9 {
            kept[i] += 1;
            return;
        }
        kept[i] = 0;
        if i == 0 {
            kept[0] = 1;
            *exponent += 1;
            return;
        }
        i -= 1;
    }
}

/// The text of `%g` with precision 6 of a double other than 0, an infinity or a NaN, from its
/// sign and its 6 significant digits rounded (`kept`, the first not 0), the first at the power
/// of ten `exponent`: the exponent form outside 10^-4 to 10^6, else the digits around a point,
/// without trailing zeros in both forms.
fn g_layout(negative: bool, kept: &[u8; 6], exponent: i32) -> Bytes32 {
    let digits = 6 - kept.iter().rev().take_while(|&&d| d == 0).count();
    let mut out = Bytes32::default();
    let digit = |i: usize| b'0' + kept[i];
    if negative {
        out.push(b'-');
    }
    if !(-4..6).contains(&exponent) {
        out.push(digit(0));
        if digits > 1 {
            out.push(b'.');
            (1..digits).for_each(|i| out.push(digit(i)));
        }
        out.push(b'e');
        out.push(if exponent < 0 { b'-' } else { b'+' });
        // At least two digits (at most 308).
        let magnitude = exponent.unsigned_abs();
        let decimal = |d: u32| b'0' + (d % 10) as u8;
        if magnitude >= 100 {
            out.push(decimal(magnitude / 100));
        }
        out.push(decimal(magnitude / 10));
        out.push(decimal(magnitude));
    } else if exponent >= 0 {
        let whole = exponent as usize + 1;
        (0..whole).for_each(|i| out.push(digit(i)));
        if digits > whole {
            out.push(b'.');
            (whole..digits).for_each(|i| out.push(digit(i)));
        }
    } else {
        out.push(b'0');
        out.push(b'.');
        (1..-exponent).for_each(|_| out.push(b'0'));
        (0..digits).for_each(|i| out.push(digit(i)));
    }
    out
}

/// Up to 32 bytes of text kept on the stack (`g_of_shortest`, `g_of_halves`, `g_layout`): a
/// double in `{:e}` or in `%g`.
#[derive(Default)]
struct Bytes32 {
    bytes: [u8; 32],
    len: usize,
}

impl Bytes32 {
    fn bytes(&self) -> &[u8] {
        &self.bytes[..self.len]
    }

    /// Appends `byte` (`%g` of a double has at most 13 bytes).
    fn push(&mut self, byte: u8) {
        self.bytes[self.len] = byte;
        self.len += 1;
    }
}

impl std::fmt::Write for Bytes32 {
    fn write_str(&mut self, text: &str) -> std::fmt::Result {
        let end = self.len + text.len();
        self.bytes
            .get_mut(self.len..end)
            .ok_or(std::fmt::Error)?
            .copy_from_slice(text.as_bytes());
        self.len = end;
        Ok(())
    }
}

/// `%g` with precision 6 of a finite `value` other than 0, by the exact conversions of `{:.5e}`
/// and `{:.N}`.
fn g_exact(value: f64) -> String {
    fn trim(text: &str) -> &str {
        if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.')
        } else {
            text
        }
    }
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    if !(-4..6).contains(&exponent) {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(mantissa), exponent.abs())
    } else {
        trim(&format!("{value:.*}", (5 - exponent) as usize)).to_string()
    }
}

/// Writes the TBLASTX pairwise report (outfmt 0) of the queries `query_range` of `queries`.
///
/// `hits` is the final hit list of those queries in its order (queries in input order, then
/// subjects and HSPs in result order); each hit's index in it identifies it to the probe. The
/// epilog comes with the last query of `queries`: the reports of consecutive ranges written in
/// turn are the report of all of them. The prolog is not part of it: the search writes it before
/// the first query batch, as NCBI does (`write_tblastx_pairwise_prolog`). The probe numbers the
/// HSPs over the whole report, so a caller with a probe passes every query (`0..queries.len()`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1491-1589
// Kept out of line: this runs only for outfmt 0.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub fn write_tblastx_pairwise_report<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    writer: &mut W,
    config: &PairwiseConfig,
    queries: &[TblastxPairwiseQuery],
    query_range: std::ops::Range<usize>,
    subject_titles: &[Arc<[u8]>],
    // The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3;
    // the default writes the subjects' own).
    found: FoundRecords<'_>,
    report: &TblastxPairwiseReport,
    database: Option<&PairwiseDatabase>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    // The sequences of the query-anchored sections (outfmt 1 to 4, `config.view`; `None` for
    // outfmt 0).
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    // The rows' masks of `hits` under `-html` (`HtmlRowMasks`; `None` without).
    row_masks: Option<&[super::query_anchored::HspMasks]>,
    loads: &crate::report::db_subject::HitLoads,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(writer);
    let writer = &mut buffered;

    // The epilog with the report's last query (`query_range` is all of `queries`, or one window
    // of a caller that makes the rows a window at a time).
    let mut hits_by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); query_range.len()];
    for (hsp_index, hit) in hits.iter().enumerate() {
        if let Some(bucket) = (hit.hit.q_idx as usize)
            .checked_sub(query_range.start)
            .and_then(|offset| hits_by_query.get_mut(offset))
        {
            bucket.push((hsp_index, hit));
        }
    }
    // The queries' reports, on `x_pool` with LOSAT_X_PAIRWISEPAR (`x_pairwise_par`).
    super::x_pairwise_par::write(
        writer,
        &TblastxSections {
            config,
            queries,
            report,
            database,
            found,
            anchored,
            row_masks: HtmlRowMasks::new(row_masks, 0),
            loads,
        },
        query_range.start,
        &hits_by_query,
        subject_titles,
        probe,
        warnings,
        x_pool,
    )?;

    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:209
    // An error in a later query batch skips the epilog, and nothing follows the last
    // query's footer.
    if report.epilog && query_range.end == queries.len() {
        write_tblastx_epilog(writer, report, database, config.html.is_some())?;
    }
    writer.flush()
}

/// The parts of one query's TBLASTX pairwise report (`x_pairwise_par::QuerySections`).
struct TblastxSections<'a> {
    config: &'a PairwiseConfig,
    queries: &'a [TblastxPairwiseQuery],
    report: &'a TblastxPairwiseReport,
    database: Option<&'a PairwiseDatabase>,
    /// The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3).
    found: FoundRecords<'a>,
    /// The sequences of the query-anchored sections (outfmt 1 to 4; `None` for outfmt 0).
    anchored: Option<&'a dyn super::query_anchored::ReportSequences>,
    /// The rows' masks of the HSPs under `-html` (outfmt 0).
    row_masks: HtmlRowMasks<'a>,
    /// What the reports' loads do at each subject: by subject (`thrown_load`), and by the
    /// query's report for its description lines (`HitLoads::describes_thrown_in`).
    loads: &'a crate::report::db_subject::HitLoads,
}

impl super::x_pairwise_par::QuerySections for TblastxSections<'_> {
    fn num_alignments(&self) -> usize {
        self.report.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    fn sort(&self) -> (super::hit_sort::ReportSort, bool) {
        (self.config.sort, self.config.tblastx())
    }

    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(&self.report.parsed_subjects);
        joins(previous, s_idx)
    }

    /// After a sort, the subjects' Seq-align ids match (`db_subject::rank_search_joins`).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) =
            crate::report::db_subject::rank_search_joins(&self.report.parsed_subjects);
        rejoins(previous, s_idx)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&super::x_pairwise_par::QueryGroup<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let (query, report) = (&self.queries[q_idx], self.report);
        write_query_preamble(
            writer,
            None,
            &query.query_name,
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            if report.unsearched.get(q_idx).copied().unwrap_or(false) {
                write_tblastn_unsearched_query_footer_spacing(writer, false)?;
            } else {
                write_query_footer(writer, &query.ancillary, false)?;
            }
            return Ok(());
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // No description table for a query whose first Seq-align is `type global`
        // (`PairwiseConfig::global`); the line feed before the alignments stays.
        if self.config.global {
            return writeln!(writer);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:606-613
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:165-167
        // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:157 (the formatter's
        // `use_sum_statistics`) and c++/src/algo/blast/format/blast_format.cpp:503-504
        // The `N` column follows `-sum_stats` (`report.sum_stats`).
        // The titles of the subjects of the records read (by subject index), as BLASTN's, a
        // found query's in its subject's place (line RG item X7-3, `FoundRecords`).
        let parsed = self.found.parsed_of(&report.parsed_subjects, q_idx);
        write_blastn_description_table(
            writer,
            (group.described(report.num_descriptions), &|key| {
                group.description_subject(key)
            }),
            group.subject_order.len() <= report.num_descriptions,
            &group.subject_hits,
            GivenRows::of(self.config, &group.subject_hit_indices),
            &group.subject_titles,
            &parsed,
            &report.subject_sources,
            report.sum_stats,
            false,
            self.config.sort_columns(query.query_length),
            place,
            self.config.html_rows(),
            (self.loads, q_idx),
            None,
        )?;
        writeln!(writer)
    }

    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let config = self.config;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3971-3980
        // The query's record length (`Length=`), also with `-query_loc`: the hits of the query's
        // group are its hits (`x_pairwise_par::write` groups them by `Hit::q_idx`).
        let write_hsp = |writer: &mut W, hit: &PairwiseHit, hsp_index: HspIndex| {
            let query_length = self.queries[hit.hit.q_idx as usize].query_length;
            write_tblastx_hsp_info(writer, hit, config.global, query_length)?;
            let masks = self.row_masks.of(hsp_index);
            write_tblastx_alignment(writer, hit, masks, query_length, config)?;
            writeln!(writer)
        };
        // A database sequence's heading is its stored title after `>` (as BLASTP's,
        // BLASTN's and TBLASTN's `-db` reports), or the lines of the definition lines of one
        // with parsed Seq-ids; a found query's record in its subject's place (line RG item X7-3,
        // `FoundRecords`).
        let parsed = self
            .found
            .parsed_in_hit(&self.report.parsed_subjects, group, key);
        let (parsed, sources) = (&parsed[..], &self.report.subject_sources[..]);
        let database = self.database.is_some();
        write_subject_part(
            writer,
            probe,
            group,
            key,
            part,
            false,
            config,
            parsed,
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1977-1980
            self.report.subject_oids.as_deref(),
            |key, s_idx| {
                group_heading(
                    group,
                    (&self.report.parsed_subjects[..], self.found),
                    sources,
                    database,
                    false,
                    |subject| self.thrown(group, subject).is_some(),
                    (key, s_idx),
                )
            },
            (display, |previous, s_idx| self.rejoins(previous, s_idx)),
            place,
            write_hsp,
        )
    }

    // The call's record (`HitLoads::merged`): the call is of one query batch.
    fn thrown(
        &self,
        _group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        thrown_load(self.loads.merged(), &self.report.parsed_subjects, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // Only a report with HSPs that NCBI cannot convert (`unconverted`) throws in the `-html`
    // Dense-segs, so ordinary reports skip allocating Seq-id texts.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        self.config.unconverted.is_some().then(|| {
            subject_alignment_id_texts(
                &self.report.parsed_subjects,
                self.report.subject_oids.as_deref(),
                s_idx,
            )
        })
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(&self.report.parsed_subjects, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects: Dense-segs of two translated
    /// nucleotide rows in their frames of their records (`seqalign::translated_row_segments`),
    /// grouped by the query's frame and added with `fForceTranslation`
    /// (`eTranslateNucToNucAlignment`, `Hsps::of_translated_nucleotides`).
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &super::x_pairwise_par::QueryGroup<'_>,
    ) -> io::Result<()> {
        // The query record's length (`Length=`), also with `-query_loc`.
        let query_length = self.queries[q_idx].query_length;
        write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            tblastx_section_hsps(
                self.report.num_alignments,
                group,
                (&self.report.parsed_subjects, self.found, Some(self.loads)),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
                query_length,
                &self.config.strandless_query_rows,
            )
        })
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        write_query_footer(writer, &self.queries[q_idx].ancillary, false)
    }
}

// =============================================================================
// Main pairwise output function
// =============================================================================

#[cfg(test)]
#[path = "pairwise_tests.rs"]
mod tests;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-445,1490-1589:
// This uses the local-subject database header and TBLASTN translated alignment.
/// The outfmt 0 prolog of tblastn (the version, the references and the database), which
/// NCBI writes before it reads the first query batch (as `write_tblastx_pairwise_prolog`).
/// `program` is the program line's name: `TBLASTN`, or `PSITBLASTN` with `-in_pssm`
/// (`Blast_ProgramNameFromType`, blast_format.cpp:94).
pub fn write_tblastn_pairwise_prolog<W: ReportWrite>(
    writer: &mut W,
    program: &str,
    version: &str,
    database_name: &[u8],
    database_num_sequences: i64,
    database_total_letters: i64,
    database: Option<&PairwiseDatabase>,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    write_prolog(writer, program, version, false, false, false, html)?;
    if let Some(database) = database {
        return write_blast_database_header(writer, database);
    }
    write_blastp_database_header_spacing(
        writer,
        database_name,
        database_num_sequences,
        database_total_letters,
        1,
    )
}

/// `query_titles` and `subject_titles` are the title bytes of the records by query and
/// subject index (`Query=`, the description table and the alignment headings; `subject_sources`
/// the sources from which NCBI makes an empty stored title, `stored_source`); the
/// `query_name` of `queries` is not read. The prolog is not part of it: the search writes it
/// before the first query batch, as NCBI does (`write_tblastn_pairwise_prolog`,
/// `tblastn_app::search`).
pub fn write_tblastn_pairwise_report<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    writer: &mut W,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    query_validity: &[bool],
    query_batch_skipped: &[bool],
    subject_titles: &[Arc<[u8]>],
    parsed_subjects: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    // The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3),
    // and the holders' records that the reports of some query batches only write for subjects
    // (line DBID hlb step 2e); the default writes the subjects' own.
    found: FoundRecords<'_>,
    subject_sources: &[super::defline::SourceTaxname],
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    epilog: bool,
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    // The rows' masks of `hits` under `-html` (`HtmlRowMasks`; `None` without).
    row_masks: Option<&[super::query_anchored::HspMasks]>,
    loads: &crate::report::db_subject::HitLoads,
    subject_oids: Option<&[u32]>,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-224:
    // an all-invalid Run() batch carries -1 Karlin sentinel blocks only for
    // its own queries, even if another batch of the input has valid contexts.
    if query_batch_skipped.len() != queries.len()
        || query_validity.len() != queries.len()
        || query_titles.len() != queries.len()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "TBLASTN batch validity count mismatch",
        ));
    }
    let mut writer = crate::report::ostream::ReportChunks::new(writer);

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // Each hit keeps its index in `hits` (the final result order), which identifies it
    // to the probe.
    let mut hits_by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); queries.len()];
    let mut has_nullb_denseg_edge = false;
    for (hsp_index, hit) in hits.iter().enumerate() {
        if matches!(
            hit.edge,
            PairwiseEdge::NullbStdSegLengths | PairwiseEdge::NullbEmptySubjectRow { .. }
        ) {
            has_nullb_denseg_edge = true;
        }
        if let Some(bucket) = hits_by_query.get_mut(hit.hit.q_idx as usize) {
            bucket.push((hsp_index, hit));
        }
    }
    // The queries' reports, by the shared writer of the pairwise reports (`x_pairwise_par`; its
    // serial writer: TBLASTN gives it no pool).
    super::x_pairwise_par::write(
        &mut writer,
        &TblastnSections {
            config,
            queries,
            query_titles,
            query_validity,
            query_batch_skipped,
            parsed_subjects,
            found,
            subject_sources,
            report,
            database,
            anchored,
            row_masks: HtmlRowMasks::new(row_masks, 0),
            loads,
            subject_oids,
            has_nullb_denseg_edge,
        },
        0,
        &hits_by_query,
        subject_titles,
        probe,
        warnings,
        None,
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:342
    // A search that stops at a query batch (`Empty CBlastQueryVector` with `-query_loc`)
    // writes no epilog.
    if !epilog {
        return writer.flush();
    }
    write_blastp_epilog(&mut writer, report, database, config.html.is_some())?;
    writer.flush()
}

/// The parts of one query's TBLASTN pairwise report (`x_pairwise_par::QuerySections`).
struct TblastnSections<'a> {
    config: &'a PairwiseConfig,
    queries: &'a [BlastpPairwiseQuery],
    /// The title bytes of the records by query index (`Query=`).
    query_titles: &'a [Arc<[u8]>],
    query_validity: &'a [bool],
    query_batch_skipped: &'a [bool],
    parsed_subjects: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The records in their subjects' places (`FoundRecords`): the found queries' (line RG item
    /// X7-3), and the holders' that the reports of some query batches only write (line DBID hlb
    /// step 2e: NCBI's formatter empties its scope after each batch). The description lines and
    /// the headings read them (`parsed_of`, `record_in`); the rows, their counts and `Length=`
    /// read the letters and length of the same Bioseq (`PairwiseHit`).
    found: FoundRecords<'a>,
    /// What NCBI makes an empty stored title of, by subject (`stored_source`).
    subject_sources: &'a [super::defline::SourceTaxname],
    report: &'a BlastpPairwiseReport,
    database: Option<&'a PairwiseDatabase>,
    /// The sequences of the query-anchored sections (outfmt 1 to 4; `None` for outfmt 0).
    anchored: Option<&'a dyn super::query_anchored::ReportSequences>,
    /// The rows' masks of the HSPs under `-html` (outfmt 0).
    row_masks: HtmlRowMasks<'a>,
    /// What the reports' loads do at each subject, by subject (`thrown_load`).
    loads: &'a crate::report::db_subject::HitLoads,
    /// Database OIDs by subject rank (`None` for `-subject`).
    subject_oids: Option<&'a [u32]>,
    /// Whether any HSP in this report has a NULLB Dense-seg / CAlnVec throw edge
    /// (`NullbStdSegLengths` or `NullbEmptySubjectRow`).
    has_nullb_denseg_edge: bool,
}

impl super::x_pairwise_par::QuerySections for TblastnSections<'_> {
    fn num_alignments(&self) -> usize {
        self.report.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
    // `-sorthits` and `-sorthsps` before the table and the alignments (`QueryGroup::sort`).
    fn sort(&self) -> (super::hit_sort::ReportSort, bool) {
        (self.config.sort, self.config.tblastx())
    }

    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    // The subjects' hits; a copy of one record, or a `-subject` record whose Seq-align id
    // matches, that follows another is shown in its hit (`QueryGroup::new`,
    // `db_subject::joins_in_hit`).
    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        joins(previous, s_idx)
    }

    /// After a sort, the subjects' Seq-align ids match (`db_subject::rank_search_joins`).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        rejoins(previous, s_idx)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&super::x_pairwise_par::QueryGroup<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let query = &self.queries[q_idx];
        write_query_preamble(
            writer,
            None,
            &self.query_titles[q_idx],
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-97 leaves both Karlin blocks null
            // when there is no valid context. blast_format.cpp:445-477
            // writes only the blank lines and zero search space in that case.
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180,204-208:
            // The all-invalid batch uses -1 sentinel blocks. An invalid query
            // within a searched batch has null blocks (blast_results.cpp:82-103).
            if self.query_batch_skipped[q_idx] {
                write_tblastn_unsearched_query_footer_spacing(writer, false)?;
            } else if !self.query_validity[q_idx] {
                // `x_PrintOneQueryFooter`'s first `NcbiEndl` flushes the stream.
                crate::report::ostream::ncbi_endl(writer)?;
                writeln!(writer)?;
                writeln!(writer)?;
                writeln!(writer, "Effective search space used: 0")?;
            } else {
                write_translated_query_footer(
                    writer,
                    query,
                    self.report,
                    self.report.gapped_karlin,
                    self.report.gapped,
                )?;
            }
            return Ok(());
        };
        // NCBI's sorts read the HSPs' ranges before the table (`sort_stop`): a query row that
        // starts with a gap (a Smith-Waterman alignment of `-use_sw_tback`, `-db`: `-subject`'s
        // records come mapped) throws there.
        let (grouped, order) = (&group.subject_hits, &group.subject_order);
        let remaps = self.database.is_none();
        if let Some(stop) = sort_stop(self.config.sort, remaps, order, grouped) {
            writer.flush()?;
            return Err(io::Error::other(stop));
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // No description table for a query whose first Seq-align is `type global`
        // (`PairwiseConfig::global`); the line feed before the alignments stays.
        if self.config.global {
            return writeln!(writer);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1011
        // The table of every program follows `x_InitDeflineTable`
        // (`write_blastn_description_table`): the subject's highest bit score and that HSP's
        // E-value, and the title of the subject (`CDeflineGenerator`), for the first
        // `m_NumDescriptions` subjects. The titles are those of the records read (by
        // subject index), as BLASTN's and TBLASTX's, a found query's in its subject's place (line
        // RG item X7-3, `FoundRecords`). It reads the ranges of every HSP of each described
        // subject first, as BLASTX's (`described_row_range`).
        let descriptions = group.described(self.report.num_descriptions);
        let given = GivenRows::of(self.config, &group.subject_hit_indices);
        let rows_throw = described_row_range(remaps, given, descriptions, grouped)
            .map(EmptyRowsStop::RowRange)
            .or_else(|| {
                descriptions
                    .iter()
                    .any(|oid| std_seg_lengths_throw(&grouped[oid]))
                    .then_some(EmptyRowsStop::StdSegLengths)
            });
        write_blastn_description_table(
            writer,
            (descriptions, &|key| group.description_subject(key)),
            order.len() <= self.report.num_descriptions,
            grouped,
            given,
            &group.subject_titles,
            &self.found.parsed_of(self.parsed_subjects, q_idx),
            self.subject_sources,
            self.report.show_linked_set_size,
            false,
            self.config.sort_columns(query.query_length),
            place,
            self.config.html_rows(),
            (self.loads, q_idx),
            rows_throw,
        )?;
        writeln!(writer)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
    // (PruneSeqalign keeps the alignments of the first `m_NumAlignments` subjects).
    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let config = self.config;
        // A PSSM query whose letters the display cannot read (`UnreadableQuery`): NCBI's line in
        // place of each alignment.
        if let Some(query) = &config.unreadable_query {
            return query.write_part(
                writer,
                probe,
                false,
                (config.align_ids(), self.parsed_subjects),
                (&group.subject_hits[&key], &group.subject_hit_indices[&key]),
                part,
                place,
            );
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3650-3668:
        // display leaves an extra blank line after each translated HSP.
        let write_hsp = |writer: &mut W, hit: &PairwiseHit, hsp_index: HspIndex| {
            write_tblastn_hsp_info(writer, hit, (false, config.global))?;
            write_tblastn_alignment(writer, hit, self.row_masks.of(hsp_index), config)?;
            writeln!(writer)
        };
        // A database sequence's heading is its stored title after `>` (as BLASTP's
        // and BLASTN's `-db` reports), or the lines of the definition lines of one with
        // parsed Seq-ids; in its subject's place a found query's record (line RG item X7-3) or a
        // holder's of the query's batch alone (line DBID hlb step 2e; `FoundRecords`).
        let parsed = self.found.parsed_in_hit(self.parsed_subjects, group, key);
        let (parsed, sources) = (&parsed[..], self.subject_sources);
        let database = self.database.is_some();
        let hits = &group.subject_hits[&key];
        let stop = part
            .clone()
            .find(|&hsp| hits[hsp].edge == PairwiseEdge::NullbStdSegLengths);
        let written = part.start..stop.unwrap_or(part.end);
        let heading = |key, s_idx| {
            group_heading(
                group,
                (self.parsed_subjects, self.found),
                sources,
                database,
                self.report.gapped,
                |subject| self.thrown(group, subject).is_some(),
                (key, s_idx),
            )
        };
        if !written.is_empty() {
            write_subject_part(
                writer,
                probe,
                group,
                key,
                written,
                false,
                config,
                parsed,
                self.subject_oids,
                heading,
                (display, |previous, s_idx| self.rejoins(previous, s_idx)),
                place,
                write_hsp,
            )?;
        }
        if stop.is_some() {
            writer.flush()?;
            return Err(io::Error::other(EmptyRowsStop::StdSegLengths));
        }
        Ok(())
    }

    // The call's record (`HitLoads::merged`): TBLASTN refuses a found subject whose lookup throws
    // before its reports (`FoundWriters::reads_found_loads`), so no report reads such a throw
    // (open case and owner: `common::database::BatchPrefetch::prefetch_fails_among`).
    fn thrown(
        &self,
        _group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        thrown_load(self.loads.merged(), self.parsed_subjects, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(self.parsed_subjects, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1934,2006-2009,4577-4640
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-671
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
    // In `-html` outfmt 0 (`!merges_alignments`), `x_PreProcessSeqAlign` calls
    // `x_CalcUrlLinksParams` before the first alignment: `CreateDensegFromStdseg` throws
    // `StdSegLengths`, and `GetSeqStart` on row 1 for a `-db` negative-frame empty subject row
    // throws `CAlnException::eInvalidDenseg` (`x_GetSeqLeftSeg` when `rem == 2`,
    // `x_GetSeqRightSeg` when `rem in {0, 1}`). In outfmt 1-4 (`merges_alignments`), `CAlnMix`
    // calls `CreateDensegFromStdseg` (throwing `StdSegLengths`) without calling `GetSeqStart` on
    // row 1.
    fn subject_densegs<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
    ) -> io::Result<()> {
        if !self.has_nullb_denseg_edge {
            return Ok(());
        }
        let merges = self.merges_alignments();
        for hit in &group.subject_hits[&key] {
            match hit.edge {
                PairwiseEdge::NullbStdSegLengths => {
                    writer.flush()?;
                    return Err(io::Error::other(EmptyRowsStop::StdSegLengths));
                }
                PairwiseEdge::NullbEmptySubjectRow { left } if !merges => {
                    writer.flush()?;
                    return Err(
                        super::serial::seqalign::aln_vec_row_gaps_only(1, left).into_io_error()
                    );
                }
                _ => {}
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // Only reports carrying a NULLB Dense-seg / CAlnVec throw edge (`has_nullb_denseg_edge`) can
    // throw in `subject_densegs`, so ordinary reports skip allocating Seq-id texts.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        (self.has_nullb_denseg_edge || self.config.unconverted.is_some())
            .then(|| subject_alignment_id_texts(self.parsed_subjects, self.subject_oids, s_idx))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects (`tblastn_section_hsps`).
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &super::x_pairwise_par::QueryGroup<'_>,
    ) -> io::Result<()> {
        write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            tblastn_section_hsps(
                self.report.num_alignments,
                group,
                (self.parsed_subjects, self.found, Some(self.loads)),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
            )
        })
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        // An ungapped search's footer has the ungapped Karlin block only (`x_PrintOneQueryFooter`,
        // cited at `write_translated_query_footer`).
        write_translated_query_footer(
            writer,
            &self.queries[q_idx],
            self.report,
            self.report.gapped_karlin,
            self.report.gapped,
        )
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3578-3604,2122-2149:
// Format the identities, positives, and gaps summary line.
// TBLASTN reports one translated subject frame, without a query frame.
///
/// `nucleotide`: the program's display is a nucleotide alignment's (`PairwiseConfig::
/// nucleotide_display`, a BLASTX Seq-align that `blast_formatter` shows under BLASTN's program):
/// the line has no Positives and the strands (`Strand=`) come before the frame.
/// `global`: the query's first Seq-align is `type global` (`PairwiseConfig::global`).
fn write_tblastn_hsp_info<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    (nucleotide, global): (bool, bool),
) -> io::Result<()> {
    let h = &hit.hit;
    write_score_line(writer, hit, (global, false))?;
    let length = h.length;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161:
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
    let percent = |n: usize| ncbi_percent_match(n, length);
    let positives = hit.positives.unwrap_or(h.num_positives);
    let gaps = hit.header_gaps(global, 0);
    if nucleotide {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:300-320
        writeln!(
            writer,
            " Identities = {}/{} ({:.0}%), Gaps = {}/{} ({:.0}%)",
            h.num_ident,
            length,
            percent(h.num_ident),
            gaps,
            length,
            percent(gaps)
        )?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4011-4018
        let strand = |frame: Option<i8>| {
            if frame.is_some_and(|f| f < 0) {
                "Minus"
            } else {
                "Plus"
            }
        };
        writeln!(
            writer,
            " Strand={}/{}",
            strand(hit.query_frame),
            strand(hit.subject_frame)
        )?;
    } else {
        writeln!(
            writer,
            " Identities = {}/{} ({:.0}%), Positives = {}/{} ({:.0}%), Gaps = {}/{} ({:.0}%)",
            h.num_ident,
            length,
            percent(h.num_ident),
            positives,
            length,
            percent(positives),
            gaps,
            length,
            percent(gaps)
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:321-332
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:321-331
    // The frames come from the alignment's rows: an HSP with empty rows (BLASTX's ungapped HSPs
    // of length 0 with `-db`, `PairwiseHit::rows_empty`) has none, and no `Frame` line; nor has
    // a shown frame of 0 (`PairwiseHit::shown_query_frame` in the query's record of
    // `query_length` nucleotides, `shown_subject_frame`).
    if let Some(frame) = hit
        .shown_query_frame(h.query_length)
        .or_else(|| hit.shown_subject_frame())
        .filter(|&frame| frame != 0 && !hit.rows_empty())
    {
        if frame > 0 {
            writeln!(writer, " Frame = +{frame}")?;
        } else {
            writeln!(writer, " Frame = {frame}")?;
        }
    }
    writeln!(writer)?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1600-1625,2122-2149:
// The query's row of letters and the subject's translated row (width 3, three nucleotides per
// residue, in the direction of its frame; `write_hsp_rows`).
fn write_tblastn_alignment<W: Write>(
    writer: &mut W,
    hit: &PairwiseHit,
    masks: Option<&super::query_anchored::HspMasks>,
    config: &PairwiseConfig,
) -> io::Result<()> {
    let (Some(qseq), Some(sseq)) = (&hit.query_seq, &hit.subject_seq) else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing TBLASTN alignment strings",
        ));
    };
    let q = qseq.as_bytes();
    let s = sseq.as_bytes();
    if q.len() != s.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "TBLASTN alignment string lengths differ",
        ));
    }
    let width = coordinate_width(&hit.hit);
    let rows = ascii_row_strings([q, s], hit.hit.gap_info.as_deref().unwrap_or_default());
    write_hsp_rows(
        writer,
        |segments| tblastn_row_segments(hit, segments),
        [1, 3],
        config.line_length,
        [&rows[0], &rows[1]],
        masks,
        width,
        |writer, columns| {
            write_protein_middle(
                writer,
                q,
                s,
                columns,
                config.protein_matrix,
                false,
                hit.query_case,
            )
        },
        &PlainRows,
        hit.hit.s_idx,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:275-282
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1548-1565
pub struct BlastxPairwiseOptions {
    pub word_threshold: f64,
    pub gapped: bool,
    pub sum_stats: bool,
    pub num_descriptions: usize,
    pub num_alignments: usize,
    /// Whether `-subject`'s Seq-loc mapper rewrote the HSPs' Std-segs (`mapper_rewrites`): a
    /// BLASTX `-subject` search's, which NCBI maps in its search engine before any writer
    /// (`s_RemapToSubjectLoc`); not a `-db` search's, nor blast_formatter's, whose archives NCBI's
    /// blast_formatter reads as written (it has no such mapper).
    pub subject_mapper: bool,
}
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1490-1519
/// The subjects of a BLASTX `-db` report (`write_blastx_pairwise_report`): the database, and by
/// subject index the stored titles, the parsed subjects, the sources of the empty titles
/// (`stored_source`) and the OIDs. The OIDs name a sequence without parsed Seq-ids in NCBI's line
/// in place of one of its alignments (`BL_ORD_ID:<oid>`, `subject_skipped_id`, the fallback of
/// `write_skipped_alignment`) and in the `-html` Dense-segs' Seq-id texts (`alignment_id_texts`):
/// blast_formatter's skipped HSPs (`PairwiseHit::skips_pairwise_hsp`) and unconverted reports
/// have them (its runs' OIDs, `run_values`); a BLASTX search, whose HSPs skip none and convert and
/// whose `-html` registry lines take `HtmlReport`'s OIDs, gives `None`.
pub type BlastxDatabaseSubjects<'a> = (
    &'a PairwiseDatabase,
    &'a [Arc<[u8]>],
    &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    &'a [super::defline::SourceTaxname],
    Option<&'a [u32]>,
);

/// Writes the queries' part of the BLASTX pairwise report (outfmt 0, and the query-anchored 1 to 4
/// of `config.view`) of `queries`, whose hits are `hits` in the order of the reports (`q_idx` is
/// the index in `queries`), by the shared writer of the pairwise reports (`x_pairwise_par::write`;
/// on `pool` without a `probe`): each query's warnings and the texts of its subjects' reads
/// (`warnings`, `QueryWarnings::before_query` and `subject_read`), its head, its alignments and its
/// footer (`BlastxSections`). The prolog and the epilog are the run's (`write_blastx_prolog`,
/// `write_blastx_epilog`). `probe` marks each subject's heading and each HSP, `hits[i]` being HSP
/// `first_hsp + i`, without changing the written bytes. `database` holds a `-db` report's subjects;
/// a `-subject` report's are `records_parsed` and `record_titles` (by subject index).
#[allow(clippy::too_many_arguments)]
pub fn write_blastx_pairwise_report<W: crate::report::ostream::ReportWrite>(
    hits: &[PairwiseHit],
    writer: &mut W,
    mut warnings: Option<&mut super::query_warnings::QueryWarnings<'_>>,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    subject_labels: &[DescriptionLabel],
    report: &BlastpPairwiseReport,
    options: &BlastxPairwiseOptions,
    database: Option<BlastxDatabaseSubjects<'_>>,
    records_parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    record_titles: &[&[u8]],
    // The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3;
    // the default writes the subjects' own).
    found: FoundRecords<'_>,
    // Each query's gapped K where it is not the report's (`BatchResults::gapped_k`).
    query_gapped_k: Option<&[f64]>,
    probe: Option<&mut FormatProbe<'_>>,
    first_hsp: HspIndex,
    // The sequences of the query-anchored sections (outfmt 1 to 4, `config.view`; `None` for
    // outfmt 0).
    anchored: Option<&dyn super::query_anchored::ReportSequences>,
    pool: Option<&crate::utils::threading::SearchPool<'_>>,
    // The rows' masks of `hits` under `-html` (`HtmlRowMasks`; `None` without).
    row_masks: Option<&[super::query_anchored::HspMasks]>,
    loads: &crate::report::db_subject::HitLoads,
) -> io::Result<()> {
    // The report's insertions reach the stream in `ReportChunks`' insertions, as in the other
    // pairwise writers: each region change of a pairwise report is at a flush of NCBI's, which
    // inserts what the chunk holds first.
    let mut buffered = crate::report::ostream::ReportChunks::new(writer);
    let writer = &mut buffered;
    let sections = BlastxSections {
        config,
        options,
        queries,
        subject_labels,
        report,
        query_gapped_k,
        database,
        records_parsed,
        record_titles,
        found,
        anchored,
        row_masks: HtmlRowMasks::new(row_masks, first_hsp),
        loads,
    };
    // `hits[i]` is HSP `first_hsp + i` of the run's hit list (LOSAT Web's `run_local` writes a run
    // batch by batch).
    let mut by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); queries.len()];
    for (index, hit) in hits.iter().enumerate() {
        by_query[hit.hit.q_idx as usize].push((first_hsp + index, hit));
    }
    // A query-anchored section (outfmt 1 to 4) whose merge NCBI BLAST+ frees a segment in is
    // refused before the call's first byte, unless its own report or a query's before it ends
    // with NCBI's exception first (`blastx_anchored_stop`); only HSPs of length 0 get there.
    if config.view != PairwiseView::Pairwise && hits.iter().any(PairwiseHit::rows_empty) {
        for query_hits in &by_query {
            let Some(group) =
                super::x_pairwise_par::QueryGroup::for_sections(query_hits, &[], &sections)
            else {
                continue;
            };
            match blastx_anchored_stop(config, options, &group)? {
                Some(EmptyRowsStop::MergeFreesSegment) => {
                    return Err(io::Error::other(EmptyRowsStop::MergeFreesSegment))
                }
                Some(_) => break,
                None => {}
            }
        }
    }
    // The queries' reports, by the shared writer of the pairwise reports (`x_pairwise_par`). The
    // titles are the sections' own (`BlastxSections`), so the groups copy none. A report that
    // stops (NCBI's exception at an HSP of length 0, `EmptyRowsStop`; a failed write) ends the
    // run there: the reads after it make no text (`x_pairwise_par::write`).
    super::x_pairwise_par::write(
        writer,
        &sections,
        0,
        &by_query,
        &[],
        probe,
        warnings.as_deref_mut(),
        pool,
    )?;
    // The texts of the reads that the reports did not place come after them
    // (`QueryWarnings::after_last_query`).
    if let Some(warnings) = warnings {
        warnings.after_last_query(queries.len(), writer)?;
    }
    writer.flush()
}

/// The parts of one query's BLASTX pairwise report (`x_pairwise_par::QuerySections`), RPSTBLASTN's
/// too (`write_blastx_pairwise_report`).
struct BlastxSections<'a> {
    config: &'a PairwiseConfig,
    options: &'a BlastxPairwiseOptions,
    queries: &'a [BlastpPairwiseQuery],
    /// The description line of each subject, by subject index (`database_description_label`).
    subject_labels: &'a [DescriptionLabel],
    report: &'a BlastpPairwiseReport,
    /// Each query's gapped K where it is not the report's (an RPSTBLASTN search with
    /// composition-based statistics, `BatchResults::gapped_k`), as rpsblast's.
    query_gapped_k: Option<&'a [f64]>,
    /// A `-db` report's subjects (`None` for `-subject`).
    database: Option<BlastxDatabaseSubjects<'a>>,
    /// A `-subject` report's records with parsed Seq-ids, by subject index.
    records_parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// A `-subject` report's record titles (their headings' `GenerateDefline`), by subject index.
    record_titles: &'a [&'a [u8]],
    /// The found queries' records in their subjects' places (`FoundRecords`, line RG item X7-3).
    found: FoundRecords<'a>,
    /// The sequences of the query-anchored sections (outfmt 1 to 4; `None` for outfmt 0).
    anchored: Option<&'a dyn super::query_anchored::ReportSequences>,
    /// The rows' masks of the HSPs under `-html` (outfmt 0).
    row_masks: HtmlRowMasks<'a>,
    /// What the reports' loads do at each database subject, by subject (`thrown_load`).
    loads: &'a crate::report::db_subject::HitLoads,
}

impl BlastxSections<'_> {
    /// Whether `-subject`'s Seq-loc mapper rewrites the Std-segs of the HSPs of length 0
    /// (`mapper_rewrites`; a `-db` report and blast_formatter's keep them as the engine made
    /// them: `BlastxPairwiseOptions::subject_mapper`).
    fn remaps(&self) -> bool {
        self.options.subject_mapper
    }

    /// The alignments of the HSPs `part` of subject `s_idx` of `group` (the heading with the
    /// first), each HSP's score lines, rows and blank line (`write_tblastn_hsp_info`,
    /// `write_blastx_alignment`): a database sequence's heading is its stored title after `>` (as
    /// BLASTP's, BLASTN's and TBLASTN's `-db` reports), or the lines of the definition lines of a
    /// sequence with parsed Seq-ids (also a `-subject` record's), or NCBI's line in place of each
    /// alignment where it cannot make the heading's title
    /// (`write_database_subject_heading`); a `-subject` record's is the title that
    /// `GenerateDefline` makes (flags 0, `write_subject_alignments_part`), but for a Bioseq that
    /// holds binary definition lines, headed by them (`SubjectHeading::of_parsed`).
    #[allow(clippy::too_many_arguments)]
    fn write_part<W: Write>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let config = self.config;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3650-3668:
        // display leaves an extra blank line after each translated HSP.
        let write_hsp = |writer: &mut W, hit: &PairwiseHit, hsp_index: HspIndex| {
            write_tblastn_hsp_info(writer, hit, (config.nucleotide_display(), config.global))?;
            write_blastx_alignment(writer, hit, self.row_masks.of(hsp_index), config)?;
            writeln!(writer)
        };
        // The parsed subjects whose ids the lines of skipped HSPs write (`write_hsp_skipped`): the
        // database's, else the `-subject` records', a found query's record in its subject's place
        // (line RG item X7-3, `FoundRecords`).
        let found = self.found.parsed_in_hit(self.database_parsed(), group, key);
        let subjects = &found[..];
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2310
        // A parsed subject is headed as the other programs' writers head it (`group_heading`;
        // this writer's groups copy no titles, so the titles below are its own) by
        // `SubjectHeading::of_parsed`: a record shown as one by its own title where its Bioseq
        // holds no binary definition lines (`ParsedSubject::heading_of_bioseq`), else by its
        // definition lines (`>Subject_1 s1 subject one` of a `-subject` Bioseq that holds them).
        let heading_of = |key: HitKey, s_idx: u32| {
            // For each subject asked, those of the hits before this one too (`group_heading`).
            let record = self.found.record_in(self.database_parsed(), group, s_idx);
            match (record, self.database) {
                (Some(subject), _) => {
                    SubjectHeading::of_parsed(subject, self.options.gapped, || {
                        (
                            group.shows_several(key, s_idx),
                            super::x_pairwise_par::QuerySections::thrown(self, group, s_idx)
                                .is_some(),
                        )
                    })
                }
                (None, Some((_, titles, _, sources, _))) => SubjectHeading::Database(
                    DatabaseHeading::Title(&titles[s_idx as usize], stored_source(sources, s_idx)),
                ),
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
                (None, None) => SubjectHeading::Record(RecordTitle::of(
                    self.record_titles
                        .get(s_idx as usize)
                        .copied()
                        .unwrap_or_default(),
                    self.records_parsed,
                    s_idx,
                )),
            }
        };
        write_subject_part(
            writer,
            probe,
            group,
            key,
            part,
            true,
            config,
            subjects,
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1977-1980
            // The line in place of an alignment of a database sequence without parsed Seq-ids
            // names its Seq-align's subject id, `BL_ORD_ID:<oid>`.
            self.database.and_then(|(_, _, _, _, oids)| oids),
            heading_of,
            (display, |previous, s_idx| {
                super::x_pairwise_par::QuerySections::rejoins(self, previous, s_idx)
            }),
            place,
            write_hsp,
        )
    }
}

impl BlastxSections<'_> {
    /// The subjects with parsed Seq-ids by subject index: the database's, or the `-subject`
    /// records'.
    fn database_parsed(&self) -> &[Option<Arc<crate::report::db_subject::ParsedSubject>>] {
        match self.database {
            Some((_, _, parsed, _, _)) => parsed,
            None => self.records_parsed,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1579-1592
    /// The description lines of the subjects `described` (those of the table's lines,
    /// `QueryGroup::description_subject`) in the report of the query `q_idx`
    /// (`subject_labels`, by subject index): borrowed where the scope of that query finds none of
    /// them, else a copy with the line of each found query's record (`FoundRecords`; the Bioseq
    /// NCBI's scope finds is the nucleotide query, whose molecule the record carries,
    /// `ParsedSubject::bioseq_protein` and `description_protein`, so the `false` given here is
    /// never read for it). The line
    /// of NCBI's `catch` (`HitLoads::describes_thrown`) is that of a subject whose own Bioseq the
    /// line reads (described by a query's title, `ParsedSubject::described_by_other`) only: NCBI
    /// loads nothing of a sequence its scope finds as a query, which BLASTX's walk loads.
    fn labels_of(
        &self,
        q_idx: usize,
        described: impl IntoIterator<Item = u32>,
    ) -> std::borrow::Cow<'_, [DescriptionLabel]> {
        let mut labels = std::borrow::Cow::Borrowed(self.subject_labels);
        if self.found.is_empty() {
            return labels;
        }
        for s_idx in described {
            let Some(record) = self.found.record(q_idx, s_idx) else {
                continue;
            };
            if let Some(label) = labels.to_mut().get_mut(s_idx as usize) {
                *label = database_description_label(
                    &[],
                    &super::defline::UNNAMED_SOURCE,
                    Some(record),
                    false,
                    record.described_by_other() && self.loads.describes_thrown(s_idx as usize),
                );
            }
        }
        labels
    }
}

impl super::x_pairwise_par::QuerySections for BlastxSections<'_> {
    fn num_alignments(&self) -> usize {
        self.options.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
    // `-sorthits` and `-sorthsps` before the table and the alignments (`QueryGroup::sort`).
    fn sort(&self) -> (super::hit_sort::ReportSort, bool) {
        (self.config.sort, self.config.tblastx())
    }

    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> super::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    // A copy of one record of the database, or a `-subject` record whose Seq-align id matches,
    // that follows another is shown in its hit (`QueryGroup::new`, `db_subject::joins_in_hit`).
    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(self.database_parsed());
        joins(previous, s_idx)
    }

    /// After a sort, the subjects' Seq-align ids match (`db_subject::rank_search_joins`).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) = crate::report::db_subject::rank_search_joins(self.database_parsed());
        rejoins(previous, s_idx)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&super::x_pairwise_par::QueryGroup<'_>>,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let query = &self.queries[q_idx];
        write_query_preamble(
            writer,
            None,
            &query.query_name,
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            return self.foot(writer, q_idx);
        };
        let (grouped, order) = (&group.subject_hits, &group.subject_order);
        // NCBI's sorts read the HSPs' ranges before the table (`sort_stop`).
        if let Some(stop) = sort_stop(self.config.sort, self.remaps(), order, grouped) {
            writer.flush()?;
            return Err(io::Error::other(stop));
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // No description table for a query whose first Seq-align is `type global`
        // (`PairwiseConfig::global`); the line feed before the alignments stays.
        if self.config.global {
            return writeln!(writer);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:606-611
        // The table follows `x_InitDeflineTable` (`write_description_table`): the subject's
        // highest bit score and that HSP's E-value, for the first `m_NumDescriptions` subjects;
        // the last one is NCBI's "last hit" when every subject fits.
        let descriptions = group.described(self.options.num_descriptions);
        // The table reads the ranges of every HSP of each described subject (after its `-html`
        // read of `./.ncbirc`): a row whose range it cannot take stops the report after the
        // query's `Length=` (`described_row_range`).
        let given = GivenRows::of(self.config, &group.subject_hit_indices);
        let rows_throw = described_row_range(self.remaps(), given, descriptions, grouped)
            .map(EmptyRowsStop::RowRange);
        // The lines and records of the subjects as this query's report reads them, a found
        // query's in its subject's place (line RG item X7-3, `FoundRecords`).
        let labels = self.labels_of(
            q_idx,
            descriptions
                .iter()
                .map(|&key| group.description_subject(key)),
        );
        let parsed = self.found.parsed_of(self.database_parsed(), q_idx);
        write_subject_summary_table_with_sum_n(
            writer,
            (descriptions, &|key| group.description_subject(key)),
            order.len() <= self.options.num_descriptions,
            grouped,
            given,
            &labels,
            !self.options.gapped && self.options.sum_stats,
            self.config.sort_columns(query.query_length),
            place,
            self.config
                .html_rows()
                .map(|report| (report, &parsed[..], self.loads)),
            rows_throw,
        )?;
        writeln!(writer)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1948-1973
    // Each HSP's alignment is made before its heading and block: the Std-seg of an HSP with empty
    // rows that `-subject`'s Seq-loc mapper rewrote throws there (`CreateDensegFromStdseg`), before
    // anything of the HSP (`EmptyRowsStop::StdSegLengths`), the subject's heading for its first.
    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: super::query_warnings::ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let hits = &group.subject_hits[&key];
        let stop = mapper_rewrites(self.remaps(), hits)
            .then(|| part.clone().find(|&hsp| hits[hsp].rows_empty()))
            .flatten();
        let written = part.start..stop.unwrap_or(part.end);
        if !written.is_empty() {
            self.write_part(writer, probe, group, key, written, display, place)?;
        }
        if stop.is_some() {
            writer.flush()?;
            return Err(io::Error::other(EmptyRowsStop::StdSegLengths));
        }
        Ok(())
    }

    // The call's record (`HitLoads::merged`): the call is of one query batch.
    fn thrown(
        &self,
        _group: &super::x_pairwise_par::QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        let parsed = self.database.map_or(&[][..], |(_, _, parsed, _, _)| parsed);
        thrown_load(self.loads.merged(), parsed, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(self.database_parsed(), s_idx)
    }

    // Each HSP's Dense-seg is made after its subject's read, before the section's first byte and
    // outside its `try` (with `-html` in outfmt 0, before the first alignment): the Std-seg of an
    // HSP with empty rows that `-subject`'s Seq-loc mapper rewrote throws there
    // (`EmptyRowsStop::StdSegLengths`, as outfmt 0's plain alignments at the HSP).
    fn subject_densegs<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        group: &super::x_pairwise_par::QueryGroup<'_>,
        key: HitKey,
    ) -> io::Result<()> {
        if blastx_mapped_empty_rows(self.remaps(), &group.subject_hits[&key]) {
            writer.flush()?;
            return Err(io::Error::other(EmptyRowsStop::StdSegLengths));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // Only `-subject`'s Dense-segs throw (`remaps`, the test of `subject_densegs`) or a report
    // with HSPs that NCBI cannot convert (`unconverted`, blast_formatter's, `-db` or `-subject`),
    // so other reports give no texts and make none. The texts are of the subjects as the
    // alignments read them (`database_parsed`), a database sequence without parsed Seq-ids
    // `BL_ORD_ID:<oid>` (its OIDs), as BLASTN's and TBLASTN's.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        (self.remaps() || self.config.unconverted.is_some()).then(|| {
            subject_alignment_id_texts(
                self.database_parsed(),
                self.database.and_then(|(_, _, _, _, oids)| oids),
                s_idx,
            )
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects (`blastx_section_hsps`).
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &super::x_pairwise_par::QueryGroup<'_>,
    ) -> io::Result<()> {
        write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            blastx_section_hsps(
                self.options.num_alignments,
                group,
                (
                    self.database_parsed(),
                    self.found,
                    self.database.is_some().then_some(self.loads),
                ),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
                &self.config.strandless_query_rows,
            )
        })
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        write_translated_query_footer(
            writer,
            &self.queries[q_idx],
            self.report,
            query_gapped_karlin(self.report, self.query_gapped_k, q_idx),
            self.options.gapped,
        )
    }
}
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:254-254
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:297-297
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:387-388
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:406-407
/// `program` is the program line's name: `BLASTX`, or `RPSTBLASTN`, whose prolog is BLASTX's (the
/// Gapped BLAST reference only, blast_format.cpp:416-426, `write_prolog`).
pub fn write_blastx_prolog(
    writer: &mut impl ReportWrite,
    program: &str,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: Option<(&super::html_ids::HtmlLinks, &mut dyn Write)>,
) -> io::Result<()> {
    write_prolog(writer, program, &report.version, false, false, false, html)?;
    if let Some(database) = database {
        return write_blast_database_header(writer, database);
    }
    write_blastp_database_header_spacing(
        writer,
        &report.database_name,
        report.database_num_sequences,
        report.database_total_letters,
        1,
    )
}
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2264-2288
pub fn write_blastx_epilog(
    writer: &mut impl crate::report::ostream::ReportWrite,
    report: &BlastpPairwiseReport,
    options: &BlastxPairwiseOptions,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2264-2288
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2249-2249
    crate::report::ostream::ncbi_endl(writer)?;
    crate::report::ostream::ncbi_endl(writer)?;
    if let Some(database) = database {
        write_final_database_block(writer, database)?;
    } else {
        write!(writer, "  Database: ")?;
        write_flatfile_wrapped(writer, &ensure_trailing_period(&report.database_name), 68)?;
        writeln!(writer, "    Posted date:  Unknown")?;
        writeln!(
            writer,
            "  Number of letters in database: {}",
            crate::ncbi_str::int8_with_commas(report.database_total_letters)
        )?;
        writeln!(
            writer,
            "  Number of sequences in database:  {}",
            crate::ncbi_str::int_with_commas(report.database_num_sequences as i32)
        )?;
        writeln!(writer)?;
        writeln!(writer)?;
        writeln!(writer)?;
    }
    write_matrix_line(writer, report.matrix_name.as_deref())?;
    if options.gapped {
        write_gap_penalties(writer, report.gap_open, 2 * i64::from(report.gap_extend))?;
    }
    write_epilog_end(
        writer,
        options.word_threshold,
        report.window_size as i64,
        html,
    )
}
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-478
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:583-613
/// The footer of a BLASTX or TBLASTN query (`BlastpPairwiseQuery::valid` and `batch_skipped`: its
/// Karlin blocks, `gapped`: the gapped one, `gapped_karlin`: the query's, `query_gapped_karlin`):
/// the report's `ancillary` where blast_formatter has the object's footer whole
/// (`Ancillary::of_archive`), as BLASTP's (`BlastpPairwiseQuery::footer`).
fn write_translated_query_footer(
    writer: &mut impl crate::report::ostream::ReportWrite,
    query: &BlastpPairwiseQuery,
    report: &BlastpPairwiseReport,
    gapped_karlin: KarlinParams,
    gapped: bool,
) -> io::Result<()> {
    if query.batch_skipped {
        return write_tblastn_unsearched_query_footer_spacing(writer, false);
    }
    if query.valid {
        return write_query_footer(
            writer,
            &query.footer(
                report.ancillary.as_deref(),
                gapped_karlin,
                report.gumbel,
                gapped,
            ),
            false,
        );
    }
    // `x_PrintOneQueryFooter`'s first `NcbiEndl` flushes the stream.
    crate::report::ostream::ncbi_endl(writer)?;
    writeln!(writer)?;
    writeln!(writer)?;
    writeln!(writer, "Effective search space used: 0")?;
    Ok(())
}
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1596-1627
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:120-134
fn write_blastx_alignment(
    writer: &mut impl Write,
    hit: &PairwiseHit,
    masks: Option<&super::query_anchored::HspMasks>,
    config: &PairwiseConfig,
) -> io::Result<()> {
    let (Some(qseq), Some(sseq)) = (&hit.query_seq, &hit.subject_seq) else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing BLASTX alignment strings",
        ));
    };
    let q = qseq.as_bytes();
    let s = sseq.as_bytes();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1364-1367
    let width = digit_count(
        (hit.hit
            .q_start
            .max(hit.hit.q_end)
            .max(hit.hit.s_start)
            .max(hit.hit.s_end)
            - 1) as u64,
    );
    // The query's translated row (width 3: three nucleotides per residue, in the direction of its
    // frame) and the subject's row of letters, whose stored gap characters are residues of the
    // Dense-seg (`write_hsp_rows`); their end gaps are spaces (`ascii_row_strings`).
    if q.len() != s.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BLASTX alignment string lengths differ",
        ));
    }
    let rows = ascii_row_strings([q, s], hit.hit.gap_info.as_deref().unwrap_or_default());
    write_hsp_rows(
        writer,
        |segments| blastx_row_segments(hit, segments),
        [3, 1],
        config.line_length,
        [&rows[0], &rows[1]],
        masks,
        width,
        |writer, columns| {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2125-2160
            // A nucleotide display (BLASTN's program) has a bar where the letters are the same.
            if config.nucleotide_display() {
                return write_bar_middle(writer, q, s, columns, hit.query_case);
            }
            write_protein_middle(
                writer,
                q,
                s,
                columns,
                config.protein_matrix,
                true,
                hit.query_case,
            )
        },
        &PlainRows,
        hit.hit.s_idx,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2125-2157
/// The middle line of a nucleotide display (`m_MidLineStyle` eBar) of rows `query` and `subject`
/// (the letters of a translated row): a bar where the letters are the same, a space elsewhere.
fn write_bar_middle<W: Write>(
    writer: &mut W,
    query: &[u8],
    subject: &[u8],
    columns: std::ops::Range<usize>,
    query_case: super::row_letters::QueryCase,
) -> io::Result<()> {
    let compared = query_case.compared_letters();
    let middle = query[columns.clone()]
        .iter()
        .zip(&subject[columns])
        .map(|(&q, &s)| {
            if compared[usize::from(q)] == s.to_ascii_uppercase() {
                b'|'
            } else {
                b' '
            }
        });
    write_buffered(writer, middle)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3152-3161
#[cfg(test)]
#[test]
fn percent_match_matches_independent_pinned_cpp_edges() {
    let expected = include_str!("../../tests/unit/blastx_stage_e_percent_expected.tsv");
    for line in expected.lines() {
        let fields: Vec<usize> = line
            .split('\t')
            .map(|value| value.parse().unwrap())
            .collect();
        assert_eq!(fields.len(), 3);
        assert_eq!(
            ncbi_percent_match(fields[0], fields[1]),
            fields[2],
            "{line}"
        );
    }
}

#[cfg(test)]
#[path = "pairwise_tblastx_tests.rs"]
mod tblastx_tests;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:418-424
/// The definition of a subject set in the pairwise report (`FillScanModeBlastDbInfo`), without
/// its period, which the writers add: an empty tag (an imported strategy's subjects) names no
/// input.
pub(crate) fn scan_mode_definition(tag: &str) -> String {
    if tag.is_empty() {
        "User specified sequence set".to_string()
    } else {
        format!("User specified sequence set (Input: {tag})")
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:418-424
/// Byte-preserving form of [`scan_mode_definition`] for subject tags that may not be UTF-8.
pub(crate) fn scan_mode_definition_bytes(tag: &[u8]) -> Vec<u8> {
    if tag.is_empty() {
        b"User specified sequence set".to_vec()
    } else {
        [
            b"User specified sequence set (Input: ".as_slice(),
            tag,
            b")",
        ]
        .concat()
    }
}
