//! The one producer of the tabular rows of Seq-aligns (`-outfmt 6`, 7, 10 and 20 of
//! blast_formatter, decision F3-13 of line RG): NCBI's `CBlastTabularInfo::SetFields` over a
//! Seq-align as `report::serial::seqalign_read` reads it, giving the shared writer's
//! `TabularHsp` (`report::tabular`), and `CBlastFormatUtil::InsertSubjectScores` (`qcovs`,
//! `qcovus`) over a result set's Seq-aligns: the Dense-seg and Dense-diag Seq-aligns of the
//! programs that are not translated and the Std-seg Seq-aligns of the translated ones (BLASTX,
//! TBLASTN, TBLASTX, RPSTBLASTN, PSI-TBLASTN).
//!
//! What a row reads of a Seq-align, in NCBI's order: its scores (`GetAlnScores`), the query's
//! coverage (`hsp_percent_coverage`, else the span over the query's length; where a Std-seg's or
//! discontinuous segments' query range throws, the query block's `catch` ends the row there:
//! `RowPlan::leaves`), and where a field needs the alignment block its Dense-seg (a Dense-diag
//! Seq-align's made by `CreateDensegFromDendiag`, a Std-seg Seq-align's by
//! `CreateDensegFromStdseg`, of two nucleotide rows then `CreateTranslatedDensegFromNADenseg`;
//! of discontinuous segments NCBI's exception; the exception of either, or LOSAT's refusal of
//! its form, is raised after the subject block, `RowPlan::counts_stop`), reversed where it is not
//! translated and its first strand is minus, as `CAlnVec` reads it
//! (`query_anchored::aln_vec::AlnMap`: the lengths, the rows' letters translated on a row of width
//! 3 with the formatter's genetic codes, and the coordinates and frames).

use crate::algorithm::tblastx::report::DisplayCode;
use crate::core::subject_pos::AlignRow;
use crate::ncbi_exception::NcbiException;
use crate::report::archive::read::queries::seq_vector::SeqMap;
use crate::report::archive::read::Stop;
use crate::report::query_anchored::aln_vec::{
    AlnMap, MapBuffers, TranslateNaToAa, UnknownGeneticCode, WideRows,
};
use crate::report::query_anchored::{pair_plus, Denseg, SeqKey, Sequences};
use crate::report::serial::seqalign::{
    aln_vec_row_gaps_only, translate_na_to_aa_exception, unknown_genetic_code_exception, Strand,
};
use crate::report::serial::seqalign_read::{PairDenseg, ReadAlign, ReadStop};
use crate::report::tabular::{SubjectFetch, TabularField, TabularHsp, TabularSpec};
use crate::seqid::defline_set::{compare, Sic};
use TabularField::*;

/// What a row reads besides its Seq-align.
pub(crate) struct RowContext<'s> {
    pub(crate) spec: &'s TabularSpec,
    /// `SetNoFetch` set: the program is BLASTN (blast_format.cpp:791-792), whose rows are not
    /// read for `nident`, `mismatch` and `pident`.
    pub(crate) no_fetch: bool,
    /// The query Bioseq's length (`GetBioseqLength`), for `qcovhsp` and the query's frame.
    pub(crate) query_length: i64,
    /// The subject Bioseq's length (`GetBioseqLength`), for the subject's frame.
    pub(crate) subject_length: i64,
    /// Whether the query and the subject are nucleotide sequences (`CSeq_inst::IsNa` of the
    /// scope's `GetSequenceType`): a Std-seg of two nucleotide rows is TBLASTX's.
    pub(crate) nucleotide: [bool; 2],
    /// The formatter's genetic codes (`SetQueryGeneticCode`, `SetDbGeneticCode`).
    pub(crate) codes: &'s GeneticCodes,
    /// Whether NCBI's scope gives the query's Bioseq for the row's query id: not for a query
    /// location of a local or SRA Seq-id that neither the database nor the subjects hold, whose
    /// query block catches (`RowPlan::leaves`).
    pub(crate) query_found: bool,
    /// Whether NCBI's scope gives the subject's Bioseq for the row's subject id: not for a
    /// subject that no Bioseq holds (an empty Bioseq handle), whose minus-strand frame NCBI
    /// cannot read (`row_hsp`).
    pub(crate) subject_found: bool,
    /// Whether that Bioseq is a query's, which the scope finds before the subject's own record:
    /// `nident` alone counts none of its letters (`TabularSpec::keeps_engine_count`).
    pub(crate) subject_is_query: bool,
}

/// Resolved display translation tables for a row's query (`[0]`) and subject (`[1]`), passed by
/// value into [`RowLetters`] and [`LengthsOnly`] so [`Sequences::genetic_code`] is a plain load.
pub(crate) type RowCodes = [Option<DisplayCode>; 2];

/// The formatter's genetic codes, of the query's rows and of the others (`m_QueryGenCode`,
/// `m_DbGenCode`, blast_format.cpp:233-234): each number, and its table built lazily on first
/// translated-row use where NCBI's has one.
pub(crate) struct GeneticCodes {
    pub(crate) numbers: [i32; 2],
    tables: [std::sync::OnceLock<Option<DisplayCode>>; 2],
}

impl GeneticCodes {
    /// The codes `query` and `db`.
    pub(crate) fn new(query: i32, db: i32) -> Self {
        GeneticCodes {
            numbers: [query, db],
            tables: [std::sync::OnceLock::new(), std::sync::OnceLock::new()],
        }
    }

    /// The display translation of the query's code (`row` 0) or the database's (`row` 1);
    /// `None` for a number that names no code (the database's 0 where the subjects are not
    /// translated).
    #[inline]
    pub(crate) fn display(&self, row: usize) -> Option<DisplayCode> {
        if let Some(&cached) = self.tables[row].get() {
            return cached;
        }
        self.init_display(row)
    }

    #[cold]
    fn init_display(&self, row: usize) -> Option<DisplayCode> {
        *self.tables[row].get_or_init(|| {
            u8::try_from(self.numbers[row])
                .ok()
                .and_then(|id| crate::utils::genetic_code::GeneticCode::try_from_id(id).ok())
                .map(|code| DisplayCode::new(&code))
        })
    }

    /// Resolves display translation tables only for translated rows (`widths[row] == 3`), leaving
    /// non-translated rows as `None` so non-translated archives never initialize the 4,096-entry
    /// display tables.
    #[inline]
    pub(crate) fn display_for_widths(&self, widths: [u32; 2]) -> RowCodes {
        [
            (widths[0] == 3).then(|| self.display(0)).flatten(),
            (widths[1] == 3).then(|| self.display(1)).flatten(),
        ]
    }
}

/// The vectors that the rows of a report reuse: the row's Dense-seg (`set_pair_denseg`), its
/// map's and its rows' letters. The Dense-seg is made by the first row that sets one
/// (`RowBuffers::denseg`), so that buffers no row fills hold no block, as dev's rows, which made
/// one each.
#[derive(Default)]
pub(crate) struct RowBuffers {
    ds: Option<Denseg>,
    map: MapBuffers,
    query: Vec<u8>,
    subject: Vec<u8>,
}

impl RowBuffers {
    /// The Dense-seg that the rows reuse, made by the first.
    fn denseg(ds: &mut Option<Denseg>) -> &mut Denseg {
        ds.get_or_insert_with(|| Denseg::new_pair([SeqKey::Query, SeqKey::Subject(0)]))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:972-980
/// Whether the rows of a report of `spec` read the alignment's letters (`GetWholeAlnSeqString`
/// of both rows): `qseq`, `sseq`, `positive`, `ppos`, `btop`, and where the program is not
/// BLASTN (`no_fetch`) `nident`, `mismatch` and `pident`.
pub(crate) fn reads_letters(spec: &TabularSpec, no_fetch: bool) -> bool {
    spec.has_any(&[QuerySeq, SubjectSeq, Positives, PercentPositives, Btop])
        || (!no_fetch && spec.has_any(&[NumIdentical, Mismatches, PercentIdentical]))
}

/// The fields whose block reads the scores (tabular.cpp:764-773).
const SCORE_FIELDS: [TabularField; 6] = [
    Evalue,
    BitScore,
    Score,
    NumIdentical,
    Mismatches,
    PercentIdentical,
];

/// The fields of the query block (tabular.cpp:776-780).
pub(crate) const QUERY_FIELDS: [TabularField; 5] = [
    QuerySeqId,
    QueryGi,
    QueryAccession,
    QueryAccessionVersion,
    QueryCovHsp,
];

/// The fields of the counts' block that read `GetAlignLengths` (tabular.cpp:961-970).
const LENGTH_FIELDS: [TabularField; 6] = [
    AlignmentLength,
    Gaps,
    Mismatches,
    PercentPositives,
    PercentIdentical,
    GapOpenings,
];

/// The fields of the counts' block that read the query's ends (tabular.cpp:1031-1044).
const QUERY_END_FIELDS: [TabularField; 4] = [QueryStart, QueryEnd, QueryFrame, Frames];

/// The fields of the counts' block that read the subject's ends (tabular.cpp:1045-1056).
const SUBJECT_END_FIELDS: [TabularField; 5] = [
    SubjectStart,
    SubjectEnd,
    SubjectFrame,
    Frames,
    SubjectStrand,
];

/// What a row reads of its Seq-align's scores (`GetAlnScores`, `SetFields`' first block): each
/// -1 where the Seq-align has none, as NCBI prints it (an e-value of -1 prints `0.0`); 0 where no
/// field reads them.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RowScores {
    score: i32,
    bit_score: f64,
    evalue: f64,
    num_ident: i64,
}

impl RowScores {
    /// The engine's count of the row's identities as `opens_counts` reads it, which a row prints
    /// where nothing counts them again (0 where the Seq-align has none or no field reads the
    /// scores).
    pub(crate) fn identities(&self) -> usize {
        usize::try_from(self.num_ident).unwrap_or(0)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908,973-1007
    /// Whether the row of `align`, whose scores these are, opens the counts' block: where NCBI
    /// opens it (`TabularSpec::opens_counts`), and for `nident` alone also where the Seq-align's
    /// count is 0, which may leave out masked letters or be no count at all
    /// (`TabularSpec::shows_counts`). Not in BLASTN's report (`no_fetch`), which prints the
    /// Seq-align's count, nor in a row without letters, which has no identity, nor where the
    /// letters of the subject row would be a query's (`subject_is_query`,
    /// `TabularSpec::keeps_engine_count`).
    pub(crate) fn opens_block(
        &self,
        align: &ReadAlign<'_>,
        spec: &TabularSpec,
        no_fetch: bool,
        subject_is_query: bool,
    ) -> bool {
        spec.opens_counts(&self.identities())
            || (!no_fetch
                && spec.shows_counts()
                && !spec.keeps_engine_count(self.identities(), || subject_is_query)
                && align
                    .dense_seg(false)
                    .is_ok_and(|ds| ds.rows_with_letters() == [true, true]))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:756-773
/// The scores of `align` that the fields of `spec` read (`GetAlnScores` where one of them prints
/// a score or a count of identities).
pub(crate) fn row_scores(align: &ReadAlign<'_>, spec: &TabularSpec) -> Result<RowScores, ReadStop> {
    let mut out = RowScores {
        score: 0,
        bit_score: 0.0,
        evalue: 0.0,
        num_ident: -1,
    };
    if spec.has_any(&SCORE_FIELDS) {
        let scores = align.scores()?;
        out.score = scores.int_score()?;
        out.bit_score = scores.bit_score;
        out.evalue = scores.evalue;
        out.num_ident = scores.num_ident;
    }
    Ok(out)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:782-799
/// Whether the query block's `catch` takes `stop`, an exception of the read of a Std-seg's or
/// discontinuous segments' own query range (`ReadAlign::row_range`) by the block's coverage
/// (`x_SetQueryCovSeqalign`, inside the block's `try`).
fn coverage_caught(stop: &ReadStop) -> bool {
    matches!(
        stop,
        ReadStop::Stop(
            Stop::Exception(_) | Stop::InvalidSelection { .. } | Stop::Unassigned { .. }
        )
    )
}

/// Whether a row of `align` whose query the scope gives ends at the query block's `catch`
/// (`RowPlan::leaves`), its coverage throwing ([`row_plan`]).
pub(crate) fn query_coverage_catches(align: &ReadAlign<'_>) -> bool {
    matches!(align.variant(), "std" | "disc")
        && align.named_real("hsp_percent_coverage").is_none()
        && align.row_range(0).is_err_and(|stop| coverage_caught(&stop))
}

/// What a row reads of its Seq-align after its scores and ids and before its letters
/// (`row_plan`): the query's coverage and, where the counts' block opens, the Dense-seg.
#[derive(Debug)]
pub(crate) struct RowPlan {
    scores: RowScores,
    qcovhsp: i32,
    /// The Dense-seg of the counts' block (`None` where it does not open).
    ds: Option<PairDenseg>,
    /// Whether the row ends at the query block's `catch` (tabular.cpp:782-799, `bioseqs_found`
    /// false): a Std-seg (BLASTX's HSPs of length 0) or discontinuous segments whose query range
    /// throws (`GetSeqRange`).
    /// The row shows the Seq-align's query id (`SetQueryId` of the id of its row 0,
    /// `GetSeq_id`), its scores, the query's length, the subject's fields, `qcovhsp` `N/A` and
    /// `x_ResetFields`' 0 for the rest.
    pub(crate) leaves: bool,
    /// Where the counts' block opens and its Dense-seg is not made: `GetDenseg`'s exception of
    /// discontinuous segments (`ReadAlign::dense_seg`), a Std-seg's conversion that throws or
    /// whose form LOSAT refuses (`ReadAlign::converted_dense_seg`), which the driver raises after
    /// the subject block and the lengths, where NCBI meets it (tabular.cpp:913-941); a row that
    /// ends at the subject block's catch never meets it.
    pub(crate) counts_stop: Option<ReadStop>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:776-905
/// The plan of the row of `align` whose scores are `scores`: the query block's coverage
/// (`x_SetQueryCovSeqalign`; a Std-seg's or discontinuous segments' query range that throws ends
/// the row there, `RowPlan::leaves`) and whether the counts' block opens (`RowScores::opens_block`;
/// where NCBI leaves it closed, only with the two sequences that the scope gives), whose
/// Dense-seg it reads (`ReadAlign::dense_seg`, a Std-seg's `ReadAlign::converted_dense_seg`;
/// that of a Std-seg or of discontinuous segments that is not made is `RowPlan::counts_stop`, a
/// read of a row without letters `RowPlan::gaps_only_read`). A BLASTN row
/// (`no_fetch`) that prints a count of identities that the Seq-align does not hold (`nident`,
/// `pident`, `mismatch` from NCBI's -1) is refused: the shared writer counts identities without
/// a sign.
pub(crate) fn row_plan(
    align: &ReadAlign<'_>,
    scores: RowScores,
    ctx: &RowContext<'_>,
) -> Result<RowPlan, ReadStop> {
    let spec = ctx.spec;
    let counts = spec.opens_counts(&scores.identities())
        || (ctx.query_found
            && ctx.subject_found
            && scores.opens_block(align, spec, ctx.no_fetch, ctx.subject_is_query));
    let query_block = spec.has_any(&QUERY_FIELDS);
    let plan = |qcovhsp, ds, leaves| RowPlan {
        scores,
        qcovhsp,
        ds,
        leaves,
        counts_stop: None,
    };
    if !counts && !query_block {
        return Ok(plan(0, None, false));
    }
    // A query that the scope does not give: `SetQueryId` of its null Bioseq handle throws in the
    // query block, whose catch ends the row there.
    if query_block && !ctx.query_found {
        return Ok(plan(-1, None, true));
    }
    let disc = align.variant() == "disc";
    // The coverage of the query block (`x_SetQueryCovSeqalign`) reads the Seq-align's range
    // of the query: a Std-seg's or discontinuous segments' own (`ReadAlign::row_range`, whose
    // exceptions the block's `catch` of a `CException` catches), else its Dense-seg's.
    let mut ds = None;
    let qcovhsp = if disc || align.variant() == "std" {
        if query_block {
            match query_coverage_per_hsp(align, None, ctx.query_length) {
                Ok(qcovhsp) => qcovhsp,
                Err(stop) if coverage_caught(&stop) => return Ok(plan(-1, None, true)),
                Err(other) => return Err(other),
            }
        } else {
            0
        }
    } else {
        let pair = align.dense_seg(false)?;
        let qcovhsp = if query_block {
            query_coverage_per_hsp(align, Some(&pair), ctx.query_length)?
        } else {
            0
        };
        ds = Some(pair);
        qcovhsp
    };
    if !counts {
        return Ok(plan(qcovhsp, None, false));
    }
    // A Std-seg's conversion (`CreateDensegFromStdseg`) comes after the subject block, whose
    // catch ends a row before it (`return -1`): its exception, or LOSAT's refusal of its form,
    // is the row's `counts_stop`, as `GetDenseg`'s of discontinuous segments. A Std-seg's row
    // without letters is read where NCBI reads it (`RowPlan::gaps_only_read`).
    let converted = match ds {
        Some(ds) => Ok(ds),
        None if disc => align.dense_seg(false),
        None => align.converted_dense_seg(ctx.nucleotide[0] && ctx.nucleotide[1]),
    };
    let ds = match converted {
        Ok(ds) => ds,
        Err(stop) => {
            return Ok(RowPlan {
                counts_stop: Some(stop),
                ..plan(qcovhsp, None, false)
            })
        }
    };
    if scores.num_ident < 0
        && !reads_letters(spec, ctx.no_fetch)
        && spec.has_any(&[NumIdentical, Mismatches, PercentIdentical])
    {
        return Err(ReadStop::Unsupported(
            "a BLASTN Seq-align without the count of identities that nident, pident or mismatch \
             prints",
        ));
    }
    Ok(plan(qcovhsp, Some(ds), false))
}

/// Where the counts' block reads a row: before any letter (`GetAlignLengths`' range of row 0,
/// row 0's `GetWholeAlnSeqString`), at row 1's `GetWholeAlnSeqString` (after row 0's letters and
/// their translation), or at the rows' ends after the letters (`GetSeqStart`, `GetSeqStop`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CountsRead {
    BeforeLetters,
    SubjectLetters,
    Ends,
}

/// The first read of the counts' block that meets a row without letters
/// (`PairDenseg::rows_with_letters`): where it comes (`at`), the row, and which of `CAlnMap`'s
/// searches throws (`x_GetSeqLeftSeg`, else `x_GetSeqRightSeg`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct GapsOnlyRead {
    pub(crate) at: CountsRead,
    row: usize,
    left: bool,
}

impl GapsOnlyRead {
    /// NCBI's exception of the read (`Invalid Dense-seg: Row <row> contains gaps only.`).
    pub(crate) fn exception(self) -> NcbiException {
        aln_vec_row_gaps_only(self.row, self.left)
    }
}

/// The two rows of a counts' block's Dense-seg as `CAlnMap` reads them where one has no
/// letters: the one owner of the order in which NCBI's counts' block reads them
/// (`GapsOnlyRows::first_read`), for blast_formatter's rows (`RowPlan::gaps_only_read`) and the
/// searches' (`blastn::left_of_query::tabular_exception`, TBLASTN's rows of a NULLB start).
#[derive(Clone, Copy, Debug)]
pub(crate) struct GapsOnlyRows {
    /// Which rows have no letters (`PairDenseg::rows_with_letters`).
    pub(crate) empty: [bool; 2],
    /// Whether each row is on the plus strand as `CAlnVec` reads it (`pair_plus`).
    pub(crate) plus: [bool; 2],
    /// Whether the query's ends read `GetSeqStop` of row 0 first: a translated Seq-align whose
    /// query strand is minus.
    pub(crate) query_stop_first: bool,
}

impl GapsOnlyRows {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908, 961-1062
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1107
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:240-241
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-693
    /// The first read of the counts' block of a row of `spec` that meets a row without letters,
    /// in NCBI's order, `None` where none does (the block does not open for the Seq-align's
    /// `num_ident`, `TabularSpec::opens_counts`, or its fields read no such row):
    /// `GetAlignLengths` (`LENGTH_FIELDS`) reads row 0's `GetSeqAlnRange`, its stop first (the
    /// order in which NCBI's build evaluates the range's arguments; row 1's chunks in that range
    /// never throw); `GetWholeAlnSeqString` (`reads_letters` of `no_fetch`) of row 0, then of
    /// row 1, each reads the row's first segment first; the query's ends (`QUERY_END_FIELDS`)
    /// read `GetSeqStop` of row 0 first where `query_stop_first`, else `GetSeqStart`; the
    /// subject's (`SUBJECT_END_FIELDS`) `GetSeqStart` of row 1. A row's `GetSeqStart` reads its
    /// first segment on the plus strand, its last on the minus strand; `GetSeqStop` the other.
    #[cold]
    #[inline(never)]
    pub(crate) fn first_read(
        self,
        spec: &TabularSpec,
        no_fetch: bool,
        num_ident: usize,
    ) -> Option<GapsOnlyRead> {
        let Self {
            empty,
            plus,
            query_stop_first,
        } = self;
        if empty == [false, false] || !spec.opens_counts(&num_ident) {
            return None;
        }
        let read = |at, row, left| Some(GapsOnlyRead { at, row, left });
        if empty[0] && spec.has_any(&LENGTH_FIELDS) {
            return read(CountsRead::BeforeLetters, 0, false);
        }
        if reads_letters(spec, no_fetch) {
            if empty[0] {
                return read(CountsRead::BeforeLetters, 0, true);
            }
            if empty[1] {
                return read(CountsRead::SubjectLetters, 1, true);
            }
        }
        if empty[0] && spec.has_any(&QUERY_END_FIELDS) {
            return read(CountsRead::Ends, 0, plus[0] != query_stop_first);
        }
        if empty[1] && spec.has_any(&SUBJECT_END_FIELDS) {
            return read(CountsRead::Ends, 1, plus[1]);
        }
        None
    }
}

impl RowPlan {
    /// The first read of the row's counts' block that meets a row without letters
    /// (`GapsOnlyRows::first_read` of its Dense-seg's rows), `None` where none does (the block
    /// does not open, the rows have letters, or the fields read no such row).
    pub(crate) fn gaps_only_read(&self, ctx: &RowContext<'_>) -> Option<GapsOnlyRead> {
        let ds = self.ds.as_ref()?;
        let empty = ds.rows_with_letters().map(|has| !has);
        if empty == [false, false] {
            return None;
        }
        GapsOnlyRows {
            empty,
            plus: pair_plus(ds.strands, ds.first_minus),
            query_stop_first: ds.translated && ds.strands[0] == Strand::Minus,
        }
        .first_read(ctx.spec, ctx.no_fetch, self.identities())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:829-873
    /// Whether NCBI's formatter looks the row's subject up by its Seq-align id, `lookup` being
    /// the field list's [`TabularSpec::subject_lookup`]: a row that ends at the query block's
    /// `catch` (`leaves`) reaches only the subject block (`reads_subject_bioseq`), the others
    /// also `slen` and the counts' block where it opens.
    pub(crate) fn looks_up_subject(&self, spec: &TabularSpec, lookup: SubjectFetch) -> bool {
        if self.leaves {
            spec.reads_subject_bioseq()
        } else {
            // `WithIdentities`: only `nident` opens the block, on this row or not.
            lookup.reads(usize::from(self.ds.is_some() || self.counts_stop.is_some()))
        }
    }

    /// The Seq-align's count of the row's identities (0 where no field reads the scores).
    pub(crate) fn identities(&self) -> usize {
        self.scores.identities()
    }

    /// Whether the row's query and subject rows are on the plus strand, as `CAlnVec` reads them
    /// (`pair_denseg`), where the counts' block opens.
    pub(crate) fn rows_plus(&self) -> Option<[bool; 2]> {
        self.ds
            .as_ref()
            .map(|ds| pair_plus(ds.strands, ds.first_minus))
    }

    /// The strands of the query and of the subject where the row is a translated alignment whose
    /// counts' block opens (`kTranslated`, tabular.cpp:1072-1085).
    pub(crate) fn translated_strands(&self) -> Option<[Strand; 2]> {
        self.ds
            .as_ref()
            .filter(|ds| ds.translated)
            .map(|ds| ds.strands)
    }

    /// The row widths (`1` or `3` for translated rows), where the counts' block opens.
    pub(crate) fn widths(&self) -> Option<[u32; 2]> {
        self.ds.as_ref().map(|ds| ds.widths)
    }

    /// The subject letters that the row reads: from the first to the last letter of row 1's
    /// segments (inclusive, plus strand, whatever their strands; a segment's letters are its
    /// length times the row's width), `None` where it reads none (`reads_letters`).
    pub(crate) fn subject_range(&self, ctx: &RowContext<'_>) -> Option<(u64, u64)> {
        let ds = self
            .ds
            .as_ref()
            .filter(|_| reads_letters(ctx.spec, ctx.no_fetch))?;
        row_extent(ds, 1)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:983-987
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
    /// NCBI's exception of the translation of `row`'s letters (`GetWholeAlnSeqString`, where the
    /// row reads letters), `None` where none throws: a row of width 3 whose genetic code NCBI's
    /// table does not have (`GetTransTable`), or whose letters past its sequence's end (the
    /// query's and the subject's lengths) leave a segment without whole codons
    /// (`TranslateNAToAA`). Read before any byte (the driver's pre-pass, row 0 then row 1, each
    /// after its Bioseq's letters), on the rows' lengths alone. (Inlined: read twice per row of a
    /// table that reads letters, most of which have no row of width 3; the translation itself is
    /// `risky_translation_stop`'s.)
    #[inline(always)]
    pub(crate) fn translation_stop(
        &self,
        ctx: &RowContext<'_>,
        row: usize,
    ) -> Result<Option<NcbiException>, ReadStop> {
        let Some(ds) = self
            .ds
            .as_ref()
            .filter(|_| reads_letters(ctx.spec, ctx.no_fetch))
        else {
            return Ok(None);
        };
        let lengths = [ctx.query_length, ctx.subject_length];
        let code = (ds.widths[row] == 3).then(|| ctx.codes.display(row));
        let risky = code.is_some_and(|code| {
            code.is_none()
                || row_extent(ds, row).is_some_and(|(_, last)| {
                    i64::try_from(last).map_or(true, |last| last >= lengths[row])
                })
        });
        if !risky {
            return Ok(None);
        }
        risky_translation_stop(ds, ctx, row, code.flatten())
    }
}

/// [`RowPlan::translation_stop`] of the row `row` of `ds` of the genetic code `code` (`None`: not
/// in NCBI's table) where its translation may throw: NCBI's exception, `None` where it does not.
/// Out of line: no row that translates whole codons of a known code comes here.
#[cold]
#[inline(never)]
fn risky_translation_stop(
    ds: &PairDenseg,
    ctx: &RowContext<'_>,
    row: usize,
    code: Option<DisplayCode>,
) -> Result<Option<NcbiException>, ReadStop> {
    let lengths = [ctx.query_length, ctx.subject_length];
    let denseg = pair_denseg(ds);
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).map_err(ReadStop::Unsupported)?;
    let mut codes = [None; 2];
    codes[row] = code;
    let sizes = lengths.map(|length| u64::try_from(length).unwrap_or(0));
    translation_error(&aln, row, sizes, codes)
        .map(|error| translation_exception(&error, row, ctx))
        .transpose()
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
/// The error of the translation of the row `row` (of width 3) of `aln` in the genetic codes
/// `codes`, `None` where it translates: asked on the lengths `sizes` of the rows' sequences alone,
/// without a read of their letters (`LengthsOnly`).
pub(crate) fn translation_error(
    aln: &AlnMap<'_>,
    row: usize,
    sizes: [u64; 2],
    codes: RowCodes,
) -> Option<std::io::Error> {
    let counted = LengthsOnly { sizes, codes };
    aln.whole_aln_seq_string(row, 0, &counted, &mut WideRows::default())
        .err()
}

/// The first and the last position (plus strand) of `row`'s letters in `ds`: from the first to
/// the last letter of its segments with a start, `None` where it has none. A subject's positions
/// are their values past 2^32 (line RG-D2 item ls).
pub(crate) fn row_extent(ds: &PairDenseg, row: usize) -> Option<(u64, u64)> {
    let mut range: Option<(u64, u64)> = None;
    for (seg, &len) in ds.lens().iter().enumerate() {
        let Ok(start) = u64::try_from(ds.start(seg * 2 + row)) else {
            continue;
        };
        let letters = u64::from(len) * u64::from(ds.widths[row]);
        let last = start + letters.saturating_sub(1);
        range = Some(match range {
            Some((from, to)) => (from.min(start), to.max(last)),
            None => (start, last),
        });
    }
    range
}

/// NCBI's exception of a translation of the tabular row `row` that fails with `error`
/// (`translation_failure`).
fn translation_exception(
    error: &std::io::Error,
    row: usize,
    ctx: &RowContext<'_>,
) -> Result<NcbiException, ReadStop> {
    translation_failure(error, row, ctx.codes).ok_or(ReadStop::Unsupported(
        "an alignment row whose letters do not read",
    ))
}

/// NCBI's exception of a translation of `row` with the codes `codes` that fails with `error`
/// (`AlnMap::seq_string`): `TranslateNAToAA`'s (a segment without whole codons), else
/// `GetTransTable`'s for a code that NCBI's table does not have; `None` where `error` is not a
/// translation's. The one owner of the mapping for the tabular rows (`translation_exception`)
/// and blast_formatter's structured reports.
pub(crate) fn translation_failure(
    error: &std::io::Error,
    row: usize,
    codes: &GeneticCodes,
) -> Option<NcbiException> {
    if TranslateNaToAa::is(error) {
        Some(translate_na_to_aa_exception())
    } else if UnknownGeneticCode::is(error) {
        Some(unknown_genetic_code_exception(codes.numbers[row]))
    } else {
        None
    }
}

/// The letters of a row's sequences as many as their lengths and strands hold (each an `A`), with
/// the formatter's genetic codes: the translation of a row reads what `RowLetters` would give it
/// without its letters (`translation_error`).
struct LengthsOnly {
    sizes: [u64; 2],
    codes: RowCodes,
}

impl Sequences for LengthsOnly {
    fn letters(&self, _seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        out.resize(out.len() + (to - from + 1) as usize, b'A');
    }

    fn size(&self, seq: SeqKey) -> Option<u64> {
        Some(self.sizes[usize::from(matches!(seq, SeqKey::Subject(_)))])
    }

    fn genetic_code(&self, master: bool) -> Option<DisplayCode> {
        self.codes[usize::from(!master)]
    }

    fn label(&self, _seq: SeqKey, _out: &mut Vec<u8>) {}

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<crate::report::query_anchored::Mask>) {}

    // No masks (`masks`), so `fill_loc_list` asks no relation.
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
/// `GetFrame` of the 0-based `start` of `row` of strand `strand` in a sequence of `length`:
/// `start % 3 + 1` on the plus strand, `-((length - start - 1) % 3 + 1)` on the minus strand,
/// 0 on any other (a protein's). The query's length is NCBI's `GetBioseqLength` cast to an `int`
/// (the `TSeqPos` length cut to 32 signed bits); a subject's is its value (Owner 2026-11-30
/// Q-LS-OUT=A), the length from which the searches' frames and Seq-aligns of a subject of 2^31
/// letters or more are computed (`seq_range::record_frame`, `seqalign::translated_row_segments`).
pub(crate) fn frame(start: i64, strand: Strand, length: i64, row: AlignRow) -> i32 {
    let length = row.signed_pos(length);
    match strand {
        Strand::Plus => (start % 3 + 1) as i32,
        Strand::Minus => -(((length - start - 1) % 3 + 1) as i32),
        Strand::Unknown => 0,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:906-1096
/// The row of the plan `plan` (`SetFields`' counts' block), its letters from `sequences` (the
/// query row's and the subject row's, `SeqKey::Query` and `SeqKey::Subject(0)`), which are read
/// only where `reads_letters`. A row that leaves at the query block (`RowPlan::leaves`) has its
/// scores and `qcovhsp` `N/A` only.
pub(crate) fn row_hsp<'r>(
    plan: &RowPlan,
    ctx: &RowContext<'_>,
    sequences: &dyn Sequences,
    buffers: &'r mut RowBuffers,
) -> Result<TabularHsp<'r>, ReadStop> {
    let spec = ctx.spec;
    let RowScores {
        score,
        bit_score,
        evalue,
        ..
    } = plan.scores;
    let mut hsp = TabularHsp {
        evalue,
        bit_score,
        score,
        num_ident: plan.identities(),
        engine_ident: plan.identities(),
        qcovhsp: plan.qcovhsp,
        ..empty_hsp()
    };
    if plan.leaves {
        hsp.num_ident = 0;
        return Ok(hsp);
    }
    let Some(ds) = &plan.ds else {
        return Ok(hsp);
    };
    // The driver ends the report at a read of a row without letters, and writes a row that ends
    // at the subject block's catch with `caught_hsp` (it reads nothing of the counts' block):
    // no row that comes here reads a row without letters.
    debug_assert_eq!(
        plan.gaps_only_read(ctx),
        None,
        "a read of a row without letters"
    );
    let RowBuffers {
        ds: denseg,
        map,
        query,
        subject,
    } = buffers;
    let denseg = RowBuffers::denseg(denseg);
    set_pair_denseg(denseg, ds);
    let aln = AlnMap::new_in(denseg, &mut *map).map_err(ReadStop::Unsupported)?;
    if spec.has_any(&LENGTH_FIELDS) {
        let (length, gaps, gap_opens) = aln.align_lengths();
        hsp.length = length as usize;
        hsp.gaps = gaps as usize;
        hsp.gap_opens = gap_opens as usize;
    }
    let letters = reads_letters(spec, ctx.no_fetch);
    if letters {
        let row = |row: usize, out: &mut Vec<u8>| -> Result<(), ReadStop> {
            aln.whole_aln_letters(row, sequences, out)
                .map_err(|error| match translation_exception(&error, row, ctx) {
                    Ok(exception) => ReadStop::Stop(Stop::Exception(exception)),
                    Err(stop) => stop,
                })
        };
        row(0, query)?;
        row(1, subject)?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1031-1062
    // (translated: each row swapped where its own strand is minus; not translated: the query as
    // it is, the subject swapped where its strand, or the query's, is minus.) The query's in
    // NCBI's `int`, a subject's at their values (`AlignRow`); a row with a Std-seg interval that
    // runs backwards ends at NCBI's `TSeqPos` stop (`PairDenseg::wrapped`).
    let first_last = |row: usize| {
        let kind = AlignRow::of(row);
        (
            kind.one_based(aln.seq_start(row)),
            kind.one_based(kind.seq_stop(aln.seq_stop(row), ds.wrapped[row])),
        )
    };
    let (q_first, q_last) = first_last(0);
    let (s_first, s_last) = first_last(1);
    let minus = |row: usize| ds.strands[row] == Strand::Minus;
    (hsp.q_start, hsp.q_end) = if ds.translated && minus(0) {
        (q_last, q_first)
    } else {
        (q_first, q_last)
    };
    (hsp.s_start, hsp.s_end) = if minus(1) || (!ds.translated && minus(0)) {
        (s_last, s_first)
    } else {
        (s_first, s_last)
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1070-1093
    // (`SetCounts`' frames: of a translated row `GetFrame` of its start, else the query's 1 and
    // the subject's -1 where it runs down; 1 where no field reads them.)
    (hsp.q_frame, hsp.s_frame) = (1, 1);
    if ds.translated {
        if spec.has_any(&[QueryFrame, Frames]) {
            hsp.q_frame = frame(
                hsp.q_start - 1,
                ds.strands[0],
                ctx.query_length,
                AlignRow::Query,
            );
        }
        if spec.has_any(&[SubjectFrame, Frames]) {
            hsp.s_frame = match ds.strands[1] {
                // `GetFrame` of a minus-strand row reads the length of the subject's Bioseq
                // handle, where an empty one follows a null pointer: no frame, the minus
                // strand's sign alone, at which the row stops (`TabularWriter::row`'s
                // empty-handle stop).
                Strand::Minus if !ctx.subject_found => -1,
                strand => frame(
                    hsp.s_start - 1,
                    strand,
                    ctx.subject_length,
                    AlignRow::Subject,
                ),
            };
        }
    } else if spec.has_any(&[SubjectFrame, Frames]) && hsp.s_start > hsp.s_end {
        hsp.s_frame = -1;
    }
    if letters {
        let (query, subject): (&'r Vec<u8>, &'r Vec<u8>) = (query, subject);
        hsp.rows = Some((query, subject));
    }
    Ok(hsp)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:943-952
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:644-681
/// The Dense-seg of a row as `CAlnVec` reads it: reversed where its first strand is minus
/// (`CDense_seg::Reverse` flips each strand in place without reversing the strands vector, so the
/// reversed Dense-seg's first-segment strands are `ds.strands` flipped): set in `denseg` (a pair
/// of the query and `SeqKey::Subject(0)`, `Denseg::new_pair`), whose vectors the rows reuse.
pub(crate) fn set_pair_denseg(denseg: &mut Denseg, ds: &PairDenseg) {
    denseg.set_pair(
        ds.stored_starts(),
        ds.lens().iter().copied(),
        ds.strands,
        ds.widths,
        ds.first_minus,
    );
}

/// `set_pair_denseg` in a new Dense-seg, for a row that has no `RowBuffers` and for each HSP of
/// blast_formatter's XML reports (`structured`'s `group_hsp`: dropped before the HSP is written).
pub(crate) fn pair_denseg(ds: &PairDenseg) -> Denseg {
    let mut denseg = Denseg::new_pair([SeqKey::Query, SeqKey::Subject(0)]);
    set_pair_denseg(&mut denseg, ds);
    denseg
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:982-986
/// The reads of the letters of the row of the plan `plan` where it reads them (`reads_letters`):
/// `GetSeqString` of each segment of row 0 (the query), then of row 1 (the subject), as
/// `row_hsp`'s `GetWholeAlnSeqString` makes them (`AlnMap::seq_string_reads`), each given to
/// `read` with its row and whether the row is on the plus strand.
pub(crate) fn row_reads<E: From<ReadStop>>(
    plan: &RowPlan,
    ctx: &RowContext<'_>,
    buffers: &mut RowBuffers,
    mut read: impl FnMut(usize, bool, u64, u64) -> Result<(), E>,
) -> Result<(), E> {
    let Some(ds) = plan
        .ds
        .as_ref()
        .filter(|_| reads_letters(ctx.spec, ctx.no_fetch))
    else {
        return Ok(());
    };
    let denseg = RowBuffers::denseg(&mut buffers.ds);
    set_pair_denseg(denseg, ds);
    let aln = AlnMap::new_in(denseg, &mut buffers.map).map_err(ReadStop::Unsupported)?;
    for row in 0..2 {
        let plus = aln.is_positive_strand(row);
        aln.seq_string_reads(row, |from, to| read(row, plus, from, to))?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:756-776, 866-877
/// The row of the plan `plan` that leaves `SetFields` at the subject block's catch
/// (`bioseqs_found` false, `return -1`): the scores and the query block's `qcovhsp`, the rest the
/// values of `x_ResetFields` (no letters read, no counts).
pub(crate) fn caught_hsp<'r>(plan: &RowPlan) -> TabularHsp<'r> {
    let RowScores {
        score,
        bit_score,
        evalue,
        ..
    } = plan.scores;
    TabularHsp {
        evalue,
        bit_score,
        score,
        qcovhsp: plan.qcovhsp,
        ..empty_hsp()
    }
}

/// The values of `x_ResetFields` (0, no rows).
fn empty_hsp<'r>() -> TabularHsp<'r> {
    TabularHsp {
        q_start: 0,
        q_end: 0,
        s_start: 0,
        s_end: 0,
        evalue: 0.0,
        bit_score: 0.0,
        score: 0,
        length: 0,
        gap_opens: 0,
        gaps: 0,
        num_ident: 0,
        engine_ident: 0,
        q_frame: 0,
        s_frame: 0,
        rows: None,
        ops: &[],
        qcovhsp: 0,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:737-747
/// `x_SetQueryCovSeqalign`: the Seq-align's `hsp_percent_coverage` cut to an `int`, else its
/// span of the query (the absolute difference of row 0's `GetSeqStop` and `GetSeqStart`, plus 1)
/// in percent of the query's length, 0.5 added below 99 (`serial::seqalign::query_coverage`): of
/// the Dense-seg `ds`, or the Seq-align's own range (`None`: a Std-seg's or discontinuous
/// segments', `ReadAlign::row_range`, whose exceptions are NCBI's). A value
/// whose cast is undefined (past the `int` range, a query of length 0) is refused.
fn query_coverage_per_hsp(
    align: &ReadAlign<'_>,
    ds: Option<&PairDenseg>,
    query_length: i64,
) -> Result<i32, ReadStop> {
    let value = match align.named_real("hsp_percent_coverage") {
        Some(value) => value,
        None => {
            let (from, to) = match ds {
                Some(ds) => align.seq_range(ds, 0),
                None => align.row_range(0)?,
            };
            let span = (to.wrapping_sub(from) as i32).unsigned_abs() as i64 + 1;
            let query_length = i32::try_from(query_length)
                .ok()
                .filter(|&length| length > 0)
                .ok_or(ReadStop::Unsupported(
                    "a query whose length is 0 or past 2^31",
                ))?;
            let span = i32::try_from(span)
                .map_err(|_| ReadStop::Unsupported("an alignment span past 2^31"))?;
            crate::report::serial::seqalign::query_coverage(0, span, query_length)
        }
    };
    int_of(value)
}

/// `(int)` of a `double` whose value fits (the cast of every other is undefined: refused).
fn int_of(value: f64) -> Result<i32, ReadStop> {
    if value.is_nan() || value <= f64::from(i32::MIN) - 1.0 || value >= 2147483648.0 {
        return Err(ReadStop::Unsupported("a coverage past the int range"));
    }
    Ok(value.trunc() as i32)
}

/// The coverages of each row (`qcovs`, `qcovus`; -1 for `N/A`), by Seq-align.
pub(crate) type SubjectScores = Vec<(i32, i32)>;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:812-821
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:572-660
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:707-735
/// `InsertSubjectScores` over the pruned Seq-aligns `aligns` of a query of length
/// `query_length` (`None`: a query whose Bioseq the scope does not give, whose null Bioseq
/// handle NCBI dereferences where it computes a score: `Stop::NullPointer`), then
/// `x_SetQueryCovSubject` and `x_SetQueryCovUniqSubject` of each row that prints them (`spec`):
/// the coverages that the rows print. `qcovs` is computed where `spec_text`
/// (the format's field list as typed) holds `qcovs`, `qcovus` where it holds `qcovus` and the
/// program is BLASTN (`blastn`), each unless the first Seq-align has its score, and none where
/// the query's length as an `int` is not above 0; per group of adjacent Seq-aligns whose subject
/// ids match, set on the group's first where its covered length (an `int`) is not 0
/// (`report::tabular::coverage_percent`, the search programs' rule). A row's coverage is its
/// Seq-align's score, else `N/A` where its subject's FASTA id is not that of the last row with a
/// score, else that row's. A score is read only where a field prints it, as NCBI reads it.
pub(crate) fn subject_scores(
    aligns: &[ReadAlign<'_>],
    query_length: Option<i64>,
    spec: &TabularSpec,
    spec_text: &[u8],
    blastn: bool,
) -> Result<SubjectScores, ReadStop> {
    let names = ["seq_percent_coverage", "uniq_seq_percent_coverage"];
    let printed = [spec.has(QueryCovSubject), spec.has(QueryCovUniqSubject)];
    if !printed.iter().any(|&kind| kind) {
        return Ok(vec![(-1, -1); aligns.len()]);
    }
    let named = |align: &ReadAlign<'_>, kind: usize| -> Result<Option<i32>, ReadStop> {
        match align.named_int(names[kind])? {
            Some(value) => {
                Ok(Some(i32::try_from(value).map_err(|_| {
                    ReadStop::Unsupported("a coverage past the int range")
                })?))
            }
            None => Ok(None),
        }
    };
    let scores = crate::report::tabular::InsertedScores::of_text(spec_text);
    let mut compute = [scores.qcovs, scores.qcovus && blastn];
    // `InsertSubjectScores` reads both scores of the first Seq-align once it runs.
    if let (true, Some(first)) = (compute.iter().any(|&kind| kind), aligns.first()) {
        let held = [named(first, 0)?.is_some(), named(first, 1)?.is_some()];
        for (flag, held) in compute.iter_mut().zip(held) {
            *flag &= !held;
        }
    }
    // `GetCompleteBioseq` of the query's Bioseq handle, once a score is computed.
    let Some(query_length) = query_length
        .or_else(|| (!compute.iter().any(|&kind| kind) || aligns.is_empty()).then_some(0))
    else {
        return Err(ReadStop::Stop(Stop::NullPointer(
            "qcovs and qcovus of a query location of a local or SRA Seq-id that neither the \
             database nor the subjects hold",
        )));
    };
    // `query_len`, an `int` of the Bioseq's length: the scores are computed above 0 only.
    let query_length = Some(query_length)
        .and_then(|length| i32::try_from(length).ok())
        .filter(|&length| length > 0);
    let mut inserted: Vec<[Option<i32>; 2]> = vec![[None, None]; aligns.len()];
    if let (true, Some(query_length)) = (compute.iter().any(|&kind| kind), query_length) {
        // The groups of the XML hits (`try_hit_ranges`: each Seq-align whose subject id matches
        // the group's first id).
        let groups = crate::report::blast_xml::try_hit_ranges(
            aligns,
            |align| align.seq_id(1).map(Some),
            |&first, &id| Ok(compare(id, first) == Sic::Yes),
        );
        for group in groups {
            let group = group?;
            let left = group.start;
            let group = &aligns[group];
            for kind in 0..2 {
                if !compute[kind] {
                    continue;
                }
                // `GetMasterCoverage` and `GetUniqSeqCoverage` give an `int`, at most the
                // query's length (the `TSeqPos` range of a query gap is empty, range.hpp:158-166).
                let covered = if kind == 0 {
                    master_coverage(group)? as i32
                } else {
                    uniq_seq_coverage(group)? as i32
                };
                if covered > 0 {
                    inserted[left][kind] = Some(crate::report::tabular::coverage_percent(
                        covered as usize,
                        query_length as usize,
                    ));
                }
            }
        }
    }
    // The rows' state (`m_QueryCovSubject`, `m_QueryCovUniqSubject`): `N/A` and -1 at first.
    let mut kept: [(Vec<u8>, i32); 2] = [(b"N/A".to_vec(), -1), (b"N/A".to_vec(), -1)];
    let mut out = Vec::with_capacity(aligns.len());
    let mut fasta = Vec::new();
    for (align, inserted) in aligns.iter().zip(&inserted) {
        fasta.clear();
        crate::seqid::label::fasta(align.seq_id(1)?, &mut fasta);
        for kind in 0..2 {
            if !printed[kind] {
                continue;
            }
            let score = match inserted[kind] {
                Some(value) => Some(value),
                None => named(align, kind)?,
            };
            let state = &mut kept[kind];
            match score {
                Some(value) => *state = (fasta.clone(), value),
                None if state.0 != fasta => *state = (b"N/A".to_vec(), -1),
                None => {}
            }
        }
        out.push((kept[0].1, kept[1].1));
    }
    Ok(out)
}

/// `GetSeqRange` of the query's row (0) of `align` in NCBI's `TSeqPos`: the archive reader reads
/// the query row's positions as NCBI's `Uint4` / `Int4` (`TypedReader::read_integer`) and
/// `seqalign_read` keeps row 0's range in `TSeqPos` (`row_pos`), so the `as u32` is exact.
fn query_row_range(align: &ReadAlign<'_>) -> Result<(u32, u32), ReadStop> {
    let (from, to) = align.row_range(0)?;
    Ok((from as u32, to as u32))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2993
/// `GetMasterCoverage` of the Seq-aligns `group` in their order: their query ranges as the
/// pairwise query cover reads them (`hit_sort::master_range`: a range that ends at 2^32 - 1 and the
/// empty range are of length 0) merged as it merges them (`hit_sort::master_covered_length`).
fn master_coverage(group: &[ReadAlign<'_>]) -> Result<u64, ReadStop> {
    use crate::report::hit_sort::{master_covered_length, master_range};
    let mut ranges = Vec::with_capacity(group.len());
    for align in group {
        // The query's `TSeqPos` positions (`query_row_range`).
        let (from, to) = query_row_range(align)?;
        ranges.push(master_range((u64::from(from), u64::from(to))));
    }
    Ok(master_covered_length(&mut ranges))
}

/// The refusal of qcovus over Std-seg Seq-aligns whose subject ranges overlap in part
/// (`uniq_seq_coverage`).
const QCOVUS_STD: &str =
    "qcovus of Std-seg Seq-aligns of a subject whose subject ranges overlap in part";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1150-1155
/// The refusal of qcovus where a Seq-align after one of Dense-diags, whose subject range overlaps
/// in part, is of other segments (`uniq_seq_coverage`): NCBI's `CException` names its source file.
const QCOVUS_AFTER_DENDIAG: &str = "qcovus of a subject whose first Seq-align is of Dense-diags \
     and a later one, whose subject range overlaps in part, of other segments, where NCBI \
     BLAST+ throws an exception that names its source file";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4838-4896
/// `GetUniqSeqCoverage`: the query letters of the Seq-aligns of one subject, where a part of a
/// Seq-align whose subject letters a Seq-align before it covered does not count (its query
/// positions mapped through the alignment's columns: the Dense-seg as it is, a Dense-diag
/// Seq-align's made by `CreateDensegFromDendiag`, which the first Seq-align's form decides; the
/// first's ranges are read in every form, discontinuous segments too). The ranges are BLASTN's
/// (`algorithm::blastn::tabular`).
pub(crate) fn uniq_seq_coverage(group: &[ReadAlign<'_>]) -> Result<u32, ReadStop> {
    use crate::algorithm::blastn::tabular::{RangeCollection, SeqRange};
    let Some((first, rest)) = group.split_first() else {
        return Ok(0);
    };
    // The subject's ranges in 64 bits (a long subject's positions, as the search's
    // `subject_range`), the query's in NCBI's `TSeqPos` (`query_row_range`).
    let subject_range = |align: &ReadAlign<'_>| -> Result<SeqRange<u64>, ReadStop> {
        let (from, to) = align.row_range(1)?;
        Ok(SeqRange::new(from, to))
    };
    let query_range = |align: &ReadAlign<'_>| -> Result<SeqRange, ReadStop> {
        let (from, to) = query_row_range(align)?;
        Ok(SeqRange::new(from, to).fix_minus_strand())
    };
    let mut subject_ranges = RangeCollection(vec![subject_range(first)?]);
    let mut query_ranges = RangeCollection(vec![query_range(first)?]);
    let mut buffers = MapBuffers::default();
    for align in rest {
        let align_subject = subject_range(align)?;
        let mut parts = RangeCollection(vec![align_subject]);
        for &covered in &subject_ranges.0 {
            parts.subtract(covered);
        }
        if parts.0.is_empty() {
            continue;
        }
        if parts.0[0] == align_subject {
            query_ranges.combine_with(query_range(align)?);
            subject_ranges.combine_with(align_subject);
            continue;
        }
        // The Dense-seg of a Dense-diag Seq-align where the first is one (`CreateDensegFromDendiag`,
        // whose `CException` on another form names no input), else the Seq-align's own
        // (`GetDenseg()`, NCBI's `CInvalidChoiceSelection` on another form).
        match (first.variant(), align.variant()) {
            ("std", _) | (_, "std") => return Err(ReadStop::Unsupported(QCOVUS_STD)),
            ("dendiag", "dendiag") => {}
            ("dendiag", _) => return Err(ReadStop::Unsupported(QCOVUS_AFTER_DENDIAG)),
            (_, "denseg") => {}
            (_, current) => {
                return Err(ReadStop::Stop(Stop::InvalidSelection {
                    module: "NCBI-Seqalign",
                    type_name: "Seq-align.segs",
                    required: "denseg",
                    current,
                }))
            }
        }
        let ds = align.pair_dense_seg()?;
        let denseg = Denseg::pair(
            [SeqKey::Query, SeqKey::Subject(0)],
            ds.stored_starts(),
            ds.lens(),
            ds.strands,
            ds.widths,
            false,
        );
        let map = AlnMap::new_in(&denseg, &mut buffers).map_err(ReadStop::Unsupported)?;
        for part in parts.0 {
            // `SetFrom` and `SetTo` of a `TSignedSeqPos` into the `TSeqPos` range.
            let position = |subject: u64| {
                let aln_pos = map.aln_pos_from_seq_pos_none(1, subject);
                map.seq_pos_from_aln_pos(0, aln_pos as u32) as u32
            };
            let query_part = SeqRange::new(position(part.from), position(part.to()));
            query_ranges.combine_with(query_part.fix_minus_strand());
            subject_ranges.combine_with(part);
        }
    }
    Ok(query_ranges.covered_length())
}

/// The letters of a row's query and subject, plus strand, as their `CSeqVector`s give them in
/// `ncbieaa` or IUPAC (`Sequences` of one row).
pub(crate) struct RowLetters<'a> {
    pub(crate) query: RowSequence<'a>,
    pub(crate) subject: RowSequence<'a>,
    /// The formatter's resolved genetic codes, which translate the rows of width 3.
    pub(crate) codes: RowCodes,
}

/// One row's sequence (`RowLetters`): its letters, the size of its vector and whether it is a protein.
#[derive(Clone, Copy)]
pub(crate) struct RowSequence<'a> {
    pub(crate) letters: RowSource<'a>,
    /// The vector's size: the sequence's length (`GetBioseqLength`), of which a row on the minus
    /// strand reads as `GetSeqString` does (`Sequences::size`, `AlnMap::seq_string`).
    pub(crate) size: u64,
    /// Whether the underlying Bioseq or database sequence is a protein.
    pub(crate) protein: bool,
    /// Whether a letter that a row reads of the sequence can be the gap character `-`, on either
    /// strand: a protein's (a stored gap, a gap residue); a database nucleotide's that holds an
    /// ambiguity run of NCBI4na 0 (`-`, `NucleotideAmbiguity::holds_gap_code`); a Bioseq's whose
    /// data are IUPACna, read as they are (`SeqMap::gap_letters`: a `-`, or a byte that is
    /// not an IUPACna letter, which the minus strand complements to `-`). Otherwise its letters
    /// are those of NCBI4na 1 to 15 (`N` for 0, a gap) and their complements: no `-`
    /// (blast_formatter's `residue_gaps` reads such a row's `-` columns from the map alone).
    pub(crate) gap_letters: bool,
}

/// Where a row's letters come from (`RowSequence`).
#[derive(Clone, Copy)]
pub(crate) enum RowSource<'a> {
    /// Letters held from a position on: a database sequence's (a protein's whole, a nucleotide's
    /// of the row's range, `RowPlan::subject_range`).
    Held(&'a [u8], u64),
    /// A Bioseq of the request, through its sequence map (the letters of the reads that did not
    /// throw, `seq_vector::RowVector`).
    Map(&'a SeqMap<'a>),
}

impl RowSequence<'_> {
    /// A row that reads no letters.
    pub(crate) const NONE: RowSequence<'static> = RowSequence {
        letters: RowSource::Held(&[], 0),
        size: 0,
        protein: false,
        gap_letters: false,
    };
}

impl RowLetters<'_> {
    /// `RowSequence::gap_letters` of row `row` (0 the query, 1 the subject).
    #[inline]
    pub(crate) fn gap_letters(&self, row: usize) -> bool {
        if row == 0 {
            self.query.gap_letters
        } else {
            self.subject.gap_letters
        }
    }
}

impl Sequences for RowLetters<'_> {
    fn is_protein(&self, seq: SeqKey) -> bool {
        self.row(seq).protein
    }
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// `GetSeqString`'s letters (of the range that `seq_string_range` gives of the vector's
    /// `size`, `AlnMap::seq_string`).
    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        let end = to + 1;
        match self.row(seq).letters {
            RowSource::Held(letters, offset) => {
                let (Some(from), Some(end)) = (from.checked_sub(offset), end.checked_sub(offset))
                else {
                    return;
                };
                let end = usize::try_from(end).map_or(letters.len(), |end| end.min(letters.len()));
                if let Some(range) = usize::try_from(from)
                    .ok()
                    .and_then(|from| letters.get(from..end))
                {
                    out.extend_from_slice(range);
                }
            }
            // A sequence map's Bioseq is the request's, its size its `TSeqPos` length: the range
            // (`from < end <= size`) fits it.
            RowSource::Map(map) => {
                if let (Ok(from), Ok(end)) = (u32::try_from(from), u32::try_from(end)) {
                    map.letters(from, end, out);
                }
            }
        }
    }

    fn size(&self, seq: SeqKey) -> Option<u64> {
        Some(self.row(seq).size)
    }

    fn genetic_code(&self, master: bool) -> Option<DisplayCode> {
        self.codes[usize::from(!master)]
    }

    fn label(&self, _seq: SeqKey, _out: &mut Vec<u8>) {}

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<crate::report::query_anchored::Mask>) {}

    // A row of a Seq-align file shows no masks (`masks`), so `fill_loc_list` asks no relation.
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

impl RowLetters<'_> {
    /// The row's sequence of `seq`.
    fn row(&self, seq: SeqKey) -> &RowSequence<'_> {
        match seq {
            SeqKey::Query | SeqKey::Row(_) => &self.query,
            SeqKey::Subject(_) => &self.subject,
        }
    }
}

#[cfg(test)]
#[path = "tabular_seqalign_tests.rs"]
mod tests;
