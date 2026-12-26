//! blast_formatter's pairwise report (`-outfmt 0`, the default) and query-anchored reports
//! (`-outfmt` 1 to 4), with or without `-html`, of one archive object: NCBI's `CBlastFormat` with
//! `PrintProlog`, the prefetch, `PrintOneResultSet` of each query and `PrintEpilog`, written by the
//! search programs' report writers (`report::pairwise`, `report::pairwise::psiblast_round`) from
//! the archive's Seq-aligns as `CDisplaySeqalign` reads them (decision F3-19 of line RG, O1: the
//! writers' `PairwiseHit`, made here from each Seq-align's Dense-seg and the letters of its query
//! and subject). The query-anchored reports read the sequences, their labels and masks
//! (`QueryArchiveSequences`), as the search programs' do.
//!
//! The object's scope is the tabular driver's (`tabular`: the request's queries, the database that
//! the archive names or its `-subject` Bioseqs, a query Bioseq found first as NCBI's scope finds
//! it). The report's statistics are the archive's: the options of the first search object
//! (`formatter_options::FormatterOptions`: the factory defaults of its program with the archive's
//! calls, which the epilog prints), the results' first Karlin-Altschul blocks and search space for
//! every query (`report::pairwise::Ancillary::of_archive`), the subjects as the database holds them
//! now or as the request's Bioseqs. What LOSAT does not show as NCBI does is refused by name before
//! the object's first byte (`Refusal::NotCovered`).

use std::cell::RefCell;
use std::collections::HashMap;
use std::io::{self, Write};
use std::ops::Range;
use std::sync::{Arc, OnceLock};

use anyhow::Result;
use rustc_hash::FxHashSet;

use super::refusals::{Refusal, PAIRWISE_FORMATS};
use super::tabular::{
    database_load, formatter_matrix, load_texts_of, prefetch_object, prefetches, read_bioseq,
    read_bioseq_map, row_keys, BioseqKey, BioseqRecords, LetterCache, LetterEnd, LoadsAt,
    ObjectInputs, QueryEntry, QueryLetters, QueryLookups, ReportSink, ScopeBioseqs, ScopeInputs,
    SubjectRead, SubjectSource, Subjects, TitlesRead,
};
use super::PROGRAM;
use crate::algorithm::common::database::{
    check_pairwise_parsed, check_reported_title, check_shown_protein_title, pairwise_database,
    pairwise_database_masked, prefetch_warning_of, refuse_described_lines,
    refuse_described_records, subject_read_texts, ReportedHeader, RowLookups, TitleReads,
};
use crate::blastinput::app::ReportFormat;
use crate::common::{GapEditOp, Hit};
use crate::config::ScoringMatrix;
use crate::core::subject_pos::{AlignRow, WidePositions};
use crate::report::archive::read::options::EProgram;
use crate::report::archive::read::queries::seq_vector::SeqMap;
use crate::report::archive::read::request::Request;
use crate::report::archive::read::results::{MaskRange, Results};
use crate::report::archive::read::Stop;
use crate::report::db_subject::{HitLoad, HitLoads, ParsedSubject};
use crate::report::defline::SourceTaxname;
use crate::report::hit_sort::ReportSort;
use crate::report::ostream::{ReportWrite, Site};
use crate::report::pairwise::psiblast_round::{
    write_psiblast_epilog, write_psiblast_round_report, ReportRound,
};
use crate::report::pairwise::{
    blastp_section_frees, blastx_archive_section_frees, blastx_section_hsps, empty_rows_stop,
    refuse_other_row_section, scan_mode_definition_bytes, section_aborts, section_merge_stop,
    subject_joins, tblastn_section_hsps, tblastx_section_hsps, write_blastn_pairwise_prolog,
    write_blastn_pairwise_report, write_blastp_epilog, write_blastp_pairwise_prolog,
    write_blastp_pairwise_window, write_blastx_epilog, write_blastx_pairwise_report,
    write_blastx_prolog, write_tblastn_pairwise_prolog, write_tblastn_pairwise_report,
    write_tblastx_pairwise_prolog, write_tblastx_pairwise_report, Ancillary, BlastnIntro,
    BlastnPairwiseQuery, BlastnPairwiseReport, BlastpPairwiseQuery, BlastpPairwiseReport,
    BlastxPairwiseOptions, PairwiseConfig, PairwiseDatabase, PairwiseEdge, PairwiseHit,
    PairwiseView, ReportRows, SumN, TblastxPairwiseQuery, TblastxPairwiseReport, UnreadableQuery,
};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers, TranslateNaToAa};
use crate::report::query_anchored::{
    fill_seqid, pair_plus, AddFlags, Denseg, Mask, MergeStop, ReportSequences, SeqKey,
};
use crate::report::query_warnings::QueryWarnings;
use crate::report::row_letters::{row_text, ColumnRuns};
use crate::report::serial::seqalign::{Segments, Strand};
use crate::report::serial::seqalign_read::{
    iter_set, AlnScores, PairDenseg, ReadAlign, ReadStop, TableValues,
};
use crate::report::tabular_seqalign::{row_extent, GeneticCodes, RowLetters};
use crate::seqdb::{RebuildDna, SeqType};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::id_scope::Finds;
use crate::seqid::ParsedSeqId;
use crate::stats::tables::KarlinParams;

/// The programs whose Seq-aligns the pairwise and query-anchored formats, the structured formats
/// (`structured.rs`) and the organism report (`organism.rs`) write: those of one Dense-seg or
/// Dense-diag per HSP (blastn's tasks, blastp, PSI-BLAST, DELTA-BLAST, PHI-BLAST of a protein
/// query, RPS-BLAST) and the translated programs of Std-segs (`Translated`).
pub(super) fn covered_program(program: EProgram) -> bool {
    Translated::of(program).is_some() || denseg_program(program)
}

/// What the refusal of a program that `covered_program` does not take names.
pub(super) const UNCOVERED_PROGRAM: &str = "a program other than blastn, blastp, blastx, tblastn, \
     tblastx, psiblast, deltablast, PHI-BLAST of a protein query, rpsblast and rpstblastn";

/// The programs of one Dense-seg or Dense-diag per HSP (blastn's tasks, blastp, PSI-BLAST,
/// DELTA-BLAST, PHI-BLAST of a protein query, RPS-BLAST).
fn denseg_program(program: EProgram) -> bool {
    matches!(
        program,
        EProgram::Blastn
            | EProgram::Megablast
            | EProgram::DiscMegablast
            | EProgram::Blastp
            | EProgram::PsiBlast
            | EProgram::DeltaBlast
            | EProgram::PhiBlastp
            | EProgram::RpsBlast
    )
}

/// A translated program of an archive, by the search's writer that shows its HSPs: BLASTX's
/// (`write_blastx_pairwise_report`, also RPSTBLASTN's), TBLASTN's (`write_tblastn_pairwise_report`,
/// also PSI-TBLASTN's) and TBLASTX's (`write_tblastx_pairwise_report`). Its Seq-aligns are
/// Std-segs, read as the Dense-seg of `ReadAlign::dense_seg` (translated rows of width 3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Translated {
    Blastx,
    Tblastn,
    Tblastx,
}

impl Translated {
    fn of(program: EProgram) -> Option<Self> {
        match program {
            EProgram::Blastx | EProgram::RpsTblastn => Some(Translated::Blastx),
            EProgram::Tblastn | EProgram::PsiTblastn => Some(Translated::Tblastn),
            EProgram::Tblastx => Some(Translated::Tblastx),
            _ => None,
        }
    }

    /// The widths of the rows of the program's HSPs (`PairDenseg::widths`): 3 on a translated
    /// row (BLASTX's query, TBLASTN's subject, both of TBLASTX's), 1 on a protein's.
    fn widths(self) -> [u32; 2] {
        match self {
            Translated::Blastx => [3, 1],
            Translated::Tblastn => [1, 3],
            Translated::Tblastx => [3, 3],
        }
    }
}

/// The refusal of a form that the pairwise format does not write yet.
fn refused(what: &str) -> anyhow::Error {
    super::tabular::refused_in(PAIRWISE_FORMATS, what)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4092-4095
/// Refuses a subject Bioseq shown as a record, of a protein (`protein`), whose generated title
/// (`titles`, `tabular::bioseq_titles`) is one of punctuation that NCBI's `x_CleanAndCompress`
/// reads past the end of (NCBI BLAST+ 2.17.0 crashes in outfmt 0).
pub(crate) fn check_bioseq_record_title(
    titles: &crate::report::defline::BioseqTitles,
    protein: bool,
) -> Result<()> {
    if protein && titles.reads_past_end() {
        return Err(refused(concat!(
            "a subject Bioseq with a title ",
            crate::report::defline::punctuation_title!("NCBI BLAST+ 2.17.0 crashes in outfmt 0"),
        )));
    }
    Ok(())
}

/// The end of a read of a sequence's letters (`LetterEnd`): NCBI's exception is refused, as the
/// alignment display reads the letters after the report's first bytes.
fn unread_letters(end: LetterEnd) -> anyhow::Error {
    match end {
        LetterEnd::Refusal(error) => error,
        LetterEnd::Exception(_) => letters_refusal(),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// The sequence map of a query Bioseq of the request whose letters the alignments read
/// (`read_bioseq_map`: the map made, then its letters read), or none where every read of a letter
/// throws (`SeqMap::reads_no_letter`, asked of the map made again only after a read threw:
/// psiblast's PSSM query of the molecule `other`): NCBI's display catches that throw at each
/// alignment, which shows none of the query's letters (`report::pairwise::UnreadableQuery`).
/// Only a Bioseq that is not a protein, in a report of untranslated protein rows (`protein_rows`:
/// the writer of `object_rows` is BLASTP's, whose `write_blastp_subject_part` writes the line of
/// each alignment and whose query-anchored merge reads the query as not a protein,
/// `Hsps::set_query_unreadable`), as psiblast's archive of that query is. Another read's end is
/// given back (`LetterEnd`), as is that of a protein Bioseq or of another report's query (no
/// NCBI BLAST+ search writes one: its tblastn archive of the PSSM fails): a throw there is one
/// that the display reads as any other sequence's (`LettersCheck::Throws`).
fn read_query_bioseq<'r>(
    bioseq: crate::report::archive::read::request::Bioseq<'r>,
    protein_rows: bool,
) -> std::result::Result<Option<SeqMap<'r>>, LetterEnd> {
    match read_bioseq_map(bioseq, "a query Bioseq") {
        Ok(map) => Ok(Some(map)),
        Err(LetterEnd::Exception(_))
            if protein_rows
                && SeqMap::of(bioseq)
                    .is_ok_and(|map| !map.is_protein() && map.reads_no_letter()) =>
        {
            Ok(None)
        }
        Err(end) => Err(end),
    }
}

/// What the check of a sequence's letters before the object's first byte finds
/// (`validate_object_hits`' `check_read`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LettersCheck {
    /// Every letter reads (`read_bioseq_map`), or the sequence is a query location's database
    /// sequence or a location that no place holds.
    Whole,
    /// A read throws NCBI's exception (`LetterEnd::Exception`): outfmt 0's per-HSP `catch` takes
    /// it where the HSP's own reads throw (`rows_unread`), a query-anchored section's groups are
    /// read as their display reads them (`section_unread_groups`), and it is refused otherwise.
    Throws,
    /// A query Bioseq whose every read throws in a report of untranslated protein rows
    /// (`read_query_bioseq`: psiblast's PSSM query of the molecule `other`), whose alignments
    /// NCBI's display shows without letters (`PairwiseConfig::unreadable_query`).
    UnreadableQuery,
}

/// The refusal of a read of a sequence's letters that throws NCBI's exception (`unread_letters`).
fn letters_refusal() -> anyhow::Error {
    refused("a sequence whose letters NCBI BLAST+'s alignment display cannot read")
}

/// Where `PrintOneResultSet` throws for a query whose Seq-id NCBI's scope does not resolve.
const UNRESOLVED_QUERY_SITE: crate::ncbi_exception::ThrowSite = crate::ncbi_exception::ThrowSite {
    file: "src/algo/blast/format/blast_format.cpp",
    line: 1485,
    kind: "CException::eUnknown",
    function: Some("BLASTFORMAT::ncbi::CBlastFormat::PrintOneResultSet"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
/// The message of `PrintOneResultSet` for the block's query `query`, a location that no place
/// holds (`QueryEntry::unresolved`): the FASTA label of its Seq-id (`AsFastaString`). NCBI posts
/// it as an error, then throws it.
fn unresolved_message(query: &QueryEntry<'_>) -> Vec<u8> {
    let mut message = b"Failed to resolve SeqId: ".to_vec();
    if let Some(id) = query.located_ids().first() {
        crate::seqid::label::fasta(id, &mut message);
    }
    message
}

/// The exception of `PrintOneResultSet` for the block's query `query` that NCBI's scope does not
/// resolve (`unresolved_message`), which ends the report before the block's first byte.
fn unresolved_block(query: &QueryEntry<'_>) -> anyhow::Error {
    let exception =
        crate::ncbi_exception::NcbiException::new(UNRESOLVED_QUERY_SITE, unresolved_message(query));
    crate::cli::NativeError::exception(&exception).into()
}

/// A stop of a Seq-align's read as the run's error: NCBI's where it stops there, else the
/// refusal of the form.
fn read_stop(stop: ReadStop) -> anyhow::Error {
    match stop {
        ReadStop::Stop(stop) => super::archive::stop_error(stop),
        ReadStop::Unsupported(what) => refused(what),
    }
}

/// What the pairwise report reads of the run besides the object (`ObjectInputs`).
pub(super) struct PairwiseInputs<'a> {
    /// The formatting options of the object (`-num_descriptions`, `-num_alignments`,
    /// `-line_length`, `-sorthits`, `-sorthsps`, `-show_gis`, `-html`).
    pub(super) formatting: &'a super::formatting::Formatting,
    /// The masks of each query as `GetResultSet` assigns them (`Results::masks`).
    pub(super) masks: &'a [Vec<MaskRange<'a>>],
}

/// Checks during the plan pass whether any query mask that the report shows, or that a Seq-align's
/// query row shows, places otherwise than `query_masks` and the rows' pairs place it, avoiding a
/// separate pass over the query's alignments. A mask whose Seq-id matches neither the query's first
/// Seq-align id nor the alignment's query row is never shown, whatever subject row it matches: a
/// row shows only the masks of its own Seq-id (`MaskIdCheck::visit`).
struct MaskIdCheck<'a> {
    mask_ids: Vec<&'a ParsedSeqId>,
    last: Option<((&'a ParsedSeqId, &'a ParsedSeqId), &'a ParsedSeqId)>,
    mismatch: bool,
}

impl<'a> MaskIdCheck<'a> {
    fn new(list: Option<&[MaskRange<'a>]>, has_aligns: bool) -> Self {
        let mut mask_ids = Vec::new();
        if has_aligns {
            if let Some(list) = list {
                for mask in list {
                    if !mask_ids.contains(&mask.id) {
                        mask_ids.push(mask.id);
                    }
                }
            }
        }
        Self {
            mask_ids,
            last: None,
            mismatch: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1244-1251
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2485-2510
    /// Notes the alignment of rows `row_ids` (query, subject) of the query whose first Seq-align
    /// id is `first_query_id`, against the subject whose first Seq-align id is `run_id`.
    /// NCBI puts the query's masks in the query row's list, each through the first row whose
    /// Seq-id matches its own (`x_FillLocList`), and the query row shows only those whose Seq-id
    /// matches the row's. `query_masks` shows the masks whose Seq-id matches `first_query_id`
    /// (kept), through the subject row where the pair's ids match (`RowPairs`). That is NCBI's
    /// placement unless a mask's Seq-id matches the alignment's query row otherwise than
    /// `first_query_id`, or a kept mask's matches the subject row otherwise than
    /// `first_query_id` matches `run_id`: a mismatch. A mask that neither id matches is shown on
    /// no row, whichever subject row it matches (a two-query search of which only the second is
    /// masked: its masks come to the first query's block, line RG-KB item 12f).
    #[inline]
    fn visit(
        &mut self,
        first_query_id: &'a ParsedSeqId,
        row_ids: (&'a ParsedSeqId, &'a ParsedSeqId),
        run_id: &'a ParsedSeqId,
    ) {
        if self.mask_ids.is_empty() || self.mismatch {
            return;
        }
        if self.last == Some((row_ids, run_id)) {
            return;
        }
        self.last = Some((row_ids, run_id));
        let pair_matches = crate::seqid::relation::matches(first_query_id, run_id);
        for &mask_id in &self.mask_ids {
            let kept = crate::seqid::relation::matches(mask_id, first_query_id);
            if crate::seqid::relation::matches(mask_id, row_ids.0) != kept
                || (kept && crate::seqid::relation::matches(mask_id, row_ids.1) != pair_matches)
            {
                self.mismatch = true;
                return;
            }
        }
    }
}

/// One query's Seq-aligns as the report reads them, and its per-query subject runs
/// (`CDisplaySeqalign`'s and `CShowBlastDefline`'s grouping, showalign.cpp:1972-1975): each entry
/// of `runs` is the source index (`Subjects::sources`) for that query-local subject index `s_idx`.
/// `aligns` holds each 32-byte `ReadAlign` resolved once in the plan pass and `align_s_idx` holds
/// its query-local `s_idx`.
/// `query_id` is the Seq-id of the query's masks (a query location's own id, else the query's
/// Seq-id in its first Seq-align), each entry of `run_ids` the subject's in the first Seq-align of
/// that run and each of `row_ids` a row's query id in the first Seq-align of that row's query: the
/// rows' Seq-ids, which `x_FillLocList` compares with the masks' (`query_masks`, `row_pairs`,
/// `ReportSequences::subject_seq_id`, `ReportSequences::row_seq_id`).
/// Past the first `hits` entries (one per run, the hit ranks), `runs` and `run_ids` hold the
/// Bioseqs shown in a run's hit that are not its first Seq-align's (`joined_aligns`, parts of
/// discontinuous segments): each is its own subject in its own row, as the search's `-subject`
/// records are (`db_subject::joins_in_hit`), joined in the run's hit (`subject_hits`).
struct PlannedQuery<'a> {
    aligns: Vec<ReadAlign<'a>>,
    align_s_idx: Vec<u32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1556
    /// Without a sort, the Seq-aligns that NCBI's alignment display takes under `-num_alignments`
    /// (`aligns[..shown_end]`): those of `PruneSeqalign`'s walk (`Prune`), which counts the
    /// subjects (a Disc-seg one) and stops before the first other Seq-align past
    /// `-num_alignments` of them.
    shown_end: usize,
    /// The end of the run inside which NCBI's alignment display ends (`shown_end` after a Disc-seg
    /// that the count passes, before a Seq-align of the Disc-seg's run), else `shown_end`:
    /// `display_aligns` passes over `aligns[shown_end..cut_end]`, which no part of the report
    /// reads (the description table takes the row of a run that holds a Disc-seg from its first
    /// Seq-align's scores, or ends the report there: `table_end`).
    cut_end: usize,
    /// Without a sort in the query-anchored formats, the hits of NCBI's alignment display
    /// (`shown_runs`; a run that it ends inside counts): the writer's cut (`num_alignments`) and
    /// the hits whose rows its mix joins (`hits_of_one_subject`). `None` in the pairwise format
    /// and under a sort, where no Disc-seg reaches the display and the cut is `-num_alignments`
    /// (the hits that the mix joins are then the sorted order's, `sorted_shown_hits`).
    display_hits: Option<usize>,
    runs: Vec<u32>,
    /// The query of each Seq-align (`ScopeBioseqs::row_query`, an index of `QueryLookups::entry`),
    /// whose letters its alignment shows; the block's own for an archive of query Bioseqs.
    rows: Vec<usize>,
    /// The query's index and its block's query (`QueryLookups::block_query`).
    q: usize,
    block: usize,
    /// Each run's subject is the block query's own sequence (`ReportSequences::subject_is_query`).
    self_runs: Vec<bool>,
    /// The sequence of each HSP's query row (`display_aligns`) as `CAlnMix` tells it apart
    /// (`ReportSequences::hsp_query`): the block's query, a subject's (its run), or another.
    hsp_queries: Vec<SeqKey>,
    /// The runs (hits) among `runs`.
    hits: usize,
    /// The Seq-aligns (index in `aligns`) of a `-subject` Bioseq other than their run's first
    /// Seq-align's, with that Bioseq's subject (`runs[hits + at]`), in their order.
    joined_aligns: Vec<(usize, usize)>,
    /// The run (hit) that shows each sequence past the hits (`runs[hits + at]`): that of its
    /// Seq-aligns, or of the Seq-align whose parts show it (`parts`).
    joined_runs: Vec<u32>,
    /// The parts of the Seq-aligns of discontinuous segments that only the query-anchored
    /// alignment display reads, in their order (`plan_disc_parts`), which the display shows in
    /// place of their Seq-aligns (`display_aligns`); none for most queries.
    parts: Vec<DiscPart<'a>>,
    /// Whether the subjects' ids do not give the hits, which are then the runs alone
    /// (`subject_hits`): a hit shows the Seq-aligns of other Bioseqs (`joined_runs`: `-subject`
    /// Bioseqs, parts of discontinuous segments), or one Bioseq is in several hits (`bioseq_in_hits`,
    /// `refuse_bioseq_in_hits`). A Seq-align whose id does not match the one before opens a hit,
    /// whether or not its Bioseq is that of an earlier hit (NCBI BLAST+ 2.17.0 lists `LOCN record
    /// 0` twice for the ids `gb||LOCN` and `gb|AB000001.1|LOCN` of one Bioseq, review 3 S1 of line
    /// DBID s7wk-a11).
    hits_by_runs: bool,
    /// The first Std-seg Seq-align, past the description table and among the alignments shown,
    /// that NCBI cannot convert to a Dense-seg (`CreateDensegFromStdseg`), by its index in
    /// `aligns`, and its exception: the alignment display throws it there, and the Seq-aligns
    /// from it on are never converted (`PairwiseEdge::unconverted`). Boxed: few queries have one,
    /// and the plan of every query of the object is held at once, so each holds one pointer
    /// rather than an exception's bytes.
    end: Option<Box<(usize, crate::ncbi_exception::NcbiException)>>,
    /// The first subject (`s_idx`) whose Seq-aligns no part of the report reads (past both
    /// `-num_descriptions` and `-num_alignments`; in the query-anchored formats without a sort,
    /// past `-num_descriptions` and the hits of NCBI's alignment display, `display_hits`): a
    /// Seq-align of those that does not convert is never converted (`PairwiseEdge::unconverted`),
    /// where it is read otherwise.
    unread_from: usize,
    /// The Seq-aligns that the report never converts where a Std-seg's ranges or conversion do not
    /// read (`Placeholders`). Under `-sorthits` or `-sorthsps` those of `sorted_conversions`, with
    /// their values for the sorts, which their placeholders carry so that the writer's sort puts
    /// them where NCBI's puts the Seq-aligns; `end` then names the first of them that the
    /// alignment display reaches, and the Seq-aligns past it in input order are not all
    /// placeholders. Without a sort those past NCBI's alignment display (`shown_end`, which can
    /// end inside or before a run under `-num_alignments`) of a run whose segments the
    /// description table does not read (`display_end`), where there is no `end`: none is set
    /// after them, and `display_end` is not asked after one.
    placeholders: Placeholders,
    query_id: Option<&'a ParsedSeqId>,
    run_ids: Vec<&'a ParsedSeqId>,
    /// Whether a run's subject id can `Match` one of an earlier run (`MatchingRuns`): the writer's
    /// headings then compare the HSPs' Seq-align ids (`seq_align_ids`).
    ids_shared: bool,
    /// Whether a Seq-align's subject id is another text than the Seq-align's before it in its run
    /// (`lcl|AB` after `lcl|ab`). NCBI's lines in place of the alignments then name the
    /// Seq-aligns' own ids (`seq_align_ids`, `report::pairwise::AlignIds`), as where a run's first
    /// id is another text than its subject's parsed id (`runs_differ`).
    ids_differ: bool,
    /// Whether `table_steps` held and `table_end` was deferred because the query had neither
    /// discontinuous segments nor an `end` (`validate_object_hits` reads every Seq-align's
    /// segments and scores, the first of each run that the table reads with its scores,
    /// `ReadAlign::table_checked_scores`; any stop or error replays `table_end`).
    table_unchecked: bool,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
    /// Under a sort, whether the plan did not ask `sorted_conversions` (no Seq-align of the query
    /// fails a read that the plan finds) and so has not read the Seq-aligns' scores
    /// (`GetAlnScores`), which the sort and its table read there and the alignment display skips
    /// on: `check_deferred` reads them before any later stop or error takes effect, and
    /// `validate_object_hits`, which reads each, fails on one that stops.
    sort_unchecked: bool,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
    /// Without a sort, the runs (`s_idx` below it) whose row the description table takes from
    /// the scores of their first Seq-align where those give it an `hspNum` (`TableValues`, read
    /// by `build_query_hits`): `-num_descriptions` where the table runs, else 0.
    table_rows: usize,
    /// Under `-sorthits` or `-sorthsps` above 0, whether the description table runs (the
    /// Seq-align that the sort puts first is not `type global`, `front_global`): any
    /// Seq-align may come first in its subject's after the sort, so each is read with the table's
    /// scores (`build_query_hits`, `validate_object_hits`; one whose `seq_` scores do not read is
    /// the sort's, `TableSink::unread`).
    sorted_table: bool,
    /// Whether the query's first Seq-align (after the sort, `front_global`) is `type
    /// global` (`PairwiseConfig::global`).
    global: bool,
    /// Under `-sorthits 3`, which compares the hits by the `seq_evalue` and `seq_percent_identity`
    /// of their first Seq-aligns, those of each Seq-align that carries them (not -1), by its
    /// index: the writer's sort takes them (`PairwiseConfig::seq_scores`, `build_query_hits`).
    /// Read once, in the plan's check of the sort's reads (`sorted_unread_table`); else none.
    seq_scores: Vec<(u32, [f64; 2])>,
    /// With `sorted_table`, the reads of the sort that fail (`SortFailures`, `sorted_conversions`'),
    /// where there is one: for the sort's order where a Seq-align's `seq_` scores do not read
    /// (`sorted_unread_refusal`).
    sort_failures: Option<Box<SortFailures>>,
    /// `subjects.sources.len()` before this query was planned, for truncating on a deferred stop.
    sources_before: usize,
    row_ids: HashMap<usize, &'a ParsedSeqId>,
    mask_mismatch: bool,
}

impl<'a> PlannedQuery<'a> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1125-1147
    /// The HSPs of the query's alignment display in its order (`ExtractSeqalignSetFromDiscSegs`):
    /// each Seq-align, or in place of one of discontinuous segments that only the query-anchored
    /// display reads its parts (`parts`), but none of `aligns[shown_end..cut_end]` (the rest of
    /// a run that the display ends inside, which no part of the report reads: `cut_end`; the
    /// writer's cut, `num_alignments`, then ends inside that hit, as NCBI's display does). The one
    /// producer of the HSPs that the writer shows
    /// (`build_query_hits`, one hit of each) and of the reads by HSP index (`pairwise_reads`,
    /// `shared_seq_align_ids`, `hsp_queries`); the description table, the sorts and the plan's
    /// checks read the Seq-aligns (`aligns`).
    fn display_aligns(&self) -> DisplayAligns<'_, 'a> {
        DisplayAligns {
            pq: self,
            at: 0,
            part: 0,
        }
    }

    /// The inputs of the query's sort (`sorted_order`): its Seq-aligns and runs, the reads of the
    /// sort that fail where the plan keeps them (`sort_failures`, with the description table),
    /// else `no_failures`, the sort and whether the program is TBLASTX (`tblastx`).
    fn sort_inputs<'s>(
        &'s self,
        no_failures: &'s SortFailures,
        (sort, tblastx): (ReportSort, bool),
    ) -> SortInputs<'s, 'a> {
        SortInputs {
            aligns: &self.aligns,
            s_idxs: &self.align_s_idx,
            failed: self.sort_failures.as_deref().unwrap_or(no_failures),
            sort,
            tblastx,
        }
    }
}

impl PlannedQuery<'_> {
    /// The subject of the Seq-align `i` (the row whose letters and Seq-id its HSP shows): its
    /// run's, or the `-subject` Bioseq shown in that run's hit whose Seq-align it is
    /// (`joined_aligns`).
    fn subject_of(&self, i: usize) -> u32 {
        match self
            .joined_aligns
            .binary_search_by_key(&i, |&(align, _)| align)
        {
            Ok(found) => u32::try_from(self.hits + self.joined_aligns[found].1).unwrap_or(u32::MAX),
            Err(_) => self.align_s_idx[i],
        }
    }

    /// The Seq-align ids that the writer compares (`PairwiseConfig::seq_align_ids`) where a
    /// run's id can `Match` one of an earlier run (`ids_shared`), the report sorts (`sorts`: the
    /// writer reads its hits again by them, `x_pairwise_par::hit_continues`), or NCBI's lines in
    /// place of the alignments name one that is another text than its subject's (`ids_differ`,
    /// `runs_differ` of the runs' subjects as the report shows them, `parsed`), else none: each
    /// stretch of equal ids once, by the index of its first HSP in the query's hits
    /// (`build_query_hits` makes one hit of each of `display_aligns`, in order).
    /// (Most queries share no ids: their call leaves `out` empty, inlined.)
    #[inline(always)]
    fn seq_align_ids(
        &self,
        sorts: bool,
        parsed: &[Option<Arc<ParsedSubject>>],
        out: &mut Vec<(u32, ParsedSeqId)>,
    ) {
        if !(self.ids_shared || sorts || self.ids_differ || self.runs_differ(parsed)) {
            if !out.is_empty() {
                out.clear();
            }
            return;
        }
        self.shared_seq_align_ids(out);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
    /// Whether the first Seq-align id of a run is another text than the parsed id of the run's
    /// subject (`parsed`, by run: `subjects_parsed`): a database sequence with parsed Seq-ids
    /// found by another of its ids (`gi|900011` of one parsed as `gb|AB000011.1|`), a `-subject`
    /// or query Bioseq found by another id than its best one (`ref|NM_000001.1|` of a Bioseq
    /// parsed as `gb|AB000001.1|`), whose lines in place of the alignments NCBI names by each
    /// Seq-align's own id, not by the subject's. A database sequence without parsed Seq-ids has
    /// no parsed subject here: its only id is `gnl|BL_ORD_ID|<oid>`, which the line already
    /// names. One compare per run; the later Seq-aligns of a run are `ids_differ`'s.
    fn runs_differ(&self, parsed: &[Option<Arc<ParsedSubject>>]) -> bool {
        self.run_ids.iter().zip(parsed).any(|(&id, subject)| {
            subject
                .as_deref()
                .is_some_and(|subject| subject.alignment_id() != id)
        })
    }

    fn shared_seq_align_ids(&self, out: &mut Vec<(u32, ParsedSeqId)>) {
        seq_align_ids_of(self.display_aligns().map(DisplayAlign::align), out);
    }

    /// The parsed Seq-ids of each subject of the query (`runs`, from `shown`, each run's as its
    /// first Seq-align's id shows it: `run_parsed`), by which the writers join following
    /// subjects in one hit (`db_subject::rank_joins_in_hit`) where the plan gives no hits
    /// (`subject_hits`).
    fn subjects_parsed<'s>(
        &'s self,
        shown: &'s [SourceShown],
    ) -> impl Iterator<Item = Option<Arc<ParsedSubject>>> + 's {
        self.runs
            .iter()
            .zip(&self.run_ids)
            .map(move |(&source, id)| run_parsed(&shown[source as usize], id))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1765
    /// The hit of each subject of the query (`runs`: a run's own, a Bioseq past the hits that of
    /// the run that shows it, `joined_runs`) where a hit shows the Seq-aligns of other Bioseqs
    /// (`-subject` Bioseqs of the hit's matching ids, parts of discontinuous segments of other
    /// Bioseqs) or one Bioseq is the subject of several hits (`hits_by_runs`); none elsewhere.
    /// NCBI joins each Seq-align to the hit of the one before where their own Seq-ids match,
    /// which the subjects' parsed ids do not decide (a Bioseq found by several ids, such as the
    /// Bioseq of `gb|X.3|` after `gb|X.2|`'s, one hit; a database sequence without parsed
    /// Seq-ids): the writers join the subjects of one hit and show each other than the hit's in
    /// its own row (`PairwiseConfig::subject_hits`, `pairwise::subject_joins`).
    fn subject_hits(&self) -> impl Iterator<Item = u32> + '_ {
        let runs = if self.hits_by_runs {
            self.runs.len()
        } else {
            0
        };
        (0..runs).map(|at| match at.checked_sub(self.hits) {
            None => u32::try_from(at).unwrap_or(u32::MAX),
            Some(joined) => self
                .joined_runs
                .get(joined)
                .copied()
                .unwrap_or_else(|| u32::try_from(at).unwrap_or(u32::MAX)),
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1561
    /// The `-num_alignments` `num_alignments` of the query's writer (`QueryGroup::aligned`): in
    /// the query-anchored formats without a sort the hits of NCBI's alignment display
    /// (`display_hits`), which shows every Seq-align of its pruned set and no other (no count of
    /// its own): fewer than `num_alignments` where a Disc-seg counts a subject of an earlier run,
    /// more where the count passes Disc-segs past them. Else `num_alignments`.
    fn num_alignments(&self, num_alignments: usize) -> usize {
        self.display_hits.unwrap_or(num_alignments)
    }

    /// Whether the query's report in `view` reads none of its letters: its display throws at its
    /// first Seq-align that does not convert (`end`, the last query of the plan) before it reads
    /// any (`PairwiseView::ends_before_letters`, the rule of the BLASTX writer's free check too).
    /// Asked by the check before the object's first byte (`validate_object_hits`) and by the
    /// writer (`QueryArchiveSequences::new`).
    fn reads_no_letters(&self, view: PairwiseView) -> bool {
        view.ends_before_letters(self.end.is_some())
    }

    /// Whether the report never converts the Seq-align `i` of the query (`placeholders`, else
    /// `end` without a sort), and the values that its placeholder carries. A Seq-align of
    /// discontinuous segments past NCBI's alignment display (`shown_end`) is never converted: the
    /// display does not reach it, and the description table reads its scores alone where it reads
    /// it (`table_end`: its other reads end the report there).
    fn never_converted(&self, i: usize) -> Option<Option<&SortValues>> {
        if i >= self.shown_end && self.aligns[i].variant() == "disc" {
            return Some(None);
        }
        if !self.placeholders.is_empty() {
            return self
                .placeholders
                .binary_search_by_key(&i, |(at, _)| *at)
                .ok()
                .map(|found| self.placeholders[found].1.as_ref());
        }
        self.end
            .as_deref()
            .is_some_and(|(end, _)| i >= *end)
            .then_some(None)
    }

    /// The pairs of the rows `hits` of query `q` whose rows' Seq-ids match
    /// (`seqid::relation::RowPairs`), whose query masks `x_FillLocList` may place through the
    /// subject's row (`set_row_masks`); none asked for a query without masks.
    fn row_pairs(
        &self,
        q: usize,
        hits: &[PairwiseHit],
        masked: bool,
    ) -> crate::seqid::relation::RowPairs {
        use crate::report::seqid::SeqId;
        match self.query_id {
            Some(query_id) if masked => crate::seqid::relation::RowPairs::of(
                hits.iter().map(|hit| (q as u32, hit.hit.s_idx)),
                |_| SeqId::Db(query_id),
                |s_idx| SeqId::Db(self.run_ids[s_idx as usize]),
            ),
            _ => Default::default(),
        }
    }
}

/// The `-subject` Bioseqs shown in a run's hit of one query that are not its first Seq-align's
/// (their ids match): the run, the source and the first Seq-align's id of each (`joined`), and
/// their Seq-aligns with the index of their Bioseq in `joined` (`PlannedQuery::joined_aligns`).
#[derive(Default)]
struct JoinedBioseqs<'a> {
    joined: Vec<(usize, u32, &'a ParsedSeqId)>,
    aligns: Vec<(usize, usize)>,
}

impl<'a> JoinedBioseqs<'a> {
    /// Notes the Seq-align `align` (subject id `id`) as one of the `-subject` Bioseq `source`
    /// shown in the hit of the run `run`, and gives that Bioseq's id in its first Seq-align.
    fn note(
        &mut self,
        run: usize,
        source: u32,
        id: &'a ParsedSeqId,
        align: usize,
    ) -> &'a ParsedSeqId {
        let (at, first_id) = self.note_bioseq(run, source, id);
        self.aligns.push((align, at));
        first_id
    }

    /// Notes the sequence `source` (subject id `id`) as shown in the hit of the run `run`
    /// besides the run's own (a `-subject` Bioseq, or any sequence of a part of discontinuous
    /// segments, `plan_disc_parts`), and gives its place among the sequences noted and its id
    /// where it was noted first.
    fn note_bioseq(
        &mut self,
        run: usize,
        source: u32,
        id: &'a ParsedSeqId,
    ) -> (usize, &'a ParsedSeqId) {
        let at = match self
            .joined
            .iter()
            .rposition(|&(r, s, _)| r == run && s == source)
        {
            Some(at) => at,
            None => {
                self.joined.push((run, source, id));
                self.joined.len() - 1
            }
        };
        (at, self.joined[at].2)
    }

    /// The (run, source) of each Bioseq noted: the hits that show it besides their first
    /// Seq-align's Bioseq.
    fn hit_sources(&self) -> impl Iterator<Item = (usize, u32)> + '_ {
        self.joined.iter().map(|&(run, source, _)| (run, source))
    }

    /// Appends the Bioseqs' sources and ids to the query's `runs` and `run_ids` (past its hits)
    /// and gives their Seq-aligns (`PlannedQuery::joined_aligns`) and the run of the hit that
    /// shows each (`PlannedQuery::joined_runs`).
    fn append_to(
        self,
        runs: &mut Vec<u32>,
        run_ids: &mut Vec<&'a ParsedSeqId>,
    ) -> (Vec<(usize, usize)>, Vec<u32>) {
        let mut joined_runs = Vec::with_capacity(self.joined.len());
        for (run, source, id) in self.joined {
            runs.push(source);
            run_ids.push(id);
            joined_runs.push(u32::try_from(run).unwrap_or(u32::MAX));
        }
        (self.aligns, joined_runs)
    }
}

/// The Seq-align ids of one query's Seq-aligns `aligns` (in order: `display_aligns`, or under a
/// sort, where no Disc-seg reaches the display, the query's) as the writer compares them
/// (`PairwiseConfig::seq_align_ids`, `PlannedQuery::seq_align_ids`): each stretch of equal ids
/// once (`push_seq_align_id`), by the index of its first Seq-align; none where an id does not
/// read (read in the plan: a Seq-align whose ids do not read ends the query before it).
fn seq_align_ids_of<'r, 'a: 'r>(
    aligns: impl IntoIterator<Item = &'r ReadAlign<'a>>,
    out: &mut Vec<(u32, ParsedSeqId)>,
) {
    out.clear();
    for (at, align) in (0u32..).zip(aligns) {
        let Ok(id) = align.seq_id(1) else {
            out.clear();
            return;
        };
        push_seq_align_id(out, at, id);
    }
}

/// Notes the Seq-align id `id` of the Seq-align `at` in `out` (`seq_align_ids_of`) where it is not
/// that of the Seq-align before.
fn push_seq_align_id(out: &mut Vec<(u32, ParsedSeqId)>, at: u32, id: &ParsedSeqId) {
    if out.last().is_none_or(|(_, last)| last != id) {
        out.push((at, id.clone()));
    }
}

/// `seq_align_ids_of` the Seq-aligns `aligns` of one query under a sort, for the models of what
/// the writer's sorted hits read (`QueryGroup::sorted_reads`, `QueryGroup::read_order`, which
/// read the hits again by them as the writer does, `x_pairwise_par::hit_continues`).
fn sorted_seq_align_ids(aligns: &[ReadAlign<'_>]) -> Vec<(u32, ParsedSeqId)> {
    let mut ids = Vec::new();
    seq_align_ids_of(aligns, &mut ids);
    ids
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
/// Whether a run of one query's Seq-aligns has a subject Seq-id that can `Match` (`compare` finds
/// them the same, `Sic::Yes`) one of an earlier run: an archive may hold a later, non-adjacent
/// run of a subject (each run is its own subject, `s_idx`). NCBI's alignment display writes no
/// heading for an alignment whose id `Match`es that of the alignment it showed last
/// (`previousId`), which only the writer knows (`x_pairwise_par::QueryGroup::heading`), so for
/// such a query the writer is given each HSP's Seq-align id (`PlannedQuery::seq_align_ids`).
/// `ids`: the query's subject ids so far, each run's first and each later id of a run that is
/// not equal to the one before it (a run can hold ids that differ, each `Match`ing the one before
/// it: `X`, `X.1`); `keys`: their `match_keys` (ids that share none never `Match`), hashed only
/// where the query has more than two such ids. So every id of a run is noted, also one between
/// its first and last: the display compares a run's first and last SHOWN alignments with the runs
/// around it, which are inner ones where an alignment at the run's edge is skipped or `-sorthsps`
/// or `-sorthits 1` (which also order a subject's alignments by score) orders the run's HSPs
/// (`gb||NAME`, `gb|X.1|NAME`, `gb||NAME`: only the inner one `Match`es a later run's `gb|X.1`).
/// Two ids are one run (no run before it to continue) or two runs of one id each, which the plan
/// found not to `Match` (`same_hit`; `compare` is symmetric): neither needs the writer's ids. More
/// ids that share a key give the writer ids it may not need (also an id noted twice in one run,
/// `X`, `X.1`, `X`), never too few. A run of one id adds no work per Seq-align but the equality
/// test against the one before it, and a query whose subjects never repeat gives its writer no
/// ids.
#[derive(Default)]
struct MatchingRuns<'a> {
    keys: FxHashSet<u64>,
    ids: Vec<&'a ParsedSeqId>,
}

impl<'a> MatchingRuns<'a> {
    /// Notes the subject id `id` of a Seq-align that starts a run, or that continues one under an
    /// id not equal to that of the Seq-align before it. (Inlined: noted per run and per change of
    /// id inside one.)
    #[inline(always)]
    fn note(&mut self, id: &'a ParsedSeqId) {
        self.ids.push(id);
    }

    /// Whether an id of the query shares a key with an earlier one (`PlannedQuery::ids_shared`);
    /// the next query starts without ids. (Inlined: most queries have one or two ids.)
    #[inline(always)]
    fn take(&mut self) -> bool {
        let shared = self.ids.len() > 2 && self.keys_shared();
        self.ids.clear();
        shared
    }

    /// Whether two of `ids` share a key.
    #[inline(never)]
    fn keys_shared(&mut self) -> bool {
        let (keys, mut shared) = (&mut self.keys, false);
        for &id in &self.ids {
            crate::seqid::defline_set::match_keys_hashed::<rustc_hash::FxHasher>(id, |key| {
                shared |= !keys.insert(key)
            });
            if shared {
                break;
            }
        }
        keys.clear();
        shared
    }
}

/// The values of one source as the writers read them (by source index).
struct SourceShown {
    title: Arc<[u8]>,
    parsed: Option<Arc<ParsedSubject>>,
    source: SourceTaxname,
    length: usize,
    /// A database sequence's OID.
    oid: Option<crate::seqdb::Oid>,
}

/// The values of each source as the writers show them, checked as the search programs check the
/// subjects that their reports show, and the refusals of the subjects' description lines and of
/// the hits' writer groups. `shows` is the database, whether the subjects are protein, whether
/// the taxonomy database was found, and `-show_gis`; `table` the sort, whether the program is
/// TBLASTX and `-num_descriptions` (`described_sources`); `psi_task` whether every hit counts as
/// shown (`refuse_shown_titles`).
fn shown_sources(
    planned: &[PlannedQuery<'_>],
    subjects: &mut Subjects<'_>,
    scope: &ScopeBioseqs<'_, '_>,
    inputs: &ObjectInputs<'_>,
    shows: (Option<&crate::seqdb::SeqDb>, bool, bool, bool),
    table: (ReportSort, bool, usize),
    psi_task: bool,
) -> Result<Vec<SourceShown>> {
    let (db, protein_subjects, taxdb_found, show_gis) = shows;
    let mut records = BioseqRecords::of(
        &subjects.sources,
        scope,
        inputs.believe,
        inputs.database.is_some(),
        false,
        inputs.formats(),
        TitlesRead::Shown(&shown_subjects(planned, subjects.sources.len(), psi_task)),
    )?;
    let mut shown: Vec<SourceShown> = Vec::with_capacity(subjects.sources.len());
    for at in 0..subjects.sources.len() {
        let looked_at = subjects.looked_at(at);
        shown.push(source_shown(
            &mut subjects.sources[at],
            at,
            looked_at,
            &mut records,
            scope,
            db,
            protein_subjects,
            taxdb_found,
            show_gis,
        )?);
    }
    refuse_shown_titles(planned, &records.title_refusals, psi_task)?;
    // Every subject of a query may print a description line: checked once per subject source.
    let sources = &subjects.sources;
    refuse_description_lines(planned, sources, &shown, db, protein_subjects)?;
    refuse_no_bioseq_lines(planned, sources, table, protein_subjects)?;
    refuse_writer_groups(planned, &shown)?;
    Ok(shown)
}

/// What the object's report reads of the run besides the hits (`report_parts`).
struct ReportShape<'a, 'r> {
    program: EProgram,
    values: &'a super::formatter_options::FormatterOptions,
    counts: &'a crate::blastinput::report_counts::ReportCounts,
    /// The query of each block as the report shows it (`block_queries`), by query index.
    queries: &'a [&'a QueryEntry<'r>],
    translated: Option<Translated>,
    rows: Option<Translated>,
    nucleotide: bool,
    matrix_only: bool,
    ungapped: bool,
    num_sequences: i64,
    total_letters: i64,
    database: &'a Option<PairwiseDatabase>,
}

/// The reports of each program, with their queries' values, as the object's writers take them.
struct ReportParts {
    blastn_report: Option<BlastnPairwiseReport>,
    blastn_queries: Vec<BlastnPairwiseQuery>,
    blastp_report: BlastpPairwiseReport,
    blastp_queries: Vec<BlastpPairwiseQuery>,
    tblastx_report: Option<TblastxPairwiseReport>,
    tblastx_queries: Vec<TblastxPairwiseQuery>,
    blastx_options: Option<BlastxPairwiseOptions>,
}

/// The values of each program's report: BLASTN's, BLASTP's (also BLASTX's and TBLASTN's),
/// TBLASTX's and BLASTX's, from the archive's ancillary data.
fn report_parts(shape: &ReportShape<'_, '_>, ancillary: Ancillary) -> ReportParts {
    let ReportShape {
        program,
        values,
        counts,
        queries,
        translated,
        rows,
        nucleotide,
        matrix_only,
        ungapped,
        num_sequences,
        total_letters,
        database,
    } = *shape;

    let gapped_karlin = ancillary.gapped.unwrap_or(KarlinParams {
        lambda: 0.0,
        k: 0.0,
        h: 0.0,
        alpha: 0.0,
        beta: 0.0,
    });
    let blastn_report = nucleotide.then(|| BlastnPairwiseReport {
        intro: BlastnIntro {
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:417-418
            megablast: program == EProgram::Megablast,
            indexed_megablast: false,
            matrix_only,
        },
        database_name: scan_mode_definition_bytes(b""),
        database_num_sequences: num_sequences,
        database_total_letters: total_letters,
        database: database.clone(),
        reward: values.reward,
        penalty: values.penalty,
        gap_open: values.gap_open,
        gap_extend: values.gap_extend,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2270-2275
        // (`m_Program` is "blastn" for every task of a nucleotide search.)
        zero_gap_extension_formula: true,
        window_size: values.window_size,
        gapped: values.gapped,
        num_descriptions: counts.num_descriptions,
        num_alignments: counts.num_alignments,
        unsearched: vec![false; queries.len()],
        epilog: false,
        parsed_subjects: Vec::new(),
        subject_sources: Vec::new(),
        subject_oids: None,
        ancillary: Some(Box::new(ancillary)),
    });
    let blastn_queries: Vec<BlastnPairwiseQuery> = if nucleotide {
        queries
            .iter()
            .map(|query| BlastnPairwiseQuery {
                query_name: query.title.clone(),
                query_length: usize::try_from(query.length).unwrap_or(0),
                karlin: None,
                effective_search_space: 0,
            })
            .collect()
    } else {
        Vec::new()
    };
    let blastp_report = BlastpPairwiseReport {
        version: crate::wording::REPORT_VERSION.to_string(),
        database_name: scan_mode_definition_bytes(b""),
        database_num_sequences: num_sequences,
        database_total_letters: total_letters,
        matrix_name: values
            .matrix_name
            .as_deref()
            .map(|name| String::from_utf8_lossy(name).into_owned()),
        gap_open: values.gap_open,
        gap_extend: values.gap_extend,
        word_threshold: f64::from(values.word_threshold),
        window_size: values.window_size,
        gapped_karlin,
        gumbel: None,
        gapped: values.gapped,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:164-166
        show_linked_set_size: values.sum_statistics && ungapped,
        num_descriptions: counts.num_descriptions,
        num_alignments: counts.num_alignments,
        ancillary: Some(Box::new(ancillary)),
    };
    let blastp_queries: Vec<BlastpPairwiseQuery> =
        if !nucleotide || matches!(rows, Some(Translated::Blastx | Translated::Tblastn)) {
            queries
                .iter()
                .map(|query| BlastpPairwiseQuery {
                    // BLASTX's writer reads its `Query=` text here, the others by query index.
                    query_name: if rows == Some(Translated::Blastx) {
                        query.title.to_vec()
                    } else {
                        Vec::new()
                    },
                    query_length: usize::try_from(query.length).unwrap_or(0),
                    ungapped_karlin: gapped_karlin,
                    effective_search_space: 0,
                    valid: true,
                    batch_skipped: false,
                })
                .collect()
        } else {
            Vec::new()
        };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1491-1589
    // TBLASTX's report (`write_tblastx_pairwise_report`): each query's footer is the archive's.
    let tblastx_report = (translated == Some(Translated::Tblastx)).then(|| TblastxPairwiseReport {
        database_name: scan_mode_definition_bytes(b""),
        database_num_sequences: num_sequences,
        database_total_letters: total_letters,
        matrix_name: blastp_report.matrix_name.clone(),
        word_threshold: f64::from(values.word_threshold),
        window_size: values.window_size,
        num_descriptions: counts.num_descriptions,
        num_alignments: counts.num_alignments,
        unsearched: vec![false; queries.len()],
        epilog: false,
        parsed_subjects: Vec::new(),
        subject_sources: Vec::new(),
        subject_oids: None,
        sum_stats: values.sum_statistics,
    });
    let tblastx_queries: Vec<TblastxPairwiseQuery> = if tblastx_report.is_some() {
        queries
            .iter()
            .map(|query| TblastxPairwiseQuery {
                query_name: query.title.clone(),
                query_length: usize::try_from(query.length).unwrap_or(0),
                ancillary,
            })
            .collect()
    } else {
        Vec::new()
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1548-1565
    // BLASTX's and RPSTBLASTN's report (`write_blastx_pairwise_report`), and their epilog.
    let blastx_options = (rows == Some(Translated::Blastx)
        || translated == Some(Translated::Blastx))
    .then(|| BlastxPairwiseOptions {
        word_threshold: f64::from(values.word_threshold),
        gapped: values.gapped,
        sum_stats: values.sum_statistics,
        num_descriptions: counts.num_descriptions,
        num_alignments: counts.num_alignments,
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1542
        // `-subject`'s Seq-loc mapper runs in the search engine only (`s_RemapToSubjectLoc`, before
        // the archive is written): NCBI's blast_formatter reads an archive's Seq-aligns as written.
        subject_mapper: false,
    });
    ReportParts {
        blastn_report,
        blastn_queries,
        blastp_report,
        blastp_queries,
        tblastx_report,
        tblastx_queries,
        blastx_options,
    }
}

/// The object's report (`PrintFormattedOutput` of format 0 after the results are read): the
/// prolog, the prefetch, each query's report, the epilog. Every refusal comes before the object's
/// first byte.
pub(super) fn print_object(
    inputs: &ObjectInputs<'_>,
    pairwise: &PairwiseInputs<'_>,
    request: &Request,
    results: &Results,
    sets: &[Range<usize>],
    alignments: &[crate::report::serial::asn_types::view::V<'_>],
    sink: &mut dyn ReportSink,
) -> Result<()> {
    let options = inputs.options;
    if !covered_program(options.program) {
        return Err(refused(UNCOVERED_PROGRAM));
    }
    let translated = Translated::of(options.program);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:276-282
    if inputs.database.is_none() && std::env::var_os("BL2SEQ_LEGACY").is_some() {
        return Err(refused(
            "-subject sequences and BL2SEQ_LEGACY set (NCBI BLAST+'s legacy bl2seq report, \
             which LOSAT's search programs refuse too)",
        ));
    }
    let program_type = super::search_program::program_type(options.program);
    let nucleotide = program_type.blastn;
    let protein_subjects = !program_type.subject_nucleotide;
    let program = super::search_program::formatter_program(options.program);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-460
    let psi_task = options.program == EProgram::PsiBlast;
    // The epilog's matrix name is the options' when it is printed (`ObjectInputs::formatter`).
    let values = inputs.formatter;
    if nucleotide && values.word_threshold != 0 {
        return Err(refused(
            "a blastn search with a word threshold, whose epilog line LOSAT's blastn report \
             does not write",
        ));
    }
    if psi_task && matches!(inputs.iteration, Ok(None)) {
        return Err(refused(
            "a psiblast round number of 4294967295, which NCBI BLAST+ reads as no round",
        ));
    }
    let formatting = pairwise.formatting;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:186
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:186-199
    let matrix = formatter_matrix(inputs.matrix_name).unwrap_or(ScoringMatrix::Blosum62);
    let ungapped = !values.gapped;

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:430, 455
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-734
    // The prefetch reads `PRE_FETCH_SEQS_LIMIT` after `PrintProlog`: `INT_MAX` loads every
    // subject through NCBI's data loaders (refused before any byte, as for the other formats),
    // a value that is no integer ends the run after the prolog.
    let prefetch_limit = crate::blastinput::app::prefetch_seqs_limit();
    if matches!(prefetch_limit, Ok(Some(i32::MAX))) {
        return Err(Refusal::Prefetch(inputs.choice.number).into());
    }

    let subject_bioseqs = request.subject.bioseqs();
    let queries = super::tabular::object_queries(
        inputs,
        &request.queries,
        &subject_bioseqs,
        PAIRWISE_FORMATS,
    )?;
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let scope = ScopeBioseqs::new(&queries, &subject_bioseqs, inputs.loaders);
    let mut subjects = Subjects::default();
    let mut matching = MatchingRuns::default();

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 725-786
    // `BlastFormatter_PreFetchSequenceData` as the tabular driver reads it (`tabular`).
    // (No maps: the pairwise report refuses a Bioseq declaring 4294967295 letters,
    // `read_bioseq_map`.)
    let prefetches = prefetch_limit
        .as_ref()
        .is_ok_and(|limit| prefetches(*limit, sets));
    let prefetch = prefetches
        .then(|| prefetch_object(sets, alignments, &mut subjects, inputs, &scope, None))
        .transpose()?
        .unwrap_or_default();
    let prefetched = prefetch.loaded;
    let prefetched_subjects = subjects.sources.len();

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:617-656
    let view = ReportFormat::from_number(inputs.choice.number)
        .and_then(PairwiseView::of)
        .unwrap_or_default();
    let sort = view.report_sort(formatting.formatting.report_sort());

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:168-181
    // blastn's matrix-only scoring (`m_DisableKAStats`): no description table, RMBlast's report.
    let matrix_only = nucleotide && values.reward == 0 && values.penalty == 0;

    // Each query's Seq-aligns as the report reads them (`PrepareBlastUngappedSeqalign` where the
    // search is ungapped), their subjects and the per-query runs of their subject ids, up to a
    // Seq-align whose Seq-ids do not read (`ids_stop`) or the first read of the description
    // table's values of a run that stops (`table_end`): the report ends in that query's, after
    // the queries before it.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
    // Each block's query is the sequence that NCBI's scope gives for the result set's Seq-id
    // (`QueryLookups::block_query`: a query location's through the scope, after the loads before
    // it), each Seq-align's query the one it gives for the Seq-align's query id
    // (`ScopeBioseqs::row_query`), as in the tabular formats. A block whose location no place
    // holds ends the report before its first byte (`unresolved_block`).
    let scope_inputs = ScopeInputs {
        format: PAIRWISE_FORMATS,
        ..inputs.scope()
    };
    let mut lookups = QueryLookups::new();
    let mut blocks: Vec<usize> = Vec::with_capacity(sets.len());
    let mut planned: Vec<PlannedQuery<'_>> = Vec::with_capacity(sets.len());
    // The query whose report ends the object, its error, and whether its `Query=` lines come
    // before the error.
    let mut stopped: Option<(usize, anyhow::Error, bool)> = None;
    let num_descriptions = formatting.counts.num_descriptions;
    let tblastx = translated == Some(Translated::Tblastx);
    let deferred = (&formatting.counts, sort, tblastx);
    // The hits that NCBI's report reads (its description table, then its alignments): without a
    // sort the first `shown` of each query, the later ones from `unread_from` on.
    let shown_hits = num_descriptions.max(formatting.counts.num_alignments);
    let unread_from = if sort.sorts() { usize::MAX } else { shown_hits };
    'queries: for (q, set) in sets.iter().enumerate() {
        let sources_before = subjects.sources.len();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
        // The description table runs unless under matrix-only scoring or where the query's first
        // Seq-align after any sort is `type global` (`front_global`): without a sort, the first
        // read below (`first_global`), whose type the table's reads need before the next.
        let (mut table_runs, mut first_global) = (!matrix_only, false);
        let mut aligns = Vec::with_capacity(set.len());
        let mut align_s_idx = Vec::with_capacity(set.len());
        let mut runs: Vec<u32> = Vec::new();
        let mut rows: Vec<usize> = Vec::new();
        let (mut first_query_id, mut run_ids) = (queries[q].location(), Vec::new());
        let mut row_ids = HashMap::new();
        let mut joined = JoinedBioseqs::default();
        let mut previous: Option<(&ParsedSeqId, usize)> = None;
        // A Seq-align id of the query that is another text than the one before it in its run
        // (`PlannedQuery::ids_differ`).
        let mut ids_differ = false;
        // The runs of subject ids among the query's Seq-aligns before this one.
        let mut runs_before = 0usize;
        // Whether the query has discontinuous segments, and whether a run that the description
        // table does not read holds some (only NCBI's alignment display reads those).
        let mut has_disc = false;
        let mut display_disc = false;
        // The runs that the description table has read without a stop (`table_end`), where it
        // runs and the sort does not read every Seq-align first (set with `table_runs`). On
        // queries without discontinuous segments, `table_end` is deferred:
        // `validate_object_hits` reads every Seq-align's segments and scores once, each run's
        // first with the table's scores (`ReadAlign::table_checked_scores`), and any stop or
        // error, here or there, first replays `table_end` in NCBI's order (`catch_up_tables`).
        let mut table_steps = false;
        let mut check_table_eager = false;
        let mut table_read = 0usize;
        // Replays any deferred `table_end` on earlier queries and on already-completed runs of
        // this query (`0..until`) before an error or stop in this query takes effect.
        macro_rules! catch_up_tables {
            ($until:expr) => {{
                let sources = (&mut subjects.sources, sources_before);
                if check_deferred(&mut planned, sources, &mut stopped, deferred)? == Some(true) {
                    break 'queries;
                }
                if table_steps {
                    if let Some(end) = table_end(
                        &aligns,
                        &align_s_idx,
                        &mut table_read,
                        $until,
                        num_descriptions,
                        &mut display_disc,
                    )? {
                        subjects.sources.truncate(sources_before);
                        stopped = Some((q, end, true));
                        break 'queries;
                    }
                }
            }};
        }
        // The block's query, once every earlier query's deferred description table has read
        // without a stop: NCBI reaches those first.
        let block = match lookups.block_query(&scope, q, &scope_inputs, &mut subjects) {
            Ok(block) => block,
            Err(error) => {
                catch_up_tables!(0);
                return Err(error);
            }
        };
        blocks.push(block);
        let block_query = lookups.entry(&queries, block);
        if !block_query.found() {
            catch_up_tables!(0);
            stopped = Some((q, unresolved_block(block_query), false));
            break 'queries;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1007
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1517-1530
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4278
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
        // The description table reads the ranges of both rows of each Std-seg Seq-align of a hit
        // (`std_range_stops`), then converts each to a Dense-seg (the alignment length of the
        // hit's line), hit by hit among its first `-num_descriptions` hits; without a sort when
        // the Seq-id of the next hit's first Seq-align is read, or after the query's last: the
        // error of the hit's first range that does not read, else of its first conversion that
        // throws, ends the report after the query's preamble (`stopped`; `range_failed`: the
        // hit's stop is a range's). Under `-sorthits` or `-sorthsps` the sort and the table read
        // the hits in the sorted order (`sorted_conversions` of the Seq-aligns that do not
        // convert or whose ranges do not read, `failed`).
        // A conversion past the table is the alignment display's (`validate_object_hits`),
        // which reads no range first.
        let mut unconverted: Option<Stop> = None;
        let mut range_failed = false;
        let mut failed = SortFailures::default();
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1574
        // Under `-sorthits 3`, whether the `seq_` scores of a Seq-align do not read: the sort reads
        // those of the first Seq-align of each hit it compares (`sorted_conversions`).
        let mut sorted_unread_table = false;
        // With it, the `seq_` scores that it reads (`PlannedQuery::seq_scores`).
        let mut seq_table = Vec::new();
        let mut end: Option<(usize, crate::ncbi_exception::NcbiException)> = None;
        // The Seq-aligns that the report never converts (`PlannedQuery::placeholders`).
        let mut placeholders = Placeholders::new();
        // The Seq-aligns that NCBI's alignment display takes (`PlannedQuery::shown_end`).
        let mut prune = Prune::new(formatting.counts.num_alignments);
        let mut mask_check =
            MaskIdCheck::new(pairwise.masks.get(q).map(Vec::as_slice), !set.is_empty());
        // The hits that the report reads (and so loads), known before the lookups.
        let read_hits = ReadHits::of_query(
            &alignments[set.clone()],
            ungapped && !set.is_empty(),
            (sort, prefetched),
            tblastx,
            (
                (num_descriptions, formatting.counts.num_alignments),
                unread_from,
            ),
        );
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            if aligns.is_empty() && !sort.sorts() {
                first_global = align.is_global();
                table_runs &= !first_global;
                table_steps = table_runs;
            }
            let read_by_table = sort.sorts() || runs_before.saturating_sub(1) < num_descriptions;
            let query_id = match align.seq_id(0) {
                Ok(id) => id,
                Err(_)
                    if unconverted.is_some()
                        || !failed.failures.is_empty()
                        || !failed.range_failures.is_empty() =>
                {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    return Err(refused(
                        "a Seq-align whose query Seq-id does not read after a Seq-align that \
                         NCBI BLAST+ cannot convert to a Dense-seg",
                    ));
                }
                Err(stop) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    stopped = Some((q, ids_stop(stop, read_by_table)?, true));
                    break 'queries;
                }
            };
            // The sequence that NCBI's scope gives for the row's query id, for a query Bioseq's
            // result too (a Seq-align id that an earlier query Bioseq holds as well reads that
            // one's letters: archive `l5_l2_na` of line RG-F3 item L2Q). A located row's query id
            // Matches its block's location id (the split of the results): an id that NCBI asks no
            // server for (local, or of the database SRA) only as itself, which finds the block's
            // own query; another id that no place holds goes to NCBI's servers, which
            // `row_query` refuses. So a row's query is a sequence that the scope gives.
            let rows_of = (&mut lookups, &scope_inputs, &mut subjects, &queries[..]);
            let row = match seq_align_row(&scope, query_id, rows_of) {
                Ok(row) => row,
                Err(error) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    return Err(error);
                }
            };
            let id = match align.seq_id(1) {
                Ok(id) => id,
                Err(stop) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    stopped = Some((q, ids_stop(stop, read_by_table)?, true));
                    break 'queries;
                }
            };
            let same_hit =
                matches!(previous, Some((previous_id, _)) if compare(previous_id, id) == Sic::Yes);
            // The table processes the run of `unconverted` now, in its own order of reads
            // (`table_end`): its error is the first of those, else only NCBI's alignment display
            // reads the run's segments (`display_end`).
            if !same_hit && unconverted.is_some() {
                catch_up_tables!(runs.len());
                if end.is_none() {
                    end = display_end(
                        (&aligns, &align_s_idx),
                        runs.len() - 1,
                        prune.end,
                        tblastx,
                        &mut placeholders,
                    );
                }
                unconverted = None;
                range_failed = false;
            }
            // NCBI's report looks up only the hits that it reads (`ReadHits::index`).
            let hit = runs.len() - usize::from(same_hit);
            let source = match read_hits.index(hit, &mut subjects, (inputs, &scope), id) {
                Ok(source) => source,
                Err(error) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    return Err(error);
                }
            };
            // `runs` holds source indices (`Subjects::sources`) as u32, as `align_s_idx` its subjects.
            let source_at = u32::try_from(source).unwrap_or(u32::MAX);
            // An id that does not match the one before opens a hit (`PlannedQuery::hits_by_runs`).
            let s_idx = if same_hit {
                // Another id of the run (`MatchingRuns`): an id equal to the one before adds no keys.
                if previous.is_some_and(|(last, _)| last != id) {
                    matching.note(id);
                    ids_differ = true;
                }
                runs.len() - 1
            } else {
                matching.note(id);
                runs.push(source_at);
                run_ids.push(id);
                runs_before += 1;
                runs.len() - 1
            };
            // A Seq-align of another `-subject` Bioseq than its run's first Seq-align's (their
            // ids match): the hit is the run's, the HSP that Bioseq's (its letters, its row), as
            // the search's `-subject` records shown in one hit (`db_subject::joins_in_hit`;
            // NCBI BLAST+ 2.17.0 on an archive of the Bioseqs `emb||LOCUSY` and `gb||LOCUSY`,
            // review 1 S1 of line DBID s7wk). A database's subjects stay their run's.
            let subject_id = if same_hit && inputs.database.is_none() && runs[s_idx] != source_at {
                joined.note(s_idx, source_at, id, align_s_idx.len())
            } else {
                run_ids[s_idx]
            };
            let first_q = *first_query_id.get_or_insert(query_id);
            mask_check.visit(first_q, (query_id, id), subject_id);
            previous = Some((id, source));
            let is_disc = align.variant() == "disc";
            check_table_eager |= is_disc;
            // The table processes a run after the Seq-ids of the first Seq-align of the next
            // are read (`x_InitDeflineTable`), whatever the run holds; a sort reads every
            // Seq-align's first.
            if table_steps && check_table_eager {
                catch_up_tables!(s_idx);
            }
            // Discontinuous segments that only the alignment display reads: `-outfmt 0` refuses
            // them here (D44); a query-anchored view's are the plan's after the loop.
            let display_only =
                is_disc && !sort.sorts() && (!table_runs || s_idx >= num_descriptions);
            if display_only && view == PairwiseView::Pairwise {
                catch_up_tables!(s_idx);
                return Err(disc_display_refusal());
            }
            has_disc |= is_disc;
            display_disc |= display_only;
            // Whether NCBI's alignment display takes the Seq-align (its `PruneSeqalign` set).
            let shown = prune.take((!is_disc).then_some(id));
            // The description table's and the alignment display's reads of a Std-seg.
            if let Err(error) = plan_std_align(
                &align,
                (align_s_idx.len(), s_idx),
                (sort, view, tblastx),
                (num_descriptions, shown),
                (&mut unconverted, &mut range_failed, &mut end),
                &mut failed,
            ) {
                catch_up_tables!(s_idx);
                return Err(error);
            }
            if sort.hits == Some(3) {
                sorted_unread_table |= !note_seq_scores(&align, aligns.len(), &mut seq_table);
            }
            aligns.push(align);
            align_s_idx.push(s_idx as u32);
            row_ids.entry(row).or_insert(query_id);
            rows.push(row);
        }
        aligns.shrink_to_fit();
        align_s_idx.shrink_to_fit();
        let sort_inputs = SortInputs {
            aligns: &aligns,
            s_idxs: &align_s_idx,
            failed: &failed,
            sort,
            tblastx,
        };
        // Whether the first Seq-align after the sort is `type global` (`front_global`; `None`
        // where the sort does not reach its end: the report then ends at the sort, before any
        // table or alignment).
        let front = front_global(sort_inputs, first_global);
        // With `end`, the table processes every run before the alignment display reads one
        // (`validate_object_hits` reads none past `end`).
        if table_steps && (check_table_eager || end.is_some()) {
            catch_up_tables!(runs.len());
        } else if has_disc {
            // Under a sort, or unsorted without the table (the loop refuses those of `-outfmt 0`).
            catch_up_tables!(0);
            // The table runs unless the sort puts a `type global` Seq-align first; where the sort
            // stops at a read (a Disc-seg's columns, `front_global`), so does the report.
            if table_runs && front != Some(true) {
                subjects.sources.truncate(sources_before);
                stopped = Some((
                    q,
                    disc_sorted_end(&aligns, &align_s_idx, &runs, num_descriptions, sort)?,
                    true,
                ));
                break 'queries;
            }
            display_disc = true;
        }
        if display_disc && (view == PairwiseView::Pairwise || sort.sorts()) {
            catch_up_tables!(0);
            return Err(disc_display_refusal());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
        // Under a sort the table runs unless the Seq-align that the sort puts first is `type
        // global` (`front`); where the sort does not reach its end, the report ends at the sort.
        let sorted_table =
            sort.sorts() && table_runs && num_descriptions > 0 && front == Some(false);
        // Under a sort the scores of the Seq-aligns are read later where nothing else asks the
        // sort's reads here (`PlannedQuery::sort_unchecked`).
        let sort_checked = sorted_unread_table || !failed.is_empty();
        if sort_checked {
            // The earlier queries' deferred tables come first (under a sort, the table of this
            // query is the sort's and `sorted_conversions`').
            catch_up_tables!(0);
            match sorted_conversions(
                sort_inputs,
                (
                    if sorted_table { num_descriptions } else { 0 },
                    formatting.counts.num_alignments,
                ),
            )? {
                SortedConversions::Stop(stop) => unconverted = Some(stop),
                SortedConversions::Display {
                    at,
                    exception,
                    placeholders: sorted,
                } => {
                    end = Some((at, exception));
                    placeholders = sorted;
                }
                SortedConversions::Never(sorted) => placeholders = sorted,
            }
        }
        // Without a sort, the table processes the query's last run, with `unconverted`, now
        // (`table_end`): its first error ends the report, else only NCBI's alignment display reads
        // the run's segments (`display_end`).
        if let Some(stop) = unconverted {
            catch_up_tables!(runs.len());
            if sort.sorts() {
                stopped = Some((q, super::archive::stop_error(stop), true));
                break 'queries;
            }
            if end.is_none() {
                end = display_end(
                    (&aligns, &align_s_idx),
                    runs.len() - 1,
                    prune.end,
                    tblastx,
                    &mut placeholders,
                );
            }
        }
        let shown_end = prune.end;
        let parts = plan_disc_parts(
            (&aligns, &align_s_idx, shown_end, display_disc),
            (&runs, &run_ids, first_query_id),
            (&mut joined, &mut mask_check, &mut row_ids),
            (&mut subjects, inputs, &scope),
            (&mut lookups, &scope_inputs, &queries),
            (sort, view, tblastx),
            &mut end,
        );
        // The hits of the Seq-aligns that NCBI's query-anchored display shows without a sort
        // (`PlannedQuery::display_hits`), and the end of a run that it ends inside (`cut_end`).
        let display_hits = (view != PairwiseView::Pairwise && !sort.sorts())
            .then(|| shown_runs(&align_s_idx, shown_end));
        let cut_end = cut_end(&align_s_idx, shown_end);
        let parts = match parts {
            Ok(parts) => parts,
            Err(error) => {
                catch_up_tables!(runs.len());
                return Err(error);
            }
        };
        let ended = end.is_some();
        let hits = runs.len();
        // NCBI's query-anchored rows mix only the Seq-aligns that its display shows: those of its
        // hits without a sort (`display_hits`), else those of the sorted order's first hits.
        let shown_hits = || match display_hits {
            Some(shown) => Some((0..hits).map(|hit| hit < shown).collect()),
            None => sorted_shown_hits(sort_inputs, formatting.counts.num_alignments, hits),
        };
        let (held_in_hits, refusal) =
            hits_of_one_subject((&runs, &joined), &subjects.sources, view, shown_hits);
        // As every error of the plan: the deferred tables before it first (NCBI's table of
        // this query and of the earlier ones comes before the rows).
        if held_in_hits || refusal.is_err() {
            catch_up_tables!(runs.len());
            refusal?;
        }
        let (joined_aligns, joined_runs) = joined.append_to(&mut runs, &mut run_ids);
        let hits_by_runs = held_in_hits || !joined_runs.is_empty();
        planned.push(PlannedQuery {
            shown_end,
            cut_end,
            display_hits,
            aligns,
            align_s_idx,
            runs,
            rows,
            q,
            block,
            self_runs: Vec::new(),
            hsp_queries: Vec::new(),
            hits,
            joined_aligns,
            joined_runs,
            parts,
            hits_by_runs,
            end: end.map(Box::new),
            unread_from: display_hits.map_or(unread_from, |hits| num_descriptions.max(hits)),
            placeholders,
            query_id: first_query_id,
            run_ids,
            ids_shared: matching.take(),
            ids_differ,
            table_unchecked: table_steps && !check_table_eager && !has_disc && !ended,
            sort_unchecked: sort.sorts() && !sort_checked,
            table_rows: if table_steps { num_descriptions } else { 0 },
            sorted_table,
            global: front == Some(true),
            seq_scores: seq_table,
            sort_failures: (sorted_table && !failed.is_empty()).then(|| Box::new(failed)),
            sources_before,
            row_ids,
            mask_mismatch: mask_check.mismatch,
        });
        // NCBI's display throws in this query's report: no later query's is made.
        if ended {
            break 'queries;
        }
    }
    // The sequences of the rows by their Bioseqs, once every subject of the object is known (a
    // deferred stop below only drops whole queries).
    identify_row_sequences(&mut planned, &queries, &lookups, &subjects, &scope);
    // The query of each block as the report shows it (its `Query=` lines), by query index.
    let block_queries: Vec<&QueryEntry<'_>> = (0..queries.len())
        .map(|q| match blocks.get(q) {
            Some(&at) => lookups.entry(&queries, at),
            None => &queries[q],
        })
        .collect();

    // The plan's checks before the object's first byte (`check_plan`). On an error while any
    // query's `table_end` was deferred, replay `table_end` in NCBI's order: if an earlier query's
    // description table stops first, truncate to it and check once more.
    let db = inputs.database.map(|(_, db)| db);
    let taxdb_found = db.is_some_and(|db| inputs.taxdb.found(db));
    let mut letters = LetterCache::new(inputs.formats());
    let mut scratch = HspScratch::new();
    let codes = super::tabular::genetic_codes(options);
    let table = (
        sort,
        translated == Some(Translated::Tblastx),
        num_descriptions,
    );
    let (
        shown,
        load_texts,
        query_masks,
        plain_masks,
        rows,
        rows_nucleotide,
        (other_rows, unread_rows, unread_queries, display_skips),
    ) = loop {
        let validated = check_plan(
            (&planned, &queries, &lookups, &scope),
            (&mut subjects, &subject_bioseqs, prefetched_subjects),
            (inputs, pairwise),
            (db, protein_subjects, taxdb_found),
            (&mut letters, &mut scratch, &codes),
            (translated, view, sort, psi_task),
            (
                nucleotide,
                ungapped,
                matrix,
                stopped.as_ref().map_or(queries.len(), |(q, ..)| *q),
            ),
        );
        match validated {
            Ok(ready) => break ready,
            Err(error) => {
                // The sources of the last query that remains are all its own (`usize::MAX`).
                let sources = (&mut subjects.sources, usize::MAX);
                if check_deferred(&mut planned, sources, &mut stopped, deferred)?.is_none() {
                    return Err(error);
                }
            }
        }
    };

    let query_reads = object_query_reads(
        db,
        prefetched_subjects,
        &planned,
        &queries,
        &lookups,
        &subjects.sources,
        &shown,
        &scope,
        inputs,
        &codes,
        &mut letters,
        &mut scratch,
        view,
        formatting,
        (nucleotide, rows_nucleotide),
        rows,
        matrix,
    )?;

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:90, 224
    let html = formatting.html;
    let links = crate::blastinput::app::html_links_of(
        html,
        None,
        program_type.subject_nucleotide,
        inputs.database.map(|(name, _)| name),
        &[inputs.choice.number],
    )?;
    let mut config = object_config(
        formatting,
        program,
        (rows_nucleotide, matrix),
        (sort, view),
        links.as_ref(),
    );
    let query_titles: Vec<Arc<[u8]>> = block_queries
        .iter()
        .map(|query| Arc::from(query.title.as_slice()))
        .collect();

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2187-2250
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:126-128
    let blocks = results.karlin_blocks();
    let stats = results.search_stats(&request.service);
    let ancillary = Ancillary::of_archive(
        blocks.ungapped,
        blocks.gapped,
        stats.effective_search_space,
        psi_task,
        matches!(options.program, EProgram::PsiBlast | EProgram::DeltaBlast),
    );
    let (database, num_sequences, total_letters) =
        database_lines(db, options.db_filtering_algorithm_id, &subject_bioseqs)?;
    let counts = &formatting.counts;

    let cell = SinkCell::new(sink);
    let mut out = StreamOut(&cell);
    let mut posts = PostOut(&cell);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
    // Where the prefetch does not run, the report's first look-up of a subject by its Seq-id is
    // its first load: the first description line or, without one, the first alignment's heading
    // (probe O4-21, `PRE_FETCH_SEQS_LIMIT=0`, outfmt 0 to 4 and `-html`).
    let mut first_load = || {
        let result = cell.sink.borrow_mut().lookup(&mut Vec::new());
        cell.keep(result)
    };
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut posts)
        .with_subject_reads(&query_reads)
        .with_first_load(
            (!prefetched).then_some(&mut first_load as &mut dyn FnMut() -> io::Result<()>),
        );
    let loads = HitLoads::default();
    let ReportParts {
        mut blastn_report,
        blastn_queries,
        mut blastp_report,
        blastp_queries,
        mut tblastx_report,
        tblastx_queries,
        mut blastx_options,
    } = report_parts(
        &ReportShape {
            program: options.program,
            values,
            counts,
            queries: &block_queries,
            translated,
            rows,
            nucleotide,
            matrix_only,
            ungapped,
            num_sequences,
            total_letters,
            database: &database,
        },
        ancillary,
    );
    let round_number = inputs.iteration.ok().flatten().unwrap_or(0);

    // `PrintProlog`; the prefetch (its variable read, its warning and the texts of its loads);
    // each query's `PrintOneResultSet` (psiblast's round number read at the first: a
    // `Web_StepNumber` that is no integer throws there, `GetPsiNumberOfIterations`); the epilog.
    write_prolog(
        &mut out,
        &config,
        &mut warnings,
        blastn_report.as_ref(),
        translated,
        &blastp_report,
        database.as_ref(),
    )
    .map_err(|error| cell.error_of(error))?;
    // A value that is no integer ends the run after the prolog.
    prefetch_limit?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
    // The prefetch's first look-up of a subject by its Seq-id builds the OID list of a
    // database whose constructor did not (`tabular`'s rule); its warning follows its loads.
    if prefetched {
        let result = cell.sink.borrow_mut().lookup(&mut Vec::new());
        cell.keep(result).map_err(|error| cell.error_of(error))?;
    }
    cell.post(&load_texts);
    if prefetch.threw {
        cell.post(&prefetch_warning_of(None));
    }
    if psi_task && inputs.iteration.is_err() && !sets.is_empty() {
        return Err(super::archive::invalid_archive());
    }

    let write_end = match &stopped {
        Some((q, _, _)) => *q,
        None => planned.len(),
    };
    note_shown_subjects_read(
        &planned[..write_end],
        table,
        (counts.num_alignments, view, html),
        (&display_skips, &config, protein_subjects),
        (&subjects.sources, &shown, &scope, inputs.loaders),
    );
    // Stream one query at a time (matching NCBI's per-query `PrintOneResultSet` loop), reusing
    // per-query scratch buffers so peak heap stays bounded by a single query's hits.
    if write_end == 0 && stopped.is_none() {
        write_query_range(
            &[],
            0..0,
            true,
            &mut out,
            &config,
            &mut warnings,
            &loads,
            blastn_report.as_mut(),
            &blastn_queries,
            (translated, rows),
            tblastx_report
                .as_mut()
                .map(|report| (report, &tblastx_queries[..])),
            blastx_options.as_ref(),
            &blastp_report,
            &blastp_queries,
            &query_titles,
            &[],
            &[],
            &[],
            None,
            database.as_ref(),
            psi_task,
            round_number,
            None,
            None,
        )
        .map_err(|error| cell.rows_error_of(error, rows))?;
        return Ok(());
    }

    let mut q_hits: Vec<PairwiseHit> = Vec::new();
    let mut q_subject_titles: Vec<Arc<[u8]>> = Vec::new();
    let mut q_run_parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
    let mut q_subject_sources: Vec<SourceTaxname> = Vec::new();
    let mut q_found: Vec<bool> = Vec::new();
    let mut q_html_masks: Option<Vec<crate::report::query_anchored::HspMasks>> =
        (view == PairwiseView::Pairwise && html).then(Vec::new);

    for (q, pq) in planned[..write_end].iter().enumerate() {
        let subject_oids = run_values(
            pq,
            &shown,
            db,
            (
                &mut q_subject_titles,
                &mut q_run_parsed,
                &mut q_subject_sources,
            ),
        );
        // The query's writer's `-num_alignments` (`PlannedQuery::num_alignments`).
        let num_alignments = pq.num_alignments(counts.num_alignments);
        set_num_alignments(
            (blastn_report.as_mut(), tblastx_report.as_mut()),
            (&mut blastp_report, blastx_options.as_mut()),
            num_alignments,
        );
        // Only swap per-query subject metadata into `blastn_report` when `write_query_range`
        // dispatches to `write_blastn_pairwise_report` (not when BLASTX/TBLASTN rows use
        // `blastn_report` solely for the BLASTN epilog and read `q_run_parsed`/`q_subject_sources`).
        let swap_blastn = !matches!(rows, Some(Translated::Blastx | Translated::Tblastn));
        if let Some(report) = blastn_report.as_mut().filter(|_| swap_blastn) {
            report.subject_oids = subject_oids.clone();
        }
        if let Some(report) = tblastx_report.as_mut() {
            report.subject_oids = subject_oids.clone();
        }
        // Before the swap: `q_run_parsed` holds this query's runs' subjects.
        pq.seq_align_ids(
            config.sort.sorts(),
            &q_run_parsed,
            &mut config.seq_align_ids,
        );
        config.subject_hits.clear();
        config.subject_hits.extend(pq.subject_hits());
        swap_run_values(
            (
                blastn_report.as_mut().filter(|_| swap_blastn),
                tblastx_report.as_mut(),
            ),
            &mut q_run_parsed,
            &mut q_subject_sources,
        );
        if let Some(links) = &links {
            config.html = Some(html_report(links, db, &pq.runs, &shown));
        }
        let unread = unread_queries[q];
        config.unreadable_query = unreadable_query(unread, &subject_oids);

        // The alignment display's exception at the query's first Seq-align that does not convert
        // (`PlannedQuery::end`); the query's report ends there.
        config.unconverted = pq
            .end
            .as_deref()
            .map(|(_, exception)| Box::new(exception.clone()));
        config.global = pq.global;
        // The rows that the description table takes from their first Seq-align's scores.
        let given = RefCell::new(std::mem::take(&mut config.table_values));
        given.borrow_mut().clear();
        build_query_hits(
            pq,
            &queries,
            &lookups,
            &subjects.sources,
            &shown,
            &scope,
            inputs,
            &codes,
            &mut letters,
            &mut scratch,
            (nucleotide, rows_nucleotide),
            rows,
            matrix,
            written_hits(
                [counts.num_descriptions, num_alignments],
                sort.sorts() || psi_task,
                view,
                (pq.hits, unread),
            ),
            Some(&given),
            // The query-anchored views' entries are groups (`QueryArchiveSequences`).
            if view == PairwiseView::Pairwise {
                of_query(&unread_rows, q)
            } else {
                &[]
            },
            (
                &mut q_hits,
                &mut config.seq_scores,
                &mut config.strandless_query_rows,
                &mut config.unlettered_segments,
            ),
        )?;
        config.table_values = given.into_inner();
        query_rows(
            (pq, q),
            &mut q_hits,
            &query_masks[q],
            &plain_masks,
            (rows, view == PairwiseView::Pairwise),
            q_html_masks.as_mut(),
        );

        let epilog = stopped.is_none() && q + 1 == write_end;
        let q_sequences = if view != PairwiseView::Pairwise {
            section_found_proteins(
                &pq.runs,
                &subjects.sources,
                (&subject_bioseqs, &queries),
                db,
                &mut q_found,
            );
            Some(QueryArchiveSequences::new(
                (q, block_queries[q]),
                (&pq.self_runs, &pq.hsp_queries, of_query(&other_rows, q)),
                (&queries, &lookups),
                &subject_bioseqs,
                &subjects.sources,
                pq,
                (&shown, &q_found),
                db,
                &query_masks,
                (view, rows, protein_rows(rows, nucleotide, rows_nucleotide)),
                &codes,
                formatting.show_gis,
                of_query(&unread_rows, q),
            ))
        } else {
            None
        };
        let anchored = q_sequences
            .as_ref()
            .map(|sequences| sequences as &dyn ReportSequences);
        let written = write_query_range(
            &q_hits,
            q..q + 1,
            epilog,
            &mut out,
            &config,
            &mut warnings,
            &loads,
            blastn_report.as_mut(),
            &blastn_queries,
            (translated, rows),
            tblastx_report
                .as_mut()
                .map(|report| (report, &tblastx_queries[..])),
            blastx_options.as_ref(),
            &blastp_report,
            &blastp_queries,
            &query_titles,
            &q_subject_titles,
            &q_run_parsed,
            &q_subject_sources,
            subject_oids.as_deref(),
            database.as_ref(),
            psi_task,
            round_number,
            anchored,
            q_html_masks.as_deref(),
        );
        swap_run_values(
            (
                blastn_report.as_mut().filter(|_| swap_blastn),
                tblastx_report.as_mut(),
            ),
            &mut q_run_parsed,
            &mut q_subject_sources,
        );
        written.map_err(|error| cell.rows_error_of(error, rows))?;
        q_hits.clear();
    }

    let Some((q, error, preamble)) = stopped else {
        return Ok(());
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:458-461
    // psiblast's result sets start with their round's heading.
    let section = psi_task.then_some(crate::report::pairwise::SectionHeading::Round(round_number));
    let html = config.html.is_some();
    Err(stopped_query_end(
        &mut out,
        &cell,
        section,
        block_queries[q],
        (preamble, html),
        error,
    ))
}

/// The report's configuration of the object (`print_object`): its line length, program, rows,
/// matrix, sort and view, and with `-html` the run's `links`; the fields of a query's report
/// start empty (`print_object` sets them per query). (Inlined: built in place, as a literal of
/// `print_object` would be.)
#[inline(always)]
fn object_config(
    formatting: &super::formatting::Formatting,
    program: &str,
    (rows_nucleotide, matrix): (bool, ScoringMatrix),
    (sort, view): (ReportSort, PairwiseView),
    links: Option<&Arc<crate::report::html_ids::HtmlLinks>>,
) -> PairwiseConfig {
    PairwiseConfig {
        line_length: formatting.formatting.line_length(),
        show_frame: false,
        program: program.to_string(),
        rows_nucleotide: Some(rows_nucleotide),
        protein_matrix: matrix,
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:423-424
        sort,
        view,
        // Populated per query when `-html` is set (reusing the same `links` so `InitConfig`
        // tracks its first call across queries).
        html: links
            .map(|links| crate::report::html_ids::HtmlReport::new(links, std::iter::empty())),
        unreadable_query: None,
        // The round's heading is the formatter's own (`write_query_preamble` of psiblast's
        // and deltablast's archives); it writes no domain search section.
        section: None,
        unconverted: None,
        global: false,
        table_values: Vec::new(),
        seq_scores: Vec::new(),
        subject_hits: Vec::new(),
        strandless_query_rows: Vec::new(),
        unlettered_segments: Vec::new(),
        seq_align_ids: Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1551
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1577-1588
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1529
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:396
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2302
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:633-636
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1268
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1210-1216
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2002
/// Notes the subject reads of the queries that the report writes (`written`), each query's hits
/// in the one order of its report (`HitOrder`: under `-sorthits` or `-sorthsps` one sort; `table`:
/// the sort, whether the program is TBLASTX, `-num_descriptions`): its description table, where it
/// runs (`table_rows`, `sorted_table`: not under matrix-only scoring nor where its first Seq-align
/// is `type global`), extracts the definition lines of the subject of each line it shows
/// (`described_sources`: each hit's first Seq-align's); its alignment display reads the subject of
/// each HSP of the hits that it shows (`PlannedQuery::num_alignments`) by the HSP's own subject
/// (`displayed_subjects`, `DisplayAlign::subject`: after the sort a hit can hold the Seq-aligns of two
/// runs, and a `-subject` Bioseq whose id matches its run's and a Disc-seg's part are their own
/// subjects), and extracts its definition lines in the pairwise view (`view`, outfmt 0) at each Seq-align that tries a hit's heading
/// (`x_pairwise_par::DisplayedHits`, the writer's rule: not at a Seq-align that the display skips,
/// `skips`, nor in a hit whose first shown Seq-align's id `Match`es that of the one shown last;
/// at each shown one where the heading's title cannot be made or the `-html` registry's read
/// throws, `display_starts` of the source as the writers show it, `shown_sources`, of a
/// `protein` subject or not, `config`'s `html_registry_throws`), and under `-html` at each one of a
/// local subject id whose subject row it reaches, a skipped one or not (`local_rows_read`), but
/// in the merged view of outfmt 1 to 4 only under `-html` for a subject whose row in that view has
/// a local id (`merged_row_ids`: the id through which the view first reached the subject's Bioseq;
/// a self-hit that the view adds without `fPreserveRows`, TBLASTX's and BLASTX's of a minus query
/// frame with letters, has no row of its own), whose taxid its rows ask; else it loads the subject
/// alone (`sources` in the scope `scope`, `LoaderRun::note_subjects_read`).
fn note_shown_subjects_read(
    written: &[PlannedQuery<'_>],
    table: (ReportSort, bool, usize),
    (num_alignments, view, html): (usize, PairwiseView, bool),
    (skips, config, protein): (&DisplaySkips, &PairwiseConfig, bool),
    (sources, shown_sources, scope, loaders): (
        &[SubjectSource],
        &[SourceShown],
        &ScopeBioseqs<'_, '_>,
        &super::tabular::LoaderRun,
    ),
) {
    let (sort, tblastx, num_descriptions) = table;
    let html_throws = config.html_registry_throws();
    for (q, pq) in written.iter().enumerate().filter(|(_, pq)| pq.hits > 0) {
        if loaders.subjects_read() {
            return;
        }
        let num_alignments = pq.num_alignments(num_alignments);
        let order = HitOrder::of(pq, (sort, tblastx));
        // The ids that the display compares (`previousId`): only a sort's hits or runs whose ids
        // can `Match` an earlier run's (`ids_shared`) put a hit after one whose ids it `Match`es.
        let unsorted_ids = std::cell::OnceCell::<Vec<(u32, ParsedSeqId)>>::new();
        let same_ids = |a: usize, b: usize| {
            let ids = match &order {
                HitOrder::Sorted(_, ids) => ids,
                _ if pq.ids_shared => unsorted_ids.get_or_init(|| {
                    let mut ids = Vec::new();
                    pq.shared_seq_align_ids(&mut ids);
                    ids
                }),
                _ => return false,
            };
            crate::report::pairwise::seq_align_ids_match(ids, a, b)
        };
        let starts = |subject: u32| {
            let at = pq.runs[subject as usize] as usize;
            display_starts(&sources[at], &shown_sources[at], protein, html_throws)
        };
        let display = (of_query(&skips.skipped, q), same_ids, starts);
        let shown = displayed_subjects(pq, &order, num_alignments, display);
        let described = if pq.table_rows > 0 || pq.sorted_table {
            described_sources(pq, &order, num_descriptions)
        } else {
            Vec::new()
        };
        let row_ids = if html && view != PairwiseView::Pairwise {
            merged_row_ids(pq, (&shown_aligns(pq, &order, num_alignments), tblastx))
        } else {
            Vec::new()
        };
        let extracts = |&(subject, heads): &(usize, bool)| {
            if view == PairwiseView::Pairwise {
                heads
            } else {
                matches!(row_ids.get(subject), Some(Some(ParsedSeqId::Local(_))))
            }
        };
        let source = |&(subject, _): &(usize, bool)| &sources[pq.runs[subject] as usize];
        loaders.note_subjects_read(
            shown
                .iter()
                .filter(|shown| extracts(shown))
                .map(source)
                .chain(described.iter().map(|&at| &sources[at as usize])),
            SubjectRead::Extracts(scope),
        );
        loaders.note_subjects_read(
            shown.iter().filter(|shown| !extracts(shown)).map(source),
            SubjectRead::Loads,
        );
        if html && view == PairwiseView::Pairwise {
            let before_subject = of_query(&skips.before_subject, q);
            loaders.note_subjects_read(
                local_rows_read(pq, (&order, num_alignments), before_subject)
                    .iter()
                    .map(|&at| &sources[at as usize]),
                SubjectRead::Extracts(scope),
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1268
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// The sources of the subjects whose taxid outfmt 0's display asks under `-html` for their row's
/// local id (`GetTaxidForSeqid`, which extracts the subject's definition lines): at each Seq-align
/// of the first `count` hits of `pq` in the order `order` whose own subject id is local, as
/// `x_PrepareRowData` comes to its subject row, before that row's letters are read. So also at one
/// that the display then skips for a throw of its subject row, but not at one whose throw comes
/// first (`before_subject`: `DisplaySkips::before_subject` of the query), nor at one that is never
/// converted (`PlannedQuery::never_converted`).
fn local_rows_read(
    pq: &PlannedQuery<'_>,
    (order, count): (&HitOrder, usize),
    before_subject: &[usize],
) -> Vec<u32> {
    shown_aligns(pq, order, count)
        .into_iter()
        .filter(|(_, hsp)| {
            matches!(hsp.align().seq_id(1), Ok(ParsedSeqId::Local(_)))
                && before_subject.binary_search(&hsp.at).is_err()
                && pq.never_converted(hsp.at).is_none()
        })
        .map(|(_, hsp)| pq.runs[hsp.subject() as usize])
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// How many headings NCBI's display starts for the subject of the source `source` (`shown`: as the
/// writers show it, `SourceShown`; `protein`: whether the subjects are protein; `html_throws`:
/// `PairwiseConfig::html_registry_throws`), for `note_shown_subjects_read`: none for one that no
/// Bioseq holds (`SubjectSource::NoBioseq`: no handle, no `previousId`); for a query Bioseq or
/// `-subject` Bioseq the writer's count (`report::pairwise::parsed_heading_starts`: one at each
/// Seq-align where its title cannot be made); a database sequence's read builds the class of the
/// definition lines at any read (`SubjectSource::builds_deflines`), so its count decides nothing
/// there: one, or one at each Seq-align where the `-html` registry's read throws.
fn display_starts(
    source: &SubjectSource,
    shown: &SourceShown,
    protein: bool,
    html_throws: bool,
) -> crate::report::x_pairwise_par::HeadingStarts {
    use crate::report::x_pairwise_par::HeadingStarts;
    match (source, shown.parsed.as_deref()) {
        (SubjectSource::NoBioseq(_), _) => HeadingStarts::Never,
        (SubjectSource::Bioseq(_) | SubjectSource::Query(_), Some(parsed)) => {
            crate::report::pairwise::parsed_heading_starts(parsed, protein, html_throws)
        }
        _ if html_throws => HeadingStarts::EachAlignment,
        _ => HeadingStarts::Once,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// The writer's `PairwiseConfig::unreadable_query` for a query of `print_object`: `Some` when
/// NCBI's display cannot read the letters of the query's alignments (`unread`, from
/// `validate_object_hits`), for the line in place of each alignment of outfmt 0 and the
/// query-anchored section's line feed (outfmt 1 to 4), as the search programs write them; a
/// database subject without parsed Seq-ids is named by its OID (`oids`, from `run_values`).
fn unreadable_query(unread: bool, oids: &Option<Arc<[u32]>>) -> Option<UnreadableQuery> {
    unread.then(|| UnreadableQuery {
        oids: oids.clone(),
        program: PROGRAM.into(),
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1494
/// The end of the object at the query `query` whose report stops with `error` (`print_object`'s
/// `stopped`), after the queries before it: the start of its report (with `preamble`, its
/// `Query=` lines, as where one of its Seq-aligns throws; else its heading, then the post of a
/// block that the scope does not resolve, `unresolved_message`), then `error`; the stream's
/// error where a write fails.
fn stopped_query_end(
    out: &mut StreamOut<'_, '_>,
    cell: &SinkCell<'_>,
    section: Option<crate::report::pairwise::SectionHeading>,
    query: &QueryEntry<'_>,
    (preamble, html): (bool, bool),
    error: anyhow::Error,
) -> anyhow::Error {
    let length = usize::try_from(query.length).unwrap_or(0);
    let written = if preamble {
        crate::report::pairwise::write_query_preamble(out, section, &query.title, length, html)
    } else {
        crate::report::pairwise::write_section_heading(out, section)
    };
    if let Err(failed) = written.and_then(|()| out.flush()) {
        return cell.error_of(failed);
    }
    if !preamble {
        cell.post(&crate::ncbi_exception::post_line(
            crate::ncbi_exception::Severity::Error,
            None,
            Some(""),
            &unresolved_message(query),
        ));
    }
    error
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// The sequences of the rows of each planned query by their Bioseqs (`x_IdentifyAlnMixSeq`), once
/// every subject of the object is known: whether each run's subject is the block query's
/// sequence (`PlannedQuery::self_runs`), and the key of each HSP's query row
/// (`PlannedQuery::hsp_queries`, by HSP of `PlannedQuery::display_aligns`).
fn identify_row_sequences(
    planned: &mut [PlannedQuery<'_>],
    queries: &[QueryEntry<'_>],
    lookups: &QueryLookups<'_>,
    subjects: &Subjects<'_>,
    scope: &ScopeBioseqs<'_, '_>,
) {
    for pq in planned {
        let block_query = lookups.entry(queries, pq.block);
        let run_of = |query: &QueryEntry<'_>| {
            pq.runs
                .iter()
                .position(|&at| subjects.sources[at as usize].is_sequence_of(scope, query))
        };
        pq.self_runs = pq
            .runs
            .iter()
            .map(|&at| subjects.sources[at as usize].is_sequence_of(scope, block_query))
            .collect();
        pq.hsp_queries = pq
            .display_aligns()
            .map(|entry| {
                let row = entry.row();
                let query = lookups.entry(queries, row);
                if row == pq.block || query.is_sequence_of(block_query) {
                    SeqKey::Query
                } else if let Some(run) = run_of(query) {
                    SeqKey::Subject(u32::try_from(run).expect("a run index of u32 runs"))
                } else {
                    SeqKey::Row(u32::try_from(row).expect("a row query index below the Seq-aligns"))
                }
            })
            .collect();
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498,1084,1126
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
/// The subjects, by subject index of the object's `sources` sources, whose titles the report may
/// read: those of the hits that it shows (`refuse_shown_titles`, `every_hit` as there) and the
/// `-subject` Bioseqs shown in a hit that are not its first Seq-align's (`PlannedQuery::runs` past
/// `hits`). NCBI makes no title of the others (`BioseqRecords::of`).
fn shown_subjects(planned: &[PlannedQuery<'_>], sources: usize, every_hit: bool) -> Vec<bool> {
    let mut shown = vec![false; sources];
    for pq in planned {
        let reported = if every_hit {
            pq.hits
        } else {
            pq.hits.min(pq.unread_from)
        };
        for &at in pq.runs[..reported].iter().chain(&pq.runs[pq.hits..]) {
            shown[at as usize] = true;
        }
    }
    shown
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498,1084,1126
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
/// The first hit, in the report's order, of a Bioseq whose titles LOSAT does not make
/// (`refusals`, `BioseqRecords::title_refusals`) among the hits that the report shows, refused:
/// NCBI makes a subject's title for its description line (a hit among a query's first
/// `-num_descriptions`) and its alignment heading (among the first `-num_alignments`), so a hit
/// past both (`PlannedQuery::unread_from`) is not refused. Under a sort, and in a PSI-BLAST
/// report (`every_hit`), every hit counts as shown: LOSAT does not know before the writer which
/// hits those are. The walk is over the refused Bioseqs: none where LOSAT makes every title.
fn refuse_shown_titles(
    planned: &[PlannedQuery<'_>],
    refusals: &[super::tabular::TitleRefusal],
    every_hit: bool,
) -> Result<()> {
    for pq in planned {
        let reported = if every_hit {
            pq.hits
        } else {
            pq.hits.min(pq.unread_from)
        };
        let shown = &pq.runs[..reported];
        if let Some((_, what)) = refusals
            .iter()
            .filter_map(|refusal| {
                let first = shown.iter().position(|&at| at as usize == refusal.at)?;
                Some((first, refusal.what))
            })
            .min_by_key(|&(first, _)| first)
        {
            return Err(refused(&format!("a subject Bioseq {what}")));
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:913-917
/// Every subject of a query may print a description line (a superset of those that the counts
/// show: the refusal is the same); checked once per unique subject source (`shown`). A subject
/// that no Bioseq holds (`sources`: `SubjectSource::NoBioseq`), which has no OID or record to
/// name, is `refuse_no_bioseq_lines`'.
fn refuse_description_lines(
    planned: &[PlannedQuery<'_>],
    sources: &[SubjectSource],
    shown: &[SourceShown],
    db: Option<&crate::seqdb::SeqDb>,
    protein_subjects: bool,
) -> Result<()> {
    let source_parsed: Vec<Option<Arc<ParsedSubject>>> = shown
        .iter()
        .zip(sources)
        .map(|(shown, source)| match source {
            SubjectSource::NoBioseq(_) => None,
            _ => shown.parsed.clone(),
        })
        .collect();
    let reported = |q: usize| -> Vec<u32> {
        let mut found = planned[q].runs[..planned[q].hits].to_vec();
        found.dedup();
        found
    };
    match db {
        Some(db) => refuse_described_lines(
            planned.len(),
            reported,
            |q| Ok(reported(q)),
            &source_parsed,
            |_| HitLoad::Loaded,
            |at| shown[at as usize].oid.unwrap_or_else(|| db.oid(0)),
            protein_subjects,
            PROGRAM,
        )?,
        None => refuse_described_records(
            planned.len(),
            reported,
            |q| Ok(reported(q)),
            &source_parsed,
            protein_subjects,
            PROGRAM,
        )?,
    }
    Ok(())
}

/// What NCBI BLAST+ has no defined result for (`Refusal::Undecided`) in the description line of
/// a subject that no Bioseq holds under `-show_gis` (`refuse_no_bioseq_lines`).
pub(super) const UNSET_GI: &str = "the -show_gis GI of the outfmt 0 to 4 description line of a \
     local or SRA subject Seq-id that neither the request nor the database holds, where NCBI \
     BLAST+ reads memory the archive does not decide";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1577-1585
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:392-402
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1352-1357
/// The refusals of the outfmt 0 to 4 description lines of the subjects that no Bioseq holds
/// (`SubjectSource::NoBioseq`) where a description table prints them (`described_sources`; NCBI
/// makes the description info of those lines alone): under `-show_gis` NCBI writes the GI that
/// the info was allocated with, which an empty Bioseq handle never sets
/// (`ParsedSubject::description_gi_unset`; any number, a different one in each run:
/// `Refusal::Undecided`), and a description id longer than 65 bytes it pads without end
/// (`description_line_refusal`). Without such a subject, one pass over the sources.
fn refuse_no_bioseq_lines(
    planned: &[PlannedQuery<'_>],
    sources: &[SubjectSource],
    table: (ReportSort, bool, usize),
    protein_subjects: bool,
) -> Result<()> {
    // The NoBioseq sources whose line is refused: `None` for the unset GI, else the reason.
    let refused_sources: HashMap<u32, Option<String>> = sources
        .iter()
        .enumerate()
        .filter_map(|(at, source)| {
            let SubjectSource::NoBioseq(subject) = source else {
                return None;
            };
            let at = u32::try_from(at).ok()?;
            if subject.description_gi_unset() {
                return Some((at, None));
            }
            crate::algorithm::common::database::description_line_refusal(
                subject,
                HitLoad::Loaded,
                protein_subjects,
            )
            .map(|reason| (at, Some(reason)))
        })
        .collect();
    if refused_sources.is_empty() {
        return Ok(());
    }
    for pq in planned {
        if !pq.runs[..pq.hits]
            .iter()
            .any(|at| refused_sources.contains_key(at))
        {
            continue;
        }
        let order = HitOrder::of(pq, (table.0, table.1));
        let described = described_sources(pq, &order, table.2);
        match described.iter().find_map(|at| refused_sources.get(at)) {
            Some(None) => return Err(Refusal::Undecided(UNSET_GI).into()),
            Some(Some(reason)) => {
                return Err(refused(&format!(
                    "a local or SRA subject Seq-id that neither the request nor the database \
                     holds and that {reason}"
                )))
            }
            None => {}
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:685-690
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1081-1086
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1127
/// The sources (`Subjects::sources`) of the hits of `pq` whose outfmt 0 to 4 description lines
/// the description table prints: its first `-num_descriptions` (`count`) hits where it runs
/// (`table_rows`), under `-sorthits` or `-sorthsps` those after the sort (`sorted_table`, in the
/// order `order`; every hit where the sort does not reach its end here). NCBI's table makes one
/// line of each hit (a stretch of Seq-aligns whose subject ids `Match`) and reads the subject of
/// its first Seq-align only: after the sort that may be another `-subject` Bioseq than its run's
/// (`PlannedQuery::subject_of`), and a run that the sort puts behind another run's hit of the same
/// id is in no line of its own.
fn described_sources(pq: &PlannedQuery<'_>, order: &HitOrder, count: usize) -> Vec<u32> {
    if !pq.sorted_table {
        return pq.runs[..pq.hits.min(pq.table_rows)].to_vec();
    }
    let mut described = Vec::new();
    order.visit(pq, count, |_, hsp, first| {
        if first {
            described.push(pq.runs[hsp.subject() as usize]);
        }
    });
    described
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1973
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3615-3623
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2302
/// The subjects (indices of `runs`) whose Bioseqs the alignment display of the first `count` hits
/// of `pq` reads, in the order `order`, each with whether it reads it for a hit's heading: NCBI
/// keeps every Seq-align of those hits (`PruneSeqalign`, which counts a hit at each Seq-align whose
/// subject id does not `Match` the one before), makes each one's `CAlnVec` of the Bioseq of its own
/// subject id (`DisplayAlign::subject`: its run's, another `-subject` Bioseq whose id matches,
/// `joined_aligns`, or a Disc-seg's part's), and extracts the definition lines of outfmt 0's heading
/// (`x_PrintDefLine`) only at a Seq-align that tries one (`x_pairwise_par::DisplayedHits`, the
/// writer's rule, `QueryGroup::heading`): not at one that its per-Seq-align `try` skips before the
/// heading (`skipped`, indices of `aligns` in order: `DisplaySkips::skipped`), which sets no
/// `previousId`, nor in a hit whose first shown Seq-align's id `Match`es that of the one shown last
/// (`same_ids`, of two indices of `PlannedQuery::display_aligns`); `starts` by subject (`HeadingStarts`). So the heading
/// is at a hit's first Seq-align that the display shows, after the sort maybe a joined Bioseq's
/// (the writer's `QueryGroup::heading_subject`), and a hit whose Seq-aligns are all skipped, or
/// that continues the alignments before, reads its Bioseqs without one. A subject that comes again
/// right after itself in its hit without a heading is given once: its first read is the same read.
fn displayed_subjects(
    pq: &PlannedQuery<'_>,
    order: &HitOrder,
    count: usize,
    (skipped, same_ids, starts): (
        &[usize],
        impl Fn(usize, usize) -> bool,
        impl Fn(u32) -> crate::report::x_pairwise_par::HeadingStarts,
    ),
) -> Vec<(usize, bool)> {
    // The HSPs of the hits in order, and where each hit starts among them.
    let (mut aligns, mut hit_starts) = (Vec::new(), Vec::new());
    order.visit(pq, count, |i, hsp, first| {
        if first {
            hit_starts.push(aligns.len());
        }
        aligns.push((i, hsp));
    });
    hit_starts.push(aligns.len());
    let mut display = crate::report::x_pairwise_par::DisplayedHits::new();
    let (mut shown, mut heads): (Vec<(usize, bool)>, Vec<bool>) = (Vec::new(), Vec::new());
    for bounds in hit_starts.windows(2) {
        let hit = &aligns[bounds[0]..bounds[1]];
        heads.clear();
        heads.resize(hit.len(), false);
        let hsps = hit
            .iter()
            .map(|&(i, hsp)| (hsp.subject(), skipped.binary_search(&hsp.at).is_ok(), i));
        display.next_hit(hsps, &same_ids, &starts, |at| heads[at] = true);
        for (&(_, hsp), &head) in hit.iter().zip(&heads) {
            let subject = hsp.subject() as usize;
            if head || shown.last().is_none_or(|&(last, _)| last != subject) {
                shown.push((subject, head));
            }
        }
    }
    shown
}

/// The hits of one planned query in the order in which its report reads them, each its HSPs
/// in its order (`HitOrder::of`): the one order that its description
/// table (`described_sources`), its alignment display (`displayed_subjects`) and the merged view's
/// merge (`shown_aligns`) take their first hits of.
enum HitOrder {
    /// Without a sort: each run is a hit, its HSPs in the display's order
    /// (`PlannedQuery::display_aligns`, which is in run order).
    Runs,
    /// Under `-sorthits` or `-sorthsps`: the hits after the sort (`sorted_hits`), one of which can
    /// hold the Seq-aligns of two runs, and a run's Seq-aligns can be two hits; with the Seq-align
    /// ids by which the sort's hits were read (`sorted_seq_align_ids`), which the display compares.
    Sorted(Vec<Vec<usize>>, Vec<(u32, ParsedSeqId)>),
    /// Under a sort that does not reach its end here: every run, whatever the count, as `Runs`.
    Every,
}

impl HitOrder {
    /// The order of the hits of `pq` under `sort` (`-sorthits` or `-sorthsps`; whether the program
    /// is TBLASTX): one sort of the query.
    fn of(pq: &PlannedQuery<'_>, (sort, tblastx): (ReportSort, bool)) -> Self {
        if !sort.sorts() {
            return Self::Runs;
        }
        sorted_hits(pq.sort_inputs(&SortFailures::default(), (sort, tblastx)))
            .map_or(Self::Every, |(groups, ids)| Self::Sorted(groups, ids))
    }

    /// Calls `f` with each HSP (with its index of `PlannedQuery::display_aligns`) of the first
    /// `count` hits of `pq`, in order, and whether it is its hit's first: the one whose subject the
    /// table reads (the display's heading is at the hit's first HSP that it shows,
    /// `displayed_subjects`). Under a sort each HSP is its Seq-align: a Disc-seg ends the report or is
    /// refused before the display.
    fn visit<'p, 'a>(
        &self,
        pq: &'p PlannedQuery<'a>,
        count: usize,
        mut f: impl FnMut(usize, DisplayAlign<'p, 'a>, bool),
    ) {
        let runs = match self {
            Self::Sorted(groups, _) => {
                debug_assert!(pq.parts.is_empty() && pq.cut_end == pq.shown_end);
                for group in groups.iter().take(count) {
                    for (k, &at) in group.iter().enumerate() {
                        let hsp = DisplayAlign {
                            pq,
                            at,
                            part: None,
                            first: true,
                        };
                        f(at, hsp, k == 0);
                    }
                }
                return;
            }
            Self::Runs => count,
            Self::Every => usize::MAX,
        };
        let mut previous = None;
        for (i, hsp) in pq.display_aligns().enumerate() {
            let run = hsp.rank();
            if run as usize >= runs {
                break;
            }
            f(i, hsp, previous != Some(run));
            previous = Some(run);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1529
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2000-2072
/// The HSPs (with their indices of `PlannedQuery::display_aligns`) of the first `count` hits
/// (`PlannedQuery::num_alignments`) of the alignment display of `pq` in the order in which the
/// merged view of outfmt 1 to 4 adds them to its merge (`CAlnMix::Add`): those of the hits in the
/// order `order` (under `-sorthits` or `-sorthsps` the sort's; every HSP in its order where the
/// sort does not reach its end here), each hit's in its order, a Disc-seg's parts in its place.
fn shown_aligns<'p, 'a>(
    pq: &'p PlannedQuery<'a>,
    order: &HitOrder,
    count: usize,
) -> Vec<(usize, DisplayAlign<'p, 'a>)> {
    let mut aligns = Vec::new();
    order.visit(pq, count, |i, hsp, _| aligns.push((i, hsp)));
    aligns
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1268
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:214-245
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:178-196
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1191
/// The Seq-id of each subject's row (by its index of `runs`, the sequences past the hits
/// included) in the merged view of outfmt 1 to 4, which the view's local test of a row reads
/// (`CAlnVec::GetSeqId`; `None` for a subject that has no row of its own there or that the HSPs
/// `shown` do not show): the id through which NCBI's merge first reached the subject's Bioseq,
/// over the HSPs in the order it adds them (`shown_aligns`, with their indices of
/// `PlannedQuery::display_aligns`), each one's query row before its subject row. The merge gives
/// each Bioseq the id of the first handle by which it met it (`x_IdentifyAlnMixSeq`), the extra
/// row of a sequence aligned to itself copies that id, and the merged Dense-seg takes its rows'
/// ids. A self-hit (`PlannedQuery::self_runs`), whose Bioseq is the block query's, has that extra
/// row only where a shown Seq-align of it is added with `fPreserveRows` (`merge_adds_rows`); one
/// added otherwise (TBLASTX's, `tblastx`, and BLASTX's of a minus query frame with letters) puts
/// its subject row on the query's own row, and a self-hit with no other has no row of its own.
/// Its row has the id by which the first shown Seq-align names the query in its query row, not
/// the id by which its own Seq-align names the subject; a subject's other row is that of the
/// first HSP whose query row (`PlannedQuery::hsp_queries`) or subject row names its Bioseq.
fn merged_row_ids<'a>(
    pq: &PlannedQuery<'a>,
    (shown, tblastx): (&[(usize, DisplayAlign<'_, 'a>)], bool),
) -> Vec<Option<&'a ParsedSeqId>> {
    let mut ids: Vec<Option<&'a ParsedSeqId>> = vec![None; pq.runs.len()];
    let is_self = |run: usize| pq.self_runs.get(run).copied().unwrap_or(false);
    // The self runs that a shown HSP added with `fPreserveRows` gives a row of their own.
    let mut own_row = vec![false; pq.runs.len()];
    for (_, hsp) in shown {
        let subject = hsp.subject() as usize;
        if is_self(subject) && merge_adds_rows(hsp.align(), tblastx) {
            own_row[subject] = true;
        }
    }
    let self_runs: Vec<usize> = (0..pq.runs.len()).filter(|&run| own_row[run]).collect();
    let mut reach = |run: usize, id: Option<&'a ParsedSeqId>| {
        if let Some(slot @ None) = ids.get_mut(run) {
            *slot = id;
        }
    };
    for &(i, hsp) in shown {
        let query_id = hsp.align().seq_id(0).ok();
        match pq.hsp_queries.get(i).copied().unwrap_or(SeqKey::Query) {
            SeqKey::Query => self_runs.iter().for_each(|&run| reach(run, query_id)),
            SeqKey::Subject(run) => reach(run as usize, query_id),
            SeqKey::Row(_) => {}
        }
        let subject = hsp.subject() as usize;
        if !is_self(subject) || own_row[subject] {
            reach(subject, hsp.align().seq_id(1).ok());
        }
    }
    ids
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2006-2072
/// Whether NCBI's merged view adds the Seq-align `align` with `fPreserveRows`
/// (`query_anchored::AddFlags::of`, the rule of the merged section's `Hsps::add_flags`): not
/// under TBLASTX (`tblastx`), nor where the Dense-seg that the view makes of it
/// (`CreateDensegFromStdseg`) has the first width 3 and a minus first strand (BLASTX in a minus
/// query frame with letters; an HSP of length 0 has no widths). A Seq-align whose Dense-seg the
/// view cannot make (it throws there) adds none.
fn merge_adds_rows(align: &ReadAlign<'_>, tblastx: bool) -> bool {
    let first = if tblastx {
        Some((1, false))
    } else {
        align
            .dense_seg(false)
            .ok()
            .map(|ds| (ds.widths[0], ds.strands[0] == Strand::Minus))
    };
    first
        .is_some_and(|(width, minus)| AddFlags::of(tblastx, width, minus) == AddFlags::PreserveRows)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/include/objtools/align_format/showdefline.hpp:80
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1527-1530
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1556
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1911-1915
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2009
/// The reads of a Std-seg Seq-align `align` (the query's `at`-th, in its run `s_idx`) as
/// `print_object`'s plan meets it (`sort`, `view`, `tblastx`, `-num_descriptions`, and whether
/// NCBI's alignment display takes it, `shown`: its set is `PruneSeqalign`'s, `Prune`): under a
/// sort, which reads every Seq-align, `sorted_std_reads` (into `failed`, for
/// `sorted_conversions`); else where the description table reads its run (`table_reads`), the
/// stops of its ranges (`std_range_stops`; the run's first only, `range_failed`), then its
/// conversion to a Dense-seg (a failure kept in `unconverted`); past the table, the alignment
/// display's conversion of a Seq-align that it takes, whose first exception ends the report
/// (`end`); the display reads no other.
/// An error ends the report after the deferred tables before it (`catch_up_tables`).
fn plan_std_align(
    align: &ReadAlign<'_>,
    (at, s_idx): (usize, usize),
    (sort, view, tblastx): (ReportSort, PairwiseView, bool),
    (num_descriptions, shown): (usize, bool),
    (unconverted, range_failed, end): (
        &mut Option<Stop>,
        &mut bool,
        &mut Option<(usize, crate::ncbi_exception::NcbiException)>,
    ),
    failed: &mut SortFailures,
) -> Result<()> {
    if align.variant() != "std" {
        return Ok(());
    }
    if sort.sorts() {
        return sorted_std_reads(align, at, tblastx, failed);
    }
    let table_reads = s_idx < num_descriptions;
    if table_reads && !*range_failed {
        if let Some(stops) = std_range_stops(align)? {
            *unconverted = stops.into_iter().flatten().next();
            *range_failed = true;
        }
    }
    if unconverted.is_none() && table_reads {
        let converted = align.dense_seg(tblastx);
        // The description table converts without TBLASTX's translation: a Seq-align that only
        // the translation fails is the alignment display's, as below (under a sort,
        // `sorted_conversions` reads its plain conversion).
        let display_only = converted.is_err() && tblastx && align.std_alignment_length().is_ok();
        match converted {
            Ok(_) => {}
            Err(ReadStop::Stop(Stop::Exception(exception))) if display_only => {
                if view != PairwiseView::Pairwise && shown {
                    return Err(refused(
                        "a query-anchored report (1 to 4) of a tblastx archive with a Std-seg \
                         Seq-align that converts to a Dense-seg only without tblastx's \
                         translation",
                    ));
                }
                if end.is_none() && shown && !super::archive::is_serial_exception(&exception) {
                    *end = Some((at, exception));
                }
            }
            Err(_) if display_only => {}
            Err(ReadStop::Stop(stop)) => *unconverted = Some(stop),
            Err(ReadStop::Unsupported(what)) => return Err(refused(what)),
        }
    } else if end.is_none() && unconverted.is_none() && shown {
        // Past the description table, the alignment display converts each Seq-align of its
        // pruned set (`shown`) as it reaches it: the first that throws ends the report there, the
        // later ones are never converted. A stop of another kind is `validate_object_hits`'s.
        if let Err(ReadStop::Stop(Stop::Exception(exception))) = align.dense_seg(tblastx) {
            if !super::archive::is_serial_exception(&exception) {
                *end = Some((at, exception));
            }
        }
    }
    Ok(())
}

/// The parsed subject of a run (or of a Bioseq joined in a run's hit, `JoinedBioseqs`) of the
/// source `shown` whose first Seq-align's subject id is `id`: the source's, but for a source that
/// no Bioseq holds (`scope_finds_none`) whose parsed id is another text of `id` (`lcl|nowhere` of
/// `lcl|NOWHERE`, one `FoundKey`), the subject of `id` alone: NCBI's description line and its
/// line in place of an alignment name each Seq-align's own id (showalign.cpp:1976-1981).
#[inline]
fn run_parsed(shown: &SourceShown, id: &ParsedSeqId) -> Option<Arc<ParsedSubject>> {
    match &shown.parsed {
        Some(parsed) if parsed.scope_finds_none() && parsed.alignment_id() != id => Some(Arc::new(
            ParsedSubject::no_bioseq(id.clone()).showing_gis(parsed.shows_gis()),
        )),
        parsed => parsed.clone(),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
/// Under `-sorthits` or `-sorthsps`, the reads of the Std-seg Seq-align `align` (the query's
/// `at`-th) that fail, which the sort and the report reach in their own order
/// (`sorted_conversions`), into `failed`: the stops of its rows' ranges (`std_range_stops`, into
/// `range_failures`), then its conversion to a Dense-seg (TBLASTX's `tblastx`): its stop (into
/// `failures`) or a conversion that LOSAT does not write (into `unsupported`). The one owner of
/// these for the plan (`plan_std_align`) and for the hits that the report reads
/// (`sorted_read_hits`). (Inlined: read per Std-seg Seq-align of a sorted query.)
#[inline(always)]
fn sorted_std_reads(
    align: &ReadAlign<'_>,
    at: usize,
    tblastx: bool,
    failed: &mut SortFailures,
) -> Result<()> {
    if let Some(stops) = std_range_stops(align)? {
        failed.range_failures.push((at, stops));
    }
    match align.dense_seg(tblastx) {
        Ok(_) => {}
        Err(ReadStop::Stop(stop)) => failed.failures.push((at, stop)),
        Err(ReadStop::Unsupported(what)) => failed.unsupported.push((at, what)),
    }
    Ok(())
}

/// The values of the runs of the query `pq`'s report as its writers read them: the titles, parsed
/// subjects (each that of its hit, `PlannedQuery::subjects_parsed`) and sources of the runs'
/// subjects as shown (`shown`), into the three buffers; the OIDs of a database's subjects.
fn run_values(
    pq: &PlannedQuery<'_>,
    shown: &[SourceShown],
    db: Option<&crate::seqdb::SeqDb>,
    (titles, parsed, sources): (
        &mut Vec<Arc<[u8]>>,
        &mut Vec<Option<Arc<ParsedSubject>>>,
        &mut Vec<SourceTaxname>,
    ),
) -> Option<Arc<[u32]>> {
    let runs = &pq.runs;
    let of = |at: &u32| &shown[*at as usize];
    titles.clear();
    titles.extend(runs.iter().map(|at| Arc::clone(&of(at).title)));
    parsed.clear();
    parsed.extend(pq.subjects_parsed(shown));
    sources.clear();
    sources.extend(runs.iter().map(|at| of(at).source.clone()));
    db.map(|db| {
        runs.iter()
            .map(|at| of(at).oid.unwrap_or_else(|| db.oid(0)).get())
            .collect()
    })
}

/// The ends of a query's hits (by rank, of its `hits`) that its writer keeps and of those whose
/// alignments it decodes (`build_query_hits`' `keep_s_idx_end` and `align_s_idx_end`): every hit
/// where the report sorts them or is psiblast's (`sorts`), else those that the description table
/// (`num_descriptions`) and the alignments (`num_alignments`, the query's writer's:
/// `PlannedQuery::num_alignments`) show, and at least one where hits exist, so that
/// `-num_descriptions 0 -num_alignments 0` does not report "No hits found" (the runs are the
/// writer's hits, `refuse_writer_groups`); no alignment for the query-anchored views (`view`),
/// whose writer reads the Seq-aligns itself, nor for a query whose letters NCBI's display cannot
/// read (`unread`, from `validate_object_hits`): the display reads no letters of its alignments.
fn written_hits(
    [num_descriptions, num_alignments]: [usize; 2],
    sorts: bool,
    view: PairwiseView,
    (hits, unread): (usize, bool),
) -> (usize, usize) {
    let (keep, align) = if sorts {
        (usize::MAX, usize::MAX)
    } else {
        let keep_hits = num_descriptions.max(num_alignments).max(1);
        (keep_hits.min(hits), num_alignments.min(hits))
    };
    (
        keep,
        if view == PairwiseView::Pairwise && !unread {
            align
        } else {
            0
        },
    )
}

/// Swaps the runs' parsed subjects and sources (`parsed`, `sources`) with those of the reports
/// whose writers read them there (BLASTN's, TBLASTX's): into them before a query's write, back
/// after it.
fn swap_run_values(
    (blastn, tblastx): (
        Option<&mut BlastnPairwiseReport>,
        Option<&mut TblastxPairwiseReport>,
    ),
    parsed: &mut Vec<Option<Arc<ParsedSubject>>>,
    sources: &mut Vec<SourceTaxname>,
) {
    if let Some(report) = blastn {
        std::mem::swap(&mut report.parsed_subjects, parsed);
        std::mem::swap(&mut report.subject_sources, sources);
    }
    if let Some(report) = tblastx {
        std::mem::swap(&mut report.parsed_subjects, parsed);
        std::mem::swap(&mut report.subject_sources, sources);
    }
}

/// The HTML links of a query's report: the OIDs of its runs' database subjects, and the local id
/// `Subject_N` of each run's Bioseq that the search names (NCBI's anchor and id link).
fn html_report(
    links: &Arc<crate::report::html_ids::HtmlLinks>,
    db: Option<&crate::seqdb::SeqDb>,
    runs: &[u32],
    shown: &[SourceShown],
) -> crate::report::html_ids::HtmlReport {
    crate::report::html_ids::HtmlReport::new(
        links,
        db.into_iter().flat_map(|db| {
            runs.iter()
                .map(move |&at| shown[at as usize].oid.unwrap_or_else(|| db.oid(0)))
        }),
    )
    // A Bioseq's local id `Subject_N` (NCBI's anchor and id link) is the search's.
    .with_record_ids(
        runs.iter()
            .map(|&at| {
                shown[at as usize]
                    .parsed
                    .as_deref()
                    .filter(|subject| subject.shown_as_record())
                    .map(|subject| subject.alignment_id().clone())
            })
            .collect(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:131-154
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:533-552
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:363-370,402-416
/// The report's database lines: the database as it is now (`None` for `-subject` Bioseqs), with
/// the archive's filtering algorithm (`Masked using:`), which `opened_database` found in every
/// name's database; and the number of sequences and letters that the report shows of the
/// `-subject` Bioseqs (`FillScanModeBlastDbInfo`: their number and their total length cast to
/// an `int`, no name).
fn database_lines(
    db: Option<&crate::seqdb::SeqDb>,
    filtering_id: Option<i32>,
    subject_bioseqs: &[crate::report::archive::read::request::Bioseq<'_>],
) -> Result<(Option<PairwiseDatabase>, i64, i64)> {
    let filtering = filtering_id.filter(|&id| id != -1);
    let database: Option<PairwiseDatabase> = match (db, filtering) {
        (Some(db), Some(id)) => {
            let shown = db
                .name_mask_details(id)
                .map_err(|_| refused("a filtering algorithm that the database does not hold"))?;
            Some(pairwise_database_masked(db, Some(&shown)))
        }
        (db, _) => db.map(pairwise_database),
    };
    let (num_sequences, total_letters) = {
        let total: i64 = subject_bioseqs
            .iter()
            .map(|bioseq| bioseq.length().unwrap_or(0))
            .fold(0i64, i64::wrapping_add);
        (subject_bioseqs.len() as i64, i64::from(total as i32))
    };
    Ok((database, num_sequences, total_letters))
}

/// Writes the object's prolog (the program's: `write_blastn_pairwise_prolog`,
/// `write_tblastn_pairwise_prolog`, `write_tblastx_pairwise_prolog` or
/// `write_blastp_pairwise_prolog`).
fn write_prolog(
    out: &mut StreamOut<'_, '_>,
    config: &PairwiseConfig,
    warnings: &mut QueryWarnings<'_>,
    blastn_report: Option<&BlastnPairwiseReport>,
    translated: Option<Translated>,
    blastp_report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(out);
    let html = config
        .html_links()
        .map(|links| (links, warnings.html_posts_sink()));
    match blastn_report {
        Some(report) => write_blastn_pairwise_prolog(
            &mut buffered,
            crate::wording::REPORT_VERSION,
            report.intro,
            &report.database_name,
            report.database_num_sequences,
            report.database_total_letters,
            report.database.as_ref(),
            html,
        )?,
        None if translated == Some(Translated::Tblastx) => write_tblastx_pairwise_prolog(
            &mut buffered,
            &blastp_report.version,
            &blastp_report.database_name,
            blastp_report.database_num_sequences,
            blastp_report.database_total_letters,
            database,
            html,
        )?,
        None if translated == Some(Translated::Blastx) => write_blastx_prolog(
            &mut buffered,
            &config.program.to_ascii_uppercase(),
            blastp_report,
            database,
            html,
        )?,
        None if translated == Some(Translated::Tblastn) => write_tblastn_pairwise_prolog(
            &mut buffered,
            &config.program.to_ascii_uppercase(),
            &blastp_report.version,
            &blastp_report.database_name,
            blastp_report.database_num_sequences,
            blastp_report.database_total_letters,
            database,
            html,
        )?,
        None => write_blastp_pairwise_prolog(
            &mut buffered,
            &blastp_report.version,
            &config.program,
            &blastp_report.database_name,
            blastp_report.database_num_sequences,
            blastp_report.database_total_letters,
            database,
            html,
        )?,
    }
    buffered.flush()
}

/// Writes `range` of queries (typically one query `q..q + 1`, or `0..0` for an empty object's
/// epilog) through the writer of the object's rows (`rows`, `object_rows`), appending the
/// program's (`program`) epilog when `epilog` is set.
#[allow(clippy::too_many_arguments)]
fn write_query_range(
    hits: &[PairwiseHit],
    range: Range<usize>,
    epilog: bool,
    out: &mut StreamOut<'_, '_>,
    config: &PairwiseConfig,
    warnings: &mut QueryWarnings<'_>,
    loads: &HitLoads,
    blastn_report: Option<&mut BlastnPairwiseReport>,
    blastn_queries: &[BlastnPairwiseQuery],
    (program, rows): (Option<Translated>, Option<Translated>),
    tblastx: Option<(&mut TblastxPairwiseReport, &[TblastxPairwiseQuery])>,
    blastx: Option<&BlastxPairwiseOptions>,
    blastp_report: &BlastpPairwiseReport,
    blastp_queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: &[Arc<[u8]>],
    run_parsed: &[Option<Arc<ParsedSubject>>],
    subject_sources: &[SourceTaxname],
    subject_oids: Option<&[u32]>,
    database: Option<&PairwiseDatabase>,
    psi_task: bool,
    round_number: u32,
    anchored: Option<&dyn ReportSequences>,
    row_masks: Option<&[crate::report::query_anchored::HspMasks]>,
) -> io::Result<()> {
    // BLASTX's or TBLASTN's Seq-aligns of a file whose first object is a BLASTN archive: that
    // program's writer shows the HSPs (with BLASTN's display flags,
    // `PairwiseConfig::nucleotide_display`), BLASTN's report writes the epilog.
    let mut blastn_epilog = None;
    if let Some(report) = blastn_report {
        report.epilog = epilog;
        if matches!(rows, Some(Translated::Blastx | Translated::Tblastn)) {
            blastn_epilog = Some(report);
        } else {
            return write_blastn_pairwise_report(
                hits,
                out,
                config,
                blastn_queries,
                range,
                subject_titles,
                report,
                None,
                Some(warnings),
                None,
                anchored,
                row_masks,
                loads,
                crate::report::pairwise::FoundRecords::default(),
            );
        }
    }
    if let Some((report, queries)) = tblastx {
        report.epilog = epilog;
        // The writer's epilog follows the last of its queries (`query_range.end`).
        let end = range.end;
        return write_tblastx_pairwise_report(
            hits,
            out,
            config,
            &queries[..end],
            range,
            subject_titles,
            report,
            database,
            None,
            Some(warnings),
            None,
            anchored,
            row_masks,
            loads,
        );
    }
    // The writer's own epilog where the rows are the program's; else the program's follows it.
    let own_epilog = epilog && rows == program;
    let other_epilog = (epilog && rows != program).then_some(program);
    let html = config.html.is_some();
    if let (Some(Translated::Blastx), Some(options)) = (rows, blastx) {
        // The writer has no query range: the range's queries are its queries (their hits'
        // `q_idx` from 0, `query_name` their `Query=` texts), its subjects the query's runs with
        // their description lines (`database_description_label`, as the search's), a `-db`
        // report's through `database`, a `-subject` report's as records.
        let labels: Vec<crate::report::pairwise::DescriptionLabel> = subject_titles
            .iter()
            .enumerate()
            .map(|(s_idx, title)| {
                crate::report::pairwise::database_description_label(
                    title,
                    crate::report::pairwise::stored_source(
                        subject_sources,
                        u32::try_from(s_idx).unwrap_or(u32::MAX),
                    ),
                    run_parsed.get(s_idx).and_then(Option::as_deref),
                    true,
                    false,
                )
            })
            .collect();
        let record_titles: Vec<&[u8]> = match database {
            Some(_) => Vec::new(),
            None => subject_titles.iter().map(|title| &title[..]).collect(),
        };
        write_blastx_pairwise_report(
            hits,
            out,
            Some(warnings),
            config,
            &blastp_queries[range],
            &labels,
            blastp_report,
            options,
            database.map(|db| {
                (
                    db,
                    subject_titles,
                    run_parsed,
                    subject_sources,
                    subject_oids,
                )
            }),
            if database.is_some() { &[] } else { run_parsed },
            &record_titles,
            None,
            None,
            0,
            anchored,
            None,
            row_masks,
            loads,
        )?;
        if own_epilog {
            write_blastx_epilog(out, blastp_report, options, database, config.html.is_some())?;
        }
        if let Some(report) = blastn_epilog {
            return write_blastn_epilog(
                out,
                config,
                blastn_queries,
                subject_titles,
                report,
                warnings,
                (anchored, row_masks, loads),
            );
        }
        return write_program_epilog(out, other_epilog, blastx, blastp_report, database, html);
    }
    if rows == Some(Translated::Tblastn) {
        // The writer has no query range: the range's queries are its queries (their hits'
        // `q_idx` from 0).
        let shown = range.len();
        write_tblastn_pairwise_report(
            hits,
            out,
            config,
            &blastp_queries[range.clone()],
            &query_titles[range],
            &vec![true; shown],
            &vec![false; shown],
            subject_titles,
            run_parsed,
            subject_sources,
            blastp_report,
            database,
            None,
            Some(warnings),
            own_epilog,
            anchored,
            row_masks,
            loads,
            subject_oids,
        )?;
        if let Some(report) = blastn_epilog {
            return write_blastn_epilog(
                out,
                config,
                blastn_queries,
                subject_titles,
                report,
                warnings,
                (anchored, row_masks, loads),
            );
        }
        return write_program_epilog(out, other_epilog, blastx, blastp_report, database, html);
    }
    if psi_task {
        write_psiblast_round_report(
            hits,
            range,
            out,
            config,
            blastp_queries,
            query_titles,
            subject_titles,
            run_parsed,
            subject_sources,
            subject_oids,
            loads,
            blastp_report,
            database,
            None,
            Some(warnings),
            ReportRound {
                number: round_number,
                found_before: None,
            },
            anchored,
            crate::report::pairwise::FoundRecords::default(),
        )?;
        if epilog {
            write_psiblast_epilog(out, blastp_report, database, config.html.is_some())?;
        }
        return Ok(());
    }
    write_blastp_pairwise_window(
        hits,
        range,
        out,
        config,
        blastp_queries,
        query_titles,
        subject_titles,
        run_parsed,
        subject_sources,
        subject_oids,
        blastp_report,
        None,
        database,
        None,
        Some(warnings),
        own_epilog,
        None,
        anchored,
        row_masks,
        loads,
        crate::report::pairwise::FoundRecords::default(),
    )?;
    write_program_epilog(out, other_epilog, blastx, blastp_report, database, html)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2004
/// Whether a subject that a sequence holds is in two of a query's hits (`runs`, the hits' first
/// sources, and the `-subject` Bioseqs `joined` shown in them, as `CAlnMix` makes one sequence per
/// Bioseq whichever hit shows it: NCBI BLAST+ 2.17.0 on a Bioseq shown in the hit of another whose
/// ids match and the first of a later hit shows its longer segment's row first, review 17 B1 of
/// line DBID), and the refusal of the query's report in `view` (`refuse_bioseq_in_hits`): where two
/// of the hits that the query-anchored display shows hold the subject (`shown_hits`, by hit, asked
/// in those views alone; `None` where the sort does not reach its end: every hit).
/// A subject that no sequence holds (`SubjectSource::NoBioseq`) has no Bioseq of which NCBI makes
/// rows (its query-anchored display mixes only the Seq-aligns whose subject a sequence holds), so
/// it is not counted as held. Under a sort, the writer reads the hits again by their Seq-align ids
/// as NCBI does (`x_pairwise_par::hit_continues`), joining the hits of one id that the sort puts
/// next to each other, whichever Bioseq or source they show. No query-anchored view shows a hit
/// that `-sorthsps` splits (ids of it that do not match put next to each other): NCBI reads that
/// option in outfmt 0 alone (`PairwiseView::report_sort`).
fn hits_of_one_subject(
    (runs, joined): (&[u32], &JoinedBioseqs<'_>),
    sources: &[SubjectSource],
    view: PairwiseView,
    shown_hits: impl FnOnce() -> Option<Vec<bool>>,
) -> (bool, Result<()>) {
    let held = |source: u32| {
        !matches!(
            sources.get(source as usize),
            Some(SubjectSource::NoBioseq(_))
        )
    };
    let held_hits = || {
        runs.iter()
            .copied()
            .enumerate()
            .chain(joined.hit_sources())
            .filter(move |&(_, source)| held(source))
    };
    let held_in_hits = bioseq_in_hits(held_hits());
    // The query-anchored rows join only the hits that the display shows (`shown_hits`):
    // NCBI BLAST+ 2.17.0 shows a Disc-seg's part on a subject whose own hit the
    // `-num_alignments` cut drops (line WQA item D43-discqa, `q_s7s1` with 2), and under
    // `-sorthits` the first hits of the sorted order (`nb_aba_x4` with `-sorthits 3`).
    let apart_in_rows = held_in_hits
        && view != PairwiseView::Pairwise
        && shown_hits().is_none_or(|shown| {
            bioseq_in_hits(held_hits().filter(|&(hit, _)| shown.get(hit) == Some(&true)))
        });
    (held_in_hits, refuse_bioseq_in_hits(apart_in_rows))
}

/// Whether one subject is in several of a query's hits: `hit_sources` gives (hit, source) pairs,
/// each hit's first Seq-align's (`PlannedQuery::runs`) and the `-subject` Bioseqs shown in it
/// (`JoinedBioseqs::hit_sources`), or those of them that a sequence holds.
fn bioseq_in_hits(hit_sources: impl IntoIterator<Item = (usize, u32)>) -> bool {
    let mut in_hits: Vec<(u32, usize)> = hit_sources
        .into_iter()
        .map(|(hit, source)| (source, hit))
        .collect();
    in_hits.sort_unstable();
    in_hits.dedup();
    in_hits.windows(2).any(|pair| pair[0].0 == pair[1].0)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-262
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:160-180
/// Refuses the reports in which one Bioseq in two of a query's hits (ids of it that do not match,
/// other hits between them, or a `-subject` Bioseq shown in the hit of another whose ids match and
/// in a hit of its own: `bioseq_in_hits`; `PlannedQuery::hits_by_runs`) does not stay in the hits
/// that LOSAT shows: the query-anchored formats (`apart_in_rows`, -outfmt 1 to 4), whose rows
/// NCBI's `CAlnMix` makes per Bioseq (`x_IdentifyAlnMixSeq`: one sequence of all the Bioseq's hits,
/// whose first row takes the segment that its sort by length places first; LOSAT's rows are per
/// hit, in the hits' order: NCBI BLAST+ 2.17.0 on the hits AB000011, AB000013, `lcl|nowhere`,
/// AB000013 of a database, whose second AB000013 segment is the longer, shows it first; review 16
/// B1 of line DBID ad-DBID-96). The pairwise format shows each hit as NCBI does, sorted too: the
/// sorts (`-sorthits`, `-sorthsps` 1 to 4) join the Seq-aligns of matching ids that follow each
/// other, which the writer does by their ids (`x_pairwise_par::hit_continues`; NCBI BLAST+ 2.17.0
/// on an archive of the ids `gb||LOCN`, `sp|P99999.1|OTHER` and `gb|XY000002.2|LOCN` with
/// `-sorthits 4`, review 3 S1 of line DBID s7wk-a11, and on the runs of one id that `-sorthits 1`
/// puts next to each other, line WQA D63-sh1), and a hit that the sort starts with a Seq-align of
/// a `-subject` Bioseq shown in it is titled by that Bioseq where NCBI's is
/// (`x_pairwise_par::QueryGroup::description_subject`, `heading_subject`).
fn refuse_bioseq_in_hits(apart_in_rows: bool) -> Result<()> {
    if apart_in_rows {
        return Err(refused(
            "a query with one subject Bioseq in two hits, whose query-anchored rows NCBI BLAST+ \
             makes per Bioseq",
        ));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1750-1757
/// Refuses an object whose report would show a query's Seq-aligns in other hits than NCBI's, which
/// joins those of one subject id run (`CSeq_id::Match` of the Seq-aligns that follow each other:
/// `PlannedQuery::runs`, the plan's hit of each Seq-align `align_s_idx`): the writers join the
/// subjects whose hits follow each other by `pairwise::subject_joins` of their parsed Seq-ids
/// and plan hits (`QueryGroup::new`, `x_pairwise_par::shown_subjects`, `PairwiseConfig::joins`),
/// here of each HSP's own subject (`PlannedQuery::display_aligns`: a part of discontinuous
/// segments is an HSP of its Seq-align's hit; `PlannedQuery::subjects_parsed`, `subject_hits`).
/// Past it the runs are the writer's hits: the plan's counts, sorts and reads take a run as a hit.
fn refuse_writer_groups(planned: &[PlannedQuery<'_>], shown: &[SourceShown]) -> Result<()> {
    for pq in planned {
        let parsed: Vec<Option<Arc<ParsedSubject>>> = pq.subjects_parsed(shown).collect();
        let subject_hits: Vec<u32> = pq.subject_hits().collect();
        let (joins, _) = subject_joins(&parsed, &subject_hits);
        let hits = crate::report::x_pairwise_par::shown_subjects(
            pq.display_aligns().map(DisplayAlign::subject),
            joins,
        );
        if !hits
            .into_iter()
            .eq(pq.display_aligns().map(DisplayAlign::rank))
        {
            return Err(refused(
                "Seq-aligns whose subjects LOSAT's report would show in other hits than NCBI \
                 BLAST+, which joins the Seq-aligns of matching subject ids that follow each other",
            ));
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1850-1862
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2006-2015
/// The writer of an archive object's HSPs (`Translated` of its rows' widths, `None` for rows of
/// width 1) and whether its rows are those of an untranslated nucleotide query (a BLASTN
/// Seq-align, whatever the program: its display flags are the program's, `PairwiseConfig::
/// nucleotide_display`): NCBI's `blast_formatter` formats every object with the first object's program
/// (`program`: the prolog, the epilog, the genetic codes `codes` and the Std-seg conversion) and
/// shows each Seq-align by its own rows' widths (NCBI BLAST+ 2.17.0, two archives in one file,
/// review R-4C-1 of line RG-F3). An object is one search, whose Seq-aligns share their widths:
/// the first HSP of the display that converts decides (`display_aligns`: the parts of
/// discontinuous segments in their place; a Std-seg of rows without widths decides nothing). The
/// program's writer stays for TBLASTX and psiblast (`keep`). Rows of a translated subject whose
/// genetic code is 0 (a TBLASTN object under BLASTX, BLASTP or BLASTN) get TBLASTN's writer, whose
/// display of each HSP stops at that code (`untranslatable`).
fn object_rows(
    planned: &[PlannedQuery<'_>],
    queries: &[QueryEntry<'_>],
    program: Option<Translated>,
    nucleotide: bool,
    keep: bool,
) -> (Option<Translated>, bool) {
    if keep || program == Some(Translated::Tblastx) {
        return (program, nucleotide);
    }
    planned
        .iter()
        .enumerate()
        .find_map(|(q, pq)| {
            pq.display_aligns().find_map(|entry| {
                let ds = entry.align().dense_seg(false).ok()?;
                match ds.widths {
                    [1, 1] if ds.translated => None,
                    [1, 1] => Some((None, queries[q].nucleotide())),
                    [3, 1] => Some((Some(Translated::Blastx), false)),
                    [1, 3] => Some((Some(Translated::Tblastn), false)),
                    _ => None,
                }
            })
        })
        .unwrap_or((program, nucleotide))
}

/// Whether the object's HSPs are written by BLASTP's writer: untranslated protein rows (`rows`
/// of `object_rows` `None`, neither the program's nor the rows' queries nucleotide), whose query
/// Bioseq may be one whose every read throws (`read_query_bioseq`).
fn protein_rows(rows: Option<Translated>, nucleotide: bool, rows_nucleotide: bool) -> bool {
    rows.is_none() && !nucleotide && !rows_nucleotide
}

/// Whether NCBI's display cannot translate a row of the widths `widths`: a row of width 3 whose
/// genetic code names no table (`GeneticCodes::display`; the database's 0 under BLASTX, BLASTP
/// and BLASTN, whose objects' TBLASTN rows a file of two archives gives, review R-4C-1 of line
/// RG-F3). Outfmt 0 then skips each HSP in its own `try` (`PairwiseEdge::NullbSkipTranslate`), and
/// the query-anchored section stops at the same code (`aln_vec::UnknownGeneticCode`); the
/// description table and the sorts read the Seq-align's scores and ranges alone.
fn untranslatable(widths: [u32; 2], codes: &GeneticCodes) -> bool {
    (0..2).any(|row| widths[row] == 3 && codes.display(row).is_none())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3966
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2093-2110
/// The row at whose letters' read the display of the alignment `aln`, whose row `row` reads the
/// Bioseq `key(row)`, throws, `None` where every row reads (`LetterCache::read_map_rows`:
/// `x_PrepareRowData`'s `GetWholeAlnSeqString` of each row, its first step, before the display
/// writes anything of the alignment; on the display's map, `aln`, whose anchor in outfmt 1 and 2
/// leaves the insertions' letters to the reads of each block of lines, `x_DoFills`), which NCBI's
/// `catch` takes: outfmt 0's per-HSP `try` writes `Sequence with id <id> no longer exists in
/// database...alignment skipped` in place of the HSP (`PairwiseEdge::NullbSkipTranslate`,
/// `UnreadRows`), a query-anchored section's per-group `try` writes the group's heading alone
/// (`query_anchored::unread_groups`). Asked where a Bioseq of the display does not read whole
/// (`validate_object_hits`); at `None` (the reads do not throw: NCBI writes the alignment, or in
/// outfmt 1 and 2 its blocks up to one whose insertion's read throws) the caller refuses, as
/// LOSAT's writer reads its Bioseqs' letters whole (`letters_refusal`), and a read that LOSAT
/// refuses is the error.
fn rows_unread<'r>(
    letters: &LetterCache<'r>,
    aln: &AlnMap<'_>,
    scope: &ScopeBioseqs<'_, 'r>,
    key: impl Fn(usize) -> Option<BioseqKey>,
) -> Result<Option<usize>> {
    match letters.read_map_rows(aln, scope, key) {
        Err((row, LetterEnd::Exception(_))) => Ok(Some(row)),
        Err((_, LetterEnd::Refusal(error))) => Err(error),
        Ok(()) => Ok(None),
    }
}

/// BLASTN's epilog after another program's writer showed the HSPs of a file whose first object is a
/// BLASTN archive (`write_query_range`): BLASTN's writer of no query, whose epilog follows the
/// last of the queries (`report.epilog`).
fn write_blastn_epilog(
    out: &mut StreamOut<'_, '_>,
    config: &PairwiseConfig,
    blastn_queries: &[BlastnPairwiseQuery],
    subject_titles: &[Arc<[u8]>],
    report: &mut BlastnPairwiseReport,
    warnings: &mut QueryWarnings<'_>,
    (anchored, row_masks, loads): (
        Option<&dyn ReportSequences>,
        Option<&[crate::report::query_anchored::HspMasks]>,
        &HitLoads,
    ),
) -> io::Result<()> {
    if !report.epilog {
        return Ok(());
    }
    write_blastn_pairwise_report(
        &[],
        out,
        config,
        blastn_queries,
        blastn_queries.len()..blastn_queries.len(),
        subject_titles,
        report,
        None,
        Some(warnings),
        None,
        anchored,
        row_masks,
        loads,
        crate::report::pairwise::FoundRecords::default(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2249-2288
/// The epilog of the program `program` (`Some` where the writer of the object's rows was another
/// program's and wrote none, `object_rows`): BLASTX's and RPSTBLASTN's (`blastx`), or BLASTP's
/// and TBLASTN's.
fn write_program_epilog(
    out: &mut StreamOut<'_, '_>,
    program: Option<Option<Translated>>,
    blastx: Option<&BlastxPairwiseOptions>,
    blastp_report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    match (program, blastx) {
        (None, _) => Ok(()),
        (Some(Some(Translated::Blastx)), Some(options)) => {
            write_blastx_epilog(out, blastp_report, options, database, html)
        }
        (Some(_), _) => write_blastp_epilog(out, blastp_report, database, html),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1947-1955
/// A subject that the prefetch does not load is loaded where the report reads it first in the
/// run (its description line, else its alignment's heading), after the prefetch's loads and the
/// reports before: the texts of those loads, by query, as the search programs place them
/// (`QueryGroup::read_order` of the writer's rows, groups and sort; `subject_read_texts`).
fn object_query_reads<'r>(
    db: Option<&crate::seqdb::SeqDb>,
    prefetched_subjects: usize,
    planned: &[PlannedQuery<'_>],
    queries: &[QueryEntry<'r>],
    lookups: &QueryLookups<'r>,
    sources: &[SubjectSource],
    shown: &[SourceShown],
    scope: &ScopeBioseqs<'_, 'r>,
    inputs: &ObjectInputs<'_>,
    codes: &GeneticCodes,
    letters: &mut LetterCache<'r>,
    scratch: &mut HspScratch,
    view: PairwiseView,
    formatting: &super::formatting::Formatting,
    (nucleotide, rows_nucleotide): (bool, bool),
    rows: Option<Translated>,
    matrix: ScoringMatrix,
) -> Result<Vec<crate::report::query_warnings::QueryReads>> {
    let mut query_reads = Vec::new();
    let Some(db) = db.filter(|db| {
        sources.len() > prefetched_subjects && inputs.taxdb.subject_reads_can_post(db)
    }) else {
        return Ok(query_reads);
    };
    let reading = view.reading(
        formatting.formatting.report_sort(),
        formatting.counts.shown(),
    );
    let mut loaded = vec![false; sources.len()];
    let mut hits = Vec::new();
    let mut seq = Vec::new();
    let mut strandless = Vec::new();
    let mut unlettered = Vec::new();
    for pq in planned {
        build_query_hits(
            pq,
            queries,
            lookups,
            sources,
            shown,
            scope,
            inputs,
            codes,
            letters,
            scratch,
            (nucleotide, rows_nucleotide),
            rows,
            matrix,
            (usize::MAX, 0),
            None,
            // No HSP's letters are read here.
            &[],
            (&mut hits, &mut seq, &mut strandless, &mut unlettered),
        )?;
        let scores = |i: usize| {
            crate::report::hit_sort::HspScores::of(&hits[i])
                .with_seq_scores(crate::report::hit_sort::given_seq_scores(&seq, i))
        };
        let loads: Vec<_> = pairwise_reads(pq, shown, scores, reading)
            .subjects()
            .into_iter()
            .filter_map(|key| {
                let at = pq.runs[key] as usize;
                let first = at >= prefetched_subjects && !std::mem::replace(&mut loaded[at], true);
                let (ordinal, parsed) = database_load(&sources[at])?;
                first.then_some((key as u32, ordinal, parsed))
            })
            .collect();
        query_reads.push(subject_read_texts(
            db,
            inputs.taxdb,
            loads,
            (
                RowLookups::None,
                &crate::algorithm::common::database::nothing_found,
            ),
            PROGRAM,
        )?);
    }
    Ok(query_reads)
}

/// The letters of each subject source's database sequence that `validate_object_hits` has
/// checked (from the least `from` to the greatest `to` of the rows' `row_extent` so far), by
/// subject source; `None` before its first. Each
/// position is held in 4 bytes as dev's `(u32, u32)` was, by the one owner
/// [`subject_pos::narrow`](crate::core::subject_pos::narrow) (cells `2 * source` and
/// `2 * source + 1`; a position of 2^32 - 2 or more in `wide`, empty for every ordinary input).
struct CheckedExtents {
    stored: Vec<Option<[u32; 2]>>,
    wide: WidePositions,
}

impl CheckedExtents {
    /// No range read yet of each of `sources` subject sources.
    fn new(sources: usize) -> Self {
        CheckedExtents {
            stored: vec![None; sources],
            wide: WidePositions::default(),
        }
    }

    /// The range read of subject source `source`.
    fn get(&self, source: usize) -> Option<(u64, u64)> {
        self.stored[source].map(|[from, to]| {
            (
                self.wide.decode(2 * source, from),
                self.wide.decode(2 * source + 1, to),
            )
        })
    }

    /// Sets the range read of subject source `source`.
    fn set(&mut self, source: usize, (from, to): (u64, u64)) {
        self.stored[source] = Some([
            self.wide.encode(2 * source, from),
            self.wide.encode(2 * source + 1, to),
        ]);
    }
}

/// The query rows of the other molecule than the subjects' or the section's rows'
/// (`other_query_rows`) of each query that has any, by its index, in the queries' order: asked once, before the object's first byte
/// (`validate_object_hits`), and read by the writer (`of_query`). None in a report whose
/// queries and subjects are of one molecule.
type OtherRows = Vec<(usize, Vec<(SeqKey, bool)>)>;

/// What the display of each query skips as a read of its rows' letters throws (`rows_unread`), by
/// the query's index, in the queries' order: outfmt 0's Seq-aligns (their indices in
/// `PlannedQuery::aligns`, ascending), which the writer skips (`build_query_hits`), or a
/// query-anchored section's merged groups (their indices in `K_FRAME_CONVERSION`, ascending),
/// which write their heading alone (`QueryArchiveSequences::unread_groups`). Asked once, before
/// the object's first byte (`validate_object_hits`). Empty where every Bioseq reads whole.
type UnreadRows = Vec<(usize, Vec<usize>)>;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3966
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1255-1283
/// The Seq-aligns (indices of `aligns`, in order) of each query (by its index in the plan; none
/// where it has none) that outfmt 0's per-Seq-align `try` skips before the heading, for
/// `note_shown_subjects_read`; only the pairwise view's are noted (`validate_object_hits`).
#[derive(Default)]
struct DisplaySkips {
    /// All of them (`PairwiseEdge::skips_pairwise_hsp`, the edges that the writer gives their
    /// HSPs, and the alignments of `PairwiseConfig::unreadable_query`): scores that only the
    /// display reads and that stop (`display_skips`), a row that it cannot translate
    /// (`untranslatable`, `read_aln_rows`) or whose letters' read throws (`UnreadRows`,
    /// `LettersCheck::UnreadableQuery`). None of them sets `previousId` or extracts definition
    /// lines for a heading.
    skipped: Vec<(usize, Vec<usize>)>,
    /// Those whose throw comes before the display reaches the subject row (row 1): the scores'
    /// (`GetAlnScores`), or one of the query row's letters or of their translation. The others
    /// throw at the subject row, whose taxid `-html` asks first (`local_rows_read`).
    before_subject: Vec<(usize, Vec<usize>)>,
}

/// The entries of the query `q` in `by_query` (`OtherRows`, `UnreadRows`; none where it has none).
fn of_query<T>(by_query: &[(usize, Vec<T>)], q: usize) -> &[T] {
    by_query
        .binary_search_by_key(&q, |&(at, _)| at)
        .map_or(&[], |at| &by_query[at].1)
}

/// The plan's checks before the object's first byte (`check_plan`): the values of each source
/// as the writers show them, the texts of the prefetch's loads, the query masks with and without
/// their frames, the writer of the object's HSPs (`object_rows`), the rows of other sequences
/// and the HSPs or groups whose rows' letters read throws (`validate_object_hits`).
type CheckedPlan = (
    Vec<SourceShown>,
    Vec<u8>,
    Vec<Vec<(i32, i32, i8)>>,
    Vec<Vec<(i32, i32)>>,
    Option<Translated>,
    bool,
    (OtherRows, UnreadRows),
);

/// The values of each source as the writers show them, checked as the search programs check the
/// subjects that their reports show, and pre-pass validation of all HSPs, Bioseq/database letter
/// reads, and query-anchored abort conditions before the object's first byte (`print_object`,
/// which replays the deferred description tables on an error). `(db, protein_subjects,
/// taxdb_found)`: the database, whether the subjects are protein and whether the taxonomy
/// database was found; `queries_end`: the query of the plan's stop (`stopped`), from which no
/// query is checked (`validate_object_hits`).
fn check_plan<'r>(
    (planned, queries, lookups, scope): (
        &[PlannedQuery<'_>],
        &[QueryEntry<'r>],
        &QueryLookups<'r>,
        &ScopeBioseqs<'_, 'r>,
    ),
    (subjects, subject_bioseqs, prefetched_subjects): (
        &mut Subjects<'_>,
        &[crate::report::archive::read::request::Bioseq<'r>],
        usize,
    ),
    (inputs, pairwise): (&ObjectInputs<'_>, &PairwiseInputs<'_>),
    (db, protein_subjects, taxdb_found): (Option<&crate::seqdb::SeqDb>, bool, bool),
    (letters, scratch, codes): (&mut LetterCache<'r>, &mut HspScratch, &GeneticCodes),
    (translated, view, sort, psi_task): (Option<Translated>, PairwiseView, ReportSort, bool),
    (nucleotide, ungapped, matrix, queries_end): (bool, bool, ScoringMatrix, usize),
) -> Result<CheckedPlan> {
    let formatting = pairwise.formatting;
    let num_descriptions = formatting.counts.num_descriptions;
    let shown = shown_sources(
        planned,
        subjects,
        scope,
        inputs,
        (db, protein_subjects, taxdb_found, formatting.show_gis),
        (
            sort,
            translated == Some(Translated::Tblastx),
            num_descriptions,
        ),
        psi_task,
    )?;
    // The texts of the loads of the database subjects at the prefetch (`tabular`'s rule);
    // the subjects that it does not load (PRE_FETCH_SEQS_LIMIT, or Seq-aligns that NCBI
    // BLAST+'s prefetch cannot read) write theirs where the report reads them
    // (`query_reads`).
    let load_texts = load_texts_of(
        inputs,
        &subjects.sources[..prefetched_subjects],
        LoadsAt::Prefetch,
    )?;
    let query_masks = query_masks(queries, pairwise.masks, planned)?;
    // The masks without their frames, as the rows of an untranslated query read them.
    let plain_masks: Vec<Vec<(i32, i32)>> = query_masks
        .iter()
        .map(|masks| masks.iter().map(|&(from, to, _)| (from, to)).collect())
        .collect();
    // The writer of the object's HSPs; the prolog, the epilog, the genetic codes and the
    // Std-seg conversion stay the program's (`translated`).
    let (rows, rows_nucleotide) = object_rows(planned, queries, translated, nucleotide, psi_task);
    let validated_rows = validate_object_hits(
        planned,
        queries,
        lookups,
        subject_bioseqs,
        &subjects.sources,
        &shown,
        scope,
        inputs,
        db,
        letters,
        scratch,
        codes,
        view,
        formatting.formatting.report_sort(),
        [num_descriptions, formatting.counts.num_alignments],
        nucleotide,
        rows_nucleotide,
        rows,
        ungapped,
        matrix,
        queries_end,
    )?;
    Ok((
        shown,
        load_texts,
        query_masks,
        plain_masks,
        rows,
        rows_nucleotide,
        validated_rows,
    ))
}

/// Validates every HSP, Bioseq/database letter read, and query-anchored abort condition before the
/// object's first output byte, dropping temporary buffers after each HSP/query so peak memory
/// does not scale with the whole object's alignment rows. Gives the query rows of the other
/// molecule of a query-anchored view's queries (`OtherRows`; none for the pairwise view) and the
/// HSPs that outfmt 0 skips, or the groups of a query-anchored section that write their heading
/// alone, as a read of their rows' letters throws (`UnreadRows`, `rows_unread`), and in the pairwise
/// view every Seq-align that outfmt 0 skips before its heading (`DisplaySkips`). No
/// query from `queries_end` on is checked: the plan's stop (`stopped`) ends the report at its
/// start, as NCBI's exception there ends the run before any read of its letters. In a
/// query-anchored view neither are the letters and the merge of the query whose alignment
/// display throws (`PlannedQuery::end`, the last planned), whose exception comes first. Gives
/// also whether NCBI's display reads none of the letters of each query's alignments, by its index
/// in `planned` (`LettersCheck::UnreadableQuery`: every read of the query rows' letters throws; the
/// writer's `PairwiseConfig::unreadable_query`), whose query-anchored sections are checked as the
/// writer merges them, a failed merge refused in blast_formatter's name (`PROGRAM`,
/// `UnreadableQuery::program`).
#[allow(clippy::too_many_arguments)]
fn validate_object_hits<'r>(
    planned: &[PlannedQuery<'_>],
    queries: &[QueryEntry<'r>],
    lookups: &QueryLookups<'r>,
    subject_bioseqs: &[crate::report::archive::read::request::Bioseq<'r>],
    sources: &[SubjectSource],
    shown: &[SourceShown],
    scope: &ScopeBioseqs<'_, 'r>,
    inputs: &ObjectInputs<'_>,
    db: Option<&crate::seqdb::SeqDb>,
    letters: &mut LetterCache<'r>,
    scratch: &mut HspScratch,
    codes: &GeneticCodes,
    view: PairwiseView,
    report_sort: crate::report::hit_sort::ReportSort,
    [num_descriptions, num_alignments]: [usize; 2],
    nucleotide: bool,
    rows_nucleotide: bool,
    translated: Option<Translated>,
    ungapped: bool,
    matrix: ScoringMatrix,
    queries_end: usize,
) -> Result<(OtherRows, UnreadRows, Vec<bool>, DisplaySkips)> {
    // The sequences that the rows read, each checked whole once before its first row
    // (`read_bioseq_map`; a query location's database sequence, `QueryEntry::letters`), by
    // `(kind, index)`: 0 a query (an index of `QueryLookups::entry`), 1 a `-subject` Bioseq;
    // `read_bioseqs[kind][index]` holds each one's result (no hash per HSP, `LettersCheck`):
    // `Throws` where the read throws NCBI's exception, which outfmt 0's per-HSP `catch` takes
    // where the HSP's own reads throw (`rows_unread`) and which is refused otherwise, and
    // `UnreadableQuery` for a query Bioseq whose every read throws (`read_query_bioseq`); LOSAT's
    // refusal ends the run.
    let db_err = |error| crate::algorithm::common::database::database_error(error, PROGRAM);
    let protein_rows = protein_rows(translated, nucleotide, rows_nucleotide);
    let mut read_bioseqs = [
        vec![None; lookups.entries(queries)],
        vec![None; subject_bioseqs.len()],
    ];
    let mut check_read = |key: (u8, usize)| -> Result<LettersCheck> {
        let read = &mut read_bioseqs[usize::from(key.0)][key.1];
        if let Some(whole) = *read {
            return Ok(whole);
        }
        *read = Some(LettersCheck::Whole);
        let map = match key {
            (0, at) => match lookups.entry(queries, at).letters(db) {
                Some(Ok(QueryLetters::Bioseq(bioseq))) => {
                    read_query_bioseq(bioseq, protein_rows).map(|map| map.is_some())
                }
                Some(Ok(QueryLetters::Database(_))) => return Ok(LettersCheck::Whole),
                Some(Err(error)) => return Err(db_err(error)),
                // A location that no place holds ends the report at its block.
                None => return Ok(LettersCheck::Whole),
            },
            (_, at) => read_bioseq_map(subject_bioseqs[at], "a -subject Bioseq").map(|_| true),
        };
        let whole = match map {
            Ok(true) => LettersCheck::Whole,
            Ok(false) => LettersCheck::UnreadableQuery,
            Err(LetterEnd::Exception(_)) => LettersCheck::Throws,
            Err(LetterEnd::Refusal(error)) => return Err(error),
        };
        *read = Some(whole);
        Ok(whole)
    };
    // Whether NCBI's display reads none of the letters of each query's alignments
    // (`LettersCheck::UnreadableQuery`).
    let mut unread_queries = vec![false; planned.len()];
    // The HSPs that outfmt 0 skips and the merged groups of the query-anchored sections whose
    // display writes their heading alone (`UnreadRows`).
    let mut unread_by_query: UnreadRows = Vec::new();
    let mut skips_by_query = DisplaySkips::default();
    // The queries of a query-anchored view a Bioseq of whose section does not read whole, whose
    // groups are read as their display reads them (`rows_unread`, `section_unread_groups`).
    let mut unread_sections: Vec<bool> = vec![false; planned.len()];
    let mut checked_prot: Vec<bool> = vec![false; sources.len()];
    let mut checked_nucl = CheckedExtents::new(sources.len());
    let mut zero_len_queries: Vec<bool> = vec![false; planned.len()];
    // The table's values that the reads below find are the writer's (`build_query_hits`).
    let table_unused = RefCell::new(Vec::new());
    let table_unread = RefCell::new(Vec::new());
    let mut other_rows_by_query: OtherRows = Vec::new();

    // The query whose query-anchored display throws first (`PlannedQuery::reads_no_letters`, the
    // last planned) ends the run after its description table's reads, before any read of its
    // letters, its merge or a later query's letters.
    let ended = planned
        .len()
        .checked_sub(1)
        .filter(|&q| planned[q].reads_no_letters(view));
    for (q, pq) in planned.iter().enumerate() {
        // Whether the reads of the query's HSPs read their letters (`ended`).
        let reads_letters = ended != Some(q);
        let mut unread = Vec::new();
        // Its Seq-aligns of `DisplaySkips::skipped` and of `DisplaySkips::before_subject`.
        let (mut skipped, mut before_subject) = (Vec::new(), Vec::new());
        // Whether the Bioseqs of the query rows of the query's HSPs are ones that NCBI's display
        // cannot read (`LettersCheck::UnreadableQuery`): all of them, whose display NCBI catches at
        // each alignment, or none; some and not others is refused.
        let mut rows_unreadable: Option<bool> = None;
        table_unused.borrow_mut().clear();
        table_unread.borrow_mut().clear();
        // Whether only the alignment display reads a Seq-align's scores (`display_only`).
        let plan = PlannedReads {
            pq,
            sorts: report_sort.sorts(),
        };
        // The HSPs of the alignment display (`PlannedQuery::display_aligns`): a part of
        // discontinuous segments is read as a Seq-align that only the display reads.
        for entry in pq.display_aligns() {
            let (i, align, s_idx, row) = (entry.at, entry.align(), entry.rank(), entry.row());
            // The Seq-aligns from the first that does not convert are never converted, or those
            // of `placeholders` (under a sort, or past NCBI's alignment display, `display_end`).
            if pq.never_converted(i).is_some() {
                continue;
            }
            // The first Seq-align of a run that the deferred description table reads gives it
            // its scores (`table_end`): read with the table's, once (`table_unchecked`; with no
            // `end` or placeholder, none is skipped here; a query with parts has discontinuous
            // segments, whose table `table_end` read).
            let table_first = pq.table_unchecked
                && entry.part.is_none()
                && (s_idx as usize) < num_descriptions
                && (i == 0 || pq.align_s_idx[i - 1] != s_idx);
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3100
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
            // Under a sort the table reads the scores of the Seq-align that the sort puts first
            // in its subject's (`PlannedQuery::sorted_table`, `build_query_hits`): any of them,
            // read here with the table's; one whose `seq_` scores do not read is noted, as
            // whether NCBI reads them is the sort's (`sorted_unread_refusal` below).
            let table_sink =
                (table_first || (pq.sorted_table && entry.part.is_none())).then_some(TableSink {
                    index: u32::try_from(i).unwrap_or(u32::MAX),
                    given: &table_unused,
                    unread: pq.sorted_table.then_some(&table_unread),
                });
            let table_err = |stop: ReadStop| {
                if pq.sorted_table && align.table_hsp_num().is_err() {
                    sorted_table_scores_refusal()
                } else {
                    read_stop(stop)
                }
            };
            // A stop of the Seq-align's scores that only the alignment display reads skips its
            // HSP (`hsp_scores`): `display_only` asks the plan where one stops.
            let readers = Some((&plan, i));
            // The HSP's letters are its own subject's (`DisplayAlign::subject`); `s_idx` is its
            // hit.
            let source_at = pq.runs[entry.subject() as usize] as usize;
            let source = &sources[source_at];
            // A subject that no Bioseq holds: its scores alone are read (`no_bioseq_hit`); its
            // alignment display reads none (it throws at the subject's handle first), so a stop
            // of a read that only the display makes is skipped as `display_only` says.
            if matches!(source, SubjectSource::NoBioseq(_)) {
                hsp_scores(align, table_sink, readers).map_err(table_err)?;
                continue;
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1817-1830
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2001-2009
            // A Std-seg conversion that throws here is past the description table
            // (`print_object`'s plan stops at those the table reads and at the first that the
            // alignments shown read): one of a subject that no part of the report reads is
            // never converted, under a sort it is the sort's or the display's.
            let ds = match align.dense_seg(translated == Some(Translated::Tblastx)) {
                Ok(ds) => ds,
                Err(ReadStop::Stop(Stop::Exception(_))) if s_idx as usize >= pq.unread_from => {
                    continue
                }
                Err(ReadStop::Stop(Stop::Exception(_))) if align.variant() == "std" => {
                    return Err(refused(
                        "a Std-seg Seq-align that NCBI BLAST+ cannot convert to a Dense-seg past \
                         the Seq-aligns of the description table, which NCBI BLAST+'s alignment \
                         display reads",
                    ))
                }
                Err(other) => return Err(read_stop(other)),
            };
            // An HSP of length 0 has no letters to read (`empty_rows_hit`); its query's
            // query-anchored section is one whose merge NCBI may free (`refuse_anchored_aborts`).
            if empty_rows(&ds, translated) {
                zero_len_queries[q] = true;
                let (.., edge) = hsp_scores(align, table_sink, readers).map_err(table_err)?;
                if edge.skips_pairwise_hsp() {
                    skipped.push(i);
                    before_subject.push(i);
                }
                continue;
            }
            let range = row_extent(&ds, 1);
            // The query's Bioseq is read whole, then the subject's (`check_read`); where one
            // throws, outfmt 0 skips the HSP if its own reads throw (`rows_unread`, `UnreadRows`),
            // else it is refused, and a query-anchored view reads its section's groups as their
            // display does (`unread_sections`). The reads below read no letter of such an HSP,
            // nor of the query whose display throws first (`ended`); the rest of a skipped HSP is
            // read as the writer reads it (`hsp_core`, `pairwise_hit`). A query row that NCBI's
            // display cannot read (`LettersCheck::UnreadableQuery`) ends each alignment's display
            // with its throw before the subject row is read (`read_query_bioseq`), and the writer
            // writes its line (`unread_queries`).
            let query_read = if reads_letters {
                check_read((0, row))?
            } else {
                LettersCheck::Whole
            };
            let unreadable_row = query_read == LettersCheck::UnreadableQuery;
            if rows_unreadable.replace(unreadable_row) == Some(!unreadable_row) {
                return Err(letters_refusal());
            }
            let whole = !reads_letters
                || unreadable_row
                || (query_read == LettersCheck::Whole
                    && match *source {
                        SubjectSource::Bioseq(at) => check_read((1, at))?,
                        SubjectSource::Query(at) => check_read((0, at))?,
                        _ => LettersCheck::Whole,
                    } == LettersCheck::Whole);
            // The row whose letters' read throws in the pairwise view.
            let mut unread_row = None;
            if !whole && view != PairwiseView::Pairwise {
                unread_sections[q] = true;
            } else if !whole {
                let denseg = crate::report::tabular_seqalign::pair_denseg(&ds);
                let mut buffers = MapBuffers::default();
                let aln = AlnMap::new_in(&denseg, &mut buffers).map_err(refused)?;
                let keys = row_keys((row, lookups.entry(queries, row)), source);
                unread_row =
                    rows_unread(letters, &aln, scope, |at| keys.get(at).copied().flatten())?;
                if unread_row.is_none() {
                    return Err(letters_refusal());
                }
                unread.push(i);
            }
            let reads_rows = reads_letters && whole && !unreadable_row;
            match *source {
                _ if !reads_rows => {}
                // Read whole above.
                SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {}
                // Read for its scores alone above.
                SubjectSource::NoBioseq(_) => {}
                SubjectSource::Database { ordinal, .. } => {
                    if let (Some((from, to)), Some(db)) = (range, db) {
                        if db.seqtype() == SeqType::Protein {
                            if !checked_prot[source_at] {
                                db.read_sequence(ordinal).map_err(db_err)?;
                                checked_prot[source_at] = true;
                            }
                        } else {
                            let covers = checked_nucl
                                .get(source_at)
                                .is_some_and(|(lo, hi)| lo <= from && to <= hi);
                            if !covers {
                                let ambiguity = db
                                    .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
                                    .map_err(db_err)?;
                                let length = ambiguity.length();
                                let lo =
                                    usize::try_from(from).map_or(length, |from| from.min(length));
                                let hi = usize::try_from(to)
                                    .map_or(length, |to| to.saturating_add(1).min(length));
                                if lo < hi {
                                    db.loader_iupac_range_with(ordinal, lo, hi, &ambiguity)
                                        .map_err(db_err)?;
                                }
                                let read = match checked_nucl.get(source_at) {
                                    Some((old_lo, old_hi)) => (old_lo.min(from), old_hi.max(to)),
                                    None => (from, to),
                                };
                                checked_nucl.set(source_at, read);
                            }
                        }
                    }
                }
            }
            // The HSP's query is the row's (`build_query_hits`).
            let lengths = [
                usize::try_from(lookups.entry(queries, row).length).unwrap_or(0),
                shown[source_at].length,
            ];
            let mut core = hsp_core(
                align,
                &ds,
                (rows_nucleotide, translated),
                lengths,
                table_sink,
                readers,
                scratch,
            )
            .map_err(table_err)?;
            // The segments that the writers make of the HSP are the Seq-align's: checked here
            // alone, before the object's first byte (`pairwise_hit` reads each HSP checked).
            core.check_edit_script(&ds, (rows_nucleotide, translated), lengths)
                .map_err(table_err)?;
            // The display skips the HSP (`DisplaySkips`) where its letters' read throws (`whole`,
            // `unreadable_row`), its scores stop there (`core.edge`), or its row cannot be
            // translated, as the writer's HSP of it (`build_query_hits`, `pairwise_hit`).
            let untranslated = untranslatable(ds.widths, codes);
            let mut skips =
                !whole || unreadable_row || untranslated || core.edge.skips_pairwise_hsp();
            // Whether it does before it reaches the subject row. A translated query row of whole
            // codons throws only for want of a genetic code (`hsp_core` refuses one past the end
            // of its record).
            let mut skips_first = unreadable_row
                || core.edge.skips_pairwise_hsp()
                || unread_row == Some(0)
                || (ds.widths[0] == 3 && codes.display(0).is_none());
            // A row that the display cannot translate is not read (`untranslatable`).
            if reads_rows && (core.aln.width(0) == 3 || core.aln.width(1) == 3) && !untranslated {
                let plus = pair_plus(ds.strands, ds.first_minus);
                let row_letters = letters
                    .letters(
                        range,
                        Some(plus),
                        codes.display_for_widths(ds.widths),
                        scope,
                        inputs,
                        source,
                        (row, lookups.entry(queries, row)),
                    )
                    .map_err(unread_letters)?;
                if let Err(row) = read_aln_rows(&core.aln, &row_letters).map_err(read_stop)? {
                    skips = true;
                    skips_first |= row == 0;
                }
            }
            if skips && view == PairwiseView::Pairwise {
                skipped.push(i);
                if skips_first {
                    before_subject.push(i);
                }
            }
            if core.length == 0 {
                zero_len_queries[q] = true;
            }
        }
        unread_queries[q] = rows_unreadable == Some(true);
        if !table_unread.borrow().is_empty() {
            sorted_unread_refusal(
                pq,
                &table_unread.borrow(),
                report_sort,
                translated == Some(Translated::Tblastx),
                num_descriptions,
            )?;
        }
        if !unread.is_empty() {
            unread_by_query.push((q, unread));
        }
        if view == PairwiseView::Pairwise {
            if !skipped.is_empty() {
                skips_by_query.skipped.push((q, skipped));
            }
            if !before_subject.is_empty() {
                skips_by_query.before_subject.push((q, before_subject));
            }
        }
    }

    if view != PairwiseView::Pairwise {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2093-2110
        // A query-anchored section reads its letters in its groups' displays alone, the query's
        // as each group's row 0 (`x_PrepareRowData`): none of a query without hits or where
        // `-num_alignments` shows no alignment, of the plan's stop (`queries_end`) or of the
        // query whose display throws first (`ended`). The block's query (`QueryLookups::block`;
        // its own for a query Bioseq) that does not read whole reads its section's groups as
        // their display does (`unread_sections`), but one that NCBI's display cannot read whose
        // HSPs' query rows are all such (`unread_queries`): NCBI writes its report without its
        // letters (blast_formatter rows `psother_1`, `psothern_1`).
        for (q, pq) in planned
            .iter()
            .enumerate()
            .take(ended.unwrap_or(queries_end))
        {
            if check_read((0, pq.block))? != LettersCheck::Whole && !unread_queries[q] {
                unread_sections[q] = true;
            }
        }
        let mut q_hits: Vec<PairwiseHit> = Vec::new();
        // The `seq_` scores of `q_hits` that `-sorthits 3` compares (`build_query_hits`), so that
        // the sections modelled here are sorted as the writer's (`PairwiseConfig::seq_scores`).
        let mut q_seq = Vec::new();
        // The Seq-align ids by which the writer reads the hits of `q_hits` again after a sort
        // (`PairwiseConfig::seq_align_ids`), so that the sections modelled here join as its.
        let mut q_ids = Vec::new();
        let mut q_strandless = Vec::new();
        let mut q_unlettered = Vec::new();
        let mut q_subject_titles: Vec<Arc<[u8]>> = Vec::new();
        let mut q_run_parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
        let mut q_subject_hits: Vec<u32> = Vec::new();
        let mut q_found: Vec<bool> = Vec::new();
        // The merges up to the query whose display throws first (`ended`), whose merge NCBI does
        // not reach.
        for (q, pq) in planned
            .iter()
            .enumerate()
            .take(ended.unwrap_or(planned.len()))
        {
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
            // A translated section (BLASTX, RPSTBLASTN, read as BLASTX's: `Translated::of`;
            // TBLASTN, TBLASTX) with a Seq-align whose query id names another sequence than its
            // block's query (`hsp_queries`: another query's row or a subject's): NCBI's `CAlnMix`
            // identifies each row by its Seq-id, while LOSAT's translated sections read every HSP
            // on the block query's row (`*_section_hsps`, `refuse_anchored_aborts`). Only a
            // made-up archive has one: NCBI BLAST+'s searches
            // write the block's own location id, and the cut of the results per query
            // (`Results::alignment_sets`) keeps in a block only query ids that `CSeq_id::Compare`
            // finds equal to its first, as is the location's id: an id without version and
            // another version of it (blast_formatter row kbd4c_tn_mix_1, where NCBI's alignment
            // merge throws; a made-up input, refused: Owner 2026-12-04 Q-RGCUT=A).
            if translated.is_some() && pq.hsp_queries.iter().any(|&query| query != SeqKey::Query) {
                return Err(refused(
                    "a blastx, rpstblastn, tblastn or tblastx Seq-align in the query-anchored \
                     output formats whose query Seq-id names another sequence than its block's \
                     query",
                ));
            }
            // A section with a sequence on both rows (`query_anchored::merge_stop`).
            let has_self_hit = pq.self_runs.contains(&true)
                || pq
                    .hsp_queries
                    .iter()
                    .any(|query| matches!(query, SeqKey::Subject(_)));
            // The section's check of the merge's free of an HSP of length 0
            // (`refuse_anchored_aborts`): of a BLASTX archive's, as its writer's check reads the
            // HSPs, not the options; of the other programs', where the search was an ungapped
            // protein search.
            let check_frees = zero_len_queries[q]
                && (translated == Some(Translated::Blastx) || (ungapped && !nucleotide));
            // The block's query (`QueryLookups::block_query`: the query's own record, an earlier
            // query Bioseq that holds its best id, or the sequence that a query location's Seq-id
            // finds), whose record the report shows (`Query=`, `Length=`) and whose length the
            // writers take (`block_queries`, `TblastxPairwiseQuery::query_length`).
            let block_query = lookups.entry(queries, pq.block);
            // The query rows of the other molecule than the subjects' or the section's rows'
            // (`other_query_rows`), whose merge NCBI may not finish (`refuse_other_row_section`).
            let other_rows = other_query_rows(
                block_query,
                &pq.hsp_queries,
                (queries, lookups),
                (subject_bioseqs, sources, &pq.runs),
                db,
                (translated, !(nucleotide || rows_nucleotide)),
            );
            // A query whose letters NCBI's display cannot read (`unread_queries`): the writer
            // merges its sections with the query as not a protein (`Hsps::set_query_unreadable`,
            // `write_anchored_section`), and NCBI's merge can fail there without a checkable result
            // (blast_formatter row `psotherd10_1`: NCBI crashes after its stream's first bytes), so
            // the checks below ask the same merge before the object's first byte. `other_rows`
            // has none of its rows (`other_query_rows` reads such a Bioseq as a protein), and the
            // writer reads none of them. The refusal names the program run, blast_formatter, as
            // the writer's (`UnreadableQuery::program`) and its other refusals do, not the
            // archive's program.
            let unreadable = unread_queries[q].then_some(PROGRAM);
            if !has_self_hit
                && !check_frees
                && other_rows.is_empty()
                && !unread_sections[q]
                && unreadable.is_none()
            {
                continue;
            }
            q_subject_titles.clear();
            q_subject_titles.extend(
                pq.runs
                    .iter()
                    .map(|&at| Arc::clone(&shown[at as usize].title)),
            );
            q_run_parsed.clear();
            q_run_parsed.extend(pq.subjects_parsed(shown));
            q_subject_hits.clear();
            q_subject_hits.extend(pq.subject_hits());
            build_query_hits(
                pq,
                queries,
                lookups,
                sources,
                shown,
                scope,
                inputs,
                codes,
                letters,
                scratch,
                (nucleotide, rows_nucleotide),
                translated,
                matrix,
                (usize::MAX, 0),
                None,
                // A query-anchored view skips none (`UnreadRows`).
                &[],
                (
                    &mut q_hits,
                    &mut q_seq,
                    &mut q_strandless,
                    &mut q_unlettered,
                ),
            )?;
            pq.seq_align_ids(report_sort.sorts(), &q_run_parsed, &mut q_ids);
            section_found_proteins(
                &pq.runs,
                sources,
                (scope.subjects, scope.queries),
                db,
                &mut q_found,
            );
            refuse_anchored_aborts(
                view,
                report_sort,
                pq.num_alignments(num_alignments),
                q,
                (&pq.self_runs, &pq.hsp_queries),
                (&q_hits, &q_seq, &q_ids),
                &q_strandless,
                &q_subject_titles,
                (&q_run_parsed, &q_subject_hits),
                (translated, db.is_some()),
                (nucleotide, rows_nucleotide),
                usize::try_from(block_query.length).unwrap_or(0),
                (&other_rows, unreadable),
                check_frees,
                has_self_hit,
                &q_found,
            )?;
            refuse_other_row_section(
                view,
                report_sort,
                pq.num_alignments(num_alignments),
                q,
                (&q_hits, &q_seq, &q_ids),
                &q_subject_titles,
                (&q_run_parsed, &q_subject_hits),
                (nucleotide, rows_nucleotide),
                |s_idx| pq.self_runs.get(s_idx as usize).copied().unwrap_or(false),
                |hsp| pq.hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query),
                (&other_rows, unreadable),
                &q_found,
            )?;
            if unread_sections[q] {
                // Each row's Bioseq of the request (`BioseqKey`, as `row_keys`): the block's
                // query, a query row of another sequence (`SeqKey::Row`), a subject's.
                let bioseq_of = |seq: SeqKey| match seq {
                    SeqKey::Query => block_query.bioseq().map(|_| BioseqKey::Query(pq.block)),
                    SeqKey::Row(at) => lookups
                        .entry(queries, at as usize)
                        .bioseq()
                        .map(|_| BioseqKey::Query(at as usize)),
                    SeqKey::Subject(s_idx) => pq
                        .runs
                        .get(s_idx as usize)
                        .and_then(|&at| BioseqKey::of_subject(&sources[at as usize])),
                };
                let is_query =
                    |s_idx: u32| pq.self_runs.get(s_idx as usize).copied().unwrap_or(false);
                let query_of =
                    |hsp: usize| pq.hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query);
                let groups = crate::report::pairwise::section_unread_groups(
                    view,
                    report_sort,
                    q,
                    (&q_hits, &q_seq, &q_ids),
                    &q_subject_titles,
                    (&q_run_parsed, &q_subject_hits),
                    |group| {
                        archive_hsps(
                            pq.num_alignments(num_alignments),
                            group,
                            (&q_run_parsed, &q_subject_hits),
                            (translated, nucleotide, rows_nucleotide),
                            (is_query, query_of),
                            usize::try_from(block_query.length).unwrap_or(0),
                            &q_strandless,
                            ((&other_rows, unreadable), &q_found),
                        )
                    },
                    |aln| -> Result<bool> {
                        // A group whose every Bioseq reads whole reads; else its display
                        // throws, or is refused (`rows_unread`).
                        let mut whole = true;
                        for row in 0..aln.num_rows() {
                            whole &= match bioseq_of(aln.seq_key(row)) {
                                Some(BioseqKey::Query(at)) => check_read((0, at))?,
                                Some(BioseqKey::Subject(at)) => check_read((1, at))?,
                                None => LettersCheck::Whole,
                            } == LettersCheck::Whole;
                        }
                        if whole {
                            return Ok(false);
                        }
                        rows_unread(letters, aln, scope, |row| bioseq_of(aln.seq_key(row)))?
                            .map(|_| true)
                            .ok_or_else(letters_refusal)
                    },
                )?;
                if !groups.is_empty() {
                    unread_by_query.push((q, groups));
                }
            }
            q_hits.clear();
            if !other_rows.is_empty() {
                other_rows_by_query.push((q, other_rows));
            }
        }
    }
    Ok((
        other_rows_by_query,
        unread_by_query,
        unread_queries,
        skips_by_query,
    ))
}

/// What the pairwise report of one query reads: its hits, each the subjects (by index in
/// `pq.runs`) that it shows, those with a description line and the number with an alignment,
/// `QueryGroup::read_order` of the writer's groups and sort (`reading`) of the query's HSPs
/// (`PlannedQuery::display_aligns`), each with its own subject (its `build_query_hits` row's),
/// joined as the writer joins them (`pairwise::subject_joins` of `PlannedQuery::subjects_parsed`
/// and `subject_hits`). `scores` gives the values
/// of the HSP `i` (`HspScores::of` its row), which the order reads only where the sort sorts
/// (`reading.sort.sorts()`).
fn pairwise_reads(
    pq: &PlannedQuery<'_>,
    shown: &[SourceShown],
    scores: impl Fn(usize) -> crate::report::hit_sort::HspScores,
    reading: crate::report::pairwise::PairwiseReading,
) -> crate::report::db_subject::PairwiseReads {
    let parsed: Vec<Option<Arc<ParsedSubject>>> = pq.subjects_parsed(shown).collect();
    let subject_hits: Vec<u32> = pq.subject_hits().collect();
    // The Seq-align ids by which the sorted hits are read again (`hit_continues`), made only
    // where the report sorts: without a sort `read_order` reads none.
    let ids = if reading.sort.sorts() {
        sorted_seq_align_ids(&pq.aligns)
    } else {
        Vec::new()
    };
    crate::report::x_pairwise_par::QueryGroup::read_order(
        (0usize..)
            .zip(pq.display_aligns())
            .map(|(i, entry)| (entry.subject(), i)),
        |&i| scores(i),
        // Under a sort the hits are read again by the Seq-align ids `ids`.
        subject_joins(&parsed, &subject_hits),
        &ids,
        reading,
        false,
        None,
    )
}

/// Builds `out` with the `PairwiseHit`s for a single query `q` up to `keep_s_idx_end` (skipping
/// undisplayed subjects past `num_descriptions.max(num_alignments)` when unsorted), one of each
/// HSP of the query's alignment display (`PlannedQuery::display_aligns`). Row strings
/// are decoded only for `s_idx < align_s_idx_end` (`0` for query-anchored formats `1`–`4`, which
/// read sequences through `ReportSequences`, and for description-only subjects in outfmt 0).
/// With `given`, the first Seq-align of each run that the description table reads
/// (`PlannedQuery::table_rows`; under a sort every Seq-align, `PlannedQuery::sorted_table`) is
/// read with the table's scores, whose values go there by the HSP's index in `out` where they can
/// give the table its row (`TableSink`, `report::pairwise::GivenRows`); in place of a Seq-align of
/// parts, its first part's index takes the Seq-align's values.
/// `seq_out`: under `-sorthits 3`, the `seq_` scores of the HSPs kept (`PlannedQuery::seq_scores`),
/// which the writer's sort compares. `letters_unread`: the HSPs (by index in `pq.aligns`, ascending)
/// that outfmt 0 skips as a read of their rows' letters throws (`UnreadRows`). `strandless_out`:
/// the HSPs, by index in `out`, whose translated query row has a strand other than plus and minus
/// (`PairwiseConfig::strandless_query_rows`). `unlettered_out`: the segments without letters in
/// either row of the HSPs, by index in `out` (`PairwiseConfig::unlettered_segments`).
#[allow(clippy::too_many_arguments)]
fn build_query_hits<'r>(
    pq: &PlannedQuery<'_>,
    queries: &[QueryEntry<'r>],
    lookups: &QueryLookups<'r>,
    sources: &[SubjectSource],
    shown: &[SourceShown],
    scope: &ScopeBioseqs<'_, 'r>,
    inputs: &ObjectInputs<'_>,
    codes: &GeneticCodes,
    letters: &mut LetterCache<'r>,
    scratch: &mut HspScratch,
    (nucleotide, rows_nucleotide): (bool, bool),
    translated: Option<Translated>,
    matrix: ScoringMatrix,
    (keep_s_idx_end, align_s_idx_end): (usize, usize),
    given: Option<&RefCell<Vec<(u32, TableValues)>>>,
    letters_unread: &[usize],
    (out, seq_out, strandless_out, unlettered_out): (
        &mut Vec<PairwiseHit>,
        &mut Vec<(u32, [f64; 2])>,
        &mut Vec<u32>,
        &mut Vec<(u32, u32, u32)>,
    ),
) -> Result<()> {
    out.clear();
    seq_out.clear();
    strandless_out.clear();
    unlettered_out.clear();
    // Under a sort, `validate_object_hits` refused the Seq-aligns whose `seq_` scores do not read
    // that NCBI reads (`sorted_unread_refusal`): the others are read without them.
    let unread = RefCell::new(Vec::new());
    let keep_count = pq
        .align_s_idx
        .partition_point(|&s_idx| (s_idx as usize) < keep_s_idx_end);
    out.reserve(keep_count + pq.parts.len());
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1578
    // `-sorthits 3` compares the hits by the `seq_` scores of their first Seq-aligns: the
    // writer's sort takes those that the Seq-align carries (-1 where none: not kept), as the plan
    // read them. Each kept Seq-align makes one hit, so its index is its hit's (only the
    // unsorted query-anchored display shows parts, `plan_disc_parts`).
    // (Most queries have none: no copy call.)
    debug_assert!(pq.seq_scores.is_empty() || pq.parts.is_empty());
    if !pq.seq_scores.is_empty() {
        let seq_kept = pq
            .seq_scores
            .partition_point(|&(at, _)| (at as usize) < keep_count);
        seq_out.extend_from_slice(&pq.seq_scores[..seq_kept]);
    }
    // The query index of the hits is the block's (the writers' query `q`).
    let q = pq.q;
    let q_idx = u32::try_from(q).unwrap_or(u32::MAX);
    for entry in pq
        .display_aligns()
        .take_while(|entry| (entry.rank() as usize) < keep_s_idx_end)
    {
        let (i, align, s_idx, rank, row) = (
            entry.at,
            entry.align(),
            entry.subject(),
            entry.rank(),
            entry.row(),
        );
        let query = lookups.entry(queries, row);
        let query_length = usize::try_from(query.length).unwrap_or(0);
        // The HSP is its own subject's (letters, title, length: `DisplayAlign::subject`), the
        // writer shows it in the hit `rank` (`pairwise::subject_joins`).
        let source_at = pq.runs[s_idx as usize] as usize;
        let source = &sources[source_at];
        let table = given
            .filter(|_| {
                entry.first
                    && (pq.sorted_table
                        || ((rank as usize) < pq.table_rows
                            && (i == 0 || pq.align_s_idx[i - 1] != rank)))
            })
            .map(|given| TableSink {
                index: u32::try_from(out.len()).unwrap_or(u32::MAX),
                given,
                unread: pq.sorted_table.then_some(&unread),
            });
        let context = HitContext {
            nucleotide,
            rows_nucleotide,
            matrix,
            query_length,
            subject_length: shown[source_at].length,
            title: &shown[source_at].title,
            translated,
            global: pq.global,
            table: table.filter(|_| entry.part.is_none()),
        };
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
        // The description table reads a Seq-align of parts as one (`table_end` read its values,
        // which give the table its row): its first part's HSP takes them.
        if let (Some(sink), Some(_)) = (table, entry.part) {
            if let Ok(values) = pq.aligns[i].table_values() {
                sink.take(&values);
            }
        }
        // The Seq-aligns that the report never converts (`PlannedQuery::never_converted`,
        // `unread_from`).
        if let Some(values) = pq.never_converted(i) {
            out.push(unconverted_hit(align, q_idx, s_idx, &context, values));
            continue;
        }
        if matches!(source, SubjectSource::NoBioseq(_)) {
            out.push(no_bioseq_hit(align, q_idx, s_idx, &context, scratch).map_err(read_stop)?);
            continue;
        }
        let ds = match align.dense_seg(translated == Some(Translated::Tblastx)) {
            Ok(ds) => ds,
            Err(ReadStop::Stop(Stop::Exception(_))) if rank as usize >= pq.unread_from => {
                out.push(unconverted_hit(align, q_idx, s_idx, &context, None));
                continue;
            }
            Err(other) => return Err(read_stop(other)),
        };
        if empty_rows(&ds, translated) {
            out.push(empty_rows_hit(align, &ds, q_idx, s_idx, &context).map_err(read_stop)?);
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:427-438
        // A translated query row of a strand other than plus and minus: its rows show the plus
        // frame of its low end (`hsp_core`), the query-anchored formats group it under the minus
        // frame of its high end (`HspStrands::strandless_query`).
        if translated.is_some()
            && ds.widths[0] == 3
            && !matches!(ds.strands[0], Strand::Plus | Strand::Minus)
        {
            strandless_out.push(u32::try_from(out.len()).unwrap_or(u32::MAX));
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
        // A row that the display cannot translate, or whose letters' read throws: outfmt 0 skips
        // the HSP (`untranslatable`, `rows_unread`).
        if untranslatable(ds.widths, codes) || letters_unread.binary_search(&i).is_ok() {
            let mut hit = pairwise_hit(align, &ds, q_idx, s_idx, &context, None, scratch)
                .map_err(read_stop)?;
            hit.edge = PairwiseEdge::NullbSkipTranslate;
            out.push(hit);
            continue;
        }
        let hit = if (rank as usize) < align_s_idx_end {
            let range = row_extent(&ds, 1);
            let plus = pair_plus(ds.strands, ds.first_minus);
            let row_letters = letters
                .letters(
                    range,
                    Some(plus),
                    codes.display_for_widths(ds.widths),
                    scope,
                    inputs,
                    source,
                    (row, query),
                )
                .map_err(unread_letters)?;
            pairwise_hit(
                align,
                &ds,
                q_idx,
                s_idx,
                &context,
                Some(&row_letters),
                scratch,
            )
            .map_err(read_stop)?
        } else {
            pairwise_hit(align, &ds, q_idx, s_idx, &context, None, scratch).map_err(read_stop)?
        };
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:115-135
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1823-1861
        // The segments that the HSP's edit script left out (`hsp_core`), which the query-anchored
        // formats' matches leave out too, for outfmt 0, whose `CAlnVec` is of the Seq-align's own.
        if !scratch.unlettered.is_empty() {
            let at = u32::try_from(out.len()).unwrap_or(u32::MAX);
            unlettered_out.extend(scratch.unlettered.iter().map(|&(seg, len)| (at, seg, len)));
        }
        out.push(hit);
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1082-1128
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
/// The end of the report at a Seq-align whose Seq-ids do not read (`stop`): one of NCBI's
/// exceptions (`archive::stop_error`) where NCBI reads them after the query's `Query=` block
/// (`read_by_table`): the sort of `-sorthits` or `-sorthsps` above 0 reads every Seq-align's, the
/// description table those of its first `-num_descriptions` subjects and the first Seq-align of
/// the next. A Seq-align past them is read by the alignments' display, which is refused, as the
/// stops NCBI has no result for.
fn ids_stop(stop: Stop, read_by_table: bool) -> Result<anyhow::Error> {
    match stop {
        Stop::Exception(_) | Stop::InvalidSelection { .. } | Stop::Unassigned { .. }
            if read_by_table =>
        {
            Ok(super::archive::stop_error(stop))
        }
        Stop::Exception(_) | Stop::InvalidSelection { .. } | Stop::Unassigned { .. } => {
            Err(refused(
                "a Seq-align whose Seq-ids do not read past the Seq-aligns of the description \
                 table, which NCBI BLAST+'s alignment display reads",
            ))
        }
        other => Err(super::archive::stop_error(other)),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1082-1145
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1541
/// The refusal of discontinuous segments that NCBI's description table does not read: in a run
/// past the first `-num_descriptions` runs of a query's Seq-aligns, of a query without the table
/// (blastn's matrix-only scoring, a first Seq-align of `type global`), or in a run whose first
/// Seq-align's scores give the table its values (`ReadAlign::table_hsp_num`). Only the alignments'
/// display reads them (or, where the table does not run, a comparison of the sort of `-sorthits`
/// or `-sorthsps`).
fn disc_display_refusal() -> anyhow::Error {
    refused(
        "a discontinuous Seq-align that NCBI BLAST+'s description table does not read, which \
         its alignment display reads",
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1556
/// The walk of NCBI's alignment display over a query's Seq-aligns, in their order, under
/// `-num_alignments` `number` (`PruneSeqalign`), from the subject id of each (`GetSeq_id` of row 1,
/// `None` for discontinuous segments): the plan's one producer of the display's set
/// (`PlannedQuery::shown_end`, `plan_std_align`, `display_end`). A Seq-align of discontinuous
/// segments counts one subject, is taken wherever the walk reaches it and is passed over by the
/// ids' comparison; any other counts one where it is the first such or its id does not `Match`
/// that of the one such before it, and the walk stops before it where the count passes `number`.
/// Without discontinuous segments the set ends at the first Seq-align of the run `number` (a run
/// opens where an id does not match the one before).
struct Prune<'i> {
    number: usize,
    previous: Option<&'i ParsedSeqId>,
    num_align: usize,
    /// The Seq-aligns taken so far (all of them before the first that is not).
    end: usize,
    stopped: bool,
}

impl<'i> Prune<'i> {
    fn new(number: usize) -> Self {
        Prune {
            number,
            previous: None,
            num_align: 0,
            end: 0,
            stopped: false,
        }
    }

    /// Walks the next Seq-align, of subject id `subject_id`: whether the display takes it.
    fn take(&mut self, subject_id: Option<&'i ParsedSeqId>) -> bool {
        if self.stopped {
            return false;
        }
        match subject_id {
            None => self.num_align += 1,
            Some(id) => {
                if self
                    .previous
                    .is_none_or(|previous| compare(id, previous) != Sic::Yes)
                {
                    self.num_align += 1;
                }
                if self.num_align > self.number {
                    self.stopped = true;
                    return false;
                }
                self.previous = Some(id);
            }
        }
        self.end += 1;
        true
    }
}

/// The runs (`align_s_idx`, a query's Seq-aligns' runs in their order) of the Seq-aligns before
/// `shown_end` (`PlannedQuery::display_hits`).
fn shown_runs(align_s_idx: &[u32], shown_end: usize) -> usize {
    shown_end
        .checked_sub(1)
        .map_or(0, |last| align_s_idx[last] as usize + 1)
}

/// Sets `-num_alignments` of each program's report (the cut of its writer's alignments,
/// `QueryGroup::aligned`) to the query's (`PlannedQuery::num_alignments`) before its write.
fn set_num_alignments(
    (blastn, tblastx): (
        Option<&mut BlastnPairwiseReport>,
        Option<&mut TblastxPairwiseReport>,
    ),
    (blastp, blastx): (
        &mut BlastpPairwiseReport,
        Option<&mut BlastxPairwiseOptions>,
    ),
    num_alignments: usize,
) {
    if let Some(report) = blastn {
        report.num_alignments = num_alignments;
    }
    if let Some(report) = tblastx {
        report.num_alignments = num_alignments;
    }
    blastp.num_alignments = num_alignments;
    if let Some(options) = blastx {
        options.num_alignments = num_alignments;
    }
}

/// `PlannedQuery::cut_end` of a query's Seq-aligns' runs `align_s_idx` (in their order) and
/// `shown_end`: the end of the run of the Seq-align before `shown_end` where the one at
/// `shown_end` is of that run too (NCBI's alignment display then ends inside it: a Disc-seg that
/// the count of `-num_alignments` passes, followed by Seq-aligns of its run), else `shown_end`.
fn cut_end(align_s_idx: &[u32], shown_end: usize) -> usize {
    let Some(&run) = shown_end
        .checked_sub(1)
        .and_then(|last| align_s_idx.get(last))
    else {
        return shown_end;
    };
    shown_end
        + align_s_idx[shown_end..]
            .iter()
            .take_while(|&&next| next == run)
            .count()
}

/// The query of the Seq-align query id `query_id` (`ScopeBioseqs::row_query`), for a Seq-align
/// of the plan and for a part of discontinuous segments (`plan_disc_parts`): a sequence that the
/// scope gives (`print_object`'s rule), else LOSAT's internal error.
fn seq_align_row<'r, 'db>(
    scope: &ScopeBioseqs<'_, 'r>,
    query_id: &ParsedSeqId,
    (lookups, scope_inputs, subjects, queries): (
        &mut QueryLookups<'r>,
        &ScopeInputs<'db>,
        &mut Subjects<'db>,
        &[QueryEntry<'r>],
    ),
) -> Result<usize> {
    let row = scope.row_query(query_id, lookups, scope_inputs, subjects)?;
    if !lookups.entry(queries, row).found() {
        return Err(anyhow::anyhow!(
            "LOSAT internal error in blast_formatter: a Seq-align's query id names a location \
             that no place holds, another than its block's"
        ));
    }
    Ok(row)
}

/// Where NCBI's query-anchored alignment display throws on a Seq-align that is no Dense-seg,
/// Std-seg or Dense-diag (a part of discontinuous segments, `plan_disc_parts`).
const DISPLAY_SEQALIGN_SITE: crate::ncbi_exception::ThrowSite = crate::ncbi_exception::ThrowSite {
    file: "src/objtools/align_format/showalign.cpp",
    line: 2049,
    kind: "CException::eUnknown",
    function: Some("BLASTFORMAT::ncbi::align_format::CDisplaySeqalign::DisplaySeqalign"),
};

/// A part of a Seq-align of discontinuous segments that only NCBI's alignment display reads
/// (`PlannedQuery::parts`, `plan_disc_parts`).
struct DiscPart<'a> {
    /// The Seq-align of the parts (an index of `PlannedQuery::aligns`).
    align: u32,
    part: ReadAlign<'a>,
    /// The part's own subject, as `PlannedQuery::subject_of` gives a Seq-align's: the run of the
    /// Seq-align's hit, or a sequence that the hit shows past the hits (`joined_runs`).
    subject: u32,
    /// The part's query (`ScopeBioseqs::row_query`, as `PlannedQuery::rows`).
    row: u32,
}

/// One HSP of a query's alignment display, in its order (`PlannedQuery::display_aligns`): a
/// Seq-align of the query, or a part of one of discontinuous segments (`PlannedQuery::parts`),
/// which the display shows in its Seq-align's hit and its own subject's row.
#[derive(Clone, Copy)]
struct DisplayAlign<'p, 'a> {
    pq: &'p PlannedQuery<'a>,
    /// The Seq-align (an index of `PlannedQuery::aligns`): a part's is that of its parts.
    at: usize,
    /// The part (an index of `PlannedQuery::parts`), whose scores the description table does not
    /// read (it reads its Seq-align's); `None` for the Seq-align itself.
    part: Option<usize>,
    /// Whether it is its Seq-align's first HSP: the Seq-align itself, or its first part.
    first: bool,
}

impl<'p, 'a> DisplayAlign<'p, 'a> {
    fn align(self) -> &'p ReadAlign<'a> {
        match self.part {
            Some(part) => &self.pq.parts[part].part,
            None => &self.pq.aligns[self.at],
        }
    }

    /// Its own subject (`PlannedQuery::subject_of`, `DiscPart::subject`).
    fn subject(self) -> u32 {
        match self.part {
            Some(part) => self.pq.parts[part].subject,
            None => self.pq.subject_of(self.at),
        }
    }

    /// The hit that shows it: its Seq-align's run (`PlannedQuery::align_s_idx`).
    fn rank(self) -> u32 {
        self.pq.align_s_idx[self.at]
    }

    /// Its query (`PlannedQuery::rows`, `DiscPart::row`).
    fn row(self) -> usize {
        match self.part {
            Some(part) => self.pq.parts[part].row as usize,
            None => self.pq.rows[self.at],
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1125-1147
/// The HSPs of a query's alignment display (`PlannedQuery::display_aligns`).
struct DisplayAligns<'p, 'a> {
    pq: &'p PlannedQuery<'a>,
    /// The next Seq-align (an index of `aligns`) and the next part (of `parts`).
    at: usize,
    part: usize,
}

impl<'p, 'a> Iterator for DisplayAligns<'p, 'a> {
    type Item = DisplayAlign<'p, 'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let pq = self.pq;
        // NCBI's display ends at `shown_end`: the rest of a run that it ends inside is not shown
        // (`PlannedQuery::cut_end`; one compare per Seq-align).
        if self.at == pq.shown_end {
            self.at = pq.cut_end;
        }
        let at = self.at;
        if at >= pq.align_s_idx.len() {
            return None;
        }
        // (Most queries have no parts: one compare per Seq-align.)
        if pq
            .parts
            .get(self.part)
            .is_some_and(|part| part.align as usize == at)
        {
            // Whether the part `i` is past the Seq-align's.
            let ends = |i: usize| pq.parts.get(i).is_none_or(|next| next.align as usize != at);
            let first = self.part == 0 || ends(self.part - 1);
            // A Seq-align that the report never converts is one unconverted HSP, as without
            // parts (`never_converted`): its parts are passed over.
            if first && pq.never_converted(at).is_some() {
                while !ends(self.part) {
                    self.part += 1;
                }
            } else {
                let part = self.part;
                self.part += 1;
                if ends(self.part) {
                    self.at += 1;
                }
                return Some(DisplayAlign {
                    pq,
                    at,
                    part: Some(part),
                    first,
                });
            }
        }
        self.at += 1;
        Some(DisplayAlign {
            pq,
            at,
            part: None,
            first: true,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1125-1147
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1986-2049
/// The parts of a query's Seq-aligns of discontinuous segments that NCBI's query-anchored
/// alignment display shows where only it reads them (`display_disc`): each such Seq-align before
/// `shown_end` and before the display's `end` is replaced by its parts, one level, in order
/// (`ExtractSeqalignSetFromDiscSegs`). Each part is read as a Seq-align that only the display
/// reads: its query row (`row_query`), its subject looked up (`Subjects::index_of`, also in a
/// hit past `-num_descriptions` and `-num_alignments`), the masks' ids (`MaskIdCheck`); it is an
/// HSP of that hit shown in its own subject's row, a sequence other than the run's noted as shown
/// in the hit (`note_bioseq`, for any input).
/// Where its subject has a Bioseq (the display skips a part without one before it reads the
/// part's segments, showalign.cpp:1997-2003), the display throws at a part that is no Dense-seg,
/// Std-seg or Dense-diag, and at a Std-seg that does not convert (`plan_std_align`): `end` at the
/// part's Seq-align, and no part after it.
fn plan_disc_parts<'a, 'db, 'r>(
    (aligns, align_s_idx, shown_end, display_disc): (&[ReadAlign<'a>], &[u32], usize, bool),
    (runs, run_ids, first_query_id): (&[u32], &[&'a ParsedSeqId], Option<&'a ParsedSeqId>),
    (joined, mask_check, row_ids): (
        &mut JoinedBioseqs<'a>,
        &mut MaskIdCheck<'a>,
        &mut HashMap<usize, &'a ParsedSeqId>,
    ),
    (subjects, inputs, scope): (
        &mut Subjects<'db>,
        &ObjectInputs<'db>,
        &ScopeBioseqs<'_, 'r>,
    ),
    (lookups, scope_inputs, queries): (&mut QueryLookups<'r>, &ScopeInputs<'db>, &[QueryEntry<'r>]),
    (sort, view, tblastx): (ReportSort, PairwiseView, bool),
    end: &mut Option<(usize, crate::ncbi_exception::NcbiException)>,
) -> Result<Vec<DiscPart<'a>>> {
    let mut parts = Vec::new();
    if !display_disc {
        return Ok(parts);
    }
    let last = end.as_ref().map_or(shown_end, |&(at, _)| shown_end.min(at));
    for (at, align) in aligns[..last].iter().enumerate() {
        let run = align_s_idx[at] as usize;
        let before = parts.len();
        for part in align.disc_parts() {
            let (Ok(query_id), Ok(id)) = (part.seq_id(0), part.seq_id(1)) else {
                return Err(refused(
                    "a part of discontinuous segments whose Seq-ids do not read",
                ));
            };
            let row = seq_align_row(scope, query_id, (lookups, scope_inputs, subjects, queries))?;
            // Looked up: the display reads each part that it shows, also of a hit past
            // `-num_descriptions` and `-num_alignments` (`shown_runs`).
            let source = subjects.index_of(inputs, scope, id)?;
            let source_at = u32::try_from(source).unwrap_or(u32::MAX);
            let (subject, subject_id) = if source_at == runs[run] {
                (run, run_ids[run])
            } else {
                let (joined_at, first_id) = joined.note_bioseq(run, source_at, id);
                (runs.len() + joined_at, first_id)
            };
            mask_check.visit(
                first_query_id.unwrap_or(query_id),
                (query_id, id),
                subject_id,
            );
            row_ids.entry(row).or_insert(query_id);
            let has_bioseq = !matches!(subjects.sources[source], SubjectSource::NoBioseq(_));
            let mut part_end = None;
            if has_bioseq && !matches!(part.variant(), "denseg" | "std" | "dendiag") {
                part_end = Some((
                    at,
                    crate::ncbi_exception::NcbiException::new(
                        DISPLAY_SEQALIGN_SITE,
                        "Input Seq-align should be Denseg, Stdseg or Dendiag!",
                    ),
                ));
            } else if has_bioseq {
                plan_std_align(
                    &part,
                    (at, 0),
                    (sort, view, tblastx),
                    (0, true),
                    (&mut None, &mut false, &mut part_end),
                    &mut SortFailures::default(),
                )?;
            }
            // The display shows none of the Seq-align's parts (`DisplayAligns`: it is never
            // converted).
            if part_end.is_some() {
                *end = part_end;
                parts.truncate(before);
                return Ok(parts);
            }
            parts.push(DiscPart {
                align: u32::try_from(at).unwrap_or(u32::MAX),
                part,
                subject: u32::try_from(subject).unwrap_or(u32::MAX),
                row: u32::try_from(row).unwrap_or(u32::MAX),
            });
        }
    }
    Ok(parts)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1817-1824,1941-1948
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1556
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1911-1915
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2009
/// Where NCBI's alignment display ends in the run `run` of a query's Seq-aligns `aligns` (their
/// runs `align_s_idx`), a run with a Std-seg Seq-align whose ranges or conversion to a Dense-seg
/// do not read (`std_range_stops`, `ReadAlign::dense_seg`) where the description table reads none
/// of its segments (`table_reads`: its first Seq-align gives the table its values, or the query
/// has no table): the display converts each Seq-align of its pruned set (`aligns[..shown_end]`,
/// `Prune`) as it reaches it, without a range first, and the first that throws ends the report
/// there (`PlannedQuery::end`; a stop of another kind is `validate_object_hits`'). `None` where
/// each conversion passes. No part of NCBI's report reads the segments of the run's Seq-aligns
/// past that set (NCBI BLAST+ 2.17.0 writes the report of the same archive without the Std-seg
/// that does not read, line WQA item D43, review r6b's M1; with a Disc-seg before it that the
/// prune counts, line WQA item D43-discqa, review r2's N2): they are never converted
/// (`placeholders`; where the description table runs, the run's first gives it its `seq_`
/// scores, `unconverted_hit`). `aligns` are the query's Seq-aligns up to the run's last, with
/// their runs.
fn display_end(
    (aligns, align_s_idx): (&[ReadAlign<'_>], &[u32]),
    run: usize,
    shown_end: usize,
    tblastx: bool,
    placeholders: &mut Placeholders,
) -> Option<(usize, crate::ncbi_exception::NcbiException)> {
    let from = align_s_idx.partition_point(|&s_idx| (s_idx as usize) < run);
    let shown = shown_end.clamp(from, aligns.len());
    let end = aligns[from..shown]
        .iter()
        .enumerate()
        .find_map(|(at, align)| match align.dense_seg(tblastx) {
            Err(ReadStop::Stop(Stop::Exception(exception)))
                if !super::archive::is_serial_exception(&exception) =>
            {
                Some((from + at, exception))
            }
            _ => None,
        });
    if end.is_none() {
        placeholders.extend((shown..aligns.len()).map(|at| (at, None)));
    }
    end
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4215-4240
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4310
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2906-2935
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1490
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
/// The reads of the description table's values of one run of a query's Seq-aligns `run`
/// (`x_GetScoreInfoForTable`), in NCBI's order: the scores of the run's first Seq-align
/// (`GetSeqAlignSetCalcParamsFromASN`, `ReadAlign::table_hsp_num`); where they give no `hspNum`,
/// its scores again (`GetSeqAlignCalcParams`' `GetAlnScores`, `ReadAlign::scores`), each
/// Seq-align's range of row 0 and of row 1 (`ReadAlign::row_range`) with the first's strands after
/// its ranges (`ReadAlign::row_strand`, `GetSeqAlignCoverageParams`), then each one's
/// `GetAlignmentLength`, whose `GetDenseg` throws NCBI's `CInvalidChoiceSelection` on
/// discontinuous segments (`ReadAlign::dense_seg`), and its scores. Whether the table reads the
/// run's segments; the first read that stops.
fn table_reads(run: &[ReadAlign<'_>]) -> std::result::Result<bool, ReadStop> {
    let Some(first) = run.first() else {
        return Ok(false);
    };
    if first.table_hsp_num()? != 0 {
        return Ok(false);
    }
    first.scores()?;
    for (n, align) in run.iter().enumerate() {
        align.row_range(0)?;
        align.row_range(1)?;
        if n == 0 {
            align.row_strand(0)?;
            align.row_strand(1)?;
        }
    }
    for align in run {
        align.dense_seg(false)?;
        align.scores()?;
    }
    Ok(true)
}

/// Notes the `seq_` scores of the Seq-align `align` at index `at` of its query where it carries
/// them (not -1; `PlannedQuery::seq_scores`): false where they do not read.
fn note_seq_scores(align: &ReadAlign<'_>, at: usize, out: &mut Vec<(u32, [f64; 2])>) -> bool {
    let Ok(table) = align.table_values() else {
        return false;
    };
    let seq = seq_scores(table);
    if seq != [-1.0; 2] {
        out.push((u32::try_from(at).unwrap_or(u32::MAX), seq));
    }
    true
}

/// The `seq_evalue` and `seq_percent_identity` of `table` (`SortValues::seq_scores`).
fn seq_scores(table: TableValues) -> [f64; 2] {
    [table.evalue, table.percent_identity]
}

/// The refusal of a Seq-align whose `seq_` scores do not read under `-sorthits` or `-sorthsps`
/// where the description table runs and NCBI reads them (`sorted_unread_refusal`).
fn sorted_table_scores_refusal() -> anyhow::Error {
    refused(
        "a Seq-align with -sorthits or -sorthsps above 0 whose seq_ scores do not read (NCBI \
         BLAST+ reads those of the Seq-align that the sort puts first in its subject's: its \
         description table, and -sorthits 3 as it compares the subjects)",
    )
}

/// Under `-sorthits` or `-sorthsps` above 0, the reads of one query's sort that fail
/// (`sorted_conversions`' inputs, by index in its Seq-aligns, in that order): the Std-segs that
/// do not convert with their stops, the rows whose ranges do not read (`std_range_stops`) and the
/// conversions that LOSAT does not write.
#[derive(Clone, Default)]
struct SortFailures {
    failures: Vec<(usize, Stop)>,
    range_failures: Vec<(usize, [Option<Stop>; 2])>,
    /// Refused only where the sort or the report reaches that conversion (`sorted_conversions`).
    unsupported: Vec<(usize, &'static str)>,
}

impl SortFailures {
    fn is_empty(&self) -> bool {
        self.failures.is_empty() && self.range_failures.is_empty() && self.unsupported.is_empty()
    }
}

/// One query's inputs to its sort under `-sorthits` or `-sorthsps` (`sorted_order`,
/// `front_global`, `sorted_conversions`): its Seq-aligns `aligns` with
/// their runs `s_idxs`, the reads of the sort that fail (`failed`), the sort and whether the
/// program is TBLASTX (`tblastx`). Made once per query after its plan's loop, and of a planned
/// query by its deferred check (`check_deferred`) and by the report's reads of its sort
/// (`PlannedQuery::sort_inputs`), and of a query's hits by `sorted_read_hits`.
#[derive(Clone, Copy)]
struct SortInputs<'a, 'r> {
    aligns: &'a [ReadAlign<'r>],
    s_idxs: &'a [u32],
    failed: &'a SortFailures,
    sort: ReportSort,
    tblastx: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1563-1590
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4490
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
/// Under a sort where the description table runs (`PlannedQuery::sorted_table`), the refusal of
/// the Seq-aligns `unread` of `pq` (by index in its Seq-aligns, ascending) whose `seq_` scores do
/// not read, where NCBI reads them (`GetSeqAlignSetCalcParamsFromASN` of a hit reads only its
/// first Seq-align's): the sort by percent identity (`-sorthits 3`) of the hits it compares, as
/// they are then (`hit_sort::FailedRead::Scores`), and the table of each of its first
/// `num_descriptions` hits after the sort. NCBI reads no other's: those are written. Refused too
/// where the sort's order does not reach its end here.
fn sorted_unread_refusal(
    pq: &PlannedQuery<'_>,
    unread: &[u32],
    sort: crate::report::hit_sort::ReportSort,
    tblastx: bool,
    num_descriptions: usize,
) -> Result<()> {
    let mut scores =
        sorted_table_scores(pq, (sort, tblastx)).map_err(|_| sorted_table_scores_refusal())?;
    for &i in unread {
        scores[i as usize].unread_table = true;
    }
    let Some((hits, None)) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        &pq.align_s_idx,
        &scores,
        &sorted_seq_align_ids(&pq.aligns),
        sort,
        tblastx,
    ) else {
        return Err(sorted_table_scores_refusal());
    };
    // The table reads the first Seq-align of each of its lines.
    let table_reads_unread = hits
        .iter()
        .take(num_descriptions)
        .filter_map(|group| group.first())
        .any(|&first| scores[first].unread_table);
    if table_reads_unread {
        return Err(sorted_table_scores_refusal());
    }
    Ok(())
}

/// The values that the sort `sort` of `pq` reads of each of its Seq-aligns (`sort_values`, with
/// the Seq-aligns that do not convert or read, `PlannedQuery::sort_failures`).
fn sorted_table_scores(
    pq: &PlannedQuery<'_>,
    (sort, tblastx): (crate::report::hit_sort::ReportSort, bool),
) -> Result<Vec<crate::report::hit_sort::HspScores>> {
    let no_failures = SortFailures::default();
    let inputs = pq.sort_inputs(&no_failures, (sort, tblastx));
    let values = sort_values(inputs.aligns, inputs.failed, (sort, tblastx))?;
    Ok(values.iter().map(SortValues::scores).collect())
}

/// The deferred checks of the planned queries that an error or a stop waits for, in NCBI's order:
/// their description tables (`check_planned_tables`), then under a sort their Seq-aligns' scores
/// (`sorted_conversions`). `sources_end`: where the sources of the last planned query end (its
/// own stop keeps them, as the plan's does). `Some(true)`: the report now ends at a query
/// (`stopped`, `planned` and the sources cut there); `Some(false)`: placeholders were added;
/// `None`: nothing changed.
fn check_deferred(
    planned: &mut Vec<PlannedQuery<'_>>,
    (sources, sources_end): (&mut Vec<SubjectSource>, usize),
    stopped: &mut Option<(usize, anyhow::Error, bool)>,
    (counts, sort, tblastx): (
        &crate::blastinput::report_counts::ReportCounts,
        crate::report::hit_sort::ReportSort,
        bool,
    ),
) -> Result<Option<bool>> {
    if let Some((q_stop, end)) = check_planned_tables(planned, counts.num_descriptions)? {
        sources.truncate(planned[q_stop].sources_before);
        planned.truncate(q_stop);
        *stopped = Some((q_stop, end, true));
        return Ok(Some(true));
    }
    let mut changed = None;
    for q in 0..planned.len() {
        let pq = &mut planned[q];
        if !std::mem::take(&mut pq.sort_unchecked)
            || !(pq.aligns.iter()).any(|align| matches!(align.scores(), Err(ReadStop::Stop(_))))
        {
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
        // The sort and its table read the scores where `sorted_conversions` says (as the plan
        // asks it where a Seq-align fails another read), the alignment display skips the HSP.
        // No Seq-align of the query fails another read of the sort (else the plan asked
        // `sorted_conversions` itself, `sort_checked`): its failures (`sort_failures`) are none.
        debug_assert!(pq.sort_failures.is_none());
        let no_failures = SortFailures::default();
        let inputs = SortInputs {
            aligns: &pq.aligns,
            s_idxs: &pq.align_s_idx,
            failed: &no_failures,
            sort,
            tblastx,
        };
        let sorted = sorted_conversions(
            inputs,
            (
                if pq.sorted_table {
                    counts.num_descriptions
                } else {
                    0
                },
                counts.num_alignments,
            ),
        )?;
        let end = match sorted {
            SortedConversions::Never(sorted) => {
                pq.placeholders = sorted;
                changed = Some(false);
                continue;
            }
            SortedConversions::Display {
                at,
                exception,
                placeholders,
            } => {
                pq.end = Some(Box::new((at, exception)));
                pq.placeholders = placeholders;
                None
            }
            SortedConversions::Stop(stop) => Some((q, super::archive::stop_error(stop), true)),
        };
        // The report ends at this query, after its alignments' display or with the sort's stop
        // after its `Query=` lines: no later query's report, nor its sources.
        sources.truncate(
            planned
                .get(q + 1)
                .map_or(sources_end, |next| next.sources_before),
        );
        planned.truncate(if end.is_some() { q } else { q + 1 });
        *stopped = end;
        return Ok(Some(true));
    }
    Ok(changed)
}

/// Replays `table_end` on any earlier planned queries whose description-table check was deferred.
fn check_planned_tables(
    planned: &mut [PlannedQuery<'_>],
    num_descriptions: usize,
) -> Result<Option<(usize, anyhow::Error)>> {
    for (q, pq) in planned.iter_mut().enumerate() {
        if !pq.table_unchecked {
            continue;
        }
        pq.table_unchecked = false;
        let mut table_read = 0usize;
        let mut display_disc = false;
        if let Some(end) = table_end(
            &pq.aligns,
            &pq.align_s_idx,
            &mut table_read,
            pq.hits,
            num_descriptions,
            &mut display_disc,
        )? {
            return Ok(Some((q, end)));
        }
    }
    Ok(None)
}

/// The end of the report where the description table processes the runs of a query's Seq-aligns
/// `aligns` (in the order of their runs) before the run `until`, from the run `table_read` on
/// and not past the first `num_descriptions` runs, each as `table_reads` reads it (the runs
/// before `table_read` read without a stop): NCBI's table processes a run when it has read the
/// Seq-ids of the first Seq-align of the next, or the query's Seq-aligns end, of any run. NCBI's
/// exception of the first read that stops (`archive::stop_error`; also that of `GetDenseg` on
/// discontinuous segments, `ReadAlign::dense_seg`) is the end; a stop that NCBI has no result
/// for, or a form that LOSAT does not read as NCBI, is refused. A run that holds discontinuous
/// segments and whose values the table takes from its scores alone (an `hspNum` that is not 0)
/// sets `display_disc`: only the alignments' display reads them.
fn table_end(
    aligns: &[ReadAlign<'_>],
    align_s_idx: &[u32],
    table_read: &mut usize,
    until: usize,
    num_descriptions: usize,
    display_disc: &mut bool,
) -> Result<Option<anyhow::Error>> {
    while *table_read < until.min(num_descriptions) {
        let at = *table_read;
        let from = align_s_idx.partition_point(|&s_idx| (s_idx as usize) < at);
        let to = align_s_idx.partition_point(|&s_idx| (s_idx as usize) <= at);
        let run = &aligns[from..to];
        match table_reads(run) {
            Err(ReadStop::Stop(
                stop @ (Stop::Exception(_)
                | Stop::InvalidSelection { .. }
                | Stop::Unassigned { .. }),
            )) => return Ok(Some(super::archive::stop_error(stop))),
            Err(other) => return Err(read_stop(other)),
            Ok(read) => {
                *display_disc |= !read && run.iter().any(|align| align.variant() == "disc");
                *table_read += 1;
            }
        }
    }
    Ok(None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3118
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1353
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1097-1124
/// The end of the report of a query's Seq-aligns `aligns` that hold discontinuous segments under
/// the sort of `-sorthits` or `-sorthsps` above 0 (`sort`), where the description table runs,
/// after the query's `Query=` block: the sort (`SortSeqalignForSortableFormat`) reads every
/// Seq-align's subject id and makes the hits of the runs `runs` (`HspListToHitList`), then its
/// comparisons read scores (`GetAlnScores`, `GetSeqAlignSetCalcParamsFromASN`), ranges and the
/// alignment length (`GetAlignmentLength`, whose `GetDenseg` throws NCBI's
/// `CInvalidChoiceSelection` on discontinuous segments), reorder each hit's Seq-aligns and, by
/// `-sorthits` above 0, the hits, which puts hits of one subject next to each other; the
/// description table then processes the first `-num_descriptions` of its runs of subject ids in
/// that order (one run of hits next to each other), each from the scores of its first Seq-align
/// (`ReadAlign::table_hsp_num`, then `table_reads`). With `runs` no more than `num_descriptions`
/// the table reads every run, so NCBI's exception comes in every order where every read of every
/// Seq-align that the sort or the table may make before it holds and where no Seq-align that may
/// come first in the table's run of the discontinuous segments (one of their hit, or by
/// `-sorthits` above 0 of their subject) gives the table its values. Otherwise the order decides
/// which read stops first, or whether only the alignments' display reads the segments, and it is
/// refused; a form that LOSAT does not read as NCBI is refused by its name.
fn disc_sorted_end(
    aligns: &[ReadAlign<'_>],
    align_s_idx: &[u32],
    runs: &[u32],
    num_descriptions: usize,
    sort: ReportSort,
) -> Result<anyhow::Error> {
    if runs.len() > num_descriptions {
        return Err(refused(
            "a discontinuous Seq-align with -sorthits or -sorthsps above 0 and more subjects \
             than -num_descriptions",
        ));
    }
    // What may share a run of the table with discontinuous segments: their hit, and where the
    // hits are sorted, their subject's other hits.
    let hits_move = sort.hits.is_some_and(|hits| hits > 0);
    let group = |s_idx: u32| {
        if hits_move {
            runs[s_idx as usize]
        } else {
            s_idx
        }
    };
    let disc_groups: Vec<u32> = aligns
        .iter()
        .zip(align_s_idx)
        .filter(|(align, _)| align.variant() == "disc")
        .map(|(_, &s_idx)| group(s_idx))
        .collect();
    for (align, s_idx) in aligns.iter().zip(align_s_idx) {
        let reads = || -> std::result::Result<i64, ReadStop> {
            let hsp_num = align.table_hsp_num()?;
            align.scores()?;
            align.row_range(0)?;
            align.row_range(1)?;
            align.row_strand(0)?;
            align.row_strand(1)?;
            if align.variant() != "disc" {
                align.dense_seg(false)?;
            }
            Ok(hsp_num)
        };
        match reads() {
            Ok(hsp_num) if hsp_num == 0 || !disc_groups.contains(&group(*s_idx)) => {}
            Err(ReadStop::Unsupported(what)) => return Err(refused(what)),
            _ => {
                return Err(refused(
                    "a discontinuous Seq-align with -sorthits or -sorthsps above 0 among \
                     Seq-aligns whose scores, ranges or other segments do not read (the sort's \
                     order decides which of them NCBI BLAST+ reads first), or where a Seq-align \
                     that the sort may put first in the description table's run of its subject \
                     carries a seq_hspnum score other than 0, from which the table takes its \
                     values",
                ));
            }
        }
    }
    Ok(super::archive::invalid_archive())
}

/// One-entry cache of the last subject sequence read by [`QueryArchiveSequences`] so repeated
/// segment reads of one subject avoid re-reading while peak memory stays O(1).
#[derive(Default)]
struct AnchoredSubjectCache {
    protein: Option<(u32, Vec<u8>)>,
    ambiguity: Option<(u32, crate::seqdb::NucleotideAmbiguity)>,
    bioseq: Option<((u8, usize), Vec<u8>)>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4545-4572
/// The sequences of one query's query-anchored report (outfmt 1 to 4,
/// `query_anchored::ReportSequences`), holding only that query's letters and reading subject
/// letters and labels on demand (matching NCBI's per-query formatting so undisplayed subjects take
/// zero memory).
struct QueryArchiveSequences<'a, 'r> {
    query_idx: usize,
    /// The block's query, whose letters and label (`anchored_query_sequence`) are read at the
    /// first read of a group's display (`query`): none where no group reads them.
    query: &'a QueryEntry<'r>,
    query_sequence: OnceLock<(Vec<u8>, Vec<u8>)>,
    /// Whether the section reads letters: none in that of the query whose display throws first
    /// (`PlannedQuery::reads_no_letters`), which ends before any.
    reads_letters: bool,
    /// Each run's subject is the block query's own sequence (`PlannedQuery::self_runs`).
    self_runs: &'a [bool],
    /// The sequence of each HSP's query row, by its index in the query's hits (one hit per
    /// Seq-align, `PlannedQuery::hsp_queries`).
    hsp_queries: &'a [SeqKey],
    /// The letters and label of each query row of another sequence (`SeqKey::Row`, by its
    /// index of `QueryLookups::entry`), read at the first read of a group's display (`row`).
    rows: HashMap<u32, (&'a QueryEntry<'r>, OnceLock<(Vec<u8>, Vec<u8>)>)>,
    /// The merged groups of the section whose display throws at a read of their rows' letters
    /// (`UnreadRows`, `ReportSequences::group_unread`), which read none.
    unread_groups: &'a [usize],
    /// The query rows whose Bioseqs are of the other molecule than the subjects' or the
    /// section's rows' (`other_query_rows`), each with whether it is a protein (`ReportSequences::other_query_row`, `OtherRows`).
    other_rows: &'a [(SeqKey, bool)],
    queries: &'a [QueryEntry<'r>],
    subject_bioseqs: &'a [crate::report::archive::read::request::Bioseq<'r>],
    sources: &'a [SubjectSource],
    q_runs: &'a [u32],
    /// The rows' Seq-ids (`PlannedQuery::query_id`, `run_ids`, `row_ids`).
    query_id: Option<&'a ParsedSeqId>,
    run_ids: &'a [&'a ParsedSeqId],
    row_ids: &'a HashMap<usize, &'a ParsedSeqId>,
    shown: &'a [SourceShown],
    db: Option<&'a crate::seqdb::SeqDb>,
    cache: std::sync::Mutex<AnchoredSubjectCache>,
    /// The masks of each query with their frames (`query_masks`); only a translated query's
    /// keep them in the sections (`ReportSequences::query_masks`).
    query_masks: &'a [Vec<(i32, i32, i8)>],
    query_framed: bool,
    /// The writer passes 0 for this query (TBLASTN's and BLASTX's writers, which have no query
    /// range and write their one query as their first; `check_query`).
    rebased: bool,
    /// The formatter's genetic codes, whose display translations a row of the width 3 reads
    /// (`ReportSequences::query_genetic_code`, `subject_genetic_code`): the query's and the
    /// subjects' of the translated programs, and a nucleotide query row of a BLASTP section
    /// (`other_rows`). NCBI's display sets both for every program (showalign.cpp:2100-2101);
    /// their tables are built at the first translated row.
    codes: &'a GeneticCodes,
    show_gis: bool,
    /// Whether the object's HSPs are untranslated protein rows (`protein_rows`), whose query
    /// Bioseq whose every read throws gives no letters (`anchored_query_sequence`).
    protein_rows: bool,
    /// Whether NCBI's scope finds each subject's Bioseq a protein, by subject index
    /// (`section_found_proteins`, `ReportSequences::subject_proteins`).
    found: &'a [bool],
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
/// The query rows of a query's section whose Bioseqs are of the other molecule than its subjects'
/// or than the section's query rows (`rows_protein`, the molecule that the section's HSPs give an
/// unmarked query row: `archive_section_hsps`, `Hsps::hsp`), each with whether it is a protein
/// (`ReportSequences::other_query_row`): `CAlnMix` tells a row's molecule by its Bioseq
/// (`IsProtein`), so a query Bioseq that an untranslated Seq-align's query id finds, of the other
/// molecule than the subjects (a protein against BLASTN's, a nucleotide sequence against BLASTP's),
/// mixes both kinds (`aln_mix::merge`), whatever the first query's molecule; one of the other
/// molecule than the section's rows keeps its own whatever the subjects (a nucleotide row against
/// BLASTP's subjects found nucleotides: blast_formatter rows `l2q_bnn_*`). `query` is the block's
/// query (`SeqKey::Query`), `hsp_queries` the query rows of its Seq-aligns
/// (`PlannedQuery::hsp_queries`) and `runs` its subjects (`PlannedQuery::runs`) by their sources.
/// Asked once, before the object's first byte (`validate_object_hits`), which keeps the rows for
/// the writer (`OtherRows`). A query's molecule is its entry's (`QueryEntry::nucleotide`, its
/// Bioseq's `bioseq_protein`).
fn other_query_rows<'r>(
    query: &QueryEntry<'r>,
    hsp_queries: &[SeqKey],
    (queries, lookups): (&[QueryEntry<'r>], &QueryLookups<'r>),
    (subject_bioseqs, sources, runs): (
        &[crate::report::archive::read::request::Bioseq<'r>],
        &[SubjectSource],
        &[u32],
    ),
    db: Option<&crate::seqdb::SeqDb>,
    (translated, rows_protein): (Option<Translated>, bool),
) -> Vec<(SeqKey, bool)> {
    let mut other_rows = Vec::new();
    if translated.is_some() {
        return other_rows;
    }
    let protein_bioseq = super::tabular::bioseq_protein;
    let subjects_of = |protein: bool| {
        runs.iter().any(|&at| match sources[at as usize] {
            SubjectSource::Database { .. } => {
                db.is_some_and(|db| (db.seqtype() == SeqType::Protein) == protein)
            }
            SubjectSource::Bioseq(idx) => protein_bioseq(subject_bioseqs[idx]) == protein,
            SubjectSource::Query(idx) => queries[idx]
                .bioseq()
                .is_some_and(|_| queries[idx].nucleotide != protein),
            SubjectSource::NoBioseq(_) => false,
        })
    };
    // Whether a subject is of each molecule, asked once, by the first entry of the other one
    // that is of the section's rows' molecule.
    let mut subjects: [Option<bool>; 2] = [None; 2];
    let mut other = |entry: &QueryEntry<'_>| {
        let protein = entry.bioseq().map(|_| !entry.nucleotide)?;
        let subject_protein = !protein;
        (protein != rows_protein
            || *subjects[usize::from(subject_protein)]
                .get_or_insert_with(|| subjects_of(subject_protein)))
        .then_some(protein)
    };
    if let Some(protein) = other(query) {
        other_rows.push((SeqKey::Query, protein));
    }
    let mut seen = FxHashSet::default();
    for &key in hsp_queries {
        if let SeqKey::Row(row) = key {
            if seen.insert(row) {
                if let Some(protein) = other(lookups.entry(queries, row as usize)) {
                    other_rows.push((key, protein));
                }
            }
        }
    }
    other_rows
}

impl<'a, 'r> QueryArchiveSequences<'a, 'r> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        (query_idx, query): (usize, &'a QueryEntry<'r>),
        (self_runs, hsp_queries, other_rows): (&'a [bool], &'a [SeqKey], &'a [(SeqKey, bool)]),
        (queries, lookups): (&'a [QueryEntry<'r>], &'a QueryLookups<'r>),
        subject_bioseqs: &'a [crate::report::archive::read::request::Bioseq<'r>],
        sources: &'a [SubjectSource],
        planned: &'a PlannedQuery<'_>,
        (shown, found): (&'a [SourceShown], &'a [bool]),
        db: Option<&'a crate::seqdb::SeqDb>,
        query_masks: &'a [Vec<(i32, i32, i8)>],
        (view, translated, protein_rows): (PairwiseView, Option<Translated>, bool),
        codes: &'a GeneticCodes,
        show_gis: bool,
        unread_groups: &'a [usize],
    ) -> Self {
        let query_framed = matches!(translated, Some(Translated::Blastx | Translated::Tblastx));
        // The section of the query whose display throws first reads no letter
        // (`PlannedQuery::reads_no_letters`): it ends before any.
        let reads_letters = !planned.reads_no_letters(view);
        let mut rows = HashMap::new();
        for &key in hsp_queries {
            if let SeqKey::Row(row) = key {
                rows.entry(row)
                    .or_insert_with(|| (lookups.entry(queries, row as usize), OnceLock::new()));
            }
        }
        Self {
            query_idx,
            query,
            query_sequence: OnceLock::new(),
            reads_letters,
            unread_groups,
            self_runs,
            hsp_queries,
            rows,
            other_rows,
            queries,
            subject_bioseqs,
            sources,
            q_runs: &planned.runs,
            query_id: planned.query_id,
            run_ids: &planned.run_ids,
            row_ids: &planned.row_ids,
            shown,
            db,
            cache: std::sync::Mutex::new(AnchoredSubjectCache::default()),
            query_masks,
            query_framed,
            rebased: matches!(translated, Some(Translated::Blastx | Translated::Tblastn)),
            codes,
            show_gis,
            protein_rows,
            found,
        }
    }

    /// The letters and label of the block's query (`anchored_query_sequence`), read at the first
    /// read of a group's display: a group whose display reads a Bioseq that does not read whole
    /// is one that writes its heading alone, or refused, before the object's first byte
    /// (`validate_object_hits`, which also takes the database's errors of each query).
    fn query(&self) -> &(Vec<u8>, Vec<u8>) {
        self.query_sequence
            .get_or_init(|| self.read_sequence(self.query, "query"))
    }

    /// `query` of the query row of another sequence `row` (`SeqKey::Row`); none for a row that no
    /// HSP has.
    fn row(&self, row: u32) -> Option<&(Vec<u8>, Vec<u8>)> {
        let (entry, sequence) = self.rows.get(&row)?;
        Some(sequence.get_or_init(|| self.read_sequence(entry, "query row")))
    }

    /// `anchored_query_sequence` of `entry` (`what` in the panic of a read that the pre-pass
    /// should have refused); none in a section that reads no letters (`reads_letters`).
    fn read_sequence(&self, entry: &QueryEntry<'_>, what: &str) -> (Vec<u8>, Vec<u8>) {
        if !self.reads_letters {
            return Default::default();
        }
        anchored_query_sequence(entry, self.db, self.show_gis, self.protein_rows)
            .unwrap_or_else(|error| panic!("{what} letters validated in pre-pass: {error}"))
    }
}

/// Whether NCBI's scope finds a protein for each subject of a query's section, by subject index
/// (`runs`: each subject's source; `SubjectSource::found_protein`), in `out` (cleared first, a
/// buffer that the sections of the queries share): read once per subject of the section, which
/// the merge of its HSPs (`Hsps::set_subject_proteins`) and its rows' reads
/// (`query_anchored::Sequences::is_protein`) look up.
fn section_found_proteins(
    runs: &[u32],
    sources: &[SubjectSource],
    (subjects, queries): (
        &[crate::report::archive::read::request::Bioseq<'_>],
        &[QueryEntry<'_>],
    ),
    db: Option<&crate::seqdb::SeqDb>,
    out: &mut Vec<bool>,
) {
    out.clear();
    out.extend(
        runs.iter()
            .map(|&at| sources[at as usize].found_protein(subjects, queries, db)),
    );
}

/// The letters and label of a query row's sequence in a query-anchored report: a query Bioseq of
/// the request (or the `-subject` Bioseq of a query location), or a query location's database
/// sequence (its letters whole and the ids of its definition line, the Bioseq that the database's
/// loader gives). A query Bioseq whose every read throws gives no letters in a report of
/// untranslated protein rows (`read_query_bioseq` with `protein_rows`; the writer's
/// `query_anchored::write_unreadable_section` reads none).
fn anchored_query_sequence(
    query: &QueryEntry<'_>,
    db: Option<&crate::seqdb::SeqDb>,
    show_gis: bool,
    protein_rows: bool,
) -> Result<(Vec<u8>, Vec<u8>)> {
    let (letters, ids): (Vec<u8>, Vec<ParsedSeqId>) = match query.letters(db) {
        Some(Ok(QueryLetters::Bioseq(bioseq))) => {
            let mut letters = Vec::new();
            if let Some(map) = read_query_bioseq(bioseq, protein_rows).map_err(unread_letters)? {
                map.letters(0, map.length().unwrap_or(0), &mut letters);
            }
            (letters, bioseq.ids().cloned().collect())
        }
        Some(Ok(QueryLetters::Database(letters))) => (letters, query.located_ids().to_vec()),
        Some(Err(error)) => {
            return Err(crate::algorithm::common::database::database_error(
                error, PROGRAM,
            ))
        }
        None => unreachable!("a query row's sequence that NCBI's scope gives"),
    };
    let mut label = Vec::new();
    fill_seqid(&ids, show_gis, &mut label);
    Ok((letters, label))
}

/// Appends the letters `from..=to` of `letters`, which start at position `start`, as far as they
/// go.
fn push_letters(letters: &[u8], start: u64, from: u64, to: u64, out: &mut Vec<u8>) {
    let (Some(from), Some(to)) = (from.checked_sub(start), to.checked_sub(start)) else {
        return;
    };
    let Ok(from) = usize::try_from(from) else {
        return;
    };
    let end = usize::try_from(to)
        .map_or(usize::MAX, |to| to.saturating_add(1))
        .min(letters.len());
    if let Some(range) = letters.get(from..end) {
        out.extend_from_slice(range);
    }
}

/// The letters of a subject that [`QueryArchiveSequences`] reads: a protein's or a Bioseq's whole,
/// or a database nucleotide's ambiguity data, whose ranges are read on demand.
enum LettersRead<'c> {
    Letters(&'c [u8]),
    Nucleotide(
        &'c crate::seqdb::SeqDb,
        u32,
        &'c crate::seqdb::NucleotideAmbiguity,
    ),
}

impl QueryArchiveSequences<'_, '_> {
    /// Checks the query index a writer passes: 0 from the writers without a query range
    /// (TBLASTN's, BLASTX's), which write their one query as their first, else this query's.
    fn check_query(&self, q_idx: usize) {
        debug_assert_eq!(q_idx, if self.rebased { 0 } else { self.query_idx });
    }

    /// Calls `f` with the letters of subject `s_idx` (`subject_letters`, `subject_size`), read
    /// into the one-entry cache first.
    fn subject_read<R>(&self, s_idx: u32, f: impl FnOnce(LettersRead<'_>) -> R) -> R {
        let at = self.q_runs[s_idx as usize] as usize;
        let mut cache = self
            .cache
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        match self.sources[at] {
            SubjectSource::Database { ordinal, .. } => {
                let db = self.db.expect("a database subject");
                if db.seqtype() == SeqType::Protein {
                    if cache.protein.as_ref().is_none_or(|(id, _)| *id != ordinal) {
                        let block = db
                            .read_sequence(ordinal)
                            .expect("database protein validated in pre-pass");
                        let letters =
                            crate::sequence::stdaa_letters::protein_fasta_letters(block.protein(0));
                        cache.protein = Some((ordinal, letters));
                    }
                    let (_, letters) = cache.protein.as_ref().expect("cached above");
                    f(LettersRead::Letters(letters))
                } else {
                    if cache
                        .ambiguity
                        .as_ref()
                        .is_none_or(|(id, _)| *id != ordinal)
                    {
                        let ambiguity = db
                            .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
                            .expect("database nucleotide validated in pre-pass");
                        cache.ambiguity = Some((ordinal, ambiguity));
                    }
                    let (_, ambiguity) = cache.ambiguity.as_ref().expect("cached above");
                    f(LettersRead::Nucleotide(db, ordinal, ambiguity))
                }
            }
            SubjectSource::Bioseq(idx) => {
                let key = (1u8, idx);
                if cache.bioseq.as_ref().is_none_or(|(k, _)| *k != key) {
                    let letters = read_bioseq(self.subject_bioseqs[idx], "a -subject Bioseq")
                        .ok()
                        .expect("subject Bioseq validated in pre-pass");
                    cache.bioseq = Some((key, letters));
                }
                let (_, letters) = cache.bioseq.as_ref().expect("cached above");
                f(LettersRead::Letters(letters))
            }
            SubjectSource::Query(idx) => {
                let key = (0u8, idx);
                if cache.bioseq.as_ref().is_none_or(|(k, _)| *k != key) {
                    let bioseq = self.queries[idx].bioseq().expect("a query Bioseq");
                    let letters = read_bioseq(bioseq, "a query Bioseq")
                        .ok()
                        .expect("query Bioseq validated in pre-pass");
                    cache.bioseq = Some((key, letters));
                }
                let (_, letters) = cache.bioseq.as_ref().expect("cached above");
                f(LettersRead::Letters(letters))
            }
            // Left out of the sections (`report::pairwise::section_hsps`): no letters.
            SubjectSource::NoBioseq(_) => f(LettersRead::Letters(&[])),
        }
    }
}

impl ReportSequences for QueryArchiveSequences<'_, '_> {
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        self.check_query(q_idx);
        self.self_runs.get(s_idx as usize).copied().unwrap_or(false)
    }

    fn hsp_query(&self, q_idx: usize, hsp: crate::api::local_blast::HspIndex) -> SeqKey {
        self.check_query(q_idx);
        self.hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query)
    }

    fn other_query_row(&self, q_idx: usize, query: SeqKey) -> Option<bool> {
        self.check_query(q_idx);
        self.other_rows
            .iter()
            .find(|&&(key, _)| key == query)
            .map(|&(_, protein)| protein)
    }

    fn row_letters(&self, row: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        if let Some((letters, _)) = self.row(row) {
            push_letters(letters, 0, from, to, out);
        }
    }

    fn row_label(&self, row: u32, out: &mut Vec<u8>) {
        if let Some((_, label)) = self.row(row) {
            out.extend_from_slice(label);
        }
    }

    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>) {
        self.check_query(q_idx);
        push_letters(&self.query().0, 0, from, to, out);
    }

    fn group_unread(&self, q_idx: usize, group: usize) -> bool {
        self.check_query(q_idx);
        self.unread_groups.contains(&group)
    }

    fn subject_letters(&self, _q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        self.subject_read(s_idx, |read| match read {
            LettersRead::Letters(letters) => push_letters(letters, 0, from, to, out),
            LettersRead::Nucleotide(db, ordinal, ambiguity) => {
                let length = ambiguity.length();
                let lo = usize::try_from(from).unwrap_or(usize::MAX).min(length);
                let hi = usize::try_from(to)
                    .unwrap_or(usize::MAX)
                    .saturating_add(1)
                    .min(length);
                if lo < hi {
                    let letters = db
                        .loader_iupac_range_with(ordinal, lo, hi, ambiguity)
                        .expect("database nucleotide range validated in pre-pass");
                    out.extend_from_slice(&letters);
                }
            }
        });
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// The length of the Bioseq that NCBI's scope finds for the subject (`SourceShown::length`:
    /// a database sequence's, a `-subject` Bioseq's or a query Bioseq's, whose vector the
    /// subject's rows read): a row past its end reads what `GetSeqString` reads of it, nothing
    /// on the minus strand, as outfmt 0's rows do (`RowSequence::size`). It is the length of the
    /// letters that `subject_letters` reads (`subject_read`): a subject's row read at the width 3
    /// over Dense-seg ranges in units of 1 (a section that mixes widths: a BLASTN section with a
    /// protein query row) can read past the subject's end, where NCBI's minus-strand read wraps
    /// and gives none (`row_letters::seq_string_range`).
    fn subject_size(&self, _q_idx: usize, s_idx: u32) -> Option<u64> {
        let at = self.q_runs[s_idx as usize] as usize;
        Some(u64::try_from(self.shown[at].length).unwrap_or(u64::MAX))
    }

    fn subject_proteins(&self) -> Option<&[bool]> {
        Some(self.found)
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) {
        self.check_query(q_idx);
        out.extend_from_slice(&self.query().1);
    }

    fn subject_label(&self, _q_idx: usize, s_idx: u32, out: &mut Vec<u8>) {
        let at = self.q_runs[s_idx as usize] as usize;
        match self.sources[at] {
            SubjectSource::Database { .. } => crate::report::query_anchored::database_label(
                self.shown[at].parsed.as_deref(),
                self.shown[at].oid.expect("a database subject's OID"),
                out,
            ),
            SubjectSource::Bioseq(bioseq) => {
                let ids: Vec<ParsedSeqId> = self.subject_bioseqs[bioseq].ids().cloned().collect();
                fill_seqid(&ids, self.show_gis, out);
            }
            SubjectSource::Query(query) => {
                let ids: Vec<ParsedSeqId> = self.queries[query]
                    .bioseq()
                    .expect("a query Bioseq")
                    .ids()
                    .cloned()
                    .collect();
                fill_seqid(&ids, self.show_gis, out);
            }
            // Left out of the sections (`report::pairwise::section_hsps`): its Seq-align id.
            SubjectSource::NoBioseq(ref subject) => out.extend_from_slice(subject.skipped_id()),
        }
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        self.check_query(q_idx);
        if let Some(masks) = self.query_masks.get(self.query_idx) {
            out.extend(masks.iter().map(|&(from, to, frame)| {
                let frame = if self.query_framed { frame } else { 0 };
                (from.max(0) as u32, to.max(0) as u32, frame)
            }));
        }
    }

    fn subject_masks(&self, _q_idx: usize, _s_idx: u32, _out: &mut Vec<Mask>) {}

    fn query_genetic_code(&self) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        self.codes.display(0)
    }

    fn subject_genetic_code(&self) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        self.codes.display(1)
    }

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        self.check_query(q_idx);
        // A query-anchored section is made for a query with Seq-aligns only.
        crate::report::seqid::SeqId::Db(self.query_id.expect("a query with Seq-aligns"))
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        crate::report::seqid::SeqId::Db(self.run_ids[s_idx as usize])
    }

    fn row_seq_id(&self, row: u32) -> crate::report::seqid::SeqId<'_> {
        crate::report::seqid::SeqId::Db(self.row_ids[&(row as usize)])
    }
}

/// The HSPs of the query-anchored section `group` of a query of the object as its writer makes
/// them (`object_rows`: `translated`, `nucleotide`, `rows_nucleotide`): TBLASTX's of the block's
/// query of `query_length` letters, BLASTX's, TBLASTN's, else BLASTN's and BLASTP's
/// (`pairwise::archive_section_hsps`, with the query rows `query_of` and those of the other
/// molecule `other_rows`, or its query that NCBI's display cannot read in the report of
/// `unreadable`), the subjects that are the query's own record `is_query`, the
/// subjects' rows of their found molecules `found`, the HSPs whose translated query row has
/// neither strand listed in `strandless` (`PairwiseConfig::strandless_query_rows`), each subject
/// in its own row where the plan gives its hit (`hits`, `PlannedQuery::subject_hits`: the
/// writer's `PairwiseConfig::subject_hits`). One producer of the section's HSPs for the
/// checks before the object's first byte: NCBI's aborts (`refuse_anchored_aborts`) and the
/// groups whose display throws (`section_unread_groups`).
#[allow(clippy::too_many_arguments)]
fn archive_hsps(
    num_alignments: usize,
    group: &crate::report::x_pairwise_par::QueryGroup<'_>,
    (parsed, hits): (&[Option<Arc<ParsedSubject>>], &[u32]),
    (translated, nucleotide, rows_nucleotide): (Option<Translated>, bool, bool),
    (is_query, query_of): (impl Fn(u32) -> bool, impl Fn(usize) -> SeqKey),
    query_length: usize,
    strandless: &[u32],
    ((other_rows, unreadable), found): ((&[(SeqKey, bool)], Option<&str>), &[bool]),
) -> crate::report::query_anchored::Hsps {
    let mut hsps = match translated {
        Some(Translated::Tblastx) => tblastx_section_hsps(
            num_alignments,
            group,
            (parsed, hits, None),
            is_query,
            query_length,
            strandless,
        ),
        Some(Translated::Blastx) => blastx_section_hsps(
            num_alignments,
            group,
            (parsed, hits, None),
            is_query,
            strandless,
        ),
        Some(Translated::Tblastn) => {
            tblastn_section_hsps(num_alignments, group, (parsed, hits, None), is_query)
        }
        None => {
            return crate::report::pairwise::archive_section_hsps(
                num_alignments,
                group,
                (parsed, hits),
                (nucleotide, rows_nucleotide),
                (is_query, query_of),
                ((other_rows, unreadable), found),
            )
        }
    };
    hsps.set_subject_proteins(found);
    hsps
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2003-2040
/// The refusal of a query-anchored report (`view`) on which NCBI BLAST+ aborts or crashes, before
/// the object's first byte, as the search programs refuse theirs (`pairwise::section_aborts`,
/// `pairwise::blastp_section_frees`) with the writer's HSPs (`archive_hsps`):
/// a section with a self-hit, whose merge leaves out the subject's rows, and an ungapped protein
/// section whose HSP of length 0 the merge frees and reads. The self-hit's section is the one
/// that the object's writer builds (`object_rows`: `rows`, `rows_nucleotide`; `db_subjects` for
/// subjects of a database), of the block's query, whose record has `query_length` letters (the
/// writer's `TblastxPairwiseQuery::query_length`, `validate_object_hits`). `parsed` holds
/// the runs' subjects with parsed Seq-ids, whose hits join as the report's; the HSPs are the
/// writer's (with the `seq_` scores that `-sorthits 3` compares, `build_query_hits`; those whose
/// translated query row has neither strand listed in `strandless`, as
/// `PairwiseConfig::strandless_query_rows`), its query rows of the other molecule `other_rows`
/// marked (review R-L2Q-3a M-1: a protein query row's self-hit section at width 1 hid NCBI's
/// abort), or its query that NCBI's display cannot read in the report of `unreadable`
/// (`Hsps::set_query_unreadable`), so a merge that fails on such a row gets the writer's refusal
/// (`query_anchored::merge_stop`).
/// `found` tells whether the Bioseq that NCBI's scope finds for each subject is a protein
/// (`section_found_proteins`), which the section's merge reads as the report does
/// (`Hsps::set_subject_proteins`). `check_frees`: the merge's free of an HSP of length 0 is
/// checked (`validate_object_hits`: a section with such an HSP of a BLASTX archive, or of an
/// ungapped protein search's).
#[allow(clippy::too_many_arguments)]
fn refuse_anchored_aborts(
    view: PairwiseView,
    sort: crate::report::hit_sort::ReportSort,
    num_alignments: usize,
    q: usize,
    (self_runs, hsp_queries): (&[bool], &[SeqKey]),
    hits: ReportRows<'_>,
    strandless: &[u32],
    subject_titles: &[Arc<[u8]>],
    (parsed, subject_hits): (&[Option<Arc<ParsedSubject>>], &[u32]),
    (rows, db_subjects): (Option<Translated>, bool),
    (nucleotide, rows_nucleotide): (bool, bool),
    query_length: usize,
    other_rows: (&[(SeqKey, bool)], Option<&str>),
    check_frees: bool,
    has_self_hit: bool,
    found: &[bool],
) -> Result<()> {
    let io_error = |error: io::Error| anyhow::Error::from(error);
    let is_query = |s_idx: u32| self_runs.get(s_idx as usize).copied().unwrap_or(false);
    // The query row of each HSP, which BLASTN's and BLASTP's sections read. The translated
    // sections (`Translated::Tblastx`, `Blastx`, `Tblastn`) take none: their writers read every
    // HSP on the block query's row, and `validate_object_hits` refuses a translated section with
    // another query row before this check, so every key here is `Query`.
    let query_of = |hsp: usize| hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query);
    // The section's HSPs as the object's writer makes them (`archive_hsps`).
    let hsps_of = |group: &crate::report::x_pairwise_par::QueryGroup<'_>| {
        archive_hsps(
            num_alignments,
            group,
            (parsed, subject_hits),
            (rows, nucleotide, rows_nucleotide),
            (is_query, query_of),
            query_length,
            strandless,
            (other_rows, found),
        )
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    // NCBI merges TBLASTX's HSPs, and BLASTX's of a minus query frame that have letters, without
    // `fPreserveRows`, every other HSP with it (`AddFlags::of`, which the section's
    // `Hsps::add_flags` reads): the section of the object's own writer tells whether NCBI aborts.
    let aborts = match rows {
        _ if !has_self_hit => false,
        // A database sequence whose Seq-id names the query's own record (`-parse_seqids`,
        // `-parse_deflines`): the merge throws (`write_section` writes NCBI's exception) or
        // aborts as the report's section tells.
        Some(Translated::Blastx) if db_subjects => {
            section_merge_stop(
                view,
                sort,
                num_alignments,
                q,
                hits,
                subject_titles,
                (parsed, subject_hits),
                is_query,
                hsps_of,
            )
            .map_err(io_error)?
                == Some(MergeStop::Aborts)
        }
        // One Seq-id on a nucleotide and a protein record among the `-subject` sequences, which
        // no search of NCBI BLAST+ writes (its search ends with an exception).
        Some(Translated::Blastx | Translated::Tblastn) if !db_subjects => {
            return Err(refused(
                "a blastx or tblastn query Bioseq among its own subjects in the \
                 query-anchored output formats, whose one Seq-id names both a nucleotide and \
                 a protein sequence",
            ))
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:184-197
        // TBLASTX's, BLASTN's and BLASTP's sections, and TBLASTN's of a database sequence whose
        // Seq-id names the query's own record (whose rows NCBI's merge keeps on the query's
        // `m_AnotherRow`, `fPreserveRows`, `tblastn_section_hsps`): each aborts as the report's
        // section tells.
        _ => section_aborts(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            (parsed, subject_hits),
            is_query,
            hsps_of,
        )
        .map_err(io_error)?,
    };
    if aborts {
        return Err(refused(
            "a query Bioseq among its own subjects in the query-anchored output formats, whose \
             merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
        ));
    }
    if !check_frees {
        return Ok(());
    }
    // The merge's free of an HSP of length 0, by the model of the check of the object's own
    // writer: BLASTX's (`pairwise::blastx_archive_section_frees`, the free of its writer's
    // `blastx_anchored_stop`, the search's), whose refusal is the search's
    // (`pairwise::empty_rows_stop`, `unported_anchored_free`) and comes here before the object's
    // first byte; where the report stops before the merge is the plan's (`print_object`). Every
    // other program's: BLASTP's (`blastp_section_frees`; TBLASTN's and TBLASTX's searches delete
    // their HSPs of length 0, so only a made-up archive of theirs gets there).
    if rows == Some(Translated::Blastx) {
        return match blastx_archive_section_frees(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            (parsed, subject_hits),
            strandless,
        )
        .map_err(io_error)?
        {
            Some(stop) => Err(empty_rows_stop(
                io::Error::other(stop),
                crate::blastinput::app::Program::Blastx.name(),
            )),
            None => Ok(()),
        };
    }
    if blastp_section_frees(
        view,
        sort,
        num_alignments,
        q,
        hits,
        subject_titles,
        // The writer's records (`HitLoads::default`, no found records): an archive subject
        // that is a request's query Bioseq is that Bioseq's record in `parsed` already.
        (
            parsed,
            subject_hits,
            crate::report::pairwise::FoundRecords::default(),
        ),
    )
    .map_err(io_error)?
    {
        return Err(refused(
            "an ungapped HSP of length 0 in the query-anchored output formats, whose merge \
             NCBI BLAST+ frees and reads",
        ));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4294-4337
/// The masks of each query that its rows show (`TMaskedQueryRegions` of its result,
/// `Results::masks`): those whose id matches the query's Seq-align id (`PlannedQuery::query_id`),
/// as 0-based inclusive ranges with their frames (`MaskRange::frame`, which the rows of a translated
/// query match, `blastx_row_masks`, `tblastx_row_masks`). `x_FillLocList` places each mask through the first row of an
/// alignment whose Seq-id matches the mask's (`seqid::relation::matches`), which the reports ask
/// of the query's Seq-align id (`PlannedQuery::row_pairs`, `query_anchored::Sequences::rows_match`):
/// the masks of a subject whose Seq-id matches the query's go through its rows too (line RG-KB
/// item 12d). The query row shows only the masks whose Seq-id matches its own (`x_OutputSeq`): a
/// mask whose id does not match the query's is shown nowhere, whatever subject row it matches
/// (line RG-KB item 12f, `MaskIdCheck::visit`). Refused: a mask whose id matches the query rows of
/// the query's alignments unevenly, or matches the query's id but not the same subject rows.
fn query_masks(
    queries: &[QueryEntry<'_>],
    masks: &[Vec<MaskRange<'_>>],
    planned: &[PlannedQuery<'_>],
) -> Result<Vec<Vec<(i32, i32, i8)>>> {
    use crate::seqid::relation::matches;
    let mut out = vec![Vec::new(); queries.len()];
    for (q, pq) in planned.iter().enumerate() {
        let Some(list) = masks.get(q).filter(|list| !list.is_empty()) else {
            continue;
        };
        let Some(query_id) = pq.query_id else {
            continue;
        };
        if pq.mask_mismatch {
            return Err(refused(
                "a query mask whose Seq-id matches the query rows of a query's alignments \
                 unevenly, or matches the query's Seq-align id but not the same subject rows \
                 as that id",
            ));
        }
        for mask in list {
            if !matches(mask.id, query_id) {
                continue;
            }
            let (Ok(from), Ok(to)) = (i32::try_from(mask.from), i32::try_from(mask.to)) else {
                return Err(refused("a query mask past the int range"));
            };
            // A frame is one of -3..=3 (`MaskRange::frame`).
            out[q].push((from, to, mask.frame as i8));
        }
    }
    Ok(out)
}

/// The rows of the hits `hits` of query `q` (planned as `pq`) before they are written. In the
/// pairwise report (`pairwise`), the query rows with the masks of the query in lower case: `masks`
/// are the query's masks with their frames, `plain_masks` those of every query without;
/// `html_masks` is cleared first and, under `-html`, gets each row's masks in the order of `hits`.
/// BLASTX's and TBLASTX's rows go through their own writers (`blastx_row_masks`,
/// `tblastx_row_masks`), the others' through `blast_engine::set_row_masks`, which has no masks of
/// the subjects here. Then the query index of each hit is 0 for the writers without a query range
/// (TBLASTN's, BLASTX's), which write the query as their first.
fn query_rows(
    (pq, q): (&PlannedQuery<'_>, usize),
    hits: &mut [PairwiseHit],
    masks: &[(i32, i32, i8)],
    plain_masks: &[Vec<(i32, i32)>],
    (rows, pairwise): (Option<Translated>, bool),
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) {
    if pairwise {
        if let Some(table) = html_masks.as_deref_mut() {
            table.clear();
        }
        let pairs = pq.row_pairs(q, hits, !masks.is_empty());
        match rows {
            Some(Translated::Blastx) => blastx_row_masks(hits, masks, &pairs, html_masks),
            Some(Translated::Tblastx) => tblastx_row_masks(hits, masks, &pairs, html_masks),
            Some(Translated::Tblastn) | None => {
                let empty_subject_masks = [HashMap::new(), HashMap::new()];
                crate::algorithm::blastp::blast_engine::set_row_masks(
                    hits,
                    Some(plain_masks),
                    [&empty_subject_masks[0], &empty_subject_masks[1]],
                    &pairs,
                    html_masks,
                )
            }
        }
    }
    if matches!(rows, Some(Translated::Tblastn | Translated::Blastx)) {
        for hit in hits {
            hit.hit.q_idx = 0;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2518-2521
/// The query rows of BLASTX's and RPSTBLASTN's hits `hits` (of one query) with the masks `masks`
/// of their frames in lower case, by the search's step of each row
/// (`blastx::report::lower_row_masks` on `masks_by_frame`, through the subject's row where `pairs`
/// says the rows' Seq-ids match), where under `-html` each row's masks go to `html_masks` in the
/// order of `hits`.
fn blastx_row_masks(
    hits: &mut [PairwiseHit],
    masks: &[(i32, i32, i8)],
    pairs: &crate::seqid::relation::RowPairs,
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) {
    use crate::algorithm::blastx::report::{lower_row_masks, masks_by_frame};
    let records: Vec<crate::report::query_anchored::Mask> = masks
        .iter()
        .map(|&(from, to, frame)| {
            (
                u32::try_from(from).unwrap_or(0),
                u32::try_from(to).unwrap_or(0),
                frame,
            )
        })
        .collect();
    let by_frame = masks_by_frame(&records);
    let mut row_masks = crate::report::query_anchored::HspMasks::default();
    for hit in hits {
        let pair = pairs.matches(hit.hit.q_idx, hit.hit.s_idx);
        lower_row_masks(
            hit,
            &by_frame,
            pair,
            &mut row_masks,
            html_masks.as_deref_mut(),
        );
    }
}

/// The query rows of TBLASTX's hits `hits` (of one query) with the masks `masks` of their frames
/// in lower case, by the search's step of each row (`tblastx::report::lower_row_masks` on
/// `FrameMasks::by_frame`, through the subject's row where `pairs` says the rows' Seq-ids match),
/// whose masks after each row go to `html_masks` under `-html` in the order of `hits`.
fn tblastx_row_masks(
    hits: &mut [PairwiseHit],
    masks: &[(i32, i32, i8)],
    pairs: &crate::seqid::relation::RowPairs,
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) {
    use crate::algorithm::tblastx::report::{lower_row_masks, FrameMasks, SubjectRow};
    let by_frame = FrameMasks::by_frame(masks);
    let mut row_masks = crate::report::query_anchored::HspMasks::default();
    for hit in hits {
        if html_masks.is_some() {
            row_masks.clear();
        }
        let subject = match (hit.subject_seq.as_deref(), hit.subject_frame) {
            (Some(sseq), Some(subject_frame)) if pairs.matches(hit.hit.q_idx, hit.hit.s_idx) => {
                let ends = (hit.hit.s_start, hit.hit.s_end);
                Some(SubjectRow::new(sseq.as_bytes(), ends, subject_frame > 0))
            }
            _ => None,
        };
        if let (Some(row), Some(frame)) = (hit.query_seq.as_mut(), hit.query_frame) {
            let mut letters = std::mem::take(row).into_bytes();
            let ends = (hit.hit.q_start, hit.hit.q_end);
            lower_row_masks(
                &mut letters,
                frame,
                ends,
                &by_frame,
                subject,
                &mut row_masks,
            );
            *row = String::from_utf8(letters).expect("ASCII alignment row");
        }
        if let Some(table) = html_masks.as_deref_mut() {
            table.push(row_masks.copy_rows());
        }
    }
}

/// The values of the subject `source` (at `at` of the object's sources) as the writers show it:
/// a database sequence's header as the search programs read a reported sequence's
/// (`ReportedHeader`, with their refusals of what outfmt 0 shows), a Bioseq's record
/// (`BioseqRecords`).
fn source_shown(
    source: &mut SubjectSource,
    at: usize,
    looked_at: Option<u32>,
    records: &mut BioseqRecords,
    scope: &ScopeBioseqs<'_, '_>,
    db: Option<&crate::seqdb::SeqDb>,
    protein: bool,
    taxdb_found: bool,
    show_gis: bool,
) -> Result<SourceShown> {
    let set_shown_gis = |subject: &mut Arc<ParsedSubject>| {
        if subject.shows_gis() != show_gis {
            Arc::make_mut(subject).set_show_gis(show_gis);
        }
    };
    match source {
        SubjectSource::Database {
            ordinal, header, ..
        } => {
            let db = db.expect("a database subject");
            let ordinal = *ordinal;
            let oid = db.oid(ordinal);
            let length = if db.seqtype() == SeqType::Protein {
                db.protein_length(ordinal)
                    .map(|length| length as usize)
                    .map_err(|error| {
                        crate::algorithm::common::database::database_error(error, PROGRAM)
                    })?
            } else {
                db.nucleotide_length(ordinal).map_err(|error| {
                    crate::algorithm::common::database::database_error(error, PROGRAM)
                })?
            };
            match header {
                ReportedHeader::Stored(stored) => {
                    check_reported_title(
                        db,
                        ordinal,
                        stored.replaced_bytes,
                        TitleReads::Reports,
                        PROGRAM,
                    )?;
                    stored.check_shown_source(|| oid, PROGRAM)?;
                    if protein {
                        check_shown_protein_title(&stored.title, || oid, PROGRAM)?;
                    }
                    Ok(SourceShown {
                        title: Arc::from(stored.title.as_slice()),
                        parsed: None,
                        source: stored.source.clone(),
                        length,
                        oid: Some(oid),
                    })
                }
                ReportedHeader::Parsed(subject) => {
                    check_reported_title(
                        db,
                        ordinal,
                        subject.replaced_title_bytes(),
                        TitleReads::Reports,
                        PROGRAM,
                    )?;
                    described_by_query(subject, scope, looked_at)?;
                    check_pairwise_parsed(
                        subject,
                        HitLoad::Loaded,
                        protein,
                        taxdb_found,
                        || oid,
                        PROGRAM,
                    )?;
                    set_shown_gis(subject);
                    Ok(SourceShown {
                        title: Arc::from(subject.first_title()),
                        parsed: Some(Arc::clone(subject)),
                        source: SourceTaxname::default(),
                        length,
                        oid: Some(oid),
                    })
                }
            }
        }
        // No Bioseq: the writers write what they write of an empty Bioseq handle
        // (`ParsedSubject::scope_finds_none`), of the Seq-align id alone; its description line
        // under `-show_gis` is refused (`refuse_no_bioseq_lines`).
        SubjectSource::NoBioseq(subject) => {
            set_shown_gis(subject);
            Ok(SourceShown {
                title: Arc::from(&b""[..]),
                parsed: Some(Arc::clone(subject)),
                source: SourceTaxname::default(),
                length: 0,
                oid: None,
            })
        }
        SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {
            let title = records.records[at].title.as_slice();
            // A title that LOSAT does not make (none) is refused for a subject that the report
            // shows (`refuse_shown_titles`), not for every subject that the object aligns.
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:891-905
            // A Bioseq of one local id (whose tabular rows show it as a record,
            // `BioseqRecords::ids`) shows the id before its title in the description line and
            // the heading unless it is `lcl|Subject_N`, as a `-subject` record of
            // `-parse_deflines` in the search programs (`ParsedSubject::of_record`).
            let mut subject = match records.parsed[at].take() {
                Some(mut subject) => {
                    set_shown_gis(&mut subject);
                    subject
                }
                None => {
                    let bioseq = match *source {
                        SubjectSource::Bioseq(index) => scope.subjects[index],
                        SubjectSource::Query(index) => {
                            scope.queries[index].bioseq().expect("a query Bioseq")
                        }
                        SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => {
                            unreachable!("a Bioseq subject")
                        }
                    };
                    let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
                        bioseq.ids().cloned().collect(),
                        crate::report::archive::bioseq::SeqLocStrand::Unknown,
                    );
                    let subject = ParsedSubject::of_record(&ids, title).showing_gis(show_gis);
                    // The subject takes the titles from the records (`titles_of`).
                    Arc::new(match records.titles[at].take() {
                        Some(titles) => subject.with_bioseq_titles(titles),
                        None => subject,
                    })
                }
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2310
            // `x_PrintDefLine` writes a Bioseq that holds binary definition lines (which
            // `CSeqDB::ExtractBlastDefline` returns for any handle) by its branch of the
            // Blast-def-lines (`ParsedSubject::heading_of_bioseq`): `>Subject_1 s1 subject one`
            // for a `-subject` Bioseq of `lcl|Subject_1`, where one without them has
            // `> s1 subject one`.
            if source.builds_deflines(SubjectRead::Extracts(scope)) {
                Arc::make_mut(&mut subject).set_binary_lines(true);
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498,1084
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
            // Only the titles that LOSAT made are judged: a subject that the report does not show
            // has none (`BioseqRecords::of`'s `read`), as NCBI makes no title of it, and its
            // title descriptor (the stand-in of `ParsedSubject::bioseq_title`) is not its title.
            match (subject.shown_as_record(), subject.bioseq_titles()) {
                (false, Some(_)) => crate::report::db_subject::check_pairwise_records(
                    std::slice::from_ref(&Some(Arc::clone(&subject))),
                    protein,
                    PROGRAM,
                )?,
                (true, Some(titles)) => check_bioseq_record_title(titles, protein)?,
                (_, None) => {}
            }
            Ok(SourceShown {
                title: Arc::from(title),
                parsed: Some(subject),
                source: SourceTaxname::default(),
                length: records.lengths[at],
                oid: None,
            })
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:404-405, 433, 497-498
/// The database sequence `subject` as the description table shows it: where the second lookup of
/// its display id finds a query of the request (`ScopeBioseqs::display_holding`: the scope holds
/// the queries before the database), the line has the sequence's display id and that query's
/// title (`GenerateDefline` of the whole query Bioseq, `tabular::bioseq_titles`, as a record
/// subject's), made by the rules of the query's molecule (`QueryEntry::nucleotide`; every program
/// that this format writes searches a database of its query's molecule, a tblastn or blastx query
/// is not of the database's; `ParsedSubject::set_described_as`), and the heading, `Length=` and rows
/// stay the sequence's.
fn described_by_query(
    subject: &mut Arc<ParsedSubject>,
    scope: &ScopeBioseqs<'_, '_>,
    looked_at: Option<u32>,
) -> Result<()> {
    match scope.display_holding(subject, looked_at) {
        None => Ok(()),
        Some(Finds::One(query)) => {
            let query = &scope.queries[query];
            let bioseq = query.bioseq().expect("a query Bioseq");
            let ids: Vec<_> = bioseq.ids().cloned().collect();
            let titles = super::tabular::bioseq_titles(bioseq, &ids)
                .map_err(|what| refused(&format!("a query Bioseq {what}")))?;
            let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
                ids,
                crate::report::archive::bioseq::SeqLocStrand::Unknown,
            );
            let record = ParsedSubject::of_record(&ids, bioseq.title().unwrap_or_default())
                .with_bioseq_titles(titles);
            Arc::make_mut(subject).set_described_as(Arc::new(record), !query.nucleotide);
            Ok(())
        }
        Some(Finds::Several) => Err(refused(
            "a display id that names several query Bioseqs of the request",
        )),
    }
}

/// What the HSP of a Seq-align reads besides it.
struct HitContext<'c> {
    /// A blastn report (the nucleotide display: no Positives, the Strand line).
    nucleotide: bool,
    /// The rows are those of an untranslated nucleotide query (`object_rows`).
    rows_nucleotide: bool,
    /// The display's matrix (`CDisplaySeqalign`'s, BLOSUM62 for an unknown or NULL name).
    matrix: ScoringMatrix,
    /// The query Bioseq's length.
    query_length: usize,
    /// The subject's length.
    subject_length: usize,
    /// The subject's title (`PairwiseHit::subject_title`).
    title: &'c [u8],
    /// The translated program of the HSP (`None`: blastn's or blastp's rows).
    translated: Option<Translated>,
    /// The query's first Seq-align is `type global` (`PairwiseConfig::global`): the HSP header's
    /// `Gaps` are those of a global alignment (`pairwise_hit`).
    global: bool,
    /// A Seq-align whose scores can give the description table its row (`build_query_hits`):
    /// read with the table's (`hsp_scores`).
    table: Option<TableSink<'c>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
/// Where the scores of the Seq-align of the HSP `index` of the query's hits put the description
/// table's values ([`TableValues`]) where they give a row whose first HSP it is (`hsp_num` not 0):
/// `given`, the query's `PairwiseConfig::table_values`.
#[derive(Clone, Copy)]
struct TableSink<'c> {
    index: u32,
    given: &'c RefCell<Vec<(u32, TableValues)>>,
    /// Under a sort (`PlannedQuery::sorted_table`), where the index of a Seq-align whose `seq_`
    /// scores do not read goes, its other scores read without them (`hsp_scores`): whether NCBI
    /// reads them is the sort's (`sorted_unread_refusal`). `None`: their error ends the read.
    unread: Option<&'c RefCell<Vec<u32>>>,
}

impl TableSink<'_> {
    fn take(self, values: &TableValues) {
        if values.hsp_num != 0 {
            self.given.borrow_mut().push((self.index, *values));
        }
    }
}

/// Reusable scratch buffers for `hsp_core` (`Denseg`, `MapBuffers`, `GapEditOp`s) and
/// `HspCore::check_edit_script` (`Segments`) so validation and per-query streaming avoid per-HSP
/// scratch allocations.
struct HspScratch {
    denseg: Denseg,
    map: MapBuffers,
    ops: Vec<GapEditOp>,
    /// The HSP's Dense-seg segments without letters in either row and with columns, which `ops`
    /// leaves out: each its index among the segments of `ops` and these (the Dense-seg's segments
    /// but those of length 0) and its length (`hsp_core`; empty for every Seq-align of the
    /// searches whose archives blast_formatter formats).
    unlettered: Vec<(u32, u32)>,
    segments: Segments,
}

impl HspScratch {
    fn new() -> Self {
        Self {
            denseg: Denseg::new_pair([SeqKey::Query, SeqKey::Subject(0)]),
            map: MapBuffers::default(),
            ops: Vec::new(),
            unlettered: Vec::new(),
            segments: Segments::default(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4306
    /// The columns of the `AlnMap` of `ds` and the 1-based ranges of its rows (query, subject):
    /// what NCBI's sorts and `-sorthits` columns read of a Seq-align (`GetAlignmentLength`,
    /// `GetSeqRange`), without its sequences. A row's range is `seqalign::row_seq_range` of its
    /// `AlnMap` ends, as `HspScores::of` reads the ends of its `Hit`: the Std-seg's least and
    /// greatest nucleotide for a translated row (width 3) of a strand other than minus that runs
    /// from its high end, which `hsp_core` shows from its first segment's start.
    fn columns(
        &mut self,
        ds: &PairDenseg,
    ) -> std::result::Result<(usize, (usize, usize), (usize, usize)), &'static str> {
        self.denseg.set_pair(
            ds.stored_starts(),
            ds.lens().iter().copied(),
            ds.strands,
            ds.widths,
            ds.first_minus,
        );
        let aln = AlnMap::new_in(&self.denseg, &mut self.map)?;
        let range = |row: usize| {
            let residues = ds.lens().iter().enumerate().map(move |(seg, &n)| {
                if ds.has_letters(2 * seg + row) {
                    n as usize
                } else {
                    0
                }
            });
            crate::report::serial::seqalign::row_seq_range(
                one_based_ends(&aln, row),
                ds.widths[row] == 3 && ds.strands[row] != Strand::Minus,
                residues,
            )
        };
        Ok((alignment_length(&aln), range(0), range(1)))
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-681
/// The 1-based first and last positions of `row` (`GetSeqStart` and `GetSeqStop` plus 1) in
/// NCBI's unsigned `TSeqPos` arithmetic: a row of length 0 at position 0 ends at
/// `seq_stop` = start + 0 - 1, which wraps (`AlnMap::seq_stop`), and its end plus 1 wraps back
/// to 0 as NCBI's does, never an overflow.
fn one_based_ends(aln: &AlnMap<'_>, row: usize) -> (usize, usize) {
    (
        (aln.seq_start(row) as usize).wrapping_add(1),
        (aln.seq_stop(row) as usize).wrapping_add(1),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4306
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1487-1488
// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:495-498
/// Every column of the alignment of `aln`, end gaps of either row included: one past its last
/// column (`GetAlignmentLength`). The sorts and the `-sorthits` columns read it
/// (`HspScratch::columns`), and so do the HSP header's denominators (`hsp_core`'s `Hit::length`).
/// In NCBI's unsigned `TSeqPos` arithmetic (`GetAlnStop` plus 1): one segment of length 0 ends at
/// `aln_stop` = 0 + 0 - 1, which wraps, and its length wraps back to 0 as NCBI's does, never
/// 2^32 or an overflow.
fn alignment_length(aln: &AlnMap<'_>) -> usize {
    aln.aln_stop().wrapping_add(1) as usize
}

/// The validated core of one HSP (`align` / `ds`) shared by pre-pass validation and
/// `pairwise_hit`: scores, strands, Dense-seg `AlnMap`, alignment coordinates and the edit script
/// (`ops`, in the scratch's buffer for reuse), which pre-pass validation alone checks against the
/// Seq-align's segments (`check_edit_script`).
struct HspCore<'s> {
    scores: AlnScores,
    raw_score: i32,
    sum_n: Option<SumN>,
    /// `PairwiseEdge::NullbSkipTranslate` where the Seq-align's scores do not read where only the
    /// alignment display reads them (`hsp_scores`' `UNREAD`): the scores above are `UNREAD_SCORES`
    /// and the display skips the HSP; else `Normal`.
    edge: PairwiseEdge,
    aln: AlnMap<'s>,
    length: usize,
    gaps: usize,
    gap_opens: usize,
    q_start: usize,
    q_end: usize,
    s_start: usize,
    s_end: usize,
    query_frame: i32,
    /// The frames of the translated rows in their records (`record_frame`), `None` on another; a
    /// row that runs past its record's end has the frame of its strand in a record that ends with
    /// it (`hsp_core`).
    frames: [Option<i8>; 2],
    /// The edit script of the Seq-align's segments with letters in a row (`HspScratch::ops`).
    ops: &'s mut Vec<GapEditOp>,
    /// Its segments without letters in either row and with columns (`HspScratch::unlettered`).
    unlettered: &'s [(u32, u32)],
    /// The segments that the writers make of the HSP (`HspScratch::segments`,
    /// `check_edit_script`).
    segments: &'s mut Segments,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1281-1283
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
/// Decodes the two rows of `aln` in order as `CAlnVec::GetWholeAlnSeqString` (a translated row in
/// the archive's genetic codes, `RowLetters::codes`), each with the columns of its segments that
/// the gap character fills past the letters that its Bioseq holds (`AlnMap::whole_aln_row`):
/// the row (`Err`) of width 3 that throws `TranslateNAToAA` (a slice clipped at the end of its
/// Bioseq that is not whole codons, as a protein Bioseq that NCBI's scope finds for a nucleotide
/// row gives), whose HSP outfmt 0 skips (`PairwiseEdge::NullbSkipTranslate`); a row whose letters
/// do not read otherwise is refused.
fn read_aln_rows(
    aln: &AlnMap<'_>,
    letters: &RowLetters<'_>,
) -> std::result::Result<std::result::Result<AlnRows, usize>, ReadStop> {
    let mut rows = AlnRows::default();
    for (row, (out, fills)) in rows.letters.iter_mut().zip(&mut rows.fills).enumerate() {
        match aln.whole_aln_row(row, letters, out, fills) {
            Ok(()) => {}
            Err(error) if TranslateNaToAa::is(&error) => return Ok(Err(row)),
            Err(_) => {
                return Err(ReadStop::Unsupported(
                    "an alignment row whose letters do not read",
                ))
            }
        }
    }
    Ok(Ok(rows))
}

/// The two rows of an HSP's map (`read_aln_rows`): each row's letters and the columns of its
/// segments that the gap character fills past the letters that its Bioseq holds.
#[derive(Default)]
struct AlnRows {
    letters: [Vec<u8>; 2],
    fills: [ColumnRuns; 2],
}

/// The scores of an HSP whose Seq-align's scores do not read (`HspCore::edge`):
/// `GetAlnScores`' starting values. Nothing reads them: NCBI's display skips the HSP.
const UNREAD_SCORES: AlnScores = AlnScores {
    score: -1,
    bit_score: -1.0,
    evalue: -1.0,
    num_ident: -1,
    sum_n: -1,
    comp_adjustment_method: 0,
    use_this_gi: false,
};

/// The plan `pq` of a query whose Seq-aligns `validate_object_hits` reads, under a sort where
/// `sorts`: whether only the alignment display reads a Seq-align's scores (`display_only`).
struct PlannedReads<'p, 'a> {
    pq: &'p PlannedQuery<'a>,
    sorts: bool,
}

/// Who reads the scores of an HSP's Seq-align other than the alignment display (`display_only`):
/// `None`, no part of the report (the HSPs that the alignment display writes: `pairwise_hit`,
/// `no_bioseq_hit`, `empty_rows_hit`, whose scores that another part reads `validate_object_hits`
/// refused); else the plan of its query and its index there (`validate_object_hits`), asked only
/// where the read stops.
type ScoreReaders<'r, 'p, 'a> = Option<(&'r PlannedReads<'p, 'a>, usize)>;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
/// Whether only the alignment display reads the scores of the Seq-align `align` (`readers`):
/// under a sort, the reads of the sort and of its table are `sorted_conversions`'; without one,
/// the table reads them in a run among its rows whose first Seq-align gives no `hspNum`
/// (`table_reads`; their stop ends the report there, `table_end`). Under a sort, a query whose
/// scores the plan has not read (`sort_unchecked`) fails on a stop of them: `check_deferred`
/// reads them then, as the plan does. The first Seq-align of the run (`align_s_idx` does not
/// decrease) is found where asked.
#[cold]
#[inline(never)]
fn display_only(align: &ReadAlign<'_>, readers: ScoreReaders<'_, '_, '_>) -> bool {
    let Some((plan, at)) = readers else {
        return true;
    };
    let pq = plan.pq;
    if plan.sorts {
        return !(pq.sort_unchecked && matches!(align.scores(), Err(ReadStop::Stop(_))));
    }
    let s_idx = pq.align_s_idx[at];
    let run_first = pq.align_s_idx.partition_point(|&s| s < s_idx);
    s_idx as usize >= pq.table_rows
        || matches!(pq.aligns[run_first].table_hsp_num(), Ok(n) if n != 0)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
/// Whether the stop `stop` of `GetAlnScores` of the Seq-align `align` is the alignment display's
/// alone (`display_only`): its per-HSP `try` catches it, writes `...alignment skipped` and shows
/// the next HSP (`PairwiseEdge::NullbSkipTranslate`).
fn display_skips(
    stop: &ReadStop,
    align: &ReadAlign<'_>,
    readers: ScoreReaders<'_, '_, '_>,
) -> bool {
    matches!(
        stop,
        ReadStop::Stop(Stop::InvalidSelection { .. } | Stop::Unassigned { .. })
    ) && display_only(align, readers)
}

/// A Seq-align's scores as `hsp_scores` reads them: the scores, the raw score, `sum_n`, and the
/// HSP's edge (`PairwiseEdge::Normal`; `UNREAD` where they do not read).
type HspRead = (AlnScores, i32, Option<SumN>, PairwiseEdge);

/// The read of scores that do not read where only the alignment display reads them: NCBI's
/// display skips the HSP (`UNREAD_SCORES`, `PairwiseEdge::NullbSkipTranslate`).
const UNREAD: HspRead = (UNREAD_SCORES, -1, None, PairwiseEdge::NullbSkipTranslate);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
/// The scores of a Seq-align that its HSP shows (`hsp_core`, `empty_rows_hit`): its raw score
/// and its `sum_n` (`None` where it has none) as `int`s; one with a `use_this_gi` score, whose GIs
/// NCBI BLAST+ chooses the definition lines by, is refused. With `table`, read with the
/// description table's scores (`ReadAlign::table_checked_scores`), whose values it takes (under a
/// sort, where only the `seq_` scores do not read, without them: `TableSink::unread`). `UNREAD`:
/// the scores do not read where only the alignment display reads them (`readers`,
/// `display_skips`); the table's values are still taken. A stop of the read goes to
/// `stopped_scores`, out of the HSP's path.
#[inline(always)]
fn hsp_scores(
    align: &ReadAlign<'_>,
    table: Option<TableSink<'_>>,
    readers: ScoreReaders<'_, '_, '_>,
) -> std::result::Result<HspRead, ReadStop> {
    let scores = match table {
        Some(sink) => {
            let mut values = TableValues::default();
            match align.table_checked_scores(&mut values) {
                Ok(scores) => {
                    sink.take(&values);
                    scores
                }
                Err(stop) => return stopped_scores(align, table, stop, readers),
            }
        }
        None => match align.scores() {
            Ok(scores) => scores,
            Err(stop) => return stopped_scores(align, None, stop, readers),
        },
    };
    shown_scores(scores)
}

/// `hsp_scores` after the scores' read (with `table`, the table's) stopped `stop`.
#[cold]
#[inline(never)]
fn stopped_scores(
    align: &ReadAlign<'_>,
    table: Option<TableSink<'_>>,
    stop: ReadStop,
    readers: ScoreReaders<'_, '_, '_>,
) -> std::result::Result<HspRead, ReadStop> {
    let read = match table {
        Some(sink) => match align.table_values() {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
            // Only the scores do not read: the table's values are its `seq_` scores.
            Ok(values) if display_skips(&stop, align, readers) => {
                sink.take(&values);
                return Ok(UNREAD);
            }
            Ok(_) => return Err(stop),
            Err(_) => match sink.unread {
                Some(unread) => {
                    unread.borrow_mut().push(sink.index);
                    align.scores()
                }
                None => return Err(stop),
            },
        },
        None => Err(stop),
    };
    match read {
        Ok(scores) => shown_scores(scores),
        Err(stop) if display_skips(&stop, align, readers) => Ok(UNREAD),
        Err(stop) => Err(stop),
    }
}

/// `hsp_scores`' read `scores`: refused with a `use_this_gi` score, else with the raw score and
/// the `sum_n` as `int`s.
#[inline(always)]
fn shown_scores(scores: AlnScores) -> std::result::Result<HspRead, ReadStop> {
    if scores.use_this_gi {
        return Err(ReadStop::Unsupported(
            "a Seq-align with a use_this_gi score, whose GIs NCBI BLAST+ chooses the definition \
             lines by",
        ));
    }
    let raw_score = scores.int_score()?;
    let sum_n = match scores.sum_n {
        n if n > 0 => {
            Some(SumN::Score(i32::try_from(n).map_err(|_| {
                ReadStop::Unsupported("a sum_n past the int range")
            })?))
        }
        _ => None,
    };
    Ok((scores, raw_score, sum_n, PairwiseEdge::Normal))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1830-1862
/// Validates one Seq-align's scores, strands, Dense-seg `AlnMap` and edit script (`scratch.ops`)
/// in one shared path used by both `validate_object_hits` and `pairwise_hit`; the edit script's
/// roundtrip is `validate_object_hits`' alone (`HspCore::check_edit_script`), which checks,
/// before the object's first byte, every HSP that `pairwise_hit` reads. `nucleotide`: the rows are
/// an untranslated nucleotide query's; `lengths`: the query's and the subject's record lengths
/// (a translated row's frame and its minus-strand coordinates); `table` and `readers`: as
/// `hsp_scores` reads the scores (where they do not read and only the alignment display reads
/// them, the HSP is skipped: `UNREAD`).
fn hsp_core<'s>(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    (nucleotide, translated): (bool, Option<Translated>),
    lengths: [usize; 2],
    table: Option<TableSink<'_>>,
    readers: ScoreReaders<'_, '_, '_>,
    scratch: &'s mut HspScratch,
) -> std::result::Result<HspCore<'s>, ReadStop> {
    let (scores, raw_score, sum_n, edge) = hsp_scores(align, table, readers)?;
    let minus = ds.strands.contains(&Strand::Minus);
    // A translated program's rows have the widths of its search.
    if ds.widths != translated.map_or([1, 1], Translated::widths) {
        return Err(ReadStop::Unsupported(
            "a Seq-align whose rows are not of the widths of the search's program, which BLAST \
             does not write",
        ));
    }
    // A minus strand on a translated row alone (a frame of the minus strand).
    let strands_written = match translated {
        Some(_) => (0..2).all(|row| ds.strands[row] != Strand::Minus || ds.widths[row] == 3),
        None => ds.strands != [Strand::Minus, Strand::Minus] && (!minus || nucleotide),
    };
    if !strands_written {
        return Err(ReadStop::Unsupported(
            "a Seq-align whose strands BLAST does not write",
        ));
    }
    let HspScratch {
        denseg,
        map,
        ops,
        unlettered,
        segments,
    } = scratch;
    denseg.set_pair(
        ds.stored_starts(),
        ds.lens().iter().copied(),
        ds.strands,
        ds.widths,
        ds.first_minus,
    );
    let aln = AlnMap::new_in(denseg, map).map_err(ReadStop::Unsupported)?;
    let (_, gaps, gap_opens) = aln.align_lengths();
    let length = alignment_length(&aln);
    let ends = |row: usize| one_based_ends(&aln, row);
    let ((q_start, q_end), (s_start, s_end), frames) = match translated {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
        // The searches' coordinates of a translated row: its record's nucleotides, from the high
        // end on the minus strand, and its frame there (`GetFrame` of its first nucleotide).
        Some(_) => {
            let mut frames = [None; 2];
            let mut rows = [(0, 0); 2];
            for row in 0..2 {
                let (first, last) = ends(row);
                if ds.widths[row] != 3 {
                    rows[row] = (first, last);
                    continue;
                }
                // Every search's query row lies inside the query's record: only a subject row
                // gets a Bioseq other than its searched record (below).
                if row == 0 && last > lengths[0] {
                    return Err(ReadStop::Unsupported(
                        "a translated query row past the end of the query's sequence",
                    ));
                }
                // A row past the end of its Bioseq (a protein that NCBI's scope finds for a
                // nucleotide row) reads what `GetSeqString` reads of it (`AlnMap::seq_string`,
                // `row_letters::seq_string_range`). Its frame is the one of its strand that the
                // segments are rebuilt with (`translated_row_segments`, in the writers and in
                // `HspCore::check_edit_script`):
                // `GetFrame`'s in a record that holds the row, as the searched record did, whose
                // minus-strand starts count down from the row's high end whatever the record's
                // length past it. That is the Bioseq's where the row lies inside it; past its end
                // the Bioseq's `GetFrame` (`int` remainder of a negative distance: -1, 0 or +1 on
                // the minus strand) is the shown frame alone (`PairwiseHit::shown_subject_frame`).
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1273-1278
                // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:599-603
                // A row of any strand but minus (unknown, both, both-rev, other or none, which an
                // archive can hold) is on the plus strand (`IsPositiveStrand`): the display shows
                // the plus frame of its low end and that frame's masks, as of a plus row. Its
                // query-anchored group is another frame (`HspStrands::strandless_query`).
                let (start, strand) = if ds.strands[row] == Strand::Minus {
                    ((last, first), Strand::Minus)
                } else {
                    ((first, last), Strand::Plus)
                };
                let frame = crate::report::tabular_seqalign::frame(
                    start.0 as i64 - 1,
                    strand,
                    lengths[row].max(last) as i64,
                    AlignRow::of(row),
                );
                frames[row] = Some(frame as i8);
                rows[row] = start;
            }
            (rows[0], rows[1], frames)
        }
        None => {
            let (s_first, s_last) = ends(1);
            let subject = if minus {
                (s_last, s_first)
            } else {
                (s_first, s_last)
            };
            (ends(0), subject, [None; 2])
        }
    };
    let query_frame = match (nucleotide, minus) {
        _ if translated.is_some() => frames[0].map_or(0, i32::from),
        (true, true) => -1,
        (true, false) => 1,
        (false, _) => 0,
    };
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:115-135
    // The edit script of the Seq-align's segments with letters in a row, in their order (BLAST's:
    // the query context's for a minus-strand HSP). A segment without letters in either row, which
    // no search whose archive blast_formatter formats writes (a crafted archive's; a remapped
    // `-subject` PHI-BLAST HSP ends with one, `serial::seqalign::protein_row_segments`, and
    // PHI-BLAST's round writes no archive: its `-outfmt 11` is its outfmt 0 report,
    // blast_format.cpp:2024-2037), has no edit: the query-anchored formats make
    // a match of each segment where both rows have letters (`CAlnMixMatches::Add`), so it is in
    // none of their rows, and outfmt 0, which shows the Seq-align's own segments, gets its columns
    // back (`scratch.unlettered`, `PairwiseConfig::unlettered_segments`), on every program's rows.
    // A Std-seg's segment of two empty locations has none: `CreateDensegFromStdseg` leaves its
    // length 0 (`std_dense_seg`), and it is in no format's rows. That is the only such segment of
    // translated rows, whose widths only a Std-seg gives, so their writers have none to put back.
    ops.clear();
    unlettered.clear();
    ops.reserve(ds.numseg());
    for (seg, &len) in ds.lens().iter().enumerate() {
        let op = match (ds.has_letters(seg * 2), ds.has_letters(seg * 2 + 1)) {
            (true, true) => GapEditOp::Sub(len),
            (false, true) => GapEditOp::Del(len),
            (true, false) => GapEditOp::Ins(len),
            (false, false) => {
                if len > 0 {
                    // Its index among the segments of the edit script and those put back.
                    let at = ops.len() + unlettered.len();
                    unlettered.push((u32::try_from(at).unwrap_or(u32::MAX), len));
                }
                continue;
            }
        };
        ops.push(op);
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:304-335,2576-2613
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
    // The counts of the whole alignment, as a search's `Hit` holds them: its every column
    // (`alignment_length`), and the gaps inside the query row's aligned range (`align_lengths`,
    // NCBI's `GetAlignLengths`) with the query row's end gaps (a Smith-Waterman alignment of
    // `-use_sw_tback`, a crafted one), whose columns are gap columns. The query range's counts
    // come back off them (`PairwiseHit::query_range_lengths`); a global alignment's header has its
    // own (`AlnMap::global_gaps`, `pairwise_hit`).
    let end_gaps = crate::report::serial::seqalign::row_end_gaps(ops, AlignRow::Query);
    let gaps = gaps as usize + end_gaps.columns();
    let gap_opens = gap_opens as usize + end_gaps.opens;
    Ok(HspCore {
        scores,
        raw_score,
        sum_n,
        edge,
        aln,
        length,
        gaps,
        gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        query_frame,
        frames,
        ops,
        unlettered,
        segments,
    })
}

impl HspCore<'_> {
    /// Refuses a Dense-seg whose segments are not those that the writers make of the HSP
    /// (`nucleotide_row_segments` / `protein_row_segments`, a translated program's
    /// `translated_row_segments`), with the arguments of its `hsp_core`. `validate_object_hits`
    /// checks each HSP that a writer reads (`pairwise_hit`) before the object's first byte, so
    /// that read checks it no more.
    fn check_edit_script(
        &mut self,
        ds: &PairDenseg,
        (nucleotide, translated): (bool, Option<Translated>),
        lengths: [usize; 2],
    ) -> std::result::Result<(), ReadStop> {
        // The Dense-seg's segments without letters in either row, of any length, are those that
        // the edit script leaves out (`hsp_core`).
        let unlettered = self.ops.len() != ds.numseg();
        let mut check_hit = Hit {
            identity: 0.0,
            length: self.length,
            mismatch: 0,
            gapopen: self.gap_opens,
            q_start: self.q_start,
            q_end: self.q_end,
            s_start: self.s_start,
            s_end: self.s_end,
            e_value: self.scores.evalue,
            bit_score: self.scores.bit_score,
            num_ident: 0,
            query_frame: self.query_frame,
            query_length: 0,
            q_idx: 0,
            s_idx: 0,
            raw_score: self.raw_score,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: Some(std::mem::take(self.ops)),
            num_positives: 0,
        };
        if translated.is_some() {
            let frames = self.frames;
            let row = |row: usize| frames[row].map(|frame| (frame, lengths[row]));
            crate::report::serial::seqalign::translated_row_segments(
                &check_hit,
                row(0),
                row(1),
                self.segments,
            );
        } else if nucleotide {
            crate::report::serial::seqalign::nucleotide_row_segments(&check_hit, self.segments);
        } else {
            // Every segment without letters in either row, a trailing one too, is put back
            // (`HspScratch::unlettered`) and its columns are in `length`: `protein_row_segments`
            // adds no trailing segment of its own, whatever the sign of the raw score (the
            // trailing segment it adds for `raw_score < 0` is that of a remapped `-subject`
            // PHI-BLAST HSP, a search's).
            let put_back = self.unlettered.iter().map(|&(_, len)| len as usize).sum();
            crate::report::serial::seqalign::protein_row_segments(
                &check_hit,
                put_back,
                self.segments,
            );
        }
        if let Some(reused) = check_hit.gap_info.take() {
            *self.ops = reused;
        }
        // Both tables store each start by `subject_pos::narrow` at its cell, with one side-list
        // entry for each escaped cell in the order of the cells: equal starts are equal cells and
        // side lists, a slice compare. Those of a Dense-seg with segments without letters in
        // either row (`unlettered`, of any length) are its other segments.
        let lettered = |seg: usize| ds.has_letters(seg * 2) || ds.has_letters(seg * 2 + 1);
        let same_starts = if unlettered {
            self.segments.stored_starts().pairs().eq(ds
                .stored_starts()
                .pairs()
                .enumerate()
                .filter(|&(seg, _)| lettered(seg))
                .map(|(_, pair)| pair))
        } else {
            self.segments.stored_starts() == ds.stored_starts()
        };
        let lens = self.segments.lens().iter().map(|&len| len as u32);
        let same = same_starts
            && if unlettered {
                lens.eq(ds
                    .lens()
                    .iter()
                    .enumerate()
                    .filter(|&(seg, _)| lettered(seg))
                    .map(|(_, &len)| len))
            } else {
                lens.eq(ds.lens().iter().copied())
            };
        if !same {
            return Err(ReadStop::Unsupported(
                "a Dense-seg whose segments are not those of an edit script of BLAST's",
            ));
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:813-848
/// The values of a Seq-align that the sorts of `-sorthits` and `-sorthsps` read
/// (`hit_sort::HspScores::of_values`): those of its row (`pairwise_hit`: the bit score, the
/// E-value, the Seq-align's identities, the columns and the 1-based ranges of the rows of its
/// `AlnMap`, `HspScratch::columns`, which `HspScores::of` reads of the row's `Hit`), or, for a
/// Std-seg that does not convert (`unconverted`), the ends of its rows' `GetSeqRange`, which its
/// placeholder carries (`unconverted_hit`).
#[derive(Clone, Copy, Debug, Default)]
struct SortValues {
    bits: f64,
    evalue: f64,
    num_ident: i64,
    length: usize,
    query: (usize, usize),
    subject: (usize, usize),
    unconverted: bool,
    /// Of an unconverted TBLASTX Seq-align, only the translation of its Dense-seg throws:
    /// `length` is that Dense-seg's columns (`hit_sort::HspScores::untranslated`).
    untranslated: bool,
    /// The rows (query, subject) of a Std-seg whose `GetSeqRange` throws (`std_range_stops`):
    /// their ends above are then not read.
    unread_rows: [bool; 2],
    /// The Seq-align's scores do not read (`ReadAlign::scores` stops): `bits`, `evalue` and
    /// `num_ident` above are then not read (`hit_sort::HspScores::unread_scores`).
    unread_scores: bool,
    /// Under `-sorthits 3`, which alone compares them (`hit_sort::HspScores::seq_evalue`), the
    /// Seq-align's `seq_evalue` and `seq_percent_identity` (`ReadAlign::table_values`, -1 where it
    /// has none); `None` where they do not read (`sort_scores`: `hit_sort::HspScores::unread_table`)
    /// and under other sorts.
    seq_scores: Option<[f64; 2]>,
}

impl SortValues {
    fn scores(&self) -> crate::report::hit_sort::HspScores {
        crate::report::hit_sort::HspScores {
            unconverted: self.unconverted,
            untranslated: self.untranslated,
            unread_rows: self.unread_rows,
            unread_scores: self.unread_scores,
            ..crate::report::hit_sort::HspScores::of_values(
                self.bits,
                self.evalue,
                self.num_ident,
                self.length,
                self.query,
                self.subject,
            )
        }
        .with_seq_scores(self.seq_scores)
    }
}

/// The Seq-aligns of a query that the report never converts (`PlannedQuery::placeholders`), by
/// index in its Seq-aligns, in that order, with the values for the sorts of `-sorthits` and
/// `-sorthsps` that their placeholders carry (`sorted_conversions`), or `None` without a sort
/// (`display_end`: the placeholder reads its scores, `unconverted_hit`).
type Placeholders = Vec<(usize, Option<SortValues>)>;

/// What NCBI's report does with a query's Std-seg Seq-aligns that do not convert under
/// `-sorthits` or `-sorthsps` (`sorted_conversions`).
enum SortedConversions {
    /// The sort or the description table converts one: its error ends the report after the
    /// query's preamble.
    Stop(Stop),
    /// The alignment display reaches the Seq-align `at` first: its exception ends the report
    /// there (`PlannedQuery::end`); `placeholders` are never converted.
    Display {
        at: usize,
        exception: crate::ncbi_exception::NcbiException,
        placeholders: Placeholders,
    },
    /// No part of the report converts them (`placeholders`).
    Never(Placeholders),
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
/// `GetSeqRange` of the query row, then of the subject row, of a Std-seg Seq-align, as NCBI's
/// description table reads them before it converts the hit's Seq-aligns (NCBI BLAST+ 2.17.0 with
/// crafted archives, line RG-F3 4C14): the stop of each row that does not read, `None` where both
/// read.
fn std_range_stops(align: &ReadAlign<'_>) -> Result<Option<[Option<Stop>; 2]>> {
    let mut stops: [Option<Stop>; 2] = [None, None];
    for (row, stop) in stops.iter_mut().enumerate() {
        match align.row_range(row) {
            Ok(_) => {}
            Err(ReadStop::Stop(read)) => *stop = Some(read),
            Err(ReadStop::Unsupported(what)) => return Err(refused(what)),
        }
    }
    Ok(stops.iter().any(Option::is_some).then_some(stops))
}

/// The values that the sort `sort` of `-sorthits` or `-sorthsps` reads of each of one query's
/// Seq-aligns `aligns` (`SortValues`, in their order; TBLASTX's `tblastx`): a Std-seg of
/// `failed`'s `failures` or `unsupported` (by index, in that order) that does not convert carries
/// its rows' ends, and the rows of its `range_failures` (by index, in that order) that do not read
/// are marked (`SortValues::unread_rows`), as are scores that stop (`SortValues::unread_scores`; a
/// form that LOSAT does not read as NCBI is refused). The one builder of these values for the
/// sort, its description table and the hits that the report reads (`sorted_order`,
/// `sorted_conversions`).
fn sort_values(
    aligns: &[ReadAlign<'_>],
    failed: &SortFailures,
    (sort, tblastx): (crate::report::hit_sort::ReportSort, bool),
) -> Result<Vec<SortValues>> {
    let SortFailures {
        failures,
        range_failures,
        unsupported,
    } = failed;
    let mut scratch = HspScratch::new();
    let mut values = Vec::with_capacity(aligns.len());
    let mut failed = failures.iter().map(|(at, _)| *at).peekable();
    let mut not_written = unsupported.iter().map(|(at, _)| *at).peekable();
    let mut unread = range_failures.iter().peekable();
    for (i, align) in aligns.iter().enumerate() {
        let (scores, unread_scores) = match align.scores() {
            Ok(scores) => (scores, false),
            Err(ReadStop::Stop(_)) => (UNREAD_SCORES, true),
            Err(other) => return Err(read_stop(other)),
        };
        let unread_rows = unread
            .next_if(|(at, _)| *at == i)
            .map_or([false; 2], |(_, stops)| {
                stops.each_ref().map(Option::is_some)
            });
        let (length, query, subject, unconverted, untranslated) =
            if failed.next_if_eq(&i).is_some() | not_written.next_if_eq(&i).is_some() {
                // The ends of a row that does not read are never read (`unread_rows`).
                let range = |row: usize| {
                    align
                        .row_range(row)
                        .map_or((0, 0), |(from, to)| (from as usize + 1, to as usize + 1))
                };
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
                // TBLASTX: where only the translation of the Dense-seg throws, `GetAlignmentLength`
                // without `kTranslation` reads the Dense-seg's columns (NCBI BLAST+ 2.17.0, a
                // TBLASTX archive followed by a BLASTX one under `-sorthsps 3`, line RG-F3 4C20).
                // A gap's Std-seg of `PrepareBlastUngappedSeqalign` converts too: its row without
                // letters throws only in the description table's `GetSeqRange` (NCBI BLAST+
                // 2.17.0, in/cat_tx_bx.asn under `-sorthsps 3`, line RG-F3 4C23).
                let plain = tblastx.then(|| align.std_alignment_length().ok()).flatten();
                (
                    plain.unwrap_or(0),
                    range(0),
                    range(1),
                    true,
                    plain.is_some(),
                )
            } else {
                let ds = align.dense_seg(tblastx).map_err(read_stop)?;
                let (length, query, subject) = scratch
                    .columns(&ds)
                    .map_err(|what| read_stop(ReadStop::Unsupported(what)))?;
                (length, query, subject, false, false)
            };
        values.push(SortValues {
            bits: scores.bit_score,
            evalue: scores.evalue,
            num_ident: scores.num_ident,
            length,
            query,
            subject,
            unconverted,
            untranslated,
            unread_rows,
            unread_scores,
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1578
            seq_scores: (sort.hits == Some(3))
                .then(|| align.table_values().ok().map(seq_scores))
                .flatten(),
        });
    }
    Ok(values)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1574
/// The scores that the sort `sort` compares of the Seq-aligns of `values` (`sort_values`, in their
/// order): under `-sorthits 3`, which reads the `seq_` scores of the first Seq-align of each two
/// hits it compares, as they are then, before it reads their lengths, one whose scores do not read
/// is marked (`hit_sort::HspScores::unread_table`, the sort's `hit_sort::FailedRead::Scores`),
/// whether the description table runs or not (NCBI sorts before it, under any
/// `-num_descriptions`).
fn sort_scores(
    values: &[SortValues],
    sort: crate::report::hit_sort::ReportSort,
) -> Vec<crate::report::hit_sort::HspScores> {
    let unread_table = |value: &SortValues| sort.hits == Some(3) && value.seq_scores.is_none();
    values
        .iter()
        .map(|value| crate::report::hit_sort::HspScores {
            unread_table: unread_table(value),
            ..value.scores()
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:559-566
/// Whether the first of one query's Seq-aligns (`inputs.aligns`, after the split of ungapped
/// ones), after the sort of `-sorthits` or `-sorthsps` where there is one (`sorted_order`), is
/// `type global`: `s_IsGlobalSeqAlign` of the (sorted) set, the front of which decides whether
/// the description table runs and whether the HSP headers are a global alignment's
/// (`PairwiseConfig::global`). Without a sort it is `first_global`, the type of `aligns`' first,
/// which the caller reads as it reads that one. `None` where the sort does not reach its end:
/// NCBI's report then ends at the sort, before the table. A Disc-seg reads as a Std-seg that does
/// not convert: its ranges and scores read, its columns throw (`GetAlignmentLength`'s
/// `GetDenseg`).
fn front_global(inputs: SortInputs<'_, '_>, first_global: bool) -> Option<bool> {
    if !inputs.sort.sorts() {
        return Some(first_global);
    }
    if !inputs.aligns.iter().any(ReadAlign::is_global) {
        return Some(false);
    }
    let disc = |align: &ReadAlign<'_>| align.variant() == "disc";
    let groups = if inputs.aligns.iter().any(disc) {
        let mut failed = inputs.failed.clone();
        failed.unsupported.extend(
            inputs
                .aligns
                .iter()
                .enumerate()
                .filter(|(_, align)| disc(align))
                .map(|(at, _)| (at, "a Disc-seg")),
        );
        failed.unsupported.sort_by_key(|&(at, _)| at);
        failed.unsupported.dedup_by_key(|&mut (at, _)| at);
        sorted_order(SortInputs {
            failed: &failed,
            ..inputs
        })?
    } else {
        sorted_order(inputs)?
    };
    let first = *groups.first()?.first()?;
    Some(inputs.aligns[first].is_global())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3118
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
/// Under `-sorthits` or `-sorthsps`, one query's hits in the order of the report's sort
/// (`inputs`: each hit the indices in `aligns`, with their runs `s_idxs`, of its Seq-aligns in
/// their sorted order; the Seq-aligns that do not read as `sorted_conversions` takes them): the
/// values that the sort reads (`sort_values`, with their marks, `sort_scores`), sorted by
/// `QueryGroup::sorted_reads`. `None` where NCBI's report ends at the sort, before the table: a
/// value that a comparator reads does not read, or the values do not read as LOSAT writes them
/// (`sort_values`' error).
fn sorted_order(inputs: SortInputs<'_, '_>) -> Option<Vec<Vec<usize>>> {
    sorted_hits(inputs).map(|(hits, _)| hits)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
/// `sorted_order`'s hits, read again by their Seq-align ids as NCBI's table, alignments and
/// `PruneSeqalign` read the sorted set (`sorted_seq_align_ids`, `x_pairwise_par::hit_continues`:
/// the Seq-aligns of two runs whose ids match that the sort puts next to each other are one hit,
/// and a run whose Seq-aligns the sort parts by another id's is two), with those ids.
fn sorted_hits(inputs: SortInputs<'_, '_>) -> Option<(Vec<Vec<usize>>, Vec<(u32, ParsedSeqId)>)> {
    let SortInputs {
        aligns,
        s_idxs,
        failed,
        sort,
        tblastx,
    } = inputs;
    let values = sort_values(aligns, failed, (sort, tblastx)).ok()?;
    let ids = sorted_seq_align_ids(aligns);
    let (groups, read) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        s_idxs,
        &sort_scores(&values, sort),
        &ids,
        sort,
        tblastx,
    )?;
    read.is_none().then_some((groups, ids))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1556
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
/// Under `-sorthits` or `-sorthsps`, which of one query's `hits` (by run, `inputs.s_idxs`) NCBI's
/// alignment display shows: those of the first `number` (`-num_alignments`) hits of the sorted
/// order (`sorted_order`, whose hits are the subjects that `PruneSeqalign` counts in the sorted
/// set). NCBI BLAST+ 2.17.0 on `nb_aba_x4` (hits AB000011, AB000013, `lcl|nowhere`, AB000013) with
/// `-sorthits 3` shows the hits AB000013, AB000011 with `-num_alignments 2` and the two of
/// AB000013 with 3. `None` where the sort does not reach its end (the report ends there, before
/// any alignment).
fn sorted_shown_hits(inputs: SortInputs<'_, '_>, number: usize, hits: usize) -> Option<Vec<bool>> {
    let mut shown = vec![false; hits];
    for at in sorted_order(inputs)?.into_iter().take(number).flatten() {
        if let Some(hit) = shown.get_mut(inputs.s_idxs[at] as usize) {
            *hit = true;
        }
    }
    Some(shown)
}

/// The hits of one query that NCBI's pairwise report reads (its description table, then its
/// alignments) and so looks up (`Subjects::index_of`); the others' subjects come without the
/// handles of a lookup (`Subjects::index_unread`) (line RG-F3 item WKF).
struct ReadHits {
    /// Under a sort, before the prefetch: the sorted first hits (`sorted_read_hits`; a hit past
    /// it is read). After the prefetch every hit is loaded.
    sorted: Option<Vec<bool>>,
    /// Without a sort, the first hit past those read (`usize::MAX` under a sort).
    unread_from: usize,
}

impl ReadHits {
    /// The hits that the report reads of the Seq-aligns `set` of one query (`iter_set` of
    /// `set`, `ungapped`), under the sort `sort` (`prefetched`: after the prefetch) and TBLASTX
    /// (`tblastx`): those of the first lines of the sorted table and display (`shown`:
    /// `-num_descriptions`, `-num_alignments`; `sorted_read_hits`), or without a sort those
    /// before `unread_from`.
    fn of_query(
        set: &[crate::report::serial::asn_types::view::V<'_>],
        ungapped: bool,
        (sort, prefetched): (crate::report::hit_sort::ReportSort, bool),
        tblastx: bool,
        (shown, unread_from): ((usize, usize), usize),
    ) -> Self {
        let sorted = if sort.sorts() && !prefetched {
            sorted_read_hits(iter_set(set, ungapped), sort, tblastx, shown)
        } else {
            None
        };
        ReadHits {
            sorted,
            unread_from,
        }
    }

    /// Whether the report reads the hit `hit` (by index in the query's runs).
    fn reads(&self, hit: usize) -> bool {
        match &self.sorted {
            Some(read) => read.get(hit).copied().unwrap_or(true),
            None => hit < self.unread_from,
        }
    }

    /// The subject index of the Seq-align subject id `id` of the hit `hit`: looked up where the
    /// report reads the hit (`Subjects::index_of`), else found without the handles of a lookup
    /// (`Subjects::index_unread`).
    fn index<'db>(
        &self,
        hit: usize,
        subjects: &mut Subjects<'db>,
        (inputs, scope): (&ObjectInputs<'db>, &ScopeBioseqs<'_, '_>),
        id: &ParsedSeqId,
    ) -> Result<usize> {
        if self.reads(hit) {
            subjects.index_of(inputs, scope, id)
        } else {
            subjects.index_unread(inputs, scope, id)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1007
/// Under `-sorthits` or `-sorthsps`, the hits of one query's Seq-aligns `set` (the runs of their
/// subject ids, by index) that NCBI's report looks up: of the lines of its sorted table
/// (`sorted_order`, which joins the hits that the sort puts next to each other with matching ids),
/// the first hit of each of the first `-num_descriptions` (the table reads its first
/// Seq-align's subject) and every hit of the first `-num_alignments` (the alignments of the
/// sorted set, whose `PruneSeqalign` counts the lines the same way; `shown`), in the order of
/// the report's sort (`sorted_order`, of the reads that fail as
/// the plan notes them, `sorted_std_reads`). A hit that the report never reads is not looked up,
/// whatever its Seq-aligns hold (scores or a conversion that do not read: line WQA item D63,
/// review r9m H1 and H2). `None` (every hit read) only where the report ends in the query, whose
/// stops the planning decides: a Seq-id that does not read, a Disc-seg (line RG-F3 item WKF,
/// review R-WKF-1 H1), a range that LOSAT does not read, or a sort that does not reach its end.
fn sorted_read_hits<'a>(
    set: impl Iterator<Item = ReadAlign<'a>>,
    sort: crate::report::hit_sort::ReportSort,
    tblastx: bool,
    (num_descriptions, num_alignments): (usize, usize),
) -> Option<Vec<bool>> {
    let mut aligns = Vec::new();
    let mut s_idxs: Vec<u32> = Vec::new();
    let mut failed = SortFailures::default();
    let mut previous: Option<&ParsedSeqId> = None;
    let mut hits = 0u32;
    for align in set {
        let id = align.seq_id(1).ok()?;
        if align.variant() == "disc" || align.seq_id(0).is_err() {
            return None;
        }
        if previous.is_none_or(|previous| compare(previous, id) != Sic::Yes) {
            hits += 1;
        }
        previous = Some(id);
        if align.variant() == "std" {
            sorted_std_reads(&align, aligns.len(), tblastx, &mut failed).ok()?;
        }
        s_idxs.push(hits - 1);
        aligns.push(align);
    }
    let groups = sorted_order(SortInputs {
        aligns: &aligns,
        s_idxs: &s_idxs,
        failed: &failed,
        sort,
        tblastx,
    })?;
    // Each run of a shown hit is read: a hit read again after the sort can hold two runs
    // (`hit_continues`), whose Seq-aligns NCBI's display reads each.
    let mut read = vec![false; hits as usize];
    for line in groups.iter().take(num_descriptions) {
        read[s_idxs[line[0]] as usize] = true;
    }
    for &at in groups.iter().take(num_alignments).flatten() {
        read[s_idxs[at] as usize] = true;
    }
    Some(read)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3118
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1296
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
/// Under `-sorthits` or `-sorthsps`, where the Std-seg Seq-aligns `failures` (by index in
/// `aligns`, in that order, with their errors) of one query do not convert to a Dense-seg, or the
/// rows of `range_failures` (by index, in that order, the stop of each row that does not read,
/// `std_range_stops`) do not read: where NCBI's report first reads one of them. The writer's sort
/// of the query's hits (`QueryGroup::sorted_reads`, each run a hit, TBLASTX's `tblastx`)
/// converts the HSPs whose alignment length a comparator reads (the sorts by percent identity)
/// and reads the ranges that a comparator reads (`-sorthits 4`: the query rows; `-sorthsps 2`:
/// the query rows; `-sorthsps 4`: the subject rows), the scores (`GetAlnScores`) of the HSPs a
/// comparator compares by them (`SortValues::unread_scores`) and, under `-sorthits 3`, the
/// `seq_` scores of the first Seq-align of each hit it compares (where the first of these reads
/// that fails is of such scores, the run is refused: `sorted_table_scores_refusal`), in its own
/// order of calls; then the
/// description table reads the scores of a hit's first HSP, both rows' ranges of each HSP, then
/// converts each and reads its scores, hit by hit
/// among its first `num_descriptions` hits (none of a hit whose first Seq-align after the sort
/// gives the table its values, `ReadAlign::table_hsp_num`; 0 where the query has no table,
/// `PlannedQuery::sorted_table`), and the alignment display converts
/// those of its first `num_alignments` without reading their ranges, in the sorted order (NCBI
/// BLAST+ 2.17.0 with crafted TBLASTX archives, line RG-F3 4C12-4C14, and with a `seq_hspnum`,
/// line WQA item D43); scores that only the display reads do not end the report (`hsp_scores`).
/// `inputs` holds the query's Seq-aligns (`aligns`) with their runs (`s_idxs`), and `failures`,
/// `range_failures` and `unsupported` (`failed`).
fn sorted_conversions(
    inputs: SortInputs<'_, '_>,
    (num_descriptions, num_alignments): (usize, usize),
) -> Result<SortedConversions> {
    use crate::report::hit_sort::FailedRead;
    let SortInputs {
        aligns,
        s_idxs,
        failed,
        sort,
        tblastx,
    } = inputs;
    let SortFailures {
        failures,
        range_failures,
        unsupported,
    } = failed;
    let values = sort_values(aligns, failed, (sort, tblastx))?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
    // The sort's scores, under `-sorthits 3` with the `seq_` scores that do not read marked
    // (`sort_scores`). The runs are the writer's hits before the sort (`refuse_writer_groups`);
    // after it the hits are read again by the Seq-align ids (`hit_continues`): two runs of
    // matching ids next to each other are one, and a run whose HSPs the sort puts after one whose
    // id they do not match is two.
    let (groups, read) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        s_idxs,
        &sort_scores(&values, sort),
        &sorted_seq_align_ids(aligns),
        sort,
        tblastx,
    )
    .unwrap_or_default();
    let failure = |i: usize| failures.binary_search_by_key(&i, |(at, _)| *at).ok();
    // The refusal of a conversion that LOSAT does not write, where the report reaches it.
    let not_written = |i: usize| {
        unsupported
            .binary_search_by_key(&i, |(at, _)| *at)
            .ok()
            .map(|u| refused(unsupported[u].1))
    };
    // The first Seq-align of `group` (by its place in it) that does not convert.
    let first_unconverted = |group: &[usize]| {
        group.iter().enumerate().find_map(|(k, &i)| {
            failure(i)
                .map(|f| Ok((k, f)))
                .or_else(|| not_written(i).map(Err))
        })
    };
    // The stop of row `row` of Seq-align `i`, or of its first row that does not read.
    let range_stop = |i: usize, row: Option<usize>| {
        let at = range_failures
            .binary_search_by_key(&i, |(at, _)| *at)
            .ok()?;
        let stops = &range_failures[at].1;
        match row {
            Some(row) => stops[row].clone(),
            None => stops.iter().flatten().next().cloned(),
        }
    };
    let take = |f: usize| Ok(SortedConversions::Stop(failures[f].1.clone()));
    // The stop of the scores of Seq-align `i` (`SortValues::unread_scores`).
    let scores_stop = |i: usize| match aligns[i].scores() {
        Err(ReadStop::Stop(stop)) => Ok(SortedConversions::Stop(stop)),
        Err(ReadStop::Unsupported(what)) => Err(refused(what)),
        Ok(_) => unreachable!("sort_values marks only scores that do not read"),
    };
    match read {
        Some((i, FailedRead::Length)) => {
            return match failure(i) {
                Some(f) => take(f),
                None => Err(not_written(i).expect("a Seq-align that does not convert")),
            }
        }
        Some((i, FailedRead::Range(row))) => {
            let stop = range_stop(i, Some(row)).expect("a row that does not read");
            return Ok(SortedConversions::Stop(stop));
        }
        Some((_, FailedRead::Scores)) => return Err(sorted_table_scores_refusal()),
        Some((i, FailedRead::AlnScores)) => return scores_stop(i),
        None => {}
    }
    for group in groups.iter().take(num_descriptions) {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
        // The table reads the `seq_` scores of the hit's first Seq-align after the sort first:
        // where they give an `hspNum`, it reads none of the hit's segments; else as `table_reads`
        // reads a run: the first's scores, every range, then each one's conversion and scores.
        let Some(&first) = group.first() else {
            continue;
        };
        match aligns[first].table_hsp_num() {
            Ok(0) => {}
            Ok(_) => continue,
            Err(_) => return Err(sorted_table_scores_refusal()),
        }
        if values[first].unread_scores {
            return scores_stop(first);
        }
        if let Some(stop) = group.iter().find_map(|&i| range_stop(i, None)) {
            return Ok(SortedConversions::Stop(stop));
        }
        for &i in group {
            // NCBI reference (598d8ae6): c++/include/objtools/align_format/showdefline.hpp:80
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1527-1530
            // The table converts without TBLASTX's translation: one that only the translation
            // fails (`SortValues::untranslated`) converts.
            if !values[i].untranslated {
                if let Some(f) = failure(i) {
                    return take(f);
                }
                if let Some(error) = not_written(i) {
                    return Err(error);
                }
            }
            if values[i].unread_scores {
                return scores_stop(i);
            }
        }
    }
    let placeholder = |i: usize| (i, Some(values[i]));
    // The placeholders of the Seq-aligns that do not convert but `except`, in their order
    // (`PlannedQuery::never_converted` searches them).
    let unconverted_placeholders = |except: Option<usize>| {
        let mut at: Vec<usize> = failures
            .iter()
            .map(|(i, _)| *i)
            .chain(unsupported.iter().map(|(i, _)| *i))
            .filter(|&i| Some(i) != except)
            .collect();
        at.sort_unstable();
        at.into_iter().map(placeholder).collect::<Vec<_>>()
    };
    for (g, group) in groups.iter().enumerate().take(num_alignments) {
        let Some(first) = first_unconverted(group) else {
            continue;
        };
        let (k, f) = first?;
        let at = failures[f].0;
        match &failures[f].1 {
            Stop::Exception(exception) if !super::archive::is_serial_exception(exception) => {
                // The Seq-aligns from it on in the display's order are never converted.
                let mut never: Vec<usize> = failures.iter().map(|(i, _)| *i).collect();
                never.extend(unsupported.iter().map(|(i, _)| *i));
                never.extend(group[k..].iter().chain(groups[g + 1..].iter().flatten()));
                never.sort_unstable();
                never.dedup();
                return Ok(SortedConversions::Display {
                    at,
                    exception: exception.clone(),
                    placeholders: never.into_iter().map(placeholder).collect(),
                });
            }
            // A stop of another kind is `validate_object_hits`'s.
            _ => return Ok(SortedConversions::Never(unconverted_placeholders(Some(at)))),
        }
    }
    Ok(SortedConversions::Never(unconverted_placeholders(None)))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
/// The hit of a Seq-align that the report never converts (`PairwiseEdge::unconverted`): its
/// query and subject, and its Seq-align scores (for description lines shown before an alignment
/// display exception, or under a sort the values in `PlannedQuery::placeholders`).
fn unconverted_hit(
    align: &ReadAlign<'_>,
    q_idx: u32,
    s_idx: u32,
    context: &HitContext<'_>,
    values: Option<&SortValues>,
) -> PairwiseHit {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
    // The table reads a placeholder's `seq_` scores as any Seq-align's, without its segments,
    // and where they give an `hspNum` none of its other scores (where the `seq_` scores of a
    // run's first do not read, `table_end` ended the report and `sorted_conversions` refused it).
    if let (Some(sink), Ok(table)) = (context.table, align.table_values()) {
        sink.take(&table);
    }
    let values = match values {
        Some(v) => *v,
        None => {
            let mut v = SortValues::default();
            if let Ok(scores) = align.scores() {
                v.bits = scores.bit_score;
                v.evalue = scores.evalue;
                v.num_ident = scores.num_ident;
            }
            v
        }
    };
    let hit = Hit {
        identity: 0.0,
        length: values.length,
        mismatch: 0,
        gapopen: 0,
        q_start: values.query.0,
        q_end: values.query.1,
        s_start: values.subject.0,
        s_end: values.subject.1,
        e_value: values.evalue,
        bit_score: values.bits,
        num_ident: 0,
        query_frame: 0,
        query_length: context.query_length,
        q_idx,
        s_idx,
        raw_score: 0,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 0,
    };
    let mut placeholder = PairwiseHit::from(hit);
    placeholder.subject_length = Some(context.subject_length);
    placeholder.subject_title = crate::blastinput::fasta_reader::hit_subject_title(context.title);
    placeholder.edge = PairwiseEdge::unconverted(values.untranslated);
    placeholder.seqalign_num_ident = values.num_ident;
    placeholder
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1952-1981
/// The hit of a Seq-align whose subject no Bioseq holds (`SubjectSource::NoBioseq`): NCBI's
/// display skips each of its HSPs before it converts the Seq-align
/// (`report::pairwise::DatabaseHeading::loaded`) and its query-anchored display leaves them out
/// (`report::pairwise::finds_no_bioseq`), so the report reads its Seq-align scores alone (the
/// description line), not its rows. Its length and the ends of its rows are the Seq-align's
/// columns and its rows' ranges (`HspScratch::columns`), which NCBI's `-sorthits` columns and its
/// HSP sorts read (`GetAlignmentLength`, `GetSeqRange` need no Bioseq); a Seq-align that does not
/// convert keeps 0 there: without a sort NCBI never converts it, and under one
/// `sorted_conversions` stops at it.
fn no_bioseq_hit(
    align: &ReadAlign<'_>,
    q_idx: u32,
    s_idx: u32,
    context: &HitContext<'_>,
    scratch: &mut HspScratch,
) -> std::result::Result<PairwiseHit, ReadStop> {
    // `validate_object_hits` refused the scores that a part of the report other than the
    // alignment display reads (which reads none of this subject's).
    let (scores, raw_score, sum_n, _) = hsp_scores(align, context.table, None)?;
    let (length, (q_start, q_end), (s_start, s_end)) = align
        .dense_seg(context.translated == Some(Translated::Tblastx))
        .ok()
        .and_then(|ds| scratch.columns(&ds).ok())
        .unwrap_or_default();
    let mut hit = PairwiseHit::from(Hit {
        identity: 0.0,
        length,
        mismatch: 0,
        gapopen: 0,
        q_start,
        q_end,
        s_start,
        s_end,
        e_value: scores.evalue,
        bit_score: scores.bit_score,
        num_ident: 0,
        query_frame: 0,
        query_length: context.query_length,
        q_idx,
        s_idx,
        raw_score,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 0,
    });
    hit.subject_length = Some(context.subject_length);
    hit.subject_title = crate::blastinput::fasta_reader::hit_subject_title(context.title);
    hit.comp_adjust_method = u8::try_from(scores.comp_adjustment_method).ok();
    hit.sum_n = sum_n;
    hit.seqalign_num_ident = scores.num_ident;
    Ok(hit)
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:909-935
/// Whether `ds` is the Dense-seg of an ungapped BLASTX HSP of length 0 (`-ungapped -window_size
/// 0`), whose Std-seg rows end one before they start (`serial::seqalign::ungapped_rows_empty`):
/// `CreateDensegFromStdseg` makes one segment of length 0 of them, and no width is determined.
fn empty_rows(ds: &PairDenseg, translated: Option<Translated>) -> bool {
    translated == Some(Translated::Blastx)
        && ds.translated
        && ds.widths == [1, 1]
        && ds.lens() == [0]
        && ds.starts().all(|start| start >= 0)
}

/// The hit of the Seq-align of an ungapped BLASTX HSP of length 0 (`empty_rows`), as BLASTX's
/// search makes it (`algorithm::blastx::report`): its offsets end where they start, so that
/// `PairwiseHit::rows_empty` holds and the shared writer shows its HSP without rows or `Frame`
/// line, and its shown ends are those of `blastx::report::query_endpoints` and the subject's of
/// such an HSP, whose lower end is each row's `from` (`seqalign::empty_row_segments`).
fn empty_rows_hit(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    q_idx: u32,
    s_idx: u32,
    context: &HitContext<'_>,
) -> std::result::Result<PairwiseHit, ReadStop> {
    // `validate_object_hits` refused the scores that a part of the report other than the
    // alignment display reads: a stop of the read here is the display's (`hsp_scores`).
    let (scores, raw_score, sum_n, edge) = hsp_scores(align, context.table, None)?;
    let (q_from, s_from) = (ds.start(0) as usize, ds.start(1) as usize);
    let (q_start, q_end) = if ds.strands[0] == Strand::Minus {
        (q_from, q_from + 1)
    } else {
        (q_from + 1, q_from)
    };
    let frame = crate::report::tabular_seqalign::frame(
        q_start as i64 - 1,
        ds.strands[0],
        context.query_length as i64,
        AlignRow::Query,
    ) as i8;
    let hit = Hit {
        identity: 0.0,
        length: 0,
        mismatch: 0,
        gapopen: 0,
        q_start,
        q_end,
        s_start: s_from + 1,
        s_end: s_from,
        e_value: scores.evalue,
        bit_score: scores.bit_score,
        num_ident: 0,
        query_frame: i32::from(frame),
        query_length: context.query_length,
        q_idx,
        s_idx,
        raw_score,
        sort_query_offset: q_from,
        sort_query_end: q_from,
        sort_subject_offset: s_from,
        sort_subject_end: s_from,
        has_sort_offsets: true,
        gap_info: Some(vec![GapEditOp::Sub(0)]),
        num_positives: 0,
    };
    Ok(PairwiseHit {
        hit,
        query_seq: Some(String::new()),
        subject_seq: Some(String::new()),
        query_frame: Some(frame),
        subject_frame: None,
        positives: Some(0),
        gaps: Some(0),
        subject_length: Some(context.subject_length),
        subject_title: crate::blastinput::fasta_reader::hit_subject_title(context.title),
        comp_adjust_method: u8::try_from(scores.comp_adjustment_method).ok(),
        sum_n,
        subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
        query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
        query_case: crate::report::row_letters::QueryCase::Masked,
        seqalign_num_ident: scores.num_ident,
        edge,
    })
}

/// The positives of an HSP's rows for `pairwise_hit` (`display_positives`). Out of line, so that
/// the positives loop stays out of `pairwise_hit`: inlined there, it makes `pairwise_hit` reload
/// its values from the stack after each call of the matrix's score (+0.12..+0.15 % instructions
/// in -outfmt 0).
#[inline(never)]
fn row_positives(
    query_row: &[u8],
    subject_row: &[u8],
    matrix: ScoringMatrix,
    query_case: crate::report::row_letters::QueryCase,
) -> usize {
    crate::report::row_letters::display_positives(query_row, subject_row, matrix, query_case)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1830-1862
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2155
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3593-3604
/// The HSP of the Seq-align `align` (its Dense-seg `ds`) of the query `q_idx` and the report's
/// subject `s_idx` as `CDisplaySeqalign` shows it (`PairwiseHit`): takes the HSP's checks and
/// edit script from `hsp_core` (the edit script's roundtrip is `validate_object_hits`', which
/// checks every HSP read here before the object's first byte: `HspCore::check_edit_script`), then
/// adds row strings (`CAlnVec`) and counts (identities, positives, stored gaps) when `letters` is
/// `Some` (outfmt 0; query-anchored formats 1–4 read sequences through `QueryArchiveSequences` and
/// pass `None`).
fn pairwise_hit(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    q_idx: u32,
    s_idx: u32,
    context: &HitContext<'_>,
    letters: Option<&RowLetters<'_>>,
    scratch: &mut HspScratch,
) -> std::result::Result<PairwiseHit, ReadStop> {
    let core = hsp_core(
        align,
        ds,
        (context.rows_nucleotide, context.translated),
        [context.query_length, context.subject_length],
        context.table,
        // `validate_object_hits` refused the scores that a part of the report other than the
        // alignment display reads: a stop of the read here is the display's (`hsp_scores`).
        None,
        scratch,
    )?;
    // A row that throws `TranslateNAToAA` (`read_aln_rows`), as scores that do not read
    // (`HspCore::edge`): outfmt 0 skips the HSP.
    let rows = letters
        .map(|letters| read_aln_rows(&core.aln, letters))
        .transpose()?;
    let edge = match rows {
        Some(Err(_)) => PairwiseEdge::NullbSkipTranslate,
        _ => core.edge,
    };
    let (
        num_ident,
        query_case,
        positives,
        query_stored_gaps,
        subject_stored_gaps,
        query_seq,
        subject_seq,
    ) = if let (Some(Ok(rows)), Some(letters)) = (rows, letters) {
        let AlnRows {
            letters: [query_row, subject_row],
            fills: [query_fills, subject_fills],
        } = rows;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2127-2140
        // The identities of the rows' letters as the Bioseqs give them.
        let num_ident = query_row
            .iter()
            .zip(&subject_row)
            .filter(|(query, subject)| query == subject)
            .count();
        let query_case = if query_row.iter().any(u8::is_ascii_lowercase) {
            crate::report::row_letters::QueryCase::Bioseq
        } else {
            crate::report::row_letters::QueryCase::Masked
        };
        let positives = (!context.nucleotide)
            .then(|| row_positives(&query_row, &subject_row, context.matrix, query_case));
        // The rows' residues shown as `-`, of every program's rows: a nucleotide row past the end
        // of the Bioseq that NCBI's scope finds for it shows them too (`residue_gaps`).
        let q_gaps = residue_gaps(&core.aln, letters, 0, &query_row, query_fills);
        let s_gaps = residue_gaps(&core.aln, letters, 1, &subject_row, subject_fills);
        let q_seq = row_text(query_row);
        let s_seq = row_text(subject_row);
        (
            num_ident,
            query_case,
            positives,
            q_gaps,
            s_gaps,
            Some(q_seq),
            Some(s_seq),
        )
    } else {
        (
            0,
            crate::report::row_letters::QueryCase::Masked,
            None,
            ColumnRuns::new(),
            ColumnRuns::new(),
            None,
            None,
        )
    };
    let HspCore {
        scores,
        raw_score,
        sum_n,
        edge: _,
        aln,
        length,
        gaps,
        gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        query_frame,
        frames,
        ops,
        unlettered: _,
        segments: _,
    } = core;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2576-2598
    // The HSP header's `Gaps` where the query's first Seq-align is `type global`
    // (`PairwiseHit::header_gaps`): each row's gap letters in the other row's range
    // (`AlnMap::global_gaps`), which a segment without letters in either row next to an end gap
    // makes other than the whole alignment's count (`gaps`).
    let shown_gaps = match context.global {
        true => usize::try_from(aln.global_gaps()).unwrap_or(0),
        false => gaps,
    };
    let ops = ops.clone();
    let hit = Hit {
        identity: if length > 0 {
            num_ident as f64 * 100.0 / length as f64
        } else {
            0.0
        },
        length,
        mismatch: length as i64 - (num_ident + gaps) as i64,
        gapopen: gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        e_value: scores.evalue,
        bit_score: scores.bit_score,
        num_ident,
        query_frame,
        query_length: context.query_length,
        q_idx,
        s_idx,
        raw_score,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(ops),
        num_positives: positives.unwrap_or(num_ident),
    };
    Ok(PairwiseHit {
        hit,
        query_seq,
        subject_seq,
        // The frames that the program's segments read and its writer prints (`Frame =`, a row
        // past its Bioseq's end by `PairwiseHit::shown_subject_frame`): those of the translated
        // rows, 1 on both rows of blastp's.
        query_frame: match context.translated {
            Some(_) => frames[0],
            None => (!context.rows_nucleotide).then_some(1),
        },
        subject_frame: match context.translated {
            Some(_) => frames[1],
            None => (!context.rows_nucleotide).then_some(1),
        },
        positives,
        gaps: Some(shown_gaps),
        subject_length: Some(context.subject_length),
        subject_title: crate::blastinput::fasta_reader::hit_subject_title(context.title),
        comp_adjust_method: u8::try_from(scores.comp_adjustment_method).ok(),
        sum_n,
        subject_stored_gaps,
        query_stored_gaps,
        query_case,
        seqalign_num_ident: scores.num_ident,
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
        // Scores that do not read (`HspCore::edge`) or a row that throws `TranslateNAToAA`:
        // outfmt 0 skips the HSP in its per-HSP `try`.
        edge,
    })
}

/// The columns of row `row` of the map `aln` whose `-` is a residue (`stored_gap_columns`),
/// `row_letters` its letters and `fills` the columns that the map filled past the end of its
/// Bioseq (`read_aln_rows`). Where the row's letters can be `-` (a protein's, a translation's,
/// `RowSequence::gap_letters`), the letters say which (`stored_gap_columns`); else only the fills
/// are, which the row then takes as they are, so that a row without a fill (every row of a record
/// that holds its Seq-align's row) moves one null pointer. That key holds only while every reader
/// of such a row gives no `-` and the map fills each of the row's letter segments with `-`: debug
/// builds check it against the scan of the letters.
#[inline(always)]
fn residue_gaps(
    aln: &AlnMap<'_>,
    letters: &RowLetters<'_>,
    row: usize,
    row_letters: &[u8],
    fills: ColumnRuns,
) -> ColumnRuns {
    if aln.width(row) != 1 || letters.gap_letters(row) {
        return stored_gap_columns(aln, row_letters, row);
    }
    debug_assert_eq!(
        fills,
        stored_gap_columns(aln, row_letters, row),
        "row {row}: letters without `-` (`RowSequence::gap_letters`) show it only in the fills"
    );
    fills
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-299
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-557
/// The columns (0-based) of the alignment `aln` (the map whose row `letters` of `row` is,
/// `read_aln_rows`) where the row shows a residue as the gap character (`-`): a `-` in a segment
/// where the row has letters. That is a PSSM query's gap residue, a database protein's stored
/// gap, or a position that the row's Bioseq does not hold: `GetWholeAlnSeqString` fills the rest
/// of a segment past the Bioseq's end with the gap character (a found record shorter than the
/// Seq-align's row, as a database's record of an archive query's Seq-id). `x_FillLocList` places
/// a mask by the map (`GetAlnPosFromSeqPos`, the row's starts and lengths), where these columns
/// are residues (`blast_engine::set_row_masks`). The segments are the map's, in its order: those
/// of the Dense-seg reversed where its first strand is minus (`hsp_core`, a minus-strand BLASTN
/// HSP). `residue_gaps` scans the letters so only for a row whose letters can be `-` (a row of
/// width 3, or one whose `RowSequence::gap_letters` is set); a row of width 1 whose letters cannot
/// be `-` takes its columns from the fills of `AlnMap::whole_aln_row` (`AlnRows::fills`), which
/// debug builds check against this scan.
fn stored_gap_columns(aln: &AlnMap<'_>, letters: &[u8], row: usize) -> ColumnRuns {
    if !letters.contains(&b'-') {
        return ColumnRuns::new();
    }
    let mut columns = ColumnRuns::new();
    for (start, len) in aln.letter_segments(row) {
        let start = (start as usize).min(letters.len());
        let end = start.saturating_add(len as usize).min(letters.len());
        let segment = &letters[start..end];
        if !segment.contains(&b'-') {
            continue;
        }
        for (at, _) in segment
            .iter()
            .enumerate()
            .filter(|&(_, &letter)| letter == b'-')
        {
            columns.push((start + at) as u32);
        }
    }
    columns
}

/// The report's sink shared by the writer's stream (`StreamOut`) and its posts (`PostOut`), with
/// the error of the stream where a write failed.
pub(super) struct SinkCell<'s> {
    sink: RefCell<&'s mut dyn ReportSink>,
    failed: RefCell<Option<anyhow::Error>>,
}

/// The error of a write that the sink's stream refused.
const STREAM_FAILED: &str = "blast_formatter's output stream failed";

impl<'s> SinkCell<'s> {
    /// The cell of the object's sink `sink`, no write failed yet.
    pub(super) fn new(sink: &'s mut dyn ReportSink) -> Self {
        SinkCell {
            sink: RefCell::new(sink),
            failed: RefCell::new(None),
        }
    }

    fn keep(&self, result: Result<()>) -> io::Result<()> {
        result.map_err(|error| {
            let mut failed = self.failed.borrow_mut();
            if failed.is_none() {
                *failed = Some(error);
            }
            io::Error::other(STREAM_FAILED)
        })
    }

    /// Posts the diagnostic lines `lines` to the sink (`ReportSink::post`; none when empty).
    pub(super) fn post(&self, lines: &[u8]) {
        self.sink.borrow_mut().post(lines);
    }

    /// The run's error of a writer's `error`: the stream's where it failed.
    pub(super) fn error_of(&self, error: io::Error) -> anyhow::Error {
        match self.failed.borrow_mut().take() {
            Some(failed) => failed,
            None => crate::cli::NativeError::of_writer(error),
        }
    }

    /// The run's error of the error `error` of the writer of the object's rows `rows`
    /// (`write_query_range`): the stream's where it failed; BLASTX's and TBLASTN's in the one map
    /// of their writers' stops that their searches use (`report::pairwise::empty_rows_stop`:
    /// NCBI's exception at an HSP with empty rows, LOSAT's refusal of a section whose merge NCBI
    /// frees a segment in); any other program's as `error_of`'s.
    fn rows_error_of(&self, error: io::Error, rows: Option<Translated>) -> anyhow::Error {
        let program = match rows {
            Some(Translated::Blastx) => crate::blastinput::app::Program::Blastx,
            Some(Translated::Tblastn) => crate::blastinput::app::Program::Tblastn,
            _ => return self.error_of(error),
        };
        match self.failed.borrow_mut().take() {
            Some(failed) => failed,
            None => empty_rows_stop(error, program.name()),
        }
    }
}

/// The `-out` stream as the writers' `ReportWrite`: the bytes inserted, NCBI's regions (`Site`),
/// NCBI's flushes and the stream's `badbit`, each failure the stream's error (`Output::end_object`).
#[derive(Clone, Copy)]
pub(super) struct StreamOut<'c, 's>(pub(super) &'c SinkCell<'s>);

impl Write for StreamOut<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let result = self.0.sink.borrow_mut().write(buf);
        self.0.keep(result)?;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl ReportWrite for StreamOut<'_, '_> {
    fn site(&mut self, site: Site) -> io::Result<()> {
        let result = self.0.sink.borrow_mut().site(site);
        self.0.keep(result)
    }

    fn ncbi_flush(&mut self) -> io::Result<()> {
        let result = self.0.sink.borrow_mut().flush();
        self.0.keep(result)
    }

    fn badbit(&mut self) -> io::Result<()> {
        let result = self.0.sink.borrow_mut().badbit();
        self.0.keep(result)
    }
}

/// The report's posts (`QueryWarnings`' sink): each text posted after the stream's bytes before
/// it.
#[derive(Clone, Copy)]
pub(super) struct PostOut<'c, 's>(pub(super) &'c SinkCell<'s>);

impl Write for PostOut<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.sink.borrow_mut().post(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
#[path = "pairwise_tests.rs"]
mod tests;
