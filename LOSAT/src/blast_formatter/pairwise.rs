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
use std::collections::btree_map::{BTreeMap, Entry};
use std::collections::HashMap;
use std::io::{self, Write};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};

use super::refusals::{Refusal, PAIRWISE_FORMATS};
use super::tabular::{
    bioseq_reads_whole, database_load, formatter_matrix, load_texts_of, prefetch_object,
    prefetches, row_keys, BioseqKey, BioseqRecords, HitTitle, LetterCache, LetterEnd, LineBioseq,
    LineBytes, LinesRead, LoadsAt, ObjectInputs, OwnLines, PrefetchRead, QueryEntry, QueryLetters,
    QueryLookups, ReportReads, ReportSink, ScopeBioseqs, ScopeInputs, ShownIds, SubjectRead,
    SubjectSource, Subjects, TitleOf, TitlesRead, DISPLAY_ELSEWHERE, LINE_FINDS_UNKNOWN,
    SCOPE_ELSEWHERE, UNREAD_DEFLINES,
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
use crate::report::db_subject::{
    any_joined_in_reports, rank_joins_in_hit, DescribedTitle, HitLoad, HitLoads, ParsedSubject,
};
use crate::report::defline::SourceTaxname;
use crate::report::hit_sort::ReportSort;
use crate::report::ostream::{ReportWrite, Site};
use crate::report::pairwise::psiblast_round::{
    write_psiblast_epilog, write_psiblast_round_report, ReportRound,
};
use crate::report::pairwise::{
    anchored_section_stop, blastp_section_frees, blastx_archive_section_frees, empty_rows_stop,
    refuse_other_row_section, scan_mode_definition_bytes, section_aborts, translated_section_hsps,
    write_blastn_pairwise_prolog, write_blastn_pairwise_report, write_blastp_epilog,
    write_blastp_pairwise_prolog, write_blastp_pairwise_window, write_blastx_epilog,
    write_blastx_pairwise_report, write_blastx_prolog, write_tblastn_pairwise_prolog,
    write_tblastn_pairwise_report, write_tblastx_pairwise_prolog, write_tblastx_pairwise_report,
    Ancillary, BlastnIntro, BlastnPairwiseQuery, BlastnPairwiseReport, BlastpPairwiseQuery,
    BlastpPairwiseReport, BlastxPairwiseOptions, PairwiseConfig, PairwiseDatabase, PairwiseEdge,
    PairwiseHit, PairwiseView, ReportRows, SectionRows, SumN, TblastxPairwiseQuery,
    TblastxPairwiseReport,
};
use crate::report::query_anchored::aln_vec::{AlnMap, AlnRows, MapBuffers};
use crate::report::query_anchored::{
    fill_seqid, pair_plus, AddFlags, Denseg, FoundMolecules, GroupEnd, Mask, MergeStop,
    ReportSequences, SeqKey,
};
use crate::report::query_warnings::QueryWarnings;
use crate::report::row_letters::{row_text, ColumnRuns};
use crate::report::serial::seqalign::{Segments, Strand};
use crate::report::serial::seqalign_read::{
    iter_set, AlnScores, ListReads, Listed, PairDenseg, ReadAlign, ReadStop, TableValues,
};
use crate::report::tabular_seqalign::{row_extent, translation_error, GeneticCodes, RowLetters};
use crate::report::x_pairwise_par::SortReread;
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
/// Bioseqs shown in a run's hit that are not its first Seq-align's (`joined_aligns`):
/// each is its own subject, as the search's `-subject` records are (`db_subject::joins_in_hit`).
struct PlannedQuery<'a> {
    aligns: Vec<ReadAlign<'a>>,
    align_s_idx: Vec<u32>,
    runs: Vec<u32>,
    /// The query of each Seq-align (`ScopeBioseqs::row_query`, an index of `QueryLookups::entry`),
    /// whose letters its alignment shows; the block's own for an archive of query Bioseqs.
    rows: Vec<usize>,
    /// The query's index and its block's query (`QueryLookups::block_query`).
    q: usize,
    block: usize,
    /// Each run's subject is the block query's own sequence (`ReportSequences::subject_is_query`).
    self_runs: Vec<bool>,
    /// The sequence of each Seq-align's query row as `CAlnMix` tells it apart
    /// (`ReportSequences::hsp_query`): the block's query, a subject's (its run), or another.
    hsp_queries: Vec<SeqKey>,
    /// The runs (hits) among `runs`.
    hits: usize,
    /// The Seq-aligns (index in `aligns`) of a Bioseq other than their run's first
    /// Seq-align's, with that Bioseq's subject (`runs[hits + at]`), in their order.
    joined_aligns: Vec<(usize, usize)>,
    /// Whether the subjects' ids do not give the hits, which are then the runs alone
    /// (`subjects_parsed`): a hit shows the Seq-aligns of other Bioseqs (`joined_aligns`), one
    /// Bioseq is in several hits (`bioseq_in_hits`, `refuse_bioseq_in_hits`), or the records' own
    /// ids can give other hits than the Seq-aligns' ids (`records_give_other_hits`, known with
    /// the sources as the report shows them: set by `shown_sources`). A Seq-align whose id does
    /// not match the one before opens a hit, whether or not its Bioseq is that of an earlier hit
    /// (NCBI BLAST+ 2.17.0 lists `LOCN record 0` twice for the ids `gb||LOCN` and
    /// `gb|AB000001.1|LOCN` of one Bioseq, review 3 S1 of line DBID s7wk-a11).
    hits_by_runs: bool,
    /// The first Std-seg Seq-align, past the description table and among the alignments shown,
    /// that NCBI cannot convert to a Dense-seg (`CreateDensegFromStdseg`), by its index in
    /// `aligns`, and its exception: the alignment display throws it there, and the Seq-aligns
    /// from it on are never converted (`PairwiseEdge::unconverted`). Boxed: few queries have one,
    /// and the plan of every query of the object is held at once, so each holds one pointer
    /// rather than an exception's bytes.
    end: Option<Box<(usize, crate::ncbi_exception::NcbiException)>>,
    /// The first subject (`s_idx`) whose Seq-aligns no part of the report reads (past both
    /// `-num_descriptions` and `-num_alignments`, without a sort): a Seq-align of those that
    /// does not convert is never converted (`PairwiseEdge::unconverted`), where it is read
    /// otherwise.
    unread_from: usize,
    /// The Seq-aligns that the report never converts where a Std-seg's ranges or conversion do not
    /// read (`Placeholders`). Under `-sorthits` or `-sorthsps` those of `sorted_conversions`, with
    /// their values for the sorts, which their placeholders carry so that the writer's sort puts
    /// them where NCBI's puts the Seq-aligns; `end` then names the first of them that the
    /// alignment display reaches, and the Seq-aligns past it in input order are not all
    /// placeholders. Without a sort those of the runs past `-num_alignments` that no part of the
    /// report reads (`display_end`), where there is no `end`: none is set after them, and
    /// `display_end` is not asked after one.
    placeholders: Placeholders,
    query_id: Option<&'a ParsedSeqId>,
    run_ids: Vec<&'a ParsedSeqId>,
    /// How the subject ids of the query's runs `Match` (`MatchingRuns`): where one can `Match` an
    /// earlier run's, the writer's headings compare the HSPs' Seq-align ids (`seq_align_ids`);
    /// where one differs in its run, NCBI's lines in place of the alignments name the Seq-aligns'
    /// own ids (`seq_align_ids`, `report::pairwise::AlignIds`), as where a run's first id is
    /// another text than its subject's parsed id (`runs_differ`).
    id_matches: IdMatches,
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
    /// The hits whose description line is another than their subject's record has it, by their
    /// subject (`hit_titles`).
    described_hits: Vec<DescribedHit>,
    /// The hits whose Seq-aligns carry a "use this seqid" list, by run (`plan_hit_lists`).
    hit_lists: OnceLock<Vec<HitLists>>,
    /// Whether a Seq-align may carry one: noted by `validate_object_hits`, which reads the
    /// scores (`AlnScores::listed`), or does not read those of a Seq-align, or finds that they
    /// do not read. Where it is not set, every Seq-align's scores read and none has a list.
    may_list: AtomicBool,
    /// With `may_list`, whether a Seq-align's scores must be read again for its list: noted where
    /// scores name a GI (`Listed::Scores`), are not read or do not read. Where it is not set,
    /// every Seq-align's scores read and its list is its `ext`'s (`ReadAlign::ext_list`).
    lists_in_scores: AtomicBool,
}

impl PlannedQuery<'_> {
    /// The record `parsed` of the query's subject `at` (its index in `runs`) as the description
    /// line of the hit that starts with it shows it (`described_hits`; a subject starts one hit).
    fn described(
        &self,
        at: usize,
        parsed: Arc<ParsedSubject>,
        shown: &[SourceShown],
    ) -> Arc<ParsedSubject> {
        let Ok(found) = self
            .described_hits
            .binary_search_by_key(&at, |hit| hit.subject)
        else {
            return parsed;
        };
        let hit = &self.described_hits[found];
        let title = match &hit.title {
            HitDescription::Title(title) => title.clone(),
            HitDescription::Source(source, protein) => {
                shown[*source]
                    .parsed
                    .as_ref()
                    .map_or(DescribedTitle::Own, |record| {
                        let titled = ParsedSubject::clone(record).with_molecule(*protein);
                        DescribedTitle::Of(Arc::new(titled))
                    })
            }
        };
        Arc::new(
            parsed
                .describing(&hit.id, title)
                .expect("a definition line of the subject's sequence"),
        )
    }

    /// Notes that a Seq-align may have a "use this seqid" list (`may_list`), with `in_scores`
    /// one that its scores must be read again for (`lists_in_scores`).
    fn note_list(&self, in_scores: bool) {
        self.may_list.store(true, Ordering::Relaxed);
        if in_scores {
            self.lists_in_scores.store(true, Ordering::Relaxed);
        }
    }

    /// Whether the description table runs (`table_rows` without a sort, `sorted_table` under one).
    fn shows_table(&self) -> bool {
        self.table_rows > 0 || self.sorted_table
    }

    /// The subject of the Seq-align `i` (the row whose letters and Seq-id its HSP shows): its
    /// run's, or the Bioseq shown in that run's hit whose Seq-align it is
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

    /// The sources of the subjects that the description table can describe: its runs', and under
    /// a sort, which can start a hit with any of its Seq-aligns, the joined Bioseqs' too
    /// (`joined_aligns`).
    fn describable(&self) -> &[u32] {
        if self.sorted_table {
            &self.runs
        } else {
            &self.runs[..self.hits]
        }
    }

    /// The Seq-align ids that the writer compares (`PairwiseConfig::seq_align_ids`) where a
    /// run's id can `Match` one of an earlier run or differs in its run (`IdMatches::regroup`: the
    /// writer's headings, its reread after a sort and NCBI's lines in place of the alignments
    /// read them), or those lines name one that is another text than its subject's (`runs_differ`
    /// of the runs' subjects as the report shows them, `parsed`), else none: each stretch of equal
    /// ids once, by the index of its first Seq-align, which is its HSP's index in the query's hits
    /// (`build_query_hits` makes one hit of each Seq-align, in order). (Most queries share no ids:
    /// their call leaves `out` empty, inlined.)
    #[inline(always)]
    fn seq_align_ids(
        &self,
        parsed: &[Option<Arc<ParsedSubject>>],
        out: &mut Vec<(u32, ParsedSeqId)>,
    ) {
        if !(self.id_matches.regroup() || self.runs_differ(parsed)) {
            if !out.is_empty() {
                out.clear();
            }
            return;
        }
        self.shared_seq_align_ids(out);
    }

    /// The alignment display's exception at the query's first Seq-align that does not convert
    /// ([`Self::end`]); the query's report ends there (`PairwiseConfig::unconverted`).
    fn end_exception(&self) -> Option<Box<crate::ncbi_exception::NcbiException>> {
        let (_, exception) = self.end.as_deref()?;
        Some(Box::new(exception.clone()))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
    /// Whether the first Seq-align id of a run is another text than the parsed id of the run's
    /// subject (`parsed`, by run: `subjects_parsed`; `ParsedSubject::is_alignment_id`): a
    /// database sequence with parsed Seq-ids found by another of its ids (`gi|900011` of one
    /// parsed as `gb|AB000011.1|`), a `-subject` or query Bioseq found by another id than its
    /// best one (`ref|NM_000001.1|` of a Bioseq parsed as `gb|AB000001.1|`), whose lines in place
    /// of the alignments NCBI names by each Seq-align's own id, not by the subject's. A database
    /// sequence without parsed Seq-ids has no parsed subject here: its only id is
    /// `gnl|BL_ORD_ID|<oid>`, which the line already names. One compare per run; the later
    /// Seq-aligns of a run are `IdMatches::differ`'s.
    fn runs_differ(&self, parsed: &[Option<Arc<ParsedSubject>>]) -> bool {
        self.run_ids.iter().zip(parsed).any(|(&id, subject)| {
            subject
                .as_deref()
                .is_some_and(|subject| !subject.is_alignment_id(id))
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1750-1757
    /// Whether the records of the runs (`shown`) can give other hits than the Seq-aligns' ids
    /// (`hits_by_runs`): a run was found by another id than its record's own, and either the
    /// records' own ids of two runs match, by which the writer would join them (`gb|AB000001|`
    /// and `emb|ABCDE7.1|` of two Bioseqs whose best ids are `emb|ABCDE7.1|`: two hits of NCBI's,
    /// wherever a sort puts them), or two runs' ids do (`id_matches`), which NCBI joins where a
    /// sort puts them next to each other. One compare per run where every id is its record's own.
    fn records_give_other_hits(&self, shown: &[SourceShown]) -> bool {
        // A subject that no Bioseq holds is each Seq-align id's own (`run_parsed`).
        let record = |&source: &u32| {
            let parsed = shown[source as usize].parsed.as_deref();
            parsed.filter(|parsed| !parsed.scope_finds_none())
        };
        let own = |(source, &id): (&u32, &&ParsedSeqId)| {
            record(source).is_none_or(|parsed| parsed.is_alignment_id(id))
        };
        if self.runs.iter().zip(&self.run_ids).all(own) {
            return false;
        }
        let records = self.runs.iter().filter_map(record);
        self.id_matches.shared
            || any_joined_in_reports(&records.map(ParsedSubject::alignment_id).collect::<Vec<_>>())
    }

    fn shared_seq_align_ids(&self, out: &mut Vec<(u32, ParsedSeqId)>) {
        seq_align_ids_of(&self.aligns, out);
    }

    /// The parsed Seq-ids of each subject of the query (`runs`, from `shown`, each run's as its
    /// first Seq-align's id shows it: `run_parsed`, with the description line of the hit that it
    /// starts: `described`), by which the writers join following
    /// subjects in one hit (`db_subject::rank_joins_in_hit`), under the "use this seqid" lists of
    /// its hits (`under_lists`). Where those ids do not give the hits (`hits_by_runs`), each
    /// subject is that of its hit ([`ParsedSubject::in_hit`]): the hits are the runs of matching
    /// Seq-align ids, which a Bioseq found by several ids does not give.
    fn subjects_parsed<'s>(
        &'s self,
        shown: &'s [SourceShown],
    ) -> impl Iterator<Item = Option<Arc<ParsedSubject>>> + 's {
        self.runs.iter().enumerate().map(move |(at, &source)| {
            let parsed = run_parsed(&shown[source as usize], self.run_ids[at])?;
            let parsed = self.under_lists(at, self.described(at, parsed, shown));
            if !self.hits_by_runs {
                return Some(parsed);
            }
            let hit = match at.checked_sub(self.hits) {
                None => at,
                Some(joined) => self
                    .joined_aligns
                    .iter()
                    .find(|&&(_, of)| of == joined)
                    .map_or(at, |&(align, _)| self.align_s_idx[align] as usize),
            };
            Some(Arc::new(
                parsed.in_hit(u32::try_from(hit).unwrap_or(u32::MAX)),
            ))
        })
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
    /// `end` without a sort), and the values that its placeholder carries.
    fn never_converted(&self, i: usize) -> Option<Option<&SortValues>> {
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

/// The description line of a hit that is another than its subject's record has it.
struct DescribedHit {
    /// The query's subject whose Seq-align starts the hit (`PlannedQuery::subject_of`).
    subject: usize,
    /// That Seq-align's subject id.
    id: ParsedSeqId,
    title: HitDescription,
}

/// The title of a [`DescribedHit`].
enum HitDescription {
    Title(DescribedTitle),
    /// That of another subject's record as the report shows it, by its source index, and whether
    /// it is a protein.
    Source(usize, bool),
}

/// The Bioseqs shown in a run's hit of one query that are not its first Seq-align's
/// (their ids match): the run, the source and the first Seq-align's id of each (`joined`), and
/// their Seq-aligns with the index of their Bioseq in `joined` (`PlannedQuery::joined_aligns`).
#[derive(Default)]
struct JoinedBioseqs<'a> {
    joined: Vec<(usize, u32, &'a ParsedSeqId)>,
    aligns: Vec<(usize, usize)>,
}

impl<'a> JoinedBioseqs<'a> {
    /// Notes the Seq-align `align` (subject id `id`) as one of the Bioseq `source`
    /// shown in the hit of the run `run`, and gives that Bioseq's id in its first Seq-align.
    fn note(
        &mut self,
        run: usize,
        source: u32,
        id: &'a ParsedSeqId,
        align: usize,
    ) -> &'a ParsedSeqId {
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
        self.aligns.push((align, at));
        self.joined[at].2
    }

    /// The Bioseq noted (by its index in `joined`) of the Seq-align `align` where it is one of
    /// such, and its source.
    fn source_of(&self, align: usize) -> Option<(usize, u32)> {
        let at = self
            .aligns
            .binary_search_by_key(&align, |&(at, _)| at)
            .ok()?;
        let joined = self.aligns[at].1;
        Some((joined, self.joined[joined].1))
    }

    /// The (run, source) of each Bioseq noted: the hits that show it besides their first
    /// Seq-align's Bioseq.
    fn hit_sources(&self) -> impl Iterator<Item = (usize, u32)> + '_ {
        self.joined.iter().map(|&(run, source, _)| (run, source))
    }

    /// Appends the Bioseqs' sources and ids to the query's `runs` and `run_ids` (past its hits)
    /// and gives their Seq-aligns (`PlannedQuery::joined_aligns`).
    fn append_to(
        self,
        runs: &mut Vec<u32>,
        run_ids: &mut Vec<&'a ParsedSeqId>,
    ) -> Vec<(usize, usize)> {
        for (_, source, id) in self.joined {
            runs.push(source);
            run_ids.push(id);
        }
        self.aligns
    }
}

/// The Seq-align ids of one query's Seq-aligns `aligns` (in order) as the writer compares them
/// (`PairwiseConfig::seq_align_ids`, `PlannedQuery::seq_align_ids`): each stretch of equal ids
/// once (`push_seq_align_id`), by the index of its first Seq-align; none where an id does not
/// read (read in the plan: a Seq-align whose ids do not read ends the query before it).
fn seq_align_ids_of(aligns: &[ReadAlign<'_>], out: &mut Vec<(u32, ParsedSeqId)>) {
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

/// How the Seq-align ids of one query's runs `Match` (`MatchingRuns`), noted once by the plan.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct IdMatches {
    /// Whether a run's subject id can `Match` one of an earlier run.
    shared: bool,
    /// Whether a Seq-align's subject id is another text than the Seq-align's before it in its run
    /// (`lcl|AB` after `lcl|ab`).
    differ: bool,
}

impl IdMatches {
    /// Whether reading the query's hits again after a sort can join two runs or part one
    /// (`x_pairwise_par::hit_continues`). Where it is false the sort's hits stand, in whatever
    /// order: every id of a run is equal to the one before it, and a run of two or more
    /// Seq-aligns is one whose id `Match`es itself, so any two of its Seq-aligns `Match`; and no
    /// two runs do (`MatchingRuns`). The one owner of the question, for the writer
    /// (`PairwiseConfig::sorted_hits_stand`) and for the models of what it reads.
    fn regroup(self) -> bool {
        self.shared || self.differ
    }

    /// The Seq-align ids of the query's Seq-aligns `aligns` that `reread` reads, for the models
    /// of the writer's sorted hits; none where the hits stand.
    fn sorted_ids(self, aligns: &[ReadAlign<'_>]) -> Vec<(u32, ParsedSeqId)> {
        let mut ids = Vec::new();
        if self.regroup() {
            seq_align_ids_of(aligns, &mut ids);
        }
        ids
    }

    /// How the query's hits are read again after a sort, by `ids` (the writer's `seq_align_ids`,
    /// or `sorted_ids`) where they do not stand.
    fn reread(self, ids: &[(u32, ParsedSeqId)]) -> SortReread<'_> {
        if self.regroup() {
            SortReread::Read(ids)
        } else {
            SortReread::Stands
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
/// Whether a run of one query's Seq-aligns has a subject Seq-id that can `Match` (`compare` finds
/// them the same, `Sic::Yes`) one of an earlier run: an archive may hold a later, non-adjacent
/// run of a subject (each run is its own subject, `s_idx`). NCBI's alignment display writes no
/// heading for an alignment whose id `Match`es that of the alignment it showed last
/// (`previousId`), which only the writer knows (`x_pairwise_par::AlignmentDisplay`), so for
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
    differ: bool,
}

impl<'a> MatchingRuns<'a> {
    /// Notes the subject id `id` of a Seq-align that starts a run. (Inlined: noted per run.)
    #[inline(always)]
    fn note(&mut self, id: &'a ParsedSeqId) {
        self.ids.push(id);
    }

    /// Notes the subject id `id` of a Seq-align that continues the run of the Seq-align before
    /// it, whose id is `last`: an equal one adds nothing.
    #[inline(always)]
    fn note_in_run(&mut self, last: &ParsedSeqId, id: &'a ParsedSeqId) {
        if last != id {
            self.ids.push(id);
            self.differ = true;
        }
    }

    /// How the ids of the query `Match`: whether one shares a key with an earlier one, and
    /// whether one differs in its run; the next query starts without ids. (Inlined: most queries
    /// have one or two ids.)
    #[inline(always)]
    fn take(&mut self) -> IdMatches {
        let shared = self.ids.len() > 2 && self.keys_shared();
        self.ids.clear();
        IdMatches {
            shared,
            differ: std::mem::take(&mut self.differ),
        }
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
/// TBLASTX and `-num_descriptions` (`described_runs`); `display` `-num_alignments`, the view
/// and `-html` (`HitReads`); `psi_task` whether every hit counts as shown
/// (`shown_subjects`); `links` the run's links with `-html`. The models of the reads of the
/// queries' hits come with them where `reads_lines` or a Bioseq with lines of its own asked for
/// them (`shown_lines`; else none), for `note_shown_subjects_read`.
fn shown_sources<'a, 'db>(
    planned: &mut [PlannedQuery<'a>],
    subjects: &mut Subjects<'db>,
    scope: &ScopeBioseqs<'_, '_>,
    inputs: &ObjectInputs<'db>,
    shows: (Option<&crate::seqdb::SeqDb>, bool, bool, bool),
    table: (ReportSort, bool, usize),
    (display, psi_task, links): (
        (usize, PairwiseView, bool),
        bool,
        Option<&Arc<crate::report::html_ids::HtmlLinks>>,
    ),
) -> Result<(Vec<SourceShown>, Vec<OwnLines>, Vec<Option<HitReads<'a>>>)> {
    let (db, protein_subjects, taxdb_found, show_gis) = shows;
    // Before the titles are made: the lines' lookups note the untitled holders whose titles are
    // refused (`ScopeBioseqs::made_titles`).
    let others = lines_of_others(planned, &subjects.sources, scope, table)?;
    let count = subjects.sources.len();
    // What the report reads of each shown subject's definition lines, found at the first ask
    // (of the merged view under `-html` without a table, where no subject is a database
    // sequence, `reads_lines`; else only of a Bioseq with lines of its own: none for a report
    // without one, such as that of a database search).
    let lines = std::cell::OnceCell::new();
    let all_lines = || {
        let (lines, _) =
            lines.get_or_init(|| shown_lines(planned, count, (table, display), psi_task));
        lines.as_slice()
    };
    let lines_read = |at: usize| all_lines()[at];
    let mut records = BioseqRecords::of(
        &subjects.sources,
        scope,
        inputs.believe,
        inputs.database.is_some(),
        false,
        inputs.formats(),
        TitlesRead::Shown {
            shown: &shown_subjects(planned, count, psi_task),
            reads_lines: reads_lines(planned, &subjects.sources, display, all_lines),
            lines: &lines_read,
            ids: ShownIds { links, show_gis },
        },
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
    // After `source_shown` has judged each subject's own title, which its heading shows.
    for (at, line) in others.by_source {
        let parsed = shown[at].parsed.as_mut();
        describe_by_other(
            parsed.expect("a Bioseq's record"),
            scope,
            line,
            protein_subjects,
        )?;
    }
    // A Bioseq with definition lines of its own shows a title by hit (`plan_hit_lists`).
    for (q, run, at, line) in others.by_hit {
        let parsed = shown[at].parsed.as_mut().expect("a Bioseq's record");
        let own = (records.own_lines).binary_search_by_key(&at, |own| own.at);
        let Ok(own) = own else {
            // A set without a line: the display id's Bioseq, one for every hit.
            describe_by_other(parsed, scope, line, protein_subjects)?;
            continue;
        };
        let mut described = Arc::clone(parsed);
        describe_by_other(&mut described, scope, line, protein_subjects)?;
        let record = described.described_as().expect("the record just set");
        records.own_lines[own].set_title_of((q, run), Arc::clone(record));
    }
    let reads = || report_reads(planned, table, display.0);
    for (at, record) in subjects.titles_of_others(inputs, scope, reads)? {
        let parsed = shown[at].parsed.as_mut().expect("a parsed subject");
        // A query of the request that has the display id comes first (`describing_query`).
        if !parsed.described_by_other() {
            Arc::make_mut(parsed).set_described_as(record);
            let subject = std::slice::from_ref(&shown[at].parsed);
            crate::report::db_subject::check_pairwise_records(subject, protein_subjects, PROGRAM)?;
        }
    }
    let headings = match display.1 {
        PairwiseView::Pairwise => display.0,
        PairwiseView::QueryAnchored { .. } => 0,
    };
    let refusals = &records.title_refusals;
    refuse_shown_titles(planned, refusals, &shown, table, headings)?;
    let sources = &subjects.sources;
    refuse_description_lines((planned, table), sources, &shown, db, protein_subjects)?;
    refuse_no_bioseq_lines(planned, sources, table, protein_subjects)?;
    if let Some(db) = db {
        refuse_described_hits(planned, &shown, db, (protein_subjects, taxdb_found))?;
    }
    let hit_reads = lines.into_inner().map_or_else(Vec::new, |(_, reads)| reads);
    for pq in planned {
        pq.hits_by_runs |= pq.records_give_other_hits(&shown);
        refuse_writer_groups(pq, &shown)?;
    }
    Ok((shown, records.own_lines, hit_reads))
}

/// The Seq-aligns whose "use this seqid" lists NCBI's report reads for the subject `run` (an
/// index of `runs`), in every hit of the query that heads or describes it: one entry a subject. For
/// each part, `None` where no hit prints it of the subject, else the Seq-align whose list it reads
/// (`None` where it reads none: `PlannedQuery::join_list` tells that from another hit's list).
struct HitLists {
    run: u32,
    /// The bytes that the parts of the hit write of a Bioseq's own definition lines (`OwnLines`).
    own: LineBytes,
    /// The one that outfmt 0's heading heads (`ListReads::Scores`).
    heading: Option<Option<u32>>,
    /// The one that gives the description table its values (`ListReads::Table`).
    description: Option<Option<u32>>,
    /// The query that the display id of the listed description line of a database sequence names
    /// (`describing_query`), where that id is not the one without the list; the other Bioseq whose
    /// title the line of a Bioseq with definition lines of its own shows, with a list or without
    /// (`OwnLines::title_of`).
    described_as: Option<Arc<ParsedSubject>>,
}

/// LOSAT's reason where NCBI's conversion of a list string throws.
const LIST_THROWS: &str =
    "a use_this_seqid string that NCBI BLAST+ cannot convert to a GI, where it throws";

/// LOSAT's reason for a list that leaves the one line of a database sequence without parsed
/// Seq-ids out of outfmt 0's heading (`refuse_ordinal_lists`).
const LISTED_ORDINAL: &str = "a Seq-align with a use_this_seqid list (or use_this_gi scores) of a \
     database sequence without parsed Seq-ids";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2196-2202
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
/// Refuses the lists of a hit of the database sequence `oid` without parsed Seq-ids where they
/// change the report: a list whose string throws, and a list of the heading (`heading`) that does
/// not name the sequence's one line. The description line's (`description`) changes nothing: the
/// one line is also the last, whose id it shows, without a GI either way.
fn refuse_ordinal_lists(
    oid: crate::seqdb::Oid,
    heading: &[std::borrow::Cow<'_, [u8]>],
    description: &[std::borrow::Cow<'_, [u8]>],
) -> Result<()> {
    let shows = |list| super::organism::list_shows_ordinal(oid, list);
    match (shows(heading), shows(description)) {
        (None, _) | (_, None) => Err(refused(LIST_THROWS)),
        (Some(false), _) => Err(refused(LISTED_ORDINAL)),
        _ => Ok(()),
    }
}

/// LOSAT's reason where the two lists of a hit differ, or the Seq-aligns that a sort may put
/// first in it have different ones.
const LISTS_DIFFER: &str = "a hit whose Seq-aligns carry different use_this_seqid lists, where \
     the description line reads another one than the alignment heading or the sort's order is not \
     known here";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984,2196-2202
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3978
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1545
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4215-4315
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
/// Sets each query's `hit_lists`: the "use this seqid" lists that choose the definition lines
/// of a hit's subject, a database sequence or a Bioseq with lines of its own (`own_lines`: each
/// part that shows it is asked for its bytes, with a list or without, and refused where they are
/// other than those that LOSAT writes of the Bioseq):
/// - outfmt 0's heading takes the list of the Seq-align that it heads: the first of the hit, in
///   the display's order, whose display does not end before the heading (`skipped`:
///   `DisplaySkips::skipped`);
/// - the description line takes that of the hit's first Seq-align where its scores give an
///   `hspNum` (else the table's values have no list).
///
/// The hits are those of `HitOrder` (`hit_reads`' where a query has a model there): a hit can show
/// several subjects and a subject be in several hits, whose lists are joined
/// (`PlannedQuery::join_list`). `table` and `display` are `HitReads::of`'s: only the lists of the
/// lines that they print are read, those of the first `-num_descriptions` hits where the
/// description table runs and of the first `-num_alignments`; every hit of a PSI-BLAST report
/// (`every_hit`) may be shown. Where LOSAT does not know the sort's order here (`HitOrder::Every`),
/// every hit may be shown and every Seq-align be its hit's first. `describe` finds the title of a
/// description line whose display id is another one under the list (the source, its view under the
/// lists) and refuses a line that LOSAT does not write, as those without a list are.
fn plan_hit_lists(
    planned: &[PlannedQuery<'_>],
    (sources, shown, own_lines): (&[SubjectSource], &[SourceShown], &[OwnLines]),
    (table, display, hit_reads): (
        (ReportSort, bool, usize),
        (usize, PairwiseView, bool),
        &[Option<HitReads<'_>>],
    ),
    every_hit: bool,
    skipped: &[(usize, Vec<usize>)],
    describe: &dyn Fn(usize, &mut ParsedSubject) -> Result<()>,
) -> Result<()> {
    let (sort, tblastx, num_descriptions) = table;
    let (num_alignments, view, _) = display;
    for (q, pq) in planned.iter().enumerate() {
        // The definition lines of the Bioseq that a run shows, where it has its own.
        let own_of = |run: u32| {
            let source = pq.runs[run as usize] as usize;
            let own = own_lines.binary_search_by_key(&source, |own| own.at);
            own.ok().map(|own| &own_lines[own])
        };
        let runs = u32::try_from(pq.runs.len()).unwrap_or(u32::MAX);
        let has_own = !own_lines.is_empty() && (0..runs).any(|run| own_of(run).is_some());
        // Where no Seq-align may have a list, none is looked for and no score is read again: the
        // parts that print the Bioseqs' own lines are asked for the bytes without a list.
        let may_list = pq.may_list.load(Ordering::Relaxed);
        if pq.hits == 0 || !(has_own || may_list) {
            continue;
        }
        if sort.sorts() && !has_own {
            let has_list = |align: &ReadAlign<'_>| !matches!(pq.list_in(align, ListReads::Scores), Ok(list) if list.is_empty());
            if !pq.aligns.iter().any(has_list) {
                continue;
            }
        }
        let shows_table = pq.shows_table();
        let shows_heading = view == PairwiseView::Pairwise && num_alignments > 0;
        let skipped = of_query(skipped, q).map_or(&[][..], Vec::as_slice);
        let mut lists = SubjectLists::default();
        // `headed`, `described`: whether the hit's heading and its description line are printed.
        let mut of_hit = |hit: &mut dyn Iterator<Item = usize>,
                          (headed, described): (bool, bool),
                          first_only: bool| {
            if !headed && !described {
                return Ok(());
            }
            // The Seq-aligns of the hit (`first_only`: up to the one that heads it), those of
            // each subject that it shows apart.
            let firsts = if first_only { 1 } else { usize::MAX };
            let mut heads = 0;
            for (at, i) in hit.enumerate() {
                let align = &pq.aligns[i];
                let run = pq.subject_of(i);
                let own = own_of(run);
                let index = u32::try_from(i).unwrap_or(u32::MAX);
                if described && at < firsts && (may_list || own.is_some()) {
                    let listed = (may_list && pq.lists_description(i)).then_some(index);
                    let found = lists.of_run(run);
                    pq.join_list(&mut found.description, listed, ListReads::Table)?;
                    if let Some(own) = own {
                        let list = pq.list_of(listed, ListReads::Table).map_err(read_stop)?;
                        let id = align.seq_id(1).map_err(super::archive::stop_error)?;
                        let ids = (id, pq.run_ids[run as usize]);
                        found.join_own(own.description(&list, ids))?;
                        // One of the hit: `lines_of_others` refuses two.
                        found.described_as = own.title_of(q, run).cloned();
                    }
                }
                if headed && heads < firsts {
                    if pq.never_converted(i).is_some() {
                        break;
                    }
                    // A subject that no Bioseq holds has no handle to head (`display_starts`).
                    let source = &sources[pq.runs[run as usize] as usize];
                    let heads_none = matches!(source, SubjectSource::NoBioseq(_));
                    if !heads_none && skipped.binary_search(&i).is_err() {
                        heads += 1;
                        if may_list || own.is_some() {
                            let listed = may_list.then_some(index);
                            let found = lists.of_run(run);
                            pq.join_list(&mut found.heading, listed, ListReads::Scores)?;
                            if let Some(own) = own {
                                let list = pq.list_of(listed, ListReads::Scores);
                                found.join_own(own.heading(&list.map_err(read_stop)?))?;
                            }
                        }
                    }
                }
                if first_only && (!headed || heads > 0) {
                    break;
                }
            }
            Ok::<(), anyhow::Error>(())
        };
        let made;
        let order = match hit_reads.get(q).and_then(Option::as_ref) {
            Some(reads) => &reads.order,
            None => {
                made = HitOrder::of(pq, (sort, tblastx));
                &made
            }
        };
        if let HitOrder::Sorted(hits, _) = order {
            for (at, hit) in hits.iter().enumerate() {
                let printed = (
                    shows_heading && (every_hit || at < num_alignments),
                    shows_table && (every_hit || at < num_descriptions),
                );
                of_hit(&mut hit.iter().copied(), printed, true)?;
            }
        } else {
            let mut start = 0;
            while let Some(&s_idx) = pq.align_s_idx.get(start) {
                let count = pq.align_s_idx[start..]
                    .iter()
                    .take_while(|&&at| at == s_idx)
                    .count();
                let first = |rows: usize| sort.sorts() || every_hit || (s_idx as usize) < rows;
                let printed = (
                    shows_heading && first(num_alignments),
                    shows_table && first(pq.table_rows),
                );
                of_hit(&mut (start..start + count), printed, !sort.sorts())?;
                start += count;
            }
        }
        let mut kept = Vec::new();
        for mut found in lists.lists {
            if pq.lists_choose_lines(&mut found, (sources, shown), describe)? {
                kept.push(found);
            }
        }
        pq.set_hit_lists(kept);
    }
    Ok(())
}

/// The lists of a query's subjects as `plan_hit_lists` meets them: one entry a subject, whichever
/// hits show it.
#[derive(Default)]
struct SubjectLists {
    lists: Vec<HitLists>,
    /// The entry of each subject in `lists` (by its index in `runs`).
    entries: FxHashMap<u32, usize>,
}

impl SubjectLists {
    /// The entry of the subject `run`.
    fn of_run(&mut self, run: u32) -> &mut HitLists {
        let at = *self.entries.entry(run).or_insert_with(|| {
            self.lists.push(HitLists {
                run,
                own: LineBytes::ANY,
                heading: None,
                description: None,
                described_as: None,
            });
            self.lists.len() - 1
        });
        &mut self.lists[at]
    }
}

impl HitLists {
    /// Joins the bytes `of_part` that a part of the hit writes of the Bioseq's own lines, refused
    /// where a string of its list throws (`None`).
    fn join_own(&mut self, of_part: Option<LineBytes>) -> Result<()> {
        let of_part = of_part.ok_or_else(|| refused(LIST_THROWS))?;
        self.own = self.own.and(of_part);
        Ok(())
    }
}

impl PlannedQuery<'_> {
    /// The list of the Seq-align that `at` names, as `reads` reads it (none for `None`).
    fn list_of(
        &self,
        at: Option<u32>,
        reads: ListReads,
    ) -> std::result::Result<Vec<std::borrow::Cow<'_, [u8]>>, ReadStop> {
        match at {
            Some(at) => self.list_in(&self.aligns[at as usize], reads),
            None => Ok(Vec::new()),
        }
    }

    /// The list of the query's Seq-align `align`, as `reads` reads it.
    fn list_in<'a>(
        &self,
        align: &ReadAlign<'a>,
        reads: ListReads,
    ) -> std::result::Result<Vec<std::borrow::Cow<'a, [u8]>>, ReadStop> {
        if self.lists_in_scores.load(Ordering::Relaxed) {
            align.use_this_seq(reads)
        } else {
            Ok(align.ext_list())
        }
    }

    /// Takes the Seq-align `index` as the one whose list a part of the report reads of a subject
    /// (`slot`, `HitLists`; `None`: the part reads no list); refused where another hit's part, or
    /// another Seq-align that may start the hit, reads a different one.
    fn join_list(
        &self,
        slot: &mut Option<Option<u32>>,
        index: Option<u32>,
        reads: ListReads,
    ) -> Result<()> {
        let Some(taken) = *slot else {
            *slot = Some(index);
            return Ok(());
        };
        if taken == index
            || self.list_of(taken, reads).map_err(read_stop)?
                == self.list_of(index, reads).map_err(read_stop)?
        {
            return Ok(());
        }
        Err(refused(LISTS_DIFFER))
    }

    /// Whether the description line of a hit that the Seq-align `i` starts reads its "use this
    /// seqid" list: its scores give an `hspNum`.
    fn lists_description(&self, i: usize) -> bool {
        self.aligns[i].gives_hsp_num()
    }

    /// Whether the lists `found` of a subject (its record as its hit's description line shows it:
    /// `described`), or the title that its description line takes from another Bioseq, can change
    /// what the report writes, with the title of a database sequence's line (`describe`, of
    /// `plan_hit_lists`): refused where LOSAT does not write it.
    fn lists_choose_lines(
        &self,
        found: &mut HitLists,
        (sources, shown): (&[SubjectSource], &[SourceShown]),
        describe: &dyn Fn(usize, &mut ParsedSubject) -> Result<()>,
    ) -> Result<bool> {
        let source = self.runs[found.run as usize] as usize;
        let LineBytes { unlisted, listed } = found.own;
        if !unlisted && !listed {
            return Err(refused(UNREAD_DEFLINES));
        }
        let heading = self
            .list_of(found.heading.flatten(), ListReads::Scores)
            .map_err(read_stop)?;
        let description = self
            .list_of(found.description.flatten(), ListReads::Table)
            .map_err(read_stop)?;
        if heading.is_empty() && description.is_empty() {
            return Ok(found.described_as.is_some());
        }
        let differ = !heading.is_empty() && !description.is_empty() && heading != description;
        if let SubjectSource::Database { .. } = sources[source] {
            let run = found.run as usize;
            let Some(subject) = run_parsed(&shown[source], self.run_ids[run]) else {
                let oid = shown[source].oid.expect("a database subject");
                return refuse_ordinal_lists(oid, &heading, &description).map(|()| false);
            };
            if subject.empty_handle() {
                return Ok(false);
            }
            let subject = self.described(run, subject, shown);
            if !subject.list_reads(&heading) || !subject.list_reads(&description) {
                return Err(refused(LIST_THROWS));
            }
            if !description.is_empty() && !differ {
                let mut listed = subject.under_hit_lists(&heading, &description);
                if !listed.describes_id_of(&subject) {
                    describe(source, &mut listed)?;
                    found.described_as = listed.described_as().cloned();
                }
            }
        } else if unlisted {
            // A Bioseq without lines of its own (`LineBytes::ANY`), or whose lines give its bytes
            // without the list, is written from its ids, whatever the list; the title of its
            // description line is that of the line that the list chose.
            (found.heading, found.description) = (None, None);
            return Ok(found.described_as.is_some());
        }
        if differ {
            return Err(refused(LISTS_DIFFER));
        }
        Ok(true)
    }

    /// Keeps the hits' lists (`plan_hit_lists`) by run (one entry a run).
    fn set_hit_lists(&self, mut lists: Vec<HitLists>) {
        lists.sort_unstable_by_key(|list| list.run);
        debug_assert!(lists.windows(2).all(|pair| pair[0].run != pair[1].run));
        // A second validation (a query's table ends the object) finds the same lists.
        let _ = self.hit_lists.set(lists);
    }

    /// The subject `parsed` of the run `run` under its hits' lists (`plan_hit_lists`; before
    /// that, and for a hit without a list, as it is).
    fn under_lists(&self, run: usize, parsed: Arc<ParsedSubject>) -> Arc<ParsedSubject> {
        let Some(lists) = self.hit_lists.get().filter(|lists| !lists.is_empty()) else {
            return parsed;
        };
        let Ok(at) = lists.binary_search_by_key(&run, |list| list.run as usize) else {
            return parsed;
        };
        // Read once by the plan.
        let read = |at: Option<Option<u32>>, reads| {
            (self.list_of(at.flatten(), reads)).unwrap_or_default()
        };
        let mut listed = parsed.under_hit_lists(
            &read(lists[at].heading, ListReads::Scores),
            &read(lists[at].description, ListReads::Table),
        );
        if let Some(record) = &lists[at].described_as {
            listed.set_described_as(Arc::clone(record));
        }
        Arc::new(listed)
    }
}

/// The description lines that show the title of another Bioseq of the request than their hit's
/// (`lines_of_others`).
#[derive(Default)]
struct LinesOfOthers<'r> {
    /// The subjects (by index of `sources`) without definition lines of their own, each with that
    /// Bioseq: a subject has one, as the scope keeps what its display id found.
    by_source: Vec<(usize, LineBioseq<'r>)>,
    /// The hits of the subjects with definition lines of their own: the query, the run (an index
    /// of its `runs`), in that order, the subject and that Bioseq. The hit's "use this seqid" list
    /// can choose the line, so two hits of one subject can show two titles.
    by_hit: Vec<(usize, u32, usize, LineBioseq<'r>)>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
/// The subjects and hits whose description lines, where the description table prints them
/// (`described_runs`, `table`), show the title of another Bioseq of the request than their own,
/// with that Bioseq (`ScopeBioseqs::line_shows`): one of a Bioseq without definition lines, else
/// one of each hit, whose first Seq-align chooses the line (`lines_of_hits`). In a run with a
/// database, whose sequences' lines `describing_query` reads, one pass over the sources where none
/// is a query Bioseq.
fn lines_of_others<'r>(
    planned: &[PlannedQuery<'_>],
    sources: &[SubjectSource],
    scope: &ScopeBioseqs<'_, 'r>,
    table: (ReportSort, bool, usize),
) -> Result<LinesOfOthers<'r>> {
    let of_request = |source: &SubjectSource| {
        matches!(source, SubjectSource::Bioseq(_) | SubjectSource::Query(_))
    };
    let mut others = LinesOfOthers::default();
    if !sources.iter().any(of_request) {
        return Ok(others);
    }
    // Of each source asked, whether it has definition lines of its own.
    let mut asked: Vec<Option<bool>> = vec![None; sources.len()];
    for (q, pq) in planned.iter().enumerate() {
        let mut lined = false;
        for run in described_runs(pq, &HitOrder::of(pq, (table.0, table.1)), table.2) {
            let at = pq.runs[run] as usize;
            if let Some(has_lines) = asked[at] {
                lined |= has_lines;
                continue;
            }
            let has_lines = scope.deflines_field(&sources[at]).is_some();
            asked[at] = Some(has_lines);
            lined |= has_lines;
            if has_lines {
                continue;
            }
            let line = scope.line_shows(&sources[at], pq.run_ids[run], None);
            if let Some(line) = line.map_err(|what| refused(&what))? {
                others.by_source.push((at, line));
            }
        }
        if lined {
            lines_of_hits((q, pq), sources, scope, table, &mut others)?;
        }
    }
    Ok(others)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 459-498
/// Adds to `others` the hits of the query `q` (`pq`) whose subject has definition lines of its own
/// and whose description line shows another Bioseq's title (`lines_of_others`): the line is the
/// one of the hit's first Seq-align. Refused where the sort's order is not known here and the
/// Seq-aligns that may come first give two answers.
fn lines_of_hits<'r>(
    (q, pq): (usize, &PlannedQuery<'_>),
    sources: &[SubjectSource],
    scope: &ScopeBioseqs<'_, 'r>,
    table: (ReportSort, bool, usize),
    others: &mut LinesOfOthers<'r>,
) -> Result<()> {
    let mut found: BTreeMap<u32, Option<LineBioseq<'r>>> = BTreeMap::new();
    for i in described_aligns(pq, table) {
        let run = pq.subject_of(i);
        let source = &sources[pq.runs[run as usize] as usize];
        if scope.deflines_field(source).is_none() {
            continue;
        }
        let align = &pq.aligns[i];
        let id = align.seq_id(1).map_err(super::archive::stop_error)?;
        let line = scope.line_shows(source, id, Some(align));
        let line = line.map_err(|what| refused(&what))?;
        let place = |line: Option<LineBioseq<'_>>| line.map(|(found, _)| found.place());
        match found.entry(run) {
            Entry::Vacant(slot) => {
                slot.insert(line);
            }
            Entry::Occupied(slot) if place(*slot.get()) == place(line) => {}
            Entry::Occupied(_) => return Err(refused(LISTS_DIFFER)),
        }
    }
    for (run, line) in found {
        let Some(line) = line else { continue };
        others
            .by_hit
            .push((q, run, pq.runs[run as usize] as usize, line));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1567
/// The lookups of subjects that the report of each query makes (`Subjects::titles_of_others`): the
/// description lines' where the table runs (`table`), then those of the Seq-aligns of the first
/// `num_alignments` hits; `None` where a sort's order is not known here (`HitOrder::Every`).
fn report_reads<'p>(
    planned: &'p [PlannedQuery<'_>],
    (sort, tblastx, num_descriptions): (ReportSort, bool, usize),
    num_alignments: usize,
) -> Option<Vec<ReportReads<'p>>> {
    let of_query = |pq: &'p PlannedQuery<'_>| {
        let id = |i: usize| pq.aligns[i].seq_id(1).ok();
        let (hits, lines) = if sort.sorts() {
            let lines = if pq.sorted_table { num_descriptions } else { 0 };
            match HitOrder::of(pq, (sort, tblastx)) {
                HitOrder::Sorted(hits, _) => (hits, lines),
                HitOrder::Runs | HitOrder::Every => return None,
            }
        } else {
            let mut from = 0;
            let hits = pq.align_s_idx.chunk_by(|one, next| one == next);
            let hits = hits.map(|hit| {
                from += hit.len();
                (from - hit.len()..from).collect()
            });
            (hits.collect(), pq.table_rows)
        };
        let line = |hit: &Vec<usize>| {
            let first = *hit.first()?;
            let list = match pq.lists_description(first) {
                true => pq.list_in(&pq.aligns[first], ListReads::Table).ok()?,
                false => Vec::new(),
            };
            Some((
                pq.runs[pq.subject_of(first) as usize] as usize,
                id(first)?,
                list,
            ))
        };
        Some(ReportReads {
            block: pq.block,
            lines: hits.iter().take(lines).filter_map(line).collect(),
            aligned: (hits.iter().take(num_alignments).flatten())
                .filter_map(|&i| id(i))
                .collect(),
        })
    };
    planned.iter().map(of_query).collect()
}

/// The Seq-aligns (indices of `aligns`) that give the description lines of the hits of `pq` that
/// the table prints (`described_runs`, `table`): the first of each hit, under a sort in its order
/// (every Seq-align where that is not known here, `sorted_hits`).
fn described_aligns(
    pq: &PlannedQuery<'_>,
    (sort, tblastx, count): (ReportSort, bool, usize),
) -> Vec<usize> {
    if !pq.sorted_table {
        let first = |run: usize| pq.align_s_idx.partition_point(|&at| (at as usize) < run);
        return (0..pq.hits.min(pq.table_rows)).map(first).collect();
    }
    match HitOrder::of(pq, (sort, tblastx)) {
        HitOrder::Sorted(groups, _) => (groups.iter().take(count))
            .filter_map(|group| group.first().copied())
            .collect(),
        HitOrder::Runs | HitOrder::Every => (0..pq.aligns.len()).collect(),
    }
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

/// The lookups of the report of the Seq-aligns `alignments` in the result sets `sets`, as the
/// object's scope makes them before the report ([`ScopeBioseqs::replay_subjects`]) after the
/// prefetch's: for each query the hits that the description table and the alignments show,
/// at most `descriptions` and `shown` of them, in the order `order` in which the report reads them,
/// a query-anchored one where `anchored`.
fn report_aligns<'p, 'a>(
    inputs: &ObjectInputs<'_>,
    (sets, alignments): (
        &'p [Range<usize>],
        &'p [crate::report::serial::asn_types::view::V<'a>],
    ),
    (descriptions, shown): (usize, usize),
    (order, anchored): (ReportOrder, bool),
) -> super::tabular::PrefetchAligns<'p, 'a> {
    super::tabular::PrefetchAligns {
        sets,
        alignments,
        held: &[],
        locations: true,
        rows: super::tabular::RowIds::Pairwise {
            descriptions,
            alignments: shown,
            order,
            anchored,
        },
        cut: inputs.hitlist,
        headers: None,
        kept: None,
        query_bioseqs: None,
        table: None,
        numbered: None,
    }
}

/// The searches whose report LOSAT refuses before it reads the object's queries.
fn refuse_unwritten_object(inputs: &ObjectInputs<'_>) -> Result<()> {
    let options = inputs.options;
    if !covered_program(options.program) {
        return Err(refused(UNCOVERED_PROGRAM));
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:276-282
    if inputs.database.is_none() && std::env::var_os("BL2SEQ_LEGACY").is_some() {
        return Err(refused(
            "-subject sequences and BL2SEQ_LEGACY set (NCBI BLAST+'s legacy bl2seq report, \
             which LOSAT's search programs refuse too)",
        ));
    }
    if super::search_program::program_type(options.program).blastn
        && inputs.formatter.word_threshold != 0
    {
        return Err(refused(
            "a blastn search with a word threshold, whose epilog line LOSAT's blastn report \
             does not write",
        ));
    }
    if options.program == EProgram::PsiBlast && matches!(inputs.iteration, Ok(None)) {
        return Err(refused(
            "a psiblast round number of 4294967295, which NCBI BLAST+ reads as no round",
        ));
    }
    Ok(())
}

/// The query of each block of the object as the report shows it (its `Query=` lines), by query
/// index: the entry that the block's own query id finds (`blocks`: by query index, in `lookups`),
/// else the request's query.
fn queries_of_blocks<'q, 'r>(
    queries: &'q [QueryEntry<'r>],
    blocks: &[usize],
    lookups: &'q QueryLookups<'r>,
) -> Vec<&'q QueryEntry<'r>> {
    let of_block = |q: usize| match blocks.get(q) {
        Some(&at) => lookups.entry(queries, at),
        None => &queries[q],
    };
    (0..queries.len()).map(of_block).collect()
}

/// The masks of the queries `masks` (`query_masks`) without their frames, as the rows of an
/// untranslated query read them.
fn masks_without_frames(masks: &[Vec<(i32, i32, i8)>]) -> Vec<Vec<(i32, i32)>> {
    let plain = |masks: &Vec<(i32, i32, i8)>| masks.iter().map(|mask| (mask.0, mask.1)).collect();
    masks.iter().map(plain).collect()
}

/// The view of a subject under its hit's lists (`listed`) as the report's lines read it: its title
/// where a query describes it (`query`), and the refusals of a subject without a list.
fn describe_listed(
    listed: &mut ParsedSubject,
    query: Option<Arc<ParsedSubject>>,
    (protein_subjects, taxdb_found): (bool, bool),
    oid: impl Fn() -> crate::seqdb::Oid,
) -> Result<()> {
    if let Some(record) = query {
        listed.set_described_as(record);
    }
    let load = HitLoad::Loaded;
    check_pairwise_parsed(listed, load, protein_subjects, taxdb_found, &oid, PROGRAM)?;
    match crate::algorithm::common::database::description_line_refusal(
        listed,
        load,
        protein_subjects,
    ) {
        Some(reason) => Err(crate::algorithm::common::database::parsed_refusal(
            oid(),
            &reason,
            PROGRAM,
        )),
        None => Ok(()),
    }
}

/// The statistics of the object's epilog (`CBlastAncillaryData`), from the archive's results.
fn object_ancillary(program: EProgram, request: &Request, results: &Results) -> Ancillary {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2187-2250
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:126-128
    let blocks = results.karlin_blocks();
    let stats = results.search_stats(&request.service);
    Ancillary::of_archive(
        blocks.ungapped,
        blocks.gapped,
        stats.effective_search_space,
        program == EProgram::PsiBlast,
        matches!(program, EProgram::PsiBlast | EProgram::DeltaBlast),
    )
}

/// The prefetch's part of the report: its first look-up, the texts of its loads and its warning.
fn post_prefetch(
    cell: &SinkCell<'_>,
    prefetched: bool,
    load_texts: &[u8],
    threw: bool,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
    // The prefetch's first look-up of a subject by its Seq-id builds the OID list of a
    // database whose constructor did not (`tabular`'s rule); its warning follows its loads.
    if prefetched {
        let result = cell.sink.borrow_mut().lookup(&mut Vec::new());
        cell.keep(result).map_err(|error| cell.error_of(error))?;
    }
    cell.post(load_texts);
    if threw {
        cell.post(&prefetch_warning_of(None));
    }
    Ok(())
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
    refuse_unwritten_object(inputs)?;
    let translated = Translated::of(options.program);
    let program_type = super::search_program::program_type(options.program);
    let nucleotide = program_type.blastn;
    let protein_subjects = !program_type.subject_nucleotide;
    let program = super::search_program::formatter_program(options.program);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-460
    let psi_task = options.program == EProgram::PsiBlast;
    // The epilog's matrix name is the options' when it is printed (`ObjectInputs::formatter`).
    let values = inputs.formatter;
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

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:168-181
    // blastn's matrix-only scoring (`m_DisableKAStats`): no description table, RMBlast's report.
    let matrix_only = nucleotide && values.reward == 0 && values.penalty == 0;

    let subject_bioseqs = request.subject.bioseqs();
    let read = (prefetch_limit.as_ref().ok())
        .and_then(|limit| PrefetchRead::of(*limit, sets, alignments, None, inputs.formats()));
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:617-656
    let view = ReportFormat::from_number(inputs.choice.number)
        .and_then(PairwiseView::of)
        .unwrap_or_default();
    let sort = view.report_sort(formatting.formatting.report_sort());
    let tblastx = translated == Some(Translated::Tblastx);
    // The order in which the report reads each query's Seq-aligns: of its lookups (the scope's
    // replay) and of the hits it reads (`ReadHits`).
    let order = ReportOrder {
        ungapped,
        sort,
        tblastx,
    };
    let counts = &formatting.counts;
    let descriptions = counts.num_descriptions * usize::from(!matrix_only);
    let shown = (descriptions, counts.num_alignments);
    let read_order = (order, view != PairwiseView::Pairwise);
    let aligns = report_aligns(inputs, (sets, alignments), shown, read_order);
    let queries = super::tabular::object_queries(
        inputs,
        &request.queries,
        &subject_bioseqs,
        PAIRWISE_FORMATS,
        Some((aligns, read.as_ref())),
    )?;
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let mut scope = ScopeBioseqs::of_object(inputs, &queries, &subject_bioseqs, sets, alignments);
    // The rows' lookups of the `-subject` Bioseqs read the object's scope.
    scope.replay_subjects(&aligns, read.as_ref(), None, PAIRWISE_FORMATS)?;
    let mut subjects = Subjects::default();
    let mut matching = MatchingRuns::default();

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 725-786
    // `BlastFormatter_PreFetchSequenceData` as the tabular driver reads it (`tabular`).
    // (No maps: the pairwise report refuses a Bioseq declaring 4294967295 letters,
    // `bioseq_reads_whole`.)
    let prefetch = read
        .map(|read| prefetch_object(read, sets, alignments, &mut subjects, inputs, &scope, None))
        .transpose()?
        .unwrap_or_default();
    let prefetched = prefetch.loaded;
    let prefetched_subjects = subjects.sources.len();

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
    let num_alignments = formatting.counts.num_alignments;
    let deferred = (&formatting.counts, sort, tblastx);
    // The hits that NCBI's report reads (its description table, then its alignments): without a
    // sort the first `shown` of each query, the later ones from `unread_from` on.
    let shown_hits = num_descriptions.max(num_alignments);
    let unread_from = if sort.sorts() { usize::MAX } else { shown_hits };
    'queries: for (q, set) in sets.iter().enumerate() {
        let sources_before = subjects.begin_query();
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
        // The query's Std-seg Seq-aligns that do not read or convert: without a sort (`std_reads`),
        // and under one (`failed`, for `sorted_conversions`).
        let mut std_reads = StdReads::default();
        let mut failed = SortFailures::default();
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1574
        // Under `-sorthits 3`, whether the `seq_` scores of a Seq-align do not read: the sort reads
        // those of the first Seq-align of each hit it compares (`sorted_conversions`).
        let mut sorted_unread_table = false;
        // With it, the `seq_` scores that it reads (`PlannedQuery::seq_scores`).
        let mut seq_table = Vec::new();
        let mut mask_check =
            MaskIdCheck::new(pairwise.masks.get(q).map(Vec::as_slice), !set.is_empty());
        // The hits that the report reads (and so loads), known before the lookups.
        let table_hits = if matrix_only { 0 } else { num_descriptions };
        let mut read_hits = ReadHits::of_query(
            &alignments[set.clone()],
            (ungapped && !set.is_empty(), formatting.html),
            (sort, prefetched),
            tblastx,
            (table_hits, formatting.counts.num_alignments),
        );
        if let Err(error) = read_hits.load_in_order(&mut subjects, (inputs, &scope)) {
            catch_up_tables!(0);
            return Err(error);
        }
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
                    if std_reads.unconverted.is_some()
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
            let row =
                match scope.row_query(query_id, None, &mut lookups, &scope_inputs, &mut subjects) {
                    Ok(row) => row,
                    Err(error) => {
                        catch_up_tables!(runs.len().saturating_sub(1));
                        return Err(error);
                    }
                };
            if !lookups.entry(&queries, row).found() {
                return Err(anyhow::anyhow!(
                    "LOSAT internal error in blast_formatter: a Seq-align's query id names a \
                     location that no place holds, another than its block's"
                ));
            }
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
            // (`table_end`): its error is the first of those, else the display's (`end_run`).
            if !same_hit && std_reads.unconverted.is_some() {
                catch_up_tables!(runs.len());
                std_reads.end_run(
                    (&aligns, &align_s_idx),
                    runs.len() - 1,
                    num_alignments,
                    tblastx,
                );
            }
            // NCBI's report looks up only the Seq-aligns that it reads (`ReadHits::index`).
            let place = (runs.len() - usize::from(same_hit), aligns.len());
            let in_hit = previous.filter(|_| same_hit).map(|(_, source)| source);
            let at = (place, in_hit);
            let source = match read_hits.index(at, &mut subjects, (inputs, &scope), id) {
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
                if let Some((last, _)) = previous {
                    matching.note_in_run(last, id);
                }
                runs.len() - 1
            } else {
                matching.note(id);
                runs.push(source_at);
                run_ids.push(id);
                runs_before += 1;
                runs.len() - 1
            };
            // A Seq-align of another Bioseq than its run's first Seq-align's (their ids match):
            // the hit is the run's, the HSP that Bioseq's (its letters, its row and, where a sort
            // puts it first, its description line), as the search's `-subject` records shown in
            // one hit (`db_subject::joins_in_hit`; NCBI BLAST+ 2.17.0 on an archive of the Bioseqs
            // `emb||LOCUSY` and `gb||LOCUSY`, review 1 S1 of line DBID s7wk). A database sequence
            // is one Bioseq per definition line that its ids find (`ParsedSubject::bioseq_line`;
            // rows `sh1_ids_one_hs2` and `sh1_ids_one_hs2_3`).
            let subject_id = if same_hit && runs[s_idx] != source_at {
                joined.note(s_idx, source_at, id, align_s_idx.len())
            } else {
                run_ids[s_idx]
            };
            let first_q = *first_query_id.get_or_insert(query_id);
            mask_check.visit(first_q, (query_id, id), subject_id);
            previous = Some((id, source));
            if align.variant() == "disc" {
                check_table_eager = true;
            }
            // The table processes a run after the Seq-ids of the first Seq-align of the next
            // are read (`x_InitDeflineTable`), whatever the run holds; a sort reads every
            // Seq-align's first.
            if table_steps && check_table_eager {
                catch_up_tables!(s_idx);
            }
            if align.variant() == "disc" {
                if !sort.sorts() && (!table_runs || s_idx >= num_descriptions) {
                    catch_up_tables!(s_idx);
                    return Err(disc_display_refusal());
                }
                has_disc = true;
            }
            // The description table's and the alignment display's reads of a Std-seg.
            if let Err(error) = plan_std_align(
                &align,
                (align_s_idx.len(), s_idx),
                (sort, view, tblastx),
                (num_descriptions, num_alignments),
                &mut std_reads,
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
        let id_matches = matching.take();
        let sort_inputs = SortInputs {
            aligns: &aligns,
            s_idxs: &align_s_idx,
            id_matches,
            failed: &failed,
            sort,
            tblastx,
        };
        // Whether the first Seq-align after the sort is `type global` (`front_global`; `None`
        // where the sort does not reach its end: the report then ends at the sort, before any
        // table or alignment).
        let front = front_global(sort_inputs, first_global);
        // With an `end`, the table processes every run before the alignment display reads one
        // (`validate_object_hits` reads none past it).
        if table_steps && (check_table_eager || std_reads.end.is_some()) {
            catch_up_tables!(runs.len());
        } else if has_disc {
            // Only under a sort (unsorted, the loop refuses one where the table does not run).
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
        if display_disc {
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
                    num_alignments,
                ),
            )? {
                SortedConversions::Stop(stop) => {
                    stopped = Some((q, super::archive::stop_error(stop), true));
                    break 'queries;
                }
                SortedConversions::Display {
                    at,
                    exception,
                    placeholders,
                } => {
                    std_reads.end = Some((at, exception));
                    std_reads.placeholders = placeholders;
                }
                SortedConversions::Never(placeholders) => std_reads.placeholders = placeholders,
            }
        }
        // Without a sort, the table processes the query's last run, with `unconverted`, now, as
        // each run before it in the loop.
        if std_reads.unconverted.is_some() {
            catch_up_tables!(runs.len());
            std_reads.end_run(
                (&aligns, &align_s_idx),
                runs.len() - 1,
                num_alignments,
                tblastx,
            );
        }
        let StdReads {
            end, placeholders, ..
        } = std_reads;
        let ended = end.is_some();
        let hits = runs.len();
        let (held_in_hits, refusal) =
            hits_of_one_subject((&runs, &joined), &subjects.sources, view, || {
                let shown = (prefetched, formatting.counts.num_alignments);
                displayed_hits((&runs, &subjects.sources), sort_inputs, shown)
            });
        let table_hits = num_descriptions * usize::from(sorted_table || table_steps);
        let described_hits = refusal.and_then(|()| {
            let (object, hits) = ((inputs, &scope), (&runs[..], &run_ids[..], &joined));
            let (shown, read) = ((table_hits, sources_before), &read_hits.titles);
            let titles = hit_titles(&mut subjects, object, hits, sort_inputs, shown, read)?;
            let reads = (&read_hits, table_runs, sort.sorts());
            refuse_registered_hits(&subjects, (&runs, &joined), reads, formatting, inputs)?;
            Ok(titles)
        });
        // As every error of the plan: the deferred tables before it first (NCBI's table of
        // this query and of the earlier ones comes before the rows).
        if held_in_hits || described_hits.is_err() {
            catch_up_tables!(runs.len());
        }
        let described_hits = described_hits?;
        let joined_aligns = joined.append_to(&mut runs, &mut run_ids);
        // A sort can put the Seq-aligns of two runs whose ids match in one hit: each Bioseq there
        // keeps its own row, as its load made it (`db_subject::rank_own_bioseq_in_hit`).
        let hits_by_runs =
            held_in_hits || !joined_aligns.is_empty() || (sort.sorts() && id_matches.shared);
        let pq = PlannedQuery {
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
            hits_by_runs,
            end: end.map(Box::new),
            unread_from,
            placeholders,
            query_id: first_query_id,
            run_ids,
            id_matches,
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
            described_hits,
            hit_lists: OnceLock::new(),
            may_list: AtomicBool::new(false),
            lists_in_scores: AtomicBool::new(false),
        };
        planned.push(pq);
        // NCBI's display throws in this query's report: no later query's is made.
        if ended {
            break 'queries;
        }
    }
    // The sequences of the rows by their Bioseqs, once every subject of the object is known (a
    // deferred stop below only drops whole queries).
    identify_row_sequences(&mut planned, &queries, &lookups, &subjects, &scope);
    let block_queries = queries_of_blocks(&queries, &blocks, &lookups);

    // The values of each source as the writers show them, checked as the search programs check
    // the subjects that their reports show, and pre-pass validation of all HSPs, Bioseq/database
    // letter reads, and query-anchored abort conditions before writing the object's first byte.
    // On an error while any query's `table_end` was deferred, replay `table_end` in NCBI's order:
    // if an earlier query's description table stops first, truncate to it and validate once more.
    let db = inputs.database.map(|(_, db)| db);
    let taxdb_found = db.is_some_and(|db| inputs.taxdb.found(db));
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:90, 224
    let html = formatting.html;
    let links = crate::blastinput::app::html_links_of(
        html,
        None,
        program_type.subject_nucleotide,
        inputs.database.map(|(name, _)| name),
        &[inputs.choice.number],
    )?;
    let display = (num_alignments, view, html);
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
        hit_reads,
        load_texts,
        query_masks,
        plain_masks,
        rows,
        rows_nucleotide,
        (other_rows, unread_rows, display_skips),
    ) = loop {
        let validated = (|| -> Result<_> {
            let (shown, own_lines, hit_reads) = shown_sources(
                &mut planned,
                &mut subjects,
                &scope,
                inputs,
                (db, protein_subjects, taxdb_found, formatting.show_gis),
                table,
                (display, psi_task, links.as_ref()),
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
            let query_masks = query_masks(&queries, pairwise.masks, &planned)?;
            let plain_masks = masks_without_frames(&query_masks);
            // The writer of the object's HSPs; the prolog, the epilog, the genetic codes and the
            // Std-seg conversion stay the program's (`translated`).
            let (rows, rows_nucleotide) =
                object_rows(&planned, &queries, translated, nucleotide, psi_task);
            let validated_rows = validate_object_hits(
                &planned,
                &queries,
                &lookups,
                &subject_bioseqs,
                &subjects.sources,
                &shown,
                &scope,
                inputs,
                db,
                &mut letters,
                &mut scratch,
                &codes,
                (view, psi_task),
                formatting.formatting.report_sort(),
                [
                    num_descriptions,
                    num_alignments,
                    formatting.formatting.line_length(),
                ],
                nucleotide,
                rows_nucleotide,
                rows,
                ungapped,
                matrix,
                stopped.as_ref().map_or(queries.len(), |(q, ..)| *q),
            )?;
            plan_hit_lists(
                &planned,
                (&subjects.sources, &shown, &own_lines),
                (table, display, &hit_reads),
                psi_task,
                &validated_rows.2.skipped,
                &|source, listed| {
                    let query = describing_query(listed, &scope, subjects.looked_at(source))?;
                    if query.is_none() && subjects.shares_display_id(listed) {
                        return Err(refused(LINE_FINDS_UNKNOWN));
                    }
                    if query.is_none() && subjects.display_id_elsewhere(source, listed) {
                        return Err(refused(DISPLAY_ELSEWHERE));
                    }
                    let oid = || shown[source].oid.expect("a database subject");
                    describe_listed(listed, query, (protein_subjects, taxdb_found), oid)
                },
            )?;
            Ok((
                shown,
                hit_reads,
                load_texts,
                query_masks,
                plain_masks,
                rows,
                rows_nucleotide,
                validated_rows,
            ))
        })();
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

    let mut config = object_config(
        formatting,
        program,
        (rows_nucleotide, matrix),
        (sort, view),
        links.as_ref(),
    );
    let counts = &formatting.counts;
    let write_end = stopped.as_ref().map_or(planned.len(), |(q, ..)| *q);
    let title_of = |query: &&QueryEntry<'_>| Arc::from(query.title.as_slice());
    let query_titles: Vec<Arc<[u8]>> = block_queries.iter().map(title_of).collect();
    let ancillary = object_ancillary(options.program, request, results);
    let (database, num_sequences, total_letters) =
        database_lines(db, options.db_filtering_algorithm_id, &subject_bioseqs)?;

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
    let load_throws = |source: &SubjectSource| source.load_throws().is_some();
    let shown_throws = subjects.sources.iter().any(load_throws);
    let ReportParts {
        mut blastn_report,
        blastn_queries,
        blastp_report,
        blastp_queries,
        mut tblastx_report,
        tblastx_queries,
        blastx_options,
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
    post_prefetch(&cell, prefetched, &load_texts, prefetch.threw)?;
    if psi_task && inputs.iteration.is_err() && !sets.is_empty() {
        return Err(super::archive::invalid_archive());
    }

    note_shown_subjects_read(
        (&planned[..write_end], hit_reads),
        table,
        display,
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
        pq.seq_align_ids(&q_run_parsed, &mut config.seq_align_ids);
        config.sorted_hits_stand = !pq.id_matches.regroup();
        let q_loads = shown_throws.then(|| thrown_loads(&q_run_parsed));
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

        config.unconverted = pq.end_exception();
        config.global = pq.global;
        config.table_query_length = table_query_length(pq, (sort, tblastx), &queries, &lookups)?;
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
            written_hits(counts, sort.sorts() || psi_task, view, pq.hits),
            Some(&given),
            // The query-anchored views' entries are groups (`QueryArchiveSequences`).
            if view == PairwiseView::Pairwise {
                of_query(&unread_rows, q)
            } else {
                None
            },
            (
                &mut q_hits,
                &mut config.seq_scores,
                &mut config.row_ranges,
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
                (
                    &pq.self_runs,
                    &pq.hsp_queries,
                    of_query(&other_rows, q).map_or(&[][..], Vec::as_slice),
                ),
                (&queries, &lookups),
                &subject_bioseqs,
                &subjects.sources,
                pq,
                (&shown, &q_found),
                db,
                &query_masks,
                (view, rows),
                &codes,
                formatting.show_gis,
                of_query(&unread_rows, q).map_or(&[][..], |ends| ends.ends.as_slice()),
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
            q_loads.as_ref().unwrap_or(&loads),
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1881, 1950-1981
/// The loads of a query's subjects whose lookup throws on the id (`SubjectSource::load_throws`),
/// by run of `run_parsed` (the subjects of the query's runs, `run_values`), for `print_object`
/// where a subject of the object has one (decided once for the object by its sources: no other
/// source's loads throw, `tabular::load_given`; every other object's reports read its
/// `HitLoads::default`): the writers
/// end the run where the alignments load one (`x_pairwise_par::alignment_end`) or write NCBI's
/// skipped line in its place, as the search programs do where the prefetch fails (`AfterThrow`).
fn thrown_loads(run_parsed: &[Option<Arc<ParsedSubject>>]) -> HitLoads {
    HitLoads::of_throws(
        run_parsed
            .iter()
            .enumerate()
            .filter_map(|(run, parsed)| Some((run, parsed.as_deref()?.lookup_throws()?))),
    )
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
        table_query_length: None,
        seq_scores: Vec::new(),
        row_ranges: Vec::new(),
        strandless_query_rows: Vec::new(),
        unlettered_segments: Vec::new(),
        seq_align_ids: Vec::new(),
        sorted_hits_stand: false,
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
/// Notes the subject reads of the queries that the report writes (`written`), each query's hits
/// in the one order of its report (`HitOrder`: under `-sorthits` or `-sorthsps` one sort; `table`:
/// the sort, whether the program is TBLASTX, `-num_descriptions`): its description table, where it
/// runs (`table_rows`, `sorted_table`: not under matrix-only scoring nor where its first Seq-align
/// is `type global`), extracts the definition lines of the subject of each line it shows
/// (`described_runs`: each hit's first Seq-align's); its alignment display reads the subject of
/// each Seq-align of its first `-num_alignments` hits by the Seq-align's own subject (`shown_runs`,
/// `PlannedQuery::subject_of`: after the sort a hit can hold the Seq-aligns of two runs, and a
/// `-subject` Bioseq whose id matches its run's is its own subject), and extracts its definition
/// lines in the pairwise view (`view`, outfmt 0) at each Seq-align that tries a heading
/// (`x_pairwise_par::AlignmentDisplay`, the writer's rule: not at a Seq-align that the display
/// skips, `skips`, nor at one whose id `Match`es that of the one shown last;
/// at each shown one where the heading's title cannot be made or the `-html` registry's read
/// throws, `display_starts` of the source as the writers show it, `shown_sources`, of a
/// `protein` subject or not, `config`'s `html_registry_throws`), and under `-html` at each one of a
/// local subject id whose subject row it reaches, a skipped one or not (`local_rows_read`), but
/// in the merged view of outfmt 1 to 4 only under `-html` for a subject whose row in that view has
/// a local id (`merged_row_ids`: the id through which the view first reached the subject's Bioseq;
/// a self-hit that the view adds without `fPreserveRows`, TBLASTX's and BLASTX's of a minus query
/// frame with letters, has no row of its own), whose taxid its rows ask; else it loads the subject
/// alone (`sources` in the scope `scope`, `LoaderRun::note_subjects_read`). `made` has the queries'
/// models that `shown_lines` made of the same report, by query (none where it was not asked).
fn note_shown_subjects_read<'a>(
    (written, mut made): (&[PlannedQuery<'a>], Vec<Option<HitReads<'a>>>),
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
    let html_throws = config.html_registry_throws();
    for (q, pq) in written.iter().enumerate().filter(|(_, pq)| pq.hits > 0) {
        if loaders.reads_noted() {
            return;
        }
        // Every read below is of a source of the query's runs, and one that loads the subject alone
        // builds no class that one extracting its definition lines does not: where none of them
        // builds one, the order of the hits (a sort) decides nothing.
        let read = SubjectRead::Extracts(scope);
        if !pq
            .runs
            .iter()
            .any(|&at| sources[at as usize].builds_deflines(read))
        {
            continue;
        }
        let reads = made
            .get_mut(q)
            .and_then(Option::take)
            .unwrap_or_else(|| HitReads::of(pq, table, (num_alignments, view, html)));
        let order = &reads.order;
        // The ids that the display compares (`previousId`), as the writer does
        // (`SortReread::same_ids`): by the subjects where no sort and no run joins or parts them.
        let unsorted_ids = std::cell::OnceCell::new();
        let same_ids = |a: usize, b: usize| {
            if !pq.id_matches.regroup() {
                return pq.subject_of(a) == pq.subject_of(b);
            }
            let ids = match order {
                HitOrder::Sorted(_, ids) => ids,
                _ => unsorted_ids.get_or_init(|| pq.id_matches.sorted_ids(&pq.aligns)),
            };
            crate::report::pairwise::seq_align_ids_match(ids, a, b)
        };
        let starts = |subject: u32| {
            display_starts(pq, subject, (sources, shown_sources), protein, html_throws)
        };
        let skipped = of_query(&skips.skipped, q).map_or(&[][..], Vec::as_slice);
        let display = (skipped, same_ids, starts);
        let shown = shown_runs(pq, order, num_alignments, display);
        let extracts = |&(subject, heads): &(usize, bool)| {
            if reads.pairwise {
                heads
            } else {
                reads.extracts(subject)
            }
        };
        let source = |&(subject, _): &(usize, bool)| &sources[pq.runs[subject] as usize];
        loaders.note_subjects_read(
            shown
                .iter()
                .filter(|shown| extracts(shown))
                .map(source)
                .chain(
                    reads
                        .described
                        .iter()
                        .map(|&run| &sources[pq.runs[run] as usize]),
                ),
            SubjectRead::Extracts(scope),
        );
        loaders.note_subjects_read(
            shown.iter().filter(|shown| !extracts(shown)).map(source),
            SubjectRead::Loads,
        );
        if html && reads.pairwise {
            let before_subject = of_query(&skips.before_subject, q).map_or(&[][..], Vec::as_slice);
            loaders.note_subjects_read(
                local_rows_read(pq, &reads.aligned, before_subject)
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
/// of the hits whose alignments it shows (`aligned`, `HitReads::aligned`) whose own subject id is
/// local, as
/// `x_PrepareRowData` comes to its subject row, before that row's letters are read. So also at one
/// that the display then skips for a throw of its subject row, but not at one whose throw comes
/// first (`before_subject`: `DisplaySkips::before_subject` of the query), nor at one that is never
/// converted (`PlannedQuery::never_converted`).
fn local_rows_read(pq: &PlannedQuery<'_>, aligned: &[usize], before_subject: &[usize]) -> Vec<u32> {
    aligned
        .iter()
        .copied()
        .filter(|&i| {
            matches!(pq.aligns[i].seq_id(1), Ok(ParsedSeqId::Local(_)))
                && before_subject.binary_search(&i).is_err()
                && pq.never_converted(i).is_none()
        })
        .map(|i| pq.runs[pq.subject_of(i) as usize])
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// How many headings NCBI's display starts for the subject `subject` of `pq` (an index of `runs`;
/// `sources` and `shown`: the object's sources and as the writers show them, `SourceShown`;
/// `protein`: whether the subjects are protein; `html_throws`:
/// `PairwiseConfig::html_registry_throws`), for `note_shown_subjects_read`: none for one that no
/// Bioseq holds (`SubjectSource::NoBioseq`: no handle, no `previousId`); for a query Bioseq or
/// `-subject` Bioseq the writer's count (`report::pairwise::parsed_heading_starts`: one at each
/// Seq-align where its title cannot be made), under the "use this seqid" lists of its hits
/// (`PlannedQuery::under_lists`); a database sequence's read builds the class of the
/// definition lines at any read (`SubjectSource::builds_deflines`), so its count decides nothing
/// there: one, or one at each Seq-align where the `-html` registry's read throws, which only a
/// heading that shows a line makes.
fn display_starts(
    pq: &PlannedQuery<'_>,
    subject: u32,
    (sources, shown): (&[SubjectSource], &[SourceShown]),
    protein: bool,
    html_throws: bool,
) -> crate::report::x_pairwise_par::HeadingStarts {
    use crate::report::x_pairwise_par::HeadingStarts;
    let at = pq.runs[subject as usize] as usize;
    let parsed = (shown[at].parsed.clone()).map(|parsed| pq.under_lists(subject as usize, parsed));
    match (&sources[at], parsed.as_deref()) {
        (SubjectSource::NoBioseq(_), _) => HeadingStarts::Never,
        (SubjectSource::Bioseq(_) | SubjectSource::Query(_), Some(parsed)) => {
            crate::report::pairwise::parsed_heading_starts(parsed, protein, html_throws)
        }
        (_, Some(parsed)) if !parsed.heading_shown(true) => HeadingStarts::Once,
        _ if html_throws => HeadingStarts::EachAlignment,
        _ => HeadingStarts::Once,
    }
}

/// The reads of the subjects of a query's hits by its outfmt 0 to 4 report, the one model of the
/// hits whose definition lines NCBI's report extracts (`note_shown_subjects_read`, which notes
/// them, and `shown_lines`, which finds what it reads of them).
struct HitReads<'a> {
    /// The hits in the order of the report, by one sort of the query.
    order: HitOrder,
    /// The runs (indices of `runs`) of the description lines that the description table prints
    /// (`described_runs`; none where it does not run).
    described: Vec<usize>,
    /// The Seq-aligns (indices of `aligns`) of the hits whose alignments the display shows: the
    /// first `-num_alignments` (`shown_aligns`).
    aligned: Vec<usize>,
    /// Each run's row id in the merged view under `-html` (`merged_row_ids`); empty elsewhere.
    row_ids: Vec<Option<&'a ParsedSeqId>>,
    /// Whether the view is the pairwise view of outfmt 0, which heads the hits' alignments.
    pairwise: bool,
}

impl<'a> HitReads<'a> {
    /// The reads of `pq`'s report: `table` the sort, whether the program is TBLASTX and
    /// `-num_descriptions` (`described_runs`); `-num_alignments`, the view and `-html`.
    fn of(
        pq: &PlannedQuery<'a>,
        (sort, tblastx, num_descriptions): (ReportSort, bool, usize),
        (num_alignments, view, html): (usize, PairwiseView, bool),
    ) -> Self {
        let pairwise = view == PairwiseView::Pairwise;
        let order = HitOrder::of(pq, (sort, tblastx));
        let aligned = shown_aligns(pq, &order, num_alignments);
        HitReads {
            described: described_runs(pq, &order, num_descriptions),
            row_ids: if html && !pairwise {
                merged_row_ids(pq, (&aligned, tblastx))
            } else {
                Vec::new()
            },
            aligned,
            order,
            pairwise,
        }
    }

    /// Whether the alignment display extracts the definition lines of the hit of the shown run
    /// `run`: each one's in the pairwise view, in the merged view (`row_ids`, under `-html`) a
    /// hit's whose row has a local id; else it loads the subject alone.
    fn extracts(&self, run: usize) -> bool {
        self.pairwise || matches!(self.row_ids.get(run), Some(Some(ParsedSeqId::Local(_))))
    }
}

/// The parts of the outfmt 0 to 4 report of the queries `planned` that read the definition lines
/// of each of the object's `sources` sources (by subject index; `LinesRead`), of the one model
/// of the hits whose lines it extracts (`HitReads`, with `table` and `display` as there): the
/// pairwise view's heading of the subject of each Seq-align of a shown hit (the display heads the
/// hit with that of the first one which it does not skip, not known here), the merged view of one
/// whose row has a local id under `-html`, and the description line. Where the report prints any
/// heading or description line, they count as read of every subject where each hit counts as shown
/// (`every_hit`, a PSI-BLAST report: `refuse_shown_titles`) or the sort's order is not known here
/// (`HitOrder::Every`). With them the models, by query (`None` for one
/// without a hit).
fn shown_lines<'a>(
    planned: &[PlannedQuery<'a>],
    sources: usize,
    (table, display): ((ReportSort, bool, usize), (usize, PairwiseView, bool)),
    every_hit: bool,
) -> (Vec<LinesRead>, Vec<Option<HitReads<'a>>>) {
    let mut lines = vec![LinesRead::default(); sources];
    let mut hit_reads = Vec::with_capacity(planned.len());
    for pq in planned {
        if pq.hits == 0 {
            hit_reads.push(None);
            continue;
        }
        let reads = HitReads::of(pq, table, display);
        for &i in &reads.aligned {
            let run = pq.subject_of(i) as usize;
            let read = &mut lines[pq.runs[run] as usize];
            read.heading |= reads.pairwise;
            read.merged |= !reads.pairwise && reads.extracts(run);
        }
        for &run in &reads.described {
            lines[pq.runs[run] as usize].described = true;
        }
        if every_hit || matches!(reads.order, HitOrder::Every) {
            for &at in &pq.runs {
                let read = &mut lines[at as usize];
                read.heading |= reads.pairwise && display.0 > 0;
                read.described |= pq.shows_table();
            }
        }
        hit_reads.push(Some(reads));
    }
    (lines, hit_reads)
}

/// Whether an outfmt 0 to 4 report of the queries `planned` has a part that may read a subject's
/// definition lines (`display` as for `shown_lines`): the pairwise view's headings, a description
/// table, or the merged view's local row ids under `-html`, for which alone `lines`, those of
/// `shown_lines`, are asked. Where it has none, `shown_lines` gives no read of any source, and no
/// Bioseq is looked at for lines of its own. With a database sequence among the subjects
/// (`sources`) the merged view under `-html` counts as one that may, and `lines` is not asked:
/// `note_shown_subjects_read` then needs no model, or only those up to the first query that shows
/// one (after a prefetch that a lookup's throw ended: up to the read of every sequence that it may
/// have loaded), and few subjects, if any, are Bioseqs to look at.
fn reads_lines<'l>(
    planned: &[PlannedQuery<'_>],
    sources: &[SubjectSource],
    (_, view, html): (usize, PairwiseView, bool),
    lines: impl FnOnce() -> &'l [LinesRead],
) -> bool {
    view == PairwiseView::Pairwise
        || planned.iter().any(PlannedQuery::shows_table)
        || (html
            && (sources
                .iter()
                .any(|source| source.builds_deflines(SubjectRead::Loads))
                || lines().iter().any(|read| read.merged)))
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
/// sequence (`PlannedQuery::self_runs`), and the key of each Seq-align's query row
/// (`PlannedQuery::hsp_queries`).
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
            .rows
            .iter()
            .map(|&row| {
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
/// Bioseqs shown in a hit that are not its first Seq-align's (`PlannedQuery::runs` past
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
/// (`refusals`, `BioseqRecords::title_refusals`) among the hits whose title the report shows,
/// refused: NCBI makes a subject's title for its description line (`described_runs`, `table` as
/// there), but not where the line shows another Bioseq's (`shown`: `described_by_other`), and for
/// its alignment heading, which only outfmt 0 has (the first `headings` hits; 0 at outfmt 1 to
/// 4), a PSI-BLAST report's too. The walk is over the refused Bioseqs: none where LOSAT makes
/// every title. Line RG-F3 item WKF-L3, review 20 (cells `r20_n4` to `r20_n6`, NCBI BLAST+ 2.17.0
/// with its warning only where it makes the title).
fn refuse_shown_titles(
    planned: &[PlannedQuery<'_>],
    refusals: &[super::tabular::TitleRefusal],
    shown: &[SourceShown],
    table: (ReportSort, bool, usize),
    headings: usize,
) -> Result<()> {
    if refusals.is_empty() {
        return Ok(());
    }
    for pq in planned {
        let order = HitOrder::of(pq, (table.0, table.1));
        // Every subject of those hits: a skipped first alignment leaves the heading to the next.
        let mut headed: Vec<usize> = Vec::new();
        order.visit(pq, headings, |i, _| headed.push(pq.subject_of(i) as usize));
        let described = described_runs(pq, &order, table.2);
        if let Some((_, what)) = refusals
            .iter()
            .filter_map(|refusal| {
                let of = |runs: &[usize]| {
                    (runs.iter()).position(|&run| pq.runs[run] as usize == refusal.at)
                };
                let parsed = shown[refusal.at].parsed.as_ref();
                let own_line = !parsed.is_some_and(|parsed| parsed.described_by_other());
                let line = own_line.then(|| of(&described)).flatten();
                let first = [of(&headed), line].into_iter().flatten().min()?;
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
/// The refusals of the description lines that the tables print (`described_runs`; `table` as
/// there), each of the Bioseq that names its hit; checked once per unique subject source
/// (`shown`). A subject that no Bioseq holds (`sources`: `SubjectSource::NoBioseq`), which has no
/// OID or record to name, is `refuse_no_bioseq_lines`'.
fn refuse_description_lines(
    (planned, table): (&[PlannedQuery<'_>], (ReportSort, bool, usize)),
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
    let reported = |q: usize| planned[q].runs.clone();
    let described = |q: usize| -> Result<Vec<u32>> {
        let pq = &planned[q];
        let runs = described_runs(pq, &HitOrder::of(pq, (table.0, table.1)), table.2);
        Ok(runs.into_iter().map(|run| pq.runs[run]).collect())
    };
    match db {
        Some(db) => refuse_described_lines(
            planned.len(),
            reported,
            described,
            &source_parsed,
            |_| HitLoad::Loaded,
            |at| shown[at as usize].oid.unwrap_or_else(|| db.oid(0)),
            protein_subjects,
            PROGRAM,
        )?,
        None => refuse_described_records(
            planned.len(),
            reported,
            described,
            &source_parsed,
            protein_subjects,
            PROGRAM,
        )?,
    }
    Ok(())
}

/// The refusals of the description lines that hits have of their own (`described_hits`), as those
/// of the subjects' records (`source_shown`, `refuse_description_lines`).
fn refuse_described_hits(
    planned: &[PlannedQuery<'_>],
    shown: &[SourceShown],
    db: &crate::seqdb::SeqDb,
    (protein_subjects, taxdb_found): (bool, bool),
) -> Result<()> {
    use crate::algorithm::common::database::{description_line_refusal, parsed_refusal};
    for pq in planned {
        for hit in &pq.described_hits {
            let source = &shown[pq.runs[hit.subject] as usize];
            let Some(parsed) = &source.parsed else {
                continue;
            };
            let record = pq.described(hit.subject, Arc::clone(parsed), shown);
            let oid = || source.oid.unwrap_or_else(|| db.oid(0));
            check_pairwise_parsed(
                &record,
                HitLoad::Loaded,
                protein_subjects,
                taxdb_found,
                oid,
                PROGRAM,
            )?;
            if let Some(reason) =
                description_line_refusal(&record, HitLoad::Loaded, protein_subjects)
            {
                return Err(parsed_refusal(oid(), &reason, PROGRAM));
            }
        }
    }
    Ok(())
}

/// What NCBI BLAST+ has no defined result for (`Refusal::Undecided`) in the description line of
/// a subject that no Bioseq holds under `-show_gis` (`refuse_no_bioseq_lines`): one that neither
/// the request nor the database holds.
pub(super) const UNSET_GI: &str = "the -show_gis GI of the outfmt 0 to 4 description line of a \
     local or SRA subject Seq-id that neither the request nor the database holds, where NCBI \
     BLAST+ reads memory the archive does not decide";

/// [`UNSET_GI`] of a subject whose lookup in the database throws on the id
/// (`SubjectSource::load_throws`), which the database may hold.
pub(super) const UNSET_GI_THROWN: &str = "the -show_gis GI of the outfmt 0 to 4 description line \
     of a subject Seq-id whose lookup in the database throws on the id itself, where NCBI BLAST+ \
     reads memory the archive does not decide";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1577-1585
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:392-402
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1352-1357
/// The refusals of the outfmt 0 to 4 description lines of the subjects that no Bioseq holds
/// (`SubjectSource::NoBioseq`) where a description table prints them (`described_runs`; NCBI
/// makes the description info of those lines alone): under `-show_gis` NCBI writes the GI that
/// the info was allocated with, which an empty Bioseq handle never sets
/// (`ParsedSubject::description_gi_unset`; any number, a different one in each run:
/// `Refusal::Undecided`), and a description id longer than 65 bytes it pads without end
/// (`description_line_refusal`). Each names why no Bioseq holds the subject, as the tables'
/// refusal does (`tabular::failed_no_bioseq`). Without such a subject, one pass over the sources.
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
        if !pq
            .describable()
            .iter()
            .any(|at| refused_sources.contains_key(at))
        {
            continue;
        }
        let order = HitOrder::of(pq, (table.0, table.1));
        let described = described_runs(pq, &order, table.2);
        let refusal = described
            .iter()
            .map(|&run| pq.runs[run])
            .find_map(|at| Some((at, refused_sources.get(&at)?)));
        let Some((at, reason)) = refusal else {
            continue;
        };
        let throws = sources[at as usize].load_throws().is_some();
        return Err(match reason {
            None if throws => Refusal::Undecided(UNSET_GI_THROWN).into(),
            None => Refusal::Undecided(UNSET_GI).into(),
            Some(reason) if throws => refused(&format!(
                "a subject Seq-id whose lookup in the database throws on the id itself and that \
                 {reason}"
            )),
            Some(reason) => refused(&format!(
                "a local or SRA subject Seq-id that neither the request nor the database holds \
                 and that {reason}"
            )),
        });
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:685-690
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1081-1086
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1127
/// The subjects (indices of `runs`) of the hits of `pq` whose outfmt 0 to 4 description lines
/// the description table prints: its first `-num_descriptions` (`count`) hits where it runs
/// (`table_rows`), under `-sorthits` or `-sorthsps` those after the sort (`sorted_table`, in the
/// order `order`; every hit where the sort does not reach its end here). NCBI's table makes one
/// line of each hit (a stretch of Seq-aligns whose subject ids `Match`) and reads the subject of
/// its first Seq-align only: after the sort that may be another Bioseq than its run's
/// (`PlannedQuery::subject_of`), and a run that the sort puts behind another run's hit of the same
/// id is in no line of its own.
fn described_runs(pq: &PlannedQuery<'_>, order: &HitOrder, count: usize) -> Vec<usize> {
    if !pq.sorted_table {
        return (0..pq.hits.min(pq.table_rows)).collect();
    }
    let mut described = Vec::new();
    order.visit(pq, count, |i, first| {
        if first {
            described.push(pq.subject_of(i) as usize);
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
/// subject id (`PlannedQuery::subject_of`: its run's, or another Bioseq whose id
/// matches, `joined_aligns`), and extracts the definition lines of outfmt 0's heading
/// (`x_PrintDefLine`) only at a Seq-align that tries one (`x_pairwise_par::AlignmentDisplay`, the
/// writer's rule): not at one that its per-Seq-align `try` skips before the
/// heading (`skipped`, indices of `aligns` in order: `DisplaySkips::skipped`), which sets no
/// `previousId`, nor at one whose id `Match`es that of the one shown last (`same_ids`, of two
/// indices of `aligns`); `starts` by subject (`HeadingStarts`). So a hit whose Seq-aligns are all
/// skipped, or that continues the alignments before, reads its Bioseqs without a heading. A
/// subject that comes again right after itself without a heading is given once: its first read is
/// the same read.
fn shown_runs(
    pq: &PlannedQuery<'_>,
    order: &HitOrder,
    count: usize,
    (skipped, same_ids, starts): (
        &[usize],
        impl Fn(usize, usize) -> bool,
        impl Fn(u32) -> crate::report::x_pairwise_par::HeadingStarts,
    ),
) -> Vec<(usize, bool)> {
    let mut display = crate::report::x_pairwise_par::AlignmentDisplay::new();
    let mut last = crate::report::x_pairwise_par::LastStarts::new();
    let mut shown: Vec<(usize, bool)> = Vec::new();
    order.visit(pq, count, |i, _| {
        let subject = pq.subject_of(i);
        let head = skipped.binary_search(&i).is_err()
            && display.next(i, &same_ids, last.of(subject, || starts(subject)));
        let subject = subject as usize;
        if head || shown.last().is_none_or(|&(last, _)| last != subject) {
            shown.push((subject, head));
        }
    });
    shown
}

/// The hits of one planned query in the order in which its report reads them, each by the indices
/// of its Seq-aligns (`aligns`) in its order (`HitOrder::of`): the one order that its description
/// table (`described_runs`), its alignment display (`shown_runs`) and the merged view's
/// merge (`shown_aligns`) take their first hits of.
enum HitOrder {
    /// Without a sort: each run is a hit, its Seq-aligns in input order (`align_s_idx`, which is
    /// in run order).
    Runs,
    /// Under `-sorthits` or `-sorthsps`: the hits after the sort (`sorted_hits`), one of which can
    /// hold the Seq-aligns of two runs, and a run's Seq-aligns can be two hits; with the Seq-align
    /// ids by which the sort's hits were read (`IdMatches::sorted_ids`), which the display
    /// compares.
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
        sorted_hits(pq, (sort, tblastx))
            .map_or(Self::Every, |(groups, ids)| Self::Sorted(groups, ids))
    }

    /// Calls `f` with each Seq-align (index of `aligns`) of the first `count` hits of `pq`, in
    /// order, and whether it is its hit's first: the one whose subject the table reads (the
    /// display's headings: `shown_runs`).
    fn visit(&self, pq: &PlannedQuery<'_>, count: usize, mut f: impl FnMut(usize, bool)) {
        let runs = match self {
            Self::Sorted(groups, _) => {
                for group in groups.iter().take(count) {
                    for (at, &i) in group.iter().enumerate() {
                        f(i, at == 0);
                    }
                }
                return;
            }
            Self::Runs => count,
            Self::Every => usize::MAX,
        };
        let mut previous = None;
        for (i, &run) in pq.align_s_idx.iter().enumerate() {
            if run as usize >= runs {
                break;
            }
            f(i, previous != Some(run));
            previous = Some(run);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1087-1093
/// The length that the query covers of `-sorthits` are of (`PairwiseConfig::table_query_length`):
/// that of the sequence which NCBI's scope finds for the query id of the first
/// Seq-align after the sort, whose Bioseq can be another than the report's query (real archive
/// `w16/a101` of line RG-F3, review 20). `None` without those columns; refused where the
/// Seq-aligns' sequences differ in length and the sort's order is not known here.
fn table_query_length(
    pq: &PlannedQuery<'_>,
    (sort, tblastx): (ReportSort, bool),
    queries: &[QueryEntry<'_>],
    lookups: &QueryLookups<'_>,
) -> Result<Option<usize>> {
    if !sort.shows_columns() {
        return Ok(None);
    }
    let length_of = |row| usize::try_from(lookups.entry(queries, row).length).unwrap_or(0);
    let mut lengths = pq.rows.iter().map(|&row| length_of(row));
    let first = lengths.next();
    if lengths.all(|length| Some(length) == first) {
        return Ok(first);
    }
    let first = match HitOrder::of(pq, (sort, tblastx)) {
        HitOrder::Sorted(hits, _) => (hits.first().and_then(|hit| hit.first()))
            .and_then(|&first| pq.rows.get(first).copied()),
        HitOrder::Runs | HitOrder::Every => None,
    };
    let first = first.ok_or_else(|| {
        refused(
            "-sorthits of Seq-aligns whose query ids name sequences of different lengths, and \
             whose order after the sort is not known",
        )
    })?;
    Ok(Some(length_of(first)))
}

/// The hits of `pq` after its sort under `-sorthits` or `-sorthsps` (`sort`; whether the program
/// is TBLASTX), each the indices of its Seq-aligns (`aligns`) in the sort's order
/// (`QueryGroup::sorted_reads`), read again by their Seq-align ids as NCBI's table, alignments and
/// `PruneSeqalign` read the sorted set (`IdMatches::reread`, `x_pairwise_par::hit_continues`:
/// the Seq-aligns of two runs whose ids match that the sort puts next to each other are one hit,
/// and a run whose Seq-aligns the sort parts by another id's is two); `None` where the sort sorts
/// nothing or reads what does not read (the order of `sorted_unread_refusal`); with the ids by
/// which it read them.
fn sorted_hits(
    pq: &PlannedQuery<'_>,
    (sort, tblastx): (ReportSort, bool),
) -> Option<(Vec<Vec<usize>>, Vec<(u32, ParsedSeqId)>)> {
    let scores = sorted_table_scores(pq, (sort, tblastx)).ok()?;
    let ids = pq.id_matches.sorted_ids(&pq.aligns);
    match crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        &pq.align_s_idx,
        &scores,
        pq.id_matches.reread(&ids),
        sort,
        tblastx,
    )? {
        (groups, None) => Some((groups, ids)),
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1529
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2000-2072
/// The Seq-aligns (indices of `aligns`) of the first `count` hits of `pq` in the order in which
/// the merged view of outfmt 1 to 4 adds them to its merge (`CAlnMix::Add`): those of the hits in
/// the order `order` (under `-sorthits` or `-sorthsps` the sort's; every Seq-align in its order
/// where the sort does not reach its end here), each hit's in its order.
fn shown_aligns(pq: &PlannedQuery<'_>, order: &HitOrder, count: usize) -> Vec<usize> {
    let mut aligns = Vec::new();
    order.visit(pq, count, |i, _| aligns.push(i));
    aligns
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1268
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:214-245
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:178-196
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1191
/// The Seq-id of each run's row (by its index of `runs`) in the merged view of outfmt 1 to 4,
/// which the view's local test of a row reads (`CAlnVec::GetSeqId`; `None` for a run that has no
/// row of its own there or that the Seq-aligns `order` do not show): the id through which NCBI's
/// merge first reached the run's Bioseq, over the Seq-aligns in the order it adds them
/// (`shown_aligns`), each one's query row before its subject row. The merge gives each Bioseq the
/// id of the first handle by which it met it (`x_IdentifyAlnMixSeq`), the extra row of a sequence
/// aligned to itself copies that id, and the merged Dense-seg takes its rows' ids. A self-hit
/// (`PlannedQuery::self_runs`), whose Bioseq is the block query's, has that extra row only where
/// a shown Seq-align of it is added with `fPreserveRows` (`merge_adds_rows`); one added otherwise
/// (TBLASTX's, `tblastx`, and BLASTX's of a minus query frame with letters) puts its subject row on
/// the query's own row, and a self-hit with no other has no row of its own. Its row has the id by
/// which the first shown Seq-align names the query in its query row, not the id by which its own
/// Seq-align names the subject; a subject's other row is that of the first Seq-align whose query
/// row (`PlannedQuery::hsp_queries`) or subject row names its Bioseq.
fn merged_row_ids<'a>(
    pq: &PlannedQuery<'a>,
    (order, tblastx): (&[usize], bool),
) -> Vec<Option<&'a ParsedSeqId>> {
    let mut ids: Vec<Option<&'a ParsedSeqId>> = vec![None; pq.runs.len()];
    let is_self = |run: usize| pq.self_runs.get(run).copied().unwrap_or(false);
    // The self runs that a shown Seq-align added with `fPreserveRows` gives a row of their own.
    let mut own_row = vec![false; pq.runs.len()];
    for &i in order {
        let subject = pq.subject_of(i) as usize;
        if is_self(subject) && merge_adds_rows(&pq.aligns[i], tblastx) {
            own_row[subject] = true;
        }
    }
    let self_runs: Vec<usize> = (0..pq.runs.len()).filter(|&run| own_row[run]).collect();
    let mut reach = |run: usize, id: Option<&'a ParsedSeqId>| {
        if let Some(slot @ None) = ids.get_mut(run) {
            *slot = id;
        }
    };
    for &i in order {
        let query_id = pq.aligns[i].seq_id(0).ok();
        match pq.hsp_queries.get(i).copied().unwrap_or(SeqKey::Query) {
            SeqKey::Query => self_runs.iter().for_each(|&run| reach(run, query_id)),
            SeqKey::Subject(run) => reach(run as usize, query_id),
            SeqKey::Row(_) => {}
        }
        let subject = pq.subject_of(i) as usize;
        if !is_self(subject) || own_row[subject] {
            reach(subject, pq.aligns[i].seq_id(1).ok());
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1007
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1517-1530
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4278
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
/// How far the report reads the Std-seg Seq-aligns of one query. The description table reads the
/// ranges of both rows of each Std-seg Seq-align of a hit (`std_range_stops`), then converts each
/// to a Dense-seg (the alignment length of the hit's line), hit by hit among its first
/// `-num_descriptions` hits; without a sort when the Seq-id of the next hit's first Seq-align is
/// read, or after the query's last: the error of the hit's first range that does not read, else of
/// its first conversion that throws, ends the report after the query's preamble. A conversion past
/// the table is the alignment display's (`validate_object_hits`), which reads no range first.
/// Under `-sorthits` or `-sorthsps` the sort and the table read the hits in the sorted order:
/// `sorted_conversions` gives `end` and `placeholders`.
#[derive(Default)]
struct StdReads {
    /// The stop of the run that is being read, where the table reads it.
    unconverted: Option<Stop>,
    /// Whether that run's stop is a range's.
    range_failed: bool,
    /// Where the alignment display's first exception ends the report (`PlannedQuery::end`).
    end: Option<(usize, crate::ncbi_exception::NcbiException)>,
    /// The Seq-aligns that the report never converts (`PlannedQuery::placeholders`).
    placeholders: Placeholders,
}

impl StdReads {
    /// Ends the run `run`, the last of the query's Seq-aligns `reads` so far, whose stop the
    /// description table did not meet (`table_end`): only NCBI's alignment display reads its
    /// segments (`display_end`).
    fn end_run(
        &mut self,
        reads: (&[ReadAlign<'_>], &[u32]),
        run: usize,
        num_alignments: usize,
        tblastx: bool,
    ) {
        if self.end.is_none() {
            let placeholders = &mut self.placeholders;
            self.end = display_end(reads, run, num_alignments, tblastx, placeholders);
        }
        self.unconverted = None;
        self.range_failed = false;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/include/objtools/align_format/showdefline.hpp:80
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1527-1530
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
/// The reads of a Std-seg Seq-align `align` (the query's `at`-th, in its run `s_idx`) as
/// `print_object`'s plan meets it (`sort`, `view`, `tblastx`, `-num_descriptions`,
/// `-num_alignments`): under a sort, which reads every Seq-align, `sorted_std_reads` (into
/// `failed`, for `sorted_conversions`); else where the description table reads its run
/// (`table_reads`), the stops of its ranges (`std_range_stops`; the run's first only,
/// `range_failed`), then its conversion to a Dense-seg (a failure kept in `unconverted`); past
/// the table, the alignment display's conversion, whose first exception ends the report (`end`).
/// An error ends the report after the deferred tables before it (`catch_up_tables`).
fn plan_std_align(
    align: &ReadAlign<'_>,
    (at, s_idx): (usize, usize),
    (sort, view, tblastx): (ReportSort, PairwiseView, bool),
    (num_descriptions, num_alignments): (usize, usize),
    std_reads: &mut StdReads,
    failed: &mut SortFailures,
) -> Result<()> {
    if align.variant() != "std" {
        return Ok(());
    }
    if sort.sorts() {
        return sorted_std_reads(align, at, tblastx, failed);
    }
    let table_reads = s_idx < num_descriptions;
    if table_reads && !std_reads.range_failed {
        if let Some(stops) = std_range_stops(align)? {
            std_reads.unconverted = stops.into_iter().flatten().next();
            std_reads.range_failed = true;
        }
    }
    if std_reads.unconverted.is_none() && table_reads {
        let converted = align.dense_seg(tblastx);
        // The description table converts without TBLASTX's translation: a Seq-align that only
        // the translation fails is the alignment display's, as below (under a sort,
        // `sorted_conversions` reads its plain conversion).
        let display_only = converted.is_err() && tblastx && align.std_alignment_length().is_ok();
        match converted {
            Ok(_) => {}
            Err(ReadStop::Stop(Stop::Exception(exception))) if display_only => {
                if view != PairwiseView::Pairwise && s_idx < num_alignments {
                    return Err(refused(
                        "a query-anchored report (1 to 4) of a tblastx archive with a Std-seg \
                         Seq-align that converts to a Dense-seg only without tblastx's \
                         translation",
                    ));
                }
                if std_reads.end.is_none()
                    && s_idx < num_alignments
                    && !super::archive::is_serial_exception(&exception)
                {
                    std_reads.end = Some((at, exception));
                }
            }
            Err(_) if display_only => {}
            Err(ReadStop::Stop(stop)) => std_reads.unconverted = Some(stop),
            Err(ReadStop::Unsupported(what)) => return Err(refused(what)),
        }
    } else if std_reads.end.is_none() && std_reads.unconverted.is_none() && s_idx < num_alignments {
        // Past the description table, the alignment display converts each Seq-align as it
        // reaches it: the first that throws ends the report there, the later ones are never
        // converted. A stop of another kind is `validate_object_hits`'s.
        if let Err(ReadStop::Stop(Stop::Exception(exception))) = align.dense_seg(tblastx) {
            if !super::archive::is_serial_exception(&exception) {
                std_reads.end = Some((at, exception));
            }
        }
    }
    Ok(())
}

/// The parsed subject of a run (or of a Bioseq joined in a run's hit, `JoinedBioseqs`) of the
/// source `shown` whose first Seq-align's subject id is `id`: the source's, but for a source that
/// no Bioseq holds (`scope_finds_none`) whose parsed id is another text of `id` (`lcl|nowhere` of
/// `lcl|NOWHERE`, one `UnresolvedKey`), the subject of `id` alone: NCBI's description line and its
/// line in place of an alignment name each Seq-align's own id (showalign.cpp:1976-1981). A lookup
/// that throws on the source's id throws on every text of it (`gnl|PIG|ABC` of `gnl|PIG|abc`).
#[inline]
fn run_parsed(shown: &SourceShown, id: &ParsedSeqId) -> Option<Arc<ParsedSubject>> {
    match &shown.parsed {
        Some(parsed) if parsed.scope_finds_none() && !parsed.is_alignment_id(id) => {
            let own = match parsed.throws_on_id() {
                Some(exception) => super::tabular::thrown_subject(id, exception.clone()),
                None => ParsedSubject::no_bioseq(id.clone()),
            };
            Some(Arc::new(own.showing_gis(parsed.shows_gis())))
        }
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
/// and the alignments show, and at least one where hits exist, so that `-num_descriptions 0
/// -num_alignments 0` does not report "No hits found" (the runs are the writer's hits,
/// `refuse_writer_groups`); no alignment for the query-anchored views (`view`), whose writer
/// reads the Seq-aligns itself. Under a sort that leaves hits out of the alignments, the subjects
/// that the display shows are the query's `QueryEnds::shown` (`align_letters`).
fn written_hits(
    counts: &crate::blastinput::report_counts::ReportCounts,
    sorts: bool,
    view: PairwiseView,
    hits: usize,
) -> (usize, usize) {
    let (keep, align) = if sorts {
        (usize::MAX, usize::MAX)
    } else {
        let keep_hits = counts.num_descriptions.max(counts.num_alignments).max(1);
        (keep_hits.min(hits), counts.num_alignments.min(hits))
    };
    (
        keep,
        if view == PairwiseView::Pairwise {
            align
        } else {
            0
        },
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1561
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
/// What outfmt 0's writer reads of an HSP's letters (`build_query_hits`): NCBI sorts the query's
/// Seq-aligns (`-sorthits`, `-sorthsps`), then keeps the first `-num_alignments` hits of them
/// with all their HSPs (`PruneSeqalign`), and the display reads the letters of those alone; it
/// skips an HSP where a read of its rows' letters throws.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AlignLetters {
    /// The display shows the HSP: its rows' letters are decoded.
    Decoded,
    /// The display does not show the HSP (its hit is past `-num_alignments`, in the archive's
    /// order or the sort's): none of its letters is read.
    Unread,
    /// A read of its rows' letters throws (`LetterCache::display_end`): the HSP's skip line.
    Skipped,
}

/// `AlignLetters` of the HSP `i` (its index in `PlannedQuery::aligns`) of the subject `subject`
/// (`PlannedQuery::subject_of`) in the hit of rank `rank`, as the query's `QueryEnds` (`ends`)
/// gives it: skipped where it lists the HSP with an end, unread where a sort leaves the subject
/// out of the alignments (`QueryEnds::shown`), else decoded where its hit is below `align_end`
/// (`written_hits`).
fn align_letters(
    ends: Option<&QueryEnds>,
    i: usize,
    (subject, rank): (u32, u32),
    align_end: usize,
) -> AlignLetters {
    if let Some(ends) = ends {
        if ends.skips(i) {
            return AlignLetters::Skipped;
        }
        if ends
            .shown
            .as_ref()
            .is_some_and(|shown| !shown.contains(subject as usize))
        {
            return AlignLetters::Unread;
        }
    }
    if (rank as usize) < align_end {
        AlignLetters::Decoded
    } else {
        AlignLetters::Unread
    }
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
            crate::report::pairwise::FoundRecords::default(),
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
            crate::report::pairwise::FoundRecords::default(),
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
            crate::report::pairwise::FoundRecords::default(),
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
/// sources, and the Bioseqs `joined` shown in them, as `CAlnMix` makes one sequence per
/// Bioseq whichever hit shows it: NCBI BLAST+ 2.17.0 on a Bioseq shown in the hit of another whose
/// ids match and the first of a later hit shows its longer segment's row first, review 17 B1 of
/// line DBID), and the refusal of the query's report for `view` if two of the hits that its
/// alignments show (`displayed`, `displayed_hits`) hold one (`refuse_bioseq_in_hits`): `CAlnMix`
/// reads no other hit's Seq-aligns, and the subject of a hit that the report does not read is not
/// NCBI's (`Subjects::index_unread`).
/// A subject that no sequence holds (`SubjectSource::NoBioseq`) has no Bioseq of which NCBI makes
/// rows (its query-anchored display mixes only the Seq-aligns whose subject a sequence holds), so
/// it is not counted as held. Under a sort, the writer reads the hits again by their Seq-align ids
/// as NCBI does (`x_pairwise_par::hit_continues`), joining the hits of one id that the sort puts
/// next to each other, whichever Bioseq or source they show.
fn hits_of_one_subject(
    (runs, joined): (&[u32], &JoinedBioseqs<'_>),
    sources: &[SubjectSource],
    view: PairwiseView,
    displayed: impl FnOnce() -> Vec<bool>,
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
            .filter(|&(_, source)| held(source))
    };
    let held_in_hits = bioseq_in_hits(held_hits());
    if !held_in_hits || view == PairwiseView::Pairwise {
        return (held_in_hits, Ok(()));
    }
    let displayed = displayed();
    let apart_in_rows = bioseq_in_hits(held_hits().filter(|&(hit, _)| displayed[hit]));
    (held_in_hits, refuse_bioseq_in_hits(apart_in_rows))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1561
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1043
/// Whether each of a query's `runs` hits is among those that its alignments show: the first
/// `num_alignments` (`PruneSeqalign`, before `CDisplaySeqalign`), under a sort in its order
/// (`sorted_order`: a run in a hit that it shows). Every hit where the report ends at the sort,
/// or for `-subject` Bioseqs (`sources`) without the prefetch (`prefetched`), where NCBI's scope
/// gives an id the loaded Bioseq whose id it matches before its own, which LOSAT does not follow
/// (in/s7own.asn: `gb||LOCUSZ` finds `emb||LOCUSZ`), so the refusal stays as wide as it was.
fn displayed_hits(
    (runs, sources): (&[u32], &[SubjectSource]),
    inputs: SortInputs<'_, '_>,
    (prefetched, num_alignments): (bool, usize),
) -> Vec<bool> {
    let of_subject_set =
        |&source: &u32| matches!(sources.get(source as usize), Some(SubjectSource::Bioseq(_)));
    let all = !prefetched && runs.iter().any(of_subject_set);
    let runs = runs.len();
    if all {
        return vec![true; runs];
    }
    if !inputs.sort.sorts() {
        return (0..runs).map(|hit| hit < num_alignments).collect();
    }
    let Some(groups) = sorted_order(inputs) else {
        return vec![true; runs];
    };
    let mut displayed = vec![false; runs];
    for &align in groups.iter().take(num_alignments).flatten() {
        displayed[inputs.s_idxs[align] as usize] = true;
    }
    displayed
}

/// The refusals of a query's hits by the loads of their subjects: an id whose lookup throws and a
/// load that registers it (`Subjects::refuse_registered_later`), where the plan looked the hits up
/// in the order of the Seq-aligns, which may be another than that of NCBI's report. None where it
/// looked them up in NCBI's (`ReadHits::in_order`): each read then gave what NCBI's finds
/// (`ReadHits::thrown`). `runs` and `joined`: the sources of each hit; `read_hits`: the hits
/// that the report reads.
fn refuse_registered_hits(
    subjects: &Subjects<'_>,
    (runs, joined): (&[u32], &JoinedBioseqs<'_>),
    (read_hits, table_runs, sorted): (&ReadHits, bool, bool),
    formatting: &super::formatting::Formatting,
    inputs: &ObjectInputs<'_>,
) -> Result<()> {
    if read_hits.in_order {
        return Ok(());
    }
    // Without a sort, the hits that both the description table and the alignments read: none
    // under `-html`, where a throw in the table ends the report.
    let counts = &formatting.counts;
    let read = match (sorted, table_runs && !formatting.html) {
        (true, _) => runs.len(),
        (false, true) => counts.num_descriptions.min(counts.num_alignments),
        (false, false) => 0,
    };
    let hits = runs.iter().copied().enumerate().chain(joined.hit_sources());
    let read = hits.filter(|&(hit, _)| hit < read && hit < read_hits.unread_from);
    subjects.refuse_registered_later(read.map(|(_, at)| at as usize), sorted, inputs.formats())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
/// The hits of one query whose description line is another than their subject's record has it, by
/// their subject. NCBI's table makes the line of each of its first `shown` hits (0 where the query
/// has no table) of the Seq-align that starts it, by that Seq-align's own id: the id shown is of
/// the definition line that holds it, the title that of the Bioseq which a second lookup, by the
/// id shown, finds (`Subjects::hit_title`). `CShowBlastDefline` does so whichever id the Bioseq was
/// loaded by (NCBI BLAST+ 2.17.0 on the hits `pir|AB12|` and `lcl|AB12` of one sequence, line
/// RG-KB item 12i-d2). Without a sort a hit starts with the first Seq-align of its run in `runs`
/// (their first ids `run_ids`), under one with the first of each hit of the sorted Seq-aligns
/// (`sorted_order` of `inputs`; a sort that does not reach its end shows no line), of its run's
/// subject or of a Bioseq `joined`.
///
/// The lookups that the plan made at NCBI's moment are in `read` (`ReadHits::load_in_order`, by
/// Seq-align). The others come here, after every load of the query, where NCBI makes each before
/// the loads of the later hits: refused where the Bioseq found is one that only a later hit loads
/// (the sources from `sources_before` on are the query's own loads), or where the lookup loads one
/// that a later hit's id can `Match`. The hits are read only where one can have such a line
/// (`Subjects::describes_apart`).
fn hit_titles<'db>(
    subjects: &mut Subjects<'db>,
    (object, scope): (&ObjectInputs<'db>, &ScopeBioseqs<'_, '_>),
    (runs, run_ids, joined): (&[u32], &[&ParsedSeqId], &JoinedBioseqs<'_>),
    inputs: SortInputs<'_, '_>,
    (shown, sources_before): (usize, usize),
    read: &[(usize, HitTitle)],
) -> Result<Vec<DescribedHit>> {
    let sorts = inputs.sort.sorts();
    let subject_of = |i: usize| match joined.source_of(i) {
        Some((at, source)) => (runs.len() + at, source),
        None => (inputs.s_idxs[i] as usize, runs[inputs.s_idxs[i] as usize]),
    };
    let first_runs = if sorts {
        runs.len()
    } else {
        shown.min(runs.len())
    };
    let apart = shown > 0
        && (runs[..first_runs]
            .iter()
            .zip(run_ids)
            .any(|(&source, id)| subjects.describes_apart(source as usize, id))
            || sorts
                && inputs.id_matches.differ
                && inputs.aligns.iter().enumerate().any(|(i, align)| {
                    align
                        .seq_id(1)
                        .is_ok_and(|id| subjects.describes_apart(subject_of(i).1 as usize, id))
                }));
    if !apart {
        return Ok(Vec::new());
    }
    let firsts: Vec<usize> = if sorts {
        let hits = sorted_order(inputs).unwrap_or_default();
        let firsts = hits.iter().filter_map(|hit| hit.first().copied());
        firsts.take(shown).collect()
    } else {
        (0..inputs.s_idxs.len())
            .filter(|&i| i == 0 || inputs.s_idxs[i] != inputs.s_idxs[i - 1])
            .take(shown)
            .collect()
    };
    let elsewhere = || refused(DISPLAY_ELSEWHERE);
    let mut described: Vec<DescribedHit> = Vec::new();
    // The sources of the hits so far, and the line of each subject that starts one.
    let mut before: FxHashSet<u32> = FxHashSet::default();
    let mut lines: HashMap<usize, (&ParsedSeqId, TitleOf)> = HashMap::new();
    for i in firsts {
        // Each Seq-align's ids were read in the plan (one whose ids do not read ends the query).
        let Ok(id) = inputs.aligns[i].seq_id(1) else {
            continue;
        };
        let (subject, source) = subject_of(i);
        before.insert(source);
        let of = if !subjects.describes_apart(source as usize, id) {
            TitleOf::Own
        } else if let Ok(at) = read.binary_search_by_key(&i, |&(align, _)| align) {
            read[at].1.of
        } else {
            let title = subjects.hit_title(object, scope, source as usize, id)?;
            let later =
                |source: u32| source as usize >= sources_before && !before.contains(&source);
            let held_later = title
                .held
                .is_some_and(|held| later(u32::try_from(held).unwrap_or(u32::MAX)));
            let loads_a_later = title.loaded.as_ref().is_some_and(|display| {
                inputs.aligns.iter().enumerate().any(|(k, align)| {
                    later(subject_of(k).1)
                        && align
                            .seq_id(1)
                            .is_ok_and(|id| compare(id, display) == Sic::Yes)
                })
            });
            if held_later || loads_a_later {
                return Err(elsewhere());
            }
            title.of
        };
        // Two hits that one subject starts (a run that the sort parts) have one record.
        if let Some(line) = lines.insert(subject, (id, of)) {
            if line != (id, of) {
                return Err(elsewhere());
            }
            continue;
        }
        let title = match of {
            TitleOf::Own if !subjects.describes_by_own_id(source as usize, id) => {
                HitDescription::Title(DescribedTitle::Own)
            }
            TitleOf::Own => continue,
            TitleOf::Line(line) => HitDescription::Title(DescribedTitle::Line(line)),
            TitleOf::Subject(other) => HitDescription::Source(other, !subjects.nucleotide(other)),
            TitleOf::Query(query) => {
                HitDescription::Title(DescribedTitle::Of(query_record(scope, query)?))
            }
        };
        described.push(DescribedHit {
            subject,
            id: id.clone(),
            title,
        });
    }
    described.sort_unstable_by_key(|hit| hit.subject);
    Ok(described)
}

/// Whether one subject is in several of a query's hits: `hit_sources` gives (hit, source) pairs,
/// each hit's first Seq-align's (`PlannedQuery::runs`) and the Bioseqs shown in it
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
/// Refuses the reports in which one Bioseq in two of a query's displayed hits (ids of it that do
/// not match, other hits between them, or a Bioseq shown in the hit of another whose ids match and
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
/// (`x_pairwise_par::QueryGroup::description_subject`, `AlignmentDisplay`).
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
/// Refuses a query `pq` whose report would show its Seq-aligns in other hits than NCBI's, which
/// joins those of one subject id run (`CSeq_id::Match` of the Seq-aligns that follow each other:
/// `PlannedQuery::runs`, the plan's hit of each Seq-align `align_s_idx`): the writers join the
/// subjects whose hits follow each other by `db_subject::rank_joins_in_hit` of their parsed
/// Seq-ids (`QueryGroup::new`, `x_pairwise_par::shown_subjects`), here of each Seq-align's own
/// subject (`PlannedQuery::subject_of`, `PlannedQuery::subjects_parsed`). Past it the runs are
/// the writer's hits: the plan's counts, sorts and reads take a run as a hit.
fn refuse_writer_groups(pq: &PlannedQuery<'_>, shown: &[SourceShown]) -> Result<()> {
    let parsed: Vec<Option<Arc<ParsedSubject>>> = pq.subjects_parsed(shown).collect();
    let hits = crate::report::x_pairwise_par::shown_subjects(
        (0..pq.align_s_idx.len()).map(|i| pq.subject_of(i)),
        |previous, s_idx| rank_joins_in_hit(&parsed, previous as usize, s_idx as usize),
    );
    if hits != pq.align_s_idx {
        return Err(refused(
            "Seq-aligns whose subjects LOSAT's report would show in other hits than NCBI \
             BLAST+, which joins the Seq-aligns of matching subject ids that follow each other",
        ));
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
/// the first that converts decides (a Std-seg of rows without widths decides nothing). The
/// program's writer stays for TBLASTX and psiblast (`keep`). Rows of a translated subject whose
/// genetic code is 0 (a TBLASTN object under BLASTX, BLASTP or BLASTN) get TBLASTN's writer, whose
/// display of each HSP stops at that code (`untranslatable`).
/// Untranslated rows are nucleotide rows by their query (`nucleotide_rows`).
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
            pq.aligns.iter().find_map(|align| {
                let ds = align.dense_seg(false).ok()?;
                match ds.widths {
                    [1, 1] if ds.translated => None,
                    [1, 1] => Some((None, nucleotide_rows(&queries[q], nucleotide))),
                    [3, 1] => Some((Some(Translated::Blastx), false)),
                    [1, 3] => Some((Some(Translated::Tblastn), false)),
                    _ => None,
                }
            })
        })
        .unwrap_or((program, nucleotide))
}

/// Whether the untranslated rows of the query `query` are nucleotide rows, in an object of a
/// BLASTN report (`nucleotide`) or another program's. A BLASTN report's are, whatever its
/// Bioseq's molecule, so a minus-strand HSP of a query of the molecule `other` or `aa` is written
/// (rows `6i_bnfoth_*`, `6i_bnfaa_*`, `6i_bnfq0aa_*`). Another program's are where its Bioseq is no
/// protein (`QueryEntry::found_protein`, `CAlnMixSeq::m_IsAA`), but psiblast's PSSM query
/// (`pssm_other`) keeps BLASTP's rows, whose letters no display reads.
fn nucleotide_rows(query: &QueryEntry<'_>, nucleotide: bool) -> bool {
    nucleotide || (!query.found_protein() && !pssm_other(query))
}

/// Whether `query` is as psiblast's PSSM query of the molecule `other`: no protein to NCBI
/// (`QueryEntry::found_protein`) nor a nucleotide molecule, with protein letters, whose every read throws
/// (`SeqMap::reads_no_letter`). The one owner of what tells it from a query of the molecule `other`
/// with nucleotide letters: BLASTP's rows are its own (`nucleotide_rows`), and the refusal of its
/// failed merge names it (`Hsps::set_unreadable_program`; blast_formatter rows `psotherd10_1`,
/// `6i_tno1oth_1`).
fn pssm_other(query: &QueryEntry<'_>) -> bool {
    !query.found_protein()
        && !query.nucleotide()
        && query
            .bioseq()
            .is_some_and(|bioseq| SeqMap::of(bioseq).is_ok_and(|map| map.reads_no_letter()))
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
    let mut ranges = Vec::new();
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
            None,
            (
                &mut hits,
                &mut seq,
                &mut ranges,
                &mut strandless,
                &mut unlettered,
            ),
        )?;
        let given = crate::report::hit_sort::GivenScores {
            seq_scores: &seq,
            row_ranges: &ranges,
        };
        let loads: Vec<_> = pairwise_reads(pq, shown, (hits.as_slice(), given), reading, false)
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
/// checked (from the least `from` to the greatest `to` of the ranges read so far,
/// `DatabaseReads::read`), by subject source; `None` before its first. Each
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

/// The letters of the subject sources' database sequences that `validate_object_hits` has read,
/// so that the writer's reads of them do not fail: the one owner of those reads, for the rows of
/// an HSP and for those that a group's display reads (`LetterCache::display_end`).
struct DatabaseReads<'d> {
    db: Option<&'d crate::seqdb::SeqDb>,
    /// By subject source: the protein is read (whole, as the writers read it).
    proteins: Vec<bool>,
    nucleotides: CheckedExtents,
}

impl<'d> DatabaseReads<'d> {
    /// Nothing read yet of the database `db` for `sources` subject sources.
    fn new(db: Option<&'d crate::seqdb::SeqDb>, sources: usize) -> Self {
        DatabaseReads {
            db,
            proteins: vec![false; sources],
            nucleotides: CheckedExtents::new(sources),
        }
    }

    /// Reads the letters `from..=to` of the sequence `ordinal` of subject source `source`, as
    /// far as it goes, where they are not read yet.
    fn read(&mut self, source: usize, ordinal: u32, (from, to): (u64, u64)) -> Result<()> {
        let db_err = |error| crate::algorithm::common::database::database_error(error, PROGRAM);
        let Some(db) = self.db else {
            return Ok(());
        };
        if db.seqtype() == SeqType::Protein {
            if !self.proteins[source] {
                db.read_sequence(ordinal).map_err(db_err)?;
                self.proteins[source] = true;
            }
            return Ok(());
        }
        let read = self.nucleotides.get(source);
        if read.is_some_and(|(lo, hi)| lo <= from && to <= hi) {
            return Ok(());
        }
        let ambiguity = db
            .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
            .map_err(db_err)?;
        let length = ambiguity.length();
        let lo = usize::try_from(from).map_or(length, |from| from.min(length));
        let hi = usize::try_from(to).map_or(length, |to| to.saturating_add(1).min(length));
        if lo < hi {
            db.loader_iupac_range_with(ordinal, lo, hi, &ambiguity)
                .map_err(db_err)?;
        }
        let read = read.map_or((from, to), |(lo, hi)| (lo.min(from), hi.max(to)));
        self.nucleotides.set(source, read);
        Ok(())
    }
}

/// The query rows of the other molecule than the subjects' or the section's rows'
/// (`other_query_rows`) of each query that has any, by its index, in the queries' order: asked once, before the object's first byte
/// (`validate_object_hits`), and read by the writer (`of_query`). None in a report whose
/// queries and subjects are of one molecule.
type OtherRows = Vec<(usize, Vec<(SeqKey, bool)>)>;

/// Where the display of each query ends before the letters of an HSP or a group, by the query's
/// index, in the queries' order (`QueryEnds`). Asked once, before the object's first byte
/// (`validate_object_hits`). Empty where every Bioseq reads whole and no sort leaves hits out of
/// outfmt 0's alignments.
type DisplayEnds = Vec<(usize, QueryEnds)>;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3966
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1255-1283
/// The Seq-aligns (indices of `aligns`, in order) of each query (by its index in the plan; none
/// where it has none) that outfmt 0's per-Seq-align `try` skips before the heading, for
/// `note_shown_subjects_read`; only the pairwise view's are noted (`validate_object_hits`).
#[derive(Default)]
struct DisplaySkips {
    /// All of them (`PairwiseEdge::skips_pairwise_hsp`, the edges that the writer gives their
    /// HSPs): scores that only the display reads and that stop (`display_skips`), a row that it
    /// cannot translate (`untranslatable`, `read_aln_rows`) or whose letters' read throws
    /// (`DisplayEnds`). None of them sets `previousId` or extracts definition lines for a heading.
    skipped: Vec<(usize, Vec<usize>)>,
    /// Those whose throw comes before the display reaches the subject row (row 1): the scores'
    /// (`GetAlnScores`), or one of the query row's letters or of their translation. The others
    /// throw at the subject row, whose taxid `-html` asks first (`local_rows_read`).
    before_subject: Vec<(usize, Vec<usize>)>,
}

/// Where the display of one query ends before the letters of an HSP or a group (`DisplayEnds`).
#[derive(Debug, PartialEq, Eq)]
struct QueryEnds {
    /// outfmt 0's Seq-aligns (their indices in `PlannedQuery::aligns`, ascending), each with the
    /// end where a read of its rows' letters throws (`LetterCache::display_end`; each
    /// `GroupEnd::Prepare`), which the writer skips; or a query-anchored section's merged groups
    /// (their indices in `K_FRAME_CONVERSION`, ascending; each with its end), which write their
    /// heading alone or their lines before the one whose insertion's read throws
    /// (`QueryArchiveSequences::group_ends`).
    ends: Vec<(usize, GroupEnd)>,
    /// Under a sort that leaves some of the query's hits out of outfmt 0's alignments, the
    /// subjects that the alignments show (`displayed_set`): the writer reads no letter of an HSP
    /// of another (`align_letters`). `None` where no sort leaves hits out.
    shown: Option<SubjectBits>,
}

impl QueryEnds {
    /// Whether outfmt 0 skips the Seq-align `i` (its index in `PlannedQuery::aligns`), as a read
    /// of its rows' letters throws: it prints no alignment and heads no hit.
    fn skips(&self, i: usize) -> bool {
        self.ends.binary_search_by_key(&i, |&(at, _)| at).is_ok()
    }
}

/// A set of a query's subjects (their indices in `PlannedQuery::runs`), one bit each, in 64-bit
/// words (8 * ceil(subjects / 64) bytes), whatever it holds.
#[derive(Debug, PartialEq, Eq)]
struct SubjectBits(Box<[u64]>);

impl SubjectBits {
    /// The set of the subjects `members` of `len` subjects (none from `len` on).
    fn of(len: usize, members: impl IntoIterator<Item = usize>) -> Self {
        let mut words = vec![0u64; len.div_ceil(64)].into_boxed_slice();
        for at in members.into_iter().filter(|&at| at < len) {
            if let Some(word) = words.get_mut(at / 64) {
                *word |= 1u64 << (at % 64);
            }
        }
        Self(words)
    }

    fn contains(&self, at: usize) -> bool {
        self.0
            .get(at / 64)
            .is_some_and(|&word| word & (1u64 << (at % 64)) != 0)
    }
}

/// The entry of the query `q` in `by_query` (`OtherRows`, `DisplayEnds`, `DisplaySkips`; none where
/// it has none).
fn of_query<T>(by_query: &[(usize, T)], q: usize) -> Option<&T> {
    by_query
        .binary_search_by_key(&q, |&(at, _)| at)
        .ok()
        .map(|at| &by_query[at].1)
}

/// Validates every HSP, Bioseq/database letter read, and query-anchored abort condition before the
/// object's first output byte, dropping temporary buffers after each HSP/query so peak memory
/// does not scale with the whole object's alignment rows. Gives the query rows of the other
/// molecule of a query-anchored view's queries (`OtherRows`; none for the pairwise view) and the
/// HSPs that outfmt 0 skips, or the groups of a query-anchored section that write their heading
/// alone or their lines before one, as a read of their rows' letters throws (`DisplayEnds`,
/// `LetterCache::display_end`), and under a sort that leaves hits out of outfmt 0's alignments
/// the subjects that it shows (`QueryEnds::shown`, `displayed_set`): only the HSPs that the
/// display shows have their letters read here. Gives in the pairwise view also every Seq-align
/// that outfmt 0 skips before its heading (`DisplaySkips`; of those that the display does not
/// show, only the ones that it would skip without a read of their letters).
/// No query from `queries_end` on is checked: the plan's stop (`stopped`) ends the report at its
/// start, as NCBI's exception there ends the run before any read of its letters. In a
/// query-anchored view neither are the letters and the merge of the query whose alignment
/// display throws (`PlannedQuery::end`, the last planned), whose exception comes first.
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
    (view, psi_task): (PairwiseView, bool),
    report_sort: crate::report::hit_sort::ReportSort,
    [num_descriptions, num_alignments, line_length]: [usize; 3],
    nucleotide: bool,
    rows_nucleotide: bool,
    translated: Option<Translated>,
    ungapped: bool,
    matrix: ScoringMatrix,
    queries_end: usize,
) -> Result<(OtherRows, DisplayEnds, DisplaySkips)> {
    // The sequences that the rows of the HSPs whose letters are checked read (`checks`: the
    // alignments that outfmt 0 shows, `displayed`; every HSP of a query-anchored view) and the
    // block's queries of a query-anchored view, each read whole once, at its first such row
    // (`bioseq_reads_whole`; a query location's database sequence, `QueryEntry::letters`), by
    // `(kind, index)`: 0 a query (an index of `QueryLookups::entry`), 1 a `-subject` Bioseq;
    // `read_bioseqs[kind][index]` holds each one's result (no hash per HSP):
    // false where the read throws NCBI's exception or is LOSAT's refusal of a read past a
    // packed Seq-data's last byte, where the display's own reads decide (`LetterCache::
    // display_end`): outfmt 0's per-HSP `catch` skips the HSP where they throw, a query-anchored
    // section's group ends there, one that reads past the data is refused, and where none does
    // either the writer writes the letters that they read. LOSAT's refusal of the Bioseq itself
    // ends the run.
    let db_err = |error| crate::algorithm::common::database::database_error(error, PROGRAM);
    let mut read_bioseqs = [
        vec![None; lookups.entries(queries)],
        vec![None; subject_bioseqs.len()],
    ];
    let mut check_read = |key: (u8, usize)| -> Result<bool> {
        let read = &mut read_bioseqs[usize::from(key.0)][key.1];
        if let Some(whole) = *read {
            return Ok(whole);
        }
        *read = Some(true);
        let (bioseq, what) = match key {
            (0, at) => match lookups.entry(queries, at).letters(db) {
                Some(Ok(QueryLetters::Bioseq(bioseq))) => (bioseq, "a query Bioseq"),
                Some(Ok(QueryLetters::Database(_))) => return Ok(true),
                Some(Err(error)) => return Err(db_err(error)),
                // A location that no place holds ends the report at its block.
                None => return Ok(true),
            },
            (_, at) => (subject_bioseqs[at], "a -subject Bioseq"),
        };
        let whole = bioseq_reads_whole(bioseq, what)?;
        *read = Some(whole);
        Ok(whole)
    };
    // The HSPs that outfmt 0 skips and, under a sort that leaves hits out, the subjects whose HSPs
    // it shows, and the merged groups of the query-anchored sections whose display ends at a read
    // that throws (`DisplayEnds`).
    let mut unread_by_query: DisplayEnds = Vec::new();
    let mut skips_by_query = DisplaySkips::default();
    // The queries of a query-anchored view a Bioseq of whose section does not read whole, whose
    // groups are read as their display reads them (`LetterCache::display_end`,
    // `section_group_ends`).
    let mut unread_sections: Vec<bool> = vec![false; planned.len()];
    let mut database_reads = DatabaseReads::new(db, sources.len());
    let mut zero_len_queries: Vec<bool> = vec![false; planned.len()];
    // The table's values that the reads below find are the writer's (`build_query_hits`).
    let table_unused = RefCell::new(Vec::new());
    let table_unread = RefCell::new(Vec::new());
    let mut other_rows_by_query: OtherRows = Vec::new();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1561
    // The HSPs whose letters outfmt 0's display reads: those of the hits that `-num_alignments`
    // shows (by rank below `shown_end`), under a sort that leaves hits out those of the set that
    // the sort's order gives (`displayed_set`, with its hits built without letters, `sort_hits`).
    // Every HSP under a sort that leaves none out, of psiblast's reports and of the query-anchored
    // views, whose sections read their HSPs' letters as their groups' displays do
    // (`unread_sections`), is read. The same for each query: decided once.
    let sorts = view.report_sort(report_sort).sorts();
    let sort_leaves_out = view == PairwiseView::Pairwise && !psi_task && sorts;
    let shown_end = if view != PairwiseView::Pairwise || psi_task || sorts {
        usize::MAX
    } else {
        num_alignments
    };
    let sort_reading = view.reading(
        report_sort,
        crate::report::db_subject::Shown {
            descriptions: num_descriptions,
            alignments: num_alignments,
        },
    );
    let mut sort_hits = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());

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
        // The first read of a database sequence of the query's query-anchored section that fails:
        // the error of a section whose groups read every letter; in one of `unread_sections` the
        // groups' own reads decide (`section_group_ends` below).
        let mut database_unread = None;
        let mut unread = Vec::new();
        // Its Seq-aligns of `DisplaySkips::skipped` and of `DisplaySkips::before_subject`.
        let (mut skipped, mut before_subject) = (Vec::new(), Vec::new());
        table_unused.borrow_mut().clear();
        table_unread.borrow_mut().clear();
        // Whether only the alignment display reads a Seq-align's scores (`display_only`).
        let plan = PlannedReads {
            pq,
            sorts: report_sort.sorts(),
        };
        // Under a sort that leaves some of the query's hits out, the subjects whose HSPs the
        // display shows (`displayed_set`).
        let sorted = if sort_leaves_out && pq.hits > num_alignments {
            Some(displayed_set(
                pq,
                (queries, lookups, sources, shown, scope, inputs, codes),
                (letters, scratch),
                (nucleotide, rows_nucleotide),
                (translated, matrix),
                sort_reading,
                &mut sort_hits,
            )?)
        } else {
            None
        };
        for (i, ((align, &s_idx), &row)) in pq
            .aligns
            .iter()
            .zip(&pq.align_s_idx)
            .zip(&pq.rows)
            .enumerate()
        {
            // The Seq-aligns from the first that does not convert are never converted, or those
            // of `placeholders` (under a sort, or of a run past `-num_alignments`).
            if pq.never_converted(i).is_some() {
                pq.note_list(true);
                continue;
            }
            // The first Seq-align of a run that the deferred description table reads gives it
            // its scores (`table_end`): read with the table's, once (`table_unchecked`; with no
            // `end` or placeholder, none is skipped here).
            let table_first = pq.table_unchecked
                && (s_idx as usize) < num_descriptions
                && (i == 0 || pq.align_s_idx[i - 1] != s_idx);
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3100
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
            // Under a sort the table reads the scores of the Seq-align that the sort puts first
            // in its subject's (`PlannedQuery::sorted_table`, `build_query_hits`): any of them,
            // read here with the table's; one whose `seq_` scores do not read is noted, as
            // whether NCBI reads them is the sort's (`sorted_unread_refusal` below).
            let table_sink = (table_first || pq.sorted_table).then_some(TableSink {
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
            // The HSP's letters are its own subject's (`PlannedQuery::subject_of`); `s_idx` is
            // its hit.
            let subject = pq.subject_of(i);
            let source_at = pq.runs[subject as usize] as usize;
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
                    pq.note_list(true);
                    continue;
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
            // The query's Bioseq is read whole, then the subject's (`check_read`); where one does
            // not read whole, outfmt 0 reads the HSP's rows as its display does (`LetterCache::
            // display_end`): it skips the HSP where they throw (`DisplayEnds`), refuses one that
            // reads past a packed Seq-data, else writes it with the letters they read
            // (`RowSource::Map`), and a query-anchored view reads its section's groups as their
            // display does (`unread_sections`). The reads below read no letter of a skipped HSP,
            // nor of the query whose display throws first (`ended`); the rest of a skipped HSP is
            // read as the writer reads it (`hsp_core`, `pairwise_hit`). Nor is a letter of an HSP
            // whose alignment the display does not show read (`displayed`); under a sort, the
            // writer reads none of its letters either (`QueryEnds::shown`).
            let displayed = match &sorted {
                Some(set) => set.contains(subject as usize),
                None => (s_idx as usize) < shown_end,
            };
            let checks = reads_letters && displayed;
            let whole = !checks
                || (check_read((0, row))?
                    && match *source {
                        SubjectSource::Bioseq(at) => check_read((1, at))?,
                        SubjectSource::Query(at) => check_read((0, at))?,
                        _ => true,
                    });
            // The row whose letters' read throws in the pairwise view: the display skips the HSP.
            let mut unread_row = None;
            if !whole && view != PairwiseView::Pairwise {
                unread_sections[q] = true;
            } else if !whole {
                let denseg = crate::report::tabular_seqalign::pair_denseg(&ds);
                let mut buffers = MapBuffers::default();
                let aln = AlnMap::new_in(&denseg, &mut buffers).map_err(refused)?;
                let keys = row_keys((row, lookups.entry(queries, row)), source);
                // Without a line length each end is a read of `x_PrepareRowData`.
                if let Some(end @ GroupEnd::Prepare(row)) = letters.display_end(
                    &aln,
                    scope,
                    |at| keys.get(at).copied().flatten(),
                    // Read below where the HSP is not skipped.
                    |_, _| Ok(()),
                    None,
                    codes,
                )? {
                    unread.push((i, end));
                    unread_row = Some(row);
                }
            }
            // The HSP's subject is read where its rows are (a database's below).
            let mut reads_rows = checks && unread_row.is_none();
            match *source {
                _ if !reads_rows => {}
                // Read whole above.
                SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {}
                // Read for its scores alone above.
                SubjectSource::NoBioseq(_) => {}
                SubjectSource::Database { ordinal, .. } => {
                    if let Some(Err(error)) =
                        range.map(|range| database_reads.read(source_at, ordinal, range))
                    {
                        if view == PairwiseView::Pairwise {
                            return Err(error);
                        }
                        database_unread.get_or_insert(error);
                        reads_rows = false;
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
            // alone (every HSP that a writer reads is checked here, before the object's first
            // byte; `displayed_set`'s build without letters reads a sorted query's HSPs before).
            core.check_edit_script(&ds, (rows_nucleotide, translated), lengths)
                .map_err(table_err)?;
            // The display skips the HSP (`DisplaySkips`) where its letters' read throws
            // (`unread_row`), its scores stop there (`core.edge`), or its row cannot be
            // translated, as the writer's HSP of it (`build_query_hits`, `pairwise_hit`).
            let untranslated = untranslatable(ds.widths, codes);
            let mut skips = unread_row.is_some() || untranslated || core.edge.skips_pairwise_hsp();
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1281
            // Whether it does before it reaches the subject row: NCBI reads each row's definition
            // lines, then its letters, the query's first. Where the subject row throws, so that
            // `read_aln_rows` below is not asked, whether the query row translates is told by its
            // length. A gapped query row of a strand other than minus that runs from its high end
            // (`seqalign::high_end_row`) can start past the record's end and so be cut inside a
            // codon: `hsp_core` checks only the end of its last segment (row
            // `d63r5_d_pasts_nd0_html`; `d63r5_d_past_nd0_html` is told by `read_aln_rows`).
            let mut skips_first = core.edge.skips_pairwise_hsp()
                || unread_row == Some(0)
                || ((unread_row.is_some() || untranslated)
                    && core.aln.width(0) == 3
                    && translation_error(
                        &core.aln,
                        0,
                        lengths.map(|length| length as u64),
                        codes.display_for_widths(ds.widths),
                    )
                    .is_some());
            // A row that the display cannot translate is not read (`untranslatable`); nor are
            // the rows of a query-anchored view's HSP with a Bioseq that does not read whole,
            // whose letters its groups' displays read (`unread_sections`), as far as they read.
            if reads_rows
                && (whole || view == PairwiseView::Pairwise)
                && (core.aln.width(0) == 3 || core.aln.width(1) == 3)
                && !untranslated
            {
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
        // The block's query is one of its section's Bioseqs (read again, once, for a section
        // without hits below).
        if let Some(error) = database_unread {
            unread_sections[q] = unread_sections[q] || !check_read((0, pq.block))?;
            if !unread_sections[q] {
                return Err(error);
            }
        }
        if !table_unread.borrow().is_empty() {
            sorted_unread_refusal(
                pq,
                &table_unread.borrow(),
                report_sort,
                translated == Some(Translated::Tblastx),
                num_descriptions,
            )?;
        }
        if !unread.is_empty() || sorted.is_some() {
            unread_by_query.push((
                q,
                QueryEnds {
                    ends: unread,
                    shown: sorted,
                },
            ));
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
        // their display does (`unread_sections`; blast_formatter rows `psother_1`, `psothern_1`).
        for (q, pq) in planned
            .iter()
            .enumerate()
            .take(ended.unwrap_or(queries_end))
        {
            if !check_read((0, pq.block))? {
                unread_sections[q] = true;
            }
        }
        let mut q_hits: Vec<PairwiseHit> = Vec::new();
        // The `seq_` scores of `q_hits` and their rows' ranges as the Seq-aligns store them, which
        // the sorts read (`build_query_hits`), so that the sections modelled here are sorted as
        // the writer's (`PairwiseConfig::seq_scores`, `PairwiseConfig::row_ranges`).
        let mut q_seq = Vec::new();
        // The Seq-align ids by which the writer reads the hits of `q_hits` again after a sort
        // (`PairwiseConfig::seq_align_ids`), so that the sections modelled here join as its.
        let mut q_ids = Vec::new();
        let mut q_ranges = Vec::new();
        let mut q_strandless = Vec::new();
        let mut q_unlettered = Vec::new();
        let mut q_subject_titles: Vec<Arc<[u8]>> = Vec::new();
        let mut q_run_parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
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
            // A translated section with a database subject found of the other molecule, whose
            // merge NCBI may not finish (`refuse_anchored_aborts`): asked here too, so that a
            // section without a self-hit is checked before the object's first byte (line RG-KB
            // X7-3 PR-D review D7 MEDIUM-D: the writer refused it after the report's earlier
            // sections). Each subject's molecule is read as the check needs it: a section that
            // it skips fills no `q_found` (P4 of PR #2070).
            let found_other = db.is_some()
                && finds_other_molecule(translated, &pq.runs, sources, |at| {
                    sources[at as usize].found_protein(scope.subjects, scope.queries, db)
                });
            if !has_self_hit
                && !check_frees
                && other_rows.is_empty()
                && !found_other
                && !unread_sections[q]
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
                // A query-anchored view skips none (`DisplayEnds`).
                None,
                (
                    &mut q_hits,
                    &mut q_seq,
                    &mut q_ranges,
                    &mut q_strandless,
                    &mut q_unlettered,
                ),
            )?;
            pq.seq_align_ids(&q_run_parsed, &mut q_ids);
            let q_reread = pq.id_matches.reread(&q_ids);
            // The program that the refusal of the section's failed merge names (`Hsps::
            // set_unreadable_program`) where a query row of it is psiblast's PSSM query of the
            // molecule `other` (`pssm_other`: blast_formatter row `psotherd10_1`, where NCBI
            // crashes after its stream's first bytes): the program run, blast_formatter, as its
            // other refusals do, not the archive's program. One of the molecule `other` with
            // nucleotide letters is a nucleotide sequence in the refusal (row `6i_tno1oth_1`).
            let unreadable = other_rows
                .iter()
                .any(|&(key, protein)| {
                    let entry = match key {
                        SeqKey::Row(row) => lookups.entry(queries, row as usize),
                        _ => block_query,
                    };
                    !protein && pssm_other(entry)
                })
                .then_some(PROGRAM);
            let q_given = crate::report::hit_sort::GivenScores {
                seq_scores: &q_seq,
                row_ranges: &q_ranges,
            };
            section_found_proteins(
                &pq.runs,
                sources,
                (scope.subjects, scope.queries),
                db,
                &mut q_found,
            );
            // The molecules that the writer's section takes (`OfQuery::molecules`), for each check.
            let q_molecules = FoundMolecules {
                other_rows: &other_rows,
                unreadable,
                subjects: Some(&q_found),
            };
            refuse_anchored_aborts(
                view,
                report_sort,
                num_alignments,
                q,
                (&pq.self_runs, &pq.hsp_queries),
                (&q_hits, q_given, q_reread),
                &q_strandless,
                &q_subject_titles,
                &q_run_parsed,
                (translated, db.is_some()),
                (nucleotide, rows_nucleotide),
                usize::try_from(block_query.length).unwrap_or(0),
                check_frees,
                (has_self_hit, found_other),
                q_molecules,
            )?;
            let is_query = |s_idx: u32| pq.self_runs.get(s_idx as usize).copied().unwrap_or(false);
            let query_of = |hsp: usize| pq.hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query);
            let section_hsps = |group: &crate::report::x_pairwise_par::QueryGroup<'_>| {
                archive_hsps(
                    num_alignments,
                    group,
                    &q_run_parsed,
                    (translated, nucleotide, rows_nucleotide),
                    (is_query, query_of),
                    usize::try_from(block_query.length).unwrap_or(0),
                    &q_strandless,
                    q_molecules,
                )
            };
            if !other_rows.is_empty() {
                refuse_other_row_section(
                    view,
                    report_sort,
                    q,
                    (&q_hits, q_given, q_reread),
                    &q_subject_titles,
                    &q_run_parsed,
                    section_hsps,
                )?;
            }
            if unread_sections[q] {
                // The anchored views' display reads the insertions line by line
                // (`query_anchored::display_reads`); the others' read none.
                let anchored_lines =
                    matches!(view, PairwiseView::QueryAnchored { anchored: true, .. })
                        .then_some(line_length);
                // Each row's Bioseq of the request (`BioseqKey`, as `row_keys`): the block's
                // query, a query row of another sequence (`SeqKey::Row`), a subject's.
                let bioseq_of = |seq: SeqKey| match seq {
                    SeqKey::Query => block_query.bioseq_key(pq.block),
                    SeqKey::Row(at) => {
                        let at = at as usize;
                        lookups.entry(queries, at).bioseq_key(at)
                    }
                    SeqKey::Subject(s_idx) => pq
                        .runs
                        .get(s_idx as usize)
                        .and_then(|&at| BioseqKey::of_subject(&sources[at as usize])),
                };
                let groups = crate::report::pairwise::section_group_ends(
                    view,
                    report_sort,
                    q,
                    (&q_hits, q_given, q_reread),
                    &q_subject_titles,
                    &q_run_parsed,
                    section_hsps,
                    |aln| -> Result<Option<GroupEnd>> {
                        // The database sequence of a row, which its display reads as far as it
                        // goes (NCBI BLAST+ writes the group of a query that does not read whole
                        // without a read of the subject's letters: rows `psothercut_*`).
                        let database_of = |row: usize| match aln.seq_key(row) {
                            SeqKey::Subject(s_idx) => {
                                let at = *pq.runs.get(s_idx as usize)? as usize;
                                match sources[at] {
                                    SubjectSource::Database { ordinal, .. } => Some((at, ordinal)),
                                    _ => None,
                                }
                            }
                            SeqKey::Query | SeqKey::Row(_) => None,
                        };
                        // A group whose every row is a Bioseq that reads whole reads; else its
                        // display ends where a read throws, or reads every letter it shows, which
                        // the writer reads of the Bioseqs' maps (`HeldLetters`) and of the
                        // database, or is refused (`LetterCache::display_end`).
                        let mut whole = true;
                        for row in 0..aln.num_rows() {
                            whole = whole
                                && database_of(row).is_none()
                                && match bioseq_of(aln.seq_key(row)) {
                                    Some(BioseqKey::Query(at)) => check_read((0, at))?,
                                    Some(BioseqKey::Subject(at)) => check_read((1, at))?,
                                    None => true,
                                };
                        }
                        if whole {
                            return Ok(None);
                        }
                        letters.display_end(
                            aln,
                            scope,
                            |row| bioseq_of(aln.seq_key(row)),
                            |row, letters| match database_of(row) {
                                Some((at, ordinal)) => database_reads.read(at, ordinal, letters),
                                None => Ok(()),
                            },
                            anchored_lines,
                            codes,
                        )
                    },
                )?;
                if !groups.is_empty() {
                    unread_by_query.push((
                        q,
                        QueryEnds {
                            ends: groups,
                            shown: None,
                        },
                    ));
                }
            }
            q_hits.clear();
            if !other_rows.is_empty() {
                other_rows_by_query.push((q, other_rows));
            }
        }
    }
    Ok((other_rows_by_query, unread_by_query, skips_by_query))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1561
/// Under a sort that leaves some of the hits of the query `pq` out of outfmt 0's alignments, the
/// subjects whose HSPs the display shows (`displayed_subjects`): those of the first `-num_alignments`
/// hits in the sort's order (`reading`, `PruneSeqalign`), which reads the HSPs' scores alone
/// (`pairwise_reads` of the hits built without letters, as the writer's, in `hits`). Asked by
/// `validate_object_hits` (whose reads check the letters of those alone), outside its loop's
/// code: most runs never ask it.
#[inline(never)]
fn displayed_set<'r>(
    pq: &PlannedQuery<'_>,
    (queries, lookups, sources, shown, scope, inputs, codes): (
        &[QueryEntry<'r>],
        &QueryLookups<'r>,
        &[SubjectSource],
        &[SourceShown],
        &ScopeBioseqs<'_, 'r>,
        &ObjectInputs<'_>,
        &GeneticCodes,
    ),
    (letters, scratch): (&mut LetterCache<'r>, &mut HspScratch),
    (nucleotide, rows_nucleotide): (bool, bool),
    (translated, matrix): (Option<Translated>, ScoringMatrix),
    reading: crate::report::pairwise::PairwiseReading,
    (hits, seq, ranges, strandless, unlettered): &mut (
        Vec<PairwiseHit>,
        Vec<(u32, [f64; 2])>,
        Vec<(u32, crate::report::hit_sort::GivenRowRanges)>,
        Vec<u32>,
        Vec<(u32, u32, u32)>,
    ),
) -> Result<SubjectBits> {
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
        None,
        (hits, seq, ranges, strandless, unlettered),
    )?;
    let given = crate::report::hit_sort::GivenScores {
        seq_scores: seq,
        row_ranges: ranges,
    };
    let reads = pairwise_reads(
        pq,
        shown,
        (hits.as_slice(), given),
        reading,
        translated == Some(Translated::Tblastx),
    );
    Ok(displayed_subjects(pq.runs.len(), &reads))
}

/// The subjects (of `subjects`, by index in `PlannedQuery::runs`) of the hits that outfmt 0's
/// alignments show in the order `reads` (`PairwiseReads::aligned`).
fn displayed_subjects(
    subjects: usize,
    reads: &crate::report::db_subject::PairwiseReads,
) -> SubjectBits {
    SubjectBits::of(
        subjects,
        reads.hits[..reads.aligned].iter().flatten().copied(),
    )
}

/// What the pairwise report of one query reads: its hits, each the subjects (by index in
/// `pq.runs`) that it shows, those with a description line and the number with an alignment,
/// `QueryGroup::read_order` of the writer's groups and sort (`reading`) of the query's HSPs, each
/// with its subject (`PlannedQuery::subject_of`, its `build_query_hits` row's; parsed as the
/// subject of its hit, `PlannedQuery::subjects_parsed`). The values of the HSP `i` are those of
/// its row of `hits` built without letters with the values that `given` holds for it
/// (`GivenScores::scores`, `build_query_hits`), which the order reads only where the sort sorts
/// (`reading.sort.sorts()`; `tblastx`: TBLASTX's sort).
fn pairwise_reads(
    pq: &PlannedQuery<'_>,
    shown: &[SourceShown],
    (hits, given): (&[PairwiseHit], crate::report::hit_sort::GivenScores<'_>),
    reading: crate::report::pairwise::PairwiseReading,
    tblastx: bool,
) -> crate::report::db_subject::PairwiseReads {
    let scores = |i: usize| given.scores(&hits[i], || Some(i));
    let parsed: Vec<Option<Arc<ParsedSubject>>> = pq.subjects_parsed(shown).collect();
    // The Seq-align ids by which the sorted hits are read again (`IdMatches::reread`), made only
    // where the report sorts: without a sort `read_order` reads none.
    let ids = if reading.sort.sorts() {
        pq.id_matches.sorted_ids(&pq.aligns)
    } else {
        Vec::new()
    };
    crate::report::x_pairwise_par::QueryGroup::read_order(
        (0..pq.aligns.len()).map(|i| (pq.subject_of(i), i)),
        |&i| scores(i),
        // No reread by the subjects (`QuerySections::rejoins`): under a sort the hits stand or
        // are read again by the Seq-align ids `ids`.
        (
            |previous, s_idx| rank_joins_in_hit(&parsed, previous as usize, s_idx as usize),
            |_, _| false,
        ),
        pq.id_matches.reread(&ids),
        reading,
        tblastx,
        None,
    )
}

/// Builds `out` with the `PairwiseHit`s for a single query `q` up to `keep_s_idx_end` (skipping
/// undisplayed subjects past `num_descriptions.max(num_alignments)` when unsorted). Row strings
/// are decoded only for the HSPs that the display shows (`align_letters`): those whose hit's
/// rank is below `align_s_idx_end`, which `written_hits` gives (`-num_alignments`, past which lie
/// outfmt 0's description-only hits; every hit under a sort or in psiblast's report; `0` for the
/// query-anchored formats `1`–`4`, which read sequences through `ReportSequences`), and `0` for
/// the builds without letters (`displayed_set`, `object_query_reads`, `validate_object_hits`'
/// query-anchored sections); none that `letters_unread` skips nor, under a sort that leaves hits
/// out, of a subject that it does not show.
/// With `given`, the first Seq-align of each run that the description table reads
/// (`PlannedQuery::table_rows`; under a sort every Seq-align, `PlannedQuery::sorted_table`) is
/// read with the table's scores, whose values go there by the HSP's index in `out` where they can
/// give the table its row (`TableSink`, `report::pairwise::GivenRows`).
/// `seq_out`: under `-sorthits 3`, the `seq_` scores of the HSPs kept (`PlannedQuery::seq_scores`),
/// which the writer's sort compares. `letters_unread`: the query's `QueryEnds` of outfmt 0, the
/// HSPs (by index in `pq.aligns`, ascending) that it skips as a read of their rows' letters
/// throws and, under a sort that leaves hits out of the alignments, the subjects that these show
/// (`DisplayEnds`). `ranges_out`: the ranges of the rows as stored of the HSPs, by index in `out`,
/// whose Dense-seg does not cover them (`PairDenseg::truncated`; `PairwiseConfig::row_ranges`).
/// `strandless_out`: the HSPs, by index in `out`, whose translated query row has a strand other
/// than plus and minus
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
    letters_unread: Option<&QueryEnds>,
    (out, seq_out, ranges_out, strandless_out, unlettered_out): (
        &mut Vec<PairwiseHit>,
        &mut Vec<(u32, [f64; 2])>,
        &mut Vec<(u32, crate::report::hit_sort::GivenRowRanges)>,
        &mut Vec<u32>,
        &mut Vec<(u32, u32, u32)>,
    ),
) -> Result<()> {
    out.clear();
    seq_out.clear();
    ranges_out.clear();
    strandless_out.clear();
    unlettered_out.clear();
    // Under a sort, `validate_object_hits` refused the Seq-aligns whose `seq_` scores do not read
    // that NCBI reads (`sorted_unread_refusal`): the others are read without them.
    let unread = RefCell::new(Vec::new());
    let keep_count = pq
        .align_s_idx
        .partition_point(|&s_idx| (s_idx as usize) < keep_s_idx_end);
    out.reserve(keep_count);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1578
    // `-sorthits 3` compares the hits by the `seq_` scores of their first Seq-aligns: the
    // writer's sort takes those that the Seq-align carries (-1 where none: not kept), as the plan
    // read them. Each kept Seq-align makes one hit, so its index is its hit's.
    // (Most queries have none: no copy call.)
    if !pq.seq_scores.is_empty() {
        let seq_kept = pq
            .seq_scores
            .partition_point(|&(at, _)| (at as usize) < keep_count);
        seq_out.extend_from_slice(&pq.seq_scores[..seq_kept]);
    }
    // The query index of the hits is the block's (the writers' query `q`).
    let q = pq.q;
    let q_idx = u32::try_from(q).unwrap_or(u32::MAX);
    for (i, ((align, &rank), &row)) in pq
        .aligns
        .iter()
        .zip(&pq.align_s_idx)
        .zip(&pq.rows)
        .take(keep_count)
        .enumerate()
    {
        let query = lookups.entry(queries, row);
        let query_length = usize::try_from(query.length).unwrap_or(0);
        // The HSP is its own subject's (letters, title, length: `PlannedQuery::subject_of`), the
        // writer shows it in the hit `rank` (`db_subject::rank_joins_in_hit`).
        let s_idx = pq.subject_of(i);
        let source_at = pq.runs[s_idx as usize] as usize;
        let source = &sources[source_at];
        let context = HitContext {
            nucleotide,
            rows_nucleotide,
            matrix,
            query_length,
            subject_length: shown[source_at].length,
            title: &shown[source_at].title,
            translated,
            global: pq.global,
            table: given
                .filter(|_| {
                    pq.sorted_table
                        || ((rank as usize) < pq.table_rows
                            && (i == 0 || pq.align_s_idx[i - 1] != rank))
                })
                .map(|given| TableSink {
                    index: u32::try_from(out.len()).unwrap_or(u32::MAX),
                    given,
                    unread: pq.sorted_table.then_some(&unread),
                }),
        };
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
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
        // A Dense-seg that does not cover a row's intervals (`PairDenseg::truncated`): the hit's
        // ends are its `CAlnMap`'s, which the display shows; the sorts and the query cover read
        // the rows as stored (`GetSeqRange`). Each branch below makes one hit, at `out.len()`.
        if ds.truncated {
            ranges_out.push((
                u32::try_from(out.len()).unwrap_or(u32::MAX),
                [0, 1].map(|row| row_range(align, row, Some(&ds))),
            ));
        }
        if empty_rows(&ds, translated) {
            out.push(empty_rows_hit(align, &ds, q_idx, s_idx, &context).map_err(read_stop)?);
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:427-438
        // A translated query row of a strand other than plus and minus: its rows show the plus
        // frame of its low end (`hsp_core`), the query-anchored formats group it under the minus
        // frame of its first segment's stop (`HspStrands::strandless_query`).
        if translated.is_some()
            && ds.widths[0] == 3
            && !matches!(ds.strands[0], Strand::Plus | Strand::Minus)
        {
            strandless_out.push(u32::try_from(out.len()).unwrap_or(u32::MAX));
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
        // A row that the display cannot translate, or whose letters' read throws: outfmt 0 skips
        // the HSP (`untranslatable`, `LetterCache::display_end`).
        let read = align_letters(letters_unread, i, (s_idx, rank), align_s_idx_end);
        if untranslatable(ds.widths, codes) || read == AlignLetters::Skipped {
            let mut hit = pairwise_hit(align, &ds, q_idx, s_idx, &context, None, scratch)
                .map_err(read_stop)?;
            hit.edge = PairwiseEdge::NullbSkipTranslate;
            out.push(hit);
            continue;
        }
        let hit = if read == AlignLetters::Decoded {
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1817-1824,1941-1948
/// Where NCBI's alignment display ends in the run `run` of a query's Seq-aligns `aligns` (their
/// runs `align_s_idx`), a run with a Std-seg Seq-align whose ranges or conversion to a Dense-seg
/// do not read (`std_range_stops`, `ReadAlign::dense_seg`) where the description table reads none
/// of its segments (`table_reads`: its first Seq-align gives the table its values, or the query
/// has no table): the display converts each Seq-align as it reaches it, without a range first,
/// and the first that throws ends the report there (`PlannedQuery::end`; a stop of another kind
/// is `validate_object_hits`'). `None` where each conversion passes. Past `-num_alignments` no
/// part of NCBI's report reads the run's segments (NCBI BLAST+ 2.17.0 writes the report of the
/// same archive without the Std-seg that does not read, line WQA item D43, review r6b's M1):
/// its Seq-aligns are never converted (`placeholders`; where the description table runs, the
/// run's first gives it its `seq_` scores, `unconverted_hit`), and `None`. `aligns` are the
/// query's Seq-aligns up to the run's last, with their runs.
fn display_end(
    (aligns, align_s_idx): (&[ReadAlign<'_>], &[u32]),
    run: usize,
    num_alignments: usize,
    tblastx: bool,
    placeholders: &mut Placeholders,
) -> Option<(usize, crate::ncbi_exception::NcbiException)> {
    let from = align_s_idx.partition_point(|&s_idx| (s_idx as usize) < run);
    if run >= num_alignments {
        placeholders.extend((from..aligns.len()).map(|at| (at, None)));
        return None;
    }
    aligns[from..]
        .iter()
        .enumerate()
        .find_map(|(at, align)| match align.dense_seg(tblastx) {
            Err(ReadStop::Stop(Stop::Exception(exception)))
                if !super::archive::is_serial_exception(&exception) =>
            {
                Some((from + at, exception))
            }
            _ => None,
        })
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
/// their runs `s_idxs`, how the runs' ids `Match` (`id_matches`), the reads of the sort that fail
/// (`failed`), the sort and whether the program is TBLASTX (`tblastx`). Made once per query after
/// its plan's loop, and of a planned query by its deferred check (`check_deferred`) and of a
/// query's hits by `sorted_read_hits`.
#[derive(Clone, Copy)]
struct SortInputs<'a, 'r> {
    aligns: &'a [ReadAlign<'r>],
    s_idxs: &'a [u32],
    id_matches: IdMatches,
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
    let ids = pq.id_matches.sorted_ids(&pq.aligns);
    let Some((groups, None)) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        &pq.align_s_idx,
        &scores,
        pq.id_matches.reread(&ids),
        sort,
        tblastx,
    ) else {
        return Err(sorted_table_scores_refusal());
    };
    let table_reads_unread = groups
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
    let failed = pq.sort_failures.as_deref().unwrap_or(&no_failures);
    let values = sort_values(&pq.aligns, failed, (sort, tblastx))?;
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
            || !pq.aligns.iter().any(|align| align.scores().is_err())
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
            id_matches: pq.id_matches,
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
/// segment reads of one subject avoid re-reading while peak memory stays O(1); of a Bioseq of the
/// request, its sequence map (`HeldLetters::Map`).
#[derive(Default)]
struct AnchoredSubjectCache<'r> {
    protein: Option<(u32, Vec<u8>)>,
    ambiguity: Option<(u32, crate::seqdb::NucleotideAmbiguity)>,
    bioseq: Option<((u8, usize), SeqMap<'r>)>,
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
    query_sequence: OnceLock<(HeldLetters<'r>, Vec<u8>)>,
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
    rows: HashMap<u32, (&'a QueryEntry<'r>, OnceLock<(HeldLetters<'r>, Vec<u8>)>)>,
    /// The merged groups of the section whose display ends at a read of their rows' letters that
    /// throws, with where (`DisplayEnds`, `ReportSequences::group_end`), which read no letter
    /// past it (each with its end).
    group_ends: &'a [(usize, GroupEnd)],
    /// The query rows whose Bioseqs are of the other molecule than the subjects' or the
    /// section's rows' (`other_query_rows`), each with whether it is a protein
    /// (`ReportSequences::other_query_rows`, `OtherRows`).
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
    cache: std::sync::Mutex<AnchoredSubjectCache<'r>>,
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
    /// Whether NCBI's scope finds each subject's Bioseq a protein, by subject index
    /// (`section_found_proteins`, `ReportSequences::subject_proteins`).
    found: &'a [bool],
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
// NCBI reference (598d8ae6): c++/include/objmgr/bioseq_handle.hpp:860-863
/// The query rows of a query's section whose Bioseqs are of the other molecule than its subjects'
/// or than the section's query rows (`rows_protein`, the molecule that the section's HSPs give an
/// unmarked query row: `archive_section_hsps`, `Hsps::hsp`), each with whether it is a protein
/// (`ReportSequences::other_query_rows`): `CAlnMix` tells a row's molecule by its Bioseq
/// (`IsProtein`), so a query Bioseq that an untranslated Seq-align's query id finds, of the other
/// molecule than the subjects (a protein against BLASTN's, a nucleotide sequence against BLASTP's),
/// mixes both kinds (`aln_mix::merge`), whatever the first query's molecule; one of the other
/// molecule than the section's rows keeps its own whatever the subjects (a nucleotide row against
/// BLASTP's subjects found nucleotides: blast_formatter rows `l2q_bnn_*`). `query` is the block's
/// query (`SeqKey::Query`), `hsp_queries` the query rows of its Seq-aligns
/// (`PlannedQuery::hsp_queries`) and `runs` its subjects (`PlannedQuery::runs`) by their sources.
/// Asked once, before the object's first byte (`validate_object_hits`), which keeps the rows for
/// the writer (`OtherRows`). A Bioseq's molecule is `IsProtein`'s, a query's
/// `QueryEntry::found_protein` and a subject's `SubjectSource::found_protein`, so one of the
/// molecule `other` or none is no protein (blast_formatter rows `6i_bnoth_*`, `6i_bpnoth_*`). A
/// translated section's one query row is marked by the same question, where the answer is not the
/// program's molecule: a protein under BLASTX and TBLASTX, no protein under TBLASTN (a query
/// location read from the archive's database, whose record carries the query's Seq-id, or a query
/// Bioseq of the molecule `other`; rows `6i_bxoth_*`, `6i_tnloc_*`, `6i_tnoth_*`, `6i_txaa_*`).
/// The merge then reads the row as NCBI's (`aln_mix::merge`: the
/// widths where the mix holds both kinds, no merge of a TBLASTX HSP of both kinds), and a
/// protein's rows read its letters (`query_anchored::Sequences::is_protein`).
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
    if let Some(program) = translated {
        let protein = query.found_protein();
        // (The scope found the query: the plan ends at a block of an unresolved location.)
        if protein != (program == Translated::Tblastn) {
            other_rows.push((SeqKey::Query, protein));
        }
        return other_rows;
    }
    let subjects_of = |protein: bool| {
        runs.iter().any(|&at| {
            let source = &sources[at as usize];
            let found = match *source {
                SubjectSource::Database { .. } => db.is_some(),
                SubjectSource::Bioseq(_) => true,
                SubjectSource::Query(idx) => queries[idx].bioseq().is_some(),
                SubjectSource::NoBioseq(_) => false,
            };
            found && source.found_protein(subject_bioseqs, queries, db) == protein
        })
    };
    // Whether a subject is of each molecule, asked once, by the first entry of the other one
    // that is of the section's rows' molecule.
    let mut subjects: [Option<bool>; 2] = [None; 2];
    let mut other = |entry: &QueryEntry<'_>| {
        let protein = entry.bioseq().map(|_| entry.found_protein())?;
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
        (view, translated): (PairwiseView, Option<Translated>),
        codes: &'a GeneticCodes,
        show_gis: bool,
        group_ends: &'a [(usize, GroupEnd)],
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
            group_ends,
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
            found,
        }
    }

    /// The letters and label of the block's query (`anchored_query_sequence`), read at the first
    /// read of a group's display: a group whose display reads a Bioseq that does not read whole
    /// reads the letters its display's reads hold, as far as they do not throw (`DisplayEnds`,
    /// before the object's first byte: `validate_object_hits`, which also takes the database's
    /// errors of each query).
    fn query(&self) -> &(HeldLetters<'r>, Vec<u8>) {
        self.query_sequence
            .get_or_init(|| self.read_sequence(self.query, "query"))
    }

    /// `query` of the query row of another sequence `row` (`SeqKey::Row`); none for a row that no
    /// HSP has.
    fn row(&self, row: u32) -> Option<&(HeldLetters<'r>, Vec<u8>)> {
        let (entry, sequence) = self.rows.get(&row)?;
        Some(sequence.get_or_init(|| self.read_sequence(entry, "query row")))
    }

    /// `anchored_query_sequence` of `entry` (`what` in the panic of a read that the pre-pass
    /// should have refused); none in a section that reads no letters (`reads_letters`).
    fn read_sequence(&self, entry: &QueryEntry<'r>, what: &str) -> (HeldLetters<'r>, Vec<u8>) {
        if !self.reads_letters {
            return (HeldLetters::Whole(Vec::new()), Vec::new());
        }
        anchored_query_sequence(entry, self.db, self.show_gis)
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

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
/// Whether a translated section (`translated`) has a subject whose Bioseq NCBI's scope finds of
/// the other molecule than the program's subjects (`found_protein`, by source index:
/// `SubjectSource::found_protein`, as `section_found_proteins` reads it; `runs` the subjects'
/// sources, each read only until one is found): a nucleotide one among BLASTX's or RPSTBLASTN's
/// protein subjects, a protein one among TBLASTN's or TBLASTX's nucleotide subjects
/// (`pairwise::SectionRows::subjects_protein`), whose rows the merge reads at its molecule's width
/// (`query_anchored::merge_stop`, `refuse_anchored_aborts`). A subject without a Bioseq
/// (`SubjectSource::NoBioseq`) is of no molecule: the sections leave it out (`section_hsps`), as
/// the merge's check does (`Hsps::found_other_subject`, review D7 NIT-B).
fn finds_other_molecule(
    translated: Option<Translated>,
    runs: &[u32],
    sources: &[SubjectSource],
    found_protein: impl Fn(u32) -> bool,
) -> bool {
    let Some(translated) = translated else {
        return false;
    };
    let subjects_protein = translated == Translated::Blastx;
    runs.iter().any(|&at| {
        !matches!(sources[at as usize], SubjectSource::NoBioseq(_))
            && found_protein(at) != subjects_protein
    })
}

/// The letters and label of a query row's sequence in a query-anchored report: a query Bioseq of
/// the request (or the `-subject` Bioseq of a query location), its sequence map, or a query
/// location's database sequence (its letters whole and the ids of its definition line, the Bioseq
/// that the database's loader gives).
fn anchored_query_sequence<'r>(
    query: &QueryEntry<'r>,
    db: Option<&crate::seqdb::SeqDb>,
    show_gis: bool,
) -> Result<(HeldLetters<'r>, Vec<u8>)> {
    let (letters, ids): (HeldLetters<'r>, Vec<ParsedSeqId>) = match query.letters(db) {
        Some(Ok(QueryLetters::Bioseq(bioseq))) => {
            (HeldLetters::of(bioseq)?, bioseq.ids().cloned().collect())
        }
        Some(Ok(QueryLetters::Database(letters))) => {
            (HeldLetters::Whole(letters), query.located_ids().to_vec())
        }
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

/// The letters of a sequence that a query-anchored report reads (`QueryArchiveSequences`): of a
/// Bioseq of the request, its sequence map, whose letters each read takes of the range it reads
/// (`SeqMap::letters`): those that the display's reads of a Bioseq that does not read whole hold
/// (`LetterCache::display_end`, before the object's first byte; the writer reads no letter past
/// a read that throws, `DisplayEnds`); of a database sequence, its letters whole.
enum HeldLetters<'r> {
    Map(SeqMap<'r>),
    Whole(Vec<u8>),
}

impl<'r> HeldLetters<'r> {
    /// The sequence map of `bioseq`, whose constructor's throw the display's reads met before
    /// the object's first byte (no group that reads it reads past it, `DisplayEnds`): the
    /// letters refusal here.
    fn of(bioseq: crate::report::archive::read::request::Bioseq<'r>) -> Result<Self> {
        SeqMap::of(bioseq)
            .map(HeldLetters::Map)
            .map_err(|_| letters_refusal())
    }

    /// The sequence's length (a map's without a throw: `CSeqVector`'s size, which every read of
    /// the pre-pass asked).
    fn length(&self) -> u64 {
        match self {
            HeldLetters::Whole(letters) => u64::try_from(letters.len()).unwrap_or(u64::MAX),
            HeldLetters::Map(map) => map.length().map_or(0, u64::from),
        }
    }

    /// Appends the letters `from..=to` as far as the sequence goes (`push_letters`).
    fn push(&self, from: u64, to: u64, out: &mut Vec<u8>) {
        match self {
            HeldLetters::Whole(letters) => push_letters(letters, 0, from, to, out),
            HeldLetters::Map(map) => map_letters(map, from, to, out),
        }
    }
}

/// Appends the letters `from..=to` of the sequence map `map` as far as the sequence goes
/// (`push_letters` of its letters whole).
fn map_letters(map: &SeqMap<'_>, from: u64, to: u64, out: &mut Vec<u8>) {
    let Ok(length) = map.length() else {
        return;
    };
    let end = to.saturating_add(1).min(u64::from(length));
    // Both below 2^32 where `from < end` (`length`).
    if let (Ok(from), Ok(end)) = (u32::try_from(from), u32::try_from(end)) {
        map.letters(from, end, out);
    }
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

/// The letters of a subject that [`QueryArchiveSequences`] reads: a database protein's whole, a
/// Bioseq's map (`HeldLetters::Map`), or a database nucleotide's ambiguity data, whose ranges are
/// read on demand.
enum LettersRead<'c> {
    Letters(&'c [u8]),
    Map(&'c SeqMap<'c>),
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
            SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {
                let (key, bioseq) = match self.sources[at] {
                    SubjectSource::Bioseq(idx) => ((1u8, idx), self.subject_bioseqs[idx]),
                    SubjectSource::Query(idx) => (
                        (0u8, idx),
                        self.queries[idx].bioseq().expect("a query Bioseq"),
                    ),
                    _ => unreachable!("a Bioseq of the request"),
                };
                if cache.bioseq.as_ref().is_none_or(|(k, _)| *k != key) {
                    let Ok(map) = SeqMap::of(bioseq) else {
                        unreachable!("a Bioseq validated in pre-pass")
                    };
                    cache.bioseq = Some((key, map));
                }
                let (_, map) = cache.bioseq.as_ref().expect("cached above");
                f(LettersRead::Map(map))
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

    fn other_query_rows(&self, q_idx: usize) -> &[(SeqKey, bool)] {
        self.check_query(q_idx);
        self.other_rows
    }

    fn row_letters(&self, row: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        if let Some((letters, _)) = self.row(row) {
            letters.push(from, to, out);
        }
    }

    fn row_label(&self, row: u32, out: &mut Vec<u8>) {
        if let Some((_, label)) = self.row(row) {
            out.extend_from_slice(label);
        }
    }

    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>) {
        self.check_query(q_idx);
        self.query().0.push(from, to, out);
    }

    fn group_end(&self, q_idx: usize, group: usize) -> Option<GroupEnd> {
        self.check_query(q_idx);
        self.group_ends
            .iter()
            .find(|&&(at, _)| at == group)
            .map(|&(_, end)| end)
    }

    fn subject_letters(&self, _q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        self.subject_read(s_idx, |read| match read {
            LettersRead::Letters(letters) => push_letters(letters, 0, from, to, out),
            LettersRead::Map(map) => map_letters(map, from, to, out),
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

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// The length of the query's letters (`query_letters`, its whole record, read at the first
    /// read as those are: `query`): a query read now from a database whose record is shorter
    /// than the one searched has rows past its end (line RG-F3 item 6i), which read as the
    /// subject's do (`subject_size`).
    fn query_size(&self, q_idx: usize) -> Option<u64> {
        self.check_query(q_idx);
        Some(self.query().0.length())
    }

    /// One query's section at a time (`check_query`).
    fn subject_proteins(&self, _q_idx: usize) -> Option<&[bool]> {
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
/// query of `query_length` letters, BLASTX's and TBLASTN's (`pairwise::translated_section_hsps`,
/// the searches' too), else BLASTN's and BLASTP's (`pairwise::archive_section_hsps`, with the query
/// rows `query_of`), the subjects that are the query's own record `is_query`, the HSPs whose
/// translated query row has neither strand listed in `strandless`
/// (`PairwiseConfig::strandless_query_rows`). The rows take the molecules `found` for every program
/// (`Hsps::set_found`), as `write_anchored_section` gives them: the query rows of the other
/// molecule (`other_query_rows`) and the subjects' (`section_found_proteins`), with the program
/// that the refusal of a failed merge names where such a row is psiblast's PSSM query
/// (`pssm_other`). One producer of the section's HSPs for the checks before the object's first
/// byte: NCBI's aborts (`refuse_anchored_aborts`; of the translated sections
/// `pairwise::anchored_section_stop` makes them, of the same `translated_section_hsps`), the
/// merges without a checkable result (`refuse_other_row_section`) and the groups whose display
/// ends at a read that throws (`section_group_ends`).
#[allow(clippy::too_many_arguments)]
fn archive_hsps(
    num_alignments: usize,
    group: &crate::report::x_pairwise_par::QueryGroup<'_>,
    parsed: &[Option<Arc<ParsedSubject>>],
    (translated, nucleotide, rows_nucleotide): (Option<Translated>, bool, bool),
    (is_query, query_of): (impl Fn(u32) -> bool, impl Fn(usize) -> SeqKey),
    query_length: usize,
    strandless: &[u32],
    found: FoundMolecules<'_>,
) -> crate::report::query_anchored::Hsps {
    let rows = match translated {
        Some(Translated::Tblastx) => SectionRows::Tblastx { query_length },
        Some(Translated::Blastx) => SectionRows::Blastx,
        Some(Translated::Tblastn) => SectionRows::Tblastn,
        None => {
            return crate::report::pairwise::archive_section_hsps(
                num_alignments,
                group,
                parsed,
                (nucleotide, rows_nucleotide),
                (is_query, query_of),
                found,
            )
        }
    };
    // An archive's `parsed` already holds the found query's record in a subject's place
    // (`SubjectSource::Query`, `ParsedSubject::of_record`), so no records overlay it
    // (`FoundRecords::default`, as the writers take).
    translated_section_hsps(
        num_alignments,
        group,
        rows,
        (
            parsed,
            crate::report::pairwise::FoundRecords::default(),
            None,
        ),
        is_query,
        strandless,
        found,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2003-2040
/// The refusal of a query-anchored report (`view`) on which NCBI BLAST+ aborts or crashes, before
/// the object's first byte, as the search programs refuse theirs
/// (`pairwise::anchored_section_stop`, `pairwise::blastp_section_frees`) with the writer's HSPs
/// (`archive_hsps` for the untranslated sections): a section with a self-hit, whose merge leaves
/// out the subject's rows, a translated section with a database subject that NCBI's scope finds as
/// a query of the other molecule (`found_other`: `finds_other_molecule`, which
/// `validate_object_hits` asks before it skips a section), whose merge NCBI may not finish
/// (`query_anchored::merge_stop`), and an ungapped protein section whose HSP of length 0 the merge
/// frees and reads. The self-hit's section is the one that the object's writer builds
/// (`object_rows`: `rows`, `rows_nucleotide`; `db_subjects` for subjects of a database), of the
/// block's query, whose record has `query_length` letters (the writer's
/// `TblastxPairwiseQuery::query_length`, `validate_object_hits`). `parsed` holds the runs' subjects
/// with parsed Seq-ids, whose hits join as the report's; the HSPs are the writer's (with the `seq_`
/// scores and the stored row ranges that its sorts read, `build_query_hits`; those whose
/// translated query row has neither strand listed in `strandless`, as
/// `PairwiseConfig::strandless_query_rows`), its query rows of the other molecule
/// (`FoundMolecules::other_rows`) marked (review R-L2Q-3a M-1: a protein query row's self-hit
/// section at width 1 hid NCBI's abort), so a merge that fails on such a row gets the writer's
/// refusal (`query_anchored::merge_stop`), which names the program `FoundMolecules::unreadable`
/// where such a row is of the molecule `other` with protein letters (`pssm_other`,
/// `Hsps::set_unreadable_program`). `found` holds these and whether the Bioseq that NCBI's scope
/// finds for each subject is a protein (`section_found_proteins`), which the section's merge reads
/// as the report does (`Hsps::set_found`). `check_frees`: the merge's free of an HSP of length 0 is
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
    parsed: &[Option<Arc<ParsedSubject>>],
    (rows, db_subjects): (Option<Translated>, bool),
    (nucleotide, rows_nucleotide): (bool, bool),
    query_length: usize,
    check_frees: bool,
    (has_self_hit, found_other): (bool, bool),
    found: FoundMolecules<'_>,
) -> Result<()> {
    let io_error = |error: io::Error| anyhow::Error::from(error);
    let is_query = |s_idx: u32| self_runs.get(s_idx as usize).copied().unwrap_or(false);
    // The query row of each HSP, which BLASTN's and BLASTP's sections read
    // (`archive_hsps`). The translated sections (`SectionRows::Tblastx`, `Blastx`,
    // `Tblastn`) take none: their writers read every HSP on the block query's row, and
    // `validate_object_hits` refuses a translated section with another query row before this
    // check (line RG-KB X7-3 PR-D review D1 LOW-1), so every key here is `Query`.
    let query_of = |hsp: usize| hsp_queries.get(hsp).copied().unwrap_or(SeqKey::Query);
    // The section's HSPs as the object's writer makes them (`archive_hsps`).
    let hsps_of = |group: &crate::report::x_pairwise_par::QueryGroup<'_>| {
        archive_hsps(
            num_alignments,
            group,
            parsed,
            (rows, nucleotide, rows_nucleotide),
            (is_query, query_of),
            query_length,
            strandless,
            found,
        )
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    // NCBI merges TBLASTX's HSPs, and BLASTX's of a minus query frame that have letters, without
    // `fPreserveRows`, every other HSP with it (`AddFlags::of`, which the section's
    // `Hsps::add_flags` reads): the section of the object's own writer tells whether NCBI aborts
    // (`pairwise::anchored_section_stop`, the searches' too, for the translated sections).
    let translated_aborts = |section: SectionRows| -> Result<bool> {
        let stop = anchored_section_stop(
            view,
            sort,
            num_alignments,
            q,
            section,
            hits,
            strandless,
            subject_titles,
            // An archive's `parsed` already holds the found query's record in a subject's place
            // (`SubjectSource::Query`, `ParsedSubject::of_record`), so no records overlay it
            // (`FoundRecords::default`, as the writers take).
            (
                parsed,
                crate::report::pairwise::FoundRecords::default(),
                None,
            ),
            is_query,
            found,
        )
        .map_err(io_error)?;
        Ok(stop == Some(MergeStop::Aborts))
    };
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
    // A database subject whose found Bioseq is of the other molecule than the translated
    // section's subjects (`found_other`, `finds_other_molecule`: a TBLASTN archive's protein
    // query, a BLASTX or RPSTBLASTN one's nucleotide query, in a subject's place) mixes the widths
    // of the merge, which can then fail as with a self-hit: the same check
    // (`anchored_section_stop`), as the searches ask it (`pairwise::AnchoredFinds::refuse_aborts`).
    let aborts = match rows {
        _ if !has_self_hit && !found_other => false,
        Some(Translated::Tblastx) => translated_aborts(SectionRows::Tblastx { query_length })?,
        // A database sequence whose Seq-id names the query's own record (`-parse_seqids`,
        // `-parse_deflines`): the merge throws (`write_section` writes NCBI's exception) or
        // aborts as the report's section tells.
        Some(Translated::Blastx) if db_subjects => translated_aborts(SectionRows::Blastx)?,
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:184-197
        // A database sequence whose Seq-id names the query's own record: NCBI's merge keeps its
        // rows on the query's `m_AnotherRow` (`fPreserveRows`) and aborts as the report's section
        // tells (`tblastn_section_hsps`).
        Some(Translated::Tblastn) if db_subjects => translated_aborts(SectionRows::Tblastn)?,
        // One Seq-id on a nucleotide and a protein record among the `-subject` sequences, which
        // no search of NCBI BLAST+ writes (its search ends with an exception).
        Some(Translated::Blastx | Translated::Tblastn) => {
            return Err(refused(
                "a blastx or tblastn query Bioseq among its own subjects in the \
                 query-anchored output formats, whose one Seq-id names both a nucleotide and \
                 a protein sequence",
            ))
        }
        // BLASTN's and BLASTP's sections, of the writer's HSPs (`archive_hsps`): each aborts as
        // the report's section tells.
        None => section_aborts(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            parsed,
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
            parsed,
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
        (parsed, crate::report::pairwise::FoundRecords::default()),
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
        // The row's masks are those of its shown frame, also over the gaps of a row past the
        // end of the query's record (`x_OutputSeq`'s frame is `s_GetFrame` in the record).
        let frames = hit
            .query_frame
            .zip(hit.shown_query_frame(hit.hit.query_length));
        if let (Some(row), Some((frame, shown))) = (hit.query_seq.as_mut(), frames) {
            let mut letters = std::mem::take(row).into_bytes();
            let ends = (hit.hit.q_start, hit.hit.q_end);
            lower_row_masks(
                &mut letters,
                (frame, shown),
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
                    ParsedSubject::drop_positive_list(subject);
                    if let Some(record) = describing_query(subject, scope, looked_at)? {
                        Arc::make_mut(subject).set_described_as(record);
                    }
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
            // One whose set holds no line is written as one without them, and the lines that the
            // report reads (`OwnLines`) say which title the heading shows.
            if let Ok(own) = records.own_lines.binary_search_by_key(&at, |own| own.at) {
                let own_title = records.own_lines[own].own_title;
                Arc::make_mut(&mut subject).set_binary_lines(own_title);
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
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:729-730, 4095
/// The record of the query Bioseq whose title the description table shows for the database
/// sequence `subject` (its caller sets it, `ParsedSubject::set_described_as`), where the second
/// lookup of its display id finds a query of the request (`ScopeBioseqs::display_holding`: the
/// scope holds the queries before the database): the line has the sequence's display id and that
/// query's title (`GenerateDefline` of the whole query Bioseq, `tabular::bioseq_titles`, as a
/// record subject's), made by the rules of a protein where the query's Bioseq is one, which the
/// record carries (`CDeflineGenerator::m_IsAA`, `IsAa` of its molecule, so not of `other`:
/// `QueryEntry::found_protein`, `ParsedSubject::with_molecule`), and the heading, `Length=` and
/// rows stay the sequence's.
fn describing_query(
    subject: &ParsedSubject,
    scope: &ScopeBioseqs<'_, '_>,
    looked_at: Option<u32>,
) -> Result<Option<Arc<ParsedSubject>>> {
    let found = if subject.is_alignment_id(subject.described_id()) {
        scope.display_holding(subject, looked_at)
    } else {
        // The hit's id is not the one that the sequence was loaded by: its lookup, and so that of
        // the display id, can come after the moment.
        match subject.display_other_id() {
            Some(display) => (scope.display_id_holding(display, looked_at, true))
                .ok_or_else(|| refused(DISPLAY_ELSEWHERE))?,
            None => None,
        }
    };
    match found {
        None => Ok(None),
        Some(Finds::One(query)) => Ok(Some(query_record(scope, query)?)),
        Some(Finds::Several) => Err(refused(&super::tabular::display_by_address(
            "query Bioseqs",
        ))),
    }
}

/// The record of the query Bioseq `query` of the request whose title a description line writes,
/// with its molecule (`describing_query`, `hit_titles`).
fn query_record(scope: &ScopeBioseqs<'_, '_>, query: usize) -> Result<Arc<ParsedSubject>> {
    let query = &scope.queries[query];
    let bioseq = query.bioseq().expect("a query Bioseq");
    line_record(scope, (bioseq, None), query.found_protein())
}

/// The record of the Bioseq `bioseq` of the request (the `-subject` Bioseq at `at` where it is
/// one) whose title the description line of another subject shows
/// (`ParsedSubject::set_described_as`), a protein where `protein` is set.
fn line_record(
    scope: &ScopeBioseqs<'_, '_>,
    (bioseq, at): LineBioseq<'_>,
    protein: bool,
) -> Result<Arc<ParsedSubject>> {
    let ids: Vec<_> = bioseq.ids().cloned().collect();
    let titles = scope.made_titles(bioseq, at, &ids).map_err(|what| {
        let of = if at.is_some() { "subject" } else { "query" };
        refused(&format!("a {of} Bioseq {what}"))
    })?;
    let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        ids,
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    let record = ParsedSubject::of_record(&ids, bioseq.title().unwrap_or_default())
        .with_bioseq_titles(titles)
        .with_molecule(protein);
    Ok(Arc::new(record))
}

/// The Bioseq of the request `subject` (of a run whose subjects are protein where
/// `protein_subjects` is set) whose description line shows the title of the other Bioseq `line`
/// (`lines_of_others`): `line_record`, by the rules of that Bioseq's molecule, and the refusal of
/// its title. Refused for a subject shown as a record, whose line the writers take from its own
/// record alone (`ParsedSubject::shown_as_record`): its one local id is the hit's own id, so no
/// line is known that gets here.
fn describe_by_other(
    subject: &mut Arc<ParsedSubject>,
    scope: &ScopeBioseqs<'_, '_>,
    line: LineBioseq<'_>,
    protein_subjects: bool,
) -> Result<()> {
    if subject.shown_as_record() {
        return Err(refused(
            "a subject Bioseq of one local Seq-id whose description line shows the title of \
             another Bioseq",
        ));
    }
    let protein = super::tabular::bioseq_aa(line.0);
    let record = line_record(scope, line, protein)?;
    Arc::make_mut(subject).set_described_as(record);
    crate::report::db_subject::check_pairwise_records(
        std::slice::from_ref(&Some(Arc::clone(subject))),
        protein_subjects,
        PROGRAM,
    )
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
    /// The columns of the `AlnMap` of `ds`: what NCBI's sorts and `-sorthits` columns read of a
    /// Seq-align's length (`GetAlignmentLength`, which converts a Std-seg), without its
    /// sequences. The ranges of its rows they read of the Seq-align as stored (`row_ranges`).
    fn columns(&mut self, ds: &PairDenseg) -> std::result::Result<usize, &'static str> {
        self.denseg.set_pair(
            ds.stored_starts(),
            ds.lens().iter().copied(),
            ds.strands,
            ds.widths,
            ds.first_minus,
        );
        Ok(alignment_length(&AlnMap::new_in(
            &self.denseg,
            &mut self.map,
        )?))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1460
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
/// The 1-based ranges (from, to) of the rows (query, subject) of `align` that NCBI's HSP sorts
/// and its query coverage read (`GetSeqStart`, `GetSeqStop`, `GetSeqRange` of the Seq-align as
/// stored, `ReadAlign::row_range`; of a Std-seg, the least and greatest position of its
/// intervals, whatever the order of its segments and whether they are whole codons, not the
/// ends of the Dense-seg that it converts to), `(0, 0)` for a row whose range does not read
/// (which `SortValues::unread_rows` marks, or which nothing reads); `ds` is the Seq-align's
/// Dense-seg where the caller has read it (`ReadAlign::row_range_of`). Of `row_range`, the one
/// reader of these ranges for the report's Seq-aligns (`sort_values`, `no_bioseq_hit`, and the
/// ranges that `build_query_hits` gives a converted hit's sorts and query cover where its
/// Dense-seg does not cover a row, `PairDenseg::truncated`).
fn row_ranges(align: &ReadAlign<'_>, ds: Option<&PairDenseg>) -> [(usize, usize); 2] {
    [0, 1].map(|row| row_range(align, row, ds).unwrap_or((0, 0)))
}

/// The 1-based range (from, to) of row `row` of `align` (`row_ranges`), `None` where it does not
/// read: its ends plus 1 as `one_based` adds it. Of the ranges that `ReadAlign::row_range_of`
/// reads, only a Dense-seg subject row whose last segment that is not a gap in it (its first on
/// a minus row) has length 0 at 0 ends at 2^64 - 1 (`seqalign_read::denseg_range`: start + 0 - 1,
/// whatever the row's start; a query row's end is its `TSeqPos`, a Std-seg's, discontinuous
/// segments' and Dense-diags' ends lie below 2^64 - 1), whose end plus 1 wraps to 0.
/// `hit_sort::HspScores::of_values` takes the 1 off each end again, wrapping: the sorts read the
/// lesser 0-based end of such a row, its start, as NCBI's sorts read the lesser of `GetSeqStart`
/// and `GetSeqStop` (its start and the `TSeqPos` stop 2^32 - 1), and the query cover the query
/// row's `CRange<TSeqPos>`.
fn row_range(align: &ReadAlign<'_>, row: usize, ds: Option<&PairDenseg>) -> Option<(usize, usize)> {
    align.row_range_of(row, ds).ok().map(one_based)
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-681
/// The 1-based first and last positions of `row` (`GetSeqStart` and `GetSeqStop` plus 1) in
/// NCBI's unsigned `TSeqPos` arithmetic (`one_based`).
fn one_based_ends(aln: &AlnMap<'_>, row: usize) -> (usize, usize) {
    one_based((aln.seq_start(row), aln.seq_stop(row)))
}

/// The 1-based ends of a row whose 0-based first and last positions are `(start, stop)`, each
/// plus 1 in NCBI's unsigned `TSeqPos` arithmetic: a row of length 0 at position 0 ends at
/// start + 0 - 1, which wraps (`AlnMap::seq_stop`, a subject row's `seqalign_read::denseg_range`),
/// and its end plus 1 wraps back to 0 as NCBI's does, never an overflow. The one conversion of
/// the rows' 0-based ends to the 1-based ends that the HSP core shows (`one_based_ends`) and that
/// `row_range` gives the sorts and the query cover, whose `hit_sort::HspScores::of_values` takes
/// the 1 off again: the lesser end that the sorts read and the `CRange` that the cover reads are
/// its, not these ends.
fn one_based((start, stop): (u64, u64)) -> (usize, usize) {
    (
        (start as usize).wrapping_add(1),
        (stop as usize).wrapping_add(1),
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

/// The rows of `aln` over `letters` (`aln_vec::read_aln_rows`: each row's letters and the
/// columns that the gap character fills past the letters that its Bioseq holds, `Err` with
/// the row for which outfmt 0 skips the HSP); a row whose letters do not read is refused.
fn read_aln_rows(
    aln: &AlnMap<'_>,
    letters: &RowLetters<'_>,
) -> std::result::Result<std::result::Result<AlnRows, usize>, ReadStop> {
    crate::report::query_anchored::aln_vec::read_aln_rows(aln, letters)
        .map_err(|_| ReadStop::Unsupported("an alignment row whose letters do not read"))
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
    listed: Listed::No,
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
        return !(pq.sort_unchecked && align.scores().is_err());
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
/// and its `sum_n` (`None` where it has none) as `int`s. With `table`, read with the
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
    if scores.listed.may() {
        note_list(readers, scores.listed == Listed::Scores);
    }
    shown_scores(scores)
}

/// Notes that a Seq-align of the plan of `readers` may have a "use this seqid" list
/// (`PlannedQuery::note_list`).
fn note_list(readers: ScoreReaders<'_, '_, '_>, in_scores: bool) {
    if let Some((plan, _)) = readers {
        plan.pq.note_list(in_scores);
    }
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
    note_list(readers, true);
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
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:862-905
        // The display converts no string of the `ext`'s list; another form stops it again.
        Err(ReadStop::Unsupported(_)) if display_only(align, readers) => {
            shown_scores(align.display_scores()?)
        }
        Err(stop) => Err(stop),
    }
}

/// `hsp_scores`' read `scores`, with the raw score and the `sum_n` as `int`s.
#[inline(always)]
fn shown_scores(scores: AlnScores) -> std::result::Result<HspRead, ReadStop> {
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
                // A row past the end of its Bioseq (a protein that NCBI's scope finds for a
                // nucleotide row, a query's or a subject's database record now shorter than the
                // one searched) reads what `GetSeqString` reads of it (`AlnMap::seq_string`,
                // `row_letters::seq_string_range`). Its frame is the one of its strand that the
                // segments are rebuilt with (`translated_row_segments`, in the writers and in
                // `HspCore::check_edit_script`):
                // `GetFrame`'s in a record that holds the row, as the searched record did, whose
                // minus-strand starts count down from the row's high end whatever the record's
                // length past it. That is the Bioseq's where the row lies inside it; past its end
                // the Bioseq's `GetFrame` (`int` remainder of a negative distance: -1, 0 or +1 on
                // the minus strand) is the shown frame alone (`report::pairwise::shown_frame`).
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
/// (`hit_sort::HspScores::of_values`): the bit score, the E-value and the identities of the
/// Seq-align, the columns of its `AlnMap` (`HspScratch::columns`), and the 1-based ranges of its
/// rows as stored (`row_ranges`); for a Std-seg that does not convert (`unconverted`), which its
/// placeholder carries (`unconverted_hit`), the length that NCBI reads in place of the columns.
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
/// form that LOSAT does not read as NCBI is refused where a comparator reads it: `scores_stop`). The one builder of these values for the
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
            Err(_) => (UNREAD_SCORES, true),
        };
        let unread_rows = unread
            .next_if(|(at, _)| *at == i)
            .map_or([false; 2], |(_, stops)| {
                stops.each_ref().map(Option::is_some)
            });
        // The ends of a row that does not read are never read (`unread_rows`).
        let (length, [query, subject], unconverted, untranslated) =
            if failed.next_if_eq(&i).is_some() | not_written.next_if_eq(&i).is_some() {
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
                    row_ranges(align, None),
                    true,
                    plain.is_some(),
                )
            } else {
                let ds = align.dense_seg(tblastx).map_err(read_stop)?;
                let length = scratch
                    .columns(&ds)
                    .map_err(|what| read_stop(ReadStop::Unsupported(what)))?;
                (length, row_ranges(align, Some(&ds)), false, false)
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
    let SortInputs {
        aligns,
        s_idxs,
        id_matches,
        failed,
        sort,
        tblastx,
    } = inputs;
    let values = sort_values(aligns, failed, (sort, tblastx)).ok()?;
    let ids = id_matches.sorted_ids(aligns);
    let (groups, read) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        s_idxs,
        &sort_scores(&values, sort),
        id_matches.reread(&ids),
        sort,
        tblastx,
    )?;
    read.is_none().then_some(groups)
}

/// The Seq-aligns of one query that NCBI's pairwise report reads (its description table the first
/// of each of its hits, then its alignments every one of theirs) and so looks up
/// (`Subjects::index_of`); the others' subjects come without the handles of a lookup and without
/// a load (`Subjects::index_unread`), which a later id would find (line RG-F3 item WKF).
struct ReadHits<'a> {
    /// The first hit past those read, where the order of the lookups is the Seq-aligns' (`order`):
    /// the ids of a hit are then equal, so a read of each loads what the first one's loads, or the
    /// prefetch loaded every hit. Under a sort `usize::MAX` (every hit is read where `order` does
    /// not tell).
    unread_from: usize,
    /// Without the prefetch, NCBI's order of the lookups (`LookupOrder`) where it can be another
    /// than that of the Seq-aligns.
    order: Option<LookupOrder<'a>>,
    /// Whether `load_in_order` looked the ids up in that order: before the plan's reads.
    in_order: bool,
    /// The Seq-aligns that `load_in_order` looked up (`LookupOrder::reads`).
    read: Vec<bool>,
    /// Whether the report is `-html`'s, which ends at a throw in the description table.
    html: bool,
    /// The second lookups of the description lines that `load_in_order` made, by the Seq-align
    /// that starts each hit (ascending).
    titles: Vec<(usize, HitTitle)>,
    /// What the reads of `load_in_order` found for each subject id whose lookup in the database
    /// throws, by the Seq-align read (ascending): the throw, or the sequence that a load before
    /// that read registered the id for (`Subjects::read_of_throw`).
    thrown: FxHashMap<&'a ParsedSeqId, Vec<(usize, usize)>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498, 1588
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1578
/// The order in which NCBI's pairwise report looks up the subject ids of one query's Seq-aligns
/// without the prefetch, after any sort: the description table the first Seq-align of each of its
/// hits, each before the second lookup of its line (`Subjects::hit_title`), then the alignment
/// display every Seq-align of its hits. An id that `Match`es another finds the Bioseq that the
/// scope loaded for that one before, by whichever id of its definition line, so the order decides
/// what an id finds (NCBI BLAST+ 2.17.0 on `gb|A.1|` and `gb|A|` of a database of `A.1` and `A.2`:
/// `-sorthsps 2` puts `gb|A|` first, which then finds `A.2`; also on `gi|11|`, the GI of `A.1`, and
/// `gb|A|`, which do not `Match`).
#[derive(Debug, PartialEq, Eq)]
struct LookupOrder<'a> {
    /// The table's: each hit's first Seq-align (by index in the query's) and its id.
    table: Vec<(usize, &'a ParsedSeqId)>,
    /// The display's: each Seq-align of its hits and its id.
    display: Vec<(usize, &'a ParsedSeqId)>,
}

impl<'a> LookupOrder<'a> {
    /// The order for the hits `groups` (the Seq-aligns of `aligns` in each, in the report's
    /// order), of which the table shows `table` (none where the first Seq-align is `type global`)
    /// and the display `shown`.
    fn of(aligns: &[ReadAlign<'a>], groups: &[Vec<usize>], (table, shown): (usize, usize)) -> Self {
        let global = groups
            .first()
            .and_then(|group| group.first())
            .is_some_and(|&i| aligns[i].is_global());
        let table = if global { 0 } else { table };
        let read = |&i: &usize| Some((i, aligns[i].seq_id(1).ok()?));
        let table = groups.iter().take(table);
        Self {
            table: table.filter_map(|group| read(group.first()?)).collect(),
            display: groups
                .iter()
                .take(shown)
                .flatten()
                .filter_map(read)
                .collect(),
        }
    }

    /// Whether the report reads each Seq-align (by index in the query's), up to the last read: of a
    /// hit that only the table shows its first alone, and of a run that a sort parts, or of which
    /// it puts a part past the hits shown, the Seq-aligns of the hits shown.
    fn reads(&self) -> Vec<bool> {
        let mut read = Vec::new();
        for &(at, _) in self.table.iter().chain(&self.display) {
            if at >= read.len() {
                read.resize(at + 1, false);
            }
            read[at] = true;
        }
        read
    }

    /// The order without a sort: the hits are the runs of the Seq-aligns `set`, of which only
    /// those that the report shows are read. `None` where no two ids of them `Match` and differ
    /// (`IdMatches::regroup`): the report's order is then that of the Seq-aligns, in which the plan
    /// looks them up; also where the plan ends in the query (a Seq-id that does not read, a
    /// Disc-seg).
    fn unsorted(set: impl Iterator<Item = ReadAlign<'a>>, counts: (usize, usize)) -> Option<Self> {
        let shown = counts.0.max(counts.1);
        let (mut aligns, mut groups) = (Vec::new(), Vec::<Vec<usize>>::new());
        let mut previous: Option<&ParsedSeqId> = None;
        let mut matching = MatchingRuns::default();
        for align in set {
            let id = align.seq_id(1).ok()?;
            if align.variant() == "disc" || align.seq_id(0).is_err() {
                return None;
            }
            if let Some(last) = previous.filter(|&last| compare(last, id) == Sic::Yes) {
                matching.note_in_run(last, id);
                if let Some(group) = groups.last_mut() {
                    group.push(aligns.len());
                }
            } else if groups.len() == shown {
                break;
            } else {
                matching.note(id);
                groups.push(vec![aligns.len()]);
            }
            previous = Some(id);
            aligns.push(align);
        }
        matching
            .take()
            .regroup()
            .then(|| Self::of(&aligns, &groups, counts))
    }
}

impl<'a> ReadHits<'a> {
    /// The Seq-aligns that the report reads of `set`, those of one query (`iter_set` of `set`,
    /// `ungapped`; `html`: of a report under `-html`), under the sort `sort` (`prefetched`: after
    /// the prefetch) and TBLASTX (`tblastx`); `counts`: the hits of the description table (0 where
    /// none runs; none runs either where the first Seq-align is `type global`) and of the
    /// alignments.
    fn of_query(
        set: &[crate::report::serial::asn_types::view::V<'a>],
        (ungapped, html): (bool, bool),
        (sort, prefetched): (crate::report::hit_sort::ReportSort, bool),
        tblastx: bool,
        (table, shown): (usize, usize),
    ) -> Self {
        let order = if prefetched {
            None
        } else if sort.sorts() {
            sorted_read_hits(iter_set(set, ungapped), sort, tblastx, (table, shown))
        } else {
            LookupOrder::unsorted(iter_set(set, ungapped), (table, shown))
        };
        let first_global = || {
            let first = iter_set(set, ungapped).next();
            first.is_some_and(|align| align.is_global())
        };
        let unread_from = if sort.sorts() {
            usize::MAX
        } else if table > shown && !first_global() {
            table
        } else {
            shown
        };
        ReadHits {
            unread_from,
            order,
            in_order: false,
            read: Vec::new(),
            html,
            titles: Vec::new(),
            thrown: FxHashMap::default(),
        }
    }

    /// Looks the ids of the hits up in NCBI's order where the plan's can differ (`order`), before
    /// the plan reads the Seq-aligns, whose lookups then find them (`Subjects::index_of`). An id
    /// whose lookup throws can find a sequence at a later read (`thrown`): refused where the table
    /// meets the throw of a Seq-align whose subject the display then finds, but under `-html`,
    /// where that throw ends the report.
    fn load_in_order<'db>(
        &mut self,
        subjects: &mut Subjects<'db>,
        (inputs, scope): (&ObjectInputs<'db>, &ScopeBioseqs<'_, '_>),
    ) -> Result<()> {
        let Some(order) = self.order.take() else {
            return Ok(());
        };
        self.in_order = true;
        self.read = order.reads();
        for (at, id) in order.table {
            let index = subjects.index_of(inputs, scope, id)?;
            let title = subjects.hit_title(inputs, scope, index, id)?;
            self.titles.push((at, title));
            if subjects.read_of_throw(index) {
                self.thrown.entry(id).or_default().push((at, index));
            }
        }
        self.titles.sort_unstable_by_key(|&(at, _)| at);
        let mut last: Option<(&ParsedSeqId, usize)> = None;
        for (at, id) in order.display {
            let index = match last {
                Some((read, index)) if read == id => index,
                _ => subjects.index_of(inputs, scope, id)?,
            };
            last = Some((id, index));
            if subjects.read_of_throw(index) {
                self.thrown.entry(id).or_default().push((at, index));
            }
        }
        for reads in self.thrown.values_mut() {
            // Each Seq-align's read by the table stays before the display's.
            reads.sort_by_key(|&(at, _)| at);
            let ends = |index: usize| self.html && subjects.sources[index].load_throws().is_some();
            let apart = |pair: &[(usize, usize)]| {
                pair[0].0 == pair[1].0 && pair[0].1 != pair[1].1 && !ends(pair[0].1)
            };
            if reads.windows(2).any(apart) {
                return Err(refused(SCOPE_ELSEWHERE));
            }
            reads.dedup_by_key(|&mut (at, _)| at);
        }
        Ok(())
    }

    /// The subject index that NCBI's read of the Seq-align `at` found for its subject id `id`,
    /// whose lookup throws (`thrown`); of a Seq-align that no read of the order asked, that of the
    /// read of the id before it (else after it). `None` for the other ids.
    fn thrown_read(&self, at: usize, id: &ParsedSeqId) -> Option<usize> {
        let reads = self.thrown.get(id)?;
        let next = reads.partition_point(|&(read, _)| read <= at);
        Some(reads.get(next.saturating_sub(1))?.1)
    }

    /// Whether the report reads the Seq-align `at` of the hit `hit` (by index in the query's runs).
    fn reads(&self, (hit, at): (usize, usize)) -> bool {
        if self.in_order {
            self.read.get(at).copied().unwrap_or(false)
        } else {
            hit < self.unread_from
        }
    }

    /// The subject index of the subject id `id` of the Seq-align `place` (its hit and its index):
    /// looked up where the report reads it (`Subjects::index_of`; `thrown_read`), else found
    /// without the handles of a lookup (`Subjects::index_unread`). NCBI asks nothing for an id
    /// that it does not read: where the database does not have it, the subject of the Seq-align
    /// before it in its hit (`in_hit`) stands for it, whose id it `Match`es.
    fn index<'db>(
        &self,
        (place, in_hit): ((usize, usize), Option<usize>),
        subjects: &mut Subjects<'db>,
        (inputs, scope): (&ObjectInputs<'db>, &ScopeBioseqs<'_, '_>),
        id: &ParsedSeqId,
    ) -> Result<usize> {
        if let Some(index) = self.thrown_read(place.1, id) {
            return Ok(index);
        }
        if self.reads(place) {
            return subjects.index_of(inputs, scope, id);
        }
        match (subjects.index_unread(inputs, scope, id), in_hit) {
            (Err(_), Some(index)) => Ok(index),
            (unread, _) => unread,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1517-1530
/// The order in which NCBI's pairwise and query-anchored reports read one query's Seq-aligns
/// (`PrintOneResultSet`): those of `PrepareBlastUngappedSeqalign` where the search is ungapped
/// (`ungapped`), sorted where `-sorthits` or `-sorthsps` is above 0 (`sort`, of TBLASTX's
/// `tblastx`: `SortSeqalignForSortableFormat`, [`sorted_set_hits`]) before the description table
/// and the alignment display read them. The one order of the hits that the report reads and looks
/// up ([`ReadHits`]) and of the lookups of the object's scope (`SubjectScope::pairwise_rows`; line
/// RG-F3 item WKF-L3, review 7 L-1: cell `Sh2_0s`, NCBI BLAST+ 2.17.0 rc 0, twice).
#[derive(Clone, Copy)]
pub(super) struct ReportOrder {
    pub(super) ungapped: bool,
    pub(super) sort: ReportSort,
    pub(super) tblastx: bool,
}

impl ReportOrder {
    /// The Seq-aligns of the result set `set` in that order; `None` where the report ends in this
    /// query at its sort or before it ([`sorted_set_hits`]' `None`), before any lookup of its hits.
    pub(super) fn of_set<'a>(
        self,
        set: &[crate::report::serial::asn_types::view::V<'a>],
    ) -> Option<Vec<ReadAlign<'a>>> {
        let ungapped = self.ungapped && !set.is_empty();
        if !self.sort.sorts() {
            return Some(crate::report::serial::seqalign_read::read_set(
                set, ungapped,
            ));
        }
        let sorted = sorted_set_hits(iter_set(set, ungapped), self.sort, self.tblastx)?;
        Some(
            (sorted.groups.iter().flatten())
                .map(|&at| sorted.aligns[at])
                .collect(),
        )
    }
}

/// One query's Seq-aligns under `-sorthits` or `-sorthsps` and the report's sort of their hits
/// ([`sorted_set_hits`]).
struct SortedHits<'a> {
    /// The Seq-aligns in the set's order.
    aligns: Vec<ReadAlign<'a>>,
    /// The hits in the sorted order, each the indices in `aligns` of its Seq-aligns in their
    /// sorted order (`sorted_order`).
    groups: Vec<Vec<usize>>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
/// Under `-sorthits` or `-sorthsps`, one query's Seq-aligns `set` and their hits in the order of
/// the report's sort (`sorted_order`, of the reads that fail as the plan notes them,
/// `sorted_std_reads`), before any lookup of the planning. `None` only where the report ends in
/// the query, whose stops the planning decides: a Seq-id that does not read, a Disc-seg (line
/// RG-F3 item WKF, review R-WKF-1 H1), a range that LOSAT does not read, or a sort that does not
/// reach its end.
fn sorted_set_hits<'a>(
    set: impl Iterator<Item = ReadAlign<'a>>,
    sort: ReportSort,
    tblastx: bool,
) -> Option<SortedHits<'a>> {
    let mut aligns = Vec::new();
    let mut s_idxs: Vec<u32> = Vec::new();
    let mut failed = SortFailures::default();
    let mut previous: Option<&ParsedSeqId> = None;
    let mut matching = MatchingRuns::default();
    let mut hits = 0u32;
    for align in set {
        let id = align.seq_id(1).ok()?;
        if align.variant() == "disc" || align.seq_id(0).is_err() {
            return None;
        }
        match previous {
            Some(last) if compare(last, id) == Sic::Yes => matching.note_in_run(last, id),
            _ => {
                matching.note(id);
                hits += 1;
            }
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
        id_matches: matching.take(),
        failed: &failed,
        sort,
        tblastx,
    })?;
    Some(SortedHits {
        aligns,
        groups,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1007
/// Under `-sorthits` or `-sorthsps`, the Seq-aligns of one query's `set` that NCBI's report looks
/// up, in its order (`LookupOrder`): of the first hits (`counts`: of the description table, then
/// of the alignments of the sorted set) in the order of the report's sort ([`sorted_set_hits`]).
/// A Seq-align that the report never reads is not looked up, whatever it holds (scores or a
/// conversion that do not read: line WQA item D63, review r9m H1 and H2). `None` (every hit read)
/// where the report ends in the query. The order is given also for a query whose every hit is read
/// and whose ids do not `Match`: an id can find the sequence that another id of its line loaded.
fn sorted_read_hits<'a>(
    set: impl Iterator<Item = ReadAlign<'a>>,
    sort: ReportSort,
    tblastx: bool,
    counts: (usize, usize),
) -> Option<LookupOrder<'a>> {
    let sorted = sorted_set_hits(set, sort, tblastx)?;
    Some(LookupOrder::of(&sorted.aligns, &sorted.groups, counts))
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
        id_matches,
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
    let ids = id_matches.sorted_ids(aligns);
    let (groups, read) = crate::report::x_pairwise_par::QueryGroup::sorted_reads(
        s_idxs,
        &sort_scores(&values, sort),
        id_matches.reread(&ids),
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
/// columns (`HspScratch::columns`) and its rows' ranges as stored (`row_ranges`), which NCBI's
/// `-sorthits` columns, its HSP sorts and its query coverage read (`GetAlignmentLength`,
/// `GetSeqRange` need no Bioseq); a Seq-align that does not convert keeps 0 there: without a
/// sort NCBI never converts it, and under one `sorted_conversions` stops at it.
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
    let (length, [(q_start, q_end), (s_start, s_end)]) = align
        .dense_seg(context.translated == Some(Translated::Tblastx))
        .ok()
        .and_then(|ds| {
            let length = scratch.columns(&ds).ok()?;
            Some((length, row_ranges(align, Some(&ds))))
        })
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
    // (`HspCore::edge`): outfmt 0 skips the HSP. An HSP read without letters has no rows
    // (`build_query_hits`: every HSP of the query-anchored views, whose writer reads the Seq-aligns
    // itself, and of the checks before the report, `object_query_reads` and
    // `validate_object_hits`; and one that outfmt 0 does not show, or skips).
    let (rows, edge) = match letters {
        None => (None, core.edge),
        Some(letters) => match read_aln_rows(&core.aln, letters)? {
            Err(_) => (None, PairwiseEdge::NullbSkipTranslate),
            Ok(rows) => (Some((rows, letters)), core.edge),
        },
    };
    let (
        num_ident,
        query_case,
        positives,
        query_stored_gaps,
        subject_stored_gaps,
        query_seq,
        subject_seq,
    ) = if let Some((rows, letters)) = rows {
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

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-557
/// The columns (0-based) of the alignment `aln` (the map whose row `letters` of `row` is,
/// `read_aln_rows`) where the row shows a residue as the gap character (`-`): a `-` in a segment
/// where the row has letters (`row_letters::shown_gap_columns`, as BLASTN's search finds them
/// from its edit script). Among them a position that the row's Bioseq does not hold: a found
/// record shorter than the Seq-align's row, as a database's record of an archive query's Seq-id.
/// `x_FillLocList` places a mask by the map (`GetAlnPosFromSeqPos`, the row's starts and
/// lengths), where these columns are residues (`blast_engine::set_row_masks`). The segments are
/// the map's, in its order: those of the Dense-seg reversed where its first strand is minus
/// (`hsp_core`, a minus-strand BLASTN HSP). `residue_gaps` scans the letters so only for a row
/// whose letters can be `-` (a row of width 3, or one whose `RowSequence::gap_letters` is set); a
/// row of width 1 whose letters cannot be `-` takes its columns from the fills of
/// `AlnMap::whole_aln_row` (`AlnRows::fills`), which debug builds check against this scan.
fn stored_gap_columns(aln: &AlnMap<'_>, letters: &[u8], row: usize) -> ColumnRuns {
    crate::report::row_letters::shown_gap_columns(letters, aln.letter_segments(row))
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
        self.loop_error(error, crate::cli::NativeError::of_writer)
    }

    /// The run's error of a writer's `error`: the stream's where it failed, the archive loop's
    /// `catch` of a serial exception, and `other`'s of every other error.
    fn loop_error(
        &self,
        error: io::Error,
        other: impl FnOnce(io::Error) -> anyhow::Error,
    ) -> anyhow::Error {
        match self.failed.borrow_mut().take() {
            Some(failed) => failed,
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:517-521
            // A serial exception that a writer raises (`CInvalidChoiceSelection` of a subject's
            // load that throws, `HitLoads::of_throws`) is the loop's `catch`: an invalid archive.
            None => match crate::ncbi_exception::NcbiException::of_io_error(&error) {
                Some(exception) if super::archive::is_serial_exception(exception) => {
                    super::archive::invalid_archive()
                }
                _ => other(error),
            },
        }
    }

    /// The run's error of the error `error` of the writer of the object's rows `rows`
    /// (`write_query_range`), as `error_of`'s, but BLASTX's and TBLASTN's other errors in the one map
    /// of their writers' stops that their searches use (`report::pairwise::empty_rows_stop`:
    /// NCBI's exception at an HSP with empty rows, LOSAT's refusal of a section whose merge NCBI
    /// frees a segment in).
    fn rows_error_of(&self, error: io::Error, rows: Option<Translated>) -> anyhow::Error {
        let program = match rows {
            Some(Translated::Blastx) => crate::blastinput::app::Program::Blastx,
            Some(Translated::Tblastn) => crate::blastinput::app::Program::Tblastn,
            _ => return self.error_of(error),
        };
        self.loop_error(error, |error| empty_rows_stop(error, program.name()))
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
