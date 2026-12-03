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
use std::collections::{HashMap, HashSet};
use std::io::{self, Write};
use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::refusals::{Refusal, PAIRWISE_FORMATS};
use super::tabular::{
    database_load, formatter_matrix, load_texts_of, prefetch_object, prefetches, query_sets_taxon,
    read_bioseq, read_bioseq_map, set_titles, BioseqRecords, LetterCache, LetterEnd, LoadsAt,
    ObjectInputs, QueryEntry, ReportSink, ScopeBioseqs, SubjectSource, Subjects,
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
use crate::report::archive::read::options::EProgram;
use crate::report::archive::read::request::{Queries, Request};
use crate::report::archive::read::results::{MaskRange, Results};
use crate::report::archive::read::Stop;
use crate::report::db_subject::{rank_joins_as_copy, HitLoad, HitLoads, ParsedSubject};
use crate::report::defline::SourceTaxname;
use crate::report::hit_sort::ReportSort;
use crate::report::ostream::{ReportWrite, Site};
use crate::report::pairwise::psiblast_round::{
    write_psiblast_epilog, write_psiblast_round_report, ReportRound,
};
use crate::report::pairwise::{
    blastn_section_hsps, blastp_section_aborts, blastp_section_frees, scan_mode_definition_bytes,
    section_aborts, write_blastn_pairwise_prolog, write_blastn_pairwise_report,
    write_blastp_pairwise_prolog, write_blastp_pairwise_window, Ancillary, BlastnIntro,
    BlastnPairwiseQuery, BlastnPairwiseReport, BlastpPairwiseQuery, BlastpPairwiseReport,
    PairwiseConfig, PairwiseDatabase, PairwiseEdge, PairwiseHit, PairwiseView,
};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::query_anchored::{fill_seqid, pair_plus, Denseg, Mask, ReportSequences, SeqKey};
use crate::report::query_warnings::QueryWarnings;
use crate::report::serial::seqalign::{Segments, Strand};
use crate::report::serial::seqalign_read::{read_set, AlnScores, PairDenseg, ReadAlign, ReadStop};
use crate::report::tabular_seqalign::{GeneticCodes, RowLetters};
use crate::seqdb::{RebuildDna, SeqType};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::id_scope::Finds;
use crate::seqid::ParsedSeqId;
use crate::stats::tables::KarlinParams;

/// The programs whose Seq-aligns the pairwise and query-anchored formats write: those of one
/// Dense-seg or Dense-diag per HSP (blastn's tasks, blastp, PSI-BLAST, DELTA-BLAST, PHI-BLAST of
/// a protein query, RPS-BLAST); the translated programs stay refused by name until their Std-seg
/// pairwise support lands.
pub(super) fn pairwise_covered(program: EProgram) -> bool {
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

/// The refusal of a form that the pairwise format does not write yet.
fn refused(what: &str) -> anyhow::Error {
    super::tabular::refused_in(PAIRWISE_FORMATS, what)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4092-4095
/// Refuses a subject Bioseq shown as a record whose protein title of punctuation NCBI's
/// `x_CleanAndCompress` reads past the end of (NCBI BLAST+ 2.17.0 crashes in outfmt 0).
pub(crate) fn check_bioseq_record_title(title: &[u8], protein: bool) -> Result<()> {
    let reads_past_end = protein
        && [false, true].into_iter().any(|leave_prefix| {
            crate::report::defline::generate_defline(title, true, leave_prefix)
                .is_ok_and(|defline| defline.reads_past_end)
        });
    if reads_past_end {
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
        LetterEnd::Exception(_) => {
            refused("a sequence whose letters NCBI BLAST+'s alignment display cannot read")
        }
    }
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

/// One query's Seq-aligns as the report reads them, and its per-query subject runs
/// (`CDisplaySeqalign`'s and `CShowBlastDefline`'s grouping, showalign.cpp:1972-1975): each entry
/// of `runs` is the source index (`Subjects::sources`) for that query-local subject index `s_idx`.
/// `query_id` is the query's Seq-id in its first Seq-align and each entry of `run_ids` the
/// subject's in the first Seq-align of that run: the rows' Seq-ids, which `x_FillLocList` compares
/// with the masks' (`query_masks`, `row_pairs`, `ReportSequences::subject_seq_id`).
struct PlannedQuery<'a> {
    aligns: Vec<(ReadAlign<'a>, u32)>,
    runs: Vec<u32>,
    query_id: Option<&'a ParsedSeqId>,
    run_ids: Vec<&'a ParsedSeqId>,
    /// Whether `table_steps` held and `table_end` was deferred because the query had neither
    /// discontinuous segments nor a `table_hsp_num` error (`validate_object_hits` validates every
    /// `Dense-seg` and `scores` on normal queries; any stop or error replays `table_end`).
    table_unchecked: bool,
    /// `subjects.sources.len()` before this query was planned, for truncating on a deferred stop.
    sources_before: usize,
}

impl PlannedQuery<'_> {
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

/// The values of one source as the writers read them (by source index).
struct SourceShown {
    title: Arc<[u8]>,
    parsed: Option<Arc<ParsedSubject>>,
    source: SourceTaxname,
    length: usize,
    /// A database sequence's OID.
    oid: Option<crate::seqdb::Oid>,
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
    if !pairwise_covered(options.program) {
        return Err(refused(
            "a translated search or a program other than blastn, blastp, psiblast, deltablast, \
             PHI-BLAST of a protein query and rpsblast",
        ));
    }
    if matches!(request.queries, Queries::SeqLocList(_)) {
        return Err(refused(
            "queries given as locations, whose sequences NCBI BLAST+ reads from the database",
        ));
    }
    if set_titles(&request.queries) {
        return Err(refused("a title on the Bioseq-set of the queries"));
    }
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

    let queries: Vec<QueryEntry<'_>> = request
        .queries
        .bioseqs()
        .into_iter()
        .map(|bioseq| QueryEntry::new(bioseq, inputs.believe))
        .collect();
    let subject_bioseqs = request.subject.bioseqs();
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let scope = ScopeBioseqs::new(&queries, &subject_bioseqs);
    let mut subjects = Subjects::default();

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 725-786
    // `BlastFormatter_PreFetchSequenceData` as the tabular driver reads it (`tabular`).
    // (No maps: the pairwise report refuses a Bioseq declaring 4294967295 letters,
    // `read_bioseq_map`.)
    let prefetches = prefetch_limit
        .as_ref()
        .is_ok_and(|limit| prefetches(*limit, sets));
    let prefetched =
        prefetches && prefetch_object(sets, alignments, &mut subjects, inputs, &scope, None)?;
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
    let mut planned: Vec<PlannedQuery<'_>> = Vec::with_capacity(sets.len());
    let mut stopped: Option<(usize, anyhow::Error)> = None;
    let num_descriptions = formatting.counts.num_descriptions;
    'queries: for (q, set) in sets.iter().enumerate() {
        let sources_before = subjects.sources.len();
        let all = read_set(&alignments[set.clone()], ungapped && !set.is_empty());
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
        // Whether the description table runs: not under matrix-only scoring, nor where the first
        // of the query's Seq-aligns after the sort of `-sorthits` or `-sorthsps` is `type global`
        // (`s_IsGlobalSeqAlign`). The sort's order is not followed here: with a sort, where any
        // is (only NCBI's alignment display, or a comparison of the sort, reads the segments).
        let table_runs = !matrix_only
            && if sort.sorts() {
                !all.iter().any(ReadAlign::is_global)
            } else {
                !all.first().is_some_and(ReadAlign::is_global)
            };
        let mut aligns = Vec::with_capacity(all.len());
        let mut runs: Vec<u32> = Vec::new();
        let (mut first_query_id, mut run_ids) = (None, Vec::new());
        let mut previous: Option<(&ParsedSeqId, usize)> = None;
        // The runs of subject ids among the query's Seq-aligns before this one.
        let mut runs_before = 0usize;
        // Whether the query has discontinuous segments, and whether a run that the description
        // table does not read holds some (only NCBI's alignment display reads those).
        let mut has_disc = false;
        let mut display_disc = false;
        // The runs that the description table has read without a stop (`table_end`), where it
        // runs and the sort does not read every Seq-align first. On ordinary Dense-seg queries
        // without discontinuous segments or a failing `table_hsp_num`, `table_end` is deferred:
        // `validate_object_hits` checks every Dense-seg and score once, and any stop or error
        // replays `table_end` in NCBI's order.
        let table_steps = table_runs && !sort.sorts();
        let mut check_table_eager = false;
        let mut table_read = 0usize;
        // Replays any deferred `table_end` on earlier queries and on already-completed runs of
        // this query (`0..until`) before an error or stop in this query takes effect.
        macro_rules! catch_up_tables {
            ($until:expr) => {{
                if let Some((q_stop, end)) = check_planned_tables(&mut planned, num_descriptions)? {
                    subjects.sources.truncate(planned[q_stop].sources_before);
                    planned.truncate(q_stop);
                    stopped = Some((q_stop, end));
                    break 'queries;
                }
                if table_steps {
                    if let Some(end) = table_end(
                        &aligns,
                        &mut table_read,
                        $until,
                        num_descriptions,
                        &mut display_disc,
                    )? {
                        subjects.sources.truncate(sources_before);
                        stopped = Some((q, end));
                        break 'queries;
                    }
                }
            }};
        }
        for align in all {
            if align.variant() == "std" {
                catch_up_tables!(runs.len().saturating_sub(1));
                return Err(refused("Std-seg Seq-aligns (those of a translated search)"));
            }
            let read_by_table = sort.sorts() || runs_before.saturating_sub(1) < num_descriptions;
            let query_id = match align.seq_id(0) {
                Ok(id) => id,
                Err(stop) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    stopped = Some((q, ids_stop(stop, read_by_table)?));
                    break 'queries;
                }
            };
            // The query's Bioseq, or the earlier one equal to it that the scope finds for both.
            if !scope.query_matches_bioseq(query_id, q) {
                catch_up_tables!(runs.len().saturating_sub(1));
                return Err(refused(
                    "a query id that names another query Bioseq of the request, or none, or \
                     several",
                ));
            }
            let id = match align.seq_id(1) {
                Ok(id) => id,
                Err(stop) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    stopped = Some((q, ids_stop(stop, read_by_table)?));
                    break 'queries;
                }
            };
            let source = match subjects.index_of(inputs, &scope, id) {
                Ok(source) => source,
                Err(error) => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    return Err(error);
                }
            };
            let (s_idx, new_run) = match previous {
                Some((previous_id, _)) if compare(previous_id, id) == Sic::Yes => {
                    (runs.len() - 1, false)
                }
                Some((_, previous_source)) if previous_source == source => {
                    catch_up_tables!(runs.len().saturating_sub(1));
                    return Err(refused(
                        "consecutive Seq-aligns of one subject under different ids, which NCBI \
                         BLAST+ shows as two subjects",
                    ));
                }
                _ => {
                    runs.push(source as u32);
                    run_ids.push(id);
                    runs_before += 1;
                    (runs.len() - 1, true)
                }
            };
            first_query_id.get_or_insert(query_id);
            previous = Some((id, source));
            if align.variant() == "disc"
                || (new_run
                    && table_steps
                    && !check_table_eager
                    && s_idx < num_descriptions
                    && align.table_hsp_num().is_err())
            {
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
            aligns.push((align, s_idx as u32));
        }
        if table_steps && check_table_eager {
            catch_up_tables!(runs.len());
        } else if has_disc {
            if let Some((q_stop, end)) = check_planned_tables(&mut planned, num_descriptions)? {
                subjects.sources.truncate(planned[q_stop].sources_before);
                planned.truncate(q_stop);
                stopped = Some((q_stop, end));
                break 'queries;
            }
            if table_runs {
                subjects.sources.truncate(sources_before);
                stopped = Some((q, disc_sorted_end(&aligns, &runs, num_descriptions, sort)?));
                break 'queries;
            }
            display_disc = true;
        }
        if display_disc {
            if let Some((q_stop, end)) = check_planned_tables(&mut planned, num_descriptions)? {
                subjects.sources.truncate(planned[q_stop].sources_before);
                planned.truncate(q_stop);
                stopped = Some((q_stop, end));
                break 'queries;
            }
            return Err(disc_display_refusal());
        }
        planned.push(PlannedQuery {
            aligns,
            runs,
            query_id: first_query_id,
            run_ids,
            table_unchecked: table_steps && !check_table_eager && !has_disc,
            sources_before,
        });
    }

    // The values of each source as the writers show them, checked as the search programs check
    // the subjects that their reports show, and pre-pass validation of all HSPs, Bioseq/database
    // letter reads, and query-anchored abort conditions before writing the object's first byte.
    // On an error while any query's `table_end` was deferred, replay `table_end` in NCBI's order:
    // if an earlier query's description table stops first, truncate to it and validate once more.
    let db = inputs.database.map(|(_, db)| db);
    let taxdb_found = db.is_some_and(|db| inputs.taxdb.found(db));
    let mut letters = LetterCache::new(inputs.formats());
    let mut scratch = HspScratch::new();
    let codes = GeneticCodes::new(1, 0);
    let (shown, load_texts, query_masks) = loop {
        let validated = (|| -> Result<_> {
            let mut records = BioseqRecords::of(
                &subjects.sources,
                &scope,
                inputs.believe,
                inputs.database.is_some(),
                false,
                query_sets_taxon(&request.queries),
                inputs.formats(),
            )?;
            let mut shown: Vec<SourceShown> = Vec::with_capacity(subjects.sources.len());
            for (at, source) in subjects.sources.iter_mut().enumerate() {
                shown.push(source_shown(
                    source,
                    at,
                    &mut records,
                    &scope,
                    db,
                    protein_subjects,
                    taxdb_found,
                    formatting.show_gis,
                )?);
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:913-917
            // Every subject of a query may print a description line (a superset of those that the
            // counts show: the refusal is the same); checked once per unique subject source.
            {
                let source_parsed: Vec<Option<Arc<ParsedSubject>>> =
                    shown.iter().map(|source| source.parsed.clone()).collect();
                let reported = |q: usize| -> Vec<u32> {
                    let mut found = planned[q].runs.clone();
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
            }
            // The texts of the loads of the database subjects at the prefetch (`tabular`'s rule);
            // the subjects that it does not load (PRE_FETCH_SEQS_LIMIT, or Seq-aligns that NCBI
            // BLAST+'s prefetch cannot read) write theirs where the report reads them
            // (`query_reads`).
            let load_texts = load_texts_of(
                inputs,
                &subjects.sources[..prefetched_subjects],
                LoadsAt::Prefetch,
            )?;
            let query_masks = query_masks(&queries, sets, pairwise.masks, &planned)?;
            validate_object_hits(
                &planned,
                &queries,
                &subject_bioseqs,
                &subjects.sources,
                &shown,
                &scope,
                inputs,
                db,
                &mut letters,
                &mut scratch,
                &codes,
                view,
                formatting.formatting.report_sort(),
                formatting.counts.num_alignments,
                nucleotide,
                ungapped,
                matrix,
            )?;
            Ok((shown, load_texts, query_masks))
        })();
        match validated {
            Ok(ready) => break ready,
            Err(error) => {
                if let Some((q_stop, end)) = check_planned_tables(&mut planned, num_descriptions)? {
                    subjects.sources.truncate(planned[q_stop].sources_before);
                    planned.truncate(q_stop);
                    stopped = Some((q_stop, end));
                    continue;
                }
                return Err(error);
            }
        }
    };

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1947-1955
    // A subject that the prefetch does not load is loaded where the report reads it first in the
    // run (its description line, else its alignment's heading), after the prefetch's loads and
    // the reports before: the texts of those loads, by query, as the search programs place them
    // (`QueryGroup::read_order` of the writer's rows, groups and sort; `subject_read_texts`).
    let mut query_reads = Vec::new();
    if let Some(db) = db.filter(|db| {
        subjects.sources.len() > prefetched_subjects && inputs.taxdb.subject_reads_can_post(db)
    }) {
        let reading = view.reading(
            formatting.formatting.report_sort(),
            formatting.counts.shown(),
        );
        let mut loaded = vec![false; subjects.sources.len()];
        let mut hits = Vec::new();
        for (q, pq) in planned.iter().enumerate() {
            build_query_hits(
                q,
                pq,
                &queries,
                &subjects.sources,
                &shown,
                &scope,
                inputs,
                &codes,
                &mut letters,
                &mut scratch,
                nucleotide,
                matrix,
                false,
                &mut hits,
            )?;
            let parsed: Vec<Option<Arc<ParsedSubject>>> = pq
                .runs
                .iter()
                .map(|&at| shown[at as usize].parsed.clone())
                .collect();
            let reads = crate::report::x_pairwise_par::QueryGroup::read_order(
                hits.iter().map(|hit| (hit.hit.s_idx, hit)),
                |hit| crate::report::hit_sort::HspScores::of(hit),
                |previous, s_idx| rank_joins_as_copy(&parsed, previous as usize, s_idx as usize),
                reading,
                false,
                None,
            )
            .subjects();
            let loads: Vec<_> = reads
                .into_iter()
                .filter_map(|key| {
                    let at = pq.runs[key] as usize;
                    let first =
                        at >= prefetched_subjects && !std::mem::replace(&mut loaded[at], true);
                    let (ordinal, parsed) = database_load(&subjects.sources[at])?;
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
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:90, 224
    let html = formatting.html;
    let links = crate::blastinput::app::html_links_of(
        html,
        None,
        program_type.subject_nucleotide,
        inputs.database.map(|(name, _)| name),
        &[inputs.choice.number],
    )?;
    let mut config = PairwiseConfig {
        line_length: formatting.formatting.line_length(),
        show_frame: false,
        program: program.to_string(),
        protein_matrix: matrix,
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:423-424
        sort,
        view,
        // Populated per query when `-html` is set (reusing the same `links` so `InitConfig`
        // tracks its first call across queries).
        html: links
            .as_ref()
            .map(|links| crate::report::html_ids::HtmlReport::new(links, std::iter::empty())),
        unreadable_query: None,
        // The round's heading is the formatter's own (`write_query_preamble` of psiblast's
        // and deltablast's archives); it writes no domain search section.
        section: None,
    };
    let query_titles: Vec<Arc<[u8]>> = queries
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
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:131-154
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:533-552
    // The database as it is now, or the `-subject` Bioseqs (`FillScanModeBlastDbInfo`: their
    // number and their total length cast to an `int`, no name).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:363-370,402-416
    // The formatter's database lines carry the archive's filtering algorithm (`Masked using:`),
    // which `opened_database` found in every name's database.
    let filtering = options.db_filtering_algorithm_id.filter(|&id| id != -1);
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
    let gapped_karlin = ancillary.gapped.unwrap_or(KarlinParams {
        lambda: 0.0,
        k: 0.0,
        h: 0.0,
        alpha: 0.0,
        beta: 0.0,
    });
    let mut blastn_report = nucleotide.then(|| BlastnPairwiseReport {
        intro: BlastnIntro {
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:417-418
            megablast: options.program == EProgram::Megablast,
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
    let blastp_queries: Vec<BlastpPairwiseQuery> = if !nucleotide {
        queries
            .iter()
            .map(|query| BlastpPairwiseQuery {
                query_name: Vec::new(),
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
    let round_number = match inputs.iteration {
        Ok(Some(number)) => number,
        _ => 0,
    };

    // `PrintProlog`; the prefetch (its variable read, its warning and the texts of its loads);
    // each query's `PrintOneResultSet` (psiblast's round number read at the first: a
    // `Web_StepNumber` that is no integer throws there, `GetPsiNumberOfIterations`); the epilog.
    write_prolog(
        &mut out,
        &config,
        &mut warnings,
        blastn_report.as_ref(),
        &blastp_report,
        database.as_ref(),
    )
    .map_err(|error| cell.error_of(error))?;
    // A value that is no integer ends the run after the prolog.
    prefetch_limit?;
    if prefetches && !prefetched {
        cell.post(&prefetch_warning_of(None));
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
    // The prefetch's first look-up of a subject by its Seq-id builds the OID list of a
    // database whose constructor did not (`tabular`'s rule).
    if prefetched {
        let result = cell.sink.borrow_mut().lookup(&mut Vec::new());
        cell.keep(result).map_err(|error| cell.error_of(error))?;
    }
    cell.post(&load_texts);
    if psi_task && inputs.iteration.is_err() && !sets.is_empty() {
        return Err(super::archive::invalid_archive());
    }

    let write_end = match &stopped {
        Some((q, _)) => *q,
        None => planned.len(),
    };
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
            &blastp_report,
            &blastp_queries,
            &query_titles,
            &[],
            &[],
            &[],
            database.as_ref(),
            psi_task,
            round_number,
            None,
            None,
        )
        .map_err(|error| cell.error_of(error))?;
        return Ok(());
    }

    let mut q_hits: Vec<PairwiseHit> = Vec::new();
    let mut q_subject_titles: Vec<Arc<[u8]>> = Vec::new();
    let mut q_run_parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
    let mut q_subject_sources: Vec<SourceTaxname> = Vec::new();
    let mut q_html_masks: Option<Vec<crate::report::query_anchored::HspMasks>> =
        (view == PairwiseView::Pairwise && html).then(Vec::new);
    let empty_subject_masks = [HashMap::new(), HashMap::new()];

    for (q, pq) in planned[..write_end].iter().enumerate() {
        q_subject_titles.clear();
        q_subject_titles.extend(
            pq.runs
                .iter()
                .map(|&at| Arc::clone(&shown[at as usize].title)),
        );
        q_run_parsed.clear();
        q_run_parsed.extend(pq.runs.iter().map(|&at| shown[at as usize].parsed.clone()));
        q_subject_sources.clear();
        q_subject_sources.extend(pq.runs.iter().map(|&at| shown[at as usize].source.clone()));
        if let Some(report) = blastn_report.as_mut() {
            std::mem::swap(&mut report.parsed_subjects, &mut q_run_parsed);
            std::mem::swap(&mut report.subject_sources, &mut q_subject_sources);
            report.subject_oids = db.map(|db| {
                pq.runs
                    .iter()
                    .map(|&at| shown[at as usize].oid.unwrap_or_else(|| db.oid(0)).get())
                    .collect()
            });
        }
        if let Some(links) = &links {
            let shown_ref = &shown;
            config.html = Some(
                crate::report::html_ids::HtmlReport::new(
                    links,
                    db.into_iter().flat_map(|db| {
                        pq.runs
                            .iter()
                            .map(move |&at| shown_ref[at as usize].oid.unwrap_or_else(|| db.oid(0)))
                    }),
                )
                // A Bioseq's local id `Subject_N` (NCBI's anchor and id link) is the search's.
                .with_record_ids(
                    pq.runs
                        .iter()
                        .map(|&at| {
                            shown_ref[at as usize]
                                .parsed
                                .as_deref()
                                .filter(|subject| subject.shown_as_record())
                                .map(|subject| subject.alignment_id().clone())
                        })
                        .collect(),
                ),
            );
        }

        build_query_hits(
            q,
            pq,
            &queries,
            &subjects.sources,
            &shown,
            &scope,
            inputs,
            &codes,
            &mut letters,
            &mut scratch,
            nucleotide,
            matrix,
            view == PairwiseView::Pairwise,
            &mut q_hits,
        )?;
        if view == PairwiseView::Pairwise {
            if let Some(masks) = q_html_masks.as_mut() {
                masks.clear();
            }
            let pairs = pq.row_pairs(q, &q_hits, !query_masks[q].is_empty());
            crate::algorithm::blastp::blast_engine::set_row_masks(
                &mut q_hits,
                Some(query_masks.as_slice()),
                [&empty_subject_masks[0], &empty_subject_masks[1]],
                &pairs,
                q_html_masks.as_mut(),
            );
        }

        let epilog = stopped.is_none() && q + 1 == write_end;
        let q_sequences = if view != PairwiseView::Pairwise {
            Some(QueryArchiveSequences::new(
                q,
                &queries,
                &subject_bioseqs,
                &subjects.sources,
                pq,
                &shown,
                db,
                &query_masks,
                formatting.show_gis,
            )?)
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
            &blastp_report,
            &blastp_queries,
            &query_titles,
            &q_subject_titles,
            &q_run_parsed,
            &q_subject_sources,
            database.as_ref(),
            psi_task,
            round_number,
            anchored,
            q_html_masks.as_deref(),
        );
        if let Some(report) = blastn_report.as_mut() {
            std::mem::swap(&mut report.parsed_subjects, &mut q_run_parsed);
            std::mem::swap(&mut report.subject_sources, &mut q_subject_sources);
        }
        written.map_err(|error| cell.error_of(error))?;
        q_hits.clear();
    }

    let Some((q, error)) = stopped else {
        return Ok(());
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1494
    // The queries before, then the start of the report of the query whose Seq-align throws.
    crate::report::pairwise::write_query_preamble(
        &mut out,
        psi_task.then_some(crate::report::pairwise::SectionHeading::Round(round_number)),
        &queries[q].title,
        usize::try_from(queries[q].length).unwrap_or(0),
        config.html.is_some(),
    )
    .and_then(|()| out.flush())
    .map_err(|error| cell.error_of(error))?;
    Err(error)
}

/// Writes the object's prolog (`write_blastn_pairwise_prolog` or `write_blastp_pairwise_prolog`).
fn write_prolog(
    out: &mut StreamOut<'_, '_>,
    config: &PairwiseConfig,
    warnings: &mut QueryWarnings<'_>,
    blastn_report: Option<&BlastnPairwiseReport>,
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
/// epilog) through the program's own writer, appending the epilog when `epilog` is set.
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
    blastp_report: &BlastpPairwiseReport,
    blastp_queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: &[Arc<[u8]>],
    run_parsed: &[Option<Arc<ParsedSubject>>],
    subject_sources: &[SourceTaxname],
    database: Option<&PairwiseDatabase>,
    psi_task: bool,
    round_number: u32,
    anchored: Option<&dyn ReportSequences>,
    row_masks: Option<&[crate::report::query_anchored::HspMasks]>,
) -> io::Result<()> {
    if let Some(report) = blastn_report {
        report.epilog = epilog;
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
        );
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
        blastp_report,
        None,
        database,
        None,
        Some(warnings),
        epilog,
        None,
        anchored,
        row_masks,
        loads,
    )
}

/// Validates every HSP, Bioseq/database letter read, and query-anchored abort condition before the
/// object's first output byte, dropping temporary buffers after each HSP/query so peak memory
/// does not scale with the whole object's alignment rows.
#[allow(clippy::too_many_arguments)]
fn validate_object_hits<'r>(
    planned: &[PlannedQuery<'_>],
    queries: &[QueryEntry<'r>],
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
    num_alignments: usize,
    nucleotide: bool,
    ungapped: bool,
    matrix: ScoringMatrix,
) -> Result<()> {
    // The request's Bioseqs that the rows read, each checked whole once before its first row
    // (`read_bioseq_map`: a read that throws is refused), by `(kind, index)`: 0 a query, 1 a
    // `-subject` Bioseq.
    let mut read_bioseqs: HashSet<(u8, usize)> = HashSet::new();
    let mut check_read = |key: (u8, usize)| -> Result<()> {
        if !read_bioseqs.insert(key) {
            return Ok(());
        }
        let (bioseq, what) = match key {
            (0, at) => (
                queries[at].bioseq().expect("a query Bioseq"),
                "a query Bioseq",
            ),
            (_, at) => (subject_bioseqs[at], "a -subject Bioseq"),
        };
        read_bioseq_map(bioseq, what)
            .map(drop)
            .map_err(unread_letters)
    };
    let db_err = |error| crate::algorithm::common::database::database_error(error, PROGRAM);
    let mut checked_prot: Vec<bool> = vec![false; sources.len()];
    let mut checked_nucl: Vec<Option<(u32, u32)>> = vec![None; sources.len()];
    let mut zero_len_queries: Vec<bool> = vec![false; planned.len()];

    for (q, pq) in planned.iter().enumerate() {
        for (align, s_idx) in &pq.aligns {
            let source_at = pq.runs[*s_idx as usize] as usize;
            let source = &sources[source_at];
            let ds = align.pair_dense_seg().map_err(read_stop)?;
            let range = subject_range(&ds);
            check_read((0, q))?;
            match *source {
                SubjectSource::Bioseq(at) => check_read((1, at))?,
                SubjectSource::Query(at) => check_read((0, at))?,
                SubjectSource::Database { ordinal, .. } => {
                    if let (Some((from, to)), Some(db)) = (range, db) {
                        if db.seqtype() == SeqType::Protein {
                            if !checked_prot[source_at] {
                                db.read_sequence(ordinal).map_err(db_err)?;
                                checked_prot[source_at] = true;
                            }
                        } else {
                            let covers = checked_nucl[source_at]
                                .is_some_and(|(lo, hi)| lo <= from && to <= hi);
                            if !covers {
                                let ambiguity = db
                                    .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
                                    .map_err(db_err)?;
                                let length = ambiguity.length();
                                let lo = (from as usize).min(length);
                                let hi = (to as usize).saturating_add(1).min(length);
                                if lo < hi {
                                    db.loader_iupac_range_with(ordinal, lo, hi, &ambiguity)
                                        .map_err(db_err)?;
                                }
                                checked_nucl[source_at] = Some(match checked_nucl[source_at] {
                                    Some((old_lo, old_hi)) => (old_lo.min(from), old_hi.max(to)),
                                    None => (from, to),
                                });
                            }
                        }
                    }
                }
            }
            let core = hsp_core(align, &ds, nucleotide, scratch).map_err(read_stop)?;
            if core.aln.width(0) == 3 || core.aln.width(1) == 3 {
                let plus = pair_plus(ds.strands, ds.first_minus);
                let row_letters = letters
                    .letters(
                        range,
                        Some(plus),
                        codes,
                        scope,
                        inputs,
                        source,
                        (q, &scope.queries[q]),
                    )
                    .map_err(unread_letters)?;
                for row in [0usize, 1] {
                    read_aln_row(&core.aln, row, &row_letters).map_err(read_stop)?;
                }
            }
            if core.length == 0 {
                zero_len_queries[q] = true;
            }
        }
    }

    if view != PairwiseView::Pairwise {
        // Query-anchored reports read every query Bioseq's letters (including queries without
        // hits).
        for q in 0..queries.len() {
            check_read((0, q))?;
        }
        let mut q_hits: Vec<PairwiseHit> = Vec::new();
        let mut q_subject_titles: Vec<Arc<[u8]>> = Vec::new();
        for (q, pq) in planned.iter().enumerate() {
            let has_self_hit = pq
                .runs
                .iter()
                .any(|&at| matches!(sources[at as usize], SubjectSource::Query(idx) if idx == q));
            let check_frees = ungapped && !nucleotide && zero_len_queries[q];
            if !has_self_hit && !check_frees {
                continue;
            }
            q_subject_titles.clear();
            q_subject_titles.extend(
                pq.runs
                    .iter()
                    .map(|&at| Arc::clone(&shown[at as usize].title)),
            );
            build_query_hits(
                q,
                pq,
                queries,
                sources,
                shown,
                scope,
                inputs,
                codes,
                letters,
                scratch,
                nucleotide,
                matrix,
                false,
                &mut q_hits,
            )?;
            refuse_anchored_aborts(
                view,
                report_sort,
                num_alignments,
                q,
                &pq.runs,
                sources,
                &q_hits,
                &q_subject_titles,
                nucleotide,
                check_frees,
                has_self_hit,
            )?;
            q_hits.clear();
        }
    }
    Ok(())
}

/// Builds `out` with the `PairwiseHit`s for a single query `q`. When `with_rows` is `false`
/// (query-anchored formats `1`–`4` and abort pre-checks), row strings are not decoded because
/// query-anchored writers read sequences through `ReportSequences` and sorting/tables read
/// `seqalign_num_ident` and `gap_info`.
#[allow(clippy::too_many_arguments)]
fn build_query_hits<'r>(
    q: usize,
    pq: &PlannedQuery<'_>,
    queries: &[QueryEntry<'r>],
    sources: &[SubjectSource],
    shown: &[SourceShown],
    scope: &ScopeBioseqs<'_, 'r>,
    inputs: &ObjectInputs<'_>,
    codes: &GeneticCodes,
    letters: &mut LetterCache<'r>,
    scratch: &mut HspScratch,
    nucleotide: bool,
    matrix: ScoringMatrix,
    with_rows: bool,
    out: &mut Vec<PairwiseHit>,
) -> Result<()> {
    out.clear();
    out.reserve(pq.aligns.len());
    let query_length = usize::try_from(queries[q].length).unwrap_or(0);
    for (align, s_idx) in &pq.aligns {
        let source_at = pq.runs[*s_idx as usize] as usize;
        let source = &sources[source_at];
        let ds = align.pair_dense_seg().map_err(read_stop)?;
        let context = HitContext {
            nucleotide,
            matrix,
            query_length,
            subject_length: shown[source_at].length,
            title: &shown[source_at].title,
        };
        let hit = if with_rows {
            let range = subject_range(&ds);
            let plus = pair_plus(ds.strands, ds.first_minus);
            let row_letters = letters
                .letters(
                    range,
                    Some(plus),
                    codes,
                    scope,
                    inputs,
                    source,
                    (q, &scope.queries[q]),
                )
                .map_err(unread_letters)?;
            pairwise_hit(
                align,
                &ds,
                q as u32,
                *s_idx,
                &context,
                Some(&row_letters),
                scratch,
            )
            .map_err(read_stop)?
        } else {
            pairwise_hit(align, &ds, q as u32, *s_idx, &context, None, scratch)
                .map_err(read_stop)?
        };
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
fn table_reads(run: &[(ReadAlign<'_>, u32)]) -> std::result::Result<bool, ReadStop> {
    let Some((first, _)) = run.first() else {
        return Ok(false);
    };
    if first.table_hsp_num()? != 0 {
        return Ok(false);
    }
    first.scores()?;
    for (n, (align, _)) in run.iter().enumerate() {
        align.row_range(0)?;
        align.row_range(1)?;
        if n == 0 {
            align.row_strand(0)?;
            align.row_strand(1)?;
        }
    }
    for (align, _) in run {
        align.dense_seg(false)?;
        align.scores()?;
    }
    Ok(true)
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
            &mut table_read,
            pq.runs.len(),
            num_descriptions,
            &mut display_disc,
        )? {
            return Ok(Some((q, end)));
        }
    }
    Ok(None)
}

fn table_end(
    aligns: &[(ReadAlign<'_>, u32)],
    table_read: &mut usize,
    until: usize,
    num_descriptions: usize,
    display_disc: &mut bool,
) -> Result<Option<anyhow::Error>> {
    while *table_read < until.min(num_descriptions) {
        let at = *table_read;
        let from = aligns.partition_point(|&(_, s_idx)| (s_idx as usize) < at);
        let to = aligns.partition_point(|&(_, s_idx)| (s_idx as usize) <= at);
        let run = &aligns[from..to];
        match table_reads(run) {
            Err(ReadStop::Stop(
                stop @ (Stop::Exception(_)
                | Stop::InvalidSelection { .. }
                | Stop::Unassigned { .. }),
            )) => return Ok(Some(super::archive::stop_error(stop))),
            Err(other) => return Err(read_stop(other)),
            Ok(read) => {
                *display_disc |= !read && run.iter().any(|(align, _)| align.variant() == "disc");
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
    aligns: &[(ReadAlign<'_>, u32)],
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
        .filter(|(align, _)| align.variant() == "disc")
        .map(|&(_, s_idx)| group(s_idx))
        .collect();
    for (align, s_idx) in aligns {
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
    query_letters: Vec<u8>,
    query_label: Vec<u8>,
    queries: &'a [QueryEntry<'r>],
    subject_bioseqs: &'a [crate::report::archive::read::request::Bioseq<'r>],
    sources: &'a [SubjectSource],
    q_runs: &'a [u32],
    /// The rows' Seq-ids (`PlannedQuery::query_id`, `run_ids`).
    query_id: Option<&'a ParsedSeqId>,
    run_ids: &'a [&'a ParsedSeqId],
    shown: &'a [SourceShown],
    db: Option<&'a crate::seqdb::SeqDb>,
    cache: std::sync::Mutex<AnchoredSubjectCache>,
    query_masks: &'a [Vec<(i32, i32)>],
    show_gis: bool,
}

impl<'a, 'r> QueryArchiveSequences<'a, 'r> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        query_idx: usize,
        queries: &'a [QueryEntry<'r>],
        subject_bioseqs: &'a [crate::report::archive::read::request::Bioseq<'r>],
        sources: &'a [SubjectSource],
        planned: &'a PlannedQuery<'_>,
        shown: &'a [SourceShown],
        db: Option<&'a crate::seqdb::SeqDb>,
        query_masks: &'a [Vec<(i32, i32)>],
        show_gis: bool,
    ) -> Result<Self> {
        let query_bioseq = queries[query_idx].bioseq().expect("a query Bioseq");
        let query_letters = read_bioseq(query_bioseq, "a query Bioseq").map_err(unread_letters)?;
        let query_ids: Vec<ParsedSeqId> = query_bioseq.ids().cloned().collect();
        let mut query_label = Vec::new();
        fill_seqid(&query_ids, show_gis, &mut query_label);
        Ok(Self {
            query_idx,
            query_letters,
            query_label,
            queries,
            subject_bioseqs,
            sources,
            q_runs: &planned.runs,
            query_id: planned.query_id,
            run_ids: &planned.run_ids,
            shown,
            db,
            cache: std::sync::Mutex::new(AnchoredSubjectCache::default()),
            query_masks,
            show_gis,
        })
    }
}

/// Appends the letters `from..=to` of `letters`, which start at position `start`, as far as they
/// go.
fn push_letters(letters: &[u8], start: u32, from: u32, to: u32, out: &mut Vec<u8>) {
    let (Some(from), Some(to)) = (from.checked_sub(start), to.checked_sub(start)) else {
        return;
    };
    let end = (to as usize + 1).min(letters.len());
    if let Some(range) = letters.get(from as usize..end) {
        out.extend_from_slice(range);
    }
}

impl ReportSequences for QueryArchiveSequences<'_, '_> {
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        self.q_runs.get(s_idx as usize).is_some_and(
            |&at| matches!(self.sources[at as usize], SubjectSource::Query(q) if q == q_idx),
        )
    }

    fn query_letters(&self, q_idx: usize, from: u32, to: u32, out: &mut Vec<u8>) {
        debug_assert_eq!(q_idx, self.query_idx);
        push_letters(&self.query_letters, 0, from, to, out);
    }

    fn subject_letters(&self, s_idx: u32, from: u32, to: u32, out: &mut Vec<u8>) {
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
                    push_letters(letters, 0, from, to, out);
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
                    let length = ambiguity.length();
                    let lo = (from as usize).min(length);
                    let hi = (to as usize).saturating_add(1).min(length);
                    if lo < hi {
                        let letters = db
                            .loader_iupac_range_with(ordinal, lo, hi, ambiguity)
                            .expect("database nucleotide range validated in pre-pass");
                        out.extend_from_slice(&letters);
                    }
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
                push_letters(letters, 0, from, to, out);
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
                push_letters(letters, 0, from, to, out);
            }
        }
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) {
        debug_assert_eq!(q_idx, self.query_idx);
        out.extend_from_slice(&self.query_label);
    }

    fn subject_label(&self, s_idx: u32, out: &mut Vec<u8>) {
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
        }
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        if let Some(masks) = self.query_masks.get(q_idx) {
            out.extend(
                masks
                    .iter()
                    .map(|&(from, to)| (from.max(0) as u32, to.max(0) as u32, 0)),
            );
        }
    }

    fn subject_masks(&self, _q_idx: usize, _s_idx: u32, _out: &mut Vec<Mask>) {}

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        debug_assert_eq!(q_idx, self.query_idx);
        // A query-anchored section is made for a query with Seq-aligns only.
        crate::report::seqid::SeqId::Db(self.query_id.expect("a query with Seq-aligns"))
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        crate::report::seqid::SeqId::Db(self.run_ids[s_idx as usize])
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2003-2040
/// The refusal of a query-anchored report (`view`) on which NCBI BLAST+ aborts or crashes, before
/// the object's first byte, as the search programs refuse it (`pairwise::section_aborts`,
/// `pairwise::blastp_section_frees`): a section with a self-hit, whose merge leaves out the
/// subject's rows, and an ungapped protein section whose HSP of length 0 the merge frees and
/// reads.
#[allow(clippy::too_many_arguments)]
fn refuse_anchored_aborts(
    view: PairwiseView,
    sort: crate::report::hit_sort::ReportSort,
    num_alignments: usize,
    q: usize,
    q_runs: &[u32],
    sources: &[SubjectSource],
    hits: &[PairwiseHit],
    subject_titles: &[Arc<[u8]>],
    nucleotide: bool,
    check_frees: bool,
    has_self_hit: bool,
) -> Result<()> {
    let io_error = |error: io::Error| anyhow::Error::from(error);
    let is_query = |s_idx: u32| {
        q_runs.get(s_idx as usize).is_some_and(
            |&at| matches!(sources[at as usize], SubjectSource::Query(idx) if idx == q),
        )
    };
    let aborts = if !has_self_hit {
        false
    } else if nucleotide {
        section_aborts(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            is_query,
            |group| blastn_section_hsps(num_alignments, group, (&[], None), is_query),
        )
        .map_err(io_error)?
    } else {
        blastp_section_aborts(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            is_query,
        )
        .map_err(io_error)?
    };
    if aborts {
        return Err(refused(
            "a query Bioseq among its own subjects in the query-anchored output formats, on \
             whose alignments NCBI BLAST+ aborts",
        ));
    }
    if check_frees
        && blastp_section_frees(
            view,
            sort,
            num_alignments,
            q,
            hits,
            subject_titles,
            |_, _| false,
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
/// as 0-based inclusive ranges. `x_FillLocList` places each mask through the first row of an
/// alignment whose Seq-id matches the mask's (`seqid::relation::matches`), which the reports ask
/// of the query's Seq-align id (`PlannedQuery::row_pairs`, `query_anchored::Sequences::rows_match`):
/// the masks of a subject whose Seq-id matches the query's go through its rows too (line RG-KB
/// item 12d). A mask whose id relates to an alignment's rows otherwise than the query's id does
/// (an id that matches one row's and not the other's where the query's id matches both, or a
/// subject's and not the query's) is refused.
fn query_masks(
    queries: &[QueryEntry<'_>],
    sets: &[Range<usize>],
    masks: &[Vec<MaskRange<'_>>],
    planned: &[PlannedQuery<'_>],
) -> Result<Vec<Vec<(i32, i32)>>> {
    use crate::seqid::relation::matches;
    let mut out = vec![Vec::new(); queries.len()];
    for (q, pq) in planned.iter().enumerate() {
        let Some(list) = masks.get(q).filter(|list| !list.is_empty()) else {
            continue;
        };
        let Some(query_id) = pq.query_id.filter(|_| !sets[q].is_empty()) else {
            continue;
        };
        // The masks' ids, each once (one, the query's, in NCBI's archives).
        let mut mask_ids: Vec<&ParsedSeqId> = Vec::new();
        for mask in list {
            if !mask_ids.contains(&mask.id) {
                mask_ids.push(mask.id);
            }
        }
        let mut last = None;
        for (align, s_idx) in &pq.aligns {
            let row_ids = (
                align.seq_id(0).map_err(super::archive::stop_error)?,
                align.seq_id(1).map_err(super::archive::stop_error)?,
            );
            if last == Some((row_ids, *s_idx)) {
                continue;
            }
            last = Some((row_ids, *s_idx));
            let pair_matches = matches(query_id, pq.run_ids[*s_idx as usize]);
            for &mask_id in &mask_ids {
                let kept = matches(mask_id, query_id);
                if matches(mask_id, row_ids.0) != kept
                    || matches(mask_id, row_ids.1) != (kept && pair_matches)
                {
                    return Err(refused(
                        "a query mask whose Seq-id matches the rows of an alignment otherwise \
                         than the query's Seq-align id does, through whose rows NCBI BLAST+ \
                         places it",
                    ));
                }
            }
        }
        for mask in list {
            if !matches(mask.id, query_id) {
                continue;
            }
            let (Ok(from), Ok(to)) = (i32::try_from(mask.from), i32::try_from(mask.to)) else {
                return Err(refused("a query mask past the int range"));
            };
            out[q].push((from, to));
        }
    }
    Ok(out)
}

/// The values of the subject `source` (at `at` of the object's sources) as the writers show it:
/// a database sequence's header as the search programs read a reported sequence's
/// (`ReportedHeader`, with their refusals of what outfmt 0 shows), a Bioseq's record
/// (`BioseqRecords`).
fn source_shown(
    source: &mut SubjectSource,
    at: usize,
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
                    described_by_query(subject, scope)?;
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
        SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {
            let title = records.records[at].title.as_slice();
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:891-905
            // A Bioseq of one local id (whose tabular rows show it as a record,
            // `BioseqRecords::ids`) shows the id before its title in the description line and
            // the heading unless it is `lcl|Subject_N`, as a `-subject` record of
            // `-parse_deflines` in the search programs (`ParsedSubject::of_record`).
            let subject = match records.parsed[at].take() {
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
                        SubjectSource::Database { .. } => unreachable!("a Bioseq subject"),
                    };
                    let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
                        bioseq.ids().cloned().collect(),
                        crate::report::archive::bioseq::SeqLocStrand::Unknown,
                    );
                    Arc::new(ParsedSubject::of_record(&ids, title).showing_gis(show_gis))
                }
            };
            match subject.shown_as_record() {
                false => crate::report::db_subject::check_pairwise_records(
                    std::slice::from_ref(&Some(Arc::clone(&subject))),
                    protein,
                    PROGRAM,
                )?,
                true => {
                    check_bioseq_record_title(title, protein)?;
                }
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
/// title, made by the rules of the query's molecule (`QueryEntry::nucleotide`; every program
/// that this format writes searches a database of its query's molecule, a tblastn or blastx query
/// is not of the database's; `ParsedSubject::set_described_as`), and the heading, `Length=` and rows
/// stay the sequence's.
fn described_by_query(
    subject: &mut Arc<ParsedSubject>,
    scope: &ScopeBioseqs<'_, '_>,
) -> Result<()> {
    match scope.display_holding(subject) {
        None => Ok(()),
        Some(Finds::One(query)) => {
            let query = &scope.queries[query];
            let bioseq = query.bioseq().expect("a query Bioseq");
            let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
                bioseq.ids().cloned().collect(),
                crate::report::archive::bioseq::SeqLocStrand::Unknown,
            );
            let record = ParsedSubject::of_record(&ids, bioseq.title().unwrap_or_default());
            Arc::make_mut(subject).set_described_as(record, !query.nucleotide);
            Ok(())
        }
        Some(Finds::Several) => Err(refused(
            "a display id that names several query Bioseqs of the request",
        )),
    }
}

/// The subject letters that the rows of `ds` read: from the first to the last letter of row 1's
/// segments (plus strand, inclusive). The pairwise report and the structured ones (`structured.rs`)
/// read a Hit's letters through it.
pub(super) fn subject_range(ds: &PairDenseg) -> Option<(u32, u32)> {
    let mut range: Option<(u32, u32)> = None;
    for (seg, &len) in ds.lens.iter().enumerate() {
        let Ok(start) = u32::try_from(ds.starts[seg * 2 + 1]) else {
            continue;
        };
        let last = start.saturating_add(len.saturating_sub(1));
        range = Some(match range {
            Some((from, to)) => (from.min(start), to.max(last)),
            None => (start, last),
        });
    }
    range
}

/// What the HSP of a Seq-align reads besides it.
struct HitContext<'c> {
    /// A blastn report (rows compared without the matrix, the Strand line).
    nucleotide: bool,
    /// The display's matrix (`CDisplaySeqalign`'s, BLOSUM62 for an unknown or NULL name).
    matrix: ScoringMatrix,
    /// The query Bioseq's length.
    query_length: usize,
    /// The subject's length.
    subject_length: usize,
    /// The subject's title (`PairwiseHit::subject_title`).
    title: &'c [u8],
}

/// Reusable scratch buffers for `hsp_core` (`Denseg`, `MapBuffers`, `GapEditOp`s, and `Segments`)
/// so validation and per-query streaming avoid per-HSP scratch allocations.
struct HspScratch {
    denseg: Denseg,
    map: MapBuffers,
    ops: Vec<GapEditOp>,
    segments: Segments,
}

impl HspScratch {
    fn new() -> Self {
        Self {
            denseg: Denseg::pair(
                [SeqKey::Query, SeqKey::Subject(0)],
                &[],
                &[],
                [Strand::Plus, Strand::Plus],
                [1, 1],
                false,
            ),
            map: MapBuffers::default(),
            ops: Vec::new(),
            segments: Segments::default(),
        }
    }
}

/// The validated core of one HSP (`align` / `ds`) shared by pre-pass validation and
/// `pairwise_hit`: scores, strands, Dense-seg `AlnMap`, alignment coordinates, and the edit-script
/// roundtrip check (populating `scratch.ops` in place for reuse).
struct HspCore<'s> {
    scores: AlnScores,
    raw_score: i32,
    sum_n: Option<i32>,
    aln: AlnMap<'s>,
    length: usize,
    gaps: usize,
    gap_opens: usize,
    q_start: usize,
    q_end: usize,
    s_start: usize,
    s_end: usize,
    query_frame: i32,
}

/// Decodes one row of `aln` as `CAlnVec::GetWholeAlnSeqString`, refusing translated rows.
fn read_aln_row(
    aln: &AlnMap<'_>,
    row: usize,
    letters: &RowLetters<'_>,
) -> std::result::Result<Vec<u8>, ReadStop> {
    aln.whole_aln_seq_string(row, 0, letters)
        .map(|string| string.buffer)
        .map_err(|_| ReadStop::Unsupported("a translated alignment row"))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1830-1862
/// Validates one Seq-align's scores, strands, Dense-seg `AlnMap`, edit script (`scratch.ops`),
/// and edit-script roundtrip (`nucleotide_row_segments` / `protein_row_segments`) in one shared
/// path used by both `validate_object_hits` and `pairwise_hit`.
fn hsp_core<'s>(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    nucleotide: bool,
    scratch: &'s mut HspScratch,
) -> std::result::Result<HspCore<'s>, ReadStop> {
    let scores = align.scores()?;
    if scores.use_this_gi {
        return Err(ReadStop::Unsupported(
            "a Seq-align with a use_this_gi score, whose GIs NCBI BLAST+ chooses the definition \
             lines by",
        ));
    }
    let minus = ds.strands.contains(&Strand::Minus);
    if ds.strands == [Strand::Minus, Strand::Minus] || (minus && !nucleotide) {
        return Err(ReadStop::Unsupported(
            "a Seq-align whose strands BLAST does not write",
        ));
    }
    let raw_score = scores.int_score()?;
    let sum_n = match scores.sum_n {
        n if n > 0 => Some(
            i32::try_from(n).map_err(|_| ReadStop::Unsupported("a sum_n past the int range"))?,
        ),
        _ => None,
    };
    scratch.denseg.set_pair(
        &ds.starts,
        ds.lens.iter().copied(),
        ds.strands,
        ds.widths,
        ds.first_minus,
    );
    let aln = AlnMap::new_in(&scratch.denseg, &mut scratch.map).map_err(ReadStop::Unsupported)?;
    let (length, gaps, gap_opens) = aln.align_lengths();
    let q_start = aln.seq_start(0) as usize + 1;
    let q_end = aln.seq_stop(0) as usize + 1;
    let (s_first, s_last) = (aln.seq_start(1) as usize + 1, aln.seq_stop(1) as usize + 1);
    let (s_start, s_end) = if minus {
        (s_last, s_first)
    } else {
        (s_first, s_last)
    };
    let length = length as usize;
    let gaps = gaps as usize;
    let gap_opens = gap_opens as usize;
    let query_frame = match (nucleotide, minus) {
        (true, true) => -1,
        (true, false) => 1,
        (false, _) => 0,
    };
    // The edit script of the Seq-align's segments, in their order (BLAST's: the query context's
    // for a minus-strand HSP).
    scratch.ops.clear();
    scratch.ops.reserve(ds.lens.len());
    for (seg, &len) in ds.lens.iter().enumerate() {
        let op = match (ds.starts[seg * 2] >= 0, ds.starts[seg * 2 + 1] >= 0) {
            (true, true) => GapEditOp::Sub(len),
            (false, true) => GapEditOp::Del(len),
            (true, false) => GapEditOp::Ins(len),
            (false, false) => {
                return Err(ReadStop::Unsupported(
                    "a Dense-seg segment without letters in either row",
                ))
            }
        };
        scratch.ops.push(op);
    }
    // The segments that the writers make of the HSP are the Seq-align's.
    let mut check_hit = Hit {
        identity: 0.0,
        length,
        mismatch: 0,
        gapopen: gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        e_value: scores.evalue,
        bit_score: scores.bit_score,
        num_ident: 0,
        query_frame,
        query_length: 0,
        q_idx: 0,
        s_idx: 0,
        raw_score,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(std::mem::take(&mut scratch.ops)),
        num_positives: 0,
    };
    if nucleotide {
        crate::report::serial::seqalign::nucleotide_row_segments(&check_hit, &mut scratch.segments);
    } else {
        crate::report::serial::seqalign::protein_row_segments(&check_hit, &mut scratch.segments);
    }
    if let Some(reused) = check_hit.gap_info.take() {
        scratch.ops = reused;
    }
    let same = scratch.segments.starts() == ds.starts.as_slice()
        && scratch
            .segments
            .lens()
            .iter()
            .map(|&len| len as u32)
            .eq(ds.lens.iter().copied());
    if !same {
        return Err(ReadStop::Unsupported(
            "a Dense-seg whose segments are not those of an edit script of BLAST's",
        ));
    }
    Ok(HspCore {
        scores,
        raw_score,
        sum_n,
        aln,
        length,
        gaps,
        gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        query_frame,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1830-1862
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2155
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3593-3604
/// The HSP of the Seq-align `align` (its Dense-seg `ds`) of the query `q_idx` and the report's
/// subject `s_idx` as `CDisplaySeqalign` shows it (`PairwiseHit`): delegates all validation and
/// edit-script construction to `hsp_core`, then adds row strings (`CAlnVec`) and counts
/// (identities, positives, stored gaps) when `letters` is `Some` (outfmt 0; query-anchored
/// formats 1–4 read sequences through `QueryArchiveSequences` and pass `None`).
fn pairwise_hit(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    q_idx: u32,
    s_idx: u32,
    context: &HitContext<'_>,
    letters: Option<&RowLetters<'_>>,
    scratch: &mut HspScratch,
) -> std::result::Result<PairwiseHit, ReadStop> {
    let core = hsp_core(align, ds, context.nucleotide, scratch)?;
    let (
        num_ident,
        query_case,
        positives,
        query_stored_gaps,
        subject_stored_gaps,
        query_seq,
        subject_seq,
    ) = if let Some(letters) = letters {
        let (query_row, subject_row) = (
            read_aln_row(&core.aln, 0, letters)?,
            read_aln_row(&core.aln, 1, letters)?,
        );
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
        let positives = (!context.nucleotide).then(|| {
            crate::report::row_letters::display_positives(
                &query_row,
                &subject_row,
                context.matrix,
                query_case,
            )
        });
        let [q_gaps, s_gaps] = if context.nucleotide {
            [Vec::new(), Vec::new()]
        } else {
            [
                stored_gap_columns(ds, &query_row, 0),
                stored_gap_columns(ds, &subject_row, 1),
            ]
        };
        let q_seq = String::from_utf8_lossy(&query_row).into_owned();
        let s_seq = String::from_utf8_lossy(&subject_row).into_owned();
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
            Vec::new(),
            Vec::new(),
            None,
            None,
        )
    };
    let HspCore {
        scores,
        raw_score,
        sum_n,
        aln: _,
        length,
        gaps,
        gap_opens,
        q_start,
        q_end,
        s_start,
        s_end,
        query_frame,
    } = core;
    let ops = scratch.ops.clone();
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
        query_frame: (!context.nucleotide).then_some(1),
        subject_frame: (!context.nucleotide).then_some(1),
        positives,
        gaps: Some(gaps),
        subject_length: Some(context.subject_length),
        subject_title: crate::blastinput::fasta_reader::hit_subject_title(context.title),
        comp_adjust_method: u8::try_from(scores.comp_adjustment_method).ok(),
        sum_n,
        subject_stored_gaps,
        query_stored_gaps,
        query_case,
        seqalign_num_ident: scores.num_ident,
        edge: PairwiseEdge::Normal,
    })
}

/// The columns (0-based) of the alignment of `ds` where the row `letters` of `row` shows a
/// residue that is the gap character (`-`: a PSSM query's gap residue, a database protein's
/// stored gap): a `-` in a segment where the row has letters.
fn stored_gap_columns(ds: &PairDenseg, letters: &[u8], row: usize) -> Vec<u32> {
    if !letters.contains(&b'-') {
        return Vec::new();
    }
    // The display's segments run in the order of the reversed Dense-seg where its first strand
    // is minus (a protein row has none).
    let mut columns = Vec::new();
    let mut column = 0usize;
    for (seg, &len) in ds.lens.iter().enumerate() {
        let len = len as usize;
        if ds.starts[seg * 2 + row] >= 0 {
            for at in column..column + len {
                if letters.get(at) == Some(&b'-') {
                    columns.push(at as u32);
                }
            }
        }
        column += len;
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
