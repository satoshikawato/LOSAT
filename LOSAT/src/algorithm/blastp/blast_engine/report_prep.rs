//! What a BLASTP call does with its final hits before any format is written (`run_call`, after
//! the rows of the reports, for the functions named here): the warning lines of each query
//! (`query_warning_lines`), the checks of the reported subjects and each query batch's prefetch of
//! them (`prefetch_reported_subjects`), and the refusals of what LOSAT does not report as NCBI does
//! (`refuse_unreportable`). Each function is the statements of `run_call` at its place, in their
//! order; `run_call` calls them once each, in that order, and its `?` passes their errors on.
//!
//! The NCBI reference for the prefetch before the reports (`BlastFormatter_PreFetchSequenceData`, called at
//! blastp_app.cpp:284-288) is at `prefetch_reported_subjects`. NCBI prefetches each batch's subjects and then writes each query's report, whose warnings come
//! first; LOSAT reads, before the first byte of any format, what the reports will read, and refuses
//! what it cannot write as NCBI does.
//!
//! This module is a child of `blast_engine` for the private items of that file it reads
//! (`BlastpReport`, `BlastpReports`, `BlastpRanges`, `blastp_seq_aligns`) and its sibling modules `database`,
//! `psi_round` and `pssm_hooks`.
//!
//! Before the rows of the reports, `run_call` calls the functions after those three, also once
//! each and in their order: the residues that the reports read of a database's listed subjects
//! (`read_shown_residues`), NCBI's check of the prefetch environment with its stop at the first
//! batch (`refuse_prefetch_environment`), the subjects that the reports show (`shown_of`), what
//! the reports read of the final hit lists' Seq-aligns, psiblast's cut and PSSMs among them
//! (`report_values`), and the labels of the reports (`report_labels`). They read `ReportSetup`,
//! and of `blast_engine` also `ShownSubjects`, `ShownQueries`, `ShownLetters`,
//! `BlastpSubjectSource`, `psiblast_pssm_aligns`, `recount_shown_identities`, `write_pairwise_prologs`,
//! `write_request_posts`, `blastp_subject_tag` and `path_label`.

use std::collections::BTreeSet;
use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::{
    blastp_seq_aligns, database, psi_round, pssm_hooks, BlastpRanges, BlastpReport, BlastpReports,
};
use crate::algorithm::blastp::args::ResolvedBlastpArgs;
use crate::algorithm::blastp::hsp::{collect_hits_and_methods_from_hit_lists, BlastpHitList};
use crate::algorithm::blastp::seqalign::EngineCounts;
use crate::algorithm::common::database::{BatchPrefetch, CopyReads, JoinedHits, RankReads};
use crate::algorithm::psiblast::pssm::PssmFiles;
use crate::algorithm::psiblast::rounds::searched_letters;
use crate::api::local_blast::ReportOutputs;
use crate::blastinput::app::ReportFormat;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::QueryScopeSpan;
use crate::blastinput::seq_range::RangedBatch;
use crate::report::pairwise::PairwiseHit;
use crate::report::query_warnings::SubjectReads;
use crate::report::subject_titles::SubjectTitles;
use crate::utils::stop::Stop;

/// What the three functions of this module that run after the rows of the reports read of
/// `run_call`: each field is `run_call`'s value of the same name, by reference where it is not `Copy` (`outputs` for its formats only;
/// `subject_records` and `subject_titles` are those that the reports show, a database's listed
/// subjects' or the subject set's; `format_plans` is the requested formats as their writers read
/// the subjects, `BlastpReport::read_plans`). The values that
/// `run_call` makes for the prefetch (`batches_prefetch` to `batch_prefetch`) and for the PSSMs
/// (`pssm_reads` to `gapped_params`, the search's) come last.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-758
pub(super) struct ReportPrep<'a, 'o> {
    pub(super) args: &'a ResolvedBlastpArgs,
    pub(super) outputs: &'a ReportOutputs<'o>,
    pub(super) reports: &'a BlastpReports<'a>,
    pub(super) ranges: &'a BlastpRanges<'a>,
    pub(super) query_records: &'a [FastaRecord],
    pub(super) query_valid: &'a [bool],
    pub(super) query_batch_skipped: &'a [bool],
    pub(super) query_batches: &'a [RangedBatch],
    pub(super) database: Option<&'a database::BlastpDatabase>,
    pub(super) listed_titles: &'a Option<database::ListedTitles<'a>>,
    /// Whether the scope of some query finds its Bioseq for a reported subject of the call
    /// (`listed_titles`, `ListedTitles::seen`, `FoundFrom::any`; a `-subject` record's,
    /// `subject_seen`), made once for the call: only then do the query-anchored abort checks and
    /// the readers of the found subjects (`HeldLetters::recounted`) ask which.
    pub(super) finds_queries: bool,
    /// The queries whose Bioseqs NCBI's scope finds for the `-subject` records, by the call's
    /// query and the subject index (`blast_engine::check_subject_finds`, line RG-XT item X7-6);
    /// the default (no find) otherwise.
    pub(super) subject_seen: crate::report::query_bioseq::FoundFrom<'a>,
    pub(super) subject_records: &'a [FastaRecord],
    /// The `-subject` records whose ids `-parse_deflines` read, by subject index
    /// (`db_subject::parsed_records`; empty for a database search and without them).
    pub(super) records_parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    pub(super) subject_titles: SubjectTitles<'a>,
    pub(super) format_plans: &'a [BlastpReport],
    pub(super) hit_lists: &'a [Option<BlastpHitList>],
    pub(super) pairwise_hits: &'a Option<Arc<Vec<PairwiseHit>>>,
    pub(super) engine_counts: &'a EngineCounts,
    pub(super) psi_found_before: &'a Option<psi_round::FoundBefore>,
    pub(super) psiblast_hits_found: &'a Option<Vec<usize>>,
    pub(super) filtered_empty: bool,
    pub(super) rps_multi_volume: bool,
    pub(super) prefetch_format: crate::algorithm::common::database::PrefetchFormat,
    pub(super) batches_prefetch: bool,
    pub(super) prefetch_taxids: bool,
    pub(super) prefetch_only: bool,
    pub(super) psiblast_prefetched: &'a Option<Vec<Vec<usize>>>,
    pub(super) traceback_titles: &'a [database::TracebackTitles],
    pub(super) batch_ranges: &'a [Range<usize>],
    pub(super) batch_prefetch: &'a BatchPrefetch,
    pub(super) other_batches: Option<&'a OtherBatches>,
    pub(super) pssm_reads: &'a database::PssmReads,
    pub(super) pssm_making: &'a psi_round::PssmMaking<'a>,
    pub(super) contexts: &'a [QueryContext],
    pub(super) gapped_params: &'a KarlinParams,
    /// psiblast `-phi_pattern`: the call's PHI-BLAST searches, whose reports look the subjects of
    /// each pattern occurrence up in turn (`PhiCall::lookup_results`).
    pub(super) phi: Option<&'a super::phi_hooks::PhiCall>,
}

impl ReportPrep<'_, '_> {
    /// The call's `-outfmt` values as their writers read the subjects (`format_plans`,
    /// `BlastpReport::read_outfmt`: PHI-BLAST's archive as outfmt 0, every other format as
    /// itself), by position (`read_outfmts_of`), which the rules of what a format does where a
    /// subject's load throws (`db_subject::unchanged_by_load_throws_outfmts`,
    /// `db_subject::FormatThrow::of_outfmts`) and of the titles it reads
    /// (`database::TitleReads::of_outfmts`) take: the call's throw answers every format's
    /// (`call_answers`), the call's reads those of the formats that it has not refused, failed
    /// alone or of another line of a query's rounds (`live_outfmts`).
    fn read_outfmts(&self) -> Vec<std::borrow::Cow<'_, [u8]>> {
        read_outfmts_of(&self.outputs.formats, self.format_plans)
    }

    /// The format of position `format` as its writer reads the subjects (`format_plans`,
    /// `BlastpReport::read_as`: PHI-BLAST's archive is outfmt 0's report).
    fn report_at(&self, format: usize) -> Option<ReportFormat> {
        match self.format_plans.get(format) {
            Some(BlastpReport::Pairwise(view)) => ReportFormat::from_number(view.outfmt()),
            _ => (self.outputs.formats.get(format))
                .and_then(crate::api::local_blast::FormatOutput::report_format),
        }
    }

    /// How the pairwise report `report` (outfmt 0 to 4) reads each query's subjects
    /// (`first_pairwise_reading`); `None` of another format.
    fn pairwise_reading_of(
        &self,
        report: Option<ReportFormat>,
    ) -> Option<crate::report::pairwise::PairwiseReading> {
        report
            .and_then(crate::report::pairwise::PairwiseView::of)
            .and_then(|_| first_pairwise_reading(self.args, self.format_plans))
    }

    /// How the format of position `format` reads the copies of one record that follow each other
    /// in a hit list, in a call that writes every hit with its own record
    /// (`ResolvedBlastpArgs::shows_own_records`).
    fn copy_reads(&self, format: usize) -> CopyReads {
        let fields = match self.format_plans.get(format) {
            Some(BlastpReport::CustomTabular(fields)) => Some(*fields),
            _ => None,
        };
        CopyReads::of_first_format(self.report_at(format), fields, true)
    }

    /// `copy_reads` of the format of position `format` where a batch's prefetch for it loads some
    /// of its subjects alone (`prefetched_copies`). `None` where it loads each: a table that shows
    /// each copy's own taxonomy entry, a call without copies of one record (psiblast's and
    /// deltablast's, which write no hit with its own record, hold none:
    /// `shared::is_later_copy`).
    fn joined_copies(&self, format: usize) -> Option<CopyReads> {
        let copies = self.copy_reads(format);
        let titles = self.listed_titles.as_ref()?;
        (copies != CopyReads::Each && titles.holds_later_copies()).then_some(copies)
    }

    /// The ranks of the subjects that the prefetch of the batch of the searched queries `span`
    /// loads for the format of position `format`, whose reads of copies are `copies`
    /// (`joined_copies`): the copy that names each hit, as the reports' reads one by one
    /// (`prefetch_reported_subjects`'s `report_reads`), also of a hit that the report does not
    /// show. `traceback`: rpsblast's subjects by query before the formatter's cut
    /// (`ReportValues::psiblast_prefetched`), which keeps or drops a hit with all its copies
    /// (`ListedTitles::joined_cut`).
    fn prefetched_copies(
        &self,
        (format, copies): (usize, CopyReads),
        traceback: Option<&[Vec<usize>]>,
        span: Range<usize>,
    ) -> Option<BTreeSet<usize>> {
        let titles = self.listed_titles.as_ref()?;
        let named = |ranks: Vec<usize>| {
            crate::algorithm::common::database::named_hit_subjects(
                [ranks],
                |rank| titles.parsed_subject(rank),
                copies,
            )
        };
        let reading = self.pairwise_reading_of(self.report_at(format));
        let mut loaded = BTreeSet::new();
        for query in span {
            let shown = &self.hit_lists[query..=query];
            let ranks = seq_align_subjects(&shown[0]);
            if let Some(traceback) = traceback {
                let kept: BTreeSet<usize> = ranks.iter().copied().collect();
                let cut = traceback[query].iter().copied();
                loaded.extend(named(cut.filter(|rank| !kept.contains(rank)).collect()));
            }
            match reading {
                Some(reading) => loaded.extend(
                    pairwise_read_order(
                        &titles.parsed,
                        shown,
                        query,
                        self.engine_counts,
                        reading,
                        None,
                    )
                    .every_named_subject(),
                ),
                None => loaded.extend(named(ranks)),
            }
        }
        Some(loaded)
    }

    /// The batches of a throw answer of the call (`db_subject::FormatAnswer::by_other`): the
    /// call's, or the other answer's of `s_PreFetchSeqs` (`OtherBatches`).
    fn answer_batches(&self, by_other: bool) -> AnswerBatches<'_> {
        let other = self.other_batches.filter(|_| by_other);
        match other.and_then(|other| Some((other, other.batches.other()?))) {
            Some((other, batches)) => AnswerBatches {
                format: other.format,
                batches,
                psiblast_prefetched: other.psiblast_prefetched.as_deref(),
            },
            None => AnswerBatches {
                format: self.prefetch_format,
                batches: self.batch_prefetch,
                psiblast_prefetched: self.psiblast_prefetched.as_deref(),
            },
        }
    }

    /// What the scopes of the call's batches are made of (`BatchScopes`).
    pub(super) fn batch_scopes(&self) -> BatchScopes<'_> {
        BatchScopes {
            args: self.args,
            reports: self.reports,
            ranges: self.ranges,
            query_batches: self.query_batches,
            xml: crate::blastinput::query_batch::outfmts_have_xml(
                self.outputs.formats.iter().map(|format| format.outfmt),
            ),
        }
    }

    /// The query Bioseqs that NCBI's scope finds for the call's reported subjects, by the call's
    /// query: a database's (`ListedTitles::seen`), else the `-subject` records'
    /// (`subject_seen`), which the PSSMs read in the subjects' places
    /// (`psi_round::SubjectKeys::found`, line RG-XT item X7-2d).
    pub(super) fn found_queries(&self) -> crate::report::query_bioseq::FoundFrom<'_> {
        match self.listed_titles {
            Some(titles) => titles.seen(),
            None => self.subject_seen,
        }
    }

    /// `BatchScopes::scope_records`.
    pub(super) fn scope_records(&self, span: &Range<usize>, to_end: bool) -> &[FastaRecord] {
        self.batch_scopes().scope_records(span, to_end)
    }

    /// `BatchScopes::in_pssm`.
    pub(super) fn in_pssm(&self) -> Option<&crate::algorithm::pssm_search::PsiSearch> {
        self.batch_scopes().in_pssm()
    }

    /// `BatchScopes::batch_scope`.
    pub(super) fn batch_scope(
        &self,
        span: &Range<usize>,
        to_end: bool,
    ) -> crate::seqid::relation::QueryIndex {
        self.batch_scopes().batch_scope(span, to_end)
    }
}

/// What NCBI's scopes of queries of a call's batches are made of: `run_call`'s values of the same
/// names, and whether a format is BLAST XML (`xml`, outfmt 5, whose scope the formatter keeps).
/// The one producer of a batch's scope before the call's prefetch (`note_generated_ids`) and
/// after it (`ReportPrep`).
#[derive(Clone, Copy)]
pub(super) struct BatchScopes<'a> {
    pub(super) args: &'a ResolvedBlastpArgs,
    pub(super) reports: &'a BlastpReports<'a>,
    pub(super) ranges: &'a BlastpRanges<'a>,
    pub(super) query_batches: &'a [RangedBatch],
    pub(super) xml: bool,
}

impl<'a> BatchScopes<'a> {
    /// The query records that NCBI's scope holds for the batch of the searched queries `span`:
    /// psiblast's round of a query gives its query's batch (`BlastpReports::scope_records`), else
    /// the input records that NCBI's reader added for the batch (`RangedBatch::input`: the
    /// records that `-query_loc` drops included, numbered in the run, `FastaRecord::local_id`);
    /// in outfmt 5, whose scope the formatter keeps (`ResetScopeHistory`, cited at
    /// `shared::stop_lookup_unsure`), those of the batches before too, and with `to_end` (the
    /// reports, where a later batch's query that NCBI's kept scope searches as the sequence is
    /// found) every record of the run.
    pub(super) fn scope_records(self, span: &Range<usize>, to_end: bool) -> &'a [FastaRecord] {
        let (records, batch) = self.batch_records(span);
        match (self.xml, to_end) {
            (false, _) => &records[batch],
            (true, false) => &records[..batch.end],
            (true, true) => records,
        }
    }

    /// The records of the run's numbering (`scope_records`) and those that NCBI's reader added
    /// for the batch of the searched queries `span` (`batch_input`): the batch that starts at
    /// `span`'s first query (`query_batches` are the run's in input order,
    /// `RangedQueries::batches`: each starts where the one before ends, and only the last can be
    /// empty, so no two start at one query).
    fn batch_records(self, span: &Range<usize>) -> (&'a [FastaRecord], Range<usize>) {
        let (records, batch, _) = self.batch_input(|batches| {
            let first = batches.partition_point(|batch| batch.searched.start < span.start);
            batches.get(first).filter(|batch| batch.searched == *span)
        });
        (records, batch)
    }

    /// The batch of `batches` whose searched queries hold the call's query `at`, if any: the one
    /// lookup of `arrival_scope` and `skipped_records`. `query_batches` are in the order of their
    /// searched queries, each starting where the one before ends
    /// (`seq_range::QueryInput::batches`), so at most one holds `at`.
    fn batch_holding(batches: &[RangedBatch], at: usize) -> Option<&RangedBatch> {
        batches
            .get(batches.partition_point(|batch| batch.searched.end <= at))
            .filter(|batch| batch.searched.contains(&at))
    }

    /// The records of the run's numbering, those that NCBI's reader added for the batch that
    /// `find` takes from the run's batches (`query_batches`; psiblast's and deltablast's rounds:
    /// the round's batch, `BlastpReports::scope_records`, whatever `find`), and whether the
    /// `-query_loc` range skips each record of that numbering (`seq_range::QueryInput::skipped`,
    /// `ScopeRecords::skipped`).
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): a call of the block search has its block's records and
    /// batches (`BlastpRanges::searched`), numbered from the block's first; the run's numbering
    /// is the run's records (`XRunQueries`), where the batch starts at the block's first input
    /// record (`XRunQueries::input_base`).
    fn batch_input(
        self,
        find: impl FnOnce(&'a [RangedBatch]) -> Option<&'a RangedBatch>,
    ) -> (&'a [FastaRecord], Range<usize>, &'a [bool]) {
        let batch = |base: usize| {
            find(self.query_batches).map_or(0..0, |batch| {
                base + batch.input.start..base + batch.input.end
            })
        };
        match (self.reports.scope_records, self.reports.x_run_queries) {
            (Some(scope), _) => (scope.records, scope.start..scope.end, scope.skipped),
            (None, Some(run)) => (run.input_records, batch(run.input_base), run.skipped),
            (None, None) => (
                self.ranges.input_records,
                batch(0),
                self.ranges.query_input.skipped.as_slice(),
            ),
        }
    }

    /// The input records of the batch of the searched queries `span`, as the numbers `N` of their
    /// generated ids `Query_N` count them (`query_batch::GeneratedQueries::new`: the last that
    /// NCBI's scope holds at the batch's prefetch, and the last of the batches before it):
    /// `batch_records`, any with the PSSM's query of `-in_pssm`.
    pub(super) fn generated_batch(self, span: &Range<usize>) -> Range<usize> {
        match self.in_pssm() {
            Some(_) => 0..usize::MAX,
            None => self.batch_records(span).1,
        }
    }

    /// The `-in_pssm` query of the run, if any: in `psi_round` calls (`ScopeRecords`), the run's
    /// input PSSM (`None` for FASTA queries even in later rounds and in every deltablast round,
    /// where `args.psi_search` is `PsiSearch::from_engine`); elsewhere `args.psi_search`.
    pub(super) fn in_pssm(self) -> Option<&'a crate::algorithm::pssm_search::PsiSearch> {
        match self.reports.scope_records {
            Some(scope) => scope.in_pssm,
            None => self.args.psi_search.as_deref(),
        }
    }

    /// The record of the number `item` of the batch's scope (`batch_scope` of `span`, `to_end`
    /// true), as the reports write the Bioseq of a query that it finds by a generated id (line RG
    /// item X7-2b, `query_batch::GeneratedQueries::with_records`): the PSSM's query of
    /// `-in_pssm` (the scope's one query), else that record of `scope_records`, whole under
    /// `-query_loc` as NCBI's reader adds it to its scope (`blast_fasta_input.cpp:395, 458-460`).
    pub(super) fn found_record(
        self,
        span: &Range<usize>,
        item: usize,
    ) -> Option<crate::report::query_bioseq::QueryRecordRef<'a>> {
        match self.in_pssm() {
            Some(psi) => (item == 0).then(|| psi.query_ref()),
            None => Some(crate::report::query_bioseq::QueryRecordRef::of(
                self.scope_records(span, true).get(item)?,
            )),
        }
    }

    /// The record that outfmt 5's scope of the run numbers `item` (`scope_records` to the end:
    /// the run's numbering, `batch_input`; EXPERIMENT (LOSAT_X_BPQBLOCK), in a block of the block
    /// search, the run's input records, `XRunQueries`), whole under `-query_loc`, for the find of
    /// another batch's query (`query_bioseq::SeenRun::other_batches`, line RG-XT item X7-2h-V3);
    /// none without BLAST XML (each scope then holds its batch alone) and with `-in_pssm` (the
    /// scope's one query is the PSSM's).
    pub(super) fn run_record(
        self,
        item: usize,
    ) -> Option<crate::report::query_bioseq::QueryRecordRef<'a>> {
        if !self.xml || self.in_pssm().is_some() {
            return None;
        }
        Some(crate::report::query_bioseq::QueryRecordRef::of(
            self.batch_input(|_| None).0.get(item)?,
        ))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
    /// The input records that the `-query_loc` range skips in NCBI's scope of the batch whose
    /// searched queries hold `first` (the call's numbering, `None` before the call's first query;
    /// psiblast's and deltablast's rounds: the round's batch whatever `first`; `batch_input`),
    /// each with its number in the run's records and the number of the batch's searched queries
    /// before it, in their order: NCBI's reader adds them to the batch's scope in the input's
    /// order, and a description line's lookup by a display id finds them (line RG item X7-3 b-6b,
    /// `query_bioseq::SeenRun::skipped`), the first added of several records that hold an id too
    /// (item b5-2 of line RG-KB), and how many searched queries from `first` the batch holds
    /// (`SpanSkipped::covers`). The skip is the one that
    /// `seq_range::cut_queries` made (`QueryInput::skipped`); none with `-in_pssm`, without a
    /// range, or where the range skips no record of the run (`query_bioseq::span_skipped`).
    pub(super) fn skipped_records(
        self,
        first: Option<usize>,
    ) -> crate::report::query_bioseq::SpanSkipped<'a> {
        if self.args.query_range.is_none() || self.in_pssm().is_some() {
            return crate::report::query_bioseq::no_skipped(0);
        }
        let holding = first.and_then(|first| Self::batch_holding(self.query_batches, first));
        let (records, batch, skipped) = self.batch_input(|_| holding);
        // The searched queries from `first` that the batch holds (psiblast's and deltablast's
        // rounds: the round's one batch, all of them).
        let covers = match (self.reports.scope_records, holding, first) {
            (Some(_), _, _) => usize::MAX,
            (None, Some(holding), Some(first)) => holding.searched.end - first,
            _ => 0,
        };
        // `skipped` holds the flag of every record of the run (`batch_input`).
        let batch_records = records
            .get(batch.clone())
            .zip(skipped.get(batch.clone()))
            .map(|(records, batch_skipped)| {
                batch
                    .zip(batch_skipped)
                    .zip(records)
                    .map(|((number, &skip), record)| (number, skip, record))
            });
        crate::report::query_bioseq::span_skipped(
            Some(skipped),
            batch_records,
            covers,
            crate::report::query_bioseq::QueryRecordRef::of,
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
    /// The input records that the `-query_loc` range skips in the one scope that NCBI keeps for a
    /// `-subject` run (`QueryScopeSpan::Run`), as it holds them at the reports of the batch
    /// `batch` (`query_batches`; psiblast's and deltablast's rounds: the round's batch whatever
    /// `batch`): those of the run's batches up to that one's end, each as `skipped_records` gives
    /// a batch's (whose rules for a run without them hold here), with how many searched queries
    /// the run has read by then (`SpanSkipped::covers`).
    pub(super) fn run_skipped_records(
        self,
        batch: Option<&'a RangedBatch>,
    ) -> crate::report::query_bioseq::SpanSkipped<'a> {
        if self.args.query_range.is_none() || self.in_pssm().is_some() {
            return crate::report::query_bioseq::no_skipped(0);
        }
        let (records, batch, skipped) = self.batch_input(|_| batch);
        let read = records.get(..batch.end).zip(skipped.get(..batch.end));
        let covers = read.map_or(0, |(_, skipped)| {
            skipped.iter().filter(|&&skip| !skip).count()
        });
        crate::report::query_bioseq::span_skipped(
            Some(skipped),
            read.map(|(records, skipped)| {
                skipped
                    .iter()
                    .zip(records)
                    .enumerate()
                    .map(|(number, (&skip, record))| (number, skip, record))
            }),
            covers,
            crate::report::query_bioseq::QueryRecordRef::of,
        )
    }

    /// NCBI's scope of queries of the batch of the searched queries `span`, the one producer for
    /// the prefetch (`shared::PrefetchQueries`), the check of line RG item X7 (`to_end` as
    /// `scope_records`; review 1 of X7-1, S1) and its notes before the holders are decided
    /// (`note_generated_ids`): the PSSM's query of `-in_pssm` (`PsiSearch::query_scope`), else
    /// the ids of `scope_records`.
    pub(super) fn batch_scope(
        self,
        span: &Range<usize>,
        to_end: bool,
    ) -> crate::seqid::relation::QueryIndex {
        self.records_scope(self.scope_records(span, to_end))
    }

    /// NCBI's scope of queries that holds the query records `records` (`batch_scope`): the
    /// PSSM's query of `-in_pssm` (`PsiSearch::query_scope`), else the ids of `records`.
    fn records_scope(self, records: &[FastaRecord]) -> crate::seqid::relation::QueryIndex {
        match self.in_pssm() {
            Some(psi) => psi.query_scope(),
            None => crate::blastinput::query_batch::index_of_shown_records(records),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:466,513-515
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
    /// The scope of the call's query `at`, whose report's arrival makes a held report, for that
    /// report's `Hit`s (`MakingScope::arrival_found`): NCBI makes the report in the formatter's
    /// scope, which then holds that query's batch alone (the loop reset it after the query
    /// before). The batch is the one whose searched queries hold `at` (`query_batches` are in the
    /// order of their searched queries, `batch_records`).
    pub(super) fn arrival_scope(self, at: usize) -> MakingScope<'a> {
        let batch = Self::batch_holding(self.query_batches, at);
        MakingScope {
            scopes: self,
            query: self
                .reports
                .query_scopes
                .map_or(at, |scopes| scopes.first() + at),
            batch,
            records: batch.map(|batch| self.scope_records(&batch.searched, true)),
            index: std::cell::OnceCell::new(),
            handles: std::cell::OnceCell::new(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:466,513-515
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
    /// The scope of the batch of the run's later query whose result makes the report that a
    /// round's call hands on after NCBI's loop drops its batch (`ScopeRecords::next`, asked here
    /// and not at each batch, `LaterMaker::batch`: the next batch's first query, or the first
    /// later one of another Seq-id where that one joins the report), for that report's `Hit`s
    /// (`MakingScope::lookup`). `None` where the call does not know that batch (no rounds), or no
    /// later query makes the report (the epilog does).
    pub(super) fn later_scope(self) -> Option<MakingScope<'a>> {
        let (scope, next) = self
            .reports
            .scope_records
            .and_then(|scope| Some((scope, scope.next?.batch()?)))?;
        let records = match self.xml {
            true => scope.records,
            false => &scope.records[next.start.min(next.end)..next.end.min(scope.records.len())],
        };
        Some(MakingScope {
            scopes: self,
            query: next.query,
            batch: None,
            records: Some(records),
            index: std::cell::OnceCell::new(),
            handles: std::cell::OnceCell::new(),
        })
    }
}

/// The scope of queries where NCBI makes a held report, asked for each of the report's `Hit`s:
/// that of the call's query whose report's arrival makes it (`BatchScopes::arrival_scope`), or of
/// the later batch whose query makes it where a round's call hands the report on
/// (`BatchScopes::later_scope`).
/// `query`: the run's searched query whose scope it is (`QueryScopes::of_query`); `batch`: the
/// call's batch of that query (an arrival's), whose records the found query's record is
/// (`BatchScopes::found_record`); `records`: the query records of the batch's numbered scope
/// (`BatchScopes::records_scope`; `None`: the call does not have that batch), whose index
/// (`index`) is made at the first `Hit` that asks it, once for all the `Hit`s, and the handles of
/// their ids (`handles`) at the first `Hit` whose keys find several of them (`lookup`).
pub(super) struct MakingScope<'a> {
    scopes: BatchScopes<'a>,
    query: usize,
    batch: Option<&'a RangedBatch>,
    records: Option<&'a [FastaRecord]>,
    index: std::cell::OnceCell<crate::seqid::relation::QueryIndex>,
    handles: std::cell::OnceCell<crate::seqid::relation::AddedHandles>,
}

impl<'a> MakingScope<'a> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
    /// The query that this scope of an arrival (`BatchScopes::arrival_scope`) finds for the
    /// Seq-align id of a `Hit`'s subject `subject` (a `Hit` that the calls before handed on, or
    /// one of the call's own reports), and asks for the `Hit`'s Bioseq: the scope's one lookup
    /// (`lookup`), the query that the batch's numbered scope finds (`BatchScopes::found_record`).
    /// `None`: no query is found; `Some(None)`: several queries of the batch where the rule of the
    /// first added does not determine one (`narrow_to_first_added`, `AddedHandles::finds`), or none
    /// that the numbered scope names.
    pub(super) fn arrival_found(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> Option<Option<crate::report::query_bioseq::QueryRecordRef<'a>>> {
        use crate::seqid::relation::Found;
        Some(match (self.lookup(subject)?, self.batch) {
            (Some(Found::Query { item, .. }), Some(batch)) => {
                self.scopes.found_record(&batch.searched, item)
            }
            _ => None,
        })
    }

    /// The scope's one lookup of the Seq-align id of `subject`, as the check of line RG item X7
    /// asks it for the call's own subjects (`query_bioseq::check`): with `-parse_deflines`, by
    /// the ids of the scope of the run's searched query `query` (`QueryFinds::found`, own and weak
    /// keys), the query that the numbered scope (`numbered`) finds; else by a generated id of the
    /// numbered scope (`GeneratedQueries::found_by`). `None`: no query is found (nor any without
    /// `records` and `-parse_deflines`); `Some(None)`: none that the numbered scope names. Where
    /// the numbered scope's keys find several records (a query file that repeats an id), the
    /// first added as NCBI's scope finds it (`QueryIndex::first_added`; decision XT-X7-2g,
    /// settled by item b5-2 of line RG-KB), `Found::Several` where NCBI's walk of the handles
    /// ends at two records (`seqid::relation::weak_match_choice`).
    pub(super) fn lookup(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> Option<Option<crate::seqid::relation::Found>> {
        match self.scopes.reports.query_scopes {
            Some(scopes) => {
                let keys = subject.reported_keys();
                scopes.run().of_query(self.query).found(keys)?;
                Some(self.records.and_then(|records| {
                    self.narrow_to_first_added(
                        records,
                        subject,
                        self.numbered(records).found(keys)?,
                    )
                }))
            }
            None => {
                let records = self.records?;
                crate::blastinput::query_batch::GeneratedQueries::found_by(
                    || self.numbered(records),
                    subject,
                )
                .map(Some)
            }
        }
    }

    /// `found`, what the numbered scope of `records` finds for the Seq-align id of `subject`, with
    /// several records narrowed to the one that NCBI's scope adds first (`lookup`): its reader adds
    /// the batch's records (`records`, in their order) one by one.
    fn narrow_to_first_added(
        &self,
        records: &'a [FastaRecord],
        subject: &crate::report::db_subject::ParsedSubject,
        found: crate::seqid::relation::Found,
    ) -> Option<crate::seqid::relation::Found> {
        use crate::seqid::relation::Found;
        let Found::Several { weak } = found else {
            return Some(found);
        };
        let ids_of = |item: usize| {
            records
                .get(item)
                .and_then(FastaRecord::believed)
                .into_iter()
                .flat_map(|believed| &believed.ids)
        };
        let id = subject.alignment_id();
        let item = self.numbered(records).first_added(
            (&crate::seqid::relation::OwnKeys::of(id), id),
            &self.handles,
            || (0..records.len()).flat_map(move |item| ids_of(item).map(move |id| (item, id))),
            ids_of,
        );
        Some(item.map_or(found, |item| Found::Query { item, weak }))
    }

    /// The index of the batch's numbered scope of `records` (`BatchScopes::records_scope`), made
    /// at its first use, once for all the `Hit`s that ask it.
    fn numbered(&self, records: &[FastaRecord]) -> &crate::seqid::relation::QueryIndex {
        self.index
            .get_or_init(|| self.scopes.records_scope(records))
    }
}

/// Queries read without `-parse_deflines`: notes, in each batch, the subjects with parsed Seq-ids
/// of the final hit lists `hit_lists` whose Seq-align id the batch's scope finds as a generated id
/// (`ListedTitles::note_generated_ids`, the batch's scope of `scopes` as the check of line RG item
/// X7 makes it, `refuse_unreportable`), before the holders of the reported subjects are decided
/// (`ListedTitles::check_parsed_reports`; line DBID hr-2a, review 2 of phase B, H1): NCBI's scope
/// answers such an id with the query, never with another sequence's Bioseq.
pub(super) fn note_generated_ids(
    titles: Option<&mut database::ListedTitles<'_>>,
    hit_lists: &[Option<BlastpHitList>],
    scopes: BatchScopes<'_>,
) {
    let (Some(titles), None) = (titles, scopes.reports.query_scopes) else {
        return;
    };
    for batch in scopes.query_batches {
        let scope = || scopes.batch_scope(&batch.searched, true);
        let record = |item: usize| scopes.found_record(&batch.searched, item);
        let queries = crate::blastinput::query_batch::BatchQueries::Generated(
            crate::blastinput::query_batch::GeneratedQueries::new(
                &scope,
                None,
                scopes.generated_batch(&batch.searched),
            )
            .with_records(&record, true),
        );
        titles.note_generated_ids(hit_lists, batch.searched.clone(), &queries);
    }
}

/// The warning lines of each query of the call, which the first format writes once, before the
/// query's report (`QueryWarnings`): the reader's messages of the query's batch, then, unless the
/// first format is a Seq-annot (which writes no result warnings), the query's own messages (none
/// for rpsblast over several volumes).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:283-291
///
/// Also returned: by query, the queries' own messages kept for the later formats that write them
/// (`Posts::later`, `ReportOutputs::later_warnings`), also where the first format writes them;
/// `None` where they are not kept (`ReportOutputs::keeps_later_query_warnings`). Then whether the
/// lines hold the queries' own messages (`warning_flags`), for the posts made of them: a refusal
/// after this can change the first written format. Last, the queries' own messages for the
/// caller's observer (`FormatObserver::search_messages`), whichever formats the call writes: none
/// without an observer, nor in a PHI-BLAST call, whose queries' messages are
/// `phi_query_messages`'.
pub(super) fn query_warning_lines(
    prep: &ReportPrep<'_, '_>,
) -> (
    Vec<Vec<u8>>,
    Option<Vec<Vec<u8>>>,
    bool,
    crate::report::query_warnings::KeptMessages,
) {
    let ReportPrep {
        args,
        reports,
        ranges,
        query_records,
        query_valid,
        query_batch_skipped,
        filtered_empty,
        rps_multi_volume,
        ..
    } = *prep;
    let (result_warnings, later, later_subject) = warning_flags(prep);
    let observed = observes_messages(prep);
    let mut kept = crate::report::query_warnings::KeptMessages::default();
    let mut later_lines = Vec::new();
    let mut lines: Vec<Vec<u8>> = query_records
        .iter()
        .enumerate()
        .map(|(q_idx, record)| {
            // A deltablast round searched the query of its PSSM's Bioseq (`searched_letters`).
            let mut messages = crate::report::query_warnings::query_messages(
                searched_letters(reports.psi_round, record.seq()),
                query_valid[q_idx],
                reports.x_queries_before + q_idx < reports.identity_warned,
                filtered_empty && !query_batch_skipped[q_idx],
            );
            // rpsblast over several volumes: the merged results keep the errors of the volumes'
            // results and no warning (`s_CombineSearchSets`, rpsblast_local.cpp:165).
            if rps_multi_volume {
                messages.clear();
            }
            let mut lines = reports
                .reader_warnings
                .get(q_idx)
                .cloned()
                .unwrap_or_default();
            if result_warnings || later || observed {
                result_messages(args, later_subject, &mut messages);
            }
            if result_warnings || later {
                let text = query_warning_text(args, ranges, q_idx, record, &messages);
                // Both where the first format writes them and the caller takes each format's
                // (line WQA's walk F2, plan C', 2026-12-24).
                if later {
                    later_lines.push(text.clone());
                }
                if result_warnings {
                    lines.extend(text);
                }
            }
            if observed {
                kept.set(q_idx, messages);
            }
            lines
        })
        .collect();
    // A query whose ids repeat an earlier record's has the messages of its read: out of line,
    // so that only the values of the return stay live past the pass of the queries.
    if reports.query_scopes.is_some() {
        fix_repeat_warnings(prep, &mut lines, &mut later_lines, &mut kept);
    }
    (lines, later.then_some(later_lines), result_warnings, kept)
}

/// Whether `query_warning_lines` keeps the queries' messages for the caller's observer.
#[inline(always)]
fn observes_messages(prep: &ReportPrep<'_, '_>) -> bool {
    prep.outputs.observer.is_some() && prep.args.phi.is_none()
}

/// `query_warning_lines`' flags: whether the first format writes the warnings
/// (`result_warnings`), whether they are kept for the later formats (`later`), and whether the
/// call is a later subject's of deltablast's round 1 (`later_subject`).
#[inline(always)]
fn warning_flags(prep: &ReportPrep<'_, '_>) -> (bool, bool, bool) {
    let ReportPrep {
        args,
        outputs,
        reports,
        ..
    } = *prep;
    // A Seq-annot format writes no result warnings (`ReportFormat::writes_query_warnings`);
    // the warnings go with the first written format where it writes them, and are also kept for
    // the later formats that write them where the caller takes each format's (`later`).
    // PHI-BLAST's report writes them on its output (`phi_result_warnings`).
    // deltablast's domain section in an archive is a pairwise report, which writes them.
    let result_warnings =
        (outputs.first_writes_query_warnings() || args.section_in_archive()) && args.phi.is_none();
    let later = outputs.keeps_later_query_warnings() && args.phi.is_none();
    let later_subject = reports.psi_round.is_some_and(|io| io.later_subject);
    (result_warnings, later, later_subject)
}

/// In `query_warning_lines`, the warnings of the call's queries whose ids repeat an earlier
/// record's (`query_warnings::messages_of`): each replaces the one made with the query's own
/// messages. Every query has one line of `later_lines` where they are kept. rpsblast over several
/// volumes writes none of its messages.
#[cold]
#[inline(never)]
fn fix_repeat_warnings(
    prep: &ReportPrep<'_, '_>,
    lines: &mut [Vec<u8>],
    later_lines: &mut [Vec<u8>],
    kept: &mut crate::report::query_warnings::KeptMessages,
) {
    let ReportPrep {
        args,
        reports,
        ranges,
        query_records,
        query_valid,
        query_batch_skipped,
        filtered_empty,
        rps_multi_volume,
        ..
    } = *prep;
    let (result_warnings, later, later_subject) = warning_flags(prep);
    let observed = observes_messages(prep);
    if (result_warnings || later || observed) && !rps_multi_volume {
        let call_queries = lines.len();
        let warned = reports.identity_warned_in_call();
        let identity = crate::report::query_warnings::IdentityReset::of_call(
            warned,
            query_valid,
            query_batch_skipped.first() == Some(&true),
            reports.query_scopes,
            |query| query_records[query].seq().is_empty(),
        );
        crate::blastinput::query_batch::fix_call_repeats(
            reports.query_scopes,
            call_queries,
            |q_idx, repeat| {
                let record = &query_records[q_idx];
                let mut messages = crate::report::query_warnings::messages_of(
                    searched_letters(reports.psi_round, record.seq()),
                    crate::report::query_warnings::QueryRead::Protein,
                    Some(repeat),
                    query_valid[q_idx],
                    identity.filter(|_| q_idx < warned),
                    filtered_empty && !query_batch_skipped[q_idx],
                );
                result_messages(args, later_subject, &mut messages);
                if result_warnings || later {
                    let text = query_warning_text(args, ranges, q_idx, record, &messages);
                    if later {
                        later_lines[q_idx] = text.clone();
                    }
                    if result_warnings {
                        let reader = reports.reader_warnings.get(q_idx).map_or(0, Vec::len);
                        lines[q_idx].truncate(reader);
                        lines[q_idx].extend(text);
                    }
                }
                if observed {
                    kept.set(q_idx, messages);
                }
            },
        );
    }
}

/// Makes `messages`, those of a query's letters and read, the messages of its result
/// (`query_warning_lines`): a later subject's result of deltablast's round 1 of a subject set has
/// none of its query (`PsiRoundIo::later_subject`), and a PSSM search's (psiblast `-in_pssm`, a
/// later round) has those of `PsiBlastSetupScoreBlock` too, which NCBI keeps with the query's
/// others.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:188-193
#[inline(always)]
fn result_messages(args: &ResolvedBlastpArgs, later_subject: bool, messages: &mut Vec<String>) {
    if later_subject {
        messages.clear();
    } else if let Some(psi) = args.psi_search.as_deref() {
        messages.extend(psi.setup_messages.iter().cloned());
    }
}

/// The warning of query `q_idx` (`record`) with the messages `messages` of its result
/// (`result_messages`); inlined, so that the per-query pass is one body.
#[inline(always)]
fn query_warning_text(
    args: &ResolvedBlastpArgs,
    ranges: &BlastpRanges<'_>,
    q_idx: usize,
    record: &FastaRecord,
    messages: &[String],
) -> Vec<u8> {
    if let Some(psi) = args.psi_search.as_deref() {
        // psiblast `-in_pssm`: the label is the PSSM's Seq-id, the record's local id.
        pssm_hooks::pssm_query_warning(args.formatter_app().ncbi_name(), psi, record, messages)
    } else {
        crate::report::query_warnings::query_warning(
            args.formatter_app().ncbi_name(),
            args.first_query_ordinal + ranges.x_ordinal_base + ranges.query_input.ordinal(q_idx),
            record,
            messages,
        )
    }
}

/// Hands each query's messages to the caller's observer (`FormatObserver::search_messages`), an
/// empty list where it has none: PHI-BLAST's report's (`phi`, `phi_query_messages`), else those of
/// the warnings of the call's `queries` queries (`kept`, `query_warning_lines`).
pub(super) fn hand_over_messages(
    (queries, kept): (usize, &crate::report::query_warnings::KeptMessages),
    phi: Option<&[Vec<String>]>,
    observer: &mut dyn crate::api::local_blast::FormatObserver,
) {
    let Some(phi) = phi else {
        return kept.hand_over(queries, observer);
    };
    for (q_idx, messages) in phi.iter().enumerate() {
        observer.search_messages(
            q_idx,
            crate::report::query_warnings::search_messages(messages),
        );
    }
}

/// psiblast `-phi_pattern`: each query's messages, those of `query_warning_lines` and NCBI's
/// message of a matrix and gap costs without its table's Karlin block (`no_statistics`, for every
/// query): the text of PHI-BLAST's warnings (`phi_result_warnings`) and of the message of its
/// structured results (BLAST XML's `Iteration_message`, `report_write::write_phi_xml`; the XML2 and
/// JSON `message`, `report_write::phi_xml_results`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:170
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-226
pub(super) fn phi_query_messages(
    prep: &ReportPrep<'_, '_>,
    no_statistics: Option<&str>,
) -> Vec<Vec<String>> {
    let ReportPrep {
        reports,
        query_records,
        query_batch_skipped,
        filtered_empty,
        ..
    } = *prep;
    query_records
        .iter()
        .enumerate()
        .map(|(q_idx, record)| {
            // PHI-BLAST's score block is the pattern table's: no query's letters are checked for
            // Karlin-Altschul parameters (`psiblast_stop_at_invalid_query`).
            // A deltablast round searched the query of its PSSM's Bioseq (`searched_letters`).
            let seq = searched_letters(reports.psi_round, record.seq());
            let identity_cbs_reset = reports.x_queries_before + q_idx < reports.identity_warned;
            // Without a Karlin block the preliminary search, which adds this message, does not run
            // (`CLocalBlast::Run`).
            let empty_database =
                filtered_empty && !query_batch_skipped[q_idx] && no_statistics.is_none();
            let mut messages = match reports.query_scopes {
                None => crate::report::query_warnings::query_messages(
                    seq,
                    true,
                    identity_cbs_reset,
                    empty_database,
                ),
                Some(scopes) => {
                    // psiblast does not take IDENTITY: no order of its reset's message.
                    let identity = identity_cbs_reset
                        .then_some(crate::report::query_warnings::IdentityReset::Searched);
                    scopes.query_messages(seq, q_idx, true, identity, empty_database)
                }
            };
            messages.extend(no_statistics.map(str::to_string));
            messages
        })
        .collect()
}

/// psiblast `-phi_pattern`: each query's messages (`phi_query_messages`) as PHI-BLAST's report
/// writes them on its output (`query_warnings::phi_result_warning`).
pub(super) fn phi_result_warnings(
    prep: &ReportPrep<'_, '_>,
    messages: &[Vec<String>],
) -> Vec<Vec<u8>> {
    let ReportPrep {
        args,
        ranges,
        query_records,
        ..
    } = *prep;
    query_records
        .iter()
        .zip(messages)
        .enumerate()
        .map(|(q_idx, (record, messages))| {
            crate::report::query_warnings::phi_result_warning(
                args.first_query_ordinal
                    + ranges.x_ordinal_base
                    + ranges.query_input.ordinal(q_idx),
                record,
                messages,
            )
        })
        .collect()
}
/// How the pairwise reports (outfmt 0 to 4) of `format_plans` read each query's subjects, as their
/// writers read them: the first pairwise format's view (`pairwise_reading`; the formats of a run
/// whose loads they make share one view's order, `FormatThrow::and`); `None` without one.
fn first_pairwise_reading(
    args: &ResolvedBlastpArgs,
    format_plans: &[BlastpReport],
) -> Option<crate::report::pairwise::PairwiseReading> {
    format_plans
        .iter()
        .find_map(|outfmt| pairwise_reading(args, *outfmt))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2198
/// What query `query`'s pairwise report (outfmt 0 to 4) of the results `shown` reads, by the key
/// that the list names the subjects by, a database's rank or a `-subject` record's index
/// (`QueryGroup::read_order` of each result's rows' hits as the writer reads them, `reading`; a
/// subject with parsed Seq-ids in `parsed`, by that key, joins the hit before as NCBI joins
/// it before the sort and in the reread after it, `db_subject::read_joins`; psiblast's
/// later round's two-part table, `found_before`): one result but PHI-BLAST's, whose report shows
/// the description lines of each pattern occurrence's result in turn, then the alignments of each
/// in turn (`PhiCall::lookup_results`, `report::phi_round`), each result's lines and alignments
/// counted apart (`-num_descriptions`, `-num_alignments`). The one producer of that order for a
/// database's loads (`ListedTitles::hit_loads`, the texts of the reads) and the reads of the
/// `-subject` records (`RecordReads::add_report_reads`; line DBID-HLB item hlb-b3, review rvb3 B1
/// and S1).
pub(super) fn pairwise_read_order(
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    shown: &[Option<BlastpHitList>],
    query: usize,
    engine_counts: &EngineCounts,
    reading: crate::report::pairwise::PairwiseReading,
    found_before: Option<&[bool]>,
) -> crate::report::db_subject::PairwiseReads {
    let mut results = shown.iter().map(|result| {
        crate::report::x_pairwise_par::QueryGroup::read_order(
            pairwise_hits(std::slice::from_ref(result), query, engine_counts),
            pairwise_scores,
            crate::report::db_subject::read_joins(|at: u32| {
                parsed.get(at as usize).and_then(Option::as_deref)
            }),
            crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
            reading,
            false,
            found_before,
        )
    });
    let first = results.next().unwrap_or_default();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2110-2116
    // Where the first result has no hits the report says so and reads nothing, whatever the
    // other occurrences found (`report::phi_round`'s `No hits found`).
    if first.hits.is_empty() {
        return first;
    }
    results.fold(first, then_result)
}

/// The reads of a report of the results whose reads are `before`, then of the result whose reads
/// are `next` (`pairwise_read_order`): the description lines of `before`, then those of `next`;
/// the alignments of `before`, then those of `next`. The aligned hits come first
/// (`PairwiseReads::aligned`: `before`'s, then `next`'s), then the other hits; a subject that
/// both results show is a hit of each, whose second read finds the first's load.
fn then_result(
    before: crate::report::db_subject::PairwiseReads,
    next: crate::report::db_subject::PairwiseReads,
) -> crate::report::db_subject::PairwiseReads {
    let (aligned, next_aligned) = (before.aligned, next.aligned);
    let before_len = before.hits.len();
    let at_before = |hit: usize| {
        if hit < aligned {
            hit
        } else {
            hit + next_aligned
        }
    };
    let at_next = |hit: usize| {
        if hit < next_aligned {
            aligned + hit
        } else {
            before_len + hit
        }
    };
    let described = (before.described.iter())
        .map(|&(hit, nth)| (at_before(hit), nth))
        .chain((next.described.iter()).map(|&(hit, nth)| (at_next(hit), nth)))
        .collect();
    let (mut hits, mut next_hits) = (before.hits, next.hits);
    let before_rest = hits.split_off(aligned);
    let next_rest = next_hits.split_off(next_aligned);
    hits.extend(next_hits);
    hits.extend(before_rest);
    hits.extend(next_rest);
    crate::report::db_subject::PairwiseReads {
        hits,
        described,
        aligned: aligned + next_aligned,
    }
}

/// The HSPs of query `query`'s hit list `shown` that its pairwise report reads, in the order of
/// its rows, each with the key of its subject and its Seq-align's `num_ident` (`engine_counts`):
/// those of `pairwise_read_order`.
fn pairwise_hits(
    shown: &[Option<BlastpHitList>],
    query: usize,
    engine_counts: &EngineCounts,
) -> impl Iterator<Item = (u32, (crate::common::Hit, usize))> {
    collect_hits_and_methods_from_hit_lists(shown, query, engine_counts, Stop::NONE)
        .into_iter()
        .map(|(hit, _, seqalign_num_ident, _)| (hit.s_idx, (hit, seqalign_num_ident)))
}

/// The values of the row of an HSP of `pairwise_hits` that a pairwise report sorts by.
fn pairwise_scores(
    (hit, seqalign_num_ident): &(crate::common::Hit, usize),
) -> crate::report::hit_sort::HspScores {
    crate::report::hit_sort::HspScores::of_hit(hit, *seqalign_num_ident as i64)
}

/// How the report of the format `outfmt` reads each query's subjects where it is a pairwise one
/// (outfmt 0 to 4; `PairwiseView::reading` of `-sorthits`, `-sorthsps`, `-num_descriptions` and
/// `-num_alignments`, both the hit list size for an output format above 4,
/// `blastinput::report_counts::report_counts_from`): the one answer for a database's loads
/// (`prefetch_reported_subjects`, the first pairwise format's) and the reads of the `-subject`
/// records (`format_report_reading`, each format's). `None` for the other formats.
fn pairwise_reading(
    args: &ResolvedBlastpArgs,
    outfmt: BlastpReport,
) -> Option<crate::report::pairwise::PairwiseReading> {
    match outfmt {
        BlastpReport::Pairwise(view) => Some(view.reading(
            args.sort,
            crate::report::db_subject::Shown {
                descriptions: args.num_descriptions,
                alignments: args.num_alignments,
            },
        )),
        _ => None,
    }
}

/// A value held only where it is not its resting state (its `Default`): the lists that are empty
/// for most results of a deltablast `-subject` set, which holds one result for each query and
/// record (480,000 at 20 queries and 24,000 records) from its prefetch to its report. Reads see
/// the resting value where none is held; a write holds one.
pub(super) trait Resting: Default + Sync + Send + 'static {
    fn is_resting(&self) -> bool;
    fn resting() -> &'static Self;
}

pub(super) struct Sparse<T: Resting>(Option<Box<T>>);

impl<T: Resting> Sparse<T> {
    pub(super) fn of(value: T) -> Self {
        Self((!value.is_resting()).then(|| Box::new(value)))
    }

    pub(super) fn into_value(self) -> T {
        self.0.map_or_else(T::default, |value| *value)
    }
}

impl<T: Resting> std::ops::Deref for Sparse<T> {
    type Target = T;

    fn deref(&self) -> &T {
        match &self.0 {
            Some(value) => value,
            None => T::resting(),
        }
    }
}

impl<T: Resting> std::ops::DerefMut for Sparse<T> {
    fn deref_mut(&mut self) -> &mut T {
        self.0.get_or_insert_with(Default::default)
    }
}

/// A list whose entries are all the resting value (`Default`) held as its length, with no heap
/// piece: the warning lines and record sets of a `-subject` set's results, one entry for each
/// query or format, none of them with anything in it.
#[expect(
    clippy::box_collection,
    reason = "held for each query and record of a `-subject` set, most of them blank: a boxed list \
              keeps the blank ones at 16 bytes, not a list's 24"
)]
pub(super) enum Blanks<T> {
    Blank(usize),
    Held(Box<Vec<T>>),
}

impl<T: Default + Clone + PartialEq> Blanks<T> {
    pub(super) fn of(list: Vec<T>) -> Self {
        let blank = T::default();
        match list.iter().all(|entry| *entry == blank) {
            true => Self::Blank(list.len()),
            false => Self::Held(Box::new(list)),
        }
    }

    pub(super) fn into_vec(self) -> Vec<T> {
        match self {
            Self::Blank(len) => vec![T::default(); len],
            Self::Held(list) => *list,
        }
    }
}

/// The walks of a call's throw answers (`ReportedPrefetch::walks`), each held only where it noted
/// something: the walk of a call whose reports read no subject's record (a `-subject` set's) is
/// `HitLoads::default()`, 1.3 KB of empty tables, which a deltablast batch of 20 queries and
/// 24,000 records would hold 480,000 times between its prefetch and its reports.
pub(super) enum Walks {
    /// Every answer's walk is the empty one: held as their number, with no heap piece.
    Resting(usize),
    Held(Vec<Option<Box<crate::report::db_subject::HitLoads>>>),
}

impl Walks {
    pub(super) fn of(walks: Vec<crate::report::db_subject::HitLoads>) -> Self {
        if walks.iter().all(|walk| walk.is_resting()) {
            return Self::Resting(walks.len());
        }
        Self::Held(
            walks
                .into_iter()
                .map(|walk| (!walk.is_resting()).then(|| Box::new(walk)))
                .collect(),
        )
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &crate::report::db_subject::HitLoads> {
        let count = match self {
            Self::Resting(count) => *count,
            Self::Held(walks) => walks.len(),
        };
        (0..count).map(move |answer| self.of_answer(answer))
    }

    /// The walk of the throw answer `answer` of the call.
    pub(super) fn of_answer(&self, answer: usize) -> &crate::report::db_subject::HitLoads {
        match self {
            Self::Resting(count) => {
                assert!(answer < *count, "a walk of an answer of the call");
                Self::resting_walk()
            }
            Self::Held(walks) => match &walks[answer] {
                Some(walk) => walk,
                None => Self::resting_walk(),
            },
        }
    }

    fn resting_walk() -> &'static crate::report::db_subject::HitLoads {
        static RESTING: std::sync::LazyLock<crate::report::db_subject::HitLoads> =
            std::sync::LazyLock::new(Default::default);
        &RESTING
    }
}

/// What the prefetch of the reported subjects gives the reports (`prefetch_reported_subjects`).
pub(super) struct ReportedPrefetch {
    /// The texts of the subjects that a query's report reads one by one where its batch's
    /// prefetch is off, where the first format places them (`ReportFormat::places_subject_reads`).
    pub(super) subject_reads: SubjectReads,
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-277
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
    /// Whether a run of the BLAST archive alone prefetches the batches too, and so makes the posts
    /// of `posts` (`query_warnings::query_posts`): psiblast calls the prefetch before it writes
    /// the archive, and at `PRE_FETCH_SEQS_LIMIT` `INT_MAX` it runs for the archive as for any
    /// format (`PrefetchFormat::reads_at` of the archive at the call's limit, read once for the
    /// run, `BatchPrefetch::limit`); deltablast's are written as made (`posts_as_made`).
    pub(super) archive_prefetches: bool,
    /// What the reports do at each subject's `Hit` and row (`ListedTitles::hit_loads`), one walk
    /// per throw answer of the call (`answers`, by answer), for the writers: each format reads
    /// its answer's (`answers.answer_of`), the run-wide reads the first format's
    /// ([`ReportedPrefetch::hit_loads`]).
    pub(super) walks: Walks,
    /// NCBI's posts of each read of a reported subject's definition line by the formatter of a
    /// run whose reads LOSAT writes (`shared::TitleReads::Prefetched`; `ListedTitles::title_decodes`).
    pub(super) title_decodes: crate::report::query_warnings::TitleDecodes,
    /// Whether the call's walk of `-db` makes the report that a domain section's arrival made
    /// before the call's prefetch (`CallReads::held_made_first`, `made_first_walk`).
    makes_first: bool,
    /// Whether the first format's held database reports make their lookups at their arrival
    /// (`read_taxids`' `opens` off).
    pub(super) held_reads: bool,
    /// deltablast's `-show_domain_hits`: the domain database and the ranks of `shown_records`
    /// whose records are its sequences' (`DomainRecords`); `None` where none is.
    pub(super) domain: Option<DomainRecords>,
    /// The call's throw answers (`call_answers`), whose checks of each answer's formats
    /// `refuse_unreportable` makes apart (`query_bioseq::per_answer`).
    pub(super) answers: crate::report::db_subject::FormatAnswers,
    /// With more than one throw answer, each answer's records (`shown_records` and
    /// `scoped_records` of its formats' reports, `check_call_reports`), by answer; `None` for an
    /// answer none of whose formats stays; with one answer the records are the call's
    /// (`shown_records`). And what NCBI's run reads of each reported subject, by rank, for the
    /// formats of each answer whose check made them (`check_answer_reports`' `RunReads`;
    /// `AnswerRecords::reads_of`), which the pairwise reports' checks of their shown titles take
    /// (line RG-XT item X7-2h-U12, U10G's KNOWN 1 in BLASTP and psiblast). Empty where the call has
    /// one answer whose check made no reads (the default path).
    pub(super) answer_records: AnswerRecords,
    /// What is empty for most calls (`ReportedLists`).
    pub(super) lists: Sparse<ReportedLists>,
}

/// The lists of a call's prefetch that its reports read and that are empty for most calls (a
/// `-subject` set's among them): posts, texts of loads, holders' records (`ReportedPrefetch`'s
/// fields of the same names, read through its `Deref`). Held only where one is not empty
/// (`Sparse`).
#[derive(Default)]
pub(super) struct ReportedLists {
    /// NCBI's posts of the titles that each batch's Seq-aligns read (with those of its prefetch's
    /// loads where LOSAT writes the run's reads, `ListedTitles::title_posts`, a call of one format
    /// only), by the batch's first query, which go before the batch's prefetch posts (`posts`):
    /// the BLAST archive's too, not the first format's own (`query_warnings::query_posts`).
    pub(super) title_posts: Vec<(usize, crate::report::diag_log::Posts)>,
    /// The posts of each batch's prefetch, by the batch's first query, which go after the
    /// reader's messages of the batch (`query_warnings::query_posts`): the first format's own,
    /// but where a run of the BLAST archive alone prefetches too (`archive_prefetches`).
    pub(super) posts: Vec<(usize, crate::report::diag_log::Posts)>,
    /// The posts of each batch's prefetch of the other answer of NCBI's `s_PreFetchSeqs`, by the
    /// batch's first query (`other_answer_prefetch_posts`), of each throw answer whose formats
    /// prefetch by it (by the answer's index, each its own run alone), which only a later format
    /// of that answer writes (`Posts::other_answer`).
    pub(super) other_posts: Vec<(usize, Vec<(usize, crate::report::diag_log::Posts)>)>,
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
    /// What NCBI writes while it makes the PSSMs of `-out_pssm`, by throw answer (its index) and
    /// query (`file_read_messages`), where the caller has receivers: the warnings of the PSSMs'
    /// reads and the taxonomy texts of their loads. Both depend on what the run's reports loaded
    /// before, so they are no lines of every format's run: each format's receiver takes its
    /// answer's (`add_pssm_messages`). Those of a round's next PSSM come from the round's outcome
    /// (`RoundOutcome::read_messages`).
    pub(super) pssm_messages: Vec<(usize, FileReadMessages)>,
    /// rpsblast: the posts of each batch's search start, by the batch's first query, which go
    /// after the batch's request (`common::database::rps_batch_posts`); empty for the others.
    pub(super) search_posts: Vec<(usize, crate::report::diag_log::Posts)>,
    /// The records of the holders that the reports write for subjects, by rank
    /// (`ListedTitles::check_parsed_reports`), which `run_call` puts in the subjects' places
    /// (`ListedTitles::show_holders`) before the writers read them.
    pub(super) shown_records: Vec<(usize, crate::report::shown_bioseq::ShownBioseq)>,
    /// The records that the reports of some query batches only write for subjects, with the
    /// scopes of those batches (`database::ShownRecords::scoped`, line DBID hlb): not in the
    /// subjects' places, but by the pair of a query of those batches and the subject's rank
    /// (`HeldLetters::recounted`); empty where the call's reports are of one query batch.
    pub(super) scoped_records: Vec<(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)>,
    /// The texts of the loads of the held reports that the call makes, where NCBI makes each
    /// (`BlastpDatabase::held_arrival`), for the first format's writer.
    pub(super) held_arrivals: Vec<crate::report::blast_xml2::HeldArrival>,
    /// The records that the call's walk gives the `Hit`s that the calls before handed on where it
    /// makes their report, other than those that the calls of their reports wrote
    /// (`BlastpDatabase::check_held_in`), for the writer (`held_report::KeptRecords`).
    pub(super) made_records: Vec<crate::algorithm::blastp::held_report::MadeRecord>,
    /// The subjects, by rank, that `-db`'s data loader loads in this call for each of its batches
    /// that holds a query whose XML2 and JSON report NCBI makes after it dropped the query from
    /// its scope, by the run's searched queries of that batch (`BlastpReports::run_batch`), for
    /// the check of those queries' Seq-ids once per batch, at its end
    /// (`query_bioseq::DroppedQueries::refuse_batch_loads`, which gathers the loads of the batch's
    /// calls): the batch's loads (`LoadedBefore::subjects`), but those that deltablast's
    /// `-show_domain_hits` shows from the domain database, whose loader loads them
    /// (`DomainRecords`). Only the batches with a query whose record holds `-db`'s answer, of the
    /// calls of `-db` (not a domain section's).
    pub(super) dropped_loads: Vec<(Range<usize>, Vec<usize>)>,
}

impl Resting for ReportedLists {
    fn is_resting(&self) -> bool {
        let ReportedLists {
            title_posts,
            posts,
            other_posts,
            pssm_messages,
            search_posts,
            shown_records,
            scoped_records,
            held_arrivals,
            made_records,
            dropped_loads,
        } = self;
        title_posts.is_empty()
            && posts.is_empty()
            && other_posts.is_empty()
            && pssm_messages.is_empty()
            && search_posts.is_empty()
            && shown_records.is_empty()
            && scoped_records.is_empty()
            && held_arrivals.is_empty()
            && made_records.is_empty()
            && dropped_loads.is_empty()
    }

    fn resting() -> &'static Self {
        static RESTING: std::sync::LazyLock<ReportedLists> =
            std::sync::LazyLock::new(Default::default);
        &RESTING
    }
}

impl std::ops::Deref for ReportedPrefetch {
    type Target = ReportedLists;

    fn deref(&self) -> &ReportedLists {
        &self.lists
    }
}

impl std::ops::DerefMut for ReportedPrefetch {
    fn deref_mut(&mut self) -> &mut ReportedLists {
        &mut self.lists
    }
}

/// The taxonomy texts of the loads of PSSMs (`ListedTitles::pssm_load_texts`), by query in the
/// order of the queries: each read's subject, in the order of the reads, with its text (empty for
/// none).
pub(super) type PssmLoadTexts = Vec<(usize, Vec<(u32, Vec<u8>)>)>;

/// The messages of the reads of `-out_pssm`'s PSSMs, by query in the order of the queries
/// (`psi_round::PssmMaking::file_messages`).
type FileReadMessages = Vec<(usize, crate::algorithm::psiblast::pssm::PssmReadMessages)>;

impl ReportedPrefetch {
    /// The walk of `-db` that a failure of the call's refusals after this prefetch
    /// (`refuse_unreportable`) carries to the domain section whose arrival made its report
    /// (`ErrorAfterBatchReports::with_made_first_walk`); `None` where the walk makes no such report.
    pub(super) fn made_first_walk(
        &self,
    ) -> Option<crate::algorithm::blastp::held_report::MadeFirstWalk> {
        self.makes_first.then(|| {
            crate::algorithm::blastp::held_report::MadeFirstWalk::of(
                self.hit_loads().made(),
                &self.made_records,
            )
        })
    }

    /// The messages of the reads of `-out_pssm`'s PSSMs in the run alone of throw answer `answer`
    /// (`pssm_messages`).
    fn messages_of(
        &self,
        answer: usize,
    ) -> &[(usize, crate::algorithm::psiblast::pssm::PssmReadMessages)] {
        (self.pssm_messages.iter())
            .find(|(of, _)| *of == answer)
            .map_or(&[], |(_, messages)| messages)
    }

    /// Where the caller has receivers, puts into `files` the messages of the first format that
    /// has not failed alone, which writes the diagnostics and whose receiver copies them
    /// (`add_pssm_messages`, which takes that format from here): the files' own are the lead
    /// walk's of the time they were made (`make_pssms`), whose formats a later check can have
    /// refused. In a later search of the call the files have none: what its first format's run
    /// writes there goes to its receiver alone, as the others' (`local_blast::later_receivers`).
    pub(super) fn lead_pssm_messages(
        &self,
        outputs: &ReportOutputs<'_>,
        files: &mut PssmFiles,
    ) -> Option<usize> {
        outputs.later_warnings.as_ref()?;
        if outputs.later_search() {
            files.set_read_messages(Vec::new());
            return None;
        }
        let lead = outputs.lead()?;
        files.set_read_messages(self.messages_of(self.answers.answer_of(lead)).to_vec());
        Some(lead)
    }

    /// Adds to the caller's receiver of each format of the call that has not failed alone what
    /// NCBI writes while its run makes `-out_pssm`'s PSSMs (`pssm_messages` of its answer), once,
    /// after the call's reports. Those of the format `lead` are the ones that the diagnostics hold
    /// (`lead_pssm_messages`, `PssmFiles::take_read_warnings`), and its receiver notes them as a
    /// copy (`local_blast::LaterPosts::copy`), also where its report has stopped since: the
    /// diagnostics have them whole. Those of a round's next PSSM go with the round
    /// (`psi_round::write_pssm_messages`).
    pub(super) fn add_pssm_messages(&self, outputs: &mut ReportOutputs<'_>, lead: Option<usize>) {
        let Some(receivers) = outputs.later_warnings.as_deref_mut() else {
            return;
        };
        for (index, (format, receiver)) in outputs.formats.iter().zip(receivers).enumerate() {
            let written = lead == Some(index);
            if format.refusal.refused() && !written {
                continue;
            }
            for (_, messages) in self.messages_of(self.answers.answer_of(index)) {
                match written {
                    true => receiver.copy(&messages.bytes()),
                    false => receiver.own.extend_from_slice(&messages.bytes()),
                }
            }
        }
    }

    /// The records that the reports of the formats of throw answer `answer` write for subjects
    /// and those that the reports of some query batches only write (`shown_records`,
    /// `scoped_records`): the call's with one answer.
    pub(super) fn records_of(
        &self,
        answer: usize,
    ) -> (
        &[(usize, crate::report::shown_bioseq::ShownBioseq)],
        &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
    ) {
        Self::records_in(
            &self.answer_records,
            (&self.shown_records, &self.scoped_records),
            answer,
        )
    }

    /// `records_of` from the fields that hold the records (`answer_records`, and `call`: the
    /// call's `shown_records` and `scoped_records`), for a reader that has moved other fields out
    /// of the prefetch (`report_call`'s view of each format's answer, line DBID hlb 2c).
    pub(super) fn records_in<'r>(
        answer_records: &'r AnswerRecords,
        call: RecordsOf<'r>,
        answer: usize,
    ) -> RecordsOf<'r> {
        match answer_records.records_of(answer) {
            None => call,
            Some(records) => records.map_or((&[], &[]), |records| (&records.call, &records.scoped)),
        }
    }

    /// The walk of the call's first format's throw answer (`db_subject::FormatAnswers::FIRST`),
    /// which the run-wide reads take (the posts and texts of the first format's own).
    pub(super) fn hit_loads(&self) -> &crate::report::db_subject::HitLoads {
        self.walks
            .of_answer(crate::report::db_subject::FormatAnswers::FIRST)
    }

    /// The throw answer whose records are `shown_records` and `scoped_records` (the first
    /// answer with records, `check_call_reports`; the first answer where none has any): the
    /// answer of the call's first record set (`record_sets`), whose walk that set's recount of
    /// the holders' letters reads (`HitLoads::scope_reports`).
    pub(super) fn first_set_answer(&self) -> usize {
        self.answer_records
            .first_with_records()
            .unwrap_or(crate::report::db_subject::FormatAnswers::FIRST)
    }

    /// The record sets of the call's throw answers (line RG item X7-2h, lead answer L14, design
    /// 2.2 (d)): the answers of which some format `stays` (is written) and whose records
    /// (`records_of`) are equal, and whose walks give each scope of the scoped records the same
    /// reports (`HitLoads::scope_reports`, which their recount reads), share one set. By
    /// answer, its set (0: that of `first_set_answer`; also for an answer none of whose formats
    /// stays, which writes nothing), and by set, the answer whose records and walk the set
    /// reads. A call of one throw answer has one set.
    pub(super) fn record_sets(&self, stays: impl Fn(usize) -> bool) -> (Vec<usize>, Vec<usize>) {
        let same = |reader: usize, answer: usize| {
            same_record_set(
                (self.records_of(reader), &|scope: u32| {
                    self.walks.of_answer(reader).scope_reports(scope)
                }),
                (self.records_of(answer), &|scope: u32| {
                    self.walks.of_answer(answer).scope_reports(scope)
                }),
            )
        };
        record_sets_of(
            (self.answers.answers().len(), self.first_set_answer()),
            stays,
            same,
        )
    }
}

/// The records that the reports of a throw answer's formats write (`ReportedPrefetch::records_of`):
/// for subjects, and for the pairs of a query of some query batches and a subject.
pub(super) type RecordsOf<'r> = (
    &'r [(usize, crate::report::shown_bioseq::ShownBioseq)],
    &'r [(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
);

/// Whether two throw answers share one record set (`ReportedPrefetch::record_sets`): their
/// records are equal, and their walks' reports of each scope of the scoped records
/// (`HitLoads::scope_reports`, which the recount of the holders' letters reads) are too.
fn same_record_set(
    (records, reports): (RecordsOf<'_>, &dyn Fn(u32) -> Range<usize>),
    (other, other_reports): (RecordsOf<'_>, &dyn Fn(u32) -> Range<usize>),
) -> bool {
    records == other
        && records
            .1
            .iter()
            .flat_map(|(_, scopes, _)| scopes)
            .all(|&scope| reports(scope) == other_reports(scope))
}

/// The record sets of `answers` throw answers whose first set reads answer `first`
/// (`ReportedPrefetch::record_sets`): by answer, its set (0 for an answer none of whose formats
/// `stays`), and by set, the first answer of the set (`same` as each answer of it). One answer
/// gives one set.
fn record_sets_of(
    (answers, first): (usize, usize),
    stays: impl Fn(usize) -> bool,
    same: impl Fn(usize, usize) -> bool,
) -> (Vec<usize>, Vec<usize>) {
    let mut readers = vec![first];
    if answers == 1 {
        return (vec![0], readers);
    }
    let of_answer = (0..answers)
        .map(|answer| {
            if !stays(answer) {
                return 0;
            }
            match readers.iter().position(|&reader| same(reader, answer)) {
                Some(set) => set,
                None => {
                    readers.push(answer);
                    readers.len() - 1
                }
            }
        })
        .collect();
    (of_answer, readers)
}

/// The record set of each format of a call (decision KB-65-PERFMT, review rv2011b H1): its throw
/// answer's (`set_of_answer`, by answer, `ReportedPrefetch::record_sets`) where its rows read the
/// notes of one batch's scope, else the set that reads that answer's set's reader (`readers`, by
/// set) in the scope that the format keeps (`QueryScopeSpan::of`: outfmt 5 of a call that keeps
/// the run's scope apart, `FoundShown::keeps_scopes_apart`), one per such pair, after the
/// answers' sets (pushed on `readers`). `formats` gives each format's answer and scope in format
/// order (`QueryScopeSpan::Batch` for a format that failed alone, which reads no set). By format,
/// its set; by set, the scope whose finds its rows and recount read (`ListedTitles::found_at_in`).
/// A call that keeps one scope's notes has the answers' sets alone.
pub(super) fn format_record_sets(
    (set_of_answer, readers): (&[usize], &mut Vec<usize>),
    formats: impl IntoIterator<Item = (usize, QueryScopeSpan)>,
) -> (Vec<usize>, Vec<QueryScopeSpan>) {
    let mut scopes = vec![QueryScopeSpan::Batch; readers.len()];
    let of_format = formats
        .into_iter()
        .map(|(answer, scope)| {
            let set = set_of_answer[answer];
            if scope == QueryScopeSpan::Batch {
                return set;
            }
            let reader = readers[set];
            match (0..readers.len()).position(|set| readers[set] == reader && scopes[set] == scope)
            {
                Some(set) => set,
                None => {
                    readers.push(reader);
                    scopes.push(scope);
                    readers.len() - 1
                }
            }
        })
        .collect();
    (of_format, scopes)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
/// The subjects for which NCBI's scope gives a sequence of another loader's database than the
/// call's (`-show_domain_hits`): of the main report, deltablast's domain database's
/// (`database::ListedTitles::domain_shown`); of a domain section, `-db`'s
/// (`ListedTitles::section_shown`). That database's headers and letters the reports read for them
/// (`check_reported_title`, `HeldLetters`; `database_of`), and their records, by rank
/// (ascending), the checks of the reports take as the subjects' Bioseqs
/// (`ListedTitles::check_parsed_reports`) and `run_call` puts in their places with the holders'.
pub(super) struct DomainRecords {
    /// The domain database, for the main report's subjects; `None` for a domain section's, whose
    /// records are `-db`'s (`DomainResults::scope_next`).
    side: Option<std::sync::Arc<super::delta_hooks::DomainSide>>,
    records: Vec<(usize, crate::report::shown_bioseq::ShownBioseq)>,
    /// The main report's subjects without parsed Seq-ids for which the domain loader serves its
    /// sequence without them, by rank (ascending; `database::OrdinalShown`).
    ordinals: Vec<(usize, database::OrdinalShown)>,
}

impl DomainRecords {
    /// The records `records` (by rank, ascending) of the domain database of `side`; every report
    /// of `hit_lists` (and its further prefetched subjects, `call_reads`) that has one of those
    /// subjects finds it in the domain database before `-db`'s loader is asked, so the call's walk
    /// loads nothing of it (`CallReads::found`), while its rows read the domain sequence's
    /// loaded Bioseq (`CallReads::domain`). A PSSM's read of one (the rounds' PSSMs,
    /// `CallReads::after`) reads the domain sequence's letters (`ListedTitles::pssm_holds`),
    /// and none of `-db`'s (the walk's `load_after`).
    fn of(
        side: std::sync::Arc<super::delta_hooks::DomainSide>,
        (records, ordinals): database::DomainShown,
        hit_lists: &[Option<BlastpHitList>],
        call_reads: &mut crate::report::db_subject::CallReads,
    ) -> Self {
        let domain = Self {
            side: Some(side),
            records,
            ordinals,
        };
        call_reads.found.extend(
            database::ListedTitles::walked_subjects(hit_lists, &call_reads.prefetched)
                .filter(|&(_, rank)| domain.has(rank)),
        );
        // The Bioseq of a sequence without parsed Seq-ids is one whatever its lines.
        call_reads.domain.extend(
            (domain.records.iter())
                .map(|(rank, bioseq)| {
                    let line = bioseq.record.bioseq_line() as u32;
                    (*rank, (bioseq.ordinal(), line))
                })
                .chain((domain.ordinals.iter()).map(|(rank, shown)| (*rank, (shown.ordinal, 0)))),
        );
        domain
    }

    /// Whether the subject of rank `rank` is the other loader's.
    fn has(&self, rank: usize) -> bool {
        self.records
            .binary_search_by_key(&rank, |&(shown, _)| shown)
            .is_ok()
            || self
                .ordinals
                .binary_search_by_key(&rank, |&(shown, _)| shown)
                .is_ok()
    }

    /// The subjects of the other loader's sequences and those sequences' ordinal ids, by which
    /// the reports read their letters and lengths (`HeldLetters`) and the PSSMs theirs
    /// (`ListedTitles::pssm_holds`), with parsed Seq-ids and without (by rank, ascending in each).
    fn held(&self) -> impl Iterator<Item = (usize, u32)> + '_ {
        let records = self
            .records
            .iter()
            .map(|(rank, bioseq)| (*rank, bioseq.ordinal()));
        let ordinals = self
            .ordinals
            .iter()
            .map(|(rank, sequence)| (*rank, sequence.ordinal));
        records.chain(ordinals)
    }

    /// A domain section's records of `-db`'s sequences, by rank (ascending): the Bioseqs that
    /// the scope's prefetch of the section's batch loads from `-db` by their Seq-align ids, with
    /// one round (`psi_round::section_db_loads`).
    pub(super) fn records(&self) -> &[(usize, crate::report::shown_bioseq::ShownBioseq)] {
        &self.records
    }

    /// The main report's subjects without parsed Seq-ids whose places show a domain sequence
    /// without them (`database::ListedTitles::show_ordinals`).
    pub(super) fn ordinals(&self) -> &[(usize, database::OrdinalShown)] {
        &self.ordinals
    }

    /// The domain database and the records, for the PSSMs' reads (`ListedTitles::pssm_holds`);
    /// `None` for a domain section's records, whose call reads no PSSM.
    fn for_pssm(domain: Option<&Self>) -> Option<(&database::BlastpDatabase, Vec<(usize, u32)>)> {
        let domain = domain?;
        let mut held: Vec<(usize, u32)> = domain.held().collect();
        held.sort_unstable_by_key(|&(rank, _)| rank);
        Some((domain.side.as_deref()?.database(), held))
    }

    /// The database whose sequence the reports read for the subject of rank `rank`: the other
    /// loader's where its record is (`has`; the domain database, or `-db` for a domain section,
    /// `next`), else the call's, `call`.
    pub(super) fn database_of<'d>(
        domain: Option<&'d Self>,
        rank: usize,
        (call, next): (
            &'d database::BlastpDatabase,
            Option<&'d database::BlastpDatabase>,
        ),
    ) -> &'d database::BlastpDatabase {
        match domain {
            Some(domain) if domain.has(rank) => match &domain.side {
                Some(side) => side.database(),
                None => next.expect("a domain section's records are -db's"),
            },
            _ => call,
        }
    }
}

/// Check the reported subjects before any format is written and read each query batch's prefetch
/// of them: the database titles and the subjects with parsed Seq-ids that the reports of the
/// batches before a prefetch's stop show and LOSAT does not write as NCBI does are refused, and
/// the stopping batch's prefetch returns NCBI's error. The texts of a batch's prefetch go to the
/// returned posts (`ReportedPrefetch::posts`), with its first query, after the reader's messages
/// of the batch; where a batch's prefetch is off, the texts of the subjects that a query's report
/// reads go to the query's warning lines, or to the returned `ReportedPrefetch::subject_reads`
/// where the first format places them (`ReportFormat::places_subject_reads`), and the texts of
/// the loads of a query's PSSM go to the PSSM files' read messages (`psiblast_pssms`) or to the
/// round's outcome. Also returned: what the XML2 and JSON reports do at each subject's `Hit`
/// (`ListedTitles::hit_loads`), for the writer. Where the call's walk makes the report that a
/// domain section's arrival made before its prefetch (`CallReads::held_made_first`), that walk
/// goes to `made_first_walk` where the function fails after it made it (`WalkOnFailure`), and the
/// returned prefetch gives it for the refusal of an unreportable subject after that
/// (`ReportedPrefetch::made_first_walk`, `ErrorAfterBatchReports::with_made_first_walk`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-772
pub(super) fn prefetch_reported_subjects(
    prep: &ReportPrep<'_, '_>,
    query_warning_lines: &mut [Vec<u8>],
    psiblast_pssms: &mut Option<PssmFiles>,
    refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
    made_first_walk: &mut Option<crate::algorithm::blastp::held_report::MadeFirstWalk>,
) -> Result<ReportedPrefetch> {
    let ReportPrep {
        args,
        outputs,
        reports,
        ranges,
        query_batches,
        database,
        listed_titles,
        format_plans,
        hit_lists,
        phi,
        engine_counts,
        psiblast_hits_found,
        batches_prefetch,
        prefetch_taxids,
        prefetch_only,
        psiblast_prefetched,
        batch_ranges,
        batch_prefetch,
        pssm_reads,
        query_records,
        psi_found_before,
        prefetch_format,
        ..
    } = *prep;
    let pssm_made = prep.pssm_making.made;
    // Whether the reports write the same where every load of a subject with a positive taxid throws
    // (`db_subject::unchanged_by_load_throws`, of psiblast's formats as of blastp's, as
    // `query_warning_lines` reads them, each as its writer reads the subjects: `read_outfmts`, of
    // the formats that have not failed alone: `live_outfmts`); psiblast's PSSM reads no letters of
    // such a subject (`ListedTitles::pssm_reads`).
    let read_outfmts = prep.read_outfmts();
    let live = live_outfmts(&read_outfmts, &*refusals);
    let reports_unchanged_by_load_throws =
        crate::report::db_subject::unchanged_by_load_throws_outfmts(
            live.clone(),
            crate::blastinput::app::Program::Blastp,
            args.app.request_kind(),
        );
    // How the call's pairwise reports (outfmt 0 to 4) read each query's subjects, as their
    // writers read them (`PairwiseView::reading`; the formats of a run whose loads they make share
    // one view's order, `FormatThrow::and`), and psiblast's later round's previous set (its
    // two-part table, `psiblast_round`).
    let pairwise_reading = first_pairwise_reading(args, format_plans);
    let found_before = psi_found_before
        .as_ref()
        .map(|found| found.found.as_slice());
    // A database title that LOSAT does not report as NCBI does is an error before any
    // format is written.
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
    // The first batch whose prefetch looks up a Seq-align id whose lookup fails on a file stops
    // the run in its prefetch (`shared::batch_prefetch`, below): NCBI reads none of that batch's
    // reports, nor any of the batches after it, so the checks of the reports are of the batches
    // before it.
    // The ranks that the prefetch of the batch of the searched queries `span` reads: psiblast's of
    // its traceback hit lists (`psiblast_prefetched`).
    // Of a throw answer's batches: `traceback`, those lists by its batches (`AnswerBatches`).
    let ranks_of = |traceback: Option<&[Vec<usize>]>, span: std::ops::Range<usize>| -> Vec<usize> {
        match traceback {
            Some(ranks) => ranks[span].concat(),
            None if args.app.prunes_after_traceback() => hit_lists[span]
                .iter()
                .flat_map(|hit_list| {
                    database::ListedTitles::reported_ranks(std::slice::from_ref(hit_list))
                })
                .collect(),
            None => database::ListedTitles::reported_ranks(&hit_lists[span]).collect(),
        }
    };
    let prefetched_ranks =
        |span: std::ops::Range<usize>| ranks_of(psiblast_prefetched.as_deref(), span);
    // The query records that NCBI's scope holds at the prefetch of the batch of the searched
    // queries `span` (`shared::PrefetchQueries`, made only where the batch stops):
    // `ReportPrep::batch_scope`.
    let batch_scope = |span: &std::ops::Range<usize>| prep.batch_scope(span, false);
    // The batch whose read of the titles LOSAT refused (`held_title_end`) ends the reports too.
    let (refused_batch, prefetch_stop, reported_end) =
        call_prefetch_stop(prep, &prefetched_ranks, &batch_scope)?;
    let reported_lists = &hit_lists[..reported_end];
    // psiblast's XML2 and JSON documents hold each query's report until the next query's first
    // result (`Xml2Run::holds_back`; a database search, so not a `-subject` one).
    let iterative = holds_reports(args);
    let xml2 = |outfmt: &[u8]| crate::report::db_subject::FormatThrow::is_xml2(outfmt);
    let held = iterative && live.clone().any(|outfmt| xml2(outfmt));
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    // A held database report of the first format makes its `Hit`s' loads, and their texts, where
    // NCBI makes the report (`BlastpDatabase::held_arrival`: at the next report's arrival, after
    // its batch's prefetch, or at the epilog), not where the call writes it: its reads one by one
    // and the opens of its rows are modelled there, its PSSM's reads stay at its place
    // (`run_held_reads`: of the format whose walk the run-wide reads take).
    let held_reads = database.is_some() && run_held_reads(held, &read_outfmts);
    // The call's one walk also loads what NCBI loads besides the reports: psiblast's prefetch of
    // its traceback hit lists beyond `-max_target_seqs` (review 1 of line DBID holdrec, H1), its
    // PSSM's reads after each query's report (H2, H3) and the prefetch of a batch that stops.
    // A subject that a batch's scope finds as a query is loaded by no report and no prefetch
    // (step 0), nor by the PSSM's reads, which take that query's letters (line RG-XT item X7-2d,
    // `PssmReads::after_reads`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    // The run's one carry of the held report's `Hit`s (`HeldCarries::take_held_hits`), which every
    // call whose reports are held takes and hands on, in the order NCBI's formatter receives their
    // results: psiblast's rounds, deltablast's results of round 1 and its later rounds (`-db`'s
    // `Hit`s), and deltablast's domain sections of `-show_domain_hits` (the domain database's, its
    // walk's loads: a section joins its query's `-db` results in one report, before them; another
    // query's result or the epilog makes it: with one round the next query's domain section, after
    // the batch's prefetch, before which no `-db` load comes; with rounds, the batch's sections
    // come in a row before its round 1's prefetch, each making the report held before it, so that
    // the first makes the `-db` `Hit`s that the batch before held there, before that prefetch
    // (`HeldCarry::made_first`), and with several queries in the batch the first query's result
    // of round 1 makes the last section's report, whose domain `Hit`s the next batch's first
    // section's walk, or the rounds' epilog, makes first, `psi_round::note_section_made`).
    let held_of = reports.held_of();
    let held_carry = reports.xml2_carries.filter(|_| held);
    // The `Hit`s of the held report that the calls before handed on, and where it is made.
    let held_in = held_carry
        .map(|carries| carries.take_held_hits(held_of))
        .unwrap_or_default();
    // Each format's own answer (`call_answers`).
    let answers = call_answers(prep, &read_outfmts, &held_in.hits);
    let after_throw = answers.run_throw();
    let mut call_reads = crate::report::db_subject::CallReads {
        prefetched: psiblast_prefetched
            .as_ref()
            .map_or_else(Vec::new, |ranks| ranks[..reported_lists.len()].to_vec()),
        after: if pssm_made {
            pssm_reads.after_reads(reported_lists.len())
        } else {
            Vec::new()
        },
        stop: prefetch_stop.as_ref().map(|span| {
            (
                batch_prefetch
                    .report_read(span.start, ranges.batch_base())
                    .batch,
                prefetched_ranks(span.clone()),
            )
        }),
        found: Default::default(),
        domain: Default::default(),
        several_results: phi.is_some(),
        held,
        joins: held_joins(held, reports, reported_lists.len()),
        // The epilog makes the held report of the call's last query: the call's own (the last
        // block's of the block search too). A call without one whose run's calls continue its
        // documents (`BlastpReports::xml2_carries`: a block before the last; psiblast's and
        // deltablast's rounds and deltablast's domain sections, whose calls have no epilog) hands
        // it on to the next call, or to the rounds' epilog (`psi_round::write_round_epilogs`).
        epilog: reports.epilog,
        // In the last batch's scope where NCBI's formatter keeps it there.
        epilog_in_scope: super::report_write::epilog_scope_kept(args, database.is_some()),
        later: reports.xml2_carries.is_some() || !reports.last_call,
        // The call that makes it makes it after NCBI drops this call's batch where its report is
        // the batch's last and the loop of queries resets the scope (`hand_held_on` makes its
        // bytes in a scope of its own); psiblast's PSSM query of `-in_pssm` or `-in_msa` stays in
        // the scope, where the rounds' epilog makes it (`BlastpReports::fasta_queries`, the
        // document's answer: a round's `args` carry the PSSM it searches).
        dropped: reports.made_after_drop(ranges) && reports.fasta_queries(args),
        held_made_first: held_in.made_first,
        held_in: held_in.hits,
        // Set from the scope of the arrival that makes the held report (`arrival_finds`), and of
        // the batch of the first later query of another Seq-id where the call hands it on
        // (`later_finds`, `BatchScopes::later_scope`), or of the kept scope of a later making in
        // the batch's scope (`kept_finds`).
        held_found: Default::default(),
        later_found: Default::default(),
        batch_pass: reports.batch_pass.to_vec(),
        pass_made: reports.pass_made,
        walk_goes_on: reports.x_run_queries.is_some(),
    };
    note_made_before_prefetch(held_carry, reports, &call_reads);
    if let Some(titles) = &listed_titles {
        call_reads.found = titles.found_keys(reported_lists, &call_reads.prefetched);
    }
    // deltablast's `-show_domain_hits` with a domain database of its own: the subjects whose
    // Seq-align id NCBI's scope finds in the domain database (`ListedTitles::domain_shown`),
    // which the walk leaves out of `-db`'s loads as the found ones (one test per call otherwise).
    let (domain, section_caught) =
        call_domain_records(prep, (listed_titles, reported_lists), &mut call_reads)?;
    let domain_records = domain
        .as_ref()
        .map_or(&[][..], |domain| domain.records.as_slice());
    let arrival = arrival_finds(prep, &call_reads, (listed_titles.as_ref(), reported_lists));
    call_reads.held_found = arrival.keys().copied().collect();
    call_reads.later_found =
        later_finds(prep, &call_reads, (listed_titles.as_ref(), reported_lists));
    // The reads and the reports of the answers whose batches prefetch by the other answer, up to
    // their batch whose prefetch stops (`other_call_reads`), whose formats fail as their runs
    // alone (`check_call_reports`).
    let other_reads = answers
        .answers()
        .iter()
        .any(|answer| answer.by_other)
        .then(|| {
            other_call_reads(
                prep,
                (reported_lists, &call_reads),
                &|traceback, span| ranks_of(traceback, span),
                &batch_scope,
            )
        });
    let reads_of = |by_other: bool| match other_reads.as_ref().filter(|_| by_other) {
        Some(other) => (&other.reads, other.reported_lists),
        None => (&call_reads, reported_lists),
    };
    let (mut walks, mut walk_ids): (Vec<_>, Vec<_>) = call_hit_loads(
        prep,
        (&answers, &reads_of),
        (pairwise_reading, found_before),
    )
    .into_iter()
    .unzip();
    // A stopped library call's walks are not whole (`HitLoads`).
    crate::utils::stop::check()?;
    // A domain section's subjects whose `-db` load throws (`ListedTitles::section_shown`): in every
    // format of the call a table's rows write NCBI's `catch` of it (`HitLoads::section_thrown`).
    for walk in &mut walks {
        walk.note_section_throws(&section_caught);
    }
    // The run-wide reads take the first format's answer's walk (the posts and texts of the first
    // format's own).
    let hit_loads = &walks[crate::report::db_subject::FormatAnswers::FIRST];
    // A `Hit` that the calls before handed on and whose load here gives another record than the
    // one that the call of its report wrote is refused (`BlastpDatabase::check_held_in`), which
    // also gives the records that the loads give them, for the writer (`KeptRecords`).
    let made_records = held_made_records(prep, (&call_reads, hit_loads, &arrival), held_of)?;
    let makes_first =
        call_reads.held_made_first && held_of == crate::algorithm::blastp::held_report::HeldOf::Db;
    let on_failure = makes_first.then(|| crate::algorithm::blastp::held_report::WalkOnFailure {
        made: hit_loads.made(),
        records: &made_records,
        carried: made_first_walk,
    });
    // The subject of a held report's `Hit`: one of the call's (its rank), or one that the calls
    // before handed on (its place in `held_in`).
    let held_hit = |key: &crate::report::db_subject::HeldKey| match *key {
        crate::report::db_subject::HeldKey::Key(rank) => listed_titles
            .as_ref()
            .map(|titles| titles.held_hit(rank, hit_loads)),
        crate::report::db_subject::HeldKey::Carried(place) => {
            call_reads.held_in.get(place).cloned()
        }
    };
    // The texts of the loads of a held report that the call makes (`HitLoads::made`), where NCBI
    // makes it; on psiblast's and deltablast's rounds, which hand the run's record of loads from
    // call to call, the loads made at an arrival (not at the epilog) go into the call's note
    // (`arrived`, `BlastpDatabase::note_call_loads`), up to the `Hit` whose load throws and fails
    // the report, without the `Hit`s whose loads throw.
    let mut held_arrivals: Vec<crate::report::blast_xml2::HeldArrival> = Vec::new();
    let mut arrived: Vec<crate::report::db_subject::HeldHit> = Vec::new();
    let mut arrive = |made: &crate::report::db_subject::HeldMade, epilog: bool| -> Result<()> {
        let Some(database) = database.filter(|_| held_reads) else {
            return Ok(());
        };
        if held_arrivals.iter().any(|arrival| arrival.at == made.at) {
            return Ok(());
        }
        let hits: Vec<crate::report::db_subject::HeldHit> =
            made.hits.iter().filter_map(held_hit).collect();
        held_arrivals.push(database.held_arrival(made, &hits, &call_reads.held_found)?);
        if reports.psi_round.is_some() && !epilog {
            let loaded = made
                .thrown
                .map_or(hits.len(), |thrown| thrown.min(hits.len()));
            // A `Hit` that the arrival's scope finds as a query, carried or the call's own, loads
            // nothing (`CallReads::held_found`); one whose load throws (`HitLoad::Throws`, a `Hit`
            // that the `catch` writes) loads nothing either, as the one that fails the report.
            arrived.extend(
                hits.into_iter()
                    .take(loaded)
                    .enumerate()
                    .filter(|&(place, _)| {
                        !call_reads.finds_held(made, place)
                            && made.answers.get(place)
                                != Some(&crate::report::db_subject::HitLoad::Throws)
                    })
                    .map(|(_, hit)| hit),
            );
        }
        Ok(())
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-517
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:357-378
    // The report held at the call's end goes to the next call (psiblast's next round or query,
    // deltablast's next result of round 1 or its later rounds) or to the rounds' epilog
    // (`psi_round::write_round_epilogs`), with the run's answer for a lookup that throws.
    if let Some(carries) = held_carry {
        let hits = hit_loads.held_out().iter().filter_map(held_hit).collect();
        carries.put_held_hits(
            held_of,
            crate::report::db_subject::HeldCarry {
                hits,
                run: after_throw,
                made_first: false,
            },
        );
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
    // `db_subject::HitLoads::reaches`)
    // A report whose load ends the run ends NCBI's application there: no batch after it is
    // prefetched or read one by one, so a stop of a later batch's prefetch is never reached
    // (`HitLoads::reaches`; review 3 of line DBID pfoff-3, N1). The writer ends the run at that
    // report with its error.
    // So is the held refusal of a later batch's read, and a stop of an earlier batch's prefetch
    // ends the run before it too (`raise_reached_title_refusal`).
    raise_reached_title_refusal(
        (listed_titles.as_ref(), refused_batch),
        (&walks, &answers),
        (prefetch_stop.as_ref(), other_reads.as_ref()),
    )?;
    let prefetch_stop = prefetch_stop.filter(|span| hit_loads.prefetches(span.start));
    let title_reads = call_title_reads(args, live, batch_prefetch.limit());
    // The walks' `m_Ids` (`HitLoads::of_noted`), kept only for the run records of the calls that
    // note their loads, below (`BlastpReports::notes_loads`).
    if !reports.notes_loads() {
        walk_ids.clear();
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
    // Before the reports of a batch NCBI fetches every subject that the batch reports, and with
    // `taxdb.bti` on the search path the taxonomy database writes its messages there
    // (`database::prefetch_messages`: the texts of opening it at the run's first lookup, a
    // volume's lookup of a taxid once per run): after the reader's messages of the batch and
    // before the warnings of its first query. They go with the warnings, where the first format
    // is outfmt 0, 5, 6 or 7, or with `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 or 12, which write
    // the reader's messages only (`BlastpReport::prefetches_subjects`). They are read here, after
    // the subjects' refusals and before any format is written, so a taxonomy database that LOSAT
    // cannot read is refused before any byte, but a lookup where NCBI crashes, which fails its
    // batch (`shared::batch_loads_error`, below); without `taxdb.bti` nothing is read.
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-264
    // psiblast's batches, of one query each (`read_psiblast_query_batches`), prefetch the same
    // way, the subjects of the traceback hit lists (`psiblast_prefetched`).
    // Where `PRE_FETCH_SEQS_LIMIT` turns a batch's prefetch off (`s_PreFetchSeqs`, cited at
    // `shared::prefetch_may_be_off`), each query's report fetches the subjects it shows, after
    // the query's own warnings: those of its final hit list, psiblast's after the cut, where the
    // first format's rows read their Bioseqs (`TabularSpec::subject_fetch`; `nident` alone on
    // rows with identities, `ListedTitles::fetched_ranks`).
    // The texts of the subjects that the reports of the queries whose batch's prefetch is off
    // read one by one, by query, where the first format places them
    // (`ReportFormat::places_subject_reads`).
    let mut subject_reads = crate::report::query_warnings::SubjectReads::default();
    // The posts of each batch's prefetch, by the batch's first query.
    let mut prefetch_posts: Vec<(usize, crate::report::diag_log::Posts)> = Vec::new();
    // The texts of the PSSMs' loads of the call's own reads (`other_answers_texts`).
    let mut first_pssm_texts = PssmLoadTexts::new();
    // The first format as its writer reads the subjects.
    let first_report = prep.report_at(0);
    let places_reads = first_report.is_some_and(ReportFormat::places_subject_reads);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:677-707
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:331-380
    // Which rows of the first format's report read the subjects' Bioseqs, which NCBI's
    // formatters fetch one by one where a batch's prefetch does not run (`first_report_rows`), of
    // the first format as its writer reads the subjects (`format_plans`: PHI-BLAST's archive
    // reads as outfmt 0's report, which loads them).
    let rows_at = |format: usize| {
        first_report_rows(
            format_plans.get(format).copied(),
            prefetch_format,
            args.archive_after_prefetch(),
        )
    };
    let rows = rows_at(0);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:773-785
    // The subjects that the report of the query `query` of a format (of position `format`; its
    // rows `rows`, as `rows_at`) loads one by one where the batch's prefetch is off
    // or fails (`BatchPrefetch::loads_one_by_one`: NCBI's prefetch catches a lookup that throws on
    // the id and ends its loads), in the walk `walk` of the format's throw answer, whose answer
    // to a load that throws is `throw`: those that its rows read, in their order, after which a
    // throw that ends the report or the run reads none (`one_by_one_query_reads`; rows that read
    // a subject only for its identities read none of a query whose HSPs have none, and XML, XML2
    // and JSON read adjacent copies that join a `Hit` once), and those that its writer reads, in
    // its order: outfmt 0 to 4 (`ReportPrep::pairwise_reading_of`), which place the texts where they read
    // each subject, as NCBI's `PrintOneResultSet` sorts the hits by `-sorthits` and writes the
    // description lines before the alignments in all five (blast_format.cpp:1523-1541;
    // `QueryGroup::read_order`, `PairwiseReads::subjects`), the other formats in their rows'
    // order. The one form of the reads of the call's first format and of those of the run alone
    // of the formats of another answer of `s_PreFetchSeqs` (`other_answer_prefetch_posts`; line
    // WQA's walk F2, point 4 (a), 2026-12-26). Each read by the writer is the rank by which the
    // writer asks for it, and the rank that is read: one rank, but in blastp and rpsblast, which
    // write every hit with its own record, where no load throws and the copies of one record that
    // make a hit are read once, as the copy that names it (`CopyReads::report_reads`,
    // `PairwiseReads::named_subjects`).
    let report_reads = |query: usize,
                        (format, rows, throw): ReadsAs,
                        walk: &crate::report::db_subject::HitLoads|
     -> (Vec<usize>, Vec<(usize, usize)>) {
        let Some(titles) = listed_titles.as_ref() else {
            return (Vec::new(), Vec::new());
        };
        // In the order of the lookups (PHI-BLAST's: by pattern occurrence,
        // `PhiCall::lookup_results`).
        let shown = super::phi_hooks::PhiCall::lookup_results(phi, hit_lists, query);
        // Each result is the query's (keyed so: none of PHI-BLAST's counts is read,
        // `EngineCounts`).
        let fetched = shown.iter().flat_map(|result| {
            database::ListedTitles::fetched_ranks(
                (std::slice::from_ref(result), query),
                rows,
                engine_counts,
            )
        });
        let parsed = |rank| titles.parsed_subject(rank);
        let report = prep.report_at(format);
        let pairwise = prep.pairwise_reading_of(report).map(|reading| {
            pairwise_read_order(
                &titles.parsed,
                shown,
                query,
                engine_counts,
                reading,
                found_before,
            )
        });
        if args.shows_own_records() {
            let reads = match pairwise {
                Some(reads) => {
                    let named = reads.named_subjects().into_iter();
                    named.map(|rank| (rank, rank)).collect()
                }
                None => prep.copy_reads(format).report_reads(fetched, parsed),
            };
            return (reads.iter().map(|&(_, read)| read).collect(), reads);
        }
        let rows_read = crate::algorithm::common::database::one_by_one_query_reads(
            fetched,
            parsed,
            // In the scope of the query's batch.
            walk.in_report(query),
            report.is_some_and(ReportFormat::joins_adjacent_copies),
            throw.ends_on_throw(),
        );
        let read: Vec<usize> = match pairwise {
            Some(reads) => (reads.subjects().into_iter())
                .filter(|rank| walk.reached(*rank))
                .collect(),
            None => rows_read.clone(),
        };
        (
            rows_read,
            read.into_iter().map(|rank| (rank, rank)).collect(),
        )
    };
    // The Seq-aligns of the batch of the searched queries `span`, which `PRE_FETCH_SEQS_LIMIT`
    // counts (`shared::prefetch_off`; as `batch_prefetch` counts them): one for each HSP of its
    // results, one for each subject of an `-ungapped` search (`blastp_seq_aligns`); psiblast's
    // and rpsblast's before the cut (`psiblast_hits_found`, their searches gapped).
    // A call of deltablast's round 1 counts its whole batch's (`BlastpReports::batch_seq_aligns`).
    let gapped = !args.ungapped;
    let batch_seq_aligns = |span: std::ops::Range<usize>| -> usize {
        reports.batch_seq_aligns(|| match psiblast_hits_found.as_ref() {
            Some(found) => found[span].iter().sum(),
            None => blastp_seq_aligns(&hit_lists[span], gapped),
        })
    };
    // Outfmt 5 first: whether NCBI's XML stream cuts a query's report before its hits
    // (`shared::XmlCuts`), the one answer for the run's record of the batches' loads (`loaded`:
    // a cut report loads nothing) and for a later batch's prefetch stop, which asks for the texts
    // that the cut reports left (`shared::XmlReportsBefore`, from the reads of the queries'
    // reports modelled here).
    let query_titles = args.psi_search.as_deref().and_then(|psi| {
        crate::report::query_bioseq::QuerySource::titles_of(psi.query_source.as_deref())
    });
    let xml_cut = |query: usize| xml_cut_before_hits(reports, query_records, query, query_titles);
    let cuts_at = |format: usize| {
        crate::algorithm::common::database::XmlCuts::of(
            prep.report_at(format) == Some(ReportFormat::Xml),
            &xml_cut,
        )
    };
    let xml_cuts = cuts_at(0);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:764-766 (cited at
    // `shared::batch_loads`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-813 (cited at
    // `shared::BatchLoads`: the tabular report reads the Seq-aligns after the cut to the hitlist
    // size)
    // The subjects, by rank, that NCBI's BLAST database data loader loaded for the call's batches
    // before the searched query `start` (`shared::LoadedBefore::subjects`, review 3 of line DBID
    // loadord, H2): a batch whose prefetch is on loads the subjects of its Seq-aligns (psiblast's
    // of its traceback hit lists, `prefetched_ranks`, beyond `-max_target_seqs`); one whose
    // prefetch is off, those that the rows of the reports NCBI writes read, of the hit lists
    // they show (after psiblast's cut, `ListedTitles::fetched_ranks`; review 6, H1; none of an
    // outfmt 5 report that NCBI's XML stream cut, `xml_cuts`: review 6, H2), and the subjects
    // that psiblast's PSSM includes (`PssmReads::after_reads`, where a PSSM is made). Made only
    // where the batch at `start` stops, and for the run's record of psiblast's rounds where a
    // prefetch of the run can stop (`BlastpDatabase::note_call_loads`); with `held_later`, also
    // those that a held report's arrival makes after the call (`dropped_loads`).
    // Of the throw answer `answer`'s walk and batches, and of the rows `rows` and the cuts `cuts`
    // of its first format (`rows_at`, `cuts_at`): what that answer's run alone loaded, for its run
    // record (`record_answer_loads`); the run-wide reads take the first format's (`loaded`).
    let domain_ref = domain.as_ref();
    let walks_ref = &walks;
    let (answers_ref, reads_of, ranks_of) = (&answers, &reads_of, &ranks_of);
    let loaded_by = |answer: usize, rows, cuts, start: usize, held_later: bool| {
        let hit_loads_ref = &walks_ref[answer];
        let by_other = answers_ref.answers()[answer].by_other;
        let own = prep.answer_batches(by_other);
        crate::algorithm::common::database::LoadedBefore {
            hits: &hit_lists[..start],
            spans: batch_ranges,
            format: own.format,
            limit: batch_prefetch.limit(),
            rows,
            cuts,
        }
        .subjects(
            |hits, span| hits.get(span),
            move |span, _| batch_seq_aligns(span),
            // Not a subject that the batch's scope finds as a query, which its loader never
            // loaded (`HitLoads::found_in`, step 0 of line RG item X7-2a-2).
            move |span, hits, loads| match loads {
                crate::algorithm::common::database::BatchLoads::Prefetched => {
                    let mut ranks = ranks_of(own.psiblast_prefetched, span.clone());
                    ranks.retain(|&rank| !hit_loads_ref.found_in(span.clone(), rank));
                    ranks
                }
                crate::algorithm::common::database::BatchLoads::Read(rows) => {
                    // Not a subject whose load throws, nor one that no report reaches after
                    // such a subject, nor one that the batch's scope finds as a query
                    // (`HitLoads::loaded_in`). A held report's loads are made at the next report's
                    // arrival (`held_reads`): before `start` where that report is of a batch
                    // before it, or after the call (`held_later`).
                    let made = held_later || !held_reads || span.end < start;
                    let mut ranks: Vec<usize> = database::ListedTitles::fetched_ranks(
                        (hits, span.start),
                        rows,
                        engine_counts,
                    )
                    .filter(|&rank| made && hit_loads_ref.loaded_in(span.clone(), rank))
                    .collect();
                    // A PSSM read that another sequence answers loads none of the subject's own
                    // (`HitLoads::read_after`), nor one of a domain sequence (`DomainRecords`).
                    // Every PSSM read of a batch that reads one by one is such a load
                    // (`CallReads::after`).
                    if pssm_made {
                        let after = &reads_of(by_other).0.after;
                        for query in span {
                            let reads = after.get(query).map_or(&[][..], Vec::as_slice);
                            ranks.extend(reads.iter().filter(|&&rank| {
                                hit_loads_ref.read_after(query, rank).is_none()
                                    && !domain_ref.is_some_and(|domain| domain.has(rank))
                            }));
                        }
                    }
                    ranks
                }
            },
        )
    };
    let loaded = |start: usize, held_later: bool| {
        loaded_by(
            crate::report::db_subject::FormatAnswers::FIRST,
            rows,
            xml_cuts,
            start,
            held_later,
        )
    };
    // The failure of the formats of the throw answer `answer` whose batches' prefetch stops
    // (`OtherCallReads::stop`, `other_stop_error`): the error of their run alone; none where a
    // report's load ended that run before its stop (as `prefetch_stop`).
    let stop_error_of = |answer: usize| {
        let other = other_reads
            .as_ref()
            .filter(|_| answers.answers()[answer].by_other)?;
        let span = (other.stop.clone()).filter(|span| walks[answer].prefetches(span.start))?;
        Some(other_stop_error(prep, span, &ranks_of))
    };
    let ((shown_records, answer_records), title_reads) = check_call_reports(
        prep,
        (&|by_other| reads_of(by_other).1, title_reads),
        (&answers, &walks, &stop_error_of),
        (
            domain.as_ref(),
            reports
                .domain_results
                .and_then(|results| results.scope_next)
                .map(|(main, _)| main),
        ),
        psiblast_pssms,
        refusals,
    )?;
    if let (Some(titles), Some(database)) = (listed_titles.as_ref(), database) {
        // The call's first read of a UTF8String header among its batches' own reads
        // (`Utf8Read::reach`): no load of its batch or a later one posts NCBI's warning.
        let utf8_read = titles.utf8.as_ref();
        let db = database.seqdb();
        // A load whose Seq-align id's lookup reads such a header posts the warning where NCBI's
        // scope resolves the id (`shared::load_read_texts`), also without `taxdb.bti`: the batches'
        // prefetches and the reports of those whose prefetch is off.
        let scope_loads = batches_prefetch && db.scope_utf8_seen();
        // A batch whose prefetch fails at a subject whose lookup throws on the id writes NCBI's
        // warning, also without `taxdb.bti` (`BatchPrefetch::fails_somewhere`, line DBID pfoff-7).
        let prefetch_fails = batch_prefetch.fails_somewhere();
        if let Some(span) = prefetch_stop.as_ref() {
            crate::algorithm::common::database::Utf8Read::reach(utf8_read, span, db);
        }
        // Without `taxdb.bti` the prefetch of a table that reads the subjects writes nothing
        // before it stops: the stopping batch's prefetch alone (`ListedTitles::prefetch_stop`).
        if let Some(span) = prefetch_stop.as_ref().filter(|_| {
            !(prefetch_taxids
                || psiblast_prefetched.is_some()
                || prefetch_only
                || scope_loads
                || prefetch_fails)
        }) {
            let scope = || batch_scope(span);
            // No report's reads are modelled before it (`prefetch_taxids` is off).
            titles
                .batch_prefetch(
                    (database, hit_loads),
                    loaded(span.start, false),
                    database::ListedTitles::reported_ranks(&hit_lists[span.clone()]),
                    &crate::algorithm::common::database::PrefetchQueries::new(
                        span.start,
                        batch_prefetch
                            .report_read(span.start, ranges.batch_base())
                            .batch,
                        &scope,
                    )
                    .where_reports_unchanged_by_load_throws(reports_unchanged_by_load_throws)
                    .finding(titles.seen(), span.clone()),
                )
                .map_err(|error| {
                    titles.prefetch_failure(database, error, (hit_lists, span.clone()), None)
                })?;
        }
        // What the batches' prefetches and reports load is modelled here where it can write a
        // text (`reports_model`); psiblast's PSSM reads of a query whose batch reads one by one
        // load what they read whatever the first format, also after Seq-annot and archive reports
        // that load nothing (M1), and with `taxdb.bti` their loads look the taxids up
        // (`ListedTitles::pssm_load_texts`; review 5 of line DBID pfoff-4, H2: psiblast's outfmt
        // 8, 9 and 11, whose batches NCBI never prefetches but at `PRE_FETCH_SEQS_LIMIT=INT_MAX`).
        let reports_model = prefetch_taxids
            || psiblast_prefetched.is_some()
            || prefetch_only
            || scope_loads
            || prefetch_fails;
        let pssm_loads = pssm_made && database.taxdb_found();
        if reports_model || pssm_loads {
            // A custom tabular report with a plural name looks every taxid of its rows up, taxid 0
            // too, and the XML2 and JSON `Hit`s each taxid that is not 0, a negative one too,
            // which the prefetch does not: the rows of a batch with hits may open the taxonomy
            // database before a later batch's prefetch (`shared::RowLookups`).
            let row_lookups = crate::algorithm::common::database::RowLookups::of_first_format(
                first_report,
                matches!(
                    format_plans.first(),
                    Some(BlastpReport::CustomTabular(spec)) if spec.looks_up_every_taxid()
                ),
            );
            // A row whose subject's load throws looks nothing up, nor one of a subject that the
            // batch's scope finds as a query, the query's (`HitLoads::loaded_in`, by the batch's
            // queries `span`).
            // Of the copies of one record that make a hit, the one that the prefetch loads
            // (`copies`, `ReportPrep::prefetched_copies`).
            let open_for_rows =
                |span: std::ops::Range<usize>, copies: Option<&BTreeSet<usize>>| -> Result<()> {
                    titles.open_for_rows(
                        database,
                        row_lookups,
                        database::ListedTitles::reported_ranks(&hit_lists[span.clone()])
                            .filter(|&rank| hit_loads.loaded_in(span.clone(), rank))
                            .filter(|rank| copies.is_none_or(|copies| copies.contains(rank))),
                        domain_records,
                    )
                };
            let joined_copies = prep.joined_copies(0);
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513
            // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:194
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
            // Multi-round psiblast keeps its scope across rounds of a query and resets it in
            // `psi_round::run_queries` after all rounds finish.
            let reset_batch_scope = || {
                if reports.psi_round.is_none() {
                    database.reset_scope();
                }
            };
            // The batch whose loads the loop makes, whose refusal where NCBI crashes fails it
            // after the reports of the batches before (`shared::batch_loads_error`,
            // `search_after_formatter`).
            let loading = std::cell::Cell::new(0);
            let loads = (|| -> Result<()> {
                for batch in query_batches {
                    loading.set(batch.searched.start);
                    // No batch after the run's end is prefetched, nor read one by one (a batch at
                    // whose arrival a held report ended the run is prefetched,
                    // `HitLoads::prefetches`).
                    if !hit_loads.prefetches(batch.searched.start) {
                        break;
                    }
                    crate::algorithm::common::database::Utf8Read::reach(
                        utf8_read,
                        &batch.searched,
                        db,
                    );
                    let lists = &hit_lists[batch.searched.clone()];
                    let seq_aligns = batch_seq_aligns(batch.searched.clone());
                    // Where the batch's prefetch runs, its posts (below); where its reports load the
                    // subjects one by one, with no prefetch or after one that fails, each query's reads (the
                    // one answer, `BatchPrefetch::loads_one_by_one`: a prefetch that fails at a subject whose
                    // lookup throws on the id leaves to the reports the loads it did not make; review 1 of
                    // line DBID pf7, H1).
                    let one_by_one = batch_prefetch.loads_one_by_one(batch.searched.start);
                    // At the call's limit (`BatchPrefetch::limit`), as every reader of the call's
                    // prefetch: none for a deltablast domain section with rounds, which NCBI
                    // formats with no prefetch (`BlastpReports::prefetch_limit`).
                    if reports_model && prefetch_format.runs_at(batch_prefetch.limit(), seq_aligns)
                    {
                        // The taxonomy texts, and NCBI's warning where the prefetch fails at a subject
                        // whose lookup fails (`ListedTitles::batch_prefetch`), also without `taxdb.bti`.
                        let prefetched = |query: usize| {
                            prefetch_posts
                                .iter()
                                .find(|(first, _)| *first == query)
                                .map(|(_, posts)| posts)
                        };
                        let xml_before =
                            xml_cuts.reports_before(subject_reads.queries(), &prefetched);
                        let scope = || batch_scope(&batch.searched);
                        // The batch's number in the run's record, as the walk names it (the
                        // writer's and every reader's, RG-D pf-batch D2/D3).
                        let number = batch_prefetch
                            .report_read(batch.searched.start, ranges.batch_base())
                            .batch;
                        // A subject that the batch's scope finds as a query
                        // (`ListedTitles::seen`) is neither looked up nor loaded by its prefetch.
                        let queries = batch_prefetch_queries(
                            (&batch.searched, number),
                            &scope,
                            xml_before.as_ref(),
                            reports_unchanged_by_load_throws,
                            titles.seen(),
                        );
                        // NCBI's prefetch reads psiblast's whole traceback hit lists, also beyond
                        // `-max_target_seqs` (`ListedTitles::batch_prefetch_posts`).
                        let traceback = psiblast_prefetched
                            .as_ref()
                            .map(|ranks| ranks[batch.searched.clone()].concat());
                        // With or without `taxdb.bti`: `batch_prefetch` writes the texts of the
                        // subject's own lookup, never those of a holder that NCBI's places give
                        // (`ListedTitles::check_prefetched`).
                        if prefetch_only && traceback.is_none() {
                            titles.check_prefetched(
                                database,
                                batch.searched.start,
                                lists,
                                (number, hit_loads),
                            )?;
                        }
                        let copies = joined_copies.and_then(|copies| {
                            let traceback = psiblast_prefetched.as_deref();
                            prep.prefetched_copies((0, copies), traceback, batch.searched.clone())
                        });
                        let messages = titles.batch_prefetch_posts(
                            database,
                            loaded(batch.searched.start, false),
                            (hit_lists, batch.searched.clone()),
                            traceback
                                .as_deref()
                                .map(|ranks| (ranks, prep.traceback_titles)),
                            copies.as_ref(),
                            (prefetch_taxids, hit_loads),
                            &queries,
                        )?;
                        // The rows of a batch whose reports load one by one open it with each query's
                        // reads (below).
                        if prefetch_taxids && !one_by_one && !held_reads {
                            open_for_rows(batch.searched.clone(), copies.as_ref())?;
                        }
                        // After the reader's messages of the batch, in its first query
                        // (`query_warnings::query_posts`).
                        if !messages.is_empty() {
                            prefetch_posts.push((batch.searched.start, messages));
                        }
                    }
                    // The held reports made at the arrival of a report of this batch, after its
                    // prefetch and before its own reads and its PSSM's.
                    for made in hit_loads
                        .made()
                        .iter()
                        .filter(|made| batch.searched.contains(&made.at))
                    {
                        arrive(made, false)?;
                    }
                    if one_by_one {
                        let report_loads = (prefetch_taxids || scope_loads) && !held_reads;
                        if !report_loads && !pssm_loads {
                            reset_batch_scope();
                            continue;
                        }
                        for query in batch.searched.clone() {
                            if !hit_loads.reaches(query) {
                                break;
                            }
                            if report_loads && rows != crate::report::tabular::SubjectFetch::Never {
                                // The first format's reads (`report_reads`).
                                let (query_ranks, ranks) =
                                    report_reads(query, (0, rows, after_throw), hit_loads);
                                if rows == crate::report::tabular::SubjectFetch::Every
                                    || !query_ranks.is_empty()
                                {
                                    // The first format writes the texts where it reads each
                                    // subject (`places_subject_reads`), else before the report.
                                    if places_reads {
                                        subject_reads.set(
                                            query,
                                            titles.subject_read_texts(
                                                database,
                                                ranks,
                                                (row_lookups, &|rank| {
                                                    hit_loads.found(query, rank as usize)
                                                }),
                                            )?,
                                        );
                                    } else {
                                        // A subject that the scope finds as a query loads
                                        // nothing (`HitLoads::found`).
                                        let messages = titles.prefetch_messages(
                                            database,
                                            query_ranks
                                                .iter()
                                                .copied()
                                                .filter(|&rank| !hit_loads.found(query, rank)),
                                        )?;
                                        query_warning_lines[query].extend(messages);
                                    }
                                }
                                if prefetch_taxids {
                                    titles.open_for_rows(
                                        database,
                                        row_lookups,
                                        query_ranks.into_iter().filter(|&rank| {
                                            hit_loads.loaded_in(query..query + 1, rank)
                                        }),
                                        domain_records,
                                    )?;
                                }
                            }
                            // The query's PSSM reads after its report (psiblast_app.cpp:283-308):
                            // the blobs it loads first look their taxids up then, and NCBI writes
                            // their texts among the PSSM's warnings (`ListedTitles::pssm_load_texts`).
                            // A report that ends the run makes no PSSM; a held one makes it before
                            // the next query's arrival, where it ends the run
                            // (`HitLoads::passes`).
                            let texts = query_pssm_texts(prep, (hit_loads, None), query)?;
                            if let Some(files) =
                                psiblast_pssms.as_mut().filter(|_| !texts.is_empty())
                            {
                                files
                                    .read_messages(query)
                                    .add_load_texts(texts.iter().cloned());
                            }
                            first_pssm_texts.extend((!texts.is_empty()).then_some((query, texts)));
                        }
                    }
                    reset_batch_scope();
                }
                Ok(())
            })();
            loads.map_err(|error| {
                crate::algorithm::common::database::batch_loads_error(loading.get(), error)
            })?;
        }
    }
    // The held reports that the batch loop did not make: at the call's epilog (after the last
    // PSSM's reads), and those of a call without listed subjects or whose loads write no text.
    for made in hit_loads.made() {
        arrive(made, made.at >= reported_lists.len())?;
    }
    // The run's records of the call's loads, on the calls that note them
    // (`BlastpReports::notes_loads`), each answer's walk in its answer's record
    // (`record_answer_loads`, `record_loads`).
    if let Some(database) = database.filter(|_| reports.notes_loads()) {
        record_answer_loads(database, &answers, &mut walk_ids, |record, answer, walk| {
            let first = answer_formats(&answers, outputs.formats.len(), answer)
                .next()
                .unwrap_or(0);
            let loaded = || {
                loaded_by(
                    answer,
                    rows_at(first),
                    cuts_at(first),
                    hit_lists.len(),
                    false,
                )
            };
            record_loads(
                prep,
                (database, record),
                (loaded, &arrived),
                (&walks[answer], walk),
            );
        });
    }
    // NCBI's posts of the titles that the batches' Seq-aligns read come before their prefetches'
    // (`query_warnings::query_posts` sorts them by the batch's first query, stably), with those
    // of the prefetches' loads where LOSAT writes the run's reads.
    // rpsblast's and deltablast's lines of the scope's alias id lists of each batch
    // (`batch_scope_posts`).
    let (search_posts, scope_posts) = batch_scope_posts(
        prep,
        hit_loads,
        (rows, xml_cuts, domain_ref),
        (&batch_seq_aligns, &prefetched_ranks),
    );
    let prefetch_posts: Vec<_> = scope_posts
        .into_iter()
        .filter(|(_, posts)| !posts.is_empty())
        .chain(prefetch_posts)
        .collect();
    let (title_posts, title_decodes) = call_title_posts(prep, hit_loads, title_reads)?;
    // The loads of each dropped query's batch (review 37 of line RG item X7-2c, F1): of every
    // report of the call, also of a held one that a later arrival makes (`held_reads`).
    let dropped_loads = dropped_loads(
        (args.domain_formatter.is_none() && database.is_some()).then_some(&*args.dropped_queries),
        |span| reports.run_batch(ranges.searched_base, span),
        batch_ranges,
        || {
            loaded(hit_lists.len(), true)
                .filter(|&(_, rank)| !domain_ref.is_some_and(|domain| domain.has(rank)))
                .collect()
        },
    );
    let (other_posts, pssm_texts) = other_answers_texts(
        prep,
        (other_reads.as_ref(), &answers, &walks, domain.as_ref()),
        (&report_reads, &|format| {
            (!held_reads).then(|| rows_at(format))
        }),
        (&batch_seq_aligns, reports_unchanged_by_load_throws),
        first_pssm_texts,
        refusals,
    )?;
    give_round_texts(reports, (&answers, format_plans.len()), &pssm_texts);
    let answered = (&answers, &walks[..], domain.as_ref());
    let pssm_messages = file_read_messages(prep, answered, &pssm_texts, refusals)?;
    std::mem::forget(on_failure);
    Ok(ReportedPrefetch {
        subject_reads,
        archive_prefetches: args.archive_prefetches(batch_prefetch.limit()),
        walks: Walks::of(walks),
        title_decodes,
        answer_records,
        makes_first,
        held_reads,
        domain,
        answers,
        lists: Sparse::of(ReportedLists {
            title_posts,
            posts: prefetch_posts,
            other_posts,
            pssm_messages,
            search_posts: search_posts
                .into_iter()
                .filter(|(_, posts)| !posts.is_empty())
                .collect(),
            shown_records: shown_records.call,
            scoped_records: shown_records.scoped,
            held_arrivals,
            made_records,
            dropped_loads,
        }),
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
/// The end of a call's reports (`prefetch_reported_subjects`, of its `lists` final hit lists) where
/// LOSAT refused a read of a later batch's titles, held (`ListedTitles::title_refusal`, the
/// batch's first query `refused_batch`): NCBI makes that batch's reads with its Seq-aligns, before
/// its prefetch, so no stop of its prefetch or of a later batch's (`prefetch_stop`,
/// `ListedTitles::prefetch_stop`) comes first, and the reports end before that batch; the refusal
/// is raised where NCBI's run reaches it (`raise_reached_title_refusal`; line RG-XT item
/// X7-2h-U12, K-B). Returned: the stop that comes first and the end of the reported lists.
fn held_title_end(
    refused_batch: Option<usize>,
    prefetch_stop: Option<Range<usize>>,
    lists: usize,
) -> (Option<Range<usize>>, usize) {
    let prefetch_stop =
        prefetch_stop.filter(|span| refused_batch.is_none_or(|batch| span.start < batch));
    let end = prefetch_stop
        .as_ref()
        .map(|span| span.start)
        .or(refused_batch)
        .map_or(lists, |end| end.min(lists));
    (prefetch_stop, end)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
// `db_subject::HitLoads::reaches`)
/// LOSAT's held refusal of a read of the batch of the first query `refused_batch`
/// (`held_title_end`), where the run of a format of the call reaches that batch: before any byte,
/// as a refusal of the reads of the call's first batch (`CallTitles::titles`). The run of an
/// answer's formats (`walks`, each answer's of `answers`) reaches it where its walk prefetches it
/// (`HitLoads::prefetches` of its first query, numbered after the reports) and no stop of an
/// earlier batch's prefetch ends it first: the call's own (`prefetch_stop`, of `held_title_end`:
/// one before that batch) or, for the formats whose batches prefetch by the other answer, theirs
/// (`OtherCallReads::stop` of `other`; `HitLoads::reaches_batch`, the one form of the batches a
/// run reaches); NCBI makes the refused batch's reads with its Seq-aligns, before its own
/// prefetch. A run whose every answer ends before it (a report's load that throws, or an earlier
/// batch's prefetch that stops) never makes the read: the writers end at that report, or the
/// stop's error ends the call.
fn raise_reached_title_refusal(
    (titles, refused_batch): (Option<&database::ListedTitles<'_>>, Option<usize>),
    (walks, answers): (
        &[crate::report::db_subject::HitLoads],
        &crate::report::db_subject::FormatAnswers,
    ),
    (prefetch_stop, other): (Option<&Range<usize>>, Option<&OtherCallReads<'_>>),
) -> Result<()> {
    let Some(batch) = refused_batch else {
        return Ok(());
    };
    let reached = walks.iter().enumerate().any(|(answer, walk)| {
        let stop = match other.filter(|_| answers.answers()[answer].by_other) {
            Some(other) => other.stop.as_ref(),
            None => prefetch_stop,
        };
        walk.reaches_batch(batch, stop.map(|stop| stop.start))
    });
    if reached {
        if let Some(refusal) = titles.and_then(database::ListedTitles::take_title_refusal) {
            return Err(refusal);
        }
    }
    Ok(())
}

/// The call's answers where a subject's lookup throws where its batch's prefetch is off
/// (`db_subject::FormatAnswers`, line RG item X7-2h, lead answer L14), for
/// `prefetch_reported_subjects`: the run's answers (`run_answers`), or one answer that reads
/// nothing where no lookup throws, whose one walk is every answer's (each run alone reads as one
/// that reads nothing there) and which every answer's run record takes (`record_answer_loads`).
/// No lookup throws without a subject of parsed Seq-ids, the call's, a carried `Hit`'s (`held_in`)
/// or one of its batch's other calls that its walk loads in the batch's one prefetch
/// (`CallReads::batch_pass`, each of parsed Seq-ids): every format's run alone reads as one that
/// reads nothing (VERIFY (b) of step b1: the walks of `Writes` and `Unread` load alike there).
/// Such a walk loads no subject of parsed Seq-ids, so that no record before changes it and it
/// notes nothing in one; and no load finds another's holder, whether its batch prefetches or
/// not, so that answers that differ in their batches alone share it too (lead decision L19 (1)).
/// But a format whose batches prefetch by the other answer keeps its own: its prefetch looks up
/// the taxids of subjects without parsed Seq-ids too, whose texts its run alone writes
/// (`other_answer_prefetch_posts`; NCBI BLAST+ 2.17.0, a database of `makeblastdb -taxid 99990`
/// without `-parse_seqids`: one offset error in outfmt 0, 5 and 6, none in 8).
fn call_answers(
    prep: &ReportPrep<'_, '_>,
    read_outfmts: &[std::borrow::Cow<'_, [u8]>],
    held_in: &[crate::report::db_subject::HeldHit],
) -> crate::report::db_subject::FormatAnswers {
    use crate::report::db_subject::{FormatAnswers, FormatThrow};
    let ReportPrep {
        args,
        reports,
        listed_titles,
        ..
    } = *prep;
    let throws_none = listed_titles
        .as_ref()
        .is_some_and(|titles| titles.parsed.is_empty())
        && held_in.iter().all(|hit| hit.subject.is_none())
        && reports.batch_pass.is_empty();
    let by_other =
        |format: usize| (prep.other_batches).is_some_and(|other| other.batches.by_other(format));
    if throws_none && !(0..read_outfmts.len()).any(by_other) {
        return FormatAnswers::one(FormatThrow::Unread);
    }
    run_answers(args, read_outfmts, by_other)
}

/// The call's `-outfmt` values `formats` as their writers read the subjects (`plans`, the read
/// plans `BlastpReport::read_plans`: PHI-BLAST's archive as outfmt 0, every other format as
/// itself), in their order: the one producer for the call (`ReportPrep::read_outfmts`) and for
/// the run's answers at the open of its database (`run_answers`).
pub(super) fn read_outfmts_of<'f>(
    formats: &'f [crate::api::local_blast::FormatOutput<'_>],
    plans: &'f [BlastpReport],
) -> Vec<std::borrow::Cow<'f, [u8]>> {
    formats
        .iter()
        .zip(plans)
        .map(|(format, plan)| plan.read_outfmt(format.outfmt))
        .collect()
}

/// The read `-outfmt` values `read_outfmts` (`ReportPrep::read_outfmts`, by position) of the formats
/// that `refusals` has not refused: those that failed alone, at this call or an earlier one, and,
/// in a call of a line of a query's rounds, the formats of the other lines, which the line's calls
/// refuse (`psi_round::LineMask`). A format that failed alone reads nothing, as its run alone
/// ended with its refusal (line RG item X7-2h, review RV2H-1 A3), and another line's formats read
/// in their own line's calls, so the call's rules of what its reports do where a subject's load
/// throws (`db_subject::unchanged_by_load_throws_outfmts`), of whether psiblast's XML2 and JSON
/// reports hold a query's report (`holds_reports`; `run_held_reads`) and of the titles that they
/// read (`call_title_reads`) take the other formats only. The positions stay
/// (ad-RG-XT-88's ruling on the merge of X7-2h PR 1 into PR 2): the call's throw answers
/// (`call_answers`) are every format's, as the run's open made them (`run_answers`), whose run
/// records they index, and each answer's checks leave its failed formats out (`check_call_reports`).
fn live_outfmts<'a>(
    read_outfmts: &'a [std::borrow::Cow<'a, [u8]>],
    refusals: &'a impl crate::report::query_bioseq::FormatRefusals,
) -> impl Iterator<Item = &'a std::borrow::Cow<'a, [u8]>> + Clone {
    (read_outfmts.iter().enumerate())
        .filter(|&(format, _)| !refusals.refused(format))
        .map(|(_, outfmt)| outfmt)
}

/// Whether the held XML2 and JSON database reports of a call make their loads, and their texts,
/// where NCBI makes each report (`ReportedPrefetch::held_reads`, `BlastpDatabase::held_arrival`):
/// where the call holds a report (`held`: a format that the call has not refused holds one,
/// `live_outfmts`) and its first format's report is XML2 or JSON. The first format is the one
/// whose walk the held arrivals and the run-wide reads take (`FormatAnswers::FIRST`, PR 1's kept
/// case of one load for all formats), so one format decides both (review RV-P2D, finding 3):
/// a later XML2 or JSON format beside a first format of another kind makes its held reads where
/// the call writes it (a known difference of v0.2.1, which a run-wide walk of the first format
/// that the call has not refused would close).
fn run_held_reads(held: bool, read_outfmts: &[std::borrow::Cow<'_, [u8]>]) -> bool {
    held && (read_outfmts.first()).is_some_and(crate::report::db_subject::FormatThrow::is_xml2)
}

/// Whether the program's XML2 and JSON documents hold each query's report until the next query's
/// first result (psiblast's: `Xml2Run::holds_back`; a database search, so not a `-subject` one).
pub(super) fn holds_reports(args: &ResolvedBlastpArgs) -> bool {
    crate::report::blast_xml2::reports_held(
        false,
        args.xml2_program_type()
            .is_some_and(crate::report::record::ProgramType::is_iterative),
    )
}

/// The run's throw answers (`db_subject::FormatAnswers`, line RG item X7-2h, lead answer L14):
/// each format's own, the answer of its run alone, of the run's formats as their writers read the
/// subjects (`read_outfmts`, `read_outfmts_of`), so that each format walks, checks and writes its
/// subjects as its command line alone. A search of a call of several searches (`api::run`'s
/// searches by hit list size and cut, `ReportOutputs::search_spans_apart`'s) is a run of its own
/// formats, as the command line runs each format alone, so its answers are those formats' own:
/// the formats of the call's other searches (`ReportOutputs::other_outfmts`) decide none of them,
/// and each format writes, and fails, as its run alone; a call whose formats fail it ends with the
/// alone error of the first of them, in its search's order, that the search's first refusing check
/// refuses (`FormatRefusal::FailsCall`; over the call's searches, each failing so, the error of the
/// lowest place in the call of theirs, `api::alone::SpanCalls`). `by_other`:
/// whether the batches of the format at a position of the run's list prefetch by the other answer
/// than the first's (`common::database::FormatBatches`: `formats_by_other` at the open, the call's
/// `by_other` after it, at the one limit of the run). The one owner of the run's answers: the open of the run's database makes one run record per answer from them
/// (`blast_engine::open_search_database`), and every call (`call_answers`) walks them by the same
/// index, its inputs being the run's.
pub(super) fn run_answers(
    args: &ResolvedBlastpArgs,
    read_outfmts: &[std::borrow::Cow<'_, [u8]>],
    by_other: impl Fn(usize) -> bool,
) -> crate::report::db_subject::FormatAnswers {
    use crate::report::db_subject::{FormatAnswer, FormatAnswers, FormatThrow};
    // With `-html` where the run has its links (as the writer's `PairwiseConfig::html`). Each
    // format as its writer reads the subjects (`read_outfmts`: PHI-BLAST's archive as outfmt 0).
    let of_outfmt = |outfmt: &[u8]| {
        FormatThrow::of_outfmt(
            outfmt,
            crate::blastinput::app::Program::Blastp,
            args.app.request_kind(),
            args.html.is_some(),
        )
    };
    FormatAnswers::of_formats(read_outfmts.iter().enumerate().map(|(format, outfmt)| {
        FormatAnswer {
            throw: of_outfmt(outfmt),
            by_other: by_other(format),
        }
    }))
}

/// NCBI's posts of the titles that the Seq-aligns of each batch of `prefetch_reported_subjects`
/// read (`ReportedPrefetch::title_posts`, `ListedTitles::title_posts`), with what each formatter's
/// read of a title posts (`ReportedPrefetch::title_decodes`): empty for a call without a database.
/// `hit_loads` is the walk of the call's first format, `title_reads` what the call's reports read
/// of the titles (`call_title_reads`).
fn call_title_posts(
    prep: &ReportPrep<'_, '_>,
    hit_loads: &crate::report::db_subject::HitLoads,
    title_reads: crate::algorithm::common::database::TitleReads,
) -> Result<(BatchPosts, crate::report::query_warnings::TitleDecodes)> {
    let ReportPrep {
        args,
        reports,
        ranges,
        query_batches,
        database,
        listed_titles,
        hit_lists,
        batch_ranges,
        batch_prefetch,
        ..
    } = *prep;
    // Of the batches whose Seq-aligns the run makes (`HitLoads::reaches_batch`, the first format's
    // walk, whose run the posts are; a reached stop returned above): a later batch's posts, or
    // LOSAT's refusal of them, are never reached (line RG-XT item X7-2h-U12, review RVU12A F1).
    let reaches = |batch: &&RangedBatch| hit_loads.reaches_batch(batch.searched.start, None);
    let reached = query_batches.iter().filter(reaches);
    // Whether no later call of the run meets what the batches' loads leave in NCBI's caches: its
    // last call, or one whose batches it does not all reach.
    let run_ends = (reports.last_call && !args.one_query_batch)
        || !query_batches.iter().all(|batch| reaches(&batch));
    // What the run reads of each subject (`shared::RunReads`, as `check_answer_reports` asks it),
    // for the title posts of a search whose loads are all its reports' (`title_posts`).
    let mut run_reads = crate::algorithm::common::database::RunReads::new(
        hit_loads,
        batch_prefetch,
        batch_ranges,
        |rank: usize| rank,
        listed_titles.as_ref().map_or(0, |titles| titles.ranks()),
    );
    let mut run_read = |rank| run_reads.of(rank, || database::report_pairs(hit_lists));
    Ok(match (listed_titles.as_ref(), database) {
        (Some(titles), Some(database)) => (
            titles.title_posts(
                database,
                (hit_lists, prep.traceback_titles),
                reached.map(|batch| {
                    (
                        &batch.searched,
                        batch_prefetch
                            .report_read(batch.searched.start, ranges.batch_base())
                            .batch,
                    )
                }),
                (title_reads, run_ends),
                reports.delta_result.map(|result| result.title_loads),
                (!args.app.prunes_after_traceback())
                    .then_some(&mut run_read as &mut dyn FnMut(usize) -> RankReads),
                &loads_subject(prep, prep.format_plans, batch_prefetch),
            )?,
            // Made where the database has a title that posts (`shared::title_decodes`); each row
            // asks whether its read posts (`TabularWriter::title_posts`).
            titles.title_decodes(database),
        ),
        _ => Default::default(),
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-770
/// The searched queries of the first batch of the call whose prefetch stops the run
/// (`ListedTitles::prefetch_stop`), of the ranks that the prefetch of a batch reads
/// (`prefetched_ranks`) and the queries of its scope (`batch_scope`), both by the batch's searched
/// queries; `None` where no batch's prefetch does, or LOSAT refused a read of the titles of that
/// batch or an earlier one. Returned after the first query of the batch so refused
/// (`ListedTitles::refused_batch`), and with the end of the reported lists (`held_title_end`).
/// LOSAT's refusal where deltablast's domain database posts a warning before that stop
/// (`ListedTitles::refuse_unposted_stop`).
fn call_prefetch_stop(
    prep: &ReportPrep<'_, '_>,
    prefetched_ranks: &dyn Fn(Range<usize>) -> Vec<usize>,
    batch_scope: &dyn Fn(&Range<usize>) -> crate::seqid::relation::QueryIndex,
) -> Result<(Option<usize>, Option<Range<usize>>, usize)> {
    let lists = prep.hit_lists.len();
    let Some(titles) = prep.listed_titles else {
        return Ok((None, None, lists));
    };
    let refused_batch = titles.refused_batch();
    let database = prep.database.filter(|_| prep.batches_prefetch);
    let stop = database.and_then(|database| {
        titles.prefetch_stop(
            database,
            prep.batch_ranges,
            (prep.batch_prefetch, prep.ranges.batch_base()),
            prefetched_ranks,
            batch_scope,
        )
    });
    let (stop, reported_end) = held_title_end(refused_batch, stop, lists);
    let domain_side = prep
        .args
        .delta
        .as_deref()
        .and_then(super::DeltaRun::scope_domain);
    if let (Some(span), Some(side)) = (&stop, domain_side.as_deref()) {
        titles.refuse_unposted_stop(prefetched_ranks(span.clone()), side.database())?;
    }
    Ok((refused_batch, stop, reported_end))
}

/// The posts of the scope's alias id lists of each batch of `prefetch_reported_subjects`, by
/// the batch's first query (`ReportPrep::query_batches`): rpsblast's of each batch's RPS search
/// (`ReportedPrefetch::search_posts`) and of its scope's first read, deltablast's of the domain
/// loader of its main report's scope (the second list). `hit_loads`, `rows`, `xml_cuts`, the
/// domain records, `batch_seq_aligns` and `prefetched_ranks` are those of the call's first
/// format in `prefetch_reported_subjects`.
#[inline(never)]
fn batch_scope_posts(
    prep: &ReportPrep<'_, '_>,
    hit_loads: &crate::report::db_subject::HitLoads,
    (rows, xml_cuts, domain_ref): (
        crate::report::tabular::SubjectFetch,
        crate::algorithm::common::database::XmlCuts<'_>,
        Option<&DomainRecords>,
    ),
    (batch_seq_aligns, prefetched_ranks): (
        &dyn Fn(Range<usize>) -> usize,
        &dyn Fn(Range<usize>) -> Vec<usize>,
    ),
) -> (
    Vec<(usize, crate::report::diag_log::Posts)>,
    Vec<(usize, crate::report::diag_log::Posts)>,
) {
    let ReportPrep {
        args,
        query_batches,
        database,
        hit_lists,
        prefetch_format,
        pssm_reads,
        batch_prefetch,
        ..
    } = *prep;
    let pssm_made = prep.pssm_making.made;
    // The call's limit (`BatchPrefetch::limit`), which every reader of the call's prefetch takes:
    // 0 for a deltablast domain section with rounds, which NCBI formats with no prefetch
    // (`BlastpReports::prefetch_limit`), so its scope reads only what its rows read.
    let limit = batch_prefetch.limit();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
    // rpsblast: the lines of the alias files' id lists of each batch's RPS search (at the batch's
    // search start, `ReportedPrefetch::search_posts`) and of the scope's first read of a subject
    // of a batch with hits (its prefetch, or where it is off the rows of its reports that read
    // one, `shared::rps_scope_reads`; before the prefetch's own posts): `shared::rps_batch_posts`,
    // in place of the search start's (`search_start_posts`; probes O4-5, O4-6 and O4-8 of line
    // RG-F3). A domain section of deltablast's `-show_domain_hits` makes no RPS search: its
    // scope's lines alone (`DomainFormatter::scope_posts`), none where every live format holds the
    // section's result in an XML2 or JSON report that NCBI never makes.
    let mut search_posts = Vec::new();
    let mut scope_posts = Vec::new();
    if let Some(database) = database.filter(|database| database.rps_units().is_some()) {
        for batch in query_batches {
            if !hit_loads.reaches(batch.searched.start) {
                break;
            }
            let seq_aligns = batch_seq_aligns(batch.searched.clone());
            let loads = crate::algorithm::common::database::batch_loads_at(
                limit,
                prefetch_format,
                seq_aligns,
                rows,
            );
            // Where the prefetch is off: a row of the reports NCBI writes reads a subject (none
            // of an outfmt 5 report that NCBI's XML stream cut before its hits, `xml_cuts`).
            let reads =
                crate::algorithm::common::database::rps_scope_reads(seq_aligns, loads, |rows| {
                    loads
                        .report_spans(xml_cuts, batch.searched.clone())
                        .any(|span| {
                            hit_lists.get(span.clone()).is_some_and(|hits| {
                                database::ListedTitles::fetched_ranks(
                                    (hits, span.start),
                                    rows,
                                    prep.engine_counts,
                                )
                                .next()
                                .is_some()
                            })
                        })
                });
            let (search, scope) = match args.domain_formatter.as_deref() {
                Some(section) => {
                    let live = super::live_reports(prep.format_plans, &prep.outputs.formats);
                    let unmade = live == (true, false) && prep.reports.held_report_unmade();
                    (
                        crate::report::diag_log::Posts::default(),
                        section.scope_posts(reads && !unmade),
                    )
                }
                None => crate::algorithm::common::database::rps_batch_posts(
                    database.seqdb(),
                    seq_aligns > 0,
                    reads,
                )
                .joined(),
            };
            search_posts.push((batch.searched.start, search));
            scope_posts.push((batch.searched.start, scope));
        }
    } else if let Some(lines) = args.delta.as_deref().and_then(super::DeltaRun::scope_lines) {
        // deltablast's main report under `-show_domain_hits` with a domain loader of the scope's
        // own: the first batch whose loads ask that loader for a subject (one that the batch's
        // scope does not find as a query, `HitLoads::found_in`, or one it shows from the domain
        // database: its prefetch, a row that reads it, or its PSSM's read) posts the domain
        // database's lines that no domain section's read took (`delta_hooks::ScopeLines`),
        // before the prefetch's own posts (probes `gxn.*` and `pg2n.f6c` of review 2 of item
        // dlz, S2).
        let asked = |reports: std::ops::Range<usize>, rank: usize| {
            !hit_loads.found_in(reports, rank) || domain_ref.is_some_and(|domain| domain.has(rank))
        };
        for batch in query_batches {
            if !lines.pending() || !hit_loads.reaches(batch.searched.start) {
                break;
            }
            let span = batch.searched.clone();
            let seq_aligns = batch_seq_aligns(span.clone());
            let loads = crate::algorithm::common::database::batch_loads_at(
                limit,
                prefetch_format,
                seq_aligns,
                rows,
            );
            let reads = seq_aligns > 0
                && match loads {
                    crate::algorithm::common::database::BatchLoads::Prefetched => {
                        prefetched_ranks(span.clone())
                            .into_iter()
                            .any(|rank| asked(span.clone(), rank))
                    }
                    crate::algorithm::common::database::BatchLoads::Read(rows) => {
                        loads.report_spans(xml_cuts, span.clone()).any(|reports| {
                            hit_lists.get(reports.clone()).is_some_and(|hits| {
                                database::ListedTitles::fetched_ranks(
                                    (hits, reports.start),
                                    rows,
                                    prep.engine_counts,
                                )
                                .any(|rank| asked(reports.clone(), rank))
                            })
                        })
                    }
                };
            // (The PSSM's reads by ordinal ids too, `PssmReads::domain_reads`.)
            let pssm_asks = || {
                pssm_made
                    && (pssm_reads.domain_reads(span.end).iter().enumerate())
                        .skip(span.start)
                        .any(|(query, ranks)| ranks.iter().any(|&r| asked(query..query + 1, r)))
            };
            scope_posts.push((batch.searched.start, lines.posts(reads || pssm_asks())));
        }
    }
    (search_posts, scope_posts)
}

/// The failure of the formats of a throw answer whose batches prefetch by the other answer and
/// stop at the batch of the searched queries `span` (`OtherCallReads::stop`) where the call's first
/// format goes on (lead decision ad-RG-XT-78 of line RG item X7-2h PR 2 step b2): LOSAT's refusal
/// of that stop (`ListedTitles::stop_refusal`), the error with which the call's model of that run
/// stops it. The run's own error is that run's, with every text it writes before its stop (the
/// taxonomy texts of `taxdb.bti`, NCBI's warnings of a UTF8String header and of a failed prefetch,
/// psiblast's traceback lists, the refusals of a table that reads nothing at the prefetches of the
/// batches before; lead items L2-STOPTEXT of ad-RG-XT-78 and Left 2 of ad-RG-XT-80), and no model
/// of that run in the call answers for it: in a call of several formats of the library or LOSAT
/// Web the refusal diverges the format, whose run alone then gives its bytes and error
/// (`api::alone`, `ReportOutputs::search_formats_alone`). The format writes nothing more, as every
/// format that fails in a call (`FormatRefusal`). `ranks_of` is that of
/// `prefetch_reported_subjects`: what the stopping batch's prefetch reads. Only a refusal path
/// reaches it.
#[cold]
#[inline(never)]
fn other_stop_error(
    prep: &ReportPrep<'_, '_>,
    span: Range<usize>,
    ranks_of: &dyn Fn(Option<&[Vec<usize>]>, Range<usize>) -> Vec<usize>,
) -> anyhow::Error {
    let ranks = ranks_of(prep.answer_batches(true).psiblast_prefetched, span);
    let Some(titles) = prep.listed_titles.as_ref() else {
        unreachable!("a prefetch's stop is a database's")
    };
    titles.stop_refusal(ranks)
}

/// What the run alone of the formats whose batches prefetch by the other answer (`OtherBatches`)
/// reads and reports of the call (`other_call_reads`).
struct OtherCallReads<'p> {
    /// The reads of that run's walk.
    reads: crate::report::db_subject::CallReads,
    /// The lists that it reports: those of the batches before its stop.
    reported_lists: &'p [Option<BlastpHitList>],
    /// The searched queries of its batch whose prefetch stops, where one does.
    stop: Option<Range<usize>>,
}

/// The call's reads `call_reads` (of the lists `reported_lists`) as the run alone of the formats
/// whose batches prefetch by the other answer makes them (`OtherBatches`), as
/// `prefetch_reported_subjects` makes those of the call's first format: psiblast's prefetched
/// subjects beyond the cut, and where the prefetch of one of their batches stops, the reports, the
/// reads and the joins of the batches before it, then that prefetch. No call of those formats'
/// runs reads a batch after it: NCBI's run of such a format ends at that prefetch, with a `BLAST
/// Database error`, where the call's first format goes on, and those formats fail with the error
/// of their runs alone (`other_stop_error`): alone under `FailsAlone`, the call under `FailsCall`
/// by the format of lowest position (`check_call_reports`, `query_bioseq::per_answer`). The
/// PSSM's reads after the reports are the same. `ranks_of`: what the prefetch of a batch's queries
/// reads, by the traceback lists; `batch_scope`, the batch's scope, as for the call's own stop
/// (`ListedTitles::prefetch_stop`).
#[inline(never)]
fn other_call_reads<'p>(
    prep: &ReportPrep<'_, '_>,
    (reported_lists, call_reads): (
        &'p [Option<BlastpHitList>],
        &crate::report::db_subject::CallReads,
    ),
    ranks_of: &dyn Fn(Option<&[Vec<usize>]>, Range<usize>) -> Vec<usize>,
    batch_scope: &dyn Fn(&Range<usize>) -> crate::seqid::relation::QueryIndex,
) -> OtherCallReads<'p> {
    let own = prep.answer_batches(true);
    let base = prep.ranges.batch_base();
    let listed = prep.listed_titles.as_ref().zip(prep.database);
    let prefetched_ranks = |span| ranks_of(own.psiblast_prefetched, span);
    let stop = listed.and_then(|(titles, database)| {
        titles.prefetch_stop(
            database,
            prep.batch_ranges,
            (own.batches, base),
            prefetched_ranks,
            batch_scope,
        )
    });
    let reports = (stop.as_ref()).map_or(reported_lists.len(), |span| span.start);
    let reported_lists = &reported_lists[..reports.min(reported_lists.len())];
    let mut reads = crate::report::db_subject::CallReads {
        prefetched: own
            .psiblast_prefetched
            .map_or_else(Vec::new, |ranks| ranks[..reported_lists.len()].to_vec()),
        stop: stop.as_ref().map(|span| {
            (
                own.batches.report_read(span.start, base).batch,
                prefetched_ranks(span.clone()),
            )
        }),
        ..call_reads.clone()
    };
    reads.after.truncate(reported_lists.len());
    reads.joins.truncate(reported_lists.len());
    if let Some((titles, _)) = listed {
        reads.found = titles.found_keys(reported_lists, &reads.prefetched);
    }
    OtherCallReads {
        reads,
        reported_lists,
        stop,
    }
}

/// How a format reads the subjects of a query's report one by one: its position, its rows
/// (`rows_at`) and its throw answer's answer to a load that throws.
type ReadsAs = (
    usize,
    crate::report::tabular::SubjectFetch,
    crate::report::db_subject::FormatThrow,
);

/// `prefetch_reported_subjects`'s `report_reads`: the subjects that a format's report of a query
/// reads one by one, in a walk, those that its rows read and those that its writer reads, each
/// with the rank by which the writer asks for it before it.
type ReportReads<'r> = dyn Fn(usize, ReadsAs, &crate::report::db_subject::HitLoads) -> (Vec<usize>, Vec<(usize, usize)>)
    + 'r;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
/// The posts of each batch's prefetch, by the batch's first query, that the run alone of the
/// formats whose batches prefetch by the other answer of `s_PreFetchSeqs` makes (`OtherBatches`;
/// `other`, that answer's reads, and `walk`, the walk of its first throw answer): where that
/// answer prefetches and the call's first format does not (outfmt 6 or 0 after outfmt 8, 9, 12 or
/// the archive; the reverse answer prefetches nothing), each batch's prefetch whose run's count
/// lets it run (`PrefetchFormat::runs_at`), as `prefetch_reported_subjects` makes the call's, up
/// to the batch whose prefetch stops, where those formats fail alone (`other_stop_error`). The
/// call's first format makes no read of the subjects then, so the run's state of the lookups and
/// of the UTF8String headers that these prefetches read is that of their run alone (line WQA's walk
/// F2, open point (ii), piece (d), 2026-12-24). Where one of these loads posts NCBI's warning of a
/// UTF8String header, the search's read of a later batch does not post it again for these formats
/// (`TaxdbRun::as_answer_run`, `Posts::once`). Where a batch's prefetch is off, or fails at a
/// subject whose lookup throws on the id (which NCBI's prefetch catches with its warning, ending
/// its loads), those formats' reports load its subjects one by one: the texts of each query's
/// loads, by the query, as `one_by_one` reads them (`report_reads` of the answer's first format,
/// its position, rows and throw answer; none where the call's held reports make the loads), in
/// that run's state as the call's own reads one by one (point 4 (a), 2026-12-26). They go before
/// the query's report, after its result warnings (`Posts::reads_after_results`), where the call's
/// first format places its own only where it reads each subject. Second, the
/// texts of the loads of psiblast's PSSMs in that run (`other_answers_texts`), of the
/// queries whose batch reads one by one there, each after its query's report, as the call's.
/// `first`: the position of the answer's first format, for which the prefetches load.
/// `held`: the PSSM's reads that another sequence holds in that run (`ListedTitles::pssm_held`).
/// `batch_seq_aligns`: the Seq-aligns of a batch; `unchanged`:
/// `db_subject::unchanged_by_load_throws_outfmts` of the call's formats.
fn other_answer_prefetch_posts(
    prep: &ReportPrep<'_, '_>,
    (other, walk, first, one_by_one): (
        &OtherCallReads<'_>,
        &crate::report::db_subject::HitLoads,
        usize,
        Option<(&ReportReads<'_>, ReadsAs)>,
    ),
    held: Option<&database::PssmHeld>,
    batch_seq_aligns: &dyn Fn(Range<usize>) -> usize,
    unchanged: bool,
) -> Result<(BatchPosts, PssmLoadTexts)> {
    let mut posts = Vec::new();
    let mut pssm_texts = Vec::new();
    let (Some(titles), Some(database)) = (prep.listed_titles.as_ref(), prep.database) else {
        return Ok((posts, pssm_texts));
    };
    let own = prep.answer_batches(true);
    let limit = own.batches.limit();
    let db = database.seqdb();
    let taxids = database.taxdb_found();
    // Where none of the prefetch's texts can be made (as `reports_model` of the call's).
    let prefetch_posts = own.format.reads_at(limit)
        && (taxids
            || own.psiblast_prefetched.is_some()
            || db.scope_utf8_seen()
            || own.batches.fails_somewhere());
    // The PSSM's loads read the subjects whatever the format (as `pssm_loads` of the call's).
    let pssm_loads = prep.pssm_making.made && (taxids || db.scope_utf8_seen());
    if !(prefetch_posts || pssm_loads) {
        return Ok((posts, pssm_texts));
    }
    let end = other.stop.as_ref().map_or(usize::MAX, |span| span.start);
    // Where the reports' loads one by one can write a text, as the call's (`report_loads`).
    let report_loads = one_by_one.filter(|(_, (_, rows, _))| {
        (taxids || db.scope_utf8_seen()) && *rows != crate::report::tabular::SubjectFetch::Never
    });
    let copies = prep.joined_copies(first).map(|copies| (first, copies));
    for batch in prep.query_batches {
        // The batch before ended with NCBI's reset of its scope (psiblast's after a query's
        // rounds, `psi_round::run_queries`), which the first batch's does not change.
        if prep.reports.psi_round.is_none() {
            database.reset_scope();
        }
        let span = batch.searched.clone();
        if span.start >= end || !walk.prefetches(span.start) {
            break;
        }
        crate::algorithm::common::database::Utf8Read::reach(titles.utf8.as_ref(), &span, db);
        if own.format.runs_at(limit, batch_seq_aligns(span.clone())) {
            if let Some(messages) = other_batch_prefetch_posts(
                prep,
                (titles, database),
                (&span, walk),
                copies,
                unchanged,
            )? {
                posts.push((span.start, messages));
            }
        }
        if !own.batches.loads_one_by_one(span.start) {
            continue;
        }
        for query in span {
            if !walk.reaches(query) {
                break;
            }
            if let Some((report_reads, reads_as)) = report_loads {
                let (rows_read, read) = report_reads(query, reads_as, walk);
                if reads_as.1 == crate::report::tabular::SubjectFetch::Every
                    || !rows_read.is_empty()
                {
                    // A subject that the scope finds as a query loads nothing (`HitLoads::found`).
                    let texts = titles.prefetch_messages(
                        database,
                        (read.into_iter())
                            .map(|(_, rank)| rank)
                            .filter(|&rank| !walk.found(query, rank)),
                    )?;
                    if !texts.is_empty() {
                        let mut reads = crate::report::diag_log::Posts::new();
                        reads.reads_after_results(&crate::report::diag_log::Posts::of_lines(texts));
                        posts.push((query, reads));
                    }
                }
            }
            // The query's PSSM reads after its report, as the call's.
            let texts = query_pssm_texts(prep, (walk, held), query)?;
            pssm_texts.extend((!texts.is_empty()).then_some((query, texts)));
        }
    }
    Ok((posts, pssm_texts))
}

/// The texts of the loads of the PSSM that psiblast makes after query `query`'s report, in the run
/// whose reports load as `walk` does (`ListedTitles::pssm_load_texts`, in the run's state of the
/// lookups; `held` as there); none where the run ends before it or no load writes a text.
fn query_pssm_texts(
    prep: &ReportPrep<'_, '_>,
    (walk, held): (
        &crate::report::db_subject::HitLoads,
        Option<&database::PssmHeld>,
    ),
    query: usize,
) -> Result<Vec<(u32, Vec<u8>)>> {
    let (Some(titles), Some(database)) = (prep.listed_titles.as_ref(), prep.database) else {
        return Ok(Vec::new());
    };
    if !prep.pssm_making.made || !walk.passes(query) {
        return Ok(Vec::new());
    }
    let mut texts = titles.pssm_load_texts(database, prep.pssm_reads, held, query)?;
    if texts.iter().all(|(_, text)| text.is_empty()) {
        texts.clear();
    }
    Ok(texts)
}

/// The posts of batches, by each batch's first query.
type BatchPosts = Vec<(usize, crate::report::diag_log::Posts)>;

/// The prefetch posts of the formats whose batches prefetch by the other answer, as the run alone
/// of each throw answer of them makes them, up to its batch whose prefetch stops
/// (`other_call_reads`): each in that run's own state of the lookups and posts
/// (`TaxdbRun::as_answer_run`; line WQA's walk F2, piece (d), open points 2 and 3), by answer
/// (`ReportedPrefetch::other_posts`; none of an answer none of whose formats still stays, as the
/// formats that a line apart of a psiblast query's rounds writes, whose own rounds make these loads
/// in that state); and the texts of the PSSMs' loads by throw answer, for the
/// round's next PSSM (`give_round_texts`) and `-out_pssm`'s (`file_read_messages`), `first_texts`
/// those of the call's own reads.
/// `rows_at`: the rows of a format, which read the subjects one by one; `None` where the call's
/// held reports make the loads (`ReportedPrefetch::held_reads`, as the call's own reads).
#[allow(clippy::type_complexity)]
fn other_answers_texts(
    prep: &ReportPrep<'_, '_>,
    (other, answers, walks, domain): (
        Option<&OtherCallReads<'_>>,
        &crate::report::db_subject::FormatAnswers,
        &[crate::report::db_subject::HitLoads],
        Option<&DomainRecords>,
    ),
    (report_reads, rows_at): (
        &ReportReads<'_>,
        &dyn Fn(usize) -> Option<crate::report::tabular::SubjectFetch>,
    ),
    (batch_seq_aligns, unchanged): (&dyn Fn(Range<usize>) -> usize, bool),
    first_texts: PssmLoadTexts,
    refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
) -> Result<(Vec<(usize, BatchPosts)>, Vec<(usize, PssmLoadTexts)>)> {
    let mut other_posts = Vec::new();
    // The answers that share the first's batches read as it does (`by_other` is false).
    let mut pssm_texts: Vec<(usize, PssmLoadTexts)> = Vec::new();
    if !first_texts.is_empty() {
        for (answer, _) in (answers.answers().iter().enumerate()).filter(|(_, of)| !of.by_other) {
            pssm_texts.push((answer, first_texts.clone()));
        }
    }
    let (Some(other), Some(database)) = (other, prep.database) else {
        return Ok((other_posts, pssm_texts));
    };
    let formats_of = |answer| answer_formats(answers, prep.format_plans.len(), answer);
    for (answer, of) in (answers.answers().iter().enumerate()).filter(|(_, of)| of.by_other) {
        if none_stays(refusals, formats_of(answer)) {
            continue;
        }
        // The answer's reports read the subjects one by one as its first format does, whose walk
        // is the answer's (`call_hit_loads`).
        let Some(first) = formats_of(answer).next() else {
            continue;
        };
        let one_by_one = rows_at(first).map(|rows| (report_reads, (first, rows, of.throw)));
        let held = answer_pssm_held(prep, (answers, walks, domain), answer)?;
        let held = held.as_ref().map(|(held, _)| held);
        let reads = (other, &walks[answer], first, one_by_one);
        let posts = database.as_answer_run(answer, || {
            other_answer_prefetch_posts(prep, reads, held, batch_seq_aligns, unchanged)
        });
        if let Some((posts, texts)) = posts_or_refusals(refusals, formats_of(answer), posts)? {
            other_posts.push((answer, posts));
            pssm_texts.push((answer, texts));
        }
    }
    Ok((other_posts, pssm_texts))
}

/// The reads of the call's PSSMs that another sequence holds in the run alone of the formats of
/// throw answer `answer`, by its walk and batches, with LOSAT's refusal of them
/// (`ListedTitles::pssm_held`); `None` where the call's PSSMs asked for none of the lead walk's
/// (`PssmReads::held`).
fn answer_pssm_held(
    prep: &ReportPrep<'_, '_>,
    (answers, walks, domain): (
        &crate::report::db_subject::FormatAnswers,
        &[crate::report::db_subject::HitLoads],
        Option<&DomainRecords>,
    ),
    answer: usize,
) -> Result<Option<(database::PssmHeld, Option<anyhow::Error>)>> {
    let (Some(titles), Some(database), Some(_)) = (
        prep.listed_titles.as_ref(),
        prep.database,
        prep.pssm_reads.held(),
    ) else {
        return Ok(None);
    };
    let domain = DomainRecords::for_pssm(domain);
    let domain = domain.as_ref().map(|(db, held)| (*db, held.as_slice()));
    let by_other = answers.answers()[answer].by_other;
    let batches = prep.answer_batches(by_other).batches;
    let walk = (&walks[answer], domain);
    titles
        .pssm_held(database, prep.pssm_reads, walk, batches)
        .map(Some)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
/// The messages of the reads of `-out_pssm`'s PSSMs in the run alone of each throw answer that
/// has a format that still stays (`ReportedPrefetch::pssm_messages`): the reads that another
/// sequence holds there (`answer_pssm_held`; one answer's are the PSSMs' own) with that answer's
/// texts of the loads (`pssm_texts`). Where LOSAT refuses the answer's reads, its formats fail as
/// their run alone (`posts_or_refusals`). None where the caller has no receivers or the call
/// makes no PSSM files.
fn file_read_messages(
    prep: &ReportPrep<'_, '_>,
    (answers, walks, domain): (
        &crate::report::db_subject::FormatAnswers,
        &[crate::report::db_subject::HitLoads],
        Option<&DomainRecords>,
    ),
    pssm_texts: &[(usize, PssmLoadTexts)],
    refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
) -> Result<Vec<(usize, FileReadMessages)>> {
    let mut by_answer = Vec::new();
    if prep.outputs.later_warnings.is_none() || prep.pssm_making.files.is_none() {
        return Ok(by_answer);
    }
    let formats_of = |answer| answer_formats(answers, prep.format_plans.len(), answer);
    for (answer, walk) in walks.iter().enumerate() {
        if none_stays(refusals, formats_of(answer)) {
            continue;
        }
        let texts = (pssm_texts.iter()).find(|(of, _)| *of == answer);
        let texts = texts.map_or(&[][..], |(_, texts)| texts);
        let held = match walks.len() {
            1 => None,
            _ => answer_pssm_held(prep, (answers, walks, domain), answer)?,
        };
        let messages = match held {
            Some((_, Some(refusal))) => Err(refusal),
            held => prep.pssm_making.file_messages(
                prep.args,
                prep.database,
                (
                    prep.pssm_reads,
                    held.as_ref().map(|(held, _)| held),
                    prep.found_queries(),
                ),
                &|query| walk.passes(query),
                texts,
            ),
        };
        if let Some(messages) = posts_or_refusals(refusals, formats_of(answer), messages)? {
            by_answer.push((answer, messages));
        }
    }
    Ok(by_answer)
}

/// Gives the round's outcome the texts of its next PSSM's loads (`other_answers_texts`)
/// by the formats of each throw answer of `answers` (of a call of `formats` formats): lines of
/// those formats' runs among the PSSM's warnings (`RoundOutcome::read_messages`).
fn give_round_texts(
    reports: &BlastpReports<'_>,
    (answers, formats): (&crate::report::db_subject::FormatAnswers, usize),
    pssm_texts: &[(usize, PssmLoadTexts)],
) {
    let Some(io) = reports.psi_round.filter(|_| !pssm_texts.is_empty()) else {
        return;
    };
    if let Some(outcome) = io.outcome.lock().expect("the round's outcome").as_mut() {
        for (answer, texts) in pssm_texts.iter().filter(|(_, texts)| !texts.is_empty()) {
            // A call of no format makes the first answer's reads.
            let of = answer_formats(answers, formats.max(1), *answer).collect();
            // The round's one query.
            let texts = texts.iter().flat_map(|(_, texts)| texts).cloned().collect();
            outcome.load_texts.push((of, texts));
        }
    }
}

/// The posts of the prefetch of the batch `span` that the run alone of the formats of another
/// answer of `s_PreFetchSeqs` makes (`other_answer_prefetch_posts`, whose throw answer's walk is
/// `walk`), as `prefetch_reported_subjects` makes the call's; none where it writes none. `copies`:
/// the position of the answer's first format and how it reads copies (`ReportPrep::joined_copies`).
fn other_batch_prefetch_posts(
    prep: &ReportPrep<'_, '_>,
    (titles, database): (&database::ListedTitles<'_>, &database::BlastpDatabase),
    (span, walk): (&Range<usize>, &crate::report::db_subject::HitLoads),
    copies: Option<(usize, CopyReads)>,
    unchanged: bool,
) -> Result<Option<crate::report::diag_log::Posts>> {
    let own = prep.answer_batches(true);
    let taxids = database.taxdb_found();
    let span = span.clone();
    let scope = || prep.batch_scope(&span, false);
    let number = own
        .batches
        .report_read(span.start, prep.ranges.batch_base())
        .batch;
    let queries = batch_prefetch_queries((&span, number), &scope, None, unchanged, titles.seen());
    let traceback = own
        .psiblast_prefetched
        .map(|ranks| ranks[span.clone()].concat());
    // No batch before the stop stops: no load before it is read (`LoadedBefore`).
    let messages = titles.batch_prefetch_posts(
        database,
        std::iter::empty::<(usize, usize)>(),
        (prep.hit_lists, span.clone()),
        traceback
            .as_deref()
            .map(|ranks| (ranks, prep.traceback_titles)),
        copies
            .and_then(|copies| {
                prep.prefetched_copies(copies, own.psiblast_prefetched, span.clone())
            })
            .as_ref(),
        (taxids, walk),
        &queries,
    )?;
    Ok((!messages.is_empty()).then_some(messages))
}

/// The queries of the prefetch of the batch `span` (its number `number` in the run's record, its
/// scope `scope`) that a model of the prefetch's reads asks: after the outfmt 5 reports before it
/// (`xml_before`), where the reports are unchanged by a load's throw (`unchanged`), finding the
/// subjects that the batch's scope finds as queries (`seen`), which its prefetch neither looks up
/// nor loads. The one form of the call's prefetch (`prefetch_reported_subjects`) and of the run
/// alone of the formats of another answer of `s_PreFetchSeqs` (`other_answer_prefetch_posts`).
fn batch_prefetch_queries<'q>(
    (span, number): (&Range<usize>, Option<usize>),
    scope: &'q dyn Fn() -> crate::seqid::relation::QueryIndex,
    xml_before: Option<&'q crate::algorithm::common::database::XmlReportsBefore<'q>>,
    unchanged: bool,
    seen: crate::report::query_bioseq::FoundFrom<'q>,
) -> crate::algorithm::common::database::PrefetchQueries<'q> {
    crate::algorithm::common::database::PrefetchQueries::new(span.start, number, scope)
        .after_xml_reports(xml_before)
        .where_reports_unchanged_by_load_throws(unchanged)
        .finding(seen, span.clone())
}

/// The formats (by position in the run's format list of `formats` formats) of the answer `answer`
/// of `answers`, in order.
pub(super) fn answer_formats(
    answers: &crate::report::db_subject::FormatAnswers,
    formats: usize,
    answer: usize,
) -> impl Iterator<Item = usize> + '_ {
    (0..formats).filter(move |&format| answers.answer_of(format) == answer)
}

/// Whether none of the formats `formats` of a throw answer still stays: each has failed alone, or
/// is one of a line apart of a psiblast query's rounds (`FormatRefusal::OtherLine`).
fn none_stays(
    refusals: &crate::report::query_bioseq::HeldRefusals<'_, '_>,
    mut formats: impl Iterator<Item = usize>,
) -> bool {
    use crate::report::query_bioseq::FormatRefusals as _;
    formats.all(|format| refusals.refused(format))
}

/// The posts `posts` of the run alone of the formats `formats` (`other_answer_prefetch_posts`), or,
/// where it stops or LOSAT refuses it, the refusal of those formats that have not failed
/// (`FormatRefusals::check`): the others go on; the error where it fails the call.
fn posts_or_refusals<T>(
    refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
    formats: impl Iterator<Item = usize>,
    posts: Result<T>,
) -> Result<Option<T>> {
    use crate::report::query_bioseq::FormatRefusals as _;
    let error = match posts {
        Ok(posts) => return Ok(Some(posts)),
        Err(error) => error,
    };
    let (Ok((_, error)) | Err(error)) =
        crate::algorithm::common::database::batch_loads_failure(0..0, error);
    let mut refusal = crate::report::query_bioseq::SharedRefusal::of(error);
    for format in formats {
        if !refusals.refused(format) {
            refusals.check(format, Err(refusal.own()))?;
        }
    }
    Ok(None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
/// The `Hit`s of the held reports that the call makes at an arrival whose Seq-align id the scope
/// of the call's query whose report arrives there finds as a query (`MakingScope::arrival_found`
/// of `BatchScopes::arrival_scope`, the one lookup): those that the calls before handed on
/// (`CallReads::held_in`), at the first arrival that makes a held report
/// (`CallReads::held_arrivals`), and those of the call's own reports (`titles`' subjects of
/// `hit_lists`), each at the first later arrival that makes a held report. Reports and arrivals
/// both ascend, so one cursor walks the arrivals, and each arrival's scope makes its index once,
/// at its first `Hit`. The walk leaves them out of its loads (`CallReads::held_found`), and the
/// report writes that query's record for them (`database::HeldMaking::arrival`). None where the
/// call has no database, or makes no held report.
fn arrival_finds<'p>(
    prep: &'p ReportPrep<'_, '_>,
    call_reads: &crate::report::db_subject::CallReads,
    (titles, hit_lists): (
        Option<&database::ListedTitles<'_>>,
        &[Option<BlastpHitList>],
    ),
) -> database::ArrivalFinds<'p> {
    use crate::report::db_subject::HeldKey;
    let mut finds = database::ArrivalFinds::new();
    if prep.database.is_none() || (!call_reads.held && call_reads.held_in.is_empty()) {
        return finds;
    }
    let scopes = prep.batch_scopes();
    let mut arrivals = call_reads.held_arrivals(hit_lists.len());
    let mut next = arrivals.next().map(|at| (at, scopes.arrival_scope(at)));
    if let Some((at, scope)) = next.as_ref() {
        for (place, hit) in call_reads.held_in.iter().enumerate() {
            let Some(subject) = hit.subject.as_ref() else {
                continue;
            };
            if let Some(query) = scope.arrival_found(subject) {
                let find = database::ArrivalFind {
                    subject: std::sync::Arc::clone(subject),
                    ordinal: hit.ordinal,
                    query,
                };
                finds.insert((*at, HeldKey::Carried(place)), find);
            }
        }
    }
    let Some(titles) = titles.filter(|_| call_reads.held) else {
        return finds;
    };
    for (report, rank) in database::ListedTitles::walked_subjects(hit_lists, &[]) {
        while next.as_ref().is_some_and(|(at, _)| *at <= report) {
            next = arrivals.next().map(|at| (at, scopes.arrival_scope(at)));
        }
        // No later arrival makes a held report: neither for this report's `Hit`s nor for the
        // later reports'.
        let Some((at, scope)) = next.as_ref() else {
            break;
        };
        let key = (*at, HeldKey::Key(rank));
        if finds.contains_key(&key) {
            continue;
        }
        let Some((subject, ordinal)) = titles.parsed_with_ordinal(rank) else {
            continue;
        };
        if let Some(query) = scope.arrival_found(&subject) {
            let find = database::ArrivalFind {
                subject,
                ordinal,
                query,
            };
            finds.insert(key, find);
        }
    }
    finds
}

/// The `Hit`s of the held report that the call hands on to a later call (`CallReads::later`)
/// after NCBI's loop drops the call's batch (`CallReads::dropped`) whose Seq-align id the scope of
/// the batch whose query makes that report finds as a query (`MakingScope::lookup` of
/// `BatchScopes::later_scope`, whose index is made once, at its first `Hit`; not the next batch's
/// where its first query joins the report, whose results then only hand it on): those that the
/// calls before handed on and those of the call's own reports (`titles`' subjects of
/// `hit_lists`). The prediction of the report's bytes loads nothing of them
/// (`CallReads::later_found`), as the walk of the later call that makes it (`arrival_finds`)
/// does. Where the making is in the batch's scope, which NCBI's loop keeps there (`dropped`
/// false), the `Hit`s that the calls before handed on whose Seq-align id that scope finds
/// (`kept_finds`, which also says which of the two scopes is asked, or that neither is), so
/// that the prediction loads nothing of them either; the call's own `Hit` whose Seq-align id the
/// scope of its call's query finds as a query (line RG item X7-2c) is one that the batch found
/// (`CallReads::found`), and shows that query by the find that its rows read
/// (`XmlSubjects::found`, `SubjectNameCache::held`), not by a made record.
fn later_finds(
    prep: &ReportPrep<'_, '_>,
    call_reads: &crate::report::db_subject::CallReads,
    (titles, hit_lists): (
        Option<&database::ListedTitles<'_>>,
        &[Option<BlastpHitList>],
    ),
) -> std::collections::HashSet<crate::report::db_subject::HeldKey> {
    use crate::report::db_subject::HeldKey;
    let mut finds = std::collections::HashSet::new();
    if prep.database.is_none() {
        return finds;
    }
    let kept = kept_finds(call_reads, hit_lists.len(), prep.in_pssm(), || {
        prep.batch_scopes().arrival_scope(0)
    });
    if let Some(kept) = kept {
        return kept;
    }
    let Some(later) = prep.batch_scopes().later_scope() else {
        return finds;
    };
    for (place, hit) in call_reads.held_in.iter().enumerate() {
        if hit
            .subject
            .as_deref()
            .is_some_and(|subject| later.lookup(subject).is_some())
        {
            finds.insert(HeldKey::Carried(place));
        }
    }
    let Some(titles) = titles else {
        return finds;
    };
    for (_, rank) in database::ListedTitles::walked_subjects(hit_lists, &[]) {
        let Some((subject, _)) = titles.parsed_with_ordinal(rank) else {
            continue;
        };
        if later.lookup(&subject).is_some() {
            finds.insert(HeldKey::Key(rank));
        }
    }
    finds
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3299
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:534-562
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-293
// The scope gives a `Hit` the Bioseq of what it already holds for the `Hit`'s Seq-align id, and
// asks its data loaders only for the ids that nothing there resolves. psiblast adds the PSSM's
// query to the scope once, before its rounds, and its epilog comes with no reset between; the
// loop of deltablast's batches resets the scope after a whole batch only.
/// Which `Hit`s of the held report that the call hands on to a later call (`CallReads::later`)
/// the prediction of the report's bytes loads nothing of (`CallReads::later_found`) where that
/// making is in the call's batch's scope, which NCBI's loop keeps until then (`dropped` false):
/// the `Hit`s that the calls before handed on (`held_in`) whose Seq-align id that scope finds as a
/// query. The scope resolves them before any load, so the making loads nothing of them and
/// nothing of them throws, whichever call carried them. The scope is the making's own, by its own
/// lookup: with `-in_pssm` or `-in_msa` (`psi`) the rounds' epilog's, which holds the PSSM's
/// query (`epilog_found`, by all of the query's ids, not only local ones), else that of the
/// call's batch, where a later query of the batch makes the report at its arrival (`batch`, the
/// scope of the call's first query, `MakingScope::lookup`, as `arrival_finds` asks it there; made
/// only where a `Hit` asks it).
///
/// `None` where the making is after NCBI drops the call's batch (`dropped`): the scope of the
/// batch whose query makes it is asked then (`later_finds`). Empty, with no lookup, where the call
/// hands no held report on (`held`, `later`), where a making of the call's walk takes the carried
/// `Hit`s before (`CallReads::makes_carried` of the call's `reports`: `arrival_finds` asks that
/// arrival's scope for them), or where no carried `Hit` has a parsed subject.
fn kept_finds<'s>(
    call_reads: &crate::report::db_subject::CallReads,
    reports: usize,
    psi: Option<&crate::algorithm::pssm_search::PsiSearch>,
    batch: impl FnOnce() -> MakingScope<'s>,
) -> Option<std::collections::HashSet<crate::report::db_subject::HeldKey>> {
    use crate::report::db_subject::HeldKey;
    if !call_reads.held || !call_reads.later {
        return Some(std::collections::HashSet::new());
    }
    if call_reads.dropped {
        return None;
    }
    let mut carried = call_reads
        .held_in
        .iter()
        .enumerate()
        .filter_map(|(place, hit)| Some((place, hit.subject.as_deref()?)))
        .peekable();
    if call_reads.makes_carried(reports) || carried.peek().is_none() {
        return Some(std::collections::HashSet::new());
    }
    Some(match psi {
        Some(psi) => {
            let scope = psi.query_scope();
            carried
                .filter(|(_, subject)| epilog_found(&scope, subject).is_some())
                .map(|(place, _)| HeldKey::Carried(place))
                .collect()
        }
        None => {
            let scope = batch();
            carried
                .filter(|(_, subject)| scope.lookup(subject).is_some())
                .map(|(place, _)| HeldKey::Carried(place))
                .collect()
        }
    })
}

/// The lookup of the rounds' epilog for the Seq-align id of a `Hit`'s subject `subject` in its
/// scope `scope` of the PSSM's query of `-in_pssm` or `-in_msa` (`PsiSearch::query_scope`, by all
/// of the query's ids): the one lookup of that scope, for the epilog's making (`epilog_finds`) and
/// for the rounds' calls that hand the report on to it (`kept_finds`).
fn epilog_found(
    scope: &crate::seqid::relation::QueryIndex,
    subject: &crate::report::db_subject::ParsedSubject,
) -> Option<crate::seqid::relation::Found> {
    scope.found(subject.reported_keys())
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-517,533-542,562
// NCBI makes the held report at `PrintEpilog`, after the last query's `ResetScopeHistory`: the
// formatter's scope then holds no query of FASTA input, and the PSSM's query of `-in_pssm`, which
// psiblast added to it once, outside that loop.
/// The `Hit`s of the held report that the rounds' epilog makes (`held_in`, `HeldCarry::hits`)
/// whose Seq-align id the epilog's scope finds as a query (`epilog_found`): the PSSM's query of
/// `-in_pssm` (`psi`; `PsiSearch::query_scope`, the scope's one query, and its record; several
/// finds are LOSAT's refusal, `MadeRecord::of_found`), none for FASTA input; the rounds' calls that
/// hand the report on predict its bytes by the same lookup (`kept_finds`). The epilog's report is
/// made at `at` 0 (`HeldMade::at`: the number of its reports).
pub(super) fn epilog_finds<'p>(
    psi: Option<&'p crate::algorithm::pssm_search::PsiSearch>,
    held_in: &[crate::report::db_subject::HeldHit],
) -> database::ArrivalFinds<'p> {
    let Some(psi) = psi else {
        return database::ArrivalFinds::new();
    };
    let scope = psi.query_scope();
    held_in
        .iter()
        .enumerate()
        .filter_map(|(place, hit)| {
            let subject = hit.subject.as_ref()?;
            let found = epilog_found(&scope, subject)?;
            let query = matches!(found, crate::seqid::relation::Found::Query { item: 0, .. })
                .then(|| psi.query_ref());
            let find = database::ArrivalFind {
                subject: std::sync::Arc::clone(subject),
                ordinal: hit.ordinal,
                query,
            };
            Some((
                (0, crate::report::db_subject::HeldKey::Carried(place)),
                find,
            ))
        })
        .collect()
}

/// The records of the queries that the scope where the call makes a held report finds for its
/// `Hit`s (`arrival`, `arrival_finds`: those that the calls before handed on and the call's own),
/// for the writer (`held_report::KeptRecords`), after the checks of the loads of the carried
/// `Hit`s there (`BlastpDatabase::check_held_in`, which refuses a load that gives another record
/// than the one that the call of its report wrote, and what LOSAT does not write as NCBI does);
/// none where the call has no such `Hit`s.
fn held_made_records(
    prep: &ReportPrep<'_, '_>,
    (call_reads, hit_loads, arrival): (
        &crate::report::db_subject::CallReads,
        &crate::report::db_subject::HitLoads,
        &database::ArrivalFinds<'_>,
    ),
    held_of: crate::algorithm::blastp::held_report::HeldOf,
) -> Result<Vec<crate::algorithm::blastp::held_report::MadeRecord>> {
    let ReportPrep { args, database, .. } = *prep;
    let Some(database) = database.filter(|_| !call_reads.held_in.is_empty() || !arrival.is_empty())
    else {
        return Ok(Vec::new());
    };
    // A domain section's walk (`held_of`): the `-db` `Hit`s of its report were made before.
    let others_made = (held_of == crate::algorithm::blastp::held_report::HeldOf::Domain)
        .then(|| args.program_name());
    let making = database::HeldMaking { arrival };
    database.check_held_in(&call_reads.held_in, hit_loads, others_made, Some(&making))
}

/// Whether NCBI's XML stream (outfmt 5) cuts the report of the call's query `query` before its
/// hits: the record that the report shows (`query_batch::xml_shown_record`, of `query_records`
/// and the run's searched queries) is one whose iteration
/// `names::iteration_cut_before_hits` cuts (`prefetch_reported_subjects`'s `xml_cuts`), with the
/// titles of the whole PSSM's query Bioseq of `-in_pssm` (`titles`, `BlastpXml::query_titles`:
/// the run's one query's title).
fn xml_cut_before_hits(
    reports: &BlastpReports<'_>,
    query_records: &[FastaRecord],
    query: usize,
    titles: Option<&crate::report::defline::BioseqTitles>,
) -> bool {
    crate::blastinput::query_batch::xml_shown_record(
        reports.query_scopes,
        query,
        query_records,
        reports.all_searched_queries,
    )
    .is_some_and(|record| {
        crate::report::blast_xml::names::iteration_cut_before_hits(
            record.local_id.as_bytes(),
            record.warning_id(),
            record.believed(),
            record.seq_loc_believed(),
            &record.title,
            true,
            titles,
        )
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-388
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// The loads of the batches of dropped queries, whose ids `-db`'s loader answers for a dropped
/// query's Seq-id before its lookup when the report asks for the query (review 37 of line RG item
/// X7-2c, F1; `ReportedPrefetch::dropped_loads`): of each of the call's batches (`batch_ranges`)
/// whose batch of the run (`run_batch`: the run's searched queries of the batch that the call's
/// queries of the span are of) holds a dropped query of `dropped` (`None` where the call is a
/// domain section's or has no `-db`) whose record holds `-db`'s answer
/// (`query_bioseq::DroppedQueries::asks_database`), that batch of the run with the ranks that the
/// call's batch loads, of `batch_loads` (`(batch start, rank)` pairs; made only where such a batch
/// is).
fn dropped_loads(
    dropped: Option<&crate::report::query_bioseq::DroppedQueries>,
    run_batch: impl Fn(Range<usize>) -> Range<usize>,
    batch_ranges: &[Range<usize>],
    batch_loads: impl FnOnce() -> Vec<(usize, usize)>,
) -> Vec<(Range<usize>, Vec<usize>)> {
    let batches: Vec<(usize, Range<usize>)> = dropped.map_or_else(Vec::new, |dropped| {
        batch_ranges
            .iter()
            .map(|span| (span.start, run_batch(span.clone())))
            .filter(|(_, batch)| dropped.asks_database(batch.clone()))
            .collect()
    });
    if batches.is_empty() {
        return Vec::new();
    }
    let batch_loads = batch_loads();
    batches
        .into_iter()
        .map(|(start, batch)| {
            let ranks = batch_loads
                .iter()
                .filter(|&&(loaded, _)| loaded == start)
                .map(|&(_, rank)| rank)
                .collect();
            (batch, ranks)
        })
        .collect()
}

/// Notes each of the run's answers' loads of the call in that answer's run record (`note`, given
/// the record, the call's answer whose walk it takes and that walk's order, `walk_ids`, by
/// answer): a call of the run's answers (`answers`, `run_answers`) notes each answer's walk in its
/// own record, by the same index; a call of one answer (`call_answers`: no lookup throws, or the
/// run has one answer) notes its one walk in every record of the run (`database`'s
/// `answer_records`), as it is every answer's walk. Such a walk of several records loads no
/// subject of parsed Seq-ids, so that no record before changes it and its note in each is empty
/// (`shared::TaxdbRun::note_loaded_with` keeps those of parsed Seq-ids alone): its order goes
/// with the first's note only.
fn record_answer_loads(
    database: &database::BlastpDatabase,
    answers: &crate::report::db_subject::FormatAnswers,
    walk_ids: &mut [Option<crate::report::db_subject::WalkIds>],
    mut note: impl FnMut(usize, usize, Option<crate::report::db_subject::WalkIds>),
) {
    let records = database.answer_records(answers.answers().len());
    if answers.answers().len() == 1 {
        let walk = walk_ids
            .get_mut(crate::report::db_subject::FormatAnswers::FIRST)
            .and_then(Option::take);
        note(
            crate::report::db_subject::FormatAnswers::FIRST,
            crate::report::db_subject::FormatAnswers::FIRST,
            walk,
        );
        for record in 1..records {
            note(
                record,
                crate::report::db_subject::FormatAnswers::FIRST,
                None,
            );
        }
        return;
    }
    debug_assert_eq!(
        records,
        answers.answers().len(),
        "a call of several answers has the run's answers"
    );
    for (answer, walk) in walk_ids.iter_mut().enumerate() {
        note(answer, answer, walk.take());
    }
}

/// The notes of a call's loads in the run's record `record` (`record_answer_loads`): psiblast's
/// and deltablast's call as one note of its batch (`record_call_loads`), of the subjects `loaded`
/// with their batches' first queries, the held reports' `arrived` and the walk's.
///
/// EXPERIMENT (LOSAT_X_BPQBLOCK): a call of the block search, which holds several batches, notes
/// nothing of its own: the record takes its walk's state as it is
/// (`db_subject::ScopeRecord::take_walk`), and the next block's walks and prefetch stops start
/// where the search of all queries' one walk is at that block's first batch
/// (`TaxdbRun::loads_before`). Every such call with listed subjects has its walk
/// (`CallReads::walk_goes_on`), and one without it is LOSAT's internal error (a panic), as the next
/// block would start from the wrong state: a walk has no order only where a format refuses a throw,
/// and the other records of a run get none (`record_answer_loads`), but the block search's formats
/// refuse none and a block call of a database has one format. blastp's `-db` reports are not held
/// (`blast_xml2::records::reports_held`). psiblast's one round holds its reports in outfmt 13 to 16,
/// and a block hands its last one on to the next block only where no sequence has a parsed Seq-id
/// to load it by (`x_handed_on_loads`). No other call holds a block's batches
/// (`HitLoads::batch_pass`: deltablast's). So `arrived` and the batch's pass are empty.
fn record_loads<I: Iterator<Item = (usize, usize)>>(
    prep: &ReportPrep<'_, '_>,
    (database, record): (&database::BlastpDatabase, usize),
    (loaded, arrived): (impl FnOnce() -> I, &[crate::report::db_subject::HeldHit]),
    (hit_loads, walk): (
        &crate::report::db_subject::HitLoads,
        Option<crate::report::db_subject::WalkIds>,
    ),
) {
    // Every subject of such a call is loaded as itself: no later call reads its loads.
    if prep.args.shows_own_records() {
        return;
    }
    let (batch_base, titles) = (prep.ranges.batch_base(), prep.listed_titles.as_ref());
    match prep.reports.x_run_queries {
        None => record_call_loads(
            (database, record),
            (batch_base, titles),
            (|| loaded().map(|(_, rank)| rank), arrived),
            (hit_loads, prep.hit_lists.len(), walk),
        ),
        Some(_) => {
            debug_assert!(
                arrived.is_empty() && hit_loads.batch_pass().is_empty(),
                "a block call notes no arrived report and no other call's batch"
            );
            // A call without listed subjects loads nothing and has no walk.
            if prep.listed_titles.is_some() {
                let walk = walk.expect(
                    "LOSAT internal error: a call of the block search has no walk of its loads",
                );
                database.take_call_walk(record, walk);
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-264
// Every round prefetches into the one scope of the query's batch, which the formatter resets after
// the batch (`ResetScopeHistory`, psiblast_app.cpp:513), and into the one BLAST database data
// loader of the run, which keeps every Seq-id it registered (`RegisterIds`, cited at
// `shared::stop_lookup_unsure`).
/// The run's record of what a call of psiblast's or deltablast's rounds loaded (`database`, given
/// on those calls only; psiblast's round of a query, and deltablast's call of a query or round, is
/// a call of its own), for the stop of a later round's or query's prefetch and the walks after it
/// (`shared::TaxdbRun::note_loaded`, on the database that the rounds share): what its prefetch (the
/// traceback hit lists, `psiblast_prefetched`), or where it is off its reports and its PSSM's
/// reads, loaded (`ranks`, of the listed subjects `titles`), and what the held report that the
/// calls before handed on loaded at its arrival (`arrived`). The call reaches it where its
/// prefetch did not stop.
/// The loads that NCBI's places answered with another sequence than the lookup's (a PSSM read
/// that a holder answers loads the holder's blob, whose lines register again: review 1 of line
/// DBID hr-3, H1) are the walk's (`HitLoads::held_loads` of the call's `reports` lists).
/// The walk's `m_Ids` (`walk`) tells the record the order of all the call's loads, and goes with
/// it: one note, so that a sequence that a held report's `Hit` loads and that holds another's id
/// registers it in the walk's order, as the next calls' copies of the walk have it.
/// In the run record of the throw answer `record` (`db_subject::FormatAnswers`), whose walk
/// `hit_loads` is (`record_answer_loads`).
fn record_call_loads<I: IntoIterator<Item = usize>>(
    (database, record): (&database::BlastpDatabase, usize),
    (batch, titles): (usize, Option<&database::ListedTitles<'_>>),
    (ranks, arrived): (impl FnOnce() -> I, &[crate::report::db_subject::HeldHit]),
    (hit_loads, reports, walk): (
        &crate::report::db_subject::HitLoads,
        usize,
        Option<crate::report::db_subject::WalkIds>,
    ),
) {
    {
        database.note_call_loads(
            (record, batch),
            (
                || {
                    // The batch's other calls' subjects that the call's walk loaded in the
                    // batch's one prefetch (`HitLoads::batch_pass`) come with its own.
                    let pass = hit_loads.batch_pass().iter().map(|(ordinal, subject)| {
                        crate::algorithm::common::database::PrefetchSubject::unflipped(
                            *ordinal,
                            Some(subject.as_ref()),
                        )
                    });
                    titles
                        .map(|titles| titles.noted_subjects(ranks))
                        .into_iter()
                        .flatten()
                        .chain(pass)
                },
                arrived,
            ),
            (&hit_loads.held_loads(0..reports), walk),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389
/// Whether each reported list's result joins the held report (no report is made at its arrival):
/// the run's result before it is its query's (`PsiRoundIo::follows_query`: its round before; not
/// its domain section, `PsiRoundIo::follows_section`, whose arrival made the `-db` report held
/// before it), or it is of a query of the held report's Seq-id (as the writer's
/// `XmlQuery::joins_held`). None where the call holds no report.
fn held_joins(held: bool, reports: &BlastpReports<'_>, lists: usize) -> Vec<bool> {
    if !held {
        return Vec::new();
    }
    (0..lists)
        .map(|query| {
            reports
                .psi_round
                .is_some_and(|io| io.follows_query && !io.follows_section)
                || crate::blastinput::query_batch::xml_show_of(reports.query_scopes, query)
                    .joins_held
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
/// Notes a domain section whose arrival makes the held report before its batch's `-db` prefetch:
/// it makes the report's `-db` `Hit`s there, so the next `-db` call loads them before its prefetch
/// (`carries`: the run's carry of the held report's `Hit`s, none where the call holds no report).
fn note_made_before_prefetch(
    carries: Option<&crate::algorithm::blastp::held_report::HeldCarries>,
    reports: &BlastpReports<'_>,
    call_reads: &crate::report::db_subject::CallReads,
) {
    if let (Some(carries), Some(domain)) = (carries, reports.domain_results) {
        if domain.before_prefetch && call_reads.arrival_makes_held(0) {
            carries.note_made_first(crate::algorithm::blastp::held_report::HeldOf::Db);
        }
    }
}

/// What the call's reports' loads of each subject do (`ListedTitles::hit_loads`), with the walk's
/// `m_Ids`, one walk per throw answer of the call (`answers`, by answer: line RG item X7-2h, lead
/// answer L14), each after its answer's run record (`shared::TaxdbRun::loads_before`); where the
/// call has no listed subjects, its batch's one prefetch still loads the later calls' subjects
/// that it takes (`CallReads::batch_pass`), and the held report that the calls before handed on
/// still makes its loads, at its first arrival, after that prefetch.
fn call_hit_loads<'r>(
    prep: &ReportPrep<'_, '_>,
    (answers, reads_of): (
        &crate::report::db_subject::FormatAnswers,
        &dyn Fn(
            bool,
        ) -> (
            &'r crate::report::db_subject::CallReads,
            &'r [Option<BlastpHitList>],
        ),
    ),
    (pairwise_reading, found_before): (
        Option<crate::report::pairwise::PairwiseReading>,
        Option<&[bool]>,
    ),
) -> Vec<(
    crate::report::db_subject::HitLoads,
    Option<crate::report::db_subject::WalkIds>,
)> {
    answers
        .answers()
        .iter()
        .enumerate()
        .map(|(answer, &of_formats)| {
            let (call_reads, reported_lists) = reads_of(of_formats.by_other);
            answer_hit_loads(
                prep,
                reported_lists,
                (answer, of_formats, call_reads),
                (pairwise_reading, found_before),
            )
        })
        .collect()
}

/// The walk of [`call_hit_loads`] of the throw answer `of_formats` (index `answer`), by its own
/// batches (`ReportPrep::answer_batches`) and the call's reads `call_reads` by them.
fn answer_hit_loads(
    prep: &ReportPrep<'_, '_>,
    reported_lists: &[Option<BlastpHitList>],
    (answer, of_formats, call_reads): (
        usize,
        crate::report::db_subject::FormatAnswer,
        &crate::report::db_subject::CallReads,
    ),
    (pairwise_reading, found_before): (
        Option<crate::report::pairwise::PairwiseReading>,
        Option<&[bool]>,
    ),
) -> (
    crate::report::db_subject::HitLoads,
    Option<crate::report::db_subject::WalkIds>,
) {
    let ReportPrep {
        ranges,
        database,
        listed_titles,
        engine_counts,
        phi,
        ..
    } = *prep;
    let after_throw = of_formats.throw;
    let batch_prefetch = prep.answer_batches(of_formats.by_other).batches;
    match listed_titles.as_ref() {
        // A call without listed subjects still takes its batch's one prefetch and makes the held
        // report that the calls before handed on, at its first arrival.
        None => match database {
            Some(database)
                if !call_reads.held_in.is_empty() || !call_reads.batch_pass.is_empty() =>
            {
                database.held_loads(
                    (ranges.batch_base(), Some(batch_prefetch), answer),
                    reported_lists.len(),
                    (after_throw, call_reads),
                )
            }
            _ => Default::default(),
        },
        Some(titles) => {
            titles.hit_loads(
                // The batches numbered from the call's first input record (psiblast's rounds of a
                // query, one batch, share it).
                (database, ranges.batch_base(), answer),
                (reported_lists, phi, engine_counts),
                batch_prefetch,
                (after_throw, call_reads),
                |query| {
                    pairwise_reading.map_or_else(Default::default, |reading| {
                        pairwise_read_order(
                            &titles.parsed,
                            super::phi_hooks::PhiCall::lookup_results(phi, reported_lists, query),
                            query,
                            engine_counts,
                            reading,
                            found_before,
                        )
                    })
                },
            )
        }
    }
}

/// What the formats `format_plans` read of a reported subject's record, for the checks of the
/// records that they write (`ListedTitles::check_parsed_reports`, and a held report's carried
/// `Hit`s, `BlastpDatabase::check_held_in`): what those that read its Bioseq write of it
/// (`BioseqReads`), the ids that a table prints (`PrintedIds`) and what the tables read of a
/// holder besides its record (`HolderTables`).
pub(super) fn subject_reads(
    format_plans: &[BlastpReport],
) -> (
    crate::report::db_subject::BioseqReads,
    crate::report::tabular::PrintedIds,
    crate::algorithm::common::database::HolderTables,
) {
    let reads = crate::report::db_subject::BioseqReads {
        taxonomy: format_plans.iter().any(|outfmt| match outfmt {
            BlastpReport::Xml2(_) => true,
            BlastpReport::CustomTabular(spec) => spec.needs().taxonomy,
            _ => false,
        }),
    };
    let words = format_plans.iter().fold(
        crate::report::tabular::PrintedIds::default(),
        |words, outfmt| words.or(outfmt.printed_ids()),
    );
    let tables = crate::algorithm::common::database::HolderTables::of(
        crate::blastinput::app::Program::Blastp,
        format_plans.iter().filter_map(|outfmt| match outfmt {
            BlastpReport::CustomTabular(spec) => Some(Some(*spec)),
            _ => None,
        }),
    );
    (reads, words, tables)
}

/// The refusals of the call's reports of the listed subjects (`ListedTitles`), in the order NCBI
/// reads them: the database titles, the subjects with parsed Seq-ids and their holders' titles
/// (`check_answer_reports`), and last the PSSM read that LOSAT does not make as NCBI
/// (`pssm_refusal`, `make_pssms`). Returns the records of the holders and domain sequences
/// that the reports write for subjects (`ReportedPrefetch::shown_records`), and those that the
/// reports of some query batches only write (`ReportedPrefetch::scoped_records`, line DBID hlb):
/// those of the first answer that has some, and with more than one answer each answer's
/// (`ReportedPrefetch::answer_records`).
/// The checks read the walk of an answer, the reports of its run and its formats (line RG item
/// X7-2h, lead answer L14), each answer's formats checked as their command lines alone, with one
/// answer too (`query_bioseq::per_answer`; L2-ONEANSWER of X7-2h PR 2: one answer's refusal of
/// one format failed every format): the formats that have not failed alone with the call's plans
/// and title reads where they are every format (the one check of the ordinary path), else with
/// those formats' plans and title reads (`call_title_reads`); where that check refuses, each
/// format alone, under `FailsCall` the error of the format of lowest position, under `FailsAlone`
/// that format failing alone (`refusals`), an answer none of whose formats stays having no
/// records. The formats of the answers whose batches prefetch by the other answer
/// (`db_subject::FormatAnswer::by_other`) fail as their runs alone where those batches' prefetch
/// stops, in the order of that run (line RG item X7-2h PR 2 step b2, lead decision L2-ORDER of
/// ad-RG-XT-78): the checks of their reports of the batches before the stop, the reports that run
/// makes (`lists_of`, by `by_other`: `OtherCallReads::reported_lists`), then the stop's error
/// (`stop_error_of` an answer; none where its run does not reach a stop: where a report's load
/// ended it before, the writer ends those formats at that report). The PSSM's refusal comes after
/// those (NCBI reads the PSSM after the round's reports), where a format stays. Returns too what
/// the run reads of each rank by answer, for the pairwise reports' checks of their shown titles
/// (`check_answer_reports`, `AnswerRecords::reads_of`), and how the reports of the formats that
/// stay read the titles (`call_title_reads`): one reading for the call, whose posts it writes
/// (`call_title_posts`), so the titles of the formats of several answers are checked by it too.
fn check_call_reports<'r>(
    prep: &ReportPrep<'_, '_>,
    (lists_of, title_reads): (
        &dyn Fn(bool) -> &'r [Option<BlastpHitList>],
        crate::algorithm::common::database::TitleReads,
    ),
    (answers, walks, stop_error_of): (
        &crate::report::db_subject::FormatAnswers,
        &[crate::report::db_subject::HitLoads],
        &dyn Fn(usize) -> Option<anyhow::Error>,
    ),
    (domain, scope_next): (Option<&DomainRecords>, Option<&database::BlastpDatabase>),
    psiblast_pssms: &mut Option<PssmFiles>,
    refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
) -> Result<(
    (database::ShownRecords, AnswerRecords),
    crate::algorithm::common::database::TitleReads,
)> {
    // The PSSMs, of the lead walk (the first answer that has a format that still stays: a call's
    // first format's, or in the later rounds of formats apart, `RoundOutcome::apart`, theirs),
    // whose reads come after the round's reports (`make_pssms`); a read that LOSAT does not make
    // as NCBI is refused after the reports' refusals, below.
    let lead = PssmApart::lead(answers, refusals);
    let pssm_refusal = make_pssms(
        prep,
        (&walks[lead], DomainRecords::for_pssm(domain)),
        psiblast_pssms,
    )?;
    let ReportPrep {
        args,
        reports,
        listed_titles,
        format_plans,
        ..
    } = *prep;
    let Some(titles) = listed_titles.as_ref() else {
        return Ok((Default::default(), title_reads));
    };
    use crate::report::query_bioseq::FormatRefusals;
    let writers = BlastpReport::found_writers(args, format_plans, reports.psi_round);
    // The `-outfmt` values of the call's formats, read where a check is of some of them only.
    let mut read_outfmts = None;
    // Each answer's records and what the run reads of each rank (each check of an answer reads
    // the same), kept apart from the checks' results and only where a check made reads or the
    // call has more than one answer (`AnswerRecords`): the default path, where every subject is
    // loaded, allocates nothing for them and its prefetch has no room of their own for them (p4ab
    // of cb9ed2d8fa, rows bp5 and dl2: a vector per call and a larger record per answer; review
    // RVU12E N16: a field of their own made each prefetch that a psiblast or deltablast round
    // keeps on the heap 24 bytes larger).
    let mut answer_records = AnswerRecords::default();
    let walked = crate::report::query_bioseq::per_answer(
        &writers,
        answers,
        &mut *refusals,
        |writers, _, (answer, kept)| -> Result<Vec<(usize, database::ShownRecords)>> {
            let own_plans: Vec<BlastpReport>;
            let (plans, title_reads) = if (0..format_plans.len()).all(kept) {
                (format_plans, title_reads)
            } else {
                own_plans = (format_plans.iter().enumerate())
                    .filter(|&(format, _)| kept(format))
                    .map(|(_, plan)| *plan)
                    .collect();
                if own_plans.is_empty() {
                    return Ok(Vec::new());
                }
                let read_outfmts = read_outfmts.get_or_insert_with(|| prep.read_outfmts());
                let own_outfmts = (read_outfmts.iter().enumerate())
                    .filter(|&(format, _)| kept(format))
                    .map(|(_, outfmt)| outfmt);
                let limit = prep.batch_prefetch.limit();
                (&own_plans[..], call_title_reads(args, own_outfmts, limit))
            };
            let by_other = answers.answers()[answer].by_other;
            let lists = (lists_of(by_other), title_reads);
            let batches = prep.answer_batches(by_other).batches;
            let walk = (&walks[answer], batches, domain, scope_next);
            let (records, reads) = check_answer_reports(prep, (plans, writers), lists, walk)?;
            match stop_error_of(answer) {
                Some(error) => Err(error),
                None => {
                    answer_records.keep(answer, reads, answers.answers().len());
                    Ok(vec![(answer, records)])
                }
            }
        },
    )?;
    // The titles as the formats that stay read them in one call.
    let title_reads = if (0..refusals.len()).any(|format| refusals.refused(format)) {
        let read_outfmts = prep.read_outfmts();
        let live = live_outfmts(&read_outfmts, &*refusals);
        call_title_reads(args, live, prep.batch_prefetch.limit())
    } else {
        title_reads
    };
    // Each answer's check read the titles as its own formats do. The call writes the posts of one
    // reading of them (`call_title_posts`), so where formats of several answers stay, their titles
    // are checked as the call reads them too, as with one answer: a refusal is the call's error,
    // after which each format ends in its run alone (`api::alone`).
    if walked.len() > 1
        && prep
            .database
            .is_some_and(|database| database.seqdb().replaced_titles())
    {
        for (answer, records) in &walked {
            let by_other = answers.answers()[*answer].by_other;
            let batches = prep.answer_batches(by_other).batches;
            let lists = (lists_of(by_other), title_reads);
            check_answer_titles(prep, titles, lists, (&walks[*answer], batches))?;
            check_holder_titles(prep, records, title_reads, (domain, scope_next))?;
        }
    }
    // The throw answers that still stay and whose next round's PSSM reads other letters than the
    // lead walk's (`PssmApart`): the PSSM of each set of the same reads for its formats, whose
    // later rounds search it apart (`RoundOutcome::apart`); where the answer's reads refuse, its
    // formats fail as that refusal, alone or the call's, in the order of their positions.
    PssmApart::of(
        prep,
        (answers, walks, lead),
        domain,
        pssm_refusal.as_ref(),
        refusals,
    )?
    .search_apart(prep, answers, refusals)?;
    // A call of no format has none that fails alone: the refusal of its PSSM stands.
    let stays =
        format_plans.is_empty() || (0..refusals.len()).any(|format| !refusals.refused(format));
    let shown = if answers.answers().len() == 1 {
        // One answer's records are the call's (`ReportedPrefetch::answer_records` holds its reads
        // alone, where its check made them).
        let records = walked.into_iter().next().map(|(_, records)| records);
        answer_records.walked(|_| records.is_some());
        records.unwrap_or_default()
    } else {
        answer_records.with_records(answers.answers().len(), walked)
    };
    // A PSSM read that another sequence answers where LOSAT does not know which, or whose
    // load's texts it does not model (`ListedTitles::pssm_holds`): after the reports'
    // refusals, as NCBI reads the PSSM after the round's reports; not where every format failed
    // alone before it.
    match pssm_refusal {
        Some(refusal) if stays => Err(refusal),
        _ => Ok(((shown, answer_records), title_reads)),
    }
}

/// What the checks of the throw answers of a call keep for the answers' writers, by answer
/// (`ReportedPrefetch::answer_records`, `check_call_reports`): with more than one answer each
/// answer's records (`records_of`), and what the run reads of each rank for the formats of an
/// answer whose check made them (`reads_of`). One vector for both, made only where the call has
/// more than one answer or a check made reads (`keep`), so that a call of one answer whose check
/// made none (one that checks no listed titles, and the default path, where every subject is
/// loaded) holds nothing, and the prefetch is the size it is without the reads (review RVU12E
/// N16: a field of their own made each prefetch that a psiblast or deltablast round keeps 24
/// bytes larger).
#[derive(Default)]
pub(super) struct AnswerRecords(Vec<AnswerChecked>);

/// What the checks of one throw answer's formats keep (`AnswerRecords`): its records (`None` for
/// an answer none of whose formats stays, and with one answer, whose records are the call's,
/// `ReportedPrefetch::shown_records`) and what the run reads of each rank (`None` where every
/// subject is loaded or no format of the call checks the pairwise reports' shown titles).
#[derive(Default)]
struct AnswerChecked {
    records: Option<database::ShownRecords>,
    reads: Option<Box<[RankReads]>>,
}

impl AnswerRecords {
    /// The records of throw answer `answer`'s formats where the call has more than one answer
    /// (`None` inside for an answer none of whose formats stays); `None` where they are the
    /// call's (`ReportedPrefetch::shown_records`): one answer, or a call that checks no listed
    /// titles.
    fn records_of(&self, answer: usize) -> Option<Option<&database::ShownRecords>> {
        (self.0.get(answer))
            .filter(|_| self.0.len() > 1)
            .map(|checked| checked.records.as_ref())
    }

    /// The first throw answer that has records (`records_of`), where the call has more than one.
    fn first_with_records(&self) -> Option<usize> {
        self.0.iter().position(|checked| checked.records.is_some())
    }

    /// What NCBI's run reads of each reported subject of the formats of throw answer `answer`, by
    /// rank (`common::database::RankReads`), for the pairwise reports' checks of their shown
    /// titles (`blast_engine::check_pairwise_shown_titles`); `None` where every subject is
    /// loaded (`common::database::RunReads::reads`). The reports' view borrows it after the call
    /// has moved the prefetch's posts out.
    pub(super) fn reads_of(&self, answer: usize) -> Option<&[RankReads]> {
        self.0.get(answer)?.reads.as_deref()
    }

    /// The entries of the call's `answers` throw answers, made where there are none yet.
    fn entries(&mut self, answers: usize) -> &mut [AnswerChecked] {
        if self.0.is_empty() {
            self.0 = std::iter::repeat_with(AnswerChecked::default)
                .take(answers)
                .collect();
        }
        &mut self.0
    }

    /// Keeps `reads`, what the check of throw answer `answer` (of `answers`) made of each rank:
    /// the entries are made at the first answer that has some, so a call of one answer none of
    /// whose checks made reads (every subject loaded, or no pairwise or archive format) holds none.
    fn keep(&mut self, answer: usize, reads: Option<Vec<RankReads>>, answers: usize) {
        if let Some(reads) = reads {
            self.entries(answers)[answer].reads = Some(reads.into_boxed_slice());
        }
    }

    /// Keeps the records `walked` of the answers whose checks give the call records (by answer)
    /// of a call of `answers` throw answers, more than one, and drops the reads of the others (as
    /// `walked`); returns the records of the first answer that has some, the call's
    /// (`ReportedPrefetch::shown_records`).
    fn with_records(
        &mut self,
        answers: usize,
        walked: Vec<(usize, database::ShownRecords)>,
    ) -> database::ShownRecords {
        let entries = self.entries(answers);
        for (answer, records) in walked {
            entries[answer].records = Some(records);
        }
        for checked in entries.iter_mut() {
            if checked.records.is_none() {
                checked.reads = None;
            }
        }
        let first = entries.iter().find_map(|checked| checked.records.as_ref());
        first.cloned().unwrap_or_default()
    }

    /// Drops the reads of the answers whose checks give the call no records (`walked` is false:
    /// no format of the answer stays; `query_bioseq::per_answer` drops their results), as the
    /// records are kept.
    fn walked(&mut self, walked: impl Fn(usize) -> bool) {
        for (answer, checked) in self.0.iter_mut().enumerate() {
            if !walked(answer) {
                checked.reads = None;
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:411-451
/// A throw answer of a library call (`db_subject::FormatAnswers`, after the lead walk's) whose
/// formats' run makes another next PSSM than the lead walk's run (line RG item X7-2h PR 2, lead
/// item b2p): NCBI makes the PSSM after the round's reports, reading each included subject by its
/// Seq-align id in the scope that those reports left, and the walk of an answer whose run loads one
/// by one (outfmt 8) finds other holders than that of an answer whose run prefetches
/// (`HitLoads::read_after`). Its reads differ where another sequence answers other reads or other
/// letters (`held`, `ListedTitles::pssm_held`), where LOSAT refuses other reads (`refusal`, the
/// answer's own), or where the run passes other reports (`other_passes`, `HitLoads::passes`,
/// where NCBI makes a query's PSSM).
struct PssmApart {
    answer: usize,
    held: database::PssmHeld,
    refusal: Option<anyhow::Error>,
    other_passes: bool,
}

/// The answers of a round's call that are apart from its lead walk (`PssmApart::of`).
struct PssmAparts(Vec<PssmApart>);

impl PssmApart {
    /// The lead walk of the call's throw answers `answers`: the first that has a format that
    /// `refusals` has not refused (the call's first format's where none has).
    fn lead(
        answers: &crate::report::db_subject::FormatAnswers,
        refusals: &crate::report::query_bioseq::HeldRefusals<'_, '_>,
    ) -> usize {
        use crate::report::query_bioseq::FormatRefusals;
        (0..refusals.len())
            .find(|&format| !refusals.refused(format))
            .map_or(crate::report::db_subject::FormatAnswers::FIRST, |format| {
                answers.answer_of(format)
            })
    }

    /// The answers of the call's throw answers `answers` (with their walks `walks`, and the domain
    /// records `domain`) other than the lead walk `lead` that still stay (a format that `refusals` has
    /// not refused) and whose reads of the round's next PSSM differ from those of the lead walk,
    /// which made the PSSM with LOSAT's refusal `lead_refusal`, in their order. None where the
    /// call makes no next PSSM or has one answer: then it compares nothing.
    fn of(
        prep: &ReportPrep<'_, '_>,
        (answers, walks, lead): (
            &crate::report::db_subject::FormatAnswers,
            &[crate::report::db_subject::HitLoads],
            usize,
        ),
        domain: Option<&DomainRecords>,
        lead_refusal: Option<&anyhow::Error>,
        refusals: &crate::report::query_bioseq::HeldRefusals<'_, '_>,
    ) -> Result<PssmAparts> {
        use crate::report::query_bioseq::FormatRefusals;
        let Some(lead_held) = prep.pssm_reads.held() else {
            return Ok(PssmAparts(Vec::new()));
        };
        if answers.answers().len() == 1
            || prep.pssm_making.next.is_none()
            || prep.reports.psi_round.is_none()
        {
            return Ok(PssmAparts(Vec::new()));
        }
        // The reports that each walk's run passes (where NCBI makes a query's PSSM).
        let passed = |walk: &crate::report::db_subject::HitLoads| -> Vec<bool> {
            (0..prep.hit_lists.len())
                .map(|report| walk.passes(report))
                .collect()
        };
        let lead_passed = passed(&walks[lead]);
        let lead_text = lead_refusal.map(|error| format!("{error:#}"));
        let mut apart = Vec::new();
        for (answer, walk) in walks
            .iter()
            .enumerate()
            .filter(|&(answer, _)| answer != lead)
        {
            let stays = (0..refusals.len())
                .any(|format| answers.answer_of(format) == answer && !refusals.refused(format));
            if !stays {
                continue;
            }
            let own = answer_pssm_held(prep, (answers, walks, domain), answer)?;
            let Some((held, refusal)) = own else {
                continue;
            };
            let other_passes = passed(walk) != lead_passed;
            let same = held == *lead_held
                && refusal.as_ref().map(|error| format!("{error:#}")) == lead_text
                && !other_passes;
            if !same {
                apart.push(PssmApart {
                    answer,
                    held,
                    refusal,
                    other_passes,
                });
            }
        }
        Ok(PssmAparts(apart))
    }

    /// LOSAT's refusal of a format whose run makes another next PSSM than the call's lead walk's
    /// run, where its own reads refuse nothing and its run passes other reports.
    fn refusal() -> anyhow::Error {
        anyhow::anyhow!(
            "LOSAT's PSIBLAST: the next round's PSSM of this format's run reads the subjects of other reports by their Seq-align ids than that of the call's first format (its run loads the subjects in other batches), and LOSAT searches one PSSM per round of a call"
        )
    }
}

impl PssmAparts {
    /// The answers apart, each where its run reads: one whose reads refuse fails as that refusal
    /// (and one whose run passes other reports as LOSAT's, `PssmApart::refusal`), alone or the
    /// call's, in the order of its formats' positions (`refusals`); the others' formats, by the
    /// same held reads, get their next PSSM (`PssmMaking::make_apart`), whose later rounds the
    /// round driver searches apart (`RoundOutcome::apart`). A call of no answer apart pays only
    /// the comparison.
    fn search_apart(
        self,
        prep: &ReportPrep<'_, '_>,
        answers: &crate::report::db_subject::FormatAnswers,
        refusals: &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
    ) -> Result<()> {
        use crate::report::query_bioseq::FormatRefusals;
        let mut groups: Vec<(database::PssmHeld, Vec<usize>)> = Vec::new();
        for apart in self.0 {
            if apart.refusal.is_none() && !apart.other_passes {
                match groups.iter_mut().find(|(held, _)| *held == apart.held) {
                    Some((_, members)) => members.push(apart.answer),
                    None => groups.push((apart.held, vec![apart.answer])),
                }
                continue;
            }
            let mut own_refusal = apart.refusal;
            for format in 0..refusals.len() {
                if answers.answer_of(format) == apart.answer && !refusals.refused(format) {
                    let error = own_refusal.take().unwrap_or_else(PssmApart::refusal);
                    refusals.check(format, Err(error))?;
                }
            }
        }
        let Some(io) = prep.reports.psi_round else {
            return Ok(());
        };
        for (held, members) in groups {
            let formats = (0..refusals.len())
                .filter(|&format| {
                    members.contains(&answers.answer_of(format)) && !refusals.refused(format)
                })
                .collect();
            prep.pssm_making.make_apart(
                prep.args,
                (prep.gapped_params, prep.database),
                prep.ranges,
                io,
                (prep.pssm_reads, &held, prep.found_queries()),
                formats,
            );
        }
        Ok(())
    }
}

/// What the reports of the `-outfmt` values `read_outfmts` (the call's, or those of some of its
/// formats, as their writers read the subjects) read of the titles, at the call's limit `limit`
/// (`shared::BatchPrefetch::limit`).
fn call_title_reads<'f>(
    args: &ResolvedBlastpArgs,
    read_outfmts: impl IntoIterator<Item = &'f std::borrow::Cow<'f, [u8]>>,
    limit: Option<i32>,
) -> crate::algorithm::common::database::TitleReads {
    crate::algorithm::common::database::TitleReads::of_outfmts(
        args.app.request_kind(),
        read_outfmts.into_iter().map(|outfmt| {
            crate::report::db_subject::parsed_outfmt(outfmt, args.app.request_kind()).map_or(
                (-1, true),
                |(format, spec)| {
                    let program = crate::blastinput::app::Program::Blastp;
                    let loads = crate::algorithm::common::database::rows_load_subject(
                        spec.as_ref(),
                        program,
                    );
                    (format as i32, loads)
                },
            )
        }),
        limit,
    )
}

/// Whether the run loads the subject of a rank for the call's queries of a range, which are of one
/// batch: the batch's prefetch (`batches`), a report of `format_plans` or the PSSM of one of the
/// queries, which reads the subjects it includes alone (`PssmReads::loaded`). The Seq-annots, the
/// archive and a table of fields that read nothing of a subject load none.
fn loads_subject<'a, 'p, 'q>(
    prep: &'a ReportPrep<'p, 'q>,
    format_plans: &[BlastpReport],
    batches: &'a BatchPrefetch,
) -> impl Fn(Range<usize>, usize) -> bool + use<'a, 'p, 'q> {
    let reports = format_plans.iter().any(|plan| plan.reads_subjects());
    let pssm = std::cell::OnceCell::new();
    move |queries, rank| {
        reports
            || batches.prefetches(queries.start)
            || prep.pssm_making.made
                && pssm
                    .get_or_init(|| prep.pssm_reads.loaded())
                    .range((rank, queries.start)..(rank, queries.end))
                    .next()
                    .is_some()
    }
}

/// The refusals of the reports `format_plans` (the formats of one throw answer of the call, or the
/// call's), whose writers are `writers` (`BlastpReport::found_writers` of those formats: the walk's
/// of `query_bioseq::per_answer`), that those formats' run makes, `reported_lists`: of the titles
/// that they read, of the subjects with parsed Seq-ids, read by that answer's walk `hit_loads`,
/// and of their holders' titles (`check_call_reports`). Returns the records of the holders that
/// the reports write and, for the pairwise reports' checks of their shown titles, what the run
/// reads of each rank (`AnswerRecords::reads_of`).
fn check_answer_reports(
    prep: &ReportPrep<'_, '_>,
    (format_plans, writers): (
        &[BlastpReport],
        &crate::report::query_bioseq::FoundWriters<'_>,
    ),
    (reported_lists, title_reads): (
        &[Option<BlastpHitList>],
        crate::algorithm::common::database::TitleReads,
    ),
    (hit_loads, batches, domain, scope_next): (
        &crate::report::db_subject::HitLoads,
        &BatchPrefetch,
        Option<&DomainRecords>,
        Option<&database::BlastpDatabase>,
    ),
) -> Result<(database::ShownRecords, Option<Vec<RankReads>>)> {
    let ReportPrep {
        args,
        database,
        listed_titles,
        traceback_titles,
        batch_ranges,
        ..
    } = *prep;
    let titles = listed_titles.as_ref().expect("the checks of listed titles");
    let db = database.expect("listed titles are a database's");
    let lists = (reported_lists, title_reads);
    let run_reads = check_answer_titles(prep, titles, lists, (hit_loads, batches))?;
    let reached = |query| {
        let first = crate::algorithm::common::database::batch_first(batch_ranges, query);
        hit_loads.reaches_batch(first, None)
    };
    let loads_subject = loads_subject(prep, format_plans, batches);
    titles.check_loaded_titles(db, reported_lists, hit_loads, &|query, rank| {
        reached(query) && loads_subject(query..query + 1, rank)
    })?;
    // The same reads, for the shown titles that the pairwise reports check apart, each format's
    // (`blast_engine::check_pairwise_shown_titles`; line RG-XT item X7-2h-U12, U10G's KNOWN 1 in
    // BLASTP and psiblast): made where the call has such a format.
    let rank_reads = (prep.format_plans.iter())
        .any(|plan| matches!(plan, BlastpReport::Pairwise(_) | BlastpReport::Archive))
        .then(|| run_reads.reads(|| database::report_pairs(reported_lists)))
        .flatten();
    // For psiblast and rpsblast (`prunes_after_traceback`), Seq-aligns read subjects beyond
    // `-max_target_seqs` before `PruneSeqalign`: refuse any replaced title read before the cut
    // in the batches before the prefetch's stop too, so no round silently reads a bad title into
    // NCBI's header cache: in the batches whose Seq-aligns the run makes
    // (`HitLoads::reaches_batch`).
    for (query, rank) in traceback_titles
        .iter()
        .enumerate()
        .take(reported_lists.len())
        .filter_map(|(query, titles)| Some((query, titles.replaced?)))
    {
        let first = crate::algorithm::common::database::batch_first(batch_ranges, query);
        if hit_loads.reaches_batch(first, None) {
            titles.check_rank_title(db, rank, title_reads)?;
        }
    }
    let domain_records = domain.map_or(&[][..], |domain| domain.records.as_slice());
    // The subjects with parsed Seq-ids that the reports asked for do not write as NCBI
    // (the formats that read a subject's Bioseq need its sequence found by its Seq-align
    // id, which a table of fields that read nothing of the subject does not; outfmt 0 to 5,
    // 13 to 16 and the tables with qcovs join the hits of matching Seq-align ids, which LOSAT does
    // for copies of one record; 13 to 16 and the tables of taxonomy fields write their taxids).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
    // psiblast's PSSM (`-out_pssm`, `-out_ascii_pssm`, and each round's PSSM for the next
    // round) reads the letters of each included subject by its Seq-align id, as those formats
    // do (review 1 of line DBID tabfields, H1). `ListedTitles::pssm_reads` reads those, before
    // the cut, where a PSSM is made; a reported subject that no PSSM reads and no format reads is
    // written as NCBI writes it (a `giim` id in rounds with `6 qseqid`, line DBID pssmrows).
    let (reads, words, tables) = subject_reads(format_plans);
    let shown_records = titles.check_parsed_reports(
        (database, prep.reports.x_run_queries.is_some()),
        reported_lists,
        format_plans.iter().any(|outfmt| outfmt.reads_subjects()),
        reads,
        (hit_loads, domain_records),
        (words, tables, writers),
    )?;
    // The hits that the reports join in the search's order, and the empty handles that the sort of
    // a pairwise report (each format's, `PairwiseReading::with_later`) joins in a hit, of the hits
    // that NCBI's run writes (`HitLoads::joining_hits`), PHI-BLAST's in each pattern occurrence's
    // result. psiblast hands no sort to its formatter (`ResolvedBlastpArgs::sort`).
    let joined = JoinedHits {
        by_previous: (format_plans.iter())
            .any(|outfmt| matches!(outfmt, BlastpReport::Pairwise(_))),
        by_first: format_plans.iter().any(|outfmt| match outfmt {
            BlastpReport::Xml | BlastpReport::Xml2(_) => true,
            BlastpReport::CustomTabular(spec) => spec
                .needs()
                .joins_subjects(crate::blastinput::app::Program::Blastp),
            _ => false,
        }),
    };
    if joined.any() {
        let reading = (format_plans.iter())
            .filter_map(|&plan| pairwise_reading(args, plan))
            .reduce(crate::report::pairwise::PairwiseReading::with_later);
        let found_before = prep
            .psi_found_before
            .as_ref()
            .map(|found| found.found.as_slice());
        titles.check_joined_hits(
            prep.ranges.searched_base,
            (reported_lists, prep.phi),
            (joined, reading),
            |query, result, reading| {
                pairwise_read_order(
                    &titles.parsed,
                    std::slice::from_ref(result),
                    query,
                    prep.engine_counts,
                    reading,
                    found_before,
                )
            },
            (&shown_records, hit_loads),
        )?;
    }
    check_holder_titles(prep, &shown_records, title_reads, (domain, scope_next))?;
    refuse_scoped_records(titles, &shown_records, format_plans, args.program_name())?;
    Ok((shown_records, rank_reads))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
// `db_subject::HitLoads::reaches`)
/// LOSAT's refusal of the listed titles `titles` that the reports `reported_lists` read as
/// `title_reads`, as NCBI's run reads each subject (`shared::RunReads` of the answer's walk and
/// batches, the one form of TBLASTN's, TBLASTX's, BLASTP's and psiblast's checks; line RG-XT item
/// X7-2h-U12, review RVU12A F2): NCBI's application ends at the report whose load throws, and
/// reads nothing of a subject that only the reports after it report, and its Seq-aligns alone of
/// one that no load reads. Returns those reads. Asked with the title reads of an answer's own
/// formats (`check_answer_reports`), and with the call's (`check_call_reports`).
fn check_answer_titles<'r>(
    prep: &ReportPrep<'r, '_>,
    titles: &database::ListedTitles<'_>,
    (reported_lists, title_reads): (
        &[Option<BlastpHitList>],
        crate::algorithm::common::database::TitleReads,
    ),
    (hit_loads, batches): (&'r crate::report::db_subject::HitLoads, &'r BatchPrefetch),
) -> Result<crate::algorithm::common::database::RunReads<'r, fn(usize) -> usize>> {
    let db = prep.database.expect("listed titles are a database's");
    let mut run_reads = crate::algorithm::common::database::RunReads::new(
        hit_loads,
        batches,
        prep.batch_ranges,
        (|rank| rank) as fn(usize) -> usize,
        titles.ranks(),
    );
    titles.check_reported_titles(db, reported_lists, title_reads, |rank| {
        run_reads.of(rank, || database::report_pairs(reported_lists))
    })?;
    Ok(run_reads)
}

/// [`check_answer_titles`] of the titles of the holders `records`, which the reports write in
/// their subjects' places: read as the subjects' own, a domain sequence's from the domain database
/// (`domain`, `scope_next`: `DomainRecords::database_of`).
fn check_holder_titles(
    prep: &ReportPrep<'_, '_>,
    records: &database::ShownRecords,
    title_reads: crate::algorithm::common::database::TitleReads,
    (domain, scope_next): (Option<&DomainRecords>, Option<&database::BlastpDatabase>),
) -> Result<()> {
    let db = prep.database.expect("listed titles are a database's");
    let scoped = (records.scoped.iter()).map(|(rank, _, bioseq)| (rank, bioseq));
    let call = records.call.iter().map(|(rank, bioseq)| (rank, bioseq));
    for (rank, bioseq) in call.chain(scoped) {
        crate::algorithm::common::database::check_reported_title(
            DomainRecords::database_of(domain, *rank, (db, scope_next)).seqdb(),
            bioseq.ordinal(),
            bioseq.record.replaced_title_bytes(),
            title_reads,
            prep.args.program_name(),
        )?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// LOSAT's refusal of a record that the reports of some query batches only write for a subject
/// (`database::ShownRecords::scoped`; line DBID hlb) where a format of the run reads a subject's
/// record by rank for the whole call (`reads_records_by_rank`), which would write one record for
/// every batch. The pairwise report and the query-anchored formats (outfmt 0 to 4) read it by the
/// pair of a query and a subject (`HeldLetters::found_records`, `HeldLetters::subject`,
/// `HitLoads::describes_thrown_in`, `HitLoads::anchored_row_in`), and so do the tables of the ids,
/// titles, lengths and taxonomy names (outfmt 6, 7, 10, the custom ones and the organism report
/// 18, `HeldLetters::batch_holder`); the Seq-align formats and the archive (outfmt 8, 9, 11 and 12)
/// write the subject's own ids, which NCBI's Seq-aligns hold per database sequence without reading
/// a scope. They are not refused. The
/// one place that the later steps of line DBID hlb narrow as each other format reads a subject's
/// record by query.
pub(super) fn refuse_scoped_records(
    titles: &database::ListedTitles<'_>,
    records: &database::ShownRecords,
    format_plans: &[BlastpReport],
    program: &str,
) -> Result<()> {
    match records.scoped.first() {
        Some((rank, _, bioseq)) if reads_records_by_rank(format_plans) => Err(crate::algorithm::common::database::parsed_refusal(
            titles.oid(*rank),
            &format!(
                "has the Seq-align id {}, for which the reports of some query batches only write the record of database sequence {}",
                String::from_utf8_lossy(&bioseq.record.alignment_fasta()),
                bioseq.source,
            ),
            program,
        )),
        _ => Ok(()),
    }
}

/// Whether a format of `format_plans` reads a subject's record by rank for the whole call
/// (`refuse_scoped_records`): BLAST XML (5), XML2 and JSON (13 to 16), which read the names of each
/// rank (`SubjectNameCache`). Not the pairwise report, the query-anchored formats (outfmt 0 to 4),
/// the tables (outfmt 6, 7, 10 and the custom ones), nor the Seq-align formats and the archive (8,
/// 9, 11 and 12). The tables read a subject's record by the pair of a query and the subject
/// (`HeldLetters::batch_holder`), with the taxonomy names of the holders looked up before the
/// report beside each rank's (`database::BlastpDatabase::tabular_names`), and so does the organism
/// report (outfmt 18, `tax_report::SeenRecord::Holder`). The Seq-align writers read the Seq-align
/// id and `use_this_seqid` of the subject's own record (`report::record::SubjectNames::record`),
/// which a record of some query batches never replaces (`ShownRecords::call` only does), and NCBI's
/// Seq-aligns hold the ids of the database sequence of the search, not of a scope's record.
pub(super) fn reads_records_by_rank(format_plans: &[BlastpReport]) -> bool {
    format_plans.iter().any(|outfmt| match outfmt {
        BlastpReport::Pairwise(_)
        | BlastpReport::Text(OutputFormat::Tabular | OutputFormat::TabularWithComments)
        | BlastpReport::CustomTabular(_)
        | BlastpReport::Seqalign(_)
        | BlastpReport::Archive => false,
        BlastpReport::Text(_) | BlastpReport::Xml | BlastpReport::Xml2(_) => true,
    })
}

/// The domain database's records of a call: the subjects whose Seq-align id NCBI's scope finds in
/// it, and a domain section's subjects that the scope asks `-db`'s loader for (asked with whether
/// the call's report is in the batch's last report, made after NCBI drops the batch, a query of
/// the batch's trailing joined run, `BlastpReports::made_after_drop`, and with the query records
/// of the batch's scope at its prefetch, `ListedTitles::section_shown`). The domain loader's loads
/// of both go to the run's record (`DroppedQueries::note_domain_loads`), which the end of a run's
/// one batch checks its dropped queries against. With them, the ranks of a domain section's
/// subjects whose `-db` load throws and after which NCBI's run of each format of the call alone
/// goes on (`database::SectionShown`).
fn call_domain_records(
    prep: &ReportPrep<'_, '_>,
    (listed_titles, reported_lists): (
        &Option<database::ListedTitles<'_>>,
        &[Option<BlastpHitList>],
    ),
    call_reads: &mut crate::report::db_subject::CallReads,
) -> Result<(Option<DomainRecords>, Vec<usize>)> {
    let (args, reports) = (prep.args, prep.reports);
    let (database, batch_prefetch) = (prep.database, prep.batch_prefetch);
    let last_report = reports.made_after_drop(prep.ranges);
    // A domain section's `-db`, whose loader the scope asks after the domain database's.
    let scope_next = reports
        .domain_results
        .and_then(|results| results.scope_next);
    // A section is one query's, of the round's batch, whose scope the call's reports give
    // (`BlastpReports::scope_records`).
    let section_scope = || {
        let span = (prep.batch_ranges.iter())
            .find(|span| span.contains(&0))
            .cloned()
            .unwrap_or(0..1);
        prep.batch_scope(&span, false)
    };
    let mut caught = Vec::new();
    // The domain records, then the caught ranks that the match gives (`caught`).
    Ok((
        match (
            args.delta
                .as_deref()
                .and_then(super::DeltaRun::scope_domain),
            &listed_titles,
        ) {
            (Some(side), Some(titles)) => {
                // The PSSMs' reads, also of the subjects without parsed Seq-ids that the walk does
                // not take (`PssmReads::domain_reads`).
                let after = if prep.pssm_making.made {
                    prep.pssm_reads.domain_reads(reported_lists.len())
                } else {
                    Vec::new()
                };
                let mut loads = Vec::new();
                let mut shown = titles.domain_shown(
                    reported_lists,
                    (&call_reads.prefetched, &after),
                    (
                        side.database(),
                        database.expect("listed titles are a database's"),
                    ),
                    &mut loads,
                    (side.answers(), batch_prefetch),
                    last_report,
                )?;
                titles.describe_shown(
                    (&mut shown.0, false),
                    reported_lists,
                    (
                        side.database(),
                        database.expect("listed titles are a database's"),
                    ),
                    side.answers(),
                )?;
                args.dropped_queries.note_domain_loads(loads);
                (!shown.0.is_empty() || !shown.1.is_empty())
                    .then(|| DomainRecords::of(side, shown, reported_lists, call_reads))
            }
            // A domain section, whose subjects the scope asks `-db`'s loader for where the domain
            // loader serves no Bioseq for them (`ListedTitles::section_shown`): the walk of the
            // section's own loads is the domain database's as before.
            (None, Some(titles)) => match scope_next {
                Some((main, answers)) => {
                    let mut loads = Vec::new();
                    let (mut records, section_caught) = titles.section_shown(
                        reported_lists,
                        (database.expect("listed titles are a database's"), main),
                        &mut loads,
                        (answers, batch_prefetch),
                        (last_report, &section_scope),
                    )?;
                    titles.describe_shown(
                        (&mut records, true),
                        reported_lists,
                        (database.expect("listed titles are a database's"), main),
                        answers,
                    )?;
                    args.dropped_queries.note_domain_loads(loads);
                    caught = section_caught;
                    (!records.is_empty()).then_some(DomainRecords {
                        side: None,
                        records,
                        ordinals: Vec::new(),
                    })
                }
                None => None,
            },
            _ => None,
        },
        caught,
    ))
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299 (cited at
// `report_values`: a round's reports, then the PSSM for the next round)
/// The call's PSSMs (`psi_round::PssmMaking`), made after its walk of the loads `hit_loads`
/// answered their reads by the subjects' Seq-align ids (`ListedTitles::pssm_holds`, which gives
/// the reads that another sequence answers its letters): `-out_pssm`'s into `files`. Returns
/// LOSAT's refusal of a read that it does not make as NCBI, for after the reports' refusals.
fn make_pssms(
    prep: &ReportPrep<'_, '_>,
    (hit_loads, domain): (
        &crate::report::db_subject::HitLoads,
        Option<(&database::BlastpDatabase, Vec<(usize, u32)>)>,
    ),
    files: &mut Option<PssmFiles>,
) -> Result<Option<anyhow::Error>> {
    let refusal = match (
        prep.pssm_making.made,
        prep.listed_titles.as_ref(),
        prep.database,
    ) {
        (true, Some(titles), Some(database)) => titles.pssm_holds(
            database,
            prep.pssm_reads,
            (
                hit_loads,
                domain.as_ref().map(|(db, held)| (*db, held.as_slice())),
            ),
            prep.batch_prefetch,
        )?,
        _ => None,
    };
    // NCBI makes a query's PSSM only where its run passes the query's report
    // (`HitLoads::passes`).
    let passes = |query: usize| hit_loads.passes(query);
    prep.pssm_making.make(
        prep.args,
        (prep.contexts, prep.gapped_params, prep.database),
        prep.ranges,
        prep.reports.psi_round,
        (prep.pssm_reads, prep.found_queries(), &passes),
        files,
    )?;
    Ok(refusal)
}

/// Refuse, before any format of the call is written, what LOSAT does not report as NCBI does:
/// with outfmt 1 to 4 of a `-subject` search, a query whose own record is one of the subjects and
/// whose query-anchored section NCBI aborts on (the error is that abort's); and with outfmt 1 to
/// 4 of a database search, or outfmt 0 to 4 with the queries' ids, a reported sequence that shows
/// a query's id of the batch that reports it. `rows_of` makes the rows of a window of queries,
/// where the call has not made every row before (`pairwise_hits`); `prefetched` gives each throw
/// answer of the call (`ReportedPrefetch::answers`) and the holders' records that its reports
/// write for subjects (`ReportedPrefetch::records_of`), whose display ids the refusals of display
/// ids read (`ListedTitles::refuse_display_ids`). The check of the generated ids judges each
/// format as its command line alone (`refusals`, the call's formats: line RG item X7-2h), each
/// throw answer of the call apart with its records (`query_bioseq::per_answer`), the rest the
/// call's. `dropped` is the refusal of the call's XML2 and JSON reports made
/// after NCBI dropped the call's queries (`prefetch_call`: `refuse_dropped_loads`,
/// `refuse_dropped_hits`), made once before: each walk of those reports' writers
/// (`FoundWriter::Structured`) ends with it, after their refusals here, as their command lines
/// alone check it after these (review RV2H-1 A3), so such a format fails alone where its contract
/// says so and the others go on.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1412
pub(super) fn refuse_unreportable(
    prep: &ReportPrep<'_, '_>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    prefetched: &ReportedPrefetch,
    (refusals, dropped): (
        &mut crate::report::query_bioseq::HeldRefusals<'_, '_>,
        Option<anyhow::Error>,
    ),
) -> Result<()> {
    let ReportPrep {
        args,
        reports,
        ranges,
        query_records,
        query_batches,
        database,
        listed_titles,
        finds_queries,
        subject_seen,
        subject_records,
        subject_titles,
        records_parsed,
        format_plans,
        hit_lists,
        pairwise_hits,
        psi_found_before,
        ..
    } = *prep;
    // Outfmt 1 to 4 of a psiblast `-subject` search (blastp writes each hit as its own sequence,
    // which is no row of a query's section): a query whose own record is one of the subjects
    // (`-parse_deflines`) and whose query-anchored section NCBI BLAST+ aborts on is refused
    // before any format of the call is written (`pairwise::blastp_section_aborts`; line RG T3a,
    // PD-LOSAT-NCBI-DEFECTS rule 3): in a block search (`x_query_block_plan`), the call of the
    // query's block, after the bytes of the blocks before (`run_call`; NCBI's own bytes before its
    // abort depend on its buffers, so no prefix is NCBI's). The formats 1 to 4 merge one section
    // (their views differ in the letters they show).
    let anchored_view = format_plans.iter().find_map(|outfmt| match outfmt {
        BlastpReport::Pairwise(view)
            if *view != crate::report::pairwise::PairwiseView::Pairwise =>
        {
            Some(*view)
        }
        _ => None,
    });
    // The subjects with parsed Seq-ids by subject index, whose hits the reports join
    // (`db_subject::rank_joins_in_hit`): the database's, else the `-subject` records'.
    let parsed = listed_titles
        .as_ref()
        .map_or(records_parsed, |titles| titles.parsed.as_slice());
    // A query whose scope finds its own Bioseq, or another query's, for a reported subject of a
    // database search (line RG item X7-3, `ListedTitles::found_at`) or for a `-subject` record
    // (line RG-XT item X7-6, `subject_seen`): the section's writer reads the found query's record
    // in that subject's place (`HeldLetters::found_records`), and so do the models below
    // (`HeldLetters::found_section_records`), both of the call's `CallFinds` (one producer,
    // review rvM70 M1); asked only where the scope finds some reported subject (`finds_queries`).
    let finds = CallFinds::of(
        listed_titles.as_ref(),
        (subject_seen, records_parsed),
        finds_queries,
    );
    let own_found = finds.and_then(CallFinds::listed);
    let found_at = |query: usize, rank: usize| finds?.found_at(query, rank);
    let found_records = |q_idx: usize| {
        HeldLetters::found_section_records(
            q_idx,
            hit_lists.get(q_idx).and_then(Option::as_ref),
            finds.map(|_| &found_at as &dyn Fn(_, _) -> _),
            args.show_gis,
        )
    };
    // The subjects whose description lines the reports of query `q_idx` show, by rank (outfmt 0
    // to 4): the union over the call's pairwise formats of
    // `pairwise::blastp_described_subjects` of the rows that the reports read (sorted by the
    // format's `-sorthits`, none in psiblast and rpsblast; psiblast's round after the first shows
    // the HSPs of its two-part table, `psiblast_round`). Each such line looks its title up again
    // by the subject's display id (`ParsedSubject::display_id`), which the refusals below ask
    // for, only for a query that reports a subject whose display id its batch has. Of the
    // pairwise formats where `pairwise`, of the query-anchored ones where `anchored` (the
    // formats of a walk of `query_bioseq::per_format`, below).
    let pairwise_views: Vec<crate::report::pairwise::PairwiseView> = format_plans
        .iter()
        .filter_map(|outfmt| match outfmt {
            BlastpReport::Pairwise(view) => Some(*view),
            _ => None,
        })
        .collect();
    let listed_parsed = listed_titles
        .as_ref()
        .map_or(&[][..], |titles| titles.parsed.as_slice());
    let described = |(pairwise, anchored): (bool, bool), q_idx: usize| -> Result<Vec<u32>> {
        let rows = query_rows(pairwise_hits, rows_of, q_idx)?;
        let mut described: Vec<u32> = Vec::new();
        for &view in &pairwise_views {
            let asked = match view {
                crate::report::pairwise::PairwiseView::Pairwise => pairwise,
                crate::report::pairwise::PairwiseView::QueryAnchored { .. } => anchored,
            };
            if !asked {
                continue;
            }
            for s_idx in
                described_subjects(view, args, &rows, listed_parsed, psi_found_before, q_idx)
            {
                if !described.contains(&s_idx) {
                    described.push(s_idx);
                }
            }
        }
        Ok(described)
    };
    // Each format of the call is checked as its command line alone (line RG item X7-2h,
    // `query_bioseq::per_format`; lead answer L8, step 5b): one walk of the writers `writers` makes
    // the refusals below in the order of a format's command line alone (the merge of a
    // query-anchored section, the abort of a query's own section, the generated ids, the display
    // ids of the queries), so a format refuses only where its command line alone refuses and the
    // call's error under `FailsCall` is the first refused format's alone (lead answer Q1). Each is
    // a writer's refusal: only the pairwise and query-anchored formats make the first two and the
    // last (the walk of the other writers passes them); the refusal of the XML2 and JSON reports
    // made after the drop (`dropped`) is theirs alone, after the others. Nothing is walked where
    // none of them can refuse (below).
    // A psiblast or deltablast database search (blastp and rpsblast write each hit as its own
    // sequence: `GeneratedIdCheck::of` makes no check) whose queries are read without
    // `-parse_deflines` (line RG item X7, decision XT-X7-1b; T3a review 2 D2 and D1, PS15a-1,
    // PS15a-2): a reported database sequence whose Seq-align id is the generated id (`lcl|Query_N`,
    // or the local id of a PSSM's query) of a query of the batch that reports it (in outfmt 5,
    // whose scope NCBI's formatter keeps, of the run) is that query's own Bioseq for NCBI's scope,
    // which shows the query's title and letters in its place where a report reads them, can abort
    // on its query-anchored merge, and in psiblast makes the next round's PSSM, or the one it
    // saves, from its letters (as LOSAT's PSSM reads them, `psi_round::SubjectKeys::letters`, line
    // RG-XT item X7-2d): the batch's check (`report::query_bioseq::check`, HSP by HSP, against
    // `ReportPrep::batch_scope`, the prefetch's scope) refuses where a report differs for it
    // (`FoundWriters::generated_effect`; the Seq-annots, the archive, tables of fields that read
    // nothing of it, or only an id, letters and a length that are its own where the found query's
    // record has them, and the organism report of a sequence without a taxid are NCBI's bytes), and
    // one whose description line shows such an id as its display id (outfmt 0 to 4: NCBI shows the
    // query's title there, `ListedTitles::refuse_display_ids`). Under `-parse_deflines` (or a PSSM
    // query shown with its ids) the scopes of the batches refuse
    // (`ListedTitles::refuse_ids_of_queries`, and below by the display id). A `-subject` search
    // cannot meet it: without `-parse_deflines` the subjects are `lcl|Subject_N`, and with it a
    // subject with a query's id is the reader's refusal (`id_scope`) unless it is the query's own
    // record (the abort above). Both refusals of a generated id fail its batch
    // (`ErrorAfterBatchReports` of the batch's first query): the reports of the batches before are
    // written first, as NCBI formats batch by batch (review 1 of X7-1, S5; review 2, S4); in a
    // psiblast round after the first, after the earlier rounds' output. In psiblast's block search
    // the block that reports such a sequence fails, after the reports of the blocks before, as the
    // search of all queries does (`run_one_block`, `XBlockFailure`).
    let check = GeneratedIdCheck::of(prep);
    let call_writers;
    let writers = match &check {
        Some(check) => &check.writers,
        // Without the check of the generated ids the walk refuses only by a query-anchored
        // format's merge or section (`anchored_view`) and by the display ids of the queries whose
        // ids the reports show (`listed_titles` with `reports.query_scopes`), each with a
        // pairwise or query-anchored format, and by the refusal of the XML2 and JSON reports
        // made after the drop (`dropped`): where the call has none of these, no walk refuses,
        // so none is made, nor the call's writers (no heap where nothing is refused).
        None if dropped.is_none()
            && (pairwise_views.is_empty()
                || (anchored_view.is_none()
                    && (listed_titles.is_none() || reports.query_scopes.is_none()))) =>
        {
            return Ok(())
        }
        None => {
            call_writers = BlastpReport::found_writers(args, format_plans, reports.psi_round);
            &call_writers
        }
    };
    let taxdb_found = database.is_some_and(database::BlastpDatabase::taxdb_found);
    // Each format of the call is checked as its command line alone (line RG item X7-2h,
    // `query_bioseq::per_format`): the walk of the reports `writers` refuses or passes; it joins
    // nothing (`Vec<()>`). Its description lines are those of its pairwise and query-anchored
    // formats (every query-anchored view sorts the hits alike, `PairwiseView::report_sort`, so
    // the call's views of a kind stand for each of them).
    let mut dropped = dropped.map(crate::report::query_bioseq::SharedRefusal::of);
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk,
                (answer, _): (usize, &dyn Fn(usize) -> bool)|
     -> Result<Vec<()>> {
        use crate::report::query_bioseq::FoundWriter;
        let (held, scoped) = prefetched.records_of(answer);
        let pairwise =
            (writers.writers.iter()).any(|writer| matches!(writer, FoundWriter::Pairwise));
        let anchored =
            (writers.writers.iter()).any(|writer| matches!(writer, FoundWriter::Anchored));
        // Outfmt 1 to 4 of an `-ungapped` search that shows an HSP of length 0: the merge of NCBI's
        // query-anchored section can crash on it (`empty_alignments::refuse_merge_frees`), unless
        // the search ends with an exception first (`-subject`'s mapper).
        if let Some(view) = anchored_view.filter(|_| anchored) {
            super::empty_alignments::refuse_merge_frees(
                view,
                args.sort,
                args.num_alignments,
                hit_lists,
                pairwise_hits.as_deref().map(Vec::as_slice),
                rows_of,
                subject_titles,
                (parsed, &found_records),
                super::empty_alignments::subject_start_exception(
                    hit_lists,
                    ranges.subject_placements,
                    (query_records, subject_records),
                    database.is_none(),
                )
                .is_some(),
            )?;
        }
        // Outfmt 1 to 4 of a database search likewise, for a query whose scope finds its own Bioseq
        // for a reported subject (`own_found`: that subject's rows in the query's section are the
        // query's, `HeldLetters::found_is_query`), whose own record may find no Bioseq. A hit shown
        // as its own sequence is no row of the query.
        if let (Some(view), true) = (
            anchored_view.filter(|_| anchored && !args.shows_own_records()),
            args.parse_deflines,
        ) {
            for (q_idx, record) in query_records.iter().enumerate() {
                // A `-subject` record that the scope finds as a query is that query's own Bioseq
                // where the find is the query itself (`FoundFrom::of_with_own`, line RG-XT item
                // X7-6).
                let is_query = |s_idx: u32| match own_found {
                    Some(titles) => titles
                        .found_at(q_idx, s_idx as usize)
                        .is_some_and(|(_, own)| own),
                    None => subject_records.get(s_idx as usize).is_some_and(|subject| {
                        crate::report::query_anchored::subject_is_query_record(
                            record,
                            subject,
                            subject_seen.of_with_own(q_idx, s_idx),
                        )
                    }),
                };
                let asked = match database {
                    None => crate::report::query_anchored::subject_section_asked(
                        record,
                        finds_queries,
                        || reports_own(hit_lists.get(q_idx).and_then(Option::as_ref), is_query),
                    ),
                    Some(_) => {
                        own_found.is_some()
                            && reports_own(hit_lists.get(q_idx).and_then(Option::as_ref), is_query)
                    }
                };
                if !asked {
                    continue;
                }
                let rows: std::borrow::Cow<'_, [PairwiseHit]> = match pairwise_hits.as_deref() {
                    Some(hits) => std::borrow::Cow::Borrowed(hits.as_slice()),
                    None => std::borrow::Cow::Owned(rows_of(q_idx..q_idx + 1)?),
                };
                let found = found_records(q_idx);
                let aborts = crate::report::pairwise::blastp_section_aborts(
                    view,
                    args.sort,
                    args.num_alignments,
                    q_idx,
                    &rows,
                    subject_titles,
                    (parsed, crate::report::pairwise::FoundRecords::new(&found)),
                    is_query,
                    |_| crate::report::query_anchored::SeqKey::Query,
                )?;
                if aborts {
                    return Err(crate::report::query_anchored::aborted_section(
                        record.seq_loc_believed(),
                        args.formatter_app().name(),
                    ));
                }
            }
        }
        if let Some(check) = &check {
            for batch in query_batches {
                check.batch(writers, batch, batch.searched.clone(), |queries| {
                    if !(pairwise || anchored) {
                        return Ok(());
                    }
                    // The scope is made where the check first asks for it (a sequence with a
                    // local display id), as the Seq-align check makes it, not for every batch
                    // (XT-X7-1y).
                    let none = crate::seqid::relation::QueryIndex::default();
                    // Beside outfmt 5, whose scope holds the run's queries, the description
                    // lines' holds the batch's alone (line RG item X7-2h).
                    let scopes = prep.batch_scopes();
                    let own = std::cell::OnceCell::new();
                    let batch_scope = |_: usize| {
                        crate::algorithm::common::database::DisplayIdScope::of_batch(
                            match queries {
                                crate::blastinput::query_batch::BatchQueries::Generated(_)
                                    if scopes.xml =>
                                {
                                    own.get_or_init(|| {
                                        BatchScopes {
                                            xml: false,
                                            ..scopes
                                        }
                                        .batch_scope(&batch.searched, true)
                                    })
                                }
                                crate::blastinput::query_batch::BatchQueries::Generated(
                                    generated,
                                ) => generated.scope(),
                                crate::blastinput::query_batch::BatchQueries::Shown(_) => &none,
                            },
                        )
                    };
                    held_records(held, scoped).try_for_each(|held| {
                        check.titles.refuse_display_ids(
                            hit_lists,
                            batch.searched.clone(),
                            batch_scope,
                            (true, &held),
                            |q_idx| described((pairwise, anchored), q_idx),
                        )
                    })
                })?;
            }
        }
        // Outfmt 0 to 4 of a database search with queries whose ids the reports show
        // (`-parse_deflines`, a PSSM query with its ids): a sequence whose description line shows a
        // query's id of the batch that reports it as its display id (`gi|779|lcl|abc` and a query
        // `lcl|abc`), where NCBI shows the query's title (review 3 of line RG T3a, D1): refused here
        // with the refusals above, before any format is written
        // (`ListedTitles::refuse_display_ids_of_queries`; by its Seq-align id where the reports
        // resolve it, `ListedTitles::refuse_ids_of_queries`), except where the pairwise report or
        // the query-anchored formats (whose description tables are the pairwise report's) show the
        // line, which write that title or the found query's record
        // (`ListedTitles::described_records`, `found_records`, line RG item X7-3). It runs in the
        // search of all queries, as the refusal above: before any byte of the call, in a psiblast
        // round after the first after the earlier rounds' output.
        if let (true, Some(titles), Some(scopes)) = (
            pairwise || anchored,
            listed_titles.as_ref(),
            reports.query_scopes,
        ) {
            held_records(held, scoped).try_for_each(|held| {
                titles.refuse_display_ids_of_queries(
                    hit_lists,
                    scopes,
                    (&held, taxdb_found),
                    |q_idx| described((pairwise, anchored), q_idx),
                )
            })?;
        }
        // The refusal of the XML2 and JSON reports made after the drop (`dropped`), theirs alone.
        // `per_format` keeps the error of a walk of one writer alone (the one live format, or a
        // format alone).
        if let Some(refusal) = dropped.as_mut().filter(|_| {
            (writers.writers.iter()).any(|writer| matches!(writer, FoundWriter::Structured))
        }) {
            return Err(match writers.writers.len() {
                1 => refusal.own(),
                _ => refusal.copy(),
            });
        }
        Ok(Vec::new())
    };
    crate::report::query_bioseq::per_answer(writers, &prefetched.answers, refusals, walk)?;
    Ok(())
}

/// The holders' records by rank (ascending) that the refusals of display ids read
/// (`refuse_unreportable`, `ListedTitles::refuse_display_ids`): the call's (`call`), then, for
/// each record that the reports of some query batches only write (`scoped`, line DBID hlb), the
/// call's with that one in its subject's place. So every record that some report writes is checked
/// against the ids of every query, those of the batches that write it among them (LOSAT refuses
/// where any matches); nothing more where the call's reports are of one query batch.
pub(super) fn held_records<'h>(
    call: &'h [(usize, crate::report::shown_bioseq::ShownBioseq)],
    scoped: &'h [(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
) -> impl Iterator<Item = std::borrow::Cow<'h, [(usize, crate::report::shown_bioseq::ShownBioseq)]>> + 'h
{
    std::iter::once(std::borrow::Cow::Borrowed(call)).chain(scoped.iter().map(
        |(rank, _, bioseq)| {
            let mut held = call.to_vec();
            let at = held.partition_point(|&(held_rank, _)| held_rank < *rank);
            held.insert(at, (*rank, bioseq.clone()));
            std::borrow::Cow::Owned(held)
        },
    ))
}

/// The check of line RG item X7 of a database search whose queries are read without
/// `-parse_deflines` (`refuse_unreportable`, which says what it refuses), made once for a call
/// from its `ReportPrep`: the reports' writers as the check sorts them
/// (`BlastpReport::found_writers`), whether the run finds a taxonomy database, whether its loads
/// write that database's texts, whether the found query's
/// record is compared with the sequence (a FASTA query's, not the PSSM's of `-in_pssm`), and the
/// letters of the sequence compared last.
/// `None` where the reports show the queries' ids (`-parse_deflines`, a PSSM query shown with its
/// ids), the subjects are not a database's listed ones, or the reports show each as its own
/// sequence (`ResolvedBlastpArgs::shows_own_records`).
struct GeneratedIdCheck<'p, 'a, 'o> {
    prep: &'p ReportPrep<'a, 'o>,
    titles: &'p database::ListedTitles<'a>,
    writers: crate::report::query_bioseq::FoundWriters<'static>,
    taxdb: bool,
    load_texts: bool,
    compares: bool,
    /// The letters of the sequence compared last: the check runs HSP by HSP (review 2 of X7-1,
    /// N2), and a sequence's HSPs are checked one after another.
    letters: std::cell::RefCell<Option<(u32, Option<Vec<u8>>)>>,
}

impl<'p, 'a, 'o> GeneratedIdCheck<'p, 'a, 'o> {
    fn of(prep: &'p ReportPrep<'a, 'o>) -> Option<Self> {
        let (None, Some(titles), false) = (
            prep.reports.query_scopes,
            prep.listed_titles.as_ref(),
            prep.args.shows_own_records(),
        ) else {
            return None;
        };
        let (args, database) = (prep.args, prep.database);
        let format_plans = prep.format_plans;
        let writers = BlastpReport::found_writers(args, format_plans, prep.reports.psi_round);
        let taxdb = database.is_some_and(database::BlastpDatabase::taxdb_found);
        let load_texts = database.is_some_and(database::BlastpDatabase::loads_write_texts);
        // The found query's record is compared with the sequence where it is a FASTA query's (not
        // the PSSM's of `-in_pssm`): the scope's records are the input records, whole under
        // `-query_loc` too, as NCBI's reader adds the whole record to its scope and searches its
        // range (`blast_fasta_input.cpp:395, 458-460`).
        let compares = prep.in_pssm().is_none();
        Some(Self {
            prep,
            titles,
            writers,
            taxdb,
            load_texts,
            compares,
            letters: std::cell::RefCell::new(None),
        })
    }

    /// The check of the reported sequences of the searched queries `searched` of `batch`
    /// (`ListedTitles::refuse_generated_ids`, against the batch's scope, `ReportPrep::batch_scope`),
    /// for the reports `writers` (the call's, or some of them: `query_bioseq::per_format`), then
    /// `then` with the batch's generated ids (the same scope, made once: review 2 of X7-1, N3): a
    /// refusal of a report fails the batch (`ErrorAfterBatchReports` of its first query).
    fn batch(
        &self,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        batch: &RangedBatch,
        searched: Range<usize>,
        then: impl FnOnce(&crate::blastinput::query_batch::BatchQueries<'_>) -> Result<()>,
    ) -> Result<()> {
        let prep = self.prep;
        let records = prep.scope_records(&batch.searched, true);
        let found = |subject: &crate::report::db_subject::ParsedSubject,
                     ordinal: u32,
                     ranges: &[Range<usize>],
                     need_letters: bool| {
            let (Some(database), Some(record)) = (
                prep.database.filter(|_| self.compares),
                crate::report::query_bioseq::found_record(subject, records),
            ) else {
                return crate::report::query_bioseq::FoundMatch::default();
            };
            if !need_letters {
                return crate::report::query_bioseq::compare_found_length(
                    record.sequence.len(),
                    crate::report::query_bioseq::found_length(database.seqdb(), ordinal),
                    ranges,
                );
            }
            let mut last = self.letters.borrow_mut();
            if last
                .as_ref()
                .is_none_or(|(compared, _)| *compared != ordinal)
            {
                *last = Some((
                    ordinal,
                    crate::report::query_bioseq::found_letters(database.seqdb(), ordinal),
                ));
            }
            crate::report::query_bioseq::compare_found_letters(
                &record.sequence,
                record.sequence.len(),
                last.as_ref().and_then(|(_, letters)| letters.as_deref()),
                ranges,
            )
        };
        let no_record = |_: usize| None;
        let run = crate::report::query_bioseq::SeenRun {
            can_show: false,
            known: 0..0,
            record: &no_record,
            skipped: &crate::report::query_bioseq::no_skipped,
            protein: true,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: self.taxdb,
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-365,490-496
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
            // Nothing loads a found sequence: not the reports' reads and the batches' prefetches
            // (step 0 of line RG item X7-2a-2, `CallReads::found`, `PrefetchQueries::finding`),
            // nor the next or saved PSSM of psiblast and deltablast, which reads the found
            // query's letters (line RG-XT item X7-2d, `PssmReads::after_reads`).
            loads_found: false,
            load_texts: self.load_texts,
            found: &found,
            other_batches: None,
        };
        let scope = || prep.batch_scope(&batch.searched, true);
        let batch_scopes = prep.batch_scopes();
        let record = |item: usize| batch_scopes.found_record(&batch.searched, item);
        let queries = crate::blastinput::query_batch::BatchQueries::Generated(
            crate::blastinput::query_batch::GeneratedQueries::new(
                &scope,
                None,
                batch_scopes.generated_batch(&batch.searched),
            )
            .with_records(&record, true),
        );
        let fail = |error| {
            anyhow::Error::new(crate::blastinput::app::ErrorAfterBatchReports::of_batch(
                batch.searched.start,
                error,
            ))
        };
        self.titles
            .refuse_generated_ids(prep.hit_lists, searched, &queries, &run, |key, hsp| {
                prep.engine_counts.num_ident(key, hsp.num_ident)
            })
            .map_err(fail)?;
        then(&queries).map_err(fail)
    }
}

/// The engine counts of a call, PHI-BLAST's (`phi`) or another's (`EngineCounts::of_call`: the
/// one place that makes them), after its recount (`recount_of_call` of its final lists
/// `hit_lists`, `letters` and `searched_other_letters` as there): what every reader of the call's
/// counts reads (`ReportValues::engine_counts`), the holders' recount adding to them
/// (`HeldLetters::recounted`). An RPS search (`rps`) replaced counts of its own before
/// (`EngineCounts::take_replaced`).
pub(super) fn recounted_call_counts(
    (phi, rps): (bool, bool),
    hit_lists: &mut [Option<BlastpHitList>],
    letters: (
        ShownQueries<'_>,
        ShownSubjects<'_>,
        crate::config::ScoringMatrix,
    ),
    searched_other_letters: bool,
) -> EngineCounts {
    let mut engine_counts = EngineCounts::of_call(phi);
    if rps {
        engine_counts.take_replaced(hit_lists);
    }
    recount_of_call(
        phi,
        hit_lists,
        letters,
        (searched_other_letters, None),
        &mut engine_counts,
    );
    engine_counts
}

/// `recount_shown_identities` of a call (`letters`: its queries' and subjects' letters that the
/// reports read, and the matrix; `counted`: whether its search read other letters, and the
/// holders' letters): PHI-BLAST's (`phi`), whose rows show the gap character past the end of a
/// sequence's letters, or another program's. The one place that picks the recount's form, for the
/// call's recount and the holders' (`HeldLetters::recounted`).
fn recount_of_call(
    phi: bool,
    hit_lists: &mut [Option<BlastpHitList>],
    (queries, subjects, matrix): (
        ShownQueries<'_>,
        ShownSubjects<'_>,
        crate::config::ScoringMatrix,
    ),
    counted: (
        bool,
        Option<(&HeldLetters, &crate::blastinput::seq_range::Placements)>,
    ),
    engine_counts: &mut EngineCounts,
) {
    match (phi, counted.1.is_some()) {
        (true, true) => recount_shown_identities::<true, true>(
            hit_lists,
            queries,
            subjects,
            matrix,
            counted,
            engine_counts,
        ),
        (true, false) => recount_shown_identities::<true, false>(
            hit_lists,
            queries,
            subjects,
            matrix,
            counted,
            engine_counts,
        ),
        (false, true) => recount_shown_identities::<false, true>(
            hit_lists,
            queries,
            subjects,
            matrix,
            counted,
            engine_counts,
        ),
        (false, false) => recount_shown_identities::<false, false>(
            hit_lists,
            queries,
            subjects,
            matrix,
            counted,
            engine_counts,
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121 (cited at
// `restore_displayed_o`; the rows read the Bioseq that the scope gives for the Seq-align id)
/// The letters and lengths of the holders whose records the reports write for subjects
/// (`ReportedPrefetch::shown_records`, line DBID hr-2), by the subject's rank: NCBI's formatters
/// read the holder's Bioseq for the subject's Seq-align id, so the rows show the holder's letters
/// at the Seq-align's coordinates (`report::row_letters::shown_subject_row`: the gap residue past
/// its end), the counts made on them are counted again (`HeldLetters::recounted`), and the lengths
/// written are the holder's (`slen`, `Hit_len`, `len`, `Length=`). The Seq-aligns keep the
/// search's counts (`EngineCounts`). Likewise, by the pair of a query and a subject's rank, the
/// letters of the query whose Bioseq the scope finds for the subject in that query's reports
/// (line RG item X7-2b, `report::query_bioseq::FoundShown`; decision XT-X7-2c: the one row builder
/// on the found letters), which come before a holder's. Empty where no report writes a holder's
/// or a found query's record.
#[derive(Default)]
pub(super) struct HeldLetters {
    /// By rank, ascending: the holder's residues between two sentinels, as the rows read them at
    /// the subject's ranges (up to their end, `holders`), and its length
    /// (`EncodedProtein::aa_len`, which the reports write).
    held: Vec<(u32, EncodedProtein)>,
    /// By (call's query, rank), ascending: the found query's residues, as `held`, or those of the
    /// holder that the reports of that query's batch only write for the subject (a batch holder,
    /// `batch_pairs`, line DBID hlb).
    found: Vec<((u32, u32), EncodedProtein)>,
    /// The found queries' and batch holders' records of the pairs of `found` (and the records of
    /// the subjects whose description lines write a found query's title), ascending: what the
    /// pairwise reports write in the subjects' places (line RG item X7-3,
    /// `report::pairwise::FoundRecords`).
    found_records: Vec<crate::report::pairwise::FoundRecord>,
    /// The pairs of `found` whose found query is the call's query of the pair itself, ascending:
    /// its query-anchored section (outfmt 1 to 4) has that one Bioseq on both rows (line RG item
    /// X7-3, `report::query_bioseq::FoundFrom::of_with_own`).
    own: Vec<(u32, u32)>,
}

/// Whether the hit list `hit_list` of a query reports a subject that `is_query` takes for that
/// query's own Bioseq (`refuse_unreportable`'s check of a database search's query-anchored
/// sections, line RG item X7-3).
fn reports_own(hit_list: Option<&BlastpHitList>, is_query: impl Fn(u32) -> bool) -> bool {
    hit_list.is_some_and(|list| {
        let count = list.hsplist_count.min(list.hsplist_array.len());
        list.hsplist_array[..count]
            .iter()
            .any(|hsp_list| hsp_list.hsps.first().is_some_and(|hsp| is_query(hsp.s_idx)))
    })
}

/// The end (exclusive, 0-based) of the subject's positions that the rows and the recounts read
/// of `hsp` (`recount_shown_identities`, `build_pairwise_hits`, the query-anchored rows): its own
/// end, or that of its edit script (of `length` letters without one) where that reaches further:
/// a PHI-BLAST HSP's Seq-align may end past its own end (`BlastpHsp::seqalign_ends`).
pub(super) fn subject_read_end(hsp: &crate::algorithm::blastp::hsp::BlastpHsp) -> usize {
    let implicit = [crate::common::GapEditOp::Sub(hsp.length as u32)];
    let ops = hsp.gap_info.as_deref().unwrap_or(&implicit);
    let read =
        hsp.s_start.saturating_sub(1) + crate::report::row_letters::RowSide::Subject.residues(ops);
    hsp.s_start.max(hsp.s_end).max(read)
}

/// A database sequence whose Bioseq the reports show: whether it is the other loader's
/// (`DomainRecords::has`), and its ordinal id there.
type BioseqKey = (bool, u32);

/// The end of the positions that the rows and the recounts read of each held Bioseq that they read
/// (`BioseqReads::ends`).
pub(super) type BioseqEnds = std::collections::BTreeMap<BioseqKey, usize>;

/// The Bioseq that the reports show for the subject of rank `rank` with the letters of sequence
/// `ordinal` (`DomainRecords::database_of`).
fn bioseq_of(domain: Option<&DomainRecords>, rank: usize, ordinal: u32) -> BioseqKey {
    (domain.is_some_and(|domain| domain.has(rank)), ordinal)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// The subjects that may show each held Bioseq of a call: those with its holder's record, and its
/// own subject. A query-anchored section (outfmt 1 to 4) shows the subjects of one Bioseq in one
/// row (`report::pairwise::section_hsps`), whose letters are those of one of them at every HSP of
/// the row, so each holds them up to the last position that any of them reads (TBLASTN and
/// TBLASTX choose the rank instead: `common::database::bioseq_ranks`).
pub(super) struct BioseqReads<'r> {
    /// The subjects' own ordinal ids, by rank.
    own: &'r [u32],
    domain: Option<&'r DomainRecords>,
    /// The held Bioseqs by the rank of a subject that shows them, ascending.
    held: Vec<(u32, BioseqKey)>,
    /// The held Bioseqs, ascending.
    bioseqs: Vec<BioseqKey>,
}

impl<'r> BioseqReads<'r> {
    /// Of the subjects `held` (rank, the holder's ordinal id), in any order.
    pub(super) fn new(
        own: &'r [u32],
        domain: Option<&'r DomainRecords>,
        held: impl Iterator<Item = (usize, u32)>,
    ) -> Self {
        let mut held: Vec<(u32, BioseqKey)> = held
            .map(|(rank, ordinal)| (rank as u32, bioseq_of(domain, rank, ordinal)))
            .collect();
        held.sort_unstable();
        let mut bioseqs: Vec<BioseqKey> = held.iter().map(|&(_, bioseq)| bioseq).collect();
        bioseqs.sort_unstable();
        bioseqs.dedup();
        Self {
            own,
            domain,
            held,
            bioseqs,
        }
    }

    /// The end of the positions that the rows and the recounts of `lists` read of each held
    /// Bioseq (`subject_read_end`), whichever subject shows it; none for a Bioseq that they do
    /// not read.
    pub(super) fn ends<'l>(
        &self,
        lists: impl Iterator<Item = &'l [Option<BlastpHitList>]>,
    ) -> BioseqEnds {
        let mut ends = BioseqEnds::new();
        if self.bioseqs.is_empty() {
            return ends;
        }
        for hit_list in lists.flatten().flatten() {
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let Some(rank) = hsp_list.hsps.first().map(|hsp| hsp.s_idx) else {
                    continue;
                };
                let own = self.own.get(rank as usize).map(|&ordinal| (false, ordinal));
                let own = own.filter(|own| self.bioseqs.binary_search(own).is_ok());
                let from = self.held.partition_point(|&(at, _)| at < rank);
                let of_rank = self.held[from..].iter().take_while(|&&(at, _)| at == rank);
                let mut shown = own
                    .into_iter()
                    .chain(of_rank.map(|&(_, bioseq)| bioseq))
                    .peekable();
                if shown.peek().is_none() {
                    continue;
                }
                let reads = hsp_list.hsps.iter().map(subject_read_end);
                let read = reads.max().unwrap_or(0);
                for bioseq in shown {
                    let end = ends.entry(bioseq).or_insert(0);
                    *end = (*end).max(read);
                }
            }
        }
        ends
    }

    /// The end in `ends` for the subject of rank `rank` with the letters of sequence `ordinal`.
    fn end_of(&self, ends: &BioseqEnds, rank: usize, ordinal: u32) -> usize {
        let bioseq = bioseq_of(self.domain, rank, ordinal);
        ends.get(&bioseq).copied().unwrap_or(0)
    }
}

/// The residues `residues` (NCBIstdaa, `len` of them) of a Bioseq that the rows read in a
/// subject's place, as the rows read them to the end `end` of the subject's aligned range: between
/// two sentinels, the gap residue past their end (`report::row_letters::shown_subject_row`).
fn shown_residues(residues: &[u8], end: usize) -> EncodedProtein {
    let row = crate::report::row_letters::shown_subject_row(
        residues,
        0,
        &[crate::common::GapEditOp::Sub(end.max(residues.len()) as u32)],
        false,
        super::STORED_GAP,
    );
    let mut aa_seq = Vec::with_capacity(row.len() + 2);
    aa_seq.push(super::STORED_GAP);
    aa_seq.extend_from_slice(&row);
    aa_seq.push(super::STORED_GAP);
    EncodedProtein {
        aa_seq,
        aa_len: residues.len(),
    }
}

/// The query Bioseq that the scope of a call's query finds for a reported subject, whether it is
/// that query itself, and the subject's Seq-align id (`database::ListedTitles::found_at`,
/// `ListedTitles::alignment_id`; `HeldLetters::recounted`).
pub(super) type FoundAt<'f> = (
    &'f crate::report::shown_bioseq::FoundBioseq,
    bool,
    std::borrow::Cow<'f, crate::seqid::ParsedSeqId>,
);

/// The reported subjects of a call whose Bioseq NCBI's scope finds as a query, by the call's
/// query and the subject's rank (`found_at`): a database search's (`database::ListedTitles::
/// found_at`, with the Seq-align id `ListedTitles::alignment_id`) or the `-subject`
/// records' (`query_bioseq::FoundFrom::of_with_own` by subject index, line RG-XT item X7-6, with
/// the Seq-align id of the parsed record, `pairwise::subject_alignment_id`). The one producer
/// of the found pairs that the writer reads (`blast_engine::prefetch_call`,
/// `HeldLetters::recounted`) and that the models of the query-anchored section asked before it
/// read (`refuse_unreportable`, `HeldLetters::found_section_records`), so both build the same
/// section (review rvM70 M1: two `-subject` records found as one query share its row there).
#[derive(Clone, Copy)]
pub(super) enum CallFinds<'f, 't> {
    Listed(&'f database::ListedTitles<'t>),
    Subjects(
        crate::report::query_bioseq::FoundFrom<'f>,
        &'f [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
}

impl<'f, 't> CallFinds<'f, 't> {
    /// The finds of a call whose scope finds some reported subject as a query (`finds_queries`,
    /// `ReportPrep::finds_queries`): the database search's (`listed`), else the `-subject`
    /// records' (`subjects`: their finds and parsed records, `ReportPrep::subject_seen`,
    /// `ReportPrep::records_parsed`); none otherwise.
    pub(super) fn of(
        listed: Option<&'f database::ListedTitles<'t>>,
        subjects: (
            crate::report::query_bioseq::FoundFrom<'f>,
            &'f [Option<Arc<crate::report::db_subject::ParsedSubject>>],
        ),
        finds_queries: bool,
    ) -> Option<Self> {
        finds_queries.then_some(match listed {
            Some(titles) => Self::Listed(titles),
            None => Self::Subjects(subjects.0, subjects.1),
        })
    }

    /// The database search's titles, whose finds these are.
    pub(super) fn listed(self) -> Option<&'f database::ListedTitles<'t>> {
        match self {
            Self::Listed(titles) => Some(titles),
            Self::Subjects(..) => None,
        }
    }

    /// The query Bioseq found for the subject of rank `rank` of the call's query `query`, whether
    /// it is that query itself, and the subject's Seq-align id (`FoundAt`).
    pub(super) fn found_at(self, query: usize, rank: usize) -> Option<FoundAt<'f>> {
        self.found_at_in(QueryScopeSpan::Batch, query, rank)
    }

    /// [`CallFinds::found_at`] in the notes of the scope `scope` that a report keeps
    /// (`database::ListedTitles::found_at_in`: outfmt 5's record set of a call that keeps the
    /// run's scope apart from one batch's, decision KB-65-PERFMT); the `-subject` records' finds,
    /// which have one scope's notes, in every scope.
    pub(super) fn found_at_in(
        self,
        scope: QueryScopeSpan,
        query: usize,
        rank: usize,
    ) -> Option<FoundAt<'f>> {
        match self {
            Self::Listed(titles) => {
                let (bioseq, own) = titles.found_at_in(scope, query, rank)?;
                Some((bioseq, own, titles.alignment_id(rank)))
            }
            Self::Subjects(found, parsed) => {
                let rank = u32::try_from(rank).ok()?;
                let (bioseq, own) = found.of_with_own(query, rank)?;
                let id = crate::report::pairwise::subject_alignment_id(parsed, None, rank);
                Some((bioseq, own, id))
            }
        }
    }
}

impl Resting for HeldLetters {
    fn is_resting(&self) -> bool {
        let HeldLetters {
            held,
            found,
            found_records,
            own,
        } = self;
        held.is_empty() && found.is_empty() && found_records.is_empty() && own.is_empty()
    }

    fn resting() -> &'static Self {
        static RESTING: std::sync::LazyLock<HeldLetters> =
            std::sync::LazyLock::new(Default::default);
        &RESTING
    }
}

impl HeldLetters {
    /// The holders' letters of the subjects of `shown_records` (by rank) read from `database`
    /// (deltablast's domain sequences from the domain database, `domain`, and the domain
    /// sequences without parsed Seq-ids shown for subjects without them, `DomainRecords::ordinals`),
    /// and the found queries' letters of the pairs of `hit_lists` (`found(query, rank)`, the call's
    /// query, with whether that query is the call's query itself,
    /// `database::ListedTitles::found_at`, and the subject's Seq-align id,
    /// `ListedTitles::alignment_id`; `None` where the scope finds no reported subject, so
    /// that other calls pay one test; `described`: the records of the subjects whose
    /// description lines write a found query's title, `database::ListedTitles::described_records`,
    /// which join the found queries' records), with the HSPs of those subjects in `hit_lists`
    /// (in the records' coordinates; `query_offsets`: the starts of the queries' `-query_loc`
    /// intervals) counted again on them (`recount_shown_identities`, with the rows' matrix,
    /// `ResolvedBlastpArgs::shown_matrix`; the queries `query_records` of the run `args` and the
    /// subjects' letters `subjects` as the reports read them), and those of PHI-BLAST's occurrence
    /// lists, which its reports read (`phi`: `PhiCall::occurrences_mut`), after the checks of the
    /// reports and before any of their rows. The holders' records that the reports of some query
    /// batches only write (`scoped`: `ReportedPrefetch::scoped_records`, with the call's queries
    /// of a scope, `HitLoads::scope_reports`) join the found queries' by the pair of each query of
    /// those batches and the subject's rank, with their letters (`batch_pairs`, line DBID hlb).
    #[allow(clippy::type_complexity)]
    pub(super) fn recounted<'f, F>(
        (shown_records, scoped, found, described): (
            &[(usize, crate::report::shown_bioseq::ShownBioseq)],
            (
                &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
                &dyn Fn(u32) -> std::ops::Range<usize>,
            ),
            Option<&F>,
            Vec<crate::report::pairwise::FoundRecord>,
        ),
        query_offsets: &crate::blastinput::seq_range::Placements,
        (database, domain, next, own_ordinals): (
            Option<&database::BlastpDatabase>,
            Option<&DomainRecords>,
            Option<&database::BlastpDatabase>,
            &[u32],
        ),
        (hit_lists, engine_counts): (&mut [Option<BlastpHitList>], &mut EngineCounts),
        phi: Option<&mut super::phi_hooks::PhiCall>,
        (query_records, args, subjects): (
            &[crate::blastinput::fasta_reader::FastaRecord],
            &ResolvedBlastpArgs,
            ShownSubjects<'_>,
        ),
    ) -> Result<Self>
    where
        F: Fn(usize, usize) -> Option<FoundAt<'f>>,
    {
        let program = args.program_name();
        let (mut found, mut found_records, own) = found.map_or_else(Default::default, |found| {
            Self::found_pairs(hit_lists, found, args.show_gis)
        });
        if !described.is_empty() {
            // A subject found by its Seq-align id writes the found query's record (stable sort:
            // the found pair comes first and stays).
            found_records.extend(described);
            found_records.sort_by_key(|&(pair, _)| pair);
            found_records.dedup_by_key(|&mut (pair, _)| pair);
        }
        // The domain sequences without parsed Seq-ids shown for subjects without them
        // (`DomainRecords::ordinals`), which are not holders' records.
        let ordinals = domain.map_or(&[][..], DomainRecords::ordinals);
        let database = database
            .filter(|_| !shown_records.is_empty() || !ordinals.is_empty() || !scoped.0.is_empty());
        let shown: Vec<(usize, u32)> = shown_records
            .iter()
            .map(|(rank, bioseq)| (*rank, bioseq.ordinal()))
            .chain(
                ordinals
                    .iter()
                    .map(|(rank, sequence)| (*rank, sequence.ordinal)),
            )
            .collect();
        let of_batches = scoped
            .0
            .iter()
            .map(|(rank, _, bioseq)| (*rank, bioseq.ordinal()));
        let held = shown.iter().copied().chain(of_batches);
        let reads = BioseqReads::new(own_ordinals, domain, held);
        if let (false, Some(database)) = (scoped.0.is_empty(), database) {
            let pairs = Self::batch_pairs(hit_lists, scoped, &reads, |rank, ordinal, end| {
                Self::read_holder((database, domain, next), (rank, ordinal, end), program)
            })?;
            Self::join_batch_pairs((&mut found, &mut found_records), pairs);
        }
        if database.is_none() && found.is_empty() {
            return Ok(Self {
                found_records,
                own,
                ..Self::default()
            });
        }
        let is_phi = phi.is_some();
        let (occurrences, phi_shown) = match phi {
            Some(phi) => phi.occurrences_mut(),
            None => (&mut [][..], &[][..]),
        };
        let lists = std::iter::once(&*hit_lists).chain(occurrences.iter().map(Vec::as_slice));
        let held = Self::holders(
            database.map(|database| (database, domain, next)),
            &shown,
            (&reads, &reads.ends(lists)),
            program,
        )?;
        let held = Self {
            held,
            found,
            found_records,
            own,
        };
        let letters = (
            ShownQueries::of_shown(query_records, args, phi_shown),
            subjects,
            args.shown_matrix(),
        );
        let counted = (false, Some((&held, query_offsets)));
        recount_of_call(is_phi, hit_lists, letters, counted, engine_counts);
        // The occurrence lists are the PHI-BLAST call's, whose engine counts keep nothing
        // (`EngineCounts::of_call`).
        for lists in occurrences {
            recount_of_call(true, lists, letters, counted, engine_counts);
        }
        crate::utils::stop::check()?;
        Ok(held)
    }

    /// The holders' letters of the subjects `shown` (rank, ordinal; read from `database`, or the
    /// domain database's records' from their own, `DomainRecords::database_of`), by rank,
    /// ascending: each holder's residues between two sentinels up to the end `ends` of the
    /// positions that the rows and the recounts read of it (`BioseqReads::ends` in the call's
    /// lists and PHI-BLAST's occurrence lists), with the gap residue past the holder's
    /// end up to there (as `shown_residues` gives them), and the holder's length, in a buffer of
    /// exactly those bytes (`SeqDb::x_read_protein_head`: none of the pool's, which the reports
    /// keep for the subjects they show, no copy, and no letter past that end).
    fn holders(
        database: Option<(
            &database::BlastpDatabase,
            Option<&DomainRecords>,
            Option<&database::BlastpDatabase>,
        )>,
        shown: &[(usize, u32)],
        (reads, ends): (&BioseqReads<'_>, &BioseqEnds),
        program: &str,
    ) -> Result<Vec<(u32, EncodedProtein)>> {
        let Some((database, domain, next)) = database else {
            return Ok(Vec::new());
        };
        let mut held = Vec::with_capacity(shown.len());
        for &(rank, ordinal) in shown {
            let end = reads.end_of(ends, rank, ordinal);
            held.push((
                rank as u32,
                Self::read_holder((database, domain, next), (rank, ordinal, end), program)?,
            ));
        }
        held.sort_unstable_by_key(|&(rank, _)| rank);
        Ok(held)
    }

    /// The residues of the holder `ordinal` of the subject of rank `rank` (read from `database`,
    /// or a domain sequence's from its own, `DomainRecords::database_of`) between two sentinels
    /// up to `end` (`holders`), and its length.
    fn read_holder(
        (database, domain, next): (
            &database::BlastpDatabase,
            Option<&DomainRecords>,
            Option<&database::BlastpDatabase>,
        ),
        (rank, ordinal, end): (usize, u32, usize),
        program: &str,
    ) -> Result<EncodedProtein> {
        let (mut aa_seq, aa_len) = DomainRecords::database_of(domain, rank, (database, next))
            .seqdb()
            .x_read_protein_head(ordinal, end, (super::STORED_GAP, end))
            .map_err(|error| crate::algorithm::common::database::database_error(error, program))?;
        // The gap residue past the holder's end up to `end`, then the closing sentinel: both are
        // `STORED_GAP`, the sentinel byte the read gave.
        aa_seq.resize(end + 2, super::STORED_GAP);
        Ok(EncodedProtein { aa_seq, aa_len })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The holders' letters and records that the reports of some query batches only write for
    /// subjects (`scoped`: by rank, each record with the scopes of those batches;
    /// `scope_reports`: the call's queries of a scope, `HitLoads::scope_reports`), by the pair of
    /// each query of those batches whose list reports the subject and its rank, ascending: NCBI's
    /// formatter empties its scope after each query batch, so the batches that load the holder
    /// for the subject's Seq-align id write its Bioseq (line DBID hlb). The letters are read by
    /// `read` (the rank, the holder's ordinal and the end of the positions that the query's rows
    /// read of the holder, `BioseqReads::ends`), as `holders` reads them; the record is the one
    /// that `ListedTitles::show_holders` puts in a subject's place for every batch.
    #[allow(clippy::type_complexity)]
    pub(super) fn batch_pairs(
        hit_lists: &[Option<BlastpHitList>],
        (scoped, scope_reports): (
            &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
            &dyn Fn(u32) -> std::ops::Range<usize>,
        ),
        reads: &BioseqReads<'_>,
        mut read: impl FnMut(usize, u32, usize) -> Result<EncodedProtein>,
    ) -> Result<(
        Vec<((u32, u32), EncodedProtein)>,
        Vec<crate::report::pairwise::FoundRecord>,
    )> {
        let mut pairs = Vec::new();
        let mut ends_of: rustc_hash::FxHashMap<usize, BioseqEnds> = Default::default();
        for (rank, scopes, bioseq) in scoped {
            for query in scopes.iter().flat_map(|&scope| scope_reports(scope)) {
                let Some(Some(hit_list)) = hit_lists.get(query) else {
                    continue;
                };
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                let reports_it = |hsp_list: &crate::algorithm::blastp::hsp::BlastpHspList| {
                    let first = hsp_list.hsps.first();
                    first.is_some_and(|hsp| hsp.s_idx as usize == *rank)
                };
                if !hit_list.hsplist_array[..count].iter().any(reports_it) {
                    continue;
                }
                let ends = ends_of.entry(query).or_insert_with(|| {
                    reads.ends(std::iter::once(std::slice::from_ref(&hit_lists[query])))
                });
                let end = reads.end_of(ends, *rank, bioseq.ordinal());
                pairs.push((
                    (query as u32, *rank as u32),
                    read(*rank, bioseq.ordinal(), end)?,
                    std::sync::Arc::clone(&bioseq.record),
                ));
            }
        }
        pairs.sort_unstable_by_key(|&(pair, ..)| pair);
        debug_assert!(pairs.windows(2).all(|two| two[0].0 < two[1].0));
        Ok(pairs
            .into_iter()
            .map(|(pair, letters, record)| ((pair, letters), (pair, record)))
            .unzip())
    }

    /// Joins the batch holders' pairs `letters` and `records` (`batch_pairs`) to the found
    /// queries' (`found`, `found_records`, ascending), read through the same lookups (`subject`,
    /// `found_records`) and apart from the found queries' own sources (`own`,
    /// `report::query_bioseq::FoundWriters`, whose refusals are of found queries only). A batch
    /// holder's record takes the place of a description's record of its pair
    /// (`ListedTitles::described_records`, which leaves out the ranks of the call's holders, whose
    /// description lines are the holders'); a found query's pair is never one
    /// (`database::ListedTitles::keep_shown` refuses a holder in a batch that finds the subject
    /// as a query).
    #[allow(clippy::type_complexity)]
    pub(super) fn join_batch_pairs(
        (found, found_records): (
            &mut Vec<((u32, u32), EncodedProtein)>,
            &mut Vec<crate::report::pairwise::FoundRecord>,
        ),
        (letters, records): (
            Vec<((u32, u32), EncodedProtein)>,
            Vec<crate::report::pairwise::FoundRecord>,
        ),
    ) {
        let batch_pair = |pair: &(u32, u32)| {
            records
                .binary_search_by_key(pair, |&(record_pair, _)| record_pair)
                .is_ok()
        };
        debug_assert!(!found.iter().any(|(pair, _)| batch_pair(pair)));
        found_records.retain(|(pair, _)| !batch_pair(pair));
        found.extend(letters);
        found.sort_unstable_by_key(|&(pair, _)| pair);
        found_records.extend(records);
        found_records.sort_unstable_by_key(|&(pair, _)| pair);
    }

    /// The holders' letters `held` (by rank, ascending: the residues between two sentinels, as
    /// `encode_protein_sequence` gives them, and the length) as `recounted` keeps them: the unit
    /// tests of the recount.
    #[cfg(test)]
    pub(super) fn of_holders(held: Vec<(u32, EncodedProtein)>) -> Self {
        Self {
            held,
            ..Self::default()
        }
    }

    /// The letters and records of the pairs `found` and `found_records` (ascending, as
    /// `join_batch_pairs` leaves them) as `recounted` keeps them: the unit tests of the tables'
    /// reads of a batch holder (`batch_holder`, line DBID hlb).
    #[cfg(test)]
    #[allow(clippy::type_complexity)]
    pub(super) fn of_pairs(
        (found, found_records): (
            Vec<((u32, u32), EncodedProtein)>,
            Vec<crate::report::pairwise::FoundRecord>,
        ),
    ) -> Self {
        Self {
            found,
            found_records,
            ..Self::default()
        }
    }

    /// The HSP lists of the hits `hit_list` of the call's query `query` whose subject's Bioseq
    /// the scope of that query finds as a query (`found(query, rank)`,
    /// `database::ListedTitles::found_at`), with the subject's rank, that Bioseq, whether it is
    /// the query's own and the subject's Seq-align id that the found query's record keeps
    /// (`ListedTitles::alignment_id`): the one producer of the found pairs that the reports read
    /// (`found_pairs`) and that the models of the query-anchored section asked before them read
    /// (`found_section_records`).
    #[allow(clippy::type_complexity)]
    fn found_hits<'h, 'f: 'h>(
        query: usize,
        hit_list: &'h BlastpHitList,
        found: &'h dyn Fn(usize, usize) -> Option<FoundAt<'f>>,
    ) -> impl Iterator<
        Item = (
            &'h crate::algorithm::blastp::hsp::BlastpHspList,
            usize,
            &'f crate::report::shown_bioseq::FoundBioseq,
            bool,
            std::borrow::Cow<'f, crate::seqid::ParsedSeqId>,
        ),
    > + 'h {
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        hit_list.hsplist_array[..count]
            .iter()
            .filter_map(move |hsp_list| {
                let rank = hsp_list.hsps.first()?.s_idx as usize;
                let (bioseq, own, alignment_id) = found(query, rank)?;
                Some((hsp_list, rank, bioseq, own, alignment_id))
            })
    }

    /// The records that the reports of the call's query `query` (its hits `hit_list`) write in
    /// the places of the subjects whose Bioseq that query's scope finds as a query (`found`;
    /// `found_hits` and `pairwise::found_record`, as `found_pairs` makes them), by (query, subject
    /// index), ascending: the records that the query-anchored section's writer reads there
    /// (`HeldLetters::found_records`, `pairwise::FoundRecords::parsed_of`), for the models of that
    /// section asked before the reports (`pairwise::blastp_section_aborts`,
    /// `blastp_section_frees`), which skip a subject whose Bioseq NCBI's scope does not get by
    /// the record in its place. Empty where the scope finds no reported subject (`found` `None`).
    /// The writer's other records in a subject's place keep the subject's own answer there: a
    /// found query's title (`ListedTitles::described_records`, `ParsedSubject::set_described_as`
    /// on the subject's record) and a holder's that a scoped batch writes for a subject whose
    /// Bioseq NCBI's scope gets (`ReportedPrefetch::scoped_records`).
    #[allow(clippy::type_complexity)]
    pub(super) fn found_section_records<'f>(
        query: usize,
        hit_list: Option<&BlastpHitList>,
        found: Option<&dyn Fn(usize, usize) -> Option<FoundAt<'f>>>,
        show_gis: bool,
    ) -> Vec<crate::report::pairwise::FoundRecord> {
        let (Some(hit_list), Some(found)) = (hit_list, found) else {
            return Vec::new();
        };
        let mut records: Vec<_> = Self::found_hits(query, hit_list, found)
            .map(|(_, rank, bioseq, _, alignment_id)| {
                (
                    (query as u32, rank as u32),
                    crate::report::pairwise::found_record(bioseq, show_gis, &alignment_id),
                )
            })
            .collect();
        records.sort_unstable_by_key(|&(pair, _)| pair);
        records.dedup_by_key(|&mut (pair, _)| pair);
        records
    }

    /// The found queries' residues of the pairs of `hit_lists` whose subject the scope finds as
    /// a query (`found(query, rank)`), by (query, rank), each to the end of the positions that the
    /// rows read of the pair's HSPs (`subject_read_end`, `shown_residues`): the Bioseq's letters
    /// in NCBIstdaa as the formatter's `CSeqVector` reads them (upper case, O stays O,
    /// `psiblast::pssm::ncbistdaa_letters`); and their records (`FoundBioseq::record`) in the same
    /// order, as the pairwise report of a run with or without `-show_gis` shows them
    /// (`ParsedSubject::showing_gis`: with it NCBI writes no space after a description id that is
    /// not a GI, line RG item X7-3) and with the subject's Seq-align id, which NCBI's line in
    /// place of an alignment names (`pairwise::found_record`); and the pairs whose found query is
    /// the pair's query itself (`HeldLetters::found_is_query`).
    #[allow(clippy::type_complexity)]
    fn found_pairs<'f>(
        hit_lists: &[Option<BlastpHitList>],
        found: &dyn Fn(usize, usize) -> Option<FoundAt<'f>>,
        show_gis: bool,
    ) -> (
        Vec<((u32, u32), EncodedProtein)>,
        Vec<crate::report::pairwise::FoundRecord>,
        Vec<(u32, u32)>,
    ) {
        let mut pairs = Vec::new();
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            for (hsp_list, rank, bioseq, own, alignment_id) in
                Self::found_hits(query, hit_list, found)
            {
                let end = hsp_list
                    .hsps
                    .iter()
                    .map(subject_read_end)
                    .max()
                    .unwrap_or(0);
                let residues =
                    crate::algorithm::psiblast::pssm::ncbistdaa_letters(bioseq.letters());
                pairs.push((
                    (query as u32, rank as u32),
                    (
                        shown_residues(&residues, end),
                        crate::report::pairwise::found_record(bioseq, show_gis, &alignment_id),
                        own,
                    ),
                ));
            }
        }
        pairs.sort_unstable_by_key(|&(pair, _)| pair);
        pairs.dedup_by_key(|&mut (pair, _)| pair);
        let mut letters = Vec::with_capacity(pairs.len());
        let mut records = Vec::with_capacity(pairs.len());
        let mut own_pairs = Vec::new();
        for (pair, (residues, record, own)) in pairs {
            letters.push((pair, residues));
            records.push((pair, record));
            if own {
                own_pairs.push(pair);
            }
        }
        (letters, records, own_pairs)
    }

    /// The residues (between two sentinels) and length that the reports of the call's query
    /// `q_idx` read for the subject `s_idx`, if they read a found query's or a holder's.
    #[inline]
    pub(super) fn subject(&self, q_idx: usize, s_idx: usize) -> Option<&EncodedProtein> {
        if self.held.is_empty() && self.found.is_empty() {
            return None;
        }
        self.subject_nonempty(q_idx, s_idx)
    }

    #[cold]
    #[inline(never)]
    fn subject_nonempty(&self, q_idx: usize, s_idx: usize) -> Option<&EncodedProtein> {
        if !self.found.is_empty() {
            if let Ok(index) = self
                .found
                .binary_search_by_key(&(q_idx as u32, s_idx as u32), |&(pair, _)| pair)
            {
                return Some(&self.found[index].1);
            }
        }
        self.held
            .binary_search_by_key(&(s_idx as u32), |&(rank, _)| rank)
            .ok()
            .map(|index| &self.held[index].1)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121 (cited at
    // `HeldLetters`: the rows read the Bioseq that the scope gives for the Seq-align id)
    /// Where the letters that the rows of the call's query `q_idx` read for the subject `s_idx`
    /// lie in the subject's record: none where they read a found query's or a holder's Bioseq
    /// (`subject`), which the rows read whole at the Seq-align's coordinates with its own length,
    /// as NCBI's formatters read the Bioseq of the Seq-align id (the record's where
    /// `-subject_loc`'s remap moves the pair, the searched where it keeps it:
    /// `Placements::remap_offset`, line WUX item D-59-3); else the subject's
    /// `-subject_loc` placement (`placements`, none without a range), by whose start the rows of
    /// its own searched letters move (line WUX item D-59-1, 2026-12-18: the rows of a `-subject`
    /// record found as a query under `-subject_loc` read that query at the interval's
    /// coordinates, and outfmt 0 wrote the record's length).
    pub(super) fn placement(
        &self,
        q_idx: usize,
        s_idx: usize,
        placements: &crate::blastinput::seq_range::Placements,
    ) -> Option<crate::blastinput::seq_range::RecordPlacement> {
        match self.subject(q_idx, s_idx) {
            Some(_) => None,
            None => placements.get(s_idx),
        }
    }

    /// The found queries' records that the pairwise reports write in their subjects' places
    /// (`report::pairwise::FoundRecords`; empty where the scope finds no reported subject).
    pub(super) fn found_records(&self) -> crate::report::pairwise::FoundRecords<'_> {
        crate::report::pairwise::FoundRecords::new(&self.found_records)
    }

    /// Whether the reports read the letters of a pair of a query and a subject (`found`: a found
    /// query's or a batch holder's), so that `batch_holder` can answer.
    pub(super) fn reads_pairs(&self) -> bool {
        !self.found.is_empty()
    }

    /// The record and length of the holder that the reports of the call's query `q_idx`'s batch
    /// only write for the subject `s_idx` (a batch holder, `batch_pairs`, line DBID hlb), which
    /// the tables read in the subject's place as the pairwise reports read it
    /// (`found_records`). A found query's pair answers that query's record too: the tables ask
    /// the found query first (`database::ListedTitles::found_at`,
    /// `tabular::TabularSubjects::seen_at`), and a pair is never both (`join_batch_pairs`).
    /// `None` at one test where the reports read no pair.
    pub(super) fn batch_holder(
        &self,
        q_idx: usize,
        s_idx: usize,
    ) -> Option<(
        &std::sync::Arc<crate::report::db_subject::ParsedSubject>,
        usize,
    )> {
        if self.found.is_empty() {
            return None;
        }
        let pair = (u32::try_from(q_idx).ok()?, u32::try_from(s_idx).ok()?);
        let letters = &self.found[self
            .found
            .binary_search_by_key(&pair, |&(found, _)| found)
            .ok()?]
        .1;
        let record = self.found_records().record(q_idx, pair.1)?;
        Some((record, letters.aa_len))
    }

    /// Whether the query Bioseq that the scope of the call's query `q_idx` finds for the subject
    /// `s_idx` is that query's own (`found_pairs`): the subject's rows in that query's
    /// query-anchored section are the query's Bioseq (`query_anchored::Hsps::set_query_bioseq`).
    pub(super) fn found_is_query(&self, q_idx: usize, s_idx: usize) -> bool {
        !self.own.is_empty()
            && self
                .own
                .binary_search(&(q_idx as u32, s_idx as u32))
                .is_ok()
    }

    /// Whether the reports read no holder's or found query's letters.
    pub(super) fn is_empty(&self) -> bool {
        self.held.is_empty() && self.found.is_empty()
    }

    /// The length that the reports write of the subject `s_idx` whose own length is `own`: its
    /// holder's where they read a holder's record. A found query's length is its Bioseq's, which
    /// the writers read from the carrier (`report::shown_bioseq::FoundBioseq::length`).
    pub(super) fn length(&self, s_idx: usize, own: usize) -> usize {
        self.held
            .binary_search_by_key(&(s_idx as u32), |&(rank, _)| rank)
            .map_or(own, |index| self.held[index].1.aa_len)
    }

    /// The letters of one encoded holder or found query (`EncodedProtein` between two sentinels)
    /// as the rows read them (`ShownLetters::Stored`).
    #[inline]
    pub(super) fn encoded_letters(holder: &EncodedProtein) -> ShownLetters<'_> {
        ShownLetters::Stored(&holder.aa_seq[1..holder.aa_seq.len() - 1])
    }

    /// The letters that the reports of the call's query `q_idx` read for the subject `s_idx` where
    /// they read a found query's or a holder's: its residues as the rows read them
    /// (`ShownLetters::Stored`, past its end the gap residue).
    #[cold]
    #[inline(never)]
    pub(super) fn letters(&self, q_idx: usize, s_idx: usize) -> Option<ShownLetters<'_>> {
        self.subject(q_idx, s_idx).map(Self::encoded_letters)
    }
}

/// The rows of the call's hits that the reports of query `q_idx` read: every query's where the
/// call made them (`pairwise_hits`), else the query's own (`rows_of`).
pub(super) fn query_rows<'r>(
    pairwise_hits: &'r Option<Arc<Vec<PairwiseHit>>>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    q_idx: usize,
) -> Result<std::borrow::Cow<'r, [PairwiseHit]>> {
    Ok(match pairwise_hits.as_deref() {
        Some(hits) => std::borrow::Cow::Borrowed(hits.as_slice()),
        None => std::borrow::Cow::Owned(rows_of(q_idx..q_idx + 1)?),
    })
}

/// The subjects whose description lines the report of query `q_idx` shows in the pairwise view
/// `view`, by rank: `pairwise::blastp_described_subjects` of the rows `rows` that the reports read
/// (`query_rows`), sorted by the view's `-sorthits` (none in psiblast and rpsblast), with the
/// subjects shown in one hit joined (`parsed`, the subjects with parsed Seq-ids:
/// `db_subject::joins_in_hit`, and in the reread after a sort `rejoins_in_hit`) and, in
/// psiblast's round after the first, the lines of its two-part
/// table (`psi_found_before`, `psiblast_round`).
pub(super) fn described_subjects(
    view: crate::report::pairwise::PairwiseView,
    args: &ResolvedBlastpArgs,
    rows: &[PairwiseHit],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    psi_found_before: &Option<psi_round::FoundBefore>,
    q_idx: usize,
) -> Vec<u32> {
    crate::report::pairwise::blastp_described_subjects(
        (view.report_sort(args.sort), false),
        psi_found_before
            .as_ref()
            .map(|found| found.found.as_slice()),
        args.num_descriptions,
        q_idx,
        rows,
        crate::report::db_subject::rank_search_joins(parsed),
    )
}

/// `described_subjects` of the pairwise view `view` by query, of the rows of `query_rows`: the
/// subjects whose description lines each query's report shows in a format of that view, which the
/// refusals of what those lines show ask for (`ListedTitles::refuse_described_lines`).
pub(super) fn described_in<'r>(
    view: crate::report::pairwise::PairwiseView,
    args: &'r ResolvedBlastpArgs,
    pairwise_hits: &'r Option<Arc<Vec<PairwiseHit>>>,
    rows_of: &'r impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    parsed: &'r [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    psi_found_before: &'r Option<psi_round::FoundBefore>,
) -> impl Fn(usize) -> Result<Vec<u32>> + 'r {
    move |q_idx| {
        let rows = query_rows(pairwise_hits, rows_of, q_idx)?;
        Ok(described_subjects(
            view,
            args,
            &rows,
            parsed,
            psi_found_before,
            q_idx,
        ))
    }
}

// The steps from the final hit lists to the labels of the reports (`ReportSetup`), before the
// rows of the reports.
use super::{
    blastp_subject_tag, psiblast_pssm_aligns, recount_shown_identities, write_pairwise_prologs,
    write_request_posts, BlastpSubjectSource, ShownLetters, ShownQueries, ShownSubjects,
};
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::report::{OutputFormat, ReportContext};
use crate::stats::KarlinParams;

/// The cut that a search makes of its hit lists for its formats `numbers` (one for the formats
/// that cut, `BlastpApp::search_cuts`; `Uncut` where none does), and whether a format of it reads
/// the lists before that cut (`ReportSetup::keeps_uncut`).
fn search_cut(
    app: crate::algorithm::blastp::args::BlastpApp,
    numbers: impl Iterator<Item = i32>,
) -> (crate::algorithm::blastp::args::ListCut, bool) {
    use crate::algorithm::blastp::args::ListCut;
    let (mut cut, mut uncut) = (ListCut::Uncut, false);
    for number in numbers {
        match app.list_cut(number) {
            ListCut::Uncut => uncut = true,
            other => cut = other,
        }
    }
    (cut, uncut && cut != ListCut::Uncut)
}

/// `search_cut` of the formats that a call writes (`ReportOutputs::formats`), for `run_call`.
pub(super) fn search_cut_of(
    app: crate::algorithm::blastp::args::BlastpApp,
    formats: &[crate::api::local_blast::FormatOutput<'_>],
) -> (crate::algorithm::blastp::args::ListCut, bool) {
    search_cut(
        app,
        formats
            .iter()
            .filter_map(|format| {
                crate::blastinput::app::parse_formatting_string(format.outfmt).ok()
            })
            .map(|choice| choice.number),
    )
}

/// What the functions from `read_shown_residues` to `report_labels` read of `run_call`: each
/// field is `run_call`'s value of the same name, by reference where it is not `Copy`
/// (`requested_formats` is the requested formats, `run_call`'s `format_plans` after them;
/// `total_db_len` is the letters of the searched subjects, NCBI's `Int8`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:283-285
/// NCBI makes its result set of the Seq-aligns of the final hit lists and the queries' ids, which
/// its formatter reads; LOSAT reads what its reports need of the final hit lists with these values.
pub(super) struct ReportSetup<'a> {
    pub(super) args: &'a ResolvedBlastpArgs,
    pub(super) reports: &'a BlastpReports<'a>,
    pub(super) ranges: &'a BlastpRanges<'a>,
    pub(super) query_records: &'a [FastaRecord],
    pub(super) query_batches: &'a [RangedBatch],
    pub(super) database: Option<&'a database::BlastpDatabase>,
    pub(super) requested_formats: &'a [BlastpReport],
    /// How the formatters cut the hit lists: that of the formats that cut them, one for the
    /// search (`BlastpApp::search_cuts`; the library searches formats of other cuts apart,
    /// `api::run::search_groups`), `Uncut` where none does.
    pub(super) list_cut: crate::algorithm::blastp::args::ListCut,
    /// Whether a format of the search reads the lists before that cut (the archive after
    /// formats that cut a copy of them after the round's PSSM, LOSAT_X_PSIARCH): `report_values`
    /// keeps them (`ReportValues::uncut`).
    pub(super) keeps_uncut: bool,
    pub(super) contexts: &'a [QueryContext],
    pub(super) gapped_params: &'a KarlinParams,
    pub(super) subject_source: BlastpSubjectSource<'a>,
    pub(super) subject_label: &'a str,
    pub(super) total_db_len: i64,
    /// rpsblast: the HSPs of each query's profiles that left its merged list past the
    /// formatter's cut (`rps_hooks::RpsSearched::unlisted`), which outfmt 7's count and the
    /// prefetch's limit still count; empty otherwise.
    pub(super) unlisted: &'a [usize],
    /// psiblast `-phi_pattern`: the call's PHI-BLAST searches, whose reports show some queries'
    /// letters as their batch's first query's (`ShownQueries::of`).
    pub(super) phi: Option<&'a super::phi_hooks::PhiCall>,
}

/// The residues that the reports read of a database's listed subjects, read from the database
/// again after the redo (`ListedSubjects::x_read_shown`); nothing for a subject set. The values
/// are `search_call`'s of the same names (`requested_formats` the formats it reports).
/// `x_listed_lean` is LOSAT_X_BPLISTEDLEAN's switch (`x_bp_listed_lean`), which `search_call`
/// reads once for this read and the read of the titles after it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1113
/// NCBI loads the subjects of the Seq-aligns into the formatter's scope, from which its reports
/// read them. It loads them there when it prefetches (blast_app_util.cpp:764-772), after its read
/// of `PRE_FETCH_SEQS_LIMIT`, and otherwise when a report reads each subject; LOSAT reads them
/// here for every format.
#[allow(clippy::too_many_arguments)]
pub(super) fn read_shown_residues(
    args: &ResolvedBlastpArgs,
    reports: &BlastpReports<'_>,
    query_records: &[FastaRecord],
    database: Option<&database::BlastpDatabase>,
    requested_formats: &[BlastpReport],
    outputs: &ReportOutputs<'_>,
    listed_subjects: &mut Option<database::ListedSubjects>,
    hit_lists: &[Option<BlastpHitList>],
    phi: Option<&super::phi_hooks::PhiCall>,
    x_listed_lean: bool,
) -> Result<()> {
    // The residues that the reports read, read from the
    // database again after the redo (`ListedSubjects::x_read_shown`): every listed subject's for
    // the records; where every report is Seq-aligns or tabular rows that show no alignment
    // letters (the default fields, or a field list without the fields of the rows,
    // `tabular::needs_rows`), which read the letters only to recount the HSPs whose query or
    // subject has an O, those of the subjects with an O and of the HSPs whose query has one; every
    // final subject's otherwise. PHI-BLAST's archive is its round's outfmt 0 report
    // (`BlastpReport::read_as`), which renders the alignments.
    if let (Some(listed), Some(database)) = (listed_subjects.as_mut(), database) {
        let residues = if !x_listed_lean {
            database::XShownResidues::Listed
        } else if outputs.hits.is_none()
            && args.psi_pssm.is_none()
            && args.rps_search.is_none()
            && reports.psi_round.is_none()
            && requested_formats
                .iter()
                .all(|outfmt| recounts_letters_only(outfmt.read_as(phi.is_some()), args.app))
        {
            database::XShownResidues::WithO
        } else {
            database::XShownResidues::Final
        };
        // The query test of `recount_shown_identities`.
        let query_recounted: Vec<bool> = if residues == database::XShownResidues::WithO {
            let queries = ShownQueries::of(query_records, args, phi);
            (0..query_records.len())
                .map(|q_idx| queries.letters(q_idx).is_some_and(ShownLetters::recounted))
                .collect()
        } else {
            Vec::new()
        };
        listed.x_read_shown(database, hit_lists, residues, &query_recounted)?;
    }
    Ok(())
}

/// Whether `report` (as its writer reads the subjects, `BlastpReport::read_as`) of `app` reads the
/// letters of a database's subjects only to recount the HSPs whose query or subject has an O or a
/// gap character (`recount_shown_identities`, `XShownResidues::WithO`): the Seq-aligns, the
/// archive, and the tabular reports that show no alignment letters, those of the default fields
/// and those of a field list without the fields of the rows (`tabular::needs_rows`: `qseq`,
/// `sseq`, `btop`, `positive`, `ppos`, and rpsblast's identities). The other reports render the
/// alignments.
pub(super) fn recounts_letters_only(
    report: BlastpReport,
    app: crate::algorithm::blastp::args::BlastpApp,
) -> bool {
    match report {
        BlastpReport::Seqalign(_)
        | BlastpReport::Archive
        | BlastpReport::Text(OutputFormat::Tabular | OutputFormat::TabularWithComments) => true,
        BlastpReport::CustomTabular(spec) => {
            !crate::algorithm::blastp::tabular::needs_rows(spec.needs().rows, spec, app)
        }
        BlastpReport::Pairwise(_)
        | BlastpReport::Text(_)
        | BlastpReport::Xml
        | BlastpReport::Xml2(_) => false,
    }
}

/// NCBI's read of `PRE_FETCH_SEQS_LIMIT` before the first batch's reports
/// (`app::check_prefetch_environment`): where NCBI cannot convert its value, what NCBI writes
/// before it stops is written (the first batch's search strategy request to the strategy file,
/// `CallRequests::end_at`; the outfmt 0 prolog, the batch's reader messages and the posts of that
/// request to `outputs`), and NCBI's error is returned. Otherwise the call's limit, which the call
/// holds (`report_values`) and every reader of its prefetch takes: `None` where the variable is not
/// set, or where the archive alone is written and NCBI cannot convert its value (that archive is
/// written without the prefetch), or for a domain section with rounds, which NCBI formats with no
/// prefetch (`BlastpReports::results_prefetched`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:732-734
pub(super) fn refuse_prefetch_environment(
    setup: &ReportSetup<'_>,
    outputs: &mut ReportOutputs<'_>,
    utf8_read: Option<&crate::algorithm::common::database::Utf8Read>,
    (first_batch_hits, first_batch_searched): (bool, bool),
) -> Result<Option<i32>> {
    let ReportSetup {
        args,
        reports,
        subject_source,
        subject_label,
        query_batches,
        database,
        ..
    } = *setup;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:280-285
    // The prefetch before a batch's reports reads `PRE_FETCH_SEQS_LIMIT`, after the batch's search
    // and the read of its definition lines (in `run_call`): a value that NCBI cannot convert stops the
    // first batch here, after the outfmt 0 prolog and the messages of its records, before any of
    // its reports (`app::check_prefetch_environment`; the first call of a run that writes reports
    // meets it: not a chunk's search, which returned earlier in `run_call`). psiblast's and
    // multi-round deltablast's iterations fetch ahead before they choose the archive; blastp's,
    // rpsblast's, and one-round deltablast's write the archive without it
    // (`ResolvedBlastpArgs::archive_after_prefetch`).
    // The call's limit is read here once (review 3 of line RG-KB item 9b-2, R3-L2): its
    // `BatchPrefetch::limit`, the loaded-before record, the reads of the titles (`report_values`),
    // the batches' loop of the prefetch and the scope's posts (`prefetch_reported_subjects`,
    // `batch_scope_posts`) and the check of the scope's finds (`resolve_seen_queries`) take it;
    // a domain section with rounds, which NCBI formats with no prefetch, takes the limit 0 at
    // every one of them alike (`BlastpReports::prefetch_limit`), and reads no variable: NCBI's
    // first read is round 1's prefetch, which fails after the batch's sections
    // (`BlastpReports::results_prefetched`, `psi_round::phase_error`).
    if !reports.results_prefetched() {
        return Ok(None);
    }
    let archive_alone = outputs.only_archive() && !args.archive_after_prefetch();
    let error = match crate::blastinput::app::prefetch_seqs_limit() {
        Err(error) if !archive_alone => error,
        // The archive alone is written without the prefetch, which reads nothing then.
        limit => return Ok(limit.ok().flatten()),
    };
    // The prologs of the first report, then the first batch's search strategy request, which
    // NCBI wrote before its search (`CallRequests`).
    if reports.x_prolog {
        write_pairwise_prologs(args, subject_source, subject_label, outputs, false)?;
    }
    if let Some(call) = reports.call_requests {
        call.end_at(call.first_batch_end())?;
    }
    if let Some(first_batch_messages) = reports.reader_warnings.first() {
        outputs.diagnostics.write_all(first_batch_messages)?;
    }
    // The posts of the bytes replaced in that request follow the batch's reader messages
    // (`SaveSearchStrategy` after `GetNextSeqBatch`, blastp_app.cpp:259-262).
    write_request_posts(args, &mut *outputs.diagnostics)?;
    // The batch's search made the first request of the database's OIDs (NCBI's lines of the
    // alias files' id lists where it builds the OID list there), unless NCBI did not search
    // the batch (`first_batch_searched`: invalid queries only).
    // rpsblast's: the batch's RPS search's (`shared::rps_batch_posts`, whose `first_batch_hits`
    // tells whether the batch has a hit); the prefetch does not run. A domain section of
    // deltablast's `-show_domain_hits` makes no search (`DomainFormatter::scope_posts`).
    let searched = first_batch_searched || database.is_some_and(|db| db.rps_units().is_some());
    if let Some(database) = database.filter(|_| args.domain_formatter.is_none() && searched) {
        let posts = if database.rps_units().is_some() {
            crate::algorithm::common::database::rps_batch_posts(
                database.seqdb(),
                first_batch_hits,
                false,
            )
            .joined()
            .0
        } else {
            crate::algorithm::common::database::search_start_posts(database.seqdb())
        };
        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    // NCBI's warning of a UTF8String header that the batch's Seq-aligns read, before.
    if let (Some(database), Some(batch)) = (database, query_batches.first()) {
        if let Some(posts) = crate::algorithm::common::database::Utf8Read::post_in(
            utf8_read,
            batch.searched.clone(),
            database.seqdb(),
            args.formatter_app().ncbi_name(),
            args.archive_prefetches(crate::algorithm::common::database::prefetch_seqs_limit()),
        ) {
            posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        }
    }
    Err(error)
}

/// The records, the titles and the letters of the subjects that the reports show
/// (`ShownSubjects`): a database's listed subjects' (`listed_shown`, the listed titles' `shown`;
/// with LOSAT_X_BPLISTEDLEAN their titles by rank and their stored residues, `subjects`), or else
/// the subject set's (`subject_source`). The titles are borrowed from the records.
///
/// No NCBI counterpart: how LOSAT's reports reach the subjects' letters and titles; NCBI's
/// formatter reads them from its scope.
pub(super) fn shown_of<'a>(
    listed_shown: Option<&'a database::ListedShown>,
    subjects: &'a [EncodedProtein],
    subject_source: BlastpSubjectSource<'a>,
) -> (&'a [FastaRecord], SubjectTitles<'a>, ShownSubjects<'a>) {
    match listed_shown {
        // A database's subjects have no records with the switch: every reader of a listed
        // subject takes `shown_subjects`, the titles by rank or the stored residues.
        Some(database::ListedShown::Lean(titles)) => (
            &[],
            SubjectTitles::Shared(titles),
            ShownSubjects::Listed(subjects),
        ),
        Some(database::ListedShown::Records(records)) => (
            records,
            SubjectTitles::Records(records),
            ShownSubjects::Records(records),
        ),
        None => match subject_source {
            BlastpSubjectSource::Fasta(set) => (
                set.records(),
                SubjectTitles::Records(set.records()),
                ShownSubjects::Set(set),
            ),
            BlastpSubjectSource::Database(_) => {
                (&[], SubjectTitles::NONE, ShownSubjects::Records(&[]))
            }
        },
    }
}

/// What `report_values` makes for the reports, each `run_call`'s value of the same name: the
/// prefetch of each batch (`batches_prefetch` to `batch_prefetch`), the PSSMs' reads, files
/// (those made before a PSSM's stop; the others are made after the call's walk of the loads,
/// `pssm_making`, which also says whether the call makes one) and round outcome (`pssm_reads` to
/// `psi_found_before`), psiblast's numbers of HSPs before its cut by query
/// (`psiblast_hits_found`), and the engine's identity counts of the HSPs that the recount changed
/// (`engine_counts`).
///
/// No NCBI counterpart: LOSAT's values between its Seq-aligns and its reports; NCBI's result set
/// and formatter hold theirs (`report_values`).
pub(super) struct ReportValues<'a> {
    pub(super) prefetch_format: crate::algorithm::common::database::PrefetchFormat,
    pub(super) batches_prefetch: bool,
    pub(super) prefetch_taxids: bool,
    pub(super) prefetch_only: bool,
    pub(super) psiblast_prefetched: Option<Vec<Vec<usize>>>,
    pub(super) traceback_titles: Vec<database::TracebackTitles>,
    pub(super) batch_ranges: Vec<Range<usize>>,
    pub(super) batch_prefetch: BatchPrefetch,
    pub(super) other_batches: Option<Box<OtherBatches>>,
    pub(super) pssm_reads: database::PssmReads,
    pub(super) psiblast_pssms: Option<PssmFiles>,
    pub(super) pssm_making: psi_round::PssmMaking<'a>,
    pub(super) psi_found_before: Option<psi_round::FoundBefore>,
    pub(super) psiblast_hits_found: Option<Vec<usize>>,
    /// The `-subject` records that NCBI's scope reads for each query, by each format's batches
    /// (`FormatReads`): the batches of `db_subject::refuse_weak_reads` and the records that the
    /// run's later calls find held (`BlastpReports::record_hits`). `None` where the call reads no
    /// `-subject` records with parsed ids or the run's reads cannot be refused
    /// (`BlastpReports::records_reads`): nothing made or moved for each call. Its reports' reads
    /// are made by `run_call` after PHI-BLAST's split by pattern occurrence
    /// (`FormatReads::add_run_reads`), with the run's subject indices.
    pub(super) record_reads: Option<Box<FormatReads>>,
    pub(super) engine_counts: EngineCounts,
    pub(super) uncut: Option<UncutLists>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The batches of a `-db` call's later formats whose prefetch reads where the first format's does
/// not or the reverse (`common::database::FormatBatches`: outfmt 6 after outfmt 8, or an archive
/// after outfmt 6), as their own command line's run prefetches them, for the walks, the run
/// records and the checks of their throw answers (`db_subject::FormatAnswer::by_other`; lead
/// decision L19 (1) of line RG item X7-2h). The `-subject` calls have `FormatReads`.
#[derive(Debug)]
pub(super) struct OtherBatches {
    /// Those formats' prefetch format (the first's; they prefetch alike).
    format: crate::algorithm::common::database::PrefetchFormat,
    batches: crate::algorithm::common::database::FormatBatches,
    /// `ReportValues::psiblast_prefetched` of these batches.
    psiblast_prefetched: Option<Vec<Vec<usize>>>,
}

impl OtherBatches {
    /// Those of the call's prefetch formats `formats` (in order) at its limit `limit`, made by
    /// `batches_of`, with psiblast's prefetched subjects of their first format (by position),
    /// `traceback` (as `ReportValues::psiblast_prefetched` of a call of that format first);
    /// `None` where every format's batches are the first's.
    #[inline(never)]
    fn of(
        formats: &[crate::algorithm::common::database::PrefetchFormat],
        limit: Option<i32>,
        batches_of: impl Fn(crate::algorithm::common::database::PrefetchFormat) -> BatchPrefetch,
        traceback: impl FnOnce(usize) -> Option<Vec<Vec<usize>>>,
    ) -> Option<Box<Self>> {
        let mut other = None;
        let batches =
            crate::algorithm::common::database::FormatBatches::of(formats, limit, |format| {
                other = Some(format);
                batches_of(format)
            });
        let format = other?;
        let first = (0..formats.len()).find(|&index| batches.by_other(index))?;
        Some(Box::new(OtherBatches {
            format,
            batches,
            psiblast_prefetched: traceback(first),
        }))
    }
}

/// The batches of one throw answer of a call (`ReportPrep::answer_batches`).
#[derive(Clone, Copy)]
struct AnswerBatches<'a> {
    /// How its formats' run prefetches (`PrefetchFormat`).
    format: crate::algorithm::common::database::PrefetchFormat,
    batches: &'a BatchPrefetch,
    /// psiblast's prefetched subjects by query (`ReportValues::psiblast_prefetched`).
    psiblast_prefetched: Option<&'a [Vec<usize>]>,
}

/// The hit lists of a search before the formatters' cut, with their engine counts, kept for the
/// formats that read them beside formats that cut them (`ReportSetup::keeps_uncut`: the archive,
/// LOSAT_X_PSIARCH); the steps after `report_values` that change the cut lists change these too
/// (`shift_and_split_hit_lists`, `HeldLetters::recounted`).
///
/// No NCBI counterpart: NCBI's formatters cut a copy of the round's results (`PruneSeqalign`),
/// whose results the archive writes as they are (`WriteArchive`).
pub(super) struct UncutLists {
    pub(super) hit_lists: Vec<Option<BlastpHitList>>,
    pub(super) engine_counts: EngineCounts,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-776
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-309
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:420-450
/// The `-subject` records (by subject index) that NCBI's scope reads for each query of a call,
/// which it holds after the query's batch (`ReportValues::record_reads`), in two parts. Its
/// loads (`loads`): where the batch prefetches, the records of all of its Seq-aligns before the
/// formatter's cut (`seq_align_subjects`: `BlastFormatter_PreFetchSequenceData` reads them, as its
/// count; psiblast's and deltablast's lists longer than `-max_target_seqs`, XML's too, whose cut
/// comes before the PSSM); where it reads one by one (its prefetch off or failing, or not run for
/// the format, `BatchPrefetch::loads_one_by_one`), those that each format's reports read
/// (`reports`, by how the format reads them, `ReportReading`, the first format's first: the reads
/// that the scope holds after them), of the lists after the cut: a pairwise report's in its
/// writer's order (`pairwise_read_order`), the others' by their rows in the Seq-aligns' order
/// (`ListedTitles::fetched_ranks` of `BlastpReport::report_rows`: none for outfmt 8, 9 and 12 and
/// a table of fields that read no subject; a library call that writes several formats checks
/// each format by its own, review 2 of line DBID item s7wk-pscut, S3). Its PSSM's reads (`pssm`): where the call makes a
/// PSSM (a next round, or `-out_pssm` with `-save_pssm_after_last_round`), the records that the
/// PSSM, made after the reports, reads by their Seq-align ids, every subject with a Seq-align
/// below `-inclusion_ethresh`, in their order (`database::pssm_included`), each a lookup that can
/// find a record held before it weakly (`db_subject::refuse_weak_reads`); in a batch that
/// prefetches, records that the prefetch loaded, which matter to the archive's check alone (a
/// later batch's PSSM after the run's first archive, `db_subject::refuse_archive_reads`, line
/// DBID item VUB: z.ps.sp.VU.B.pm); whether that PSSM reaches a file (`pssm_filed`). Probes of
/// line DBID item s7wk-pscut (`blastdb-ids-20261021/R/ad70/pscut/i1/probe/`): pscut, pscutx (the prefetch loads a record
/// beyond the cut, which a later batch that reads one by one finds), psi2off (the PSSM of such a
/// batch reads one), psw2 (the PSSM takes a weakly found record's letters); review 1
/// (`R/ad71/pscutrv1/work/p/`): p1 (a record that the PSSM alone reads comes after the reports'),
/// ge8, pw2f (outfmt 8 and a table of fields that read no subject: the PSSM reads alone). Empty
/// where the subjects are no `-subject` records with parsed ids.
#[derive(Debug, Default)]
pub(super) struct RecordReads {
    loads: Vec<Vec<usize>>,
    reports: Vec<(ReportReading, Vec<Vec<usize>>)>,
    pssm: Vec<Vec<usize>>,
    /// Whether the PSSM of `pssm` reaches a file (`-out_pssm`, `-out_ascii_pssm`): the last
    /// round's (`-save_pssm_after_last_round`), or the next round's, which NCBI writes at the top
    /// of that round (`SavePssmToFile`), before the round's archive ends a run of `-subject`
    /// (exit 3, `Empty reference for CSearchDatabase`). Without a file the PSSM reaches only the
    /// next round's search, whose archive NCBI does not write: the archive's check leaves its reads
    /// out (`pssm_reads`).
    pssm_filed: bool,
}

/// Pushes the records `subjects` onto `reads`, each once where it follows itself (a subject's
/// HSPs follow each other in its list).
fn push_subjects(reads: &mut Vec<usize>, subjects: impl IntoIterator<Item = usize>) {
    for subject in subjects {
        if reads.last() != Some(&subject) {
            reads.push(subject);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678
/// The subjects of the Seq-aligns of `hit_list`, each once, in their order: those that a batch's
/// prefetch loads (`BlastFormatter_PreFetchSequenceData`), psiblast's before its formatter's cut.
/// The one producer of them, of a database's subjects (`ReportValues::psiblast_prefetched`) and
/// of the `-subject` records (`RecordReads`).
fn seq_align_subjects(hit_list: &Option<BlastpHitList>) -> Vec<usize> {
    let mut subjects = Vec::new();
    push_subjects(
        &mut subjects,
        database::ListedTitles::reported_ranks(std::slice::from_ref(hit_list)),
    );
    subjects
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530 (cited at
// `x_pairwise_par::QueryGroup::read_order`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126 (cited at
// `pairwise_read_order`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2110-2116 (cited at
// `pairwise_read_order`)
/// How the reports of a format read the `-subject` records of a query whose batch reads one by one
/// (`RecordReads::add_report_reads`), as its writer reads them (its read plan,
/// `BlastpReport::read_as`): a pairwise report (outfmt 0 to 4, PHI-BLAST's archive as outfmt 0's)
/// those of its description lines, then of its alignments (`pairwise_read_order`, the database's
/// order too: line DBID-HLB item hlb-b3, review rvb3 B1, S1: PHI-BLAST's report looks up every
/// pattern occurrence's description lines before the alignments, and nothing where occurrence 1
/// has no hits; with `-sorthits`, in the sorted order: line DBID item s7sort), every other format
/// by the rows that read the subject, in the Seq-aligns' order of the results that it looks up in
/// turn (`ListedTitles::fetched_ranks` of `PhiCall::lookup_results`). The reads are a function of
/// it alone, so the formats of a library call that read alike share one list, and those that read
/// otherwise (outfmt 0 and 6 of one PHI-BLAST call) keep their own (review rvb3 B1's note).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ReportReading {
    /// The rows that read the subject (`BlastpReport::report_rows`).
    Rows(crate::report::tabular::SubjectFetch),
    /// A pairwise report's reading (`pairwise_reading`).
    Pairwise(crate::report::pairwise::PairwiseReading),
}

impl RecordReads {
    /// The loads of the prefetch of each query's batch, of `hit_lists` before the formatter's
    /// cut; none yet for a query whose batch reads one by one (`one_by_one`).
    pub(super) fn prefetched(
        hit_lists: &[Option<BlastpHitList>],
        one_by_one: impl Fn(usize) -> bool,
    ) -> Self {
        RecordReads {
            loads: (0..hit_lists.len())
                .map(|query| {
                    if one_by_one(query) {
                        Vec::new()
                    } else {
                        seq_align_subjects(&hit_lists[query])
                    }
                })
                .collect(),
            reports: Vec::new(),
            pssm: Vec::new(),
            pssm_filed: false,
        }
    }

    /// Adds the reads of a PSSM made from `hit_lists` (as the PSSM takes them, PHI-BLAST's `phi`
    /// from the first pattern occurrence's result, `PhiCall::pssm_input`) for each query, its
    /// batch's prefetch on or off: its subjects with a Seq-align below `inclusion_ethresh`, in
    /// their order; `filed`: whether the PSSM reaches a file (`pssm_filed`).
    pub(super) fn add_pssm_reads(
        &mut self,
        (hit_lists, phi): (&[Option<BlastpHitList>], Option<&super::phi_hooks::PhiCall>),
        (inclusion_ethresh, filed): (f64, bool),
    ) {
        let input = super::phi_hooks::PhiCall::pssm_input(phi, hit_lists);
        let hit_lists = &input[..];
        self.pssm_filed = filed;
        self.pssm = (0..self.loads.len())
            .map(|query| match hit_lists[query].as_ref() {
                Some(hit_list) => database::pssm_included(hit_list, inclusion_ethresh)
                    .map(|hsp_list| hsp_list.oid as usize)
                    .collect(),
                None => Vec::new(),
            })
            .collect();
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904 (cited at
    // `ListedTitles::fetched_ranks`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2056 (cited at
    // `PhiCall::lookup_results`)
    /// Adds the reads of the reports of each query whose batch reads one by one, of the results
    /// of the final hit lists `hit_lists` (after the formatter's cut) that its report looks up in
    /// turn (`PhiCall::lookup_results`: PHI-BLAST's call `phi`, by pattern occurrence, after its
    /// split; line DBID-HLB item hlb-b3, review rv2c3 B3: a PHI-BLAST report reads occurrence 1's
    /// result first, where the merged list put a later occurrence's subject first and the in-order
    /// rule of `db_subject::refuse_weak_reads` wrote that subject's own record where NCBI shows
    /// the record found before it), with the engine's counts `engine_counts` (PHI-BLAST's are 0,
    /// so a row of `nident` alone reads none of its subjects), by each of the readings `readings`
    /// of the call's formats (the first format's first), each once: a table's rows
    /// (`ListedTitles::fetched_ranks`), a pairwise report's order (`pairwise_read_order`, of the
    /// hits joined as the pairwise writer joins the records `parsed`,
    /// `db_subject::read_joins`, and psiblast's later round's previous set `found_before`).
    pub(super) fn add_report_reads(
        &mut self,
        (hit_lists, phi, engine_counts): (
            &[Option<BlastpHitList>],
            Option<&super::phi_hooks::PhiCall>,
            &EngineCounts,
        ),
        (parsed, found_before): (
            &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
            Option<&[bool]>,
        ),
        one_by_one: impl Fn(usize) -> bool,
        readings: impl IntoIterator<Item = ReportReading>,
    ) {
        for reading in readings {
            if self.reports.iter().any(|(added, _)| *added == reading) {
                continue;
            }
            let reads = (0..self.loads.len())
                .map(|query| {
                    let mut reads = Vec::new();
                    if one_by_one(query) {
                        let results =
                            super::phi_hooks::PhiCall::lookup_results(phi, hit_lists, query);
                        match reading {
                            ReportReading::Rows(rows) => push_subjects(
                                &mut reads,
                                results.iter().flat_map(|result| {
                                    database::ListedTitles::fetched_ranks(
                                        (std::slice::from_ref(result), query),
                                        rows,
                                        engine_counts,
                                    )
                                }),
                            ),
                            ReportReading::Pairwise(pairwise) => push_subjects(
                                &mut reads,
                                pairwise_read_order(
                                    parsed,
                                    results,
                                    query,
                                    engine_counts,
                                    pairwise,
                                    found_before,
                                )
                                .subjects(),
                            ),
                        }
                    }
                    reads
                })
                .collect();
            self.reports.push((reading, reads));
        }
    }

    /// The loads of the queries `queries` (a query batch) for a format whose reports read the
    /// subjects as `reading` (`None`: the first format's): its prefetch's or, where it reads one
    /// by one, its reports' reads in their order.
    pub(super) fn format_loads(
        &self,
        queries: Range<usize>,
        reading: Option<ReportReading>,
    ) -> impl Iterator<Item = usize> + '_ {
        let reports = match reading {
            Some(reading) => self.reports.iter().find(|(added, _)| *added == reading),
            None => self.reports.first(),
        };
        self.loads
            .get(queries.clone())
            .into_iter()
            .chain(reports.and_then(|(_, reads)| reads.get(queries)))
            .flatten()
            .flatten()
            .copied()
    }

    /// The reads by the run's subject indices, where the call's subject 0 is the run's
    /// `first_subject`: a call of deltablast's round 1 of a later subject, whose subject set is that
    /// one record (`DeltaResult::first_subject`; line DBID item s7wk-dl). Every other call's
    /// subject 0 is the run's (`first_subject` 0: nothing to renumber).
    pub(super) fn numbered_from(mut self, first_subject: usize) -> Self {
        if first_subject > 0 {
            let reports = self.reports.iter_mut().flat_map(|(_, reads)| reads);
            for subject in self
                .loads
                .iter_mut()
                .chain(reports)
                .chain(&mut self.pssm)
                .flatten()
            {
                *subject += first_subject;
            }
        }
        self
    }

    /// The PSSM's reads of the queries `queries` (a query batch), in their order; for the archive's
    /// check (`archive`), none where the PSSM reaches no file (`pssm_filed`).
    pub(super) fn pssm_reads(
        &self,
        queries: Range<usize>,
        archive: bool,
    ) -> impl Iterator<Item = usize> + '_ {
        self.pssm
            .get(queries)
            .filter(|_| !archive || self.pssm_filed)
            .into_iter()
            .flatten()
            .flatten()
            .copied()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The `-subject` records that NCBI's scope reads for each query of a call (`RecordReads`) as
/// each of the call's formats' own command line's run reads them (a library call that writes
/// several formats, `api::local_blast`): by the batches of the call's prefetch (`first`, those of
/// the first format, `ReportValues::batch_prefetch`), or, for a later format whose prefetch reads
/// nothing where the first's reads or the reverse (`PrefetchFormat::batches_as`: psiblast's
/// outfmt 8, 9 and 11 below `PRE_FETCH_SEQS_LIMIT=2147483647`), by its own (`other`, the one
/// other answer of `s_PreFetchSeqs`, `common::database::FormatBatches`, as blastn's, tblastn's and
/// tblastx's refusals take it). Line DBID item s7wk-pscut, fix round 1d
/// (`blastdb-ids-20261021/R/ad74/s7dl/fix1d3/p/`, lib.*.pd.f6f8): psiblast's outfmt 8 after
/// outfmt 6 with `-num_iterations 2` was checked by outfmt 6's prefetch and written, where its
/// own run's PSSM reads the records one by one and takes one for the other.
#[derive(Debug, Default)]
pub(super) struct FormatReads {
    first: RecordReads,
    /// The reads by the other answer's batches (`batches`).
    other: Option<RecordReads>,
    /// The batches of each format (`common::database::FormatBatches`).
    batches: crate::algorithm::common::database::FormatBatches,
    /// How the call's formats read the subjects (the first format's first,
    /// `keep_report_readings`), whose reads `add_report_reads` makes.
    report_readings: Vec<ReportReading>,
}

// Its steps are out of line (`#[inline(never)]`): a call makes the reads only where its run's
// reads can be refused (`BlastpReports::records_reads`), and `report_values`, which every call
// runs, keeps none of their code (line DBID s7dl, the Owner's P4 kind K2 of 2026-12-06).
impl FormatReads {
    /// The loads of the prefetch of each query's batch of `hit_lists` before the formatter's cut
    /// (`RecordReads::prefetched`), by the call's batches `call` and, where a later format of the
    /// prefetch formats `formats` (the call's, in order) answers otherwise at the limit `limit`,
    /// by the batches that `batches_of` makes for that format.
    #[inline(never)]
    pub(super) fn of(
        hit_lists: &[Option<BlastpHitList>],
        call: &BatchPrefetch,
        formats: impl Iterator<Item = crate::algorithm::common::database::PrefetchFormat>,
        limit: Option<i32>,
        batches_of: impl Fn(crate::algorithm::common::database::PrefetchFormat) -> BatchPrefetch,
    ) -> Self {
        let formats: Vec<_> = formats.collect();
        let batches =
            crate::algorithm::common::database::FormatBatches::of(&formats, limit, batches_of);
        let other = batches.other().map(|batches| {
            RecordReads::prefetched(hit_lists, |query| batches.loads_one_by_one(query))
        });
        FormatReads {
            first: RecordReads::prefetched(hit_lists, |query| call.loads_one_by_one(query)),
            other,
            batches,
            report_readings: Vec::new(),
        }
    }

    /// Each reads' `RecordReads::add_pssm_reads` (the same reads, whatever the batches).
    #[inline(never)]
    pub(super) fn add_pssm_reads(
        &mut self,
        hit_lists: (&[Option<BlastpHitList>], Option<&super::phi_hooks::PhiCall>),
        call: &BatchPrefetch,
        pssm: (f64, bool),
    ) {
        for (_, reads) in self.reads_mut(call) {
            reads.add_pssm_reads(hit_lists, pssm);
        }
    }

    /// Keeps how the call's formats read the subjects, `readings` (the first format's first,
    /// `report_values`), whose reads the reports make (`add_report_reads`).
    #[inline(never)]
    pub(super) fn keep_report_readings(
        &mut self,
        readings: impl IntoIterator<Item = ReportReading>,
    ) {
        self.report_readings = readings.into_iter().collect();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2056 (cited at
    // `PhiCall::lookup_results`)
    /// The reads of the `-subject` records by the reports of each query whose batch reads one by
    /// one, in the order of its lookups (`PhiCall::lookup_results`, the one producer of that order
    /// for the database walk, the pairwise reads and the prefetch's texts), a pairwise report's as
    /// its writer reads them (`ReportReading`, the database's order: line DBID-HLB item hlb-b3,
    /// review rvb3 B1, S1). PHI-BLAST's report looks occurrence 1's result up first (review rv2c3
    /// B3), so the call makes them after its split. Then the reads get the run's subject indices
    /// (`DeltaResult::first_subject`).
    #[inline(never)]
    pub(super) fn add_run_reads(
        &mut self,
        lists: (
            &[Option<BlastpHitList>],
            Option<&super::phi_hooks::PhiCall>,
            &EngineCounts,
        ),
        (parsed, found_before): (
            &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
            Option<&super::psi_round::FoundBefore>,
        ),
        call: &BatchPrefetch,
        delta_result: Option<super::DeltaResult<'_>>,
    ) {
        let found_before = found_before.map(|found| found.found.as_slice());
        self.add_report_reads(lists, (parsed, found_before), call);
        let first_subject = delta_result.map_or(0, |result| result.first_subject);
        // The reads are numbered by value.
        let reads = std::mem::take(self);
        *self = reads.numbered_from(first_subject);
    }

    /// Each reads' `RecordReads::add_report_reads` of the kept readings (`keep_report_readings`),
    /// of the final hit lists `lists` (PHI-BLAST's call's by pattern occurrence, after its split)
    /// and the pairwise reports' joins and previous set `pairwise`, the first's by the call's
    /// batches `call`.
    #[inline(never)]
    pub(super) fn add_report_reads(
        &mut self,
        lists: (
            &[Option<BlastpHitList>],
            Option<&super::phi_hooks::PhiCall>,
            &EngineCounts,
        ),
        pairwise: (
            &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
            Option<&[bool]>,
        ),
        call: &BatchPrefetch,
    ) {
        let readings = std::mem::take(&mut self.report_readings);
        for (batches, reads) in self.reads_mut(call) {
            reads.add_report_reads(
                lists,
                pairwise,
                |query| batches.loads_one_by_one(query),
                readings.iter().copied(),
            );
        }
        self.report_readings = readings;
    }

    fn reads_mut<'a>(
        &'a mut self,
        call: &'a BatchPrefetch,
    ) -> impl Iterator<Item = (&'a BatchPrefetch, &'a mut RecordReads)> {
        std::iter::once((call, &mut self.first))
            .chain(self.batches.other().zip(self.other.as_mut()))
    }

    /// `RecordReads::numbered_from` of each reads.
    #[inline(never)]
    pub(super) fn numbered_from(mut self, first_subject: usize) -> Self {
        self.first = self.first.numbered_from(first_subject);
        self.other = self.other.map(|reads| reads.numbered_from(first_subject));
        self
    }

    /// The batches and the reads of the call's format `index`: the call's batches `call` and the
    /// first's reads, or the other's.
    pub(super) fn format<'a>(
        &'a self,
        index: usize,
        call: &'a BatchPrefetch,
    ) -> (&'a BatchPrefetch, &'a RecordReads) {
        match &self.other {
            Some(reads) if self.batches.by_other(index) => {
                (self.batches.format(index, call), reads)
            }
            _ => (call, &self.first),
        }
    }
}

/// The first format of a call (of `requested_formats`, its reports) as NCBI's prefetch of
/// each query batch asks it (`shared::PrefetchFormat`, the one owner of whether a batch prefetches):
/// the one producer of it for the call's batches (`report_values`) and its reads of the headers
/// (`database::CallTitles::new`). A call writes at least one format; outfmt 0 stands for none.
pub(super) fn prefetch_format(
    archive_after_prefetch: bool,
    requested_formats: &[BlastpReport],
) -> crate::algorithm::common::database::PrefetchFormat {
    requested_formats.first().map_or(
        crate::algorithm::common::database::PrefetchFormat::of(
            crate::blastinput::app::output_format::PAIRWISE,
            archive_after_prefetch,
        ),
        |outfmt| outfmt.prefetch_format(archive_after_prefetch),
    )
}

/// Which rows of the reports of a call's first format `first` (as its writer reads the subjects,
/// `BlastpReport::read_as`; `None`: none, whose batches prefetch as `prefetch_format`) read the
/// subjects' Bioseqs (`BlastpReport::report_rows`): the one answer for the loads of a database's
/// subjects (`prefetch_reported_subjects`) and, for a call without a format, the reads of the
/// `-subject` records (`report_values`).
fn first_report_rows(
    first: Option<BlastpReport>,
    prefetch_format: crate::algorithm::common::database::PrefetchFormat,
    archive_after_prefetch: bool,
) -> crate::report::tabular::SubjectFetch {
    first.map_or(
        prefetch_format.report_rows(crate::report::tabular::SubjectFetch::Every),
        |first| first.report_rows(archive_after_prefetch),
    )
}

/// How the reports of a call's format whose writer reads the subjects as `plan` (its read plan,
/// `BlastpReport::read_plans`) read the `-subject` records one by one (`ReportReading`): a
/// pairwise report as its view reads them (`pairwise_reading`), every other format by its rows
/// (`BlastpReport::report_rows`). The one producer for the reads that a call makes
/// (`RecordReads::add_report_reads`, `report_values`) and those that `prefetch_call`'s refusals
/// take of each format after the first.
pub(super) fn format_report_reading(
    plan: BlastpReport,
    args: &ResolvedBlastpArgs,
) -> ReportReading {
    pairwise_reading(args, plan).map_or_else(
        || ReportReading::Rows(plan.report_rows(args.archive_after_prefetch())),
        ReportReading::Pairwise,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1025-1033
/// The number of HSP lists of each query's hit list that the formatter's cut to `max_target_seqs`
/// subjects keeps where the subjects are `-subject` records read with `-parse_deflines`
/// (`records`, by subject index, `prefetch_call`'s `records_parsed`): a following record whose
/// Seq-align id matches the one before it counts as the same subject (`pruned_kept`, the one count
/// of that cut), as the reports show the two in one hit (`db_subject::rank_joins_in_hit`). Line
/// DBID item s7v-mts: `emb||X` after `gb||X`, where NCBI keeps one more record (row
/// `db.x7.s7.v.ps.u.mts1`; line DBID item s7v: `gb|X.1|` after `gb|X|`, row `db.x7.s7.v.ps.mts1`).
/// A database's lists: `ListedTitles::joined_cut`; the frame of both: `database::lists_kept`.
fn records_joined_cut(
    hit_lists: &[Option<BlastpHitList>],
    records: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    max_target_seqs: usize,
) -> Vec<usize> {
    let Ok(kept) = database::lists_kept(hit_lists, max_target_seqs, |_, hsp_lists| {
        crate::algorithm::common::database::pruned_kept(
            max_target_seqs,
            hsp_lists
                .iter()
                .map(|hsp_list| Ok::<_, std::convert::Infallible>(hsp_list.oid as usize)),
            |&earlier, &later| {
                Ok(crate::report::db_subject::rank_joins_in_hit(
                    records, earlier, later,
                ))
            },
        )
    });
    kept
}

/// What the reports read of the Seq-aligns of the final hit lists, made from them before any
/// report (the lists are in the Seq-aligns' order, `ListedTitles::seqalign_order`): whether and how each batch prefetches the
/// subjects, the PSSMs' reads, `-out_pssm`'s PSSM files (`PssmFiles`, each saved after its
/// query's report) and a psiblast round's outcome, psiblast's cut of the lists to the formatter's
/// (after the prefetch's ranks and the PSSMs, which read the lists before it; `records_parsed`
/// gives the `-subject` records whose ids the cut compares, `records_joined_cut`), and the
/// identities that the reports show (`recount_shown_identities`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1549-1551
pub(super) fn report_values<'a>(
    setup: &ReportSetup<'_>,
    listed_subjects: &'a Option<database::ListedSubjects>,
    listed_titles: &'a Option<database::ListedTitles<'_>>,
    shown_subjects: ShownSubjects<'a>,
    hit_lists: &mut [Option<BlastpHitList>],
    prefetch_limit: Option<i32>,
    records_parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
) -> Result<ReportValues<'a>> {
    let ReportSetup {
        args,
        reports,
        ranges,
        query_records,
        query_batches,
        database,
        requested_formats,
        list_cut,
        keeps_uncut,
        contexts,
        gapped_params,
        ..
    } = *setup;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:804-813
    // psiblast's Seq-aligns are those of its larger traceback hit lists (`traceback_hitlist_size`):
    // the `# N hits found` line of -outfmt 7 counts them all, and the formatter keeps the first
    // `max_target_seqs` subjects that have one (the pairwise report shows at most as many, its
    // numbers of descriptions and alignments).
    // NCBI's cut counts the Seq-aligns of subjects whose Seq-align ids match as those of one
    // subject (`PruneSeqalign`, cited at `joined_cut`): a copy of one record that follows
    // another is kept with it; where it keeps another subject for others, the run is LOSAT's
    // refusal before any format is written. `-subject` records read with `-parse_deflines`
    // (`records_parsed`) are cut so too: a following record whose Seq-align id matches is kept
    // with the one before it (`records_joined_cut`).
    // The archive holds the results as the search made them: no formatter cuts rpsblast's merged
    // volumes or psiblast's lists before `WriteArchive` (the other formats' formatters cut them).
    // psiblast's XML formatter cuts the round's results themselves (`TrimSeqAlign`, the subjects
    // that `PruneSeqalign` keeps) before the round's PSSM and inclusion set are made from them
    // (psiblast_app.cpp:273-309); the other formats cut a copy after them (`BlastpApp::list_cut`).
    use crate::algorithm::blastp::args::ListCut;
    let prunes_lists = list_cut != ListCut::Uncut;
    let cuts_before_pssm = list_cut == ListCut::BeforePssm;
    let psiblast_kept: Option<Vec<usize>> = match (args.app, listed_titles.as_ref()) {
        (_, Some(titles)) if prunes_lists => {
            Some(titles.joined_cut(setup.ranges.searched_base, hit_lists, args.max_target_seqs)?)
        }
        (_, None) if prunes_lists && !records_parsed.is_empty() => Some(records_joined_cut(
            hit_lists,
            records_parsed,
            args.max_target_seqs,
        )),
        _ => None,
    };
    let archive_after_prefetch = args.archive_after_prefetch();
    let prefetch_format = prefetch_format(archive_after_prefetch, requested_formats);
    // The first format as its writer reads the subjects (`BlastpReport::read_as`): PHI-BLAST's
    // archive reads as outfmt 0, whose batches prefetch where `prefetch_format` (the archive's)
    // runs and load the subjects one by one elsewhere.
    let first_read = requested_formats
        .first()
        .map(|outfmt| outfmt.read_as(args.phi.is_some()));
    // The call's `PRE_FETCH_SEQS_LIMIT` (`prefetch_limit`, read once by
    // `refuse_prefetch_environment`): the batches' `BatchPrefetch` below
    // (`shared::BatchPrefetch::limit`), the loaded-before record and the reads of the titles
    // (`prefetch_reported_subjects`) take it (review 3 of line RG-KB item 9b-2, R3-L2), as every
    // other reader of the call's prefetch does (`BatchPrefetch::limit`).
    // Whether the batches prefetch the subjects of a database, and whether that looks their
    // taxids up (`prefetch_reported_subjects`'s `prefetch_messages`).
    let batches_prefetch = listed_titles.is_some()
        && first_read.is_some_and(|outfmt| {
            crate::algorithm::common::database::prefetches_subjects_at(
                Some(outfmt.prefetch_format(archive_after_prefetch)),
                prefetch_limit,
            )
        });
    let prefetch_taxids =
        batches_prefetch && database.is_some_and(|database| database.taxdb_found());
    // Whether that prefetch reads the subjects though the first format reads nothing of them
    // (the Seq-annots with `PRE_FETCH_SEQS_LIMIT=2147483647`, a table of fields that read nothing
    // of the subject): a subject with parsed Seq-ids that it cannot read as NCBI does is refused
    // with or without `taxdb.bti` (`ListedTitles::check_prefetched`).
    let prefetch_only =
        batches_prefetch && first_read.is_some_and(|outfmt| !outfmt.reads_subjects());
    // For psiblast and rpsblast (`prunes_after_traceback`), Seq-aligns read every subject of the
    // traceback hit lists before `PruneSeqalign` cuts them to `-max_target_seqs`: note the first
    // subject rank with a replaced title byte per query before the cut, and the reads
    // (`ListedTitles::title_posts`; empty when no reader met such a title, zero work on clean
    // databases). Also where the format cuts nothing (outfmt 11 and 18), whose batches' prefetch
    // may stop as well (`ListedTitles::prefetch_failure`).
    let traceback_titles = match (listed_titles.as_ref(), database) {
        (Some(titles), Some(database))
            if args.app.prunes_after_traceback() && database.seqdb().replaced_titles() =>
        {
            titles.traceback_titles(hit_lists)
        }
        _ => Vec::new(),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678 (cited at
    // `seq_align_subjects`)
    // NCBI's prefetch reads the subject of every Seq-align of a batch's results, which are
    // psiblast's before its formatter's cut: the subjects of the traceback hit lists, also those
    // beyond `max_target_seqs` that no report shows (`seq_align_subjects`). Their ranks, by
    // query, for the prefetch (`ListedTitles::check_prefetched_traceback`, `ListedTitles::batch_prefetch`).
    let psiblast_prefetched: Option<Vec<Vec<usize>>> = (args.app.prunes_after_traceback()
        && batches_prefetch)
        .then(|| hit_lists.iter().map(seq_align_subjects).collect());
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:291-309
    // psiblast's PSSM is made from the Seq-aligns of the round's results, before the
    // formatter's cut (kept here, `psi_round::PssmMaking`); its files are made after the call's
    // walk of the loads (`psiblast_pssms`, `prefetch_reported_subjects`), and each query's file is
    // saved after that query's report, among its posts (`report_call`'s `pssm_posts_after`,
    // `PssmFiles::take_read_warnings`; psiblast_app.cpp:319-321). A refusal before the reports
    // (`refuse_unreportable` in `prefetch_call`) leaves every PSSM file as it was; a report write
    // error ends the run after the files of the queries already reported (`PssmFiles`).
    // Whether each query's batch prefetches (`shared::BatchPrefetch`), by the first format and
    // the Seq-aligns of its results, one for each HSP or, `-ungapped`, for each subject
    // (`blastp_seq_aligns`; psiblast's and rpsblast's before the cut, as `psiblast_hits_found`
    // below): a batch whose prefetch is off, every batch of psiblast's outfmt 8, 9 and 11 but
    // with `PRE_FETCH_SEQS_LIMIT=2147483647` (review 5 of line DBID pfoff-4, H2), reads its
    // subjects one by one, for the PSSM too. The rounds of
    // one psiblast query share NCBI's scope, but every subject that a round whose prefetch is off
    // reads one by one is refused there (its reports and its PSSM, below), so no weak match
    // reaches a later round (review 2 of line DBID weakbatch, L1).
    let batch_ranges: Vec<std::ops::Range<usize>> = query_batches
        .iter()
        .map(|batch| batch.searched.clone())
        .collect();
    // A call of deltablast's round 1 counts its whole batch's
    // (`BlastpReports::batch_seq_aligns`).
    let seq_aligns = |span: Range<usize>| {
        setup.reports.batch_seq_aligns(|| {
            blastp_seq_aligns(&hit_lists[span.clone()], !args.ungapped)
                + setup
                    .unlisted
                    .get(span)
                    .map_or(0, |counts| counts.iter().sum())
        })
    };
    // The prefetch reads the subjects of the batch's results before the cut, as the count, but
    // not one that the batch's scope finds as a query (`ListedTitles::prefetch_fails`, after the
    // finds of `resolve_seen_queries`); deltablast's one prefetch of a batch fails at another
    // call's too (`BlastpReports::batch_others`).
    let fails = |span: Range<usize>| {
        setup.reports.batch_others.prefetch_fails
            || listed_titles
                .as_ref()
                .is_some_and(|titles| titles.prefetch_fails(&hit_lists[span.clone()], span))
    };
    let batches_of = |format| {
        crate::algorithm::common::database::BatchPrefetch::at(
            prefetch_limit,
            format,
            hit_lists.len(),
            0,
            &batch_ranges,
            (&seq_aligns, &fails),
        )
    };
    // The call's own batches: an instance of `BatchPrefetch::at` of their own (its closures by
    // value), whose one caller inlines it as dev's does; `batches_of` (the same closures by
    // reference) makes only a later format's other answer (`FormatReads::of`).
    let batch_prefetch = crate::algorithm::common::database::BatchPrefetch::at(
        prefetch_limit,
        prefetch_format,
        hit_lists.len(),
        0,
        &batch_ranges,
        (
            |span: Range<usize>| seq_aligns(span),
            |span: Range<usize>| fails(span),
        ),
    );
    // The `-subject` records that NCBI's scope reads for each query, where `-parse_deflines` read
    // their ids (`prefetch_call`'s `records_parsed`; none otherwise), by the batches of each
    // format's own run (`FormatReads`): first those that a batch's prefetch loads, before the
    // formatter's cut (`RecordReads`). The reads of a batch that reads one by one follow after
    // PHI-BLAST's split (`FormatReads::add_run_reads`, from the readings that `report_values`
    // keeps), a pairwise report's by `pairwise_read_order`. None where the run's reads cannot be
    // refused (`BlastpReports::records_reads`).
    let mut record_reads = (args.parse_deflines
        && listed_titles.is_none()
        && setup.reports.records_reads())
    .then(|| {
        Box::new(FormatReads::of(
            hit_lists,
            &batch_prefetch,
            requested_formats
                .iter()
                .map(|outfmt| outfmt.prefetch_format(archive_after_prefetch)),
            prefetch_limit,
            batches_of,
        ))
    });
    // The batches of a database call's later formats that prefetch by the other answer.
    let other_batches = (database.is_some() && requested_formats.len() > 1)
        .then(|| {
            let formats: Vec<_> = requested_formats
                .iter()
                .map(|outfmt| outfmt.prefetch_format(archive_after_prefetch))
                .collect();
            // As `batches_prefetch` and `psiblast_prefetched` of a call of the format first: by
            // its writer's reads (PHI-BLAST's archive reads as outfmt 0).
            OtherBatches::of(&formats, prefetch_limit, batches_of, |first| {
                let read = requested_formats[first].read_as(args.phi.is_some());
                (listed_titles.is_some()
                    && args.app.prunes_after_traceback()
                    && crate::algorithm::common::database::prefetches_subjects_at(
                        Some(read.prefetch_format(archive_after_prefetch)),
                        prefetch_limit,
                    ))
                .then(|| hit_lists.iter().map(seq_align_subjects).collect())
            })
        })
        .flatten();
    // The numbers of HSPs of psiblast's lists before the formatter's cut (`# N hits found` of
    // outfmt 7), and the cut: here for psiblast's XML report, after the PSSMs otherwise.
    let mut psiblast_hits_found: Option<Vec<usize>> = None;
    let mut cut_lists = |hit_lists: &mut [Option<BlastpHitList>]| {
        psiblast_hits_found = Some(
            hit_lists
                .iter_mut()
                .enumerate()
                .map(|(query, hit_list_opt)| {
                    // psiblast and rpsblast are gapped: outfmt 7's count is the prefetch's.
                    let found = blastp_seq_aligns(std::slice::from_ref(hit_list_opt), true)
                        + setup.unlisted.get(query).copied().unwrap_or(0);
                    if let Some(hit_list) = hit_list_opt {
                        hit_list.prune_by_size(
                            psiblast_kept
                                .as_ref()
                                .map_or(args.max_target_seqs, |kept| kept[query]),
                        );
                    }
                    found
                })
                .collect(),
        );
    };
    if cuts_before_pssm {
        cut_lists(hit_lists);
    }
    // `-out_pssm`'s PSSM, before it is made (a later query's PSSM error reruns the search without
    // the files, review 2 of line DBID weakbatch H2).
    // What the PSSMs read by the subjects' Seq-align ids (`-out_pssm`'s and each round's next
    // one, `ListedTitles::pssm_reads`), refused where one is made: `-out_pssm`'s here, a
    // round's below.
    let pssm_reads = match (
        args.psi_pssm.is_some() || reports.psi_round.is_some(),
        listed_titles.as_ref(),
        database,
    ) {
        (true, Some(titles), Some(database)) => titles.pssm_reads(
            database,
            (hit_lists, setup.phi),
            (
                &batch_prefetch,
                other_batches
                    .as_ref()
                    .and_then(|other| other.batches.other()),
            ),
            args.inclusion_ethresh,
            // The PSSM's own loads look the taxids up whatever the first format
            // (`prefetch_reported_subjects`'s `pssm_loads`); deltablast's scope with a domain
            // database's loader asked first (`ListedTitles::domain_shown`).
            (
                database.taxdb_found(),
                args.delta
                    .as_deref()
                    .and_then(super::DeltaRun::scope_domain)
                    .is_some(),
            ),
        )?,
        _ => database::PssmReads::default(),
    };
    if args.psi_pssm.is_some() {
        pssm_reads.check()?;
    }
    let listed_ordinals = listed_subjects
        .as_ref()
        .zip(database)
        .map(|(listed, database)| (listed.ordinals.as_slice(), database.oid_map()));
    let parsed = listed_titles
        .as_ref()
        .map_or(&[][..], |titles| titles.parsed.as_slice());
    // The subjects' keys alone (the inclusion sets and the PSSMs' rows): their letters are read
    // where the PSSMs are made (`psi_round::PssmMaking::make`).
    let subject_keys = psi_round::SubjectKeys {
        listed_ordinals,
        parsed,
        records: psi_round::id_records(args, shown_subjects),
        reads: &pssm_reads,
        held: None,
        found: psi_round::FoundReads::Keys,
    };
    // The search again of the queries up to a PSSM's stop takes the PSSMs made before it
    // (`BlastpReports::stopped_pssms`), and the Seq-aligns for the messages of their reads in each
    // format's run (`PssmMaking::file_messages`).
    let stopped_pssms = reports
        .stopped_pssms
        .and_then(|stopped| stopped.lock().expect("the stopped PSSMs").take());
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
    // NCBI makes a round's PSSM after the round's reports, from its Seq-aligns before the
    // formatter's cut, and its reads of the subjects' letters by their Seq-align ids resolve in
    // the scope that the reports left: the PSSMs are made where the call's walk of the loads has
    // answered those reads (`psi_round::PssmMaking`, `prefetch_reported_subjects`), from the
    // Seq-aligns kept here; their refusals are made here.
    let psiblast_aligns = (args.psi_pssm.is_some())
        .then(|| psiblast_pssm_aligns(args, hit_lists, ranges, subject_keys))
        .transpose()?;
    // psiblast's rounds: the round's outcome (its inclusion set and the next round's PSSM, from
    // the same Seq-aligns), and the subjects of the previous round's set for its two-part table
    // (`psi_round::round_outcome`).
    let (psi_found_before, next_aligns) = match reports.psi_round {
        Some(io) => psi_round::round_outcome(
            args,
            io,
            hit_lists,
            ranges,
            contexts,
            gapped_params,
            subject_keys,
            setup.phi,
        )?,
        None => (None, None),
    };
    // The PSSM of each round that makes the next round's PSSM (review 1 of line DBID weakbatch,
    // H1: psiblast_app.cpp:291-309 `ComputePssmForNextIteration`) reads the letters of the
    // subjects before the cut by their Seq-align ids.
    if next_aligns.is_some() {
        pssm_reads.check()?;
    }
    // Whether this call makes a PSSM: `-out_pssm`'s, or a round's for the next round.
    let pssm_made = args.psi_pssm.is_some() || next_aligns.is_some();
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248
    // A PSSM reads its subjects from the lists as they stand here (XML's cut, the others' not
    // yet), after the reports, which read them after the cut. It reaches a file where it is
    // `-out_pssm`'s (`psi_pssm`) or where the rounds write their PSSMs (the next round's, made
    // here, at the top of that round).
    if let (true, Some(record_reads)) = (pssm_made, record_reads.as_mut()) {
        let filed = args.psi_pssm.is_some()
            || args
                .psi_rounds
                .as_deref()
                .and_then(crate::algorithm::psiblast::rounds::PsiRoundPlan::file_request)
                .is_some();
        record_reads.add_pssm_reads(
            (hit_lists, setup.phi),
            &batch_prefetch,
            (args.inclusion_ethresh, filed),
        );
    }
    // The lists before the cut, for the formats that read them (the archive beside formats
    // that cut after the PSSM): as the search of those formats alone keeps them, the cut being
    // the formatters' (`PruneSeqalign` of a copy).
    let uncut_lists = (keeps_uncut && !cuts_before_pssm).then(|| hit_lists.to_vec());
    if prunes_lists && !cuts_before_pssm {
        cut_lists(hit_lists);
    }
    // How the reports read the `-subject` records (`format_report_reading` of each read plan; a
    // call without a format by the rows of `prefetch_format`): their reads are made where the
    // reports' lookup order is known, after PHI-BLAST's split by pattern occurrence
    // (`FormatReads::add_run_reads`, `blast_engine::run_call`).
    if let Some(record_reads) = record_reads.as_mut() {
        let first = match first_read {
            Some(plan) => format_report_reading(plan, args),
            None => ReportReading::Rows(first_report_rows(
                None,
                prefetch_format,
                archive_after_prefetch,
            )),
        };
        record_reads.keep_report_readings(
            std::iter::once(first).chain(
                requested_formats
                    .iter()
                    .skip(1)
                    .map(|&outfmt| format_report_reading(outfmt.read_as(args.phi.is_some()), args)),
            ),
        );
    }
    // `-db_hard_mask`: the search read `X` over the masks of the database sequences, and the
    // reports count their stored letters (series NP, M4b).
    let searched_other_letters = psi_round::searched_other_letters(args)
        || args
            .db_mask_resolved
            .as_ref()
            .is_some_and(|mask| mask.kind == crate::blastinput::db_mask::MaskKind::Hard)
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
        // A domain section of deltablast's `-show_domain_hits` counts its positives with the
        // formatter's matrix (deltablast's `-matrix`), not the domain search's.
        || args.shown_matrix() != args.scoring.matrix;
    let recounted = |hit_lists: &mut [Option<BlastpHitList>]| {
        recounted_call_counts(
            (setup.phi.is_some(), args.rps_search.is_some()),
            hit_lists,
            (
                ShownQueries::of(query_records, args, setup.phi),
                shown_subjects,
                args.shown_matrix(),
            ),
            searched_other_letters,
        )
    };
    let engine_counts = recounted(hit_lists);
    let uncut = uncut_lists.map(|mut hit_lists| {
        let engine_counts = recounted(&mut hit_lists);
        UncutLists {
            hit_lists,
            engine_counts,
        }
    });
    crate::utils::stop::check()?;
    Ok(ReportValues {
        prefetch_format,
        batches_prefetch,
        prefetch_taxids,
        prefetch_only,
        psiblast_prefetched,
        traceback_titles,
        batch_ranges,
        batch_prefetch,
        other_batches,
        pssm_reads,
        psiblast_pssms: stopped_pssms,
        // Made where it is returned: made before the reads above, it held the round's outcome
        // (`next_aligns`) in a place of its own, copied once more on every call.
        pssm_making: psi_round::PssmMaking {
            files: psiblast_aligns,
            next: next_aligns,
            shown_subjects,
            listed_ordinals: listed_subjects
                .as_ref()
                .map(|listed| listed.ordinals.as_slice()),
            parsed,
            made: pssm_made,
        },
        psi_found_before,
        psiblast_hits_found,
        record_reads,
        engine_counts,
        uncut,
    })
}

/// The labels that the reports show of the subjects (`report_labels`), each `run_call`'s value of
/// the same name: the subject tag (`subject_input_label`), the numbers of sequences and letters of
/// the `Database:` lines (NCBI's `Int8`), the database's sums as NCBI's `Int8` values (`shown_database`, `None` for
/// a subject set: the XML report's `db-num`, `db-len` and their overflow), and the context of the
/// tabular reports.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:138-139
pub(super) struct ReportLabels {
    pub(super) subject_input_label: Vec<u8>,
    pub(super) shown_num_sequences: i64,
    pub(super) shown_total_letters: i64,
    pub(super) shown_database: Option<crate::report::pairwise::PairwiseDatabase>,
    pub(super) context: ReportContext,
}

/// The labels that the reports show of the subjects: the subject tag, the numbers of sequences and
/// letters of the `Database:` lines (`shown_records`: the records that the reports show,
/// `shown_of`'s), and the context of the tabular reports, with their `# Database:` line.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:120-122
pub(super) fn report_labels(
    setup: &ReportSetup<'_>,
    shown_records: &[FastaRecord],
) -> ReportLabels {
    let ReportSetup {
        args,
        database,
        subject_label,
        total_db_len,
        ..
    } = *setup;
    let subject_name_label: Vec<u8> = if subject_label.is_empty() {
        crate::utils::os_bytes::os_str_bytes(args.subject.as_os_str()).into_owned()
    } else {
        subject_label.as_bytes().to_vec()
    };
    let subject_input_label = blastp_subject_tag(args, subject_label);
    // The number of sequences that the `Database:` lines show: the sums over the names of the
    // `-db` list (`PairwiseDatabase`, a name given twice twice), or the records of the subject
    // set. With a taxid list the reports show the whole database's totals and the statistics
    // read the list's (line DI-8).
    let shown_database = database.map(|database| database.pairwise_database());
    let shown_num_sequences = match &shown_database {
        Some(shown) => shown.num_sequences,
        None => shown_records.len() as i64,
    };
    let shown_total_letters = match &shown_database {
        Some(shown) => shown.total_letters,
        None => total_db_len,
    };
    let context = ReportContext {
        subject_name: Some(subject_name_label),
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-801
        // The `# Database:` line of outfmt 7 shows the `-db` value as NCBI keeps it: deltablast's
        // also in a domain section of `-show_domain_hits` (`DomainFormatter`).
        database_name: Some(match (args.domain_formatter.as_deref(), database) {
            (Some(formatter), _) => formatter.database_name.clone(),
            (None, Some(database)) => database.name().to_vec(),
            (None, None) => [
                b"User specified sequence set (Input: ".as_slice(),
                &subject_input_label,
                b")",
            ]
            .concat(),
        }),
        program: args.report_program().to_string(),
    };
    ReportLabels {
        subject_input_label,
        shown_num_sequences,
        shown_total_letters,
        shown_database,
        context,
    }
}

#[cfg(test)]
#[path = "report_prep_tests.rs"]
mod tests;
