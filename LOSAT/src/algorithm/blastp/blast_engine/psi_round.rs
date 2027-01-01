//! psiblast's rounds of FASTA queries (`-num_iterations` other than 1; series PS, item PS5a) and of
//! a PSSM query (`-in_pssm` with `-num_iterations` other than 1 or a PSSM file, item PS5b): the
//! round driver (`search_rounds`), which `search_after_formatter` calls for such a run, and the
//! hook of one round's search (`round_outcome`), which `run_resolved_in_pool` calls beside
//! `psiblast_pssms`. Both are cold: blastp's default path only tests
//! `ResolvedBlastpArgs::psi_rounds` and `BlastpReports::psi_round`.
//!
//! The driver runs `run_resolved_in_pool` once per round per query, as NCBI's `CPsiBlast` searches
//! one query per batch and round (psiblast_app.cpp:468, `x_RunLocalPsiBlastIterations`; cited at
//! `algorithm::psiblast::rounds`), on one search pool and the database opened once: round 1 is
//! blastp's search of the FASTA query (with `-in_pssm` the PSSM search of the input PSSM), a later
//! round the PSSM search (`algorithm::pssm_search`) of the PSSM that the engine made from the round
//! before (`PsiSearch::from_engine`), whose query stays the round-1 query. deltablast's round 1 of
//! a batch runs the phases of its calls one at a time for all the batch's queries (their searches,
//! their prefetch, their reports: `search_delta_batch`, as `CDeltaBlast::Run` searches the whole
//! batch before its reports). The outfmt 0 to 4 prolog and outfmt 20's line of the field names are
//! the driver's, before the first batch and so before a PSSM query's request and files
//! (`write_pairwise_prologs`); so is the start of the XML2 and JSON documents, before the query
//! loop (`start_round_documents`: no call writes a prolog); every call writes no epilog, which
//! the driver writes after the last query (outfmt 7's count is that of the rounds). The PSSM files
//! are written between the calls, where NCBI writes them, after the report of the round before
//! (with `-in_pssm` the input PSSM before round 1, `algorithm::psiblast::in_pssm_files`).

use std::borrow::Cow;
use std::io::Write as _;
use std::sync::Arc;

use anyhow::{bail, Result};

use super::{
    blastp_database_name, prefetch_call, report_call, run_resolved_in_pool, search_call,
    write_pairwise_prologs, write_reports_without_queries, BlastpRanges, BlastpReports,
    BlastpSubjectSource, ShownLetters, ShownSubjects, SubjectSet,
};
use crate::algorithm::blastp::args::{ArchiveShare, BlastpCompositionMode, ResolvedBlastpArgs};
use crate::algorithm::blastp::hsp::BlastpHitList;
use crate::algorithm::psiblast::pssm::{
    ncbistdaa_letters, query_pssm, seqalign_pssm_evalue, PssmAlignment, PssmAncillary,
    PssmQueryRecord, PssmScoring, PssmSeqAligns, QueryPssm,
};
use crate::algorithm::psiblast::pssm_save::AsnText;
use crate::algorithm::psiblast::rounds::{
    InclusionSet, IterationState, PsiRoundIo, PsiRoundPlan, PsiRoundShared, RoundFiles,
    RoundOutcome, SetKey,
};
use crate::algorithm::pssm_search::PsiSearch;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::api::local_blast::ReportOutputs;
use crate::blastinput::app::CompositionMode;
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{QueryBatches, QueryScopes};
use crate::blastinput::seq_range;
use crate::core::psi::KarlinBlk;
use crate::report::archive::RunDiagnostics;
use crate::report::db_subject::ParsedSubject;
use crate::stats::KarlinParams;

/// The run of a psiblast search of FASTA queries with `-num_iterations` other than 1, after the
/// query batches are read (`search_after_formatter`): the rounds of each searched batch's query,
/// the epilog, then the stop of the batch after them.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub(super) fn search_rounds(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    query_records: &[FastaRecord],
    searched_queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batches: QueryBatches,
    subjects: &SubjectSet<'_>,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pssm_scope: &crate::algorithm::psiblast::pssm::PssmCheckScope,
) -> Result<()> {
    let mut batches = batches;
    // deltablast's batch that its PSSM engine stops, which runs its steps up to the failing query
    // (`search_stop_batch`).
    let stop_set_up = batches.stop_set_up.take();
    let epilog = batches.stop.is_none();
    // The end of the rounds' PSSM files (`RoundFiles::end`).
    let mut files_end = Ok(());
    // The search strategy's requests (`-export_search_strategy`): one per query, written before
    // its first round (`run_queries`), and the one of the batch that stops the run
    // (`QueryBatches::stop_batch`). NCBI's posts of the bytes replaced in a query's request follow
    // the reader's messages of its batch: round 1's call places them before the query's report
    // (`CallRequests::take_posts`), and an error of the batch after those messages
    // (`write_request_posts`).
    let requests = args.strategy.as_ref().map(|_| {
        crate::algorithm::blastp::archive::requests(
            subject_source.fasta(),
            args.lcase_masking,
            args.psi_search.as_ref().and_then(|psi| psi.request_pssm()),
        )
    });
    let write_stop_request = || -> Result<()> {
        match (
            args.strategy.as_ref(),
            requests.as_ref(),
            batches.stop_batch.clone(),
        ) {
            (Some(strategy), Some(requests), Some(span)) => requests.write(
                strategy,
                span.start,
                &searched_queries[span.clone()],
                query_input.placements.get(span.start),
            ),
            _ => Ok(()),
        }
    };
    if batches.searched_done == 0 {
        // As `search_after_formatter`: the first batch's stop after the prolog, or the reports of
        // no query.
        if let Some((warnings, error)) = batches.stop.as_ref() {
            // The prologs of the first report (the start of the XML2 and JSON documents,
            // `PrintProlog`: psiblast_app.cpp:506, deltablast_app.cpp:288, as in `run_queries`).
            write_unstarted_prologs(args, subject_source, subject_label, outputs)?;
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:288-329
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-90
            // When NCBI already built a query factory for deltablast's first batch (`stop_batch`
            // is `Some`), `CDeltaBlast::Run` opens `-rpsdb` and checks the domain search options
            // before the query splitter (`CHUNK_SIZE`) and before `BlastSetup_Validate`
            // (`Sequence contains no data` / `Bad argument to function detected`). A batch that
            // its PSSM engine fails (`QueryBatches::stop_set_up`) has what comes before that
            // error first: its domain search, and each query's profile input and search up to
            // the failing one (`search_stop_batch`; an `.aux` without a matrix name, NCBI 2.17.0
            // probes `rep.pd`, `mixe2` of line RL4 item deltablast-rpsdb-nomatrix-row, rows
            // `db.dl.emptyaux.rep.6` and `db.dl.emptyaux.nolet_mid.6`).
            if let Some((delta, span)) = args.delta.as_deref().zip(batches.stop_batch.clone()) {
                outputs.diagnostics.write_all(warnings)?;
                write_stop_request()?;
                super::write_request_posts(args, &mut *outputs.diagnostics)?;
                match stop_set_up {
                    Some(stop) => {
                        // The run's state of `run_queries`, which no batch has searched.
                        let mut files = RoundFiles::new(&plan.request, args.app.ncbi_name());
                        let xml2_carries =
                            crate::algorithm::blastp::held_report::HeldCarries::default();
                        let record_hits = super::RunRecords::of_run(
                            subject_source.fasta_records(),
                            super::RunRecords::archive_queries(args.app, query_records, &batches),
                            outputs,
                        );
                        crate::utils::threading::with_search_pool(
                            args.num_threads,
                            "blastp",
                            |pool| {
                                let run = RoundsRun {
                                    args,
                                    plan,
                                    query_records,
                                    searched_queries,
                                    query_input,
                                    batches: &batches,
                                    subjects,
                                    subject_source,
                                    subject_label,
                                    pool,
                                    modes: RoundModes::of(args, true),
                                    xml2_carries: &xml2_carries,
                                    record_hits: &record_hits,
                                    apart: &[],
                                    pssm_scope,
                                };
                                search_stop_batch(
                                    &run, delta, stop, span, &mut files, &mut None, &mut 0, outputs,
                                )
                            },
                        )?;
                    }
                    None => delta.open_domain_side(
                        &mut *outputs.diagnostics,
                        args.archive.as_ref(),
                        subject_source.database(),
                    )?,
                }
                return Err(batches.stop.expect("stop").1);
            }
            // The request of a batch that NCBI made a query factory of; NCBI's stream that throws
            // while it writes the request (`encoder::NullElement`) ends the run after the prolog
            // (psiblast_app.cpp:506, 340).
            write_stop_request()?;
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248 (cited at
            // `in_pssm_files`: the loop writes the PSSM of each round at its start, the input PSSM
            // of `-in_pssm` in round 1)
            // An error of the PSSM query's search itself (NCBI's error, not LOSAT's refusal: a
            // `kbp_psi` that is not valid, a database without sequences or whose sequence file
            // cannot be opened, `psiblast_stop_at_invalid_query`) comes after round 1 has written
            // the input PSSM's files; NCBI's check of the PSSM (`validation_error`) stops before
            // (NCBI 2.17.0, probes `y.*`, `y2.*` of the PS5c review; line PS DECISIONS 31), and so
            // do the search strategy's request without a database and the PSSM engine's scores
            // (`PsiSearch::stop_before_search`: `SaveSearchStrategy` and `CPsiBlast` before the
            // rounds), but not the query set-up that `CPsiBlast::Run` starts with (the query's
            // invalid residues, `PssmQueryStop::after_round_files`).
            // The object manager's exception (`PsiSearch::annot_abort`) stops before round 1 too,
            // as does NCBI's throw in the search strategy's request (`PsiSearch::
            // writes_round_files`). LOSAT's refusal of a value of the PSSM that only the search or
            // its reports read (`StopError::Refused` of the query set-up's stop, line WQA
            // DECISIONS 153) comes where NCBI's run would go on past round 1's files: they are
            // written first, as for NCBI's own error there.
            let search_error = args.psi_search.as_deref().is_some_and(|psi| {
                let (strategy, database) =
                    (args.strategy.is_some(), subject_source.database().is_some());
                psi.writes_round_files(strategy, database)
                    && (error.downcast_ref::<crate::cli::NativeError>().is_some()
                        || psi
                            .stop_before_search(strategy, database)
                            .is_some_and(|stop| stop.after_round_files()))
            });
            if let Some(input) = plan.input.as_ref().filter(|_| search_error) {
                let files = input.files(&plan.request)?;
                write_file_posts(args, &files.posts, outputs)?;
                RoundFiles::new(&plan.request, args.app.ncbi_name()).write(
                    files.asn_text(input.object()),
                    files.ascii.as_ref(),
                    &mut RunDiagnostics::new(&mut *outputs.diagnostics, args.archive.as_ref()),
                )?;
                // NCBI's throw in the ASN.1 file ends the run there, before the search.
                if let Some(thrown) = files.thrown {
                    return Err(thrown.into());
                }
            }
        } else {
            write_reports_without_queries(args, subject_source, subject_label, outputs)?;
        }
    } else {
        let mut files = RoundFiles::new(&plan.request, args.app.ncbi_name());
        let delta_stop =
            args.delta.is_some() && stop_set_up.is_some() && batches.stop_batch.is_some();
        crate::utils::threading::with_search_pool(args.num_threads, "blastp", |pool| {
            run_queries(
                args,
                plan,
                query_records,
                searched_queries,
                query_input,
                &batches,
                subjects,
                subject_source,
                subject_label,
                outputs,
                pool,
                epilog,
                requests.as_ref(),
                &mut files,
                stop_set_up,
                pssm_scope,
            )
        })?;
        // Where every format has failed alone (`formats_all_failed`: at a call, where
        // `run_queries` ended, or at the epilog), each format's run alone ended with its refusal:
        // nothing after it comes, neither the stopping batch's request, messages and error nor
        // the end of the PSSM files.
        if super::formats_all_failed(&outputs.formats) {
            return Ok(());
        }
        // deltablast's batch that its PSSM engine stops wrote its messages and request with its
        // steps (`run_queries`): its error follows.
        if delta_stop {
            return Err(batches.stop.expect("stop").1);
        }
        // The request of the batch that stops the run follows the queries' rounds (NCBI wrote it
        // before the search that fails).
        write_stop_request()?;
        files_end = files.end();
    }
    // The stopping batch's reader messages, NCBI's posts of the bytes replaced in its request
    // (written above, after the rounds of the queries before), its error.
    if let Some((warnings, error)) = batches.stop {
        outputs.diagnostics.write_all(&warnings)?;
        super::write_request_posts(args, &mut *outputs.diagnostics)?;
        return Err(error);
    }
    // A run whose rounds and reports are written, but not every ASCII PSSM file of them.
    files_end
}

/// The pairwise/tabular prologs when the round driver stops before its first round's report
/// (`PrintProlog`: psiblast_app.cpp:506, deltablast_app.cpp:288).
fn write_unstarted_prologs(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    write_pairwise_prologs(args, subject_source, subject_label, outputs, false)
}

/// The start of the XML2 and JSON documents of the run's formats (`PrintProlog`, cited at
/// `run_queries`), which the driver writes before its query loop: once, through the documents
/// that the rounds' calls continue (`Xml2Carries::start`), so that no call writes it again; on the
/// command line through `NcbiOstream` without flushing so NCBI's 4 KiB buffer holds the short
/// prolog until the first report writes (matching NCBI 2.17.0's write order when `-out_pssm` or
/// `-out_ascii_pssm` shares `/dev/stdout`).
fn start_round_documents(
    outputs: &mut ReportOutputs<'_>,
    xml2_carries: &crate::algorithm::blastp::held_report::HeldCarries,
) -> Result<()> {
    for (format_index, format) in outputs.formats.iter_mut().enumerate() {
        if format.refusal.refused() {
            continue;
        }
        if let Some(kind) = super::blastp_xml2_kind(format.outfmt) {
            let mut start = Vec::new();
            xml2_carries.xml2.start(format_index, kind, &mut start);
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            writer.write_all(&start)?;
            if writer.report_handle().is_none() {
                writer.flush()?;
            }
        }
    }
    Ok(())
}

/// The stop of the archives (outfmt 11) of a search that their own run may not write as it does
/// (`api::alone::ArchiveDiverged`), of those at the positions that `holds` takes: an archive that
/// fails alone writes no more of it (`FormatRefusal::FailsAlone`), one that fails the call fails it.
pub(super) fn stop_archives(
    outputs: &mut ReportOutputs<'_>,
    holds: impl Fn(usize) -> bool,
) -> Result<()> {
    for (at, format) in outputs.formats.iter_mut().enumerate() {
        if holds(at) && super::blastp_is_archive(format.outfmt) {
            format
                .refusal
                .check(Err(crate::api::alone::ArchiveDiverged.into()))?;
        }
    }
    Ok(())
}

/// `SavePssmToFile` of a round's PSSM `current` (cited at `algorithm::psiblast::pssm::PssmFiles`):
/// NCBI's posts of the bytes that its stream replaces in the ASN.1 text come as it writes the file
/// (`pssm::file_posts`), after what the run wrote before; then the files (`RoundFiles::write`).
fn write_round_pssm(
    args: &ResolvedBlastpArgs,
    files: &mut RoundFiles,
    current: &QueryPssm,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    write_file_posts(args, &current.asn_posts, outputs)?;
    files.write(
        current
            .asn
            .as_deref()
            .map(|bytes| AsnText::of(bytes, current.object.as_deref())),
        current.ascii.as_ref(),
        &mut RunDiagnostics::new(&mut *outputs.diagnostics, args.archive.as_ref()),
    )
}

/// NCBI's posts of the bytes that its ASN.1 text stream replaces in a PSSM file
/// (`pssm::file_posts`), made as the file is written.
fn write_file_posts(
    args: &ResolvedBlastpArgs,
    replaced: &[crate::report::serial::encoder::ReplacedChar],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    if !replaced.is_empty() {
        crate::algorithm::psiblast::pssm::file_posts(args.app.ncbi_name(), replaced)
            .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        outputs.diagnostics.flush()?;
    }
    Ok(())
}

/// The composition-based mode of the options' reader (`in_pssm::setup_messages`).
fn app_mode(mode: BlastpCompositionMode) -> CompositionMode {
    match mode {
        BlastpCompositionMode::NoCompositionBasedStats => CompositionMode::NoCompositionBasedStats,
        BlastpCompositionMode::CompositionBasedStats => CompositionMode::CompositionBasedStats,
        BlastpCompositionMode::CompositionMatrixAdjust => CompositionMode::CompositionMatrixAdjust,
        BlastpCompositionMode::ForceFullMatrixAdjust => CompositionMode::CompoForceFullMatrixAdjust,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:213-229
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2525-2557
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// NCBI's second `SetOptions` of a PHI-BLAST search with rounds (`PhiRounds`), for the query of
/// batch `batch`, after its reader's messages `reader_warnings` and its search strategy request
/// (written before), and after the start of the XML2 and JSON documents (`run_queries`, before its
/// query loop): the reader's messages and the posts of the bytes replaced in the request come
/// first (round 1's call writes neither then); then the handlers' writes again (the database
/// handler's each as its kind: its standard error lines stay out of the archive,
/// `DiagnosticWrites::write_again`), and the options' error. A `-subject` set never gets here: its
/// batches fail first (`PsiblastPhi::SubjectRounds`). NCBI crashes
/// at the second query's (probes `q.tk_tk.it3.*`, `fi.export.tktk.it3`: SIGSEGV after the second
/// request is written, before its posts): LOSAT refuses it there (DESIGN_ps8 §3.2).
#[cold]
#[inline(never)]
fn phi_second_set_options(
    args: &ResolvedBlastpArgs,
    rounds: &crate::algorithm::blastp::args::PhiRounds,
    batch: usize,
    reader_warnings: &[u8],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    if batch > 0 {
        bail!(
            "a -phi_pattern search of two or more queries with -num_iterations other than 1 (NCBI BLAST+ 2.17.0 crashes at the second query) is not supported by LOSAT's PSIBLAST"
        );
    }
    outputs.diagnostics.write_all(reader_warnings)?;
    super::write_request_posts(args, &mut *outputs.diagnostics)?;
    rounds
        .db_handler
        .write_again(&mut crate::report::archive::RunDiagnostics::new(
            &mut *outputs.diagnostics,
            args.archive.as_ref(),
        ))?;
    rounds
        .handler
        .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    outputs.diagnostics.write_all(&rounds.posts)?;
    match &rounds.later {
        Ok(_) => Ok(()),
        Err(error) => Err(error.to_error()),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:114-159
/// deltablast's own refusals of its search (LOSAT's limits), made where NCBI's round 1 starts: after
/// the first batch's domain search and its first query's PSSM (`CDeltaBlast::Run` makes each
/// query's PSSM, then searches it), so that NCBI's errors of the domain stage come first (#1664's
/// review of R6, S1: NCBI 2.17.0 probes `subjlim_*`, `swt_*`, rows `db.dl.r1.*`). They are the
/// options' limits of the search (`validate_requested_blastp_support` and
/// `check_identity_compressed_lookup_of`, which `search_after_formatter` leaves to this for
/// deltablast). With `-outfmt 0` they follow the start of the report, which
/// `search_after_formatter` writes before the first query batch, where NCBI's `PrintProlog` writes
/// it (`deltablast_app.cpp:288`).
fn refuse_at_round_one(args: &ResolvedBlastpArgs) -> Result<()> {
    super::validate_requested_blastp_support(args)?;
    super::check_identity_compressed_lookup_of(args)?;
    Ok(())
}

/// The composition-based modes of a run's rounds (`pssm_round_args`): the options' mode
/// (`original`), the mode that a PSSM search sets the options to (`pssm`,
/// `in_pssm::position_based_mode`), the mode of a round that searches a PSSM (`pssm_round`), and
/// the first round that searches one (`first_pssm_round`: deltablast's round 1, psiblast's
/// round 2).
#[derive(Clone, Copy)]
struct RoundModes {
    original: BlastpCompositionMode,
    pssm: CompositionMode,
    pssm_round: BlastpCompositionMode,
    first_pssm_round: u32,
}

impl RoundModes {
    /// The modes of the rounds of a run whose later rounds search with `later_args` (PHI-BLAST's
    /// second `SetOptions`, else the run's options); `delta`: deltablast's run.
    fn of(later_args: &ResolvedBlastpArgs, delta: bool) -> Self {
        // With `-in_pssm` the options' mode is already the PSSM search's (`check_options`), so a
        // later round warns no more.
        let original = later_args.comp_based_stats.mode;
        let pssm = crate::algorithm::psiblast::in_pssm::position_based_mode(app_mode(original));
        let pssm_round = match pssm {
            CompositionMode::NoCompositionBasedStats => {
                BlastpCompositionMode::NoCompositionBasedStats
            }
            _ => BlastpCompositionMode::CompositionBasedStats,
        };
        Self {
            original,
            pssm,
            pssm_round,
            first_pssm_round: if delta { 1 } else { 2 },
        }
    }
}

/// What `search_delta_batch` reads of `run_queries`: each field is `run_queries`' value of the same
/// name.
#[derive(Clone, Copy)]
struct RoundsRun<'r> {
    args: &'r ResolvedBlastpArgs,
    plan: &'r PsiRoundPlan,
    query_records: &'r [FastaRecord],
    searched_queries: &'r [FastaRecord],
    query_input: &'r seq_range::QueryInput,
    batches: &'r QueryBatches,
    subjects: &'r SubjectSet<'r>,
    subject_source: BlastpSubjectSource<'r>,
    subject_label: &'r str,
    pool: &'r crate::utils::threading::SearchPool<'r>,
    modes: RoundModes,
    xml2_carries: &'r crate::algorithm::blastp::held_report::HeldCarries,
    /// The `-subject` records with hits in the run's calls so far (`BlastpReports::record_hits`).
    record_hits: &'r super::RunRecords,
    /// Each format's rounds apart from the run's counts (`BlastpReports::x_queries_apart`).
    apart: &'r [isize],
    /// The queries that the check of the run's PSSM files counts (`check_psiblast_pssm_files`).
    pssm_scope: &'r crate::algorithm::psiblast::pssm::PssmCheckScope,
}

/// The query input of the rounds of the searched query `query` of the run's `query_input`, whose
/// record is `record`: the query as round 1 searches it, in every round: with `-query_loc` its
/// range of the record (its placement; the PSSM is made of the whole record, `next_pssm`, and
/// searched at the range's offsets, `PsiSearch::from_engine`). A psiblast batch holds one searched
/// query, after the records that `-query_loc` skips (a range that starts past the end of its
/// record; NCBI's batch reader drops them and numbers the query by its place in the input,
/// `Query_<n>`): the query's record is its input ordinal's, not the batch's first.
fn round_query_input(
    query_input: &seq_range::QueryInput,
    query: usize,
    record: &FastaRecord,
) -> seq_range::QueryInput {
    let placement = query_input.placements.get(query);
    seq_range::QueryInput {
        placements: seq_range::Placements(placement.into_iter().collect()),
        ordinals: vec![0],
        input_lengths: vec![record.seq().len()],
        skipped: vec![false],
        range_length: query_input.range_length,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:59-68,114-119
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
/// deltablast's query input of the rounds of searched query `query` of the record `record`: they
/// search the query of the PSSM's Bioseq (`CddPssm::query`), the searched letters as a query of
/// their own, so the rows keep the coordinates of a `-query_loc` range (no offset), while the
/// reports show the record's `Length=` (NCBI's formatter reads the query's Bioseq by its id: the
/// record) and the tabular `qlen` the range as given. psiblast's rounds keep the range in its
/// record (`round_query_input`).
fn delta_round_query_input(
    query_input: &seq_range::QueryInput,
    query: usize,
    record: &FastaRecord,
) -> seq_range::QueryInput {
    let placement = query_input
        .placements
        .get(query)
        .map(|_| seq_range::RecordPlacement {
            offset: 0,
            length: record.seq().len(),
        });
    seq_range::QueryInput {
        placements: seq_range::Placements(placement.into_iter().collect()),
        ordinals: vec![0],
        input_lengths: vec![record.seq().len()],
        skipped: vec![false],
        range_length: query_input.range_length,
    }
}

/// The arguments of round `round` of a query whose record is `record`: the run's, and where the
/// round searches a PSSM (`pssm`) the search of that PSSM (`PsiSearch`), with its set-up's
/// warnings, the round's query (`round_query` holds the query of the round before, and takes this
/// round's where the next round starts from it) and the mode of a PSSM round. `calls`: the rounds
/// searched before in the run; `split`: whether NCBI splits the query (`RoundQuery::split`);
/// `cdd_query`: deltablast's query of its PSSM's Bioseq (`CddPssm::query`); `ranged_record`:
/// the whole record of deltablast's query of a `-query_loc` range (`None` otherwise).
#[allow(clippy::too_many_arguments)]
fn pssm_round_args(
    args: &ResolvedBlastpArgs,
    modes: RoundModes,
    pssm: Option<&QueryPssm>,
    record: &FastaRecord,
    split: bool,
    round: u32,
    calls: usize,
    round_query: &mut Option<RoundQuery>,
    cdd_query: Option<&FastaRecord>,
    ranged_record: Option<&FastaRecord>,
) -> Result<ResolvedBlastpArgs> {
    let delta = args.delta.as_deref();
    let mut round_args = args.clone();
    let Some(current) = pssm else {
        return Ok(round_args);
    };

    // The options' mode when this round's score block is set up: the given one in
    // the query's first PSSM round, 1 (or 0) after it.
    let setup_mode = if delta.is_some() {
        // The options object is the run's: its first PSSM search resets the mode.
        if calls == 0 && round == 1 {
            app_mode(modes.original)
        } else {
            modes.pssm
        }
    } else if round == modes.first_pssm_round {
        app_mode(modes.original)
    } else {
        modes.pssm
    };
    // `PsiBlastSetupScoreBlock`'s warnings look at every column of the PSSM, also
    // past a range that the search reads (`pssm_setup_messages`).
    let setup_messages = crate::algorithm::psiblast::in_pssm::pssm_setup_messages(
        current
            .engine
            .diagnostics
            .frequency_ratios
            .as_deref()
            .unwrap_or(&[]),
        setup_mode,
        &args.matrix_name,
        delta.is_some(),
    );
    let mut search = PsiSearch::from_engine(&current.engine, record.clone(), setup_messages);
    // The PSSM that the round's archive holds (made only for a run that writes one,
    // `query_pssm`'s `archive`).
    search.archive_pssm = args.archive.as_ref().and(current.object.clone());
    // The query source is fixed for the run: a PSSM query's warning label keeps its
    // title rule in every round (`PsiSearch::warning_title`).
    search.warning_title = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.warning_title.clone())
        // deltablast's warning has no query title.
        .or_else(|| delta.map(|_| Vec::new()));
    // So are the letters of its Bioseq that its reports read (`PsiSearch::
    // bioseq_letters`): NCBI's reports of every round read the query's Bioseq.
    search.bioseq_letters = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.bioseq_letters.clone());
    // And what its Bioseq's descriptors give them (`PsiSearch::query_source`).
    search.query_source = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.query_source.clone());
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
    // deltablast's query of a `-query_loc` range: the reports read the letters of the query's
    // Bioseq in NCBI's scope, the record's (in upper case, as NCBI's reader keeps them), at the
    // range's coordinates (`delta_round_query_input`).
    if let (Some(_), Some(input)) = (cdd_query, ranged_record) {
        search.bioseq_letters = Some(
            crate::algorithm::pssm_search::BioseqLetters::QueryLocRecord(Arc::from(
                input.seq().to_ascii_uppercase(),
            )),
        );
    }
    // And its molecule: a query of the molecule `other` is unreadable for the
    // reports of every round (`PsiSearch::query_other_coding`).
    search.query_other_coding = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.query_other_coding);
    // And the letter past its Seq-inst's length (`PsiSearch::query_tail`).
    search.query_tail = args
        .psi_search
        .as_deref()
        .map_or_else(Vec::new, |psi| psi.query_tail.clone());
    // A query that NCBI splits: round 1's query, which the round searches, and the query
    // of its set-up (`RoundQuery::split`).
    let (query_now, split_setup) = if split {
        let (query, setup) = RoundQuery::split(args, record);
        (query, Some(setup))
    } else {
        let query = match (round_query.take(), cdd_query) {
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:526-531
            // deltablast's rounds 1 and 2 are new searches (`CPsiBlast`) of the query
            // of the PSSM's Bioseq; from round 3 on `SetPssm` keeps round 2's query.
            (before, Some(cdd_query)) if round <= 2 || before.is_none() => {
                RoundQuery::first(args, cdd_query)
            }
            (Some(before), _) => before.next(args),
            (None, _) => RoundQuery::first(args, record).next(args),
        };
        (query, None)
    };
    // A later round whose letters give no Karlin-Altschul parameters (SEG again on the
    // letters that the rounds before masked can mask every letter left): NCBI's
    // setup crashes there, after this round's PSSM files, as for a PSSM query
    // (`invalid_pssm_query_refusal`).
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2782-2799
    // The set-up's query (`kbp_std`), which a split query's round reads too.
    let frames = [vec![split_setup
        .as_ref()
        .unwrap_or(&query_now.frame)
        .clone()]];
    if !super::pssm_hooks::psi_contexts(args, &frames)[0].is_valid {
        return Err(super::invalid_pssm_query_refusal(args.app));
    }
    search.round_query = Some(query_now.frame.clone());
    // A split query's next round starts again from the record (`RoundQuery::split`).
    if split_setup.is_none() {
        *round_query = Some(query_now);
    }
    search.split_setup = split_setup;
    round_args.psi_search = Some(Arc::new(search));
    round_args.comp_based_stats.mode = modes.pssm_round;
    Ok(round_args)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-166
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:122-150
/// The results of deltablast's round 1 of a query against `subject_source`: one for each subject
/// of a subject set (`-subject`), else one. That round is `CPsiBl2Seq`'s one search of the set (one
/// preliminary stage and one traceback, with the set's statistics), whose results are one for each
/// subject, each reported as a query's report (`subject_results`).
fn round_one_results(subject_source: BlastpSubjectSource<'_>) -> usize {
    match subject_source.database() {
        None => subject_source.fasta_records().len().max(1),
        Some(_) => 1,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:265-287
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:323-349
/// The results of the one search (`search_call`) of deltablast's round 1 of a subject set of
/// `results` records (`round_one_results`), as NCBI's sequence comparison splits them
/// (`LocalBlastResults2SeqAlign` with `eSequenceComparison`): one call for each subject, in the
/// set's order, whose subject is that one alone and whose hit lists are its HSP lists (the
/// subject's index 0 in its call). The call of a set of one record is the search's. A result is
/// made when the iterator reaches it, so that a batch holds the one search of each query until its
/// results are prefetched, not each result (a record's result holds only what is its own).
enum SubjectResults<'a> {
    One(Option<super::SearchedCall<'a>>),
    Split(SplitSet<'a>),
}

/// The one search of a `-subject` set of several records, split by subject (`SubjectResults`).
struct SplitSet<'a> {
    shared: Arc<super::CallShared<'a>>,
    /// The first result's `CallUtf8`: the search's own.
    utf8: Option<crate::algorithm::common::database::CallUtf8>,
    /// Each query's list size (`BlastpHitList::hsplist_max`), absent for a query with no list.
    maxes: Vec<Option<usize>>,
    /// The empty hit lists of a record with no HSP list (`CallShared::empty_hits`).
    empty_hits: Arc<[Option<BlastpHitList>]>,
    /// The subjects' HSP lists of each query, renumbered as the subject's only
    /// (`BlastpHspList::oid`, `BlastpHsp::s_idx`), by subject: only the subjects that have some.
    lists: std::collections::HashMap<usize, Vec<Vec<crate::algorithm::blastp::hsp::BlastpHspList>>>,
    /// The set's `-subject` finds, which each result takes its record's of (`SubjectFinds::of_one`).
    set_finds: Option<Arc<crate::blastinput::query_batch::SubjectFinds>>,
    next: usize,
    results: usize,
}

fn subject_results(searched: super::SearchedCall<'_>, results: usize) -> SubjectResults<'_> {
    if results == 1 {
        return SubjectResults::One(Some(searched));
    }
    // Only a FASTA subject set is split: no PHI-BLAST call, no database's listed subjects and
    // titles.
    debug_assert!(searched.phi_call.is_none() && searched.listed_subjects.is_none());
    debug_assert!(searched.titles.is_none() && searched.rps_units.is_none());
    let mut first = searched;
    // Each query's hit list, by subject: the subject's HSP lists, renumbered as the subject's only
    // (`BlastpHspList::oid`, `BlastpHsp::s_idx`); a query's list of no subject stays absent.
    let queries = first.hit_lists.len();
    let mut maxes = vec![None; queries];
    let mut lists: std::collections::HashMap<usize, Vec<Vec<_>>> = Default::default();
    for (q_idx, list) in std::mem::replace(&mut first.hit_lists, super::HitLists::Own(Vec::new()))
        .into_vec()
        .into_iter()
        .enumerate()
    {
        let Some(list) = list else {
            continue;
        };
        maxes[q_idx] = Some(list.hsplist_max);
        for mut hsp_list in list.hsplist_array.into_iter().take(list.hsplist_count) {
            let subject = hsp_list.oid as usize;
            hsp_list.oid = 0;
            for hsp in &mut hsp_list.hsps {
                hsp.s_idx = 0;
            }
            lists
                .entry(subject)
                .or_insert_with(|| vec![Vec::new(); queries])[q_idx]
                .push(hsp_list);
        }
    }
    // The set's `-subject` finds (line RG-XT item X7-6), by the set's subject indices, which the
    // reports check by each HSP list's subject (`check_subject_finds`): each call's are its
    // subject's alone, as its subject 0 (`SubjectFinds::of_one`); none in an ordinary run. A
    // subject that is not found has none of its own: the search's finds, which a call of the
    // split set holds as an empty set where the set had finds (`of_one` of such a subject is
    // empty, which `subject_finds` also answers for `is_some`).
    let shared = Arc::get_mut(&mut first.shared)
        .expect("the one search's state is held by its first result alone");
    let empty_hits: Arc<[_]> = maxes
        .iter()
        .map(|max| max.map(BlastpHitList::new))
        .collect();
    shared.empty_hits = Some(empty_hits.clone());
    let set_finds = shared.args.subject_finds.take();
    shared.args.subject_finds = set_finds.as_ref().map(|_| Arc::default());
    SubjectResults::Split(SplitSet {
        shared: first.shared,
        utf8: Some(first.utf8),
        maxes,
        empty_hits,
        lists,
        set_finds,
        next: 0,
        results,
    })
}

impl<'a> Iterator for SubjectResults<'a> {
    type Item = super::SearchedCall<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::One(searched) => searched.take(),
            Self::Split(set) => set.next_result(),
        }
    }
}

impl<'a> SplitSet<'a> {
    fn next_result(&mut self) -> Option<super::SearchedCall<'a>> {
        let subject = self.next;
        if subject == self.results {
            return None;
        }
        self.next += 1;
        let mut own = self.lists.remove(&subject);
        let hit_lists = match own.as_mut() {
            None => super::HitLists::Empty(self.empty_hits.clone()),
            Some(own) => super::HitLists::Own(
                self.maxes
                    .iter()
                    .enumerate()
                    .map(|(q_idx, max)| {
                        max.map(|max| {
                            let mut list = BlastpHitList::new(max);
                            list.hsplist_array = std::mem::take(&mut own[q_idx]);
                            list.hsplist_count = list.hsplist_array.len();
                            list.hsplist_current = list.hsplist_count;
                            list
                        })
                    })
                    .collect(),
            ),
        };
        let own_finds = self
            .set_finds
            .as_deref()
            .map(|finds| finds.of_one(subject))
            .filter(|own| !own.is_empty())
            .map(Arc::new);
        Some(super::SearchedCall {
            shared: self.shared.clone(),
            subject: Some(subject),
            x_meta: None,
            phi_call: None,
            hit_lists,
            listed_subjects: None,
            titles: None,
            utf8: self.utf8.take().unwrap_or_default(),
            own_finds,
        })
    }
}

/// What the round driver hands a query's calls of a round (`PsiRoundShared`), whose state before
/// the round is `state`: `group_first` whether its query is its batch's first,
/// `pssm_letters` deltablast's query of its PSSM's Bioseq, `first_round_ancillary` round 1's
/// ancillary data from round 2 on.
fn round_shared(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    state: &IterationState,
    group_first: bool,
    pssm_letters: Option<Arc<[u8]>>,
    first_round_ancillary: Option<PssmAncillary>,
) -> Arc<PsiRoundShared> {
    Arc::new(PsiRoundShared {
        state: state.clone(),
        save_last: plan.save_last && group_first,
        request: plan.request.clone(),
        query_id: args
            .psi_search
            .as_deref()
            .and_then(|psi| psi.query_seq_loc_id().cloned())
            .map(Box::new),
        fasta_query: args.psi_search.is_none(),
        silent: args.delta.is_some() && plan.num_iterations == 1,
        pssm_letters,
        first_round_ancillary: first_round_ancillary.map(Box::new),
    })
}

/// What the round driver hands a round's call (`PsiRoundIo`) of the query whose calls share
/// `shared` (`round_shared`): `extra_result` whether the call is not the round's first result of
/// the batch (`PsiRoundIo::extra_result`), `later_subject` whether it is of a subject after the
/// first of the query's round 1, `phi_handle` the round's context 0 of PHI-BLAST's round 1.
fn round_io(
    shared: Arc<PsiRoundShared>,
    (extra_result, later_subject): (bool, bool),
    phi_handle: Option<crate::report::archive::SearchedContext0>,
) -> PsiRoundIo {
    PsiRoundIo {
        shared,
        extra_result,
        later_subject,
        scope_letters: None,
        phi_handle,
        outcome: std::sync::Mutex::new(None),
        // Set where the order of the run's reports is known (`run_queries`, `search_delta_batch`).
        follows_query: false,
        follows_section: false,
        domain_loads: None,
        archive_keys: false,
    }
}

/// What a round's call of the searched query `query` reports besides its search
/// (`BlastpReports`): the reader's messages before its report (`reader_warnings`), the result sets
/// formatted before it (`calls`, NCBI's `m_QueriesFormatted`: BLAST XML numbers each round's
/// `Iteration` after them and writes its header with the first), its round (`io`), the query
/// records in NCBI's scope for the batch (`scope_records`), and the XML2 and JSON documents of the
/// run's formats that every round's call continues (`xml2_carries`, `run_queries`' one per run,
/// psiblast's and deltablast's, which starts them before its query loop, so no call writes a
/// prolog), and the `-subject` records with hits in the run's calls before (`record_hits`, the
/// run's one).
#[allow(clippy::too_many_arguments)]
fn round_reports<'r>(
    reader_warnings: &'r [Vec<u8>],
    (calls, apart): (usize, &'r [isize]),
    io: &'r PsiRoundIo,
    batches: &'r QueryBatches,
    query: usize,
    searched_queries: &'r [FastaRecord],
    scope_records: super::ScopeRecords<'r>,
    xml2_carries: Option<&'r crate::algorithm::blastp::held_report::HeldCarries>,
    record_hits: &'r super::RunRecords,
) -> BlastpReports<'r> {
    BlastpReports {
        reader_warnings,
        identity_warned: 0,
        epilog: false,
        x_prolog: false,
        x_queries_before: calls,
        x_queries_apart: apart,
        xml2_carries,
        last_call: false,
        psi_round: Some(io),
        stopped_pssms: None,
        query_scopes: batches
            .query_scopes
            .as_ref()
            .map(|scopes| scopes.numbered_from(query)),
        all_searched_queries: Some(searched_queries),
        x_run_queries: None,
        run_batches: Some(batches),
        scope_records: Some(scope_records),
        strategy_next: None,
        call_requests: None,
        x_plan_blocks: false,
        domain_results: None,
        record_hits: Some(record_hits),
        delta_result: None,
        batch_pass: &[],
        pass_made: false,
        batch_others: super::BatchOthers::default(),
        x_staged: false,
    }
}

/// The error of a failed round's call (`error`), with what NCBI writes before it. A header file
/// that NCBI cannot read fails the round whose results reach it first, at its prefetch, after the
/// reports of the rounds before (`search_after_formatter`'s rule for the batches), after the start
/// of the XML2 and JSON documents (`run_queries` wrote it before its query loop): psiblast writes
/// the reader's messages of a batch whose first round fails (`reader_warnings`, with NCBI's posts
/// of the bytes replaced in the query's request, which round 1's report did not place); deltablast
/// wrote them at the start of its batch. Then NCBI's warning of its first read of a UTF8String
/// header, where the round's Seq-aligns made it before the failure (once per run: a round before
/// posted its own).
fn round_call_error(
    error: anyhow::Error,
    args: &ResolvedBlastpArgs,
    round: u32,
    reader_warnings: &[u8],
    subject_source: BlastpSubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<anyhow::Error> {
    let failure = match error.downcast::<ErrorAfterBatchReports>() {
        Ok(failure) => failure,
        Err(error) => return Ok(error),
    };
    let delta = args.delta.is_some();
    if round == 1 && !delta && args.phi_rounds.is_none() {
        outputs.diagnostics.write_all(reader_warnings)?;
        super::write_request_posts(args, &mut *outputs.diagnostics)?;
    }
    // The lines of the OID list builds that the round made before its failure (a filtered header
    // read that failed; a round before took them at its reports).
    let database = subject_source.database();
    if let Some(database) = database {
        database
            .failed_batch_posts(args.domain_formatter.is_some(), true)
            .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262, 572-576
    // NCBI's warning of its first read of a UTF8String header, where the round's Seq-aligns made
    // it before the failure (once per run: a round before posted its own), then the posts of the
    // titles that its Seq-aligns read before the failure, then those of its prefetch where it
    // fails after it (`ErrorAfterBatchReports::prefetch_posts`). Made after the prolog, the
    // warnings and the request's posts, as the search of one round makes them
    // (`search_after_formatter`): LOSAT's refusal of the failed round's title posts (e.g. both
    // 803.10 and 803.7 in one round) comes where its other refusals at a query batch come, after
    // what NCBI writes first.
    let utf8 = database.and_then(|database| {
        failure.utf8.as_ref()?.run_post(
            database.seqdb(),
            Some(args.formatter_app().ncbi_name()),
            args.archive_prefetches(crate::algorithm::common::database::prefetch_seqs_limit()),
        )
    });
    // Whether the read posted the warning on the diagnostics (not for the archive alone).
    let posted = utf8
        .as_ref()
        .is_some_and(crate::report::diag_log::Posts::has_text);
    let titled = match database {
        Some(database) => database.failed_title_posts(&failure, posted)?,
        None => Default::default(),
    };
    for posts in utf8.iter().chain([&titled, &failure.prefetch_posts]) {
        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    Ok(failure.error)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-313
/// The error of a query's search of a deltablast batch whose database cannot be read (`failure`),
/// after the lines of the alias files' id lists (`start_posts`): the read of a sequence file that
/// cannot be opened follows the search's first request of OIDs, which builds the OID list; the
/// setup's read of OID 0 comes before the request, without the lines (NCBI 2.17.0, probes of line
/// DBID dlz-alias-sl).
#[cold]
#[inline(never)]
fn unreadable_delta_search(
    failure: crate::algorithm::common::database::PsiSearchReadFailure,
    args: &ResolvedBlastpArgs,
    start_posts: Option<crate::report::diag_log::Posts>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<anyhow::Error> {
    if let Some(posts) = start_posts.filter(|_| !failure.precedes_setup_checks()) {
        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    Ok(failure.error(args.program_name()))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// Writes the lines `start_posts` of a deltablast batch (`search_delta_batch`) after its first
/// query's search, which makes the first request of OIDs: before the later queries' profile
/// inputs, the lines of the domain database's reopening and their errors among them, and before
/// the search's error; none where the search failed (not `searched`) before the request
/// (`SeqDb::search_built_oid_list`; NCBI 2.17.0, cases B2 of review 1 and S1 of review 2 of line
/// DBID dlz-alias-sl). Once: `start_posts` is none after.
#[inline(never)]
fn write_delta_start(
    start_posts: &mut Option<crate::report::diag_log::Posts>,
    searched: bool,
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let requested = searched
        || (subject_source.database())
            .is_some_and(|database| database.seqdb().search_built_oid_list());
    if let Some(posts) = start_posts.take().filter(|_| requested) {
        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    Ok(())
}

/// Round 1 of a query of a deltablast batch (`search_delta_batch`), for the query's later rounds
/// (`run_queries`): the outcome of its first result, and the query of its PSSM's Bioseq
/// (`CddPssm::query`).
struct RoundOne {
    outcome: RoundOutcome,
    cdd_query: FastaRecord,
}

/// What `search_delta_batch` hands back to `run_queries`: each query's round-1 outcome, and the
/// `EffectiveSearchSpace` contexts of the batch's first and last queries for
/// `-export_search_strategy`'s options handle.
struct DeltaBatch {
    round_ones: Vec<RoundOne>,
    first_searched: Option<crate::report::archive::SearchedContext0>,
    last_searched: Option<crate::report::archive::SearchedContext0>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/build_archive.cpp:95-134
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:98-111
/// Computes the archive/strategy `FirstContext` for a single deltablast round-1 call: because
/// round 1's request uses service `delta_blast` (not `psi` in `BlastBuildArchive`),
/// its ungapped `ka-block` comes from `kbp_std` (`contexts[0].karlin_params`), while its gapped
/// `ka-block` comes from `kbp_gap` (which `CPsiBlast` aliases to `kbp_gap_psi`,
/// `pssm_hooks::psi_karlin`).
fn delta_call_context(searched: &super::SearchedCall<'_>) -> super::super::archive::FirstContext {
    let first_contexts = super::FirstContexts {
        contexts: &searched.contexts,
        query_valid: &searched.query_valid,
        searchsp: searched.args.searchsp,
        exact_search_spaces: &searched.exact_search_spaces,
        search_spaces: &searched.search_spaces,
        request_spaces: None,
        rps_gapped_k: None,
        gapped_params: searched.gapped_params,
        ungapped: searched.args.ungapped,
    };
    let mut context = first_contexts.first_context(0);
    if let Some(psi) = searched.args.psi_search.as_deref() {
        let karlin =
            super::pssm_hooks::psi_karlin(psi, &searched.contexts, &searched.gapped_params);
        if let Some((_, Some(gapped))) = context.karlin.as_mut() {
            *gapped = karlin.gapped;
        }
    }
    context
}

/// The `SearchedContext0` of one deltablast round-1 call (`None` if unsearched).
fn delta_searched_context0(
    searched: &super::SearchedCall<'_>,
) -> Option<crate::report::archive::SearchedContext0> {
    if searched
        .query_batch_skipped
        .first()
        .copied()
        .unwrap_or(true)
    {
        return None;
    }
    let context = delta_call_context(searched);
    Some(crate::report::archive::SearchedContext0 {
        space: context.context0_space,
        query_length: context.context0_length,
    })
}

/// Streams the Seq-aligns of every `(query, subject)` call of a deltablast round-1 batch into one
/// `Blast4-archive` in query-major, subject-minor order.
struct DeltaBatchAligns<'a> {
    entries: &'a [(
        DeltaCall<'a>,
        super::SearchedCall<'a>,
        super::CallPrefetch<'a>,
    )],
    searched_queries: &'a [FastaRecord],
    database: Option<&'a super::database::BlastpDatabase>,
    db_title: Option<&'a [u8]>,
    gapped: bool,
    program_type: Option<crate::report::record::ProgramType>,
}

impl crate::report::archive::AlignSource for DeltaBatchAligns<'_> {
    fn write<E: crate::report::serial::encoder::Encoder>(
        &mut self,
        enc: &mut E,
        flush: &mut dyn FnMut(&mut E),
    ) -> Result<()> {
        use crate::blastinput::app::Program;
        use crate::report::record::{
            HspRecord, QueryNames, RunRecord, SubjectNames, SubjectRecord,
        };
        use crate::report::serial::seqalign::{write_seq_aligns, Segments};

        let mut segments = Segments::default();
        let mut subject_records: Vec<SubjectRecord<'_>> = Vec::new();
        let mut hsp_records: Vec<HspRecord<'_>> = Vec::new();
        for (call, searched, done) in self.entries {
            let Some(hit_list) = searched.hit_lists.first().and_then(Option::as_ref) else {
                continue;
            };
            let subjects = match (
                searched.listed_subjects.as_ref(),
                self.database,
                self.db_title,
            ) {
                (Some(listed), Some(database), Some(title)) => SubjectNames::Database {
                    ordinals: &listed.ordinals,
                    oids: database.oid_map(),
                    title,
                    parsed: searched
                        .titles
                        .as_deref()
                        .map_or(&[][..], super::database::HeldTitles::parsed),
                },
                _ => (call.call_source().fasta())
                    .map_or(SubjectNames::Records(&[]), SubjectNames::Coded),
            };
            let query_slice = std::slice::from_ref(&self.searched_queries[call.query]);
            let queries = QueryNames {
                records: query_slice,
                searched_lengths: &searched.query_lengths,
                placements: &call.query_input.placements,
            };
            super::super::seqalign::query_records(
                hit_list,
                0,
                &subjects,
                (call.call_placements(), &done.extras.subject_kept),
                &done.engine_counts,
                queries.placements.offset(0) as i32,
                &mut subject_records,
                &mut hsp_records,
            );
            let query = queries.record(0);
            let run = RunRecord {
                program: Program::Blastp,
                db_title: subjects.db_title(),
                gapped: self.gapped,
                program_type: self.program_type,
            };
            write_seq_aligns(
                enc,
                &run,
                &query,
                &subject_records,
                &hsp_records,
                &mut segments,
                |enc| flush(enc),
            );
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,492-496
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-172
/// Writes one `Blast4-archive` for a deltablast round-1 query batch across all its `(query,
/// subject)` calls: `ka-blocks` and `search-stats` come from the batch's first result
/// (`(*results)[0]`), while `EffectiveSearchSpace` in `algorithm-options` is the space left in the
/// shared options handle by the batch's last query (`prefetched.last()`). Its `-subject` records
/// are listed as `listing` (the run's, `RunRecords::listing`), and those that NCBI's scope finds as
/// a query hold that query's Bioseq: the SET's finds (`args`, the run's, as resolved before
/// `subject_results` gives each call its record's alone), whose queries are the run's input
/// records `query_records` (line RG-XT item X7-6c).
#[allow(clippy::too_many_arguments)]
fn write_delta_batch_archive(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    modes: RoundModes,
    batch_queries: std::ops::Range<usize>,
    (query_records, searched_queries): (&[FastaRecord], &[FastaRecord]),
    query_input: &seq_range::QueryInput,
    subject_source: BlastpSubjectSource<'_>,
    listing: &crate::report::db_subject::ArchiveListing,
    prefetched: &[(
        DeltaCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    )],
    last_searched: Option<crate::report::archive::SearchedContext0>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let Some((_, first_searched, _)) = prefetched.first() else {
        return Ok(());
    };
    let mut has_archive = false;
    for format in outputs.formats.iter() {
        if !format.refusal.refused() && super::blastp_is_archive(format.outfmt) {
            has_archive = true;
            break;
        }
    }
    if !has_archive {
        return Ok(());
    }
    let handle = args
        .archive
        .as_ref()
        .expect("a BLAST archive request has its handle");
    let first_ctx = delta_call_context(first_searched);
    let ka_blocks = match &first_ctx.karlin {
        Some((ungapped, gapped)) => [
            crate::report::archive::ka_block(ungapped, false),
            gapped
                .as_ref()
                .map_or(crate::report::archive::KaBlock::missing(true), |gapped| {
                    crate::report::archive::ka_block(gapped, true)
                }),
        ],
        None => [
            crate::report::archive::KaBlock::missing(false),
            crate::report::archive::KaBlock::missing(true),
        ],
    };
    let round = crate::report::archive::ArchiveRound {
        number: if plan.num_iterations == 1 { 0 } else { 1 },
        comp_based_stats: Some(match modes.pssm_round {
            BlastpCompositionMode::NoCompositionBasedStats => 0,
            BlastpCompositionMode::CompositionBasedStats => 1,
            BlastpCompositionMode::CompositionMatrixAdjust => 2,
            BlastpCompositionMode::ForceFullMatrixAdjust => 3,
        }),
        // Round 1's archive takes the messages saved before it and resets them
        // (deltablast_app.cpp:360-362,492-496).
        takes_messages: true,
    };
    let database = subject_source.database();
    let pairwise_database =
        database.map(|db| db.pairwise_database_masked(args.db_mask_resolved.as_ref()));
    let db_title = pairwise_database.as_ref().map(|p| p.definition.as_slice());
    let request_subjects = subject_source.fasta();
    let found = super::super::archive::FoundQueries {
        archived: args
            .subject_finds
            .as_deref()
            .map_or(&[][..], |finds| finds.archived()),
        records: super::super::archive::FoundRecords::From(query_records, 0),
    };
    let requests = found.requests(
        super::super::archive::requests(request_subjects, args.lcase_masking, None)
            .with_listing(listing),
    );
    let first_placement = query_input.placements.get(batch_queries.start);
    let batch_slice = &searched_queries[batch_queries];
    let later_search = outputs.later_search();
    // The format that writes the search's warnings to the diagnostics: the first one that has not
    // failed alone (`local_blast::later_receivers`).
    let first_written = outputs.lead();
    for (format_index, format) in outputs.formats.iter_mut().enumerate() {
        if format.refusal.refused() || !super::blastp_is_archive(format.outfmt) {
            continue;
        }
        handle.set_format(format_index, true);
        // The archive's posts go with its standard error, which also goes to the caller's
        // receiver of the format (`local_blast::later_receivers`): the first written format's is
        // copied there from the diagnostics, a later format's goes there alone, and in the later
        // search of a call its first format's posts go there apart from the diagnostics.
        // The archive writes none of the search's posts here (`LaterReceivers::stderr`).
        let shared_posts = std::cell::Cell::new(false);
        let (mut stderr, ..) = format
            .later_receivers(
                &mut outputs.later_warnings,
                format_index,
                later_search,
                first_written == Some(format_index),
            )
            .stderr(
                &mut *outputs.diagnostics,
                (true, None),
                &shared_posts,
                Some(handle),
            );
        let written = requests.with_batch(batch_slice, first_placement, |request| {
            let batch = crate::report::archive::BatchArchive {
                request: *request,
                masks: &[],
                ka_blocks,
                search_space: first_ctx.search_space,
                length_adjustment: first_ctx.length_adjustment,
                searched_space: last_searched,
                round: Some(round),
            };
            let mut aligns = DeltaBatchAligns {
                entries: prefetched,
                searched_queries,
                database,
                db_title,
                gapped: !args.ungapped,
                program_type: args.app.program_type(),
            };
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            crate::report::archive::write_archive(
                handle,
                &batch,
                &mut aligns,
                &mut writer,
                &mut stderr,
            )?;
            writer.flush()?;
            Ok(())
        });
        format.refusal.check(written)?;
    }
    Ok(())
}

/// What the calls of deltablast's round 1 of one query (`DeltaCall`) have the same: each field is
/// `run_queries`' value of the same name for the query. A `-subject` set of records holds one
/// call for each query and record from its prefetch to its report, so what is the query's is held
/// once.
struct DeltaQuery<'s> {
    query: usize,
    ordinal: usize,
    /// The input position of the batch's first query, whose scope the round-1 calls of the batch
    /// share (`BlastpRanges::shared_batch`).
    batch_base: usize,
    query_input: Arc<seq_range::QueryInput>,
    /// The subject set of the query's one search, and its subjects' placements (`call_source`).
    source: BlastpSubjectSource<'s>,
    placements: seq_range::Placements,
    /// Each record's own placements, by the record's index, of the batch's set of several records
    /// (`DeltaCall::call_placements`); shared by the batch's queries.
    record_placements: Arc<[seq_range::Placements]>,
}

/// A call of deltablast's round 1 of a batch (`search_delta_batch`), held from its prefetch (the
/// first of a query's, from its search) to its report: what its phases read besides what the
/// search hands on (`SearchedCall`). `Deref` gives
/// the query's values (`DeltaQuery`), `run_queries`' fields of the same names for that call.
struct DeltaCall<'s> {
    shared: Arc<DeltaQuery<'s>>,
    /// The call's subject among its query's results (`SearchedCall::subject`): 0 for the first
    /// result, which has the whole set as its source, and for a call of a database.
    result: usize,
    /// The results that the run formatted before this one's (`search_delta_batch`).
    formatted: usize,
    io: PsiRoundIo,
}

impl<'s> std::ops::Deref for DeltaCall<'s> {
    type Target = DeltaQuery<'s>;

    fn deref(&self) -> &DeltaQuery<'s> {
        &self.shared
    }
}

impl<'s> DeltaCall<'s> {
    /// The call of result `result` of the query that shares `query` and `round`, which is an extra
    /// result of the batch where `extra_result`: the results after a query's first are of its
    /// later subjects.
    fn of(
        query: &Arc<DeltaQuery<'s>>,
        round: &Arc<PsiRoundShared>,
        formatted: usize,
        (extra_result, result): (bool, usize),
    ) -> Self {
        DeltaCall {
            shared: query.clone(),
            result,
            formatted,
            io: round_io(round.clone(), (extra_result, result > 0), None),
        }
    }

    /// The call's subject source: the query's search's set for its first result, the record of a
    /// later one alone.
    fn call_source(&self) -> BlastpSubjectSource<'s> {
        match self.result {
            0 => self.shared.source,
            subject => match self.shared.source.fasta() {
                Some(set) => BlastpSubjectSource::Fasta(set.one(subject)),
                None => self.shared.source,
            },
        }
    }

    /// The placements of the call's subjects.
    fn call_placements(&self) -> &seq_range::Placements {
        match self.result {
            0 => &self.shared.placements,
            subject => &self.shared.record_placements[subject],
        }
    }

    /// The call's ranges (`BlastpRanges`), of its query's record in the run's `query_records`.
    fn ranges<'r>(&'r self, query_records: &'r [FastaRecord]) -> BlastpRanges<'r> {
        BlastpRanges {
            input_records: std::slice::from_ref(&query_records[self.ordinal]),
            query_input: &self.query_input,
            subject_placements: self.call_placements(),
            subject_kept: seq_range::KeptSearched::none(),
            x_ordinal_base: self.ordinal,
            shared_batch: Some(self.batch_base),
            searched_base: self.query,
            split_search_spaces: None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364,489-490
/// The one prefetch of a deltablast batch's round-1 results (`BlastFormatter_PreFetchSequenceData`
/// of the batch's results, whose bulk resolves the Seq-align ids of every query's subjects in one
/// pass, `ScopeWalk::bulk`), where LOSAT holds a call for each query (`held`): the call whose walk
/// makes it, the batch's first (whose arrival makes the report that the batch before held, after
/// NCBI's prefetch, also where its query has no hit) where a subject of the batch has parsed
/// Seq-ids, and the subjects of the calls after it that its walk loads with its own
/// (`db_subject::CallReads::batch_pass`, `blast_engine::call_share`; `xml`: whether a format
/// of the run is XML; `formats`: the run's formats, whose refusals the calls' own steps read),
/// and, for each call, what the other calls give the prefetch
/// (`BlastpReports::batch_others`, `shared_prefetch`): NCBI decides once for the batch whether
/// its prefetch fails, and writes the warning of that failure once (`shared::PrefetchWarning`).
/// The batch's count of Seq-aligns, which its `PRE_FETCH_SEQS_LIMIT` counts, is
/// `DeltaResult::batch_seq_aligns` (`search_delta_batch`), for `-db` and `-subject` alike. None
/// and `false` where the batch's calls search no database or are one.
fn batch_pass(
    run: &RoundsRun<'_>,
    scope_records: super::ScopeRecords<'_>,
    held: &mut [(DeltaCall<'_>, super::SearchedCall<'_>)],
    (xml, formats): (bool, &[crate::api::local_blast::FormatOutput<'_>]),
) -> Result<(
    usize,
    Vec<crate::report::db_subject::PassSubject>,
    Vec<super::BatchOthers>,
)> {
    let Some(database) = run.subject_source.database().filter(|_| held.len() > 1) else {
        return Ok((0, Vec::new(), vec![Default::default(); held.len()]));
    };
    // Whether a call's titles hold a parsed Seq-id: else the walk takes no subject of the later
    // calls.
    let parsed = held.iter().any(|(_, searched)| {
        searched
            .titles
            .as_ref()
            .is_some_and(|titles| titles.parsed().iter().any(Option::is_some))
    });
    // NCBI's prefetch comes before the batch's first report, whose arrival makes the report that
    // the batch before held, also where the first query has no hit: the first call's walk takes
    // it.
    let first = 0;
    let calls = held.len();
    let (taker, later) = held.split_at_mut(first + 1);
    let (taker_call, taker) = &mut taker[first];
    // Each call's share of the batch's one prefetch, with the finds of the batch's scope
    // (`call_share`), from its reports' values (`round_reports`).
    let share = |call: &DeltaCall<'_>,
                 searched: &mut super::SearchedCall<'_>,
                 pass: (Option<&mut std::collections::HashSet<u32>>, bool)| {
        let reports = round_reports(
            &[],
            (call.formatted, run.apart),
            &call.io,
            run.batches,
            call.query,
            run.searched_queries,
            scope_records,
            Some(run.xml2_carries),
            run.record_hits,
        );
        super::call_share(
            searched,
            std::slice::from_ref(&run.searched_queries[call.query]),
            (database, xml),
            (&call.ranges(run.query_records), &reports),
            formats,
            pass,
        )
    };
    // Whether the first call's subjects fail the batch's prefetch, with its finds: asked only
    // where a lookup of one throws on its id (`may_fail_prefetch`); its own prefetch decides its
    // warning (`shared_prefetch`).
    let mut fails = vec![false; calls];
    if may_fail_prefetch(taker) {
        fails[first] = share(&*taker_call, &mut *taker, (None, false))?.1;
    }
    // The subjects that the taker's own walk takes (or leaves to another place than `-db`).
    let taker = &*taker;
    let mut skip: std::collections::HashSet<u32> = if parsed {
        taker
            .listed_subjects
            .iter()
            .flat_map(|listed| {
                super::database::ListedTitles::walked_subjects(&taker.hit_lists, &[])
                    .map(move |(_, rank)| listed.ordinals[rank])
            })
            .collect()
    } else {
        Default::default()
    };
    // Each later call's share of the batch's one prefetch, with its finds (`call_share`): the
    // first call has no reported subject where it is not the writer (`shared_prefetch`), and its
    // own prefetch decides where it is.
    let mut warns = vec![false; calls];
    let mut pass = Vec::new();
    for (((call, searched), call_warns), call_fails) in later
        .iter_mut()
        .zip(&mut warns[first + 1..])
        .zip(&mut fails[first + 1..])
    {
        let (warning, failure, subjects) =
            share(call, searched, (parsed.then_some(&mut skip), true))?;
        (*call_warns, *call_fails) = (warning, failure);
        pass.extend(subjects);
    }
    let others = shared_prefetch(&mut *held, (&warns, &fails));
    Ok((first, pass, others))
}

/// Whether a call's reported subjects (`searched`) hold one whose lookup throws on its id, before
/// any find (`shared::BatchPrefetch::prefetch_fails_among`): where none does, the call fails no
/// batch's prefetch, whatever the batch's scope finds, and `call_share` need not ask.
fn may_fail_prefetch(searched: &super::SearchedCall<'_>) -> bool {
    searched.titles.as_ref().is_some_and(|titles| {
        crate::algorithm::common::database::BatchPrefetch::prefetch_fails_among(
            super::database::ListedTitles::reported_ranks(&searched.hit_lists)
                .map(|rank| titles.parsed().get(rank).and_then(Option::as_deref)),
        )
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
/// The one prefetch of a deltablast batch whose results LOSAT holds as a call for each query
/// (`held`): the batch's round-1 calls (`batch_pass`), or its domain sections of one round
/// (`search_delta_batch`, NCBI's one prefetch of the batch's domain results, `DomainPrefetch`).
/// NCBI decides once for the batch whether that prefetch fails, and writes the warning of its
/// failure once, before the batch's first report: the batch's first call with a reported subject
/// writes it (`shared::PrefetchWarning::Taker`, set in each call's titles), where another call's
/// subjects fail it (`warns`, 1:1 with the calls: `blast_engine::call_share` of each call after
/// the first, with its finds, by the warning's one predicate `shared::BatchPrefetch::warns_among`:
/// a lookup that throws on the id, or a load that throws where a file of the taxonomy database does
/// not open, of a subject that no query of the batch's scope takes; the first call has no reported
/// subject where it is not the writer), with parsed Seq-ids or without. Returns, for each call,
/// what the other calls give its prefetch's loads (`BlastpReports::batch_others`): whether a
/// subject of theirs throws on its id (`fails`, 1:1 with the calls: `blast_engine::call_share` of
/// each call, the first's too, with the same finds: not a subject that a query of the batch's
/// scope takes, whose lookup NCBI never makes; line DBID dlz-thr-f0), after which the reports load
/// what it did not (`shared::BatchPrefetch::loads_one_by_one`, which a load that throws on the
/// taxonomy database leaves as it is in every call: such a load writes no text).
fn shared_prefetch<C>(
    held: &mut [(C, super::SearchedCall<'_>)],
    (warns, fails): (&[bool], &[bool]),
) -> Vec<super::BatchOthers> {
    use super::database::ListedTitles;
    use crate::algorithm::common::database::PrefetchWarning;
    let others = super::BatchOthers::of_calls(fails);
    let writer = held.iter().position(|(_, searched)| {
        searched.titles.is_some()
            && ListedTitles::reported_ranks(&searched.hit_lists)
                .next()
                .is_some()
    });
    if let Some(writer) = writer {
        let others_fail = warns
            .iter()
            .enumerate()
            .any(|(at, &fails)| fails && at != writer);
        for (at, (_, searched)) in held.iter_mut().enumerate() {
            if let Some(titles) = searched.titles.as_mut() {
                titles.share_prefetch(if at == writer {
                    PrefetchWarning::Taker(others_fail)
                } else {
                    PrefetchWarning::Other
                });
            }
        }
    }
    others
}

/// A domain section of a deltablast batch with `-show_domain_hits` (`search_delta_batch`): the
/// call of rpsblast's (`delta_hooks::DomainReports`) of its query on the domain database, held
/// from its search to its report as the round's calls are (`DeltaCall`). Its query input is the
/// range's in its record (`round_query_input`), so its report shows rpsblast `-query_loc`'s
/// record coordinates.
struct DomainCall<'d> {
    query: usize,
    ordinal: usize,
    /// The results that the run formatted before this one's.
    formatted: usize,
    query_input: seq_range::QueryInput,
    subject_placements: seq_range::Placements,
    /// The query's final hit list of the batch's domain search (`CddDomains::list`).
    lists: &'d [Option<BlastpHitList>],
    /// The query's RPS gapped K from the batch's domain search (`CddDomains::gapped_k`).
    gapped_k: Option<&'d [f64]>,
    /// The query's moved effective lengths of that search (`DeltaRun::cdd_domains`).
    moved_lengths: Option<crate::stats::setup::ContextEffLengths>,
    /// `-db`, whose loader the scope asks after the domain database's, and the run's answers of
    /// the two loaders (`DomainResults::scope_next`).
    scope_next: Option<(
        &'d super::database::BlastpDatabase,
        &'d std::sync::Mutex<super::database::LoaderAnswers>,
    )>,
    /// The XML2 and JSON documents that the run's calls continue (`RoundsRun::xml2_carries`): the
    /// section joins its query's held report before the query's rounds, as NCBI's formatter
    /// holds it (`PrintOneResultSet` of the domain result, deltablast_app.cpp:371-375).
    xml2_carries: &'d crate::algorithm::blastp::held_report::HeldCarries,
    /// The `-subject` records with hits in the run's calls so far (`RoundsRun::record_hits`).
    record_hits: &'d super::RunRecords,
    /// Each format's rounds apart from the run's counts (`RoundsRun::apart`).
    apart: &'d [isize],
    /// Another query's report follows the section in its batch: with rounds, the first query's
    /// round 1 follows the sections of a batch of several queries, so no section is the batch's
    /// last report (`ScopeRecords::dropped`).
    followed: bool,
    /// With rounds NCBI formats the batch's sections before its round 1 is prefetched
    /// (`DomainResults::before_prefetch`).
    before_prefetch: bool,
    /// NCBI's prefetch of the batch's domain results (`DomainResults::prefetch`).
    prefetch: super::DomainPrefetch,
    /// What the batch's other sections give NCBI's one prefetch of its domain results with one
    /// round (`shared_prefetch`, set after the sections' searches); none before, with rounds and
    /// for a batch of one query.
    batch_others: super::BatchOthers,
}

/// The walk of `-db` where a domain section makes a held report (`DomainResults::db_walk`): the
/// made reports of the walk and their records (`HitLoads::made`, `ReportedPrefetch::made_records`).
type SectionDbWalk<'w> = (
    &'w [crate::report::db_subject::HeldMade],
    &'w [crate::algorithm::blastp::held_report::MadeRecord],
);

/// The walk of `-db` of a `-db` call (`SectionDbWalk`), with the call's query: of a prefetched
/// call (`call_db_walk`), or of one that failed after it made it
/// (`ErrorAfterBatchReports::made_first_walk`, `phase_error`).
type NextDbWalk<'w> = (usize, SectionDbWalk<'w>);

/// The walk of `-db` of the prefetched `-db` call `call` (`HitLoads::made`,
/// `ReportedPrefetch::made_records`), with its query.
fn call_db_walk<'p>(
    (call, _, done): &'p (
        DeltaCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    ),
) -> NextDbWalk<'p> {
    (
        call.query,
        (
            done.prefetched.hit_loads().made(),
            done.prefetched.made_records.as_slice(),
        ),
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-375,405-417
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
/// The walk of `-db` that loads the `-db` `Hit`s of the report that the arrival of the domain
/// section `section` makes (`DomainResults::db_walk`): that of the `-db` call that the run reports
/// next (`next`: prefetched, `call_db_walk`; or with rounds the batch's first, which failed after
/// it made the walk, `phase_error`), where it is of the section's query. That call's result
/// joins the section (`PsiRoundIo::follows_section`), so its writer makes no report at its arrival,
/// and its walk's report there (at the arrival, after the batch's prefetch, with one round; before
/// that prefetch with rounds, `HeldCarry::made_first`) is the one that the section's writer makes.
/// `None` where the next call is another query's (a section of a batch of several queries with
/// rounds, whose report holds no `-db` `Hit`s) or none follows.
fn section_db_walk<'p>(
    section: &DomainCall<'_>,
    next: Option<NextDbWalk<'p>>,
) -> Option<SectionDbWalk<'p>> {
    next.filter(|(query, _)| *query == section.query)
        .map(|(_, walk)| walk)
}

// No NCBI counterpart: NCBI has no records beside its reports.
/// `call`, a call of a domain section (`DomainCall`), on `outputs` without the receivers of the
/// library's records (`ReportOutputs::hits`, `ReportOutputs::observer`), which hold the hits of
/// `-db` or `-subject` alone: they are put back after it, also where it fails.
fn without_records<'o, R>(
    outputs: &mut ReportOutputs<'o>,
    call: impl FnOnce(&mut ReportOutputs<'o>) -> R,
) -> R {
    let (hits, observer) = (outputs.hits.take(), outputs.observer.take());
    let result = call(outputs);
    outputs.hits = hits;
    outputs.observer = observer;
    result
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417
/// The domain sections `sections` of a batch with rounds, which NCBI formats before the batch's
/// round 1 is prefetched (`search_delta_batch`), each in turn, the batch's first with the walk of
/// `-db` of the call of its query that the run reports next (`next`, `section_db_walk`); a
/// section's error is its call's (`domain_call_error`), as NCBI fails there before the prefetch.
/// `domain`: the sections' calls (`DomainReports`), which `sections` need. Returns the query of
/// the section reported last.
fn report_sections_first(
    sections: Vec<(
        DomainCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    )>,
    next: Option<NextDbWalk<'_>>,
    (run, domain, scope_records): (
        &RoundsRun<'_>,
        Option<&super::delta_hooks::DomainReports>,
        super::ScopeRecords<'_>,
    ),
    outputs: &mut ReportOutputs<'_>,
) -> Result<Option<usize>> {
    let mut reported_query = None;
    for (call, searched, done) in sections {
        reported_query = Some(call.query);
        let domain = domain.expect("the domain sections' calls");
        let reported = without_records(outputs, |outputs| {
            report_call(
                searched,
                done,
                std::slice::from_ref(&run.searched_queries[call.query]),
                domain.subject_source(),
                outputs,
                run.pool,
                &call.ranges(run.query_records),
                &call.reports(
                    run.batches,
                    run.searched_queries,
                    scope_records,
                    (section_db_walk(&call, next), None),
                ),
            )
        });
        if let Err(error) = reported {
            return Err(domain_call_error(error, domain, outputs)?);
        }
    }
    Ok(reported_query)
}

/// The error of a domain section's call: as a round's (`round_call_error`, the posts of the
/// reads of the domain database; the driver wrote the prologs, `run_queries`).
fn domain_call_error(
    error: anyhow::Error,
    domain: &super::delta_hooks::DomainReports,
    outputs: &mut ReportOutputs<'_>,
) -> Result<anyhow::Error> {
    if !error.is::<ErrorAfterBatchReports>() {
        return Ok(error);
    }
    round_call_error(
        error,
        &domain.args,
        1,
        &[],
        domain.subject_source(),
        outputs,
    )
}

/// The call of a deltablast batch whose error `phase_error` places: the prefetch of a domain
/// section's call (its error is the call's, `domain_call_error`), or round 1's of the query at
/// this index (the round's error, `round_call_error`).
#[derive(Clone, Copy)]
enum FailedCall {
    Section,
    Round(usize),
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-369,404-417,489-491
/// The error `error` of a phase of a deltablast batch (`search_delta_batch`), with what NCBI
/// writes before it: of the prefetch of a domain section's call (`FailedCall::Section`), of round
/// 1's prefetch's share (`batch_pass`) or of round 1's call of a query (`FailedCall::Round`,
/// `prefetch_call`). Where NCBI meets it after domain sections (`fails_after_sections`), NCBI has
/// formatted the batch's sections before the failed call, with rounds each with no prefetch
/// (`sections`, not yet reported; with one round none, as NCBI prefetches the batch's results and
/// its domain results before any of its reports): they are reported first
/// (`report_sections_first`), the batch's first with the walk of `-db` of its query's round-1 call
/// (`next`, prefetched; else the one that `error` carries, which the failed round-1 call made
/// before it failed, `ErrorAfterBatchReports::made_first_walk`, also where its batch's prefetch
/// stopped it before any report, `CallReads::stop_makes_first`; none where a section's call
/// failed, before any round-1 call), then the failed call's error. Where no walk is there and the
/// run holds a report with `-db` `Hit`s, the sections are not reported, whatever the error
/// (`reports_sections`): the failed call's error comes alone. LOSAT's other refusals are returned
/// as they are, without the sections.
fn phase_error(
    error: anyhow::Error,
    sections: Vec<(
        DomainCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    )>,
    (next, failed): (Option<NextDbWalk<'_>>, FailedCall),
    (run, domain): (&RoundsRun<'_>, Option<&super::delta_hooks::DomainReports>),
    scope_records: super::ScopeRecords<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<anyhow::Error> {
    if !fails_after_sections(&error) {
        return Ok(error);
    }
    let failed_walk = match failed {
        FailedCall::Section => None,
        FailedCall::Round(query) => failed_db_walk(&error, query),
    };
    let walk = next.or(failed_walk);
    if reports_sections(walk, run.xml2_carries) {
        report_sections_first(sections, walk, (run, domain, scope_records), outputs)?;
    }
    match failed {
        FailedCall::Section => {
            domain_call_error(error, domain.expect("the domain sections' calls"), outputs)
        }
        FailedCall::Round(_) => {
            round_call_error(error, run.args, 1, &[], run.subject_source, outputs)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
/// Whether a failing phase of a deltablast batch reports the batch's domain sections before its
/// error (`phase_error`), with the walk `walk` of `-db` that it has for them: the arrival of the
/// batch's first section makes the XML2 or JSON report of the query before, which the run holds
/// (`carries`, `HeldCarries::keeps_hits`), and only that walk loads and checks the report's `-db`
/// `Hit`s. Without a walk such a report would be written with `Hit`s that nothing has checked, so
/// the sections are left out; a run that holds none (another format, the first batch, a report
/// without `-db` `Hit`s) needs no walk.
fn reports_sections(
    walk: Option<NextDbWalk<'_>>,
    carries: &crate::algorithm::blastp::held_report::HeldCarries,
) -> bool {
    walk.is_some() || !carries.keeps_hits(crate::algorithm::blastp::held_report::HeldOf::Db)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417,490-504
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
/// Whether NCBI meets the error `error` of a phase of a deltablast batch (`phase_error`) after it
/// formatted the batch's domain sections before the failed call, as it formats each section with
/// rounds with no prefetch, after the sections before it, and everything of the batch's round 1
/// after them all (`DoPsiBlastIterations`): a failure after the batch's reports
/// (`ErrorAfterBatchReports`: the reader's error of a call's prefetch, LOSAT's refusal where NCBI
/// crashes on an empty taxonomy database, LOSAT's refusals made after a batch's reports), or
/// NCBI's own error (`NativeError`: its read of `PRE_FETCH_SEQS_LIMIT` at round 1's prefetch,
/// whose domain sections read none, `BlastpReports::results_prefetched`; the reader's errors of
/// that prefetch, `batch_pass`; and the domain database's reader's error at the record that its
/// loader serves for the id of a `-db` `Hit`, `report_prep::call_domain_records`, where NCBI's
/// prefetch warns and its run goes on but LOSAT's ends). A refusal of LOSAT's that is neither is
/// returned without the batch's sections.
fn fails_after_sections(error: &anyhow::Error) -> bool {
    error.is::<ErrorAfterBatchReports>() || error.is::<crate::cli::NativeError>()
}

/// The walk of `-db` that the call of the query `failed` made before it failed with `error`
/// (`ErrorAfterBatchReports::made_first_walk`), with that query; `None` where it made none.
fn failed_db_walk(error: &anyhow::Error, failed: usize) -> Option<NextDbWalk<'_>> {
    let walk = error
        .downcast_ref::<ErrorAfterBatchReports>()?
        .made_first_walk
        .as_ref()?;
    Some((failed, (walk.made.as_slice(), walk.records.as_slice())))
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
/// How the `-db` call that the run reports next (`next`, prefetched) reads its subjects where it
/// is of the query of the domain section `section` with one round (`DomainResults::db_read`): its
/// batch's prefetch runs before the section's, in the scope that the section's rows read
/// (`query_bioseq::PrefetchBefore`). `None` where the next call is another query's or none
/// follows.
fn section_db_read(
    section: &DomainCall<'_>,
    next: Option<&(
        DeltaCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    )>,
) -> Option<crate::report::db_subject::ReportRead> {
    next.filter(|(call, _, _)| call.query == section.query)
        .and_then(|(_, _, done)| done.prefetched.hit_loads().prefetch_of_report(0))
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-754
/// The `-db` Bioseqs that the prefetch of a batch's domain results with one round (one for the
/// batch, `DomainPrefetch::Batch`) loads in its scope before the batch's `-db` reports
/// (`PsiRoundIo::domain_loads`), from its domain sections `sections` (prefetched): their records
/// of `-db` (`DomainRecords::records`, `ListedTitles::section_shown`), as the sections that report
/// subjects read them (their prefetch's `ReportRead`). LOSAT does not know it
/// (`DomainLoads::default`) where such a section has no titles or no read, or two such sections
/// read differently; it loads nothing where no section reports a subject.
fn section_db_loads(
    sections: &[(
        DomainCall<'_>,
        super::SearchedCall<'_>,
        super::CallPrefetch<'_>,
    )],
) -> crate::report::query_bioseq::DomainLoads {
    use crate::report::db_subject::ReportRead;
    use crate::report::query_bioseq::DomainLoads;
    let mut read: Option<ReportRead> = None;
    let mut loaded = Vec::new();
    for (_, searched, done) in sections {
        let mut ranks = super::database::ListedTitles::reported_ranks(&searched.hit_lists);
        if ranks.next().is_none() {
            continue;
        }
        let own = done.prefetched.hit_loads().prefetch_of_report(0);
        let same = |one: ReportRead, other: ReportRead| {
            (one.one_by_one, one.prefetch_fails) == (other.one_by_one, other.prefetch_fails)
        };
        match (own, read) {
            (Some(own), Some(read)) if !same(own, read) => return DomainLoads::default(),
            (Some(own), _) if searched.titles.is_some() => read = Some(own),
            _ => return DomainLoads::default(),
        }
        loaded.extend(
            (done.prefetched.domain.iter())
                .flat_map(|domain| domain.records())
                .map(|(_, bioseq)| {
                    (
                        bioseq.record.alignment_id(),
                        bioseq.ordinal(),
                        bioseq.record.bioseq_defline().ids.as_slice(),
                    )
                }),
        );
    }
    DomainLoads::of(Some(read.unwrap_or(ReportRead::from(true))), loaded)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
/// Notes on the run's carries that the arrival of the `-db` result of query `query`, reported
/// after the result `before` (its query, and whether it was a domain section), makes the report of
/// a domain section of another query (with rounds, the first query's round 1 after the sections of
/// a batch of several queries makes the last section's report): the section's domain `Hit`s, which
/// the walk of `-db` does not load, are that report's, made first by the next walk of the domain
/// database (the next batch's first section, as it enters its batch; else the rounds' epilog), and
/// the writer of that walk's call reads none of them as its own (`HeldCarry::made_first`,
/// `HeldMade::made_first`), as a section's arrival before its batch's prefetch makes the `-db`
/// `Hit`s of the report held before it (`report_prep`).
fn note_section_made(
    xml2_carries: &crate::algorithm::blastp::held_report::HeldCarries,
    before: Option<(usize, bool)>,
    query: usize,
) {
    if before.is_some_and(|(before, section)| section && before != query) {
        xml2_carries.note_made_first(crate::algorithm::blastp::held_report::HeldOf::Domain);
    }
}

impl DomainCall<'_> {
    /// The call's ranges (`BlastpRanges`), of its query's record in the run's `query_records`.
    fn ranges<'r>(&'r self, query_records: &'r [FastaRecord]) -> BlastpRanges<'r> {
        BlastpRanges {
            input_records: std::slice::from_ref(&query_records[self.ordinal]),
            query_input: &self.query_input,
            subject_placements: &self.subject_placements,
            subject_kept: seq_range::KeptSearched::none(),
            x_ordinal_base: self.ordinal,
            shared_batch: None,
            searched_base: self.query,
            split_search_spaces: None,
        }
    }

    /// The call's reports (`BlastpReports`): a round's (`round_reports`) outside the rounds, with
    /// the query's hit list of the domain search as the RPS step's results, and where it writes,
    /// the walk of `-db` that loads the `-db` `Hit`s of the report that its arrival makes and,
    /// with one round, how that `-db` call reads its subjects (`db_walk`, `db_read`;
    /// `section_db_walk`, `DomainResults::db_read`).
    fn reports<'r>(
        &'r self,
        batches: &'r QueryBatches,
        searched_queries: &'r [FastaRecord],
        scope_records: super::ScopeRecords<'r>,
        (db_walk, db_read): (
            Option<SectionDbWalk<'r>>,
            Option<crate::report::db_subject::ReportRead>,
        ),
    ) -> BlastpReports<'r> {
        BlastpReports {
            reader_warnings: &[],
            identity_warned: 0,
            epilog: false,
            x_prolog: false,
            x_queries_before: self.formatted,
            x_queries_apart: self.apart,
            xml2_carries: Some(self.xml2_carries),
            last_call: false,
            psi_round: None,
            stopped_pssms: None,
            query_scopes: batches
                .query_scopes
                .as_ref()
                .map(|scopes| scopes.numbered_from(self.query)),
            all_searched_queries: Some(searched_queries),
            x_run_queries: None,
            run_batches: Some(batches),
            scope_records: Some(super::ScopeRecords {
                dropped: scope_records.dropped.filter(|_| !self.followed),
                ..scope_records
            }),
            strategy_next: None,
            call_requests: None,
            x_plan_blocks: false,
            domain_results: Some(super::DomainResults {
                lists: self.lists,
                gapped_k: self.gapped_k,
                moved_lengths: self.moved_lengths,
                scope_next: self.scope_next,
                before_prefetch: self.before_prefetch,
                batch_last: batches
                    .dropped_run(batches.searched_span(self.query))
                    .contains(self.query),
                db_walk,
                prefetch: self.prefetch,
                db_read,
            }),
            record_hits: Some(self.record_hits),
            delta_result: None,
            batch_pass: &[],
            pass_made: false,
            batch_others: self.batch_others,
            x_staged: false,
        }
    }
}

/// The scope records of a deltablast round-1 call (`ScopeRecords::dropped`), one answer for its
/// prefetch's walk (whether the report that the call holds at its end is made after NCBI drops
/// the batch, `db_subject::CallReads::dropped`) and for its report. With rounds, a batch of
/// several queries (`batch_queries`, of the run's `batches`) ends with its first query's later
/// rounds where that query's round 1 has alignments (`first_has_alignments`, its round's outcome;
/// `run_queries`), whose query `scope_records` names; those rounds join the report of the round
/// 1s of the batch's trailing joined run where `QueryBatches::rounds_join`, else the batch's last
/// report holds those round 1s (`QueryBatches::rounds_dropped_run`). No other round 1 is in the
/// batch's last report: the next round 1 makes the report of the one before in the batch's scope.
/// `first_has_alignments` is `None` before the first query's outcome is made (that query's own
/// call). `alone`: one round or one query, whose `scope_records` hold the answer.
fn round_one_scope<'r>(
    scope_records: super::ScopeRecords<'r>,
    (batches, alone, batch_queries): (&QueryBatches, bool, std::ops::Range<usize>),
    first_has_alignments: Option<bool>,
) -> super::ScopeRecords<'r> {
    super::ScopeRecords {
        dropped: if alone {
            scope_records.dropped
        } else {
            batches.rounds_dropped_run(batch_queries, first_has_alignments)
        },
        ..scope_records
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-174
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:326-375
/// Round 1 of every query of a deltablast batch, the queries `batch_queries` (`CDeltaBlast::Run`,
/// then the application's steps after it): the domain search of every query, then for each query
/// its PSSM of its domains and its search, through the reads of its results' Seq-align ids
/// (`search_call`; NCBI's errors and warnings of those reads come there, before the next query's
/// PSSM); then the batch's first PSSM's files (`SavePssmToFile`), the batch's prefetch
/// (`prefetch_call`, each call's in the queries' order) and its reports (`report_call`). The round
/// is reported with round labels where rounds follow (`PsiRoundIo::silent`); its outcomes are each
/// query's first result's (`RoundOne`). `calls` counts the result sets formatted in the run.
///
/// A batch whose PSSM engine fails (`stop`, `QueryBatches::stop_set_up`) runs the same steps up to
/// the failing query (`SetUpStop::at`): the set-up of its domain search (`DeltaRun::batch_set_up`),
/// the domain search, then each query before the failing one, and the failing query's profile
/// input (`DeltaRun::cdd_stop`); `None` then, and the caller returns the engine's error (NCBI
/// 2.17.0 probes of fix round 1 of line RL4 item deltablast-rpsdb-nomatrix-row, rows
/// `db.aff.dl.dtn.se.6`, `db.aff.dl.dtn.ves.6`, `db.aff.dl.dbn.se.6`, `db.dl.r2.utf8.rps.se.6`,
/// `db.dl.r2.utf8.db.se.6`, `db.dl.nopsq.nolet_mid.6`, `db.dl.xe.6`).
#[allow(clippy::too_many_arguments)]
fn search_delta_batch(
    run: &RoundsRun<'_>,
    delta: &super::DeltaRun,
    batch_queries: std::ops::Range<usize>,
    scope_records: super::ScopeRecords<'_>,
    files: &mut RoundFiles,
    carried_ascii: &mut Option<Vec<(&'static str, KarlinBlk)>>,
    calls: &mut usize,
    outputs: &mut ReportOutputs<'_>,
    stop: Option<crate::blastinput::query_batch::SetUpStop>,
) -> Result<Option<DeltaBatch>> {
    let RoundsRun {
        args,
        plan,
        query_records,
        searched_queries,
        query_input,
        batches,
        subjects,
        subject_source,
        subject_label,
        pool,
        modes,
        xml2_carries,
        record_hits,
        apart,
        pssm_scope,
    } = *run;
    // The query of each PSSM (`CddQuery`): its searched letters, its record, where they lie in it
    // and its Seq-align id.
    let alone = batch_queries.len() == 1;
    let ids: Vec<_> = batch_queries
        .clone()
        .map(|query| {
            let ordinal = query_input.ordinal(query);
            crate::algorithm::psiblast::pssm::fasta_query_id(
                &query_records[ordinal],
                args.first_query_ordinal + ordinal + 1,
            )
        })
        .collect();
    let cdd_queries: Vec<_> = (0..ids.len())
        .map(|index| {
            let query = batch_queries.start + index;
            super::delta_hooks::CddQuery {
                record: &searched_queries[query],
                input: &query_records[query_input.ordinal(query)],
                placement: query_input.placements.get(query),
                id: &ids[index],
                alone,
            }
        })
        .collect();
    // The set-up of the batch's domain search that its search does not run, with the run's scopes
    // (`DeltaRun::batch_set_up`: a stopping batch's, a domain database of several volumes').
    delta.batch_set_up(
        args,
        (
            &searched_queries[batch_queries.clone()],
            crate::blastinput::query_batch::run_scopes(batches.query_scopes.as_ref()),
            batch_queries.start,
        ),
        stop.is_some(),
        &mut *outputs.diagnostics,
        subject_source.database(),
    )?;
    let stop_at = stop.map(|stop| stop.at);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:89-90
    // One domain search of every query of the batch (`x_FindDomainHits`) comes before the first
    // query's PSSM.
    let (domains, moved_lengths) = delta.cdd_domains(
        &cdd_queries,
        query_input.range_length,
        pool,
        &mut *outputs.diagnostics,
        args.archive.as_ref(),
        subject_source.database(),
    )?;
    // `-show_domain_hits`: the calls of the domain sections (`DomainReports`), with deltablast's
    // `-db` and formatting options. With `-num_iterations 1` and only archive formats requested,
    // NCBI writes only the archive and neither prefetches nor formats domain results
    // (`deltablast_app.cpp:360-362`).
    let one_round = plan.num_iterations == 1;
    let all_archive = !outputs.formats.is_empty()
        && outputs
            .formats
            .iter()
            .all(|format| format.refusal.refused() || super::blastp_is_archive(format.outfmt));
    let domain_reports = if one_round && all_archive {
        None
    } else {
        delta.domain_reports(args, subject_source.database(), &domains, one_round)
    };
    let results = round_one_results(subject_source);
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:357-378
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-416
    // The results that the batch formats, in NCBI's order: with one round each query's domain
    // section, then its results; with rounds every query's domain section, then the results
    // (the batch is one query, but with `-num_iterations 0`). `formatted` numbers them from the
    // run's results formatted before (`calls`, `m_QueriesFormatted`), each domain section one.
    let sections = usize::from(domain_reports.is_some());
    let per_query = sections + results;
    let domain_formatted =
        |index: usize| -> usize { *calls + if one_round { index * per_query } else { index } };
    let round_formatted = |index: usize, result_index: usize| -> usize {
        *calls
            + if one_round {
                index * per_query + sections + result_index
            } else {
                sections * ids.len() + index * results + result_index
            }
    };
    let state = IterationState::new(plan.num_iterations);
    // Each record's own placements, for the calls of a set of several records after the first.
    let record_placements: Arc<[seq_range::Placements]> = (0..results)
        .map(|subject| match subject {
            0 => seq_range::Placements::default(),
            subject => {
                seq_range::Placements(subjects.placements.get(subject).into_iter().collect())
            }
        })
        .collect();
    // One entry for each query: its one search, whose results are made at the prefetch
    // (`subject_results`).
    let mut held = Vec::with_capacity(ids.len());
    let mut cdd_queries_out = Vec::with_capacity(ids.len());
    let mut first_pssm = None;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:93-150
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    // `CDeltaBlast::Run` makes the search's first request of `-db`'s OIDs in its search of the
    // batch's first query, before the later queries' profile inputs, and before the application
    // formats the batch: NCBI's lines of the alias files' id lists where it builds the OID list
    // there (`search_start_posts`) come after that search (`write_delta_start`; taken here,
    // before the rounds' calls take them), in a batch that stops too, and none where the first
    // query fails before its search (NCBI 2.17.0 probes `dlsdb`, `dlsdt`, `dlsdq2` of item O-4 of
    // line RG-F3; `dbn.se`, `dbn.se.sdh`, `dbn.efirst.sdh` of fix round 1 of line RL4 item
    // deltablast-rpsdb-nomatrix-row, row `db.aff.dl.dbn.se.6`).
    let mut start_posts = subject_source
        .database()
        .map(|database| crate::algorithm::common::database::search_start_posts(database.seqdb()));
    for (index, domains) in domains.iter().enumerate() {
        let query = batch_queries.start + index;
        // The query at which the batch's PSSM engine fails: its profile input, then the engine's
        // error (the caller's).
        if stop_at == Some(index) {
            delta.cdd_stop(
                args,
                &cdd_queries[index],
                domains,
                &mut *outputs.diagnostics,
            )?;
            return Ok(None);
        }
        let cdd = delta.cdd_pssm(
            args,
            &plan.request,
            &cdd_queries[index],
            domains,
            &mut *outputs.diagnostics,
        )?;
        let mut current = cdd.pssm;
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:328-353
        // NCBI saves the batch's first PSSM only (`SavePssmToFile` of the first query's), its
        // ASCII PSSM with the application's ancillary data (`m_AncillaryData`).
        if index > 0 {
            current.asn = None;
            current.ascii = None;
            current.asn_posts.clear();
        } else if let Some(object) = current.object.clone().filter(|_| current.ascii.is_some()) {
            let blocks = carried_ascii.get_or_insert_with(|| {
                crate::algorithm::psiblast::in_pssm_files::ascii_ancillary(&object).to_vec()
            });
            current.ascii = Some(crate::algorithm::psiblast::in_pssm_files::ascii_pssm_with(
                &object, blocks,
            ));
        }
        let record = &searched_queries[query];
        let ordinal = query_input.ordinal(query);
        // Round 1's query is that of the PSSM's Bioseq; round 2 starts from it again
        // (`pssm_round_args`), so the round's query is not kept.
        let round_args = pssm_round_args(
            args,
            modes,
            Some(&current),
            record,
            false,
            1,
            *calls + held.len() * results,
            &mut None,
            Some(&cdd.query),
            query_input
                .placements
                .get(query)
                .map(|_| &query_records[ordinal]),
        )?;
        // The run's first round-1 search starts here (`refuse_at_round_one`). The refusal of the
        // XML2 and JSON reports is of reports that a batch that stops does not make.
        if index == 0 && *calls == 0 {
            refuse_at_round_one(args)?;
        }
        if index == 0 && *calls == 0 && stop_at.is_none() {
            // With `-show_domain_hits` the domain database is in NCBI's scope (`domain_reports`,
            // which with the option is `None` only where no XML2 or JSON report is formatted).
            super::refuse_held_xml2_reports(
                args,
                outputs,
                subject_source.database(),
                domain_reports
                    .as_ref()
                    .and_then(|reports| reports.subject_source().database()),
                searched_queries,
                batches,
            )?;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-166
        // The round's one search of the query (`CPsiBl2Seq` for a subject set), then its results
        // (`subject_results`): each is held as a call of its own from its prefetch (the first of
        // a query's, from its search) to its report, its query's report of its subject alone,
        // after the first an extra result of the batch.
        // What the query's results share: its PSSM's letters and its round's query input.
        let cdd_letters: Arc<[u8]> = Arc::from(cdd.query.seq());
        let call_query_input = Arc::new(delta_round_query_input(
            query_input,
            query,
            &query_records[ordinal],
        ));
        let round_shared = round_shared(args, plan, &state, index == 0, Some(cdd_letters), None);
        let delta_query = Arc::new(DeltaQuery {
            query,
            ordinal,
            batch_base: query_input.ordinal(batch_queries.start),
            query_input: call_query_input,
            source: subject_source,
            placements: subjects.placements.clone(),
            record_placements: record_placements.clone(),
        });
        let call = DeltaCall::of(
            &delta_query,
            &round_shared,
            round_formatted(index, 0),
            (index > 0, 0),
        );
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-156
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:425
        // `CPsiBlast::Run` meets an empty `-db` or unopenable `.psq` here, after the domain
        // search and CDD PSSM, and before `SavePssmToFile` or report formatting. The setup's
        // checks, which the search's call reports, come before the unopenable `.psq`.
        let database = call.call_source().database();
        if let Some(failure) = database
            .and_then(|db| crate::algorithm::common::database::PsiSearchReadFailure::of(db.seqdb()))
            .filter(|failure| {
                failure.precedes_setup_checks()
                    || super::split_steps::setup_checks(&round_args, database, &[], true).is_ok()
            })
        {
            return Err(unreadable_delta_search(
                failure,
                args,
                start_posts,
                outputs,
            )?);
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:326-353 and 405
        // NCBI saves the first batch's PSSM once `CDeltaBlast::Run` has returned, so its errors of
        // the first query's domain stage (`NULL alignments` of a query of X alone) and PSSM, of
        // `-db` and of round 1's set-up for the subjects (`first_batch_fails_set_up`) come before
        // LOSAT's refusals of the files; a batch that stops saves none. (The refusals come before
        // an error of a later query's PSSM or of round 1's search after its set-up.)
        if index == 0 && *calls == 0 && stop_at.is_none() {
            super::check_psiblast_pssm_files(
                args,
                (query_records, searched_queries),
                batches,
                (subject_source.database(), subjects.subjects()),
                pssm_scope,
            )?;
        }
        let searched = search_call(
            round_args,
            std::slice::from_ref(record),
            call.call_source(),
            subject_label,
            outputs,
            pool,
            None,
            &call.ranges(query_records),
            &round_reports(
                &[],
                (call.formatted, apart),
                &call.io,
                batches,
                query,
                searched_queries,
                scope_records,
                Some(xml2_carries),
                record_hits,
            ),
            super::x_lookup_ahead::XAheadBlock::none(),
        );
        // The first query's search makes the first request of OIDs (`write_delta_start`).
        if start_posts.is_some() {
            write_delta_start(
                &mut start_posts,
                searched.is_ok(),
                args,
                subject_source,
                outputs,
            )?;
        }
        let searched = match searched {
            Ok(searched) => searched.expect("a round's call is not of the preliminary stage only"),
            Err(error) => {
                if error.is::<ErrorAfterBatchReports>() {
                    return Err(round_call_error(
                        error,
                        args,
                        1,
                        &[],
                        subject_source,
                        outputs,
                    )?);
                }
                return Err(error);
            }
        };
        held.push((call, searched));
        if index == 0 {
            first_pssm = Some(current);
        }
        cdd_queries_out.push(cdd.query);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:89-90
    // `-show_domain_hits`: each query's domain section is rpsblast's call of the query on the
    // domain database, whose RPS step takes the query's hit list of the batch's domain search
    // (`BlastpReports::domain_results`): NCBI formats the results of that search
    // (`CDeltaBlast::GetDomainResults`), which `CDeltaBlast::Run` has made by now.
    let mut domain_held = Vec::with_capacity(sections * ids.len());
    // `-db`, whose loader the scope asks after a domain loader of its own.
    let scope_side = delta.scope_domain();
    // The batch's asks of the scope's two loaders (`LoaderAnswers::next_batch`): NCBI resets the
    // scope after each batch but with outfmt 5, makes the batch's last report in the next batch's
    // scope with outfmt 13 to 16 (and in the batch's own only through a load of the batch, its
    // prefetch or a PSSM's read, `LoaderAnswers::entry`), and with rounds formats the domain
    // sections first.
    if let Some(side) = scope_side.as_deref() {
        let keeps_scope =
            (outputs.formats.iter()).any(|format| super::blastp_is_xml(format.outfmt));
        let last_report = super::database::LastReport::of(
            (outputs.formats.iter())
                .map(|format| crate::report::db_subject::FormatThrow::is_xml2(format.outfmt)),
        );
        let joined = batches.held_lead(batch_queries.end - 1) < batch_queries.start;
        let mut answers = side.answers().lock().expect("deltablast's loader answers");
        answers.next_batch(!one_round, keeps_scope, last_report, joined);
        // Whether NCBI's run of each format of the call alone, its other searches' too, goes on
        // after a domain section `Hit` whose `-db` load throws (`ListedTitles::section_shown`):
        // each format's own answer, not the call's of them together. A pairwise report in an
        // archive reads its subjects (`section_in_archive`).
        answers.catch_sections(
            (outputs.formats.iter())
                .map(|format| format.outfmt)
                .chain(outputs.other_outfmts.iter().map(|outfmt| outfmt.as_bytes()))
                .map(|outfmt| {
                    let pairwise = super::section_in_archive(outfmt, one_round);
                    let outfmt = if pairwise { b"0".as_slice() } else { outfmt };
                    crate::report::db_subject::FormatThrow::of_outfmt(
                        outfmt,
                        crate::blastinput::app::Program::Blastp,
                        args.app.request_kind(),
                        args.html.is_some(),
                    )
                }),
            !one_round || plan.save_last,
        );
        // No line, no lookup: with `-num_descriptions 0` the reports have none.
        let mains = args.num_descriptions > 0
            && (outputs.formats.iter())
                .any(|format| crate::report::db_subject::FormatThrow::describes(format.outfmt));
        let archive = args.num_descriptions > 0
            && (outputs.formats.iter())
                .any(|format| super::section_in_archive(format.outfmt, one_round));
        answers.note_describes(mains || archive, mains);
    }
    let scope_next = scope_side
        .as_deref()
        .zip(subject_source.database())
        .map(|(side, main)| (main, side.answers()));
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:366-369
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:741-749
    // With one round NCBI prefetches the batch's domain results as one set, which counts the
    // Seq-aligns of every query's domain search (gapped, one for each HSP); with rounds it
    // prefetches none of them (`DomainPrefetch`).
    let domain_prefetch = match one_round {
        true => super::DomainPrefetch::Batch(
            (domains.iter())
                .map(|query| super::blastp_seq_aligns(std::slice::from_ref(query.list()), true))
                .sum(),
        ),
        false => super::DomainPrefetch::None,
    };
    if let Some(domain) = domain_reports.as_ref() {
        for (index, domains) in domains.iter().enumerate() {
            let query = batch_queries.start + index;
            let ordinal = query_input.ordinal(query);
            let call = DomainCall {
                query,
                ordinal,
                formatted: domain_formatted(index),
                query_input: round_query_input(query_input, query, &query_records[ordinal]),
                subject_placements: seq_range::Placements::default(),
                lists: std::slice::from_ref(domains.list()),
                gapped_k: domains.gapped_k().map(std::slice::from_ref),
                moved_lengths: (moved_lengths.iter())
                    .find_map(|&(moved, lengths)| (moved == index).then_some(lengths)),
                scope_next,
                xml2_carries,
                record_hits,
                apart,
                followed: !one_round && !alone,
                before_prefetch: !one_round,
                prefetch: domain_prefetch,
                batch_others: super::BatchOthers::default(),
            };
            let searched = without_records(outputs, |outputs| {
                search_call(
                    domain.args.clone(),
                    std::slice::from_ref(&searched_queries[query]),
                    domain.subject_source(),
                    subject_label,
                    outputs,
                    pool,
                    None,
                    &call.ranges(query_records),
                    &call.reports(batches, searched_queries, scope_records, (None, None)),
                    super::x_lookup_ahead::XAheadBlock::none(),
                )
            });
            match searched {
                Ok(searched) => domain_held.push((
                    call,
                    searched.expect("a domain section's call is not of the preliminary stage only"),
                )),
                Err(error) => {
                    return Err(domain_call_error(error, domain, outputs)?);
                }
            }
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:353,405
    // `SavePssmToFile` of the batch's first PSSM: after the searches of the batch
    // (`CDeltaBlast::Run` has returned), before its prefetch.
    if let Some(first) = first_pssm.as_ref() {
        write_round_pssm(args, files, first, outputs)?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
    // The prefetches: with one round the round's results, then the batch's domain results
    // (`BlastFormatter_PreFetchSequenceData` of each set; each section's prefetch counts its
    // set's Seq-aligns, `DomainPrefetch`); with rounds the domain sections are formatted with no
    // prefetch, before the rounds' prefetch.
    let mut domain_prefetched = Vec::with_capacity(domain_held.len());
    let mut prefetched: Vec<(DeltaCall<'_>, _, _)> =
        Vec::with_capacity(held.len() * results.max(1));
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-365
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
    // The round's prefetch is one of the batch's results, all of its queries' and subjects', whose
    // Seq-aligns it counts together (`DeltaResult`; probes dlL4 and dlL5 of line DBID item
    // s7wk-dl, `blastdb-ids-20261021/R/ad71/s7dl/probe/`: 5 Seq-aligns of two queries read one by
    // one at a limit of 4, prefetch at 5).
    let batch_seq_aligns: usize = held
        .iter()
        .map(|(_, searched)| super::blastp_seq_aligns(&searched.hit_lists, !searched.args.ungapped))
        .sum();
    // The ids of the run's records, which each result's call refuses by (`DeltaResult`), made
    // once for the batch (line DBID item s7wk-dl, review 1 B1); none where the run's reads cannot
    // be refused (`RunRecords::refusable`), whose calls refuse by no ids.
    let run_believed: Vec<_> = if record_hits.refusable {
        subject_source
            .fasta_records()
            .iter()
            .map(FastaRecord::believed)
            .collect()
    } else {
        Vec::new()
    };
    // The loads of the batch's one prefetch in NCBI's cache of header records
    // (`DeltaResult::title_loads`).
    let title_loads = std::sync::Mutex::new(Vec::new());
    let phases = if one_round {
        [false, true]
    } else {
        [true, false]
    };
    let xml = crate::blastinput::query_batch::outfmts_have_xml(
        outputs.formats.iter().map(|format| format.outfmt),
    );
    for domain_phase in phases {
        if domain_phase {
            let Some(domain) = domain_reports.as_ref() else {
                continue;
            };
            // With one round NCBI prefetches the batch's domain results once: a subject of one
            // section whose lookup throws on its id, or whose load throws where a file of the
            // taxonomy database does not open, fails it for every section, and its warning is
            // written once (`shared_prefetch`, as the round-1 calls' `batch_pass`).
            let others = match domain.subject_source().database() {
                Some(database) if one_round && domain_held.len() > 1 => {
                    // Each section's share, with the finds of the batch's prefetch on the
                    // domain database (`call_share`), which NCBI makes before any section's
                    // report: also where every live report of the section is an XML2 or JSON
                    // report made after the drop, whose own `prefetch_call` makes none.
                    // The first section's share asks no warning (its own prefetch decides it),
                    // and is asked only where a lookup of its subjects throws on its id
                    // (`may_fail_prefetch`).
                    let mut warns = vec![false; domain_held.len()];
                    let mut fails = vec![false; domain_held.len()];
                    for (at, ((call, searched), (call_warns, call_fails))) in domain_held
                        .iter_mut()
                        .zip(warns.iter_mut().zip(&mut fails))
                        .enumerate()
                    {
                        if at == 0 && !may_fail_prefetch(searched) {
                            continue;
                        }
                        (*call_warns, *call_fails, _) = super::call_share(
                            searched,
                            std::slice::from_ref(&searched_queries[call.query]),
                            (database, xml),
                            (
                                &call.ranges(query_records),
                                &call.reports(
                                    batches,
                                    searched_queries,
                                    scope_records,
                                    (None, None),
                                ),
                            ),
                            &outputs.formats,
                            (None, at > 0),
                        )?;
                    }
                    shared_prefetch(&mut domain_held, (&warns, &fails))
                }
                _ => Vec::new(),
            };
            for (at, (mut call, searched)) in
                std::mem::take(&mut domain_held).into_iter().enumerate()
            {
                call.batch_others = others.get(at).copied().unwrap_or_default();
                let done = without_records(outputs, |outputs| {
                    prefetch_call(
                        searched,
                        std::slice::from_ref(&searched_queries[call.query]),
                        domain.subject_source(),
                        subject_label,
                        outputs,
                        pool,
                        &call.ranges(query_records),
                        &call.reports(batches, searched_queries, scope_records, (None, None)),
                    )
                });
                match done {
                    Ok(Some((searched, done))) => domain_prefetched.push((call, searched, done)),
                    Ok(None) => {}
                    Err(error) => {
                        // The sections that NCBI formats before it (`phase_error`): with rounds
                        // those before it, each with no prefetch; with one round none, as NCBI's
                        // prefetch of the batch's domain results fails before any report.
                        let before = match one_round {
                            true => Vec::new(),
                            false => std::mem::take(&mut domain_prefetched),
                        };
                        return Err(phase_error(
                            error,
                            before,
                            (None, FailedCall::Section),
                            (run, Some(domain)),
                            scope_records,
                            outputs,
                        )?);
                    }
                }
            }
            continue;
        }
        // The share of the batch's one prefetch: its failure is the round's (`phase_error`):
        // the reader's errors of `call_share`'s asks (`common::database::database_error`), NCBI's
        // own of that prefetch after the batch's sections, or LOSAT's refusals.
        let (pass_call, pass, others) =
            match batch_pass(run, scope_records, &mut held, (xml, &outputs.formats)) {
                Ok(pass) => pass,
                Err(error) => {
                    return Err(phase_error(
                        error,
                        std::mem::take(&mut domain_prefetched),
                        (None, FailedCall::Round(batch_queries.start)),
                        (run, domain_reports.as_ref()),
                        scope_records,
                        outputs,
                    )?)
                }
            };
        // The results are made one query at a time, as each is prefetched, so that the calls that
        // are not prefetched yet are not held (`subject_results`): each query's `results`
        // results, in order, the first with the query's call and the others with a call of their
        // own (`DeltaCall::of`).
        let last = (held.len() * results).saturating_sub(1);
        let mut at = 0;
        for (held_at, (first_call, searched)) in std::mem::take(&mut held).into_iter().enumerate() {
            let (query_shared, round) = (first_call.shared.clone(), first_call.io.shared.clone());
            let mut first_call = Some(first_call);
            for (subject, searched) in subject_results(searched, results).enumerate() {
                // Where every format has failed alone, the call ends as each one's run alone
                // ended: no further result begins, whose prefetch would hand over no hit list, and
                // none is reported.
                outputs.end_if_all_failed()?;
                let call = match first_call.take() {
                    Some(call) => call,
                    None => {
                        let index = query_shared.query - batch_queries.start;
                        DeltaCall::of(
                            &query_shared,
                            &round,
                            round_formatted(index, subject),
                            (index > 0 || subject > 0, subject),
                        )
                    }
                };
                let record = std::slice::from_ref(&searched_queries[call.query]);
                // The first query's round-1 outcome, which its call's prefetch has made by now
                // (`round_outcome`), as the reports below read it.
                let first_has_alignments = prefetched
                    .first()
                    .filter(|(first, _, _)| first.query == batch_queries.start)
                    .and_then(|(first, _, _)| {
                        first
                            .io
                            .outcome
                            .lock()
                            .expect("the round's outcome")
                            .as_ref()
                            .map(|outcome| outcome.has_alignments)
                    });
                let mut reports = round_reports(
                    &[],
                    (call.formatted, apart),
                    &call.io,
                    batches,
                    call.query,
                    searched_queries,
                    round_one_scope(
                        scope_records,
                        (batches, one_round || alone, batch_queries.clone()),
                        first_has_alignments,
                    ),
                    Some(xml2_carries),
                    record_hits,
                );
                if at == pass_call {
                    reports.batch_pass = &pass;
                    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364 (one round)
                    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490 (rounds)
                    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698
                    // The one round's prefetch makes the handle of each Seq-align id of the batch in
                    // `CSeq_id::CompareOrdered` order before any load; queries read without
                    // `-parse_deflines` have local ids, which no packed handle shares. The rounds'
                    // prefetch follows the iterations' own uses of the ids, whose order LOSAT does
                    // not know (`ScopeWalk::bulk_made`).
                    reports.pass_made = one_round && !args.parse_deflines;
                }
                reports.batch_others = others[held_at];
                reports.delta_result = Some(super::DeltaResult {
                    batch_seq_aligns,
                    run_believed: &run_believed,
                    // The result's index among its query's results is the run's index of its call's
                    // subject 0.
                    first_subject: subject,
                    last: at == last,
                    title_loads: &title_loads,
                });
                // The library's records of the result (`FormatObserver::round_begin`), whose hit
                // list its prefetch hands over.
                if let Some(observer) = outputs.observer.as_deref_mut() {
                    observer.round_begin(call.query, 1, call.result);
                }
                let done = prefetch_call(
                    searched,
                    record,
                    call.call_source(),
                    subject_label,
                    outputs,
                    pool,
                    &call.ranges(query_records),
                    &reports,
                );
                match done {
                    Ok(Some((searched, done))) => prefetched.push((call, searched, done)),
                    Ok(None) => {}
                    Err(error) => {
                        return Err(phase_error(
                            error,
                            std::mem::take(&mut domain_prefetched),
                            (
                                prefetched.first().map(call_db_walk),
                                FailedCall::Round(call.query),
                            ),
                            (run, domain_reports.as_ref()),
                            scope_records,
                            outputs,
                        )?)
                    }
                }
                at += 1;
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-172
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-365
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
        // `CDeltaBlast::Run` has made the Seq-aligns of every query of the batch before the
        // application's one prefetch of them all: the loads follow all of the calls' reads.
        if let Some(database) = subject_source.database() {
            let loads = title_loads.lock().expect("the batch's loads");
            crate::algorithm::common::database::unsure_title_loads(database.seqdb(), &loads);
        }
    }
    let first_searched = prefetched
        .first()
        .and_then(|(_, searched, _)| delta_searched_context0(searched));
    let last_searched = prefetched
        .iter()
        .rev()
        .find_map(|(_, searched, _)| delta_searched_context0(searched));
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:409-418,492-496
    // When `-num_iterations != 1`, NCBI formats `-show_domain_hits` before `DoPsiBlastIterations`
    // writes round 1's archive (`-outfmt 11`); with one round, `WriteArchive` runs in place of
    // `PrintOneResultSet` (`deltablast_app.cpp:360-362`).
    // With one round, what the batch's prefetch of its domain results loads from `-db` before
    // every `-db` report of the batch (`PsiRoundIo::domain_loads`).
    let domain_loads = (one_round && domain_reports.is_some() && scope_next.is_some())
        .then(|| std::sync::Arc::new(section_db_loads(&domain_prefetched)));
    // The query of the result reported last, and whether it was a domain section
    // (`PsiRoundIo::follows_query`, `PsiRoundIo::follows_section`).
    let mut reported_query = None;
    if !one_round {
        // The batch's round 1 follows its sections, which NCBI formats before its prefetch.
        reported_query = report_sections_first(
            std::mem::take(&mut domain_prefetched),
            prefetched.first().map(call_db_walk),
            (run, domain_reports.as_ref(), scope_records),
            outputs,
        )?
        .map(|query| (query, true));
    }
    let mut domain_sections = domain_prefetched.into_iter().peekable();
    write_delta_batch_archive(
        args,
        plan,
        modes,
        batch_queries.clone(),
        (query_records, searched_queries),
        query_input,
        subject_source,
        &record_hits.listing,
        &prefetched,
        last_searched,
        outputs,
    )?;
    // The remaining reports in the order of `formatted`.
    let mut rounds = prefetched.into_iter().peekable();
    let mut outcomes = Vec::with_capacity(cdd_queries_out.len());
    loop {
        let domain_next = match (domain_sections.peek(), rounds.peek()) {
            (Some((section, _, _)), Some((round, _, _))) => section.formatted < round.formatted,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (None, None) => break,
        };
        if domain_next {
            let (call, searched, done) = domain_sections.next().expect("a domain section");
            reported_query = Some((call.query, true));
            let domain = domain_reports.as_ref().expect("the domain sections' calls");
            let next = rounds.peek();
            let db_walk = section_db_walk(&call, next.map(call_db_walk));
            let db_read = section_db_read(&call, next);
            let reported = without_records(outputs, |outputs| {
                report_call(
                    searched,
                    done,
                    std::slice::from_ref(&searched_queries[call.query]),
                    domain.subject_source(),
                    outputs,
                    pool,
                    &call.ranges(query_records),
                    &call.reports(batches, searched_queries, scope_records, (db_walk, db_read)),
                )
            });
            if let Err(error) = reported {
                return Err(domain_call_error(error, domain, outputs)?);
            }
            continue;
        }
        let (mut call, searched, done) = rounds.next().expect("a round's call");
        let before = reported_query.replace((call.query, false));
        call.io.follows_query = before.is_some_and(|(query, _)| query == call.query);
        call.io.follows_section = before == Some((call.query, true));
        call.io.domain_loads = domain_loads.clone();
        note_section_made(xml2_carries, before, call.query);
        let record = std::slice::from_ref(&searched_queries[call.query]);
        // The scope of the call's report, as at its prefetch (`round_one_scope`).
        let round_scope = round_one_scope(
            scope_records,
            (batches, one_round || alone, batch_queries.clone()),
            outcomes
                .first()
                .map(|outcome: &RoundOutcome| outcome.has_alignments),
        );
        // The batch's other results have begun too (`FormatObserver::round_result`).
        if let Some(observer) = outputs.observer.as_deref_mut() {
            observer.round_result(call.query, 1, call.result);
        }
        let reported = report_call(
            searched,
            done,
            record,
            call.call_source(),
            outputs,
            pool,
            &call.ranges(query_records),
            &round_reports(
                &[],
                (call.formatted, apart),
                &call.io,
                batches,
                call.query,
                searched_queries,
                round_scope,
                Some(xml2_carries),
                record_hits,
            ),
        );
        if let Err(error) = reported {
            return Err(round_call_error(
                error,
                args,
                1,
                &[],
                subject_source,
                outputs,
            )?);
        }
        let outcome = call.io.outcome.lock().expect("the round's outcome").take();
        // A query's first result is its round's outcome (`(*results)[0]` of its search); the
        // later results keep none (`round_outcome`).
        if call.query - batch_queries.start == outcomes.len() {
            outcomes.push(
                outcome
                    .map(|outcome| *outcome)
                    .expect("every round's search reaches its outcome hook"),
            );
        }
    }
    *calls += ids.len() * per_query;
    Ok(Some(DeltaBatch {
        round_ones: outcomes
            .into_iter()
            .zip(cdd_queries_out)
            .map(|(outcome, cdd_query)| RoundOne { outcome, cdd_query })
            .collect(),
        first_searched,
        last_searched,
    }))
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-329
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-156
/// deltablast's batch that stops the run at its PSSM engine (`QueryBatches::stop_set_up`, its
/// searched queries `span`), after its reader's messages, its search strategy request and NCBI's
/// posts of the bytes replaced in it: round 1 of its queries up to the failing one, as every
/// batch's (`search_delta_batch` with the stop). The caller returns the engine's error.
#[allow(clippy::too_many_arguments)]
fn search_stop_batch(
    run: &RoundsRun<'_>,
    delta: &super::DeltaRun,
    stop: crate::blastinput::query_batch::SetUpStop,
    span: std::ops::Range<usize>,
    files: &mut RoundFiles,
    carried_ascii: &mut Option<Vec<(&'static str, KarlinBlk)>>,
    calls: &mut usize,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let batches = run.batches;
    // The batch's scope (`run_queries`): its input records from the end of those searched.
    let scope_records = super::ScopeRecords {
        records: run.query_records,
        start: batches.input_done,
        end: run.query_input.ordinal(span.end - 1) + 1,
        skipped: &run.query_input.skipped,
        in_pssm: run.args.psi_search.as_deref(),
        dropped: Some(if run.plan.num_iterations != 1 {
            crate::blastinput::query_batch::DroppedRun::one(span.start)
        } else {
            batches.dropped_run(span.clone())
        }),
        next: Some(super::LaterMaker {
            batches,
            searched: run.searched_queries,
            last: span.end - 1,
        }),
    };
    let searched = search_delta_batch(
        run,
        delta,
        span,
        scope_records,
        files,
        carried_ascii,
        calls,
        outputs,
        Some(stop),
    )?;
    debug_assert!(searched.is_none(), "a stopping batch ends at its stop");
    Ok(())
}

/// The rounds of every searched batch's query on `pool`, with their PSSM files (`files`), then the
/// epilog (`epilog`).
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-205 (cited at
// `in_pssm::setup_messages`: a PSSM search of mode 2 or 3 sets the options to 1, so a later
// round of the query neither runs 2 or 3 nor warns again)
#[allow(clippy::too_many_arguments)]
fn run_queries(
    args: &ResolvedBlastpArgs,
    plan: &PsiRoundPlan,
    query_records: &[FastaRecord],
    searched_queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batches: &QueryBatches,
    subjects: &SubjectSet<'_>,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pool: &crate::utils::threading::SearchPool<'_>,
    epilog: bool,
    requests: Option<&crate::report::archive::requests::RunRequests<'_>>,
    files: &mut RoundFiles,
    stop: Option<crate::blastinput::query_batch::SetUpStop>,
    pssm_scope: &crate::algorithm::psiblast::pssm::PssmCheckScope,
) -> Result<()> {
    // psiblast `-phi_pattern` (item PS8b): round 1 is PHI-BLAST's search (`args`), the later
    // rounds search with the options of NCBI's second `SetOptions` (`phi_later_round`; its error
    // stops the run before round 1, `phi_second_set_options`).
    let phi_later = match args.phi_rounds.as_deref().map(|rounds| &rounds.later) {
        Some(Ok(later)) => Some(args.phi_later_round(later)),
        _ => None,
    };
    let later_args = phi_later.as_ref().unwrap_or(args);
    // deltablast: the first PSSM search of the run is the one that warns of a mode that PSSM
    // searches reset (`delta_hooks`); its batches are NCBI's (`read_deltablast_query_batches`).
    let delta = args.delta.as_deref();
    let modes = RoundModes::of(later_args, delta.is_some());
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:127-146
    // deltablast's `m_AncillaryData`: the Karlin-Altschul blocks that the ASCII PSSM of the first
    // query of a batch prints, taken from that PSSM where it is empty, set by each PSSM made from
    // a search's alignments, and emptied after each batch of a run with rounds only: a one-round
    // run prints a later batch's with the first batch's data (or those of the last PSSM that the
    // batch before saved).
    let mut carried_ascii: Option<Vec<(&'static str, KarlinBlk)>> = None;
    // LOSAT_X_PSIARCH: a call whose archives share the reads of its first format at rounds under
    // the rule (`BlastpArgs::archive_share`, `Checked`: after a format that cuts a copy of the
    // lists after the round's PSSM, or after the organism report) keeps the reads of its queries'
    // first lines of rounds, which decide at each boundary whether an archive's own run would make
    // the same PSSM (`archives_at_boundary`). Where it may not, the archive's refusal decides: one
    // that fails alone stops there (`api::run` runs it alone), one that fails the call fails it.
    let mut archive_reads = (args.archive_share == Some(ArchiveShare::Checked))
        .then(super::archive_reads::ArchiveReads::new);
    // The rounds searched so far, and those formatted (`m_QueriesFormatted`: each round's
    // `PrintOneResultSet`; not PHI-BLAST's round 1, `PrintPhiResult`).
    let mut calls = 0usize;
    let mut formatted = 0usize;
    // The result sets of the rounds so far (BLAST XML's `Iteration`s, `RoundOutcome::result_sets`).
    let mut result_sets = 0usize;
    // Each format's rounds apart from those counts (`BlastpReports::x_queries_apart`; `LineEnd`).
    let mut apart_rounds: Vec<isize> = Vec::new();
    // The XML2 and JSON documents of the run's formats, which every round's call continues: NCBI's
    // formatter holds a query's report across its rounds (`Xml2Carries`, with the report's kept
    // `Search`es, which the call that makes it makes: `held_report::HeldCarries`), and the `Hit`s
    // of the report held across the calls, which the next query's first result or the epilog makes
    // (`HeldCarries::take_held_hits`; `HitLoads::held_out`, `CallReads::held_in`): every call of
    // the run takes and hands them on, deltablast's results of round 1 too, and its domain
    // sections theirs in a carry of their own (`HeldOf::Domain`: their `Hit`s are the domain
    // database's, which join their query's `-db` report, before its `Hit`s).
    let xml2_carries = crate::algorithm::blastp::held_report::HeldCarries::default();
    // The `-subject` records with hits in the run's calls so far (`BlastpReports::record_hits`),
    // and the archive's listing of the records, made before the rounds' searches.
    let record_hits = super::RunRecords::of_run(
        subject_source.fasta_records(),
        super::RunRecords::archive_queries(args.app, query_records, batches),
        outputs,
    );
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506-515
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:288
    // Their start comes before the query loop (`PrintProlog`; deltablast's before its batch loop),
    // so before all that a query's rounds write (its batch's reader messages, its search strategy
    // request and NCBI's posts of the bytes replaced in it, PHI-BLAST's second `SetOptions`, a PSSM
    // query's files, an error of a round): no call writes it (`x_prolog`).
    start_round_documents(outputs, &xml2_carries)?;
    for (batch, &(input_start, first_query)) in batches.starts.iter().enumerate() {
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-447
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-174
        // A deltablast batch (several queries with one round, or `-num_iterations 0`): its prolog
        // and its reader's messages, then round 1 of every query of the batch, searched and
        // reported together (`search_delta_batch`); the later rounds are those of the batch's first
        // query (below). The first query's last PSSM of a one-round run comes after the batch's
        // reports (`batch_last`).
        let batch_queries = match delta {
            Some(_) => batches.searched_span(first_query),
            None => first_query..first_query + 1,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
        // (cited at `seq_range::cut_queries`: a record whose range starts past its end is
        // dropped from the batch after its reader added it to the scope)
        // NCBI's scope at each round's prefetch and reports (`BlastpReports::scope_records`): the
        // input records that NCBI's reader read for the query's batch (those that `-query_loc`
        // drops before the query included; each with its `Query_N` of the run,
        // `FastaRecord::local_id`), which every round of the query keeps; in outfmt 5, whose scope
        // `ResetScopeHistory` keeps, those of the batches before too (review 1 of X7-1, B6); with
        // `-in_pssm` the PSSM's query (`PsiSearch::query_scope`; a later round's PSSM has no ids
        // of its own).
        let input_end = batches
            .starts
            .get(batch + 1)
            .map_or(batches.input_done, |&(input, _)| input);
        let scope_records = super::ScopeRecords {
            records: query_records,
            start: input_start,
            end: input_end,
            skipped: &query_input.skipped,
            in_pssm: args.psi_search.as_deref(),
            // The queries of the batch's last report: the batch's trailing joined run
            // (`QueryBatches::dropped_run`; psiblast's batches are of one query); with rounds, the
            // first query's, whose later rounds (below) end a deltablast batch of several queries
            // where its round 1 has alignments (`search_delta_batch` names the run of the round
            // 1s, also where the later rounds join their report, `QueryBatches::rounds_join`).
            dropped: Some(if delta.is_some() && plan.num_iterations != 1 {
                crate::blastinput::query_batch::DroppedRun::one(batch_queries.start)
            } else {
                batches.dropped_run(batch_queries.clone())
            }),
            // The batch's last report, whose maker's batch (the first later query of another
            // Seq-id than the report's: the next batch, unless its first query joins the report)
            // a call asks where it hands that report on.
            next: Some(super::LaterMaker {
                batches,
                searched: searched_queries,
                last: batch_queries.end - 1,
            }),
        };
        let (round_ones, delta_first_searched, delta_last_searched) = match delta {
            Some(delta) => {
                outputs
                    .diagnostics
                    .write_all(&batches.warnings[first_query])?;
                // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:297
                // deltablast writes one search strategy request per query batch, before
                // `CDeltaBlast::Run`.
                if let (Some(strategy), Some(requests)) = (args.strategy.as_ref(), requests) {
                    requests.write(
                        strategy,
                        first_query,
                        &searched_queries[batch_queries.clone()],
                        query_input.placements.get(first_query),
                    )?;
                    super::write_request_posts(args, &mut *outputs.diagnostics)?;
                }
                if plan.num_iterations != 1 {
                    carried_ascii = None;
                }
                let run = RoundsRun {
                    args,
                    plan,
                    query_records,
                    searched_queries,
                    query_input,
                    batches,
                    subjects,
                    subject_source,
                    subject_label,
                    pool,
                    modes,
                    xml2_carries: &xml2_carries,
                    record_hits: &record_hits,
                    apart: &apart_rounds,
                    pssm_scope,
                };
                let before = calls;
                let done = search_delta_batch(
                    &run,
                    delta,
                    batch_queries.clone(),
                    scope_records,
                    files,
                    &mut carried_ascii,
                    &mut calls,
                    outputs,
                    None,
                )?
                .expect("a batch without a stop is searched whole");
                let added = calls - before;
                formatted += added;
                result_sets += added;
                (done.round_ones, done.first_searched, done.last_searched)
            }
            None => (Vec::new(), None, None),
        };
        let mut round_ones = round_ones.into_iter();
        let mut ran_later_round = false;
        // A one-round deltablast batch's last PSSM (`-save_pssm_after_last_round`, of its first
        // query's round 1): its messages, the PSSM and the ancillary data it was made with.
        let mut batch_last = None;
        for query in batch_queries.clone() {
            let records = std::slice::from_ref(&searched_queries[query]);
            let ordinal = query_input.ordinal(query);
            let record = &query_records[ordinal];
            let placement = query_input.placements.get(query);
            let query_input = match delta {
                Some(_) => delta_round_query_input(query_input, query, record),
                None => round_query_input(query_input, query, record),
            };
            let ranges = BlastpRanges {
                input_records: std::slice::from_ref(record),
                query_input: &query_input,
                subject_placements: &subjects.placements,
                subject_kept: seq_range::KeptSearched::none(),
                x_ordinal_base: ordinal,
                shared_batch: None,
                searched_base: query,
                split_search_spaces: None,
            };
            let mut state = IterationState::new(plan.num_iterations);
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:118-130
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:115-119
            // Every round of a FASTA query searches the query factory of its batch, which NCBI splits
            // as blastp's (`split_protein_batch`); a PSSM query's (`-in_pssm`) is never split.
            // Sizes that NCBI cannot convert stopped the first batch before any (`search_rounds`).
            // deltablast's rounds search the PSSM's query, never split.
            let split = args.psi_search.is_none()
                && delta.is_none()
                && crate::algorithm::blastp::protein_query_split::split_protein_batch(
                    &[records[0].seq().len()],
                    crate::algorithm::blastp::protein_query_split::protein_query_split_sizes(
                        10000,
                    )?,
                )
                .is_some();
            // The query as the round before searched it, from round 2 on (`RoundQuery`).
            let mut round_query: Option<RoundQuery> = None;
            // The PSSM that the next round searches (`pssm`, made after the round before); before
            // round 1 of `-in_pssm` the input PSSM (`args.psi_search`), whose files are `input_files`.
            let mut pssm: Option<QueryPssm> = None;
            // `kbp_psi[0]` and `kbp_gap_psi[0]` of the input PSSM's search, after a round 1 without
            // alignments (`in_pssm_files::InPssmRounds::written_back`).
            let mut searched_input = None;
            // PHI-BLAST's round 1's context 0 in the archive's options handle, which the later
            // rounds' archives read (`RoundOutcome::phi_handle`).
            let mut phi_handle = None;
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:337-340
            // The query's search strategy request, before its first round (also when round 1 fails
            // with a header file NCBI cannot read). Round 1's call notes the query's searched space
            // (`CallRequests`, which finds the request written) and writes NCBI's posts of the bytes
            // replaced in it after the reader's messages of the query's batch, before its report
            // (`CallRequests::take_posts`); the later rounds' calls find all three done. NCBI's
            // handle keeps the last round's space, which is round 1's: every round's effective
            // lengths read the same `kbp_gap_std` (blast_setup.c:766-768).
            if delta.is_none() {
                if let (Some(strategy), Some(requests)) = (args.strategy.as_ref(), requests) {
                    requests.write(strategy, query, records, placement)?;
                }
                if let Some(rounds) = args.phi_rounds.as_deref() {
                    phi_second_set_options(args, rounds, batch, &batches.warnings[query], outputs)?;
                }
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248
            // The input PSSM's files of round 1 (`SavePssmToFile`), made after the request: a
            // request that NCBI's stream throws in ends the run before them (NCBI BLAST+ 2.17.0,
            // probes u2.* of line WQA D48: no round file; `PsiSearch::writes_round_files`).
            let mut input_files = match &plan.input {
                Some(input) => Some(input.files(&plan.request)?),
                None => None,
            };
            // deltablast: round 1 was the batch's (`search_delta_batch`): its outcome, and the
            // query of its PSSM's Bioseq, that of the later PSSMs and of round 2
            // (`CddPssm::query`).
            let group_first = query == first_query;
            let (mut round_one, cdd_query) = match round_ones.next() {
                Some(RoundOne { outcome, cdd_query }) => (Some(outcome), Some(cdd_query)),
                None => (None, None),
            };
            // deltablast: round 1's ancillary data, whether round 1 had alignments, and the last
            // PSSM made for a round without alignments (`RoundOutcome::last`).
            let mut first_round_ancillary = None;
            let mut first_round_alignments = false;
            let mut last_candidate = None;
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:147-165
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast.cpp:126-142
            // A query that repeats an earlier record's ids (`RepeatQuery`; psiblast searches one
            // read within that record's letters) makes its next PSSMs of that record's whole
            // letters, the Bioseq that the scope finds for the id, whose columns past the query's
            // interval its search does not read (NCBI BLAST+ 2.17.0, probe 5 of line RG-KB item
            // 7d: `-num_iterations 2 -outfmt 5`, round 2's kappa is that of the earlier record's
            // PSSM).
            let scope_first = QueryScopes::repeat(batches.query_scopes.as_ref(), query)
                .map(|repeat| &query_records[repeat.first_input]);
            // The query's rounds run as lines (`RoundLine`, line RG item X7-2h PR 2, lead item b2p,
            // option B1): the first for every format; where a round's next PSSM reads other
            // letters in some formats' runs (`RoundOutcome::apart`), the later rounds of those
            // formats run after it as a line of their own, with their PSSM, the other formats
            // masked (`masked`, `LineMask`). `branch`: while such a line runs, what the first line
            // ended with (`LineEnd`).
            let mut branches: Vec<RoundLine> = Vec::new();
            let mut masked: Vec<usize> = Vec::new();
            let mut branch: Option<LineEnd> = None;
            let mut converged_noted = false;
            loop {
                while state.go() {
                    // A line whose formats have all failed alone searches no more.
                    if !masked.is_empty() && LineMask::none_live(outputs, &masked) {
                        break;
                    }
                    let round = state.number();
                    let mut outcome = match round_one.take() {
                        // deltablast's round 1, searched and reported with its batch.
                        Some(outcome) => outcome,
                        None => {
                            match (&pssm, input_files.as_mut()) {
                                // A line apart writes no PSSM file: the run's are its first line's.
                                (Some(_), _) if branch.is_some() => {}
                                (Some(current), _) => {
                                    write_round_pssm(args, files, current, outputs)?
                                }
                                (None, Some(input)) if round == 1 => {
                                    // NCBI's posts of the bytes replaced in the search strategy request
                                    // (written above, before round 1; the posts release it into the
                                    // report's stream where it is the stream of
                                    // `-export_search_strategy -`, `ostream::CoutStrategy`, after the
                                    // documents' start) come before those of the PSSM file that round 1
                                    // writes, and before a file that cannot be written, or NCBI's throw
                                    // in it, stops the run here.
                                    super::write_request_posts(args, &mut *outputs.diagnostics)?;
                                    write_file_posts(args, &input.posts, outputs)?;
                                    // NCBI's prolog comes before the rounds (`PrintProlog`), so before
                                    // a file that cannot be written, or NCBI's throw in it, stops the
                                    // run here.
                                    let object =
                                        plan.input.as_ref().and_then(|input| input.object());
                                    let written = files
                                        .write(
                                            input.asn_text(object),
                                            input.ascii.as_ref(),
                                            &mut RunDiagnostics::new(
                                                &mut *outputs.diagnostics,
                                                args.archive.as_ref(),
                                            ),
                                        )
                                        .and_then(|()| match input.thrown.take() {
                                            Some(thrown) => Err(thrown.into()),
                                            None => Ok(()),
                                        });
                                    if let Err(error) = written {
                                        if calls == 0 {
                                            write_unstarted_prologs(
                                                args,
                                                subject_source,
                                                subject_label,
                                                outputs,
                                            )?;
                                        }
                                        return Err(error);
                                    }
                                    // Only the ASCII PSSM is written again (after a round 1 without
                                    // alignments; the ASN.1 text is then made with the write-back).
                                    input.asn = None;
                                }
                                _ => {}
                            }
                            let mut round_args = pssm_round_args(
                                if round == 1 { args } else { later_args },
                                modes,
                                pssm.as_ref(),
                                &records[0],
                                split,
                                round,
                                calls,
                                &mut round_query,
                                cdd_query.as_ref(),
                                delta.and(placement).map(|_| record),
                            )?;
                            // deltablast writes its one batch strategy request before round 1 and
                            // notes the batch's searched space once after its rounds (`run_queries`).
                            if delta.is_some() {
                                round_args.strategy = None;
                                ran_later_round = true;
                            }
                            let mut io = round_io(
                                round_shared(
                                    args,
                                    plan,
                                    &state,
                                    group_first,
                                    cdd_query.as_ref().map(|query| Arc::from(query.seq())),
                                    first_round_ancillary.filter(|_| round >= 2),
                                ),
                                (false, false),
                                phi_handle.filter(|_| round > 1),
                            );
                            io.scope_letters = scope_first
                                .filter(|_| cdd_query.is_none())
                                .map(|first| first.seq().to_vec());
                            // A line apart holds no archive where the switch is on
                            // (`archives_at_boundary`).
                            io.archive_keys = archive_reads.is_some() && branch.is_none();
                            // The result before is the query's round before, but round 1 of the
                            // batch's last query before deltablast's round 2 in a batch of several,
                            // whose report round 2 joins where `QueryBatches::rounds_join`.
                            io.follows_query = round > 1
                                && !(delta.is_some()
                                    && round == 2
                                    && batch_queries.len() > 1
                                    && !batches.rounds_join(batch_queries.clone()));
                            // The reader's messages of the batch come with its first round
                            // (deltablast's before its domain search; PHI-BLAST's before NCBI's
                            // second `SetOptions`, `phi_second_set_options`).
                            let reader_warnings: &[Vec<u8>] =
                                if round == 1 && delta.is_none() && args.phi_rounds.is_none() {
                                    &batches.warnings[query..query + 1]
                                } else {
                                    &[]
                                };
                            // The formats of other lines write nothing of this call, and a line
                            // apart writes no diagnostics and no records of the library: they are
                            // the first line's run's.
                            let mask = LineMask::apply(outputs, &masked, branch.is_some());
                            // The library's records of the round (`FormatObserver::round_begin`):
                            // the call's hit list and HSP numbers are the round's.
                            if let Some(observer) = outputs.observer.as_deref_mut() {
                                observer.round_begin(query, round, 0);
                            }
                            #[cfg(test)]
                            if round > 1 {
                                pool.stop().note("later round");
                            }
                            let result = run_resolved_in_pool(
                                round_args,
                                records,
                                subject_source,
                                "",
                                subject_label,
                                outputs,
                                pool,
                                None,
                                &ranges,
                                &round_reports(
                                    reader_warnings,
                                    (result_sets, &apart_rounds),
                                    &io,
                                    batches,
                                    query,
                                    searched_queries,
                                    scope_records,
                                    Some(&xml2_carries),
                                    &record_hits,
                                ),
                                super::x_lookup_ahead::XAheadBlock::none(),
                            );
                            // What NCBI writes before the error of a failed call: a line apart's
                            // goes where its diagnostics do.
                            let ended = result.map_err(|error| {
                                let warnings = &batches.warnings[query];
                                round_call_error(
                                    error,
                                    args,
                                    round,
                                    warnings,
                                    subject_source,
                                    outputs,
                                )
                                .unwrap_or_else(|error| error)
                            });
                            mask.restore(outputs);
                            // A round that the caller stopped gives no outcome: neither the next
                            // round's PSSM nor a PSSM file is made of its results.
                            pool.stop().check()?;
                            if let Err(error) = ended {
                                // The formats of this line have all failed alone, in this call: the
                                // line ends; the other lines' formats go on.
                                if LineMask::line_ended(outputs, &error) {
                                    break;
                                }
                                return Err(error);
                            }
                            calls += 1;
                            if round > 1 || args.phi.is_none() {
                                formatted += 1;
                            }
                            let outcome = io
                                .outcome
                                .lock()
                                .expect("the round's outcome")
                                .take()
                                .map(|outcome| *outcome)
                                .expect("every round's search reaches its outcome hook");
                            result_sets += outcome.result_sets;
                            if round == 1 {
                                phi_handle = outcome.phi_handle;
                            }
                            outcome
                        }
                    };
                    // The run ends after a call whose formats have all failed alone, there or before
                    // (`formats_all_failed`): each format's run alone ended with its refusal, so no
                    // later round, PSSM file or query of theirs is made, and neither the posts of the
                    // next PSSM's reads (the call made it before its reports' checks) nor the
                    // converged line or the epilog are written (line RG item X7-2h, review RV2H-1 A3;
                    // PR 2's L2-ONEANSWER, where round 1's checks refuse every format of the call).
                    if super::formats_all_failed(&outputs.formats) {
                        return Ok(());
                    }
                    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:507-516
                    // deltablast's later rounds are the batch's first query's (`(*results)[0]`): the
                    // other queries of the batch end with round 1.
                    if !group_first {
                        break;
                    }
                    if round == 1 {
                        first_round_ancillary = outcome.ancillary;
                    }
                    if !outcome.has_alignments {
                        if round == 1 {
                            searched_input = outcome.searched;
                        }
                        break;
                    }
                    first_round_alignments |= round == 1;
                    let messages = outcome.read_messages(outputs.formats.len());
                    last_candidate = outcome.last;
                    state.advance(outcome.set);
                    // The archive that shares the search stops where its own run may differ: what it
                    // wrote of rounds 1 to `round` is its own run's, and it writes nothing more, of
                    // this query or the next (`FormatRefusal::FailsAlone`; the caller runs it alone,
                    // `api::alone`), or the call fails (`FailsCall`). The boundary after the
                    // last round is one where the PSSM made there is saved
                    // (`-save_pssm_after_last_round`): that PSSM's reads post the archive's messages
                    // after its last round (its error archive at the run's end).
                    if let (Some(reads), Some(keys)) =
                        (archive_reads.as_mut(), outcome.archive_keys.take())
                    {
                        archives_at_boundary(
                            reads,
                            &keys,
                            &outcome.apart,
                            state.go() || plan.save_last,
                            outputs,
                        )?;
                    }
                    if delta.is_some() && plan.num_iterations == 1 {
                        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:384-396
                        // One round: NCBI makes the last PSSM after the batch's reports.
                        if group_first {
                            batch_last = Some((messages, outcome.next, outcome.ancillary));
                        }
                    } else if state.go() || plan.save_last {
                        // The PSSM's warnings and the engine's error come here, after the round's report
                        // (no epilog); those of a line apart are not the first line's run's.
                        write_pssm_messages(outputs, &masked, branch.is_none(), &messages)?;
                        pssm = Some(
                            outcome
                                .next
                                .expect("the hook makes the PSSM where NCBI makes it")?,
                        );
                        // The formats whose runs read another next PSSM search the later rounds with
                        // it, as a line of their own after this one.
                        if state.go() {
                            for apart in outcome.apart {
                                // No format searches a PSSM whose formats have all stopped (the
                                // archives, above), nor meets its error.
                                if (apart.formats.iter())
                                    .all(|&at| outputs.formats[at].refusal.refused())
                                {
                                    continue;
                                }
                                masked.extend_from_slice(&apart.formats);
                                branches.push(RoundLine {
                                    formats: apart.formats,
                                    state: state.clone(),
                                    pssm: apart.next?,
                                    round_query: round_query.clone(),
                                    phi_handle,
                                    first_round_ancillary,
                                    first_round_alignments,
                                    last_candidate: apart.last,
                                    counts: [calls, formatted, result_sets],
                                    held: LineEnd::held_of(&xml2_carries),
                                });
                            }
                        }
                    }
                }
                // After a round without alignments NCBI writes the PSSM it searched last, after that
                // round's K/A write-back (psiblast_impl.cpp:150-168): an engine PSSM's own values (the
                // same bytes), or the input PSSM's after round 1 (`InPssmRounds::written_back`), whose
                // ASCII PSSM is round 1's (`m_AncillaryData` is still the input PSSM's).
                // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:507-510,569-577
                // deltablast with rounds saves no last PSSM after a round 1 without alignments; after a
                // later round without them it saves the PSSM of the alignments before with round 1's
                // ancillary data (`RoundOutcome::last`; from round 1's alignments that is the PSSM that
                // round searched). One round saves it after the batch (`batch_last`).
                // Its reads' warnings are lines of each format's run, a line apart's too, which saves
                // no file here; psiblast saves no such PSSM.
                let last_saved = match last_candidate {
                    Some((last, warnings)) if delta.is_some() && first_round_alignments => {
                        let messages = vec![warnings.bytes(); outputs.formats.len().max(1)];
                        write_pssm_messages(outputs, &masked, branch.is_none(), &messages)?;
                        Some(last)
                    }
                    _ => None,
                };
                if branch.is_some() || (!masked.is_empty() && LineMask::none_live(outputs, &masked))
                {
                    // A line apart saves no PSSM: the run's files are its first line's, whose run
                    // ended before its last PSSM where its formats have all failed alone.
                } else if plan.save_last && group_first && delta.is_some() {
                    if plan.num_iterations != 1 && first_round_alignments {
                        match (last_saved, &pssm) {
                            (Some(last), _) => {
                                write_round_pssm(args, files, &last?, outputs)?;
                            }
                            (None, Some(current)) => {
                                write_round_pssm(args, files, current, outputs)?
                            }
                            (None, None) => {}
                        }
                    }
                } else if plan.save_last && group_first {
                    match (&pssm, &plan.input, &input_files, searched_input) {
                        (Some(current), _, _, _) => {
                            write_round_pssm(args, files, current, outputs)?
                        }
                        (None, Some(input), Some(round_1), Some((ungapped, gapped))) => {
                            let (asn, posts, object) =
                                input.written_back(&plan.request, ungapped, gapped)?;
                            write_file_posts(args, &posts, outputs)?;
                            let asn = asn.as_deref().map(|bytes| AsnText {
                                bytes,
                                object: object
                                    .as_ref()
                                    .map(|(object, karlin)| (object, Some(*karlin))),
                                end: crate::report::ostream::DocumentEnd::Whole,
                            });
                            files.write(
                                asn,
                                round_1.ascii.as_ref(),
                                &mut RunDiagnostics::new(
                                    &mut *outputs.diagnostics,
                                    args.archive.as_ref(),
                                ),
                            )?;
                        }
                        _ => {}
                    }
                }
                if state.has_converged() {
                    // The first line's records (`LineMask`): a line apart's end notes nothing.
                    if let Some(observer) = (outputs.observer.as_deref_mut())
                        .filter(|_| !converged_noted && branch.is_none())
                    {
                        observer.rounds_converged(query);
                    }
                    converged_noted = true;
                    let mask = LineMask::apply(outputs, &masked, false);
                    let written = write_converged(outputs);
                    mask.restore(outputs);
                    written?;
                }
                // The line's end: the run goes on with the first line's counts and held reports, the
                // formats of a line apart with their line's counts (`LineEnd::end`), then the next
                // line.
                if let Some(end) = branch.take() {
                    [calls, formatted, result_sets] = end.end(
                        outputs,
                        &xml2_carries,
                        &masked,
                        [calls, formatted, result_sets],
                        &mut apart_rounds,
                    )?;
                }
                if branches.is_empty() {
                    break;
                }
                let line = branches.remove(0);
                branch = Some(LineEnd::of(
                    &xml2_carries,
                    [calls, formatted, result_sets],
                    line.held,
                ));
                masked = (0..outputs.formats.len())
                    .filter(|format| !line.formats.contains(format))
                    .collect();
                [calls, formatted, result_sets] = line.counts;
                state = line.state;
                pssm = Some(line.pssm);
                round_query = line.round_query;
                phi_handle = line.phi_handle;
                first_round_ancillary = line.first_round_ancillary;
                first_round_alignments = line.first_round_alignments;
                last_candidate = line.last_candidate;
            }
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:384-396
        // A one-round deltablast batch's last PSSM, from its first query's round 1 after the
        // batch's reports, with that round's ancillary data, which `m_AncillaryData` keeps.
        if delta.is_some() && plan.num_iterations == 1 && plan.save_last {
            let Some((messages, Some(last), ancillary)) = batch_last else {
                bail!(
                    "-save_pssm_after_last_round with one round where the first of the queries read together (up to 10000 letters) has no alignments (NCBI BLAST+ stops with an exception for a null pointer) is not supported by LOSAT's DELTABLAST"
                );
            };
            write_pssm_messages(outputs, &[], true, &messages)?;
            let last = last?;
            if let Some(ancillary) = ancillary {
                carried_ascii = Some(crate::algorithm::psiblast::pssm::ancillary_blocks(
                    &ancillary,
                ));
            }
            write_round_pssm(args, files, &last, outputs)?;
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:297,326,536
        // Update the shared options handle carried into the next batch's search strategy request:
        // when round 2+ ran on the batch's first query its search set `EffectiveSearchSpace` last;
        // otherwise round 1's last query left its space in the handle.
        if let (Some(_), Some(strategy)) = (delta, args.strategy.as_ref()) {
            let searched = if ran_later_round {
                delta_first_searched
            } else {
                delta_last_searched
            };
            strategy.note_searched(batch_queries.clone(), searched)?;
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513,533-559
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
        // The loop of FASTA queries resets the scope after each query; psiblast's PSSM query
        // (`-in_pssm`, `-in_msa`) is added outside it and never reset
        // (`report_write::scope_reset_after_batch`). The batch's end, after its last call has
        // handed on its loads: the one check of its dropped queries' Seq-ids against them, and
        // against the loads of deltablast's domain loader of `-show_domain_hits`
        // (`BlastpDatabase::refuse_dropped_loads`), whose reports NCBI makes after this, then the
        // scope's reset.
        if let Some(database) = subject_source
            .database()
            .filter(|_| super::report_write::scope_reset_after_batch(args))
        {
            let side = args.delta.as_deref().and_then(|delta| delta.scope_domain());
            if let Err(refusal) = database.refuse_dropped_loads(
                &args.dropped_queries,
                batches.searched_span(first_query),
                Vec::new,
                true,
                side.as_deref().map(|side| side.database()),
            ) {
                // The refusal of the XML2 and JSON reports alone (line RG item X7-2h). Formats
                // that have all failed alone end the call here, as each one's run alone ended
                // with its refusal here (`ReportOutputs::end_if_all_failed`).
                crate::report::query_bioseq::refuse_xml2_formats(&mut outputs.formats, refusal)?;
                outputs.end_if_all_failed()?;
            }
            database.reset_scope();
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-329
    // deltablast's batch that stops the run at its PSSM engine (`stop`, `QueryBatches::
    // stop_set_up`): its reader's messages, its search strategy request and NCBI's posts of the
    // bytes replaced in it, as every batch's (above), then its round 1 up to the failing query
    // (`search_stop_batch`; NCBI 2.17.0 probe `dtn.b2se` of fix round 1 of line RL4 item
    // deltablast-rpsdb-nomatrix-row, row `db.aff.dl.dtn.b2se.6`); `search_rounds` returns the
    // engine's error. Formats that have all failed alone end the call before it, as there.
    if let (Some(delta), Some(stop), Some(span)) = (delta, stop, batches.stop_batch.clone()) {
        if super::formats_all_failed(&outputs.formats) {
            return Ok(());
        }
        if let Some((warnings, _)) = batches.stop.as_ref() {
            outputs.diagnostics.write_all(warnings)?;
        }
        if let (Some(strategy), Some(requests)) = (args.strategy.as_ref(), requests) {
            requests.write(
                strategy,
                span.start,
                &searched_queries[span.clone()],
                query_input.placements.get(span.start),
            )?;
            super::write_request_posts(args, &mut *outputs.diagnostics)?;
        }
        let run = RoundsRun {
            args,
            plan,
            query_records,
            searched_queries,
            query_input,
            batches,
            subjects,
            subject_source,
            subject_label,
            pool,
            modes,
            xml2_carries: &xml2_carries,
            record_hits: &record_hits,
            apart: &apart_rounds,
            pssm_scope,
        };
        return search_stop_batch(
            &run,
            delta,
            stop,
            span,
            files,
            &mut carried_ascii,
            &mut calls,
            outputs,
        );
    }
    if epilog {
        // The `Hit`s of the report that the last call held, which the epilog makes.
        let held = xml2_carries.take_held_hits(crate::algorithm::blastp::held_report::HeldOf::Db);
        let domain_held =
            xml2_carries.take_held_hits(crate::algorithm::blastp::held_report::HeldOf::Domain);
        let ends = RoundEnds {
            rounds: formatted,
            result_sets,
            apart: &apart_rounds,
            xml2_carries: &xml2_carries,
            held: &held,
            domain_held: &domain_held,
            xml_fails_at_end: super::blastp_xml_failing_query(
                args,
                outputs,
                subject_source.database().is_some(),
                batches.query_scopes.as_ref(),
            )
            .is_some_and(|failure| failure.fails_at_end(batches.searched_done)),
        };
        write_round_epilogs(args, subject_source, subject_label, outputs, &ends)?;
        // Formats that have all failed alone, at their epilogs or before, end the call here: no
        // request, PSSM file, reader message or error of a batch that stops the run follows
        // (`search_rounds`), as each one's run alone ended with its refusal
        // (`ReportOutputs::end_if_all_failed`).
        outputs.end_if_all_failed()?;
    }
    Ok(())
}

/// A line of a query's rounds apart from its first (`run_queries`; line RG item X7-2h PR 2, lead
/// item b2p, option B1): the formats of a library call whose runs read another next PSSM than the
/// round's lead walk (`RoundOutcome::apart`) search the later rounds with it, after the first
/// line's rounds, as their command lines alone do; the line starts from the state of the round
/// that made its PSSM (its rounds, the query as that round searched it, round 1's data, the
/// call's counts `calls`, `formatted` and `result_sets`, and the held reports of the XML2 and JSON
/// documents, `LineEnd::held_of`). An archive that shares the search has no line apart: it stops
/// where the PSSM is made (`archives_at_boundary`; with `LOSAT_X_PSIARCH=0`, whose archive after
/// outfmt 18 is not checked, it goes on in the line).
struct RoundLine {
    formats: Vec<usize>,
    state: IterationState,
    pssm: QueryPssm,
    round_query: Option<RoundQuery>,
    phi_handle: Option<crate::report::archive::SearchedContext0>,
    first_round_ancillary: Option<PssmAncillary>,
    first_round_alignments: bool,
    last_candidate: Option<(
        Result<QueryPssm>,
        crate::algorithm::psiblast::pssm::PssmReadMessages,
    )>,
    counts: [usize; 3],
    held: [crate::report::db_subject::HeldCarry; 2],
}

/// The formats of a call that the running line of a query's rounds does not write
/// (`RoundLine`), each marked for the line's calls (`FormatRefusal::OtherLine`, which every writer
/// skips: each line's lead, the first format that it writes, decides who writes the queries'
/// warnings in it, `ReportOutputs::first_writes_query_warnings`), and for a line
/// apart its diagnostics, the receivers' notes of the lines that those hold too
/// (`LaterPosts::copied`: the line's go to its formats' receivers alone) and the library's records
/// of the call (its hit
/// list, `ReportOutputs::hits`, and the rounds, HSP numbers, places and statistics of
/// `ReportOutputs::observer`), which are the first line's run's, as the records of a call are
/// those of its first format's run (`api::run_collect`; the archive's own search, which runs
/// besides the one it shared, records none either): taken away by `apply`, given back by
/// `restore`. A line of every format takes nothing.
struct LineMask<'o> {
    saved: Vec<(usize, crate::api::local_blast::FormatRefusal)>,
    diagnostics: Option<&'o mut (dyn std::io::Write + Send)>,
    /// By receiver, its notes before a line apart; none without receivers.
    copied: Vec<Vec<std::ops::Range<usize>>>,
    records: Option<RecordsTaken<'o>>,
}

/// The library's records of a call that a line apart takes away (`LineMask`).
type RecordsTaken<'o> = (
    Option<&'o mut crate::api::local_blast::HitsSink<'o>>,
    Option<&'o mut (dyn crate::api::local_blast::FormatObserver + Send)>,
);

impl<'o> LineMask<'o> {
    /// Masks the formats `masked` of `outputs`, and with `apart` its diagnostics and the library's
    /// records.
    fn apply(outputs: &mut ReportOutputs<'o>, masked: &[usize], apart: bool) -> Self {
        use crate::api::local_blast::FormatRefusal;
        let saved = masked
            .iter()
            .filter_map(|&format| {
                let refusal = &mut outputs.formats[format].refusal;
                let other = FormatRefusal::OtherLine;
                (!refusal.refused()).then(|| (format, std::mem::replace(refusal, other)))
            })
            .collect();
        let diagnostics = apart.then(|| {
            let none: &'o mut (dyn std::io::Write + Send) = Box::leak(Box::new(std::io::sink()));
            std::mem::replace(&mut outputs.diagnostics, none)
        });
        let copied = (outputs.later_warnings.as_deref_mut().into_iter().flatten())
            .filter(|_| apart)
            .map(|receiver| std::mem::take(&mut receiver.copied))
            .collect();
        let records = apart.then(|| (outputs.hits.take(), outputs.observer.take()));
        Self {
            saved,
            diagnostics,
            copied,
            records,
        }
    }

    /// Gives `outputs` back what `apply` took.
    fn restore(self, outputs: &mut ReportOutputs<'o>) {
        for (format, refusal) in self.saved {
            outputs.formats[format].refusal = refusal;
        }
        if let Some(diagnostics) = self.diagnostics {
            outputs.diagnostics = diagnostics;
        }
        let receivers = outputs.later_warnings.as_deref_mut().into_iter().flatten();
        for (receiver, copied) in receivers.zip(self.copied) {
            receiver.copied = copied;
        }
        if let Some((hits, observer)) = self.records {
            outputs.hits = hits;
            outputs.observer = observer;
        }
    }

    /// Whether every format of `outputs` is masked (`masked`) or failed alone.
    fn none_live(outputs: &ReportOutputs<'_>, masked: &[usize]) -> bool {
        (outputs.formats.iter().enumerate())
            .all(|(format, output)| masked.contains(&format) || output.refusal.refused())
    }

    /// Whether `error`, with which a call of the running line ended, ends that line only, after
    /// `restore`: every format that the line writes has failed alone (`FormatsAllFailed`, to which
    /// a masked format is one that writes nothing), and one of another line has not. The line
    /// searches no more, as each of its formats' runs alone ended there.
    fn line_ended(outputs: &ReportOutputs<'_>, error: &anyhow::Error) -> bool {
        error.is::<crate::api::local_blast::FormatsAllFailed>()
            && !super::formats_all_failed(&outputs.formats)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
/// Writes what NCBI writes while it makes a PSSM of the running line of a query's rounds
/// (`messages`, by format, `RoundOutcome::read_messages`; the formats `masked` are of other
/// lines): lines of the runs that make that PSSM, so each format of the line that has not failed
/// writes its own where its reports write their standard error (`local_blast::later_receivers`):
/// to its receiver (`ReportOutputs::later_warnings`), and on the first line (`first_line`) the first
/// of them, not in a later search of the call, to the diagnostics, whose copy its receiver holds.
/// The BLAST archive, which saves what the diagnostics take, is in no later search with receivers
/// here (`ReportOutputs::search_apart`: outfmt 5 is beside 13 to 16 only, `BlastpApp::list_cut`).
fn write_pssm_messages(
    outputs: &mut ReportOutputs<'_>,
    masked: &[usize],
    first_line: bool,
    messages: &[Vec<u8>],
) -> std::io::Result<()> {
    if outputs.formats.is_empty() && first_line {
        return outputs.diagnostics.write_all(&messages[0]);
    }
    let later_search = outputs.later_search();
    let shared_posts = std::cell::Cell::new(false);
    let mut writes = first_line;
    for (index, format) in outputs.formats.iter().enumerate() {
        if masked.contains(&index) || format.refusal.refused() {
            continue;
        }
        let first = std::mem::take(&mut writes);
        let receivers =
            format.later_receivers(&mut outputs.later_warnings, index, later_search, first);
        if first || receivers.received() {
            receivers
                .stderr(
                    &mut *outputs.diagnostics,
                    (false, None),
                    &shared_posts,
                    None,
                )
                .0
                .write_all(&messages[index])?;
        }
    }
    Ok(())
}

/// What the first line of a query's rounds ended with while a line apart runs (`RoundLine`): its
/// counts (`calls`, `formatted`, `result_sets`), which the run goes on with, and the held reports
/// of the XML2 and JSON documents (`HeldCarries::take_held_hits`, of `-db` and of the domain
/// database), which the next call or the epilog makes.
struct LineEnd {
    counts: [usize; 3],
    held: [crate::report::db_subject::HeldCarry; 2],
}

impl LineEnd {
    const HELD: [crate::algorithm::blastp::held_report::HeldOf; 2] = [
        crate::algorithm::blastp::held_report::HeldOf::Db,
        crate::algorithm::blastp::held_report::HeldOf::Domain,
    ];

    /// The held reports that `carries` holds now, which a line apart starts from.
    fn held_of(
        carries: &crate::algorithm::blastp::held_report::HeldCarries,
    ) -> [crate::report::db_subject::HeldCarry; 2] {
        Self::HELD.map(|of| {
            let held = carries.take_held_hits(of);
            carries.put_held_hits(of, held.clone());
            held
        })
    }

    /// The end of the first line, with its `counts`, before a line apart that starts with the
    /// held reports `line_held` in `carries`.
    fn of(
        carries: &crate::algorithm::blastp::held_report::HeldCarries,
        counts: [usize; 3],
        line_held: [crate::report::db_subject::HeldCarry; 2],
    ) -> Self {
        let mut line_held = line_held.into_iter();
        let held = Self::HELD.map(|of| {
            let first = carries.take_held_hits(of);
            carries.put_held_hits(of, line_held.next().unwrap_or_default());
            first
        });
        Self { counts, held }
    }

    /// The end of a line apart with `counts`, whose formats are those of `outputs` not in
    /// `masked`: `carries` gets the first line's held reports back, and the run goes on with the
    /// first line's counts (returned), each format of the line with its own to the run's end, as
    /// its run alone does (`apart`, by the format's place: the rounds that its lines formatted more,
    /// or fewer, than the run's counts, which its BLAST XML `Iteration` numbers and end and its
    /// outfmt 7 count of the rounds read; every later round adds one to each count). An XML2 or
    /// JSON format of the line where either line holds a report fails as LOSAT's refusal
    /// (`FormatRefusal::check`): the run hands one held report from call to call
    /// (`HeldCarries::take_held_hits`), which the next call's walk loads.
    fn end(
        self,
        outputs: &mut ReportOutputs<'_>,
        carries: &crate::algorithm::blastp::held_report::HeldCarries,
        masked: &[usize],
        counts: [usize; 3],
        apart: &mut Vec<isize>,
    ) -> Result<[usize; 3]> {
        let rounds = |counts: [usize; 3], at: usize| counts[at] as isize;
        let more = rounds(counts, 2) - rounds(self.counts, 2);
        debug_assert!(
            (0..3).all(|at| rounds(counts, at) - rounds(self.counts, at) == more),
            "every later round adds one to each count"
        );
        let mut other_held = false;
        for (of, first) in Self::HELD.into_iter().zip(self.held) {
            let line = carries.take_held_hits(of);
            other_held |= !(line.hits.is_empty() && first.hits.is_empty());
            carries.put_held_hits(of, first);
        }
        if more == 0 && !other_held {
            return Ok(self.counts);
        }
        let formats = outputs.formats.len();
        for (format, output) in outputs.formats.iter_mut().enumerate() {
            if masked.contains(&format) || output.refusal.refused() {
                continue;
            }
            if more != 0 {
                apart.resize(formats, 0);
                apart[format] += more;
            }
            if other_held && crate::report::db_subject::FormatThrow::is_xml2(output.outfmt) {
                output.refusal.check(Err(anyhow::anyhow!(
                    "LOSAT's PSIBLAST: this format's run searches the query's later rounds with another PSSM than the call's first format (its run loads the subjects in other batches), and LOSAT keeps one held report of the XML2 and JSON documents per call, which this format writes after the query"
                )))?;
            }
        }
        Ok(self.counts)
    }
}

/// The boundary after a round of a query's first line, in a call whose archives share the search at
/// rounds (`LOSAT_X_PSIARCH`, `ArchiveShare::Checked`): the round's next PSSM is made of the reads
/// `keys` (`RoundOutcome::archive_keys`), which join the call's `reads`, and `apart` holds the PSSMs
/// of the formats whose runs read others (`RoundOutcome::apart`). Where the PSSM is `used` (another
/// round searches it, or it is saved), the archives that may not go on in the line stop
/// (`stop_archives`), before the messages and the files of its PSSM, which their own runs may not
/// post: every archive where the PSSM may differ from its own run's (`ArchiveReads::boundary`), and
/// each of `apart`, whose own run makes another. So no line apart holds a live archive, and the
/// first line's boundaries alone judge the call's.
fn archives_at_boundary(
    reads: &mut super::archive_reads::ArchiveReads,
    keys: &[super::archive_reads::ReadKeys],
    apart: &[crate::algorithm::psiblast::rounds::ApartPssm],
    used: bool,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let same = reads.boundary(keys);
    if !used {
        return Ok(());
    }
    stop_archives(outputs, |at| {
        !same || apart.iter().any(|apart| apart.formats.contains(&at))
    })
}

/// The query of one round of a psiblast query, as NCBI's search sets it up. NCBI keeps the
/// query's factory for all its rounds (`CPsiBlast` holds it; `SetPssm` changes the PSSM only), and
/// the factory keeps its local query data, so every round's setup works on the same sequence
/// block: the hard masks of a round (`BlastSetUp_MaskQuery`, not with `-soft_masking true`)
/// write X over the letters that the next round filters again, the lower-case mask is taken
/// out of the block by round 1's filtering (`seqloc_array[context]` set to NULL), and the unmasked
/// copy that the identities read is made again only by a round that masks letters. A query that
/// NCBI splits into chunks is the exception: its block is made again from the record in every
/// round (`RoundQuery::split`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/query_data.cpp:52-58
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:206-210
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1241-1249
/// (`s_GetFilteringLocationsForOneContext`)
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1375-1382
/// (`BlastSetUp_MaskQuery`)
#[derive(Clone)]
struct RoundQuery {
    /// The letters that the round filtered: the record's, with X where the rounds before
    /// masked them.
    letters: Vec<u8>,
    /// The round's query frame: its masks, its letters masked, and the letters that its
    /// identities read (`aa_seq_nomask`).
    frame: crate::algorithm::tblastx::translation::QueryFrame,
}

impl RoundQuery {
    /// Round 1's query: the record's letters, as the search encodes them
    /// (`blastp_query_frames`: `-seg`, `-lcase_masking`, `-soft_masking`).
    fn first(args: &ResolvedBlastpArgs, record: &FastaRecord) -> Self {
        let frame = super::blastp_query_frames(args, std::slice::from_ref(record))
            .pop()
            .and_then(|mut frames| frames.pop())
            .expect("one frame of one protein query");
        Self {
            letters: record.seq().to_vec(),
            frame,
        }
    }

    /// A later round's query of a query that NCBI splits into chunks, and the query of the
    /// round's set-up. NCBI's set-up of a split query frees its sequence block after the score
    /// block (`kbp_std`) is made, and the preliminary stage makes it again from the record after
    /// the chunks, for the traceback: so every round searches round 1's query (the record's
    /// letters, filtered with the lower-case mask), and the set-up of a later round reads the
    /// block that the round before made again, filtered again (`next`) — not the rounds before
    /// it, as a query that NCBI does not split carries them (Q4b).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:249-256
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:292-301
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:206-219 (a freed
    /// block is set up again from the query's Seq-loc: `SafeSetupQueries`, with the lower-case
    /// mask of the query vector)
    fn split(
        args: &ResolvedBlastpArgs,
        record: &FastaRecord,
    ) -> (Self, crate::algorithm::tblastx::translation::QueryFrame) {
        let first = Self::first(args, record);
        let setup = first.next(args).frame;
        (first, setup)
    }

    /// The next round's query: this round's letters with X over its masks (none with
    /// `-soft_masking true`), filtered by SEG again, without the lower-case mask. Its identities
    /// read its letters when it masks some, else what this round's read.
    fn next(&self, args: &ResolvedBlastpArgs) -> Self {
        let mut letters = self.letters.clone();
        if !args.soft_masking {
            for &(start, end) in &self.frame.seg_masks {
                letters[start..end].fill(b'X');
            }
        }
        let seg = args.seg.params();
        let mut frame = if args.soft_masking {
            crate::algorithm::blastp::encoding::encode_protein_query_frame_soft_masked(
                &letters,
                seg.as_ref(),
                false,
            )
        } else {
            crate::algorithm::blastp::encoding::encode_protein_query_frame_with_seg(
                &letters,
                seg.as_ref(),
            )
        };
        if frame.aa_seq_nomask.is_none() {
            frame.aa_seq_nomask = self.frame.aa_seq_nomask.clone();
        }
        Self { letters, frame }
    }
}

/// The query frames of a later round's search (`PsiSearch::round_query`, set by `run_queries`).
#[cold]
#[inline(never)]
pub(super) fn round_query_frames(
    args: &ResolvedBlastpArgs,
) -> Vec<Vec<crate::algorithm::tblastx::translation::QueryFrame>> {
    let frame = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.round_query.clone())
        .expect("a later round's query");
    vec![vec![frame]]
}

/// Whether the search read other letters than its query record's: a later round of psiblast
/// (`RoundQuery`), whose HSPs the reports count again on the record's letters
/// (`recount_shown_identities`).
pub(super) fn searched_other_letters(args: &ResolvedBlastpArgs) -> bool {
    args.psi_search
        .as_deref()
        .is_some_and(|psi| psi.round_query.is_some())
}

/// The query contexts that the reports of a later round read: the search's, with the record's
/// letters as the unmasked copy. NCBI's formatters read the query from the scope (the record's
/// Bioseq): the rows and identities of the pairwise report, and the tabular fields, which count
/// the identities again from the rows. The round's own unmasked copy, made of the letters that the
/// rounds before masked (`RoundQuery`), is read only by the engine's identity count
/// (`num_ident`), by which NCBI reads the subject for `nident` alone
/// (`TabularSpec::opens_counts`). Before round 2 (and in every
/// other search) the contexts are the search's.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:985-1007
pub(super) fn report_contexts<'a>(
    args: &ResolvedBlastpArgs,
    contexts: &'a [QueryContext],
    query_records: &[FastaRecord],
) -> std::borrow::Cow<'a, [QueryContext]> {
    if !searched_other_letters(args) {
        return std::borrow::Cow::Borrowed(contexts);
    }
    later_round_report_contexts(contexts, query_records)
}

#[cold]
#[inline(never)]
fn later_round_report_contexts<'a>(
    contexts: &[QueryContext],
    query_records: &[FastaRecord],
) -> std::borrow::Cow<'a, [QueryContext]> {
    let mut contexts = contexts.to_vec();
    for context in &mut contexts {
        let record = &query_records[context.q_idx as usize];
        context.aa_seq_nomask = Some(
            crate::algorithm::blastp::encoding::encode_protein_sequence(record.seq())
                .aa_seq
                .into(),
        );
    }
    std::borrow::Cow::Owned(contexts)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:525-528
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:556-558
// NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1135-1145
/// The line `Search has CONVERGED!` between two `NcbiEndl`s, for every report that is not
/// structured (`HasStructuredOutputFormat`: BLAST XML, the Seq-annots, the XML2 and JSON documents
/// and SAM) and not the archive (psiblast's outfmt 0 to 4, 6, 7, 10, 18 and 20), on the report's
/// one stream: the application writes it after the query's rounds, outside the formatter's regions
/// (`Site::Report`: no `CBlastTabularInfo` lives there, so a failed write there is the
/// application's "BLAST failed to write output", exit 6), each `NcbiEndl` a line feed and a flush
/// (`ostream::ncbi_endl`). The next query's report starts in the format's region again
/// (`Site::of_format`). A format that failed alone gets none: its run alone ended with its refusal
/// (`FormatRefusal`; line RG item X7-2h, PR 2's L2-ONEANSWER).
fn write_converged(outputs: &mut ReportOutputs<'_>) -> Result<()> {
    use crate::blastinput::app::ReportFormat;
    use crate::report::ostream::{ncbi_endl, ReportWrite, Site};
    for format in outputs.formats.iter_mut() {
        // A format that failed alone, or one of another line of the rounds (`LineMask`).
        if format.refusal.refused() {
            continue;
        }
        let number = crate::blastinput::app::parse_formatting_string(format.outfmt)?.number;
        if !matches!(
            ReportFormat::from_number(number),
            None | Some(
                ReportFormat::Xml
                    | ReportFormat::AsnText
                    | ReportFormat::AsnBinary
                    | ReportFormat::Xml2
                    | ReportFormat::Json
                    | ReportFormat::Xml2S
                    | ReportFormat::JsonS
                    | ReportFormat::JsonSeqalign
                    | ReportFormat::Sam
                    | ReportFormat::ArchiveFormat
            )
        ) {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            writer.site(Site::Report)?;
            ncbi_endl(&mut writer)?;
            writer.write_all(b"Search has CONVERGED!")?;
            ncbi_endl(&mut writer)?;
            writer.site(Site::of_format(number))?;
            writer.flush()?;
        }
    }
    Ok(())
}

/// What the epilogs after the last round need of the rounds (`write_round_epilogs`).
struct RoundEnds<'a> {
    /// The rounds formatted (`m_QueriesFormatted`).
    rounds: usize,
    /// BLAST XML's result sets of the rounds (its `Iteration`s, `RoundOutcome::result_sets`).
    result_sets: usize,
    /// Each format's rounds apart from `rounds` and `result_sets` (`BlastpReports::x_queries_apart`).
    apart: &'a [isize],
    /// The XML2 and JSON documents of the run's formats, as the rounds' calls left them.
    xml2_carries: &'a crate::algorithm::blastp::held_report::HeldCarries,
    /// The `Hit`s of the report that the last call held, which the epilog makes.
    held: &'a crate::report::db_subject::HeldCarry,
    /// The domain database's `Hit`s of that report (deltablast's `-show_domain_hits`: its query's
    /// domain section), which the epilog makes before `held`.
    domain_held: &'a crate::report::db_subject::HeldCarry,
    /// Whether the held report of the XML2 and JSON documents fails at the end for a matrix name
    /// that NCBI's XML does not know (`XmlFailingQuery::fails_at_end`: no query of the run made
    /// the report fail before).
    xml_fails_at_end: bool,
}

/// What the epilog's walk gives the held report: its reads (`CallReads`), its loads, the
/// exception of the first `Hit` whose load throws, which fails the report there, and the records
/// of the queries that the epilog's scope finds for `Hit`s (`BlastpDatabase::check_held_in`, for
/// the writer, `held_report::KeptRecords`).
type EpilogLoads = (
    crate::report::db_subject::CallReads,
    crate::report::db_subject::HitLoads,
    Option<crate::ncbi_exception::NcbiException>,
    Vec<crate::algorithm::blastp::held_report::MadeRecord>,
);

/// The loads of the held report's `Hit`s of `held` in `database`'s walk at the rounds' epilog,
/// checked as a call's (`BlastpDatabase::check_held_in`, with `making` where the records that
/// the loads give are made: `-db`'s walk, `epilog_made_loads`), with the epilog's reads, the
/// exception of the first whose load throws and the made records (`EpilogLoads`): the one making
/// of the domain database's (deltablast's `-show_domain_hits`) and of `-db`'s. The `Hit`s whose
/// Seq-align id the epilog's scope finds as a query (`HeldMaking::arrival`) load nothing
/// (`CallReads::held_found`). `in_scope`: the epilog's scope is the last round's, which NCBI's
/// formatter keeps (`CallReads::epilog_in_scope`). `Hit`s that a result of the other database made
/// first (`HeldCarry::made_first`: the last domain section's of a batch of several queries with
/// rounds, whose report the first query's round 1 made) are not the epilog's report's: a load
/// that throws among them is refused there (`program`, the one that LOSAT's refusal names), as in
/// the walk of a later batch's first section (`BlastpDatabase::check_held_in`), and fails no
/// report.
fn epilog_held_loads(
    database: &super::database::BlastpDatabase,
    held: &crate::report::db_subject::HeldCarry,
    (making, in_scope): (Option<&super::database::HeldMaking<'_>>, bool),
    program: &str,
) -> Result<EpilogLoads> {
    let call = crate::report::db_subject::CallReads {
        held: true,
        epilog: true,
        epilog_in_scope: in_scope,
        held_in: held.hits.clone(),
        held_found: making
            .map(|making| making.arrival.keys().copied().collect())
            .unwrap_or_default(),
        ..Default::default()
    };
    // The epilog's loads go into no record: its walk's order is not kept.
    let (loads, _) = database.held_loads(
        (0, None, crate::report::db_subject::FormatAnswers::FIRST),
        0,
        (held.run, &call),
    );
    crate::utils::stop::check()?;
    let others_made = held.made_first.then_some(program);
    let records = database.check_held_in(&call.held_in, &loads, others_made, making)?;
    let failure = loads.held_failure().cloned();
    Ok((call, loads, failure, records))
}

/// `epilog_held_loads` of `-db`'s walk, with the `Hit`s whose Seq-align id the epilog's scope
/// finds as a query (`HeldMaking`, as a call's, `report_prep::held_made_records`;
/// `report_prep::epilog_finds`), in the last round's scope where `in_scope`.
fn epilog_made_loads(
    args: &ResolvedBlastpArgs,
    database: &super::database::BlastpDatabase,
    (held, in_scope): (&crate::report::db_subject::HeldCarry, bool),
) -> Result<EpilogLoads> {
    let arrival = super::report_prep::epilog_finds(args.psi_search.as_deref(), &held.hits);
    let making = super::database::HeldMaking { arrival: &arrival };
    epilog_held_loads(
        database,
        held,
        (Some(&making), in_scope),
        args.program_name(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2238 (cited at
// `tabular::write_tabular_without_queries`: outfmt 7's count of the result sets formatted)
/// The epilog of each report after the last round: outfmt 0's (also that of the query-anchored
/// reports 1 to 4), outfmt 7's `# BLAST processed R queries` (R the rounds formatted,
/// `m_QueriesFormatted`), BLAST XML's end after its `result_sets` `Iteration`s, the held report
/// and end of the XML2 and JSON documents (`write_xml2_round_end`; NCBI's error there for a matrix
/// name its XML does not know), nothing for outfmt 6, 8 to 12, 18 and 20; nothing, nor a post, for
/// a format that failed alone (`FormatRefusal`: its run alone ended with its refusal; line RG item
/// X7-2h, PR 2's L2-ONEANSWER).
fn write_round_epilogs(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    ends: &RoundEnds<'_>,
) -> Result<()> {
    let (num_sequences, total_letters) = subject_source.shown_totals();
    let pairwise_database = subject_source
        .database()
        .map(|database| super::with_domain_database(args, database.pairwise_database()));
    let taxdb_found = match subject_source.database() {
        Some(database) => database.taxdb_found(),
        None => args.subject_taxdb_found,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-562
    // The epilog makes the held report after the last query's `ResetScopeHistory`, where the loop
    // of queries drops them (`Xml2Run::query_dropped`, the run's XML2 and JSON documents' at the
    // epilog): its `Hit`s load their subjects in a new scope; psiblast's PSSM query stays in the
    // last round's scope, where the `Hit`s find what the rounds resolved. The first whose lookup
    // throws fails the report (`Xml2Document::fail_held`). The first format, where it is one of
    // these documents, writes the texts of those loads there (`BlastpDatabase::held_arrival`, as
    // `report_prep` models a call's).
    let epilog_run = || {
        super::report_write::blastp_xml2_run(
            args,
            subject_source.database().is_some(),
            subject_source.fasta_records(),
            super::report_write::epilog_query(args),
        )
    };
    let in_scope =
        super::report_write::epilog_scope_kept(args, subject_source.database().is_some());
    let first_xml2 = outputs
        .formats
        .first()
        .is_some_and(|format| crate::report::db_subject::FormatThrow::is_xml2(format.outfmt));
    // The domain section's `Hit`s of the report come first, in the domain database's walk; one
    // that throws fails the report there, and none of its `-db` `Hit`s loads. LOSAT writes nothing
    // of their loads here: a domain database whose loads write texts is refused
    // (`refuse_held_xml2_reports`), and with a short `taxdb.btd`, whose one warning is no such
    // text, the run may lack that warning. Those of a report made before (`HeldCarry::made_first`)
    // fail none (`epilog_held_loads`).
    let make_held = || -> Result<_> {
        let domain_failure = match args.delta.as_deref().and_then(super::DeltaRun::opened_side) {
            Some(side) if !ends.domain_held.hits.is_empty() => {
                let held = ends.domain_held;
                epilog_held_loads(side.database(), held, (None, in_scope), args.program_name())?.2
            }
            _ => None,
        };
        Ok(match subject_source.database() {
            _ if domain_failure.is_some() => (domain_failure, None, None, Vec::new()),
            Some(database) if !ends.held.hits.is_empty() => {
                let (call, loads, failure, records) =
                    epilog_made_loads(args, database, (ends.held, in_scope))?;
                let made = loads.made().first().cloned();
                let arrival = match made.as_ref().filter(|_| first_xml2) {
                    Some(made) => {
                        let hits: Vec<crate::report::db_subject::HeldHit> = made
                            .hits
                            .iter()
                            .filter_map(|key| match *key {
                                crate::report::db_subject::HeldKey::Carried(place) => {
                                    call.held_in.get(place).cloned()
                                }
                                crate::report::db_subject::HeldKey::Key(_) => None,
                            })
                            .collect();
                        Some(database.held_arrival(made, &hits, &call.held_found)?)
                    }
                    None => None,
                };
                (failure, arrival, made, records)
            }
            _ => (None, None, None, Vec::new()),
        })
    };
    // Only the XML2 and JSON formats that have not failed alone make the held report, and LOSAT's
    // refusal of its loads is theirs alone (line RG item X7-2h, review RV2H-1 A3).
    let xml2_live = outputs.formats.iter().any(|format| {
        !format.refusal.refused() && crate::report::db_subject::FormatThrow::is_xml2(format.outfmt)
    });
    let made = match xml2_live {
        true => make_held(),
        false => Ok(Default::default()),
    };
    let (held_failure, held_arrival, held_made, made_records) = match made {
        Ok(made) => made,
        Err(refusal) => {
            crate::report::query_bioseq::refuse_xml2_formats(&mut outputs.formats, refusal)?;
            Default::default()
        }
    };
    // The archive writes no epilog: what the epilogs of the other formats post (outfmt 7's warning
    // of its formatter) is not among its messages, as in the formats' loop of a round.
    let _formats = args.archive.as_ref().map(|handle| {
        handle.set_muted(true);
        handle.formats()
    });
    // What a format's epilog posts goes to its standard error, which also goes to the caller's
    // receiver of the format (`local_blast::later_receivers`), as in the formats' loop of a round:
    // the first written format's is copied there from the diagnostics.
    let later_search = outputs.later_search();
    let first_written = outputs.lead();
    for (format_index, format) in outputs.formats.iter_mut().enumerate() {
        // A format that failed alone writes nothing more (`FormatRefusal`).
        if format.refusal.refused() {
            continue;
        }
        let shared_posts = std::cell::Cell::new(false);
        let (mut stderr, ..) = format
            .later_receivers(
                &mut outputs.later_warnings,
                format_index,
                later_search,
                first_written == Some(format_index),
            )
            .stderr(
                &mut *outputs.diagnostics,
                (super::blastp_is_archive(format.outfmt), None),
                &shared_posts,
                args.archive.as_ref(),
            );
        // The format's counts: the run's, with its rounds apart.
        let apart = ends.apart.get(format_index).copied().unwrap_or(0);
        let rounds = ends.rounds.saturating_add_signed(apart);
        if let Some(spec) = super::super::tabular::custom_tabular_spec(format.outfmt, args.app) {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            super::super::tabular::write_tabular_round_epilog(
                spec,
                taxdb_found,
                args.app.ncbi_name(),
                &mut writer,
                &mut stderr,
                rounds,
            )?;
            writer.flush()?;
            continue;
        }
        match crate::blastinput::app::parse_formatting_string(format.outfmt)?.number {
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2237-2238
            // The formats below the tabular ones end with the pairwise footer; the tabular ones and
            // those after them write no footer.
            0..=4 => {}
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2242-2246
            // BLAST XML's end, after the rounds' `Iteration`s (`BlastXmlWriter::finish`).
            5 => {
                let mut bytes = Vec::new();
                crate::report::blast_xml::StructuredXml::finish(
                    &mut crate::report::blast_xml::BlastXmlWriter::new(
                        ends.result_sets.saturating_add_signed(apart),
                    ),
                    &mut bytes,
                )?;
                let mut writer = format.sink.open()?;
                writer.write_all(&bytes)?;
                writer.flush()?;
                continue;
            }
            7 => {
                // The default outfmt 7 (`write_blastp_tabular_hit_lists`' epilog).
                let mut writer = format.sink.open()?;
                writeln!(writer, "# BLAST processed {rounds} queries")?;
                writer.flush()?;
                continue;
            }
            number @ 13..=16 => {
                let kind = crate::blastinput::app::ReportFormat::from_number(number)
                    .and_then(crate::report::blast_xml2::Xml2Kind::of)
                    .expect("outfmt 13 to 16 are the XML2 and JSON documents");
                // The held report: the `Search`es that the rounds kept (`HeldCarries::take_kept`),
                // made here, or its bytes, which the carry holds.
                let carry = ends.xml2_carries.xml2.take(format_index);
                let kept = ends.xml2_carries.take_kept(format_index);
                let ended = if ends.xml_fails_at_end {
                    Err(crate::report::blast_xml::matrix::unsupported_score_matrix())
                } else {
                    super::report_write::write_xml2_round_end(
                        args,
                        (kind, epilog_run()),
                        (carry, kept, held_made.as_ref(), &made_records),
                        (
                            held_failure.as_ref(),
                            held_arrival.as_ref().filter(|_| format_index == 0),
                        ),
                        format,
                        &mut stderr,
                    )
                };
                format.refusal.check(ended)?;
                continue;
            }
            _ => continue,
        }
        let report = crate::report::BlastpPairwiseReport {
            version: crate::wording::REPORT_VERSION.to_string(),
            database_name: blastp_database_name(args, subject_label),
            database_num_sequences: num_sequences,
            database_total_letters: total_letters,
            matrix_name: Some(args.matrix_bytes.clone()),
            gap_open: args.scoring.gap_open,
            gap_extend: args.scoring.gap_extend,
            word_threshold: args.threshold,
            window_size: args.window_size,
            gapped_karlin: crate::stats::lookup_protein_params(&args.scoring),
            gumbel: None,
            gapped: true,
            show_linked_set_size: false,
            num_descriptions: args.num_descriptions,
            num_alignments: args.num_alignments,
            ancillary: None,
        };
        let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
        crate::report::pairwise::psiblast_round::write_psiblast_epilog(
            &mut writer,
            &report,
            pairwise_database.as_ref(),
            args.html.is_some(),
        )?;
    }
    Ok(())
}

/// A Karlin-Altschul block of the PSSM engine (`core::psi`).
fn engine_block(params: &KarlinParams) -> KarlinBlk {
    KarlinBlk {
        lambda: params.lambda,
        k: params.k,
        h: params.h,
    }
}

/// The outcome of one round's search (`PsiRoundIo::outcome`), from the round's hit list of its
/// one query before the formatter's cut (`psiblast_pssms`' Seq-aligns): whether it has
/// alignments and its inclusion set. Returns, when the previous round's set is not empty,
/// whether each subject of the round (by subject index, a database's by rank) is in it, for the
/// two-part description table (`psiblast_round::ReportRound`, `FoundBefore`); and where NCBI
/// makes one the next round's PSSM, the Seq-aligns from which the call makes it after the round's
/// reports (`PssmMaking::make`, `RoundOutcome::next`; an error of the engine is kept for after the
/// round's report).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:529-566
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:158
// The Seq-id of a subject is its key (`rounds::SetKey`, `SubjectKeys`), compared as NCBI's
// handles are, in the sets and in the count of the PSSM's rows; following Seq-aligns whose ids
// `Match` share a row (`pssm::input_msa`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:483-509 (cited at
// `core::psi::PsiScoreBlk::set_ungapped_statistical_params`: the round's PSI blocks)
/// Whether the PSSM takes a Seq-align of the e-value `e_value` (`GetLowestEvalue` of its scores,
/// below `-inclusion_ethresh`, `x_ExtractAlignmentData`): the round's inclusion set and the
/// subjects whose letters the PSSM reads (`ListedTitles::pssm_reads`).
pub(super) fn included(e_value: f64, inclusion_ethresh: f64) -> bool {
    seqalign_pssm_evalue(e_value) < inclusion_ethresh
}

#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub(super) fn round_outcome(
    args: &ResolvedBlastpArgs,
    io: &PsiRoundIo,
    hit_lists: &[Option<BlastpHitList>],
    ranges: &BlastpRanges<'_>,
    contexts: &[QueryContext],
    gapped: &KarlinParams,
    keys: SubjectKeys<'_>,
    phi: Option<&super::phi_hooks::PhiCall>,
) -> Result<(Option<FoundBefore>, Option<NextPssm>)> {
    // PHI-BLAST's round 1 (item PS8b): the round's outcome is its first occurrence's result.
    let hit_lists = super::phi_hooks::PhiCall::pssm_input(phi, hit_lists);
    let hsps: Vec<&crate::algorithm::blastp::hsp::BlastpHsp> = hit_lists
        .first()
        .and_then(Option::as_ref)
        .map(|hit_list| {
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            hit_list.hsplist_array[..count]
                .iter()
                .flat_map(|hsp_list| &hsp_list.hsps)
                .collect()
        })
        .unwrap_or_default();
    let has_alignments = !hsps.is_empty();
    let previous = io.state.previously_found();
    // The previous set passed the rows' check: a round follows only one that made the next PSSM.
    SetKey::check_handles(previous, args.app)?;
    let mut set = InclusionSet::new();
    let mut found = vec![
        false;
        match previous.is_empty() {
            true => 0,
            false => (hsps.iter().map(|hsp| hsp.s_idx as usize + 1).max()).unwrap_or(0),
        }
    ];
    // A subject's HSPs follow each other: one key for them.
    for of_subject in hsps.chunk_by(|a, b| a.s_idx == b.s_idx) {
        let included = (of_subject.iter()).any(|hsp| included(hsp.e_value, args.inclusion_ethresh));
        if !included && previous.is_empty() {
            continue;
        }
        let s_idx = of_subject[0].s_idx;
        let key = keys.key(s_idx);
        if !previous.is_empty() {
            found[s_idx as usize] = previous.contains(&key);
        }
        if included {
            set.insert(key);
        }
    }
    let found_before = (!previous.is_empty()).then_some(FoundBefore { found });
    // NCBI makes the next PSSM after `Advance` when another round follows (`itr`) or the last PSSM
    // is saved (`GetSaveLastPssm`), and after a round with alignments only.
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:466-580
    // A later subject's result of deltablast's round 1 of `-subject` makes none: the round's
    // results are one for each subject and its PSSM is made of the first's (`extra_result`).
    let goes_on = has_alignments && !io.extra_result && io.state.goes_after(&set);
    let makes_next = has_alignments && !io.extra_result && (goes_on || io.save_last);
    if makes_next {
        SetKey::check_handles(&set, args.app)?;
    }
    let ancillary = if makes_next || args.delta.is_some() {
        Some(round_ancillary(args, contexts, gapped)?)
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:569-577
    // deltablast's last saved PSSM after round 2 or later is made with round 1's ancillary data:
    // here where no round follows, and, where one follows, as the PSSM saved if that round has
    // no alignments (`RoundOutcome::last`).
    let q_shift = ranges.query_input.placements.offset(0);
    let next = makes_next.then(|| NextPssm {
        aligns: PssmSeqAligns::of(
            hsps.iter().map(|hsp| PssmAlignment::of_hsp(hsp, q_shift)),
            args.inclusion_ethresh,
        ),
        ancillary: match io.first_round_ancillary.as_deref().copied() {
            Some(first) if !goes_on => first,
            _ => ancillary.expect("ancillary computed when makes_next is true"),
        },
        last: io
            .first_round_ancillary
            .as_deref()
            .copied()
            .filter(|_| goes_on && io.save_last),
    });
    // The blocks of a PSSM round's search, which NCBI writes back into the PSSM it searched
    // (`in_pssm_files::InPssmRounds::written_back`).
    let searched = args.psi_search.as_deref().map(|psi| {
        let karlin = super::pssm_hooks::psi_karlin(psi, contexts, gapped);
        (engine_block(&karlin.ungapped), engine_block(&karlin.gapped))
    });
    // A later subject's result of round 1 of a subject set keeps none: its query's first result's
    // is the round's (`search_delta_batch`).
    if io.later_subject {
        return Ok((found_before, next));
    }
    *io.outcome.lock().expect("the round's outcome") = Some(Box::new(RoundOutcome {
        has_alignments,
        set,
        next: None,
        next_warnings: Default::default(),
        load_texts: Vec::new(),
        searched,
        result_sets: phi.map_or(1, super::phi_hooks::PhiCall::results),
        phi_handle: phi.and_then(|phi| super::phi_hooks::round_handle(phi, contexts)),
        ancillary: args
            .delta
            .is_some()
            .then(|| ancillary.expect("ancillary computed for deltablast")),
        last: None,
        apart: Vec::new(),
        archive_keys: None,
    }));
    Ok((found_before, next))
}

/// What the two-part description table of a round after one with an inclusion set reads of the
/// previous set (`round_outcome`).
pub(super) struct FoundBefore {
    /// Whether each subject (by subject index) is in the previous round's set.
    pub(super) found: Vec<bool>,
}

/// The keys of the subjects of a search's hit lists (`rounds::SetKey`, by subject index; a
/// database's subjects by rank): the inclusion sets of psiblast's rounds and the rows of its
/// PSSMs (`round_outcome`, `next_pssm`, `psiblast_pssms`).
#[derive(Clone, Copy)]
pub(super) struct SubjectKeys<'a> {
    /// The ordinal ids of a database's listed subjects with the database's OID of each
    /// (`None` for `-subject` records).
    pub(super) listed_ordinals: Option<(&'a [u32], crate::seqdb::OidMap<'a>)>,
    /// The parsed Seq-ids of a database's subjects by rank (empty without them).
    pub(super) parsed: &'a [Option<Arc<ParsedSubject>>],
    /// The `-subject` records whose Seq-align ids `-parse_deflines` read (`id_records`; empty
    /// without it).
    pub(super) records: &'a [FastaRecord],
    /// What the PSSM reads by those Seq-align ids where it is not the subject's own letters
    /// (`ListedTitles::pssm_reads`; empty without parsed Seq-ids).
    pub(super) reads: &'a super::database::PssmReads,
    /// The reads that another sequence holds after the query's report, by the walk of the throw
    /// answer whose PSSM this is (`ListedTitles::pssm_held`): `None` for the call's lead walk's
    /// (`PssmReads::held`), else an apart answer's (`RoundOutcome::apart`).
    pub(super) held: Option<&'a super::database::PssmHeld>,
    /// The query Bioseqs that NCBI's scope finds for the subjects' Seq-align ids, by the call's
    /// query (`report::query_bioseq::FoundShown`: a database's `ListedTitles::seen`, the
    /// `-subject` records' `ReportPrep::subject_seen`), whose letters the PSSM reads in the
    /// subjects' places (`letters`, line RG-XT item X7-2d), with whether LOSAT holds those
    /// letters as NCBI's Bioseq does (`FoundReads::Refused`: a PSSM query of iupacaa letters with
    /// one in lower case, `BioseqLetters::LowerCasePssm`). The keys of the inclusion sets read
    /// none of it (`FoundReads::Keys`).
    pub(super) found: FoundReads<'a>,
}

/// The records of `shown` whose ids are the keys of a search of `-subject` records
/// (`SubjectKeys::records`): all under `-parse_deflines`, none without it.
pub(super) fn id_records<'a>(
    args: &ResolvedBlastpArgs,
    shown: ShownSubjects<'a>,
) -> &'a [FastaRecord] {
    match shown {
        ShownSubjects::Listed { .. } => &[],
        _ if args.parse_deflines => shown.records(),
        _ => &[],
    }
}

/// What [`SubjectKeys::letters`] reads of the found queries ([`SubjectKeys::found`]).
#[derive(Clone, Copy)]
pub(super) enum FoundReads<'a> {
    /// The finds of the call's queries, whose letters the PSSM reads.
    Letters(crate::report::query_bioseq::FoundFrom<'a>),
    /// The finds of a call whose found Bioseqs' letters LOSAT does not hold as NCBI's: a PSSM
    /// read of one is refused.
    Refused(crate::report::query_bioseq::FoundFrom<'a>),
    /// No letters are read: the keys of the subjects alone (`report_prep::report_values`'s
    /// inclusion sets and PSSM rows).
    Keys,
}

impl<'a> FoundReads<'a> {
    /// The reads of the finds `found` of a call of `args`.
    pub(super) fn of(
        args: &ResolvedBlastpArgs,
        found: crate::report::query_bioseq::FoundFrom<'a>,
    ) -> Self {
        let lower_case_pssm = args.psi_search.as_deref().is_some_and(|psi| {
            matches!(
                psi.bioseq_letters,
                Some(crate::algorithm::pssm_search::BioseqLetters::LowerCasePssm(
                    _
                ))
            )
        });
        if lower_case_pssm {
            FoundReads::Refused(found)
        } else {
            FoundReads::Letters(found)
        }
    }
}

impl<'a> SubjectKeys<'a> {
    /// The letters that the PSSM of the call's query `query` reads by the Seq-align id of subject
    /// `s_idx` (`PssmReads`), in NCBIstdaa: its own are `shown_subjects`' (`None` for no
    /// sequence). A subject whose own letters are missing or empty (no database or `-subject`
    /// record has none) is LOSAT's internal error, not NCBI's warning (review 2 of line DBID
    /// pssmread, L2).
    /// The letters are borrowed where they are held already (a database's stored residues, the
    /// letters that the PSSM reads by an id), so that a long subject is not copied for each of
    /// its alignments.
    pub(super) fn letters<'s>(
        &self,
        shown_subjects: ShownSubjects<'s>,
        query: usize,
        s_idx: u32,
    ) -> Result<Option<Cow<'s, [u8]>>>
    where
        'a: 's,
    {
        if let Some(found) = self.found_letters(query, s_idx)? {
            return Ok(Some(Cow::Owned(found)));
        }
        self.reads.letters(self.held, query, s_idx, || {
            let letters = match shown_subjects.letters(s_idx as usize) {
                // A subject's letters are never a query's Bioseq letters; they would read as these.
                Some(ShownLetters::Ascii(letters) | ShownLetters::Bioseq(letters)) => {
                    Cow::Owned(ncbistdaa_letters(letters))
                }
                Some(ShownLetters::Stored(residues)) => Cow::Borrowed(residues),
                Some(ShownLetters::Coded(letters)) => letters.to_ncbistdaa(),
                None => Cow::Borrowed(&[][..]),
            };
            if letters.is_empty() {
                bail!("LOSAT internal error: subject {s_idx} of the PSSM has no letters");
            }
            Ok(letters)
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-447 (cited at
    // `psiblast::pssm::input_msa`)
    // The read is a `CSeqVector` of the Seq-align's subject range by its Seq-align id in the scope
    // that the round's reports left, which finds a query's Bioseq for the id before any data
    // loader is asked (`report::query_bioseq::FoundFrom::read_by_id`, as the reports find it): the
    // read then takes that query's letters, also where they are not the subject's, and loads
    // nothing of the subject (`database::PssmReads::after_reads`). Where they end before the range
    // does, the read throws and warns as for any other sequence (`input_msa`).
    /// The letters of the query whose Bioseq NCBI's scope finds for the Seq-align id of subject
    /// `s_idx` in the scope of the call's query `query` (`found`), in NCBIstdaa as the query's
    /// Bioseq holds them (`report::shown_bioseq::FoundBioseq::letters`: its record's letters in
    /// upper case); `None` where the scope finds no query for it. LOSAT refuses a read of a found
    /// query whose letters it does not hold as NCBI's Bioseq does (`FoundReads::Refused`, a find
    /// whose Bioseq it did not make).
    fn found_letters(&self, query: usize, s_idx: u32) -> Result<Option<Vec<u8>>> {
        let (found, letters) = match self.found {
            FoundReads::Letters(found) => (found, true),
            FoundReads::Refused(found) => (found, false),
            FoundReads::Keys => return Ok(None),
        };
        // The finds are numbered by the subjects' ordinal ids: a database's, or a `-subject`
        // record's index.
        let ordinal = match self.listed_ordinals {
            Some((ordinals, _)) => ordinals[s_idx as usize],
            None => s_idx,
        };
        match found.read_by_id(query, ordinal) {
            None => Ok(None),
            Some(_) if !letters => bail!(
                "a subject whose Seq-align id NCBI BLAST+'s scope finds as the PSSM query of -in_pssm, whose letters in lower case NCBI BLAST+'s PSSM reads as that query's Bioseq holds them, is not supported by LOSAT's PSIBLAST"
            ),
            Some(Some(bioseq)) if bioseq.letters().len() == bioseq.length() => {
                Ok(Some(ncbistdaa_letters(bioseq.letters())))
            }
            Some(_) => {
                bail!("LOSAT internal error: subject {s_idx} of the PSSM is found as a query whose letters LOSAT does not hold")
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:445-450
    /// NCBI's warning for each Seq-align whose letters the PSSM cannot read, by subject
    /// (`query_pssm`'s `unread`): the Seq-align id as a FASTA string, each with its subject. A
    /// database's subject is named by its parsed Seq-align id, else by its ordinal id
    /// `gnl|BL_ORD_ID|<oid>` (a load that throws, `PssmReads`, or a found query's letters that end
    /// before the range); a `-subject` record of `shown_subjects`, which fails only where NCBI's
    /// scope finds a query whose letters end before the range (`found_letters`, line RG-XT item
    /// X7-2d), by the id of its Seq-loc (`blast_engine::held_query_id`: the reader makes it as a
    /// query's, the best of the ids that `-parse_deflines` read, else `lcl|Subject_N`).
    pub(super) fn unread_warnings(
        &self,
        program: &str,
        unread: &[u32],
        shown_subjects: ShownSubjects<'_>,
        out: &mut crate::algorithm::psiblast::pssm::PssmReadMessages,
    ) {
        for &s_idx in unread {
            let id = match self.parsed.get(s_idx as usize).and_then(Option::as_deref) {
                Some(subject) => subject.alignment_fasta(),
                None => match (self.listed_ordinals, shown_subjects) {
                    (Some((ordinals, oids)), _) => {
                        format!("gnl|BL_ORD_ID|{}", oids.oid(ordinals[s_idx as usize]).get())
                            .into_bytes()
                    }
                    (None, ShownSubjects::Set(_) | ShownSubjects::Records(_)) => {
                        let Some(record) = shown_subjects.records().get(s_idx as usize) else {
                            continue;
                        };
                        let mut id = Vec::new();
                        crate::seqid::label::fasta(&super::held_query_id(record), &mut id);
                        id
                    }
                    (None, ShownSubjects::Listed { .. }) => continue,
                },
            };
            let mut text = b"Failed to retrieve sequence ".to_vec();
            text.extend_from_slice(&id);
            // A post of NCBI's main thread (`ncbi_exception::post_line`).
            let line = crate::ncbi_exception::post_line(
                crate::ncbi_exception::Severity::Warning,
                None,
                Some(program),
                &text,
            );
            out.push(s_idx, line);
        }
    }

    /// The key of the subject `s_idx`: a `-subject` record's under `-parse_deflines` is that of the
    /// id of its Seq-loc (`blast_engine::held_query_id`).
    pub(super) fn key(&self, s_idx: u32) -> SetKey {
        match self.listed_ordinals {
            None => match self.records.get(s_idx as usize) {
                Some(record) => SetKey::of_id(super::held_query_id(record).into_owned()),
                None => SetKey::Index(s_idx),
            },
            // Without parsed Seq-ids, the Seq-align id `gnl|BL_ORD_ID|<oid>` (`SetKey::Index`).
            Some((ordinals, oids)) => SetKey::of_database(
                (self.parsed.get(s_idx as usize))
                    .and_then(Option::as_deref)
                    .map(|subject| subject.alignment_id()),
                || oids.oid(ordinals[s_idx as usize]).get(),
            ),
        }
    }
}

/// The round's ancillary data (`CBlastAncillaryData` of its results): round 1's standard blocks,
/// or the PSSM's `kbp_psi` and `kbp_gap_psi` (and `kbp_gap`, which is `kbp_gap_psi`) after a PSSM
/// round.
fn round_ancillary(
    args: &ResolvedBlastpArgs,
    contexts: &[QueryContext],
    gapped: &KarlinParams,
) -> Result<PssmAncillary> {
    let standard_ungapped = engine_block(&contexts[0].karlin_params);
    let table_gapped = engine_block(gapped);
    let ancillary = match args.psi_search.as_deref() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:505-506
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:51-59
        // After PHI-BLAST's round 1 (item PS8b): the score block has only the standard blocks,
        // both the PHI-BLAST table's (`s_PHIScoreBlkFill`), and no PSI blocks, so the PSSM engine
        // keeps its own (`SetUngappedStatisticalParams`) and the ASCII PSSM prints two.
        None if args.phi.is_some() => {
            let phi = super::phi_hooks::phi_karlin(args).map_err(|_| {
                anyhow::anyhow!(
                    "LOSAT internal error: a PHI-BLAST round with alignments has no Karlin block"
                )
            })?;
            let block = KarlinBlk {
                lambda: phi.lambda,
                k: phi.k,
                h: phi.h,
            };
            PssmAncillary {
                ungapped: block,
                gapped: block,
                psi_ungapped: None,
                psi_gapped: None,
            }
        }
        None => PssmAncillary {
            ungapped: standard_ungapped,
            gapped: table_gapped,
            psi_ungapped: Some(standard_ungapped),
            psi_gapped: Some(table_gapped),
        },
        Some(psi) => {
            let karlin = super::pssm_hooks::psi_karlin(psi, contexts, gapped);
            let psi_gapped = engine_block(&karlin.gapped);
            PssmAncillary {
                ungapped: standard_ungapped,
                gapped: psi_gapped,
                psi_ungapped: Some(engine_block(&karlin.ungapped)),
                psi_gapped: Some(psi_gapped),
            }
        }
    };
    Ok(ancillary)
}

/// `ComputePssmForNextIteration` of the round's Seq-aligns `aligns` (`psiblast_pssms`' PSSM of the
/// FASTA query, its Seq-align id and title, which every round keeps; deltablast's letters are the
/// domains' PSSM's, `PsiRoundIo::pssm_letters`) with the ancillary data `ancillary`
/// (`round_ancillary`, `NextPssm`).
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:167-179
#[allow(clippy::too_many_arguments)]
fn next_pssm(
    args: &ResolvedBlastpArgs,
    io: &PsiRoundIo,
    aligns: &PssmSeqAligns,
    ranges: &BlastpRanges<'_>,
    shown_subjects: ShownSubjects<'_>,
    gapped: &KarlinParams,
    keys: SubjectKeys<'_>,
    ancillary: PssmAncillary,
    warnings: &mut crate::algorithm::psiblast::pssm::PssmReadMessages,
) -> Result<QueryPssm> {
    // The round's one query.
    let subject = |s_idx: u32| keys.letters(shown_subjects, 0, s_idx);
    let scoring = PssmScoring {
        matrix: args.scoring.matrix,
        matrix_name: &args.matrix_name,
        gap_open: args.scoring.gap_open,
        gap_extend: args.scoring.gap_extend,
    };
    let alignments = aligns.alignments();
    let ordinal = ranges.query_input.ordinal(0);
    let record = &ranges.input_records[ordinal];
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:148-158
    // The Seq-align's query id: a FASTA query's (`fasta_query_id`: `Query_<n>`, or the id that
    // `-parse_deflines` read), the PSSM query's own id with `-in_pssm` (a `local id` stays an
    // integer). The title is the query's (`s_GetQueryBioseq` gives the current PSSM's Bioseq, whose
    // title is the input PSSM's, `""` without one), and its letters the round-1 query's, O as X
    // (`encode_protein_sequence` in `query_pssm`).
    let id = match &io.query_id {
        Some(id) => (**id).clone(),
        None => crate::algorithm::psiblast::pssm::fasta_query_id(
            record,
            args.first_query_ordinal + ranges.x_ordinal_base + ordinal + 1,
        ),
    };
    let table_gapped = engine_block(gapped);
    let mut unread = Vec::new();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:240-261
    // The PSSM engine reads the query's whole Seq-data, also the letter past a Seq-inst `length`
    // that is one less than the letters (`PsiSearch::query_tail`).
    let query_letters = [
        record.seq(),
        args.psi_search
            .as_deref()
            .map_or(&[][..], |psi| psi.query_tail.as_slice()),
    ]
    .concat();
    let pssm = query_pssm(
        &io.request,
        scoring,
        table_gapped,
        args.inclusion_ethresh,
        PssmQueryRecord {
            letters: io
                .pssm_letters
                .as_deref()
                .or(io.scope_letters.as_deref())
                .unwrap_or(&query_letters),
            id: &id,
            title: record.title(),
        },
        &alignments,
        &subject,
        &|s_idx| keys.key(s_idx),
        ancillary,
        &mut unread,
        args.archive.is_some(),
        args.app,
    );
    keys.unread_warnings(args.app.ncbi_name(), &unread, shown_subjects, warnings);
    pssm
}

/// A round's next PSSM before the reads of its subjects are answered (`round_outcome`, made by
/// `PssmMaking::make`): the round's Seq-aligns, the ancillary data that the PSSM is made with
/// (`round_ancillary`, or deltablast's round 1's where no round follows), and, for deltablast's
/// last saved PSSM where another round follows, round 1's ancillary data (`RoundOutcome::last`).
pub(super) struct NextPssm {
    pub(super) aligns: PssmSeqAligns,
    pub(super) ancillary: PssmAncillary,
    pub(super) last: Option<PssmAncillary>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299 (cited at
// `report_prep::report_values`: a round's reports, then the PSSM for the next round)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:411-451 (cited at
// `algorithm::psiblast::pssm::input_msa`)
// NCBI makes a round's PSSM after the round's reports, and its reads of the subjects' letters by
// their Seq-align ids resolve in the scope that the reports left (`x_GetSubjectSequence`), so a
// read can give another sequence's letters (`ListedTitles::pssm_holds`, the call's walk of the
// loads, `report::db_subject::HitLoads::read_after`). LOSAT makes the PSSMs where the walk has
// answered those reads, before any report is written.
/// What a call needs to make its PSSMs once its walk of the loads answered their reads
/// (`make`): `-out_pssm`'s Seq-aligns by query (`files`, `psiblast_pssm_aligns`; `None` where the
/// call makes no files),
/// the round's next PSSM before its reads (`next`, `round_outcome`; `None` where it makes none),
/// the subjects' letters and keys (`SubjectKeys` without the reads, which `make` takes), and
/// whether the call makes a PSSM (`made`: `-out_pssm`'s, also one that stopped, or the round's
/// next one).
/// Made by `report_prep::report_values` from the Seq-aligns before the formatter's cut; dropped
/// with the call's values once the PSSMs are made.
pub(super) struct PssmMaking<'a> {
    pub(super) files: Option<Vec<Option<PssmSeqAligns>>>,
    pub(super) next: Option<NextPssm>,
    pub(super) shown_subjects: ShownSubjects<'a>,
    pub(super) listed_ordinals: Option<&'a [u32]>,
    pub(super) parsed: &'a [Option<Arc<ParsedSubject>>],
    pub(super) made: bool,
}

impl PssmMaking<'_> {
    /// Makes the call's PSSMs with what their reads give (`reads`, after
    /// `ListedTitles::pssm_holds`, and `found`, the query Bioseqs that NCBI's scope finds for the
    /// subjects, `SubjectKeys::found`): `-out_pssm`'s into `files` (`psiblast_pssms`, whose stop is
    /// the call's error; not where it holds those made before a PSSM's stop,
    /// `BlastpReports::stopped_pssms`; `passes` whether NCBI's run passes a query's report,
    /// `HitLoads::passes`), and the round's next PSSM into its outcome
    /// (`RoundOutcome::next`, with its read warnings, `next_warnings`, and for a call whose archive
    /// shares the search, `PsiRoundIo::archive_keys`, the reads that make it, `archive_reads`), of
    /// the round `io`, with the search's `contexts`, `gapped` Karlin-Altschul parameters and `database` (whose OIDs the
    /// listed subjects have).
    pub(super) fn make(
        &self,
        args: &ResolvedBlastpArgs,
        (contexts, gapped, database): (
            &[QueryContext],
            &KarlinParams,
            Option<&super::database::BlastpDatabase>,
        ),
        ranges: &BlastpRanges<'_>,
        io: Option<&PsiRoundIo>,
        (reads, found, passes): (
            &super::database::PssmReads,
            crate::report::query_bioseq::FoundFrom<'_>,
            &dyn Fn(usize) -> bool,
        ),
        files: &mut Option<crate::algorithm::psiblast::pssm::PssmFiles>,
    ) -> Result<()> {
        let keys = self.keys(args, database, reads, None, FoundReads::of(args, found));
        if let (Some(aligns), Some(request), None) = (&self.files, &args.psi_pssm, &files) {
            *files = Some(super::psiblast_pssms(
                args,
                request,
                aligns,
                ranges,
                self.shown_subjects,
                contexts,
                gapped,
                (keys, passes),
            )?);
        }
        if let Some(io) = io {
            if let Some(made) = self.next_of(args, gapped, ranges, io, keys) {
                if let Some(outcome) = io.outcome.lock().expect("the round's outcome").as_mut() {
                    outcome.next = Some(made.next);
                    outcome.next_warnings = made.next_warnings;
                    outcome.last = made.last;
                    outcome.archive_keys = (self.next.as_ref())
                        .filter(|_| io.archive_keys)
                        .map(|next| self.archive_reads(args, next, database, keys));
                }
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
    /// What NCBI writes while it makes the PSSMs of `-out_pssm` (`files`; none without them) in
    /// the run of a throw answer whose reads give what `reads`, `held` and `found` say (`make`'s
    /// and `make_apart`'s): by query whose report that run passes (`passes`), the warnings of the
    /// reads with the texts `texts` of its loads (`report_prep::PssmLoadTexts`). The files hold
    /// the lead walk's alone (`PssmFiles::add_read_warnings`).
    pub(super) fn file_messages(
        &self,
        args: &ResolvedBlastpArgs,
        database: Option<&super::database::BlastpDatabase>,
        (reads, held, found): (
            &super::database::PssmReads,
            Option<&super::database::PssmHeld>,
            crate::report::query_bioseq::FoundFrom<'_>,
        ),
        passes: &dyn Fn(usize) -> bool,
        texts: &[(usize, Vec<(u32, Vec<u8>)>)],
    ) -> Result<Vec<(usize, crate::algorithm::psiblast::pssm::PssmReadMessages)>> {
        let keys = self.keys(args, database, reads, held, FoundReads::of(args, found));
        let mut texts = texts.iter().peekable();
        let mut by_query = Vec::new();
        for (query, aligns) in
            (self.files.iter().flatten().enumerate()).take_while(|&(query, _)| passes(query))
        {
            let mut messages = crate::algorithm::psiblast::pssm::PssmReadMessages::default();
            if let Some(aligns) = aligns {
                let subject = |s_idx: u32| keys.letters(self.shown_subjects, query, s_idx);
                let unread = aligns.unread(args.inclusion_ethresh, &subject)?;
                let program = args.app.ncbi_name();
                keys.unread_warnings(program, &unread, self.shown_subjects, &mut messages);
            }
            if let Some((_, loads)) = texts.next_if(|&&(of, _)| of == query) {
                messages.add_load_texts(loads.iter().cloned());
            }
            if !messages.is_empty() {
                by_query.push((query, messages));
            }
        }
        Ok(by_query)
    }

    /// The keys of the call's subjects whose PSSM reads give what `reads`, `held` and `found` say
    /// (`SubjectKeys`), with the call's `database`.
    fn keys<'k>(
        &'k self,
        args: &ResolvedBlastpArgs,
        database: Option<&'k super::database::BlastpDatabase>,
        reads: &'k super::database::PssmReads,
        held: Option<&'k super::database::PssmHeld>,
        found: FoundReads<'k>,
    ) -> SubjectKeys<'k> {
        SubjectKeys {
            listed_ordinals: self
                .listed_ordinals
                .zip(database)
                .map(|(ordinals, database)| (ordinals, database.oid_map())),
            parsed: self.parsed,
            records: id_records(args, self.shown_subjects),
            reads,
            held,
            found,
        }
    }

    /// The round's next PSSM (`next`) whose reads give what `keys` say, with its read messages and
    /// deltablast's last PSSM (`NextPssm::last`): the one producer
    /// of the call's next PSSM (`make`) and of an apart answer's (`make_apart`). `None` where the
    /// call makes none.
    fn next_of(
        &self,
        args: &ResolvedBlastpArgs,
        gapped: &KarlinParams,
        ranges: &BlastpRanges<'_>,
        io: &PsiRoundIo,
        keys: SubjectKeys<'_>,
    ) -> Option<crate::algorithm::psiblast::rounds::ApartPssm> {
        let next = self.next.as_ref()?;
        let pssm_of = |ancillary: PssmAncillary| {
            let mut warnings = crate::algorithm::psiblast::pssm::PssmReadMessages::default();
            let pssm = next_pssm(
                args,
                io,
                &next.aligns,
                ranges,
                self.shown_subjects,
                gapped,
                keys,
                ancillary,
                &mut warnings,
            );
            (pssm, warnings)
        };
        let (pssm, next_warnings) = pssm_of(next.ancillary);
        Some(crate::algorithm::psiblast::rounds::ApartPssm {
            formats: Vec::new(),
            next: pssm,
            next_warnings,
            last: next.last.map(pssm_of),
        })
    }

    /// The next PSSM of the round `io` whose reads another sequence holds as `held` says (the walk
    /// of a throw answer apart from the call's lead walk, `report_prep::PssmApart`), for the
    /// formats `formats` (`RoundOutcome::apart`, whose rounds search it apart), with the found
    /// query Bioseqs `found` (`make`'s).
    pub(super) fn make_apart(
        &self,
        args: &ResolvedBlastpArgs,
        (gapped, database): (&KarlinParams, Option<&super::database::BlastpDatabase>),
        ranges: &BlastpRanges<'_>,
        io: &PsiRoundIo,
        (reads, held, found): (
            &super::database::PssmReads,
            &super::database::PssmHeld,
            crate::report::query_bioseq::FoundFrom<'_>,
        ),
        formats: Vec<usize>,
    ) {
        let keys = self.keys(
            args,
            database,
            reads,
            Some(held),
            FoundReads::of(args, found),
        );
        if let Some(made) = self.next_of(args, gapped, ranges, io, keys) {
            if let Some(outcome) = io.outcome.lock().expect("the round's outcome").as_mut() {
                outcome
                    .apart
                    .push(crate::algorithm::psiblast::rounds::ApartPssm { formats, ..made });
            }
        }
    }
}

impl PssmMaking<'_> {
    /// The reads of the PSSM that `next` makes, for the check of a call whose archive shares the
    /// search (`ArchiveReads::boundary`): the included subjects' keys, of a database's search.
    /// None for `-subject`'s records: the archive of a search with records has no read to check
    /// (it fails alone at round 2, `api::run`).
    fn archive_reads(
        &self,
        args: &ResolvedBlastpArgs,
        next: &NextPssm,
        database: Option<&super::database::BlastpDatabase>,
        keys: SubjectKeys<'_>,
    ) -> Vec<super::archive_reads::ReadKeys> {
        let (Some((ordinals, oids)), Some(database)) = (keys.listed_ordinals, database) else {
            return Vec::new();
        };
        let posts = database.loads_may_post();
        next.aligns
            .included_subjects(args.inclusion_ethresh)
            .into_iter()
            .map(|s_idx| {
                // The round's one query (`next_pssm`).
                super::archive_reads::ReadKeys::of(
                    oids.oid(ordinals[s_idx as usize]).get(),
                    keys.parsed.get(s_idx as usize).and_then(Option::as_deref),
                    keys.reads.is_held(keys.held, 0, s_idx as usize),
                    posts,
                )
            })
            .collect()
    }
}

/// deltablast's search of `-subject` records for the tests of the library's records
/// (`api::run`): `run_local`'s search, with the application settings that its entry does not give
/// the domain search until #2713, with which this helper goes.
#[cfg(test)]
pub(crate) fn run_delta_subjects(
    args: crate::algorithm::blastp::args::BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    outputs.run_records(args, None, None, false, |args, outputs| {
        let resolved = super::resolve_for_formats(&args, outputs)?;
        let delta = resolved.delta.as_deref().expect("deltablast's arguments");
        delta.set_settings(Default::default(), false);
        let subjects = SubjectSet {
            records: Cow::Borrowed(subject_records),
            coded: super::CodedOnce::of_records(args.lcase_masking),
            placements: seq_range::Placements::default(),
        };
        super::search(
            resolved,
            query_records,
            query_end.reading(),
            &subjects,
            None,
            "",
            outputs,
            None,
            &super::pssm_check_scope(&args),
        )
    })
}

#[cfg(test)]
#[path = "psi_round_tests.rs"]
mod tests;
