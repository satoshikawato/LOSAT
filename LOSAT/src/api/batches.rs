//! The typed results of a search, one of NCBI's query batches at a time.
//!
//! NCBI's applications read a batch of queries, search it, print its results and read the next
//! batch, so a run holds the results of one batch at a time. `run_batches` is that loop for a
//! caller: each step searches one batch and hands over its records, and the caller stops the run
//! by not asking for the next batch, which is also where it reports progress.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
#![warn(missing_docs, unused)]

use std::io;
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use super::error::Error;
use super::input::{Inputs, QueryEnd};
use super::local_blast::{
    FormatObserver, FormatOutput, FoundSubject, HspIndex, OutputSink, PhiOccurrence, ReportOutputs,
    ReportedSubject,
};
use super::parts::Parts;
use super::run::{
    check_inputs, query_range_of, refused_inputs, run_end, run_local, searched_queries,
    CountingWriter, Failed, HspRecord, QueryRounds, QueryStats, RunEnd,
};
use super::search::Search;
use super::start::{CallStart, RunLog};
use super::view::{self, QueryHits, SubjectHits, SubjectRow};
use crate::algorithm::blastn::blast_engine::QueryBatchSizes;
use crate::blastinput::app::query_batch_size;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{BatchCount, BatchScope, LoopBatchSizes, ScopeRefusal};
use crate::blastinput::seq_range::{record_interval, RecordInterval};
use crate::cli::Commands;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::{SubjectScores, TableRow};
use crate::report::PairwiseHit;

/// The results of one query batch of a search (`run_batches`).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Batch {
    /// The query records of the batch: a range of indices in the inputs.
    pub query_indices: Range<usize>,
    /// The HSPs of the batch's queries. `q_idx` counts in the inputs and `index` over the
    /// batches of the search, as they do in the whole search's `Outcome::hsps`.
    pub hsps: Vec<HspRecord>,
    /// One entry per query of `query_indices`, as in `Outcome::query_stats`.
    pub query_stats: Vec<Option<QueryStats>>,
    /// One entry per query of `query_indices`, as in `Outcome::rounds`.
    pub rounds: Vec<QueryRounds>,
    /// What the command line writes to its standard error for this batch: the warnings of its
    /// queries, and with the first batch those of the run.
    pub diagnostics: Vec<u8>,
    /// The rows of the description table of the subjects of `hsps` (`Batch::subject_row`), as in
    /// `Outcome`; empty where the call does not ask for them (`Inputs::subject_rows`).
    subject_rows: Vec<SubjectRow>,
}

impl Batch {
    /// The batch `range` in which the run ended without a post and with exit status 0
    /// (`run::RunEnd::WithoutPost`: NCBI's end at a header record that ends before its read
    /// enters the set's elements): no HSPs, the statistics and rounds of queries that were not
    /// searched, and what the command line writes to its standard error for the batch,
    /// `diagnostics`.
    fn ended(range: Range<usize>, diagnostics: Vec<u8>) -> Self {
        let queries = range.len();
        Batch {
            query_indices: range,
            hsps: Vec::new(),
            query_stats: vec![None; queries],
            rounds: vec![
                QueryRounds {
                    stats: vec![None],
                    converged: false,
                };
                queries
            ],
            diagnostics,
            subject_rows: Vec::new(),
        }
    }

    /// The results of each query of the batch, in the order of the inputs.
    pub fn queries(&self) -> impl Iterator<Item = QueryHits<'_>> + '_ {
        let first = self.query_indices.start;
        self.query_stats
            .iter()
            .enumerate()
            .map(move |(offset, stats)| {
                view::query_hits(
                    &self.hsps,
                    first + offset,
                    stats.as_ref(),
                    self.rounds.get(offset),
                )
            })
    }

    /// The values of `subject`'s row in NCBI's description table of its query and round, where the
    /// call asks for them (`Inputs::subject_rows`), as `Outcome::subject_row` tells; `None` also
    /// for a subject that is not one of this batch's (`queries`).
    pub fn subject_row(&self, subject: &SubjectHits<'_>) -> Option<&TableRow> {
        view::subject_row(&self.hsps, &self.subject_rows, subject)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-272
/// The size of NCBI's query batches: BLASTN's application's follow the extensions of the batch
/// before (`LoopBatchSizes`).
type BatchSizes = LoopBatchSizes;

/// The batch sizes of `command`, as its running application reads them (`GetQueryBatchSize`,
/// `Program::fixed_query_batch_size`), also where it runs another program's strategy; BLASTN's
/// application's over a database reads the call's settings (`start`).
fn batch_sizes(
    command: &Commands,
    inputs: Inputs<'_>,
    start: &CallStart,
) -> anyhow::Result<BatchSizes> {
    Ok(match command {
        Commands::Blastn(args) => match args.database_name() {
            Some(name) => {
                let settings = start.settings();
                QueryBatchSizes::of_database(args, &name, &settings)?
            }
            None => QueryBatchSizes::of_subjects(args, inputs.subject)?,
        },
        Commands::Blastp(_) => BatchSizes::Fixed(query_batch_size(10000)?),
        Commands::Tblastn(_) => BatchSizes::Fixed(query_batch_size(20000)?),
        Commands::Tblastx(args) => crate::algorithm::tblastx::blast_engine::library_batch_sizes(
            args,
            inputs.subject,
            &start.settings(),
        )?,
        Commands::Blastx(_) => BatchSizes::Fixed(query_batch_size(
            crate::algorithm::blastx::QUERY_BATCH_SIZE as u32,
        )?),
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:468-468
        Commands::Psiblast(_) => BatchSizes::Fixed(1),
        Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => {
            unreachable!("Program::parse admits the search programs only")
        }
    })
}

/// What a batch's search tells beside its hit list.
struct BatchObserver {
    diagnostics: Arc<AtomicUsize>,
    /// Where the run's own messages end in the diagnostics (`queries_begin`).
    queries_begin: Option<usize>,
    extensions: Option<i32>,
    /// The statistics, database ranks and rounds of the batch's search calls.
    parts: Parts,
}

impl FormatObserver for BatchObserver {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.parts.query_stats(q_idx, stats);
    }

    fn queries_begin(&mut self) {
        self.queries_begin = Some(self.diagnostics.load(Ordering::SeqCst));
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.extensions = Some(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, _listed: bool) {
        self.parts.database_subjects(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.parts.found_subjects(subjects);
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        self.parts.round_begin(query, round);
    }

    fn round_again(&mut self, nth: usize) {
        self.parts.round_again(nth);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.parts.rounds_converged(query);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.parts.pssm_query(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.parts.phi_occurrences(occurrences);
    }

    fn wants_subject_scores(&self) -> bool {
        self.parts.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.parts.subject_scores(scores);
    }
}

/// The search of one query batch at a time (`run_batches`). Each `next` searches one batch; a
/// caller that drops the iterator stops the search there.
pub struct Batches<'a> {
    search: &'a Search,
    inputs: Inputs<'a>,
    sizes: BatchSizes,
    /// The letters of each query record, which size the batches (one query of no letters for a
    /// PSSM query, one batch).
    lengths: Vec<usize>,
    /// The query records that NCBI's reader skips (`-query_loc`).
    skipped: Vec<bool>,
    /// Under `-parse_deflines` with `-subject`, NCBI's scope of the run's queries (`run_scopes`).
    run_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
    /// BLASTN's DUST, by which the run's scope takes a query for another (`dust_of`).
    dust: Option<crate::algorithm::blastn::coordination::DustReading>,
    /// Under `-parse_deflines`, NCBI's count of the query records into the batches
    /// (`query_batch::BatchCount`, `batch_count`).
    count: Option<BatchCount>,
    next_query: usize,
    /// Searched queries (non-skipped) in the batches before `next_query`, numbering `run_scopes`.
    searched_before: usize,
    /// The end of the query records that the call gives them (`run::CallQueries`: a query of
    /// records of two readings that the subjects find as a record with other contents), in place
    /// of their own (`Inputs::query_end`); `None`: their own.
    call_end: Option<QueryEnd>,
    /// Whether the end of the query records (`call_end`, `Inputs::query_end`: blank lines or a
    /// reader error) is still to come: in the batch that reads past the last record, or in a batch
    /// of its own when the last batch reached its size.
    end_pending: bool,
    hsps_before: usize,
    searched_one: bool,
    finished: bool,
    /// Whether the end of the run's posts to the file of `-logfile` is still to be read
    /// (`RunLog::end`): once, after the last batch of a run that ended without an error, where a
    /// failed post ends the batches with LOSAT's error of a failed write (line RG-T item W2i).
    log_end_due: bool,
    /// The call's application start, which the batches share.
    start: CallStart,
    /// The `-logfile` target of the batches' run messages (tblastx's).
    log: RunLog,
    /// What the start wrote, which comes with the first batch.
    start_messages: Vec<u8>,
    /// Whether the call is a dry run: one batch of no query, with the start's messages.
    dry_run: bool,
    /// The run's numbers of psiblast's `-save_each_pssm` files, which go on over the batches as
    /// over the command line's (`PsiblastArgs::pssm_versions`).
    pssm_versions: crate::algorithm::psiblast::pssm::PssmVersions,
    /// What the step that failed wrote before its error (`Batches::failed_diagnostics`).
    failed_diagnostics: Vec<u8>,
}

/// Searches the queries one of NCBI's query batches at a time and returns the batches as an
/// iterator; the search happens in the iterator's `next`. The batches are those of the command
/// line (by default 10,000 letters for BLASTP, 20,000 for TBLASTN, 10,002 for BLASTX and TBLASTX,
/// and for BLASTN a size that follows the extensions of the batch before), so the records of the
/// batches, one after the other, are those of `run_collect` with a tabular format: the same HSPs,
/// statistics and diagnostics, except that a later call does not see the queries of the calls
/// before, so it refuses a `-subject` record found as one of them (`-parse_deflines`, line RG-XT
/// item X7-6).
///
/// A caller reports progress between batches (`Batch::query_indices`), and stops the search by not
/// asking for the next batch. A batch that fails gives its error (`Error::Search`) and ends the
/// iterator: the batches before it stand, as the reports that the command line has written by
/// then do. Where a PSSM save of psiblast's run failed after the batch that made it (a file
/// whose write fails only at the run's end, `-out_ascii_pssm` on a full device), the last batch is
/// followed by that error (`Error::Search`, `BLAST failed to write output`), as the command line
/// ends such a run with exit status 6 after its reports. A batch in which the run ends with exit status 0 and no message (a database header
/// record that ends before NCBI's read enters its elements, which NCBI's search programs take as
/// the end of the run) is the last: it has no HSPs and carries its diagnostics (with the first
/// batch, the run's own), what the command line writes to its standard error up to that end. A batch is searched by one `run_local` call, each with its own thread pool of
/// `-num_threads` threads; of a database, each opens the database again, so what NCBI writes once
/// per run about a taxonomy database comes with every batch that reads one.
///
/// What a batch that fails wrote before its error is [`Batches::failed_diagnostics`];
/// [`run_batches_written`] gives what the call wrote before an error of its start.
pub fn run_batches<'a>(search: &'a Search, inputs: Inputs<'a>) -> Result<Batches<'a>, Error> {
    run_batches_written(search, inputs).map_err(Error::from)
}

/// [`run_batches`], whose failure ([`Failed`]) holds what the call wrote to its standard error
/// before its error (the start's messages), and no report: the batches write none. An error of
/// the query batch size from the environment (`BATCH_SIZE`; blastn's `CHUNK_SIZE`)
/// comes without the run's warnings that [`run`](super::run()) and the command line write before
/// it.
pub fn run_batches_written<'a>(
    search: &'a Search,
    inputs: Inputs<'a>,
) -> Result<Batches<'a>, Failed> {
    let mut start_messages = Vec::new();
    let failed = |error: Error, start_messages: Vec<u8>| Failed {
        error,
        reports: Vec::new(),
        diagnostics: start_messages,
    };
    let mut start = match CallStart::new(search, inputs, &[], &mut start_messages) {
        Ok(start) => start,
        Err(error) => return Err(failed(error, start_messages)),
    };
    if start.dry_run() {
        let log = start.take_log();
        let lengths = query_lengths(inputs);
        return Ok(Batches {
            search,
            inputs,
            sizes: BatchSizes::Fixed(0),
            skipped: vec![false; lengths.len()],
            run_scopes: None,
            dust: None,
            count: None,
            lengths,
            next_query: 0,
            searched_before: 0,
            call_end: None,
            end_pending: false,
            hsps_before: 0,
            searched_one: false,
            finished: false,
            log_end_due: true,
            start,
            log,
            start_messages,
            dry_run: true,
            pssm_versions: Default::default(),
            failed_diagnostics: Vec::new(),
        });
    }
    let mut log = start.take_log();
    let command = start.command_ref();
    // The batches' search writes the tabular format (`Batches::search_batch`), not the archive,
    // nor a query-anchored format, so the call makes no copies of the query records; the batches
    // hold the end that the call gives them (`CallQueries`). A refusal ends the start as it ends
    // `run`'s (`run::refused_inputs`).
    let queries = match check_inputs(
        search,
        inputs,
        &[crate::blastinput::app::output_format::TABULAR],
    ) {
        Ok(queries) => queries,
        Err(refused) => {
            let before = |lines: &mut dyn std::io::Write| {
                super::strategy::before_inputs(command, &[b"6".as_slice()], lines, || Ok(()))
            };
            match refused_inputs(command, refused, &mut log, &mut start_messages, before) {
                Ok(queries) => queries,
                Err(error) => return Err(failed(error, start_messages)),
            }
        }
    };
    let (inputs, call_end) = queries.into_parts(inputs);
    let lengths = query_lengths(inputs);
    // A PSSM query is one batch, whose size NCBI does not read (`BATCH_SIZE`; tblastn_app.cpp:
    // 208-221 reads it for a FASTA query only).
    let sizes = match inputs.query_file {
        Some(_) => BatchSizes::Fixed(1),
        None => match batch_sizes(command, inputs, &start) {
            Ok(sizes) => sizes,
            Err(error) => return Err(failed(Error::search(&error), start_messages)),
        },
    };
    let query_range = query_range_of(command);
    let skipped = lengths
        .iter()
        .map(|&length| {
            query_range
                .is_some_and(|range| record_interval(&range, length) == RecordInterval::PastEnd)
        })
        .collect::<Vec<bool>>();
    let run_scopes = run_scopes(search, inputs, command);
    let dust = run_scopes.as_ref().and_then(|_| dust_of(command));
    let count = batch_count(search, inputs).map(|count| count.with_sizes(&sizes));
    Ok(Batches {
        search,
        inputs,
        sizes,
        lengths,
        skipped,
        run_scopes,
        dust,
        count,
        next_query: 0,
        searched_before: 0,
        end_pending: inputs.query_file.is_none()
            && !call_end.as_ref().unwrap_or(inputs.end()).is_input(),
        call_end,
        hsps_before: 0,
        searched_one: false,
        finished: false,
        log_end_due: true,
        log,
        start,
        start_messages,
        dry_run: false,
        pssm_versions: Default::default(),
        failed_diagnostics: Vec::new(),
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:534-543 (the PSSM's query
// searched without a `CBlastInput`, cited at `blastp::blast_engine::search_pssm_query`)
/// The letters of each query record of `inputs`, which size the batches (`Batches::lengths`): a
/// PSSM or alignment query (`Inputs::pssm`, `Inputs::msa`) is one batch of its own, one query of
/// no letters, as NCBI reads no query batches then.
fn query_lengths(inputs: Inputs<'_>) -> Vec<usize> {
    match inputs.query_file {
        Some(_) => vec![0],
        None => inputs
            .query
            .iter()
            .map(|record| record.seq().len())
            .collect(),
    }
}

/// NCBI's scope of the run's queries under `-parse_deflines` with `-subject`
/// (`query_batch::QueryScopes`, one scope for the run), while each batch's call holds its own
/// records alone: each batch joins it before its call (`Batches::search_batch`), with every record
/// read, those that `-query_loc` skips too (BLASTX's too since line WQA D10 round 6,
/// `blastx::input::scope_records`). Where a record of the batch has the id of a query of an
/// earlier batch, the call gets the batch scope (`query_batch::BatchScope`, the program's
/// `batch_scope` argument: either `BatchScope::Refusal` or `BatchScope::Repeats` for pre-applied
/// repeat views), which the program's add of the call's batch gives where the command
/// line's add of that batch gives it: the batch stops in the one form of every program, after its
/// checks before the set-up, with NCBI's error of the set-up of its records that are first in the
/// scope where that set-up fails, else with the refusal (`query_batch::refused_batch_error`; line
/// WQA D10 round 5, 2026-11-20; round 4 read the batches ahead and refused outside the call). A
/// batch that fails ends the batches, so the scope holds no batch after one that NCBI fails.
fn run_scopes(
    search: &Search,
    inputs: Inputs<'_>,
    command: &Commands,
) -> Option<crate::blastinput::query_batch::QueryScopes> {
    use crate::blastinput::query_batch::{QueryMasks, QueryScopeSpan, QueryScopes};
    if !search.parse_deflines() || inputs.database || inputs.query_file.is_some() {
        return None;
    }
    // The strand as the call reads `-strand` (`QueryStrand::parse`; a value that it refuses ends
    // the call before the batch is set up).
    use crate::algorithm::blastn::args::QueryStrand;
    let strand = match command {
        Commands::Blastn(a) => QueryStrand::parse(&a.strand),
        Commands::Blastx(a) => QueryStrand::parse(&a.strand),
        Commands::Tblastx(a) => QueryStrand::parse(&a.strand),
        _ => Ok(QueryStrand::Both),
    }
    .unwrap_or(QueryStrand::Both);
    // BLASTN's filtering of the letters as its call reads `-dust` (`BlastnArgs::resolve_dust`; a
    // value that it refuses ends the call before the batch is set up).
    let query_masks = match command {
        Commands::Blastn(a) => {
            let mut args = a.clone();
            let _ = args.resolve_dust();
            args.query_masks()
        }
        _ => QueryMasks::None,
    };
    Some(
        QueryScopes::new(QueryScopeSpan::Run, program_name(search))
            // The caller gets the hit records, whose Seq-ids have their types.
            .with_subject_types(
                crate::seqid::mask_handle::TypesWritten::All,
                inputs.subject.iter().map(FastaRecord::believed),
            )
            .with_query_range(query_range_of(command))
            .with_strand(strand)
            .with_query_masks(query_masks),
    )
}

/// The DUST of the call of `command`, a BLASTN search, as it reads `-dust` and `-strand`
/// (`query_batch::QueryScopes::bind_dusted`); `None` in another program, and without DUST.
fn dust_of(command: &Commands) -> Option<crate::algorithm::blastn::coordination::DustReading> {
    let Commands::Blastn(args) = command else {
        return None;
    };
    let mut args = args.clone();
    args.resolve_dust().ok()?;
    crate::algorithm::blastn::coordination::DustReading::of(&args)
}

/// `f` of what the run's scope asks of the DUST `dust` of its queries, those of `inputs`
/// (`QueryScopes::bind_dusted`); `None` without DUST. A call of the library's batches writes no
/// request (`-export_search_strategy`) and no archive, and each batch's call resolves the
/// `-subject` records that it finds as a query.
fn with_dust<R>(
    dust: Option<crate::algorithm::blastn::coordination::DustReading>,
    inputs: Inputs<'_>,
    f: impl FnOnce(Option<&crate::blastinput::query_batch::DustAsks<'_>>) -> R,
) -> R {
    use crate::blastinput::query_batch::{none_loaded, DustAsks, EarlierQuery, ScopeSubjects};
    let Some(dust) = dust else {
        return f(None);
    };
    f(Some(&DustAsks {
        masks: Some(&|letters| dust.masks(letters)),
        masks_wait: true,
        requested: false,
        archive: false,
        earlier: &|records, masked| {
            let query = |&at: &usize| EarlierQuery::of(inputs.query.get(at)?, masked);
            records.iter().map(query).collect()
        },
        subjects: ScopeSubjects::of(inputs.subject),
        id_scope: None,
        orders: &[],
        loaded: &none_loaded,
    }))
}

/// Builds batch-local query views and local `RepeatQuery` entries when a batch in `run_batches`
/// contains at least one repeat referencing an earlier batch (`repeat.first_input < range.start`):
/// `Batches` holds the run's full `inputs.query`, so every repeat of the batch (same-batch and
/// cross-batch alike) is viewed from its earlier record before the single-batch `run_local` call,
/// matching `run_collect` and the CLI byte-for-byte. Returns `(None, Vec::new())` when no repeat
/// crosses a batch boundary, avoiding any per-batch copy.
fn cross_batch_repeat_views(
    scopes: &crate::blastinput::query_batch::QueryScopes,
    all_queries: &[FastaRecord],
    skipped: &[bool],
    range: Range<usize>,
    first_searched: usize,
    batch_searched: usize,
    program: crate::api::Program,
) -> (
    Option<Vec<FastaRecord>>,
    Vec<(usize, crate::blastinput::query_batch::RepeatQuery)>,
) {
    use crate::api::Program;
    use crate::blastinput::query_batch::QueryScopes;
    let repeats = QueryScopes::repeats_in(
        Some(scopes),
        first_searched..first_searched + batch_searched,
    );
    if !repeats
        .iter()
        .any(|&(_, repeat)| repeat.first_input < range.start)
    {
        return (None, Vec::new());
    }
    let nucleotide = matches!(
        program,
        Program::Blastn | Program::Blastx | Program::Tblastx
    );
    let local_ordinals: Vec<usize> = skipped[range.clone()]
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| (!s).then_some(i))
        .collect();
    let mut viewed = all_queries[range.clone()].to_vec();
    let mut local_repeats = Vec::with_capacity(repeats.len());
    for &(abs_query, repeat) in repeats {
        let local_query = abs_query - first_searched;
        let local_input = local_ordinals[local_query];
        if let Some(first) = all_queries.get(repeat.first_input) {
            let view = &mut viewed[local_input];
            let own_runs = view.archive_lowercase_runs();
            repeat.set_up_view(view, first, nucleotide);
            // psiblast's saved PSSM is of the earlier record's whole letters, which the batch's
            // call does not hold (`blast_engine::psiblast_pssms`).
            if let (Program::Psiblast, Some(source)) = (program, view.source.as_deref_mut()) {
                source.set_repeat_uncut(first.archive_letters().to_vec(), own_runs);
            }
        }
        local_repeats.push((local_query, repeat));
    }
    (Some(viewed), local_repeats)
}

/// NCBI's count of the query records into the batches under `-parse_deflines`
/// (`query_batch::BatchCount`), whose scope spans the run with `-subject` and a batch with a
/// database (the batches' reports are tabular); `None` without the option or with a PSSM query
/// (one batch).
fn batch_count(search: &Search, inputs: Inputs<'_>) -> Option<BatchCount> {
    use crate::blastinput::query_batch::QueryScopeSpan;
    if !search.parse_deflines() || inputs.query_file.is_some() {
        return None;
    }
    let span = QueryScopeSpan::of(!inputs.database, false);
    Some(BatchCount::new(span, program_name(search)))
}

/// The program's name in NCBI's scopes of query records (`query_batch::QueryScopes`).
fn program_name(search: &Search) -> &'static str {
    use crate::api::Program;
    match search.program() {
        Program::Blastn => "BLASTN",
        Program::Blastp => "BLASTP",
        Program::Blastx => "BLASTX",
        Program::Tblastn => "TBLASTN",
        Program::Tblastx => "TBLASTX",
        Program::Psiblast => "PSIBLAST",
    }
}

impl Batches<'_> {
    /// How many queries the call searches (the records of the inputs, up to a query of records of
    /// two readings that the call refuses, `run::CallQueries`; or the one sequence of a PSSM or
    /// alignment file, `Inputs::pssm`, `Inputs::msa`): with `Batch::query_indices`, how far the
    /// search is.
    pub fn query_count(&self) -> usize {
        self.lengths.len()
    }

    /// What the command line writes to its standard error for the batch whose step failed, before
    /// its error: the batch's messages, with the first batch the run's own before them, as
    /// `Batch::diagnostics` holds them for a batch that ends; empty while no step failed, and for
    /// the error after the last batch (a PSSM save's, a post's to the file of `-logfile`), which
    /// writes nothing before it. With the `diagnostics` of the batches before, it is what
    /// [`run`](super::run()) writes to its diagnostics before the same error, but for what NCBI
    /// writes once per run about a taxonomy database, which comes with every batch that reads one
    /// ([`run_batches`]).
    pub fn failed_diagnostics(&self) -> &[u8] {
        &self.failed_diagnostics
    }

    /// The records of the next batch, and whether the batch reached its size. A batch size of 0
    /// reads no record: the rest goes to the program, which fails as the command line fails (no
    /// batch follows either way). With them, what the count read of the records
    /// (`query_batch::CountedBatch`), for the run's scope too, which reads none of them again.
    fn next_range(
        &mut self,
    ) -> (
        Range<usize>,
        bool,
        Option<crate::blastinput::query_batch::CountedBatch>,
    ) {
        let start = self.next_query;
        let query = self.inputs.query;
        // The count asks the run's scope of the batches before (`run_scopes`).
        let (end, reached) = with_dust(self.dust, self.inputs, |asks| {
            BatchCount::next_dusted_batch(
                self.run_scopes.as_mut(),
                self.count.as_mut(),
                &|record| query.get(record)?.believed_shared(),
                (&self.lengths, &self.skipped),
                start,
                self.sizes.current(),
                asks,
            )
        });
        if end > start {
            let counted = self.count.as_mut().map(BatchCount::take_counted);
            return (start..end, reached, counted);
        }
        // The rest, which the count did not read (a batch size of 0), as the scope takes it.
        let rest = start..self.lengths.len();
        let skipped = &self.skipped;
        let run_scopes = self.run_scopes.as_ref();
        let counted = self.count.as_mut().map(|count| {
            count.count_batch(
                query[rest.clone()].iter().enumerate().map(|(at, record)| {
                    (
                        record.believed(),
                        record.seq().len(),
                        !skipped[rest.start + at],
                    )
                }),
                run_scopes.and_then(crate::blastinput::query_batch::QueryScopes::run_scope),
            )
        });
        (rest, false, counted)
    }

    /// Searches the batch `range`, as the command line's loop searches it, and whether the run
    /// ended in it without a post and with exit status 0 (`run::RunEnd::WithoutPost`), where
    /// NCBI's loop ends: no batch is searched after it, and the batch itself has no HSPs (NCBI
    /// wrote no report of it) and its diagnostics (`Batch::ended`). The end of the query records
    /// comes in the batch that reads past the last record before reaching its size
    /// (`reads_on`), and only there (line WQA's D10, 2026-11-19).
    fn search_batch(
        &mut self,
        range: Range<usize>,
        reads_on: bool,
        counted: Option<crate::blastinput::query_batch::CountedBatch>,
    ) -> Result<(Batch, bool), Error> {
        let ends_reading = reads_on && range.end == self.lengths.len();
        let batch_query_end = self
            .call_end
            .as_ref()
            .or(self.inputs.query_end)
            .filter(|_| ends_reading);
        if ends_reading {
            self.end_pending = false;
        }
        let mut command = self.start.command();
        let query_range = query_range_of(&command);
        // A batch that a reader error ends is never delivered to the scope: its reader error
        // comes first, as on the command line.
        let batch_reader_error = matches!(batch_query_end, Some(QueryEnd::Error(_)));
        let first_searched = self.searched_before;
        let batch_searched = self.skipped[range.clone()]
            .iter()
            .filter(|&&skipped| !skipped)
            .count();
        // The batch joins the run's scope of the queries before its call (`run_scopes`).
        let mut dust_warnings = Vec::new();
        let scope_refusal = if batch_reader_error {
            None
        } else {
            let mut counted = counted;
            if let (Some(scopes), Some(counted)) = (self.run_scopes.as_mut(), counted.as_mut()) {
                // A PSSM or an alignment query has no records, and no scope of the run.
                let batch = &self.inputs.query[range.clone()];
                let skipped = &self.skipped[range.clone()];
                dust_warnings = with_dust(self.dust, self.inputs, |asks| {
                    asks.map(|asks| scopes.bind_dusted(counted, batch, skipped, asks))
                        .unwrap_or_default()
                });
            }
            match self.run_scopes.as_mut().map(|scopes| {
                scopes.add_batch_records(
                    self.inputs.query[range.clone()]
                        .iter()
                        .zip(&self.skipped[range.clone()])
                        .map(|(record, &skipped)| {
                            (record.believed(), record.seq().len(), !skipped)
                        }),
                    first_searched,
                    counted,
                )
            }) {
                Some(Err(error)) => match ScopeRefusal::of(&error) {
                    Some(refusal) => Some(refusal.clone()),
                    None => return Err(Error::search(&error)),
                },
                _ => None,
            }
        };
        let (viewed_queries, scope_repeats) = if !batch_reader_error && scope_refusal.is_none() {
            self.run_scopes.as_ref().map_or_else(
                || (None, Vec::new()),
                |scopes| {
                    cross_batch_repeat_views(
                        scopes,
                        self.inputs.query,
                        &self.skipped,
                        range.clone(),
                        first_searched,
                        batch_searched,
                        self.search.program(),
                    )
                },
            )
        } else {
            (None, Vec::new())
        };
        self.searched_before += batch_searched;
        let inputs = match self.inputs.query_file {
            Some(_) => self.inputs,
            None => Inputs {
                query: viewed_queries
                    .as_deref()
                    .unwrap_or(&self.inputs.query[range.clone()]),
                query_end: batch_query_end,
                ..self.inputs
            },
        };
        let batch_scope = match scope_refusal {
            Some(refusal) => Some(BatchScope::Refusal(refusal)),
            None if !dust_warnings.is_empty() => {
                Some(BatchScope::Dusted(scope_repeats, dust_warnings))
            }
            None if !scope_repeats.is_empty() => Some(BatchScope::Repeats(scope_repeats)),
            None => None,
        };
        match &mut command {
            Commands::Blastn(args) => {
                args.one_query_batch = true;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Blastp(args) => {
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Tblastn(args) => {
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Tblastx(args) => {
                args.one_query_batch = true;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Psiblast(args) => {
                use crate::algorithm::psiblast::pssm::PssmCheckScope;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
                args.pssm_versions = self.pssm_versions.clone();
                // The command line checks the PSSM files of all its queries once, before its first
                // query batch is searched (`check_psiblast_pssm_files`): the first batch checks the
                // run's, where the command line does.
                args.pssm_check = if self.searched_one {
                    PssmCheckScope::Checked
                } else {
                    PssmCheckScope::Run {
                        queries: self.lengths.len(),
                    }
                };
            }
            // BLASTX's messages show the record's own id; its prefetch's stop asks whether the
            // call comes after others (`common::database::TaxdbRun::note_calls_before`).
            Commands::Blastx(args) => {
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            // rpsblast and rpstblastn are refused by `Program::parse`.
            Commands::Rpsblast(_)
            | Commands::Deltablast(_)
            | Commands::Rpstblastn(_)
            | Commands::Makedb(_)
            | Commands::Rpsbproc(_) => {}
        }
        let ordinals = searched_queries(query_range, inputs.query);
        let mut diagnostics = CountingWriter::new();
        let mut observer = BatchObserver {
            diagnostics: diagnostics.position.clone(),
            queries_begin: None,
            extensions: None,
            parts: Parts::new(inputs.subject_rows),
        };
        let mut collected: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
        let mut report = io::sink();
        // The batch's messages are gathered, so that a later batch's repeat of the run's own
        // messages is cut before they go where the run's messages go (`RunLog::route`: tblastx's
        // `-logfile` file), on the way of a failure too.
        let result = {
            let mut on_hits = |hits| collected.push(hits);
            let mut sink = self.log.sink(&mut diagnostics, false);
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut report),
                }],
                diagnostics: &mut sink,
                later_warnings: None,
                hits: Some(&mut on_hits),
                observer: Some(&mut observer),
            };
            run_local(command, inputs, &mut outputs, &mut self.start)
        };
        // The run's own messages come once, with the first batch, after the start's.
        let start = match self.searched_one {
            true => observer.queries_begin.unwrap_or(0),
            false => 0,
        };
        let (bytes, cerr) = diagnostics.since(start);
        let mut bytes = self.log.route(bytes, &cerr);
        if !self.searched_one {
            bytes.splice(0..0, std::mem::take(&mut self.start_messages));
        }
        let ended = match result {
            Ok(ended) => ended,
            Err(error) => {
                // What the batch wrote before its error (`Batches::failed_diagnostics`).
                self.failed_diagnostics = bytes;
                return Err(self.log.failed(&error));
            }
        };
        if ended == RunEnd::WithoutPost {
            return Ok((Batch::ended(range, bytes), true));
        }
        let (finished, subject_rows) = match observer.parts.finish_with_rows(
            self.search.program(),
            inputs,
            collected,
            query_range,
            ordinals.as_deref(),
            self.hsps_before,
        ) {
            Ok(finished) => finished,
            Err(fault) => {
                self.failed_diagnostics = bytes;
                let fault = format!("internal error in the search's parts: {fault}");
                return Err(Error::Search(fault.into()));
            }
        };
        let mut hsps = finished.hsps;
        for hsp in &mut hsps {
            hsp.q_idx += range.start;
        }
        self.hsps_before += hsps.len();
        if let Some(extensions) = observer.extensions {
            self.sizes.searched(extensions);
        }
        Ok((
            Batch {
                query_indices: range,
                hsps,
                query_stats: finished.query_stats,
                rounds: finished.rounds,
                diagnostics: bytes,
                subject_rows,
            },
            false,
        ))
    }

    /// The end of the batches of a run that ended without an error: once, LOSAT's error of a
    /// failed post to the file of `-logfile` (`RunLog::end`), else none.
    fn log_end(&mut self) -> Option<Result<Batch, Error>> {
        if !std::mem::take(&mut self.log_end_due) {
            return None;
        }
        self.log.end().err().map(Err)
    }
}

impl Batches<'_> {
    /// The end of the run after its last batch, as a call's (`run::run_end`): NCBI's application
    /// object deletes the run's PSSM streams, which the batches share (`pssm_versions`), and a
    /// save of the run that failed is the run's error, `BLAST failed to write output` (exit status
    /// 6 on the command line; `PssmVersions::end`), after its batches. A run that a batch ended
    /// (its error, or NCBI's end without a word) deletes them without a word, as the command
    /// line's does.
    fn end_run(&mut self) -> Result<(), Error> {
        let _run = self.start.enter();
        let ended = run_end(self.pssm_versions.end());
        ended.map(drop).map_err(|error| self.log.failed(&error))
    }
}

impl Iterator for Batches<'_> {
    type Item = Result<Batch, Error>;

    fn next(&mut self) -> Option<Self::Item> {
        // A dry run searches nothing (`Search::dry_run`).
        if self.dry_run {
            if self.finished {
                return self.log_end();
            }
            self.finished = true;
            return Some(Ok(Batch {
                query_indices: 0..0,
                hsps: Vec::new(),
                query_stats: Vec::new(),
                rounds: Vec::new(),
                diagnostics: std::mem::take(&mut self.start_messages),
                subject_rows: Vec::new(),
            }));
        }
        // Queries without a record are one call: NCBI's `Query is Empty!`. An end of the records
        // that the last batch did not meet (it reached its size) is a batch of its own.
        let done = self.next_query >= self.lengths.len() && self.searched_one && !self.end_pending;
        if self.finished || done {
            // After the last batch, the run ends (`end_run`) once; a run that ends without an
            // error then ends its posts to the file of `-logfile` (`log_end`) once.
            if !std::mem::replace(&mut self.finished, true) {
                if let Err(error) = self.end_run() {
                    // A run that ends with an error keeps it (`RunLog::end`).
                    self.log_end_due = false;
                    return Some(Err(error));
                }
            }
            return self.log_end();
        }
        let (range, reached, counted) = self.next_range();
        self.next_query = range.end;
        let batch = self.search_batch(range, !reached, counted);
        if batch.is_err() {
            // The run's own messages of a first batch that failed before its search
            // (`failed_diagnostics`); a batch that searched has taken them.
            let start = std::mem::take(&mut self.start_messages);
            self.failed_diagnostics.splice(0..0, start);
        }
        self.searched_one = true;
        // A run that ends with an error keeps it (`RunLog::end`).
        self.log_end_due &= batch.is_ok();
        self.finished = !matches!(batch, Ok((_, false)));
        Some(batch.map(|(batch, _)| batch))
    }
}

#[cfg(test)]
#[path = "batches_tests.rs"]
mod tests;
