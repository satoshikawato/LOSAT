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

use super::columns::{BatchColumns, ColumnObserver, ColumnValues, Columns, RowRanges};
use super::error::Error;
use super::input::{Inputs, QueryEnd, Role};
use super::local_blast::{
    FormatObserver, FormatOutput, FoundSubject, HspIndex, OutputSink, PhiOccurrence, ReportOutputs,
    ReportedSubject,
};
use super::parts::Parts;
use super::run::{
    check_inputs, query_range_of, run_end, run_local, searched_queries, CallParts, CountingWriter,
    Failed, HspRecord, QueryMessage, QueryRounds, QueryStats, RunEnd,
};
use super::search::Search;
use super::start::{CallStart, Opening, RunLog};
use super::view::{self, QueryHits, SubjectHits, SubjectRow};
use crate::algorithm::blastn::blast_engine::QueryBatchSizes;
use crate::blastinput::app::query_batch_size;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{BatchCount, BatchScope, LoopBatchSizes, ScopeRefusal};
use crate::blastinput::seq_range::{record_interval, RecordInterval};
use crate::cli::Commands;
use crate::report::blast_xml::XmlStats;
use crate::report::query_warnings::SearchMessage;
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
    /// The search messages of the batch's queries, as in `Outcome::query_messages`; `q_idx` counts
    /// in the inputs. `Batch::messages_of` gives those of one query.
    pub query_messages: Vec<QueryMessage>,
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
    /// searched, the search messages handed over before that end (`query_messages`), and what the
    /// command line writes to its standard error for the batch, `diagnostics`.
    fn ended(range: Range<usize>, query_messages: Vec<QueryMessage>, diagnostics: Vec<u8>) -> Self {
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
            query_messages,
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

    /// The search messages of a query of this batch, as `Outcome::messages_of`.
    pub fn messages_of(&self, query: &QueryHits<'_>) -> &[QueryMessage] {
        view::messages_of(&self.query_messages, query)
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
/// application's over a database reads the call's settings and its database (`start`,
/// `api::held`: the opening that the first batch's search takes).
fn batch_sizes(inputs: Inputs<'_>, start: &mut CallStart<'_>) -> anyhow::Result<BatchSizes> {
    // The size's reading opens the database as the call's searches do.
    let _run = start.enter();
    let settings = start.settings();
    let (command, databases) = start.command_and_databases();
    Ok(match command {
        Commands::Blastn(args) => match args.database_name() {
            Some(name) => {
                QueryBatchSizes::of_database(args, &name, &settings, &mut databases.blastn)?
            }
            None => QueryBatchSizes::of_subjects(args, inputs.lengths(Role::Subject))?,
        },
        Commands::Blastp(_) | Commands::Rpsblast(_) => BatchSizes::Fixed(query_batch_size(10000)?),
        Commands::Tblastn(_) => BatchSizes::Fixed(query_batch_size(20000)?),
        Commands::Tblastx(args) => crate::algorithm::tblastx::blast_engine::library_batch_sizes(
            args,
            inputs.subject,
            &settings,
            &mut databases.tblastx,
        )?,
        Commands::Blastx(_) => BatchSizes::Fixed(query_batch_size(
            crate::algorithm::blastx::QUERY_BATCH_SIZE as u32,
        )?),
        Commands::Rpstblastn(_) => BatchSizes::Fixed(query_batch_size(
            crate::algorithm::blastx::query_setup::RPSTBLASTN_BATCH_SIZE as u32,
        )?),
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:468-468
        Commands::Psiblast(_) => BatchSizes::Fixed(1),
        Commands::Deltablast(args) => BatchSizes::Fixed(
            crate::algorithm::blastp::args::deltablast_query_batch_size(args.num_iterations > 1)?,
        ),
        Commands::Makedb(_) | Commands::Rpsbproc(_) => {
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
    /// The statistics, search messages, database ranks and rounds of the batch's search calls.
    parts: Parts,
}

impl FormatObserver for BatchObserver {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.parts.query_stats(q_idx, stats);
    }

    fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
        self.parts.search_messages(q_idx, messages);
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

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.parts.round_begin(query, round, subject);
    }

    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.parts.round_result(query, round, subject);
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

/// The messages of a batch whose first query record is `first` of the inputs, counted in the
/// inputs.
fn in_the_inputs(mut messages: Vec<QueryMessage>, first: usize) -> Vec<QueryMessage> {
    for message in &mut messages {
        message.q_idx += first;
    }
    messages
}

/// The search of one query batch at a time (`run_batches`). Each `next` searches one batch; a
/// caller that drops the iterator stops the search there.
///
/// Between two `next` calls the iterator keeps the database that its batches share open. It closes
/// as soon as the last batch has been searched, a batch has failed or the run has ended, before
/// that `next` returns, or when the iterator is dropped.
pub struct Batches<'a> {
    search: &'a Search,
    inputs: Inputs<'a>,
    /// Packed subject records with their letters, for the batches of a run that cuts them
    /// (`ranged_subjects`); none for the others, whose batches search the inputs' records.
    unpacked_subjects: Option<Vec<FastaRecord>>,
    sizes: BatchSizes,
    /// The letters of each query record, which size the batches (one query of no letters for a
    /// PSSM query, one batch).
    lengths: Vec<usize>,
    /// The query records that NCBI's reader skips (`-query_loc`).
    skipped: Vec<bool>,
    /// Under `-parse_deflines` with `-subject`, NCBI's scope of the run's queries (`run_scopes`).
    run_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
    /// Under `-parse_deflines`, NCBI's count of the query records into the batches
    /// (`query_batch::BatchCount`, `batch_count`).
    count: Option<BatchCount>,
    next_query: usize,
    /// Searched queries (non-skipped) in the batches before `next_query`, numbering `run_scopes`.
    searched_before: usize,
    /// What the call gives in place of the inputs' own (`run::CallQueries`): the end of the query
    /// records (a query of records of two readings that the subjects find as a record with other
    /// contents; `Inputs::query_end`) and the scope of the ids (`Inputs::id_scope`).
    call: CallParts,
    /// Whether the end of the query records (`CallParts::end`, `Inputs::query_end`: blank lines or a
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
    start: CallStart<'a>,
    /// The `-logfile` target of the batches' run messages (tblastx's, rpsblast's, rpstblastn's).
    log: RunLog,
    /// What the start wrote, which comes with the first batch.
    start_messages: Vec<u8>,
    /// Whether the call is a dry run: one batch of no query, with the start's messages.
    dry_run: bool,
    /// The run's numbers of psiblast's and deltablast's `-save_each_pssm` files, which go on over
    /// the batches as over the command line's (`PsiblastArgs::pssm_versions`).
    pssm_versions: crate::algorithm::psiblast::pssm::PssmVersions,
    /// The columns that the caller asked for (`with_columns`).
    columns: Option<Box<BatchColumns>>,
    /// What the step that failed wrote before its error (`Batches::failed_diagnostics`).
    failed_diagnostics: Vec<u8>,
    /// The messages that the batch that failed had given (`Batches::failed_query_messages`).
    failed_query_messages: Vec<QueryMessage>,
}

/// Searches the queries one of NCBI's query batches at a time and returns the batches as an
/// iterator; the search happens in the iterator's `next`. The batches are those of the command
/// line (by default 10,000 letters for BLASTP, DELTABLAST, RPSBLAST and RPSTBLASTN, 20,000 for
/// TBLASTN, 10,002 for BLASTX and TBLASTX, and for BLASTN a size that follows the extensions of the
/// batch before; one query for PSIBLAST, and for DELTABLAST with `-num_iterations` above 1),
/// so the records of the batches, one after the other, are those of `run_collect` with a tabular
/// format: the same HSPs, statistics, search messages and diagnostics, except that a later call
/// does not see the queries of the calls before, so it refuses a `-subject` record found as one of
/// them (`-parse_deflines`, line RG-XT item X7-6; not in BLASTN, BLASTP, BLASTX and TBLASTX, whose
/// hits are their own records). Nor does it see, in PSIBLAST, DELTABLAST and TBLASTN, which database
/// sequences those calls loaded: where two sequences of the database share an id, a later batch can
/// have other HSPs or fail (`common::database::TaxdbRun::note_calls_before`).
/// Against a database, without `-parse_deflines`, a later call may not recognise a sequence that has
/// the id LOSAT generates for one of its queries (`lcl|Query_2`): PSIBLAST and DELTABLAST then compare
/// the sequence itself, not the query, and TBLASTN does not refuse it.
///
/// A caller reports progress between batches (`Batch::query_indices`), and stops the search by not
/// asking for the next batch. A batch that fails gives its error (`Error::Search`) and ends the
/// iterator: the batches before it stand, as the reports that the command line has written by
/// then do. Where a PSSM save of psiblast's or deltablast's run failed and the command line's run
/// goes on (an `-out_ascii_pssm` file that does not open or write, an `-out_pssm` file that fails
/// only at its close), the batches go on too, and that error (`Error::Search`, `BLAST failed to
/// write output`) follows the last one, as the command line ends such a run with exit status 6
/// after its reports; not where a later batch fails or ends the run without a message, as there. A
/// caller that stops before the iterator's end does not get it. A batch in which the run ends with
/// exit status 0 and no message (a database header record that ends before NCBI's read enters its
/// elements, which NCBI's search programs take as the end of the run) is the last: it has no HSPs
/// and carries its diagnostics (with the first batch, the run's own), what the command line writes
/// to its standard error up to that end. A batch is searched by one `run_local` call, each with its
/// own thread pool of `-num_threads` threads. Of a database, the batches read the one that the call
/// opened (`api::held`; for its first batch, or for the size of that batch where BLASTN's
/// application reads the database for it), as the command line's batches read its run's one
/// opening. They read one taxonomy database too: what NCBI writes once per run about its files (a
/// wrong magic number, a count that does not fit the size) comes with the first batch that looks a
/// taxid up, and LOSAT's warning of a `taxdb.btd` shorter than `taxdb.bti` says with the first
/// batch that looks the last entry's taxid up.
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
    run_batches_written_in(search, inputs, None)
}

/// [`run_batches_written`] over `opening`, which the batches hold.
pub(super) fn run_batches_written_in<'a>(
    search: &'a Search,
    inputs: Inputs<'a>,
    opening: Opening<'a>,
) -> Result<Batches<'a>, Failed> {
    let mut start_messages = Vec::new();
    let failed = |error: Error, start_messages: Vec<u8>| Failed {
        error,
        reports: Vec::new(),
        diagnostics: start_messages,
        query_messages: Vec::new(),
    };
    if let Err(error) = super::packed::check_call(search, inputs) {
        return Err(failed(error, start_messages));
    }
    let mut start = match CallStart::new(search, inputs, &[], opening, &mut start_messages) {
        Ok(start) => start,
        Err(error) => return Err(failed(error, start_messages)),
    };
    if start.dry_run() {
        let log = start.take_log();
        let lengths = query_lengths(inputs);
        return Ok(Batches {
            search,
            inputs,
            unpacked_subjects: None,
            sizes: BatchSizes::Fixed(0),
            skipped: vec![false; lengths.len()],
            run_scopes: None,
            count: None,
            lengths,
            next_query: 0,
            searched_before: 0,
            call: Default::default(),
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
            columns: None,
            failed_diagnostics: Vec::new(),
            failed_query_messages: Vec::new(),
        });
    }
    let log = start.take_log();
    // The batches' search writes the tabular format (`Batches::search_batch`), not the archive,
    // nor a query-anchored format, so the call makes no copies of the query records; the batches
    // hold the end and the scope that the call gives them (`CallQueries`). A refusal ends the
    // start as it ends `run`'s (`run::searches`).
    let queries = match check_inputs(
        search,
        inputs,
        &[crate::blastinput::app::output_format::TABULAR],
    ) {
        Ok(queries) => queries,
        Err(refusal) => return Err(failed(refusal, start_messages)),
    };
    let (inputs, call) = queries.into_parts(inputs);
    let lengths = query_lengths(inputs);
    // A PSSM query is one batch, whose size NCBI does not read (`BATCH_SIZE`; tblastn_app.cpp:
    // 208-221 reads it for a FASTA query only).
    let sizes = match inputs.query_file {
        Some(_) => BatchSizes::Fixed(1),
        None => match batch_sizes(inputs, &mut start) {
            Ok(sizes) => sizes,
            Err(error) => return Err(failed(Error::search(&error), start_messages)),
        },
    };
    let command = start.command_ref();
    let query_range = query_range_of(command);
    let skipped = lengths
        .iter()
        .map(|&length| {
            query_range
                .is_some_and(|range| record_interval(&range, length) == RecordInterval::PastEnd)
        })
        .collect::<Vec<bool>>();
    let run_scopes = run_scopes(search, inputs, command);
    let count = batch_count(search, inputs, command);
    Ok(Batches {
        search,
        inputs,
        unpacked_subjects: ranged_subjects(command, inputs),
        sizes,
        lengths,
        skipped,
        run_scopes,
        count,
        next_query: 0,
        searched_before: 0,
        end_pending: inputs.query_file.is_none()
            && !call.end.as_ref().unwrap_or(inputs.end()).is_input(),
        call,
        hsps_before: 0,
        searched_one: false,
        finished: false,
        log_end_due: true,
        log,
        start,
        start_messages,
        dry_run: false,
        pssm_versions: crate::algorithm::psiblast::pssm::PssmVersions::of_batches(),
        failed_diagnostics: Vec::new(),
        failed_query_messages: Vec::new(),
        columns: None,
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
        None => inputs.lengths(Role::Query).collect(),
    }
}

/// The packed subject records of `inputs` with their letters where `-subject_loc` cuts them: once
/// for the run, as each batch's search would unpack them again for its cut (`run_local_formats` of
/// blastn). `None` for records that hold their letters and without a range.
fn ranged_subjects(command: &Commands, inputs: Inputs<'_>) -> Option<Vec<FastaRecord>> {
    let side = inputs.packed.and_then(|packed| packed.subject)?;
    let ranged = matches!(command, Commands::Blastn(args) if args.subject_loc.is_some());
    ranged.then(|| side.unpacked_subjects(inputs.subject))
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
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program_name(search))
        .with_query_range(query_range_of(command))
        .with_strand(strand)
        .with_query_masks(query_masks);
    scopes.letterless_apart = phi_one_round(command);
    Some(scopes)
}

/// Builds batch-local query views and local `RepeatQuery` entries when a batch in `run_batches`
/// contains at least one repeat referencing an earlier batch (`repeat.first_input < range.start`):
/// `Batches` holds the run's full `inputs.query`, so every repeat of the batch (same-batch and
/// cross-batch alike) is viewed from its earlier record before the single-batch `run_local` call,
/// matching `run_collect` and the CLI byte-for-byte. Returns `(None, Vec::new())` when no repeat
/// crosses a batch boundary, avoiding any per-batch copy. The third part: for psiblast, whose later
/// rounds read them, the whole letters of each repeat's earlier record (`BatchScope::Repeats`).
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
    Vec<Arc<[u8]>>,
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
        return (None, Vec::new(), Vec::new());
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
    let mut first_letters = Vec::new();
    for &(abs_query, repeat) in repeats {
        let local_query = abs_query - first_searched;
        let local_input = local_ordinals[local_query];
        if let Some(first) = all_queries.get(repeat.first_input) {
            repeat.set_up_view(&mut viewed[local_input], first, nucleotide);
            if program == Program::Psiblast {
                first_letters.push(Arc::from(first.seq()));
            }
        }
        local_repeats.push((local_query, repeat));
    }
    (Some(viewed), local_repeats, first_letters)
}

/// NCBI's count of the query records into the batches under `-parse_deflines`
/// (`query_batch::BatchCount`), whose scope spans the run with `-subject` and a batch with a
/// database (the batches' reports are tabular); `None` without the option or with a PSSM query
/// (one batch).
fn batch_count(search: &Search, inputs: Inputs<'_>, command: &Commands) -> Option<BatchCount> {
    let believed = search.parse_deflines() && inputs.query_file.is_none();
    let mut count = BatchCount::of_search(believed, !inputs.database, false, program_name(search))?;
    count.letterless_apart = phi_one_round(command);
    Some(count)
}

/// Whether the command is PHI-BLAST's one round (`query_batch::PsiblastPhi::Local`).
fn phi_one_round(command: &Commands) -> bool {
    matches!(command, Commands::Psiblast(args)
        if args.num_iterations == 1
            && (args.phi_pattern.is_some() || args.phi_pattern_bytes.is_some()))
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
        Program::Deltablast => "DELTABLAST",
        Program::Rpsblast => "RPSBLAST",
        Program::Rpstblastn => "RPSTBLASTN",
    }
}

impl Batches<'_> {
    /// The queries whose PSSM files the next batch checks: the command line checks those of all its
    /// queries once, before its first query batch is searched (`check_psiblast_pssm_files`), so the
    /// first batch checks the run's, where the command line does.
    fn pssm_check(&self) -> crate::algorithm::psiblast::pssm::PssmCheckScope {
        use crate::algorithm::psiblast::pssm::PssmCheckScope;
        if self.searched_one {
            PssmCheckScope::Checked
        } else {
            PssmCheckScope::Run {
                queries: self.lengths.len(),
            }
        }
    }

    /// How many queries the call searches (the records of the inputs, up to a query of records of
    /// two readings that the call refuses, `run::CallQueries`; or the one sequence of a PSSM or
    /// alignment file, `Inputs::pssm`, `Inputs::msa`): with `Batch::query_indices`, how far the
    /// search is.
    pub fn query_count(&self) -> usize {
        self.lengths.len()
    }

    /// Makes the values of `columns` too, for each batch searched from here on:
    /// [`take_columns`](Self::take_columns) gives those that the batch's records do not hold
    /// ([`Column::in_record`](super::Column::in_record)). A value is the text or the number of its
    /// column in the command line's `-outfmt "6 std <columns>"`, and the batches are those of a
    /// search without columns, with these exceptions:
    ///
    /// - A batch fails where that report fails: `sallacc`, for example, where a definition line of
    ///   a subject has no Seq-id.
    /// - `Batch::diagnostics` has that report's messages too: the warning of a taxonomy name
    ///   without a taxonomy database (`taxdb`), for example, or NCBI's messages about a title with
    ///   a character that is not printable, for each row that reads the definition line.
    /// - The command line searches all queries in one run, a batch only its own. So, outside
    ///   `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn` and `tblastx`, a value in a batch
    ///   after the first can differ where a database sequence has the generated id of a query
    ///   (`Query_2`) or the id of another sequence, and `qcovs` and `qcovus` can be refused for a
    ///   query that finds two sequences with matching ids, where only a later batch shows that they
    ///   are copies of one record.
    /// - Two inputs that only a caller can make fail a batch: a taxonomy database whose super
    ///   kingdom holds a tab, where two columns may show it, and a query record with a tab in its id
    ///   beside a database title with a character that is not printable, where a column shows the id
    ///   or `sallseqid` or `sallacc` is asked for.
    ///
    /// `sscinames` and `scomnames` have an entry for each taxid, `N/A` where it has no name, as
    /// the report has with `staxids` beside them. A subject that the report cannot look up has the
    /// row that NCBI BLAST+ writes for it, with `frames` `0/0`, an empty `btop` and the title of
    /// the subject before it; `sallseqid`, `sallgi` and `sallacc` can fail this way where the
    /// other columns do not.
    ///
    /// ```no_run
    /// use losat::api::{read_inputs, run_batches, validate, Column, ColumnData, Columns, Inputs};
    /// use losat::api::Program;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// let search = validate(Program::Blastp, &[])?;
    /// let query = std::fs::read("query.faa")?;
    /// let (queries, _) = read_inputs(&search, &query, b"")?;
    /// let title = Column::from_name("stitle").expect("a column");
    /// let mut batches = run_batches(&search, Inputs::database(&queries, "swissprot"))?
    ///     .with_columns(Columns::parse(["stitle"])?);
    /// while let Some(batch) = batches.next() {
    ///     let batch = batch?;
    ///     let columns = batches.take_columns().expect("asked for");
    ///     if let Some(ColumnData::Text(titles)) = columns.get(title) {
    ///         for (hsp, title) in batch.hsps.iter().zip(titles.iter()) {
    ///             println!("{:e} {}", hsp.e_value, String::from_utf8_lossy(title));
    ///         }
    ///     }
    /// }
    /// # Ok(())
    /// # }
    /// ```
    pub fn with_columns(mut self, columns: Columns) -> Self {
        let program = self.search.program();
        let columns = BatchColumns::new(columns, program, &self.inputs);
        self.columns = Some(Box::new(columns));
        self
    }

    /// The columns of the batch that `next` returned last, once: `None` when they were taken,
    /// before the first batch, after an error or the last batch, and where no columns were asked
    /// for ([`with_columns`](Self::with_columns)). A batch without HSPs has columns without
    /// values. The next `next` drops columns that were not taken.
    pub fn take_columns(&mut self) -> Option<ColumnValues> {
        self.columns.as_mut()?.values.take()
    }

    /// The columns of a batch without a report (`RunEnd::WithoutPost`, a dry run): no values.
    fn no_columns(&mut self) {
        if let Some(asked) = &mut self.columns {
            asked.values = Some(asked.columns.no_values());
        }
    }

    /// What the command line writes to its standard error for the batch whose step failed, before
    /// its error: the batch's messages, with the first batch the run's own before them, as
    /// `Batch::diagnostics` holds them for a batch that ends; empty while no step failed, and for
    /// the error after the last batch (a PSSM save's, a post's to the file of `-logfile`), which
    /// writes nothing before it. With the `diagnostics` of the batches before, it is what
    /// [`run`](super::run()) writes to its diagnostics before the same error.
    pub fn failed_diagnostics(&self) -> &[u8] {
        &self.failed_diagnostics
    }

    /// The search messages of the batch whose step failed that its search had given before the
    /// error, as `Batch::query_messages` holds them for a batch that ends (`q_idx` counts in the
    /// inputs); empty while no step failed, for a batch that failed before its queries' results,
    /// and for the error after the last batch.
    pub fn failed_query_messages(&self) -> &[QueryMessage] {
        &self.failed_query_messages
    }

    /// The records of the next batch, and whether the batch reached its size. A batch size of 0
    /// reads no record: the rest goes to the program, which takes that size itself (`search_batch`
    /// sets no `one_query_batch`) and fails as the command line fails (no batch follows either way).
    fn next_range(&mut self) -> (Range<usize>, bool) {
        let start = self.next_query;
        let query = self.inputs.query;
        let (end, reached) = BatchCount::next_batch(
            self.count.as_mut(),
            &|record| query.get(record)?.believed_shared(),
            &self.lengths,
            &self.skipped,
            start,
            self.sizes.current(),
        );
        if end > start {
            (start..end, reached)
        } else {
            (start..self.lengths.len(), false)
        }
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
    ) -> Result<(Batch, bool), Error> {
        let ends_reading = reads_on && range.end == self.lengths.len();
        let batch_query_end = self
            .call
            .end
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
        let scope_refusal = if batch_reader_error {
            None
        } else {
            match self.run_scopes.as_mut().map(|scopes| {
                scopes.add_batch_records(
                    self.inputs.query[range.clone()]
                        .iter()
                        .zip(&self.skipped[range.clone()])
                        .map(|(record, &skipped)| {
                            (record.believed(), record.seq().len(), !skipped)
                        }),
                    first_searched,
                )
            }) {
                Some(Err(error)) => match ScopeRefusal::of(&error) {
                    Some(refusal) => Some(refusal.clone()),
                    None => return Err(Error::search(&error)),
                },
                _ => None,
            }
        };
        let (viewed_queries, repeats, first_letters) =
            if !batch_reader_error && scope_refusal.is_none() {
                self.run_scopes.as_ref().map_or_else(
                    || (None, Vec::new(), Vec::new()),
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
                (None, Vec::new(), Vec::new())
            };
        self.searched_before += batch_searched;
        let call_inputs = Inputs {
            id_scope: self.call.scope.as_ref().or(self.inputs.id_scope),
            ..self.inputs
        };
        let inputs = match self.inputs.query_file {
            Some(_) => call_inputs,
            None => {
                let batch = call_inputs.query_batch(range.clone());
                Inputs {
                    query: viewed_queries.as_deref().unwrap_or(batch.query),
                    query_end: batch_query_end,
                    ..batch
                }
            }
        };
        let inputs = match &self.unpacked_subjects {
            Some(subjects) => inputs.with_subject_letters(subjects),
            None => inputs,
        };
        let batch_scope = match scope_refusal {
            Some(refusal) => Some(BatchScope::Refusal(refusal)),
            None if !repeats.is_empty() => Some(BatchScope::Repeats {
                repeats,
                first_letters,
            }),
            None => None,
        };
        // The call searches its records as the one batch that this cut made (`one_query_batch`). A size
        // of 0 cut none (`next_range`): the program reads its own size then, and fails as its run does.
        let one_query_batch = self.sizes.current() != 0;
        match &mut command {
            Commands::Blastn(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Blastp(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Tblastn(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Tblastx(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            Commands::Psiblast(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
                args.pssm_versions = self.pssm_versions.clone();
                args.pssm_check = self.pssm_check();
            }
            // BLASTX's messages show the record's own id; its prefetch's stop asks whether the
            // call comes after others (`common::database::TaxdbRun::note_calls_before`).
            Commands::Blastx(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
            }
            // Their database search asks no scope of the run's queries (`batch_count`).
            Commands::Rpsblast(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
            }
            Commands::Rpstblastn(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
            }
            // As psiblast's.
            Commands::Deltablast(args) => {
                args.one_query_batch = one_query_batch;
                args.first_query_ordinal = range.start;
                args.batch_scope = batch_scope;
                args.pssm_versions = self.pssm_versions.clone();
                args.pssm_check = self.pssm_check();
            }
            Commands::Makedb(_) | Commands::Rpsbproc(_) => {}
        }
        let ordinals = searched_queries(query_range, inputs);
        let mut diagnostics = CountingWriter::new();
        let mut observer = BatchObserver {
            diagnostics: diagnostics.position.clone(),
            queries_begin: None,
            extensions: None,
            parts: Parts::new(inputs.subject_rows),
        };
        let mut collected: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
        let mut report = io::sink();
        // The reports of the columns that the records do not hold (`with_columns`).
        let mut column_reports = self.columns.as_ref().map(|asked| {
            let writers = asked.report.writers();
            let rows = RowRanges::new(&writers);
            (writers, rows)
        });
        // The batch's messages are gathered, so that a later batch's repeat of the run's own
        // messages is cut before they go where the run's messages go (`RunLog::route`: the
        // `-logfile` file of tblastx, rpsblast and rpstblastn), on the way of a failure too.
        let result = {
            let mut on_hits = |hits| collected.push(hits);
            let mut sink = self.log.sink(&mut diagnostics, false);
            let mut with_rows;
            let columns = self.columns.as_ref().zip(column_reports.as_mut());
            let (formats, events): (_, &mut (dyn FormatObserver + Send)) = match columns {
                Some((asked, (writers, rows))) if !writers.is_empty() => {
                    with_rows = ColumnObserver {
                        batch: &mut observer,
                        part: |batch| batch.parts.current(),
                        rows,
                    };
                    (asked.report.outputs(writers), &mut with_rows)
                }
                _ => (
                    vec![FormatOutput {
                        outfmt: b"6",
                        refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                        sink: OutputSink::Writer(&mut report),
                    }],
                    &mut observer,
                ),
            };
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats,
                diagnostics: &mut sink,
                later_warnings: None,
                hits: Some(&mut on_hits),
                observer: Some(events),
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
                let messages = observer.parts.take_messages(ordinals.as_deref());
                self.failed_query_messages = in_the_inputs(messages, range.start);
                return Err(self.log.failed(&error));
            }
        };
        if ended == RunEnd::WithoutPost {
            self.no_columns();
            let messages = observer.parts.take_messages(ordinals.as_deref());
            let messages = in_the_inputs(messages, range.start);
            return Ok((Batch::ended(range, messages, bytes), true));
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
        if let Some((asked, (writers, rows))) = self.columns.as_mut().zip(column_reports) {
            let cut =
                asked
                    .report
                    .cut(&asked.columns, writers, rows, hsps.len(), &finished.lengths);
            match cut {
                Ok(values) => asked.values = Some(values),
                Err(error) => {
                    self.failed_diagnostics = bytes;
                    self.failed_query_messages =
                        in_the_inputs(finished.query_messages, range.start);
                    return Err(error);
                }
            }
        }
        for hsp in &mut hsps {
            hsp.q_idx += range.start;
        }
        let query_messages = in_the_inputs(finished.query_messages, range.start);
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
                query_messages,
                diagnostics: bytes,
                subject_rows,
            },
            false,
        ))
    }

    /// Whether the batches have read all the query records and their end: no batch follows. An end
    /// of the records that the last batch did not meet (it reached its size) is a batch of its own,
    /// and queries without a record are one call: NCBI's `Query is Empty!`.
    fn read_all(&self) -> bool {
        self.next_query >= self.lengths.len() && self.searched_one && !self.end_pending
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
        if let Some(asked) = &mut self.columns {
            asked.values = None;
        }
        // A dry run searches nothing (`Search::dry_run`).
        if self.dry_run {
            if self.finished {
                return self.log_end();
            }
            self.finished = true;
            self.no_columns();
            return Some(Ok(Batch {
                query_indices: 0..0,
                hsps: Vec::new(),
                query_stats: Vec::new(),
                rounds: Vec::new(),
                query_messages: Vec::new(),
                diagnostics: std::mem::take(&mut self.start_messages),
                subject_rows: Vec::new(),
            }));
        }
        if self.finished || self.read_all() {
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
        let (range, reached) = self.next_range();
        self.next_query = range.end;
        let batch = self.search_batch(range, !reached);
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
        // The caller can hold the iterator after its last batch: the call's database closes now
        // (`CallStart::end_searches`). The end of the run (`end_run`, `log_end`) does not read it.
        if self.finished || self.read_all() {
            self.start.end_searches();
        }
        Some(batch.map(|(batch, _)| batch))
    }
}

#[cfg(test)]
#[path = "batches_tests.rs"]
mod tests;
