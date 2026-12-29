//! EXPERIMENT (LOSAT_X_BPQBLOCK): the block search's calls (`search_after_formatter`'s block
//! loop), each in two parts: its search through the redo (the head, `search_head`) and its final
//! stage, prefetch and reports (the tail, `call_tail`). A block's tail runs on another thread of
//! the search's pool, the same one for every block, while the next block's head runs on the block
//! loop's thread (`SearchPool::x_beside`). Beside a head, the tail's stages run on that thread
//! alone, one after the other (`SearchPool::x_serial`), so that all of a tail's allocations are in
//! that one thread's allocator arena, not mixed into the arenas of the threads that run the next
//! head; the last block's tail, after the block loop, has the whole pool.
//!
//! No NCBI counterpart: scheduling only. NCBI searches and reports its query batches one after the
//! other; the output is that order's. A head reads none of the run's state that a tail changes (the
//! taxonomy and header reads, the loads' texts and UTF8 claims, `database::RunMark`; the search
//! strategy export) and writes nothing on its way to the redo; a head beside a tail gets outputs
//! that are dropped and ends at its first error unwritten (`BlastpReports::x_staged`). Where it
//! errs or writes, the block's head runs again on the run's outputs after the tail before
//! (`x_head_on_run`), as the block's call without the overlap runs it; a tail's error ends the
//! blocks before the next block's head is used, as the run without the overlap never searched it.
//!
//! The overlap is the Owner's choice (Q-BPQ-FORM = A, 2026-12-25, DECISIONS X-123-1): no measured
//! row is slower than dev, and against the blocks without it the search holds 37 MiB more on the
//! Owner's 10,000 queries against Swiss-Prot at 16 threads (+24 %) for 2.7 % of the time, an
//! exception the Owner granted to the rule that memory spent for speed stays below the time gained.

use std::ops::Range;

use anyhow::Result;

use super::x_lookup_ahead::XAheadBlock;
use super::{
    call_tail, call_window_pool, database, search_head, x_append_block_hits, x_block_input_of,
    BlastpRanges, BlastpReports, BlastpSubjectSource, CallRequests, PairwiseHit, RedoneCall,
    ResolvedBlastpArgs, XBlockFailed, XBlockWriters, XFailedBlock,
};
use crate::api::local_blast::{FormatObserver, FormatOutput, FormatRefusal, HitsSink, HspIndex};
use crate::api::local_blast::{LaterPosts, OutputSink, ReportOutputs};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range;
use crate::report::archive::SearchedContext0;
use crate::report::subject_scores::SubjectScores;
use crate::utils::threading::SearchPool;

/// The values of the block search that every block's call reads (`search_after_formatter`'s
/// block loop).
pub(super) struct XBlockRun<'r> {
    pub(super) args: &'r ResolvedBlastpArgs,
    pub(super) subject_source: BlastpSubjectSource<'r>,
    pub(super) subject_label: &'r str,
    pub(super) pool: &'r SearchPool<'r>,
    /// The run's queries (`query_records`) and its searched queries, with their input and batches
    /// (`x_block_input_of`), and the subjects' placements.
    pub(super) query_records: &'r [FastaRecord],
    pub(super) searched_queries: &'r [FastaRecord],
    pub(super) query_input: &'r seq_range::QueryInput,
    pub(super) all_batches: &'r [seq_range::RangedBatch],
    pub(super) x_repeat: bool,
    pub(super) placements: &'r seq_range::Placements,
    pub(super) database: Option<&'r database::BlastpDatabase>,
    /// The reports of a block's queries (`search_after_formatter`'s `block_reports`), and whether
    /// the run ends with the epilog.
    pub(super) block_reports:
        &'r (dyn Fn(&Range<usize>, bool, bool, bool) -> BlastpReports<'r> + Sync),
    pub(super) epilog: bool,
    /// Whether the caller takes the hit records (`ReportOutputs::hits`).
    pub(super) want_records: bool,
}

/// The block loop's state that its calls change: the run's outputs (`writers`), the blocks' hit
/// records and their subjects' values (`records`, `scores`, `x_hand_block_records`), the caller's
/// observer and the HSPs of the blocks before (`hsps_before`, `XOffsetObserver`), the run's state
/// at the start of the block whose call runs (`mark`, `BlastpDatabase::run_mark`), and the block
/// whose call failed in a batch (`failed`, `x_search_block_again`).
pub(super) struct XBlockState<'s, 'w, 'k, 'o> {
    pub(super) writers: &'s mut XBlockWriters<'w, 'k>,
    pub(super) records: &'s mut Option<Vec<PairwiseHit>>,
    pub(super) scores: &'s mut Option<Vec<SubjectScores>>,
    pub(super) observer: &'s mut Option<&'o mut (dyn FormatObserver + Send)>,
    pub(super) hsps_before: &'s mut HspIndex,
    pub(super) mark: &'s mut Option<database::RunMark>,
    pub(super) failed: &'s mut Option<XFailedBlock>,
}

/// A block's call searched through its redo, whose tail runs beside the next block's head, or
/// after the last block (`x_last_tail`).
pub(super) struct XPendingTail<'r> {
    index: usize,
    block: Range<usize>,
    is_last: bool,
    redone: RedoneCall<'r>,
    /// The searched space of each batch of the call's search strategy requests, as its set-up
    /// set them (`CallRequests::x_searched`): its tail makes the requests again.
    searched: Option<Vec<Option<SearchedContext0>>>,
}

/// The block `index` (the searched queries `block`; `is_last`; its values built ahead `x_block`)
/// of the block loop: the tail of the block before (`pending`) beside this block's head, or this
/// block's head alone where it is the first. This block's searched call is left in `pending`.
pub(super) fn x_block_step<'r>(
    run: &XBlockRun<'r>,
    state: &mut XBlockState<'_, '_, '_, '_>,
    pending: &mut Option<XPendingTail<'r>>,
    (index, block, is_last, x_block): (usize, Range<usize>, bool, XAheadBlock<'_>),
) -> Result<()> {
    let Some(tail) = pending.take() else {
        // The run's state at the block's start, from which a failed batch's batches before it in
        // the block are searched again (`x_search_block_again`).
        *state.mark = run.database.map(database::BlastpDatabase::run_mark);
        *pending = x_head_on_run(run, state, (index, block, is_last), x_block)?;
        return Ok(());
    };
    let (tail_index, tail_block) = (tail.index, tail.block.clone());
    let mut staged = XStagedOutputs::like(state.writers);
    let on_run = (
        &mut *state.writers,
        &mut *state.observer,
        &mut *state.scores,
        *state.hsps_before,
    );
    let (tail_result, found, head, searched) =
        x_with_block_call(run, (index, &block, is_last), true, |call| {
            let ((tail_result, found), head) = run.pool.x_beside(
                || x_tail_run(run, on_run, tail, true),
                || {
                    search_head(
                        run.args.clone(),
                        call.queries,
                        run.subject_source,
                        run.subject_label,
                        &mut staged.outputs(),
                        call.pool,
                        None,
                        call.ranges,
                        call.reports,
                        x_block,
                    )
                },
            );
            let searched = call.requests.map(CallRequests::x_searched);
            (tail_result, found, head, searched)
        });
    // Neither half of a stopped step is read, and the head does not run again.
    run.pool.stop().check()?;
    x_tail_done(run, state, (tail_index, &tail_block), tail_result, found)?;
    *pending = match head {
        Ok(redone) if staged.is_clean() => redone.map(|redone| XPendingTail {
            index,
            block,
            is_last,
            redone,
            searched,
        }),
        // The head erred or wrote: the block's call through its redo again, on the run's outputs.
        _ => x_head_on_run(run, state, (index, block, is_last), XAheadBlock::none())?,
    };
    Ok(())
}

/// The tail of the last block (`pending`), after the block loop.
pub(super) fn x_last_tail<'r>(
    run: &XBlockRun<'r>,
    state: &mut XBlockState<'_, '_, '_, '_>,
    pending: Option<XPendingTail<'r>>,
) -> Result<()> {
    let Some(tail) = pending else {
        return Ok(());
    };
    let (index, block) = (tail.index, tail.block.clone());
    let on_run = (
        &mut *state.writers,
        &mut *state.observer,
        &mut *state.scores,
        *state.hsps_before,
    );
    let (result, found) = x_tail_run(run, on_run, tail, false);
    x_tail_done(run, state, (index, &block), result, found)
}

/// What a block's call reads (`run_resolved_in_pool`): its queries, ranges, reports with its
/// search strategy requests, and its pool.
struct XBlockCall<'c, 'r> {
    queries: &'r [FastaRecord],
    ranges: &'c BlastpRanges<'c>,
    reports: &'c BlastpReports<'c>,
    requests: Option<&'c CallRequests<'c>>,
    pool: &'c SearchPool<'r>,
}

/// `work` on the call of block `index` (`block`, `is_last`; `staged`: `BlastpReports::x_staged`).
fn x_with_block_call<'r, R>(
    run: &XBlockRun<'r>,
    (index, block, is_last): (usize, &Range<usize>, bool),
    staged: bool,
    work: impl FnOnce(XBlockCall<'_, 'r>) -> R,
) -> R {
    let queries = &run.searched_queries[block.clone()];
    let block_input = x_block_input_of(
        run.searched_queries,
        (run.query_input, run.all_batches, run.x_repeat),
        block,
    );
    let ranges = BlastpRanges::searched(
        &run.query_records[block.clone()],
        &block_input,
        run.placements,
        block.start,
    );
    let reports = (run.block_reports)(block, index == 0, is_last, run.epilog && is_last);
    let requests = run.args.strategy.clone().and_then(|strategy| {
        CallRequests::of_call(
            strategy,
            run.args,
            queries,
            run.subject_source,
            &ranges,
            reports.strategy_next,
        )
    });
    let reports = BlastpReports {
        call_requests: requests.as_ref(),
        x_staged: staged,
        ..reports
    };
    let window_pool = call_window_pool(run.args, run.pool.stop());
    work(XBlockCall {
        queries,
        ranges: &ranges,
        reports: &reports,
        requests: requests.as_ref(),
        pool: window_pool.as_ref().unwrap_or(run.pool),
    })
}

/// The run's outputs of a block's call (`XBlockWriters::call`), the caller's observer
/// after the HSPs of the blocks before (`XOffsetObserver`) with the subjects' values.
type XOnRun<'a, 'w, 'k, 'o> = (
    &'a mut XBlockWriters<'w, 'k>,
    &'a mut Option<&'o mut (dyn FormatObserver + Send)>,
    &'a mut Option<Vec<SubjectScores>>,
    HspIndex,
);

/// `work` on the run's outputs `on_run` of the call of a block whose first query is
/// `first_query`: its result, and the hit records that the call handed over.
fn x_on_run_outputs<R>(
    run: &XBlockRun<'_>,
    (writers, observer, scores, hsps_before): XOnRun<'_, '_, '_, '_>,
    first_query: usize,
    work: impl FnOnce(&mut ReportOutputs<'_>) -> R,
) -> (R, Vec<std::sync::Arc<Vec<PairwiseHit>>>) {
    let mut found = Vec::new();
    let mut collect = |hits: std::sync::Arc<Vec<PairwiseHit>>| found.push(hits);
    let mut offset = observer.as_deref_mut().map(|inner| {
        crate::algorithm::blastp::x_query_blocks::XOffsetObserver {
            inner,
            base: hsps_before,
            first_query,
            subject_scores: scores.as_mut(),
        }
    });
    let mut outputs = writers.call(
        run.want_records
            .then_some(&mut collect as &mut HitsSink<'_>),
        offset
            .as_mut()
            .map(|offset| offset as &mut (dyn FormatObserver + Send)),
    );
    let result = work(&mut outputs);
    drop(outputs);
    (result, found)
}

/// The block `index`'s call through its redo on the run's outputs, as the call without the
/// overlap runs it (`run_resolved_in_pool`): its searched call, or its error as the block loop
/// takes it (`x_block_error`). The hit records that the reports of the batches before an error
/// hand over are dropped, as the block loop drops a failed call's.
fn x_head_on_run<'r>(
    run: &XBlockRun<'r>,
    state: &mut XBlockState<'_, '_, '_, '_>,
    (index, block, is_last): (usize, Range<usize>, bool),
    x_block: XAheadBlock<'_>,
) -> Result<Option<XPendingTail<'r>>> {
    let on_run = (
        &mut *state.writers,
        &mut *state.observer,
        &mut *state.scores,
        *state.hsps_before,
    );
    let (head, searched) = x_with_block_call(run, (index, &block, is_last), false, |call| {
        let (head, _) = x_on_run_outputs(run, on_run, block.start, |outputs| {
            search_head(
                run.args.clone(),
                call.queries,
                run.subject_source,
                run.subject_label,
                outputs,
                call.pool,
                None,
                call.ranges,
                call.reports,
                x_block,
            )
        });
        let head = head.map_err(|error| {
            let result = Err(error);
            let released = call.requests.map_or(Ok(()), |call| call.release(&result));
            released.and(result).expect_err("the block's call erred")
        });
        (head, call.requests.map(CallRequests::x_searched))
    });
    match head {
        Ok(redone) => Ok(redone.map(|redone| XPendingTail {
            index,
            block,
            is_last,
            redone,
            searched,
        })),
        Err(error) => Err(x_block_error(state.failed, (index, &block), error)),
    }
}

/// The tail of a block's call (`tail`) on the run's outputs `on_run`: its result and the hit
/// records it handed over. Beside the next block's head (`beside`) its stages run on this thread
/// alone (`SearchPool::x_serial`); after the block loop they have the block's pool.
fn x_tail_run<'r>(
    run: &XBlockRun<'r>,
    on_run: XOnRun<'_, '_, '_, '_>,
    tail: XPendingTail<'r>,
    beside: bool,
) -> (Result<()>, Vec<std::sync::Arc<Vec<PairwiseHit>>>) {
    let XPendingTail {
        index,
        block,
        is_last,
        redone,
        searched,
    } = tail;
    let serial = SearchPool::x_serial(run.pool.stop());
    x_with_block_call(run, (index, &block, is_last), false, |call| {
        if let (Some(requests), Some(searched)) = (call.requests, searched) {
            requests.x_put_searched(searched);
        }
        let pool = if beside { &serial } else { call.pool };
        let (result, found) = x_on_run_outputs(run, on_run, block.start, |outputs| {
            call_tail(
                redone,
                call.queries,
                run.subject_source,
                run.subject_label,
                outputs,
                pool,
                call.ranges,
                call.reports,
            )
        });
        let result = match call.requests {
            Some(requests) => requests.release(&result).and(result),
            None => result,
        };
        (result, found)
    })
}

/// The block loop after the tail of block `index` (`block`) returned `result` with the hit
/// records `found`: they join the blocks' records, and the run's state is the next block's start
/// (`mark`); or its error as the block loop takes it (`x_block_error`).
fn x_tail_done(
    run: &XBlockRun<'_>,
    state: &mut XBlockState<'_, '_, '_, '_>,
    (index, block): (usize, &Range<usize>),
    result: Result<()>,
    found: Vec<std::sync::Arc<Vec<PairwiseHit>>>,
) -> Result<()> {
    if let Err(error) = result {
        return Err(x_block_error(state.failed, (index, block), error));
    }
    let records_before = state.records.as_ref().map_or(0, Vec::len);
    let first_query = u32::try_from(block.start).expect("a query index of the call fits q_idx");
    x_append_block_hits(state.records, found, first_query);
    *state.hsps_before += state.records.as_ref().map_or(0, Vec::len) - records_before;
    *state.mark = run.database.map(database::BlastpDatabase::run_mark);
    Ok(())
}

/// A block's call's error (block `index`, `block`) as the block loop takes it: a failure that
/// NCBI makes in a batch of the block (`ErrorAfterBatchReports`, naming the call's query of its
/// batch) ends the blocks; the block's batches before it are searched again (`failed`,
/// `x_search_block_again`).
fn x_block_error(
    failed: &mut Option<XFailedBlock>,
    (index, block): (usize, &Range<usize>),
    error: anyhow::Error,
) -> anyhow::Error {
    match error.downcast::<ErrorAfterBatchReports>() {
        Ok(failure) if failure.query.is_some() => {
            *failed = Some((index, block.clone(), failure));
            XBlockFailed.into()
        }
        Ok(failure) => failure.into(),
        Err(error) => error,
    }
}

/// The outputs of a block's head beside the tail before (`x_block_step`): each requested format's
/// `-outfmt` with a sink of its own, and the messages, the later formats' warnings and the HTML
/// posts as the run's outputs have them, all dropped. A head writes none on its way to the redo.
struct XStagedOutputs<'w> {
    other_outfmts: &'w [&'w str],
    outfmts: &'w [&'w [u8]],
    sinks: Vec<Vec<u8>>,
    diagnostics: Vec<u8>,
    later_warnings: Option<Vec<LaterPosts>>,
    html_posts: Option<Vec<u8>>,
}

impl<'w> XStagedOutputs<'w> {
    /// Outputs like the run's `writers`, empty.
    fn like(writers: &XBlockWriters<'w, '_>) -> Self {
        Self {
            other_outfmts: writers.other_outfmts,
            outfmts: writers.outfmts,
            sinks: vec![Vec::new(); writers.outfmts.len()],
            diagnostics: Vec::new(),
            later_warnings: writers
                .later_warnings
                .as_ref()
                .map(|receivers| vec![LaterPosts::default(); receivers.len()]),
            html_posts: writers.html_posts.is_some().then(Vec::new),
        }
    }

    /// The outputs of a call, whose every format fails the call (`XBlockWriters::call`).
    fn outputs(&mut self) -> ReportOutputs<'_> {
        ReportOutputs {
            other_outfmts: self.other_outfmts,
            formats: self
                .sinks
                .iter_mut()
                .zip(self.outfmts)
                .map(|(sink, &outfmt)| FormatOutput {
                    outfmt,
                    refusal: FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut self.diagnostics,
            later_warnings: self.later_warnings.as_deref_mut(),
            html_posts: self
                .html_posts
                .as_mut()
                .map(|posts| posts as &mut (dyn std::io::Write + Send)),
            hits: None,
            observer: None,
        }
    }

    /// Whether nothing was written.
    fn is_clean(&self) -> bool {
        self.sinks.iter().all(Vec::is_empty)
            && self.diagnostics.is_empty()
            && (self.later_warnings.iter().flatten()).all(|posts| *posts == LaterPosts::default())
            && self.html_posts.as_ref().is_none_or(Vec::is_empty)
    }
}
