//! EXPERIMENT (LOSAT_X_BPQBLOCK): the hand-over of a `-db` run from the block search to the search
//! of all queries (`search_after_formatter`, DECISIONS X-166-1 and X-168-1).
//!
//! LOSAT refuses a report whose bytes it cannot tell to be NCBI's. A block's call decides that from
//! the loads of its own batches and the run's records of the blocks before, so it can refuse what
//! the search of all queries writes. Where a block's call ends in such a refusal, the run's state
//! goes back to that before its first block (`XRunStart::restart`) and the search of all queries
//! runs: a run refuses only what that search refuses.
//!
//! What the blocks wrote are the first writes of that search. Each device of the run (the report's
//! stream and `cerr`, `ReportHandle::written_mark`; the file of `-export_search_strategy`,
//! `StrategyExport::mark`; a library caller's writers, `XWritten`) keeps a journal of them from the
//! run's start on: the count and a hash of the bytes that it took, and its failures. The search of
//! all queries makes them again: its first writes go to the journals, which end each as it ended,
//! a failed one at the same byte, so that messages, files and exit status are that search's own
//! also after a failed write; the writes after them go to the devices. Where that search refuses the
//! run too, what the blocks wrote stays before its error (X-98-1). Where a journal finds other
//! bytes, its output takes nothing more and the run ends as a LOSAT internal error (X-170-1).
//!
//! Such a run has one output and neither hit records nor an observer (`x_query_block_plan`). Not
//! handed over: a failure that NCBI makes, and the end that a caller's writer or receiver made
//! (`hands_over`).
//! No NCBI counterpart.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use anyhow::Result;

use super::{database, ReportOutputs, ResolvedBlastpArgs, XBlockFailure};
use crate::algorithm::blastp::x_query_blocks::XBlockSink;
use crate::api::local_blast::{FormatOutput, LaterPosts};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::cli::NativeError;
use crate::report::archive::strategy::{StrategyExport, StrategyMark};
use crate::report::archive::{ArchiveHandle, ArchiveMark};
use crate::report::blast_xml2::SideFileSink;
use crate::report::left_out::{Journal, Journaling};
use crate::report::ostream::{ReportHandle, WrittenMark};

/// The journal of one of the run's writers, where the run may be handed over.
#[derive(Default)]
pub(in crate::algorithm::blastp) struct XWritten(Mutex<Option<Journal>>);

impl XWritten {
    fn kept(kept: bool) -> Self {
        XWritten(Mutex::new(kept.then(Journal::default)))
    }

    fn journal(&self) -> MutexGuard<'_, Option<Journal>> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// `write` to `device`, journaled.
    pub(in crate::algorithm::blastp) fn over<R>(
        &self,
        device: &mut dyn Write,
        write: impl FnOnce(&mut Journaling<'_>) -> R,
    ) -> R {
        let mut journal = self.journal();
        let journal = journal.as_mut();
        write(&mut Journaling { device, journal })
    }
}

/// A writer of the run with its journal `written`.
pub(super) struct XCounted<'a> {
    pub(super) inner: &'a mut (dyn Write + Send),
    pub(super) written: &'a XWritten,
    /// The archive that saves what `inner` writes (outfmt 11's diagnostics, `archive::DiagTee`):
    /// its messages hold the bytes that go to the journal too.
    pub(super) archive: Option<&'a ArchiveHandle>,
}

impl Write for XCounted<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let archive = self.archive;
        self.written.over(self.inner, |writer| {
            let again = (writer.journal.as_ref()).is_some_and(|journal| journal.makes_again());
            let taken = writer.write(buf)?;
            if let (true, Some(archive)) = (again, archive) {
                archive.feed(&buf[..taken]);
            }
            Ok(taken)
        })
    }

    fn flush(&mut self) -> io::Result<()> {
        self.written.over(self.inner, |writer| writer.flush())
    }
}

/// What the blocks of a run wrote, by the run's writers.
#[derive(Default)]
pub(super) struct XRunWritten {
    /// The output, where it is no stream of the command line's kind (`report_handle`).
    pub(super) report: XWritten,
    pub(super) diagnostics: XWritten,
    pub(super) html_posts: XWritten,
    /// The side files of outfmt 13 and 14 given to the caller's receiver.
    side_files: Arc<AtomicUsize>,
    /// Whether the receiver failed to take one.
    side_failed: Arc<AtomicBool>,
}

impl XRunWritten {
    /// The journals of the run whose start is `start`: none where it is not handed over, nor of
    /// messages that go to `cerr`, whose journal has them.
    pub(super) fn of_run(start: Option<&XRunStart>) -> Self {
        let handle = start.and_then(|start| start.report.as_ref());
        let to_cerr = handle.is_some_and(|(handle, _)| handle.posts_to_process());
        XRunWritten {
            report: XWritten::kept(start.is_some()),
            diagnostics: XWritten::kept(start.is_some() && !to_cerr),
            html_posts: XWritten::kept(start.is_some()),
            ..Self::default()
        }
    }

    fn writers(&self) -> [&XWritten; 3] {
        [&self.report, &self.diagnostics, &self.html_posts]
    }

    /// The caller's receiver `side` of the side files, which counts them.
    pub(super) fn side_sink(&self, side: &SideFileSink) -> SideFileSink {
        side.counting(self.side_files.clone(), self.side_failed.clone())
    }

    /// Whether a caller's writer or receiver made the end `error` of the blocks.
    fn ended_by(&self, error: &anyhow::Error) -> bool {
        let failed = |written: &&XWritten| written.journal().as_ref().is_some_and(Journal::failed);
        (error.is::<io::Error>() && self.writers().iter().any(failed))
            || self.side_failed.load(Ordering::SeqCst)
    }
}

/// The state of a run before its first block, to which a hand-over goes back.
pub(super) struct XRunStart {
    database: database::RunStart,
    /// The output's stream and its place; `None`: another writer.
    report: Option<(ReportHandle, WrittenMark)>,
    archive: Option<ArchiveMark>,
    strategy: Option<StrategyMark>,
    later_warnings: Option<Vec<LaterPosts>>,
    /// Whether each report has written the posts of the `-html` registry.
    html_reported: Option<Vec<bool>>,
}

impl XRunStart {
    /// The start of a `-db` run, which may be handed over; `None` for the others.
    pub(super) fn of_run(
        args: &ResolvedBlastpArgs,
        database: Option<&database::BlastpDatabase>,
        outputs: &ReportOutputs<'_>,
    ) -> Option<Self> {
        let database = database?;
        debug_assert!(
            outputs.formats.len() == 1 && outputs.hits.is_none() && outputs.observer.is_none(),
            "a -db run in blocks has one output alone"
        );
        Some(XRunStart {
            database: database.run_start(),
            report: outputs.formats[0].sink.report_handle().map(|handle| {
                let mark = handle.written_mark();
                (handle, mark)
            }),
            archive: args.archive.as_ref().map(ArchiveHandle::mark),
            strategy: args.strategy.as_ref().map(StrategyExport::mark),
            later_warnings: outputs.later_warnings.as_deref().map(<[_]>::to_vec),
            html_reported: args.html.as_ref().map(|html| html.registry.reported()),
        })
    }

    /// Whether the blocks' end `error` is a refusal of LOSAT, which the search of all queries need
    /// not make: neither a failure of NCBI's (`NativeError`, `ErrorAfterBatchReports`,
    /// `XBlockFailure`) nor one of the report's writes.
    fn is_refusal(error: &anyhow::Error) -> bool {
        debug_assert!(
            !format!("{error:#}").contains("LOSAT internal error"),
            "a block's internal error is no refusal: {error:#}"
        );
        !(error.is::<XBlockFailure>()
            || error.is::<ErrorAfterBatchReports>()
            || NativeError::caught(error).is_some()
            || crate::report::ostream::ends_at_report_failure(error))
    }

    /// Whether the search of all queries takes the run over after the blocks' end `error`: a
    /// refusal.
    pub(super) fn hands_over(
        &self,
        error: &anyhow::Error,
        written: &XRunWritten,
        outputs: &ReportOutputs<'_>,
    ) -> bool {
        // Each program makes its `-out` before its search (`ReportOutputs::open_out`): what the
        // blocks wrote to a stream without a mark could not be made again.
        let marked = self.report.is_some() || outputs.formats[0].sink.report_handle().is_none();
        debug_assert!(marked, "the blocks made the report's stream");
        // A search that its caller stopped ends, whatever its error is: nothing is searched again.
        let signal = crate::utils::stop::current();
        let stopped = crate::utils::stop::Stop::of(&signal).asked();
        !stopped && Self::is_refusal(error) && marked && !written.ended_by(error)
    }

    /// The blocks wrote the whole run: nothing goes back.
    pub(super) fn done(self, args: &ResolvedBlastpArgs) -> Result<()> {
        if let Some((handle, _)) = self.report {
            handle.end_mark()?;
        }
        if let Some(strategy) = &args.strategy {
            strategy.end_mark();
        }
        Ok(())
    }

    /// The run's state goes back to its start, and `search` (the search of all queries) writes the
    /// run's `outputs` from there; the devices take what the blocks have not `written`.
    pub(super) fn restart(
        self,
        args: &ResolvedBlastpArgs,
        database: Option<&database::BlastpDatabase>,
        outputs: &mut ReportOutputs<'_>,
        written: &XRunWritten,
        search: impl FnOnce(&mut ReportOutputs<'_>) -> Result<()>,
    ) -> Result<()> {
        if let Some(database) = database {
            database.restart_run(self.database);
        }
        args.dropped_queries.restart_batch_loads();
        if let (Some(archive), Some(mark)) = (args.archive.as_ref(), self.archive) {
            archive.restore(mark);
        }
        if let (Some(strategy), Some(mark)) = (args.strategy.as_ref(), self.strategy) {
            strategy.restart(mark);
        }
        if let (Some(warnings), Some(start)) =
            (outputs.later_warnings.as_deref_mut(), self.later_warnings)
        {
            warnings.clone_from_slice(&start);
        }
        if let (Some(html), Some(reported)) = (args.html.as_ref(), self.html_reported) {
            html.registry.restore_reported(reported);
        }
        let format = &mut outputs.formats[0];
        let handle = self.report.map(|(handle, mark)| {
            handle.restart(mark);
            handle
        });
        for writer in written.writers() {
            if let Some(journal) = &mut *writer.journal() {
                journal.restart();
            }
        }
        let side = (format.sink.side_files())
            .map(|side| side.skipping(written.side_files.load(Ordering::SeqCst)));
        let refusal = std::mem::take(&mut format.refusal);
        // The output's destination as the blocks have it.
        let mut output = XBlockSink::new(&mut format.sink, &written.report);
        let mut diagnostics = XCounted {
            inner: &mut *outputs.diagnostics,
            written: &written.diagnostics,
            archive: args.archive.as_ref(),
        };
        let mut html_posts = outputs.html_posts.as_deref_mut().map(|posts| XCounted {
            inner: posts,
            written: &written.html_posts,
            archive: None,
        });
        let mut restarted = ReportOutputs {
            other_outfmts: outputs.other_outfmts,
            formats: vec![FormatOutput {
                outfmt: format.outfmt,
                sink: output.block_sink(side.as_ref()),
                refusal,
            }],
            diagnostics: &mut diagnostics,
            later_warnings: outputs.later_warnings.as_deref_mut(),
            html_posts: html_posts
                .as_mut()
                .map(|posts| posts as &mut (dyn Write + Send)),
            hits: None,
            observer: None,
        };
        let result = search(&mut restarted);
        let refusal = restarted.formats.pop().map(|format| format.refusal);
        drop(restarted);
        // What was not made again: none after a whole report. The writes after it (the error's
        // message) are the run's own again.
        let mut left: io::Result<u64> = Ok(0);
        for writer in written.writers() {
            let journal = writer.journal().take().unwrap_or_default();
            left = left.and_then(|left| Ok(left + journal.left()?));
        }
        let stream = handle.map_or(Ok(0), |handle| handle.end_mark());
        let result = result.and_then(|()| Ok(output.flush()?));
        drop(output);
        outputs.formats[0].refusal = refusal.unwrap_or_default();
        let left = left? + stream?;
        result?;
        if left > 0 {
            anyhow::bail!(
                "LOSAT internal error: the search of all queries made {left} writes less (bytes and \
                 failures) than its query blocks before"
            );
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "x_hand_over_tests.rs"]
mod tests;
