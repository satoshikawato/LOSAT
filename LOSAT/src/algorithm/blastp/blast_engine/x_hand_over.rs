//! EXPERIMENT (LOSAT_X_BPQBLOCK): the hand-over of a `-db` run from the block search to the search
//! of all queries (`search_after_formatter`, DECISIONS X-166-1 and X-168-1).
//!
//! LOSAT refuses a report whose bytes it cannot tell to be NCBI's. A block's call decides that from
//! the loads of its own batches and the run's records of the blocks before, so it can refuse what
//! the search of all queries writes. Where a block's call ends in such a refusal, the run's state
//! goes back to that before its first block (`XRunStart::restart`) and the search of all queries
//! runs: a run refuses only what that search refuses. The bytes that the blocks wrote are the first
//! ones of that search's report and messages, which it leaves out (`XWrittenAgain`; the command
//! line's stream itself, `ReportHandle::leave_out`). A hash compares them with those left out
//! (`report::left_out`): where they differ, the output takes nothing more and the run ends as a
//! LOSAT internal error (X-170-1).
//!
//! Such a run has one output and neither hit records nor an observer (`x_query_block_plan`). Its
//! search strategy (`-export_search_strategy`) keeps the requests that the blocks wrote
//! (`StrategyExport::restart`). Not handed over: a failure that NCBI makes and a run with a failed
//! write (`hands_over`), which ends as that failed write (`ends_as_failed_write`).
//! No NCBI counterpart.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

use anyhow::Result;

use super::{database, ReportOutputs, ResolvedBlastpArgs, XBlockFailure};
use crate::algorithm::blastp::x_query_blocks::XBlockSink;
use crate::api::local_blast::{FormatOutput, LaterPosts, OutputSink};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::cli::NativeError;
use crate::report::archive::strategy::{StrategyExport, StrategyMark};
use crate::report::archive::{ArchiveHandle, ArchiveMark};
use crate::report::blast_xml2::SideFileSink;
use crate::report::left_out::{self, LeavingOut, WrittenBytes};
use crate::report::ostream::{ReportHandle, WrittenMark};

/// What the blocks wrote to one of the run's writers.
#[derive(Default)]
pub(in crate::algorithm::blastp) struct XWritten {
    bytes: Mutex<WrittenBytes>,
    /// Whether a write or a flush of the writer failed.
    failed: AtomicBool,
}

impl XWritten {
    /// The result of a write of `buf`, counted.
    pub(in crate::algorithm::blastp) fn count(
        &self,
        buf: &[u8],
        written: io::Result<usize>,
    ) -> io::Result<usize> {
        match written {
            Ok(accepted) => {
                self.bytes
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .add(&buf[..accepted]);
                Ok(accepted)
            }
            Err(error) => self.note(Err(error)),
        }
    }

    /// The result of a write or a flush, noted where it failed.
    pub(in crate::algorithm::blastp) fn note<T>(&self, result: io::Result<T>) -> io::Result<T> {
        if matches!(&result, Err(error) if error.kind() != io::ErrorKind::Interrupted) {
            self.failed.store(true, Ordering::Relaxed);
        }
        result
    }
}

/// A writer of the run whose bytes the blocks count in `written`.
pub(super) struct XCounted<'a> {
    pub(super) inner: &'a mut (dyn Write + Send),
    pub(super) written: &'a XWritten,
}

impl Write for XCounted<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(buf);
        self.written.count(buf, written)
    }

    fn flush(&mut self) -> io::Result<()> {
        let flushed = self.inner.flush();
        self.written.note(flushed)
    }
}

/// A writer of the run in the search of all queries after a hand-over: the first bytes, those that
/// the blocks wrote, are left out (`LeavingOut`: where they differ, every write fails from there on).
struct XWrittenAgain<'a> {
    inner: &'a mut (dyn Write + Send),
    leaving: LeavingOut,
    /// The archive that saves what `inner` writes (outfmt 11's diagnostics, `archive::DiagTee`):
    /// its messages hold the bytes left out too.
    archive: Option<&'a ArchiveHandle>,
}

impl<'a> XWrittenAgain<'a> {
    fn new(
        inner: &'a mut (dyn Write + Send),
        written: &XWritten,
        archive: Option<&'a ArchiveHandle>,
    ) -> Self {
        Self {
            inner,
            leaving: LeavingOut::new(std::mem::take(
                &mut *written.bytes.lock().unwrap_or_else(PoisonError::into_inner),
            )),
            archive,
        }
    }
}

impl Write for XWrittenAgain<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if !self.leaving.drops_next() {
            return self.inner.write(buf);
        }
        let out = buf.len() - self.leaving.take(buf)?.len();
        if let Some(archive) = self.archive {
            archive.feed(&buf[..out]);
        }
        Ok(out)
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.leaving.drops_next() {
            return Ok(());
        }
        self.inner.flush()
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
    /// The caller's receiver `side` of the side files, which counts them.
    pub(super) fn side_sink(&self, side: &SideFileSink) -> SideFileSink {
        side.counting(self.side_files.clone(), self.side_failed.clone())
    }

    fn failed(&self) -> bool {
        [&self.report, &self.diagnostics, &self.html_posts]
            .iter()
            .any(|written| written.failed.load(Ordering::Relaxed))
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

    /// Whether a write of the report's stream, of a side file or of the strategy file failed, after
    /// which NCBI's run and the search of all queries go on to the end of the queries.
    fn write_failed(args: &ResolvedBlastpArgs, outputs: &ReportOutputs<'_>) -> bool {
        (outputs.formats[0].sink.report_handle()).is_some_and(|handle| handle.failed())
            || (args.strategy.as_ref()).is_some_and(StrategyExport::write_failed)
    }

    /// Whether the blocks' end `error` is a refusal after such a failed write. The search of all
    /// queries meets that failure too and ends well where it does not refuse, so the blocks' run
    /// ends well here: the end of the stream or of the strategy file makes the failed write of it
    /// (`ReportStream::end`, `strategy::end_run`: "BLAST failed to write output", exit status 6).
    pub(super) fn ends_as_failed_write(
        error: &anyhow::Error,
        args: &ResolvedBlastpArgs,
        outputs: &ReportOutputs<'_>,
    ) -> bool {
        Self::is_refusal(error) && Self::write_failed(args, outputs)
    }

    /// Whether the search of all queries takes the run over after the blocks' end `error`: a
    /// refusal, where no write failed.
    pub(super) fn hands_over(
        &self,
        error: &anyhow::Error,
        written: &XRunWritten,
        args: &ResolvedBlastpArgs,
        outputs: &ReportOutputs<'_>,
    ) -> bool {
        // Each program makes its `-out` before its search (`ReportOutputs::open_out`): what the
        // blocks wrote to a stream without a mark could not be left out.
        let marked = self.report.is_some() || outputs.formats[0].sink.report_handle().is_none();
        debug_assert!(marked, "the blocks made the report's stream");
        Self::is_refusal(error) && marked && !written.failed() && !Self::write_failed(args, outputs)
    }

    /// The blocks wrote the whole run: nothing goes back.
    pub(super) fn done(self) {
        if let Some((handle, _)) = self.report {
            handle.end_mark();
        }
    }

    /// The run's state goes back to its start, and `search` (the search of all queries) writes the
    /// run's `outputs` from there, without the bytes that the blocks wrote (`written`).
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
        if let Some((handle, mark)) = &self.report {
            handle.leave_out(*mark);
        }
        let side = (format.sink.side_files())
            .map(|side| side.skipping(written.side_files.load(Ordering::SeqCst)));
        let mut again = None;
        let refusal = std::mem::take(&mut format.refusal);
        // The output's destination as the blocks have it, which counts nothing more.
        let uncounted = XWritten::default();
        let streamed = matches!(format.sink, OutputSink::Report(_) | OutputSink::Out(_));
        let mut output = XBlockSink::new(&mut format.sink, &uncounted);
        let sink = if streamed {
            output.block_sink(None)
        } else {
            let writer = again.insert(XWrittenAgain::new(&mut output, &written.report, None));
            match side {
                Some(side) => OutputSink::Files(writer, side),
                None => OutputSink::Writer(writer),
            }
        };
        let archive = args.archive.as_ref();
        let mut diagnostics =
            XWrittenAgain::new(&mut *outputs.diagnostics, &written.diagnostics, archive);
        let mut html_posts = outputs
            .html_posts
            .as_deref_mut()
            .map(|posts| XWrittenAgain::new(posts, &written.html_posts, None));
        let mut restarted = ReportOutputs {
            other_outfmts: outputs.other_outfmts,
            formats: vec![FormatOutput {
                outfmt: format.outfmt,
                sink,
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
        // What was still to be left out: none after a whole report. The writes after it (the
        // error's message) are the run's own again.
        let mut left = 0;
        let mut differs = false;
        for writer in [Some(diagnostics), html_posts, again].into_iter().flatten() {
            left += writer.leaving.left();
            differs |= writer.leaving.differs();
        }
        if let Some((handle, _)) = self.report {
            match handle.end_leaving_out() {
                Ok(bytes) => left += bytes,
                Err(_) => differs = true,
            }
        }
        let result = result.and_then(|()| Ok(output.flush()?));
        drop(output);
        outputs.formats[0].refusal = refusal.unwrap_or_default();
        if differs {
            anyhow::bail!(left_out::DIFFERS);
        }
        result?;
        if left > 0 {
            anyhow::bail!(
                "LOSAT internal error: the search of all queries wrote {left} bytes less than its \
                 query blocks before"
            );
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "x_hand_over_tests.rs"]
mod tests;
