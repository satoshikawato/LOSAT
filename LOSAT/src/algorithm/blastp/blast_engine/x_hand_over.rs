//! EXPERIMENT (LOSAT_X_BPQBLOCK): the hand-over of a `-db` run from the block search to the search
//! of all queries (`search_after_formatter`, DECISIONS X-166-1 and X-167-1).
//!
//! LOSAT refuses a report whose bytes it cannot tell to be NCBI's. A block's call decides that from
//! the loads of its own batches and the run's records of the blocks before, so it can refuse what
//! the search of all queries writes. Where a block's call ends in such a refusal, the run's state
//! goes back to that before its first block (`XRunStart::restart`) and the search of all queries
//! runs: a run refuses only what that search refuses. The bytes that the blocks wrote are the first
//! ones of that search's report and messages, which it leaves out (`XWrittenAgain`; the command
//! line's stream itself, `ReportHandle::leave_out`).
//!
//! Such a run has one output and neither hit records nor an observer (`x_query_block_plan`). Not
//! handed over: a run with `-export_search_strategy`, a failure that NCBI makes and a failed write
//! (`hands_over`).
//! No NCBI counterpart.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

use anyhow::Result;

use super::{database, ReportOutputs, ResolvedBlastpArgs, XBlockFailure};
use crate::api::local_blast::{FormatOutput, LaterPosts, OutputSink};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::cli::NativeError;
use crate::report::archive::{ArchiveHandle, ArchiveMark};
use crate::report::blast_xml2::SideFileSink;
use crate::report::ostream::{ReportHandle, WrittenMark};

/// What the blocks wrote to one of the run's writers.
#[derive(Default)]
pub(in crate::algorithm::blastp) struct XWritten {
    bytes: AtomicU64,
    /// Whether a write or a flush of the writer failed.
    failed: AtomicBool,
    /// The bytes, which those left out must equal.
    #[cfg(debug_assertions)]
    kept: std::sync::Mutex<Vec<u8>>,
}

impl XWritten {
    /// The result of a write of `buf`, counted.
    pub(in crate::algorithm::blastp) fn count(
        &self,
        _buf: &[u8],
        written: io::Result<usize>,
    ) -> io::Result<usize> {
        match written {
            Ok(accepted) => {
                self.bytes.fetch_add(accepted as u64, Ordering::Relaxed);
                #[cfg(debug_assertions)]
                self.kept.lock().unwrap().extend(&_buf[..accepted]);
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
/// the blocks wrote (`written`), are left out.
struct XWrittenAgain<'a> {
    inner: &'a mut (dyn Write + Send),
    written: &'a XWritten,
    left: u64,
    /// The archive that saves what `inner` writes (outfmt 11's diagnostics, `archive::DiagTee`):
    /// its messages hold the bytes left out too.
    archive: Option<&'a ArchiveHandle>,
}

impl<'a> XWrittenAgain<'a> {
    fn new(
        inner: &'a mut (dyn Write + Send),
        written: &'a XWritten,
        archive: Option<&'a ArchiveHandle>,
    ) -> Self {
        Self {
            inner,
            written,
            left: written.bytes.load(Ordering::Relaxed),
            archive,
        }
    }
}

impl Write for XWrittenAgain<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.left == 0 {
            return self.inner.write(buf);
        }
        let out = buf
            .len()
            .min(usize::try_from(self.left).unwrap_or(usize::MAX));
        #[cfg(debug_assertions)]
        {
            let kept = self.written.kept.lock().unwrap();
            let at = kept.len() - self.left as usize;
            assert_eq!(
                String::from_utf8_lossy(&kept[at..at + out]),
                String::from_utf8_lossy(&buf[..out]),
                "the search of all queries writes what the blocks wrote"
            );
        }
        self.left -= out as u64;
        if let Some(archive) = self.archive {
            archive.feed(&buf[..out]);
        }
        Ok(out)
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.left > 0 {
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
}

impl XRunWritten {
    /// The caller's receiver `side` of the side files, which counts them. One that fails is asked
    /// again for the same file by the search of all queries.
    pub(super) fn side_sink(&self, side: &SideFileSink) -> SideFileSink {
        side.counting(self.side_files.clone())
    }

    fn failed(&self) -> bool {
        [&self.report, &self.diagnostics, &self.html_posts]
            .iter()
            .any(|written| written.failed.load(Ordering::Relaxed))
    }
}

/// The state of a run before its first block, to which a hand-over goes back.
pub(super) struct XRunStart {
    database: database::RunMark,
    /// The output's stream and its place; `None`: another writer, or an `-out` not made yet.
    report: Option<(ReportHandle, WrittenMark)>,
    archive: Option<ArchiveMark>,
    later_warnings: Option<Vec<LaterPosts>>,
    /// Whether each report has written the posts of the `-html` registry.
    html_reported: Option<Vec<bool>>,
}

impl XRunStart {
    /// The start of a run that may be handed over (the module's comment); `None` for the others.
    pub(super) fn of_run(
        args: &ResolvedBlastpArgs,
        database: Option<&database::BlastpDatabase>,
        outputs: &ReportOutputs<'_>,
    ) -> Option<Self> {
        let database = database.filter(|_| args.strategy.is_none())?;
        debug_assert!(
            outputs.formats.len() == 1 && outputs.hits.is_none() && outputs.observer.is_none(),
            "a -db run in blocks has one output alone"
        );
        Some(XRunStart {
            database: database.run_mark(),
            report: outputs.formats[0].sink.report_handle().map(|handle| {
                let mark = handle.written_mark();
                (handle, mark)
            }),
            archive: args.archive.as_ref().map(ArchiveHandle::mark),
            later_warnings: outputs.later_warnings.as_deref().map(<[_]>::to_vec),
            html_reported: args.html.as_ref().map(|html| html.registry.reported()),
        })
    }

    /// Whether the blocks' end `error` is a refusal of LOSAT, which the search of all queries need
    /// not make: neither a failure of NCBI's (`NativeError`, `ErrorAfterBatchReports`,
    /// `XBlockFailure`) nor a failed write.
    pub(super) fn hands_over(&self, error: &anyhow::Error, written: &XRunWritten) -> bool {
        !(error.is::<XBlockFailure>()
            || error.is::<ErrorAfterBatchReports>()
            || NativeError::caught(error).is_some()
            || crate::report::ostream::ends_at_report_failure(error)
            || written.failed()
            || (self.report.as_ref()).is_some_and(|(handle, _)| handle.failed()))
    }

    /// The blocks wrote the whole run: nothing goes back.
    pub(super) fn done(self) {
        #[cfg(debug_assertions)]
        if let Some((handle, _)) = self.report {
            handle.drop_kept();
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
        if let (Some(warnings), Some(start)) =
            (outputs.later_warnings.as_deref_mut(), self.later_warnings)
        {
            warnings.clone_from_slice(&start);
        }
        if let (Some(html), Some(reported)) = (args.html.as_ref(), self.html_reported) {
            html.registry.restore_reported(reported);
        }
        let format = &mut outputs.formats[0];
        // An `-out` that the blocks made is left out from its first byte.
        let report = self
            .report
            .or_else(|| Some((format.sink.report_handle()?, WrittenMark::default())));
        if let Some((handle, mark)) = &report {
            handle.leave_out(*mark);
        }
        let side = (format.sink.side_files())
            .map(|side| side.skipping(written.side_files.load(Ordering::SeqCst)));
        let mut stdout = None;
        let mut again = None;
        let refusal = std::mem::take(&mut format.refusal);
        let sink = match &mut format.sink {
            OutputSink::Report(stream) => OutputSink::Report(stream),
            OutputSink::Out(out) => OutputSink::Out(out),
            other => {
                let inner: &mut (dyn Write + Send) = match other {
                    OutputSink::Writer(writer) | OutputSink::Files(writer, _) => &mut **writer,
                    OutputSink::Kept(kept) => &mut **kept,
                    _ => stdout.insert(io::BufWriter::new(io::stdout())),
                };
                let writer = again.insert(XWrittenAgain::new(inner, &written.report, None));
                match side {
                    Some(side) => OutputSink::Files(writer, side),
                    None => OutputSink::Writer(writer),
                }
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
        let mut left = diagnostics.left
            + html_posts.map_or(0, |posts| posts.left)
            + again.map_or(0, |again| again.left);
        if let Some((handle, _)) = report {
            left += handle.end_leaving_out();
        }
        outputs.formats[0].refusal = refusal.unwrap_or_default();
        result?;
        if let Some(mut stdout) = stdout {
            stdout.flush()?;
        }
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
mod tests {
    use super::*;

    /// A writer whose first write is refused.
    struct Fails;

    impl Write for Fails {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Err(io::Error::other("full"))
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    // The search of all queries leaves out what the blocks wrote, wherever that ends in its own
    // writes, and passes the rest on.
    #[test]
    fn the_bytes_of_the_blocks_are_left_out_once() {
        let whole = b"query 1\nquery 2\nquery 3\n";
        for before in [0, 3, 8, 11, 24] {
            let written = XRunWritten::default();
            let mut out = Vec::new();
            XCounted {
                inner: &mut out,
                written: &written.report,
            }
            .write_all(&whole[..before])
            .unwrap();
            assert!(!written.failed());
            let mut again = XWrittenAgain::new(&mut out, &written.report, None);
            for line in whole.chunks(8) {
                again.write_all(line).unwrap();
                again.flush().unwrap();
            }
            assert_eq!(again.left, 0, "{before} bytes before");
            assert_eq!(out, whole, "{before} bytes before");
        }
    }

    #[test]
    fn a_failed_write_of_the_blocks_is_noted() {
        let written = XRunWritten::default();
        let failed = XCounted {
            inner: &mut Fails,
            written: &written.diagnostics,
        }
        .write_all(b"x");
        assert!(failed.is_err() && written.failed());
    }
}
