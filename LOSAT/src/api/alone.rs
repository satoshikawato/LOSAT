//! The one owner of a format's run alone in a call of several formats (line RG-XT item X7-2h,
//! unit U1a): the command line writes one format per run, and where a call's shared search cannot
//! serve a format as its run alone does, the format is searched in a search of its own, by the
//! program's own search of the call's arguments (each program's `run_local_database` ends in
//! `ReportOutputs::search_spans_apart`, which holds them), so that its result is that run's.
//! Three such runs are made here:
//! - the split of the scope spans (`ReportOutputs::search_spans_apart`, `search_apart`): outfmt 5,
//!   whose scope NCBI's formatter keeps for the run, and the formats whose scope holds one query
//!   batch, searched apart where a later batch reads a record that meets an earlier batch's (line
//!   RG-XT item X7-2h V1), the call failing with the error of the formats' lowest place
//!   (`SpanCalls`, `CallPlace`);
//! - the error of a format's run alone where only that run decides it (`AloneStop`: BLASTP's later
//!   format whose batches' prefetch stops where the call's first format goes on), made by the
//!   search of that format alone (`ReportOutputs::alone_stop_errors`), its sink of the kind of the
//!   format's (`alone_sink`);
//! - the rerun of psiblast's archive (`-outfmt 11`) that shared another format's search of rounds
//!   and had to stop (`LOSAT_X_PSIARCH`, `BlastpArgs::archive_joins`), below.
//!
//! The joined search writes the archive round by round and stops it at the first round boundary
//! where the reads of the PSSM may differ from those of the archive's own run (`ArchiveDiverged`,
//! raised by the round driver, `blast_engine::psi_round::run_queries`). What it wrote until then is
//! the archive's own run's (the boundary's verdict is made before the next round's archive, whose
//! messages carry the boundary's reads), so the caller runs the archive alone and drops the bytes
//! already written (`SkippingWriter`, as many as `CountingWriter` counted; `rerun_archives`).
//!
//! The rerun is the archive's call alone, a call of `-outfmt 11` with the call's options, as the
//! command line runs each format in a run of its own:
//! - its search has no other format (`ReportOutputs::other_outfmts` empty): the call's refusal of
//!   a lookup's throw over all of its formats (`report::db_subject::FormatThrow::of_search`) is
//!   made by the searches that write the other formats, which ran before it; the archive looks no
//!   subject up (`FormatThrow::Unread`), so its run never ends at such a throw, and the other
//!   formats would only make its PSSM reads walk the subjects out of their order
//!   (`HitLoads::unordered`), where a read whose id another subject holds is refused that its own
//!   run makes;
//! - its command keeps every option of the call's and writes no PSSM file (`rerun_command`).
//!
//! The call's arguments are copied only for a format that takes its run alone (PLAN_X72H rule 4):
//! the later search of the split takes a copy only where the spans are searched apart, a run alone
//! of a format whose error is its own takes one only for such a format (BLASTP's search keeps the
//! call's arguments for it), and the archive's rerun takes the call's command only where an
//! archive stopped.
//!
//! No NCBI counterpart: NCBI's applications write one format per run.

use std::io::{self, Write};

use crate::cli::Commands;

/// The error of a joined archive that the round driver stopped (`FormatRefusal::FailsAlone`
/// stores it as the format's refusal; for one that fails the call, `FailsCall`, it is the call's
/// error): the archive's own run may differ from the shared search, so the caller runs the
/// archive alone (`archive_end`).
#[derive(Debug)]
pub struct ArchiveDiverged;

impl std::fmt::Display for ArchiveDiverged {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the archive's own run may differ from the shared search")
    }
}

impl std::error::Error for ArchiveDiverged {}

/// A writer that passes its bytes through and counts them.
pub struct CountingWriter<W: Write> {
    inner: W,
    written: u64,
}

impl<W: Write> CountingWriter<W> {
    /// Counts what is written to `inner`.
    pub fn new(inner: W) -> Self {
        CountingWriter { inner, written: 0 }
    }

    /// The bytes that `inner` accepted.
    pub fn written(&self) -> u64 {
        self.written
    }

    /// The writer that was counted.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl<W: Write> Write for CountingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let accepted = self.inner.write(buf)?;
        self.written += accepted as u64;
        Ok(accepted)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// A writer that drops its first `skip` bytes and passes the rest through: the archive's own run,
/// whose first bytes the joined search wrote already.
pub struct SkippingWriter<W: Write> {
    inner: W,
    skip: u64,
}

impl<W: Write> SkippingWriter<W> {
    /// Drops the first `skip` bytes written to it.
    pub fn new(inner: W, skip: u64) -> Self {
        SkippingWriter { inner, skip }
    }
}

impl<W: Write> Write for SkippingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.skip == 0 {
            return self.inner.write(buf);
        }
        let dropped = buf
            .len()
            .min(usize::try_from(self.skip).unwrap_or(usize::MAX));
        if dropped == buf.len() {
            self.skip -= dropped as u64;
            return Ok(dropped);
        }
        // The skip ends inside `buf`: it is spent only once the rest is taken, so a write of `buf`
        // again after an error of the inner writer (`write_all` after `Interrupted`) drops the
        // same bytes.
        let accepted = self.inner.write(&buf[dropped..])?;
        self.skip -= dropped as u64;
        Ok(dropped + accepted)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// How a joined archive ended.
#[derive(Debug)]
pub enum ArchiveEnd {
    /// The archive is whole: the shared search wrote all of it.
    Whole,
    /// The round driver stopped it (`ArchiveDiverged`) after `written` bytes: the caller runs it
    /// alone into a `SkippingWriter` of that many bytes.
    Diverged {
        /// The bytes the joined search wrote to the archive's writer.
        written: u64,
    },
    /// The archive failed on its own (an error of its report, such as `-subject`'s second
    /// round): the error is the call's, after the other formats of its search are whole.
    Failed(anyhow::Error),
}

/// Classifies the end of a joined archive: `refused` is the archive's
/// `FormatOutput::refusal.take_refused()` after the joined search, `written` the count of the
/// archive writer's `CountingWriter`.
pub fn archive_end(refused: Option<anyhow::Error>, written: u64) -> ArchiveEnd {
    match refused {
        None => ArchiveEnd::Whole,
        Some(error) if error.downcast_ref::<ArchiveDiverged>().is_some() => {
            ArchiveEnd::Diverged { written }
        }
        Some(error) => ArchiveEnd::Failed(error),
    }
}

/// The command of the rerun of the archive of a call whose command is `command` (psiblast's, or
/// blastp's arguments of a psiblast search; any other command is returned as it is): every option
/// is kept, as the options of the PSSM files change the archive (`-out_ascii_pssm` the PSSM it
/// saves, the saves their posts in its messages), but the run keeps none of its PSSM files
/// (`RunFiles::unkept`) and numbers them in streams of its own (`PssmVersions`). The call's PSSM
/// files are those that the search before the rerun wrote, as with `LOSAT_X_PSIARCH=0`, whose
/// call writes them in its one search: the rerun neither writes them again nor moves on the
/// numbers of `-save_each_pssm` or the state of the `-out_ascii_pssm` stream that the call's
/// command shares with its other searches.
pub fn rerun_command(command: Commands) -> Commands {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::RunFiles;
    match command {
        Commands::Psiblast(mut args) => {
            args.pssm_run_files = RunFiles::unkept();
            args.pssm_versions = PssmVersions::default();
            Commands::Psiblast(args)
        }
        Commands::Blastp(mut args) => {
            args.keep_no_pssm_files();
            Commands::Blastp(args)
        }
        other => other,
    }
}

#[cfg(test)]
#[path = "alone_tests.rs"]
mod tests;
