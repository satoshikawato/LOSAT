//! Local BLAST Search
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp
//!
//! This module provides the main entry point for running local BLAST searches, and the
//! output routing shared by every entry that runs through it (the CLI, web ABI v1 and
//! web ABI v2). A program routed through the shared entry exposes `run_local`, which
//! searches once and hands the result to every requested output.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use super::alone::{CallPlace, Diverging};
// The posts of the split of the scope spans, which the tests of the split read here.
#[cfg(test)]
use super::alone::{new_posts, Posted};
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::SubjectScores;
use crate::report::PairwiseHit;

/// What every program's `run_local` returns when its arguments name `-db` (no NCBI counterpart:
/// the caller contract of LOSAT's entries). `run_local` searches the caller's subject records; a
/// `-db` search runs through the program's `run_local_database` (`api::run::search_database`, or
/// the command line's `run`).
pub(crate) const RUN_LOCAL_DB_REFUSAL: &str =
    "-db (a database search) is run by run_local_database, not run_local";

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:106-111
pub use crate::algorithm::tblastx::blast_engine::run_local as run_local_tblastx;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:113-119
pub(crate) use crate::algorithm::tblastx::blast_engine::run_local_database as run_local_database_tblastx;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:128-133
pub use crate::algorithm::blastn::blast_engine::run_local as run_local_blastn;
pub(crate) use crate::algorithm::blastn::blast_engine::run_local_letters as run_local_letters_blastn;
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:191-197
pub(crate) use crate::algorithm::blastn::blast_engine::run_local_database as run_local_database_blastn;

// Re-export the pool of a run of several searches (`run_local` calls of one argv), which they
// share instead of building one each (no NCBI counterpart: NCBI's CLI searches once per run).
pub use crate::utils::threading::with_run_pool;

// Re-export BLASTP run function
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:167-299
pub use crate::algorithm::blastp::blast_engine::run_local as run_local_blastp;
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:194-199
pub(crate) use crate::algorithm::blastp::blast_engine::run_local_database as run_local_database_blastp;

// Re-export the TBLASTN entry
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:289-301
pub use crate::algorithm::tblastn::run_local as run_local_tblastn;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:189-193
pub(crate) use crate::algorithm::tblastn::run_local_database as run_local_database_tblastn;

// Re-export BLASTX's shared entry (web ABI v2).
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
pub use crate::algorithm::blastx::run_local as run_local_blastx;
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-200
pub(crate) use crate::algorithm::blastx::run_local_database as run_local_database_blastx;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68-93
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3441-3443
/// Where one requested output format is written.
#[non_exhaustive]
pub enum OutputSink<'a> {
    /// Standard output, buffered (the CLI without `-out`, NCBI's default `-`).
    Stdout,
    /// A file named by `-out`. A run sees it as `Kept` (`ReportOutputs::run_records`): the file is
    /// created where the run first writes it and kept until the run ends, and the sinks of a run
    /// that name one file write it through one handle, in the order written (`KeptFile`). A run
    /// one of whose writes of the file failed, its last flush at the run's end included, ends
    /// with "BLAST failed to write output", exit status 6, as the `-out` file of `run_to_file`
    /// (`OutFile::end`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A); a run that failed for
    /// another reason keeps its error.
    File(&'a Path),
    /// A writer provided by the caller. It is not buffered here, so that every byte a
    /// formatter has written reaches it before each `FormatObserver` call.
    Writer(&'a mut (dyn Write + Send)),
    /// The `-out` file of the library's `run_to_file`, made where the command line makes its
    /// `-out` (`ReportOutputs::open_out`); otherwise as `Writer`.
    Out(&'a mut OutFile),
    /// A writer provided by the caller, as `Writer`, and the caller's receiver of the side files
    /// of outfmt 13 and 14 (a caller without files: LOSAT Web). The writer gets the master file,
    /// the receiver each side file, named as next to the receiver's `-out`
    /// (`SideFileSink::out`), which the format takes as its `-out`: its XInclude check passes.
    /// For any other format it is `Writer`.
    Files(
        &'a mut (dyn Write + Send),
        crate::report::blast_xml2::SideFileSink,
    ),
    /// A `File` sink while a run writes it (`ReportOutputs::run_records`, `KeptFile`).
    Kept(&'a mut KeptFile),
    /// The command line's report stream (`-out` or standard output), which writes as NCBI's
    /// stream does (`report::ostream::ReportStream`); otherwise as `Writer`.
    Report(&'a mut crate::report::ostream::ReportStream),
}

impl OutputSink<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3478-3480
    // NCBI opens the `-out` stream while it processes the arguments, before the search. A
    // library `File` sink is created where its run first opens it (`KeptFile`): with outfmt 0 to
    // 4 at the prolog, before the search, where every program writes it; otherwise with the report.
    /// Opens the sink for writing the report. A run opens a `File` sink as its `KeptFile`
    /// (`Kept`; every program's run goes through `ReportOutputs::run_records`), never as itself.
    ///
    /// In a library call with a signal the writer stops with the search (`StoppingWriter`).
    pub(crate) fn open(&mut self) -> io::Result<Box<dyn Write + '_>> {
        let writer: Box<dyn Write + '_> = match self {
            OutputSink::Stdout => Box::new(BufWriter::new(io::stdout())),
            OutputSink::File(_) => {
                unreachable!("a File sink is opened as its run's KeptFile (run_records)")
            }
            OutputSink::Writer(writer) | OutputSink::Files(writer, _) => Box::new(&mut **writer),
            OutputSink::Out(out) => Box::new(&mut **out),
            OutputSink::Kept(kept) => Box::new(kept.open()?),
            OutputSink::Report(stream) => Box::new(&mut **stream),
        };
        Ok(match crate::utils::stop::current() {
            Some(signal) => Box::new(crate::utils::stop::StoppingWriter::new(writer, signal)),
            None => writer,
        })
    }

    /// The command line's report stream behind the sink (`OutputSink::Report`), or the `-out`
    /// stream of `run_to_file` (`OutputSink::Out`, `OutFile::report_handle`), which takes NCBI's
    /// regions and flushes (`report::ostream::ReportWrite`).
    pub(crate) fn report_handle(&self) -> Option<crate::report::ostream::ReportHandle> {
        match self {
            OutputSink::Report(stream) => Some(stream.handle()),
            OutputSink::Out(out) => out.report_handle(),
            _ => None,
        }
    }

    /// The caller's receiver of the side files of outfmt 13 and 14 (`OutputSink::Files`).
    pub fn side_files(&self) -> Option<&crate::report::blast_xml2::SideFileSink> {
        match self {
            OutputSink::Files(_, sink) => Some(sink),
            _ => None,
        }
    }

    /// Whether the output is a writer of the caller (`Writer` or `Files`), or the `-out` file of
    /// `run_to_file`, which is written as one (`Out`).
    pub(crate) fn is_writer(&self) -> bool {
        matches!(
            self,
            OutputSink::Writer(_)
                | OutputSink::Files(..)
                | OutputSink::Out(_)
                | OutputSink::Report(_)
        )
    }

    /// Whether the output is a file that the call creates (`File`, or `Kept` while a run writes
    /// it), not a stream or a writer of the caller.
    pub(crate) fn is_file(&self) -> bool {
        matches!(self, OutputSink::File(_) | OutputSink::Kept(_))
    }

    /// The same sink, borrowed for a view of the outputs (`ViewParts::view`, and the views of the
    /// searches of `api::alone`).
    pub(super) fn reborrow(&mut self) -> OutputSink<'_> {
        match self {
            OutputSink::Stdout => OutputSink::Stdout,
            OutputSink::File(path) => OutputSink::File(path),
            OutputSink::Writer(writer) => OutputSink::Writer(&mut **writer),
            OutputSink::Out(out) => OutputSink::Out(out),
            OutputSink::Report(stream) => OutputSink::Report(stream),
            OutputSink::Files(writer, side) => OutputSink::Files(&mut **writer, side.clone()),
            OutputSink::Kept(kept) => OutputSink::Kept(kept),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3478-3480 (cited at
// `OutputSink::open`): NCBI's one `-out` stream for the whole run.
/// The file of a library `File` sink while a run writes it (`OutputSink::Kept`,
/// `ReportOutputs::run_records`): created at the run's first `open` (or, through the block search
/// of BLASTP, `XBlockSink`, at its first write or flush) and kept until the run ends, so that what
/// the run writes before the search (the outfmt 0 to 4 prolog of every program, `PrintProlog`)
/// and its reports go to one file, in order. The sinks of a run that name one file share it
/// (`KeptFile::of`): the file holds what each of them writes, in the order written, as NCBI's one
/// `-out` stream holds a run's. Each `open` ends as the file of an `open` that created it ended:
/// what it wrote reaches the file when it is dropped (`KeptOpen`). The run's end checks the
/// file's last flush and every write before it (`KeptFile::end`, `ReportOutputs::with_kept_files`).
pub struct KeptFile {
    /// The file and its path, shared by the sinks of the run that name it.
    shared: std::sync::Arc<std::sync::Mutex<KeptState>>,
}

/// The file of a `KeptFile`: its path and, from the first write on, the file.
struct KeptState {
    path: std::path::PathBuf,
    /// The path's folder resolved (`kept_key`), which tells the sinks that name one file.
    key: std::path::PathBuf,
    file: Option<BufWriter<File>>,
    /// Whether a write or flush of the file failed (its creation included), returned to the
    /// run or not (`KeptOpen`'s drop): the run's end reports it (`KeptFile::end`).
    failed: bool,
}

/// The error of a failed write or flush of a `KeptFile` (not of its creation), which the run
/// returns where a formatter passes it on: the run's end reports it as the file's failure,
/// "BLAST failed to write output" (`ReportOutputs::with_kept_files`), not as the run's own error.
/// It holds the device's error, whose kind and text it keeps.
#[derive(Debug)]
struct KeptWriteFailure(io::Error);

impl KeptWriteFailure {
    /// `error` of a write or flush of the file, marked as the file's failure.
    fn of(error: io::Error) -> io::Error {
        io::Error::new(error.kind(), KeptWriteFailure(error))
    }

    /// Whether the run's error `error` is a `KeptFile`'s failed write or flush, anywhere in its
    /// chain.
    fn is_in(error: &anyhow::Error) -> bool {
        error.chain().any(|cause| {
            cause
                .downcast_ref::<io::Error>()
                .and_then(io::Error::get_ref)
                .is_some_and(|inner| inner.is::<KeptWriteFailure>())
        })
    }
}

impl std::fmt::Display for KeptWriteFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.0, f)
    }
}

impl std::error::Error for KeptWriteFailure {}

/// The key by which the sinks of a run share a file (`KeptFile::of`): the path with its folder
/// resolved (`fs::canonicalize`: its `.` and `..` parts and its links), so that `out.txt` and
/// `./out.txt` name one file; the path as given where the folder cannot be resolved (it does not
/// exist, and the file cannot be created).
pub(super) fn kept_key(path: &Path) -> std::path::PathBuf {
    let folder = match path.parent() {
        Some(folder) if !folder.as_os_str().is_empty() => folder,
        _ => Path::new("."),
    };
    match (std::fs::canonicalize(folder), path.file_name()) {
        (Ok(folder), Some(name)) => folder.join(name),
        _ => path.to_path_buf(),
    }
}

impl KeptFile {
    /// The kept file of `path` for a run whose sinks before it have the kept files `before`:
    /// theirs where one names the same file (`kept_key`), else a new one.
    fn of(path: &Path, before: &[Option<KeptFile>]) -> Self {
        let key = kept_key(path);
        let shared = before
            .iter()
            .flatten()
            .find(|kept| kept.state().key == key)
            .map(|kept| std::sync::Arc::clone(&kept.shared));
        KeptFile {
            shared: shared.unwrap_or_else(|| {
                std::sync::Arc::new(std::sync::Mutex::new(KeptState {
                    path: path.to_path_buf(),
                    key,
                    file: None,
                    failed: false,
                }))
            }),
        }
    }

    fn state(&self) -> std::sync::MutexGuard<'_, KeptState> {
        // A panic while a write held the lock leaves the buffer as the write left it.
        self.shared
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// `write` on the file, created at the first call. A failure is recorded
    /// (`KeptState::failed`), and that of `write` is returned as the file's
    /// (`KeptWriteFailure`); a write that was interrupted is no failure (`write_all` retries it).
    fn with_file<R>(
        &self,
        write: impl FnOnce(&mut BufWriter<File>) -> io::Result<R>,
    ) -> io::Result<R> {
        let mut state = self.state();
        let state = &mut *state;
        let file = match &mut state.file {
            Some(file) => file,
            None => match File::create(&state.path) {
                Ok(file) => state.file.insert(BufWriter::new(file)),
                Err(error) => {
                    state.failed = true;
                    return Err(error);
                }
            },
        };
        match write(file) {
            Err(error) if error.kind() != io::ErrorKind::Interrupted => {
                state.failed = true;
                Err(KeptWriteFailure::of(error))
            }
            result => result,
        }
    }

    /// The end of the run's writes of the file, before it is dropped (whose flush cannot report
    /// an error): what its buffer holds is written, and `false` when a write or flush of the file
    /// failed, this one or one before (`KeptState::failed`). A file never made is not made here.
    fn end(&self) -> bool {
        let mut state = self.state();
        let state = &mut *state;
        if let Some(file) = &mut state.file {
            if file.flush().is_err() {
                state.failed = true;
            }
        }
        !state.failed
    }

    /// The file for one `OutputSink::open`, created at the first.
    fn open(&mut self) -> io::Result<KeptOpen<'_>> {
        self.with_file(|_| Ok(()))?;
        Ok(KeptOpen(self))
    }
}

impl Write for KeptFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.with_file(|file| file.write(buf))
    }

    fn flush(&mut self) -> io::Result<()> {
        self.with_file(BufWriter::flush)
    }
}

/// One `OutputSink::open` of a `KeptFile`, which flushes the file when it is dropped, as the
/// buffered file of an `open` that created it did.
struct KeptOpen<'k>(&'k mut KeptFile);

impl Write for KeptOpen<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

impl Drop for KeptOpen<'_> {
    fn drop(&mut self) {
        // As `BufWriter`'s drop, the error is not returned here: the file records it
        // (`KeptFile::with_file`), and the run's end reports it (`KeptFile::end`).
        let _ = self.0.flush();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3478-3480
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-916 (cited at
// `ReportOutputs::finish_archive`): `PrintErrorArchive` opens `-out` for the error archive of an
// error that came before the argument handling opened it.
/// The `-out` file of the library's `run_to_file` (`OutputSink::Out`). It is made where the
/// command line makes `-out`: each program's entry calls `ReportOutputs::open_out` after it has
/// read the subjects (or the taxid or seqid list of `-db`) and before it processes the options,
/// so an error after that point leaves the file empty and an error before it leaves no file, as on
/// the command line. The first write makes it too: the error archive of an earlier error (outfmt
/// 11, `ReportOutputs::finish_archive`), as NCBI's `PrintErrorArchive` opens `-out`. A making that
/// failed is not tried again. The file is written through the command line's `-out` stream of the
/// format (`report::ostream::ReportStream::of_library_file`: NCBI's buffer, regions and flushes),
/// whose posts are the call's diagnostics in the command line's order (`Posts`), and the call's
/// run ends it as the command line's run ends its `-out` (`OutFile::finish`).
pub struct OutFile {
    path: std::path::PathBuf,
    /// The application's name in NCBI's posts.
    app: &'static str,
    /// The file's `-outfmt` value.
    outfmt: String,
    /// The posts of the file's stream, until the call's diagnostics take them.
    posts: Posts,
    state: OutState,
}

/// Whether `OutFile` has been made.
enum OutState {
    Unmade,
    Made {
        stream: crate::report::ostream::ReportStream,
        /// Whether `OutFile::finish` ended it.
        ended: bool,
    },
    Failed,
}

impl OutFile {
    /// The file `path` of a search (`cli::create_out_file`), the application `app`, that writes
    /// the report of `outfmt`, not made yet.
    pub(crate) fn new(path: &Path, app: &'static str, outfmt: &str) -> Self {
        OutFile {
            path: path.to_path_buf(),
            app,
            outfmt: outfmt.to_owned(),
            posts: Posts::default(),
            state: OutState::Unmade,
        }
    }

    /// The posts that the file's stream makes (`PostsFirst` writes them to the call's
    /// diagnostics).
    pub(crate) fn posts(&self) -> Posts {
        self.posts.clone()
    }

    /// Makes the file as the command line makes `-out` (`cli::create_out_file`), once, behind the
    /// command line's `-out` stream of the format (`ReportStream::of_library_file`).
    pub(crate) fn make(&mut self) -> anyhow::Result<()> {
        match self.state {
            OutState::Unmade => match crate::cli::create_out_file(&self.path) {
                Ok(file) => {
                    // No strategy file comes before the report: the library refuses
                    // `-export_search_strategy` (`search::file_options`).
                    self.state = OutState::Made {
                        stream: crate::report::ostream::ReportStream::of_library_file(
                            file,
                            self.app,
                            &self.outfmt,
                            Box::new(self.posts.clone()),
                        ),
                        ended: false,
                    };
                    Ok(())
                }
                Err(error) => {
                    self.state = OutState::Failed;
                    Err(error)
                }
            },
            OutState::Made { .. } => Ok(()),
            // After a failed attempt: `create_out_file`'s error again, which is the same for every
            // failure of it.
            OutState::Failed => Err(crate::cli::inaccessible("out", &self.path)),
        }
    }

    /// The file's stream, which takes NCBI's regions and flushes, once the file is made
    /// (`OutputSink::report_handle`).
    pub(crate) fn report_handle(&self) -> Option<crate::report::ostream::ReportHandle> {
        match &self.state {
            OutState::Made { stream, .. } => Some(stream.handle()),
            OutState::Unmade | OutState::Failed => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    /// The end of the call's run, `result` being its result, as the command line's run ends its
    /// `-out` stream (`ReportStream::finish`). A file not made has nothing to end.
    /// The file ends once: the error archive after the run's end is written on the ended stream
    /// (`ReportOutputs::finish_archive`), as the command line's.
    pub(crate) fn finish(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        match &mut self.state {
            OutState::Made { stream, ended } if !*ended => {
                *ended = true;
                stream.finish(result)
            }
            OutState::Made { .. } | OutState::Unmade | OutState::Failed => result,
        }
    }

    /// The end of the call's run after its error archive (`ReportOutputs::end_out`), as the
    /// command line's run ends its `-out` stream (`ReportStream::end`): ended first if it was not
    /// (`finish`), and a run that ended well but whose writes of the file failed ends with "BLAST
    /// failed to write output", exit status 6 (Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    pub(crate) fn end(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        let result = self.finish(result);
        match &mut self.state {
            OutState::Made { stream, .. } => stream.end(result),
            OutState::Unmade | OutState::Failed => result,
        }
    }
}

impl Write for OutFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if matches!(self.state, OutState::Unmade) {
            self.make().map_err(io::Error::other)?;
        }
        match &mut self.state {
            OutState::Made { stream, .. } => stream.write(buf),
            _ => Err(io::Error::other("the -out file could not be made")),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.state {
            OutState::Made { stream, .. } => stream.flush(),
            _ => Ok(()),
        }
    }
}

/// The posts of NCBI's that the `-out` stream of `run_to_file` makes while its report is written
/// (`OutFile`), which the command line writes to its standard error, until the call's diagnostics
/// take them (`PostsFirst`).
#[derive(Clone, Default)]
pub(crate) struct Posts(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl Posts {
    fn take(&self) -> Vec<u8> {
        std::mem::take(
            &mut *self
                .0
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        )
    }
}

impl Write for Posts {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The call's diagnostics `inner`, which take the `-out` stream's posts so far (`Posts`) before
/// each of their own writes and at `drain`: the posts keep their place among the call's messages,
/// as on the command line's standard error.
pub(crate) struct PostsFirst<'a> {
    posts: Posts,
    inner: &'a mut (dyn Write + Send),
}

impl<'a> PostsFirst<'a> {
    pub(crate) fn new(posts: Posts, inner: &'a mut (dyn Write + Send)) -> Self {
        PostsFirst { posts, inner }
    }

    /// Writes the posts made so far.
    pub(crate) fn drain(&mut self) -> io::Result<()> {
        let posts = self.posts.take();
        if posts.is_empty() {
            return Ok(());
        }
        self.inner.write_all(&posts)
    }
}

impl Write for PostsFirst<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.drain()?;
        self.inner.write(buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        self.drain()?;
        self.inner.write_all(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.drain()?;
        self.inner.flush()
    }
}

/// The report of the `-outfmt` value `outfmt` (`None` for a value that NCBI's reading refuses):
/// `FormatOutput::report_format`'s, and blastp's of a format as its writer reads the subjects
/// (`BlastpReport::read_outfmt`).
pub(crate) fn report_format_of(
    outfmt: impl AsRef<[u8]>,
) -> Option<crate::blastinput::app::ReportFormat> {
    use crate::blastinput::app::{parse_formatting_string, ReportFormat};
    parse_formatting_string(outfmt)
        .ok()
        .and_then(|choice| ReportFormat::from_number(choice.number))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
/// One requested output: an `-outfmt` value, parsed and validated by the program exactly
/// as on the command line, where to write it, and what LOSAT's refusal of its report does.
pub struct FormatOutput<'a> {
    pub outfmt: &'a [u8],
    pub sink: OutputSink<'a>,
    pub refusal: FormatRefusal,
}

/// What an error of one format's report does (`FormatRefusal::check`), the error that the command
/// line's run of that format alone stops with: LOSAT's refusals that a program's check of the
/// format makes before the report's rows (the `-db` list's counts that the prolog of outfmt 0 to 4
/// prints where NCBI's sums overflow, `common::database::check_formats_report_sums`, every
/// program; BLASTP's subject title of punctuation in outfmt 0 to 4; BLASTX's subject of empty rows
/// that the mapper rewrites, `blastx::empty_rows::refuse_mapped_without_scores`), and every error
/// that ends the format's report in its middle (LOSAT's refusals there, such as a tabular row at
/// which NCBI stops, `report::tabular::row_stop_end`, every program, and the `-sorthits` total
/// that NCBI pads without end, `report::pairwise::SortColumnRefusal::Total`, and NCBI's errors of the
/// format alone, such as BLASTX's `Row is empty` in outfmt 0): each program passes the result of
/// each format's report, of each query batch where it writes them batch by batch, to its format's
/// `check`.
#[derive(Debug, Default)]
pub enum FormatRefusal {
    /// The error fails the call: the command line's one format, the library's reports.
    #[default]
    FailsCall,
    /// The error fails this format alone: the call writes no more of its report and writes the
    /// other formats (LOSAT Web's formats that the argv does not ask for, docs/web/abi_v2.md §7);
    /// an archive (outfmt 11) ends with the error archive of its own refusal, as its run alone
    /// does, whatever the call's result (`ReportOutputs::finish_archive`). What the call wrote of
    /// it (outfmt 0's prolog to a writer before the search, the rows before the error, those of
    /// BLASTX's earlier query batches, an archive's error archive) is the caller's to drop.
    FailsAlone,
    /// The error of a format that failed alone. One that `check` made carries the place of its
    /// refusal in the order of the process's refusals inside it (`OrderedRefusal`), which the
    /// methods below take off.
    Refused(anyhow::Error),
    /// `FailsCall` of a format of a call whose searches take the formats that fail it in another
    /// order than the call's (`ReportOutputs::search_apart`, `api::run`'s searches of its groups,
    /// `SpanCalls`): the error fails the call as `FailsCall`'s, and `check`
    /// notes it with the format's place in the call (`CallPlace`), by which the call takes, of its
    /// searches' errors, that of the formats' lowest place. The call gives the format the refusal
    /// it had back after the search; a caller never sees it.
    #[doc(hidden)]
    FailsCallAt(CallPlace),
    /// `FailsCall`, `FailsCallAt` or `FailsAlone` of a format of a call of several formats in the
    /// call's shared search (`ReportOutputs::search_formats_alone`, `api::alone`): an error of the
    /// format diverges it (`Diverged`): the format writes no more, the search goes on for the
    /// others, and the format's run alone decides it after the search (line RG-XT item X7-2h,
    /// PLAN_X72H rule 2). The call gives the format its own refusal back after the search; a
    /// caller never sees it.
    #[doc(hidden)]
    Diverges(Diverging),
    /// A format of a call's shared search that an error diverged (`Diverges`): it writes no more
    /// (`refused`), and its run alone after the search makes its bytes, its posts and its error
    /// (`api::alone`). The call gives the format its own refusal back after its run alone.
    #[doc(hidden)]
    Diverged(Diverging),
    /// `FailsCall` of the one format of a format's run alone in a call of several formats
    /// (`api::alone`, after the call's shared search): an error fails that run, as `FailsCall`'s.
    /// Its mark names the format's place in the call: the run alone of the call's first format
    /// writes the call's strategy file after what the shared search wrote of it
    /// (`ReportOutputs::run_records`, `strategy::CallStrategy`). A caller never sees it.
    #[doc(hidden)]
    FailsCallAlone(Diverging),
    /// A format of psiblast that the running line of a query's rounds does not write
    /// (`psi_round::LineMask`), whose own line does: it writes nothing in that line's calls
    /// (`refused`), but its run has not stopped: the mask gives the format its own refusal back
    /// after the line. A caller never sees it.
    #[doc(hidden)]
    OtherLine,
}

/// The count of the formats that failed alone so far in the process (`FormatRefusal::check`): the
/// order of the refusals, by which a caller of several formats that fail alone takes the error
/// that the first of them failed with (`take_refusal`; the joined archives of `api::run`, whose
/// own search, under `LOSAT_X_PSIARCH=0`, stops at the first). It starts at 1: 0 is the place of a
/// refusal that the caller made before the call (a `Refused` that `check` did not make).
static REFUSALS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);

/// The error of a format that `FormatRefusal::check` refused, with the place of the refusal in
/// the order of the process's refusals (`REFUSALS`). It is made only where a format fails alone,
/// so the variant keeps the size of the error that it holds and the formats of a call that fails
/// nothing do no work for the order.
struct OrderedRefusal {
    order: u64,
    error: anyhow::Error,
}

impl std::fmt::Debug for OrderedRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Debug::fmt(&self.error, f)
    }
}

impl std::fmt::Display for OrderedRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.error, f)
    }
}

impl std::error::Error for OrderedRefusal {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.error.source()
    }
}

impl FormatRefusal {
    /// `checked`, a check of the format's report before its rows or the result of (a query batch
    /// of) its report (`Err`: the error that stops the format): `Ok(true)` where the report is
    /// written, `Ok(false)` where it is not (the format fails alone, now or earlier: `Refused`
    /// keeps the first error), and the error itself where it fails the call.
    ///
    /// A refusal made before and given to this check (`query_bioseq::HeldRefusals`, whose walks
    /// make the refusals of a call's formats and `apply_alone` gives them to the formats) keeps
    /// its place in the order of the refusals: it is not ordered again, so that `refused_error`
    /// gives its own error.
    ///
    /// In a call's shared search (`Diverges`) an error diverges the format (`Diverged`,
    /// `Ok(false)`): the shared search cannot tell that it is the error of the format's run alone,
    /// whose run alone after the search decides it (`api::alone`), but for an error of the
    /// format's own writer with which its run alone ends alike (`AloneExact`, PLAN_X72H rule 5),
    /// and an error after a failed write of the caller's writer of the format
    /// (`Diverging::sink_failed`: its run alone writes into that writer after the same bytes),
    /// which fails the call at the format's place (`Diverging::fail_call`) or the format alone
    /// (`Refused`), as without the divergence. A joined archive that the round driver stopped
    /// (`api::alone::ArchiveDiverged`) fails alone so too, for `api::alone::joined_ends`. The mark
    /// of an `AloneExact` error is taken off here (`AloneExact::take`): a check gives back or keeps
    /// the error as its writer raised it.
    ///
    /// Once the caller of a library call asked to stop, an error ends the call, whatever the
    /// format's refusal does: it may be a write that the stop failed (`utils::stop::StoppingWriter`),
    /// which is no error of the format, and no other format is to be written.
    pub(crate) fn check(&mut self, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        let (checked, own) = match checked {
            Ok(()) => (Ok(()), false),
            Err(error) => {
                crate::utils::stop::check()?;
                let (error, own) = AloneExact::take(error);
                let own = own
                    || matches!(
                        &*self,
                        FormatRefusal::Diverges(diverging) if diverging.sink_failed()
                    );
                (Err(error), own)
            }
        };
        match (checked, &*self) {
            (
                _,
                FormatRefusal::Refused(_) | FormatRefusal::Diverged(_) | FormatRefusal::OtherLine,
            ) => Ok(false),
            (Ok(()), _) => Ok(true),
            (Err(error), FormatRefusal::FailsCall | FormatRefusal::FailsCallAlone(_)) => Err(error),
            (Err(error), FormatRefusal::FailsCallAt(place)) => {
                place.note(&error);
                Err(error)
            }
            (Err(error), FormatRefusal::Diverges(diverging)) if own && diverging.fails_call() => {
                diverging.fail_call();
                Err(error)
            }
            // A format that fails alone at its own error, at a joined archive's stop, or at a
            // refusal that a walk's copy of this check already made so (`OrderedRefusal`:
            // `query_bioseq::HeldRefusals` copies `Diverges`, and holds the mark of a divergence,
            // `Diverging::mark`, else such a refusal) fails alone.
            (Err(error), FormatRefusal::Diverges(diverging))
                if !diverging.fails_call()
                    && (own
                        || error.is::<super::alone::ArchiveDiverged>()
                        || error.is::<OrderedRefusal>()) =>
            {
                *self = FormatRefusal::FailsAlone;
                self.check(Err(error))
            }
            (Err(_), FormatRefusal::Diverges(diverging)) => {
                let diverged = diverging.diverge();
                *self = FormatRefusal::Diverged(diverged);
                Ok(false)
            }
            (Err(error), FormatRefusal::FailsAlone) if error.is::<OrderedRefusal>() => {
                *self = FormatRefusal::Refused(error);
                Ok(false)
            }
            (Err(error), FormatRefusal::FailsAlone) => {
                let order = REFUSALS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                *self = FormatRefusal::Refused(anyhow::Error::new(OrderedRefusal { order, error }));
                Ok(false)
            }
        }
    }

    /// Whether the format failed alone (`Refused`), or diverged in a call's shared search
    /// (`Diverged`): the call writes no more of its report (`FailsAlone`); or another line of the
    /// query's rounds writes it (`OtherLine`): the running line writes nothing of it.
    pub(crate) fn refused(&self) -> bool {
        matches!(
            self,
            FormatRefusal::Refused(_) | FormatRefusal::Diverged(_) | FormatRefusal::OtherLine
        )
    }

    /// Whether the format ends in its run alone after a call's shared search whose run ends with
    /// `result` (`api::alone`): an error diverged it (`Diverged`), or the run's error is the shared
    /// search's own, which diverges it (`Diverges`, `Diverging::diverged_by`). The shared search
    /// writes nothing of it at the run's end (the BLAST archive's error archive, `finish_archive`):
    /// its run alone writes its end after the bytes that the shared search wrote before, also
    /// where the call fails before that run, for an archive that fails the call
    /// (`ReportOutputs::end_rest_alone`).
    pub(crate) fn ends_alone(&self, result: &anyhow::Result<()>) -> bool {
        match (self, result) {
            (FormatRefusal::Diverged(_), _) => true,
            (FormatRefusal::Diverges(diverging), Err(error)) => diverging.diverged_by(error),
            _ => false,
        }
    }

    /// The position of the first of `refusals` (those of a call's formats, in their order) that the
    /// running search still writes (not `refused`): the lead, which writes the search's posts to
    /// the diagnostics and whose receiver copies what its own reports write there
    /// (`later_receivers`). A diverged format is not one: its run alone makes its posts.
    pub(crate) fn first_written<'r>(
        refusals: impl IntoIterator<Item = &'r FormatRefusal>,
    ) -> Option<usize> {
        refusals.into_iter().position(|refusal| !refusal.refused())
    }

    /// Whether an error of the format fails the call (`FailsCall`, `FailsCallAt` of a format of a
    /// call whose formats are searched apart, and `FailsCallAlone` of a format's run alone):
    /// `check` gives the error back.
    pub(crate) fn fails_call(&self) -> bool {
        matches!(
            self,
            FormatRefusal::FailsCall
                | FormatRefusal::FailsCallAt(_)
                | FormatRefusal::FailsCallAlone(_)
        )
    }

    /// The error of a format that failed alone (`Refused`), before the caller takes it.
    pub(crate) fn refused_error(&self) -> Option<&anyhow::Error> {
        match self {
            FormatRefusal::Refused(error) => Some(
                error
                    .downcast_ref::<OrderedRefusal>()
                    .map_or(error, |ordered| &ordered.error),
            ),
            _ => None,
        }
    }

    /// The refusal of a format that failed alone, taken by the caller after the call.
    pub fn take_refused(&mut self) -> Option<anyhow::Error> {
        self.take_refusal().map(|(_, error)| error)
    }

    /// `take_refused` with the place of the refusal in the order of the process's refusals (0 for
    /// one that the caller made before the call): of several formats of a call that failed alone,
    /// the first failed with the error of the least.
    pub(crate) fn take_refusal(&mut self) -> Option<(u64, anyhow::Error)> {
        match std::mem::take(self) {
            FormatRefusal::Refused(error) => Some(match error.downcast::<OrderedRefusal>() {
                Ok(OrderedRefusal { order, error }) => (order, error),
                Err(error) => (0, error),
            }),
            other => {
                *self = other;
                None
            }
        }
    }

    /// Whether every one of `refusals`, those of a call's formats, has failed alone (`refused`),
    /// at this point of the call or before: each format's run alone ended with its refusal there,
    /// so the call writes, reads and searches nothing more (line RG item X7-2h, review RV2H-1 A3).
    /// In a line of psiblast's rounds the formats of the other lines (`OtherLine`) count too: the
    /// line's call writes nothing more, and the rounds go on with the other lines
    /// (`psi_round::LineMask::line_ended`).
    /// A call without formats (a library call of hits only) is not one; neither is the command
    /// line's, whose one format fails the call (`FailsCall`, never `Refused`). One pass, which
    /// stops at the first format that is still written.
    pub(crate) fn all_failed<'r>(refusals: impl IntoIterator<Item = &'r FormatRefusal>) -> bool {
        FormatRefusal::all_refused(refusals.into_iter().map(FormatRefusal::refused))
    }

    /// [`Self::all_failed`] of the formats' answers to `refused`, in their order
    /// ([`Self::end_if_all_refused`]).
    pub(crate) fn all_refused(refused: impl IntoIterator<Item = bool>) -> bool {
        let mut refused = refused.into_iter().peekable();
        refused.peek().is_some() && refused.all(std::convert::identity)
    }

    /// The end of a call whose formats have all failed alone (`all_failed`): `FormatsAllFailed`,
    /// which each program returns as the error that its format's run alone stopped with there,
    /// and which the run of the call ends well with (`ReportOutputs::run_records`); `Ok` otherwise.
    pub(crate) fn end_if_all_failed<'r>(
        refusals: impl IntoIterator<Item = &'r FormatRefusal>,
    ) -> anyhow::Result<()> {
        FormatRefusal::end_if_all_refused(refusals.into_iter().map(FormatRefusal::refused))
    }

    /// [`Self::end_if_all_failed`] of the formats' answers to `refused`, in their order (a walk's
    /// refusals, `report::query_bioseq::FormatRefusals::end_if_all_failed`).
    pub(crate) fn end_if_all_refused(
        refused: impl IntoIterator<Item = bool>,
    ) -> anyhow::Result<()> {
        if FormatRefusal::all_refused(refused) {
            return Err(FormatsAllFailed.into());
        }
        Ok(())
    }
}

/// Whether every format of a call (`outputs`) has failed alone (`FormatRefusal::all_failed`):
/// the call writes no report and does not prefetch (BLASTP's `prefetch_call`).
pub(crate) fn formats_all_failed(outputs: &[FormatOutput<'_>]) -> bool {
    FormatRefusal::all_failed(outputs.iter().map(|output| &output.refusal))
}

/// The end of a call whose formats have all failed alone (`FormatRefusal::end_if_all_failed`),
/// at the point where the last of them failed or after it, before anything that the run of each
/// format alone, ended there by its refusal, does not write or post (the reader messages of a
/// batch, its error, the search of a later batch): each program returns it where its format's run
/// alone returns the refusal, so it takes the refusal's way out of the program, and the call's run
/// ends well with it (`ReportOutputs::run_records`), each format holding its refusal. Never the
/// error of a run: the command line's one format fails the call (`FormatRefusal::FailsCall`).
#[derive(Debug)]
pub(crate) struct FormatsAllFailed;

impl std::fmt::Display for FormatsAllFailed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("every format of the call failed alone")
    }
}

impl std::error::Error for FormatsAllFailed {}

/// The mark of an error of a format's own writer with which the format's run alone ends alike
/// (PLAN_X72H rule 5 of line RG-XT X7-2h, `AloneExact`): the exception of NCBI's XML object stream at
/// a string of the query or of the run that a document cannot write (outfmt 5's header, a report of
/// outfmt 14 outside its `Hit`s: `report::blast_xml::writer::RunEnding`), or the engine error of
/// psiblast's archive of a PSSM search with `-subject` (`report_write`'s `psi_archive`), which the
/// run of the format alone meets at the same byte, whatever the call's other formats read. In a call's
/// shared search (`FormatRefusal::Diverges`) such an error fails the call, or the format alone, at
/// once (`FormatRefusal::check`), so that the call is not searched again for it (the 6,560 ordinary
/// variants of GRCA's gate whose own outfmt 5 or 14 meets a UTF-8 or Latin-1 query title, where
/// NCBI BLAST+ 2.17.0 exits 255 too: R0 of PLAN_X72H). Every other error of a format diverges it,
/// as the call's model of the format may differ from its run alone. The mark is the error's root
/// cause under the `NativeError`, whose text and downcasts it leaves as they are; the format's
/// check (`FormatRefusal::check`) and the end of a run (`ReportOutputs::run_records`) take it off,
/// so that no caller sees it.
#[derive(Debug)]
pub(crate) struct AloneExact;

impl std::fmt::Display for AloneExact {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the format's run alone ends with this error")
    }
}

impl std::error::Error for AloneExact {}

impl AloneExact {
    /// `native`, an error of a format's own writer with which its run alone ends alike, marked so.
    pub(crate) fn error(native: crate::cli::NativeError) -> anyhow::Error {
        anyhow::Error::new(AloneExact).context(native)
    }

    /// `error` without the mark (`error`), and whether it had it.
    pub(crate) fn take(error: anyhow::Error) -> (anyhow::Error, bool) {
        if !error.root_cause().is::<AloneExact>() {
            return (error, false);
        }
        match error.downcast::<crate::cli::NativeError>() {
            Ok(native) => (anyhow::Error::new(native), true),
            Err(error) => (error, true),
        }
    }
}

impl FormatOutput<'_> {
    /// The `-out` of this format: the one that the caller's receiver of side files names them by
    /// (`OutputSink::Files`), else the run's `out`. Outfmt 13 and 14 write their side files next
    /// to it and fail without one (`blastinput::app::xinclude_check_for`).
    pub(crate) fn side_out<'s>(&'s self, out: Option<&'s Path>) -> Option<&'s Path> {
        self.sink
            .side_files()
            .map(crate::report::blast_xml2::SideFileSink::out)
            .or(out)
    }

    /// The report of this output's `-outfmt` (`None` for a value that NCBI's reading refuses).
    pub(crate) fn report_format(&self) -> Option<crate::blastinput::app::ReportFormat> {
        report_format_of(self.outfmt)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
    /// Whether this output's report writes the queries' result warnings
    /// (`ReportFormat::writes_query_warnings`; a value that NCBI's reading refuses writes no report,
    /// and counts as one that does).
    pub(crate) fn writes_query_warnings(&self) -> bool {
        self.report_format()
            .is_none_or(crate::blastinput::app::ReportFormat::writes_query_warnings)
    }

    /// This format's receivers among the caller's (`later_receivers` of its report).
    pub(crate) fn later_receivers<'s>(
        &self,
        later: &'s mut Option<&mut [LaterPosts]>,
        index: usize,
        later_search: bool,
        first: bool,
    ) -> LaterReceivers<'s> {
        later_receivers(|| self.report_format(), later, index, later_search, first)
    }

    /// Whether this output is the BLAST archive (outfmt 11).
    pub(crate) fn is_archive(&self) -> bool {
        self.report_format() == Some(crate::blastinput::app::ReportFormat::ArchiveFormat)
    }
}

/// What a caller's receiver of a format holds (`ReportOutputs::later_warnings`) after the call: the
/// one rule of every format, whichever search made its report (merge of PR #2285's runs alone with
/// line WQA's walk F2, 2026-12-28).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LaterPosts {
    /// What the format's reports write to its standard error in the call's shared search
    /// (`later_receivers`), up to where the search stopped writing them: the caller counts it on
    /// top of the lines that the run of every format writes. In a call whose formats are searched
    /// apart also the lines that the run of every format of its search writes and those of the
    /// other search's do not (`ReportOutputs::search_apart`).
    pub own: Vec<u8>,
    /// The parts of `own` that the call's diagnostics hold too, noted where the writer of both
    /// wrote them (`copy`): in order, apart from each other. The other lines of `own` went here
    /// alone. So the lines that the run of every format writes are the diagnostics without the
    /// copies of every format (`copies`), also where one of them equals a line of `own`.
    pub copied: Vec<std::ops::Range<usize>>,
    /// The format's whole standard error, which takes the place of `own` and of those lines, where
    /// the call's diagnostics do not hold them: the format ended in its run alone (`api::alone`: it
    /// diverged, or it is a joined archive that the search stopped), or the call's first format did,
    /// whose run alone writes the call's diagnostics (`ReportOutputs::search_formats_alone`).
    pub alone: Option<AlonePosts>,
}

impl LaterPosts {
    /// The format's lines that the call's diagnostics hold (`copied`).
    pub fn copies(&self) -> impl Iterator<Item = &[u8]> {
        self.copied.iter().map(|part| &self.own[part.clone()])
    }

    /// Adds `written`, which the format's report also wrote to the call's diagnostics: the one
    /// place that notes a copy (`copied`).
    pub(crate) fn copy(&mut self, written: &[u8]) {
        let start = self.own.len();
        self.own.extend_from_slice(written);
        self.note_copied(start..self.own.len());
    }

    /// Adds what `posts`, the receiver of the same format in a search of the call, holds of it.
    pub(crate) fn append(&mut self, posts: &LaterPosts) {
        let start = self.own.len();
        self.own.extend_from_slice(&posts.own);
        for part in &posts.copied {
            self.note_copied(start + part.start..start + part.end);
        }
    }

    /// Notes the part `part` at the end of `own` as copied, joined with one that it follows on.
    fn note_copied(&mut self, part: std::ops::Range<usize>) {
        match self.copied.last_mut() {
            _ if part.is_empty() => {}
            Some(last) if last.end == part.start => last.end = part.end,
            _ => self.copied.push(part),
        }
    }
}

/// The lines of `written`, what a call's shared search wrote for its diagnostics, that the run of
/// every format writes, in their order: without those that one format's run writes there
/// (`copies`: those that its formats' reports wrote there, which their receivers noted,
/// `LaterPosts::copies`; in LOSAT Web's adapter also its first format's formatting handler's), each
/// line as many times as `written` holds it beyond them. A line of a report that went to its
/// receiver alone is not among them, so a common line that equals it stays. The one owner of that
/// rule, for the runs alone (`api::alone`) and LOSAT Web's stream 3 (`Diagnostics::shared` of
/// web/adapter).
pub fn common_lines<'w, 'c>(
    written: &'w [u8],
    copies: impl IntoIterator<Item = &'c [u8]>,
) -> Vec<&'w [u8]> {
    let mut own: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    for line in (copies.into_iter()).flat_map(|copy| copy.split_inclusive(|&byte| byte == b'\n')) {
        *own.entry(line).or_default() += 1;
    }
    (written.split_inclusive(|&byte| byte == b'\n'))
        .filter(|line| match own.get_mut(line).filter(|count| **count > 0) {
            Some(count) => {
                *count -= 1;
                false
            }
            None => true,
        })
        .collect()
}

/// The whole standard error of a format's run (`LaterPosts::alone`).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct AlonePosts {
    /// All that the run writes, but its error.
    pub whole: Vec<u8>,
    /// The lines of `whole` that its reports write, as `LaterPosts::own`: the others are those
    /// that the run of every format writes.
    pub own: Vec<u8>,
}

/// A format's receiver among the caller's (`ReportOutputs::later_warnings`), `later_receivers`,
/// and what goes there: what the command line's run of the format alone writes to its standard
/// error with its reports.
#[derive(Default)]
pub(crate) struct LaterReceivers<'s> {
    /// The receiver of the format that writes the search's warnings to the diagnostics (the
    /// call's first format, or the first written one where those before it failed alone): what
    /// its reports write to the diagnostics is copied here (`ReportStderr::Copied`), noted as a
    /// copy (`LaterPosts::copy`).
    pub(crate) copy: Option<&'s mut LaterPosts>,
    /// The receiver of a later format: its reports write their standard error here, not to the
    /// diagnostics (`ReportStderr::Own`): its writer's lines (the BLAST archive's posts of the
    /// bytes that its stream replaces, a Seq-annot's, the taxonomy lookups of a field list, the
    /// reads of the subjects' titles) and, where it writes them
    /// (`ReportFormat::writes_query_warnings`), the queries' result warnings (`Posts::later`,
    /// `QueryWarnings::with_later`).
    pub(crate) own: Option<&'s mut Vec<u8>>,
    /// The later format writes the queries' result warnings (`own`, `later_search_first`).
    pub(crate) query_warnings: bool,
    /// In the later search of a call (`ReportOutputs::later_search`), the receiver of the format
    /// that writes the search's posts to the diagnostics, which repeat the earlier search's: what
    /// else its reports write goes here and not to the diagnostics (`ReportStderr::Apart`), with
    /// the queries' result warnings where it writes them (`query_warnings`), as a later format's.
    pub(crate) later_search_first: Option<&'s mut Vec<u8>>,
    /// The caller has no receivers, and another format writes the search's posts: what the
    /// format's reports write goes nowhere (`ReportStderr::Dropped`), as the diagnostics are the
    /// first format's (`docs/decisions/OWNER_DECISIONS.d/2285.md`, the row of
    /// `ReportOutputs::call_posts`).
    pub(crate) dropped: bool,
}

impl<'s> LaterReceivers<'s> {
    /// Whether the format has a receiver.
    pub(crate) fn received(&self) -> bool {
        self.copy.is_some() || self.own.is_some() || self.later_search_first.is_some()
    }

    /// Where the format's reports write their standard error (`ReportStderr`), the diagnostics
    /// `diagnostics` of the call, and what of the queries' posts kept for the later formats it
    /// writes to that stream (`QueryWarnings::with_later_lines`).
    ///
    /// `shared_posts` is on while the format writes the search's posts before a query's report
    /// (`QueryWarnings::with_shared_posts`): the lines that the run of every format writes, which
    /// a format's receiver leaves out (`ReportStderr::Copied`, `ReportStderr::Apart`).
    ///
    /// `handle`: the BLAST archive's of the call, which saves what the diagnostics take
    /// (`report::archive::DiagTee`), and so what goes to a receiver in their place
    /// (`ReportStderr::Apart`).
    ///
    /// `by_other`: the format's throw answer (`report::db_subject::FormatAnswers`, by index) where
    /// its batches prefetch by the other answer of NCBI's `s_PreFetchSeqs` than the call's first
    /// format's (`common::database::FormatBatches::by_other`), whose reads' texts a later format's
    /// own lines write (`LaterLines::Own`); `None` where they prefetch as the first's.
    ///
    /// The last value gives the diagnostics back where the format's standard error goes nowhere
    /// (`dropped`): the posts of a `-html` report go there at every format of a call
    /// (`QueryWarnings::with_html_posts`), where the caller does not take them apart.
    pub(crate) fn stderr<'d>(
        self,
        diagnostics: &'d mut dyn Write,
        (archive, by_other): (bool, Option<usize>),
        shared_posts: &'d std::cell::Cell<bool>,
        handle: Option<&'d crate::report::archive::ArchiveHandle>,
    ) -> (ReportStderr<'d>, LaterLines, Option<&'d mut dyn Write>)
    where
        's: 'd,
    {
        match self {
            LaterReceivers {
                copy: Some(receiver),
                ..
            } => (
                ReportStderr::Copied {
                    diagnostics,
                    receiver,
                    shared_posts: Some(shared_posts),
                },
                LaterLines::None,
                None,
            ),
            LaterReceivers {
                own: Some(receiver),
                query_warnings,
                ..
            } => (
                ReportStderr::Own(receiver),
                // A run of the BLAST archive alone reads no subject (`Posts::first_format`).
                LaterLines::Own {
                    query_warnings,
                    reads: !archive,
                    by_other,
                },
                None,
            ),
            LaterReceivers {
                later_search_first: Some(receiver),
                query_warnings,
                ..
            } => (
                ReportStderr::Apart {
                    diagnostics,
                    receiver,
                    shared_posts,
                    handle,
                },
                match query_warnings {
                    true => LaterLines::Results,
                    false => LaterLines::None,
                },
                None,
            ),
            LaterReceivers { dropped: true, .. } => {
                (ReportStderr::Dropped, LaterLines::None, Some(diagnostics))
            }
            _ => (
                ReportStderr::Diagnostics(diagnostics),
                LaterLines::None,
                None,
            ),
        }
    }
}

/// What of the queries' posts kept for the formats after the call's first a format writes to its
/// standard error (`LaterReceivers::stderr`).
pub(crate) enum LaterLines {
    /// None.
    None,
    /// To the format's standard error (`ReportStderr::Own`): the queries' result warnings where
    /// the format writes them (`query_warnings`), and where it is not the BLAST archive
    /// (`reads`), the texts of the first format's reads of the subjects that its own run makes
    /// too: its fetches one by one and its batch prefetch (`Posts::write_own`,
    /// `QueryWarnings::with_own_lines`; line WQA's walk F2, open point (ii), 2026-12-24); where
    /// its batches prefetch by the other answer of NCBI's `s_PreFetchSeqs` (`by_other`: its throw
    /// answer), the texts of that answer's reads in their place (`Posts::other_answer`; piece (d)).
    Own {
        query_warnings: bool,
        reads: bool,
        by_other: Option<usize>,
    },
    /// The queries' result warnings alone (`Posts::later`, `QueryWarnings::with_later`): the format
    /// writes the search's posts and the texts of its own reads itself (`ReportStderr::Apart`).
    Results,
}

/// Where a format's reports write their standard error (`LaterReceivers::stderr`).
pub(crate) enum ReportStderr<'s> {
    /// The diagnostics (no receiver: the command line, the first format of a caller without
    /// receivers).
    Diagnostics(&'s mut dyn Write),
    /// Nowhere: a later format of a caller without receivers (`LaterReceivers::dropped`).
    Dropped,
    /// The diagnostics, each byte written there also copied to the format's receiver, which notes
    /// it as a copy (`LaterPosts::copy`), except
    /// while `shared_posts` is on (the search's posts that the run of every format writes,
    /// `QueryWarnings::with_shared_posts`).
    Copied {
        diagnostics: &'s mut dyn Write,
        receiver: &'s mut LaterPosts,
        shared_posts: Option<&'s std::cell::Cell<bool>>,
    },
    /// The format's receiver alone.
    Own(&'s mut Vec<u8>),
    /// The diagnostics while `shared_posts` is on, else the format's receiver alone: the format
    /// that writes the search's posts in the later search of a call, whose own lines no other
    /// format's run writes (line WQA's walk F2, review of PR #2426, L3, 2026-12-26). The archive's
    /// handle saves them as it saves what the diagnostics take.
    Apart {
        diagnostics: &'s mut dyn Write,
        receiver: &'s mut Vec<u8>,
        shared_posts: &'s std::cell::Cell<bool>,
        handle: Option<&'s crate::report::archive::ArchiveHandle>,
    },
}

impl Write for ReportStderr<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            ReportStderr::Diagnostics(diagnostics) => diagnostics.write(buf),
            ReportStderr::Dropped => Ok(buf.len()),
            ReportStderr::Copied {
                diagnostics,
                receiver,
                shared_posts,
            } => {
                let written = diagnostics.write(buf)?;
                if !shared_posts.is_some_and(std::cell::Cell::get) {
                    receiver.copy(&buf[..written]);
                }
                Ok(written)
            }
            ReportStderr::Own(receiver) => receiver.write(buf),
            ReportStderr::Apart {
                diagnostics,
                receiver,
                shared_posts,
                handle,
            } => {
                if shared_posts.get() {
                    return diagnostics.write(buf);
                }
                receiver.extend_from_slice(buf);
                if let Some(handle) = handle {
                    handle.feed(buf);
                }
                Ok(buf.len())
            }
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            ReportStderr::Diagnostics(diagnostics)
            | ReportStderr::Copied { diagnostics, .. }
            | ReportStderr::Apart { diagnostics, .. } => diagnostics.flush(),
            ReportStderr::Own(_) | ReportStderr::Dropped => Ok(()),
        }
    }
}

// NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
/// The receiver, among the caller's (`later`, `ReportOutputs::later_warnings`; the format is the
/// call's `index`th), of a format whose report is `report_format` (`None`: a value that NCBI's
/// reading refuses), and what goes there: what the command line's run of the format alone writes
/// to its standard error with its reports, which the caller counts on top of the lines that the
/// run of every format writes (LOSAT Web: stream 3, after the argv's own text). A run calls this
/// at every batch's report, so the format's value is read only where the caller has a receiver
/// (the command line has none).
/// - `copy`: the format that writes the search's warnings to the diagnostics (`first`), not in the
///   later search of a call: what its reports write there.
/// - `own`: any other format: its reports' standard error, which goes there and not to the
///   diagnostics; with the queries' result warnings where its report writes them.
/// - `later_search_first`: in the later search of a call (`ReportOutputs::later_search`), whose
///   formats are all later formats of the call, the format that writes the search's posts to the
///   diagnostics (`first`): what else its reports write, as `own` (coordinator decision D-42-2 of
///   line WUX, 2026-12-15, Owner-delegated: the queries' result warnings and the BLAST archive's
///   posts; the texts of its reads and its writer's lines went to the diagnostics, where the
///   caller counted them as every format's: line WQA's walk F2, L3, 2026-12-26).
/// - `dropped`: without receivers, any format but `first`: its reports' standard error goes nowhere.
///
/// One meaning for every program and format, the first one included (line WQA's walk F2, plan C',
/// coordinator decision of 2026-12-24, Owner-delegated): before, a later format's receiver held the
/// queries' result warnings only where the call's first format is a structured one, BLASTX's
/// whole standard error of its reports, and the first format's receiver nothing, so the caller
/// could not tell which lines of the diagnostics every format's run writes.
pub(crate) fn later_receivers<'s>(
    report_format: impl FnOnce() -> Option<crate::blastinput::app::ReportFormat>,
    later: &'s mut Option<&mut [LaterPosts]>,
    index: usize,
    later_search: bool,
    first: bool,
) -> LaterReceivers<'s> {
    use crate::blastinput::app::ReportFormat;
    let Some(place) = later.as_deref_mut().and_then(|later| later.get_mut(index)) else {
        return LaterReceivers {
            dropped: !first,
            ..LaterReceivers::default()
        };
    };
    match (first, later_search) {
        (true, false) => LaterReceivers {
            copy: Some(place),
            ..LaterReceivers::default()
        },
        (true, true) => LaterReceivers {
            query_warnings: report_format().is_none_or(ReportFormat::writes_query_warnings),
            later_search_first: Some(&mut place.own),
            ..LaterReceivers::default()
        },
        (false, _) => LaterReceivers {
            query_warnings: report_format().is_none_or(ReportFormat::writes_query_warnings),
            own: Some(&mut place.own),
            ..LaterReceivers::default()
        },
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
/// Where a part of the format at `index` that is no query's report (its prolog, its epilog,
/// BLASTX's posts of a batch's reads) writes its standard error, such as the warning of the
/// formatter that it makes (`x_CheckTaxDB`): as its reports, to the caller's receiver of the format
/// (`later_receivers`), and for the call's `first` written format, not in a later search of the
/// call, to the diagnostics too. Without receivers the first format's go to the diagnostics and a
/// later one's nowhere.
pub(crate) fn run_part_stderr<'s>(
    (later, index, later_search): (&'s mut Option<&mut [LaterPosts]>, usize, bool),
    first: bool,
    diagnostics: &'s mut dyn Write,
) -> ReportStderr<'s> {
    // `None`: only the queries' warnings, which no such part writes, ask for the format.
    let copies = first && !later_search;
    match later_receivers(|| None, later, index, later_search, copies) {
        LaterReceivers {
            copy: Some(receiver),
            ..
        } => ReportStderr::Copied {
            diagnostics,
            receiver,
            shared_posts: None,
        },
        LaterReceivers {
            own: Some(receiver),
            ..
        } => ReportStderr::Own(receiver),
        _ if first => ReportStderr::Diagnostics(diagnostics),
        _ => ReportStderr::Dropped,
    }
}

/// `ReportOutputs::open_out` of the outputs `formats` (for a caller that holds the diagnostics
/// stream of the same outputs).
pub(crate) fn open_out(formats: &mut [FormatOutput<'_>]) -> anyhow::Result<()> {
    for format in formats {
        if let OutputSink::Out(out) = &mut format.sink {
            out.make()?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
// Every output format prints from the same final result set, so a position in that
// result identifies an HSP in every format.
/// Index of an HSP in the final, sorted hit list of a search: the list that
/// `ReportOutputs::hits` receives. It identifies the HSP in every output format.
pub type HspIndex = usize;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3956-3975
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3613-3632
// The observed units follow NCBI's: one printed row per HSP in outfmt 6 and 7, and in
// outfmt 0 the output of one x_DisplayAlnvecInfo call without the subject defline that
// it prints before the first HSP of each subject (the section starts at " Score =").

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
/// A sequence of a database that a search reported (`FormatObserver::database_subjects`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReportedSubject {
    /// The sequence's OID in the database (the `n` of `gnl|BL_ORD_ID|n`), the same in every
    /// search of the database, also one that a taxid or Seq-id list restricts.
    pub oid: u32,
    /// The `saccver` of the default tabular report, its bytes: where NCBI's places give another
    /// database sequence's Bioseq for the sequence's Seq-align id (its holder), the holder's, as
    /// the tables write it.
    pub id: crate::api::Id,
    /// The letters of the sequence whose `saccver` `id` is (the holder's length, the tables'
    /// `slen`, where `id` is the holder's).
    pub length: usize,
}

/// A pair of a search's final hit list whose subject the reports of its query write with
/// another sequence's record (`FormatObserver::found_subjects`): a query that NCBI's scope finds
/// for the subject, whose rows the reports read from that query's Bioseq, or (tblastn with query
/// batches) the database sequence whose record the scope of that query's batch alone holds for
/// the subject's Seq-align id (its holder in that batch only, which is the subject itself where
/// the reports of the other batches write no record of it; a holder of every batch is the
/// subject's `ReportedSubject` already).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoundSubject {
    /// The pair's `Hit::q_idx` and `Hit::s_idx` in the hit list.
    pub pair: (u32, u32),
    /// The `saccver` of the sequence whose record that is, as the tables write it for the subject.
    pub id: crate::api::Id,
    /// That sequence's letters, the tables' `slen`.
    pub length: usize,
}

impl FoundSubject {
    /// The found subjects of the distinct pairs of `hits` (`found(q_idx, s_idx)`), sorted by
    /// pair for `FoundSubject::of`.
    pub(crate) fn of_hits<'f>(
        hits: &[crate::report::PairwiseHit],
        found: impl Fn(usize, usize) -> Option<&'f crate::report::shown_bioseq::FoundBioseq>,
    ) -> Vec<FoundSubject> {
        let mut subjects: Vec<FoundSubject> = Vec::new();
        for row in hits {
            let pair = (row.hit.q_idx, row.hit.s_idx);
            if subjects.last().is_some_and(|last| last.pair == pair) {
                continue;
            }
            if let Some(bioseq) = found(pair.0 as usize, pair.1 as usize) {
                subjects.push(FoundSubject::of_bioseq(pair, bioseq));
            }
        }
        subjects.sort_by_key(|subject| subject.pair);
        subjects.dedup_by_key(|subject| subject.pair);
        subjects
    }

    /// The found subject of the pair `pair` whose found query is `bioseq`: its `saccver` and
    /// letters, as the tables write them.
    pub(crate) fn of_bioseq(
        pair: (u32, u32),
        bioseq: &crate::report::shown_bioseq::FoundBioseq,
    ) -> FoundSubject {
        FoundSubject {
            pair,
            id: crate::api::Id::new(&bioseq.tabular_ids()[2]),
            length: bioseq.length(),
        }
    }

    /// The found subject of the pair (`q_idx`, `s_idx`) of `subjects` (sorted, `of_hits`).
    pub(crate) fn of(subjects: &[FoundSubject], q_idx: u32, s_idx: u32) -> Option<&FoundSubject> {
        subjects
            .binary_search_by_key(&(q_idx, s_idx), |subject| subject.pair)
            .ok()
            .map(|at| &subjects[at])
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2068-2084
// NCBI makes every occurrence's result of a query batch with the batch's first query
// (`PhiBlastResults2SeqAlign_OMF`), and `PrintPhiResult` heads the report with that query.
/// psiblast's PHI-BLAST search (`-phi_pattern`; item PS8b): the result of NCBI's report that
/// holds one HSP of the call's hit list (`FormatObserver::phi_occurrences`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PhiOccurrence {
    /// The call's query (as `Hit::q_idx` counts) whose result reports the HSP: the first query of
    /// the HSP's query batch, which NCBI's reports name (`Query=`, `qseqid`). A record without
    /// letters before a query joins its batch, so the rows of that query (their `Hit::q_idx`) are
    /// reported under the record without letters.
    pub query: u32,
    /// The length of `query` as the tables' `qlen` counts it: with `-query_loc` that of the
    /// interval as given, whatever the record holds, else the record's (0 for a record without
    /// letters). Outfmt 0 heads the result with the record's own length (`Length=`) in both.
    pub query_length: usize,
    /// The pattern occurrence (1-based) whose result holds the HSP (`Significant alignments for
    /// pattern occurrence N`).
    pub number: u32,
}

/// Reports which HSP a formatter is writing, so that a caller can relate each HSP to its
/// bytes in every output, and the statistics of each query of the search. The written bytes do
/// not change. The query-anchored reports (outfmt 1 to 4) write one section of all of a query's
/// HSPs merged, which has no part of one HSP or subject: they call none of the HSP and subject
/// events.
pub trait FormatObserver {
    /// The formatter for `ReportOutputs::formats[format]` starts the row (outfmt 6/7) or
    /// the alignment section (outfmt 0: the score lines and the alignment, without the
    /// subject defline) of `hsp`. Every byte written for that format before this call
    /// has reached its sink.
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex);
    /// The formatter for `ReportOutputs::formats[format]` finished the row or section of
    /// `hsp`. Every byte of it has reached the sink.
    fn hsp_end(&mut self, format: usize, hsp: HspIndex);

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3613-3632
    /// The outfmt 0 formatter for `ReportOutputs::formats[format]` starts the heading of
    /// a subject (its defline and length line), which precedes the HSP `first_hsp` of that
    /// subject and stands above the HSPs after it whose Seq-ids match that of the HSP shown before
    /// them, those of another subject too (the copies of one database record,
    /// `report::db_subject::joins_as_copy`): so a hit can have no heading of its own, or a second
    /// one at an HSP inside it. The heading of an HSP that cannot be shown is empty, and stands
    /// above the HSPs after it that cannot be shown either: before an HSP that stands under an
    /// earlier heading, this and `subject_end` come again with an HSP `first_hsp` that is written
    /// already (its `hsp_end` came) and no byte between them, and the HSPs after them stand under
    /// the heading of that one. Every byte written for that format before this call has reached its
    /// sink. Formatters without subject headings never call it.
    fn subject_begin(&mut self, _format: usize, _first_hsp: HspIndex) {}
    /// The formatter finished the heading that `subject_begin` announced. Every byte of
    /// it has reached the sink.
    fn subject_end(&mut self, _format: usize, _first_hsp: HspIndex) {}

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-94
    // NCBI keeps one `CBlastAncillaryData` per query with the query's result; here each program
    // hands over what its XML reports print of it, whichever formats were asked for.
    /// The statistics of query `q_idx` of the search: the values that the `Statistics` of its
    /// `Iteration` in outfmt 5 shows (`XmlStats::NONE` for a query without a valid context).
    /// `q_idx` counts as `Hit::q_idx` of the final hit list. The call comes once per query,
    /// before the reports of the query are written, and only with an observer (the program does
    /// not make these values otherwise). Where a call searches the formats of outfmt 5's scope
    /// apart from those of one batch's (`ReportOutputs::search_spans_apart`), they are the
    /// statistics of the search of the latter formats, whose events the observer gets, and
    /// outfmt 5 may show others.
    fn query_stats(&mut self, _q_idx: usize, _stats: XmlStats) {}

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
    // NCBI keeps the search messages of each query with its result (`CSearchResults::m_Errors`).
    /// The search messages of query `q_idx` (counted as `query_stats`'), in the order and the
    /// words of the query's warning, whichever formats were asked for and whether or not one
    /// writes that warning; an empty list for a query without messages. The call comes once per
    /// query of a call, as `query_stats`', so that the events of two searches of a call count alike
    /// (`api::alone`), but for a search that throws before its queries' results, which gives none.
    /// It comes before the query's reports are written, and only with an observer. Where a call
    /// searches the formats of outfmt 5's scope apart (`ReportOutputs::search_spans_apart`), they
    /// are those of the search whose events the observer gets, as `query_stats`.
    fn search_messages(
        &mut self,
        _q_idx: usize,
        _messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
    // What NCBI writes before this loop is written once for the run; a call of `run_local`
    // per query batch writes it again, and this event tells where it ends.
    /// The checks of the run are done and the subjects are read: what the diagnostics receive
    /// from here on belongs to the queries.
    fn queries_begin(&mut self) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:299-300
    /// BLASTN's query batch just searched made `extensions` successful initial extensions, which
    /// size the next batch (`CBatchSizeMixer`). The other programs' batches have one size.
    fn batch_extensions(&mut self, _extensions: i32) {}

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
    // NCBI's reports read a subject's ids and length by the Seq-align's id; a database search's
    // hit list names its sequences by rank, and this event tells what the ranks are.
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:943-962
    // A database opened with a list keeps, of an included OID, the definition lines that pass the
    // list (`seqdb::filter::DeflineRule`; a line without a Seq-id is erased under any list), and
    // the reports show the first kept line's title; one opened without a list keeps them all.
    /// The sequences that `Hit::s_idx` of a database search's final hit list (`ReportOutputs::hits`)
    /// names, by that index, and whether the command line's list restricted the database
    /// (`listed`: `DbFilterArgs::resolve` gave a list, which the search applied,
    /// `SeqDb::is_restricted`; `false` without a list option and for a list that resolved to none,
    /// as a list file of comments only or `-taxids` without the taxonomy file, where NCBI searches
    /// the whole database). The call comes once, with `ReportOutputs::hits` only (the program does
    /// not make these values otherwise).
    fn database_subjects(&mut self, _subjects: Vec<ReportedSubject>, _listed: bool) {}

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
    // NCBI's tables read a subject's id and length from the Bioseq that the scope finds for the
    // Seq-align's id, a query's where the scope holds one of that id.
    /// The pairs of the final hit list (`ReportOutputs::hits`) whose subjects the reports write
    /// with another sequence's record (`FoundSubject`): a query that the scope finds for the
    /// subject, or (tblastn with query batches) a holder of the query's batch alone (which can be
    /// the subject itself, `FoundSubject`), whose ids and lengths the tables write for them. The
    /// call comes once, with `ReportOutputs::hits` only, and only from a search with such pairs.
    fn found_subjects(&mut self, _subjects: Vec<FoundSubject>) {}

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
    /// Whether the observer reads `subject_scores`: the program does not make them otherwise.
    fn wants_subject_scores(&self) -> bool {
        false
    }

    /// The values of NCBI's description table (`-sorthits`) of each subject of the final hit list
    /// (`ReportOutputs::hits`), in the order of the subjects' first HSPs, whatever the formats and
    /// `-num_descriptions` are. The call comes once for a hit list, after it, with
    /// `ReportOutputs::hits` and `wants_subject_scores` only. In a PHI-BLAST call, whose queries
    /// have a table per pattern occurrence, the values are those of each occurrence's table, made
    /// by the same functions over the occurrence's HSPs (`SubjectScores::occurrence`), in the order
    /// of the hit list's occurrences (`phi_occurrences`); psiblast's outfmt 0 writes only their
    /// Max Score and E value (it does not take `-sorthits`).
    fn subject_scores(&mut self, _scores: Vec<SubjectScores>) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:537-543
    // A PSSM search's query is the PSSM's Bioseq, which the inputs do not hold
    // (`api::Inputs::pssm`): the search reads it with the options.
    /// The query of a PSSM search (psiblast's and tblastn's `-in_pssm`): the record of the PSSM's
    /// sequence as the reports show it, the query 0 of the hit lists. The call comes once, before
    /// the search's queries (`queries_begin`), and only for a PSSM query.
    fn pssm_query(&mut self, _query: &FastaRecord) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:250-285
    // NCBI's psiblast searches one query per round and formats each round's result set; LOSAT's
    // round driver makes one search call per round of a query (`blastp::blast_engine::psi_round`).
    /// psiblast's round driver starts round `round` (1-based, NCBI's `GetIterationNumber`) of the
    /// searched query `query` (the index that `Hit::q_idx` counts in a search without rounds):
    /// the next hit list (`ReportOutputs::hits`), its HSP events, `query_stats` and
    /// `search_messages` (whose `q_idx` is 0, the round's only query) and `database_subjects`
    /// belong to that round, and its HSP numbers start again at 0. A search without rounds never
    /// calls it. deltablast calls it for its one round too, and in a round 1 against several
    /// `-subject` records once for each record, whose result has a hit list of its own: `subject`
    /// is the index of the record that the hit list numbers 0 (0 in every other call). In
    /// deltablast's round 1 the HSP events, `query_stats` and `search_messages` of a result come
    /// after its `round_result`.
    fn round_begin(&mut self, _query: usize, _round: u32, _subject: usize) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-378
    // NCBI prefetches the results of all of a batch's queries before it formats the first.
    /// The events after it belong to the result of round `round` of the searched query `query`
    /// against the `-subject` record `subject`, which began before (`round_begin` with the same
    /// values): deltablast's round 1 begins every result of a query batch before it reports the
    /// first.
    fn round_result(&mut self, _query: usize, _round: u32, _subject: usize) {}

    /// The search's `nth` round (from 0: the `nth` call of `round_begin`) begins again: the run
    /// alone of a format of a call, after the call's shared search, gives the events of the
    /// format's rows in that round (`api::alone`, line RG-XT X7-2h unit U1b). The HSP and subject
    /// events after it belong to that round, whose hit list and own events the call gave
    /// before. It comes only after that round's `round_begin`.
    fn round_again(&mut self, _nth: usize) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:525-528
    /// The rounds of the searched query `query` converged (NCBI's `HasConverged`): every subject
    /// below `-inclusion_ethresh` in its last round was below it in the round before too. It
    /// comes after the query's last round, whatever the formats.
    fn rounds_converged(&mut self, _query: usize) {}

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
    // NCBI's PHI-BLAST search gives one result set per pattern occurrence of a query
    // (`PHIBlast_HSPResultsSplit`); the call's hit list (`ReportOutputs::hits`) holds them one
    // after the other.
    /// psiblast's PHI-BLAST search (`-phi_pattern`; item PS8b): the result that reports each HSP
    /// of the call's hit list (`ReportOutputs::hits`), by its index there: its query and pattern
    /// occurrence (`PhiOccurrence`). The call comes before the hit list is handed over, only in a
    /// PHI-BLAST call.
    fn phi_occurrences(&mut self, _occurrences: Vec<PhiOccurrence>) {}

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2196
    /// psiblast's PHI-BLAST search (`-phi_pattern`): the 1-based positions of the pattern's
    /// occurrences in a searched query batch, every one of them, those without HSPs included, as
    /// outfmt 0 writes them under the query that heads the batch's report (`at position(s)` and
    /// `Significant alignments for pattern occurrence N at position P`); `query` is that query
    /// (`PhiOccurrence::query` of the batch's HSPs). It comes for each searched query batch of a
    /// PHI-BLAST call, before `phi_occurrences`.
    fn phi_pattern_positions(&mut self, _query: usize, _positions: Vec<u64>) {}
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
/// The observer of one output format, as handed to that format's formatter.
pub struct FormatProbe<'o> {
    observer: &'o mut dyn FormatObserver,
    format: usize,
    /// The bytes of the row that `whole_row` writes, kept for the next.
    row: Vec<u8>,
}

impl<'o> FormatProbe<'o> {
    pub fn new(observer: &'o mut dyn FormatObserver, format: usize) -> Self {
        Self {
            observer,
            format,
            row: Vec::new(),
        }
    }

    /// Writes the row of the HSP `hsp` that `make` makes, marked as its HSP's, as one write of
    /// `writer`: an observed format's writer is the caller's (the library's, LOSAT Web's), with no
    /// buffer of NCBI's before it, whose insertions a row's pieces are on the command line's stream
    /// (`report::ostream::ReportStream`).
    #[inline(always)]
    pub(crate) fn whole_row<W: Write + ?Sized>(
        &mut self,
        writer: &mut W,
        hsp: HspIndex,
        make: impl FnOnce(&mut Vec<u8>) -> io::Result<()>,
    ) -> io::Result<()> {
        writer.flush()?;
        self.begin(hsp);
        self.row.clear();
        make(&mut self.row)?;
        writer.write_all(&self.row)?;
        writer.flush()?;
        self.end(hsp);
        Ok(())
    }

    pub fn begin(&mut self, hsp: HspIndex) {
        self.observer.hsp_begin(self.format, hsp);
    }

    pub fn end(&mut self, hsp: HspIndex) {
        self.observer.hsp_end(self.format, hsp);
    }

    pub fn subject_begin(&mut self, first_hsp: HspIndex) {
        self.observer.subject_begin(self.format, first_hsp);
    }

    pub fn subject_end(&mut self, first_hsp: HspIndex) {
        self.observer.subject_end(self.format, first_hsp);
    }

    /// Runs `write` with the probe of a part of the call's hit list that a formatter numbers from
    /// 0: the observer gets the part's HSPs from `first` on, their index in the call's hit list
    /// (psiblast `-phi_pattern`'s report of a query batch or of a pattern occurrence, item PS8b).
    pub(crate) fn from_hsp<R>(
        probe: Option<&mut FormatProbe<'_>>,
        first: HspIndex,
        write: impl FnOnce(Option<&mut FormatProbe<'_>>) -> R,
    ) -> R {
        let Some(probe) = probe else {
            return write(None);
        };
        let format = probe.format;
        let mut shifted = FromHsp {
            observer: &mut *probe.observer,
            first,
        };
        write(Some(&mut FormatProbe::new(&mut shifted, format)))
    }
}

/// The observer of `FormatProbe::from_hsp`: the HSP and subject events of a part's formatter,
/// moved to the part's place in the call's hit list.
struct FromHsp<'a> {
    observer: &'a mut dyn FormatObserver,
    first: HspIndex,
}

impl FormatObserver for FromHsp<'_> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.observer.hsp_begin(format, self.first + hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.observer.hsp_end(format, self.first + hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        self.observer.subject_begin(format, self.first + first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        self.observer.subject_end(format, self.first + first_hsp);
    }
}

/// Whether a call hands `FormatObserver::subject_scores` over: `hits`: whether it hands the final
/// hit list over (`ReportOutputs::hits`).
pub(crate) fn wants_subject_scores(
    hits: bool,
    observer: Option<&(dyn FormatObserver + Send + '_)>,
) -> bool {
    hits && observer.is_some_and(FormatObserver::wants_subject_scores)
}

/// The receiver of the final hit list (`ReportOutputs::hits`).
pub type HitsSink<'a> = dyn FnMut(std::sync::Arc<Vec<PairwiseHit>>) + Send + 'a;

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI formats one CSearchResultSet without searching again; several requested formats
// are several CBlastFormat printers over the same result set.
/// The outputs of one search. Every part is `Send`, because the search runs the
/// formatters inside its thread pool.
pub struct ReportOutputs<'a> {
    /// Every requested output format. The CLI requests exactly one.
    pub formats: Vec<FormatOutput<'a>>,
    /// Receives the warnings that the CLI writes to standard error, each once.
    pub diagnostics: &'a mut (dyn Write + Send),
    /// By format, as `formats`: receives what the command line's run of the format alone writes
    /// to its standard error with its reports, `later_warnings[i]` for the format at place `i`
    /// (the first format too): the queries' result warnings where its report writes them
    /// (`ReportFormat::writes_query_warnings`: a structured format, outfmt 5, 8, 9, 11 to 17,
    /// writes none), each when the query's report starts, and its writer's lines (the BLAST
    /// archive's and a Seq-annot's posts of the bytes that their streams replace, the taxonomy
    /// lookups of a tabular field list, outfmt 20's prolog warning, BLASTX's `Error pre-fetching
    /// sequence data` of each batch), and, for a format other than the BLAST archive, the texts of
    /// its reads of the subjects (its fetches one by one, its batch prefetch: those of the first
    /// format's reads, placed as its own run places them, `Posts::write_own`: the model where its
    /// run reads the subjects as the first format's does). A format whose report stops (it failed
    /// alone, `FormatRefusal`) has given what it wrote until then, one refused before its report
    /// nothing. The first format (the first written one where those before it failed alone)
    /// writes these lines to the diagnostics and a copy of them to its receiver, which notes them
    /// as such (`LaterPosts::copied`); a later format writes them to its receiver alone. So the
    /// diagnostics without the copies (`LaterPosts::copies` of every format) are the lines that the
    /// run of every format writes (the readers' warnings, the strategy's posts, the search's
    /// posts), and the command line's text of a later format is those lines and its receiver
    /// (`LaterPosts::own`; `LaterPosts::alone` where a run alone made its report): the caller
    /// counts each line of a later format's receiver on top of them (LOSAT Web, stream 3:
    /// docs/web/abi_v2.md §5; line WQA's walk F2, plan C', coordinator decision of 2026-12-24,
    /// Owner-delegated: before, the receivers held only the later
    /// formats' query warnings behind a structured first format, and the caller counted a later
    /// format's lines from none, so the BLAST archive's post of a title that the strategy's posts
    /// also end with was dropped). `None` drops them, as the command line, whose one format is
    /// the first.
    /// In the later search of a call whose formats of the two scope spans are searched apart
    /// (`search_spans_apart`), every format is a later format of the call: the formats after its
    /// first as above, and its first writes the search's posts to that search's diagnostics, and
    /// every other line of its reports to its receiver alone (`later_receivers`). Of the posts of
    /// the two searches those that repeat each other are in the call's diagnostics, once, and the
    /// others in the receivers of the formats of the search that made them (`search_apart`).
    pub later_warnings: Option<&'a mut [LaterPosts]>,
    /// Receives the final, sorted hit list with rendered alignments, once per call, or in
    /// a search with rounds once per `FormatObserver::round_begin` (the domain sections of
    /// deltablast's `-show_domain_hits` are in the reports only and hand over no list). It may come
    /// before or after the reports are written (blastp's query blocks hand it over after the
    /// last block, `LOSAT_X_BPQBLOCK`). The list is shared, not copied: it holds an alignment's
    /// rows for every HSP, which the reports read while the caller keeps it for its records. Only
    /// in blastp, psiblast and rpsblast is it a copy of its own where a query of the call has a
    /// mask (in psiblast only in its PHI-BLAST round) or a subject's mask meets one of its HSPs
    /// (not in that round).
    /// The masked letters of its rows are in lower case as outfmt 0 shows them.
    /// A pair whose reported database sequence NCBI's scope finds as a query of the call (line
    /// RG item X7-3: a `-parse_deflines` query whose Seq-id a database sequence holds) has the
    /// rows and identities of that query's letters, as outfmt 0 to 4 show them, where the program
    /// looks the found queries up: TBLASTN only where the call writes one of outfmt 0 to 4 (a run
    /// without them makes no lookup, and such a pair's rows read the database sequence's
    /// letters), TBLASTX whenever hits are asked (line RG-KB X7-3 PR-D review D2 LOW-1).
    /// Where a call searches the formats of outfmt 5's scope apart from those of one batch's
    /// (`search_spans_apart`), it is the list of the search of the formats of one batch's scope,
    /// whose rows the observer marks.
    pub hits: Option<&'a mut HitsSink<'a>>,
    /// Receives the row and section boundaries of each HSP in each format, but none of
    /// deltablast's domain sections (`hits`). The events of one
    /// format come in that format's write order; those of different formats may interleave in
    /// any order (blastp's query blocks write every format block by block). Where a call
    /// searches the formats of outfmt 5's scope apart from those of one batch's
    /// (`search_spans_apart`), its events are the latter search's, each query's statistics among
    /// them (`FormatObserver::query_stats`; outfmt 5 marks no row and may show other statistics).
    pub observer: Option<&'a mut (dyn FormatObserver + Send)>,
    /// The `-outfmt` values of the call's other searches (`api::run`'s searches, one for each
    /// hit list size, `search_groups`), which this search does not write: in the programs whose
    /// formats of one search take one answer to a subject whose lookup throws where its batch's
    /// prefetch is off (BLASTN, BLASTX, TBLASTN and TBLASTX), the shared search refuses such a
    /// subject over all of the call's formats (`report::db_subject::FormatThrow::of_search`;
    /// review 3 of line DBID pfoff-3, N2), a refusal that diverges each of its formats, whose run
    /// alone decides it (`api::alone`, `ReportOutputs::search_formats_alone`: every caller of
    /// several searches, `api::run` and `run_collect`, searches through it, so the call never
    /// returns that refusal). BLASTP's programs take none: each format of a search answers as its
    /// run alone (`blastp::report_prep::run_answers`). Empty where the call is one search (the
    /// command line, every other caller), in a format's run alone and in the rerun of a joined
    /// archive, the archive's call alone (`api::alone`).
    pub other_outfmts: &'a [&'a str],
    /// Receives the posts of the `-html` reports' reads of NCBI's formatter registries
    /// (`report::html_ids::HtmlPost`: `./.ncbirc` and `InitConfig`'s file) where `diagnostics`
    /// takes the repeats of an earlier search of the same call (`api::run`'s searches after the
    /// first, `search_groups`): such a report posts what a run of its format alone posts, and
    /// only its search writes it (line RG T4a2 fix round 2, review c C3 = review d D5); so does
    /// the later search of a call whose formats of the two scope spans are searched apart
    /// (`search_spans_apart`). `None` writes them to `diagnostics` (the command line, every other
    /// caller). Given exactly to a later search of its call (`later_search`), none of whose
    /// formats is the call's first.
    pub html_posts: Option<&'a mut (dyn Write + Send)>,
}

impl<'a> ReportOutputs<'a> {
    /// Whether a format of the outputs is the BLAST archive (outfmt 11).
    pub(crate) fn writes_archive(&self) -> bool {
        self.formats.iter().any(FormatOutput::is_archive)
    }

    /// Whether an error of a report of the BLAST XML family ends this run of blastp or psiblast. In
    /// a call's shared search (`FormatRefusal::Diverges`) it ends the format, and the search goes on
    /// for the others.
    pub(crate) fn ends_at_xml_failure(&self) -> bool {
        self.formats.iter().any(|format| {
            format.refusal.fails_call()
                && crate::report::blast_xml::matrix::is_structured_xml(format.outfmt)
        })
    }

    /// `FormatsAllFailed` where every format of the outputs has failed alone
    /// (`FormatRefusal::end_if_all_failed`), else `Ok`: called by each program after a report of
    /// its formats and before what follows it, so a call whose formats all failed alone ends
    /// where each one's run alone ended.
    pub(crate) fn end_if_all_failed(&self) -> anyhow::Result<()> {
        FormatRefusal::end_if_all_failed(self.formats.iter().map(|format| &format.refusal))
    }

    /// [`Self::end_if_all_failed`] on the way to the messages and the error `ends` of the batch
    /// that ends the run (`None`: the run's end without one): `Ok` where `ends` is itself the end
    /// of a call whose formats have all failed alone (`FormatsAllFailed`), raised where the last
    /// of them failed alone at that batch's own check, after which each format's run alone wrote
    /// the batch's messages before its refusal (line RG item X7-2h PR 1, audit of the `-subject`
    /// finds checks).
    pub(crate) fn end_if_all_failed_before(
        &self,
        ends: Option<&anyhow::Error>,
    ) -> anyhow::Result<()> {
        match ends {
            Some(error) if error.is::<FormatsAllFailed>() => Ok(()),
            _ => self.end_if_all_failed(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452 (cited at
    // `FormatOutput::writes_query_warnings`): a structured report returns before the warnings.
    /// Whether the first written format (`lead`) writes the queries' result warnings with its
    /// reports (a call without one too): a structured format does not
    /// (`ReportFormat::writes_query_warnings`), nor does a later search of its call
    /// (`later_search`), none of whose formats is the call's first. A caller asks once for each
    /// set of warning lines: a refusal between two answers can change them.
    ///
    /// A format that failed alone in an earlier batch writes no more, and its run alone never
    /// reaches the later queries (line RG item X7-2h PR 2, lead item L2L4, part (a) of its
    /// d4fcef86bc). Where the call's first format diverged (`FormatRefusal::Diverged`), its run
    /// alone writes the call's diagnostics (`api::alone`, `call_posts`): what the lead writes to
    /// the shared search's there tells the lines of every format's run from its own (PLAN_X72H
    /// U1b; line WQA's walk F2, merge with PR #2285, 2026-12-28).
    pub(crate) fn first_writes_query_warnings(&self) -> bool {
        !self.later_search()
            && self
                .lead()
                .is_none_or(|lead| self.formats[lead].writes_query_warnings())
    }

    /// The first written format of these outputs (`FormatRefusal::first_written`).
    pub(crate) fn lead(&self) -> Option<usize> {
        FormatRefusal::first_written(self.formats.iter().map(|format| &format.refusal))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
    /// The posts of each query (`posts`, made for the call's first format) as the first written
    /// format (`lead`) writes them to the diagnostics (`query_warnings::lead_posts`), at the
    /// place where a program starts to write its formats, after its last refusal before them.
    /// `by_other`: the throw answer of a format whose batches prefetch by the other answer of
    /// NCBI's `s_PreFetchSeqs`.
    pub(crate) fn lead_posts<'p>(
        &self,
        posts: &'p [crate::report::diag_log::Posts],
        by_other: impl Fn(usize) -> Option<usize>,
    ) -> std::borrow::Cow<'p, [crate::report::diag_log::Posts]> {
        let lead = self.lead().filter(|&lead| lead > 0);
        crate::report::query_warnings::lead_posts(
            posts,
            lead.map(|lead| (by_other(lead), self.first_writes_query_warnings())),
        )
    }

    /// Whether these outputs are a later search of their call (`html_posts` is given: `api::run`'s
    /// searches after the first, and the later search of `search_spans_apart`): the call's first
    /// format is an earlier search's, so every format here is a later format of the call, which
    /// writes the queries' warnings to its receiver (`later_warnings`) or nowhere, as the
    /// command line's run of a format after the first does, and none to the diagnostics, which
    /// repeat the earlier search's.
    pub(crate) fn later_search(&self) -> bool {
        self.html_posts.is_some()
    }

    /// Whether the queries' result warnings are kept for the formats after the first
    /// (`Posts::later`), each of which writes them to its own receiver
    /// (`FormatOutput::later_receivers`): where the caller takes them (`later_warnings`), also
    /// where the first format writes them to the diagnostics (line WQA's walk F2, plan C',
    /// 2026-12-24).
    ///
    /// NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
    pub(crate) fn keeps_later_query_warnings(&self) -> bool {
        self.later_warnings.is_some()
    }

    /// Makes the `-out` file of `run_to_file` (`OutputSink::Out`) where the command line opens its
    /// `-out`: each program's entry calls it after reading the subjects (or the taxid or seqid list
    /// of `-db`) and before processing the options; with an imported strategy, before the database
    /// arguments, after `-query_loc` and before the `-outfmt` value and the subjects
    /// (`import::before_database_of_records`). The other sinks are not opened here.
    pub(crate) fn open_out(&mut self) -> anyhow::Result<()> {
        open_out(&mut self.formats)
    }

    /// The end of a run whose result is `result`: the `-out` file of `run_to_file`
    /// (`OutputSink::Out`) ends as the command line's `-out` stream ends (`OutFile::finish`); the
    /// other sinks are the caller's.
    pub(crate) fn finish_out(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        self.formats
            .iter_mut()
            .fold(result, |result, format| match &mut format.sink {
                OutputSink::Out(out) => out.finish(result),
                _ => result,
            })
    }

    /// The end of the call's run after its error archive (`finish_archive`), whose result is
    /// `result`: the `-out` file of `run_to_file` ends as the command line's `-out` stream ends
    /// (`OutFile::end`: a failed write of the file ends a run that ended well with exit status 6);
    /// the other sinks are the caller's.
    pub(crate) fn end_out(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        self.formats
            .iter_mut()
            .fold(result, |result, format| match &mut format.sink {
                OutputSink::Out(out) => out.end(result),
                _ => result,
            })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627 (cited at
    // `app::early_format_choice`)
    /// Each requested format as the command line's early reading of its `-outfmt` reads it before
    /// the option handlers (`app::early_format_choice`), with LOSAT's refusal of a format that
    /// `program` does not write (`EarlyFormat::report_format`, with the format's `-out`,
    /// `FormatOutput::side_out` of the run's `out`). `strategy`: the argv names a search strategy
    /// file (`-export_search_strategy`), with which a value that does not parse is left to the
    /// program's formatting handler, after the arguments' own errors, as on the command line (line
    /// RG F1w review 2, S-a: LOSAT Web gives such a value as the run's one format and as the
    /// arguments' `-outfmt`, which the handlers read again).
    pub(crate) fn early_choices(
        &self,
        program: crate::blastinput::app::Program,
        out: Option<&Path>,
        strategy: bool,
    ) -> anyhow::Result<Vec<crate::blastinput::app::EarlyFormat>> {
        self.formats
            .iter()
            .map(|format| {
                let choice = crate::blastinput::app::early_format_choice(format.outfmt, strategy)?;
                choice.report_format(program, format.side_out(out))?;
                Ok(choice)
            })
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:887-899
    /// The first requested format that is an XInclude format (13, 14) whose side files have no
    /// file name to go by (`FormatOutput::side_out` of the run's `-out` `out`: no
    /// `api::run_to_file` file and no receiver of them), for which NCBI's `UseXInclude` fails
    /// (`blastinput::app::xinclude_check_for`, the one check of the command line and the library).
    pub(crate) fn xinclude_choice(
        &self,
        out: Option<&std::path::Path>,
    ) -> anyhow::Result<Option<crate::blastinput::app::FormatChoice>> {
        for format in &self.formats {
            let choice = crate::blastinput::app::parse_formatting_string(format.outfmt)?;
            if crate::blastinput::app::xinclude_check_for(&choice, format.side_out(out)).is_err() {
                return Ok(Some(choice));
            }
        }
        Ok(None)
    }

    /// NCBI's error of the first XInclude format without a file name (`xinclude_choice`). Each
    /// program's entry calls it where its command line makes the formatter: after `Query is
    /// Empty!` and the subjects' warnings.
    pub(crate) fn xinclude_check(&self, out: Option<&std::path::Path>) -> anyhow::Result<()> {
        match self.xinclude_choice(out)? {
            Some(choice) => crate::blastinput::app::xinclude_check_for(&choice, None),
            None => Ok(()),
        }
    }

    /// Whether every requested format is the BLAST archive (outfmt 11), which NCBI's apps but
    /// psiblast write without fetching the report's sequences ahead
    /// (`blastinput::app::check_search_environment`); a call without formats (hit records
    /// only) is not.
    pub(crate) fn only_archive(&self) -> bool {
        !self.formats.is_empty() && self.formats.iter().all(FormatOutput::is_archive)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-916
    /// `handle` with the `-outfmt` text of the requested archive format: an error archive
    /// follows that text (`ArchiveHandle::with_outfmt_text`). Each archive format of the call
    /// takes the messages of a run of it alone (`ArchiveHandle::with_archives`).
    pub(crate) fn with_archive_outfmt(
        &self,
        handle: crate::report::archive::ArchiveHandle,
    ) -> crate::report::archive::ArchiveHandle {
        let archives = self
            .formats
            .iter()
            .enumerate()
            .filter(|(_, format)| format.is_archive())
            .map(|(index, _)| index);
        match self.formats.iter().find(|format| format.is_archive()) {
            Some(format) => handle
                .with_outfmt_text(format.outfmt)
                .with_archives(archives),
            None => handle,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
    /// The end of a run with a BLAST archive (outfmt 11) that `result` closes: NCBI writes an
    /// error archive after the archives of the batches before when the application stops with one
    /// of its own errors, and when the run ends with messages that no archive carried. `no_query`:
    /// the run ended at `Query is Empty!`, where NCBI returns before its `PrintErrorArchive`.
    ///
    /// The `-out` file of `run_to_file` ends first, as the command line's report stream ends
    /// (`~CBlastFormat`, `CATCH_ALL`) before `PrintErrorArchive`, and the archive is written on
    /// its stream (`OutFile`): what that stream posted before is the call's diagnostics, and its
    /// posts while it writes the archive come after the error's text on the command line's
    /// standard error (`archive::write_error_archive_after_post`), so they end the error's
    /// message.
    ///
    /// A library call that its caller stopped writes no error archive, and makes no file for one.
    pub(crate) fn finish_archive(
        &mut self,
        handle: &crate::report::archive::ArchiveHandle,
        no_query: bool,
        result: anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let mut result = self.finish_out(result);
        let _ = self.diagnostics.flush();
        crate::utils::stop::check()?;
        // Each archive format ends as a run of it alone (`ArchiveHandle::with_archives`), in the
        // order of the formats; a failed write of an error archive is the call's error where the
        // call ended whole, the first in that order.
        let archives: Vec<usize> = self
            .formats
            .iter()
            .enumerate()
            .filter(|(_, format)| format.is_archive())
            .map(|(index, _)| index)
            .collect();
        let mut write_error = None;
        for index in archives {
            handle.set_format(index, true);
            let format = &mut self.formats[index];
            // An archive that diverged in a call's shared search, or that the shared search's own
            // error diverges, ends in its run alone, which writes its error archive
            // (`api::alone`): the shared search writes none of it.
            if format.refusal.ends_alone(&result) {
                continue;
            }
            // `PrintErrorArchive` reads this archive's `-outfmt` text.
            let handle = &handle.clone().with_outfmt_text(format.outfmt);
            // The error that failed the archive alone (`FormatRefusal::FailsAlone`: the joined
            // archive of psiblast's rounds, `api::alone`) ended the archive's own run
            // there: the error archive is that run's, whatever `result` is (another format's, or a
            // later query's). An archive that the engine stopped writes none
            // (`ArchiveDiverged` is no error of a run, so it has no lines): its own run does.
            let refused = format.refusal.refused_error();
            let failed_alone = refused.is_some();
            let lines = match (refused, &result) {
                // The errors of `Run`, the files' among them (`run_local_database` opens no file
                // that the argument handling opens).
                (Some(error), _) | (None, Err(error)) => {
                    crate::report::archive::error_lines(error, true)
                        .or_else(|| crate::report::archive::silent_end_lines(handle, error))
                }
                (None, Ok(())) if no_query => None,
                (None, Ok(())) => handle.has_messages().then(Vec::new),
            };
            let Some(lines) = lines else {
                continue;
            };
            // `PrintErrorArchive` opens `-out` before the archive's encoding is read
            // (`ARCHIVE_FORMAT`, which can write nothing), and ignores a file it cannot open: the
            // file of `run_to_file` is made here when the search ended before making it.
            if let (OutputSink::Out(out), true) = (&mut format.sink, handle.error_archive_enabled())
            {
                let _ = out.make();
            }
            let written = {
                let mut writer = crate::report::ostream::NcbiOstream::sink(&mut format.sink)?;
                crate::report::archive::write_error_archive(handle, &lines, &mut writer)
                    .and_then(|()| writer.flush().map_err(anyhow::Error::from))
            };
            if let (Err(error), OutputSink::Out(out)) = (&mut result, &format.sink) {
                let after = out.posts().take();
                if let Some(native) = error.downcast_mut::<crate::cli::NativeError>() {
                    native.message.extend_from_slice(&after);
                }
            }
            // The archive that failed alone ends with its own error (the caller takes it from the
            // refusal), not with a failed write after it.
            if result.is_ok() && !failed_alone {
                if let Err(error) = written {
                    write_error.get_or_insert(error);
                }
            }
        }
        if let Some(error) = write_error {
            return Err(error);
        }
        result
    }

    /// Runs `f` with the same outputs and a diagnostics stream that also saves what it
    /// writes as the messages of the BLAST archive (outfmt 11) of `handle`.
    pub(crate) fn with_archive_diagnostics<R>(
        &mut self,
        handle: crate::report::archive::ArchiveHandle,
        f: impl FnOnce(&mut ReportOutputs<'_>) -> R,
    ) -> R {
        let (formats, diagnostics, parts) = self.split();
        let mut tee = crate::report::archive::DiagTee::new(diagnostics, handle);
        parts.with_diagnostics(formats, &mut tee, f)
    }

    // No NCBI counterpart: NCBI's applications give the search no callback.
    /// Runs `f` with the same outputs, whose diagnostics take nothing more once the caller of the
    /// library call with `signal` asked to stop (`utils::stop::StoppingLines`): what a run says of
    /// an error, or of loads that the stop cut short, is not said of a stopped call.
    pub(super) fn with_stopping_diagnostics<R>(
        &mut self,
        signal: Option<&crate::utils::stop::StopSignal>,
        f: impl FnOnce(&mut ReportOutputs<'_>) -> R,
    ) -> R {
        let Some(signal) = signal else {
            return f(self);
        };
        let (formats, diagnostics, parts) = self.split();
        let mut lines = crate::utils::stop::StoppingLines::new(diagnostics, signal.clone());
        parts.with_diagnostics(formats, &mut lines, f)
    }

    /// The outputs as their formats, their diagnostics stream and the rest (`ViewParts`), for a
    /// view of them that sees the formats through other sinks or the diagnostics through another
    /// stream (`ViewParts::view`).
    fn split(
        &mut self,
    ) -> (
        &mut Vec<FormatOutput<'a>>,
        &mut (dyn Write + Send),
        ViewParts<'_, 'a>,
    ) {
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = self;
        (
            formats,
            &mut **diagnostics,
            ViewParts {
                other_outfmts,
                later_warnings,
                hits,
                observer,
                html_posts,
            },
        )
    }

    /// The refusal of each format of a view (`ViewParts::view`), which `FormatOutput::take_back`
    /// gives back to the formats it was lent from.
    pub(super) fn into_refusals(self) -> Vec<FormatRefusal> {
        self.formats
            .into_iter()
            .map(|format| format.refusal)
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:250-262 (cited at
    // `strategy::check_report_stream`): the report stream before NCBI's first request.
    /// A run of records (each program's `run_local` and `run_local_database`) as the command
    /// line's run of the argv starts and ends: `run` searches and reports, with the BLAST archive
    /// (outfmt 11) of `archive`, whose diagnostics stream saves the messages
    /// (`with_archive_diagnostics`). The run of an imported search strategy (the import of `args`)
    /// first takes the arguments that NCBI takes before the database arguments
    /// (`import::before_database_of_records`), and its archive holds the import's warnings too,
    /// which the entry posted (`ImportRun::post_warnings`). The run ends with the search strategy file of
    /// the arguments (`strategy`, `strategy::end_run`, LOSAT Web's:
    /// `strategy::open_strategy_file_in`), and then the archive's error archive (`finish_archive`;
    /// `no_query`: the run has no query, NCBI's `Query is Empty!`). Each format's writer takes the
    /// run's bytes as the command line's report stream takes them: where LOSAT refuses the strategy
    /// file at NCBI's first request (`strategy::check_report_stream`), what a format was written
    /// before that point (NCBI's prolog) stays before the refusal, and a run that NCBI ends before
    /// it keeps what each format was written. The run sees each `File` sink as its file, kept from
    /// the run's first write to its end (`with_kept_files`).
    pub(crate) fn run_records<A: crate::report::archive::read::import::StrategyArgs>(
        &mut self,
        args: A,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        no_query: bool,
        run: impl FnOnce(A, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        // The strategy file of a call of several formats (`strategy::CallStrategy`): the call's
        // shared search writes it until the call's first format ends in its run alone, which
        // writes the rest of it.
        let call = self.call_strategy();
        if let (Some(strategy), Some((call, alone))) = (strategy, &call) {
            if *alone {
                strategy.continue_call(call)?;
            } else {
                strategy.join_call(std::sync::Arc::clone(call));
            }
        }
        let run = |outputs: &mut ReportOutputs<'_>| {
            crate::report::archive::read::import::before_database_of_records(
                &args,
                &mut outputs.formats,
                &mut *outputs.diagnostics,
                archive,
            )?;
            run(args, outputs)
        };
        self.with_kept_files(|outputs| {
            let result = match archive {
                Some(handle) => outputs.with_archive_diagnostics(handle.clone(), run),
                None => run(outputs),
            };
            // A call whose formats have all failed alone has ended (`FormatsAllFailed`): its run
            // ends as one that searched every batch to the end, each format holding its refusal.
            // A format's own error that no check took ends the run as its writer raised it
            // (`AloneExact::take`).
            let result = match result {
                Err(error) if error.is::<FormatsAllFailed>() => Ok(()),
                result => result.map_err(|error| AloneExact::take(error).0),
            };
            // An error of the shared search itself that diverges the call's first format leaves
            // the file to that format's run alone, as the format's divergence does
            // (`api::alone::Diverging::diverge`).
            if let Some((call, false)) = &call {
                if outputs.first_ends_alone(&result) {
                    call.first_alone();
                }
            }
            let result = crate::report::archive::strategy::end_run(
                strategy,
                &mut *outputs.diagnostics,
                archive,
                result,
            );
            match archive {
                Some(handle) => outputs.finish_archive(handle, no_query, result),
                None => result,
            }
        })
    }

    /// Runs `f` with the same outputs, each `File` sink seen as its file kept for the run
    /// (`OutputSink::Kept`): created where the run first writes it, so a run writes the outfmt 0
    /// to 4 prolog of a file before the search as of every other sink (each program's prologs
    /// before the search, `PrintProlog`) and its reports after it into the same file. Sinks that
    /// name one file share its handle (`KeptFile::of`). The files end with `f`, whose result is
    /// the run's: each file's last flush is checked before the file is dropped (`KeptFile::end`),
    /// and a run that ended well (or with `NativeError::silent_end`) but one of whose writes of a
    /// file failed ends with "BLAST failed to write output", exit status 6
    /// (`NativeError::write_failure`), as the `-out` file of `run_to_file` ends (`OutFile::end`;
    /// Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A), also where the run stopped at the failed
    /// write (`KeptWriteFailure`). A run that failed otherwise keeps its error.
    pub(super) fn with_kept_files(
        &mut self,
        f: impl FnOnce(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        if !self
            .formats
            .iter()
            .any(|format| matches!(format.sink, OutputSink::File(_)))
        {
            return f(self);
        }
        let (formats, diagnostics, mut parts) = self.split();
        let mut kept: Vec<Option<KeptFile>> = Vec::with_capacity(formats.len());
        for format in formats.iter() {
            let file = match format.sink {
                OutputSink::File(path) => Some(KeptFile::of(path, &kept)),
                _ => None,
            };
            kept.push(file);
        }
        let (result, refusals) = {
            let mut view = parts.view(
                formats
                    .iter_mut()
                    .zip(kept.iter_mut())
                    .map(|(format, kept)| FormatOutput {
                        outfmt: format.outfmt,
                        sink: match kept {
                            Some(kept) => OutputSink::Kept(kept),
                            None => format.sink.reborrow(),
                        },
                        // Moved into the view and back after `f` (a format that fails alone).
                        refusal: std::mem::take(&mut format.refusal),
                    })
                    .collect(),
                diagnostics,
            );
            let result = f(&mut view);
            (result, view.into_refusals())
        };
        FormatOutput::take_back(formats, refusals);
        // The files end here (what a write left in a buffer reaches its file), each checked before
        // its drop, whose flush cannot report an error.
        let written = kept
            .iter()
            .flatten()
            .fold(true, |written, kept| kept.end() && written);
        drop(kept);
        match result {
            Err(error)
                if !crate::cli::is_silent_end(&error) && !KeptWriteFailure::is_in(&error) =>
            {
                Err(error)
            }
            result if written => result,
            _ => Err(crate::cli::NativeError::write_failure().into()),
        }
    }
}

/// The fields of a `ReportOutputs` other than its formats and its diagnostics stream
/// (`ReportOutputs::split`), which a view of the outputs borrows as they are.
struct ViewParts<'s, 'a> {
    other_outfmts: &'a [&'a str],
    later_warnings: &'s mut Option<&'a mut [LaterPosts]>,
    hits: &'s mut Option<&'a mut HitsSink<'a>>,
    observer: &'s mut Option<&'a mut (dyn FormatObserver + Send)>,
    html_posts: &'s mut Option<&'a mut (dyn Write + Send)>,
}

impl ViewParts<'_, '_> {
    /// Runs `f` with the outputs of `formats`, their diagnostics stream `diagnostics` and these
    /// parts.
    fn with_diagnostics<R>(
        mut self,
        formats: &mut [FormatOutput<'_>],
        diagnostics: &mut (dyn Write + Send),
        f: impl FnOnce(&mut ReportOutputs<'_>) -> R,
    ) -> R {
        let mut view = self.view(
            formats
                .iter_mut()
                .map(|format| FormatOutput {
                    outfmt: format.outfmt,
                    sink: format.sink.reborrow(),
                    // Moved into the view and back after `f` (a format that fails alone).
                    refusal: std::mem::take(&mut format.refusal),
                })
                .collect(),
            diagnostics,
        );
        let result = f(&mut view);
        let refusals = view.into_refusals();
        FormatOutput::take_back(formats, refusals);
        result
    }

    /// The outputs seen through `formats` (each format's `-outfmt` text, the sink that the step
    /// writes it through, and its refusal, moved into the view and back after it) and the
    /// diagnostics stream `diagnostics`, with the other fields as they are: the one rebuild of the
    /// outputs for a step that sees them through other sinks or another diagnostics stream (the
    /// BLAST archive's saved messages, `ReportOutputs::with_archive_diagnostics`). The view's
    /// refusals go back with `ReportOutputs::into_refusals` and `FormatOutput::take_back`.
    fn view<'v>(
        &'v mut self,
        formats: Vec<FormatOutput<'v>>,
        diagnostics: &'v mut (dyn Write + Send),
    ) -> ReportOutputs<'v> {
        ReportOutputs {
            other_outfmts: self.other_outfmts,
            formats,
            diagnostics,
            later_warnings: self.later_warnings.as_deref_mut(),
            // A later search's `-html` posts go where they went (`ReportOutputs::html_posts`).
            html_posts: self
                .html_posts
                .as_deref_mut()
                .map(|posts| posts as &mut (dyn Write + Send)),
            hits: self
                .hits
                .as_mut()
                .map(|hits| &mut **hits as &mut HitsSink<'_>),
            observer: self
                .observer
                .as_mut()
                .map(|observer| &mut **observer as &mut (dyn FormatObserver + Send)),
        }
    }
}

impl FormatOutput<'_> {
    /// Gives each of `formats` back the refusal of its view (`ReportOutputs::into_refusals`).
    fn take_back(formats: &mut [FormatOutput<'_>], refusals: Vec<FormatRefusal>) {
        for (format, refusal) in formats.iter_mut().zip(refusals) {
            format.refusal = refusal;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:225-226
// One command-line invocation constructs one formatter for its single `-outfmt`.
impl<'a> ReportOutputs<'a> {
    /// The command-line shape: one output format and warnings, no records or observer.
    pub fn single(
        outfmt: &'a (impl AsRef<[u8]> + ?Sized),
        sink: OutputSink<'a>,
        diagnostics: &'a mut (dyn Write + Send),
    ) -> Self {
        Self {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![FormatOutput {
                outfmt: outfmt.as_ref(),
                sink,
                refusal: FormatRefusal::FailsCall,
            }],
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        }
    }
}

#[cfg(test)]
#[path = "local_blast_tests/mod.rs"]
pub(super) mod local_blast_tests;
