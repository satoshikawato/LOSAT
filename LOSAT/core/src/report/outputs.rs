//! The outputs of a search: where each requested output format is written (`OutputSink`,
//! `OutFile`), what an error of its report does (`FormatRefusal`), and the observer of the
//! formatters (`FormatObserver`, `FormatProbe`), shared by every program's reports.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::SubjectScores;

mod id;
pub(crate) use id::DebugBytes;
pub use id::Id;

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
    pub(crate) fn open(&mut self) -> io::Result<Box<dyn Write + '_>> {
        Ok(match self {
            OutputSink::Stdout => Box::new(BufWriter::new(io::stdout())),
            OutputSink::File(_) => {
                unreachable!("a File sink is opened as its run's KeptFile (run_records)")
            }
            OutputSink::Writer(writer) | OutputSink::Files(writer, _) => Box::new(&mut **writer),
            OutputSink::Out(out) => Box::new(&mut **out),
            OutputSink::Kept(kept) => Box::new(kept.open()?),
            OutputSink::Report(stream) => Box::new(&mut **stream),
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
    pub(crate) fn reborrow(&mut self) -> OutputSink<'_> {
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
pub(crate) struct KeptWriteFailure(io::Error);

impl KeptWriteFailure {
    /// `error` of a write or flush of the file, marked as the file's failure.
    fn of(error: io::Error) -> io::Error {
        io::Error::new(error.kind(), KeptWriteFailure(error))
    }

    /// Whether the run's error `error` is a `KeptFile`'s failed write or flush, anywhere in its
    /// chain.
    pub(crate) fn is_in(error: &anyhow::Error) -> bool {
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
fn kept_key(path: &Path) -> std::path::PathBuf {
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
    pub(crate) fn of(path: &Path, before: &[Option<KeptFile>]) -> Self {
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
    pub(crate) fn end(&self) -> bool {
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
            // A call that goes on after a first attempt failed (`run::refusal_end`'s probe) meets
            // the same error again where its run makes the file: `create_out_file`'s, which is the
            // same for every failure of it.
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
    pub(crate) fn take(&self) -> Vec<u8> {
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

/// The report of the `-outfmt` value `outfmt` (`None` for a value that NCBI's reading refuses).
fn report_format_of(outfmt: impl AsRef<[u8]>) -> Option<crate::blastinput::app::ReportFormat> {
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
    /// `FailsCall` of a format of a call whose formats are searched apart, where two of its
    /// searches have a format that fails the call (`ReportOutputs::search_apart`, `api::run`'s
    /// searches of its groups, `SpanCalls`): the error fails the call as `FailsCall`'s, and `check`
    /// notes it with the format's place in the call (`CallPlace`), by which the call takes, of its
    /// searches' errors, that of the formats' lowest place. The call gives the format the refusal
    /// it had back after the search; a caller never sees it.
    #[doc(hidden)]
    FailsCallAt(CallPlace),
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
    pub(crate) fn check(&mut self, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        match (checked, &*self) {
            (_, FormatRefusal::Refused(_)) => Ok(false),
            (Ok(()), _) => Ok(true),
            (Err(error), FormatRefusal::FailsCall) => Err(error),
            (Err(error), FormatRefusal::FailsCallAt(place)) => {
                place.note(&error);
                Err(error)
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

    /// Whether the format failed alone (`Refused`): the call writes no more of its report
    /// (`FailsAlone`).
    pub(crate) fn refused(&self) -> bool {
        matches!(self, FormatRefusal::Refused(_))
    }

    /// Whether an error of the format fails the call (`FailsCall`, and `FailsCallAt` of a format
    /// of a call whose formats are searched apart): `check` gives the error back.
    pub(crate) fn fails_call(&self) -> bool {
        matches!(
            self,
            FormatRefusal::FailsCall | FormatRefusal::FailsCallAt(_)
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

    /// `refused_error`, to replace before the caller takes it (the error of a format's run alone
    /// in place of LOSAT's refusal of its stop, `ReportOutputs::alone_stop_errors`), the place of
    /// the refusal kept.
    pub(crate) fn refused_error_mut(&mut self) -> Option<&mut anyhow::Error> {
        let FormatRefusal::Refused(error) = self else {
            return None;
        };
        if error.is::<OrderedRefusal>() {
            return (error.downcast_mut::<OrderedRefusal>()).map(|ordered| &mut ordered.error);
        }
        Some(error)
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

/// The place of a format in a call whose formats are searched apart (`FormatRefusal::FailsCallAt`)
/// and the errors that the checks of the call's formats failed the call with, each noted with its
/// format's place (`CallPlace::note`). One pointer, so that a refusal keeps the size of its error
/// and tag.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct CallPlace(pub(crate) std::sync::Arc<PlacedFormat>);

/// What a `CallPlace` points to: the format's place and the call's errors, and the place of the
/// format in the call around this one (`outer`: `api::run`'s, around a search apart inside one of
/// its searches), where its errors are noted too.
#[derive(Debug)]
pub(crate) struct PlacedFormat {
    pub(crate) place: usize,
    pub(crate) failed: CallFailures,
    pub(crate) outer: Option<CallPlace>,
}

/// The errors with which the checks of a call's formats failed it (`CallPlace`): each error's
/// object, by its address and text, and its format's place in the call.
pub(crate) type CallFailures = std::sync::Arc<std::sync::Mutex<Vec<(usize, String, usize)>>>;

impl CallPlace {
    /// Notes that `error` fails the call at this format's place.
    pub(super) fn note(&self, error: &anyhow::Error) {
        let cause: &(dyn std::error::Error + 'static) = &**error;
        {
            let mut failed = self
                .0
                .failed
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            // An error whose object took the place of a dropped one replaces its note.
            failed.retain(|(at, ..)| *at != error_address(cause));
            failed.push((error_address(cause), cause.to_string(), self.0.place));
        }
        if let Some(outer) = &self.0.outer {
            outer.note(error);
        }
    }

    /// The place of the format whose check failed the call with `error` (`note`; the error, or a
    /// cause of it that a context wraps), `None` for an error that no format's check gave.
    pub(crate) fn of(failed: &CallFailures, error: &anyhow::Error) -> Option<usize> {
        let failed = failed
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        error.chain().find_map(|cause| {
            failed
                .iter()
                .find(|(at, text, _)| *at == error_address(cause) && *text == cause.to_string())
                .map(|&(.., place)| place)
        })
    }
}

/// The address of the error object `error` (in its allocation, which stays where the
/// `anyhow::Error` that holds it moves).
fn error_address(error: &(dyn std::error::Error + 'static)) -> usize {
    (error as *const dyn std::error::Error).cast::<()>() as usize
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
        keeps: bool,
        later: &'s mut Option<&mut [Vec<u8>]>,
        index: usize,
        later_search: bool,
    ) -> LaterReceivers<'s> {
        later_receivers(|| self.report_format(), keeps, later, index, later_search)
    }

    /// Whether this output is the BLAST archive (outfmt 11).
    pub(crate) fn is_archive(&self) -> bool {
        self.report_format() == Some(crate::blastinput::app::ReportFormat::ArchiveFormat)
    }
}

/// A format's receivers among the caller's (`ReportOutputs::later_warnings`), `later_receivers`:
/// at most one of them is the format's place.
#[derive(Default)]
pub(crate) struct LaterReceivers<'s> {
    /// Of the queries' result warnings that the format's reports write
    /// (`QueryWarnings::with_later`).
    pub(crate) warnings: Option<&'s mut Vec<u8>>,
    /// Of the posts that the BLAST archive's writer makes while it writes the archive
    /// (`report::archive::write_archive`'s diagnostics, `QueryWarnings::with_archive_posts`).
    pub(crate) archive_posts: Option<&'s mut Vec<u8>>,
}

// NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
/// The receivers, among the caller's (`later`, `ReportOutputs::later_warnings`; the format is the
/// call's `index`th), of a format whose report is `report_format` (`None`: a value that NCBI's
/// reading refuses): what the format's writer writes there is what the command line's run of the
/// format alone writes to standard error and the call's shared diagnostics do not have, which
/// the caller adds after them (LOSAT Web: after the argv's own text, stream 3). A run calls this
/// at every batch's report, so the format's value is read only where the caller has a receiver
/// (the command line has none).
/// - `warnings`: the queries' result warnings that its reports write, before each query's report:
///   `None` where they are not kept for the later formats (`keeps`,
///   `ReportOutputs::keeps_later_query_warnings`) or the format's report writes none.
/// - `archive_posts`: where the format is the BLAST archive (outfmt 11) and not the call's first
///   format, the posts that its writer makes while it writes the archive (NCBI's posts of the
///   bytes that the archive's stream replaces), as a later format's own lines; the archive's
///   handle saves them as it saves them on the command line (`ArchiveHandle::write_post`). The
///   first format's go to the diagnostics, as the command line's (coordinator decision D-42-2 of
///   line WUX, 2026-12-15, Owner-delegated). In the later search of a call
///   (`ReportOutputs::later_search`), every format is a later format of the call, the archive at
///   the later search's first place too (`index` counts from 0 there).
pub(crate) fn later_receivers<'s>(
    report_format: impl FnOnce() -> Option<crate::blastinput::app::ReportFormat>,
    keeps: bool,
    later: &'s mut Option<&mut [Vec<u8>]>,
    index: usize,
    later_search: bool,
) -> LaterReceivers<'s> {
    use crate::blastinput::app::ReportFormat;
    let Some(place) = later.as_deref_mut().and_then(|later| later.get_mut(index)) else {
        return LaterReceivers::default();
    };
    match report_format() {
        Some(ReportFormat::ArchiveFormat) => LaterReceivers {
            warnings: None,
            archive_posts: (index > 0 || later_search).then_some(place),
        },
        report_format => LaterReceivers {
            warnings: (keeps && report_format.is_none_or(ReportFormat::writes_query_warnings))
                .then_some(place),
            archive_posts: None,
        },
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
    pub id: Id,
    /// The letters of the sequence whose `saccver` `id` is (the holder's length, the tables'
    /// `slen`, where `id` is the holder's).
    pub length: usize,
}

/// A subject of a search's final hit list that NCBI's scope finds as a query, whose rows the
/// reports read from that query's Bioseq (`FormatObserver::found_subjects`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoundSubject {
    /// The pair's `Hit::q_idx` and `Hit::s_idx` in the hit list.
    pub pair: (u32, u32),
    /// The found query's `saccver`, as the tables write it for the subject.
    pub id: Id,
    /// The found query's letters, the tables' `slen`.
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
            id: Id::new(&bioseq.tabular_ids()[2]),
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
    /// a subject (its defline and length line), which precedes the first HSP of that
    /// subject, `first_hsp`, and the HSPs of the copies of one database record that follow it
    /// and that the heading also covers (`report::db_subject::joins_as_copy`). Every byte
    /// written for that format before this call has reached its sink. Formatters without
    /// subject headings never call it.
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
    /// The sequences that `Hit::s_idx` of a database search's final hit list (`ReportOutputs::hits`)
    /// names, by that index. The call comes once, with `ReportOutputs::hits` only (the program
    /// does not make these values otherwise).
    fn database_subjects(&mut self, _subjects: Vec<ReportedSubject>) {}

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
    // NCBI's tables read a subject's id and length from the Bioseq that the scope finds for the
    // Seq-align's id, a query's where the scope holds one of that id.
    /// The subjects of the final hit list (`ReportOutputs::hits`) that the scope finds as queries,
    /// whose ids and lengths the tables write for them. The call comes once, with
    /// `ReportOutputs::hits` only, and only from a search with such subjects.
    fn found_subjects(&mut self, _subjects: Vec<FoundSubject>) {}

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
    /// Whether the observer reads `subject_scores`: the program does not make them otherwise.
    fn wants_subject_scores(&self) -> bool {
        false
    }

    /// The values of NCBI's description table (`-sorthits`) of each subject of the final hit list
    /// (`ReportOutputs::hits`), in the order of the subjects' first HSPs, whatever the formats and
    /// `-num_descriptions` are. The call comes once for a hit list, after it, with
    /// `ReportOutputs::hits` and `wants_subject_scores` only, and not in a PHI-BLAST call, whose
    /// queries have a table per pattern occurrence.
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
    /// the next hit list (`ReportOutputs::hits`), its HSP events, `query_stats` (whose `q_idx` is
    /// 0, the round's only query) and `database_subjects` belong to that round, and its HSP
    /// numbers start again at 0. A search without rounds never calls it.
    fn round_begin(&mut self, _query: usize, _round: u32) {}

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:525-528
    /// The rounds of the searched query `query` converged (NCBI's `HasConverged`): every subject
    /// below `-inclusion_ethresh` in its last round was below it in the round before too. It
    /// comes after the query's last round, whatever the formats.
    fn rounds_converged(&mut self, _query: usize) {}

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
    // NCBI's PHI-BLAST search gives one result set per pattern occurrence of a query
    // (`PHIBlast_HSPResultsSplit`); the call's hit list (`ReportOutputs::hits`) holds them one
    // after the other.
    /// psiblast's PHI-BLAST search (`-phi_pattern`; item PS8b): the pattern occurrence (1-based)
    /// of each HSP of the call's hit list (`ReportOutputs::hits`), by its index there. The call
    /// comes before the hit list is handed over, only in a PHI-BLAST call.
    fn phi_occurrences(&mut self, _occurrences: Vec<u32>) {}
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
/// The observer of one output format, as handed to that format's formatter.
pub struct FormatProbe<'o> {
    observer: &'o mut dyn FormatObserver,
    format: usize,
}

impl<'o> FormatProbe<'o> {
    pub fn new(observer: &'o mut dyn FormatObserver, format: usize) -> Self {
        Self { observer, format }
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

impl FormatOutput<'_> {
    /// Gives each of `formats` back the refusal of its view (`ReportOutputs::into_refusals`).
    pub(crate) fn take_back(formats: &mut [FormatOutput<'_>], refusals: Vec<FormatRefusal>) {
        for (format, refusal) in formats.iter_mut().zip(refusals) {
            format.refusal = refusal;
        }
    }
}

#[cfg(test)]
#[path = "outputs_tests.rs"]
mod tests;
