//! The report's output stream as NCBI's writes it: the command line's report stream
//! (`ReportStream`), behind NCBI's buffer of the stream (`cli::NcbiBuffer`, the one model of it,
//! `cli/stdio_buffer.rs`), the stream that NCBI's formatter writes to (`NcbiOstream`) and the tie of
//! standard error to standard output (`tie_standard_output`).

use std::io::Write as _;

use crate::cli::{NcbiBuffer, NcbiStdio, Written, NCBI_BUFSIZ};
use crate::report::left_out::{Journal, JournaledDevice, Journaling};
use crate::report::serial::out_buffer::{BufferPiece, FailedWindow, PassSink};

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:116-119
/// NCBI's region of the report where an insertion is made: what NCBI's code does where the stream's
/// exception (the `badbit` of its `exceptions` mask, which `CBlastFormat` sets) is thrown. The
/// formatter declares it (`ReportWrite::site`) before it writes there; a report starts in `Report`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Site {
    /// The exception reaches the application's `CATCH_ALL`: "BLAST failed to write output", exit
    /// 6 (`blast_app_util.hpp:252-255`).
    Report,
    /// The alignments of outfmt 0-4 (`CDisplaySeqalign::DisplaySeqalign`), from the flush of
    /// the `Alignments` heading's `endl` to the flush at their end: the vestigial `out2`, a
    /// `CObjectOStream` on the report's stream (`showalign.cpp:1931`), flushes the stream again
    /// in its destructor and posts 802.4 (`objostr.cpp:317-324`), then as `Report`. On standard
    /// output the post's `cerr` flushes the failed `cout` first (the tie, `ncbidiag.cpp:6476-6493`)
    /// and that throws inside `~CNcbiDiag`: `std::terminate`; a `cerr` that failed before flushes
    /// no tie (`Core::tied_posts`), so the post is dropped and the run ends as on a file.
    Alignments,
    /// A `CBlastTabularInfo` lives (outfmt 6, 7, 10; `blast_format.cpp:773-782`, `:2234-2235`):
    /// its destructor flushes the failed stream again (`tabular.cpp:160-163`), the exception
    /// leaves an implicitly `noexcept` destructor: `std::terminate`.
    Tabular,
    /// SAM (outfmt 17): `CSAM_Formatter` holds the report and writes it in its destructor
    /// (`sam_formatter.cpp:313-316`), a member of `CBlastFormat` destroyed after the body of
    /// `~CBlastFormat` resets the stream's exceptions (`blast_format.hpp:415`): NCBI does not
    /// report a failed write (exit status 0); the run goes on, and LOSAT's run ends with "BLAST
    /// failed to write output", exit status 6 (`ReportStream::end`; Owner decision RGCUT-1,
    /// 2026-12-04, Q-RGCUT=A: a run that failed always ends non-zero).
    Silent,
    /// One query's `Iteration` of BLAST XML (outfmt 5), from its first insertion to its last
    /// (`s_BlastXMLAddIteration`, inside the `try` of `BlastXML_FormatReport`,
    /// blastxml_format.cpp:745-764): the exception is caught there, the failure post that names
    /// the function and `Q(0/1` (sic) is made, and the run goes on with the next query,
    /// whose first insertion into the bad stream throws again. The error of the failed insertion
    /// is `ReportWriteFailure::caught` (`is_caught_report_write_failure`): the query's report stops
    /// there (no later `Hit` is made). On standard output the post's tie throws
    /// (`std::terminate`).
    XmlIteration,
    /// One object that an object stream of NCBI's writes on the report's stream (`m_Outfile` with
    /// `MSerial_AsnText` and the object, `WriteObject`, serialobject.cpp:815-827: the Seq-annot of
    /// a query in outfmt 8, 9 and 12, the archive of outfmt 11): its buffer (`COStreamBuffer`)
    /// inserts the object in pieces (`FlushBuffer`, at the end `EndOfWrite`), and
    /// `~CObjectOStream`'s `Close` flushes the stream (`ReportWrite::ncbi_flush`). A failed
    /// insertion throws `ios_base::failure` through the object's frames (they catch `CException`s
    /// only, objstack.hpp:201-214); `Close` clears the stream's state
    /// (`STemporarilyClearStreamState`) and writes its buffer again, the failed piece and the bytes
    /// it left there (`Core::close_rewrite`, a write of the device): where that write fails too (a
    /// file's buffer keeps the bytes it could not write, as NCBI BLAST+ 2.17.0's `-out` runs show),
    /// it posts 802.4; the exception ends the run at `CATCH_ALL`. Where only `Close`'s flush fails,
    /// its destructor's catch posts 802.4 and the run goes on with a bad stream, whose next
    /// object's first piece fails at the stream's sentry (and is written again at its `Close`). On
    /// standard output each post's tie throws (`std::terminate`; where the posts flush it,
    /// `Core::tied_posts`, else as on a file). LOSAT inserts the object whole, or in parts of its
    /// own, or as NCBI's pieces; a failure of its device write leaves NCBI's end undecided
    /// (`is_undecided_report_write_failure`), and NCBI's pieces of the object decide it
    /// (`ReportWrite::resolve_object`).
    Serial,
    /// The end of such an object whose JSON stream threw at a NaN or an infinity (outfmt 12,
    /// `JsonThrow`), after its buffer's writes before the value (`Serial`): `ThrowError1`'s
    /// `DefaultFlush` writes what the buffer holds and flushes the stream, inside a catch of every
    /// exception that swallows its failure (the stream stays bad; `Core::resolve_object` keeps
    /// what `Close` writes again, `Core::thrown_close`); then the stream's post (802.5, whose tie
    /// throws on a failed standard output: `std::terminate`), then `~CObjectOStream`'s `Close`
    /// (`ReportWrite::ncbi_flush`), which writes again what failed and posts 802.4 where that
    /// fails too (NCBI BLAST+ 2.17.0 `-out /dev/full`: the 802.5, then the 802.4), and the
    /// exception ends the run.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:910-918
    SerialThrow,
    /// One query's report of outfmt 16 or 15 (`json`), written by an object stream of NCBI's on
    /// the report's stream inside the `try` of `BlastXML2_FormatReport` / `BlastJSON_FormatReport`
    /// (blastxml2_format.cpp:750-763, :877-890): as `Serial` (LOSAT inserts the report whole), but
    /// a failed insertion is caught there after `Close`'s 802.4 (none where `Close`'s write of its
    /// buffer succeeds): `XML format failed` (`JSON format failed`) is posted and the run goes on
    /// (`ReportWriteFailure::caught`); where only `Close`'s flush fails, the 802.4 alone, and the
    /// report ends well.
    Xml2Report { json: bool },
}

impl Site {
    /// The region of a run's report in format `number` (`-outfmt`'s): the tabular reports'
    /// insertions are all made while a `CBlastTabularInfo` lives (outfmt 6, 7, 10 and 20; a
    /// tabular report has no prolog), SAM's after `~CBlastFormat`; every other format starts in
    /// `Report` and declares its other regions (`ReportWrite::site`).
    pub fn of_format(number: i32) -> Site {
        use crate::blastinput::app::ReportFormat;
        match ReportFormat::from_number(number) {
            Some(
                ReportFormat::Tabular
                | ReportFormat::TabularWithComments
                | ReportFormat::CommaSeparatedValues
                | ReportFormat::CommaSeparatedValuesWithHeader,
            ) => Site::Tabular,
            Some(ReportFormat::Sam) => Site::Silent,
            _ => Site::Report,
        }
    }
}

/// What NCBI does when the report's stream failed (`ReportStream::finish`).
#[derive(Clone, Debug, PartialEq, Eq)]
enum Failure {
    /// The exception reached `CATCH_ALL` after the texts `posts` (each ending in a line feed).
    Thrown { posts: String },
    /// `std::terminate`: the C++ runtime's text, then an abort.
    Terminate,
}

/// The text that NCBI BLAST+ 2.17.0 (its Linux build) writes to standard error when its report's
/// stream throws where nothing catches it (a tabular report's destructor flush), before it
/// aborts (exit status 134). Observed, not read from a source: the runs of the device rows of
/// `tests/db_search_manifest/*.device.tsv` (NCBI's standard error frozen as `<row_id>.err`).
pub const TERMINATE_TEXT: &str = "terminate called after throwing an instance of \
'std::__ios_failure'\n  what():  basic_ios::clear: iostream error\n";

/// The prefix of the posts of `program`'s report stream: `[program] `, the application's name in
/// NCBI's posts, or nothing where the application sets no prefix (`program` empty:
/// blast_formatter's, `ReportStream::formatter_output`).
fn post_tag(program: &str) -> String {
    if program.is_empty() {
        String::new()
    } else {
        format!("[{program}] ")
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-324
/// The post of `~CObjectOStream` whose `Close` flushed the failed report stream of `program`
/// (`post_tag`).
pub fn cannot_close_post(program: &str) -> String {
    let tag = post_tag(program);
    format!(
        "Error: (802.4) {tag}[Cannot close serializing output stream] Exception: \
         basic_ios::clear: iostream error\n"
    )
}

/// The error of an insertion into (or a flush of) the report's stream while NCBI's stream throws
/// (`exceptions(badbit)`) and a write of its device failed: the run stops there, as NCBI's
/// exception unwinds; `ReportStream::finish` turns it into NCBI's end (`Site`). Where NCBI's
/// formatter catches the exception (`caught`: `Site::XmlIteration`, whose post the stream has
/// made), the formatter stops that part of the report and goes on.
#[derive(Debug)]
pub struct ReportWriteFailure {
    kind: FailureKind,
}

impl ReportWriteFailure {
    /// The failure of an exception that unwinds (for the tests of the programs' error maps).
    #[cfg(test)]
    pub(crate) fn thrown() -> Self {
        ReportWriteFailure {
            kind: FailureKind::Thrown,
        }
    }

    /// The undecided device failure of a whole serial object (for the tests of `write_archive`).
    #[cfg(test)]
    pub(crate) fn undecided() -> Self {
        ReportWriteFailure {
            kind: FailureKind::Undecided,
        }
    }
}

/// What the formatter does with a `ReportWriteFailure`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FailureKind {
    /// NCBI's exception unwinds: the run stops.
    Thrown,
    /// NCBI's formatter catches it (`Site::XmlIteration`): that part of the report stops.
    Caught,
    /// A device write of an object of NCBI's object streams (`Site::Serial`, `Site::Xml2Report`)
    /// failed: NCBI's end depends on the pieces of the object (`ReportWrite::resolve_object`).
    Undecided,
}

impl std::fmt::Display for ReportWriteFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("BLAST failed to write output")
    }
}

impl std::error::Error for ReportWriteFailure {}

/// Whether `error` is the report stream's failure (`ReportWriteFailure`).
pub fn is_report_write_failure(error: &std::io::Error) -> bool {
    error
        .get_ref()
        .is_some_and(|inner| inner.is::<ReportWriteFailure>())
}

/// Whether the run's error `error` is the report stream's failure whose exception NCBI's formatter
/// does not catch (`ReportWriteFailure`, anywhere in its chain, other than `caught`): NCBI's
/// exception, thrown where a write of the report failed, ends the run there (`ReportStream::finish`
/// makes NCBI's end of it), so nothing that NCBI does after that point is made (the search
/// strategy's later requests, `archive::strategy::end_run`).
pub fn ends_at_report_failure(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        cause
            .downcast_ref::<std::io::Error>()
            .is_some_and(|io| is_report_write_failure(io) && !is_caught_report_write_failure(io))
    })
}

/// Whether `error` is the report stream's failure in a region whose exception NCBI's formatter
/// catches (`ReportWriteFailure::caught`, `Site::XmlIteration`): the formatter stops that part
/// of the report (its post is made) and goes on.
pub fn is_caught_report_write_failure(error: &std::io::Error) -> bool {
    failure_kind(error) == Some(FailureKind::Caught)
}

/// Whether `error` is the failed device write of an object of NCBI's object streams
/// (`Site::Serial`, `Site::Xml2Report`): the writer hands NCBI's pieces of the object and its bytes
/// to `ReportWrite::resolve_object`, which ends it as NCBI's does.
pub fn is_undecided_report_write_failure(error: &std::io::Error) -> bool {
    failure_kind(error) == Some(FailureKind::Undecided)
}

fn failure_kind(error: &std::io::Error) -> Option<FailureKind> {
    error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<ReportWriteFailure>())
        .map(|failure| failure.kind)
}

fn write_failure() -> std::io::Error {
    std::io::Error::other(ReportWriteFailure {
        kind: FailureKind::Thrown,
    })
}

pub(crate) fn caught_failure() -> std::io::Error {
    std::io::Error::other(ReportWriteFailure {
        kind: FailureKind::Caught,
    })
}

// NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873 (cited at
// `Core::failed_ncbi_write`: SIGPIPE keeps its default action)
/// Whether the failed write `error` is one that ends NCBI's process by SIGPIPE: a closed pipe,
/// outside Windows (exit status 141, no text). LOSAT's runtime ignores the signal: a tool's stream
/// (`ReportStream::tool_file`) returns the error from that write, and the tool ends at once with
/// LOSAT's text of a failed write, exit status 6, as the search programs end
/// (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10; Owner 2026-12-04 Q-RGT-PIPE=A). On Windows
/// NCBI's write fails without a signal, as any failed write.
pub(crate) fn ends_like_sigpipe(error: &std::io::Error) -> bool {
    cfg!(not(windows)) && error.kind() == std::io::ErrorKind::BrokenPipe
}

/// How a tool's output ended (`ReportStream::finish_tool`, `report::run_files::OpenFiles::
/// finish_streams`), which decides the end of its run (`ncbi_app::run_app_target`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum StreamEnd {
    /// Every write was made.
    Written,
    /// A write met a pipe whose reader has closed it (`ends_like_sigpipe`), where NCBI's process
    /// ended (SIGPIPE, exit status 141): the run ends as `Failed` ends it, the status of the run
    /// after that write aside (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10; Owner 2026-12-04
    /// Q-RGT-PIPE=A, which replaced the exit status 0 of Q-KD-1=A).
    Closed,
    /// A write failed otherwise (a full disk, a file size limit; NCBI's `badbit`, which NCBI's
    /// tools never read, exit status 0): the run ends with "BLAST failed to write output", exit
    /// status 6 (`cli::NativeError::write_failure`; line RG's RGCUT-1, Owner 2026-12-04
    /// Q-RGCUT=A: a failed run ends with an exit status other than 0).
    Failed,
}

impl StreamEnd {
    /// The end of two outputs of one run: a failed write wins, so that a closed pipe elsewhere
    /// does not hide it; then a closed pipe.
    pub(crate) fn and(self, other: StreamEnd) -> StreamEnd {
        match (self, other) {
            (StreamEnd::Failed, _) | (_, StreamEnd::Failed) => StreamEnd::Failed,
            (StreamEnd::Closed, _) | (_, StreamEnd::Closed) => StreamEnd::Closed,
            _ => StreamEnd::Written,
        }
    }
}

/// The error of an operation of a tool's stream that met a closed pipe (`Core::closed`).
fn closed_pipe() -> std::io::Error {
    std::io::Error::from(std::io::ErrorKind::BrokenPipe)
}

fn undecided_failure() -> std::io::Error {
    std::io::Error::other(ReportWriteFailure {
        kind: FailureKind::Undecided,
    })
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:893-896
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
/// The error of a failed piece write of `-export_search_strategy` (`CIOException::eWrite`):
/// `StrategyStream` has posted `Error: (802.5) [<prog>] CObjectOStream: error at byte N: stack
/// is empty: write fault` (and saved it for outfmt 11), and NCBI's `CATCH_ALL` swallows non-flush
/// `CIOException`s and ends the run with exit status 0. LOSAT's run ends there as a failed write
/// (`cli::NativeError::of_writer_exception`: `write_failure`, exit status 6; Owner decision
/// RGCUT-1, 2026-12-04, Q-RGCUT=A).
#[derive(Debug)]
struct StrategyWriteFault;

impl std::fmt::Display for StrategyWriteFault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("search strategy write fault")
    }
}

impl std::error::Error for StrategyWriteFault {}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247 (CIOException catch)
/// Whether `error` is a failed piece write of `-export_search_strategy` (`StrategyWriteFault`).
pub fn is_strategy_write_fault(error: &std::io::Error) -> bool {
    error
        .get_ref()
        .is_some_and(|inner| inner.is::<StrategyWriteFault>())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247 (CIOException catch)
fn strategy_write_fault() -> std::io::Error {
    std::io::Error::other(StrategyWriteFault)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:745-764
/// The post of `BlastXML_FormatReport`'s catch of a failed insertion of an `Iteration` of
/// `program` (`std::ios_base::failure` is no `CException`: no `what()` follows the label, which
/// NCBI writes without its `)`; each call formats one query, `Q(0/1`).
fn iteration_post(program: &str) -> String {
    let tag = post_tag(program);
    format!("Error: {tag}Failed s_BlastXMLAddIteration Q(0/1\n")
}

/// The command line's report stream (`-out` or standard output) as NCBI's writes it: NCBI's
/// buffer of the stream (`NcbiBuffer`: the buffers of the `-out` file and of standard output that
/// NCBI BLAST+ 2.17.0's Linux build is observed to keep, line-buffered on a terminal) before the
/// file or device, and each write of NCBI's buffer made where NCBI makes it, as one write of the
/// device with the same bytes (`Core::emit`; each `write` is one insertion of NCBI's, `insert`; a
/// flush of NCBI's is `ReportWrite::ncbi_flush`, LOSAT's flushes hold). So the device takes of
/// each write what it takes of NCBI's, whatever it is: a file at its size limit, a full device, a
/// closed pipe, or a pipe or socket that the caller made non-blocking and that fills (the kernel's
/// packing of a pipe's pages, `PIPE_BUF`'s atomicity and `EAGAIN` see NCBI's writes). NCBI's
/// stream state:
/// - a failed write of the device sets `badbit`; while the formatter lives (`CBlastFormat` sets
///   `exceptions(badbit)` and `~CBlastFormat` resets it, `finish`), that insertion and every later
///   one fail (`ReportWriteFailure`: an insertion into a bad stream throws, as NCBI's runs show),
///   and what NCBI does then is the region's (`Site`, `finish`);
/// - after `~CBlastFormat` a bad stream drops the insertions, and NCBI does not report a failed
///   write (the exit flushes C's `stdout` without a check; exit status 0); LOSAT's run ends with
///   "BLAST failed to write output", exit status 6, there (`end`; Owner decision RGCUT-1,
///   2026-12-04, Q-RGCUT=A: a run that failed always ends non-zero).
///
/// `cerr` is tied to `cout`: a write to standard error writes what standard output holds first
/// (`tie_standard_output`, `CliStderr`); where that fails while the formatter lives, the post's
/// destructor throws (`std::terminate`). The `-out` file is not tied: a text on standard error
/// does not write it.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:317-323
pub struct ReportStream(std::sync::Arc<std::sync::Mutex<Core>>);

/// What `ReportStream` holds.
struct Core {
    device: JournaledDevice,
    /// The bytes inserted that NCBI's buffer holds (its count of them, `model`). After a failed
    /// write, what NCBI's buffer kept: nothing on standard output (C's `stdout` drops what its
    /// buffer held at a failed write), the bytes it held in the `-out` file's buffer (the C++ file
    /// buffer keeps them), which `Core::close_rewrite` writes again.
    held: Vec<u8>,
    /// NCBI's buffer of the stream (`None`: none, each insertion written at once). Its count of
    /// the bytes it holds is `held.len()` (`model`), which the insertions that it takes without a
    /// write do not keep in it.
    buffer: Option<NcbiBuffer>,
    /// An insertion of fewer bytes goes into NCBI's buffer without a write (`NcbiBuffer::room`);
    /// 0 where every insertion takes `insert_slow` (no buffer, a bad stream, a terminal).
    room: usize,
    /// `badbit`: a write of the device failed.
    bad: bool,
    /// `exceptions(badbit)`: the formatter lives.
    throws: bool,
    /// The region of the insertions (`Site`).
    site: Site,
    /// NCBI's end after the failure (`finish`).
    failure: Option<Failure>,
    /// Whether the stream is `cout` (tied to `cerr`).
    standard_output: bool,
    /// The application's name in NCBI's posts.
    program: &'static str,
    /// Whether the failure of the caught region being written was posted (`Site::XmlIteration`:
    /// one post per `Iteration`).
    region_posted: bool,
    /// Where NCBI's posts during the report go (`post`): the process's standard error
    /// (`PROCESS_CERR`), or a test's writer and its `cerr`.
    diagnostics: Option<(Box<dyn std::io::Write + Send>, Cerr)>,
    /// The bytes inserted so far (the stream's position).
    inserted: u64,
    /// The bytes that the device took.
    landed: u64,
    /// The object whose write failed at the device (`Site::Serial`, `Site::Xml2Report`), until
    /// `resolve_object`.
    undecided: Option<ObjectStart>,
    /// What `Close` writes again after the failed `DefaultFlush` of a JSON stream's throw
    /// (`Site::SerialThrow`): the bytes that its buffer kept, none where only the flush failed.
    thrown_close: Option<Vec<u8>>,
    /// The flush of `cin`'s tie failed (`Core::cin_tie`): the sentry of `cin`'s read caught the
    /// exception and made `cin` bad.
    cin_failed: bool,
    /// NCBI's buffer and the stream's position where the object being written started (the
    /// declaration of its region, `set_site`): LOSAT may insert a whole object in several writes
    /// (the archive's), all of which before the failed one reached the device.
    object_start: Option<(NcbiBuffer, u64)>,
    /// The tools' end at a closed pipe (`ReportStream::tool_file`, `tool_standard_output`): a
    /// write that meets a pipe whose reader closed it ends the run there (`ends_like_sigpipe`).
    sigpipe: bool,
    /// A write met a closed pipe (`sigpipe`): that operation and every later one return its error.
    closed: bool,
    /// NCBI's posts go to the file of `-logfile`, not to `cerr` (`ReportStream::formatter_output`):
    /// no post flushes standard output (`tied_posts`).
    untied_posts: bool,
    /// The write of an outfmt 13 or 14 side file of the run failed (`note_side_failure`: its
    /// write fault, or `Close`'s failed flush, after which NCBI's run goes on): a run that ends
    /// well or silently ends as a failed write (`end`).
    side_failed: bool,
}

// No NCBI counterpart: BLASTP's block search that ends in a refusal of LOSAT hands the run to the
// search of all queries (`algorithm::blastp` `x_hand_over`), which writes the report from its start.
/// A report stream before a report that may be written again (`ReportHandle::written_mark`).
pub(crate) struct WrittenMark {
    /// The stream's state, without its device and its posts' writer.
    start: Core,
    /// `badbit` of the `cerr` that takes NCBI's posts (`Core::cerr`).
    cerr_bad: bool,
}

/// Where the object whose write failed started (`Core::undecided`): NCBI's buffer and the
/// stream's position there, and whether the stream was bad before it (its buffer's first write
/// fails at the stream's sentry, whatever the device would take).
#[derive(Clone, Copy, Debug)]
struct ObjectStart {
    buffer: NcbiBuffer,
    position: u64,
    bad: bool,
}

/// The write of NCBI's buffer being made (`Core::emit`): what decides NCBI's end where it fails
/// (`Core::failed_ncbi_write`).
#[derive(Clone, Copy, Debug)]
struct NcbiWrite {
    /// The region of the insertion or flush that writes.
    site: Site,
    /// A flush's write (else an insertion's).
    flushing: bool,
    /// The formatter lived (`exceptions(badbit)`).
    throws: bool,
    /// The flush of a tie (`Tie`): of `cerr`'s before a post (`Core::tie`), whose failure
    /// terminates, or of `cin`'s before a read (`Core::cin_tie`), whose failure makes `cin` bad.
    tie: Tie,
    /// A write in an object of NCBI's object streams (`Site::object`): NCBI's buffer and the
    /// stream's position where the object started.
    object: Option<(NcbiBuffer, u64)>,
}

/// The stream whose tie to `cout` flushed it (`NcbiWrite::tie`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tie {
    /// No tie: an insertion or NCBI's own flush.
    No,
    /// `cerr`'s, before a post (`Core::tie`).
    Cerr,
    /// `cin`'s, before a read of the query input (`Core::cin_tie`).
    Cin,
}

impl Site {
    /// Whether the region is one object of an object stream of NCBI's (`Serial`, `SerialThrow`,
    /// `Xml2Report`), whose failed write NCBI's pieces of it decide (`Core::resolve_object`).
    fn object(self) -> bool {
        matches!(
            self,
            Site::Serial | Site::SerialThrow | Site::Xml2Report { .. }
        )
    }
}

/// Writes `data` to `device`, counting the bytes it takes in `landed` (a write that stops at a
/// file's size limit takes part of the bytes, the next fails).
pub(crate) fn write_device(
    device: &mut dyn std::io::Write,
    landed: &mut u64,
    data: &[u8],
) -> std::io::Result<()> {
    write_device_down_to(device, landed, data, &[], 1)
}

/// Writes `first` and then `second` to `device` (as one `writev` where the device takes it),
/// counting the bytes it takes in `landed`. A write that the device takes in part is followed by a
/// write of the rest, as C's `stdout` and the C++ file buffer make it (a file at its size limit
/// takes part of the bytes, the next write fails).
fn write_device2(
    device: &mut dyn std::io::Write,
    landed: &mut u64,
    first: &[u8],
    second: &[u8],
) -> std::io::Result<()> {
    write_device_down_to(device, landed, first, second, 1)
}

/// The write loop of LOSAT's report streams and of `cleanup-blastdb-volumes.py`'s standard
/// output and standard error: writes `first` and then `second` to `device` (as one `writev` where
/// the device takes it) while `keep` or more of their bytes are left, so that fewer than `keep`
/// (none for `keep` 1) are left unwritten, counting the bytes the device takes in `landed`. A write that the device takes in part is followed by a write of the rest, which
/// fails where the first stopped at a file's size limit. `keep` above 1 is Python's
/// `BufferedWriter`, which keeps a tail shorter than its buffer
/// (`crate::cleanup_blastdb_volumes::py_stdio`).
pub(crate) fn write_device_down_to(
    device: &mut dyn std::io::Write,
    landed: &mut u64,
    mut first: &[u8],
    mut second: &[u8],
    keep: usize,
) -> std::io::Result<()> {
    let keep = keep.max(1);
    while first.len() + second.len() >= keep {
        let written = if first.is_empty() {
            device.write(second)
        } else if second.is_empty() {
            device.write(first)
        } else {
            device.write_vectored(&[std::io::IoSlice::new(first), std::io::IoSlice::new(second)])
        };
        match written {
            Ok(0) => return Err(std::io::ErrorKind::WriteZero.into()),
            Ok(n) => {
                *landed += n as u64;
                let from_first = n.min(first.len());
                first = &first[from_first..];
                second = &second[n - from_first..];
            }
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

/// `write_device2` whose first call is a gathered write (`writev`) of `first` and `second` also
/// where `first` is empty, as the C++ file buffer's `xwritev` makes it (`Core::write_file`).
fn write_device_gathered(
    device: &mut dyn std::io::Write,
    landed: &mut u64,
    first: &[u8],
    second: &[u8],
) -> std::io::Result<()> {
    if !first.is_empty() || second.is_empty() {
        return write_device2(device, landed, first, second);
    }
    loop {
        match device.write_vectored(&[std::io::IoSlice::new(&[]), std::io::IoSlice::new(second)]) {
            Ok(0) => return Err(std::io::ErrorKind::WriteZero.into()),
            Ok(n) => {
                *landed += n as u64;
                return write_device2(device, landed, &[], &second[n..]);
            }
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
}

/// NCBI's write `written` (`NcbiBuffer::written`) of a buffer that held `held` at the insertion
/// `insertion`: the first bytes held and the insertion's first, by one call of `device` (a gathered
/// one where `gathered`, `write_device_gathered`); then the buffer holds the rest of both. Where
/// the write fails, `held` is as it was.
fn write_written(
    device: &mut dyn std::io::Write,
    landed: &mut u64,
    held: &mut Vec<u8>,
    insertion: &[u8],
    written: Written,
    gathered: bool,
) -> std::io::Result<()> {
    let (first, second) = (&held[..written.held], &insertion[..written.inserted]);
    if gathered {
        write_device_gathered(device, landed, first, second)
    } else {
        write_device2(device, landed, first, second)
    }?;
    held.drain(..written.held);
    held.extend_from_slice(&insertion[written.inserted..]);
    Ok(())
}

/// NCBI's insertions of the pieces of an object (an object stream's buffer writes, their sizes
/// given one by one to `fails`) into NCBI's buffer `buffer`, from the stream's position
/// `position`, against a device that took the stream's first `landed` bytes: whether the buffer
/// writes past them at the piece given (the write that fails), which ends the search; none fails
/// where every write of the buffer inside the object succeeds (`Core::resolve_object`,
/// `SideFileWriter::part`).
struct PieceSearch {
    buffer: NcbiBuffer,
    position: u64,
    landed: u64,
}

impl PieceSearch {
    fn new(buffer: NcbiBuffer, position: u64, landed: u64) -> Self {
        Self {
            buffer,
            position,
            landed,
        }
    }

    /// Whether the buffer's write at the next piece, of `piece` bytes, fails.
    fn fails(&mut self, piece: usize) -> bool {
        self.position += piece as u64;
        let held = self.buffer.held();
        // The pieces' bytes are not read: a file's buffer counts them (a terminal's newlines
        // among them are not seen, on Linux's standard output as on macOS's streams).
        self.buffer.sputn(piece, &[]);
        let writes = piece > 0 && self.buffer.held() < held + piece;
        writes && self.position - self.buffer.held() as u64 > self.landed
    }
}

/// The bytes of the first of `object`'s pieces for which `fails` holds and those that its write
/// left in NCBI's buffer (`FailedWindow`); `None` where it holds for none.
fn object_window(
    object: &mut dyn ObjectPieces,
    fails: &mut dyn FnMut(usize) -> bool,
) -> std::io::Result<Option<Vec<u8>>> {
    let mut window = FailedWindow::new(fails);
    object.pass(&mut window)?;
    Ok(window.into_bytes())
}

/// NCBI's pieces of an object whose write failed at the device (the writes of its object
/// stream's buffer) and its bytes, which decide NCBI's end (`ReportWrite::resolve_object`): an
/// object held whole (`HeldPieces`), one encoded again on each pass, through `Traced`, with as
/// little memory as when it was written (a closure, `Traced::pass_to`), or a report written in
/// parts whose region fails (a closure over the writes recorded with the region, the region's
/// bytes and those NCBI's buffer kept after them, `CutCursor`'s `Cuts::object_pieces`).
pub trait ObjectPieces {
    /// Gives `sink` the object's pieces and its bytes, in order (`PassSink`).
    fn pass(&mut self, sink: &mut dyn PassSink) -> std::io::Result<()>;
}

/// An object's pieces `pieces` and its bytes `object`, held.
pub struct HeldPieces<'a> {
    pub pieces: &'a [BufferPiece],
    pub object: &'a [u8],
}

impl ObjectPieces for HeldPieces<'_> {
    fn pass(&mut self, sink: &mut dyn PassSink) -> std::io::Result<()> {
        for piece in self.pieces {
            sink.piece(piece);
        }
        sink.write_all(self.object)
    }
}

impl<F: FnMut(&mut dyn PassSink) -> std::io::Result<()>> ObjectPieces for F {
    fn pass(&mut self, sink: &mut dyn PassSink) -> std::io::Result<()> {
        self(sink)
    }
}

/// A device whose every write fails as NCBI's stream fails at its device (`undecided`), which
/// takes each pass over an object whose write failed (`ReportWrite::resolve_object`) held whole
/// (`HeldPass`; for the tests).
#[cfg(test)]
#[derive(Default)]
pub(crate) struct FailedDevice {
    pub(crate) passes: Vec<crate::report::serial::out_buffer::HeldPass>,
}

#[cfg(test)]
impl std::io::Write for FailedDevice {
    fn write(&mut self, _buf: &[u8]) -> std::io::Result<usize> {
        Err(undecided_failure())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
impl ReportWrite for FailedDevice {
    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        let mut pass = crate::report::serial::out_buffer::HeldPass::default();
        object.pass(&mut pass)?;
        self.passes.push(pass);
        Ok(())
    }
}

/// Whether NCBI's insertions `pieces` of an object, from the start of a stream with NCBI's buffer
/// `stdio` whose device took its first `landed` bytes, make a write of the device that fails
/// inside the object (`PieceSearch`): an object stream's `write fault` before its `Close`, which
/// a masking program's `~CObjectOStream` turns into NCBI's abort; else only the `Close`'s flush
/// fails (`close_failure_posts`). NCBI BLAST+ 2.17.0 on `/dev/full` (line WW item WW4f): an
/// `-out` file's buffer writes from an object of 8,191 bytes; standard output's (4,096 bytes)
/// from 4,096 bytes of ASN.1 binary or XML and 4,097 of ASN.1 text.
pub(crate) fn object_write_fails(stdio: NcbiStdio, pieces: &[usize], landed: u64) -> bool {
    let mut search = PieceSearch::new(NcbiBuffer::new(stdio), 0, landed);
    pieces.iter().any(|&piece| search.fails(piece))
}

/// Where NCBI's buffer, as it was `before` an insertion of which it writes the first `written`
/// bytes (with what it held), ends its first write: standard output's buffer (C's `stdout`), once
/// made, is filled and written first, then the insertion's whole blocks that follow, in a write of
/// their own (`_IO_new_file_xsputn`); the `-out` file's buffer writes them all at once.
fn fill_of(before: NcbiBuffer, written: usize) -> usize {
    match before.stream().cout_block() {
        Some((block, false)) if before.room() > 0 => (block - before.held()).min(written),
        _ => written,
    }
}

impl Core {
    /// The stream's state (`WrittenMark`).
    fn state(&self) -> Core {
        Core {
            device: JournaledDevice::new(Box::new(std::io::sink())),
            diagnostics: None,
            held: self.held.clone(),
            failure: self.failure.clone(),
            thrown_close: self.thrown_close.clone(),
            ..*self
        }
    }

    /// One insertion (`NcbiBuffer::sputn`). One that NCBI's buffer takes without a write is held
    /// here; the others take `insert_slow`.
    #[inline]
    fn insert(&mut self, buf: &[u8]) -> std::io::Result<()> {
        let n = buf.len();
        if n < self.room {
            self.room -= n;
            self.inserted += n as u64;
            self.held.extend_from_slice(buf);
            return Ok(());
        }
        self.insert_slow(buf, false)
    }

    /// One `put` of the byte `buf` holds (`NcbiBuffer::sputc`): a file's buffer holds it where an
    /// insertion of one byte is written (8,190 bytes held).
    #[inline]
    fn put(&mut self, buf: &[u8]) -> std::io::Result<()> {
        debug_assert_eq!(buf.len(), 1, "a put is one byte");
        if 1 < self.room {
            self.room -= 1;
            self.inserted += 1;
            self.held.extend_from_slice(buf);
            return Ok(());
        }
        self.insert_slow(buf, true)
    }

    /// NCBI's buffer as the bytes it holds make it.
    fn model(&mut self) -> Option<NcbiBuffer> {
        let held = self.held.len();
        self.buffer.as_mut().map(|buffer| {
            buffer.set_held(held);
            *buffer
        })
    }

    /// `room` after a change of NCBI's buffer or of the stream's state.
    fn update_room(&mut self) {
        self.room = match self.model() {
            Some(buffer) if !self.bad => buffer.room(),
            _ => 0,
        };
    }

    /// Whether NCBI's buffer is the `-out` file's (the C++ file buffer).
    fn file_buffer(&self) -> bool {
        self.buffer.is_some_and(|buffer| buffer.stream().is_file())
    }

    /// An insertion (or a `put`, `put`) that NCBI's buffer may write: what it writes of the bytes
    /// held and `buf` is NCBI's write (`NcbiWrite`), made now; it holds the rest.
    #[inline(never)]
    fn insert_slow(&mut self, buf: &[u8], put: bool) -> std::io::Result<()> {
        // An empty write is no insertion of NCBI's (a part of a report that NCBI does not write).
        if buf.is_empty() {
            return Ok(());
        }
        if self.bad {
            return self.insert_bad();
        }
        let start = self.inserted;
        self.inserted += buf.len() as u64;
        let Some(before) = self.model() else {
            // No buffer of NCBI's: the insertion is written at once.
            let write = self.write_here(false, None);
            return self.emit(write, buf);
        };
        let mut buffer = before;
        if put {
            buffer.sputc(buf);
        } else {
            buffer.sputn(buf.len(), buf);
        }
        self.buffer = Some(buffer);
        let Some(written) = buffer.written(before.held(), buf.len()) else {
            // NCBI's buffer takes it (a terminal's insertion without a newline).
            self.held.extend_from_slice(buf);
            self.update_room();
            return Ok(());
        };
        let object = self
            .site
            .object()
            .then(|| self.object_start.unwrap_or((before, start)));
        let write = self.write_here(false, object);
        if written.held < before.held() {
            // macOS's file buffer after a flush (or on a terminal, through a newline of its put
            // area) writes the first of the bytes it held and holds the others with the insertion.
            let made = self.emit_written(write, buf, written);
            made?;
            self.update_room();
            return Ok(());
        }
        // NCBI's buffer writes all that it held, then the insertion's first bytes.
        let written = written.inserted;
        let made = if self.file_buffer() {
            self.write_file(write, &[], &buf[..written], put)
        } else {
            self.write_through(write, fill_of(before, written), &buf[..written])
        };
        if !self.bad {
            self.held.extend_from_slice(&buf[written..]);
        }
        made?;
        self.update_room();
        Ok(())
    }

    // libstdc++ reference (GCC 11): libstdc++-v3/include/bits/fstream.tcc (`basic_filebuf`'s
    // `overflow` and `xsputn`), libstdc++-v3/config/io/basic_file_stdio.cc (`xsputn_2`, `xwritev`)
    /// NCBI's write `write` of the `-out` file's buffer (the C++ file buffer): what it holds and
    /// `run` (the bytes it took since, `insert_cut_run`), then `insertion`. A `put` at its full
    /// buffer goes into it and the buffer is written (`overflow`: one write); an insertion that
    /// reaches its end is written with it (`xsputn`: one gathered write, `writev`, of the buffer and
    /// the insertion, also where the buffer holds nothing). Where the write fails, the buffer keeps
    /// what it held (`held`), a `put`'s byte too.
    fn write_file(
        &mut self,
        write: NcbiWrite,
        run: &[u8],
        insertion: &[u8],
        put: bool,
    ) -> std::io::Result<()> {
        self.held.extend_from_slice(run);
        if put {
            self.emit_filled(write, insertion)
        } else {
            self.emit_gathered(write, insertion)
        }
    }

    /// NCBI's write `write` of standard output's buffer (C's `stdout`): the bytes held and
    /// `bytes`, the first `fill` of which complete the buffer (`fill_of`) and are copied into it
    /// before it is written (one write of the device, `emit_filled`), then, where `fill` is short
    /// of `bytes`, the insertion's whole blocks in a write of their own. In an object of NCBI's
    /// object streams on standard output (`object_block`) each whole block is a write of its own.
    fn write_through(
        &mut self,
        write: NcbiWrite,
        fill: usize,
        bytes: &[u8],
    ) -> std::io::Result<()> {
        let block = self.object_block(write);
        if fill < bytes.len() {
            self.emit_filled(write, &bytes[..fill])?;
            if self.bad {
                return Ok(());
            }
            match block {
                Some(block) => self.emit_blocks(write, &bytes[fill..], block),
                None => self.emit(write, &bytes[fill..]),
            }
        } else {
            match block {
                // The buffer is not made yet: the insertion's whole blocks.
                Some(block) if self.held.is_empty() && bytes.len() > block => {
                    self.emit_blocks(write, bytes, block)
                }
                _ => self.emit_filled(write, bytes),
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-918 (`FlushBuffer`, `Write`)
    // NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:330-339 (`PutString`)
    /// The size of standard output's buffer (C's `stdout`, not line-buffered) where `write` is a
    /// write inside an object of NCBI's object streams (`NcbiWrite::object`); `None` elsewhere.
    /// The object stream's buffer (`COStreamBuffer`, 4,096 bytes, which never grows: a string of
    /// 1,024 bytes or more is copied in parts, `Write`) inserts the object in pieces of at most
    /// that size, so C's buffer writes each of its blocks when it fills and never writes past it at
    /// once (`_IO_new_file_xsputn` writes whole blocks directly only for a longer insertion); LOSAT
    /// inserts the object whole or in parts of its own.
    fn object_block(&self, write: NcbiWrite) -> Option<usize> {
        match self
            .buffer
            .as_ref()
            .and_then(|buffer| buffer.stream().cout_block())
        {
            Some((block, false)) if write.object.is_some() => Some(block),
            _ => None,
        }
    }

    /// The writes of `bytes`, whole blocks of `block` bytes, one write each (`object_block`).
    fn emit_blocks(&mut self, write: NcbiWrite, bytes: &[u8], block: usize) -> std::io::Result<()> {
        for chunk in bytes.chunks(block) {
            self.emit(write, chunk)?;
            if self.bad {
                break;
            }
        }
        Ok(())
    }

    /// An insertion into the bad stream.
    #[cold]
    #[inline(never)]
    fn insert_bad(&mut self) -> std::io::Result<()> {
        if self.closed {
            return Err(closed_pipe());
        }
        // An object written to the bad stream (the next object after one whose `Close` alone
        // failed, the error archive of `PrintErrorArchive` after `~CBlastFormat`): its buffer's
        // first write fails at the stream's sentry, and its `Close` writes it again
        // (`resolve_object`).
        if self.site.object() && self.undecided.is_none() {
            if let Some(buffer) = self.buffer {
                self.undecided = Some(ObjectStart {
                    buffer,
                    position: self.inserted,
                    bad: true,
                });
                return Err(undecided_failure());
            }
        }
        self.after_failure()
    }

    /// Processes one insertion (`put == false`) or `put` (`put == true`) `report[at..end]` that
    /// reaches or crosses `buffer.room()` inside a buffered run (`insert_cut_run`,
    /// `insert_write_ends`). Returns `Ok(true)` if the stream became bad (caller stops),
    /// `Ok(false)` to continue.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn step_cut_run(
        &mut self,
        buffer: &mut NcbiBuffer,
        skipped: &mut usize,
        report: &[u8],
        from: usize,
        start: u64,
        at: usize,
        end: usize,
        put: bool,
        chunk_start: &mut usize,
    ) -> std::io::Result<bool> {
        Self::flush_skipped(buffer, skipped);
        let n = end - at;
        let before = *buffer;
        if put {
            buffer.sputc(&report[..end]);
        } else {
            buffer.sputn(n, &report[..end]);
        }
        if let Some(written) = buffer.written(before.held(), n) {
            let seg_start = start + (at - from) as u64;
            self.inserted = start + (end - from) as u64;
            self.buffer = Some(*buffer);
            let object = self
                .site
                .object()
                .then(|| self.object_start.unwrap_or((before, seg_start)));
            let write = self.write_here(false, object);
            if written.held < before.held() {
                // macOS's file buffer after a flush (or on a terminal, through a newline of its
                // put area): the first of the bytes it held (those before the run's and the run's
                // since the last write); the insertion stays in the run.
                self.held.extend_from_slice(&report[*chunk_start..at]);
                let made = self.emit_written(write, &[], written);
                if self.bad {
                    made?;
                    self.update_room();
                    return Ok(true);
                }
                *chunk_start = at;
                return Ok(false);
            }
            let write_end = at + written.inserted;
            let written = written.inserted;
            // The run's bytes since the last write are held by NCBI's buffer, not in `held`.
            let made = if self.file_buffer() {
                self.write_file(
                    write,
                    &report[*chunk_start..at],
                    &report[at..write_end],
                    put,
                )
            } else {
                let fill = (at - *chunk_start) + fill_of(before, written);
                self.write_through(write, fill, &report[*chunk_start..write_end])
            };
            if self.bad {
                made?;
                self.update_room();
                return Ok(true);
            }
            *chunk_start = write_end;
        }
        Ok(false)
    }

    /// Applies deferred `room`-skipped bytes to `buffer.held` before a boundary step or loop exit.
    #[inline]
    fn flush_skipped(buffer: &mut NcbiBuffer, skipped: &mut usize) {
        if *skipped > 0 {
            buffer.set_held(buffer.held() + *skipped);
            *skipped = 0;
        }
    }

    /// The insertions `report[from..at]` for each cut `(at, _)` of `cuts` (all of them
    /// `Cut::Insertion`, or `Cut::Put` after a byte that is a `put`) and `report[last..to]`
    /// (`ReportWrite::insert_cut_run`), each as `insert` or `put` makes it: NCBI's buffer is
    /// followed across the run (skipping cuts that stay within `NcbiBuffer::room`), and the bytes
    /// are copied or written only where NCBI's buffer writes and once for the tail.
    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        let Some(mut buffer) = self.model().filter(|_| !self.bad) else {
            let mut at = from;
            for &(cut_end, cut) in cuts.iter().chain(&[(to, Cut::Insertion)]) {
                let end = cut_end.max(at);
                if cut == Cut::Put && end == at + 1 {
                    self.put(&report[at..end])?;
                } else {
                    self.insert(&report[at..end])?;
                }
                at = end;
            }
            return Ok(());
        };
        let start = self.inserted;
        let mut at = from;
        let mut chunk_start = from;
        let mut room = buffer.room();
        let mut skipped = 0usize;
        for &(cut_end, cut) in cuts.iter().chain(&[(to, Cut::Insertion)]) {
            let end = cut_end.max(at);
            let n = end - at;
            if n == 0 {
                continue;
            }
            if n < room {
                room -= n;
                skipped += n;
                at = end;
                continue;
            }
            let put = cut == Cut::Put && n == 1;
            if self.step_cut_run(
                &mut buffer,
                &mut skipped,
                report,
                from,
                start,
                at,
                end,
                put,
                &mut chunk_start,
            )? {
                return Ok(());
            }
            room = buffer.room();
            at = end;
        }
        Self::flush_skipped(&mut buffer, &mut skipped);
        self.inserted = start + (to - from) as u64;
        self.buffer = Some(buffer);
        if chunk_start < to {
            self.held.extend_from_slice(&report[chunk_start..to]);
        }
        self.update_room();
        Ok(())
    }

    /// The insertions of `report` whose ends are encoded as LEB128 deltas in `deltas`
    /// (`CutBuffer::of_writes`), followed by any tail up to `report.len()`: identical to
    /// `insert_cut_run` of those `Cut::Insertion` ends, without building a `Cuts` vector.
    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        let Some(mut buffer) = self.model().filter(|_| !self.bad) else {
            let mut at = 0;
            let mut i = 0;
            while i < deltas.len() {
                let delta = decode_write_delta(deltas, &mut i);
                if delta > 0 {
                    let end = at + delta;
                    self.insert(&report[at..end])?;
                    at = end;
                }
            }
            if at < report.len() {
                self.insert(&report[at..])?;
            }
            return Ok(());
        };
        let start = self.inserted;
        let mut at = 0;
        let mut chunk_start = 0;
        let mut room = buffer.room();
        let mut skipped = 0usize;
        let mut i = 0;
        while i < deltas.len() {
            let n = decode_write_delta(deltas, &mut i);
            if n == 0 {
                continue;
            }
            if n < room {
                room -= n;
                skipped += n;
                at += n;
                continue;
            }
            let end = at + n;
            if self.step_cut_run(
                &mut buffer,
                &mut skipped,
                report,
                0,
                start,
                at,
                end,
                false,
                &mut chunk_start,
            )? {
                return Ok(());
            }
            room = buffer.room();
            at = end;
        }
        if at < report.len() {
            let n = report.len() - at;
            if n < room {
                skipped += n;
            } else if self.step_cut_run(
                &mut buffer,
                &mut skipped,
                report,
                0,
                start,
                at,
                report.len(),
                false,
                &mut chunk_start,
            )? {
                return Ok(());
            }
        }
        if skipped > 0 {
            buffer.set_held(buffer.held() + skipped);
        }
        self.inserted = start + report.len() as u64;
        self.buffer = Some(buffer);
        if chunk_start < report.len() {
            self.held.extend_from_slice(&report[chunk_start..]);
        }
        self.update_room();
        Ok(())
    }

    /// The bytes that NCBI's buffer has written (those the device took).
    #[cfg(all(test, unix))]
    fn ncbi_written(&self) -> u64 {
        self.landed
    }

    /// NCBI's write at the stream's position now, in the region being written.
    fn write_here(&self, flushing: bool, object: Option<(NcbiBuffer, u64)>) -> NcbiWrite {
        NcbiWrite {
            site: self.site,
            flushing,
            throws: self.throws,
            tie: Tie::No,
            object,
        }
    }

    /// Makes NCBI's write `write` of the bytes held (none where `extra`, an insertion's whole
    /// blocks, is written directly) or of `extra`, in one write of the device.
    fn emit(&mut self, write: NcbiWrite, extra: &[u8]) -> std::io::Result<()> {
        debug_assert!(self.held.is_empty() || extra.is_empty());
        self.emit_with(write, extra, false)
    }

    /// Makes NCBI's write `write` of its buffer, into which `bytes` (the first bytes of the
    /// insertion being made, or a `put`'s byte) are copied first: one write of the device.
    fn emit_filled(&mut self, write: NcbiWrite, bytes: &[u8]) -> std::io::Result<()> {
        self.held.extend_from_slice(bytes);
        self.emit_with(write, &[], false)
    }

    /// Makes NCBI's write `write` of the file buffer and the insertion `extra` that reaches its
    /// end: one gathered write of the device (`write_file`).
    fn emit_gathered(&mut self, write: NcbiWrite, extra: &[u8]) -> std::io::Result<()> {
        self.emit_with(write, extra, true)
    }

    /// Makes NCBI's write `write` of the first bytes held and the first of `insertion`
    /// (`written`, `write_written`), one write of the device; the buffer holds the rest of both.
    /// Where it fails, the buffer keeps what it held (`write_failed`).
    fn emit_written(
        &mut self,
        write: NcbiWrite,
        insertion: &[u8],
        written: Written,
    ) -> std::io::Result<()> {
        let Core {
            device,
            landed,
            held,
            ..
        } = self;
        match write_written(device, landed, held, insertion, written, false)
            .and_then(|()| device.flush())
        {
            Ok(()) => Ok(()),
            Err(error) => self.write_failed(write, error),
        }
    }

    /// `emit`, `emit_filled`, `emit_gathered`: the bytes held, then `extra`, written by one call
    /// of the device (a gathered one where `gathered`, else where both have bytes).
    fn emit_with(&mut self, write: NcbiWrite, extra: &[u8], gathered: bool) -> std::io::Result<()> {
        let Core {
            device,
            landed,
            held,
            ..
        } = self;
        let result = if gathered {
            write_device_gathered(device, landed, held, extra)
        } else {
            write_device2(device, landed, held, extra)
        }
        .and_then(|()| device.flush());
        match result {
            Ok(()) => {
                self.held.clear();
                Ok(())
            }
            Err(error) => self.write_failed(write, error),
        }
    }

    /// Before something else is written (a post, a side file, the run's end): NCBI's writes so far
    /// were made where NCBI made them (`emit`), so only a tool's stream that met a closed pipe has
    /// anything to say, its error (`closed`).
    fn sync(&mut self) -> std::io::Result<()> {
        if self.closed {
            Err(closed_pipe())
        } else {
            Ok(())
        }
    }

    /// How the stream's writes so far ended (`ReportStream::finish_tool`).
    fn stream_end(&self) -> StreamEnd {
        if self.closed {
            StreamEnd::Closed
        } else if self.bad {
            StreamEnd::Failed
        } else {
            StreamEnd::Written
        }
    }

    /// A write of the device that failed, NCBI's write `write`: NCBI's end is that write's
    /// (`failed_ncbi_write`). C's `stdout` drops what its buffer held; the `-out` file's buffer
    /// keeps it (`held`).
    #[cold]
    #[inline(never)]
    fn write_failed(&mut self, write: NcbiWrite, error: std::io::Error) -> std::io::Result<()> {
        if !self.file_buffer() {
            self.held.clear();
        }
        self.room = 0;
        self.failed_ncbi_write(write, error)
    }

    /// A failed write of a tool's stream at a closed pipe (`sigpipe`): the stream is closed, and
    /// the write returns the error that ends the run there.
    fn closed_by(&mut self, error: &std::io::Error) -> std::io::Result<()> {
        if self.sigpipe && ends_like_sigpipe(error) {
            self.closed = true;
            return Err(closed_pipe());
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873 (NCBI keeps the default
    // action of SIGPIPE unless SOCK starts, which only the usage report does, after the run)
    /// NCBI's write `write` failed: the stream is bad, and NCBI's end is the region's (`Site`); a
    /// write inside an object of NCBI's object streams is decided by NCBI's pieces of it
    /// (`resolve_object`). A pipe whose reader closed it is such a write too (`EPIPE`: Rust's
    /// runtime ignores SIGPIPE). NCBI, whose SIGPIPE keeps its default action, is ended by it
    /// (exit status 141, no text) in every format, which LOSAT cannot be without a native call: it
    /// ends as a failed write of the format ends (approved exception 5 of
    /// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`; line RG's T6-Q1 = A, 2026-11-17).
    fn failed_ncbi_write(
        &mut self,
        write: NcbiWrite,
        error: std::io::Error,
    ) -> std::io::Result<()> {
        self.bad = true;
        if !write.throws {
            return self.closed_by(&error);
        }
        if write.tie == Tie::Cin {
            self.cin_failed = true;
            return self.closed_by(&error);
        }
        if write.tie == Tie::Cerr {
            self.failure = Some(Failure::Terminate);
            return Err(write_failure());
        }
        if let Some((buffer, position)) = write.object {
            self.undecided = Some(ObjectStart {
                buffer,
                position,
                bad: false,
            });
            return Err(undecided_failure());
        }
        self.thrown(write.site, write.flushing)
    }

    /// A flush of NCBI's (`flush`, `endl`, `cerr`'s tie): the buffer writes what it holds.
    fn flush(&mut self) -> std::io::Result<()> {
        if self.bad {
            return self.after_failure();
        }
        let flushed = self.flush_buffer(Tie::No);
        self.update_room();
        flushed
    }

    /// NCBI's buffer writes what it holds (a flush; `tie`: the tie's). In an object of NCBI's
    /// object streams, NCBI's pieces decide where NCBI's writes failed (`resolve_object`): the
    /// flush's failure is undecided too.
    fn flush_buffer(&mut self, tie: Tie) -> std::io::Result<()> {
        // NCBI's buffer as the bytes held make it (`model`: insertions held within `room` are
        // counted only here), then emptied: a buffer that was made stays made (macOS's file
        // buffer keeps its put area after `sync`, `NcbiBuffer::flush`).
        if let Some(mut buffer) = self.model() {
            buffer.flush();
            self.buffer = Some(buffer);
        }
        if self.held.is_empty() {
            return Ok(());
        }
        let object = if self.site.object() {
            self.object_start
        } else {
            None
        };
        let mut write = self.write_here(true, object);
        write.tie = tie;
        self.emit(write, &[])
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:843-856, :899-907, :880-897
    /// `~CObjectOStream`'s `Close` of an object whose piece's write failed: its `Flush` clears the
    /// stream's state (`STemporarilyClearStreamState`), writes the object stream's buffer again
    /// (`bytes`: the piece and the bytes it left in the buffer) into NCBI's buffer and flushes it;
    /// each of those writes is made to the device. Whether they all succeeded (then `Close` posts
    /// nothing). Standard output's buffer (C's `stdout`) is empty after the failed write: it takes
    /// `bytes` whole up to its size and writes them at the flush. The `-out` file's buffer writes
    /// the bytes that it kept (`held`) with them, and where that write fails, it keeps `bytes` too
    /// where they fit (its insertion is then copied, and written at the flush). A failure inside a
    /// write of `bytes` that is longer than standard output's buffer would make NCBI's
    /// `~COStreamBuffer` write them once more; an object stream's buffer of 4,096 bytes fills no
    /// more than a pipe's or a socket's buffer of 4,096 bytes or more, and a file's or a
    /// terminal's failure persists.
    #[cold]
    fn close_rewrite(&mut self, bytes: &[u8]) -> bool {
        let Some(buffer) = self.buffer else {
            return false;
        };
        let mut landed = 0;
        if buffer.stream().is_file() {
            // Bytes that fit are copied into the buffer, which the flush writes (one write);
            // others reach its end and are written with it (`write_file`).
            let mut after = buffer;
            after.set_held(self.held.len());
            after.sputn(bytes.len(), bytes);
            let fits = after.held() == self.held.len() + bytes.len();
            let written = if fits {
                self.held.extend_from_slice(bytes);
                write_device2(&mut self.device, &mut landed, &self.held, &[])
            } else {
                write_device_gathered(&mut self.device, &mut landed, &self.held, bytes)
            }
            .and_then(|()| self.device.flush())
            .is_ok();
            if written {
                self.held.clear();
            }
            return written;
        }
        let mut before = buffer;
        before.set_held(0);
        let mut after = before;
        after.sputn(bytes.len(), bytes);
        let written = bytes.len() - after.held();
        let fill = fill_of(before, written);
        [&bytes[..fill], &bytes[fill..written], &bytes[written..]]
            .into_iter()
            .filter(|part| !part.is_empty())
            .all(|part| {
                write_device(&mut self.device, &mut landed, part)
                    .and_then(|()| self.device.flush())
                    .is_ok()
            })
    }

    /// NCBI's end of an object whose write failed at the device (`undecided`), from NCBI's pieces
    /// of it (`object`: the writes of its object stream's buffer and its bytes). The first
    /// piece that NCBI's buffer writes past the bytes the device took (on a stream that was bad
    /// already, the first piece) fails inside the object, and `Close` writes it again with the
    /// bytes it left in the buffer (`close_rewrite`); where that write fails too, `Close` posts
    /// 802.4 (on a stream that no longer throws, the error archive's: the write fault 802.5 at the
    /// bytes the buffer had put). The object's exception then ends the run at `CATCH_ALL`
    /// (`Site::Serial`) or is caught (`Site::Xml2Report`). Where every write inside the object
    /// succeeds, only `Close`'s flush failed: 802.4 is posted, and the run goes on. On standard
    /// output tied to a good `cerr` each post's tie throws (`std::terminate`). The failed
    /// `DefaultFlush` of a JSON stream's throw is swallowed (`swallow_thrown_flush`).
    #[cold]
    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        let Some(start) = self.undecided else {
            return Ok(());
        };
        if self.site == Site::SerialThrow {
            return self.swallow_thrown_flush(start, object);
        }
        let failed = if start.bad {
            object_window(object, &mut |_| true)?
        } else {
            let mut search = PieceSearch::new(start.buffer, start.position, self.landed);
            object_window(object, &mut |piece| search.fails(piece))?
        };
        self.undecided = None;
        let Some(window) = failed else {
            return self.post(&cannot_close_post(self.program));
        };
        let rewritten = self.close_rewrite(&window);
        if !self.throws {
            if rewritten {
                return Ok(());
            }
            return self.post(&object_stream_error(
                self.program,
                window.len(),
                "write fault",
            ));
        }
        if let Site::Xml2Report { json } = self.site {
            return self.xml2_caught(json, rewritten);
        }
        let failure = if rewritten {
            Failure::Thrown {
                posts: String::new(),
            }
        } else if self.tied_posts() {
            Failure::Terminate
        } else {
            Failure::Thrown {
                posts: cannot_close_post(self.program),
            }
        };
        self.failure.get_or_insert(failure);
        Err(write_failure())
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:816-835, :910-918
    /// The failed `DefaultFlush` of a JSON stream's throw (`Site::SerialThrow`, from `start`;
    /// `object`: its one write of the object stream's buffer and its bytes), whose failure
    /// NCBI swallows: the stream stays bad, and its `Close` writes again what the failed write left
    /// (`thrown_close`, `close_thrown`): the object stream's bytes where their write failed (the
    /// buffer keeps them), nothing where only the stream's flush failed (a file's buffer keeps its
    /// own, `held`). On a stream that was bad before, `Flush` clears its state for the write
    /// (`STemporarilyClearStreamState`): the bytes are written as `Close` writes them
    /// (`close_rewrite`), and `Close` writes only what a file's buffer kept.
    #[cold]
    fn swallow_thrown_flush(
        &mut self,
        start: ObjectStart,
        object: &mut dyn ObjectPieces,
    ) -> std::io::Result<()> {
        let whole = |object: &mut dyn ObjectPieces| {
            let mut window = FailedWindow::whole();
            object.pass(&mut window)?;
            Ok::<_, std::io::Error>(window.into_bytes().unwrap_or_default())
        };
        let kept = if start.bad {
            let bytes = whole(object)?;
            self.undecided = None;
            self.close_rewrite(&bytes);
            Vec::new()
        } else {
            let mut search = PieceSearch::new(start.buffer, start.position, self.landed);
            let kept = match object_window(object, &mut |piece| search.fails(piece))? {
                Some(_) => whole(object)?,
                None => Vec::new(),
            };
            self.undecided = None;
            kept
        };
        self.thrown_close = Some(kept);
        Ok(())
    }

    /// An insertion that sets the stream's `badbit` itself (`ReportWrite::badbit`): the stream
    /// throws, and NCBI's end is the application's `CATCH_ALL`; the bytes held reach the device
    /// at `finish`, as NCBI's stdio does at exit.
    #[cold]
    fn badbit(&mut self) -> std::io::Result<()> {
        self.failure.get_or_insert(Failure::Thrown {
            posts: String::new(),
        });
        Err(write_failure())
    }

    /// The exception of a bad stream at an insertion (or a flush, `flushing`) while the formatter
    /// lives, in the region `site`: what NCBI does with it.
    #[cold]
    #[inline(never)]
    fn thrown(&mut self, site: Site, flushing: bool) -> std::io::Result<()> {
        let failure = match site {
            Site::Report => Failure::Thrown {
                posts: String::new(),
            },
            // On standard output a failed write leaves nothing held (NCBI BLAST+ 2.17.0 posts no
            // 802.4 there, line RG survey T6 D3), so `out2`'s flush during the unwinding of an
            // insertion's exception, which clears the stream's state first, writes nothing and
            // succeeds: no post. Its own flush at the end of the alignments fails and posts, and
            // the post's tie throws, where the post flushes the stream (`tied_posts`): a `cerr`
            // that failed before drops the post without its tie, and the run ends at `CATCH_ALL`
            // as on a file (NCBI BLAST+ 2.17.0 blastn outfmt 0 and 3 with standard error on
            // `/dev/full` and standard output a file at its size limit: exit status 6, line RG
            // item T8b review S1). A file keeps the bytes it could not write: the second flush
            // fails too (the 802.4 of NCBI's `-out` runs).
            Site::Alignments if self.standard_output && !flushing => Failure::Thrown {
                posts: String::new(),
            },
            Site::Alignments if self.tied_posts() => Failure::Terminate,
            Site::Alignments => Failure::Thrown {
                posts: cannot_close_post(self.program),
            },
            Site::Tabular => Failure::Terminate,
            Site::Silent => {
                self.throws = false;
                return Ok(());
            }
            // The catch's post, once for the `Iteration`; the run goes on.
            Site::XmlIteration => {
                if !std::mem::replace(&mut self.region_posted, true) {
                    self.post(&iteration_post(self.program))?;
                }
                return Err(caught_failure());
            }
            Site::SerialThrow => return self.close_thrown(),
            Site::Serial if self.tied_posts() => Failure::Terminate,
            // `Close`'s flush alone failed: its destructor posts and the run goes on.
            Site::Serial if flushing => {
                self.post(&cannot_close_post(self.program))?;
                return Ok(());
            }
            Site::Serial => Failure::Thrown {
                posts: cannot_close_post(self.program),
            },
            Site::Xml2Report { .. } if self.tied_posts() => Failure::Terminate,
            Site::Xml2Report { .. } if flushing => {
                self.post(&cannot_close_post(self.program))?;
                return Ok(());
            }
            Site::Xml2Report { json } => return self.xml2_caught(json, false),
        };
        // The first failure decides NCBI's end; a later one of the same exception (an insertion
        // after it, while the run unwinds) adds nothing.
        self.failure.get_or_insert(failure);
        Err(write_failure())
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354
    /// A write of the bad stream in `Site::SerialThrow`. Before the `DefaultFlush` failed (no
    /// buffer of NCBI's to decide it: none is kept), the failure is that `DefaultFlush`'s, which
    /// NCBI swallows: the writer stops it (`is_undecided_report_write_failure`). After, the
    /// `Close` of the object stream (its flush, `ReportWrite::ncbi_flush`): it writes again what
    /// failed (`close_rewrite`, `thrown_close`), and where that fails too, its destructor posts
    /// 802.4; the stream's exception goes on (the writer returns it).
    #[cold]
    fn close_thrown(&mut self) -> std::io::Result<()> {
        let Some(bytes) = self.thrown_close.take() else {
            self.thrown_close = Some(Vec::new());
            return Err(undecided_failure());
        };
        if self.close_rewrite(&bytes) {
            return Ok(());
        }
        self.post(&cannot_close_post(self.program))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:884-890
    /// The catch of a report of outfmt 16 or 15 (`json`) whose insertion failed: `Close`'s 802.4
    /// while the exception unwinds (none where its write again succeeded, `rewritten`), then the
    /// catch's post; the run goes on.
    #[cold]
    fn xml2_caught(&mut self, json: bool, rewritten: bool) -> std::io::Result<()> {
        let format = if json { "JSON" } else { "XML" };
        let close = if rewritten {
            String::new()
        } else {
            cannot_close_post(self.program)
        };
        self.post(&format!(
            "{close}Error: {}{format} format failed\n",
            post_tag(self.program)
        ))?;
        Err(caught_failure())
    }

    /// An insertion or flush of a bad stream: it throws while the formatter lives (the region's
    /// end, `thrown`: the first insertion of a query's `Iteration` after a caught failure throws
    /// again).
    fn after_failure(&mut self) -> std::io::Result<()> {
        if self.closed {
            return Err(closed_pipe());
        }
        if self.throws {
            self.thrown(self.site, false)
        } else {
            Ok(())
        }
    }

    /// A post of NCBI's on `cerr` (`ERR_POST`) while the report is written: `cerr` is tied to
    /// `cout`, so a report on standard output writes what it holds first; where that stream
    /// failed while the formatter lives, the tie throws inside the post's destructor
    /// (`std::terminate`) and the text is not written (`tie`). A report in a file is not tied:
    /// NCBI's writes before the post were made where NCBI made them.
    /// A failed `cerr` takes no text and flushes no tie (`Cerr`). NCBI's texts that name NCBI's C++
    /// Toolkit are written in LOSAT's words (`crate::wording::internal_names_text`,
    /// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
    fn post(&mut self, text: &str) -> std::io::Result<()> {
        if text.is_empty() || self.cerr().failed() {
            return Ok(());
        }
        let text = crate::wording::internal_names_text(text);
        if self.tied_posts() {
            self.tie()?;
        } else {
            self.sync()?;
        }
        match &mut self.diagnostics {
            Some((diagnostics, cerr)) => cerr.write(&mut **diagnostics, text.as_bytes()),
            None => PROCESS_CERR.write_process(text.as_bytes()),
        }
        Ok(())
    }

    /// Where NCBI's posts go (`post`): the process's `cerr`, or the diagnostics' own.
    fn cerr(&self) -> &Cerr {
        match &self.diagnostics {
            Some((_, cerr)) => cerr,
            None => &PROCESS_CERR,
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696 (cited at `Cerr`)
    /// Whether a post flushes the stream first: standard output, tied to a good `cerr` that takes
    /// NCBI's posts (a bad `cerr`'s sentry fails before its tie: NCBI BLAST+ 2.17.0
    /// blast_formatter with both streams on `/dev/full` after a warning exits with status 6,
    /// line RG item T8b, probe `bfx.warn.8.ff`; the file of `-logfile` is written without the
    /// tie, `bfx.batch.8.lf`). Where the stream failed while the formatter lives, that flush
    /// throws inside the post's destructor (`std::terminate`).
    fn tied_posts(&self) -> bool {
        self.standard_output && !self.untied_posts && !self.cerr().failed()
    }

    /// The region of the insertions from here on (`ReportWrite::site`): each declaration starts a
    /// region (the next query's `Iteration` posts its failure again).
    fn set_site(&mut self, site: Site) -> std::io::Result<()> {
        self.change_site(site);
        Ok(())
    }

    /// `set_site`'s change of the region.
    fn change_site(&mut self, site: Site) {
        self.region_posted = false;
        self.site = site;
        let inserted = self.inserted;
        self.object_start = if site.object() {
            self.model().map(|buffer| (buffer, inserted))
        } else {
            None
        };
    }

    /// Whether a post on the command line's standard error now flushes this stream through `cerr`'s
    /// tie (`ReportWrite::tied_to_posts`): standard output, while `cerr` is good and the run's
    /// messages do not follow `-logfile` (`cerr_post`, `tie_standard_output`).
    fn tied_to_posts(&self) -> bool {
        self.standard_output
            && !PROCESS_CERR.failed()
            && crate::blastinput::ncbi_environment::terminal_stderr().is_none()
    }

    // NCBI reference (598d8ae6): c++/src/serial/serialobject.cpp:816-827
    /// An object that an object stream of NCBI's writes into this stream starts (the search
    /// strategy's request of `-export_search_strategy -`, `CoutStrategy`): its insertions are NCBI's
    /// pieces in the region `Site::Serial`, written where NCBI writes them. Returns the region the
    /// report was in, which `leave_object` gives back.
    fn enter_object(&mut self) -> std::io::Result<Site> {
        let report = self.site;
        self.set_site(Site::Serial)?;
        Ok(report)
    }

    /// The object of `enter_object` has ended (its `Close` flushed the stream): the report's
    /// insertions go on in its region `report`.
    fn leave_object(&mut self, report: Site) -> std::io::Result<()> {
        self.set_site(report)
    }

    /// `cerr`'s tie: standard output writes what it holds before a text on standard error. A
    /// failed `cout` while the formatter lives throws there, inside the post's destructor
    /// (`std::terminate`); the text is not written.
    fn tie(&mut self) -> std::io::Result<()> {
        if self.bad {
            if self.closed {
                return Err(closed_pipe());
            }
            // A flush of a bad `cout` throws while the formatter lives (NCBI's runs terminate).
            if self.throws {
                self.failure = Some(Failure::Terminate);
                return Err(write_failure());
            }
            return Ok(());
        }
        let tied = self.flush_buffer(Tie::Cerr);
        self.update_room();
        tied
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-860
    /// `cin`'s tie: a read of `cin` (the sentry of its `peek` or `getline`, while `cin` is good)
    /// makes `cout` write what it holds first. The sentry catches what that flush throws (a
    /// failed `cout` while the formatter lives, or a flush of one that failed before): `cin` is
    /// bad then, and the read finds the end of the input (observed with NCBI BLAST+ 2.17.0,
    /// standard output at a file size limit: before the first read no batch is read and the
    /// epilog's write ends the run, `BLAST failed to write output`; after a batch the next record
    /// has no letters, `Sequence contains no data`). Whether `cin` is still good.
    fn cin_tie(&mut self) -> std::io::Result<bool> {
        if self.bad {
            if self.closed {
                return Err(closed_pipe());
            }
            return Ok(!self.throws);
        }
        let tied = self.flush_buffer(Tie::Cin);
        self.update_room();
        tied?;
        Ok(!std::mem::take(&mut self.cin_failed))
    }

    /// `~CBlastFormat` and the application's `CATCH_ALL`: the stream no longer throws and
    /// writes what it holds (a failure is not reported here, `end`); the run's end is NCBI's for
    /// the failure, or `result`.
    fn finish(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        // A tabular report's bytes reach the device while its `CBlastTabularInfo` lives (the
        // destructor of each query's, and of the epilog's, flushes): what is held fails there.
        if self.site == Site::Tabular {
            let _ = self.flush();
        }
        self.throws = false;
        let _ = self.flush();
        match self.failure.take() {
            None => result,
            Some(Failure::Thrown { posts }) => {
                Err(crate::cli::NativeError::write_failure_after(posts.as_bytes()).into())
            }
            Some(Failure::Terminate) => Err(crate::cli::NativeError {
                exit: -6,
                message: TERMINATE_TEXT.as_bytes().to_vec(),
            }
            .into()),
        }
    }

    /// The run's end, after `finish` and the writes NCBI makes after it (SAM's records, outfmt
    /// 11's error archive): a run that ends well writes what the stream holds, and where a write
    /// of the device failed (`bad`, including one NCBI does not report: `Site::Silent`, a write
    /// after `~CBlastFormat`, a failure whose post the run went on after) or the write of an
    /// outfmt 13 or 14 side file failed (`side_failed`; a run whose error is the side file's write
    /// fault ends with that error, which holds the text once), it ends with
    /// "BLAST failed to write output", exit status 6 (`NativeError::write_failure`), where NCBI's
    /// exit status is 0 (Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A: a run that failed always
    /// ends non-zero). A failed run (`result` is an error other than `NativeError::silent_end`)
    /// ends with its error, the bytes held left for the drop, as before.
    fn end(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        if result
            .as_ref()
            .is_err_and(|error| !crate::cli::is_silent_end(error))
        {
            return result;
        }
        self.throws = false;
        let _ = self.flush();
        if self.bad || self.side_failed {
            return Err(crate::cli::NativeError::write_failure().into());
        }
        result
    }
}

impl Drop for Core {
    fn drop(&mut self) {
        if !self.bad {
            let _ = self.device.write_all(&self.held);
            let _ = self.device.flush();
        }
    }
}

/// The process's standard output as the command line's report device: the command line's one
/// unbuffered device of it (`cli::standard_output`), so that each write is one write of the device
/// and the bytes that a failed write left are known (`Core::write_failed`; `std::io::Stdout` keeps
/// a line's tail until its flush and counts it as taken).
fn standard_output_device() -> Box<dyn std::io::Write + Send> {
    Box::new(crate::cli::standard_output())
}

/// The run's report stream, which a write to standard error makes NCBI's writes of first
/// (`tie_standard_output`): standard output (the process's, tied to standard error) or the
/// command line's `-out` file.
static TIED_REPORT: std::sync::Mutex<Option<std::sync::Weak<std::sync::Mutex<Core>>>> =
    std::sync::Mutex::new(None);

/// The application's name in NCBI's posts of the command line's run (`ReportStream::of_cli` in
/// the command line's process, `cli::is_command_line_run`), for the posts of the streams that NCBI
/// writes apart from the report (`write_side_file`).
static RUN_PROGRAM: std::sync::Mutex<Option<&'static str>> = std::sync::Mutex::new(None);

#[inline]
fn lock<T>(mutex: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

impl ReportStream {
    fn new(
        device: Box<dyn std::io::Write + Send>,
        buffer: Option<NcbiBuffer>,
        standard_output: bool,
        program: &'static str,
        site: Site,
    ) -> Self {
        // The bytes held: NCBI's buffer's.
        let held = match buffer {
            Some(_) => Vec::with_capacity(NCBI_BUFSIZ),
            None => Vec::new(),
        };
        let room = buffer.map_or(0, |buffer| buffer.room());
        ReportStream(std::sync::Arc::new(std::sync::Mutex::new(Core {
            device: JournaledDevice::new(device),
            held,
            buffer,
            room,
            bad: false,
            throws: true,
            site,
            failure: None,
            standard_output,
            program,
            region_posted: false,
            diagnostics: None,
            inserted: 0,
            landed: 0,
            undecided: None,
            thrown_close: None,
            cin_failed: false,
            object_start: None,
            sigpipe: false,
            closed: false,
            untied_posts: false,
            side_failed: false,
        })))
    }

    /// The command line's report stream of `program` (the application's name in NCBI's posts)
    /// for the report of `-outfmt` `outfmt` (`Site::of_format`): the `-out` file `out_file`
    /// (NCBI's file buffer of the file, `NcbiStdio::of_file`; on Linux 8,190 bytes held, the
    /// 8,191st written with them)
    /// or, with `None`, standard output (`NcbiStdio::cout`, tied to standard error).
    ///
    /// The run's search strategy `strategy` gets the stream's handle (`RequestPoint`) so that
    /// `-export_search_strategy -` writes into the stream where it is standard output (NCBI's one
    /// `cout`, `CoutStrategy`).
    pub fn of_cli(
        out_file: Option<std::fs::File>,
        program: &'static str,
        outfmt: impl AsRef<[u8]>,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
    ) -> Self {
        let number = crate::blastinput::app::parse_formatting_string(outfmt)
            .map_or(0, |choice| choice.number);
        let stream = match out_file {
            Some(file) => {
                let stdio = NcbiStdio::of_file(&file);
                Self::file(Box::new(file), stdio, program, Site::of_format(number))
            }
            None => {
                Self::standard_output(standard_output_device(), program, Site::of_format(number))
            }
        };
        if let Some(strategy) = strategy {
            strategy.attach_report(RequestPoint(std::sync::Arc::downgrade(&stream.0)));
        }
        if crate::cli::is_command_line_run() {
            *lock(&RUN_PROGRAM) = Some(program);
            *lock(&TIED_REPORT) = Some(std::sync::Arc::downgrade(&stream.0));
        }
        stream
    }

    /// The `-out` file `file` of the library's `run_to_file` (`api::local_blast::OutFile`): the
    /// command line's `-out` stream of `program` for `-outfmt` `outfmt` (`of_cli`), whose posts
    /// go to `posts` (the call's diagnostics, `api::local_blast::Posts`) where the command line
    /// writes them to its standard error.
    pub(crate) fn of_library_file(
        file: std::fs::File,
        program: &'static str,
        outfmt: impl AsRef<[u8]>,
        posts: Box<dyn std::io::Write + Send>,
    ) -> Self {
        let stream = Self::of_cli(Some(file), program, outfmt, None);
        lock(&stream.0).diagnostics = Some((posts, Cerr::new()));
        stream
    }

    /// The `-out` file `inner` with NCBI's file buffer `stdio` (`NcbiStdio::of_file`), its
    /// report starting in `site`.
    pub fn file(
        inner: Box<dyn std::io::Write + Send>,
        stdio: NcbiStdio,
        program: &'static str,
        site: Site,
    ) -> Self {
        Self::new(inner, Some(NcbiBuffer::new(stdio)), false, program, site)
    }

    /// A report kept in memory (`inner`, TBLASTN's Web ABI v1): each insertion is written at once
    /// (no stream of NCBI's to model).
    pub fn memory(inner: Box<dyn std::io::Write + Send>, program: &'static str) -> Self {
        Self::new(inner, None, false, program, Site::Report)
    }

    /// Standard output, writing to `inner` (the process's standard output), tied to standard
    /// error (`tie_standard_output`).
    ///
    /// NCBI writes the report to `cout`; when the process starts with its standard output
    /// closed (`>&-`), its first write fails (outfmt 0: "BLAST failed to write output", exit
    /// 6; outfmt 6 and 7 abort). Rust's runtime opens `/dev/null` on a closed standard
    /// descriptor before `main`, which LOSAT cannot tell from a `/dev/null` that the caller
    /// opened (read and write, as Python's `subprocess.DEVNULL`), so the report is written
    /// there and the run succeeds (approved exception 6 of
    /// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`, accepted by the maintainer in session S08b).
    pub fn standard_output(
        inner: Box<dyn std::io::Write + Send>,
        program: &'static str,
        site: Site,
    ) -> Self {
        // NCBI's Windows (MSVC) and macOS (libc++, BSD stdio) builds buffer otherwise: there
        // the exit status of a failing write is unverified (this model is their Linux builds').
        let report = Self::new(
            inner,
            Some(NcbiBuffer::new(NcbiStdio::cout())),
            true,
            program,
            site,
        );
        *lock(&TIED_REPORT) = Some(std::sync::Arc::downgrade(&report.0));
        report
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-799 (`CArg_OutputFile` opens a
    // `CNcbiOfstream`, or takes `cout`, and sets no exception mask on it)
    /// A tool's stream (dustmasker, segmasker, windowmasker, convert2blastmask, blastdbcmd, the
    /// file of makeprofiledb's `-logfile`): the `-out` file `device` of `program`, NCBI's file
    /// buffer `stdio` (`NcbiStdio::of_file`). It has no exception mask: a failed write sets `badbit`, later
    /// insertions are dropped and the run goes on; a write that meets a closed pipe returns its
    /// error from that insertion, flush or tie (`ends_like_sigpipe`), where NCBI's process ends.
    /// NCBI's writes are made as the searches' are, each where NCBI makes it (`Core::emit`).
    pub(crate) fn tool_file(
        device: Box<dyn std::io::Write + Send>,
        stdio: NcbiStdio,
        program: &'static str,
    ) -> Self {
        let stream = Self::new(
            device,
            Some(NcbiBuffer::new(stdio)),
            false,
            program,
            Site::Report,
        );
        stream.set_tool();
        stream
    }

    /// A tool's standard output (`cout`, `tool_file`'s stream on the process's standard output,
    /// tied to standard error): the command line's.
    pub(crate) fn tool_standard_output(program: &'static str) -> Self {
        let stream = Self::new(
            standard_output_device(),
            Some(NcbiBuffer::new(NcbiStdio::cout())),
            true,
            program,
            Site::Report,
        );
        stream.set_tool();
        stream
    }

    /// The tools' mode (`tool_file`): no exception mask, and the end at a closed pipe.
    fn set_tool(&self) {
        let mut core = lock(&self.0);
        core.throws = false;
        core.sigpipe = true;
    }

    // NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873
    /// NCBI's process ignores SIGPIPE from here on (the connection library started: windowmasker's
    /// GenBank loader, `windowmasker::work::start_genbank_loader`): a write that meets a pipe
    /// whose reader closed it fails as any write fails (`badbit`), and the run goes on.
    pub(crate) fn ignore_sigpipe(&self) {
        lock(&self.0).sigpipe = false;
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:335
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    /// blast_formatter's `-out` stream (`blast_formatter::archive`): the `-out` file `file`
    /// (with NCBI's file buffer of it, `NcbiStdio::of_file`) or, with `None`, the command line's standard output (`cout`), the
    /// stream of an `eOutputFile` argument (no exception mask, `AsOutputFile`) that each archive
    /// object's formatter sets to throw while it lives (`begin_formatter`, `finish`), as the
    /// search programs' formatter does. Its own posts (`Core::post`: 802.4) go to `posts`, which
    /// the caller writes where its diagnostics go; `untied_posts`: they go to the file of
    /// `-logfile`, so that none flushes standard output (`Core::tied_posts`). NCBI's blast_formatter
    /// ignores SIGPIPE (the connection library's start, ncbi_socket.c:865-873): a write to a pipe
    /// whose reader closed it is a failed write like the others (NCBI BLAST+ 2.17.0: a closed
    /// standard output aborts as `/dev/full` does, line RG item T8b, probe `bf.*.closed`).
    pub(crate) fn formatter_output(
        file: Option<(Box<dyn std::io::Write + Send>, NcbiStdio)>,
        posts: Box<dyn std::io::Write + Send>,
        untied_posts: bool,
    ) -> Self {
        let standard_output = file.is_none();
        let (device, stdio) = match file {
            Some(file) => file,
            None => (standard_output_device(), NcbiStdio::cout()),
        };
        let stream = Self::new(
            device,
            Some(NcbiBuffer::new(stdio)),
            standard_output,
            "",
            Site::Report,
        );
        {
            let mut core = lock(&stream.0);
            core.throws = false;
            core.diagnostics = Some((posts, Cerr::new()));
            core.untied_posts = untied_posts;
        }
        stream
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    /// The constructor of a formatter (`CBlastFormat`) whose report starts in `site`: the stream
    /// set to throw on `badbit` (`exceptions`), which throws at once on a stream that failed before,
    /// NCBI's writes so far made first (the SAM records of the object before, written after its
    /// formatter's end): the application's `CATCH_ALL`, "BLAST failed to write output", exit
    /// status 6, at `finish`. Where the post flushes standard output first (`tied_posts`), that
    /// flush's sentry sets `failbit` on the bad `cout`, which throws on `badbit` inside the post's
    /// destructor: `std::terminate` (NCBI BLAST+ 2.17.0 `blast_formatter -outfmt 17` of an archive
    /// of three objects, standard output `/dev/full`: exit status 134; with `-out /dev/full`: 6).
    pub(crate) fn begin_formatter(&self, site: Site) -> std::io::Result<()> {
        let mut core = lock(&self.0);
        core.sync()?;
        core.change_site(site);
        core.throws = true;
        if core.bad {
            let failure = if core.tied_posts() {
                Failure::Terminate
            } else {
                Failure::Thrown {
                    posts: String::new(),
                }
            };
            core.failure.get_or_insert(failure);
            return Err(write_failure());
        }
        Ok(())
    }

    /// The `cerr` that takes the stream's posts failed (`formatter_output`'s caller saw a write of
    /// its diagnostics fail): it takes no later post, and no post flushes the stream any more.
    pub(crate) fn note_cerr_failed(&self) {
        if let Some((_, cerr)) = &lock(&self.0).diagnostics {
            cerr.bad.store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Makes this the stream that a text on standard error makes NCBI's writes of first
    /// (`tie_standard_output`, `sync_report`): a tool's stream of the command line's process
    /// (`ncbi_app::run`, `OpenFiles::of_command_line`), as `of_cli` registers the searches'. A library run's stream
    /// is not tied (`api::run_dustmasker` and the others: the caller's diagnostics).
    pub(crate) fn tie_to_process(&self) {
        *lock(&TIED_REPORT) = Some(std::sync::Arc::downgrade(&self.0));
    }

    /// Another handle of the same stream (the run keeps one to end it, `finish_tool`).
    pub(crate) fn share(&self) -> Self {
        ReportStream(self.0.clone())
    }

    /// Whether a write of the device failed (`badbit`) among NCBI's writes so far: a tool's
    /// serial writer reports it (`seqmasks_io::run::serial_write_failure`). A closed pipe is
    /// `Err` (`ends_like_sigpipe`).
    pub(crate) fn bad(&self) -> std::io::Result<bool> {
        let mut core = lock(&self.0);
        core.sync()?;
        Ok(core.bad)
    }

    /// Whether NCBI's insertions `pieces` of an object (its object stream's buffer writes), the
    /// first bytes of this stream, make a write of the device that fails inside the object: the
    /// object stream's `write fault`, before its `Close` (`object_write_fails`).
    pub(crate) fn object_write_fails(&self, pieces: &[usize]) -> bool {
        let core = lock(&self.0);
        let stdio = core
            .buffer
            .map_or(NcbiStdio::File, |buffer| buffer.stream());
        object_write_fails(stdio, pieces, core.landed)
    }

    /// Whether a write met a closed pipe (`tool_file`).
    pub(crate) fn closed(&self) -> bool {
        lock(&self.0).closed
    }

    /// One `put` of `byte` (`NcbiBuffer::sputc`: an inserted `char`, rpsbproc's).
    pub(crate) fn put(&mut self, byte: u8) -> std::io::Result<()> {
        lock(&self.0).put(&[byte])
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1124-1131 (the arguments, with the
    // `-out` stream, are destroyed after `Run` and its reports)
    /// The end of a tool's stream after the run and its texts: the `-out` file's buffer is written
    /// as the stream closes, standard output's at the exit. How the stream's writes ended
    /// ([`StreamEnd`]): one met a closed pipe (`ends_like_sigpipe`), where NCBI's process ended
    /// at that write; or one failed otherwise (`badbit`).
    pub(crate) fn finish_tool(&self) -> StreamEnd {
        let mut core = lock(&self.0);
        if !core.bad {
            // A failed write marks the stream (`failed_ncbi_write`), which the end reads.
            let _ = core.flush_buffer(Tie::No);
        }
        core.stream_end()
    }

    /// The end of a tool's stream where the run ended at a write elsewhere that met a closed pipe
    /// (a post to the file of `-logfile`, `ncbi_app::Diag::closed`), which ends NCBI's process by
    /// SIGPIPE: NCBI's writes so far are made, and what NCBI's buffer holds is dropped, as the
    /// ended process loses it (the stream's drop writes nothing more).
    pub(crate) fn end_at_closed_pipe(&self) -> StreamEnd {
        // NCBI's writes so far were made where NCBI made them (`Core::emit`).
        let mut core = lock(&self.0);
        core.held.clear();
        core.stream_end()
    }

    /// The handle by which a formatter that writes into the stream declares NCBI's regions and
    /// flushes (`NcbiOstream::report`, `ReportWrite`).
    pub fn handle(&self) -> ReportHandle {
        ReportHandle(self.0.clone())
    }

    /// `~CBlastFormat` and the application's `CATCH_ALL`, after the run's `result`: the stream
    /// stops throwing and writes what it holds, unchecked here (`end` checks it); a failure of the
    /// stream while the formatter lived ends the run as NCBI's does (`Site`: the region's posts and
    /// "BLAST failed to write output", exit 6, or `std::terminate`'s text and an abort,
    /// `NativeError` of exit -6), whatever `result` is (the failure's error, `ReportWriteFailure`,
    /// or what the run made of it); otherwise `result`.
    pub fn finish(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        lock(&self.0).finish(result)
    }

    /// The run's end, after `finish` and the writes made after it (`Core::end`): a run that
    /// ends well writes what the stream holds and ends with "BLAST failed to write output", exit
    /// status 6, if a write of the device failed, where NCBI's exit status is 0 (Owner decision
    /// RGCUT-1, 2026-12-04, Q-RGCUT=A); otherwise `result`.
    pub fn end(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        lock(&self.0).end(result)
    }

    /// Whether a write of the stream's device failed (`badbit`) among NCBI's writes so far.
    pub fn failed(&self) -> bool {
        let mut core = lock(&self.0);
        let _ = core.sync();
        core.bad
    }
}

impl ReportHandle {
    /// The stream before a report that may be written again (`restart`): what its device, and the
    /// `cerr` of its posts, do from here on is journaled, until `end_mark`.
    pub(crate) fn written_mark(&self) -> WrittenMark {
        let mut core = lock(&self.0);
        core.device.journal = Some(Journal::default());
        WrittenMark {
            start: core.state(),
            cerr_bad: core.cerr().mark(),
        }
    }

    /// Whether the posts go to the process's standard error, as the run's other messages do
    /// (`CliStderr`): its journal (`written_mark`) has both.
    pub(crate) fn posts_to_process(&self) -> bool {
        lock(&self.0).diagnostics.is_none()
    }

    /// The report is written again from `mark` (the last `written_mark`): the stream is as it was
    /// there. The writes and the posts made since are made again without the device and `cerr`,
    /// and end as they did (`left_out::Journal`); where they are others, they fail
    /// (`left_out::DIFFERS`), and the stream writes nothing after them. What the stream holds goes
    /// to the device first: it stays where the report written again ends before it. The journal
    /// has a failure of that write.
    pub(crate) fn restart(&self, mark: WrittenMark) {
        let mut core = lock(&self.0);
        if !core.bad {
            let held = std::mem::take(&mut core.held);
            let _ = core.device.write_all(&held);
        }
        let mut start = mark.start;
        std::mem::swap(&mut start.device, &mut core.device);
        std::mem::swap(&mut start.diagnostics, &mut core.diagnostics);
        *core = start;
        if let Some(journal) = &mut core.device.journal {
            journal.restart();
        }
        core.cerr().restart(mark.cerr_bad);
    }

    /// The end of the report since the mark: the writes from here on are the device's again. Returns
    /// what was not made again (`Journal::left`); the device took the first of the bytes held
    /// before.
    pub(crate) fn end_mark(&self) -> std::io::Result<u64> {
        let mut core = lock(&self.0);
        let posts = core.cerr().end_mark();
        let mut journal = core.device.journal.take().unwrap_or_default();
        let ended = journal
            .take(&core.held)
            .and_then(|taken| Ok((taken, journal.left()?)));
        match ended {
            Ok((taken, _)) => drop(core.held.drain(..taken)),
            Err(_) => {
                // The stream takes nothing more, and the run's end is this error.
                core.bad = true;
                core.failure = None;
            }
        }
        core.update_room();
        Ok(ended?.1 + posts?)
    }
}

impl std::io::Write for ReportStream {
    /// One insertion of NCBI's.
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).insert(buf)?;
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        lock(&self.0).insert(buf)
    }

    /// LOSAT's flushes of the report hold (NCBI's are `ReportWrite::ncbi_flush`; NCBI's writes
    /// are made before a text on standard error, `tie_standard_output`).
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The command line's report stream as the run's search strategy sees it: the stream object that
/// `-export_search_strategy -` writes into when the report is on standard output (`CoutStrategy`).
/// A weak hold: the strategy holds the report's stream, the stream nothing of the strategy.
pub struct RequestPoint(std::sync::Weak<std::sync::Mutex<Core>>);

impl RequestPoint {
    /// Whether the report's stream is standard output (`cout`), not the `-out` file.
    fn standard_output(&self) -> bool {
        self.0
            .upgrade()
            .is_some_and(|core| lock(&core).standard_output)
    }
}

/// A formatter's hold on the command line's report stream (`ReportStream::handle`), by which it
/// declares NCBI's regions (`Site`) and flushes; the stream of a library caller or LOSAT Web has
/// none (`NcbiOstream::report`).
#[derive(Clone)]
pub struct ReportHandle(std::sync::Arc<std::sync::Mutex<Core>>);

impl ReportHandle {
    fn site(&self, site: Site) -> std::io::Result<()> {
        lock(&self.0).set_site(site)
    }

    #[inline]
    fn insert(&self, buf: &[u8]) -> std::io::Result<()> {
        lock(&self.0).insert(buf)
    }

    fn flush(&self) -> std::io::Result<()> {
        lock(&self.0).flush()
    }

    fn resolve_object(&self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        lock(&self.0).resolve_object(object)
    }

    fn badbit(&self) -> std::io::Result<()> {
        lock(&self.0).badbit()
    }

    fn tied_to_posts(&self) -> bool {
        lock(&self.0).tied_to_posts()
    }

    /// The insertions from here on are made in NCBI's region `site` (`ReportWrite::site`, for a
    /// hold that keeps the regions in order with its bytes).
    pub(crate) fn declare(&self, site: Site) -> std::io::Result<()> {
        self.site(site)
    }

    /// A flush of NCBI's (`ReportWrite::ncbi_flush`, for a hold).
    pub(crate) fn ncbi_flush(&self) -> std::io::Result<()> {
        self.flush()
    }

    /// `ReportWrite::resolve_object`, for a hold.
    pub(crate) fn resolve(&self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        self.resolve_object(object)
    }

    /// `~CBlastFormat`'s reset of the stream's exceptions, before the writes of a format that
    /// NCBI makes after it (SAM's `~CSAM_Formatter`, a member of `CBlastFormat`).
    pub fn stop_throwing(&self) {
        lock(&self.0).throws = false;
    }

    /// `ReportStream::finish`.
    pub fn finish(&self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        lock(&self.0).finish(result)
    }

    /// `ReportStream::end`.
    pub fn end(&self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        lock(&self.0).end(result)
    }
}

/// A writer of a report that declares NCBI's regions and flushes to the command line's report
/// stream behind it (`ReportStream`, through `NcbiOstream`); every other writer ignores them.
pub trait ReportWrite: std::io::Write {
    /// The insertions from here on are made in NCBI's region `site`.
    fn site(&mut self, _site: Site) -> std::io::Result<()> {
        Ok(())
    }

    /// A flush of NCBI's (`flush`, `endl`): NCBI's buffer writes what it holds.
    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }

    /// After `is_undecided_report_write_failure`: NCBI's pieces of the object being written
    /// (`object`: the writes of its object stream's buffer and its bytes from the start of its
    /// region), which decide NCBI's end (`Core::resolve_object`; an error: the run stops, or the
    /// region where the failure is caught). A pass over `object` that fails returns its error
    /// before anything is decided.
    fn resolve_object(&mut self, _object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        Ok(())
    }

    /// An insertion of the report that sets the stream's `badbit` itself (a null `const char*`: the
    /// epilog's matrix name, `report::pairwise::write_matrix_line`), which throws on NCBI's stream
    /// (its `exceptions` mask holds `NcbiBadbit`, blast_format.cpp:118-119): the bytes the stream
    /// holds are written, the run stops, and the application reports "BLAST failed to write
    /// output", exit status 6 (blast_app_util.hpp:252-255). A writer that is no stream of NCBI's
    /// gives the error of a failed write.
    fn badbit(&mut self) -> std::io::Result<()> {
        Err(write_failure())
    }

    /// Bytes fewer than this fit in NCBI's buffer with no device write (`NcbiBuffer::room`):
    /// a writer whose record contains no flush may skip building per-line cuts and insert the
    /// record whole (`0` when every cut must be passed).
    fn ncbi_room(&self) -> usize {
        0
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
    /// Whether a post of NCBI's on standard error now makes this stream write what NCBI's buffer
    /// holds (`cerr`'s tie of `cout`: the command line's report on standard output, `cerr_post`).
    /// A `-out` file is not tied (a post makes NCBI's writes so far, `sync_report`, and its buffer
    /// keeps the rest), nor is a writer of a library caller or of LOSAT Web, whose posts go to the
    /// call's diagnostics.
    fn tied_to_posts(&self) -> bool {
        false
    }

    /// Runs `f` with a direct inserter into this stream when specialized (`ReportStream` holds
    /// its lock once for the whole record; `CutBuffer` records cuts directly). Returns `Ok(true)`
    /// if `f` was invoked, or `Ok(false)` to let [`with_stream_inserter`] fall back to wrapping
    /// `self` as a generic [`ReportWrite`].
    fn try_with_inserter(
        &mut self,
        _f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        Ok(false)
    }

    /// The insertions `report[from..at]` for each cut `(at, _)` of `cuts`, then `report[..to]`
    /// from the last cut: one region's run of NCBI's insertions (every cut a `Cut::Insertion`,
    /// in increasing order, none past `to`), each one write of the stream (`CutCursor::write`).
    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        let mut at = from;
        for end in cuts.iter().map(|&(end, _)| end).chain([to]) {
            let end = end.max(at);
            if end > at {
                self.write_all(&report[at..end])?;
            }
            at = end;
        }
        Ok(())
    }

    /// The insertions of `report` whose ends are encoded as LEB128 deltas in `deltas`
    /// (`CutBuffer::of_writes`), followed by any trailing bytes up to `report.len()`.
    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        let mut at = 0;
        let mut i = 0;
        while i < deltas.len() {
            let delta = decode_write_delta(deltas, &mut i);
            if delta > 0 {
                let end = at + delta;
                self.write_all(&report[at..end])?;
                at = end;
            }
        }
        if at < report.len() {
            self.write_all(&report[at..])?;
        }
        Ok(())
    }
}

/// Runs `f` with a [`StreamInserter`] targeting `writer`, locking [`ReportStream`] once per
/// record or recording cuts into [`CutBuffer`], and falling back to wrapping `writer` directly
/// otherwise.
pub fn with_stream_inserter(
    writer: &mut dyn ReportWrite,
    f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    if writer.try_with_inserter(f)? {
        return Ok(());
    }
    let mut inserter = StreamInserter(InserterTarget::Writer(writer));
    f(&mut inserter)
}

/// Direct inserter passed to [`with_stream_inserter`]: writes directly into a locked
/// [`ReportStream`]'s held buffer when bytes fit without triggering an NCBI write, and falls back
/// to exact NCBI `insert`/`put`/`ncbi_flush` calls at write boundaries.
pub struct StreamInserter<'a>(InserterTarget<'a>);

enum InserterTarget<'a> {
    Core(&'a mut Core),
    CutBuffer(&'a mut CutBuffer),
    Writer(&'a mut dyn ReportWrite),
}

impl StreamInserter<'_> {
    /// Bytes fewer than this fit in NCBI's buffer with no device write (`NcbiBuffer::room`).
    #[inline]
    pub fn room(&self) -> usize {
        match &self.0 {
            InserterTarget::Core(core) => core.room,
            InserterTarget::CutBuffer(_) => 0,
            InserterTarget::Writer(writer) => writer.ncbi_room(),
        }
    }

    /// Appends up to `max_bytes` directly into NCBI's held buffer when `max_bytes < self.room()`
    /// (guaranteeing no NCBI write occurs across those bytes). Returns `Ok(true)` if written
    /// directly, `Ok(false)` if the caller should use `insert`/`put`.
    #[inline]
    pub fn push_within_room(
        &mut self,
        max_bytes: usize,
        f: impl FnOnce(&mut Vec<u8>),
    ) -> std::io::Result<bool> {
        let InserterTarget::Core(core) = &mut self.0 else {
            return Ok(false);
        };
        if max_bytes >= core.room {
            return Ok(false);
        }
        let before = core.held.len();
        core.held.reserve(max_bytes);
        f(&mut core.held);
        let n = core.held.len() - before;
        debug_assert!(n <= max_bytes);
        core.room -= n;
        core.inserted += n as u64;
        Ok(true)
    }

    /// One insertion of NCBI's (`sputn`).
    #[inline]
    pub fn insert(&mut self, buf: &[u8]) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => core.insert(buf),
            InserterTarget::CutBuffer(cb) => {
                cb.insertion(buf);
                Ok(())
            }
            InserterTarget::Writer(writer) => writer.write_all(buf),
        }
    }

    /// One `put` of a byte (`sputc`).
    #[inline]
    pub fn put(&mut self, byte: u8) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => core.put(&[byte]),
            InserterTarget::CutBuffer(cb) => {
                cb.put(byte);
                Ok(())
            }
            InserterTarget::Writer(writer) => writer.write_all(&[byte]),
        }
    }

    /// One flush of NCBI's (`endl`, `flush`).
    #[inline]
    pub fn ncbi_flush(&mut self) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => core.flush(),
            InserterTarget::CutBuffer(cb) => {
                cb.cuts.push(cb.bytes.len(), Cut::Flush);
                Ok(())
            }
            InserterTarget::Writer(writer) => writer.ncbi_flush(),
        }
    }
}

/// The command line's report stream itself (after the formatter: the error archive).
impl ReportWrite for ReportStream {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        lock(&self.0).set_site(site)
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        lock(&self.0).insert_cut_run(report, from, cuts, to)
    }

    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        lock(&self.0).insert_write_ends(report, deltas)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        lock(&self.0).flush()
    }

    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        lock(&self.0).resolve_object(object)
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        lock(&self.0).badbit()
    }

    fn ncbi_room(&self) -> usize {
        lock(&self.0).room
    }

    fn tied_to_posts(&self) -> bool {
        lock(&self.0).tied_to_posts()
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        let mut core = lock(&self.0);
        let mut inserter = StreamInserter(InserterTarget::Core(&mut core));
        f(&mut inserter)?;
        Ok(true)
    }
}

impl<W: ReportWrite + ?Sized> ReportWrite for &mut W {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        (**self).site(site)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        (**self).ncbi_flush()
    }

    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        (**self).resolve_object(object)
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        (**self).badbit()
    }

    fn ncbi_room(&self) -> usize {
        (**self).ncbi_room()
    }

    fn tied_to_posts(&self) -> bool {
        (**self).tied_to_posts()
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        (**self).try_with_inserter(f)
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        (**self).insert_cut_run(report, from, cuts, to)
    }

    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        (**self).insert_write_ends(report, deltas)
    }
}

/// The size of the insertions of `ReportChunks`.
const REPORT_CHUNK: usize = 8192;

/// LOSAT's buffer before the report's stream, for the writers that format a report a part at a
/// time (the pairwise reports and their prolog): the bytes written to it reach the stream in
/// insertions of `REPORT_CHUNK` bytes, counted from the last of its regions, NCBI's flushes and
/// `badbit`s (`ReportWrite::site`, `ncbi_flush`, `badbit`) and its own flushes
/// (`std::io::Write::flush`), each of which inserts what it holds first; its drop inserts the
/// rest. The insertions depend on the report's bytes and those points alone, not on the writes
/// that made the bytes: the parallel writer's replay of the parts it formatted ahead
/// (`CutCursor::write`) inserts what the serial writer inserts, at any number of threads. On
/// standard output (C's `stdout`, blocks of 4,096 bytes) an insertion of two blocks or fewer is
/// written a block at a time, as NCBI's shorter insertions are. In a `-out` file (8,191 bytes held)
/// the file buffer writes the same bytes at other points than NCBI's, whose insertions are its
/// formatters' own (line RG item T8s).
pub struct ReportChunks<W: ReportWrite> {
    inner: W,
    held: Vec<u8>,
}

impl<W: ReportWrite> ReportChunks<W> {
    /// The buffer before `inner`, holding nothing.
    pub fn new(inner: W) -> Self {
        ReportChunks {
            inner,
            held: Vec::with_capacity(REPORT_CHUNK),
        }
    }

    /// Inserts what it holds into the stream. An insertion that fails was made: its bytes are no
    /// longer held (the stream decides what follows its failure).
    fn insert_held(&mut self) -> std::io::Result<()> {
        if self.held.is_empty() {
            return Ok(());
        }
        let inserted = self.inner.write_all(&self.held);
        self.held.clear();
        inserted
    }
}

impl<W: ReportWrite> std::io::Write for ReportChunks<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_all(buf)?;
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        let room = REPORT_CHUNK - self.held.len();
        if buf.len() < room {
            self.held.extend_from_slice(buf);
            return Ok(());
        }
        self.held.extend_from_slice(&buf[..room]);
        self.insert_held()?;
        let mut chunks = buf[room..].chunks_exact(REPORT_CHUNK);
        for chunk in &mut chunks {
            self.inner.write_all(chunk)?;
        }
        self.held.extend_from_slice(chunks.remainder());
        Ok(())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.insert_held()?;
        self.inner.flush()
    }
}

impl<W: ReportWrite> ReportWrite for ReportChunks<W> {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        std::io::Write::flush(self)?;
        self.inner.site(site)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        std::io::Write::flush(self)?;
        self.inner.ncbi_flush()
    }

    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        self.inner.resolve_object(object)
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        std::io::Write::flush(self)?;
        self.inner.badbit()
    }

    fn tied_to_posts(&self) -> bool {
        self.inner.tied_to_posts()
    }

    /// The run's bytes, whose insertions the buffer's own make (its insertions depend on the bytes
    /// alone).
    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        let end = cuts.iter().map(|&(end, _)| end).fold(to, usize::max);
        if end > from {
            std::io::Write::write_all(self, &report[from..end])?;
        }
        Ok(())
    }

    fn insert_write_ends(&mut self, report: &[u8], _deltas: &[u8]) -> std::io::Result<()> {
        if !report.is_empty() {
            std::io::Write::write_all(self, report)?;
        }
        Ok(())
    }
}

impl<W: ReportWrite> Drop for ReportChunks<W> {
    fn drop(&mut self) {
        let _ = self.insert_held();
    }
}

/// A buffer of the report's bytes (a piece formatted before it is written).
impl ReportWrite for Vec<u8> {}

/// What NCBI's formatter does at an offset of a part of the report that LOSAT formats into a
/// buffer before it writes it (`Cuts`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cut {
    /// One insertion of NCBI's ends here and the next starts.
    Insertion,
    /// The insertions from here on are made in NCBI's region `site` (`ReportWrite::site`); the
    /// insertion before ends here.
    Site(Site),
    /// NCBI flushes the stream here (`endl`, `ReportWrite::ncbi_flush`); the insertion before ends
    /// here.
    Flush,
    /// The one byte before is NCBI's `put` (`NcbiBuffer::sputc`: an inserted `char`, the line feed
    /// of `endl`), not an insertion of a string; the insertion before it ends where it starts.
    Put,
}

/// The places in a part of the report formatted into a buffer where NCBI's insertions end and
/// where NCBI's formatter enters a region or flushes (`Cut`), at offsets of the buffer in
/// increasing order: the buffer is written as NCBI inserts it (`CutCursor::write`), each insertion
/// one write of the stream (`insert`), so that the stream's buffer (`ReportStream`) writes and
/// fails where NCBI's does. A buffer without cuts is one insertion.
/// The bytes of an object of NCBI's object streams that the buffer holds (a report of outfmt 16
/// or 15, `Site::Xml2Report`) come with NCBI's writes of the object stream's buffer of them
/// (`object_pieces`), which decide NCBI's end where their write fails (`CutCursor::region_failed`).
/// Only a part that starts or ends inside such an object records them
/// (`Xml2Document::report_part`), so most buffers have none: `objects` is one word, without an
/// allocation, until the first record.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cuts {
    cuts: Vec<(usize, Cut)>,
    objects: Option<Box<ObjectRecords>>,
}

/// The records of `Cuts::object_pieces`, in order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct ObjectRecords(Vec<ObjectBytes>);

/// The bytes `at..end` of a buffer with `Cuts`, of an object of NCBI's object streams from the
/// start of its region in the buffer (where the buffer declares it, or the buffer's start where it
/// goes on from the part before, `CursorCarry`), and NCBI's writes of its object stream's buffer
/// of them (`pieces`, as many bytes). Where the buffer holds a part of the object that is not its
/// last, `after` holds the object's bytes that NCBI's buffer kept after the part's writes (their
/// `BufferPiece::leave`, which the part after writes): where a write of the part fails, `Close`
/// writes them again (`ReportStream::resolve_object`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct ObjectBytes {
    at: usize,
    end: usize,
    pieces: Vec<BufferPiece>,
    after: Vec<u8>,
}

impl Cuts {
    /// `cut` at `at`, after the cuts so far.
    pub fn push(&mut self, at: usize, cut: Cut) {
        debug_assert!(self.cuts.last().is_none_or(|&(last, _)| last <= at));
        self.cuts.push((at, cut));
    }

    /// Whether the last cut declares a region at `at` (`Cut::Site`): what is written from `at`
    /// holds its region's object from the object's start.
    pub(crate) fn declares_region_at(&self, at: usize) -> bool {
        matches!(self.cuts.last(), Some(&(cut_at, Cut::Site(_))) if cut_at == at)
    }

    /// Room for `additional` more cuts (one allocation for a document's cuts).
    pub fn reserve(&mut self, additional: usize) {
        self.cuts.reserve(additional);
    }

    /// The cuts of `other`, after these.
    pub fn extend(&mut self, other: Cuts) {
        if let Some(theirs) = other.objects {
            match &mut self.objects {
                Some(ours) => ours.0.extend(theirs.0),
                None => self.objects = Some(theirs),
            }
        }
        if self.cuts.is_empty() {
            self.cuts = other.cuts;
            return;
        }
        debug_assert!(other
            .cuts
            .first()
            .is_none_or(|&(first, _)| { self.cuts.last().is_none_or(|&(last, _)| last <= first) }));
        self.cuts.extend(other.cuts);
    }

    /// NCBI's writes of its object stream's buffer (`pieces`) of the bytes from `at` of an object
    /// of NCBI's object streams (`Site::Xml2Report`) whose region the buffer declared at `at`, goes
    /// on with at its start (`Cuts::cursor_after`), or goes on with after the bytes before `at`
    /// (`object_pieces` of them); `after`: the object's bytes that NCBI's buffer kept after these
    /// writes, where the object goes on after the buffer (else none).
    pub(crate) fn object_pieces(&mut self, at: usize, pieces: Vec<BufferPiece>, after: &[u8]) {
        let end = at + pieces.iter().map(|piece| piece.size).sum::<usize>();
        let objects = &mut self.objects.get_or_insert_with(Box::default).0;
        match objects.last_mut() {
            Some(object) if object.end == at => {
                object.end = end;
                object.pieces.extend(pieces);
                object.after.clear();
                object.after.extend_from_slice(after);
            }
            _ => {
                debug_assert!(objects.last().is_none_or(|object| object.end <= at));
                objects.push(ObjectBytes {
                    at,
                    end,
                    pieces,
                    after: after.to_vec(),
                });
            }
        }
    }

    /// These cuts with a `Cut::Insertion` at each of `ends` (offsets in increasing order, `count`
    /// of them), each before the cuts at its offset: the ends of the writes of a buffer of
    /// `CutBuffer::of_writes`, where every other cut at a write's end was made after that write.
    fn with_insertions(self, ends: impl Iterator<Item = usize>, count: usize) -> Cuts {
        let Cuts { cuts, objects } = self;
        let mut merged = Vec::with_capacity(cuts.len() + count);
        let mut others = cuts.into_iter().peekable();
        for end in ends {
            while let Some(cut) = others.next_if(|&(at, _)| at < end) {
                merged.push(cut);
            }
            merged.push((end, Cut::Insertion));
        }
        merged.extend(others);
        Cuts {
            cuts: merged,
            objects,
        }
    }

    /// The cuts, in order, without the writes recorded for objects (tests of the writers' units).
    #[cfg(test)]
    pub(crate) fn cut_list(&self) -> &[(usize, Cut)] {
        &self.cuts
    }

    /// The writes recorded for objects (`object_pieces`): where each object starts, NCBI's writes
    /// of its bytes and the bytes its buffer kept after them (tests of the writers' units).
    #[cfg(test)]
    pub(crate) fn recorded_objects(&self) -> Vec<(usize, &[BufferPiece], &[u8])> {
        self.objects.as_deref().map_or(Vec::new(), |records| {
            records
                .0
                .iter()
                .map(|object| (object.at, &object.pieces[..], &object.after[..]))
                .collect()
        })
    }

    /// The ends of the insertions and `put`s, in order (tests of the writers' units).
    #[cfg(test)]
    pub(crate) fn ends(&self) -> Vec<usize> {
        self.cuts
            .iter()
            .filter(|(_, cut)| matches!(cut, Cut::Insertion | Cut::Put))
            .map(|&(at, _)| at)
            .collect()
    }

    /// A cursor that writes the buffer from its start.
    pub fn cursor(&self) -> CutCursor<'_> {
        self.cursor_after(CursorCarry::default())
    }

    /// A cursor that writes the buffer from its start, a part of a report after the parts before
    /// it whose cursor ended in `carry` (`CutCursor::carry`): the region they left open goes on
    /// here (an object of NCBI's object streams from the buffer's start, `object_pieces`).
    pub fn cursor_after(&self, carry: CursorCarry) -> CutCursor<'_> {
        CutCursor {
            cuts: &self.cuts,
            objects: self
                .objects
                .as_deref()
                .map_or(&[], |records| &records.0[..]),
            next: 0,
            region: (0, carry.site),
            skipping: carry.skipping,
            caught: carry.caught,
            goes_on: carry.site.object() && !carry.skipping,
        }
    }
}

/// Where a `CutCursor` ended a part of a report that is written in parts (`CutCursor::carry`),
/// for the cursor of the next part (`Cuts::cursor_after`): the site of the region being written,
/// whether the rest of it is skipped, and a failure that NCBI's formatter caught there, which the
/// next part's first write returns (the one write of the whole report returns it after what
/// follows the region, `CutCursor::write`). A part ends where every byte before it is final in
/// NCBI's order (BLAST XML: after a `Hit`, in `Site::XmlIteration`; outfmt 16 and 15: after a
/// write of the report's object stream's buffer, in `Site::Xml2Report`), never inside an object
/// of `Site::Serial`, whose failure needs the object's bytes from its start. A part inside a
/// report of outfmt 16 or 15 holds NCBI's writes of its bytes and the bytes the buffer kept
/// after them (`Cuts::object_pieces`), and its first write declares the region again
/// (`ReportWrite::site`): every write of the object before it reached the device, so NCBI's
/// writes from the part's start decide where the object's write fails as those from the
/// object's start do (`CutCursor::region_failed`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CursorCarry {
    site: Site,
    skipping: bool,
    caught: bool,
}

impl Default for CursorCarry {
    /// The start of a report: in `Site::Report`, nothing skipped, nothing caught.
    fn default() -> Self {
        Self {
            site: Site::Report,
            skipping: false,
            caught: false,
        }
    }
}

/// A part of the report formatted into a buffer (`bytes`) away from the stream (on a pool's
/// thread), with NCBI's regions and flushes made there (`cuts`), to be written with them
/// (`CutCursor::write`).
#[derive(Default, Debug)]
pub struct CutBuffer {
    /// The part's bytes.
    pub bytes: Vec<u8>,
    /// The part's regions and flushes (in a buffer of `of_writes`, without the ends of its
    /// writes: `into_parts`).
    pub cuts: Cuts,
    /// In a buffer of `of_writes`, the ends of its writes (`Write::write`, `write_all`, each piece
    /// of `write!`), each the end of one insertion of NCBI's; `None` in any other, where a write
    /// adds its bytes to the insertion that `insertion`, `end_insertion` or another cut ends.
    write_ends: Option<WriteEnds>,
}

/// A place between two writes of a buffer of `CutBuffer::of_writes` without cuts
/// (`CutBuffer::mark`): how many bytes it holds there, and how many bytes of the ends of its
/// writes (`WriteEnds::deltas`). The default is the buffer's start.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct WriteMark {
    bytes: usize,
    ends: usize,
}

impl WriteMark {
    /// The bytes that the buffer holds at the mark (tests of the posts of a pool's pieces; the
    /// cfg is the one of `x_tab_par`'s tests, its one user).
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(crate) fn bytes(self) -> usize {
        self.bytes
    }
}

/// The ends of a buffer's writes in increasing order, each as its distance from the one before
/// (the first from 0) in LEB128, 7 bits a byte: one byte for a write of fewer than 128 bytes,
/// where a cut of `Cuts` takes 16, so that the many small writes of a pool's formatted rows (a
/// tabular row's fields and delimiters) hold about a quarter of their bytes more, not four times
/// as many.
#[derive(Debug, Default)]
struct WriteEnds {
    deltas: Vec<u8>,
    last: usize,
    count: usize,
}

/// Decodes one LEB128 write-end delta from `deltas[*i..]`, advancing `*i`.
#[inline]
pub(crate) fn decode_write_delta(deltas: &[u8], i: &mut usize) -> usize {
    let byte = deltas[*i];
    if byte < 0x80 {
        *i += 1;
        usize::from(byte)
    } else {
        decode_write_delta_slow(deltas, i)
    }
}

#[cold]
#[inline(never)]
fn decode_write_delta_slow(deltas: &[u8], i: &mut usize) -> usize {
    let mut delta = 0usize;
    let mut shift = 0u32;
    while let Some(&byte) = deltas.get(*i) {
        *i += 1;
        delta |= usize::from(byte & 0x7f) << shift;
        if byte < 0x80 {
            return delta;
        }
        shift += 7;
    }
    delta
}

impl WriteEnds {
    #[inline]
    fn push(&mut self, end: usize) {
        let delta = end - self.last;
        self.last = end;
        self.count += 1;
        if delta < 0x80 {
            self.deltas.push(delta as u8);
        } else {
            self.push_large(delta);
        }
    }

    #[cold]
    #[inline(never)]
    fn push_large(&mut self, mut delta: usize) {
        while delta >= 0x80 {
            self.deltas.push(delta as u8 | 0x80);
            delta >>= 7;
        }
        self.deltas.push(delta as u8);
    }

    /// The ends, in order.
    fn ends(&self) -> impl Iterator<Item = usize> + '_ {
        let mut i = 0;
        let mut end = 0;
        std::iter::from_fn(move || {
            if i >= self.deltas.len() {
                return None;
            }
            end += decode_write_delta(&self.deltas, &mut i);
            Some(end)
        })
    }
}

impl std::io::Write for CutBuffer {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_all(buf)?;
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        self.bytes.extend_from_slice(buf);
        if let Some(ends) = &mut self.write_ends {
            if !buf.is_empty() {
                ends.push(self.bytes.len());
            }
        }
        Ok(())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl ReportWrite for CutBuffer {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        self.cuts.push(self.bytes.len(), Cut::Site(site));
        Ok(())
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        self.cuts.push(self.bytes.len(), Cut::Flush);
        Ok(())
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        let mut inserter = StreamInserter(InserterTarget::CutBuffer(self));
        f(&mut inserter)?;
        Ok(true)
    }
}

impl CutBuffer {
    /// An empty buffer of `capacity` bytes in which every write is one insertion of NCBI's: each
    /// non-empty `Write::write` or `write_all` (each piece of a `write!`) ends with a
    /// `Cut::Insertion`, as each write into the report's stream is one insertion there
    /// (`ReportStream`'s `Write`). A part of the report that the serial writer's own functions
    /// format away from the stream (on a pool's thread) is then written (`write_to`,
    /// `write_between`, `query_warnings::write_marked`) in the insertions those functions make when
    /// they write into the stream, so that the stream's buffer writes where the serial writer's
    /// does. `insertion`, `put`, `endl`, the sites and the flushes cut as in any `CutBuffer`; a
    /// `CutBuffer::default()` instead adds its writes to the insertion that the next cut ends
    /// (writers that cut their insertions themselves). The ends of the writes are kept apart from
    /// `cuts`, in one byte for most writes (`WriteEnds`), and join them in `into_parts` and
    /// `write_to`. `ends` reserves the bytes of the writes' ends, a byte for each write of fewer
    /// than 128 bytes (for rows whose fields and delimiters are written one by one, as many as
    /// their writes: 29 a row of the default tabular fields, `DEFAULT_ROW_WRITES` of
    /// `report/outfmt6.rs`; two bytes a row for rows written whole); both reservations grow as any
    /// `Vec`.
    pub fn of_writes(capacity: usize, ends: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(capacity),
            cuts: Cuts::default(),
            write_ends: Some(WriteEnds {
                deltas: Vec::with_capacity(ends),
                ..WriteEnds::default()
            }),
        }
    }

    /// The bytes and every cut: `cuts` with, in a buffer of `of_writes`, an insertion's end at
    /// the end of each write.
    pub fn into_parts(self) -> (Vec<u8>, Cuts) {
        let Self {
            bytes,
            cuts,
            write_ends,
        } = self;
        let cuts = match write_ends {
            Some(ends) => cuts.with_insertions(ends.ends(), ends.count),
            None => cuts,
        };
        (bytes, cuts)
    }

    /// An insertion of NCBI's of `bytes` (`operator<<` of a string or a number): its end is cut.
    #[inline]
    pub fn insertion(&mut self, bytes: &[u8]) {
        self.bytes.extend_from_slice(bytes);
        self.cuts.push(self.bytes.len(), Cut::Insertion);
    }

    /// The end of an insertion of NCBI's whose bytes were added to `bytes` since the last cut.
    #[inline]
    pub fn end_insertion(&mut self) {
        self.cuts.push(self.bytes.len(), Cut::Insertion);
    }

    /// NCBI's `put` of `byte` (`operator<<` of a `char`).
    #[inline]
    pub fn put(&mut self, byte: u8) {
        self.bytes.push(byte);
        self.cuts.push(self.bytes.len(), Cut::Put);
    }

    /// NCBI's `endl`: a `put` of a line feed, then a flush.
    #[inline]
    pub fn endl(&mut self) {
        self.put(b'\n');
        self.cuts.push(self.bytes.len(), Cut::Flush);
    }

    /// Writes the buffer to `writer` as NCBI inserts it (`CutCursor::write`) and empties it.
    pub fn write_to(&mut self, writer: &mut dyn ReportWrite) -> std::io::Result<()> {
        if self.cuts.cuts.is_empty() && self.cuts.objects.is_none() {
            if let Some(ends) = &mut self.write_ends {
                let result = writer.insert_write_ends(&self.bytes, &ends.deltas);
                self.bytes.clear();
                ends.deltas.clear();
                ends.last = 0;
                ends.count = 0;
                return result;
            }
        }
        if let Some(ends) = self.write_ends.as_mut().map(std::mem::take) {
            self.cuts = std::mem::take(&mut self.cuts).with_insertions(ends.ends(), ends.count);
        }
        let result = self
            .cuts
            .cursor()
            .write(writer, &self.bytes, 0, self.bytes.len());
        self.bytes.clear();
        self.cuts.cuts.clear();
        self.cuts.objects = None;
        result
    }

    /// Where the buffer is now (`WriteMark`): its bytes and the ends of its writes so far, in a
    /// buffer of `of_writes` without cuts each of whose bytes came in a write (`Write::write_all`;
    /// the pieces of a pool's tabular report, `x_tab_par`), so that its last write ends here. A
    /// writer of such a buffer keeps its flushes and the acts between its writes apart, each at
    /// its mark (`x_tab_par::PieceLines::posts`), and writes the bytes between two marks with
    /// `write_between`.
    pub fn mark(&self) -> WriteMark {
        debug_assert!(
            self.cuts.cuts.is_empty() && self.cuts.objects.is_none(),
            "a buffer of marks has no cuts"
        );
        let ends = self.write_ends.as_ref();
        debug_assert!(
            ends.is_some_and(|ends| ends.last == self.bytes.len()),
            "a mark is at the end of a write of a buffer of `of_writes`"
        );
        WriteMark {
            bytes: self.bytes.len(),
            ends: ends.map_or(0, |ends| ends.deltas.len()),
        }
    }

    /// Writes the bytes from mark `from` to mark `to` (`mark`; `from` first) to `writer` as NCBI
    /// inserts them: each write between them one insertion (`ReportWrite::insert_write_ends`, as
    /// `write_to` writes a buffer without cuts, whose writes these are in order), nothing between
    /// equal marks. The ends of the writes after a mark are counted from it (the deltas from the
    /// end of the write before), so the bytes from `from` take them as they are.
    pub fn write_between(
        &self,
        writer: &mut dyn ReportWrite,
        from: WriteMark,
        to: WriteMark,
    ) -> std::io::Result<()> {
        if to.bytes == from.bytes {
            return Ok(());
        }
        let deltas = self
            .write_ends
            .as_ref()
            .map_or(&[][..], |ends| &ends.deltas[from.ends..to.ends]);
        writer.insert_write_ends(&self.bytes[from.bytes..to.bytes], deltas)
    }

    /// The bytes of the buffer's blocks, by their capacities: its bytes, its cuts (without the
    /// writes recorded for objects) and the ends of its writes (tests of the memory of a pool's
    /// pieces; the cfg is the one of `x_tab_par`'s tests, its one user).
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(crate) fn capacity_bytes(&self) -> usize {
        self.bytes.capacity()
            + self.cuts.cuts.capacity() * std::mem::size_of::<(usize, Cut)>()
            + self
                .write_ends
                .as_ref()
                .map_or(0, |ends| ends.deltas.capacity())
    }
}

/// NCBI's insertions of `report`, one query's report of outfmt 16 or 15 (`site`,
/// `Site::Xml2Report`), into the report's stream: the writes of its object stream's buffer, taken
/// back from the report's bytes (`out_buffer::xml_pieces`, `json_pieces`).
pub(crate) fn report_pieces(site: Site, report: &[u8]) -> Vec<BufferPiece> {
    match site {
        Site::Xml2Report { json: true } => crate::report::serial::out_buffer::json_pieces(report),
        _ => crate::report::serial::out_buffer::xml_pieces(report, |tag| {
            crate::report::blast_xml2::is_string_element(tag)
        }),
    }
}

/// The writing of a buffer with its `Cuts`, part by part (`write`).
pub struct CutCursor<'c> {
    cuts: &'c [(usize, Cut)],
    /// NCBI's writes of the bytes of the objects of NCBI's object streams (`Cuts::object_pieces`).
    objects: &'c [ObjectBytes],
    next: usize,
    /// Where the region being written starts, and its site.
    region: (usize, Site),
    /// The rest of the region was done where NCBI's pieces decided its end (`failed`), or where
    /// NCBI's formatter caught its failure.
    skipping: bool,
    /// A failure that NCBI's formatter catches ended a region in the part being written: the
    /// part's write returns it, after what follows the region (`write`).
    caught: bool,
    /// The part goes on with an object of NCBI's object streams that the parts before it wrote
    /// without failure (`Cuts::cursor_after`): its first write declares the region again.
    goes_on: bool,
}

impl CutCursor<'_> {
    /// Writes `report[from..to]` to `writer`, the part after the parts written before: an
    /// insertion up to each cut in it, and each cut's region or flush (those at `to` too, which
    /// come before what follows the part).
    pub fn write(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        from: usize,
        to: usize,
    ) -> std::io::Result<()> {
        self.write_until(writer, report, from, to, usize::MAX)
    }

    /// `write` with the cuts before the `cuts_end`th alone: those after it, at `to`, come after
    /// what is written between (a text on standard error that the formatter made after them,
    /// `blastx::blast_xml::HeldOutput`).
    pub fn write_until(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        from: usize,
        to: usize,
        cuts_end: usize,
    ) -> std::io::Result<()> {
        self.write_cuts(writer, report, from, to, cuts_end, false)
    }

    /// `write` of the rest of a part of a report that is not its last (`report[from..]`): a
    /// failure that NCBI's formatter caught in the part is not returned here but carried to the
    /// next part (`carry`), whose first write returns it, as the one write of the whole report
    /// returns it after what follows the region.
    pub fn write_part_end(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        from: usize,
    ) -> std::io::Result<()> {
        self.write_cuts(writer, report, from, report.len(), usize::MAX, true)
    }

    /// Where this cursor ends its part (`CursorCarry`), once every cut of the part is written.
    pub fn carry(&self) -> CursorCarry {
        debug_assert_eq!(self.next, self.cuts.len(), "a part ends after its cuts");
        debug_assert!(
            !matches!(self.region.1, Site::Serial | Site::SerialThrow),
            "a part never ends inside an object of NCBI's object streams but a report of outfmt \
             16 or 15"
        );
        CursorCarry {
            site: self.region.1,
            skipping: self.skipping,
            caught: self.caught,
        }
    }

    /// `write_until`; `carries_caught`: a caught failure is kept for the next part
    /// (`write_part_end`).
    fn write_cuts(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        from: usize,
        to: usize,
        cuts_end: usize,
        carries_caught: bool,
    ) -> std::io::Result<()> {
        let cuts = &self.cuts[..cuts_end.min(self.cuts.len())];
        if std::mem::take(&mut self.goes_on) {
            writer.site(self.region.1)?;
        }
        let mut at = from;
        loop {
            // The run of insertions up to the next region or flush (or `to`), in one call.
            let run = self.next;
            let mut next = run;
            while cuts.get(next).is_some_and(|&(cut_at, cut)| {
                cut_at <= to && matches!(cut, Cut::Insertion | Cut::Put)
            }) {
                next += 1;
            }
            let other = cuts.get(next).copied().filter(|&(cut_at, _)| cut_at <= to);
            let stop = other.map_or(to, |(cut_at, _)| cut_at).max(at);
            if !self.skipping && (stop > at || next > run) {
                if let Err(error) = writer.insert_cut_run(report, at, &cuts[run..next], stop) {
                    self.failed(writer, report, error)?;
                }
            }
            self.next = next;
            at = stop;
            let Some((cut_at, cut)) = other else {
                // The catch returns to the formatter after the part (BLAST XML's next query, or
                // what follows a held XML2 report: its next insertion into the bad stream throws).
                if !carries_caught && std::mem::take(&mut self.caught) {
                    return Err(caught_failure());
                }
                return Ok(());
            };
            self.next += 1;
            if self.skipping && !matches!(cut, Cut::Site(_)) {
                continue;
            }
            self.skipping = false;
            match cut {
                Cut::Insertion | Cut::Put => {}
                Cut::Site(site) => {
                    if let Err(error) = writer.site(site) {
                        // The region's writes, made at its end, failed where NCBI's formatter
                        // catches it: that region is done, and the new one has started.
                        self.region_failed(writer, report, error)?;
                        self.skipping = false;
                    }
                    self.region = (cut_at, site);
                }
                Cut::Flush => {
                    if let Err(error) = writer.ncbi_flush() {
                        self.failed(writer, report, error)?;
                    }
                }
            }
        }
    }

    /// Whether the rest of the region being written is not written (`failed`).
    pub fn skipping(&self) -> bool {
        self.skipping
    }

    /// A failure of the region being written outside its bytes (the tie of a text on standard
    /// error that NCBI's formatter catches, `is_caught_report_write_failure`): the rest of the
    /// region is skipped, and the formatter's next insertions are in `Site::Report` (`failed`).
    pub fn caught_outside(&mut self, writer: &mut dyn ReportWrite) -> std::io::Result<()> {
        self.skipping = true;
        writer.site(Site::Report)
    }

    /// A failed insertion or flush of the region being written (`region_failed`). Where NCBI's
    /// formatter catches it, the catch returns to the formatter, whose next insertions are in
    /// `Site::Report` until it declares another region.
    #[cold]
    fn failed(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        error: std::io::Error,
    ) -> std::io::Result<()> {
        if self.region_failed(writer, report, error)? {
            writer.site(Site::Report)?;
        }
        Ok(())
    }

    /// A failed write of the region being written. A report of outfmt 16 or 15
    /// (`Site::Xml2Report`) is inserted in NCBI's writes of its object stream's buffer: where its
    /// write fails at the device, those of the region's bytes in the buffer
    /// (`Cuts::object_pieces`) decide NCBI's end (`ReportWrite::resolve_object`); where only its
    /// `Close` fails, the rest of the region (`Close`'s flush) is done.
    /// A failure that NCBI's formatter catches (`is_caught_report_write_failure`) ends the region:
    /// the rest of it is skipped, and what follows it is written (`caught`); returns whether it
    /// was caught.
    #[cold]
    fn region_failed(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        error: std::io::Error,
    ) -> std::io::Result<bool> {
        let resolved = if is_undecided_report_write_failure(&error) {
            let (start, site) = self.region;
            let end = self.cuts[self.next..]
                .iter()
                .find(|(_, cut)| matches!(cut, Cut::Site(_)))
                .map_or(report.len(), |&(at, _)| at);
            let object = &report[start.min(end)..end];
            // The writes that the region's bytes came with, and the bytes NCBI's buffer kept
            // after them where the object goes on after the buffer; else the region holds the
            // object from its start (an object written whole, as a held output replays it):
            // NCBI's writes of it, taken back from its bytes.
            let taken_back;
            let (pieces, after) = match self.objects.iter().find(|object| object.at == start) {
                Some(recorded) => (&recorded.pieces[..], &recorded.after[..]),
                None => {
                    taken_back = report_pieces(site, object);
                    (&taken_back[..], &[][..])
                }
            };
            debug_assert!(
                !matches!(site, Site::Xml2Report { .. })
                    || pieces.iter().map(|piece| piece.size).sum::<usize>() == object.len(),
                "NCBI's writes of the report's bytes in the buffer (`Cuts::object_pieces`)"
            );
            // The object's bytes are the region's and those kept after it, passed without a copy.
            writer.resolve_object(&mut |sink: &mut dyn PassSink| {
                for piece in pieces {
                    sink.piece(piece);
                }
                sink.write_all(object)?;
                sink.write_all(after)
            })
        } else {
            Err(error)
        };
        let caught = match resolved {
            Err(error) if is_caught_report_write_failure(&error) => true,
            resolved => {
                resolved?;
                false
            }
        };
        self.caught |= caught;
        self.skipping = true;
        Ok(caught)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1911-1931
/// NCBI's `DisplaySeqalign` of a query's alignments: from its first alignment (none shown: no
/// call that writes) they are written in its region (`Site::Alignments`), and at their end the
/// destructor of its `out2` flushes the stream (`CObjectOStream::Close`, `objostr.cpp:338-354`),
/// before the query's footer.
#[derive(Default)]
pub(crate) struct DisplaySeqalign {
    open: bool,
}

impl DisplaySeqalign {
    /// Before an alignment: the region starts at the first.
    pub(crate) fn enter<W: ReportWrite + ?Sized>(&mut self, writer: &mut W) -> std::io::Result<()> {
        if !self.open {
            self.open = true;
            writer.site(Site::Alignments)?;
        }
        Ok(())
    }

    /// After the query's last alignment: `out2`'s flush, then the report's region.
    pub(crate) fn leave<W: ReportWrite + ?Sized>(&mut self, writer: &mut W) -> std::io::Result<()> {
        if self.open {
            self.open = false;
            writer.ncbi_flush()?;
            writer.site(Site::Report)?;
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:456
/// An insertion of `NcbiEndl` (`endl`): a line feed, then NCBI's flush (`ReportWrite::ncbi_flush`),
/// as at the start of each query's footer and twice at the start of a pairwise report's epilog.
pub fn ncbi_endl<W: ReportWrite + ?Sized>(out: &mut W) -> std::io::Result<()> {
    out.write_all(b"\n")?;
    out.ncbi_flush()
}

/// A stream insertion (`operator<<`) in NCBI's report: one insertion (a string or a number) of
/// `bytes`, one write call, which the command line's report stream takes as one (`ReportStream`);
/// other writers just take the bytes. A string that LOSAT streams is `insert_streamed`.
pub fn insert(out: &mut (impl std::io::Write + ?Sized), bytes: &[u8]) -> std::io::Result<()> {
    out.write_all(bytes)
}

/// One insertion of NCBI's of `len` bytes that LOSAT streams instead of holding (the organism
/// report, whose runs of about 4 GiB of spaces `tax_report` keeps as counts): `fill` gives the bytes to
/// the `Insertion`, which writes them in pieces that NCBI's buffers (`NcbiBuffer`) write as they
/// write the whole. Each piece is longer than a buffer (an output file's buffer writes it with
/// what it holds and keeps nothing; standard output's keeps `(held + n) % block`, which adds up
/// over the pieces as over the whole, `cli::NcbiBuffer::sputn`), and each but the last ends in `largest_block` bytes without a newline (so a
/// line-buffered `cout` keeps its whole remainder there, as within the whole); the last is the
/// rest. A string without such a place is written in one piece.
pub fn insert_streamed<W: std::io::Write + ?Sized>(
    out: &mut W,
    len: u64,
    fill: impl FnOnce(&mut Insertion<'_, W>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    let mut insertion = Insertion {
        out,
        piece: Vec::new(),
        left: len,
        since_newline: 0,
    };
    fill(&mut insertion)?;
    debug_assert_eq!(insertion.left, insertion.piece.len() as u64);
    insertion.out.write_all(&insertion.piece)
}

/// The bytes of one insertion that LOSAT streams (`insert_streamed`).
pub struct Insertion<'w, W: std::io::Write + ?Sized> {
    out: &'w mut W,
    /// The piece being made.
    piece: Vec<u8>,
    /// The bytes of the insertion not written yet, `piece`'s among them.
    left: u64,
    /// How many bytes follow the last newline.
    since_newline: u64,
}

impl<W: std::io::Write + ?Sized> Insertion<'_, W> {
    /// The length from which a piece is written where it may end.
    const PIECE: usize = 1 << 16;

    /// The next bytes of the insertion.
    pub fn bytes(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.piece.extend_from_slice(bytes);
        self.since_newline = match bytes.iter().rposition(|&byte| byte == b'\n') {
            Some(at) => (bytes.len() - at - 1) as u64,
            None => self.since_newline + bytes.len() as u64,
        };
        self.end_piece()
    }

    /// The next `count` bytes of the insertion, spaces.
    pub fn spaces(&mut self, mut count: u64) -> std::io::Result<()> {
        while count > 0 {
            let n = count.min(Self::PIECE as u64);
            self.piece.resize(self.piece.len() + n as usize, b' ');
            self.since_newline += n;
            count -= n;
            self.end_piece()?;
        }
        Ok(())
    }

    /// Writes the piece where it may end (`insert_streamed`) once it is `PIECE` bytes long. A
    /// piece ends only if more than `largest_block` bytes follow it, which is at least a block, so
    /// the last piece always takes the buffer's branch of an insertion longer than the room, as the
    /// whole insertion does; a final piece that exactly filled a block would differ from the whole.
    fn end_piece(&mut self) -> std::io::Result<()> {
        let n = self.piece.len() as u64;
        let largest = crate::cli::largest_block() as u64;
        if n >= Self::PIECE as u64 && self.since_newline >= largest && self.left - n > largest {
            self.out.write_all(&self.piece)?;
            self.left -= n;
            self.piece.clear();
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68-93
/// The stream of a report as NCBI's formatter writes to it (`CBlastFormat::m_Outfile`), with
/// nothing of a program's before it: each write is one insertion (`operator<<`) of NCBI's
/// (`insert`, `insert_streamed`), passed on as one write. A writer becomes one only through the
/// constructors below, one per destination, each saying what comes after it: they are the only
/// places where a buffer or hold could come between the report's insertions and NCBI's buffer
/// (`ReportStream`, which counts each write as one insertion). A format's sink (`sink`: the
/// command line's `ReportStream`, `OutputSink::Report`, the same stream of the library's
/// `run_to_file`, or the library's and LOSAT Web's writers), blastx's command line (`report`), and
/// the hold of a library call (`held`). Only the command line's `-out` and standard output streams
/// and the `-out` stream of `run_to_file` take NCBI's regions and flushes (`ReportWrite`).
pub struct NcbiOstream<'a> {
    out: Box<dyn std::io::Write + 'a>,
    report: Option<ReportHandle>,
    /// The report stream that `out` is (`report`'s), written without `out`.
    direct: Direct,
    /// A hold before the report stream (`before_report`), which takes the regions and flushes in
    /// order with its bytes.
    hold: Option<Box<dyn ReportWrite + 'a>>,
}

/// Whether an [`NcbiOstream`] writes to its report stream itself, without `out`.
enum Direct {
    No,
    Report(ReportHandle),
    /// In a library call with a signal: a write fails once the caller asked to stop, as one of
    /// `out` does (`utils::stop::StoppingWriter`). The stream itself did not fail: it keeps what
    /// was written, and its end posts nothing.
    Stopping(ReportHandle, crate::utils::stop::StopSignal),
}

impl<'a> NcbiOstream<'a> {
    /// The report stream that the next write goes to without `out`, or the stop.
    #[inline]
    fn direct(&self) -> std::io::Result<Option<&ReportHandle>> {
        match &self.direct {
            Direct::No => Ok(None),
            Direct::Report(report) => Ok(Some(report)),
            Direct::Stopping(report, signal) => {
                signal.check_write()?;
                Ok(Some(report))
            }
        }
    }

    fn new(out: Box<dyn std::io::Write + 'a>) -> Self {
        NcbiOstream {
            out,
            report: None,
            direct: Direct::No,
            hold: None,
        }
    }

    /// A format's sink opened as its report's stream (`OutputSink::open`): the command line's
    /// `ReportStream` (`OutputSink::Report`) and the same stream of the library's `run_to_file`
    /// (`OutputSink::Out`, `ReportStream::of_library_file`); or the caller's writer as it is,
    /// which a library caller or LOSAT Web gives (no stream of NCBI's to model); or, for a
    /// library call's `Stdout` and `File` sinks, LOSAT's buffered standard output or file (the
    /// file kept for the run, `api::local_blast::KeptFile`; no stream of NCBI's either: the
    /// report's bytes are NCBI's, the times at which they reach the device are not).
    pub(crate) fn sink(
        sink: &'a mut crate::api::local_blast::OutputSink<'_>,
    ) -> std::io::Result<Self> {
        let report = sink.report_handle();
        let out = sink.open()?;
        let direct = match (&report, crate::utils::stop::current()) {
            (None, _) => Direct::No,
            (Some(report), None) => Direct::Report(report.clone()),
            (Some(report), Some(signal)) => Direct::Stopping(report.clone(), signal),
        };
        Ok(NcbiOstream {
            out,
            direct,
            report,
            hold: None,
        })
    }

    /// The command line's report stream `stream` of blastx and rpstblastn (`native::run_inner`),
    /// every format's.
    pub(crate) fn report(stream: ReportStream) -> NcbiOstream<'static> {
        let report = stream.handle();
        NcbiOstream {
            out: Box::new(stream),
            direct: Direct::Report(report.clone()),
            report: Some(report),
            hold: None,
        }
    }

    /// `hold`, a hold of blastx's command line before its report stream `report`
    /// (`blast_xml::HeldOutput`): it takes the bytes, and NCBI's regions and flushes in order with
    /// them (it passes them to `report`).
    pub(crate) fn before_report<H: ReportWrite + Clone + 'a>(
        hold: H,
        report: ReportHandle,
    ) -> Self {
        NcbiOstream {
            out: Box::new(hold.clone()),
            report: Some(report),
            direct: Direct::No,
            hold: Some(Box::new(hold)),
        }
    }

    /// blast_formatter's `-out` stream `stream` of one archive object (`blast_formatter`'s
    /// `StreamOut`, the object's sink): it takes the bytes, and NCBI's regions and flushes in order
    /// with them; its own `flush` holds (only NCBI's flushes reach the sink). No report stream of
    /// NCBI's is behind it here: the sink is that stream.
    pub(crate) fn formatter<H: ReportWrite + Clone + 'a>(stream: H) -> Self {
        NcbiOstream {
            out: Box::new(stream.clone()),
            report: None,
            direct: Direct::No,
            hold: Some(Box::new(stream)),
        }
    }

    /// The command line's report stream behind this one (`report`, `sink`).
    pub(crate) fn report_handle(&self) -> Option<&ReportHandle> {
        self.report.as_ref()
    }

    /// A format's stream (`sink`'s) behind the hold of a library call (`local::report_batches`,
    /// `blast_xml::HeldFormats`), which passes the writes and flushes on in their order (at the
    /// release, while it holds). The caller's writer has no stream of NCBI's (`sink`), so no buffer
    /// of NCBI's comes after the hold.
    pub(crate) fn held(
        stream: crate::algorithm::blastx::HeldFormatWriter<NcbiOstream<'a>>,
    ) -> Self {
        Self::new(Box::new(stream))
    }
}

impl std::io::Write for NcbiOstream<'_> {
    /// One insertion, written with one write of the stream.
    #[inline]
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_all(buf)?;
        Ok(buf.len())
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        match self.direct()? {
            Some(report) => report.insert(buf),
            None => self.out.write_all(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match &self.direct {
            // LOSAT's flushes of the command line's stream hold (`ReportStream`'s).
            Direct::Report(_) | Direct::Stopping(..) => Ok(()),
            Direct::No => self.out.flush(),
        }
    }
}

impl ReportWrite for NcbiOstream<'_> {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.site(site);
        }
        match &self.report {
            Some(report) => report.site(site),
            None => Ok(()),
        }
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.insert_cut_run(report, from, cuts, to);
        }
        match self.direct()? {
            Some(stream) => lock(&stream.0).insert_cut_run(report, from, cuts, to),
            None => self.out.write_all(&report[from..to.max(from)]),
        }
    }

    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.insert_write_ends(report, deltas);
        }
        match self.direct()? {
            Some(stream) => lock(&stream.0).insert_write_ends(report, deltas),
            None => self.out.write_all(report),
        }
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.ncbi_flush();
        }
        match &self.report {
            Some(report) => report.flush(),
            None => Ok(()),
        }
    }

    fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
        match &self.report {
            Some(report) => report.resolve_object(object),
            None => Ok(()),
        }
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        match (&self.report, &mut self.hold) {
            (_, Some(hold)) => hold.badbit(),
            (Some(report), None) => report.badbit(),
            (None, None) => Err(write_failure()),
        }
    }

    fn tied_to_posts(&self) -> bool {
        match (&self.report, &self.hold) {
            (_, Some(hold)) => hold.tied_to_posts(),
            (Some(report), None) => report.tied_to_posts(),
            (None, None) => false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:893-896 (`COStreamBuffer::FlushBuffer`)
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:339-354, :385-395
/// Writes `document`, the report of a side file of outfmt 13 or 14 made whole, to `file`: its one
/// part and its end (`SideFileWriter`), with `pieces`, NCBI's writes of the document's object
/// stream (`out_buffer::xml_pieces`, `json_pieces`), made where the writer writes them.
pub fn write_side_file(
    file: std::fs::File,
    document: &[u8],
    pieces: impl FnOnce() -> Vec<BufferPiece>,
) -> anyhow::Result<()> {
    SideFileWriter::open(file)?.whole(document, pieces)
}

/// A side file of outfmt 13 or 14 written as NCBI's `CNcbiOfstream` (no exception mask; its file
/// buffer, `NcbiStdio::File`) gets its report from the buffer of its object stream, in parts as
/// the report is serialized (`blast_xml2::framing`: a report written in parts while it is made, or
/// one made whole, `write_side_file`). Each part comes with its pieces, that buffer's writes
/// (`out_buffer::PieceModel`, each with the bytes it leaves in the buffer, its `m_BackLimit`
/// but at the end), each one insertion of the stream; the file's buffer holds at most 8,190
/// bytes between parts (`held`), and `finish` is `Close`.
///
/// A piece whose write of the file fails is the buffer's "write fault" (`CIOException::eWrite`):
/// the stream's `Close` posts 802.5 at the buffer's position then (the bytes it had written and
/// those it held, the piece's and the back limit's) with an empty stack, and the exception ends
/// the run at `CATCH_ALL`, which swallows that code (exit status 0), no later report and no master
/// file. Where only `Close`'s flush fails, its chain of posts ends in the destructor's 802.4 and
/// the run goes on. LOSAT's run ends as a failed write in both (Owner decision RGCUT-1,
/// 2026-12-04, Q-RGCUT=A): the write fault is `NativeError::write_failure_after` its post, exit
/// status 6, there; after the chain the run goes on and its report stream ends it with
/// `NativeError::write_failure` (`note_side_failure`, `Core::end`). The command line's process
/// (`cli::is_command_line_run`) writes NCBI's pieces, for the run's search (`program`,
/// `ReportStream::of_cli`) and for blast_formatter's report alike (whose stream,
/// `formatter_output`, is not the search's: its failed side file keeps the old error,
/// `blast_xml2::framing::side_file_write_error`). Without the command line's run (a library call
/// writes its side files without a stream of NCBI's) each part is one write, and a failed write
/// is that old error.
pub struct SideFileWriter<W: std::io::Write = std::fs::File> {
    file: W,
    /// The command line's process: NCBI's pieces are written.
    in_pieces: bool,
    /// The run's search program (`RUN_PROGRAM`), whose stream posts NCBI's failure.
    program: Option<&'static str>,
    /// NCBI's file buffer, and the bytes it holds.
    buffer: NcbiBuffer,
    held: Vec<u8>,
    /// The bytes the file took.
    landed: u64,
    /// The stream's position: the bytes of the pieces given so far.
    position: u64,
    /// A write failed where no piece's write fails NCBI's, only `Close`'s flush: nothing more is
    /// written, and `finish` posts NCBI's chain.
    failed: bool,
    /// The part whose write failed ended NCBI's report: the bytes of it that NCBI's object stream
    /// had written before the failing write (`posted_before_failure`).
    posted: Option<usize>,
    /// The run's report stream (`TIED_REPORT` at `open`), which a failed write of the file of the
    /// search (`program`) ends as a failed write (`note_side_failure`).
    report: Option<std::sync::Weak<std::sync::Mutex<Core>>>,
}

impl SideFileWriter<std::fs::File> {
    /// The writer of the side file `file`, just opened: NCBI's writes of the report before the side
    /// file are made first.
    pub fn open(file: std::fs::File) -> anyhow::Result<Self> {
        // One read of the run's report stream: `sync_report`'s, kept for a failed write.
        let report = lock(&TIED_REPORT).clone();
        if let Some(stream) = report.as_ref().and_then(std::sync::Weak::upgrade) {
            lock(&stream).sync()?;
        }
        let program = *lock(&RUN_PROGRAM);
        let stdio = NcbiStdio::of_file(&file);
        let mut writer = Self::new(file, stdio, crate::cli::is_command_line_run(), program);
        writer.report = report;
        Ok(writer)
    }
}

impl<W: std::io::Write> SideFileWriter<W> {
    /// The writer of the side file `file` whose buffer is `stdio` (`NcbiStdio::of_file`).
    pub(crate) fn new(
        file: W,
        stdio: NcbiStdio,
        in_pieces: bool,
        program: Option<&'static str>,
    ) -> Self {
        Self {
            file,
            in_pieces,
            program,
            buffer: NcbiBuffer::new(stdio),
            held: Vec::new(),
            landed: 0,
            position: 0,
            failed: false,
            posted: None,
            report: None,
        }
    }

    /// The writer whose failed file ends `report`'s run as a failed write (`open` takes the run's
    /// report stream, `TIED_REPORT`). Its tests are those of a Unix file (`ostream_tests`).
    #[cfg(all(test, unix))]
    pub(crate) fn noting(mut self, report: &ReportStream) -> Self {
        self.report = Some(std::sync::Arc::downgrade(&report.0));
        self
    }

    /// `document` whole: its one part (with `pieces()`, made where they are written) and its end.
    fn whole(
        mut self,
        document: &[u8],
        pieces: impl FnOnce() -> Vec<BufferPiece>,
    ) -> anyhow::Result<()> {
        let pieces = if self.in_pieces { pieces() } else { Vec::new() };
        self.part(document, &pieces)?;
        // A report written whole, after the posts of its making (blastx's held side files at
        // their release; a report of the framing goes through `part` and `finish`, which hand
        // the chain to the report's posts): `Close`'s chain now.
        match self.finish()? {
            Some(chain) => post_close_chain(&chain),
            None => Ok(()),
        }
    }

    /// The next part of the side file, `bytes`, of which `pieces` are NCBI's writes of its object
    /// stream's buffer, in order; bytes after the last piece are one more insertion.
    pub fn part(&mut self, bytes: &[u8], pieces: &[BufferPiece]) -> anyhow::Result<()> {
        if !self.in_pieces {
            return self
                .file
                .write_all(bytes)
                .map_err(|_| crate::report::blast_xml2::framing::side_file_write_error());
        }
        let (buffer, position) = (self.buffer, self.position);
        self.position += pieces.iter().map(|piece| piece.size as u64).sum::<u64>();
        if self.failed || self.write_pieces(bytes, pieces).is_ok() {
            return Ok(());
        }
        self.failed = true;
        // The parts before took every byte they wrote: the failing piece, if any, is this part's.
        let mut search = PieceSearch::new(buffer, position, self.landed);
        let failing = pieces
            .iter()
            .position(|piece| search.fails(piece.size))
            .map(|k| (k, search.position));
        // NCBI made the posts of the part up to the failing piece's start (its buffer had written
        // the pieces before), all of them where no piece fails.
        self.posted = Some(failing.map_or(usize::MAX, |(k, _)| {
            pieces[..k].iter().map(|piece| piece.size).sum()
        }));
        let Some(program) = self.program else {
            return Err(crate::report::blast_xml2::framing::side_file_write_error());
        };
        self.note_failure();
        match failing {
            // The piece's bytes and those it left in the object stream's buffer (`EndOfWrite`'s
            // write leaves none). NCBI's `CATCH_ALL` swallows the write fault (exit status 0);
            // LOSAT's run ends there as a failed write, its post first (Owner decision RGCUT-1,
            // 2026-12-04, Q-RGCUT=A). `bytes` is read only for a piece inside a byte block
            // (`BufferPiece::byte_block_trace`, ASN.1 text only: an outfmt 13 or 14 report has
            // none), whose line `write_fault_post` counts in a document written whole (`whole`:
            // its one part, from position 0).
            Some((k, end)) => {
                let post = write_fault_post(program, bytes, end as usize, &pieces[k]);
                Err(crate::cli::NativeError::write_failure_after(&post).into())
            }
            None => {
                self.posted = None;
                Ok(())
            }
        }
    }

    /// Whether the parts' pieces are written (the command line's process): without them each
    /// part is one write and the pieces need not be made.
    pub(crate) fn takes_pieces(&self) -> bool {
        self.in_pieces
    }

    /// After `part` failed: the bytes of the part that NCBI's object stream had written before
    /// the failing write, whose posts NCBI made (`blast_xml2::framing::Xml2Document::report_part`);
    /// `None` without NCBI's pieces (a library call's side file: no post of NCBI's is placed).
    pub fn posted_before_failure(&self) -> Option<usize> {
        self.posted
    }

    /// `Close`: what the file's buffer holds is written, and the file flushed; where the file failed
    /// and no piece's write failed NCBI's, `Close`'s chain of posts (`close_failure_posts`) is
    /// returned, for the caller to post after the report's posts (the run goes on).
    pub fn finish(mut self) -> anyhow::Result<Option<Vec<u8>>> {
        if !self.in_pieces {
            return self
                .file
                .flush()
                .map(|()| None)
                .map_err(|_| crate::report::blast_xml2::framing::side_file_write_error());
        }
        if !self.failed
            && write_device(&mut self.file, &mut self.landed, &self.held)
                .and_then(|()| self.file.flush())
                .is_ok()
        {
            return Ok(None);
        }
        match self.program {
            Some(program) => {
                self.note_failure();
                Ok(Some(close_failed(program, self.position)))
            }
            None => Err(crate::report::blast_xml2::framing::side_file_write_error()),
        }
    }

    /// The file of the search failed (a piece's write fault, or `Close`'s failed flush, after
    /// which NCBI's run goes on): the run's report stream ends the run as a failed write
    /// (`note_side_failure`).
    #[cold]
    fn note_failure(&self) {
        note_side_failure(self.report.as_ref().and_then(std::sync::Weak::upgrade));
    }

    /// NCBI's writes of `bytes` to the file (`part`): each of `pieces` is one insertion into the
    /// file's buffer, which writes as the `-out` file's does (`Core::write_file`: on Linux a piece
    /// that the buffer cannot keep, with what it holds 8,191 bytes or more, is written with what
    /// the buffer holds in one gathered write; `NcbiBuffer::written`); the bytes after the last
    /// piece are one more insertion.
    fn write_pieces(&mut self, bytes: &[u8], pieces: &[BufferPiece]) -> std::io::Result<()> {
        let mut at = 0;
        let ends = pieces
            .iter()
            .scan(0, |end: &mut usize, piece| {
                *end = (*end + piece.size).min(bytes.len());
                Some(*end)
            })
            .chain(std::iter::once(bytes.len()));
        for end in ends {
            let n = end - at;
            if n == 0 {
                continue;
            }
            let before = self.buffer.held();
            // A file's buffer counts the bytes, and reads them on a terminal (macOS's).
            self.buffer.sputn(n, &bytes[at..end]);
            match self.buffer.written(before, n) {
                None => self.held.extend_from_slice(&bytes[at..end]),
                Some(written) => write_written(
                    &mut self.file,
                    &mut self.landed,
                    &mut self.held,
                    &bytes[at..end],
                    written,
                    true,
                )?,
            }
            at = end;
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/serial/serialobject.cpp:816-828
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:893-896 (`COStreamBuffer::FlushBuffer`)
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354, :373-402, :527-531 (`ThrowError1`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247 (eWrite: exit status 0)
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:270, :421, :477-479
/// An object's ASN.1 text (`MSerial_AsnText`) into a file that NCBI's `GetStream` opened for it
/// (psiblast's and deltablast's `-out_pssm`, `algorithm::psiblast::pssm_save`) in a run of
/// `program`: `file` is that open (its buffer `stdio`, `NcbiStdio::of_file`), `document` the
/// object's bytes, `pieces` its object stream's writes of its buffer (`back_limit` that buffer's
/// `m_BackLimit`), `end` how NCBI's object stream ends the document (`DocumentEnd`; where it
/// throws, `document` is the text before the throw), `diagnostics` the run's diagnostics. The
/// caller made NCBI's writes of the report so far before the open (`sync_report`; what NCBI's buffer holds stays there): a report write that
/// fails stops NCBI before the save, and the open's truncation follows the report's writes. The
/// document is written whole; `Ok(true)` where the file took it.
///
/// A file that did not open is a failed `ofstream`, which takes no byte: the object stream's first
/// write of its buffer fails, posted at the buffer's position then (`write_fault_post`; NCBI
/// BLAST+ 2.17.0: deltablast `-save_each_pssm -out_pssm /dev/stdout`, `error at byte 4094`; a
/// missing folder), or at its line where that write is inside the hex of the query's letters. A
/// write of the object stream's buffer that fails posts the write fault. NCBI's `CATCH_ALL` ends
/// the run there with exit status 0; LOSAT's ends there with `BLAST failed to write output`, exit
/// status 6, after the post (`NativeError::write_failure_after`; Owner decision RGCUT-1,
/// 2026-12-04, Q-RGCUT=A, and 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A). Where only the
/// stream's last write fails (its `Close`'s flush), NCBI posts its chain of four errors and its
/// run goes on: the chain goes to `diagnostics` (with the BLAST archive, four of its messages, as
/// NCBI's `CBlastAppDiagHandler` saves every post) and the run goes on (`Ok(false)`: the caller
/// ends the run so after its reports). Where the stream throws (`DocumentEnd::Thrown`), NCBI's
/// flush of the throw is inside a handler that catches every exception and `Close` does not throw
/// again on a stream that is not in a good state: a write that fails there is swallowed, nothing is
/// posted, and the throw ends the run (`Ok(true)`). Where an exception from outside the stream
/// leaves it (`DocumentEnd::Unwound`), its `Close` flushes the bytes it holds as its last write, at
/// the document's length: the write fault or the chain that NCBI posts there goes to
/// `diagnostics` (`Ok(false)`), and the exception ends the run (the caller's). The command line, a
/// library call and LOSAT Web's run end alike.
pub fn write_object_file(
    file: std::io::Result<impl std::io::Write>,
    stdio: NcbiStdio,
    document: &[u8],
    pieces: impl FnOnce() -> Vec<BufferPiece>,
    program: &str,
    end: DocumentEnd,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
) -> anyhow::Result<bool> {
    let mut landed = 0u64;
    let opened = file.is_ok();
    if file
        .and_then(|mut file| {
            write_device(&mut file, &mut landed, document).and_then(|()| file.flush())
        })
        .is_ok()
    {
        return Ok(true);
    }
    object_file_failure(
        program,
        stdio,
        opened.then_some(landed),
        document,
        pieces(),
        end,
        diagnostics,
    )
}

/// `write_object_file`'s end where the file took `landed` bytes of `document` (`None`: the file
/// did not open), whose object stream ends it as `end` after its writes `pieces`: a write of the
/// object stream's buffer that fails is a write fault, which ends the run, but for an unwound
/// document's last write (`Close`'s flush), whose write fault goes to `diagnostics` (`Ok(false)`);
/// else the stream's throw swallows the failure (`Ok(true)`); else a file that did not open fails
/// at the stream's first write, and an open file's `Close`'s flush posts NCBI's chain to
/// `diagnostics` and the run goes on (`Ok(false)`).
#[cold]
#[inline(never)]
fn object_file_failure(
    program: &str,
    stdio: NcbiStdio,
    landed: Option<u64>,
    document: &[u8],
    mut pieces: Vec<BufferPiece>,
    end: DocumentEnd,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
) -> anyhow::Result<bool> {
    let closing = end.closing(document.len(), &mut pieces);
    let failed = match landed {
        Some(landed) => {
            let mut search = PieceSearch::new(NcbiBuffer::new(stdio), 0, landed);
            let k = pieces.iter().position(|piece| search.fails(piece.size));
            k.map(|k| (k, search.position as usize))
        }
        None => pieces.first().map(|first| (0, first.size)),
    };
    let unopened = BufferPiece::new(0, 0);
    let fault = match (failed, landed) {
        (Some((k, at)), _) => Some((Some(k), at, &pieces[k])),
        (None, _) if end == DocumentEnd::Thrown => return Ok(true),
        (None, None) => Some((None, 0, &unopened)),
        (None, Some(_)) => None,
    };
    match fault {
        Some((k, at, piece)) => {
            let post = write_fault_post(program, document, at, piece);
            if k.is_none() || k != closing {
                return Err(crate::cli::NativeError::write_failure_after(&post).into());
            }
            diagnostics.post(
                crate::report::diag_log::ERROR,
                &crate::wording::losat_bytes(&post),
            )?;
        }
        None => {
            let position: usize = pieces.iter().map(|piece| piece.size).sum();
            for post in close_failure_posts(program, position) {
                diagnostics.post(crate::report::diag_log::ERROR, &post)?;
            }
        }
    }
    Ok(false)
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354, :527-531 (`ThrowError1`)
// NCBI reference (598d8ae6): c++/include/serial/impl/objstack.hpp:201-214
/// How NCBI's object stream ends an object's document (`write_object_file`,
/// `StrategyStream::write_partial`), which decides its last write of its buffer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DocumentEnd {
    /// `EndOfWrite`: the document is whole, its last write among its writes of its buffer.
    Whole,
    /// The stream's own throw (`ThrowError1`: an element stated as `NULL`,
    /// `encoder::Thrown::NullElement`): its flush of the bytes it holds is inside a handler that
    /// catches every exception, and its `Close` does not flush again on a stream that is not in a
    /// good state, so a write that fails there is swallowed, nothing posted.
    Thrown,
    /// An exception from outside the stream (a delay buffer's read that failed,
    /// `encoder::Thrown::DelayedRead`), which leaves the writer's frames without setting the
    /// stream's fail flags: the stream's `Close` flushes the bytes it holds as its last write, at
    /// the document's length, and posts its failure there (`InGoodState`'s write fault, or the
    /// chain of the failed flush); then the exception ends the run.
    Unwound,
}

impl DocumentEnd {
    /// The end of a document whose object stream threw `thrown` (`None`: it did not).
    pub fn of(thrown: Option<&crate::report::serial::encoder::Thrown>) -> Self {
        match thrown {
            None => DocumentEnd::Whole,
            Some(crate::report::serial::encoder::Thrown::NullElement(_)) => DocumentEnd::Thrown,
            Some(crate::report::serial::encoder::Thrown::DelayedRead(_)) => DocumentEnd::Unwound,
        }
    }

    /// Adds to `pieces`, the writes of the buffer of a document of `length` bytes before its end,
    /// the write of `Close`'s flush of the bytes after them where the document is `Unwound` and
    /// they are not none: its index.
    fn closing(self, length: usize, pieces: &mut Vec<BufferPiece>) -> Option<usize> {
        if self == DocumentEnd::Unwound {
            Self::last_write(length, pieces)
        } else {
            None
        }
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354, :527-531 (`ThrowError1`)
    /// The writes of the buffer of a document of `length` bytes that NCBI's object stream ended as
    /// `self` (`StrategyStream::write_partial`, `CoutStrategy::write_partial`): `pieces`, those
    /// before its end, then the end's flush of the bytes after them, one write more where they are
    /// not none (`ThrowError1`'s where the document is `Thrown`, `Close`'s where it is `Unwound`,
    /// `closing`).
    fn end_writes(self, length: usize, pieces: &[BufferPiece]) -> Vec<BufferPiece> {
        let mut walked = pieces.to_vec();
        if self != DocumentEnd::Whole {
            Self::last_write(length, &mut walked);
        }
        walked
    }

    /// Adds to `pieces` the write of the bytes of a document of `length` bytes after them where
    /// they are not none: its index.
    fn last_write(length: usize, pieces: &mut Vec<BufferPiece>) -> Option<usize> {
        let written: usize = pieces.iter().map(|piece| piece.size).sum();
        (written < length).then(|| {
            pieces.push(BufferPiece::new(length - written, 0));
            pieces.len() - 1
        })
    }
}

/// NCBI's end where only `Close`'s flush of a side file failed, after `end` bytes of its object
/// stream (`SideFileWriter::finish`): its chain of posts, which the run's standard error writes
/// after the report's posts (`post_close_chain`, or a report's own posts,
/// `blast_xml2::framing::Xml2Document::end_report`).
#[cold]
#[inline(never)]
fn close_failed(program: &str, end: u64) -> Vec<u8> {
    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:899-907 (`COStreamBuffer::Flush`)
    // NCBI's chain, in LOSAT's words (`crate::wording::losat_bytes`: without the exceptions'
    // classes and codes, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12). NCBI's run goes on
    // after it with exit status 0; LOSAT's ends as a failed write (`note_side_failure`,
    // `Core::end`, Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    close_failure_posts(program, end as usize)
        .into_iter()
        .flatten()
        .collect()
}

/// Writes `chain`, `Close`'s posts of a side file written whole (`close_failed`), by the run's
/// standard error (`CliStderr`, tied to the report).
#[cold]
#[inline(never)]
fn post_close_chain(chain: &[u8]) -> anyhow::Result<()> {
    use std::io::Write;
    let mut stderr = CliStderr::process();
    stderr.write_all(chain)?;
    stderr.flush()?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:893-896
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:367-402
fn object_stream_error(program: &str, position: usize, detail: &str) -> String {
    let tag = post_tag(program);
    format!(
        "Error: (802.5) {tag}CObjectOStream: error at byte {position}: stack is empty: \
         {detail}\n"
    )
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:894-897
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:373-402, :1138-1148
// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:100-103
/// The single post of an object stream's write of its buffer that fails (`CIOException::eWrite`):
/// the write `piece` of the object's bytes `document`, which ends at the stream's position `end`,
/// with the buffer's end then `piece.leave` bytes further (what the write leaves in the buffer).
/// A write outside every byte block is posted by `~CObjectOStream`'s `Close`, at the buffer's end
/// with an empty stack; one inside a
/// constructed `ByteBlock` (an OCTET STRING, such as the hex of a sequence's letters:
/// `BufferPiece::byte_block_trace`) by `~ByteBlock`, while the ASN.1 text stream still lives, at
/// its line (one more than the line breaks of `document` before the buffer's end that NCBI's
/// line count counts: not those of a delay buffer's or a string's bytes, `BufferPiece::raw_eols`)
/// with the stack's trace (NCBI BLAST+ 2.17.0, `psiblast -out_pssm` of a 2,351-letter query in a folder
/// that does not exist: `error at line 65:
/// PssmWithParameters.pssm.query.seq.inst.seq-data.ncbistdaa: write fault`). The one form of the
/// post for the PSSM files (`write_object_file`), the side files (`SideFileWriter::part`) and the
/// search strategy (`StrategyStream::write_object`).
fn write_fault_post(program: &str, document: &[u8], end: usize, piece: &BufferPiece) -> Vec<u8> {
    let position = end + piece.leave;
    let Some(trace) = piece.byte_block_trace.as_deref() else {
        return object_stream_error(program, position, "write fault").into_bytes();
    };
    let before = &document[..position.min(document.len())];
    let line = 1 + before.iter().filter(|&&byte| byte == b'\n').count() as u64 - piece.raw_eols;
    let tag = post_tag(program);
    format!("Error: (802.5) {tag}CObjectOStream: error at line {line}: {trace}: write fault\n")
        .into_bytes()
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:899-907
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-354, :385-395
/// The four posts of `~CObjectOStream::Close` whose flush of a file failed (`CIOException::eFlush`),
/// each after `post_tag(program)` (none for the masking programs, which pass `""`), in LOSAT's words (`crate::wording::losat_bytes`: without the exceptions' classes and codes,
/// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
pub(crate) fn close_failure_posts(program: &str, position: usize) -> [Vec<u8>; 4] {
    let tag = post_tag(program);
    let lines = [
        object_stream_error(program, position, "cannot close output stream"),
        format!("Error: ({FLUSH_FAILED}) {tag}COStreamBuffer::Flush: failed\n"),
        format!("Error: ({SERIAL_IO_ERROR}) {tag}byte {position}: cannot close output stream\n"),
        format!(
            "Error: (802.4) {tag}Cannot close serializing output stream \
             ({SERIAL_IO_ERROR}) byte {position}: cannot close output stream\n"
        ),
    ];
    lines.map(|line| crate::wording::losat_bytes(line.as_bytes()).into_owned())
}

/// `GetType()::GetErrCodeString()` of the failed flush of a side file's object stream.
const FLUSH_FAILED: &str = "CIOException::eFlush";

/// `GetType()::GetErrCodeString()` of the serial stream's error of a failed close.
const SERIAL_IO_ERROR: &str = "CSerialException::eIoError";

type StrategyArchive<'a> = Option<&'a crate::report::archive::ArchiveHandle>;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
/// Posts `text` as one `ERROR` diagnostic to `diagnostics` and, when `archive` is active
/// (outfmt 11), saves it as one `code 2` message (`ArchiveHandle::write_post`). NCBI's texts that
/// name NCBI's C++ Toolkit are written in LOSAT's words (`crate::wording::internal_names_bytes`,
/// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12), on both.
pub(crate) fn post_strategy_error(
    diagnostics: &mut dyn std::io::Write,
    archive: StrategyArchive<'_>,
    text: &[u8],
) -> std::io::Result<()> {
    let text = &*crate::wording::internal_names_bytes(text);
    match archive {
        Some(handle) => handle.write_post(diagnostics, crate::report::diag_log::ERROR, text),
        None => diagnostics.write_all(text),
    }?;
    diagnostics.flush()
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1855-1897
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-907
/// Emits every `803.7` post in `posts` whose offset is within `limit` (or all posts when `limit`
/// is `None`), returning the number of posts emitted.
pub(crate) fn emit_strategy_posts(
    posts: &[(u64, Vec<u8>)],
    limit: Option<u64>,
    diagnostics: &mut dyn std::io::Write,
    archive: StrategyArchive<'_>,
) -> std::io::Result<usize> {
    let mut emitted = 0;
    for (written, text) in posts {
        if limit.is_some_and(|bound| *written > bound) {
            break;
        }
        post_strategy_error(diagnostics, archive, text)?;
        emitted += 1;
    }
    Ok(emitted)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:635-651
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-918
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-402
/// The `-export_search_strategy` file stream as NCBI's persistent `CNcbiOfstream` (no exception
/// mask; file buffer `NcbiStdio::File` of 8,191 bytes) receives each query batch's `Blast4-request`
/// from a fresh `CObjectOStreamAsn`.
///
/// Each request walks NCBI's `COStreamBuffer` pieces (`BufferPiece`):
/// - `803.7` replaced-character posts arrive at the piece offset `COStreamBuffer` had written before
///   each post (so posts before the 8,191-byte file buffer flushes land on `stderr` before the
///   request bytes reach the OS descriptor).
/// - A piece write that crosses the 8,191-byte threshold flushes to the OS descriptor; if that
///   write fails (or the stream is already `bad` from an earlier request), `Close` posts the single
///   `802.5 ... write fault` line at `pos + size + leave` and returns `StrategyWriteFault` (which
///   NCBI's `CATCH_ALL` swallows, exit status 0; LOSAT's run ends there as a failed write,
///   `cli::NativeError::of_writer_exception`, and writes the outfmt 11 error archive).
/// - Bytes remaining in the file buffer at the end of the request are flushed in `~CObjectOStream::Close`;
///   if that flush fails, `bad` is set, the 4-line `Close` failure chain is posted (as 4 `ERROR`
///   messages for outfmt 11), and the run continues; it ends as a failed write
///   (`failed`, `strategy::end_run`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
///
/// `-export_search_strategy -` with the report in `-out` is this stream on NCBI's `cout`
/// (`StrategyStream::cout`): standard output's buffer (`NcbiStdio::cout`) and no exception mask
/// (`CBlastFormat` sets the mask of the `-out` stream only), and `cerr`'s tie, by which a post
/// makes `cout` write what it holds first.
pub struct StrategyStream {
    device: JournaledDevice,
    bad: bool,
    program: &'static str,
    /// NCBI's buffer of the stream, which every request's `Close` flushes (standard output's is
    /// made by its first insertion and kept for the run).
    buffer: NcbiBuffer,
    /// The stream is `cout`, to which `cerr` is tied.
    tied: bool,
}

/// `StrategyStream::mark`: whether the stream was bad, and its buffer.
pub(crate) struct StrategyStreamMark(bool, NcbiBuffer);

impl StrategyStream {
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:781-797
    /// Creates a strategy stream over `device` for `program` (`ArchiveRequest::application`).
    pub fn new(
        device: Box<dyn std::io::Write + Send>,
        stdio: NcbiStdio,
        program: &'static str,
    ) -> Self {
        Self {
            device: JournaledDevice::new(device),
            bad: false,
            program,
            buffer: NcbiBuffer::new(stdio),
            tied: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-781
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
    /// The strategy stream of `-export_search_strategy -` where the report is not on standard
    /// output (`-out`): `cout` of the process (`standard_output_device`), apart from the report.
    pub(crate) fn cout(program: &'static str) -> Self {
        Self {
            device: JournaledDevice::new(standard_output_device()),
            bad: false,
            program,
            buffer: NcbiBuffer::new(NcbiStdio::cout()),
            tied: true,
        }
    }

    /// A write of the stream failed (`bad`: a piece's write fault, `Close`'s failed flush, the
    /// tie's failed write): the run ends as a failed write (`strategy::end_run`).
    pub(crate) fn failed(&self) -> bool {
        self.bad
    }

    /// The stream before requests that may be made again (`restart`; `ReportHandle::written_mark`).
    pub(crate) fn mark(&mut self) -> StrategyStreamMark {
        self.device.journal = Some(Journal::default());
        StrategyStreamMark(self.bad, self.buffer)
    }

    /// The requests are made again from `mark` (`ReportHandle::restart`): the last ones may come
    /// after the search (`strategy::end_run`).
    pub(crate) fn restart(&mut self, mark: StrategyStreamMark) {
        StrategyStreamMark(self.bad, self.buffer) = mark;
        if let Some(journal) = &mut self.device.journal {
            journal.restart();
        }
    }

    /// The requests since the mark are not made again.
    pub(crate) fn end_mark(&mut self) {
        self.device.journal = None;
    }

    /// `cerr`'s tie before a post (`tied`): `cout` writes what it holds (`held`). A failed write
    /// makes the stream bad without an exception (no mask), and its next piece is a write fault; a
    /// failed write of standard output leaves nothing held (`Core::thrown`'s note, line RG T6 D3).
    fn tie(&mut self, held: &mut Vec<u8>) {
        if !self.tied || held.is_empty() || self.bad {
            return;
        }
        let mut landed = 0u64;
        if write_device(&mut self.device, &mut landed, held)
            .and_then(|()| self.device.flush())
            .is_err()
        {
            self.bad = true;
        }
        held.clear();
        self.buffer.flush();
    }

    /// The posts of `posts` that come before the piece at `limit` (`emit_strategy_posts`), after
    /// `cerr`'s tie where the stream is `cout` (`tie`); returns how many were written.
    fn posts(
        &mut self,
        posts: &[(u64, Vec<u8>)],
        limit: Option<u64>,
        held: &mut Vec<u8>,
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<usize> {
        let count = posts
            .iter()
            .take_while(|(written, _)| limit.is_none_or(|bound| *written <= bound))
            .count();
        if count == 0 {
            return Ok(0);
        }
        self.tie(held);
        emit_strategy_posts(&posts[..count], None, diagnostics, archive)
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:893-896
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
    /// Marks the stream `bad`, posts the write fault `fault` (`write_fault_post`), and returns
    /// `StrategyWriteFault`.
    fn fail_write(
        &mut self,
        fault: &[u8],
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        self.bad = true;
        self.buffer.flush();
        post_strategy_error(diagnostics, archive, fault)?;
        Err(strategy_write_fault())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:635-651 (SaveSearchStrategy)
    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-918 (FlushBuffer and Flush)
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-402, :1138-1148
    /// Writes one complete `Blast4-request` encoded as `bytes` with NCBI's `COStreamBuffer` writes
    /// `pieces` and `803.7` posts `posts` (`(written_before_post, post_line)`).
    pub fn write_object(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        // NCBI's pending writes of the report before `SaveSearchStrategy` reach the report's
        // descriptor first, while bytes still held in NCBI's report buffer stay buffered.
        sync_report()?;
        let mut held = Vec::new();
        let mut landed = 0u64;
        let pos = self.write_pieces(
            bytes,
            pieces,
            posts,
            &mut held,
            &mut landed,
            diagnostics,
            archive,
        )?;
        // `Close`'s flush: the buffer holds nothing after it.
        self.buffer.flush();
        if !held.is_empty() && !self.bad {
            let flushed = write_device(&mut self.device, &mut landed, &held)
                .and_then(|()| self.device.flush());
            if flushed.is_err() {
                self.bad = true;
                for line in close_failure_posts(self.program, pos) {
                    post_strategy_error(diagnostics, archive, &line)?;
                }
            }
        }
        Ok(())
    }

    /// NCBI's writes `pieces` of the start of the request `bytes` into the stream's buffer, with
    /// the request's `803.7` posts `posts` at their places (all of them where every write is made):
    /// the bytes that the buffer holds after them are added to `held`, and those that reach the
    /// device to `landed`. A write that fails (or any, on a stream already `bad`) posts the write
    /// fault at its piece and returns `StrategyWriteFault` (`fail_write`). Returns the bytes of
    /// `bytes` walked.
    #[allow(clippy::too_many_arguments)]
    fn write_pieces(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        held: &mut Vec<u8>,
        landed: &mut u64,
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<usize> {
        let mut pos = 0usize;
        let mut next_post = 0usize;
        for piece in pieces {
            next_post += self.posts(
                &posts[next_post..],
                Some(pos as u64),
                held,
                diagnostics,
                archive,
            )?;
            if piece.size == 0 {
                continue;
            }
            if self.write_piece(&bytes[pos..pos + piece.size], held, landed) {
                let fault = write_fault_post(self.program, bytes, pos + piece.size, piece);
                return self.fail_write(&fault, diagnostics, archive).map(|()| pos);
            }
            pos += piece.size;
        }
        self.posts(&posts[next_post..], None, held, diagnostics, archive)?;
        Ok(pos)
    }

    /// One of NCBI's writes of its object stream's buffer, `chunk`, into the stream's buffer: the
    /// bytes that the buffer holds after it are `held`, those that reach the device are added to
    /// `landed`. Returns whether the write failed (any, on a stream already `bad`).
    fn write_piece(&mut self, chunk: &[u8], held: &mut Vec<u8>, landed: &mut u64) -> bool {
        if self.bad {
            return true;
        }
        let before = self.buffer.held();
        // The piece's bytes: standard output's buffer on a terminal writes at its newlines.
        self.buffer.sputn(chunk.len(), chunk);
        let Some(written) = self.buffer.written(before, chunk.len()) else {
            held.extend_from_slice(chunk);
            return false;
        };
        // The buffer writes what it held and the piece's first bytes, and keeps the piece's last
        // (none for Linux's file buffer; standard output's keeps what passes its last block), or,
        // macOS's file buffer after a flush, a block of what it held, keeping the rest and the
        // piece (`NcbiBuffer::written`).
        let failed = write_written(&mut self.device, landed, held, chunk, written, false)
            .and_then(|()| self.device.flush())
            .is_err();
        if failed {
            held.clear();
            self.buffer.flush();
        }
        failed
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:578-605
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-355, :527-531 (`ThrowError1`)
    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-918
    /// Writes the request `bytes` that NCBI's object stream wrote before it threw, ending it as
    /// `end`: its writes of its buffer before the throw, `pieces`, with its `803.7` posts `posts`,
    /// as a complete request's (`write_pieces`: a write that fails posts its write fault and
    /// returns `StrategyWriteFault`), then the bytes after them:
    /// - `DocumentEnd::Thrown` (an element stated as `NULL`, `encoder::NullElement`): the stream's
    ///   flush of them, whose failure is swallowed (`ThrowError1`'s flush is inside a handler that
    ///   catches every exception, and `Close` does not flush a stream that is not in a good
    ///   state).
    /// - `DocumentEnd::Unwound` (a delay buffer's read that failed): `Close`'s write of them, one
    ///   more write of the buffer, whose failure posts its write fault at the request's length
    ///   (`InGoodState`); then its flush of the stream, whose failure posts NCBI's chain there
    ///   (`close_failure_posts`, as `write_object`'s; NCBI BLAST+ 2.17.0, `tblastn` and `psiblast
    ///   -in_pssm` of a PSSM whose delayed member's number passes Int4 with
    ///   `-export_search_strategy /dev/full`: the chain at byte 420, then the exception, exit
    ///   status 255). Either is posted and the run goes on to the exception.
    pub fn write_partial(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        end: DocumentEnd,
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        sync_report()?;
        let mut held = Vec::new();
        let mut landed = 0u64;
        // NCBI's writes before the end, then the end's flush of the bytes after them (`end_writes`,
        // as `CoutStrategy`'s on the report's stream).
        let walked = end.end_writes(bytes.len(), pieces);
        let pos = self.write_pieces(
            bytes,
            pieces,
            posts,
            &mut held,
            &mut landed,
            diagnostics,
            archive,
        )?;
        let unwound = end == DocumentEnd::Unwound;
        match walked.get(pieces.len()) {
            Some(last) if unwound => {
                if self.write_piece(&bytes[pos..], &mut held, &mut landed) {
                    self.bad = true;
                    let fault = write_fault_post(self.program, bytes, bytes.len(), last);
                    return post_strategy_error(diagnostics, archive, &fault);
                }
            }
            // The throw's flush (`Thrown`), whose failure is swallowed (below).
            _ => held.extend_from_slice(&bytes[pos..]),
        }
        self.buffer.flush();
        if !self.bad
            && !held.is_empty()
            && write_device(&mut self.device, &mut landed, &held)
                .and_then(|()| self.device.flush())
                .is_err()
        {
            self.bad = true;
            if unwound {
                for line in close_failure_posts(self.program, bytes.len()) {
                    post_strategy_error(diagnostics, archive, &line)?;
                }
            }
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-781
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
/// The stream of `-export_search_strategy -`: NCBI's `cout`, the same object as the report's
/// stream where the report is on standard output (`-out` absent or `-`), else `cout` apart from
/// the report (`-out F`, `-out /dev/stdout`). Which of the two is known where the run makes its
/// report stream (`ReportStream::of_cli`, `attach`), after the strategy (NCBI opens the strategy
/// stream first).
pub struct CoutStrategy {
    program: &'static str,
    object: CoutObject,
}

/// What `CoutStrategy` writes into.
enum CoutObject {
    /// The run has made no report stream yet (`attach`): `cout` holds nothing of a report.
    Unattached,
    /// The report's stream, `cout` (`ReportStream::standard_output`): each request is one more
    /// object of an object stream of NCBI's on it (`insert_request`).
    Report(std::sync::Weak<std::sync::Mutex<Core>>),
    /// `cout` apart from the report in `-out` (`StrategyStream::cout`).
    Own(StrategyStream),
}

impl CoutStrategy {
    /// The stream of `-` of `program` (`ArchiveRequest::application`), until the run's report
    /// stream is made.
    pub fn new(program: &'static str) -> Self {
        CoutStrategy {
            program,
            object: CoutObject::Unattached,
        }
    }

    /// The run's report stream `report` is made: the requests go into it where it is `cout`, else
    /// into `cout` of their own.
    pub(crate) fn attach(&mut self, report: &RequestPoint) {
        self.object = if report.standard_output() {
            CoutObject::Report(report.0.clone())
        } else {
            CoutObject::Own(StrategyStream::cout(self.program))
        };
    }

    /// A write of `cout` of its own failed (`StrategyStream::failed`); the requests in the
    /// report's stream end with the report (`Core::end`).
    pub(crate) fn failed(&self) -> bool {
        match &self.object {
            CoutObject::Own(stream) => stream.failed(),
            CoutObject::Unattached | CoutObject::Report(_) => false,
        }
    }

    /// `cout` of its own.
    pub(crate) fn stream(&mut self) -> Option<&mut StrategyStream> {
        match &mut self.object {
            CoutObject::Own(stream) => Some(stream),
            CoutObject::Unattached | CoutObject::Report(_) => None,
        }
    }

    /// `cout` of its own where no report stream is attached (`attach`). Every command line run
    /// attaches its report stream before its first request (`ReportStream::of_cli`), so a request
    /// here is a slip of LOSAT's wiring, which a debug build (the tests) stops at; only the panic
    /// hook's writes (`archive::strategy::install_panic_hook`) may come before it.
    fn own(&mut self) -> &mut CoutObject {
        if matches!(self.object, CoutObject::Unattached) {
            debug_assert!(
                std::thread::panicking(),
                "LOSAT internal error: a request of -export_search_strategy - before the run's report stream"
            );
            self.object = CoutObject::Own(StrategyStream::cout(self.program));
        }
        &mut self.object
    }

    /// The report's stream of `report`, which lives until the run's end (`end_run` comes before
    /// `ReportStream::finish`): a stream gone is a slip of LOSAT's wiring, which a debug build
    /// (the tests) stops at, outside the panic hook's writes.
    fn report_core(
        report: &std::sync::Weak<std::sync::Mutex<Core>>,
    ) -> Option<std::sync::Arc<std::sync::Mutex<Core>>> {
        let core = report.upgrade();
        debug_assert!(
            core.is_some() || std::thread::panicking(),
            "LOSAT internal error: a request of -export_search_strategy - after the run's report stream ended"
        );
        core
    }

    /// `StrategyStream::write_object` on NCBI's `cout`.
    pub fn write_object(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        match self.own() {
            CoutObject::Report(report) => match Self::report_core(report) {
                Some(core) => insert_request(&core, bytes, pieces, posts, diagnostics, archive),
                None => Ok(()),
            },
            CoutObject::Own(stream) => {
                stream.write_object(bytes, pieces, posts, diagnostics, archive)
            }
            CoutObject::Unattached => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:578-605
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-355
    /// `StrategyStream::write_partial` on NCBI's `cout`: on the report's stream, the object
    /// stream's writes of its buffer before its end, `pieces`, each one insertion with the `803.7`
    /// posts `posts` between them, then the end's flush of the bytes after them, one insertion
    /// more (`DocumentEnd::end_writes`, as `StrategyStream::write_partial`'s), then its `Close`'s
    /// flush.
    pub fn write_partial(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        end: DocumentEnd,
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        match self.own() {
            CoutObject::Report(report) => match Self::report_core(report) {
                Some(core) => {
                    let walked = end.end_writes(bytes.len(), pieces);
                    insert_request(&core, bytes, &walked, posts, diagnostics, archive)
                }
                None => Ok(()),
            },
            CoutObject::Own(stream) => {
                stream.write_partial(bytes, pieces, posts, end, diagnostics, archive)
            }
            CoutObject::Unattached => Ok(()),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:635-651 (SaveSearchStrategy)
// NCBI reference (598d8ae6): c++/src/serial/serialobject.cpp:816-827 (WriteObject)
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-918 (FlushBuffer and Flush)
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-355 (`~CObjectOStream`'s Close)
/// A search strategy request `bytes` written by NCBI's object stream into the report's stream
/// `core` (`cout`, `-export_search_strategy -`): after the report's bytes before it (what LOSAT's
/// writer holds of them reaches the stream first: the flush of `diagnostics`, whose tie
/// `query_warnings::TiedDiagnostics` makes), each of NCBI's buffer writes `pieces` one insertion,
/// the `803.7` posts `posts` between them on `diagnostics` (whose `cerr` makes `cout` write what it
/// holds first, `tie_standard_output`, the request's pieces so far among it), then `Close`'s flush
/// of the stream. The insertions are an object's on NCBI's stream (`Site::Serial`): one that fails
/// while the formatter lives ends the run in `std::terminate`, as NCBI's does on standard output
/// (line RG survey F1c §2.7); the posts of the failure are not made (their tie throws).
fn insert_request(
    core: &std::sync::Arc<std::sync::Mutex<Core>>,
    bytes: &[u8],
    pieces: &[crate::report::serial::encoder::BufferPiece],
    posts: &[(u64, Vec<u8>)],
    diagnostics: &mut dyn std::io::Write,
    archive: StrategyArchive<'_>,
) -> std::io::Result<()> {
    // A panic's hook (`archive::strategy::install_panic_hook`) does not wait for the stream,
    // which the panicking thread may hold; the process ends without the report's held bytes too.
    if std::thread::panicking() {
        return Ok(());
    }
    diagnostics.flush()?;
    let report = lock(core).enter_object()?;
    let mut pos = 0usize;
    let mut next_post = 0usize;
    let mut result = Ok(());
    for piece in pieces {
        next_post +=
            emit_strategy_posts(&posts[next_post..], Some(pos as u64), diagnostics, archive)?;
        if piece.size == 0 {
            continue;
        }
        if let Err(error) = lock(core).insert(&bytes[pos..pos + piece.size]) {
            result = Err(error);
            break;
        }
        pos += piece.size;
    }
    if result.is_ok() {
        emit_strategy_posts(&posts[next_post..], None, diagnostics, archive)?;
        result = lock(core).flush();
    }
    let mut core = lock(core);
    let resolved = match result {
        Err(error) if is_undecided_report_write_failure(&error) => {
            core.resolve_object(&mut HeldPieces {
                pieces,
                object: bytes,
            })
        }
        other => other,
    };
    let left = core.leave_object(report);
    resolved.and(left)
}

/// `cerr.tie()`: before a write to standard error, the run's report on standard output writes
/// what it holds (`ReportStream::standard_output`); a report in `-out` is not tied (`Core::sync`).
pub fn tie_standard_output() -> std::io::Result<()> {
    match tied_report() {
        Some(report) => {
            let mut report = lock(&report);
            if report.standard_output {
                report.tie()
            } else {
                // The `-out` file is not tied: NCBI's writes before the text were made where NCBI
                // made them, and one that failed ended the run there.
                report.sync()
            }
        }
        None => Ok(()),
    }
}

/// The run's report stream (`TIED_REPORT`) while it lives.
fn tied_report() -> Option<std::sync::Arc<std::sync::Mutex<Core>>> {
    lock(&TIED_REPORT)
        .as_ref()
        .and_then(std::sync::Weak::upgrade)
}

/// The write of an outfmt 13 or 14 side file of the search failed (`SideFileWriter::part`,
/// `SideFileWriter::finish`): the run's report stream (`report`, `TIED_REPORT`) ends the run as a
/// failed write (`Core::end`), where NCBI's run goes on after the failure (`Close`'s failed flush)
/// and where the run's error, the write fault's, is dropped (`blastx::blast_xml::SideState`'s
/// drop, at the end of a run that ends with an error, which may be a silent one). A run whose
/// error is the write fault's ends with it: `Core::end` adds no second text.
fn note_side_failure(report: Option<std::sync::Arc<std::sync::Mutex<Core>>>) {
    if let Some(report) = report {
        lock(&report).side_failed = true;
    }
}

/// Before a text that NCBI writes outside `cerr`, where no tie flushes `cout`: through the
/// handler of the `-logfile` file (`cerr_post`) or to a side file (`write_side_file`). NCBI's
/// writes of the report so far were made where NCBI made them (`Core::sync`: a tool's closed pipe
/// is the error); what NCBI's buffer holds stays there.
pub fn sync_report() -> std::io::Result<()> {
    match tied_report() {
        Some(report) => lock(&report).sync(),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:279-297
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:261-264
/// The run waits here: a query batch's search starts, after the batch is read and its search
/// strategy request is made. NCBI makes every write of its own at once (its only buffers are the
/// streams'), and nothing during a search, so what is on the devices while it searches is what it
/// wrote before: the batch's posts made before the search (`posts`: the reader's messages of the
/// batch's records, the posts of the bytes NCBI's stream replaced in the request, and the
/// request's mark, which writes the requests through the batch to the strategy file,
/// `StrategyExport::release_through`), each to `diagnostics` (a whole post also a message of the
/// archive `archive`), and the report's writes so far, made where NCBI made them (`sync_report`:
/// a tool's closed pipe is the error); what NCBI's buffer holds stays held. A stream of a library
/// caller or of LOSAT Web is handed over at the run's end: there is nothing to make
/// (`tied_report`).
pub fn before_wait(
    posts: &crate::report::diag_log::Posts,
    diagnostics: &mut dyn std::io::Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> std::io::Result<()> {
    posts.write(diagnostics, archive)?;
    sync_report()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-860
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
/// The run waits here too: it reads its query input, which may block (a pipe or a FIFO that its
/// writer has not filled yet), before its first batch and before each next one, never after the
/// batch the input ended with (`input_source::read_source_batches`). NCBI's prolog is
/// written before the first read (`IsIStreamEmpty` answers at once for a pipe: it has no
/// position) and each batch's report before the next batch is read: those writes were made where
/// NCBI made them (`sync_report`), as at `before_wait`. `-query -` is `cin` (`from_cin`), which is tied to
/// `cout`: each of its reads makes `cout` write what it holds first, so a report on standard
/// output is written whole there (observed: 343 B of blastx's outfmt 0 prolog before the first
/// read of a pipe, where `-out` has 17 B; `Core::cin_tie`). Whether the input can still be read:
/// false where that flush failed and made `cin` bad (the reader then finds the input's end).
pub fn before_read(from_cin: bool) -> std::io::Result<bool> {
    let Some(report) = tied_report() else {
        return Ok(true);
    };
    let mut report = lock(&report);
    match from_cin && report.standard_output {
        true => report.cin_tie(),
        // A report in `-out` is not tied to `cin`: NCBI's writes before the read are made.
        false => report.sync().map(|()| true),
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696
/// NCBI's `cerr` (unbuffered, tied to `cout`) as NCBI BLAST+ 2.17.0's Linux build treats a write
/// that fails (observed: standard error on `/dev/full`, in a file at its size limit, or a pipe
/// whose reader closed it; line RG item T6a, review 2 D2): the stream becomes bad and the run goes
/// on as if the text were written; a bad `cerr` takes no later text, and a later post no longer
/// makes standard output write what it holds first (the tie, `tie_standard_output`, works on a
/// good `cerr` only). So a full standard error changes neither the report nor the exit status. A
/// pipe whose reader closed it fails the same way (`EPIPE`: the Rust runtime ignores SIGPIPE),
/// where NCBI is ended by SIGPIPE (exit status 141, no text), which LOSAT cannot be without a
/// native call: the form of NCBI's failed write of standard error (approved exception 5 of
/// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`, the Owner's answer A to line RG's T6-Q1, 2026-11-17).
/// Where the standard error is the file of `-logfile` (tblastx's, rpsblast's and rpstblastn's
/// run, `DiagTarget::into_standard_error`), a failed write is dropped and the next is made, as
/// NCBI's handler of that file writes each post and ignores what the write returns
/// (`CFileHandleDiagHandler::Post`; NCBI BLAST+ 2.17.0 tblastx `-logfile /dev/full` runs and
/// writes its report; line WQA's D11 round 2, 2026-11-20); the run notes it, and a run that ends
/// without an error then ends as a failed write, exit status 6 where NCBI's is 0
/// (`ncbi_environment::note_log_write_failed`; line RG's RGCUT-1, line RG-T item W2i).
pub(crate) struct Cerr {
    bad: std::sync::atomic::AtomicBool,
    /// Its writes since `ReportHandle::written_mark`.
    journal: std::sync::Mutex<Option<Journal>>,
}

/// The command line's `cerr`: the process's standard error.
static PROCESS_CERR: Cerr = Cerr::new();

impl Cerr {
    const fn new() -> Self {
        Cerr {
            bad: std::sync::atomic::AtomicBool::new(false),
            journal: std::sync::Mutex::new(None),
        }
    }

    /// `ReportHandle::written_mark`: whether a write failed before.
    fn mark(&self) -> bool {
        *lock(&self.journal) = Some(Journal::default());
        self.failed()
    }

    /// `ReportHandle::restart`: `bad`, what `mark` gave.
    fn restart(&self, bad: bool) {
        self.bad.store(bad, std::sync::atomic::Ordering::Relaxed);
        if let Some(journal) = &mut *lock(&self.journal) {
            journal.restart();
        }
    }

    /// `ReportHandle::end_mark`.
    fn end_mark(&self) -> std::io::Result<u64> {
        (lock(&self.journal).take()).map_or(Ok(0), |journal| journal.left())
    }

    /// Writes `text` to `device`.
    fn write_whole(&self, device: &mut dyn std::io::Write, text: &[u8]) -> std::io::Result<()> {
        use std::io::Write;
        let mut journal = lock(&self.journal);
        let journal = journal.as_mut();
        let mut device = Journaling { device, journal };
        device.write_all(text)?;
        device.flush()
    }

    /// Whether a write failed (`badbit`).
    fn failed(&self) -> bool {
        self.bad.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Writes `text` to `device`; a failed write makes the stream bad.
    fn write(&self, device: &mut dyn std::io::Write, text: &[u8]) {
        if self.write_whole(device, text).is_err() {
            self.bad.store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Writes `text` to the process's standard error (`write`), or to the file of `-logfile`,
    /// whose failed write is dropped and noted: the run's end reads it
    /// (`ncbi_environment::note_log_write_failed`; line RG-T item W2i).
    fn write_process(&self, text: &[u8]) {
        if crate::blastinput::ncbi_environment::terminal_stderr().is_some() {
            if self.write_whole(&mut std::io::stderr(), text).is_err() {
                crate::blastinput::ncbi_environment::note_log_write_failed();
            }
            return;
        }
        self.write(&mut std::io::stderr(), text);
    }
}

/// `text` on the command line's standard error as NCBI's `cerr` takes it (`Cerr`): after the tie
/// (`tie_standard_output`, whose error is the report stream's: `std::terminate` while the
/// formatter lives), nothing on a bad `cerr`. The application's posts outside the report (the
/// error of `CATCH_ALL`, `cli::exit_on_native_error`) are written so too. Where the run's
/// messages follow `-logfile` (`ncbi_environment::terminal_stderr`), NCBI's handler of that file
/// writes them, not `cerr`, so no tie flushes `cout`: NCBI's writes so far are made alone
/// (`sync_report`).
pub fn cerr_post(text: &[u8]) -> std::io::Result<()> {
    if text.is_empty() || PROCESS_CERR.failed() {
        return Ok(());
    }
    if crate::blastinput::ncbi_environment::terminal_stderr().is_some() {
        sync_report()?;
    } else {
        tie_standard_output()?;
    }
    PROCESS_CERR.write_process(text);
    Ok(())
}

/// No NCBI counterpart: a text of LOSAT's own on standard error, which NCBI does not write: its
/// diagnostics (the variables of `utils::xdiag`, `LOSAT_TIMING`, `LOSAT_DIAGNOSTICS`,
/// `LOSAT_WASI_THREADS_DEBUG`, a `verbose` path), the notices of a diagnostic variable that the
/// build ignores and of a `LOSAT_BLASTX_WORKER_LOG` that cannot be written, and
/// `--install-shims`'s usage and error (`cli::main_entry`), written on the process's standard
/// error with one `write_all`, which `std::io::Stderr` makes under one lock
/// of standard error, so that no other thread's line comes inside it; the device is the one
/// `eprintln!` wrote to (the `-logfile` file where it replaced standard error, nowhere on
/// wasm32-unknown-unknown, where the standard library's standard error takes and drops every
/// write). A write that fails (a full device, a pipe whose reader has gone) is dropped and the run
/// goes on, where `eprintln!` panicked (line RG-T item W2h). It is not NCBI's `cerr`
/// (`cerr_post`), as NCBI writes no such text: it neither makes the report on standard output
/// write what it holds (`tie_standard_output`), so that the report's writes, and how a failed
/// one ends the run, stay those of the run without the variable, nor marks `cerr` bad (`Cerr`),
/// so that NCBI's own posts are written, or fail, as they would without it. `diag_line!` is its
/// `eprintln!`. Cold and never inlined, as `eprintln!`'s `std::io::_eprint` is one call: the
/// standard error's lock, the write and the dropped error stay out of the code that calls it.
#[cold]
#[inline(never)]
pub fn diagnostic_post(text: &[u8]) {
    use std::io::Write;
    let _ = std::io::stderr().write_all(text);
}

/// No NCBI counterpart: the line of `diag_line!`, `args` and a newline, made here and posted with
/// one `diagnostic_post`. Cold and never inlined, so that a `diag_line!` (in a hot loop too) is
/// one call with the `format_args!` it was given, as `eprintln!` was, and not the formatting,
/// the string's growth and its drop at every site.
#[cold]
#[inline(never)]
pub fn diagnostic_line(args: std::fmt::Arguments<'_>) {
    let mut line = std::fmt::format(args);
    line.push('\n');
    diagnostic_post(line.as_bytes());
}

/// No NCBI counterpart: `eprintln!` for LOSAT's own lines (`diagnostic_line`, `diagnostic_post`:
/// a line that cannot be written is dropped). The arguments are `format!`'s, and the line ends
/// with a newline, so a working standard error takes the bytes `eprintln!` wrote.
macro_rules! diag_line {
    () => {
        $crate::report::ostream::diagnostic_post(b"\n")
    };
    ($($arg:tt)*) => {
        $crate::report::ostream::diagnostic_line(::std::format_args!($($arg)*))
    };
}
pub(crate) use diag_line;

/// The terminal's `cerr` where the run's messages follow `-logfile`
/// (`ncbi_environment::terminal_stderr`): its own state, as the posts to that file are no writes
/// of `cerr`.
static TERMINAL_CERR: Cerr = Cerr::new();

/// A text that NCBI inserts into `cerr` itself (the lines of an alias file's id list,
/// `SeqDb::take_cerr`), where the run's messages follow `-logfile` and the process's standard
/// error is that file (`ncbi_environment::terminal_stderr`, tblastx's, rpsblast's and
/// rpstblastn's run): on the terminal's standard error, which `cerr` still is, after the tie
/// (`tie_standard_output`), nothing on a bad `cerr` (`TERMINAL_CERR`); not in the file, which
/// takes only the posts of NCBI's diagnostics handler (probes `l3`-`l5`, `l9` of line RG-F3,
/// review R-O4-1b H4). `None` where the standard error was not replaced: the caller writes `text`
/// on its own stream.
pub fn terminal_cerr(text: &[u8]) -> Option<std::io::Result<()>> {
    let mut terminal = crate::blastinput::ncbi_environment::terminal_stderr()?;
    if text.is_empty() || TERMINAL_CERR.failed() {
        return Some(Ok(()));
    }
    Some(tie_standard_output().map(|()| TERMINAL_CERR.write(&mut terminal, text)))
}

thread_local! {
    /// Whether this thread is writing a `cerr` text to a run's diagnostics stream
    /// (`write_as_cerr`).
    static WRITING_CERR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// No NCBI counterpart: `write`, the write of a text that NCBI inserts into `cerr` itself
/// (`terminal_cerr`'s) to a run's diagnostics stream where the process's standard error was not
/// replaced: the stream's writes say so (`writing_cerr`) while it runs. A library call's run, whose
/// messages follow `-logfile` in a sink of its own (`api::start::RunSink`: the file, or nowhere), sends
/// them to its caller's diagnostics, which stand for the terminal's standard error there, as
/// `terminal_cerr` does on the command line: the run is the same on both surfaces (review R-O4-1d
/// H?1 of line RG-F3, item O-4).
pub fn write_as_cerr<R>(write: impl FnOnce() -> R) -> R {
    /// Gives the thread back its mark when the write ends, by a panic too.
    struct Mark(bool);
    impl Drop for Mark {
        fn drop(&mut self) {
            WRITING_CERR.with(|cell| cell.set(self.0));
        }
    }
    let _mark = Mark(WRITING_CERR.with(|cell| cell.replace(true)));
    write()
}

/// Whether the write being made on this thread is a `cerr` text (`write_as_cerr`).
pub fn writing_cerr() -> bool {
    WRITING_CERR.with(std::cell::Cell::get)
}

/// No NCBI counterpart: the one writer of a text that NCBI inserts into `cerr` itself (the lines
/// of an alias file's id list, `SeqDb::take_cerr`, also BLAST XML's per-query lines,
/// `blast_xml::XmlRun::db_lines`) to a run's diagnostics stream `stream`
/// (`archive::RunDiagnostics::cerr`, a document's `cerr` posts in `query_warnings::HitPosts`): on
/// the terminal where the process's standard error is the file of `-logfile` (`terminal_cerr`),
/// else `write` of it marked as a `cerr` text (`write_as_cerr`), after `stream` is flushed, so that
/// the stream's own pending posts (`api::local_blast::PostsFirst`) keep their target (review
/// R-O4-1f H2 and L1 of line RG-F3, item O-4).
pub fn write_cerr_text<W: std::io::Write + ?Sized>(
    stream: &mut W,
    text: &[u8],
    write: impl FnOnce(&mut W, &[u8]) -> std::io::Result<()>,
) -> std::io::Result<()> {
    if text.is_empty() {
        return Ok(());
    }
    if let Some(written) = terminal_cerr(text) {
        return written;
    }
    stream.flush()?;
    write_as_cerr(|| write(stream, text))
}

/// The command line's standard error (`cerr_post`), tied to the report's standard output
/// (`tie_standard_output`): what standard output writes before a text is written before it where
/// the text is made. A whole message is written with one `write_all` of the stream, which
/// `std::io::Stderr` writes under one lock of standard error, so that no other thread's message
/// comes inside it. An empty write is no write of NCBI's to `cerr` (a query without warnings,
/// whose `ERR_POST` NCBI does not make): it writes nothing of the report. A failed write of
/// standard error is no error of the run (`Cerr`).
pub struct CliStderr;

impl CliStderr {
    /// The process's standard error.
    pub fn process() -> Self {
        CliStderr
    }
}

impl std::io::Write for CliStderr {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        cerr_post(buf)?;
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        cerr_post(buf)
    }

    fn write_fmt(&mut self, args: std::fmt::Arguments<'_>) -> std::io::Result<()> {
        self.write_all(args.to_string().as_bytes())
    }

    /// Standard error holds nothing.
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(all(test, unix))]
#[path = "ostream_tests.rs"]
mod tests;
