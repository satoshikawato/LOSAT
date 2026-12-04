//! The report's output stream as NCBI's writes it: the command line's report stream
//! (`ReportStream`), behind NCBI's buffer of the stream (`cli::NcbiBuffer`, the one model of it,
//! `cli/stdio_buffer.rs`), the stream that NCBI's formatter writes to (`NcbiOstream`) and the tie of
//! standard error to standard output (`tie_standard_output`).

use crate::cli::{NcbiBuffer, NcbiStdio, NCBI_BUFSIZ};
use crate::report::serial::out_buffer::BufferPiece;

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
    /// `~CBlastFormat` resets the stream's exceptions (`blast_format.hpp:415`): a failed write is
    /// not reported.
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
/// exit status 0 and no text (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10). On Windows NCBI's
/// write fails without a signal, as any failed write.
pub(crate) fn ends_like_sigpipe(error: &std::io::Error) -> bool {
    cfg!(not(windows)) && error.kind() == std::io::ErrorKind::BrokenPipe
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
/// `CIOException`s and ends the run with exit status 0 (`cli::NativeError::silent_end`).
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

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247 (silent exit 0)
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
/// - after `~CBlastFormat` a bad stream drops the insertions, and a failed write is not reported
///   (the exit flushes C's `stdout` without a check).
///
/// `cerr` is tied to `cout`: a write to standard error writes what standard output holds first
/// (`tie_standard_output`, `CliStderr`); where that fails while the formatter lives, the post's
/// destructor throws (`std::terminate`). The `-out` file is not tied: a text on standard error
/// does not write it.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:317-323
pub struct ReportStream(std::sync::Arc<std::sync::Mutex<Core>>);

/// What `ReportStream` holds.
struct Core {
    device: Box<dyn std::io::Write + Send>,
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

/// NCBI's insertions of `pieces` (their sizes) of an object (an object stream's buffer writes)
/// into NCBI's buffer `buffer`, from the stream's position `position`, against a device that took
/// the stream's first `landed` bytes: the first piece at which the buffer writes past them (the
/// write that fails), by its index and the stream's position at its end; `None` where every write
/// of the buffer inside the object succeeds (`Core::resolve_object`, `side_file_failure`).
fn failed_piece(
    mut buffer: NcbiBuffer,
    mut position: u64,
    pieces: impl IntoIterator<Item = usize>,
    landed: u64,
) -> Option<(usize, u64)> {
    for (k, piece) in pieces.into_iter().enumerate() {
        position += piece as u64;
        let held = buffer.held();
        // The pieces' bytes are not read: a file's buffer counts them.
        buffer.sputn(piece, &[]);
        let writes = piece > 0 && buffer.held() < held + piece;
        if writes && position - buffer.held() as u64 > landed {
            return Some((k, position));
        }
    }
    None
}

/// Whether NCBI's insertions `pieces` of an object, from the start of a stream with NCBI's buffer
/// `stdio` whose device took its first `landed` bytes, make a write of the device that fails
/// inside the object (`failed_piece`): an object stream's `write fault` before its `Close`, which
/// a masking program's `~CObjectOStream` turns into NCBI's abort; else only the `Close`'s flush
/// fails (`close_failure_posts`). NCBI BLAST+ 2.17.0 on `/dev/full` (line WW item WW4f): an
/// `-out` file's buffer writes from an object of 8,191 bytes; standard output's (4,096 bytes)
/// from 4,096 bytes of ASN.1 binary or XML and 4,097 of ASN.1 text.
pub(crate) fn object_write_fails(stdio: NcbiStdio, pieces: &[usize], landed: u64) -> bool {
    failed_piece(NcbiBuffer::new(stdio), 0, pieces.iter().copied(), landed).is_some()
}

/// Where NCBI's buffer, as it was `before` an insertion of which it writes the first `written`
/// bytes (with what it held), ends its first write: standard output's buffer (C's `stdout`), once
/// made, is filled and written first, then the insertion's whole blocks that follow, in a write of
/// their own (`_IO_new_file_xsputn`); the `-out` file's buffer writes them all at once.
fn fill_of(before: NcbiBuffer, written: usize) -> usize {
    match before.stream() {
        NcbiStdio::Cout {
            block,
            lines: false,
        } if before.room() > 0 => (block - before.held()).min(written),
        _ => written,
    }
}

impl Core {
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

    /// One insertion of NCBI's (`ReportWrite::insertion`), an empty one too (`insert_empty`).
    #[inline]
    fn insertion(&mut self, buf: &[u8]) -> std::io::Result<()> {
        if buf.is_empty() {
            return self.insert_empty();
        }
        self.insert(buf)
    }

    /// NCBI's insertion of an empty string (`sputn` of no byte): the `-out` file's buffer writes
    /// what it holds when it is full (8,191 bytes, after a `put`: `xsputn`'s gathered write of the
    /// buffer and no byte); every other buffer takes it with no write.
    #[cold]
    #[inline(never)]
    fn insert_empty(&mut self) -> std::io::Result<()> {
        if self.bad || !self.file_buffer() || self.held.len() < NCBI_BUFSIZ - 1 {
            return Ok(());
        }
        let Some(before) = self.model() else {
            return Ok(());
        };
        let mut buffer = before;
        buffer.sputn(0, &[]);
        self.buffer = Some(buffer);
        let object = self
            .site
            .object()
            .then(|| self.object_start.unwrap_or((before, self.inserted)));
        let write = self.write_here(false, object);
        self.write_file(write, &[], &[], false)?;
        self.update_room();
        Ok(())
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
        self.buffer
            .is_some_and(|buffer| buffer.stream() == NcbiStdio::File)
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
        let kept = buffer.held();
        self.buffer = Some(buffer);
        if kept == before.held() + buf.len() {
            // NCBI's buffer takes it (a terminal's insertion without a newline).
            self.held.extend_from_slice(buf);
            self.update_room();
            return Ok(());
        }
        // NCBI's buffer writes all that it held, then the insertion's first bytes.
        let object = self
            .site
            .object()
            .then(|| self.object_start.unwrap_or((before, start)));
        let write = self.write_here(false, object);
        let written = buf.len() - kept;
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
        match self.buffer.as_ref().map(NcbiBuffer::stream) {
            Some(NcbiStdio::Cout {
                block,
                lines: false,
            }) if write.object.is_some() => Some(block),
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

    /// The insertions `report[from..at]` for each end `(at, put)` of `cuts` (an insertion's, or
    /// a `put`'s after a byte that is a `put`) and `report[last..to]`
    /// (`ReportWrite::insert_cut_run`), each as `insert` or `put` makes it: NCBI's buffer is
    /// followed across the run (skipping cuts that stay within `NcbiBuffer::room`), and the bytes
    /// are copied or written only where NCBI's buffer writes and once for the tail.
    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        let Some(mut buffer) = self.model().filter(|_| !self.bad) else {
            let mut at = from;
            for (cut_end, put) in cuts.chain([(to, false)]) {
                let end = cut_end.max(at);
                if put && end == at + 1 {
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
        let mut cuts = cuts;
        let mut tail = false;
        while !tail {
            // NCBI's buffer takes each insertion of fewer bytes than its room with no write, and
            // its room is then that many bytes less (`Core::insert`; a `put` too, `Core::put`):
            // when the whole remainder fits inside `room`, no cut in it can trigger a write;
            // otherwise take every insertion that ends before `at` and the room in one step.
            let room = buffer.room();
            if to - at < room {
                buffer.set_held(buffer.held() + (to - at));
                break;
            }
            if room > 0 {
                if let Some(end) = cuts.take_ends_before(at + room) {
                    let end = end.max(at);
                    buffer.set_held(buffer.held() + (end - at));
                    at = end;
                }
            }
            let cut = cuts.next();
            tail = cut.is_none();
            let (cut_end, put_end) = cut.unwrap_or((to, false));
            let end = cut_end.max(at);
            let n = end - at;
            // An empty insertion (two cuts at one offset, `CutBuffer::insertion` of no byte) is
            // written by the `-out` file's full buffer alone (`insert_empty`); the run's tail
            // after its last cut is no insertion when it is empty.
            if n == 0
                && (tail
                    || put_end
                    || buffer.stream() != NcbiStdio::File
                    || buffer.held() < NCBI_BUFSIZ - 1)
            {
                continue;
            }
            let before = buffer;
            let put = put_end && n == 1;
            if put {
                buffer.sputc(&report[..end]);
            } else {
                buffer.sputn(n, &report[..end]);
            }
            let kept = buffer.held();
            if kept != before.held() + n {
                let written = n - kept;
                let write_end = at + written;
                let seg_start = start + (at - from) as u64;
                self.inserted = start + (end - from) as u64;
                self.buffer = Some(buffer);
                let object = self
                    .site
                    .object()
                    .then(|| self.object_start.unwrap_or((before, seg_start)));
                let write = self.write_here(false, object);
                // The run's bytes since the last write are held by NCBI's buffer, not in `held`.
                let made = if self.file_buffer() {
                    self.write_file(write, &report[chunk_start..at], &report[at..write_end], put)
                } else {
                    let fill = (at - chunk_start) + fill_of(before, written);
                    self.write_through(write, fill, &report[chunk_start..write_end])
                };
                if self.bad {
                    made?;
                    self.update_room();
                    return Ok(());
                }
                chunk_start = write_end;
            }
            at = end;
        }
        self.inserted = start + (to - from) as u64;
        self.buffer = Some(buffer);
        if chunk_start < to {
            self.held.extend_from_slice(&report[chunk_start..to]);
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
            write_device_gathered(&mut **device, landed, held, extra)
        } else {
            write_device2(&mut **device, landed, held, extra)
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
        if let Some(buffer) = &mut self.buffer {
            buffer.flush();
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
        if buffer.stream() == NcbiStdio::File {
            // Bytes that fit are copied into the buffer, which the flush writes (one write);
            // others reach its end and are written with it (`write_file`).
            let fits = self.held.len() + bytes.len() < NCBI_BUFSIZ - 1;
            let written = if fits {
                self.held.extend_from_slice(bytes);
                write_device2(&mut *self.device, &mut landed, &self.held, &[])
            } else {
                write_device_gathered(&mut *self.device, &mut landed, &self.held, bytes)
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
                write_device(&mut *self.device, &mut landed, part)
                    .and_then(|()| self.device.flush())
                    .is_ok()
            })
    }

    /// NCBI's end of an object whose write failed at the device (`undecided`), from NCBI's pieces
    /// of it (`pieces`: the writes of its object stream's buffer, `object`: its bytes). The first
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
    fn resolve_object(&mut self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        let Some(start) = self.undecided.take() else {
            return Ok(());
        };
        if self.site == Site::SerialThrow {
            return self.swallow_thrown_flush(start, pieces, object);
        }
        let failed = if start.bad {
            pieces
                .first()
                .map(|piece| (0, start.position + piece.size as u64))
        } else {
            failed_piece(
                start.buffer,
                start.position,
                pieces.iter().map(|piece| piece.size),
                self.landed,
            )
        };
        let Some((k, end)) = failed else {
            return self.post(&cannot_close_post(self.program));
        };
        let piece = &pieces[k];
        let from = ((end - start.position) as usize - piece.size).min(object.len());
        let to = (from + piece.size + piece.leave).min(object.len());
        let rewritten = self.close_rewrite(&object[from..to]);
        if !self.throws {
            if rewritten {
                return Ok(());
            }
            let tag = post_tag(self.program);
            return self.post(&format!(
                "Error: (802.5) {tag}CObjectOStream: error at byte {}: stack is empty: write \
                 fault\n",
                to - from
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
    /// `pieces`: its one write of the object stream's buffer, `object`: its bytes), whose failure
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
        pieces: &[BufferPiece],
        object: &[u8],
    ) -> std::io::Result<()> {
        let kept = if start.bad {
            self.close_rewrite(object);
            Vec::new()
        } else {
            let sizes = pieces.iter().map(|piece| piece.size);
            match failed_piece(start.buffer, start.position, sizes, self.landed) {
                Some(_) => object.to_vec(),
                None => Vec::new(),
            }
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

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:318-324
    /// `~CBlastFormat` and the application's `CATCH_ALL`: the stream no longer throws and
    /// writes what it holds (a failure unreported); the run's end is NCBI's for the failure, or
    /// `result`.
    fn finish(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        // A tabular report's bytes reach the device while its `CBlastTabularInfo` lives: the
        // destructor of each query's, and of the epilog's, flushes (the writers' `ncbi_flush`),
        // so a report that ended holds nothing here and `~CBlastFormat`'s flush is NCBI's next.
        // Bytes still held are those of the one that the run's error unwinds through: its
        // destructor's flush, while the stream throws, is where they fail.
        if self.site == Site::Tabular && !self.held.is_empty() {
            let _ = self.flush();
        }
        self.throws = false;
        let _ = self.flush();
        match self.failure.take() {
            None => result,
            Some(Failure::Thrown { posts }) => Err(crate::cli::NativeError {
                exit: 6,
                message: [posts.as_bytes(), b"BLAST failed to write output\n"].concat(),
            }
            .into()),
            Some(Failure::Terminate) => Err(crate::cli::NativeError {
                exit: -6,
                message: TERMINATE_TEXT.as_bytes().to_vec(),
            }
            .into()),
        }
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

/// No NCBI counterpart: the device of a run's `-out` file `file` (`ReportStream::of_cli`, and
/// blast_formatter's `-out`): the file itself. Tests build this function with a seam
/// (`OUT_FILE_DEVICE`); a build without tests has none, so the file is the device as before.
#[cfg(not(test))]
pub(crate) fn out_file_device(
    file: impl std::io::Write + Send + 'static,
) -> Box<dyn std::io::Write + Send> {
    Box::new(file)
}

/// No NCBI counterpart (test plumbing): `out_file_device` of a test build, which gives the device
/// that this thread put in `OUT_FILE_DEVICE` (once) in place of the file, so that a test sees each
/// write call that a whole command line's run makes to its `-out` file (`WriteSizes`).
#[cfg(test)]
pub(crate) fn out_file_device(
    file: impl std::io::Write + Send + 'static,
) -> Box<dyn std::io::Write + Send> {
    OUT_FILE_DEVICE
        .with(|device| device.borrow_mut().take())
        .unwrap_or_else(|| Box::new(file))
}

#[cfg(test)]
thread_local! {
    /// No NCBI counterpart (test plumbing): the device that the next `-out` file of this thread's
    /// run writes to (`out_file_device`).
    pub(crate) static OUT_FILE_DEVICE: std::cell::RefCell<Option<Box<dyn std::io::Write + Send>>> =
        const { std::cell::RefCell::new(None) };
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
            device,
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
        })))
    }

    /// The command line's report stream of `program` (the application's name in NCBI's posts)
    /// for the report of `-outfmt` `outfmt` (`Site::of_format`): the `-out` file `out_file`
    /// (NCBI's file buffer, `NcbiStdio::File`: 8,190 bytes held, the 8,191st written with them)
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
            Some(file) => Self::file(out_file_device(file), program, Site::of_format(number)),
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

    /// The `-out` file `inner`, its report starting in `site`.
    pub fn file(inner: Box<dyn std::io::Write + Send>, program: &'static str, site: Site) -> Self {
        Self::new(
            inner,
            Some(NcbiBuffer::new(NcbiStdio::File)),
            false,
            program,
            site,
        )
    }

    /// A report kept in memory (`inner`, TBLASTN's Web ABI v1): each insertion is written at once
    /// (no stream of NCBI's to model).
    pub fn memory(inner: Box<dyn std::io::Write + Send>, program: &'static str) -> Self {
        Self::new(inner, None, false, program, Site::Report)
    }

    #[cfg(test)]
    pub(crate) fn for_stdio_test(inner: Box<dyn std::io::Write + Send>, stdio: NcbiStdio) -> Self {
        Self::new(
            inner,
            Some(NcbiBuffer::new(stdio)),
            false,
            "blastn",
            Site::Report,
        )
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
    /// buffer (`NcbiStdio::File`). It has no exception mask: a failed write sets `badbit`, later
    /// insertions are dropped and the run goes on; a write that meets a closed pipe returns its
    /// error from that insertion, flush or tie (`ends_like_sigpipe`), where NCBI's process ends.
    /// NCBI's writes are made as the searches' are, each where NCBI makes it (`Core::emit`).
    pub(crate) fn tool_file(device: Box<dyn std::io::Write + Send>, program: &'static str) -> Self {
        let stream = Self::new(
            device,
            Some(NcbiBuffer::new(NcbiStdio::File)),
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
    /// (NCBI's file buffer) or, with `None`, the command line's standard output (`cout`), the
    /// stream of an `eOutputFile` argument (no exception mask, `AsOutputFile`) that each archive
    /// object's formatter sets to throw while it lives (`begin_formatter`, `finish`), as the
    /// search programs' formatter does. Its own posts (`Core::post`: 802.4) go to `posts`, which
    /// the caller writes where its diagnostics go; `untied_posts`: they go to the file of
    /// `-logfile`, so that none flushes standard output (`Core::tied_posts`). NCBI's blast_formatter
    /// ignores SIGPIPE (the connection library's start, ncbi_socket.c:865-873): a write to a pipe
    /// whose reader closed it is a failed write like the others (NCBI BLAST+ 2.17.0: a closed
    /// standard output aborts as `/dev/full` does, line RG item T8b, probe `bf.*.closed`).
    pub(crate) fn formatter_output(
        file: Option<Box<dyn std::io::Write + Send>>,
        posts: Box<dyn std::io::Write + Send>,
        untied_posts: bool,
    ) -> Self {
        let standard_output = file.is_none();
        let (device, stdio) = match file {
            Some(file) => (file, NcbiStdio::File),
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
            cerr.0.store(true, std::sync::atomic::Ordering::Relaxed);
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
    /// as the stream closes, standard output's at the exit. `Err` where a write met a closed pipe
    /// (`ends_like_sigpipe`): NCBI's process ended at that write.
    pub(crate) fn finish_tool(&self) -> std::io::Result<()> {
        let mut core = lock(&self.0);
        core.sync()?;
        if core.bad {
            return Ok(());
        }
        core.flush_buffer(Tie::No)?;
        core.sync()
    }

    /// The end of a tool's stream where the run ended at a write elsewhere that met a closed pipe
    /// (a post to the file of `-logfile`, `ncbi_app::Diag::closed`), which ends NCBI's process by
    /// SIGPIPE: NCBI's writes so far are made, and what NCBI's buffer holds is dropped, as the
    /// ended process loses it (the stream's drop writes nothing more).
    pub(crate) fn end_at_closed_pipe(&self) {
        // NCBI's writes so far were made where NCBI made them (`Core::emit`).
        lock(&self.0).held.clear();
    }

    /// The handle by which a formatter that writes into the stream declares NCBI's regions and
    /// flushes (`NcbiOstream::report`, `ReportWrite`).
    pub fn handle(&self) -> ReportHandle {
        ReportHandle(self.0.clone())
    }

    /// `~CBlastFormat` and the application's `CATCH_ALL`, after the run's `result`: the stream
    /// stops throwing and writes what it holds, unchecked; a failure of the stream while the
    /// formatter lived ends the run as NCBI's does (`Site`: the region's posts and "BLAST failed
    /// to write output", exit 6, or `std::terminate`'s text and an abort, `NativeError` of exit
    /// -6), whatever `result` is (the failure's error, `ReportWriteFailure`, or what the run made
    /// of it); otherwise `result`.
    pub fn finish(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        lock(&self.0).finish(result)
    }

    /// Whether a write of the stream's device failed (`badbit`) among NCBI's writes so far.
    pub fn failed(&self) -> bool {
        let mut core = lock(&self.0);
        let _ = core.sync();
        core.bad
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

    #[inline]
    fn insertion(&self, buf: &[u8]) -> std::io::Result<()> {
        lock(&self.0).insertion(buf)
    }

    #[inline]
    fn put(&self, byte: u8) -> std::io::Result<()> {
        lock(&self.0).put(&[byte])
    }

    fn flush(&self) -> std::io::Result<()> {
        lock(&self.0).flush()
    }

    fn resolve_object(&self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        lock(&self.0).resolve_object(pieces, object)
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
    pub(crate) fn resolve(&self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        self.resolve_object(pieces, object)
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
    /// (`pieces`, the writes of its object stream's buffer; `object`, its bytes from the start of
    /// its region), which decide NCBI's end (`Core::resolve_object`; an error: the run stops, or the
    /// region where the failure is caught).
    fn resolve_object(&mut self, _pieces: &[BufferPiece], _object: &[u8]) -> std::io::Result<()> {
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

    /// Returns `true` when `try_with_inserter` locks a `ReportStream` directly (enabling
    /// `StreamInserter::push_within_room`). `CutBuffer` and generic writers return `false`, letting
    /// callers keep their monomorphized fast path without going through a `dyn FnMut` closure.
    #[inline(always)]
    fn has_direct_stream(&self) -> bool {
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

    /// The insertions `report[from..at]` for each end `(at, _)` of `cuts`, then `report[..to]`
    /// from the last end: one region's run of NCBI's insertions (ends of insertions and `put`s,
    /// in increasing order, none past `to`), each one write of the stream (`CutCursor::write`).
    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        let mut at = from;
        for end in cuts.map(|(end, _)| end).chain([to]) {
            let end = end.max(at);
            if end > at {
                self.write_all(&report[at..end])?;
            }
            at = end;
        }
        Ok(())
    }

    /// NCBI's insertion whose bytes were written since the last one (`std::io::Write`: a string
    /// or a number that LOSAT formats in any number of writes) ends here: the next write starts
    /// another. Nothing where no byte was written since (no insertion). A writer that takes each
    /// write as one insertion (the report stream itself) or none (a buffer) does nothing.
    #[inline]
    fn end_insertion(&mut self) -> std::io::Result<()> {
        Ok(())
    }

    /// One insertion of NCBI's (`operator<<` of a string or a number, `sputn`) of `bytes` alone,
    /// after the insertion being made, which it ends. An empty `bytes` is NCBI's insertion of an
    /// empty string (`sputn` of no byte, which the `-out` file's buffer writes when full).
    #[inline]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.end_insertion()?;
        self.write_all(bytes)?;
        self.end_insertion()
    }

    /// NCBI's `put` of `byte` (`operator<<` of a `char`, the line feed of `endl`; `sputc`), after
    /// the insertion being made, which it ends.
    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        self.end_insertion()?;
        self.write_all(&[byte])
    }

    /// `AddSpace(out, count)` (align_format_util.cpp:932-937): `count` insertions of one space
    /// each, after the insertion being made, which it ends.
    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        self.end_insertion()?;
        for _ in 0..count {
            self.insertion(b" ")?;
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

    /// Appends one NCBI insertion built directly into a `Vec<u8>` buffer (`f`), avoiding an
    /// intermediate copy when `max_bytes` fits in `Core::room` or when targeting a `CutBuffer`.
    /// Falls back to building into `scratch` and calling `insert` at write boundaries or on a
    /// generic `ReportWrite`.
    #[inline]
    pub fn insert_built(
        &mut self,
        max_bytes: Option<usize>,
        scratch: &mut Vec<u8>,
        f: impl FnOnce(&mut Vec<u8>) -> std::io::Result<()>,
    ) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => {
                if let Some(max_bytes) = max_bytes {
                    if max_bytes < core.room {
                        let before = core.held.len();
                        core.held.reserve(max_bytes);
                        let res = f(&mut core.held);
                        let n = core.held.len() - before;
                        if res.is_err() {
                            core.held.truncate(before);
                            return res;
                        }
                        debug_assert!(n <= max_bytes);
                        core.room -= n;
                        core.inserted += n as u64;
                        return Ok(());
                    }
                }
                scratch.clear();
                f(scratch)?;
                core.insertion(scratch)
            }
            InserterTarget::CutBuffer(cb) => {
                cb.end_open();
                let before = cb.bytes.len();
                let res = f(&mut cb.bytes);
                if res.is_err() {
                    cb.bytes.truncate(before);
                    return res;
                }
                CutBuffer::end_insertion(cb);
                Ok(())
            }
            InserterTarget::Writer(writer) => {
                scratch.clear();
                f(scratch)?;
                writer.insertion(scratch)
            }
        }
    }

    /// One insertion of NCBI's (`sputn`).
    #[inline]
    pub fn insert(&mut self, buf: &[u8]) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => core.insertion(buf),
            InserterTarget::CutBuffer(cb) => ReportWrite::insertion(&mut **cb, buf),
            InserterTarget::Writer(writer) => writer.insertion(buf),
        }
    }

    /// One `put` of a byte (`sputc`).
    #[inline]
    pub fn put(&mut self, byte: u8) -> std::io::Result<()> {
        match &mut self.0 {
            InserterTarget::Core(core) => core.put(&[byte]),
            InserterTarget::CutBuffer(cb) => ReportWrite::put(&mut **cb, byte),
            InserterTarget::Writer(writer) => writer.put(byte),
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

    #[inline]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        lock(&self.0).insertion(bytes)
    }

    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        lock(&self.0).put(&[byte])
    }

    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        let mut core = lock(&self.0);
        (0..count).try_for_each(|_| core.insert(b" "))
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        lock(&self.0).insert_cut_run(report, from, cuts, to)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        lock(&self.0).flush()
    }

    fn resolve_object(&mut self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        lock(&self.0).resolve_object(pieces, object)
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

    #[inline(always)]
    fn has_direct_stream(&self) -> bool {
        true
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

    #[inline]
    fn end_insertion(&mut self) -> std::io::Result<()> {
        (**self).end_insertion()
    }

    #[inline]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        (**self).insertion(bytes)
    }

    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        (**self).put(byte)
    }

    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        (**self).spaces(count)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        (**self).ncbi_flush()
    }

    fn resolve_object(&mut self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        (**self).resolve_object(pieces, object)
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

    #[inline(always)]
    fn has_direct_stream(&self) -> bool {
        (**self).has_direct_stream()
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
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        (**self).insert_cut_run(report, from, cuts, to)
    }
}

/// LOSAT's hold before the report's stream for the writers that format a report a part at a time
/// (the pairwise reports and their prolog), which state NCBI's insertions (`operator<<`): the bytes
/// written to it (`std::io::Write`, any number of writes) are the insertion being made, which
/// `ReportWrite::end_insertion` ends (and `insertion`, `put`, `spaces`, NCBI's regions, flushes and
/// `badbit`s, LOSAT's own flushes and its drop, each of which ends it first); each insertion is one
/// insertion of the stream behind it. The insertions are the writers' and depend on nothing else:
/// the parallel writer's buffer (`CutBuffer`) ends its insertions at the same calls, so its replay
/// (`CutCursor::write`) inserts what the serial writer inserts, at any number of threads.
pub struct Insertions<W: ReportWrite> {
    inner: W,
    open: Vec<u8>,
}

impl<W: ReportWrite> Insertions<W> {
    /// The hold before `inner`, with no insertion open.
    pub fn new(inner: W) -> Self {
        Insertions {
            inner,
            open: Vec::new(),
        }
    }

    /// Inserts the open insertion into the stream. An insertion that fails was made: its bytes are
    /// no longer held (the stream decides what follows its failure).
    fn insert_open(&mut self) -> std::io::Result<()> {
        if self.open.is_empty() {
            return Ok(());
        }
        let inserted = self.inner.insertion(&self.open);
        self.open.clear();
        inserted
    }
}

impl<W: ReportWrite> std::io::Write for Insertions<W> {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.open.extend_from_slice(buf);
        Ok(buf.len())
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        self.open.extend_from_slice(buf);
        Ok(())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.flush()
    }
}

impl<W: ReportWrite> ReportWrite for Insertions<W> {
    fn site(&mut self, site: Site) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.site(site)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.ncbi_flush()
    }

    fn resolve_object(&mut self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        self.inner.resolve_object(pieces, object)
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.badbit()
    }

    #[inline]
    fn end_insertion(&mut self) -> std::io::Result<()> {
        self.insert_open()
    }

    #[inline]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.insertion(bytes)
    }

    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.put(byte)
    }

    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.spaces(count)
    }

    fn ncbi_room(&self) -> usize {
        if self.open.is_empty() {
            self.inner.ncbi_room()
        } else {
            0
        }
    }

    fn tied_to_posts(&self) -> bool {
        self.inner.tied_to_posts()
    }

    #[inline(always)]
    fn has_direct_stream(&self) -> bool {
        self.inner.has_direct_stream()
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        self.insert_open()?;
        self.inner.try_with_inserter(f)
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        self.insert_open()?;
        self.inner.insert_cut_run(report, from, cuts, to)
    }
}

impl<W: ReportWrite> Drop for Insertions<W> {
    fn drop(&mut self) {
        let _ = self.insert_open();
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
///
/// The ends of the insertions and `put`s, one an insertion of NCBI's (34 to 36 bytes of BLASTN's
/// alignments, 2 of a description row), are a stream of bytes (`ends`): each end's distance from
/// the cut before, of any kind, in one byte up to 63 (`push_end`), read in order (`CutRun`). The
/// regions and flushes, a few a query, are apart (`others`), with where they come in the stream.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cuts {
    /// The ends of the insertions and `put`s (`push_end`).
    ends: Vec<u8>,
    /// The regions and flushes, in order: where each run of insertions ends
    /// (`CutCursor::write_until`), found with no pass over the insertions' ends.
    others: Vec<OtherCut>,
    /// The last cut's offset (0 for none): the base of the next end's distance.
    last: usize,
}

/// A region or a flush of `Cuts` (`Cut::Site`, `Cut::Flush`) after the ends of `Cuts::ends`
/// before `ends` (a byte of the stream) and before those after it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct OtherCut {
    ends: usize,
    at: usize,
    cut: Cut,
}

/// Where a cursor's `CutCursor::write_until` stops: after the cuts pushed before `Cuts::mark`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct CutMark {
    ends: usize,
    others: usize,
}

impl CutMark {
    /// After every cut.
    pub const END: CutMark = CutMark {
        ends: usize::MAX,
        others: usize::MAX,
    };
}

/// An end at `distance` bytes after the cut before, a `put`'s or an insertion's: the distance's
/// low 6 bits and `put` in a byte (its high bit set where more bytes follow), the rest in bytes of
/// 7 bits, low first, each with its high bit set but the last (LEB128). An end within 63 bytes
/// of the cut before, most of them, is pushed in place (`Cuts::push`).
#[inline(never)]
fn push_end(ends: &mut Vec<u8>, distance: usize, put: bool) {
    let first = u8::from(put) | ((distance & 0x3F) as u8) << 1;
    let mut rest = distance >> 6;
    if rest == 0 {
        ends.push(first);
        return;
    }
    ends.push(first | 0x80);
    while rest >= 0x80 {
        ends.push(rest as u8 | 0x80);
        rest >>= 7;
    }
    ends.push(rest as u8);
}

impl Cuts {
    /// `cut` at `at`, after the cuts so far.
    #[inline]
    pub fn push(&mut self, at: usize, cut: Cut) {
        debug_assert!(self.last <= at);
        let put = match cut {
            Cut::Insertion => false,
            Cut::Put => true,
            Cut::Site(_) | Cut::Flush => return self.push_other(at, cut),
        };
        let distance = at - self.last;
        if distance < 0x40 {
            self.ends.push(u8::from(put) | (distance as u8) << 1);
        } else {
            push_end(&mut self.ends, distance, put);
        }
        self.last = at;
    }

    /// A region or a flush at `at` (`Cuts::push`), after the ends so far.
    #[inline(never)]
    fn push_other(&mut self, at: usize, cut: Cut) {
        self.others.push(OtherCut {
            ends: self.ends.len(),
            at,
            cut,
        });
        self.last = at;
    }

    /// Room for about `additional` more cuts (one allocation for a document's cuts): a byte an
    /// end within 63 bytes of the cut before.
    pub fn reserve(&mut self, additional: usize) {
        self.ends.reserve(additional);
    }

    /// The cuts of `other`, after these.
    pub fn extend(&mut self, other: Cuts) {
        if self.ends.is_empty() && self.others.is_empty() {
            *self = other;
            return;
        }
        let mut ends = CutRun {
            ends: &other.ends,
            at: 0,
        };
        // The ends before `other`'s first region or flush are after its start (offset 0): the
        // first of them is after the last of these.
        let first_end = other
            .others
            .first()
            .is_none_or(|first| first.ends > 0)
            .then(|| ends.next())
            .flatten();
        let first = (first_end.map(|(at, _)| at).into_iter())
            .chain(other.others.first().map(|cut| cut.at))
            .min();
        debug_assert!(first.is_none_or(|first| self.last <= first));
        if let Some((at, put)) = first_end {
            push_end(&mut self.ends, at - self.last, put);
        }
        let offset = self.ends.len();
        let skipped = other.ends.len() - ends.ends.len();
        self.ends.extend_from_slice(ends.ends);
        self.others.extend(other.others.iter().map(|&cut| OtherCut {
            ends: cut.ends - skipped + offset,
            ..cut
        }));
        if !(other.ends.is_empty() && other.others.is_empty()) {
            self.last = other.last;
        }
    }

    /// The last cut's offset (0 for none).
    #[inline]
    fn last_at(&self) -> usize {
        self.last
    }

    /// No cut.
    fn clear(&mut self) {
        self.ends.clear();
        self.others.clear();
        self.last = 0;
    }

    /// Where a cursor's `write_until` stops after the cuts pushed so far.
    pub fn mark(&self) -> CutMark {
        CutMark {
            ends: self.ends.len(),
            others: self.others.len(),
        }
    }

    /// The cuts, in order (tests).
    #[cfg(test)]
    pub(crate) fn cuts(&self) -> Vec<(usize, Cut)> {
        let end = |(at, put): (usize, bool)| (at, if put { Cut::Put } else { Cut::Insertion });
        let mut cuts = Vec::new();
        let mut run = CutRun {
            ends: &self.ends,
            at: 0,
        };
        for other in &self.others {
            while self.ends.len() - run.ends.len() < other.ends {
                cuts.extend(run.next().map(end));
            }
            cuts.push((other.at, other.cut));
            run.at = other.at;
        }
        cuts.extend(run.map(end));
        cuts
    }

    /// The ends of the insertions and `put`s, in order (tests of the writers' units).
    #[cfg(test)]
    pub(crate) fn ends(&self) -> Vec<usize> {
        self.cuts()
            .into_iter()
            .filter(|(_, cut)| matches!(cut, Cut::Insertion | Cut::Put))
            .map(|(at, _)| at)
            .collect()
    }

    /// A cursor that writes the buffer from its start.
    pub fn cursor(&self) -> CutCursor<'_> {
        CutCursor {
            cuts: self,
            ends: 0,
            base: 0,
            other: 0,
            region: (0, Site::Report),
            skipping: false,
            caught: false,
        }
    }
}

/// A run of the ends of `Cuts` (`Cuts::ends`), read in order: each end's offset and whether it
/// is a `put`'s (`ReportWrite::insert_cut_run`).
#[derive(Clone, Copy, Debug)]
pub struct CutRun<'c> {
    ends: &'c [u8],
    /// The offset of the cut before the run's next end.
    at: usize,
}

impl CutRun<'_> {
    /// Takes the ends before `limit` (the ends are in increasing order); returns the last taken.
    /// The one-byte ends (`push_end`), most of a run's, are taken in steps of the next eight
    /// bytes: a step takes those before the step's first longer end (all eight where there is
    /// none), their distances summed in a word, where the last of them is before `limit`, then
    /// that longer end as `next` reads it. The ends of a step whose last one-byte end is not
    /// before `limit`, and those of the run's last seven bytes, are taken one by one.
    #[inline]
    pub fn take_ends_before(&mut self, limit: usize) -> Option<usize> {
        let mut taken = None;
        while let Some(eight) = self.ends.first_chunk::<8>() {
            let word = u64::from_le_bytes(*eight);
            // The bytes before the first with its high bit set (a longer end's first byte).
            let high = word & 0x8080_8080_8080_8080;
            let ones = (high.trailing_zeros() / 8) as usize;
            let before_high = ((high & high.wrapping_neg()) >> 7).wrapping_sub(1);
            // Each of their distances (a byte's bits 1-6) in the low bits of its byte, then
            // summed in pairs (16-bit lanes of at most 126) and the four lanes in the top lane
            // (at most 504).
            let distances = word >> 1 & 0x3F3F_3F3F_3F3F_3F3F & before_high;
            let pairs =
                (distances & 0x00FF_00FF_00FF_00FF) + (distances >> 8 & 0x00FF_00FF_00FF_00FF);
            let end = self.at + (pairs.wrapping_mul(0x0001_0001_0001_0001) >> 48) as usize;
            if end >= limit {
                break;
            }
            if ones > 0 {
                self.ends = &self.ends[ones..];
                self.at = end;
                taken = Some(end);
            }
            if high != 0 {
                let mut ahead = *self;
                match ahead.next() {
                    Some((end, _)) if end < limit => {
                        *self = ahead;
                        taken = Some(end);
                    }
                    _ => return taken,
                }
            }
        }
        while let Some((&first, ends)) = self.ends.split_first() {
            // An end in one byte (`push_end`), most of them, is read in place.
            if first & 0x80 == 0 {
                let end = self.at + usize::from(first >> 1);
                if end >= limit {
                    break;
                }
                self.ends = ends;
                self.at = end;
                taken = Some(end);
                continue;
            }
            let mut ahead = *self;
            match ahead.next() {
                Some((end, _)) if end < limit => {
                    *self = ahead;
                    taken = Some(end);
                }
                _ => break,
            }
        }
        taken
    }

    /// The bytes of an end's distance after its first (`push_end`).
    #[cold]
    fn rest(&mut self) -> usize {
        let mut rest = 0;
        let mut shift = 0;
        while let Some((&byte, ends)) = self.ends.split_first() {
            self.ends = ends;
            rest |= usize::from(byte & 0x7F) << shift;
            if byte & 0x80 == 0 {
                break;
            }
            shift += 7;
        }
        rest
    }
}

impl Iterator for CutRun<'_> {
    type Item = (usize, bool);

    /// The next end's offset, and whether it is a `put`'s.
    #[inline]
    fn next(&mut self) -> Option<(usize, bool)> {
        let (&first, ends) = self.ends.split_first()?;
        self.ends = ends;
        let mut distance = usize::from(first >> 1 & 0x3F);
        if first & 0x80 != 0 {
            distance |= self.rest() << 6;
        }
        self.at += distance;
        Some((self.at, first & 1 != 0))
    }
}

/// A part of the report formatted into a buffer (`bytes`) away from the stream (on a pool's
/// thread), with NCBI's regions and flushes made there (`cuts`), to be written with them
/// (`CutCursor::write`).
#[derive(Default, Debug)]
pub struct CutBuffer {
    /// The part's bytes.
    pub bytes: Vec<u8>,
    /// The part's regions and flushes.
    pub cuts: Cuts,
}

impl std::io::Write for CutBuffer {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.bytes.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        self.bytes.extend_from_slice(buf);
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

    #[inline]
    fn end_insertion(&mut self) -> std::io::Result<()> {
        self.end_open();
        Ok(())
    }

    /// Inlined where it is made (a tabular row's 24 insertions, each part of `insert_each`): out of
    /// line, its call and its saved registers were about a third of an insertion's instructions.
    #[inline(always)]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.end_open();
        CutBuffer::insertion(self, bytes);
        Ok(())
    }

    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        CutBuffer::put(self, byte);
        Ok(())
    }

    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        self.end_open();
        self.cuts.reserve(count);
        for _ in 0..count {
            CutBuffer::insertion(self, b" ");
        }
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
        self.end_open();
        let mut inserter = StreamInserter(InserterTarget::CutBuffer(self));
        f(&mut inserter)?;
        Ok(true)
    }
}

impl CutBuffer {
    /// An insertion of NCBI's of `bytes` (`operator<<` of a string or a number): its end is cut.
    #[inline(always)]
    pub fn insertion(&mut self, bytes: &[u8]) {
        self.bytes.extend_from_slice(bytes);
        self.cuts.push(self.bytes.len(), Cut::Insertion);
    }

    /// The end of an insertion of NCBI's whose bytes were added to `bytes` since the last cut.
    #[inline]
    pub fn end_insertion(&mut self) {
        self.cuts.push(self.bytes.len(), Cut::Insertion);
    }

    /// The end of the insertion whose bytes were added to `bytes` since the last cut, if any
    /// (`ReportWrite::end_insertion`).
    #[inline]
    fn end_open(&mut self) {
        let last = self.cuts.last_at();
        if self.bytes.len() > last {
            self.cuts.push(self.bytes.len(), Cut::Insertion);
        }
    }

    /// NCBI's `put` of `byte` (`operator<<` of a `char`), after the insertion whose bytes were
    /// added since the last cut, which it ends.
    #[inline]
    pub fn put(&mut self, byte: u8) {
        self.end_open();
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
    #[inline]
    pub fn write_to(&mut self, writer: &mut dyn ReportWrite) -> std::io::Result<()> {
        let result = if self.cuts.others.is_empty() {
            if self.bytes.is_empty() && self.cuts.ends.is_empty() {
                Ok(())
            } else {
                writer.insert_cut_run(
                    &self.bytes,
                    0,
                    CutRun {
                        ends: &self.cuts.ends,
                        at: 0,
                    },
                    self.bytes.len(),
                )
            }
        } else {
            self.cuts
                .cursor()
                .write(writer, &self.bytes, 0, self.bytes.len())
        };
        self.bytes.clear();
        self.cuts.clear();
        result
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
    cuts: &'c Cuts,
    /// The next end to write (a byte of `Cuts::ends`), and the offset of the cut before it (the
    /// base of its distance, `CutRun`).
    ends: usize,
    base: usize,
    /// The first of `Cuts::others` not written.
    other: usize,
    /// Where the region being written starts, and its site.
    region: (usize, Site),
    /// The rest of the region was done where NCBI's pieces decided its end (`failed`), or where
    /// NCBI's formatter caught its failure.
    skipping: bool,
    /// A failure that NCBI's formatter catches ended a region in the part being written: the
    /// part's write returns it, after what follows the region (`write`).
    caught: bool,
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
        self.write_until(writer, report, from, to, CutMark::END)
    }

    /// `write` with the cuts before `until` alone: those after it, at `to`, come after what is
    /// written between (a text on standard error that the formatter made after them,
    /// `blastx::blast_xml::HeldOutput`).
    pub fn write_until(
        &mut self,
        writer: &mut dyn ReportWrite,
        report: &[u8],
        from: usize,
        to: usize,
        until: CutMark,
    ) -> std::io::Result<()> {
        let cuts = self.cuts;
        let ends_end = until.ends.min(cuts.ends.len());
        let others = &cuts.others[..until.others.min(cuts.others.len())];
        let mut at = from;
        loop {
            // The run of insertions up to the next region or flush (or `to`), in one call: the
            // ends before the next of the others (`Cuts::others`) at or before `to`; all of them
            // where the cut after the run is at or before `to`.
            let other = others.get(self.other).copied();
            let run_end = other.map_or(ends_end, |other| other.ends);
            let start = self.ends;
            let mut rest = CutRun {
                ends: &cuts.ends[start..run_end],
                at: self.base,
            };
            let whole = match other {
                Some(other) => other.at <= to,
                None => run_end == cuts.ends.len() && cuts.last <= to,
            };
            let base = if whole {
                rest.ends = &[];
                other.map_or(cuts.last, |other| other.at)
            } else {
                rest.take_ends_before(to.saturating_add(1))
                    .unwrap_or(self.base)
            };
            let next = run_end - rest.ends.len();
            let other = other.filter(|other| next == other.ends && other.at <= to);
            let stop = other.map_or(to, |other| other.at).max(at);
            if !self.skipping && (stop > at || next > start) {
                let run = CutRun {
                    ends: &cuts.ends[start..next],
                    at: self.base,
                };
                if let Err(error) = writer.insert_cut_run(report, at, run, stop) {
                    self.failed(writer, report, error)?;
                }
            }
            self.ends = next;
            self.base = base;
            at = stop;
            let Some(other) = other else {
                // The catch returns to the formatter after the part (BLAST XML's next query, or
                // what follows a held XML2 report: its next insertion into the bad stream throws).
                if std::mem::take(&mut self.caught) {
                    return Err(caught_failure());
                }
                return Ok(());
            };
            self.other += 1;
            let (cut_at, cut) = (other.at, other.cut);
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

    /// A failed write of the region being written. A report of outfmt 16 or 15 is inserted
    /// whole (`Site::Xml2Report`): where its write fails at the device, NCBI's pieces of the
    /// report (`out_buffer::xml_pieces`, `json_pieces`, from its bytes) decide NCBI's end
    /// (`ReportWrite::resolve_object`); where only its `Close` fails, the rest of the region
    /// (`Close`'s flush) is done.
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
            let end = self.cuts.others[self.other..]
                .iter()
                .find(|other| matches!(other.cut, Cut::Site(_)))
                .map_or(report.len(), |other| other.at);
            let object = &report[start.min(end)..end];
            writer.resolve_object(&report_pieces(site, object), object)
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
    out.put(b'\n')?;
    out.ncbi_flush()
}

/// A stream insertion (`operator<<`) in NCBI's report: one insertion (a string or a number) of
/// `bytes`, one write call, which the command line's report stream takes as one (`ReportStream`);
/// other writers just take the bytes. A string that LOSAT streams is `insert_streamed`.
pub fn insert(out: &mut (impl ReportWrite + ?Sized), bytes: &[u8]) -> std::io::Result<()> {
    out.insertion(bytes)
}

/// NCBI's insertions of `parts`, an `operator<<` chain: each part one insertion of its text
/// (`InsertionPart`: a string, or a number as NCBI's `num_put` formats it into its bytes first). A
/// part that shows no byte is no insertion (an empty string NCBI inserts is
/// `ReportWrite::insertion(b"")`).
pub fn insert_each(
    out: &mut (impl ReportWrite + ?Sized),
    parts: &[&dyn InsertionPart],
) -> std::io::Result<()> {
    out.end_insertion()?;
    for part in parts {
        match part.text() {
            PartText::Bytes(bytes) => {
                if !bytes.is_empty() {
                    out.insertion(bytes)?;
                }
            }
            // Formatted first, as `num_put` formats a number: one insertion (a negative
            // number's sign and digits too).
            PartText::Integer(magnitude, negative) => {
                let mut digits = [0u8; 21];
                out.insertion(crate::utils::decimal::decimal_digits(
                    magnitude,
                    negative,
                    &mut digits,
                ))?;
            }
            PartText::Shown(shown) => insert_shown(out, shown)?,
        }
    }
    Ok(())
}

/// One insertion of the bytes of `shown`'s `Display` (`PartText::Shown`), formatted first: one
/// insertion whatever the writes of its `Display`, none where it shows no byte.
fn insert_shown(
    out: &mut (impl ReportWrite + ?Sized),
    shown: &dyn std::fmt::Display,
) -> std::io::Result<()> {
    let mut text = [0u8; 64];
    let mut cursor = std::io::Cursor::new(&mut text[..]);
    if std::io::Write::write_fmt(&mut cursor, format_args!("{shown}")).is_ok() {
        let len = cursor.position() as usize;
        if len > 0 {
            out.insertion(&text[..len])?;
        }
    } else {
        let text = shown.to_string();
        if !text.is_empty() {
            out.insertion(text.as_bytes())?;
        }
    }
    Ok(())
}

/// A part of an `operator<<` chain of NCBI's (`insert_each`): its text as NCBI's stream inserts it.
pub trait InsertionPart {
    /// The part's text (`PartText`).
    fn text(&self) -> PartText<'_>;
}

/// The text of a part of `insert_each`'s chain (`InsertionPart::text`).
pub enum PartText<'a> {
    /// A string's bytes.
    Bytes(&'a [u8]),
    /// An integer: its magnitude and whether it is negative, which `insert_each` writes in decimal
    /// (`utils::decimal::decimal_digits`, the bytes of its `Display`) with no `core::fmt`.
    Integer(u64, bool),
    /// Any other value's `Display` (a `double` as LOSAT writes NCBI's), formatted first.
    Shown(&'a dyn std::fmt::Display),
}

impl InsertionPart for str {
    #[inline]
    fn text(&self) -> PartText<'_> {
        PartText::Bytes(self.as_bytes())
    }
}

impl InsertionPart for String {
    #[inline]
    fn text(&self) -> PartText<'_> {
        PartText::Bytes(self.as_bytes())
    }
}

impl InsertionPart for dyn std::fmt::Display + '_ {
    fn text(&self) -> PartText<'_> {
        PartText::Shown(self)
    }
}

impl<T: InsertionPart + ?Sized> InsertionPart for &T {
    #[inline]
    fn text(&self) -> PartText<'_> {
        (**self).text()
    }
}

macro_rules! integer_parts {
    ($($unsigned:ty),* ; $($signed:ty),*) => {
        $(impl InsertionPart for $unsigned {
            #[inline]
            fn text(&self) -> PartText<'_> {
                PartText::Integer(*self as u64, false)
            }
        })*
        $(impl InsertionPart for $signed {
            #[inline]
            fn text(&self) -> PartText<'_> {
                PartText::Integer(self.unsigned_abs() as u64, *self < 0)
            }
        })*
    };
}

integer_parts!(u8, u16, u32, u64, usize; i8, i16, i32, i64, isize);

/// One insertion of NCBI's of `len` bytes that LOSAT streams instead of holding (the organism
/// report, whose runs of about 4 GiB of spaces `tax_report` keeps as counts): `fill` gives the bytes to
/// the `Insertion`, which writes them in pieces that NCBI's buffers (`NcbiBuffer`) write as they
/// write the whole. Each piece is longer than a buffer (an output file's buffer writes it with
/// what it holds and keeps nothing; standard output's keeps `(held + n) % block`, which adds up
/// over the pieces as over the whole, `cli::NcbiBuffer::sputn`), and each but the last ends in `NCBI_BUFSIZ` bytes without a newline (so a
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
    /// piece ends only if more than `NCBI_BUFSIZ` bytes follow it, which is at least a block (a
    /// block never exceeds `NCBI_BUFSIZ`), so the last piece always takes the buffer's branch of
    /// an insertion longer than the room, as the whole insertion does; a final piece that exactly
    /// filled a block would differ from the whole.
    fn end_piece(&mut self) -> std::io::Result<()> {
        let n = self.piece.len() as u64;
        if n >= Self::PIECE as u64
            && self.since_newline >= NCBI_BUFSIZ as u64
            && self.left - n > NCBI_BUFSIZ as u64
        {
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
    direct: Option<ReportHandle>,
    /// A hold before the report stream (`before_report`), which takes the regions and flushes in
    /// order with its bytes.
    hold: Option<Box<dyn ReportWrite + 'a>>,
}

impl<'a> NcbiOstream<'a> {
    fn new(out: Box<dyn std::io::Write + 'a>) -> Self {
        NcbiOstream {
            out,
            report: None,
            direct: None,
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
        Ok(NcbiOstream {
            out,
            direct: report.clone(),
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
            direct: Some(report.clone()),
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
            direct: None,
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
            direct: None,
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
        match &self.direct {
            Some(report) => report.insert(buf),
            None => self.out.write_all(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match &self.direct {
            // LOSAT's flushes of the command line's stream hold (`ReportStream`'s).
            Some(_) => Ok(()),
            None => self.out.flush(),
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

    #[inline]
    fn end_insertion(&mut self) -> std::io::Result<()> {
        match &mut self.hold {
            Some(hold) => hold.end_insertion(),
            None => Ok(()),
        }
    }

    #[inline]
    fn insertion(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.insertion(bytes);
        }
        match &self.direct {
            Some(report) => report.insertion(bytes),
            None => self.out.write_all(bytes),
        }
    }

    #[inline]
    fn put(&mut self, byte: u8) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.put(byte);
        }
        match &self.direct {
            Some(report) => report.put(byte),
            None => self.out.write_all(&[byte]),
        }
    }

    fn spaces(&mut self, count: usize) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.spaces(count);
        }
        match &self.direct {
            Some(report) => {
                let mut core = lock(&report.0);
                (0..count).try_for_each(|_| core.insert(b" "))
            }
            None => {
                for _ in 0..count {
                    self.out.write_all(b" ")?;
                }
                Ok(())
            }
        }
    }

    fn ncbi_room(&self) -> usize {
        if let Some(hold) = &self.hold {
            return hold.ncbi_room();
        }
        match &self.direct {
            Some(report) => lock(&report.0).room,
            None => 0,
        }
    }

    #[inline(always)]
    fn has_direct_stream(&self) -> bool {
        if let Some(hold) = &self.hold {
            return hold.has_direct_stream();
        }
        self.direct.is_some()
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        if let Some(hold) = &mut self.hold {
            return hold.try_with_inserter(f);
        }
        match &self.direct {
            Some(report) => {
                let mut core = lock(&report.0);
                let mut inserter = StreamInserter(InserterTarget::Core(&mut core));
                f(&mut inserter)?;
                Ok(true)
            }
            None => Ok(false),
        }
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: CutRun<'_>,
        to: usize,
    ) -> std::io::Result<()> {
        if let Some(hold) = &mut self.hold {
            return hold.insert_cut_run(report, from, cuts, to);
        }
        match &self.direct {
            Some(stream) => lock(&stream.0).insert_cut_run(report, from, cuts, to),
            None => self.out.write_all(&report[from..to.max(from)]),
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

    fn resolve_object(&mut self, pieces: &[BufferPiece], object: &[u8]) -> std::io::Result<()> {
        match &self.report {
            Some(report) => report.resolve_object(pieces, object),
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
/// Writes `document`, the report of a side file of outfmt 13 or 14, to `file` as NCBI's
/// `CNcbiOfstream` (no exception mask; its file buffer, `NcbiStdio::File`) gets it from the buffer
/// of its object stream: `pieces` are that buffer's writes (`out_buffer::xml_pieces`,
/// `json_pieces`, each with the bytes it leaves in the buffer, its `m_BackLimit` but at the end),
/// each one insertion of the stream.
///
/// A piece whose write of the file fails is the buffer's "write fault" (`CIOException::eWrite`):
/// the stream's `Close` posts 802.5 at the buffer's position then (the bytes it had written and
/// those it held, the piece's and the back limit's) with an empty stack, and the exception ends
/// the run at `CATCH_ALL`, which swallows that code: exit status 0, no later report and no master
/// file (an error of exit status 0, its text posted here). Where only `Close`'s flush fails, its
/// chain of posts ends in the destructor's 802.4 and the run goes on. Without the command line's
/// run (a library call writes its side files without a stream of NCBI's) the document is one
/// write, and a failed write is the old error, `blast_xml2::framing::side_file_write_error`.
pub fn write_side_file(
    mut file: std::fs::File,
    document: &[u8],
    pieces: impl FnOnce() -> Vec<BufferPiece>,
) -> anyhow::Result<()> {
    // NCBI's writes of the report before the side file are made first.
    sync_report()?;
    let program = *lock(&RUN_PROGRAM);
    write_side_document(
        &mut file,
        document,
        pieces,
        crate::cli::is_command_line_run(),
        program,
    )
}

/// `write_side_file`'s writes of `document` to `file`: the command line's process
/// (`command_line`, `cli::is_command_line_run`) writes NCBI's pieces (`write_file_pieces`), for
/// the run's search (`program`, `ReportStream::of_cli`) and for blast_formatter's report alike;
/// a library call writes the document in one write.
fn write_side_document(
    file: &mut dyn std::io::Write,
    document: &[u8],
    pieces: impl FnOnce() -> Vec<BufferPiece>,
    command_line: bool,
    program: Option<&str>,
) -> anyhow::Result<()> {
    if !command_line {
        return file
            .write_all(document)
            .and_then(|()| file.flush())
            .map_err(|_| crate::report::blast_xml2::framing::side_file_write_error());
    }
    // Where the file fails, NCBI's pieces decide where NCBI's writes failed (`side_file_failure`).
    let pieces = pieces();
    let mut landed = 0u64;
    if write_file_pieces(file, &mut landed, document, &pieces)
        .and_then(|()| file.flush())
        .is_ok()
    {
        return Ok(());
    }
    match program {
        Some(program) => side_file_failure(program, landed, &pieces),
        // blast_formatter's stream (`formatter_output`) is not the search's: its failed side file
        // keeps the old error.
        None => Err(crate::report::blast_xml2::framing::side_file_write_error()),
    }
}

/// NCBI's writes of `document` to a file of its own (`write_side_file`): each of `pieces` is one
/// insertion into the file's buffer (`NcbiStdio::File`), which writes as the `-out` file's does
/// (`Core::write_file`: a piece that the buffer cannot keep, with what it holds 8,191 bytes or
/// more, is written with what the buffer holds in one gathered write); the bytes after the last
/// piece are one more insertion; `Close` writes what it holds at the end.
fn write_file_pieces(
    file: &mut dyn std::io::Write,
    landed: &mut u64,
    document: &[u8],
    pieces: &[BufferPiece],
) -> std::io::Result<()> {
    let mut buffer = NcbiBuffer::new(NcbiStdio::File);
    // `document[held..at]`: the bytes the buffer holds.
    let mut held = 0;
    let mut at = 0;
    let ends = pieces
        .iter()
        .scan(0, |end: &mut usize, piece| {
            *end = (*end + piece.size).min(document.len());
            Some(*end)
        })
        .chain(std::iter::once(document.len()));
    for end in ends {
        let n = end - at;
        if n == 0 {
            continue;
        }
        let before = buffer.held();
        buffer.sputn(n, &document[..end]);
        if buffer.held() != before + n {
            let written = n - buffer.held();
            write_device_gathered(
                file,
                landed,
                &document[held..at],
                &document[at..at + written],
            )?;
            held = at + written;
        }
        at = end;
    }
    write_device(file, landed, &document[held..])
}

/// NCBI's end where a side file's device took `landed` bytes of its document, whose object
/// stream's buffer inserts `pieces` into the file's buffer (`NcbiStdio::File`, `write_side_file`).
#[cold]
#[inline(never)]
fn side_file_failure(program: &str, landed: u64, pieces: &[BufferPiece]) -> anyhow::Result<()> {
    use std::io::Write;
    // A write of the file's buffer inside the object that passes the bytes the file took.
    let buffer = NcbiBuffer::new(NcbiStdio::File);
    let sizes = pieces.iter().map(|piece| piece.size);
    if let Some((k, end)) = failed_piece(buffer, 0, sizes, landed) {
        // The piece's bytes and those it left in the object stream's buffer (`EndOfWrite`'s
        // write leaves none).
        return Err(crate::cli::NativeError {
            exit: 0,
            message: write_fault_post(program, end as usize + pieces[k].leave),
        }
        .into());
    }
    let end: usize = pieces.iter().map(|piece| piece.size).sum();
    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:899-907 (`COStreamBuffer::Flush`)
    // NCBI's chain, written in LOSAT's words (`crate::wording::losat_bytes`: without the
    // exceptions' classes and codes, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12) by the
    // run's standard error (`CliStderr`, tied to the report).
    let mut stderr = CliStderr::process();
    let chain: Vec<u8> = close_failure_posts(program, end)
        .into_iter()
        .flatten()
        .collect();
    stderr.write_all(&chain)?;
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
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:373-402
/// The single post of a failed piece write of an object stream on a file (`CIOException::eWrite`).
fn write_fault_post(program: &str, position: usize) -> Vec<u8> {
    object_stream_error(program, position, "write fault").into_bytes()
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
/// (outfmt 11), saves it as one `code 2` message (`ArchiveHandle::write_post`).
pub(crate) fn post_strategy_error(
    diagnostics: &mut dyn std::io::Write,
    archive: StrategyArchive<'_>,
    text: &[u8],
) -> std::io::Result<()> {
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
///   ends the run silently with exit status 0 and writes the outfmt 11 error archive).
/// - Bytes remaining in the file buffer at the end of the request are flushed in `~CObjectOStream::Close`;
///   if that flush fails, `bad` is set, the 4-line `Close` failure chain is posted (as 4 `ERROR`
///   messages for outfmt 11), and the run continues.
///
/// `-export_search_strategy -` with the report in `-out` is this stream on NCBI's `cout`
/// (`StrategyStream::cout`): standard output's buffer (`NcbiStdio::cout`) and no exception mask
/// (`CBlastFormat` sets the mask of the `-out` stream only), and `cerr`'s tie, by which a post
/// makes `cout` write what it holds first.
pub struct StrategyStream {
    device: Box<dyn std::io::Write + Send>,
    bad: bool,
    program: &'static str,
    /// NCBI's buffer of the stream, which every request's `Close` flushes (standard output's is
    /// made by its first insertion and kept for the run).
    buffer: NcbiBuffer,
    /// The stream is `cout`, to which `cerr` is tied.
    tied: bool,
}

impl StrategyStream {
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:781-797
    /// Creates a strategy stream over `device` for `program` (`ArchiveRequest::application`).
    pub fn new(device: Box<dyn std::io::Write + Send>, program: &'static str) -> Self {
        Self {
            device,
            bad: false,
            program,
            buffer: NcbiBuffer::new(NcbiStdio::File),
            tied: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-781
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
    /// The strategy stream of `-export_search_strategy -` where the report is not on standard
    /// output (`-out`): `cout` of the process (`standard_output_device`), apart from the report.
    pub(crate) fn cout(program: &'static str) -> Self {
        Self {
            device: standard_output_device(),
            bad: false,
            program,
            buffer: NcbiBuffer::new(NcbiStdio::cout()),
            tied: true,
        }
    }

    /// `cerr`'s tie before a post (`tied`): `cout` writes what it holds (`held`). A failed write
    /// makes the stream bad without an exception (no mask), and its next piece is a write fault; a
    /// failed write of standard output leaves nothing held (`Core::thrown`'s note, line RG T6 D3).
    fn tie(&mut self, held: &mut Vec<u8>) {
        if !self.tied || held.is_empty() || self.bad {
            return;
        }
        let mut landed = 0u64;
        if write_device(&mut *self.device, &mut landed, held)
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
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:367-402, :1138-1148
    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:100-103
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
    /// Marks the stream `bad`, posts `802.5 ... write fault` (either `line N: <trace>: write fault`
    /// when `~ByteBlock()` unwinds while `CObjectOStreamAsn` is still alive, or `byte P: stack is
    /// empty: write fault` from `~CObjectOStream::Close`), and returns `StrategyWriteFault`.
    fn fail_write(
        &mut self,
        position: usize,
        unended: Option<(usize, &str)>,
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        self.bad = true;
        self.buffer.flush();
        let fault = match unended {
            Some((line, trace)) => format!(
                "Error: (802.5) [{}] CObjectOStream: error at line {line}: {trace}: write fault\n",
                self.program
            )
            .into_bytes(),
            None => write_fault_post(self.program, position),
        };
        post_strategy_error(diagnostics, archive, &fault)?;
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
        let mut pos = 0usize;
        let mut next_post = 0usize;
        let mut landed = 0u64;
        for piece in pieces {
            next_post += self.posts(
                &posts[next_post..],
                Some(pos as u64),
                &mut held,
                diagnostics,
                archive,
            )?;
            if piece.size == 0 {
                continue;
            }
            let chunk = &bytes[pos..pos + piece.size];
            let failed = if self.bad {
                true
            } else {
                let before = self.buffer.held();
                // The piece's bytes: standard output's buffer on a terminal writes at its newlines.
                self.buffer.sputn(piece.size, chunk);
                let kept = self.buffer.held();
                if kept < before + piece.size {
                    // The buffer writes what it held and the piece's first bytes, and keeps the
                    // piece's last `kept` (none for a file's buffer; standard output's keeps what
                    // passes its last block).
                    debug_assert!(kept <= chunk.len());
                    let (out, rest) = chunk.split_at(chunk.len() - kept);
                    let written = write_device2(&mut *self.device, &mut landed, &held, out)
                        .and_then(|()| self.device.flush());
                    held.clear();
                    held.extend_from_slice(rest);
                    if written.is_err() {
                        held.clear();
                        self.buffer.flush();
                    }
                    written.is_err()
                } else {
                    held.extend_from_slice(chunk);
                    false
                }
            };
            if failed {
                let byte_pos = pos + piece.size + piece.leave;
                let unended = piece.byte_block_trace.as_deref().map(|trace| {
                    let prefix = &bytes[..byte_pos.min(bytes.len())];
                    let line = 1 + prefix.iter().filter(|&&b| b == b'\n').count();
                    (line, trace)
                });
                return self.fail_write(byte_pos, unended, diagnostics, archive);
            }
            pos += piece.size;
        }
        self.posts(&posts[next_post..], None, &mut held, diagnostics, archive)?;
        // `Close`'s flush: the buffer holds nothing after it.
        self.buffer.flush();
        if !held.is_empty() && !self.bad {
            let flushed = write_device(&mut *self.device, &mut landed, &held)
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

    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:578-605
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-355
    /// Writes the partial bytes flushed before a `NullElement` throw (`encoder::NullElement`).
    pub fn write_partial(
        &mut self,
        bytes: &[u8],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        sync_report()?;
        let _ = emit_strategy_posts(posts, None, diagnostics, archive)?;
        if !self.bad && !bytes.is_empty() {
            let mut landed = 0u64;
            if write_device(&mut *self.device, &mut landed, bytes)
                .and_then(|()| self.device.flush())
                .is_err()
            {
                self.bad = true;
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
    /// `StrategyStream::write_partial` on NCBI's `cout`: on the report's stream, the bytes that
    /// the object stream wrote before its exception, then its `Close`'s flush.
    pub fn write_partial(
        &mut self,
        bytes: &[u8],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn std::io::Write,
        archive: StrategyArchive<'_>,
    ) -> std::io::Result<()> {
        match self.own() {
            CoutObject::Report(report) => match Self::report_core(report) {
                Some(core) => {
                    let piece = crate::report::serial::encoder::BufferPiece::new(bytes.len(), 0);
                    insert_request(&core, bytes, &[piece], posts, diagnostics, archive)
                }
                None => Ok(()),
            },
            CoutObject::Own(stream) => stream.write_partial(bytes, posts, diagnostics, archive),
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
            core.resolve_object(pieces, bytes)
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
/// writes its report; line WQA's D11 round 2, 2026-11-20).
pub(crate) struct Cerr(std::sync::atomic::AtomicBool);

/// The command line's `cerr`: the process's standard error.
static PROCESS_CERR: Cerr = Cerr::new();

impl Cerr {
    const fn new() -> Self {
        Cerr(std::sync::atomic::AtomicBool::new(false))
    }

    /// Whether a write failed (`badbit`).
    fn failed(&self) -> bool {
        self.0.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Writes `text` to `device`; a failed write makes the stream bad.
    fn write(&self, device: &mut dyn std::io::Write, text: &[u8]) {
        if device
            .write_all(text)
            .and_then(|()| device.flush())
            .is_err()
        {
            self.0.store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Writes `text` to the process's standard error (`write`), or to the file of `-logfile`,
    /// whose failed write is dropped.
    fn write_process(&self, text: &[u8]) {
        if crate::blastinput::ncbi_environment::terminal_stderr().is_some() {
            use std::io::Write;
            let mut stderr = std::io::stderr();
            let _ = stderr.write_all(text).and_then(|()| stderr.flush());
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

/// No NCBI counterpart (test plumbing): a device that keeps the size of each write call made to
/// it, a gathered write (`writev`) as one call, as `strace` and valgrind's `--trace-syscalls` see
/// NCBI's writes.
#[cfg(test)]
pub(crate) struct WriteSizes(pub(crate) std::sync::Arc<std::sync::Mutex<Vec<usize>>>);

#[cfg(test)]
impl std::io::Write for WriteSizes {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).push(buf.len());
        Ok(buf.len())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let taken = bufs.iter().map(|buf| buf.len()).sum();
        lock(&self.0).push(taken);
        Ok(taken)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
impl ReportStream {
    /// No NCBI counterpart (test plumbing): `program`'s standard output as `standard_output`
    /// makes it, on `device` of the kind `stdio` (`NcbiStdio::Cout`: a pipe, or a terminal),
    /// without tying this process's standard error to it.
    pub(crate) fn standard_output_on(
        device: Box<dyn std::io::Write + Send>,
        stdio: NcbiStdio,
        program: &'static str,
        site: Site,
    ) -> Self {
        Self::new(device, Some(NcbiBuffer::new(stdio)), true, program, site)
    }
}

#[cfg(all(test, unix))]
#[path = "ostream_tests.rs"]
mod tests;
