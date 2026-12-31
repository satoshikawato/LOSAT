//! The streams of the file arguments of NCBI's argument reader (`CArg_InputFile`,
//! `CArg_OutputFile`, c++/src/corelib/ncbiargs.cpp) and the lines that NCBI's line reader
//! (`NcbiGetlineEOL`, c++/src/corelib/ncbistre.cpp) reads from them, on each platform NCBI
//! builds for.

use std::borrow::Cow;
use std::ffi::OsStr;
use std::fs::File;
use std::io::{Read, Write};

use super::args::{arg_message, ArgException};
use crate::ncbi_exception::{NcbiException, ThrowSite};
pub(crate) use crate::report::ostream::ends_like_sigpipe;
use crate::report::ostream::{ReportStream, ReportWrite, StreamInserter};
use crate::report::run_files::{Created, OpenFiles, OpenedFile, Unopened};

/// The exception of a file argument whose stream does not open.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:615-621
fn not_accessible(name: &str, value: &[u8]) -> ArgException {
    ArgException::new(
        "eNoFile",
        arg_message(name, "File is not accessible", value),
    )
}

/// The place of `CArg_Ios::x_Open`'s throw (the `NCBI_THROW` of ncbiargs.cpp:618), which
/// `e.what()` prints without a function: segmasker 2.17.0 catches the `CArgException` of
/// `AsInputFile` and `AsOutputFile` in its `Run` and writes `e.what()` (fixtures `noin_file`,
/// `out_bad`).
const X_OPEN: ThrowSite = ThrowSite {
    file: "src/corelib/ncbiargs.cpp",
    line: 618,
    kind: "CArgException::eNoFile",
    function: None,
};

/// The exception that `error` is when a program catches it (`e.what()`): the `eNoFile` of a
/// file argument that does not open (`open_input_file`, `open_output_file`); `None` for the
/// others, which those functions do not raise.
pub(crate) fn file_exception(error: &ArgException) -> Option<NcbiException> {
    (error.code == "eNoFile" && error.messages.len() == 1)
        .then(|| NcbiException::new(X_OPEN, error.message()))
}

/// The platforms on which NCBI reads the lines of an input file differently: the text mode
/// of the stream (`InputFile`) and `NcbiGetlineEOL` (`input_lines`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LineEnds {
    /// Linux and the other systems of NCBI's `#else` (LOSAT's WASI build too).
    Unix,
    /// `NCBI_OS_MSWIN`.
    Windows,
    /// `NCBI_OS_DARWIN` (macOS).
    Darwin,
}

impl LineEnds {
    /// The platform LOSAT is built for.
    pub(crate) const HOST: LineEnds = if cfg!(windows) {
        LineEnds::Windows
    } else if cfg!(target_os = "macos") {
        LineEnds::Darwin
    } else {
        LineEnds::Unix
    };

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:374
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:430
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1310
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:743
    // NCBI's own file streams opened without `ios::binary` (`std::ofstream`, `CNcbiOfstream`:
    // the alias files of writedb.cpp:374, 412, 457, 573 and 594, writedb_impl.cpp:430 and
    // blastdb_aliastool.cpp:531, makeblastdb's metadata file and makeprofiledb's `.aux`;
    // `crate::writedb::ofstream::TextOfStream`) are in the C runtime's text mode, which on
    // Windows (MSVC, the official build) writes each `\n` of the stream as `\r\n`; elsewhere the
    // file holds the bytes written. The output of an `eOutputFile` argument is not written
    // through this (`OutputFile`: LOSAT's programs write their bytes as they are on every
    // platform).
    /// The bytes that NCBI's file stream opened in text mode on this platform writes to its file
    /// for `text`: on Windows each `\n` as `\r\n`, elsewhere `text` as it is. Inline: off Windows
    /// a text stream's write (`crate::writedb::ofstream::TextBuf`) is then a binary stream's
    /// write after one comparison.
    #[inline]
    pub(crate) fn text_file_bytes(self, text: &[u8]) -> Cow<'_, [u8]> {
        if self != LineEnds::Windows {
            return Cow::Borrowed(text);
        }
        crlf_text(text)
    }

    /// What a stream opened in text mode on this platform reads of a file of `bytes` (`TextMode`):
    /// on Windows each `\r\n` as `\n` and nothing from the first Ctrl-Z; elsewhere `bytes`.
    pub(crate) fn text_mode_read(self, bytes: Vec<u8>) -> Vec<u8> {
        if self != LineEnds::Windows {
            return bytes;
        }
        let mut text = TextMode::new(self);
        let mut out = Vec::with_capacity(bytes.len());
        text.push(&bytes, &mut out);
        text.finish(&mut out);
        out
    }
}

/// `text` as the text mode of Windows writes it (`LineEnds::text_file_bytes`): each `\n` as
/// `\r\n`.
fn crlf_text(text: &[u8]) -> Cow<'_, [u8]> {
    if !text.contains(&b'\n') {
        return Cow::Borrowed(text);
    }
    let mut out = Vec::with_capacity(text.len() * 2);
    for &byte in text {
        if byte == b'\n' {
            out.push(b'\r');
        }
        out.push(byte);
    }
    Cow::Owned(out)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:580-585
/// The text mode of an input stream opened without `fBinary` on `platform`, as a filter of the
/// file's bytes in the order they are read: on Windows (the C runtime's text mode, under
/// NCBI's `CNcbiIfstream` and the `cin` that `NcbiSys_setmode` sets to `O_TEXT`,
/// ncbiargs.cpp:717-720) the bytes before the first Ctrl-Z, with each `\r\n` read as `\n`
/// (probe O of line BDC: O04, O09-O12); elsewhere the bytes of the file.
#[derive(Debug)]
struct TextMode {
    platform: LineEnds,
    /// A `\r` read last, which is kept unless a `\n` follows.
    carriage_return: bool,
    /// A Ctrl-Z was read: the stream reads nothing more.
    ended: bool,
}

impl TextMode {
    fn new(platform: LineEnds) -> Self {
        TextMode {
            platform,
            carriage_return: false,
            ended: false,
        }
    }

    /// Appends to `out` what the stream reads of `input`, the next bytes of the file.
    fn push(&mut self, input: &[u8], out: &mut Vec<u8>) {
        if self.platform != LineEnds::Windows {
            out.extend_from_slice(input);
            return;
        }
        for &byte in input {
            if self.ended {
                return;
            }
            if self.carriage_return {
                self.carriage_return = false;
                if byte != b'\n' {
                    out.push(b'\r');
                }
            }
            match byte {
                0x1a => self.ended = true,
                b'\r' => self.carriage_return = true,
                _ => out.push(byte),
            }
        }
    }

    /// The end of the file: a last `\r` is read.
    fn finish(&mut self, out: &mut Vec<u8>) {
        if self.carriage_return {
            self.carriage_return = false;
            out.push(b'\r');
        }
    }
}

/// A stream of `source` read in the text mode of `platform` (`TextMode`), which reads nothing
/// more once it has ended (the `eofbit` of NCBI's stream stays set: a later read gets nothing).
struct TextReader<R> {
    source: R,
    text: TextMode,
    /// Bytes of the text mode not handed out yet (Windows only), from `at`.
    pending: Vec<u8>,
    at: usize,
    /// The source has ended.
    ended: bool,
}

impl<R: Read> TextReader<R> {
    fn new(source: R, platform: LineEnds) -> Self {
        TextReader {
            source,
            text: TextMode::new(platform),
            pending: Vec::new(),
            at: 0,
            ended: false,
        }
    }
}

impl<R: Read> Read for TextReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.text.platform != LineEnds::Windows {
            if self.ended || buf.is_empty() {
                return Ok(0);
            }
            let read = self.source.read(buf)?;
            self.ended = read == 0;
            return Ok(read);
        }
        let mut raw = [0u8; 8192];
        while self.at == self.pending.len() {
            self.pending.clear();
            self.at = 0;
            if self.text.ended || self.ended {
                return Ok(0);
            }
            let read = self.source.read(&mut raw)?;
            if read == 0 {
                self.ended = true;
                self.text.finish(&mut self.pending);
            } else {
                self.text.push(&raw[..read], &mut self.pending);
            }
        }
        let count = buf.len().min(self.pending.len() - self.at);
        buf[..count].copy_from_slice(&self.pending[self.at..self.at + count]);
        self.at += count;
        Ok(count)
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:717-720 (`-` is `cin`, set to the
// text mode on Windows: `NcbiSys_setmode` on the file number of stdin (`NcbiSys_fileno`), with
// `O_TEXT`)
/// The standard input of a run (`cin`): the process's on the command line, the caller's reader
/// in the library API (`api::run_dustmasker`, `api::run_blastdbcmd`), read in the text mode of
/// LOSAT's platform. It is one stream for the whole run, as `cin` is: a second argument `-`
/// reads on where the first stopped, and nothing once the stream has ended (a terminal's next
/// lines, the bytes after a Ctrl-Z on Windows).
pub(crate) struct Cin<'a>(TextReader<&'a mut dyn Read>);

impl<'a> Cin<'a> {
    pub(crate) fn new(input: &'a mut dyn Read) -> Self {
        Cin(TextReader::new(input, LineEnds::HOST))
    }
}

impl Read for Cin<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.0.read(buf)
    }
}

/// Where an input stream reads from.
enum Source<'a> {
    /// The standard input (`Cin`, in its text mode already).
    Stdin(&'a mut dyn Read),
    File(TextReader<File>),
}

/// The stream of an `eInputFile` argument (`AsInputFile()`, without `fBinary`): the standard
/// input or the file, read in the text mode of LOSAT's platform. It is not buffered (wrap it in a
/// `std::io::BufReader` to read lines); a read error is the operating system's (NCBI's
/// libstdc++ stream throws its own text for it, which the program that reads writes).
pub(crate) struct InputFile<'a> {
    source: Source<'a>,
}

impl Read for InputFile<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match &mut self.source {
            Source::Stdin(stdin) => stdin.read(buf),
            Source::File(file) => file.read(buf),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:717-737
/// `AsInputFile()` of the argument `name` whose value is `value` (its bytes, as NCBI's
/// `std::string`): `-` is the standard input, `stdin` (probes K30-K32 of line BDC), the empty
/// name opens nothing (K39), and another name opens the file; on Linux a directory opens too (its
/// reads fail). `Err` is NCBI's `eNoFile`, which names the value's bytes.
pub(crate) fn open_input_file<'a>(
    name: &str,
    value: &OsStr,
    stdin: &'a mut Cin<'_>,
) -> Result<InputFile<'a>, ArgException> {
    let bytes: &[u8] = &crate::utils::os_bytes::os_str_bytes(value);
    let source = if value == "-" {
        Source::Stdin(stdin)
    } else if value.is_empty() {
        return Err(not_accessible(name, bytes));
    } else {
        let file = File::open(value).map_err(|_| not_accessible(name, bytes))?;
        Source::File(TextReader::new(file, LineEnds::HOST))
    };
    Ok(InputFile { source })
}

/// The file `path` opened as a program's own `CNcbiIfstream` of `path` opens it (not an argument's
/// stream): read in the text mode of LOSAT's platform; `Err` when it does not open (on Linux a
/// directory opens, and its reads fail).
pub(crate) fn open_text_file(path: &OsStr) -> std::io::Result<Box<dyn Read>> {
    Ok(Box::new(text_mode_reader(
        File::open(path)?,
        LineEnds::HOST,
    )))
}

/// The bytes `source` as a stream opened without `ios::binary` on `platform` reads them
/// (`TextMode`): `open_text_file` on LOSAT's platform; the tests of a reader read another
/// platform's text with it. A reader of its own type, not boxed: elsewhere than on Windows it
/// hands on the reads of `source` (the readers of `dbindex` read through it with no allocation).
pub(crate) fn text_mode_reader<R: Read>(source: R, platform: LineEnds) -> impl Read {
    TextReader::new(source, platform)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184-188
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:207-215
// A `CNcbiIfstream` that opened ends at a failed read, without an exception: the reads that come
// after it give nothing. On Linux a directory opens (its `bad()`/`fail()` stay clear) and its
// first read fails with `EISDIR`, so it reads as an empty file (probe aux-dir of line RL4,
// 2026-12-10: NCBI BLAST+ 2.17.0's rpsblast and rpstblastn on a `.aux` that is a directory write
// the bytes they write on an empty `.aux`); on Windows a directory does not open.
/// The whole text of the file `path` as a program's own `CNcbiIfstream` of `path` reads it
/// (`open_text_file` read to its end): `Err` when it does not open; else the bytes read before
/// the end or a failed read (a directory that opens: none), then on Windows the text mode
/// (`LineEnds::text_mode_read`). The calls on a regular file are `std::fs::read`'s: its open,
/// its `metadata`, one read into a buffer of the file's size and one of 32 bytes that finds the
/// end.
pub(crate) fn read_text_file(path: impl AsRef<std::path::Path>) -> std::io::Result<Vec<u8>> {
    let mut file = File::open(path)?;
    let mut bytes = Vec::new();
    if let Ok(meta) = file.metadata() {
        // `std::fs::read`'s allocation; one that fails is not an error here (a stream's buffer is
        // not the file's size): the reads then grow `bytes`.
        let _ = bytes.try_reserve_exact(usize::try_from(meta.len()).unwrap_or(usize::MAX));
    }
    read_until_end_or_failure(&mut file, &mut bytes);
    Ok(LineEnds::HOST.text_mode_read(bytes))
}

/// Appends to `bytes` what `file` reads until its end or a failed read (`Interrupted` is read
/// again), as `std::io::default_read_to_end` with the size hint of `std::fs::read` reads: into
/// the room of `bytes`, and when it is full a read of 32 bytes that finds the end or makes room.
fn read_until_end_or_failure(file: &mut File, bytes: &mut Vec<u8>) {
    loop {
        if bytes.len() == bytes.capacity() {
            let mut probe = [0u8; 32];
            match file.read(&mut probe) {
                Ok(0) => return,
                Ok(read) => bytes.extend_from_slice(&probe[..read]),
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                Err(_) => return,
            }
            continue;
        }
        let start = bytes.len();
        bytes.resize(bytes.capacity(), 0);
        match file.read(&mut bytes[start..]) {
            Ok(read) => {
                bytes.truncate(start + read);
                if read == 0 {
                    return;
                }
            }
            Err(error) => {
                bytes.truncate(start);
                if error.kind() != std::io::ErrorKind::Interrupted {
                    return;
                }
            }
        }
    }
}

/// The bytes of the input file `value` of the argument `name` (`AsInputFile`, `-` is `stdin`)
/// as the loops of `NcbiGetlineEOL` over its stream read them (blastdbcmd's batch files,
/// `input_lines`): `Err` with NCBI's message (`File is not accessible`, the bytes of the value)
/// when it does not open or a read fails. On Linux the stream of a directory opens and reads
/// nothing there (probes K33-K35 of line BDC).
pub(crate) fn read_input_file(
    name: &str,
    value: &OsStr,
    stdin: &mut Cin<'_>,
) -> Result<Vec<u8>, Vec<u8>> {
    if cfg!(unix) && value != "-" && !value.is_empty() && std::path::Path::new(value).is_dir() {
        return Ok(Vec::new());
    }
    let mut file = open_input_file(name, value, stdin).map_err(|error| error.message().to_vec())?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes).map_err(|_| {
        not_accessible(name, &crate::utils::os_bytes::os_str_bytes(value))
            .message()
            .to_vec()
    })?;
    Ok(bytes)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:196-208
// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:90-104
// The loops of blastdbcmd that read lines so skip the empty ones (a test that the line is not
// empty, blastdbcmd.cpp:333, 385, 450, 497): on macOS a line then ends at any `\r` or `\n`, and the
// `\r\n` that NCBI takes for one end leaves no other line.
/// The lines of an input file (`bytes` as `read_input_file` gives them) that the loops of
/// `NcbiGetlineEOL` read on `platform`, without the empty ones.
pub(crate) fn input_lines(bytes: &[u8], platform: LineEnds) -> Vec<&[u8]> {
    let filled = |line: &&[u8]| !line.is_empty();
    match platform {
        LineEnds::Unix => bytes.split(|&byte| byte == b'\n').filter(filled).collect(),
        LineEnds::Windows => bytes
            .split(|&byte| byte == b'\n')
            .map(|line| line.strip_suffix(b"\r").unwrap_or(line))
            .filter(filled)
            .collect(),
        LineEnds::Darwin => bytes
            .split(|&byte| byte == b'\r' || byte == b'\n')
            .filter(filled)
            .collect(),
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-799 (`CArg_OutputFile` opens a
// `CNcbiOfstream`, or takes `cout`, without exceptions enabled on it: a failed write sets
// `badbit` and later writes do nothing)
/// The stream of an `eOutputFile` argument (`AsOutputFile()`) as NCBI's `ostream` writes to it:
/// the command line's standard output (`cout`) or the file, made or emptied (`OpenFiles::create`:
/// on the file system, or LOSAT Web's file), through NCBI's stream (`ReportStream::tool_file`,
/// the searches' report stream in its mode without an exception mask). Each `write_all` is one
/// insertion of NCBI's; a writer marks NCBI's flushes and its other insertions through
/// `ReportWrite` (`CutBuffer`). After a failed write the later writes do nothing and nothing
/// reports the failure, so the run goes on to its end (NCBI 2.17.0 with `-out /dev/full`:
/// dustmasker's `interval`, `acclist` and `fasta` writers, blastdbcmd's retrieval, which still
/// posts the errors of later entries); [`OutputFile::bad`] tells a writer that NCBI's serial
/// stream would report the failure (`CObjectOStream`), which LOSAT refuses.
///
/// A write to a pipe whose reader has closed ends NCBI's process by SIGPIPE outside Windows
/// (exit status 141, no message; PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10). The stream
/// returns that error from NCBI's write that meets it (an insertion, a flush, the tie of a text
/// on standard error, `ncbi_app::Diag`), and every later write returns it too: the program ends at
/// once ([`ends_like_sigpipe`]), with LOSAT's text of a failed write and exit status 6 (Owner
/// 2026-12-04 Q-RGT-PIPE=A, `report::ostream::StreamEnd::Closed`). The texts that NCBI wrote
/// before that write are written. On Windows NCBI's write fails without a signal and is a failed
/// write like the others.
///
/// On Windows NCBI's stream of a text output (opened without `fBinary`) writes each `\n` as
/// `\r\n`; LOSAT's programs write their bytes as they are on every platform.
///
/// A tag byte (`repr(u8)`) tells the variants apart: each insertion matches on it (`ReportWrite`),
/// and a niche in `CallerOutput`'s flags, the layout without it, costs 4 instructions a match
/// (blastdbcmd `-entry all`, +0.04 % instructions). `Caller` is boxed, so the enum keeps 32 bytes,
/// a tag and at most a `String`: inline, its 32 bytes made 40, and dustmasker's record loop kept a
/// value on the stack (+0.0006 % instructions). The box is one allocation per library or Web run.
#[repr(u8)]
pub(crate) enum OutputFile<'a> {
    /// NCBI's stream: the command line's standard output, or a file.
    Stream(ReportStream),
    /// The caller's writer of a library run's standard output (`api::run_dustmasker` and the
    /// others) or LOSAT Web's: each insertion written at once, with NCBI's stream state.
    Caller(Box<CallerOutput<'a>>),
    /// LOSAT's refusal of a name that LOSAT Web does not write (`Created::Refused`), which the
    /// program reports before it writes (`refusal`); every write fails.
    Refused(String),
}

/// The caller's writer of a library run's standard output (`OutputFile::Caller`) with NCBI's
/// stream state: after a failed write the later ones do nothing; a closed pipe returns its error
/// from that write and every later one. When `cut_aware` is set (`ToolLog::Stdout` in a
/// `Receiver` run, where `-logfile /dev/stdout` shares `out`), NCBI's insertion cuts and flushes
/// are forwarded to the shared `NcbiBuffer`-backed stdout stream rather than coalesced.
///
/// `throws`: the stream throws on `badbit` (`exceptions(badbit)`), blast_formatter's
/// (`formatter_standard_output`, the formatter's mask that it never resets between its objects):
/// a failed write, a closed pipe too (NCBI's blast_formatter ignores SIGPIPE), returns
/// `CallerFailure` from that write and every later one, which ends the run with "BLAST failed to
/// write output", exit status 6 (`CATCH_ALL`'s; the caller's writer is tied by nothing, so no
/// `std::terminate`); LOSAT's own flushes hold, as on NCBI's report stream (`Write::flush`).
///
/// `sigpipe`: a closed pipe ends the run (`closed`); unset where NCBI's process ignores SIGPIPE
/// (blast_formatter, `OutputFile::ignore_sigpipe`), where it fails as any write fails.
///
/// A failed write that does not throw, a closed pipe too, is noted in the run's files
/// (`notes`, `report::run_files::EndNotes`), whose end makes the run's end "BLAST failed to write
/// output", exit status 6 (`report::ostream::StreamEnd::Failed`, `StreamEnd::Closed`), as on the
/// command line.
pub(crate) struct CallerOutput<'a> {
    out: &'a mut dyn Write,
    bad: bool,
    closed: bool,
    cut_aware: bool,
    throws: bool,
    sigpipe: bool,
    notes: crate::report::run_files::EndNotes,
}

impl CallerOutput<'_> {
    /// The outcome of a write or a flush of the caller's writer.
    fn result(&mut self, outcome: std::io::Result<()>) -> std::io::Result<()> {
        if let Err(error) = outcome {
            self.bad = true;
            if self.throws {
                return Err(caller_failure());
            }
            if self.sigpipe && ends_like_sigpipe(&error) {
                self.closed = true;
                self.notes.note_closed_pipe();
                return Err(error);
            }
            self.notes.note_failed_write();
        }
        Ok(())
    }

    /// A write or a flush of the stream after a failed write: nothing, or the stream's exception.
    fn after_failure(&self) -> std::io::Result<()> {
        if self.throws {
            Err(caller_failure())
        } else {
            Ok(())
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        if self.closed {
            return Err(std::io::ErrorKind::BrokenPipe.into());
        }
        if self.bad {
            return self.after_failure();
        }
        let outcome = self.out.write_all(buf);
        self.result(outcome)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if self.closed {
            return Err(std::io::ErrorKind::BrokenPipe.into());
        }
        if self.bad {
            return self.after_failure();
        }
        let outcome = self.out.flush();
        self.result(outcome)
    }
}

/// The failed write of a caller's writer that throws (`CallerOutput`'s `throws`).
#[derive(Debug)]
pub(crate) struct CallerFailure;

impl std::fmt::Display for CallerFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("BLAST failed to write output")
    }
}

impl std::error::Error for CallerFailure {}

/// The error of a write of a caller's writer that throws, after it failed (`CallerFailure`).
pub(crate) fn caller_failure() -> std::io::Error {
    std::io::Error::other(CallerFailure)
}

/// Whether `error` is the failed write of a caller's writer that throws (`CallerFailure`) or an
/// error after it.
pub(crate) fn is_caller_failure(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        cause.is::<CallerFailure>()
            || cause
                .downcast_ref::<std::io::Error>()
                .and_then(|error| error.get_ref())
                .is_some_and(|inner| inner.is::<CallerFailure>())
    })
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-799 (`CArg_OutputFile` opens a
// `CNcbiOfstream`, or takes `cout`, without exceptions enabled on it: a failed write sets
// `badbit` and later writes do nothing)
/// An output as NCBI's `ostream` writes to it (`makembindex` and `dbindex`): after a write fails
/// (`badbit`), the later writes do nothing and nothing reports the failure; a write to a closed
/// pipe outside Windows sets [`Ostream::closed`] and returns that error (`ends_like_sigpipe`).
pub(crate) struct Ostream<'a> {
    inner: &'a mut dyn Write,
    bad: bool,
    closed: bool,
}

impl<'a> Ostream<'a> {
    pub(crate) fn new(inner: &'a mut dyn Write) -> Self {
        Ostream {
            inner,
            bad: false,
            closed: false,
        }
    }

    /// Whether a write or a flush has failed (`badbit`).
    pub(crate) fn bad(&self) -> bool {
        self.bad
    }

    /// Whether a write found the pipe closed where that ends NCBI's process (SIGPIPE).
    pub(crate) fn closed(&self) -> bool {
        self.closed
    }

    fn result(&mut self, outcome: std::io::Result<()>) -> std::io::Result<()> {
        if let Err(error) = outcome {
            self.bad = true;
            if ends_like_sigpipe(&error) {
                self.closed = true;
                return Err(error);
            }
        }
        Ok(())
    }

    fn closed_pipe() -> std::io::Error {
        std::io::Error::from(std::io::ErrorKind::BrokenPipe)
    }
}

impl Write for Ostream<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.closed {
            return Err(Self::closed_pipe());
        }
        if !self.bad {
            let outcome = self.inner.write_all(buf);
            self.result(outcome)?;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if self.closed {
            return Err(Self::closed_pipe());
        }
        if !self.bad {
            let outcome = self.inner.flush();
            self.result(outcome)?;
        }
        Ok(())
    }
}

impl OutputFile<'_> {
    /// LOSAT's refusal of the file's name, which the program reports in place of its run.
    pub(crate) fn refusal(&self) -> Option<&str> {
        match self {
            OutputFile::Refused(reason) => Some(reason),
            _ => None,
        }
    }

    /// Whether a write or a flush has failed (`badbit`), NCBI's writes so far made first; `Err`
    /// where a write met a closed pipe ([`ends_like_sigpipe`]).
    pub(crate) fn bad(&self) -> std::io::Result<bool> {
        match self {
            OutputFile::Stream(stream) => stream.bad(),
            OutputFile::Caller(caller) if caller.closed => {
                Err(std::io::ErrorKind::BrokenPipe.into())
            }
            OutputFile::Caller(caller) => Ok(caller.bad),
            OutputFile::Refused(_) => Ok(true),
        }
    }

    /// Whether NCBI's insertions `pieces` of an object, the output's first bytes, make a write of
    /// its device that fails inside the object (`ReportStream::object_write_fails`): NCBI's
    /// buffer of standard output or of the `-out` file; a caller's writer, the standard output of
    /// a library run or of LOSAT Web, as the standard output's (`NcbiStdio::caller`, as on the
    /// command line with the same words); LOSAT Web's refused name, an `-out` file whose refusal
    /// comes first, as a file's.
    pub(crate) fn object_write_fails(&self, pieces: &[usize]) -> bool {
        let stdio = match self {
            OutputFile::Stream(stream) => return stream.object_write_fails(pieces),
            OutputFile::Caller(_) => crate::cli::NcbiStdio::caller(),
            OutputFile::Refused(_) => crate::cli::NcbiStdio::receiver(),
        };
        crate::report::ostream::object_write_fails(stdio, pieces, 0)
    }

    /// Whether a write found the pipe closed where that ends NCBI's process (SIGPIPE).
    pub(crate) fn closed(&self) -> bool {
        match self {
            OutputFile::Stream(stream) => stream.closed(),
            OutputFile::Caller(caller) => caller.closed,
            OutputFile::Refused(_) => false,
        }
    }

    /// One `put` of `byte` (`ReportStream::put`: an inserted `char`, rpsbproc's).
    pub(crate) fn put(&mut self, byte: u8) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => stream.put(byte),
            other => other.write_all(&[byte]),
        }
    }

    /// NCBI's process ignores SIGPIPE from here on (`ReportStream::ignore_sigpipe`): a later write
    /// that meets a closed pipe fails as any write fails, and the run goes on.
    pub(crate) fn ignore_sigpipe(&mut self) {
        match self {
            OutputFile::Stream(stream) => stream.ignore_sigpipe(),
            OutputFile::Caller(caller) => caller.sigpipe = false,
            OutputFile::Refused(_) => {}
        }
    }
}

impl Write for OutputFile<'_> {
    /// One insertion of NCBI's.
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_all(buf)?;
        Ok(buf.len())
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => stream.write_all(buf),
            OutputFile::Caller(caller) => caller.write_all(buf),
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }

    /// LOSAT's flushes hold on NCBI's stream, on a cut-aware shared stdout (`ToolLog::Stdout`) and
    /// on a caller's writer that throws (blast_formatter's): NCBI's are `ReportWrite::ncbi_flush`,
    /// and NCBI's writes come before a text on standard error (`ncbi_app::Diag`) and at the run's
    /// end (`OpenFiles::finish_streams`).
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(_) | OutputFile::Refused(_) => Ok(()),
            OutputFile::Caller(caller) if caller.cut_aware || caller.throws => Ok(()),
            OutputFile::Caller(caller) => caller.flush(),
        }
    }
}

impl ReportWrite for OutputFile<'_> {
    fn site(&mut self, site: crate::report::ostream::Site) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => ReportWrite::site(stream, site),
            OutputFile::Caller(_) => Ok(()),
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => ReportWrite::ncbi_flush(stream),
            OutputFile::Caller(caller) => caller.flush(),
            OutputFile::Refused(_) => Ok(()),
        }
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => ReportWrite::badbit(stream),
            OutputFile::Caller(caller) => {
                caller.bad = true;
                if caller.throws {
                    Err(caller_failure())
                } else {
                    Ok(())
                }
            }
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, crate::report::ostream::Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => stream.insert_cut_run(report, from, cuts, to),
            OutputFile::Caller(caller) if caller.cut_aware => {
                let mut at = from;
                for end in cuts.iter().map(|&(end, _)| end).chain([to]) {
                    let end = end.max(at);
                    if end > at {
                        caller.write_all(&report[at..end])?;
                    }
                    at = end;
                }
                Ok(())
            }
            // The caller's writer takes the run's bytes at once.
            OutputFile::Caller(caller) => caller.write_all(&report[from..to.max(from)]),
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }

    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        match self {
            OutputFile::Stream(stream) => stream.insert_write_ends(report, deltas),
            OutputFile::Caller(caller) if caller.cut_aware => {
                let mut at = 0;
                let mut i = 0;
                while i < deltas.len() {
                    let delta = crate::report::ostream::decode_write_delta(deltas, &mut i);
                    if delta > 0 {
                        let end = at + delta;
                        caller.write_all(&report[at..end])?;
                        at = end;
                    }
                }
                if at < report.len() {
                    caller.write_all(&report[at..])?;
                }
                Ok(())
            }
            OutputFile::Caller(caller) => caller.write_all(report),
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }

    fn ncbi_room(&self) -> usize {
        match self {
            OutputFile::Stream(stream) => stream.ncbi_room(),
            OutputFile::Caller(caller) if caller.cut_aware => 0,
            OutputFile::Caller(_) => usize::MAX,
            OutputFile::Refused(_) => 0,
        }
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        match self {
            OutputFile::Stream(stream) => stream.try_with_inserter(f),
            OutputFile::Caller(_) => Ok(false),
            OutputFile::Refused(reason) => Err(refused_write(reason)),
        }
    }
}

/// The error of a write to a refused output (`OutputFile::Refused`).
fn refused_write(reason: &str) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::Unsupported, reason.to_string())
}

/// A tool's stream of `opened` (`OpenFiles::create`), or of the command line's standard output
/// (`None`), kept by the run's files `files` to end it after the run (`OpenFiles::keep_stream`):
/// on the command line the stream that a text on standard error makes NCBI's writes of first
/// (`ReportStream::tie_to_process`).
pub(crate) fn tool_stream(opened: Option<OpenedFile>, files: &OpenFiles) -> ReportStream {
    let stream = match opened {
        Some(file) => {
            let stdio = file.stdio();
            ReportStream::tool_file(Box::new(file), stdio, "")
        }
        None => ReportStream::tool_standard_output(""),
    };
    if files.command_line() {
        stream.tie_to_process();
    }
    files.keep_stream(stream.share());
    stream
}

/// The standard output of a tool's run as NCBI's `cout`: on the command line NCBI's stream
/// (`tool_stream`), in a library run or LOSAT Web the caller's writer `stdout`.
pub(crate) fn standard_output_file<'a>(
    stdout: &'a mut dyn Write,
    files: &OpenFiles,
) -> OutputFile<'a> {
    if files.command_line() {
        OutputFile::Stream(tool_stream(None, files))
    } else {
        OutputFile::Caller(Box::new(CallerOutput {
            out: stdout,
            bad: false,
            closed: false,
            cut_aware: files.tool_log_stdout(),
            throws: false,
            sigpipe: true,
            notes: files.end_notes(),
        }))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
/// The caller's writer `stdout` of a library run's or LOSAT Web's standard output as
/// blast_formatter's `-out` stream (`blast_formatter::archive::Output`): `CallerOutput` that
/// throws, as each archive object's formatter sets the stream to (the command line's is
/// `ReportStream::formatter_output`).
pub(crate) fn formatter_standard_output<'a>(
    stdout: &'a mut dyn Write,
    files: &OpenFiles,
) -> OutputFile<'a> {
    OutputFile::Caller(Box::new(CallerOutput {
        out: stdout,
        bad: false,
        closed: false,
        cut_aware: files.tool_log_stdout(),
        throws: true,
        sigpipe: false,
        notes: files.end_notes(),
    }))
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:744-752
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-799
/// How the openings of a reading of the arguments take the file of an `fPreOpen` key
/// (`pre_open_output`, `args::Reading`).
#[derive(Clone, Copy)]
pub(crate) enum PreOpen<'a> {
    /// The run's openings (`args::Reading::open`): the file is made or emptied in the run's files
    /// (`OpenFiles::create`).
    Open(&'a OpenFiles),
    /// The -logfile check's view of the reading (`args::Reading::checked`): whether the run's
    /// opening of the file in the run's files succeeds (`OpenFiles::can_create`), without making
    /// or emptying a file (an existing file is opened and closed, a FIFO is not opened).
    Check(&'a OpenFiles),
}

/// The opening of the `fPreOpen` output key `name` whose value is `value` as the reader reads its
/// word (`CArg_OutputFile`'s constructor): `-` is `stdout`, the empty name opens nothing (NCBI's
/// `eNoFile`), and another name makes or empties the file in the run's files (`PreOpen::Open`);
/// the stream is not written (blastdb_aliastool's `Run` writes the file by its name again).
/// LOSAT Web's refusal of a name is left to that later opening. The check's view
/// (`PreOpen::Check`) gives the same answer without making or emptying a file (an existing file
/// is opened and closed, a FIFO is not opened).
pub(crate) fn pre_open_output(
    name: &str,
    value: &OsStr,
    pre_open: PreOpen<'_>,
) -> Result<(), ArgException> {
    if value == "-" {
        return Ok(());
    }
    let bytes = value.as_encoded_bytes();
    if value.is_empty() {
        return Err(not_accessible(name, bytes));
    }
    match pre_open {
        PreOpen::Open(files) => files.create(value).map(drop),
        PreOpen::Check(files) => files.can_create(value),
    }
    .map_err(|Unopened| not_accessible(name, bytes))
}

/// The device of an `eOutputFile` argument before NCBI's stream (`open_output_device`): for a
/// writer that models NCBI's stream itself (blastdbcmd's `-metadata`, whose serializer checks
/// each write: `writedb::metadata::write_metadata`).
pub(crate) enum OutputDevice<'a> {
    /// The standard output: the command line's (`cli::standard_output`), or the caller's writer.
    Stdout(&'a mut dyn Write),
    /// The file, made or emptied.
    File(OpenedFile),
    /// LOSAT's refusal of a name that LOSAT Web does not write (`Created::Refused`).
    Refused(String),
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-799
/// The device of `AsOutputFile()` of the argument `name` whose value is `value`, the name's
/// bytes: `-` is `stdout`, the empty name opens nothing, and another name makes or empties the
/// file (`IOS_BASE::out`, without `fCreatePath`) of the run's files `files`
/// (`OpenFiles::create`: the file system on the command line and in the library, LOSAT Web's
/// files; a name of the standard output is `stdout` there). `Err` is NCBI's `eNoFile`, which
/// quotes the bytes.
pub(crate) fn open_output_device<'a>(
    name: &str,
    value: &OsStr,
    stdout: &'a mut dyn Write,
    files: &OpenFiles,
) -> Result<OutputDevice<'a>, ArgException> {
    if value == "-" {
        return Ok(OutputDevice::Stdout(stdout));
    }
    let bytes: &[u8] = &crate::utils::os_bytes::os_str_bytes(value);
    if value.is_empty() {
        return Err(not_accessible(name, bytes));
    }
    match files.create(value) {
        Ok(Created::File(file)) => Ok(OutputDevice::File(file)),
        Ok(Created::Stdout) => Ok(OutputDevice::Stdout(stdout)),
        Ok(Created::Refused(reason)) => Ok(OutputDevice::Refused(reason)),
        Err(Unopened) => Err(not_accessible(name, bytes)),
    }
}

/// `AsOutputFile()` of the argument `name` whose value is `value` (`open_output_device`), as
/// NCBI's stream of it (`OutputFile`).
pub(crate) fn open_output_file<'a>(
    name: &str,
    value: &OsStr,
    stdout: &'a mut dyn Write,
    files: &OpenFiles,
) -> Result<OutputFile<'a>, ArgException> {
    Ok(match open_output_device(name, value, stdout, files)? {
        OutputDevice::Stdout(stdout) => standard_output_file(stdout, files),
        OutputDevice::File(file) => OutputFile::Stream(tool_stream(Some(file), files)),
        OutputDevice::Refused(reason) => OutputFile::Refused(reason),
    })
}

#[cfg(test)]
#[path = "files_tests.rs"]
mod tests;
