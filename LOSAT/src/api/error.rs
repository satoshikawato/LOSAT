//! The error of the library API.
//!
//! NCBI reports the three kinds of failure of a search separately: the arguments
//! (`CArgException`, `CInputException`), the input sequences (`CObjReaderParseException`) and
//! the search itself (`CBlastException`). The message of each kind is made from the text that the
//! command line writes to its standard error for the same failure, by the rules of [`Error`] (LOSAT
//! Web ABI v2 reports the engine's errors in the same shape; docs/web/abi_v2.md §4), as its bytes:
//! NCBI's diagnostic stream writes a message's `std::string` as it is, so a message that quotes an
//! input's bytes (a tool's diagnostics, `tools.rs`) holds a byte that is not UTF-8 where the
//! command line writes one.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:177-184
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-230
#![warn(missing_docs, unused)]

use std::borrow::Cow;
use std::fmt;

use super::id::DebugBytes;

/// Why a library call failed. The message is the text that the command line writes to its
/// standard error for the same failure, as bytes (also a byte that is not UTF-8, one that a tool's
/// diagnostics quote), by these rules:
///
/// - A message of NCBI's that a search reports (the command line's text for a failure of the
///   search that NCBI BLAST+ reports, such as the engine's error or `BLAST failed to write
///   output`, an [`Error::Search`]; and NCBI's text for an `-outfmt` value that its reading
///   refuses, an [`Error::Argv`]) is its bytes, with its trailing newline or newlines.
/// - LOSAT's own refusals, and the other errors that the command line writes after `Error: `, are
///   the text without that `Error: ` and without the newline after it. An error with causes, which
///   the command line writes under `Caused by:`, is the error and its causes joined by `: `
///   (anyhow's alternate form). The one exception is the error of
///   [`Search::read_strategy`](super::Search::read_strategy) that comes after warnings of the
///   strategy's import ([`Error::Input`]).
/// - [`Error::Argv`] of NCBI's argument reader (an argument error: NCBI's short usage, the line of
///   `=` and NCBI's posts) is the command line's standard error without its last newline. With
///   `-logfile`, a call's start opens the file and the reader posts there, as the command line's:
///   the error is then the usage, NCBI's line `Error in command-line arguments. See error logs for
///   more details.` and the line of `=`. [`validate`](super::validate), which makes no start and
///   opens no file, gives the report as the command line writes it without `-logfile`, its posts
///   included.
/// - The other messages, NCBI's too, are the command line's text without its last newlines:
///   [`Error::Input`] (the reader's, such as that of an input that does not start with a
///   definition line); the error of a tool ([`run_makeblastdb`](super::run_makeblastdb) and the
///   others), which is what the tool wrote to its standard error, held by the call's
///   `diagnostics` too; and that of NCBI's application start that ends the program
///   (`Critical: ...`: a `-conffile` that does not open or does not parse), which a search call's
///   `diagnostics` do not hold and a tool's do.
///
/// Text that a search writes to its standard error before the failure (warnings, notices) is not
/// in the message, but for [`Search::read_strategy`](super::Search::read_strategy), which has no
/// diagnostics: its [`Error::Input`] holds the import's warnings before the error. It is in the
/// diagnostics where the call returns them: [`run`](super::run()) and
/// [`run_to_file`](super::run_to_file) have written it to their writer;
/// [`run_collect_written`](super::run_collect_written) and
/// [`run_batches_written`](super::run_batches_written) return it with the error
/// ([`Failed`](super::Failed)), and a batch that fails leaves it in
/// [`Batches::failed_diagnostics`](super::Batches::failed_diagnostics);
/// [`run_collect`](super::run_collect) and [`run_batches`](super::run_batches) return the error
/// alone.
///
/// [`message`](Self::message) gives the bytes. As text, [`to_string_lossy`](Self::to_string_lossy)
/// and `Display` give one U+FFFD per maximal ill-formed subpart, as `String::from_utf8_lossy` and
/// Python's `decode("utf-8", "replace")` do: the text of a message that is UTF-8 is the message.
/// `Debug` writes the kind and the message as `str` does where it is UTF-8
/// (`Argv("-query is required")`), and otherwise as a quoted string with each byte that is not
/// UTF-8 as `\xNN` (`Search("Error: [blastdbcmd] Unrecognized format specification: '%\xC3'")`).
/// An error is made from text with `into`: `Error::Argv("-query is required".into())`.
///
/// [`exit_status`](Self::exit_status) gives the exit status with which the `losat` command ends for
/// the same failure, which the kind does not tell.
#[derive(Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The argv: NCBI's report of an argument error as the command line writes it to its standard
    /// error (the usage, a line of `=` and the posts), without its last newline; LOSAT's refusal
    /// of an argument (the text that the command line writes after `Error: `, without the
    /// newline); NCBI's message for an `-outfmt` value that NCBI's reading refuses (`Error:
    /// Formatting choice is out of range` and its newline), or an option or input that the
    /// library API does not take (`validate`, which has no command line counterpart). The
    /// argument error of a tool ([`run_makeblastdb`](super::run_makeblastdb)) is the text that the
    /// tool writes to its `diagnostics`, without its last newlines.
    Argv(ErrorMessage),
    /// A FASTA input: the reader's message (`read_fasta`, `read_inputs`, `read_input_file`)
    /// without its last newlines, and without the `Error: ` before LOSAT's own refusals (a file
    /// named `.gz`, `.bz2` or `.zst` that is not of that format). It may hold a NUL byte where
    /// NCBI writes one: a subject input that does not start with a defline ends with `LOSAT
    /// query/options error: Query input doesn't start with a defline or comment, line N`, a NUL,
    /// a newline and `Please refer to the LOSAT user manual.` (`read_inputs`). A record whose
    /// refusal depends on the search's format is refused by the search (`Search`,
    /// `read_input_records`). The error of a search strategy (`Search::read_strategy`) after
    /// warnings of its import is what the command line writes to its standard error, the warnings
    /// first and `Error: ` before LOSAT's own refusal, without its last newline as every
    /// `Error::Input` (`input_after_lines`).
    Input(ErrorMessage),
    /// The search, its reports, the start or a tool: a search's NCBI message with its trailing
    /// newlines, LOSAT's refusal without `Error: ` and the newline, or the text of a tool's
    /// failure or of a start that ends the program without its last newlines (the rules of
    /// [`Error`]).
    Search(ErrorMessage),
}

/// The message of an [`Error`], and the exit status of the `losat` command for the same failure.
///
/// It reads as its bytes (`Deref` to `[u8]`; `Vec::from` takes them), and is made from text or
/// bytes, owned or borrowed, with `into`, with the exit status 1 of LOSAT's own refusals. Two
/// messages are equal where their bytes are: the exit status is not compared.
#[derive(Clone)]
pub struct ErrorMessage {
    bytes: Vec<u8>,
    exit_status: i32,
}

impl ErrorMessage {
    /// The message `bytes` of a failure with which the command line ends with `exit_status`.
    pub(crate) fn of_run(bytes: Vec<u8>, exit_status: i32) -> Self {
        Self { bytes, exit_status }
    }

    /// The exit status (`Error::exit_status`).
    pub(crate) fn exit_status(&self) -> i32 {
        self.exit_status
    }
}

impl From<Vec<u8>> for ErrorMessage {
    /// LOSAT's own refusal, exit status 1 (`cli::exit_status`).
    fn from(bytes: Vec<u8>) -> Self {
        Self::of_run(bytes, crate::cli::REFUSAL_STATUS)
    }
}

impl From<&[u8]> for ErrorMessage {
    fn from(bytes: &[u8]) -> Self {
        bytes.to_vec().into()
    }
}

impl<const N: usize> From<&[u8; N]> for ErrorMessage {
    fn from(bytes: &[u8; N]) -> Self {
        bytes.to_vec().into()
    }
}

impl From<String> for ErrorMessage {
    fn from(text: String) -> Self {
        text.into_bytes().into()
    }
}

impl From<&str> for ErrorMessage {
    fn from(text: &str) -> Self {
        text.as_bytes().into()
    }
}

impl From<ErrorMessage> for Vec<u8> {
    fn from(message: ErrorMessage) -> Self {
        message.bytes
    }
}

impl std::ops::Deref for ErrorMessage {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        &self.bytes
    }
}

impl AsRef<[u8]> for ErrorMessage {
    fn as_ref(&self) -> &[u8] {
        &self.bytes
    }
}

/// The bytes alone (the type's documentation).
impl PartialEq for ErrorMessage {
    fn eq(&self, other: &Self) -> bool {
        self.bytes == other.bytes
    }
}

impl Eq for ErrorMessage {}

/// The bytes, as `Id`'s `Debug` writes its.
impl fmt::Debug for ErrorMessage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        DebugBytes(&self.bytes).fmt(f)
    }
}

impl Error {
    fn held(&self) -> &ErrorMessage {
        match self {
            Error::Argv(message) | Error::Input(message) | Error::Search(message) => message,
        }
    }

    /// The message, whatever the kind, as bytes (the rules of [`Error`]).
    pub fn message(&self) -> &[u8] {
        self.held()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:177-264
    /// The exit status with which the `losat` command ends for the same failure. Where NCBI BLAST+
    /// reports the failure it is NCBI BLAST+'s, which follows the part of NCBI BLAST+ that reports
    /// it: for a search, 1 an option's value or an input that the reader refuses, 2 a database
    /// that does not open or a configuration file that does not parse, 3 the engine (also a
    /// `-query_loc` range that is not in the query, a query without letters, or the missing
    /// database of `rpsblast`), 4 out of memory, and 255 any other, such as an `-outfmt` value out
    /// of range or a `-conffile` that does not open; a tool has its own. LOSAT's own refusals have
    /// 1, those that only the library makes included, and so has an error made from text.
    ///
    /// It is 6 for output that is not written: a report that the caller's writer
    /// ([`run`](super::run())) or the file does not take, and a message that the file of
    /// `-logfile` does not take, where NCBI BLAST+ ends well. Where the command aborts because the
    /// file does not take a report (a tabular report among others, as NCBI BLAST+), the error of
    /// [`run_to_file`](super::run_to_file) has -6: a negative value `-N` says that the command is
    /// ended by signal N, as Python's `subprocess` reports it (here SIGABRT).
    ///
    /// It is 0 for a help text alone, where the command does not fail: [`validate`](super::validate)
    /// and the search calls give the text of `-h`, `-help` and `-help-full`, which the command
    /// prints, as an [`Error::Argv`]. A search strategy that ends right after its header, with
    /// which the command ends well without a word, is a refusal of the library's
    /// ([`Search::read_strategy`](super::Search::read_strategy)), 1.
    pub fn exit_status(&self) -> i32 {
        self.held().exit_status()
    }

    /// The message as text, with one U+FFFD per maximal ill-formed subpart
    /// (`String::from_utf8_lossy`); borrowed where every byte is UTF-8. `Display` writes it.
    pub fn to_string_lossy(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(self.message())
    }

    /// The engine's error as the API reports it (`chain_bytes`): a `NativeError`'s bytes as the
    /// command line writes them, other errors without the command line's `Error: ` and newline, the
    /// error and its causes joined by `: ` (anyhow's alternate form), the shape of LOSAT Web ABI v2
    /// (docs/web/abi_v2.md §4).
    /// Its exit status is the command line's (`cli::exit_status`); a failed write of a writer that
    /// the caller gave (`CallersWriteFailure`) has that of the command line's failed write.
    pub(crate) fn search(error: &anyhow::Error) -> Self {
        let status = match CallersWriteFailure::is_in(error) {
            true => crate::cli::NativeError::write_failure().exit,
            false => crate::cli::exit_status(error),
        };
        Error::Search(ErrorMessage::of_run(chain_bytes(error), status))
    }

    /// The error of a run that failed with the exit status `status` after writing `text` to its
    /// standard error: that text, without its last line feeds (`Error::Search`).
    pub(crate) fn written(text: Vec<u8>, status: i32) -> Self {
        Error::Search(ErrorMessage::of_run(without_line_feeds(text), status))
    }

    /// The parser's refusal of a tool's argv after the tool wrote `text`, the refusal's message
    /// last, to its standard error: that text without its last line feeds, as `written`'s
    /// (`Error::Argv`).
    pub(crate) fn written_argv(text: Vec<u8>, status: i32) -> Self {
        Error::Argv(ErrorMessage::of_run(without_line_feeds(text), status))
    }

    /// The error of an argv that NCBI's reader and LOSAT's refusals end (`cli::ArgvError`): the
    /// report of an argument error as the command line writes it to its standard error with the
    /// reader's `-logfile` target (`written_argv`; `validate`'s target is `cerr`), LOSAT's refusal
    /// without `Error: ` and the newline, or the help text that the command line prints in place of
    /// a run.
    pub(crate) fn of_argv(error: crate::cli::ArgvError) -> Self {
        let status = error.exit_status();
        match error {
            crate::cli::ArgvError::Report(text, _) => Error::written_argv(text, status),
            crate::cli::ArgvError::Refused(text) | crate::cli::ArgvError::Printed(text) => {
                Error::Argv(ErrorMessage::of_run(text.into_bytes(), status))
            }
        }
    }
}

// No NCBI counterpart: the writers of the library's callers.
/// The failed write or flush of a report's writer that the caller gave (`run`): the writer's error,
/// whose kind, text and causes it keeps.
#[derive(Debug)]
pub(crate) struct CallersWriteFailure(std::io::Error);

impl CallersWriteFailure {
    /// `error` of the caller's writer, marked. A write that was interrupted is no failure
    /// (`write_all` retries it).
    pub(crate) fn of(error: std::io::Error) -> std::io::Error {
        match error.kind() {
            std::io::ErrorKind::Interrupted => error,
            kind => std::io::Error::new(kind, CallersWriteFailure(error)),
        }
    }

    /// Whether the run's error `error` is such a failure, anywhere in its chain.
    fn is_in(error: &anyhow::Error) -> bool {
        error.chain().any(|cause| {
            cause
                .downcast_ref::<std::io::Error>()
                .and_then(std::io::Error::get_ref)
                .is_some_and(|inner| inner.is::<CallersWriteFailure>())
        })
    }
}

impl fmt::Display for CallersWriteFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

impl std::error::Error for CallersWriteFailure {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.0.source()
    }
}

/// The bytes of `error` in anyhow's alternate form (the error and its causes joined by `: `), with
/// the bytes of each `cli::NativeError` and `NcbiException` of the chain, the text the command
/// line writes: a name that is not UTF-8 keeps its bytes there (line LIB-B), where `{error:#}`
/// would write U+FFFD.
pub(crate) fn chain_bytes(error: &anyhow::Error) -> Vec<u8> {
    let mut bytes = Vec::new();
    // The mark of a format's own error (`local_blast::AloneExact`) is no text of the error: the
    // format's check and the end of a run take it off, and no text is made of it where an error
    // reaches the caller otherwise.
    let causes = error
        .chain()
        .filter(|cause| !cause.is::<super::local_blast::AloneExact>());
    for (at, cause) in causes.enumerate() {
        if at > 0 {
            bytes.extend_from_slice(b": ");
        }
        // A `NativeError`, or an exception of NCBI's that a report's writer raised mid-report
        // (the `-html` links' registry): `CATCH_ALL`'s report of it, as the command line writes
        // it, whichever program wrote the report (`cli::NativeError::caught`).
        if let Some(native) = crate::cli::NativeError::caught(cause) {
            bytes.extend_from_slice(&native.text());
        } else if let Some(exception) = cause.downcast_ref::<crate::ncbi_exception::NcbiException>()
        {
            bytes.extend_from_slice(&exception.what());
        } else {
            bytes.extend_from_slice(cause.to_string().as_bytes());
        }
    }
    bytes
}

/// `bytes` without its last line feeds.
fn without_line_feeds(mut bytes: Vec<u8>) -> Vec<u8> {
    while bytes.last() == Some(&b'\n') {
        bytes.pop();
    }
    bytes
}

/// The error whose text is `error` (`chain_bytes`: with a line end where the command line writes
/// the text as it is, as NCBI's messages, and without one where it is LOSAT's own) after `lines`,
/// the warnings that the run has written before it, as the two come on the command line's standard
/// error: `Error: ` before LOSAT's own, and a line end after it. The error as it is without lines.
/// The one join of the library's and LOSAT Web's errors that hold the lines before them
/// (`web_adapter`).
pub fn after_lines(lines: &[u8], error: Vec<u8>) -> Vec<u8> {
    if lines.is_empty() {
        return error;
    }
    match error.last() {
        Some(b'\n') => [lines, &error].concat(),
        _ => [lines, b"Error: ", &error, b"\n"].concat(),
    }
}

/// The input's error (`Error::Input`) whose text `error` (`chain_bytes`) comes after `lines`, the
/// warnings that the command line has written before it (`after_lines`), without its last line
/// feeds as every `Error::Input`: the one form of `Search::read_strategy`'s errors, those of the
/// strategy's import (`strategy::ImportError::into_error`) and of the reading of its sequences
/// (`InputError::after`). `status` is the error's exit status (`cli::exit_status`).
pub(crate) fn input_after_lines(lines: &[u8], error: Vec<u8>, status: i32) -> Error {
    Error::Input(ErrorMessage::of_run(
        without_line_feeds(after_lines(lines, error)),
        status,
    ))
}

/// The message of an input's error (`Error::Input`): [`chain_bytes`] without the last line feeds.
pub(crate) fn input_message(error: &anyhow::Error) -> ErrorMessage {
    ErrorMessage::of_run(
        without_line_feeds(chain_bytes(error)),
        crate::cli::exit_status(error),
    )
}

/// The text of the message (`to_string_lossy`).
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_string_lossy())
    }
}

/// The kind and the message, the message as `Id`'s `Debug` writes its bytes.
impl fmt::Debug for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (kind, message) = match self {
            Error::Argv(message) => ("Argv", message),
            Error::Input(message) => ("Input", message),
            Error::Search(message) => ("Search", message),
        };
        f.debug_tuple(kind).field(message).finish()
    }
}

impl std::error::Error for Error {}

#[cfg(test)]
#[path = "error_tests.rs"]
mod tests;
