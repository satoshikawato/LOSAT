//! NCBI's application (`CNcbiApplication::AppMain`, c++/src/corelib/ncbiapp.cpp) for the programs
//! that NCBI's application starts and runs: `losat blastdbcmd`, `losat dustmasker`, `losat
//! segmasker`, `losat convert2blastmask`, `losat makembindex` and `losat windowmasker`. Each
//! program is a `Tool` (its name, version, frozen `-help` text; its argument XML is NCBI's) and
//! a body, its `Run`; `run_with` does what NCBI's application does around it,
//! in NCBI's order: the diagnostics of `-logfile`, the words taken before the reader (`-version`,
//! `-conffile`, `-dryrun`), the configuration load, the arguments (`args`, NCBI's
//! `CArgDescriptions`), the usage and the report of an argument error, and LOSAT's refusals of
//! the NCBI C++ Toolkit options that it does not serve.

pub(crate) mod args;
pub(crate) mod files;

use std::cell::RefCell;
use std::ffi::{OsStr, OsString};
use std::io::{Read, Write};

use crate::blastinput::ncbi_environment::{
    log_file, preparse, ApplicationSettings, ApplicationStart, DiagTarget, Preparsed, TextPlace,
};
use crate::report::ostream::StreamEnd;
use crate::report::run_files::{OpenFiles, RunFiles, ToolLog};
use crate::report::serial::encoder::ReplacedChar;

use args::{ArgException, Args, ArgsError};

/// A program run by NCBI's application and argument reader. Its arguments are those of its NCBI
/// `-xmlhelp` XML (`args::arguments` of `program`).
pub(crate) struct Tool {
    /// The program's name (`GetProgramBasename`): the start of its `-version` line, its usage,
    /// its `<program>.ini` and its settings (`ApplicationStart::settings`).
    pub(crate) program: &'static str,
    /// The program's name in LOSAT's refusals (`BLASTDBCMD`).
    pub(crate) refusal_name: &'static str,
    /// NCBI's `-help` text (`CArgDescriptions::PrintUsage` of the descriptions with the details),
    /// frozen. Its part before the details (`REQUIRED ARGUMENTS` or `OPTIONAL ARGUMENTS`) is
    /// the usage that `-h` and the argument errors print (`short_usage`); its synopsis lists the
    /// arguments in the order of the program's `Init` (`args::usage_position`).
    pub(crate) help: &'static str,
    /// The prefix of the program's diagnostics (`SetDiagPostPrefix`), if it sets one.
    pub(crate) post_prefix: Option<&'static str>,
    /// NCBI's version of the program, which the first line of NCBI's `-version` states after its
    /// name and LOSAT's keeps before LOSAT's name and version (`ncbi_version::print`): the BLAST+
    /// release (`wording::NCBI_VERSION`, `2.17.0+`, `CBlastVersion`) for most programs, the
    /// version that the program's application sets otherwise (the maskers' `1.0.0`, rpsbproc's
    /// `0.5.1`, makembindex's package version `2.17.0`).
    pub(crate) ncbi_version: &'static str,
    /// The components of its full versions (`CVersionAPI::AddComponentVersion`; windowmasker's).
    pub(crate) components: &'static [crate::ncbi_version::Component],
    /// NCBI's `-help-full` text where it is not `help` (makeblastdb's, which lists its hidden
    /// `-randomize`), frozen; `None`: `-help-full` writes `help`, as NCBI's programs without a
    /// hidden argument do.
    pub(crate) help_full: Option<&'static str>,
    /// The description that `-h` writes where it is not the one of `help` (rpsbproc's short
    /// description, `SetUsageContext` of its `Init`), frozen: the lines after `DESCRIPTION`, each
    /// with its indentation and line feed (`short_usage`).
    pub(crate) short_description: Option<&'static str>,
    /// What runs in place of `Run` with `-dryrun` (`DryRun`, after `Init`): the work of the
    /// program's `Init` that LOSAT does in its `Run` (makeprofiledb's parameters and files), or
    /// nothing (`None`: exit status 0). The one owner of whether a program on this reader reads
    /// inputs with `-dryrun` (`dispatch::dry_run_reads_inputs`).
    pub(crate) dry_run: Option<Body>,
    /// Whether a text that meets a pipe whose reader has closed it, a post to the file of
    /// `-logfile` (`Diag::write_log_file`) or a write to the standard error itself (`Diag::cerr`,
    /// a post to `cerr`), ends the run there, where SIGPIPE ends NCBI's process
    /// (`Diag::end_at_closed_pipe`; the run's end is a failed write's, exit status 6: Owner
    /// 2026-12-04 Q-RGT-PIPE=A): the programs that PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception
    /// 10 names. Otherwise the failed write is dropped and the run goes on (blast_formatter and the
    /// search programs' reader, whose closed standard error exception 5 names).
    pub(crate) closed_pipe_ends_run: bool,
}

// The frozen `-help` texts of the programs on this reader but blast_formatter (whose text is
// `cli::BLAST_FORMATTER_HELP`), each program's `Tool::help`, beside the reader, whose tests read
// them too (`tool` of `tests/ncbi_args_support/mod.rs`, `dispatch/core_tests/ncbi_app.rs`).

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:907-909
/// The text of `blastdbcmd -help` (NCBI 2.17.0's, `CArgDescriptions::PrintUsage` of the
/// descriptions of `CBlastDBCmdApp::Init`). Its part before `OPTIONAL ARGUMENTS` is the usage
/// that `-h` and the argument errors print.
pub(crate) const BLASTDBCMD_HELP: &str = include_str!("help/blastdbcmd.txt");

// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:76-85
/// The text of `dustmasker -help` (NCBI 2.17.0's, `CArgDescriptions::PrintUsage` of the
/// descriptions of `CDustMaskApplication::Init`, dust_mask_app.cpp:86-117, after `HideStdArgs`:
/// `-logfile`, `-conffile`, `-version` and `-dryrun` are not shown). Its part before
/// `OPTIONAL ARGUMENTS` is the usage that `-h` and the argument errors print.
pub(crate) const DUSTMASKER_HELP: &str = include_str!("help/dustmasker.txt");

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:96-104
/// The text of `segmasker -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`, `-version`
/// and `-dryrun` are hidden. Its part before `OPTIONAL ARGUMENTS` is the usage that `-h` and the
/// argument errors print.
pub(crate) const SEGMASKER_HELP: &str = include_str!("help/segmasker.txt");

// NCBI reference (598d8ae6): c++/src/app/blastdb/convert2blastmask.cpp:141-145
/// The text of `convert2blastmask -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`,
/// `-version-full`, `-xmlhelp` and `-dryrun` are hidden. Its part before `REQUIRED ARGUMENTS`
/// is the usage that `-h` and the argument errors print.
pub(crate) const CONVERT2BLASTMASK_HELP: &str = include_str!("help/convert2blastmask.txt");

/// The text of `makembindex -help` (NCBI 2.17.0's, frozen). Its part before `OPTIONAL
/// ARGUMENTS` is the usage that `-h` and the argument errors print.
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/mkindex_app.cpp:61-69
pub(crate) const MAKEMBINDEX_HELP: &str = include_str!("help/makembindex.txt");

// NCBI reference (598d8ae6): c++/src/app/winmasker/win_mask_app.cpp:76,99-110
/// The text of `windowmasker -help` (NCBI 2.17.0's, `CArgDescriptions::PrintUsage` of the
/// descriptions of `CWinMaskConfig::AddWinMaskArgs` after `HideStdArgs`), frozen. Its part before
/// `OPTIONAL ARGUMENTS` is the usage that `-h` and the argument errors print.
pub(crate) const WINDOWMASKER_HELP: &str = include_str!("help/windowmasker.txt");

/// The text of `makeprofiledb -help` (NCBI 2.17.0's, frozen). Its part before `REQUIRED
/// ARGUMENTS` is the usage that `-h` and the argument errors print.
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:379-484
pub(crate) const MAKEPROFILEDB_HELP: &str = include_str!("help/makeprofiledb.txt");

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:146-340
/// The text of `blastdb_aliastool -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`,
/// `-version-full`, `-xmlhelp` and `-dryrun` are hidden. Its part before `OPTIONAL ARGUMENTS` is
/// the usage that `-h` and the argument errors print.
pub(crate) const BLASTDB_ALIASTOOL_HELP: &str = include_str!("help/blastdb_aliastool.txt");

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:142-252
/// The text of `blastdbcheck -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`,
/// `-version-full`, `-xmlhelp` and `-dryrun` are hidden (the program's own `-logfile` too, which
/// has the standard argument's name). Its part before `OPTIONAL ARGUMENTS` is the usage that `-h`
/// and the argument errors print.
pub(crate) const BLASTDBCHECK_HELP: &str = include_str!("help/blastdbcheck.txt");

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:3829-3834
/// The text of `-h`: the usage and the description of `tool`'s `-help` text (`Tool::help`; its
/// short description in place of the description where the tool has one,
/// `Tool::short_description`), then NCBI's pointer to `-help`. The details start with the
/// mandatory arguments (`REQUIRED ARGUMENTS`, convert2blastmask's) or the optional ones. The
/// description states LOSAT's version (`help_text`).
pub(crate) fn short_usage(tool: &Tool) -> String {
    let help = tool.help;
    let end = ["REQUIRED ARGUMENTS", "OPTIONAL ARGUMENTS"]
        .iter()
        .filter_map(|heading| help.find(heading))
        .min()
        .unwrap_or(help.len());
    const DESCRIPTION: &str = "\nDESCRIPTION\n";
    let usage = match tool.short_description {
        Some(description) => {
            let start = help[..end]
                .find(DESCRIPTION)
                .map_or(end, |at| at + DESCRIPTION.len());
            format!("{}{description}\n", &help[..start])
        }
        None => help[..end].to_string(),
    };
    format!(
        "{}Use '-help' to print detailed descriptions of command line arguments\n",
        help_text(&usage)
    )
}

/// LOSAT's text of NCBI's frozen `-help` text `help`: its description states LOSAT's version
/// (`BLAST database client, version LOSAT 0.2.0`; `wording::losat_text`).
pub(crate) fn help_text(help: &str) -> std::borrow::Cow<'_, str> {
    crate::wording::losat_text(help)
}

/// Where a program's diagnostics go: the target of `-logfile` (`stderr` for `cerr`), and the
/// standard error stream, on which the usage of an argument error is printed.
pub(crate) struct Diag<'a> {
    target: &'a DiagTarget,
    /// When `Some`, `-logfile` names the run's standard output (`ToolLog::Stdout` in a `Receiver`
    /// run): each diagnostic message goes into the run's shared `out` writer as it is posted.
    stdout: Option<&'a dyn Fn(&[u8])>,
    /// When `Some`, flushes the caller's stdout writer (`SharedStdout` or `TiedOut`) before a
    /// `cerr` write (`TextPlace::StandardError`), matching NCBI's `cerr` tie to `cout`.
    tie_stdout: Option<&'a dyn Fn() -> std::io::Result<()>>,
    stderr: &'a mut dyn Write,
    tool: &'static Tool,
    /// A copy of the texts written since `start_record` (`take_record`).
    record: Option<Vec<u8>>,
    /// Whether a write to the standard error failed (NCBI's bad `cerr`,
    /// which takes no later text and whose tie no longer writes standard output first).
    failed: bool,
    /// A write of the run's output met a closed pipe where NCBI's process ended before a text, or
    /// a text to the file of `-logfile` or to the standard error met one (`end_at_closed_pipe`):
    /// no later text is written.
    closed: bool,
    /// A text that meets a closed pipe, at the file of `-logfile` (`write_log_file`) or at the
    /// standard error (`write_stderr`), ends the run: in the programs of exception 10
    /// (`Tool::closed_pipe_ends_run`) until NCBI's process ignores SIGPIPE (`ignore_sigpipe`).
    sigpipe: bool,
    /// The run reported an argument error (`report_arg_exception`, `post_arg_error`), whose exit
    /// status 1 stays where its text met a closed pipe (`argument_error`).
    argument_error: bool,
    /// A write to the file of `-logfile` failed other than at a closed pipe (`write_log_file`):
    /// the run's end reads it (`log_end`).
    log_failed: bool,
}

impl<'a> Diag<'a> {
    /// The diagnostics of `tool` that go to `target` (`stderr` for `cerr`), with the standard error
    /// stream `stderr`. The caller keeps the target for what the program writes after its
    /// arguments.
    pub(crate) fn new(
        target: &'a DiagTarget,
        stderr: &'a mut dyn Write,
        tool: &'static Tool,
    ) -> Self {
        Diag {
            target,
            stdout: None,
            tie_stdout: None,
            stderr,
            tool,
            record: None,
            failed: false,
            closed: false,
            sigpipe: tool.closed_pipe_ends_run,
            argument_error: false,
            log_failed: false,
        }
    }
}

/// A standard error stream that notes a failed write (`Diag::failed`) and one that met a pipe
/// whose reader has closed it (`broken`, `files::ends_like_sigpipe`).
struct Noted<'w> {
    stream: &'w mut dyn Write,
    failed: &'w mut bool,
    broken: bool,
}

impl Noted<'_> {
    fn note<T>(&mut self, result: std::io::Result<T>) -> std::io::Result<T> {
        if let Err(error) = &result {
            *self.failed = true;
            self.broken |= files::ends_like_sigpipe(error);
        }
        result
    }
}

impl Write for Noted<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let written = self.stream.write(buf);
        self.note(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        let flushed = self.stream.flush();
        self.note(flushed)
    }
}

impl Diag<'_> {
    /// Whether diagnostics go to `cerr` itself (no `-logfile`, `-logfile -`, or a file that could
    /// not be opened): `cerr` is tied to `cout`, so streams writing to `cout` flush before each
    /// post. A `-logfile` file (also `/dev/stderr`) is written through a file handle of its own
    /// without the tie, and a library/Web run whose `-logfile` targets the run's stdout
    /// (`self.stdout.is_some()`) has no `cerr` tie either.
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6492,7570-7610
    pub(crate) fn is_cerr(&self) -> bool {
        self.stdout.is_none() && matches!(self.target, DiagTarget::Stderr)
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696 (cited at
    // `report::ostream::Cerr`: `cerr` is tied to `cout`)
    /// NCBI's writes of the run's output before a text that goes to `place`: `cerr` makes the
    /// output's (standard output writes what it holds, a `-out` file the writes that NCBI's buffer
    /// made so far: `report::ostream::tie_standard_output`), the file of `-logfile` the writes
    /// that NCBI's buffer made so far (`sync_report`), nowhere nothing. Whether the text is
    /// written: not where one of those writes met a closed pipe, where NCBI's process ended
    /// (`closed`), nor after; nor where `cerr`'s tie threw (a failed standard output while
    /// blast_formatter's formatter lives: `std::terminate` inside the post's destructor, which the
    /// stream reports at its end, `report::ostream::ReportStream::finish`).
    fn before_text(&mut self, place: TextPlace) -> bool {
        if self.closed {
            return false;
        }
        let made = match place {
            TextPlace::StandardError if !self.failed => {
                let tied = match self.tie_stdout {
                    Some(tie) => tie(),
                    None => Ok(()),
                };
                tied.and_then(|()| crate::report::ostream::tie_standard_output())
            }
            TextPlace::LogFile => crate::report::ostream::sync_report(),
            _ => Ok(()),
        };
        match made {
            Err(error) if files::ends_like_sigpipe(&error) => self.end_at_closed_pipe(),
            Err(error) if crate::report::ostream::is_report_write_failure(&error) => return false,
            _ => {}
        }
        !self.closed
    }

    /// Whether a write to the standard error failed (NCBI's bad `cerr`, whose tie no longer
    /// writes standard output first).
    pub(crate) fn cerr_failed(&self) -> bool {
        self.failed
    }

    /// Whether a write of the run's output met a closed pipe before a text (`before_text`), or a
    /// text to the file of `-logfile` (`write_log_file`) or to the standard error (`write_stderr`)
    /// did: the run ends at once, with LOSAT's text of a failed write and exit status 6
    /// (`write_failure`; PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10, Owner 2026-12-04
    /// Q-RGT-PIPE=A).
    pub(crate) fn closed(&self) -> bool {
        self.closed
    }

    // NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873 (cited at
    // `report::ostream::ends_like_sigpipe`: NCBI keeps SIGPIPE's default action)
    /// NCBI's process ends here by SIGPIPE: no later text (`closed`), and the file streams that
    /// the command line's run drops from here on lose what their buffers hold, as NCBI's ended
    /// process runs no destructor that would write it (`writedb::ofstream::end_at_closed_pipe`:
    /// blastdb_aliastool's GI lists, makeprofiledb's database files).
    fn end_at_closed_pipe(&mut self) {
        self.closed = true;
        crate::writedb::ofstream::end_at_closed_pipe();
    }

    /// Posts one diagnostic line (`LOG_POST`, `ERR_POST`).
    pub(crate) fn post(&mut self, line: &str) {
        self.post_bytes(line.as_bytes());
    }

    /// `post` of a line that is not UTF-8.
    pub(crate) fn post_bytes(&mut self, line: &[u8]) {
        let mut text = line.to_vec();
        text.push(b'\n');
        self.write_text(&text);
    }

    /// Writes `text`, diagnostic lines that end with their line feeds (an NCBI report made by
    /// `crate::ncbi_exception`: `err_post_x`, `NcbiException::report_default_ex`). NCBI's texts
    /// that name NCBI's C++ Toolkit are written in LOSAT's words (`crate::wording::internal_names_bytes`,
    /// `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
    pub(crate) fn write_text(&mut self, text: &[u8]) {
        let text = &*crate::wording::internal_names_bytes(text);
        // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696
        // When `self.stdout` is set (`ToolLog::Stdout`), `-logfile` is `/dev/stdout`, a log file
        // rather than `cerr`, so it does not trigger `cerr`'s tie to `cout`.
        let place = if self.stdout.is_some() {
            TextPlace::LogFile
        } else {
            self.target.place()
        };
        if text.is_empty() || !self.before_text(place) {
            return;
        }
        if let Some(record) = &mut self.record {
            record.extend_from_slice(text);
        }
        if let Some(write) = self.stdout {
            write(text);
            return;
        }
        match place {
            TextPlace::LogFile => self.write_log_file(text),
            TextPlace::StandardError => self.write_stderr(text, true),
            TextPlace::Nowhere => {}
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6683-6697 (the file's handler
    // writes each post at once and ignores what the write returns)
    // NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873 (cited at
    // `report::ostream::ends_like_sigpipe`: NCBI keeps SIGPIPE's default action)
    /// Writes `text` to the file of `-logfile`: a failed write is dropped and the run goes on, as
    /// NCBI's file handler drops it, but the run's end reports it (`log_failed`, `log_end`: exit
    /// status 6 where NCBI's is 0; line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A), except one that
    /// meets a pipe whose reader has closed it, which ends NCBI's process by SIGPIPE at that post.
    /// In the programs of exception 10 (`Tool::closed_pipe_ends_run`; `sigpipe` until
    /// `ignore_sigpipe`) the run ends there (`end_at_closed_pipe`: no later NCBI text, the run's
    /// end is a failed write's, exit status 6, Owner 2026-12-04 Q-RGT-PIPE=A; the program stops
    /// where it looks at `closed` after a post), and the command line's output
    /// streams lose what their buffers hold
    /// (`report::run_files::OpenFiles::end_streams_at_closed_pipe`): NCBI BLAST+ 2.17.0 with
    /// `-logfile /dev/stdout` or `/dev/stderr` on a pipe closed before the start, line RG item T8d
    /// (rpsbproc's own diagnostics, `rpsbproc::Diagnostics`, end so since item T8b).
    fn write_log_file(&mut self, text: &[u8]) {
        if let Err(error) = self.target.try_write_to_file(text) {
            if self.sigpipe && files::ends_like_sigpipe(&error) {
                self.end_at_closed_pipe();
            } else {
                self.log_failed = true;
            }
        }
    }

    /// How the run's writes to the file of `-logfile` ended (`write_log_file`): `Failed` where
    /// one failed other than at a closed pipe.
    pub(crate) fn log_end(&self) -> StreamEnd {
        if self.log_failed {
            StreamEnd::Failed
        } else {
            StreamEnd::Written
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255 (cited at
    // `cli::NativeError::write_failure`)
    /// The end of a run whose output or `-logfile` could not be written
    /// (`report::ostream::StreamEnd::Failed`), or whose text printed in place of its run (`print`:
    /// a version, a help text) could not be, which NCBI's tools end with exit status 0 and no
    /// text, or met a pipe whose reader has closed it (`StreamEnd::Closed`, `closed`), where
    /// SIGPIPE ends NCBI's process: LOSAT's text of a failed write, "BLAST failed to write
    /// output", on the standard error stream itself (as LOSAT's refusals, `refuse`: `-logfile`
    /// does not hide it), and its exit status 6, as the search programs end (line RG's RGCUT-1,
    /// Owner 2026-12-04 Q-RGCUT=A: a failed run never ends with 0; a closed pipe too, Owner
    /// 2026-12-04 Q-RGT-PIPE=A). No text where a write to the standard error failed (`failed`, a
    /// closed pipe there too).
    pub(crate) fn write_failure(&mut self) -> i32 {
        let failure = crate::cli::NativeError::write_failure();
        if !self.failed {
            self.write_stderr(&failure.text(), false);
        }
        failure.exit
    }

    // NCBI reference (598d8ae6): c++/src/connect/ncbi_socket.c:866-873
    /// NCBI's process ignores SIGPIPE from here on (the connection library started: windowmasker's
    /// GenBank loader, `windowmasker::work::start_genbank_loader`): a later text to the file of
    /// `-logfile` or to the standard error that meets a closed pipe is dropped as any failed
    /// write, and the run goes on. A run that is not the command line's process
    /// (`OpenFiles::command_line`: a library run, a run of LOSAT Web) ignores it from the start
    /// (`run_app_target`): no signal ends it, so its caller's writer that returns
    /// [`std::io::ErrorKind::BrokenPipe`] drops the text and the run keeps its own result.
    pub(crate) fn ignore_sigpipe(&mut self) {
        self.sigpipe = false;
    }

    /// Whether the run reported an argument error: a closed pipe that its text met keeps the run's
    /// exit status 1, as the argument errors of the reader keep it (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES
    /// version 1.19; for `-logfile` on the closed pipe, line RG item T8d), where NCBI's process
    /// ended by SIGPIPE.
    pub(crate) fn argument_error(&self) -> bool {
        self.argument_error
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:177-180
    /// `CATCH_ALL`'s report of a `CArgException` that `Run` threw: `Command line argument error:
    /// <message>`, an argument error (`argument_error`).
    pub(crate) fn post_arg_error(&mut self, message: &[u8]) {
        self.argument_error = true;
        self.post_bytes(&[b"Command line argument error: ".as_slice(), message].concat());
    }

    /// Starts keeping a copy of the texts that `write_text` writes (the posts of a read that
    /// NCBI repeats where LOSAT reads once: windowmasker's `-mk_counts`).
    pub(crate) fn start_record(&mut self) {
        self.record = Some(Vec::new());
    }

    /// The texts written since `start_record`, which stops keeping them.
    pub(crate) fn take_record(&mut self) -> Vec<u8> {
        self.record.take().unwrap_or_default()
    }

    // NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:245-246
    // NCBI reference (598d8ae6): c++/src/app/blastdb/convert2blastmask.cpp:229-230
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/mkindex_app.cpp:360-367
    /// Writes `text` to the standard error stream itself (an insertion into `cerr`), not to the
    /// target of `-logfile`: segmasker's and convert2blastmask's report of an exception their `Run`
    /// catches, makembindex's progress; the terminal's where the standard error is the file of
    /// `-logfile` (`ostream::terminal_cerr`). A closed pipe there ends the run (`write_stderr`).
    pub(crate) fn cerr(&mut self, text: &[u8]) {
        if !self.before_text(TextPlace::StandardError) {
            return;
        }
        if crate::report::ostream::terminal_cerr(text).is_some() {
            return;
        }
        self.write_stderr(text, true);
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696 (cited at
    // `report::ostream::Cerr`: `cerr` takes each insertion at once)
    /// Writes `text` to the standard error stream itself (`cerr`, which writes each insertion at
    /// once; the target `Stderr`'s `write_text`), noting a failed write (`failed`). A write that
    /// meets a pipe whose reader has closed it ends NCBI's process by SIGPIPE: in the programs of
    /// exception 10 (`sigpipe`) the run ends there (`end_at_closed_pipe`) where the text is
    /// NCBI's (`ncbi`), not LOSAT's refusal, whose exit status 1 stays (NCBI BLAST+ 2.17.0 with
    /// the standard error a pipe closed before the start and no `-logfile`, line RG item T8c
    /// round 3).
    fn write_stderr(&mut self, text: &[u8], ncbi: bool) {
        let mut stderr = Noted {
            stream: &mut *self.stderr,
            failed: &mut self.failed,
            broken: false,
        };
        DiagTarget::Stderr.write_text(text, &mut stderr);
        if stderr.broken && ncbi && self.sigpipe {
            self.end_at_closed_pipe();
        }
    }

    /// Writes each of `lines` to the standard error stream itself ([`Diag::cerr`]): the lines that
    /// NCBI's build of a database's OID list inserts into `cerr` (`SeqDb::take_cerr`).
    pub(crate) fn cerr_lines(&mut self, lines: Vec<Vec<u8>>) {
        for line in lines {
            self.cerr(&line);
        }
    }

    /// The C++ runtime's text before `std::terminate` aborts NCBI's program
    /// (`report::ostream::TERMINATE_TEXT`): written to the standard error stream itself (C's
    /// `stderr`), not to the target of `-logfile`, without `cerr`'s tie, also after a failed write
    /// of `cerr` (NCBI BLAST+ 2.17.0's blast_formatter with `-logfile` and a failed tabular report:
    /// the text on the standard error, the posts in the file; probes of line RG item T8b merge 3).
    /// Nothing after a closed pipe ended the run (`closed`). The write is `write_stderr`'s, as a
    /// text that is not a post: blast_formatter's closed pipe is exception 5, not 10.
    pub(crate) fn runtime_text(&mut self, text: &[u8]) {
        if self.closed {
            return;
        }
        self.write_stderr(text, false);
    }

    /// LOSAT's refusal: a line on the standard error stream itself, not on the target of
    /// `-logfile` (NCBI has no text for it, and `-logfile /dev/null` must not hide it: as the
    /// searches' refusals, line RG DECISIONS 32), exit status 1, also where the standard error is
    /// a closed pipe (`write_stderr`).
    pub(crate) fn refuse(&mut self, reason: &str) -> i32 {
        if self.before_text(TextPlace::StandardError) {
            self.write_stderr(format!("Error: {reason}\n").as_bytes(), false);
        }
        1
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1175-1177
    /// An `ERR_POST` of an `Error` with `message` inside `Run`: the severity, the prefix of the
    /// application (`Tool::post_prefix`), the message.
    pub(crate) fn err_post(&mut self, message: &str) {
        self.err_post_bytes(message.as_bytes());
    }

    /// An `ERR_POST` of a `Warning` with `message` inside `Run`: as `err_post`, of severity
    /// `Warning`.
    pub(crate) fn warning_post(&mut self, message: &str) {
        self.write_text(&crate::ncbi_exception::post_line(
            crate::ncbi_exception::Severity::Warning,
            None,
            self.tool.post_prefix,
            message.as_bytes(),
        ));
    }

    /// `err_post` of a message that is not UTF-8.
    pub(crate) fn err_post_bytes(&mut self, message: &[u8]) {
        self.write_text(&crate::ncbi_exception::error_post_line(
            None,
            self.tool.post_prefix,
            message,
        ));
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1175-1177
    /// NCBI's warning of a UTF8String that its read of a header record took for a VisibleString
    /// (`seqid::ber::utf8_string_warning` of the member `path`), with the application's prefix:
    /// blastdbcmd's post level shows it (NCBI 2.17.0, probe RG-T5d review u01-u06); the
    /// maskers read the record without it (`seqmasks_io::bdb_reader`).
    pub(crate) fn post_utf8_string(&mut self, path: &str) {
        self.write_text(&crate::seqid::ber::utf8_string_warning(
            self.tool.post_prefix,
            path,
        ));
    }

    /// The posts of the bytes that NCBI's object stream replaced while it wrote an object
    /// (`ReplacedChar`: an `ERR_POST_X` of subcode 7 with a message, of error code 803 for each
    /// byte, as `Error: (803.7) <prefix> <message>`).
    pub(crate) fn post_replaced(&mut self, replaced: &[ReplacedChar]) {
        for byte in replaced {
            debug_assert!(!byte.trace.is_empty(), "a byte replaced through `Traced`");
            self.write_text(&byte.post(self.tool.post_prefix));
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:704-710
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiexpt.cpp:274-285
    /// A `CArgException` that the program's `Run` throws (`files::open_input_file`,
    /// `Args::output_file`): the application adds `Application's execution failed` to it and
    /// reports it as an argument error, after the usage; exit status 1.
    pub(crate) fn run_arg_exception(&mut self, error: ArgException) -> i32 {
        self.report_arg_exception(&error, Some("Application's execution failed"))
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:675-690
    /// A `CArgException` that the program's `Init` throws (makeprofiledb's `AsInputFile`,
    /// `AsOutputFile`): reported as the reader's argument errors are, without a backlog; exit
    /// status 1.
    pub(crate) fn init_arg_exception(&mut self, error: ArgException) -> i32 {
        self.report_arg_exception(&error, None)
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1086-1112
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:7877-7888
    // With `eDPF_Severity` alone each exception of the chain is posted as `Error: <text>`, oldest
    // first, then the title's line, `Error: ` and the empty title, ` (CArgException::<code>) `
    // and the text of the newest exception that has its main text: the one the reader threw (a
    // backlog has none).
    /// NCBI's report of the argument error `error` (the backlog `backlog` added, when `Run`
    /// threw it): the usage, the line of `=` and the posts; exit status 1. Its callers are the
    /// reader's entry, `read`, and `run_arg_exception`.
    fn report_arg_exception(&mut self, error: &ArgException, backlog: Option<&str>) -> i32 {
        self.argument_error = true;
        if error.code != "eNoValue" {
            // One write of the usage and the line of `=`: a caller's writer that fails keeps the
            // whole text (`api::tools`'s record of the diagnostics), as `write!`'s pieces would not.
            let mut text = short_usage(self.tool);
            // The diagnostics of a `-logfile` go to a stream that is not `cerr`: NCBI then says
            // where they are.
            if !self.is_cerr() {
                text.push_str(
                    "Error in command-line arguments. See error logs for more details.\n",
                );
            }
            text.push_str(&"=".repeat(72));
            text.push_str("\n\n");
            if self.before_text(TextPlace::StandardError) {
                self.write_stderr(text.as_bytes(), true);
            }
        }
        let messages = error.messages.iter().map(Vec::as_slice);
        for message in messages.chain(backlog.map(str::as_bytes)) {
            self.post_bytes(&[b"Error: ".as_slice(), message].concat());
        }
        // NCBI's `Error:  (CArgException::<code>) <message>`, in LOSAT's words (`crate::wording`:
        // without the class and code, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
        self.post_bytes(&[b"Error:  ".as_slice(), error.message()].concat());
        1
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:247-250
/// A reader error that `CATCH_ALL` of a program's `Run` reports (blastdbcmd, blastdb_aliastool):
/// NCBI's own (`SeqDbError::ncbi_message`) as `BLAST Database error: <text>` with exit status 2,
/// another exception of NCBI's (`SeqDbError::ncbi_exception`: an alias file's value that does not
/// convert) as `Error: <what()>` with exit status 255, else LOSAT's refusal in the program's name.
pub(crate) fn database_error(diag: &mut Diag, error: crate::seqdb::SeqDbError) -> i32 {
    if let Some(exception) = error.ncbi_exception() {
        diag.post_bytes(&[b"Error: ".as_slice(), &exception.what()].concat());
        return 255;
    }
    match error.ncbi_message() {
        Some(text) => {
            diag.post_bytes(&[crate::wording::DATABASE_ERROR.as_bytes(), b" ", &text].concat());
            2
        }
        None => {
            let program = diag.tool.refusal_name;
            diag.refuse(&crate::blastinput::database::losat_reader_error(
                &error, program,
            ))
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:926-1015 (the version words, cited at
// `preparse`)
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:2856-2932 (the reader's help words, cited
// at `args::parse_in`)
/// What a run of `tool` with `words` (the arguments after the program's name) prints in place of
/// its run, as `run_app_target` prints it: `"version"` for a version word (`preparse`), which
/// NCBI's application reads before the configuration and the arguments; `"help"` where the
/// argument reader stops at a help word (`-h`, `-help`, `-help-full`, `-xmlhelp`), the words
/// before it read as the reader reads them (`-out -help` names the file `-help`); `None` for words
/// that run or that the reader refuses. Read from the words alone, without the run's files: the
/// configuration (`-conffile`, `<program>.ini`) is loaded after the version words and before the
/// reader, so a run whose configuration fails (a `-conffile` that it does not find, exit status
/// 255; a registry file that does not read, exit status 2) ends with that error where this says
/// `"help"` (review of line WQA WSR-B2, F5: `-conffile missing.ini -help`, NCBI 2.17.0 and the run
/// alike). LOSAT Web's *start* of a tool's argv (`web_adapter::tool_prints`; line WQA WSR-B2,
/// 2026-12-01): no tool of LOSAT Web has an `fPreOpen` argument, so the reading opens no file.
pub(crate) fn prints(tool: &Tool, words: &[OsString]) -> Option<&'static str> {
    let words = match preparse(words) {
        Preparsed::Version(_) => return Some("version"),
        Preparsed::Words { words, .. } => words,
    };
    match args::parse_in(tool, &words, &OpenFiles::disk()) {
        Err(ArgsError::Usage | ArgsError::Help | ArgsError::HelpFull | ArgsError::XmlHelp) => {
            Some("help")
        }
        Ok(_) | Err(ArgsError::Invalid(_)) => None,
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:685-697
// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1086-1112 (cited at
// `Diag::report_arg_exception`)
/// NCBI's reader of `tool`'s arguments `words` (`args::reading`, the words that the application
/// leaves to it: `ncbi_environment::preparse`), opened in the run's files `files`
/// (`args::Reading::open`), with what NCBI's application writes for each outcome; the arguments,
/// or the exit status of the command line that the reader ends. The one producer of these bytes
/// for every caller of the reader. The reading is `checked` where the `-logfile` check of the run
/// made it (`log_inputs::check_disk_logfile_with`, of the same words), so that the run
/// reads its arguments once.
///
/// - `-h`: the short usage (`short_usage`) on `out`, exit status 0.
/// - `-help` and `-help-full`: the program's `-help` text (`help_text`; `-help-full` the text of
///   `Tool::help_full` where the program has one) on `out`, exit status 0.
/// - `-xmlhelp`: NCBI's XML of the program's arguments on `out`, made by `xml_help` (the
///   command line's; LOSAT's XML leaves out the arguments that LOSAT refuses,
///   `ncbi_app::args::refusal`, `cli::xml_help_text`), exit status 0; a caller without it (the
///   library API) refuses the word (`ReadEnd::Refused`: `cli::xml_help_refusal`, line RG DECISIONS
///   E2x-1).
/// - An argument error (`ArgException`): on `diag`'s standard error, the short usage, then, when
///   the diagnostics go to the file of `-logfile`, the line `Error in command-line arguments. See
///   error logs for more details.`, then a line of 72 `=` and an empty line; then NCBI's posts of
///   the exception on `diag`'s target (the file of `-logfile`, else the standard error): `Error:
///   <message>` for each message of the chain, oldest first, and `Error:  <message>` of the
///   exception's own (`Diag::report_arg_exception`); exit status 1.
///
/// A help text that cannot be written on `out` ends the run as a failed write (`print`: exit
/// status 6, where NCBI's programs drop it, line RG's RGCUT-1); a failed write of an argument
/// error's report is dropped, as NCBI's programs drop a failed write to `cerr`.
pub(crate) fn read(
    tool: &'static Tool,
    words: &[OsString],
    out: &mut dyn Write,
    diag: &mut Diag,
    xml_help: Option<fn(&str) -> Option<String>>,
    files: &OpenFiles,
    checked: Option<args::Reading>,
) -> Result<Args, ReadEnd> {
    let reading = checked.unwrap_or_else(|| args::reading(tool, words, files));
    debug_assert_eq!(
        reading.program(),
        tool.program,
        "the reading of another program"
    );
    let text = match reading.open(files) {
        Ok(args) => return Ok(args),
        Err(ArgsError::Usage) => short_usage(tool),
        Err(ArgsError::Help) => help_text(tool.help).into_owned(),
        Err(ArgsError::HelpFull) => help_text(tool.help_full.unwrap_or(tool.help)).into_owned(),
        Err(ArgsError::XmlHelp) => match xml_help.and_then(|xml| xml(tool.program)) {
            Some(xml) => xml,
            None => {
                return Err(ReadEnd::Refused(crate::cli::xml_help_refusal(
                    tool.refusal_name,
                )))
            }
        },
        // `eNoValue` (which prints no usage) is not raised by the reader.
        Err(ArgsError::Invalid(error)) => {
            return Err(ReadEnd::Exit(diag.report_arg_exception(&error, None)));
        }
    };
    Err(match print(out, text.as_bytes(), diag) {
        0 => ReadEnd::Exit(0),
        status => ReadEnd::WriteFailed(status),
    })
}

/// Prints `text` in place of the run (`cli::print`: a version, a help text) on `out`; the run's
/// exit status: 0, or where the write failed the end of a failed write on `diag`
/// (`Diag::write_failure`, exit status 6).
pub(crate) fn print(out: &mut dyn Write, text: &[u8], diag: &mut Diag) -> i32 {
    match crate::cli::print(out, text) {
        Ok(()) => 0,
        Err(_) => diag.write_failure(),
    }
}

/// How a read of the arguments (`read`) ends where it gives none.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum ReadEnd {
    /// The run ends with this exit status: `read` has written what NCBI writes (the help on the
    /// standard output, an argument error's report).
    Exit(i32),
    /// The text printed in place of the run (the help, the XML) could not be written on `out`:
    /// the run ends with this exit status, the end of a failed write that `print` wrote on the
    /// diagnostics (`Diag::write_failure`).
    WriteFailed(i32),
    /// LOSAT's refusal of a word that the caller does not run (`-xmlhelp` in the library API),
    /// not written: the caller writes it as its refusals (`Diag::refuse` on the command line).
    Refused(String),
}

/// Runs `tool` with `words` (the command line after `losat <program>`), after the command line's
/// application start `start` of `tool`, and its body `body` on the process's standard streams,
/// with its `-logfile` check `log_check` (`LogCheck`); the exit status.
pub(crate) fn run(
    tool: &'static Tool,
    words: &[OsString],
    start: &ApplicationStart,
    body: Body,
    log_check: LogCheck,
) -> i32 {
    // The process's standard output without Rust's buffer (`cli::standard_output`): the
    // writers' stream states (`OutputFile`, blastdbcmd's `-metadata`) drop a failed write's bytes
    // and write nothing after it, as NCBI's streams do.
    let mut out = crate::cli::standard_output();
    let stderr = std::io::stderr();
    let mut err = stderr.lock();
    debug_assert_eq!(
        start.program(),
        tool.program,
        "the start of another program"
    );
    let status = run_app(
        tool,
        words,
        (&mut std::io::stdin(), &mut out, &mut err),
        (body, log_check),
        // The command line's `-xmlhelp`: NCBI's XML without any refused arguments (none of the
        // `ncbi_app` programs refuses an argument by name or at the run, `ncbi_xmlhelp_tests`).
        (start, Some(crate::cli::xml_help_text)),
        &RunFiles::Disk,
        true,
    );
    let _ = out.flush();
    let _ = err.flush();
    status
}

/// A program's `Run`: it gets the arguments, the application's settings, the standard input
/// (`files::Cin`, what an `eInputFile` argument `-` reads: `files::open_input_file`), the
/// standard output and the diagnostics, and returns the exit status.
pub(crate) type Body = fn(
    args: &Args,
    settings: &ApplicationSettings,
    input: &mut files::Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32;

/// A program's `-logfile` check, which the run calls first (`run_app_files`): the target of the
/// `-logfile` value `name` in the run's files (`OpenFiles::log_target`), or `Err` with LOSAT's
/// refusal reason, also where `-logfile` names a file that the run of the program with the words
/// and the start reads; with the target, the check's reading of the arguments, which the run
/// opens (`read`; `None` where the check read none). The program gives it: the files that a run
/// reads are the programs' (`log_inputs::tool_log_target`).
pub(crate) type LogCheck = fn(
    files: &OpenFiles,
    words: &[OsString],
    start: &ApplicationStart,
    name: Option<&OsStr>,
) -> Result<(ToolLog, Option<args::Reading>), String>;

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:413-424 (`x_TryInit` loads the
// configuration before the arguments are read; cited at `ApplicationStart`)
/// The run of `tool` with `words`, its standard input `input`, its output on `out` and its
/// errors on `err`; the exit status. The library API's run, which runs NCBI's application start
/// of this process as the command line's entry does (`ApplicationStart::of_process`).
///
/// The order is NCBI's: the diagnostic file of `-logfile` is opened first (append; stderr when
/// it cannot be opened), then `-version` and the full versions are read (the first one is
/// printed, in the library API too, whatever the bytes of the other words, `ncbi_version::print`),
/// then the configuration is loaded (the file of `-conffile` in place of `<program>.ini`; its
/// messages go where the diagnostics go; a `<program>.ini` that NCBI reports as malformed ends the
/// run with exit status 2: g_reg probes `o2`, `inibad_null`), then the arguments (`read`, which
/// writes what NCBI writes for a help word and an argument error); `-xmlhelp`, whose XML only the
/// command line writes, is refused where the reader takes it. `-dryrun` ends the run with exit
/// status 0 after the arguments and the settings. Then `body` runs, which reads each value that
/// is not ASCII by its bytes (`Args::bytes`).
/// The program's check of `-logfile` (`log_check`, `LogCheck`) runs before its file is opened.
pub(crate) fn run_with(
    tool: &'static Tool,
    words: &[OsString],
    input: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
    body: Body,
    log_check: LogCheck,
) -> i32 {
    let start = ApplicationStart::of_process(tool.program, words);
    run_app(
        tool,
        words,
        (input, out, err),
        (body, log_check),
        (&start, None),
        &RunFiles::Disk,
        false,
    )
}

/// `run_with` of a run whose files (`-logfile`, the files that the program opens by name for
/// writing) go to `files`, and which writes NCBI's XML of `-xmlhelp` as the command line does:
/// LOSAT Web's run of a tool (`web_adapter::run_windowmasker`, line NP WW3a, 2026-11-22), which
/// reads its input files in the run's working directory and gives the files that it writes to its
/// host (`RunFiles::Receiver`).
pub(crate) fn run_in(
    tool: &'static Tool,
    words: &[OsString],
    files: &RunFiles,
    (input, out, err): (&mut dyn Read, &mut dyn Write, &mut dyn Write),
    body: Body,
    log_check: LogCheck,
) -> i32 {
    let start = ApplicationStart::of_process(tool.program, words);
    run_app(
        tool,
        words,
        (input, out, err),
        (body, log_check),
        (&start, Some(crate::cli::xml_help_text)),
        files,
        false,
    )
}

/// Shared stdout state for a `Receiver` tool run whose `-logfile` is `/dev/stdout`
/// (`ToolLog::Stdout`): models NCBI's 4 KiB pipe `cout` buffer (`NcbiBuffer`) so bytes inserted
/// into `cout` (`-out -`) stay buffered until NCBI's write point or process exit while
/// `-logfile /dev/stdout` messages land directly on the underlying writer, matching CLI ordering.
struct SharedStdout<'b> {
    out: &'b mut dyn Write,
    held: Vec<u8>,
    buffer: crate::cli::NcbiBuffer,
}

impl SharedStdout<'_> {
    fn write_log(&mut self, text: &[u8]) {
        let _ = self.out.write_all(text);
    }

    fn flush_held(&mut self) -> std::io::Result<()> {
        self.buffer.flush();
        if !self.held.is_empty() {
            self.out.write_all(&self.held)?;
            self.held.clear();
        }
        self.out.flush()
    }
}

/// A shared standard-output writer for a `Receiver` tool run whose `-logfile` is `/dev/stdout`
/// (`ToolLog::Stdout`): both the tool's `out` and its `Diag` reach the same stream (`run_app`)
/// without changing `RunFiles::Disk`, with `out` buffered by NCBI's `Cout` model.
struct SharedOut<'a, 'b>(&'a RefCell<SharedStdout<'b>>);

impl Write for SharedOut<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let mut state = self.0.borrow_mut();
        let before = state.buffer;
        state.buffer.sputn(buf.len(), buf);
        let kept = state.buffer.held();
        if kept == before.held() + buf.len() {
            state.held.extend_from_slice(buf);
        } else {
            let written = buf.len() - kept;
            if !state.held.is_empty() {
                let SharedStdout { out, held, .. } = &mut *state;
                out.write_all(held)?;
                held.clear();
            }
            if written > 0 {
                state.out.write_all(&buf[..written])?;
            }
            state.held.extend_from_slice(&buf[written..]);
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().flush_held()
    }
}

/// Shared state of [`TiedOut`]: the caller's writer and whether any non-empty write has occurred
/// since the last flush (matching NCBI's `basic_filebuf::sync`, which makes no write when empty).
struct TiedState<'b> {
    out: &'b mut dyn Write,
    dirty: bool,
}

impl TiedState<'_> {
    fn flush_if_dirty(&mut self) -> std::io::Result<()> {
        if !self.dirty {
            return Ok(());
        }
        self.dirty = false;
        self.out.flush()
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696
/// A caller's standard-output writer wrapped in a `RefCell` so `Diag::before_text` can flush it
/// before a `cerr` write (`TextPlace::StandardError`) in a library run, matching NCBI's `cerr` tie
/// to `cout` without flushing on every insertion.
struct TiedOut<'a, 'b>(&'a RefCell<TiedState<'b>>);

impl Write for TiedOut<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let mut state = self.0.borrow_mut();
        let n = state.out.write(buf)?;
        if n > 0 {
            state.dirty = true;
        }
        Ok(n)
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        let mut state = self.0.borrow_mut();
        state.out.write_all(buf)?;
        if !buf.is_empty() {
            state.dirty = true;
        }
        Ok(())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let mut state = self.0.borrow_mut();
        let n = state.out.write_vectored(bufs)?;
        if n > 0 {
            state.dirty = true;
        }
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().flush_if_dirty()
    }
}

/// The run of `run`, `run_with` and `run_in` after the application start `start`, with the writer
/// of NCBI's XML of `-xmlhelp` that the command line's `run` has (`xml_help`); the library API's
/// run has none and refuses `-xmlhelp` (`cli::xml_help_refusal`, line RG DECISIONS E2x-1), so the
/// library does not carry the XML. The run's files go to `files`: the file of `-logfile` and the
/// files that the program opens by name (`Args::files`), through the run's `OpenFiles`.
/// `command_line`: the run is the command line's process (`run`), whose standard output and `-out`
/// are NCBI's streams tied to its standard error (`OpenFiles::of_command_line`).
fn run_app(
    tool: &'static Tool,
    words: &[OsString],
    (input, out, err): (&mut dyn Read, &mut dyn Write, &mut dyn Write),
    (body, log_check): (Body, LogCheck),
    (start, xml_help): (&ApplicationStart, Option<fn(&str) -> Option<String>>),
    run_files: &RunFiles,
    command_line: bool,
) -> i32 {
    // The files that the run opens by name, which end when the run ends (`OpenFiles`), with the
    // run's command line (`OpenFiles::cmdline_args`): the process's, or LOSAT Web's words.
    let files = OpenFiles::new(run_files);
    let files = if command_line {
        files.of_command_line()
    } else if matches!(run_files, RunFiles::Receiver(_)) {
        files.with_words(tool.program, words)
    } else {
        files
    };
    let status = run_app_files(
        tool,
        words,
        (input, out, err),
        (body, log_check),
        (start, xml_help),
        &files,
    );
    drop(files);
    // A receiver gets the run's files (or their ends) when the run ends (`RunFiles::end`), which
    // keeps every file it gets (`ncbi_app`'s receivers: LOSAT Web's streams of a tool's files).
    let _ = run_files.end();
    status
}

/// `run_app` with the run's files `files`, whose `-logfile` the program's check `log_check`
/// reads first (`LogCheck`).
fn run_app_files(
    tool: &'static Tool,
    words: &[OsString],
    (input, out, err): (&mut dyn Read, &mut dyn Write, &mut dyn Write),
    (body, log_check): (Body, LogCheck),
    (start, xml_help): (&ApplicationStart, Option<fn(&str) -> Option<String>>),
    files: &OpenFiles,
) -> i32 {
    let command_line = files.command_line();
    match log_check(files, words, start, log_file(words)) {
        Err(reason) => {
            let mut diag = Diag::new(&DiagTarget::Stderr, err, tool);
            diag.refuse(&crate::seqmasks_io::run::unsupported(
                &reason,
                tool.refusal_name,
            ))
        }
        Ok((ToolLog::Target(target), checked)) => {
            if command_line {
                run_app_target(
                    tool,
                    (words, checked),
                    (input, out, err),
                    body,
                    (start, xml_help),
                    files,
                    (target, None, None),
                )
            } else {
                let shared = RefCell::new(TiedState { out, dirty: false });
                let tie_stdout = || shared.borrow_mut().flush_if_dirty();
                let mut tied_out = TiedOut(&shared);
                run_app_target(
                    tool,
                    (words, checked),
                    (input, &mut tied_out, err),
                    body,
                    (start, xml_help),
                    files,
                    (target, None, Some(&tie_stdout)),
                )
            }
        }
        Ok((ToolLog::Stdout, checked)) => {
            let files = files.clone().with_tool_log_stdout();
            let shared = RefCell::new(SharedStdout {
                out,
                held: Vec::new(),
                buffer: crate::cli::NcbiBuffer::new(crate::cli::NcbiStdio::caller()),
            });
            let write_stdout = |text: &[u8]| {
                shared.borrow_mut().write_log(text);
            };
            let tie_stdout = || shared.borrow_mut().flush_held();
            let mut shared_out = SharedOut(&shared);
            let status = run_app_target(
                tool,
                (words, checked),
                (input, &mut shared_out, err),
                body,
                (start, xml_help),
                &files,
                (DiagTarget::Stderr, Some(&write_stdout), Some(&tie_stdout)),
            );
            let _ = shared_out.flush();
            status
        }
    }
}

/// The body of `run_app` once the `-logfile` target (and optional shared stdout writer for
/// `ToolLog::Stdout`) has been set up, with the reading of the arguments that the `-logfile` check
/// made (`checked`, which `read` opens; `None` where the check read none).
fn run_app_target<'a>(
    tool: &'static Tool,
    (words, checked): (&[OsString], Option<args::Reading>),
    (input, out, err): (&mut dyn Read, &mut dyn Write, &'a mut dyn Write),
    body: Body,
    (start, xml_help): (&ApplicationStart, Option<fn(&str) -> Option<String>>),
    files: &OpenFiles,
    (target, stdout, tie_stdout): (
        DiagTarget,
        Option<&'a dyn Fn(&[u8])>,
        Option<&'a dyn Fn() -> std::io::Result<()>>,
    ),
) -> i32 {
    let mut diag = Diag::new(&target, err, tool);
    // A library run or a run of LOSAT Web is no process that SIGPIPE ends: a closed pipe at its
    // caller's diagnostics writer drops the text, and the run keeps its own result.
    if !files.command_line() {
        diag.ignore_sigpipe();
    }
    diag.stdout = stdout;
    diag.tie_stdout = tie_stdout;
    let (words, dryrun) = match preparse(words) {
        // `-version` and the full versions (`ncbi_version::print`, line RG item E3), before the
        // arguments are read, whatever their bytes.
        Preparsed::Version(request) => {
            let text = crate::ncbi_version::print(request, tool);
            return print(out, text.as_bytes(), &mut diag);
        }
        Preparsed::Words { words, dryrun, .. } => (words, dryrun),
    };
    // The configuration (the file of `-conffile` in place of `<program>.ini`,
    // `ApplicationStart::of_process`). Its messages are posts of the run (`Diag::write_text`):
    // the first that meets a closed pipe at the file of `-logfile` ends NCBI's process there
    // (`Diag::closed`; NCBI BLAST+ 2.17.0 dustmasker, segmasker, windowmasker and
    // convert2blastmask with a malformed or missing `-conffile`, line RG item T8d). The replay
    // goes to `cerr` only in the search programs (`replays_to_stderr`), which do not run here.
    let loaded = match stdout {
        Some(write) => {
            let mut buf = Vec::new();
            let outcome = start.write_config_load(&mut DiagTarget::Stderr, &mut buf);
            if !buf.is_empty() {
                write(&buf);
            }
            outcome
        }
        None => start.config_load(&mut |text, _| diag.write_text(text)),
    };
    if diag.closed() {
        return diag.write_failure();
    }
    match loaded {
        Ok(None) => {}
        Ok(Some(status)) => return status,
        Err(reason) => return diag.refuse(&reason),
    }
    // NCBI's XML, which the command line's run writes (`cli::xml_help_text`); the library API
    // writes none.
    let args = match read(tool, &words, out, &mut diag, xml_help, files, checked) {
        Ok(args) => args,
        Err(ReadEnd::Exit(status) | ReadEnd::WriteFailed(status)) => return status,
        Err(ReadEnd::Refused(reason)) => return diag.refuse(&reason),
    };
    let settings = match start.settings() {
        Ok(settings) => settings,
        Err(reason) => return diag.refuse(&reason),
    };
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:705-707 (cited at
    // `dispatch::main_entry`: blastdbcmd and dustmasker keep the default `DryRun`, which returns 0
    // after the arguments have passed their definitions; LOSAT refuses the settings it refuses
    // in a run first). NCBI BLAST+ 2.17.0 dustmasker: `-in missing.fa -dryrun` and
    // `-infmt blastdb -in missing -dryrun` give exit status 0 and no output.
    // The file streams of the run (makeprofiledb's database and RPS files, blastdb_aliastool's
    // lists) note a failed write in its notes, which its end reads (`finish_streams`).
    let _run = files.enter_run();
    let status = if dryrun {
        match tool.dry_run {
            Some(init) => init(
                &args.with_files(files),
                &settings,
                &mut files::Cin::new(input),
                out,
                &mut diag,
            ),
            None => 0,
        }
    } else {
        body(
            &args.with_files(files),
            &settings,
            &mut files::Cin::new(input),
            out,
            &mut diag,
        )
    };
    // NCBI's arguments close the program's output streams after `Run` and its texts (the `-out`
    // file's buffer is written then, standard output's at the exit). Where a write of them met a
    // closed pipe, NCBI's process ended there by SIGPIPE (exit status 141). Where a text met it
    // (`Diag::closed`), NCBI's process ended before its streams' end: their buffers' bytes are
    // lost. Where a write of an output or of `-logfile` failed otherwise, which NCBI's tools never
    // read (exit status 0), a run that ended well ends with LOSAT's text of a failed write, exit
    // status 6 (`Diag::write_failure`; line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A); a closed
    // pipe ends so too, the status of the run after it aside, as the search programs end
    // (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10; Owner 2026-12-04 Q-RGT-PIPE=A).
    let mut end = if diag.closed() {
        files.end_streams_at_closed_pipe()
    } else {
        files.finish_streams()
    };
    if let Err(error) = out.flush() {
        end = end.and(if files::ends_like_sigpipe(&error) {
            StreamEnd::Closed
        } else {
            StreamEnd::Failed
        });
    }
    match end.and(diag.log_end()) {
        StreamEnd::Failed if status == 0 => diag.write_failure(),
        StreamEnd::Closed if !diag.argument_error() => diag.write_failure(),
        _ => status,
    }
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
