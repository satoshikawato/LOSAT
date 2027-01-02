//! The tools of the command line besides the searches: `makeblastdb` builds a BLAST database,
//! `blastdbcmd` reads one, `dustmasker` masks the low-complexity regions of nucleotide
//! sequences and `segmasker` those of protein sequences, `windowmasker` masks the over-represented
//! regions of nucleotide sequences by a counts file, `convert2blastmask` turns the lower case
//! letters of FASTA input into masking information, `makembindex` writes the megablast index
//! of a BLAST database or of FASTA input, `makeprofiledb` builds a database of profiles,
//! `blastdb_aliastool` writes alias files and binary id lists, `blastdbcheck` checks BLAST
//! databases, `blast_formatter` writes the reports of a BLAST archive (`-outfmt 11`) again, and
//! `rpsbproc` writes the conserved domains, superfamilies and sites of an rpsblast or rpstblastn
//! result. They take the command line's words, read the caller's reader where the command line
//! reads its standard input, and write what it writes, to the caller's writers; none touches the
//! process's standard streams.
//!
//! NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1360-1363
//! NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1295-1298
//! NCBI reference (598d8ae6): c++/src/app/dustmasker/main.cpp:39-42
//! NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:265-272
//! NCBI reference (598d8ae6): c++/src/app/winmasker/main.cpp:39-42
//! NCBI reference (598d8ae6): c++/src/app/blastdb/convert2blastmask.cpp:259-263
//! NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/main.cpp:51-54
//! NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1920-1923
//! NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:704-707
//! NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1555-1559
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:588-592
//! NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/rpsbproc_main.cpp:1853-1871
#![warn(missing_docs, unused)]

use std::ffi::OsString;
use std::io::{self, Read, Write};

use std::sync::{Arc, Mutex};

use super::error::Error;
use crate::blastinput::ncbi_environment::{
    log_file, preparse, special_log_target, ApplicationStart, DiagTarget, Preparsed,
};
use crate::cli::Commands;
use crate::ncbi_app::library::LibraryTool;
use crate::report::run_files::{OpenFiles, RunFiles, ToolLog};
use crate::writedb::makeblastdb;
use crate::writedb::time::LocalTime;
use crate::writedb::Platform;

/// The caller's stream of a tool's diagnostics, which keeps what the tool writes there: a tool
/// writes its failure there, and that text without its last newlines is the error's message, also
/// where the caller's writer fails.
struct Recorded<'a> {
    writer: &'a mut dyn Write,
    bytes: Vec<u8>,
}

impl Write for Recorded<'_> {
    /// Keeps the bytes that the caller's writer takes, and the whole `buffer` where it takes none
    /// (an error, or nothing written): the command line's standard error would hold them, and
    /// `write_all` gives them up there. An interrupted write keeps nothing, as `write_all` writes
    /// the buffer again.
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        let result = self.writer.write(buffer);
        let kept = match &result {
            Ok(written) if *written > 0 => &buffer[..*written],
            Err(error) if error.kind() == io::ErrorKind::Interrupted => &[],
            _ => buffer,
        };
        self.bytes.extend_from_slice(kept);
        result
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

/// The result of a tool that ended with `status` after writing `diagnostics`: their bytes, as the
/// command line writes them to its standard error (`Error::written`).
fn outcome(status: i32, diagnostics: Vec<u8>) -> Result<(), Error> {
    if status == 0 {
        return Ok(());
    }
    Err(Error::written(diagnostics))
}

/// A tool's run of one command line: the words after the program name, its standard input, output
/// and error; the exit status (each tool's `run_with`).
type Run = fn(&[OsString], &mut dyn Read, &mut dyn Write, &mut dyn Write) -> i32;

/// Runs a tool with the words `argv` and gives the result of its exit status and diagnostics
/// (`outcome`).
fn run_tool(
    run: Run,
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    let words: Vec<OsString> = argv.iter().map(OsString::from).collect();
    let mut recorded = Recorded {
        writer: diagnostics,
        bytes: Vec::new(),
    };
    let status = run(&words, input, output, &mut recorded);
    outcome(status, recorded.bytes)
}

/// LOSAT's refusal `reason` in a tool's run, written to its diagnostics as the command line's
/// `main` writes it (`Error: ` and the reason; exit status 1 there), and the error of what the
/// run wrote (`outcome`), as the tools of `ncbi_app` refuse.
fn refused(mut recorded: Recorded<'_>, reason: &[u8]) -> Error {
    let _ = recorded.write_all(&[b"Error: ", reason, b"\n"].concat());
    match outcome(1, recorded.bytes) {
        Err(error) => error,
        Ok(()) => unreachable!("a status of 1 is a failure"),
    }
}

/// LOSAT's refusal `reason` of an argument of a tool's argv (makeblastdb's, after NCBI's reader:
/// `cli::reader::refusal_after_read`), written to its diagnostics as the command line writes it
/// (`Error: ` and the reason; exit status 1 there); the error is the refusal's text, of the argv's
/// kind (`Error::Argv`), as the searches' refusals of an argument.
fn refused_argument(mut recorded: Recorded<'_>, reason: String) -> Error {
    let _ = recorded.write_all(format!("Error: {reason}\n").as_bytes());
    Error::Argv(reason.into_bytes())
}

/// Runs `blastdbcmd` with the words after the program name, as on the command line. `input` is what
/// the command line reads as standard input (`-entry_batch -`, `-ipg_batch -`, `-taxidlist -`), so
/// a batch of ids can be given from memory. What the command line writes to standard output goes to
/// `output` (`-out` is a file, as there), what it writes to standard error to `diagnostics`. A
/// failure is an error whose message is that text without its last newlines (an argv that NCBI's
/// argument reader refuses too). The call runs NCBI's application start, as the command line does
/// (`-logfile`, `-conffile`, `-dryrun`, the versions); `-xmlhelp`, whose XML only the command line
/// writes, is refused.
pub fn run_blastdbcmd(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        |words, input, out, err| crate::blastdbcmd::APP.run_with(words, input, out, err),
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `dustmasker` with the words after the program name, as on the command line. `input` is what
/// the command line reads as standard input (`-in -`, and without `-in`), so sequences in memory
/// can be masked. What the command line writes to standard output goes to `output` (`-out` is a
/// file, as there), what it writes to standard error to `diagnostics`. A failure is an error whose
/// message is that text without its last newlines (an argv that NCBI's argument reader refuses too:
/// its usage and report, as the command line prints them). The call runs NCBI's application start,
/// as the command line does (`-logfile`, `-conffile`, `-dryrun`, the versions); `-xmlhelp`, whose
/// XML only the command line writes, is refused.
pub fn run_dustmasker(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        |words, input, out, err| crate::dustmasker::APP.run_with(words, input, out, err),
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `segmasker` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for protein sequences. `input` is what the command line reads as standard
/// input (`-in -`, and without `-in`), what it writes to standard output goes to `output` (`-out`
/// is a file, as there), what it writes to standard error to `diagnostics`, and a failure is an
/// error whose message is that text without its last newlines. The call runs NCBI's application
/// start, as the command line does (`-logfile`, `-conffile`, `-dryrun`, the versions); `-xmlhelp`,
/// whose XML only the command line writes, is refused.
pub fn run_segmasker(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        |words, input, out, err| crate::segmasker::APP.run_with(words, input, out, err),
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `windowmasker` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], in its three modes: making unit counts (`-mk_counts`), converting them to
/// another format (`-convert`), and masking with them (`-ustat`). `input` is what the command line
/// reads as standard input (`-in -`, and without `-in`), what it writes to standard output goes to
/// `output` (`-out` is a file, as there), what it writes to standard error to `diagnostics`, and a
/// failure is an error whose message is that text without its last newlines. The call runs NCBI's application
/// start, as the command line does (`-logfile`, `-conffile`, `-dryrun`, the versions); `-xmlhelp`,
/// whose XML only the command line writes, is refused.
pub fn run_windowmasker(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        |words, input, out, err| crate::windowmasker::APP.run_with(words, input, out, err),
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `convert2blastmask` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the lower case letters of FASTA input. `input` is what the command
/// line reads as standard input (`-in -`, and without `-in`), what it writes to standard output
/// goes to `output` (`-out` is a file, as there), what it writes to standard error to
/// `diagnostics`, and a failure is an error whose message is that text without its last newlines.
pub fn run_convert2blastmask(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        |words, input, out, err| crate::convert2blastmask::APP.run_with(words, input, out, err),
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `makembindex` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the index of a BLAST database (`-input`) or of FASTA input
/// (`-old_style_index true -iformat fasta`). `input` is what the command line reads as standard
/// input (FASTA input without `-input`), what it writes to standard output (`-show_filters`) goes
/// to `output`, what it writes to standard error (the `creating ...` lines too) to `diagnostics`,
/// and a failure is an error whose message is that text without its last newlines. The index files
/// are written where the command line writes them.
pub fn run_makembindex(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        crate::makembindex::run_with,
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `makeprofiledb` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for a database of profiles (`-dbtype rps` for rpsblast and rpstblastn,
/// `-dbtype delta` for deltablast) from the PSSM files that the list of `-in` names. `input` is
/// what the command line reads as standard input (`-in -`, the list, or `-taxid_map -`), what it
/// writes to standard output goes to `output`, what it writes to standard error to `diagnostics`,
/// and a failure is an error whose message is that text without its last newlines. The database's
/// files are written where the command line writes them.
pub fn run_makeprofiledb(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    let run: Run = |words, input, out, err| LibraryTool::Makeprofiledb.run(words, input, out, err);
    run_tool(run, argv, input, output, diagnostics)
}

/// Runs `blastdb_aliastool` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the alias file of BLAST databases (`-db`, `-dblist`, `-dblist_file`,
/// `-num_volumes`) and for the binary forms of GI and sequence id lists. `input` is what the
/// command line reads as standard input (`-` for `-gi_file_in`, `-seqid_file_in`, `-dblist_file` or
/// `-vdblist_file`), what it writes to standard output (`-seqid_file_info`) goes to `output`, what
/// it writes to standard error (the `Converted ...` and `Created ...` lines too) to `diagnostics`,
/// and a failure is an error whose message is that text without its last newlines. The files are
/// written where the command line writes them.
pub fn run_blastdb_aliastool(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    let run: Run =
        |words, input, out, err| LibraryTool::BlastdbAliastool.run(words, input, out, err);
    run_tool(run, argv, input, output, diagnostics)
}

/// Runs `blastdbcheck` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the check of BLAST databases and alias files. It reads no standard
/// input, so `input` is not read. What the command line writes to standard output (the report)
/// goes to `output`, what it writes to standard error to `diagnostics`. A database that does not
/// pass is a failure, as the command line's exit status is not 0 there; the error's message is the
/// text of the diagnostics, which is empty where the report alone names the failure (the reasons are
/// in it from `-verbosity 3` on). As on the command line, no database passes where no taxonomy
/// database (`taxdb.bti` and `taxdb.btd`, in the working directory or along `BLASTDB`) is found.
///
/// With `-random N`, and with none of `-full`, `-stride`, `-random` and `-ends` (then 200), the
/// check takes a random sample of each volume's sequences. As in NCBI's tool the clock seeds the
/// sample, so two calls may check, and report, different sequences.
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:612-617
pub fn run_blastdbcheck(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    let run: Run = |words, input, out, err| LibraryTool::Blastdbcheck.run(words, input, out, err);
    run_tool(run, argv, input, output, diagnostics)
}

/// Runs `blast_formatter` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the reports of a BLAST archive (`-archive`, the file of `-outfmt 11`).
/// `input` is what the command line reads as standard input (`-archive -`), what it writes to
/// standard output goes to `output` (`-out` is a file, as there), what it writes to standard error
/// to `diagnostics`, and a failure is an error whose message is that text.
pub fn run_blast_formatter(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        crate::blast_formatter::run_with,
        argv,
        input,
        output,
        diagnostics,
    )
}

/// Runs `rpsbproc` with the words after the program name, as on the command line: as
/// [`run_dustmasker`], for the conserved domains, superfamilies and sites of an rpsblast or
/// rpstblastn result (`-i`, a BLAST archive or BLAST XML). `input` is what the command line reads
/// as standard input (the result without `-i`), what it writes to standard output (the report
/// without `-o`) goes to `output`, what it writes to standard error (its progress lines too, not
/// with `-q`) to `diagnostics`, and a failure is an error whose message is that text without its
/// last newlines. The data files (`cddid.tbl`, ...) are read from the disk, from `data` in the
/// folder of `-d`, or that folder; without `-d` they are looked for where the command line looks:
/// in `data` of the working directory, in the working directory, then at the folder of the
/// process's program, which is the caller's program here, so give `-d`.
///
/// Unlike the command line, where a failed read ends the input as NCBI's does, a read of the result
/// that fails (`input`'s, or the file's of `-i`) ends the call with an error that names it, after
/// the sessions read before it: the report is not cut without a word.
pub fn run_rpsbproc(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    run_tool(
        crate::cli::reader::run_rpsbproc_with,
        argv,
        input,
        output,
        diagnostics,
    )
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1031-1041
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1134-1136
/// Runs `makeblastdb` with the words after the program name, as on the command line, which
/// writes the database's files as there. `input` is what the command line reads as standard input
/// (`-in -`, and without `-in`), so a database can be built from FASTA in memory. What the command
/// line writes to standard output goes to `output`, what it writes to standard error to
/// `diagnostics`. A failure is an error whose message is that text without its last newlines; an
/// argv that NCBI's argument reader refuses is `Error::Argv`, with the reader's report in the
/// diagnostics too (with `-logfile`, the report's posts go to its file and the diagnostics say
/// where they are, as on the command line), and so is LOSAT's refusal of an NCBI option that it
/// does not run. A help word (`-h`, `-help`, `-help-full`) writes the help to `output` and returns
/// `Ok(())`, as the command line prints it and exits with status 0, and as the library's other
/// tools do. The call runs NCBI's application start, as the command line does:
/// the file of `-logfile` gets its messages, the file of `-conffile` is loaded, the versions are
/// printed to `output`, and `-dryrun` ends the call after the arguments and the settings. A help
/// or a version that `output` does not take (its write or flush fails) is an error, `BLAST failed
/// to write output`, as the command line ends with exit status 6 (line RG-T item W2f).
pub fn run_makeblastdb(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<(), Error> {
    makeblastdb_call(
        argv,
        input,
        output,
        diagnostics,
        MakeblastdbCall::Library,
        &RunFiles::Disk,
    )
    .result
}

/// Who runs makeblastdb through [`makeblastdb_call`]: the library API, or LOSAT Web's engine
/// (`web_adapter::run_makeblastdb`, `web_adapter::check_makeblastdb`; line NP WW4b1, 2026-11-27).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MakeblastdbCall {
    /// The library API ([`run_makeblastdb`]): `-xmlhelp`, whose XML only the command line
    /// writes, is refused.
    Library,
    /// A tool run of LOSAT Web's ABI v2 (`losat_web2_tool`): `-xmlhelp` prints NCBI's XML, as on
    /// the command line (D-WW3-8).
    WebRun,
    /// A check of the words of a tool run (`losat_web2_validate`): `WebRun` up to where `Run`
    /// would begin, which it does not run, and which opens no file: the file of `-logfile`, where
    /// the run opens one, is a file of the run's table (`RunFiles::log_target`), which the
    /// caller's receiver gets when the run's files end (`RunFiles::end`), and where the run's
    /// diagnostics stay on the standard error (a folder, a name in a missing folder) they stay
    /// there.
    WebCheck,
}

/// How a run of [`makeblastdb_call`] ended.
pub(crate) struct MakeblastdbEnd {
    /// The exit status of the command line's run of the words.
    pub(crate) status: i32,
    /// The library's result: `Ok` for the exit status 0.
    pub(crate) result: Result<(), Error>,
}

/// makeblastdb with the words `argv` (after the program's name), as the command line runs them
/// (`cli::main_entry`): the application start, the versions, the configuration load, NCBI's
/// reader, `-dryrun`, LOSAT's refusals and settings and makeblastdb's checks of the environment and
/// the registry, then the build (`makeblastdb::run_in`; for `MakeblastdbCall::WebCheck` its steps up
/// to and with the log's opening, `makeblastdb::Steps::Check`).
/// `input` is the command line's standard input, `output` its standard output and `diagnostics`
/// its standard error, which get the bytes that the command line writes there. The files of
/// `-logfile` go to `files` (`RunFiles::Disk` for the library; for LOSAT Web a `Receiver` whose
/// run writes its working directory, `FileReceiver::writes_working_directory`): the start's
/// opening and the run's two (`makeblastdb::run_in`) are the openings of one run
/// (`OpenFiles`), so that a file outside the run's directory (`-logfile /tmp/mk.log`) gets their
/// bytes in the order the command line's three appending openings write them; a check
/// (`WebCheck`) chooses the start's target as the run does and writes nothing
/// (`RunFiles::log_target`). LOSAT Web refuses, at the start, a `-logfile` that the log's own
/// opening could not write as the command line does (a device or a file of procfs:
/// `RunFiles::refused_log_output`).
pub(crate) fn makeblastdb_call(
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    diagnostics: &mut dyn Write,
    call: MakeblastdbCall,
    files: &RunFiles,
) -> MakeblastdbEnd {
    let recorded = Recorded {
        writer: diagnostics,
        bytes: Vec::new(),
    };
    // The run's openings of `-logfile` (the start's and the build's), and what the start writes to
    // the run's standard output where `-logfile` names it (`ToolLog::Stdout`), which goes there
    // before the run's next bytes (`PendingStdout`).
    let opened_files = OpenFiles::new(files);
    let pending = Arc::new(Mutex::new(Vec::new()));
    // NCBI's application start (`cli::main_entry`): the `-logfile` file, the versions
    // (`ncbi_version::print`, line RG item E3), then the configuration load.
    let start = ApplicationStart::of_process("makeblastdb", argv);
    let name = log_file(argv);
    // The reading of the arguments that the `-logfile` check makes rides in the start
    // (`Opened::reading`), and the run's reader takes it (`ncbi_app::read`).
    let opened = super::start::open_logged(start, |start| {
        if let Some(reason) = name
            .filter(|name| special_log_target(Some(name)).is_none())
            .and_then(|name| files.refused_log_output(name))
        {
            return Err(reason);
        }
        match call {
            MakeblastdbCall::WebCheck => files.log_target_for(
                argv,
                crate::report::log_inputs::Supplied::default(),
                start,
                name,
            ),
            MakeblastdbCall::Library | MakeblastdbCall::WebRun => {
                let (log, reading) = opened_files.log_target_for(argv, start, name)?;
                let target = match log {
                    ToolLog::Target(target) => target,
                    ToolLog::Stdout => DiagTarget::stream(Box::new(PendingWriter(pending.clone()))),
                };
                Ok((target, reading))
            }
        }
    });
    let mut opened = match opened {
        Ok(opened) => opened,
        Err(error) => {
            drop(opened_files);
            let _ = files.end();
            return MakeblastdbEnd {
                status: 1,
                result: Err(refused(recorded, error.message())),
            };
        }
    };
    let mut output = PendingStdout {
        pending,
        out: output,
    };
    let checked = opened.reading.take();
    let (status, result) = makeblastdb_started(
        &mut opened,
        argv,
        input,
        &mut output,
        recorded,
        (call, &opened_files, checked),
    );
    let _ = output.write_pending();
    drop(opened);
    drop(opened_files);
    // A receiver gets the run's files (or their ends) when the run ends (`RunFiles::end`), as
    // `ncbi_app::run_app` does.
    let _ = files.end();
    MakeblastdbEnd { status, result }
}

/// What the start of a makeblastdb run writes to the file of `-logfile` where that file is the
/// run's standard output (`ToolLog::Stdout`: LOSAT Web's `-logfile /dev/stdout`): the bytes, kept
/// for `PendingStdout` (a target outlives the caller's writer, `DiagTarget::Stream`).
struct PendingWriter(Arc<Mutex<Vec<u8>>>);

impl Write for PendingWriter {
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

/// The standard output of a makeblastdb run (`makeblastdb_call`): what the start wrote to it as
/// the file of `-logfile` (`PendingWriter`) goes out before each later write and at the end, so
/// that the bytes come in the order the command line's process writes them to its standard output.
struct PendingStdout<'a> {
    pending: Arc<Mutex<Vec<u8>>>,
    out: &'a mut dyn Write,
}

impl PendingStdout<'_> {
    /// Writes what the start wrote and the output has not had yet.
    fn write_pending(&mut self) -> io::Result<()> {
        let pending = std::mem::take(
            &mut *self
                .pending
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        );
        if pending.is_empty() {
            return Ok(());
        }
        self.out.write_all(&pending)
    }
}

impl Write for PendingStdout<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.write_pending()?;
        self.out.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.write_pending()?;
        self.out.flush()
    }
}

/// [`makeblastdb_call`] after the start `opened`: the exit status and the library's result.
fn makeblastdb_started(
    opened: &mut super::start::Opened,
    argv: &[&str],
    input: &mut dyn Read,
    output: &mut dyn Write,
    mut recorded: Recorded<'_>,
    (call, files, checked): (
        MakeblastdbCall,
        &OpenFiles,
        Option<crate::ncbi_app::args::Reading>,
    ),
) -> (i32, Result<(), Error>) {
    let words = || ["losat", "makeblastdb"].iter().chain(argv).copied();
    let tool = crate::cli::reader::tool("makeblastdb").expect("makeblastdb is on the reader");
    // The version on `output`; a failed write ends the run as the command line's
    // (`ncbi_app::print`: exit status 6 and its text on the diagnostics).
    if let Some(text) = crate::cli::ncbi_version_request(words()) {
        let mut diag = crate::ncbi_app::Diag::new(&opened.target, &mut recorded, tool);
        diag.in_a_callers_process();
        let status = crate::ncbi_app::print(output, text.as_bytes(), &mut diag);
        drop(diag);
        return (status, outcome(status, recorded.bytes));
    }
    match opened
        .start
        .write_config_load(&mut opened.target, &mut recorded)
    {
        Ok(None) => {}
        Ok(Some(status)) => return (status, outcome(status, recorded.bytes)),
        Err(reason) => return (1, Err(refused(recorded, reason.as_bytes()))),
    }
    // NCBI's reader of the words that the start leaves to it (`-dryrun` taken), as on the command
    // line (`cli::main_entry`): the help on `output`, an argument error's usage on the
    // diagnostics and its posts where the diagnostics go (the file of `-logfile`); `-xmlhelp`
    // prints NCBI's XML in LOSAT Web, as on the command line (`cli::xml_help_text`), and the
    // library refuses it.
    let (words, dryrun) = match preparse(argv) {
        Preparsed::Words { words, dryrun, .. } => (words, dryrun),
        Preparsed::Version(_) => unreachable!("the versions are printed above"),
    };
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    let xml_help = match call {
        MakeblastdbCall::Library => None,
        MakeblastdbCall::WebRun | MakeblastdbCall::WebCheck => {
            Some(crate::cli::xml_help_text as fn(&str) -> Option<String>)
        }
    };
    let mut diag = crate::ncbi_app::Diag::new(&opened.target, &mut recorded, tool);
    diag.in_a_callers_process();
    let read = crate::ncbi_app::read(
        tool,
        &words,
        output,
        &mut diag,
        xml_help,
        &crate::report::run_files::OpenFiles::disk(),
        checked,
    );
    drop(diag);
    let args = match read {
        Ok(args) => args,
        Err(crate::ncbi_app::ReadEnd::Exit(0)) => {
            return ended_well(&opened.target, recorded, tool)
        }
        // The help on `output` failed: the run's end, as the version's above.
        Err(crate::ncbi_app::ReadEnd::WriteFailed(status)) => {
            return (status, outcome(status, recorded.bytes))
        }
        Err(crate::ncbi_app::ReadEnd::Exit(status)) => {
            return (status, Err(Error::written_argv(recorded.bytes)))
        }
        Err(crate::ncbi_app::ReadEnd::Refused(reason)) => {
            return (1, Err(refused_argument(recorded, reason)))
        }
    };
    // `-dryrun` ends here, after the settings that LOSAT refuses, as on the command line
    // (`cli::main_entry`).
    if dryrun {
        return match opened.start.settings() {
            Ok(_) => ended_well(&opened.target, recorded, tool),
            Err(reason) => (1, Err(refused(recorded, reason.as_bytes()))),
        };
    }
    let converted = match crate::cli::reader::refusal_after_read(tool, &args) {
        Some(reason) => Err(reason),
        None => crate::cli::reader::options(tool, &args),
    };
    let args = match converted {
        Ok(Commands::Makedb(args)) => args,
        Ok(_) => unreachable!("makeblastdb's arguments are makeblastdb's"),
        Err(reason) => return (1, Err(refused_argument(recorded, reason))),
    };
    // NCBI's application layer reads the environment and the registry files before `Run`, and
    // LOSAT rejects the settings that change the output (`cli/main_entry.rs`).
    let settings = match opened.start.settings() {
        Ok(settings) => settings,
        Err(reason) => return (1, Err(refused(recorded, reason.as_bytes()))),
    };
    let checked = makeblastdb::check_registry_settings(
        &args,
        settings
            .max_seqid_length
            .as_ref()
            .map(Option::as_deref)
            .map_err(String::as_str),
    )
    .and_then(|()| makeblastdb::check_environment(&args, &|name: &str| std::env::var_os(name)));
    if let Err(reason) = checked {
        return (1, Err(refused(recorded, reason.as_bytes())));
    }
    // LOSAT Web's check takes the build's own steps up to and with the log's opening of
    // `-logfile`, which it resolves without opening it (`makeblastdb::Steps::Check`; line NP WW4f,
    // 2026-11-28).
    let now;
    let steps = match call {
        MakeblastdbCall::WebCheck => makeblastdb::Steps::Check {
            target: &opened.target,
        },
        MakeblastdbCall::Library | MakeblastdbCall::WebRun => {
            now = LocalTime::now();
            makeblastdb::Steps::Build {
                env: makeblastdb::MakedbEnv::from_env(&|name| std::env::var_os(name)),
                now: now.as_ref(),
                platform: Platform::host(),
                log_name: log_file(argv),
            }
        }
    };
    let status = makeblastdb::run_in(
        &args,
        steps,
        &settings,
        (input, output, &mut recorded),
        files,
    );
    if status == 0 {
        return ended_well(&opened.target, recorded, tool);
    }
    (status, outcome(status, recorded.bytes))
}

/// The end of a makeblastdb run whose exit status is 0: a failed write where the file of `-logfile`
/// (`target`) did not take a post of the configuration load, as on the command line
/// (`cli::log_end`: `BLAST failed to write output`, exit status 6).
fn ended_well(
    target: &DiagTarget,
    mut recorded: Recorded<'_>,
    tool: &'static crate::ncbi_app::Tool,
) -> (i32, Result<(), Error>) {
    if !target.write_failed() {
        return (0, Ok(()));
    }
    let mut diag = crate::ncbi_app::Diag::new(target, &mut recorded, tool);
    diag.in_a_callers_process();
    let status = diag.write_failure();
    drop(diag);
    (status, outcome(status, recorded.bytes))
}
