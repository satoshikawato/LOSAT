//! `losat blast_formatter`: NCBI BLAST+ 2.17.0 blast_formatter (`CBlastFormatterApp`,
//! c++/src/app/blast/blast_formatter.cpp), which writes the reports of a search again from its
//! BLAST archive (`-outfmt 11`, `-archive`) without searching again. Its command line is NCBI's
//! (`ncbi_app`); `Run` opens the archive and hands it to `format_archive`, which reads its objects
//! and writes each one's report. NCBI's `-rid`, which fetches the results of a search from NCBI's
//! servers, is refused (`refusals`), as the search programs refuse `-remote`.

mod archive;
mod archive_out;
mod archive_places;
#[cfg(any(test, losat_fuzz))]
pub(crate) mod exercise_tests;
mod formatter_options;
mod formatting;
mod loader_bioseq;
mod organism;
mod pairwise;
#[cfg(test)]
pub(crate) use pairwise::check_bioseq_record_title;
pub(crate) mod refusals;
mod sam_archive;
mod search_program;
mod structured;
mod subject_scope;
mod tabular;

use std::ffi::{OsStr, OsString};
use std::io::{Read, Write};

use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::NativeError;
use crate::ncbi_app::args::Args;
use crate::ncbi_app::files::{self, Cin};
use crate::ncbi_app::{Diag, Tool};
use crate::report::run_files::RunFiles;

use refusals::Refusal;

/// The name in LOSAT's refusals.
const PROGRAM: &str = "BLAST_FORMATTER";

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:112-120
/// The text of `blast_formatter -help` (NCBI 2.17.0's, frozen; line RG item F3, probe P2.201):
/// `-logfile`, `-conffile`, `-version-full`, `-xmlhelp` and `-dryrun` are hidden. Its part before
/// `OPTIONAL ARGUMENTS` is the usage that `-h` and the argument errors print (probe P2.202).
const HELP: &str = include_str!("help.txt");

/// NCBI's DESCRIPTION line of `-help` (the line after `DESCRIPTION` in `HELP`), which the top
/// level's `-help` lists in LOSAT's words (`cli::entry_program_description`).
pub(crate) fn description() -> &'static str {
    HELP.split_once("DESCRIPTION\n")
        .and_then(|(_, rest)| rest.lines().next())
        .map_or("", str::trim)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:57-69
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:122-144
/// blast_formatter as NCBI's application runs it (`ncbi_app`): BLAST's version, BLAST's usage
/// report (`ncbi_environment`), the arguments and dependencies of its `Init` (the table made of
/// its `-xmlhelp` XML, `ncbi_xmlhelp/blast_formatter.xml`; `CDebugArgs` adds nothing to a release
/// build) and no prefix on its diagnostics (its `Run` sets none: `Warning: ...`, line RG item F3
/// probe P2.002).
pub(crate) static TOOL: Tool = Tool {
    program: "blast_formatter",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: None,
    ncbi_version: crate::wording::NCBI_VERSION,
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: false,
};

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:588-592
/// Runs `blast_formatter` with `words` (the command line after `losat blast_formatter`), after
/// its application start `start`, on the process's standard streams; the exit status. A negative
/// status is NCBI's `std::terminate` (`report::ostream::ReportStream::finish`, its report already
/// written): the process aborts, as NCBI's does (SIGABRT).
pub(crate) fn run(
    words: &[OsString],
    start: &crate::blastinput::ncbi_environment::ApplicationStart,
) -> i32 {
    let status = crate::ncbi_app::run(&TOOL, words, start, run_body);
    if status < 0 {
        std::process::abort();
    }
    status
}

/// The run of one command line with `input` as its standard input, its output on `out` and its
/// errors on `err`; the exit status (NCBI's application around blast_formatter's `Run`:
/// `ncbi_app::run_with`). The library API's `run_blast_formatter`.
pub(crate) fn run_with(
    words: &[OsString],
    input: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_with(&TOOL, words, input, out, err, run_body)
}

/// `run_with` of LOSAT Web's run (`ncbi_app::run_in`): the files that the run writes (`-out FILE`,
/// `-logfile FILE`) go to `files`, and `-xmlhelp` prints NCBI's XML, as on the command line.
pub(crate) fn run_in(
    words: &[OsString],
    files: &RunFiles,
    input: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_in(&TOOL, words, files, (input, out, err), run_body)
}

/// The checks of a blast_formatter run before it opens `-archive` (LOSAT Web's validation of the
/// words, `web_adapter::check_blast_formatter`): `run_in` with `check_body`, which stops where
/// `Run` would open `-archive`. The standard input is empty; the exit status is 0 for a valid argv
/// (including help/version words), with errors on `err` and the `-logfile` target in `files`.
pub(crate) fn check_in(
    words: &[OsString],
    run_files: &RunFiles,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_in(
        &TOOL,
        words,
        run_files,
        (&mut std::io::empty(), out, err),
        check_body,
    )
}

pub(crate) use archive::{archive_databases, ArchiveDatabases};
pub(crate) use formatting::{
    formats_before_database, reads_subject_sequences, DatabaseReads, SubjectReads,
};
pub(crate) use search_program::ProgramType;

// No NCBI counterpart: the `-logfile` check (`report::log_inputs::db_use`, line WQA D35, WQA
// DECISIONS 62) reads what the run's formats look up in the taxonomy name database, as the native
// open trace shows it.
/// Whether blast_formatter's `-outfmt` `value` makes its report look every taxid of a `-subject`
/// search object up in NCBI's taxonomy name database: the organism report (`-outfmt 18`, picked by
/// the same number in `archive`, `organism.rs` looks each subject's taxids up) and the tabular
/// reports with the plural names (`TabularSpec::looks_up_every_taxid`). The reports that read a
/// database's subjects look their names up as they read them (`seqdb::DbUse` of
/// [`reads_subject_sequences`]).
pub(crate) fn outfmt_looks_up_every_taxid(value: &[u8]) -> bool {
    crate::blastinput::app::parse_formatting_string(value).is_ok_and(|choice| {
        choice.number == crate::blastinput::app::output_format::TAX_FORMAT
            || crate::report::tabular::TabularSpec::of_formatter(&choice)
                .is_some_and(|spec| spec.looks_up_every_taxid())
    })
}

// No NCBI counterpart: LOSAT Web checks `-logfile` against the input names the run opens for
// reading, so a `-logfile` naming `-archive` (even when missing) or a file of a database that the
// archive names is refused instead of creating the file before the run reads it. `-out` is
// opened only after `-archive` is read, so `for_out` is empty (existing files in the run
// directory are still refused by `OpenFiles`). The names are compared with a `-logfile` that
// names a file alone (`run_files::received_log_target`), so without one the archive is not read
// here: the run reads it once, as NCBI's does (line WQA ARCH3), and with one it is read here once
// (of the last `-archive` word, whose databases the list had before when each word was read).
/// The input file names that a `blast_formatter` run with `words` opens for reading, where its
/// `-logfile` names a file (`log_inputs::disk_log_name`; none otherwise, as
/// `log_inputs::outputs_read_back` gives none without such a `-logfile` or `-out`):
/// `(for_logfile, for_out)`: `-archive` and the files of the databases of its objects
/// ([`archive_databases`], `log_inputs::tool_database_files`), as the command line's check
/// (`log_inputs::check_disk_logfile_with`).
pub(crate) fn read_files<S: AsRef<OsStr> + Clone>(words: &[S]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let log = crate::blastinput::ncbi_environment::log_file(words);
    if crate::report::log_inputs::disk_log_name(log).is_none() {
        return (Vec::new(), Vec::new());
    }
    let mut for_logfile = Vec::new();
    let mut last = None;
    crate::ncbi_app::args::scan_argv(TOOL.program, words, |name, value| {
        if name == "archive" {
            if let Some(path) = value.filter(|v| !v.is_empty() && *v != OsStr::new("-")) {
                for_logfile.push(path.as_encoded_bytes().to_vec());
                last = Some(path.to_os_string());
            }
        }
    });
    let archive = last.map_or_else(ArchiveDatabases::default, |path| archive_databases(&path));
    let (run_use, lookups) = crate::report::log_inputs::db_use(TOOL.program, words);
    for_logfile.extend(crate::report::log_inputs::tool_database_files(
        TOOL.program,
        words,
        &archive.databases,
        archive.use_of(run_use),
        lookups,
    ));
    (for_logfile, Vec::new())
}

/// The XInclude format of a `blast_formatter` run with `words` that writes it to a file, with that
/// file: `Some((13 or 14, -out))` when `-outfmt` reads as outfmt 13 or 14 (`parse_formatting_string`)
/// and `-out` names a file (neither empty nor `-`, as the report opens it,
/// `structured::Document::open`), whose name the side files follow (`blast_xml2::FsSideFiles`).
/// No NCBI counterpart: LOSAT Web gives the files of such a run as one ZIP archive (web/adapter
/// `tool::ToolFiles`, line WUX's W5-b, 2026-12-15).
pub(crate) fn xinclude_output<S: AsRef<OsStr>>(words: &[S]) -> Option<(i32, OsString)> {
    use crate::blastinput::app::{output_format, parse_formatting_string};
    let (mut outfmt, mut out) = (None, None);
    crate::ncbi_app::args::scan_argv(TOOL.program, words, |name, value| match name {
        "outfmt" => outfmt = value.map(OsStr::to_os_string),
        "out" => out = value.map(OsStr::to_os_string),
        _ => {}
    });
    let number = parse_formatting_string(outfmt?.as_encoded_bytes())
        .ok()?
        .number;
    let out = out.filter(|out| !out.is_empty() && out != "-")?;
    matches!(number, output_format::JSON | output_format::XML2).then_some((number, out))
}

/// The command line of a run that formats an archive (`format_archive`), as `PrintFormattedOutput`
/// reads it for each archive object (blast_formatter.cpp:329-343): the formatting arguments
/// (`formatting::extract_formatting` reads `-outfmt` and the counts there, after the object), the
/// `-out` file (opened when the first object is formatted) and `-parse_deflines`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Options {
    /// `-outfmt` as given (raw bytes, preserving non-UTF-8 bytes as NCBI does), or its default `0`.
    pub(crate) outfmt: Vec<u8>,
    pub(crate) show_gis: bool,
    pub(crate) num_descriptions: Option<usize>,
    pub(crate) num_alignments: Option<usize>,
    pub(crate) line_length: Option<usize>,
    pub(crate) html: bool,
    /// `-sorthits` and `-sorthsps` (0 to 4).
    pub(crate) sort_hits: Option<u8>,
    pub(crate) sort_hsps: Option<u8>,
    pub(crate) max_target_seqs: Option<usize>,
    /// `-out` (its bytes, as NCBI opens the file): `-` is the standard output
    /// (`files::open_output_file`).
    pub(crate) out: OsString,
    pub(crate) parse_deflines: bool,
}

impl Options {
    /// The options of the arguments `args`, which passed their constraints: the counts are 0 or
    /// more (`-line_length` and `-max_target_seqs` 1 or more) and the sort options 0 to 4.
    fn of(args: &Args) -> Options {
        let count = |name: &str| {
            args.integer(name)
                .and_then(|number| usize::try_from(number).ok())
        };
        let sort = |name: &str| {
            args.integer(name)
                .and_then(|number| u8::try_from(number).ok())
        };
        Options {
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2801-2851
            outfmt: args
                .bytes("outfmt")
                .map_or_else(|| b"0".to_vec(), std::borrow::Cow::into_owned),
            show_gis: args.flag("show_gis"),
            num_descriptions: count("num_descriptions"),
            num_alignments: count("num_alignments"),
            line_length: count("line_length"),
            html: args.flag("html"),
            sort_hits: sort("sorthits"),
            sort_hsps: sort("sorthsps"),
            max_target_seqs: count("max_target_seqs"),
            out: args.os_value("out").unwrap_or(OsStr::new("-")).to_owned(),
            parse_deflines: args.flag("parse_deflines"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:499-545
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:879-884
/// blast_formatter's `Run`: the archive of `-archive` (`-` is the standard input `input`), read
/// and formatted by `format_archive`; without `-archive`, `-rid`'s value (`rid`). The errors are
/// `CATCH_ALL`'s (`catch_all`).
fn run_body(
    args: &Args,
    settings: &ApplicationSettings,
    input: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    if let Some(archive) = args.os_value("archive") {
        let mut archive = match files::open_input_file("archive", archive, input) {
            Ok(stream) => stream,
            Err(error) => {
                return catch_all(
                    diag,
                    crate::cli::command_line_argument_error(error.message()),
                )
            }
        };
        return archive::format_archive(
            &Options::of(args),
            settings,
            &mut archive,
            out,
            args.files(),
            diag,
        );
    }
    rid(args, diag)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:499-545
/// The checks of `run_body` before opening `-archive` (LOSAT Web's validation, `check_in`):
/// none when `-archive` is given (the run opens `-out` only once it has read the archive's first
/// search, so an `-out` that LOSAT Web refuses is the run's refusal, made when the run reaches
/// `-out`; review of WW4c, F1); without `-archive`, `run_body`'s own `-rid` steps (`rid`), which
/// open no files.
fn check_body(
    args: &Args,
    _settings: &ApplicationSettings,
    _input: &mut Cin<'_>,
    _out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    if args.os_value("archive").is_some() {
        return 0;
    }
    rid(args, diag)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:499-545
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:879-884
/// `Run` without `-archive` (`run_body`, and `check_body` of LOSAT Web's validation, which opens no
/// file here either): `-rid`'s value. None is NCBI's error of the argument without a value (NCBI
/// BLAST+ 2.17.0 `blast_formatter` alone, probe P2.205), the empty one NCBI's error of
/// `CRemoteBlast` (P2.221), any other LOSAT's refusal where NCBI asks its servers for the search
/// (`Refusal::Rid`). The errors are `CATCH_ALL`'s (`catch_all`).
fn rid(args: &Args, diag: &mut Diag) -> i32 {
    let rid = match args.as_bytes("rid") {
        Ok(rid) => rid,
        Err(error) => {
            return catch_all(
                diag,
                crate::cli::command_line_argument_error(error.message()),
            )
        }
    };
    if rid.is_empty() {
        return catch_all(
            diag,
            crate::blastinput::app::engine_error("Empty RID string specified"),
        );
    }
    Refusal::Rid.refuse(diag)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:166-180
/// `CATCH_ALL` of `Run` for `error`: the text of a `NativeError` (made by the shared producers:
/// `cli::command_line_argument_error`, `blastinput::app::options_error`, `engine_error`) posted
/// where the diagnostics go (`-logfile`), and its exit status; any other error is LOSAT's refusal.
/// A negative status is `std::terminate` (`report::ostream::ReportStream::finish`), whose text the
/// C++ runtime writes to the standard error itself (`Diag::runtime_text`).
fn catch_all(diag: &mut Diag, error: anyhow::Error) -> i32 {
    match error.downcast_ref::<NativeError>() {
        Some(native) if native.exit < 0 => {
            diag.runtime_text(&native.text());
            native.exit
        }
        Some(native) => {
            diag.write_text(&native.text());
            native.exit
        }
        None => diag.refuse(&format!("{error:#}")),
    }
}

#[cfg(test)]
#[path = "run_tests.rs"]
mod run_tests;
