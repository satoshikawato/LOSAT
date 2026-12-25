//! The program table of LOSAT's command line, `losat <program> <words>`: the options of each
//! program that NCBI's argument reader (`cli::reader`) reads (`Commands`, `options`), the readers
//! of an argv into them (`read_argv`, `try_parse_from` and the two for a caller's own start), and
//! the command line's entry (`main_entry`). The shared command-line layer (`cli`: NCBI's reader,
//! LOSAT's refusals, the top level, the writers) names no program.

use std::ffi::OsString;

use crate::blastinput::ncbi_environment::DiagTarget;
use crate::cli::reader::{self, ArgvError};
use crate::ncbi_app::args::{Args, NotConverted};
use crate::ncbi_app::Tool;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:47-49
use crate::algorithm::{
    blastn, blastp, blastx, deltablast, psiblast, rpsblast, rpstblastn, tblastn, tblastx,
};

// What the `losat` binary runs; the crate's root re-exports `main_entry` for it.
pub(crate) mod main_entry;

// No NCBI counterpart: `losat <program>` names the program (NCBI has one executable per program).
/// LOSAT's command line, `losat <program> <words>`: the options of its program.
#[derive(Debug)]
pub struct Cli {
    pub command: Commands,
}

#[cfg(test)]
impl Cli {
    /// BLASTN's arguments of a command line that names blastn (the tests' argv).
    pub(crate) fn blastn(self) -> blastn::BlastnArgs {
        match self.command {
            Commands::Blastn(args) => args,
            command => panic!("not blastn: {command:?}"),
        }
    }
}

/// The options of the program that a command line runs, one variant for each program on the
/// reader's table (`reader::tool`), in its order: each read from NCBI's arguments by its type's
/// `from_args` (`options`, line RG DECISIONS K4i-3-1).
#[derive(Debug, Clone)]
pub enum Commands {
    Blastx(blastx::BlastxArgs),
    Blastn(blastn::BlastnArgs),
    Blastp(blastp::BlastpArgs),
    Tblastx(tblastx::TblastxArgs),
    Tblastn(tblastn::TblastnArgs),
    Psiblast(psiblast::PsiblastArgs),
    Deltablast(deltablast::DeltablastArgs),
    Rpsblast(rpsblast::RpsblastArgs),
    Rpstblastn(rpstblastn::RpstblastnArgs),
    Makedb(crate::writedb::makeblastdb::MakedbArgs),
    Rpsbproc(crate::rpsbproc::RpsbprocArgs),
}

/// Reads `argv` (`losat <program> <words>`) into the program's arguments for a caller that runs no
/// NCBI application start (the engine's own argv: BLASTN's repeat search; the tests): NCBI's
/// reader of the program, LOSAT's refusals, the program's options (`read_argv`). The
/// toolkit's words that the start reads (`-logfile`, `-conffile`, `-dryrun`) are refused
/// (`cli::toolkit_file_word_refusal`; makeblastdb keeps its own `-logfile` argument), and so are
/// the versions (`cli::version_word_refusal`) and `-xmlhelp` (`cli::xml_help_refusal`).
pub fn try_parse_from<I, S>(argv: I) -> Result<Cli, ArgvError>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    read_cli(argv, reader::Caller::NoStart, &DiagTarget::Stderr, None)
}

/// `try_parse_from` for a caller whose calls run an NCBI application start of their own and return
/// reports: the library API (`api::search`). `-logfile`, `-conffile` and `-dryrun` are the
/// start's, whose `-logfile` target (`target`) takes the posts of an argument error, as the
/// command line's; the versions and `-xmlhelp`, whose texts the library has no place for, are
/// refused (`cli::version_word_refusal`, `cli::xml_help_refusal`). The reader takes `checked`, the
/// start's reading of the same words (`api::start::Started::reading`), as the command line's takes
/// its own (`reader::read_args`).
pub(crate) fn try_parse_with_own_start<I, S>(
    argv: I,
    target: &DiagTarget,
    checked: Option<crate::ncbi_app::args::Reading>,
) -> Result<Cli, ArgvError>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    read_cli(argv, reader::Caller::OwnStart, target, checked)
}

/// `try_parse_from` for LOSAT Web's ABI v2, whose runs make their own NCBI application start
/// (`web_adapter::start_run`) and give the host the text that the command line prints in place of
/// a run (stream 11; line WQA's D14, 2026-11-20): `-logfile`, `-conffile` and `-dryrun` are the
/// start's, whose `-logfile` target (`target`) takes the posts of an argument error, as the
/// command line's, and `-xmlhelp` prints the XML, as on the command line (`ArgvError::Printed`).
/// The versions are printed before the arguments are read (`cli::ncbi_version_request`,
/// `api::start::CallerStart::version`), so a version word that reaches this reader is refused
/// (`cli::version_word_refusal`). The reader takes `checked`, the start's reading of the same words
/// (`api::start::CallerStart`), as the command line's takes its own (`reader::read_args`).
pub(crate) fn try_parse_with_printing_start<I, S>(
    argv: I,
    target: &DiagTarget,
    checked: Option<crate::ncbi_app::args::Reading>,
) -> Result<Cli, ArgvError>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    read_cli(argv, reader::Caller::PrintingStart, target, checked)
}

/// `read_argv` of `argv` for `caller`, with the posts of an argument error going to
/// `target` and the start's reading `checked`, as `Cli`.
fn read_cli<I, S>(
    argv: I,
    caller: reader::Caller,
    target: &DiagTarget,
    checked: Option<crate::ncbi_app::args::Reading>,
) -> Result<Cli, ArgvError>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    let argv: Vec<OsString> = argv.into_iter().map(Into::into).collect();
    read_argv(&argv, caller, target, checked).map(|command| Cli { command })
}

/// Reads `argv` (`losat <program> <words>`) as the command line reads it, for a caller other than
/// the command line's entry (`reader::Caller`): NCBI's reader of the program and, unless the argv
/// is a dry run, LOSAT's refusals (`reader::read_args`), then the program's options (`options`).
pub(crate) fn read_argv(
    argv: &[OsString],
    caller: reader::Caller,
    target: &DiagTarget,
    checked: Option<crate::ncbi_app::args::Reading>,
) -> Result<Commands, ArgvError> {
    let (tool, args) = reader::read_args(argv, caller, target, checked)?;
    options(tool, &args).map_err(ArgvError::Refused)
}

// No NCBI counterpart: NCBI's `CArgs` is the program's arguments; LOSAT's programs read theirs into
// their own option types (line RG DECISIONS K4i-3-1).
/// The options of `tool`'s arguments `args` (each program's `from_args`). A key that the option's
/// type does not hold is LOSAT's error (`not_converted`).
pub(crate) fn options(tool: &Tool, args: &Args) -> Result<Commands, String> {
    use crate::algorithm::{
        blastn, blastp, blastx, deltablast, psiblast, rpsblast, rpstblastn, tblastn, tblastx,
    };
    let options = match tool.program {
        "blastx" => blastx::BlastxArgs::from_args(args).map(Commands::Blastx),
        "blastn" => blastn::BlastnArgs::from_args(args).map(Commands::Blastn),
        "blastp" => blastp::BlastpArgs::from_args(args).map(Commands::Blastp),
        "tblastx" => tblastx::TblastxArgs::from_args(args).map(Commands::Tblastx),
        "tblastn" => tblastn::TblastnArgs::from_args(args).map(Commands::Tblastn),
        "psiblast" => psiblast::PsiblastArgs::from_args(args).map(Commands::Psiblast),
        "deltablast" => deltablast::DeltablastArgs::from_args(args).map(Commands::Deltablast),
        "rpsblast" => rpsblast::RpsblastArgs::from_args(args).map(Commands::Rpsblast),
        "rpstblastn" => rpstblastn::RpstblastnArgs::from_args(args).map(Commands::Rpstblastn),
        "makeblastdb" => {
            crate::writedb::makeblastdb::MakedbArgs::from_args(args).map(Commands::Makedb)
        }
        "rpsbproc" => crate::rpsbproc::RpsbprocArgs::from_args(args).map(Commands::Rpsbproc),
        program => unreachable!("{program} is not on the reader"),
    };
    options.map_err(|NotConverted { name }| not_converted(tool, name))
}

/// LOSAT's error where a program's option type does not hold the value of `-name` that NCBI's
/// reader read (`options`).
pub(crate) fn not_converted(tool: &Tool, name: &str) -> String {
    format!(
        "LOSAT's {} does not convert the value of -{name} that NCBI's argument reader read",
        tool.refusal_name
    )
}
