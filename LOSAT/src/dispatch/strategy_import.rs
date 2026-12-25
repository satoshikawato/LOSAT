//! The command line's switch of the five programs that import a search strategy
//! (`-import_search_strategy`): the running program's arguments (its `Commands`) to the generic
//! import (`report::archive::read::import`, over the program's [`StrategyArgs`]) and the
//! imported arguments back, as the running program's or, for another program's strategy, that
//! program's `Commands`. The one import of the command line, the library API and LOSAT Web.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:532-628

use std::path::Path;

use anyhow::Result;

use super::Commands;
use crate::blastinput::app::Program;
use crate::report::archive::read::import::{
    import_into, start, Command, EarlyArguments, ImportRun, Kept, Source, Start, StrategyArgs,
};
use crate::report::archive::read::options::EProgram;

/// `-import_search_strategy` (`RecoverSearchStrategy`, `SetOptionsForSavedStrategy`): the
/// arguments of the strategy's program for the strategy file named in `command` (or its bytes,
/// `source`, for a caller without a file), which the run then searches as any other: the
/// program's defaults with the strategy's options set on them in the file's order, and from the
/// command line only what NCBI extracts again. A strategy of another program is that program's
/// arguments where NCBI's output is that program's import with the running program's warnings
/// (blastn and blastx running a TBLASTX strategy, tblastx a BLASTX or BLASTN one: probes
/// `C.blastn.from.tblastx.db`, `C.blastx.from.tblastx.db`, `C.tblastx.from.blastx.db`,
/// `C.tblastx.from.blastn.db`); other pairs are refused. Arguments without a strategy are
/// returned as they are. The one import of the command line, the library API and LOSAT Web.
pub(crate) fn apply(
    command: Commands,
    source: Source<'_>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    use crate::algorithm::{blastn, blastp, blastx, tblastn, tblastx};
    match command {
        Commands::Blastn(args) if args.imports() => {
            import::<blastn::BlastnArgs>(args, Commands::Blastn, source, diagnostics)
        }
        Commands::Blastp(args) if args.imports() => {
            import::<blastp::BlastpArgs>(args, Commands::Blastp, source, diagnostics)
        }
        Commands::Blastx(args) if args.imports() => {
            import::<blastx::BlastxArgs>(args, Commands::Blastx, source, diagnostics)
        }
        Commands::Tblastn(args) if args.imports() => {
            import::<tblastn::TblastnArgs>(args, Commands::Tblastn, source, diagnostics)
        }
        Commands::Tblastx(args) if args.imports() => {
            import::<tblastx::TblastxArgs>(args, Commands::Tblastx, source, diagnostics)
        }
        other => Ok(other),
    }
}

/// Where [`apply_in_run`] writes the error archive of an import that fails.
pub(crate) enum ErrorArchiveTo<'a> {
    /// The command line's output: its `-out` file, else its standard output.
    CommandLine,
    /// The bytes of a caller that names no file (the library API and LOSAT Web, which give the
    /// strategy's bytes): what the command line's output of the same arguments holds.
    Bytes(&'a mut Vec<u8>),
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:128-133
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-929
/// [`apply`] at the start of a run, the one import of the command line, the library API and
/// LOSAT Web. NCBI reads the strategy inside `Run`, so an error of the import ends as the run's
/// later errors end: where the arguments' `-outfmt` text is 11 (`ArchiveHandle::with_outfmt_text`),
/// the error archive of the posts until then and of the error (`PrintErrorArchive`) is the output,
/// written to `archive`. (The run of an import that is done saves the import's warnings itself,
/// [`before_database`].) The library API's arguments have no `-outfmt` (its formats are named at
/// each call, after the strategy is read), so its import writes none.
///
/// [`before_database`]: crate::report::archive::read::import::before_database
pub(crate) fn apply_in_run(
    command: Commands,
    source: Source<'_>,
    diagnostics: &mut (dyn std::io::Write + Send),
    archive: ErrorArchiveTo<'_>,
) -> Result<Commands> {
    use crate::report::archive::{
        options::OptionInputs, write_run_error_archive, write_run_error_archive_into,
        ArchiveHandle, DiagTee, OptionsHandle,
    };
    let Some((program, arguments)) = arguments(&command) else {
        return Ok(command);
    };
    let outfmt = arguments.outfmt.to_os_string();
    let app = program.ncbi_name();
    let handle = ArchiveHandle::for_program(
        &OptionInputs::new(program, app),
        None,
        &OptionsHandle::default(),
    )
    .with_outfmt_text(crate::utils::os_bytes::os_str_bytes(&outfmt));
    if !handle.error_archive_enabled() {
        return apply(command, source, diagnostics);
    }
    let out = arguments.out.map(Path::to_path_buf);
    let mut diagnostics = DiagTee::new(diagnostics, handle.clone());
    apply(command, source, &mut diagnostics).inspect_err(|error| match archive {
        ErrorArchiveTo::CommandLine => {
            write_run_error_archive(Some(&handle), error, out.as_deref(), app, &outfmt)
        }
        ErrorArchiveTo::Bytes(bytes) => write_run_error_archive_into(&handle, error, bytes),
    })
}

/// Whether the arguments `command` give a strategy that is not imported yet ([`apply`] imports
/// it).
pub(crate) fn imports(command: &Commands) -> bool {
    arguments(command).is_some()
}

/// The running program of the arguments `command` and what it takes of them before the database
/// arguments, where they give a strategy that is not imported yet.
fn arguments(command: &Commands) -> Option<(Program, EarlyArguments<'_>)> {
    fn of<A: StrategyArgs>(args: &A) -> Option<(Program, EarlyArguments<'_>)> {
        args.imports().then(|| (A::PROGRAM, args.early()))
    }
    match command {
        Commands::Blastn(args) => of(args),
        Commands::Blastp(args) => of(args),
        Commands::Blastx(args) => of(args),
        Commands::Tblastn(args) => of(args),
        Commands::Tblastx(args) => of(args),
        _ => None,
    }
}

/// The import of the running program `A`'s arguments `args`, which `variant` gives as its
/// `Commands`.
fn import<A: StrategyArgs>(
    args: A,
    variant: fn(A) -> Commands,
    source: Source<'_>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    use crate::algorithm::{blastn::BlastnArgs, blastx::BlastxArgs, tblastx::TblastxArgs};
    use EProgram::{Blastn, Blastx, DiscMegablast, Megablast, Tblastx};
    let kept = args.kept();
    let program = A::PROGRAM.name();
    let start = start(
        &Command {
            path: &kept.path,
            source,
            program,
            override_query: kept.query.as_os_str() != "-",
            override_subject: kept.database.is_some(),
            use_index_set: kept.use_index,
        },
        A::PROGRAM,
        &kept.given,
        diagnostics,
    )?;
    let target = start.imported.program();
    if A::runs(target) {
        return import_as::<A>(start, kept, variant, diagnostics);
    }
    match (A::PROGRAM, target) {
        (Program::Blastn | Program::Blastx, Tblastx) => {
            import_as::<TblastxArgs>(start, kept, Commands::Tblastx, diagnostics)
        }
        (Program::Tblastx, Blastx) => {
            import_as::<BlastxArgs>(start, kept, Commands::Blastx, diagnostics)
        }
        (Program::Tblastx, Blastn | Megablast | DiscMegablast) => {
            import_as::<BlastnArgs>(start, kept, Commands::Blastn, diagnostics)
        }
        _ => {
            let _ = diagnostics.write_all(&ImportRun::lines(
                &start.imported.warnings,
                start.app.ncbi_name(),
            ));
            Err(start.unported_program(program))
        }
    }
}

/// The import as the arguments of the program `T` (the running program's or, for another
/// program's strategy, that program's). The import's warnings are written when it is done, whether
/// it gives arguments or an error: NCBI has posted them by then, so that every later error of the
/// run comes after them. A command line's are on its standard error (its run saves them for the
/// archive, [`before_database`]); the library API and LOSAT Web take them only before an error, and
/// their runs write them first ([`ImportRun::post_warnings`], at each program's entry). The
/// arguments are `T`'s `Commands` (`variant`).
///
/// [`before_database`]: crate::report::archive::read::import::before_database
fn import_as<T: StrategyArgs>(
    mut start: Start,
    kept: Kept,
    variant: fn(T) -> Commands,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    let imported = import_into::<T>(&mut start, kept);
    let _ = diagnostics.write_all(&ImportRun::lines(
        &start.imported.warnings,
        start.app.ncbi_name(),
    ));
    imported.map(variant)
}

/// The arguments of `losat <name>` with nothing else given (a program's defaults).
pub(crate) fn defaults_of(name: &str) -> Result<Commands> {
    let cli: super::Cli = super::try_parse_from(["losat", name])?;
    Ok(cli.command)
}
