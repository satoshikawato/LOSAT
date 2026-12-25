//! The command line's switch of the five programs that import a search strategy
//! (`-import_search_strategy`): the running program's arguments (its `Commands`) to the generic
//! import (`report::archive::read::import`, over the program's [`StrategyArgs`]) and the
//! imported arguments back, as the running program's or, for another program's strategy, that
//! program's `Commands`. The one import of the command line, the library API and LOSAT Web.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:532-628

use anyhow::Result;

use super::Commands;
use crate::blastinput::app::Program;
use crate::report::archive::read::import::{
    import_into, start, Command, ImportRun, Kept, Start, StrategyArgs,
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
    source: Option<&[u8]>,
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

/// Whether the arguments `command` give a strategy that is not imported yet ([`apply`] imports
/// it).
pub(crate) fn imports(command: &Commands) -> bool {
    match command {
        Commands::Blastn(args) => args.imports(),
        Commands::Blastp(args) => args.imports(),
        Commands::Blastx(args) => args.imports(),
        Commands::Tblastn(args) => args.imports(),
        Commands::Tblastx(args) => args.imports(),
        _ => false,
    }
}

/// The import of the running program `A`'s arguments `args`, which `variant` gives as its
/// `Commands`.
fn import<A: StrategyArgs>(
    args: A,
    variant: fn(A) -> Commands,
    source: Option<&[u8]>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    use crate::algorithm::{blastn::BlastnArgs, blastx::BlastxArgs, tblastx::TblastxArgs};
    use EProgram::{Blastn, Blastx, DiscMegablast, Megablast, Tblastx};
    let kept = args.kept();
    let program = A::PROGRAM.name();
    let start = start(
        &Command {
            path: &kept.path,
            bytes: source,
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
