//! A search strategy file as an input of a search (`-import_search_strategy` of the command line,
//! line RG item F2-4).
//!
//! The command line reads the file named by `-import_search_strategy` in `RecoverSearchStrategy`
//! and the engine's import (`import::apply`) turns it into the arguments of the strategy's
//! program, with the queries and the subjects (or the database's name) that the strategy
//! carries. The library API and LOSAT Web ABI v2 give the strategy as bytes and come through the
//! same import: one engine path (`apply`), then the program's `run_local` over records, as for
//! any other search.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:606-628
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3837
#![warn(missing_docs, unused)]

use std::path::Path;

use super::error::{after_lines, chain_bytes, input_after_lines, Error};
use super::input::read_search_inputs;
use super::program::Program;
use super::search::Search;
use crate::cli::Commands;
use crate::record::FastaRecord;

/// What a strategy file gives a search: the arguments as the import made them, and the queries
/// and subjects that the strategy carries as FASTA bytes.
#[derive(Debug)]
pub struct Applied {
    /// The arguments of the strategy's program with the strategy's options set (the engine's
    /// import): the search's program's, or another's where the search's program runs another
    /// program's strategy as the command line does.
    pub command: Commands,
    /// The strategy's queries (NCBI's temporary FASTA file), empty when it has none.
    pub queries: Vec<u8>,
    /// The strategy's subject sequences as FASTA text, empty for a database or none.
    pub subjects: Vec<u8>,
    /// The strategy's database name, when its subject is one.
    pub database: Option<String>,
}

/// An import that failed ([`apply`]): the command line's messages (`ImportError`: the warnings
/// and the error, held apart), the error archive that the command line writes as its output for
/// the same arguments (NCBI's `PrintErrorArchive`: an `-outfmt` of 11), empty where it writes
/// none, and NCBI's message of the error. LOSAT Web holds it with the run's import, and each reading
/// of the argv takes a copy.
#[derive(Clone, Debug)]
pub struct Failed {
    /// The command line's messages: the warnings posted before the error, and the error.
    pub error: ImportError,
    /// The command line's output: the error archive, or nothing.
    pub archive: Vec<u8>,
    /// NCBI's message of the error (a `NativeError`'s text), which the command line posts where
    /// the run's messages go (`cli::exit_on_native_error`: the file of TBLASTX's `-logfile`);
    /// `None` for LOSAT's own refusals, which the command line writes to its standard error alone.
    pub native: Option<Vec<u8>>,
}

impl Failed {
    /// LOSAT's own error `error` (`chain_bytes`, or LOSAT Web's refusal of the strategy's program)
    /// before or after the import (no `NativeError`), with no warnings before it, for which the
    /// command line writes no archive.
    pub fn losat_error(error: Vec<u8>) -> Self {
        Self {
            error: ImportError {
                lines: Vec::new(),
                error,
                status: crate::cli::REFUSAL_STATUS,
            },
            archive: Vec::new(),
            native: None,
        }
    }

    /// Whether the command line's run of the arguments writes an output for this failure, its
    /// error archive (`-outfmt 11`): LOSAT Web's run of the argv is then its outcome, as a search
    /// that fails is (`validate` passes the argv, `register_inputs` gives handles that hold no
    /// records, and `run` emits the archive and ends with the error); without one the argv is
    /// refused with the error, as the command line's run of it writes nothing but the error.
    pub fn has_output(&self) -> bool {
        !self.archive.is_empty()
    }
}

/// The messages of an import that failed (`apply`): the warnings that the command line has written
/// to its standard error before the error, and the error's text (`chain_bytes`: with a line end
/// where the command line writes NCBI's message as it is, without one where it writes `Error: `
/// before LOSAT's own refusal), held apart. The two come together only in `after_lines`: LOSAT
/// Web's text of the failure (`text`) and the library's error (`into_error`).
#[derive(Clone, Debug)]
pub struct ImportError {
    /// The warnings that the command line has written before the error.
    pub lines: Vec<u8>,
    /// The error's text, as a run's error has it.
    pub error: Vec<u8>,
    /// The exit status with which the command line ends for the error (`cli::exit_status`).
    pub(crate) status: i32,
}

/// The library's refusal of a strategy whose text ends where its first value is expected
/// (`ImportError::into_error`).
const ENDS_EARLY: &[u8] = b"the search strategy ends before its first value";

impl ImportError {
    /// The command line's standard error of the failed import (`after_lines`): the warnings, then
    /// the error, with `Error: ` and a line end where LOSAT's own refusal comes after them; the
    /// error alone without warnings.
    pub fn text(&self) -> Vec<u8> {
        after_lines(&self.lines, self.error.clone())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
    /// The library's error of the failed import (`Error::Input`): its text without its last line
    /// end, as every `Error::Input` (`input_after_lines`). A strategy that ends where its first
    /// value is expected ends the command line's run with exit status 0 and without a word
    /// (`cli::NativeError::silent_end`, `CATCH_ALL`'s end of a `CEofException`). The library has no
    /// strategy to give there, so this is its own refusal (`ENDS_EARLY`, `REFUSAL_STATUS`): an
    /// error without a text and with the status 0 would end a caller's program as if it had
    /// searched.
    pub(crate) fn into_error(self) -> Error {
        if self.status == 0 {
            return input_after_lines(&self.lines, ENDS_EARLY.to_vec(), crate::cli::REFUSAL_STATUS);
        }
        input_after_lines(&self.lines, self.error, self.status)
    }
}

/// The file that the argv's `-import_search_strategy` names, as the parser kept it.
pub fn import_name(command: &Commands) -> Option<&Path> {
    match command {
        Commands::Blastp(args) => args.import_search_strategy.as_deref(),
        Commands::Tblastn(args) => args.import_search_strategy.as_deref(),
        Commands::Blastn(args) => args.import_search_strategy.as_deref(),
        Commands::Tblastx(args) => args.import_search_strategy.as_deref(),
        Commands::Blastx(args) => args.import_search_strategy.as_deref(),
        Commands::Psiblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpsblast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => None,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:606-628
/// `RecoverSearchStrategy` of the arguments `command` (parsed with an `-import_search_strategy`
/// of any name) over the strategy `bytes` that the caller holds under that name (`None`: it holds
/// no file of that name, the command line's file that is not accessible): the engine's import
/// (`import::apply`), the one the command line runs at the start of its run. The options the
/// command line may give besides (`-outfmt`, `-num_threads`, `-query_loc` ...) are those that the
/// strategy's import takes from them, as there. A strategy of another program is that program's
/// arguments where the command line runs it so (blastn and blastx running a TBLASTX strategy,
/// tblastx a BLASTX or BLASTN one). The strategy's queries and subjects move out of the arguments
/// into `Applied`: the search reads them as records and the arguments keep no copy.
///
/// Errors are the command line's messages, apart from the warnings it posts before them
/// (`Failed::error`, an `ImportError`): a file that is not a strategy is NCBI's error that the
/// strategy cannot be read, and a strategy of another program that the command line does not run
/// or with a PSSM query is refused as there. The import is the command line's at the start of its
/// run (`import::apply_in_run`), whose error archive ([`Failed::archive`]) is what the command
/// line's output of the same arguments holds.
pub fn apply(command: Commands, bytes: Option<&[u8]>) -> Result<Applied, Failed> {
    use crate::report::archive::read::import;
    #[cfg(test)]
    tests::APPLIED.with(|count| count.set(count.get() + 1));
    if !import::imports(&command) {
        return Err(Failed::losat_error(
            b"-import_search_strategy is not supported by this program of LOSAT".to_vec(),
        ));
    }
    // The warnings that the command line posts before a failure (to its standard error) come
    // before the error, as the two come on a terminal.
    let mut posted = Vec::new();
    let mut archive = Vec::new();
    let command = import::apply_in_run(
        command,
        bytes.map_or(import::Source::Missing, import::Source::Bytes),
        &mut posted,
        import::ErrorArchiveTo::Bytes(&mut archive),
    )
    .map_err(|error| Failed {
        native: crate::cli::NativeError::caught(&error).map(|native| native.text().into_owned()),
        error: ImportError {
            lines: posted,
            error: chain_bytes(&error),
            status: crate::cli::exit_status(&error),
        },
        archive,
    })?;
    let text = |held: Option<&std::sync::Arc<import::StrategyText>>| {
        held.map_or(Ok(Vec::new()), |text| text.take())
            .map_err(|error| Failed::losat_error(chain_bytes(&error)))
    };
    let run = import_run(&command);
    let queries = text(run.and_then(|run| run.queries.as_ref()))?;
    let subjects = text(run.and_then(|run| run.subjects.as_ref()))?;
    let database = database_of(&command);
    Ok(Applied {
        command,
        queries,
        subjects,
        database,
    })
}

/// The program whose arguments `command` holds: after an import, the strategy's program
/// (`Applied::command`).
pub fn program_of(command: &Commands) -> Option<Program> {
    Some(match command {
        Commands::Blastp(_) => Program::Blastp,
        Commands::Tblastn(_) => Program::Tblastn,
        Commands::Blastn(_) => Program::Blastn,
        Commands::Tblastx(_) => Program::Tblastx,
        Commands::Blastx(_) => Program::Blastx,
        _ => return None,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3810-3820
/// What the run of the applied arguments `command`, which writes the output formats `outfmts`,
/// writes to `diagnostics` before it reads its inputs, and the error that ends it there: the
/// import's warnings, LOSAT's check of the thread count, `-query_loc` and the formatting handler
/// (`import::before_inputs`). An error of the run's inputs or database comes after these lines.
/// `open` makes the run's `-out` file, where the command line makes it: between the error of
/// `-query_loc` and those of the formats. Nothing, and no file, for arguments without an import.
pub fn before_inputs(
    command: &Commands,
    outfmts: &[&[u8]],
    diagnostics: &mut dyn std::io::Write,
    open: impl FnOnce() -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    use crate::report::archive::read::import;
    match command {
        Commands::Blastp(args) => import::before_inputs(args, outfmts, diagnostics, open),
        Commands::Tblastn(args) => import::before_inputs(args, outfmts, diagnostics, open),
        Commands::Blastn(args) => import::before_inputs(args, outfmts, diagnostics, open),
        Commands::Tblastx(args) => import::before_inputs(args, outfmts, diagnostics, open),
        Commands::Blastx(args) => import::before_inputs(args, outfmts, diagnostics, open),
        _ => Ok(()),
    }
}

/// The checks of that run before it reads its sequences (`import::checks_before_query`).
fn checks_before_query(command: &Commands) -> anyhow::Result<()> {
    use crate::report::archive::read::import;
    match command {
        Commands::Blastp(args) => import::checks_before_query(args),
        Commands::Tblastn(args) => import::checks_before_query(args),
        Commands::Blastn(args) => import::checks_before_query(args),
        Commands::Tblastx(args) => import::checks_before_query(args),
        Commands::Blastx(args) => import::checks_before_query(args),
        _ => Ok(()),
    }
}

/// What that run writes after its database arguments and before the check of its options
/// (`ImportRun::after_database`): the index arguments' error, else the warnings of the options
/// that the strategy replaces. An error of the options comes after these lines.
pub fn after_database(
    command: &Commands,
    diagnostics: &mut dyn std::io::Write,
) -> anyhow::Result<()> {
    crate::report::archive::read::import::ImportRun::after_database(
        import_run(command),
        diagnostics,
    )
}

/// The import run state of the applied arguments (the files and the warnings of the strategy).
pub(super) fn import_run(
    command: &Commands,
) -> Option<&crate::report::archive::read::import::ImportRun> {
    match command {
        Commands::Blastp(args) => args.import.as_ref(),
        Commands::Tblastn(args) => args.import.as_ref(),
        Commands::Blastn(args) => args.import.as_ref(),
        Commands::Tblastx(args) => args.import.as_ref(),
        Commands::Blastx(args) => args.import.as_ref(),
        _ => None,
    }
}

/// The query range that the strategy gives (`-query_loc` of the command line's import comes from
/// the strategy's `QueryRange`, `Start::run`): the search's range where the argv has none.
pub fn query_range(command: &Commands) -> Option<crate::blastinput::seq_range::SequenceRange> {
    import_run(command).and_then(|run| run.query_range)
}

/// The database that the applied arguments search (`-db`), when the strategy's subject is one.
fn database_of(command: &Commands) -> Option<String> {
    let db = match command {
        Commands::Blastp(args) => args.db.as_deref(),
        Commands::Tblastn(args) => args.db.as_deref(),
        Commands::Blastn(args) => args.db.as_deref(),
        Commands::Tblastx(args) => args.db.as_deref(),
        Commands::Blastx(args) => args.db.as_deref(),
        _ => None,
    };
    db.map(|name| name.to_string_lossy().into_owned())
}

/// Sets the arguments' `-out` (the file of `run_to_file`).
fn set_out(command: &mut Commands, path: &Path) {
    let path = Some(path.to_path_buf());
    match command {
        Commands::Blastp(args) => args.out = path,
        Commands::Tblastn(args) => args.out = path,
        Commands::Blastn(args) => args.out = path,
        Commands::Tblastx(args) => args.out = path,
        Commands::Blastx(args) => args.out = path,
        _ => {}
    }
}

/// A search strategy read for a search (`Search::read_strategy`): the options that the
/// command line's import takes from the search's argv and from the strategy, and the queries and
/// subjects (or the database) that the strategy carries. [`Inputs::strategy`](super::Inputs::strategy)
/// searches them; the search is the one that read the strategy.
#[derive(Debug)]
pub struct Strategy {
    program: Program,
    argv: Vec<String>,
    /// The arguments of the engine's import of the strategy file, made once when the strategy is
    /// read: each of the search's calls takes a copy (`command`). The sequence texts are not here
    /// (they became the records below), and each copy has the import's warnings, which the call's
    /// run writes first (`ImportRun::post_warnings`). Nothing changes them after the read, so a
    /// call that panics leaves them whole: the strategy stays unwind-safe, as
    /// [`Inputs`](super::Inputs) and [`Batches`](super::Batches) that refer to it are, although the
    /// arguments hold trait objects (the window masker's counts source).
    applied: std::panic::AssertUnwindSafe<Commands>,
    queries: Vec<FastaRecord>,
    /// How the reading of the strategy's queries ended (`InputRecords::query_end`), which the
    /// search meets where the command line's query batches meet it.
    query_end: super::QueryEnd,
    subjects: Vec<FastaRecord>,
    database: Option<String>,
    /// The ids of the reading of the records under `-parse_deflines` (`InputRecords::id_scope`),
    /// which the search of them keeps (`Inputs::strategy`).
    id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
}

impl Strategy {
    /// The records of the strategy's queries.
    pub(crate) fn queries(&self) -> &[FastaRecord] {
        &self.queries
    }

    /// How the reading of the strategy's queries ended.
    pub(crate) fn query_end(&self) -> &super::QueryEnd {
        &self.query_end
    }

    /// The records of the strategy's subjects, none for a database.
    pub(crate) fn subjects(&self) -> &[FastaRecord] {
        &self.subjects
    }

    /// The strategy's database name.
    pub(crate) fn database(&self) -> Option<&str> {
        self.database.as_deref()
    }

    /// The ids of the reading of the strategy's records (`InputRecords::id_scope`).
    pub(crate) fn id_scope(&self) -> Option<&std::sync::Arc<crate::seqid::id_scope::IdScope>> {
        self.id_scope.as_ref()
    }

    /// What the strategy makes a search read (its import's `ImportRun::reads`): the input set of
    /// a call's refusal of a `-logfile` that names one of them (`Inputs::supplied`).
    pub(crate) fn reads(&self) -> Option<&crate::report::archive::read::import::StrategyReads> {
        import_run(&self.applied.0).map(|run| &run.reads)
    }

    /// The arguments of `search`, which must be the search that read this strategy.
    pub(crate) fn command(&self, search: &Search) -> Result<Commands, Error> {
        if search.program() != self.program || search.argv() != self.argv {
            return Err(Error::Argv(
                "the search strategy was read for another search: read it with the search that runs it"
                    .into(),
            ));
        }
        // The import was made once, at the reading of the strategy (`Search::read_strategy`): the
        // arguments of a call are a copy of it, with the import's warnings for the call, and no
        // sequence text, as the call searches the records read once. The search's `-out` is the
        // only thing of the call that the copy takes.
        let mut command = self.applied.0.clone();
        if let Some(path) = search.out_path() {
            set_out(&mut command, path);
        }
        Ok(command)
    }
}

impl Search {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:128-133
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3836
    /// Reads a search strategy file for this search: the command line's `-import_search_strategy
    /// FILE`, with the file's bytes. The strategy's options become the search's, set on the
    /// program's defaults in the file's order; of this search's argv only the options that NCBI's
    /// import takes from the command line count (the formatting options, `-num_threads`,
    /// `-query_loc`, `-parse_deflines`, `-lcase_masking`, `-strand` ...), and the others are
    /// ignored with NCBI's warnings, which the search writes to its diagnostics first. The
    /// strategy's queries and subjects (or its database) are the inputs of
    /// [`Inputs::strategy`](super::Inputs::strategy); a strategy's subjects are searched once
    /// with the argv's `-num_threads`, and the output is that of `-num_threads 1`, as on the
    /// command line.
    ///
    /// A strategy of another program runs as that program where the command line runs it so
    /// (blastn and blastx with a TBLASTX strategy, tblastx with a BLASTX or BLASTN one): the
    /// records are read as that program reads them.
    ///
    /// The error is the command line's (but for a file that ends right after its header, such as
    /// `Blast4-request ::= `, with which the command line ends well without a word: the library
    /// refuses it): a file that is not a strategy, a strategy of a program the
    /// strategy of which is not run by this one, a strategy the engine does not run yet (a PSSM
    /// query, standard XML, a query by Seq-id), `-import_search_strategy`'s refusal for psiblast,
    /// or an error of the reading of the strategy's sequences, after the import's warnings, which
    /// the command line has written by then. An error of the thread count or of `-query_loc`,
    /// which the command line meets before it reads the sequences, comes in the place of the
    /// latter. The formatting options' warnings, which the command line writes between the
    /// import's warnings and the error, depend on the output formats, which only the search's run
    /// knows: they are not in the error.
    pub fn read_strategy(&self, strategy: &[u8]) -> Result<Strategy, Error> {
        // No call has started (`validate` reads its argv so too): the posts of an argument error
        // are the error's.
        let command = self.strategy_command()?;
        // The argv has no `-outfmt` (`API_OWNED`): no error archive.
        let applied = apply(command, Some(strategy)).map_err(|failed| failed.error.into_error())?;
        let records = read_search_inputs(
            program_of(&applied.command).unwrap_or(self.program()),
            &applied.command,
            None,
            true,
            &applied.queries[..],
            &applied.subjects[..],
        )
        .map_err(|error| match import_run(&applied.command) {
            // The command line's run checks the thread count and `-query_loc` before it reads the
            // sequences.
            Some(run) => match checks_before_query(&applied.command) {
                Err(earlier) => input_after_lines(
                    &run.warning_lines(),
                    chain_bytes(&earlier),
                    crate::cli::exit_status(&earlier),
                ),
                Ok(()) => error.after(&run.warning_lines()),
            },
            None => error.into(),
        })?;
        Ok(Strategy {
            program: self.program(),
            argv: self.argv().to_vec(),
            applied: std::panic::AssertUnwindSafe(applied.command),
            queries: records.query,
            query_end: records.query_end,
            subjects: records.subject,
            database: applied.database,
            id_scope: records.id_scope,
        })
    }
}

#[cfg(test)]
#[path = "strategy_tests.rs"]
mod tests;
