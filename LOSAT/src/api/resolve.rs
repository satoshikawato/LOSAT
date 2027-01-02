//! The database that a search will use, found by the search's own opening, without a search.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:242-298
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1610-1748
#![warn(missing_docs, unused)]

use std::ffi::OsString;
use std::io::Write;
use std::path::PathBuf;

use super::error::Error;
use super::input::Inputs;
use super::program::Program;
use super::run::run_end;
use super::search::Search;
use super::start::CallStart;
use crate::algorithm::blastn::blast_engine::HeldBlastn;
use crate::algorithm::blastp::args::BlastpArgs;
use crate::algorithm::blastp::blast_engine::HeldBlastp;
use crate::algorithm::blastx::args::BlastxArgs;
use crate::algorithm::blastx::database::HeldBlastx;
use crate::algorithm::common::database_names::{DatabaseNames, DatabaseOptions};
use crate::algorithm::tblastn::HeldTblastn;
use crate::algorithm::tblastx::blast_engine::HeldTblastx;
use crate::cli::Commands;
use crate::utils::os_bytes::{os_string_from_bytes, path_from_bytes};

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:172-177
/// What the sequences of a database are ([`ResolvedDatabase::molecule`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Molecule {
    /// Nucleotide sequences (`blastdbcmd -metadata`: `"dbtype": "Nucleotide"`).
    Nucleotide,
    /// Protein sequences (`"dbtype": "Protein"`).
    Protein,
}

/// The database that a search will use ([`resolve_database`]). Each value is one that the
/// command line's `blastdbcmd` or NCBI's database reader gives for the same database.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct ResolvedDatabase {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1340-1343
    /// The directories in which the search looks for its database, in one string, as
    /// `blastdbcmd -show_blastdb_search_path` prints it: the working directory, those of
    /// `BLASTDB`, and those of the registry's `[BLAST] BLASTDB`.
    pub search_path: OsString,
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1079-1083
    /// The name of the database as the search keeps it (`# Database:` of outfmt 7): the value of
    /// `-db` without the white space at its ends, one or several names, with their directories.
    pub name: OsString,
    /// What its sequences are.
    pub molecule: Molecule,
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:1129-1154
    /// The paths of its volumes without extension, each once, also those that an alias file names.
    /// The symbolic links in their directories are followed on Unix, as NCBI's database reader
    /// follows them; a file that is a link keeps its name.
    pub volumes: Vec<PathBuf>,
    /// The paths of its alias files (`.nal`, `.pal`), also those that another alias file names.
    pub alias_files: Vec<PathBuf>,
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1610-1702
    /// The names of its files, sorted and without their directories: the `files` of
    /// `blastdbcmd -metadata`. It lists the files that are there; it is no check of the files that
    /// are missing.
    pub files: Vec<OsString>,
}

/// Finds the database that the search of `inputs` will use, without a search: it opens the
/// database as [`run`](super::run()) opens it, with the same options, search path, errors and
/// warnings, and closes it again. So a caller learns before a long search whether the database is
/// there and which files it is made of.
///
/// `inputs` are those of the search: [`Inputs::database`] with a name (the query records can be
/// empty: `Inputs::database(&[], "core_nt")`), or [`Inputs::strategy`] for the database of a
/// search strategy. The query is not read; with a name alone (no query records, query file or
/// pattern), a psiblast search with the options of an alignment query (`-msa_master_idx`,
/// `-ignore_msa_master`) resolves too. Inputs of subject records are an [`Error::Argv`].
///
/// The error is the one of [`run`](super::run()) for the same failure of the start or of the
/// database (no such database, an id list that the database cannot serve, the id of a masking
/// that it does not have). `diagnostics` receives what the search writes for its start and its
/// database, also before an error; with `-logfile` the file gets what the search writes there.
///
/// ```no_run
/// use losat::api::{resolve_database, validate, Inputs, Program};
///
/// # fn main() -> Result<(), losat::api::Error> {
/// let search = validate(Program::Blastp, &["-taxids", "9606"])?;
/// let mut diagnostics = Vec::new();
/// let database = resolve_database(&search, Inputs::database(&[], "swissprot"), &mut diagnostics)?;
/// for volume in &database.volumes {
///     println!("{}", volume.display());
/// }
/// # Ok(()) }
/// ```
///
/// # What it does not check or report
///
/// - Only `-db` is resolved: not the database of `-filtering_db`, a MegaBLAST index
///   (`-use_index`), a window masker file or the taxonomy name files.
/// - A file that a search opens first when it reads a sequence, a header or an id (`.nsq`, `.nhr`,
///   the indexes of the ids, and their protein forms) is not checked. A search that comes to read
///   one that is missing fails there; [`ResolvedDatabase::files`] does not have its name. The ids
///   of the hits, which a search looks up in its database, are not looked up here.
/// - The profile files of an `rpsblast` or `rpstblastn` database (`.aux`, `.loo`, `.rps`, `.freq`)
///   are neither checked nor in [`ResolvedDatabase::files`], and the warning of missing `.freq`
///   files is the search's alone. With composition-based statistics (the default) `rpsblast` looks
///   for the `.freq` files before it opens the database. Where it cannot resolve a name of `-db`,
///   its error is then "Cannot retrieve path to RPS database", as NCBI's rpsblast writes it, also
///   for a name in double quotes that holds a space, which this function finds. The error here says
///   what failed, as the search with `-comp_based_stats 0` does.
/// - Errors and warnings of the other options (`-matrix`, `-word_size`, `-outfmt`), which `run`
///   may report before those of the database, the warnings of a search strategy's import, and
///   LOSAT's refusals after the opening (of a report's format, the word size, the data of the
///   database's masks, a count of 0 sequences) are the search's alone.
/// - An alias file that gives its counts (`NSEQ` and `LENGTH`) and names an id list or an OID list
///   file (`OIDLIST`): a search writes the lines about that list, and meets the error of one that
///   cannot be read, at its first request of sequences, so neither is reported here. A search
///   with a list of its own (`-taxids`, `-seqidlist`, `-gilist` and the like) has the error at the
///   opening, and so has this function.
/// - Nothing stays open or locked: a search sees files that changed after this call.
/// - `-dryrun` changes nothing here: the database is resolved.
pub fn resolve_database(
    search: &Search,
    inputs: Inputs<'_>,
    diagnostics: &mut (dyn Write + Send),
) -> Result<ResolvedDatabase, Error> {
    if !inputs.database {
        return Err(Error::Argv(
            "the inputs have subject records, not a database: resolve_database takes \
             Inputs::database, or Inputs::strategy with a strategy of a database"
                .into(),
        ));
    }
    // A name alone is read as the opening of a session reads it, with a query of the kind that the
    // argv's options need (`Search::opening`).
    let name_alone = inputs.query.is_empty()
        && inputs.query_file.is_none()
        && inputs.phi_pattern.is_none()
        && inputs.strategy.is_none();
    let inputs = match name_alone {
        true => search.opening(inputs.subject_name),
        false => inputs,
    };
    let mut start = CallStart::new(search, inputs, &[], None, &mut *diagnostics)?;
    // The call's own diagnostic stream, which `run_end` reads.
    let _run = start.enter();
    let mut log = start.take_log();
    let mut names = None;
    let result = options_of(search.program(), start.command_ref()).and_then(|options| {
        let mut sink = log.sink(diagnostics, true);
        options.open(&start.settings(), &mut names, &mut sink)
    });
    run_end(result).map_err(|error| log.failed(&error))?;
    log.end()?;
    // An end without an error, NCBI's silent one too (`RunEnd::WithoutPost`: a header record's
    // `CEofException`), comes after `names` is set: no step before reads a header
    // (`restrict_database`), and the check of the first headers passes over the exception
    // (`SeqDb::has_parsed_seqids`).
    let names = names.expect("the opening of the database gave its names or an error");
    Ok(ResolvedDatabase::of(names))
}

/// The options of `command` that its opening of `-db` reads, as its program's search takes them:
/// the call's parsed argv of a search with `program`.
fn options_of(program: Program, command: &Commands) -> anyhow::Result<DatabaseOptions> {
    Ok(match command {
        Commands::Blastn(args) => DatabaseOptions {
            name: args.database_name(),
            seqtype: HeldBlastn::SEQTYPE,
            filter: args.db_filter.clone(),
            mask: args.db_mask.option(),
            program: args.app().name(),
            app: args.app().ncbi_name(),
        },
        Commands::Blastp(args) => blastp_options(args),
        // Their searches are blastp's engine's, of these arguments (`run::psiblast_args`,
        // `run::deltablast_args`, `run::search_database`).
        Commands::Psiblast(args) => blastp_options(&args.clone().into_blastp_args()?),
        Commands::Deltablast(args) => blastp_options(&args.clone().into_blastp_args()?),
        Commands::Rpsblast(args) => blastp_options(&args.clone().into_blastp_args()?),
        Commands::Blastx(args) => blastx_options(args),
        // Its search is blastx's engine's.
        Commands::Rpstblastn(args) => blastx_options(&args.clone().into_blastx_args()?),
        Commands::Tblastn(args) => DatabaseOptions {
            name: args.database_name(),
            seqtype: HeldTblastn::SEQTYPE,
            filter: args.db_filter.clone(),
            mask: args.db_mask.option(),
            program: "TBLASTN",
            app: "tblastn",
        },
        Commands::Tblastx(args) => DatabaseOptions {
            name: args.database_name(),
            seqtype: HeldTblastx::SEQTYPE,
            filter: args.db_filter.clone(),
            mask: args.db_mask.option(),
            program: args.app().name(),
            app: args.app().ncbi_name(),
        },
        Commands::Makedb(_) | Commands::Rpsbproc(_) => match program {
            // A program added to the library does not build here until its search has an arm
            // above.
            Program::Blastn
            | Program::Blastp
            | Program::Blastx
            | Program::Tblastn
            | Program::Tblastx
            | Program::Psiblast
            | Program::Deltablast
            | Program::Rpsblast
            | Program::Rpstblastn => {
                unreachable!("Program::parse admits the search programs only")
            }
        },
    })
}

/// The options of blastp's engine.
fn blastp_options(args: &BlastpArgs) -> DatabaseOptions {
    DatabaseOptions {
        name: args.database_name(),
        seqtype: HeldBlastp::SEQTYPE,
        filter: args.db_filter.clone(),
        mask: args.db_mask.option(),
        program: args.app.name(),
        app: args.app.ncbi_name(),
    }
}

/// The options of blastx's engine.
fn blastx_options(args: &BlastxArgs) -> DatabaseOptions {
    DatabaseOptions {
        name: args.database_name(),
        seqtype: HeldBlastx::SEQTYPE,
        filter: args.db_filter.clone(),
        mask: args.db_mask.option(),
        program: args.program().refusal,
        app: args.program().app,
    }
}

impl ResolvedDatabase {
    fn of(names: DatabaseNames) -> Self {
        let paths = |paths: Vec<Vec<u8>>| paths.into_iter().map(path_from_bytes).collect();
        Self {
            search_path: os_string_from_bytes(names.search_path),
            name: os_string_from_bytes(names.name),
            molecule: match names.protein {
                true => Molecule::Protein,
                false => Molecule::Nucleotide,
            },
            volumes: paths(names.volumes),
            alias_files: paths(names.alias_files),
            files: names.files.into_iter().map(os_string_from_bytes).collect(),
        }
    }
}

#[cfg(test)]
#[path = "resolve_tests.rs"]
mod tests;
