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
use crate::algorithm::blastx::database::HeldBlastx;
use crate::algorithm::common::database::{
    open_names_at_formatter, open_restricted, open_search_database_naming, FormatterReads,
    SearchOpening,
};
use crate::algorithm::tblastn::HeldTblastn;
use crate::algorithm::tblastx::blast_engine::HeldTblastx;
use crate::blastinput::db_filter::DbFilterArgs;
use crate::blastinput::db_mask::DbMaskOption;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::Commands;
use crate::report::archive::RunDiagnostics;
use crate::seqdb::{SearchProfiles, SeqDb, SeqType, VolumePaths};
use crate::utils::os_bytes::{os_string_from_bytes, path_from_bytes};
use crate::writedb::metadata::db_files_metadata;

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
    /// The name of the database as the search keeps it and its reports show it: the value of
    /// `-db` without the white space at its ends, one or several names.
    pub name: OsString,
    /// What its sequences are.
    pub molecule: Molecule,
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:1132-1154
    /// The paths of its volumes without extension, each once, also those that an alias file names.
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
/// search strategy. The query is not read. Inputs of subject records are an [`Error::Argv`].
///
/// The error is the one of [`run`](super::run()) for the same failure of the start or of the
/// database (no such database, a list or a masking that the database cannot serve). `diagnostics`
/// receives what the search writes for its start and its database, also before an error; with
/// `-logfile` the file gets what the search writes there.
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
///   `.nog` and their protein forms) is not checked. A search of a database without it fails there;
///   [`ResolvedDatabase::files`] does not have its name.
/// - Errors and warnings of the other options (`-matrix`, `-word_size`, `-outfmt`), which `run`
///   may report before those of the database, the warnings of a search strategy's import, and
///   LOSAT's refusals that depend on a report's format or on the word size are the search's alone.
/// - The lines that a search writes at its first request of sequences (those of an alias file's id
///   list, where the alias file gives its counts) are not in `diagnostics`.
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
    let mut start = CallStart::new(search, inputs, &[], &mut *diagnostics)?;
    // The call's own diagnostic stream, which `run_end` reads.
    let _run = start.enter();
    let mut log = start.take_log();
    let mut resolved = None;
    let result = DatabaseOptions::of(search.program(), start.command_ref()).and_then(|options| {
        let mut sink = log.sink(diagnostics, true);
        options.resolve(&start.settings(), &mut resolved, &mut sink)
    });
    run_end(result).map_err(|error| log.failed(&error))?;
    log.end()?;
    // An end without an error, NCBI's silent one too (`RunEnd::WithoutPost`: a header record's
    // `CEofException`), comes after `resolved` is set: no step before reads a header
    // (`restrict_database`), and the check of the first headers passes over the exception
    // (`SeqDb::has_parsed_seqids`).
    Ok(resolved.expect("the opening of the database gave its names or an error"))
}

/// The options of a search that its opening of `-db` reads, as its program's search takes them.
struct DatabaseOptions {
    /// The `-db` value as NCBI keeps it.
    name: Option<Vec<u8>>,
    seqtype: SeqType,
    filter: DbFilterArgs,
    mask: Option<DbMaskOption>,
    /// The program that LOSAT's refusals name.
    program: &'static str,
    /// The running application, the prefix of the warnings.
    app: &'static str,
}

impl DatabaseOptions {
    /// The options of `command`, the call's parsed argv of a search with `program`.
    fn of(program: Program, command: &Commands) -> anyhow::Result<Self> {
        Ok(match command {
            Commands::Blastn(args) => Self {
                name: args.database_name(),
                seqtype: HeldBlastn::SEQTYPE,
                filter: args.db_filter.clone(),
                mask: args.db_mask.option(),
                program: args.app().name(),
                app: args.app().ncbi_name(),
            },
            Commands::Blastp(args) => Self::blastp(args),
            // Its search is blastp's engine's, of these arguments (`run::psiblast_args`).
            Commands::Psiblast(args) => Self::blastp(&args.clone().into_blastp_args()?),
            Commands::Blastx(args) => Self {
                name: args.database_name(),
                seqtype: HeldBlastx::SEQTYPE,
                filter: args.db_filter.clone(),
                mask: args.db_mask.option(),
                program: args.program().refusal,
                app: args.program().app,
            },
            Commands::Tblastn(args) => Self {
                name: args.database_name(),
                seqtype: HeldTblastn::SEQTYPE,
                filter: args.db_filter.clone(),
                mask: args.db_mask.option(),
                program: "TBLASTN",
                app: "tblastn",
            },
            Commands::Tblastx(args) => Self {
                name: args.database_name(),
                seqtype: HeldTblastx::SEQTYPE,
                filter: args.db_filter.clone(),
                mask: args.db_mask.option(),
                program: args.app().name(),
                app: args.app().ncbi_name(),
            },
            Commands::Rpsblast(_)
            | Commands::Deltablast(_)
            | Commands::Rpstblastn(_)
            | Commands::Makedb(_)
            | Commands::Rpsbproc(_) => match program {
                // A program added to the library does not build here until its search has an arm
                // above.
                Program::Blastn
                | Program::Blastp
                | Program::Blastx
                | Program::Tblastn
                | Program::Tblastx
                | Program::Psiblast => {
                    unreachable!("Program::parse admits the search programs only")
                }
            },
        })
    }

    /// The options of blastp's engine.
    fn blastp(args: &BlastpArgs) -> Self {
        Self {
            name: args.database_name(),
            seqtype: HeldBlastp::SEQTYPE,
            filter: args.db_filter.clone(),
            mask: args.db_mask.option(),
            program: args.app.name(),
            app: args.app.ncbi_name(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:173-220
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153
    /// Opens the database by the search's own functions, in the search's order: the list, the
    /// opening with its list and mask, then what NCBI's formatter opens and reads of it. Its names
    /// go to `resolved` before the formatter's reads.
    fn resolve(
        &self,
        settings: &ApplicationSettings,
        resolved: &mut Option<ResolvedDatabase>,
        diagnostics: &mut dyn Write,
    ) -> anyhow::Result<()> {
        let name = self
            .name
            .as_deref()
            .ok_or_else(crate::blastinput::app::missing_subject_error)?;
        let (program, app, mask) = (self.program, self.app, self.mask.as_ref());
        let mut posts = RunDiagnostics::new(&mut *diagnostics, None);
        let list = self.filter.resolve(settings, app, &mut posts)?;
        let mut paths = VolumePaths::default();
        let opened = open_search_database_naming(name, self.seqtype, settings, Some(&mut paths));
        let opening = SearchOpening {
            name,
            seqtype: self.seqtype,
            settings,
            list: list.as_ref(),
            mask,
            // The RPS searches', which the library does not run.
            profiles: SearchProfiles::None,
            program,
            app,
        };
        let db = open_restricted(&opening, Some(opened), &mut posts)?;
        *resolved = Some(ResolvedDatabase::of(&db, name, paths));
        open_names_at_formatter(&db, name, mask, program, app, None, None, diagnostics)?;
        FormatterReads::of(settings).read(&db, program)
    }
}

impl ResolvedDatabase {
    /// The values of the database `db`, opened as `name`, whose opening found `paths`.
    fn of(db: &SeqDb, name: &[u8], paths: VolumePaths) -> Self {
        let protein = db.seqtype() == SeqType::Protein;
        let lmdbs = db.lmdb_file_names();
        let (_, _, files) =
            db_files_metadata(&paths.volumes, &paths.alias_files, &lmdbs, protein, b"");
        Self {
            search_path: os_string_from_bytes(
                db.search_path()
                    .map(|path| path.as_bytes().to_vec())
                    .unwrap_or_default(),
            ),
            name: os_string_from_bytes(name.to_vec()),
            molecule: match db.seqtype() {
                SeqType::Protein => Molecule::Protein,
                SeqType::Nucleotide => Molecule::Nucleotide,
            },
            volumes: paths.volumes.into_iter().map(path_from_bytes).collect(),
            alias_files: paths.alias_files.into_iter().map(path_from_bytes).collect(),
            files: files.into_iter().map(os_string_from_bytes).collect(),
        }
    }
}

#[cfg(test)]
#[path = "resolve_tests.rs"]
mod tests;
