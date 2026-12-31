//! `Search.resolve`: the database that a search will use, by the search's own opening of it
//! (`api::resolve_database`), without a search.

use std::ffi::OsString;
use std::path::PathBuf;

use losat::api::{self, Inputs, Molecule, Program, ResolvedDatabase};
use pyo3::prelude::*;
use pyo3::types::PyBytes;

use crate::search::checked;
use crate::{exception, Failure, Written};

/// The search path, the name, the molecule, the volumes, the alias files, the files and the
/// diagnostics. A name or path becomes a `str` as `os.fsdecode` makes it, so that it opens again.
type ResolvedRow<'py> = (
    OsString,
    OsString,
    &'static str,
    Vec<OsString>,
    Vec<OsString>,
    Vec<OsString>,
    Bound<'py, PyBytes>,
);

/// psiblast's options that its parser takes with an alignment query only.
const ALIGNMENT_OPTIONS: [&str; 2] = ["msa_master_idx", "ignore_msa_master"];

/// The inputs of a search of `argv` against `database`, without a query. An argv with an option
/// of an alignment query is one of `-in_msa`: a name stands for its file, which no resolution
/// reads (as in the opening of a session).
fn inputs<'a>(program: Program, argv: &[String], database: &'a str) -> Inputs<'a> {
    let of_alignment = |word: &String| {
        let key = word.split('=').next().unwrap_or_default();
        let name = key.strip_prefix('-').unwrap_or_default();
        ALIGNMENT_OPTIONS.contains(&name.strip_prefix('-').unwrap_or(name))
    };
    if program == Program::Psiblast && argv.iter().any(of_alignment) {
        Inputs::msa_database("alignment".as_ref(), database)
    } else {
        Inputs::database(&[], database)
    }
}

fn strings(paths: Vec<PathBuf>) -> Vec<OsString> {
    paths.into_iter().map(PathBuf::into_os_string).collect()
}

/// The database that the search of `program` with `argv` opens for `-db database`. An error is
/// the search's, with the diagnostics written before it.
#[pyfunction]
pub fn resolve<'py>(
    py: Python<'py>,
    program: &str,
    argv: Vec<String>,
    database: &str,
) -> PyResult<ResolvedRow<'py>> {
    let mut diagnostics = Vec::new();
    let resolved = py.detach(|| {
        let search = checked(program, &argv)?;
        let inputs = inputs(search.program(), &argv, database);
        api::resolve_database(&search, inputs, &mut diagnostics)
    });
    let ResolvedDatabase {
        search_path,
        name,
        molecule,
        volumes,
        alias_files,
        files,
        ..
    } = match resolved {
        Ok(database) => database,
        Err(error) => {
            let written = Box::new(Written {
                diagnostics,
                ..Written::default()
            });
            return Err(exception(Failure { error, written }));
        }
    };
    // `Molecule` has these two values; it is open to more (`non_exhaustive`).
    let molecule = match molecule {
        Molecule::Nucleotide => "Nucleotide",
        _ => "Protein",
    };
    Ok((
        search_path,
        name,
        molecule,
        strings(volumes),
        strings(alias_files),
        files,
        PyBytes::new(py, &diagnostics),
    ))
}
