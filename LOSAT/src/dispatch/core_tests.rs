//! The tests of the shared layer's items (`cli` and its reader, `ncbi_version`, `wording`,
//! `ncbi_xmlhelp`, `ncbi_app`, `blastinput`'s value conversions and list options, `writedb`) that
//! run or name programs: they live on the program side, under the command line's owner, in files
//! named after the module they test (`<old path with / -> _>.rs`), as the shared layer names no
//! program, in its tests neither (`tests/check_program_edges.py`).
//!
//! No NCBI counterpart: test plumbing.

mod blastinput_db_filter;
mod blastinput_value_parsers;
#[cfg(unix)]
mod cli;
mod cli_manual_refusals;
pub(crate) mod cli_options;
mod cli_syntax_cases;
mod cli_v2;
// The helpers of the tests that run makeblastdb, which the shared layer's tests use too
// (`writedb/tests.rs`).
#[path = "../../tests/makeblastdb_run_support/mod.rs"]
mod makeblastdb_run_support;
mod ncbi_app;
mod ncbi_version;
mod ncbi_xmlhelp;
mod wording;
mod writedb;
mod writedb_raw_source;
