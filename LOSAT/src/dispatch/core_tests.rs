//! The tests of the shared layer's items (`cli`, `ncbi_version`, `wording`, `writedb`) that run or
//! name programs: they live on the program side, under the command line's owner, in files named
//! after the module they test (`<old path with / -> _>.rs`), as the shared layer names no program,
//! in its tests neither (`tests/check_program_edges.py`).
//!
//! No NCBI counterpart: test plumbing.

mod cli_manual_refusals;
// The helpers of the tests that run makeblastdb, which the shared layer's tests use too
// (`writedb/tests.rs`).
#[path = "../../tests/makeblastdb_run_support/mod.rs"]
mod makeblastdb_run_support;
mod ncbi_version;
mod wording;
mod writedb;
mod writedb_raw_source;
