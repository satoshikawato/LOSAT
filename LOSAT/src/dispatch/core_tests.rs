//! The tests of the shared layer's items (`cli` and its reader, `ncbi_version`, `wording`,
//! `ncbi_xmlhelp`, `ncbi_app` and its argument reader `args`, `blastinput`'s value conversions and
//! list options, `writedb`, `report::archive`'s strategy reader and requests, `seqdb`'s search
//! path and RPS-BLAST databases) that run or name programs, or that read files named from the
//! working directory, `LOSAT/`: they live on the program side, under the command line's owner, in
//! files named after the module they test (`<old path with / -> _>.rs`), as the shared layer names
//! no program, in its tests neither (`tests/check_program_edges.py`), and runs its tests in its
//! own directory once it is a crate of its own.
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
mod ncbi_app_args;
mod ncbi_version;
mod ncbi_xmlhelp;
mod report_archive_option_walk;
mod report_archive_read_strategy;
#[cfg(unix)]
mod seqdb;
mod seqdb_rps;
mod seqdb_rps_cd_data;
mod wording;
mod writedb;
mod writedb_raw_source;
