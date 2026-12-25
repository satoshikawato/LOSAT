//! The tests of the shared layer's items (`cli`, `ncbi_version`) that run or name programs: they
//! live on the program side, under the command line's owner, in files named after the module they
//! test (`<old path with / -> _>.rs`; crate split PLAN §3.2, stage S1b-5).
//!
//! No NCBI counterpart: test plumbing.

mod cli_manual_refusals;
mod ncbi_version;
