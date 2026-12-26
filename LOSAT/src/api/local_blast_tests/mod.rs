//! The shared entries `run_local_*` of `api/local_blast.rs` in process: what an entry does by
//! itself (its sinks, its observer, its refusals of hand-set arguments, its errors), and the
//! hit records and ranges that it gives. The tests that compare an entry's reports with the
//! `losat` binary are integration tests and go through `losat::api` (`LOSAT/tests/run_local_*.rs`).

mod alone_files;
mod blastn;
mod blastp;
mod blastx;
mod database_refusal;
mod file_sink;
mod format_refusal;
mod later_warnings;
// The tests that run their body in a child of the test binary with variables of their own
// (`BATCH_SIZE`), shared by the modules here and by `api::batches`' tests.
#[path = "../../../tests/lib_child_support/mod.rs"]
pub(in crate::api) mod lib_child_support;
mod outfmt13_14;
mod phi;
mod scope_spans;
mod support;
mod tblastn;
mod tblastx;
