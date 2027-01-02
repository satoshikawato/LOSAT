//! The shared entries `run_local_*` of `api/local_blast.rs` in process: what an entry does by
//! itself (its sinks, its observer, its refusals of hand-set arguments, its errors), and the
//! hit records and ranges that it gives. The tests that compare an entry's reports with the
//! `losat` binary are integration tests and go through `losat::api` (`LOSAT/tests/run_local_*.rs`).

mod alone_files;
mod archive_after_refused;
mod blastn;
mod blastp;
mod blastp_own_records;
mod blastx;
mod database_refusal;
mod diverge;
mod file_sink;
mod format_refusal;
mod later_warnings;
mod outfmt13_14;
mod phi;
mod query_messages;
mod scope_spans;
mod several_formats;
mod support;
mod tblastn;
mod tblastx;
