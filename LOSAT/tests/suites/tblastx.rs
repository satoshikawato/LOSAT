//! The `tblastx` test binary: tblastx tests. Each file listed here is one module of it, named after
//! the file, so `cargo test --test tblastx <file>::` runs one file's tests. A new file of
//! LOSAT/tests/ gets its two lines in its program's suite (`tests/suite_layout.rs` checks that
//! every file is in exactly one test binary).

// integration tests run natively only (WASI has no `std::env::temp_dir()` or `std::process::id()`)
#![allow(clippy::disallowed_methods)]

#[path = "../run_local_tblastx.rs"]
mod run_local_tblastx;
#[path = "../support/mod.rs"]
mod support;
#[path = "../tblastx_avg0_one_subject.rs"]
mod tblastx_avg0_one_subject;
#[path = "../tblastx_band.rs"]
mod tblastx_band;
#[path = "../tblastx_batch_pipe.rs"]
mod tblastx_batch_pipe;
#[path = "../tblastx_cell_copy.rs"]
mod tblastx_cell_copy;
#[path = "../tblastx_chunk_merge.rs"]
mod tblastx_chunk_merge;
#[path = "../tblastx_ctx_table.rs"]
mod tblastx_ctx_table;
#[path = "../tblastx_db_search.rs"]
mod tblastx_db_search;
#[path = "../tblastx_db_soft_lead.rs"]
mod tblastx_db_soft_lead;
#[path = "../tblastx_db_stream.rs"]
mod tblastx_db_stream;
#[path = "../tblastx_extbatch.rs"]
mod tblastx_extbatch;
#[path = "../tblastx_few_groups.rs"]
mod tblastx_few_groups;
#[path = "../tblastx_frame_par.rs"]
mod tblastx_frame_par;
#[path = "../tblastx_hitbf.rs"]
mod tblastx_hitbf;
#[path = "../tblastx_kmerge.rs"]
mod tblastx_kmerge;
#[path = "../tblastx_link_fast.rs"]
mod tblastx_link_fast;
#[path = "../tblastx_link_slices.rs"]
mod tblastx_link_slices;
#[path = "../tblastx_link_sort.rs"]
mod tblastx_link_sort;
#[path = "../tblastx_matrix.rs"]
mod tblastx_matrix;
#[path = "../tblastx_pack_xlate.rs"]
mod tblastx_pack_xlate;
#[path = "../tblastx_prefetch.rs"]
mod tblastx_prefetch;
#[path = "../tblastx_qslice.rs"]
mod tblastx_qslice;
#[path = "../tblastx_query_batch.rs"]
mod tblastx_query_batch;
#[path = "../tblastx_query_frames.rs"]
mod tblastx_query_frames;
#[path = "../tblastx_ref_lut.rs"]
mod tblastx_ref_lut;
#[path = "../tblastx_report_par.rs"]
mod tblastx_report_par;
#[path = "../tblastx_resolve.rs"]
mod tblastx_resolve;
#[path = "../tblastx_run_engine.rs"]
mod tblastx_run_engine;
#[path = "../tblastx_search_timing.rs"]
mod tblastx_search_timing;
#[path = "../tblastx_seed_bucket.rs"]
mod tblastx_seed_bucket;
#[path = "../tblastx_seed_compact.rs"]
mod tblastx_seed_compact;
#[path = "../tblastx_seed_release.rs"]
mod tblastx_seed_release;
#[path = "../tblastx_seed_unmap.rs"]
mod tblastx_seed_unmap;
#[path = "../tblastx_short_subject.rs"]
mod tblastx_short_subject;
#[path = "../tblastx_store.rs"]
mod tblastx_store;
#[path = "../tblastx_subject_next.rs"]
mod tblastx_subject_next;
#[path = "../tblastx_ungap_sent.rs"]
mod tblastx_ungap_sent;
#[path = "../tblastx_soft_units.rs"]
mod tblastx_soft_units;
#[path = "../tblastx_unit_gate.rs"]
mod tblastx_unit_gate;
