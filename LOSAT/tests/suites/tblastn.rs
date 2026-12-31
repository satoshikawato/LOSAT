//! The `tblastn` test binary: tblastn tests. Each file listed here is one module of it, named after
//! the file, so `cargo test --test tblastn <file>::` runs one file's tests. A new file of
//! LOSAT/tests/ gets its two lines in its program's suite (`tests/suite_layout.rs` checks that
//! every file is in exactly one test binary).

// integration tests run natively only (WASI has no `std::env::temp_dir()` or `std::process::id()`)
#![allow(clippy::disallowed_methods)]

#[path = "../run_local_tblastn.rs"]
mod run_local_tblastn;
#[path = "../support/mod.rs"]
mod support;
#[path = "../t_db_hard_overlap.rs"]
mod t_db_hard_overlap;
#[path = "../tblastn_batch_refusal.rs"]
mod tblastn_batch_refusal;
#[path = "../tblastn_batch_rule.rs"]
mod tblastn_batch_rule;
#[path = "../tblastn_c5_pages.rs"]
mod tblastn_c5_pages;
#[path = "../tblastn_culling.rs"]
mod tblastn_culling;
#[path = "../tblastn_db_search.rs"]
mod tblastn_db_search;
#[path = "../tblastn_db_soft_lead_start.rs"]
mod tblastn_db_soft_lead_start;
#[path = "../tblastn_db_stream.rs"]
mod tblastn_db_stream;
#[path = "../tblastn_in_pssm.rs"]
mod tblastn_in_pssm;
#[path = "../tblastn_link_ctx.rs"]
mod tblastn_link_ctx;
#[path = "../tblastn_link_window.rs"]
mod tblastn_link_window;
#[path = "../tblastn_lut_lean.rs"]
mod tblastn_lut_lean;
#[path = "../tblastn_matrix.rs"]
mod tblastn_matrix;
#[path = "../tblastn_newton_drop.rs"]
mod tblastn_newton_drop;
#[path = "../tblastn_oid_chunk.rs"]
mod tblastn_oid_chunk;
#[path = "../tblastn_own_records.rs"]
mod tblastn_own_records;
#[path = "../tblastn_reap_idx.rs"]
mod tblastn_reap_idx;
#[path = "../tblastn_redo_lpt.rs"]
mod tblastn_redo_lpt;
#[path = "../tblastn_scan_bf.rs"]
mod tblastn_scan_bf;
#[path = "../tblastn_scan_byte.rs"]
mod tblastn_scan_byte;
#[path = "../tblastn_subject_store.rs"]
mod tblastn_subject_store;
#[path = "../tblastn_sw_tback.rs"]
mod tblastn_sw_tback;
#[path = "../tblastn_ungap.rs"]
mod tblastn_ungap;
#[path = "../tblastn_ungapped_short_link.rs"]
mod tblastn_ungapped_short_link;
#[path = "../tblastn_unit_xlate.rs"]
mod tblastn_unit_xlate;
#[path = "../tblastn_xlate_simd.rs"]
mod tblastn_xlate_simd;
#[path = "../web_v1_tblastn.rs"]
mod web_v1_tblastn;
