//! The `blastp` test binary: blastp tests. Each file listed here is one module of it, named after
//! the file, so `cargo test --test blastp <file>::` runs one file's tests. A new file of
//! LOSAT/tests/ gets its two lines in its program's suite (`tests/suite_layout.rs` checks that
//! every file is in exactly one test binary).

// integration tests run natively only (WASI has no `std::env::temp_dir()` or `std::process::id()`)
#![allow(clippy::disallowed_methods)]

#[path = "../archive_utf8_post.rs"]
mod archive_utf8_post;
#[path = "../blastp_batch_refusal.rs"]
mod blastp_batch_refusal;
#[path = "../blastp_culling.rs"]
mod blastp_culling;
#[path = "../blastp_db_cut.rs"]
mod blastp_db_cut;
#[path = "../blastp_db_negative_length.rs"]
mod blastp_db_negative_length;
#[path = "../blastp_db_wide.rs"]
mod blastp_db_wide;
#[path = "../blastp_diag_batch.rs"]
mod blastp_diag_batch;
#[path = "../blastp_diag_defer.rs"]
mod blastp_diag_defer;
#[path = "../blastp_dp32.rs"]
mod blastp_dp32;
#[path = "../blastp_fast_fill_buckets.rs"]
mod blastp_fast_fill_buckets;
#[path = "../blastp_fast_scan_bf.rs"]
mod blastp_fast_scan_bf;
#[path = "../blastp_hitbf.rs"]
mod blastp_hitbf;
#[path = "../blastp_hsp_tie_order.rs"]
mod blastp_hsp_tie_order;
#[path = "../blastp_ih_pool.rs"]
mod blastp_ih_pool;
#[path = "../blastp_listed_lean.rs"]
mod blastp_listed_lean;
#[path = "../blastp_lookup_ahead.rs"]
mod blastp_lookup_ahead;
#[path = "../blastp_lookup_flat.rs"]
mod blastp_lookup_flat;
#[path = "../blastp_prelim_blocks.rs"]
mod blastp_prelim_blocks;
#[path = "../blastp_prelim_compact.rs"]
mod blastp_prelim_compact;
#[path = "../blastp_prelim_free.rs"]
mod blastp_prelim_free;
#[path = "../blastp_query_blocks.rs"]
mod blastp_query_blocks;
#[path = "../blastp_query_blocks_fmt.rs"]
mod blastp_query_blocks_fmt;
#[path = "../blastp_redo_db_subjects.rs"]
mod blastp_redo_db_subjects;
#[path = "../blastp_redo_fit.rs"]
mod blastp_redo_fit;
#[path = "../blastp_redo_memory.rs"]
mod blastp_redo_memory;
#[path = "../blastp_redo_par.rs"]
mod blastp_redo_par;
#[path = "../blastp_restricted_gapped.rs"]
mod blastp_restricted_gapped;
#[path = "../blastp_row_windows.rs"]
mod blastp_row_windows;
#[path = "../blastp_subj_meta.rs"]
mod blastp_subj_meta;
#[path = "../blastp_subject_runs.rs"]
mod blastp_subject_runs;
#[path = "../blastp_sw_tback.rs"]
mod blastp_sw_tback;
#[path = "../blastp_ungap_sent.rs"]
mod blastp_ungap_sent;
#[path = "../deltablast_archive_roundtrip.rs"]
mod deltablast_archive_roundtrip;
#[path = "../deltablast_query_loc.rs"]
mod deltablast_query_loc;
#[path = "../deltablast_refusals.rs"]
mod deltablast_refusals;
#[path = "../deltablast_utf8_once.rs"]
mod deltablast_utf8_once;
#[path = "../protein_subject_letters.rs"]
mod protein_subject_letters;
#[path = "../psiblast_archive_join.rs"]
mod psiblast_archive_join;
#[path = "../psiblast_own_records.rs"]
mod psiblast_own_records;
#[path = "../psiblast_phi_long.rs"]
mod psiblast_phi_long;
#[path = "../psiblast_pssm_files.rs"]
mod psiblast_pssm_files;
#[path = "../psiblast_pssm_read_order.rs"]
mod psiblast_pssm_read_order;
#[path = "../psiblast_query_names.rs"]
mod psiblast_query_names;
#[path = "../psiblast_taxdb_blocks.rs"]
mod psiblast_taxdb_blocks;
#[path = "../pssm_cell_build.rs"]
mod pssm_cell_build;
#[path = "../run_local_blastp.rs"]
mod run_local_blastp;
#[path = "../run_local_blastp_blocks.rs"]
mod run_local_blastp_blocks;
#[path = "../support/mod.rs"]
mod support;
