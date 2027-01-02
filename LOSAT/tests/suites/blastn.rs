//! The `blastn` test binary: blastn tests. Each file listed here is one module of it, named after
//! the file, so `cargo test --test blastn <file>::` runs one file's tests. A new file of
//! LOSAT/tests/ gets its two lines in its program's suite (`tests/suite_layout.rs` checks that
//! every file is in exactly one test binary).

// integration tests run natively only (WASI has no `std::env::temp_dir()` or `std::process::id()`)
#![allow(clippy::disallowed_methods)]

#[path = "../blastn_batch_refusal.rs"]
mod blastn_batch_refusal;
#[path = "../blastn_bn_csr.rs"]
mod blastn_bn_csr;
#[path = "../blastn_bn_seed_lists.rs"]
mod blastn_bn_seed_lists;
#[path = "../blastn_bnunits.rs"]
mod blastn_bnunits;
#[path = "../blastn_chunk_bytes.rs"]
mod blastn_chunk_bytes;
#[path = "../blastn_chunk_stops.rs"]
mod blastn_chunk_stops;
#[path = "../blastn_csr_qs_keep.rs"]
mod blastn_csr_qs_keep;
#[path = "../blastn_db_cut.rs"]
mod blastn_db_cut;
#[path = "../blastn_db_hard_long.rs"]
mod blastn_db_hard_long;
#[path = "../blastn_db_search.rs"]
mod blastn_db_search;
#[path = "../blastn_db_soft_long.rs"]
mod blastn_db_soft_long;
#[path = "../blastn_db_soft_order.rs"]
mod blastn_db_soft_order;
#[path = "../blastn_db_stream.rs"]
mod blastn_db_stream;
#[path = "../blastn_dc_emit_hoist.rs"]
mod blastn_dc_emit_hoist;
#[path = "../blastn_dc_latest.rs"]
mod blastn_dc_latest;
#[path = "../blastn_dc_qs_ahead.rs"]
mod blastn_dc_qs_ahead;
#[path = "../blastn_dc_seed_lean.rs"]
mod blastn_dc_seed_lean;
#[path = "../blastn_diag_history.rs"]
mod blastn_diag_history;
#[path = "../blastn_diag_lv.rs"]
mod blastn_diag_lv;
#[path = "../blastn_disc_lookup_par.rs"]
mod blastn_disc_lookup_par;
#[path = "../blastn_dp32.rs"]
mod blastn_dp32;
#[path = "../blastn_dp_ntso.rs"]
mod blastn_dp_ntso;
#[path = "../blastn_ext_first.rs"]
mod blastn_ext_first;
#[path = "../blastn_greedy_row_fuse.rs"]
mod blastn_greedy_row_fuse;
#[path = "../blastn_hit_group.rs"]
mod blastn_hit_group;
#[path = "../blastn_hit_list_bars.rs"]
mod blastn_hit_list_bars;
#[path = "../blastn_lut_drop.rs"]
mod blastn_lut_drop;
#[path = "../blastn_mb_csr.rs"]
mod blastn_mb_csr;
#[path = "../blastn_mb_fill.rs"]
mod blastn_mb_fill;
#[path = "../blastn_mb_lookup_once.rs"]
mod blastn_mb_lookup_once;
#[path = "../blastn_mb_lut_keep.rs"]
mod blastn_mb_lut_keep;
#[path = "../blastn_pairpar_disc.rs"]
mod blastn_pairpar_disc;
#[path = "../blastn_pairpar_disc_arr.rs"]
mod blastn_pairpar_disc_arr;
#[path = "../blastn_pairpar_fold.rs"]
mod blastn_pairpar_fold;
#[path = "../blastn_pairpar_merge.rs"]
mod blastn_pairpar_merge;
#[path = "../blastn_pairpar_na.rs"]
mod blastn_pairpar_na;
#[path = "../blastn_qctx_sentinel.rs"]
mod blastn_qctx_sentinel;
#[path = "../blastn_qgroup_par.rs"]
mod blastn_qgroup_par;
#[path = "../blastn_query_drop.rs"]
mod blastn_query_drop;
#[path = "../blastn_query_dust_par.rs"]
mod blastn_query_dust_par;
#[path = "../blastn_query_parts.rs"]
mod blastn_query_parts;
#[path = "../blastn_query_prep_par.rs"]
mod blastn_query_prep_par;
#[path = "../blastn_query_scan_par.rs"]
mod blastn_query_scan_par;
#[path = "../blastn_query_stream.rs"]
mod blastn_query_stream;
#[path = "../blastn_report_stream.rs"]
mod blastn_report_stream;
#[path = "../blastn_seed_bound.rs"]
mod blastn_seed_bound;
#[path = "../blastn_seed_piece.rs"]
mod blastn_seed_piece;
#[path = "../blastn_sort_in_place.rs"]
mod blastn_sort_in_place;
#[path = "../blastn_strand.rs"]
mod blastn_strand;
#[path = "../blastn_subject_pack_par.rs"]
mod blastn_subject_pack_par;
#[path = "../blastn_subject_ranges.rs"]
mod blastn_subject_ranges;
#[path = "../blastn_subject_store.rs"]
mod blastn_subject_store;
#[path = "../blastn_subject_stream.rs"]
mod blastn_subject_stream;
#[path = "../blastn_tab_par.rs"]
mod blastn_tab_par;
#[path = "../blastn_ungapped_db.rs"]
mod blastn_ungapped_db;
#[path = "../blastn_window_masker.rs"]
mod blastn_window_masker;
#[path = "../blastn_window_positions.rs"]
mod blastn_window_positions;
#[path = "../blastn_xml_stream.rs"]
mod blastn_xml_stream;
#[path = "../run_local_blastn.rs"]
mod run_local_blastn;
#[path = "../support/mod.rs"]
mod support;
