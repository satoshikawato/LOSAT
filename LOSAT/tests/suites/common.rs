//! The `common` test binary: tests of the command line, the output formats and the parts several
//! programs share. Each file listed here is one module of it, named after the file, so
//! `cargo test --test common <file>::` runs one file's tests. A new file of LOSAT/tests/ gets its
//! two lines in its suite (`common` for the command line, the output formats and shared parts;
//! `tests/suite_layout.rs` checks that every file is in exactly one test binary).

// integration tests run natively only (WASI has no `std::env::temp_dir()` or `std::process::id()`)
#![allow(clippy::disallowed_methods)]

#[path = "../archive_dust.rs"]
mod archive_dust;
#[path = "../archive_replaced_bytes.rs"]
mod archive_replaced_bytes;
#[path = "../archive_seq_data.rs"]
mod archive_seq_data;
#[path = "../balanced_title.rs"]
mod balanced_title;
#[path = "../blastdb_aliastool_fixtures.rs"]
mod blastdb_aliastool_fixtures;
#[path = "../blastdbcheck_fixtures.rs"]
mod blastdbcheck_fixtures;
#[path = "../blastdbcmd_alias_keys.rs"]
mod blastdbcmd_alias_keys;
#[path = "../blastdbcmd_batch_line_ends.rs"]
mod blastdbcmd_batch_line_ends;
#[path = "../blastdbcmd_discovery.rs"]
mod blastdbcmd_discovery;
#[path = "../blastdbcmd_info.rs"]
mod blastdbcmd_info;
#[path = "../blastdbcmd_masks.rs"]
mod blastdbcmd_masks;
#[path = "../blastdbcmd_metadata_failures.rs"]
mod blastdbcmd_metadata_failures;
#[path = "../blastdbcmd_retrieve.rs"]
mod blastdbcmd_retrieve;
#[path = "../blastdbcmd_several_names.rs"]
mod blastdbcmd_several_names;
#[path = "../blastdbcmd_taxonomy_damaged.rs"]
mod blastdbcmd_taxonomy_damaged;
#[path = "../blastn_mb_index_fixtures.rs"]
mod blastn_mb_index_fixtures;
#[path = "../blastx_library_db_stop.rs"]
mod blastx_library_db_stop;
#[path = "../cleanup_blastdb_volumes_fixtures.rs"]
mod cleanup_blastdb_volumes_fixtures;
#[path = "../cli_smoke.rs"]
mod cli_smoke;
#[path = "../closed_pipe.rs"]
mod closed_pipe;
#[path = "../compressed_clut_block.rs"]
mod compressed_clut_block;
#[path = "../compressed_clut_pairs.rs"]
mod compressed_clut_pairs;
#[path = "../database_sequence_without_letters.rs"]
mod database_sequence_without_letters;
#[path = "../db_empty_title.rs"]
mod db_empty_title;
#[path = "../db_open_file_limit.rs"]
mod db_open_file_limit;
#[path = "../db_seqidlist.rs"]
mod db_seqidlist;
#[path = "../db_statistics_first_oid.rs"]
mod db_statistics_first_oid;
#[path = "../db_stop_held_batches.rs"]
mod db_stop_held_batches;
#[path = "../db_taxdb_unreadable.rs"]
mod db_taxdb_unreadable;
#[path = "../db_taxid_root.rs"]
mod db_taxid_root;
#[path = "../db_tool_own_output_failures.rs"]
mod db_tool_own_output_failures;
#[path = "../db_unreadable_files.rs"]
mod db_unreadable_files;
#[path = "../default_bundle.rs"]
mod default_bundle;
#[path = "../deltablast_round_failure_sections.rs"]
mod deltablast_round_failure_sections;
#[path = "../entry_names.rs"]
mod entry_names;
#[path = "../exit_reports.rs"]
mod exit_reports;
#[path = "../export_search_strategy.rs"]
mod export_search_strategy;
#[path = "../format_messages.rs"]
mod format_messages;
#[path = "../formatter_name_reopening.rs"]
mod formatter_name_reopening;
#[path = "../function_size_limit.rs"]
mod function_size_limit;
#[path = "../gi_mask_read.rs"]
mod gi_mask_read;
#[path = "../import_search_strategy.rs"]
mod import_search_strategy;
#[path = "../index_count_2p31.rs"]
mod index_count_2p31;
#[path = "../index_count_2p31_mixed.rs"]
mod index_count_2p31_mixed;
#[path = "../library_api.rs"]
mod library_api;
#[path = "../library_delta.rs"]
mod library_delta;
#[path = "../library_examples.rs"]
mod library_examples;
#[path = "../library_html_posts.rs"]
mod library_html_posts;
#[path = "../library_out_taxdb.rs"]
mod library_out_taxdb;
#[path = "../library_record_rows.rs"]
mod library_record_rows;
#[path = "../library_resolve.rs"]
mod library_resolve;
#[path = "../library_rps.rs"]
mod library_rps;
#[path = "../library_search_read.rs"]
mod library_search_read;
#[path = "../library_strategy.rs"]
mod library_strategy;
#[path = "../llvm_profile.rs"]
mod llvm_profile;
#[path = "../lmdb_pages.rs"]
mod lmdb_pages;
#[path = "../logfile_self_ref.rs"]
mod logfile_self_ref;
#[path = "../mac_file_buffer.rs"]
mod mac_file_buffer;
#[path = "../makeblastdb_closed_pipe.rs"]
mod makeblastdb_closed_pipe;
#[path = "../makeblastdb_failed_index.rs"]
mod makeblastdb_failed_index;
#[path = "../makeblastdb_gi_mask.rs"]
mod makeblastdb_gi_mask;
#[path = "../makeblastdb_kept_volumes.rs"]
mod makeblastdb_kept_volumes;
#[path = "../makeblastdb_long_cwd.rs"]
mod makeblastdb_long_cwd;
#[path = "../makeblastdb_ncbi_exceptions.rs"]
mod makeblastdb_ncbi_exceptions;
#[path = "../makeblastdb_output_streams.rs"]
mod makeblastdb_output_streams;
#[path = "../makeblastdb_past_32_bits.rs"]
mod makeblastdb_past_32_bits;
#[path = "../makeblastdb_rename_lock.rs"]
mod makeblastdb_rename_lock;
#[path = "../makeblastdb_replaced_database.rs"]
mod makeblastdb_replaced_database;
#[path = "../makembindex_closed_pipe.rs"]
mod makembindex_closed_pipe;
#[path = "../makembindex_fixtures.rs"]
mod makembindex_fixtures;
#[path = "../makeprofiledb_closed_pipe.rs"]
mod makeprofiledb_closed_pipe;
#[path = "../makeprofiledb_fixtures.rs"]
mod makeprofiledb_fixtures;
#[path = "../masker_fixtures.rs"]
mod masker_fixtures;
#[path = "../memb_bit.rs"]
mod memb_bit;
#[path = "../ncbi_lookup_paths.rs"]
mod ncbi_lookup_paths;
#[path = "../ncbi_toolkit_dryrun.rs"]
mod ncbi_toolkit_dryrun;
#[path = "../ncbi_toolkit_file_options.rs"]
mod ncbi_toolkit_file_options;
#[path = "../ncbi_toolkit_help.rs"]
mod ncbi_toolkit_help;
#[path = "../ncbi_toolkit_version.rs"]
mod ncbi_toolkit_version;
#[path = "../ncbi_windows_paths.rs"]
mod ncbi_windows_paths;
#[path = "../newton_lanes8_default.rs"]
mod newton_lanes8_default;
#[path = "../non_utf8_names.rs"]
mod non_utf8_names;
#[path = "../outfmt11_blastn.rs"]
mod outfmt11_blastn;
#[path = "../outfmt11_blastp.rs"]
mod outfmt11_blastp;
#[path = "../outfmt11_blastx.rs"]
mod outfmt11_blastx;
#[path = "../outfmt11_tblastn.rs"]
mod outfmt11_tblastn;
#[path = "../outfmt11_tblastx.rs"]
mod outfmt11_tblastx;
#[path = "../outfmt11_titles.rs"]
mod outfmt11_titles;
#[path = "../outfmt13_14_files.rs"]
mod outfmt13_14_files;
#[path = "../outfmt13_16_titles.rs"]
mod outfmt13_16_titles;
#[path = "../outfmt16_blastn.rs"]
mod outfmt16_blastn;
#[path = "../outfmt16_blastp.rs"]
mod outfmt16_blastp;
#[path = "../outfmt16_blastx.rs"]
mod outfmt16_blastx;
#[path = "../outfmt16_tblastn.rs"]
mod outfmt16_tblastn;
#[path = "../outfmt16_tblastx.rs"]
mod outfmt16_tblastx;
#[path = "../outfmt17_blastn.rs"]
mod outfmt17_blastn;
#[path = "../outfmt5_blastx.rs"]
mod outfmt5_blastx;
#[path = "../outfmt5_no_query.rs"]
mod outfmt5_no_query;
#[path = "../outfmt5_refusals.rs"]
mod outfmt5_refusals;
#[path = "../outfmt5_tblastn.rs"]
mod outfmt5_tblastn;
#[path = "../outfmt5_tblastx.rs"]
mod outfmt5_tblastx;
#[path = "../pairwise_par.rs"]
mod pairwise_par;
#[path = "../parse_deflines_subject.rs"]
mod parse_deflines_subject;
#[path = "../prefetch_stop_title_posts.rs"]
mod prefetch_stop_title_posts;
#[path = "../prolog_before_query_read.rs"]
mod prolog_before_query_read;
#[path = "../protein_db_32bit_lengths.rs"]
mod protein_db_32bit_lengths;
#[path = "../protein_db_hard_long.rs"]
mod protein_db_hard_long;
#[path = "../protein_offset_0.rs"]
mod protein_offset_0;
#[path = "../redo_contain_idx.rs"]
mod redo_contain_idx;
#[path = "../redo_sw_inc.rs"]
mod redo_sw_inc;
#[path = "../report_counts_cli.rs"]
mod report_counts_cli;
#[path = "../rps_cell_check.rs"]
mod rps_cell_check;
#[path = "../rps_pair.rs"]
mod rps_pair;
#[path = "../rps_pipeline.rs"]
mod rps_pipeline;
#[path = "../rps_ranges.rs"]
mod rps_ranges;
#[path = "../rps_score_check.rs"]
mod rps_score_check;
#[path = "../rps_seg_once.rs"]
mod rps_seg_once;
#[path = "../rpsblast_long_query.rs"]
mod rpsblast_long_query;
#[path = "../rpsbproc_fixtures.rs"]
mod rpsbproc_fixtures;
#[path = "../rpstblastn_long_query.rs"]
mod rpstblastn_long_query;
#[path = "../run_end_batch_refusals.rs"]
mod run_end_batch_refusals;
#[path = "../scan_byte_copy_hold.rs"]
mod scan_byte_copy_hold;
#[path = "../score0_title_posts.rs"]
mod score0_title_posts;
#[path = "../search_environment.rs"]
mod search_environment;
#[path = "../seq_id_first_line.rs"]
mod seq_id_first_line;
#[path = "../seq_id_variable_at_formatter.rs"]
mod seq_id_variable_at_formatter;
#[path = "../seqalign_samples.rs"]
mod seqalign_samples;
#[path = "../serial_verify_read.rs"]
mod serial_verify_read;
#[path = "../strategy_stream_f1c1.rs"]
mod strategy_stream_f1c1;
#[path = "../suite_layout.rs"]
mod suite_layout;
#[path = "../support/mod.rs"]
mod support;
#[path = "../syntax_cases_cli.rs"]
mod syntax_cases_cli;
#[path = "../tax_report_streams.rs"]
mod tax_report_streams;
#[path = "../taxdb_tool_texts.rs"]
mod taxdb_tool_texts;
#[path = "../taxonomy_read_order.rs"]
mod taxonomy_read_order;
#[path = "../tool_logfile_closed_pipe.rs"]
mod tool_logfile_closed_pipe;
#[path = "../unlisted_matrix.rs"]
mod unlisted_matrix;
#[path = "../web_v1_search_space.rs"]
mod web_v1_search_space;
#[path = "../windows_local_time.rs"]
mod windows_local_time;
#[path = "../x_reach_directory.rs"]
mod x_reach_directory;
#[path = "../xml_dbname.rs"]
mod xml_dbname;
#[path = "../xml_post_order.rs"]
mod xml_post_order;
