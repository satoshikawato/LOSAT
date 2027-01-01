//! The query-anchored section of BLASTN and TBLASTN (line RG T3b): each test compares one
//! recorded section of NCBI BLAST+ 2.17.0, the case of its name in
//! `LOSAT/tests/unit/query_anchored_cases/t3b.tsv`, where a comment says what it shows.

use super::tests_recorded::check;

#[test]
fn blastn_minus_rows_inserts_and_order() {
    check("t3b", "blastn_minus_rows_inserts_and_order");
}

#[test]
fn blastn_minus_rows_flat() {
    check("t3b", "blastn_minus_rows_flat");
}

#[test]
fn blastn_minus_rows_line_7_no_identities() {
    check("t3b", "blastn_minus_rows_line_7_no_identities");
}

#[test]
fn blastn_minus_rows_line_1() {
    check("t3b", "blastn_minus_rows_line_1");
}

#[test]
fn blastn_ungapped_dense_diag() {
    check("t3b", "blastn_ungapped_dense_diag");
}

#[test]
fn blastn_subject_mask_spreads_to_the_minus_row() {
    check("t3b", "blastn_subject_mask_spreads_to_the_minus_row");
}

#[test]
fn blastn_strand_minus() {
    check("t3b", "blastn_strand_minus");
}

#[test]
fn tblastn_frames_and_strands() {
    check("t3b", "tblastn_frames_and_strands");
}

#[test]
fn tblastn_frames_flat_no_identities() {
    check("t3b", "tblastn_frames_flat_no_identities");
}

#[test]
fn tblastn_seg_mask_only_on_the_query_row() {
    check("t3b", "tblastn_seg_mask_only_on_the_query_row");
}

#[test]
fn tblastn_screen_width_wraps() {
    check("t3b", "tblastn_screen_width_wraps");
}

#[test]
fn tblastn_database_genetic_code_2() {
    check("t3b", "tblastn_database_genetic_code_2");
}
