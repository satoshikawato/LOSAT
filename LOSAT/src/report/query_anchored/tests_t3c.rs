//! The query-anchored section of BLASTX and TBLASTX (line RG T3c): each test compares one
//! recorded section of NCBI BLAST+ 2.17.0, the case of its name in
//! `LOSAT/tests/unit/query_anchored_cases/t3c.tsv`, where a comment says what it shows.

use super::tests_recorded::check;

#[test]
fn blastx_six_frames_with_headings() {
    check("t3c", "blastx_six_frames_with_headings");
}

#[test]
fn blastx_six_frames_flat_no_identities() {
    check("t3c", "blastx_six_frames_flat_no_identities");
}

#[test]
fn blastx_lower_case_masks_per_frame() {
    check("t3c", "blastx_lower_case_masks_per_frame");
}

#[test]
fn blastx_query_genetic_code_2() {
    check("t3c", "blastx_query_genetic_code_2");
}

#[test]
fn blastx_one_minus_frame_without_heading() {
    check("t3c", "blastx_one_minus_frame_without_heading");
}

#[test]
fn blastx_line_1_both_omissions() {
    check("t3c", "blastx_line_1_both_omissions");
}

#[test]
fn blastx_screen_width_wraps_on_the_query_row() {
    check("t3c", "blastx_screen_width_wraps_on_the_query_row");
}

#[test]
fn blastx_query_loc_frames_of_the_record() {
    check("t3c", "blastx_query_loc_frames_of_the_record");
}

#[test]
fn tblastx_strand_drop_and_frames() {
    check("t3c", "tblastx_strand_drop_and_frames");
}

#[test]
fn tblastx_frames_flat() {
    check("t3c", "tblastx_frames_flat");
}

#[test]
fn tblastx_database_genetic_code_2() {
    check("t3c", "tblastx_database_genetic_code_2");
}

#[test]
fn tblastx_screen_width_wraps() {
    check("t3c", "tblastx_screen_width_wraps");
}
