use super::*;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
// A PSIBLAST round's `-html` Dense-segs read the Seq-id texts of its subjects as BLASTP's: a
// database sequence without parsed Seq-ids is `BL_ORD_ID:<oid>`, not `Subject_N`
// (`pairwise::tests::IdTextsDatabase`; line WQA D64-x5t).
#[test]
fn round_id_texts_name_database_subjects_by_their_seq_align_ids() {
    let fixture = super::super::tests::IdTextsDatabase::new();
    fixture.check(
        "psiblast",
        &RoundSections {
            config: &fixture.config,
            queries: &[],
            query_titles: &[],
            report: &fixture.report,
            database: Some(&fixture.database),
            parsed_subjects: &fixture.parsed,
            subject_sources: &[],
            subject_oids: Some(&fixture.oids),
            loads: &fixture.loads,
            found: super::super::FoundRecords::default(),
            round: ReportRound {
                number: 2,
                found_before: None,
            },
            anchored: None,
        },
    );
}
