use super::*;

fn masks_of(intervals: &[(usize, usize)], length: usize, offset: usize) -> Vec<(i32, i32)> {
    let mut out = Vec::new();
    query_masks(intervals, length, offset, &mut out);
    out.iter()
        .map(|mask| {
            assert_eq!(mask.frame, 0);
            (mask.from, mask.to)
        })
        .collect()
}

#[test]
fn adjacent_intervals_stay_two_masks_and_overlapping_ones_join() {
    // A lower-case run [96, 121) and a SEG interval [121, 153) of a `-query_loc 21-195`
    // query (fuzz seed 2, case_200159): NCBI keeps both (blast_filter.c:993), and its XML
    // mask loop then leaves the letter at 141 (0-based) unmasked when 140 is the
    // second-last column of a segment.
    assert_eq!(
        masks_of(&[(121, 153), (96, 121)], 175, 20),
        vec![(116, 140), (141, 172)]
    );
    // One shared position joins them (inclusive 120 > 120 is false: still apart).
    assert_eq!(
        masks_of(&[(96, 121), (120, 153)], 175, 20),
        vec![(116, 140), (140, 172)]
    );
    // Two shared positions join them.
    assert_eq!(
        masks_of(&[(96, 122), (120, 153)], 175, 20),
        vec![(116, 172)]
    );
    // The whole searched interval is not a mask.
    assert_eq!(
        masks_of(&[(0, 100), (100, 175)], 175, 20),
        vec![(20, 119), (120, 194)]
    );
    assert_eq!(masks_of(&[(0, 175)], 175, 20), Vec::<(i32, i32)>::new());
}

#[test]
fn report_intervals_keep_the_lowercase_run_apart_from_seg() {
    // Without SEG, the lower-case runs alone, unjoined.
    let query = b"ACDEFghiklMNPQrsT";
    assert_eq!(
        super::super::search_seed::tblastn_report_mask_intervals(query, None, true),
        vec![(5, 10), (14, 16)]
    );
    assert!(
        super::super::search_seed::tblastn_report_mask_intervals(query, None, false).is_empty()
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:993 (cited at `query_masks`):
// the outfmt 0 rows' list (`row_masks`) keeps a SEG run and a lower-case run that touch it as two
// masks, as NCBI 2.17.0's `-html` rows show them: two spans back to back for the query of 70 Q
// with the letters 70-79 in lower case (line RG survey T4 §1.9, `mk.bp.segadj.f0.h`; TBLASTN's
// query masks are combined the same way). The search's list joins them (`seg_masks`).
#[test]
fn row_masks_keep_a_seg_run_and_a_touching_lower_case_run_apart() {
    let query = format!(
        "{}vplqwyrgpkAEVCLNSHCYPLCPDTSPYSITYRIVVIAWPQTAFFYFIE\
         ELLDLEQNTLFHRGEDEWKVQLNYADVVIRPGINGINCHAVEQREHIFTPVCFLNKNDCG\
         YKLMAHGSIYIWIGHHDINCSVYDASQLAPYWCWVYARRVLEFSWCHLCDGGRVYYETAC\
         DPPCGRPATYTNNETYPWRV",
        "Q".repeat(70)
    );
    assert_eq!(query.len(), 260);
    let seg = SegParams::default();
    assert_eq!(
        row_masks(query.as_bytes(), Some(&seg), true),
        [(0, 70), (70, 80)]
    );
    assert_eq!(row_masks(query.as_bytes(), Some(&seg), false), [(0, 70)]);
    assert_eq!(row_masks(query.as_bytes(), None, true), [(70, 80)]);
    // A query masked from end to end has no mask in the list.
    assert!(row_masks(query.to_ascii_lowercase().as_bytes(), None, true).is_empty());
}

/// `found_hit`: the `Hit` of a `-subject` record in whose place NCBI's scope finds another record
/// has the names, the length and, on either strand, the letters of the record found, read at the
/// record's coordinates (a `-subject_loc` interval counts from its start); an alignment that the
/// record found ends within, inside a codon, is refused by name.
#[test]
fn the_hit_of_a_found_record_has_its_names_length_and_letters() {
    use super::super::search_gapped::GappedHsp;
    use super::super::stage_d_linking::{LinkedHsp, LinkedHspList};
    use super::super::stage_d_results::{KappaHspPayload, KappaResultList};
    use crate::blastinput::fasta_reader::{read_subjects, FastaInputSource, ReaderConfig};
    use crate::blastinput::seq_range::{Placements, RecordPlacement};
    use crate::common::GapEditOp;
    use crate::core::composition_adjustment::redo_alignment::EMatrixAdjustRule;
    use crate::report::query_bioseq::QueryRecordRef;
    use crate::report::shown_bioseq::FoundBioseq;
    // Frame `frame` of the residues 0 to 3 of a query and a subject.
    let hsp = |frame| LinkedHsp {
        context: 0,
        hsp: GappedHsp {
            frame,
            score: 50,
            q_start: 0,
            q_end: 3,
            q_gapped_start: 0,
            s_start: 0,
            s_end: 3,
            s_gapped_start: 0,
        },
        num: 1,
        evalue: 1e-9,
        source_index: 0,
    };
    let payload = KappaHspPayload {
        bit_score: 0.0,
        num_ident: 0,
        num_positives: 0,
        report_num_ident: 0,
        report_mismatches: 0,
        align_length: 3,
        mismatches: 0,
        gap_opens: 0,
        gap_letters: 0,
        edit_script: vec![GapEditOp::Sub(3)],
        matrix_adjust_rule: EMatrixAdjustRule::DontAdjustMatrix,
        query_left_out: 0,
        nullb: None,
    };
    let list = KappaResultList {
        oid: 0,
        hsps: LinkedHspList {
            hsps: vec![hsp(1), hsp(-1)],
            best_evalue: 1e-9,
        },
        payloads: vec![payload.clone(), payload],
    };
    let code = GeneticCode::try_from_id(1).unwrap();
    let display = crate::algorithm::tblastx::report::DisplayCode::new(&code);
    // The nine letters searched start at the record's position `offset`.
    let hit = |letters: &str, offset: usize| {
        let config = ReaderConfig::subject("TBLASTN", false, false).with_parse_deflines(true);
        let fasta = format!(">gb|AAA00001.1| the record found\n{letters}\n");
        let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
        let records = read_subjects(&mut source, None, &mut |_| Ok(())).unwrap();
        let found = FoundBioseq::of_query(QueryRecordRef::of_subject(&records[0]), false).unwrap();
        let queries = Placements::default();
        let subjects = Placements(vec![RecordPlacement { offset, length: 40 }]);
        let ranges = ReportRanges {
            queries: &queries,
            subjects: &subjects,
            epilog: true,
            query_scopes: None,
        };
        found_hit(&found, b"KFG", &list, (0, 0, 9), &ranges, display)
    };
    let rows = |hit: &FoundHit| -> Vec<String> {
        let text = |row: &Option<Vec<u8>>| String::from_utf8(row.clone().unwrap()).unwrap();
        hit.rows.iter().map(text).collect()
    };
    // AAA TTT GGG, and its complement CCC AAA TTT.
    let whole = hit("AAATTTGGGATGC", 0).unwrap();
    assert_eq!(whole.names.id, b"gb|AAA00001.1|");
    assert_eq!(whole.names.title, b"the record found");
    assert_eq!(whole.names.accession, b"AAA00001");
    assert_eq!(whole.length, 13);
    assert_eq!(rows(&whole), ["KFG", "PKF"]);
    let interval = hit("ATGCAAATTTGGG", 4).unwrap();
    assert_eq!(rows(&interval), ["KFG", "PKF"]);
    // Eight of the nine letters: not whole codons.
    let refusal = hit("AAATTTGG", 0).err().unwrap().to_string();
    assert!(refusal.contains("gb|AAA00001.1|"), "{refusal}");
    assert!(
        refusal.contains("not supported by LOSAT's TBLASTN"),
        "{refusal}"
    );
}
