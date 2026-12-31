use super::*;
use crate::utils::glibc_fma_libm::GlibcLibm;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:321-357:
// Each alignment transfers its own script, even when its numeric HSP
// fields are identical to another alignment.
#[test]
fn duplicate_numeric_alignments_keep_distinct_owned_scripts() {
    let mut first = blast_compo_alignment_new(
        100,
        EMatrixAdjustRule::DontAdjustMatrix,
        10,
        19,
        0,
        20,
        30,
        1,
        Some(BlastCompoAlignmentContext::EditScript(vec![
            GapEditOp::Sub(9),
            GapEditOp::Del(1),
        ])),
    );
    first.next = Some(blast_compo_alignment_new(
        100,
        EMatrixAdjustRule::DontAdjustMatrix,
        10,
        19,
        0,
        20,
        30,
        1,
        Some(BlastCompoAlignmentContext::EditScript(vec![
            GapEditOp::Del(1),
            GapEditOp::Sub(9),
        ])),
    ));
    let mut alignments = Some(first);
    let converted = convert_distinct_alignments(&mut alignments).unwrap();
    assert!(alignments.is_none());
    assert_eq!(converted.len(), 2);
    let scripts: Vec<_> = converted.into_iter().map(|hsp| hsp.edit_script).collect();
    assert!(scripts.contains(&vec![GapEditOp::Sub(9), GapEditOp::Del(1)]));
    assert!(scripts.contains(&vec![GapEditOp::Del(1), GapEditOp::Sub(9)]));
}
use crate::algorithm::tblastn::stage_d_kappa_params::{
    local_extension_final_xdrop, local_kappa_redo_params,
};
use crate::common::GapEditOp;
use crate::utils::genetic_code::GeneticCode;
use crate::utils::matrix::BLASTAA_SIZE;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:769-814,1898-1950,3577-3661
#[test]
fn hard_seg_preliminary_hsp_redoes_to_ncbi_alignment() {
    use crate::core::composition_adjustment::adjust_scores::read_aa_composition;
    use crate::core::composition_adjustment::redo_alignment::build_query_word_hashes;
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let root = format!(
        "{}/../docs/evidence/tlosan_stage_d",
        env!("CARGO_MANIFEST_DIR")
    );
    let call_trace = std::fs::read_to_string(format!(
        "{root}/kappa_traceback_20260924/seg_hard_query_20260924_default.tsv"
    ))
    .unwrap();
    let call: Vec<_> = call_trace
        .lines()
        .find(|line| line.starts_with("K_TRACE_ENTER\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(call[3], "41");
    let mode_trace = std::fs::read_to_string(format!(
        "{root}/kappa_mode2_20260924/seg_hard_query_20260924_default.tsv"
    ))
    .unwrap();
    let incoming: Vec<_> = mode_trace
        .lines()
        .find(|line| line.starts_with("K_ALIGN\t0\tincoming\t"))
        .unwrap()
        .split('\t')
        .collect();
    let expected: Vec<_> = mode_trace
        .lines()
        .find(|line| line.starts_with("K_ALIGN\t0\tredone\t"))
        .unwrap()
        .split('\t')
        .collect();
    let redo: Vec<_> = mode_trace
        .lines()
        .find(|line| line.contains("\tredo_enter\t"))
        .unwrap()
        .split('\t')
        .collect();
    let query_fasta = std::fs::read_to_string(format!(
        "{}/../docs/evidence/tlosan_stage_c/seg_hard_query_20260924/query.faa",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut query: Vec<_> = query_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes().map(aa_char_to_ncbistdaa))
        .collect();
    query[..40].fill(21);
    let query_info = BlastCompoQueryInfo {
        origin: 0,
        seq: BlastCompoSequenceData::from_ncbistdaa(&query),
        composition: read_aa_composition(&query),
        eff_search_space: 15225.0,
        words: Some(build_query_word_hashes(&query)),
        without_selenocysteine: std::sync::OnceLock::new(),
    };
    let subject_fasta = std::fs::read_to_string(format!(
        "{}/../docs/evidence/tlosan_stage_c/seg_hard_query_20260924/subjects.fna",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let subject_nt: Vec<_> = subject_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    let hsp = GappedHsp {
        frame: incoming[12].parse().unwrap(),
        score: 656,
        q_start: incoming[8].parse().unwrap(),
        q_end: incoming[9].parse().unwrap(),
        q_gapped_start: call[4].parse().unwrap(),
        s_start: incoming[10].parse().unwrap(),
        s_end: incoming[11].parse().unwrap(),
        s_gapped_start: call[5].parse().unwrap(),
    };
    assert_eq!(
        (hsp.score as f64 * 32.0) as i32,
        incoming[5].parse().unwrap()
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
    // c++/src/algo/blast/core/blast_kappa.c:3577-3595
    use crate::algorithm::tblastn::search_gapped::{
        preliminary_hsps_of_letters, PreliminaryProfile,
    };
    use crate::algorithm::tblastn::stage_d_linking::{link_preliminary_hsps, reap_by_evalue};
    use crate::algorithm::tblastn::stage_d_stats::{
        local_parameters_for_call, LocalParameterCall, LocalParameterOptions,
    };
    use crate::config::ProteinScoringSpec;
    use crate::stats::spouge::lookup_protein_gumbel_params;
    use crate::stats::tables::{lookup_protein_params_gapped, lookup_protein_params_ungapped};
    use crate::utils::seg::SegParams;
    let gapped = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        (subject_nt.len() / 3) as i64,
    )
    .unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-847:
    let parameters = local_parameters_for_call(
        &[(160, true)],
        subject_nt.len() as i64,
        1,
        &[gapped],
        &[ungapped],
        LocalParameterOptions {
            expect_value: 10.0,
            do_sum_stats: true,
            max_intron_length: 0,
            gap_trigger_bits: 22.0,
            word_xdrop_bits: 7.0,
            scale_factor: 1.0,
            gumbel: Some(&gumbel),
            eff_searchsp_override: None,
            ungapped: None,
        },
        LocalParameterCall::Initial {
            min_subject_length: (subject_nt.len() / 3) as i32,
            composition_based_stats: 2,
        },
    )
    .unwrap();
    assert_eq!(parameters.lengths[0].eff_searchsp, 15225);
    let seg = SegParams::default();
    let search_query: Vec<_> = query_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    let word_xdrop = [parameters.cutoffs[0].word_xdrop];
    let word_cutoff = [parameters.cutoffs[0].word_cutoff];
    let hit_cutoff = [parameters.cutoffs[0].hit_cutoff];
    let profile = PreliminaryProfile {
        seg: Some(&seg),
        soft_masking: false,
        threshold: 13,
        window: 40,
        word_xdrop: &word_xdrop,
        word_cutoff: &word_cutoff,
        mask_lowercase: false,
        matrix: ScoringMatrix::Blosum62,
        word_size: 3,
        gap_open: 11,
        gap_extend: 1,
        gap_xdrop: 38,
        gapped_cutoff: &hit_cutoff,
        hsp_num_max: i32::MAX as usize,
        gapped: true,
        subject_besthit: false,
    };
    let stage_c_hsps =
        preliminary_hsps_of_letters(&[&search_query], &subject_nt, 1, profile).unwrap();
    assert_eq!(stage_c_hsps, vec![(0, hsp)]);
    let mut preliminary_linked = link_preliminary_hsps(
        &stage_c_hsps,
        &[160],
        &parameters.lengths,
        subject_nt.len() as i32,
        &[gapped],
        Some(&gumbel),
        parameters.link.as_ref().unwrap(),
    )
    .unwrap();
    reap_by_evalue(&mut preliminary_linked, parameters.prelim_evalue);
    assert_eq!(preliminary_linked.hsps.len(), 1);
    let d_trace = std::fs::read_to_string(format!(
        "{root}/run_20260924/seg_hard_query_20260924_default.trace"
    ))
    .unwrap();
    let linked_row: Vec<_> = d_trace
        .lines()
        .find(|line| line.starts_with("D_HSP\t0\tlink_after\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(preliminary_linked.hsps[0].hsp, hsp);
    assert_eq!(
        preliminary_linked.hsps[0].num,
        linked_row[12].parse().unwrap()
    );
    assert_eq!(
        preliminary_linked.hsps[0].evalue.to_bits(),
        linked_row[13].parse::<f64>().unwrap().to_bits()
    );
    let hsp = preliminary_linked.hsps[0].hsp;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
    // s_GetAlignParams reads the initial hit cutoffs and scaled score block.
    let params = local_kappa_redo_params(
        ScoringMatrix::Blosum62,
        11,
        1,
        &[gapped],
        &[true],
        &parameters,
        160,
        BlastCompoAdjustMode::CompositionMatrixAdjust,
        false,
        25.0,
        local_extension_final_xdrop(15.0, 25.0, gapped.lambda).unwrap(),
    )
    .unwrap();
    assert_eq!(params.gapping_params.x_dropoff, call[8].parse().unwrap());
    assert_eq!(params.gapping_params.gap_open, call[9].parse().unwrap());
    assert_eq!(params.gapping_params.gap_extend, call[10].parse().unwrap());
    assert_eq!(params.cutoff_score, redo[11].parse().unwrap());
    assert_eq!(
        (gapped.lambda / 32.0).to_bits(),
        redo[4].parse::<f64>().unwrap().to_bits()
    );
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let redone = redo_preliminary_match(
        &[hsp],
        0,
        &[query_info],
        &subject_nt,
        1,
        &params,
        gapped.lambda / 32.0,
        ScoringMatrix::Blosum62,
        &mut scratch,
        &mut workspace,
        &mut None,
    )
    .unwrap();
    let align = redone.alignments_by_query[0].as_ref().unwrap();
    assert_eq!(align.score, expected[5].parse().unwrap());
    assert_eq!(
        align.matrix_adjust_rule as i32,
        expected[6].parse().unwrap()
    );
    assert_eq!(align.query_start, expected[8].parse().unwrap());
    assert_eq!(align.query_end, expected[9].parse().unwrap());
    assert_eq!(align.match_start, expected[10].parse().unwrap());
    assert_eq!(align.match_end, expected[11].parse().unwrap());
    assert_eq!(align.frame, expected[12].parse().unwrap());
    assert_eq!(redone.lambda_ratio.unwrap().to_bits(), 1.0f64.to_bits());
    assert!(params.gapping_params.context.get().is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1462-1465;
// core/blast_kappa.c:1474-1553,3577-3733;
// composition_adjustment/compo_heap.c:252-275
#[test]
fn code32_local_api_subject_translation_redo_and_scores_match_ncbi() {
    use crate::algorithm::tblastn::stage_d_linking::{link_preliminary_hsps, reap_by_evalue};
    use crate::algorithm::tblastn::stage_d_stats::{
        local_parameters_for_call, LocalParameterCall, LocalParameterOptions,
    };
    use crate::config::ProteinScoringSpec;
    use crate::core::composition_adjustment::adjust_scores::{
        blast_adjust_scores, read_aa_composition,
    };
    use crate::core::composition_adjustment::redo_alignment::build_query_word_hashes;
    use crate::stats::spouge::lookup_protein_gumbel_params;
    use crate::stats::tables::{
        lookup_protein_params_gapped, lookup_protein_params_ungapped, KarlinParams,
    };
    use crate::utils::matrix::aa_char_to_ncbistdaa;

    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../docs/evidence/tlosan_stage_d/code32_local_api_20260925_cli_calibrated"
    );
    let stage_a = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../docs/evidence/tlosan_stage_a/fixtures"
    );
    let query_fasta = std::fs::read_to_string(format!("{stage_a}/query.faa")).unwrap();
    let query: Vec<_> = query_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes().map(aa_char_to_ncbistdaa))
        .collect();
    let subject_fasta = std::fs::read_to_string(format!("{stage_a}/subject_code32.fna")).unwrap();
    let subject_nt: Vec<_> = subject_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    assert_eq!((query.len(), subject_nt.len()), (120, 360));
    let trace = std::fs::read_to_string(format!("{root}/code32.trace")).unwrap();
    let mode = std::fs::read_to_string(format!("{root}/code32_mode2.trace")).unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3595
    let prelim_rows: Vec<_> = trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_PRELIM\t"))
        .collect();
    let ncbi_preliminary: Vec<GappedHsp> = prelim_rows
        .iter()
        .enumerate()
        .map(|(index, row)| {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(f[2].parse::<usize>().unwrap(), index);
            assert_eq!(f[4], "0");
            GappedHsp {
                frame: f[5].parse().unwrap(),
                score: f[3].parse().unwrap(),
                q_start: f[6].parse().unwrap(),
                q_end: f[7].parse().unwrap(),
                q_gapped_start: f[8].parse().unwrap(),
                s_start: f[9].parse().unwrap(),
                s_end: f[10].parse().unwrap(),
                s_gapped_start: f[11].parse().unwrap(),
            }
        })
        .collect();
    assert_eq!(ncbi_preliminary.len(), 2);
    assert_eq!(
        ncbi_preliminary.iter().map(|h| h.score).collect::<Vec<_>>(),
        [656, 16]
    );
    let call: Vec<_> = trace
        .lines()
        .find(|line| line.starts_with("K_TRACE_ENTER\t"))
        .unwrap()
        .split('\t')
        .collect();
    let redo: Vec<_> = mode
        .lines()
        .find(|line| line.contains("\tredo_enter\t"))
        .unwrap()
        .split('\t')
        .collect();
    let expected: Vec<_> = mode
        .lines()
        .find(|line| line.contains("\tredone\t"))
        .unwrap()
        .split('\t')
        .collect();
    let heap: Vec<_> = trace
        .lines()
        .find(|line| line.starts_with("K_TRACE_HEAP_HSP\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(redo[3], "2");
    assert_eq!(redo[6], "1");
    assert_eq!(redo[7], "360");
    assert_eq!(redo[8], "2");
    assert_eq!(redo[9], "1");
    assert_eq!(redo[11], "288");
    let gapped = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        120,
    )
    .unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-847:
    let parameters = local_parameters_for_call(
        &[(query.len(), true)],
        subject_nt.len() as i64,
        1,
        &[gapped],
        &[ungapped],
        LocalParameterOptions {
            expect_value: 10.0,
            do_sum_stats: true,
            max_intron_length: 0,
            gap_trigger_bits: 22.0,
            word_xdrop_bits: 7.0,
            scale_factor: 1.0,
            gumbel: Some(&gumbel),
            eff_searchsp_override: None,
            ungapped: None,
        },
        LocalParameterCall::Initial {
            min_subject_length: 120,
            composition_based_stats: 2,
        },
    )
    .unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
    // c++/src/algo/blast/core/blast_kappa.c:3577-3595
    use crate::algorithm::tblastn::search_gapped::{
        preliminary_hsps_of_letters, PreliminaryProfile,
    };
    use crate::utils::seg::SegParams;
    let search_query: Vec<_> = query_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    let word_xdrop = [parameters.cutoffs[0].word_xdrop];
    let word_cutoff = [parameters.cutoffs[0].word_cutoff];
    let hit_cutoff = [parameters.cutoffs[0].hit_cutoff];
    let seg = SegParams::default();
    let profile = PreliminaryProfile {
        seg: Some(&seg),
        soft_masking: false,
        threshold: 13,
        window: 40,
        word_xdrop: &word_xdrop,
        word_cutoff: &word_cutoff,
        mask_lowercase: false,
        matrix: ScoringMatrix::Blosum62,
        word_size: 3,
        gap_open: 11,
        gap_extend: 1,
        gap_xdrop: 38,
        gapped_cutoff: &hit_cutoff,
        hsp_num_max: i32::MAX as usize,
        gapped: true,
        subject_besthit: false,
    };
    let stage_c_hsps =
        preliminary_hsps_of_letters(&[&search_query], &subject_nt, 32, profile).unwrap();
    assert_eq!(
        stage_c_hsps,
        ncbi_preliminary
            .iter()
            .copied()
            .map(|hsp| (0, hsp))
            .collect::<Vec<_>>()
    );
    let mut preliminary_linked = link_preliminary_hsps(
        &stage_c_hsps,
        &[query.len() as i32],
        &parameters.lengths,
        subject_nt.len() as i32,
        &[gapped],
        Some(&gumbel),
        parameters.link.as_ref().unwrap(),
    )
    .unwrap();
    reap_by_evalue(&mut preliminary_linked, parameters.prelim_evalue);
    assert_eq!(preliminary_linked.hsps.len(), 2);
    let preliminary_hsps: Vec<_> = preliminary_linked
        .hsps
        .iter()
        .map(|linked| linked.hsp)
        .collect();
    assert_eq!(preliminary_hsps, ncbi_preliminary);
    let d_trace = std::fs::read_to_string(format!("{root}/code32_d.trace")).unwrap();
    let linked_rows: Vec<_> = d_trace
        .lines()
        .filter(|line| line.starts_with("D_HSP\t0\tlink_after\t"))
        .collect();
    assert_eq!(linked_rows.len(), preliminary_linked.hsps.len());
    for (linked, row) in preliminary_linked.hsps.iter().zip(linked_rows) {
        let f: Vec<_> = row.split('\t').collect();
        assert_eq!(linked.hsp.score, f[10].parse().unwrap());
        assert_eq!(linked.num, f[12].parse().unwrap());
        assert_eq!(
            linked.evalue.to_bits(),
            f[13].parse::<f64>().unwrap().to_bits()
        );
    }
    let query_info = BlastCompoQueryInfo {
        origin: 0,
        seq: BlastCompoSequenceData::from_ncbistdaa(&query),
        composition: read_aa_composition(&query),
        eff_search_space: parameters.lengths[0].eff_searchsp as f64,
        words: Some(build_query_word_hashes(&query)),
        without_selenocysteine: std::sync::OnceLock::new(),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
    // s_GetAlignParams reads the initial hit cutoffs and scaled score block.
    let params = local_kappa_redo_params(
        ScoringMatrix::Blosum62,
        11,
        1,
        &[gapped],
        &[true],
        &parameters,
        query.len() as i32,
        BlastCompoAdjustMode::CompositionMatrixAdjust,
        false,
        25.0,
        local_extension_final_xdrop(15.0, 25.0, gapped.lambda).unwrap(),
    )
    .unwrap();
    assert_eq!(params.gapping_params.x_dropoff, call[8].parse().unwrap());
    assert_eq!(params.gapping_params.gap_open, call[9].parse().unwrap());
    assert_eq!(params.gapping_params.gap_extend, call[10].parse().unwrap());
    assert_eq!(params.cutoff_score, redo[11].parse().unwrap());
    assert_eq!(
        (gapped.lambda / 32.0).to_bits(),
        redo[4].parse::<f64>().unwrap().to_bits()
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1236-1251;
    // composition_adjustment/composition_adjustment.c:1413-1531
    let comp_trace = std::fs::read_to_string(format!("{root}/code32_composition.trace")).unwrap();
    let query_composition = read_aa_composition(&query);
    for which in ["query", "subject"] {
        let prefix = format!("K_COMP\t1\t{which}\t");
        let row: Vec<_> = comp_trace
            .lines()
            .find(|line| line.starts_with(&prefix))
            .unwrap()
            .split('\t')
            .collect();
        assert_eq!(
            row[3].parse::<i32>().unwrap(),
            query_composition.num_true_amino_acids
        );
        for (actual, bits) in query_composition.prob.iter().zip(&row[4..]) {
            assert_eq!(actual.to_bits(), u64::from_str_radix(bits, 16).unwrap());
        }
    }
    let mut matrix_workspace = BlastCompositionWorkspace::new_blosum62();
    let adjusted = blast_adjust_scores(
        &params.matrix_info,
        &query_composition,
        query.len() as i32,
        &query_composition,
        query.len() as i32,
        BlastCompoAdjustMode::CompositionMatrixAdjust,
        0,
        &mut matrix_workspace,
        redo_calc_lambda,
    )
    .unwrap()
    .unwrap();
    let result: Vec<_> = comp_trace
        .lines()
        .find(|line| line.starts_with("K_COMP_RESULT\t1\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(
        adjusted.matrix_adjust_rule as i32,
        result[3].parse().unwrap()
    );
    assert_eq!(
        adjusted.lambda_ratio.to_bits(),
        result[4].parse::<f64>().unwrap().to_bits()
    );
    let matrix: Vec<_> = comp_trace
        .lines()
        .find(|line| line.starts_with("K_ADJUSTED\t1\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(matrix.len(), 2 + BLASTAA_SIZE * BLASTAA_SIZE);
    for (row, cells) in matrix[2..].chunks_exact(BLASTAA_SIZE).enumerate() {
        for (col, value) in cells.iter().enumerate() {
            assert_eq!(
                adjusted.adjusted_matrix.scores[row][col],
                value.parse::<i32>().unwrap(),
                "code32 matrix {row},{col}"
            );
        }
    }
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let redone = redo_preliminary_match(
        &preliminary_hsps,
        0,
        &[query_info],
        &subject_nt,
        32,
        &params,
        gapped.lambda / 32.0,
        ScoringMatrix::Blosum62,
        &mut scratch,
        &mut workspace,
        &mut None,
    )
    .unwrap();
    let alignment = redone.alignments_by_query[0].as_deref().unwrap();
    assert_eq!(alignment.score, expected[5].parse().unwrap());
    assert_eq!(
        alignment.matrix_adjust_rule as i32,
        expected[6].parse().unwrap()
    );
    assert_eq!(alignment.query_start, expected[8].parse().unwrap());
    assert_eq!(alignment.query_end, expected[9].parse().unwrap());
    assert_eq!(alignment.match_start, expected[10].parse().unwrap());
    assert_eq!(alignment.match_end, expected[11].parse().unwrap());
    assert_eq!(alignment.frame, expected[12].parse().unwrap());
    assert_eq!(redone.lambda_ratio.unwrap().to_bits(), 1.0f64.to_bits());
    let code = GeneticCode::try_from_id(32).unwrap();
    let mut target = TargetTranslation::new(&subject_nt, &code);
    assert_eq!(
        postredo_num_ident(alignment, &query, &mut target).unwrap(),
        heap[6].parse().unwrap()
    );
    let scaled = KarlinParams {
        lambda: gapped.lambda / 32.0,
        ..gapped
    };
    let mut link_params = parameters.link.unwrap();
    link_params.cutoff_small_gap = 0;
    let mut linked = link_preliminary_hsps(
        &[(
            0,
            GappedHsp {
                frame: alignment.frame as i8,
                score: alignment.score,
                q_start: alignment.query_start,
                q_end: alignment.query_end,
                q_gapped_start: 0,
                s_start: alignment.match_start,
                s_end: alignment.match_end,
                s_gapped_start: 0,
            },
        )],
        &[query.len() as i32],
        &parameters.lengths,
        subject_nt.len() as i32,
        &[scaled],
        Some(&gumbel),
        &link_params,
    )
    .unwrap();
    reap_by_evalue(&mut linked, 10.0);
    assert_eq!(linked.hsps.len(), 1);
    let would: Vec<_> = trace
        .lines()
        .find(|line| line.starts_with("K_TRACE_HEAP_WOULD\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(linked.hsps[0].hsp.score, would[3].parse().unwrap());
    assert_eq!(
        linked.best_evalue.to_bits(),
        would[2].parse::<f64>().unwrap().to_bits()
    );
    let bit =
        normalize_postredo_scores(&mut linked, gapped.lambda / 32.0, gapped.k.glibc_ln(), 32.0)[0];
    assert_eq!(linked.hsps[0].hsp.score, heap[3].parse().unwrap());
    assert_eq!(bit.to_bits(), heap[4].parse::<f64>().unwrap().to_bits());
    assert_eq!(
        linked.hsps[0].evalue.to_bits(),
        heap[5].parse::<f64>().unwrap().to_bits()
    );
    assert!(params.gapping_params.context.get().is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:769-814,3577-3733;
// composition_adjustment/redo_alignment.c:1101-1292
#[test]
fn multi_query_preliminary_hsps_redo_to_ncbi_alignment_order() {
    use crate::core::composition_adjustment::adjust_scores::read_aa_composition;
    use crate::core::composition_adjustment::redo_alignment::build_query_word_hashes;
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let root = format!(
        "{}/../docs/evidence/tlosan_stage_d",
        env!("CARGO_MANIFEST_DIR")
    );
    let mode = std::fs::read_to_string(format!(
        "{root}/kappa_mode2_20260924/multi_query_20260924_default.tsv"
    ))
    .unwrap();
    let call_trace = std::fs::read_to_string(format!(
        "{root}/kappa_traceback_20260924/multi_query_20260924_default.tsv"
    ))
    .unwrap();
    let query_fasta = std::fs::read_to_string(format!(
        "{}/../docs/evidence/tlosan_stage_c/multi_query_20260924/query.faa",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut queries: Vec<Vec<u8>> = Vec::new();
    for line in query_fasta.lines() {
        if line.starts_with('>') {
            queries.push(Vec::new());
        } else {
            queries
                .last_mut()
                .unwrap()
                .extend(line.bytes().map(aa_char_to_ncbistdaa));
        }
    }
    assert_eq!(
        queries.iter().map(Vec::len).collect::<Vec<_>>(),
        vec![120, 70, 120]
    );
    let query_infos: Vec<_> = queries
        .iter()
        .enumerate()
        .map(|(index, query)| BlastCompoQueryInfo {
            origin: 0,
            seq: BlastCompoSequenceData::from_ncbistdaa(query),
            composition: read_aa_composition(query),
            eff_search_space: [182004.0, 88074.0, 182004.0][index],
            words: Some(build_query_word_hashes(query)),
            without_selenocysteine: std::sync::OnceLock::new(),
        })
        .collect();
    let subject_fasta = std::fs::read_to_string(format!(
        "{}/../docs/evidence/tlosan_stage_c/multi_query_20260924/subjects.fna",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let subject_nt: Vec<_> = subject_fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3658-3685 converts, score-sorts,
    // relinks, and reaps the generated Kappa alignments in this order.
    use crate::algorithm::tblastn::stage_d_linking::{
        link_preliminary_hsps, reap_by_evalue, score_compare,
    };
    use crate::algorithm::tblastn::stage_d_stats::{
        local_parameters_for_call, LocalParameterCall, LocalParameterOptions,
    };
    use crate::config::ProteinScoringSpec;
    use crate::stats::spouge::lookup_protein_gumbel_params;
    use crate::stats::tables::{
        lookup_protein_params_gapped, lookup_protein_params_ungapped, KarlinParams,
    };
    let d_trace = std::fs::read_to_string(format!(
        "{root}/run_20260924/multi_query_20260924_default.trace"
    ))
    .unwrap();
    let gapped = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let scaled = KarlinParams {
        lambda: gapped.lambda / 32.0,
        ..gapped
    };
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        2_125,
    )
    .unwrap();
    let query_lengths = [120, 70, 120];
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-847:
    let parameters = local_parameters_for_call(
        &[(120, true), (70, true), (120, false)],
        6_377,
        1,
        &[gapped; 3],
        &[ungapped; 3],
        LocalParameterOptions {
            expect_value: 10.0,
            do_sum_stats: true,
            max_intron_length: 0,
            gap_trigger_bits: 22.0,
            word_xdrop_bits: 7.0,
            scale_factor: 1.0,
            gumbel: Some(&gumbel),
            eff_searchsp_override: None,
            ungapped: None,
        },
        LocalParameterCall::Initial {
            min_subject_length: 2_125,
            composition_based_stats: 2,
        },
    )
    .unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
    // c++/src/algo/blast/core/blast_kappa.c:3577-3595
    // Exercise the natural Stage C output through the same preliminary
    // link/reap before passing its retained HSPs to Kappa.
    use crate::algorithm::tblastn::search_gapped::{
        preliminary_hsps_of_letters, PreliminaryProfile,
    };
    use crate::utils::seg::SegParams;
    let word_xdrop: Vec<_> = parameters.cutoffs.iter().map(|p| p.word_xdrop).collect();
    let word_cutoff: Vec<_> = parameters.cutoffs.iter().map(|p| p.word_cutoff).collect();
    let hit_cutoff: Vec<_> = parameters.cutoffs.iter().map(|p| p.hit_cutoff).collect();
    let seg = SegParams::default();
    let profile = PreliminaryProfile {
        seg: Some(&seg),
        soft_masking: false,
        threshold: 13,
        window: 40,
        word_xdrop: &word_xdrop,
        word_cutoff: &word_cutoff,
        mask_lowercase: false,
        matrix: ScoringMatrix::Blosum62,
        word_size: 3,
        gap_open: 11,
        gap_extend: 1,
        gap_xdrop: 38,
        gapped_cutoff: &hit_cutoff,
        hsp_num_max: i32::MAX as usize,
        gapped: true,
        subject_besthit: false,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:614-625;
    // c++/src/algo/blast/core/blast_engine.c:484-525
    // Stage C encodes FASTA protein bytes for lookup; query_infos above
    // hold the NCBISTDAA bytes consumed by Kappa.
    let mut search_queries: Vec<Vec<u8>> = Vec::new();
    for line in query_fasta.lines() {
        if line.starts_with('>') {
            search_queries.push(Vec::new());
        } else {
            search_queries.last_mut().unwrap().extend(line.bytes());
        }
    }
    let query_refs: Vec<_> = search_queries.iter().map(Vec::as_slice).collect();
    let stage_c_hsps = preliminary_hsps_of_letters(&query_refs, &subject_nt, 1, profile).unwrap();
    assert_eq!(stage_c_hsps.len(), 21);
    let mut preliminary_linked = link_preliminary_hsps(
        &stage_c_hsps,
        &query_lengths,
        &parameters.lengths,
        subject_nt.len() as i32,
        &[gapped; 3],
        Some(&gumbel),
        parameters.link.as_ref().unwrap(),
    )
    .unwrap();
    reap_by_evalue(&mut preliminary_linked, parameters.prelim_evalue);
    assert_eq!(preliminary_linked.hsps.len(), 20);
    let stage_c_by_query: Vec<Vec<GappedHsp>> = (0..queries.len())
        .map(|context| {
            preliminary_linked
                .hsps
                .iter()
                .filter(|linked| linked.context == context)
                .map(|linked| linked.hsp)
                .collect()
        })
        .collect();
    let mut post_link = parameters.link.unwrap();
    post_link.cutoff_small_gap = 0;
    let redo_rows: Vec<_> = mode
        .lines()
        .filter(|line| line.contains("\tredo_enter\t"))
        .collect();
    assert_eq!(redo_rows.len(), 2);
    for (redo_index, redo_row) in redo_rows.iter().enumerate() {
        let redo: Vec<_> = redo_row.split('\t').collect();
        let prelim_rows: Vec<_> = call_trace
            .lines()
            .filter(|line| line.starts_with(&format!("K_TRACE_PRELIM\t{redo_index}\t")))
            .collect();
        assert_eq!(prelim_rows.len(), redo[3].parse::<usize>().unwrap());
        let mut preliminary = Vec::new();
        let mut query_context = None;
        for (index, row) in prelim_rows.iter().enumerate() {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(f[2].parse::<usize>().unwrap(), index);
            let context = f[4].parse::<i32>().unwrap();
            assert!(query_context.is_none_or(|current| current == context));
            query_context = Some(context);
            preliminary.push(GappedHsp {
                frame: f[5].parse().unwrap(),
                score: f[3].parse().unwrap(),
                q_start: f[6].parse().unwrap(),
                q_end: f[7].parse().unwrap(),
                q_gapped_start: f[8].parse().unwrap(),
                s_start: f[9].parse().unwrap(),
                s_end: f[10].parse().unwrap(),
                s_gapped_start: f[11].parse().unwrap(),
            });
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3595
        // Compare all saved incoming fields, then redo the HSPs computed
        // by Rust Stage C rather than substituting the trace as input.
        assert_eq!(stage_c_by_query[redo_index], preliminary);
        let preliminary = stage_c_by_query[redo_index].clone();
        let context = query_context.unwrap();
        assert_eq!(context, redo_index as i32);
        let first_call = call_trace
            .lines()
            .find(|line| line.starts_with(&format!("K_TRACE_ENTER\t{redo_index}\t")))
            .unwrap();
        let call: Vec<_> = first_call.split('\t').collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
        // s_GetAlignParams reads the initial hit cutoffs and scaled score block.
        let params = local_kappa_redo_params(
            ScoringMatrix::Blosum62,
            11,
            1,
            &[gapped; 3],
            &[true, true, false],
            &parameters,
            120,
            BlastCompoAdjustMode::CompositionMatrixAdjust,
            false,
            25.0,
            local_extension_final_xdrop(15.0, 25.0, gapped.lambda).unwrap(),
        )
        .unwrap();
        assert_eq!(params.gapping_params.x_dropoff, call[8].parse().unwrap());
        assert_eq!(params.gapping_params.gap_open, call[9].parse().unwrap());
        assert_eq!(params.gapping_params.gap_extend, call[10].parse().unwrap());
        assert_eq!(params.cutoff_score, redo[11].parse().unwrap());
        assert_eq!(
            (gapped.lambda / 32.0).to_bits(),
            redo[4].parse::<f64>().unwrap().to_bits()
        );
        let mut scratch = GapAlignScratch::new();
        let mut workspace = BlastCompositionWorkspace::new_blosum62();
        let redone = redo_preliminary_match(
            &preliminary,
            context,
            &query_infos,
            &subject_nt,
            1,
            &params,
            gapped.lambda / 32.0,
            ScoringMatrix::Blosum62,
            &mut scratch,
            &mut workspace,
            &mut None,
        )
        .unwrap();
        let expected: Vec<_> = mode
            .lines()
            .filter(|line| line.starts_with(&format!("K_ALIGN\t{}\tredone\t", redo[1])))
            .collect();
        let mut observed = redone.alignments_by_query[context as usize].as_deref();
        for (index, row) in expected.iter().enumerate() {
            let align =
                observed.unwrap_or_else(|| panic!("redo {redo_index} missing alignment {index}"));
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(
                align.score,
                f[5].parse().unwrap(),
                "redo {redo_index}, HSP {index} score"
            );
            assert_eq!(
                align.matrix_adjust_rule as i32,
                f[6].parse().unwrap(),
                "redo {redo_index}, HSP {index} rule"
            );
            assert_eq!(align.query_index, f[7].parse().unwrap());
            assert_eq!(
                align.query_start,
                f[8].parse().unwrap(),
                "redo {redo_index}, HSP {index} qstart"
            );
            assert_eq!(
                align.query_end,
                f[9].parse().unwrap(),
                "redo {redo_index}, HSP {index} qend"
            );
            assert_eq!(
                align.match_start,
                f[10].parse().unwrap(),
                "redo {redo_index}, HSP {index} sstart"
            );
            assert_eq!(
                align.match_end,
                f[11].parse().unwrap(),
                "redo {redo_index}, HSP {index} send"
            );
            assert_eq!(
                align.frame,
                f[12].parse().unwrap(),
                "redo {redo_index}, HSP {index} frame"
            );
            observed = align.next.as_deref();
        }
        assert!(observed.is_none(), "redo {redo_index} has extra alignments");
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-357,3658-3685:
        let mut linked_input = Vec::new();
        let mut align = redone.alignments_by_query[context as usize].as_deref();
        while let Some(value) = align {
            linked_input.push((
                context as usize,
                GappedHsp {
                    frame: value.frame as i8,
                    score: value.score,
                    q_start: value.query_start,
                    q_end: value.query_end,
                    q_gapped_start: 0,
                    s_start: value.match_start,
                    s_end: value.match_end,
                    s_gapped_start: 0,
                },
            ));
            align = value.next.as_deref();
        }
        linked_input.sort_by(|a, b| score_compare(&a.1, &b.1));
        reap_contained_postredo_hsps(&mut linked_input);
        let (link_event, reap_event) = if redo_index == 0 { (3, 5) } else { (6, 8) };
        let before_prefix = format!("D_HSP\t{link_event}\tlink_before\t");
        let before: Vec<_> = d_trace
            .lines()
            .filter(|line| line.starts_with(&before_prefix))
            .collect();
        assert_eq!(linked_input.len(), before.len());
        for (index, ((ctx, hsp), row)) in linked_input.iter().zip(before).enumerate() {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(
                *ctx,
                f[4].parse().unwrap(),
                "redo {redo_index} prelink {index} context"
            );
            assert_eq!(
                hsp.frame,
                f[5].parse().unwrap(),
                "redo {redo_index} prelink {index} frame"
            );
            assert_eq!(
                hsp.q_start,
                f[6].parse().unwrap(),
                "redo {redo_index} prelink {index} qstart"
            );
            assert_eq!(
                hsp.q_end,
                f[7].parse().unwrap(),
                "redo {redo_index} prelink {index} qend"
            );
            assert_eq!(
                hsp.s_start,
                f[8].parse().unwrap(),
                "redo {redo_index} prelink {index} sstart"
            );
            assert_eq!(
                hsp.s_end,
                f[9].parse().unwrap(),
                "redo {redo_index} prelink {index} send"
            );
            assert_eq!(
                hsp.score,
                f[10].parse().unwrap(),
                "redo {redo_index} prelink {index} score"
            );
        }
        let mut linked = link_preliminary_hsps(
            &linked_input,
            &query_lengths,
            &parameters.lengths,
            6_377,
            &[scaled; 3],
            Some(&gumbel),
            &post_link,
        )
        .unwrap();
        let after_prefix = format!("D_HSP\t{link_event}\tlink_after\t");
        let after: Vec<_> = d_trace
            .lines()
            .filter(|line| line.starts_with(&after_prefix))
            .collect();
        assert_eq!(linked.hsps.len(), after.len());
        for (index, (hsp, row)) in linked.hsps.iter().zip(after).enumerate() {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(
                hsp.hsp.score,
                f[10].parse().unwrap(),
                "redo {redo_index} linked {index} score"
            );
            assert_eq!(
                hsp.num,
                f[12].parse().unwrap(),
                "redo {redo_index} linked {index} num"
            );
            assert_eq!(
                hsp.evalue.to_bits(),
                f[13].parse::<f64>().unwrap().to_bits(),
                "redo {redo_index} linked {index} E-value"
            );
        }
        reap_by_evalue(&mut linked, 10.0);
        let reap_prefix = format!("D_HSP\t{reap_event}\treap_after\t");
        let reaped: Vec<_> = d_trace
            .lines()
            .filter(|line| line.starts_with(&reap_prefix))
            .collect();
        assert_eq!(
            linked.hsps.len(),
            reaped.len(),
            "redo {redo_index} reap count"
        );
        for (index, (hsp, row)) in linked.hsps.iter().zip(reaped.iter()).enumerate() {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(
                hsp.hsp.score,
                f[10].parse().unwrap(),
                "redo {redo_index} reaped {index} score"
            );
            assert_eq!(
                hsp.evalue.to_bits(),
                f[13].parse::<f64>().unwrap().to_bits(),
                "redo {redo_index} reaped {index} E-value"
            );
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3671-3736
        let heap_trace = std::fs::read_to_string(format!(
            "{root}/kappa_traceback_20260924/multi_query_20260924_default.tsv"
        ))
        .unwrap();
        let would_rows: Vec<_> = heap_trace
            .lines()
            .filter(|line| line.starts_with("K_TRACE_HEAP_WOULD\t"))
            .collect();
        let would: Vec<_> = would_rows[redo_index].split('\t').collect();
        assert_eq!(
            linked.best_evalue.to_bits(),
            would[2].parse::<f64>().unwrap().to_bits()
        );
        assert_eq!(linked.hsps[0].hsp.score, would[3].parse().unwrap());
        assert_eq!(would[9], "1");
        let bits =
            normalize_postredo_scores(&mut linked, gapped.lambda / 32.0, gapped.k.glibc_ln(), 32.0);
        let heap_rows: Vec<_> = heap_trace
            .lines()
            .filter(|line| line.starts_with("K_TRACE_HEAP_HSP\t"))
            .collect();
        let expected_heap: Vec<_> = heap_rows
            .iter()
            .filter(|row| row.split('\t').nth(7).unwrap() == redo_index.to_string())
            .collect();
        assert_eq!(linked.hsps.len(), expected_heap.len());
        let code = GeneticCode::try_from_id(1).unwrap();
        let mut target = TargetTranslation::new(&subject_nt, &code);
        let mut identity_by_hsp = std::collections::HashMap::new();
        let mut alignment = redone.alignments_by_query[context as usize].as_deref();
        while let Some(value) = alignment {
            let identity =
                postredo_num_ident(value, query_infos[context as usize].seq.data(), &mut target)
                    .unwrap();
            identity_by_hsp.insert(
                (
                    value.frame,
                    value.query_start,
                    value.query_end,
                    value.match_start,
                    value.match_end,
                    value.score,
                ),
                identity,
            );
            alignment = value.next.as_deref();
        }
        for (index, ((hsp, bit_score), row)) in linked
            .hsps
            .iter()
            .zip(bits.iter())
            .zip(expected_heap.iter())
            .enumerate()
        {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(
                hsp.hsp.score,
                f[3].parse().unwrap(),
                "normalized HSP {index} score"
            );
            assert_eq!(
                bit_score.to_bits(),
                f[4].parse::<f64>().unwrap().to_bits(),
                "normalized HSP {index} bit score"
            );
            assert_eq!(
                hsp.evalue.to_bits(),
                f[5].parse::<f64>().unwrap().to_bits(),
                "normalized HSP {index} E-value"
            );
            let original_score: i32 = reaped[index].split('\t').nth(10).unwrap().parse().unwrap();
            let key = (
                i32::from(hsp.hsp.frame),
                hsp.hsp.q_start,
                hsp.hsp.q_end,
                hsp.hsp.s_start,
                hsp.hsp.s_end,
                original_score,
            );
            assert_eq!(
                identity_by_hsp[&key],
                f[6].parse::<usize>().unwrap(),
                "normalized HSP {index} identities"
            );
        }
        assert!(params.gapping_params.context.get().is_none());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:224-273;
// c++/src/algo/blast/core/blast_hits_priv.h:65-70
#[test]
fn postredo_containment_keeps_ncbi_score_frame_and_endpoint_order() {
    let hsp = |frame, score, q_start, q_end, s_start, s_end| GappedHsp {
        frame,
        score,
        q_start,
        q_end,
        s_start,
        s_end,
        q_gapped_start: 0,
        s_gapped_start: 0,
    };
    let mut rows = vec![
        (0, hsp(1, 100, 10, 50, 20, 60)),
        (0, hsp(1, 99, 10, 50, 20, 60)),
        (0, hsp(-1, 99, 15, 45, 25, 55)),
        (1, hsp(1, 99, 15, 45, 25, 55)),
        (0, hsp(1, 101, 15, 45, 25, 55)),
        (0, hsp(1, 98, 10, 50, 20, 61)),
    ];
    reap_contained_postredo_hsps(&mut rows);
    assert_eq!(
        rows.iter().map(|row| row.1.score).collect::<Vec<_>>(),
        vec![100, 99, 99, 101, 98]
    );
    assert_eq!(rows[0].1.q_start, 10);
    assert_eq!(rows[4].1.s_end, 61);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1924-1948;
// c++/include/algo/blast/core/gapinfo.h:44-61
#[test]
fn kappa_traceback_matches_ncbi_saved_inputs_and_edit_scripts() {
    fn decode(hex: &str) -> Vec<u8> {
        hex.as_bytes()
            .chunks_exact(2)
            .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
            .collect()
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1896-1957;
    // composition_adjustment/redo_alignment.c:1219-1254
    // Include both code-32 calls in the CLI-calibrated local-subject
    // oracle, including the weak alignment removed after redo.
    for (case, trace_path, matrix_path) in [
        (
            "seg_hard_query_20260924_default",
            "kappa_traceback_20260924/seg_hard_query_20260924_default.tsv",
            "kappa_composition_matrix_scores_20260924/seg_hard_query_20260924_default.tsv",
        ),
        (
            "multi_query_20260924_default",
            "kappa_traceback_20260924/multi_query_20260924_default.tsv",
            "kappa_composition_matrix_scores_20260924/multi_query_20260924_default.tsv",
        ),
        (
            "code32_local_subject",
            "code32_local_api_20260925_cli_calibrated/code32.trace",
            "code32_local_api_20260925_cli_calibrated/code32_composition.trace",
        ),
        (
            "heap_replacement_112_subjects",
            "kappa_heap_rejection_20260925/result_order_20260925/ncbi.trace",
            "kappa_heap_rejection_20260925/natural_mode2_20260925/composition.tsv",
        ),
    ] {
        let root = format!(
            "{}/../docs/evidence/tlosan_stage_d",
            env!("CARGO_MANIFEST_DIR")
        );
        let trace = std::fs::read_to_string(format!("{root}/{trace_path}")).unwrap();
        let matrix_trace = std::fs::read_to_string(format!("{root}/{matrix_path}")).unwrap();
        let matrices: Vec<_> = matrix_trace
            .lines()
            .filter(|line| line.starts_with("K_ADJUSTED\t"))
            .collect();
        let rows: Vec<_> = trace
            .lines()
            .filter(|line| {
                [
                    "K_TRACE_ENTER\t",
                    "K_TRACE_QUERY\t",
                    "K_TRACE_SUBJECT\t",
                    "K_TRACE_RETURN\t",
                    "K_TRACE_EDIT\t",
                ]
                .iter()
                .any(|prefix| line.starts_with(prefix))
            })
            .collect();
        assert_eq!(rows.len() % 5, 0);
        assert_eq!(rows.len() / 5, matrices.len());
        for (event, block) in rows.chunks_exact(5).enumerate() {
            let enter: Vec<_> = block[0].split('\t').collect();
            let query: Vec<_> = block[1].split('\t').collect();
            let subject: Vec<_> = block[2].split('\t').collect();
            let outcome: Vec<_> = block[3].split('\t').collect();
            let edit: Vec<_> = block[4].split('\t').collect();
            assert_eq!(
                (enter[0], query[0], subject[0], outcome[0], edit[0]),
                (
                    "K_TRACE_ENTER",
                    "K_TRACE_QUERY",
                    "K_TRACE_SUBJECT",
                    "K_TRACE_RETURN",
                    "K_TRACE_EDIT"
                )
            );
            assert_eq!(enter[2].parse::<usize>().unwrap(), event);
            assert_eq!(query[1].parse::<usize>().unwrap(), event);
            assert_eq!(subject[1].parse::<usize>().unwrap(), event);
            assert_eq!(outcome[2].parse::<usize>().unwrap(), event);
            assert_eq!(edit[1].parse::<usize>().unwrap(), event);
            assert_eq!(enter[3], "41");
            assert_eq!(enter[11], "1");
            assert_eq!(enter[12], "32");
            let matrix_fields: Vec<_> = matrices[event].split('\t').collect();
            assert_eq!(matrix_fields[1].parse::<usize>().unwrap(), event);
            assert_eq!(matrix_fields.len(), 2 + BLASTAA_SIZE * BLASTAA_SIZE);
            let mut scores = [[0i32; BLASTAA_SIZE]; BLASTAA_SIZE];
            for (row, cells) in matrix_fields[2..].chunks_exact(BLASTAA_SIZE).enumerate() {
                for (col, value) in cells.iter().enumerate() {
                    scores[row][col] = value.parse().unwrap();
                }
            }
            let adjusted = AdjustedProteinMatrix { scores };
            let query_data = BlastCompoSequenceData::from_ncbistdaa(&decode(query[2]));
            let subject_data = BlastCompoSequenceData::from_ncbistdaa(&decode(subject[2]));
            assert_eq!(query_data.length, enter[6].parse().unwrap());
            assert_eq!(subject_data.length, enter[7].parse().unwrap());
            let query_range = BlastCompoSequenceRange {
                begin: 0,
                end: query_data.length,
                context: 0,
            };
            let subject_range = BlastCompoSequenceRange {
                begin: 0,
                end: subject_data.length,
                context: 1,
            };
            let mut scratch = GapAlignScratch::new();
            let observed = redo_one_alignment_from_local_starts(
                enter[4].parse().unwrap(),
                enter[5].parse().unwrap(),
                &query_data,
                &query_range,
                &subject_data,
                &subject_range,
                EMatrixAdjustRule::UserSpecifiedRelEntropy,
                Some(&adjusted),
                ScoringMatrix::Blosum62,
                enter[9].parse().unwrap(),
                enter[10].parse().unwrap(),
                enter[8].parse().unwrap(),
                &mut scratch,
            )
            .unwrap()
            .unwrap();
            assert_eq!(outcome[3], "0", "{case}: event {event}");
            assert_eq!(
                observed.score,
                outcome[4].parse().unwrap(),
                "{case}: event {event}"
            );
            assert_eq!(
                observed.query_start,
                outcome[5].parse().unwrap(),
                "{case}: event {event}"
            );
            assert_eq!(
                observed.query_end,
                outcome[6].parse().unwrap(),
                "{case}: event {event}"
            );
            assert_eq!(
                observed.match_start,
                outcome[7].parse().unwrap(),
                "{case}: event {event}"
            );
            assert_eq!(
                observed.match_end,
                outcome[8].parse().unwrap(),
                "{case}: event {event}"
            );
            let Some(BlastCompoAlignmentContext::EditScript(ref script)) = observed.context else {
                panic!("TBLASTN redo returned no edit script");
            };
            assert_eq!(script.len(), edit[2].parse::<usize>().unwrap());
            let observed_ops: Vec<_> = script
                .iter()
                .map(|op| match op {
                    GapEditOp::Sub(n) => format!("3:{n}"),
                    GapEditOp::Del(n) => format!("0:{n}"),
                    GapEditOp::Ins(n) => format!("6:{n}"),
                })
                .collect();
            assert_eq!(observed_ops, edit[3..], "{case}: event {event}");
        }
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
// c++/src/algo/blast/core/blast_hits.c:3071-3115,3404-3417;
// c++/src/algo/blast/core/blast_hspstream.c:144-152,289-319;
// c++/src/algo/blast/core/blast_kappa.c:3391-3425
#[test]
fn multi_subject_stage_c_lists_enter_kappa_in_ncbi_stream_order() {
    use crate::algorithm::tblastn::search_gapped::{
        preliminary_hsps_of_letters, PreliminaryProfile,
    };
    use crate::algorithm::tblastn::stage_d_linking::{
        compare_preliminary_lists_for_kappa, link_preliminary_hsps, reap_by_evalue, LinkedHspList,
    };
    use crate::algorithm::tblastn::stage_d_stats::{
        local_parameters_for_call, LocalParameterCall, LocalParameterOptions,
    };
    use crate::config::ProteinScoringSpec;
    use crate::stats::spouge::lookup_protein_gumbel_params;
    use crate::stats::tables::{lookup_protein_params_gapped, lookup_protein_params_ungapped};
    use crate::utils::seg::SegParams;
    use std::collections::HashMap;

    let root = format!("{}/../docs/evidence", env!("CARGO_MANIFEST_DIR"));
    let read_fasta = |path: &str| -> Vec<(String, Vec<u8>)> {
        let mut records: Vec<(String, Vec<u8>)> = Vec::new();
        for line in std::fs::read_to_string(path).unwrap().lines() {
            if let Some(id) = line.strip_prefix('>') {
                records.push((id.to_string(), Vec::new()));
            } else {
                records.last_mut().unwrap().1.extend(line.bytes());
            }
        }
        records
    };
    let query = read_fasta(&format!("{root}/tlosan_stage_c/run_20260923/query.faa"))
        .remove(0)
        .1;
    let subjects = read_fasta(&format!("{root}/tlosan_stage_c/run_20260923/subjects.fna"));
    let total_nt_length: usize = subjects.iter().map(|(_, seq)| seq.len()).sum();
    assert_eq!(
        (query.len(), subjects.len(), total_nt_length),
        (120, 13, 4694)
    );
    let trace = std::fs::read_to_string(format!(
        "{root}/tlosan_stage_d/run_20260924/run_20260923_default.trace"
    ))
    .unwrap();
    let kappa_trace = std::fs::read_to_string(format!(
        "{root}/tlosan_stage_d/kappa_traceback_20260924/run_20260923_default.tsv"
    ))
    .unwrap();
    let mut event_oid = HashMap::new();
    for line in trace.lines().filter(|line| line.starts_with("D_LIST\t")) {
        let f: Vec<_> = line.split('\t').collect();
        let event: usize = f[1].parse().unwrap();
        if event <= 22 && f[2] == "link_before" && f[3] != "NULL" {
            event_oid.insert(event, f[3].parse::<usize>().unwrap());
        }
    }
    let mut before: HashMap<usize, Vec<Vec<&str>>> = HashMap::new();
    let mut after: HashMap<usize, Vec<Vec<&str>>> = HashMap::new();
    for line in trace.lines().filter(|line| line.starts_with("D_HSP\t")) {
        let f: Vec<_> = line.split('\t').collect();
        let event: usize = f[1].parse().unwrap();
        let Some(&oid) = event_oid.get(&event) else {
            continue;
        };
        match f[2] {
            "link_before" => before.entry(oid).or_default().push(f),
            "link_after" => after.entry(oid).or_default().push(f),
            _ => {}
        }
    }
    let gapped = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        (total_nt_length / 3) as i64,
    )
    .unwrap();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-847:
    let parameters = local_parameters_for_call(
        &[(query.len(), true)],
        total_nt_length as i64,
        1,
        &[gapped],
        &[ungapped],
        LocalParameterOptions {
            expect_value: 10.0,
            do_sum_stats: true,
            max_intron_length: 0,
            gap_trigger_bits: 22.0,
            word_xdrop_bits: 7.0,
            scale_factor: 1.0,
            gumbel: Some(&gumbel),
            eff_searchsp_override: None,
            ungapped: None,
        },
        LocalParameterCall::Initial {
            min_subject_length: 120,
            composition_based_stats: 2,
        },
    )
    .unwrap();
    assert_eq!(parameters.cutoffs[0].word_cutoff, 18);
    assert_eq!(parameters.cutoffs[0].hit_cutoff, 18);
    assert_eq!(parameters.cutoffs[0].word_xdrop, 16);
    let seg = SegParams::default();
    let word_xdrop = [parameters.cutoffs[0].word_xdrop];
    let word_cutoff = [parameters.cutoffs[0].word_cutoff];
    let hit_cutoff = [parameters.cutoffs[0].hit_cutoff];
    let profile = PreliminaryProfile {
        seg: Some(&seg),
        soft_masking: false,
        threshold: 13,
        window: 40,
        word_xdrop: &word_xdrop,
        word_cutoff: &word_cutoff,
        mask_lowercase: false,
        matrix: ScoringMatrix::Blosum62,
        word_size: 3,
        gap_open: 11,
        gap_extend: 1,
        gap_xdrop: 38,
        gapped_cutoff: &hit_cutoff,
        hsp_num_max: i32::MAX as usize,
        gapped: true,
        subject_besthit: false,
    };
    let mut retained: Vec<(usize, LinkedHspList)> = Vec::new();
    for (oid, (_, subject)) in subjects.iter().enumerate() {
        let preliminary = preliminary_hsps_of_letters(&[&query], subject, 1, profile).unwrap();
        let expected = before.get(&oid).map(Vec::as_slice).unwrap_or(&[]);
        assert_eq!(preliminary.len(), expected.len(), "OID {oid} prelink count");
        for ((context, hsp), row) in preliminary.iter().zip(expected) {
            assert_eq!(*context, row[4].parse().unwrap(), "OID {oid} context");
            assert_eq!(hsp.frame, row[5].parse().unwrap(), "OID {oid} frame");
            assert_eq!(hsp.q_start, row[6].parse().unwrap(), "OID {oid} qstart");
            assert_eq!(hsp.q_end, row[7].parse().unwrap(), "OID {oid} qend");
            assert_eq!(hsp.s_start, row[8].parse().unwrap(), "OID {oid} sstart");
            assert_eq!(hsp.s_end, row[9].parse().unwrap(), "OID {oid} send");
            assert_eq!(hsp.score, row[10].parse().unwrap(), "OID {oid} score");
            assert_eq!(
                hsp.s_gapped_start,
                row[16].parse().unwrap(),
                "OID {oid} gapped start"
            );
        }
        if preliminary.is_empty() {
            continue;
        }
        let mut linked = link_preliminary_hsps(
            &preliminary,
            &[query.len() as i32],
            &parameters.lengths,
            subject.len() as i32,
            &[gapped],
            Some(&gumbel),
            parameters.link.as_ref().unwrap(),
        )
        .unwrap();
        let expected_linked = after.get(&oid).map(Vec::as_slice).unwrap_or(&[]);
        assert_eq!(
            linked.hsps.len(),
            expected_linked.len(),
            "OID {oid} linked count"
        );
        for (hsp, row) in linked.hsps.iter().zip(expected_linked) {
            assert_eq!(
                hsp.hsp.score,
                row[10].parse().unwrap(),
                "OID {oid} linked score"
            );
            assert_eq!(hsp.num, row[12].parse().unwrap(), "OID {oid} linked num");
            assert_eq!(
                hsp.evalue.to_bits(),
                row[13].parse::<f64>().unwrap().to_bits(),
                "OID {oid} linked E-value"
            );
        }
        reap_by_evalue(&mut linked, parameters.prelim_evalue);
        if !linked.hsps.is_empty() {
            retained.push((oid, linked));
        }
    }
    assert_eq!(retained.len(), 11);
    retained.sort_by(|(oid_a, a), (oid_b, b)| {
        compare_preliminary_lists_for_kappa(*oid_a as i32, a, *oid_b as i32, b)
    });
    let expected_oids: Vec<_> = kappa_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_HEAP_WOULD\t"))
        .map(|line| line.split('\t').nth(1).unwrap().parse::<usize>().unwrap())
        .collect();
    assert_eq!(
        retained.iter().map(|(oid, _)| *oid).collect::<Vec<_>>(),
        expected_oids
    );
    for (redo_index, (_, linked)) in retained.iter().enumerate() {
        let expected_prelim: Vec<_> = kappa_trace
            .lines()
            .filter(|line| line.starts_with(&format!("K_TRACE_PRELIM\t{redo_index}\t")))
            .collect();
        assert_eq!(linked.hsps.len(), expected_prelim.len());
        for (linked, row) in linked.hsps.iter().zip(expected_prelim) {
            let f: Vec<_> = row.split('\t').collect();
            assert_eq!(linked.hsp.score, f[3].parse().unwrap());
            assert_eq!(linked.hsp.frame, f[5].parse().unwrap());
            assert_eq!(linked.hsp.q_start, f[6].parse().unwrap());
            assert_eq!(linked.hsp.q_end, f[7].parse().unwrap());
            assert_eq!(linked.hsp.q_gapped_start, f[8].parse().unwrap());
            assert_eq!(linked.hsp.s_start, f[9].parse().unwrap());
            assert_eq!(linked.hsp.s_end, f[10].parse().unwrap());
            assert_eq!(linked.hsp.s_gapped_start, f[11].parse().unwrap());
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2509-2511,3577-3733;
    // c++/src/algo/blast/composition_adjustment/compo_heap.c:251-276,329-400,443-468
    use crate::algorithm::tblastn::kappa_heap::{CompoHeap, CompoHeapRecord};
    use crate::algorithm::tblastn::stage_d_linking::score_compare;
    use crate::algorithm::tblastn::stage_d_results::{
        KappaHspPayload, KappaResultHitList, KappaResultList,
    };
    use crate::core::composition_adjustment::adjust_scores::read_aa_composition;
    use crate::core::composition_adjustment::redo_alignment::build_query_word_hashes;
    use crate::stats::tables::KarlinParams;
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let mode_trace = std::fs::read_to_string(format!(
        "{root}/tlosan_stage_d/kappa_mode2_20260924/run_20260923_default.tsv"
    ))
    .unwrap();
    let redo_rows: Vec<_> = mode_trace
        .lines()
        .filter(|line| line.contains("\tredo_enter\t"))
        .collect();
    let would_rows: Vec<_> = kappa_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_HEAP_WOULD\t"))
        .collect();
    let heap_hsp_rows: Vec<_> = kappa_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_HEAP_HSP\t"))
        .collect();
    assert_eq!(
        (redo_rows.len(), would_rows.len(), heap_hsp_rows.len()),
        (11, 11, 11)
    );
    let query_aa: Vec<_> = query.iter().copied().map(aa_char_to_ncbistdaa).collect();
    let query_infos = [BlastCompoQueryInfo {
        origin: 0,
        seq: BlastCompoSequenceData::from_ncbistdaa(&query_aa),
        composition: read_aa_composition(&query_aa),
        eff_search_space: parameters.lengths[0].eff_searchsp as f64,
        words: Some(build_query_word_hashes(&query_aa)),
        without_selenocysteine: std::sync::OnceLock::new(),
    }];
    let scaled = KarlinParams {
        lambda: gapped.lambda / 32.0,
        ..gapped
    };
    let mut post_link = parameters.link.unwrap();
    post_link.cutoff_small_gap = 0;
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let mut heap = CompoHeap::new(500, 0.002).unwrap();
    let mut postredo_by_oid = HashMap::new();
    let mut result = KappaResultHitList::new(500).unwrap();
    let result_trace = std::fs::read_to_string(format!(
        "{root}/tlosan_stage_d/kappa_result_order_20260925/run_20260923_default.tsv"
    ))
    .unwrap();
    let result_in: Vec<_> = result_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_RESULT_UPDATE_IN\t"))
        .collect();
    let result_out: Vec<_> = result_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_RESULT_UPDATE_OUT\t"))
        .collect();
    let code = GeneticCode::try_from_id(1).unwrap();
    for (redo_index, (oid, preliminary)) in retained.iter().enumerate() {
        let redo: Vec<_> = redo_rows[redo_index].split('\t').collect();
        let call: Vec<_> = kappa_trace
            .lines()
            .find(|line| line.starts_with(&format!("K_TRACE_ENTER\t{redo_index}\t")))
            .unwrap()
            .split('\t')
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
        // s_GetAlignParams reads the initial hit cutoffs and scaled score block.
        let params = local_kappa_redo_params(
            ScoringMatrix::Blosum62,
            11,
            1,
            &[gapped],
            &[true],
            &parameters,
            query.len() as i32,
            BlastCompoAdjustMode::CompositionMatrixAdjust,
            false,
            25.0,
            local_extension_final_xdrop(15.0, 25.0, gapped.lambda).unwrap(),
        )
        .unwrap();
        assert_eq!(params.gapping_params.x_dropoff, call[8].parse().unwrap());
        assert_eq!(params.gapping_params.gap_open, call[9].parse().unwrap());
        assert_eq!(params.gapping_params.gap_extend, call[10].parse().unwrap());
        assert_eq!(params.cutoff_score, redo[11].parse().unwrap());
        assert_eq!(
            (gapped.lambda / 32.0).to_bits(),
            redo[4].parse::<f64>().unwrap().to_bits()
        );
        let preliminary_hsps: Vec<_> = preliminary.hsps.iter().map(|linked| linked.hsp).collect();
        let subject = &subjects[*oid].1;
        let redone = redo_preliminary_match(
            &preliminary_hsps,
            0,
            &query_infos,
            subject,
            1,
            &params,
            gapped.lambda / 32.0,
            ScoringMatrix::Blosum62,
            &mut scratch,
            &mut workspace,
            &mut None,
        )
        .unwrap();
        let align = redone.alignments_by_query[0].as_deref().unwrap();
        assert!(align.next.is_none(), "OID {oid} extra alignment");
        let align_prefix = format!("K_ALIGN\t{}\tredone\t", redo[1]);
        let expected_align: Vec<_> = mode_trace
            .lines()
            .find(|line| line.starts_with(&align_prefix))
            .unwrap()
            .split('\t')
            .collect();
        assert_eq!(
            align.score,
            expected_align[5].parse().unwrap(),
            "OID {oid} redo score"
        );
        assert_eq!(
            align.matrix_adjust_rule as i32,
            expected_align[6].parse().unwrap()
        );
        assert_eq!(align.query_start, expected_align[8].parse().unwrap());
        assert_eq!(align.query_end, expected_align[9].parse().unwrap());
        assert_eq!(align.match_start, expected_align[10].parse().unwrap());
        assert_eq!(align.match_end, expected_align[11].parse().unwrap());
        assert_eq!(align.frame, expected_align[12].parse().unwrap());
        let mut input = vec![(
            0,
            GappedHsp {
                frame: align.frame as i8,
                score: align.score,
                q_start: align.query_start,
                q_end: align.query_end,
                q_gapped_start: 0,
                s_start: align.match_start,
                s_end: align.match_end,
                s_gapped_start: 0,
            },
        )];
        input.sort_by(|a, b| score_compare(&a.1, &b.1));
        reap_contained_postredo_hsps(&mut input);
        let mut postredo = link_preliminary_hsps(
            &input,
            &[query.len() as i32],
            &parameters.lengths,
            subject.len() as i32,
            &[scaled],
            Some(&gumbel),
            &post_link,
        )
        .unwrap();
        reap_by_evalue(&mut postredo, 10.0);
        assert_eq!(postredo.hsps.len(), 1);
        let would: Vec<_> = would_rows[redo_index].split('\t').collect();
        assert_eq!(*oid, would[1].parse::<usize>().unwrap());
        assert_eq!(
            postredo.best_evalue.to_bits(),
            would[2].parse::<f64>().unwrap().to_bits()
        );
        assert_eq!(postredo.hsps[0].hsp.score, would[3].parse().unwrap());
        let candidate = CompoHeapRecord {
            best_evalue: postredo.best_evalue,
            best_score: postredo.hsps[0].hsp.score,
            subject_index: *oid as i32,
        };
        assert_eq!(heap.len(), would[4].parse().unwrap());
        assert_eq!(heap.capacity(), would[6].parse().unwrap());
        assert_eq!(
            heap.worst_evalue().to_bits(),
            would[8].parse::<f64>().unwrap().to_bits()
        );
        assert_eq!(heap.would_insert(candidate), would[9] == "1");
        let bits =
            normalize_postredo_scores(&mut postredo, scaled.lambda, gapped.k.glibc_ln(), 32.0);
        let mut target = TargetTranslation::new(subject, &code);
        let identities = postredo_num_ident(align, &query_aa, &mut target).unwrap();
        let heap_hsp: Vec<_> = heap_hsp_rows[redo_index].split('\t').collect();
        assert_eq!(*oid, heap_hsp[1].parse::<usize>().unwrap());
        assert_eq!(postredo.hsps[0].hsp.score, heap_hsp[3].parse().unwrap());
        assert_eq!(
            bits[0].to_bits(),
            heap_hsp[4].parse::<f64>().unwrap().to_bits()
        );
        assert_eq!(
            postredo.hsps[0].evalue.to_bits(),
            heap_hsp[5].parse::<f64>().unwrap().to_bits()
        );
        assert_eq!(identities, heap_hsp[6].parse().unwrap());
        assert_eq!(postredo.hsps[0].hsp.frame, heap_hsp[8].parse().unwrap());
        assert!(heap.insert(candidate).is_none());
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-358,3687-3713:
        let Some(BlastCompoAlignmentContext::EditScript(script)) = align.context.as_ref() else {
            panic!("OID {oid} Kappa HSP lacks an edit script");
        };
        let converted = ConvertedKappaHsp {
            context: 0,
            hsp: postredo.hsps[0].hsp,
            edit_script: script.clone(),
            matrix_adjust_rule: align.matrix_adjust_rule,
        };
        let stats = postredo_converted_stats(&converted, &query_aa, &mut target).unwrap();
        assert_eq!(stats.0, identities);
        let report = KappaHspPayload {
            bit_score: bits[0],
            num_ident: i32::try_from(stats.0).unwrap(),
            num_positives: stats.1,
            report_num_ident: stats.0,
            report_mismatches: i64::try_from(stats.3).unwrap(),
            align_length: stats.2,
            mismatches: stats.3,
            gap_opens: stats.4,
            gap_letters: stats.5,
            edit_script: converted.edit_script,
            matrix_adjust_rule: converted.matrix_adjust_rule,
            query_left_out: 0,
            nullb: None,
        };
        postredo_by_oid.insert(*oid as i32, (postredo, vec![report]));
        assert!(params.gapping_params.context.get().is_none());
    }
    let pop_rows: Vec<_> = kappa_trace
        .lines()
        .filter(|line| line.starts_with("K_TRACE_HEAP_POP\t"))
        .collect();
    let mut result_index = 0;
    for row in pop_rows {
        let f: Vec<_> = row.split('\t').collect();
        let popped = heap.pop();
        if f[1] == "-1" {
            assert!(popped.is_none());
        } else {
            let popped = popped.unwrap();
            assert_eq!(popped.subject_index, f[1].parse().unwrap());
            assert_eq!(heap.len(), f[2].parse::<usize>().unwrap());
            assert_eq!(
                popped.best_evalue.to_bits(),
                f[3].parse::<f64>().unwrap().to_bits()
            );
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2494-2515;
            // core/blast_hits.c:3243-3297,3420-3437:
            let expected_in: Vec<_> = result_in[result_index].split('\t').collect();
            assert_eq!(popped.subject_index, expected_in[1].parse().unwrap());
            assert_eq!(result.lists().len(), expected_in[2].parse().unwrap());
            assert_eq!(
                result.worst_evalue().to_bits(),
                expected_in[4].parse::<f64>().unwrap().to_bits()
            );
            assert_eq!(result.low_score(), expected_in[5].parse().unwrap());
            let (hsps, payloads) = postredo_by_oid.remove(&popped.subject_index).unwrap();
            assert_eq!(hsps.hsps[0].hsp.score, expected_in[8].parse().unwrap());
            let saved_hsp: Vec<_> = heap_hsp_rows
                .iter()
                .find(|row| row.split('\t').nth(1) == Some(expected_in[1]))
                .unwrap()
                .split('\t')
                .collect();
            assert_eq!(
                payloads[0].bit_score.to_bits(),
                saved_hsp[4].parse::<f64>().unwrap().to_bits()
            );
            assert_eq!(payloads[0].num_ident, saved_hsp[6].parse().unwrap());
            result
                .update(KappaResultList {
                    oid: popped.subject_index,
                    hsps,
                    payloads,
                })
                .unwrap();
            let expected_out: Vec<_> = result_out[result_index].split('\t').collect();
            assert_eq!(result.lists().len(), expected_out[3].parse().unwrap());
            assert_eq!(
                result.worst_evalue().to_bits(),
                expected_out[4].parse::<f64>().unwrap().to_bits()
            );
            assert_eq!(result.low_score(), expected_out[5].parse().unwrap());
            assert_eq!(
                result
                    .lists()
                    .iter()
                    .map(|list| list.oid)
                    .collect::<Vec<_>>(),
                expected_out[7..]
                    .iter()
                    .map(|value| value.parse::<i32>().unwrap())
                    .collect::<Vec<_>>()
            );
            result_index += 1;
        }
    }
    assert_eq!(result_index, result_in.len());
    let reverse_out: Vec<_> = result_trace
        .lines()
        .find(|line| line.starts_with("K_TRACE_RESULT_REVERSE_OUT\t0\t"))
        .unwrap()
        .split('\t')
        .collect();
    result.reverse_order();
    assert_eq!(
        result
            .lists()
            .iter()
            .map(|list| list.oid)
            .collect::<Vec<_>>(),
        reverse_out[3..]
            .iter()
            .map(|value| value.parse::<i32>().unwrap())
            .collect::<Vec<_>>()
    );
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1760-1772,1934-1946
// Direct unit boundary only: this synthetic sentinel tests callback state,
// separate from natural FASTA runtime reachability. The exact pinned C
// s_NewAlignmentFromGapAlign owner provides every expected coordinate,
// score and complete script for zero and nonzero range origins.
#[test]
fn test_tblastn_fence_signed_caller_matches_pinned_ncbi() {
    let expected = include_str!("../../../tests/unit/blastp_fence_signed_caller_expected.tsv");
    let mut observed = String::from("qstart\tsstart\tfence_position\tquery_origin\tsubject_origin\tscore\tquery_start\tquery_stop\tsubject_start\tsubject_stop\tedits\n");
    for line in expected.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let qstart: usize = f[0].parse().unwrap();
        let sstart: usize = f[1].parse().unwrap();
        let position: i32 = f[2].parse().unwrap();
        let qb: i32 = f[3].parse().unwrap();
        let sb: i32 = f[4].parse().unwrap();
        let query_data = BlastCompoSequenceData::from_ncbistdaa(&[1u8; 6]);
        let mut sequence = [1u8; 6];
        if position >= 0 {
            sequence[usize::try_from(position).unwrap()] = 201;
        }
        let subject_data = BlastCompoSequenceData::from_ncbistdaa(&sequence);
        let qrange = BlastCompoSequenceRange {
            begin: qb,
            end: qb + 6,
            context: 0,
        };
        let srange = BlastCompoSequenceRange {
            begin: sb,
            end: sb + 6,
            context: 0,
        };
        let mut scratch = GapAlignScratch::new();
        let result = redo_one_alignment_from_local_starts(
            qstart,
            sstart,
            &query_data,
            &qrange,
            &subject_data,
            &srange,
            EMatrixAdjustRule::DontAdjustMatrix,
            None,
            ScoringMatrix::Blosum62,
            11,
            1,
            18,
            &mut scratch,
        )
        .unwrap()
        .expect("successful NCBI callback preserves signed payload");
        let score = result.score;
        let Some(BlastCompoAlignmentContext::EditScript(script)) = result.context.as_ref() else {
            panic!("NCBI callback transfers even an empty edit script")
        };
        let (qs, qe, ss, se) = (
            result.query_start,
            result.query_end,
            result.match_start,
            result.match_end,
        );
        let edits = if script.is_empty() {
            "-".to_owned()
        } else {
            script
                .iter()
                .map(|op| {
                    let kind = match op {
                        GapEditOp::Sub(_) => 3,
                        GapEditOp::Del(_) => 0,
                        GapEditOp::Ins(_) => 6,
                    };
                    format!("{kind}:{}", op.num())
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let payload = format!("{score}\t{qs}\t{qe}\t{ss}\t{se}\t{edits}");
        assert_eq!(
            payload,
            f[7..].join("\t"),
            "direct callback case {}",
            f[..5].join("/")
        );
        observed.push_str(&format!("{}\t{payload}\n", f[..5].join("\t")));
    }
    if let Some(root) = std::env::var_os("LOSAT_FENCE_CALLER_DUMP") {
        std::fs::write(
            std::path::Path::new(&root).join("tblastn_caller_actual.tsv"),
            observed,
        )
        .unwrap();
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:983-1021
// The reports compare the rows' letters: a codon of D/N (RAT) or E/Q (SAR) is X in the search
// and B or Z in the rows, an all-N codon X in both. Query X against the B is identical in the
// search and in no report; query E against the Z is positive in the reports (BLOSUM62 E/Z 4)
// and not in the search (E/X -1). Both strands.
#[test]
fn report_counts_compare_an_ambiguous_codon_as_the_rows_show_it() {
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let code = GeneticCode::try_from_id(1).unwrap();
    let query: Vec<u8> = b"MXEXM"
        .iter()
        .map(|&aa| aa_char_to_ncbistdaa(aa))
        .collect();
    for (subject, frame) in [
        (&b"ATGRATSARNNNATG"[..], 1i8),
        (&b"CATNNNYTSATYCAT"[..], -1i8),
    ] {
        let converted = ConvertedKappaHsp {
            context: 0,
            hsp: GappedHsp {
                frame,
                score: 10,
                q_start: 0,
                q_end: 5,
                q_gapped_start: 0,
                s_start: 0,
                s_end: 5,
                s_gapped_start: 0,
            },
            edit_script: vec![GapEditOp::Sub(5)],
            matrix_adjust_rule: EMatrixAdjustRule::DontAdjustMatrix,
        };
        let mut target = TargetTranslation::new(subject, &code);
        let ((ident, positives, length, mismatches, _, _), shown) =
            report_converted_stats(&converted, &query, &mut target, ScoringMatrix::Blosum62)
                .unwrap();
        assert_eq!(
            (ident, positives, length, mismatches),
            (4, 4, 5, 1),
            "frame {frame}"
        );
        assert_eq!(shown, (3, 2), "frame {frame}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4650-4653
// A one-hit alignment that starts on the frame's trailing NULLB with a single `Sub(1)`
// leaves `s_end == s_start - 1` (`found_end` false); `report_converted_stats` must not fail
// on the negative `s_end - s_start` span.
#[test]
fn report_converted_stats_handles_single_column_nullb_start() {
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let code = GeneticCode::try_from_id(1).unwrap();
    let query: Vec<u8> = b"MKT".iter().map(|&aa| aa_char_to_ncbistdaa(aa)).collect();
    let subject = b"ATGAAAACGATGAAA"; // 15 nt -> 5 aa, trailing NULLB at offset 5
    let converted = ConvertedKappaHsp {
        context: 0,
        hsp: GappedHsp {
            frame: 1,
            score: 50,
            q_start: 1,
            q_end: 0,
            q_gapped_start: 1,
            s_start: 5,
            s_end: 4,
            s_gapped_start: 5,
        },
        edit_script: vec![GapEditOp::Sub(1)],
        matrix_adjust_rule: EMatrixAdjustRule::DontAdjustMatrix,
    };
    let mut target = TargetTranslation::new(subject, &code);
    let ((ident, positives, length, mismatches, gap_opens, gap_letters), shown) =
        report_converted_stats(&converted, &query, &mut target, ScoringMatrix::Blosum62).unwrap();
    assert_eq!(
        (ident, positives, length, mismatches, gap_opens, gap_letters),
        (0, 0, 1, 1, 0, 0)
    );
    assert_eq!(shown, (0, 1));
}
