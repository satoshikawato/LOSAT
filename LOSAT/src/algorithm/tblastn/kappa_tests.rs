use super::*;
use crate::algorithm::tblastn::stage_d_linking::{
    compare_preliminary_lists_for_kappa, link_preliminary_hsps, reap_by_evalue, score_compare,
};
use crate::algorithm::tblastn::trace_tests::{
    alignment_hsp, assert_alignment_row, assert_linked_rows, assert_prelim_rows,
    assert_redo_params, compo_query_info, context_row, default_local_parameters, edit_ops,
    link_rows_by_oid, retained_lists, slices, to_ncbistdaa, Folder,
};
use crate::common::GapEditOp;
use crate::utils::genetic_code::GeneticCode;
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:769-814,1898-1950,3577-3661
#[test]
fn hard_seg_preliminary_hsp_redoes_to_ncbi_alignment() {
    let traceback = Folder::new("tlosan_stage_d/kappa_traceback_20260924")
        .trace("seg_hard_query_20260924_default.tsv");
    let call = traceback.first("K_TRACE_ENTER");
    assert_eq!(call.str(3), "41");
    let mode = Folder::new("tlosan_stage_d/kappa_mode2_20260924")
        .trace("seg_hard_query_20260924_default.tsv");
    let incoming = mode.first("K_ALIGN\t0\tincoming");
    let expected = mode.first("K_ALIGN\t0\tredone");
    let redo = mode.events("K_CALL", "redo_enter").remove(0);
    let stage_c = Folder::stage_c("seg_hard_query_20260924");
    let query_letters = stage_c.query();
    let mut query = to_ncbistdaa(&query_letters);
    query[..40].fill(21);
    let query_info = compo_query_info(&query, 15225.0);
    let subject_nt = stage_c.subject();
    let hsp = GappedHsp {
        frame: incoming.get(12),
        score: 656,
        q_start: incoming.get(8),
        q_end: incoming.get(9),
        q_gapped_start: call.get(4),
        s_start: incoming.get(10),
        s_end: incoming.get(11),
        s_gapped_start: call.get(5),
    };
    assert_eq!((hsp.score as f64 * 32.0) as i32, incoming.get(5));
    let defaults = default_local_parameters(
        &[(160, true)],
        subject_nt.len(),
        (subject_nt.len() / 3) as i32,
    );
    assert_eq!(defaults.parameters.lengths[0].eff_searchsp, 15225);
    let stage_c_hsps = defaults.stage_c(&[&query_letters], &subject_nt, 1);
    assert_eq!(stage_c_hsps, vec![(0, hsp)]);
    let mut preliminary_linked = defaults.link(&stage_c_hsps, &[160], subject_nt.len() as i32);
    reap_by_evalue(&mut preliminary_linked, defaults.parameters.prelim_evalue);
    assert_eq!(preliminary_linked.hsps.len(), 1);
    let d_trace =
        Folder::new("tlosan_stage_d/run_20260924").trace("seg_hard_query_20260924_default.trace");
    let linked_row = d_trace.first("D_HSP\t0\tlink_after");
    assert_eq!(preliminary_linked.hsps[0].hsp, hsp);
    assert_eq!(preliminary_linked.hsps[0].num, linked_row.get(12));
    assert_eq!(
        preliminary_linked.hsps[0].evalue.to_bits(),
        linked_row.bits(13)
    );
    let hsp = preliminary_linked.hsps[0].hsp;
    let scaled_lambda = defaults.scaled().lambda;
    let params = defaults.redo_params(&[true], 160);
    assert_redo_params(&params, &call, &redo, scaled_lambda);
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let redone = redo_preliminary_match(
        &[hsp],
        0,
        &[query_info],
        &subject_nt,
        1,
        &params,
        scaled_lambda,
        ScoringMatrix::Blosum62,
        &mut scratch,
        &mut workspace,
        &mut None,
    )
    .unwrap();
    let align = redone.alignments_by_query[0].as_ref().unwrap();
    assert_alignment_row(align, &expected, "hard SEG redo");
    assert_eq!(redone.lambda_ratio.unwrap().to_bits(), 1.0f64.to_bits());
    assert!(params.gapping_params.context.get().is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1462-1465;
// core/blast_kappa.c:1474-1553,3577-3733;
// composition_adjustment/compo_heap.c:252-275
#[test]
fn code32_local_api_subject_translation_redo_and_scores_match_ncbi() {
    use crate::core::composition_adjustment::adjust_scores::{
        blast_adjust_scores, read_aa_composition,
    };

    let root = Folder::new("tlosan_stage_d/code32_local_api_20260925_cli_calibrated");
    let stage_a = Folder::new("tlosan_stage_a/fixtures");
    let query_letters = stage_a.query();
    let query = to_ncbistdaa(&query_letters);
    let subject_nt = stage_a.fasta("subject_code32.fna").remove(0).1;
    assert_eq!((query.len(), subject_nt.len()), (120, 360));
    let trace = root.trace("code32.trace");
    let mode = root.trace("code32_mode2.trace");
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3595
    let ncbi_preliminary: Vec<GappedHsp> = trace
        .rows("K_TRACE_PRELIM")
        .iter()
        .enumerate()
        .map(|(index, row)| {
            assert_eq!(row.get::<usize>(2), index);
            assert_eq!(row.str(4), "0");
            row.prelim_hsp()
        })
        .collect();
    assert_eq!(ncbi_preliminary.len(), 2);
    assert_eq!(
        ncbi_preliminary.iter().map(|h| h.score).collect::<Vec<_>>(),
        [656, 16]
    );
    let call = trace.first("K_TRACE_ENTER");
    let redo = mode.events("K_CALL", "redo_enter").remove(0);
    let expected = mode.events("K_ALIGN", "redone").remove(0);
    let heap = trace.first("K_TRACE_HEAP_HSP");
    assert_eq!(redo.str(3), "2");
    assert_eq!(redo.str(6), "1");
    assert_eq!(redo.str(7), "360");
    assert_eq!(redo.str(8), "2");
    assert_eq!(redo.str(9), "1");
    assert_eq!(redo.str(11), "288");
    let defaults = default_local_parameters(&[(query.len(), true)], subject_nt.len(), 120);
    let gapped = defaults.gapped;
    let gumbel = &defaults.gumbel;
    let parameters = &defaults.parameters;
    let stage_c_hsps = defaults.stage_c(&[&query_letters], &subject_nt, 32);
    assert_eq!(
        stage_c_hsps,
        ncbi_preliminary
            .iter()
            .copied()
            .map(|hsp| (0, hsp))
            .collect::<Vec<_>>()
    );
    let mut preliminary_linked = defaults.link(
        &stage_c_hsps,
        &[query.len() as i32],
        subject_nt.len() as i32,
    );
    reap_by_evalue(&mut preliminary_linked, parameters.prelim_evalue);
    assert_eq!(preliminary_linked.hsps.len(), 2);
    let preliminary_hsps: Vec<_> = preliminary_linked
        .hsps
        .iter()
        .map(|linked| linked.hsp)
        .collect();
    assert_eq!(preliminary_hsps, ncbi_preliminary);
    let d_trace = root.trace("code32_d.trace");
    assert_linked_rows(
        &preliminary_linked.hsps,
        &d_trace.rows("D_HSP\t0\tlink_after"),
        "code32 link",
    );
    let query_info = compo_query_info(&query, parameters.lengths[0].eff_searchsp as f64);
    let scaled_lambda = defaults.scaled().lambda;
    let params = defaults.redo_params(&[true], query.len() as i32);
    assert_redo_params(&params, &call, &redo, scaled_lambda);
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1236-1251;
    // composition_adjustment/composition_adjustment.c:1413-1531
    let comp_trace = root.trace("code32_composition.trace");
    let query_composition = read_aa_composition(&query);
    for which in ["query", "subject"] {
        let row = comp_trace.first(&format!("K_COMP\t1\t{which}"));
        assert_eq!(row.get::<i32>(3), query_composition.num_true_amino_acids);
        for (actual, bits) in query_composition.prob.iter().zip(&row.fields()[4..]) {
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
    let result = comp_trace.first("K_COMP_RESULT\t1");
    assert_eq!(adjusted.matrix_adjust_rule as i32, result.get(3));
    assert_eq!(adjusted.lambda_ratio.to_bits(), result.bits(4));
    let matrix = comp_trace.first("K_ADJUSTED\t1").matrix();
    assert_eq!(
        adjusted.adjusted_matrix.scores, matrix,
        "code32 adjusted matrix"
    );
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let redone = redo_preliminary_match(
        &preliminary_hsps,
        0,
        &[query_info],
        &subject_nt,
        32,
        &params,
        scaled_lambda,
        ScoringMatrix::Blosum62,
        &mut scratch,
        &mut workspace,
        &mut None,
    )
    .unwrap();
    let alignment = redone.alignments_by_query[0].as_deref().unwrap();
    assert_alignment_row(alignment, &expected, "code32 redo");
    assert_eq!(redone.lambda_ratio.unwrap().to_bits(), 1.0f64.to_bits());
    let code = GeneticCode::try_from_id(32).unwrap();
    let mut target = TargetTranslation::new(&subject_nt, &code);
    assert_eq!(
        postredo_num_ident(alignment, &query, &mut target).unwrap(),
        heap.get::<usize>(6)
    );
    let mut linked = link_preliminary_hsps(
        &[(0, alignment_hsp(alignment))],
        &[query.len() as i32],
        &parameters.lengths,
        subject_nt.len() as i32,
        &[defaults.scaled()],
        Some(gumbel),
        &defaults.post_link(),
    )
    .unwrap();
    reap_by_evalue(&mut linked, 10.0);
    assert_eq!(linked.hsps.len(), 1);
    let would = trace.first("K_TRACE_HEAP_WOULD");
    assert_eq!(linked.hsps[0].hsp.score, would.get(3));
    assert_eq!(linked.best_evalue.to_bits(), would.bits(2));
    let bit =
        normalize_postredo_scores(&mut linked, gapped.lambda / 32.0, gapped.k.glibc_ln(), 32.0)[0];
    assert_eq!(linked.hsps[0].hsp.score, heap.get(3));
    assert_eq!(bit.to_bits(), heap.bits(4));
    assert_eq!(linked.hsps[0].evalue.to_bits(), heap.bits(5));
    assert!(params.gapping_params.context.get().is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:769-814,3577-3733;
// composition_adjustment/redo_alignment.c:1101-1292
#[test]
fn multi_query_preliminary_hsps_redo_to_ncbi_alignment_order() {
    let stage_d = Folder::new("tlosan_stage_d");
    let mode = stage_d.trace("kappa_mode2_20260924/multi_query_20260924_default.tsv");
    let call_trace = stage_d.trace("kappa_traceback_20260924/multi_query_20260924_default.tsv");
    let stage_c = Folder::stage_c("multi_query_20260924");
    let search_query_records = stage_c.queries();
    let search_queries = slices(&search_query_records);
    let queries: Vec<Vec<u8>> = search_queries
        .iter()
        .map(|letters| to_ncbistdaa(letters))
        .collect();
    assert_eq!(
        queries.iter().map(Vec::len).collect::<Vec<_>>(),
        vec![120, 70, 120]
    );
    let query_infos: Vec<_> = queries
        .iter()
        .enumerate()
        .map(|(index, query)| compo_query_info(query, [182004.0, 88074.0, 182004.0][index]))
        .collect();
    let subject_nt = stage_c.subject();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3658-3685 converts, score-sorts,
    // relinks, and reaps the generated Kappa alignments in this order.
    let d_trace = stage_d.trace("run_20260924/multi_query_20260924_default.trace");
    let defaults = default_local_parameters(&[(120, true), (70, true), (120, false)], 6_377, 2_125);
    let scaled = defaults.scaled();
    let query_lengths = [120, 70, 120];
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
    // c++/src/algo/blast/core/blast_kappa.c:3577-3595
    // Exercise the natural Stage C output through the same preliminary
    // link/reap before passing its retained HSPs to Kappa.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:614-625;
    // c++/src/algo/blast/core/blast_engine.c:484-525
    // Stage C encodes FASTA protein bytes for lookup; query_infos above
    // hold the NCBISTDAA bytes consumed by Kappa.
    let stage_c_hsps = defaults.stage_c(&search_queries, &subject_nt, 1);
    assert_eq!(stage_c_hsps.len(), 21);
    let mut preliminary_linked =
        defaults.link(&stage_c_hsps, &query_lengths, subject_nt.len() as i32);
    reap_by_evalue(&mut preliminary_linked, defaults.parameters.prelim_evalue);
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
    let post_link = defaults.post_link();
    let redo_rows = mode.events("K_CALL", "redo_enter");
    assert_eq!(redo_rows.len(), 2);
    for (redo_index, redo) in redo_rows.iter().enumerate() {
        let prelim_rows = call_trace.rows(&format!("K_TRACE_PRELIM\t{redo_index}"));
        assert_eq!(prelim_rows.len(), redo.get::<usize>(3));
        let mut preliminary = Vec::new();
        let mut query_context = None;
        for (index, row) in prelim_rows.iter().enumerate() {
            assert_eq!(row.get::<usize>(2), index);
            let context = row.get::<i32>(4);
            assert!(query_context.is_none_or(|current| current == context));
            query_context = Some(context);
            preliminary.push(row.prelim_hsp());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3595
        // Compare all saved incoming fields, then redo the HSPs computed
        // by Rust Stage C rather than substituting the trace as input.
        assert_eq!(stage_c_by_query[redo_index], preliminary);
        let preliminary = stage_c_by_query[redo_index].clone();
        let context = query_context.unwrap();
        assert_eq!(context, redo_index as i32);
        let call = call_trace.first(&format!("K_TRACE_ENTER\t{redo_index}"));
        let params = defaults.redo_params(&[true, true, false], 120);
        assert_redo_params(&params, &call, redo, scaled.lambda);
        let mut scratch = GapAlignScratch::new();
        let mut workspace = BlastCompositionWorkspace::new_blosum62();
        let redone = redo_preliminary_match(
            &preliminary,
            context,
            &query_infos,
            &subject_nt,
            1,
            &params,
            scaled.lambda,
            ScoringMatrix::Blosum62,
            &mut scratch,
            &mut workspace,
            &mut None,
        )
        .unwrap();
        let expected = mode.rows(&format!("K_ALIGN\t{}\tredone", redo.str(1)));
        let mut observed = redone.alignments_by_query[context as usize].as_deref();
        for (index, row) in expected.iter().enumerate() {
            let align =
                observed.unwrap_or_else(|| panic!("redo {redo_index} missing alignment {index}"));
            assert_alignment_row(align, row, &format!("redo {redo_index}, HSP {index}"));
            assert_eq!(align.query_index, row.get(7));
            observed = align.next.as_deref();
        }
        assert!(observed.is_none(), "redo {redo_index} has extra alignments");
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-357,3658-3685:
        let mut linked_input = Vec::new();
        let mut align = redone.alignments_by_query[context as usize].as_deref();
        while let Some(value) = align {
            linked_input.push((context as usize, alignment_hsp(value)));
            align = value.next.as_deref();
        }
        linked_input.sort_by(|a, b| score_compare(&a.1, &b.1));
        reap_contained_postredo_hsps(&mut linked_input);
        let (link_event, reap_event) = if redo_index == 0 { (3, 5) } else { (6, 8) };
        let before = d_trace.rows(&format!("D_HSP\t{link_event}\tlink_before"));
        assert_eq!(linked_input.len(), before.len());
        for (index, (input, row)) in linked_input.iter().zip(before).enumerate() {
            assert_eq!(
                context_row(input),
                context_row(&row.d_hsp()),
                "redo {redo_index} prelink {index}"
            );
        }
        let mut linked = link_preliminary_hsps(
            &linked_input,
            &query_lengths,
            &defaults.parameters.lengths,
            6_377,
            &[scaled; 3],
            Some(&defaults.gumbel),
            &post_link,
        )
        .unwrap();
        let after = d_trace.rows(&format!("D_HSP\t{link_event}\tlink_after"));
        assert_linked_rows(&linked.hsps, &after, &format!("redo {redo_index} linked"));
        reap_by_evalue(&mut linked, 10.0);
        let reaped = d_trace.rows(&format!("D_HSP\t{reap_event}\treap_after"));
        assert_eq!(
            linked.hsps.len(),
            reaped.len(),
            "redo {redo_index} reap count"
        );
        for (index, (hsp, row)) in linked.hsps.iter().zip(reaped.iter()).enumerate() {
            assert_eq!(
                hsp.hsp.score,
                row.get(10),
                "redo {redo_index} reaped {index} score"
            );
            assert_eq!(
                hsp.evalue.to_bits(),
                row.bits(13),
                "redo {redo_index} reaped {index} E-value"
            );
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3671-3736
        let would_rows = call_trace.rows("K_TRACE_HEAP_WOULD");
        let would = &would_rows[redo_index];
        assert_eq!(linked.best_evalue.to_bits(), would.bits(2));
        assert_eq!(linked.hsps[0].hsp.score, would.get(3));
        assert_eq!(would.str(9), "1");
        let bits = normalize_postredo_scores(
            &mut linked,
            scaled.lambda,
            defaults.gapped.k.glibc_ln(),
            32.0,
        );
        let heap_rows = call_trace.rows("K_TRACE_HEAP_HSP");
        let expected_heap: Vec<_> = heap_rows
            .iter()
            .filter(|row| row.str(7) == redo_index.to_string())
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
            assert_eq!(hsp.hsp.score, row.get(3), "normalized HSP {index} score");
            assert_eq!(
                bit_score.to_bits(),
                row.bits(4),
                "normalized HSP {index} bit score"
            );
            assert_eq!(
                hsp.evalue.to_bits(),
                row.bits(5),
                "normalized HSP {index} E-value"
            );
            let original_score: i32 = reaped[index].get(10);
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
                row.get::<usize>(6),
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
        let stage_d = Folder::new("tlosan_stage_d");
        let trace = stage_d.trace(trace_path);
        let matrix_trace = stage_d.trace(matrix_path);
        let matrices = matrix_trace.rows("K_ADJUSTED");
        let rows: Vec<_> = trace
            .lines()
            .into_iter()
            .filter(|row| {
                [
                    "K_TRACE_ENTER",
                    "K_TRACE_QUERY",
                    "K_TRACE_SUBJECT",
                    "K_TRACE_RETURN",
                    "K_TRACE_EDIT",
                ]
                .contains(&row.name())
            })
            .collect();
        assert_eq!(rows.len() % 5, 0);
        assert_eq!(rows.len() / 5, matrices.len());
        for (event, block) in rows.chunks_exact(5).enumerate() {
            let [enter, query, subject, outcome, edit] = block else {
                unreachable!()
            };
            assert_eq!(
                (
                    enter.name(),
                    query.name(),
                    subject.name(),
                    outcome.name(),
                    edit.name()
                ),
                (
                    "K_TRACE_ENTER",
                    "K_TRACE_QUERY",
                    "K_TRACE_SUBJECT",
                    "K_TRACE_RETURN",
                    "K_TRACE_EDIT"
                )
            );
            assert_eq!(enter.get::<usize>(2), event);
            assert_eq!(query.get::<usize>(1), event);
            assert_eq!(subject.get::<usize>(1), event);
            assert_eq!(outcome.get::<usize>(2), event);
            assert_eq!(edit.get::<usize>(1), event);
            assert_eq!(enter.str(3), "41");
            assert_eq!(enter.str(11), "1");
            assert_eq!(enter.str(12), "32");
            assert_eq!(matrices[event].get::<usize>(1), event);
            let adjusted = AdjustedProteinMatrix {
                scores: matrices[event].matrix(),
            };
            let query_data = BlastCompoSequenceData::from_ncbistdaa(&decode(query.str(2)));
            let subject_data = BlastCompoSequenceData::from_ncbistdaa(&decode(subject.str(2)));
            assert_eq!(query_data.length, enter.get(6));
            assert_eq!(subject_data.length, enter.get(7));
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
                enter.get(4),
                enter.get(5),
                &query_data,
                &query_range,
                &subject_data,
                &subject_range,
                EMatrixAdjustRule::UserSpecifiedRelEntropy,
                Some(&adjusted),
                ScoringMatrix::Blosum62,
                enter.get(9),
                enter.get(10),
                enter.get(8),
                &mut scratch,
            )
            .unwrap()
            .unwrap();
            assert_eq!(outcome.str(3), "0", "{case}: event {event}");
            assert_eq!(observed.score, outcome.get(4), "{case}: event {event}");
            assert_eq!(
                observed.query_start,
                outcome.get(5),
                "{case}: event {event}"
            );
            assert_eq!(observed.query_end, outcome.get(6), "{case}: event {event}");
            assert_eq!(
                observed.match_start,
                outcome.get(7),
                "{case}: event {event}"
            );
            assert_eq!(observed.match_end, outcome.get(8), "{case}: event {event}");
            let Some(BlastCompoAlignmentContext::EditScript(ref script)) = observed.context else {
                panic!("TBLASTN redo returned no edit script");
            };
            assert_eq!(script.len(), edit.get::<usize>(2));
            assert_eq!(
                edit_ops(script),
                edit.fields()[3..],
                "{case}: event {event}"
            );
        }
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
// c++/src/algo/blast/core/blast_hits.c:3071-3115,3404-3417;
// c++/src/algo/blast/core/blast_hspstream.c:144-152,289-319;
// c++/src/algo/blast/core/blast_kappa.c:3391-3425
#[test]
fn multi_subject_stage_c_lists_enter_kappa_in_ncbi_stream_order() {
    use crate::algorithm::tblastn::kappa_heap::{CompoHeap, CompoHeapRecord};
    use crate::algorithm::tblastn::stage_d_results::{
        KappaHspPayload, KappaResultHitList, KappaResultList,
    };
    use std::collections::HashMap;

    let stage_c = Folder::stage_c("run_20260923");
    let query = stage_c.query();
    let subject_records = stage_c.fasta("subjects.fna");
    let subjects = slices(&subject_records);
    let total_nt_length: usize = subjects.iter().map(|subject| subject.len()).sum();
    assert_eq!(
        (query.len(), subjects.len(), total_nt_length),
        (120, 13, 4694)
    );
    let stage_d = Folder::new("tlosan_stage_d");
    let trace = stage_d.trace("run_20260924/run_20260923_default.trace");
    let kappa_trace = stage_d.trace("kappa_traceback_20260924/run_20260923_default.tsv");
    let rows = link_rows_by_oid(&trace, |event| event <= 22);
    let defaults = default_local_parameters(&[(query.len(), true)], total_nt_length, 120);
    let gapped = defaults.gapped;
    let gumbel = &defaults.gumbel;
    let parameters = &defaults.parameters;
    assert_eq!(parameters.cutoffs[0].word_cutoff, 18);
    assert_eq!(parameters.cutoffs[0].hit_cutoff, 18);
    assert_eq!(parameters.cutoffs[0].word_xdrop, 16);
    let mut retained = retained_lists(&query, &subjects, &defaults, &rows);
    assert_eq!(retained.len(), 11);
    retained.sort_by(|(oid_a, a), (oid_b, b)| {
        compare_preliminary_lists_for_kappa(*oid_a as i32, a, *oid_b as i32, b)
    });
    let expected_oids: Vec<usize> = kappa_trace
        .rows("K_TRACE_HEAP_WOULD")
        .iter()
        .map(|row| row.get(1))
        .collect();
    assert_eq!(
        retained.iter().map(|(oid, _)| *oid).collect::<Vec<_>>(),
        expected_oids
    );
    for (redo_index, (_, linked)) in retained.iter().enumerate() {
        assert_prelim_rows(&linked.hsps, &kappa_trace, redo_index);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2509-2511,3577-3733;
    // c++/src/algo/blast/composition_adjustment/compo_heap.c:251-276,329-400,443-468
    let mode_trace = stage_d.trace("kappa_mode2_20260924/run_20260923_default.tsv");
    let redo_rows = mode_trace.events("K_CALL", "redo_enter");
    let would_rows = kappa_trace.rows("K_TRACE_HEAP_WOULD");
    let heap_hsp_rows = kappa_trace.rows("K_TRACE_HEAP_HSP");
    assert_eq!(
        (redo_rows.len(), would_rows.len(), heap_hsp_rows.len()),
        (11, 11, 11)
    );
    let query_aa = to_ncbistdaa(&query);
    let query_infos = [compo_query_info(
        &query_aa,
        parameters.lengths[0].eff_searchsp as f64,
    )];
    let scaled = defaults.scaled();
    let post_link = defaults.post_link();
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let mut heap = CompoHeap::new(500, 0.002).unwrap();
    let mut postredo_by_oid = HashMap::new();
    let mut result = KappaResultHitList::new(500).unwrap();
    let result_trace = stage_d.trace("kappa_result_order_20260925/run_20260923_default.tsv");
    let result_in = result_trace.rows("K_TRACE_RESULT_UPDATE_IN");
    let result_out = result_trace.rows("K_TRACE_RESULT_UPDATE_OUT");
    let code = GeneticCode::try_from_id(1).unwrap();
    for (redo_index, (oid, preliminary)) in retained.iter().enumerate() {
        let redo = &redo_rows[redo_index];
        let call = kappa_trace.first(&format!("K_TRACE_ENTER\t{redo_index}"));
        let params = defaults.redo_params(&[true], query.len() as i32);
        assert_redo_params(&params, &call, redo, scaled.lambda);
        let preliminary_hsps: Vec<_> = preliminary.hsps.iter().map(|linked| linked.hsp).collect();
        let subject = subjects[*oid];
        let redone = redo_preliminary_match(
            &preliminary_hsps,
            0,
            &query_infos,
            subject,
            1,
            &params,
            scaled.lambda,
            ScoringMatrix::Blosum62,
            &mut scratch,
            &mut workspace,
            &mut None,
        )
        .unwrap();
        let align = redone.alignments_by_query[0].as_deref().unwrap();
        assert!(align.next.is_none(), "OID {oid} extra alignment");
        let expected_align = mode_trace.first(&format!("K_ALIGN\t{}\tredone", redo.str(1)));
        assert_alignment_row(align, &expected_align, &format!("OID {oid} redo"));
        let mut input = vec![(0, alignment_hsp(align))];
        input.sort_by(|a, b| score_compare(&a.1, &b.1));
        reap_contained_postredo_hsps(&mut input);
        let mut postredo = link_preliminary_hsps(
            &input,
            &[query.len() as i32],
            &parameters.lengths,
            subject.len() as i32,
            &[scaled],
            Some(gumbel),
            &post_link,
        )
        .unwrap();
        reap_by_evalue(&mut postredo, 10.0);
        assert_eq!(postredo.hsps.len(), 1);
        let would = &would_rows[redo_index];
        assert_eq!(*oid, would.get::<usize>(1));
        assert_eq!(postredo.best_evalue.to_bits(), would.bits(2));
        assert_eq!(postredo.hsps[0].hsp.score, would.get(3));
        let candidate = CompoHeapRecord {
            best_evalue: postredo.best_evalue,
            best_score: postredo.hsps[0].hsp.score,
            subject_index: *oid as i32,
        };
        assert_eq!(heap.len(), would.get::<usize>(4));
        assert_eq!(heap.capacity(), would.get::<usize>(6));
        assert_eq!(heap.worst_evalue().to_bits(), would.bits(8));
        assert_eq!(heap.would_insert(candidate), would.str(9) == "1");
        let bits =
            normalize_postredo_scores(&mut postredo, scaled.lambda, gapped.k.glibc_ln(), 32.0);
        let mut target = TargetTranslation::new(subject, &code);
        let identities = postredo_num_ident(align, &query_aa, &mut target).unwrap();
        let heap_hsp = &heap_hsp_rows[redo_index];
        assert_eq!(*oid, heap_hsp.get::<usize>(1));
        assert_eq!(postredo.hsps[0].hsp.score, heap_hsp.get(3));
        assert_eq!(bits[0].to_bits(), heap_hsp.bits(4));
        assert_eq!(postredo.hsps[0].evalue.to_bits(), heap_hsp.bits(5));
        assert_eq!(identities, heap_hsp.get::<usize>(6));
        assert_eq!(postredo.hsps[0].hsp.frame, heap_hsp.get(8));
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
    let pop_rows = kappa_trace.rows("K_TRACE_HEAP_POP");
    let mut result_index = 0;
    for row in pop_rows {
        let popped = heap.pop();
        if row.str(1) == "-1" {
            assert!(popped.is_none());
        } else {
            let popped = popped.unwrap();
            assert_eq!(popped.subject_index, row.get(1));
            assert_eq!(heap.len(), row.get::<usize>(2));
            assert_eq!(popped.best_evalue.to_bits(), row.bits(3));
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2494-2515;
            // core/blast_hits.c:3243-3297,3420-3437:
            let expected_in = &result_in[result_index];
            assert_eq!(popped.subject_index, expected_in.get(1));
            assert_eq!(result.lists().len(), expected_in.get::<usize>(2));
            assert_eq!(result.worst_evalue().to_bits(), expected_in.bits(4));
            assert_eq!(result.low_score(), expected_in.get(5));
            let (hsps, payloads) = postredo_by_oid.remove(&popped.subject_index).unwrap();
            assert_eq!(hsps.hsps[0].hsp.score, expected_in.get(8));
            let saved_hsp = heap_hsp_rows
                .iter()
                .find(|row| row.str(1) == expected_in.str(1))
                .unwrap();
            assert_eq!(payloads[0].bit_score.to_bits(), saved_hsp.bits(4));
            assert_eq!(payloads[0].num_ident, saved_hsp.get(6));
            result
                .update(KappaResultList {
                    oid: popped.subject_index,
                    hsps,
                    payloads,
                })
                .unwrap();
            let expected_out = &result_out[result_index];
            assert_eq!(result.lists().len(), expected_out.get::<usize>(3));
            assert_eq!(result.worst_evalue().to_bits(), expected_out.bits(4));
            assert_eq!(result.low_score(), expected_out.get(5));
            assert_eq!(
                result
                    .lists()
                    .iter()
                    .map(|list| list.oid)
                    .collect::<Vec<_>>(),
                expected_out.fields()[7..]
                    .iter()
                    .map(|value| value.parse::<i32>().unwrap())
                    .collect::<Vec<_>>()
            );
            result_index += 1;
        }
    }
    assert_eq!(result_index, result_in.len());
    let reverse_out = result_trace.first("K_TRACE_RESULT_REVERSE_OUT\t0");
    result.reverse_order();
    assert_eq!(
        result
            .lists()
            .iter()
            .map(|list| list.oid)
            .collect::<Vec<_>>(),
        reverse_out.fields()[3..]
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
