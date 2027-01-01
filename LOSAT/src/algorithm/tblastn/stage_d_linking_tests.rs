use super::*;
use crate::algorithm::tblastn::trace_tests::{
    assert_alignment_row, assert_linked_rows, assert_prelim_rows, assert_redo_params,
    assert_stage_d_link_list_matches_trace, compo_query_info, context_row,
    default_local_parameters, edit_ops, link_rows_by_oid, retained_lists, slices, to_ncbistdaa,
    Folder, Row,
};
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::stats::spouge::lookup_protein_gumbel_params;
use crate::stats::tables::{lookup_protein_params_gapped, lookup_protein_params_ungapped};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-905;
// c++/src/algo/blast/core/link_hsps.c:1774-1777:
// BLAST_LinkHsps is called for an allocated empty list and returns zero
// immediately without adding an HSP.
#[test]
fn empty_subject_list_enters_link_and_returns_empty() {
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        120,
    )
    .unwrap();
    let link = LocalLinkParameters {
        gap_decay_rate: 0.1,
        gap_size: 40,
        overlap_size: 9,
        longest_intron: 40,
        cutoff_small_gap: 25,
    };
    let result = link_preliminary_hsps(&[], &[], &[], 360, &[], Some(&gumbel), &link).unwrap();
    assert!(result.hsps.is_empty());
    assert_eq!(result.best_evalue.to_bits(), 0.0f64.to_bits());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1385-1404,3071-3115;
// c++/src/algo/blast/core/blast_hspstream.c:144-152,289-319
#[test]
fn preliminary_kappa_stream_comparator_uses_evalue_score_and_oid() {
    let list = |evalue: f64, score: i32| LinkedHspList {
        hsps: vec![LinkedHsp {
            context: 0,
            hsp: GappedHsp {
                frame: 1,
                score,
                q_start: 0,
                q_end: 1,
                q_gapped_start: 0,
                s_start: 0,
                s_end: 1,
                s_gapped_start: 0,
            },
            num: 1,
            evalue,
            source_index: 0,
        }],
        best_evalue: evalue,
    };
    assert_eq!(
        compare_preliminary_lists_for_kappa(0, &list(1e-90, 10), 1, &list(2e-90, 100)),
        Ordering::Less
    );
    assert_eq!(
        compare_preliminary_lists_for_kappa(0, &list(1e-90, 100), 1, &list(1e-90, 90)),
        Ordering::Less
    );
    assert_eq!(
        compare_preliminary_lists_for_kappa(2, &list(1e-90, 100), 1, &list(1e-90, 100)),
        Ordering::Less
    );
    assert_eq!(
        compare_preliminary_lists_for_kappa(0, &list(2e-181, 100), 1, &list(1e-181, 90)),
        Ordering::Less
    );
    let empty = LinkedHspList {
        hsps: Vec::new(),
        best_evalue: f64::MAX,
    };
    assert_eq!(
        compare_preliminary_lists_for_kappa(0, &empty, 1, &list(1e-90, 10)),
        Ordering::Greater
    );
    assert_eq!(
        compare_preliminary_lists_for_kappa(0, &empty, 1, &empty),
        Ordering::Equal
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1602-1810;
// c++/src/algo/blast/core/blast_engine.c:870-906:
// compare the complete ordered link output including num and exact E-value,
// with both a positive uneven-gap chain and a 21-HSP no-chain list.
#[test]
fn saved_code1_link_lists_match_ncbi_score_order_num_and_double_evalue() {
    let stage_d = Folder::new("tlosan_stage_d");
    for (path, subject_nt_length, query_contexts) in [
        (
            "run_20260924/multi_query_20260924_default.trace",
            6377,
            vec![(120, true), (70, true), (120, false)],
        ),
        (
            "uneven_gap_run_20260924/uneven_gap_20260924_default.trace",
            452,
            vec![(120, true)],
        ),
    ] {
        let trace = stage_d.trace(path);
        let before: Vec<_> = trace
            .rows("D_HSP\t0\tlink_before")
            .iter()
            .map(Row::d_hsp)
            .collect();
        let defaults = default_local_parameters(
            &query_contexts,
            subject_nt_length,
            (subject_nt_length / 3) as i32,
        );
        let query_lengths: Vec<_> = query_contexts
            .iter()
            .map(|&(length, _)| length as i32)
            .collect();
        let actual = defaults.link(&before, &query_lengths, subject_nt_length as i32);
        assert_stage_d_link_list_matches_trace(&actual, &trace, 0, path);
        if subject_nt_length == 6377 {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676: one of 21 preliminary HSPs has
            // E-value 50.221... > prelim_evalue 50 and is removed in place.
            let mut reaped = actual;
            reap_by_evalue(&mut reaped, defaults.parameters.prelim_evalue);
            assert_eq!(defaults.parameters.prelim_evalue, 50.0);
            assert_eq!(reaped.hsps.len(), 20);
            assert!(reaped.hsps.iter().all(|hsp| hsp.evalue <= 50.0));
        } else {
            assert_eq!(
                actual.hsps.iter().map(|hsp| hsp.num).collect::<Vec<_>>(),
                [2, 2]
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:411-414,439,676,2123-2129,3100-3109
// (SCALING_FACTOR and s_RescaleSearch, then BLAST_LinkHsps and Blast_HSPListReapByEvalue in s_HitlistEvaluateAndPurge)
// Pinned D trace contains the post-redo input and ordered output for
// query contexts 0 and 1. The unported redo itself is not invoked here.
#[test]
fn scaled_postredo_relink_and_reap_match_ncbi_trace() {
    let trace =
        Folder::new("tlosan_stage_d/run_20260924").trace("multi_query_20260924_default.trace");
    let defaults = default_local_parameters(&[(120, true), (70, true), (120, false)], 6_377, 2_125);
    let scaled = defaults.scaled();
    let query_lengths = [120, 70, 120];
    for (link_event, reap_event) in [(3, 5), (6, 8)] {
        let input: Vec<_> = trace
            .rows(&format!("D_HSP\t{link_event}\tlink_before"))
            .iter()
            .map(Row::d_hsp)
            .collect();
        let mut actual = link_preliminary_hsps(
            &input,
            &query_lengths,
            &defaults.parameters.lengths,
            6_377,
            &[scaled; 3],
            Some(&defaults.gumbel),
            &defaults.parameters.link.unwrap(),
        )
        .unwrap();
        assert_stage_d_link_list_matches_trace(&actual, &trace, link_event, "multi_query");
        let reap_before_best = actual.best_evalue.to_bits();
        reap_by_evalue(&mut actual, 10.0);
        let kept = trace.rows(&format!("D_HSP\t{reap_event}\treap_after"));
        assert_eq!(actual.hsps.len(), kept.len(), "reap event {reap_event}");
        assert_eq!(actual.best_evalue.to_bits(), reap_before_best);
        for (i, (observed, row)) in actual.hsps.iter().zip(kept).enumerate() {
            assert_eq!(
                context_row(&(observed.context, observed.hsp)),
                context_row(&row.d_hsp()),
                "reap event {reap_event} HSP {i}"
            );
            assert_eq!(
                observed.evalue.to_bits(),
                row.bits(13),
                "reap event {reap_event} HSP {i}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-906;
// c++/src/algo/blast/core/link_hsps.c:1765-1810;
// c++/src/algo/blast/core/blast_hspstream.c:144-152,289-319:
#[test]
fn natural_heap_replacement_fixture_matches_ncbi_preliminary_stream() {
    use crate::algorithm::blastp::gapalign::GapAlignScratch;
    use crate::algorithm::tblastn::kappa::{
        convert_distinct_alignments, normalize_postredo_scores, postredo_converted_stats,
        reap_contained_postredo_hsps, redo_preliminary_match,
    };
    use crate::algorithm::tblastn::kappa_heap::{
        compo_early_termination, CompoHeap, CompoHeapRecord,
    };
    use crate::algorithm::tblastn::search_gapped::TargetTranslation;
    use crate::algorithm::tblastn::stage_d_results::{
        KappaHspPayload, KappaResultHitList, KappaResultList,
    };
    use crate::core::composition_adjustment::adjust_scores::BlastCompositionWorkspace;
    use crate::utils::genetic_code::GeneticCode;
    use std::collections::{HashMap, HashSet};

    let folder = Folder::new("tlosan_stage_d/kappa_heap_rejection_20260925");
    let query = folder.query();
    let subject_records = folder.fasta("subjects.fna");
    let subjects = slices(&subject_records);
    let total_nt: usize = subjects.iter().map(|subject| subject.len()).sum();
    assert_eq!((query.len(), subjects.len(), total_nt), (120, 112, 40320));

    let trace = folder.trace("natural_c_d_early_20260925/calls.tsv");
    let params_trace = folder.text("natural_c_d_early_20260925/parameters.tsv");
    let early_trace = folder.trace("natural_c_d_early_20260925/early.tsv");
    let kappa_trace = folder.trace("result_order_20260925/ncbi.trace");
    let mode_trace = folder.trace("natural_mode2_20260925/mode2.tsv");
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:515-526;
    // c++/src/algo/blast/core/blast_hits.c:767-811:
    // The broad local-subject run retains natural gapped HSPs for numeric checks.
    let broad_report = folder.trace("report_payload_20260925/report_fields_all.tsv");
    let mut broad_by_oid: HashMap<usize, Vec<Row>> = HashMap::new();
    for row in broad_report.lines() {
        if let Some(id) = row.str(1).strip_prefix("weak_") {
            let oid = id.parse::<usize>().unwrap() - 7;
            broad_by_oid.entry(oid).or_default().push(row);
        }
    }
    let prelim_events: HashSet<usize> = trace
        .rows("D_CALL")
        .iter()
        .filter(|row| row.str(2) == "link")
        .take(subjects.len())
        .map(|row| row.get(1))
        .collect();
    assert_eq!(prelim_events.len(), 112);
    let by_oid = link_rows_by_oid(&trace, |event| prelim_events.contains(&event));
    let defaults = default_local_parameters(&[(query.len(), true)], total_nt, 120);
    let gapped = defaults.gapped;
    let gumbel = &defaults.gumbel;
    let parameters = &defaults.parameters;
    assert!(params_trace.contains("D_PARAM_CONTEXT\t0\t25\t25\n"));
    assert_eq!(
        (
            parameters.cutoffs[0].word_cutoff,
            parameters.cutoffs[0].hit_cutoff
        ),
        (25, 25)
    );
    let mut retained = retained_lists(&query, &subjects, &defaults, &by_oid);
    retained.sort_by(|(oid_a, a), (oid_b, b)| {
        compare_preliminary_lists_for_kappa(*oid_a as i32, a, *oid_b as i32, b)
    });
    let expected_stream = early_trace.rows("K_EARLY_STREAM\t0");
    assert_eq!(retained.len(), 27);
    assert_eq!(retained.len(), expected_stream.len());
    for ((oid, linked), row) in retained.iter().zip(expected_stream) {
        assert_eq!(*oid, row.get::<usize>(2));
        assert_eq!(linked.hsps.len(), row.get::<usize>(5));
        assert_eq!(
            linked.best_evalue.to_bits(),
            row.bits(4),
            "OID {oid} stream best E-value"
        );
    }
    let early_decisions = early_trace.rows("K_EARLY_EVAL");
    assert_eq!(early_decisions.len(), retained.len());
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3383-3427,
    // 3525-3535; composition_adjustment/redo_alignment.c:64,1560-1580;
    // composition_adjustment/compo_heap.c:252-275,330-391,405-410:
    // When `BlastCompo_EarlyTermination` triggers on a local match's best E-value
    // against the redone matches, frees that HSP list (`Blast_HSPListFree`) and continues.
    let would_rows = kappa_trace.rows("K_TRACE_HEAP_WOULD");
    let insert_rows = kappa_trace.rows("K_TRACE_HEAP_INSERT");
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3683-3705;
    let postredo_calls: Vec<_> = trace
        .rows("D_CALL")
        .into_iter()
        .filter(|row| row.get::<usize>(1) >= 142)
        .collect();
    assert_eq!(
        postredo_calls[0].fields().join("\t"),
        "D_CALL\t142\tredo\t41\t1\t1\t1\t1"
    );
    let mut postredo_events = Vec::new();
    for triple in postredo_calls[1..].chunks_exact(3) {
        let first = &triple[0];
        assert_eq!((first.str(2), first.str(9)), ("link", "0"));
        assert_eq!(triple[1].str(2), "evalue");
        assert_eq!(triple[2].str(2), "reap");
        postredo_events.push((first.get::<usize>(1), triple[2].get::<usize>(1)));
    }
    assert_eq!(postredo_calls[1..].len(), 33);
    assert_eq!(postredo_events.len(), 11);
    let trace_hsps = |event: usize, stage: &str| trace.rows(&format!("D_HSP\t{event}\t{stage}"));
    let heap_hsp_rows = kappa_trace.rows("K_TRACE_HEAP_HSP");
    let redo_rows = mode_trace.events("K_CALL", "redo_enter");
    assert_eq!((redo_rows.len(), heap_hsp_rows.len()), (11, 11));
    let query_aa = to_ncbistdaa(&query);
    let query_infos = [compo_query_info(
        &query_aa,
        parameters.lengths[0].eff_searchsp as f64,
    )];
    let scaled = defaults.scaled();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
    // s_GetAlignParams reads the scaled score block, initial hit cutoffs,
    // extension options and ideal matrix before subject redo calls.
    let redo_params = defaults.redo_params(&[true], query.len() as i32);
    assert_eq!(
        redo_params.matrix_info.ungapped_lambda.to_bits(),
        0.0099251861761165822_f64.to_bits()
    );
    let post_link = defaults.post_link();
    let code = GeneticCode::try_from_id(1).unwrap();
    let mut scratch = GapAlignScratch::new();
    let mut workspace = BlastCompositionWorkspace::new_blosum62();
    let mut heap = CompoHeap::new(2, 0.002).unwrap();
    let mut postredo_by_oid = HashMap::new();
    let mut redo_index = 0;
    let mut edit_index = 0;
    let edit_rows = kappa_trace.rows("K_TRACE_EDIT");
    assert_eq!(edit_rows.len(), 12);
    let return_rows = kappa_trace.rows("K_TRACE_RETURN");
    assert_eq!(return_rows.len(), edit_rows.len());
    let mut insert_index = 0;
    let mut heap_hsp_index = 0;
    for ((oid, linked), row) in retained.iter().zip(early_decisions) {
        assert_eq!(
            linked.best_evalue.to_bits(),
            row.bits(2),
            "OID {oid} early-termination input"
        );
        assert_eq!(heap.len(), row.get::<usize>(3), "OID {oid} heap count");
        assert_eq!(
            heap.worst_evalue().to_bits(),
            row.bits(5),
            "OID {oid} heap worst E-value"
        );
        let terminated = compo_early_termination(linked.best_evalue, std::slice::from_ref(&heap));
        assert_eq!(terminated, row.str(7) == "1", "OID {oid} early decision");
        if terminated {
            continue;
        }
        let would = &would_rows[redo_index];
        assert_eq!(*oid, would.get::<usize>(1));
        assert_prelim_rows(&linked.hsps, &kappa_trace, redo_index);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3736:
        let redo = &redo_rows[redo_index];
        let call = kappa_trace.first(&format!("K_TRACE_ENTER\t{redo_index}"));
        assert_redo_params(&redo_params, &call, redo, scaled.lambda);
        assert_eq!(redo_params.score_divisor.to_bits(), call.bits(12));
        let preliminary_hsps: Vec<_> = linked.hsps.iter().map(|hsp| hsp.hsp).collect();
        let subject = subjects[*oid];
        let mut redone = redo_preliminary_match(
            &preliminary_hsps,
            0,
            &query_infos,
            subject,
            1,
            &redo_params,
            scaled.lambda,
            ScoringMatrix::Blosum62,
            &mut scratch,
            &mut workspace,
            &mut None,
        )
        .unwrap();
        let mut alignments = Vec::new();
        let mut current = redone.alignments_by_query[0].as_deref();
        while let Some(alignment) = current {
            alignments.push(alignment);
            current = alignment.next.as_deref();
        }
        let expected_alignments = mode_trace.rows(&format!("K_ALIGN\t{}\tredone", redo.str(1)));
        assert_eq!(
            alignments.len(),
            expected_alignments.len(),
            "OID {oid} redo count"
        );
        let alignment_count = alignments.len();
        for (alignment, row) in alignments.iter().zip(expected_alignments) {
            assert_alignment_row(alignment, &row, &format!("OID {oid} redo"));
            assert_eq!(alignment.query_index, row.get(7));
        }
        drop(alignments);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-358:
        let converted = convert_distinct_alignments(&mut redone.alignments_by_query[0]).unwrap();
        assert_eq!(
            converted.len(),
            alignment_count,
            "OID {oid} conversion count"
        );
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-358:
        // Every editScript moves into its own new_hsp before HSP score sorting.
        // Compare (score, endpoints, script) in sorted record order against
        // the saved per-redo K_TRACE_RETURN and K_TRACE_EDIT pair.
        let mut actual_edits: Vec<_> = converted
            .iter()
            .map(|value| {
                (
                    value.hsp.score,
                    value.hsp.q_start,
                    value.hsp.q_end,
                    value.hsp.s_start,
                    value.hsp.s_end,
                    edit_ops(&value.edit_script).join("\t"),
                )
            })
            .collect();
        let mut expected_edits: Vec<_> = return_rows
            .iter()
            .filter(|row| row.get::<usize>(1) == redo_index)
            .map(|row| {
                let script_index: usize = row.get(2);
                (
                    row.get::<i32>(4),
                    row.get::<i32>(5),
                    row.get::<i32>(6),
                    row.get::<i32>(7),
                    row.get::<i32>(8),
                    edit_rows[script_index].fields()[3..].join("\t"),
                )
            })
            .collect();
        assert_eq!(actual_edits.len(), expected_edits.len());
        actual_edits.sort();
        expected_edits.sort();
        assert_eq!(
            actual_edits, expected_edits,
            "OID {oid} edit script paired with score and endpoints"
        );
        edit_index += converted.len();
        let mut input: Vec<_> = converted
            .iter()
            .map(|value| (value.context, value.hsp))
            .collect();
        let survivor_indices = reap_contained_postredo_hsps(&mut input);
        let mut owned: Vec<_> = converted.into_iter().map(Some).collect();
        let retained_converted: Vec<_> = survivor_indices
            .into_iter()
            .map(|index| owned[index].take().unwrap())
            .collect();
        let (link_event, reap_event) = postredo_events[redo_index];
        let list = trace.first(&format!("D_LIST\t{link_event}\tlink_before"));
        assert_eq!(*oid, list.get::<usize>(3), "OID {oid} postredo link order");
        let before_redo_link = trace_hsps(link_event, "link_before");
        assert_eq!(
            input.len(),
            before_redo_link.len(),
            "OID {oid} containment count"
        );
        for (input, row) in input.iter().zip(&before_redo_link) {
            assert_eq!(context_row(input), context_row(&row.d_hsp()));
        }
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
        let linked_redo = trace_hsps(link_event, "link_after");
        assert_linked_rows(&postredo.hsps, &linked_redo, &format!("OID {oid} relink"));
        reap_by_evalue(&mut postredo, 10.0);
        let reaped_redo = trace_hsps(reap_event, "reap_after");
        assert_linked_rows(
            &postredo.hsps,
            &reaped_redo,
            &format!("OID {oid} postredo reap"),
        );
        assert_eq!(
            postredo.best_evalue.to_bits(),
            would.bits(2),
            "OID {oid} postredo E-value"
        );
        let candidate = CompoHeapRecord {
            subject_index: *oid as i32,
            best_evalue: postredo.best_evalue,
            best_score: postredo.hsps[0].hsp.score,
        };
        assert_eq!(candidate.best_score, would.get(3));
        let bits =
            normalize_postredo_scores(&mut postredo, scaled.lambda, gapped.k.glibc_ln(), 32.0);
        let mut target = TargetTranslation::new(subject, &code);
        let stats: Vec<_> = postredo
            .hsps
            .iter()
            .map(|hsp| {
                postredo_converted_stats(
                    &retained_converted[hsp.source_index],
                    &query_aa,
                    &mut target,
                )
                .unwrap()
            })
            .collect();
        let identities: Vec<_> = stats.iter().map(|value| value.0).collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:305-358,3687-3713:
        let mut owned: Vec<_> = retained_converted.into_iter().map(Some).collect();
        let report_payloads: Vec<_> = postredo
            .hsps
            .iter()
            .enumerate()
            .map(|(index, hsp)| {
                let converted = owned[hsp.source_index].take().unwrap();
                KappaHspPayload {
                    bit_score: bits[index],
                    num_ident: i32::try_from(identities[index]).unwrap(),
                    num_positives: stats[index].1,
                    report_num_ident: identities[index],
                    report_mismatches: i64::try_from(stats[index].3).unwrap(),
                    align_length: stats[index].2,
                    mismatches: stats[index].3,
                    gap_opens: stats[index].4,
                    gap_letters: stats[index].5,
                    edit_script: converted.edit_script,
                    matrix_adjust_rule: converted.matrix_adjust_rule,
                    query_left_out: 0,
                    nullb: None,
                }
            })
            .collect();
        assert_eq!(heap.would_insert(candidate), would.str(9) == "1");
        if would.str(9) == "1" {
            let insert = &insert_rows[insert_index];
            assert_eq!(*oid, insert.get::<usize>(1));
            assert_eq!(candidate.best_evalue.to_bits(), insert.bits(2));
            assert_eq!(candidate.best_score, insert.get(3));
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:515-526,3687-3713:
            // The wider output has the same natural top-subject alignments,
            // including the two-HSP OID 5 and gapped OIDs 9, 7, 2 and 1.
            let broad_rows = broad_by_oid.get(oid).unwrap();
            assert_eq!(
                broad_rows.len(),
                report_payloads.len(),
                "OID {oid} broad HSP count"
            );
            for ((hsp, payload), fields) in
                postredo.hsps.iter().zip(&report_payloads).zip(broad_rows)
            {
                assert_eq!(hsp.hsp.score, fields.get(2), "OID {oid} broad score");
                assert_eq!(payload.num_ident, fields.get(3), "OID {oid} broad identity");
                assert_eq!(payload.num_positives, fields.get(4), "OID {oid} positives");
                assert_eq!(payload.align_length, fields.get(5), "OID {oid} length");
                assert_eq!(payload.mismatches, fields.get(6), "OID {oid} mismatch");
                assert_eq!(payload.gap_letters, fields.get(7), "OID {oid} gaps");
                assert_eq!(payload.gap_opens, fields.get(8), "OID {oid} gap opens");
                assert_eq!(hsp.hsp.frame, fields.get(13), "OID {oid} frame");
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1348-1383:
                // Negative frames use subject_length - 3*end + frame + 1
                // for from, and subject_length - 3*offset + frame for to.
                let frame = i32::from(hsp.hsp.frame);
                let length = subject.len() as i32;
                let (subject_start, subject_end) = if frame > 0 {
                    (3 * hsp.hsp.s_start + frame, 3 * hsp.hsp.s_end + frame - 1)
                } else {
                    (
                        length - 3 * hsp.hsp.s_start + frame + 1,
                        length - 3 * hsp.hsp.s_end + frame + 2,
                    )
                };
                assert_eq!(hsp.hsp.q_start + 1, fields.get(9), "OID {oid} query start");
                assert_eq!(hsp.hsp.q_end, fields.get(10), "OID {oid} query end");
                assert_eq!(subject_start, fields.get(11), "OID {oid} subject start");
                assert_eq!(subject_end, fields.get(12), "OID {oid} subject end");
            }
            let expected_hsps: Vec<_> = heap_hsp_rows[heap_hsp_index..]
                .iter()
                .take_while(|row| row.str(1) == would.str(1))
                .collect();
            assert_eq!(
                postredo.hsps.len(),
                expected_hsps.len(),
                "OID {oid} heap HSP count"
            );
            for (index, (hsp, row)) in postredo.hsps.iter().zip(expected_hsps.iter()).enumerate() {
                assert_eq!(hsp.hsp.score, row.get(3), "OID {oid} raw score");
                assert_eq!(bits[index].to_bits(), row.bits(4), "OID {oid} bit score");
                assert_eq!(hsp.evalue.to_bits(), row.bits(5), "OID {oid} E-value");
                assert_eq!(
                    identities[index],
                    row.get::<usize>(6),
                    "OID {oid} identities"
                );
                assert_eq!(hsp.hsp.frame, row.get(8));
                assert_eq!(
                    (
                        hsp.hsp.q_start,
                        hsp.hsp.q_end,
                        hsp.hsp.s_start,
                        hsp.hsp.s_end
                    ),
                    (row.get(9), row.get(10), row.get(11), row.get(12))
                );
                assert_eq!(hsp.num, row.get(13));
            }
            heap_hsp_index += expected_hsps.len();
            assert!(heap.insert(candidate).is_none());
            postredo_by_oid.insert(*oid as i32, (postredo, report_payloads));
            insert_index += 1;
        }
        redo_index += 1;
    }
    assert_eq!((redo_index, insert_index, heap.len()), (11, 10, 10));
    assert_eq!(heap_hsp_index, heap_hsp_rows.len());
    assert_eq!(edit_index, edit_rows.len());

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2494-2515;
    // c++/src/algo/blast/core/blast_hits.c:3243-3297,3420-3437:
    let result_in = kappa_trace.rows("K_TRACE_RESULT_UPDATE_IN");
    let result_out = kappa_trace.rows("K_TRACE_RESULT_UPDATE_OUT");
    let mut payloads: Vec<Vec<Row>> = Vec::new();
    for row in kappa_trace.lines() {
        if row.name() == "K_TRACE_RESULT_UPDATE_OUT" {
            payloads.push(Vec::new());
        } else if row.name() == "K_TRACE_RESULT_HSP" {
            payloads.last_mut().unwrap().push(row);
        }
    }
    let mut result = KappaResultHitList::new(2).unwrap();
    for (index, (incoming, expected)) in result_in.iter().zip(&result_out).enumerate() {
        let popped = heap.pop().unwrap();
        assert_eq!(popped.subject_index, incoming.get(1));
        assert_eq!(result.lists().len(), incoming.get::<usize>(2));
        assert_eq!(result.worst_evalue().to_bits(), incoming.bits(4));
        assert_eq!(result.low_score(), incoming.get(5));
        let (hsps, report_payloads) = postredo_by_oid.remove(&popped.subject_index).unwrap();
        assert_eq!(hsps.best_evalue.to_bits(), incoming.bits(7));
        assert_eq!(hsps.hsps[0].hsp.score, incoming.get(8));
        result
            .update(KappaResultList {
                oid: popped.subject_index,
                hsps,
                payloads: report_payloads,
            })
            .unwrap();
        assert_eq!(result.lists().len(), expected.get::<usize>(3));
        assert_eq!(result.worst_evalue().to_bits(), expected.bits(4));
        assert_eq!(result.low_score(), expected.get(5));
        assert_eq!(result.heapified(), expected.str(6) == "1");
        assert_eq!(
            result
                .lists()
                .iter()
                .map(|list| list.oid)
                .collect::<Vec<_>>(),
            expected.fields()[7..]
                .iter()
                .map(|value| value.parse::<i32>().unwrap())
                .collect::<Vec<_>>()
        );
        let actual_payload: Vec<_> = result
            .lists()
            .iter()
            .enumerate()
            .flat_map(|(list_index, list)| {
                list.hsps
                    .hsps
                    .iter()
                    .enumerate()
                    .map(move |(hsp_index, hsp)| (list_index, list.oid, hsp_index, hsp))
            })
            .collect();
        assert_eq!(actual_payload.len(), payloads[index].len());
        for ((list_index, oid, hsp_index, hsp), row) in actual_payload.iter().zip(&payloads[index])
        {
            assert_eq!(
                (*list_index, *oid, *hsp_index),
                (row.get(1), row.get(2), row.get(3))
            );
            assert_eq!(hsp.hsp.score, row.get(4));
            assert_eq!(hsp.evalue.to_bits(), row.bits(5));
            assert_eq!(
                (
                    hsp.hsp.q_start,
                    hsp.hsp.q_end,
                    hsp.hsp.s_start,
                    hsp.hsp.s_end
                ),
                (row.get(6), row.get(7), row.get(8), row.get(9))
            );
            assert_eq!(hsp.hsp.frame, row.get(10));
            assert_eq!(hsp.num, row.get(11));
            let report = &result.lists()[*list_index].payloads[*hsp_index];
            let heap_row = heap_hsp_rows
                .iter()
                .find(|saved| {
                    saved.str(1) == oid.to_string() && saved.str(2) == hsp_index.to_string()
                })
                .unwrap();
            assert_eq!(report.bit_score.to_bits(), heap_row.bits(4));
            assert_eq!(report.num_ident, heap_row.get(6));
            assert!(!report.edit_script.is_empty());
        }
    }
    assert_eq!(result_in.len(), 10);
    assert!(heap.pop().is_none());
    assert!(postredo_by_oid.is_empty());
    result.reverse_order();
    let reverse = kappa_trace.first("K_TRACE_RESULT_REVERSE_OUT\t0");
    assert_eq!(
        result
            .lists()
            .iter()
            .map(|list| list.oid)
            .collect::<Vec<_>>(),
        reverse.fields()[3..]
            .iter()
            .map(|value| value.parse::<i32>().unwrap())
            .collect::<Vec<_>>()
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:526-529;
    // c++/src/algo/blast/core/blast_hits.c:745-836,965-991:
    let report_trace = folder.trace("report_payload_20260925/report_fields.tsv");
    let report_rows = report_trace.lines();
    assert_eq!(result.lists().len(), report_rows.len());
    for (list, fields) in result.lists().iter().zip(report_rows) {
        let expected_id = match list.oid {
            10 => "weak_17",
            11 => "weak_18",
            _ => unreachable!(),
        };
        assert_eq!(fields.str(1), expected_id);
        let hsp = &list.hsps.hsps[0];
        let payload = &list.payloads[0];
        assert_eq!(hsp.hsp.score, fields.get(2));
        assert_eq!(payload.num_ident, fields.get(3));
        assert_eq!(payload.num_positives, fields.get(4));
        assert_eq!(payload.align_length, fields.get(5));
        assert_eq!(payload.mismatches, fields.get(6));
        assert_eq!(payload.gap_letters, fields.get(7));
        assert_eq!(payload.gap_opens, fields.get(8));
    }
    let edits = kappa_trace.rows("K_TRACE_EDIT");
    assert_eq!(edits.len(), 12);
    for list in result.lists() {
        let edit_index = match list.oid {
            11 => 0,
            10 => 1,
            _ => unreachable!(),
        };
        let script = &list.payloads[0].edit_script;
        let expected = format!(
            "K_TRACE_EDIT\t{edit_index}\t{}\t{}",
            script.len(),
            edit_ops(script).join("\t")
        );
        assert_eq!(expected, edits[edit_index].fields().join("\t"));
    }
}

// TBLASTN's even-gap linking (`link_even_gap_translated`) passes each HSP's subject frame and
// its context's values to `core::link_hsps::even_gap_link_hsps` (whose tests check the
// linking itself): two HSPs in order on both sequences link on subject frames of one sign and
// stay apart on frames of opposite signs; the list comes back sorted by score with the
// contexts and the input positions of its HSPs.
#[test]
fn even_gap_translated_linking_keeps_each_hsps_frame_and_context() {
    use crate::core::link_hsps::{EvenGapLinkParams, LinkCutoffs};
    let params = EvenGapLinkParams::ungapped_translated_subject(LinkCutoffs {
        cutoff_small_gap: 0,
        cutoff_big_gap: 1,
        gap_prob: 0.0,
    });
    let kbp = [lookup_protein_params_ungapped(ScoringMatrix::Blosum62)];
    let lengths = [LocalContextLength {
        length_adjustment: 40,
        eff_searchsp: 260 * 960,
        subject_stat_length: 960,
    }];
    let hsp = |frame, (q_start, q_end), (s_start, s_end), score| GappedHsp {
        frame,
        score,
        q_start,
        q_end,
        q_gapped_start: q_start,
        s_start,
        s_end,
        s_gapped_start: s_start,
    };
    let pair = |f1: i8, f2: i8| {
        [
            (0, hsp(f1, (200, 260), (500, 560), 60)),
            (0, hsp(f2, (10, 60), (20, 70), 80)),
        ]
    };
    let link = |input: &[(usize, GappedHsp)]| {
        link_even_gap_translated(input, &[300], &lengths, 3000, &kbp, &params).unwrap()
    };
    let same = link(&pair(1, 3));
    assert_eq!(
        same.hsps
            .iter()
            .map(|l| (l.context, l.hsp.score, l.num, l.source_index))
            .collect::<Vec<_>>(),
        [(0, 80, 2, 1), (0, 60, 2, 0)]
    );
    assert_eq!(same.hsps[0].hsp.frame, 3);
    assert_eq!(same.best_evalue, same.hsps[0].evalue);
    let apart = link(&pair(-1, 3));
    assert!(apart.hsps.iter().all(|l| l.num == 1), "{:?}", apart.hsps);
    // NCBI's empty list returns at once (link_hsps.c:1774-1777).
    let empty = link(&[]);
    assert!(empty.hsps.is_empty());
    assert_eq!(empty.best_evalue.to_bits(), 0.0f64.to_bits());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1886-1893
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:4157-4171
// Without a Gumbel block (`-searchsp` or `OLD_FSC`), an invalid Karlin block (e.g. from
// `tblastn -in_pssm` with negative gapped Lambda, K, or H) returns -1.0 from
// `BLAST_KarlinStoE_simple`, divided by `gap_decay_divisor(gap_decay_rate, 1)`.
#[test]
fn uneven_gap_link_negative_karlin_block_matches_ncbi_guard() {
    let base = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let lengths = [LocalContextLength {
        length_adjustment: 0,
        eff_searchsp: 10_000,
        subject_stat_length: 30,
    }];
    let link = LocalLinkParameters {
        gap_decay_rate: 0.5,
        gap_size: 40,
        overlap_size: 9,
        longest_intron: 40,
        cutoff_small_gap: 0,
    };
    let hsp = GappedHsp {
        frame: 1,
        score: 49,
        q_start: 0,
        q_end: 6,
        q_gapped_start: 0,
        s_start: 0,
        s_end: 6,
        s_gapped_start: 0,
    };
    let expected = -1.0 / gap_decay_divisor(link.gap_decay_rate, 1);
    for invalid in [
        KarlinParams {
            lambda: -base.lambda,
            ..base
        },
        KarlinParams { k: -base.k, ..base },
        KarlinParams { h: -base.h, ..base },
    ] {
        let linked =
            link_preliminary_hsps(&[(0, hsp)], &[30], &lengths, 18, &[invalid], None, &link)
                .unwrap();
        assert_eq!(linked.hsps.len(), 1);
        assert_eq!(linked.hsps[0].evalue.to_bits(), expected.to_bits());
        assert_eq!(linked.best_evalue.to_bits(), expected.to_bits());
    }
}

// Line RG item X-evalue-nan: NCBI's reaping drops an HSP whose e-value is above the limit, so an
// HSP of NaN e-value stays, and a limit of NaN (`-evalue -nan`, which NCBI's option check lets pass)
// keeps every HSP (LOSAT kept only the HSPs of NaN e-value there).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1976-2003
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-670
#[test]
fn the_reaping_keeps_what_ncbi_s_greater_than_test_keeps() {
    let hsp = |evalue: f64, source_index: usize| LinkedHsp {
        context: 0,
        hsp: GappedHsp {
            frame: 1,
            score: 30,
            q_start: 0,
            q_end: 1,
            q_gapped_start: 0,
            s_start: 0,
            s_end: 1,
            s_gapped_start: 0,
        },
        num: 1,
        evalue,
        source_index,
    };
    let evalues = [1e-30, 0.5, 10.0, 11.0, f64::NAN, f64::INFINITY];
    let kept = |limit: f64| {
        let mut list = LinkedHspList {
            hsps: evalues
                .iter()
                .enumerate()
                .map(|(i, &e)| hsp(e, i))
                .collect(),
            best_evalue: 1e-30,
        };
        reap_by_evalue(&mut list, limit);
        list.hsps.iter().map(|h| h.source_index).collect::<Vec<_>>()
    };
    assert_eq!(kept(10.0), [0, 1, 2, 4]);
    assert_eq!(kept(f64::NAN), [0, 1, 2, 3, 4, 5]);
    assert_eq!(kept(-f64::NAN), [0, 1, 2, 3, 4, 5]);
    assert_eq!(kept(f64::INFINITY), [0, 1, 2, 3, 4, 5]);
    assert_eq!(kept(1e-40), [4]);
}
