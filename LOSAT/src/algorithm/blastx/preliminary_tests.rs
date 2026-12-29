use super::*;
use crate::algorithm::blastn::interval_tree::IndexMethod;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:212-226
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:819-834
#[test]
fn containment_groups_three_frames_by_query_strand() {
    let (_, batch, _) = super::super::stage_c_tests::fixture("S06_seed.fna");
    let h = PreliminaryHsp {
        context: 0,
        frame: 1,
        score: 100,
        q_start: 0,
        q_end: 70,
        q_gapped_start: 2,
        s_start: 0,
        s_end: 70,
        s_gapped_start: 2,
    };
    let mut tree = BlastIntervalTree::new(0, 600, 0, 100);
    let node = tree_hsp(&h, &batch);
    tree.add_hsp(
        node,
        node.query_context_offset,
        IndexMethod::QueryAndSubject,
    );
    for c in 0..6 {
        let mut candidate = h.clone();
        candidate.context = c;
        candidate.frame = batch.contexts[c].frame;
        candidate.score = 90;
        candidate.q_start = 5;
        candidate.q_end = 60;
        candidate.s_start = 5;
        candidate.s_end = 60;
        let node = tree_hsp(&candidate, &batch);
        assert_eq!(
            tree.contains_hsp(&node, node.query_context_offset, 0),
            c < 3
        );
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1330-1358
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1687-1706
#[test]
fn capped_save_heap_ties_preserve_ncbi_comparator() {
    let h = |score, s_start| PreliminaryHsp {
        context: 0,
        frame: 1,
        score,
        q_start: 0,
        q_end: 5,
        q_gapped_start: 1,
        s_start,
        s_end: s_start + 5,
        s_gapped_start: s_start + 1,
    };
    let mut hits = Vec::new();
    let mut heap = false;
    for x in [h(30, 5), h(20, 0), h(30, 1), h(10, 0)] {
        save_hsp(&mut hits, x, 2, &mut heap);
    }
    sort_by_score(&mut hits);
    assert_eq!(hits, vec![h(30, 1), h(30, 5)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3405-3437 (cited at
// `gapped_start_negative`)
/// The gapped start of a one-hit HSP of negative length: `q_start + 5` for a window inside both
/// sequences that sums above 0, `q_start` for one that sums to 0 or less or holds a sequence's
/// NULLB, whatever follows it, and so also for a window that reads past NCBI's buffers, whose
/// letters past the sequence read as the sentinel (PD-LOSAT-NCBI-DEFECTS exception 3).
#[test]
fn a_one_hit_gapped_start_of_negative_length_scores_its_first_window() {
    use crate::utils::matrix::aa_char_to_ncbistdaa;
    let start = |query: &[u8], subject: &[u8], q_start: usize, s_start: usize| {
        gapped_start_negative(query, subject, q_start, s_start, ScoringMatrix::Blosum62)
    };
    let code =
        |letters: &[u8]| -> Vec<u8> { letters.iter().map(|&l| aa_char_to_ncbistdaa(l)).collect() };
    // BLOSUM62: W/W 11, W/G -2.
    let query = code(b"MKWWWWWWWWWWWK");
    let subject = code(b"WWWWWWWWWWWWW");
    assert_eq!(start(&query, &subject, 2, 0), 2 + 5);
    // The subject ends one letter before the window's end: its NULLB is in the window.
    assert_eq!(start(&query, &subject[..10], 2, 0), 2);
    // The window passes the query's end (its context's NULLB).
    assert_eq!(start(&query, &subject, 4, 0), 4);
    // Inside both, sums of -22, -9 (one W/W) and 4 (two).
    assert_eq!(start(&query, &code(b"GGGGGGGGGGGG"), 2, 0), 2);
    assert_eq!(start(&query, &code(b"WGGGGGGGGGGG"), 2, 0), 2);
    assert_eq!(start(&query, &code(b"WWGGGGGGGGGG"), 2, 0), 2 + 5);
    // From s_start on the subject side.
    assert_eq!(start(&query, &code(b"GGWWGGGGGGGGGG"), 2, 2), 2 + 5);
    // Windows whose letters lie past NCBI's buffers (the query batch's last context near its
    // end, a `-subject` protein near its end, every matrix): the letters past the sequence read
    // as NULLBs, as the first one past it does, and the start is the HSP's.
    for matrix in ScoringMatrix::ALL {
        let wide = code(b"WWWWWWWWWWWWWWWWWWWW");
        for (q_start, s_start) in [(19, 0), (0, 19), (13, 9), (19, 19)] {
            assert_eq!(
                gapped_start_negative(&wide, &wide, q_start, s_start, matrix),
                q_start,
                "{matrix:?} {q_start} {s_start}"
            );
        }
        assert_eq!(gapped_start_negative(&wide, &wide, 9, 9, matrix), 9 + 5);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3860-3953 (cited at
// `gapped_observed_with`) and c++/src/algo/blast/core/blast_traceback.c:367-407
/// `LOSAT_X_BXGAPKEEP`: the gapped stage (BLOSUM62's function and the other matrices') and the
/// ordinary traceback give on one kept `XGapped` what they give on a new one, for subjects of mixed
/// lengths (long after short and short after long) and three query batches in turn, one with
/// extensions of up to 1,400 residues, for which the DP rows move with the band, also after a
/// subject that ended early (`None`: an HSP the tree cannot take), and observe the same HSPs.
#[test]
fn a_kept_scratch_gives_what_a_new_one_gives() {
    use super::super::{
        input::parse_fasta, parameters::score_block, query_setup::prepare_queries, seed,
        stage_c_tests, traceback::ordinary_traceback_observed,
    };
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut below = move |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let mut fasta = |letters: usize| {
        let mut fasta = b">q\n".to_vec();
        fasta.extend((0..letters).map(|_| b"ACGT"[below(4)]));
        fasta.push(b'\n');
        fasta
    };
    let queries = [1_500, 4_500].map(&mut fasta);
    let options = stage_c_tests::options();
    let [short, long] =
        queries.map(|fasta| prepare_queries(&parse_fasta(&fasta, false, false).unwrap(), &options));
    let batches = [
        short.unwrap(),
        stage_c_tests::fixture("S06_seed.fna").1,
        long.unwrap(),
    ]
    .map(|batch| {
        let mut parameters = score_block(&batch);
        parameters.iter_mut().for_each(|p| p.hit_cutoff = 25);
        (batch, parameters)
    });
    let blosum45 = seed::MatrixBx::of(ScoringMatrix::Blosum45);
    let (mut kept, mut kept_of, mut kept_traceback) = (None, None, None);
    let (mut found, mut refused, mut traced) = (0, 0, 0);
    for round in 0..300 {
        let long = round % 10 == 9;
        let (batch, parameters) = &batches[match round % 10 {
            4 => 1,
            9 => 2,
            _ => 0,
        }];
        // Random residues with mutated pieces of the query's frames in them, one initial HSP or
        // more on each piece.
        let length = match long {
            true => 2_000,
            false => [60, 9_000, 200, 2_500, 45][below(5)],
        } + below(40);
        let residue = |below: &mut dyn FnMut(usize) -> usize| 3 + below(18) as u8;
        let mut subject: Vec<u8> = (0..length).map(|_| residue(&mut below)).collect();
        let mut initial = Vec::new();
        let pieces = if long { 1 } else { 1 + below(12) };
        for _ in 0..pieces {
            let c = &batch.contexts[below(batch.contexts.len())];
            let piece = if long { 1_400 } else { 20 + below(60) };
            let piece = piece.min(c.length).min(length);
            let (q, s) = (below(c.length - piece + 1), below(length - piece + 1));
            for i in 0..piece {
                subject[s + i] = if below(8) == 0 {
                    residue(&mut below)
                } else {
                    batch.sequence_start[1 + c.offset + q + i]
                };
            }
            for _ in 0..1 + below(3) {
                let at = below(piece - 10);
                let size = 5 + below(piece - at - 5);
                let (q, s) = ((c.offset + q + at) as i32, (s + at) as i32);
                initial.push(InitHsp {
                    q_seed: q + 1,
                    s_seed: s + 1,
                    q_start: q,
                    s_start: s,
                    length: size as i32,
                    score: 20 + below(60) as i32,
                });
            }
        }
        initial.sort_by_key(|h| std::cmp::Reverse(h.score));
        let mut subject_length = length as i32;
        if round % 4 == 3 {
            // A hard chunk of 3 letters whose word lies past its end (`search_db_masked.rs`): the
            // same piece twice makes two HSPs past the tree's bounds on the same query letters.
            let c = &batch.contexts[0];
            let piece = &batch.sequence_start[1 + c.offset + 5..1 + c.offset + 45];
            subject.clear();
            initial.clear();
            for s_start in [5, 52] {
                subject.resize_with(s_start, || residue(&mut below));
                subject.extend_from_slice(piece);
                initial.push(InitHsp {
                    q_seed: (c.offset + 6) as i32,
                    s_seed: s_start as i32 + 1,
                    q_start: (c.offset + 5) as i32,
                    s_start: s_start as i32,
                    length: 40,
                    score: 90,
                });
            }
            subject_length = 3;
        }
        subject.push(0);

        let run = |kept: &mut Option<Box<XGapped>>, other_matrix: bool| {
            let mut seen = Vec::new();
            let mut observe = |h: &PreliminaryHsp, contained| seen.push((h.clone(), contained));
            let hits = if other_matrix {
                gapped_observed_of(
                    blosum45,
                    batch,
                    parameters,
                    &options,
                    &subject,
                    subject_length,
                    &initial,
                    38,
                    kept,
                    &mut observe,
                )
            } else {
                gapped_observed(
                    batch,
                    parameters,
                    &options,
                    &subject,
                    subject_length,
                    &initial,
                    38,
                    kept,
                    &mut observe,
                )
            };
            (hits.unwrap(), seen)
        };
        let new = run(&mut None, false);
        assert!(run(&mut kept, false) == new, "round {round}");
        assert!(
            run(&mut kept_of, true) == run(&mut None, true),
            "round {round}: another matrix"
        );
        let Some(mut hits) = new.0 else {
            refused += 1;
            continue;
        };
        if subject_length < length as i32 {
            continue;
        }
        found += hits.len();
        sort_by_score(&mut hits);
        let trace = |kept: &mut Option<Box<XGapped>>| {
            let mut seen = Vec::new();
            let traced = ordinary_traceback_observed(
                &hits,
                batch,
                parameters,
                &options,
                &subject[..length],
                kept,
                &mut |h, contained| seen.push((h.clone(), contained)),
            )
            .unwrap();
            let traced: Vec<_> = traced.into_iter().map(|r| (r.hsp, r.edit_script)).collect();
            (traced, seen)
        };
        let new = trace(&mut None);
        assert!(
            trace(&mut kept_traceback) == new,
            "round {round}: traceback"
        );
        traced += new.0.len();
    }
    assert!(
        found > 500 && refused > 10 && traced > 300,
        "{found} HSPs, {refused} refused, {traced} traced"
    );
    let on = crate::utils::xswitch::on("LOSAT_X_BXGAPKEEP");
    for kept in [&kept, &kept_of, &kept_traceback] {
        assert_eq!(
            kept.is_some(),
            on,
            "the scratch is kept unless the switch is off"
        );
    }
}
