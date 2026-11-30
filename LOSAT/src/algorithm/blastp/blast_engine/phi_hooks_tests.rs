use super::*;
use crate::blastinput::seq_range::RangedBatch;

fn frames(lengths: &[usize]) -> Vec<Vec<QueryFrame>> {
    lengths
        .iter()
        .map(|&aa_len| {
            vec![QueryFrame {
                frame: 1,
                aa_seq: vec![0; aa_len + 2],
                aa_seq_nomask: None,
                aa_len,
                orig_len: aa_len,
                seg_masks: Vec::new(),
            }]
        })
        .collect()
}

// psiblast `-phi_pattern` with one round (PS8a fix round 1): a batch of queries without letters
// and the next query is searched as that query, under the first query's Seq-id (NCBI BLAST+
// 2.17.0 `PS/tmp/rev8a/ncbi3/er.first.0`, `er.mid.0`); a batch's report shows the searched
// query's rows with gaps only where its first query has no letters.
#[test]
fn a_phi_batch_is_searched_as_its_query_with_letters() {
    let batches = [
        RangedBatch {
            input: 0..1,
            searched: 0..1,
        },
        RangedBatch {
            input: 1..3,
            searched: 1..3,
        },
        RangedBatch {
            input: 3..3,
            searched: 3..3,
        },
    ];
    let phi = phi_batches(&batches, &frames(&[7, 0, 5]));
    assert_eq!(
        phi,
        [
            PhiBatch {
                queries: 0..1,
                searched: 0,
            },
            PhiBatch {
                queries: 1..3,
                searched: 2,
            },
        ]
    );
    assert_eq!((phi[0].first(), phi[0].shows_gaps()), (0, false));
    assert_eq!((phi[1].first(), phi[1].shows_gaps()), (1, true));
}

fn phi_hsp(
    occ: usize,
    s_pat_len: i32,
    q_pat: i32,
    s_pat: i32,
    qs: i32,
    qe: i32,
    ss: i32,
    se: i32,
    score: i32,
) -> PhiHsp {
    PhiHsp {
        occurrence: occ,
        s_pattern_length: s_pat_len,
        q_pattern_offset: q_pat,
        s_pattern_offset: s_pat,
        query_start: qs,
        query_end: qe,
        subject_start: ss,
        subject_end: se,
        score,
        evalue: 0.0,
        bit_score: 0.0,
        num: 1,
        edit_script: Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:780-794
// `select_kept_prelim` keeps only the preliminary HSPs surviving culling / best-hit filtering
// in `list.hsps` order, distinguishing variable-length pattern hits that share pattern starts,
// preliminary bounds, and raw score via their `PhiPrelimOrdinal`.
#[test]
fn select_kept_prelim_distinguishes_same_start_variable_length_hits_in_kept_order() {
    let a = phi_hsp(0, 3, 10, 20, 5, 40, 15, 50, 90);
    let b_short = phi_hsp(1, 3, 30, 40, 25, 60, 35, 70, 70);
    let b_long = phi_hsp(2, 4, 30, 40, 25, 60, 35, 70, 70);
    let culled = phi_hsp(3, 4, 80, 10, 75, 100, 5, 30, 50);
    let all = vec![a.clone(), b_short.clone(), b_long.clone(), culled];
    let prelims: Vec<XPrelimHsp> = all
        .iter()
        .enumerate()
        .map(|(index, hsp)| {
            preliminary_of(hsp, 0, 0, 200).with_phi_ordinal(PhiPrelimOrdinal::new(index))
        })
        .collect();
    // Simulate a culling/best-hit writer that keeps `b_long` before `b_short`, then `a`,
    // and drops `culled`.
    let kept = vec![prelims[2], prelims[1], prelims[0]];
    let selected = select_kept_prelim(&kept, all);
    assert_eq!(selected, vec![b_long, b_short, a]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
// Occurrence indices past `u16::MAX` (e.g. 64 and 65,600, congruent mod 65,536) and
// equal-coordinate HSPs from distinct occurrences split into their exact occurrence hit lists
// via `PhiOccurrenceIndex`, resetting `subject_frame` back to 0.
#[test]
fn split_hit_list_by_occurrence_keeps_indices_past_u16_max_and_reordered_ties_separate() {
    let make_hsp = |q_start: usize, score: i32, occ: usize| {
        BlastpHsp {
            identity: 100.0,
            length: 40,
            mismatch: 0,
            gapopen: 0,
            q_start,
            q_end: q_start + 39,
            s_start: 1,
            s_end: 40,
            gapped_q_start: (q_start - 1) as i32,
            gapped_s_start: 0,
            e_value: 1e-10,
            bit_score: 80.0,
            num_ident: 40,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 65_720,
            q_idx: 0,
            s_idx: 0,
            raw_score: score,
            gap_info: None,
            num_positives: 40,
            comp_adjustment_method: 0,
            seqalign_ends_from_ops: false,
            engine_uncounted: false,
            num: 1,
        }
        .with_phi_occurrence(PhiOccurrenceIndex::new(occ))
    };
    let hsp_low = make_hsp(65, 200, 64);
    // Identical coordinates/score to `hsp_low`, different occurrence and mismatch count, placed
    // before `hsp_high` to prove order-independent splitting.
    let mut hsp_tie = make_hsp(65, 200, 65);
    hsp_tie.mismatch = 2;
    let hsp_high = make_hsp(65_601, 180, 65_600);
    let mut hit_list = BlastpHitList::new(1);
    hit_list.hsplist_array.push(BlastpHspList {
        oid: 0,
        query_index: 0,
        hsps: vec![hsp_tie, hsp_low, hsp_high],
        best_evalue: 1e-10,
    });
    hit_list.hsplist_count = 1;
    let (parts, _) = split_hit_list_by_occurrence(Some(&mut hit_list), 65_689, |_oid, hsp| {
        hsp.take_phi_occurrence()
            .expect("PHI occurrence attached")
            .index()
    });
    assert_eq!(parts.len(), 65_689);
    let list_64 = parts[64].as_ref().expect("occurrence 64 has an HSP");
    assert_eq!(list_64.hsplist_count, 1);
    assert_eq!(list_64.hsplist_array[0].hsps.len(), 1);
    assert_eq!(list_64.hsplist_array[0].hsps[0].q_start, 65);
    assert_eq!(list_64.hsplist_array[0].hsps[0].mismatch, 0);
    assert_eq!(list_64.hsplist_array[0].hsps[0].subject_frame, 0);
    let list_65 = parts[65].as_ref().expect("occurrence 65 has an HSP");
    assert_eq!(list_65.hsplist_count, 1);
    assert_eq!(list_65.hsplist_array[0].hsps.len(), 1);
    assert_eq!(list_65.hsplist_array[0].hsps[0].q_start, 65);
    assert_eq!(list_65.hsplist_array[0].hsps[0].mismatch, 2);
    assert_eq!(list_65.hsplist_array[0].hsps[0].subject_frame, 0);
    let list_65600 = parts[65_600].as_ref().expect("occurrence 65600 has an HSP");
    assert_eq!(list_65600.hsplist_count, 1);
    assert_eq!(list_65600.hsplist_array[0].hsps.len(), 1);
    assert_eq!(list_65600.hsplist_array[0].hsps[0].q_start, 65_601);
    assert_eq!(list_65600.hsplist_array[0].hsps[0].subject_frame, 0);
    assert_eq!(parts.iter().filter(|p| p.is_some()).count(), 3);
    assert!(hit_list.hsplist_array[0]
        .hsps
        .iter()
        .all(|hsp| hsp.subject_frame == 0));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
// The split sorts an occurrence's lists again (the higher first score first), so an HSP's place
// in its occurrence's list is not its place in the query's: the engine's counts that the call's
// recount kept of an HSP go with it (`EngineCounts::moved`), where PHI-BLAST's reports read them
// (`PhiCall::occurrence_counts`, line DBID phirc). C's old place (list 1, HSP 0) is B's new one in
// occurrence 0, so a lookup by the old places would give B C's counts.
#[test]
fn the_split_moves_the_engine_counts_with_their_hsps() {
    let make_hsp = |s_idx, raw_score, occ: usize| {
        BlastpHsp {
            identity: 100.0,
            length: 40,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 40,
            s_start: 1,
            s_end: 40,
            gapped_q_start: 0,
            gapped_s_start: 0,
            e_value: 1e-10,
            bit_score: 80.0,
            num_ident: 40,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 100,
            q_idx: 0,
            s_idx,
            raw_score,
            gap_info: None,
            num_positives: 40,
            comp_adjustment_method: 0,
            seqalign_ends_from_ops: false,
            engine_uncounted: false,
            num: 1,
        }
        .with_phi_occurrence(PhiOccurrenceIndex::new(occ))
    };
    let mut hit_list = BlastpHitList::new(2);
    for (oid, hsps) in [
        (0, vec![make_hsp(0, 50, 1), make_hsp(0, 40, 0)]),
        (1, vec![make_hsp(1, 100, 0)]),
    ] {
        hit_list.hsplist_array.push(BlastpHspList {
            oid,
            query_index: 0,
            hsps,
            best_evalue: 1e-10,
        });
    }
    hit_list.hsplist_count = 2;
    let (parts, moves) = split_hit_list_by_occurrence(Some(&mut hit_list), 2, |_oid, hsp| {
        hsp.take_phi_occurrence()
            .expect("PHI occurrence attached")
            .index()
    });
    let occurrence_0 = parts[0].as_ref().expect("occurrence 0 has HSPs");
    let oids: Vec<u32> = occurrence_0.hsplist_array[..occurrence_0.hsplist_count]
        .iter()
        .map(|list| list.oid)
        .collect();
    assert_eq!(oids, [1, 0]);
    let mut moves = moves;
    moves.sort_unstable();
    // A (list 0, HSP 0) to occurrence 1; B (list 0, HSP 1) and C (list 1, HSP 0) to occurrence 0,
    // C first.
    assert_eq!(
        moves,
        [
            ((0, 0), (1, 0, 0)),
            ((0, 1), (0, 1, 0)),
            ((1, 0), (0, 0, 0))
        ]
    );
    let mut engine_counts = crate::algorithm::blastp::seqalign::EngineCounts::default();
    engine_counts.keep((0, 0, 1), (7, 9));
    engine_counts.keep((0, 1, 0), (5, 6));
    let moved = engine_counts.moved(moves.iter().map(|&((list, hsp), to)| ((0, list, hsp), to)));
    assert_eq!(moved.num_ident((0, 1, 0), 99), 7);
    assert_eq!(moved.num_ident((0, 0, 0), 99), 5);
    assert_eq!(moved.num_ident((1, 0, 0), 99), 99);
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:282-300
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
// The final HSP of an edit script that reads past the query's last letter (review PS8a-2 B1:
// 439 > 429, where `final_hsp` sliced past the query) counts on gap residues there as NCBI's
// reports compare the rows (MKVLA--- against MKVLAW--: an insertion past the query's end is an
// identity and a positive, the gap residue against W neither), the same counts as the recount of a
// PHI-BLAST call (`the_recount_of_a_phi_call_reads_gaps_past_the_end_of_the_query`); so is a
// deletion past the subject's end. The HSP keeps its own ends and its columns, and a script inside
// the letters is `final_hsp`'s.
#[test]
fn phi_final_hsp_reads_gap_residues_past_the_end() {
    use crate::utils::matrix::ncbistdaa::{A, K, L, M, V, W};
    let query = [M, K, V, L, A];
    let subject = [M, K, V, L, A, W, A];
    let preliminary = BlastpPreliminaryHsp {
        query_start: 0,
        query_end: 5,
        subject_start: 0,
        subject_end: 6,
        gapped_query_start: 0,
        gapped_subject_start: 0,
        raw_score: 30,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 5,
        q_idx: 0,
        s_idx: 0,
    };
    // Trailing `Ins(2)` is a subject end gap (rendered as spaces, not `-`), so `-` past the
    // query's end does not match it (`alnvec.cpp:361-373`).
    let script = vec![GapEditOp::Sub(6), GapEditOp::Ins(2)];
    let hsp = phi_final_hsp(
        &preliminary,
        script.clone(),
        &query,
        &subject,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        (hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end),
        (1, 5, 1, 6)
    );
    assert_eq!((hsp.length, hsp.num_ident, hsp.gapopen), (8, 5, 1));
    assert_eq!(
        (hsp.num_positives, hsp.mismatch, hsp.identity),
        (5, 1, 62.5)
    );
    assert_eq!(hsp.gap_letters(), 2);
    assert_eq!(hsp.seqalign_ends(), (8, 6));
    assert_eq!(hsp.gap_info.as_deref(), Some(&script[..]));
    // Internal `Ins(2)` past the query's end (followed by `Sub(1)`) shows `-` on the subject row,
    // which matches the `-` gap residue past the query's end (2 facing gaps).
    let internal_ins = vec![GapEditOp::Sub(5), GapEditOp::Ins(2), GapEditOp::Sub(1)];
    let hsp = phi_final_hsp(
        &preliminary,
        internal_ins,
        &query,
        &subject,
        ScoringMatrix::Blosum62,
    );
    assert_eq!((hsp.length, hsp.num_ident, hsp.gapopen), (8, 7, 1));
    assert_eq!(
        (hsp.num_positives, hsp.mismatch, hsp.identity),
        (7, -1, 87.5)
    );
    // MKVLA  against MKVLA-: trailing `Del(1)` is a query end gap (space, not `-`), so the `-`
    // past the subject's end is not an identity (`db.6` / `db.0` on trailing `Del`).
    let past_subject = vec![GapEditOp::Sub(5), GapEditOp::Del(1)];
    let hsp = phi_final_hsp(
        &preliminary,
        past_subject,
        &query,
        &query,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        (hsp.length, hsp.num_ident, hsp.num_positives, hsp.mismatch),
        (6, 5, 5, 0)
    );
    assert_eq!(hsp.seqalign_ends(), (5, 6));
    let inside = vec![GapEditOp::Sub(4), GapEditOp::Del(1), GapEditOp::Sub(1)];
    let direct = crate::algorithm::pssm_search::traceback0::final_hsp(
        &preliminary,
        inside.clone(),
        &query,
        &subject,
        ScoringMatrix::Blosum62,
    );
    let hsp = phi_final_hsp(
        &preliminary,
        inside,
        &query,
        &subject,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        (hsp.num_ident, hsp.num_positives, hsp.mismatch, hsp.length),
        (
            direct.num_ident,
            direct.num_positives,
            direct.mismatch,
            direct.length
        )
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1639
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1100-1233,3082-3097
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-849,1100-1122
// A `-subject` PHI-BLAST HSP whose edit script runs past `subject_len` (review PS8a-2 fix1 B3)
// is truncated by `s_RemapToSubjectLoc`: trailing subject columns become `Ins` (merged with any
// adjacent `Ins`), scores are invalidated (`-1`, `-1.0`, `-1.0`, `num = 1`), `q_end` becomes the
// Seq-align's query end (`qcovhsp` fallback), and trailing subject end gaps compare as spaces.
#[test]
fn remap_hsp_subject_past_end_truncates_and_invalidates_scores() {
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::common::Hit;

    let query_records = [FastaRecord::new("q".to_string(), b"", b"MKV")];
    let subject_records = [FastaRecord::new("s".to_string(), b"", b"MKVQ")];
    let queries = super::super::ShownQueries {
        records: &query_records,
        bioseq: None,
        phi_shown: &[],
    };
    let subjects = super::super::ShownSubjects::Records(&subject_records);

    let mut hsp = BlastpHsp::from_hit(Hit {
        identity: 90.0,
        length: 6,
        mismatch: 1,
        gapopen: 0,
        q_start: 1,
        q_end: 3,
        s_start: 1,
        s_end: 4,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: 5,
        query_frame: 0,
        query_length: 3,
        q_idx: 0,
        s_idx: 0,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(vec![GapEditOp::Sub(6)]),
        num_positives: 5,
    });
    hsp.num = 2;
    hsp.seqalign_ends_from_ops = true;
    remap_hsp_subject_past_end(&mut hsp, 4, queries, subjects, ScoringMatrix::Blosum62);
    assert_eq!(
        hsp.gap_info.as_deref(),
        Some(&[GapEditOp::Sub(4), GapEditOp::Ins(2)][..])
    );
    assert_eq!(
        (hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end),
        (1, 6, 1, 4)
    );
    assert_eq!(hsp.seqalign_ends(), (6, 4));
    assert_eq!(
        (
            hsp.length,
            hsp.num_ident,
            hsp.num_positives,
            hsp.gapopen,
            hsp.mismatch
        ),
        (6, 3, 3, 1, 1)
    );
    assert_eq!(
        (hsp.raw_score, hsp.bit_score, hsp.e_value, hsp.num),
        (-1, -1.0, -1.0, 1)
    );

    // Adjacent `Ins` before the truncated `Sub` merges into one gap opening (`GetAlnChunks`).
    let mut merged_ins = BlastpHsp::from_hit(Hit {
        identity: 100.0,
        length: 7,
        mismatch: 0,
        gapopen: 1,
        q_start: 1,
        q_end: 3,
        s_start: 1,
        s_end: 4,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: 5,
        query_frame: 0,
        query_length: 3,
        q_idx: 0,
        s_idx: 0,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(vec![
            GapEditOp::Sub(4),
            GapEditOp::Ins(1),
            GapEditOp::Sub(2),
        ]),
        num_positives: 5,
    });
    merged_ins.seqalign_ends_from_ops = true;
    remap_hsp_subject_past_end(
        &mut merged_ins,
        4,
        queries,
        subjects,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        merged_ins.gap_info.as_deref(),
        Some(&[GapEditOp::Sub(4), GapEditOp::Ins(3)][..])
    );
    assert_eq!(merged_ins.gapopen, 1);
    assert_eq!(merged_ins.gap_letters(), 3);

    // Trailing `Del(1)` at `subject_len` becomes a trailing all-gap segment (`starts = [-1, -1]`).
    let mut trailing_del = BlastpHsp::from_hit(Hit {
        identity: 75.0,
        length: 4,
        mismatch: 0,
        gapopen: 1,
        q_start: 1,
        q_end: 3,
        s_start: 1,
        s_end: 4,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: 3,
        query_frame: 0,
        query_length: 3,
        q_idx: 0,
        s_idx: 0,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(vec![GapEditOp::Sub(3), GapEditOp::Del(1)]),
        num_positives: 3,
    });
    trailing_del.seqalign_ends_from_ops = true;
    remap_hsp_subject_past_end(
        &mut trailing_del,
        3,
        queries,
        subjects,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        trailing_del.gap_info.as_deref(),
        Some(&[GapEditOp::Sub(3)][..])
    );
    assert_eq!(
        (
            trailing_del.q_start,
            trailing_del.q_end,
            trailing_del.s_start,
            trailing_del.s_end
        ),
        (1, 3, 1, 3)
    );
    assert_eq!(
        (
            trailing_del.length,
            trailing_del.num_ident,
            trailing_del.num_positives,
            trailing_del.gapopen,
            trailing_del.mismatch,
            trailing_del.gap_letters()
        ),
        (4, 4, 4, 1, -1, 1)
    );

    // Trailing `Del(2)` crossing `subject_len` splits into `Del(1)` inside subject + 1 all-gap col.
    let mut split_del = BlastpHsp::from_hit(Hit {
        identity: 60.0,
        length: 5,
        mismatch: 0,
        gapopen: 1,
        q_start: 1,
        q_end: 3,
        s_start: 1,
        s_end: 4,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: 3,
        query_frame: 0,
        query_length: 3,
        q_idx: 0,
        s_idx: 0,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(vec![GapEditOp::Sub(3), GapEditOp::Del(2)]),
        num_positives: 3,
    });
    split_del.seqalign_ends_from_ops = true;
    remap_hsp_subject_past_end(
        &mut split_del,
        4,
        queries,
        subjects,
        ScoringMatrix::Blosum62,
    );
    assert_eq!(
        split_del.gap_info.as_deref(),
        Some(&[GapEditOp::Sub(3), GapEditOp::Del(1)][..])
    );
    assert_eq!(
        (
            split_del.length,
            split_del.num_ident,
            split_del.num_positives,
            split_del.gapopen,
            split_del.mismatch,
            split_del.gap_letters()
        ),
        (5, 4, 4, 2, -1, 2)
    );
}
