use super::*;
use crate::blastinput::seq_range::RangedBatch;

fn frames(lengths: &[usize]) -> Vec<Vec<QueryFrame>> {
    lengths
        .iter()
        .map(|&aa_len| {
            vec![QueryFrame {
                frame: 1,
                aa_seq: vec![0; aa_len + 2].into(),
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

fn encode(text: &str) -> Vec<u8> {
    text.bytes()
        .map(|byte| crate::algorithm::phi_search::pattern::AMINOACID_TO_NCBISTDAA[byte as usize])
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:780-815
// The traceback reads the kept preliminary HSPs as the hit lists hold them (`phi_hsp_of` with
// their `PhiPrelimTag`): the `PhiHsp`s of the subject's preliminary search, in the kept order,
// for variable-length subject hits at one start, two query occurrences and the linked sets of
// `-sum_stats true`; so the same traced HSPs as from the search's own HSPs.
#[test]
fn the_traceback_reads_the_kept_hsps_from_their_preliminary_tags() {
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-x(1,3)-K").unwrap(),
    );
    let matrix = crate::utils::matrix::protein_score_rows(ScoringMatrix::Blosum62);
    let score = |q: u8, s: u8| matrix.score(q, s);
    let query = encode("MWLWCGAKWYHWCPMDDDDDDDDDDDDDDHWCYWHGAAKWCYWMH");
    let segments = [(0, query.len() - 1)];
    let mut search = engine::setup(&PhiSetup {
        pattern,
        query: &query,
        segments: &segments,
        first_length: query.len(),
        score: &score,
        karlin: stats::phi_karlin("BLOSUM62", 11, 1).unwrap(),
        db_length: 1000,
        db_num_seqs: 1,
        evalue: 10.0,
        gap_open: 11,
        gap_extend: 1,
        x_drop_bits: 15.0,
        x_drop_final_bits: 25.0,
    })
    .unwrap();
    assert_eq!(search.occurrences.len(), 2);
    search.link = Some(PhiLink {
        params: crate::core::link_hsps::EvenGapLinkParams::preliminary(stats::word_cutoff(
            22.0,
            &search.karlin,
            search.cutoff,
        )),
        context: stats::link_context(&search.karlin, query.len(), 3, 1_000_000),
        prelim_evalue: f64::MAX,
    });
    let mut subject = encode("MWLWCGAKKWYHWCPMIIIIIIIIIIIIIIHWCYWHGAAKWCYWMH");
    let length = subject.len();
    subject.push(0);
    let mut scratch = PssmGapScratch::new();
    let (all, _) = subject_prelim(&search, &subject, length, &mut scratch).unwrap();
    // Each query occurrence has its own region of the subject, and the letters between the two
    // regions score too low for an extension to cross them: two HSPs in order on both sequences
    // that `-sum_stats true` links into a set of two, two subject hits at one start (lengths 3
    // and 4) and both occurrences.
    assert!(all.iter().any(
        |a| all.iter().any(|b| a.s_pattern_offset == b.s_pattern_offset
            && a.occurrence == b.occurrence
            && a.s_pattern_length != b.s_pattern_length)
    ));
    assert!(all.iter().any(|hsp| hsp.occurrence == 1));
    assert!(all.iter().any(|hsp| hsp.num > 1));
    let list: Vec<XPrelimHsp> = all
        .iter()
        .map(|hsp| preliminary_of(hsp, 0, 0, query.len()).with_phi_tag(phi_tag_of(hsp)))
        .collect();
    // A hit list that dropped one HSP and keeps the rest in another order (`-culling_limit`).
    let kept: Vec<usize> = (1..all.len()).rev().collect();
    let before: Vec<PhiHsp> = kept.iter().map(|&index| all[index].clone()).collect();
    assert!(before.iter().any(|hsp| hsp.num > 1));
    let after: Vec<PhiHsp> = kept
        .iter()
        .map(|&index| {
            let prelim = &list[index];
            phi_hsp_of(&prelim.hsp, prelim.e_value, prelim.phi_tag().unwrap())
        })
        .collect();
    assert_eq!(after, before);
    let traced = |hsps: Vec<PhiHsp>, scratch: &mut PssmGapScratch| {
        search
            .traceback(&subject, length, hsps, 7, 10.0, scratch)
            .unwrap()
    };
    let traced_before = traced(before, &mut scratch);
    assert!(!traced_before.is_empty());
    assert_eq!(traced(after, &mut scratch), traced_before);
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
    let parts = split_hit_list_by_occurrence(Some(&mut hit_list), 65_689, |_oid, hsp| {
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

fn phi_call(
    pattern: &std::sync::Arc<crate::algorithm::phi_search::pattern::PhiPattern>,
    queries: &[&str],
    batches: Vec<PhiBatch>,
    no_statistics: Option<String>,
) -> PhiCall {
    use crate::algorithm::phi_search::pattern::AMINOACID_TO_NCBISTDAA;
    let rows =
        crate::utils::matrix::protein_score_rows(crate::config::compat::ScoringMatrix::Blosum62);
    let score = |q: u8, s: u8| rows.score(q, s);
    let searches = queries
        .iter()
        .map(|text| {
            let query: Vec<u8> = text
                .bytes()
                .map(|byte| AMINOACID_TO_NCBISTDAA[byte as usize])
                .collect();
            (no_statistics.is_none() && !query.is_empty()).then(|| {
                engine::setup(&PhiSetup {
                    pattern: std::sync::Arc::clone(pattern),
                    query: &query,
                    segments: &[(0, query.len() - 1)],
                    first_length: query.len(),
                    score: &score,
                    karlin: stats::phi_karlin("BLOSUM62", 11, 1).unwrap(),
                    db_length: 100,
                    db_num_seqs: 1,
                    evalue: 10.0,
                    gap_open: 11,
                    gap_extend: 1,
                    x_drop_bits: 15.0,
                    x_drop_final_bits: 25.0,
                })
                .unwrap()
            })
        })
        .collect();
    PhiCall {
        searches,
        shown_gaps: vec![None; queries.len()],
        batches,
        lookup_hits: AtomicI64::new(0),
        refusal: Mutex::new(None),
        no_statistics,
        occurrence_lists: Vec::new(),
        set_lists: Vec::new(),
        entered_set: AtomicUsize::new(0),
    }
}

// psiblast `-phi_pattern` in BLAST XML and the reports' warnings (PS8b fix round 1): result `i`
// of a batch carries the messages of the batch's query `i` and none past its last query (NCBI
// BLAST+ 2.17.0 `PS/ps8b/fix1/ncbi/o2.5`, `e_o2.5`); where nothing is searched each query of the
// batch is a result of its own (`n.b90.two.5`).
#[test]
fn each_phi_result_carries_the_messages_of_the_batch_query_of_its_index() {
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let batches = vec![
        PhiBatch {
            queries: 0..1,
            searched: 0,
        },
        PhiBatch {
            queries: 1..3,
            searched: 2,
        },
    ];
    let queries = ["MKAGKSTLLWGKSAA", "", "MGKSWGKSLGKSAAA"];
    let searched = phi_call(&pattern, &queries, batches.clone(), None);
    assert_eq!(searched.message_queries(&batches[0]), [Some(0), None]);
    assert_eq!(
        searched.message_queries(&batches[1]),
        [Some(1), Some(2), None]
    );
    assert_eq!(searched.results(), 5);
    let per_query = [b"a".to_vec(), b"b".to_vec(), b"c".to_vec()];
    assert_eq!(searched.result_warnings(&batches[1], &per_query), b"bc");
    let unsearched = phi_call(
        &pattern,
        &queries,
        batches.clone(),
        Some("Matrix BLOSUM90 not allowed in PHI-BLAST\n".to_string()),
    );
    assert_eq!(unsearched.message_queries(&batches[1]), [Some(1), Some(2)]);
    assert_eq!(unsearched.results(), 3);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2068-2084
// Line WUX's WUX-PHI-QIDX (decision D-78-Q1): each row of the library's hit list is reported in a
// result of its batch's first query, as NCBI's reports name it (`PhiBlastResults2SeqAlign_OMF`;
// rows `db.phi.e1.*`: `Query= e1 empty`, `Length=0`), with the length that the tables' `qlen`
// writes for it (with `-query_loc` that of the interval as given: NCBI writes 99900 for
// `-query_loc 100-99999` and 100 for e1 under `1-100`), and the positions of the batch's
// occurrences come under that query.
#[test]
fn each_library_row_is_reported_under_its_batch_s_first_query() {
    #[derive(Default)]
    struct Seen {
        positions: Vec<(usize, Vec<u64>)>,
        occurrences: Vec<PhiOccurrence>,
    }
    impl crate::api::local_blast::FormatObserver for Seen {
        fn hsp_begin(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
        fn hsp_end(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
        fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
            self.occurrences = occurrences;
        }
        fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
            self.positions.push((query, positions));
        }
    }
    let hsp = |q_idx: u32| BlastpHsp {
        identity: 100.0,
        length: 3,
        mismatch: 0,
        gapopen: 0,
        q_start: 2,
        q_end: 4,
        s_start: 1,
        s_end: 3,
        gapped_q_start: 1,
        gapped_s_start: 0,
        e_value: 1e-3,
        bit_score: 20.0,
        num_ident: 3,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 15,
        q_idx,
        s_idx: 0,
        raw_score: 40,
        gap_info: None,
        num_positives: 3,
        comp_adjustment_method: 0,
        seqalign_ends_from_ops: false,
        engine_uncounted: false,
        num: 1,
    };
    let list = |hsps: usize, q_idx: u32| {
        let mut list = BlastpHitList::new(1);
        list.hsplist_array.push(BlastpHspList {
            oid: 0,
            query_index: q_idx,
            hsps: (0..hsps).map(|_| hsp(q_idx)).collect(),
            best_evalue: 1e-3,
        });
        list.hsplist_count = 1;
        Some(list)
    };
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    // Query 0 has no letters and joins query 1's batch; query 2 is a batch of its own.
    let batches = vec![
        PhiBatch {
            queries: 0..2,
            searched: 1,
        },
        PhiBatch {
            queries: 2..3,
            searched: 2,
        },
    ];
    let mut call = phi_call(
        &pattern,
        &["", "MGKSWGKSLGKSAAA", "MKAGKSTLL"],
        batches,
        None,
    );
    call.occurrence_lists = vec![
        Vec::new(),
        vec![list(2, 1), None, list(1, 1)],
        vec![list(1, 2)],
    ];
    let mut seen = Seen::default();
    let whole = seq_range::QueryInput::default();
    let subject_placements = seq_range::Placements::default();
    let ranges = super::super::BlastpRanges::searched(&[], &whole, &subject_placements, 0);
    // One row per HSP, of the searched query (`first`), as the engine's `row_inputs.build` gives them.
    let rows_of_lists = |lists: &[Option<BlastpHitList>],
                         first: usize|
     -> Result<Vec<crate::report::PairwiseHit>> {
        let row = crate::report::PairwiseHit::from(crate::common::Hit {
            identity: 100.0,
            length: 3,
            mismatch: 0,
            gapopen: 0,
            q_start: 2,
            q_end: 4,
            s_start: 1,
            s_end: 3,
            e_value: 1e-3,
            bit_score: 20.0,
            num_ident: 3,
            query_frame: 0,
            query_length: 15,
            q_idx: first as u32,
            s_idx: 0,
            raw_score: 40,
            sort_query_offset: 1,
            sort_query_end: 4,
            sort_subject_offset: 0,
            sort_subject_end: 3,
            has_sort_offsets: true,
            gap_info: None,
            num_positives: 3,
        });
        Ok(vec![row; lists.iter().map(list_hsps).sum()])
    };
    let (rows, results) = call
        .library_rows(
            &rows_of_lists,
            Some((&[0, 15, 9], &ranges, Some(&mut seen))),
        )
        .unwrap();
    // The rows keep their searched query, whose letters they read; their results name the batch's
    // first.
    let row_queries: Vec<u32> = rows.iter().map(|row| row.hit.q_idx).collect();
    assert_eq!(row_queries, [1, 1, 1, 2]);
    let result = |query, query_length, number| PhiOccurrence {
        query,
        query_length,
        number,
    };
    assert_eq!(
        results,
        [
            result(0, 0, 1),
            result(0, 0, 1),
            result(0, 0, 3),
            result(2, 9, 1)
        ]
    );
    assert_eq!(seen.occurrences, results);
    assert_eq!(seen.positions, [(0, vec![2, 6, 10]), (2, vec![4])]);
    for range_length in [100, 99_900] {
        let ranged = seq_range::QueryInput {
            range_length: Some(range_length),
            ..Default::default()
        };
        let ranges = super::super::BlastpRanges::searched(&[], &ranged, &subject_placements, 0);
        let (_, results) = call
            .library_rows(&rows_of_lists, Some((&[0, 15, 9], &ranges, None)))
            .unwrap();
        let given: Vec<(u32, usize)> = results
            .iter()
            .map(|result| (result.query, result.query_length))
            .collect();
        assert_eq!(given, [0, 0, 0, 2].map(|query| (query, range_length)));
    }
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

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2056
// Line DBID hlb step 2c, review rv2c2 B2: PHI-BLAST's tables write each pattern occurrence's
// result in turn, so where the batch reads one by one its lookups follow the occurrences
// (`PhiCall::lookup_results`), not the query's merged hit list. Subject 0 (E 1e-10, first in the
// merged list, found by occurrence 2) throws on its lookup and ends the report; subject 1 (found by
// occurrence 1) is looked up before it, so it loads; in the merged list's order it is never read.
#[test]
fn a_phi_reports_lookups_follow_the_pattern_occurrences() {
    use crate::report::db_subject::{
        AfterThrow, CallReads, FormatThrow, FoundInstead, HitLoad, LookupFailure, RunThrow,
    };
    use crate::report::tabular::SubjectFetch;
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v4");
    let db = super::super::database::BlastpDatabase::open(
        path.to_str().expect("fixture path is UTF-8"),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        "BLASTP",
    )
    .unwrap();
    let hsp_list = |oid: u32, e_value: f64| {
        let hsp = BlastpHsp {
            identity: 100.0,
            length: 10,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            gapped_q_start: 0,
            gapped_s_start: 0,
            e_value,
            bit_score: 30.0,
            num_ident: 10,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 20,
            q_idx: 0,
            s_idx: oid,
            raw_score: 60,
            gap_info: None,
            num_positives: 10,
            comp_adjustment_method: 0,
            seqalign_ends_from_ops: false,
            engine_uncounted: false,
            num: 1,
        };
        BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![hsp],
            best_evalue: e_value,
        }
    };
    let mut merged = BlastpHitList::new(10);
    merged.update(hsp_list(0, 1e-10));
    merged.update(hsp_list(1, 1e-5));
    let mut hit_lists = vec![Some(merged)];
    let listed =
        super::super::database::ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let mut titles = listed.read_titles(&db, &hit_lists, &[0]).unwrap();
    let lists = &hit_lists[0].as_ref().unwrap().hsplist_array;
    assert_eq!(
        lists.iter().map(|list| list.oid).collect::<Vec<_>>(),
        [0, 1]
    );
    let rank = |at: usize| lists[at].hsps[0].s_idx as usize;
    let (thrown, found) = (rank(0), rank(1));
    // Both subjects with parsed Seq-ids, 0's lookup throwing.
    let parsed = |at: usize| {
        let deflines = db.seqdb().defline_set(lists[at].oid).unwrap();
        crate::report::db_subject::ParsedSubject::new(deflines).unwrap()
    };
    titles.parsed = vec![None; 2];
    titles.parsed[found] = Some(std::sync::Arc::new(parsed(1)));
    titles.parsed[thrown] = Some(std::sync::Arc::new(parsed(0).found_instead(Some(
        FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )),
    ))));
    let occurrence = |at: usize| {
        let mut list = BlastpHitList::new(10);
        list.update(lists[at].clone());
        Some(list)
    };
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let batches = vec![PhiBatch {
        queries: 0..1,
        searched: 0,
    }];
    let mut phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
    assert_eq!(phi.occurrences(0), 2);
    phi.occurrence_lists = vec![vec![occurrence(1), occurrence(0)]];
    // PRE_FETCH_SEQS_LIMIT=0: the batch reads its subjects one by one.
    let prefetch = crate::algorithm::common::database::BatchPrefetch::at(
        Some(0),
        crate::algorithm::common::database::PrefetchFormat::of(6, false),
        1,
        0,
        &[0..1],
        (|_| 2, |_| false),
    );
    let load_by = |phi: Option<&PhiCall>, rows: SubjectFetch| {
        let (loads, _) = titles.hit_loads(
            (None, 0, 0),
            (
                &hit_lists,
                phi,
                &crate::algorithm::blastp::seqalign::EngineCounts::of_call(phi.is_some()),
            ),
            &prefetch,
            (
                FormatThrow::Writes(RunThrow {
                    rows,
                    bioseq_rows: rows,
                    ..RunThrow::every_row(AfterThrow::EndsReport)
                }),
                &CallReads::default(),
            ),
            |_| Default::default(),
        );
        (loads.load(found), loads.load(thrown))
    };
    let load = |phi: Option<&PhiCall>| load_by(phi, SubjectFetch::Every);
    assert_eq!(load(Some(&phi)), (HitLoad::Loaded, HitLoad::Throws));
    // Another call's report is its one hit list, in its order.
    assert_eq!(load(None), (HitLoad::Unread, HitLoad::Throws));
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904
    // Line DBID hlb-b3-db: a table that reads the subjects for `nident` alone reads none of
    // PHI-BLAST's, whose Seq-aligns count 0 (`EngineCounts::of_call`), whatever the HSPs' own
    // counts, which the rows print: no lookup, so none throws and none loads a record for a later round (NCBI
    // 2.17.0, db.hlb.ps.phi.m1.i2.ni). Another call's rows of HSPs with identities read them.
    assert_eq!(
        load_by(Some(&phi), SubjectFetch::WithIdentities),
        (HitLoad::Loaded, HitLoad::Unread)
    );
    assert_eq!(load_by(None, SubjectFetch::WithIdentities), load(None));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3600-3632
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2198
// Line WQA item D63-sh1: PHI-BLAST's reports take one result per pattern occurrence, so two
// sequences with matching Seq-align ids that are no copies are refused where they follow each
// other in one occurrence's result, whatever the query's combined hit list has between them, and
// not where only the combined list puts them together.
#[test]
fn matching_ids_are_refused_by_the_neighbours_of_each_pattern_occurrence() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    let db = super::super::database::BlastpDatabase::open(
        path.join("pfound_v5")
            .to_str()
            .expect("fixture path is UTF-8"),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        "PSIBLAST",
    )
    .unwrap();
    let parsed = |oid: u32| {
        crate::report::db_subject::ParsedSubject::new(db.seqdb().defline_set(oid).unwrap()).unwrap()
    };
    let pair: Vec<u32> = (0..db.seqdb().num_seqs())
        .filter(|&oid| parsed(oid).alignment_fasta().starts_with(b"gb|DDD00004"))
        .collect();
    assert_eq!(pair.len(), 2);
    let other = (0..db.seqdb().num_seqs())
        .find(|&oid| {
            pair.iter().all(|&of_pair| {
                !crate::report::db_subject::joined_in_reports(
                    parsed(oid).alignment_id(),
                    parsed(of_pair).alignment_id(),
                )
            })
        })
        .unwrap();
    let list = |oids: &[u32]| {
        let mut list = BlastpHitList::new(10);
        for (at, &oid) in oids.iter().enumerate() {
            list.update(subject_list(oid, 1e-10 * 10f64.powi(at as i32), None));
        }
        Some(list)
    };
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    // Whether the reports of the combined list `combined` are refused; `occurrences`: the
    // results of PHI-BLAST's call.
    let refused = |combined: &[u32], occurrences: Option<[&[u32]; 2]>| {
        // One read, so that every list names its subjects by the same ranks.
        let mut lists = vec![list(combined)];
        lists.extend(occurrences.iter().flatten().map(|oids| list(oids)));
        let listed =
            super::super::database::ListedSubjects::read(&db, &mut lists, &mut []).unwrap();
        let titles = listed.read_titles(&db, &lists, &[0]).unwrap();
        let results = lists.split_off(1);
        let phi = occurrences.map(|_| {
            let batches = vec![PhiBatch {
                queries: 0..1,
                searched: 0,
            }];
            let mut phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
            assert_eq!(phi.occurrences(0), 2);
            phi.occurrence_lists = vec![results];
            phi
        });
        let checked = titles.check_joined_hits(
            0,
            (&lists, phi.as_ref()),
            (
                crate::algorithm::common::database::JoinedHits {
                    by_previous: true,
                    by_first: false,
                },
                None,
            ),
            |_, _, _| unreachable!("no report sorts the hits"),
            (&Default::default(), &Default::default()),
        );
        match checked {
            Ok(_) => false,
            Err(error) => {
                let error = error.to_string();
                assert!(
                    error.contains("follow each other in the hits of query 1"),
                    "{error}"
                );
                true
            }
        }
    };
    let (a, b, c) = (pair[0], pair[1], other);
    assert!(refused(&[a, b, c], None));
    assert!(!refused(&[a, c, b], None));
    // Neighbours in the first occurrence's result alone, then in the second's.
    assert!(refused(&[a, c, b], Some([&[a, b], &[c]])));
    assert!(refused(&[a, c, b], Some([&[c], &[a, b, c]])));
    // Neighbours in the combined list alone.
    assert!(!refused(&[a, b, c], Some([&[a, c], &[b]])));
}

/// A list of one HSP of subject `oid` (also its rank) with E-value `e_value` and 10 identities, of
/// the pattern occurrence `occurrence` (0-based) where one is given
/// (`BlastpHsp::with_phi_occurrence`).
fn subject_list(oid: u32, e_value: f64, occurrence: Option<usize>) -> BlastpHspList {
    let mut hsp = BlastpHsp {
        identity: 100.0,
        length: 10,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        gapped_q_start: 0,
        gapped_s_start: 0,
        e_value,
        bit_score: 30.0,
        num_ident: 10,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 20,
        q_idx: 0,
        s_idx: oid,
        raw_score: 60,
        gap_info: None,
        num_positives: 10,
        comp_adjustment_method: 0,
        seqalign_ends_from_ops: false,
        engine_uncounted: false,
        num: 1,
    };
    if let Some(occurrence) = occurrence {
        hsp = hsp.with_phi_occurrence(PhiOccurrenceIndex::new(occurrence));
    }
    BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![hsp],
        best_evalue: e_value,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1203
// Line DBID hlb-b3-db: the rows of a table read the subject by the identities that they print, the
// Seq-align's count (`EngineCounts::num_ident`): none of PHI-BLAST's (0 for every HSP, whatever
// its own count), the engine's count of another call's HSP, also where a recount replaced it.
// The walks of the rows' reads (`ListedTitles::fetched_ranks`) take the same.
#[test]
fn the_rows_read_the_subjects_by_the_identities_that_they_print() {
    use crate::algorithm::blastp::seqalign::EngineCounts;
    use crate::report::tabular::SubjectFetch;
    let mut hit_list = BlastpHitList::new(10);
    hit_list.update(subject_list(0, 1e-10, None));
    hit_list.update(subject_list(1, 1e-5, None));
    let hit_lists = vec![Some(hit_list)];
    let ranks = |rows: SubjectFetch, counts: &EngineCounts| {
        super::super::database::ListedTitles::fetched_ranks((&hit_lists, 0), rows, counts)
            .collect::<Vec<_>>()
    };
    let phi = EngineCounts::of_call(true);
    assert_eq!(
        ranks(SubjectFetch::WithIdentities, &phi),
        Vec::<usize>::new()
    );
    assert_eq!(ranks(SubjectFetch::Every, &phi), [0, 1]);
    let mut other = EngineCounts::of_call(false);
    assert_eq!(ranks(SubjectFetch::WithIdentities, &other), [0, 1]);
    // The engine counted no identity of subject 0's HSP; the recount shows 10.
    other.keep((0, 0, 0), (0, 0));
    assert_eq!(ranks(SubjectFetch::WithIdentities, &other), [1]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:290-310
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
// Line DBID hlb-b3-db: NCBI makes round 2's PSSM from the first result of PHI-BLAST's round 1, the
// first pattern occurrence's, and reads the subjects of its included Seq-aligns alone: a subject
// below `-inclusion_ethresh` that only occurrence 2 found is not read (`PhiCall::pssm_input`, the
// one producer of the PSSM's input and of its reads).
#[test]
fn a_phi_pssm_reads_the_first_occurrences_subjects_alone() {
    use super::super::report_prep::RecordReads;
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let batches = vec![PhiBatch {
        queries: 0..1,
        searched: 0,
    }];
    let phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
    assert_eq!(phi.occurrences(0), 2);
    // Subject 0 (E 1e-30, below the threshold) found by occurrence `of_0`, subject 1 (E 1.0) by
    // `of_1`.
    let hit_lists = |of_0: usize, of_1: usize| {
        let mut hit_list = BlastpHitList::new(10);
        hit_list.update(subject_list(0, 1e-30, Some(of_0)));
        hit_list.update(subject_list(1, 1.0, Some(of_1)));
        vec![Some(hit_list)]
    };
    let pssm_reads = |hit_lists: &[Option<BlastpHitList>], phi: Option<&PhiCall>| {
        let mut reads = RecordReads::prefetched(hit_lists, |_| true);
        reads.add_pssm_reads((hit_lists, phi), (0.002, false));
        reads.pssm_reads(0..1, false).collect::<Vec<_>>()
    };
    let second_finds_0 = hit_lists(1, 0);
    let input = PhiCall::pssm_input(Some(&phi), &second_finds_0);
    assert_eq!(
        input[0]
            .iter()
            .flat_map(|list| list.hsplist_array.iter().map(|hsp_list| hsp_list.oid))
            .collect::<Vec<_>>(),
        [1]
    );
    assert_eq!(pssm_reads(&second_finds_0, Some(&phi)), Vec::<usize>::new());
    assert_eq!(pssm_reads(&hit_lists(0, 1), Some(&phi)), [0]);
    // Another call's PSSM (a later round's) is made from its hit list.
    assert_eq!(pssm_reads(&second_finds_0, None), [0]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:290-310
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
// Line DBID hlb-b3-db fix round 1 (review B1): where the batch reads one by one with `taxdb.bti` on
// the search path, the loads of PHI-BLAST's round-1 PSSM are its reads, of the first pattern
// occurrence's included subjects in their order (`QueryLoads::ranks`, made from
// `PhiCall::pssm_input`), whatever the merged hit list that the reports show after the formatter's
// cut: with occurrence 1 shorter than that list LOSAT stopped with an internal error, and where the
// lengths agreed (`-max_target_seqs 1`) it loaded the merged list's subject (rows
// db.phi.b.x2.tx.tk.it2.13, .14, db.hlb.ps.phi.m1.i2.e15.tx).
#[test]
fn a_phi_pssm_loads_the_first_occurrences_reads_in_their_order() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v4");
    let db = super::super::database::BlastpDatabase::open(
        path.to_str().expect("fixture path is UTF-8"),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        "BLASTP",
    )
    .unwrap();
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let batches = vec![PhiBatch {
        queries: 0..1,
        searched: 0,
    }];
    let phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
    assert_eq!(phi.occurrences(0), 2);
    // Subject 0 (E 1e-30) found by occurrence 2 alone, subject 1 (E 1e-20) by occurrence 1: both
    // below the threshold, so the merged list's PSSM would read both.
    let mut merged = BlastpHitList::new(10);
    merged.update(subject_list(0, 1e-30, Some(1)));
    merged.update(subject_list(1, 1e-20, Some(0)));
    let mut hit_lists = vec![Some(merged)];
    let listed =
        super::super::database::ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&db, &hit_lists, &[0]).unwrap();
    let ranks = hit_lists[0]
        .iter()
        .flat_map(|list| list.hsplist_array.iter().map(|hsp_list| hsp_list.oid))
        .collect::<Vec<_>>();
    assert_eq!(ranks, [0, 1]);
    // PRE_FETCH_SEQS_LIMIT=0: the batch reads its subjects one by one.
    let prefetch = crate::algorithm::common::database::BatchPrefetch::at(
        Some(0),
        crate::algorithm::common::database::PrefetchFormat::of(6, false),
        1,
        0,
        &[0..1],
        (|_| 2, |_| false),
    );
    // The reads whose loads the PSSM makes after the query's report, in their order (`taxdb.bti` on
    // the search path: `taxids`).
    let loads = |phi: Option<&PhiCall>| -> Result<Vec<u32>, String> {
        let reads = titles
            .pssm_reads(
                &db,
                (&hit_lists, phi),
                (&prefetch, None),
                0.002,
                (true, false),
            )
            .map_err(|error| error.to_string())?;
        let texts = titles
            .pssm_load_texts(&db, &reads, None, 0)
            .map_err(|error| error.to_string())?;
        Ok(texts.into_iter().map(|(rank, _)| rank).collect())
    };
    assert_eq!(loads(Some(&phi)), Ok(vec![1]));
    // Another call's PSSM (a later round's) reads its hit list's included subjects in their order,
    // also those beyond the formatter's cut.
    assert_eq!(loads(None), Ok(vec![0, 1]));
}

/// A hit list of one query of the subjects `lists` (subject index, E-value), one HSP each, as the
/// search lists them (by E-value).
fn subject_hit_list(lists: &[(u32, f64)]) -> Option<BlastpHitList> {
    let hsp_list = |oid: u32, e_value: f64| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![BlastpHsp {
            identity: 100.0,
            length: 10,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            gapped_q_start: 0,
            gapped_s_start: 0,
            e_value,
            bit_score: 30.0,
            num_ident: 10,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 20,
            q_idx: 0,
            s_idx: oid,
            raw_score: 60,
            gap_info: None,
            num_positives: 10,
            comp_adjustment_method: 0,
            seqalign_ends_from_ops: false,
            engine_uncounted: false,
            num: 1,
        }],
        best_evalue: e_value,
    };
    let mut list = BlastpHitList::new(10);
    for &(oid, e_value) in lists {
        list.update(hsp_list(oid, e_value));
    }
    Some(list)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2056
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2198
// Line DBID-HLB item hlb-b3, review rv2c3 B3: the reads of the `-subject` records by the reports
// of a PHI-BLAST batch that reads one by one follow its lookups by pattern occurrence
// (`PhiCall::lookup_results`), not the query's merged hit list. Subject 1 (E 1e-80, first in the
// merged list, found by occurrence 2) is read after subject 0 (found by occurrence 1), so the
// in-order rule of `db_subject::refuse_weak_reads` lets its read find subject 0's record (probe
// rv2c3 s7_xy_6: `pir|ABCD|` after `pir||ABCD`); in the merged order it was read first, found
// nothing and wrote its own record. A row of `nident` alone reads none of PHI-BLAST's HSPs: its
// engine counts no identities (`EngineCounts::of_call`), whatever the HSPs' shown counts.
#[test]
fn a_phi_reports_record_reads_follow_the_pattern_occurrences() {
    use super::super::report_prep::{RecordReads, ReportReading};
    use crate::algorithm::blastp::seqalign::EngineCounts;
    use crate::report::tabular::SubjectFetch;
    let hit_lists = vec![subject_hit_list(&[(1, 1e-80), (0, 1e-41)])];
    assert_eq!(
        hit_lists[0]
            .as_ref()
            .unwrap()
            .hsplist_array
            .iter()
            .map(|list| list.oid)
            .collect::<Vec<_>>(),
        [1, 0],
        "the merged list holds occurrence 2's subject first"
    );
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let batches = vec![PhiBatch {
        queries: 0..1,
        searched: 0,
    }];
    let mut phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
    assert_eq!(phi.occurrences(0), 2);
    phi.occurrence_lists = vec![vec![
        subject_hit_list(&[(0, 1e-41)]),
        subject_hit_list(&[(1, 1e-80)]),
    ]];
    // The query's batch reads one by one (PRE_FETCH_SEQS_LIMIT=0 or 1).
    let reads = |phi: Option<&PhiCall>, rows: SubjectFetch| {
        let mut reads = RecordReads::prefetched(&hit_lists, |_| true);
        let engine_counts = EngineCounts::of_call(phi.is_some());
        reads.add_report_reads(
            (&hit_lists, phi, &engine_counts),
            (&[], None),
            |_| true,
            [ReportReading::Rows(rows)],
        );
        reads.format_loads(0..1, None).collect::<Vec<_>>()
    };
    assert_eq!(reads(Some(&phi), SubjectFetch::Every), [0, 1]);
    assert_eq!(reads(Some(&phi), SubjectFetch::Never), Vec::<usize>::new());
    assert_eq!(
        reads(Some(&phi), SubjectFetch::WithIdentities),
        Vec::<usize>::new()
    );
    // Another call's report is its merged list, read by its HSPs' identities.
    assert_eq!(reads(None, SubjectFetch::Every), [1, 0]);
    assert_eq!(reads(None, SubjectFetch::WithIdentities), [1, 0]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2110-2116
// Line DBID-HLB item hlb-b3, review rvb3 B1 and S1: a PHI-BLAST pairwise report (and its archive,
// read as outfmt 0) looks up the description lines of every pattern occurrence's result, then the
// alignments of each (`report_prep::pairwise_read_order`, the database's order), and nothing where
// occurrence 1 has no hits. Probe rvb3 nd_xy_0_d1a3 (`-num_descriptions 1 -num_alignments 3`):
// subjects 0 (a) and 1 (b) are occurrence 1's, 2 (c) occurrence 2's; the report reads a, c, then
// b, whose lookup finds c's record (NCBI shows c's record in b's place), where the walk of the
// occurrence lists read b before c. A table of the same call reads by its rows in the walk's
// order: a library call writing both keeps a list for each (`ReportReading`).
#[test]
fn a_phi_pairwise_reports_read_every_occurrences_lines_before_the_alignments() {
    use super::super::report_prep::{RecordReads, ReportReading};
    use crate::algorithm::blastp::seqalign::EngineCounts;
    use crate::report::tabular::SubjectFetch;
    let pattern = std::sync::Arc::new(
        crate::algorithm::phi_search::pattern::PhiPattern::compile(b"G-K-S").unwrap(),
    );
    let phi_of = |occurrence_lists: Vec<Option<BlastpHitList>>| {
        let batches = vec![PhiBatch {
            queries: 0..1,
            searched: 0,
        }];
        let mut phi = phi_call(&pattern, &["MKAGKSTLLWGKSAA"], batches, None);
        assert_eq!(phi.occurrences(0), 2);
        phi.occurrence_lists = vec![occurrence_lists];
        phi
    };
    let pairwise = |descriptions, alignments| {
        ReportReading::Pairwise(crate::report::pairwise::PairwiseView::Pairwise.reading(
            Default::default(),
            crate::report::db_subject::Shown {
                descriptions,
                alignments,
            },
        ))
    };
    // The query's batch reads one by one (`PRE_FETCH_SEQS_LIMIT` 1): the readings of the call's
    // formats, then the loads of each (the first format's first).
    let reads = |hit_lists: &[Option<BlastpHitList>], phi: &PhiCall, readings: &[ReportReading]| {
        let mut reads = RecordReads::prefetched(hit_lists, |_| true);
        reads.add_report_reads(
            (hit_lists, Some(phi), &EngineCounts::of_call(true)),
            (&[], None),
            |_| true,
            readings.iter().copied(),
        );
        readings
            .iter()
            .map(|&reading| reads.format_loads(0..1, Some(reading)).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let hit_lists = vec![subject_hit_list(&[(2, 1e-79), (0, 2e-41), (1, 1e-21)])];
    let phi = phi_of(vec![
        subject_hit_list(&[(0, 2e-41), (1, 1e-21)]),
        subject_hit_list(&[(2, 1e-79)]),
    ]);
    let every = ReportReading::Rows(SubjectFetch::Every);
    assert_eq!(
        reads(&hit_lists, &phi, &[pairwise(1, 3), every]),
        [vec![0, 2, 1], vec![0, 1, 2]]
    );
    // outfmt 6 first: the same two lists.
    assert_eq!(
        reads(&hit_lists, &phi, &[every, pairwise(1, 3)]),
        [vec![0, 1, 2], vec![0, 2, 1]]
    );
    // Every description line (NCBI's counts, or the archive's): occurrence 1's, then 2's.
    assert_eq!(
        reads(&hit_lists, &phi, &[pairwise(500, 250)]),
        [vec![0, 1, 2]]
    );
    // Occurrence 1 without hits: "No hits found", no lookup (probe rvb3 ne_xy_0); a table
    // still reads occurrence 2's subjects.
    let hit_lists = vec![subject_hit_list(&[(0, 1e-79), (1, 1e-30)])];
    let phi = phi_of(vec![
        subject_hit_list(&[]),
        subject_hit_list(&[(0, 1e-79), (1, 1e-30)]),
    ]);
    assert_eq!(
        reads(&hit_lists, &phi, &[pairwise(500, 250), every]),
        [vec![], vec![0, 1]]
    );
}
