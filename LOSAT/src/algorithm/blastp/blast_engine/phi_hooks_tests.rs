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
// writes for it, and the positions of the batch's occurrences come under that query.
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
        .library_rows(&rows_of_lists, Some((&[0, 15, 9], Some(&mut seen))))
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
