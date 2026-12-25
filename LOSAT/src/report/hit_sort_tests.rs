//! Tests of `hit_sort`: the replay of the calls that the C++ library's list sort was seen to make
//! (`LOSAT/tests/unit/list_sort_observed/README.md`), NCBI's comparators, the orders of
//! `sort_query_hits` (ties, the comparisons' side effects on the hits' HSP orders, HSPs without
//! identities) and the values that the description table's columns read.

use super::*;

fn hsp(
    bits: f64,
    evalue: f64,
    num_ident: i64,
    length: i64,
    query: (u64, u64),
    subject: u64,
) -> HspScores {
    HspScores {
        bits,
        evalue,
        num_ident,
        length,
        query_from: query.0,
        query_to_open: query.1 + 1,
        query_sort_start: query.0.min(query.1) as i64,
        subject_sort_start: subject as i64,
        unconverted: false,
        untranslated: false,
        unread_rows: [false; 2],
        unread_table: false,
        unread_scores: false,
        seq_evalue: -1.0,
        seq_percent_identity: -1.0,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:828-830 (quoted
// at `PairwiseHit::seqalign_num_ident`): `GetAlnScores` reads the Seq-align's `num_ident`, the
// engine's identities (here 270, as TBLASTN's engine counts SEG-masked letters as mismatches),
// not the 284 identities of the displayed rows; the coordinates are 0-based, from <= to.
#[test]
fn hsp_scores_read_the_seqalign_identities() {
    let mut hit = PairwiseHit::from(crate::common::Hit {
        identity: 99.3,
        length: 286,
        mismatch: 2,
        gapopen: 0,
        q_start: 1,
        q_end: 286,
        s_start: 1858,
        s_end: 1001,
        e_value: 0.0,
        bit_score: 557.0,
        num_ident: 284,
        query_frame: 0,
        query_length: 286,
        q_idx: 0,
        s_idx: 0,
        raw_score: 1435,
        sort_query_offset: 0,
        sort_query_end: 286,
        sort_subject_offset: 0,
        sort_subject_end: 286,
        has_sort_offsets: true,
        gap_info: None,
        num_positives: 285,
    });
    // `From<Hit>` takes the hit's identities (BLASTN's rows are not counted again).
    assert_eq!(HspScores::of(&hit).num_ident, 284);
    hit.seqalign_num_ident = 270;
    assert_eq!(
        HspScores::of(&hit),
        hsp(557.0, 0.0, 270, 286, (0, 285), 1000)
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1460
/// A translated row of a plus frame whose segments run from its high end (RG-KB
/// bf-strandless-gapped-high; the HSPs of `serial::seqalign_tests`'s
/// `a_strandless_row_from_its_high_end_keeps_the_seq_aligns_segments`): its `Hit` ends are
/// `CAlnMap`'s, its first segment's start above its last segment's stop, while the sorts and the
/// Query cover read the Std-seg's `GetSeqRange`, the least and greatest nucleotide of its
/// intervals: 3-92 of `in/bfsh_bx.asn`'s Query_2 row (NCBI BLAST+ 2.17.0: Query cover 93 % under
/// `-sorthits 4`), 3-200 of `in/bfsh_tn.asn`'s split subject row (it sorts at 2 under
/// `-sorthsps 4`). A row of a minus frame and blastp's protein rows of frame 1 keep their ends.
#[test]
fn a_row_from_its_high_end_reads_the_std_seg_range() {
    use crate::common::GapEditOp::{Del, Sub};
    let pairwise = |(q_start, q_end), (s_start, s_end), gap_info, frames: [Option<i8>; 2]| {
        let mut hit = PairwiseHit::from(crate::common::Hit {
            identity: 0.0,
            length: 32,
            mismatch: 0,
            gapopen: 1,
            q_start,
            q_end,
            s_start,
            s_end,
            e_value: 0.07,
            bit_score: 22.7,
            num_ident: 0,
            query_frame: frames[0].map_or(0, i32::from),
            query_length: 150,
            q_idx: 0,
            s_idx: 0,
            raw_score: 47,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: Some(gap_info),
            num_positives: 0,
        });
        hit.query_frame = frames[0];
        hit.subject_frame = frames[1];
        hit
    };
    let ranges = |hit: &PairwiseHit| {
        let scores = HspScores::of(hit);
        (
            scores.query_from,
            scores.query_to_open,
            scores.query_sort_start,
            scores.subject_sort_start,
        )
    };
    // BLASTX, query frame +3: `Query  12 ... 11`, 27 + 3 residues from its high end 92.
    let blastx = pairwise(
        (12, 11),
        (759, 790),
        vec![Sub(27), Del(2), Sub(3)],
        [Some(3), None],
    );
    assert_eq!(ranges(&blastx), (2, 92, 2, 758));
    // TBLASTN, subject frame +3: `Sbjct  102 ... 98`, 33 + 1 + 32 residues from 200.
    let tblastn = pairwise(
        (101, 165),
        (102, 98),
        vec![Sub(33), Del(1), Sub(32)],
        [None, Some(3)],
    );
    assert_eq!(ranges(&tblastn), (100, 165, 100, 2));
    // A minus-frame row: from its stop to its start.
    let minus = pairwise(
        (92, 3),
        (759, 790),
        vec![Sub(27), Del(2), Sub(3)],
        [Some(-2), None],
    );
    assert_eq!(ranges(&minus), (2, 92, 2, 758));
    // blastp: protein rows of frame 1, from start to end.
    let blastp = pairwise((5, 40), (7, 42), vec![Sub(36)], [Some(1), Some(1)]);
    assert_eq!(ranges(&blastp), (4, 40, 4, 6));
}

#[test]
fn hsp_comparators_break_ties_by_e_value() {
    let a = hsp(50.0, 1e-5, 40, 50, (10, 59), 3);
    let b = hsp(50.0, 1e-6, 40, 50, (10, 59), 3);
    // Equal scores: `>` is false both ways.
    assert!(!hsp_by_score_descending(&a, &b) && !hsp_by_score_descending(&b, &a));
    // Equal starts: the lower E-value first.
    assert!(hsp_by_query_start_ascending(&b, &a) && !hsp_by_query_start_ascending(&a, &b));
    assert!(hsp_by_subject_start_ascending(&b, &a) && !hsp_by_subject_start_ascending(&a, &b));
    let c = hsp(10.0, 1.0, 1, 5, (9, 9), 2);
    assert!(hsp_by_query_start_ascending(&c, &a) && hsp_by_subject_start_ascending(&c, &a));
    // Equal identity ratios (40/50 and 4/5): the E-values.
    let d = hsp(20.0, 1e-7, 4, 5, (0, 4), 0);
    assert!(hsp_by_percent_identity_descending(&d, &a, false, false));
    assert!(!hsp_by_percent_identity_descending(&a, &d, false, false));
    // Equal ratios and E-values: false both ways.
    assert!(!hsp_by_percent_identity_descending(&a, &a, false, false));
    // Different ratios: the higher first (`>=` on unequal ratios).
    let e = hsp(20.0, 1e-9, 3, 5, (0, 4), 0);
    assert!(hsp_by_percent_identity_descending(&a, &e, false, false));
    assert!(!hsp_by_percent_identity_descending(&e, &a, false, false));
    // No identities on one side: the E-values decide, whatever the ratios.
    let none = hsp(20.0, 1e-3, 0, 5, (0, 4), 0);
    assert!(!hsp_by_percent_identity_descending(&none, &a, false, false));
    assert!(hsp_by_percent_identity_descending(&a, &none, false, false));
    let early = hsp(20.0, 1e-30, 0, 5, (0, 4), 0);
    assert!(hsp_by_percent_identity_descending(&early, &a, false, false));
}

#[test]
fn tblastx_lengths_are_nucleotides_unless_translated() {
    let a = hsp(50.0, 1e-5, 10, 30, (0, 89), 0);
    assert_eq!(a.alignment_length(false, false), 30);
    assert_eq!(a.alignment_length(false, true), 30);
    assert_eq!(a.alignment_length(true, false), 90);
    assert_eq!(a.alignment_length(true, true), 30);
    // The identity of the description table (no translation) is a third of the shown one.
    assert_eq!(
        percent_identity(30, a.alignment_length(true, false)) as i64,
        33
    );
    assert_eq!(percent_identity(30, a.alignment_length(true, true)), 100.0);
    assert_eq!(percent_identity(7, 7), 100.0);
    assert_eq!(percent_identity(0, 1), 0.0);
}

#[test]
fn query_coverage_is_the_union_of_the_query_ranges() {
    let ranges = [(10, 19), (15, 30), (40, 40), (31, 35), (0, 2)];
    let hsps: Vec<HspScores> = ranges.iter().map(|&q| hsp(1.0, 1.0, 1, 1, q, 0)).collect();
    // 0-2 (3), 10-35 (26, adjacent ranges count once each), 40 (1).
    assert_eq!(query_coverage(&hsps), 30);
    assert_eq!(query_coverage(&hsps[..1]), 10);
    assert_eq!(query_coverage(&[]), 0);
    let contained = [
        hsp(1.0, 1.0, 1, 1, (0, 99), 0),
        hsp(1.0, 1.0, 1, 1, (10, 20), 0),
    ];
    assert_eq!(query_coverage(&contained), 100);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:629-643
// The tabular `qcovs` of an archive reads `GetMasterCoverage` as the pairwise query cover does
// (one `master_range`, one `master_covered_length`): a query row of length 0 at 0 (0-based ends
// 0 and 2^32 - 1) and the empty range of an all-empty Dense-diag row (2^32 - 1, 2^32 - 2) cover
// no letter, where closed ranges counted 2^32 letters (an `int` of 0: `N/A`) and 2 (nbs probe
// rows bp3_7, bp4_7, bn3_7: NCBI's 80, 100 and 15).
#[test]
fn master_ranges_of_length_0_cover_no_letter() {
    let max = u64::from(u32::MAX);
    assert_eq!(master_range((0, max)), (0, 0));
    assert_eq!(master_range((max, max - 1)), (max - 1, 0));
    assert_eq!(master_range((29, 0)), (0, 30));
    assert_eq!(master_range((7, 7)), (7, 8));
    let covered = |ends: &[(u64, u64)]| {
        let mut ranges: Vec<(u64, u64)> = ends.iter().map(|&e| master_range(e)).collect();
        master_covered_length(&mut ranges)
    };
    assert_eq!(covered(&[(0, max)]), 0);
    assert_eq!(covered(&[(0, 29), (max, max - 1)]), 30);
    // An empty range sorted between two that intersect splits their merge: 20-29 count twice.
    assert_eq!(covered(&[(0, 29), (20, 39), (0, max)]), 50);
    assert_eq!(covered(&[(0, 29), (20, 39)]), 40);
    assert_eq!(covered(&[]), 0);
}

// Review rvnbs4 F1 and F2 of item nbs of line RG-KB (agent fxnbs8 of ad-RG-KB-94, 2026-12-25):
// `HspScores::of_values` reads the 1-based ends that `GetSeqStart` and `GetSeqStop` plus 1 give
// as NCBI's `TSeqPos`, whether they wrapped in 64 bits or in 32 (wasm32): the query cover reads
// their `CRange<TSeqPos>` after `GetMasterCoverage`'s swap, the HSP sorts the lesser end
// (the query's as NCBI's `int`).
#[test]
fn of_values_reads_the_rows_as_ncbis_tseqpos_ranges() {
    let of = |query: (usize, usize), subject: (usize, usize)| {
        let scores = HspScores::of_values(1.0, 1.0, 1, 1, query, subject);
        (
            scores.query_from,
            scores.query_to_open,
            scores.query_sort_start,
            query_coverage(&[scores]),
        )
    };
    let tseqpos_end = |stop: u32| (stop as usize).wrapping_add(1);
    // A query row of length 0 at 0: (0, 2^32 - 1), whose `ToOpen` wraps to 0: empty, sorted at 0,
    // its end 1-based 2^32 in 64 bits and 0 in 32.
    for end in [tseqpos_end(u32::MAX), 0] {
        assert_eq!(of((1, end), (11, 20)), (0, 0, 0, 0));
    }
    // A query row of length 0 at 5: (5, 4), swapped to 4 up to 6: 2 letters, sorted at 4.
    assert_eq!(of((6, 5), (11, 20)), (4, 6, 4, 2));
    // A Dense-diag whose query diagonals are all of length 0: the empty `CRange` (2^32 - 1,
    // 2^32 - 2), swapped to 2^32 - 2 up to 0: empty, sorted at NCBI's `int` -2.
    for start in [tseqpos_end(u32::MAX), 0] {
        assert_eq!(
            of((start, u32::MAX as usize), (11, 20)),
            (u64::from(u32::MAX - 1), 0, -2, 0)
        );
    }
    // An HSP of the report: its own ends.
    assert_eq!(of((11, 50), (11, 20)), (10, 50, 10, 40));
    assert_eq!(of((50, 11), (11, 20)), (10, 50, 10, 40));
    // The subject's least end, 0-based: a Dense-seg subject row of length 0 at 0 that starts at
    // 10 (starts {10, 0}, lens {5, 0}) ends at 2^64 - 1, 1-based 0, and sorts at 10 as NCBI's
    // `SortHspBySubjectStartAscending` reads min(10, 2^32 - 1); one that starts at 0, at 0.
    let subject = |subject: (usize, usize)| {
        HspScores::of_values(1.0, 1.0, 1, 1, (1, 10), subject).subject_sort_start
    };
    assert_eq!(subject((11, 0)), 10);
    assert_eq!(subject((1, 0)), 0);
    assert_eq!(subject((20, 11)), 10);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1432-1458
    // The empty range of an all-empty Dense-diag subject row (0-based From 2^32 - 1, To
    // 2^32 - 2; 1-based From 2^32, which wraps to 0 on a 32-bit target) sorts at NCBI's `int` of
    // 2^32 - 2, -2, before an HSP at 0 (nbs probe row bn3_s4: NCBI's -sorthsps 4 shows it
    // first); a row with letters keeps its least end at its value, past 2^31 and 2^32 too.
    let empty = (u32::MAX as usize).wrapping_add(1);
    assert_eq!(subject((empty, u32::MAX as usize)), -2);
    assert_eq!(subject((0, u32::MAX as usize)), -2);
    assert_eq!(
        subject((u32::MAX as usize, u32::MAX as usize)),
        i64::from(u32::MAX - 1)
    );
    assert_eq!(subject((3_000_000_100, 3_000_000_001)), 3_000_000_000);
    // Review rvnbs5 L1: a minus-strand row (a `Hit` holds it from its high end) whose low end is
    // 2^32 - 2 and high end past 2^32 is not the empty range: it sorts at its low end, at its
    // value (exception 40), where the test of the empty range's To alone gave -2.
    if cfg!(target_pointer_width = "64") {
        let low = u64::from(u32::MAX - 1);
        let one_based = |end: u64| (end + 1) as usize;
        assert_eq!(subject((one_based(low + 9), one_based(low))), low as i64);
    }
    let at = |subject: (usize, usize), evalue: f64| {
        HspScores::of_values(1.0, evalue, 1, 1, (1, 10), subject)
    };
    let (nowhere, first) = (at((empty, u32::MAX as usize), 7e-54), at((1, 10), 1e-5));
    assert!(hsp_by_subject_start_ascending(&nowhere, &first));
    assert!(!hsp_by_subject_start_ascending(&first, &nowhere));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2940-2966
// `s_MergeRangeList` merges a range into the one before it in the stable sort by `From` only where
// the two intersect, which an empty range (a query row of length 0 at 0, From 0 and ToOpen 0)
// never does: between two ranges it splits their merge, so that their common positions count
// twice; after them it counts 0.
#[test]
fn query_coverage_merges_the_ranges_as_ncbis_s_merge_range_list() {
    let range = |query: (usize, usize)| HspScores::of_values(1.0, 1.0, 1, 1, query, (1, 10));
    let past_tseqpos = (u32::MAX as usize).wrapping_add(1);
    let a = range((1, 40));
    let empty_at_0 = range((1, past_tseqpos));
    let b = range((21, 60));
    let empty = range((past_tseqpos, u32::MAX as usize));
    // Sorted A, the empty range at 0, B: 40 + 0 + 40.
    assert_eq!(query_coverage(&[a, empty_at_0, b]), 80);
    assert_eq!(query_coverage(&[a, b, empty_at_0]), 80);
    assert_eq!(query_coverage(&[b, a, empty_at_0]), 80);
    // Sorted the empty range at 0, A, B: 0 + 60.
    assert_eq!(query_coverage(&[empty_at_0, a, b]), 60);
    assert_eq!(query_coverage(&[b, empty_at_0, a]), 60);
    assert_eq!(query_coverage(&[a, empty, b]), 60);
    assert_eq!(query_coverage(&[empty_at_0]), 0);
    assert_eq!(query_coverage(&[empty, empty_at_0]), 0);
}

fn sorted(sort: ReportSort, tblastx: bool, hits: &[Vec<HspScores>]) -> SortedHits {
    sort_query_hits(sort, tblastx, hits).expect("a sort")
}

fn by(hits: Option<u8>, hsps: Option<u8>) -> ReportSort {
    ReportSort { hits, hsps }
}

#[test]
fn nothing_is_sorted_without_a_positive_option() {
    let hits = vec![vec![hsp(1.0, 1.0, 1, 1, (0, 0), 0)]; 3];
    for sort in [
        by(None, None),
        by(Some(0), None),
        by(None, Some(0)),
        by(Some(0), Some(0)),
    ] {
        assert!(sort_query_hits(sort, false, &hits).is_none(), "{sort:?}");
        assert!(!sort.sorts());
    }
    assert!(by(Some(0), None).shows_columns() && !by(None, Some(3)).shows_columns());
    assert!(by(Some(0), Some(1)).sorts() && by(Some(4), None).sorts());
}

#[test]
fn equal_total_scores_come_in_reverse() {
    // Three copies of one subject (dup9, dup1, msA in the search's order) and a lower one.
    let copy = vec![
        hsp(30.0, 1e-3, 20, 25, (0, 24), 0),
        hsp(10.0, 1.0, 5, 8, (30, 37), 0),
    ];
    let low = vec![hsp(35.0, 1e-4, 20, 25, (0, 24), 0)];
    let hits = vec![copy.clone(), copy.clone(), low, copy];
    let order = sorted(by(Some(2), None), false, &hits);
    // Totals 40, 40, 35, 40: `>=` puts each later 40 before the earlier ones.
    assert_eq!(order.hits, vec![3, 1, 0, 2]);
    // The HSPs keep their order.
    assert_eq!(
        order.hsps,
        vec![vec![0, 1], vec![0, 1], vec![0], vec![0, 1]]
    );
}

#[test]
fn the_score_sort_orders_the_hsps_of_compared_hits_only() {
    // The second HSP has the higher score.
    let two = vec![
        hsp(20.0, 1e-3, 10, 12, (0, 11), 0),
        hsp(25.0, 1e-2, 10, 12, (20, 31), 5),
    ];
    // One hit: no comparison, the HSPs stay in their order.
    let order = sorted(by(Some(1), None), false, std::slice::from_ref(&two));
    assert_eq!(
        order,
        SortedHits {
            hits: vec![0],
            hsps: vec![vec![0, 1]],
            unconverted_read: None,
        }
    );
    // Two hits: the comparison sorts both hits' HSPs by score.
    let other = vec![hsp(22.0, 1e-4, 10, 12, (0, 11), 0)];
    let order = sorted(by(Some(1), None), false, &[other.clone(), two.clone()]);
    assert_eq!(order.hits, vec![1, 0]);
    assert_eq!(order.hsps, vec![vec![0], vec![1, 0]]);
    // Then -sorthsps 2 puts them back by query start.
    let order = sorted(by(Some(1), Some(2)), false, &[other, two]);
    assert_eq!(order.hsps, vec![vec![0], vec![0, 1]]);
}

#[test]
fn the_percent_identity_sort_reads_the_best_scoring_hsp() {
    // Hit 0: best HSP 18/20 (90 %); hit 1: best HSP 30/40 (75 %) despite an HSP of 100 %.
    let hit0 = vec![hsp(30.0, 1e-5, 18, 20, (0, 19), 0)];
    let hit1 = vec![
        hsp(40.0, 1e-8, 30, 40, (10, 49), 0),
        hsp(5.0, 1.0, 4, 4, (0, 3), 0),
    ];
    let order = sorted(by(Some(3), None), false, &[hit1.clone(), hit0.clone()]);
    assert_eq!(order.hits, vec![1, 0]);
    // The comparison sorted hit 1's HSPs by percent identity (100 % first).
    assert_eq!(order.hsps[0], vec![1, 0]);
    // Equal percentages compare E-values of -1: false, so the order stays.
    let same = vec![hsp(30.0, 1e-9, 18, 20, (0, 19), 0)];
    let order = sorted(by(Some(3), None), false, &[hit0.clone(), same.clone()]);
    assert_eq!(order.hits, vec![0, 1]);
    let order = sorted(by(Some(3), None), false, &[same, hit0]);
    assert_eq!(order.hits, vec![0, 1]);
    // No identities: a percentage of 0 is not above 0, the order stays.
    let zero = vec![hsp(50.0, 1e-20, 0, 20, (0, 19), 0)];
    let best = vec![hsp(10.0, 1.0, 20, 20, (0, 19), 0)];
    let order = sorted(by(Some(3), None), false, &[zero.clone(), best.clone()]);
    assert_eq!(order.hits, vec![0, 1]);
}

#[test]
fn tblastx_s_identity_sort_takes_amino_acid_lengths() {
    // 9/10 against 25/30 amino acids: by amino acids 90 % against 83 %; in nucleotides (no
    // translation) 30 % against 27.8 %, the same order. The HSP sort with -sorthits 3 reads
    // the same lengths (kTranslation), without it nucleotides: here an HSP of 9 identities in 10
    // letters and one of 28 in 30 order the same either way, but the hit sort's percentages
    // differ by the factor three (GetPercentIdentity of 9 and 30 is 30 %).
    let a = vec![hsp(30.0, 1e-5, 9, 10, (0, 29), 0)];
    let b = vec![hsp(40.0, 1e-7, 25, 30, (0, 89), 0)];
    assert_eq!(
        sorted(by(Some(3), None), true, &[b.clone(), a.clone()]).hits,
        vec![1, 0]
    );
    assert_eq!(set_percent_identity(&a, &[0], true, true), 90.0);
    assert_eq!(set_percent_identity(&a, &[0], true, false), 30.0);
    // An HSP whose identities equal its amino-acid length is 100 % only with the translation.
    let full = vec![hsp(30.0, 1e-5, 10, 10, (0, 29), 0)];
    assert_eq!(set_percent_identity(&full, &[0], true, true), 100.0);
    assert!((set_percent_identity(&full, &[0], true, false) - 100.0 / 3.0).abs() < 1e-12);
}

#[test]
fn the_coverage_sort_breaks_ties_by_the_first_hsp_s_e_value() {
    let wide = vec![hsp(20.0, 1e-2, 10, 50, (0, 49), 0)];
    let narrow = vec![hsp(60.0, 1e-20, 10, 20, (0, 19), 0)];
    let tie_low = vec![hsp(20.0, 1e-3, 10, 50, (100, 149), 0)];
    let order = sorted(by(Some(4), None), false, &[narrow, wide, tie_low]);
    // 50, 50 (the lower E-value first), then 20.
    assert_eq!(order.hits, vec![2, 1, 0]);
}

/// A BLASTP HSP of the query's letters 1-400 with E-value `e_value`.
fn pairwise_hit(e_value: f64) -> PairwiseHit {
    PairwiseHit::from(crate::common::Hit {
        identity: 100.0,
        length: 400,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 400,
        s_start: 1,
        s_end: 400,
        e_value,
        bit_score: 800.0,
        num_ident: 400,
        query_frame: 0,
        query_length: 400,
        q_idx: 0,
        s_idx: 0,
        raw_score: 2000,
        sort_query_offset: 0,
        sort_query_end: 400,
        sort_subject_offset: 0,
        sort_subject_end: 400,
        has_sort_offsets: true,
        gap_info: None,
        num_positives: 400,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1186
// The sorts compare the Seq-align's E-values: below 1e-180 both are 0.0, so `0.0 < 0.0` is false
// and the order stays (NCBI 2.17.0 `blastp -comp_based_stats 0 -sorthits 4` on a query and two
// subjects, the query itself and the query between 800 letters on each side, keeps the second
// subject, of the larger E-value, first: case d1.blastp.h4 of line RG T1).
#[test]
fn the_sorts_compare_the_seqalign_s_e_values() {
    assert_eq!(HspScores::of(&pairwise_hit(1e-181)).evalue, 0.0);
    assert_eq!(HspScores::of(&pairwise_hit(1e-180)).evalue, 1e-180);
    assert_eq!(HspScores::of(&pairwise_hit(2e-3)).evalue, 2e-3);
    // Equal coverage and scores, the larger E-value first (the search's order).
    let worse = HspScores::of(&pairwise_hit(1e-200));
    let better = HspScores::of(&pairwise_hit(1e-250));
    let hits = vec![vec![worse], vec![better]];
    assert_eq!(sorted(by(Some(4), None), false, &hits).hits, vec![0, 1]);
    // An E-value at 1e-180 or above still decides.
    let kept = HspScores::of(&pairwise_hit(1e-180));
    let hits = vec![vec![kept], vec![better]];
    assert_eq!(sorted(by(Some(4), None), false, &hits).hits, vec![1, 0]);
    // The HSP sorts' ties on equal starts and identities alike.
    let hsps = vec![vec![worse, better]];
    for hsp_sort in [2, 3, 4] {
        assert_eq!(
            sorted(by(None, Some(hsp_sort)), false, &hsps).hsps,
            vec![vec![0, 1]],
            "-sorthsps {hsp_sort}"
        );
    }
}

// Item bf-nobioseq-shape F1: `GivenScores::scores`, the one reader of an HSP's values for the
// report, gives the HSP's row's values with the ranges of the rows and the `seq_` scores that an
// archive gives of it by its index: a row's range only where one is given, nothing where the
// index has none, and no lookup of the index where nothing is given (every search).
#[test]
fn given_scores_replace_only_what_an_archive_gives() {
    let hit = pairwise_hit(2e-3);
    let own = HspScores::of(&hit);
    assert_eq!(
        GivenScores::NONE.scores(&hit, || unreachable!("no lookup")),
        own
    );
    let ranges = [(1, [Some((1, 410)), None]), (3, [None, Some((5, 9))])];
    let seq = [(1, [1e-5, 90.0]), (2, [2e-5, 80.0])];
    let given = GivenScores {
        seq_scores: &seq,
        row_ranges: &ranges,
        dense_diags: false,
    };
    let at = |index: Option<usize>| given.scores(&hit, || index);
    assert_eq!(at(None), own);
    assert_eq!(at(Some(0)), own);
    assert_eq!(at(Some(4)), own);
    let one = at(Some(1));
    assert_eq!(
        (one.query_from, one.query_to_open, one.query_sort_start),
        (0, 410, 0)
    );
    assert_eq!(one.subject_sort_start, own.subject_sort_start);
    assert_eq!((one.seq_evalue, one.seq_percent_identity), (1e-5, 90.0));
    assert_eq!(at(Some(2)), own.with_seq_scores(Some([2e-5, 80.0])));
    let three = at(Some(3));
    assert_eq!(
        (three.query_from, three.query_to_open),
        (own.query_from, own.query_to_open)
    );
    assert_eq!(three.subject_sort_start, 4);
    let only_ranges = GivenScores {
        seq_scores: &[],
        row_ranges: &ranges,
        dense_diags: false,
    };
    assert_eq!(only_ranges.scores(&hit, || Some(1)).seq_evalue, -1.0);
}

// Item bf-nobioseq-shape F1: the readers of a report row's values (the sorts, the models of
// their reads, the description table's columns) read them through `GivenScores::scores`, so that
// what an archive gives of an HSP reaches each; none calls `HspScores::of` itself
// (`blast_formatter`'s models of the sorted reads read the Seq-align itself, `SortValues`).
#[test]
fn the_report_reads_hsp_values_through_the_given_scores() {
    let path = "HspScores::of";
    for (file, text) in [
        (
            "report/x_pairwise_par.rs",
            include_str!("x_pairwise_par.rs"),
        ),
        ("report/pairwise.rs", include_str!("pairwise.rs")),
        (
            "report/subject_scores.rs",
            include_str!("subject_scores.rs"),
        ),
        (
            "blast_formatter/pairwise.rs",
            include_str!("../blast_formatter/pairwise.rs"),
        ),
    ] {
        for line in text
            .lines()
            .filter(|line| !line.trim_start().starts_with("//"))
        {
            for (at, _) in line.match_indices(path) {
                let next = line[at + path.len()..].chars().next();
                assert!(
                    next.is_some_and(|c| c.is_alphanumeric() || c == '_'),
                    "{file}: {line}"
                );
            }
        }
    }
}

#[test]
fn hsp_sorts_apply_to_every_hit() {
    let hit = vec![
        hsp(10.0, 1e-1, 5, 10, (50, 59), 7),
        hsp(30.0, 1e-5, 9, 10, (5, 14), 90),
        hsp(20.0, 1e-3, 8, 10, (5, 14), 3),
    ];
    let hits = vec![hit.clone(), hit];
    assert_eq!(
        sorted(by(None, Some(1)), false, &hits).hsps,
        vec![vec![1, 2, 0]; 2]
    );
    // Equal query starts: the lower E-value.
    assert_eq!(
        sorted(by(None, Some(2)), false, &hits).hsps,
        vec![vec![1, 2, 0]; 2]
    );
    assert_eq!(
        sorted(by(None, Some(3)), false, &hits).hsps,
        vec![vec![1, 2, 0]; 2]
    );
    assert_eq!(
        sorted(by(Some(0), Some(4)), false, &hits).hsps,
        vec![vec![2, 0, 1]; 2]
    );
    // The hits keep their order.
    assert_eq!(sorted(by(None, Some(4)), false, &hits).hits, vec![0, 1]);
}

/// The fields of a line of `list_sort_calls.txt`: the list's length, the answers, the calls (the
/// input positions of the comparator's first and second elements) and the order after the sort.
type ObservedSort = (usize, Vec<bool>, Vec<(usize, usize)>, Vec<usize>);

fn observed_sort(line: &str) -> ObservedSort {
    let fields: Vec<&str> = line.split(' ').collect();
    let (n, answers, calls, order) = match fields[0] {
        "T" => (fields[1], fields[2], fields[3], fields[4]),
        "R" => (fields[2], fields[4], fields[5], fields[6]),
        kind => panic!("a line of kind {kind}: {line}"),
    };
    let split = |field: &str| -> Vec<String> {
        if field == "-" {
            Vec::new()
        } else {
            field.split(',').map(str::to_string).collect()
        }
    };
    let answers = if answers == "-" {
        Vec::new()
    } else {
        answers.bytes().map(|answer| answer == b'1').collect()
    };
    let calls = split(calls)
        .iter()
        .map(|call| {
            let (first, second) = call.split_once(':').unwrap();
            (first.parse().unwrap(), second.parse().unwrap())
        })
        .collect();
    let order = split(order).iter().map(|k| k.parse().unwrap()).collect();
    (n.parse().unwrap(), answers, calls, order)
}

// For each recorded sequence of answers (every one for lists of 0 to 5 elements, and random ones
// for lists of 6 to 257 elements), `list_sort` hands the comparator the elements that g++ 13's
// `std::list::sort` handed it, in the same argument order and sequence, and leaves the same order.
#[test]
fn list_sort_calls_as_observed() {
    let records = include_str!("../../tests/unit/list_sort_observed/list_sort_calls.txt");
    let (mut lists, mut all_calls) = (0, 0);
    for line in records.lines() {
        let (n, answers, calls, order) = observed_sort(line);
        assert_eq!(answers.len(), calls.len(), "{line}");
        let mut list: Vec<usize> = (0..n).collect();
        let mut asked = Vec::new();
        list_sort(&mut list, |&first, &second| {
            asked.push((first, second));
            answers[asked.len() - 1]
        });
        assert_eq!(asked, calls, "{line}");
        assert_eq!(list, order, "{line}");
        lists += 1;
        all_calls += calls.len();
    }
    assert_eq!((lists, all_calls), (182, 7563));
}

// NCBI BLAST+ 2.17.0 (blastp -threshold 9 -comp_based_stats 0 -seg no, outfmt 0 -sorthsps 3)
// printed one subject's HSPs of 100 % (E-value 2e-14), 51 % (2e-13), 0 % (2e-06) and 80 % (3e-04)
// in that order, the order without -sorthsps. SortHspByPercentIdentityDescending compares the
// HSP without identities with every HSP by E-value, so it orders these four in a cycle (80 %
// before 51 % by ratio, 51 % before 0 % and 0 % before 80 % by E-value), and the order is the one
// that the calls of the list sort give.
#[test]
fn hsps_in_a_cycle_take_the_order_of_ncbi_s_calls() {
    let hsps = vec![
        hsp(55.5, 2e-14, 26, 26, (0, 25), 0),
        hsp(53.1, 2e-13, 20, 39, (30, 68), 30),
        hsp(32.3, 2e-6, 0, 24, (70, 93), 70),
        hsp(25.8, 3e-4, 8, 10, (100, 109), 100),
    ];
    let hits = vec![hsps];
    assert_eq!(
        sorted(by(None, Some(3)), false, &hits).hsps,
        vec![vec![0, 1, 2, 3]]
    );
    assert_eq!(
        sorted(by(Some(3), Some(3)), false, &hits).hsps,
        vec![vec![0, 1, 2, 3]]
    );
}

// NCBI BLAST+ 2.17.0 (the same options, -sorthits 3) printed the subjects of 100 % (E-value
// 3e-16), 0 % (6e-08) and 80 % (1e-05) in that order: a hit of 0 % ties with every hit
// (SortHitByPercentIdentityDescendingEx compares its E-values of -1), while 80 % goes after 100 %,
// so the order is the one that the calls of the list sort give.
#[test]
fn a_hit_of_zero_percent_takes_the_order_of_ncbi_s_calls() {
    let hits = vec![
        vec![hsp(55.5, 3e-16, 26, 26, (0, 25), 0)],
        vec![hsp(32.3, 6e-8, 0, 24, (70, 93), 0)],
        vec![hsp(25.8, 1e-5, 8, 10, (100, 109), 0)],
    ];
    assert_eq!(sorted(by(Some(3), None), false, &hits).hits, vec![0, 1, 2]);
}

// NCBI BLAST+ 2.17.0 (the same options) printed one subject's HSPs of 51 % (E-value 5e-14), 0 %
// (1e-06) and 80 % (2e-04), in that E-value order, as 80 %, 51 %, 0 % with -sorthsps 3, and three
// subjects of one such HSP each (E-values 3e-15, 8e-08, 2e-05) as 80 %, 51 %, 0 % with -sorthits
// 3. Both lists are cycles of the comparator that the list sort's calls move: a stable sort by the
// comparator, or a merge in another order, leaves another order.
#[test]
fn cycles_move_as_ncbi_s_calls_move_them() {
    let hsps = vec![
        hsp(53.1, 5e-14, 20, 39, (30, 68), 0),
        hsp(32.3, 1e-6, 0, 24, (70, 93), 77),
        hsp(25.8, 2e-4, 8, 10, (100, 109), 132),
    ];
    assert_eq!(
        sorted(by(None, Some(3)), false, &[hsps]).hsps,
        vec![vec![2, 0, 1]]
    );
    let hits = vec![
        vec![hsp(53.1, 3e-15, 20, 39, (30, 68), 0)],
        vec![hsp(32.3, 8e-8, 0, 24, (70, 93), 0)],
        vec![hsp(25.8, 2e-5, 8, 10, (100, 109), 0)],
    ];
    assert_eq!(sorted(by(Some(3), None), false, &hits).hits, vec![2, 0, 1]);
}

// Two more cycles of SortHspByPercentIdentityDescending (HSPs in E-value order, one without
// identities), in the orders that g++ 13's std::list::sort leaves them.
#[test]
fn hsp_cycles_take_the_order_of_the_list_sort_s_calls() {
    let first = vec![
        hsp(100.0, 1e-20, 7, 30, (0, 29), 0),
        hsp(90.0, 1e-14, 0, 30, (40, 69), 40),
        hsp(80.0, 1e-10, 4, 10, (80, 89), 80),
    ];
    let second = vec![
        hsp(80.0, 1e-5, 0, 20, (0, 19), 0),
        hsp(90.0, 1e-20, 7, 10, (30, 39), 30),
        hsp(70.0, 1e-3, 29, 30, (50, 79), 50),
    ];
    assert_eq!(
        sorted(by(None, Some(3)), false, &[first, second]).hsps,
        vec![vec![2, 0, 1], vec![2, 1, 0]]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
/// The first unconverted HSP whose alignment length a sort reads (`SortedHits::unconverted_read`),
/// as NCBI BLAST+ 2.17.0 throws its conversion error (crafted TBLASTX archives, line RG-F3 4C12):
/// the hit sort by percent identity first compares the second hit with the first one, sorting the
/// second hit's HSPs first; the HSP sort by percent identity reads `info1` (the later HSP) first;
/// the sorts by score, total score and query coverage read no length.
#[test]
fn sort_reads_unconverted_lengths_in_ncbis_call_order() {
    let unconverted = |bits: f64, from: u64| HspScores {
        unconverted: true,
        ..hsp(bits, 1e-5, 10, 0, (from, from + 30), 0)
    };
    let three = vec![
        vec![unconverted(96.8, 0)],
        vec![unconverted(93.2, 40)],
        vec![unconverted(18.0, 80)],
    ];
    for hits in [Some(1), Some(2), Some(4)] {
        assert_eq!(sorted(by(hits, None), true, &three).unconverted_read, None);
    }
    assert_eq!(
        sorted(by(Some(3), None), true, &three).unconverted_read,
        Some((1, 0, FailedRead::Length))
    );
    assert_eq!(
        sorted(by(Some(3), Some(3)), true, &three).unconverted_read,
        Some((1, 0, FailedRead::Length))
    );
    // One HSP per hit: the HSP sort compares nothing.
    assert_eq!(
        sorted(by(None, Some(3)), true, &three).unconverted_read,
        None
    );
    let two_hsps = vec![
        vec![unconverted(96.8, 0), unconverted(93.2, 40)],
        vec![unconverted(18.0, 80)],
    ];
    assert_eq!(
        sorted(by(None, Some(3)), true, &two_hsps).unconverted_read,
        Some((0, 1, FailedRead::Length))
    );
    // The hit sort by score puts the HSPs by score first; the HSP sort then reads the later one.
    let swapped = vec![
        vec![unconverted(93.2, 40), unconverted(96.8, 0)],
        vec![unconverted(18.0, 80)],
    ];
    assert_eq!(
        sorted(by(Some(1), Some(3)), true, &swapped).unconverted_read,
        Some((0, 0, FailedRead::Length))
    );
    assert_eq!(
        sorted(by(None, Some(1)), true, &swapped).unconverted_read,
        None
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1563-1590
/// The first HSP whose `seq_` scores do not read (`HspScores::unread_table`) that the hit sort by
/// percent identity reads as its hit's first (`FailedRead::Scores`), as NCBI BLAST+ 2.17.0 throws
/// there (line WQA item D43, review r6a's L1: `-sorthits 3` on in/d43_ev2nd_s2.asn ends with an
/// invalid archive, on in/d43_ev2nd_s1.asn and in/d43_ev2nd_s3.asn it does not): the second hit,
/// compared with the first, puts its HSP of the highest identity first; the third hit, compared
/// with it next, reads that HSP. An HSP that is never a hit's first, and the other sorts, read none.
#[test]
fn percent_identity_hit_sort_reads_the_seq_scores_of_each_compared_first() {
    let unread = |mut hsp: HspScores| {
        hsp.unread_table = true;
        hsp
    };
    let hits = |second: [HspScores; 3]| {
        vec![
            vec![hsp(50.0, 1e-5, 10, 20, (0, 19), 0)],
            second.to_vec(),
            vec![hsp(30.0, 1e-3, 18, 20, (60, 79), 0)],
        ]
    };
    let low = hsp(40.0, 1e-4, 10, 20, (20, 39), 0);
    let high = hsp(60.0, 1e-6, 19, 20, (40, 59), 0);
    let lowest = hsp(20.0, 1e-2, 5, 20, (80, 99), 0);
    assert_eq!(
        sorted(by(Some(3), None), false, &hits([low, unread(high), lowest])).unconverted_read,
        Some((1, 1, FailedRead::Scores))
    );
    assert_eq!(
        sorted(by(Some(3), None), false, &hits([unread(low), high, lowest])).unconverted_read,
        Some((1, 0, FailedRead::Scores))
    );
    assert_eq!(
        sorted(by(Some(3), None), false, &hits([low, high, unread(lowest)])).unconverted_read,
        None
    );
    for sort in [by(Some(1), None), by(Some(2), Some(3)), by(None, Some(1))] {
        assert_eq!(
            sorted(sort, false, &hits([unread(low), unread(high), lowest])).unconverted_read,
            None
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1562-1594
/// The hit sort by percent identity compares the `seq_percent_identity` of each hit's first HSP
/// (`HspScores::seq_percent_identity`), and equal ones by their `seq_evalue`, as NCBI BLAST+ 2.17.0
/// orders a BLAST archive's subjects by them (line WQA item D64: `-sorthits 3` on bx_subj.asn with
/// them on each subject's first Seq-align, pi_up, pi_down, pi_tie_ev); it sorts no hit's HSPs
/// then. Where either is below 0 (none read: -1), it sorts both hits' HSPs by identity and
/// compares the identities it computes.
#[test]
fn percent_identity_hit_sort_compares_the_seq_scores_of_each_first() {
    // Each hit's first HSP has the lower identity, its second the higher.
    let hit = |bits: f64, seq: Option<[f64; 2]>| {
        vec![
            hsp(bits, 1e-5, 10, 20, (0, 19), 0).with_seq_scores(seq),
            hsp(bits, 1e-5, 19, 20, (20, 39), 0),
        ]
    };
    let order = |hits: &[Vec<HspScores>]| {
        let sorted = sorted(by(Some(3), None), false, hits);
        (sorted.hits, sorted.hsps)
    };
    let given = |percents: [f64; 3], evalues: [f64; 3]| {
        (0..3)
            .map(|i| hit(50.0, Some([evalues[i], percents[i]])))
            .collect::<Vec<_>>()
    };
    let kept = vec![vec![0, 1]; 3];
    // pi_up: 10, 20, 30; pi_down: 30, 20, 10; pi_tie_ev: 50 each, E-values 3, 2, 1.
    assert_eq!(
        order(&given([10.0, 20.0, 30.0], [-1.0; 3])),
        (vec![2, 1, 0], kept.clone())
    );
    assert_eq!(
        order(&given([30.0, 20.0, 10.0], [-1.0; 3])),
        (vec![0, 1, 2], kept.clone())
    );
    assert_eq!(
        order(&given([50.0; 3], [3.0, 2.0, 1.0])),
        (vec![2, 1, 0], kept.clone())
    );
    // None read: the HSPs are sorted by identity and the hits compared by the computed ones.
    let none = vec![hit(50.0, None), hit(40.0, None)];
    assert_eq!(order(&none), (vec![0, 1], vec![vec![1, 0]; 2]));
    // One hit's first has none: both hits' HSPs are sorted and both identities computed (the
    // given 100 of the first hit is not compared with the second's computed 100).
    let full = vec![
        hsp(40.0, 1e-5, 20, 20, (40, 59), 0),
        hsp(40.0, 1e-5, 20, 20, (60, 79), 0),
    ];
    let one = vec![hit(50.0, Some([-1.0, 100.0])), full];
    assert_eq!(order(&one), (vec![1, 0], vec![vec![1, 0], vec![0, 1]]));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1403-1458
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
/// The first row whose range a sort reads where `GetSeqRange` throws (`HspScores::unread_rows`,
/// `SortedHits::unconverted_read`), as NCBI BLAST+ 2.17.0 throws that range's error (crafted
/// archives, line RG-F3 4C14): the hit sort by query coverage reads the query rows of every HSP of
/// the later hit, then of the earlier one; the HSP sort by query start reads row 0 of the later
/// HSP, then of the earlier one, and the HSP sort by subject start row 1; the other sorts read no
/// range.
#[test]
fn sort_reads_unread_ranges_in_ncbis_call_order() {
    let fine = |from: u64| hsp(50.0, 1e-5, 10, 31, (from, from + 30), from);
    let unread = |row: usize, from: u64| {
        let mut scores = fine(from);
        scores.unread_rows[row] = true;
        scores
    };
    let hits = vec![
        vec![unread(0, 0)],
        vec![fine(40), unread(0, 60)],
        vec![fine(80)],
    ];
    assert_eq!(
        sorted(by(Some(4), None), false, &hits).unconverted_read,
        Some((1, 1, FailedRead::Range(0)))
    );
    let subject_rows = vec![vec![unread(1, 0)], vec![unread(1, 40)]];
    assert_eq!(
        sorted(by(Some(4), None), false, &subject_rows).unconverted_read,
        None
    );
    let query_rows = vec![vec![unread(0, 0), unread(0, 40)]];
    assert_eq!(
        sorted(by(None, Some(2)), false, &query_rows).unconverted_read,
        Some((0, 1, FailedRead::Range(0)))
    );
    assert_eq!(
        sorted(by(None, Some(4)), false, &query_rows).unconverted_read,
        None
    );
    let subject_first = vec![vec![unread(1, 0), fine(40)]];
    assert_eq!(
        sorted(by(None, Some(4)), false, &subject_first).unconverted_read,
        Some((0, 0, FailedRead::Range(1)))
    );
    // One HSP per hit: the HSP sorts compare nothing.
    assert_eq!(
        sorted(by(None, Some(2)), false, &hits[..1]).unconverted_read,
        None
    );
    for (hit_sort, hsp_sort) in [(Some(1), Some(1)), (Some(2), Some(3)), (Some(3), None)] {
        assert_eq!(
            sorted(by(hit_sort, hsp_sort), false, &hits).unconverted_read,
            None
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1458
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1622
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4330-4340
/// The first HSP whose scores do not read (`HspScores::unread_scores`) that a comparator reads by
/// `GetAlnScores` (`FailedRead::AlnScores`), where NCBI BLAST+ 2.17.0 throws (line WQA item D63:
/// `-sorthits 1` and `-sorthsps 1` on an archive whose Seq-align has an integer bit_score end
/// with an invalid archive after the query's `Query=` block): the sorts by score and by percent
/// identity read every HSP they compare, the hit sort by query coverage the first HSPs of hits
/// of equal coverage, the HSP sorts by start the HSPs of equal starts; an HSP that no comparison
/// reaches is not read.
#[test]
fn sorts_read_unread_scores_where_ncbi_reads_them() {
    let unread = |mut hsp: HspScores| {
        hsp.unread_scores = true;
        hsp
    };
    let a = hsp(50.0, 1e-5, 10, 20, (0, 19), 0);
    let b = hsp(40.0, 1e-4, 12, 20, (20, 39), 20);
    let c = hsp(30.0, 1e-3, 15, 30, (40, 69), 40);
    // One HSP per hit; the second hit's does not read. By query coverage the first two hits
    // (20 letters each) tie and read their first HSPs' E-values.
    let hits = vec![vec![a], vec![unread(b)], vec![c]];
    for hit_sort in [1, 2, 3, 4] {
        assert_eq!(
            sorted(by(Some(hit_sort), None), false, &hits).unconverted_read,
            Some((1, 0, FailedRead::AlnScores))
        );
    }
    let covered = vec![vec![a], vec![unread(c)]];
    assert_eq!(
        sorted(by(Some(4), None), false, &covered).unconverted_read,
        None
    );
    // Two HSPs of one hit; the second does not read. The sorts by start read the E-values of
    // equal starts only.
    let same_start = hsp(40.0, 1e-4, 12, 20, (0, 19), 0);
    for hsp_sort in [1, 2, 3, 4] {
        let reads = matches!(hsp_sort, 1 | 3);
        assert_eq!(
            sorted(by(None, Some(hsp_sort)), false, &[vec![a, unread(b)]]).unconverted_read,
            reads.then_some((0, 1, FailedRead::AlnScores))
        );
        assert_eq!(
            sorted(
                by(None, Some(hsp_sort)),
                false,
                &[vec![a, unread(same_start)]]
            )
            .unconverted_read,
            Some((0, 1, FailedRead::AlnScores))
        );
        // One HSP per hit: the HSP sorts compare nothing.
        assert_eq!(
            sorted(by(None, Some(hsp_sort)), false, &hits).unconverted_read,
            None
        );
    }
}

// Item len0-dd-sort of line RG-KB: an HSP that NCBI stores as a Dense-diag is read with
// `CDense_diag::GetSeqRange`. One of length 0 (NCBI's `blastp -ungapped -window_size 0` HSP of
// query 170..169, subject 24..23) has the empty range in both rows: it sorts at -2 and covers no
// letter, where a Dense-seg of that length reads (start, start - 1). One with letters has the
// values of its ends.
#[test]
fn a_dense_diag_of_length_0_reads_the_empty_range() {
    let mut hit = pairwise_hit(37.0);
    let dense_diags = GivenScores::search(true);
    let read = |hit: &PairwiseHit| dense_diags.scores(hit, || unreachable!("no lookup"));
    for (query, subject) in [((170, 169), (24, 23)), ((1, 0), (1, 0))] {
        (hit.hit.q_start, hit.hit.q_end) = query;
        (hit.hit.s_start, hit.hit.s_end) = subject;
        hit.hit.length = 0;
        let empty = read(&hit);
        assert_eq!((empty.query_sort_start, empty.subject_sort_start), (-2, -2));
        assert_eq!(
            (empty.query_from, empty.query_to_open),
            (u64::from(u32::MAX) - 1, 0)
        );
        assert_eq!(query_coverage([&empty]), 0);
    }
    // The Dense-seg's read of the first.
    let dense_seg = HspScores::of_values(1.0, 1.0, 0, 0, (170, 169), (24, 23));
    assert_eq!(
        (dense_seg.query_sort_start, dense_seg.subject_sort_start),
        (168, 22)
    );
    // With letters, on either strand of the subject: the values of the ends.
    for subject in [(24, 33), (33, 24)] {
        (hit.hit.q_start, hit.hit.q_end) = (161, 170);
        (hit.hit.s_start, hit.hit.s_end) = subject;
        hit.hit.length = 10;
        assert_eq!(
            read(&hit),
            HspScores::of_hit(&hit.hit, hit.seqalign_num_ident)
        );
    }
}
