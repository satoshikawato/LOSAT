use super::*;
use crate::blastinput::app::{FormatChoice, ReportFormat};
use crate::report::archive::options::RequestKind;
use crate::report::tabular::TabularSpec;

fn spec(fields: &str) -> TabularSpec {
    TabularSpec::of_app(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        },
        RequestKind::Blastn,
    )
    .expect("valid custom spec")
}

#[test]
fn tabular_exception_matches_ncbi_field_classification() {
    // Fields outside opens_counts do not throw.
    assert!(tabular_exception(&spec("qseqid sseqid evalue bitscore score"), 200).is_none());
    assert!(tabular_exception(&spec("qseqid sseqid qcovs qcovhsp qcovus"), 200).is_none());
    assert!(tabular_exception(&spec("qseqid sseqid frames"), 200).is_none());
    assert!(tabular_exception(&spec("qseqid sseqid nident"), 0).is_none());

    // Subject-only fields inside opens_counts do not throw.
    assert!(tabular_exception(&spec("qseqid sseqid sstart send sstrand sframe"), 200).is_none());
    assert!(tabular_exception(&spec("qseqid sseqid nident"), 200).is_none());
    assert!(tabular_exception(&spec("qseqid sseqid nident sframe"), 200).is_none());

    let check = |field: &str, line: u32, prefix: &[u8]| {
        let exc = tabular_exception(&spec(&format!("qseqid sseqid {field}")), 200).expect(field);
        assert_eq!(exc.site().line, line, "field {field}");
        assert!(exc.get_msg().starts_with(prefix), "field {field}");
    };

    // Length/gap/mismatch/percent fields throw x_GetSeqRightSeg (alnmap.cpp:753).
    for f in ["length", "gaps", "mismatch", "ppos", "pident", "gapopen"] {
        check(f, 753, b"CAlnVec::x_GetSeqRightSeg()");
    }

    // Query/row/frame fields inside opens_counts throw x_GetSeqLeftSeg (alnmap.cpp:732).
    for f in [
        "qstart",
        "qend",
        "qframe",
        "qseq",
        "sseq",
        "positive",
        "btop",
        "sstart frames",
        "nident frames",
    ] {
        check(f, 732, b"CAlnVec::x_GetSeqLeftSeg()");
    }

    // Standard outfmt 6 throws alnmap.cpp:753.
    let std_spec = TabularSpec::std(false);
    let exc = tabular_exception(std_spec, 200).expect("std");
    assert_eq!(exc.site().line, 753);
}

#[test]
fn non_empty_record_query_range_handles_wrapping() {
    let mut hsp = BlastnHsp {
        identity: 100.0,
        length: 200,
        mismatch: 0,
        gapopen: 0,
        q_start: 0,
        q_end: 0,
        s_start: 1,
        s_end: 200,
        e_value: 0.0,
        bit_score: 367.0,
        num_ident: 200,
        query_frame: 1,
        query_length: 300,
        q_idx: 0,
        s_idx: 0,
        raw_score: 400,
        internal_q_offset_0: -702,
        internal_q_end_0: -502,
        internal_s_offset_0: 0,
        internal_s_end_0: 200,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: 0,
    };
    // -702..=-503 does not cross 0 in u32: non-empty with length 200.
    assert_eq!(
        non_empty_record_query_range(&hsp, 0, true),
        Some((4294966594, 4294966793))
    );
    // Shifted by 701 -> start = -1, len = 200 -> wraps across 0 in u32: empty!
    assert_eq!(non_empty_record_query_range(&hsp, 701, true), None);
    // Shifted by 702 -> start = 0, len = 200: normal 0..=199.
    assert_eq!(
        non_empty_record_query_range(&hsp, 702, true),
        Some((0, 199))
    );
    // Exactly touching u32::MAX (start = -200, len = 200 -> to = u32::MAX, to_open wraps to 0): empty!
    hsp.internal_q_offset_0 = -200;
    hsp.internal_q_end_0 = 0;
    assert_eq!(non_empty_record_query_range(&hsp, 0, true), None);
}

#[test]
fn blastn_hsp_scores_handles_left_of_record_and_wrapping() {
    let hsp = BlastnHsp {
        identity: 100.0,
        length: 200,
        mismatch: 0,
        gapopen: 0,
        q_start: 0,
        q_end: 0,
        s_start: 10,
        s_end: 209,
        e_value: 1e-50,
        bit_score: 367.0,
        num_ident: 200,
        query_frame: 1,
        query_length: 300,
        q_idx: 0,
        s_idx: 0,
        raw_score: 400,
        internal_q_offset_0: -1202,
        internal_q_end_0: -1002,
        internal_s_offset_0: 9,
        internal_s_end_0: 209,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: 0,
    };
    let s0 = blastn_hsp_scores(&hsp, 0, true);
    assert_eq!(s0.query_from, u64::from((-1202i32) as u32));
    assert_eq!(s0.query_to_open, u64::from((-1002i32) as u32));
    assert_eq!(s0.query_sort_start, -1202);
    assert_eq!(s0.subject_sort_start, 9);

    // Shifting by 1201 yields start = -1, len = 200: range wraps across 0 -> the empty
    // `CRange<TSeqPos>`, which `GetMasterCoverage` swaps to From 2^32 - 2, ToOpen 0, while signed
    // sort start is min(u32::MAX, 198) as i32 == 198.
    let s1 = blastn_hsp_scores(&hsp, 1201, true);
    assert_eq!(
        (s1.query_from, s1.query_to_open),
        (u64::from(u32::MAX - 1), 0)
    );
    assert_eq!(s1.query_sort_start, 198);

    // Shifting by 1205 lifts the ungapped HSP to record start 3 (>= 0), matching shift_to_records
    // (1-based 4..=203 -> 0-based 3..=202, `ToOpen` 203).
    let s2 = blastn_hsp_scores(&hsp, 1205, true);
    assert_eq!((s2.query_from, s2.query_to_open), (3, 203));
    assert_eq!(s2.query_sort_start, 3);
}

#[test]
fn list_coverages_throw_matches_qcovs_and_qcovus_per_group() {
    use crate::algorithm::blastn::hsp::BlastnHspList;
    use crate::algorithm::blastn::tabular::{list_coverages, ListCoverage, QueryCoverage};
    use crate::report::tabular::{SubjectCoverage, TabularNeeds};

    let make = |q_off: i32, q_end: i32, s_start: usize, s_end: usize| BlastnHsp {
        identity: 100.0,
        length: (q_end - q_off) as usize,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 100,
        s_start,
        s_end,
        e_value: 1e-20,
        bit_score: 200.0,
        num_ident: (q_end - q_off) as usize,
        query_frame: 1,
        query_length: 300,
        q_idx: 0,
        s_idx: 0,
        raw_score: 200,
        internal_q_offset_0: q_off,
        internal_q_end_0: q_end,
        internal_s_offset_0: s_start - 1,
        internal_s_end_0: s_end,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: 0,
    };
    let list = |hsps: Vec<BlastnHsp>| BlastnHspList {
        oid: 0,
        query_index: 0,
        hsps,
        best_evalue: 1e-20,
    };
    let qcovs = TabularNeeds {
        qcovs: true,
        ..Default::default()
    };
    let qcovus = TabularNeeds {
        qcovus: true,
        ..Default::default()
    };
    let both = TabularNeeds {
        qcovs: true,
        qcovus: true,
        ..Default::default()
    };
    // A gapped search's query of 300 letters at offset 0.
    let coverages = |lists: &[BlastnHspList], groups: &[SubjectCoverage], needs: TabularNeeds| {
        list_coverages(lists, groups, needs, 0, 300, false)
    };
    let thrown_line = |coverage: QueryCoverage| coverage.expect_err("throws").site().line;
    // `qcovus` of query letters 0..=99 (every normal HSP of `make`) in a query of 300.
    let normal = ListCoverage {
        qcovs: -1,
        qcovus: 33,
    };
    let one = [SubjectCoverage::Group(0..1)];

    // One list: a normal HSP first covering subject 1..=200, then a class N HSP over subject
    // 50..=150: qcovs reads every HSP -> throws Dense_seg.cpp:235; qcovus skips the second
    // HSP, whose subject letters the first covers -> does not throw. A query of no letters
    // throws nothing and shows neither coverage.
    let covered = [list(vec![make(0, 200, 1, 200), make(-500, -400, 50, 150)])];
    assert_eq!(thrown_line(coverages(&covered, &one, qcovs)), 235);
    assert_eq!(coverages(&covered, &one, qcovus), Ok(vec![normal]));
    assert_eq!(
        list_coverages(&covered, &one, both, 0, 0, false),
        Ok(vec![ListCoverage::UNSET])
    );

    // A disjoint class N second HSP throws for qcovus too.
    let disjoint = [list(vec![make(0, 200, 1, 200), make(-500, -400, 300, 400)])];
    assert_eq!(thrown_line(coverages(&disjoint, &one, qcovus)), 235);

    // Partially covered B (51..=150) adds its uncovered subject range (101..=150) to
    // `subj_rng_coll`, so class N C (121..=200) is partly covered and goes through `CAlnMap`
    // without calling `GetSeqRange` on row 0 -> does not throw for `qcovus` (still throws for
    // `qcovs`).
    let chained_partial = [list(vec![
        make(0, 100, 1, 100),
        make(100, 200, 51, 150),
        make(-500, -420, 121, 200),
    ])];
    assert!(coverages(&chained_partial, &one, qcovus).is_ok());
    assert_eq!(thrown_line(coverages(&chained_partial, &one, qcovs)), 235);

    // Class N as the first HSP calls `GetSeqRange` on row 0 at once -> throws for `qcovus`.
    let first_class_n = [list(vec![make(-500, -400, 1, 100), make(0, 100, 1, 100)])];
    assert_eq!(thrown_line(coverages(&first_class_n, &one, qcovus)), 235);

    // Two lists of one group (the copies of a record in two databases): the group's HSPs are
    // those of both lists in order, as in NCBI's `InsertSubjectScores`. A second list whose
    // class N HSP lies inside the first list's subject range does not throw for `qcovus`, and
    // both lists' rows show the group's coverage (the second keeps it); `qcovs` throws.
    let group = [SubjectCoverage::Group(0..2), SubjectCoverage::Kept];
    let copies = [
        list(vec![make(0, 200, 1, 200)]),
        list(vec![make(-500, -400, 50, 150)]),
    ];
    assert_eq!(coverages(&copies, &group, qcovus), Ok(vec![normal, normal]));
    assert_eq!(thrown_line(coverages(&copies, &group, qcovs)), 235);
    assert_eq!(thrown_line(coverages(&copies, &group, both)), 235);
    // A later list of the group that forgets the coverage shows `N/A`.
    let forgotten = [SubjectCoverage::Group(0..2), SubjectCoverage::Unset];
    assert_eq!(
        coverages(&copies, &forgotten, qcovus),
        Ok(vec![normal, ListCoverage::UNSET])
    );

    // The second list's class N HSP partly inside the first's subject range: no throw.
    let partial = [
        list(vec![make(0, 200, 1, 200)]),
        list(vec![make(-500, -400, 150, 250)]),
    ];
    assert!(coverages(&partial, &group, qcovus).is_ok());

    // The group's first list starts with a class N HSP -> throws for `qcovus`.
    let first_list_class_n = [
        list(vec![make(-500, -400, 1, 100)]),
        list(vec![make(0, 100, 1, 100)]),
    ];
    assert_eq!(
        thrown_line(coverages(&first_list_class_n, &group, qcovus)),
        235
    );

    // Each list its own group: the second group's class N HSP, outside the first group, is its
    // first HSP -> the pass throws there, after the first group's coverage.
    let own_groups = [SubjectCoverage::Group(0..1), SubjectCoverage::Group(1..2)];
    assert_eq!(thrown_line(coverages(&copies, &own_groups, qcovus)), 235);
    assert_eq!(coverages(&copies[..1], &one, qcovus), Ok(vec![normal]));

    // A query of no letters throws nothing for any group and shows `N/A`.
    assert_eq!(
        list_coverages(&first_list_class_n, &group, both, 0, 0, false),
        Ok(vec![ListCoverage::UNSET, ListCoverage::UNSET])
    );
}
