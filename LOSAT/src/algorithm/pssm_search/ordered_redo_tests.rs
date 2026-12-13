use super::*;

#[test]
fn visit_proof_respects_stretch_threshold_and_nan() {
    for threshold in [1, 3, 16, 500] {
        let mut heap = BlastCompoHeap::new(threshold, 0.005);
        for index in [0, 1, 2, 3, 15, 16, 499, 500, 1024] {
            for n in [0, index / 2, index] {
                heap.n = n;
                for worst in [0.0, 0.005, 0.05, f64::NAN] {
                    heap.worst_evalue = worst;
                    for value in [0.0, 0.025, 0.0251, f64::INFINITY, f64::NAN] {
                        let stopped = early_termination(value, std::slice::from_ref(&heap));
                        assert!(!must_visit(&heap, index, value) || !stopped);
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:788-800
#[test]
fn both_preliminary_layouts_replace_the_previous_subject_in_order() {
    let first = BlastpHsp::from_hit(crate::common::Hit {
        identity: 0.0,
        length: 7,
        mismatch: 0,
        gapopen: 0,
        q_start: 6,
        q_end: 12,
        s_start: 11,
        s_end: 17,
        e_value: 1e-5,
        bit_score: 10.0,
        num_ident: 7,
        query_frame: 0,
        query_length: 30,
        q_idx: 0,
        s_idx: 9,
        raw_score: 23,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 7,
    });
    let mut second = first.clone();
    second.raw_score = 17;
    let mut expanded = Vec::with_capacity(2);
    let allocation = expanded.as_ptr();
    Preliminary::Full(&[first, second]).expand(&mut expanded);
    assert_eq!(expanded.len(), 2);
    assert_eq!(expanded[0].query_start, 5);
    assert_eq!(expanded[0].subject_start, 10);
    assert_eq!(expanded[0].raw_score, 23);
    assert_eq!(expanded[1].raw_score, 17);
    let shorter = XPrelimHsp {
        hsp: expanded[1],
        e_value: 0.02,
    };
    Preliminary::Compact(&[shorter]).expand(&mut expanded);
    assert_eq!(expanded.len(), 1);
    assert_eq!(expanded[0].raw_score, 17);
    Preliminary::Full(&[]).expand(&mut expanded);
    assert!(expanded.is_empty());
    assert_eq!(expanded.as_ptr(), allocation);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3705-3720
// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/compo_heap.c:81-97,257-284
#[test]
fn heap_commit_preserves_score_and_oid_ties() {
    let mut heap = BlastCompoHeap::new(1, 0.005);
    for (oid, score) in [(5, 20), (9, 21), (7, 21), (1, 19), (3, 21)] {
        let list = BlastpHspList {
            oid,
            query_index: 0,
            hsps: Vec::new(),
            best_evalue: 0.01,
        };
        commit_redo(&mut heap, oid, (list, score, 0.01));
    }
    assert_eq!(heap.n, 1);
    let root = &heap.heap_array.as_ref().unwrap()[1];
    assert_eq!(root.subject_index, 9);
    assert_eq!(root.best_score, 21);
}
