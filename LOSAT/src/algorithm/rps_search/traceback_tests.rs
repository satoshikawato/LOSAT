use super::*;

fn prelim_list(oid: u32, score: i32) -> BlastpHspList<XPrelimHsp> {
    let hsp = crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp {
        query_start: 0,
        query_end: 10,
        subject_start: 0,
        subject_end: 10,
        gapped_query_start: 0,
        gapped_subject_start: 0,
        raw_score: score,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 100,
        q_idx: 0,
        s_idx: oid,
    };
    BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![XPrelimHsp { hsp, e_value: 0.0 }],
        best_evalue: 0.0,
    }
}

// blast_hspstream.c:676-686 and 196-203 (cited at `stream_lists`): only rpsblast's redo
// reads a query's lists by score; rpstblastn's redo and every traceback without
// composition-based statistics read them by ordinal id, so the last list, whose K the
// batch's first footer may print, is the highest profile.
#[test]
fn the_stream_reads_by_score_only_for_a_protein_querys_redo() {
    let mut prelim = BlastpHitList::new(10);
    for (oid, score) in [(0, 50), (3, 80), (1, 80), (2, 65)] {
        prelim.update(prelim_list(oid, score));
    }
    let oids = |by_score| -> Vec<u32> {
        stream_lists(prelim.clone(), by_score)
            .iter()
            .map(|list| list.oid)
            .collect()
    };
    assert_eq!(oids(true), [3, 1, 2, 0]);
    assert_eq!(oids(false), [0, 1, 2, 3]);
}

// blast_traceback.c:346-354 (cited at `evalue_lengths`, DECISIONS 46): with `isRPS`, `m` is
// the traceback's `stat_length` and `n` the HSP's context of the user query, which the
// shallow copy of the query info turns into the profile's length for context 0 (frame +1).
#[test]
fn a_translated_lists_evalues_read_the_profile_length_for_frame_plus_1_only() {
    // rpsblast: the query's length and the profile's.
    assert_eq!(evalue_lengths(false, 0, 200, 180, 999), (200, 180));
    // rpstblastn: m = stat_length (the frame length of the list's last HSP aligned).
    assert_eq!(evalue_lengths(true, 1, 190, 180, 189), (189, 180));
    for (frame, length) in [(2, 189), (3, 188), (-1, 190), (-2, 189), (-3, 188)] {
        assert_eq!(
            evalue_lengths(true, frame, length, 180, 189),
            (189, length),
            "{frame}"
        );
    }
}

// Line ANONMEM, item ANON-RPSQ: a traced query's hit list leaves with an array of exactly its
// lists (`keep_exact`), in their order; the array it grew in serves the worker's next query
// (`BlastpHitList::on_array`) without a new allocation, emptied of the last query's lists, and the
// next list's values are those of a list built anew.
#[test]
fn a_hit_list_leaves_exact_and_its_array_serves_the_next_query() {
    let list = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: Vec::<BlastpHsp>::new(),
        best_evalue: f64::from(oid),
    };
    let oids = |hit_list: &BlastpHitList| -> Vec<u32> {
        hit_list.hsplist_array[..hit_list.hsplist_count]
            .iter()
            .map(|list| list.oid)
            .collect()
    };
    let state = |hit_list: &BlastpHitList| {
        (
            hit_list.hsplist_count,
            hit_list.hsplist_current,
            hit_list.hsplist_max,
            hit_list.worst_evalue.to_bits(),
            hit_list.low_score,
            oids(hit_list),
        )
    };
    let mut scratch = RpsTraceScratch::default();
    assert_eq!(scratch.lists.capacity(), 0);
    let mut first = BlastpHitList::on_array(500, std::mem::take(&mut scratch.lists));
    for oid in 0..150 {
        first.update(list(oid));
    }
    let before = state(&first);
    // NCBI's growth: 100 lists, then 200.
    assert_eq!(first.hsplist_array.capacity(), 200);
    scratch.keep_exact(&mut first);
    assert_eq!(state(&first), before);
    assert_eq!(first.hsplist_array.len(), 150);
    assert_eq!(first.hsplist_array.capacity(), 150);
    assert!(scratch.lists.is_empty());
    assert_eq!(scratch.lists.capacity(), 200);
    let kept = scratch.lists.as_ptr();
    // The next query: built on the kept array, which holds its 120 lists without growing.
    let mut second = BlastpHitList::on_array(500, std::mem::take(&mut scratch.lists));
    let mut fresh = BlastpHitList::new(500);
    for oid in 0..120 {
        second.update(list(1000 + oid));
        fresh.update(list(1000 + oid));
    }
    assert_eq!(second.hsplist_array.as_ptr(), kept);
    assert_eq!(state(&second), state(&fresh));
    scratch.keep_exact(&mut second);
    assert_eq!(state(&second), state(&fresh));
    assert_eq!(second.hsplist_array.capacity(), 120);
    assert_eq!(scratch.lists.as_ptr(), kept);
    // An array given with lists in it (none in the traceback) is emptied first.
    let stale: Vec<BlastpHspList> = (0..3).map(list).collect();
    let mut third = BlastpHitList::on_array(500, stale);
    assert_eq!((third.hsplist_count, third.hsplist_array.len()), (0, 0));
    third.update(list(7));
    assert_eq!(oids(&third), vec![7]);
    // A list without lists leaves with no array.
    let mut empty = BlastpHitList::on_array(500, std::mem::take(&mut scratch.lists));
    scratch.keep_exact(&mut empty);
    assert_eq!(empty.hsplist_array.capacity(), 0);
    assert_eq!(scratch.lists.as_ptr(), kept);
}
