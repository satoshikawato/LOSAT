//! Unit tests of the TSE feature index of `asn_defline`: the Seq-id interner's chains of entries
//! with one hash, and the picks NCBI's scope may take among candidate Bioseqs.

use super::*;

/// Two Local Seq-ids whose FxHashes are equal (rustc-hash 2.1.3): the interner keeps each once and
/// finds both again through the chain of entries with that hash.
#[test]
fn interner_keeps_seq_ids_with_one_hash_apart() {
    let a = ParsedSeqId::Local(ObjectId::Str(b"probe-local-id-1".to_vec()));
    let b = ParsedSeqId::Local(ObjectId::Str(vec![
        0xf4, 0x1a, 0xbf, 0xab, 0xcf, 0x84, 0x0b, 0x06, 0xe7, 0x09, 0xbc, 0xe4, 0xc3, 0xcd, 0x4a,
        0x58,
    ]));
    let hash = |id: &ParsedSeqId| {
        let mut hasher = FxHasher::default();
        id.hash(&mut hasher);
        hasher.finish()
    };
    assert_eq!(
        hash(&a),
        hash(&b),
        "the pair no longer collides: pick another"
    );
    assert_ne!(a, b);
    let mut interner = SeqIdInterner::default();
    let ra = interner.intern(&a);
    let rb = interner.intern(&b);
    assert_ne!(ra, rb);
    assert_eq!(
        interner.same_hash[rb as usize], ra,
        "b's chain goes on to a"
    );
    assert_eq!(interner.same_hash[ra as usize], NO_ID);
    // Found again past the last entry, at the head of the chain and further down it.
    for (id, r) in [(&a, ra), (&b, rb), (&a, ra), (&a, ra), (&b, rb)] {
        assert_eq!(interner.intern(id), r);
    }
    assert_eq!(interner.ids.len(), 2, "each Seq-id is held once");
    assert_eq!(interner.id(ra), &a);
    assert_eq!(interner.id(rb), &b);
}

fn cand(bio: u32, tree: u8, version: Option<i32>) -> Candidate {
    Candidate { bio, tree, version }
}

fn picks(found: Found) -> Vec<Option<u32>> {
    found_picks(found).into_vec()
}

/// PDB Seq-ids have no better version (`IsBetterVersion` is false): two Bioseqs of one tree whose
/// PDB Seq-ids the scope finds alike are both picks; text Seq-ids of one tree keep the best
/// version; candidates of two trees are all picks.
#[test]
fn picks_follow_the_scope_match_loop() {
    assert_eq!(picks(pick_candidate(&[])), vec![None]);
    assert_eq!(picks(pick_candidate(&[cand(3, 7, None)])), vec![Some(3)]);
    assert_eq!(
        picks(pick_candidate(&[cand(1, 7, None), cand(2, 7, None)])),
        vec![Some(1), Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, 2, Some(1)), cand(2, 2, Some(2))])),
        vec![Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, 2, Some(1)), cand(2, 3, Some(2))])),
        vec![Some(1), Some(2)]
    );
    // The same Bioseq twice is one pick.
    assert_eq!(
        picks(pick_candidate(&[cand(4, 2, Some(1)), cand(4, 3, None)])),
        vec![Some(4)]
    );
}

/// Name matches that NCBI may or may not take (`accession_name_match`) add the picks of every
/// subset of their trees: none (here no Bioseq) and each.
#[test]
fn unsure_name_matches_add_both_outcomes() {
    assert_eq!(
        picks(pick_candidate_unsure(&[], &[cand(5, 9, None)])),
        vec![None, Some(5)]
    );
    assert_eq!(
        picks(pick_candidate_unsure(
            &[cand(1, 2, Some(1))],
            &[cand(5, 9, None)]
        )),
        vec![Some(1), Some(5)]
    );
    // Without unsure matches it is `pick_candidate`.
    assert_eq!(
        picks(pick_candidate_unsure(&[cand(1, 2, None)], &[])),
        vec![Some(1)]
    );
}

/// A `seg` ext whose piece is points of three points: the reader keeps the points as numbers of
/// their own, and the sequence map gets one reference of length 1 for each point, in order, after
/// the interval (`CSeqMap` adds each point); points without any point give no reference the
/// walks step into.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1328-1336
#[test]
fn packed_points_make_one_reference_each() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text = "Seq-inst ::= { repr seg, mol aa, length 6, ext seg { int { from 2, to 4, id \
                local str \"a\" }, packed-pnt { strand minus, id local str \"b\", points { 9, \
                3, 7 } }, packed-pnt { id local str \"c\", points { } } } }";
    let (inst, posts) = read_document(text.as_bytes(), named::SEQ_INST, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let inst = inst.unwrap();
    let mut index = TseFeatureIndex::default();
    index.record_bioseq(0, Some(6), &inst);
    let pieces: Vec<(u64, Option<u64>, bool, bool)> = index.map_pieces[&0]
        .iter()
        .map(|p| (p.start, p.len, p.minus, p.empty))
        .collect();
    assert_eq!(
        pieces,
        [
            (2, Some(3), false, false),
            (9, Some(1), true, false),
            (3, Some(1), true, false),
            (7, Some(1), true, false),
            (0, Some(0), false, true),
        ]
    );
    let map = &index.map_pieces[&0];
    assert!(map[1..4].iter().all(|p| p.id == map[1].id) && map[1].id != map[0].id);
    let Some(SegExt::Seg(ids)) = index.seg_ext.get(&0) else {
        panic!("a seg ext");
    };
    // Every Seq-id but that of points without any point.
    assert_eq!(ids.len(), 2);
}
