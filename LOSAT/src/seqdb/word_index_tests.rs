// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1428
// The index must never reject a range whose search would find a word.
use super::*;

const KIND: Scheme = [3, 3, 0, 0];

#[test]
fn unknown_failed_or_partial_never_means_empty() {
    let index = WordIndex::default();
    let range = BlockRange { volume: 1, first: 0, end: 3, first_ordinal: 10 };
    assert!(!index.excludes(range, KIND, |_| false));
    index.record(range, KIND, |w| {
        w.push(42);
        false
    });
    assert!(!index.known(range, KIND));
    index.record(range, KIND, |w| {
        w.push(42);
        true
    });
    assert!(!index.excludes((10, 13), KIND, |v| v == 42));
    assert!(index.excludes(range, KIND, |v| v == 41));
    assert!(!index.excludes((10, 12), KIND, |_| false));
    assert!(!index.excludes((11, 13), KIND, |_| false));
    for i in 0..4 {
        let mut other = KIND;
        other[i] += 1;
        assert!(!index.excludes(range, other, |_| false));
    }
    index.record(range, KIND, |_| panic!("a known span was rebuilt"));
    index.record((7, 7), KIND, |_| true);
    assert!(!index.known((7, 7), KIND));
    assert!(!WordIndex::default().known(range, KIND));
}

#[test]
fn randomized_membership_matches_direct_scan() {
    let index = WordIndex::default();
    let mut seed = 19u64;
    for oid in 0u32..120 {
        let mut raw = Vec::new();
        for _ in 0..oid {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            raw.push((seed >> 12) % 97);
        }
        index.record(oid, KIND, |w| {
            for &key in &raw {
                w.push(key);
            }
            true
        });
        for q in 0..105 {
            assert_eq!(index.excludes(oid, KIND, |k| k == q), !raw.contains(&q));
        }
    }
}

#[test]
fn dense_representation_and_budget_loss_fall_open() {
    let index = WordIndex::default();
    index.record(1u32, KIND, |w| {
        for tag in 0..=MAX_WORDS {
            w.push(2 * tag as u64);
        }
        w.push(MAX_BITMAP as u64 - 1);
        true
    });
    for tag in [0, 62, 64, 2 * MAX_WORDS as u64, MAX_BITMAP as u64 - 1] {
        assert!(!index.excludes(1u32, KIND, |v| v == tag));
    }
    assert!(index.excludes(1u32, KIND, |v| v == 63));
    index.record(2u32, KIND, |w| {
        for tag in 0..=MAX_WORDS {
            w.push(tag as u64);
        }
        w.push(u64::MAX);
        true
    });
    assert!(!index.excludes(2u32, KIND, |_| false));
    index.cache.lock().unwrap().used = BUDGET;
    index.record(3u32, KIND, |_| panic!("over budget"));
    assert!(!index.excludes(3u32, KIND, |_| false));
}

#[test]
fn unpublished_entries_and_competing_writers_are_unavailable() {
    let index = WordIndex::default();
    index.record(3u32, KIND, |w| {
        w.push(17);
        assert!(!index.excludes(3u32, KIND, |_| false));
        index.record(4u32, KIND, |_| panic!("second builder must fall through"));
        true
    });
    assert!(!index.known(4u32, KIND));
    assert!(index.known(3u32, KIND));
}
