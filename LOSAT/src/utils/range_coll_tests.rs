use super::*;

fn collection(ranges: &[(u32, u32)]) -> RangeCollection {
    let mut out = RangeCollection::default();
    for &(from, to) in ranges {
        out.combine_with(SeqRange::new(from, to));
    }
    out
}

fn pairs(collection: &RangeCollection) -> Vec<(u32, u32)> {
    collection.0.iter().map(|r| (r.from, r.to())).collect()
}

#[test]
fn range_collection_merges_overlapping_and_touching_ranges() {
    let merged = collection(&[(10, 19), (30, 39), (20, 25), (0, 3)]);
    assert_eq!(pairs(&merged), [(0, 3), (10, 25), (30, 39)]);
    assert_eq!(merged.covered_length(), 4 + 16 + 10);
    let spanning = collection(&[(10, 19), (30, 39), (5, 50)]);
    assert_eq!(pairs(&spanning), [(5, 50)]);
    let zero = collection(&[(5, 9), (0, 4)]);
    assert_eq!(pairs(&zero), [(0, 9)]);
}

// Ranges out of the order of `to_open` (a range whose `to_open` wrapped to 0 after larger
// ones): the positions that `std::lower_bound` returned for them (`observe_lower_bound one`,
// `LOSAT/tests/unit/lower_bound_observed/README.md`). The first five are not the first range
// not less than the value (at 1, 1, 1, 0 and 2). The last two also tell the observed search
// from other searches that give the first five: `slice::partition_point`, for one, returns 3
// for 15.
#[test]
fn lower_bound_of_unordered_ranges_is_the_observed_one() {
    let ranges = |to_opens: &[u32]| {
        RangeCollection(
            to_opens
                .iter()
                .map(|&to_open| SeqRange {
                    from: to_open,
                    to_open,
                })
                .collect(),
        )
    };
    assert_eq!(ranges(&[40, 50, 0, 60]).lower_bound(0, 45), 3);
    assert_eq!(ranges(&[10, 30, 0, 40, 50]).lower_bound(0, 25), 3);
    assert_eq!(ranges(&[10, 30, 0, 40, 50]).lower_bound(1, 25), 3);
    assert_eq!(ranges(&[100, 0, 0, 0, 0, 0, 0, 0]).lower_bound(0, 50), 8);
    assert_eq!(ranges(&[50, 0, 120, 4, 90, 200]).lower_bound(1, 100), 5);
    assert_eq!(ranges(&[0, 0, 10, 20, 0]).lower_bound(0, 5), 2);
    assert_eq!(ranges(&[0, 0, 10, 20, 0]).lower_bound(0, 15), 5);
}

#[test]
fn range_collection_subtracts_as_ncbi() {
    let mut parts = RangeCollection(vec![SeqRange::new(0, 99)]);
    parts.subtract(SeqRange::new(10, 19));
    assert_eq!(pairs(&parts), [(0, 9), (20, 99)]);
    parts.subtract(SeqRange::new(90, 120));
    assert_eq!(pairs(&parts), [(0, 9), (20, 89)]);
    parts.subtract(SeqRange::new(0, 30));
    assert_eq!(pairs(&parts), [(31, 89)]);
    parts.subtract(SeqRange::new(0, 200));
    assert!(parts.0.is_empty());
    // A subject's ranges past 2^32 (line RG-D2 item ls): the parts of their values, not of the
    // values wrapped to 32 bits (where the second range would meet the first).
    let far = 1u64 << 32;
    let mut parts = RangeCollection(vec![SeqRange::new(far, far + 99)]);
    parts.subtract(SeqRange::new(far + 10, far + 19));
    parts.subtract(SeqRange::new(20, 29));
    let got: Vec<(u64, u64)> = parts.0.iter().map(|r| (r.from, r.to())).collect();
    assert_eq!(got, [(far, far + 9), (far + 20, far + 99)]);
}
