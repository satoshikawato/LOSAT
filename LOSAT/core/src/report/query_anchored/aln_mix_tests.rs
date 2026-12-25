use super::{Ix, MixMatch, MixSeq};
use std::mem::size_of;

/// The merge's state per match and per sequence stays at or below its size before the exact
/// merge of located queries (usize indices: `MixMatch` 48 bytes, a place of a `match_list` 8,
/// `MixSeq` 136 on a 64-bit target), so that the query-anchored reports (`-outfmt 1` to 4) use
/// no more memory per match than before: `Ix` keeps the indices in 32 bits.
#[test]
fn the_merge_keeps_its_indices_in_32_bits() {
    assert_eq!(size_of::<Option<Ix>>(), 4);
    assert!(size_of::<MixMatch>() <= 40, "{}", size_of::<MixMatch>());
    assert!(size_of::<MixSeq>() <= 120, "{}", size_of::<MixSeq>());
}

/// `Ix` gives back the index it was made of, at both ends of its range.
#[test]
fn ix_keeps_its_index() {
    for index in [0, 1, 4_096, u32::MAX as usize - 1] {
        assert_eq!(Ix::new(index).get(), index);
    }
}

/// An index that does not fit 32 bits stops the merge loudly (the bound at `Ix`).
#[test]
#[should_panic(expected = "fits 32 bits")]
fn ix_refuses_an_index_beyond_32_bits() {
    let _ = Ix::new(u32::MAX as usize);
}
