use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-510,566-573
#[test]
fn first_hit_compares_in_the_unsigned_coordinates_of_its_batch() {
    assert!(crosses_context(19, 4, 16));
    assert!(!crosses_context(19, 3, 16));
    assert!(!crosses_context(1, 3, 1));
    for batch in [0, 1, 5, 50, 65_535] {
        for local in 0..48 {
            for start in 0..=local {
                for distance in [1, 2, 3, 5, 11, 39, 40] {
                    let q = batch + local;
                    let adjusted = batch_context_distance(q, distance, batch);
                    assert_eq!(
                        crosses_context(q as u32, adjusted, (batch + start) as u32),
                        ((local - distance) as u32) < start as u32
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
// A second implementation for comparison with the shared scalar test.
// It explicitly tracks the flag and previous position in separate fields.
fn reference(
    entry: &mut (i32, bool),
    s: i32,
    offset: i32,
    window: i32,
    word: i32,
) -> Option<(i32, i32)> {
    let here = s.wrapping_add(offset);
    if entry.1 {
        if here >= entry.0 {
            *entry = (here, false);
        }
    } else {
        let diff = here.wrapping_sub(entry.0);
        if diff >= window {
            entry.0 = here;
        } else if diff >= word {
            return Some((s.wrapping_sub(diff), diff));
        }
    }
    None
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552,596-606
#[test]
fn signed_two_hit_updates_preserve_candidates_and_the_cell_after_every_word() {
    for (word, window) in [(2, 40), (3, 4), (3, 40), (5, 40), (6, 6)] {
        for offset in [0, window, (1 << 29) - 1, i32::MAX - 8] {
            let mut expected = (-window, false);
            let mut actual = expected;
            for s in [-4, 0, 1, 2, 3, 7, 12, 20, 55, 61, 75, 121, 118, 160, 165] {
                let pair = reference(&mut expected, s, offset, window, word);
                assert_eq!(x_test_hit(&mut actual, s, offset, window, word), pair);
                assert_eq!(actual, expected);
                if pair.is_some() {
                    let right = s % 2 == 0;
                    let end = s + 7;
                    expected = if right {
                        ((end - (word - 1)).wrapping_add(offset), true)
                    } else {
                        (s.wrapping_add(offset), false)
                    };
                    actual = TwoHit::new(s, offset, word).next(right, end);
                    assert_eq!(actual, expected);
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:596-606
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
#[test]
fn packed_extension_end_matches_the_two_separate_bitfield_stores() {
    for word in [2, 3, 5] {
        for offset in [0, 40, (1 << 30) - 1, i32::MAX] {
            for end in [-1i32, 0, 3, 100, i32::MAX] {
                for right in [false, true] {
                    let mut expected = DiagStruct::clear(40);
                    let mut actual = expected;
                    let last = if right { end - (word - 1) } else { 17 };
                    expected.set_flag(u32::from(right));
                    expected.set_last_hit(last.wrapping_add(offset));
                    TwoHit::new(17, offset, word).finish(&mut actual, right, end);
                    assert_eq!(actual, expected);
                }
            }
        }
    }
}
