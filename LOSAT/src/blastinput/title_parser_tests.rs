use super::*;
use crate::utils::random_tests::Random;

#[test]
fn has_mods_is_the_first_bracket_pair_with_an_equal_sign() {
    assert!(has_mods(b"a [organism=x] b"));
    assert!(has_mods(b"[a=b]"));
    assert!(has_mods(b"[[a=b]]"));
    assert!(!has_mods(b"a [organism] b [x=y]"));
    assert!(!has_mods(b"a ] [x=y]"));
    assert!(!has_mods(b"a [x=y"));
    assert!(!has_mods(b""));
}

/// `has_mods`, which starts `find_brackets` at the first bracket it searches for, is
/// `find_brackets` from the start of the title, on random titles of brackets, `=` and other bytes
/// across the blocks of the search.
#[test]
fn has_mods_from_the_first_bracket_is_find_brackets_from_the_start() {
    let mut random = Random::xorshift(0x2545_f491_4f6c_dd1d);
    const BYTES: &[u8] = b"[]=ab ";
    for len in 0..300 {
        for round in 0..8 {
            let title: Vec<u8> = (0..len)
                .map(|_| match (round, random.next() % 32) {
                    (0, _) => random.pick(BYTES),
                    (_, 0) => BYTES[random.below(3)],
                    (_, 1) => random.next() as u8,
                    _ => b'a',
                })
                .collect();
            assert_eq!(
                has_mods(&title),
                find_brackets(&title, &mut 0).is_some(),
                "{title:?}"
            );
        }
    }
}
