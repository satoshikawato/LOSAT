use super::SharedLetters;

#[test]
fn a_clone_and_a_range_share_the_buffer() {
    let block = vec![0, 5, 6, 0, 7, 0];
    let at = block.as_ptr();
    let all = SharedLetters::from(block);
    let second = all.range(3..6);
    assert_eq!(all.clone().as_ptr(), at);
    assert_eq!(second.as_ptr(), at.wrapping_add(3));
    assert_eq!(second.as_slice(), [0, 7, 0]);
    assert_eq!(second.range(1..2).as_slice(), [7]);
    assert_eq!(second, SharedLetters::from(vec![0, 7, 0]));
}

#[test]
fn a_write_leaves_the_other_holders_letters() {
    let mut masked = SharedLetters::from(vec![0, 5, 6, 0]);
    let at = masked.as_ptr();
    masked.make_mut()[1] = 4;
    assert_eq!(masked.as_ptr(), at);
    let nomask = masked.clone();
    masked.make_mut()[1..3].fill(21);
    assert_eq!(masked.as_slice(), [0, 21, 21, 0]);
    assert_eq!(nomask.as_slice(), [0, 4, 6, 0]);
}

#[test]
fn only_the_last_holder_takes_the_buffer() {
    let letters = SharedLetters::from(vec![0, 5, 0]);
    let other = letters.clone();
    assert_eq!(letters.into_unshared(), None);
    assert_eq!(other.into_unshared(), Some(vec![0, 5, 0]));
}
