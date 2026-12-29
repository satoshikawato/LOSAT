use super::SharedLetters;

#[test]
fn a_clone_and_a_range_share_the_buffer() {
    let all = SharedLetters::from(vec![0, 5, 6, 0, 7, 0]);
    let second = all.range(3..6);
    assert_eq!(all.clone().as_ptr(), all.as_ptr());
    assert_eq!(second.as_ptr(), all.as_ptr().wrapping_add(3));
    assert_eq!(second.as_slice(), [0, 7, 0]);
    assert_eq!(second.range(1..2).as_slice(), [7]);
    assert_eq!(second, SharedLetters::from(vec![0, 7, 0]));
    assert!(SharedLetters::default().is_empty());
}
