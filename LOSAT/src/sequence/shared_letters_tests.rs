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

/// The buffer is the `Vec` itself, a range outlives the value it was made from, and a value is as
/// large as a `Vec`.
#[test]
fn a_range_keeps_the_vec_it_was_made_from() {
    let letters = vec![0, 5, 6, 0];
    let at = letters.as_ptr();
    let all = SharedLetters::from(letters);
    assert_eq!(all.as_ptr(), at);
    let last = all.range(2..4);
    drop(all);
    assert_eq!(last.as_slice(), [6, 0]);
    let read = std::thread::spawn(move || last.to_vec()).join().unwrap();
    assert_eq!(read, [6, 0]);
    assert_eq!(size_of::<SharedLetters>(), size_of::<Vec<u8>>());
    assert_eq!(size_of::<Option<SharedLetters>>(), size_of::<Vec<u8>>());
}

#[test]
#[should_panic(expected = "range end index 5 out of range")]
fn a_range_past_the_letters_panics() {
    let _ = SharedLetters::from(vec![0, 5, 6, 0]).range(1..5);
}
