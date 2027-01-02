use super::{XKept, X_KEPT_BUFFERS, X_KEPT_BYTES};

#[test]
fn a_short_buffer_is_lent_again() {
    let kept = XKept::<u64>::new();
    let most = X_KEPT_BYTES / 8;
    let mut a = kept.take(3).expect("a short buffer");
    assert!(a.is_empty() && a.capacity() == most);
    a.extend([1, 2, 3]);
    let at = a.as_ptr();
    assert!(kept.give(&mut a));
    assert_eq!(a.capacity(), 0);
    let b = kept.take(most).expect("a buffer of the largest size");
    assert!(b.is_empty());
    assert_eq!(b.as_ptr(), at);
    // Two at a time are two buffers.
    let c = kept.take(1).expect("a second buffer");
    assert_ne!(c.as_ptr(), at);
}

#[test]
fn a_longer_buffer_is_neither_lent_nor_kept() {
    let kept = XKept::<u64>::new();
    let most = X_KEPT_BYTES / 8;
    assert!(kept.take(most + 1).is_none());
    let mut long: Vec<u64> = Vec::with_capacity(most + 1);
    long.push(7);
    assert!(!kept.give(&mut long));
    assert_eq!(long, [7]);
}

#[test]
fn a_thread_keeps_a_few_buffers() {
    let kept = XKept::<u8>::new();
    let mut lent: Vec<Vec<u8>> = (0..X_KEPT_BUFFERS + 2)
        .map(|_| kept.take(1).expect("a short buffer"))
        .collect();
    for v in &mut lent {
        assert!(kept.give(v));
    }
    assert_eq!(kept.0.borrow().len(), X_KEPT_BUFFERS);
}
