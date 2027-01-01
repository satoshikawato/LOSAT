use super::{x_words, XBlock};
use crate::utils::x_kept::X_KEPT_BYTES;
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES, X_MAPPED_FROM};

#[test]
fn arrays_lie_apart_and_hold_their_values() {
    let n = 5;
    let words = x_words::<u8>(n) + x_words::<f64>(n) + x_words::<[u128; 2]>(n);
    assert_eq!(words, 1 + 3 + 10);
    let mut block = XBlock::new(words);
    let mut room = block.room();
    let a = room.array(n, |i| i as u8);
    let b = room.array(n, |i| i as f64 / 2.0);
    let c = room.array(n, |i| [i as u128, u128::MAX]);
    let none = room.array(0, |_| 0u32);
    a[4] = 9;
    b[0] = -1.0;
    c[4][0] = 7;
    assert_eq!(a, [0, 1, 2, 3, 9]);
    assert_eq!(b, [-1.0, 0.5, 1.0, 1.5, 2.0]);
    assert_eq!(c[0], [0, u128::MAX]);
    assert_eq!(c[4], [7, u128::MAX]);
    assert!(none.is_empty());
}

#[test]
fn scratch_is_cut_again() {
    let mut block = XBlock::new(x_words::<u32>(4) + x_words::<u32>(8));
    let mut room = block.room();
    let kept = room.array(4, |i| i as u32);
    let first = room.scratch().array(8, |_| u32::MAX).as_ptr();
    let second = room.array(8, |i| 10 + i as u32);
    assert_eq!(first, second.as_ptr());
    assert_eq!(kept, [0, 1, 2, 3]);
    assert_eq!(second, [10, 11, 12, 13, 14, 15, 16, 17]);
}

#[test]
#[should_panic]
fn a_room_too_small_panics() {
    XBlock::new(2).room().array(9, |_| 0u32);
}

#[test]
#[should_panic]
fn a_mapped_block_has_no_more_room_than_asked() {
    let words = X_MAPPED_FROM / std::mem::size_of::<u128>();
    XBlock::new(words).room().array(words + 1, |_| 0u128);
}

#[test]
#[should_panic]
fn an_array_whose_size_overflows_panics() {
    let n = usize::MAX / std::mem::size_of::<[u128; 2]>() + 1;
    XBlock::new(2).room().array(n, |_| [0u128; 2]);
}

#[test]
fn a_block_is_mapped_from_the_threshold_on() {
    let from = X_MAPPED_FROM / std::mem::size_of::<u128>();
    let bytes = |words| XBlock::new(words).0.capacity() * std::mem::size_of::<u128>();
    assert!(bytes(from - 1) < X_MAPPED_BYTES);
    assert!(bytes(from) >= X_MAPPED_FROM);
    assert_eq!(bytes(from) >= X_MAPPED_BYTES, X_MAPPED_ALLOCATOR);
    assert_eq!(XBlock::new(from).room().words_left(), from);
}

#[test]
fn a_list_holds_what_was_pushed_since_it_was_cleared() {
    let mut block = XBlock::new(x_words::<u32>(3) + x_words::<u8>(3));
    let mut room = block.room();
    let mut list = room.list::<u32>(3);
    let beside = room.array(3, |i| i as u8);
    assert!(list.is_empty());
    for value in [5, 6, 7] {
        list.push(value);
    }
    assert_eq!(*list, [5, 6, 7]);
    list.clear();
    assert!(list.is_empty());
    list.push(8);
    assert_eq!(*list, [8]);
    assert_eq!(beside, [0, 1, 2]);
    assert_eq!(room.words_left(), 0);
}

#[test]
#[should_panic]
fn a_full_list_panics() {
    let mut block = XBlock::new(1);
    let mut list = block.room().list::<u32>(3);
    for value in 0..4 {
        list.push(value);
    }
}

#[test]
fn short_blocks_are_the_threads_own() {
    let words = X_KEPT_BYTES / std::mem::size_of::<u128>();
    let at = |block: &XBlock| block.0.as_ptr() as usize;
    let first = XBlock::new(1);
    let second = XBlock::new(words);
    let (a, b) = (at(&first), at(&second));
    assert_ne!(a, b);
    assert_eq!(first.0.capacity(), words);
    drop(first);
    assert_eq!(at(&XBlock::new(7)), a);
    assert!(XBlock::new(words + 1).0.capacity() > words);
    let mut short = XBlock::new(7);
    assert_eq!(short.room().words_left(), 7);
}
