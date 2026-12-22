use super::*;

// `x_filled_kept` and `x_keep` (a worker's database blocks, C4-3): below `X_MAPPED_FROM` the
// worker's buffer is read again, filled only past its length, grown to exactly the length
// asked; from `X_MAPPED_FROM` on a new buffer, zeroed and freed after, and the worker's buffer
// stays.
#[test]
fn a_kept_buffer_is_filled_only_past_its_bytes_and_outliers_are_not_kept() {
    let mut kept: Vec<u8> = Vec::new();
    let mut v = x_filled_kept(&mut kept, 100, 0);
    assert_eq!((v.len(), v.capacity()), (100, 100));
    assert!(v.iter().all(|&b| b == 0));
    v.fill(7);
    x_keep(&mut kept, v);
    assert_eq!(kept.len(), 100);
    let mut v = x_filled_kept(&mut kept, 150, 0);
    assert!(kept.is_empty() && kept.capacity() == 0);
    assert_eq!((v.len(), v.capacity()), (150, 150));
    assert!(v[..100].iter().all(|&b| b == 7) && v[100..].iter().all(|&b| b == 0));
    v.fill(5);
    x_keep(&mut kept, v);
    let v = x_filled_kept(&mut kept, 40, 0);
    assert_eq!((v.len(), v.capacity()), (40, 150));
    assert!(v.iter().all(|&b| b == 5));
    x_keep(&mut kept, v);
    let small = kept.as_ptr();
    // One long sequence: a new buffer; the worker's stays.
    let mut long = x_filled_kept(&mut kept, X_MAPPED_FROM, 0);
    assert_eq!((kept.as_ptr(), kept.len()), (small, 40));
    assert_eq!(long.len(), X_MAPPED_FROM);
    assert!(long.iter().all(|&b| b == 0));
    long.fill(9);
    x_keep(&mut kept, long);
    assert_eq!((kept.as_ptr(), kept.len()), (small, 40));
    let again = x_filled_kept(&mut kept, X_MAPPED_FROM + 3, 0);
    assert_eq!(kept.as_ptr(), small);
    assert!(again.iter().all(|&b| b == 0));
}
