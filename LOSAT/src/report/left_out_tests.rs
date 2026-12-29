use super::*;

fn hash_of<'a>(parts: impl IntoIterator<Item = &'a [u8]>) -> ByteHash {
    let mut hash = ByteHash::default();
    for part in parts {
        hash.add(part);
    }
    hash
}

// The writes that a stream of bytes comes in do not change its hash; one other byte does, and so
// does one byte less or a byte 0 more.
#[test]
fn the_hash_is_that_of_the_bytes_however_they_are_cut() {
    let whole: Vec<u8> = (0..61u8).map(|at| at.wrapping_mul(37) ^ 0xA5).collect();
    for len in 0..whole.len() {
        let bytes = &whole[..len];
        let hash = hash_of([bytes]);
        for size in 1..=17 {
            assert_eq!(hash_of(bytes.chunks(size)), hash, "{len} bytes by {size}");
        }
        for cut in 0..=len {
            assert_eq!(
                hash_of([&bytes[..cut], &[], &bytes[cut..]]),
                hash,
                "{len} bytes cut at {cut}"
            );
        }
        for at in 0..len {
            let mut other = bytes.to_vec();
            other[at] ^= 0x80;
            assert_ne!(hash_of([&other[..]]), hash, "{len} bytes, other at {at}");
        }
        assert_ne!(hash_of([bytes, &[0]]), hash, "{len} bytes and a 0");
    }
}

#[test]
fn the_bytes_held_before_are_not_of_the_output() {
    let mut written = WrittenBytes::after(5);
    for part in [&b"pro"[..], b"logque", b"ry"] {
        written.add(part);
    }
    assert_eq!(written.len(), 6);
    let mut leaving = LeavingOut::new(written);
    assert_eq!(leaving.take(b"gque").unwrap(), b"");
    assert!(leaving.drops_next());
    assert_eq!(leaving.take(b"ry 2").unwrap(), b" 2");
    assert!(!leaving.drops_next());
}
