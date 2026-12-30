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
    let whole: Vec<u8> = (0..3 * BLOCK + 61)
        .map(|at| (at * 37 + at / BLOCK) as u8 ^ 0xA5)
        .collect();
    for blocks in 0..=3 {
        for rest in [0, 1, 60, BLOCK - 1] {
            let len = (blocks * BLOCK + rest).min(whole.len());
            let bytes = &whole[..len];
            let hash = hash_of([bytes]);
            for size in [1, 7, 16, 100, BLOCK - 1, BLOCK, BLOCK + 1] {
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
}

// Each form of `blocks` goes on from the lanes that it left, and has other lanes for each other
// byte, for two bytes exchanged and for two rows exchanged.
#[test]
fn each_form_of_the_blocks_tells_other_bytes() {
    type Form = fn(&mut Lanes, [&[u8]; 2]);
    let forms: [(&str, Form); 2] = [("words", blocks_words), ("this machine's", blocks)];
    let bytes: Vec<u8> = (0..2 * BLOCK)
        .map(|at| (at * 37 + at / 128) as u8)
        .collect();
    for (name, form) in forms {
        let of = |bytes: &[u8]| {
            let mut lanes = Lanes::default();
            form(&mut lanes, [bytes, &[]]);
            lanes
        };
        let whole = of(&bytes);
        let (first, second) = bytes.split_at(BLOCK);
        let mut parts = Lanes::default();
        form(&mut parts, [first, second]);
        assert_eq!(parts, whole, "{name}: in one call");
        parts = Lanes::default();
        form(&mut parts, [first, &[]]);
        form(&mut parts, [&[], second]);
        assert_eq!(parts, whole, "{name}: in two");
        for at in 0..bytes.len() {
            let mut other = bytes.clone();
            other[at] ^= 1;
            assert_ne!(of(&other), whole, "{name}: other at {at}");
            for with in [at + 1, at + 128, at + BLOCK] {
                let mut other = bytes.clone();
                if with < bytes.len() && other[at] != other[with] {
                    other.swap(at, with);
                    assert_ne!(of(&other), whole, "{name}: {at} and {with} exchanged");
                }
            }
        }
        let rows = [&bytes[128..BLOCK], &bytes[..128], &bytes[BLOCK..]].concat();
        assert_ne!(of(&rows), whole, "{name}: rows exchanged");
    }
}

/// A device of `size` bytes whose writes past them fail.
struct Full(Vec<u8>, usize);

impl Write for Full {
    fn write(&mut self, buf: &[u8]) -> Result<usize> {
        let taken = buf.len().min(self.1 - self.0.len());
        if taken == 0 && !buf.is_empty() {
            return Err(Error::from_raw_os_error(27));
        }
        self.0.extend_from_slice(&buf[..taken]);
        Ok(taken)
    }

    fn flush(&mut self) -> Result<()> {
        Ok(())
    }
}

/// The writes `writes` to `device` with the journal `journal`, as a device's writes are made
/// (`write_all`), and what each ended as.
fn made(device: &mut Full, journal: &mut Journal, writes: &[&[u8]]) -> Vec<Option<i32>> {
    let journal = Some(journal);
    let mut writer = Journaling { device, journal };
    let made = writes.iter().map(|write| writer.write_all(write));
    made.map(|made| made.err().and_then(|error| error.raw_os_error()))
        .collect()
}

// The writes made again end as before, the failed ones at the same byte though the device would
// take them now, and the device gets only those after them.
#[test]
fn the_writes_made_again_end_as_before() {
    let writes: [&[u8]; 5] = [b"query 1\n", b"query 2\n", b"", b"query 3\n", b"query 4\n"];
    for size in [0, 3, 8, 11, 24, 40] {
        for before in 0..=writes.len() {
            let mut device = Full(Vec::new(), size);
            let mut journal = Journal::default();
            let first = made(&mut device, &mut journal, &writes[..before]);
            let taken = device.0.clone();
            assert_eq!(journal.failed(), first.contains(&Some(27)));
            journal.restart();
            device.1 = 100;
            let again = made(&mut device, &mut journal, &writes[..before]);
            assert_eq!(again, first, "{size} bytes, {before} writes");
            assert_eq!((&device.0, journal.left().unwrap()), (&taken, 0));
            made(&mut device, &mut journal, &writes[before..]);
            assert_eq!(device.0, [&taken[..], &writes[before..].concat()].concat());
        }
    }
}

// Where the writes made again have another byte, they fail from the end of the journal's part on,
// and the device takes nothing more; a journal not made again whole says what is left.
#[test]
fn other_bytes_made_again_end_the_output() {
    let blocks = b"query 1\nquery 2\n";
    let again = b"query 1\nquery 3\nquery 4\n";
    for size in [1, 5, 16, 24] {
        let mut device = Full(Vec::new(), 100);
        let mut journal = Journal::default();
        made(&mut device, &mut journal, &[blocks]);
        journal.restart();
        assert_eq!(journal.left().unwrap(), 16);
        for (at, part) in again.chunks(size).enumerate() {
            let journal = Some(&mut journal);
            let device = &mut device;
            let failed = Journaling { device, journal }.write_all(part).is_err();
            assert_eq!(
                failed,
                at >= (blocks.len() - 1) / size,
                "write {at} of {size}"
            );
        }
        assert_eq!(journal.left().unwrap_err().to_string(), DIFFERS);
        assert_eq!(device.0, blocks, "writes of {size} bytes");
    }
}
