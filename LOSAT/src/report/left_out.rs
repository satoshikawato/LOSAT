//! The bytes of an output that a second search writes again: BLASTP's block search that ends in a
//! refusal of LOSAT hands the run to the search of all queries (`algorithm::blastp`
//! `x_hand_over`), which writes the output from its start. The bytes that the blocks wrote
//! (`WrittenBytes`) are left out of it (`LeavingOut`), and are compared with those written again: by
//! a hash in every build, so that an output is never joined from two reports that differ.
//! No NCBI counterpart.

/// A hash of a stream of bytes, whatever the writes that it comes in. Each word of eight bytes is
/// one step, which maps the words, and the states before it, one to one: a stream with one other
/// word always has another hash.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ByteHash {
    hash: u64,
    /// The `len % 8` bytes after the last whole word.
    rest: u64,
    len: u64,
}

impl ByteHash {
    fn add(&mut self, mut bytes: &[u8]) {
        let held = (self.len % 8) as usize;
        self.len += bytes.len() as u64;
        if held > 0 {
            let (first, others) = bytes.split_at(bytes.len().min(8 - held));
            self.rest |= Self::word(first) << (8 * held);
            if held + first.len() < 8 {
                return;
            }
            self.step(self.rest);
            bytes = others;
        }
        let mut words = bytes.chunks_exact(8);
        for word in &mut words {
            self.step(Self::word(word));
        }
        self.rest = Self::word(words.remainder());
    }

    /// At most eight bytes, the first one lowest.
    #[inline]
    fn word(bytes: &[u8]) -> u64 {
        let mut word = [0; 8];
        word[..bytes.len()].copy_from_slice(bytes);
        u64::from_le_bytes(word)
    }

    #[inline]
    fn step(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(23) ^ word).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
}

/// The bytes written to an output that may be written again.
#[derive(Default)]
pub(crate) struct WrittenBytes {
    /// The bytes to come that are not of them: those that a buffer held before.
    before: usize,
    hash: ByteHash,
    /// The bytes, which name the place of a difference.
    #[cfg(debug_assertions)]
    kept: Vec<u8>,
}

impl WrittenBytes {
    /// None yet; the next `before` bytes given to `add` are not of them.
    pub(crate) fn after(before: usize) -> Self {
        Self {
            before,
            ..Self::default()
        }
    }

    pub(crate) fn add(&mut self, bytes: &[u8]) {
        let before = self.before.min(bytes.len());
        self.before -= before;
        let bytes = &bytes[before..];
        self.hash.add(bytes);
        #[cfg(debug_assertions)]
        self.kept.extend_from_slice(bytes);
    }

    pub(crate) fn len(&self) -> u64 {
        self.hash.len
    }
}

/// An output that is written again, without the bytes written before.
pub(crate) struct LeavingOut {
    written: WrittenBytes,
    again: ByteHash,
}

impl LeavingOut {
    pub(crate) fn new(written: WrittenBytes) -> Self {
        Self {
            written,
            again: ByteHash::default(),
        }
    }

    /// The hash alone finds a difference, as in a release build.
    #[cfg(test)]
    pub(crate) fn drop_kept(&mut self) {
        #[cfg(debug_assertions)]
        self.written.kept.clear();
    }

    /// The bytes still to be left out.
    pub(crate) fn left(&self) -> u64 {
        self.written.hash.len - self.again.len
    }

    /// Whether all bytes were left out and are not those written before.
    pub(crate) fn differs(&self) -> bool {
        self.left() == 0 && self.again != self.written.hash
    }

    /// Whether the output's next bytes go nowhere: some are to be left out, or those left out
    /// differ.
    pub(crate) fn drops_next(&self) -> bool {
        self.left() > 0 || self.differs()
    }

    /// Leaves out the first of the bytes `buf`; returns the others, which the output takes. An
    /// error where the bytes left out are not those written before, then and from there on: the
    /// output takes nothing more.
    pub(crate) fn take<'b>(&mut self, buf: &'b [u8]) -> std::io::Result<&'b [u8]> {
        let out = buf
            .len()
            .min(usize::try_from(self.left()).unwrap_or(usize::MAX));
        #[cfg(debug_assertions)]
        if let Some(kept) = self.written.kept.get(self.again.len as usize..) {
            if let Some(kept) = kept.get(..out) {
                assert_eq!(
                    String::from_utf8_lossy(kept),
                    String::from_utf8_lossy(&buf[..out]),
                    "the search of all queries writes what the blocks wrote"
                );
            }
        }
        self.again.add(&buf[..out]);
        if self.differs() {
            return Err(std::io::Error::other(DIFFERS));
        }
        Ok(&buf[out..])
    }
}

/// The end of a run whose second search writes other bytes than those left out.
pub(crate) const DIFFERS: &str = "LOSAT internal error: the search of all queries does not write \
                                  what its query blocks wrote";

#[cfg(test)]
#[path = "left_out_tests.rs"]
mod tests;
