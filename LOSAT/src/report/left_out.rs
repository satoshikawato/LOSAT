//! The writes of an output that a second search makes again: BLASTP's block search that ends in a
//! refusal of LOSAT hands the run to the search of all queries (`algorithm::blastp`
//! `x_hand_over`), which writes the output from its start. A `Journal` of what the blocks wrote
//! stands for the device meanwhile. It compares the bytes made again by a hash, so that an output
//! is not joined from two reports that differ, but for a coincidence of the hash.
//! No NCBI counterpart.

use std::collections::VecDeque;
use std::io::{Error, ErrorKind, IoSlice, Result, Write};

/// The bytes of one step of `ByteHash`.
const BLOCK: usize = 512;

/// The lanes of `ByteHash`: eight of 16 bytes, which `blocks_aes` takes whole.
type Lanes = [u64; 16];

/// A hash of a stream of bytes, whatever the writes that it comes in. Each lane takes its words of
/// the stream one after the other, by a step that maps the word, and the state before it, one to
/// one: a stream with one other word always has another hash. The values are those of the machine
/// (`blocks`); they are compared within a run alone.
#[derive(Clone, Copy, Debug)]
struct ByteHash {
    lanes: Lanes,
    /// The `len % BLOCK` bytes after the last whole block (`rest`), then any.
    held: [u8; BLOCK],
    len: u64,
}

impl Default for ByteHash {
    fn default() -> Self {
        ByteHash {
            lanes: Lanes::default(),
            held: [0; BLOCK],
            len: 0,
        }
    }
}

impl PartialEq for ByteHash {
    fn eq(&self, other: &Self) -> bool {
        self.len == other.len && self.lanes == other.lanes && self.rest() == other.rest()
    }
}

impl ByteHash {
    /// The bytes after the last whole block.
    fn rest(&self) -> &[u8] {
        &self.held[..(self.len % BLOCK as u64) as usize]
    }

    fn add(&mut self, bytes: &[u8]) {
        let held = self.rest().len();
        self.len += bytes.len() as u64;
        let missing = if held > 0 { BLOCK - held } else { 0 };
        let (first, others) = bytes.split_at(bytes.len().min(missing));
        self.held[held..held + first.len()].copy_from_slice(first);
        if first.len() < missing {
            return;
        }
        let filled = if held > 0 { &self.held[..] } else { &[] };
        let (whole, rest) = others.split_at(others.len() - others.len() % BLOCK);
        blocks(&mut self.lanes, [filled, whole]);
        self.held[..rest.len()].copy_from_slice(rest);
    }
}

/// The whole blocks of `parts` into `lanes`. Every byte of a run's report goes through here, most
/// often for nothing (no block refuses): with AES one instruction takes 16 bytes, and a write's
/// parts come in one call, which loads and stores the lanes once.
fn blocks(lanes: &mut Lanes, parts: [&[u8]; 2]) {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("aes") && std::arch::is_x86_feature_detected!("avx") {
        // SAFETY: the CPU has the features of `blocks_aes`.
        return unsafe { blocks_aes(lanes, parts) };
    }
    blocks_words(lanes, parts);
}

/// `blocks` by words of eight bytes, one lane each.
fn blocks_words(lanes: &mut Lanes, parts: [&[u8]; 2]) {
    let rows = parts.map(|part| part.chunks_exact(size_of::<Lanes>()));
    for row in rows.into_iter().flatten() {
        for (lane, word) in lanes.iter_mut().zip(row.chunks_exact(8)) {
            let word = u64::from_le_bytes(word.try_into().expect("eight bytes"));
            *lane = (lane.rotate_left(23) ^ word).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        }
    }
}

/// `blocks` by words of 16 bytes: a lane's step is a round of AES with the word as its key.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "aes,avx")]
unsafe fn blocks_aes(lanes: &mut Lanes, parts: [&[u8]; 2]) {
    use std::arch::x86_64::{__m128i, _mm_aesenc_si128, _mm_loadu_si128, _mm_storeu_si128};
    let state = lanes.as_mut_ptr().cast::<__m128i>();
    // SAFETY: `lanes` has eight words of 16 bytes and each `block` 16; the loads and stores take
    // any address.
    unsafe {
        let mut held: [__m128i; 8] = std::array::from_fn(|at| _mm_loadu_si128(state.add(at)));
        for part in parts {
            for block in part.chunks_exact(BLOCK) {
                let block = block.as_ptr().cast::<__m128i>();
                for row in 0..BLOCK / size_of::<Lanes>() {
                    for (at, lane) in held.iter_mut().enumerate() {
                        *lane = _mm_aesenc_si128(*lane, _mm_loadu_si128(block.add(8 * row + at)));
                    }
                }
            }
        }
        for (at, lane) in held.into_iter().enumerate() {
            _mm_storeu_si128(state.add(at), lane);
        }
    }
}

/// The writes of a device since a mark, as the device made them: the bytes that it took, by their
/// count and hash, and its failures. After `restart` the run makes them again, and the device is
/// given nothing: each ends as it did before, a failed one at the same byte, whatever the device
/// would do now. The writes after them are the device's. No byte is kept but those of a hash's
/// last block.
#[derive(Default)]
pub(crate) struct Journal {
    /// The parts of the journal; made again, those still to come.
    parts: VecDeque<Part>,
    again: bool,
}

/// The bytes that the device took up to a failure (of a flush: `true`, or of a write), or to the
/// journal's end.
#[derive(Default)]
struct Part {
    before: ByteHash,
    again: ByteHash,
    failed: Option<(bool, Error)>,
}

impl Part {
    fn left(&self) -> u64 {
        self.before.len - self.again.len
    }

    /// Whether all its bytes were written again and are others.
    fn differs(&self) -> bool {
        self.left() == 0 && self.again != self.before
    }
}

impl Journal {
    /// The writes from here on are those of the journal.
    pub(crate) fn restart(&mut self) {
        self.again = true;
        self.end_part();
    }

    /// Whether the next write is one of the journal's.
    pub(crate) fn makes_again(&self) -> bool {
        self.again && !self.parts.is_empty()
    }

    /// Whether a write or a flush failed.
    pub(crate) fn failed(&self) -> bool {
        self.parts.iter().any(|part| part.failed.is_some())
    }

    /// The end of the journal: the bytes and the failures not made again, none where the writes
    /// were not made again; an error (`DIFFERS`) where those made again were others.
    pub(crate) fn left(&self) -> Result<u64> {
        let parts = self.parts.iter().filter(|_| self.again);
        parts.map(Part::left_or_differs).sum()
    }

    /// Drops the first part where it is made again whole.
    fn end_part(&mut self) {
        let part = self.parts.front();
        if part.is_some_and(|part| part.again == part.before && part.failed.is_none()) {
            self.parts.pop_front();
        }
    }

    /// The part that the device's writes go into.
    fn open_part(&mut self) -> &mut Part {
        if self.parts.back().is_none_or(|part| part.failed.is_some()) {
            self.parts.push_back(Part::default());
        }
        self.parts.back_mut().expect("the part made")
    }

    /// The device's `result` of a write or a `flush`.
    fn note<T>(&mut self, flush: bool, result: Result<T>) -> Result<T> {
        if let Err(error) = &result {
            if !self.again && error.kind() != ErrorKind::Interrupted {
                self.open_part().failed = Some((flush, same_error(error)));
            }
        }
        result
    }

    /// The failure that comes next in the writes made again: before a write any, else a flush's.
    fn fail_again(&mut self, write: bool) -> Result<()> {
        let part = (self.parts.front_mut()).filter(|part| part.again == part.before);
        let failed = part.and_then(|part| part.failed.take_if(|(flush, _)| *flush || write));
        match failed {
            Some((_, error)) => {
                self.end_part();
                Err(error)
            }
            None => Ok(()),
        }
    }

    /// Takes the first bytes of `buf`, those of the part being made again; returns their count. An
    /// error where the part's bytes are others, then and from there on.
    pub(crate) fn take(&mut self, buf: &[u8]) -> Result<usize> {
        let Some(part) = self.parts.front_mut().filter(|_| self.again) else {
            return Ok(0);
        };
        let taken = buf
            .len()
            .min(usize::try_from(part.left()).unwrap_or(usize::MAX));
        part.again.add(&buf[..taken]);
        part.left_or_differs()?;
        Ok(taken)
    }
}

impl Part {
    fn left_or_differs(&self) -> Result<u64> {
        if self.differs() {
            return Err(Error::other(DIFFERS));
        }
        Ok(self.left() + u64::from(self.failed.is_some()))
    }
}

/// A copy of a device's `error`.
fn same_error(error: &Error) -> Error {
    match error.raw_os_error() {
        Some(code) => Error::from_raw_os_error(code),
        None => Error::new(error.kind(), error.to_string()),
    }
}

/// A device's writes with its journal, where one is kept.
pub(crate) struct Journaling<'a> {
    pub(crate) device: &'a mut dyn Write,
    pub(crate) journal: Option<&'a mut Journal>,
}

impl Write for Journaling<'_> {
    fn write(&mut self, buf: &[u8]) -> Result<usize> {
        self.write_vectored(&[IoSlice::new(buf)])
    }

    fn write_vectored(&mut self, bufs: &[IoSlice<'_>]) -> Result<usize> {
        if let Some(journal) = self
            .journal
            .as_mut()
            .filter(|journal| journal.makes_again())
        {
            journal.fail_again(true)?;
            let mut taken = 0;
            for buf in bufs {
                taken += journal.take(buf)?;
            }
            journal.end_part();
            return Ok(taken);
        }
        let result = match bufs {
            [buf] => self.device.write(buf),
            bufs => self.device.write_vectored(bufs),
        };
        let Some(journal) = &mut self.journal else {
            return result;
        };
        let written = match result {
            Ok(0) if bufs.iter().any(|buf| !buf.is_empty()) => Err(ErrorKind::WriteZero.into()),
            result => result,
        };
        let written = journal.note(false, written)?;
        if !journal.again && written > 0 {
            let hash = &mut journal.open_part().before;
            let mut left = written;
            for buf in bufs {
                let of_buf = left.min(buf.len());
                hash.add(&buf[..of_buf]);
                left -= of_buf;
            }
        }
        Ok(written)
    }

    fn flush(&mut self) -> Result<()> {
        match &mut self.journal {
            None => self.device.flush(),
            Some(journal) if journal.makes_again() => journal.fail_again(false),
            Some(journal) => {
                let flushed = self.device.flush();
                journal.note(true, flushed)
            }
        }
    }
}

/// A device of the run and, from a mark on, its journal.
pub(crate) struct JournaledDevice {
    pub(crate) device: Box<dyn Write + Send>,
    pub(crate) journal: Option<Journal>,
}

impl JournaledDevice {
    pub(crate) fn new(device: Box<dyn Write + Send>) -> Self {
        let journal = None;
        Self { device, journal }
    }

    fn journaling(&mut self) -> Journaling<'_> {
        Journaling {
            device: &mut *self.device,
            journal: self.journal.as_mut(),
        }
    }
}

impl Write for JournaledDevice {
    fn write(&mut self, buf: &[u8]) -> Result<usize> {
        self.journaling().write(buf)
    }

    fn write_vectored(&mut self, bufs: &[IoSlice<'_>]) -> Result<usize> {
        self.journaling().write_vectored(bufs)
    }

    fn flush(&mut self) -> Result<()> {
        self.journaling().flush()
    }
}

/// The end of a run whose second search makes other writes than the blocks did.
pub(crate) const DIFFERS: &str = "LOSAT internal error: the search of all queries does not write \
                                  what its query blocks wrote";

#[cfg(test)]
#[path = "left_out_tests.rs"]
mod tests;
