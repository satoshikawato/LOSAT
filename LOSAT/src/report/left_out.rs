//! The writes of an output that a second search makes again: BLASTP's block search that ends in a
//! refusal of LOSAT hands the run to the search of all queries (`algorithm::blastp`
//! `x_hand_over`), which writes the output from its start. A `Journal` of what the blocks wrote
//! stands for the device meanwhile. It compares the bytes made again by a hash, so that an output
//! is never joined from two reports that differ.
//! No NCBI counterpart.

use std::collections::VecDeque;
use std::io::{Error, ErrorKind, IoSlice, Result, Write};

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

/// The writes of a device since a mark, as the device made them: the bytes that it took, by their
/// count and hash, and its failures. After `restart` the run makes them again, and the device is
/// given nothing: each ends as it did before, a failed one at the same byte, whatever the device
/// would do now. The writes after them are the device's. No byte is kept.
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
        if !journal.again {
            let mut left = written;
            for buf in bufs {
                let of_buf = left.min(buf.len());
                journal.open_part().before.add(&buf[..of_buf]);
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
