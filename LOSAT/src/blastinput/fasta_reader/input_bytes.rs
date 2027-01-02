//! The bytes of one input as the reader takes them from any holder: a slice, or a caller that
//! keeps them elsewhere (LOSAT Web's host, `web/adapter/src/input.rs`).

use std::io::Read;

/// How the reader's buffers of a line and of a record's letters grow, as a type. The code of `ToTheEnd`
/// stands behind `TO_THE_END`: a reader over an opened file or a slice (`Doubled`) has none of it. No
/// NCBI counterpart (LOSAT Web's memory; the letters, the lines and their order are the same).
pub trait Growth: Default {
    /// Whether this is `ToTheEnd`.
    const TO_THE_END: bool;

    /// The letters of the record so far, lent to the reading of a line, which may be its data; no value at
    /// all for `Doubled`.
    type Letters<'a>;

    fn lend(letters: &mut Vec<u8>) -> Self::Letters<'_>;

    /// The letters lent, if any.
    fn lent<'a>(letters: &'a mut Self::Letters<'_>) -> Option<&'a mut Vec<u8>>;

    /// The state of `ToTheEnd`; for its code only.
    fn state(&self) -> &ToTheEnd;

    fn state_mut(&mut self) -> &mut ToTheEnd;
}

/// Growth as a `Vec` grows: each new block twice the one before it, both held while it is filled.
#[derive(Default)]
pub struct Doubled;

impl Growth for Doubled {
    const TO_THE_END: bool = false;
    type Letters<'a> = ();

    fn lend(_: &mut Vec<u8>) {}

    fn lent((): &mut ()) -> Option<&mut Vec<u8>> {
        None
    }

    fn state(&self) -> &ToTheEnd {
        unreachable!("no code of `ToTheEnd` runs")
    }

    fn state_mut(&mut self) -> &mut ToTheEnd {
        unreachable!("no code of `ToTheEnd` runs")
    }
}

/// Growth up to the input's end, for a memory of 32-bit addresses: the blocks of a doubling do not fit
/// beside each other there for a record of 2^30 letters, and no block holds 2^31 bytes.
///
/// A record of `reader::SEQ_DATA_KEPT` letters or more has one block, taken for all that the input can
/// still fill (`FastaStream::take_block`); at its end the block is cut behind its letters, and the reader
/// keeps the rest for the next one (`FastaStream::end_block`). A line that long, if it is data and is read
/// from the buffered input, goes on in that block, behind the letters before it
/// (`FastaStream::long_line`), and becomes letters in place (`FastaReader::parse_long_line`).
#[derive(Default)]
pub struct ToTheEnd {
    /// The current line, if it is a long one: a line of data in its record's block.
    pub(super) line: Option<LongLine>,
    /// The reader's own buffer of letters, while the letters of the record being read are in a block.
    pub(super) letters: Option<Vec<u8>>,
    /// What the last block had behind its record's letters: the block of the next record that needs one.
    /// It is never free in between, or the records that need none would take a place there, and the next
    /// block, which is as long as the rest of the input, would go behind all others.
    pub(super) rest: Vec<u8>,
    /// The bytes that `FastaStream::move_long_line` has looked at.
    #[cfg(test)]
    pub(super) looked_at: usize,
    /// The lines that were long ones.
    #[cfg(test)]
    pub(super) long_lines: usize,
    /// The times that letters outgrew their block.
    #[cfg(test)]
    pub(super) outgrown: usize,
}

/// A long line, in its record's block.
pub struct LongLine {
    /// The letters of the record that the block starts with.
    pub(super) letters: usize,
    /// The reader's own buffer of a line.
    pub(super) buffer: Vec<u8>,
}

impl Growth for ToTheEnd {
    const TO_THE_END: bool = true;
    type Letters<'a> = Option<&'a mut Vec<u8>>;

    fn lend(letters: &mut Vec<u8>) -> Option<&mut Vec<u8>> {
        Some(letters)
    }

    fn lent<'a>(letters: &'a mut Option<&mut Vec<u8>>) -> Option<&'a mut Vec<u8>> {
        letters.as_deref_mut()
    }

    fn state(&self) -> &ToTheEnd {
        self
    }

    fn state_mut(&mut self) -> &mut ToTheEnd {
        self
    }
}

/// A reading of an input from its start that knows how many bytes are left.
///
/// `read` fills the asked length unless the input ends: the reader's refills, and with them its
/// line ends, are then those of a slice (`FastaStream::from_reader`).
pub trait BytesReader: Read {
    /// How the reader's buffers grow over this input.
    type Growth: Growth;

    /// The number of bytes not yet read.
    fn left(&self) -> usize;
}

impl BytesReader for &[u8] {
    type Growth = Doubled;

    fn left(&self) -> usize {
        self.len()
    }
}

/// The bytes of an input, which can be read from the start any number of times.
pub trait InputBytes {
    type Reader<'a>: BytesReader
    where
        Self: 'a;

    /// A reading from the first byte.
    fn reader(&self) -> Self::Reader<'_>;

    /// Whether the input has no character but white space (`input_files::is_blank`): reads up to
    /// the first other one.
    fn is_blank(&self) -> bool {
        let mut reader = self.reader();
        let mut start = [0; 64];
        loop {
            match reader.read(&mut start) {
                Ok(0) | Err(_) => return true,
                Ok(read) if !crate::blastinput::input_files::is_blank(&start[..read]) => {
                    return false
                }
                Ok(_) => {}
            }
        }
    }
}

impl InputBytes for [u8] {
    type Reader<'a> = &'a [u8];

    fn reader(&self) -> &[u8] {
        self
    }

    fn is_blank(&self) -> bool {
        crate::blastinput::input_files::is_blank(self)
    }
}
