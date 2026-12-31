//! The bytes of one input as the reader takes them from any holder: a slice, or a caller that
//! keeps them elsewhere (LOSAT Web's host, `web/adapter/src/input.rs`).

use std::io::Read;

/// How the reader's buffers of a line and of a record's letters grow, as a type: a reader over an
/// opened file or a slice (`Doubled`) has none of the code of the other one. No NCBI counterpart
/// (LOSAT Web's memory; the letters, the lines and their order are the same).
pub trait Growth: Default {
    /// The state of `ToTheEnd`; `None` for `Doubled`.
    fn to_the_end(&mut self) -> Option<&mut ToTheEnd>;

    /// The letters of the record that stand in the block of a long line (`ToTheEnd`), not in the
    /// reader's buffer of letters.
    fn letters_in_line(&self) -> Option<usize>;
}

/// Growth as a `Vec` grows: each new block twice the one before it, both held while it is filled.
#[derive(Default)]
pub struct Doubled;

impl Growth for Doubled {
    fn to_the_end(&mut self) -> Option<&mut ToTheEnd> {
        None
    }

    fn letters_in_line(&self) -> Option<usize> {
        None
    }
}

/// Growth up to the input's end, for a memory of 32-bit addresses: the blocks of a doubling do not fit
/// beside each other there for a record of 2^30 letters, and no block holds 2^31 bytes.
///
/// A record of `reader::SEQ_DATA_KEPT` letters or more has one block, taken for all that the input can
/// still fill (`FastaStream::room_to_the_end`); its end gives back the rest. A line of data that long is
/// read in that block, behind the letters before it (`FastaStream::long_line`), and becomes letters in
/// place (`FastaReader::parse_long_line`): no other block is as long as a long line.
#[derive(Default)]
pub struct ToTheEnd {
    /// While a line of data is read: the record's letters. The line's own buffer once the line is long.
    pub(super) letters: Vec<u8>,
    /// Set while the line is a long one: how many letters its block starts with.
    pub(super) in_line: Option<usize>,
}

impl Growth for ToTheEnd {
    fn to_the_end(&mut self) -> Option<&mut ToTheEnd> {
        Some(self)
    }

    fn letters_in_line(&self) -> Option<usize> {
        self.in_line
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
