//! The bytes of one input as the reader takes them from any holder: a slice, or a caller that
//! keeps them elsewhere (LOSAT Web's host, `web/adapter/src/input.rs`).

use std::io::Read;

/// A reading of an input from its start that knows how many bytes are left.
///
/// `read` fills the asked length unless the input ends: the reader's refills, and with them its
/// line ends, are then those of a slice (`FastaStream::from_reader`).
pub trait BytesReader: Read {
    /// The number of bytes not yet read.
    fn left(&self) -> usize;
}

impl BytesReader for &[u8] {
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
