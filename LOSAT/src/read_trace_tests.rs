//! What the readers of a damaged file gave, as the damaged-input tests compare it and the fuzz targets
//! (`LOSAT/fuzz`, through `crate::fuzz_entry`) make it: the `exercise_tests.rs` of each module fills
//! one. A top-level module, so that they do not name each other's modules for it
//! (`tests/check_module_edges.py`). Compiled for tests and under `cfg(losat_fuzz)`, never in a build
//! of the product. No NCBI counterpart: test plumbing.

use std::fmt::Debug;
use std::hash::{DefaultHasher, Hash, Hasher};

/// The text of an error, with the forms in which LOSAT reports it.
pub(crate) trait ErrorText {
    fn text(&self) -> String;
}

impl ErrorText for String {
    fn text(&self) -> String {
        self.clone()
    }
}

/// What the readers of one case gave: how many opened, and a digest (`DefaultHasher::new`, whose
/// keys are fixed) of every value read and every error text.
#[derive(Default)]
pub(crate) struct Trace {
    pub(crate) opened: usize,
    digest: DefaultHasher,
}

impl Trace {
    /// An opened reader, or `None` after adding the error to the digest.
    pub(crate) fn open<T, E: ErrorText>(&mut self, result: Result<T, E>) -> Option<T> {
        match result {
            Ok(value) => {
                self.opened += 1;
                Some(value)
            }
            Err(error) => {
                error.text().hash(&mut self.digest);
                None
            }
        }
    }

    /// A reader that may be absent (`Ok(None)`, which is not counted as opened).
    pub(crate) fn open_some<T, E: ErrorText>(&mut self, result: Result<Option<T>, E>) -> Option<T> {
        match result {
            Ok(None) => {
                "absent".hash(&mut self.digest);
                None
            }
            result => self.open(result).flatten(),
        }
    }

    /// A value read, or the error, added to the digest.
    pub(crate) fn read<T: Debug, E: ErrorText>(&mut self, result: Result<T, E>) {
        match result {
            Ok(value) => self.note(&value),
            Err(error) => error.text().hash(&mut self.digest),
        }
    }

    pub(crate) fn note<T: Debug + ?Sized>(&mut self, value: &T) {
        // Hashed piece by piece: the text of a large value is no allocation of the reader's.
        struct Text<'a>(&'a mut DefaultHasher);
        impl std::fmt::Write for Text<'_> {
            fn write_str(&mut self, piece: &str) -> std::fmt::Result {
                self.0.write(piece.as_bytes());
                Ok(())
            }
        }
        std::fmt::Write::write_fmt(&mut Text(&mut self.digest), format_args!("{value:?}"))
            .expect("the text of a value");
        // The end of a value, as `str` marks it.
        self.digest.write_u8(0xff);
    }

    /// A long run of bytes read, without the text of `note`, which takes about a microsecond a byte
    /// in the sanitized build. The text of a post is one: a damaged file can have a post for each byte.
    pub(crate) fn note_bytes(&mut self, bytes: &[u8]) {
        bytes.hash(&mut self.digest);
    }

    pub(crate) fn finish(&self) -> (usize, u64) {
        (self.opened, self.digest.finish())
    }
}
