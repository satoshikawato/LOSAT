//! The FASTA inputs of a *register* call (docs/web/abi_v2.md §4): the bytes that the host holds,
//! which the engine asks for a window at a time (`losat_host.input_read`), holding one window of
//! each input and, besides it, only the line being read (a long line of letters in its record's block,
//! `ToTheEnd`) and the deflines that a run's archive needs; and the texts that an imported strategy
//! carries, which are in the engine's memory.

use std::cell::{Cell, RefCell};
use std::io::{self, Read};

use losat::web_adapter::{BytesReader, InputBytes, ToTheEnd};

#[cfg(target_arch = "wasm32")]
#[link(wasm_import_module = "losat_host")]
extern "C" {
    #[link_name = "input_read"]
    fn host_input_read(input: u32, offset: u32, ptr: *mut u8, len: u32) -> i32;
}

/// The bytes that one call asks the host for at most, and the one buffer an input has.
#[cfg(target_arch = "wasm32")]
const WINDOW: usize = 1 << 20;

/// The error of an export whose input the host did not give. The host reports its own error.
pub const HOST_READ_FAILED: &str = "the host could not read the input";

/// Has the memory of the module grow at once for inputs of these lengths, before they are read: takes a
/// block of each length and gives it back, for the buffers of the records. Records that need more make
/// it grow further. Without this it grew by a few pages at a time, 25,000 times for 2 GB, each a wait
/// for a lock of the process, in which WebKit reads the file at that time: 18.5 s for the check,
/// against 13.8 s (line WPUB-BIGFA, 2026-12-30). Pages that nothing wrote to take no memory of the
/// machine. Without memory for a block, the reading decides.
pub fn reserve<const N: usize>(lens: [usize; N]) {
    let blocks = lens.map(|len| {
        let mut block = Vec::<u8>::new();
        let _ = block.try_reserve_exact(len);
        block
    });
    // An allocation that nothing uses may be left out by the compiler.
    std::hint::black_box(&blocks);
}

/// An input of `len` bytes that the host holds as number `number`.
pub struct HostInput<'a> {
    number: u32,
    len: usize,
    window: RefCell<Window>,
    /// A read of this input or of another one of the call failed: what was made of them since is
    /// dropped (`Input::whole`), and the host is not asked again.
    failed: &'a Cell<bool>,
}

/// The bytes of the input from `start`.
struct Window {
    start: usize,
    bytes: Vec<u8>,
}

impl<'a> HostInput<'a> {
    /// `failed` is one for all inputs of a call, false at its start.
    pub fn new(number: u32, len: usize, failed: &'a Cell<bool>) -> Self {
        Self {
            number,
            len,
            window: RefCell::new(Window {
                start: 0,
                bytes: Vec::new(),
            }),
            failed,
        }
    }

    /// Gives `take` the bytes from `offset` that the window holds, at least one, read from the host
    /// where it holds none. `offset` is before the input's end.
    fn at<R>(&self, offset: usize, take: impl FnOnce(&[u8]) -> R) -> io::Result<R> {
        let mut window = self.window.borrow_mut();
        let Window { start, bytes } = &mut *window;
        if offset < *start || offset >= *start + bytes.len() {
            if self.failed.get() {
                return Err(io::Error::other(HOST_READ_FAILED));
            }
            // Every window but the input's last has the same length: the buffer is taken once.
            bytes.resize((self.len - offset).min(window_len()), 0);
            *start = offset;
            if !read_host(self.number, offset, bytes) {
                bytes.clear();
                self.failed.set(true);
                return Err(io::Error::other(HOST_READ_FAILED));
            }
        }
        Ok(take(&bytes[offset - *start..]))
    }
}

/// An input of a *register* call, whole or up to a byte (`prefix`).
#[derive(Clone, Copy)]
pub enum Input<'a> {
    Bytes(&'a [u8]),
    Host {
        input: &'a HostInput<'a>,
        len: usize,
    },
}

impl<'a> From<&'a [u8]> for Input<'a> {
    fn from(bytes: &'a [u8]) -> Self {
        Input::Bytes(bytes)
    }
}

impl<'a> From<&'a Vec<u8>> for Input<'a> {
    fn from(bytes: &'a Vec<u8>) -> Self {
        Input::Bytes(bytes)
    }
}

impl<'a, const N: usize> From<&'a [u8; N]> for Input<'a> {
    fn from(bytes: &'a [u8; N]) -> Self {
        Input::Bytes(bytes)
    }
}

impl<'a> From<&'a HostInput<'a>> for Input<'a> {
    fn from(input: &'a HostInput<'a>) -> Self {
        Input::Host {
            input,
            len: input.len,
        }
    }
}

impl<'a> Input<'a> {
    pub fn len(&self) -> usize {
        match self {
            Input::Bytes(bytes) => bytes.len(),
            Input::Host { len, .. } => *len,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The first `len` bytes of the input.
    pub fn prefix(self, len: usize) -> Self {
        match self {
            Input::Bytes(bytes) => Input::Bytes(&bytes[..len]),
            Input::Host { input, len: whole } => {
                assert!(len <= whole, "a prefix past the input's end");
                Input::Host { input, len }
            }
        }
    }

    /// Gives `take` the bytes from `offset` on in order, in pieces, until it returns false.
    pub fn pieces_from(self, mut offset: usize, mut take: impl FnMut(&[u8]) -> bool) {
        match self {
            Input::Bytes(bytes) => {
                take(&bytes[offset..]);
            }
            Input::Host { input, len } => {
                while offset < len {
                    let piece = input.at(offset, |bytes| {
                        let bytes = &bytes[..bytes.len().min(len - offset)];
                        (bytes.len(), take(bytes))
                    });
                    match piece {
                        Ok((read, true)) => offset += read,
                        Ok((_, false)) | Err(_) => break,
                    }
                }
            }
        }
    }

    /// `made`, which a reading of this input gave, or the host's failure of that reading: what a
    /// reading cut short gave is no answer about the input.
    pub fn whole<T>(self, made: T) -> Result<T, String> {
        match self {
            Input::Host { input, .. } if input.failed.get() => Err(HOST_READ_FAILED.to_string()),
            _ => Ok(made),
        }
    }
}

impl InputBytes for Input<'_> {
    type Reader<'a>
        = InputReader<'a>
    where
        Self: 'a;

    fn reader(&self) -> InputReader<'_> {
        match *self {
            Input::Bytes(bytes) => InputReader::Bytes(bytes),
            Input::Host { input, len } => InputReader::Host {
                input,
                offset: 0,
                len,
            },
        }
    }
}

/// A reading of an `Input` from its start.
pub enum InputReader<'a> {
    Bytes(&'a [u8]),
    Host {
        input: &'a HostInput<'a>,
        offset: usize,
        len: usize,
    },
}

impl BytesReader for InputReader<'_> {
    type Growth = ToTheEnd;

    fn left(&self) -> usize {
        match self {
            InputReader::Bytes(bytes) => bytes.len(),
            InputReader::Host { offset, len, .. } => len - offset,
        }
    }
}

impl Read for InputReader<'_> {
    /// Fills `into` over the ends of the windows, unless the input ends (`BytesReader`).
    fn read(&mut self, into: &mut [u8]) -> io::Result<usize> {
        match self {
            InputReader::Bytes(bytes) => bytes.read(into),
            InputReader::Host { input, offset, len } => {
                let asked = into.len().min(*len - *offset);
                let mut done = 0;
                while done < asked {
                    let into = &mut into[done..asked];
                    done += input.at(*offset + done, |bytes| {
                        let read = into.len().min(bytes.len());
                        into[..read].copy_from_slice(&bytes[..read]);
                        read
                    })?;
                }
                *offset += asked;
                Ok(asked)
            }
        }
    }
}

#[cfg(target_arch = "wasm32")]
fn window_len() -> usize {
    WINDOW
}

/// Asks the host for the bytes of input `number` from `offset`; false where it could not read them.
#[cfg(target_arch = "wasm32")]
fn read_host(number: u32, offset: usize, into: &mut [u8]) -> bool {
    // SAFETY: the host writes exactly `into.len()` bytes at the pointer during the call
    // (docs/web/abi_v2.md §3).
    unsafe { host_input_read(number, offset as u32, into.as_mut_ptr(), into.len() as u32) == 0 }
}

#[cfg(not(target_arch = "wasm32"))]
use double::{read_host, window_len};

/// The host of native tests: the inputs of this thread.
#[cfg(not(target_arch = "wasm32"))]
pub mod double {
    use std::cell::RefCell;

    #[derive(Default)]
    pub struct Host {
        /// The bytes of each input, by number.
        pub inputs: Vec<Vec<u8>>,
        /// The length of a window.
        pub window: usize,
        /// The number of reads that the host answers before it fails.
        pub answers: Option<usize>,
        /// The reads so far: input, offset, length.
        pub reads: Vec<(u32, usize, usize)>,
    }

    thread_local! {
        static HOST: RefCell<Host> = RefCell::default();
    }

    /// Makes `host` the host of this thread and returns the one before it.
    pub fn set(host: Host) -> Host {
        HOST.replace(host)
    }

    pub(super) fn window_len() -> usize {
        HOST.with_borrow(|host| host.window)
    }

    pub(super) fn read_host(number: u32, offset: usize, into: &mut [u8]) -> bool {
        HOST.with_borrow_mut(|host| {
            let answered = host
                .answers
                .is_none_or(|answers| host.reads.len() < answers);
            host.reads.push((number, offset, into.len()));
            if answered {
                let bytes = &host.inputs[number as usize];
                into.copy_from_slice(&bytes[offset..offset + into.len()]);
            }
            answered
        })
    }
}
