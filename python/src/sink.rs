//! `run_into`: the report of a search into a Python object, in chunks, as the search makes it.
//!
//! The search runs on a thread of its own, which never attaches to Python; the caller's thread
//! takes the chunks and makes every call of the object. So the object may itself call pylosat (the
//! caller's thread is in no thread pool of the search), and the GIL is free but for its calls.

use std::io::{self, Write};
use std::panic::resume_unwind;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::thread;

use pyo3::exceptions::{
    PyBaseException, PyBlockingIOError, PyOSError, PyOverflowError, PyTypeError,
};
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBool, PyBytes, PyType};

use crate::{exception, Failure};

/// The bytes that go to the object in one call. A chunk waits for the GIL once, up to 5 ms beside
/// a busy Python thread, so small ones would slow a large report; at most two exist at a time.
const CHUNK: usize = 1 << 20;

/// The stack of the search's thread: that of a main thread on Linux and macOS, on which the command
/// line runs the same code.
const STACK: usize = 8 << 20;

/// The search's side: the writer of its report.
pub(crate) struct Chunks<'a> {
    /// The chunk being filled: shorter than `CHUNK` between two writes.
    chunk: Vec<u8>,
    sender: SyncSender<Vec<u8>>,
    stopped: &'a AtomicBool,
}

impl Chunks<'_> {
    /// Hands over the rest of the report. Returns whether the caller had stopped taking it.
    fn end(self) -> bool {
        let stopped = self.stopped.load(Ordering::SeqCst);
        if !stopped && !self.chunk.is_empty() {
            // Refused only where the caller stops meanwhile, which has its own error then.
            let _ = self.sender.send(self.chunk);
        }
        stopped
    }
}

/// The error of a write after the caller stopped. The engine tells apart `Interrupted` (written
/// again) and `BrokenPipe`, which this is not.
fn refused() -> io::Error {
    io::Error::other("the output takes no more of the report")
}

impl Write for Chunks<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.stopped.load(Ordering::SeqCst) {
            return Err(refused());
        }
        if self.chunk.capacity() == 0 {
            self.chunk.reserve_exact(CHUNK);
        }
        let count = bytes.len().min(CHUNK - self.chunk.len());
        self.chunk.extend_from_slice(&bytes[..count]);
        if self.chunk.len() == CHUNK {
            let full = std::mem::take(&mut self.chunk);
            self.sender.send(full).map_err(|_| refused())?;
        }
        Ok(count)
    }

    /// Nothing: a flush of the engine's is no reason to hand over a small chunk.
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The caller's side. Its drop, on every way out of the caller's loop, stops the search: the next
/// write fails, and so does a `send` that waits.
struct Incoming<'a> {
    receiver: Receiver<Vec<u8>>,
    stopped: &'a AtomicBool,
}

impl Drop for Incoming<'_> {
    fn drop(&mut self) {
        self.stopped.store(true, Ordering::SeqCst);
    }
}

/// Gives each chunk to `take` until the search has ended or `take` fails.
fn take_all(
    py: Python<'_>,
    mut incoming: Incoming<'_>,
    mut take: impl FnMut(Vec<u8>) -> PyResult<()>,
) -> PyResult<()> {
    loop {
        // `&mut`: a `Receiver` is `Send`, a reference to it is not.
        let receiver = &mut incoming.receiver;
        let Ok(chunk) = py.detach(move || receiver.recv()) else {
            return Ok(());
        };
        take(chunk)?;
    }
}

/// Runs `work` on a thread of its own and gives what it writes to `take`, on this thread. Returns
/// what `work` returned and how the taking ended, after the thread's end; a panic of `work` goes
/// on here. The error is that of a thread that does not start.
fn beside<T: Send>(
    py: Python<'_>,
    work: impl FnOnce(Chunks<'_>) -> T + Send,
    take: impl FnMut(Vec<u8>) -> PyResult<()>,
) -> io::Result<(T, PyResult<()>)> {
    let stopped = AtomicBool::new(false);
    thread::scope(|scope| {
        // Made in here, so that a panic of `take` drops `incoming` before the scope waits for the
        // thread.
        let (sender, receiver) = sync_channel(0);
        let chunks = Chunks {
            chunk: Vec::new(),
            sender,
            stopped: &stopped,
        };
        let incoming = Incoming {
            receiver,
            stopped: &stopped,
        };
        let search = thread::Builder::new()
            .name("pylosat-run-into".into())
            .stack_size(STACK)
            .spawn_scoped(scope, move || work(chunks))?;
        let taken = take_all(py, incoming, take);
        match py.detach(|| search.join()) {
            Ok(result) => Ok((result, taken)),
            Err(panic) => resume_unwind(panic),
        }
    })
}

/// The object that takes the report.
struct Output<'a, 'py> {
    object: &'a Bound<'py, PyAny>,
    /// The bytes that it took.
    written: u64,
}

impl Output<'_, '_> {
    /// Writes a chunk: again with the rest, where the object took a part of it.
    fn take(&mut self, chunk: Vec<u8>) -> PyResult<()> {
        let py = self.object.py();
        let length = chunk.len();
        // New bytes objects, which the object may keep.
        let mut rest = PyBytes::new(py, &chunk);
        drop(chunk);
        let mut taken = 0;
        while taken < length {
            let returned = self.object.call_method1(intern!(py, "write"), (&rest,))?;
            let count = if !returned.is_none() {
                count_of(&returned, length - taken)?
            } else if is_raw(self.object)? {
                return Err(would_block(py, taken));
            } else {
                length - taken
            };
            taken += count;
            self.written += count as u64;
            if taken < length {
                rest = PyBytes::new(py, &rest.as_bytes()[count..]);
            }
        }
        Ok(())
    }

    fn flush(&self) -> PyResult<()> {
        let py = self.object.py();
        if let Some(flush) = self.object.getattr_opt(intern!(py, "flush"))? {
            flush.call0()?;
        }
        Ok(())
    }
}

/// The count that `write` returned for `length` bytes.
fn count_of(returned: &Bound<'_, PyAny>, length: usize) -> PyResult<usize> {
    let not_a_count = || {
        let kind = returned.get_type();
        PyTypeError::new_err(format!(
            "the output's write returned {kind}, not the number of bytes that it took"
        ))
    };
    // A bool is an int in Python, but no count: True would have the rest written again.
    if returned.is_instance_of::<PyBool>() {
        return Err(not_a_count());
    }
    let py = returned.py();
    match returned.extract::<usize>() {
        Ok(count) if (1..=length).contains(&count) => Ok(count),
        Err(error) if error.is_instance_of::<PyTypeError>(py) => Err(not_a_count()),
        Err(error) if !error.is_instance_of::<PyOverflowError>(py) => Err(error),
        _ => Err(PyOSError::new_err(format!(
            "the output's write returned {returned}, not a number of bytes from 1 to {length}"
        ))),
    }
}

/// Whether `None` from the object's `write` means that it took nothing (`io.RawIOBase`); any other
/// object's means that it took everything.
fn is_raw(object: &Bound<'_, PyAny>) -> PyResult<bool> {
    static RAW: PyOnceLock<Py<PyType>> = PyOnceLock::new();
    object.is_instance(RAW.import(object.py(), "io", "RawIOBase")?)
}

/// The error of Python's own buffered writer over a raw one that took nothing; `taken`: the bytes
/// of this chunk that went before.
fn would_block(py: Python<'_>, taken: usize) -> PyErr {
    let errno = py
        .import("errno")
        .and_then(|errno| errno.getattr("EAGAIN")?.extract::<i32>());
    match errno {
        Ok(errno) => {
            let text = "write could not complete without blocking";
            PyBlockingIOError::new_err((errno, text, taken))
        }
        Err(error) => error,
    }
}

/// Gives the object's own exception the count of the bytes it took, `bytes_written`. An exception
/// that takes no such attribute stays as it is.
fn set_bytes_written(py: Python<'_>, error: &PyErr, written: u64) {
    // Not the class's `__setattr__`, which a frozen dataclass refuses.
    let _ = py.get_type::<PyBaseException>().call_method1(
        intern!(py, "__setattr__"),
        (error.value(py), intern!(py, "bytes_written"), written),
    );
}

/// Makes `earlier` the context of `error`, behind the contexts that it has, as Python does for an
/// exception raised while `earlier` is handled.
fn set_context(py: Python<'_>, error: &PyErr, earlier: PyErr) {
    let mut last = error.clone_ref(py);
    let mut seen = vec![last.value(py).as_ptr()];
    while let Some(context) = last.context(py) {
        let place = context.value(py).as_ptr();
        if seen.contains(&place) {
            return;
        }
        seen.push(place);
        last = context;
    }
    last.set_context(py, Some(earlier));
}

/// Writes the report that `search` makes into `object`, flushes it and returns the diagnostics
/// that `search` returned. An error of the object comes back as it is; it stops the search, and
/// nothing more is written or flushed. A failed search has written its report up to the failure.
/// Either exception has the count of the bytes that the object took (`bytes_written`). What
/// `search` returns beside its result drops after the last use of the object.
pub(crate) fn run_into<'py, K: Send>(
    object: &Bound<'py, PyAny>,
    search: impl FnOnce(&mut Chunks<'_>) -> (Result<Vec<u8>, Failure>, K) + Send,
) -> PyResult<Bound<'py, PyBytes>> {
    let py = object.py();
    let mut output = Output { object, written: 0 };
    let work = |mut chunks: Chunks<'_>| {
        let (ran, kept) = search(&mut chunks);
        (ran, kept, chunks.end())
    };
    let ((ran, kept, stopped), taken) = beside(py, work, |chunk| output.take(chunk))?;
    let ended = taken.and_then(|()| output.flush());
    // The inputs, which can be large.
    py.detach(move || drop(kept));
    let ran = ran.map_err(|mut failure| {
        failure.written.bytes_written = Some(output.written);
        exception(failure)
    });
    let Err(error) = ended else {
        return Ok(PyBytes::new(py, &ran?));
    };
    set_bytes_written(py, &error, output.written);
    // A search that failed after the object did failed for that.
    if let (Err(failed), false) = (ran, stopped) {
        set_context(py, &error, failed);
    }
    Err(error)
}
