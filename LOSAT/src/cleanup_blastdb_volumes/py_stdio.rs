//! Python 3.13's standard output and standard error as NCBI BLAST+ 2.17.0's
//! `cleanup-blastdb-volumes.py` writes them ([`PyStdStream`]), and the way the interpreter ends a
//! run ([`end`]).
//!
//! Python's `sys.stdout` and `sys.stderr` each have two layers over the device. The text layer
//! (`TextIOWrapper`) keeps the bytes of each write pending until they reach [`TEXT_CHUNK`] bytes
//! or, where it is line-buffered (standard output on a terminal, standard error always), a write
//! holds a `\n` or `\r`; it then hands all of them to the buffer in one write and forgets them,
//! whether or not that write succeeds, and a line-buffered layer then flushes the buffer. A write
//! of [`TEXT_CHUNK`] bytes or more first hands on what is pending. The buffer (`BufferedWriter`)
//! is the size of the device's block (`st_blksize`, [`block_sizes`]). It copies a write shorter
//! than its buffer into the room left; any other write first writes the bytes it holds, then
//! writes the new bytes directly until fewer than a buffer's worth are left, and holds that tail.
//! A failed write of the held bytes keeps the bytes the device did not take, and the new bytes
//! are lost; a failed direct write loses the rest of its bytes. Where the device would block
//! (`EAGAIN`), the buffer holds what fits instead and reports `BlockingIOError`. Both layers write
//! through [`write_device_down_to`], the write loop that LOSAT's report streams also use.
//!
//! The interpreter ends every run the same way, whether the script returns, calls `sys.exit` or
//! raises: it flushes standard error and then standard output and ignores a failure, prints the
//! traceback to standard error if there is one, and flushes both again as it finalizes. There a
//! failed flush of standard output prints `Exception ignored on flushing sys.stdout:` with the
//! error to standard error, and a failed flush of either stream makes the exit status `120`. It
//! then closes standard error and standard output, in that order: the text layer's close flushes
//! the buffer and the buffer's close flushes it once more, both silent (observed from NCBI BLAST+
//! 2.17.0's script under Python 3.13.3, item RG-KB 9a-3: two more writes of the held bytes after
//! the message).
//!
//! Where descriptor 1 or 2 is closed when the interpreter starts, `sys.stdout` or `sys.stderr` is
//! `None` ([`PyStdStream::none`], `crate::cli::closed_at_start`): `print` to it writes nothing,
//! and so do a traceback and the report of an ignored exception to a `None` standard error; the
//! end neither flushes nor closes it. `print` to `sys.stderr` then writes to standard output,
//! and `argparse` writes its help, version and usage to the other stream and drops its error line
//! (observed from the script under Python 3.13.3, item RG-KB 9a-3).
//!
//! Where descriptor 0, 1 or 2 is a directory when the interpreter starts, Python stops before the
//! script runs, with status 1: nothing is parsed or removed, and standard output gets nothing
//! ([`stops_at_start`]).

use std::io::Write;

use crate::report::ostream::{write_device, write_device_down_to};

/// The bytes Python's text layer keeps pending before it hands them to the buffer (its chunk).
const TEXT_CHUNK: usize = 8192;

/// Python 3.13's buffer size where the device's `st_blksize` is not known (`io.DEFAULT_BUFFER_SIZE`).
pub(super) const DEFAULT_BUFFER_SIZE: usize = 8192;

/// The sizes of Python's buffers over standard output and standard error: each device's
/// `st_blksize` where it is above 1 (`4096` on Linux pipes, files and `/dev/full`), else
/// [`DEFAULT_BUFFER_SIZE`].
pub(super) fn block_sizes() -> (usize, usize) {
    #[cfg(unix)]
    {
        fn of(fd: impl std::os::fd::AsFd) -> usize {
            rustix::fs::fstat(fd)
                .ok()
                .and_then(|st| usize::try_from(st.st_blksize).ok())
                .filter(|&b| b > 1)
                .unwrap_or(DEFAULT_BUFFER_SIZE)
        }
        (of(std::io::stdout()), of(std::io::stderr()))
    }
    #[cfg(not(unix))]
    {
        (DEFAULT_BUFFER_SIZE, DEFAULT_BUFFER_SIZE)
    }
}

/// The status of Python 3.13's start where it stops before NCBI BLAST+ 2.17.0's script runs:
/// descriptor 0, 1 or 2 is a directory (`crate::cli::first_directory`; Python's `init_sys_streams`
/// fails). Python then reports a fatal error on descriptor 2 and exits with status `1`; LOSAT
/// writes [`directory_line`] there, unless descriptor 2 was closed at the start (`err_closed`),
/// and returns `Some(1)`. `None` where the start goes on.
pub(super) fn stops_at_start(err_closed: bool) -> Option<i32> {
    let fd = crate::cli::first_directory()?;
    if !err_closed {
        let _ = crate::cli::standard_error().write_all(directory_line(fd).as_bytes());
    }
    Some(1)
}

/// LOSAT's words for Python's fatal error where standard descriptor `fd` (0, 1 or 2) is a
/// directory at the start (Python's `Fatal Python error: init_sys_streams:` report, which names
/// the interpreter's state and thread).
pub(super) fn directory_line(fd: usize) -> String {
    let stream = match fd {
        0 => "input",
        1 => "output",
        _ => "error",
    };
    format!("Error: standard {stream} is a directory\n")
}

/// Python 3.13's `sys.stdout` or `sys.stderr` over `device` (module documentation): the text
/// layer's pending bytes and the buffer's bytes; no device where it is `None`.
pub(crate) struct PyStdStream<'a> {
    device: Option<&'a mut dyn Write>,
    /// The text layer's pending bytes.
    pending: Vec<u8>,
    /// The buffer up to the end of its bytes; the device took those before `held_from`.
    buffer: Vec<u8>,
    held_from: usize,
    /// The buffer's size.
    size: usize,
    /// The text layer hands on and flushes each write that holds `\n` or `\r`.
    line_buffered: bool,
}

impl<'a> PyStdStream<'a> {
    /// A stream over `device`, line-buffered or not, with a buffer of `size` bytes.
    pub(crate) fn new(device: &'a mut dyn Write, line_buffered: bool, size: usize) -> Self {
        let size = size.max(1);
        Self {
            device: Some(device),
            pending: Vec::with_capacity(TEXT_CHUNK),
            buffer: Vec::with_capacity(size),
            held_from: 0,
            size,
            line_buffered,
        }
    }

    /// `None` in place of the stream (module documentation): writes go nowhere and succeed.
    pub(crate) fn none() -> Self {
        Self {
            device: None,
            pending: Vec::new(),
            buffer: Vec::new(),
            held_from: 0,
            size: 1,
            line_buffered: false,
        }
    }

    /// Whether the stream is `None`.
    pub(crate) fn is_none(&self) -> bool {
        self.device.is_none()
    }

    /// `print` of `prefix` + `text`: the line's text and then its `\n`, as two writes.
    pub(crate) fn print_line(&mut self, prefix: &[u8], text: &[u8]) -> std::io::Result<()> {
        self.write_text(&[prefix, text])?;
        self.write_text(&[b"\n"])
    }

    /// One write of the text `parts` to the text layer.
    pub(crate) fn write_text(&mut self, parts: &[&[u8]]) -> std::io::Result<()> {
        if self.is_none() {
            return Ok(());
        }
        let len: usize = parts.iter().map(|part| part.len()).sum();
        let line_end = self.line_buffered
            && parts
                .iter()
                .any(|part| part.iter().any(|&b| b == b'\n' || b == b'\r'));
        if len >= TEXT_CHUNK {
            self.hand_on()?;
        }
        for part in parts {
            self.pending.extend_from_slice(part);
        }
        if self.pending.len() >= TEXT_CHUNK || line_end {
            self.hand_on()?;
        }
        if line_end {
            self.flush_buffer()?;
        }
        Ok(())
    }

    /// The close of both layers: the text layer's flush and then the buffer's, both silent.
    fn close(&mut self) {
        let _ = self.flush();
        let _ = self.flush_buffer();
    }

    /// The text layer's flush: its pending bytes to the buffer, then the buffer's to the device.
    fn flush(&mut self) -> std::io::Result<()> {
        self.hand_on()?;
        self.flush_buffer()
    }

    /// Hands the pending bytes to the buffer in one write; they are gone whatever the write does.
    fn hand_on(&mut self) -> std::io::Result<()> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let pending = std::mem::take(&mut self.pending);
        let written = self.buffer_write(&pending);
        self.pending = pending;
        self.pending.clear();
        written
    }

    /// The buffer's write of `data` (module documentation).
    fn buffer_write(&mut self, data: &[u8]) -> std::io::Result<()> {
        if data.len() < self.size && data.len() <= self.size - self.buffer.len() {
            self.buffer.extend_from_slice(data);
            return Ok(());
        }
        if let Err(e) = self.flush_buffer() {
            if e.kind() != std::io::ErrorKind::WouldBlock {
                return Err(e);
            }
            // Make room: keep only the bytes the device did not take, then hold what fits.
            self.buffer.drain(..self.held_from);
            self.held_from = 0;
            let room = self.size - self.buffer.len();
            let fits = data.len().min(room);
            self.buffer.extend_from_slice(&data[..fits]);
            return if fits == data.len() { Ok(()) } else { Err(e) };
        }
        let Some(device) = self.device.as_deref_mut() else {
            return Ok(());
        };
        let mut landed = 0u64;
        let written = write_device_down_to(device, &mut landed, data, &[], self.size);
        let rest = &data[usize::try_from(landed)
            .unwrap_or(data.len())
            .min(data.len())..];
        match written {
            Ok(()) => {
                self.buffer.extend_from_slice(rest);
                Ok(())
            }
            // The device would block with `rest` (a buffer's worth or more) left: hold a buffer's
            // worth; only a tail of exactly one buffer is held in full.
            Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                self.buffer
                    .extend_from_slice(&rest[..self.size.min(rest.len())]);
                if rest.len() > self.size {
                    Err(e)
                } else {
                    Ok(())
                }
            }
            Err(e) => Err(e),
        }
    }

    /// The buffer's flush: writes the bytes it holds; a failure keeps those the device did not
    /// take.
    fn flush_buffer(&mut self) -> std::io::Result<()> {
        let Some(device) = self.device.as_deref_mut() else {
            return Ok(());
        };
        let mut landed = 0u64;
        let written = write_device(device, &mut landed, &self.buffer[self.held_from..]);
        self.held_from += usize::try_from(landed).unwrap_or(0);
        written?;
        self.buffer.clear();
        self.held_from = 0;
        device.flush()
    }
}

/// Ends the run as the interpreter does (module documentation) and returns the exit status:
/// `outcome`'s status, or `1` after writing its failure (LOSAT's line where Python prints a
/// traceback) to `err`, or `120` where the last flush of `out` or `err` fails.
pub(crate) fn end(
    outcome: Result<i32, String>,
    out: &mut PyStdStream<'_>,
    err: &mut PyStdStream<'_>,
) -> i32 {
    let _ = err.flush();
    let _ = out.flush();
    let mut status = match outcome {
        Ok(status) => status,
        Err(failure) => {
            let _ = err.write_text(&[failure.as_bytes(), b"\n"]);
            let _ = err.flush();
            1
        }
    };
    if let Err(e) = out.flush() {
        if let Err(hook_error) =
            write_unraisable(err, b"Exception ignored on flushing sys.stdout:", &e)
        {
            // `sys.unraisablehook` failed: the interpreter reports its error the same way.
            let _ = write_unraisable(
                err,
                b"Exception ignored in sys.unraisablehook: <built-in function unraisablehook>",
                &hook_error,
            );
        }
        status = 120;
    }
    if err.flush().is_err() {
        status = 120;
    }
    err.close();
    out.close();
    status
}

/// Python's report of an exception it ignores (`sys.unraisablehook`) to `err`: the line `head`,
/// the error's line, then a flush; it stops at the first write that fails.
fn write_unraisable(
    err: &mut PyStdStream<'_>,
    head: &[u8],
    e: &std::io::Error,
) -> std::io::Result<()> {
    err.write_text(&[head, b"\n"])?;
    err.write_text(&[format_py_os_error(e).as_bytes(), b"\n"])?;
    err.flush()
}

/// LOSAT's line for a failed write of standard output or standard error, where Python prints the
/// `OSError`'s traceback (exit status `1`).
pub(super) fn write_failed(e: &std::io::Error) -> String {
    format!("Error: failed to write output: {e}")
}

/// Formats `e` as Python 3.13 prints an `OSError` from a write: the class Python gives its error
/// number (`BrokenPipeError: [Errno 32] Broken pipe`, `OSError: [Errno 28] No space left on
/// device`), and the buffer's own `BlockingIOError` where the device would block.
fn format_py_os_error(e: &std::io::Error) -> String {
    let class = py_os_error_class(e);
    match e.raw_os_error() {
        Some(code) if e.kind() == std::io::ErrorKind::WouldBlock => {
            format!("{class}: [Errno {code}] write could not complete without blocking")
        }
        Some(code) => {
            let raw = e.to_string();
            let suffix = format!(" (os error {code})");
            let desc = raw.strip_suffix(&suffix).unwrap_or(&raw);
            format!("{class}: [Errno {code}] {desc}")
        }
        None => format!("{class}: {e}"),
    }
}

/// The `OSError` subclass Python 3.13 raises for `e`'s error number (`Objects/exceptions.c`,
/// `_PyExc_InitState`), or for its kind where it has none.
fn py_os_error_class(e: &std::io::Error) -> &'static str {
    #[cfg(unix)]
    if let Some(code) = e.raw_os_error() {
        use rustix::io::Errno;
        return match Errno::from_raw_os_error(code) {
            Errno::AGAIN | Errno::ALREADY | Errno::INPROGRESS => "BlockingIOError",
            Errno::CHILD => "ChildProcessError",
            Errno::PIPE | Errno::SHUTDOWN => "BrokenPipeError",
            Errno::CONNABORTED => "ConnectionAbortedError",
            Errno::CONNREFUSED => "ConnectionRefusedError",
            Errno::CONNRESET => "ConnectionResetError",
            Errno::EXIST => "FileExistsError",
            Errno::NOENT => "FileNotFoundError",
            Errno::ISDIR => "IsADirectoryError",
            Errno::NOTDIR => "NotADirectoryError",
            Errno::INTR => "InterruptedError",
            Errno::ACCESS | Errno::PERM => "PermissionError",
            Errno::SRCH => "ProcessLookupError",
            Errno::TIMEDOUT => "TimeoutError",
            _ => "OSError",
        };
    }
    match e.kind() {
        std::io::ErrorKind::WouldBlock => "BlockingIOError",
        std::io::ErrorKind::BrokenPipe => "BrokenPipeError",
        std::io::ErrorKind::PermissionDenied => "PermissionError",
        std::io::ErrorKind::ConnectionReset => "ConnectionResetError",
        _ => "OSError",
    }
}

#[cfg(test)]
#[path = "py_stdio_tests.rs"]
mod tests;
