//! Python 3.13's standard output as NCBI BLAST+ 2.17.0's `cleanup-blastdb-volumes.py` writes it
//! ([`PyStdout`]), and the way the interpreter ends a run ([`PyStdout::end`]).
//!
//! Python's `sys.stdout` has two layers over the device. Its text layer (`TextIOWrapper`) keeps the
//! bytes of each write pending until they reach [`TEXT_CHUNK`] bytes or, on a terminal, a write
//! holds a `\n` or `\r`; it then hands all of them to the buffer in one write and forgets them,
//! whether or not that write succeeds. Its buffer (`BufferedWriter`) is the size of the device's
//! block (`st_blksize`, [`block_size`]). It copies a write shorter than its buffer into the room
//! left; any other write first writes the bytes it holds, then writes the new bytes directly until
//! fewer than a buffer's worth are left, and holds that tail. A failed write of the held bytes keeps
//! the bytes the device did not take, and the new bytes are lost; a failed direct write loses the
//! rest of its bytes. Where the device would block (`EAGAIN`), the buffer holds what fits instead
//! and reports `BlockingIOError`. Each layer writes through [`write_device_down_to`], the one write
//! loop of LOSAT's output streams.
//!
//! The interpreter ends every run the same way, whether the script returns, calls `sys.exit` or
//! raises: it flushes standard output and ignores a failure, prints the traceback if there is one,
//! and flushes again as it finalizes, where a failure prints `Exception ignored on flushing
//! sys.stdout:` with the error and makes the exit status `120`. It then closes standard output: the
//! text layer's close flushes the buffer and the buffer's close flushes it once more, both silent
//! (observed from NCBI BLAST+ 2.17.0's script under Python 3.13.3, item RG-KB 9a-3: two more
//! writes of the held bytes after the message).

use std::io::Write;

use crate::report::ostream::{write_device, write_device_down_to};

/// The bytes Python's text layer keeps pending before it hands them to the buffer (its chunk).
const TEXT_CHUNK: usize = 8192;

/// Python 3.13's buffer size where the device's `st_blksize` is not known (`io.DEFAULT_BUFFER_SIZE`).
pub(super) const DEFAULT_BUFFER_SIZE: usize = 8192;

/// The size of Python's buffer over standard output: the device's `st_blksize` where it is above
/// 1 (`4096` on Linux pipes, files and `/dev/full`), else [`DEFAULT_BUFFER_SIZE`].
pub(super) fn block_size() -> usize {
    #[cfg(unix)]
    {
        rustix::fs::fstat(std::io::stdout())
            .ok()
            .and_then(|st| usize::try_from(st.st_blksize).ok())
            .filter(|&b| b > 1)
            .unwrap_or(DEFAULT_BUFFER_SIZE)
    }
    #[cfg(not(unix))]
    {
        DEFAULT_BUFFER_SIZE
    }
}

/// Python 3.13's `sys.stdout` over `device` (module documentation): the text layer's pending bytes
/// and the buffer's bytes.
pub(crate) struct PyStdout<'a> {
    device: &'a mut dyn Write,
    /// The text layer's pending bytes.
    pending: Vec<u8>,
    /// The buffer up to the end of its bytes; the device took those before `held_from`.
    buffer: Vec<u8>,
    held_from: usize,
    /// The buffer's size.
    size: usize,
    /// A terminal: the text layer hands on and flushes each write that holds `\n` or `\r`.
    line_buffered: bool,
}

impl<'a> PyStdout<'a> {
    /// Standard output over `device`, line-buffered on a terminal, with a buffer of `size` bytes.
    pub(crate) fn new(device: &'a mut dyn Write, line_buffered: bool, size: usize) -> Self {
        let size = size.max(1);
        Self {
            device,
            pending: Vec::with_capacity(TEXT_CHUNK),
            buffer: Vec::with_capacity(size),
            held_from: 0,
            size,
            line_buffered,
        }
    }

    /// `print` of `prefix` + `path`: the line's text and then its `\n`, as two writes.
    pub(crate) fn print_line(&mut self, prefix: &[u8], path: &[u8]) -> std::io::Result<()> {
        self.write_text(&[prefix, path])?;
        self.write_text(&[b"\n"])
    }

    /// One write of the text `parts` to the text layer.
    pub(crate) fn write_text(&mut self, parts: &[&[u8]]) -> std::io::Result<()> {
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

    /// Ends the run as the interpreter does (module documentation) and returns the exit status:
    /// `outcome`'s status, or `1` after writing its failure (LOSAT's line where Python prints a
    /// traceback) to `err`, or `120` where the last flush fails (two silent flushes follow, the
    /// closes of the two layers).
    pub(crate) fn end(&mut self, outcome: Result<i32, String>, err: &mut dyn Write) -> i32 {
        let _ = self.flush();
        let status = match outcome {
            Ok(status) => status,
            Err(failure) => {
                let _ = writeln!(err, "{failure}");
                let _ = err.flush();
                1
            }
        };
        match self.flush() {
            Ok(()) => status,
            Err(e) => {
                let _ = writeln!(
                    err,
                    "Exception ignored on flushing sys.stdout:\n{}",
                    format_py_os_error(&e)
                );
                let _ = err.flush();
                // The close of each layer flushes the held bytes again and ignores a failure.
                let _ = self.flush_buffer();
                let _ = self.flush_buffer();
                120
            }
        }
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
        let mut landed = 0u64;
        let written = write_device_down_to(self.device, &mut landed, data, &[], self.size);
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
        let mut landed = 0u64;
        let written = write_device(self.device, &mut landed, &self.buffer[self.held_from..]);
        self.held_from += usize::try_from(landed).unwrap_or(0);
        written?;
        self.buffer.clear();
        self.held_from = 0;
        self.device.flush()
    }
}

/// LOSAT's line for a failed write of standard output, where Python prints the `OSError`'s
/// traceback (exit status `1`).
pub(super) fn write_failed(e: &std::io::Error) -> String {
    format!("Error: failed to write output: {e}")
}

/// Formats `e` as Python 3.13 prints an `OSError` from a write of standard output: its class for
/// the error number (`BrokenPipeError: [Errno 32] Broken pipe`, `OSError: [Errno 28] No space
/// left on device`), and the buffer's own `BlockingIOError` where the device would block.
fn format_py_os_error(e: &std::io::Error) -> String {
    let class = match e.kind() {
        std::io::ErrorKind::BrokenPipe => "BrokenPipeError",
        std::io::ErrorKind::PermissionDenied => "PermissionError",
        std::io::ErrorKind::ConnectionReset => "ConnectionResetError",
        std::io::ErrorKind::WouldBlock => "BlockingIOError",
        _ => "OSError",
    };
    if let Some(code) = e.raw_os_error() {
        if e.kind() == std::io::ErrorKind::WouldBlock {
            return format!("{class}: [Errno {code}] write could not complete without blocking");
        }
        let raw = e.to_string();
        let suffix = format!(" (os error {code})");
        let desc = raw.strip_suffix(&suffix).unwrap_or(&raw);
        format!("{class}: [Errno {code}] {desc}")
    } else {
        format!("{class}: {e}")
    }
}

#[cfg(test)]
#[path = "py_stdout_tests.rs"]
mod tests;
