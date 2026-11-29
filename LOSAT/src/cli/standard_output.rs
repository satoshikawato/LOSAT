//! The process's standard output and standard error as LOSAT's command line writes them: with no
//! buffer of Rust's.
//!
//! Rust's `std::io::Stdout` is line-buffered. A write that fails leaves up to 1023 bytes of it in
//! that buffer, and a later write or the flush at the exit writes them once the failure has
//! passed (`EAGAIN` on a non-blocking standard output, a device that gets space back). NCBI's
//! programs lose those bytes: a failed write leaves glibc's buffer of `cout` empty
//! (`crate::writedb::cout`). [`standard_output`] passes each write to the device at once and
//! keeps nothing (line RG item KC-11b-2). A write's error is the device's (a full device, a
//! descriptor opened only for reading), as NCBI's write gets it. Rust's `Stdout` and
//! `std::io::Stderr` both count a write that fails with `EBADF` (a descriptor opened only for
//! reading) as done; [`standard_error`] writes descriptor 2 as [`standard_output`] writes
//! descriptor 1, so that its writes fail there as Python's do (`cleanup-blastdb-volumes.py`, item
//! RG-KB 9a-3).
//!
//! What a failed write loses is up to the writer above. The stream states of NCBI
//! (`crate::writedb::cout`, `crate::ncbi_app::files::OutputFile`, rpsbproc's report) drop the
//! bytes of the failed write and write nothing after it. Where that cuts the output follows
//! each writer's own write sizes; NCBI's for the tools' records are item T8a's (line RG-T5).
//! A `std::io::BufWriter` keeps the bytes. The search programs' report stream
//! (`crate::report::ostream::ReportStream`) holds NCBI's buffer of `cout` over this device.
//!
//! On Unix the Rust runtime opens `/dev/null` on a standard descriptor that is closed when the
//! process starts, before `main`; [`closed_at_start`] tells which of descriptors 1 and 2 were
//! closed then, as Python sees them when its interpreter starts.
//!
//! The library leaves the process's standard output to `Stdout`, which its caller shares.

/// The process's standard output or standard error, written with no buffer ([`standard_output`],
/// [`standard_error`]).
pub(crate) struct StandardStream(Device);

/// Where [`StandardStream`] writes.
enum Device {
    /// Descriptor 1 or 2 (`STD_OUTPUT_HANDLE` or `STD_ERROR_HANDLE` on Windows) viewed as a file
    /// and never closed.
    #[cfg(any(unix, windows, target_os = "wasi"))]
    Raw(std::mem::ManuallyDrop<std::fs::File>),
    /// A Windows console (`GetConsoleMode` succeeds on the handle): Rust's `Stdout` or `Stderr`
    /// over it, which writes to it with the console's wide-character call: UTF-8 is converted to
    /// UTF-16, and bytes that are not UTF-8 are refused (`InvalidData`). This flushes it after
    /// each write, so `Stdout`'s line buffer holds nothing between writes.
    #[cfg(windows)]
    Console(Box<dyn std::io::Write + Send>),
    /// No such stream: a Windows process started without the handle, or a target that has no
    /// standard streams. Writes succeed and go nowhere, as they do through Rust's `Stdout`.
    #[cfg(not(any(unix, target_os = "wasi")))]
    Missing,
}

/// The process's standard output, written with no buffer ([`StandardStream`]). Rust's
/// standard library writes its `Stdout` the same way under its line buffer: descriptor 1 in a
/// `ManuallyDrop`, or on Windows the handle, with a console written as UTF-16.
/// `blastinput::input_files` reads the standard input the same way.
pub(crate) fn standard_output() -> StandardStream {
    #[cfg(any(unix, target_os = "wasi"))]
    {
        use std::os::fd::AsRawFd;
        raw(std::io::stdout().as_raw_fd())
    }
    #[cfg(windows)]
    {
        windows_stream(std::io::stdout())
    }
    #[cfg(not(any(unix, windows, target_os = "wasi")))]
    {
        StandardStream(Device::Missing)
    }
}

/// The process's standard error, written as [`standard_output`] writes standard output:
/// descriptor 2, or on Windows its handle.
pub(crate) fn standard_error() -> StandardStream {
    #[cfg(any(unix, target_os = "wasi"))]
    {
        use std::os::fd::AsRawFd;
        raw(std::io::stderr().as_raw_fd())
    }
    #[cfg(windows)]
    {
        windows_stream(std::io::stderr())
    }
    #[cfg(not(any(unix, windows, target_os = "wasi")))]
    {
        StandardStream(Device::Missing)
    }
}

/// Descriptor `fd` (1 or 2) as a [`StandardStream`].
#[cfg(any(unix, target_os = "wasi"))]
fn raw(fd: std::os::fd::RawFd) -> StandardStream {
    use std::os::fd::FromRawFd;
    // SAFETY: descriptors 1 and 2 stay open for the whole process. On Unix the Rust runtime opens
    // `/dev/null` there before `main` if one was closed; on WASI they are the host's standard
    // output and standard error. LOSAT never closes them. The `File` sits in a `ManuallyDrop`
    // that is never dropped, so it only borrows the descriptor and never closes it.
    let file = unsafe { std::fs::File::from_raw_fd(fd) };
    StandardStream(Device::Raw(std::mem::ManuallyDrop::new(file)))
}

/// Rust's `Stdout` or `Stderr` `stream` as a [`StandardStream`]: its handle, or the stream itself
/// on a console.
#[cfg(windows)]
fn windows_stream<S>(stream: S) -> StandardStream
where
    S: std::io::Write + std::os::windows::io::AsRawHandle + Send + 'static,
{
    use std::os::windows::io::FromRawHandle;
    let handle = stream.as_raw_handle();
    if handle.is_null() {
        return StandardStream(Device::Missing);
    }
    let mut mode = 0u32;
    // SAFETY: `GetConsoleMode` only reads the handle it is given and writes the `u32` it is
    // given. The handle is the process's standard output or standard error, open for the call.
    // The call fails (returns 0) on a handle that is not a console, including the pipes of an
    // msys or cygwin terminal.
    let console =
        unsafe { windows_sys::Win32::System::Console::GetConsoleMode(handle, &mut mode) != 0 };
    if console {
        return StandardStream(Device::Console(Box::new(stream)));
    }
    // SAFETY: the standard output and standard error handles stay open for the whole process and
    // LOSAT never closes them. The `File` sits in a `ManuallyDrop` that is never dropped, so it
    // only borrows the handle and never closes it.
    let file = unsafe { std::fs::File::from_raw_handle(handle) };
    StandardStream(Device::Raw(std::mem::ManuallyDrop::new(file)))
}

/// Whether descriptor 1 and descriptor 2 were closed when the process started, as Python 3.13
/// tests them for `sys.stdout` and `sys.stderr` (`fcntl`'s `F_GETFD` fails on the descriptor; the
/// stream is `None` then). On Unix `at_start` records them before `main`; on Windows a missing
/// handle is a closed one. Elsewhere (WASI) both count as open.
pub(crate) fn closed_at_start() -> (bool, bool) {
    #[cfg(unix)]
    {
        let closed = at_start::CLOSED.load(std::sync::atomic::Ordering::Relaxed);
        (
            (closed & at_start::OUTPUT) != 0,
            (closed & at_start::ERROR) != 0,
        )
    }
    #[cfg(windows)]
    {
        use std::os::windows::io::AsRawHandle;
        (
            std::io::stdout().as_raw_handle().is_null(),
            std::io::stderr().as_raw_handle().is_null(),
        )
    }
    #[cfg(not(any(unix, windows)))]
    {
        (false, false)
    }
}

/// The record of the standard descriptors closed at the process's start ([`closed_at_start`]).
/// The system's loader runs its `record` among the program's initializers (ELF's
/// `.init_array`, Mach-O's `__mod_init_func`), before `main` and so before the Rust runtime opens
/// `/dev/null` on a closed standard descriptor.
#[cfg(unix)]
mod at_start {
    use std::sync::atomic::{AtomicU8, Ordering};

    /// The bit of descriptor 1 in [`CLOSED`].
    pub(super) const OUTPUT: u8 = 1;
    /// The bit of descriptor 2 in [`CLOSED`].
    pub(super) const ERROR: u8 = 2;
    /// The bits of the standard descriptors that were closed at the start.
    pub(super) static CLOSED: AtomicU8 = AtomicU8::new(0);

    /// Records which of descriptors 1 and 2 are closed (`fcntl`'s `F_GETFD` fails with `EBADF`).
    extern "C" fn record() {
        let mut closed = 0;
        if rustix::io::fcntl_getfd(rustix::stdio::stdout()) == Err(rustix::io::Errno::BADF) {
            closed |= OUTPUT;
        }
        if rustix::io::fcntl_getfd(rustix::stdio::stderr()) == Err(rustix::io::Errno::BADF) {
            closed |= ERROR;
        }
        CLOSED.store(closed, Ordering::Relaxed);
    }

    /// `record` among the program's initializers.
    #[used]
    #[cfg_attr(target_vendor = "apple", link_section = "__DATA,__mod_init_func")]
    #[cfg_attr(not(target_vendor = "apple"), link_section = ".init_array")]
    static RECORD: extern "C" fn() = record;
}

impl std::io::Write for StandardStream {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &mut self.0 {
            #[cfg(any(unix, windows, target_os = "wasi"))]
            Device::Raw(file) => std::io::Write::write(&mut **file, buf),
            #[cfg(windows)]
            Device::Console(stdout) => {
                std::io::Write::write_all(stdout, buf)?;
                std::io::Write::flush(stdout)?;
                Ok(buf.len())
            }
            #[cfg(not(any(unix, target_os = "wasi")))]
            Device::Missing => Ok(buf.len()),
        }
    }

    /// The device's own gathered write (`writev` of the descriptor), so that the bytes that NCBI's
    /// buffer holds and the bytes after them reach it as one write where NCBI's stream writes them
    /// so (`report::ostream`'s device writes). A console writes each part.
    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        match &mut self.0 {
            #[cfg(any(unix, windows, target_os = "wasi"))]
            Device::Raw(file) => std::io::Write::write_vectored(&mut **file, bufs),
            #[cfg(windows)]
            Device::Console(stdout) => {
                let Some(first) = bufs.iter().find(|buf| !buf.is_empty()) else {
                    return Ok(0);
                };
                std::io::Write::write_all(stdout, first)?;
                std::io::Write::flush(stdout)?;
                Ok(first.len())
            }
            #[cfg(not(any(unix, target_os = "wasi")))]
            Device::Missing => Ok(bufs.iter().map(|buf| buf.len()).sum()),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
#[path = "standard_output_tests.rs"]
mod tests;
