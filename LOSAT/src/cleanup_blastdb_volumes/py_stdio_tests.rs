use super::*;
use std::io;

/// What the device does with one write call.
#[derive(Clone, Copy)]
enum Step {
    /// Takes up to this many bytes.
    Take(usize),
    /// Fails with this error number.
    Fail(i32),
    /// Would block (`EAGAIN`).
    Block,
}

/// A device that follows `steps`, one per write call, then `then` for every later call; it
/// records each call's length and the bytes it took.
struct Device {
    steps: Vec<Step>,
    then: Step,
    calls: Vec<usize>,
    took: Vec<u8>,
}

impl Device {
    fn new(steps: &[Step], then: Step) -> Self {
        Self {
            steps: steps.iter().rev().copied().collect(),
            then,
            calls: Vec::new(),
            took: Vec::new(),
        }
    }
}

impl io::Write for Device {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.calls.push(buf.len());
        match self.steps.pop().unwrap_or(self.then) {
            Step::Take(n) => {
                let n = n.min(buf.len());
                self.took.extend_from_slice(&buf[..n]);
                Ok(n)
            }
            Step::Fail(code) => Err(io::Error::from_raw_os_error(code)),
            Step::Block => Err(io::Error::from(io::ErrorKind::WouldBlock)),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

const ALL: Step = Step::Take(usize::MAX);
/// `ENOSPC` on Linux (`/dev/full`), `EFBIG` (a file's size limit).
const ENOSPC: i32 = 28;
const EFBIG: i32 = 27;
/// `EPIPE` (a pipe whose reader closed it).
#[cfg(unix)]
const EPIPE: i32 = 32;

/// Writes `lines` lines of `len` bytes each (`print` of `len - 1` bytes) and ends with `outcome`;
/// returns the exit status and the error stream.
fn run_lines(
    device: &mut Device,
    line_buffered: bool,
    size: usize,
    lines: usize,
    len: usize,
    outcome: Result<i32, String>,
) -> (i32, String) {
    let text = vec![b'x'; len - 1];
    let mut stdout = PyStdStream::new(device, line_buffered, size);
    let mut outcome = outcome;
    for _ in 0..lines {
        if let Err(e) = stdout.print_line(b"", &text) {
            outcome = Err(write_failed(&e));
            break;
        }
    }
    end_run(&mut stdout, outcome)
}

/// Ends the run of `stdout` with `outcome` over a standard error that takes every write; returns
/// the exit status and the error stream's bytes.
fn end_run(stdout: &mut PyStdStream<'_>, outcome: Result<i32, String>) -> (i32, String) {
    let mut err = Vec::new();
    let status = end(
        outcome,
        stdout,
        &mut PyStdStream::new(&mut err, true, DEFAULT_BUFFER_SIZE),
    );
    (status, String::from_utf8(err).unwrap())
}

// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:159-161
#[test]
fn end_keeps_a_tail_shorter_than_the_buffer_and_drops_a_full_one() {
    // Pending bytes shorter than the buffer stay in it after the first flush fails, and the last
    // flush fails again: exit 120 after two writes, then the two closes write them once each.
    let mut device = Device::new(&[], Step::Fail(ENOSPC));
    let (status, err) = run_lines(&mut device, false, 4096, 1, 4095, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (120, vec![4095, 4095, 4095, 4095])
    );
    assert!(err.starts_with("Exception ignored on flushing sys.stdout:\nOSError: [Errno 28] "));
    // A buffer's worth or more goes to the device directly and is lost with the first flush:
    // the run's own status, one write.
    for len in [4096, 5000, 8191] {
        let mut device = Device::new(&[], Step::Fail(ENOSPC));
        let (status, err) = run_lines(&mut device, false, 4096, 1, len, Ok(0));
        assert_eq!(
            (status, device.calls.clone(), err),
            (0, vec![len], String::new())
        );
    }
    // After a failure the line comes after the flushed bytes, and a kept tail still ends 120.
    let mut device = Device::new(&[], Step::Fail(ENOSPC));
    let (status, err) = run_lines(&mut device, false, 4096, 1, 100, Err("Error: x".into()));
    assert_eq!(status, 120);
    assert!(err.starts_with("Error: x\nException ignored on flushing sys.stdout:\n"));
    let mut device = Device::new(&[], Step::Fail(ENOSPC));
    let (status, err) = run_lines(&mut device, false, 4096, 1, 4096, Err("Error: x".into()));
    assert_eq!((status, err.as_str()), (1, "Error: x\n"));
}

#[test]
fn partial_write_keeps_the_tail_and_fails_at_the_next_hand_on() {
    // 82 lines of 100 bytes reach the text layer's 8 KiB with the 82nd line's text (8199 bytes;
    // its `\n` stays pending). The device takes 5000 of them and then refuses (a file's size
    // limit): the 3199 left are held and the run goes on; the ends and the closes flush 3200.
    let mut device = Device::new(&[Step::Take(5000)], Step::Fail(EFBIG));
    let (status, err) = run_lines(&mut device, false, 4096, 82, 100, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (120, vec![8199, 3200, 3200, 3200, 3200])
    );
    assert_eq!(device.took.len(), 5000);
    assert!(err.starts_with("Exception ignored on flushing sys.stdout:\nOSError: [Errno 27] "));
    // The next 8200 bytes first flush the held 3199, which fails: the line's write fails, the
    // run stops there, and both ends' flushes and both closes fail on the same held bytes.
    let mut device = Device::new(&[Step::Take(5000)], Step::Fail(EFBIG));
    let (status, err) = run_lines(&mut device, false, 4096, 164, 100, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (120, vec![8199, 3199, 3199, 3199, 3199, 3199])
    );
    assert!(err.starts_with("Error: failed to write output: "));
    assert!(err.contains("\nException ignored on flushing sys.stdout:\n"));
    // A device that takes less leaves a buffer's worth or more: the rest is written directly,
    // that write fails and its bytes are lost (the run's failure, exit 1).
    let mut device = Device::new(&[Step::Take(1000)], Step::Fail(EFBIG));
    let (status, err) = run_lines(&mut device, false, 4096, 82, 100, Ok(0));
    assert_eq!((status, device.calls.clone()), (1, vec![8199, 7199]));
    assert!(err.starts_with("Error: failed to write output: ") && !err.contains("Exception"));
}

#[test]
fn a_large_buffer_holds_the_text_layers_chunks_until_it_is_full() {
    // A 64 KiB block (`st_blksize` of some network and ZFS mounts): seven chunks of the text
    // layer (8199 + 6 x 8200 bytes) fit, the eighth makes the buffer write them in one call and
    // hold it; the end writes it with the last `\n`.
    let mut device = Device::new(&[], ALL);
    let (status, _) = run_lines(&mut device, false, 65536, 8 * 82, 100, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (0, vec![8199 + 6 * 8200, 8201])
    );
    assert_eq!(device.took.len(), 8 * 8200);
}

#[test]
fn a_terminal_hands_on_each_line_end_and_keeps_bytes_whose_flush_failed() {
    // `\n` and `\r` both end a write's line on a terminal: the text before `print`'s `\n` goes
    // to the device at once when it holds a `\r`.
    let mut device = Device::new(&[], ALL);
    let mut stdout = PyStdStream::new(&mut device, true, 1024);
    stdout.print_line(b"a\rb", b"").unwrap();
    stdout.print_line(b"cd", b"").unwrap();
    assert_eq!(end_run(&mut stdout, Ok(0)).0, 0);
    assert_eq!(device.calls, vec![3, 1, 3]);
    assert_eq!(device.took, b"a\rb\ncd\n");
    // A failed flush of a line keeps it in the buffer: the run stops with the write's failure,
    // and the last flush and the two closes fail again (exit 120).
    let mut device = Device::new(&[], Step::Fail(5));
    let (status, err) = run_lines(&mut device, true, 1024, 3, 10, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (120, vec![10, 10, 10, 10, 10])
    );
    assert!(err.starts_with("Error: failed to write output: "));
}

#[test]
fn a_device_that_would_block_leaves_what_fits_in_the_buffer() {
    // The device takes 4096 bytes of a hand-on of 8199 and then would block: the buffer holds
    // 4096 of the 4103 left and the write fails with `BlockingIOError`; the two ends and the two
    // closes try the 4096 again (NCBI's script on an `O_NONBLOCK` pipe: the same six writes).
    let mut device = Device::new(&[Step::Take(4096)], Step::Block);
    let (status, err) = run_lines(&mut device, false, 4096, 82, 100, Ok(0));
    assert_eq!(
        (status, device.calls.clone()),
        (120, vec![8199, 4103, 4096, 4096, 4096, 4096])
    );
    assert!(err.starts_with("Error: failed to write output: "));
    assert!(err.contains("\nException ignored on flushing sys.stdout:\nBlockingIOError: "));
    // Exactly one buffer left: held in full, the write succeeds.
    let mut device = Device::new(&[Step::Take(4103)], Step::Block);
    let mut stdout = PyStdStream::new(&mut device, false, 4096);
    for _ in 0..82 {
        stdout.print_line(b"", &[b'x'; 99]).unwrap();
    }
    assert_eq!(stdout.buffer.len(), 4096);
    // A failed flush that would block makes room for what fits after the bytes the device took.
    let mut device = Device::new(&[Step::Take(1000)], Step::Block);
    let mut stdout = PyStdStream::new(&mut device, false, 4096);
    stdout.buffer_write(&[b'x'; 4000]).unwrap();
    stdout.buffer_write(&[b'y'; 900]).unwrap();
    assert_eq!((stdout.buffer.len(), stdout.held_from), (3000 + 900, 0));
    assert!(stdout.buffer_write(&[b'z'; 4000]).is_err());
    assert_eq!((stdout.buffer.len(), stdout.held_from), (4096, 0));
    assert_eq!(end_run(&mut stdout, Ok(0)).0, 120);
    assert_eq!(device.calls[..3], [4000, 3000, 3900]);
}

#[test]
fn a_write_of_a_chunk_or_more_first_hands_on_what_is_pending() {
    // Pending bytes go to the buffer before a write of `TEXT_CHUNK` bytes or more joins them, so
    // the buffer writes them on their own before the large write goes to the device.
    let mut device = Device::new(&[], ALL);
    let mut stdout = PyStdStream::new(&mut device, false, 4096);
    stdout.write_text(&[&[b'a'; 10]]).unwrap();
    stdout.write_text(&[&[b'b'; TEXT_CHUNK]]).unwrap();
    assert_eq!(end_run(&mut stdout, Ok(0)), (0, String::new()));
    assert_eq!(device.calls, vec![10, TEXT_CHUNK]);
}

/// One of standard output (`fd` 1) and standard error (`fd` 2) on a recording shared by both:
/// writes as `device` does and records each call's descriptor and length in `log`.
struct Shared<'a> {
    fd: u8,
    device: Device,
    log: &'a std::cell::RefCell<Vec<(u8, usize)>>,
}

impl io::Write for Shared<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.log.borrow_mut().push((self.fd, buf.len()));
        io::Write::write(&mut self.device, buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(unix)]
#[test]
fn the_end_writes_the_two_streams_in_the_interpreters_order() {
    // NCBI's script with standard output on a pipe its reader closed and a traceback (strace,
    // item RG-KB 9a-3): the first flush of the held line, the traceback, the last flush, its
    // message in two lines, and the two closes.
    let log = std::cell::RefCell::new(Vec::new());
    let mut out_device = Shared {
        fd: 1,
        device: Device::new(&[], Step::Fail(EPIPE)),
        log: &log,
    };
    let mut err_device = Shared {
        fd: 2,
        device: Device::new(&[], ALL),
        log: &log,
    };
    let mut stdout = PyStdStream::new(&mut out_device, false, 4096);
    let mut stderr = PyStdStream::new(&mut err_device, true, 4096);
    stdout.print_line(b"Remove", b"").unwrap();
    assert_eq!(end(Err("Error: x".into()), &mut stdout, &mut stderr), 120);
    assert_eq!(
        *log.borrow(),
        vec![(1, 7), (2, 9), (1, 7), (2, 42), (2, 40), (1, 7), (1, 7)]
    );
    assert_eq!(
        err_device.device.took,
        b"Error: x\nException ignored on flushing sys.stdout:\nBrokenPipeError: [Errno 32] Broken pipe\n"
    );
}

#[test]
fn a_failed_flush_of_standard_error_ends_120() {
    // Standard error under a file's size limit holds the line it could not write: the flush after
    // it, the last flush and the two closes try it again, and the last flush's failure makes the
    // status 120 although standard output took everything.
    let mut out: Vec<u8> = Vec::new();
    let mut err_device = Device::new(&[], Step::Fail(EFBIG));
    let mut stdout = PyStdStream::new(&mut out, false, 4096);
    let mut stderr = PyStdStream::new(&mut err_device, true, 4096);
    stdout.print_line(b"Removed x", b"").unwrap();
    assert_eq!(end(Err("Error: x".into()), &mut stdout, &mut stderr), 120);
    assert_eq!(err_device.calls, vec![9, 9, 9, 9, 9]);
    assert_eq!(out, b"Removed x\n");
    // A run that writes nothing to standard error keeps its status.
    let mut out: Vec<u8> = Vec::new();
    let mut err_device = Device::new(&[], Step::Fail(EFBIG));
    let mut stdout = PyStdStream::new(&mut out, false, 4096);
    let mut stderr = PyStdStream::new(&mut err_device, true, 4096);
    stdout.print_line(b"Removed x", b"").unwrap();
    assert_eq!(end(Ok(0), &mut stdout, &mut stderr), 0);
    assert!(err_device.calls.is_empty());
}

#[test]
fn a_failed_report_of_the_last_flush_is_reported_once_more() {
    // Both streams fail: the message's first line stays in standard error's buffer, and the
    // interpreter reports the failure of `sys.unraisablehook` in the same buffer (the two lines
    // held together), then stops at that write's failure.
    let mut out_device = Device::new(&[], Step::Fail(ENOSPC));
    let mut err_device = Device::new(&[], Step::Fail(ENOSPC));
    let mut stdout = PyStdStream::new(&mut out_device, false, 4096);
    let mut stderr = PyStdStream::new(&mut err_device, true, 4096);
    stdout.print_line(b"Removed x", b"").unwrap();
    assert_eq!(end(Ok(0), &mut stdout, &mut stderr), 120);
    assert_eq!(out_device.calls, vec![10, 10, 10, 10]);
    let both = "Exception ignored on flushing sys.stdout:\n".len()
        + "Exception ignored in sys.unraisablehook: <built-in function unraisablehook>\n".len();
    assert_eq!(err_device.calls, vec![42, both, both, both, both]);
}

#[cfg(target_os = "linux")]
#[test]
fn errors_print_as_pythons_classes() {
    let line = |e: io::Error| format_py_os_error(&e);
    assert_eq!(
        line(io::Error::from_raw_os_error(32)),
        "BrokenPipeError: [Errno 32] Broken pipe"
    );
    assert_eq!(
        line(io::Error::from_raw_os_error(28)),
        "OSError: [Errno 28] No space left on device"
    );
    assert_eq!(
        line(io::Error::from_raw_os_error(104)),
        "ConnectionResetError: [Errno 104] Connection reset by peer"
    );
    assert_eq!(
        line(io::Error::from_raw_os_error(11)),
        "BlockingIOError: [Errno 11] write could not complete without blocking"
    );
    // The class follows the error number, as Python's table of `OSError` subclasses does.
    for (code, class) in [
        (1, "PermissionError"),
        (13, "PermissionError"),
        (103, "ConnectionAbortedError"),
        (108, "BrokenPipeError"),
        (110, "TimeoutError"),
        (111, "ConnectionRefusedError"),
        (114, "BlockingIOError"),
        (115, "BlockingIOError"),
        (5, "OSError"),
        (27, "OSError"),
    ] {
        let e = io::Error::from_raw_os_error(code);
        let desc = e.to_string().replace(&format!(" (os error {code})"), "");
        assert_eq!(line(e), format!("{class}: [Errno {code}] {desc}"));
    }
}
