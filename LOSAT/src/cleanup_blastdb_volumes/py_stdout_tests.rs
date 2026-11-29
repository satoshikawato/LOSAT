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
    let mut err = Vec::new();
    let text = vec![b'x'; len - 1];
    let mut stdout = PyStdout::new(device, line_buffered, size);
    let mut outcome = outcome;
    for _ in 0..lines {
        if let Err(e) = stdout.print_line(b"", &text) {
            outcome = Err(write_failed(&e));
            break;
        }
    }
    let status = stdout.end(outcome, &mut err);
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
    let mut err = Vec::new();
    let mut stdout = PyStdout::new(&mut device, true, 1024);
    stdout.print_line(b"a\rb", b"").unwrap();
    stdout.print_line(b"cd", b"").unwrap();
    assert_eq!(stdout.end(Ok(0), &mut err), 0);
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
    let mut err = Vec::new();
    let mut stdout = PyStdout::new(&mut device, false, 4096);
    for _ in 0..82 {
        stdout.print_line(b"", &[b'x'; 99]).unwrap();
    }
    assert_eq!(stdout.buffer.len(), 4096);
    // A failed flush that would block makes room for what fits after the bytes kept.
    stdout.held_from = 1000;
    stdout.buffer_write(&[b'y'; 900]).unwrap();
    assert_eq!(stdout.buffer.len(), 3096 + 900);
    assert!(stdout.buffer_write(&[b'z'; 4000]).is_err());
    assert_eq!((stdout.buffer.len(), stdout.held_from), (4096, 0));
    assert_eq!(stdout.end(Ok(0), &mut err), 120);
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
}
