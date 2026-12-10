//! NCBI's buffer of a report stream, as NCBI's builds make it: where the bytes of an insertion
//! (`operator<<`) reach the file or device, from the insertions alone.
//!
//! Two buffers exist. Standard output (`cout`, the stream that NCBI's formatter and rpsbproc write
//! to) is C's `stdout`: a fully buffered stream of `block` bytes, or a line-buffered one on a
//! terminal ("Stream Buffering" of the C library's manual; the size is the block size of the
//! device, `stat`'s `st_blksize`, capped at `BUFSIZ` on Linux). The `-out` file (and rpsbproc's
//! `-o`) is a C++ `std::ofstream`, whose file buffer is of its own (Linux: `BUFSIZ` = 8192 bytes
//! of which one is not usable).
//!
//! NCBI's builds for Linux (glibc and libstdc++: `NcbiStdio::Cout`, `NcbiStdio::File`) and for
//! macOS (Apple's C library and libc++: `NcbiStdio::MacCout`, `NcbiStdio::MacFile`) buffer
//! differently. Which of them this build models is decided here only (`Runtime::HOST`, through
//! `NcbiStdio::cout` and `NcbiStdio::file_of`); every other target (Windows, the Web build)
//! keeps the Linux rules, unobserved there. macOS's buffers exist only in a build for macOS and in
//! this crate's tests (which replay macOS's tables on every host): a build for any other target has
//! Linux's alone, with no branch of macOS's in its writes.
//!
//! The rules here are read from the writes that real programs make, not from any source: the
//! tables of `tests/fixtures/stdio_buffer/` (the `strace` of a program that inserts the same
//! operations into `std::cout` and `std::ofstream`, and of NCBI's rpsbproc 0.5.1 and BLAST+
//! 2.17.0) and the tests of this module, which replay every row. The macOS rules are read from a
//! program that inserts the same operations into `std::cout` and `std::ofstream` on GitHub's
//! macOS 15 runners (arm64 and x64, the same results; the sizes of the file after each insertion)
//! and from NCBI makeprofiledb 2.17.0's official macOS binaries on a closed pipe (line RL4, run
//! 48470506653; `tests/makeprofiledb_closed_pipe.rs`). A macOS `FILE` on a terminal, which no
//! runner has, is line-buffered as Apple's C library makes it (Libc's `__smakebuf` and
//! `__sfvwrite`, FreeBSD's stdio: `mac_fwrite_lines`).

/// The block size below which standard output's buffer writes whole insertions
/// (`tests/fixtures/stdio_buffer/cout_blksize_*.tsv`).
const SMALL_BLOCK: usize = 128;

/// The C library's `BUFSIZ` of NCBI's Linux builds.
pub const NCBI_BUFSIZ: usize = 8192;

/// The C library's `BUFSIZ` of NCBI's macOS builds (Apple's C library): the size of a `FILE`'s
/// buffer whose descriptor reports no block size.
#[cfg(any(target_os = "macos", test))]
pub const MAC_BUFSIZ: usize = 1024;

/// libc++'s file buffer (`basic_filebuf`) of NCBI's macOS builds: 4096 bytes, of which the put
/// area is one byte less; its `overflow` passes the put area and the byte that overflowed it to
/// the file's C `FILE` in one `fwrite`.
#[cfg(any(target_os = "macos", test))]
const MAC_FILEBUF: usize = 4096;

/// Apple's `TTYBUFSIZE`: the buffer of a `FILE` on a terminal is its `st_blksize` at most this
/// ("st_blksize for ttys is 128K", `__smakebuf`).
#[cfg(any(target_os = "macos", test))]
const MAC_TTYBUFSIZE: usize = 4096;

/// The runtime whose buffers NCBI's build for a platform has: glibc's `stdout` and libstdc++'s
/// file buffer (Linux), or Apple's C library's `stdout` and libc++'s file buffer over a C `FILE`
/// (macOS). A build has its own platform's alone (`Runtime::HOST`); this crate's tests have both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Runtime {
    #[cfg(any(not(target_os = "macos"), test))]
    Linux,
    #[cfg(any(target_os = "macos", test))]
    Mac,
}

impl Runtime {
    /// The runtime of NCBI's build for the platform of this build: macOS's.
    #[cfg(target_os = "macos")]
    pub const HOST: Runtime = Runtime::Mac;
    /// The runtime of NCBI's build for the platform of this build: Linux's on every target but
    /// macOS (Windows and WASI unobserved).
    #[cfg(not(target_os = "macos"))]
    pub const HOST: Runtime = Runtime::Linux;

    /// The size of the buffer of a C `FILE` (standard output, or the `FILE` under macOS's file
    /// buffer) whose descriptor's `st_blksize` is `blksize` (`None`: `fstat` failed). Linux:
    /// `block_for`. macOS: the block size, with no cap (a pipe 16,384, a file 4,096, `/dev/null`
    /// 65,536 on arm64 and 131,072 on x64, observed), `MAC_BUFSIZ` without one.
    pub fn stdio_block(self, blksize: Option<u64>) -> usize {
        match (self, blksize) {
            #[cfg(any(not(target_os = "macos"), test))]
            (Runtime::Linux, Some(blksize)) => block_for(blksize),
            #[cfg(any(not(target_os = "macos"), test))]
            (Runtime::Linux, None) => NCBI_BUFSIZ,
            #[cfg(any(target_os = "macos", test))]
            (Runtime::Mac, Some(blksize)) if blksize > 0 => {
                usize::try_from(blksize).unwrap_or(usize::MAX)
            }
            #[cfg(any(target_os = "macos", test))]
            (Runtime::Mac, _) => MAC_BUFSIZ,
        }
    }

    /// Standard output of `block` bytes (`stdio_block`), line-buffered where `lines`: on macOS
    /// a terminal's `FILE` has at most `MAC_TTYBUFSIZE` of them.
    pub fn cout_of(self, block: usize, lines: bool) -> NcbiStdio {
        match self {
            #[cfg(any(not(target_os = "macos"), test))]
            Runtime::Linux => NcbiStdio::Cout { block, lines },
            #[cfg(any(target_os = "macos", test))]
            Runtime::Mac => NcbiStdio::MacCout {
                block: mac_terminal_block(block, lines),
                lines,
            },
        }
    }

    /// The file buffer of an output file whose `st_blksize` is `blksize` (`stdio_block`), a
    /// terminal where `lines` (macOS's `FILE` is then line-buffered; Linux's file buffer has no
    /// `FILE` under it).
    #[cfg_attr(not(any(target_os = "macos", test)), allow(unused_variables))]
    pub fn file_of(self, blksize: Option<u64>, lines: bool) -> NcbiStdio {
        match self {
            #[cfg(any(not(target_os = "macos"), test))]
            Runtime::Linux => NcbiStdio::File,
            #[cfg(any(target_os = "macos", test))]
            Runtime::Mac => NcbiStdio::MacFile {
                block: mac_terminal_block(self.stdio_block(blksize), lines),
                lines,
            },
        }
    }
}

/// The size of the buffer of Apple's `FILE` whose block size is `block`: on a terminal (`lines`)
/// at most `MAC_TTYBUFSIZE` (`__smakebuf`).
#[cfg(any(target_os = "macos", test))]
fn mac_terminal_block(block: usize, lines: bool) -> usize {
    if lines {
        block.min(MAC_TTYBUFSIZE)
    } else {
        block
    }
}

/// The buffer size that a standard output whose `st_blksize` is `blksize` gets in NCBI's Linux
/// builds: the block size below `NCBI_BUFSIZ`, else `NCBI_BUFSIZ` (4096 for a pipe and most files,
/// 1024 for a terminal; observed for 1 to 4,194,304, `tests/fixtures/stdio_buffer/cout_blksize_*.tsv`).
/// A `blksize` of 0 is not observed (the tables start at 1; NCBI's build gets it only from a
/// device that reports no block size): it gets `NCBI_BUFSIZ`, as does a standard output whose
/// `fstat` fails (`Runtime::stdio_block`), also not observed. Linux's rule: a build for macOS has
/// none (`Runtime::Linux`).
#[cfg(any(not(target_os = "macos"), test))]
pub fn block_for(blksize: u64) -> usize {
    if blksize > 0 && blksize < NCBI_BUFSIZ as u64 {
        blksize as usize
    } else {
        NCBI_BUFSIZ
    }
}

/// The `st_blksize` of the file `file` (`None` where `fstat` fails or the target has none). Read
/// for standard output (`stdout_blksize`, a target with `fstat`) and for macOS's file buffer
/// (`NcbiStdio::of_file`): a build for any other target has no use of it.
#[cfg(any(unix, test))]
#[cfg_attr(not(unix), allow(unused_variables))]
fn blksize_of(file: &std::fs::File) -> Option<u64> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        file.metadata().ok().map(|metadata| metadata.blksize())
    }
    #[cfg(not(unix))]
    {
        None
    }
}

/// The `st_blksize` of this process's standard output (`blksize_of`).
fn stdout_blksize() -> Option<u64> {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        std::io::stdout()
            .as_fd()
            .try_clone_to_owned()
            .ok()
            .and_then(|fd| blksize_of(&std::fs::File::from(fd)))
    }
    #[cfg(not(unix))]
    {
        None
    }
}

/// The size of the buffer that NCBI's BLAST+ gives standard output, for the standard output of
/// this process (`Runtime::stdio_block` of its `st_blksize`, the host's rule). The Linux rule is
/// observed on NCBI's Linux builds (glibc 2.35 and 2.39), the macOS one on NCBI's macOS builds;
/// Windows and WASI (the Web build) have no `st_blksize` here and get 4096, with
/// `NcbiStdio::cout`'s `lines` from `is_terminal`, unobserved.
pub fn stdio_buffer_size() -> usize {
    if cfg!(unix) {
        Runtime::HOST.stdio_block(stdout_blksize())
    } else {
        4096
    }
}

/// The largest buffer that a report stream of this process can have: `NCBI_BUFSIZ` on Linux (no
/// block exceeds it), and on macOS the larger of it and standard output's block, which has no cap
/// (`report::ostream::Insertion`, whose pieces must each be longer than a block).
#[inline]
pub fn largest_block() -> usize {
    match Runtime::HOST {
        #[cfg(any(not(target_os = "macos"), test))]
        Runtime::Linux => NCBI_BUFSIZ,
        #[cfg(any(target_os = "macos", test))]
        Runtime::Mac => {
            static BLOCK: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
            *BLOCK.get_or_init(|| stdio_buffer_size().max(NCBI_BUFSIZ))
        }
    }
}

/// Which buffer a report stream has. NCBI's Linux builds: standard output with a buffer of
/// `block` bytes, written at each newline too when `lines` (a terminal) (`Cout`); or an output
/// file (`-out`, rpsbproc's `-o`: `File`). NCBI's macOS builds (`Runtime::Mac`): standard output,
/// Apple's C `stdout` of `block` bytes (`MacCout`); or an output file, libc++'s file buffer over a
/// C `FILE` of `block` bytes (`MacFile`); either `FILE` line-buffered on a terminal (`lines`).
/// macOS's exist in a build for macOS and in the tests only (the module's head).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NcbiStdio {
    Cout {
        block: usize,
        lines: bool,
    },
    File,
    #[cfg(any(target_os = "macos", test))]
    MacCout {
        block: usize,
        lines: bool,
    },
    #[cfg(any(target_os = "macos", test))]
    MacFile {
        block: usize,
        lines: bool,
    },
}

impl NcbiStdio {
    /// The stream of this process's standard output.
    pub fn cout() -> NcbiStdio {
        Runtime::HOST.cout_of(stdio_buffer_size(), stdout_is_terminal())
    }

    /// The file buffer of an output file that did not open, as the host's NCBI build has it: no
    /// descriptor, so no block size and no terminal (Apple's `__swhatbuf`: `BUFSIZ`). Nothing is
    /// written to it.
    pub fn unopened() -> NcbiStdio {
        Runtime::HOST.file_of(None, false)
    }

    /// The file buffer of the opened output file `file` (`Runtime::file_of` of its `st_blksize`,
    /// and whether it is a terminal): the one place where a report stream, a tool's stream or a
    /// database tool's file takes its buffer. Linux's file buffer has no `FILE` under it, so its
    /// block size is not read (no `fstat`). Apple's `__swhatbuf` takes a terminal (`isatty`) as
    /// such only where `fstat` succeeds.
    #[cfg_attr(not(any(target_os = "macos", test)), allow(unused_variables))]
    pub fn of_file(file: &std::fs::File) -> NcbiStdio {
        match Runtime::HOST {
            #[cfg(any(not(target_os = "macos"), test))]
            Runtime::Linux => NcbiStdio::File,
            #[cfg(any(target_os = "macos", test))]
            Runtime::Mac => {
                use std::io::IsTerminal;
                let blksize = blksize_of(file);
                Runtime::Mac.file_of(blksize, blksize.is_some() && file.is_terminal())
            }
        }
    }

    /// The ends of the writes that a new buffer of this file stream makes of `bytes`, however
    /// they were inserted: macOS's file buffer (`MacFile`) writes where its count of bytes says
    /// (its first byte alone, then 4,096 bytes per `fwrite` into its `FILE`, `mac_file_put`; on
    /// a terminal where those `fwrite`s hold newlines); `None` for Linux's, whose writes follow
    /// the insertions (`NcbiBuffer::sputn`).
    #[cfg_attr(not(any(target_os = "macos", test)), allow(unused_variables))]
    pub fn write_ends(self, bytes: &[u8]) -> Option<Vec<usize>> {
        match self {
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacFile { .. } => Some(self.mac_file_write_ends(bytes)),
            _ => None,
        }
    }

    /// `write_ends` of macOS's file buffer.
    #[cfg(any(target_os = "macos", test))]
    fn mac_file_write_ends(self, bytes: &[u8]) -> Vec<usize> {
        let mut buffer = NcbiBuffer::new(self);
        let mut ends = Vec::new();
        let mut at = 0;
        while at < bytes.len() {
            // One `fwrite` of libc++'s file buffer at a time: each write of its `FILE` an end.
            let n = if at == 0 {
                1
            } else {
                MAC_FILEBUF.min(bytes.len() - at)
            };
            let before = buffer.held();
            buffer.sputn(n, &bytes[..at + n]);
            at += n;
            if buffer.written(before, n).is_some() {
                ends.push(at - buffer.held());
            }
        }
        ends
    }

    /// The stream of a library run's or LOSAT Web's standard output, the caller's writer: a
    /// standard output with the buffer of a Linux pipe or of `/dev/full` (4,096 bytes), not a
    /// terminal, on every host (a caller's writer is no process's standard output).
    pub(crate) fn caller() -> NcbiStdio {
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        }
    }

    /// The file buffer of a library run's or LOSAT Web's file that is no file of the process (a
    /// `Receiver`'s file, a refused name): Linux's (`File`) on every host, as `caller` is for
    /// standard output (a receiver's file has no descriptor of any host's).
    pub(crate) fn receiver() -> NcbiStdio {
        NcbiStdio::File
    }

    /// Whether this is an output file's buffer (`File`, `MacFile`), not standard output's.
    #[inline]
    pub fn is_file(self) -> bool {
        match self {
            NcbiStdio::File => true,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacFile { .. } => true,
            _ => false,
        }
    }

    /// Standard output's block and whether it is line-buffered (`Cout`, `MacCout`).
    #[inline]
    pub fn cout_block(self) -> Option<(usize, bool)> {
        match self {
            NcbiStdio::Cout { block, lines } => Some((block, lines)),
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { block, lines } => Some((block, lines)),
            _ => None,
        }
    }
}

fn stdout_is_terminal() -> bool {
    use std::io::IsTerminal;
    std::io::stdout().is_terminal()
}

/// One `fwrite` of `n` bytes into a fully buffered C `FILE` of Apple's C library whose buffer of
/// `block` bytes holds `*held`: a buffer holding bytes is filled and written when `n` is more than
/// its room; an empty buffer writes `block` bytes directly while `n` is `block` or more; the rest is
/// held. Returns how many bytes reached the device (observed: `cout` and the `FILE` under an
/// `ofstream` on a file of 4,096-byte blocks, insertions of 1, 70 and 5,000 bytes).
#[cfg(any(target_os = "macos", test))]
fn mac_fwrite(held: &mut usize, mut n: usize, block: usize) -> usize {
    let mut written = 0;
    if *held > 0 && n > block - *held {
        n -= block - *held;
        written += block;
        *held = 0;
    }
    if *held == 0 {
        let direct = n - n % block;
        written += direct;
        n -= direct;
    }
    *held += n;
    written
}

/// One `fwrite` of `n` bytes into a C `FILE` of Apple's C library, whose first `line` bytes end
/// at its last newline (0: none), where the `FILE` is line-buffered (a terminal's: `__smakebuf`
/// sets `__SLBF` where `isatty`): `__sfvwrite`'s line-buffered branch writes the bytes held and
/// all those through each newline (a full buffer as it fills, a `__fflush` at the newline), then
/// treats the bytes after the last newline as a fully buffered `FILE` treats them from empty
/// (`mac_fwrite`); with no newline it is `mac_fwrite`. Returns how many bytes reached the device.
#[cfg(any(target_os = "macos", test))]
fn mac_fwrite_lines(held: &mut usize, n: usize, line: usize, block: usize) -> usize {
    if line == 0 {
        return mac_fwrite(held, n, block);
    }
    let written = *held + line;
    *held = 0;
    written + mac_fwrite(held, n - line, block)
}

/// The end (the byte after it) of the last newline among the bytes `from..to` of an insertion of
/// `n` bytes whose last bytes are `known` (`NcbiBuffer::sputn`'s `stream`); a byte not known is
/// no newline (a stream that counts its bytes gives none).
#[cfg(any(target_os = "macos", test))]
fn line_end(known: &[u8], n: usize, from: usize, to: usize) -> Option<usize> {
    let unknown = n - known.len();
    let from = from.max(unknown);
    if from >= to {
        return None;
    }
    known[from - unknown..to - unknown]
        .iter()
        .rposition(|&byte| byte == b'\n')
        .map(|at| from + at + 1)
}

/// How many bytes follow the last newline among the last `scan` bytes of `stream`, if there is one.
fn bytes_after_newline(stream: &[u8], scan: usize) -> Option<usize> {
    let tail = &stream[stream.len().saturating_sub(scan)..];
    tail.iter()
        .rposition(|&byte| byte == b'\n')
        .map(|at| tail.len() - at - 1)
}

/// The bytes that a buffer wrote at one insertion (`NcbiBuffer::written`): the first `held` of
/// the bytes it held before, then the first `inserted` of the insertion's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Written {
    pub held: usize,
    pub inserted: usize,
}

/// What one buffer holds of the bytes inserted into it, and whether it exists yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NcbiBuffer {
    stream: NcbiStdio,
    held: usize,
    /// Standard output's buffer is made by its first insertion; macOS's file buffer gets its put
    /// area at its first insertion, whose first byte goes alone to the `FILE` (`MacFile`).
    made: bool,
    /// macOS's file buffer (`MacFile`): how many of the bytes held are in libc++'s put area
    /// (at most 4,095); the others are in the `FILE` under it.
    #[cfg(any(target_os = "macos", test))]
    put: usize,
    /// macOS's file buffer on a terminal: how many of the put area's bytes end at its last
    /// newline (0: none); the `FILE` holds none (it writes through each newline).
    #[cfg(any(target_os = "macos", test))]
    put_line: usize,
}

impl NcbiBuffer {
    /// An empty buffer that has written nothing.
    pub fn new(stream: NcbiStdio) -> NcbiBuffer {
        NcbiBuffer {
            stream,
            held: 0,
            made: false,
            #[cfg(any(target_os = "macos", test))]
            put: 0,
            #[cfg(any(target_os = "macos", test))]
            put_line: 0,
        }
    }

    /// The stream it was made for.
    #[inline]
    pub fn stream(&self) -> NcbiStdio {
        self.stream
    }

    /// How many of the last bytes inserted the buffer still holds; all bytes before them have
    /// reached the file or device.
    #[inline]
    pub fn held(&self) -> usize {
        self.held
    }

    /// The buffer holding `held` bytes, where its stream keeps the bytes and counts them itself
    /// (`report::ostream`'s report stream, after its writes to the device). On macOS the bytes
    /// added since are insertions that wrote nothing (fewer than `room`, which a new `stdout`
    /// has): they make the buffer, and macOS's file buffer, whose bytes are in two buffers, takes
    /// them as such; a smaller count is its put area's and `FILE`'s anew.
    #[inline]
    pub(crate) fn set_held(&mut self, held: usize) {
        #[cfg(any(target_os = "macos", test))]
        match self.stream {
            NcbiStdio::MacFile { block, lines } if held >= self.held => {
                let mut grown = *self;
                grown.mac_file_put(held - self.held, block, lines, &[]);
                if grown.held == held {
                    *self = grown;
                } else {
                    // More than insertions that wrote nothing: the bytes kept after a failed
                    // write (`report::ostream`'s `Core::write_failed`), its put area's and
                    // `FILE`'s anew.
                    self.made = true;
                    self.set_put(held.min(MAC_FILEBUF - 1));
                }
            }
            NcbiStdio::MacFile { .. } => self.set_put(held.min(MAC_FILEBUF - 1)),
            NcbiStdio::MacCout { .. } if held > self.held => self.made = true,
            _ => {}
        }
        debug_assert!(held == 0 || self.made || self.stream.is_file());
        self.held = held;
    }

    /// What the buffer wrote at the insertion of `n` bytes that took it from holding `before`
    /// bytes to `held`, `None` where it wrote nothing: all the bytes it held and the insertion's
    /// first (Linux's buffers, whose writes empty them, and macOS's standard output), or, where
    /// it now holds more than the insertion, the first of the bytes it held, keeping the others
    /// with the whole insertion (macOS's file buffer after a flush, whose `FILE` of a block above
    /// 4,096 bytes writes a block that ends before the insertion's bytes, or on a terminal, whose
    /// `FILE` writes through a newline of its put area: `mac_file_put`). This is
    /// the one split of every stream that keeps the bytes held itself (`report::ostream`,
    /// `writedb::ofstream`).
    #[inline]
    pub fn written(&self, before: usize, n: usize) -> Option<Written> {
        let total = before + n;
        if self.held >= total {
            return None;
        }
        // Only macOS's file buffer holds more than the insertion after a write.
        #[cfg(any(target_os = "macos", test))]
        if self.held > n {
            return Some(Written {
                held: total - self.held,
                inserted: 0,
            });
        }
        Some(Written {
            held: before,
            inserted: n - self.held,
        })
    }

    /// An insertion (`sputn`) of fewer bytes than this is held whole, with no write: the room
    /// left in a made buffer of a stream that is not a terminal's, plus one (a full block is
    /// written only by the next insertion; on macOS an empty `stdout` writes a whole block at
    /// once); 0 where the insertion must be read (standard output before its first insertion
    /// on Linux, and a terminal's, which writes at its newlines). The report stream skips the
    /// model for such insertions (`report::ostream`).
    #[inline]
    pub fn room(&self) -> usize {
        match self.stream {
            NcbiStdio::File => NCBI_BUFSIZ - 1 - self.held,
            NcbiStdio::Cout {
                block,
                lines: false,
            } if self.made => block - self.held + 1,
            NcbiStdio::Cout { .. } => 0,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { lines: true, .. } => 0,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { block, .. } if self.held == 0 => block,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { block, .. } => block - self.held + 1,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacFile { lines: true, .. } => 0,
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacFile { block, .. } => self.mac_file_room(block),
        }
    }

    /// An insertion of the last `n` bytes of `stream` (a string or a number; `stream` is
    /// everything inserted so far). Afterwards `held` is what NCBI's buffer holds.
    #[inline]
    pub fn sputn(&mut self, n: usize, stream: &[u8]) {
        if n == 0 {
            return;
        }
        match self.stream {
            NcbiStdio::Cout { block, lines } if block < SMALL_BLOCK => {
                // A stream of a few bytes (a block size below 128, which no device reports but
                // which the tables observe): its first insertion is written at once, a later
                // one is held while it fits in the block and else written with all that is
                // held, and on a terminal any insertion with a newline is written whole.
                self.held = if !self.made {
                    0
                } else if self.held + n <= block {
                    self.held + n
                } else {
                    0
                };
                self.made = true;
                if lines && self.held > 0 && bytes_after_newline(stream, n).is_some() {
                    self.held = 0;
                }
            }
            NcbiStdio::Cout { block, lines } => {
                self.held = if self.made {
                    let room = block.saturating_sub(self.held);
                    if n <= room {
                        self.held + n
                    } else {
                        (n - room) % block
                    }
                } else {
                    n % block
                };
                self.made = true;
                // On a terminal what follows the last newline is held (the bytes held before
                // this insertion have none).
                if lines && self.held > 0 {
                    if let Some(after) = bytes_after_newline(stream, n.min(self.held)) {
                        self.held = after;
                    }
                }
            }
            NcbiStdio::File => {
                self.held = if self.held + n < NCBI_BUFSIZ - 1 {
                    self.held + n
                } else {
                    0
                };
            }
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { block, lines } => {
                // libc++'s `cout` passes each insertion to `stdout` as one `fwrite`.
                let known = &stream[stream.len().saturating_sub(n)..];
                let line = match lines {
                    true => line_end(known, n, 0, n).unwrap_or(0),
                    false => 0,
                };
                mac_fwrite_lines(&mut self.held, n, line, block);
                self.made = true;
            }
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacFile { block, lines } => {
                let known = &stream[stream.len().saturating_sub(n)..];
                self.mac_file_put(n, block, lines, known);
            }
        }
    }

    /// An insertion of the one byte that ends `stream` (`put`).
    #[inline]
    pub fn sputc(&mut self, stream: &[u8]) {
        match self.stream {
            NcbiStdio::Cout { block, lines } => {
                self.held = if self.made && self.held >= block {
                    1
                } else {
                    self.held + 1
                };
                self.made = true;
                if lines && stream.last() == Some(&b'\n') {
                    self.held = 0;
                }
            }
            NcbiStdio::File => {
                self.held = if self.held >= NCBI_BUFSIZ - 1 {
                    0
                } else {
                    self.held + 1
                };
            }
            // libc++'s `cout` passes a `put` to `stdout` as a one-byte `fwrite`, and its file
            // buffer takes it as any insertion's byte.
            #[cfg(any(target_os = "macos", test))]
            NcbiStdio::MacCout { .. } | NcbiStdio::MacFile { .. } => self.sputn(1, stream),
        }
    }

    /// A flush (`endl`, `flush`, a write to standard error); holds 0.
    #[inline]
    pub fn flush(&mut self) {
        self.held = 0;
        #[cfg(any(target_os = "macos", test))]
        {
            self.put = 0;
            self.put_line = 0;
        }
    }

    /// `n` bytes inserted into macOS's file buffer (libc++'s `basic_filebuf` over a C `FILE` of
    /// `block` bytes): the very first byte finds no put area, and its `overflow` writes it alone
    /// into the `FILE`; later bytes fill the put area (4,095 bytes), and the byte after a full
    /// put area is written into the `FILE` with it (4,096 bytes, one `fwrite`, `mac_fwrite`).
    /// Observed: an `ofstream` on a file (4,096-byte blocks) writes at the 4,097th byte of 1-byte
    /// insertions, at the 59th of 70-byte ones and in blocks of 4,096 for 5,000-byte ones; on a
    /// pipe (16,384-byte blocks) NCBI makeprofiledb keeps 234 lines of 70 bytes and writes at the
    /// 235th. A flush (`sync`) writes the put area into the `FILE` and the `FILE` to the device.
    /// On a terminal (`lines`) each `fwrite` writes through its last newline (`mac_fwrite_lines`),
    /// read from the insertion's bytes `known` (its last ones) and the put area's (`put_line`).
    #[cfg(any(target_os = "macos", test))]
    fn mac_file_put(&mut self, n: usize, block: usize, lines: bool, known: &[u8]) {
        if n == 0 {
            return;
        }
        // The end of the last newline of an `fwrite` of the put area's `put` bytes and the
        // insertion's `from..to`, from its first byte (0: none, or not a terminal).
        let line_of = |from: usize, to: usize, put: usize, put_line: usize| match lines {
            true => line_end(known, n, from, to).map_or(put_line, |end| put + end - from),
            false => 0,
        };
        let mut file = self.held - self.put;
        let mut at = 0;
        if !self.made {
            self.made = true;
            mac_fwrite_lines(&mut file, 1, line_of(0, 1, 0, 0), block);
            at = 1;
        }
        let (mut put, mut put_line) = (self.put, self.put_line);
        while at < n {
            let space = MAC_FILEBUF - 1 - put;
            if n - at <= space {
                put_line = line_of(at, n, put, put_line);
                put += n - at;
                break;
            }
            // The put area full and the byte after it: one `fwrite` of 4,096 bytes.
            let end = at + space + 1;
            mac_fwrite_lines(
                &mut file,
                MAC_FILEBUF,
                line_of(at, end, put, put_line),
                block,
            );
            (put, put_line) = (0, 0);
            at = end;
        }
        self.put = put;
        self.put_line = put_line;
        self.held = file + put;
    }

    /// macOS's file buffer whose put area holds the last `put` of the bytes held anew (after a
    /// write that its stream made itself): a newline among them stays where it was, and bytes
    /// taken from the `FILE` hold none on a terminal.
    #[cfg(any(target_os = "macos", test))]
    fn set_put(&mut self, put: usize) {
        if self.put_line > 0 {
            self.put_line = (self.put_line + put).saturating_sub(self.put);
        }
        self.put = put;
    }

    /// `room` of macOS's file buffer: the bytes up to the one whose `fwrite` into the `FILE`
    /// writes to the device (`mac_file_put`).
    #[cfg(any(target_os = "macos", test))]
    fn mac_file_room(&self, block: usize) -> usize {
        let mut file = self.held - self.put;
        // The next `fwrite`: the first byte alone, or a full put area and the byte after it.
        let (mut bytes, first) = if self.made {
            (MAC_FILEBUF - self.put, MAC_FILEBUF)
        } else {
            (1, 1)
        };
        if mac_fwrite(&mut file, first, block) > 0 {
            return bytes;
        }
        loop {
            bytes += MAC_FILEBUF;
            if mac_fwrite(&mut file, MAC_FILEBUF, block) > 0 {
                return bytes;
            }
        }
    }
}

#[cfg(test)]
#[path = "stdio_buffer_tests.rs"]
mod tests;
