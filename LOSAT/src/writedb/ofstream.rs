//! makeblastdb's output file stream: an output-only `std::ofstream` as makeblastdb 2.17.0 (the
//! official Linux x64 release) has it.
//!
//! makeblastdb writes every database file (`.phr`, `.psq`, `.pin`, the ISAM files, `.pos`,
//! `.pot`, `.pto`, the alias file, the metadata file ...) through an `ofstream` whose state it
//! rarely looks at. A write that succeeds puts the same bytes in the file however they are
//! buffered; the stream matters where something fails: which bytes reach the disk before a
//! failure, that a stream that failed does nothing more, the state bits a caller reads
//! (`rdstate`, `fail`), and when the failing system call happens (the position of a metadata
//! error message, the exit status of a failing flush).
//!
//! This model is written from three sources only, none of them the source of a C++ runtime:
//! the text of the C++ standard (the stream state bits `goodbit`, `badbit`, `failbit`,
//! `eofbit`; `sentry`; the unformatted and formatted output functions; `flush`, `seekp`,
//! `open`, `close`; the file buffer's `overflow`, `sync`, `close`), POSIX (`write`, `writev`,
//! `lseek`, `close`, `ENOSPC`, `EFBIG`), and observation of what makeblastdb's runtime does,
//! made with a program of our own that runs scripted operations on a `std::ofstream` while
//! a preloaded library logs every `write`, `writev`, `lseek` and `close` of the file and can
//! make `write` fail past a byte limit (`LOSAT/tests/fixtures/makeblastdb_ofstream/`, its
//! `README` names the binaries, hosts and dates). The rules below are the ones that
//! reproduce those tables; the standard leaves a file buffer's size and when it calls `write`
//! open. Where a rule is what the observed C++ runtime (GCC 13 series) does and the standard's
//! text says something else or nothing, the rule says so.
//!
//! The call pattern (`writev` of the held bytes and the new bytes, then `write` for what is
//! left) is the Linux x64 one. On other targets the bytes written are the same, because
//! every short count is continued, but the calls differ (Rust's default vectored write on
//! Windows and WASI takes the first non-empty segment only).
//!
//! # Observed rules
//!
//! The file buffer holds data; its put area is one byte less than `BUFSIZ`, 8191 bytes (`BUFSIZ` is
//! 8192). With `b` bytes held:
//!
//! * `write`/`insert` of `n` bytes: held when `n` is below 8191 less `b` (nothing is written).
//!   Otherwise the held bytes and the `n` bytes go out together in one `writev` (two segments, the
//!   held bytes first, even when none are held); a short count is followed by more calls for the
//!   rest, a `writev` while two segments remain and a `write` once the held bytes are done.
//!   When everything went out the buffer is empty. When the calls fail the held bytes stay
//!   held (the `n` bytes are dropped) and the stream sets `badbit`, except that a call of
//!   `n == 0` never sets it.
//! * `put` of one byte: held when `b < 8191`. Otherwise the byte is added to the held bytes
//!   (making `b + 1`, one past the put area) and all of them go out in one `write`; if that
//!   fails the byte stays held, so the next `put` after `clear` holds `b + 2`, and the stream
//!   sets `badbit` (observed behaviour; the standard does not say how much an `overflow` that
//!   failed leaves in the buffer).
//! * `flush`: the held bytes go out in one `write` (nothing when none are held, and no
//!   `fsync`); on failure they stay held and the stream sets `badbit`.
//! * `seekp` to `pos`: the held bytes go out as in `flush`, then `lseek` to `pos` from the start of
//!   the file (`SEEK_SET`); either failing sets `failbit` (a stream with no file fails).
//! * `close`: the held bytes go out as in `flush`, then `close(2)` is called whatever happened
//!   (the held bytes are ignored from then on); a failure of the write, a failure of
//!   `close(2)` (observed with `EIO`, `ENOSPC` and `EDQUOT`, `ENOSPC` also on a full
//!   device; no retry, the descriptor is gone either way), or a stream with no file, sets
//!   `failbit` (the standard: `close()` sets `failbit` when the file buffer's `close` fails).
//!   Nothing is written for a failed `close(2)`, and later writes see a stream with no file.
//! * The destructor does what `close` does, without a state.
//! * `open`: a stream with a file sets `failbit` and keeps it. Otherwise the file is created
//!   or truncated; success clears the state (`clear()`), failure sets `failbit`. The buffer starts
//!   empty.
//! * The `sentry` of `write`, `put`, `flush`, `endl` and `insert`: a stream whose state is not
//!   `goodbit` does nothing, and if `badbit` is set it also sets `failbit` (`eofbit` alone
//!   does nothing without a second bit). `seekp` acts with `eofbit` set and does nothing with
//!   `failbit` set (both as the standard says); with `badbit` set it also sets `failbit`
//!   (observed behaviour, not in the standard's text).
//! * `endl` is `put('\n')` and then `flush`, each with its own sentry.
//! * makeblastdb and blastdbcmd set no `exceptions` mask: no state change throws. (A stream that
//!   throws is the report stream's, `crate::report::ostream::ReportStream`: blast_formatter's
//!   `-out` and the search programs' reports.)
//!
//! `close(2)` is reported on Unix (rustix's `try_close`); other targets close by dropping the
//! file and never see a close error.
//!
//! # Text mode
//!
//! A few files are written through a stream opened without `ios::binary` (makeblastdb's
//! metadata file and alias file, makeprofiledb's `.aux`): the C runtime's text mode, which on
//! Windows writes each `\n` of the stream as `\r\n` and elsewhere the bytes as they are
//! (`LineEnds::text_file_bytes`). Such a stream ([`TextOfStream`]) hands its file buffer the
//! bytes of the file ([`TextBuf`]): off Windows the very bytes and calls of a binary stream, so
//! the rules above hold for it unchanged.

use std::fs::{File, OpenOptions};
use std::io::{self, IoSlice, Seek, SeekFrom, Write};
use std::ops::BitOr;
use std::path::Path;

use crate::cli::{NcbiBuffer, NcbiStdio};
use crate::ncbi_app::files::LineEnds;
use crate::report::run_files::OpenedFile;

/// `BUFSIZ` of the Linux x64 build: the file buffer's size. Its put area is one byte shorter,
/// and when its bytes are written is the rule of NCBI's file buffer (`NcbiBuffer`,
/// `NcbiStdio::File`), the one rule of the report stream too (line RG item T8a).
pub(crate) const BUFSIZ: usize = crate::cli::NCBI_BUFSIZ;

/// The stream state (`std::ios_base::iostate`): `goodbit`, `badbit` and `failbit`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct IoState(u8);

impl IoState {
    pub(crate) const GOOD: IoState = IoState(0);
    pub(crate) const BAD: IoState = IoState(1);
    pub(crate) const FAIL: IoState = IoState(4);

    fn contains(self, bit: IoState) -> bool {
        self.0 & bit.0 != 0
    }
}

impl BitOr for IoState {
    type Output = IoState;
    fn bitor(self, other: IoState) -> IoState {
        IoState(self.0 | other.0)
    }
}

/// A file as the stream uses it: `write` and `writev` (one system call each), `lseek`, `close`.
pub(crate) trait RawFile: Sized {
    /// Creates or truncates the file for writing.
    fn open(path: &Path) -> io::Result<Self>;
    /// One `write` (one segment) or `writev` (several): the number of bytes the call took.
    fn write(&mut self, segments: &[&[u8]]) -> io::Result<usize>;
    /// `lseek` to `pos` from the start of the file (`SEEK_SET`).
    fn seek(&mut self, pos: u64) -> io::Result<()>;
    /// `close(2)`: the descriptor is released whether or not it reports an error.
    fn close(self) -> io::Result<()>;
    /// NCBI's file buffer of this file (`NcbiStdio::of_file`): Linux's unless a file says
    /// otherwise (the tables of `ofstream_fixture_tests` are Linux's).
    fn stdio(&self) -> NcbiStdio {
        NcbiStdio::File
    }
}

/// `close(2)` of a file on disk (`RawFile::close`).
#[cfg(unix)]
fn close_disk_file(file: File) -> io::Result<()> {
    use std::os::fd::IntoRawFd;
    let fd = file.into_raw_fd();
    // SAFETY: `fd` was just taken out of the `File`, which no longer owns it, and nothing
    // else closes it.
    unsafe { rustix::io::try_close(fd) }.map_err(io::Error::from)
}

/// Other targets close by dropping the file and never see a close error.
#[cfg(not(unix))]
fn close_disk_file(file: File) -> io::Result<()> {
    drop(file);
    Ok(())
}

/// The stream's file: a file on disk (`OpenedFile::Disk`, the one `open` makes and the one an
/// `eOutputFile` argument opened on the file system), with one `write` or `writev` per call,
/// `lseek` and `close(2)`; or LOSAT Web's file of an `eOutputFile` argument (`Shared`,
/// `Discard`, `Full`), which takes every segment of a call through its `Write` (`/dev/full`'s
/// fails), has no position to seek to, and closes without an error (its drop delivers the file).
impl RawFile for OpenedFile {
    fn open(path: &Path) -> io::Result<Self> {
        crate::report::run_files::check_disk_path(path)?;
        OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .open(path)
            .map(OpenedFile::Disk)
    }

    fn write(&mut self, segments: &[&[u8]]) -> io::Result<usize> {
        if let OpenedFile::Disk(file) = self {
            return match segments {
                [one] => file.write(one),
                [a, b] => file.write_vectored(&[IoSlice::new(a), IoSlice::new(b)]),
                _ => unreachable!("the stream writes one or two segments"),
            };
        }
        let mut taken = 0;
        for segment in segments {
            Write::write_all(self, segment)?;
            taken += segment.len();
        }
        Ok(taken)
    }

    fn seek(&mut self, pos: u64) -> io::Result<()> {
        match self {
            OpenedFile::Disk(file) => file.seek(SeekFrom::Start(pos)).map(|_| ()),
            _ => Err(io::Error::from(io::ErrorKind::Unsupported)),
        }
    }

    fn stdio(&self) -> NcbiStdio {
        OpenedFile::stdio(self)
    }

    fn close(self) -> io::Result<()> {
        match self {
            OpenedFile::Disk(file) => close_disk_file(file),
            mut other => {
                let _ = Write::flush(&mut other);
                drop(other);
                Ok(())
            }
        }
    }
}

/// What a stream asks of its stream buffer (`sputn`, `sputc`, `pubsync`): whether the buffer
/// took the bytes (held or written), and whether its `sync` wrote what it held.
pub(crate) trait StreamBuf {
    /// `sputn` of `data`.
    fn put_bytes(&mut self, data: &[u8]) -> bool;
    /// `sputc` of `byte`.
    fn put_byte(&mut self, byte: u8) -> bool;
    /// `pubsync`.
    fn sync(&mut self) -> bool;
    /// Whether a write found a pipe closed where that ends NCBI's process by SIGPIPE
    /// (`crate::ncbi_app::files::ends_like_sigpipe`).
    fn closed_pipe(&self) -> bool;
}

/// The file buffer: the held bytes and the file.
pub(crate) struct FileBuf<F: RawFile> {
    file: Option<F>,
    /// The bytes held; `len()` is `b` of the rules.
    held: Vec<u8>,
    /// A write failed as on a closed pipe (`StreamBuf::closed_pipe`).
    closed_pipe: bool,
    /// NCBI's file buffer (`NcbiBuffer`) between insertions: when the bytes held are written.
    /// Linux's (`NcbiStdio::File`) holds all or writes all and counts nothing but the bytes held,
    /// so a build without macOS's buffers (`cli::stdio_buffer`'s head) keeps none and makes it from
    /// them at each insertion (`FileBuf::rule`); macOS's (`NcbiStdio::MacFile`) writes the bytes
    /// before the last ones that it holds and keeps its put area and `FILE` here.
    #[cfg(any(target_os = "macos", test))]
    rule: NcbiBuffer,
}

/// A call on the file that failed with `error` (the system did not open the file, a `write` that
/// failed or took nothing, a failed `lseek` or `close(2)`): noted in the active run
/// (`report::run_files::note_failed_file_write`) but at a closed pipe, which ends the run as a
/// closed pipe (`StreamBuf::closed_pipe`). NCBI's stream drops the failure (exit status 0); the
/// run's end reports it (LOSAT's text of a failed write, exit status 6; line RG's RGCUT-1, Owner
/// 2026-12-04 Q-RGCUT=A). Nothing is noted on success. Whether `error` is that of a closed pipe.
fn note_failed(error: &io::Error) -> bool {
    let closed = crate::ncbi_app::files::ends_like_sigpipe(error);
    if !closed {
        crate::report::run_files::note_failed_file_write();
    }
    closed
}

impl<F: RawFile> FileBuf<F> {
    /// The buffer of no file.
    fn closed() -> Self {
        FileBuf {
            file: None,
            held: Vec::with_capacity(BUFSIZ),
            closed_pipe: false,
            #[cfg(any(target_os = "macos", test))]
            rule: NcbiBuffer::new(NcbiStdio::File),
        }
    }

    /// NCBI's file buffer holding the bytes held here (the field `rule`).
    #[inline]
    fn rule(&self) -> NcbiBuffer {
        #[cfg(any(target_os = "macos", test))]
        {
            self.rule
        }
        #[cfg(not(any(target_os = "macos", test)))]
        {
            let mut rule = NcbiBuffer::new(NcbiStdio::File);
            rule.set_held(self.held.len());
            rule
        }
    }

    /// Keeps `rule` as NCBI's file buffer after an insertion, a flush or an open (`rule`).
    #[inline]
    #[cfg_attr(not(any(target_os = "macos", test)), allow(unused_variables))]
    fn keep(&mut self, rule: NcbiBuffer) {
        #[cfg(any(target_os = "macos", test))]
        {
            self.rule = rule;
        }
    }

    /// Writes all of `segments` (the first call as given, the calls after a short count with
    /// the segments the count finished dropped). `false` when a call fails; the file keeps the
    /// bytes the earlier calls took.
    fn write_all(file: &mut F, segments: &mut [&[u8]], closed_pipe: &mut bool) -> bool {
        let mut segments = segments;
        loop {
            if segments.iter().all(|s| s.is_empty()) {
                return true;
            }
            let mut taken = match file.write(segments) {
                // A call that takes nothing of bytes still to go would repeat for ever.
                Ok(0) => {
                    crate::report::run_files::note_failed_file_write();
                    return false;
                }
                Ok(n) => n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    *closed_pipe |= note_failed(&e);
                    return false;
                }
            };
            while let Some(first) = segments.first() {
                if taken < first.len() || segments.len() == 1 {
                    break;
                }
                taken -= first.len();
                segments = &mut std::mem::take(&mut segments)[1..];
            }
            if let Some(first) = segments.first_mut() {
                *first = &first[taken..];
            }
        }
    }

    /// After the file buffer `rule` took `data` (none for a `put`, whose byte is held already):
    /// writes the bytes that it no longer holds, the first ones (`NcbiBuffer::written`: all of the
    /// bytes held and the first of `data` on Linux, where the held bytes and `data` go out in one
    /// gathered write), keeping the rest, and keeps `rule`. `false` when a call fails; the bytes
    /// held before stay held, and the file buffer holds them (`NcbiBuffer::set_held`).
    fn write_settled(&mut self, rule: NcbiBuffer, data: &[u8]) -> bool {
        let Some(file) = self.file.as_mut() else {
            return false;
        };
        let Some(written) = rule.written(self.held.len(), data.len()) else {
            self.keep(rule);
            return true;
        };
        let ok = if written.inserted == 0 {
            // Bytes held only (a `put`'s, which is held already: one write), or, in macOS's
            // file buffer after a flush, a block of them that its `FILE` writes.
            let ok = FileBuf::write_all(
                file,
                &mut [&self.held[..written.held]],
                &mut self.closed_pipe,
            );
            if ok {
                self.held.drain(..written.held);
                self.held.extend_from_slice(data);
            }
            ok
        } else {
            let cut = written.inserted;
            let ok =
                FileBuf::write_all(file, &mut [&self.held, &data[..cut]], &mut self.closed_pipe);
            if ok {
                self.held.clear();
                self.held.extend_from_slice(&data[cut..]);
            }
            ok
        };
        if ok {
            self.keep(rule);
        } else {
            let mut kept = self.rule();
            kept.set_held(self.held.len());
            self.keep(kept);
        }
        ok
    }

    /// `sputn`: whether all `data` was taken (held or written).
    fn put_bytes(&mut self, data: &[u8]) -> bool {
        if self.file.is_none() {
            return data.is_empty();
        }
        let mut rule = self.rule();
        rule.sputn(data.len(), data);
        if rule.held() == self.held.len() + data.len() {
            self.held.extend_from_slice(data);
            self.keep(rule);
            return true;
        }
        // The held bytes stay where the write fails; a call of no bytes takes all of them.
        self.write_settled(rule, data) || data.is_empty()
    }

    /// `sputc`.
    fn put_byte(&mut self, byte: u8) -> bool {
        if self.file.is_none() {
            return false;
        }
        let mut rule = self.rule();
        rule.sputc(&[byte]);
        self.held.push(byte);
        if rule.held() == self.held.len() {
            self.keep(rule);
            return true;
        }
        // The byte is held already; on failure it stays held.
        self.write_settled(rule, &[])
    }

    /// `sync`: the held bytes go out; a stream with no file is in sync.
    fn sync(&mut self) -> bool {
        let Some(file) = self.file.as_mut() else {
            return true;
        };
        if self.held.is_empty()
            || FileBuf::write_all(file, &mut [&self.held], &mut self.closed_pipe)
        {
            self.held.clear();
            let mut rule = self.rule();
            rule.flush();
            self.keep(rule);
            true
        } else {
            false
        }
    }

    /// `seekpos`: `sync`, then `lseek`.
    fn seek(&mut self, pos: u64) -> bool {
        if self.file.is_none() || !self.sync() {
            return false;
        }
        self.file
            .as_mut()
            .is_some_and(|file| file.seek(pos).map_err(|e| note_failed(&e)).is_ok())
    }

    /// `close`: `sync`, then the file is closed whatever `sync` did. `false` for a stream with
    /// no file, a failed `sync` or a failed `close(2)`.
    fn close(&mut self) -> bool {
        if self.file.is_none() {
            return false;
        }
        let synced = self.sync();
        let closed = self
            .file
            .take()
            .is_some_and(|file| file.close().map_err(|e| note_failed(&e)).is_ok());
        synced && closed
    }
}

impl<F: RawFile> StreamBuf for FileBuf<F> {
    fn put_bytes(&mut self, data: &[u8]) -> bool {
        FileBuf::put_bytes(self, data)
    }
    fn put_byte(&mut self, byte: u8) -> bool {
        FileBuf::put_byte(self, byte)
    }
    fn sync(&mut self) -> bool {
        FileBuf::sync(self)
    }
    fn closed_pipe(&self) -> bool {
        self.closed_pipe
    }
}

impl<F: RawFile> Drop for FileBuf<F> {
    /// The destructor of the stream closes its file. After the end at a closed pipe
    /// ([`end_at_closed_pipe`]) the bytes it holds are dropped first, as NCBI's process, ended by
    /// SIGPIPE, runs no destructor that would write them.
    fn drop(&mut self) {
        if ended_at_closed_pipe() {
            self.held.clear();
        }
        self.close();
    }
}

/// A stream buffer on a file (`FileBuf`, or a `TextBuf` over one): what the file stream's own
/// functions (`seekp`, `close`, its end) ask of it.
pub(crate) trait FileStreamBuf: StreamBuf {
    /// Whether the buffer has a file.
    fn is_open(&self) -> bool;
    /// `seekpos`: `sync`, then `lseek` to `pos`.
    fn seek(&mut self, pos: u64) -> bool;
    /// `close`: `sync`, then the file is closed whatever `sync` did.
    fn close(&mut self) -> bool;
}

impl<F: RawFile> FileStreamBuf for FileBuf<F> {
    fn is_open(&self) -> bool {
        self.file.is_some()
    }
    fn seek(&mut self, pos: u64) -> bool {
        FileBuf::seek(self, pos)
    }
    fn close(&mut self) -> bool {
        FileBuf::close(self)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1310
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:743
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:430
// makeblastdb's metadata file, makeprofiledb's `.aux` and the alias file of `x_MakeAlias` are
// each an `ofstream` opened by name only, without `ios::binary`. On Windows (MSVC, the official
// build) the C runtime writes each `\n` of such a stream as `\r\n` when its buffer goes to the
// file; the calls on the file there are not modeled (see the module's text), so the conversion is
// made before the buffer.
/// The buffer `B` of a stream opened in text mode: what each output function writes, as the text
/// mode of `line_ends` puts it in the file (`LineEnds::text_file_bytes`: off Windows the bytes as
/// they are, so `B` gets the calls of a binary stream).
pub(crate) struct TextBuf<B> {
    line_ends: LineEnds,
    buf: B,
}

impl<B: StreamBuf> StreamBuf for TextBuf<B> {
    fn put_bytes(&mut self, data: &[u8]) -> bool {
        self.buf.put_bytes(&self.line_ends.text_file_bytes(data))
    }
    fn put_byte(&mut self, byte: u8) -> bool {
        let one = [byte];
        match &*self.line_ends.text_file_bytes(&one) {
            [byte] => self.buf.put_byte(*byte),
            bytes => self.buf.put_bytes(bytes),
        }
    }
    fn sync(&mut self) -> bool {
        self.buf.sync()
    }
    fn closed_pipe(&self) -> bool {
        self.buf.closed_pipe()
    }
}

impl<B: FileStreamBuf> FileStreamBuf for TextBuf<B> {
    fn is_open(&self) -> bool {
        self.buf.is_open()
    }
    fn seek(&mut self, pos: u64) -> bool {
        self.buf.seek(pos)
    }
    fn close(&mut self) -> bool {
        self.buf.close()
    }
}

/// A file stream opened in text mode (`std::ofstream`, `CNcbiOfstream` without `ios::binary`).
pub(crate) type TextOfStream = BasicStream<TextBuf<FileBuf<OpenedFile>>>;

impl<F: RawFile> BasicStream<TextBuf<FileBuf<F>>> {
    /// `ofstream(path)` in text mode, whose file gets the line ends `line_ends` (the platform's:
    /// `super::Platform::text_line_ends`, `LineEnds::HOST`): the file created or truncated; a
    /// failure leaves the stream failed.
    pub(crate) fn create_text(path: &Path, line_ends: LineEnds) -> Self {
        let BasicStream { state, buf } = Stream::<F>::create(path);
        BasicStream {
            state,
            buf: TextBuf { line_ends, buf },
        }
    }
}

/// Whether the command line's run has met a closed pipe where SIGPIPE ends NCBI's process
/// ([`end_at_closed_pipe`]).
static ENDED_AT_CLOSED_PIPE: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

/// The end of the command line's run at a write that met a closed pipe, where SIGPIPE ends
/// NCBI's process (makeblastdb's log, `super::build_db::endl`; the writer's `cout` line,
/// `super::writer::WriteDb::add_sequence_with_cout`; each of makeprofiledb's, its
/// `RunError::closed_pipe`): LOSAT's run goes on only to its end, which reports `BLAST failed to
/// write output` with exit status 6 (makeblastdb's and makeprofiledb's own ends, every `ncbi_app`
/// tool's `Diag::end_at_closed_pipe`; Owner 2026-12-04 Q-RGT-PIPE=A;
/// PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10), and the file buffers dropped after this
/// point drop the bytes they hold, as NCBI's file streams lose theirs (NCBI makeblastdb 2.17.0,
/// a reader closed before "Adding sequences from FASTA": the volume's files hold the blocks its
/// buffers wrote, empty for a small input; line RG item T8b; NCBI makeprofiledb 2.17.0: the
/// volume's files and the RPS files, line RG item T8c). A library run is no process that the
/// signal ends: its streams close as they do.
pub(crate) fn end_at_closed_pipe() {
    if crate::cli::is_command_line_run() {
        ENDED_AT_CLOSED_PIPE.store(true, std::sync::atomic::Ordering::Relaxed);
    }
}

/// Whether the command line's run has ended at a closed pipe ([`end_at_closed_pipe`]): what is
/// dropped after it stands for a destructor that NCBI's process, ended by SIGPIPE, never runs
/// (a file buffer's held bytes, `FileBuf`; LMDB's lock files, `super::mdb::Env`).
pub(crate) fn ended_at_closed_pipe() -> bool {
    ENDED_AT_CLOSED_PIPE.load(std::sync::atomic::Ordering::Relaxed)
}

/// An output-only stream (`std::ostream`) over the buffer `B`: its state and its output functions
/// (the `sentry` and the calls on the buffer). makeblastdb 2.17.0's `std::ofstream` is the stream
/// over a file buffer (`Stream`); NCBI's `cout` is the one over standard output's buffer
/// (`super::cout`).
pub(crate) struct BasicStream<B> {
    state: IoState,
    buf: B,
}

/// An output-only `std::ofstream` of makeblastdb 2.17.0 (Linux x64).
pub(crate) type Stream<F> = BasicStream<FileBuf<F>>;

/// The stream on a file, as the writer uses it: on disk, or the file of an `eOutputFile`
/// argument (LOSAT Web's too).
pub(crate) type OfStream = Stream<OpenedFile>;

impl OfStream {
    /// The stream of the file `file`, open already: the `CNcbiOfstream` that an `eOutputFile`
    /// argument opened (`crate::ncbi_app::files::open_output_file`).
    pub(crate) fn of_file(file: OpenedFile) -> Self {
        let mut stream = Self::new();
        stream.open_with(|| Ok(file));
        stream
    }
}

impl<B> BasicStream<B> {
    /// A stream in the good state over `buf`.
    pub(crate) fn with_buf(buf: B) -> Self {
        BasicStream {
            state: IoState::GOOD,
            buf,
        }
    }

    /// The stream buffer.
    pub(crate) fn rdbuf(&self) -> &B {
        &self.buf
    }
}

impl<F: RawFile> Stream<F> {
    /// A stream with no file.
    pub(crate) fn new() -> Self {
        Self::with_buf(FileBuf::closed())
    }

    /// `ofstream(path)`: the file created or truncated; a failure leaves the stream failed.
    pub(crate) fn create(path: &Path) -> Self {
        let mut stream = Self::new();
        stream.open(path);
        stream
    }

    /// `open` of `path` for binary output.
    pub(crate) fn open(&mut self, path: &Path) {
        self.open_with(|| F::open(path));
    }

    /// `open` where `opener` makes the file; it is not called for a stream that has a file.
    pub(crate) fn open_with(&mut self, opener: impl FnOnce() -> io::Result<F>) {
        if self.buf.file.is_some() {
            self.setstate(IoState::FAIL);
            return;
        }
        match opener() {
            Ok(file) => {
                self.buf.keep(NcbiBuffer::new(file.stdio()));
                self.buf.file = Some(file);
                self.buf.held.clear();
                self.state = IoState::GOOD;
            }
            Err(error) => {
                note_failed(&error);
                self.setstate(IoState::FAIL);
            }
        }
    }
}

impl<B: StreamBuf> BasicStream<B> {
    pub(crate) fn rdstate(&self) -> IoState {
        self.state
    }

    /// `clear(state)`.
    pub(crate) fn clear(&mut self, state: IoState) {
        self.state = state;
    }

    /// `setstate(state)`.
    pub(crate) fn setstate(&mut self, state: IoState) {
        self.state = self.state | state;
    }

    /// `fail()`: `failbit` or `badbit`.
    pub(crate) fn fail(&self) -> bool {
        self.state.contains(IoState::FAIL | IoState::BAD)
    }

    pub(crate) fn good(&self) -> bool {
        self.state == IoState::GOOD
    }

    pub(crate) fn bad(&self) -> bool {
        self.state.contains(IoState::BAD)
    }

    /// The `sentry` of an output function: whether the stream may be written.
    fn sentry(&mut self) -> bool {
        if self.good() {
            return true;
        }
        if self.bad() {
            self.setstate(IoState::FAIL);
        }
        false
    }

    /// `write(s, n)`.
    pub(crate) fn write(&mut self, s: &[u8]) {
        if !self.sentry() {
            return;
        }
        if !self.buf.put_bytes(s) {
            self.setstate(IoState::BAD);
        }
    }

    /// `<<` of a string.
    pub(crate) fn insert(&mut self, s: &[u8]) {
        self.write(s);
    }

    /// `put(c)`.
    pub(crate) fn put(&mut self, c: u8) {
        if !self.sentry() {
            return;
        }
        if !self.buf.put_byte(c) {
            self.setstate(IoState::BAD);
        }
    }

    /// `flush()`.
    pub(crate) fn flush(&mut self) {
        if !self.sentry() {
            return;
        }
        if !self.buf.sync() {
            self.setstate(IoState::BAD);
        }
    }

    /// The stream insertion of `endl`: a newline, then `flush()`.
    pub(crate) fn endl(&mut self) {
        self.put(b'\n');
        self.flush();
    }
}

impl<B: FileStreamBuf> BasicStream<B> {
    /// `seekp` to `pos`.
    pub(crate) fn seekp(&mut self, pos: u64) {
        if self.bad() {
            self.setstate(IoState::FAIL);
        }
        if self.fail() {
            return;
        }
        if !self.buf.seek(pos) {
            self.setstate(IoState::FAIL);
        }
    }

    /// `close()`.
    pub(crate) fn close(&mut self) {
        if !self.buf.close() {
            self.setstate(IoState::FAIL);
        }
    }

    /// The stream's destructor (`Drop for FileBuf`: what it holds written, the file closed),
    /// with whether a write or the close of the file that it opened failed other than at a
    /// closed pipe: NCBI's stream drops the failure, which LOSAT's tools report at the run's end
    /// (`report::run_files::OpenFiles::note_failed_write`; in a run, the stream has noted it
    /// already, `note_failed`). A stream that opened no file is no failed write here (the failed
    /// open was noted, `open_with`), nor one after the run met a closed pipe
    /// ([`ended_at_closed_pipe`]: the destructor writes nothing).
    pub(crate) fn end_failed(mut self) -> bool {
        if !self.buf.is_open() || ended_at_closed_pipe() {
            return false;
        }
        self.close();
        self.fail() && !self.buf.closed_pipe()
    }
}

impl<F: RawFile> std::fmt::Debug for Stream<F> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OfStream")
            .field("state", &self.state)
            .field("open", &self.buf.file.is_some())
            .field("held", &self.buf.held.len())
            .finish()
    }
}

#[cfg(test)]
#[path = "ofstream_fixture_tests.rs"]
mod fixture_tests;

#[cfg(test)]
#[path = "ofstream_tests.rs"]
mod tests;
