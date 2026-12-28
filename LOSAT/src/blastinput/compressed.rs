//! Compressed FASTA inputs: a file whose name ends in `.gz`, `.bz2` or `.zst` (in any case) is
//! read through the matching decoder, the rule by which NCBI's makeblastdb reads its `-in` files
//! (line GZ, DECISIONS 1, 2, 4, 8 and 9). The decoders are pure Rust (flate2's zlib-rs backend,
//! a port of zlib's inflate, for deflate; bzip2's libbz2-rs-sys backend; ruzstd), as the pure-Rust
//! runtime boundary requires.
//!
//! A `.gz` file is read as makeblastdb's `CDecompressIStream` on the file with `eGZipFile` reads it
//! (`GzipMembers`, a port of `CZipDecompressor` with the flags `fGZip`): each member's header is
//! looked for in the next 4 KiB of the file and skipped by makeblastdb's own parser (its header
//! CRC is not checked), the deflate data is inflated raw, and the 8-byte trailer is skipped
//! without being checked (a wrong CRC-32 or ISIZE, or a trailer cut short, reads as the intact
//! file). Every member is read, as bgzip and `cat a.gz b.gz` write them; bytes after the last
//! member that are not a gzip header are inflated as deflate data too, and are accepted only
//! where makeblastdb accepts them (fewer than 4 KiB that inflate to nothing). A file that does
//! not start with a gzip header is read as a zlib stream (RFC 1950), up to that stream's end.
//! NCBI's makeblastdb reads only the first bzip2 stream and the first zstd frame and drops the
//! rest without a message; LOSAT reads them all (`PD-LOSAT-NCBI-DEFECTS`, makeblastdb exception).
//! A `.bz2` or `.zst` file whose first stream or frame is cut short gives what makeblastdb reads
//! of it: its data ends where the file ends, with the bytes that makeblastdb's decoder gave out up
//! to there in the calls of its 16 KiB reads (`NcbiReads`; `Bzip2Streams`, `StreamCalls`). A later
//! stream or frame cut short, of which makeblastdb reads nothing, gives its bytes by the same rule,
//! read from its own start as makeblastdb reads a file that starts with it (`PD-LOSAT-NCBI-DEFECTS`,
//! exception 7).
//!
//! Each format has one decoder that is fed the file's bytes in pieces (`Inflater`, in the shape
//! of NCBI's `CCompressionProcessor::Process` and `Finish`): the reader of the command line
//! (`Compression::decoder`) and LOSAT Web's adapter (`PushInflater`) both run it, so a file
//! inflates to the same bytes, or fails with the same words (`Compression::not_data`), however
//! it is cut into pieces.
//!
//! NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1037-1050

use std::io::{self, BufRead, Read};

/// The compression a file name announces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    Gzip,
    Bzip2,
    Zstd,
}

impl Compression {
    pub const ALL: [Compression; 3] = [Compression::Gzip, Compression::Bzip2, Compression::Zstd];

    /// The suffix of the name, as makeblastdb tests it (`.gz`, `.bz2`, `.zst`).
    pub fn suffix(self) -> &'static str {
        match self {
            Compression::Gzip => ".gz",
            Compression::Bzip2 => ".bz2",
            Compression::Zstd => ".zst",
        }
    }

    /// The name of the format in LOSAT's messages.
    pub fn format(self) -> &'static str {
        match self {
            Compression::Gzip => "gzip",
            Compression::Bzip2 => "bzip2",
            Compression::Zstd => "zstd",
        }
    }

    /// A reader of the inflated bytes of `input`: every member, stream or frame, one after the
    /// other. A fault of the compressed data (not this format, an empty file, or cut short where
    /// makeblastdb's decompressor fails: `.gz`, `GzipMembers`) is an error of the read that meets
    /// it, and a file that is neither gzip nor zlib data fails at the first read; a bzip2 or zstd
    /// file whose first stream or frame is cut short gives the bytes makeblastdb reads of it, a
    /// later one by the same rule (`PD-LOSAT-NCBI-DEFECTS`, exception 7; `Bzip2Streams`,
    /// `StreamCalls`). The reader runs this format's `Inflater` on blocks of `input`
    /// (`PullInflater`, `read_block`).
    pub fn decoder<'a>(self, input: impl Read + 'a) -> Box<dyn Read + 'a> {
        Box::new(PullInflater {
            source: io::BufReader::with_capacity(self.read_block(), input),
            inflater: self.inflater(),
            ended: false,
        })
    }

    /// The size of the blocks in which the command line's reader reads a file of this format.
    /// 64 KiB for gzip and bzip2. 256 KiB for zstd: a block of the largest size (128 KiB, with
    /// its 3-byte header and the frame's 4-byte checksum) then mostly lies inside one read
    /// block, and ruzstd decodes it there instead of from a copy (`ZstdFrames::gather`); the
    /// output of each read does not hang on the size, which only says when a whole block is at
    /// hand. A gzip read does hang on it where the data is damaged (an `inflate()` call that
    /// fails gives none of its output, so the size decides how many inflated bytes reach the
    /// reader before the error), and bzip2 makes makeblastdb's calls on blocks of any size
    /// (`Bzip2Streams`); both keep the size they had.
    fn read_block(self) -> usize {
        match self {
            Compression::Gzip | Compression::Bzip2 => 1 << 16,
            Compression::Zstd => 1 << 18,
        }
    }

    /// The inflater of a file of this format, to be fed its bytes in pieces (`Inflater::step`).
    pub fn inflater(self) -> Inflater {
        let core = match self {
            Compression::Gzip => Core::Gzip(GzipMembers::new()),
            Compression::Bzip2 => Core::Bzip2(Bzip2Streams::new()),
            Compression::Zstd => Core::Zstd(Box::new(ZstdFrames::new())),
        };
        Inflater {
            core,
            started: false,
            failed: None,
        }
    }

    /// LOSAT's sentence for the file `name` (with this format's suffix) whose bytes are not this
    /// format, or are cut short where makeblastdb's decompressor fails (`.gz`, `GzipMembers`):
    /// `fault` is the error of the inflater (line GZ, DECISIONS 5). The command line puts
    /// the option before it (`-query: `, `-subject: `, `-in: `).
    pub fn not_data(self, name: &str, fault: &str) -> String {
        format!(
            "'{name}' is named {suffix} but is not {format} data ({fault}); LOSAT reads a file named {suffix} through {format}",
            suffix = self.suffix(),
            format = self.format(),
        )
    }
}

/// The compression a file name announces by its suffix, in any case (`NStr::eNocase`), or `None`
/// for a plain name. `-` and names without a suffix are plain.
pub fn compression_of_name(path: &std::path::Path) -> Option<Compression> {
    let bytes = path.as_os_str().as_encoded_bytes();
    Compression::ALL.into_iter().find(|compression| {
        let suffix = compression.suffix().as_bytes();
        bytes.len() >= suffix.len()
            && bytes[bytes.len() - suffix.len()..].eq_ignore_ascii_case(suffix)
    })
}

/// What one `Inflater::step` did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Progress {
    /// The bytes taken from the start of the input. The caller gives the rest of the input again,
    /// before what follows it.
    pub taken: usize,
    /// The inflated bytes written at the start of the output.
    pub written: usize,
    /// The data has ended (`eStatus_EndOfData`): no more output follows, and the input after
    /// the end is not read (a zlib stream's end, or the end of the file).
    pub ended: bool,
}

impl Progress {
    /// The input is all taken and more is needed before the next output.
    fn more(taken: usize) -> Self {
        Self {
            taken,
            written: 0,
            ended: false,
        }
    }

    fn written(taken: usize, written: usize) -> Self {
        Self {
            taken,
            written,
            ended: false,
        }
    }

    fn ended(taken: usize) -> Self {
        Self {
            taken,
            written: 0,
            ended: true,
        }
    }
}

/// The inflater of one compressed file, fed its bytes in pieces: the one decoder of each format,
/// which the reader of the command line (`Compression::decoder`) and the pieces of LOSAT Web
/// (`PushInflater`) both run, so that a file gives the same bytes, or fails with the same words,
/// however it is cut. Built by `Compression::inflater`.
///
/// NCBI reference (598d8ae6): c++/include/util/compress/compress.hpp:510-521, 532-540
/// `step` is `Process` (`at_end` false) and `Finish` (`at_end` true, after the last input) in
/// one: `Progress::taken` is `in_len` less `*in_avail`, `Progress::written` is `*out_avail`,
/// `Progress::ended` is `eStatus_EndOfData`, and an error is `eStatus_Error`.
pub struct Inflater {
    core: Core,
    /// A byte of input was given: the file is not empty.
    started: bool,
    /// The error that ended the inflation, which every later step gives again.
    failed: Option<(io::ErrorKind, String)>,
}

/// The error of a step that, given input or at the end of the input, took none of it, wrote
/// nothing and did not end: a decoder that would make a reader or a push loop wait forever. No
/// decoder does so on any input known; the check keeps a fault of one from hanging the command
/// line or a browser tab.
const STALLED: &str = "the decoder neither took input nor gave output";

/// The decoder of each format, on pushed input.
enum Core {
    Gzip(GzipMembers),
    Bzip2(Bzip2Streams),
    Zstd(Box<ZstdFrames>),
}

impl Inflater {
    /// Inflates from `input` (any length, cut anywhere) into `out`. `at_end` says that no input
    /// follows `input`. A step writes no output and does not end only where it needs more input
    /// than it was given: it has then taken all of `input` (a unit that must be whole before it
    /// is decoded, such as a zstd block or the 4 KiB of a gzip header check, is kept inside),
    /// and it is never so at the end. A step that, given input or at the end, neither takes,
    /// writes nor ends is an error (`STALLED`), so that a loop of steps always ends, whatever a
    /// decoder does. An empty `out` takes and gives nothing (NCBI's `eStatus_Overflow`). After
    /// an error, every step gives the same error.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1358-1361
    /// No NCBI counterpart for the empty file: makeblastdb's `x_VerifyInputFilesType` refuses
    /// an empty `-in` before it is opened; at the end of an input that brought no byte, the
    /// inflater fails with "the file is empty" for every format (no gzip or bzip2 header, no
    /// zstd frame), where the decoders would otherwise read it as an empty input (line GZ,
    /// DECISIONS 5).
    pub fn step(&mut self, input: &[u8], at_end: bool, out: &mut [u8]) -> io::Result<Progress> {
        if let Some((kind, message)) = &self.failed {
            return Err(io::Error::new(*kind, message.clone()));
        }
        if out.is_empty() {
            return Ok(Progress::default());
        }
        self.started |= !input.is_empty();
        let result = if at_end && !self.started {
            Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "the file is empty",
            ))
        } else {
            match &mut self.core {
                Core::Gzip(core) => core.step(input, at_end, out),
                Core::Bzip2(core) => core.step(input, at_end, out),
                Core::Zstd(core) => core.step(input, at_end, out),
            }
        };
        let result = result.and_then(|progress| {
            if progress == Progress::default() && (at_end || !input.is_empty()) {
                return Err(io::Error::new(io::ErrorKind::InvalidData, STALLED));
            }
            Ok(progress)
        });
        if let Err(error) = &result {
            self.failed = Some((error.kind(), error.to_string()));
        }
        result
    }
}

/// The reader of the command line (`Compression::decoder`): the inflater on the blocks of a
/// buffered source, as `CCompressionStreambuf` reads makeblastdb's `CDecompressIStream`.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441
/// Each read gives the output of one step that writes; the end of the source is the step with
/// `at_end` (`Flush` with the state `eFinalize` calls `Finish`).
struct PullInflater<R: Read> {
    source: io::BufReader<R>,
    inflater: Inflater,
    ended: bool,
}

impl<R: Read> Read for PullInflater<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() || self.ended {
            return Ok(0);
        }
        // Each step takes input, writes, ends or fails (`Inflater::step`, `STALLED`), and an
        // empty block from the source is its end: the loop ends.
        loop {
            let input = self.source.fill_buf()?;
            let at_end = input.is_empty();
            let progress = self.inflater.step(input, at_end, buf)?;
            self.source.consume(progress.taken);
            self.ended = progress.ended;
            if progress.written > 0 || progress.ended {
                return Ok(progress.written);
            }
        }
    }
}

/// The inflater of LOSAT Web's adapter: the pieces of a compressed file go in as they are read
/// (`push`), the inflated bytes come out through a sink in pieces of up to `OUTPUT_SIZE` bytes,
/// and `finish` ends the file. It runs the same `Inflater` as the command line's reader: a file
/// that the reader inflates gives the reader's bytes, and one that the reader refuses fails
/// with the reader's error (kind and words). After an error the value gives that error again.
/// The bytes the sink got before an error are not the reader's bytes before it: how far a
/// decoder gets before it meets the fault hangs on the sizes of the pieces (a failing
/// `inflate()` call gives none of its output, for one), so the caller drops them; LOSAT Web's
/// adapter refuses the whole file.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:469-496
/// (`CCompressionStreambuf::ProcessStreamWrite`, the writer of a `CDecompressOStream`.) The
/// output buffer goes to the sink when it is full and at the end of each `push`; after the end
/// of the data the rest of the input is not read.
pub struct PushInflater {
    inflater: Inflater,
    out: Box<[u8]>,
    filled: usize,
    ended: bool,
}

impl PushInflater {
    /// The size of the output buffer: the largest piece given to a sink.
    pub const OUTPUT_SIZE: usize = 1 << 20;

    pub fn new(compression: Compression) -> Self {
        Self {
            inflater: compression.inflater(),
            out: vec![0; Self::OUTPUT_SIZE].into_boxed_slice(),
            filled: 0,
            ended: false,
        }
    }

    /// Inflates all of `chunk`, the next bytes of the file, and gives `sink` every inflated
    /// byte the inflater has released. On an error, what the sink got from this file is to be
    /// dropped (see `PushInflater`).
    pub fn push(&mut self, mut chunk: &[u8], sink: &mut dyn FnMut(&[u8])) -> io::Result<()> {
        while !chunk.is_empty() && !self.ended {
            let progress = self
                .inflater
                .step(chunk, false, &mut self.out[self.filled..])?;
            // A step given input takes, writes, ends or fails (`STALLED`): the loop ends.
            chunk = &chunk[progress.taken..];
            self.keep(progress, sink);
        }
        self.flush(sink);
        Ok(())
    }

    /// The end of the file: gives `sink` the rest of the inflated bytes, or the error of data
    /// cut short (or of an empty file); on an error, what the sink got from this file is to be
    /// dropped (see `PushInflater`).
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:238-240, 277-279
    pub fn finish(mut self, sink: &mut dyn FnMut(&[u8])) -> io::Result<()> {
        while !self.ended {
            let progress = self
                .inflater
                .step(&[], true, &mut self.out[self.filled..])?;
            // At the end a step writes, ends or fails (`STALLED`): the loop ends.
            self.keep(progress, sink);
        }
        self.flush(sink);
        Ok(())
    }

    /// Counts a step's output, and gives a full buffer to the sink.
    fn keep(&mut self, progress: Progress, sink: &mut dyn FnMut(&[u8])) {
        self.filled += progress.written;
        self.ended = progress.ended;
        if self.filled == self.out.len() {
            self.flush(sink);
        }
    }

    fn flush(&mut self, sink: &mut dyn FnMut(&[u8])) {
        if self.filled > 0 {
            sink(&self.out[..self.filled]);
            self.filled = 0;
        }
    }
}

/// The largest gzip header that makeblastdb's decompressor looks for: the header of each member
/// is looked for in the next `MAX_HEADER_SIZE` bytes of the file.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:99-100
const MAX_HEADER_SIZE: usize = 1024 * 4;

/// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:137-146
const GZ_MAGIC: [u8; 2] = [0x1f, 0x8b];
const HEAD_CRC: u8 = 0x02;
const EXTRA_FIELD: u8 = 0x04;
const ORIG_NAME: u8 = 0x08;
const COMMENT: u8 = 0x10;
const RESERVED: u8 = 0xE0;
/// zlib.h `Z_DEFLATED`.
const Z_DEFLATED: u8 = 8;

/// The length of the gzip header at the start of `buf`, or 0 where makeblastdb finds none: fewer
/// than 10 bytes, another magic or method, a reserved flag set, or a header that does not end
/// within `buf`. The extra field, the name and the comment are skipped, and so are the 2 bytes of
/// the header CRC, which is not checked. A name or comment without its NUL ends at the end of
/// `buf` (so a name longer than `buf` makes a header of all of `buf`).
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:151-211
fn check_gzip_header(buf: &[u8]) -> usize {
    let src_len = buf.len();
    if src_len < 10 {
        return 0;
    }
    if buf[0] != GZ_MAGIC[0] || buf[1] != GZ_MAGIC[1] {
        return 0;
    }
    let method = buf[2];
    let flags = buf[3];
    if method != Z_DEFLATED || (flags & RESERVED) != 0 {
        return 0;
    }
    let mut header_len = 10;
    if (flags & EXTRA_FIELD) != 0 {
        if header_len + 2 > src_len {
            return 0;
        }
        let len = usize::from(buf[header_len]) | (usize::from(buf[header_len + 1]) << 8);
        header_len += 2 + len;
    }
    // Skip a NUL-terminated string: past the NUL, or to the end of the source.
    let skip_string = |mut header_len: usize| {
        while header_len < src_len {
            header_len += 1;
            if buf[header_len - 1] == 0 {
                break;
            }
        }
        header_len
    };
    if (flags & ORIG_NAME) != 0 {
        header_len = skip_string(header_len);
    }
    if (flags & COMMENT) != 0 {
        header_len = skip_string(header_len);
    }
    if (flags & HEAD_CRC) != 0 {
        header_len += 2;
    }
    if header_len > src_len {
        return 0;
    }
    header_len
}

/// Where `GzipMembers` is in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum GzipState {
    /// At the start of the file or after a member's trailer: a header is looked for.
    CheckHeader,
    /// Inflating the data after a header check.
    Inflate,
    /// A member ended: so many bytes of its trailer are still to skip.
    Trailer(usize),
    /// No more data: the end of the file, or the end of a zlib stream.
    End,
}

/// The inflated bytes of a `.gz` file, read as makeblastdb reads them: a port of NCBI's
/// `CZipDecompressor` with the flags of `CDecompressIStream::eGZipFile` (`fGZip` is
/// `fCheckFileHeader`, `fWriteGZipFormat` and `fAllowConcatenatedGZip` together, of which `fWriteGZipFormat`
/// concerns only the compressor; not `fAllowTransparentRead` nor `fAllowEmptyData`), as
/// `CCompressionStreambuf` drives it. Where makeblastdb's stream gives bytes, this gives the same
/// bytes; where it fails, the read fails, with LOSAT's message (line GZ, DECISIONS 5, narrowed for
/// `.gz` by swebok-improve SW8 DECISIONS 38 and 41: a damaged or cut-short `.gz` is refused where
/// makeblastdb's decompressor fails).
///
/// The rules, at each header check (the start of the file and the end of each member's data):
/// - the header is looked for in the next `MAX_HEADER_SIZE` bytes (`check_gzip_header`); where
///   one is found it is skipped and the data is inflated as raw deflate, and where none is found
///   the data is inflated as raw deflate still if an earlier member had a header (`m_IsGZ` is
///   never cleared), or as a zlib stream (RFC 1950, with its Adler-32 checked) at the start of
///   the file;
/// - at the end of a member's deflate data, its 8-byte trailer is skipped, not checked (as many
///   of its bytes as the file still has), and the next header is looked for;
/// - at the end of a zlib stream the reading ends, whatever follows;
/// - a deflate error is an error; at the end of the file inside the data, the read fails, except
///   where the rest of the file after the header check was shorter than `MAX_HEADER_SIZE` (it
///   was then kept for the check, and makeblastdb inflates it in `Finish`) and inflated to no
///   bytes at all: the reading then ends there without an error.
///
/// The deflate and zlib data is inflated by flate2's zlib-rs backend, a Rust port of zlib's
/// `inflate.c` and `inftrees.c`, where makeblastdb calls the system's zlib `inflate()` (the
/// official Linux build links `libz.so.1`) with `Z_SYNC_FLUSH`, window bits 15 (raw: -15), and
/// a new stream for each member (`inflateEnd` + `inflateInit2_`, so no match reaches into an
/// earlier member): the same checks (a distance past the start of the window, a missing
/// end-of-block code, incomplete or over-subscribed code sets), the same input consumed when the
/// data runs out. flate2's default backend, miniz_oxide, reads some data that zlib refuses and
/// refuses some that zlib waits on. A host whose `libz.so.1` is another inflater (zlib-ng in its
/// zlib-compatible build) could in principle differ from zlib where the data is damaged.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/stream_util.cpp:47, 166-178
/// c++/include/util/compress/zlib.hpp:103-104, 118-120
///
/// The input is pushed (`step`), as `CZipDecompressor::Process` takes it: the bytes of a header
/// check are kept in the cache until it holds `MAX_HEADER_SIZE` bytes or the input ends, and
/// the bytes of a trailer that a later input holds are skipped there (`m_SkipInput`).
struct GzipMembers {
    /// The bytes taken for the last header check (`m_Cache`), inflated from `cache_at` before
    /// more input is taken.
    cache: Vec<u8>,
    cache_at: usize,
    inflater: flate2::Decompress,
    state: GzipState,
    /// A gzip header was found (`m_IsGZ`).
    is_gz: bool,
    /// The rest of the file was shorter than `MAX_HEADER_SIZE` at the last header check.
    rest_in_cache: bool,
}

impl GzipMembers {
    fn new() -> Self {
        Self {
            cache: Vec::with_capacity(MAX_HEADER_SIZE),
            cache_at: 0,
            inflater: flate2::Decompress::new(false),
            state: GzipState::CheckHeader,
            is_gz: false,
            rest_in_cache: false,
        }
    }

    /// Looks for a header in the next `MAX_HEADER_SIZE` bytes and starts the inflater.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1412-1469
    /// The cache is filled from the input until it holds `kMaxHeaderSize` bytes; with fewer
    /// bytes left in the file, the input ends first and the check is made in `Finish`, on the rest
    /// of the file (`rest_in_cache`). The window bits are `MAX_WBITS` (15), flate2's. `reset`
    /// starts a new stream with an empty window, as `inflateEnd` + `inflateInit2_` do: a match of
    /// a later member cannot reach back into the member before. False while the cache waits for
    /// more input.
    fn check_header(&mut self, input: &[u8], taken: &mut usize, at_end: bool) -> bool {
        self.cache.drain(..self.cache_at);
        self.cache_at = 0;
        let count = (MAX_HEADER_SIZE - self.cache.len()).min(input.len() - *taken);
        self.cache.extend_from_slice(&input[*taken..*taken + count]);
        *taken += count;
        if self.cache.len() < MAX_HEADER_SIZE && !at_end {
            return false;
        }
        if self.cache.is_empty() {
            // The end of the file after a member's trailer (an empty file is refused by
            // `Inflater::step` before).
            self.state = GzipState::End;
            return true;
        }
        self.rest_in_cache = self.cache.len() < MAX_HEADER_SIZE;
        let header_len = check_gzip_header(&self.cache);
        if header_len > 0 {
            self.cache_at = header_len;
            self.is_gz = true;
        }
        self.inflater.reset(!self.is_gz);
        self.state = GzipState::Inflate;
        true
    }

    /// The deflate data ended (`Z_STREAM_END`): a member's trailer follows, then another header
    /// check; a zlib stream ends the reading.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1513-1526, 1555-1564
    /// The trailer's CRC-32 and ISIZE are skipped, never compared; `m_SkipInput` skips the bytes
    /// of the trailer that a later input block holds, and at the end of the file (a trailer
    /// cut short) `Finish` ends the data (`Process` returns `eStatus_Success` with no output).
    fn stream_end(&mut self) {
        self.state = if self.is_gz {
            GzipState::Trailer(8)
        } else {
            GzipState::End
        };
    }

    /// Skips up to `left` bytes of a member's trailer, from the cache, then from the input; false
    /// while more input is to be skipped.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1382-1404
    /// At the end of the input the trailer is cut short, and the next header check finds the end
    /// of the file.
    fn skip_trailer(
        &mut self,
        mut left: usize,
        input: &[u8],
        taken: &mut usize,
        at_end: bool,
    ) -> bool {
        let cached = (self.cache.len() - self.cache_at).min(left);
        self.cache_at += cached;
        left -= cached;
        let count = left.min(input.len() - *taken);
        *taken += count;
        left -= count;
        if left > 0 && !at_end {
            self.state = GzipState::Trailer(left);
            return false;
        }
        self.state = GzipState::CheckHeader;
        true
    }

    /// The file ended inside deflate or zlib data, and the inflater has given out all it can.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1617-1630
    /// c++/src/util/compress/api/zlib.cpp:1555-1566
    /// At the end of the input the stream buffer calls `Finish`, which calls `Process` without
    /// input: `inflate()` makes no progress (`Z_BUF_ERROR`), an error. One `Process` in `Finish`
    /// ends the data instead: the one that inflates a cache holding the rest of the file and
    /// gives no output (`Z_OK`, input consumed). zlib's `inflate()` stops early only for want of
    /// output room, after decoding the next symbol; a later call then gives that symbol's bytes,
    /// so a call without output comes only first after the header check, when nothing of the
    /// rest inflates to a byte.
    fn end_of_input(&mut self) -> io::Result<()> {
        if self.rest_in_cache && self.inflater.total_in() > 0 && self.inflater.total_out() == 0 {
            self.state = GzipState::End;
            return Ok(());
        }
        Err(self.fault("incomplete"))
    }

    /// LOSAT's words for a fault that makes makeblastdb's stream fail (line GZ, DECISIONS 5).
    fn fault(&self, what: &str) -> io::Error {
        let message = if self.is_gz {
            format!("{what} deflate stream")
        } else if self.inflater.total_out() == 0 && what == "corrupt" {
            "invalid gzip header".to_string()
        } else {
            format!("{what} zlib stream")
        };
        let kind = if what == "incomplete" {
            io::ErrorKind::UnexpectedEof
        } else {
            io::ErrorKind::InvalidData
        };
        io::Error::new(kind, message)
    }

    /// One `Inflater::step` of a `.gz` file: the header checks, trailers and inflation up to
    /// the first output, the end of the data, or the end of `input` (all of it taken).
    fn step(&mut self, input: &[u8], at_end: bool, out: &mut [u8]) -> io::Result<Progress> {
        let mut taken = 0;
        loop {
            match self.state {
                GzipState::End => return Ok(Progress::ended(taken)),
                GzipState::CheckHeader => {
                    if !self.check_header(input, &mut taken, at_end) {
                        return Ok(Progress::more(taken));
                    }
                }
                GzipState::Trailer(left) => {
                    if !self.skip_trailer(left, input, &mut taken, at_end) {
                        return Ok(Progress::more(taken));
                    }
                }
                GzipState::Inflate => {
                    // NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1472-1489
                    // The cache first, then the input; any `inflate()` error is the stream's
                    // error (`eStatus_Error`, zlib.cpp:1565-1566). The inflater is called
                    // without input only at the end of the file (`Finish`).
                    let from_cache = self.cache_at < self.cache.len();
                    let data: &[u8] = if from_cache {
                        &self.cache[self.cache_at..]
                    } else {
                        &input[taken..]
                    };
                    if data.is_empty() && !at_end {
                        return Ok(Progress::more(taken));
                    }
                    let end_of_file = data.is_empty();
                    let (read_before, given_before) =
                        (self.inflater.total_in(), self.inflater.total_out());
                    let status = self
                        .inflater
                        .decompress(data, out, flate2::FlushDecompress::Sync);
                    let consumed = (self.inflater.total_in() - read_before) as usize;
                    let produced = (self.inflater.total_out() - given_before) as usize;
                    if from_cache {
                        self.cache_at += consumed;
                    } else {
                        taken += consumed;
                    }
                    match status {
                        Err(_) => return Err(self.fault("corrupt")),
                        Ok(flate2::Status::StreamEnd) => self.stream_end(),
                        Ok(_) if consumed == 0 && produced == 0 => {
                            if end_of_file {
                                self.end_of_input()?;
                                continue;
                            }
                            // Input that the inflater neither reads nor answers with an error.
                            return Err(self.fault("corrupt"));
                        }
                        Ok(_) => {}
                    }
                    if produced > 0 {
                        return Ok(Progress::written(taken, produced));
                    }
                }
            }
        }
    }
}

/// The streams of a `.bz2` file, one after the other, as pbzip2 and `cat a.bz2 b.bz2` write
/// them, on `bzip2::Decompress` (libbz2-rs-sys, a Rust port of libbzip2), called as makeblastdb's
/// `CDecompressIStream` calls libbzip2 (`NcbiReads`): each call gets the rest of the file's
/// 16 KiB read under way and room for 16 KiB of output, 1 byte less after the first output; the end
/// of the file ends the data without a call. libbzip2 gives a block's output only once it has decoded
/// the block's last symbol, and takes no input before it has given all of it out; so a file cut
/// short gives the output of every block whose last symbol lies before the cut, but where the file
/// ends with the byte of that symbol: that block then gives only what the room of the call that took
/// the byte held, after what the call first gave of the block before. A file that ends in a stream's
/// header or block header gives nothing more, and a stream's trailer is checked only where the file
/// holds it whole; damaged data (another magic number, a block's CRC, a data error) fails the read.
///
/// libbzip2 is a machine that waits at each point either for input or for room, so a call can be
/// made in parts (`Bzip2Call`), each from the caller's own `input` into its own `out`: where `input`
/// ends inside the read, the call goes on with the next piece, and where `out` is smaller than the
/// room, with the next `out`. The parts take and give what the one call does (where the call
/// fails, the parts before the fault are given), no byte is copied on the way, and nothing is
/// written that the caller does not ask for.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/bzip2.cpp:770-841 (`Process`: one call of
/// `BZ2_bzDecompress`, `BZ_STREAM_END` ends the data, any other result than `BZ_OK` fails),
/// 858-872 (`Finish`: the end of the data, without a call of libbzip2)
/// makeblastdb's `CBZip2Decompressor` ends the data at the first stream's end; LOSAT reads the
/// streams after it (`PD-LOSAT-NCBI-DEFECTS`, makeblastdb exception; line GZ, DECISIONS 9), each
/// with a new decoder and from its own start, as makeblastdb reads a file that starts with it: the
/// 16 KiB reads and the room of the first output begin again there, as at a later zstd frame
/// (`StreamCalls`).
///
/// bzip2 0.6.1 reference: src/bufread.rs:178-221 (`impl<R: BufRead> Read for BzDecoder<R>`: a new
/// `Decompress` at a stream's end where more input follows)
/// (bzip2's notice and the MIT License: THIRD_PARTY_NOTICES, section 7 (bzip2).)
struct Bzip2Streams {
    data: bzip2::Decompress,
    /// The stream ended (`Status::StreamEnd`): a new one starts where more input follows.
    done: bool,
    /// makeblastdb's reads of the current stream: the bytes the decoder has taken, from the
    /// stream's start, and whether a call has given output.
    reads: NcbiReads,
    /// The call under way; `None` between calls.
    call: Option<Bzip2Call>,
}

/// What is left of one of makeblastdb's calls of libbzip2 after its parts so far.
#[derive(Clone, Copy)]
struct Bzip2Call {
    /// The bytes of the 16 KiB read that the decoder has not taken (the file may end before them).
    read: usize,
    /// The room for output.
    room: usize,
    /// The last part filled its `out`: the decoder may hold more, which it gives without input.
    full: bool,
}

impl Bzip2Streams {
    fn new() -> Self {
        Self {
            data: bzip2::Decompress::new(false),
            done: false,
            reads: NcbiReads::default(),
            call: None,
        }
    }

    /// One part of `call`: the decoder's call and its account; the bytes taken and given. Never
    /// inlined: it holds libbz2-rs-sys's loop that writes and checks each output byte, whose
    /// registers would otherwise hang on the code around it (1.5 to 3.4 instructions more a byte
    /// as the decoder's call alone and inside `Inflater::step`).
    #[inline(never)]
    fn part(
        &mut self,
        call: &mut Bzip2Call,
        input: &[u8],
        out: &mut [u8],
    ) -> io::Result<(usize, usize)> {
        let len = call.read.min(input.len());
        let part = call.room.min(out.len());
        let (before_in, before_out) = (self.data.total_in(), self.data.total_out());
        let status = self
            .data
            .decompress(&input[..len], &mut out[..part])
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let consumed = (self.data.total_in() - before_in) as usize;
        let produced = (self.data.total_out() - before_out) as usize;
        self.done = status == bzip2::Status::StreamEnd;
        if !self.done && len > 0 && part > 0 && consumed == 0 && produced == 0 {
            // A part given input and room that neither takes nor gives (`Inflater::step`,
            // `STALLED`).
            return Err(io::Error::new(io::ErrorKind::InvalidData, STALLED));
        }
        self.reads.call(consumed as u64, produced as u64);
        call.read -= consumed;
        call.room -= produced;
        call.full = produced == part && call.room > 0;
        // The call goes on where the decoder waits for room that `out` did not have, or for the
        // bytes of the read that follow `input`.
        let goes_on = call.full || (consumed == len && call.read > 0);
        self.call = (!self.done && goes_on).then_some(*call);
        Ok((consumed, produced))
    }

    /// One `Inflater::step` of a `.bz2` file: the parts of the decoder's calls up to the first
    /// output, the end of the file or the end of `input` (all of it taken).
    fn step(&mut self, input: &[u8], at_end: bool, out: &mut [u8]) -> io::Result<Progress> {
        let mut taken = 0;
        loop {
            if taken == input.len() && !self.call.is_some_and(|call| call.full) {
                // At the end of the file makeblastdb's `Finish` ends the data, and what the
                // decoder still holds is not given out.
                return Ok(if at_end {
                    Progress::ended(taken)
                } else {
                    Progress::more(taken)
                });
            }
            let mut call = match self.call {
                Some(call) => call,
                None => {
                    if self.done {
                        self.data = bzip2::Decompress::new(false);
                        self.done = false;
                        self.reads = NcbiReads::default();
                    }
                    Bzip2Call {
                        read: self.reads.read_rest() as usize,
                        room: self.reads.room() as usize,
                        full: false,
                    }
                }
            };
            let (consumed, produced) = self.part(&mut call, &input[taken..], out)?;
            taken += consumed;
            if produced > 0 {
                return Ok(Progress::written(taken, produced));
            }
        }
    }
}

/// Where `ZstdFrames::gather` found the next unit whole.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Whole {
    /// In the piece of input, from the bytes taken so far: so many bytes.
    Input(usize),
    /// In `ZstdFrames::unit`, its first so many bytes: after `ZstdState::OnePass` the frame's
    /// later blocks follow them there.
    Gathered(usize),
}

/// Where `ZstdFrames` is in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ZstdState {
    /// Between frames: the next frame's header is gathered.
    Between,
    /// A skippable frame: so many bytes of it are still to pass over.
    Skip(u64),
    /// Inside a frame whose header is read, up to its first block, which is gathered and decoded
    /// (`ZstdFrames::step`). A frame whose first block is its last goes on in `OneBlock`; one
    /// whose first block is not, in `Finishing`, then `Blocks`.
    Frame,
    /// The current frame's first block was its last: ruzstd has finished the frame with it. Its
    /// bytes are given out (`ZstdFrames::give_finished`), then its end is checked
    /// (`ZstdFrames::check_frame`) and the next frame's header read. The state is the result of
    /// that block's decoding (`decode_blocks`), which the step does not ask ruzstd again
    /// (`is_finished`, `can_collect`).
    OneBlock,
    /// The first block of the current frame is decoded and is not the frame's last, its 3-byte
    /// header `header`, `used` bytes with it: `unit` holds `FINISHED`, which ruzstd decodes next,
    /// then `ZstdFrames::calls` takes the frame from its start up to that block
    /// (`ZstdFrames::more_blocks`), and the frame goes on in `Blocks`.
    Finishing { header: [u8; 3], used: usize },
    /// After the first block of a frame that has more: ruzstd counts the frame as finished
    /// (`FINISHED`), and `ZstdFrames::calls` takes each block as libzstd takes it; the bytes are
    /// given out but the frame's window (`ZstdFrames::window`) up to its last block.
    Blocks,
    /// The file has ended inside the current frame's block whose 3-byte header is `header`,
    /// `present` bytes of it there: `unit` holds the last block that ruzstd decodes of them
    /// (`ZstdFrames::cut`), before which the decoder held `before` bytes; then
    /// `ZstdFrames::calls` takes the block, and the data ends (`Cut`) where the frame's content
    /// size does not refuse it (`ZstdFrames::end_cut`).
    CutBlock {
        header: [u8; 3],
        present: usize,
        before: usize,
    },
    /// A frame that its window does not hold as libzstd's one pass reads it (`reads_in_one_pass`):
    /// the frame is gathered in `ZstdFrames::unit` from its start, its header first, block by
    /// block up to its end, at most `ZSTD_ONE_PASS_LIMIT` bytes, then its header is read again
    /// (`ZstdFrames::step`). The header and the block headers gathered so far give the frame's
    /// bytes up to `end`, from its start, and up to its end once `last`, its last block's header
    /// read (`walk_frame`).
    OnePass { end: usize, last: bool },
    /// The file has ended inside a frame: the bytes the decoder holds are given out but the last
    /// `lost`, which libzstd had not given out (`StreamCalls`), then the data ends.
    Cut { lost: usize },
}

/// The frames of a zstd file, read one after the other. ruzstd's `StreamingDecoder` reads one
/// frame and stops; pzstd and `cat a.zst b.zst` write several, pzstd with a skippable frame
/// before each, which this reader passes over (`ReadFrameHeaderError::SkipFrame`). At the end of
/// each frame the bytes are checked against the frame's `Content_Checksum` and
/// `Frame_Content_Size` (`check_frame`), which ruzstd reads but does not compare.
///
/// The input is pushed (`step`); ruzstd reads from a `Read`. Each call of ruzstd is made on a
/// slice that holds its whole unit: a frame header (`FrameDecoder::reset`) or a block with,
/// after the frame's last block, the frame's `Content_Checksum` (`FrameDecoder::decode_blocks`
/// up to one block, `UptoBlocks`), sized from their first bytes (`frame_header_len`, `block_len`). The
/// slice is the piece of input itself where it holds the whole unit, else the unit gathered in
/// `unit` from the pieces (`gather`, `decode_unit`). A unit that the end of the file cuts short
/// is never given to ruzstd: the file ends there as makeblastdb ends it, with the bytes libzstd
/// gave out before (`StreamCalls`, `ZstdState::Cut`), or is refused where libzstd refuses it
/// before the end of the file (`ZstdFrames::cut`).
///
/// No NCBI counterpart: makeblastdb's `CZstdDecompressor` inflates with libzstd's
/// `ZSTD_decompressStream` and ends the data at the first frame's end; LOSAT reads the frames
/// after it (`PD-LOSAT-NCBI-DEFECTS`, makeblastdb exception; line GZ, DECISIONS 9).
/// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:937-967
struct ZstdFrames {
    decoder: ruzstd::decoding::FrameDecoder,
    state: ZstdState,
    /// The bytes taken for the unit that ruzstd decodes next, where no piece of input held it
    /// whole; in `ZstdState::OnePass` and after it, the bytes gathered of that frame, of which
    /// ruzstd then decodes the header and each block from here. Never a byte after that unit or that
    /// frame, so that the bytes after them are the input's that are not taken yet, where every
    /// state reads on (`ZstdState::Skip` passes over the input's bytes only).
    unit: Vec<u8>,
    /// The current frame ends with a `Content_Checksum`.
    checksum: bool,
    /// The current frame's Frame_Header_Descriptor, its header's fifth byte (the low byte here),
    /// and the byte after it, its Window_Descriptor where it is not Single_Segment
    /// (`window_size`). The descriptor tells whether the header has a `Frame_Content_Size` field
    /// (`ZSTD_CONTENT_SIZE_FIELD`), also one that gives 0, as ruzstd's `content_size` is 0 for a
    /// header without the field too.
    descriptor: u16,
    /// The bytes of the current frame, from its start, that libzstd may read in one pass
    /// (`BlockLimit::room`): `ZSTD_ONE_PASS_LIMIT` where its header declares a
    /// `Frame_Content_Size` of at most that many bytes, else 0; 0 too where `ZstdState::OnePass`
    /// found that the frame does not end within them. Set with `descriptor`, where the frame's
    /// header is read, once a frame.
    pass: u64,
    /// The current frame's largest block (`BlockMax`, `BlockLimit::max`). Set with `descriptor`,
    /// where the frame's header is read, once a frame.
    max: BlockMax,
    /// Bytes of the current frame given out so far.
    produced: u64,
    /// The decoder has read a frame header and reserved that frame's window. LOSAT: ruzstd
    /// reserves the ring buffer for the window only when a decoder that already has a state is
    /// reset, and a decoder's first frame creates its state without reserving, so the buffer
    /// grows by doubling as the blocks arrive. A native allocator hands the smaller regions back;
    /// a Wasm allocator cannot reuse them for the next larger one, and the linear memory, which
    /// never shrinks, ends near twice the buffer (the Web app's Data worker, `--long=27` file:
    /// 270.6 MiB where the window is 91.7 MiB). The first frame's header is therefore read a
    /// second time, with the `reset` of a decoder that has its state, which reserves what every
    /// later frame reserves. Every frame and input, no size rule.
    /// ruzstd 0.9.1 reference: src/decoding/frame_decoder.rs:200-210 (`FrameDecoder::reset`: the
    /// reset of a decoder that has its state, a new state otherwise), 103-119
    /// (`FrameDecoderState::new`: `DecoderScratch::new` with `window_size`, whose
    /// `DecodeBuffer::new` reserves nothing, src/decoding/decode_buffer.rs:35-44), 121-134
    /// (`FrameDecoderState::reset`: the reset of `decoder_scratch` with `window_size`),
    /// src/decoding/decode_buffer.rs:46-49 (`DecodeBuffer::reset`: the reserve of `self.window_size`
    /// in `self.buffer`), src/decoding/ringbuffer.rs:64-100 (`reserve`, `reserve_amortized`: the doubling).
    reserved: bool,
    /// makeblastdb's calls of libzstd on the current frame (`StreamCalls`), from the frame's
    /// start, where they decide what the data gives: from its first block on where that is not
    /// its last (`ZstdState::Blocks`), or where the end of the file cuts its first block short
    /// (`cut`). A frame whose first block is its last, held whole by the file, takes no call:
    /// the end of the file can come only inside a frame's block or between frames, and a later
    /// frame is read as a first frame from its own start (`StreamCalls`). Every frame, no size
    /// rule.
    calls: StreamCalls,
    /// The current frame's window (`ZstdState::Blocks`): the bytes the decoder keeps until the
    /// frame's last block (`FINISHED`, `window_size`).
    window: usize,
    /// The current frame's last block, and its Content_Checksum, are decoded
    /// (`ZstdState::Blocks`).
    last: bool,
    /// The content of a block of the current frame over its largest block that the frame holds
    /// within the bytes that libzstd may read in one pass, 0 where none (`BlockLimit::over`):
    /// from the frame's first block that is not its last on (`ZstdState::Finishing`,
    /// `take_block`), or from the end of the file in its first block (`cut`).
    over: usize,
}

/// The bytes of the frame header at the start of `unit`, as far as its first bytes tell: the
/// magic number (4 bytes; a skippable frame's 4-byte length after it), then the
/// Frame_Header_Descriptor, the Window_Descriptor (without Single_Segment_Flag), the
/// Dictionary_ID and the Frame_Content_Size, as ruzstd reads them. libzstd looks at the magic
/// number only once it holds 5 bytes, so that a wrong one, which ruzstd refuses from its 4
/// bytes, is a unit of 5 bytes, and so are fewer than 4: a file that ends with 4 bytes or fewer
/// of a frame header, whatever they are, ends the data there (`ZstdFrames::step`), as makeblastdb
/// 2.17.0 does (probe of 2026-12-23, line RL4, item zstd-cut-first-frame: files of 2 and 4 bytes
/// that are no magic number, and the 4 bytes of zstd's, "No sequences added", exit status 1; 5
/// bytes that are no magic number, "Unknown frame descriptor", exit status 6).
///
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:442-462 (fewer than 5
/// bytes ask for more, then the magic number), 1968-2000 (the streaming decoder's header)
///
/// ruzstd 0.9.1 reference: src/decoding/frame.rs:6-85 (`read_frame_header`), 213-240
/// (`frame_content_size_bytes`, `dictionary_id_bytes`); RFC 8878 3.1.1.1 and 3.1.2.
/// (ruzstd's notice and the MIT License: THIRD_PARTY_NOTICES, section 8 (ruzstd).)
fn frame_header_len(unit: &[u8]) -> usize {
    let Some(magic) = unit.first_chunk::<4>() else {
        return 5;
    };
    let magic = u32::from_le_bytes(*magic);
    if (0x184D_2A50..=0x184D_2A5F).contains(&magic) {
        return 8;
    }
    let (true, Some(&descriptor)) = (magic == ZSTD_MAGIC, unit.get(4)) else {
        return 5;
    };
    let window = usize::from(descriptor & 0x20 == 0);
    let dictionary_id = [0, 1, 2, 4][usize::from(descriptor & 0x3)];
    5 + window + dictionary_id + content_size_bytes(descriptor)
}

/// The bytes of the Frame_Content_Size field, the frame header's last, that the
/// Frame_Header_Descriptor `descriptor` gives: 1, 2, 4 or 8 by its two high bits, where 0 gives
/// 1 byte with the Single_Segment_Flag and no field without it.
///
/// ruzstd 0.9.1 reference: src/decoding/frame.rs:213-227 (`frame_content_size_bytes`); RFC 8878
/// 3.1.1.1.1 and 3.1.1.1.4.
fn content_size_bytes(descriptor: u8) -> usize {
    match descriptor >> 6 {
        0 => usize::from(descriptor & 0x20 != 0),
        1 => 2,
        2 => 4,
        _ => 8,
    }
}

/// The magic number of a zstd frame, its first 4 bytes read little-endian (RFC 8878 3.1.1).
const ZSTD_MAGIC: u32 = 0xFD2F_B528;

/// The Reserved bit of the Frame_Header_Descriptor (RFC 8878 3.1.1.1.1.4).
const ZSTD_RESERVED_BIT: u8 = 0x08;

/// The bits of the Frame_Header_Descriptor that give the header a `Frame_Content_Size` field
/// where one of them is set: the Frame_Content_Size_Flag (bits 7-6) and the Single_Segment_Flag
/// (bit 5), where `content_size_bytes` is not 0 (RFC 8878 3.1.1.1.1.1 and 3.1.1.1.1.2).
const ZSTD_CONTENT_SIZE_FIELD: u8 = 0xE0;

/// LOSAT: the refusal of the frame whose header starts `header` where that header is whole and
/// its Frame_Header_Descriptor has the Reserved bit set. ruzstd ignores the bit. libzstd refuses
/// such a frame once it holds the whole header, before it reads the window, the dictionary or the
/// content size: makeblastdb 2.17.0 stops with "Unsupported frame parameter" (exit status 6)
/// whatever window the frame declares (probe of 2026-12-22, line RL4, item
/// zstd-single-pass-window: window logs 20 and 28), and the zstd CLI refuses it too. Every frame
/// passes here before ruzstd reads its header, the first or a later one (`ZstdFrames::step`); a
/// skippable frame has no Frame_Header_Descriptor, and a header that the end of the file cuts
/// short ends the data before it, the bit not looked at (`ZstdFrames::step`).
///
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:450-462 (the magic number:
/// a skippable frame, any other refused), 466-467 (the whole header first), 480-481 (the Reserved
/// bit, before the window log at 483-489), :1979 (the streaming decoder's header)
///
/// The bit is tested first, so that a frame without it pays that one test. The refusal is the
/// zero-sized `ReservedBit`: its `io::Error` is built out of line (the `#[cold]` `From`), only
/// where `ZstdFrames::step` returns it, and the step takes the frame header's read apart in one
/// `match`.
fn refuse_reserved_bit(header: &[u8]) -> Result<(), ReservedBit> {
    match header.get(4) {
        Some(&descriptor)
            if descriptor & ZSTD_RESERVED_BIT != 0
                && header
                    .first_chunk::<4>()
                    .is_some_and(|magic| u32::from_le_bytes(*magic) == ZSTD_MAGIC)
                && header.len() >= frame_header_len(header) =>
        {
            Err(ReservedBit)
        }
        _ => Ok(()),
    }
}

/// A frame header that `refuse_reserved_bit` refuses, in LOSAT's words as an `io::Error`.
struct ReservedBit;

impl From<ReservedBit> for io::Error {
    #[cold]
    fn from(_: ReservedBit) -> Self {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "a zstd frame's header has the Reserved bit set",
        )
    }
}

/// Largest Zstandard frame window size accepted by LOSAT (128 MiB, window log up to 27, matching
/// libzstd's default limit and `--long=27`).
const ZSTD_MAX_WINDOW_SIZE: u64 = 128 * 1024 * 1024;

/// ruzstd's largest Block_Size (`MAX_BLOCK_SIZE`, 128 KiB): a block header that declares more is
/// refused from its 3 bytes. libzstd's too (`ZSTD_BLOCKSIZE_MAX`), the most a block of any frame
/// holds; that of a frame whose window is smaller is its window (`block_max`).
const ZSTD_MAX_BLOCK_SIZE: usize = 128 * 1024;

/// The smallest window of a frame whose header has a Window_Descriptor: 1 KiB, window log 10
/// (RFC 8878 3.1.1.1.2: Window_Size >= 1 << 10; libzstd's `ZSTD_WINDOWLOG_ABSOLUTEMIN`), so the
/// least that such a frame's largest block (`block_max`) can be. A Single_Segment frame's window
/// is its content size, which may be smaller (`BlockMax`).
const ZSTD_MIN_WINDOW_SIZE: usize = 1 << 10;

/// The bytes of the block at the start of `unit`, as far as its first bytes tell: the 3-byte
/// Block_Header, the Block_Content (Block_Size bytes for a raw or compressed block, 1 for an
/// RLE block), then the frame's 4-byte Content_Checksum after its last block where the frame has
/// one. A header that ruzstd refuses from its 3 bytes, of the reserved type or with a Block_Size
/// over `ZSTD_MAX_BLOCK_SIZE`, is a unit of 3 bytes: it is refused as soon as it is whole, with
/// the error of a source that held the rest, without waiting for up to 2 MiB of input. An RLE
/// header over `ZSTD_MAX_BLOCK_SIZE` is a unit of 4 bytes, its byte with it: libzstd takes the
/// header of any RLE block, whose content is 1 byte, and refuses its size only once it holds
/// that byte, so that a file that ends right after the header ends the data before the block
/// (`ZstdFrames::cut`), and one that holds the byte is refused.
///
/// ruzstd 0.9.1 reference: src/decoding/block_decoder.rs:214-260 (`read_block_header`:
/// `content_size` = Block_Size for raw and compressed, 1 for RLE), 224-231 (the 3 bytes read,
/// then the reserved type and `block_content_size` refused), 283-290 (`block_content_size`:
/// `val` above `MAX_BLOCK_SIZE`), src/common/mod.rs:21 (`MAX_BLOCK_SIZE: u32 = 128 * 1024`),
/// src/decoding/frame_decoder.rs:347-358 (the checksum after the last block, in the same
/// `decode_blocks`); RFC 8878 3.1.1.2.
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:1195-1200 (a block
/// header: its content's size, 1 for RLE, against the frame's largest block), 1241-1250 (the
/// RLE block's size refused once decoded)
fn block_len(unit: &[u8], checksum: bool) -> usize {
    BlockLimit::OWN.unit_len(unit, checksum)
}

/// The bytes of the block whose 3-byte Block_Header is `header` (`block_len`), and whether it is
/// the frame's last block; `None` where ruzstd refuses the header from its 3 bytes (the reserved
/// type, a Block_Size over `ZSTD_MAX_BLOCK_SIZE`).
fn block_bytes(header: [u8; 3], checksum: bool) -> Option<(usize, bool)> {
    let (block_type, block_size, last) = block_header(header);
    if block_type == 3 || block_size > ZSTD_MAX_BLOCK_SIZE {
        return None;
    }
    let content = if block_type == 1 { 1 } else { block_size };
    Some((3 + content + if last && checksum { 4 } else { 0 }, last))
}

/// The bytes of the Block_Content of the block whose 3-byte Block_Header is `header`: its
/// Block_Size, 1 for an RLE block, whose content is its one byte (RFC 8878 3.1.1.2.2).
fn block_content(header: [u8; 3]) -> usize {
    let (block_type, block_size, _) = block_header(header);
    if block_type == 1 {
        1
    } else {
        block_size
    }
}

/// libzstd's largest block (`blockSizeMax`) of the frame whose Frame_Header_Descriptor and the
/// byte after it are `descriptor` (`ZstdFrames::descriptor`) and whose content size ruzstd read
/// as `content_size`: the frame's window, that of a Single_Segment frame its content size
/// (`window_size`), and at most `ZSTD_MAX_BLOCK_SIZE`.
///
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:505-515
fn block_max(descriptor: u16, content_size: u64) -> usize {
    window_size(descriptor, content_size).min(ZSTD_MAX_BLOCK_SIZE)
}

/// LOSAT: the largest block (`block_max`) of the current frame, from its header once
/// (`ZstdFrames::frame_limits`), its window read from the Window_Descriptor only for a block whose
/// content is over the least that the largest block can be (`floor`), so that a frame's header
/// and a block within that least take no read of the window. Every frame, no size rule: a
/// Single_Segment frame's least is its largest block itself, which may be under 1 KiB.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct BlockMax {
    /// The least that the frame's largest block can be, from its Frame_Header_Descriptor and its
    /// content size: the largest block itself for a Single_Segment frame, whose window is its
    /// content size; `ZSTD_MIN_WINDOW_SIZE` for another, whose window is at least that.
    floor: usize,
    /// The frame's Frame_Header_Descriptor and the byte after it (`ZstdFrames::descriptor`),
    /// whose Window_Descriptor gives the largest block of a frame that is not Single_Segment.
    descriptor: u16,
}

impl BlockMax {
    /// No frame's: the current frame's before a header is read.
    const NONE: Self = Self {
        floor: 0,
        descriptor: 0,
    };

    /// The largest block of the frame whose Frame_Header_Descriptor and the byte after it are
    /// `descriptor` and whose content size ruzstd read as `content_size`.
    #[inline(always)]
    fn new(descriptor: u16, content_size: u64) -> Self {
        let floor = if descriptor & 0x20 != 0 {
            block_max(descriptor, content_size)
        } else {
            ZSTD_MIN_WINDOW_SIZE
        };
        Self { floor, descriptor }
    }

    /// The largest block (`block_max`): that of a Single_Segment frame is `floor`, which
    /// `block_max` gives back as the window of that content size; that of another is read from
    /// its Window_Descriptor.
    #[inline(always)]
    fn get(self) -> usize {
        block_max(self.descriptor, self.floor as u64)
    }

    /// Whether the content of a block, `content` bytes (`block_content`), is larger than the
    /// largest block, which is read only where the content is over `floor`.
    #[inline(always)]
    fn exceeded_by(self, content: usize) -> bool {
        content > self.floor && content > self.get()
    }
}

/// LOSAT: libzstd's refusal of a block header of the current frame from its 3 bytes, before it
/// takes the block's content, as makeblastdb 2.17.0 stops on it ("Corrupted block detected",
/// exit status 6): a block whose content (its Block_Size, 1 byte for an RLE block) is larger than
/// the frame's largest block (`block_max`), where libzstd does not read the frame in one pass.
/// libzstd's streaming decoder checks every block header so, whole or cut short; the one pass
/// (`ZSTD_ONE_PASS_LIMIT`) checks none: it reads a frame whose header declares a
/// `Frame_Content_Size` of at most `ZSTD_ONE_PASS_LIMIT` and that ends within that many bytes of
/// its start and within the file. So a block over the largest is refused at its header where it
/// cannot end within those bytes; one that can makes the frame refused as soon as it cannot end
/// within them, at a later block header that reaches past them or at the end of the file inside
/// the frame (`ZstdFrames::cut`), and read where it does end within them. For a frame whose window
/// is smaller than its content `ZstdState::OnePass` has settled that before its first block, so
/// `room` is 0 there or the frame ends within it. Probes of 2026-12-25
/// (line RL4, item zstd-cut-first-frame, fix round 1; work/v021/zstd-block-limits-probe): a
/// compressed block of 1,027 bytes that decodes to 1,024 is refused (exit status 6) in a frame of
/// window log 10 without a content size, in a Single_Segment frame of content size 1,024 that
/// ends 16,385 bytes after its start or whose last byte is cut off, and read (exit status 0) in
/// such frames of 16,382 bytes or less, and of window log 10 and a content size of 1,129; a raw
/// block of 1,999 bytes cut 500 bytes in is refused in a frame of window log 10, with or without a
/// content size. A decoded size over the largest block is refused by ruzstd, before a raw or RLE
/// block's content and as it decodes a compressed block, and by `ZstdFrames::check_decoded`.
/// Every block of the file passes here once its 3 header bytes are there (`ZstdFrames::step`):
/// one compare of the block's unit with `room` where the frame may be read in one pass, the
/// content against the largest block where it may not. The frame's bytes for the one pass and its
/// largest block come from its header once (`ZstdFrames::frame_limits`), the largest block's
/// window read only for a block whose content is over the least it can be (`BlockMax`).
///
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:1194-1201 (a block
/// header's content against `blockSizeMax`), 2022-2038 (the one pass), 876-967
/// (`ZSTD_decompressFrame`, the one pass's decoding: no `blockSizeMax`), 1241-1250 (the decoded
/// size refused)
/// ruzstd 0.9.1 reference: src/decoding/block_decoder.rs:53-56 (the decoded size of a raw or RLE
/// block against the window and 128 KiB, before its content)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct BlockLimit {
    /// The bytes of the frame from the block's start that libzstd may still read in one pass: 0
    /// where the frame's header declares no `Frame_Content_Size` or a larger one than
    /// `ZSTD_ONE_PASS_LIMIT`, or where the file ends inside the frame.
    room: u64,
    /// The content of a block before this one, over the largest block, that the frame holds
    /// within `room` (`ZstdFrames::over`); 0 where none.
    over: usize,
    /// The frame's largest block (`ZstdFrames::max`).
    max: BlockMax,
}

impl BlockLimit {
    /// No refusal: LOSAT's own blocks (`FINISHED`, the block of `ZstdFrames::cut`), whose header
    /// is checked where the file gives it.
    const OWN: Self = Self {
        room: u64::MAX,
        over: 0,
        max: BlockMax::NONE,
    };

    /// Whether the block whose 3-byte header is `header` and whose unit is `len` bytes
    /// (`block_bytes`) is refused from its header.
    #[inline(always)]
    fn refuses(self, header: [u8; 3], len: usize) -> bool {
        len as u64 > self.room && (self.over > 0 || self.max.exceeded_by(block_content(header)))
    }

    /// The unit of the block at the start of `unit` (`block_len`, which is this of `OWN`), where
    /// its header is whole and not refused here; 3 bytes, its header, where it is refused here, so
    /// that it is refused as soon as the header is there (`ZstdFrames::step`, `refused_block`).
    /// The header is read once (`block_bytes`): the unit of a block not refused is the length
    /// that gave the refusal its compare.
    #[inline(always)]
    fn unit_len(self, unit: &[u8], checksum: bool) -> usize {
        let Some(&header) = unit.first_chunk::<3>() else {
            return 3;
        };
        match block_bytes(header, checksum) {
            Some((len, _)) if !self.refuses(header, len) => len,
            Some(_) => 3,
            None => 3 + usize::from(block_header(header).0 == 1),
        }
    }

    /// The refusal of the block whose unit `unit_len` made its 3-byte header `bytes`, before
    /// ruzstd reads it; `None` for any other unit (one of more bytes is never refused here).
    #[inline(always)]
    fn refused_block(self, bytes: &[u8], checksum: bool) -> Option<io::Error> {
        let header = *bytes.first_chunk::<3>().filter(|_| bytes.len() == 3)?;
        let (len, _) = block_bytes(header, checksum)?;
        self.refuses(header, len).then(|| self.refusal(header))
    }

    /// LOSAT's words for the refusal of the block whose 3-byte header is `header`: the content
    /// of that block where it is over the largest block, else that of the block before it
    /// (`over`).
    #[cold]
    fn refusal(self, header: [u8; 3]) -> io::Error {
        let content = block_content(header);
        let max = self.max.get();
        block_too_large(if content > max { content } else { self.over }, max)
    }
}

/// LOSAT: the most bytes of a frame, and of its content, that makeblastdb reads in one pass
/// (16 KiB, `NCBI_CHUNK`). makeblastdb's `CZstdStreamDecompressor` gives each call of libzstd's
/// `ZSTD_decompressStream` 16 KiB of the file and room for 16 KiB of output
/// (`kCompressionDefaultBufSize`). Where the call starts at a frame whose header declares a
/// `Frame_Content_Size` of at most the room left, and the frame ends within the input, libzstd
/// decodes the frame at once, without the checks that it makes on every other frame: of its
/// window against the limit of 128 MiB (`ZSTD_MAX_WINDOW_SIZE`) and of its blocks against the
/// window (`block_max`). makeblastdb's first call starts at the start of the file, so a first
/// frame that ends within the file's first 16 KiB and declares at most 16 KiB of content is read
/// whatever window it declares, up to the largest libzstd knows (window log 31), and however far
/// a block or a match offset goes over that window; any other frame of a window over 128 MiB or
/// with a block over its window is refused (`ZstdState::OnePass`), unless only the block's
/// decoded size is over it and the file ends before its content is whole (an RLE block's one byte,
/// a compressed block; `ZstdFrames::cut`).
///
/// NCBI reference (598d8ae6): c++/include/util/compress/compress.hpp:110-111
/// NCBI reference (598d8ae6): c++/include/util/compress/zstd.hpp:693-697
/// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:482-500 (no window limit
/// set: libzstd's default, 128 MiB), 937-941 (the call with the buffers)
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:2022-2038 (the one-pass
/// decoding), 480-486 (the Reserved bit and window log 31, refused before it), 702-765 (the
/// frame's bytes: its header, each block's 3-byte header with its content, 1 byte for an RLE
/// block, the reserved type refused, then the Content_Checksum).
const ZSTD_ONE_PASS_LIMIT: usize = NCBI_CHUNK as usize;

/// LOSAT: whether the frame whose whole header starts `header` is one that libzstd may read in one
/// pass and refuse otherwise (`ZSTD_ONE_PASS_LIMIT`), so that `ZstdState::OnePass` looks for its
/// end first: a header with a Window_Descriptor (a Single_Segment frame's window is its content
/// size), a window log of at most 31 (an exponent of at most 21; libzstd refuses a larger one
/// first), and a Frame_Content_Size field, the header's last, that gives at most
/// `ZSTD_ONE_PASS_LIMIT` bytes, where the window is over `ZSTD_MAX_WINDOW_SIZE` or smaller than
/// that content. A window that holds the whole content holds each decoded block and each match
/// offset, so ruzstd reads such a frame alike in one pass or not; a compressed block whose own
/// bytes are over the window is `BlockLimit`'s. A header with the Reserved bit set does not come
/// here (`refuse_reserved_bit`).
fn reads_in_one_pass(header: &[u8]) -> bool {
    let Some(&[frame, window]) = header.get(4..).and_then(<[u8]>::first_chunk::<2>) else {
        return false;
    };
    let width = content_size_bytes(frame);
    if frame & 0x20 != 0 || width == 0 || window >> 3 > 21 {
        return false;
    }
    let end = frame_header_len(header);
    let Some(field) = header.get(end - width..end) else {
        return false;
    };
    let size = field
        .iter()
        .rev()
        .fold(0u64, |size, &byte| (size << 8) | u64::from(byte))
        .saturating_add(if width == 2 { 256 } else { 0 });
    let window = window_size(u16::from_le_bytes([frame, window]), size) as u64;
    size <= ZSTD_ONE_PASS_LIMIT as u64 && (window > ZSTD_MAX_WINDOW_SIZE || window < size)
}

/// LOSAT: the walk of `ZstdState::OnePass` over the frame at the start of `frame`, on from where
/// it stands: the frame's bytes up to `end`, from its start, and up to its end once `last`
/// (`ZstdState::OnePass`). Each block header in `frame` from `end` on adds its block's bytes as
/// `block_bytes` gives them, the frame's Content_Checksum after its last block where the frame
/// has one, until the last block or the end of `frame`; `None` where a block header is one that
/// ruzstd refuses from its 3 bytes. libzstd also refuses the reserved type there, and a raw or
/// compressed block over `ZSTD_MAX_BLOCK_SIZE` does not end within `ZSTD_ONE_PASS_LIMIT` bytes;
/// an RLE block of more than `ZSTD_MAX_BLOCK_SIZE` bytes, which libzstd counts as 1 byte, gives
/// more than the frame's content may hold, which libzstd then refuses as it decodes the frame.
fn walk_frame(frame: &[u8], mut end: usize, mut last: bool) -> Option<(usize, bool)> {
    let checksum = frame.get(4)? & 0x04 != 0;
    while !last {
        let Some(header) = frame.get(end..).and_then(<[u8]>::first_chunk::<3>) else {
            break;
        };
        let (len, block_last) = block_bytes(*header, checksum)?;
        end += len;
        last = block_last;
    }
    Some((end, last))
}

/// LOSAT: the size of each read of makeblastdb's `CCompressionStreambuf` on the file, and of the
/// buffer into which its decoder writes (`kCompressionDefaultBufSize`, 16 KiB): `NcbiReads`.
///
/// NCBI reference (598d8ae6): c++/include/util/compress/compress.hpp:110-111
pub(crate) const NCBI_CHUNK: u64 = 16 * 1024;

/// LOSAT: the shape of makeblastdb's reads of a compressed `-in` file, the one owner of it for
/// every format whose decoder LOSAT drives as makeblastdb's stream does (zstd's `StreamCalls`,
/// `Bzip2Streams`). A read takes the next 16 KiB (`NCBI_CHUNK`), at the offsets k * 16 KiB from the
/// start of the stream or frame (the first starts the file; each later one is read as a first one
/// from its own start), and each call of the decoder gets what is left of them; the next read is
/// made only once the decoder has taken all of the last one, and the end of the file ends the data
/// without a call of the decoder (`Finish` of `CBZip2Decompressor` and of `CZstdDecompressor`). The
/// first call that gives output has 16 KiB of room, every later one 1 byte less, which the stream
/// keeps for its put-back.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441, 566-605
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct NcbiReads {
    /// The bytes that the decoder has taken, from the start of the stream or frame.
    pos: u64,
    /// A call has given output: each later call has 1 byte less room.
    given: bool,
}

impl NcbiReads {
    /// The room for output of the next call.
    fn room(self) -> u64 {
        NCBI_CHUNK - u64::from(self.given)
    }

    /// The bytes from `pos` to the end of the read that holds it: the rest of the read
    /// under way, or a whole read where the decoder has taken all of the last one.
    fn read_rest(self) -> u64 {
        NCBI_CHUNK - self.pos % NCBI_CHUNK
    }

    /// The decoder has taken part of a read, not all of it: the next call gets the rest of it.
    fn inside_read(self) -> bool {
        !self.pos.is_multiple_of(NCBI_CHUNK)
    }

    /// A call took `len` bytes of the file and gave `out` bytes.
    fn call(&mut self, len: u64, out: u64) {
        self.pos += len;
        self.given |= out > 0;
    }
}

/// LOSAT: makeblastdb's calls of libzstd on a zstd file, as far as they decide how many of the
/// decoded bytes libzstd has given out when the file ends: the one owner of that count for every
/// unit and every place the file may end in (`ZstdState::Cut`). makeblastdb ends the data at the
/// end of the file (`CZstdDecompressor::Finish` returns `eStatus_EndOfData` without a call of
/// libzstd), so a file cut short gives what libzstd gave out before; libzstd keeps back
/// (`pending`) what it decoded and had no room for, until a later call that is given input.
///
/// The reads and the rooms are those of `NcbiReads`, from the frame's start. makeblastdb
/// reads the file's first frame only, from the start of the file; LOSAT reads every later frame
/// (`PD-LOSAT-NCBI-DEFECTS`, exception 7) as a first frame from its own start, as it reads a frame
/// in one pass (`ZSTD_ONE_PASS_LIMIT`).
///
/// libzstd takes each unit of the frame whole before it decodes it (the frame header, a block's
/// 3-byte header, a compressed block, an RLE block's byte, the Content_Checksum: `whole`), except
/// a raw block's content, which it decodes as far as the input given reaches (`stream`); a call
/// that has pending output takes no input before it has given that out, and one that had no room
/// for all of a unit's output ends there. So bytes stay back at the end of the file only where the
/// file ends at the end of a unit with output, or in a raw block's content, and the call that took
/// the file's last byte had no room for all of it; a unit cut short after its first byte makes the
/// stream call libzstd until all is given out.
///
/// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441, 566-605
/// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:937-967, 1000-1016
/// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:1120-1126 (a raw block's
/// content as far as the input reaches; every other unit whole), 2106-2172 (the output kept in the
/// stream's buffer and given out first, no input taken before)
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct StreamCalls {
    /// The bytes of the frame that libzstd has taken, from its start, and whether a call has
    /// given output.
    reads: NcbiReads,
    /// The decoded bytes that libzstd holds and has not given out.
    pending: u64,
    /// The room for output left to the call under way; `None` between calls.
    room: Option<u64>,
}

impl StreamCalls {
    /// The call that takes the next byte of the file: a call of the stream given input, after
    /// as many calls as give out what libzstd holds.
    fn open(&mut self) {
        loop {
            let room = self.room.get_or_insert(self.reads.room());
            let out = self.pending.min(*room);
            *room -= out;
            self.pending -= out;
            self.reads.call(0, out);
            if self.pending == 0 {
                return;
            }
            self.room = None;
        }
    }

    /// `out` bytes decoded by the call under way, from the bytes it has taken: what has no room
    /// is held back, and the call ends there or at the end of the 16 KiB it was given.
    fn give(&mut self, out: u64) {
        let mut room = self.room.unwrap_or_default();
        let given = out.min(room);
        room -= given;
        self.pending = out - given;
        self.reads.call(0, given);
        self.room = (self.pending == 0 && self.reads.inside_read()).then_some(room);
    }

    /// A unit of `len` bytes that libzstd takes whole before it decodes `out` bytes from it. A
    /// unit that spans the end of a read is taken by the call of each read; the last one decodes
    /// it, with the room of a new call.
    fn whole(&mut self, len: u64, out: u64) {
        self.open();
        if len > self.reads.read_rest() {
            self.room = None;
            self.open();
        }
        self.reads.call(len, 0);
        self.give(out);
    }

    /// `len` bytes of a raw block's content, each call decoding them as far as its read reaches.
    fn stream(&mut self, mut len: u64) {
        while len > 0 {
            self.open();
            let count = len.min(self.reads.read_rest());
            self.reads.call(count, 0);
            len -= count;
            self.give(count);
        }
    }

    /// The units `(len, out, raw)` of one piece of the frame, in the file's order, of which the
    /// first `present` bytes are in the file: each whole unit as `whole` takes it (`stream` for a
    /// raw block's content), then, where the file ends inside a unit taken whole, the call that
    /// takes its first byte.
    fn take(&mut self, units: &[(usize, u64, bool)], mut present: usize) {
        for &(len, out, raw) in units {
            if len == 0 {
                continue;
            }
            if present == 0 {
                return;
            }
            let count = len.min(present);
            present -= count;
            if raw {
                self.stream(count as u64);
            } else if count == len {
                self.whole(len as u64, out);
            } else {
                self.open();
            }
        }
    }
}

/// LOSAT: an empty last raw block, then a Content_Checksum of 0 where the frame has one, which
/// ruzstd decodes after the first block of a frame where that is not the frame's last
/// (`ZstdState::Finishing`). ruzstd then counts the frame as finished: its `can_collect` gives all
/// the bytes it holds, and `read` gives as many as it is asked for, so that each block's decoded
/// size is the growth of `can_collect` (`StreamCalls` needs it; a frame that is not finished
/// hides the size while the frame's bytes fit in its window). ruzstd decodes the frame's real
/// blocks after it as before, and the real last block, then the real checksum, end the frame
/// again; LOSAT keeps the window's bytes in the decoder itself (`ZstdFrames::window`), as ruzstd
/// does for a frame that is not finished.
///
/// ruzstd 0.9.1 reference: src/decoding/frame_decoder.rs:309-371 (`decode_blocks`: the last
/// block sets `frame_finished`, then reads the checksum; nothing there reads `frame_finished`),
/// 284-295 (`is_finished`), 405-425 (`can_collect`), 613-626 (`read`)
const FINISHED: [u8; 7] = [0x01, 0, 0, 0, 0, 0, 0];

/// ruzstd's window of the frame whose header's Frame_Header_Descriptor and the byte after it are
/// `descriptor` (`ZstdFrames::descriptor`; the header taken by `reset`) and whose content size
/// ruzstd read as `content_size`: that size for a Single_Segment frame, else what its
/// Window_Descriptor gives (RFC 8878 3.1.1.1.2). ruzstd refuses one over `ZSTD_MAX_WINDOW_SIZE`
/// in `reset`.
///
/// ruzstd 0.9.1 reference: src/decoding/frame.rs:116-139 (`FrameHeader::window_size`),
/// src/decoding/frame_decoder.rs:121-133 (the window of `reset`)
fn window_size(descriptor: u16, content_size: u64) -> usize {
    let [frame, window] = descriptor.to_le_bytes();
    let size = if frame & 0x20 != 0 {
        content_size
    } else {
        let base = 1u64 << (10 + (window >> 3));
        base + base / 8 * u64::from(window & 0x7)
    };
    usize::try_from(size).unwrap_or(usize::MAX)
}

/// The type (0 raw, 1 RLE, 2 compressed), the Block_Size and the Last_Block flag of the block
/// whose 3-byte Block_Header is `header` (RFC 8878 3.1.1.2.1).
fn block_header(header: [u8; 3]) -> (u32, usize, bool) {
    let header = u32::from(header[0]) | (u32::from(header[1]) << 8) | (u32::from(header[2]) << 16);
    ((header >> 1) & 3, (header >> 3) as usize, header & 1 == 1)
}

impl ZstdFrames {
    fn new() -> Self {
        let mut decoder = ruzstd::decoding::FrameDecoder::new();
        decoder.set_max_window_size(ZSTD_MAX_WINDOW_SIZE);
        Self {
            decoder,
            state: ZstdState::Between,
            unit: Vec::new(),
            checksum: false,
            descriptor: 0,
            pass: 0,
            max: BlockMax::NONE,
            produced: 0,
            reserved: false,
            calls: StreamCalls::default(),
            window: 0,
            last: false,
            over: 0,
        }
    }

    /// `BlockLimit` for the next block of the current frame, which starts `start` bytes after
    /// the frame's start, after blocks of which one over the largest gives `over`: from the
    /// frame's `pass` and `max`, which its header gave once (`frame_limits`).
    #[inline(always)]
    fn limit(&self, start: u64, over: usize) -> BlockLimit {
        BlockLimit {
            room: self.pass.saturating_sub(start),
            over,
            max: self.max,
        }
    }

    /// `pass` and `max` of the frame whose header the decoder has just read, whose
    /// Frame_Header_Descriptor and the byte after it are `descriptor` (`ZstdFrames::descriptor`),
    /// from its content size as ruzstd read it: once a frame, where its header is read. The
    /// content size is read only where the header has the field (`ZSTD_CONTENT_SIZE_FIELD`): a
    /// frame without one is not read in one pass and is not Single_Segment, and ruzstd's
    /// `content_size` is 0 for it.
    #[inline(always)]
    fn frame_limits(&mut self, descriptor: u16) {
        (self.pass, self.max) = if descriptor & u16::from(ZSTD_CONTENT_SIZE_FIELD) != 0 {
            let content_size = self.decoder.content_size();
            let pass = if content_size <= ZSTD_ONE_PASS_LIMIT as u64 {
                ZSTD_ONE_PASS_LIMIT as u64
            } else {
                0
            };
            (pass, BlockMax::new(descriptor, content_size))
        } else {
            (0, BlockMax::new(descriptor, 0))
        };
    }

    /// LOSAT: the checks of a frame's end that the zstd CLI makes (RFC 8878 3.1.1: the
    /// `Content_Checksum` is the low 4 bytes of XXH64 of the decoded data, and
    /// 3.1.1.1.4: `Frame_Content_Size` is the size of the decoded data). `zstd -d` refuses a
    /// mismatch ("Restored data doesn't match checksum", "Data corruption detected"); without
    /// the checks a damaged frame would be read as other letters, without a message. The size
    /// is compared wherever the header has the field (`ZstdFrames::descriptor`), also where it gives
    /// 0, as libzstd compares it: makeblastdb 2.17.0 refuses a frame whose size field gives 0
    /// and that holds a record ("Corrupted block detected", exit status 6; probe of 2026-12-22,
    /// line RL4, item zstd-frame-refusals), which LOSAT read before (its checksum, where it has
    /// one, covers the data it holds). One compare at each frame's end.
    ///
    /// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:479, 500-509 (the
    /// size is unknown only where the header has no field), 941-944 (a frame read in one pass)
    /// and 1262-1266 (the streaming decoder): a known size is compared at the frame's end
    ///
    /// Inlined into both ends of a frame (`ZstdState::OneBlock`, `ZstdState::Blocks`): out of line,
    /// its call cost each frame (measured).
    #[inline(always)]
    fn check_frame(&self) -> io::Result<()> {
        if let Some(stored) = self.decoder.get_checksum_from_data() {
            if self.decoder.get_calculated_checksum() != Some(stored) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "a zstd frame's checksum does not match its data",
                ));
            }
        }
        let declared = self.decoder.content_size();
        // The size is compared where the header has the field, one test of the descriptor per
        // frame: ruzstd's 0 is also a header without it, which gives no size to compare.
        if self.descriptor & u16::from(ZSTD_CONTENT_SIZE_FIELD) != 0 && declared != self.produced {
            return Err(size_mismatch(self.produced, declared));
        }
        Ok(())
    }

    /// libzstd's refusal of a block that decodes to more bytes (`decoded`) than its frame's largest
    /// block (`BlockLimit` checks its header). ruzstd makes it too, but does not count the
    /// literals after a compressed block's last sequence. In a frame that libzstd reads in one
    /// pass it refuses only what the content size refuses too (`check_frame`).
    ///
    /// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:1250
    /// ruzstd 0.9.1 reference: src/decoding/sequence_execution.rs:40-54,
    /// src/decoding/block_decoder.rs:205 (the literals pushed, not counted)
    #[inline(always)]
    fn check_decoded(&self, decoded: usize) -> io::Result<()> {
        if self.max.exceeded_by(decoded) {
            return Err(decoded_too_large(decoded, self.max.get()));
        }
        Ok(())
    }

    /// Where the next unit is whole, or `None` where the piece of input ends first, all of it
    /// taken into `unit`: the caller waits for more input, or, at the end of the file, ends inside
    /// the unit (`step`). Where nothing of the unit is gathered yet and the piece of input holds
    /// all of it, it is there (`Whole::Input`, its length from `taken`); else the input is moved
    /// into `unit` until that holds the whole unit (`Whole::Gathered`). `len` reads the unit's
    /// length from its first bytes.
    fn gather(
        &mut self,
        input: &[u8],
        taken: &mut usize,
        len: impl Fn(&[u8]) -> usize,
    ) -> Option<Whole> {
        if self.unit.is_empty() {
            let rest = &input[*taken..];
            let want = len(rest);
            if rest.len() >= want {
                return Some(Whole::Input(want));
            }
        }
        loop {
            let want = len(&self.unit);
            if self.unit.len() >= want {
                return Some(Whole::Gathered(want));
            }
            let count = (want - self.unit.len()).min(input.len() - *taken);
            if count == 0 {
                return None;
            }
            self.unit.extend_from_slice(&input[*taken..*taken + count]);
            *taken += count;
        }
    }

    /// The one call of ruzstd (`decode`) on the next unit, on the slice where `gather` found it
    /// whole; the bytes ruzstd read are then taken from there. What ruzstd made of the unit, the
    /// bytes it read of it and, where the unit was gathered in `unit`, which then drops them, its
    /// first 3 bytes (a block's header; `block_head`); `None` where the piece of input ends before
    /// the unit is whole (`gather`).
    fn decode_unit<T>(
        &mut self,
        input: &[u8],
        taken: &mut usize,
        len: impl Fn(&[u8]) -> usize,
        decode: impl FnOnce(&mut ruzstd::decoding::FrameDecoder, &mut &[u8]) -> T,
    ) -> Option<(T, usize, Option<[u8; 3]>)> {
        let whole = self.gather(input, taken, len)?;
        let bytes: &[u8] = match whole {
            Whole::Input(unit_len) => &input[*taken..*taken + unit_len],
            Whole::Gathered(unit_len) => &self.unit[..unit_len],
        };
        let mut rest = bytes;
        let result = decode(&mut self.decoder, &mut rest);
        let used = bytes.len() - rest.len();
        let gathered = match whole {
            Whole::Input(_) => {
                *taken += used;
                None
            }
            Whole::Gathered(_) => {
                let head = self.unit.first_chunk::<3>().copied();
                self.unit.drain(..used);
                head
            }
        };
        Some((result, used, gathered))
    }

    /// The bytes the decoder holds, but the last `held`, into `out` as far as it reaches.
    fn give_out(&mut self, out: &mut [u8], held: usize) -> io::Result<usize> {
        let ready = self
            .decoder
            .can_collect()
            .saturating_sub(held)
            .min(out.len());
        if ready == 0 {
            return Ok(0);
        }
        let count = self.decoder.read(&mut out[..ready])?;
        self.produced += count as u64;
        Ok(count)
    }

    /// The bytes the decoder holds of a frame whose first block was its last, which finished it
    /// (`ZstdState::OneBlock`), into `out` as far as it reaches. ruzstd's `read` gives all the
    /// bytes of a finished frame as far as `out` reaches, and none once they are given out
    /// (`out` is never empty, `Inflater::step`), so such a frame needs no call of
    /// `can_collect`: its 3 calls a frame cost some 25 instructions each (measured).
    ///
    /// ruzstd 0.9.1 reference: src/decoding/frame_decoder.rs:615-627 (`read`: a finished frame
    /// is read with `read_all`), src/decoding/decode_buffer.rs:241-251 (`read_all`: the smaller
    /// of the bytes held and the target's length).
    fn give_finished(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let count = self.decoder.read(out)?;
        self.produced += count as u64;
        Ok(count)
    }

    /// The first block of the current frame, whose 3-byte header is `header` and which took
    /// `used` bytes, is decoded and is not the frame's last (`ZstdState::Frame`): `calls` takes
    /// the frame from its start, its header first (`frame_start`), then, once ruzstd has decoded
    /// `FINISHED` and so tells the block's decoded size, that block (`ZstdState::Finishing`).
    /// Every frame of more than one block, no size rule.
    fn more_blocks(&mut self, header: [u8; 3], used: usize) {
        // The header of a frame read in one pass (`ZstdState::OnePass`) is 1 byte shorter here
        // than in the file, which decides nothing: the file holds that frame whole, and the frame
        // ends within `pass`.
        self.frame_start(self.decoder.bytes_read_from_source() - used as u64);
        self.window = window_size(self.descriptor, self.decoder.content_size());
        self.last = false;
        let finished = &FINISHED[..if self.checksum { 7 } else { 3 }];
        self.unit.splice(..0, finished.iter().copied());
        self.state = ZstdState::Finishing { header, used };
    }

    /// `calls` at the start of the current frame, then on its header of `header_len` bytes,
    /// which libzstd takes whole: at the start of a frame no call is under way and libzstd holds
    /// nothing (`StreamCalls`, a later frame read as a first one).
    fn frame_start(&mut self, header_len: u64) {
        self.calls = StreamCalls::default();
        self.over = 0;
        let header_len = usize::try_from(header_len).unwrap_or(usize::MAX);
        self.calls.take(&[(header_len, 0, false)], header_len);
    }

    /// makeblastdb's calls of libzstd on the block whose 3-byte header is `header`, of which the
    /// file holds `present` bytes from its header on, its checksum included, and from which the
    /// decoder has decoded `decoded` bytes (`StreamCalls::take`): its header, its content (raw
    /// content as far as it is there), then the frame's Content_Checksum after its last block.
    /// Whether the block is the frame's last and its content is there whole, its Content_Checksum
    /// aside. A block over the frame's largest is kept in `over`: the header let it through as
    /// one that libzstd may read in one pass (`BlockLimit`).
    fn take_block(&mut self, header: [u8; 3], present: usize, decoded: u64) -> bool {
        let (block_type, block_size, last) = block_header(header);
        let content = if block_type == 1 { 1 } else { block_size };
        if self.max.exceeded_by(content) {
            self.over = content;
        }
        let checksum = if last && self.checksum { 4 } else { 0 };
        self.calls.take(
            &[
                (3, 0, false),
                (content, decoded, block_type == 0),
                (checksum, 0, false),
            ],
            present,
        );
        self.last = last && present >= 3 + content + checksum;
        last && present >= 3 + content
    }

    /// The end of the file inside the current frame, `unit` holding the bytes of its next block
    /// there are (none, where the file ends after a block), in the state `state` (`Frame` or
    /// `Blocks`). The decoder decodes what libzstd decodes of them: a raw block's content as far
    /// as it is there (as a last raw block of those bytes), and a last block whose
    /// Content_Checksum is cut short (with a checksum of 0, not compared), in
    /// `ZstdState::CutBlock`; nothing of a block header or of a compressed or RLE block cut short.
    /// Then the bytes it holds are given out but those libzstd kept back (`StreamCalls`, which
    /// takes the frame from its start where the file ends in its first block; `end_cut`).
    ///
    /// LOSAT: what libzstd refuses before the end of the file is refused here too, so that a file
    /// cut short is refused where makeblastdb 2.17.0 stops on it (exit status 6): a content size
    /// that the bytes decoded do not match where libzstd compares them (`end_cut`), and a block
    /// over the frame's largest (`BlockLimit`), the cut one or one before it, as libzstd reads no
    /// frame in one pass that the file cuts short. Each block header was checked as soon as it was
    /// there, as one that may be read in one pass; here the end of the file leaves no byte of the
    /// frame to that pass (`BlockLimit::room` 0), the same check.
    fn cut(&mut self, state: ZstdState) -> io::Result<()> {
        let unit = std::mem::take(&mut self.unit);
        if state == ZstdState::Frame {
            // ruzstd has read the frame's header and nothing after it.
            self.frame_start(self.decoder.bytes_read_from_source());
        }
        let limit = BlockLimit {
            room: 0,
            ..self.limit(0, self.over)
        };
        // A cut block header, or none, checked as an empty block: refused after a block over the
        // largest only.
        let header = unit.first_chunk::<3>().copied();
        let checked = header.unwrap_or([0; 3]);
        if limit.refuses(checked, 3) {
            return Err(limit.refusal(checked));
        }
        let Some(header) = header else {
            self.calls.take(&[(3, 0, false)], unit.len());
            return self.end_cut(false);
        };
        let (block_type, _, _) = block_header(header);
        let content = block_content(header);
        let mut block = Vec::new();
        if unit.len() >= 3 + content {
            block.extend_from_slice(&unit);
            block.resize(block_len(&unit, self.checksum), 0);
        } else if block_type == 0 {
            let count = u32::try_from(unit.len() - 3).unwrap_or(u32::MAX);
            block.extend_from_slice(&((count << 3) | 1).to_le_bytes()[..3]);
            block.extend_from_slice(&unit[3..]);
            block.resize(block_len(&block, self.checksum), 0);
        }
        if block.is_empty() {
            self.take_block(header, unit.len(), 0);
            return self.end_cut(false);
        }
        // The decoder holds no byte of a frame before its first block, and counts a frame as
        // finished after it where it has more (`ZstdState::Blocks`): what it holds, and gives
        // after the last block.
        let before = self.decoder.can_collect();
        self.unit = block;
        self.state = ZstdState::CutBlock {
            header,
            present: unit.len(),
            before,
        };
        Ok(())
    }

    /// The data ends, the bytes the decoder holds given out but those libzstd kept back
    /// (`StreamCalls::pending`), where the current frame's content size does not stop libzstd
    /// first. Where the frame's header has a `Frame_Content_Size`, libzstd compares it with the
    /// bytes decoded once the frame's last block is decoded (`last_whole`), before its
    /// Content_Checksum, and decodes into a buffer of the frame's window (at least 1 KiB), one
    /// block of it, 128 KiB and 64 bytes, or of the content size where that is smaller, a buffer
    /// that it then never starts to fill again from its start: so it refuses more bytes than that
    /// size as it decodes them. Probes of 2026-12-24 (line RL4, item zstd-cut-first-frame, review
    /// 1; makeblastdb 2.17.0, exit status 6): a content size of 300 and a whole last block of 211
    /// bytes whose checksum is cut short; a content size of 300 and 350 bytes before the cut. A
    /// content size of 140,000 in a frame of window log 10 (a buffer of 133,184 bytes) and 149,500
    /// bytes before the cut gives them all, as makeblastdb does.
    ///
    /// zstd 1.5.2 (makeblastdb's libzstd): lib/decompress/zstd_decompress.c:1261-1266 (the size
    /// compared after the last block), 1823-1833 (the buffer), 2065 (the window at least 1 KiB),
    /// 2157-2163 (the buffer filled again from its start only where it is smaller than the
    /// content size), 819-830 (a raw block over the room left refused)
    fn end_cut(&mut self, last_whole: bool) -> io::Result<()> {
        if self.descriptor & u16::from(ZSTD_CONTENT_SIZE_FIELD) != 0 {
            let declared = self.decoder.content_size();
            let decoded = self.produced + self.decoder.can_collect() as u64;
            let window =
                (window_size(self.descriptor, declared) as u64).max(ZSTD_MIN_WINDOW_SIZE as u64);
            let buffer = window
                .saturating_add(window.min(ZSTD_MAX_BLOCK_SIZE as u64))
                .saturating_add(ZSTD_MAX_BLOCK_SIZE as u64 + 64);
            if decoded != declared && (last_whole || decoded > declared && declared <= buffer) {
                return Err(size_mismatch(decoded, declared));
            }
        }
        self.state = ZstdState::Cut {
            lost: usize::try_from(self.calls.pending).unwrap_or(usize::MAX),
        };
        Ok(())
    }

    /// One `Inflater::step` of a `.zst` file: the frames, skippable frames and blocks up to the
    /// first output, the end of the file, or the end of `input` (all of it taken). The calls of
    /// ruzstd and their order are those of a reader on a source: `reset` at each frame (a
    /// skippable frame passed over), `decode_blocks` of one block at a time, after each the bytes
    /// it lets out (`read`; before the frame's last block as far as `can_collect` gives,
    /// `give_out`), and `check_frame` once the frame is finished and its bytes are given out.
    ///
    /// Each turn of the loop reads the state once. An arm returns, turns again (`continue`), breaks
    /// to the decoding of the current frame's first block (`first_block`, after the code of the
    /// next frame's header) or of a later block (`decode_later_block`, after that) with the bytes
    /// the decoder holds before it, or, where no frame is begun or a frame or a skippable frame has
    /// ended, goes on below the `match` to the next frame's header, without another turn; a frame's
    /// header read goes on to its first block, also without a turn. A frame whose first block is
    /// its last, held whole by the file, does there only what it did before the end of the file was
    /// read as makeblastdb reads it, its bytes given out from there (`give_finished`) and its end
    /// checked in the next step (`ZstdState::OneBlock`), and the model of libzstd's calls (`calls`)
    /// begins only after a first block that is not the last, or at the end of the file. Every frame
    /// and input, no size rule.
    fn step(&mut self, input: &[u8], at_end: bool, out: &mut [u8]) -> io::Result<Progress> {
        let mut taken = 0;
        'turn: loop {
            // The bytes the decoder holds before the later block it decodes next, where `calls`
            // takes that block (`take_block`). Each arm reads only the fields of the state that it
            // uses: a copy of the whole state at each turn of the loop cost each frame some 27
            // instructions (measured).
            let before = 'decode_later_block: {
                'first_block: {
                    match self.state {
                        ZstdState::Between => {}
                        ZstdState::Skip(left) => {
                            let count = (input.len() - taken)
                                .min(usize::try_from(left).unwrap_or(usize::MAX));
                            taken += count;
                            let left = left - count as u64;
                            if left > 0 {
                                // A skippable frame cut short gives nothing, as libzstd gives
                                // nothing of it (`StreamCalls`).
                                if at_end {
                                    return Ok(Progress::ended(taken));
                                }
                                self.state = ZstdState::Skip(left);
                                return Ok(Progress::more(taken));
                            }
                        }
                        ZstdState::OnePass { mut end, mut last } => {
                            // LOSAT: makeblastdb's one pass (`ZSTD_ONE_PASS_LIMIT`), on every frame
                            // from its own start. The frame is gathered as far as its header and
                            // block headers give its bytes (`walk_frame`), and no further: the
                            // bytes after it stay in the input, where the next frame, skippable or
                            // not, or the end of the file is read as after any frame
                            // (`ZstdFrames::unit`). A frame that ends within `ZSTD_ONE_PASS_LIMIT`
                            // bytes and within the file is read with its header made Single_Segment
                            // (the Window_Descriptor dropped; the Frame_Content_Size field,
                            // present, keeps its width), so that ruzstd's window, and the largest
                            // block, is the frame's content size. A frame that does not, or whose
                            // bytes ruzstd would refuse (`walk_frame`), is read below from its own
                            // header, as libzstd streams it: a window over 128 MiB is refused, and
                            // a block over the window at its header (`BlockLimit`, `pass` 0).
                            // makeblastdb reads only the first frame (`PD-LOSAT-NCBI-DEFECTS`,
                            // exception 7); LOSAT reads each later one by the same rule.
                            let whole = loop {
                                let Some(walked) = walk_frame(&self.unit, end, last) else {
                                    break false;
                                };
                                (end, last) = walked;
                                // The frame's end, or the next block header.
                                let want = if last { end } else { end + 3 };
                                if want > ZSTD_ONE_PASS_LIMIT {
                                    break false;
                                }
                                if self.unit.len() >= want {
                                    break true;
                                }
                                if self.gather(input, &mut taken, |_| want).is_none() {
                                    if at_end {
                                        // The end of the file.
                                        break false;
                                    }
                                    self.state = ZstdState::OnePass { end, last };
                                    return Ok(Progress::more(taken));
                                }
                            };
                            if whole {
                                self.unit[4] |= 0x20;
                                self.unit.remove(5);
                            }
                        }
                        // The frame's header is read in an earlier step, its first block not
                        // yet whole there.
                        ZstdState::Frame => break 'first_block,
                        ZstdState::OneBlock => {
                            let count = self.give_finished(out)?;
                            if count > 0 {
                                return Ok(Progress::written(taken, count));
                            }
                            self.check_frame()?;
                            // The frame's one block gave all its bytes.
                            self.check_decoded(self.produced as usize)?;
                        }
                        ZstdState::Blocks => {
                            // The frame's bytes but its window, all of them after its last block.
                            let count =
                                self.give_out(out, if self.last { 0 } else { self.window })?;
                            if count > 0 {
                                return Ok(Progress::written(taken, count));
                            }
                            if !self.last {
                                break 'decode_later_block self.decoder.can_collect();
                            }
                            self.check_frame()?;
                        }
                        ZstdState::Finishing { .. } => break 'decode_later_block 0,
                        ZstdState::CutBlock { before, .. } => break 'decode_later_block before,
                        ZstdState::Cut { lost } => {
                            let count = self.give_out(out, lost)?;
                            return Ok(if count > 0 {
                                Progress::written(taken, count)
                            } else {
                                Progress::ended(taken)
                            });
                        }
                    }
                    // The next frame's header, skippable or not. The state is set to `Between` only
                    // where the step returns here, at the end of the input; a header read sets the
                    // state of what it begins, and an error ends the inflation, whatever the state
                    // (`Inflater::step` gives it again at every later step).
                    if self.unit.is_empty() && taken == input.len() {
                        self.state = ZstdState::Between;
                        return Ok(if at_end {
                            Progress::ended(taken)
                        } else {
                            Progress::more(taken)
                        });
                    }
                    let first = !self.reserved;
                    let (result, descriptor, one_pass) = match self.decode_unit(
                        input,
                        &mut taken,
                        frame_header_len,
                        |decoder, bytes| read_header(first, decoder, bytes),
                    ) {
                        Some((Ok(unit), ..)) => unit,
                        Some((Err(refused), ..)) => return Err(refused.into()),
                        None => {
                            self.state = ZstdState::Between;
                            if at_end {
                                // The file ends inside a frame header: libzstd decodes nothing
                                // of it.
                                self.unit.clear();
                                return Ok(Progress::ended(taken));
                            }
                            return Ok(Progress::more(taken));
                        }
                    };
                    // Where `ZstdState::OnePass` gave this header again, unchanged: the frame does
                    // not end within the one pass.
                    let streamed = one_pass.is_some();
                    if let Some(frame) = one_pass {
                        if !matches!(self.state, ZstdState::OnePass { .. }) {
                            // The frame from its start, its header first: `unit` holds no byte
                            // after the header that ruzstd read (`ZstdFrames::unit`).
                            debug_assert!(self.unit.is_empty());
                            self.state = ZstdState::OnePass {
                                end: frame.len(),
                                last: false,
                            };
                            self.unit = frame;
                            continue 'turn;
                        }
                    }
                    match result {
                        Ok(()) => {
                            self.reserved = true;
                            self.state = ZstdState::Frame;
                            self.checksum = descriptor & 0x04 != 0;
                            self.descriptor = descriptor;
                            self.frame_limits(descriptor);
                            if streamed {
                                self.pass = 0;
                            }
                            self.produced = 0;
                        }
                        Err(ruzstd::decoding::errors::FrameDecoderError::ReadFrameHeaderError(
                            ruzstd::decoding::errors::ReadFrameHeaderError::SkipFrame {
                                length,
                                ..
                            },
                        )) => {
                            self.state = ZstdState::Skip(u64::from(length));
                            continue 'turn;
                        }
                        Err(error) => return Err(invalid_zstd(error)),
                    }
                }
                // The frame's first block, right after its header or in a later step: the call of
                // ruzstd's `decode_blocks` on it (`decode_block`). A first block that is the
                // frame's last finishes the frame (`ZstdState::OneBlock`), and its bytes are given
                // out from here, its end in the next step; one that is not begins `calls` from
                // the frame's start (`more_blocks`), its 3-byte header read only then.
                let checksum = self.checksum;
                // The first block starts after the frame's header, which ruzstd has read. The
                // closures take the limit and `checksum` by copy, nothing of the step by reference,
                // so that they are inlined here, on registers.
                let limit = self.limit(self.decoder.bytes_read_from_source(), 0);
                let Some((finished, used, gathered)) = self.decode_unit(
                    input,
                    &mut taken,
                    move |unit| limit.unit_len(unit, checksum),
                    move |decoder, bytes| match limit.refused_block(bytes, checksum) {
                        Some(refused) => Err(refused),
                        None => decode_block(decoder, bytes).map_err(invalid_zstd),
                    },
                ) else {
                    if at_end {
                        self.cut(ZstdState::Frame)?;
                        continue 'turn;
                    }
                    return Ok(Progress::more(taken));
                };
                if !finished? {
                    if let Some(header) = block_head(input, taken, used, gathered) {
                        self.more_blocks(header, used);
                    }
                    continue 'turn;
                }
                self.state = ZstdState::OneBlock;
                let count = self.give_finished(out)?;
                if count > 0 {
                    return Ok(Progress::written(taken, count));
                }
                // A frame of no byte: its end in the next turn.
                continue 'turn;
            };
            // A later block of the current frame, the call of ruzstd's `decode_blocks` on a block
            // of the file or on a block that LOSAT gives it (`FINISHED`, `cut`), each in `unit`:
            // one block, and the frame's Content_Checksum after its last (`decode_block`), which
            // `calls` then takes.
            let checksum = self.checksum;
            // A block of the file starts where `calls` stands, after the blocks taken before it.
            let limit = if self.state == ZstdState::Blocks {
                self.limit(self.calls.reads.pos, self.over)
            } else {
                BlockLimit::OWN
            };
            let Some((finished, used, gathered)) = self.decode_unit(
                input,
                &mut taken,
                move |unit| limit.unit_len(unit, checksum),
                move |decoder, bytes| match limit.refused_block(bytes, checksum) {
                    Some(refused) => Err(refused),
                    None => decode_block(decoder, bytes).map_err(invalid_zstd),
                },
            ) else {
                if at_end {
                    self.cut(self.state)?;
                    continue 'turn;
                }
                return Ok(Progress::more(taken));
            };
            finished?;
            let Some(header) = block_head(input, taken, used, gathered) else {
                continue 'turn;
            };
            let decoded = self.decoder.can_collect() - before;
            self.check_decoded(decoded)?;
            match self.state {
                ZstdState::Finishing { header, used } => {
                    self.take_block(header, used, decoded as u64);
                    self.state = ZstdState::Blocks;
                }
                ZstdState::CutBlock {
                    header, present, ..
                } => {
                    let last_whole = self.take_block(header, present, decoded as u64);
                    self.end_cut(last_whole)?;
                }
                _ => {
                    self.take_block(header, used, decoded as u64);
                }
            }
        }
    }
}

/// The 3-byte header of the block that `ZstdFrames::decode_unit` decoded and that took `used`
/// bytes: ruzstd read it first (`decode_blocks`), so a block it decoded has one, in
/// `ZstdFrames::unit` (`gathered`) or in the piece of input, where the block starts `used` bytes
/// before `taken`.
fn block_head(
    input: &[u8],
    taken: usize,
    used: usize,
    gathered: Option<[u8; 3]>,
) -> Option<[u8; 3]> {
    gathered.or_else(|| input.get(taken - used..)?.first_chunk::<3>().copied())
}

/// ruzstd's reading of the frame header in `bytes` (`reset`; twice for the first frame of a
/// decoder, `ZstdFrames::reserved`), after LOSAT's refusal of a reserved bit: what `reset` gave,
/// the header's Frame_Header_Descriptor and the byte after it (`ZstdFrames::descriptor`), and the
/// header of a frame to look for its end first (`reads_in_one_pass`, asked only of a header with
/// a Window_Descriptor and a content size; zstd's own encoder writes both only where the window is
/// smaller than the content). A function of its own, as `decode_block`.
#[inline(never)]
fn read_header(
    first: bool,
    decoder: &mut ruzstd::decoding::FrameDecoder,
    bytes: &mut &[u8],
) -> Result<
    (
        Result<(), ruzstd::decoding::errors::FrameDecoderError>,
        u16,
        Option<Vec<u8>>,
    ),
    ReservedBit,
> {
    let descriptor = bytes
        .get(4..6)
        .map_or(0, |pair| u16::from_le_bytes([pair[0], pair[1]]));
    let header = *bytes;
    refuse_reserved_bit(header)?;
    let mut result = decoder.reset(bytes);
    if first && result.is_ok() {
        result = decoder.reset(header);
    }
    let one_pass = if matches!(
        descriptor as u8 & ZSTD_CONTENT_SIZE_FIELD,
        0x40 | 0x80 | 0xC0
    ) && matches!(
        result,
        Ok(()) | Err(ruzstd::decoding::errors::FrameDecoderError::WindowSizeTooBig { .. })
    ) && reads_in_one_pass(header)
    {
        header.get(..frame_header_len(header)).map(<[u8]>::to_vec)
    } else {
        None
    };
    Ok((result, descriptor, one_pass))
}

/// ruzstd's decoding of the next block in `bytes` (`decode_blocks`, one block; the frame's
/// Content_Checksum after its last): whether the frame is finished. A function of its own, never
/// inlined into `ZstdFrames::step`: ruzstd's decoding is inlined here, on registers that hold
/// nothing of the step, whatever the step holds. Inlined into the step, it left ruzstd's
/// sequence decoding out of line, 3.7 % more instructions for each byte decoded (measured).
#[inline(never)]
fn decode_block(
    decoder: &mut ruzstd::decoding::FrameDecoder,
    bytes: &mut &[u8],
) -> Result<bool, ruzstd::decoding::errors::FrameDecoderError> {
    decoder.decode_blocks(
        bytes,
        ruzstd::decoding::BlockDecodingStrategy::UptoBlocks(1),
    )
}

/// LOSAT's words for a frame of `held` bytes whose header gives a content size of `declared`
/// (`ZstdFrames::check_frame`, `ZstdFrames::end_cut`).
#[cold]
fn size_mismatch(held: u64, declared: u64) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("a zstd frame holds {held} bytes where its header gives {declared}"),
    )
}

/// LOSAT's words for a block header whose content of `size` bytes is larger than the `limit` of
/// its frame's largest block (`ZSTD_MAX_BLOCK_SIZE`, `block_max`, `BlockLimit`).
#[cold]
fn block_too_large(size: usize, limit: usize) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("a zstd block's header gives {size} bytes, more than the {limit} a block holds"),
    )
}

/// The refusal of a block that decodes to more than its frame's largest block, `max`
/// (`ZstdFrames::check_decoded`), as ruzstd's own refusal of one.
#[cold]
fn decoded_too_large(at_least: usize, max: usize) -> io::Error {
    use ruzstd::decoding::errors::{
        DecodeBlockContentError as Block, DecompressBlockError, FrameDecoderError as Frame,
    };
    invalid_zstd(Frame::FailedToReadBlockBody(Block::DecompressBlockError(
        DecompressBlockError::DecompressedSizeTooLarge { at_least, max },
    )))
}

/// The error of a zstd fault that ruzstd found, in LOSAT's words. ruzstd's own text gives the
/// Debug form of its error for every fault of a frame header, of a block's data and of a
/// dictionary, so each kind is named here; only the window's refusal keeps ruzstd's text, which
/// names the window and `ZSTD_MAX_WINDOW_SIZE`. No unit reaches ruzstd cut short
/// (`ZstdFrames::decode_unit`), so a read of ruzstd's does not fail. The exit status is that of
/// any file that is not what its name says (`Compression::not_data`).
///
/// ruzstd 0.9.1 reference: src/decoding/errors.rs:95-104 (`ReadFrameHeaderError`), 156-161
/// (`BlockHeaderReadError`), 256-271 (`DecompressBlockError`), 352-357
/// (`DecodeBlockContentError`), 479-493 (`FrameDecoderError`), 512-565 (its `Display`);
/// src/decoding/frame.rs:116-139 (`FrameHeader::window_size`: `WindowTooBig` for the largest
/// Window_Descriptor)
fn invalid_zstd(error: ruzstd::decoding::errors::FrameDecoderError) -> io::Error {
    use ruzstd::decoding::errors::{
        BlockHeaderReadError as BlockHeader, BlockSizeError, DecodeBlockContentError as Block,
        FrameDecoderError as Frame, FrameHeaderError as HeaderValue,
        ReadFrameHeaderError as Header,
    };
    let words = match error {
        Frame::ReadFrameHeaderError(Header::BadMagicNumber(magic)) => wrong_magic(magic),
        Frame::FailedToReadBlockHeader(BlockHeader::FoundReservedBlock) => {
            "a zstd block is of the reserved type".to_string()
        }
        Frame::FailedToReadBlockHeader(BlockHeader::BlockSizeError(
            BlockSizeError::BlockSizeTooLarge { size },
        )) => return block_too_large(size as usize, ZSTD_MAX_BLOCK_SIZE),
        Frame::FailedToReadBlockBody(Block::DecompressBlockError(_)) => {
            "a zstd block's data is damaged".to_string()
        }
        Frame::DictNotProvided { dict_id } => format!(
            "a zstd frame needs a dictionary (Dictionary_ID {dict_id}), and LOSAT takes no zstd dictionary"
        ),
        // The largest Window_Descriptor, over what ruzstd reads at all: the window's refusal.
        Frame::FrameHeaderError(HeaderValue::WindowTooBig { got }) => Frame::WindowSizeTooBig {
            requested: got,
            max: ZSTD_MAX_WINDOW_SIZE,
        }
        .to_string(),
        error @ Frame::WindowSizeTooBig { .. } => error.to_string(),
        // Faults that a whole unit of LOSAT's does not give ruzstd (a Frame_Header_Descriptor or
        // a block type out of range, a dictionary's, the decoder's own state).
        _ => "a zstd frame is damaged".to_string(),
    };
    io::Error::new(io::ErrorKind::InvalidData, words)
}

/// LOSAT's words for the frame whose first 4 bytes, read little-endian, are `magic`, neither
/// `ZSTD_MAGIC` nor a skippable frame's. The magic numbers of zstd's formats v0.1 to v0.7, from
/// before zstd 1.0, name that format, which LOSAT does not read: makeblastdb 2.17.0 reads v0.5,
/// v0.6 and v0.7, with which its libzstd is built (probe of 2026-12-22, line RL4, item
/// zstd-legacy-frames), and refuses v0.1 to v0.4 ("Unknown frame descriptor", exit status 6;
/// probe of 2026-12-22, item zstd-frame-refusals). v0.1 writes its magic number big-endian, the
/// others little-endian, as zstd 1.0 does. Any other magic is given as its 4 bytes in the file,
/// in hex, beside zstd's.
///
/// zstd 1.5.2: lib/legacy/zstd_v01.c:1305, 1954 (v0.1's magic number, read big-endian),
/// lib/legacy/zstd_v02.c:939, lib/legacy/zstd_v03.c:940, lib/legacy/zstd_v04.c:343,
/// lib/legacy/zstd_v05.h:153, lib/legacy/zstd_v06.h:164, lib/legacy/zstd_v07.h:180 (the magic
/// numbers of v0.2 to v0.7)
fn wrong_magic(magic: u32) -> String {
    const V01_MAGIC: u32 = 0xFD2F_B51E_u32.swap_bytes();
    const V02_MAGIC: u32 = 0xFD2F_B522;
    const V07_MAGIC: u32 = 0xFD2F_B527;
    let hex = |magic: u32| {
        let [a, b, c, d] = magic.to_le_bytes();
        format!("{a:02x} {b:02x} {c:02x} {d:02x}")
    };
    let version = match magic {
        V01_MAGIC => 1,
        V02_MAGIC..=V07_MAGIC => 2 + (magic - V02_MAGIC),
        _ => {
            return format!(
                "the bytes {} stand where a zstd frame begins with its magic number {}",
                hex(magic),
                hex(ZSTD_MAGIC)
            )
        }
    };
    format!(
        "a zstd frame of a format from before zstd 1.0 (v0.{version}), which LOSAT does not read"
    )
}

#[cfg(test)]
#[path = "compressed_test_data_tests.rs"]
pub(crate) mod test_data;

#[cfg(test)]
#[path = "compressed_push_tests.rs"]
mod push_tests;

#[cfg(test)]
#[path = "compressed_tests.rs"]
mod tests;
