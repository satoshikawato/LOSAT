//! The inflation of a compressed source file (docs/web/abi_v2.md §4, §5, §9): the application
//! gives a file named `.gz`, `.bz2` or `.zst` in pieces, and the decoder that the command line
//! reads such a file with (`PushInflater`, the push form of `Compression::decoder`) inflates it.
//! A file then gives LOSAT Web the command line's bytes, or fails with the command line's
//! sentence without its `-query: ` (swebok-improve SW8 DECISIONS 44). The name rule is the
//! engine's (`compression_of_name`), so the application holds no copy of it.
//!
//! For `.zst`, the adapter also enforces `ZSTD_MAX_WINDOW_SIZE` (128 MiB, window log 27) on every
//! frame header before the bytes reach `PushInflater`, so a 32-bit WebAssembly host never tries
//! to reserve a multi-GiB ring buffer from a small frame header even if the command line's bound
//! ever grows on 64-bit targets.

use std::path::Path;

use losat::web_adapter::{compression_of_name, Compression, PushInflater};

use crate::emit::{emit, STREAM_INFLATED};

/// The name of the inflated file when nothing is left of the name without its suffix.
pub const EMPTY_PLAIN_NAME: &str = "input";

/// The largest Zstandard window that LOSAT Web's 32-bit WebAssembly linear memory accepts
/// (128 MiB, window log 27).
pub const ZSTD_MAX_WINDOW_SIZE: u64 = 128 * 1024 * 1024;

/// The Zstandard format's upper bound on a multi-segment window (3.75 TiB), at which the engine's
/// header parser fails before its configured window limit.
const ZSTD_SPEC_MAX_WINDOW_SIZE: u64 = (1 << 41) + 7 * (1 << 38);

const ZSTD_MAGIC: u32 = 0xFD2F_B528;
const ZSTD_SKIPPABLE_START: u32 = 0x184D_2A50;
const ZSTD_SKIPPABLE_END: u32 = 0x184D_2A5F;
const ZSTD_MAX_BLOCK_SIZE: usize = 128 * 1024;

/// The inflation of one file, from `begin` to `end`.
pub struct Inflation {
    name: String,
    compression: Compression,
    inflater: PushInflater,
    zstd_guard: Option<ZstdWindowGuard>,
}

impl Inflation {
    /// The inflation of the file named `name`, with its *inflate* response (§9), or `None` when
    /// the name is plain (the command line reads such a file as it is).
    pub fn begin(name: &str) -> Option<(Self, String)> {
        let compression = compression_of_name(Path::new(name))?;
        // The suffix is ASCII and matched byte for byte (in any case), so the cut is on a
        // character boundary.
        let plain = &name[..name.len() - compression.suffix().len()];
        let plain = if plain.is_empty() {
            EMPTY_PLAIN_NAME
        } else {
            plain
        };
        let mut response = String::from("{\"compression\":");
        crate::json::string(&mut response, compression.format());
        response.push_str(",\"plain_name\":");
        crate::json::string(&mut response, plain);
        response.push('}');
        let zstd_guard = (compression == Compression::Zstd).then(ZstdWindowGuard::new);
        let inflation = Self {
            name: name.to_string(),
            compression,
            inflater: PushInflater::new(compression),
            zstd_guard,
        };
        Some((inflation, response))
    }

    /// Inflates the next bytes of the file and emits on stream 5 every inflated byte that the
    /// decoder has released; the error is the command line's sentence.
    pub fn chunk(&mut self, bytes: &[u8]) -> Result<(), String> {
        let result = match &mut self.zstd_guard {
            Some(guard) => guard.push(bytes, &mut self.inflater),
            None => push_inflated(&mut self.inflater, bytes),
        };
        result.map_err(|error| self.compression.not_data(&self.name, &error))
    }

    /// The end of the file: emits the rest of the inflated bytes, or fails with the sentence of
    /// data cut short or of an empty file.
    pub fn end(self) -> Result<(), String> {
        let Self {
            name,
            compression,
            inflater,
            zstd_guard,
        } = self;
        let result = match zstd_guard {
            Some(guard) => guard.finish(inflater),
            None => finish_inflated(inflater),
        };
        result.map_err(|error| compression.not_data(&name, &error))
    }
}

fn emit_inflated(bytes: &[u8]) {
    emit(STREAM_INFLATED, bytes);
}

fn push_inflated(inflater: &mut PushInflater, slice: &[u8]) -> Result<(), String> {
    inflater
        .push(slice, &mut emit_inflated)
        .map_err(|error| error.to_string())
}

fn forward_prefix(
    rest: &mut &[u8],
    max_len: usize,
    inflater: &mut PushInflater,
) -> Result<usize, String> {
    let take = rest.len().min(max_len);
    push_inflated(inflater, &rest[..take])?;
    *rest = &rest[take..];
    Ok(take)
}

fn finish_inflated(inflater: PushInflater) -> Result<(), String> {
    inflater
        .finish(&mut emit_inflated)
        .map_err(|error| error.to_string())
}

fn is_skippable_magic(magic: u32) -> bool {
    (ZSTD_SKIPPABLE_START..=ZSTD_SKIPPABLE_END).contains(&magic)
}

#[derive(Clone, Copy)]
struct FrameDescriptor {
    single_segment: bool,
    dict_bytes: usize,
    fcs_bytes: usize,
    checksum: bool,
}

impl FrameDescriptor {
    fn parse(descriptor: u8) -> Self {
        let single_segment = descriptor & 0x20 != 0;
        let dict_bytes = [0, 1, 2, 4][usize::from(descriptor & 0x3)];
        let fcs_bytes = match descriptor >> 6 {
            0 => usize::from(single_segment),
            1 => 2,
            2 => 4,
            _ => 8,
        };
        Self {
            single_segment,
            dict_bytes,
            fcs_bytes,
            checksum: descriptor & 0x04 != 0,
        }
    }

    fn header_len(self) -> usize {
        5 + usize::from(!self.single_segment) + self.dict_bytes + self.fcs_bytes
    }

    fn window_size(self, header: &[u8]) -> u64 {
        if self.single_segment {
            let start = 5 + self.dict_bytes;
            let mut size = 0u64;
            for (index, &byte) in header[start..start + self.fcs_bytes].iter().enumerate() {
                size |= u64::from(byte) << (8 * index);
            }
            if self.fcs_bytes == 2 {
                size += 256;
            }
            size
        } else {
            let wd = header[5];
            let window_log = 10 + u64::from(wd >> 3);
            let window_base = 1u64 << window_log;
            window_base + (window_base / 8) * u64::from(wd & 0x7)
        }
    }
}

#[derive(Clone, Copy)]
enum NextUnit {
    Header,
    Block { checksum: bool },
}

enum ZstdGuardState {
    Header,
    Pass { left: u64, next: NextUnit },
    Block { checksum: bool },
    Passthrough,
}

/// Checks every Zstandard frame header in a streamed `.zst` input against `ZSTD_MAX_WINDOW_SIZE`
/// before handing the completed header to `PushInflater`.
struct ZstdWindowGuard {
    state: ZstdGuardState,
    header: Vec<u8>,
    sent: usize,
    seen_frame: bool,
    block_hdr: [u8; 3],
    block_hdr_len: usize,
}

impl ZstdWindowGuard {
    fn new() -> Self {
        Self {
            state: ZstdGuardState::Header,
            header: Vec::with_capacity(14),
            sent: 0,
            seen_frame: false,
            block_hdr: [0; 3],
            block_hdr_len: 0,
        }
    }

    fn push(&mut self, mut rest: &[u8], inflater: &mut PushInflater) -> Result<(), String> {
        while !rest.is_empty() {
            match self.state {
                ZstdGuardState::Passthrough => return push_inflated(inflater, rest),
                ZstdGuardState::Pass { left, next } => {
                    let cap = (rest.len() as u64).min(left) as usize;
                    let take = forward_prefix(&mut rest, cap, inflater)?;
                    let left = left - take as u64;
                    if left == 0 {
                        self.enter_next(next);
                    } else {
                        self.state = ZstdGuardState::Pass { left, next };
                    }
                }
                ZstdGuardState::Block { checksum } => {
                    let need = 3 - self.block_hdr_len;
                    let peek = rest.len().min(need);
                    self.block_hdr[self.block_hdr_len..self.block_hdr_len + peek]
                        .copy_from_slice(&rest[..peek]);
                    self.block_hdr_len += forward_prefix(&mut rest, need, inflater)?;
                    if self.block_hdr_len == 3 {
                        self.block_hdr_len = 0;
                        let hdr = u32::from(self.block_hdr[0])
                            | (u32::from(self.block_hdr[1]) << 8)
                            | (u32::from(self.block_hdr[2]) << 16);
                        let last = hdr & 1 == 1;
                        let block_type = (hdr >> 1) & 3;
                        let block_size = (hdr >> 3) as usize;
                        if block_type == 3 || block_size > ZSTD_MAX_BLOCK_SIZE {
                            self.enter_passthrough();
                        } else {
                            let content = if block_type == 1 { 1 } else { block_size } as u64;
                            let tail = content + if last && checksum { 4 } else { 0 };
                            let next = if last {
                                NextUnit::Header
                            } else {
                                NextUnit::Block { checksum }
                            };
                            if tail == 0 {
                                self.enter_next(next);
                            } else {
                                self.state = ZstdGuardState::Pass { left: tail, next };
                            }
                        }
                    }
                }
                ZstdGuardState::Header => {
                    // After an earlier frame, give `PushInflater` the first byte of the next unit
                    // so it finishes and checks the completed frame before this header is judged.
                    if self.seen_frame && self.header.is_empty() {
                        push_inflated(inflater, &rest[..1])?;
                        self.header.push(rest[0]);
                        self.sent = 1;
                        rest = &rest[1..];
                        continue;
                    }
                    if !self.fill_header(&mut rest) {
                        continue;
                    }
                    let magic = u32::from_le_bytes([
                        self.header[0],
                        self.header[1],
                        self.header[2],
                        self.header[3],
                    ]);
                    if is_skippable_magic(magic) {
                        let skip = u64::from(u32::from_le_bytes([
                            self.header[4],
                            self.header[5],
                            self.header[6],
                            self.header[7],
                        ]));
                        self.flush_header(inflater)?;
                        self.seen_frame = false;
                        if skip > 0 {
                            self.state = ZstdGuardState::Pass {
                                left: skip,
                                next: NextUnit::Header,
                            };
                        }
                        continue;
                    }
                    if magic != ZSTD_MAGIC {
                        self.flush_to_passthrough(inflater)?;
                        continue;
                    }
                    let desc = FrameDescriptor::parse(self.header[4]);
                    let window_size = desc.window_size(&self.header);
                    if !desc.single_segment && window_size >= ZSTD_SPEC_MAX_WINDOW_SIZE {
                        self.flush_to_passthrough(inflater)?;
                        continue;
                    }
                    if window_size > ZSTD_MAX_WINDOW_SIZE {
                        return Err(format!(
                            "Specified window_size is too big; Requested: {window_size}, Max: {ZSTD_MAX_WINDOW_SIZE}"
                        ));
                    }
                    self.flush_header(inflater)?;
                    self.seen_frame = true;
                    self.state = ZstdGuardState::Block {
                        checksum: desc.checksum,
                    };
                }
            }
        }
        Ok(())
    }

    fn fill_header(&mut self, rest: &mut &[u8]) -> bool {
        let want = expected_header_len(&self.header);
        if self.header.len() < want {
            let take = (want - self.header.len()).min(rest.len());
            self.header.extend_from_slice(&rest[..take]);
            *rest = &rest[take..];
        }
        self.header.len() >= expected_header_len(&self.header)
    }

    fn enter_passthrough(&mut self) {
        self.state = ZstdGuardState::Passthrough;
    }

    fn flush_to_passthrough(&mut self, inflater: &mut PushInflater) -> Result<(), String> {
        self.flush_header(inflater)?;
        self.enter_passthrough();
        Ok(())
    }

    fn flush_header(&mut self, inflater: &mut PushInflater) -> Result<(), String> {
        let unsent = &self.header[self.sent..];
        let result = if unsent.is_empty() {
            Ok(())
        } else {
            push_inflated(inflater, unsent)
        };
        self.header.clear();
        self.sent = 0;
        result
    }

    fn enter_next(&mut self, next: NextUnit) {
        self.state = match next {
            NextUnit::Header => ZstdGuardState::Header,
            NextUnit::Block { checksum } => {
                self.block_hdr_len = 0;
                ZstdGuardState::Block { checksum }
            }
        };
    }

    fn finish(mut self, mut inflater: PushInflater) -> Result<(), String> {
        if self.sent < self.header.len() {
            self.flush_header(&mut inflater)?;
        }
        finish_inflated(inflater)
    }
}

fn expected_header_len(header: &[u8]) -> usize {
    let Some(magic) = header.first_chunk::<4>() else {
        return 4;
    };
    let magic = u32::from_le_bytes(*magic);
    if is_skippable_magic(magic) {
        return 8;
    }
    if magic != ZSTD_MAGIC {
        return 4;
    }
    let Some(&descriptor) = header.get(4) else {
        return 5;
    };
    FrameDescriptor::parse(descriptor).header_len()
}
