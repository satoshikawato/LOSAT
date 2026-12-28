//! The pushed inflater (`PushInflater`, LOSAT Web's) against the command line's reader
//! (`Compression::decoder`) on zstd and bzip2 files: whole, damaged, cut at every byte, with
//! skippable frames, several frames or streams, and bytes after the last one, each pushed in
//! pieces of every size of `test_data::PIECES`. Both run the same `Inflater`; they must give the
//! same bytes, or an error of the same kind and words. The `.gz` cases are those of
//! `tests::gzip` (makeblastdb's edge cases), whose helper makes the same check.
//!
//! No NCBI counterpart: makeblastdb reads only the first bzip2 stream and the first zstd frame
//! (`PD-LOSAT-NCBI-DEFECTS`, makeblastdb exception), and the words of a fault are LOSAT's (line
//! GZ, DECISIONS 5).

use super::test_data::{assert_pushed_as_read, bzip2_streams, pushed, read, zstd_frames, PIECES};
use super::{
    block_len, content_size_bytes, frame_header_len, Compression, PushInflater, Whole, ZstdFrames,
    ZSTD_CONTENT_SIZE_FIELD,
};
use std::io::Write;

fn fixture(path: &str) -> Vec<u8> {
    std::fs::read(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join(path),
    )
    .unwrap()
}

/// The reader's outcome for `bytes`, after the check that every piece size pushes the same.
fn checked(compression: Compression, bytes: &[u8]) -> super::test_data::Outcome {
    let outcome = read(compression, bytes);
    let result = outcome
        .clone()
        .map_err(|(kind, words)| std::io::Error::new(kind, words));
    assert_pushed_as_read(compression, bytes, &result);
    outcome
}

/// The check of `checked`, where the outcome itself is not asserted.
fn alike(compression: Compression, bytes: &[u8]) {
    let _outcome = checked(compression, bytes);
}

fn words(outcome: super::test_data::Outcome) -> String {
    match outcome {
        Ok(bytes) => panic!("inflated {} bytes", bytes.len()),
        Err((_, words)) => words,
    }
}

/// Text in 60-letter lines, `records` records of `letters` letters, from a fixed generator.
fn fasta(records: usize, letters: usize) -> Vec<u8> {
    let mut state = 7u64;
    let mut text = Vec::new();
    for record in 1..=records {
        text.extend_from_slice(format!(">r{record}\n").as_bytes());
        for i in 0..letters {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            text.push(b"ACGT"[(state >> 62) as usize]);
            if i % 60 == 59 || i + 1 == letters {
                text.push(b'\n');
            }
        }
    }
    text
}

/// Every prefix of `bytes` (where `every` is 1), or every `every`-th one and the last 16.
fn cuts(bytes: &[u8], every: usize) -> impl Iterator<Item = &[u8]> {
    (0..bytes.len())
        .filter(move |&len| len % every == 0 || len + 16 >= bytes.len())
        .map(move |len| &bytes[..len])
}

// The zstd CLI's files (compressed blocks, a Content_Checksum, with and without a content
// size), frames of raw blocks after skippable frames (`zstd_frames`), and frames written here: an
// RLE block, a block of the reserved type, a block larger than 128 KiB.
#[test]
fn zstd_pieces_inflate_as_the_reader_reads() {
    let nucl = fixture("compressed/mask_nucl.fna.zst");
    let prot = fixture("compressed/prot.faa.zst");
    let plain_nucl = fixture("seqdb/mask_nucl.fna");
    assert_eq!(checked(Compression::Zstd, &nucl), Ok(plain_nucl.clone()));
    let parts: [&[u8]; 3] = [b">q1\nACGT\n", b"", b">q2\nTTTT\n"];
    assert_eq!(
        checked(Compression::Zstd, &zstd_frames(&parts)),
        Ok(b">q1\nACGT\n>q2\nTTTT\n".to_vec())
    );
    let long = fasta(5, 60_000);
    assert_eq!(
        checked(Compression::Zstd, &zstd_frames(&[&long, &long])),
        Ok([&long[..], &long].concat())
    );
    // Output past the push buffer: the sink gets it in full buffers.
    let big = vec![b'A'; 3 * PushInflater::OUTPUT_SIZE + 5];
    assert_eq!(checked(Compression::Zstd, &zstd_frames(&[&big])), Ok(big));
    let joined = [&zstd_frames(&parts[..1])[..], &nucl, &prot, &nucl].concat();
    assert!(checked(Compression::Zstd, &joined).is_ok());
    // Every cut of a frame (in its header, its blocks, its checksum) and of skippable frames.
    for bytes in [&nucl, &zstd_frames(&parts), &joined] {
        for cut in cuts(bytes, 1) {
            alike(Compression::Zstd, cut);
        }
    }
    // The checksum, then the content size, wrong.
    let mut badsum = nucl.clone();
    *badsum.last_mut().unwrap() ^= 1;
    assert_eq!(
        words(checked(Compression::Zstd, &badsum)),
        "a zstd frame's checksum does not match its data"
    );
    let mut badsize = zstd_frames(&[b">q1\nACGT\n"]);
    badsize[17..21].copy_from_slice(&10u32.to_le_bytes());
    assert_eq!(
        words(checked(Compression::Zstd, &badsize)),
        "a zstd frame holds 9 bytes where its header gives 10"
    );
    // Skippable frames alone, cut in their length, cut in their bytes.
    let skippable = |length: u32, bytes: &[u8]| {
        [
            &0x184D_2A50u32.to_le_bytes()[..],
            &length.to_le_bytes(),
            bytes,
        ]
        .concat()
    };
    assert_eq!(
        checked(Compression::Zstd, &skippable(0, b"")),
        Ok(Vec::new())
    );
    assert_eq!(
        checked(Compression::Zstd, &skippable(3, b"abc")),
        Ok(Vec::new())
    );
    alike(Compression::Zstd, &skippable(3, b"abc")[..6]);
    assert_eq!(
        checked(Compression::Zstd, &skippable(10, b"abc")),
        Ok(Vec::new())
    );
    // Bytes after the last frame: 4 or fewer end the data, as libzstd reads no magic number
    // from fewer than 5 bytes (`frame_header_len`); 5 that are no frame are refused. Text, an
    // empty file.
    for tail in [&b"junk"[..], b"ju", &0xFD2F_B528u32.to_le_bytes(), b"\n"] {
        assert_eq!(
            checked(Compression::Zstd, &[&nucl[..], tail].concat()),
            Ok(plain_nucl.clone())
        );
    }
    assert!(checked(Compression::Zstd, &[&nucl[..], b"junk!"].concat()).is_err());
    assert!(checked(Compression::Zstd, b">q1\nACGT\n").is_err());
    assert_eq!(words(checked(Compression::Zstd, b"")), "the file is empty");
    // Frames written here: Single_Segment, a 1-byte content size, then one block.
    let frame =
        |size: u8, block: &[u8]| [&0xFD2F_B528u32.to_le_bytes()[..], &[0x20, size], block].concat();
    let block_header = |kind: u32, size: u32| (1 | (kind << 1) | (size << 3)).to_le_bytes();
    let rle = frame(10, &[&block_header(1, 10)[..3], b"A"].concat());
    assert_eq!(checked(Compression::Zstd, &rle), Ok(vec![b'A'; 10]));
    for cut in cuts(&rle, 1) {
        alike(Compression::Zstd, cut);
    }
    assert_eq!(
        words(checked(
            Compression::Zstd,
            &frame(5, &block_header(3, 5)[..3])
        )),
        "a zstd block is of the reserved type"
    );
    let oversize = frame(5, &[&block_header(0, 200_000)[..3], b"ACGTA"].concat());
    assert_eq!(
        words(checked(Compression::Zstd, &oversize)),
        "a zstd block's header gives 200000 bytes, more than the 131072 a block holds"
    );
}

// A zstd unit (a frame header, a block) that one piece of input holds whole is decoded in that
// piece; one that crosses pieces is gathered first (`ZstdFrames::gather`). Pushed in two pieces
// cut inside and between units, the frames give the reader's bytes, and so does the reader on
// frames larger than its 256 KiB read blocks.
#[test]
fn a_zstd_unit_is_decoded_in_its_piece_or_gathered_across_pieces() {
    let text: &[u8] = b">q1\nACGTACGTAC\n";
    // Each frame: a skippable frame (12 bytes), the header (9), one raw block (3 + 15).
    let frames = zstd_frames(&[text, text]);
    let (header_at, block_at) = (12, 21);
    let header = &frames[header_at..block_at];
    let block = &frames[block_at..block_at + 3 + text.len()];
    let mut core = ZstdFrames::new();
    let mut taken = 0;
    assert_eq!(
        core.gather(header, &mut taken, frame_header_len),
        Some(Whole::Input(9))
    );
    assert_eq!((taken, core.unit.len()), (0, 0));
    assert_eq!(
        core.gather(block, &mut taken, |unit| block_len(unit, false)),
        Some(Whole::Input(block.len()))
    );
    let mut taken = 0;
    assert_eq!(
        core.gather(&header[..6], &mut taken, frame_header_len),
        None
    );
    assert_eq!(taken, 6);
    let mut taken = 0;
    assert_eq!(
        core.gather(&header[6..], &mut taken, frame_header_len),
        Some(Whole::Gathered(9))
    );
    assert_eq!((taken, core.unit.as_slice()), (3, header));
    let whole = read(Compression::Zstd, &frames);
    assert_eq!(whole, Ok([text, text].concat()));
    for cut in [
        header_at + 4,
        block_at,
        block_at + 2,
        block_at + 10,
        block_at + 18,
        frames.len() - 1,
    ] {
        let mut inflater = PushInflater::new(Compression::Zstd);
        let mut out = Vec::new();
        let mut sink = |inflated: &[u8]| out.extend_from_slice(inflated);
        inflater.push(&frames[..cut], &mut sink).unwrap();
        inflater.push(&frames[cut..], &mut sink).unwrap();
        inflater.finish(&mut sink).unwrap();
        assert_eq!(Ok(out), whole, "cut at {cut}");
    }
    // Raw blocks of 128 KiB: some lie inside the reader's 256 KiB read blocks, some cross them.
    let big = fasta(8, 120_000);
    assert_eq!(checked(Compression::Zstd, &zstd_frames(&[&big])), Ok(big));
}

/// A step of a fresh zstd core on `unit` cut one byte short, not at the end: it waits for input.
fn waits_one_byte_short(unit: &[u8], len: impl Fn(&[u8]) -> usize) -> bool {
    let mut taken = 0;
    ZstdFrames::new()
        .gather(&unit[..unit.len() - 1], &mut taken, len)
        .is_none()
}

// `ZSTD_CONTENT_SIZE_FIELD`, which `ZstdFrames::check_frame` tests, gives the header a
// `Frame_Content_Size` field exactly where `content_size_bytes` (checked against ruzstd below)
// gives it bytes: every Frame_Header_Descriptor value.
#[test]
fn the_content_size_mask_is_the_field() {
    for descriptor in 0..=255u8 {
        assert_eq!(
            descriptor & ZSTD_CONTENT_SIZE_FIELD != 0,
            content_size_bytes(descriptor) != 0,
            "descriptor {descriptor:#04x}"
        );
    }
}

// `frame_header_len` and `block_len` against what ruzstd 0.9.1 reads: every
// Frame_Header_Descriptor value, with Window_Descriptor, Dictionary_ID and Frame_Content_Size
// bytes of several values; skippable and wrong magic numbers; blocks of each type, last or not,
// in frames with and without a Content_Checksum and with a window of 2 MiB or 1 KiB, of sizes
// around 0, 1 KiB, 128 KiB and up to 2^21 - 1. A unit that ruzstd decodes is as long as the
// length says, one it refuses was not read past that length (a header refused from its 3 bytes
// is 3 bytes long, an RLE one 4 with its byte, which libzstd holds before it refuses the size),
// every shorter prefix asks for more bytes, and one byte short the unit waits for input and does
// not decode.
#[test]
fn the_unit_lengths_are_what_ruzstd_reads() {
    use ruzstd::decoding::{BlockDecodingStrategy, FrameDecoder};
    for descriptor in 0..=255u8 {
        for fill in [0x00u8, 0x01, 0x58, 0xFF] {
            let mut unit = 0xFD2F_B528u32.to_le_bytes().to_vec();
            unit.push(descriptor);
            unit.extend(std::iter::repeat_n(fill, 30));
            let want = frame_header_len(&unit);
            let mut rest: &[u8] = &unit;
            let _ = FrameDecoder::new().reset(&mut rest);
            let case = format!("descriptor {descriptor:#04x}, fill {fill:#04x}");
            assert_eq!(unit.len() - rest.len(), want, "{case}");
            for short in 0..want {
                let len = frame_header_len(&unit[..short]);
                assert!(
                    short < len && len <= want,
                    "{case}: {short} bytes ask for {len}"
                );
            }
            let mut rest: &[u8] = &unit[..want - 1];
            assert!(FrameDecoder::new().reset(&mut rest).is_err(), "{case}");
            assert!(
                waits_one_byte_short(&unit[..want], frame_header_len),
                "{case}"
            );
        }
    }
    // A wrong magic number, which ruzstd refuses from its 4 bytes, is a unit of 5 bytes, as
    // libzstd reads none from fewer (`frame_header_len`).
    for (magic, read) in [(0x184D_2A50u32, 8), (0x184D_2A5F, 8), (0x1234_5678, 4)] {
        let unit = [&magic.to_le_bytes()[..], &[9; 20]].concat();
        let want = frame_header_len(&unit);
        let mut rest: &[u8] = &unit;
        let _ = FrameDecoder::new().reset(&mut rest);
        assert_eq!(unit.len() - rest.len(), read, "magic {magic:#x}");
        assert_eq!(want, read.max(5), "magic {magic:#x}");
        assert!(waits_one_byte_short(&unit[..want], frame_header_len));
    }
    let sizes = [
        0u32,
        1,
        2,
        5,
        1023,
        1024,
        1025,
        131_071,
        131_072,
        131_073,
        200_000,
        (1 << 21) - 1,
    ];
    for checksum in [false, true] {
        for window in [0x58u8, 0x00] {
            let header = [
                &0xFD2F_B528u32.to_le_bytes()[..],
                &[if checksum { 0x04 } else { 0x00 }, window],
            ]
            .concat();
            for block_type in 0u32..4 {
                for last in 0u32..2 {
                    for size in sizes {
                        let case = format!(
                            "checksum {checksum}, window {window:#04x}, type {block_type}, last {last}, size {size}"
                        );
                        let block_header = last | (block_type << 1) | (size << 3);
                        let mut unit = block_header.to_le_bytes()[..3].to_vec();
                        unit.resize(3 + size as usize + 64, 0);
                        let len = |unit: &[u8]| block_len(unit, checksum);
                        let want = len(&unit);
                        let decode = |bytes: &[u8]| {
                            let mut decoder = FrameDecoder::new();
                            let mut frame_header: &[u8] = &header;
                            decoder.reset(&mut frame_header).unwrap();
                            let mut rest = bytes;
                            let result = decoder
                                .decode_blocks(&mut rest, BlockDecodingStrategy::UptoBlocks(1));
                            (result.is_ok(), bytes.len() - rest.len())
                        };
                        let (decoded, used) = decode(&unit);
                        if decoded {
                            assert_eq!(used, want, "{case}");
                        } else {
                            assert!(used <= want, "{case}: ruzstd read {used} of {want}");
                        }
                        if block_type == 3 || size > 128 * 1024 {
                            let unit = 3 + usize::from(block_type == 1);
                            assert_eq!((decoded, used, want), (false, 3, unit), "{case}");
                        }
                        for short in (0..want.min(8)).chain([want - 1]) {
                            let asked = len(&unit[..short]);
                            assert!(short < asked && asked <= want, "{case}: {short} bytes");
                        }
                        assert!(
                            !decode(&unit[..want - 1]).0,
                            "{case}: decoded one byte short"
                        );
                        assert!(waits_one_byte_short(&unit[..want], len), "{case}");
                    }
                }
            }
        }
    }
}

/// Whether `words` is one of LOSAT's sentences for a damaged `.zst` file (`invalid_zstd`,
/// `wrong_magic`, `ZstdFrames::check_frame`, `refuse_reserved_bit`, `ZstdFrames::cut`), with its
/// numbers in decimal and its bytes in hex: never the Debug text of an error.
fn zstd_words(words: &str) -> bool {
    const FIXED: [&str; 5] = [
        "a zstd block is of the reserved type",
        "a zstd block's data is damaged",
        "a zstd frame is damaged",
        "a zstd frame's checksum does not match its data",
        "a zstd frame's header has the Reserved bit set",
    ];
    let number = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    let numbers = |text: &str, between: &str| {
        text.split_once(between)
            .is_some_and(|(a, b)| number(a) && number(b))
    };
    let within = |before: &str, after: &str| {
        words
            .strip_prefix(before)
            .and_then(|rest| rest.strip_suffix(after))
    };
    let hex = |text: &str| {
        text.len() == 11
            && text.split(' ').all(|byte| {
                byte.len() == 2 && byte.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
            })
    };
    FIXED.contains(&words)
        || within("a zstd block's header gives ", " a block holds")
            .is_some_and(|rest| numbers(rest, " bytes, more than the "))
        || within(
            "a zstd frame needs a dictionary (Dictionary_ID ",
            "), and LOSAT takes no zstd dictionary",
        )
        .is_some_and(number)
        || within("a zstd frame holds ", "")
            .is_some_and(|rest| numbers(rest, " bytes where its header gives "))
        || within("Specified window_size is too big; Requested: ", "")
            .is_some_and(|rest| numbers(rest, ", Max: "))
        || within(
            "a zstd frame of a format from before zstd 1.0 (v0.",
            "), which LOSAT does not read",
        )
        .is_some_and(|version| ["1", "2", "3", "4", "5", "6", "7"].contains(&version))
        || within(
            "the bytes ",
            " stand where a zstd frame begins with its magic number 28 b5 2f fd",
        )
        .is_some_and(hex)
}

// Every single-bit flip of the zstd CLI's files, and each byte's flip of all its bits: the pieces
// give what the reader gives (the intact bytes, or the same error), and an error is one of
// LOSAT's sentences (`zstd_words`).
#[test]
fn damaged_zstd_pieces_fail_as_the_reader_fails() {
    for path in ["compressed/mask_nucl.fna.zst", "compressed/prot.faa.zst"] {
        let bytes = fixture(path);
        for at in 0..bytes.len() {
            for flip in (0..8).map(|bit| 1 << bit).chain([0xFF]) {
                let mut damaged = bytes.clone();
                damaged[at] ^= flip;
                if let Err((_, said)) = checked(Compression::Zstd, &damaged) {
                    assert!(zstd_words(&said), "{path}, byte {at} ^ {flip:#04x}: {said}");
                }
            }
        }
    }
}

/// Bzip2 streams of the given level, concatenated.
fn bzip2_level(streams: &[&[u8]], level: u32) -> Vec<u8> {
    let mut bytes = Vec::new();
    for stream in streams {
        let mut encoder = bzip2::write::BzEncoder::new(&mut bytes, bzip2::Compression::new(level));
        encoder.write_all(stream).unwrap();
        encoder.finish().unwrap();
    }
    bytes
}

// Streams one after the other (pbzip2, `cat`), an empty stream, a stream of three blocks (level
// 1: 100 000-byte blocks) whole, cut and damaged, bytes after the last stream, text, an empty
// file.
#[test]
fn bzip2_pieces_inflate_as_the_reader_reads() {
    let parts: [&[u8]; 3] = [b">q1\nACGT\n", b"", b">q2\nTTTT\n"];
    let small = bzip2_streams(&parts);
    assert_eq!(
        checked(Compression::Bzip2, &small),
        Ok(b">q1\nACGT\n>q2\nTTTT\n".to_vec())
    );
    for cut in cuts(&small, 1) {
        alike(Compression::Bzip2, cut);
    }
    let text = fasta(4, 60_000);
    let blocks = bzip2_level(&[&text, b">q3\nGG\n"], 1);
    assert_eq!(
        checked(Compression::Bzip2, &blocks),
        Ok([&text[..], b">q3\nGG\n"].concat())
    );
    for cut in cuts(&blocks, 4999) {
        alike(Compression::Bzip2, cut);
    }
    for at in (0..blocks.len()).step_by(3001) {
        let mut damaged = blocks.clone();
        damaged[at] ^= 0x10;
        alike(Compression::Bzip2, &damaged);
    }
    let big = vec![b'C'; 3 * PushInflater::OUTPUT_SIZE + 5];
    assert_eq!(
        checked(Compression::Bzip2, &bzip2_streams(&[&big])),
        Ok(big)
    );
    // Bytes after the last stream: another magic number fails the read; a stream's header cut
    // short at the end of the file ends the data with what the streams before it gave
    // (`bzip2_files_cut_short_give_what_makeblastdb_reads`).
    for tail in [&b"junk"[..], b"\n"] {
        assert!(checked(Compression::Bzip2, &[&small[..], tail].concat()).is_err());
    }
    for tail in [&b"B"[..], b"BZh9"] {
        assert_eq!(
            checked(Compression::Bzip2, &[&small[..], tail].concat()),
            Ok(b">q1\nACGT\n>q2\nTTTT\n".to_vec())
        );
    }
    assert!(checked(Compression::Bzip2, b">q1\nACGT\n").is_err());
    assert_eq!(words(checked(Compression::Bzip2, b"")), "the file is empty");
}

/// The bytes of `Compression::decoder` read into a buffer of `size` bytes at a time.
fn read_by(compression: Compression, bytes: &[u8], size: usize) -> Vec<u8> {
    let mut reader = compression.decoder(bytes);
    let (mut plain, mut buffer) = (Vec::new(), vec![0; size]);
    loop {
        let count = std::io::Read::read(&mut reader, &mut buffer).unwrap();
        if count == 0 {
            return plain;
        }
        plain.extend_from_slice(&buffer[..count]);
    }
}

/// The bytes of `Compression::inflater` stepped over pieces of `piece` bytes into an output of
/// `size` bytes.
fn stepped(compression: Compression, bytes: &[u8], piece: usize, size: usize) -> Vec<u8> {
    let mut inflater = compression.inflater();
    let (mut plain, mut out, mut at) = (Vec::new(), vec![0; size], 0);
    loop {
        let end = bytes.len().min(at + piece);
        let progress = inflater
            .step(&bytes[at..end], at == bytes.len(), &mut out)
            .unwrap();
        at += progress.taken;
        plain.extend_from_slice(&out[..progress.written]);
        if progress.ended {
            return plain;
        }
    }
}

/// The plain bytes of a bzip2 fixture, by bzip2's own reader (the reference of the cut files).
fn bzip2_plain(compressed: &[u8]) -> Vec<u8> {
    let mut plain = Vec::new();
    std::io::Read::read_to_end(&mut bzip2::read::BzDecoder::new(compressed), &mut plain).unwrap();
    plain
}

// NCBI reference (598d8ae6): c++/src/util/compress/api/bzip2.cpp:770-841, 858-872
// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441
// makeblastdb ends a `.bz2` file's data at the end of the file, wherever it falls: libbzip2 is
// called on the rest of each 16 KiB read of the file, with room for 16,384 bytes of output and
// 16,383 after the first output, and gives a block's output only once it has decoded the
// block's last symbol; so a file cut short gives the output of every block whose last symbol
// lies before the cut, but where the file ends with the byte of that symbol: that block gives
// only what the room of the call that took the byte held, after what the call first gave of
// the block before. makeblastdb 2.17.0, probes of 2026-12-23 (line RL4, item
// compressed-cut-gz-bz2; each database byte for byte the one makeblastdb builds from the plain
// bytes given): `cut_blocks.fa.bz2` (level 1: nine blocks of 98,146 to 98,165 bytes and a tenth
// of 76,807, their last symbols in the bytes 2031, 4023, 5968, 8068, 10033, ..., 18122, 19782,
// counted from 0) cut in the stream's header or the first block's magic gives nothing; at the
// end of block 1's byte, 16,384 bytes (one call's room); at the end of block 2's, block 1 and
// the 153 bytes of block 2 that the call which gave block 1's last bytes held; inside block 5,
// blocks 1-4; in the stream's trailer, all. `one_block.fa.bz2` (level 9, one block of 8,415
// bytes) cut at the end of its block's byte gives all of it, which one call's room holds.
//
// LOSAT: makeblastdb reads no later stream; LOSAT reads each one from its own start, as makeblastdb
// reads a file that starts with it (`PD-LOSAT-NCBI-DEFECTS`, exception 7; `NcbiReads`), so the same
// cuts give the same bytes after a stream of 2,419 bytes and after one of 19,793, more than a read.
#[test]
fn bzip2_files_cut_short_give_what_makeblastdb_reads() {
    let blocks = fixture("compressed/cut_blocks.fa.bz2");
    let one = fixture("compressed/one_block.fa.bz2");
    let (blocks_plain, one_plain) = (bzip2_plain(&blocks), bzip2_plain(&one));
    assert_eq!(
        (blocks.len(), blocks_plain.len(), one.len(), one_plain.len()),
        (19_793, 960_182, 2_419, 8_415)
    );
    // The length of the cut stream, the plain bytes makeblastdb read from it.
    let cuts: [(&[u8], &[u8], usize, usize); 14] = [
        (&blocks, &blocks_plain, 2, 0),
        (&blocks, &blocks_plain, 4, 0),
        (&blocks, &blocks_plain, 7, 0),
        (&blocks, &blocks_plain, 2_032, 16_384),
        (&blocks, &blocks_plain, 4_024, 98_299),
        (&blocks, &blocks_plain, 5_969, 196_597),
        (&blocks, &blocks_plain, 8_069, 294_895),
        (&blocks, &blocks_plain, 9_050, 392_614),
        (&blocks, &blocks_plain, 10_034, 393_193),
        (&blocks, &blocks_plain, 19_783, 883_520),
        (&blocks, &blocks_plain, 19_784, 960_182),
        (&blocks, &blocks_plain, 19_793, 960_182),
        (&one, &one_plain, 2_409, 8_415),
        (&one, &one_plain, 2_419, 8_415),
    ];
    let befores: [(&[u8], &[u8]); 3] = [(b"", b""), (&one, &one_plain), (&blocks, &blocks_plain)];
    for (before, before_plain) in befores {
        for (stream, plain, len, given) in cuts {
            let file = [before, &stream[..len]].concat();
            let expected = [before_plain, &plain[..given]].concat();
            let what = format!(
                "a stream of {} bytes cut to {len}, after {} bytes",
                stream.len(),
                before.len()
            );
            // Buffers below a call's room take its output in parts, and pieces that end inside a
            // read give its input in parts (`Bzip2Call`).
            for size in [100, 8_192, 16_383, 16_384] {
                let read = read_by(Compression::Bzip2, &file, size);
                assert!(read == expected, "{what}, by {size}: {}", read.len());
            }
            for (piece, size) in [(1, 16_384), (7, 100), (2_032, 8_192), (5_000, 16_383)] {
                let read = stepped(Compression::Bzip2, &file, piece, size);
                assert!(
                    read == expected,
                    "{what}, pieces of {piece} by {size}: {}",
                    read.len()
                );
            }
            assert_eq!(checked(Compression::Bzip2, &file), Ok(expected), "{what}");
        }
    }
}

// Output past the push buffer for gzip (the other `.gz` cases are those of `tests::gzip`), an
// empty file pushed as empty pieces, and the error that a pushed inflater gives again after it
// failed.
#[test]
fn pushed_pieces_end_and_fail_as_the_reader_does() {
    let big = fasta(2, 2_000_000);
    let gz = super::test_data::gzip_members(&[&big, b">q3\nGG\n"]);
    assert_eq!(
        checked(Compression::Gzip, &gz),
        Ok([&big[..], b">q3\nGG\n"].concat())
    );
    for compression in Compression::ALL {
        let mut inflater = PushInflater::new(compression);
        inflater.push(b"", &mut |_| panic!("no bytes")).unwrap();
        let error = inflater.finish(&mut |_| panic!("no bytes")).unwrap_err();
        assert_eq!(
            (error.kind(), error.to_string()),
            (
                std::io::ErrorKind::UnexpectedEof,
                "the file is empty".to_string()
            ),
            "{compression:?}"
        );
        // Text of more than a bzip2 read (16 KiB, `NcbiReads`) and the 4 KiB of a gzip header
        // check, so that every format fails on the push.
        let text = fasta(1, 20_000);
        let mut inflater = PushInflater::new(compression);
        let first = inflater.push(&text, &mut |_| {}).unwrap_err();
        let again = inflater.push(b"more", &mut |_| {}).unwrap_err();
        assert_eq!(
            (again.kind(), again.to_string()),
            (first.kind(), first.to_string()),
            "{compression:?}"
        );
        let last = inflater.finish(&mut |_| {}).unwrap_err();
        assert_eq!(last.to_string(), first.to_string(), "{compression:?}");
        assert_eq!(
            Err((first.kind(), first.to_string())),
            read(compression, &text),
            "{compression:?}"
        );
    }
    // The piece sizes of the tests reach past the reader's 64 KiB blocks.
    assert_eq!(PIECES[5], 1 << 16);
    assert_eq!(
        pushed(Compression::Gzip, &gz, 1 << 16),
        read(Compression::Gzip, &gz)
    );
}

#[test]
fn zstd_frames_above_128_mib_window_are_refused_before_allocation() {
    let block_header = |kind: u32, size: u32| (1 | (kind << 1) | (size << 3)).to_le_bytes();
    let empty_raw = &block_header(0, 0)[..3];

    // Window_Descriptor 136 gives window log 27, i.e. 128 MiB (accepted).
    let at_limit = [
        &0xFD2F_B528u32.to_le_bytes()[..],
        &[0x00, 17 << 3],
        empty_raw,
    ]
    .concat();
    assert_eq!(checked(Compression::Zstd, &at_limit), Ok(Vec::new()));

    // Window_Descriptor 168 gives window log 31, i.e. 2 GiB (refused).
    let multi_seg_2gib = [
        &0xFD2F_B528u32.to_le_bytes()[..],
        &[0x00, 21 << 3],
        empty_raw,
    ]
    .concat();
    let multi_msg = words(checked(Compression::Zstd, &multi_seg_2gib));
    assert!(multi_msg.contains("134217728"), "{multi_msg}");

    // Single-segment frame with an 8-byte content size declaring 4 GiB (refused).
    let single_seg_4gib = [
        &0xFD2F_B528u32.to_le_bytes()[..],
        &[0xE0],
        &(1u64 << 32).to_le_bytes(),
        empty_raw,
    ]
    .concat();
    let single_msg = words(checked(Compression::Zstd, &single_seg_4gib));
    assert!(single_msg.contains("134217728"), "{single_msg}");
}

/// A block of the hand-made frames: raw bytes, or a run of one byte (RLE).
enum Block<'a> {
    Raw(&'a [u8]),
    Rle(u8, u32),
}

/// A frame with a Window_Descriptor (`window`; no Single_Segment_Flag), the Frame_Header_Descriptor
/// bits `flags`, a 4-byte Frame_Content_Size where `content_size` is given, no checksum, and
/// `blocks`, the last one marked last; with the bytes it holds. These are the frames of the probe
/// of makeblastdb 2.17.0 of 2026-12-22 (line RL4, item zstd-single-pass-window).
fn windowed_frame(
    flags: u8,
    window: u8,
    content_size: Option<u32>,
    blocks: &[Block],
) -> (Vec<u8>, Vec<u8>) {
    let mut frame = 0xFD2F_B528u32.to_le_bytes().to_vec();
    frame.push(flags | if content_size.is_some() { 0x80 } else { 0x00 });
    frame.push(window);
    if let Some(size) = content_size {
        frame.extend_from_slice(&size.to_le_bytes());
    }
    let mut content = Vec::new();
    for (i, block) in blocks.iter().enumerate() {
        let last = u32::from(i + 1 == blocks.len());
        let (kind, size, body): (u32, u32, &[u8]) = match block {
            Block::Raw(bytes) => (0, bytes.len() as u32, bytes),
            Block::Rle(byte, count) => (1, *count, std::slice::from_ref(byte)),
        };
        frame.extend_from_slice(&(last | (kind << 1) | (size << 3)).to_le_bytes()[..3]);
        frame.extend_from_slice(body);
        match block {
            Block::Raw(bytes) => content.extend_from_slice(bytes),
            Block::Rle(byte, count) => content.extend(std::iter::repeat_n(*byte, *count as usize)),
        }
    }
    (frame, content)
}

/// The probe's frame of one raw block that declares its content size (`windowed_frame`).
fn sized_frame(window: u8, content: &[u8]) -> Vec<u8> {
    windowed_frame(
        0,
        window,
        Some(content.len() as u32),
        &[Block::Raw(content)],
    )
    .0
}

/// The probe's record: `>name`, then `letters` letters ACGT... on one line.
fn record(name: &str, letters: usize) -> Vec<u8> {
    let mut text = format!(">{name}\n").into_bytes();
    text.extend(b"ACGT".iter().cycle().take(letters));
    text.push(b'\n');
    text
}

/// The zstd CLI's frame of one compressed block and a Content_Checksum (`zstd -3 --check`) of 4
/// records `>c0` .. `>c3` of `ACGTTGCA` 100 times, 3,220 bytes; with those bytes.
fn zstd_cli_frame() -> (Vec<u8>, Vec<u8>) {
    let hex = concat!(
        "28b52ffd0458150100903e63300a41434754544743410a3e",
        "6331323304042d1f81840437244a412aae2401b5245dfc"
    );
    let frame = (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect();
    let text = (0..4)
        .flat_map(|i| {
            [format!(">c{i}\n"), "ACGTTGCA".repeat(100), "\n".into()]
                .concat()
                .into_bytes()
        })
        .collect();
    (frame, text)
}

/// `frame` (`windowed_frame`, with a 4-byte Frame_Content_Size) with a 2-byte field in place of
/// that one, holding `field`: a content size of `field` and 256.
fn with_two_byte_size(frame: &[u8], field: u16) -> Vec<u8> {
    [
        &frame[..4],
        &[frame[4] & 0x3F | 0x40, frame[5]],
        &field.to_le_bytes(),
        &frame[10..],
    ]
    .concat()
}

/// A skippable frame (magic number 0x184D2A50) that holds `content`.
fn skippable_frame(content: &[u8]) -> Vec<u8> {
    [
        &0x184D_2A50u32.to_le_bytes()[..],
        &(content.len() as u32).to_le_bytes(),
        content,
    ]
    .concat()
}

// Window_Descriptor values: window log 20 (1 MiB), 28 (256 MiB), 31 (2 GiB) and 32 (4 GiB).
const WINDOW_LOG_20: u8 = 10 << 3;
const WINDOW_LOG_28: u8 = 18 << 3;
const WINDOW_LOG_31: u8 = 21 << 3;
const WINDOW_LOG_32: u8 = 22 << 3;

// LOSAT: a frame whose window is over 128 MiB is read as makeblastdb 2.17.0 reads it where it
// declares a Frame_Content_Size of at most 16 KiB and ends within 16 KiB of its start: libzstd's
// one pass (`ZSTD_ONE_PASS_LIMIT`). The probe's inputs, each built by makeblastdb with exit
// status 0 ("added 1 sequences"): A (window log 28, 105 bytes), B (window log 31), E (content
// size 16,384 from a frame of 25 bytes), G (a frame of 16,384 bytes), I (A's form, then a frame
// of window log 20, of which makeblastdb reads the first frame only, `PD-LOSAT-NCBI-DEFECTS`
// exception 7). LOSAT reads every frame by the same rule from the frame's own start: L (a frame
// of window log 20, then A's form; the zstd CLI also reads both), two such frames in a row, and
// one after a frame of more than 16 KiB or a skippable frame. Content sizes of 2 and 8 bytes, a
// size of 0, and a zstd CLI file (compressed blocks and a Content_Checksum) given a window of
// log 28 are read the same way.
#[test]
fn zstd_frames_with_a_large_window_are_read_in_one_pass() {
    let a = record("a1", 100);
    let frame_a = sized_frame(WINDOW_LOG_28, &a);
    assert_eq!(frame_a.len(), 118);
    assert_eq!(checked(Compression::Zstd, &frame_a), Ok(a.clone()));
    let frame_b = sized_frame(WINDOW_LOG_31, &a);
    assert_eq!(checked(Compression::Zstd, &frame_b), Ok(a.clone()));

    // E: a content size of exactly 16,384 bytes.
    let (frame_e, e) = windowed_frame(
        0,
        WINDOW_LOG_28,
        Some(16_384),
        &[
            Block::Raw(b">e1\n"),
            Block::Rle(b'A', 16_379),
            Block::Raw(b"\n"),
        ],
    );
    assert_eq!((frame_e.len(), e.len()), (25, 16_384));
    assert_eq!(checked(Compression::Zstd, &frame_e), Ok(e.clone()));

    // G: a frame of exactly 16,384 bytes (a header of 10 and a block of 3 + 16,371).
    let g = record("g1", 16_366);
    let frame_g = sized_frame(WINDOW_LOG_28, &g);
    assert_eq!(frame_g.len(), 16_384);
    assert_eq!(checked(Compression::Zstd, &frame_g), Ok(g));

    // I and L: a frame read in one pass before and after a frame of window log 20.
    let (i1, i2) = (record("i1", 100), record("i2", 100));
    let frame_i = [
        sized_frame(WINDOW_LOG_28, &i1),
        sized_frame(WINDOW_LOG_20, &i2),
    ]
    .concat();
    assert_eq!(frame_i.len(), 236);
    assert_eq!(
        checked(Compression::Zstd, &frame_i),
        Ok([&i1[..], &i2[..]].concat())
    );
    let frame_l = [
        sized_frame(WINDOW_LOG_20, &i1),
        sized_frame(WINDOW_LOG_28, &i2),
    ]
    .concat();
    assert_eq!(
        checked(Compression::Zstd, &frame_l),
        Ok([&i1[..], &i2[..]].concat())
    );
    // Two in a row (the second one's header right after the first's last block), and one after
    // a frame of 20,000 bytes and after a skippable frame.
    assert_eq!(
        checked(Compression::Zstd, &[&frame_a[..], &frame_b[..]].concat()),
        Ok([&a[..], &a[..]].concat())
    );
    let long = record("n1", 20_000);
    let skippable = skippable_frame(b"skip");
    assert_eq!(
        checked(
            Compression::Zstd,
            &[&sized_frame(WINDOW_LOG_20, &long)[..], &skippable, &frame_a].concat()
        ),
        Ok([&long[..], &a[..]].concat())
    );

    // A Frame_Content_Size of 2 bytes (the field gives the size less 256) and of 8 bytes, and a
    // size of 0 with an empty block. E's content size in a 2-byte field: 16,128 (the probe's T1,
    // "added 1 sequences"); one more is refused (below).
    let c = record("c1", 300);
    let four = sized_frame(WINDOW_LOG_28, &c);
    let two = with_two_byte_size(&four, (c.len() - 256) as u16);
    assert_eq!(checked(Compression::Zstd, &two), Ok(c.clone()));
    assert_eq!(
        checked(Compression::Zstd, &with_two_byte_size(&frame_e, 16_128)),
        Ok(e)
    );
    let eight = [
        &four[..4],
        &[0xC0, WINDOW_LOG_28],
        &(c.len() as u64).to_le_bytes(),
        &four[10..],
    ]
    .concat();
    assert_eq!(checked(Compression::Zstd, &eight), Ok(c));
    let (empty, _) = windowed_frame(0, WINDOW_LOG_28, Some(0), &[Block::Raw(b"")]);
    assert_eq!(checked(Compression::Zstd, &empty), Ok(Vec::new()));

    // The zstd CLI's frame (Single_Segment, a 2-byte content size, a checksum) with a
    // Window_Descriptor of log 28 in place of the flag.
    let cli = fixture("compressed/mask_nucl.fna.zst");
    assert_eq!(cli[4], 0x64);
    let windowed = [&cli[..4], &[0x44, WINDOW_LOG_28], &cli[5..]].concat();
    assert_eq!(
        checked(Compression::Zstd, &windowed),
        Ok(fixture("seqdb/mask_nucl.fna"))
    );
}

// LOSAT: a frame of a window over 128 MiB that makeblastdb 2.17.0 does not read in one pass is
// refused as before, with the window's words: the probe's C (no content size), F (a content size
// of 16,385, also in a 2-byte field) and H (a frame of 16,385 bytes), each exit status 6 in
// makeblastdb ("Frame requires too much memory for decoding"); window log 32 (libzstd's largest
// is 31); A cut short at every byte; a block of the reserved type. A frame read in one pass whose
// content is not its content size fails (the probe's K, makeblastdb "Corrupted block detected",
// exit status 6), as does the zstd CLI's frame of `prot.faa.zst` (no content size) with a window
// of log 28.
#[test]
fn zstd_frames_not_read_in_one_pass_keep_the_window_refusal() {
    let a = record("a1", 100);
    let refused = |bytes: &[u8], case: &str| {
        let said = words(checked(Compression::Zstd, bytes));
        assert!(said.contains("134217728"), "{case}: {said}");
    };
    refused(
        &windowed_frame(0, WINDOW_LOG_28, None, &[Block::Raw(&a)]).0,
        "C",
    );
    let (frame_f, _) = windowed_frame(
        0,
        WINDOW_LOG_28,
        Some(16_385),
        &[
            Block::Raw(b">f1\n"),
            Block::Rle(b'A', 16_380),
            Block::Raw(b"\n"),
        ],
    );
    assert_eq!(frame_f.len(), 25);
    refused(&frame_f, "F");
    // F's content size in a 2-byte field: 16,129, the size 16,385 (the probe's T2, exit status 6,
    // "Frame requires too much memory for decoding").
    refused(
        &with_two_byte_size(&frame_f, 16_129),
        "F, a 2-byte content size",
    );
    let frame_h = sized_frame(WINDOW_LOG_28, &record("h1", 16_367));
    assert_eq!(frame_h.len(), 16_385);
    refused(&frame_h, "H");
    refused(&sized_frame(WINDOW_LOG_32, &a), "window log 32");
    let frame_a = sized_frame(WINDOW_LOG_28, &a);
    for cut in 10..frame_a.len() {
        refused(&frame_a[..cut], &format!("A cut at {cut}"));
    }
    let mut reserved_block = frame_a.clone();
    reserved_block[10] |= 0x06;
    refused(&reserved_block, "a block of the reserved type");

    let frame_k = windowed_frame(0, WINDOW_LOG_28, Some(104), &[Block::Raw(&a)]).0;
    assert!(checked(Compression::Zstd, &frame_k).is_err(), "K");
    let cli = fixture("compressed/prot.faa.zst");
    assert_eq!(cli[4], 0x04);
    let windowed = [&cli[..5], &[WINDOW_LOG_28], &cli[6..]].concat();
    refused(&windowed, "prot.faa.zst, window log 28");
}

// LOSAT: a frame whose Frame_Header_Descriptor has the Reserved bit set is refused once its header
// is whole, whatever it declares after that bit, as libzstd refuses it before its window, its
// dictionary and its content size (`refuse_reserved_bit`): the probe's R1 (window log 20) and R2
// (window log 28), each exit status 6 in makeblastdb 2.17.0 ("Unsupported frame parameter",
// probe of 2026-12-22, line RL4, item zstd-single-pass-window), a single-segment frame, window
// log 32, a Dictionary_ID; the first frame or one after a frame or a skippable frame (makeblastdb
// reads the first frame only, `PD-LOSAT-NCBI-DEFECTS` exception 7; the zstd CLI refuses such a
// later frame too). R1 without the bit is read, and a header that the end of the file cuts short
// ends the data before it, the bit not looked at.
#[test]
fn zstd_frames_with_the_reserved_bit_set_are_refused() {
    const WORDS: &str = "a zstd frame's header has the Reserved bit set";
    let r = record("r1", 100);
    let sized = |flags: u8, window: u8| {
        windowed_frame(flags, window, Some(r.len() as u32), &[Block::Raw(&r)]).0
    };
    let r1 = sized(0x08, WINDOW_LOG_20);
    assert_eq!(r1.len(), 118);
    assert_eq!(&r1[..6], &[0x28, 0xB5, 0x2F, 0xFD, 0x88, WINDOW_LOG_20]);
    let r2 = sized(0x08, WINDOW_LOG_28);
    let single_segment = [&r1[..4], &[0x28 | 0x80], &r1[6..]].concat();
    let dictionary = [&r1[..4], &[0x08 | 0x01, WINDOW_LOG_20, 0x07], &r1[6..]].concat();
    let usual = sized(0, WINDOW_LOG_20);
    let skip = skippable_frame(b"skip");
    let cases = [
        ("R1", r1.clone()),
        ("R2", r2),
        ("single segment", single_segment),
        ("window log 32", sized(0x08, WINDOW_LOG_32)),
        ("a Dictionary_ID", dictionary),
        ("after a frame", [&usual[..], &r1].concat()),
        ("after a skippable frame", [&skip[..], &r1].concat()),
    ];
    for (case, bytes) in cases {
        assert_eq!(words(checked(Compression::Zstd, &bytes)), WORDS, "{case}");
    }
    assert_eq!(checked(Compression::Zstd, &usual), Ok(r.clone()));
    // libzstd reads the descriptor's bits once it holds the whole header: one cut short ends
    // the data (`frame_header_len`).
    for cut in 5..10 {
        assert_eq!(
            checked(Compression::Zstd, &r1[..cut]),
            Ok(Vec::new()),
            "R1 cut at {cut}"
        );
    }
}

// LOSAT: a `.zst` file whose frame does not begin with zstd's magic number is named by what it
// holds, in LOSAT's words in place of ruzstd's `BadMagicNumber(<decimal>)` (`wrong_magic`): a frame
// of zstd's formats v0.1 to v0.7, from before zstd 1.0, which LOSAT does not read; makeblastdb
// 2.17.0 reads v0.5, v0.6 and v0.7 (probe of 2026-12-22, line RL4, item zstd-legacy-frames) and
// refuses v0.1 to v0.4 (exit status 6, probe of 2026-12-22, item zstd-frame-refusals); the refusal
// reads the 4 bytes of the magic number only, v0.1's big-endian. Any other 4 bytes are given in
// hex: v0.1's magic number written little-endian, a plain FASTA file, 5 or more bytes after a
// frame (4 or fewer end the data: `frame_header_len`).
#[test]
fn zstd_files_with_another_magic_number_say_what_they_are() {
    let legacy = |magic: u32| {
        [
            &magic.to_le_bytes()[..],
            b"\x00\x00\x40\x00\x78>s1 legacy zstd probe\nACGT\n",
        ]
        .concat()
    };
    let v01 = 0xFD2F_B51Eu32.swap_bytes();
    assert_eq!(&legacy(v01)[..4], &[0xFD, 0x2F, 0xB5, 0x1E]);
    for (magic, version) in [
        (v01, 1),
        (0xFD2F_B522, 2),
        (0xFD2F_B523, 3),
        (0xFD2F_B524, 4),
        (0xFD2F_B525, 5),
        (0xFD2F_B526, 6),
        (0xFD2F_B527, 7),
    ] {
        assert_eq!(
            words(checked(Compression::Zstd, &legacy(magic))),
            format!(
                "a zstd frame of a format from before zstd 1.0 (v0.{version}), which LOSAT does not read"
            )
        );
    }
    let usual = sized_frame(WINDOW_LOG_20, &record("r1", 100));
    let cases: [(&[u8], &str); 3] = [
        (&legacy(0xFD2F_B51E), "1e b5 2f fd"),
        (b">r1\nACGT\n", "3e 72 31 0a"),
        (&[&usual[..], b"junk!"].concat(), "6a 75 6e 6b"),
    ];
    for (bytes, hex) in cases {
        assert_eq!(
            words(checked(Compression::Zstd, bytes)),
            format!(
                "the bytes {hex} stand where a zstd frame begins with its magic number 28 b5 2f fd"
            )
        );
    }
}

// A frame whose Frame_Content_Size field is there and gives 0 holds no byte: one that holds a
// record is refused with the words of any other content size that does not match the data
// (`ZstdFrames::check_frame`), with the field in 4 bytes (the probe's fcs0, without a checksum:
// makeblastdb 2.17.0 "Corrupted block detected", exit status 6, probe of 2026-12-22, line RL4,
// item zstd-frame-refusals; `zstd -d` "Data corruption detected") or in 8, and after a frame that
// is read. A frame without the field, and one whose field gives 0 that holds no byte, are read.
#[test]
fn zstd_frames_whose_content_size_gives_0_hold_no_byte() {
    let r = record("z1", 100);
    let (fcs0, _) = windowed_frame(0, WINDOW_LOG_20, Some(0), &[Block::Raw(&r)]);
    assert_eq!(&fcs0[4..10], &[0x80, WINDOW_LOG_20, 0, 0, 0, 0]);
    let fcs0_8 = [&fcs0[..4], &[0xC0, WINDOW_LOG_20], &[0; 8], &fcs0[10..]].concat();
    let usual = sized_frame(WINDOW_LOG_20, &record("u1", 100));
    let refused = format!(
        "a zstd frame holds {} bytes where its header gives 0",
        r.len()
    );
    for (case, bytes) in [
        ("a 4-byte field", fcs0.clone()),
        ("an 8-byte field", fcs0_8),
        ("after a frame", [&usual[..], &fcs0].concat()),
    ] {
        assert_eq!(words(checked(Compression::Zstd, &bytes)), refused, "{case}");
    }
    let no_field = windowed_frame(0, WINDOW_LOG_20, None, &[Block::Raw(&r)]).0;
    assert_eq!(checked(Compression::Zstd, &no_field), Ok(r.clone()));
    let empty = windowed_frame(0, WINDOW_LOG_20, Some(0), &[Block::Raw(b"")]).0;
    assert_eq!(checked(Compression::Zstd, &empty), Ok(Vec::new()));
}

// LOSAT's words for each fault that ruzstd finds (`invalid_zstd`), in place of the Debug text of
// ruzstd's error: a block of the reserved type or over 128 KiB; a frame that needs a dictionary;
// the largest Window_Descriptor, whose window ruzstd does not read at all, refused with the
// words of every window over 128 MiB. makeblastdb 2.17.0 refuses a frame with a Dictionary_ID
// ("Dictionary mismatch", exit status 6; probe of 2026-12-22, line RL4, item zstd-frame-refusals);
// LOSAT stops the build as for any file that is not zstd data. A file or a frame that ends inside
// the magic number, inside a frame's header (also a skippable frame's length) or after the header
// is no fault: the data ends there with the bytes before, as makeblastdb builds nothing from a
// first frame cut in its magic number or header, or a skippable frame cut in its length ("No
// sequences added", exit status 1; same probe), and builds what libzstd gave out of a frame cut
// in its blocks (`zstd_files_cut_short_give_what_makeblastdb_reads`): every cut of the zstd CLI's
// `mask_nucl.fna.zst` (a header of 7 bytes) gives a part of its text from the start.
#[test]
fn zstd_faults_are_said_in_losat_words() {
    let usual = sized_frame(WINDOW_LOG_20, &record("u1", 100));
    let r = record("d1", 100);
    let dictionary = [
        &0xFD2F_B528u32.to_le_bytes()[..],
        &[0x81, WINDOW_LOG_20, 0x07],
        &(r.len() as u32).to_le_bytes(),
        &(((r.len() as u32) << 3) | 1).to_le_bytes()[..3],
        &r,
    ]
    .concat();
    let mut largest_window = usual.clone();
    largest_window[5] = 0xFF;
    let u1 = record("u1", 100);
    let ends: [(&str, Vec<u8>, &[u8]); 6] = [
        ("3 bytes", b"ab\n".to_vec(), b""),
        ("a frame, then 2 bytes", [&usual[..], b"ab"].concat(), &u1),
        ("the magic number alone", usual[..4].to_vec(), b""),
        (
            "a frame, then a header cut in its content size",
            [
                &usual[..],
                &[0x28, 0xB5, 0x2F, 0xFD, 0x80, WINDOW_LOG_20, 0x69],
            ]
            .concat(),
            &u1,
        ),
        (
            "a skippable frame cut in its length",
            vec![0x50, 0x2A, 0x4D, 0x18, 0x04, 0x00],
            b"",
        ),
        ("a frame cut after its header", usual[..10].to_vec(), b""),
    ];
    for (case, bytes, given) in ends {
        assert_eq!(
            checked(Compression::Zstd, &bytes),
            Ok(given.to_vec()),
            "{case}"
        );
    }
    let cases: [(&str, Vec<u8>, String); 2] = [
        (
            "Dictionary_ID 7",
            dictionary,
            "a zstd frame needs a dictionary (Dictionary_ID 7), and LOSAT takes no zstd dictionary"
                .into(),
        ),
        (
            "Window_Descriptor 0xFF",
            largest_window,
            "Specified window_size is too big; Requested: 4123168604160, Max: 134217728".into(),
        ),
    ];
    for (case, bytes, said) in cases {
        assert_eq!(words(checked(Compression::Zstd, &bytes)), said, "{case}");
    }
    let cli = fixture("compressed/mask_nucl.fna.zst");
    let plain = fixture("seqdb/mask_nucl.fna");
    assert_eq!(frame_header_len(&cli), 7);
    // The file cut at every byte: libzstd decodes its one compressed block only whole, so a cut
    // before the block's end gives nothing and one in the Content_Checksum gives all of it, as
    // makeblastdb 2.17.0 builds the zstd CLI's frame cut there (`zstd_cli_frame`).
    for cut in 1..cli.len() {
        let given = read(Compression::Zstd, &cli[..cut]).unwrap();
        let whole = if cut >= cli.len() - 4 {
            &plain[..]
        } else {
            &[]
        };
        assert_eq!(given, whole, "cut at {cut}");
    }
}

// LOSAT: what follows a frame read in one pass is read from where that frame ends, as after a frame
// of the same bytes and a window of log 20, which is read block by block: a skippable frame of 4
// bytes, one that holds a frame, one whose bytes run past 16 KiB from the first frame's start;
// a frame read in one pass or block by block, one of 20,000 letters after them; the end of the
// file; a frame or a skippable frame cut short; bytes that are no frame. The first frame is A or
// one of 16,380 bytes, after which a skippable frame's header runs past 16 KiB. makeblastdb 2.17.0
// builds the first frame's database from such files and drops the rest (probe of 2026-12-22,
// line RL4, item zstd-single-pass-window, fix round 1: A, a skippable frame of 4 bytes, A2; A, a
// skippable frame of 4 bytes, a frame of window log 20, the frame of 20,000 letters; A, the
// skippable frame past 16 KiB, a frame of window log 20; the frame of 16,380 bytes, a skippable
// frame of 4 bytes, A2: each "added 1 sequences", the first frame's sequence); LOSAT reads every
// frame (`PD-LOSAT-NCBI-DEFECTS`, exception 7).
#[test]
fn zstd_frames_after_one_read_in_one_pass_are_read_from_its_end() {
    let (a, a2) = (record("a1", 100), record("a2", 100));
    let frame_a = sized_frame(WINDOW_LOG_28, &a);
    let frame_a2 = sized_frame(WINDOW_LOG_28, &a2);
    let usual_a2 = sized_frame(WINDOW_LOG_20, &a2);
    let long = record("n1", 20_000);
    let usual_long = sized_frame(WINDOW_LOG_20, &long);
    let skip4 = skippable_frame(b"skip");
    let x = sized_frame(WINDOW_LOG_20, &record("x9", 50));
    let holding_x = skippable_frame(&x);
    let mut past_edge = x.clone();
    past_edge.resize(16_400, 0);
    let past_edge = skippable_frame(&past_edge);
    assert!(frame_a.len() + 8 < 16_384 && frame_a.len() + past_edge.len() > 16_384);

    assert_eq!(
        checked(
            Compression::Zstd,
            &[&frame_a[..], &skip4, &frame_a2].concat()
        ),
        Ok([&a[..], &a2].concat())
    );
    assert_eq!(
        checked(
            Compression::Zstd,
            &[&frame_a[..], &skip4, &usual_a2, &usual_long].concat()
        ),
        Ok([&a[..], &a2, &long].concat())
    );
    assert_eq!(
        checked(
            Compression::Zstd,
            &[&frame_a[..], &past_edge, &usual_a2].concat()
        ),
        Ok([&a[..], &a2].concat())
    );

    let g = record("g1", 16_362);
    assert_eq!(sized_frame(WINDOW_LOG_28, &g).len(), 16_380);
    let tails = [
        Vec::new(),
        skip4.clone(),
        [&skip4[..], &frame_a2].concat(),
        [&skip4[..], &usual_a2, &usual_long].concat(),
        [&holding_x[..], &usual_a2].concat(),
        [&past_edge[..], &frame_a2].concat(),
        [&usual_long[..], &frame_a2].concat(),
        usual_a2[..usual_a2.len() - 1].to_vec(),
        frame_a2[..12].to_vec(),
        skip4[..10].to_vec(),
        b"junk".to_vec(),
    ];
    for content in [&a, &g] {
        let one_pass = sized_frame(WINDOW_LOG_28, content);
        let usual = sized_frame(WINDOW_LOG_20, content);
        for (i, tail) in tails.iter().enumerate() {
            assert_eq!(
                checked(Compression::Zstd, &[&one_pass[..], tail].concat()),
                checked(Compression::Zstd, &[&usual[..], tail].concat()),
                "a first frame of {} bytes, tail {i}",
                one_pass.len()
            );
        }
    }
}

/// The frames of the probes of makeblastdb 2.17.0 of 2026-12-23 (line RL4, item
/// zstd-cut-first-frame), each with its bytes and the cuts `(cut, given)` after which makeblastdb
/// built the database of the first `given` bytes of the frame's content (exit status 0), or
/// nothing ("No sequences added", exit status 1) where `given` is 0 (window log 20,
/// `zstd_files_cut_short_give_what_makeblastdb_reads`).
fn cut_frames() -> [((Vec<u8>, Vec<u8>), &'static [(usize, usize)]); 14] {
    let (a1, a2) = (record("a1", 100), record("a2", 100));
    let with_checksum =
        |(frame, content): (Vec<u8>, Vec<u8>)| ([&frame[..], &[1, 2, 3, 4]].concat(), content);
    let frame = |flags: u8, size: Option<u32>, blocks: &[Block]| {
        let built = windowed_frame(flags, WINDOW_LOG_20, size, blocks);
        if flags & 0x04 != 0 {
            with_checksum(built)
        } else {
            built
        }
    };
    let mut big = b">r\n".to_vec();
    big.extend(b"ACGT".iter().cycle().take(250_000));
    big.push(b'\n');
    let one = record("s1", 30_000);
    [
        (
            frame(0, None, &[Block::Raw(&a1), Block::Raw(&a2)]),
            &[
                (137, 125),
                (116, 105),
                (114, 105),
                (117, 105),
                (5, 0),
                (6, 0),
                (2, 0),
            ],
        ),
        (
            frame(
                0,
                None,
                &[
                    Block::Raw(b">s\nACGT"),
                    Block::Rle(b'A', 100),
                    Block::Raw(b"\n"),
                ],
            ),
            &[(19, 7), (20, 107)],
        ),
        (
            frame(
                0,
                None,
                &[
                    Block::Raw(b">s1\n"),
                    Block::Rle(b'A', 30_000),
                    Block::Raw(b"\n"),
                ],
            ),
            &[(17, 16_384), (18, 30_004)],
        ),
        (
            frame(
                0,
                None,
                &[
                    Block::Raw(b">s1\n"),
                    Block::Rle(b'A', 16_000),
                    Block::Raw(&[b'C'; 1000]),
                    Block::Raw(b"\n"),
                ],
            ),
            &[(520, 16_384)],
        ),
        (
            frame(
                0,
                None,
                &[
                    Block::Raw(b">s1\n"),
                    Block::Rle(b'A', 20_000),
                    Block::Rle(b'C', 12_000),
                    Block::Raw(&[b'G'; 1000]),
                    Block::Raw(b"\n"),
                ],
            ),
            &[(824, 32_767)],
        ),
        (
            frame(0x04, Some(210), &[Block::Raw(&a1), Block::Raw(&a2)]),
            &[(141, 125), (228, 210)],
        ),
        (
            frame(
                0x04,
                None,
                &[Block::Raw(b">s1\n"), Block::Rle(b'A', 30_000)],
            ),
            &[(17, 16_384)],
        ),
        (
            frame(
                0,
                None,
                &[
                    Block::Raw(&big[..120_000]),
                    Block::Raw(&big[120_000..240_000]),
                    Block::Raw(&big[240_000..]),
                ],
            ),
            &[
                (50_000, 49_991),
                (65_536, 65_524),
                (65_537, 65_528),
                (81_920, 81_907),
                (131_072, 131_056),
            ],
        ),
        (frame(0, None, &[Block::Raw(&a1)]), &[(29, 20), (8, 0)]),
        (
            frame(0x04, None, &[Block::Raw(&a1)]),
            &[(116, 105), (114, 105)],
        ),
        (frame(0, None, &[Block::Raw(&one)]), &[(20_009, 20_000)]),
        (frame(0x04, None, &[Block::Raw(&one)]), &[(30_016, 30_005)]),
        (zstd_cli_frame(), &[(45, 3220), (23, 0)]),
        // A frame of 3 compressed blocks and a Content_Checksum: cut at the end of the first
        // block, 1 and 2 bytes after it, inside the second block, at its end.
        (
            (fixture("compressed/blocks.fna.zst"), Vec::new()),
            &[
                (44_184, 16_384),
                (44_185, 131_072),
                (44_186, 131_072),
                (65_426, 131_072),
                (86_666, 147_455),
            ],
        ),
    ]
}

// LOSAT: a zstd file cut short gives the bytes from which makeblastdb 2.17.0 builds its database,
// those libzstd gave out before the end of the file (`StreamCalls`): the frames of `cut_frames`.
// libzstd decodes a raw block's content as far as the file holds it and every other unit only
// whole (a frame or block header, an RLE or compressed block, a Content_Checksum), and keeps back
// what the 16 KiB of room of a call of makeblastdb's stream could not take: an RLE block of
// 30,000 bytes that ends the file gives 16,384 of them; a cut after a unit's first byte makes the
// stream take all that libzstd holds. Frames of several blocks cut in their first block or a
// later one, and frames of one block (`ZstdFrames::calls`); the zstd CLI's frame of one
// compressed block and a Content_Checksum (`zstd -3 --check`, 3,220 bytes of text), and its frame
// of 3 compressed blocks (`zstd -3`, 364,512 bytes of text, read whole as its checksum says), of
// which a cut gives 114,688 or 114,689 bytes less than the blocks before it hold. Files of 2 and 4
// bytes that are no magic number, and zstd's magic number alone, give nothing; 5 such bytes are
// refused.
#[test]
fn zstd_files_cut_short_give_what_makeblastdb_reads() {
    for ((frame, content), cuts) in cut_frames() {
        // The frames whole, but those given a Content_Checksum of 01 02 03 04, never read here.
        let content = if content.is_empty() {
            checked(Compression::Zstd, &frame).unwrap()
        } else {
            content
        };
        if !frame.ends_with(&[1, 2, 3, 4]) {
            assert_eq!(checked(Compression::Zstd, &frame), Ok(content.clone()));
        }
        for &(cut, given) in cuts {
            assert_eq!(
                checked(Compression::Zstd, &frame[..cut]),
                Ok(content[..given].to_vec()),
                "cut at {cut} of {} bytes",
                frame.len()
            );
        }
    }
    let blocks = checked(Compression::Zstd, &fixture("compressed/blocks.fna.zst")).unwrap();
    assert_eq!(blocks.len(), 364_512);
    assert!(blocks.starts_with(b">c0\n") && blocks.ends_with(b"\n"));
    for bytes in [&b"ju"[..], b"junk", &0xFD2F_B528u32.to_le_bytes()] {
        assert_eq!(checked(Compression::Zstd, bytes), Ok(Vec::new()));
    }
    assert!(checked(Compression::Zstd, b"junk!").is_err());
}

/// A Block_Header: the block's type `kind` (0 raw, 1 RLE, 2 compressed), its Block_Size and its
/// Last_Block flag.
fn header_of_block(kind: u32, size: u32, last: bool) -> [u8; 3] {
    let [low, middle, high, _] = ((size << 3) | (kind << 1) | u32::from(last)).to_le_bytes();
    [low, middle, high]
}

// LOSAT: a zstd file cut short is refused where libzstd refuses it before the end of the file, as
// makeblastdb 2.17.0 stops on it (exit status 6), and gives what makeblastdb builds otherwise
// (exit status 0). Probes of 2026-12-24 (line RL4, item zstd-cut-first-frame, review 1), a record
// of 211 bytes: a raw block of 2,000 bytes in a frame of window log 10 (1 KiB), cut after 100 of
// them ("Corrupted block detected": a block larger than the window), and one of 1,000 bytes (96
// letters); a content size of 300 in a field of 2 or 4 bytes and a whole last raw block of 211
// bytes whose Content_Checksum is cut after 2 bytes ("Corrupted block detected"), and a content
// size of 211 (206 letters); a content size of 300, a raw block of 200 bytes and a last one cut
// after 150 ("Destination buffer is too small"), and a content size of 400 (347 letters); a frame
// of window log 10, a content size of 140,000 and 150 raw blocks of 1,000 bytes cut 500 bytes into
// the last, whose 149,500 bytes are more than the window, the content size included in libzstd's
// buffer of 133,184 bytes (149,497 letters). An RLE block of 200,000 bytes, more than any block
// holds, after a raw block, the file ending after its header (`block_len`): the raw block's 105
// bytes, as makeblastdb gives (probe of 2026-12-25, line RL4, fix round 1,
// work/v021/zstd-block-limits-probe x_rle200k_inframe_cut). Each also as a later frame, after a
// frame of 114 bytes (`StreamCalls`).
#[test]
fn zstd_files_cut_short_that_libzstd_refuses_are_refused() {
    let magic = 0xFD2F_B528u32.to_le_bytes();
    let rec = record("a1", 206);
    assert_eq!(rec.len(), 211);
    let mut text = b">r\n".to_vec();
    text.extend(b"ACGT".iter().cycle().take(400_000));
    let raw_cut = |declared: u32| {
        [
            &magic[..],
            &[0x00, 0x00],
            &header_of_block(0, declared, false),
            &rec[..100],
        ]
        .concat()
    };
    let checksum_cut = |frame: (Vec<u8>, Vec<u8>)| [&frame.0[..], &[1, 2]].concat();
    let sized = |size: u32| windowed_frame(0x04, WINDOW_LOG_20, Some(size), &[Block::Raw(&rec)]);
    let over = |size: u16| {
        let frame = windowed_frame(
            0,
            WINDOW_LOG_20,
            Some(0),
            &[Block::Raw(&text[..200]), Block::Raw(&text[200..400])],
        );
        with_two_byte_size(&frame.0, size - 256)[..364].to_vec()
    };
    let wrap: Vec<Vec<u8>> = (0..150)
        .map(|i| text[i * 1000..(i + 1) * 1000].to_vec())
        .collect();
    let wrap: Vec<Block> = wrap.iter().map(|bytes| Block::Raw(bytes)).collect();
    let wrap = windowed_frame(0, 0x00, Some(140_000), &wrap).0[..149_960].to_vec();
    let rle = windowed_frame(
        0,
        WINDOW_LOG_20,
        None,
        &[Block::Raw(&record("a1", 100)), Block::Rle(b'A', 200_000)],
    )
    .0;
    let refused = [
        (
            raw_cut(2000),
            "a zstd block's header gives 2000 bytes, more than the 1024 a block holds",
        ),
        (
            checksum_cut((with_two_byte_size(&sized(0).0, 300 - 256), Vec::new())),
            "a zstd frame holds 211 bytes where its header gives 300",
        ),
        (
            checksum_cut(sized(300)),
            "a zstd frame holds 211 bytes where its header gives 300",
        ),
        (
            over(300),
            "a zstd frame holds 350 bytes where its header gives 300",
        ),
    ];
    let given = [
        (raw_cut(1000), rec[..100].to_vec()),
        (checksum_cut(sized(211)), rec.clone()),
        (over(400), text[..350].to_vec()),
        (wrap, text[..149_500].to_vec()),
        (rle[..rle.len() - 1].to_vec(), record("a1", 100)),
    ];
    let frame_a1 = windowed_frame(0, WINDOW_LOG_20, None, &[Block::Raw(&record("a1", 100))]);
    for (before, before_content) in [(Vec::new(), Vec::new()), frame_a1] {
        for (bytes, said) in &refused {
            let bytes = [&before[..], bytes].concat();
            assert_eq!(words(checked(Compression::Zstd, &bytes)), *said);
            assert!(zstd_words(said), "{said}");
        }
        for (bytes, content) in &given {
            assert_eq!(
                checked(Compression::Zstd, &[&before[..], bytes].concat()),
                Ok([&before_content[..], content].concat()),
                "{} bytes after {} bytes",
                bytes.len(),
                before.len()
            );
        }
    }
}

// LOSAT: a block whose content is larger than its frame's largest block (its window, a
// Single_Segment frame's content size) is refused at its header where libzstd does not read the
// frame in one pass, whole or cut short, and read where it does (`BlockLimit`). The probe's inputs
// (2026-12-25, line RL4, item zstd-cut-first-frame, fix round 1; work/v021/zstd-block-limits-probe,
// makeblastdb 2.17.0): a frame of window log 10 (1 KiB) without a content size, a raw block of 105
// bytes and a compressed block of 1,027 bytes, Raw_Literals only, that decodes to 1,024
// (s_lit1027, exit status 6), with a content size of 1,129 (p_lit1027, exit status 0, 100 and
// 1,019 letters); a Single_Segment frame of content size 1,024 holding that block alone
// (ss_lit1027, exit status 0, 1,019 letters), with an empty last block whose byte is cut off
// (ss_lit1027_tailcut, 6), with empty blocks to 16,382 bytes (ss_lit1027_pad16382, 0) and to 16,385
// (ss_lit1027_pad16385, 6); a raw block of 1,999 bytes after the 105, whole and cut 500 bytes in,
// in a frame of window log 10 (s_raw2k, s_raw2k_cut, 6), and cut with a content size of 2,104
// (p_raw2k_cut, 6); controls of a block of 1,024 bytes and a compressed one of 1,003 that decodes
// to 1,000 (s_raw1024_ctl, s_lit1003_ctl, 0: 100 and 1,019, 100 and 995 letters). A Single_Segment
// frame's largest block is its content size, also under the 1 KiB that every other frame's holds
// (`BlockMax`): probes of 2026-12-25 (line RL4, ad-RL4-133, item zstd-cut-first-frame, fix round 1;
// work/v021/zstd-cut-first-frame/probe_t1, makeblastdb 2.17.0) of a Single_Segment frame of content
// size 100 holding a compressed block of 103 bytes that decodes to 100: alone (t1_ss100_lit103_ctl,
// exit status 0, 95 letters), with empty blocks to 16,384 bytes (t1_ss100_lit103_pad16384_ctl, 0),
// and refused (exit status 6) with an empty last block whose byte is cut off
// (t1_ss100_lit103_tailcut), cut 50 bytes into the block (t1_ss100_lit103_cut), with empty blocks
// to 16,387 bytes (t1_ss100_lit103_pad16387) and after empty blocks, its header within the first
// 16 KiB and its end past them (t1_ss100_late_lit103). Probes of 2026-12-27 (item
// zstd-block-size-over-window) of p_lit1027 with empty blocks after it: to 16,383 bytes (exit
// status 0), to 16,386 and with an empty last block whose byte is cut off (6); and (rv2/probe) of
// a compressed block of 4 bytes, one literal 2,000 times and no sequence, in a frame of window log
// 10: without a content size, after the 105 bytes and alone (t_run_stream, t_run_only, 6), its last
// byte cut off (t_run_cut, 0, the 105 bytes), with a content size of 2,105 (t_run_onepass, 0) and
// with empty blocks to more than 16 KiB (t_run_pad, 6). Each also as a later frame, after a frame
// of 114 bytes, read from its own start (`StreamCalls`).
#[test]
fn zstd_blocks_over_their_frames_largest_are_refused_outside_one_pass() {
    let magic = 0xFD2F_B528u32.to_le_bytes();
    let frame = |header: &[u8], blocks: &[(u32, &[u8])]| {
        let mut frame = [&magic[..], header].concat();
        for (i, (kind, body)) in blocks.iter().enumerate() {
            frame.extend_from_slice(&header_of_block(
                *kind,
                body.len() as u32,
                i + 1 == blocks.len(),
            ));
            frame.extend_from_slice(body);
        }
        frame
    };
    let lit = |text: &[u8]| {
        let n = text.len();
        [&[0x04 | ((n as u8 & 0xF) << 4), (n >> 4) as u8], text, &[0]].concat()
    };
    let a1 = record("a1", 100);
    let l1 = record("l1", 1019);
    let lb = lit(&l1);
    assert_eq!((a1.len(), l1.len(), lb.len()), (105, 1024, 1027));
    let r2 = record("r2", 1994);
    let w10 = [0x00, 0x00];
    let w10_sized = |size: u16| [&[0x40, 0x00][..], &(size - 256).to_le_bytes()].concat();
    let single = [&[0x60][..], &(1024u16 - 256).to_le_bytes()].concat();
    let padded = |empty: usize| {
        let blocks: Vec<(u32, &[u8])> = std::iter::once((2, &lb[..]))
            .chain(std::iter::repeat_n((0, &[][..]), empty))
            .collect();
        frame(&single, &blocks)
    };
    let s_raw2k = frame(&w10, &[(0, &a1), (0, &r2)]);
    let p_raw2k = frame(&w10_sized(2104), &[(0, &a1), (0, &r2)]);
    let tailcut = frame(&single, &[(2, &lb), (0, &[])]);
    let (pad16382, pad16385) = (padded(5115), padded(5116));
    assert_eq!((pad16382.len(), pad16385.len()), (16_382, 16_385));
    // A Single_Segment frame of content size 100 and a block of 103 bytes that decodes to 100.
    let l100 = record("l1", 95);
    let lb100 = lit(&l100);
    assert_eq!((l100.len(), lb100.len()), (100, 103));
    let single100 = [0x20, 100];
    let empty: &[u8] = &[];
    let ss100 = |before: usize, after: usize| {
        let blocks: Vec<(u32, &[u8])> = std::iter::repeat_n((0, empty), before)
            .chain(std::iter::once((2, &lb100[..])))
            .chain(std::iter::repeat_n((0, empty), after))
            .collect();
        frame(&single100, &blocks)
    };
    let tailcut100 = ss100(0, 1);
    let (pad16384, pad16387, late16387) = (ss100(0, 5424), ss100(0, 5425), ss100(5425, 0));
    assert_eq!(
        (pad16384.len(), pad16387.len(), late16387.len()),
        (16_384, 16_387, 16_387)
    );
    let sized_lit1027 = |after: usize| {
        let blocks: Vec<(u32, &[u8])> = [(0, &a1[..]), (2, &lb[..])]
            .into_iter()
            .chain(std::iter::repeat_n((0, empty), after))
            .collect();
        frame(&w10_sized(1129), &blocks)
    };
    let sized_tailcut = sized_lit1027(1).split_last().unwrap().1.to_vec();
    let (sized16383, sized16386) = (sized_lit1027(5079), sized_lit1027(5080));
    assert_eq!((sized16383.len(), sized16386.len()), (16_383, 16_386));
    let says = |size: usize, max: usize| {
        format!("a zstd block's header gives {size} bytes, more than the {max} a block holds")
    };
    // RLE_Literals (2,000 of `A`) and no sequence.
    let run = [0x05, (2000 >> 4) as u8, b'A', 0];
    let sized_run = |after: usize| {
        let blocks: Vec<(u32, &[u8])> = [(0, &a1[..]), (2, &run[..])]
            .into_iter()
            .chain(std::iter::repeat_n((0, empty), after))
            .collect();
        frame(&w10_sized(2105), &blocks)
    };
    let s_run = frame(&w10, &[(0, &a1), (2, &run)]);
    let damaged = "a zstd block's data is damaged".to_string();
    let refused = [
        (s_run.clone(), damaged.clone()),
        (frame(&w10, &[(2, &run)]), damaged.clone()),
        (sized_run(5460), damaged),
        (frame(&w10, &[(0, &a1), (2, &lb)]), says(1027, 1024)),
        (tailcut[..tailcut.len() - 1].to_vec(), says(1027, 1024)),
        (pad16385, says(1027, 1024)),
        (s_raw2k.clone(), says(1999, 1024)),
        (s_raw2k[..6 + 3 + 105 + 3 + 500].to_vec(), says(1999, 1024)),
        (p_raw2k[..8 + 3 + 105 + 3 + 500].to_vec(), says(1999, 1024)),
        (sized_tailcut, says(1027, 1024)),
        (sized16386, says(1027, 1024)),
        (tailcut100[..tailcut100.len() - 1].to_vec(), says(103, 100)),
        (ss100(0, 0)[..6 + 3 + 50].to_vec(), says(103, 100)),
        (pad16387, says(103, 100)),
        (late16387, says(103, 100)),
    ];
    let given = [
        (sized_run(0), [&a1[..], &[b'A'; 2000]].concat()),
        (s_run[..s_run.len() - 1].to_vec(), a1.clone()),
        (sized_lit1027(0), [&a1[..], &l1].concat()),
        (sized16383, [&a1[..], &l1].concat()),
        (frame(&single, &[(2, &lb)]), l1.clone()),
        (pad16382, l1.clone()),
        (ss100(0, 0), l100.clone()),
        (pad16384, l100.clone()),
        (
            frame(&w10, &[(0, &a1), (0, &record("k1", 1019))]),
            [a1.clone(), record("k1", 1019)].concat(),
        ),
        (
            frame(&w10, &[(0, &a1), (2, &lit(&record("l1", 995)))]),
            [a1.clone(), record("l1", 995)].concat(),
        ),
    ];
    let frame_a1 = windowed_frame(0, WINDOW_LOG_20, None, &[Block::Raw(&record("a1", 100))]);
    for (before, before_content) in [(Vec::new(), Vec::new()), frame_a1] {
        for (bytes, said) in &refused {
            let bytes = [&before[..], bytes].concat();
            assert_eq!(
                words(checked(Compression::Zstd, &bytes)),
                *said,
                "{} bytes",
                bytes.len()
            );
            assert!(zstd_words(said), "{said}");
        }
        for (bytes, content) in &given {
            assert_eq!(
                checked(Compression::Zstd, &[&before[..], bytes].concat()),
                Ok([&before_content[..], content].concat()),
                "{} bytes after {} bytes",
                bytes.len(),
                before.len()
            );
        }
    }
}

// LOSAT: a frame whose content is larger than its window is read as makeblastdb 2.17.0 reads it
// where libzstd reads it in one pass, whatever its blocks hold (`reads_in_one_pass`). The probe's
// inputs (2026-12-25, line RL4; work/v021/zstd-block-limits-probe), window log 10 (1 KiB), a
// content size of at most 16 KiB, exit status 0 in makeblastdb: a raw block of 1,999 bytes
// (p_raw2k), an RLE block of 2,000 and of 15,000 (p_rle2k, p_rle15k), a frame padded with empty
// blocks to 16,384 bytes (q_raw2k_pad16384); and (probes of 2026-12-26, item
// zstd-block-size-over-window) a compressed block of 2,003 bytes that decodes to 2,000 (o_lit2k)
// and the zstd CLI's block of 28 bytes that decodes to 3,220, with its checksum (o_cli3220). Where
// libzstd streams the frame, exit status 6: the padded frame of 16,387 bytes (q_raw2k_pad16387) and
// content sizes over 16 KiB (p_raw2k_over16k, p_rle20k), and p_rle2k without its last byte
// (o_rle2k_tailcut); cut before its RLE block's byte, p_rle2k gives the bytes before that block
// (o_rle2k_cut, exit status 0). A match offset of 2,500 in the same window is read in one pass too
// (rv2/probe t_offset, exit status 0). Each also after a frame of 114 bytes (L_p_raw2k), read from
// its own start.
#[test]
fn zstd_frames_with_a_block_over_their_window_are_read_in_one_pass() {
    const WINDOW_LOG_10: u8 = 0;
    let sized = |blocks: &[Block]| {
        let size = windowed_frame(0, WINDOW_LOG_10, None, blocks).1.len();
        windowed_frame(0, WINDOW_LOG_10, Some(size as u32), blocks)
    };
    let a1 = record("a1", 100);
    let lead = [&a1[..], b">r3\nACGT"].concat();
    let run = |count| {
        sized(&[
            Block::Raw(&lead),
            Block::Rle(b'A', count),
            Block::Raw(b"\n"),
        ])
    };
    let r2 = record("r2", 1995);
    let padded = |empty: usize| {
        let mut blocks = vec![Block::Raw(&a1), Block::Raw(&r2)];
        blocks.extend((0..empty).map(|_| Block::Raw(b"")));
        let (frame, content) = sized(&blocks);
        (
            with_two_byte_size(&frame, (content.len() - 256) as u16),
            content,
        )
    };
    let (pad16384, pad16387) = (padded(4755), padded(4756));
    assert_eq!((pad16384.0.len(), pad16387.0.len()), (16_384, 16_387));

    // A block of 2,000 literals, and the zstd CLI's frame with a window of 1 KiB in place of its
    // own.
    let l2 = record("l2", 1995);
    let body = [&[0x04, (2000 >> 4) as u8][..], &l2, &[0]].concat();
    let mut lit2k = sized(&[Block::Raw(&a1), Block::Raw(&l2)]);
    lit2k.0.truncate(10 + 3 + 105);
    lit2k.0.extend_from_slice(&header_of_block(2, 2003, true));
    lit2k.0.extend_from_slice(&body);
    let (cli, cli_text) = zstd_cli_frame();
    assert_eq!((cli[4], cli_text.len()), (0x04, 3220));
    let cli = [
        &cli[..4],
        &[0x44, WINDOW_LOG_10],
        &(3220u16 - 256).to_le_bytes(),
        &cli[6..],
    ]
    .concat();

    // 3 raw blocks of 1,000 bytes, then a compressed one: 5 literals and one sequence, each code in
    // RLE mode, of offset 2,500 (code 11 and 455) and length 30.
    let w1 = record("w1", 2996);
    let text = &w1[..3000];
    let mut offset = sized(&[
        Block::Raw(&text[..1000]),
        Block::Raw(&text[1000..2000]),
        Block::Raw(&text[2000..]),
        Block::Raw(&[b'A'; 35]),
        Block::Raw(b"\n"),
    ]);
    let at = 10 + 3 * 1003;
    let block = [&[5u8 << 3][..], b"ACGTA", &[1, 0x54, 5, 11, 27, 0xC7, 0x09]].concat();
    let header = header_of_block(2, block.len() as u32, false);
    offset
        .0
        .splice(at..at + 38, header.into_iter().chain(block));
    offset.1 = [text, b"ACGTA", &text[505..535], b"\n"].concat();

    let rle2k_tailcut = run(2000).0.split_last().unwrap().1.to_vec();
    let raw2k = sized(&[Block::Raw(&a1), Block::Raw(&record("r2", 1994))]);
    let rle2k = run(2000);
    let given = [
        raw2k,
        (rle2k.0[..10 + 3 + lead.len() + 3].to_vec(), lead.clone()),
        rle2k,
        run(15_000),
        pad16384,
        lit2k,
        offset,
        (cli, cli_text),
    ];
    let over16k = sized(&[
        Block::Raw(&a1),
        Block::Raw(&record("r2", 1994)),
        Block::Raw(&record("r5", 14_995)),
    ]);
    let refused = [pad16387.0, over16k.0, run(20_000).0, rle2k_tailcut];
    let frame_a1 = windowed_frame(0, WINDOW_LOG_20, None, &[Block::Raw(&a1)]);
    for (before, before_content) in [(Vec::new(), Vec::new()), frame_a1] {
        for (bytes, content) in &given {
            assert_eq!(
                checked(Compression::Zstd, &[&before[..], bytes].concat()),
                Ok([&before_content[..], content].concat()),
                "{} bytes after {} bytes",
                bytes.len(),
                before.len()
            );
        }
        for bytes in &refused {
            let said = words(checked(Compression::Zstd, &[&before[..], bytes].concat()));
            assert!(zstd_words(&said), "{} bytes: {said}", bytes.len());
        }
        // The next frame starts where the one read in one pass ends.
        let next = [&before[..], &given[0].0, &given[2].0].concat();
        assert_eq!(
            checked(Compression::Zstd, &next),
            Ok([&before_content[..], &given[0].1, &given[2].1].concat())
        );
    }
    // Blocks that the window holds, cut at every byte: such a frame is streamed after
    // `ZstdState::OnePass` and gives a raw block as far as it is there and the RLE block with its
    // byte (rv2/probe c_*, 17 of the cuts).
    let blocks = [
        Block::Raw(&w1[..1000]),
        Block::Rle(b'A', 900),
        Block::Raw(&w1[1000..1900]),
    ];
    let (whole, content) = sized(&blocks);
    for cut in 10..whole.len() {
        let there = cut - 10;
        let given = there.saturating_sub(3).min(1000)
            + if there > 1006 { 900 } else { 0 }
            + there.saturating_sub(1010);
        assert_eq!(
            checked(Compression::Zstd, &whole[..cut]),
            Ok(content[..given].to_vec()),
            "cut at {cut}"
        );
    }
}

// LOSAT: a later zstd frame cut short, after one or more whole frames, gives the bytes of the
// frames before it, then those of the cut frame that a first frame of its bytes gives
// (`cut_frames`): makeblastdb reads no later frame and builds the first frame's database
// (`PD-LOSAT-NCBI-DEFECTS`, exception 7, LOSAT reads every frame), and LOSAT reads a later one as
// makeblastdb reads a file that starts with it (`StreamCalls`), as it reads one in one pass
// (`ZSTD_ONE_PASS_LIMIT`). After a frame of 114 bytes, after it and a frame of 114 more, after it
// and a skippable frame of 4 bytes, after a frame of no byte. makeblastdb 2.17.0 builds only the
// first frame's 16,362 letters from a frame of 16,380 bytes and window log 28 followed by a frame
// of 100 letters of that window, and the 100 letters from that second frame alone, read in one
// pass (probe of 2026-12-24, line RL4, item zstd-cut-first-frame, fix round 1); LOSAT reads both.
#[test]
fn later_zstd_frames_cut_short_give_what_a_first_frame_gives_from_their_start() {
    let raw = |blocks: &[Block]| windowed_frame(0, WINDOW_LOG_20, None, blocks).0;
    let (a1, a2) = (record("a1", 100), record("a2", 100));
    let frame_a1 = raw(&[Block::Raw(&a1)]);
    assert_eq!(frame_a1.len(), 114);
    let frame_a2 = raw(&[Block::Raw(&a2)]);
    let befores = [
        (frame_a1.clone(), a1.clone()),
        ([&frame_a1[..], &frame_a2].concat(), [&a1[..], &a2].concat()),
        (
            [&frame_a1[..], &skippable_frame(b"skip")].concat(),
            a1.clone(),
        ),
        (raw(&[Block::Raw(b"")]), Vec::new()),
    ];
    for ((frame, content), cuts) in cut_frames() {
        let content = checked(Compression::Zstd, &frame).unwrap_or(content);
        for (before, before_content) in &befores {
            for &(cut, given) in cuts {
                assert_eq!(
                    checked(Compression::Zstd, &[&before[..], &frame[..cut]].concat()),
                    Ok([&before_content[..], &content[..given]].concat()),
                    "cut at {cut} of {} bytes after {} bytes",
                    frame.len(),
                    before.len()
                );
            }
        }
    }
    let g1 = record("g1", 16_362);
    let first = sized_frame(WINDOW_LOG_28, &g1);
    assert_eq!(first.len(), 16_380);
    assert_eq!(
        checked(
            Compression::Zstd,
            &[&first[..], &sized_frame(WINDOW_LOG_28, &a2)].concat()
        ),
        Ok([&g1[..], &a2].concat())
    );
}
