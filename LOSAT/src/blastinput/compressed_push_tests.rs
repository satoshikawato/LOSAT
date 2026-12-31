//! The pushed inflater (`PushInflater`, LOSAT Web's) against the command line's reader
//! (`Compression::decoder`) on zstd and bzip2 files: whole, damaged, cut short at every byte, with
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
    content_size_bytes, frame_header_len, BlockLimit, Compression, PushInflater, Whole, ZstdFrames,
    CUT_SHORT, ZSTD_CONTENT_SIZE_FIELD,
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

/// The check that `bytes` is refused as cut short, by the reader and in pieces of every size.
fn refused_as_cut(compression: Compression, bytes: &[u8], case: &str) {
    assert_eq!(
        checked(compression, bytes),
        Err((std::io::ErrorKind::UnexpectedEof, CUT_SHORT.to_string())),
        "{case}"
    );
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
    // Skippable frames alone.
    for content in [&b""[..], b"abc"] {
        assert_eq!(
            checked(Compression::Zstd, &skippable_frame(content)),
            Ok(Vec::new())
        );
    }
    // Fewer than 4 bytes that begin no frame, alone and after a frame, are refused as a magic
    // number cut short, more as another magic number. Text, an empty file.
    for tail in [&b"\n"[..], b"ju", b"\0\0\0"] {
        refused_as_cut(Compression::Zstd, tail, "a tail alone");
        refused_as_cut(Compression::Zstd, &[&nucl[..], tail].concat(), "a tail");
    }
    for tail in [&b"junk"[..], b"junk!"] {
        let said = words(checked(Compression::Zstd, &[&nucl[..], tail].concat()));
        assert!(said.starts_with("the bytes 6a 75 6e 6b stand"), "{said}");
    }
    assert!(checked(Compression::Zstd, b">q1\nACGT\n").is_err());
    assert_eq!(words(checked(Compression::Zstd, b"")), "the file is empty");
    // Frames written here: Single_Segment, a 1-byte content size, then one block.
    let frame =
        |size: u8, block: &[u8]| [&0xFD2F_B528u32.to_le_bytes()[..], &[0x20, size], block].concat();
    let block_header = |kind: u32, size: u32| (1 | (kind << 1) | (size << 3)).to_le_bytes();
    let rle = frame(10, &[&block_header(1, 10)[..3], b"A"].concat());
    assert_eq!(checked(Compression::Zstd, &rle), Ok(vec![b'A'; 10]));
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
        core.gather(block, &mut taken, |unit| ANY_BLOCK.unit_len(unit, false)),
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

/// The limit of a frame that libzstd may still read in one pass, however long its blocks are:
/// `BlockLimit::unit_len` then gives each block the length that ruzstd reads.
const ANY_BLOCK: BlockLimit = BlockLimit {
    room: usize::MAX,
    ..BlockLimit::NONE
};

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

// `frame_header_len` and `BlockLimit::unit_len` against what ruzstd 0.9.1 reads: every
// Frame_Header_Descriptor value, with Window_Descriptor, Dictionary_ID and Frame_Content_Size
// bytes of several values; skippable and wrong magic numbers; blocks of each type, last or not,
// in frames with and without a Content_Checksum and with a window of 2 MiB or 1 KiB, of sizes
// around 0, 1 KiB, 128 KiB and up to 2^21 - 1. A unit that ruzstd decodes is as long as the
// length says, one it refuses was not read past that length (a header refused from its 3 bytes
// is 3 bytes long), every shorter prefix asks for more bytes, and one byte short the unit waits
// for input and does not decode.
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
    // A wrong magic number, which ruzstd refuses from its 4 bytes, is a unit of those.
    for (magic, read) in [(0x184D_2A50u32, 8), (0x184D_2A5F, 8), (0x1234_5678, 4)] {
        let unit = [&magic.to_le_bytes()[..], &[9; 20]].concat();
        let want = frame_header_len(&unit);
        let mut rest: &[u8] = &unit;
        let _ = FrameDecoder::new().reset(&mut rest);
        assert_eq!(unit.len() - rest.len(), read, "magic {magic:#x}");
        assert_eq!(want, read, "magic {magic:#x}");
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
                        let len = |unit: &[u8]| ANY_BLOCK.unit_len(unit, checksum);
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
                            assert_eq!((decoded, used, want), (false, 3, 3), "{case}");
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
/// `wrong_magic`, `ZstdFrames::check_frame`, `refuse_reserved_bit`, `cut_short`), with its
/// numbers in decimal and its bytes in hex: never the Debug text of an error.
fn zstd_words(words: &str) -> bool {
    const FIXED: [&str; 6] = [
        CUT_SHORT,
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
// 1: 100 000-byte blocks) whole and damaged, bytes after the last stream, text, an empty
// file.
#[test]
fn bzip2_pieces_inflate_as_the_reader_reads() {
    let parts: [&[u8]; 3] = [b">q1\nACGT\n", b"", b">q2\nTTTT\n"];
    let small = bzip2_streams(&parts);
    assert_eq!(
        checked(Compression::Bzip2, &small),
        Ok(b">q1\nACGT\n>q2\nTTTT\n".to_vec())
    );
    let text = fasta(4, 60_000);
    let blocks = bzip2_level(&[&text, b">q3\nGG\n"], 1);
    assert_eq!(
        checked(Compression::Bzip2, &blocks),
        Ok([&text[..], b">q3\nGG\n"].concat())
    );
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
    // Bytes after the last stream: another magic number fails the read, a beginning of a stream's
    // header is a stream cut short.
    for tail in [&b"junk"[..], b"\n"] {
        assert!(checked(Compression::Bzip2, &[&small[..], tail].concat()).is_err());
    }
    for tail in [&b"B"[..], b"BZh9"] {
        refused_as_cut(Compression::Bzip2, &[&small[..], tail].concat(), "a tail");
    }
    assert!(checked(Compression::Bzip2, b">q1\nACGT\n").is_err());
    assert_eq!(words(checked(Compression::Bzip2, b"")), "the file is empty");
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
        // Text of more than the 4 KiB of a gzip header check, so that every format fails on the
        // push.
        let text = fasta(1, 5_000);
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
// is 31); a block of the reserved type. A frame read in one pass whose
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
    let mut reserved_block = sized_frame(WINDOW_LOG_28, &a);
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
// is refused as cut short, the bit not looked at.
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
    for cut in 5..10 {
        refused_as_cut(Compression::Zstd, &r1[..cut], &format!("R1 cut at {cut}"));
    }
}

// LOSAT: a `.zst` file whose frame does not begin with zstd's magic number is named by what it
// holds, in LOSAT's words in place of ruzstd's `BadMagicNumber(<decimal>)` (`wrong_magic`): a frame
// of zstd's formats v0.1 to v0.7, from before zstd 1.0, which LOSAT does not read; makeblastdb
// 2.17.0 reads v0.5, v0.6 and v0.7 (probe of 2026-12-22, line RL4, item zstd-legacy-frames) and
// refuses v0.1 to v0.4 (exit status 6, probe of 2026-12-22, item zstd-frame-refusals); the refusal
// reads the 4 bytes of the magic number only, v0.1's big-endian. Any other 4 bytes are given in
// hex: v0.1's magic number written little-endian, a plain FASTA file, 4 bytes after a frame.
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
        (&[&usual[..], b"junk"].concat(), "6a 75 6e 6b"),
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
// LOSAT stops the build as for any file that is not zstd data.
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
        frame_a2.clone(),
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

/// A Block_Header: the block's type `kind` (0 raw, 1 RLE, 2 compressed), its Block_Size and its
/// Last_Block flag.
fn header_of_block(kind: u32, size: u32, last: bool) -> [u8; 3] {
    let [low, middle, high, _] = ((size << 3) | (kind << 1) | u32::from(last)).to_le_bytes();
    [low, middle, high]
}

// LOSAT: a block whose content is larger than its frame's largest block (its window, a
// Single_Segment frame's content size) is refused at its header where libzstd does not read the
// frame in one pass, and read where it does (`BlockLimit`). The probe's inputs (2026-12-25, line
// RL4, item zstd-cut-first-frame, fix round 1; work/v021/zstd-block-limits-probe, makeblastdb
// 2.17.0): a frame of window log 10 (1 KiB) without a content size, a raw block of 105 bytes and a
// compressed block of 1,027 bytes, Raw_Literals only, that decodes to 1,024 (s_lit1027, exit
// status 6), with a content size of 1,129 (p_lit1027, exit status 0, 100 and 1,019 letters); a
// Single_Segment frame of content size 1,024 holding that block alone (ss_lit1027, exit status 0,
// 1,019 letters), with empty blocks to 16,382 bytes (ss_lit1027_pad16382, 0) and to 16,385
// (ss_lit1027_pad16385, 6); a raw block of 1,999 bytes after the 105 in a frame of window log 10
// (s_raw2k, 6); controls of a block of 1,024 bytes and a compressed one of 1,003 that decodes to
// 1,000 (s_raw1024_ctl, s_lit1003_ctl, 0: 100 and 1,019, 100 and 995 letters). A Single_Segment
// frame's largest block is its content size, also under the 1 KiB that every other frame's holds
// (`BlockMax`): probes of 2026-12-25 (line RL4, ad-RL4-133, item zstd-cut-first-frame, fix round 1;
// work/v021/zstd-cut-first-frame/probe_t1, makeblastdb 2.17.0) of a Single_Segment frame of content
// size 100 holding a compressed block of 103 bytes that decodes to 100: alone (t1_ss100_lit103_ctl,
// exit status 0, 95 letters), with empty blocks to 16,384 bytes (t1_ss100_lit103_pad16384_ctl, 0),
// and refused (exit status 6) with empty blocks to 16,387 bytes (t1_ss100_lit103_pad16387) and
// after empty blocks, its header within the first 16 KiB and its end past them
// (t1_ss100_late_lit103). Probes of 2026-12-27 (item zstd-block-size-over-window) of p_lit1027 with
// empty blocks after it: to 16,383 bytes (exit status 0) and to 16,386 (6); and (rv2/probe) of a
// compressed block of 4 bytes, one literal 2,000 times and no sequence, in a frame of window log
// 10: without a content size, after the 105 bytes and alone (t_run_stream, t_run_only, 6), with a
// content size of 2,105 (t_run_onepass, 0) and with empty blocks to more than 16 KiB (t_run_pad,
// 6). Each also as a later frame, after a frame of 114 bytes, read from its own start.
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
        (s_run, damaged.clone()),
        (frame(&w10, &[(2, &run)]), damaged.clone()),
        (frame(&w10, &[(2, &run), (0, b"\n")]), damaged.clone()),
        (sized_run(5460), damaged),
        (frame(&w10, &[(0, &a1), (2, &lb)]), says(1027, 1024)),
        (pad16385, says(1027, 1024)),
        (s_raw2k, says(1999, 1024)),
        (sized16386, says(1027, 1024)),
        (pad16387, says(103, 100)),
        (late16387, says(103, 100)),
    ];
    let given = [
        (sized_run(0), [&a1[..], &[b'A'; 2000]].concat()),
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
// content sizes over 16 KiB (p_raw2k_over16k, p_rle20k). A match offset of 2,500 in the same window
// is read in one pass too (rv2/probe t_offset, exit status 0). Each also after a frame of 114 bytes
// (L_p_raw2k), read from its own start.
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

    let raw2k = sized(&[Block::Raw(&a1), Block::Raw(&record("r2", 1994))]);
    let given = [
        raw2k,
        run(2000),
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
    let refused = [pad16387.0, over16k.0, run(20_000).0];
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
        let next = [&before[..], &given[0].0, &given[1].0].concat();
        assert_eq!(
            checked(Compression::Zstd, &next),
            Ok([&before_content[..], &given[0].1, &given[1].1].concat())
        );
    }
}

/// `frame`, which has no Content_Checksum, with the one of its content, by ruzstd's own hash.
fn with_checksum(frame: &[u8]) -> Vec<u8> {
    use ruzstd::decoding::{BlockDecodingStrategy, FrameDecoder};
    let mut frame = [frame, &[0; 4]].concat();
    frame[4] |= 0x04;
    let mut decoder = FrameDecoder::new();
    let mut rest = &frame[..];
    decoder.reset(&mut rest).unwrap();
    decoder
        .decode_blocks(&mut rest, BlockDecodingStrategy::All)
        .unwrap();
    std::io::copy(&mut decoder, &mut std::io::sink()).unwrap();
    let checksum = decoder.get_calculated_checksum().unwrap();
    let at = frame.len() - 4;
    frame[at..].copy_from_slice(&checksum.to_le_bytes());
    frame
}

// NCBI reference (598d8ae6): c++/src/util/compress/api/bzip2.cpp:858-872
// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:1000-1016
// LOSAT: a `.bz2` or `.zst` file that ends inside a stream or frame is refused, wherever the end
// falls, in the first one or a later one, by the reader and by the pushed inflater (`cut_short`);
// makeblastdb builds a database of the bytes before the end (`PD-LOSAT-NCBI-DEFECTS`, exception 7).
// Every length from 1 byte to one less than the whole of each file: one that ends with a stream, a
// frame or a skippable frame is a whole file. The units: bzip2 streams of one block, of two and
// of none; zstd frames of a raw, an RLE and a compressed block, with and without a content size and
// a checksum; one of more than its window, whose first bytes are given out before its end; frames
// read in one pass (windows of 256 MiB and of 1 KiB); the zstd CLI's files, one of them of five
// compressed blocks; skippable frames.
#[test]
fn a_file_cut_short_anywhere_is_refused() {
    let mut two_blocks = Vec::new();
    let mut encoder = bzip2::write::BzEncoder::new(&mut two_blocks, bzip2::Compression::new(1));
    encoder.write_all(b">b1\nACGT\n").unwrap();
    encoder.flush().unwrap();
    encoder.write_all(b">b2\nTTTT\n").unwrap();
    encoder.finish().unwrap();
    const BLOCK_MAGIC: u64 = 0x3141_5926_5359;
    let blocks = (0..=two_blocks.len() * 8 - 48)
        .filter(|&at| {
            (at..at + 48).fold(0, |bits, bit| {
                bits << 1 | u64::from(two_blocks[bit / 8] >> (7 - bit % 8) & 1)
            }) == BLOCK_MAGIC
        })
        .count();
    assert_eq!(blocks, 2);
    let streams = [
        (two_blocks, b">b1\nACGT\n>b2\nTTTT\n".to_vec()),
        (bzip2_level(&[b">b3\nGG\n"], 1), b">b3\nGG\n".to_vec()),
        (bzip2_level(&[b""], 1), Vec::new()),
        (bzip2_level(&[b">b4\nCC\n"], 9), b">b4\nCC\n".to_vec()),
    ];

    // A raw block, an RLE block and the zstd CLI's compressed block, the last.
    let (cli, cli_text) = zstd_cli_frame();
    let compressed = &cli[6..cli.len() - 4];
    let mixed = |window: u8, sized: bool| {
        let raw = [Block::Raw(b">m1\nACGT\n>m2\n"), Block::Rle(b'A', 50)];
        let text = [
            &windowed_frame(0, window, None, &raw).1[..],
            b"\n",
            &cli_text,
        ]
        .concat();
        let blocks = [&raw[0], &raw[1], &Block::Raw(b"\n")];
        let mut frame = windowed_frame(0, window, sized.then_some(text.len() as u32), &[]).0;
        for block in blocks {
            // A block of `windowed_frame` is its frame's last.
            let mut block = windowed_frame(0, window, None, std::slice::from_ref(block)).0;
            block[6] &= !1;
            frame.extend_from_slice(&block[6..]);
        }
        frame.extend_from_slice(compressed);
        (frame, text)
    };
    let w1 = record("w1", 1500);
    let streamed = windowed_frame(
        0,
        0,
        None,
        &[
            Block::Raw(&w1[..600]),
            Block::Raw(&w1[600..1200]),
            Block::Raw(&w1[1200..]),
        ],
    );
    let mut frames = vec![(skippable_frame(b"skip"), Vec::new())];
    for (window, sized) in [
        (WINDOW_LOG_20, false),
        (WINDOW_LOG_20, true),
        (WINDOW_LOG_28, true),
        (0, true),
    ] {
        let (frame, text) = mixed(window, sized);
        if window != WINDOW_LOG_28 {
            // ruzstd, which `with_checksum` runs, does not read a window over 128 MiB.
            let usual = mixed(WINDOW_LOG_20, sized).0;
            let checksum = with_checksum(&usual);
            let mut checked = [&frame[..], &checksum[checksum.len() - 4..]].concat();
            checked[4] |= 0x04;
            frames.push((checked, text.clone()));
        }
        frames.push((frame, text));
    }
    frames.extend([
        streamed,
        (skippable_frame(b""), Vec::new()),
        (cli.clone(), cli_text.clone()),
        (
            fixture("compressed/mask_nucl.fna.zst"),
            fixture("seqdb/mask_nucl.fna"),
        ),
        (
            fixture("compressed/prot.faa.zst"),
            fixture("seqdb/prot.faa"),
        ),
        (
            fixture("compressed/blocks.fna.zst"),
            fixture("db_search/bnqloc_q.fna"),
        ),
    ]);

    for (compression, units) in [
        (Compression::Bzip2, &streams[..]),
        (Compression::Zstd, &frames[..]),
    ] {
        // Each unit as the first of a file, all of them in one file.
        for units in units.iter().map(std::slice::from_ref).chain([units]) {
            let (mut file, mut text) = (Vec::new(), Vec::new());
            for (unit, given) in units {
                let start = file.len();
                file.extend_from_slice(unit);
                for len in start.max(1)..file.len() {
                    if len == start {
                        assert_eq!(checked(compression, &file[..len]), Ok(text.clone()));
                    } else {
                        let case = format!("{compression:?}, {len} of {} bytes", file.len());
                        refused_as_cut(compression, &file[..len], &case);
                    }
                }
                text.extend_from_slice(given);
            }
            assert_eq!(checked(compression, &file), Ok(text));
        }
    }
}
