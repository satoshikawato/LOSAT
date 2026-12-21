//! The records of the *scan*, *register* and *inputs* answers as columns on stream 16
//! (`emit::STREAM_RECORD_COLUMNS`; docs/web/abi_v2.md §5, §9, version 22; line WPUB-DB-READ, item
//! WPUB-DBREAD-COLS, 2026-12-22). One writer serves the three answers: it writes each column from
//! the records that the engine holds, through one buffer of `CHUNK` bytes, so that no answer is
//! held whole in the engine's memory. The buffer grows past `CHUNK` only for a frame of IDs that
//! holds one ID alone, which may be longer.

use crate::emit::{self, CHUNK, STREAM_RECORD_COLUMNS};

#[cfg(not(target_arch = "wasm32"))]
pub mod captured;

/// Each record's ID, UTF-8, followed by LF.
pub const IDS: u32 = 0;
/// The letters that the reader stores for each record.
pub const LENGTHS: u32 = 1;
/// The *scan*'s offsets of each record.
pub const HEADER_OFFSETS: u32 = 2;
pub const SEQUENCE_OFFSETS: u32 = 3;
pub const END_OFFSETS: u32 = 4;
/// The number of letter counts of each record and every record before it (*scan*).
pub const COUNT_ENDS: u32 = 5;
/// The letter of each count, one byte, a record's in byte order (*scan*).
pub const COUNT_LETTERS: u32 = 6;
/// Each count (*scan*).
pub const COUNT_VALUES: u32 = 7;
/// The ID that the tabular outputs show for each record that the engine read (*inputs*), UTF-8,
/// followed by LF.
pub const SHOWN_IDS: u32 = 8;
/// The field numbers of one input: column `c` of input `n` is field `n * INPUT_FIELDS + c`. Input 0
/// is the input of `scan_end` or `register`, or the query of `register_inputs`; input 1 is the
/// subject of `register_inputs`.
pub const INPUT_FIELDS: u32 = 16;
/// The bytes of a frame's field number.
pub const HEADER: usize = 4;

/// The frames of the columns of one answer. Each column goes out in frames of whole values, a
/// frame as full as `CHUNK` allows, through one buffer that the writer keeps for every column.
#[derive(Default)]
pub struct ColumnWriter {
    frame: Vec<u8>,
}

impl ColumnWriter {
    pub fn new() -> Self {
        Self::default()
    }

    /// Column `column` of input `input`: each of `ids` followed by LF. A frame holds whole IDs; an
    /// ID longer than a frame goes alone in its frame. Fails for an ID that holds an LF, which the
    /// host would read as two IDs.
    pub fn ids<I: AsRef<str>>(
        &mut self,
        input: u32,
        column: u32,
        ids: impl IntoIterator<Item = I>,
    ) -> Result<(), String> {
        let field = input * INPUT_FIELDS + column;
        for (index, id) in ids.into_iter().enumerate() {
            let id = id.as_ref().as_bytes();
            if id.contains(&b'\n') {
                self.frame.clear();
                // Records are numbered from 1, as the host's messages number them.
                return Err(format!("the ID of record {} holds a line end", index + 1));
            }
            self.reserve(field, id.len() + 1);
            self.frame.extend_from_slice(id);
            self.frame.push(b'\n');
        }
        self.send();
        Ok(())
    }

    /// Column `column` of input `input`: `values`, each a float64, little-endian. Every value is
    /// an integer below 2^53 (an offset, a length or a count of an input in memory), which a
    /// float64 holds exactly.
    pub fn numbers(&mut self, input: u32, column: u32, values: impl IntoIterator<Item = u64>) {
        let field = input * INPUT_FIELDS + column;
        for value in values {
            debug_assert!(value < 1 << 53, "{value} is not exact as a float64");
            self.reserve(field, 8);
            self.frame.extend_from_slice(&(value as f64).to_le_bytes());
        }
        self.send();
    }

    /// Column `column` of input `input`: `values`, one byte each.
    pub fn bytes(&mut self, input: u32, column: u32, values: impl IntoIterator<Item = u8>) {
        let field = input * INPUT_FIELDS + column;
        for value in values {
            self.reserve(field, 1);
            self.frame.push(value);
        }
        self.send();
    }

    /// Makes room for a value of `len` bytes of `field`: sends the frame first when the value
    /// would take it past `CHUNK` and it holds a value already, and starts a frame.
    fn reserve(&mut self, field: u32, len: usize) {
        if self.frame.len() > HEADER && self.frame.len() + len > CHUNK {
            self.send();
        }
        if self.frame.is_empty() {
            self.frame.extend_from_slice(&field.to_le_bytes());
        }
    }

    /// Sends the frame if it holds a value: a column without values has no frame.
    fn send(&mut self) {
        if self.frame.len() > HEADER {
            emit::frame(STREAM_RECORD_COLUMNS, &self.frame);
        }
        self.frame.clear();
        // An ID longer than a frame grew the buffer: give that memory back.
        self.frame.shrink_to(CHUNK);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The frames that this thread emitted on stream 16 since the last call.
    fn frames() -> Vec<Vec<u8>> {
        captured::take_frames()
    }

    fn field(frame: &[u8]) -> u32 {
        u32::from_le_bytes(frame[..HEADER].try_into().unwrap())
    }

    // IDs over more than 1 MiB: every frame holds whole IDs and ends with an LF, at most `CHUNK`
    // bytes, as full as the next ID allows; an ID longer than a frame goes alone in its frame, and
    // one that just fits fills a frame of exactly `CHUNK`. Empty and non-ASCII IDs are kept.
    #[test]
    fn id_frames_hold_whole_ids_and_at_most_a_chunk() {
        frames();
        let mut ids: Vec<String> = (0..40_000)
            .map(|index| match index % 5 {
                0 => String::new(),
                1 => "\u{fffd}\u{0}é".repeat(index % 13),
                _ => format!("id{index}-{}", "x".repeat(index % 61)),
            })
            .collect();
        ids.insert(15_000, "L".repeat(CHUNK + 10));
        ids.insert(25_000, "F".repeat(CHUNK - HEADER - 1));
        ids.insert(25_001, "G".repeat(CHUNK - HEADER));
        let mut writer = ColumnWriter::new();
        writer.ids(1, SHOWN_IDS, &ids).unwrap();
        let frames = frames();
        assert!(frames.len() > 4, "{} frames", frames.len());
        let mut joined = Vec::new();
        for (at, frame) in frames.iter().enumerate() {
            assert_eq!(field(frame), 16 + 8, "the subject's shown IDs are field 24");
            let values = &frame[HEADER..];
            assert_eq!(
                values.last(),
                Some(&b'\n'),
                "frame {at} ends with an ID's LF"
            );
            let count = values.iter().filter(|&&byte| byte == b'\n').count();
            if frame.len() > CHUNK {
                assert_eq!(count, 1, "frame {at} over a chunk holds one ID");
            }
            // A frame ends only where the next ID would not fit.
            if let Some(next) = frames.get(at + 1) {
                let first = next[HEADER..]
                    .iter()
                    .position(|&byte| byte == b'\n')
                    .unwrap()
                    + 1;
                assert!(
                    frame.len() + first > CHUNK,
                    "frame {at} could hold the next ID"
                );
            }
            joined.extend_from_slice(values);
        }
        let exact = frames.iter().filter(|frame| frame.len() == CHUNK).count();
        assert!(
            exact >= 1,
            "the ID that just fits fills a frame of CHUNK bytes"
        );
        assert!(frames
            .iter()
            .any(|frame| frame.len() == HEADER + CHUNK + 11));
        assert!(frames.iter().any(|frame| frame.len() == CHUNK + 1));
        let mut back: Vec<&str> = std::str::from_utf8(&joined).unwrap().split('\n').collect();
        assert_eq!(back.pop(), Some(""));
        assert_eq!(back, ids);
        assert!(
            writer.frame.capacity() <= CHUNK,
            "the buffer gave back a long ID's memory"
        );
    }

    // Numbers and bytes over several frames: every frame at most `CHUNK` bytes, numbers whole
    // float64 values (a multiple of 8 bytes), each value exact up to 2^53 - 1.
    #[test]
    fn numeric_frames_hold_whole_values() {
        frames();
        let values: Vec<u64> = (0..300_000u64)
            .map(|index| match index % 3 {
                0 => index,
                1 => (1 << 53) - 1 - index,
                _ => u64::from(u32::MAX) + index,
            })
            .collect();
        let letters: Vec<u8> = (0..(2 * CHUNK + 77)).map(|index| index as u8).collect();
        let mut writer = ColumnWriter::new();
        writer.numbers(0, COUNT_VALUES, values.iter().copied());
        writer.bytes(1, COUNT_LETTERS, letters.iter().copied());
        let frames = frames();
        assert!(frames
            .iter()
            .all(|frame| frame.len() <= CHUNK && frame.len() > HEADER));
        let (counts, rest): (Vec<_>, Vec<_>) = frames
            .iter()
            .partition(|frame| field(frame) == COUNT_VALUES);
        assert!(rest.iter().all(|frame| field(frame) == 16 + COUNT_LETTERS));
        let mut numbers = Vec::new();
        for (at, frame) in counts.iter().enumerate() {
            assert_eq!((frame.len() - HEADER) % 8, 0, "whole float64 values");
            // A frame ends only where the next value would not fit.
            assert!(at + 1 == counts.len() || frame.len() + 8 > CHUNK);
            numbers.extend(
                frame[HEADER..]
                    .chunks_exact(8)
                    .map(|value| f64::from_le_bytes(value.try_into().unwrap()) as u64),
            );
        }
        assert_eq!(numbers, values);
        assert_eq!(rest.len(), 3);
        let bytes: Vec<u8> = rest
            .iter()
            .flat_map(|frame| frame[HEADER..].iter().copied())
            .collect();
        assert_eq!(bytes, letters);
    }

    // A column without values sends no frame; an ID that holds an LF fails the answer.
    #[test]
    fn empty_columns_send_nothing_and_an_id_with_a_line_end_fails() {
        frames();
        let mut writer = ColumnWriter::new();
        writer.ids(0, IDS, Vec::<String>::new()).unwrap();
        writer.numbers(0, LENGTHS, []);
        writer.bytes(1, COUNT_LETTERS, []);
        assert!(frames().is_empty());
        assert_eq!(
            writer.ids(0, IDS, ["a", "b\nc"]),
            Err("the ID of record 2 holds a line end".to_string())
        );
        assert!(frames().is_empty(), "the frame being filled is dropped");
        writer.ids(0, IDS, ["a"]).unwrap();
        assert_eq!(frames(), [b"\0\0\0\0a\n".to_vec()]);
    }
}
