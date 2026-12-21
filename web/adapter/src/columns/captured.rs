//! The record columns that this thread emitted (`emit::EMITTED`), for the adapter's own tests: the
//! frames of stream 15 checked against the frame rules of docs/web/abi_v2.md §5, joined by field,
//! and an answer's records rendered as the JSON of ABI version 20 (`"records":[…]`), which the
//! tests compare with the records that the answers gave before version 21.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use super::*;
use crate::emit::EMITTED;

/// The frames of stream 15 that this thread emitted since the last call, in order; the frames of
/// other streams stay.
pub fn take_frames() -> Vec<Vec<u8>> {
    EMITTED.with(|emitted| {
        let mut emitted = emitted.borrow_mut();
        let (columns, rest): (Vec<_>, Vec<_>) = std::mem::take(&mut *emitted)
            .into_iter()
            .partition(|(stream, _)| *stream == STREAM_RECORD_COLUMNS);
        *emitted = rest;
        columns.into_iter().map(|(_, frame)| frame).collect()
    })
}

/// The columns of the frames that this thread emitted since the last call, each frame checked:
/// a field number of input 0 or 1 and a known column, values in it, at most `CHUNK` bytes (but for
/// one ID alone), IDs in UTF-8 each ending with LF, numbers whole float64 values. Panics otherwise.
pub fn take() -> Captured {
    let mut fields: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
    for frame in take_frames() {
        assert!(frame.len() > HEADER, "a frame without values: {frame:?}");
        let field = u32::from_le_bytes(frame[..HEADER].try_into().unwrap());
        let values = &frame[HEADER..];
        assert!(field / INPUT_FIELDS <= 1, "field {field} of no input");
        match field % INPUT_FIELDS {
            IDS | SHOWN_IDS => {
                assert_eq!(
                    values.last(),
                    Some(&b'\n'),
                    "field {field}: a frame of whole IDs"
                );
                let ids = values.iter().filter(|&&byte| byte == b'\n').count();
                assert!(
                    frame.len() <= CHUNK || ids == 1,
                    "field {field}: a frame over CHUNK"
                );
                assert!(
                    std::str::from_utf8(values).is_ok(),
                    "field {field}: not UTF-8"
                );
            }
            COUNT_LETTERS => assert!(frame.len() <= CHUNK, "field {field}: a frame over CHUNK"),
            LENGTHS | HEADER_OFFSETS | SEQUENCE_OFFSETS | END_OFFSETS | COUNT_ENDS
            | COUNT_VALUES => {
                assert!(frame.len() <= CHUNK, "field {field}: a frame over CHUNK");
                assert_eq!(values.len() % 8, 0, "field {field}: part of a float64");
            }
            column => panic!("field {field}: unknown column {column}"),
        }
        fields.entry(field).or_default().extend_from_slice(values);
    }
    Captured { fields }
}

/// `store::register`, its answer with the records of its columns as version 20 gave them on stream
/// 2 (`Captured::register_json`), for the tests that state the records in that form. The frames of
/// stream 15 that this thread emitted before the call are dropped, and those of the call taken,
/// whether it fails or not.
pub fn register(
    program: &str,
    role: u32,
    data_loaders: bool,
    parse_deflines: bool,
    bytes: &[u8],
) -> Result<(u32, String), String> {
    take_frames();
    let registered = crate::store::register(program, role, data_loaders, parse_deflines, bytes);
    let columns = take();
    let (handle, answer) = registered?;
    Ok((handle, columns.register_json(&answer)))
}

/// `store::register_inputs`, its answer with the records of both inputs as version 20 gave them
/// (`Captured::inputs_json`), as `register` does.
pub fn register_inputs(
    words: &[&str],
    query: &[u8],
    subject: &[u8],
) -> Result<(u32, u32, String), String> {
    take_frames();
    let registered = crate::store::register_inputs(words, query, subject);
    let columns = take();
    let (query, subject, answer) = registered?;
    Ok((query, subject, columns.inputs_json(&answer)))
}

/// The columns of an answer, by field.
#[derive(Debug)]
pub struct Captured {
    fields: BTreeMap<u32, Vec<u8>>,
}

impl Captured {
    /// The fields that have values.
    pub fn fields(&self) -> Vec<u32> {
        self.fields.keys().copied().collect()
    }

    fn field(&self, input: u32, column: u32) -> &[u8] {
        self.fields
            .get(&(input * INPUT_FIELDS + column))
            .map_or(&[], Vec::as_slice)
    }

    /// The IDs of an ID column.
    pub fn ids(&self, input: u32, column: u32) -> Vec<String> {
        let text = std::str::from_utf8(self.field(input, column)).unwrap();
        let mut ids: Vec<String> = text.split('\n').map(str::to_string).collect();
        assert_eq!(ids.pop().as_deref(), Some(""));
        ids
    }

    /// The values of a column of numbers, each an integer below 2^53.
    pub fn numbers(&self, input: u32, column: u32) -> Vec<u64> {
        self.field(input, column)
            .chunks_exact(8)
            .map(|value| {
                let value = f64::from_le_bytes(value.try_into().unwrap());
                assert!(
                    (0.0..9_007_199_254_740_992.0).contains(&value) && value.fract() == 0.0,
                    "{value} is not an integer below 2^53"
                );
                value as u64
            })
            .collect()
    }

    /// The bytes of a column of bytes.
    pub fn bytes(&self, input: u32, column: u32) -> &[u8] {
        self.field(input, column)
    }

    /// `answer` (the JSON of stream 2) with each `"record_count":N` replaced by the records of the
    /// inputs `inputs` in turn, `"records":[…]`, each written by `record`; the IDs number `N`.
    fn records(
        &self,
        answer: &str,
        inputs: &[u32],
        mut record: impl FnMut(u32, usize, &mut String),
    ) -> String {
        const KEY: &str = "\"record_count\":";
        let (mut out, mut rest) = (String::new(), answer);
        for &input in inputs {
            let at = rest
                .find(KEY)
                .unwrap_or_else(|| panic!("no record_count: {answer}"));
            out.push_str(&rest[..at]);
            rest = &rest[at + KEY.len()..];
            let digits = rest.find(|c: char| !c.is_ascii_digit()).unwrap();
            let count: usize = rest[..digits].parse().unwrap();
            rest = &rest[digits..];
            assert_eq!(
                self.ids(input, IDS).len(),
                count,
                "the IDs of input {input}"
            );
            out.push_str("\"records\":[");
            for index in 0..count {
                if index > 0 {
                    out.push(',');
                }
                record(input, index, &mut out);
            }
            out.push(']');
        }
        assert!(!rest.contains(KEY), "an input too many: {answer}");
        out.push_str(rest);
        out
    }

    /// The *scan* answer `answer` with its records as version 20 wrote them, each record's
    /// `index`, `id`, offsets, `length` and `residue_counts` (a printable ASCII letter, 0x21 to
    /// 0x7e, is its own key; another byte is `0xNN`). Checks that every column of input 0 has a
    /// value per record and the counts as many as the last count end.
    pub fn scan_json(&self, answer: &str) -> String {
        let ids = self.ids(0, IDS);
        let columns = [
            LENGTHS,
            HEADER_OFFSETS,
            SEQUENCE_OFFSETS,
            END_OFFSETS,
            COUNT_ENDS,
        ]
        .map(|column| self.numbers(0, column));
        for column in &columns {
            assert_eq!(column.len(), ids.len(), "a value per record");
        }
        let [lengths, headers, sequences, ends, count_ends] = columns;
        let (letters, values) = (self.bytes(0, COUNT_LETTERS), self.numbers(0, COUNT_VALUES));
        let counts = count_ends.last().map_or(0, |&end| end as usize);
        assert_eq!((letters.len(), values.len()), (counts, counts));
        assert!(self.fields().iter().all(|&field| field < SHOWN_IDS));
        self.records(answer, &[0], |_, index, out| {
            let _ = write!(out, "{{\"index\":{index},\"id\":");
            crate::json::string(out, &ids[index]);
            let _ = write!(
                out,
                ",\"header_offset\":{},\"sequence_offset\":{},\"end_offset\":{},\"length\":{}",
                headers[index], sequences[index], ends[index], lengths[index]
            );
            out.push_str(",\"residue_counts\":{");
            let from = index.checked_sub(1).map_or(0, |at| count_ends[at] as usize);
            let to = count_ends[index] as usize;
            for at in from..to {
                if at > from {
                    out.push(',');
                    assert!(letters[at - 1] < letters[at], "letters in byte order");
                }
                assert_ne!(values[at], 0, "a count is never 0");
                let byte = letters[at];
                let key = if (0x21..=0x7e).contains(&byte) {
                    (byte as char).to_string()
                } else {
                    format!("0x{byte:02x}")
                };
                crate::json::string(out, &key);
                let _ = write!(out, ":{}", values[at]);
            }
            out.push_str("}}");
        })
    }

    /// The *register* answer `answer` (of input 0) with its records as version 20 wrote them,
    /// each record's `index`, `id` and `length`.
    pub fn register_json(&self, answer: &str) -> String {
        assert!(self.fields().iter().all(|&field| field <= LENGTHS));
        self.input_records(answer, &[0], false)
    }

    /// The *inputs* answer `answer` with the records of each input that is not null as version 20
    /// wrote them, each record's `index`, `id`, `length` and `shown_id` (null past the records
    /// that the engine read).
    pub fn inputs_json(&self, answer: &str) -> String {
        let inputs: Vec<u32> = [
            (0, !answer.starts_with("{\"query\":null")),
            (1, !answer.ends_with("\"subject\":null}")),
        ]
        .into_iter()
        .filter_map(|(input, given)| given.then_some(input))
        .collect();
        assert!(self.fields().iter().all(|&field| {
            inputs.contains(&(field / INPUT_FIELDS))
                && [IDS, LENGTHS, SHOWN_IDS].contains(&(field % INPUT_FIELDS))
        }));
        self.input_records(answer, &inputs, true)
    }

    fn input_records(&self, answer: &str, inputs: &[u32], shown: bool) -> String {
        let columns: Vec<_> = (0..=1)
            .map(|input| {
                let ids = self.ids(input, IDS);
                let lengths = self.numbers(input, LENGTHS);
                let shown_ids = self.ids(input, SHOWN_IDS);
                assert_eq!(lengths.len(), ids.len(), "a length per record");
                assert!(shown_ids.len() <= ids.len(), "a shown ID per record read");
                (ids, lengths, shown_ids)
            })
            .collect();
        self.records(answer, inputs, |input, index, out| {
            let (ids, lengths, shown_ids) = &columns[input as usize];
            let _ = write!(out, "{{\"index\":{index},\"id\":");
            crate::json::string(out, &ids[index]);
            let _ = write!(out, ",\"length\":{}", lengths[index]);
            if shown {
                out.push_str(",\"shown_id\":");
                match shown_ids.get(index) {
                    Some(id) => crate::json::string(out, id),
                    None => out.push_str("null"),
                }
            }
            out.push('}');
        })
    }
}
