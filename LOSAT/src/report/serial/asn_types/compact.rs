//! A value kept in a compact private form while nothing reads it: the bytes of a walk of its
//! nodes, the Seq-ids beside them shared with the value it was made of. `blast_formatter -archive`
//! keeps the Seq-aligns of a held XML2/JSON report this way from the end of their object to the
//! flush that makes their hits (`blast_formatter::structured`), where they are expanded into
//! values again and read as the archive's own.
//!
//! No NCBI counterpart: NCBI keeps the `CSeq_align` objects themselves (their `CRef<>`s in the held
//! report). The form is LOSAT's and never leaves the process; an expanded value equals the value
//! it was made of (`Value`'s equality), Seq-ids included (the same `Arc`s).

use super::{Encoding, TextRun, Value};
use crate::seqid::ParsedSeqId;
use std::sync::Arc;

/// A value in the compact form (`compact`, `expand`).
#[derive(Debug)]
pub(crate) struct CompactValue {
    /// The nodes in pre-order: a tag byte each, then what the node holds (numbers as variable
    /// length integers, zigzag for signed ones; a REAL as its 8 bytes; strings and octets after
    /// their length; a SEQUENCE's member positions before the members).
    bytes: Box<[u8]>,
    /// The Seq-ids of the `Value::SeqId` nodes, in walk order (their node holds the index).
    ids: Box<[Arc<ParsedSeqId>]>,
}

const INT: u8 = 0;
const ENUM: u8 = 1;
const FALSE: u8 = 2;
const TRUE: u8 = 3;
const NULL: u8 = 4;
const REAL: u8 = 5;
const STR: u8 = 6;
const OCTETS: u8 = 7;
const SEQUENCE: u8 = 8;
const CHOICE: u8 = 9;
const LIST: u8 = 10;
const INT4S: u8 = 11;
const INTS: u8 = 12;
const REALS: u8 = 13;
const DELAYED: u8 = 14;
const SEQ_ID: u8 = 15;
const TEXTS: u8 = 16;

impl CompactValue {
    /// The compact form of `value`, walked from a list on the heap (values nest to any depth).
    pub(crate) fn compact(value: &Value) -> CompactValue {
        let mut bytes = Vec::new();
        let mut ids = Vec::new();
        // A SEQUENCE's member is preceded by its position.
        let mut todo: Vec<(Option<u16>, &Value)> = vec![(None, value)];
        while let Some((position, value)) = todo.pop() {
            if let Some(position) = position {
                put_number(&mut bytes, u64::from(position));
            }
            match value {
                Value::Int(n) => {
                    bytes.push(INT);
                    put_signed(&mut bytes, *n);
                }
                Value::Enum(n) => {
                    bytes.push(ENUM);
                    put_signed(&mut bytes, i64::from(*n));
                }
                Value::Bool(b) => bytes.push(if *b { TRUE } else { FALSE }),
                Value::Null => bytes.push(NULL),
                Value::Real(r) => {
                    bytes.push(REAL);
                    bytes.extend_from_slice(&r.to_bits().to_le_bytes());
                }
                Value::Str(text) => {
                    bytes.push(STR);
                    put_bytes(&mut bytes, text);
                }
                Value::Octets(octets) => {
                    bytes.push(OCTETS);
                    put_bytes(&mut bytes, octets);
                }
                Value::Sequence(members) => {
                    bytes.push(SEQUENCE);
                    put_number(&mut bytes, members.len() as u64);
                    todo.extend(members.iter().rev().map(|(at, value)| (Some(*at), value)));
                }
                Value::Choice(index, variant) => {
                    bytes.push(CHOICE);
                    put_number(&mut bytes, u64::from(*index));
                    todo.push((None, variant));
                }
                Value::List(items) => {
                    bytes.push(LIST);
                    put_number(&mut bytes, items.len() as u64);
                    todo.extend(items.iter().rev().map(|value| (None, value)));
                }
                Value::Int4s(numbers) => {
                    bytes.push(INT4S);
                    put_number(&mut bytes, numbers.len() as u64);
                    for n in numbers {
                        put_signed(&mut bytes, i64::from(*n));
                    }
                }
                Value::Ints(numbers) => {
                    bytes.push(INTS);
                    put_number(&mut bytes, numbers.len() as u64);
                    for n in numbers {
                        put_signed(&mut bytes, *n);
                    }
                }
                Value::Reals(numbers) => {
                    bytes.push(REALS);
                    put_number(&mut bytes, numbers.len() as u64);
                    for r in numbers {
                        bytes.extend_from_slice(&r.to_bits().to_le_bytes());
                    }
                }
                Value::Delayed {
                    encoding,
                    bytes: delayed,
                } => {
                    bytes.push(DELAYED);
                    bytes.push(match encoding {
                        Encoding::Text => 0,
                        Encoding::Binary => 1,
                        Encoding::Xml => 2,
                    });
                    put_bytes(&mut bytes, delayed);
                }
                Value::SeqId(id) => {
                    bytes.push(SEQ_ID);
                    put_number(&mut bytes, ids.len() as u64);
                    ids.push(Arc::clone(id));
                }
                Value::Texts(runs) => {
                    bytes.push(TEXTS);
                    put_number(&mut bytes, runs.len() as u64);
                    for run in runs {
                        match run {
                            TextRun::One(text) => {
                                bytes.push(0);
                                put_bytes(&mut bytes, text);
                            }
                            TextRun::Numbered {
                                prefix,
                                first,
                                count,
                                digits,
                            } => {
                                bytes.push(1);
                                put_bytes(&mut bytes, prefix);
                                put_signed(&mut bytes, *first);
                                put_signed(&mut bytes, *count);
                                put_number(&mut bytes, *digits as u64);
                            }
                        }
                    }
                }
            }
        }
        CompactValue {
            bytes: bytes.into_boxed_slice(),
            ids: ids.into_boxed_slice(),
        }
    }

    /// The bytes the compact form holds on the heap (its node bytes and Seq-id handles; the
    /// Seq-ids themselves are shared with the value it was made of): the tests' measure.
    #[cfg(test)]
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bytes.len() + self.ids.len() * std::mem::size_of::<Arc<ParsedSeqId>>()
    }

    /// The value this form was made of, built from a list on the heap (as `Value`'s clone).
    pub(crate) fn expand(&self) -> Value {
        /// A value being built: the members or elements still to read and those made.
        enum Open {
            /// `want` members, those made, and the position of the member being read.
            Sequence {
                want: usize,
                made: Vec<(u16, Value)>,
                at: u16,
            },
            Choice(u16),
            List {
                want: usize,
                made: Vec<Value>,
            },
        }
        let mut cursor = Cursor {
            bytes: &self.bytes,
            at: 0,
        };
        let mut open: Vec<Open> = Vec::new();
        loop {
            if let Some(Open::Sequence { at, .. }) = open.last_mut() {
                *at = u16::try_from(cursor.number()).expect("a member position");
            }
            let mut done = match cursor.byte() {
                INT => Some(Value::Int(cursor.signed())),
                ENUM => Some(Value::Enum(
                    i32::try_from(cursor.signed()).expect("an enumerated value"),
                )),
                FALSE => Some(Value::Bool(false)),
                TRUE => Some(Value::Bool(true)),
                NULL => Some(Value::Null),
                REAL => Some(Value::Real(cursor.real())),
                STR => Some(Value::Str(cursor.bytes().to_vec())),
                OCTETS => Some(Value::Octets(cursor.bytes().to_vec())),
                SEQUENCE => match cursor.count() {
                    0 => Some(Value::Sequence(Vec::new())),
                    want => {
                        open.push(Open::Sequence {
                            want,
                            made: Vec::with_capacity(want),
                            at: 0,
                        });
                        None
                    }
                },
                CHOICE => {
                    let index = u16::try_from(cursor.number()).expect("a variant position");
                    open.push(Open::Choice(index));
                    None
                }
                LIST => match cursor.count() {
                    0 => Some(Value::List(Vec::new())),
                    want => {
                        open.push(Open::List {
                            want,
                            made: Vec::with_capacity(want),
                        });
                        None
                    }
                },
                INT4S => {
                    let count = cursor.count();
                    Some(Value::Int4s(
                        (0..count)
                            .map(|_| i32::try_from(cursor.signed()).expect("an Int4"))
                            .collect(),
                    ))
                }
                INTS => {
                    let count = cursor.count();
                    Some(Value::Ints((0..count).map(|_| cursor.signed()).collect()))
                }
                REALS => {
                    let count = cursor.count();
                    Some(Value::Reals((0..count).map(|_| cursor.real()).collect()))
                }
                DELAYED => {
                    let encoding = match cursor.byte() {
                        0 => Encoding::Text,
                        1 => Encoding::Binary,
                        _ => Encoding::Xml,
                    };
                    Some(Value::Delayed {
                        encoding,
                        bytes: cursor.bytes().to_vec(),
                    })
                }
                SEQ_ID => Some(Value::SeqId(Arc::clone(&self.ids[cursor.count()]))),
                TEXTS => {
                    let count = cursor.count();
                    let mut runs = Vec::with_capacity(count);
                    for _ in 0..count {
                        runs.push(match cursor.byte() {
                            0 => TextRun::One(cursor.bytes().to_vec()),
                            _ => TextRun::Numbered {
                                prefix: cursor.bytes().to_vec(),
                                first: cursor.signed(),
                                count: cursor.signed(),
                                digits: cursor.count(),
                            },
                        });
                    }
                    Some(Value::Texts(runs))
                }
                tag => unreachable!("a compact value's tag {tag}"),
            };
            // The value made goes to the value that holds it, until one has a value left to read.
            loop {
                let Some(top) = open.last_mut() else {
                    debug_assert_eq!(cursor.at, cursor.bytes.len());
                    return done.expect("the value");
                };
                match top {
                    Open::Sequence { want, made, at } => {
                        let Some(value) = done.take() else { break };
                        made.push((*at, value));
                        if made.len() < *want {
                            break;
                        }
                    }
                    Open::List { want, made } => {
                        let Some(value) = done.take() else { break };
                        made.push(value);
                        if made.len() < *want {
                            break;
                        }
                    }
                    Open::Choice(_) => {
                        if done.is_none() {
                            break;
                        }
                    }
                }
                done = Some(match open.pop().expect("a value being built") {
                    Open::Sequence { made, .. } => Value::Sequence(made),
                    Open::List { made, .. } => Value::List(made),
                    Open::Choice(index) => {
                        Value::Choice(index, Box::new(done.take().expect("the variant")))
                    }
                });
            }
        }
    }
}

/// A read position in the bytes of a compact value.
struct Cursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn byte(&mut self) -> u8 {
        let byte = self.bytes[self.at];
        self.at += 1;
        byte
    }

    fn number(&mut self) -> u64 {
        let mut number = 0u64;
        let mut shift = 0;
        loop {
            let byte = self.byte();
            number |= u64::from(byte & 0x7f) << shift;
            if byte & 0x80 == 0 {
                return number;
            }
            shift += 7;
        }
    }

    fn count(&mut self) -> usize {
        usize::try_from(self.number()).expect("a count")
    }

    fn signed(&mut self) -> i64 {
        let zigzag = self.number();
        ((zigzag >> 1) as i64) ^ -((zigzag & 1) as i64)
    }

    fn real(&mut self) -> f64 {
        let bytes: [u8; 8] = self.bytes[self.at..self.at + 8]
            .try_into()
            .expect("8 bytes");
        self.at += 8;
        f64::from_bits(u64::from_le_bytes(bytes))
    }

    fn bytes(&mut self) -> &'a [u8] {
        let len = self.count();
        let bytes = &self.bytes[self.at..self.at + len];
        self.at += len;
        bytes
    }
}

fn put_number(bytes: &mut Vec<u8>, mut number: u64) {
    while number >= 0x80 {
        bytes.push((number as u8) | 0x80);
        number >>= 7;
    }
    bytes.push(number as u8);
}

fn put_signed(bytes: &mut Vec<u8>, n: i64) {
    put_number(bytes, ((n << 1) ^ (n >> 63)) as u64);
}

fn put_bytes(bytes: &mut Vec<u8>, data: &[u8]) {
    put_number(bytes, data.len() as u64);
    bytes.extend_from_slice(data);
}
