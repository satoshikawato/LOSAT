//! Values kept in a compact private form while nothing reads them: the bytes of a walk of their
//! nodes, Seq-ids included, all the values of one holder in one buffer. `blast_formatter -archive`
//! keeps this way the query Bioseqs of the objects 2..N of an XML2/JSON document
//! (`EarlierStore`) and the Seq-aligns of a held report, from the end of their object to the flush
//! that makes its hits (`blast_formatter::structured`); a value is expanded again where it is read.
//!
//! No NCBI counterpart: NCBI keeps the `CBioseq` and `CSeq_align` objects themselves (the scope's
//! and the held report's `CRef<>`s). The form is LOSAT's and never leaves the process; an expanded
//! value equals the value it was made of (`Value`'s equality), Seq-ids included.

use super::{Encoding, TextRun, Value};
use crate::seqid::model::{
    Date, DateStd, Dbtag, GiimportId, IdPat, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId,
    PdbSeqId, TextseqId,
};
use std::sync::Arc;

/// Values in the compact form, each with its type, in the order added.
#[derive(Debug, Default)]
pub(crate) struct CompactValues {
    /// The values one after the other, each its type and then its nodes in pre-order: a tag byte
    /// each, then what the node holds (numbers as variable length integers, zigzag for signed
    /// ones; a REAL as its 8 bytes; strings and octets after their length; a SEQUENCE's member
    /// positions before the members; a Seq-id as [`put_seq_id`] writes it, or which of the
    /// value's last two it is, [`RecentIds`]).
    bytes: Vec<u8>,
    /// Where each value starts in `bytes`.
    starts: Vec<usize>,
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
const RECENT_ID: u8 = 17;

/// The last two Seq-ids written or read of a value, the newest first. The reader shares each
/// Seq-id of a Seq-align among its segments (`TypedReader::shared_id`), so a repeated one is
/// written as its place here and is one shared Seq-id again in the expanded value.
type RecentIds<T> = [Option<T>; 2];

fn note_recent<T>(recent: &mut RecentIds<T>, id: T) {
    recent.swap(0, 1);
    recent[0] = Some(id);
}

impl CompactValues {
    /// The values `values`, each with its type, that nothing is added to later: the buffers are
    /// of their size.
    pub(crate) fn of<'v>(values: impl IntoIterator<Item = (u16, &'v Value)>) -> Self {
        let mut compact = Self::default();
        compact.extend(values);
        compact.bytes.shrink_to_fit();
        compact.starts.shrink_to_fit();
        compact
    }

    /// The number of values.
    pub(crate) fn len(&self) -> usize {
        self.starts.len()
    }

    /// The value at the position `at` with its type, expanded; `None` past the last one.
    pub(crate) fn get(&self, at: usize) -> Option<(u16, Value)> {
        let start = *self.starts.get(at)?;
        let end = self.starts.get(at + 1).copied();
        Some(expand(&self.bytes[start..end.unwrap_or(self.bytes.len())]))
    }

    /// The bytes the values take on the heap: the tests' measure.
    #[cfg(test)]
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bytes.capacity() + self.starts.capacity() * std::mem::size_of::<usize>()
    }
}

impl<'v> Extend<(u16, &'v Value)> for CompactValues {
    /// Adds the compact form of each value, walked from a list on the heap (values nest to any
    /// depth).
    fn extend<I: IntoIterator<Item = (u16, &'v Value)>>(&mut self, values: I) {
        let CompactValues { bytes, starts } = self;
        // A SEQUENCE's member is preceded by its position.
        let mut todo: Vec<(Option<u16>, &Value)> = Vec::new();
        for (ty, value) in values {
            starts.push(bytes.len());
            put_number(bytes, u64::from(ty));
            todo.push((None, value));
            put_nodes(bytes, &mut todo);
        }
    }
}

/// Writes the nodes of the values of `todo`, the last one first, and empties it.
fn put_nodes(bytes: &mut Vec<u8>, todo: &mut Vec<(Option<u16>, &Value)>) {
    let mut recent: RecentIds<&Arc<ParsedSeqId>> = [None; 2];
    while let Some((position, value)) = todo.pop() {
        if let Some(position) = position {
            put_number(bytes, u64::from(position));
        }
        match value {
            Value::Int(n) => {
                bytes.push(INT);
                put_signed(bytes, *n);
            }
            Value::Enum(n) => {
                bytes.push(ENUM);
                put_signed(bytes, i64::from(*n));
            }
            Value::Bool(b) => bytes.push(if *b { TRUE } else { FALSE }),
            Value::Null => bytes.push(NULL),
            Value::Real(r) => {
                bytes.push(REAL);
                bytes.extend_from_slice(&r.to_bits().to_le_bytes());
            }
            Value::Str(text) => {
                bytes.push(STR);
                put_bytes(bytes, text);
            }
            Value::Octets(octets) => {
                bytes.push(OCTETS);
                put_bytes(bytes, octets);
            }
            Value::Sequence(members) => {
                bytes.push(SEQUENCE);
                put_number(bytes, members.len() as u64);
                todo.extend(members.iter().rev().map(|(at, value)| (Some(*at), value)));
            }
            Value::Choice(index, variant) => {
                bytes.push(CHOICE);
                put_number(bytes, u64::from(*index));
                todo.push((None, variant));
            }
            Value::List(items) => {
                bytes.push(LIST);
                put_number(bytes, items.len() as u64);
                todo.extend(items.iter().rev().map(|value| (None, value)));
            }
            Value::Int4s(numbers) => {
                bytes.push(INT4S);
                put_number(bytes, numbers.len() as u64);
                for n in numbers {
                    put_signed(bytes, i64::from(*n));
                }
            }
            Value::Ints(numbers) => {
                bytes.push(INTS);
                put_number(bytes, numbers.len() as u64);
                for n in numbers {
                    put_signed(bytes, *n);
                }
            }
            Value::Reals(numbers) => {
                bytes.push(REALS);
                put_number(bytes, numbers.len() as u64);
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
                put_bytes(bytes, delayed);
            }
            Value::SeqId(id) => {
                let same = |seen: &Option<&Arc<_>>| seen.is_some_and(|seen| Arc::ptr_eq(seen, id));
                if let Some(at) = recent.iter().position(same) {
                    bytes.push(RECENT_ID);
                    put_number(bytes, at as u64);
                } else {
                    bytes.push(SEQ_ID);
                    put_seq_id(bytes, id);
                    note_recent(&mut recent, id);
                }
            }
            Value::Texts(runs) => {
                bytes.push(TEXTS);
                put_number(bytes, runs.len() as u64);
                for run in runs {
                    match run {
                        TextRun::One(text) => {
                            bytes.push(0);
                            put_bytes(bytes, text);
                        }
                        TextRun::Numbered {
                            prefix,
                            first,
                            count,
                            digits,
                        } => {
                            bytes.push(1);
                            put_bytes(bytes, prefix);
                            put_signed(bytes, *first);
                            put_signed(bytes, *count);
                            put_number(bytes, *digits as u64);
                        }
                    }
                }
            }
        }
    }
}

/// The value whose compact form is `bytes`, with its type, built from a list on the heap (as
/// `Value`'s clone).
fn expand(bytes: &[u8]) -> (u16, Value) {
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
    let mut cursor = Cursor { bytes, at: 0 };
    let ty = u16::try_from(cursor.number()).expect("a type");
    let mut recent: RecentIds<Arc<ParsedSeqId>> = [None, None];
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
            SEQ_ID => {
                let id = Arc::new(cursor.seq_id());
                note_recent(&mut recent, Arc::clone(&id));
                Some(Value::SeqId(id))
            }
            RECENT_ID => {
                let id = recent[cursor.count()].as_ref();
                Some(Value::SeqId(Arc::clone(id.expect("a Seq-id read"))))
            }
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
                return (ty, done.expect("the value"));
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

    fn string(&mut self) -> Vec<u8> {
        self.bytes().to_vec()
    }

    /// A member that may not be set ([`put_optional`]).
    fn optional<T>(&mut self, member: impl FnOnce(&mut Self) -> T) -> Option<T> {
        (self.byte() != 0).then(|| member(self))
    }

    fn int(&mut self) -> i32 {
        i32::try_from(self.signed()).expect("an int")
    }

    fn object_id(&mut self) -> ObjectId {
        match self.byte() {
            0 => ObjectId::Id(self.int()),
            _ => ObjectId::Str(self.string()),
        }
    }

    fn textseq(&mut self) -> TextseqId {
        TextseqId {
            name: self.optional(Self::string),
            accession: self.optional(Self::string),
            release: self.optional(Self::string),
            version: self.optional(Self::int),
        }
    }

    fn date(&mut self) -> Date {
        match self.byte() {
            0 => Date::Str(self.string()),
            _ => Date::Std(DateStd {
                year: self.int(),
                month: self.optional(Self::int),
                day: self.optional(Self::int),
                season: self.optional(Self::string),
                hour: self.optional(Self::int),
                minute: self.optional(Self::int),
                second: self.optional(Self::int),
            }),
        }
    }

    /// The Seq-id that [`put_seq_id`] wrote.
    fn seq_id(&mut self) -> ParsedSeqId {
        match self.byte() {
            0 => ParsedSeqId::Local(self.object_id()),
            1 => ParsedSeqId::Gibbsq(self.int()),
            2 => ParsedSeqId::Gibbmt(self.int()),
            3 => ParsedSeqId::Giim(GiimportId {
                id: self.int(),
                db: self.optional(Self::string),
                release: self.optional(Self::string),
            }),
            4 => ParsedSeqId::Genbank(self.textseq()),
            5 => ParsedSeqId::Embl(self.textseq()),
            6 => ParsedSeqId::Pir(self.textseq()),
            7 => ParsedSeqId::Swissprot(self.textseq()),
            8 => ParsedSeqId::Patent(PatentSeqId {
                seqid: self.int(),
                cit: IdPat {
                    country: self.string(),
                    id: match self.byte() {
                        0 => PatentNumber::Number(self.string()),
                        _ => PatentNumber::AppNumber(self.string()),
                    },
                    doc_type: self.optional(Self::string),
                },
            }),
            9 => ParsedSeqId::Other(self.textseq()),
            10 => ParsedSeqId::General(Dbtag {
                db: self.string(),
                tag: self.object_id(),
            }),
            11 => ParsedSeqId::Gi(self.signed()),
            12 => ParsedSeqId::Ddbj(self.textseq()),
            13 => ParsedSeqId::Prf(self.textseq()),
            14 => ParsedSeqId::Pdb(PdbSeqId {
                mol: self.string(),
                chain: self.optional(Self::int),
                rel: self.optional(Self::date),
                chain_id: self.optional(Self::string),
            }),
            15 => ParsedSeqId::Tpg(self.textseq()),
            16 => ParsedSeqId::Tpe(self.textseq()),
            17 => ParsedSeqId::Tpd(self.textseq()),
            18 => ParsedSeqId::Gpipe(self.textseq()),
            19 => ParsedSeqId::NamedAnnotTrack(self.textseq()),
            alternative => unreachable!("a compact Seq-id's alternative {alternative}"),
        }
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

/// Writes a Seq-id: the position of its alternative, then its members in the model's order
/// (`seqid::model`), each optional one after whether it is set.
fn put_seq_id(bytes: &mut Vec<u8>, id: &ParsedSeqId) {
    bytes.push(id.alternative());
    match id {
        ParsedSeqId::Local(tag) => put_object_id(bytes, tag),
        ParsedSeqId::Gibbsq(id) | ParsedSeqId::Gibbmt(id) => put_int(bytes, id),
        ParsedSeqId::Giim(GiimportId { id, db, release }) => {
            put_int(bytes, id);
            put_optional(bytes, db, put_string);
            put_optional(bytes, release, put_string);
        }
        ParsedSeqId::Patent(PatentSeqId { seqid, cit }) => {
            let IdPat {
                country,
                id,
                doc_type,
            } = cit;
            put_int(bytes, seqid);
            put_string(bytes, country);
            let (kind, number) = match id {
                PatentNumber::Number(number) => (0, number),
                PatentNumber::AppNumber(number) => (1, number),
            };
            bytes.push(kind);
            put_string(bytes, number);
            put_optional(bytes, doc_type, put_string);
        }
        ParsedSeqId::General(Dbtag { db, tag }) => {
            put_string(bytes, db);
            put_object_id(bytes, tag);
        }
        ParsedSeqId::Gi(gi) => put_signed(bytes, *gi),
        ParsedSeqId::Pdb(PdbSeqId {
            mol,
            chain,
            rel,
            chain_id,
        }) => {
            put_string(bytes, mol);
            put_optional(bytes, chain, put_int);
            put_optional(bytes, rel, put_date);
            put_optional(bytes, chain_id, put_string);
        }
        ParsedSeqId::Genbank(id)
        | ParsedSeqId::Embl(id)
        | ParsedSeqId::Pir(id)
        | ParsedSeqId::Swissprot(id)
        | ParsedSeqId::Other(id)
        | ParsedSeqId::Ddbj(id)
        | ParsedSeqId::Prf(id)
        | ParsedSeqId::Tpg(id)
        | ParsedSeqId::Tpe(id)
        | ParsedSeqId::Tpd(id)
        | ParsedSeqId::Gpipe(id)
        | ParsedSeqId::NamedAnnotTrack(id) => {
            let TextseqId {
                name,
                accession,
                release,
                version,
            } = id;
            put_optional(bytes, name, put_string);
            put_optional(bytes, accession, put_string);
            put_optional(bytes, release, put_string);
            put_optional(bytes, version, put_int);
        }
    }
}

fn put_object_id(bytes: &mut Vec<u8>, tag: &ObjectId) {
    match tag {
        ObjectId::Id(id) => {
            bytes.push(0);
            put_int(bytes, id);
        }
        ObjectId::Str(text) => {
            bytes.push(1);
            put_string(bytes, text);
        }
    }
}

fn put_date(bytes: &mut Vec<u8>, date: &Date) {
    match date {
        Date::Str(text) => {
            bytes.push(0);
            put_string(bytes, text);
        }
        Date::Std(DateStd {
            year,
            month,
            day,
            season,
            hour,
            minute,
            second,
        }) => {
            bytes.push(1);
            put_int(bytes, year);
            put_optional(bytes, month, put_int);
            put_optional(bytes, day, put_int);
            put_optional(bytes, season, put_string);
            put_optional(bytes, hour, put_int);
            put_optional(bytes, minute, put_int);
            put_optional(bytes, second, put_int);
        }
    }
}

/// A member that may not be set: whether it is, then what `put` writes of it.
fn put_optional<T>(bytes: &mut Vec<u8>, member: &Option<T>, put: impl FnOnce(&mut Vec<u8>, &T)) {
    bytes.push(u8::from(member.is_some()));
    if let Some(member) = member {
        put(bytes, member);
    }
}

fn put_int(bytes: &mut Vec<u8>, n: &i32) {
    put_signed(bytes, i64::from(*n));
}

fn put_string(bytes: &mut Vec<u8>, text: &impl AsRef<[u8]>) {
    put_bytes(bytes, text.as_ref());
}
