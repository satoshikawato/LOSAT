//! Unit tests of the compact form of a value (`super::compact`): every kind of node expands to the
//! value it was made of, Seq-ids of every alternative included, at any depth; a Seq-align of a
//! BLAST hit takes a few hundred bytes. The values of the fixture archives:
//! `blast_formatter::archive`'s tests.

use super::compact::CompactValues;
use super::read::read_document;
use super::table::named;
use super::{Encoding, TextRun, Value};
use crate::report::serial::asn_input::Names;
use crate::seqid::model::{
    Date, DateStd, Dbtag, GiimportId, IdPat, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId,
    PdbSeqId, TextseqId, SEQ_ID_ALTERNATIVES,
};
use std::sync::Arc;

fn value(root: u16, text: &str) -> Value {
    let (value, posts) = read_document(text.as_bytes(), root, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

/// `value` kept and expanded again.
fn round_trip(value: &Value) -> Value {
    let (ty, expanded) = CompactValues::of([(named::BIOSEQ, value)])
        .get(0)
        .expect("the value kept");
    assert_eq!(ty, named::BIOSEQ);
    expanded
}

/// The number of nodes of `value` (each one `size_of::<Value>()` bytes in the tree, plus the
/// lists' and strings' own heap blocks).
fn nodes(value: &Value) -> usize {
    let mut count = 0;
    let mut todo = vec![value];
    while let Some(value) = todo.pop() {
        count += 1;
        match value {
            Value::Sequence(members) => todo.extend(members.iter().map(|(_, value)| value)),
            Value::Choice(_, variant) => todo.push(variant),
            Value::List(items) => todo.extend(items),
            _ => {}
        }
    }
    count
}

/// Every kind of node, numbers at their limits, expands to the value it was made of.
#[test]
fn every_kind_of_node_expands_to_itself() {
    let id = Arc::new(ParsedSeqId::Local(ObjectId::Str("q".into())));
    let value = Value::Sequence(vec![
        (0, Value::Int(i64::MIN)),
        (1, Value::Int(i64::MAX)),
        (2, Value::Int(-1)),
        (3, Value::Enum(i32::MIN)),
        (4, Value::Bool(true)),
        (5, Value::Bool(false)),
        (6, Value::Null),
        (7, Value::Real(-0.0)),
        (8, Value::Real(f64::NAN)),
        (9, Value::Str(b"a#b".to_vec())),
        (10, Value::Octets(vec![0, 255, 7])),
        (11, Value::Choice(u16::MAX, Box::new(Value::Int(3)))),
        (12, Value::List(vec![Value::Null, Value::List(Vec::new())])),
        (13, Value::Int4s(vec![i32::MIN, 0, i32::MAX])),
        (14, Value::Ints(vec![-5, 1 << 40])),
        (15, Value::Reals(vec![1.5, -2.25e300])),
        (
            16,
            Value::Delayed {
                encoding: Encoding::Binary,
                bytes: vec![0x30, 0x80, 0, 0],
            },
        ),
        (17, Value::SeqId(Arc::clone(&id))),
        (
            18,
            Value::Texts(vec![
                TextRun::One(b"AB1".to_vec()),
                TextRun::Numbered {
                    prefix: b"AB".to_vec(),
                    first: 7,
                    count: 3,
                    digits: 6,
                },
            ]),
        ),
        (19, Value::Sequence(Vec::new())),
    ]);
    let expanded = round_trip(&value);
    // NaN is unequal to itself: compare its bits, then the rest.
    let (Value::Sequence(a), Value::Sequence(b)) = (&value, &expanded) else {
        panic!("{expanded:?}")
    };
    assert_eq!(a.len(), b.len());
    for ((at, x), (bt, y)) in a.iter().zip(b) {
        assert_eq!(at, bt);
        match (x, y) {
            (Value::Real(x), Value::Real(y)) => assert_eq!(x.to_bits(), y.to_bits()),
            _ => assert_eq!(x, y),
        }
    }
}

/// A Seq-id of each alternative, its optional members set and not set, expands to itself.
#[test]
fn every_seq_id_expands_to_itself() {
    let text = |text: &str| text.as_bytes().to_vec();
    let some = |s: &str| Some(text(s));
    let mut ids = vec![
        ParsedSeqId::Local(ObjectId::Id(i32::MIN)),
        ParsedSeqId::Local(ObjectId::Str(text(""))),
        ParsedSeqId::Gibbsq(i32::MAX),
        ParsedSeqId::Gibbmt(-1),
        ParsedSeqId::General(Dbtag {
            db: text("db"),
            tag: ObjectId::Id(7),
        }),
        ParsedSeqId::General(Dbtag {
            db: text(""),
            tag: ObjectId::Str(vec![0, 255]),
        }),
        ParsedSeqId::Gi(i64::MIN),
        ParsedSeqId::Gi(i64::MAX),
    ];
    for (db, release) in [(None, some("r")), (some(""), None)] {
        ids.push(ParsedSeqId::Giim(GiimportId { id: 3, db, release }));
    }
    for (id, doc_type) in [
        (PatentNumber::Number(text("1")), None),
        (PatentNumber::AppNumber(text("1")), some("A1")),
    ] {
        let country = text("US");
        ids.push(ParsedSeqId::Patent(PatentSeqId {
            seqid: 5,
            cit: IdPat {
                country,
                id,
                doc_type,
            },
        }));
    }
    let std = |month, day, season, hour, minute, second| {
        Date::Std(DateStd {
            year: 1999,
            month,
            day,
            season,
            hour,
            minute,
            second,
        })
    };
    for (chain, rel, chain_id) in [
        (None, None, None),
        (Some(65), Some(Date::Str(text("May"))), some("A")),
        (
            None,
            Some(std(None, None, None, None, None, None)),
            some(""),
        ),
        (
            Some(32),
            Some(std(
                Some(1),
                Some(2),
                some("fall"),
                Some(3),
                Some(4),
                Some(5),
            )),
            None,
        ),
    ] {
        let mol = text("1ABC");
        ids.push(ParsedSeqId::Pdb(PdbSeqId {
            mol,
            chain,
            rel,
            chain_id,
        }));
    }
    let textseqs = [
        ParsedSeqId::Genbank,
        ParsedSeqId::Embl,
        ParsedSeqId::Pir,
        ParsedSeqId::Swissprot,
        ParsedSeqId::Other,
        ParsedSeqId::Ddbj,
        ParsedSeqId::Prf,
        ParsedSeqId::Tpg,
        ParsedSeqId::Tpe,
        ParsedSeqId::Tpd,
        ParsedSeqId::Gpipe,
        ParsedSeqId::NamedAnnotTrack,
    ];
    for textseq in textseqs {
        // Each of the 16 sets of members that are set.
        ids.extend((0..16).map(|set: u8| {
            textseq(TextseqId {
                name: (set & 1 != 0).then(|| text("n")),
                accession: (set & 2 != 0).then(|| text("AB000001")),
                release: (set & 4 != 0).then(|| text("r")),
                version: (set & 8 != 0).then_some(1),
            })
        }));
    }
    let alternatives: std::collections::BTreeSet<_> =
        ids.iter().map(ParsedSeqId::alternative).collect();
    assert_eq!(alternatives.len(), SEQ_ID_ALTERNATIVES.len());
    let value = Value::List(
        ids.into_iter()
            .map(|id| Value::SeqId(Arc::new(id)))
            .collect(),
    );
    assert_eq!(round_trip(&value), value);
}

/// A Seq-id that the reader shares among a Seq-align's segments is written once and shared again
/// in the expanded value; an equal one of its own is its own.
#[test]
fn a_shared_seq_id_is_written_once_and_shared_again() {
    let name = "a_long_query_name".repeat(8);
    let id = || Arc::new(ParsedSeqId::Local(ObjectId::Str(name.clone().into())));
    let (query, subject) = (id(), Arc::new(ParsedSeqId::Gi(1)));
    let mut segments = Vec::new();
    for _ in 0..50 {
        segments.push(Value::SeqId(Arc::clone(&query)));
        segments.push(Value::SeqId(Arc::clone(&subject)));
    }
    segments.push(Value::SeqId(id()));
    let value = Value::List(segments);
    let compact = CompactValues::of([(0, &value)]);
    assert!(compact.heap_bytes() < 3 * name.len() + 100 * 2);
    let (_, expanded) = compact.get(0).expect("the value kept");
    assert_eq!(expanded, value);
    let Value::List(segments) = &expanded else {
        panic!("{expanded:?}")
    };
    let shared = |a: usize, b: usize| match (&segments[a], &segments[b]) {
        (Value::SeqId(a), Value::SeqId(b)) => Arc::ptr_eq(a, b),
        _ => panic!(),
    };
    assert!((2..100).all(|at| shared(at, at % 2)));
    assert!(!shared(0, 1) && !shared(0, 100));
}

/// A Seq-align of a BLAST hit (scores, a Dense-seg of 3 segments) expands to itself and
/// is kept in at most 320 bytes, against a tree of more than 40 nodes of
/// `size_of::<Value>()` bytes each (plus their blocks; the reader holds `starts`, `lens` and each
/// Seq-id in one node).
#[test]
fn a_hits_seq_align_is_kept_in_a_few_hundred_bytes() {
    let align = value(
        named::SEQ_ALIGN,
        "Seq-align ::= { type partial, dim 2, score { \
         { id str \"score\", value int 120 }, \
         { id str \"e_value\", value real { 12345, 10, -15 } }, \
         { id str \"bit_score\", value real { 23456, 10, -2 } }, \
         { id str \"num_ident\", value int 60 }, \
         { id str \"hsp_percent_coverage\", value real { 100, 10, 0 } } }, \
         segs denseg { dim 2, numseg 3, \
         ids { local str \"q\", genbank { accession \"AB000001\", version 1 } }, \
         starts { 0, 0, 5, 6, 9, 10 }, lens { 5, 3, 2 }, \
         strands { plus, minus, plus, minus, plus, minus } } }",
    );
    let compact = CompactValues::of([(named::SEQ_ALIGN, &align)]);
    assert_eq!(compact.get(0), Some((named::SEQ_ALIGN, align.clone())));
    assert!(compact.heap_bytes() <= 320, "{}", compact.heap_bytes());
    assert!(nodes(&align) > 40, "{}", nodes(&align));
    assert!(compact.heap_bytes() * 4 < nodes(&align) * std::mem::size_of::<Value>());
}

/// A value nested 200,000 levels deep is made compact and expanded on a thread of 256 KiB (no
/// recursion as deep as the nest).
#[test]
fn a_deep_value_is_kept_and_expanded_without_recursion() {
    std::thread::Builder::new()
        .stack_size(256 << 10)
        .spawn(|| {
            let mut value = Value::Int(1);
            for level in 0..200_000u32 {
                value = if level % 2 == 0 {
                    Value::Choice(1, Box::new(value))
                } else {
                    Value::Sequence(vec![(0, Value::Null), (2, value)])
                };
            }
            let expanded = round_trip(&value);
            assert!(expanded == value);
        })
        .expect("a thread")
        .join()
        .expect("no overflow");
}
