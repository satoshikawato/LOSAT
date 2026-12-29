//! What the core alone costs, over a database that answers from memory (line RG-ID, P3b):
//! `cargo test --release --lib scope::micro -- --ignored --nocapture`, one thread.
//! The numbers count neither an index nor a header read: `asked` says how many of them a hit makes.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::Arc;
use std::time::{Duration, Instant};

use super::{Answer, Index, Record, Records, Scopes, Throw};
use crate::seqid::defline_set::{BlastDefline, DeflineSet};
use crate::seqid::model::{ObjectId, ParsedSeqId, TextseqId};

/// The system allocator, counting this thread's calls and the bytes that they asked for.
struct Counting;

thread_local! {
    static CALLS: Cell<usize> = const { Cell::new(0) };
    static HELD: Cell<isize> = const { Cell::new(0) };
}

fn count(calls: usize, bytes: isize) {
    CALLS.with(|own| own.set(own.get() + calls));
    HELD.with(|own| own.set(own.get() + bytes));
}

// SAFETY: every call goes to `System` with the caller's arguments; the counters allocate nothing.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        count(1, layout.size() as isize);
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, block: *mut u8, layout: Layout) {
        count(0, -(layout.size() as isize));
        // SAFETY: as `alloc`.
        unsafe { System.dealloc(block, layout) }
    }
    unsafe fn realloc(&self, block: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        count(1, size as isize - layout.size() as isize);
        // SAFETY: as `alloc`.
        unsafe { System.realloc(block, layout, size) }
    }
}

#[global_allocator]
static COUNTING: Counting = Counting;

/// Each case is played so often, and its fastest is given.
const REPEATS: usize = 5;

/// The first record's number in an accession: six digits for every record.
const FIRST: usize = 100_000;

fn text(accession: String, version: Option<i32>, name: Option<String>) -> TextseqId {
    TextseqId {
        name: name.map(String::into_bytes),
        accession: Some(accession.into_bytes()),
        release: None,
        version,
    }
}

/// How the hits are named.
#[derive(Clone, Copy, PartialEq)]
enum Named {
    Genbank,
    /// With a name, so that NCBI does not pack the handle: all of a piece have one rank.
    Swissprot,
    /// An accession alone.
    Pir,
}

fn genbank(number: usize) -> ParsedSeqId {
    ParsedSeqId::Genbank(text(format!("AB{}", FIRST + number), Some(1), None))
}

fn swissprot(number: usize) -> ParsedSeqId {
    let number = FIRST + number;
    let name = Some(format!("N{number}_TEST"));
    ParsedSeqId::Swissprot(text(format!("P{number}"), Some(1), name))
}

fn record(ids: Vec<ParsedSeqId>) -> Record {
    let line = |id| BlastDefline {
        ids: vec![id],
        ..BlastDefline::default()
    };
    Record {
        lines: Arc::new(DeflineSet {
            deflines: ids.into_iter().map(line).collect(),
            ..DeflineSet::default()
        }),
        length: 300,
    }
}

/// Record n is what the accession of number `FIRST + n` names.
struct Db {
    records: Vec<Record>,
    indexed: Cell<usize>,
    read: Cell<usize>,
}

impl Index for Db {
    fn oid(&self, _: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        self.indexed.set(self.indexed.get() + 1);
        let accession = id.textseq().and_then(|text| text.accession.as_deref());
        let digits = accession.unwrap_or_default().iter();
        let number = digits
            .filter(|letter| letter.is_ascii_digit())
            .fold(0, |number, digit| number * 10 + usize::from(digit - b'0'));
        let oid = number.checked_sub(FIRST);
        Ok(oid
            .filter(|&oid| oid < self.records.len())
            .map(|oid| oid as u32))
    }
}

impl Records for Db {
    fn length(&self, _: u8, _: u32) -> u32 {
        300
    }
    fn record(&self, _: u8, oid: u32) -> Result<Record, Throw> {
        self.read.set(self.read.get() + 1);
        Ok(self.records[oid as usize].clone())
    }
    fn letters(&self, _: u8, _: u32) -> Result<(), Throw> {
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Shape {
    batches: usize,
    hits: usize,
    /// The lines of a record: `Genbank` alone, or with a RefSeq and a Swiss-Prot one.
    lines: usize,
    named: Named,
    reset: bool,
    /// Each batch's query makes a source of its own.
    archives: bool,
    /// `None`: `lcl|Query_n`; else a GenBank id, of which one in so many hits has the accession.
    query_in: Option<usize>,
}

struct Case {
    shape: Shape,
    db: Db,
    queries: Vec<(ParsedSeqId, Record)>,
    hits: Vec<ParsedSeqId>,
}

/// The kinds of operation, by the place of their time.
const KINDS: [&str; 6] = ["add_query", "length", "query", "prefetch", "hits", "reset"];

struct Cost {
    spent: [Duration; 6],
    allocations: usize,
    /// Bytes before the last batch's reset, and after it.
    full: isize,
    end: isize,
}

impl Cost {
    fn total(&self) -> Duration {
        self.spent.iter().sum()
    }
}

impl Case {
    fn new(shape: Shape) -> Self {
        let id = |number| match shape.named {
            Named::Genbank => genbank(number),
            Named::Swissprot => swissprot(number),
            Named::Pir => ParsedSeqId::Pir(text(format!("A{}", FIRST + number), None, None)),
        };
        let numbers = 0..shape.batches * shape.hits;
        let records = numbers.clone().map(|number| {
            let mut ids = vec![id(number)];
            if shape.lines == 3 {
                let refseq = text(format!("NM_000{}", FIRST + number), Some(1), None);
                ids.extend([ParsedSeqId::Other(refseq), swissprot(number)]);
            }
            record(ids)
        });
        let queries = (0..shape.batches).map(|batch| {
            let first = batch * shape.hits;
            let id = match shape.query_in {
                None => ParsedSeqId::Local(ObjectId::Str(format!("Query_{}", batch + 1).into())),
                Some(rate) if first % rate == 0 => genbank(first),
                Some(_) => {
                    ParsedSeqId::Genbank(text(format!("ZZ{}", FIRST + batch), Some(1), None))
                }
            };
            (id.clone(), record(vec![id]))
        });
        Case {
            shape,
            queries: queries.collect(),
            hits: numbers.map(id).collect(),
            db: Db {
                records: records.collect(),
                indexed: Cell::new(0),
                read: Cell::new(0),
            },
        }
    }

    /// The batches as a report plays them, the last without its reset if `stop`.
    fn play(&self, stop: bool) -> (Scopes, Cost) {
        let (db, shape) = (&self.db, self.shape);
        let mut spent = [Duration::ZERO; 6];
        let mut ids: Vec<&ParsedSeqId> = Vec::with_capacity(shape.hits);
        let (calls, held) = (CALLS.get(), HELD.get());
        let mut full = 0;
        let mut state = Scopes::default();
        let loader = state.add_loader();
        let scope = state.add_scope(&[(10, loader)]);
        let batches = self.queries.iter().zip(self.hits.chunks(shape.hits));
        for (batch, ((query, record), hits)) in batches.enumerate() {
            let last = batch + 1 == shape.batches;
            ids.clear();
            ids.extend(hits);
            let mut from = Instant::now();
            let mut lap = |kind: usize| {
                let now = Instant::now();
                spent[kind] += now - std::mem::replace(&mut from, now);
            };
            state.add_query(scope, batch as u32, record.clone());
            lap(0);
            let length = state.peek_length(db, scope, query);
            lap(1);
            let found = state.resolve(db, scope, query);
            lap(2);
            assert!(matches!(
                (length, found),
                (Answer::Found(_), Answer::Found(_))
            ));
            lap(5);
            state.prefetch(db, scope, &ids).unwrap();
            lap(3);
            for id in &ids {
                assert!(matches!(state.resolve(db, scope, id), Answer::Found(_)));
            }
            lap(4);
            if last {
                full = HELD.get() - held;
            }
            if shape.archives {
                state.end_queries(scope);
            }
            if shape.reset && !(last && stop) {
                state.reset(scope);
            }
            lap(5);
        }
        let cost = Cost {
            spent,
            allocations: CALLS.get() - calls,
            full,
            end: HELD.get() - held,
        };
        (state, cost)
    }

    fn operations(&self) -> usize {
        let shape = self.shape;
        shape.batches * (4 + shape.hits + usize::from(shape.reset))
    }

    /// The fastest of [`REPEATS`].
    fn measure(&self, name: &str) {
        let best = (0..REPEATS)
            .map(|_| self.play(false).1)
            .min_by_key(Cost::total)
            .unwrap();
        let (hits, operations) = (self.hits.len() as f64, self.operations() as f64);
        let micros = best.total().as_secs_f64() * 1e6;
        let kinds: Vec<String> = KINDS
            .iter()
            .zip(best.spent)
            .map(|(kind, spent)| {
                let of = if matches!(*kind, "prefetch" | "hits") {
                    hits
                } else {
                    self.shape.batches as f64
                };
                format!("{kind} {:.2}", spent.as_secs_f64() * 1e6 / of)
            })
            .collect();
        println!(
            "{name:<4} {:.3} s, {operations} operations, {:.3} us, {:.1} allocations; {:.2} us a hit; full {:.2} MB, end {:.3} MB; asked {:.1} oid {:.1} record a hit; {}",
            micros / 1e6,
            micros / operations,
            best.allocations as f64 / operations,
            micros / hits,
            best.full as f64 / 1e6,
            best.end as f64 / 1e6,
            self.db.indexed.get() as f64 / REPEATS as f64 / hits,
            self.db.read.get() as f64 / REPEATS as f64 / hits,
            kinds.join(", "),
        );
    }

    /// One copy of the state before the last reset, the fastest of [`REPEATS`].
    fn copy(&self, name: &str) {
        let (state, _) = self.play(true);
        let mut best = [Duration::MAX; 2];
        let (mut calls, mut held) = (0, 0);
        for _ in 0..REPEATS {
            (calls, held) = (CALLS.get(), HELD.get());
            let start = Instant::now();
            let copy = state.clone();
            best[0] = best[0].min(start.elapsed());
            (calls, held) = (CALLS.get() - calls, HELD.get() - held);
            let start = Instant::now();
            drop(copy);
            best[1] = best[1].min(start.elapsed());
        }
        println!(
            "{name:<4} a copy {:.3} ms, its end {:.3} ms, {calls} allocations, {:.2} MB",
            best[0].as_secs_f64() * 1e3,
            best[1].as_secs_f64() * 1e3,
            held as f64 / 1e6,
        );
    }
}

#[test]
#[ignore = "timing, by hand"]
fn what_a_lookup_costs() {
    let short = Shape {
        batches: 100_000,
        hits: 5,
        lines: 1,
        named: Named::Genbank,
        reset: true,
        archives: false,
        query_in: None,
    };
    let one = |hits| Shape {
        batches: 1,
        hits,
        ..short
    };
    let a = Case::new(short);
    a.measure("a");
    let start = Instant::now();
    for id in &a.hits {
        let oid = a.db.oid(0, id).unwrap().unwrap();
        std::hint::black_box(a.db.record(0, oid).unwrap());
    }
    let asked = start.elapsed().as_secs_f64() * 1e6 / a.hits.len() as f64;
    println!("     the fake database itself: {asked:.3} us an oid and a record");
    drop(a);
    let run = |name: &str, shape: Shape| Case::new(shape).measure(name);
    let b = Case::new(Shape {
        reset: false,
        ..short
    });
    b.measure("b");
    b.copy("b");
    drop(b);
    let large = Case::new(Shape {
        batches: 100,
        hits: 5_000,
        ..short
    });
    large.measure("c");
    large.copy("e");
    drop(large);
    for hits in [5_000, 10_000, 20_000] {
        run("d", one(hits));
    }
    let query_in = |rate| Shape {
        query_in: Some(rate),
        ..short
    };
    run("f3", Shape { lines: 3, ..short });
    run("fgb", query_in(usize::MAX));
    run("f100", query_in(100));
    for (name, named) in [("sp", Named::Swissprot), ("pir", Named::Pir)] {
        for hits in [2_500, 5_000, 10_000] {
            run(name, Shape { named, ..one(hits) });
        }
    }
    for batches in [500, 1_000, 2_000] {
        let archives = Shape {
            batches,
            reset: false,
            archives: true,
            ..short
        };
        run("arch", archives);
    }
}
