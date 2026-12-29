//! Rules 3.7 to 3.9 by hand from NCBI's source: which blobs stay loaded. The database counts the
//! loads; nothing here comes from the model.

use std::cell::Cell;
use std::sync::Arc;

use super::{Answer, Index, Record, Records, ScopeId, Scopes, Throw};
use crate::seqid::defline_set::{BlastDefline, DeflineSet};
use crate::seqid::model::{ParsedSeqId, TextseqId};

/// The records' lines, one id each; a lookup by the index gives the first record that has the id.
struct Db {
    records: Vec<Vec<ParsedSeqId>>,
    loads: Cell<usize>,
}

fn id(number: usize) -> ParsedSeqId {
    ParsedSeqId::Genbank(TextseqId {
        name: None,
        accession: Some(format!("AB{:06}", 600_000 + number).into_bytes()),
        release: None,
        version: Some(1),
    })
}

impl Db {
    /// Record n has the id `id(n)`.
    fn new(records: usize) -> Self {
        Db {
            records: (0..records).map(|number| vec![id(number)]).collect(),
            loads: Cell::new(0),
        }
    }
}

impl Index for Db {
    fn oid(&self, _: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        let at = self.records.iter().position(|own| own.contains(id));
        Ok(at.map(|at| at as u32))
    }
}

impl Records for Db {
    fn length(&self, _: u8, oid: u32) -> u32 {
        100 + oid
    }
    fn record(&self, loader: u8, oid: u32) -> Result<Record, Throw> {
        let line = |id: &ParsedSeqId| BlastDefline {
            ids: vec![id.clone()],
            ..BlastDefline::default()
        };
        Ok(Record {
            lines: Arc::new(DeflineSet {
                deflines: self.records[oid as usize].iter().map(line).collect(),
                ..DeflineSet::default()
            }),
            length: self.length(loader, oid),
        })
    }
    /// A load reads the letters once (BDB/bdbloader.cpp:441-462).
    fn letters(&self, _: u8, _: u32) -> Result<(), Throw> {
        self.loads.set(self.loads.get() + 1);
        Ok(())
    }
}

struct Run {
    db: Db,
    state: Scopes,
}

impl Run {
    /// `scopes` scopes on one loader.
    fn new(db: Db, scopes: usize) -> Self {
        let mut state = Scopes::default();
        let loader = state.add_loader();
        for scope in 0..scopes {
            assert_eq!(state.add_scope(&[(10, loader)]), scope);
        }
        Run { db, state }
    }

    /// The loads that `work` makes.
    fn loads(&mut self, work: impl FnOnce(&mut Self)) -> usize {
        let before = self.db.loads.get();
        work(self);
        self.db.loads.get() - before
    }

    /// `GetBioseqHandle` of each, its handle given back at once; how many loads.
    fn resolve(&mut self, scope: ScopeId, numbers: impl IntoIterator<Item = usize>) -> usize {
        self.loads(|run| {
            for number in numbers {
                record_of(&run.state.resolve(&run.db, scope, &id(number)));
            }
        })
    }

    fn prefetch(&mut self, numbers: impl IntoIterator<Item = usize>) -> usize {
        let ids: Vec<ParsedSeqId> = numbers.into_iter().map(id).collect();
        self.loads(|run| {
            let ids: Vec<&ParsedSeqId> = ids.iter().collect();
            run.state.prefetch(&run.db, 0, &ids).unwrap();
        })
    }
}

fn record_of(answer: &Answer) -> u32 {
    match answer {
        Answer::Found(found) => found.number,
        other => panic!("{other:?}"),
    }
}

/// Rule a: `CanResolveRange` gives each blob of the prefetch to the virtual Bioseq
/// (c++/src/algo/blast/api/blast_aux.cpp:1136-1152, OM/seq_map.cpp:1076-1094), whose lock on it
/// stays (`m_UsedTSE_Set`, OM/scope_info.cpp:1245-1267) until the scope's data goes.
#[test]
fn a_prefetch_that_finds_every_id_keeps_its_blobs_until_the_reset() {
    let mut run = Run::new(Db::new(60), 1);
    assert_eq!(run.prefetch(0..30), 30);
    // Thirty others push all that has no other lock out of both queues of ten.
    assert_eq!(run.resolve(0, 30..60), 30);
    assert_eq!(run.resolve(0, 0..30), 0);
    run.state.reset(0);
    // Of all these blobs the loader keeps ten; which ones depends on their addresses.
    assert!(run.prefetch(0..30) >= 20);
}

/// Rule a, its end: the first id without a Bioseq ends `CanResolveRange` (OM/seq_map.cpp:1085-1087).
/// The handles go in the order of the vector: 0 to 27; the scope has 18 to 27, the loader 8 to 17.
#[test]
fn a_prefetch_keeps_only_the_blobs_before_an_id_not_found() {
    let mut run = Run::new(Db::new(28), 1);
    let not_found = 99;
    assert_eq!(run.prefetch((0..3).chain([not_found]).chain(3..28)), 28);
    assert_eq!(run.resolve(0, 8..28), 0);
    let mut run = Run::new(Db::new(28), 1);
    run.prefetch((0..3).chain([not_found]).chain(3..28));
    assert_eq!(run.resolve(0, 3..8), 5);
    assert_eq!(run.resolve(0, 0..3), 0);
}

/// Rules 3.7 and 3.8: a scope keeps the last ten blobs whose handles went (`m_TSE_UnlockQueue`,
/// OM/scope_info.cpp:67, 78, 555-574), the loader the last ten without a lock (`m_Blob_Cache`,
/// OM/data_source.cpp:93-95, 2326-2370). The other scope's blobs cannot push out the first's.
#[test]
fn a_scope_and_a_loader_each_keep_the_last_ten() {
    let mut run = Run::new(Db::new(40), 2);
    assert_eq!(run.resolve(0, 0..10), 10);
    assert_eq!(run.resolve(1, 10..40), 30);
    assert_eq!(run.resolve(0, 0..10), 0);
    // The second scope has 30 to 39, the loader 20 to 29.
    assert_eq!(run.resolve(1, 20..30), 0);
    assert_eq!(run.resolve(1, 19..20), 1);
}

/// Rule d: `GetSequenceLength` of an id that the map has locks its blob
/// (OM/scope_impl.cpp:2946-2954), `GetIds` does not (2709-2717).
#[test]
fn a_length_takes_a_handle_and_ids_do_not() {
    for length in [true, false] {
        let mut run = Run::new(Db::new(31), 1);
        let ask = |run: &mut Run, number: usize| {
            run.loads(|run| {
                let (db, id) = (&run.db, id(number));
                let answer = match length {
                    true => run.state.peek_length(db, 0, &id),
                    false => run.state.peek(db, 0, &id),
                };
                assert_eq!(record_of(&answer) as usize, number);
            })
        };
        // The scope has 10 to 19, the loader 0 to 9, and 0 is the next to go.
        assert_eq!(run.resolve(0, 0..20), 20);
        assert_eq!(ask(&mut run, 0), 0);
        assert_eq!(run.resolve(0, 20..29), 9);
        assert_eq!(run.resolve(0, [0]), usize::from(!length));
        // A dropped blob is loaded again by the lock alone.
        assert_eq!(ask(&mut run, 1), usize::from(length));
    }
}

/// Rule 3.9: the second load of a dropped blob registers all its ids again
/// (OM/scope_info.cpp:578-600, BDB/bdbloader.cpp:449-462, BDB/cached_sequence.cpp:46-110), so an
/// id of two records goes to the one loaded last; a blob that a prefetch keeps has no second load.
#[test]
fn a_blob_loaded_again_takes_a_shared_id_back() {
    let shared = 99;
    let db = || {
        let mut db = Db::new(32);
        db.records[0].push(id(shared));
        db.records[1].push(id(shared));
        db
    };
    let owner = |run: &mut Run| record_of(&run.state.peek(&run.db, 0, &id(shared)));

    let mut run = Run::new(db(), 1);
    run.resolve(0, [1, 0]);
    run.resolve(0, 2..32);
    assert_eq!(run.resolve(0, [1]), 1);
    assert_eq!(owner(&mut run), 1);

    // The loads of a piece go by the accession's number (OM/data_source.cpp:2005-2060).
    let mut run = Run::new(db(), 1);
    assert_eq!(run.prefetch([0, 1]), 2);
    run.resolve(0, 2..32);
    assert_eq!(run.resolve(0, [0]), 0);
    assert_eq!(owner(&mut run), 1);
}
