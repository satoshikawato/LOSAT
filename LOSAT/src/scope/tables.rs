//! The lookups of a run of `blastp -db` whose one format is a table (outfmt 6, 7, 10) or BLAST XML
//! (outfmt 5), batch by batch in NCBI's order, and the gate that leaves out the batches where no id
//! meets another sequence's. Prototype of line RG-ID.

use std::collections::VecDeque;
use std::sync::Arc;

use rustc_hash::FxHashMap;

use super::{Answer, Database, Record, ScopeId, Scopes};
use crate::report::db_subject::ParsedSubject;
use crate::seqid::mask_handle::with_handle_key;
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{class_keys, hash_handle_bytes};

/// The priority of the BLAST database data loader (`CBlastDatabaseArgs`,
/// c++/include/algo/blast/blastinput/blast_scope_src.hpp:151-157).
const LOADER: i32 = 10;
/// The ids that the loader remembers (BDB/bdbloader.cpp, `m_Ids`, a limited map of 1,000).
const REMEMBERED: usize = 1000;

/// A query of a batch: its number in the run, the id of its Seq-aligns and its record.
pub(crate) struct QueryIn {
    pub(crate) number: u32,
    pub(crate) id: ParsedSeqId,
    pub(crate) record: Record,
}

/// A hit with parsed ids: its sequence and its record as the search read it.
pub(crate) struct HitIn {
    pub(crate) oid: u32,
    pub(crate) subject: Arc<ParsedSubject>,
}

/// A query batch: its queries, and its reports' hits in their order.
pub(crate) struct Batch {
    pub(crate) queries: Vec<QueryIn>,
    pub(crate) hits: Vec<HitIn>,
    /// Whether `s_PreFetchSeqs` runs (c++/src/app/blast/blast_app_util.cpp:756-788).
    pub(crate) prefetches: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Owner {
    Query(u32),
    Oid(u32),
}

struct Seen {
    batch: Batch,
    played: bool,
    keys: Vec<u64>,
}

/// The state of a run: NCBI's one scope with its loader, and the batches that the loader may still
/// remember, of which those not played yet are played before the first batch that is.
#[derive(Default)]
pub(crate) struct Run {
    scopes: Scopes,
    scope: Option<ScopeId>,
    /// Outfmt 5 keeps the scope for the run, a table resets it after each batch
    /// (c++/src/algo/blast/format/blast_format.cpp, `ResetScopeHistory`).
    keeps: bool,
    seen: VecDeque<Seen>,
    ids: usize,
    owners: FxHashMap<u64, (Owner, u32)>,
    pub(crate) skipped: usize,
    pub(crate) played: usize,
}

/// The keys under which `id` can meet another id: its handle's, and its accession's and name's.
fn keys_of(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    keys.extend(with_handle_key(id, hash_handle_bytes));
    keys.extend(id.textseq().into_iter().flat_map(class_keys));
}

impl Run {
    pub(crate) fn new(keeps: bool) -> Self {
        Run {
            keeps,
            ..Run::default()
        }
    }

    /// Notes the ids of `batch`; whether one of them meets another sequence's, or the index gives
    /// a hit anything but itself.
    fn meets(&mut self, batch: &Batch) -> (bool, Vec<u64>) {
        let mut meets = false;
        let mut all = Vec::new();
        let queries = batch.queries.iter().map(|query| {
            let lines = query.record.lines.deflines.as_slice();
            (Owner::Query(query.number), lines)
        });
        let hits = batch.hits.iter().map(|hit| {
            meets |= !hit.subject.index_gives_itself();
            (Owner::Oid(hit.oid), hit.subject.deflines())
        });
        let mut keys = Vec::new();
        for (owner, lines) in queries.chain(hits).collect::<Vec<_>>() {
            keys.clear();
            lines
                .iter()
                .flat_map(|line| &line.ids)
                .for_each(|id| keys_of(id, &mut keys));
            for &key in &keys {
                let entry = self.owners.entry(key).or_insert((owner, 0));
                meets |= entry.0 != owner;
                entry.1 += 1;
            }
            all.append(&mut keys);
        }
        (meets, all)
    }

    /// The batches that the loader has forgotten leave the window.
    fn forget(&mut self) {
        while !self.keeps {
            let Some(first) = self.seen.front() else {
                return;
            };
            if self.ids - first.keys.len() < REMEMBERED {
                return;
            }
            self.ids -= first.keys.len();
            for key in self.seen.pop_front().into_iter().flat_map(|seen| seen.keys) {
                if let std::collections::hash_map::Entry::Occupied(mut entry) = self.owners.entry(key)
                {
                    entry.get_mut().1 -= 1;
                    if entry.get().1 == 0 {
                        entry.remove();
                    }
                }
            }
        }
    }

    /// The answers of the hits of `batch`, in their order; `None` where the gate leaves it out:
    /// every hit is itself.
    pub(crate) fn batch(
        &mut self,
        db: &dyn Database,
        batch: Batch,
        gate: bool,
    ) -> Option<Vec<Answer>> {
        let (meets, keys) = self.meets(&batch);
        self.ids += keys.len();
        self.seen.push_back(Seen {
            batch,
            played: false,
            keys,
        });
        let answers = if meets || !gate {
            self.played += 1;
            let mut seen = std::mem::take(&mut self.seen);
            let mut last = None;
            for seen in seen.iter_mut().filter(|seen| !seen.played) {
                last = Some(self.play(db, &seen.batch));
                seen.played = true;
            }
            self.seen = seen;
            last
        } else {
            self.skipped += 1;
            None
        };
        self.forget();
        answers
    }

    /// The lookups of a batch: the reader's length of each query as it is read, the set-up's
    /// letters of each, the prefetch of every hit, then the reports' rows or `Hit`s.
    fn play(&mut self, db: &dyn Database, batch: &Batch) -> Vec<Answer> {
        let scopes = &mut self.scopes;
        let scope = *self.scope.get_or_insert_with(|| {
            let loader = scopes.add_loader();
            scopes.add_scope(&[(LOADER, loader)])
        });
        for query in &batch.queries {
            scopes.add_query(scope, query.number, query.record.clone());
            scopes.peek_length(db, scope, &query.id);
        }
        for query in &batch.queries {
            scopes.resolve(db, scope, &query.id);
        }
        let ids: Vec<_> = batch.hits.iter().map(|hit| hit.subject.alignment_id()).collect();
        if batch.prefetches {
            // A throw leaves the rows to look their ids up one by one.
            let _ = scopes.prefetch(db, scope, &ids);
        }
        let answers = ids.iter().map(|id| scopes.resolve(db, scope, id)).collect();
        if !self.keeps {
            scopes.reset(scope);
        }
        answers
    }
}
