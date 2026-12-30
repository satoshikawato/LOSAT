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

/// The priority of the BLAST database data loader (`kSubjectsDataLoaderPriority`,
/// c++/include/algo/blast/blastinput/blast_args.hpp:886; blast_args.cpp:1735-1745).
const LOADER: i32 = 10;
/// The ids that the loader remembers, those used last (`m_Ids`, BDB/bdbloader.cpp:186;
/// c++/include/util/limited_size_map.hpp:200-275).
const REMEMBERED: usize = 1000;

/// A query of a batch: its number in the run, the id of its Seq-aligns and its record.
pub(crate) struct QueryIn {
    pub(crate) number: u32,
    pub(crate) id: ParsedSeqId,
    pub(crate) record: Record,
    /// A record that a `-query_loc` range skips joins the scope; its id is not read
    /// (c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 450-453).
    pub(crate) skipped: bool,
}

/// The run's query records: a batch names them by number, and they are made only where a lookup or
/// a key needs them.
pub(crate) trait Queries {
    /// Calls `each` with every id of the record `number`.
    fn ids(&self, number: u32, each: &mut dyn FnMut(&[ParsedSeqId]));
    /// The record `number`, `skipped` or not.
    fn query(&self, number: u32, skipped: bool) -> QueryIn;
}

/// The keys of the ids `ids`, by which the ids of two records that a lookup may take for one
/// another meet (whether the key is the id's own handle's); `None` for an id without one: its
/// handle depends on the ids before it (seq_id_tree.cpp:2926-2941).
pub(crate) fn each_key(ids: &[ParsedSeqId], mut each: impl FnMut(Option<(u64, bool)>)) {
    for id in ids {
        each(with_handle_key(id, hash_handle_bytes).map(|key| (key, true)));
        for key in id.textseq().into_iter().flat_map(class_keys) {
            each(Some((key, false)));
        }
    }
}

/// What a batch's lookups gave.
pub(crate) struct Played {
    /// Of each query that is not skipped its number, the reader's length and the set-up.
    pub(crate) queries: Vec<(usize, Answer, Answer)>,
    /// Of each hit's load.
    pub(crate) hits: Vec<Answer>,
}

/// A hit with parsed ids: its sequence and its record as the search read it.
#[derive(Clone)]
pub(crate) struct HitIn {
    pub(crate) oid: u32,
    pub(crate) subject: Arc<ParsedSubject>,
    /// Whether its report reads its length alone (`GetSequenceLength`), which loads no blob.
    pub(crate) light: bool,
}

/// A query batch: its queries, and its reports' hits in their order.
pub(crate) struct Batch {
    /// By number, each with whether a `-query_loc` range skips it.
    pub(crate) queries: Vec<(u32, bool)>,
    pub(crate) hits: Vec<HitIn>,
    /// Whether `s_PreFetchSeqs` runs (c++/src/app/blast/blast_app_util.cpp:756-788).
    pub(crate) prefetches: bool,
}

/// Whose key it is: a query's number, or a sequence's OID with the upper bit (`OID`).
type Owner = u32;
const OID: u32 = 1 << 31;
/// No owner (two have the key), or no batch.
const NONE: u32 = u32::MAX;

struct Seen {
    batch: Batch,
    played: bool,
    /// The ids of its hits that no later batch's hits have.
    ids: usize,
}

/// A key that the batches of the window have.
struct Key {
    /// `NONE`: two sequences have it.
    owner: Owner,
    /// The last batch with it, and the last whose prefetch makes the loader remember it.
    last: u32,
    remembered: u32,
}

/// The state of a run: NCBI's one scope with its loader, and the batches that the loader may still
/// remember, of which those not played yet are played before the first batch that is.
#[derive(Default)]
pub(crate) struct Run {
    scopes: Scopes,
    scope: Option<ScopeId>,
    /// Outfmt 5 keeps the scope for the run, a table resets it after each batch
    /// (`ResetScopeHistory`, c++/src/algo/blast/format/blast_format.cpp:2310;
    /// c++/src/app/blast/blastp_app.cpp:257).
    keeps: bool,
    seen: VecDeque<Seen>,
    /// The number of the first batch of `seen`.
    first: usize,
    keys: FxHashMap<u64, Key>,
    pub(crate) skipped: usize,
    pub(crate) played: usize,
}

impl Run {
    pub(crate) fn new(keeps: bool) -> Self {
        Run {
            keeps,
            ..Run::default()
        }
    }

    /// Takes `batch` into the window; whether one of its ids meets another sequence's, or the index
    /// gives a hit anything but itself.
    fn meets(&mut self, records: &dyn Queries, batch: Batch) -> bool {
        let number = (self.first + self.seen.len()) as u32;
        let (mut meets, mut ids, mut unkeyed) = (false, 0, false);
        let (keys, seen, first) = (&mut self.keys, &mut self.seen, self.first);
        let mut note = |key: Option<(u64, bool)>, owner: Owner, remembered: bool| {
            let Some((key, own)) = key else {
                unkeyed = true;
                return;
            };
            let entry = keys.entry(key).or_insert(Key {
                owner,
                last: number,
                remembered: NONE,
            });
            if entry.owner != owner {
                entry.owner = NONE;
                meets = true;
            }
            entry.last = number;
            if remembered && own && entry.remembered != number {
                ids += 1;
                // A batch that left the window counts no more.
                let before = std::mem::replace(&mut entry.remembered, number);
                if before != NONE {
                    if let Some(at) = (before as usize).checked_sub(first) {
                        seen[at].ids -= 1;
                    }
                }
            }
        };
        for &(query, _) in &batch.queries {
            records.ids(query, &mut |ids| {
                each_key(ids, |key| note(key, query, false));
            });
        }
        // A load remembers every id of the record (BDB/cached_sequence.cpp:98-110).
        for hit in &batch.hits {
            for line in hit.subject.deflines() {
                each_key(&line.ids, |key| note(key, hit.oid | OID, batch.prefetches));
            }
        }
        meets |= unkeyed
            || batch
                .hits
                .iter()
                .any(|hit| !hit.subject.index_gives_itself());
        self.seen.push_back(Seen {
            batch,
            played: false,
            ids,
        });
        meets
    }

    /// The batches that the loader has forgotten leave the window: the hits after them have as
    /// many ids as it remembers.
    fn forget(&mut self) {
        let mut later: usize = self.seen.iter().map(|seen| seen.ids).sum();
        let first = self.first;
        while let Some(seen) = self.seen.front().filter(|_| !self.keeps) {
            later -= seen.ids;
            if later < REMEMBERED {
                break;
            }
            self.seen.pop_front();
            self.first += 1;
        }
        if self.first > first {
            let first = self.first;
            self.keys.retain(|_, key| key.last as usize >= first);
        }
    }

    /// The answers of `batch`; `None` where the gate leaves it out: every query and hit is itself.
    pub(crate) fn batch(
        &mut self,
        (db, records): (&dyn Database, &dyn Queries),
        batch: Batch,
        gate: bool,
    ) -> Option<Played> {
        let meets = self.meets(records, batch);
        let answers = if meets || !gate {
            self.played += 1;
            let mut seen = std::mem::take(&mut self.seen);
            let mut last = None;
            for seen in seen.iter_mut().filter(|seen| !seen.played) {
                last = Some(self.play(db, records, &seen.batch));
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
    fn play(&mut self, db: &dyn Database, records: &dyn Queries, batch: &Batch) -> Played {
        let scopes = &mut self.scopes;
        let scope = *self.scope.get_or_insert_with(|| {
            let loader = scopes.add_loader();
            scopes.add_scope(&[(LOADER, loader)])
        });
        let queries: Vec<QueryIn> = batch
            .queries
            .iter()
            .map(|&(number, skipped)| records.query(number, skipped))
            .collect();
        let mut lengths = Vec::with_capacity(queries.len());
        for query in &queries {
            scopes.add_query(scope, query.number, query.record.clone());
            if !query.skipped {
                lengths.push(scopes.peek_length(db, scope, &query.id));
            }
        }
        let read = queries.iter().filter(|query| !query.skipped);
        let queries = read
            .zip(lengths)
            .map(|(query, length)| {
                let set_up = scopes.resolve(db, scope, &query.id);
                (query.number as usize, length, set_up)
            })
            .collect();
        let ids: Vec<_> = batch
            .hits
            .iter()
            .map(|hit| hit.subject.alignment_id())
            .collect();
        if batch.prefetches {
            // A throw leaves the rows to look their ids up one by one.
            let _ = scopes.prefetch(db, scope, &ids);
        }
        let hits = batch.hits.iter().zip(&ids);
        let hits = hits
            .map(|(hit, id)| match hit.light {
                true => scopes.peek_length(db, scope, id),
                false => scopes.resolve(db, scope, id),
            })
            .collect();
        if !self.keeps {
            scopes.reset(scope);
        }
        Played { queries, hits }
    }
}
