//! `LOSAT_PROTO_SCOPE` (prototype of line RG-ID): what the reports of `blastp -db` load for their
//! hits (`HitLoads`), asked of the module `scope` in NCBI's order of lookups instead of dev's walk.
//! `1`: with the gate, `all`: every batch played; one format, of 5, 6, 7 and 10. Reports that a
//! query's Bioseq answers stay with dev's `CallReads::found`.

use std::cell::OnceCell;
use std::sync::{Arc, OnceLock};

use super::database::{BlastpDatabase, ListedTitles};
use super::report_prep::ReportPrep;
use crate::algorithm::blastp::args::BlastpApp;
use crate::algorithm::blastp::blast_engine::BlastpHitList;
use crate::algorithm::common::database as shared;
use crate::report::db_subject::{
    CallReads, FormatThrow, HitLoad, HitLoads, ParsedSubject, PlayedLoad, ShownBy, ShownInstead,
};
use crate::scope::tables::{Batch, HitIn, QueryIn, Run};
use crate::scope::{Answer, Index, Origin, Record, Records, Throw, ThrowKind};
use crate::seqdb::lookup::SeqidLookup;
use crate::seqid::defline_set::{BlastDefline, DeflineSet};
use crate::seqid::model::{ObjectId, ParsedSeqId};

/// `LOSAT_PROTO_SCOPE`: `None` (unset) dev's way, else whether the gate is on.
pub(super) fn gate() -> Option<bool> {
    static GATE: OnceLock<Option<bool>> = OnceLock::new();
    *GATE.get_or_init(|| match std::env::var("LOSAT_PROTO_SCOPE").as_deref() {
        Ok("1") => Some(true),
        Ok("all") => Some(false),
        _ => None,
    })
}

/// The run's database as the module asks it.
struct Db<'a> {
    database: &'a BlastpDatabase,
    listed: rustc_hash::FxHashMap<u32, &'a ParsedSubject>,
    lookup: OnceCell<SeqidLookup<'a>>,
}

impl Index for Db<'_> {
    fn oid(&self, _: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        let db = self.database.seqdb();
        let throw = |kind, text: String| Throw {
            kind,
            text: text.into(),
        };
        if self.lookup.get().is_none() {
            let lookup = db
                .seqid_lookup()
                .map_err(|error| throw(ThrowKind::Database, error.to_string()))?;
            let _ = self.lookup.set(lookup);
        }
        let lookup = self.lookup.get().expect("set above");
        match lookup.seqid_to_oid(id) {
            Ok(first) => Ok(first.map(|first| db.ordinal_of(first))),
            Err(error) => Err(match lookup.throws_on_id(id) {
                Some(_) => throw(ThrowKind::Serial, error.to_string()),
                None => throw(ThrowKind::Database, error.to_string()),
            }),
        }
    }
}

impl Records for Db<'_> {
    /// Not read: no answer of a hit's load asks a length.
    fn length(&self, _: u8, _: u32) -> u32 {
        0
    }

    fn record(&self, _: u8, oid: u32) -> Result<Record, Throw> {
        let lines = match self.listed.get(&oid) {
            Some(subject) => Arc::new(DeflineSet {
                deflines: subject.deflines().to_vec(),
                ..DeflineSet::default()
            }),
            None => {
                let db = self.database.seqdb();
                shared::holder_lines(db, db.sequence(oid)).ok_or_else(|| Throw {
                    kind: ThrowKind::Database,
                    text: "the header of a sequence that is not listed".into(),
                })?
            }
        };
        Ok(Record { lines, length: 0 })
    }

    fn letters(&self, _: u8, _: u32) -> Result<(), Throw> {
        Ok(())
    }
}

/// The input record `at` of the call as the scope holds it: the ids that `-parse_deflines` read,
/// else `lcl|Query_N`.
fn query(prep: &ReportPrep<'_, '_>, at: usize) -> QueryIn {
    let record = &prep.ranges.input_records[at];
    let number = prep.ranges.x_ordinal_base + at;
    let believed = record
        .source
        .as_ref()
        .and_then(|source| source.believed.as_deref());
    let (ids, id) = match believed {
        Some(believed) => (believed.ids.clone(), believed.best.clone()),
        None => {
            let name = format!("Query_{}", prep.args.first_query_ordinal + number + 1);
            let id = ParsedSeqId::Local(ObjectId::Str(name.into_bytes()));
            (vec![id.clone()], id)
        }
    };
    let line = BlastDefline {
        title: Some(record.title.clone()),
        ids,
        ..BlastDefline::default()
    };
    QueryIn {
        number: number as u32,
        id,
        record: Record {
            lines: Arc::new(DeflineSet {
                deflines: vec![line],
                ..DeflineSet::default()
            }),
            length: record.sequence.len() as u32,
        },
    }
}

/// What the answer `answer` of the module gives the hit `subject`. An answer that dev's writers
/// cannot take (an order that is not known, a query's Bioseq) is dev's refusal of an unknown order.
fn load(database: &BlastpDatabase, subject: &ParsedSubject, answer: Answer) -> PlayedLoad {
    let refused = Ok(HitLoad::Shown(ShownInstead::unlined(None, ShownBy::Order)));
    match answer {
        Answer::Found(found) if matches!(found.origin, Origin::Loader(_)) => {
            let sequence = database.seqdb().sequence(found.number);
            Ok(subject.load_of(sequence, found.line))
        }
        Answer::NotFound if subject.index_gives_nothing() => Ok(HitLoad::Loaded),
        Answer::Throws(_) => subject.lookup_throws().map_or(refused, Err),
        Answer::Found(_) | Answer::NotFound | Answer::Undetermined(_) => refused,
    }
}

/// The loads of the call's reports by the module; `None`: dev's way, or a call without listed
/// subjects (`titles`), whose queries join the kept scope of outfmt 5.
pub(super) fn hit_loads(
    (prep, titles, outfmts): (
        &ReportPrep<'_, '_>,
        Option<&ListedTitles<'_>>,
        &[std::borrow::Cow<'_, [u8]>],
    ),
    (hit_lists, prefetch): (&[Option<BlastpHitList>], &shared::BatchPrefetch),
    (run, call): (FormatThrow, &CallReads),
) -> Option<HitLoads> {
    let gate = gate()?;
    let [outfmt] = outfmts else {
        return None;
    };
    let format = outfmt.split(|byte| byte.is_ascii_whitespace()).next()?;
    let xml = format == b"5";
    let database = prep.database?;
    if !(xml || matches!(format, b"6" | b"7" | b"10"))
        || prep.args.app != BlastpApp::Blastp
        || matches!(run, FormatThrow::Refused(_))
    {
        return None;
    }
    let mut state = database
        .proto_scope
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let state = state.get_or_insert_with(|| Run::new(xml));
    let ordinals = titles.map(ListedTitles::ordinals).unwrap_or_default();
    let subject = |rank: usize| titles?.parsed.get(rank)?.as_ref();
    let mut db = Db {
        database,
        listed: Default::default(),
        lookup: OnceCell::new(),
    };
    let mut reports = Vec::with_capacity(hit_lists.len());
    for batch in prep.query_batches {
        // The hits of each report in the order of its list, those without parsed ids left out:
        // their `gnl|BL_ORD_ID` ids meet no other.
        let keys: Vec<Vec<usize>> = batch
            .searched
            .clone()
            .map(|query| {
                let list = hit_lists.get(query).and_then(Option::as_ref);
                let lists = list.map_or(&[][..], |list| {
                    &list.hsplist_array[..list.hsplist_count.min(list.hsplist_array.len())]
                });
                lists
                    .iter()
                    .filter_map(|list| Some(list.hsps.first()?.s_idx as usize))
                    .filter(|&rank| subject(rank).is_some())
                    .collect()
            })
            .collect();
        let hits: Vec<HitIn> = keys
            .iter()
            .flatten()
            .filter_map(|&rank| {
                Some(HitIn {
                    oid: ordinals[rank],
                    subject: subject(rank)?.clone(),
                })
            })
            .collect();
        db.listed.extend(
            keys.iter()
                .flatten()
                .filter_map(|&rank| Some((ordinals[rank], &**subject(rank)?))),
        );
        let base = prep.ranges.batch_base();
        let reads = batch
            .searched
            .clone()
            .map(|query| prefetch.report_read(query, base));
        let one_by_one = reads
            .clone()
            .any(|read| read.one_by_one && !read.prefetch_fails);
        let played = Batch {
            queries: batch.input.clone().map(|at| query(prep, at)).collect(),
            hits,
            prefetches: !one_by_one,
        };
        let mut answers = state.batch(&db, played, gate).map(Vec::into_iter);
        for (at, (read, keys)) in reads.zip(keys).enumerate() {
            let loads = keys.into_iter().map(|rank| {
                let subject = subject(rank).expect("kept above");
                let load = match answers.as_mut().and_then(Iterator::next) {
                    Some(answer) => load(database, subject, answer),
                    None => Ok(HitLoad::Loaded),
                };
                (rank, load)
            });
            reports.push((read, at == 0 && !xml, loads.collect()));
        }
    }
    if std::env::var_os("LOSAT_PROTO_SCOPE_COUNT").is_some() {
        eprintln!(
            "PROTO_SCOPE batches skipped {} played {}",
            state.skipped, state.played
        );
    }
    titles?;
    Some(HitLoads::of_played(run, &call.found, reports, |rank| {
        subject(rank).map(|subject| &**subject)
    }))
}
