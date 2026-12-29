//! `LOSAT_PROTO_SCOPE` (prototype of line RG-ID): what the reports of `blastp -db` load for their
//! hits (`HitLoads`), asked of the module `scope` in NCBI's order of lookups instead of dev's walk.
//! `1`: with the gate, `all`: every batch played; one format, of 5, 6, 7 and 10. One
//! state answers for the set-up of the queries too: `search_as_told`.

use std::cell::OnceCell;
use std::collections::VecDeque;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

use super::database::{BlastpDatabase, ListedTitles};
use super::report_prep::{BatchScopes, ReportPrep};
use super::{blastp_seq_aligns, ResolvedBlastpArgs};
use crate::algorithm::blastp::args::BlastpApp;
use crate::algorithm::blastp::blast_engine::BlastpHitList;
use crate::algorithm::common::database as shared;
use crate::api::local_blast::FormatOutput;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{ProtoReads, QueryReading, QueryScopes};
use crate::report::db_subject::{
    CallReads, FormatThrow, HitLoad, HitLoads, ParsedSubject, PlayedLoad, ShownBy, ShownInstead,
};
use crate::report::query_bioseq::QueryRecordRef;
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

/// The run's one state: the lookups of its queries and of its reports.
pub(crate) struct State {
    run: Run,
    /// The run's input records as they were read: a call's hold the views of the queries that
    /// NCBI sets up as earlier ones (`repeat_view_queries`).
    records: Vec<FastaRecord>,
    /// How the search of all batches read its queries, and what this state told of it.
    reads: Arc<Mutex<ProtoReads>>,
    /// Whether a query reads otherwise than the search assumed: the run starts again.
    again: bool,
    /// By batch of the call, its hits' ranks and their answers, for `hit_loads`.
    kept: VecDeque<(Vec<Vec<usize>>, bool, Option<Vec<Answer>>)>,
}

fn state(database: &BlastpDatabase) -> MutexGuard<'_, Option<State>> {
    database
        .proto_scope
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Whether the module answers for the run, of one format: whether that is BLAST XML.
pub(super) fn asked(args: &ResolvedBlastpArgs, formats: &[FormatOutput<'_>]) -> Option<bool> {
    let [format] = formats else {
        return None;
    };
    let mut words = format.outfmt.split(|byte| byte.is_ascii_whitespace());
    let number = words.next()?;
    (gate().is_some()
        && args.app == BlastpApp::Blastp
        && matches!(number, b"5" | b"6" | b"7" | b"10"))
    .then_some(number == b"5")
}

/// Runs `search`, which searches every batch before it reports the first, until no query's set-up
/// is other than the one state finds it after the reports of the batches before. Each start again
/// tells at least one batch more; NCBI searches batch by batch.
pub(super) fn search_as_told(
    (database, records, xml): (&BlastpDatabase, &[FastaRecord], bool),
    reading: QueryReading,
    mut search: impl FnMut(QueryReading) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let reads = Arc::new(Mutex::new(ProtoReads::default()));
    let mut reading = Some(reading);
    loop {
        *state(database) = Some(State {
            run: Run::new(xml),
            records: records.to_vec(),
            reads: reads.clone(),
            again: false,
            kept: VecDeque::new(),
        });
        // A reader's error is not kept for a second start.
        let next = match reading.as_ref() {
            Some(QueryReading::Records) => Some(QueryReading::Records),
            Some(QueryReading::End) => Some(QueryReading::End),
            Some(QueryReading::BlankLines) => Some(QueryReading::BlankLines),
            Some(QueryReading::Error { .. }) | None => None,
        };
        let result = search(reading.take().expect("checked below"));
        let again = state(database).take().is_some_and(|state| state.again);
        if !again || next.is_none() {
            return result;
        }
        if std::env::var_os("LOSAT_PROTO_SCOPE_COUNT").is_some() {
            eprintln!("PROTO_SCOPE starts again");
        }
        reading = next;
    }
}

/// `scopes` with the reads that the one state tells (`search_as_told`).
pub(super) fn with_reads(
    database: Option<&BlastpDatabase>,
    scopes: Option<QueryScopes>,
) -> Option<QueryScopes> {
    let reads = database.and_then(|database| Some(state(database).as_ref()?.reads.clone()));
    match reads {
        Some(reads) => scopes.map(|scopes| scopes.with_proto_reads(reads)),
        None => scopes,
    }
}

/// The input record `number` of the run as the scope holds it: the ids that `-parse_deflines`
/// read, else `lcl|Query_N`.
fn query(record: &FastaRecord, number: usize, (first, skipped): (usize, bool)) -> QueryIn {
    let source = record.source.as_ref();
    let (ids, id) = match source.and_then(|source| source.believed.as_deref()) {
        Some(believed) => (believed.ids.clone(), believed.best.clone()),
        None => {
            let name = format!("Query_{}", first + number + 1);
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
        skipped,
    }
}

/// By searched query of `searched`, the ranks of its report's hits in the order of its list, those
/// without parsed ids left out: their `gnl|BL_ORD_ID` ids meet no other.
fn hit_ranks(
    titles: Option<&ListedTitles<'_>>,
    hit_lists: &[Option<BlastpHitList>],
    searched: std::ops::Range<usize>,
) -> Vec<Vec<usize>> {
    let parsed =
        |rank: usize| titles.is_some_and(|t| t.parsed.get(rank).is_some_and(Option::is_some));
    searched
        .map(|query| {
            let list = hit_lists.get(query).and_then(Option::as_ref);
            let lists = list.map_or(&[][..], |list| {
                &list.hsplist_array[..list.hsplist_count.min(list.hsplist_array.len())]
            });
            lists
                .iter()
                .filter_map(|list| Some(list.hsps.first()?.s_idx as usize))
                .filter(|&rank| parsed(rank))
                .collect()
        })
        .collect()
}

/// Plays the call's batches on the run's one state, before anything of their reports is made, and
/// notes the hits that a query record answers in `titles`, instead of `resolve_seen_queries`.
/// Whether the module answers for the call.
pub(super) fn play(
    (scopes, database): (BatchScopes<'_>, Option<&BlastpDatabase>),
    mut titles: Option<&mut ListedTitles<'_>>,
    hit_lists: &[Option<BlastpHitList>],
    limit: Option<i32>,
) -> anyhow::Result<bool> {
    let Some(database) = database else {
        return Ok(false);
    };
    let mut state = state(database);
    let Some(state) = state.as_mut() else {
        return Ok(false);
    };
    let gate = gate() == Some(true);
    let ranges = scopes.ranges;
    let base = ranges.x_ordinal_base;
    // The first searched query of the call in the run, as its notes are numbered.
    let first = scopes.reports.query_scopes.map(|scopes| scopes.first());
    state.kept.clear();
    for batch in scopes.query_batches {
        let ranks = hit_ranks(titles.as_deref(), hit_lists, batch.searched.clone());
        let hits: Vec<(usize, HitIn)> = ranks
            .iter()
            .enumerate()
            .flat_map(|(at, ranks)| {
                ranks
                    .iter()
                    .map(move |&rank| (batch.searched.start + at, rank))
            })
            .filter_map(|(query, rank)| {
                let titles = titles.as_deref()?;
                let hit = HitIn {
                    oid: titles.ordinals()[rank],
                    subject: titles.parsed[rank].clone()?,
                };
                Some((query, hit))
            })
            .collect();
        let aligns = blastp_seq_aligns(&hit_lists[batch.searched.clone()], !scopes.args.ungapped);
        let prefetches = !shared::prefetch_off_at(limit, aligns);
        let records = &state.records;
        let queries = batch.input.clone().map(|at| {
            let skipped = ranges.query_input.skipped.get(at) == Some(&true);
            let before = scopes.args.first_query_ordinal;
            query(&records[base + at], base + at, (before, skipped))
        });
        let played = Batch {
            queries: queries.collect(),
            hits: hits.iter().map(|(_, hit)| hit.clone()).collect(),
            prefetches,
        };
        let db = Db {
            database,
            listed: hits
                .iter()
                .map(|(_, hit)| (hit.oid, &*hit.subject))
                .collect(),
            lookup: OnceCell::new(),
        };
        let played = state.run.batch(&db, played, gate);
        if let Some(played) = &played {
            let mut reads = state
                .reads
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if reads.judge(&played.queries) {
                state.again = true;
                anyhow::bail!(
                    "prototype: a query batch reads otherwise after the reports before it"
                );
            }
        }
        let answers = played.map(|played| played.hits);
        if let (Some(first), Some(answers), Some(titles)) = (first, &answers, titles.as_deref_mut())
        {
            for ((query, hit), answer) in hits.iter().zip(answers) {
                let Answer::Found(found) = answer else {
                    continue;
                };
                if found.origin == Origin::Query {
                    let holder = found.number as usize;
                    let record = QueryRecordRef::of(&state.records[holder]);
                    titles.note_played(first, (first + query, hit.oid), holder, record);
                }
            }
        }
        state.kept.push_back((ranks, prefetches, answers));
    }
    Ok(first.is_some())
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
    (prep, titles): (&ReportPrep<'_, '_>, Option<&ListedTitles<'_>>),
    (hit_lists, prefetch): (&[Option<BlastpHitList>], &shared::BatchPrefetch),
    (run, call): (FormatThrow, &CallReads),
) -> Option<HitLoads> {
    let database = prep.database?;
    let mut state = state(database);
    let state = state.as_mut()?;
    let xml = asked(prep.args, &prep.outputs.formats)?;
    if matches!(run, FormatThrow::Refused(_)) {
        return None;
    }
    let counts = std::env::var_os("LOSAT_PROTO_SCOPE_COUNT").is_some();
    let subject = |rank: usize| titles?.parsed.get(rank)?.as_ref();
    let mut reports = Vec::with_capacity(hit_lists.len());
    for batch in prep.query_batches {
        let base = prep.ranges.batch_base();
        let reads = batch
            .searched
            .clone()
            .map(|query| prefetch.report_read(query, base));
        let one_by_one = reads
            .clone()
            .any(|read| read.one_by_one && !read.prefetch_fails);
        let (keys, prefetches, answers) = state.kept.pop_front()?;
        // The formatter's cut and the reports' prefetch come after `play`.
        let ranks = hit_ranks(titles, hit_lists, batch.searched.clone());
        if counts && (ranks != keys || prefetches == one_by_one) {
            eprintln!("PROTO_SCOPE hits or prefetch other than played");
        }
        let mut answers = answers.map(Vec::into_iter);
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
    if counts {
        eprintln!(
            "PROTO_SCOPE batches skipped {} played {}",
            state.run.skipped, state.run.played
        );
    }
    titles?;
    Some(HitLoads::of_played(run, &call.found, reports, |rank| {
        subject(rank).map(|subject| &**subject)
    }))
}
