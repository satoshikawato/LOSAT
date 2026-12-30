//! `LOSAT_PROTO_SCOPE` (prototype of line RG-ID): what the reports of `blastp -db` load for their
//! hits (`HitLoads`), asked of the module `scope` in NCBI's order of lookups instead of dev's walk.
//! Unset: with the gate, `all`: every batch played, `0`: dev's way; one format, of 5, 6, 7 and 10. One
//! state answers for the set-up of the queries too: `search_as_told`.

use std::cell::OnceCell;
use std::collections::VecDeque;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

use super::database::{BlastpDatabase, ListedTitles};
use super::report_prep::{BatchScopes, ReportPrep};
use super::{blastp_seq_aligns, ResolvedBlastpArgs};
use crate::algorithm::blastp::args::BlastpApp;
use crate::algorithm::blastp::blast_engine::BlastpHitList;
use crate::algorithm::blastp::encoding::ncbistdaa_to_ascii;
use crate::algorithm::common::database as shared;
use crate::api::local_blast::FormatOutput;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{ProtoReads, QueryReading, QueryScopes};
use crate::report::blast_xml::hit_ranges;
use crate::report::db_subject::{
    joins_as_copy, AfterThrow, CallReads, FormatThrow, HitLoad, HitLoads, ParsedSubject,
    PlayedLoad, ShownBy, ShownInstead,
};
use crate::report::query_bioseq::QueryRecordRef;
use crate::scope::tables::{Batch, HitIn, Queries, QueryIn, Run};
use crate::scope::{Answer, Found, Index, Origin, Record, Records, Throw, ThrowKind};
use crate::seqdb::lookup::SeqidLookup;
use crate::seqid::defline_set::{BlastDefline, DeflineSet};
use crate::seqid::model::{ObjectId, ParsedSeqId};

/// `LOSAT_PROTO_SCOPE`: `None` (`0`) dev's way, else whether the gate is on (it is, but for `all`).
pub(super) fn gate() -> Option<bool> {
    static GATE: OnceLock<Option<bool>> = OnceLock::new();
    *GATE.get_or_init(|| match std::env::var("LOSAT_PROTO_SCOPE").as_deref() {
        Ok("0") => None,
        Ok("all") => Some(false),
        _ => Some(true),
    })
}

/// A line for whoever counts (`LOSAT_PROTO_SCOPE_COUNT`).
fn note(text: std::fmt::Arguments<'_>) {
    if std::env::var_os("LOSAT_PROTO_SCOPE_COUNT").is_some() {
        eprintln!("PROTO_SCOPE {text}");
    }
}

/// The run's database as the module asks it.
struct Db<'a> {
    database: &'a BlastpDatabase,
    listed: rustc_hash::FxHashMap<u32, &'a ParsedSubject>,
    lookup: OnceCell<SeqidLookup<'a>>,
}

impl Db<'_> {
    /// The letters of the sequence `oid` of the database.
    fn ascii(&self, oid: u32) -> Vec<u8> {
        let block = self.database.seqdb().x_read_sequence_pooled(oid);
        let letters = block.map(|block| block.protein(0).to_vec());
        let letters = letters.unwrap_or_default();
        letters
            .iter()
            .map(|&letter| ncbistdaa_to_ascii(letter) as u8)
            .collect()
    }

    /// For whoever counts: a hit whose reports read another record than its own.
    fn note_other(&self, query: usize, hit: &HitIn, answer: &Answer, records: &[FastaRecord]) {
        if std::env::var_os("LOSAT_PROTO_SCOPE_COUNT").is_none() {
            return;
        }
        let (from, title, letters) = match answer {
            Answer::Found(found) if found.origin == Origin::Query => {
                let record = &records[found.number as usize];
                let letters = record.sequence.to_ascii_uppercase();
                ("query", record.title.clone(), letters)
            }
            Answer::Found(found) if found.number != hit.oid => {
                let set = shared::bioseq_lines(self.database.seqdb(), found.number);
                let line = found.line as usize;
                let title = set
                    .ok()
                    .and_then(|set| set.deflines.get(line)?.title.clone());
                (
                    "sequence",
                    title.unwrap_or_default(),
                    self.ascii(found.number),
                )
            }
            _ => return,
        };
        let own = self.ascii(hit.oid);
        let own_title = hit.subject.deflines().first();
        let own_title = own_title
            .and_then(|line| line.title.as_deref())
            .unwrap_or_default();
        let letters = match (own == letters, own.len() == letters.len()) {
            (true, _) => "same letters",
            (_, true) => "other letters",
            _ => "other length",
        };
        note(format_args!(
            "other: {letters}, {} title: hit {} of query {query} [{}] {:?} gives the {from} {:?}",
            if own_title == title { "same" } else { "other" },
            hit.oid,
            own.len(),
            String::from_utf8_lossy(own_title),
            String::from_utf8_lossy(&title),
        ));
    }

    /// The query `number`, whose id finds a sequence of the database that the reports before it
    /// loaded (outfmt 5), reads as itself where that sequence has its letters and title.
    fn as_own(&self, answer: &mut Answer, number: usize, query: &FastaRecord) {
        let Answer::Found(found) = answer else {
            return;
        };
        let db = self.database.seqdb();
        let same = || {
            let set = shared::bioseq_lines(db, found.number).ok()?;
            let title = set.deflines.get(found.line as usize)?.title.clone();
            let block = db.x_read_sequence_pooled(found.number).ok()?;
            let letters = block.protein(0).iter();
            let letters = letters.map(|&letter| ncbistdaa_to_ascii(letter) as u8);
            let own = query.sequence.iter().map(u8::to_ascii_uppercase);
            Some(title.unwrap_or_default() == query.title && letters.eq(own))
        };
        if matches!(found.origin, Origin::Loader(_)) && same() == Some(true) {
            found.origin = Origin::Query;
            found.number = number as u32;
        }
    }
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

/// The run's input records, borrowed: `search_as_told` drops the state that has them before it
/// returns, and its caller holds them longer. (The real PR passes them down the call instead.)
struct RunRecords(&'static [FastaRecord]);

impl RunRecords {
    fn of(records: &[FastaRecord]) -> Self {
        // SAFETY: as above; no state outlives `search_as_told`.
        Self(unsafe { std::slice::from_raw_parts(records.as_ptr(), records.len()) })
    }
}

impl std::ops::Deref for RunRecords {
    type Target = [FastaRecord];
    fn deref(&self) -> &[FastaRecord] {
        self.0
    }
}

/// The records as the module asks them, and the number of the first in the run's `Query_N`.
struct Told<'a>(&'a [FastaRecord], usize);

impl Queries for Told<'_> {
    fn ids(&self, number: u32, each: &mut dyn FnMut(&[ParsedSeqId])) {
        let source = self.0[number as usize].source.as_ref();
        match source.and_then(|source| source.believed.as_deref()) {
            Some(believed) => each(&believed.ids),
            None => each(&[generated(self.1 + number as usize)]),
        }
    }

    fn query(&self, number: u32, skipped: bool) -> QueryIn {
        let at = number as usize;
        query(&self.0[at], at, (self.1, skipped))
    }
}

/// `lcl|Query_N` of the record `number`, from 0.
fn generated(number: usize) -> ParsedSeqId {
    ParsedSeqId::Local(ObjectId::Str(format!("Query_{}", number + 1).into_bytes()))
}

/// The run's one state: the lookups of its queries and of its reports.
pub(crate) struct State {
    run: Run,
    /// The run's input records as they were read: a call's hold the views of the queries that
    /// NCBI sets up as earlier ones (`repeat_view_queries`).
    records: RunRecords,
    /// How the search of all batches read its queries, and what this state told of it.
    reads: Arc<Mutex<ProtoReads>>,
    /// Whether a query reads otherwise than the search assumed: the run starts again.
    again: bool,
    /// By batch of the call, its reports' entries, whether it prefetches, and the answers of the
    /// entries that it asks (`Entry::asked`), for `hit_loads`.
    kept: VecDeque<(Vec<Vec<Entry>>, bool, Option<Vec<Answer>>)>,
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
            records: RunRecords::of(records),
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
            let id = generated(first + number);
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

/// Plays the call's batches on the run's one state, before anything of their reports is made, and
/// notes the hits that a query record answers in `titles`, instead of `resolve_seen_queries`.
/// Whether the module answers for the call.
pub(super) fn play(
    (scopes, database): (BatchScopes<'_>, Option<&BlastpDatabase>),
    mut titles: Option<&mut ListedTitles<'_>>,
    hit_lists: &[Option<BlastpHitList>],
    (limit, formats): (Option<i32>, &[FormatOutput<'_>]),
) -> anyhow::Result<bool> {
    let Some(database) = database else {
        return Ok(false);
    };
    let mut state = state(database);
    let Some(state) = state.as_mut() else {
        return Ok(false);
    };
    let Some(format) = formats.first() else {
        return Ok(false);
    };
    let run = FormatThrow::of_outfmt(
        format.outfmt,
        crate::blastinput::app::Program::Blastp,
        scopes.args.app.request_kind(),
        scopes.args.html.is_some(),
    );
    let gate = gate() == Some(true);
    let ranges = scopes.ranges;
    let base = ranges.x_ordinal_base;
    // The first searched query of the call in the run, as its notes are numbered.
    let first = scopes.reports.query_scopes.map(|scopes| scopes.first());
    state.kept.clear();
    for batch in scopes.query_batches {
        let aligns = blastp_seq_aligns(&hit_lists[batch.searched.clone()], !scopes.args.ungapped);
        let prefetches = !shared::prefetch_off_at(limit, aligns);
        // Nothing is counted again yet: the HSPs' identities are the engine's.
        let reports: Vec<Vec<Entry>> = batch
            .searched
            .clone()
            .map(|query| {
                let list = hit_lists.get(query).and_then(Option::as_ref);
                entries(run, list, subject_of(titles.as_deref()), |_, _, own| own)
            })
            .collect();
        let hit = |entry: &Entry| {
            let titles = titles.as_deref()?;
            Some(HitIn {
                oid: titles.ordinals()[entry.rank],
                subject: titles.parsed.get(entry.rank)?.clone()?,
                light: entry.light,
            })
        };
        let listed: Vec<HitIn> = reports.iter().flatten().filter_map(hit).collect();
        let hits: Vec<(usize, HitIn)> = batch
            .searched
            .clone()
            .zip(&reports)
            .flat_map(|(query, report)| report.iter().map(move |entry| (query, entry)))
            .filter(|(_, entry)| entry.asked(prefetches))
            .filter_map(|(query, entry)| Some((query, hit(entry)?)))
            .collect();
        let queries = batch.input.clone().map(|at| {
            let skipped = ranges.query_input.skipped.get(at) == Some(&true);
            ((base + at) as u32, skipped)
        });
        let told = Told(&state.records, scopes.args.first_query_ordinal);
        let played = Batch {
            queries: queries.collect(),
            hits: hits.iter().map(|(_, hit)| hit.clone()).collect(),
            prefetches,
        };
        let db = Db {
            database,
            listed: listed.iter().map(|hit| (hit.oid, &*hit.subject)).collect(),
            lookup: OnceCell::new(),
        };
        let mut played = state.run.batch((&db, &told), played, gate);
        if let Some(played) = &mut played {
            for (number, length, set_up) in &mut played.queries {
                for answer in [length, set_up] {
                    db.as_own(answer, *number, &state.records[*number]);
                    let own = |found: &Found| {
                        found.origin == Origin::Query && found.number as usize == *number
                    };
                    if !matches!(answer, Answer::Found(found) if own(found)) {
                        note(format_args!("query {number} reads {answer:?}"));
                    }
                }
            }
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
        for ((query, hit), answer) in hits.iter().zip(answers.iter().flatten()) {
            db.note_other(*query, hit, answer, &state.records);
        }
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
        state.kept.push_back((reports, prefetches, answers));
    }
    Ok(first.is_some())
}

/// What the answer `answer` of the module gives the hit `subject`. An answer that dev's writers
/// cannot take (an order that is not known, a query's Bioseq) is dev's refusal of an unknown order.
fn load(database: &BlastpDatabase, subject: &ParsedSubject, answer: Answer) -> PlayedLoad {
    let refused = Ok(HitLoad::Shown(ShownInstead::unlined(None, ShownBy::Order)));
    match answer {
        // The length alone, by the index: the writers read the lookup's where the handle stays empty.
        Answer::Found(found) if found.bioseq.is_none() && subject.index_gives_nothing() => {
            Ok(HitLoad::Loaded)
        }
        Answer::Found(found) if matches!(found.origin, Origin::Loader(_)) => {
            let sequence = database.seqdb().sequence(found.number);
            Ok(subject.load_of(sequence, found.line))
        }
        Answer::NotFound if subject.index_gives_nothing() => Ok(HitLoad::Loaded),
        Answer::Throws(_) => subject.lookup_throws().map_or(refused, Err),
        Answer::Found(_) | Answer::NotFound | Answer::Undetermined(_) => {
            note(format_args!("hit refused: {answer:?}"));
            refused
        }
    }
}

/// A hit of a report: its place in the list, its subject's rank, whether that has parsed Seq-ids
/// (without them its `gnl|BL_ORD_ID` id meets no other), and whether a report that loads one by one
/// loads it here.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Entry {
    place: usize,
    rank: usize,
    parsed: bool,
    loads: bool,
    /// Whether its rows read the subject's length alone, by the index (`ScopeWalk::light`).
    light: bool,
}

impl Entry {
    /// Whether the module is asked for it, in a batch that prefetches or not.
    fn asked(&self, prefetches: bool) -> bool {
        self.parsed && (prefetches || self.loads)
    }
}

/// The parsed subject of a rank of `titles`.
fn subject_of<'a>(
    titles: Option<&'a ListedTitles<'_>>,
) -> impl Fn(usize) -> Option<&'a Arc<ParsedSubject>> + Copy {
    move |rank| titles?.parsed.get(rank)?.as_ref()
}

/// The hits of the report `list` in its order. `identities` gives the identities that the table
/// prints of the HSP (entry, index, the engine's).
fn entries<'a>(
    run: FormatThrow,
    list: Option<&BlastpHitList>,
    subject: impl Fn(usize) -> Option<&'a Arc<ParsedSubject>>,
    identities: impl Fn(usize, usize, usize) -> usize,
) -> Vec<Entry> {
    let lists = list.map_or(&[][..], |list| {
        &list.hsplist_array[..list.hsplist_count.min(list.hsplist_array.len())]
    });
    let rank = |place: usize| Some(lists[place].hsps.first()?.s_idx as usize);
    // A table looks each row's id up, the others once a `Hit` of neighbours that are copies.
    let row_by_row = matches!(run, FormatThrow::Writes(run) if run.after == AfterThrow::WritesRow);
    let places: Vec<usize> = (0..lists.len()).collect();
    let hits = hit_ranges(
        &places,
        |&place| rank(place),
        |earlier, later| match (subject(earlier), subject(later)) {
            (Some(earlier), Some(later)) => !row_by_row && joins_as_copy(earlier, later),
            _ => false,
        },
    );
    let mut found = Vec::with_capacity(lists.len());
    for hit in hits {
        let rows = hit.clone().flat_map(|place| {
            let own = lists[place].hsps.iter().enumerate();
            own.map(move |(index, hsp)| (place, index, hsp.num_ident))
        });
        let rows = rows.map(|(place, index, own)| identities(place, index, own));
        let first = rank(hit.start).and_then(&subject);
        let mut loads = first.is_some_and(|first| run.loads_rows(first, rows.clone()));
        let light = first.is_some_and(|first| run.reads_length_alone(first, rows));
        for place in hit {
            let Some(rank) = rank(place) else {
                continue;
            };
            found.push(Entry {
                place,
                rank,
                parsed: subject(rank).is_some(),
                loads: std::mem::take(&mut loads),
                light,
            });
        }
    }
    found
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
    let subject = subject_of(titles);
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
        let (kept, prefetches, answers) = state.kept.pop_front()?;
        // The formatter's cut, the counts of the shown letters and the reports' prefetch come
        // after `play`.
        if counts {
            let now = batch.searched.clone().map(|query| {
                let list = hit_lists.get(query).and_then(Option::as_ref);
                entries(run, list, subject, |entry, index, own| {
                    let at = (query as u32, entry as u32, index as u32);
                    prep.engine_counts.num_ident(at, own)
                })
            });
            if prefetches == one_by_one || !now.eq(kept.iter().cloned()) {
                eprintln!("PROTO_SCOPE hits or prefetch other than played");
            }
        }
        let mut answers = answers.map(Vec::into_iter);
        for (at, (read, entries)) in reads.zip(kept).enumerate() {
            let loads = entries.into_iter().map(|entry| {
                let answer = entry
                    .asked(prefetches)
                    .then(|| answers.as_mut().and_then(Iterator::next));
                let load = answer
                    .filter(|_| !read.one_by_one || entry.loads)
                    .map(|answer| match answer {
                        Some(answer) => load(database, subject(entry.rank).expect("asked"), answer),
                        None => Ok(HitLoad::Loaded),
                    });
                (entry.place, entry.rank, load)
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
