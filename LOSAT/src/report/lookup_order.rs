//! The order in which NCBI's programs ask the scope of a run for Seq-ids: the set-up of a query
//! batch ([`set_up`]), the prefetch and the reports of its results, and the PSSM made of them
//! ([`Reports`]), for each `-outfmt`. The one emitter of that order: it asks the scope's log
//! (`seqid::scope_log`), which keeps what each handle was resolved to.
//!
//! - Set-up: the request of `-export_search_strategy` looks each searched query's Seq-loc id up;
//!   BLASTN's DUST then looks each up and, where it masks a letter of the record found, asks for
//!   that record's synonyms; the set-up looks each up.
//! - Prefetch (`PrefetchFormat`): the sequences of the batch's results are loaded, then the Seq-align
//!   id of each hit is looked up, also of a hit that psiblast's and deltablast's reports cut.
//! - Reports, by query ([`Order`]). Wherever a report writes the title of a record that has none,
//!   the scope is asked for its synonyms (`ScopeLog::title`).
//! - In outfmt 5 and 13 to 16 a result shows the first query of its batch whose Seq-loc id matches its
//!   own (`query_batch::XmlShow::label`): that one alone is looked up and titled.
//! - The documents of outfmt 13 to 16 hold their results with `-subject`, and in psiblast and
//!   deltablast: the first result that does not join them (`XmlShow::joins_held`) makes the report,
//!   after its own batch's prefetch, or the run's end does.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-775
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:706-755, 1067-1089, 2361-2414
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498, 1588
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1858-1881, 2273
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:145-149, 375-398, 559, 705
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:132-137, 360, 405, 590
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:785-1082
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:926, 997
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-187
// NCBI reference (598d8ae6): c++/src/objmgr/scope.cpp:425 (`x_GetAccVer`)

use crate::algorithm::common::database::PrefetchFormat;
use crate::blastinput::app::ReportFormat;
use crate::report::query_bioseq::Described;
use crate::seqid::rank::{find_best, text_score};
use crate::seqid::scope_log::{Answer, LoadedIds, ScopeLog, Taken};
use crate::seqid::ParsedSeqId;

/// What the reports of an `-outfmt` ask the scope for each query's result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Order {
    /// Outfmt 0 to 4: the query; each description line, the hit, then the display id of what that
    /// found, whose title it writes; each alignment, the hit, whose title its heading writes
    /// (`headings`: outfmt 0 alone).
    Pairwise { headings: bool },
    /// Outfmt 5 and 13 to 16: the query shown and its title; each hit and its title. `held`: the
    /// results are held for a later one's making.
    Structured { held: bool },
    /// The tables: the query, each hit.
    Table,
    /// Outfmt 18: the query; each hit and its title.
    Organism,
    /// Outfmt 17, of a query with a hit: the accession with its version of the query and of each
    /// hit (`forced_accession`).
    Sam,
    /// Outfmt 11 of a `-subject` search: every record.
    Records,
    /// Outfmt 8, 9 and 12, and 11 of a database search: nothing.
    SeqAligns,
}

/// The run whose reports ask ([`Lookups::of`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct CallShape {
    /// With `-subject`.
    pub(crate) subject: bool,
    /// Psiblast's or deltablast's, whose formatter holds the documents of outfmt 13 to 16 with a
    /// database too, whatever the rounds, and whether its prefetch comes before the archive
    /// (`PrefetchFormat::of`).
    pub(crate) iterative: bool,
    pub(crate) archive_after_prefetch: bool,
    /// Whether the reports write the hits in another order than the search's (`-sorthits`).
    pub(crate) sorted: bool,
}

/// What the reports of one `-outfmt` ask the scope, in order.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Lookups {
    order: Order,
    prefetch: PrefetchFormat,
    sorted: bool,
    /// Whether the reports show a query without a hit.
    shows_hitless: bool,
}

/// Of two that ask alike, whichever shows a query without a hit.
impl PartialEq for Lookups {
    fn eq(&self, other: &Self) -> bool {
        let reads = |of: &Self| of.prefetch.reads_at(None);
        let shown = |of: &Self| (of.order, of.sorted);
        (shown(self), reads(self)) == (shown(other), reads(other))
    }
}

impl Lookups {
    /// Those of the `-outfmt` number `outfmt`.
    pub(crate) fn of(outfmt: i32, call: CallShape) -> Self {
        use ReportFormat::*;
        let format = ReportFormat::from_number(outfmt);
        let order = match format {
            Some(Pairwise) => Order::Pairwise { headings: true },
            Some(
                QueryAnchoredIdentities
                | QueryAnchoredNoIdentities
                | FlatQueryAnchoredIdentities
                | FlatQueryAnchoredNoIdentities,
            ) => Order::Pairwise { headings: false },
            Some(Xml) => Order::Structured { held: false },
            Some(Json | Xml2 | JsonS | Xml2S) => Order::Structured {
                held: call.subject || call.iterative,
            },
            Some(TaxFormat) => Order::Organism,
            Some(Sam) => Order::Sam,
            Some(ArchiveFormat) if call.subject => Order::Records,
            Some(ArchiveFormat | AsnText | AsnBinary | JsonSeqalign) => Order::SeqAligns,
            Some(Tabular | TabularWithComments | CommaSeparatedValues)
            | Some(CommaSeparatedValuesWithHeader)
            | None => Order::Table,
        };
        Self {
            order,
            prefetch: PrefetchFormat::of(outfmt, call.archive_after_prefetch),
            sorted: call.sorted,
            shows_hitless: !matches!(format, Some(Tabular | CommaSeparatedValues | Sam)),
        }
    }

    /// Those of the `-outfmt` values `outfmts` of one call, each once: one shows a query without a hit
    /// where one of the values like it does.
    pub(crate) fn of_call<O: AsRef<[u8]>>(
        outfmts: impl IntoIterator<Item = O>,
        call: CallShape,
    ) -> Vec<Self> {
        let mut orders: Vec<Self> = Vec::new();
        for outfmt in outfmts {
            let Ok(choice) = crate::blastinput::app::parse_formatting_string(outfmt) else {
                continue;
            };
            let order = Self::of(choice.number, call);
            match orders.iter_mut().find(|held| **held == order) {
                Some(held) => held.shows_hitless |= order.shows_hitless,
                None => orders.push(order),
            }
        }
        orders
    }

    /// Whether the reports write the title of each query, hits or not, and whether they hold its
    /// result till one that does not join it.
    pub(crate) fn titles_queries(self) -> Option<bool> {
        match self.order {
            Order::Structured { held } => Some(held),
            _ => None,
        }
    }

    /// Whether the reports show a query without a hit: the tables without comments and SAM do not.
    pub(crate) fn shows_hitless(self) -> bool {
        self.shows_hitless
    }

    /// Whether the reports write the title of a query where it is a hit that they show, and else none
    /// ([`Self::titles_queries`]).
    pub(crate) fn titles_hits_alone(self) -> bool {
        matches!(self.order, Order::Pairwise { .. } | Order::Organism)
    }

    /// Whether the reports look every `-subject` record up, hit or not.
    pub(crate) fn asks_every_record(self) -> bool {
        self.order == Order::Records
    }

    /// Whether the reports look a query with a hit up by another id than its Seq-loc's.
    pub(crate) fn names_queries(self) -> bool {
        self.order == Order::Sam
    }
}

/// A hit of a query's result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Hit {
    /// The `-subject` record or the database sequence.
    pub(crate) subject: Taken,
    /// Whether the reports have it: not one that psiblast's and deltablast's formatter cuts.
    pub(crate) reported: bool,
    /// Whether a description line (outfmt 0 to 4) and an alignment are written of it.
    pub(crate) line: Described,
    pub(crate) aligned: Described,
    /// Whether the PSSM made of the results reads it.
    pub(crate) included: bool,
}

/// The result of a searched query, as the log numbers the scope's records.
#[derive(Clone, Debug, Default)]
pub(crate) struct QueryResult {
    pub(crate) query: usize,
    /// The query that outfmt 5 and 13 to 16 show for it (`XmlShow::label`, else itself).
    pub(crate) shown: usize,
    /// Whether it joins the held report before it (`XmlShow::joins_held`).
    pub(crate) joins: bool,
    /// Whether the query has a reported hit, one of `hits` or another.
    pub(crate) aligned: bool,
    /// The hits that the log follows, in the reports' order.
    pub(crate) hits: Vec<Hit>,
}

/// What a query's DUST does with the record that its lookup took ([`set_up`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Dusted {
    /// Masks no letter of it, or no DUST reads it.
    No,
    /// Masks one: its synonyms are asked.
    Masks(Taken),
    /// The set-up of the batch ends there.
    Stops,
}

/// The set-up of a batch: the searched queries with the Seq-loc ids `queries`, in order (`N`: the
/// caller's name of one). `requested`: a request was written before it; `dust` tells of each what
/// DUST does with what its lookup took (`None` for a query that the log does not hold), and is asked
/// without DUST too.
pub(crate) fn set_up<'i, N: Copy>(
    log: &mut ScopeLog,
    queries: impl Iterator<Item = (N, &'i ParsedSeqId)> + Clone,
    requested: bool,
    mut dust: impl FnMut(&mut ScopeLog, N, Option<Answer>) -> Dusted,
) {
    if requested {
        for (_, best) in queries.clone() {
            log.look_up(best);
        }
    }
    for (query, best) in queries {
        let taken = log.look_up(best);
        match dust(log, query, taken) {
            Dusted::No => {}
            Dusted::Masks(of) => log.ask_synonyms(of),
            Dusted::Stops => return,
        }
    }
}

/// The ids of a database sequence by its ordinal id, as the scope has them where it loads it.
pub(crate) type SequenceIds<'i> = dyn Fn(u32) -> Option<LoadedIds> + 'i;

/// The reports of a run in one `-outfmt`, as they ask its scope batch by batch.
#[derive(Clone, Debug)]
pub(crate) struct Reports {
    lookups: Lookups,
    /// The results held for a later one's making ([`Order::Structured`]), and the query that the
    /// first of them shows.
    held: Vec<QueryResult>,
    /// Whether the run's archive looked the records up.
    archived: bool,
    /// What SAM's lookup of each query by another id than its Seq-loc's found ([`named_query`]).
    named: Vec<(usize, Answer)>,
}

impl Reports {
    pub(crate) fn of(lookups: Lookups) -> Self {
        Self {
            lookups,
            held: Vec::new(),
            archived: false,
            named: Vec::new(),
        }
    }

    /// The queries that SAM looked up by another id than their Seq-loc's since the last call, each
    /// with what it found.
    pub(crate) fn take_named(&mut self) -> Vec<(usize, Answer)> {
        std::mem::take(&mut self.named)
    }

    pub(crate) fn lookups(&self) -> Lookups {
        self.lookups
    }

    /// The results `results` of a batch (or of one round of it) are prefetched, reported and read
    /// for a PSSM: `log`, the scope's, which holds the batch; `ids`, of the database sequences;
    /// `(limit, seq_aligns)`, the run's `PRE_FETCH_SEQS_LIMIT` and the Seq-aligns of the batch.
    pub(crate) fn report(
        &mut self,
        log: &mut ScopeLog,
        results: &[QueryResult],
        ids: &SequenceIds<'_>,
        (limit, seq_aligns): (Option<i32>, usize),
    ) {
        if self.lookups.prefetch.runs_at(limit, seq_aligns) {
            let subjects = || results.iter().flat_map(|result| &result.hits);
            for hit in subjects() {
                load(log, hit.subject, ids);
            }
            for hit in subjects() {
                look_up(log, hit.subject, ids);
            }
        }
        for result in results {
            self.report_query(log, result, ids);
        }
        for hit in (results.iter().flat_map(|result| &result.hits)).filter(|hit| hit.included) {
            look_up(log, hit.subject, ids);
        }
    }

    /// The report of the query of `result`.
    fn report_query(&mut self, log: &mut ScopeLog, result: &QueryResult, ids: &SequenceIds<'_>) {
        match self.lookups.order {
            Order::Structured { held: false } => {
                Self::write_structured(log, result.shown, result, ids);
            }
            Order::Structured { held: true } => {
                if !result.joins {
                    self.make_held(log, ids);
                }
                self.held.push(result.clone());
            }
            Order::Pairwise { headings } => {
                look_up_query(log, result.query);
                self.write_lines(log, result, ids);
                for hit in result.hits.iter().filter(|hit| hit.reported) {
                    let found = look_up_written(log, hit.subject, hit.aligned, ids);
                    if headings {
                        self.write_title(log, found, hit.aligned, result);
                    }
                }
            }
            Order::Table | Order::Organism => {
                look_up_query(log, result.query);
                for hit in result.hits.iter().filter(|hit| hit.reported) {
                    let found = look_up(log, hit.subject, ids);
                    if self.lookups.order == Order::Organism {
                        self.write_title(log, found, Described::Yes, result);
                    }
                }
            }
            Order::Sam if result.aligned => {
                let named = named_query(log, result.query);
                self.named.extend(named.map(|found| (result.query, found)));
                look_up_named(log, Taken::Query(result.query));
                for hit in result.hits.iter().filter(|hit| hit.reported) {
                    load(log, hit.subject, ids);
                    look_up_named(log, hit.subject);
                }
            }
            Order::Records if !std::mem::replace(&mut self.archived, true) => {
                let records = log.records();
                let subjects = records
                    .iter()
                    .filter(|(of, _)| matches!(of, Taken::Record(_)));
                let best: Vec<ParsedSeqId> = subjects.map(|(_, ids)| ids.best.clone()).collect();
                for best in &best {
                    log.look_up(best);
                }
            }
            Order::Sam | Order::Records | Order::SeqAligns => {}
        }
    }

    /// The results held are written: by a result that does not join them, or at the run's end.
    pub(crate) fn make_held(&mut self, log: &mut ScopeLog, ids: &SequenceIds<'_>) {
        let held = std::mem::take(&mut self.held);
        let shown = held.first().map(|first| first.shown);
        for result in &held {
            Self::write_structured(log, shown.unwrap_or(result.shown), result, ids);
        }
    }

    /// Holds the result `result` of a query of a batch before (its hits are none that the log
    /// follows), which the caller did not tell then.
    pub(crate) fn hold(&mut self, result: QueryResult) {
        let at = (self.held).partition_point(|held| held.query < result.query);
        if self.held.get(at).map(|held| held.query) != Some(result.query) {
            self.held.insert(at, result);
        }
    }

    /// The report of outfmt 5 and 13 to 16 of `result`, which shows the query `shown`.
    fn write_structured(
        log: &mut ScopeLog,
        shown: usize,
        result: &QueryResult,
        ids: &SequenceIds<'_>,
    ) {
        if let Some(Answer::Of(of)) = look_up_query(log, shown) {
            log.title(of, true);
        }
        for hit in result.hits.iter().filter(|hit| hit.reported) {
            if let Some(Answer::Of(of)) = look_up(log, hit.subject, ids) {
                log.title(of, true);
            }
        }
    }

    /// The description lines of `result`.
    fn write_lines(&self, log: &mut ScopeLog, result: &QueryResult, ids: &SequenceIds<'_>) {
        let lines = |hit: &&Hit| hit.reported && hit.line != Described::No;
        for hit in result.hits.iter().filter(lines) {
            let found = look_up_written(log, hit.subject, hit.line, ids);
            let Some(Answer::Of(of)) = found else {
                continue;
            };
            let Some(display) = display_id(log, of) else {
                continue;
            };
            let sure = hit.line == Described::Yes && self.in_order(result);
            let titled = match sure {
                true => log.look_up(&display),
                false => may_look_up(log, &display),
            };
            self.write_title(log, titled, hit.line, result);
        }
    }

    /// Whether the hits of `result` that the log follows are written in the order in which it has
    /// them.
    fn in_order(&self, result: &QueryResult) -> bool {
        !self.lookups.sorted || result.hits.len() < 2
    }

    /// The report of `result` writes the title of what `found` tells, where `written` says so.
    fn write_title(
        &self,
        log: &mut ScopeLog,
        found: Option<Answer>,
        written: Described,
        result: &QueryResult,
    ) {
        if let (Some(Answer::Of(of)), Described::Yes | Described::Maybe) = (found, written) {
            log.title(of, written == Described::Yes && self.in_order(result));
        }
    }
}

/// The Seq-loc or Seq-align id of the record `of` of the log.
fn best_id(log: &ScopeLog, of: Taken) -> Option<ParsedSeqId> {
    log.ids_of(of).map(|ids| ids.best.clone())
}

/// The id by which a description line writes and looks up what it shows of the record `of`.
fn display_id(log: &ScopeLog, of: Taken) -> Option<ParsedSeqId> {
    find_best(&log.ids_of(of)?.ids, text_score).cloned()
}

/// The scope loads the database sequence `subject`, unless it finds a query for its id.
fn load(log: &mut ScopeLog, subject: Taken, ids: &SequenceIds<'_>) {
    let Taken::Sequence(ordinal) = subject else {
        return;
    };
    if log.holds(subject) {
        return;
    }
    if let Some(ids) = ids(ordinal).filter(|ids| !ids.found) {
        log.load(subject, &ids);
    }
}

/// The Seq-align id of the hit `subject`.
fn align_id(log: &ScopeLog, subject: Taken, ids: &SequenceIds<'_>) -> Option<ParsedSeqId> {
    best_id(log, subject).or_else(|| match subject {
        // A sequence that a query is found for.
        Taken::Sequence(ordinal) => Some(ids(ordinal)?.bioseq.best.clone()),
        _ => None,
    })
}

/// The lookup of the hit `subject` by its Seq-align id: what it finds, a sequence that nothing
/// found before loaded as itself.
fn look_up(log: &mut ScopeLog, subject: Taken, ids: &SequenceIds<'_>) -> Option<Answer> {
    load(log, subject, ids);
    let best = align_id(log, subject, ids)?;
    log.look_up(&best)
}

/// `look_up` for what a report writes of the hit (`written`: a description line or an alignment).
fn look_up_written(
    log: &mut ScopeLog,
    subject: Taken,
    written: Described,
    ids: &SequenceIds<'_>,
) -> Option<Answer> {
    match written {
        Described::Yes => look_up(log, subject, ids),
        Described::Maybe => {
            let best = align_id(log, subject, ids)?;
            may_look_up(log, &best)
        }
        Described::No => None,
    }
}

/// A lookup of `id` that the report may make: what it finds.
fn may_look_up(log: &mut ScopeLog, id: &ParsedSeqId) -> Option<Answer> {
    let found = log.peek(id);
    log.may_look_up(id);
    found
}

/// The lookup of the query `query` by its Seq-loc id; `None` for one that the log does not hold.
fn look_up_query(log: &mut ScopeLog, query: usize) -> Option<Answer> {
    let best = best_id(log, Taken::Query(query))?;
    log.look_up(&best)
}

/// SAM's lookup of the record `of`: by its accession with a version, of the ids of the record that
/// its Seq-loc or Seq-align id finds then.
fn look_up_named(log: &mut ScopeLog, of: Taken) {
    if let Some(named) = sam_name(log, of) {
        log.look_up(&named);
    }
}

/// The id by which SAM names and looks up the record `of` ([`look_up_named`]).
fn sam_name(log: &ScopeLog, of: Taken) -> Option<ParsedSeqId> {
    let best = best_id(log, of)?;
    let found = match log.peek(&best) {
        Some(Answer::Of(found)) => found,
        _ => of,
    };
    let ids = &log.ids_of(found)?.ids;
    Some(crate::report::db_subject::forced_accession(&best, ids).clone())
}

/// What SAM's lookup of the query `query` by its accession with a version finds, whose length it
/// writes for the query, where the query's Seq-loc id is another one (a GI): a synonym of another
/// record, or an id of that record itself.
pub(crate) fn named_query(log: &ScopeLog, query: usize) -> Option<Answer> {
    let of = Taken::Query(query);
    let named = sam_name(log, of)?;
    if best_id(log, of).as_ref() == Some(&named) {
        return None;
    }
    log.peek(&named)
}

#[cfg(test)]
#[path = "lookup_order_tests.rs"]
mod tests;
