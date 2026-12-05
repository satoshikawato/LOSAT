//! psiblast's held database report written where NCBI makes it (XML2 and JSON with `-db`,
//! `report::blast_xml2::reports_held`): NCBI holds a query's report, all its rounds, until the
//! next query's first result arrives or the epilog, and loads each `Hit`'s subject there
//! (`report::db_subject::HitLoads::made`), so the record that a `Hit` writes is the one that its
//! load gives at that point, not at the round that found it. LOSAT keeps each round's `Search`
//! as its results ([`HeldSearch`]: the HSPs, not their bytes) and writes the report from them
//! with the made report's answers ([`write_held_report`]).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410

use anyhow::{bail, Result};

use super::blast_xml::write_hsp;
use super::hsp::BlastpHsp;
use crate::report::blast_xml::{
    QueryMask, ResultSet, StructuredXml, XmlHit, XmlQuery, XmlRun, XmlStats,
};
use crate::report::db_subject::{HeldMade, HitLoad, ParsedSubject};
use crate::report::pairwise::PairwiseHit;
use crate::seqdb::DbSequence;

/// One round's `Search` of a held database report, as LOSAT keeps it until NCBI makes the report:
/// the call's query whose result it is (`query`, whose id, title and length the `Search` shows,
/// [`HeldRecords::query`]), its statistics, message and masks, whether its batch was searched
/// (`ResultSet::of_batch`), whether it joins the report of the round before (`joins`,
/// `XmlQuery::joins_held`: the document numbers the rounds of one report by it), and its `Hit`s
/// in the order of the report.
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the rounds keep it from the next step on")
)]
pub(crate) struct HeldSearch {
    pub query: usize,
    pub stats: XmlStats,
    pub message: Option<Vec<u8>>,
    pub masks: Vec<QueryMask>,
    pub searched: bool,
    pub joins: bool,
    pub hits: Vec<HeldSearchHit>,
}

/// A `Hit` of a [`HeldSearch`]: the subject that its load asks for (`report::db_subject::HeldHit`:
/// `None` for one without parsed Seq-ids), its ordinal id in the database, and its HSPs (the
/// reported ones, in the order of the report), moved out of the round's hit list.
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the rounds keep it from the next step on")
)]
pub(crate) struct HeldSearchHit {
    pub subject: Option<std::sync::Arc<ParsedSubject>>,
    pub ordinal: u32,
    pub hsps: Vec<BlastpHsp>,
}

/// The record that a held report's `Hit` writes where NCBI makes the report: the subject's own,
/// or a holder's, another sequence whose Bioseq the `Hit`'s load gave and whose record LOSAT
/// writes (`ShownInstead::written`: the holder and its line).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HeldRecord {
    Own,
    Holder(DbSequence, usize),
}

impl HeldRecord {
    /// The record of a `Hit` of the subject `subject` (`None`: without parsed Seq-ids, which every
    /// load finds as itself) whose load gave `answer` where the report is made: a holder whose
    /// record LOSAT writes, else the subject's own, unless the load is refused as a report's own
    /// `Hit`'s is (`ParsedSubject::fetched`, with the taxonomy texts that the `Hit` reads).
    pub(crate) fn of(subject: Option<&ParsedSubject>, answer: HitLoad) -> Result<Self, String> {
        match (Self::written(answer), subject) {
            (Self::Own, Some(subject)) => subject.fetched(true, answer).map(|()| Self::Own),
            (record, _) => Ok(record),
        }
    }

    /// The record that `answer` gives a `Hit` without the checks of its load (`of`): a holder
    /// whose record LOSAT writes (`ShownInstead::written`), else the subject's own.
    pub(crate) fn written(answer: HitLoad) -> Self {
        match answer {
            HitLoad::Shown(shown) => shown
                .written()
                .map_or(Self::Own, |(holder, line)| Self::Holder(holder, line)),
            _ => Self::Own,
        }
    }
}

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the rounds keep it from the next step on")
)]
impl HeldSearch {
    /// The `Search` that the document writes for this one, whose query shows the id, title and
    /// length `shown` (`HeldRecords::search`).
    pub(crate) fn xml_query<'s>(
        &'s self,
        (id, title, len): (&'s [u8], &'s [u8], i32),
    ) -> XmlQuery<'s> {
        XmlQuery {
            id,
            title,
            len,
            stats: self.stats,
            message: self.message.as_deref(),
            result: ResultSet::of_batch(self.searched),
            masks: &self.masks,
            joins_held: self.joins,
        }
    }
}

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the rounds keep it from the next step on")
)]
impl HeldSearchHit {
    /// [`HeldRecords::record`] of a `Hit` that an earlier call found: [`HeldRecord::of`] its
    /// answer, the refusal of its load as `refusal` words it; a `Hit` without an answer is
    /// LOSAT's error.
    pub(crate) fn record(
        &self,
        answer: Option<HitLoad>,
        refusal: impl FnOnce(String) -> anyhow::Error,
    ) -> Result<HeldRecord> {
        let Some(answer) = answer else {
            bail!("a Hit of the held report has no answer where NCBI makes it");
        };
        HeldRecord::of(self.subject.as_deref(), answer).map_err(refusal)
    }
}

/// What the writer of a held report reads of the run for its `Search`es and `Hit`s: those that
/// the call of the report keeps in its hit lists (`blast_xml::write_documents`), or those that a
/// round kept for a later call ([`HeldSearch`]).
pub(crate) trait HeldRecords {
    /// A kept `Search` and a `Hit` of it.
    type Search;
    type Hit;

    /// The `Search` that `search` writes (its query's id, title and length, statistics, message,
    /// masks, `XmlQuery::joins_held`), and its `Hit`s in the order of the report.
    fn search<'s>(&'s self, search: &'s Self::Search) -> (XmlQuery<'s>, &'s [Self::Hit]);

    /// The record that `hit` writes where NCBI makes the report, whose load there gave `answer`
    /// (`HeldMade::answers`; `None` past the answers): [`HeldRecord::of`] for a `Hit` that an
    /// earlier call found, or LOSAT's refusal (the words of `ParsedSubject::fetched`).
    fn record(&self, hit: &Self::Hit, answer: Option<HitLoad>) -> Result<HeldRecord>;

    /// The `Hit` that `hit` writes with the record `record`, and the rows of its HSPs in order:
    /// the holder's record, length and letters for a holder (`common::database::ShownHolders`,
    /// `HeldLetters`).
    fn hit(&self, hit: &Self::Hit, record: HeldRecord) -> Result<(XmlHit<'_>, &[PairwiseHit])>;

    /// Hands the HSPs of `hit` to `each`, in the order of the report.
    fn hsps(&self, hit: &Self::Hit, each: impl FnMut(&BlastpHsp) -> Result<()>) -> Result<()>;
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
/// Writes the held report `searches` (its rounds' `Search`es, in order) through `document` of the
/// run `run` to `out` where NCBI makes it, with that point's answers `made`
/// (`HitLoads::made`: by place among the report's `Hit`s, those of every `Search` in order): each
/// `Hit` the record that its answer gives ([`HeldRecords::record`]) as `records` reads it, its HSPs
/// as a round's document writes them (`blast_xml::write_hsp`, with `flags`:
/// `BlastpXml::query_other_coding` and `BlastpXml::program_type`), after `made_hit` took the `Hit`
/// (the texts of its lookups, `StructuredXml::hold_hits`). A `Hit` whose lookup throws fails the
/// report there (`XmlHit::lookup_throws`, `HeldMade::thrown`): no `Hit` after it is made.
pub(crate) fn write_held_report<W: StructuredXml, R: HeldRecords>(
    (document, run): (&mut W, &XmlRun<'_>),
    (records, searches): (&R, &[R::Search]),
    made: &HeldMade,
    flags: (Option<i32>, Option<crate::report::record::ProgramType>),
    out: &mut Vec<u8>,
    mut made_hit: impl FnMut(&R::Hit, &XmlHit<'_>) -> Result<()>,
) -> Result<()> {
    let hits: usize = searches
        .iter()
        .map(|search| records.search(search).1.len())
        .sum();
    if hits != made.hits.len() {
        bail!(
            "the held report keeps {hits} Hits where NCBI makes {}",
            made.hits.len()
        );
    }
    let mut answers = made.answers.iter().copied();
    for search in searches {
        let (query, hits) = records.search(search);
        document.query(run, &query, out, |sink| {
            for hit in hits {
                let record = records.record(hit, answers.next())?;
                let (written, rows) = records.hit(hit, record)?;
                made_hit(hit, &written)?;
                sink.hit(&written, |hsps| {
                    let mut rows = rows.iter();
                    records.hsps(hit, |hsp| write_hsp(hsps, hsp, rows.next(), flags))
                })?;
            }
            Ok(())
        })?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "held_report_tests.rs"]
mod tests;
