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
        if let HitLoad::Shown(shown) = answer {
            if let Some((holder, line)) = shown.written() {
                return Ok(Self::Holder(holder, line));
            }
        }
        match subject {
            Some(subject) => subject.fetched(true, answer).map(|()| Self::Own),
            None => Ok(Self::Own),
        }
    }
}

/// What the writer of a held report reads of the run for its `Search`es and `Hit`s.
pub(crate) trait HeldRecords {
    /// The id, title and length that the `Search` of the call's query `query` shows.
    fn query(&self, query: usize) -> (&[u8], &[u8], i32);

    /// The `Hit` that `hit` writes with the record `record`, and the rows of its HSPs in order:
    /// the holder's record, length and letters for a holder (`common::database::ShownHolders`,
    /// `HeldLetters`).
    fn hit(&self, hit: &HeldSearchHit, record: HeldRecord) -> Result<(XmlHit<'_>, &[PairwiseHit])>;

    /// The refusal of `hit`, whose load LOSAT refuses for `reason` (`HeldRecord::of`).
    fn refusal(&self, hit: &HeldSearchHit, reason: String) -> anyhow::Error;
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
/// Writes the held report `searches` (its rounds' `Search`es, in order) through `document` of the
/// run `run` to `out` where NCBI makes it, with that point's answers `made`
/// (`HitLoads::made`: by place among the report's `Hit`s, those of every `Search` in order): each
/// `Hit` the record that its answer gives ([`HeldRecord::of`]) as `records` reads it, its HSPs as
/// a round's document writes them (`blast_xml::write_hsp`, with `flags`:
/// `BlastpXml::query_other_coding` and `BlastpXml::program_type`). A `Hit` whose lookup throws
/// fails the report there (`XmlHit::lookup_throws`, `HeldMade::thrown`): no `Hit` after it is
/// made.
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the rounds keep it from the next step on")
)]
pub(crate) fn write_held_report<W: StructuredXml, R: HeldRecords>(
    (document, run): (&mut W, &XmlRun<'_>),
    searches: &[HeldSearch],
    made: &HeldMade,
    (records, flags): (
        &R,
        (Option<i32>, Option<crate::report::record::ProgramType>),
    ),
    out: &mut Vec<u8>,
) -> Result<()> {
    let hits: usize = searches.iter().map(|search| search.hits.len()).sum();
    if hits != made.hits.len() {
        bail!(
            "the held report keeps {hits} Hits where NCBI makes {}",
            made.hits.len()
        );
    }
    let mut answers = made.answers.iter().copied();
    for search in searches {
        let (id, title, len) = records.query(search.query);
        let query = XmlQuery {
            id,
            title,
            len,
            stats: search.stats,
            message: search.message.as_deref(),
            result: ResultSet::of_batch(search.searched),
            masks: &search.masks,
            joins_held: search.joins,
        };
        document.query(run, &query, out, |sink| {
            for hit in &search.hits {
                let Some(answer) = answers.next() else {
                    bail!("a Hit of the held report has no answer where NCBI makes it");
                };
                let record = HeldRecord::of(hit.subject.as_deref(), answer)
                    .map_err(|reason| records.refusal(hit, reason))?;
                let (written, rows) = records.hit(hit, record)?;
                sink.hit(&written, |hsps| {
                    let mut rows = rows.iter();
                    for hsp in &hit.hsps {
                        write_hsp(hsps, hsp, rows.next(), flags)?;
                    }
                    Ok(())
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
