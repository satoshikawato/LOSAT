//! psiblast's held database report written where NCBI makes it (XML2 and JSON with `-db`,
//! `report::blast_xml2::reports_held`): NCBI holds a query's report, all its rounds, until the
//! next query's first result arrives or the epilog, and loads each `Hit`'s subject there
//! (`report::db_subject::HitLoads::made`), so the record that a `Hit` writes is the one that its
//! load gives at that point, not at the round that found it. LOSAT keeps each round's `Search`
//! as its results ([`HeldSearch`]: its `Hit`s' records, rows and HSPs, not the report's bytes) and
//! writes the report from them with the made report's answers ([`write_held_report`]).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410

use std::sync::Arc;

use anyhow::{bail, Result};

use super::blast_xml::write_hsp;
use super::hsp::BlastpHsp;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::subjects::SubjectNames;
use crate::report::blast_xml::{
    QueryMask, ResultSet, StructuredXml, XmlHit, XmlQuery, XmlRun, XmlStats,
};
use crate::report::blast_xml2::{HeldHitText, Xml2Run};
use crate::report::db_subject::{HeldMade, HitLoad, ParsedSubject};
use crate::report::pairwise::PairwiseHit;
use crate::report::record::ProgramType;
use crate::seqdb::DbSequence;

/// One round's `Search` of a held database report, as LOSAT keeps it until NCBI makes the report,
/// which can be in a later call whose queries are others: the id, title and length that its
/// query shows (`id`, `title`, `len`), its statistics, message and masks, its result set
/// (`ResultSet::of_batch`: whether its batch was searched), whether it joins the report of the round before (`joins`,
/// `XmlQuery::joins_held`: the document numbers the rounds of one report by it), its `Hit`s
/// in the order of the report, and the run of the call that found it (`run`: a made report's
/// head is its first `Search`'s, [`with_head_params`]).
pub(crate) struct HeldSearch {
    pub id: Vec<u8>,
    pub title: Vec<u8>,
    pub len: i32,
    pub stats: XmlStats,
    pub message: Option<Vec<u8>>,
    pub masks: Vec<QueryMask>,
    pub result: ResultSet,
    pub joins: bool,
    pub hits: Vec<HeldSearchHit>,
    pub run: Arc<HeldRun>,
}

/// The run of the call that kept a [`HeldSearch`], as the call's documents read it: its
/// `XmlRun` (owned: the call's arguments end with it, [`HeldRun::xml_run`]), the parameters of
/// its XML2 and JSON writer (`params`, `StructuredXml::run_params`; `None` for BLAST XML), and
/// the flags of its HSPs (`flags`: `BlastpXml::query_other_coding` and
/// `BlastpXml::program_type`, `write_held_report`).
pub(crate) struct HeldRun {
    program: &'static str,
    app: &'static str,
    version: String,
    reference: &'static str,
    db_name: Vec<u8>,
    matrix: Option<String>,
    expect: f64,
    gap_open: i32,
    gap_extend: i32,
    reward_penalty: Option<(i32, i32)>,
    filter: Vec<u8>,
    pattern: Option<Vec<u8>>,
    db_num: i64,
    db_len: i64,
    db_len_overflow: bool,
    db_lines: Vec<Vec<u8>>,
    positives: Option<FormattingMatrix>,
    pub params: Option<Xml2Run>,
    pub flags: (Option<i32>, Option<ProgramType>),
}

impl HeldRun {
    /// The run `run` of a call whose writer has the parameters `params`, with the flags `flags`.
    pub(crate) fn of(
        run: &XmlRun<'_>,
        params: Option<Xml2Run>,
        flags: (Option<i32>, Option<ProgramType>),
    ) -> Self {
        HeldRun {
            program: run.program,
            app: run.app,
            version: run.version.to_owned(),
            reference: run.reference,
            db_name: run.db_name.to_vec(),
            matrix: run.matrix.map(str::to_owned),
            expect: run.expect,
            gap_open: run.gap_open,
            gap_extend: run.gap_extend,
            reward_penalty: run.reward_penalty,
            filter: run.filter.to_vec(),
            pattern: run.pattern.map(<[u8]>::to_vec),
            db_num: run.db_num,
            db_len: run.db_len,
            db_len_overflow: run.db_len_overflow,
            db_lines: run.db_lines.to_vec(),
            positives: run.positives.cloned(),
            params,
            flags,
        }
    }

    /// The `XmlRun` that the call's documents read.
    pub(crate) fn xml_run(&self) -> XmlRun<'_> {
        XmlRun {
            program: self.program,
            app: self.app,
            version: &self.version,
            reference: self.reference,
            db_name: &self.db_name,
            matrix: self.matrix.as_deref(),
            expect: self.expect,
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            reward_penalty: self.reward_penalty,
            filter: &self.filter,
            pattern: self.pattern.as_deref(),
            db_num: self.db_num,
            db_len: self.db_len,
            db_len_overflow: self.db_len_overflow,
            db_lines: &self.db_lines,
            positives: self.positives.as_ref(),
        }
    }
}

/// Runs `write` on `document` with the XML2 parameters of `head` (the call of a held report's
/// first `Search`, [`HeldRun::params`]) in place of the document's own, which it has again
/// after `write`: a report's head is written by the call that found its first `Search`. The
/// document's own where `head` is `None` (the making call's).
pub(crate) fn with_head_params<W: StructuredXml, T>(
    document: &mut W,
    head: Option<&HeldRun>,
    write: impl FnOnce(&mut W) -> T,
) -> T {
    let mut params = head.and_then(|head| head.params.clone());
    if let Some(params) = params.as_mut() {
        document.swap_params(params);
    }
    let written = write(document);
    if let Some(params) = params.as_mut() {
        document.swap_params(params);
    }
    written
}

/// A `Hit` of a [`HeldSearch`]: the subject that its load asks for (`report::db_subject::HeldHit`:
/// `None` for one without parsed Seq-ids), its ordinal id in the database, and the `Hit` as the
/// call that found it wrote it: its record (`record`, `HeldHit::written`), that record's names
/// and length (`Hit_len`), the rows of its HSPs and its HSPs (the reported ones, in the order of
/// the report; counted on the holder's letters for a holder's record, `HeldLetters::recounted`),
/// and the text of its lookups that the call made for it (`text`, `StructuredXml::hold_hits`;
/// `None` where the call posts nothing or the lookup throws).
pub(crate) struct HeldSearchHit {
    pub subject: Option<std::sync::Arc<ParsedSubject>>,
    pub ordinal: u32,
    pub record: HeldRecord,
    pub names: Box<SubjectNames>,
    pub len: i32,
    pub rows: Vec<PairwiseHit>,
    pub hsps: Vec<BlastpHsp>,
    pub text: Option<HeldHitText>,
}

/// What a run whose reports are written by several calls (psiblast's and deltablast's rounds,
/// deltablast's domain sections, the experimental block search's blocks) hands from call to call:
/// the states of its XML2 and JSON documents (`xml2`), and, by the format's place in the run's
/// outputs, the `Search`es of the held database report that a later call or the rounds' epilog
/// makes (`take_kept`, `put_kept`), and whether the run's calls make their held reports
/// (`makes`, `makes_reports`).
#[derive(Default)]
pub(crate) struct HeldCarries {
    pub xml2: crate::report::blast_xml2::Xml2Carries,
    kept: std::sync::Mutex<Vec<Vec<HeldSearch>>>,
    makes: bool,
}

impl HeldCarries {
    /// The carries of a run whose calls make their held reports where `makes` (each call keeps
    /// its `Search`es and makes them where NCBI makes the report, `BlastpXml::made`), else write
    /// them into the documents' held reports: one path for every call of a run.
    pub(crate) fn making(makes: bool) -> Self {
        HeldCarries {
            makes,
            ..Self::default()
        }
    }

    /// Whether the run's calls make their held reports (`making`).
    pub(crate) fn makes_reports(&self) -> bool {
        self.makes
    }

    /// The `Search`es that the calls before kept for the format at `format`, leaving none.
    pub(crate) fn take_kept(&self, format: usize) -> Vec<HeldSearch> {
        let mut kept = self
            .kept
            .lock()
            .expect("the kept Searches of the run's formats");
        kept.get_mut(format).map(std::mem::take).unwrap_or_default()
    }

    /// Hands the kept `Search`es `searches` of the format at `format` on to the next call.
    pub(crate) fn put_kept(&self, format: usize, searches: Vec<HeldSearch>) {
        let mut kept = self
            .kept
            .lock()
            .expect("the kept Searches of the run's formats");
        if kept.len() <= format {
            kept.resize_with(format + 1, Vec::new);
        }
        kept[format] = searches;
    }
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

impl HeldSearch {
    /// The `Search` that the document writes for this one (`HeldRecords::search`).
    pub(crate) fn xml_query(&self) -> XmlQuery<'_> {
        XmlQuery {
            id: &self.id,
            title: &self.title,
            len: self.len,
            stats: self.stats,
            message: self.message.as_deref(),
            result: self.result,
            masks: &self.masks,
            joins_held: self.joins,
        }
    }
}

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

/// The [`HeldRecords`] of kept `Search`es ([`HeldSearch`]): each `Hit` writes what the call that
/// found it wrote, where the answer at the made point gives that record
/// (`BlastpDatabase::check_held_in` refuses the others before the report is made).
pub(crate) struct KeptRecords;

impl HeldRecords for KeptRecords {
    type Search = HeldSearch;
    type Hit = HeldSearchHit;

    fn search<'s>(&'s self, search: &'s HeldSearch) -> (XmlQuery<'s>, &'s [HeldSearchHit]) {
        (search.xml_query(), &search.hits)
    }

    // A `Hit` without an answer writes the record of the call that found it: a run whose formats
    // refuse a lookup that throws loads nothing (`HitLoads::held_unordered`), and a failed
    // report's `Hit`s past the throw load nothing.
    fn record(&self, hit: &HeldSearchHit, answer: Option<HitLoad>) -> Result<HeldRecord> {
        if answer.is_none() {
            return Ok(hit.record);
        }
        let record = hit.record(answer, |reason| {
            anyhow::anyhow!(
                "LOSAT internal error: the held report's Hit of database sequence {} is refused \
                 where NCBI makes the report: {reason}",
                hit.ordinal
            )
        })?;
        if record != hit.record {
            bail!(
                "LOSAT internal error: the held report's Hit of database sequence {} writes \
                 another record where NCBI makes the report",
                hit.ordinal
            );
        }
        Ok(record)
    }

    fn hit<'s>(
        &'s self,
        hit: &'s HeldSearchHit,
        _: HeldRecord,
    ) -> Result<(XmlHit<'s>, &'s [PairwiseHit])> {
        Ok((XmlHit::of(&hit.names, hit.len), &hit.rows))
    }

    fn hsps(&self, hit: &HeldSearchHit, each: impl FnMut(&BlastpHsp) -> Result<()>) -> Result<()> {
        hit.hsps.iter().try_for_each(each)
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
    fn hit<'s>(
        &'s self,
        hit: &'s Self::Hit,
        record: HeldRecord,
    ) -> Result<(XmlHit<'s>, &'s [PairwiseHit])>;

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
pub(crate) mod tests;
