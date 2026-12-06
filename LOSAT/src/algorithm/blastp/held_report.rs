//! psiblast's held database report written where NCBI makes it (XML2 and JSON with `-db`,
//! `report::blast_xml2::reports_held`): NCBI holds a query's report, all its rounds, until the
//! next query's first result arrives or the epilog, and loads each `Hit`'s subject there
//! (`report::db_subject::HitLoads::made`), so the record that a `Hit` writes is the one that its
//! load gives at that point, not at the round that found it. LOSAT keeps each round's `Search`
//! as its results ([`HeldSearch`]: its `Hit`s' records, rows and HSPs, not the report's bytes) and
//! writes the report from them with the made report's answers ([`write_held_report`]). What the
//! report calls of such a run (psiblast's and deltablast's rounds, deltablast's domain sections,
//! the experimental block search's blocks) hand from call to call is [`HeldCarries`]: the states
//! of the documents, the kept `Search`es, and the `Hit`s of the held report, which NCBI loads
//! where it makes the report.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410

use std::sync::Arc;

use anyhow::{bail, Result};

use super::blast_xml::write_hsp;
use super::hsp::BlastpHsp;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::subjects::{HitNames, SubjectNames};
use crate::report::blast_xml::{
    QueryMask, ResultSet, StructuredXml, XmlHit, XmlQuery, XmlRun, XmlStats,
};
use crate::report::blast_xml2::{HeldHitText, Xml2Run};
use crate::report::db_subject::{HeldCarry, HeldKey, HeldMade, HitLoad, ParsedSubject};
use crate::report::pairwise::PairwiseHit;
use crate::report::record::ProgramType;
use crate::seqdb::DbSequence;

/// One round's `Search` of a held database report, as LOSAT keeps it until NCBI makes the report,
/// which can be in a later call whose queries are others: the id, title and length that its
/// query shows (`id`, `title`, `len`), its statistics, message and masks, its result set
/// (`ResultSet::of_batch`: whether its batch was searched), whether it joins the report of the round before (`joins`,
/// `XmlQuery::joins_held`: the document numbers the rounds of one report by it), its `Hit`s
/// in the order of the report, the run of the call that found it (`run`: a made report's head is
/// its first `Search`'s, [`with_head_params`]), and the database whose walk loads its `Hit`s
/// (`of`: the made report's answers of that walk are its `Hit`s', [`write_held_report`]).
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
    pub of: HeldOf,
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
    pub names: HitNames,
    pub len: i32,
    pub rows: Vec<PairwiseHit>,
    pub hsps: Vec<BlastpHsp>,
    pub text: Option<HeldHitText>,
}

/// What a run whose reports are written by several calls (psiblast's and deltablast's rounds,
/// deltablast's domain sections, the experimental block search's blocks) hands from call to call,
/// in the order NCBI's formatter receives their results: the states of its XML2 and JSON documents
/// (`xml2`), and, by the format's place in the run's outputs, the `Search`es of the held database
/// report that a later call or the rounds' epilog makes (`take_kept`, `put_kept`), and the `Hit`s
/// of the report held at the end of the call before (`take_held_hits`, `put_held_hits`), which the
/// next call whose result is another query's, or the rounds' epilog, loads. One carry for every
/// call that writes such a report (each of psiblast's rounds, each of deltablast's results of
/// round 1 and its later rounds, each of deltablast's domain sections): every call keeps its
/// `Search`es and makes the held report where NCBI makes it, and every held `Hit` is checked
/// there, in the walk of its database ([`HeldOf`]).
#[derive(Default)]
pub(crate) struct HeldCarries {
    pub xml2: crate::report::blast_xml2::Xml2Carries,
    kept: std::sync::Mutex<Vec<Vec<HeldSearch>>>,
    held: std::sync::Mutex<HeldCarry>,
    domain: std::sync::Mutex<HeldCarry>,
}

/// The database whose `Hit`s of a held report a carry holds: `-db`'s (`Db`), or the domain
/// database's of deltablast's `-show_domain_hits` (`Domain`, its domain sections' `Hit`s, which
/// NCBI makes with the query's `-db` results in one report, before them; the domain database's
/// walk loads them, at the next domain section's arrival or the epilog).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum HeldOf {
    #[default]
    Db,
    Domain,
}

impl HeldCarries {
    fn place(&self, of: HeldOf) -> &std::sync::Mutex<HeldCarry> {
        match of {
            HeldOf::Db => &self.held,
            HeldOf::Domain => &self.domain,
        }
    }

    /// The `Hit`s of database `of` of the held report that the calls before handed on, leaving
    /// none.
    pub(crate) fn take_held_hits(&self, of: HeldOf) -> HeldCarry {
        std::mem::take(&mut *self.place(of).lock().expect("the held report's Hits"))
    }

    /// Hands the `Hit`s of database `of` of the report held at the call's end, `held`, on to the
    /// next call.
    pub(crate) fn put_held_hits(&self, of: HeldOf, held: HeldCarry) {
        *self.place(of).lock().expect("the held report's Hits") = held;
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
/// a holder's, another sequence whose Bioseq the `Hit`'s load gave and whose record LOSAT
/// writes (`ShownInstead::written`: the holder and its line), or that of the query that the
/// scope where the report is made finds for the `Hit`'s Seq-align id (`Found`: nothing of the
/// database sequence is loaded there, `CallReads::held_found`; [`MadeRecord::of_found`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HeldRecord {
    Own,
    Holder(DbSequence, usize),
    Found,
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

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// The form in which a held report's `Hit` that an earlier call found writes a record other than
/// the one that call wrote (`HeldSearchHit::record`), as NCBI writes it where it makes the report
/// ([`MadeHolders::form`]): the record's names and length (`Hit_len`). Its HSPs and their rows
/// stay as kept: where the report's query is dropped (`Xml2Run::query_dropped`, every held report
/// of psiblast's and deltablast's FASTA queries against a database), NCBI's `catch` writes of each
/// HSP the Seq-align's scores and engine count of identities alone (`write_caught_hsp`), which no
/// record changes.
pub(crate) struct HeldForm {
    pub names: SubjectNames,
    pub len: i32,
}

/// What makes the form of a held report's `Hit` whose answer where NCBI makes the report gives
/// another record than the call that found it wrote ([`HeldForm`]), built where the database is.
pub(crate) trait MadeHolders {
    /// Whether the scope where the report is made answers the `Hit` at `key` of the walk that
    /// made it with a query (`HeldRecord::Found`).
    fn answers_query(&self, key: HeldKey) -> bool;

    /// The form of `hit` of the kept `Search` `search` with the record `record`, the `Hit` at
    /// `key` of the walk that made the report (`HeldMade::hits`).
    fn form(
        &self,
        search: &HeldSearch,
        hit: &HeldSearchHit,
        record: HeldRecord,
        key: HeldKey,
    ) -> Result<HeldForm>;
}

/// No form of another record: LOSAT's error (`BlastpDatabase::check_held_in` refuses such an
/// answer before the report is made).
pub(crate) struct NoForms;

impl MadeHolders for NoForms {
    fn answers_query(&self, _: HeldKey) -> bool {
        false
    }

    fn form(
        &self,
        _: &HeldSearch,
        hit: &HeldSearchHit,
        _: HeldRecord,
        _: HeldKey,
    ) -> Result<HeldForm> {
        bail!(
            "LOSAT internal error: the held report's Hit of database sequence {} writes another \
             record where NCBI makes the report",
            hit.ordinal
        )
    }
}

/// The record that a `Hit` that the calls before handed on writes where the call made its report
/// (`HeldKey::Carried(place)`), other than the one that the call that found it wrote: its
/// record's names and length as NCBI's walk reads them there (`BlastpDatabase::check_held_in`,
/// the one producer, which checks that record as a call's own).
#[derive(Clone)]
pub(crate) struct MadeRecord {
    pub place: usize,
    pub record: HeldRecord,
    pub names: SubjectNames,
    pub len: i32,
}

impl MadeRecord {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:466,513-515
    /// The record of the `Hit` at place `place` of those that the calls before handed on, whose
    /// Seq-align id (of FASTA form `alignment_fasta`) the scope where its report is made finds as
    /// the query `query` (`None`: as several queries): that query's names
    /// (`SubjectNames::of_found_query`) and length. Where the scope finds several queries, NCBI
    /// takes the better weak match or throws its conflict of TSEs, which LOSAT does not tell
    /// apart: the `Err` is the end of LOSAT's refusal of the `Hit`'s database sequence.
    pub(crate) fn of_found(
        place: usize,
        query: Option<crate::report::query_bioseq::QueryRecordRef<'_>>,
        alignment_fasta: Vec<u8>,
    ) -> Result<Self, String> {
        let Some(query) = query else {
            return Err(
                "has a Seq-align id that the scope of the query whose report arrives \
                        where NCBI BLAST+ makes the held XML2 or JSON report (outfmt 13 to 16) \
                        finds as several queries of its batch: NCBI BLAST+ 2.17.0 then writes \
                        the record of one of them or stops, which LOSAT does not tell apart"
                    .to_string(),
            );
        };
        let names =
            SubjectNames::of_found_query(query, true, alignment_fasta).map_err(|refusal| {
                format!(
                    "is found as a query whose title has {} where NCBI BLAST+ makes the held XML2 \
                 or JSON report (outfmt 13 to 16)",
                    refusal.describe()
                )
            })?;
        Ok(MadeRecord {
            place,
            record: HeldRecord::Found,
            names,
            len: i32::try_from(query.length).map_err(|error| error.to_string())?,
        })
    }
}

/// The [`MadeHolders`] of a call: the records that its walk gives the `Hit`s that the calls before
/// handed on where it made their report (`MadeRecord`, by place).
pub(crate) struct MadeForms<'r>(pub &'r [MadeRecord]);

impl MadeHolders for MadeForms<'_> {
    fn answers_query(&self, key: HeldKey) -> bool {
        let HeldKey::Carried(place) = key else {
            return false;
        };
        self.0
            .iter()
            .any(|made| made.place == place && made.record == HeldRecord::Found)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:271-318
    // Where the query stays in the scope (psiblast's `-in_pssm` and `-in_msa`), NCBI counts the
    // identities and positives again on the record's letters: LOSAT does not write that form.
    fn form(
        &self,
        search: &HeldSearch,
        hit: &HeldSearchHit,
        record: HeldRecord,
        key: HeldKey,
    ) -> Result<HeldForm> {
        let made = match key {
            HeldKey::Carried(place) => self
                .0
                .iter()
                .find(|made| made.place == place && made.record == record),
            HeldKey::Key(_) => None,
        };
        let Some(made) = made else {
            return NoForms.form(search, hit, record, key);
        };
        if !search
            .run
            .params
            .as_ref()
            .is_some_and(|params| params.query_dropped)
        {
            bail!(
                "a Hit of database sequence {} of a held report whose query stays in the scope \
                 writes another record where NCBI BLAST+ makes the report, whose identities \
                 NCBI BLAST+ 2.17.0 counts again on that record's letters: this is not \
                 supported by LOSAT",
                hit.ordinal
            );
        }
        Ok(HeldForm {
            names: made.names.clone(),
            len: made.len,
        })
    }
}

/// The [`HeldRecords`] of kept `Search`es ([`HeldSearch`]): each `Hit` writes the record that its
/// answer at the made point gives ([`HeldRecord::of`]), as the call that found it wrote it where
/// that is its record, else in the form that the holders make (`MadeHolders::form`).
pub(crate) struct KeptRecords<'h>(pub &'h dyn MadeHolders);

impl HeldRecords for KeptRecords<'_> {
    type Search = HeldSearch;
    type Hit = HeldSearchHit;

    fn search<'s>(&'s self, search: &'s HeldSearch) -> (XmlQuery<'s>, &'s [HeldSearchHit]) {
        (search.xml_query(), &search.hits)
    }

    fn of(&self, search: &HeldSearch) -> HeldOf {
        search.of
    }

    // A `Hit` without an answer writes the record of the call that found it: a run whose formats
    // refuse a lookup that throws loads nothing (`HitLoads::held_unordered`), and a failed
    // report's `Hit`s past the throw load nothing.
    fn record(
        &self,
        hit: &HeldSearchHit,
        answer: Option<HitLoad>,
        key: Option<HeldKey>,
    ) -> Result<HeldRecord> {
        if key.is_some_and(|key| self.0.answers_query(key)) {
            return Ok(HeldRecord::Found);
        }
        if answer.is_none() {
            return Ok(hit.record);
        }
        hit.record(answer, |reason| {
            anyhow::anyhow!(
                "LOSAT internal error: the held report's Hit of database sequence {} is refused \
                 where NCBI makes the report: {reason}",
                hit.ordinal
            )
        })
    }

    fn form(
        &self,
        search: &HeldSearch,
        hit: &HeldSearchHit,
        record: HeldRecord,
        key: Option<HeldKey>,
    ) -> Result<Option<HeldForm>> {
        if record == hit.record {
            return Ok(None);
        }
        let Some(key) = key else {
            bail!("LOSAT internal error: a kept Hit of the held report has no answer where NCBI makes it");
        };
        self.0.form(search, hit, record, key).map(Some)
    }

    fn hit<'s>(
        &'s self,
        hit: &'s HeldSearchHit,
        _: HeldRecord,
    ) -> Result<(XmlHit<'s>, &'s [PairwiseHit])> {
        Ok((XmlHit::of(hit.names.names()?, hit.len), &hit.rows))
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

    /// The database whose walk loads the `Hit`s of `search` ([`HeldOf`]): `-db`'s, but for a
    /// deltablast domain section's.
    fn of(&self, _search: &Self::Search) -> HeldOf {
        HeldOf::Db
    }

    /// The record that `hit` writes where NCBI makes the report, the `Hit` at `key` of the walk
    /// that made it (`None`: no walk answered it there), whose load there gave `answer`
    /// (`HeldMade::answers`; `None` past the answers): the found query's where the scope there
    /// finds one for it (`MadeHolders::answers_query`), else [`HeldRecord::of`] for a `Hit` that an
    /// earlier call found, or LOSAT's refusal (the words of `ParsedSubject::fetched`).
    fn record(
        &self,
        hit: &Self::Hit,
        answer: Option<HitLoad>,
        key: Option<HeldKey>,
    ) -> Result<HeldRecord>;

    /// The form of `hit` of `search` with the record `record` where it is not the one that `hit`
    /// keeps ([`HeldForm`], `MadeHolders::form`), the `Hit` at `key` of the walk that made the
    /// report (`None`: no walk answered it there); `None`: `hit` writes its names as `hit` reads
    /// them.
    fn form(
        &self,
        _search: &Self::Search,
        _hit: &Self::Hit,
        _record: HeldRecord,
        _key: Option<HeldKey>,
    ) -> Result<Option<HeldForm>> {
        Ok(None)
    }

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

/// The text that a `Hit` of a held report that an earlier call kept posts where NCBI makes the
/// report (`write_held_report`'s `made_hit`, at a later query's arrival, `blast_xml::make_kept`,
/// and at the epilog): where it writes another record than its call wrote (`made`, the names of
/// its made form, [`HeldRecords::form`]), the lookups of that record's names (`printer`, where the
/// writer posts, `posting`, and the `Hit` does not throw, `XmlHit::lookup_throws`), else the text
/// of the lookups that its call made (`text`, `HeldSearchHit::text`).
pub(crate) fn kept_hit_text(
    text: Option<&HeldHitText>,
    (written, made): (&XmlHit<'_>, Option<&SubjectNames>),
    (printer, posting): (
        &mut crate::algorithm::common::database::TaxdbPrinter<'_>,
        bool,
    ),
) -> std::io::Result<Option<HeldHitText>> {
    match made {
        None => Ok(text.cloned()),
        Some(names) if posting && written.lookup_throws.is_none() => {
            printer.held_hit(names).map(Some)
        }
        Some(_) => Ok(None),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
/// Writes the held report `searches` (its rounds' `Search`es, in order) through `document` of the
/// run `run` to `out` where NCBI makes it, with that point's answers `made` of the walk that
/// made it there (`HitLoads::made` of database `of`, [`HeldOf`]: by place among the `Hit`s of the
/// report's `Search`es of that database, in order; the other database's `Hit`s, and all of them
/// where no walk made the report there (`None`: its `-db` part, after a domain section's `Hit`
/// threw), have none, and their own walk refuses an answer that gives another record,
/// `BlastpDatabase::check_held_in`): each `Hit` the record that its answer gives
/// ([`HeldRecords::record`]) as `records` reads it, its HSPs
/// as a round's document writes them (`blast_xml::write_hsp`, with `flags`:
/// `BlastpXml::query_other_coding` and `BlastpXml::program_type`), after `made_hit` took the `Hit`
/// (the texts of its lookups, `StructuredXml::hold_hits`; with the names of its made form, where it
/// writes one, [`HeldRecords::form`]). A `Hit` whose lookup throws fails the
/// report there (`XmlHit::lookup_throws`, `HeldMade::thrown`): no `Hit` after it is made.
pub(crate) fn write_held_report<W: StructuredXml, R: HeldRecords>(
    (document, run): (&mut W, &XmlRun<'_>),
    (records, searches): (&R, &[R::Search]),
    made: Option<(HeldOf, &HeldMade)>,
    flags: (Option<i32>, Option<crate::report::record::ProgramType>),
    out: &mut Vec<u8>,
    mut made_hit: impl FnMut(&R::Hit, &XmlHit<'_>, Option<&SubjectNames>) -> Result<()>,
) -> Result<()> {
    let answered = |search: &R::Search| made.is_some_and(|(of, _)| records.of(search) == of);
    if let Some((_, made)) = made {
        let hits: usize = searches
            .iter()
            .filter(|search| answered(search))
            .map(|search| records.search(search).1.len())
            .sum();
        if hits != made.hits.len() {
            bail!(
                "the held report keeps {hits} Hits where NCBI makes {}",
                made.hits.len()
            );
        }
    }
    // A report that fails where NCBI makes it (a `Hit`'s load throws there, `HeldMade::thrown`)
    // writes no `Hit`: NCBI leaves it out with the exception's post. No `Hit` of it asks for the
    // record of its answer; each writes the one that its call wrote (the document fails the
    // report at the `Hit` that throws, `XmlHit::lookup_throws`, or after it is made,
    // `HeldMade::failure`).
    let fails = made.is_some_and(|(_, made)| made.thrown.is_some());
    let mut answers = made
        .map_or(&[][..], |(_, made)| made.answers.as_slice())
        .iter()
        .copied();
    let mut keys = made
        .map_or(&[][..], |(_, made)| made.hits.as_slice())
        .iter()
        .copied();
    for search in searches {
        let (query, hits) = records.search(search);
        let answered = answered(search);
        document.query(run, &query, out, |sink| {
            for hit in hits {
                let (answer, key) = match answered && !fails {
                    true => (answers.next(), keys.next()),
                    false => (None, None),
                };
                let record = records.record(hit, answer, key)?;
                let form = records.form(search, hit, record, key)?;
                let (kept, rows) = records.hit(hit, record)?;
                let written = form
                    .as_ref()
                    .map_or(kept, |form| XmlHit::of(&form.names, form.len));
                made_hit(hit, &written, form.as_ref().map(|form| &form.names))?;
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
