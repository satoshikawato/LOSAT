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

use anyhow::{bail, Context, Result};

use super::blast_xml::{write_list, CaughtHsp, HspFlags, ROWS_END};
use super::hsp::BlastpHsp;
use crate::core::subject_pos::SubjectPos;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::subjects::{HitNames, SubjectNames};
use crate::report::blast_xml::writer::HspSink;
use crate::report::blast_xml::{
    QueryMask, ResultSet, StructuredXml, XmlHit, XmlQuery, XmlRun, XmlStats,
};
use crate::report::blast_xml2::{HeldHitText, Xml2Run};
use crate::report::db_subject::{HeldCarry, HeldKey, HeldMade, HitLoad};
use crate::report::pairwise::PairwiseHit;
use crate::report::record::ProgramType;
use crate::seqdb::DbSequence;

/// One round's `Search` of a held database report, as LOSAT keeps it until NCBI makes the report,
/// which can be in a later call whose queries are others: the id, title and length that its
/// query shows (`id`, `title`, `len`), its statistics, message and masks, its result set
/// (`ResultSet::of_batch`: whether its batch was searched), whether it joins the report of the round before (`joins`,
/// `XmlQuery::joins_held`: the document numbers the rounds of one report by it), whether the scope
/// gives its dropped query a database sequence (`found`, `XmlQuery::found`), its `Hit`s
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
    pub found: bool,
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

/// A `Hit` of a [`HeldSearch`] as the call that found it wrote it: that record's names and length
/// (`Hit_len`), its HSPs as the report made later writes them ([`KeptHsps`]), and the text of its
/// lookups that the call made for it (`text`, `StructuredXml::hold_hits`; `None` where the call
/// posts nothing or the lookup throws). The record that the call wrote is held once, by the
/// carried `Hit` (`report::db_subject::HeldHit::written`), which the walk where NCBI makes the
/// report checks (`BlastpDatabase::check_held_in`): where that walk gives the `Hit` another record,
/// it writes that record in the form that the walk made ([`MadeRecord`]).
pub(crate) struct HeldSearchHit {
    pub names: HitNames,
    pub len: SubjectPos,
    pub hsps: KeptHsps,
    pub text: Option<HeldHitText>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// The HSPs of a kept `Hit` (the reported ones, in the order of the report) as the report made
/// later writes them. Where the report's query is dropped (`Xml2Run::query_dropped`: every held
/// report of psiblast's and deltablast's FASTA queries against a database) and the scope gives it
/// no database sequence (`XmlQuery::found`), NCBI's `catch` writes of each HSP the Seq-align's
/// scores and the engine's count of identities alone, all that is kept of it (`Caught`,
/// `blast_xml::CaughtHsp`); else (psiblast's `-in_pssm` and `-in_msa`, a run without rounds, a
/// dropped query that the scope finds, whose query rows show the found sequence's letters) each
/// HSP with the rows of its alignment (`Aligned`), by the HSP lists of the `Hit` ([`KeptList`]:
/// each HSP's `try` gets the Bioseq handle of its own Seq-align's subject).
pub(crate) enum KeptHsps {
    Aligned {
        lists: Vec<KeptList>,
        rows: Vec<PairwiseHit>,
    },
    Caught(Vec<CaughtHsp>),
}

/// The HSPs of one HSP list of a kept `Hit`, and whether they are the `catch`'s by their own
/// subject's load (`caught`, `HspSink::subject`; `None`: they read the `Hit`'s subject), as the
/// call that kept them gives it (`XmlSubjects::hsps_caught`) by the loads where the report is made
/// (`HitLoads::hand_held_on`; `BlastpDatabase::check_held_in` checks the making's own).
pub(crate) struct KeptList {
    pub caught: Option<bool>,
    pub hsps: Vec<BlastpHsp>,
}

impl KeptHsps {
    /// The HSPs of the lists `lists` of a `Hit` (each with [`KeptList::caught`]) with their rows
    /// `rows` (in order) as a report whose HSPs are all the `catch`'s (`caught`) or not writes
    /// them later ([`KeptHsps`]).
    pub(crate) fn of<'h>(
        lists: impl Iterator<Item = (Option<bool>, &'h [BlastpHsp])>,
        rows: &[PairwiseHit],
        caught: bool,
    ) -> Result<Self> {
        if !caught {
            return Ok(KeptHsps::Aligned {
                lists: lists
                    .map(|(caught, hsps)| KeptList {
                        caught,
                        hsps: hsps.to_vec(),
                    })
                    .collect(),
                rows: rows.to_vec(),
            });
        }
        let mut rows = rows.iter();
        let caught = lists
            .flat_map(|(_, hsps)| hsps)
            .map(|hsp| {
                let row = rows.next().context(ROWS_END)?;
                Ok(CaughtHsp::of(hsp, row))
            })
            .collect::<Result<_>>()?;
        Ok(KeptHsps::Caught(caught))
    }

    /// Writes the HSPs through `sink` as `blast_xml::write_hsp` writes them, with `flags`.
    fn write(&self, sink: &mut HspSink<'_>, flags: HspFlags) -> Result<()> {
        match self {
            KeptHsps::Aligned { lists, rows } => {
                let mut rows = rows.iter();
                lists.iter().try_for_each(|list| {
                    write_list(sink, (list.caught, &list.hsps), &mut rows, flags)
                })
            }
            KeptHsps::Caught(caught) => caught
                .iter()
                .try_for_each(|hsp| hsp.write_kept(sink, flags)),
        }
    }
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

    /// Notes that a result of another database made the report whose `Hit`s of database `of` the
    /// calls before handed on, before the next call of `of` prefetches (`HeldCarry::made_first`):
    /// deltablast's domain section with rounds, of the `-db` `Hit`s held before it; the first
    /// query's round 1 after the sections of a batch of several queries, of the last section's
    /// domain `Hit`s (`psi_round::note_section_made`).
    pub(crate) fn note_made_first(&self, of: HeldOf) {
        self.place(of)
            .lock()
            .expect("the held report's Hits")
            .made_first = true;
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

    /// Whether the calls before kept, for some format, a `Search` with `Hit`s of database `of`:
    /// `Hit`s of a held report that the walk of that database has yet to load and check.
    pub(crate) fn keeps_hits(&self, of: HeldOf) -> bool {
        self.kept
            .lock()
            .expect("the kept Searches of the run's formats")
            .iter()
            .flatten()
            .any(|search| search.of == of && !search.hits.is_empty())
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

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417,489-491
/// The walk of `-db` that a call made before it failed, where its walk makes the report that a
/// domain section's arrival made before the call's prefetch (`HeldCarry::made_first`): its made
/// reports and their records (`HitLoads::made`, `ReportedPrefetch::made_records`). With rounds
/// NCBI formats a batch's domain sections before the batch's round 1 is prefetched, so the
/// failure of that prefetch, or of a step after it, comes after them; it carries the walk
/// (`ErrorAfterBatchReports::made_first_walk`) to the section that makes the report
/// (`psi_round::section_db_walk`).
pub(crate) struct MadeFirstWalk {
    pub(crate) made: Vec<HeldMade>,
    pub(crate) records: Vec<MadeRecord>,
}

impl MadeFirstWalk {
    /// The walk of the made reports `made` with their records `records`.
    #[cold]
    pub(crate) fn of(made: &[HeldMade], records: &[MadeRecord]) -> Self {
        MadeFirstWalk {
            made: made.to_vec(),
            records: records.to_vec(),
        }
    }
}

/// Copies the walk of a call (its made reports `made` and their records `records`,
/// [`MadeFirstWalk`]) to `carried` where the rest of the call's prefetch fails: when it is dropped
/// at the return of an error. The end of a prefetch that succeeds forgets it (`std::mem::forget`),
/// so that such a call copies nothing.
pub(crate) struct WalkOnFailure<'w> {
    pub(crate) made: &'w [HeldMade],
    pub(crate) records: &'w [MadeRecord],
    pub(crate) carried: &'w mut Option<MadeFirstWalk>,
}

impl Drop for WalkOnFailure<'_> {
    fn drop(&mut self) {
        *self.carried = Some(MadeFirstWalk::of(self.made, self.records));
    }
}

impl std::fmt::Debug for MadeFirstWalk {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MadeFirstWalk")
            .field("made", &self.made)
            .finish_non_exhaustive()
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
    /// The record that `answer` gives a `Hit` (the checks of its load are the walk's): a holder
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
            found: self.found,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// The form in which a held report's `Hit` writes the record that the walk where NCBI makes the
/// report gives it ([`MadeRecord`]): one that an earlier call found, where it is another record
/// than the one that call wrote, or one of the making call's own whose Seq-align id the scope
/// there finds as a query (that of the arrival of a later query of the call; a `Hit` that the
/// scope of its own call's query finds shows that query without a made record,
/// `SubjectNameCache::held`); the record's names and length (`Hit_len`). Its HSPs stay as kept
/// ([`MadeRecord::form`]): where the report's query is dropped and the scope gives it no
/// sequence, NCBI's `catch` writes of each HSP the Seq-align's scores and engine count of
/// identities alone (`KeptHsps::Caught`), which no record changes; where the query stays in the
/// scope, the scope that makes the report is the one whose finds made the kept rows.
pub(crate) struct HeldForm {
    pub names: SubjectNames,
    pub len: i32,
}

/// The record that a held report's `Hit` writes where the call made the report (at the arrival of
/// report `at`, `HeldMade::at`; `hit`: one that the calls before handed on, or one of the call's
/// own reports; the database sequence `ordinal`), other than the one that the call that found it
/// wrote: the record's names and length as NCBI's walk reads them there, that of the query that
/// the scope there finds for its Seq-align id ([`MadeRecord::of_found`], which
/// `BlastpDatabase::check_held_in` calls; it refuses every load that gives another record). The
/// query that the scope of the `Hit`'s own call's query finds, where the report keeps its query,
/// is the call's find, which the `Hit`'s rows read (`XmlSubjects::found`,
/// `SubjectNameCache::held`): a made record covers the other scopes where the report is made.
#[derive(Clone)]
pub(crate) struct MadeRecord {
    pub at: usize,
    pub hit: HeldKey,
    pub ordinal: u32,
    pub record: HeldRecord,
    pub names: SubjectNames,
    pub len: i32,
}

impl MadeRecord {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:466,513-515
    /// The record of the `Hit` `hit` of the report made at the arrival of report `at` (the
    /// database sequence `ordinal`), whose Seq-align id (of FASTA form `alignment_fasta`) the
    /// scope where its report is made finds as the query `query` (`None`: as several queries):
    /// that query's names
    /// (`SubjectNames::of_found_query`) and length. Where the scope finds several queries, NCBI
    /// takes the better weak match or throws its conflict of TSEs, which LOSAT does not tell
    /// apart: the `Err` is the end of LOSAT's refusal of the `Hit`'s database sequence.
    pub(crate) fn of_found(
        (at, hit, ordinal): (usize, HeldKey, u32),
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
            at,
            hit,
            ordinal,
            record: HeldRecord::Found,
            names,
            len: i32::try_from(query.length).map_err(|error| error.to_string())?,
        })
    }
}

/// The place of a held report's `Hit` among those of the walk that made the report: the walk's
/// database ([`HeldOf`]) and its key there (`HeldMade::hits`). The walks of the two databases
/// number their `Hit`s each on its own (a `-db` `Carried(p)` and a domain `Carried(p)` are two
/// `Hit`s).
pub(crate) type MadeKey = (HeldOf, HeldKey);

/// The [`HeldRecords`] of kept `Search`es ([`HeldSearch`]) where a call makes their report, with
/// the records that the walk of each database gave the report's `Hit`s there (`db`: `-db`'s,
/// `domain`: deltablast's domain database's, [`HeldOf`]), other than the ones that their calls wrote
/// (`MadeRecord`, by `Hit`, of that report alone; `BlastpDatabase::check_held_in`, which refuses
/// every other answer of a carried `Hit` that gives another record): such a `Hit` writes that
/// record in its form ([`HeldForm`]); every other `Hit` its kept names and HSPs.
#[derive(Clone, Copy, Default)]
pub(crate) struct KeptRecords<'h> {
    pub db: &'h [MadeRecord],
    pub domain: &'h [MadeRecord],
}

impl<'h> KeptRecords<'h> {
    /// The records `records` that the walk of database `of` made, with none of the other's.
    pub(crate) fn of(of: HeldOf, records: &'h [MadeRecord]) -> Self {
        Self::default().with(of, records)
    }

    /// These records with `records` as those that the walk of database `of` made.
    pub(crate) fn with(mut self, of: HeldOf, records: &'h [MadeRecord]) -> Self {
        match of {
            HeldOf::Db => self.db = records,
            HeldOf::Domain => self.domain = records,
        }
        self
    }

    /// The record that the walk gave the `Hit` at `key` where it is not the kept one.
    pub(crate) fn made(&self, key: Option<MadeKey>) -> Option<&'h MadeRecord> {
        let (of, key) = key?;
        let records = match of {
            HeldOf::Db => self.db,
            HeldOf::Domain => self.domain,
        };
        records.iter().find(|made| made.hit == key)
    }
}

impl MadeRecord {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:271-318
    // NCBI counts the identities and positives of an HSP that it aligns on the record's letters.
    // Where the query stays in the scope (psiblast's `-in_pssm` and `-in_msa`), the scope that
    // makes the report is the one whose finds made the kept rows (the query's own, or its batch's
    // for an arrival in the batch: line PS item PS15b-7, `ps15b4.r.msaq.it1.15`); where the
    // query is dropped and the scope gives it no sequence, the `catch` writes no letters. Where
    // the scope gives the dropped query a database sequence (`DroppedFind`), the kept rows read
    // that sequence's letters, the record those of a later query: LOSAT does not write that form.
    /// The form in which the `Hit` writes this record ([`HeldForm`]), in a report whose query is
    /// dropped where it is made (`query_dropped`, `Xml2Run::query_dropped`) or not, and that the
    /// scope gives a database sequence or not (`found`, `XmlQuery::found`); LOSAT's refusal where
    /// it does both.
    pub(crate) fn form(&self, query_dropped: bool, found: bool) -> Result<HeldForm> {
        if query_dropped && found {
            bail!(
                "a Hit of database sequence {} of a held report whose query NCBI BLAST+ shows as \
                 a database sequence writes the record of another query where NCBI BLAST+ makes \
                 the report, whose identities NCBI BLAST+ 2.17.0 counts again on that record's \
                 letters: this is not supported by LOSAT",
                self.ordinal
            );
        }
        Ok(HeldForm {
            names: self.names.clone(),
            len: self.len,
        })
    }
}

impl HeldRecords for KeptRecords<'_> {
    type Search = HeldSearch;
    type Hit = HeldSearchHit;

    fn search<'s>(&'s self, search: &'s HeldSearch) -> (XmlQuery<'s>, &'s [HeldSearchHit]) {
        (search.xml_query(), &search.hits)
    }

    fn of(&self, search: &HeldSearch) -> HeldOf {
        search.of
    }

    // The record that the walk made (`made`, also in a report that fails), else the answer's,
    // which `check_held_in` checked is the kept one. A `Hit` without an answer writes as kept (a
    // failed report's `Hit`s read no answer), whatever record it reads here: no other method of
    // these records reads it.
    fn record(
        &self,
        _: &HeldSearchHit,
        answer: Option<HitLoad>,
        key: Option<MadeKey>,
    ) -> Result<HeldRecord> {
        Ok(match self.made(key) {
            Some(made) => made.record,
            None => answer.map_or(HeldRecord::Own, HeldRecord::written),
        })
    }

    // The made record's form (`MadeRecord::form`), by whether the kept `Search`'s query is
    // dropped where the report is made and whether the scope gives it a database sequence.
    fn form(
        &self,
        search: &HeldSearch,
        _: &HeldSearchHit,
        _: HeldRecord,
        key: Option<MadeKey>,
    ) -> Result<Option<HeldForm>> {
        let Some(made) = self.made(key) else {
            return Ok(None);
        };
        let dropped = search
            .run
            .params
            .as_ref()
            .is_some_and(|params| params.query_dropped);
        made.form(dropped, search.found).map(Some)
    }

    fn hit<'s>(&'s self, hit: &'s HeldSearchHit, _: HeldRecord) -> Result<XmlHit<'s>> {
        Ok(XmlHit::of(hit.names.names()?, hit.len))
    }

    fn write_hsps(
        &self,
        hit: &HeldSearchHit,
        _: HeldRecord,
        sink: &mut HspSink<'_>,
        flags: HspFlags,
    ) -> Result<()> {
        hit.hsps.write(sink, flags)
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
    /// that made it (its database's, [`MadeKey`]; `None`: no walk answered it there), whose load
    /// there gave `answer`
    /// (`HeldMade::answers`; `None` past the answers and in a report that fails): for a `Hit`
    /// whose Seq-align id the scope there finds as a query, the record that the walk made
    /// (`MadeRecord`: the found query's), else the answer's (`HeldRecord::written`).
    fn record(
        &self,
        hit: &Self::Hit,
        answer: Option<HitLoad>,
        key: Option<MadeKey>,
    ) -> Result<HeldRecord>;

    /// The form of `hit` of `search` with the record `record` where it is not the one that `hit`
    /// keeps ([`HeldForm`], `KeptRecords`), the `Hit` at `key` of the walk that made the
    /// report (`None`: no walk answered it there); `None`: `hit` writes its names as `hit` reads
    /// them.
    fn form(
        &self,
        _search: &Self::Search,
        _hit: &Self::Hit,
        _record: HeldRecord,
        _key: Option<MadeKey>,
    ) -> Result<Option<HeldForm>> {
        Ok(None)
    }

    /// The `Hit` that `hit` writes with the record `record` where it writes no made form
    /// ([`HeldRecords::form`]).
    fn hit<'s>(&'s self, hit: &'s Self::Hit, record: HeldRecord) -> Result<XmlHit<'s>>;

    /// Writes the HSPs of `hit` with the record `record` through `sink`, in the order of the
    /// report, as a round's document writes them (`blast_xml::write_hsp`, with `flags`).
    fn write_hsps(
        &self,
        hit: &Self::Hit,
        record: HeldRecord,
        sink: &mut HspSink<'_>,
        flags: HspFlags,
    ) -> Result<()>;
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
/// run `run` to `out` where NCBI makes it, with that point's answers `made` of the walk of each
/// database that loads `Hit`s of the report there (`HitLoads::made` of database `of`, [`HeldOf`]:
/// by place among the `Hit`s of the report's `Search`es of that database, in order; deltablast's
/// domain section makes a report of the domain database's `Hit`s and `-db`'s, each loaded by the
/// walk of its own database). The `Hit`s of a database without a walk there, and all of them where
/// no walk made the report there (its `-db` part, after a domain section's `Hit` threw), have
/// none, and their own walk refuses an answer that gives another record,
/// `BlastpDatabase::check_held_in`): each `Hit` the record that its answer gives
/// ([`HeldRecords::record`], at its [`MadeKey`]) as `records` reads it, its HSPs
/// as a round's document writes them (`blast_xml::write_hsp`, with `flags`:
/// `BlastpXml::query_other_coding` and `BlastpXml::program_type`), after `made_hit` took the `Hit`
/// (the texts of its lookups, `StructuredXml::hold_hits`; with the names of its made form, where it
/// writes one, [`HeldRecords::form`]). A `Hit` whose lookup throws fails the
/// report there (`XmlHit::lookup_throws`, `HeldMade::thrown`): no `Hit` after it is made; one that
/// NCBI's `catch` writes (the Bioseq's build alone throws: its answer `HitLoad::Throws`, the
/// caught form of its record) does not, and the next `Hit` is made from its own answer.
pub(crate) fn write_held_report<W: StructuredXml, R: HeldRecords>(
    (document, run): (&mut W, &XmlRun<'_>),
    (records, searches): (&R, &[R::Search]),
    made: &[(HeldOf, &HeldMade)],
    flags: HspFlags,
    out: &mut Vec<u8>,
    mut made_hit: impl FnMut(&R::Hit, &XmlHit<'_>, Option<&SubjectNames>) -> Result<()>,
) -> Result<()> {
    // The walk that answers the `Hit`s of `search`: its database's (its place in `made`).
    let walk_of = |search: &R::Search| made.iter().position(|&(of, _)| records.of(search) == of);
    for &(of, made) in made {
        let hits: usize = searches
            .iter()
            .filter(|search| records.of(search) == of)
            .map(|search| records.search(search).1.len())
            .sum();
        // The walk answers each `Hit` of its database in a report that does not fail
        // (`HitLoads::make_held`); a failed report reads no answer. Answers that cover only some
        // `Hit`s would write the others as kept.
        let covered = made.thrown.is_some()
            || made.answers.is_empty()
            || made.answers.len() == made.hits.len();
        if hits != made.hits.len() || !covered {
            bail!(
                "the held report keeps {hits} Hits where NCBI makes {} with {} answers",
                made.hits.len(),
                made.answers.len()
            );
        }
    }
    // A report that fails where NCBI makes it (a `Hit`'s load throws there and fails it,
    // `HeldMade::thrown`, in the walk of either database) writes no `Hit`: NCBI leaves it out with
    // the exception's post (the document fails the report at the `Hit` that throws,
    // `XmlHit::lookup_throws`, or after it is made, `HeldMade::failure`). No `Hit` of it asks for
    // the record of its answer: each writes the one that its call wrote, but a `Hit` whose
    // Seq-align id the scope there finds as a query, which loads nothing, writes that query's
    // record (the `MadeRecord` at its key, or the find of the scope of its call's query,
    // `SubjectNameCache::held`).
    let fails = made.iter().any(|(_, made)| made.thrown.is_some());
    // The place of the next `Hit` of each walk among its `Hit`s.
    let mut places = vec![0usize; made.len()];
    for search in searches {
        let (query, hits) = records.search(search);
        let walk = walk_of(search);
        document.query(run, &query, out, |sink| {
            for hit in hits {
                let (answer, key) = match walk {
                    Some(walk) => {
                        let (of, made) = made[walk];
                        let place = places[walk];
                        places[walk] += 1;
                        (
                            made.answers.get(place).copied().filter(|_| !fails),
                            made.hits.get(place).map(|&key| (of, key)),
                        )
                    }
                    None => (None, None),
                };
                let record = records.record(hit, answer, key)?;
                let form = records.form(search, hit, record, key)?;
                // A `Hit` that writes a made record writes that record's names and length alone:
                // its own are not read (one whose Seq-align id the scope there finds as a query
                // loads nothing, `HitNames::Unread`).
                let written = match form.as_ref() {
                    Some(form) => XmlHit::of(&form.names, SubjectPos::from(form.len)),
                    None => records.hit(hit, record)?,
                };
                made_hit(hit, &written, form.as_ref().map(|form| &form.names))?;
                sink.hit(&written, |hsps| {
                    records.write_hsps(hit, record, hsps, flags)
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
