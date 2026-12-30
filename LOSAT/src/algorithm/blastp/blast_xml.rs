//! BLASTP's BLAST XML (outfmt 5): the `CBlastOutput` document of its final hit lists
//! (`report::blast_xml`), one query at a time.
//!
//! NCBI makes the Iteration of each query from its Seq-aligns (`BlastHitList2SeqAlign_OMF`,
//! see `seqalign`); the XML walks the lists as the Seq-annot formats do. What NCBI's
//! `s_SeqAlignSetToXMLHsps` reads of an HSP is its Seq-align: the coordinates in the records,
//! the score, the e-value and the bit score, and the two rows of the alignment from which it
//! counts identities and positives again (so, unlike the Seq-annot, nothing of the engine's
//! counts).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-744
//! (`PrintOneResultSet` is called once per query's result set, the accumulated lists hold that
//! one query.)

use anyhow::{bail, Context, Result};

use super::blast_engine::query_rows::QueryRows;
use std::sync::Arc;

use super::held_report::{
    with_head_params, write_held_report, HeldForm, HeldOf, HeldRecord, HeldRecords, HeldRun,
    HeldSearch, HeldSearchHit, KeptHsps, KeptRecords, MadeKey, MadeRecord,
};
use super::hsp::{BlastpHitList, BlastpHsp, BlastpHspList};
use crate::core::subject_pos::SubjectPos;
use crate::report::blast_xml::names;
use crate::report::blast_xml::subjects::{HitNames, SubjectNames};
use crate::report::blast_xml::writer::HspSink;
use crate::report::blast_xml::{
    hit_ranges, written_queries, QueryMask, StructuredXml, SubjectNameCache, XmlHit, XmlHsp,
    XmlQuery, XmlRun, XmlStats, XmlSubjects,
};
use crate::report::blast_xml2::HeldHitText;
use crate::report::db_subject::{HeldMade, HitLoad};
use crate::report::pairwise::PairwiseHit;
use crate::report::query_warnings::QueryWarnings;
use crate::report::record::QueryNames;
use crate::report::serial::seqalign::{read_num_ident, seqalign_evalue_read};

/// What the BLASTP document needs besides the final hit lists.
pub(crate) struct BlastpXml<'a> {
    pub run: XmlRun<'a>,
    pub queries: &'a QueryNames<'a>,
    /// By query: the statistics (`XmlStats::NONE` for a query without a valid context).
    pub stats: Vec<XmlStats>,
    /// By query: the warning messages of its result (the O characters read as X, a query
    /// without letters, an invalid query).
    pub messages: Vec<Vec<String>>,
    /// By query, where its result carries the messages of another query, that query's record,
    /// whose id the message names (psiblast `-phi_pattern`: each occurrence's result carries the
    /// messages of its batch's query of the same index, `PhiCall::message_queries`); `None`: each
    /// result's own query.
    pub message_records: Option<&'a [crate::blastinput::fasta_reader::FastaRecord]>,
    pub subjects: XmlSubjects<'a>,
    /// NCBI's messages about the taxonomy database that come before the `Hit`s' own
    /// (XML2 and JSON with `-db`; nothing otherwise).
    pub taxdb_notes: crate::algorithm::common::database::TaxdbNotes,
    /// By query, the masked regions of the query in record coordinates (`QueryMask`).
    pub masks: Vec<Vec<QueryMask>>,
    /// By query: whether NCBI searched the query's batch (it has a valid context in it). Only
    /// XML2 reads it.
    pub searched: Vec<bool>,
    /// The program, for the refusals' messages (`BLASTP`).
    pub program: &'static str,
    /// The program type of the call's Seq-aligns (`ResolvedBlastpArgs::seqalign_program_type`:
    /// none for PHI-BLAST's call): psiblast's Seq-align of an HSP of 0 identities has no
    /// `num_ident` (`serial::seqalign::read_num_ident`).
    pub program_type: Option<crate::report::record::ProgramType>,
    /// The document holds its database reports (psiblast's iterative search, XML2 and JSON with
    /// `-db`): NCBI makes a held report, and its `Hit`s' loads and lookups, at the arrival of the
    /// next report that does not join it, or at the epilog: the document keeps the report's
    /// results and writes it there (`make_kept`), its lookups' messages go with it
    /// (`StructuredXml::hold_hits`) and are posted at that arrival (`StructuredXml::arrive`), after
    /// the model's texts of the loads (`QueryWarnings::held_arrival`).
    pub held_hits: bool,
    /// The held database reports that NCBI makes in the call (`db_subject::HitLoads::made`, `at`
    /// ascending: the arrivals in the order of the call's reports, then its epilog's), with
    /// what each `Hit`'s load gave there (every call's, `BlastpReports::held_of`'s walk): the
    /// document keeps the results of a held report and writes it where NCBI makes it
    /// (`make_kept`), or hands them on (`hand_on_kept`); a report whose `Hit` that the calls
    /// before handed on threw there fails with its exception after its make
    /// (`HeldMade::failure`, `StructuredXml::fail_held`). A report that the walk made first for a
    /// domain section before the call (`HeldMade::made_first`) is that section's: the call's
    /// writer reads none of its answers (`own_made_at`).
    pub made: &'a [crate::report::db_subject::HeldMade],
    /// The database whose walk loads the call's `Hit`s of its held reports ([`HeldOf`]): `-db`'s,
    /// or the domain database's for a deltablast domain section; the answers of `made` are those
    /// `Hit`s' and those of the kept `Search`es of that database.
    pub held_of: HeldOf,
    /// The records that the call's walk gave the `Hit`s of the held reports where it makes them,
    /// carried ones (other than the records that the calls that found them wrote) and the call's
    /// own (`held_report::MadeRecord`, by `(at, HeldKey)`), in the order of `made`: `at`
    /// ascending, so that a report's records are one slice (`make_kept`).
    pub made_records: &'a [MadeRecord],
    /// A deltablast domain section's (`held_of` `Domain`): the made reports and records of the
    /// walk of `-db` that loads the `-db` `Hit`s of the report that the section's arrival makes
    /// (`HitLoads::made` and `MadeRecord`s of the `-db` call of the section's query that joins the
    /// section, `psi_round`), as `made` and `made_records` are the section's walk's: the writer
    /// answers each kept `Search` from the walk of its own database (`make_kept`); `None`
    /// elsewhere.
    pub db_walk: Option<(&'a [HeldMade], &'a [MadeRecord])>,
    /// Whether the document ends with this call.
    pub epilog: bool,
    /// Whether the run stops after this call: no epilog and no later report call (the block
    /// search's next block) follow it (`written_queries`).
    pub stops: bool,
    /// Every structured format of the call is XML2 or JSON (outfmt 5, which writes every report,
    /// is not among them; the library takes several formats).
    pub only_xml2: bool,
    /// psiblast's PSSM query of the molecule `other` (`PsiSearch::query_other_coding`): the
    /// first `Hsp`'s rows throw (`report::tabular::query_sequence_exception`).
    pub query_other_coding: Option<i32>,
    /// Override for the query title in `Iteration_message` (`PsiSearch::warning_title`: e.g. empty
    /// for deltablast's CDD PSSM whose query Bioseq has no title).
    pub warning_title: Option<&'a [u8]>,
    /// The titles of psiblast's whole PSSM query Bioseq of `-in_pssm`, its title in the XML
    /// family's reports where it holds more than its title (`PsiSearch::query_source`,
    /// `report::query_bioseq::QuerySource::titles_of`); `None` for queries read from FASTA.
    pub query_titles: Option<&'a crate::report::defline::BioseqTitles>,
    /// Under `-parse_deflines`, the run's scopes of the call's queries: how NCBI shows each
    /// query's result (`query_batch::QueryScopesFrom::xml_show`).
    pub query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'a>>,
    /// The run's searched queries where the call holds part of a batch (a call of psiblast's
    /// rounds, `BlastpReports::all_searched_queries`): a result may show an earlier query of its
    /// batch that the call does not hold (`query_batch::XmlShow::before`). `None` elsewhere.
    pub run_queries: Option<&'a [crate::blastinput::fasta_reader::FastaRecord]>,
    /// A round's call whose query's result the run reported last (`psi_round`,
    /// `PsiRoundIo::follows_query`: its round before, its subject before, its domain section):
    /// its result joins the held report of the query (`XmlQuery::joins_held`), as NCBI's
    /// accumulated results of one Seq-id (blast_format.cpp:2362-2389; the XML2 and JSON documents
    /// of an iterative search hold each query's report, `Xml2Run::holds_back`).
    pub follows_query: bool,
    /// PHI-BLAST's results (`report_write::phi_xml_results`), one per pattern occurrence of a
    /// batch's query: the lists, statistics, messages, masks and records of the document are the
    /// results' then, each shown as its batch's first query; `None`: one result per query.
    pub results: Option<&'a [XmlResult]>,
    /// What NCBI's scope gives the run's queries that it dropped
    /// (`ResolvedBlastpArgs::dropped_queries`), read where the document drops the queries
    /// (`StructuredXml::drops_queries`), by each query's number among the run's searched queries
    /// (`searched_base` plus the call's query, or `XmlShow::before`).
    pub dropped_queries: &'a crate::report::query_bioseq::DroppedQueries,
    /// deltablast's `-show_domain_hits` where `-rpsdb` is not `-db` (`DeltaRun::scope_domain`),
    /// in the XML2 and JSON documents: the domain database, whose data loader NCBI's scope asks
    /// before `-db`'s. The length of a `Hit` that the `catch` of its load writes (one
    /// whose own load throws or gives an empty handle, `HitNames::of`, and one that a dropped
    /// query's report shows by the catch's names, `SubjectNameCache::make_dropped`) is the domain
    /// database's where its lookup gives a sequence for the Seq-align id (`SubjectNameCache::with_caught_domain`). `None` for
    /// outfmt 5, whose `catch` writes `Hit_len` 0 and reads no length, for the other programs,
    /// and for the reports of a domain section, whose call has no `DeltaRun`.
    pub caught_domain: Option<&'a crate::seqdb::SeqDb>,
    /// The number among the run's searched queries of the call's first query
    /// (`BlastpRanges::searched_base`).
    pub searched_base: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:303-360
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389
/// A result of PHI-BLAST's call that the document writes (`BlastpXml::results`): NCBI makes one
/// per pattern occurrence of a batch's query, each with the batch's first query
/// (`BlastBuildSearchResultSet`), and the formatter takes them one by one: a database search
/// writes each as its own report, a `-subject` search holds the results of one Seq-id and writes
/// them as one report (`XmlQuery::joins_held`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct XmlResult {
    /// The call's query whose result it is (its batch's first, `phi_hooks::PhiBatch::first`):
    /// the run's scopes (`BlastpXml::query_scopes`), its warnings and its reads are that query's.
    pub query: usize,
    /// The end of the call's queries whose warnings come before the result: its batch's end.
    pub warned: usize,
    /// The batch's query with letters (`phi_hooks::PhiBatch::searched`), whose reads every result
    /// of the batch reads (`QueryWarnings::enter_phi_batch`).
    pub searched: usize,
}

/// How NCBI shows result `index` of `results` (`BlastpXml::results`): its query's show under the
/// run's scopes (`query_batch::xml_show_of`), its label made the first result of that query, and
/// joining the held report of the result before it of the same query (NCBI holds the results of
/// one Seq-id).
fn result_show(
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    results: &[XmlResult],
    index: usize,
) -> crate::blastinput::query_batch::XmlShow {
    let query = results[index].query;
    let show = crate::blastinput::query_batch::xml_show_of(scopes, query);
    crate::blastinput::query_batch::XmlShow {
        label: show
            .label
            .and_then(|label| results.iter().position(|result| result.query == label)),
        before: show.before,
        joins_held: show.joins_held || (index > 0 && results[index - 1].query == query),
    }
}

/// Writes the document of every query of `hit_lists` (indexed by query) through `document`
/// (BLAST XML, or the XML2 / JSON documents) to `writer`, each query's warnings before it,
/// with the document's header before the first query and its end after the last when
/// `xml.epilog`. `rows` gives the rows of each query's HSPs, in the lists' order. `held`: where
/// the run's other calls continue the documents (`held_report::HeldCarries`), the `Search`es of
/// the held database report that the calls before kept, to which the call adds those it holds
/// and which it hands on.
pub(crate) fn write_blastp_xml<W: StructuredXml>(
    xml: &BlastpXml<'_>,
    document: &mut W,
    hit_lists: &[Option<BlastpHitList>],
    rows: &mut QueryRows<'_>,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    held: Option<&mut Vec<HeldSearch>>,
) -> Result<()> {
    let written = write_documents(
        xml,
        document,
        hit_lists,
        rows,
        writer,
        warnings.as_deref_mut(),
        held,
    );
    // A PHI-BLAST batch's mode ends with its document, also where it fails.
    if let (Some(_), Some(warnings)) = (xml.results, warnings) {
        warnings.leave_phi_batch();
    }
    written
}

/// `write_blastp_xml`'s documents.
fn write_documents<W: StructuredXml>(
    xml: &BlastpXml<'_>,
    document: &mut W,
    hit_lists: &[Option<BlastpHitList>],
    rows: &mut QueryRows<'_>,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    mut held: Option<&mut Vec<HeldSearch>>,
) -> Result<()> {
    let program = xml.program;
    // A title NCBI crashes on (`names::Refusal`) is refused before the first byte of the
    // document: for the reports that the document writes, each query's definition line and the
    // names of the subjects with hits. A run that stops never writes the
    // `-subject` report of its last query, which NCBI holds back, unless another format of the
    // call (outfmt 5) writes it (`written_queries`).
    let shows = |q_idx: usize| match xml.results {
        None => crate::blastinput::query_batch::xml_show_of(xml.query_scopes, q_idx),
        Some(results) => result_show(xml.query_scopes, results, q_idx),
    };
    // The call's query of result `q_idx` (its own without `results`), and the call's queries.
    let query_of = |q_idx: usize| xml.results.map_or(q_idx, |results| results[q_idx].query);
    let queries = xml.results.map_or(hit_lists.len(), |results| {
        results.last().map_or(0, |last| last.warned)
    });
    let holds_back = xml.only_xml2 && document.holds_back();
    // A report made after NCBI's formatter dropped the queries from its scope finds no query for
    // a subject: its `Hit`s show the database's sequences (`SubjectNameCache::hit`).
    let drops = document.drops_queries();
    let held_start = match xml.results {
        None => crate::blastinput::query_batch::held_start_of(xml.query_scopes, hit_lists.len()),
        Some(_) => {
            let mut start = hit_lists.len().saturating_sub(1);
            while start > 0 && shows(start).joins_held {
                start -= 1;
            }
            start
        }
    };
    let reports = written_queries(hit_lists.len(), xml.stops, holds_back, held_start);
    let has_hits = |q_idx: usize| {
        hit_lists[q_idx].as_ref().is_some_and(|list| {
            list.hsplist_array
                .iter()
                .take(list.hsplist_count)
                .any(|hsp_list| !hsp_list.hsps.is_empty())
        })
    };
    // A query that NCBI's formatter dropped from its scope is named by its Seq-loc's id, with no
    // title generated (`StructuredXml::drops_queries`), or as the database sequence that the
    // scope gives for that id (`DroppedFind`), whose letters its HSPs' query rows show; the run's
    // searched query `searched` (`DroppedQueries`) of the call's query `query` is
    // `searched_of(query)`.
    let searched_of = |query: usize| xml.searched_base + query;
    let found_of = |searched: usize| drops.then(|| xml.dropped_queries.find(searched)).flatten();
    // The run's record of the call's result `q_idx`'s query where the document drops it
    // (`DroppedQueries::of`): its find, and the `Hit`s that the scope's handle of its id ties to it
    // (`SubjectNameCache::held`).
    let dropped_of = |q_idx: usize| {
        drops
            .then(|| xml.dropped_queries.of(searched_of(query_of(q_idx))))
            .flatten()
    };
    let dropped_text = |searched, record, warnings: &[String], has_hits| {
        let mut text = names::dropped_query_text(record, warnings, has_hits);
        if let Some(found) = found_of(searched) {
            text.title.clone_from(&found.title);
            text.id = Some(found.id.clone());
        }
        text
    };
    let mut texts = if drops {
        xml.queries.records[..reports]
            .iter()
            .enumerate()
            .map(|(q_idx, record)| {
                dropped_text(
                    searched_of(query_of(q_idx)),
                    record,
                    &xml.messages[q_idx],
                    has_hits(q_idx),
                )
            })
            .collect()
    } else {
        names::query_texts_with_warning_title(
            program,
            &xml.queries.records[..reports],
            true,
            &xml.messages,
            xml.warning_title,
            xml.query_titles,
            has_hits,
            |q_idx| {
                crate::blastinput::query_batch::names_unshown_in(
                    xml.query_scopes,
                    if reports < hit_lists.len() {
                        query_of(reports)
                    } else {
                        queries
                    },
                    holds_back,
                    query_of(q_idx),
                )
            },
        )?
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-293,370-381
    // The texts of the earlier queries of their batch that the results show from before the call
    // (`XmlShow::before`: a deltablast batch's queries, each reported by a call of its own, show
    // the first query of the batch with a matching Seq-id, as NCBI's formatter of the batch finds
    // it in the batch's scope), made before the first byte as the call's own.
    let mut before_texts: Vec<(
        usize,
        &crate::blastinput::fasta_reader::FastaRecord,
        names::QueryText,
    )> = Vec::new();
    for q_idx in 0..reports {
        let Some(before) = shows(q_idx).before else {
            continue;
        };
        if before_texts.iter().any(|(query, ..)| *query == before) {
            continue;
        }
        let record = crate::blastinput::query_batch::xml_shown_record(
            xml.query_scopes,
            query_of(q_idx),
            xml.queries.records,
            xml.run_queries,
        )
        .context("the earlier query that a result shows is not among the run's searched queries")?;
        let text = if drops {
            dropped_text(before, record, &[], true)
        } else {
            names::query_text(
                program,
                record.local_id.as_bytes(),
                record.warning_id(),
                record.believed(),
                record.seq_loc_believed(),
                &record.title,
                true,
                &[],
                true,
            )?
        };
        before_texts.push((before, record, text));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:258-293
    // A result that carries another query's messages names that query in its message
    // (`message_records`).
    if let Some(records) = xml.message_records {
        for (q_idx, (text, record)) in texts.iter_mut().zip(records).enumerate() {
            text.message = names::labelled_query_text(
                record.warning_id(),
                &record.title,
                &xml.messages[q_idx],
                has_hits(q_idx),
            )
            .message;
        }
    }
    // The names of the subjects with hits in the written reports, made once each (and the
    // catch's names of those that a dropped query's held report ties to the query,
    // `SubjectNameCache::make_dropped`, and the found queries' names of the `Hit`s of a held report
    // that keeps its query, `SubjectNameCache::held`: its writer reads them where NCBI makes the
    // report); a title NCBI crashes on is refused here, before the first byte.
    let mut subjects = SubjectNameCache::new(&xml.subjects).with_caught_domain(xml.caught_domain);
    let held_finds = xml.held_hits && !drops;
    for (q_idx, hit_list) in hit_lists.iter().enumerate().take(reports) {
        let Some(hit_list) = hit_list else {
            continue;
        };
        let dropped = dropped_of(q_idx);
        for hsp_list in hit_list.hsplist_array.iter().take(hit_list.hsplist_count) {
            if let Some(hsp) = hsp_list.hsps.first() {
                let s_idx = hsp.s_idx as usize;
                subjects.get(s_idx, program)?;
                subjects.make_dropped(dropped, s_idx, program)?;
                if held_finds {
                    subjects.make_found(q_idx, s_idx, program)?;
                }
            }
        }
    }
    let mut taxdb_printer = xml.taxdb_notes.printer();
    let mut buf: Vec<u8> = Vec::new();
    // The document's start (`StructuredXml::start`), before the first query's warnings, after the
    // refusal of the database counts that the written reports would print.
    document.start((reports > 0).then_some(&xml.run), &mut buf)?;
    writer.write_all(&buf)?;
    buf.clear();
    // The queries whose warnings are written.
    let mut warned = 0usize;
    // The ids that the results show for the call's queries and for the earlier queries of
    // `before_texts` (`RecordNames::query_id`), made before the results: a kept `Search`
    // (`KeptSearch`) holds its query's id until NCBI makes the held report.
    let shown_ids: Vec<std::borrow::Cow<'_, [u8]>> = xml.queries.records[..reports]
        .iter()
        .map(|record| record.names().query_id())
        .collect();
    let before_ids: Vec<std::borrow::Cow<'_, [u8]>> = before_texts
        .iter()
        .map(|(_, record, _)| record.names().query_id())
        .collect();
    // The `Search`es of the held database report that the call makes itself (`BlastpXml::made`),
    // kept until NCBI makes the report (`make_kept`).
    let mut kept: Vec<KeptSearch<'_>> = Vec::new();
    // The failure of the held report made at the arrival of result `at` (the number of the
    // results: the epilog), applied after its make (`HeldMade::failure`): of the call's walk
    // (`own_made_at`), else of `-db`'s where a domain section makes the report
    // (`BlastpXml::db_walk`: its `-db` `Hit`s come after the section's).
    let held_failure = |at: usize| {
        own_made_at(xml.made, at)
            .and_then(HeldMade::failure)
            .or_else(|| {
                xml.db_walk
                    .and_then(|(made, _)| made_at(made, at))
                    .and_then(HeldMade::failure)
            })
    };
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        // The query's warnings come before its document (`QueryWarnings`); those of the queries of
        // a PHI-BLAST result's batch before the batch's first result (`XmlResult::warned`).
        let warned_end = xml
            .results
            .map_or(q_idx + 1, |results| results[q_idx].warned);
        if let Some(warnings) = warnings.as_deref_mut() {
            match xml.results {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
                // A PHI-BLAST batch's posts before its first result, whose results all read the
                // subjects of its query with letters (`QueryWarnings::phi_batch`, as the other
                // formats' writers).
                Some(results) if warned_end > warned => {
                    warnings.leave_phi_batch();
                    warnings.enter_phi_batch(
                        warned..warned_end,
                        results[q_idx].searched,
                        &mut *writer,
                    )?;
                }
                Some(_) => {}
                None => {
                    for query in warned..warned_end {
                        warnings.before_query(query, &mut *writer)?;
                    }
                }
            }
        }
        warned = warned.max(warned_end);
        let show = shows(q_idx);
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
        // The arrival of a result that does not join the held database report: NCBI makes that
        // report now, after this query's warnings and its batch's prefetch.
        let joins = show.joins_held || xml.follows_query;
        let start = buf.len();
        // The held report made at this arrival, written as the arriving report's document writes
        // the report held before it (`StructuredXml::write_made`).
        let mut made_written = Ok(());
        if xml.held_hits && !joins {
            make_kept(
                xml,
                (&mut *document, &mut buf),
                (&mut kept, held.as_deref_mut(), q_idx),
                (hit_lists, &mut *rows),
                (&subjects, &mut taxdb_printer, warnings.is_some()),
            )?;
            if let Some(failure) = held_failure(q_idx) {
                document.fail_held(failure.clone());
            }
            document.arrive(
                warnings
                    .as_deref()
                    .and_then(|warnings| warnings.held_arrival(q_idx)),
            );
            if q_idx < reports {
                made_written = document.write_made(&mut buf);
            }
        }
        if q_idx == reports {
            // The held report that is never written (`written_queries`), and the results that
            // join it, which NCBI never makes.
            kept.clear();
            if let Some(held) = held.as_deref_mut() {
                held.clear();
            }
            document.unwritten(&mut buf, joins)?;
            crate::report::query_warnings::write_document_posts(
                &buf,
                document.take_posts(),
                writer,
                warnings.as_deref_mut(),
            )?;
            buf.clear();
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2392
            // Queries whose results join the unwritten held report were still read, exported and
            // searched before the stopping batch, so their warnings and requests follow.
            if let Some(warnings) = warnings.as_deref_mut() {
                if xml.results.is_some() {
                    warnings.leave_phi_batch();
                }
                for later in warned..queries {
                    warnings.before_query(later, &mut *writer)?;
                }
            }
            break;
        }
        // The query whose id, title and length the result shows (`XmlShow::label`, or before
        // the call: `before_texts`).
        let (shown_id, text, len) = match show.before {
            Some(before) => {
                let at = before_texts
                    .iter()
                    .position(|(query, ..)| *query == before)
                    .context("the earlier query that a result shows")?;
                let (_, record, text) = &before_texts[at];
                (&before_ids[at], text, record.seq().len())
            }
            None => {
                let label = show.label.unwrap_or(q_idx);
                (
                    &shown_ids[label],
                    &texts[label],
                    xml.queries.searched_lengths[label],
                )
            }
        };
        // The database sequence that the scope gives the dropped query for its Seq-id
        // (`DroppedFind`), whose letters its HSPs' query rows show (`KeptSearch::rows`).
        let dropped = dropped_of(q_idx);
        let found = dropped.and_then(|query| query.find.as_ref());
        let query = XmlQuery {
            id: text.query_id(shown_id),
            title: &text.title,
            len: len as i32,
            stats: xml.stats[q_idx],
            message: texts[q_idx].message.as_deref(),
            result: crate::report::blast_xml::ResultSet::of_batch(xml.searched[q_idx]),
            masks: &xml.masks[q_idx],
            joins_held: show.joins_held || xml.follows_query,
            found: found.is_some(),
        };
        // What NCBI posts where it loads the subject of each `Hit` (`HitPosts`): the texts of the
        // subjects that the query's report reads one by one (`QueryWarnings::subject_read`) and
        // the taxonomy database's messages.
        let mut posts = crate::report::query_warnings::HitPosts::new(
            warnings
                .as_deref()
                .is_some_and(|warnings| warnings.reads_with_texts(query_of(q_idx))),
        );
        let written = if xml.held_hits {
            // NCBI makes the held report later (`make_kept`); what this arrival made was written.
            kept.push(KeptSearch {
                q_idx,
                query,
                dropped,
            });
            made_written
        } else {
            let hit_rows: &[PairwiseHit] = match hit_list {
                Some(_) => rows.query(q_idx)?,
                None => &[],
            };
            let mut hit_rows = hit_rows.iter();
            let posting = warnings.is_some();
            // NCBI's posts of the formatter's read of each `Hit`'s definition line.
            let titles = warnings
                .as_deref()
                .and_then(crate::report::query_warnings::QueryWarnings::title_decodes);
            document.query(&xml.run, &query, &mut buf, |sink| {
                let Some(hit_list) = hit_list else {
                    return Ok(());
                };
                let lists = &hit_list.hsplist_array
                    [..hit_list.hsplist_count.min(hit_list.hsplist_array.len())];
                // A subject whose HSPs the `Hit` of an earlier one shows (`hit_ranges`:
                // `XmlSubjects::joins` of the `Hit`'s first subject).
                let ranges = hit_ranges(
                    lists,
                    |hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize),
                    |first, s_idx| xml.subjects.joins(first, s_idx),
                );
                for range in ranges {
                    let s_idx = lists[range.start].hsps[0].s_idx as usize;
                    let (subject, length) = subjects.hit(Some(q_idx), s_idx, program)?;
                    let hit = XmlHit::of(subject, length);
                    // NCBI's messages about the taxonomy database: opening and the volume's lookup
                    // at the first `Hit` that needs them, the lookup of the `Hit` every time.
                    posts.hit(sink.position(), &hit, s_idx as u32, titles, |texts| {
                        if posting {
                            taxdb_printer.at_names(subject, texts)
                        } else {
                            Ok(())
                        }
                    })?;
                    sink.hit(&hit, |hsps| {
                        write_lists(
                            hsps,
                            &lists[range],
                            &mut hit_rows,
                            |own| xml.subjects.hsps_caught(Some(q_idx), s_idx, own),
                            (xml.query_other_coding, xml.program_type),
                        )
                    })?;
                }
                Ok(())
            })
        };
        // A query whose report raised an exception that NCBI's report function catches
        // (`CaughtException`: the `Hit` of a subject whose lookup throws, `HitNames`): the XML2 and
        // JSON documents leave its report out (`Xml2Document::report`), and the post of the
        // exception follows the texts of the loads before it (`HitPosts::caught`). Another failed
        // query leaves its partial bytes in `buf`, which the error return drops.
        match crate::report::blast_xml::writer::caught_post(written, &*document, xml.run.app) {
            Ok(Some(post)) => posts.caught(post),
            Ok(None) => {}
            Err(error) => {
                buf.truncate(start);
                return Err(error);
            }
        }
        posts.document(document.take_posts());
        crate::report::query_warnings::write_hit_posts(
            &buf,
            &posts,
            query_of(q_idx),
            writer,
            warnings.as_deref_mut(),
        )?;
        buf.clear();
    }
    if let (Some(_), Some(warnings)) = (xml.results, warnings.as_deref_mut()) {
        warnings.leave_phi_batch();
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:304-308, 319-321 and 562
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2204-2246
    // The warnings after the last query's report (`QueryWarnings::after_last_query`: psiblast's
    // last PSSM reads and the save of the last query's PSSM), before the epilog and the held
    // report it makes (the held last report of iterative XML2/JSON, which `PrintEpilog` writes
    // after `SavePssmToFile`), as before each query's arrival above.
    if let Some(warnings) = warnings.as_deref_mut() {
        warnings.after_last_query(queries, &mut *writer)?;
    }
    // A held report that the call keeps is made at a later arrival, the stop or the epilog; one
    // that a run which stops after the call holds is never made (`written_queries`). One that a
    // later call or the run's epilog makes is handed on to it (`hand_on_kept`); a call that hands
    // nothing on writes the run's whole documents, so it ends them or stops the run.
    if !(xml.epilog || xml.stops || kept.is_empty()) {
        let Some(held) = held.as_deref_mut() else {
            bail!(
                "LOSAT internal error: the held report of a call that writes the run's whole \
                 document is never made"
            );
        };
        hand_on_kept(
            xml,
            &*document,
            (std::mem::take(&mut kept), held),
            (hit_lists, &mut *rows),
            (&subjects, &mut taxdb_printer, warnings.is_some()),
        )?;
    }
    if xml.epilog {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
        // The epilog makes the held database report.
        if xml.held_hits {
            make_kept(
                xml,
                (&mut *document, &mut buf),
                (&mut kept, held, hit_lists.len()),
                (hit_lists, &mut *rows),
                (&subjects, &mut taxdb_printer, warnings.is_some()),
            )?;
            if let Some(failure) = held_failure(hit_lists.len()) {
                document.fail_held(failure.clone());
            }
            document.arrive(
                warnings
                    .as_deref()
                    .and_then(|warnings| warnings.held_arrival(hit_lists.len())),
            );
        }
        // A held report that fails at the epilog (`CaughtException`) is posted before the
        // document's end (`write_document_end`).
        let written = document.finish(&mut buf);
        crate::report::query_warnings::write_document_end(
            written,
            &buf,
            document,
            xml.run.app,
            writer,
            warnings,
        )?;
    }
    Ok(())
}

/// A result of the call's held database report, kept until NCBI makes the report (`make_kept`):
/// its index among the results, the `Search` that the document writes for it, and the run's
/// record of its query where the document drops it (`DroppedQueries::of`).
struct KeptSearch<'q> {
    q_idx: usize,
    query: XmlQuery<'q>,
    dropped: Option<&'q crate::report::query_bioseq::DroppedQuery>,
}

impl KeptSearch<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:129-153
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-297
    /// The rows `rows` of the HSPs of the result's hit list `hit_list` (in the lists' order) as
    /// its report shows them: where the scope gives the dropped query a database sequence
    /// (`DroppedFind`), each query row read with that sequence's letters (`DroppedFind::row`),
    /// copied once where the report keeps them; else `rows`.
    fn rows<'r>(
        &self,
        hit_list: Option<&BlastpHitList>,
        rows: &'r [PairwiseHit],
    ) -> std::borrow::Cow<'r, [PairwiseHit]> {
        let find = self.dropped.and_then(|query| query.find.as_ref());
        let (Some(find), Some(hit_list)) = (find, hit_list) else {
            return std::borrow::Cow::Borrowed(rows);
        };
        let lists =
            &hit_list.hsplist_array[..hit_list.hsplist_count.min(hit_list.hsplist_array.len())];
        let mut found = rows.to_vec();
        let mut letters = Vec::new();
        for (hsp, row) in lists.iter().flat_map(|list| &list.hsps).zip(&mut found) {
            if let Some(qrow) = row.query_seq.as_mut() {
                find.row(qrow.as_bytes(), hsp.q_start - 1, &mut letters);
                *qrow = letters.iter().copied().map(char::from).collect();
            }
        }
        std::borrow::Cow::Owned(found)
    }
}

/// A kept `Search` where the report is made: the `Search`, its `Hit`s, the database whose walk
/// loads them (`of`, `HeldSearch::of`), and the `Search` that a call before kept (`kept`; `None`
/// for the call's own).
struct MadeSearch<'c> {
    query: XmlQuery<'c>,
    hits: Vec<MadeHit<'c>>,
    of: HeldOf,
    kept: Option<&'c HeldSearch>,
}

/// A `Hit` of a kept `Search`: one of the call's (`Call`: the call's result `q_idx` of the
/// `Search`, its subject, the HSP lists that it shows in the call's hit list, `XmlSubjects::joins`,
/// the rows of their HSPs, and the run's record of the `Search`'s query where the document drops
/// it, `KeptSearch::dropped`), or one that a call before kept (`Kept`, as that call wrote it).
enum MadeHit<'c> {
    Call {
        q_idx: usize,
        s_idx: usize,
        lists: &'c [BlastpHspList],
        rows: &'c [PairwiseHit],
        dropped: Option<&'c crate::report::query_bioseq::DroppedQuery>,
    },
    Kept(&'c HeldSearchHit),
}

impl<'c> MadeSearch<'c> {
    /// The `Search` that a call before kept, where this call makes its report.
    fn kept(search: &'c HeldSearch) -> Self {
        MadeSearch {
            query: search.xml_query(),
            hits: search.hits.iter().map(MadeHit::Kept).collect(),
            of: search.of,
            kept: Some(search),
        }
    }
}

/// What a held report reads where a call makes it (`BlastpXml::made`): the call's subjects and
/// the names that it made of them before the first byte for the call's `Hit`s; for those that a
/// call before kept, what they keep (`held_report::KeptRecords`, with the records that the walks
/// made of the report's `Hit`s, `records`: the report's slices of `BlastpXml::made_records` and of
/// `BlastpXml::db_walk`'s).
struct MadeRecords<'c> {
    subjects: &'c XmlSubjects<'c>,
    names: &'c SubjectNameCache<'c, 'c>,
    records: KeptRecords<'c>,
    /// Whether the call's queries are dropped from the scope where the report is made
    /// (`Xml2Run::query_dropped` of the call's document): the form of a call's own `Hit` that
    /// writes a made record (`MadeRecord::form`), and whether the scope of the call's query finds
    /// a query for its `Hit`s (`call_names`).
    query_dropped: bool,
}

impl MadeRecords<'_> {
    /// The names and `Hit_len` of the call's `Hit` of subject `s_idx` in the report of its result
    /// `q_idx` whose query's record is `dropped` (`KeptSearch::dropped`), as the call's report
    /// that is not held shows them (`SubjectNameCache::held`): where the call's queries stay in the
    /// scope (`query_dropped`), the query that the scope of the call's query finds for it.
    fn call_names(
        &self,
        q_idx: usize,
        s_idx: usize,
        dropped: Option<&crate::report::query_bioseq::DroppedQuery>,
    ) -> Result<(&HitNames, SubjectPos)> {
        self.names.held(self.scope_query(q_idx), dropped, s_idx)
    }

    /// The call's query `q_idx` where the scope of the report finds queries for its `Hit`s and
    /// their HSPs (`XmlSubjects::found`): `None` where the call's queries are dropped from it
    /// (`query_dropped`).
    fn scope_query(&self, q_idx: usize) -> Option<usize> {
        (!self.query_dropped).then_some(q_idx)
    }

    /// The names that `hit` shows, whose lookups the document posts where the report is made
    /// (`StructuredXml::hold_hits`).
    fn names<'h>(&'h self, hit: &'h MadeHit<'_>) -> Result<&'h SubjectNames> {
        match *hit {
            MadeHit::Call {
                q_idx,
                s_idx,
                dropped,
                ..
            } => self.call_names(q_idx, s_idx, dropped)?.0.names(),
            MadeHit::Kept(hit) => hit.names.names(),
        }
    }

    /// The call's `Search` `search` as a later call makes it (`HeldSearch`): its query's id,
    /// title and length, the call's run `run`, and each `Hit` with the names and length that the
    /// call writes for it, its HSPs as the report made later writes them (`KeptHsps`, each list
    /// by its own subject's load, `XmlSubjects::hsps_caught`, and all by whether
    /// the run's query is dropped there; copied: the call's hit lists and rows end with it), and
    /// the text of its lookups that `text` makes of its names and `Hit` (the call's
    /// `TaxdbPrinter`, in the order of the call's reports).
    fn keep(
        &self,
        search: &MadeSearch<'_>,
        run: &Arc<HeldRun>,
        mut text: impl FnMut(&SubjectNames, &XmlHit<'_>) -> Result<Option<HeldHitText>>,
    ) -> Result<HeldSearch> {
        // NCBI's `catch` writes the HSPs of a dropped query that the scope gives no sequence.
        let caught = !search.query.found
            && run
                .params
                .as_ref()
                .is_some_and(|params| params.query_dropped);
        let hits = search
            .hits
            .iter()
            .map(|hit| {
                let MadeHit::Call {
                    q_idx,
                    s_idx,
                    lists,
                    rows,
                    dropped,
                } = *hit
                else {
                    bail!("LOSAT internal error: a kept Search of the held report is kept again");
                };
                let XmlSubjects::Database { .. } = self.subjects else {
                    bail!(
                        "LOSAT internal error: a held report of -subject records is kept for later"
                    );
                };
                let (names, len) = self.call_names(q_idx, s_idx, dropped)?;
                Ok(HeldSearchHit {
                    text: match names {
                        HitNames::Names(names) => text(names, &XmlHit::of(names, len))?,
                        HitNames::Unread => None,
                    },
                    names: names.xml2_kept(),
                    len,
                    hsps: KeptHsps::of(
                        lists.iter().filter_map(|hsp_list| {
                            let own = hsp_list.hsps.first()?.s_idx as usize;
                            let query = self.scope_query(q_idx);
                            let caught = self.subjects.hsps_caught(query, s_idx, own);
                            Some((caught, &hsp_list.hsps[..]))
                        }),
                        rows,
                        caught,
                    )?,
                })
            })
            .collect::<Result<_>>()?;
        let query = search.query;
        Ok(HeldSearch {
            id: query.id.to_vec(),
            title: query.title.to_vec(),
            len: query.len,
            stats: query.stats,
            message: query.message.map(<[u8]>::to_vec),
            masks: query.masks.to_vec(),
            result: query.result,
            joins: query.joins_held,
            found: query.found,
            hits,
            run: Arc::clone(run),
            of: search.of,
        })
    }
}

impl<'c> HeldRecords for MadeRecords<'c> {
    type Search = MadeSearch<'c>;
    type Hit = MadeHit<'c>;

    fn search<'s>(&'s self, search: &'s MadeSearch<'c>) -> (XmlQuery<'s>, &'s [MadeHit<'c>]) {
        (search.query, &search.hits)
    }

    fn of(&self, search: &MadeSearch<'c>) -> HeldOf {
        search.of
    }

    // The call's checks of its loads (`ListedTitles::check_parsed_reports`, by key) take the loads
    // of its held reports too (`HitLoads::made` notes each `Hit`'s answer by its key), as
    // `BlastpDatabase::check_held_in` leaves a call's own `Hit`s to them: a `Hit` writes the record
    // that the call's reports write for its subject (`HitLoads::written_holder`), which the answer
    // where NCBI makes the report gives; one whose Seq-align id the scope there finds as a query,
    // which loads nothing, that query's (`MadeRecord`, as a kept `Hit`'s). A kept `Hit`'s answer
    // was checked by `check_held_in`.
    fn record(
        &self,
        hit: &MadeHit<'c>,
        answer: Option<HitLoad>,
        key: Option<MadeKey>,
    ) -> Result<HeldRecord> {
        let s_idx = match *hit {
            MadeHit::Call { s_idx, .. } => s_idx,
            MadeHit::Kept(hit) => return self.records.record(hit, answer, key),
        };
        if let Some(made) = self.records.made(key) {
            return Ok(made.record);
        }
        let written = match self.subjects {
            XmlSubjects::Database { loads, .. } => loads.written_holder(s_idx),
            XmlSubjects::Records { .. } => None,
        };
        let record = written.map_or(HeldRecord::Own, |(holder, line)| {
            HeldRecord::Holder(holder, line)
        });
        if answer.is_some_and(|answer| HeldRecord::written(answer) != record) {
            bail!(
                "LOSAT internal error: the held report's Hit of subject {s_idx} writes another \
                 record where NCBI makes the report"
            );
        }
        Ok(record)
    }

    fn form(
        &self,
        search: &MadeSearch<'c>,
        hit: &MadeHit<'c>,
        record: HeldRecord,
        key: Option<MadeKey>,
    ) -> Result<Option<HeldForm>> {
        match (hit, search.kept) {
            (MadeHit::Call { .. }, _) => self
                .records
                .made(key)
                .map(|made| made.form(self.query_dropped, search.query.found))
                .transpose(),
            (MadeHit::Kept(hit), Some(kept)) => self.records.form(kept, hit, record, key),
            (MadeHit::Kept(_), None) => {
                bail!("LOSAT internal error: a kept Hit of the held report is the call's own")
            }
        }
    }

    fn hit<'s>(&'s self, hit: &'s MadeHit<'c>, _: HeldRecord) -> Result<XmlHit<'s>> {
        match *hit {
            MadeHit::Call {
                q_idx,
                s_idx,
                dropped,
                ..
            } => {
                let (names, len) = self.call_names(q_idx, s_idx, dropped)?;
                Ok(XmlHit::of(names.names()?, len))
            }
            MadeHit::Kept(hit) => Ok(XmlHit::of(hit.names.names()?, hit.len)),
        }
    }

    fn write_hsps(
        &self,
        hit: &MadeHit<'c>,
        record: HeldRecord,
        sink: &mut HspSink<'_>,
        flags: HspFlags,
    ) -> Result<()> {
        match *hit {
            MadeHit::Call {
                q_idx,
                s_idx,
                lists,
                rows,
                ..
            } => write_lists(
                sink,
                lists,
                &mut rows.iter(),
                |own| {
                    self.subjects
                        .hsps_caught(self.scope_query(q_idx), s_idx, own)
                },
                flags,
            ),
            MadeHit::Kept(hit) => self.records.write_hsps(hit, record, sink, flags),
        }
    }
}

/// The `Hit`s of the call's result `q_idx`'s hit list `hit_list` as the document shows them
/// (`hit_ranges`), each with the rows of its HSPs among `rows` (the rows of the list's HSPs in
/// order) and the run's record of the query where the document drops it (`dropped`,
/// `KeptSearch::dropped`).
fn call_hits<'c>(
    subjects: &XmlSubjects<'_>,
    (q_idx, hit_list): (usize, Option<&'c BlastpHitList>),
    rows: &'c [PairwiseHit],
    dropped: Option<&'c crate::report::query_bioseq::DroppedQuery>,
) -> Vec<MadeHit<'c>> {
    let Some(hit_list) = hit_list else {
        return Vec::new();
    };
    let lists = &hit_list.hsplist_array[..hit_list.hsplist_count.min(hit_list.hsplist_array.len())];
    let mut first = 0usize;
    hit_ranges(
        lists,
        |hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize),
        |first, s_idx| subjects.joins(first, s_idx),
    )
    .into_iter()
    .map(|range| {
        let lists = &lists[range];
        let count: usize = lists.iter().map(|hsp_list| hsp_list.hsps.len()).sum();
        let start = first.min(rows.len());
        first += count;
        MadeHit::Call {
            q_idx,
            s_idx: lists[0].hsps[0].s_idx as usize,
            lists,
            rows: &rows[start..first.min(rows.len())],
            dropped,
        }
    })
    .collect()
}

/// The report that a walk made at the arrival of result `at` (`made`: its made reports, `at`
/// ascending, `BlastpXml::made`).
fn made_at(made: &[HeldMade], at: usize) -> Option<&HeldMade> {
    made.get(made.partition_point(|made| made.at < at))
        .filter(|made| made.at == at)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
/// The report that the call's walk made at the arrival of result `at` whose answers its own writer
/// reads there (`made`: `BlastpXml::made`): not one that the walk made first, before its batch's
/// prefetch (`HeldMade::made_first`), which is the report that a result of another database
/// before the call made at its own arrival (deltablast's domain section, whose writer reads it as
/// its `-db` walk's, `BlastpXml::db_walk`; in the domain database's walk of a later batch's first
/// section, the batch before's last section, whose report that batch's first query's round 1
/// made). The call's own report there, if it makes one, is the one held before it (of the last
/// section's `Hit`s for the first query's round 1 after the sections of a batch of several
/// queries; of the batch before's `-db` `Hit`s for that later batch's first section).
fn own_made_at(made: &[HeldMade], at: usize) -> Option<&HeldMade> {
    made[made.partition_point(|made| made.at < at)..]
        .iter()
        .take_while(|made| made.at == at)
        .find(|made| !made.made_first)
}

/// The records that a walk made for the `Hit`s of its report at the arrival of result `at`
/// (`records`: its records, `at` ascending, `BlastpXml::made_records`).
fn records_at(records: &[MadeRecord], at: usize) -> &[MadeRecord] {
    let records = &records[records.partition_point(|record| record.at < at)..];
    &records[..records.partition_point(|record| record.at == at)]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
/// Makes the held database report of the `Search`es that the calls before handed on (`carried`,
/// emptied) and the results `kept` (in order; emptied) into `document` where NCBI makes it, at
/// the arrival of result `at` that does not join it (the number of the results: the epilog), by
/// that point's answers of the walk of each database (`BlastpXml::made`, and `-db`'s
/// `BlastpXml::db_walk` where a domain section makes it; `held_report::write_held_report`), with
/// the head of its first `Search`'s call (`held_report::with_head_params`), and the rows of the
/// results' HSPs (asked of `rows` now, in order; those of a result that a later one joins are
/// copied before the later one's are made), and hands the document the texts of its `Hit`s'
/// lookups (`StructuredXml::hold_hits`: those that the keeping calls made, `HeldSearchHit::text`,
/// and by `taxdb_printer` where the call posts for the call's own). Nothing where nothing is kept.
fn make_kept<W: StructuredXml>(
    xml: &BlastpXml<'_>,
    (document, buf): (&mut W, &mut Vec<u8>),
    (kept, carried, at): (
        &mut Vec<KeptSearch<'_>>,
        Option<&mut Vec<HeldSearch>>,
        usize,
    ),
    (hit_lists, rows): (&[Option<BlastpHitList>], &mut QueryRows<'_>),
    (names, taxdb_printer, posting): (
        &SubjectNameCache<'_, '_>,
        &mut crate::algorithm::common::database::TaxdbPrinter<'_>,
        bool,
    ),
) -> Result<()> {
    let carried = carried.map(std::mem::take).unwrap_or_default();
    let kept = std::mem::take(kept);
    if carried.is_empty() && kept.is_empty() {
        return Ok(());
    }
    let earlier = kept.len().saturating_sub(1);
    let mut earlier_rows: Vec<Vec<PairwiseHit>> = Vec::with_capacity(earlier);
    for search in &kept[..earlier] {
        let hit_list = hit_lists[search.q_idx].as_ref();
        earlier_rows.push(match hit_list {
            Some(_) => search
                .rows(hit_list, rows.query(search.q_idx)?)
                .into_owned(),
            None => Vec::new(),
        });
    }
    let last_rows = match kept.last() {
        Some(last) if hit_lists[last.q_idx].is_some() => {
            last.rows(hit_lists[last.q_idx].as_ref(), rows.query(last.q_idx)?)
        }
        _ => std::borrow::Cow::Borrowed(&[][..]),
    };
    let searches: Vec<MadeSearch<'_>> = carried
        .iter()
        .map(MadeSearch::kept)
        .chain(
            kept.iter()
                .zip(earlier_rows.iter().map(Vec::as_slice).chain([&*last_rows]))
                .map(|(search, rows)| MadeSearch {
                    query: search.query,
                    hits: call_hits(
                        &xml.subjects,
                        (search.q_idx, hit_lists[search.q_idx].as_ref()),
                        rows,
                        search.dropped,
                    ),
                    of: xml.held_of,
                    kept: None,
                }),
        )
        .collect();
    let none = HeldMade {
        at,
        hits: Vec::new(),
        answers: Vec::new(),
        thrown: None,
        exception: None,
        made_first: false,
    };
    // A walk's made reports and records follow its arrivals, `at` ascending (`BlastpXml::made`,
    // `BlastpXml::made_records`): this report's are found by `at` (a `Hit` of the call's own may
    // be in reports made at several arrivals). The call's walk answers the `Search`es of its
    // database (`own_made_at`); `-db`'s, where a domain section makes the report, its `-db`
    // `Search`es.
    let own = (xml.held_of, own_made_at(xml.made, at).unwrap_or(&none));
    let db = xml
        .db_walk
        .and_then(|(made, _)| made_at(made, at))
        .map(|made| [own, (HeldOf::Db, made)]);
    let walks = db
        .as_ref()
        .map_or(std::slice::from_ref(&own), |both| &both[..]);
    let mut made_records = KeptRecords::of(xml.held_of, records_at(xml.made_records, at));
    if let Some((_, records)) = xml.db_walk {
        made_records = made_records.with(HeldOf::Db, records_at(records, at));
    }
    let records = MadeRecords {
        subjects: &xml.subjects,
        names,
        records: made_records,
        query_dropped: document
            .run_params()
            .is_some_and(|params| params.query_dropped),
    };
    // The head of the report: its first `Search`'s call's run (the making call's own where the
    // report starts in the call).
    let head = carried.first().map(|search| &*search.run);
    let run = head.map_or(xml.run, HeldRun::xml_run);
    let flags = head.map_or((xml.query_other_coding, xml.program_type), |head| {
        head.flags
    });
    let mut texts = Vec::new();
    with_head_params(&mut *document, head, |document| {
        write_held_report(
            (document, &run),
            (&records, &searches),
            walks,
            flags,
            buf,
            |hit, written, made| {
                match *hit {
                    MadeHit::Kept(hit) => texts.extend(super::held_report::kept_hit_text(
                        hit.text.as_ref(),
                        (written, made),
                        (&mut *taxdb_printer, posting),
                    )?),
                    // A held report's reads of the definition lines post nothing: psiblast and
                    // deltablast refuse a database whose titles post (`TitleReads::of_outfmts`).
                    MadeHit::Call { .. } if posting && written.lookup_throws.is_none() => {
                        let names = match made {
                            Some(names) => names,
                            None => records.names(hit)?,
                        };
                        texts.push(taxdb_printer.held_hit(names)?);
                    }
                    MadeHit::Call { .. } => {}
                }
                Ok(())
            },
        )
    })?;
    document.hold_hits(texts);
    Ok(())
}

/// Hands the call's results `kept` (in order) of the held database report that a later call or
/// the run's epilog makes on to it: each kept as `held` keeps it, after those that the calls
/// before kept (`MadeRecords::keep`, with the call's run and the rows of its HSPs, asked of `rows`
/// now in order), with the texts of its `Hit`s' lookups by `taxdb_printer` where the call posts
/// (after those of the reports that the call made, in the order of the call's reports).
fn hand_on_kept<W: StructuredXml>(
    xml: &BlastpXml<'_>,
    document: &W,
    (kept, held): (Vec<KeptSearch<'_>>, &mut Vec<HeldSearch>),
    (hit_lists, rows): (&[Option<BlastpHitList>], &mut QueryRows<'_>),
    (names, taxdb_printer, posting): (
        &SubjectNameCache<'_, '_>,
        &mut crate::algorithm::common::database::TaxdbPrinter<'_>,
        bool,
    ),
) -> Result<()> {
    let run = Arc::new(HeldRun::of(
        &xml.run,
        document.run_params().cloned(),
        (xml.query_other_coding, xml.program_type),
    ));
    let records = MadeRecords {
        subjects: &xml.subjects,
        names,
        records: KeptRecords::of(xml.held_of, xml.made_records),
        query_dropped: document
            .run_params()
            .is_some_and(|params| params.query_dropped),
    };
    for search in kept {
        let hit_list = hit_lists[search.q_idx].as_ref();
        let hit_rows = match hit_list {
            Some(_) => search.rows(hit_list, rows.query(search.q_idx)?),
            None => std::borrow::Cow::Borrowed(&[][..]),
        };
        let made = MadeSearch {
            query: search.query,
            hits: call_hits(
                &xml.subjects,
                (search.q_idx, hit_list),
                &hit_rows,
                search.dropped,
            ),
            of: xml.held_of,
            kept: None,
        };
        held.push(records.keep(&made, &run, |names, hit| {
            // A held report's reads of the definition lines post nothing (`make_kept`).
            if posting && hit.lookup_throws.is_none() {
                Ok(Some(taxdb_printer.held_hit(names)?))
            } else {
                Ok(None)
            }
        })?);
    }
    Ok(())
}

/// The query's molecule (`BlastpXml::query_other_coding`, whose rows throw where it is `other`)
/// and the program (`BlastpXml::program_type`) of the HSPs of a document ([`write_hsp`]).
pub(crate) type HspFlags = (Option<i32>, Option<crate::report::record::ProgramType>);

/// The words of a `Hit` whose HSPs have no rows left ([`write_hsp`]).
pub(crate) const ROWS_END: &str = "BLASTP report rows do not cover the hit list";

/// Fails a document's HSP where the query is of the molecule `other` (`query_other_coding`).
fn check_query_rows(query_other_coding: Option<i32>) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:280-300
    // The rows read the query's letters, which throw for a query of the molecule `other`;
    // `s_BlastXMLAddIteration` catches it.
    if let Some(coding) = query_other_coding {
        return Err(crate::report::blast_xml::CaughtException(
            crate::report::tabular::query_sequence_exception(coding),
        )
        .into());
    }
    Ok(())
}

/// What NCBI's `catch` writes of an HSP whose alignment the scope does not read
/// (`XmlHsp::unaligned`): the Seq-align's scores and the engine's count of identities
/// (`PairwiseHit::seqalign_num_ident`), all that a held report whose query is dropped keeps of
/// it (`held_report::KeptHsps::Caught`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct CaughtHsp {
    raw_score: i32,
    bit_score: f64,
    e_value: f64,
    num_ident: i64,
}

impl CaughtHsp {
    /// What the `catch` writes of `hsp`, whose rows are `row`.
    pub(crate) fn of(hsp: &BlastpHsp, row: &PairwiseHit) -> Self {
        CaughtHsp {
            raw_score: hsp.raw_score,
            bit_score: hsp.bit_score,
            e_value: hsp.e_value,
            num_ident: row.seqalign_num_ident,
        }
    }

    /// The count of identities that the document writes for the program `program_type`.
    fn identities(self, program_type: Option<crate::report::record::ProgramType>) -> i32 {
        read_num_ident(self.num_ident, program_type)
    }

    /// Writes the HSP through `hsps` where it writes HSPs without their alignment
    /// (`HspSink::unaligned`); false, writing nothing, where it writes the alignment.
    fn write(
        self,
        hsps: &mut HspSink<'_>,
        program_type: Option<crate::report::record::ProgramType>,
    ) -> Result<bool> {
        hsps.unaligned([XmlHsp::unaligned(
            self.raw_score,
            self.bit_score,
            seqalign_evalue_read(self.e_value),
            self.identities(program_type),
        )])
    }

    /// Writes the HSP of a held report whose query is dropped through `hsps` as [`write_hsp`]
    /// writes it there, with `flags`.
    pub(crate) fn write_kept(
        self,
        hsps: &mut HspSink<'_>,
        (query_other_coding, program_type): HspFlags,
    ) -> Result<()> {
        check_query_rows(query_other_coding)?;
        if !self.write(hsps, program_type)? {
            bail!(
                "LOSAT internal error: an HSP of a held report that was kept without its \
                 alignment is written with it"
            );
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:142-165
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// Writes the HSPs of the HSP lists `lists` of a `Hit` (its range, `hit_ranges`) with their rows
/// taken from `rows` (in order) through `sink` ([`write_hsp`], with `flags`), each list's after
/// `HspSink::subject` with `caught` of its subject (`XmlSubjects::hsps_caught`): each HSP's `try`
/// gets the Bioseq handle of its own Seq-align's subject. A list without HSPs writes nothing.
fn write_lists<'r>(
    sink: &mut HspSink<'_>,
    lists: &[BlastpHspList],
    rows: &mut impl Iterator<Item = &'r PairwiseHit>,
    caught: impl Fn(usize) -> Option<bool>,
    flags: HspFlags,
) -> Result<()> {
    for list in lists {
        let Some(first) = list.hsps.first() else {
            continue;
        };
        let caught = caught(first.s_idx as usize);
        write_list(sink, (caught, &list.hsps), rows, flags)?;
    }
    Ok(())
}

/// Writes the HSPs `hsps` of one HSP list of a `Hit` with their rows taken from `rows` (in order)
/// through `sink` ([`write_hsp`], with `flags`), after `HspSink::subject` with the state `caught`
/// of their subject: the one list body of the call's own reports and of a kept `Hit`
/// (`held_report::KeptList`).
pub(crate) fn write_list<'r>(
    sink: &mut HspSink<'_>,
    (caught, hsps): (Option<bool>, &[BlastpHsp]),
    rows: &mut impl Iterator<Item = &'r PairwiseHit>,
    flags: HspFlags,
) -> Result<()> {
    sink.subject(caught);
    hsps.iter()
        .try_for_each(|hsp| write_hsp(sink, hsp, rows.next(), flags))
}

/// Writes the HSP `hsp` of a `Hit` with its rows `row` (`None` where the report's rows end
/// before it) through `hsps`, for a query whose rows throw where it is of the molecule `other`
/// (`query_other_coding`, `BlastpXml::query_other_coding`) and the program `program_type`
/// (`BlastpXml::program_type`): the one HSP body of the documents, the rounds' reports and the
/// held database report that NCBI makes later (`held_report::write_held_report`).
pub(crate) fn write_hsp(
    hsps: &mut HspSink<'_>,
    hsp: &super::hsp::BlastpHsp,
    row: Option<&PairwiseHit>,
    (query_other_coding, program_type): HspFlags,
) -> Result<()> {
    check_query_rows(query_other_coding)?;
    let row = row.context(ROWS_END)?;
    let caught = CaughtHsp::of(hsp, row);
    if caught.write(hsps, program_type)? {
        return Ok(());
    }
    let identities = caught.identities(program_type);
    let (Some(qrow), Some(srow)) = (&row.query_seq, &row.subject_seq) else {
        bail!("unimplemented BLASTP report alignment for final HSP");
    };
    // The Seq-align's ends (`BlastpHsp::seqalign_ends`).
    let (q_end, s_end) = hsp.seqalign_ends();
    hsps.hsp(&XmlHsp {
        score: hsp.raw_score,
        bit_score: hsp.bit_score,
        evalue: seqalign_evalue_read(hsp.e_value),
        query_from: hsp.q_start as i32,
        query_to: q_end as i32,
        hit_from: hsp.s_start as i64,
        hit_to: s_end as i64,
        query_frame: 0,
        hit_frame: 0,
        framed: [false, false],
        qrow: qrow.as_bytes(),
        srow: srow.as_bytes(),
        ops: hsp.gap_info.as_deref(),
        query_first: hsp.q_start as i32 - 1,
        query_step: 1,
        blastn: false,
        alignment_identities: identities,
    })
}

#[cfg(test)]
#[path = "blast_xml_tests.rs"]
mod tests;
