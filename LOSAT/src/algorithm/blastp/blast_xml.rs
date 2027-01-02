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

use super::hsp::{BlastpHitList, BlastpHsp, BlastpHspList};
use crate::report::blast_xml::names;
use crate::report::blast_xml::writer::HspSink;
use crate::report::blast_xml::{
    hit_ranges, written_queries, QueryMask, StructuredXml, SubjectNameCache, XmlHit, XmlHsp,
    XmlQuery, XmlRun, XmlStats, XmlSubjects,
};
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
    /// `-db`): it writes a report at the arrival of the next result that does not join it, or at
    /// the epilog, and the messages of its `Hit`s' loads and lookups come there
    /// (`StructuredXml::hold_hits`, `StructuredXml::arrive`, `QueryWarnings::held_arrival`).
    pub held_hits: bool,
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
/// `xml.epilog`. `rows` gives the rows of each query's HSPs, in the lists' order.
pub(crate) fn write_blastp_xml<W: StructuredXml>(
    xml: &BlastpXml<'_>,
    document: &mut W,
    hit_lists: &[Option<BlastpHitList>],
    rows: &mut QueryRows<'_>,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
) -> Result<()> {
    let written = write_documents(
        xml,
        document,
        hit_lists,
        rows,
        writer,
        warnings.as_deref_mut(),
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
    let dropped_text = |searched, record, warnings: &[String], has_hits| {
        let mut text = names::dropped_query_text(
            record,
            xml.warning_title.unwrap_or(&record.title),
            warnings,
            has_hits,
        );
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
    // The names of the subjects with hits in the written reports, made once each; a title NCBI crashes on is refused here, before the first byte.
    let mut subjects = SubjectNameCache::new(&xml.subjects);
    for hit_list in hit_lists.iter().take(reports) {
        let Some(hit_list) = hit_list else {
            continue;
        };
        for hsp_list in hit_list.hsplist_array.iter().take(hit_list.hsplist_count) {
            if let Some(hsp) = hsp_list.hsps.first() {
                let s_idx = hsp.s_idx as usize;
                subjects.get(s_idx, program)?;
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
    // `before_texts` (`RecordNames::query_id`), made before the results.
    let shown_ids: Vec<std::borrow::Cow<'_, [u8]>> = xml.queries.records[..reports]
        .iter()
        .map(|record| record.names().query_id())
        .collect();
    let before_ids: Vec<std::borrow::Cow<'_, [u8]>> = before_texts
        .iter()
        .map(|(_, record, _)| record.names().query_id())
        .collect();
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
        // The held report posts here; the arriving one's document writes it (`Xml2Document::report`).
        if xml.held_hits && !joins {
            document.arrive(
                warnings
                    .as_deref()
                    .and_then(|warnings| warnings.held_arrival(q_idx)),
            );
        }
        if q_idx == reports {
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
        let query = XmlQuery {
            id: text.query_id(shown_id),
            title: &text.title,
            len: len as i32,
            stats: xml.stats[q_idx],
            message: texts[q_idx].message.as_deref(),
            result: crate::report::blast_xml::ResultSet::of_batch(xml.searched[q_idx]),
            masks: &xml.masks[q_idx],
            joins_held: show.joins_held || xml.follows_query,
            found: false,
        };
        // What NCBI posts where it loads the subject of each `Hit` (`HitPosts`): the texts of the
        // subjects that the query's report reads one by one (`QueryWarnings::subject_read`) and
        // the taxonomy database's messages.
        let mut posts = crate::report::query_warnings::HitPosts::new(
            warnings
                .as_deref()
                .is_some_and(|warnings| warnings.reads_with_texts(query_of(q_idx))),
        );
        let hit_rows: &[PairwiseHit] = match hit_list {
            Some(_) => rows.query(q_idx)?,
            None => &[],
        };
        let mut next_row = 0usize;
        let posting = warnings.is_some();
        // NCBI's posts of the formatter's read of each `Hit`'s definition line.
        let titles = warnings
            .as_deref()
            .and_then(crate::report::query_warnings::QueryWarnings::title_decodes);
        // The messages of a held report's `Hit`s, posted where NCBI makes it (`arrive`).
        let mut held_texts = Vec::new();
        let written = document.query(&xml.run, &query, &mut buf, |sink| {
            let Some(hit_list) = hit_list else {
                return Ok(());
            };
            let lists =
                &hit_list.hsplist_array[..hit_list.hsplist_count.min(hit_list.hsplist_array.len())];
            // A subject whose HSPs the `Hit` of an earlier one shows (`hit_ranges`:
            // `XmlSubjects::joins` of the `Hit`'s first subject).
            let ranges = hit_ranges(
                lists,
                |hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize),
                |first, s_idx| xml.subjects.joins(first, s_idx),
            );
            for range in ranges {
                let s_idx = named_subject(&xml.subjects, &lists[range.clone()]);
                let (subject, length) = subjects.hit(Some(q_idx), s_idx, program)?;
                let hit = XmlHit::of(subject, length);
                if xml.held_hits {
                    if posting && hit.lookup_throws.is_none() {
                        held_texts.push(taxdb_printer.held_hit(subject)?);
                    }
                } else {
                    // NCBI's messages about the taxonomy database: opening and the volume's lookup
                    // at the first `Hit` that needs them, the lookup of the `Hit` every time.
                    posts.hit(sink.position(), &hit, s_idx as u32, titles, |texts| {
                        if posting {
                            taxdb_printer.at_names(subject, texts)
                        } else {
                            Ok(())
                        }
                    })?;
                }
                sink.hit(&hit, |hsps| {
                    for hsp in lists[range].iter().flat_map(|hsp_list| &hsp_list.hsps) {
                        let row = hit_rows.get(next_row);
                        next_row += 1;
                        write_hsp(hsps, hsp, row, (xml.query_other_coding, xml.program_type))?;
                    }
                    Ok(())
                })?;
            }
            Ok(())
        });
        document.hold_hits(held_texts);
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
    if xml.epilog {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
        // The epilog makes the held database report.
        if xml.held_hits {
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

/// The subject whose names the `Hit` of the HSP lists `lists` (`hit_ranges`) shows
/// (`XmlSubjects::naming_subject`).
fn named_subject(subjects: &XmlSubjects<'_>, lists: &[BlastpHspList]) -> usize {
    let hsps = lists.iter().filter_map(|hsp_list| hsp_list.hsps.first());
    subjects.naming_subject(hsps.map(|hsp| hsp.s_idx as usize))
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

/// Writes the HSP `hsp` of a `Hit` with its rows `row` (`None` where the report's rows end
/// before it) through `hsps`, for a query whose rows throw where it is of the molecule `other`
/// (`query_other_coding`, `BlastpXml::query_other_coding`) and the program `program_type`
/// (`BlastpXml::program_type`): the one HSP body of the documents.
pub(crate) fn write_hsp(
    hsps: &mut HspSink<'_>,
    hsp: &super::hsp::BlastpHsp,
    row: Option<&PairwiseHit>,
    (query_other_coding, program_type): HspFlags,
) -> Result<()> {
    check_query_rows(query_other_coding)?;
    let row = row.context(ROWS_END)?;
    let identities = read_num_ident(row.seqalign_num_ident, program_type);
    // NCBI's `catch` writes an HSP whose alignment the scope does not read (a dropped query's) with
    // the Seq-align's scores and the engine's count of identities.
    if hsps.unaligned([XmlHsp::unaligned(
        hsp.raw_score,
        hsp.bit_score,
        seqalign_evalue_read(hsp.e_value),
        identities,
    )])? {
        return Ok(());
    }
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
