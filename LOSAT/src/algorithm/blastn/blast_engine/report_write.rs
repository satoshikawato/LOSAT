//! Parts of `post_process_hits_and_write` (the report of one call): the refusals of the pairwise
//! formats (outfmt 0 to 4), the SAM writer (outfmt 17), the structured documents (outfmt 5, 13 to 16)
//! and the subjects' names that the Seq-align, archive and SAM writers take.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-755 (the XML, XML2 and
//! SAM branches of `CBlastFormat::x_PrintStructuredReport`, cited in `write_structured_xml` and
//! `write_sam`). The refusals have no NCBI counterpart (see `refuse_pairwise_reports`).
//!
//! This module is a child of `run` for what `run` keeps private (the types `BlastnReportInputs` and
//! `SamTarget`, the module `database`). Each function holds the statements of one part of
//! `post_process_hits_and_write`, in their order, and reads what that part read.

use super::{
    database, BlastnHitList, BlastnOutputFormat, BlastnReportInputs, SamTarget, SubjectLetters,
};
use crate::algorithm::blastn::pairwise::shown_query_masks;
use crate::algorithm::blastn::sam;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::blast_xml::StructuredXml;
use crate::report::pairwise::PairwiseHit;
use crate::report::record::{QueryNames, SubjectNames};
use crate::report::sam::SamFinds;
use anyhow::Result;
use std::sync::Arc;

/// The refusals of the pairwise formats of the call (outfmt 0 to 4), before any format of it is
/// written, each format's (`FormatRefusal`, `query_bioseq::refuse_pairwise_formats`; line RG item
/// X7-2h, review RV2H-1 A-F5), in the order of its command line alone: a description line that
/// shows what LOSAT does not write as NCBI (`common::database::refuse_described_lines`, of a
/// database search; of the `-subject` records whose ids `-parse_deflines` read,
/// `refuse_described_records`), a reported database sequence whose display id NCBI's scope finds
/// as a query (`refuse_display_ids_in_run_scopes`), and in a query-anchored report (outfmt 1 to 4)
/// one that NCBI BLAST+ aborts: a query whose own record is one of the subjects (`-subject`) or
/// whose own Bioseq NCBI's scope finds for a reported database sequence (`rows`,
/// `pairwise::Rows::found_at`). `rows_of` renders the hits of a range of queries; `pairwise_hits`
/// holds those of every query when the call made them already. `output_formats` are the call's
/// formats, 1:1 with `formats`.
///
/// No NCBI counterpart: the refusal is LOSAT's (PD-LOSAT-NCBI-DEFECTS rule 3); NCBI writes bytes before
/// the abort that depend on its buffers. It runs once per call, after `subject_titles` is made.
/// The pairwise report and the query-anchored formats (outfmt 0 to 4) write a found query's record
/// or title where `found` holds one (`found_records`, line RG item X7-3), as BLASTP's.
#[allow(clippy::too_many_arguments)]
pub(super) fn refuse_pairwise_reports(
    output_formats: &[BlastnOutputFormat],
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    report: &BlastnReportInputs<'_>,
    hit_lists: &[Option<BlastnHitList>],
    pairwise_hits: Option<&[PairwiseHit]>,
    subject_titles: &[Arc<[u8]>],
    rows_of: &dyn Fn(std::ops::Range<usize>) -> Result<Vec<PairwiseHit>>,
    (rows, found): (
        Option<&crate::algorithm::blastn::pairwise::Rows<'_>>,
        crate::report::pairwise::FoundRecords<'_>,
    ),
) -> Result<()> {
    // The query-anchored formats (outfmt 1 to 4, line RG T3b), before any format of the call is
    // written, as BLASTP's (`blast_engine::run_call`): a query whose own record is one of the
    // subjects (`-subject`, `-parse_deflines`) or whose own Bioseq the scope finds for a reported
    // database sequence (line RG item X7-3) and whose section NCBI BLAST+ aborts on
    // (`pairwise::section_aborts`, PD-LOSAT-NCBI-DEFECTS rule 3), and in outfmt 0 to 4 a reported
    // database sequence whose display id NCBI's scope finds as a query of its batch where the
    // report does not write that query's title or record
    // (`common::database::refuse_display_ids_of_queries`, line RG item X7-1). The Seq-align ids
    // are checked per batch (`report::query_bioseq::check`). NCBI's bytes before an abort depend
    // on its buffers, so LOSAT writes none of the format's.
    let sort = report.formatting.report_sort();
    let rows_of_query = |q_idx: usize| query_rows(pairwise_hits, rows_of, q_idx);
    let reported_ranks = |q_idx: usize| reported_subjects(hit_lists, q_idx);
    // The subjects whose description lines the reports of query `q_idx` show (`view`'s
    // `-sorthits` and `-sorthsps`, `PairwiseView::report_sort`). The records shown in one hit
    // (`db_subject::joins_in_hit`; after a sort, those whose Seq-align ids match,
    // `rejoins_in_hit`) show one description line, the first's.
    let described = |view: crate::report::pairwise::PairwiseView, q_idx: usize| {
        let rows = rows_of_query(q_idx)?;
        Ok(crate::report::pairwise::blastp_described_subjects(
            (view.report_sort(sort), false),
            None,
            report.num_descriptions,
            q_idx,
            &rows,
            crate::report::db_subject::rank_search_joins(report.database_parsed),
        ))
    };
    let database = report.database_ordinals.zip(report.database_reader);
    let oids = database.map(|(_, reader)| reader.oid_map());
    let mut pairwise_batches = None;
    // Outfmt 1 to 4 of a database search likewise, for a query whose scope finds its own Bioseq
    // for a reported sequence (line RG item X7-3, `pairwise::Rows::found_at`, which the rows of
    // outfmt 0 to 4 read: that sequence's rows in the query's section are the query's,
    // `anchored::AnchoredSequences`); asked only where the scope finds some reported sequence
    // (`found`, the records of those sequences). A `-subject` record likewise where the scope
    // finds a query for it (line RG-XT item X7-6), else where it is the query's record. The model
    // reads `found` in those sequences' places as the section's writer does
    // (`blastn_section_hsps`): a sequence whose own record finds no Bioseq but whose Bioseq the
    // scope finds as the query is in the section. The formats 1 to 4 merge one section (their
    // views differ in the letters they show, and sort the hits alike), so the first query whose
    // section aborts is found once, for the first query-anchored format that asks.
    let own_found = rows.filter(|_| !found.is_empty());
    let aborting_query = |view: crate::report::pairwise::PairwiseView| -> Result<Option<usize>> {
        for (q_idx, record) in report.queries.iter().enumerate() {
            let is_query = |s_idx: u32| match (report.database_ordinals, own_found) {
                (Some(_), Some(rows)) => rows.found_at(q_idx, s_idx).is_some_and(|(_, own)| own),
                _ => report
                    .subjects
                    .records()
                    .get(s_idx as usize)
                    .is_some_and(|subject| {
                        crate::report::query_anchored::subject_is_query_record(
                            record,
                            subject,
                            own_found.and_then(|rows| rows.found_at(q_idx, s_idx)),
                        )
                    }),
            };
            let asked = match report.database_ordinals {
                None => crate::report::query_anchored::subject_section_asked(
                    record,
                    own_found.is_some(),
                    || {
                        reported_subjects(hit_lists, q_idx)
                            .into_iter()
                            .any(is_query)
                    },
                ),
                Some(_) => {
                    own_found.is_some()
                        && reported_subjects(hit_lists, q_idx)
                            .into_iter()
                            .any(is_query)
                }
            };
            if !asked {
                continue;
            }
            let rows = rows_of_query(q_idx)?;
            let aborts = crate::report::pairwise::section_aborts(
                view,
                sort,
                report.num_alignments,
                q_idx,
                (
                    &rows,
                    crate::report::hit_sort::GivenScores::NONE,
                    crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
                ),
                subject_titles,
                report.database_parsed,
                is_query,
                |group| {
                    crate::report::pairwise::blastn_section_hsps(
                        report.num_alignments,
                        group,
                        (report.database_parsed, found, None),
                        is_query,
                        |_| crate::report::query_anchored::SeqKey::Query,
                    )
                },
            )?;
            if aborts {
                return Ok(Some(q_idx));
            }
        }
        Ok(None)
    };
    let mut aborting: Option<Option<usize>> = None;
    let views = output_formats.iter().map(|format| match format {
        BlastnOutputFormat::Pairwise(view) => Some(*view),
        _ => None,
    });
    crate::report::query_bioseq::refuse_pairwise_formats(formats, views, |view| {
        // The description lines of outfmt 0 to 4 (line RG-KB item 12 review 1) and the display id
        // lookup of outfmt 0 too (`refuse_display_ids_of_queries`).
        if let (Some((ordinals, reader)), Some(oids)) = (database, &oids) {
            crate::algorithm::common::database::refuse_described_lines(
                hit_lists.len(),
                reported_ranks,
                |q_idx| described(view, q_idx),
                report.database_parsed,
                |rank| report.database_loads.load(rank as usize),
                |rank| oids.oid(ordinals[rank as usize]),
                false,
                report.app.name(),
            )?;
            let batches = pairwise_batches.get_or_insert_with(|| {
                crate::blastinput::query_batch::AnchoredBatchScopes::new(
                    report.queries,
                    if report.batch_spans.is_empty() {
                        vec![0..report.queries.len()]
                    } else {
                        report.batch_spans.to_vec()
                    },
                )
            });
            // The pairwise report and the query-anchored formats (whose description tables
            // are the pairwise report's) write the found query's record or title
            // (`found_records`), checked here as a shown title; a sequence whose record is a
            // holder's (`ReportedFinds::holds_other`, line DBID hr2dl D-6, as every program's)
            // stays refused.
            let finds = crate::report::pairwise::ReportedFinds::new(
                report.database_seen,
                Some(ordinals),
                report.database_parsed,
            );
            let unshown = |q_idx: usize, ranks: Vec<u32>| {
                crate::algorithm::common::database::pairwise_unshown_ranks(
                    ranks,
                    |rank| finds.holds_other(rank as usize),
                    |rank| found.record(q_idx, rank).map(Arc::as_ref),
                    (false, reader.taxdb_found()),
                    |rank| oids.oid(ordinals[rank as usize]),
                    report.app.name(),
                )
            };
            crate::algorithm::common::database::refuse_display_ids_in_run_scopes(
                0..hit_lists.len(),
                // The scope is asked of the subjects that the description lines may refuse
                // (line RG item X7-3 b-6b P4): those that the pairwise report and the
                // anchored formats write with a found query's record are shown, so a query
                // whose other subjects' display ids the scope does not find makes no
                // description table (`described`, which renders the query's rows; the report
                // renders them again where it writes them). The table's subjects are some of
                // these (its cut), so the refusals are the same; where a found record fails
                // its check as a shown title, every subject is asked, and the table's order
                // gives the refusal, as before.
                |q_idx| {
                    if found.is_empty() {
                        return reported_ranks(q_idx);
                    }
                    unshown(q_idx, reported_ranks(q_idx)).unwrap_or_else(|_| reported_ranks(q_idx))
                },
                |q_idx| {
                    let ranks = described(view, q_idx)?;
                    unshown(q_idx, ranks)
                },
                report.database_parsed,
                |rank| oids.oid(ordinals[rank as usize]),
                (report.query_scopes, &*batches),
                report.app.name(),
            )?;
        }
        if view != crate::report::pairwise::PairwiseView::Pairwise {
            let aborts = match aborting {
                Some(aborts) => aborts,
                None => *aborting.insert(aborting_query(view)?),
            };
            if let Some(q_idx) = aborts {
                return Err(crate::report::query_anchored::aborted_section(
                    report.queries[q_idx].seq_loc_believed(),
                    report.app.name(),
                ));
            }
        }
        // The description lines of the `-subject` records whose ids `-parse_deflines` read
        // (`report.database_parsed` of a call without `-db`;
        // `common::database::refuse_described_records`, review 2 of line RG-KB item 12, N2), as
        // the refusal of their titles (`db_subject::check_pairwise_records`).
        if report.database_reader.is_none() && !report.database_parsed.is_empty() {
            crate::algorithm::common::database::refuse_described_records(
                hit_lists.len(),
                reported_ranks,
                |q_idx| described(view, q_idx),
                report.database_parsed,
                false,
                report.app.name(),
            )?;
        }
        Ok(())
    })
}

/// The rows of the hits that the reports of query `q_idx` show: every query's where the call made
/// them (`pairwise_hits`), else that query's (`rows_of`).
fn query_rows<'h>(
    pairwise_hits: Option<&'h [PairwiseHit]>,
    rows_of: &dyn Fn(std::ops::Range<usize>) -> Result<Vec<PairwiseHit>>,
    q_idx: usize,
) -> Result<std::borrow::Cow<'h, [PairwiseHit]>> {
    Ok(match pairwise_hits {
        Some(hits) => std::borrow::Cow::Borrowed(hits),
        None => std::borrow::Cow::Owned(rows_of(q_idx..q_idx + 1)?),
    })
}

/// The call's finds `seen` with the `-subject` records in whose place NCBI's scope gives the record
/// whose title an earlier batch's report made (`titles`, the run's scopes before this call;
/// `made_titles::RunTitles::call_finds`, `FoundShown::note_made_titles`), as BLASTP's
/// `made_title_finds`: of each format of `output_formats` over its batches (`batches`, by format),
/// in a call whose first query is the run's searched query `first`. `None` where there is none.
/// With them the texts of NCBI's warnings of the titles that the reports make, those of the epilog's
/// too where the call writes it (`epilog`), by subject index. `run_titles`: the run's scope before
/// its first batch (`run::subject_scopes`).
#[cold]
#[inline(never)]
pub(super) fn made_title_finds<'b>(
    args: &crate::algorithm::blastn::args::BlastnArgs,
    (formats, output_formats): (
        &mut Vec<crate::api::local_blast::FormatOutput<'_>>,
        &[BlastnOutputFormat],
    ),
    (titles, run_titles, seen): (
        &mut crate::report::made_titles::RunTitles,
        Option<&crate::report::made_titles::MadeTitles>,
        &crate::report::query_bioseq::FoundShown,
    ),
    batches: impl Fn(usize) -> &'b crate::algorithm::common::database::BatchPrefetch,
    (queries, first): (&[FastaRecord], usize),
    (records, records_parsed): (
        &[FastaRecord],
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
    (hit_lists, placements): (
        &[Option<BlastnHitList>],
        &crate::blastinput::seq_range::Placements,
    ),
    epilog: bool,
) -> Result<(
    Option<crate::report::query_bioseq::FoundShown>,
    crate::report::made_titles::TitleTexts,
)> {
    use crate::report::made_titles::TitleTexts;
    let program = args.app().name();
    let mut finds = Vec::with_capacity(formats.len());
    for (index, (format, output_format)) in formats.iter().zip(output_formats).enumerate() {
        let reading = database::pairwise_reading(
            std::slice::from_ref(output_format),
            args.formatting.report_sort(),
            args.report_counts,
        );
        finds.push(titles.call_finds(
            (index, format.outfmt),
            || run_titles.cloned(),
            (
                batches(index).report_batches().map(|(batch, _)| batch),
                |at| crate::report::made_titles::ids_and_title(&queries[at]),
            ),
            |batch| {
                database::seq_align_lists(&hit_lists[batch])
                    .flat_map(|hsp_list| hsp_list.hsps.iter().map(|hsp| hsp.s_idx as usize))
            },
            |query| {
                Ok(database::pairwise_read_order(
                    std::slice::from_ref(&hit_lists[query]),
                    |_| placements.offset(query),
                    args.ungapped,
                    reading.expect("a pairwise report has its reading"),
                    |subject| {
                        records_parsed
                            .get(subject as usize)
                            .and_then(Option::as_deref)
                    },
                ))
            },
            (true, program),
        )?);
    }
    let warnings = titles.call_warnings(&mut finds, (epilog, hit_lists.len()), program);
    let name = |subject: usize| Some(subject as u32);
    if finds.iter().all(|format| format.finds.is_empty()) {
        return Ok((None, TitleTexts::of_first_live(warnings, formats, name)));
    }
    let reported = |queries: std::ops::Range<usize>, subject: usize| {
        let reports = |query: &usize| {
            database::seq_align_lists(&hit_lists[*query..*query + 1])
                .any(|list| list.hsps.iter().any(|hsp| hsp.s_idx as usize == subject))
        };
        let pair = |query: usize| (first + query, subject as u32);
        queries.filter(reports).map(pair).collect()
    };
    let record = |subject: usize| {
        let record = records.get(subject)?;
        Some(crate::report::query_bioseq::QueryRecordRef::of_subject(
            record,
        ))
    };
    let mut seen = seen.clone();
    seen.note_made_titles(finds, &mut formats[..], reported, record, false)?;
    Ok((
        Some(seen),
        TitleTexts::of_first_live(warnings, formats, name),
    ))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The records that the pairwise report (outfmt 0) writes in the places of the reported
/// sequences of a database search of the final hit lists `hit_lists` (`report::pairwise::FoundRecords`,
/// line RG item X7-3), by (the call's query, rank), ascending: the pairs of the first HSP of
/// each hit list, whose records `report::pairwise::ReportedFinds::records` makes, as for every
/// program. Empty where the scope finds and describes none. A subject set's records are numbered
/// by subject index (line RG-XT item X7-6).
pub(super) fn found_records(
    report: &BlastnReportInputs<'_>,
    hit_lists: &[Option<BlastnHitList>],
) -> Vec<crate::report::pairwise::FoundRecord> {
    crate::report::pairwise::ReportedFinds::new(
        report.database_seen,
        report.database_ordinals,
        report.database_parsed,
    )
    .records(
        hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| &hit_list.hsplist_array)
            .filter_map(|hsp_list| hsp_list.hsps.first())
            .map(|hsp| (hsp.q_idx, hsp.s_idx)),
        report.show_gis,
    )
}

fn reported_subjects(hit_lists: &[Option<BlastnHitList>], q_idx: usize) -> Vec<u32> {
    hit_lists[q_idx]
        .iter()
        .flat_map(|hit_list| &hit_list.hsplist_array)
        .filter_map(|list| list.hsps.first().map(|hsp| hsp.s_idx))
        .collect()
}

/// Adds the queries of the call to the run's SAM document (outfmt 17) and, in the call that ends the
/// run, writes it. The posts of the queries (`before_query`) come first, then the document is filled,
/// then `finish`. Its NCBI counterpart, the SAM branch of
/// `CBlastFormat::x_PrintStructuredReport`, is cited at the top of the body.
pub(super) fn write_sam(
    sam_target: &mut Option<SamTarget<'_>>,
    report: &BlastnReportInputs<'_>,
    hit_lists: &[Option<BlastnHitList>],
    query_lengths: &[usize],
    format_warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    writer: &mut crate::cli::NcbiOstream<'_>,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755
    // The queries' records are added to the run's document, which NCBI writes when its
    // formatter is destroyed (`SamDocument::finish`): after the last call, or in a call
    // that is the run's only one.
    let target = sam_target
        .as_mut()
        .expect("a SAM document is made for outfmt 17");
    if let Some(warnings) = format_warnings {
        for q_idx in 0..hit_lists.len() {
            warnings.before_query(q_idx, writer)?;
        }
    }
    let names = QueryNames {
        records: report.queries,
        searched_lengths: query_lengths,
        placements: &report.ranges.queries.placements,
    };
    let added = match (
        report.database_ordinals,
        report.database,
        report.database_reader,
    ) {
        (Some(ordinals), Some(_), Some(reader)) => {
            // A database's sequences are searched whole; the lengths come from its
            // index (no letters).
            let lengths = reader.sam_lengths(ordinals)?;
            let cache = database::SamLetterCache::default();
            let letters_of = |rank: usize, from: usize, to: usize| {
                reader.sam_letters(&cache, ordinals[rank], from, to)
            };
            sam::add_blastn_sam(
                target.document,
                report.ungapped,
                hit_lists,
                &names,
                report.queries_before,
                report.query_scopes,
                subject_names_of(report),
                (report.ranges.subjects.placements, &report.subject_kept),
                (
                    &sam::SubjectLengths {
                        searched: &|rank| lengths[rank],
                        whole: &|rank| lengths[rank],
                    },
                    // The query Bioseqs that the scopes find for the reported sequences (line
                    // RG item X7-2b).
                    SamFinds {
                        of: &|q_idx, rank| report.database_seen.of(q_idx, ordinals[rank]),
                    },
                ),
                &mut sam::BlastnSamLetters {
                    queries: report.query_records,
                    subjects: sam::SubjectSource::Database(&letters_of),
                },
            )
        }
        _ => {
            // The records as read with `-subject_loc` (never packed), else the
            // searched ones: the letters are asked for in record coordinates.
            let whole_records = match report.ranges.subjects.records {
                Some(records) => SubjectLetters::new(records, None),
                None => report.subjects,
            };
            // The `-subject` records that the scope finds as a query (line RG-XT item X7-6), by
            // subject index; an ordinary run asks nothing.
            let found_of = |q_idx: usize, s_idx: usize| {
                report.database_seen.of(q_idx, u32::try_from(s_idx).ok()?)
            };
            let found_none = |_: usize, _: usize| None;
            let found: &dyn Fn(usize, usize) -> Option<_> = if report.database_seen.any() {
                &found_of
            } else {
                &found_none
            };
            sam::add_blastn_sam(
                target.document,
                report.ungapped,
                hit_lists,
                &names,
                report.queries_before,
                report.query_scopes,
                SubjectNames::Records(report.subjects.records()),
                (report.ranges.subjects.placements, &report.subject_kept),
                (
                    &sam::SubjectLengths {
                        searched: &|s_idx| report.subjects.len(s_idx),
                        whole: &|s_idx| {
                            report
                                .ranges
                                .subjects
                                .placements
                                .length(s_idx, report.subjects.len(s_idx))
                        },
                    },
                    SamFinds { of: found },
                ),
                &mut sam::BlastnSamLetters {
                    queries: report.query_records,
                    subjects: sam::SubjectSource::Records(whole_records),
                },
            )
        }
    };
    if let Err(error) = added {
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:313-316
        // `~CSAM_Formatter()` flushes the records accumulated before an exception unwinds the
        // formatter: those of the earlier queries and the query's own records before the throw.
        target.document.finish(writer)?;
        return Err(error);
    }
    if target.finish {
        target.document.finish(writer)?;
    }
    Ok(())
}

/// What one structured document of the call (outfmt 5, 13 to 16) is: its kind and what the call's
/// other formats and the caller give it.
pub(super) struct XmlDocument<'a> {
    /// The XML2 / JSON kind of outfmt 13 to 16; `None` for outfmt 5 (BLAST XML).
    pub(super) kind: Option<crate::report::blast_xml2::Xml2Kind>,
    /// Every structured format of the call is an XML2 one: a `-subject` document holds back
    /// (`blast_xml::write_blastn_xml`).
    pub(super) only_xml2: bool,
    /// The caller's receiver of the side files of outfmt 13 and 14, if it gives one.
    pub(super) side_sink: Option<&'a crate::report::blast_xml2::SideFileSink>,
}

/// Outfmt 5 (BLAST XML) and 13 to 16 (the XML2 and JSON documents): the structured report of the
/// queries of the call (`blast_xml::write_blastn_xml`), the side files of outfmt 13 and 14 into the
/// caller's receiver where it gives one. `unsearched` marks the queries of the batches that were
/// not searched; `subject_title` is the database's title.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-710
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:745-749
/// The BLAST XML, XML2 and JSON branches of `CBlastFormat::x_PrintStructuredReport`.
pub(super) fn write_structured_xml(
    structured: XmlDocument<'_>,
    report: &BlastnReportInputs<'_>,
    hit_lists: &[Option<BlastnHitList>],
    query_lengths: &[usize],
    unsearched: &[bool],
    subject_title: &[u8],
    writer: &mut crate::cli::NcbiOstream<'_>,
    format_warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
) -> Result<()> {
    // The XML2 / JSON documents of outfmt 13 to 16 take the path of outfmt 5: the same
    // per-query records, written by another writer.
    let XmlDocument {
        kind: xml2_kind,
        only_xml2: xml_only_xml2,
        side_sink,
    } = structured;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1444
    // The CBlastOutput document of the queries (`blast_xml`).
    let is_database = report.database.is_some();
    let xml_stats = super::blastn_xml_stats(report, query_lengths)?;
    let xml_messages: Vec<Vec<String>> = report
        .queries
        .iter()
        .enumerate()
        .map(|(q_idx, query)| {
            let mut messages = Vec::new();
            if report.context_karlin[2 * q_idx + report.first_context].is_none() {
                messages.push(crate::report::query_warnings::invalid_query_message(
                    report.query_scopes.and_then(|scopes| scopes.repeat(q_idx)),
                    query.seq().is_empty(),
                ));
            }
            if !unsearched[q_idx]
                && report
                    .database_reader
                    .is_some_and(|database| database.filtered_empty())
            {
                messages.push(crate::report::query_warnings::EMPTY_DATABASE_MESSAGE.to_string());
            }
            messages
        })
        .collect();
    static VERSION: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    let version = VERSION.get_or_init(|| format!("BLASTN {}", crate::wording::REPORT_VERSION));
    let subject_records = report.subjects.records();
    let database_length = |rank: usize| report.subjects.len(rank);
    let record_length = |s_idx: usize| {
        report
            .ranges
            .subjects
            .placements
            .length(s_idx, report.subjects.len(s_idx))
    };
    // The taxids of the reported sequences and the taxonomy database's names, read for
    // the XML2 and JSON formats only.
    let (xml_taxids, xml_taxonomy, xml_parsed_taxonomy, xml_taxdb_notes): (
        Vec<i32>,
        Vec<crate::report::blast_xml::HitTaxonomy>,
        Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
        crate::algorithm::common::database::TaxdbNotes,
    ) = match (xml2_kind, report.database_ordinals, report.database_reader) {
        (Some(_), Some(ordinals), Some(database)) if is_database => database.read_taxids(
            ordinals,
            report.database_parsed,
            hit_lists,
            report.database_loads,
        )?,
        _ => (Vec::new(), Vec::new(), Vec::new(), Default::default()),
    };
    // The masked regions of the queries in record coordinates and the queries of the
    // batches that were not searched, which only XML2 shows (outfmt 5 shows neither).
    let (xml_masks, xml_searched): (Vec<Vec<crate::report::blast_xml::QueryMask>>, Vec<bool>) =
        if xml2_kind.is_some() {
            (
                (0..report.queries.len())
                    .map(|q_idx| {
                        shown_query_masks(
                            &report.query_masks[q_idx],
                            query_lengths[q_idx],
                            report.ranges.queries.placements.offset(q_idx),
                        )
                        .iter()
                        .map(|mask| crate::report::blast_xml::QueryMask {
                            from: mask.start as i32,
                            to: mask.end as i32 - 1,
                            frame: 0,
                        })
                        .collect()
                    })
                    .collect(),
                unsearched.iter().map(|&skipped| !skipped).collect(),
            )
        } else {
            (Vec::new(), Vec::new())
        };
    let xml_subjects = match (report.database_ordinals, report.database_reader) {
        (Some(ordinals), Some(reader)) if is_database => {
            crate::report::blast_xml::XmlSubjects::Database {
                ordinals,
                oids: reader.oid_map(),
                titles: crate::report::blast_xml::XmlTitles::Records(subject_records),
                // Only XML2 shows the taxid.
                taxids: &xml_taxids,
                taxonomy: &xml_taxonomy,
                length: &database_length,
                parsed: report.database_parsed,
                parsed_taxonomy: &xml_parsed_taxonomy,
                loads: report.database_loads,
                // outfmt 5 reads the run's scope's finds, XML2 and JSON one batch's
                // (`QueryScopeSpan::of`, `FoundFrom::in_scope`; decision KB-65-PERFMT).
                found: crate::report::blast_xml::FoundHits {
                    query_bioseqs: report.database_seen.in_scope(
                        crate::blastinput::query_batch::QueryScopeSpan::of(
                            false,
                            xml2_kind.is_none(),
                        ),
                    ),
                    protein: false,
                },
            }
        }
        _ => crate::report::blast_xml::XmlSubjects::Records {
            records: subject_records,
            length: &record_length,
            protein: false,
            // The `-subject` records that the scope finds as a query (line RG-XT item X7-6),
            // numbered by subject index; none in an ordinary run.
            found: crate::report::blast_xml::FoundHits {
                query_bioseqs: report.database_seen,
                protein: false,
            },
        },
    };
    // EXPERIMENT (LOSAT_X_RPTSTREAM): a batch's call takes up what the calls before it handed on
    // (`x_rpt_stream::XmlCarry`: an XML2 or JSON document's state, the sizes of the writer's
    // buffers, a subject set's names made so far, the run's values made once: `XmlRunValues`)
    // and hands it on when it returns (an error ends the run). The off path's one call starts
    // from nothing.
    let mut carried = report
        .xml_carry
        .map(|carry| std::mem::take(&mut *carry.lock().expect("the carry")))
        .unwrap_or_default();
    let filter: &[u8] = carried.run.filter.get_or_insert_with(|| {
        let repeat_filter = report
            .repeat_filter
            .map(crate::utils::os_bytes::os_str_bytes);
        crate::report::blast_xml::filter::filter_string(
            report.dust,
            None,
            repeat_filter.as_deref(),
            report.window_masker,
            report.soft_masking,
        )
    });
    let xml = crate::algorithm::blastn::blast_xml::BlastnXml {
        run: crate::report::blast_xml::XmlRun {
            program: "blastn",
            app: report.app.ncbi_name(),
            version,
            reference: if report.megablast {
                crate::report::blast_xml::REFERENCE_MEGABLAST
            } else {
                crate::report::blast_xml::REFERENCE_GAPPED_BLAST
            },
            db_name: if is_database { subject_title } else { b"" },
            matrix: None,
            expect: report.expect,
            gap_open: report.gap_open,
            gap_extend: report.gap_extend,
            reward_penalty: Some((report.reward, report.penalty)),
            filter,
            pattern: None,
            db_num: report.database.map_or(0, |database| database.num_sequences),
            db_len: report.database.map_or(0, |database| database.total_letters),
            db_len_overflow: report
                .database
                .is_some_and(|database| database.total_letters_overflow),
            db_lines: report
                .database
                .map_or(&[], |database| database.reopen_cerr.as_slice()),
            positives: None,
        },
        queries: report.queries,
        query_records: report.query_records,
        searched_lengths: query_lengths,
        stats: xml_stats,
        messages: xml_messages,
        masks: xml_masks,
        searched: xml_searched,
        subjects: xml_subjects,
        taxdb_notes: xml_taxdb_notes,
        letters: report.subjects,
        ungapped: report.ungapped,
        epilog: report.epilog,
        stops: report.stops,
        only_xml2: xml_only_xml2,
        query_scopes: report.query_scopes,
        app: report.app,
    };
    let mut names = crate::report::blast_xml::SubjectNameCache::resume(
        &xml.subjects,
        std::mem::take(&mut carried.names),
    );
    match xml2_kind {
        None => {
            let mut document = crate::report::blast_xml::BlastXmlWriter::new(report.queries_before);
            document.allocate(carried.sizes);
            crate::algorithm::blastn::blast_xml::write_blastn_xml(
                &xml,
                &mut document,
                &mut names,
                hit_lists,
                writer,
                format_warnings,
            )?;
            carried.sizes = document.buffer_sizes();
        }
        Some(kind) => {
            // The gap costs are written for a gapped search (NCBI reads them from
            // the options when `GetGappedMode()`); `cbs` and the genetic codes
            // are not those of a nucleotide search (blastxml2_format.cpp:531-546).
            let params = crate::report::blast_xml2::Xml2Run {
                target: if is_database {
                    crate::report::blast_xml2::Xml2Target::Database
                } else {
                    crate::report::blast_xml2::Xml2Target::Subjects(subject_records.len())
                },
                subject_names: if is_database {
                    None
                } else {
                    carried
                        .run
                        .subject_names
                        .get_or_insert_with(|| {
                            crate::report::blast_xml2::subject_names(
                                subject_records.iter().map(FastaRecord::believed),
                            )
                        })
                        .clone()
                },
                gapped: !report.ungapped,
                cbs: 0,
                query_gencode: None,
                db_gencode: None,
                program_type: None,
                query_dropped: false,
            };
            let mut document =
                crate::report::blast_xml2::Xml2Writer::for_run(kind, params, report.out, side_sink);
            document.allocate(carried.sizes);
            document
                .document_mut()
                .resume(std::mem::take(&mut carried.document));
            crate::algorithm::blastn::blast_xml::write_blastn_xml(
                &xml,
                &mut document,
                &mut names,
                hit_lists,
                writer,
                format_warnings,
            )?;
            carried.sizes = document.buffer_sizes();
            carried.document = document.document_mut().take_carry();
        }
    }
    if let Some(carry) = report.xml_carry {
        carried.names = names.into_made();
        *carry.lock().expect("the carry") = carried;
    }
    Ok(())
}

/// The values of a run's structured document (outfmt 5, 13 to 16) that depend on the run's options
/// and subject set alone, which every report call of the run would make again
/// (`write_structured_xml`): the filter string and a subject set's XML2 / JSON `subjects` strings
/// (`blast_xml2::subject_names`). The run's first call that needs each makes it, and the calls
/// hand them on (`x_rpt_stream::XmlCarry`).
///
/// No NCBI counterpart: LOSAT's own values of its report calls; no value or byte changes.
#[derive(Default)]
pub(super) struct XmlRunValues {
    filter: Option<Vec<u8>>,
    subject_names: Option<Option<std::sync::Arc<[String]>>>,
}

/// The names of the reported subjects as the Seq-align, archive and SAM writers take them: a
/// database's ordinals with its OID map, definition and parsed ids, else the subject records.
///
/// No NCBI counterpart: NCBI reads the subjects' names from the Seq-align ids and the database alone;
/// this is where the Seq-align, archive and SAM database writers pick which of LOSAT's two
/// sources a call has (the SAM writer's subject-set arm names the records directly).
pub(super) fn subject_names_of<'a>(report: &'a BlastnReportInputs<'_>) -> SubjectNames<'a> {
    match (
        report.database_ordinals,
        report.database,
        report.database_reader,
    ) {
        (Some(ordinals), Some(database), Some(reader)) => SubjectNames::Database {
            ordinals,
            oids: reader.oid_map(),
            title: &database.definition,
            parsed: report.database_parsed,
        },
        _ => SubjectNames::Records(report.subjects.records()),
    }
}
