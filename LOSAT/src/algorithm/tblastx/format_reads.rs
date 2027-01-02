//! What each format of a call reads for its report, as the run alone of that format does.

use std::sync::Arc;

use anyhow::Result;

use crate::algorithm::common::database::{self as shared, CopyReads};
use crate::algorithm::common::format_runs::{AloneReads, HitTaxa, OwnRuns, RowReads};
use crate::algorithm::tblastx::args::TblastxArgs;
use crate::algorithm::tblastx::blast_engine::TblastxHsp;
use crate::algorithm::tblastx::database::{
    self, DatabaseTitles, ReportedStores, ReportedSubjects, TblastxDatabase, XmlTaxa,
};
use crate::algorithm::tblastx::report::{self, TblastxOutputFormat};
use crate::api::local_blast::FormatOutput;
use crate::blastinput::app::ReportFormat;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{xml_report_cut, QueryScopesFrom};
use crate::report::diag_log::Posts;
use crate::report::pairwise::{PairwiseReading, PairwiseView};
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::{SubjectFetch, TabularKind, TabularNames, TabularTaxonomy};
use crate::utils::genetic_code::GeneticCode;

/// What the report of one format shows of the taxonomy database.
#[derive(Default)]
pub(crate) struct FormatNames {
    /// `-db`, XML2 and JSON: the taxid of each reported sequence by rank and what the taxonomy
    /// database says about it (empty for the other formats; of several such formats, one read of
    /// them where `HitTaxa` shares it).
    pub(crate) xml_taxa: Arc<XmlTaxa>,
    /// A custom tabular report: the names that its rows look up (`TblastxDatabase::tabular_names`;
    /// of a `-subject` search's organism report, in the run's database); `None`: every lookup fails
    /// (no name field, no `taxdb.bti`, `-subject`).
    pub(crate) tabular: Option<TabularNames>,
}

/// The [`FormatNames`] of each of the call's formats `formats`, in order, looked up before any
/// byte of a report: the reported sequences of a `-db` search (`None`: `-subject`), its hits
/// `hits` by rank, and the sequences' taxonomy (`TblastxDatabase::tabular_taxonomy`). A format
/// with a run of its own (`runs`) looks them up in that run's state, after its batches' reads. A
/// refusal of the lookups is its format's (`FormatRefusal::check`).
pub(super) fn names_of_formats(
    args: &TblastxArgs,
    database: Option<(&TblastxDatabase, &ReportedSubjects)>,
    (formats, runs): (&mut [FormatOutput<'_>], &OwnRuns),
    hits: &[TblastxHsp],
    taxonomy: &[TabularTaxonomy],
) -> Result<Vec<FormatNames>> {
    let mut hit_taxa = HitTaxa::default();
    (formats.iter_mut().enumerate())
        .map(|(index, format)| {
            if format.refusal.refused() {
                return Ok(FormatNames::default());
            }
            let output = report::output_format(format.outfmt);
            let looks_up = matches!(
                output,
                TblastxOutputFormat::Xml2(_) | TblastxOutputFormat::CustomTabular(_)
            );
            let own = runs.own_run(index).filter(|_| looks_up);
            let names = in_own_run(database.map(|(database, _)| database), own, || {
                names_of(args, database, output, (hits, taxonomy), &mut hit_taxa)
            });
            names.or_else(|error| {
                format.refusal.check(Err(error))?;
                Ok(FormatNames::default())
            })
        })
        .collect()
}

/// The [`FormatNames`] of the format `output`; `hit_taxa`: what the XML2 and JSON formats before it
/// read.
fn names_of(
    args: &TblastxArgs,
    database: Option<(&TblastxDatabase, &ReportedSubjects)>,
    output: TblastxOutputFormat,
    (hits, taxonomy): (&[TblastxHsp], &[TabularTaxonomy]),
    hit_taxa: &mut HitTaxa<XmlTaxa>,
) -> Result<FormatNames> {
    let mut names = FormatNames::default();
    match (output, database) {
        (TblastxOutputFormat::Xml2(_), Some((database, reported))) => {
            names.xml_taxa = hit_taxa.read(database.taxdb_run(), || {
                database.read_taxids(reported, hits)
            })?;
        }
        (TblastxOutputFormat::CustomTabular(spec), Some((database, _))) => {
            names.tabular = database.tabular_names(spec, taxonomy)?;
        }
        (TblastxOutputFormat::CustomTabular(_), None) => {
            names.tabular = (args.subject_taxdb.as_ref())
                .map(|taxdb| taxdb.report_names(Some(args.app().ncbi_name())));
        }
        _ => {}
    }
    Ok(names)
}

/// `reads` in the state of the run of its own `own` of a format over `database`
/// (`TaxdbRun::as_own_run`); without one of the two in the call's.
fn in_own_run<T>(
    database: Option<&TblastxDatabase>,
    own: Option<usize>,
    reads: impl FnOnce() -> T,
) -> T {
    match (database, own) {
        (Some(database), Some(own)) => {
            let (db, run) = database.taxdb_run();
            run.as_own_run(db, own, reads)
        }
        _ => reads(),
    }
}

/// `write`, the writing of the report of the format `output`, in the state of its own run `own`
/// where it looks names up as it writes: the organism report (outfmt 18).
pub(super) fn write_in_own_run<T>(
    database: Option<&TblastxDatabase>,
    (output, own): (TblastxOutputFormat, Option<usize>),
    write: impl FnOnce() -> T,
) -> T {
    let looks_up = (output.tabular_spec()).is_some_and(|spec| spec.kind == TabularKind::TaxReport);
    in_own_run(database, own.filter(|_| looks_up), write)
}

/// How one format's report reads the subjects, each once where its prefetch is off.
struct FormatReads {
    /// Whether its batches' prefetch writes the taxonomy database's messages
    /// (`TblastxOutputFormat::prefetches_subjects`: outfmt 0, 5, 6 or 7, or with
    /// `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 or 12).
    prefetches: bool,
    alone: AloneReads,
    rows: RowReads,
    /// Whether its writer places the texts of a query's reads where it reads each subject
    /// (`ReportFormat::places_subject_reads`).
    places: bool,
    /// A pairwise report (outfmt 0 to 4) reads the subjects that it shows in its writer's order.
    pairwise: Option<PairwiseReading>,
    /// Whether the reports write the same where every load of a subject with a positive taxid
    /// throws (`db_subject::unchanged_by_load_throws`).
    unchanged_by_load_throws: bool,
}

/// What decides whether two formats read alike, of the format `format` (`None`: a call without
/// formats, as outfmt 0).
fn reads_of(format: Option<&FormatOutput<'_>>) -> (AloneReads, RowReads) {
    let report = format.and_then(FormatOutput::report_format);
    let output = format.map(|format| report::output_format(format.outfmt));
    let table = output.and_then(TblastxOutputFormat::tabular_spec);
    let alone = AloneReads {
        batches: database::prefetch_format(format.map(std::slice::from_ref).unwrap_or_default()),
        copies: CopyReads::of_format(report, table, false),
    };
    // NCBI's formatters fetch the Bioseqs one by one where `PRE_FETCH_SEQS_LIMIT` turns a batch's
    // prefetch off: a custom tabular report's only for fields that read them.
    let fetch = table.map_or(SubjectFetch::Every, |spec| {
        spec.subject_fetch(crate::blastinput::app::Program::Tblastx)
    });
    // A custom tabular report with a plural name looks every taxid of its rows up, taxid 0 too, and
    // one with a singular name and the XML2 and JSON `Hit`s each taxid that is not 0, a negative one
    // too, which the prefetch does not: the rows of a batch with hits may open the taxonomy database before a later batch's prefetch
    // (`RowReads::lookups`).
    (alone, RowReads::of(report, table, fetch))
}

/// The runs alone of the formats of `formats` that read the subjects otherwise than the first.
pub(super) fn own_runs(formats: &[FormatOutput<'_>]) -> OwnRuns {
    OwnRuns::new(formats.iter().map(|format| reads_of(Some(format))))
}

impl FormatReads {
    /// Of the first of `formats`, with what its reports share with those of the others.
    fn of_first(formats: &[FormatOutput<'_>], args: &TblastxArgs, limit: Option<i32>) -> Self {
        let first = formats.first();
        let report = first.and_then(FormatOutput::report_format);
        let (alone, rows) = reads_of(first);
        let pairwise = report.and_then(PairwiseView::of).and_then(|_| {
            database::pairwise_reading(formats, args.formatting.report_sort(), args.report_counts)
        });
        FormatReads {
            prefetches: first.is_some_and(|format| {
                report::output_format(format.outfmt).prefetches_subjects(limit)
            }),
            alone,
            rows,
            places: report.is_some_and(ReportFormat::places_subject_reads),
            pairwise,
            unchanged_by_load_throws: crate::report::db_subject::unchanged_by_load_throws_outfmts(
                formats.iter().map(|format| format.outfmt),
                crate::blastinput::app::Program::Tblastx,
                crate::report::archive::options::RequestKind::Tblastx,
            ),
        }
    }
}

/// How the formats of a call read the subjects of its batches: the first format, whose texts are
/// the call's, and the later ones in a run of their own.
pub(super) struct FormatsReads {
    first: FormatReads,
    runs: OwnRuns,
    /// By format, those with a run of their own (empty where none has one).
    own: Vec<Option<FormatReads>>,
}

/// A query batch of a `-db` search after its search, as the formats' reads see it.
#[derive(Clone, Copy)]
pub(super) struct BatchReads<'a> {
    pub(super) database: &'a TblastxDatabase,
    pub(super) titles: &'a DatabaseTitles,
    /// The stores of the reported sequences, where a report reads letters.
    pub(super) stores: &'a ReportedStores,
    /// The batch's hits, in report order, its queries numbered from 0.
    pub(super) ordered: &'a [TblastxHsp],
    /// The number of its first query in the run, and its queries.
    pub(super) start: usize,
    pub(super) queries: &'a [FastaRecord],
    /// How the run's batches show each query's result (`-parse_deflines`), from `start`.
    pub(super) query_scopes: Option<QueryScopesFrom<'a>>,
    /// The genetic codes of the queries and the database.
    pub(super) codes: (&'a GeneticCode, &'a GeneticCode),
}

/// The texts of a format's reads of a batch.
#[derive(Default)]
pub(super) struct BatchTexts {
    /// Those of the batch's prefetch, before its first query's report.
    pub(super) prefetch: Posts,
    /// Where the prefetch is off, by query, those of the query's reads, after the query's own
    /// warnings: where the writer does not place them, and where it does.
    pub(super) fetched: Vec<Vec<u8>>,
    pub(super) placed: Vec<QueryReads>,
}

impl FormatsReads {
    pub(super) fn of(formats: &[FormatOutput<'_>], args: &TblastxArgs, limit: Option<i32>) -> Self {
        let runs = own_runs(formats);
        let own = match runs.is_empty() {
            true => Vec::new(),
            false => (formats.iter().enumerate())
                .map(|(index, format)| {
                    runs.own_run(index)?;
                    let alone = FormatReads::of_first(std::slice::from_ref(format), args, limit);
                    // Every own run's reads are placed by subject, in the order of its reads.
                    Some(FormatReads {
                        places: true,
                        ..alone
                    })
                })
                .collect(),
        };
        FormatsReads {
            first: FormatReads::of_first(formats, args, limit),
            runs,
            own,
        }
    }

    /// The texts of the first format's reads of the batch. Those of an outfmt 5 report that NCBI's
    /// XML stream cuts before its hits are its writer's to leave out (`ReadCursor::cut`).
    pub(super) fn first_texts(&self, batch: &BatchReads<'_>) -> Result<BatchTexts> {
        batch.texts(&self.first, shared::XmlCuts::of(false, &|_| false))
    }

    /// The texts of the reads of the batch that each run alone makes, to `warnings`, the posts of
    /// its queries (`OwnRuns::read_batch`). `utf8`: the first read of the batch's search
    /// that met a UTF8String header.
    pub(super) fn own_texts(
        &self,
        batch: &BatchReads<'_>,
        utf8: Option<&shared::Utf8Read>,
        formats: &mut [FormatOutput<'_>],
        warnings: &mut [Posts],
    ) -> Result<()> {
        let span = batch.start..batch.start + batch.queries.len();
        let run = batch.database.taxdb_run();
        let cut = |query: usize| {
            let (scopes, query) = (batch.query_scopes, query - batch.start);
            xml_report_cut(scopes, query, (batch.queries, None), false, None)
        };
        self.runs
            .read_batch(run, &span, &cut, formats, warnings, |format, cuts| {
                let reads = self.own[format].as_ref().expect("a run of its own");
                // The search's reads come before the batch's loads, in every format's run.
                shared::Utf8Read::reach(utf8, &span, &batch.database.db);
                let texts = batch.texts(reads, cuts)?;
                let mut posts = vec![Posts::new(); span.len()];
                posts[0].append(&texts.prefetch);
                for (query, reads) in posts.iter_mut().zip(texts.placed) {
                    let mut loads = Posts::new();
                    loads.loads(reads);
                    query.reads_after_results(&loads);
                }
                Ok(posts)
            })
    }
}

impl<'a> BatchReads<'a> {
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-205
    /// The texts of the reads `reads` of the batch. Before the reports of a batch NCBI fetches
    /// every subject that the batch reports, and with `taxdb.bti` on the search path the taxonomy
    /// database writes its messages there (the texts of opening it at the run's first lookup, a
    /// volume's lookup of a taxid once per run). Without `taxdb.bti` no lookup is made. A report
    /// that `cuts` (by query of the run) cuts reads nothing one by one.
    fn texts(&self, reads: &FormatReads, cuts: shared::XmlCuts<'_>) -> Result<BatchTexts> {
        let BatchReads {
            database,
            titles,
            ordered,
            start,
            ..
        } = *self;
        let mut texts = BatchTexts::default();
        let taxdb_found = database.taxdb_found();
        if !reads.prefetches || !(taxdb_found || database.parsed_seqids()) {
            return Ok(texts);
        }
        let (format, copies, lookups) =
            (reads.alone.batches, reads.alone.copies, reads.rows.lookups);
        let seq_aligns = database::seq_aligns_of(ordered);
        // Where `PRE_FETCH_SEQS_LIMIT` turns the batch's prefetch off (`shared::prefetch_off`),
        // each query's report fetches the subjects it shows, where its rows read their Bioseqs
        // (`RowReads::fetch`; for `nident` alone the rows of HSPs with the engine's identities,
        // counted from the batch's stores, which a report with `nident` reads). NCBI looks the
        // taxonomy up only where it fetches a subject: in such a report, or in the prefetch of a
        // batch with Seq-aligns (one without them loads no id,
        // `BlastFormatter_PreFetchSequenceData`). Numbered by the batch's first query in the run.
        let read = database::batches_prefetch(format, ordered, self.queries.len(), &[])
            .report_read(0, start);
        // The subjects that the format's hits read, each hit once.
        let loaded_of = |hits: &[TblastxHsp]| {
            database::prefetched_ordinals(hits, titles, reads.pairwise, copies)
        };
        if !shared::prefetch_off(format, seq_aligns) && !ordered.is_empty() {
            let queries = shared::PrefetchQueries::without_queries(start, read.batch)
                .where_reports_unchanged_by_load_throws(reads.unchanged_by_load_throws);
            let loaded = loaded_of(ordered);
            texts.prefetch =
                database::batch_prefetch(database, ordered, loaded.as_ref(), titles, &queries)?;
            // The rows of a batch whose reports load one by one open it with each query's reads
            // (below).
            if !read.one_by_one {
                let hits = database::loaded_hits(ordered, loaded.as_ref());
                database::open_for_rows(database, lookups, hits, titles)?;
            }
        }
        // Without `taxdb.bti` the reports' fetches look nothing up, but a lookup that reads a
        // UTF8String header posts a warning (`load_read_texts`).
        if read.one_by_one && (taxdb_found || database.db.scope_utf8_seen()) {
            debug_assert!(ordered.is_sorted_by_key(|hsp| hsp.hit.q_idx));
            for (query, record) in self.queries.iter().enumerate() {
                let hits = match cuts.cut(start + query) {
                    true => &[][..],
                    false => database::query_hits(ordered, query..query + 1),
                };
                let shown = self.shown(hits, record, reads.rows.fetch);
                let (mut fetched, mut placed) = (Vec::new(), QueryReads::new());
                if !shown.is_empty() && reads.places {
                    let ordinals =
                        database::read_ordinals(&shown, hits, titles, reads.pairwise, copies);
                    placed = database::subject_read_texts(database, ordinals, titles, lookups)?;
                } else if !shown.is_empty() {
                    fetched = database::prefetch_messages(database, shown, titles)?;
                }
                texts.fetched.push(fetched);
                texts.placed.push(placed);
                let loaded = loaded_of(hits);
                let hits = database::loaded_hits(hits, loaded.as_ref());
                database::open_for_rows(database, lookups, hits, titles)?;
            }
        }
        Ok(texts)
    }

    /// The HSPs of the hits `hits` of the query `query` whose rows read their subject (`fetch`), in
    /// report order (a subject's HSPs follow each other): of `nident` alone the first of each
    /// subject, as the engine's identities are counted only until one of its rows reads it.
    fn shown(
        &self,
        hits: &'a [TblastxHsp],
        query: &FastaRecord,
        fetch: SubjectFetch,
    ) -> Vec<&'a TblastxHsp> {
        let (query_code, db_code) = self.codes;
        match fetch {
            SubjectFetch::Every => hits.iter().collect(),
            SubjectFetch::Never => Vec::new(),
            SubjectFetch::WithIdentities => {
                let mut read = std::collections::HashSet::new();
                (hits.iter())
                    .filter(|hsp| {
                        !read.contains(&hsp.hit.s_idx)
                            && database::hit_identities(
                                self.stores,
                                hsp,
                                query.seq(),
                                query_code,
                                db_code,
                            ) > 0
                            && read.insert(hsp.hit.s_idx)
                    })
                    .collect()
            }
        }
    }
}
