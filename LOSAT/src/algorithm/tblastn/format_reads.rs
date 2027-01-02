//! What each later format of a call reads for its report, as the run alone of that format does
//! (`common::format_runs`): the reads of the query batches and the names of the taxonomy database.

use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::args::ResolvedTblastnArgs;
use super::database::{self, CallReads, ReportedSubjects, RunPrefetch, TblastnDatabase, XmlTaxa};
use super::stage_d_results::KappaResultHitList;
use super::tblastn_app::{pairwise_reading, FirstReads};
use crate::algorithm::common::database as shared;
use crate::algorithm::common::format_runs::{AloneReads, HitTaxa, OwnRuns, RowReads};
use crate::api::local_blast::FormatOutput;
use crate::blastinput::app::{Program, ReportFormat};
use crate::report::diag_log::Posts;
use crate::report::tabular::{SubjectFetch, TabularKind, TabularNames, TabularTaxonomy};

/// What decides whether two formats read the subjects alike, of the format `format`.
fn reads_of(format: &FormatOutput<'_>) -> (AloneReads, RowReads) {
    let table = super::tabular::tabular_spec(format.outfmt);
    let fetch = (table.as_ref()).map_or(SubjectFetch::Every, |spec| {
        spec.subject_fetch(Program::Tblastn)
    });
    let rows = RowReads::of(format.report_format(), table.as_ref(), fetch);
    (
        AloneReads::of_each_copy(database::format_prefetch(format)),
        rows,
    )
}

/// The runs alone of the formats of `formats` that read the subjects otherwise than the first.
pub(super) fn own_runs(formats: &[FormatOutput<'_>]) -> OwnRuns {
    OwnRuns::new(formats.iter().map(reads_of))
}

/// The query batches of a `-db` search after their search, as the later formats' runs read them.
pub(super) struct CallBatches<'a> {
    pub(super) database: &'a TblastnDatabase,
    pub(super) reported: &'a ReportedSubjects,
    pub(super) resolved: &'a ResolvedTblastnArgs,
    pub(super) reads: &'a CallReads<'a>,
    /// The final hit lists of the queries, their subjects named by rank.
    pub(super) hitlists: &'a [KappaResultHitList],
    /// The queries of each batch that is reported.
    pub(super) spans: &'a [Range<usize>],
    /// Whether the hit lists have NULLB rows (a PSSM search, `nullb_report`).
    pub(super) nullb: bool,
    /// The queries of the scope of a batch at its prefetch (`database::prefetch_queries`).
    pub(super) scope: &'a dyn Fn(&Range<usize>) -> crate::seqid::relation::QueryIndex,
    /// Whether NCBI's XML stream cuts the outfmt 5 report of a query before its hits.
    pub(super) xml_cut: &'a dyn Fn(usize) -> bool,
}

/// How one later format reads the subjects in its run alone.
struct OwnReads {
    prefetch: RunPrefetch,
    /// Which of the batches it reads one by one.
    batches: shared::BatchPrefetch,
    rows: RowReads,
    first: FirstReads,
    /// Whether its reports write the same where every load of a subject with a positive taxid
    /// throws (`db_subject::unchanged_by_load_throws`).
    unchanged_by_load_throws: bool,
}

impl CallBatches<'_> {
    /// The texts of the reads that each run alone of `runs` makes (`OwnRuns::read_batch`),
    /// by query, without the queries that have none. Made after the first format's reads of every
    /// batch.
    pub(super) fn own_posts(
        &self,
        runs: OwnRuns,
        formats: &mut [FormatOutput<'_>],
    ) -> Result<Vec<(usize, Posts)>> {
        if runs.is_empty() {
            return Ok(Vec::new());
        }
        // The warning of a prefetch that fails at a hit needs no text of the taxonomy database.
        let fails = self.spans.iter().any(|span| self.prefetch_fails(span));
        let runs = runs.followed_where(fails);
        let own: Vec<Option<OwnReads>> = (formats.iter().enumerate())
            .map(|(index, format)| runs.own_run(index).map(|_| self.reads_of(format)))
            .collect();
        let mut posts = vec![Posts::new(); self.hitlists.len()];
        for span in self.spans {
            // No batch after the run's end is prefetched, nor read one by one.
            if !self.reported.loads.reaches(span.start) {
                break;
            }
            let run = self.database.taxdb_run();
            let warnings = &mut posts[span.clone()];
            runs.read_batch(
                run,
                span,
                self.xml_cut,
                formats,
                warnings,
                |format, cuts| {
                    self.posts(span, own[format].as_ref().expect("a run of its own"), cuts)
                },
            )?;
            self.database.reset_scope();
        }
        Ok((posts.into_iter().enumerate())
            .filter(|(_, posts)| !posts.is_empty())
            .collect())
    }

    /// Whether the prefetch of the batch `span` fails at a hit (`reported_subjects`'s rule).
    fn prefetch_fails(&self, span: &Range<usize>) -> bool {
        let hitlists = &self.hitlists[span.clone()];
        (self.nullb && super::nullb_report::hitlists_have_empty_subject_row_db(hitlists))
            || shared::BatchPrefetch::prefetch_fails_among(
                (hitlists.iter())
                    .flat_map(KappaResultHitList::lists)
                    .map(|list| self.reported.parsed_subject(list.oid as usize)),
            )
    }

    /// How the run alone of `format` reads.
    fn reads_of(&self, format: &FormatOutput<'_>) -> OwnReads {
        let alone = std::slice::from_ref(format);
        let prefetch = RunPrefetch::of(alone);
        let gapped = self.resolved.gapped;
        let (_, rows) = reads_of(format);
        OwnReads {
            prefetch,
            batches: shared::BatchPrefetch::at(
                prefetch.limit,
                prefetch.format,
                self.hitlists.len(),
                0,
                self.spans,
                (
                    |span: Range<usize>| database::seq_aligns_of(&self.hitlists[span], gapped),
                    |span: Range<usize>| self.prefetch_fails(&span),
                ),
            ),
            rows,
            first: FirstReads::of(
                alone,
                (&[], self.resolved.html.is_some()),
                pairwise_reading(self.resolved, alone),
                self.database.taxdb_found(),
            ),
            unchanged_by_load_throws: crate::report::db_subject::unchanged_by_load_throws_outfmts(
                std::iter::once(format.outfmt),
                Program::Tblastn,
                crate::report::archive::options::RequestKind::Tblastn,
            ),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:298-302
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-788
    /// The posts of the queries of the batch `span` that the run `own` makes with its reads: those
    /// of the batch's prefetch at its first query, then, where that is off, those of each query's
    /// reads one by one, but for a report that `cuts` cuts. The texts of opening the taxonomy
    /// database that a row's own lookup makes are kept for its report (`names_of_formats`).
    fn posts(
        &self,
        span: &Range<usize>,
        own: &OwnReads,
        cuts: shared::XmlCuts<'_>,
    ) -> Result<Vec<Posts>> {
        let (database, reported) = (self.database, self.reported);
        // The search's reads come before the batch's loads, in every format's run.
        self.reads.reach(span);
        let mut posts = vec![Posts::new(); span.len()];
        let taxdb_found = database.taxdb_found();
        let loads = taxdb_found || database.parsed_seqids();
        if !own.prefetch.prefetches_subjects() || !(loads || self.nullb) {
            return Ok(posts);
        }
        let hitlists = &self.hitlists[span.clone()];
        let seq_aligns = database::seq_aligns_of(hitlists, self.resolved.gapped);
        let one_by_one = own.batches.loads_one_by_one(span.start);
        let (fetch, lookups) = (own.rows.fetch, own.first.row_lookups);
        if !own.prefetch.off(seq_aligns) && seq_aligns > 0 {
            if self.nullb && super::nullb_report::hitlists_have_empty_subject_row_db(hitlists) {
                posts[0] = Posts::of_lines(shared::prefetch_warning("tblastn"));
            } else if loads {
                let scope = || (self.scope)(span);
                let queries = database::prefetch_queries(Some(reported), span.start, &scope)
                    .where_reports_unchanged_by_load_throws(own.unchanged_by_load_throws);
                let before = own.prefetch.loaded_before(
                    (&self.hitlists[..span.start], self.spans),
                    fetch,
                    cuts,
                );
                posts[0] = database.batch_prefetch(reported, before, hitlists, &queries)?;
                if !one_by_one {
                    database.open_for_rows(reported, hitlists, lookups, false)?;
                }
            }
        }
        // No fetch writes without `taxdb.bti` or such a lookup.
        if !one_by_one || !(taxdb_found || database.scope_utf8_seen()) {
            return Ok(posts);
        }
        let ends_on_throw = own.first.ends_on_throw;
        let joins_copies = (own.first.report).is_some_and(ReportFormat::joins_adjacent_copies);
        for ((query, hitlist), posts) in span.clone().zip(hitlists).zip(&mut posts) {
            if !reported.loads.reaches(query) {
                break;
            }
            if cuts.cut(query) {
                continue;
            }
            let shown = std::slice::from_ref(hitlist);
            if (hitlist.lists().iter()).any(|list| database::reads_subject(list, fetch)) {
                // Placed by subject, in the order of the reads.
                let mut reads = Posts::new();
                reads.loads(database.subject_read_texts(
                    reported,
                    shown,
                    fetch,
                    lookups,
                    own.first.pairwise,
                    (joins_copies, ends_on_throw),
                )?);
                posts.reads_after_results(&reads);
            }
            database.open_for_rows(reported, shown, lookups, ends_on_throw)?;
        }
        Ok(posts)
    }
}

/// What the report of one format shows of the taxonomy database.
#[derive(Default)]
pub(super) struct FormatNames<'d> {
    /// `-db`, XML2 and JSON: the taxid of each reported sequence by rank and what the taxonomy
    /// database says about it (empty for the other formats; of several such formats, one read of
    /// them where `HitTaxa` shares it).
    pub(super) xml_taxa: Arc<XmlTaxa>,
    /// A custom tabular report: the names that its rows look up (`TblastnDatabase::tabular_names`;
    /// of a `-subject` search's organism report, in the run's database); `None`: every lookup fails
    /// (no name field, no `taxdb.bti`, `-subject`).
    pub(super) tabular: Option<TabularNames>,
    /// The organism report (outfmt 18), which looks names up as it writes, of a format with a run
    /// of its own: that run over the database.
    own_run: Option<(&'d TblastnDatabase, usize)>,
}

impl FormatNames<'_> {
    /// `write`, the writing of the format's report, in the state of the run that it looks names up
    /// in.
    pub(super) fn write_in_own_run<T>(&self, write: impl FnOnce() -> T) -> T {
        in_own_run(self.own_run, write)
    }
}

/// The [`FormatNames`] of each of the call's formats `formats`, in order, looked up before any
/// byte of a report: the reported sequences of a `-db` search with the hit lists `hitlists` and
/// the sequences' taxonomy `taxonomy`, or `-subject`'s taxonomy database. A format with a run of
/// its own looks them up in that run's state, after its batches' reads. A refusal of the lookups is
/// its format's (`FormatRefusal::check`).
pub(super) fn names_of_formats<'d>(
    formats: &mut [FormatOutput<'_>],
    database: Option<(&'d TblastnDatabase, &ReportedSubjects)>,
    subject_taxdb: Option<&shared::SubjectTaxdb>,
    hitlists: &[KappaResultHitList],
    taxonomy: &[TabularTaxonomy],
) -> Result<Vec<FormatNames<'d>>> {
    let runs = own_runs(formats);
    let mut hit_taxa = HitTaxa::default();
    (formats.iter_mut().enumerate())
        .map(|(index, format)| {
            let table = super::tabular::tabular_spec(format.outfmt);
            let xml2 = super::stage_e_report::xml2_kind(format.outfmt).is_some();
            if format.refusal.refused() || !xml2 && table.is_none() {
                return Ok(FormatNames::default());
            }
            let own = (database.map(|(database, _)| database)).zip(runs.own_run(index));
            let names = || -> Result<FormatNames<'d>> {
                let mut names = FormatNames::default();
                match (database, table) {
                    (Some((database, _)), Some(spec)) => {
                        names.own_run = own.filter(|_| spec.kind == TabularKind::TaxReport);
                        names.tabular = database.tabular_names(&spec, taxonomy)?;
                    }
                    (None, Some(_)) => {
                        names.tabular =
                            subject_taxdb.map(|taxdb| taxdb.report_names(Some("TBLASTN")));
                    }
                    (Some((database, reported)), None) => {
                        names.xml_taxa = hit_taxa.read(database.taxdb_run(), || {
                            database.read_taxids(reported, hitlists)
                        })?;
                    }
                    (None, None) => {}
                }
                Ok(names)
            };
            in_own_run(own, names).or_else(|error| {
                format.refusal.check(Err(error))?;
                Ok(FormatNames::default())
            })
        })
        .collect()
}

/// `reads` in the state of the run of its own `own` of a format over a database
/// (`TaxdbRun::as_own_run`); without one in the call's.
fn in_own_run<T>(own: Option<(&TblastnDatabase, usize)>, reads: impl FnOnce() -> T) -> T {
    match own {
        Some((database, own)) => {
            let (db, run) = database.taxdb_run();
            run.as_own_run(db, own, reads)
        }
        None => reads(),
    }
}
