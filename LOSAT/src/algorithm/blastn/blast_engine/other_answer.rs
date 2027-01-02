//! The reads of a call's later formats that read the subjects otherwise than its first: whose
//! batches prefetch by the other answer of NCBI's `s_PreFetchSeqs` (outfmt 6 after outfmt 8), or
//! whose rows read or look up otherwise (`common::format_runs`). They are made as the run alone of
//! each such format, a process of its own, makes them, as BLASTP's are
//! (`blastp::blast_engine::report_prep::own_runs::own_run_posts`; line WQA's walk F2, open point
//! (ii), piece (d)). A part of `run_in_pool`'s batch loop, whose length the function size limit
//! caps.

use std::ops::Range;

use anyhow::Result;

use super::database::{self, BlastnDatabase, DatabaseTitles};
use crate::algorithm::blastn::args::BlastnArgs;
use crate::algorithm::blastn::hsp::{BlastnHitList, BlastnOutputFormat};
use crate::algorithm::common::database as shared;
use crate::algorithm::common::format_runs::{AloneReads, OwnRuns, RowReads};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{xml_report_cut, QueryScopes};
use crate::report::diag_log::Posts;
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::SubjectFetch;

/// What decides whether two formats read the subjects alike, of the format `format`.
fn reads_of(format: &BlastnOutputFormat) -> (AloneReads, RowReads) {
    let rows = RowReads::of(
        Some(format.report_format()),
        format.tabular_spec(),
        database::format_rows(Some(format)),
    );
    (AloneReads::of_each_copy(format.prefetch_format()), rows)
}

/// The runs alone of the call's formats that read the subjects otherwise than the first, whose
/// reads' texts their lines write (`Posts::own_run`).
pub(super) fn own_runs(output_formats: &[BlastnOutputFormat]) -> OwnRuns {
    OwnRuns::new(output_formats.iter().map(reads_of))
}

/// `write`, the writing of the report of the format `output`, in the state of its own run `own`
/// (`TaxdbRun::as_own_run`) where it looks the taxonomy database up: an XML2 or JSON document,
/// a table of a field list. Else in the call's.
pub(super) fn write_in_own_run<T>(
    database: Option<&BlastnDatabase>,
    (output, own): (BlastnOutputFormat, Option<usize>),
    write: impl FnOnce() -> T,
) -> T {
    let looks_up = output.xml2_kind().is_some() || output.tabular_spec().is_some();
    match (database, own.filter(|_| looks_up)) {
        (Some(database), Some(own)) => {
            let (db, run) = database.taxdb_run();
            run.as_own_run(db, own, write)
        }
        _ => write(),
    }
}

/// A query batch as those runs read it, before its reports.
pub(super) struct AnswerBatch<'a> {
    pub(super) args: &'a BlastnArgs,
    pub(super) database: &'a BlastnDatabase,
    pub(super) titles: &'a DatabaseTitles,
    /// The first read of the batch's search that met a UTF8String header
    /// (`BlastnDatabase::batch_titles`).
    pub(super) utf8: Option<&'a shared::Utf8Read>,
    /// The batch's queries in the call.
    pub(super) span: Range<usize>,
    /// The batch's final hit lists.
    pub(super) hit_lists: &'a [Option<BlastnHitList>],
    /// The `-query_loc` offsets, and the number of the batch's first query in them.
    pub(super) placements: (&'a crate::blastinput::seq_range::Placements, usize),
    /// The batch's queries, and under `-parse_deflines` the run's scopes, which say how each
    /// result is shown.
    pub(super) queries: &'a [FastaRecord],
    pub(super) query_scopes: Option<&'a QueryScopes>,
}

/// The texts of the reads of the batch `batch` that each run alone makes
/// (`OwnRuns::read_batch`).
pub(super) fn read_batch(
    runs: &OwnRuns,
    batch: &AnswerBatch<'_>,
    output_formats: &[BlastnOutputFormat],
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    warnings: &mut [Posts],
) -> Result<()> {
    let run = batch.database.taxdb_run();
    let cut = |query: usize| {
        let first = batch.span.start;
        let scopes = (batch.query_scopes).map(|scopes| scopes.numbered_from(first));
        xml_report_cut(scopes, query - first, (batch.queries, None), false, None)
    };
    runs.read_batch(
        run,
        &batch.span,
        &cut,
        formats,
        warnings,
        |format, cuts| batch.posts(&output_formats[format], cuts),
    )
}

impl AnswerBatch<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-788
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:297-312
    /// The posts of the batch's queries that the run alone of `format` makes with its reads of the
    /// subjects: those of the batch's prefetch where it runs, at the batch's first query, then,
    /// where it is off, those of each query's reads one by one, but for a report that `cuts` cuts.
    /// The texts of opening the taxonomy database that a row's own lookup makes are kept for its
    /// report (`write_in_own_run`).
    fn posts(
        &self,
        format: &BlastnOutputFormat,
        cuts: shared::XmlCuts<'_>,
    ) -> Result<Vec<Posts>> {
        let Self {
            database,
            titles,
            hit_lists,
            ..
        } = *self;
        let start = self.span.start;
        // The search's reads come before the batch's loads, in every format's run.
        shared::Utf8Read::reach(self.utf8, &self.span, &database.db);
        let mut posts = vec![Posts::new(); hit_lists.len()];
        let taxdb_found = database.taxdb_found();
        if !format.prefetches_subjects() || !(taxdb_found || database.parsed_seqids()) {
            return Ok(posts);
        }
        let own = std::slice::from_ref(format);
        let gapped = !self.args.ungapped;
        let prefetch_format = format.prefetch_format();
        let (_, rows) = reads_of(format);
        let seq_aligns = database::seq_aligns_of(hit_lists, gapped);
        let read = database::batches_prefetch(prefetch_format, hit_lists, 0, &[], gapped)
            .report_read(0, start);
        let (placements, placements_first) = self.placements;
        let fetches = database::QueryFetches {
            // Every format's reads are placed by subject here, in the order of its reads.
            places: true,
            ..database::QueryFetches::of(
                (database, titles),
                Some(format.report_format()),
                (
                    rows.lookups,
                    database::pairwise_reading(
                        own,
                        self.args.formatting.report_sort(),
                        self.args.report_counts,
                    ),
                ),
                (gapped, placements),
            )
        };
        if seq_aligns > 0 && !shared::prefetch_off(prefetch_format, seq_aligns) {
            let queries = shared::PrefetchQueries::without_queries(start, read.batch)
                .where_reports_unchanged_by_load_throws(
                    database::reports_unchanged_by_load_throws(own),
                );
            let loads = database.batch_prefetch(titles, hit_lists, &queries)?;
            posts[0].append(&loads);
        }
        // The rows of a batch whose reports load one by one open it with each query's reads (below).
        if !read.one_by_one {
            fetches.rows_open(hit_lists)?;
        } else if taxdb_found || database.db.scope_utf8_seen() {
            let mut reads = vec![QueryReads::new(); hit_lists.len()];
            fetches.batch(
                hit_lists,
                placements_first,
                |query| rows.fetch != SubjectFetch::Never && !cuts.cut(start + query),
                &mut reads,
            )?;
            for (query, reads) in posts.iter_mut().zip(reads) {
                let mut loads = Posts::new();
                loads.loads(reads);
                query.reads_after_results(&loads);
            }
        }
        Ok(posts)
    }
}
