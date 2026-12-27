//! The reads of a call's later formats whose batches prefetch by the other answer of NCBI's
//! `s_PreFetchSeqs` than its first format's (outfmt 6 after outfmt 8), as each format's run alone,
//! a process of its own, makes them: BLASTN's counterpart of
//! `blastp::blast_engine::report_prep::other_answer_prefetch_posts` (line WQA's walk F2, open point
//! (ii), piece (d)). A part of `run_in_pool`'s batch loop, whose length the function size limit
//! caps.

use std::ops::Range;

use anyhow::Result;

use super::database::{self, BlastnDatabase, DatabaseTitles};
use crate::algorithm::blastn::args::BlastnArgs;
use crate::algorithm::blastn::hsp::{BlastnHitList, BlastnOutputFormat};
use crate::algorithm::common::database as shared;
use crate::report::db_subject::RunLoads;
use crate::report::diag_log::Posts;
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::SubjectFetch;

/// The throw answer (by the format's index in the call) of each of the call's formats that
/// prefetches by the other answer than the first (`shared::FormatBatches::formats_by_other`), whose
/// own reads' texts its lines write (`Posts::other_answer`); `None` for the others.
pub(super) fn by_other(output_formats: &[BlastnOutputFormat]) -> Vec<Option<usize>> {
    // A call of one format asks no environment.
    if output_formats.len() < 2 {
        return vec![None; output_formats.len()];
    }
    let formats: Vec<_> = (output_formats.iter())
        .map(|format| format.prefetch_format())
        .collect();
    shared::FormatBatches::formats_by_other(&formats, shared::prefetch_seqs_limit())
        .into_iter()
        .enumerate()
        .map(|(index, other)| other.then_some(index))
        .collect()
}

/// The runs alone of the call's formats of the other answer, by the format's index, each with its
/// own record of its reports' loads, kept across the call's batches.
pub(super) struct OtherAnswerRuns(Vec<(usize, RunLoads)>);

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
    /// The final hit lists of the batches before it, and their queries.
    pub(super) held: (&'a [Option<BlastnHitList>], &'a [Range<usize>]),
    /// The `-query_loc` offsets, and the number of the batch's first query in them.
    pub(super) placements: (&'a crate::blastinput::seq_range::Placements, usize),
    /// NCBI's scope at the batch's prefetch.
    pub(super) scope: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
    /// The subjects that the scope finds as queries.
    pub(super) seen: crate::report::query_bioseq::FoundFrom<'a>,
}

impl OtherAnswerRuns {
    pub(super) fn new(output_formats: &[BlastnOutputFormat], html: bool) -> Self {
        Self(
            by_other(output_formats)
                .into_iter()
                .flatten()
                .map(|index| {
                    let own = std::slice::from_ref(&output_formats[index]);
                    let run = RunLoads::new(database::after_throw(own, &[], html));
                    (index, run)
                })
                .collect(),
        )
    }

    /// The texts of the reads of the batch that each run alone makes, in its own state
    /// (`shared::TaxdbRun::as_answer_run`), to `warnings`, the posts of the batch's queries. A run
    /// that stops there refuses its format as alone (`FormatRefusal::check`): the error, where it
    /// fails the call.
    pub(super) fn read_batch(
        &self,
        batch: &AnswerBatch<'_>,
        output_formats: &[BlastnOutputFormat],
        formats: &mut [crate::api::local_blast::FormatOutput<'_>],
        warnings: &mut [Posts],
    ) -> Result<()> {
        for (index, run) in &self.0 {
            let format = &output_formats[*index];
            let keeps_scope =
                crate::report::db_subject::FormatThrow::outfmt_keeps_scope(formats[*index].outfmt);
            let refusal = &mut formats[*index].refusal;
            if run.ended() || refusal.refused() {
                continue;
            }
            let posts = batch
                .database
                .as_answer_run((*index, keeps_scope), || batch.posts(format, run));
            match posts {
                Ok(posts) => {
                    for (query, own) in warnings.iter_mut().zip(&posts) {
                        query.other_answer(*index, own);
                    }
                }
                Err(error) => {
                    let (Ok((_, error)) | Err(error)) =
                        shared::batch_loads_failure(batch.span.clone(), error);
                    refusal.check(Err(error))?;
                }
            }
        }
        Ok(())
    }
}

impl AnswerBatch<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-788
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:297-312
    /// The posts of the batch's queries that the run alone of `format` makes with its reads of the
    /// subjects: those of the batch's prefetch where it runs, at the batch's first query, then,
    /// where it is off or fails, those of each query's reads one by one. The rows' own lookups of
    /// the taxonomy database are not modelled (`shared::RowLookups::None`).
    fn posts(&self, format: &BlastnOutputFormat, run: &RunLoads) -> Result<Vec<Posts>> {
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
        let rows = database::format_rows(Some(format));
        let seq_aligns = database::seq_aligns_of(hit_lists, gapped);
        // The batch's finds, numbered as `hit_lists`.
        let seen = self.seen.narrow(self.span.clone());
        let read = database::batches_prefetch(
            prefetch_format,
            (hit_lists, Some(titles)),
            (0, seen),
            &[],
            gapped,
        )
        .report_read(0, start);
        if seq_aligns > 0 && !shared::prefetch_off(prefetch_format, seq_aligns) {
            let queries = shared::PrefetchQueries::new(start, read.batch, self.scope)
                .where_reports_unchanged_by_load_throws(database::reports_unchanged_by_load_throws(
                    own,
                ))
                .finding(self.seen, self.span.clone());
            let loads = database.batch_prefetch(
                (titles, run),
                database::LoadedBefore {
                    hits: self.held.0,
                    spans: self.held.1,
                    format: prefetch_format,
                    limit: shared::prefetch_seqs_limit(),
                    rows,
                    cuts: shared::XmlCuts::NONE,
                },
                hit_lists,
                gapped,
                &queries,
            )?;
            posts[0].append(&loads);
        }
        if read.one_by_one && (taxdb_found || database.db.scope_utf8_seen()) {
            let (placements, placements_first) = self.placements;
            let fetches = database::QueryFetches {
                // Every format's reads are placed by subject here, in the order of its reads.
                places: true,
                ..database::QueryFetches::of(
                    (database, titles),
                    (run, self.seen),
                    Some(format.report_format()),
                    (
                        shared::RowLookups::None,
                        database::pairwise_reading(
                            own,
                            self.args.formatting.report_sort(),
                            self.args.report_counts,
                        ),
                    ),
                    (gapped, placements),
                )
            };
            let mut reads = vec![QueryReads::new(); hit_lists.len()];
            fetches.batch(
                hit_lists,
                start,
                placements_first,
                (rows != SubjectFetch::Never, read.prefetch_fails),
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
