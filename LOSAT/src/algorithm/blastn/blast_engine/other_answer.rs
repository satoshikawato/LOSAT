//! BLASTN's reads of a query batch for the call's later formats that prefetch by the other answer
//! of NCBI's `s_PreFetchSeqs` than its first (`common::other_answer`, whose `AnswerReads` this
//! implements). A part of `run_in_pool`'s batch loop, whose length the function size limit caps.

use std::ops::Range;

use anyhow::Result;

use super::database::{self, BlastnDatabase, DatabaseTitles};
use crate::algorithm::blastn::args::BlastnArgs;
use crate::algorithm::blastn::hsp::{BlastnHitList, BlastnOutputFormat};
use crate::algorithm::common::database as shared;
use crate::algorithm::common::other_answer::{self, AnswerBatch, AnswerReads, OtherAnswerRuns};
use crate::report::db_subject::{ReportRead, RunLoads};
use crate::report::diag_log::Posts;
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::SubjectFetch;

/// The formats as NCBI's prefetch asks them.
fn prefetch_formats(output_formats: &[BlastnOutputFormat]) -> Vec<shared::PrefetchFormat> {
    (output_formats.iter())
        .map(|format| format.prefetch_format())
        .collect()
}

/// `other_answer::by_other` of the call's formats.
pub(super) fn by_other(output_formats: &[BlastnOutputFormat]) -> Vec<Option<usize>> {
    other_answer::by_other(&prefetch_formats(output_formats))
}

/// The runs alone of the call's formats of the other answer (`OtherAnswerRuns::new`).
pub(super) fn runs(output_formats: &[BlastnOutputFormat], html: bool) -> OtherAnswerRuns {
    OtherAnswerRuns::new(&prefetch_formats(output_formats), |index| {
        database::after_throw(std::slice::from_ref(&output_formats[index]), &[], html)
    })
}

/// A query batch's hits as those runs read them.
pub(super) struct BatchReads<'a> {
    pub(super) args: &'a BlastnArgs,
    pub(super) database: &'a BlastnDatabase,
    pub(super) titles: &'a DatabaseTitles,
    pub(super) output_formats: &'a [BlastnOutputFormat],
    /// The batch's final hit lists.
    pub(super) hit_lists: &'a [Option<BlastnHitList>],
    /// The final hit lists of the batches before it, and their queries.
    pub(super) held: (&'a [Option<BlastnHitList>], &'a [Range<usize>]),
    /// The `-query_loc` offsets, and the number of the batch's first query in them.
    pub(super) placements: (&'a crate::blastinput::seq_range::Placements, usize),
}

impl BatchReads<'_> {
    fn gapped(&self) -> bool {
        !self.args.ungapped
    }
}

impl AnswerReads for BatchReads<'_> {
    type Hit = Option<BlastnHitList>;

    fn held(&self) -> (&[Self::Hit], &[Range<usize>]) {
        self.held
    }

    fn rows(&self, index: usize) -> SubjectFetch {
        database::format_rows(Some(&self.output_formats[index]))
    }

    fn unchanged_by_load_throws(&self, index: usize) -> bool {
        self.output_formats[index].unchanged_by_load_throws()
    }

    fn seq_aligns(&self) -> usize {
        database::seq_aligns_of(self.hit_lists, self.gapped())
    }

    fn report_read(&self, batch: &AnswerBatch<'_>, format: shared::PrefetchFormat) -> ReportRead {
        let lists = (self.hit_lists, Some(self.titles));
        database::batches_prefetch(format, lists, 0, &[], self.gapped())
            .report_read(0, batch.span.start)
    }

    fn prefetch(
        &self,
        run: &RunLoads,
        before: database::LoadedBefore<'_>,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<Posts> {
        self.database.batch_prefetch(
            (self.titles, run),
            before,
            self.hit_lists,
            self.gapped(),
            queries,
        )
    }

    fn one_by_one(
        &self,
        batch: &AnswerBatch<'_>,
        (index, run): (usize, &RunLoads),
        rows: SubjectFetch,
        prefetch_fails: bool,
    ) -> Result<Vec<QueryReads>> {
        let format = &self.output_formats[index];
        let (placements, placements_first) = self.placements;
        let fetches = database::QueryFetches {
            // Every format's reads are placed by subject here, in the order of its reads.
            places: true,
            ..database::QueryFetches::of(
                (self.database, self.titles),
                (run, batch.seen),
                Some(format.report_format()),
                (
                    shared::RowLookups::None,
                    database::pairwise_reading(
                        std::slice::from_ref(format),
                        self.args.formatting.report_sort(),
                        self.args.report_counts,
                    ),
                ),
                (self.gapped(), placements),
            )
        };
        let mut reads = vec![QueryReads::new(); self.hit_lists.len()];
        fetches.batch(
            self.hit_lists,
            batch.span.start,
            placements_first,
            (rows != SubjectFetch::Never, prefetch_fails),
            &mut reads,
        )?;
        Ok(reads)
    }
}
