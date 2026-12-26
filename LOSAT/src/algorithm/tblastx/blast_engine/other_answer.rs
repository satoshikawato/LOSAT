//! TBLASTX's reads of a query batch for the call's later formats that prefetch by the other answer
//! of NCBI's `s_PreFetchSeqs` than its first (`common::other_answer`, whose `AnswerReads` this
//! implements). A part of `run_batch_loop`, whose length the function size limit caps.

use std::ops::Range;

use anyhow::Result;

use super::format_rows;
use crate::algorithm::common::database as shared;
use crate::algorithm::common::other_answer::{self, AnswerBatch, AnswerReads, OtherAnswerRuns};
use crate::algorithm::tblastx::args::TblastxArgs;
use crate::algorithm::tblastx::blast_engine::TblastxHsp;
use crate::algorithm::tblastx::database::{
    self, DatabaseTitles, QueryFetches, ReportedStores, TblastxDatabase,
};
use crate::algorithm::tblastx::report::output_format;
use crate::api::local_blast::report_format_of;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::db_subject::{ReportRead, RunLoads};
use crate::report::diag_log::Posts;
use crate::report::query_bioseq::FoundShown;
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::SubjectFetch;
use crate::utils::genetic_code::GeneticCode;

/// The formats `outfmts` as NCBI's prefetch asks them.
fn prefetch_formats(outfmts: &[&[u8]]) -> Vec<shared::PrefetchFormat> {
    (outfmts.iter())
        .map(|outfmt| output_format(outfmt).prefetch_format())
        .collect()
}

/// `other_answer::by_other` of the call's formats.
pub(super) fn by_other(outfmts: &[&[u8]]) -> Vec<Option<usize>> {
    other_answer::by_other(&prefetch_formats(outfmts))
}

/// The runs alone of the call's formats of the other answer (`OtherAnswerRuns::new`).
pub(super) fn runs(outfmts: &[&[u8]], html: bool) -> OtherAnswerRuns {
    OtherAnswerRuns::new(&prefetch_formats(outfmts), |index| {
        database::after_throw(std::iter::once(outfmts[index]), &[], html)
    })
}

/// A query batch's hits as those runs read them.
pub(super) struct BatchReads<'a> {
    pub(super) args: &'a TblastxArgs,
    pub(super) database: &'a TblastxDatabase,
    pub(super) titles: &'a DatabaseTitles,
    pub(super) stores: &'a ReportedStores,
    /// The formats of the call, as `-outfmt` gives them.
    pub(super) outfmts: &'a [&'a [u8]],
    /// The batch's hits in report order, its queries numbered from 0.
    pub(super) ordered: &'a [TblastxHsp],
    /// The hits of the batches before it, and their queries.
    pub(super) held: (&'a [TblastxHsp], &'a [Range<usize>]),
    /// The query Bioseqs that the scopes find for the reported subjects.
    pub(super) seen: &'a FoundShown,
    /// The call's searched queries, and the genetic codes of the queries and of the database.
    pub(super) records: &'a [FastaRecord],
    pub(super) codes: (&'a GeneticCode, &'a GeneticCode),
}

impl AnswerReads for BatchReads<'_> {
    type Hit = TblastxHsp;

    fn held(&self) -> (&[Self::Hit], &[Range<usize>]) {
        self.held
    }

    fn rows(&self, index: usize) -> SubjectFetch {
        format_rows(self.outfmts[index])
    }

    fn unchanged_by_load_throws(&self, index: usize) -> bool {
        crate::report::db_subject::unchanged_by_load_throws_outfmts(
            std::iter::once(self.outfmts[index]),
            crate::blastinput::app::Program::Tblastx,
            crate::report::archive::options::RequestKind::Tblastx,
        )
    }

    fn seq_aligns(&self) -> usize {
        database::seq_aligns_of(self.ordered)
    }

    fn report_read(&self, batch: &AnswerBatch<'_>, format: shared::PrefetchFormat) -> ReportRead {
        let hits = (self.ordered, self.titles);
        database::batches_prefetch(format, hits, batch.span.len(), &[])
            .report_read(0, batch.span.start)
    }

    fn prefetch(
        &self,
        run: &RunLoads,
        before: database::LoadedBefore<'_>,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<Posts> {
        database::batch_prefetch(
            (self.database, run),
            before,
            self.ordered,
            self.titles,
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
        let report = report_format_of(self.outfmts[index]);
        let pairwise = database::pairwise_reading(
            [report],
            self.args.formatting.report_sort(),
            self.args.report_counts,
        );
        let fetches = QueryFetches {
            // Every format's reads are placed by subject here, in the order of its reads.
            places: true,
            ..QueryFetches::of(
                (self.database, self.titles, self.stores),
                (run, self.seen.numbered_from(batch.span.start)),
                report,
                (rows, shared::RowLookups::None, pairwise),
                (self.records, self.codes),
            )
        };
        let mut reads = vec![QueryReads::new(); batch.span.len()];
        fetches.batch(self.ordered, batch.span.clone(), prefetch_fails, &mut reads)?;
        Ok(reads)
    }
}
