//! The reads of a call's later formats whose batches prefetch by the other answer of NCBI's
//! `s_PreFetchSeqs` than its first format's (outfmt 6 after outfmt 8), as each format's run alone,
//! a process of its own, makes them, for the programs that model a query batch's reads where they
//! search it (BLASTN, TBLASTX; `blastp::blast_engine::report_prep::other_answer_prefetch_posts` is
//! BLASTP's). Line WQA's walk F2, open point (ii), piece (d).

use std::ops::Range;

use anyhow::Result;

use super::database::{
    batch_loads_failure, prefetch_seqs_limit, prefetches_subjects_at, FormatBatches, LoadedBefore,
    PrefetchFormat, PrefetchQueries, TaxdbRun, Utf8Read, XmlCuts,
};
use crate::api::local_blast::FormatOutput;
use crate::report::db_subject::{FormatThrow, ReportRead, RunLoads};
use crate::report::diag_log::Posts;
use crate::report::query_warnings::QueryReads;
use crate::report::tabular::SubjectFetch;
use crate::seqdb::SeqDb;

/// The throw answer (by the format's index in the call) of each of the call's formats `formats`
/// that prefetches by the other answer than the first (`FormatBatches::formats_by_other`), whose
/// own reads' texts its lines write (`Posts::other_answer`); `None` for the others.
pub(crate) fn by_other(formats: &[PrefetchFormat]) -> Vec<Option<usize>> {
    // A call of one format asks no environment.
    if formats.len() < 2 {
        return vec![None; formats.len()];
    }
    FormatBatches::formats_by_other(formats, prefetch_seqs_limit())
        .into_iter()
        .enumerate()
        .map(|(index, other)| other.then_some(index))
        .collect()
}

/// A query batch as those runs read it, before its reports: what is the search's, not the program's.
pub(crate) struct AnswerBatch<'a> {
    pub(crate) db: &'a SeqDb,
    pub(crate) taxdb: &'a TaxdbRun,
    /// Whether the database has parsed Seq-ids (`FormatterReads::parsed_seqids`).
    pub(crate) parsed_seqids: bool,
    /// The first read of the batch's search that met a UTF8String header, its query numbered as `span`.
    pub(crate) utf8: Option<&'a Utf8Read>,
    /// The batch's queries in the call.
    pub(crate) span: Range<usize>,
    /// NCBI's scope at the batch's prefetch.
    pub(crate) scope: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
    /// The subjects that the scope finds as queries.
    pub(crate) seen: crate::report::query_bioseq::FoundFrom<'a>,
}

/// The program's reads of the batch for the call's format `index`.
pub(crate) trait AnswerReads {
    /// The hits that `LoadedBefore` holds.
    type Hit;
    /// The hits of the batches before, and their queries.
    fn held(&self) -> (&[Self::Hit], &[Range<usize>]);
    /// Which rows read the subjects where the prefetch is off.
    fn rows(&self, index: usize) -> SubjectFetch;
    /// Whether the format's report is unchanged where every load of a positive taxid throws.
    fn unchanged_by_load_throws(&self, index: usize) -> bool;
    fn seq_aligns(&self) -> usize;
    /// `BatchPrefetch::report_read(0, span.start)` of the batch alone.
    fn report_read(&self, batch: &AnswerBatch<'_>, format: PrefetchFormat) -> ReportRead;
    fn prefetch(
        &self,
        run: &RunLoads,
        before: LoadedBefore<'_, Self::Hit>,
        queries: &PrefetchQueries<'_>,
    ) -> Result<Posts>;
    /// The reads of each query of the batch, placed by subject (whatever the format places).
    fn one_by_one(
        &self,
        batch: &AnswerBatch<'_>,
        (index, run): (usize, &RunLoads),
        rows: SubjectFetch,
        prefetch_fails: bool,
    ) -> Result<Vec<QueryReads>>;
}

/// The runs alone of the call's formats of the other answer, by the format's index, each with its
/// own record of its reports' loads, kept across the call's batches.
pub(crate) struct OtherAnswerRuns(Vec<(usize, PrefetchFormat, RunLoads)>);

impl OtherAnswerRuns {
    /// `after_throw`: what the format of an index does after a load that throws, alone.
    pub(crate) fn new(
        formats: &[PrefetchFormat],
        after_throw: impl Fn(usize) -> FormatThrow,
    ) -> Self {
        Self(
            by_other(formats)
                .into_iter()
                .flatten()
                .map(|index| (index, formats[index], RunLoads::new(after_throw(index))))
                .collect(),
        )
    }

    /// The texts of the reads of the batch that each run alone makes, in its own state
    /// (`TaxdbRun::as_answer_run`), to `warnings`, the posts of the batch's queries. A run that
    /// stops there refuses its format as alone (`FormatRefusal::check`): the error, where it fails
    /// the call. The caller resets the scope after it (`TaxdbRun::reset_scope`, those runs' too).
    pub(crate) fn read_batch(
        &self,
        batch: &AnswerBatch<'_>,
        reads: &impl AnswerReads,
        formats: &mut [FormatOutput<'_>],
        warnings: &mut [Posts],
    ) -> Result<()> {
        for (index, prefetch_format, run) in &self.0 {
            let keeps_scope = FormatThrow::outfmt_keeps_scope(formats[*index].outfmt);
            let refusal = &mut formats[*index].refusal;
            if run.ended() || refusal.refused() {
                continue;
            }
            let posts = batch
                .taxdb
                .as_answer_run(batch.db, (*index, keeps_scope), || {
                    batch.posts(reads, (*index, *prefetch_format, run))
                });
            match posts {
                Ok(posts) => {
                    for (query, own) in warnings.iter_mut().zip(&posts) {
                        query.other_answer(*index, own);
                    }
                }
                Err(error) => {
                    let (Ok((_, error)) | Err(error)) =
                        batch_loads_failure(batch.span.clone(), error);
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
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:197-205
    /// The posts of the batch's queries that the run alone of the format makes with its reads of
    /// the subjects: those of the batch's prefetch where it runs, at the batch's first query, then,
    /// where it is off or fails, those of each query's reads one by one. The rows' own lookups of
    /// the taxonomy database are not modelled (`RowLookups::None`).
    fn posts(
        &self,
        reads: &impl AnswerReads,
        (index, format, run): (usize, PrefetchFormat, &RunLoads),
    ) -> Result<Vec<Posts>> {
        // The search's reads come before the batch's loads, in every format's run.
        Utf8Read::reach(self.utf8, &self.span, self.db);
        let mut posts = vec![Posts::new(); self.span.len()];
        let limit = prefetch_seqs_limit();
        let taxdb_found = self.taxdb.found(self.db);
        if !prefetches_subjects_at(Some(format), limit) || !(taxdb_found || self.parsed_seqids) {
            return Ok(posts);
        }
        let rows = reads.rows(index);
        let seq_aligns = reads.seq_aligns();
        let read = reads.report_read(self, format);
        if seq_aligns > 0 && format.runs_at(limit, seq_aligns) {
            let queries = PrefetchQueries::new(self.span.start, read.batch, self.scope)
                .where_reports_unchanged_by_load_throws(reads.unchanged_by_load_throws(index))
                .finding(self.seen, self.span.clone());
            let (hits, spans) = reads.held();
            let before = LoadedBefore {
                hits,
                spans,
                format,
                limit,
                rows,
                cuts: XmlCuts::NONE,
            };
            posts[0].append(&reads.prefetch(run, before, &queries)?);
        }
        if read.one_by_one && (taxdb_found || self.db.scope_utf8_seen()) {
            let own = reads.one_by_one(self, (index, run), rows, read.prefetch_fails)?;
            for (query, reads) in posts.iter_mut().zip(own) {
                query.loads(reads);
            }
        }
        Ok(posts)
    }
}
