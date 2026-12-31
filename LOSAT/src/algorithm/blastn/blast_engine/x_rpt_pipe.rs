//! EXPERIMENT (LOSAT_X_BNRPTPIPE): blastn's tabular report of a query batch written while the
//! next batch is searched, on the same pool: the batch loop of `run_in_pool` keeps what the
//! report call of batch k reads (`PendingReport`), and `rayon::join`s it with the search call of
//! batch k + 1 (the search on the loop's thread, the report on whichever thread is idle). The
//! report is written before anything else that the loop writes or that needs it: before each
//! error exit, before the batch's posts, and before the epilog.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-318
//! NCBI writes each batch's result sets before it reads the next batch; the bytes and their order
//! are those here, only the time at which LOSAT writes them moves.

use std::borrow::Cow;
use std::sync::OnceLock;

use anyhow::Result;

use crate::api::local_blast::{FormatRefusal, ReportOutputs};
use crate::blastinput::seq_range::QueryInput;
use crate::report::diag_log::Posts;
use crate::report::query_warnings::QueryReads;
use crate::utils::dust::MaskedInterval;
use crate::utils::threading::SearchPool;

use super::{
    write_reports, x_query_stream, x_rpt_stream, BatchResults, BlastnArgs, BlastnHitList,
    BlastnOutputFormat, ContextKarlin, ReportRanges, ReportSubjects, SubjectRanges,
};

// No NCBI counterpart: reads the switch once (LOSAT_X_BNRPTPIPE is a strict-set switch: on unless
// it is `0`). It chooses when LOSAT writes the same reports.
fn switch_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNRPTPIPE"))
}

// No NCBI counterpart (scheduling only): it chooses when LOSAT writes the same reports.
/// Whether the loop of a run whose report stream acts writes a batch's report beside the next
/// batch's search: one tabular report on a pool of two threads or more. Not where the batch's
/// set-up writes or searches itself (a strategy file, `-window_masker_db`, `-filtering_db`), nor
/// under `-parse_deflines` (`scopes`: the loop adds each batch to the scopes that the report
/// reads), nor where the search draws its progress bar on a terminal that the report's posts
/// reach too, nor where the queries come through a pipe as the run goes (`live`), whose writer
/// may wait for the report of the batch before.
pub(super) fn acts(
    args: &BlastnArgs,
    outputs: &ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    scopes: bool,
    live: bool,
    pool: &SearchPool<'_>,
) -> bool {
    use std::io::IsTerminal;
    switch_on()
        && pool.enabled()
        && pool.threads() > 1
        && matches!(output_formats, [format] if format.is_tabular())
        && matches!(&outputs.formats[..], [format] if matches!(format.refusal, FormatRefusal::FailsCall))
        && !scopes
        && args.strategy.is_none()
        && args.window_masker.is_none()
        && args.repeat_filter.is_none()
        && !args.hits_only
        && !(args.progress_bar && std::io::stderr().is_terminal())
        && (!live || std::fs::metadata(&args.query).is_ok_and(|query| query.is_file()))
}

/// What the report call of one batch reads of the batch, held until the call.
pub(super) struct PendingReport<'q> {
    pub(super) records: x_query_stream::BatchRecords<'q>,
    /// The batch's first input record in the run.
    pub(super) first: usize,
    pub(super) input: QueryInput,
    pub(super) lengths: Cow<'q, [usize]>,
    pub(super) hit_lists: Vec<Option<BlastnHitList>>,
    pub(super) warnings: Vec<Posts>,
    pub(super) reads: Vec<QueryReads>,
    pub(super) searched: bool,
    pub(super) query_masks: Vec<Vec<MaskedInterval>>,
    pub(super) context_karlin: Vec<Option<ContextKarlin>>,
    pub(super) query_eff_searchsp: Vec<i64>,
}

impl PendingReport<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:310-312
    /// Writes the batch's report as the loop does without the switch, then ends the run where its
    /// format failed.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn write(
        self,
        args: &BlastnArgs,
        subjects: ReportSubjects<'_>,
        subject_ranges: SubjectRanges<'_>,
        stream: &mut x_rpt_stream::Stream,
        outputs: &mut ReportOutputs<'_>,
        output_formats: &[BlastnOutputFormat],
        pool: &SearchPool<'_>,
    ) -> Result<()> {
        let count = self.lengths.len();
        let unsearched = vec![!self.searched; count];
        let ranges = ReportRanges {
            queries: &self.input,
            subjects: subject_ranges,
        };
        stream.write(outputs, count, false, |outputs, written| {
            write_reports(
                args,
                self.records.report_queries(self.first),
                subjects,
                &ranges,
                outputs,
                output_formats,
                BatchResults {
                    hit_lists: self.hit_lists,
                    warnings: &self.warnings,
                    reads: &self.reads,
                    lengths: &self.lengths,
                    unsearched: &unsearched,
                    query_masks: &self.query_masks,
                    repeat_hits: &[],
                    context_karlin: &self.context_karlin,
                    query_eff_searchsp: &self.query_eff_searchsp,
                    batches: &[],
                    query_scopes: None,
                },
                false,
                written,
                Some(pool),
            )
        })?;
        outputs.end_if_all_failed()
    }
}
