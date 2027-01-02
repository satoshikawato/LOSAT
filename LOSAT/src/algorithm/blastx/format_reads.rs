//! What the later formats of a BLASTX or RPSTBLASTN call read of a batch's subjects where their run
//! alone reads otherwise than the call's first format.

use std::ops::Range;

use anyhow::Result;

use super::args::ResolvedOptions;
use super::database::{BlastxDatabase, FormatReads, ReportedSubjects};
use super::empty_rows::SubjectLoc;
use super::native;
use super::runtime::BatchResults;
use super::PROTEIN_SUBJECTS;
use crate::algorithm::common::database::{CopyReads, RowLookups, Utf8Read};
use crate::algorithm::common::format_runs::{AloneReads, OtherAnswerRuns, RowReads};
use crate::api::local_blast::FormatRefusal;
use crate::blastinput::app::{Program, ReportFormat};
use crate::report::tabular::SubjectFetch;

/// What decides whether two formats read the subjects alike, of the format of `options`: as
/// `native::format_reads` reads for it.
fn reads_of(options: &ResolvedOptions) -> (AloneReads, RowReads) {
    let (format, table) = (
        ReportFormat::from_number(i32::from(options.outfmt)),
        options.tabular,
    );
    let alone = AloneReads {
        batches: options.prefetch_format(),
        copies: CopyReads::of_format(format, table, PROTEIN_SUBJECTS),
    };
    let rows = RowReads {
        fetch: table.map_or(SubjectFetch::Every, |spec| {
            spec.subject_fetch(Program::Blastx)
        }),
        lookups: RowLookups::of_first_format(
            format,
            table.is_some_and(|spec| spec.looks_up_every_taxid()),
        ),
    };
    (alone, rows)
}

/// The runs alone of the later formats of `resolved` that read the subjects otherwise than the
/// first.
pub(super) fn own_runs(resolved: &[ResolvedOptions]) -> OtherAnswerRuns {
    OtherAnswerRuns::new(resolved.iter().map(reads_of))
}

/// The reads of a query batch that the later formats made in runs of their own, by format.
pub(super) struct OwnReads(Vec<(usize, OwnTexts)>);

/// The reads of one of them.
struct OwnTexts {
    /// The texts of the batch's prefetch.
    prefetch: Vec<u8>,
    /// What its reports write of the others.
    reads: FormatReads,
}

impl OwnReads {
    /// Of the batch of the run's queries `span`, whose hit lists are `results` and sequences
    /// `reported`, after the reads of the first format (`native::reported_batch`), in the state of
    /// each of `runs` (`OtherAnswerRuns::reads_of_batch`). A format that is refused there is
    /// refused in `refusals`. `utf8`: the first read of the batch's titles that met a UTF8String
    /// header (`BatchTitles::utf8`), which comes before the loads of every run.
    pub(super) fn of_batch(
        runs: &OtherAnswerRuns,
        (database, reported): (&BlastxDatabase, &mut ReportedSubjects),
        resolved: &[ResolvedOptions],
        refusals: &mut [&mut FormatRefusal],
        (results, span): (&[BatchResults], Range<usize>),
        utf8: Option<&Utf8Read>,
    ) -> Result<Self> {
        let run = database.taxdb_run();
        let read = runs.reads_of_batch(run, &span, refusals, |format| {
            let options = &resolved[format];
            Utf8Read::reach(utf8, &span, &database.db);
            let prefetch = native::batch_prefetch(results, options, SubjectLoc::Whole);
            let mut texts = Vec::new();
            let reads = reported.read_apart(|reported| {
                native::format_reads(
                    database,
                    reported,
                    (results, span.start),
                    options,
                    (prefetch, prefetch),
                    native::changed_by_load_throws(options),
                    &mut texts,
                )
            })?;
            Ok(OwnTexts {
                prefetch: texts,
                reads,
            })
        });
        read.map(Self)
    }

    /// Whether a prefetch of them wrote a text.
    pub(super) fn prefetched(&self) -> bool {
        (self.0.iter()).any(|(_, texts)| !texts.prefetch.is_empty())
    }

    /// The texts of the prefetch of the format `format`; `None` where no run of its own read the
    /// batch.
    pub(super) fn prefetch(&self, format: usize) -> Option<&[u8]> {
        (self.0.iter())
            .find(|(of, _)| *of == format)
            .map(|(_, texts)| texts.prefetch.as_slice())
    }

    /// The other reads of the format `format`, for `ReportedSubjects::swap_reads`.
    pub(super) fn of_format(&mut self, format: usize) -> Option<&mut FormatReads> {
        (self.0.iter_mut())
            .find(|(of, _)| *of == format)
            .map(|(_, texts)| &mut texts.reads)
    }
}
