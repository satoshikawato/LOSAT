//! How each format of a call that writes several reads the subjects in its run alone, a process of
//! its own in NCBI, and which formats so need a model of that run beside the call's, which is that
//! of its first format.

use std::ops::Range;

use anyhow::Result;

use super::database::{
    batch_loads_failure, prefetch_seqs_limit, CopyReads, PrefetchFormat, RowLookups, TaxdbRun,
};
use crate::report::diag_log::Posts;
use crate::report::tabular::SubjectFetch;
use crate::seqdb::SeqDb;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `database::FormatBatches`)
/// What decides which subjects the run alone of a format loads, and where: two formats of a call
/// whose values are [`AloneReads::alike`] make the same loads, so the texts of the one's are the
/// other's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AloneReads {
    /// The format as its batches' prefetch asks it.
    pub(crate) batches: PrefetchFormat,
    /// How its reports read the copies of one record.
    pub(crate) copies: CopyReads,
}

impl AloneReads {
    /// Of a format of a program whose reports all read each copy of a record (BLASTN, TBLASTN).
    pub(crate) fn of_each_copy(batches: PrefetchFormat) -> Self {
        AloneReads {
            batches,
            copies: CopyReads::Each,
        }
    }

    /// Whether the runs alone of the two formats make the same loads at the limit `limit`: their
    /// batches prefetch alike and they read the copies of a record alike.
    pub(crate) fn alike(self, other: AloneReads, limit: Option<i32>) -> bool {
        self.batches.batches_as(other.batches, limit) && self.copies == other.copies
    }

    /// The run of its own, by the format's index in the call, of each of the call's formats
    /// `formats` (in order) that reads otherwise than the first; `None` for the others. A format
    /// that is given one writes none of the texts of the first format's reads, but those of its
    /// own run's (`report::diag_log::Posts::other_answer`, `write_own`, `led_by`). The one owner
    /// of that for the programs whose formats each are a throw answer of their own (BLASTN,
    /// BLASTX, TBLASTN and TBLASTX). A call of one format asks no environment.
    pub(crate) fn own_runs(
        formats: impl ExactSizeIterator<Item = AloneReads>,
    ) -> Vec<Option<usize>> {
        if formats.len() < 2 {
            return vec![None; formats.len()];
        }
        let limit = prefetch_seqs_limit();
        let mut first = None;
        formats
            .enumerate()
            .map(|(index, format)| {
                let first = *first.get_or_insert(format);
                (!format.alike(first, limit)).then_some(index)
            })
            .collect()
    }
}

/// What the rows of a format's report read beside what [`AloneReads`] says: which of them fetch
/// their subject where the batch's prefetch is off, and which look its taxids up themselves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RowReads {
    pub(crate) fetch: SubjectFetch,
    pub(crate) lookups: RowLookups,
}

/// The runs alone of the call's later formats that read the subjects otherwise than its first
/// format, across the call's batches: the one owner of them for the programs whose formats each
/// are an answer of their own (the program gives the reads of a batch,
/// [`OtherAnswerRuns::read_batch`]).
pub(crate) struct OtherAnswerRuns(Vec<OwnRun>);

/// The run of its own of the format of this index in the call.
struct OwnRun {
    format: usize,
    /// Its batches prefetch by the other answer of `s_PreFetchSeqs` than the first format's. Else
    /// it differs only in which copies and rows are read, which shows in the texts of the taxonomy
    /// database and of the UTF8String headers alone.
    other_batches: bool,
}

impl OtherAnswerRuns {
    /// Of the call's formats `formats`, in order. A later format whose rows look taxids up always
    /// has a run of its own: the first lookup of a run writes the texts of opening the taxonomy
    /// database, which a format before it in the call would have taken. So has each other format
    /// behind a first one whose rows do: they open the database for its rows, not at a load. A call of one format asks
    /// no environment and allocates nothing.
    pub(crate) fn new(formats: impl ExactSizeIterator<Item = (AloneReads, RowReads)>) -> Self {
        if formats.len() < 2 {
            return Self(Vec::new());
        }
        let limit = prefetch_seqs_limit();
        let mut first = None;
        let own = formats.enumerate().filter_map(|(format, (alone, rows))| {
            let (first, first_rows) = *first.get_or_insert((alone, rows));
            let reads_as_first =
                alone.alike(first, limit) && rows == first_rows && rows.lookups == RowLookups::None;
            (format > 0 && !reads_as_first).then(|| OwnRun {
                format,
                other_batches: !alone.batches.batches_as(first.batches, limit),
            })
        });
        Self(own.collect())
    }

    /// Whether every format of the call reads as the first.
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The run of its own of the format `format` of the call, by that index; `None`: its texts are
    /// those of the first format's reads.
    pub(crate) fn own_run(&self, format: usize) -> Option<usize> {
        (self.0.iter())
            .any(|own| own.format == format)
            .then_some(format)
    }

    /// The texts of the reads of a query batch (the searched queries `span`) that each run alone
    /// makes ([`OtherAnswerRuns::reads_of_batch`]), to `warnings`, the posts of the batch's
    /// queries; `posts` models the reads of the format of an index, by query of the batch.
    pub(crate) fn read_batch(
        &self,
        run: (&SeqDb, &TaxdbRun),
        span: &Range<usize>,
        formats: &mut [crate::api::local_blast::FormatOutput<'_>],
        warnings: &mut [Posts],
        posts: impl FnMut(usize) -> Result<Vec<Posts>>,
    ) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        let mut refusals: Vec<_> = (formats.iter_mut())
            .map(|format| &mut format.refusal)
            .collect();
        for (format, posts) in self.reads_of_batch(run, span, &mut refusals, posts)? {
            for (query, own_posts) in warnings.iter_mut().zip(&posts) {
                query.other_answer(format, own_posts);
            }
        }
        Ok(())
    }

    /// What `reads` gives of a query batch (the searched queries `span`) for the format of an
    /// index, in the state of each run alone ([`TaxdbRun::as_answer_run`]), with that index; no
    /// entry for a run that is left out. A run that stops there refuses its format as alone
    /// (`refusals`, by format; `FormatRefusal::check`): the error, where it fails the call.
    ///
    /// NCBI writes some texts once per process, so a run is followed from the first batch. One
    /// that prefetches as the first format does is left out while no read of the call can write a
    /// text ([`TaxdbRun::reads_are_silent`]): it leaves no state then that a later batch asks.
    pub(crate) fn reads_of_batch<T>(
        &self,
        (db, run): (&SeqDb, &TaxdbRun),
        span: &Range<usize>,
        refusals: &mut [&mut crate::api::local_blast::FormatRefusal],
        mut reads: impl FnMut(usize) -> Result<T>,
    ) -> Result<Vec<(usize, T)>> {
        let mut silent = None;
        let mut read = Vec::new();
        for own in &self.0 {
            if refusals[own.format].refused()
                || !own.other_batches && *silent.get_or_insert_with(|| run.reads_are_silent(db))
            {
                continue;
            }
            match run.as_answer_run(db, own.format, || reads(own.format)) {
                Ok(of_format) => read.push((own.format, of_format)),
                Err(error) => {
                    let (Ok((_, error)) | Err(error)) = batch_loads_failure(span.clone(), error);
                    refusals[own.format].check(Err(error))?;
                }
            }
        }
        Ok(read)
    }
}

#[cfg(test)]
#[path = "format_runs_tests.rs"]
mod tests;
