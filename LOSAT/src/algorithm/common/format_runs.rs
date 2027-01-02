//! How each format of a call that writes several reads the subjects in its run alone, a process of
//! its own in NCBI, and which formats so need a model of that run beside the call's, which is that
//! of its first format.

use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::database::{
    batch_loads_failure, prefetch_seqs_limit, CopyReads, PrefetchFormat, RowLookups, TaxdbRun,
    XmlCuts,
};
use crate::blastinput::app::ReportFormat;
use crate::report::diag_log::Posts;
use crate::report::pairwise::PairwiseView;
use crate::report::tabular::{SubjectFetch, TabularSpec};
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
}

/// What the rows of a format's report read beside what [`AloneReads`] says.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RowReads {
    /// Which of them fetch their subject where the batch's prefetch is off.
    pub(crate) fetch: SubjectFetch,
    /// Which look its taxids up themselves.
    pub(crate) lookups: RowLookups,
    /// Whether the report is outfmt 0 to 4, which `-sorthits` sorts before it joins the copies of a
    /// record into hits: two copies that another report shows as two hits can be one here, whose
    /// one read is that of the copy that names it. These five read alike: they differ in
    /// `-sorthsps` alone, which moves no hit.
    pub(crate) pairwise: bool,
}

impl RowReads {
    /// Of the report `report`, whose rows fetch their subject by `fetch`; `table`: the fields of a
    /// tabular report with a field list.
    pub(crate) fn of(
        report: Option<ReportFormat>,
        table: Option<&TabularSpec>,
        fetch: SubjectFetch,
    ) -> Self {
        RowReads {
            fetch,
            lookups: RowLookups::of_format(report, table),
            pairwise: report.and_then(PairwiseView::of).is_some(),
        }
    }
}

/// The runs alone of the call's later formats that read the subjects otherwise than its first
/// format, across the call's batches: the one owner of which formats have one and of when it may be
/// left out ([`OwnRuns::can_write`]), for every program. The program gives the reads of a
/// batch ([`OwnRuns::read_batch`]); BLASTP, whose reports are prepared for all batches at
/// once, goes through the runs itself ([`OwnRuns::each`]). Such a format writes none of the
/// texts of the first format's reads, but those of its own run's
/// (`report::diag_log::Posts::own_run`, `write_own`, `led_by`).
pub(crate) struct OwnRuns {
    runs: Vec<OwnRun>,
    /// Another text can come of the call's reads ([`OwnRuns::followed_where`]).
    other_texts: bool,
}

/// The run of its own of a later format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct OwnRun {
    /// The index of the format in the call.
    pub(crate) format: usize,
    /// Its batches prefetch by the other answer of `s_PreFetchSeqs` than the first format's. Else
    /// it differs only in which copies and rows are read, which shows in the texts that the reads
    /// write alone.
    pub(crate) other_batches: bool,
}

impl OwnRuns {
    /// Of the call's formats `formats`, in order. A later format whose rows look taxids up always
    /// has a run of its own: the first lookup of a run writes the texts of opening the taxonomy
    /// database, which a format before it in the call would have taken. So has each other format
    /// behind a first one whose rows do: they open the database for its rows, not at a load. A call
    /// of one format asks no environment and allocates nothing.
    pub(crate) fn new(formats: impl ExactSizeIterator<Item = (AloneReads, RowReads)>) -> Self {
        Self::at(prefetch_seqs_limit, formats)
    }

    /// [`OwnRuns::new`] at the limit that `limit` gives.
    pub(crate) fn at(
        limit: impl FnOnce() -> Option<i32>,
        formats: impl ExactSizeIterator<Item = (AloneReads, RowReads)>,
    ) -> Self {
        if formats.len() < 2 {
            return Self {
                runs: Vec::new(),
                other_texts: false,
            };
        }
        let limit = limit();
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
        Self {
            runs: own.collect(),
            other_texts: false,
        }
    }

    /// These runs, each followed in every batch where `texts`: the program's reads can write a
    /// text that is neither of the taxonomy database nor of a UTF8String header (the warning of a
    /// prefetch that fails at a hit, the lines of an RPS search's id lists).
    pub(crate) fn followed_where(mut self, texts: bool) -> Self {
        self.other_texts |= texts;
        self
    }

    /// Whether every format of the call reads as the first.
    pub(crate) fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    /// The runs, in the order of their formats.
    pub(crate) fn each(&self) -> impl Iterator<Item = OwnRun> + '_ {
        self.runs.iter().copied()
    }

    /// Whether a read of the call can write a text. While none can, a run whose batches prefetch
    /// as the first format's do is left out: it leaves no state then that a later batch asks.
    pub(crate) fn can_write(&self, (db, run): (&SeqDb, &TaxdbRun)) -> bool {
        self.other_texts || !run.reads_are_silent(db)
    }

    /// The run of its own of the format `format` of the call, by that index; `None`: its texts are
    /// those of the first format's reads.
    pub(crate) fn own_run(&self, format: usize) -> Option<usize> {
        (self.runs.iter())
            .any(|own| own.format == format)
            .then_some(format)
    }

    /// The texts of the reads of a query batch (the searched queries `span`) that each run alone
    /// makes ([`OwnRuns::reads_of_batch`]), to `warnings`, the posts of the batch's
    /// queries; `posts` models the reads of the format of an index, by query of the batch. A
    /// report that NCBI's XML stream cuts before its hits loads nothing, so the model leaves out
    /// the reads one by one of the queries that the format's [`XmlCuts`] name: of outfmt 5, those
    /// of which `cut` says so (by query of the run, `query_batch::xml_report_cut`).
    pub(crate) fn read_batch(
        &self,
        run: (&SeqDb, &TaxdbRun),
        span: &Range<usize>,
        cut: &dyn Fn(usize) -> bool,
        formats: &mut [crate::api::local_blast::FormatOutput<'_>],
        warnings: &mut [Posts],
        mut posts: impl FnMut(usize, XmlCuts<'_>) -> Result<Vec<Posts>>,
    ) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        let (xml, mut refusals): (Vec<bool>, Vec<_>) = (formats.iter_mut())
            .map(|format| {
                let xml = format.report_format() == Some(ReportFormat::Xml);
                (xml, &mut format.refusal)
            })
            .unzip();
        let posts = |format: usize| posts(format, XmlCuts::of(xml[format], cut));
        for (format, posts) in self.reads_of_batch(run, span, &mut refusals, posts)? {
            for (query, own_posts) in warnings.iter_mut().zip(&posts) {
                query.own_run(format, own_posts);
            }
        }
        Ok(())
    }

    /// What `reads` gives of a query batch (the searched queries `span`) for the format of an
    /// index, in the state of each run alone ([`TaxdbRun::as_own_run`]), with that index; no
    /// entry for a run that is left out. A run that stops there refuses its format as alone
    /// (`refusals`, by format; `FormatRefusal::check`): the error, where it fails the call.
    ///
    /// NCBI writes some texts once per process, so a run is followed from the first batch, but for
    /// those that [`OwnRuns::can_write`] leaves out.
    pub(crate) fn reads_of_batch<T>(
        &self,
        (db, run): (&SeqDb, &TaxdbRun),
        span: &Range<usize>,
        refusals: &mut [&mut crate::api::local_blast::FormatRefusal],
        mut reads: impl FnMut(usize) -> Result<T>,
    ) -> Result<Vec<(usize, T)>> {
        let can_write = std::cell::LazyCell::new(|| self.can_write((db, run)));
        let mut read = Vec::new();
        for own in &self.runs {
            if refusals[own.format].refused() || !(own.other_batches || *can_write) {
                continue;
            }
            match run.as_own_run(db, own.format, || reads(own.format)) {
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

/// What the XML2 and JSON formats of a call show of the taxonomy database (`T`: a program's
/// taxids and names of the reported sequences, with the texts of their lookups). Where no read of
/// the call can write a text ([`TaxdbRun::reads_are_silent`]) the formats show the same, so the
/// first reads it for all; else each reads it in its own run.
pub(crate) struct HitTaxa<T>(Option<Arc<T>>);

impl<T> Default for HitTaxa<T> {
    fn default() -> Self {
        HitTaxa(None)
    }
}

impl<T> HitTaxa<T> {
    /// That of the next such format, which `read` reads where it is its own. The first format
    /// asks nothing of `run`.
    pub(crate) fn read(
        &mut self,
        (db, run): (&SeqDb, &TaxdbRun),
        read: impl FnOnce() -> Result<T>,
    ) -> Result<Arc<T>> {
        if let Some(taxa) = self.0.as_ref().filter(|_| run.reads_are_silent(db)) {
            return Ok(Arc::clone(taxa));
        }
        let taxa = Arc::new(read()?);
        self.0 = Some(Arc::clone(&taxa));
        Ok(taxa)
    }
}

#[cfg(test)]
#[path = "format_runs_tests.rs"]
mod tests;
