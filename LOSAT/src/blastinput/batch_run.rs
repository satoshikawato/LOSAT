//! The one loop over a run's query batches, as NCBI's applications run it (`BatchRun`).
//!
//! NCBI's application writes its prolog, then, batch by batch, reads the batch, writes its search
//! strategy request, sets up and runs its search and writes its reports, and after the last batch
//! writes its epilog. An exception anywhere in that loop leaves it at once: the reports of the
//! batches before are in the stream, the epilog is skipped, and the application's `CATCH_ALL`
//! reports the error. Which batch an error belongs to is decided by where the loop is when it is
//! raised, not by the error. A program runs its batches here (`BatchProgram`), so that it raises
//! plain errors and the loop writes what NCBI wrote before them.
//!
//! The parts of a program that NCBI makes before the prolog (its options, the database or the
//! subjects, the formatter, the batch size) are made by the caller before the loop: an error there
//! comes before the run's first byte, as in NCBI.
//!
//! A program may search several batches as one unit (one lookup table, one scan of the database)
//! and several units side by side (`UnitPlan`): the loop commits the batches strictly in the run's
//! order, and a batch's posts and report are written only after every batch before it is written,
//! so what is written is always a prefix of what NCBI writes, and NCBI's writes at the point where
//! the run stops.

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-304
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-318
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:167-260
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:135-176

// No program runs its batches here yet: each program's loop moves onto it in a change of its own,
// and the tests (`batch_run_tests.rs`) run it with fake programs until then.
#![cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "no program runs its batches through the one batch loop yet"
    )
)]

use std::collections::VecDeque;

use anyhow::Result;

use crate::report::archive::ArchiveHandle;
use crate::report::diag_log::Posts;
use crate::utils::threading::SearchPool;

/// What the loop and the program write to while the loop runs: the program's report sink `R`
/// (the command line's report stream, `report::ostream::ReportStream`, as a
/// `report::ostream::ReportWrite`; a call's formats) and the run's diagnostics, with the BLAST
/// archive that saves them as messages. It holds no bytes of its own: the order of the report and
/// standard error on the command line is the report stream's (standard error is tied to standard
/// output, `report::ostream::tie_standard_output`).
pub(crate) struct Emit<'e, R: ?Sized> {
    report: &'e mut R,
    diagnostics: &'e mut dyn std::io::Write,
    archive: Option<&'e ArchiveHandle>,
}

impl<'e, R: ?Sized> Emit<'e, R> {
    /// The report sink `report`, the diagnostics `diagnostics` and the BLAST archive `archive`
    /// that saves the posts (outfmt 11).
    pub(crate) fn new(
        report: &'e mut R,
        diagnostics: &'e mut dyn std::io::Write,
        archive: Option<&'e ArchiveHandle>,
    ) -> Self {
        Emit {
            report,
            diagnostics,
            archive,
        }
    }

    /// The program's report sink.
    pub(crate) fn report(&mut self) -> &mut R {
        self.report
    }

    /// The run's diagnostics (standard error on the command line).
    pub(crate) fn diagnostics(&mut self) -> &mut dyn std::io::Write {
        &mut *self.diagnostics
    }

    /// Writes `posts` to the diagnostics (`Posts::write`: a whole post is also saved as a message
    /// of the archive; a search strategy request mark releases its request).
    pub(crate) fn posts(&mut self, posts: &Posts) -> std::io::Result<()> {
        posts.write(&mut *self.diagnostics, self.archive)
    }

    /// `posts`, written where the run waits before a batch's search
    /// (`report::ostream::before_wait`: NCBI's writes of the report so far are made).
    fn before_wait(&mut self, posts: &Posts) -> std::io::Result<()> {
        crate::report::ostream::before_wait(posts, &mut *self.diagnostics, self.archive)
    }
}

/// A batch's place in the loop, which the program's stages get with the batch: its ordinal among
/// the run's batches, and the posts that NCBI makes for it after the reader's messages (its
/// search strategy request's, the set-up's, the search's: the titles that its Seq-aligns read,
/// its prefetch's loads) that the program has not written. A stage that raises an error adds the
/// posts NCBI made before it here and returns the error as it is; the loop writes these posts
/// at its next write for the batch: before the set-up and before the search where every batch
/// before is written, else before the batch's report, after it, or before the error.
#[derive(Debug)]
pub(crate) struct BatchCx {
    index: usize,
    posts: Posts,
}

impl BatchCx {
    fn new(index: usize) -> Self {
        BatchCx {
            index,
            posts: Posts::new(),
        }
    }

    /// The batch's ordinal among the run's batches (0 for the first).
    pub(crate) fn index(&self) -> usize {
        self.index
    }

    /// The batch's posts not yet written.
    pub(crate) fn posts(&mut self) -> &mut Posts {
        &mut self.posts
    }

    fn take_posts(&mut self) -> Posts {
        std::mem::take(&mut self.posts)
    }
}

/// A batch that the reader read (NCBI's `GetNextSeqBatch`), with the reader's messages of its
/// records (the records' warnings, the records skipped), which NCBI posts as it reads them.
pub(crate) struct Read<B> {
    pub(crate) batch: B,
    pub(crate) posts: Posts,
}

/// The reader's error while it reads a batch (a reader error other than the end of the input,
/// blast_input.cpp:147-151), with the messages of the records it read for the batch before it:
/// the run stops there, after the reports of the batches before.
pub(crate) struct ReadFailure {
    pub(crate) posts: Posts,
    pub(crate) error: anyhow::Error,
}

/// What the batch source gives for one read: the next batch, `None` at the input's end (NCBI's
/// `CBlastInput::End`), or the reader's error.
pub(crate) type ReadResult<B> = std::result::Result<Option<Read<B>>, ReadFailure>;

/// The result of a unit's search (`BatchProgram::search`): the results of its batches from its
/// first, in order, and the error of the batch after them, if any. The batch that fails is the
/// first without a result: a stage that searches the unit's batches together (one scan of the
/// database) and fails gives no result (the unit's first batch fails, as NCBI's search of each
/// batch meets the error in its first batch's scan); a stage of one batch (its traceback, its
/// titles) gives the results of the batches before it.
pub(crate) struct Searched<F> {
    found: Vec<F>,
    error: Option<anyhow::Error>,
}

impl<F> Searched<F> {
    /// The results of every batch of the unit.
    pub(crate) fn all(found: Vec<F>) -> Self {
        Searched { found, error: None }
    }

    /// The results `found` of the unit's batches before the one that fails with `error`.
    pub(crate) fn stopped(found: Vec<F>, error: anyhow::Error) -> Self {
        Searched {
            found,
            error: Some(error),
        }
    }
}

/// One unit of batches that a program searches as one (`BatchProgram::search`): its batches, in
/// the run's order, and their places in the loop (`BatchCx`), one for each.
pub(crate) struct Unit<'u, B> {
    pub(crate) batches: &'u [B],
    pub(crate) cx: &'u mut [BatchCx],
}

/// How a program groups its searches.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct UnitPlan {
    /// The units read, set up and searched before the first of them is committed (at least 1):
    /// with 1 each unit is read after the unit before is committed, NCBI's order. The units of
    /// one window are searched by `BatchProgram::search_units` (side by side with
    /// `side_by_side`); their posts and reports are written in the run's order after all of them
    /// are searched, and a failing unit drops the units after it.
    pub(crate) window: usize,
}

impl Default for UnitPlan {
    fn default() -> Self {
        UnitPlan { window: 1 }
    }
}

/// What one step of the loop committed (`BatchRun::step`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Committed {
    /// The prolog (`PrintProlog`).
    Prolog,
    /// The posts and the reports of the batch of this ordinal.
    Batch(usize),
    /// The epilog (`PrintEpilog`), after the last batch.
    Epilog,
}

/// A program as the batch loop runs it: NCBI's stages of one batch, each of which may fail with
/// a plain error (the loop decides what is written before it).
pub(crate) trait BatchProgram {
    /// One batch: its records, their place in the input, their scope.
    type Batch;
    /// A batch's search result (hit lists, masks, statistics), which its report takes.
    type Found;
    /// The report sink that `Emit` lends to the program's writers.
    type Sink: ?Sized;

    /// NCBI's `PrintProlog`, before the first batch is read (blastp_app.cpp:253); nothing for a
    /// format whose head is written with the first report (the program writes it in the report
    /// of the batch whose ordinal is 0).
    fn prolog(&mut self, out: &mut Emit<'_, Self::Sink>) -> Result<()>;

    /// The size of the next batch read, in letters (`CBlastInput::SetBatchSize`), asked before
    /// each read: the run's batch size, or BLASTN's mixer's size from the batch before's
    /// extensions (blastn_app.cpp:261-300), which the program has from that batch's report.
    fn next_size(&mut self) -> u32;

    /// NCBI's `SaveSearchStrategy` of the batch (blastp_app.cpp:262): its request's posts
    /// (`Posts::request`) go to `cx`.
    fn request(&mut self, cx: &mut BatchCx, batch: &Self::Batch) -> Result<()>;

    /// The set-up of the batch's search (`CLocalBlast`'s construction and its checks of the batch,
    /// blastp_app.cpp:274; local_blast.cpp:167-177), in NCBI's order.
    fn setup(&mut self, cx: &mut BatchCx, batch: &Self::Batch) -> Result<()>;

    /// The search of a unit of batches (`CLocalBlast::Run`, blastp_app.cpp:276), `unit` and its
    /// places `cx`, one for each batch; threads from `pool`.
    fn search(
        &self,
        unit: &[Self::Batch],
        cx: &mut [BatchCx],
        pool: &SearchPool<'_>,
    ) -> Searched<Self::Found>;

    /// The batch's reports (the prefetch of its sequences and `PrintOneResultSet` of each of its
    /// queries, blastp_app.cpp:284-287), written after every batch before it.
    fn report(
        &mut self,
        cx: &mut BatchCx,
        batch: &Self::Batch,
        found: Self::Found,
        out: &mut Emit<'_, Self::Sink>,
    ) -> Result<()>;

    /// NCBI's `PrintEpilog`, after the last batch (blastp_app.cpp:295).
    fn epilog(&mut self, out: &mut Emit<'_, Self::Sink>) -> Result<()>;

    /// How the program groups its searches: one batch per unit, one unit at a time, by default.
    fn units(&self) -> UnitPlan {
        UnitPlan::default()
    }

    /// Whether the unit whose batches are `unit` takes another batch, asked before a batch is
    /// read for it: a unit that takes none reads no batch ahead.
    fn unit_open(&self, _unit: &[Self::Batch]) -> bool {
        false
    }

    /// Whether `next`, read for the open unit `unit`, joins it; else it starts the next unit.
    fn joins(&self, _unit: &[Self::Batch], _next: &Self::Batch) -> bool {
        true
    }

    /// The searches of one window's units (`UnitPlan::window`), in order, one result for each:
    /// one after another by default; a program that searches its units side by side returns
    /// `side_by_side(self, units, pool)`.
    fn search_units(
        &self,
        units: &mut [Unit<'_, Self::Batch>],
        pool: &SearchPool<'_>,
    ) -> Vec<Searched<Self::Found>> {
        units
            .iter_mut()
            .map(|unit| self.search(unit.batches, &mut *unit.cx, pool))
            .collect()
    }
}

/// The searches of the units `units` side by side on the threads of `pool` (one after another
/// without a pool of threads), for `BatchProgram::search_units`; each search gets `pool`.
pub(crate) fn side_by_side<P>(
    program: &P,
    units: &mut [Unit<'_, P::Batch>],
    pool: &SearchPool<'_>,
) -> Vec<Searched<P::Found>>
where
    P: BatchProgram + Sync + ?Sized,
    P::Batch: Sync,
    P::Found: Send,
{
    #[cfg(feature = "parallel")]
    if pool.enabled() && units.len() > 1 {
        use rayon::prelude::*;
        return pool.install(|| {
            units
                .par_iter_mut()
                .map(|unit| program.search(unit.batches, &mut *unit.cx, pool))
                .collect()
        });
    }
    units
        .iter_mut()
        .map(|unit| program.search(unit.batches, &mut *unit.cx, pool))
        .collect()
}

/// Where the loop is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Phase {
    Prolog,
    Batches,
    Ended,
}

/// A batch waiting for its commit, in the run's order.
enum Entry<B, F> {
    /// A batch searched: the reader's messages (`start`, empty once written) and its posts not
    /// yet written, then its report.
    Report {
        batch: B,
        cx: BatchCx,
        start: Posts,
        found: F,
    },
    /// The batch at which the run stops: the posts NCBI made for it that are not yet written,
    /// then the error.
    Stop {
        cx: BatchCx,
        start: Posts,
        error: anyhow::Error,
    },
}

/// The batches of one unit as they are placed (read, requested, set up).
struct Placed<B> {
    batches: Vec<B>,
    cx: Vec<BatchCx>,
    starts: Vec<Posts>,
}

impl<B> Placed<B> {
    fn new() -> Self {
        Placed {
            batches: Vec::new(),
            cx: Vec::new(),
            starts: Vec::new(),
        }
    }
}

/// What placing a batch gave: the batch, ready for its unit's search, or its stop.
enum Placing<B, F> {
    Placed(B, BatchCx, Posts),
    Stopped(Entry<B, F>),
}

/// The batch loop of a run of `program`, reading its batches from `source` (the size of the next
/// batch in letters, `BatchProgram::next_size`, to the batch read) and searching with `pool`: a
/// state machine whose `step` commits one thing at a time (the command line runs it to its end,
/// `run`; the library hands each batch's reports over as it is committed).
pub(crate) struct BatchRun<'r, P: BatchProgram + ?Sized, S> {
    program: &'r mut P,
    source: S,
    pool: &'r SearchPool<'r>,
    phase: Phase,
    /// The batches searched (or the one stopped) not yet committed, in the run's order.
    queue: VecDeque<Entry<P::Batch, P::Found>>,
    /// A batch read that did not join its unit (`BatchProgram::joins`), with its ordinal: the
    /// first batch of the next window.
    held: Option<(usize, Read<P::Batch>)>,
    /// The batches read so far.
    read: usize,
    /// Whether the source ended (its end or its error): it is not read again.
    source_ended: bool,
}

impl<'r, P, S> BatchRun<'r, P, S>
where
    P: BatchProgram + ?Sized,
    S: FnMut(u32) -> ReadResult<P::Batch>,
{
    /// The loop of `program` over the batches of `source`, before its prolog.
    pub(crate) fn new(program: &'r mut P, source: S, pool: &'r SearchPool<'r>) -> Self {
        BatchRun {
            program,
            source,
            pool,
            phase: Phase::Prolog,
            queue: VecDeque::new(),
            held: None,
            read: 0,
            source_ended: false,
        }
    }

    /// Commits the next thing of the run to `out`: the prolog, a batch's posts and reports, or
    /// the epilog after the last batch. An error ends the run there, after what NCBI wrote before
    /// it (the reports of the batches before, the failing batch's posts) and without the epilog:
    /// that step gives the error, as it was raised, and the next ones `None`. `None` once the run
    /// has ended.
    pub(crate) fn step(&mut self, out: &mut Emit<'_, P::Sink>) -> Option<Result<Committed>> {
        let result = match self.phase {
            Phase::Ended => return None,
            Phase::Prolog => {
                self.phase = Phase::Batches;
                self.program.prolog(out).map(|()| Committed::Prolog)
            }
            Phase::Batches => match self.next_entry(out) {
                Ok(Some(entry)) => self.commit(entry, out),
                Ok(None) => {
                    self.phase = Phase::Ended;
                    self.program.epilog(out).map(|()| Committed::Epilog)
                }
                Err(error) => Err(error),
            },
        };
        if result.is_err() {
            self.phase = Phase::Ended;
            self.queue.clear();
            self.held = None;
        }
        Some(result)
    }

    /// The next batch to commit, searching the next window when none waits; `None` after the
    /// last batch. A write of the loop that fails ends the run with its error.
    fn next_entry(
        &mut self,
        out: &mut Emit<'_, P::Sink>,
    ) -> Result<Option<Entry<P::Batch, P::Found>>> {
        if self.queue.is_empty() {
            self.fill(out)?;
        }
        Ok(self.queue.pop_front())
    }

    /// The next read: the batch held, the source's next batch with its ordinal, or the stop of its
    /// error; `None` at the source's end.
    fn next_read(
        &mut self,
    ) -> Option<std::result::Result<(usize, Read<P::Batch>), Entry<P::Batch, P::Found>>> {
        if let Some(held) = self.held.take() {
            return Some(Ok(held));
        }
        if self.source_ended {
            return None;
        }
        let index = self.read;
        let size = self.program.next_size();
        match (self.source)(size) {
            Ok(Some(read)) => {
                self.read += 1;
                Some(Ok((index, read)))
            }
            Ok(None) => {
                self.source_ended = true;
                None
            }
            Err(ReadFailure { posts, error }) => {
                self.source_ended = true;
                Some(Err(Entry::Stop {
                    cx: BatchCx::new(index),
                    start: posts,
                    error,
                }))
            }
        }
    }

    /// Reads, places and searches the next window of units (`UnitPlan::window`) and queues its
    /// batches in the run's order, up to the first that fails.
    fn fill(&mut self, out: &mut Emit<'_, P::Sink>) -> Result<()> {
        let window = self.program.units().window.max(1);
        let mut units: Vec<Placed<P::Batch>> = Vec::new();
        let mut stop = None;
        while units.len() < window && stop.is_none() {
            let mut unit = Placed::new();
            while unit.batches.is_empty() || self.program.unit_open(&unit.batches) {
                let (index, read) = match self.next_read() {
                    None => break,
                    Some(Ok(read)) => read,
                    Some(Err(entry)) => {
                        stop = Some(entry);
                        break;
                    }
                };
                if !unit.batches.is_empty() && !self.program.joins(&unit.batches, &read.batch) {
                    self.held = Some((index, read));
                    break;
                }
                // The window's first batch follows committed batches only: its writes are made
                // as NCBI makes them.
                let first = units.is_empty() && unit.batches.is_empty();
                match self.place(index, read, first, out)? {
                    Placing::Placed(batch, cx, start) => {
                        unit.batches.push(batch);
                        unit.cx.push(cx);
                        unit.starts.push(start);
                    }
                    Placing::Stopped(entry) => {
                        stop = Some(entry);
                        break;
                    }
                }
            }
            if unit.batches.is_empty() {
                break;
            }
            units.push(unit);
            if self.held.is_none() && self.source_ended {
                break;
            }
        }
        if !units.is_empty() {
            if let Some(failed) = self.search(units) {
                stop = Some(failed);
            }
        }
        self.queue.extend(stop);
        Ok(())
    }

    /// The batch `read` of ordinal `index`: its search strategy request and its set-up. Where it
    /// is the window's first batch (`first`), NCBI's writes are made as NCBI makes them: the
    /// reader's messages and the request's posts before the set-up, the set-up's posts where the
    /// run waits for the search. A write that fails is the run's error.
    fn place(
        &mut self,
        index: usize,
        read: Read<P::Batch>,
        first: bool,
        out: &mut Emit<'_, P::Sink>,
    ) -> Result<Placing<P::Batch, P::Found>> {
        let Read { batch, posts } = read;
        let mut start = posts;
        let mut cx = BatchCx::new(index);
        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
        if let Err(error) = self.program.request(&mut cx, &batch) {
            return Ok(Placing::Stopped(Entry::Stop { cx, start, error }));
        }
        if first {
            out.posts(&std::mem::take(&mut start))?;
            out.posts(&cx.take_posts())?;
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:274-276
        if let Err(error) = self.program.setup(&mut cx, &batch) {
            return Ok(Placing::Stopped(Entry::Stop { cx, start, error }));
        }
        if first {
            out.before_wait(&cx.take_posts())?;
        }
        Ok(Placing::Placed(batch, cx, start))
    }

    /// Searches the window's units `units` and queues their batches in the run's order: those
    /// with a result, then the first that fails (returned, dropping the batches and units after
    /// it).
    fn search(&mut self, mut units: Vec<Placed<P::Batch>>) -> Option<Entry<P::Batch, P::Found>> {
        let searched = {
            let mut work: Vec<Unit<'_, P::Batch>> = units
                .iter_mut()
                .map(|unit| Unit {
                    batches: &unit.batches,
                    cx: &mut unit.cx,
                })
                .collect();
            self.program.search_units(&mut work, self.pool)
        };
        let count = searched.len();
        let mut searched = searched.into_iter();
        for unit in units {
            let length = unit.batches.len();
            let (found, error) = match searched.next() {
                Some(Searched { found, error }) if found.len() <= length => (found, error),
                result => (
                    Vec::new(),
                    Some(anyhow::anyhow!(
                        "LOSAT internal error: the search of a window gave {count} unit results \
                         ({} for a unit of {length} query batches)",
                        result.map_or(0, |result| result.found.len()),
                    )),
                ),
            };
            let done = found.len();
            let error = match error {
                None if done < length => Some(anyhow::anyhow!(
                    "LOSAT internal error: the search of a unit of {length} query batches gave \
                     {done} results and no error"
                )),
                error => error,
            };
            let mut batches = unit.batches.into_iter();
            let mut cxs = unit.cx.into_iter();
            let mut starts = unit.starts.into_iter();
            for found in found {
                if let (Some(batch), Some(cx), Some(start)) =
                    (batches.next(), cxs.next(), starts.next())
                {
                    self.queue.push_back(Entry::Report {
                        batch,
                        cx,
                        start,
                        found,
                    });
                }
            }
            if let Some(error) = error {
                if let (Some(cx), Some(start)) = (cxs.next(), starts.next()) {
                    return Some(Entry::Stop { cx, start, error });
                }
            }
        }
        None
    }

    /// Commits `entry`: the batch's posts not yet written, then its report, or the error at which
    /// the run stops.
    fn commit(
        &mut self,
        entry: Entry<P::Batch, P::Found>,
        out: &mut Emit<'_, P::Sink>,
    ) -> Result<Committed> {
        match entry {
            Entry::Report {
                batch,
                mut cx,
                start,
                found,
            } => {
                out.posts(&start)?;
                out.posts(&cx.take_posts())?;
                // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-287
                let reported = self.program.report(&mut cx, &batch, found, out);
                out.posts(&cx.take_posts())?;
                reported.map(|()| Committed::Batch(cx.index))
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:304
            Entry::Stop {
                mut cx,
                start,
                error,
            } => {
                out.posts(&start)?;
                out.posts(&cx.take_posts())?;
                Err(error)
            }
        }
    }
}

/// Runs the batch loop of `program` over `source` to its end (the command line): every step of
/// `BatchRun::step`, stopping at the first error.
pub(crate) fn run<P, S>(
    program: &mut P,
    source: S,
    pool: &SearchPool<'_>,
    out: &mut Emit<'_, P::Sink>,
) -> Result<()>
where
    P: BatchProgram + ?Sized,
    S: FnMut(u32) -> ReadResult<P::Batch>,
{
    let mut batches = BatchRun::new(program, source, pool);
    while let Some(result) = batches.step(out) {
        result?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "batch_run_tests.rs"]
mod tests;
