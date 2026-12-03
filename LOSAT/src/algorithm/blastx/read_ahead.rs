//! The reading of a run's query batches beside its searches (`native::run_query_batches` on a
//! pool of 2+ threads): the reader's events (`ReadEvent`) in its order, read ahead by a thread of
//! their own from the command line's query file or `cin`, or read in place from records in memory.
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
// NCBI's loop reads a batch, searches it and prints it, then reads the next one on the same
// thread. No NCBI counterpart for the thread: the batches read ahead are searched side by side
// (the pooled loop's scheduling), while what is written, and where the run waits for its input
// (`ostream::before_read`), stay in NCBI's order: the loop makes each wait where it takes its
// `ReadEvent::Wait`, after every batch before it is written.
use anyhow::Result;
use std::collections::VecDeque;
use std::sync::mpsc;

use super::input::FastaRecord;
use super::native::QueryReader;
use crate::blastinput::batch_reader::NextBatch;

/// What the reader of a run's query batches gives, in its order.
pub(super) enum ReadEvent {
    /// The bytes of a message of a record read (its warnings).
    Message(Vec<u8>),
    /// A reader batch, its records moved out of the reader, the units the reader's thread
    /// charged to its budget for it (`None` when read in place, which has no budget), and whether
    /// no batch follows it (`NextBatch::ends_reading`: the reader saw the input's end with it, and
    /// its `End` comes next). The split (`XUnit::split`) asserts in a debug build that it makes as
    /// many units as charged: with more charged than split, a release build's thread would run out
    /// of budget while the loop, below the bound, waits for its next batch (the run would hang);
    /// with fewer, it reads further ahead.
    Batch(Vec<FastaRecord>, Option<usize>, bool),
    /// The run waits here for its input before the next read (`ostream::before_read`, made by the
    /// loop where it takes this event). Where `cin` is tied to standard output
    /// (`ostream::cin_tied`), the wait can find `cin` bad and end the input there, so this event
    /// carries the reader copy taken before the next read (`Some(fork)`,
    /// `NextBatch::if_unreadable`) to read on in place while later events are dropped; elsewhere
    /// `before_read` only syncs the report (`None`, no copy taken).
    Wait(Option<Box<dyn NextBatch<FastaRecord> + Send>>),
    /// The reading ended (`Ok`), or failed with the reader's error.
    End(Result<()>),
    /// The reader's thread panicked: the loop raises the panic again.
    Panicked(Box<dyn std::any::Any + Send>),
}

/// Where the reader's events come from.
enum Source<'r> {
    /// The reader's thread, which reads while its budget of units lasts; it is sent the units the
    /// loop writes (`ReadAhead::written`).
    Thread(mpsc::Sender<usize>),
    /// Records in memory, read in place: no read waits.
    InPlace(&'r mut dyn NextBatch<FastaRecord>),
    /// The reader's copy taken where the run's wait found the input unreadable, read in place.
    Fork(Box<dyn NextBatch<FastaRecord> + Send>),
    /// The reading ended.
    Ended,
}

/// The units (`XUnit::split`) that the loop makes of a reader batch, counted by the function the
/// split uses (`query_setup::unit_ranges` with the run's `searches_batch_whole`): what a batch
/// read ahead takes of the reader's budget.
pub(super) type Units = Box<dyn Fn(&[FastaRecord]) -> usize + Send>;

/// The reader of a pooled run's query batches: it reads `(bound / 4).max(1)` units past the
/// loop's `bound` (one batch at a time: a batch of m units read at `bound + refill - 1` makes at
/// most `bound + refill + m - 1`), while `pending()` stays `unwritten < self.bound`, and
/// `written()` holds credits while `received_units - written_units > bound` and flushes them in a
/// burst once `written_units + bound >= received_units`. That keeps the next batch already
/// received when a write brings `in_flight` to the bound (avoiding steady-state `recv()` sleeps)
/// and wakes the reader thread once per refill burst (or once per multi-unit batch) instead of
/// after every single unit written. Its events come from `take` (read in place, at `ask`) and
/// from the loop's channel (`received`, read ahead by the thread, which the loop gives back the
/// units it writes, `written`).
pub(super) struct ReadAhead<'r> {
    source: Source<'r>,
    batch_size: usize,
    /// The units read and not written at which the reader stops reading.
    bound: usize,
    /// The events read in place and not yet taken.
    local: VecDeque<ReadEvent>,
    /// The answer of the run's wait before the first read (its prolog's flush), for a reader read
    /// in place.
    first: Option<bool>,
    /// Whether the thread has already delivered the batch with which the reader saw the input's
    /// end (`ReadEvent::Batch(_, _, true)`): only `ReadEvent::End` remains, so `pending()` is
    /// false and the loop helps the pool instead of sleeping in `recv()`.
    last_seen: bool,
    /// Total units received from the reader thread across `ReadEvent::Batch` events.
    received_units: usize,
    /// Total units written by the loop since this reader thread started.
    written_units: usize,
    /// Written units not yet sent as credits while `received_units` still keeps more than `bound`
    /// unwritten units (`written_units + bound < received_units`), avoiding reader-thread wakeups
    /// on every single unit written (both within a multi-unit `BATCH_SIZE` batch and across
    /// single-unit batches within the refill cushion).
    held_credits: usize,
}

impl<'r> ReadAhead<'r> {
    /// The reading of `reader` in batches of `batch_size` letters while fewer than `bound` units
    /// (`units` of each batch) are read and not written, whose first read's wait (made by the
    /// loop before) answered `first`. The command line's input is read by a thread of its own
    /// that sends its events to `events` (as `wrap` makes them the loop's messages); it is never
    /// joined: it ends at the end of the input, at a reader error, and before its next read once
    /// the loop has ended or dropped it (a read that waits on an open pipe when the run ends
    /// ends with the process). Records in memory are read in place, on the loop's thread (no read
    /// waits; the library's records are borrowed, and LOSAT Web's wasm32 has no threads to
    /// spawn). A thread that cannot be started is the engine error a pool's is.
    #[inline(never)]
    pub(super) fn new<M: Send + 'static>(
        reader: QueryReader<'r>,
        batch_size: usize,
        first: bool,
        cin_tied: bool,
        bound: usize,
        units: Units,
        events: &mpsc::Sender<M>,
        wrap: fn(ReadEvent) -> M,
    ) -> Result<Self> {
        let source = match reader {
            QueryReader::Records(records) => Source::InPlace(records),
            QueryReader::Input(mut reader) => {
                let (credits, written) = mpsc::channel::<usize>();
                let events = events.clone();
                // The thread works for the run: it posts to the run's diagnostic stream, as the
                // workers of its pool do (`utils::threading::with_search_pool`).
                let diag = crate::ncbi_exception::MainDiag::current();
                std::thread::Builder::new()
                    .name("losat-query-reader".into())
                    .spawn(move || {
                        crate::ncbi_exception::MainDiag::adopt(diag);
                        let mut first = Some(first);
                        // The units of the batch just read (a batch without a query, which ends
                        // the reading at the loop, takes one).
                        let batch_units = std::cell::Cell::new(0);
                        // The loop is gone only when the run ended: nothing is read on.
                        let mut send = |mut event: ReadEvent| {
                            if let ReadEvent::Batch(batch, charged, _) = &mut event {
                                let charge = units(batch).max(1);
                                *charged = Some(charge);
                                batch_units.set(charge);
                            }
                            let _ = events.send(wrap(event));
                        };
                        // The units read, and the units that may be: a refill cushion of
                        // `(bound / 4).max(1)` units past the loop's bound (so the next batch is
                        // already read when a write brings the loop back to the bound, and
                        // `written()` can coalesce credits into refill bursts instead of waking
                        // the reader after every unit), plus every unit the loop has written.
                        let refill = (bound / 4).max(1);
                        let (mut units_read, mut allowed) = (0usize, bound.saturating_add(refill));
                        let read = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                            loop {
                                // The units written, taken without a wait while the budget
                                // lasts, waited for once it is spent; the loop's end (or a
                                // reading it stopped or cut) ends the thread before its next
                                // read.
                                let credit = if units_read < allowed {
                                    match written.try_recv() {
                                        Ok(units) => Some(units),
                                        Err(mpsc::TryRecvError::Empty) => None,
                                        Err(mpsc::TryRecvError::Disconnected) => break,
                                    }
                                } else {
                                    match written.recv() {
                                        Ok(units) => Some(units),
                                        Err(_) => break,
                                    }
                                };
                                if let Some(units) = credit {
                                    allowed += units;
                                    continue;
                                }
                                if !read_one(
                                    &mut *reader,
                                    batch_size,
                                    &mut first,
                                    cin_tied,
                                    &mut send,
                                ) {
                                    break;
                                }
                                units_read += batch_units.take();
                            }
                        }));
                        if let Err(panic) = read {
                            send(ReadEvent::Panicked(panic));
                        }
                    })
                    .map_err(super::native::engine)?;
                // A thread beside the run's pool: a threaded Wasm command's host spawns the
                // pool's workers and this one (`LOSAT_WASI_THREADS_DEBUG`).
                crate::utils::threading::report_reader_thread("blastx");
                Source::Thread(credits)
            }
        };
        Ok(Self {
            source,
            batch_size,
            bound,
            local: VecDeque::new(),
            first: Some(first),
            last_seen: false,
            received_units: 0,
            written_units: 0,
            held_credits: 0,
        })
    }

    /// A reader in place reads its next batch while fewer than the bound's units (`unwritten`)
    /// are read and not written and none of its events waits to be taken. (The thread reads on
    /// its own budget.)
    pub(super) fn ask(&mut self, unwritten: usize) {
        if unwritten >= self.bound || !self.local.is_empty() {
            return;
        }
        let reader: &mut dyn NextBatch<FastaRecord> = match &mut self.source {
            Source::InPlace(reader) => &mut **reader,
            Source::Fork(reader) => &mut **reader,
            Source::Thread(_) | Source::Ended => return,
        };
        let local = &mut self.local;
        if !read_one(reader, self.batch_size, &mut self.first, false, &mut |e| {
            local.push_back(e)
        }) {
            self.source = Source::Ended;
        }
    }

    /// The loop wrote `units` units: coalesce credits while more than `bound` received units
    /// remain unwritten (`written_units + bound < received_units`), and send them as a single
    /// burst once `written_units + bound >= received_units` so the thread reads the next refill
    /// burst (or its final `End`) in one wakeup.
    pub(super) fn written(&mut self, units: usize) {
        if units == 0 {
            return;
        }
        if let Source::Thread(credits) = &self.source {
            self.written_units = self.written_units.saturating_add(units);
            self.held_credits = self.held_credits.saturating_add(units);
            if self.written_units.saturating_add(self.bound) >= self.received_units {
                let send = std::mem::take(&mut self.held_credits);
                // A thread that has ended sent its end first: no credit is read.
                let _ = credits.send(send);
            }
        }
    }

    /// The next event read in place.
    pub(super) fn take(&mut self) -> Option<ReadEvent> {
        self.local.pop_front()
    }

    /// The event `event` the thread sent, unless the reading stopped or was cut since (`None`).
    pub(super) fn received(&mut self, event: ReadEvent) -> Option<ReadEvent> {
        if !matches!(self.source, Source::Thread(_)) {
            return None;
        }
        match &event {
            ReadEvent::Batch(_, charged, last) => {
                self.received_units = self.received_units.saturating_add(charged.unwrap_or(1));
                if *last {
                    self.last_seen = true;
                }
            }
            ReadEvent::End(_) => {
                self.source = Source::Ended;
                self.last_seen = false;
            }
            _ => {}
        }
        Some(event)
    }

    /// Whether the thread's next event is on its way while the loop holds `unwritten` units of
    /// the batches it received and has not written (both in the flow and waiting to enter): below
    /// the bound, and until the batch with which the reader saw the input's end has arrived, the
    /// thread reads (it may wait on its input) or has sent what it read.
    pub(super) fn pending(&self, unwritten: usize) -> bool {
        matches!(self.source, Source::Thread(_)) && !self.last_seen && unwritten < self.bound
    }

    /// Whether the reader reads in place and has not ended: the loop reads on instead of waiting.
    pub(super) fn in_place(&self) -> bool {
        matches!(self.source, Source::InPlace(_) | Source::Fork(_))
    }

    /// The run's wait at a `ReadEvent::Wait` found the input unreadable: the reader's copy `fork`
    /// taken there reads on in place; the thread is stopped (its later events are dropped).
    pub(super) fn cut(&mut self, fork: Box<dyn NextBatch<FastaRecord> + Send>) {
        self.source = Source::Fork(fork);
        self.first = None;
        self.last_seen = false;
        self.received_units = 0;
        self.written_units = 0;
        self.held_credits = 0;
        self.local.clear();
    }

    /// The loop ended the reading (a batch without a query): nothing more is read.
    pub(super) fn stop(&mut self) {
        self.source = Source::Ended;
        self.last_seen = false;
        self.received_units = 0;
        self.written_units = 0;
        self.held_credits = 0;
        self.local.clear();
    }
}

/// Reads the next batch of `reader` (`batch_size` letters) and gives its events to `send` in the
/// reader's order: the wait before the read where one comes (`ReadEvent::Wait`, carrying a reader
/// copy only when `cin_tied`, where `ostream::before_read` can find `cin` unreadable), each
/// record's messages, then the batch or the end. The reader's first wait answers `first` (the loop
/// made it), every later one true (the loop makes each where it takes its `Wait`). Returns whether
/// the reading goes on.
#[inline(never)]
fn read_one(
    reader: &mut dyn NextBatch<FastaRecord>,
    batch_size: usize,
    first: &mut Option<bool>,
    cin_tied: bool,
    send: &mut dyn FnMut(ReadEvent),
) -> bool {
    if reader.waits_before_next() {
        let fork = cin_tied.then(|| reader.if_unreadable()).flatten();
        send(ReadEvent::Wait(fork));
    }
    let read = reader
        .next_batch(
            batch_size,
            &mut |bytes| {
                send(ReadEvent::Message(bytes.to_vec()));
                Ok(())
            },
            &mut || Ok(first.take().unwrap_or(true)),
        )
        .map(|batch| batch.is_some());
    match read {
        Ok(true) => {
            let last = reader.ends_reading();
            send(ReadEvent::Batch(reader.take_batch(), None, last));
            true
        }
        Ok(false) => {
            send(ReadEvent::End(Ok(())));
            false
        }
        Err(error) => {
            send(ReadEvent::End(Err(error)));
            false
        }
    }
}

#[cfg(test)]
#[path = "read_ahead_tests.rs"]
mod tests;
