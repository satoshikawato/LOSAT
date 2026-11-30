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
use super::input_source::NextBatch;
use super::native::QueryReader;

/// What the reader of a run's query batches gives, in its order.
pub(super) enum ReadEvent {
    /// The bytes of a message of a record read (its warnings).
    Message(Vec<u8>),
    /// A reader batch, its records moved out of the reader.
    Batch(Vec<FastaRecord>),
    /// The run waits here for its input before the next read (`ostream::before_read`, made by the
    /// loop where it takes this event). Where the wait finds the input unreadable (`cin`'s tie
    /// failed), the input ends there: this copy of the reader, taken before its next read, reads
    /// on in place (`NextBatch::if_unreadable`) and what the reader gave after this event is
    /// dropped.
    Wait(Box<dyn NextBatch + Send>),
    /// The reading ended (`Ok`), or failed with the reader's error.
    End(Result<()>),
    /// The reader's thread panicked: the loop raises the panic again.
    Panicked(Box<dyn std::any::Any + Send>),
}

/// Where the reader's events come from.
enum Source<'r> {
    /// The reader's thread, which reads one batch for each credit (the batch size) it is sent.
    Thread(mpsc::Sender<usize>),
    /// Records in memory, read in place: no read waits.
    InPlace(&'r mut dyn NextBatch),
    /// The reader's copy taken where the run's wait found the input unreadable, read in place.
    Fork(Box<dyn NextBatch + Send>),
    /// The reading ended.
    Ended,
}

/// The reader of a pooled run's query batches: `ask` lets it read one batch at a time while fewer
/// than the loop's bound of units are unwritten; its events come from `take` (read in place) and
/// from the loop's channel (`received`, read by the thread).
pub(super) struct ReadAhead<'r> {
    source: Source<'r>,
    batch_size: usize,
    /// Whether the thread was asked for a batch it has not given (it ends with a batch or the end).
    asked: bool,
    /// The events read in place and not yet taken.
    local: VecDeque<ReadEvent>,
    /// The answer of the run's wait before the first read (its prolog's flush), for a reader read
    /// in place.
    first: Option<bool>,
}

impl<'r> ReadAhead<'r> {
    /// The reading of `reader` in batches of `batch_size` letters, whose first read's wait (made by
    /// the loop before) answered `first`. The command line's input is read by a thread of its own
    /// that sends its events to `events` (as `wrap` makes them the loop's messages); it is never
    /// joined: it ends at the end of the input, at a reader error, and at its next credit or event
    /// once the loop has ended or dropped it (a read that waits on an open pipe when the run ends
    /// ends with the process). Records in memory are read in place, on the loop's thread (no read
    /// waits; the library's records are borrowed, and LOSAT Web's wasm32 has no threads to
    /// spawn). A thread that cannot be started is the engine error a pool's is.
    pub(super) fn new<M: Send + 'static>(
        reader: QueryReader<'r>,
        batch_size: usize,
        first: bool,
        events: &mpsc::Sender<M>,
        wrap: fn(ReadEvent) -> M,
    ) -> Result<Self> {
        let source = match reader {
            QueryReader::Records(records) => Source::InPlace(records),
            QueryReader::Input(mut reader) => {
                let (credits, asked) = mpsc::channel::<usize>();
                let events = events.clone();
                // The thread works for the run: it posts to the run's diagnostic stream, as the
                // workers of its pool do (`utils::threading::with_search_pool`).
                let diag = crate::ncbi_exception::MainDiag::current();
                std::thread::Builder::new()
                    .name("losat-query-reader".into())
                    .spawn(move || {
                        crate::ncbi_exception::MainDiag::adopt(diag);
                        let mut first = Some(first);
                        // The loop is gone only when the run ended: nothing is read on.
                        let mut send = |event: ReadEvent| {
                            let _ = events.send(wrap(event));
                        };
                        let read = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                            while let Ok(batch_size) = asked.recv() {
                                if !read_one(&mut *reader, batch_size, &mut first, &mut send) {
                                    break;
                                }
                            }
                        }));
                        if let Err(panic) = read {
                            send(ReadEvent::Panicked(panic));
                        }
                    })
                    .map_err(super::native::engine)?;
                Source::Thread(credits)
            }
        };
        Ok(Self {
            source,
            batch_size,
            asked: false,
            local: VecDeque::new(),
            first: Some(first),
        })
    }

    /// Lets the reader read its next batch while fewer than `bound` units (`unwritten`) are read
    /// and not written, one batch at a time: the thread is sent a credit when it reads none, a
    /// reader in place reads one if none of its events waits to be taken. A batch read adds its
    /// units (`XUnit::split`, m of them) to `unwritten`, so at most `bound + m - 1` units are read
    /// and unwritten, as when the loop read each batch itself.
    pub(super) fn ask(&mut self, unwritten: usize, bound: usize) {
        match &mut self.source {
            Source::Thread(credits) => {
                if !self.asked && unwritten < bound {
                    // A thread that has ended sent its end first: no credit is read.
                    let _ = credits.send(self.batch_size);
                    self.asked = true;
                }
            }
            Source::InPlace(_) | Source::Fork(_) if unwritten < bound && self.local.is_empty() => {
                let reader: &mut dyn NextBatch = match &mut self.source {
                    Source::InPlace(reader) => &mut **reader,
                    Source::Fork(reader) => &mut **reader,
                    _ => unreachable!("matched above"),
                };
                let local = &mut self.local;
                if !read_one(reader, self.batch_size, &mut self.first, &mut |e| {
                    local.push_back(e)
                }) {
                    self.source = Source::Ended;
                }
            }
            _ => {}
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
            ReadEvent::Batch(_) => self.asked = false,
            ReadEvent::End(_) => {
                self.asked = false;
                self.source = Source::Ended;
            }
            ReadEvent::Message(_) | ReadEvent::Wait(_) | ReadEvent::Panicked(_) => {}
        }
        Some(event)
    }

    /// Whether the thread is reading a batch it was asked for: its next event is on its way.
    pub(super) fn pending(&self) -> bool {
        matches!(self.source, Source::Thread(_)) && self.asked
    }

    /// Whether the reader reads in place and has not ended: the loop reads on instead of waiting.
    pub(super) fn in_place(&self) -> bool {
        matches!(self.source, Source::InPlace(_) | Source::Fork(_))
    }

    /// The run's wait at a `ReadEvent::Wait` found the input unreadable: the reader's copy `fork`
    /// taken there reads on in place; the thread is stopped (its later events are dropped).
    pub(super) fn cut(&mut self, fork: Box<dyn NextBatch + Send>) {
        self.source = Source::Fork(fork);
        self.asked = false;
        self.first = None;
        self.local.clear();
    }

    /// The loop ended the reading (a batch without a query): nothing more is read.
    pub(super) fn stop(&mut self) {
        self.source = Source::Ended;
        self.asked = false;
        self.local.clear();
    }
}

/// Reads the next batch of `reader` (`batch_size` letters) and gives its events to `send` in the
/// reader's order: the wait before the read where one comes (`ReadEvent::Wait`), each record's
/// messages, then the batch or the end. The reader's first wait answers `first` (the loop made
/// it), every later one true (the loop makes each where it takes its `Wait`). Returns whether the
/// reading goes on.
fn read_one(
    reader: &mut dyn NextBatch,
    batch_size: usize,
    first: &mut Option<bool>,
    send: &mut dyn FnMut(ReadEvent),
) -> bool {
    if let Some(fork) = reader.if_unreadable() {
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
            send(ReadEvent::Batch(reader.take_batch()));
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
