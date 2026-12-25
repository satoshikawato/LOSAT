//! Bounded broadcast for independent BLASTP -db calls in one explicit group.
//! Scope: immutable local protein DB, identical options, one thread per call,
//! outfmt 6. All counters are process-wide. Measure one group per process.
use super::{run_collect, FastaRecord, Inputs, Outcome, Program, Search};
use crate::seqdb::{BlockRange, SequenceBlock};
use std::cell::RefCell;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender, TrySendError};
use std::sync::Arc;
use std::time::{Duration, Instant};

static SCANS: AtomicU64 = AtomicU64::new(0);
static READS: AtomicU64 = AtomicU64::new(0);
static OIDS: AtomicU64 = AtomicU64::new(0);
static BYTES: AtomicU64 = AtomicU64::new(0);
static REUSES: AtomicU64 = AtomicU64::new(0);
static DETACHED: AtomicU64 = AtomicU64::new(0);

/// Logical passes, successful prepared blocks, OIDs, sequence buffer bytes,
/// blocks taken from another call, readers leaving the broadcast early.
pub fn counters() -> [u64; 6] {
    [&SCANS, &READS, &OIDS, &BYTES, &REUSES, &DETACHED].map(|v| v.load(Relaxed))
}
pub(crate) fn count_scan() {
    SCANS.fetch_add(1, Relaxed);
}
pub(crate) fn count_read(block: &SequenceBlock) {
    READS.fetch_add(1, Relaxed);
    OIDS.fetch_add(block.len() as u64, Relaxed);
    BYTES.fetch_add(block.protein_bytes().len() as u64, Relaxed);
}

type Item = (BlockRange, Arc<SequenceBlock>);
enum Link {
    Writer(Vec<SyncSender<Item>>),
    Reader(Receiver<Item>),
}

thread_local! {
    static LINK: RefCell<Option<Link>> = const { RefCell::new(None) };
}

pub(crate) fn attached() -> bool {
    LINK.with(|link| link.borrow().is_some())
}

// No NCBI counterpart: bounded handoff. On a slow or failed peer release
// the pipe. Missing blocks go through the normal validated read path.
fn send(tx: &SyncSender<Item>, mut value: Item) -> bool {
    let start = Instant::now();
    loop {
        match tx.try_send(value) {
            Ok(()) => return true,
            Err(TrySendError::Disconnected(_)) => return false,
            Err(TrySendError::Full(item)) => {
                if start.elapsed() >= Duration::from_secs(10) {
                    return false;
                }
                value = item;
                std::thread::sleep(Duration::from_micros(50));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:327-346
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1413
// Every consumer still requests its next OID range. Only the validated,
// immutable bytes of that range can be shared. Dropping a failed writer
// wakes the readers to get their own I/O result.
pub(crate) fn receive(
    range: BlockRange,
    read: impl FnOnce() -> anyhow::Result<SequenceBlock>,
) -> anyhow::Result<Arc<SequenceBlock>> {
    LINK.with(|slot| {
        let mut link = slot.borrow_mut();
        if let Some(Link::Reader(rx)) = link.as_ref() {
            if let Ok((expected, block)) = rx.recv_timeout(Duration::from_secs(12)) {
                if expected == range {
                    REUSES.fetch_add(1, Relaxed);
                    return Ok(block);
                }
            }
            *link = None;
            DETACHED.fetch_add(1, Relaxed);
        }
        let block = Arc::new(read()?);
        if let Some(Link::Writer(writers)) = link.as_mut() {
            writers.retain(|tx| send(tx, (range, Arc::clone(&block))));
        }
        Ok(block)
    })
}

/// Each request has its own lookup table, diagonals, hit lists, statistics
/// and reports. Only the one-thread BPDBKEEP path shares sequence blocks.
pub struct SharedScan<'a> {
    search: &'a Search,
    db: &'a str,
    queries: Vec<&'a FastaRecord>,
}

impl<'a> SharedScan<'a> {
    pub fn new(search: &'a Search, db: &'a str) -> Self {
        Self { search, db, queries: Vec::new() }
    }

    pub fn submit(&mut self, query: &'a FastaRecord) {
        self.queries.push(query);
    }

    /// Up to eight submissions. The control uses the same scoped threads
    /// with independent DB block readers.
    pub fn flush(self, share: bool) -> Result<Vec<Outcome>, String> {
        let Self { search, db, queries } = self;
        let n = queries.len();
        if n == 0 {
            return Ok(Vec::new());
        }
        let argv = search.argv();
        if n > 8 || search.program() != Program::Blastp || search.dry_run()
            || !argv.windows(2).any(|w| w[0] == "-num_threads" && w[1] == "1")
            || argv.len() % 2 != 0
            || argv.chunks_exact(2).any(|w| !matches!(w[0].as_str(),
                    "-num_threads" | "-seg" | "-max_target_seqs" | "-evalue" | "-task"))
        {
            return Err("expected up to eight one-thread BLASTP requests with supported options".into());
        }
        let mut links: Vec<Option<Link>> = (0..n).map(|_| None).collect();
        if share && n > 1 {
            let mut writers = Vec::with_capacity(n - 1);
            for reader in links.iter_mut().skip(1) {
                let (tx, rx) = sync_channel::<Item>(2);
                writers.push(tx);
                *reader = Some(Link::Reader(rx));
            }
            links[0] = Some(Link::Writer(writers));
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
        // Independent local searches. No shared top-k, cutoff, query offsets
        // or diagnostics. Return outcomes in submission order.
        std::thread::scope(|scope| {
            let handles: Vec<_> = queries.into_iter().zip(links).map(|(query, link)| {
                scope.spawn(move || {
                    LINK.with(|x| *x.borrow_mut() = link);
                    let inputs = Inputs::database(std::slice::from_ref(query), db);
                    let value = run_collect(search, inputs, &["6"]).map_err(|e| e.to_string());
                    LINK.with(|x| *x.borrow_mut() = None);
                    value
                })
            }).collect();
            handles.into_iter().map(|h| {
                h.join().map_err(|_| String::from("search thread panicked"))?
            }).collect()
        })
    }
}
