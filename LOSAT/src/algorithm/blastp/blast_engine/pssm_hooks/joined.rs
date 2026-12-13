//! Join compatible PSSM rounds from independent FASTA queries. Each query
//! keeps its own round driver and final report. At the preliminary stage the
//! last arrival runs one ordered database scan on the existing search pool.
//! All other participants can help with its blocks while awaiting their hits.
//! No query borrows another worker's stack or transfers a report writer.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1554
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:117-149
//! The schedule has no NCBI counterpart. The same OID-ordered reduction runs
//! separately for each query with that query's own collector limit.

use super::super::{database, BlastpSubjectResult, PrelimSink};
use super::{BlastpHitList, PssmPrelim, PssmPrelimRun, XPrelimHsp};
use crate::algorithm::pssm_search::prelim::{JoinedPssm, OwnedPssmPrelim};
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::utils::threading::SearchPool;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Mutex};

type Hits = Option<BlastpHitList<XPrelimHsp>>;

struct Request {
    profile: OwnedPssmPrelim,
    diag_mask: i32,
    capacity: usize,
    reply: mpsc::Sender<Hits>,
}

struct Round {
    live: usize,
    waiting: Vec<Request>,
}

struct Group(Mutex<Round>);

/// Only the per-query serial pools of a wave carry this group. DELTA's domain
/// search can share the checked volume between these workers.
pub(in super::super) fn is_lane(pool: &SearchPool<'_>) -> bool {
    pool.x_ext::<Group>().is_some()
}

impl Group {
    // Each live query has at most one outstanding request. A query that
    // converges, returns an error or unwinds leaves the group. Never hold the
    // lock while driving Rayon tasks or delivering results.
    fn arrive(&self, database: &database::BlastpDatabase, request: Option<Request>) {
        let ready = {
            let mut round = self.0.lock().unwrap();
            match request {
                Some(request) => round.waiting.push(request),
                None => round.live -= 1,
            }
            if round.waiting.len() != round.live || round.waiting.is_empty() {
                return;
            }
            std::mem::take(&mut round.waiting)
        };
        // Dropping a request disconnects its receiver. Those lanes replay
        // through their original single-query path, including on read errors.
        if ready.len() < 2 || std::thread::panicking() {
            return;
        }
        if let Some(results) = search(database, &ready) {
            for (job, hits) in ready.into_iter().zip(results) {
                let _ = job.reply.send(hits);
            }
        }
    }
}

struct Participant<'a>(&'a Group, &'a database::BlastpDatabase);

impl Drop for Participant<'_> {
    fn drop(&mut self) {
        self.0.arrive(self.1, None);
    }
}

/// Exactly one driver per participating worker. The caller presents reports
/// in original query order, including when a later query finishes first.
pub(in super::super) fn coordinate<T: Send>(
    database: &database::BlastpDatabase,
    pool: &SearchPool<'_>,
    count: usize,
    work: impl Fn(usize, &SearchPool<'_>) -> T + Sync,
) -> Vec<T> {
    let group = Group(Mutex::new(Round {
        live: count,
        waiting: Vec::with_capacity(count),
    }));
    let mut results: Vec<_> = pool
        .install(|| {
            assert!(count <= rayon::current_num_threads());
            rayon::broadcast(|ctx| {
                let index = ctx.index();
                if index >= count {
                    return None;
                }
                let _participant = Participant(&group, database);
                let serial = SearchPool::x_serial();
                Some((index, work(index, &serial.x_with_ext(&group))))
            })
        })
        .into_iter()
        .flatten()
        .collect();
    results.sort_unstable_by_key(|pair| pair.0);
    results.into_iter().map(|pair| pair.1).collect()
}

pub(super) fn submit(
    pool: &SearchPool<'_>,
    database: &database::BlastpDatabase,
    prelim: &PssmPrelim<'_, QueryPssm>,
    run: &PssmPrelimRun<'_>,
) -> Option<Hits> {
    let group = pool.x_ext::<Group>()?;
    let (reply, recv) = mpsc::channel();
    group.arrive(
        database,
        Some(Request {
            profile: OwnedPssmPrelim::new(prelim),
            diag_mask: run.diag_mask,
            capacity: run.prelim_hitlist_size,
            reply,
        }),
    );
    loop {
        match recv.try_recv() {
            Ok(hits) => return Some(hits),
            Err(mpsc::TryRecvError::Disconnected) => return None,
            Err(mpsc::TryRecvError::Empty) => {
                // Blocking here would prevent work stealing, and can
                // deadlock a parallel iterator on this same pool.
                if !matches!(rayon::yield_now(), Some(rayon::Yield::Executed)) {
                    std::thread::yield_now();
                }
            }
        }
    }
}

struct Collect<'a> {
    requests: &'a [Request],
    results: Vec<Hits>,
}

impl PrelimSink for Collect<'_> {
    fn add(&mut self, result: &mut BlastpSubjectResult) {
        for (lane, list) in result.x_compact_hsp_lists.drain(..) {
            let limit = self.requests[lane].capacity;
            self.results[lane]
                .get_or_insert_with(|| BlastpHitList::new(limit))
                .update(list);
        }
    }
}

fn search(database: &database::BlastpDatabase, jobs: &[Request]) -> Option<Vec<Hits>> {
    let window = jobs[0].profile.window();
    if jobs.iter().any(|job| job.profile.window() != window) {
        return None;
    }
    database.seqdb().mt_check_scan_without_blocks().ok()?;
    let profiles: Vec<_> = jobs.iter().map(|job| job.profile.borrowed()).collect();
    let masks: Vec<_> = jobs.iter().map(|job| job.diag_mask).collect();
    let joined = JoinedPssm::new(&profiles, &masks)?;
    let mut collector = Collect {
        requests: jobs,
        results: (0..jobs.len()).map(|_| None).collect(),
    };
    let failed = AtomicBool::new(false);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1413,1553-1554
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
    // As in the ordinary search, aim at four blocks per worker. Each
    // contiguous block keeps its serial diagonal offset and position in
    // the OID merge. Any read failure abandons this group and is retried
    // through the ordinary driver, including its error-order handling.
    let threads = rayon::current_num_threads();
    let bytes = database
        .included_letters()
        .ok()?
        .saturating_add(u64::from(database.num_sequences()))
        .saturating_add(1);
    let block_bytes = bytes
        .div_ceil(4 * threads as u64)
        .clamp(4096, database::BLOCK_BYTES);
    database::parallel_blocks(
        database,
        window,
        block_bytes,
        2 * threads,
        &|| joined.scratch(),
        &|scratch, first| joined.reset_for_block(scratch, first),
        &|scratch, oid, subject, out| {
            out.reset(oid);
            joined.search_subject(
                scratch,
                oid as u32,
                subject.aa_seq,
                subject.aa_len,
                |lane, result| match result {
                    Ok(Some(hits)) => out.x_compact_hsp_lists.push((lane, hits)),
                    Ok(None) => {}
                    Err(_) => failed.store(true, Ordering::Relaxed),
                },
            );
        },
        &mut collector,
    )
    .ok()?;
    (!failed.load(Ordering::Relaxed)).then_some(collector.results)
}
