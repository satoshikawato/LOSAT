//! Opt-in scheduling for independent requests against a stable database.
//! No NCBI counterpart for the scheduler. The engine, its own subdivision,
//! masking, statistics, ordering and reporting remain those of run_collect.
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-149,242-262

use super::{run_collect, Error, FastaRecord, HspRecord, Inputs, Outcome, Program, Search};
use crate::{seqdb, utils::threading};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

static POOLS: AtomicU64 = AtomicU64::new(0);
static PRELIMINARY: AtomicU64 = AtomicU64::new(0);
static PROFILES: AtomicU64 = AtomicU64::new(0);

pub(crate) fn pool_built() {
    POOLS.fetch_add(1, Relaxed);
}

pub(crate) fn preliminary() {
    PRELIMINARY.fetch_add(1, Relaxed);
}

pub(crate) fn profile_volume() {
    PROFILES.fetch_add(1, Relaxed);
}

/// Process-wide counters for isolated benchmarks. The first six entries are
/// volume opens, reuses, sequence block reads, records in blocks, positioned
/// reads and requested bytes. Then actual pool builds, preliminary engine
/// entries and RPS volume searches. Entries can subdivide further or return
/// early. Check record loads as well. These are not physical disk I/O.
pub fn counters() -> [u64; 9] {
    let mut out = [0; 9];
    out[..6].copy_from_slice(&seqdb::session::stats());
    out[6] = POOLS.load(Relaxed);
    out[7] = PRELIMINARY.load(Relaxed);
    out[8] = PROFILES.load(Relaxed);
    out
}

/// Explicit limits on work admitted together. One record always makes progress.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub max_queries: usize,
    /// A soft estimate for query-dependent work, not a cap on process memory.
    pub estimated_bytes: usize,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Schedule {
    pub queries: usize,
    pub groups: usize,
    pub largest_estimate: usize,
    pub oversize_singletons: usize,
}

/// Borrows the caller's database name and validated options for the whole scope.
/// Only the caller thread may drive the session. Submit independent queries
/// together and return to the caller before making a dependent request.
pub struct SearchSession<'a> {
    search: &'a Search,
    db: &'a str,
    pattern: Option<&'a [u8]>,
    limits: Limits,
    output_per_query: usize,
    schedule: Schedule,
    caller: std::marker::PhantomData<std::rc::Rc<()>>,
}

/// Reuse a pool and a bounded cache of file handles across calls to run_ready.
/// The configured thread count is taken from the validated options. Keep the DB immutable
/// until work returns. Session boundaries do not share mutable search state.
pub fn with_search_session<T>(
    search: &Search,
    db: &str,
    pattern: Option<&[u8]>,
    limits: Limits,
    work: impl FnOnce(&mut SearchSession<'_>) -> Result<T, Error>,
) -> Result<T, Error> {
    if limits.max_queries == 0 || limits.estimated_bytes == 0 || db.is_empty() {
        return Err(Error::Argv(b"session needs a database and positive limits".to_vec()));
    }
    // A group has a new command-line start and a fresh PSSM file numbering.
    // Reusing a name could overwrite side effects from preceding groups.
    for word in search.argv() {
        let key = word.split('=').next().unwrap_or("").trim_start_matches('-');
        if word.starts_with('-') && matches!(key,
            "logfile" | "out_pssm" | "out_ascii_pssm" | "save_each_pssm" | "save_pssm_after_last_round"
        ) {
            return Err(Error::Argv(format!("file output -{key} is unsupported in a session").into_bytes()));
        }
    }
    let command = search.any_subject();
    let threads = super::run::num_threads(&command);
    // An independent request has stronger semantics than an existing
    // multi-record input. Joining ordinary blastn can change the actual HSPs
    // near a boundary, and RPS can give a different kappa per query. Keep
    // their request boundaries and reuse only the descriptors and pool.
    let mut limits = limits;
    if matches!(search.program(), Program::Rpsblast | Program::Rpstblastn)
        || matches!(&command, crate::cli::Commands::Blastn(a) if a.task.eq_ignore_ascii_case("blastn"))
        || super::input::parse_deflines_of(&command)
    {
        limits.max_queries = 1;
    }
    drop(command);
    threading::with_run_pool(threads, search.program().name(), || {
        seqdb::session::with_database_cache(true, || {
            let mut session = SearchSession {
                search, db, pattern, limits, output_per_query: 0,
                schedule: Schedule::default(), caller: std::marker::PhantomData,
            };
            work(&mut session)
        })
    })
}

// LOSAT scheduling hypothesis, not an allocation bound. Initial allowances are
// intentionally simple and independent of the measured workloads. Charge more
// for amino acid neighborhoods and translated contexts. Feedback adds measured
// report bytes and fixed HSP storage, never retaining the previous results.
fn estimate(program: Program, letters: usize, output: usize) -> usize {
    let unit = match program {
        Program::Blastn => 4096,
        Program::Blastx | Program::Tblastx | Program::Rpstblastn => 12288,
        _ => 8192,
    };
    letters.saturating_mul(unit).saturating_add(65536).saturating_add(output)
}

impl SearchSession<'_> {
    pub fn schedule(&self) -> Schedule {
        self.schedule
    }

    fn next(&self, ready: &[FastaRecord]) -> (usize, usize) {
        let mut n = 0;
        let mut total = 0usize;
        for record in ready.iter().take(self.limits.max_queries) {
            let bytes = estimate(self.search.program(), record.sequence.len(), self.output_per_query);
            if n != 0 && bytes > self.limits.estimated_bytes.saturating_sub(total) {
                break;
            }
            total = total.saturating_add(bytes);
            n += 1;
        }
        (n, total)
    }

    /// Search one caller-defined request exactly as supplied. A request may
    /// contain a whole FASTA. The session does not subdivide this input because
    /// its query numbering, warnings and hit selection can depend on the group.
    /// Only the underlying engine's own query splitting applies here.
    pub fn run_request(
        &mut self,
        requests: &[FastaRecord],
        formats: &[&str],
    ) -> Result<Outcome, Error> {
        let mut inputs = Inputs::database(requests, self.db);
        if let Some(pattern) = self.pattern {
            inputs = inputs.phi_pattern(pattern);
        }
        let result = run_collect(self.search, inputs, formats)?;
        self.schedule.queries += requests.len();
        self.schedule.groups += 1;
        Ok(result)
    }

    /// Drain the currently ready requests in order, without waiting for future
    /// work. One request is one record. The range gives session-global indices.
    /// HSP indices within each Outcome are local to the delivered group.
    /// Like a multi-query CLI call, warnings and errors are group-scoped.
    /// No group after a search or sink error is started.
    pub fn run_ready(
        &mut self,
        mut ready: &[FastaRecord],
        formats: &[&str],
        mut receive: impl FnMut(Range<usize>, Outcome) -> Result<(), Error>,
    ) -> Result<(), Error> {
        while !ready.is_empty() {
            // Combining non-tabular reports changes the surrounding headers.
            // Input warnings are also scoped to an individual request.
            let (mut n, mut estimate) = self.next(ready);
            let clean = if formats.len() == 1 && formats[0] == "6" {
                ready[..n].iter().take_while(|record| record.warnings.is_empty()).count().max(1)
            } else {
                1
            };
            if clean < n {
                (n, estimate) = self.next(&ready[..clean]);
            }
            let from = self.schedule.queries;
            let result = self.run_request(&ready[..n], formats)?;
            let report_size = result.reports.iter().fold(0usize, |total, report| {
                total.saturating_add(report.bytes.capacity())
            });
            let output = result.hsps.capacity().saturating_mul(std::mem::size_of::<HspRecord>())
                .saturating_add(report_size).div_ceil(n);
            self.output_per_query = output.max(self.output_per_query / 2);
            self.schedule.largest_estimate = self.schedule.largest_estimate.max(estimate);
            self.schedule.oversize_singletons += usize::from(estimate > self.limits.estimated_bytes);
            receive(from..self.schedule.queries, result)?;
            ready = &ready[n..];
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "session_tests.rs"]
mod tests;

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219,257-288
// Optional client scheduling around the same BLASTP search and formatter.
#[path = "session_stream.rs"]
pub mod stream;

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219,257-288
// Optional scheduling around the local BLASTP input and output boundaries.
#[path = "adaptive.rs"]
pub mod adaptive;
