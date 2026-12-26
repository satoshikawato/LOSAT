//! A scoped pool and read-only volume handles for repeated BLASTP searches.
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-149,242-262
//! LOSAT-only change to resource lifetimes. Each request takes the ordinary
//! library path for initialization, filtering, statistics, and formatting.

use super::{run_collect, Error, FastaRecord, Inputs, Outcome, Search};
use crate::{cli::Commands, seqdb::file::session, utils::threading};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

static POOLS: AtomicU64 = AtomicU64::new(0);

pub(crate) fn pool_built() {
    POOLS.fetch_add(1, Relaxed);
}

/// Process-wide cumulative counts of successful DbFile opens, volume-handle
/// reuses and multithreaded pool constructions for isolated measurements.
/// The counters do not count physical disk accesses.
pub fn counters() -> [u64; 3] {
    let [opens, reuses] = session::stats();
    [opens, reuses, POOLS.load(Relaxed)]
}

/// One caller drives the session on its own thread.
pub struct SearchSession<'a> {
    search: &'a Search,
    db: &'a str,
    caller: std::marker::PhantomData<std::rc::Rc<()>>,
}

/// Keep the database, working directory and credentials unchanged throughout
/// the callback. Searches share a pool and, on Unix, up to 32 open volume
/// handles. No query, sequence blocks or results are cached by the session.
/// Handles and workers are released even when the callback returns an error.
pub fn with_search_session<T>(
    search: &Search,
    db: &str,
    work: impl FnOnce(&mut SearchSession<'_>) -> Result<T, Error>,
) -> Result<T, Error> {
    if db.is_empty() || search.dry_run() {
        return Err(Error::Argv(b"a BLASTP database search is required".to_vec()));
    }
    if search.argv().iter().any(|word| {
        word.starts_with('-') && word.trim_start_matches('-').split('=').next() == Some("logfile")
    }) {
        return Err(Error::Argv(b"session does not support -logfile".to_vec()));
    }
    let threads = match search.any_subject() {
        Commands::Blastp(args) => args.num_threads,
        _ => return Err(Error::Argv(b"session supports BLASTP only".to_vec())),
    };
    threading::with_run_pool(threads, search.program().name(), || {
        session::with_database_cache(true, || {
            work(&mut SearchSession {
                search,
                db,
                caller: std::marker::PhantomData,
            })
        })
    })
}

impl SearchSession<'_> {
    /// Run one request, leaving its grouping and the lifetime of the returned
    /// outcome to the caller. Indices in the outcome are local to this request.
    pub fn run_request(
        &mut self,
        requests: &[FastaRecord],
        formats: &[&str],
    ) -> Result<Outcome, Error> {
        run_collect(self.search, Inputs::database(requests, self.db), formats)
    }
}
