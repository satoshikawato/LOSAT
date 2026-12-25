//! Diagnostic counters and read-only volume handles for the experimental session.
//! Keep the database, working directory and credentials stable during a session.
//! We deliberately re-create the index reader, offsets, file window ID, filters,
//! per-search checks and result state. No query or sequence bytes are cached here.

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
// LOSAT instrumentation only. Spread writes over cache lines for parallel block readers.
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};

#[repr(align(64))]
struct Lane([AtomicU64; 6]);

static LANES: [Lane; 64] = [const { Lane([const { AtomicU64::new(0) }; 6]) }; 64];
static NEXT_LANE: AtomicUsize = AtomicUsize::new(0);
thread_local! {
    static LANE: usize = NEXT_LANE.fetch_add(1, Relaxed) % LANES.len();
}

fn count(index: usize, increment: u64) {
    LANE.with(|lane| {
        LANES[*lane].0[index].fetch_add(increment, Relaxed);
    });
}

/// Cumulative process totals. Take deltas around a single workload with workers joined.
/// Successful DbFile opens, reuses, search-block loads, sequences in those blocks,
/// successful nonempty positioned reads and their bytes (including metadata files).
/// These are application reads, independent of OS page-cache misses. Block totals exclude
/// traceback singletons, index-only checks and the separate RPS profile mappings.
pub fn stats() -> [u64; 6] {
    std::array::from_fn(|i| {
        LANES.iter().fold(0u64, |total, lane| {
            total.wrapping_add(lane.0[i].load(Relaxed))
        })
    })
}

pub(super) fn opened() {
    count(0, 1);
}

pub(super) fn search_block(block: &super::SequenceBlock) {
    if block.len() > 0 {
        count(2, 1);
        count(3, block.len() as u64);
    }
}

pub(super) fn read(bytes: usize) {
    if bytes != 0 {
        count(4, 1);
        count(5, bytes as u64);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:104-134
// Reuse only the open descriptors for volume index, sequence and header files.
// Non-Unix targets retain ordinary opens until file identity can be checked there.
#[cfg(not(unix))]
pub fn with_database_cache<R>(_enabled: bool, work: impl FnOnce() -> R) -> R {
    work()
}

#[cfg(unix)]
pub use handles::with_database_cache;
#[cfg(unix)]
pub(super) use handles::VolumeCache;

#[cfg(unix)]
mod handles {
    use super::super::{file::DbFile, SeqDbError};
    use std::cell::RefCell;
    use std::collections::VecDeque;
    use std::fs::{File, Metadata};
    use std::os::unix::fs::MetadataExt;
    use std::path::{Path, PathBuf};
    use std::sync::{Arc, Mutex, Weak};

    const CAPACITY: usize = 32;

    struct Entry {
        path: PathBuf,
        identity: Metadata,
        handle: Arc<File>,
    }

    impl Entry {
        fn matches(&self, current: &Metadata) -> bool {
            let prior = &self.identity;
            current.is_file()
                && prior.dev() == current.dev()
                && prior.ino() == current.ino()
                && prior.len() == current.len()
                && prior.mtime() == current.mtime()
                && prior.mtime_nsec() == current.mtime_nsec()
                && prior.ctime() == current.ctime()
                && prior.ctime_nsec() == current.ctime_nsec()
        }
    }

    type Handles = Mutex<VecDeque<Entry>>;
    thread_local! {
        static ACTIVE: RefCell<Option<Arc<Handles>>> = const { RefCell::new(None) };
    }

    struct Restore(Option<Arc<Handles>>);

    impl Drop for Restore {
        fn drop(&mut self) {
            ACTIVE.set(self.0.take());
        }
    }

    /// A new lexical scope on the calling thread. Nested calls restore their parent,
    /// including on unwind. A volume carries a weak link to lazy opens by worker threads.
    pub fn with_database_cache<R>(enabled: bool, work: impl FnOnce() -> R) -> R {
        let _restore = Restore(ACTIVE.replace(enabled.then(Arc::default)));
        work()
    }

    #[derive(Debug)]
    pub(crate) struct VolumeCache(Weak<Handles>);

    impl VolumeCache {
        pub(crate) fn current() -> Self {
            Self(ACTIVE.with_borrow(|active| active.as_ref().map(Arc::downgrade).unwrap_or_default()))
        }

        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
        // Check the name against the opened file's original identity at every reuse.
        // Never cache failures or skip the regular first-byte read. Hold the lock only for
        // open/validation, never while loading blocks or performing a search.
        pub(crate) fn open(&self, path: &Path) -> Result<DbFile, SeqDbError> {
            let Some(cache) = self.0.upgrade() else {
                return DbFile::open(path);
            };
            let Ok(mut files) = cache.lock() else {
                return DbFile::open(path);
            };
            if let Some(index) = files.iter().position(|entry| entry.path == path) {
                let entry = files.remove(index).expect("entry found under lock");
                if std::fs::metadata(path).is_ok_and(|meta| entry.matches(&meta)) {
                    let reader = DbFile::opened(path, entry.handle.clone(), entry.identity.len())?;
                    super::count(1, 1);
                    files.push_back(entry);
                    return Ok(reader);
                }
            }
            if files.len() == CAPACITY {
                files.pop_front();
            }
            let reader = match DbFile::open(path) {
                Err(SeqDbError::Open { .. }) if !files.is_empty() => {
                    // The session itself can hold descriptors near a process file limit.
                    files.clear();
                    DbFile::open(path)?
                }
                result => result?,
            };
            if let Ok(identity) = reader.file.metadata() {
                files.push_back(Entry {
                    path: path.to_path_buf(),
                    identity,
                    handle: reader.file.clone(),
                });
            }
            Ok(reader)
        }
    }
}

#[cfg(all(test, unix))]
#[path = "session_tests.rs"]
mod tests;
