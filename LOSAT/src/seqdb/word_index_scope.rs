//! Explicit, synchronous reuse for Rust API calls which open SeqDb afresh.
//! Only unfiltered, immutable, regular local files with known identity qualify.
use super::WordIndex;
use crate::seqdb::{volume::with_extension, SeqDb, SeqType};
use std::cell::RefCell;
use std::os::unix::fs::MetadataExt;
use std::sync::Arc;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:272-320
// File identities are LOSAT-only. The order and identity of *both* the OID
// offset and sequence files must agree across opens; aliases need no special
// treatment if their effective full OID walks are identical.
#[derive(Clone, PartialEq, Eq)]
struct Stamp {
    device: u64,
    inode: u64,
    length: u64,
    modified: (i64, i64),
    changed: (i64, i64),
}

#[derive(Clone, PartialEq, Eq)]
struct View {
    kind: SeqType,
    files: Vec<Stamp>,
}

impl View {
    fn of(db: &SeqDb) -> Option<Self> {
        if db.filter.is_some()
            || db.list_applied
            || db.oid_list_error.is_some()
            || db.num_oids() != db.num_seqs()
        {
            return None;
        }
        let kind = db.seqtype();
        let mut files = Vec::new();
        for volume in db.volumes() {
            for ext in ["in", "sq"] {
                let path = with_extension(volume.base(), kind, ext);
                let m = std::fs::metadata(path).ok()?;
                if !m.is_file() {
                    return None;
                }
                files.push(Stamp {
                    device: m.dev(),
                    inode: m.ino(),
                    length: m.len(),
                    modified: (m.mtime(), m.mtime_nsec()),
                    changed: (m.ctime(), m.ctime_nsec()),
                });
            }
        }
        Some(Self { kind, files })
    }
}

#[derive(Clone, Default)]
struct Scope {
    two_hit: bool,
    direct: bool,
    mu: Option<bool>,
    current: Option<(View, Arc<WordIndex>)>,
}

thread_local! {
    static ACTIVE: RefCell<Option<Scope>> = const { RefCell::new(None) };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1428
/// Reuse a bounded database word index across synchronous searches on this thread.
///
/// Experimental, Unix only. The files must be local and read-only for the whole
/// call. Do not replace, rewrite or truncate a database in this scope. Metadata
/// checks are a guard against mistakes, not a snapshot of concurrent changes.
/// Each invocation, including a nested one, starts with a fresh cache and drops
/// it on return or unwind. Only one unfiltered database view is retained.
/// A changed view, an unsupported lookup, or a missing entry takes the normal
/// search path. This does not retain database file handles or the worker pool.
///
/// Consume lazy batches inside the closure. Only opens on the calling thread
/// share the index. Workers can use an already-open shared handle.
///
/// ```no_run
/// use losat::api::{with_database_word_index, run_collect, validate, read_inputs, Inputs, Program};
/// # fn search(queries: &[&[u8]]) -> Result<(), losat::api::Error> {
/// let search = validate(Program::Blastp, &["-num_threads", "1"])?;
/// with_database_word_index(|| {
///     for bytes in queries {
///         let (records, _) = read_inputs(&search, bytes, b"")?;
///         let result = run_collect(&search, Inputs::database(&records, "proteins"), &["6"])?;
///         println!("{}", result.hsps.len());
///     }
///     Ok(())
/// })
/// # }
/// ```
pub fn with_database_word_index<R>(work: impl FnOnce() -> R) -> R {
    run_scope(false, false, None, work)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
/// Like [with_database_word_index], with a positional index for eligible
/// single-query BLASTP 3-letter searches with a positive window. Experimental.
/// The same local immutable database requirement applies for the entire call.
pub fn with_database_two_hit_index<R>(work: impl FnOnce() -> R) -> R {
    run_scope(true, false, None, work)
}

/// Cumulative serial protein ordinals and residues omitted by the preliminary
/// reader, and bytes charged to the current scoped index. None without a view.
/// These counters do not measure operating system reads or other search stages.
pub fn database_index_stats() -> Option<(usize, usize, usize)> {
    use std::sync::atomic::Ordering;
    ACTIVE.try_with(|slot| {
        let guard = slot.try_borrow().ok()?;
        let (_, index) = guard.as_ref()?.current.as_ref()?;
        let bytes = index.cache.lock().ok()?.used;
        Some((
            index.protein_reads_avoided.load(Ordering::Relaxed),
            index.residues_avoided.load(Ordering::Relaxed),
            bytes,
        ))
    })
    .ok()
    .flatten()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
/// Experimental serial BLASTP replay of matching database word positions.
/// As for [with_database_two_hit_index], keep local database files immutable
/// for the entire scope. The first search builds a bounded block index.
/// Warm eligible 3-mer searches reuse it with each query's own lookup table.
pub fn with_database_direct_index<R>(work: impl FnOnce() -> R) -> R {
    run_scope(true, true, None, work)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
/// Cumulative subject scans replaced and matching subject word starts actually
/// visited in the active view. Each start can have several query offsets.
pub fn database_direct_stats() -> Option<(usize, usize)> {
    use std::sync::atomic::Ordering;
    ACTIVE.try_with(|slot| {
        let guard = slot.try_borrow().ok()?;
        let (_, index) = guard.as_ref()?.current.as_ref()?;
        Some((
            index.direct_rows.load(Ordering::Relaxed),
            index.direct_starts.load(Ordering::Relaxed),
        ))
    })
    .ok()
    .flatten()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
/// Experimental muBLASTP-style blocked index. Same immutable local database
/// contract as [with_database_direct_index]. Compact selects delta/count runs.
/// With this scope, the second direct counter counts retained (q,s) events.
pub fn with_database_mu_index<R>(compact: bool, work: impl FnOnce() -> R) -> R {
    run_scope(true, true, Some(compact), work)
}

/// Cumulative index construction nanoseconds (direct or mu), joined pairs
/// and actual candidate callbacks (mu). Counters reset on a view change.
pub fn database_mu_stats() -> Option<(usize, usize, usize)> {
    use std::sync::atomic::Ordering::Relaxed;
    ACTIVE.try_with(|slot| {
        let guard = slot.try_borrow().ok()?;
        let (_, index) = guard.as_ref()?.current.as_ref()?;
        Some((index.build_ns.load(Relaxed), index.mu_pairs.load(Relaxed),
              index.mu_calls.load(Relaxed)))
    }).ok().flatten()
}

fn run_scope<R>(two_hit: bool, direct: bool, mu: Option<bool>, work: impl FnOnce() -> R) -> R {
    enter_scope(Some(Scope { two_hit, direct, mu, current: None }), work)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1454
/// Benchmark driver only. Run independent queries against the already built
/// immutable index. Each worker rechecks the view at open and has private
/// query state. Join workers before leaving the scope or changing the files.
#[doc(hidden)]
pub fn database_query_worker<R, F: FnOnce() -> R + Send>(work: F) -> impl FnOnce() -> R + Send {
    let copy = ACTIVE.with(|slot| slot.borrow().clone());
    move || enter_scope(copy, work)
}

fn enter_scope<R>(scope: Option<Scope>, work: impl FnOnce() -> R) -> R {
    struct Reset(Option<Scope>);
    impl Drop for Reset {
        fn drop(&mut self) {
            let _ = ACTIVE.try_with(|slot| slot.replace(self.0.take()));
        }
    }
    let Ok(prior) = ACTIVE.try_with(|slot| slot.replace(scope)) else {
        return work();
    };
    let _reset = Reset(prior);
    work()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:272-320
pub(in crate::seqdb) fn for_reopen(db: &SeqDb) -> Option<Arc<WordIndex>> {
    ACTIVE.try_with(|slot| {
        let mut guard = slot.try_borrow_mut().ok()?;
        let scope = guard.as_mut()?;
        let two_hit = scope.two_hit;
        let direct = scope.direct;
        let mu = scope.mu;
        let current = &mut scope.current;
        let Some(view) = View::of(db) else {
            *current = None;
            return None;
        };
        if let Some((previous, index)) = current.as_ref() {
            if previous == &view {
                return Some(Arc::clone(index));
            }
        }
        let mut index = WordIndex::default();
        index.two_hit = two_hit;
        index.direct = direct;
        index.mu = mu;
        let index = Arc::new(index);
        *current = Some((view, Arc::clone(&index)));
        Some(index)
    })
    .ok()
    .flatten()
}

#[cfg(test)]
#[path = "word_index_scope_tests.rs"]
mod tests;
