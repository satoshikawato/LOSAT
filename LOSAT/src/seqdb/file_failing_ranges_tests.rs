use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;

/// Whether a test registered a range or a watched path (the other tests' reads skip the locks).
static ACTIVE: AtomicBool = AtomicBool::new(false);

/// The failing byte ranges `[from, to)` of the tests' paths.
static RANGES: Mutex<Vec<(PathBuf, u64, u64)>> = Mutex::new(Vec::new());

/// The tests' watched paths and the number of reads of each (`DbFile::read_exact_at_impl`).
static READS: Mutex<Vec<(PathBuf, usize)>> = Mutex::new(Vec::new());

/// Makes the reads of `path` (a path of the test's own directory) that overlap the bytes
/// `[from, to)` fail.
pub(crate) fn fail(path: &Path, from: u64, to: u64) {
    assert!(from < to, "a failing range holds a byte");
    ACTIVE.store(true, Ordering::SeqCst);
    RANGES
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .push((path.to_path_buf(), from, to));
}

/// Makes the reads of `path` give its bytes again (`fail`).
pub(crate) fn clear(path: &Path) {
    RANGES
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .retain(|(listed, ..)| listed != path);
}

/// Counts the reads of `path` (a path of the test's own directory) from now on.
pub(crate) fn watch(path: &Path) {
    ACTIVE.store(true, Ordering::SeqCst);
    let mut reads = READS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    reads.retain(|(watched, _)| watched != path);
    reads.push((path.to_path_buf(), 0));
}

/// The number of reads of `path` since `watch(path)`.
pub(crate) fn reads(path: &Path) -> usize {
    READS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter()
        .find(|(watched, _)| watched == path)
        .map_or(0, |(_, count)| *count)
}

/// The read of the `len` bytes at `offset` of `path`: counted when the path is watched, and an
/// error naming the lowest failing range that it overlaps, if any.
pub(super) fn check(path: &Path, offset: u64, len: usize) -> std::io::Result<()> {
    if !ACTIVE.load(Ordering::SeqCst) {
        return Ok(());
    }
    if let Some((_, count)) = READS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter_mut()
        .find(|(watched, _)| watched == path)
    {
        *count += 1;
    }
    let end = offset.saturating_add(len as u64);
    let failing = RANGES
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter()
        .filter(|(listed, from, to)| listed == path && *from < end && offset < *to)
        .map(|&(_, from, to)| (from, to))
        .min();
    match failing {
        Some((from, to)) => Err(std::io::Error::other(format!(
            "the test's failing range {from}..{to}"
        ))),
        None => Ok(()),
    }
}
