//! NCBI's results frozen at more than one thread (line RG-D2 item 5). NCBI BLAST+ 2.17.0 and
//! LOSAT cap `-num_threads` at the host's online CPUs (`blast_args.cpp`'s `CMTArgs`), and a few
//! rows give other bytes at more than one thread than at one (a database read that fails at more
//! than one thread posts the multithreaded scan's error, `Database memory map file error`). Such a
//! row has a freeze of its own at each count a test runs it at more than one thread, in the folder
//! `n<count>/` next to the 1-thread freeze (the form of `tests/fixtures/db_search/n<N>/`), and a
//! test checks it at that count only on a host of at least that many usable CPUs, where NCBI's and
//! LOSAT's runs are the frozen one.
#![allow(
    dead_code,
    clippy::duplicate_mod,
    reason = "each test file that declares this module uses a different subset of it, and the suites load it through several #[path] files"
)]

use std::path::{Path, PathBuf};

/// The CPUs that this test may run on (`available_parallelism`: its affinity and cgroup quota).
/// LOSAT, like NCBI, caps `-num_threads` at the host's online CPUs (LOSAT's own count, which
/// falls back to this one), which are never fewer than these, so a run at no more threads than
/// these runs that many threads in NCBI and in LOSAT.
pub fn usable_cpus() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

/// The folder of NCBI's freeze of the row whose freeze holds `file` (`<row>.rc`) at `threads`:
/// `dir` itself (the 1-thread freeze) at one thread or for a row with no freeze at other counts,
/// `dir/n<threads>` for a row frozen at that count, and `None` (the caller skips the run) for such
/// a row on a host of fewer usable CPUs than `threads`. A row frozen at other counts than 1 but
/// not at `threads` is an incomplete freeze: the test fails.
pub fn freeze_dir(dir: &Path, file: &str, threads: usize) -> Option<PathBuf> {
    let at = |count: usize| dir.join(format!("n{count}"));
    if threads <= 1 {
        return Some(dir.to_path_buf());
    }
    if !at(threads).join(file).exists() {
        let others: Vec<String> = thread_freeze_counts(dir)
            .into_iter()
            .filter(|&count| at(count).join(file).exists())
            .map(|count| format!("n{count}"))
            .collect();
        assert!(
            others.is_empty(),
            "{}: {file} is frozen in {others:?} but not at {threads} threads",
            dir.display()
        );
        return Some(dir.to_path_buf());
    }
    (usable_cpus() >= threads).then(|| at(threads))
}

/// The counts of the `n<count>/` folders in `dir`.
fn thread_freeze_counts(dir: &Path) -> Vec<usize> {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return Vec::new();
    };
    let mut counts: Vec<usize> = entries
        .filter_map(Result::ok)
        .filter(|entry| entry.path().is_dir())
        .filter_map(|entry| {
            let name = entry.file_name().into_string().ok()?;
            let digits = name.strip_prefix('n')?;
            (!digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()))
                .then(|| digits.parse().ok())
                .flatten()
        })
        .collect();
    counts.sort_unstable();
    counts
}
