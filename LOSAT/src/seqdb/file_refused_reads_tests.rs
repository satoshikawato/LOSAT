use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

static PATHS: Mutex<Vec<(PathBuf, PathBuf)>> = Mutex::new(Vec::new());

/// The watched files (`watch`), each with the number of its openings.
static WATCHED: Mutex<Vec<(PathBuf, usize)>> = Mutex::new(Vec::new());

/// Counts the openings of `path` (a path of the test's own directory) from now on; each takes
/// 100 ms, so that threads which start together and open it are all in it at once.
pub(crate) fn watch(path: &Path) {
    WATCHED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .push((path.to_path_buf(), 0));
}

/// The number of openings of `path` since `watch`.
pub(crate) fn openings(path: &Path) -> Option<usize> {
    WATCHED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter()
        .find(|(watched, _)| watched == path)
        .map(|&(_, count)| count)
}

/// Counts an opening of `path` where it is watched.
fn note_opening(path: &Path) {
    let watched = WATCHED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter_mut()
        .find(|(watched, _)| watched == path)
        .map(|(_, count)| *count += 1);
    if watched.is_some() {
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
}

/// Lists `path` (a path of the test's own directory), to be read through `with`.
pub(crate) fn refuse(path: &Path, with: &Path) {
    PATHS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .push((path.to_path_buf(), with.to_path_buf()));
}

/// Gives the bytes of `path` again (`refuse`) to the openings from now on.
pub(crate) fn clear(path: &Path) {
    PATHS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .retain(|(listed, _)| listed != path);
}

/// The handle `DbFile::open` reads `path` through: `with`'s for a listed path.
pub(super) fn handle(path: &Path, file: File) -> File {
    note_opening(path);
    let with = PATHS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .iter()
        .find(|(listed, _)| listed == path)
        .map(|(_, with)| with.clone());
    match with {
        Some(with) => File::open(with).expect("the test's handle opens"),
        None => file,
    }
}
