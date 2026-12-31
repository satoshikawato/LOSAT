//! The files that a library session's open database was made from ([`FilesRead`]): what each of
//! them was when it was looked at, so that a later call sees that one has changed
//! (`api::session`).
//!
//! No NCBI counterpart: a process of NCBI BLAST+ opens its database once and never looks at its
//! files again.
//!
//! # Where a file is recorded
//!
//! At the functions through which the database's reader asks the file system, and nowhere else, so
//! that no list of names or extensions stands beside the openers:
//!
//! - `mapped_file::regular_file_len`, the one test of a regular file (`seqdb::alias::exists`):
//!   every place where a name, an alias file, a lookup file or a list is looked for, a place that
//!   holds none too, so that a file that appears there is a change;
//! - `seqdb::file::DbFile::open_existing`, the one opening of a file of a database, from the open
//!   handle and before its first read;
//! - `seqdb::rps`'s opening of a volume's `.aux`, which NCBI reads as a text stream and not as a file
//!   of a database ([`note_file`]);
//! - the symbolic links that `seqdb::alias` follows in a directory's name: it goes on with the
//!   target, so no later name holds the link.
//!
//! A function that hands what it finds to the database by another road has to record it here.
//!
//! # A file that the system refuses
//!
//! An opening or a read of `DbFile` that fails (no descriptor left, an error of the disk, a file
//! that another program locks) can leave its failure in what the session holds: a taxonomy database
//! that did not open, a volume without its index of GIs. The file is the same when it can be read
//! again, so nothing above tells of it: [`failed`] marks the record as changed, and the next call
//! opens the database again, as a run of its own does. A file that stays unreadable costs each call
//! an opening. A `stat` that fails needs no mark: every reader takes it as no file there, which is
//! what the record keeps, and an answer of the next look is a change. A link that the system does
//! not read is recorded so too.
//!
//! A thread records for the run that it works for ([`enter`]; the workers of its pool,
//! `utils::threading::with_search_pool`). The command line and a library call without a session
//! have no record: the functions above then read one thread-local flag and go on.
//!
//! # Why an unchanged record is an unchanged database
//!
//! What a session holds is made from these files, from the search path, which the record keeps too
//! ([`search_environment`]), and from the settings, which the session keeps. A file has the state
//! that it had before its bytes were read. So where every name gives what it gave, a new opening
//! asks the same questions and gets the same answers. A file that a later call reads first is
//! recorded then: until then nothing held came from it. Where a name gives two answers while the
//! record is made, the file changed between them, and the record counts as changed whatever the
//! name gives later.

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::Metadata;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, PoisonError};
use std::time::SystemTime;

/// What the platform tells of a regular file without reading it.
///
/// Unix: the device and inode, the size, and the times of the last change of the bytes and of the
/// file's status, as fine as the file system keeps them. The status time tells of new permissions
/// and of bytes written with the old modification time given back. Windows: the times of creation
/// and of the last write and the size (`std` has no stable form of the file's number). Elsewhere
/// (WASI): the size and the modification time, where the host gives one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Stamp {
    #[cfg(unix)]
    file: (u64, u64),
    #[cfg(unix)]
    status_changed: (i64, i64),
    #[cfg(windows)]
    created: u64,
    len: u64,
    modified: Option<SystemTime>,
}

impl Stamp {
    /// The stamp of the file of `metadata`, `None` for one that is not regular.
    fn of(metadata: &Metadata) -> Option<Self> {
        #[cfg(unix)]
        use std::os::unix::fs::MetadataExt;
        #[cfg(windows)]
        use std::os::windows::fs::MetadataExt;
        metadata.is_file().then(|| Self {
            #[cfg(unix)]
            file: (metadata.dev(), metadata.ino()),
            #[cfg(unix)]
            status_changed: (metadata.ctime(), metadata.ctime_nsec()),
            #[cfg(windows)]
            created: metadata.creation_time(),
            len: metadata.len(),
            modified: metadata.modified().ok(),
        })
    }

    /// The stamp of the file that `path` names now, `None` where it names no regular file.
    pub(crate) fn at(path: &Path) -> Option<Self> {
        std::fs::metadata(path).ok().as_ref().and_then(Self::of)
    }
}

/// The working directory and the value of `BLASTDB`, the parts of a database's search path that
/// the process can change (`seqdb::SearchPath::from_environment`).
pub(crate) type SearchEnvironment = (PathBuf, Option<OsString>);

/// The files read for the database that a session holds, and its search path (module doc).
#[derive(Debug, Default)]
pub(crate) struct FilesRead {
    environment: OnceLock<SearchEnvironment>,
    seen: Mutex<Seen>,
}

/// What the names gave when they were first asked ([`FilesRead`]).
#[derive(Debug, Default)]
struct Seen {
    /// Each name of a file, with `None` where no regular file was.
    files: HashMap<PathBuf, Option<Stamp>>,
    /// Each symbolic link followed, with its target; `None` for a name that the system did not
    /// tell of.
    links: HashMap<PathBuf, Option<PathBuf>>,
    /// Whether a name has given two answers, or the system refused to open or read a file.
    changed: bool,
}

/// Records `answer` for `name` in `answers`; whether the name gave another one before.
fn differs<T: PartialEq>(answers: &mut HashMap<PathBuf, T>, name: &Path, answer: T) -> bool {
    match answers.get(name) {
        Some(first) => *first != answer,
        None => {
            answers.insert(name.to_path_buf(), answer);
            false
        }
    }
}

impl FilesRead {
    /// The record, also after a panic of a thread that wrote to it: each write is whole.
    fn seen(&self) -> MutexGuard<'_, Seen> {
        self.seen.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Whether a name now gives another answer than when the database was read: one `stat` for
    /// each name of a file, one `readlink` for each link followed.
    pub(crate) fn changed(&self) -> bool {
        let seen = self.seen();
        seen.changed
            || seen
                .links
                .iter()
                .any(|(link, target)| std::fs::read_link(link).ok() != *target)
            || seen
                .files
                .iter()
                .any(|(file, stamp)| Stamp::at(file) != *stamp)
    }

    /// Forgets the files, for a database that is opened again; the search path stays.
    pub(crate) fn forget(&self) {
        *self.seen() = Seen::default();
    }

    /// The names recorded: of files that were there, of files that were not, and of links.
    #[cfg(test)]
    pub(crate) fn names(&self) -> [Vec<PathBuf>; 3] {
        let seen = self.seen();
        let (there, missing): (Vec<_>, Vec<_>) =
            seen.files.iter().partition(|(_, stamp)| stamp.is_some());
        let names = |files: Vec<(&PathBuf, _)>| files.into_iter().map(|(n, _)| n.clone()).collect();
        [
            names(there),
            names(missing),
            seen.links.keys().cloned().collect(),
        ]
    }
}

thread_local! {
    /// Whether `CURRENT` holds a record. A value with a destructor is registered with the system at
    /// its first use on a thread, a look at it too (some 2,000 instructions on Linux), which a run
    /// without a session does not pay: it reads this flag alone.
    static RECORDS: Cell<bool> = const { Cell::new(false) };

    /// The record of the session's call whose code this thread runs ([`enter`]).
    static CURRENT: RefCell<Option<Arc<FilesRead>>> = const { RefCell::new(None) };
}

/// What `read` gives of the record of this thread's run, `None` where it has none.
#[inline]
fn with_current<R>(read: impl FnOnce(&Arc<FilesRead>) -> R) -> Option<R> {
    if !RECORDS.get() {
        return None;
    }
    CURRENT.with_borrow(|current| current.as_ref().map(read))
}

/// Makes `files` the record of this thread's run; the one that it had.
fn replace(files: Option<Arc<FilesRead>>) -> Option<Arc<FilesRead>> {
    if files.is_none() && !RECORDS.get() {
        return None;
    }
    RECORDS.set(files.is_some());
    CURRENT.replace(files)
}

/// What `read` gives of the metadata of the file `path`, which `ask` asks for before the file's
/// bytes are read, and which the run's record keeps (an error: no file there). A run without a
/// record asks and reads as it would without this function: the record's part is out of line, so
/// that the metadata is not copied for it.
#[inline]
pub(crate) fn metadata_of<R>(
    path: &Path,
    ask: impl FnOnce() -> io::Result<Metadata>,
    read: impl FnOnce(&Metadata) -> R,
) -> io::Result<R> {
    if RECORDS.get() {
        return recorded_metadata(path, ask).map(|metadata| read(&metadata));
    }
    ask().map(|metadata| read(&metadata))
}

/// The metadata of `path` that `ask` gives, recorded ([`metadata_of`]).
#[cold]
#[inline(never)]
fn recorded_metadata(
    path: &Path,
    ask: impl FnOnce() -> io::Result<Metadata>,
) -> io::Result<Metadata> {
    let metadata = ask();
    with_current(|files| {
        let stamp = metadata.as_ref().ok().and_then(Stamp::of);
        let seen = &mut *files.seen();
        seen.changed |= differs(&mut seen.files, path, stamp);
    });
    metadata
}

/// Records what the file `path` is now, for a reader that opens it without asking for its metadata
/// ([`metadata_of`]): called before the opening.
#[inline]
pub(crate) fn note_file(path: &Path) {
    if RECORDS.get() {
        let _ = recorded_metadata(path, || std::fs::metadata(path));
    }
}

/// Records `answer`, what the system gave for the target of the symbolic link `link`; nothing for a
/// name that is no link.
#[inline]
pub(crate) fn note_link(link: &Path, answer: &io::Result<PathBuf>) {
    use io::ErrorKind::{InvalidInput, NotADirectory, NotFound};
    with_current(|files| {
        let target = match answer {
            Ok(target) => Some(target.clone()),
            Err(error) if matches!(error.kind(), InvalidInput | NotADirectory | NotFound) => return,
            Err(_) => None,
        };
        let seen = &mut *files.seen();
        seen.changed |= differs(&mut seen.links, link, target);
    });
}

/// `error`, with which the system refused to open or to read a file of the database: the run's
/// record counts as changed from here on (module doc).
#[cold]
#[inline(never)]
pub(crate) fn failed(error: io::Error) -> io::Error {
    with_current(|files| files.seen().changed = true);
    error
}

/// The working directory and `BLASTDB` of this thread's run: what `read` gives, in a session what
/// it gave at the session's opening.
#[inline]
pub(crate) fn search_environment(read: impl Fn() -> SearchEnvironment) -> SearchEnvironment {
    with_current(|files| files.environment.get_or_init(&read).clone()).unwrap_or_else(&read)
}

/// The record of this thread's run, to hand to the threads that work for the same run.
#[cfg(feature = "parallel")]
pub(crate) fn current() -> Option<Arc<FilesRead>> {
    with_current(Arc::clone)
}

/// A thread made for one search of a run (a worker of its pool) records in that run's record
/// ([`current`] on the thread that made it) for the rest of its life.
#[cfg(feature = "parallel")]
pub(crate) fn adopt(files: Option<Arc<FilesRead>>) {
    replace(files);
}

/// This thread records in `files` (`None`: nowhere) until the guard is dropped, which gives the
/// thread back the record that it had.
pub(crate) fn enter(files: Option<Arc<FilesRead>>) -> FilesReadGuard {
    FilesReadGuard {
        before: replace(files),
    }
}

/// The guard of [`enter`].
#[must_use = "the thread records only while the guard lives"]
pub(crate) struct FilesReadGuard {
    before: Option<Arc<FilesRead>>,
}

impl Drop for FilesReadGuard {
    fn drop(&mut self) {
        replace(self.before.take());
    }
}

#[cfg(test)]
#[path = "files_read_tests.rs"]
mod tests;
