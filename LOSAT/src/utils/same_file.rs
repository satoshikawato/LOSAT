//! Whether two names are one file: the check that a `-logfile` file is not one of the run's
//! input files ([`same_file_target`], [`LogTarget`]: `report::log_inputs`), the canonical
//! path of a directory ([`canonical_path`], `writedb::gi_mask`), and the identity of a folder
//! ([`folder_identity`], `seqdb::alias`: the files of makeprofiledb's removal).
//!
//! Unix compares the device and inode of existing files. Elsewhere (Windows, WASI) two names
//! are the same file when they have the same canonical path ([`canonical_path`]:
//! [`std::fs::canonicalize`]; Windows compares its file identifiers first). WASI has no
//! `canonicalize` in Rust's standard library (`Unsupported`) and its device and inode numbers
//! are an unstable interface (`std::os::wasi::fs::MetadataExt`, `wasi_ext`), so there the path
//! is made absolute against the current directory (`/` of the preopened file system until the
//! program changes it) and resolved name by name as `realpath(3)` resolves it, through symbolic
//! links (line NP WW4b1, 2026-11-27). That form sees every spelling of one path and its
//! symbolic links, but not a hard link to the file (a second name of the same file): such an
//! alias is not one file on WASI.

use std::cell::OnceCell;
use std::io::ErrorKind;
use std::path::{Component, Path, PathBuf};

/// The form of the existing file `path` that two names of one path share, or `None` for a path
/// that does not exist (`metadata` fails) or that cannot be put in that form.
#[cfg_attr(unix, allow(dead_code))] // unix compares device and inode numbers
pub(crate) fn path_identity(path: &Path) -> Option<PathBuf> {
    std::fs::metadata(path).ok()?;
    canonical_path(path)
}

/// The existing entry `path` resolved through symbolic links, as `realpath(3)` resolves it
/// ([`std::fs::canonicalize`]), or `None` where that fails. Where the platform has no
/// `canonicalize` (WASI preview 1, whose files a host gives: LOSAT Web's engine), the same
/// resolution made name by name ([`resolved_by_names`]), so that two names of one file or
/// directory are one path there too. On macOS also `None` where the kernel's own lookup of
/// `path` fails (`stat(2)`; NCBI's code opens files through the kernel): macOS's
/// `realpath(3)` resolves `..`, `.` or a final `/` after a file (`a/file/..` is `a`), which the
/// kernel refuses (`ENOTDIR`) as Linux's does (Platform checks probe 48481441905).
pub(crate) fn canonical_path(path: &Path) -> Option<PathBuf> {
    match std::fs::canonicalize(path) {
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:196-201
        // NCBI's code opens a file through the kernel, never through `realpath(3)`
        // (`CWriteDB_File::Create`: `ofstream::open`, which fails with `ENOTDIR` where a file stands
        // before `..`, `.` or a final `/`, and writes nothing): a path the kernel does not find is
        // no file there.
        #[cfg(target_os = "macos")]
        Ok(_) if std::fs::metadata(path).is_err() => None,
        Ok(canonical) => Some(canonical),
        Err(error) if error.kind() == ErrorKind::Unsupported => resolved_by_names(path),
        Err(_) => None,
    }
}

/// What every name of one existing folder shares ([`folder_identity`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FolderIdentity(FolderKey);

#[cfg(unix)]
type FolderKey = (u64, u64);
#[cfg(not(unix))]
type FolderKey = PathBuf;

/// The identity of the existing folder `folder`, through symbolic links: on Unix its device and
/// inode numbers (`stat(2)`, which reads a relative name in a working directory of any length,
/// also one that `realpath(3)` cannot read), elsewhere its canonical path ([`canonical_path`]);
/// `None` where it cannot be read. A folder has one entry in its parent, so two names with the
/// same identity name one folder.
pub(crate) fn folder_identity(folder: &Path) -> Option<FolderIdentity> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let meta = std::fs::metadata(folder).ok()?;
        Some(FolderIdentity((meta.dev(), meta.ino())))
    }
    #[cfg(not(unix))]
    {
        canonical_path(folder).map(FolderIdentity)
    }
}

/// The most symbolic links that one resolution follows (Linux's `MAXSYMLINKS`; `ELOOP` past it).
const MAX_LINKS: usize = 40;

/// `realpath(3)` of `path` made from its names: absolute from the current directory, each name
/// looked up without following it, a symbolic link replaced by its target (from the root when the
/// target is absolute), `..` taking away the name before it once the links before it are
/// resolved; `None` where a name is missing, where a name or a final `/` follows a file
/// (`ENOTDIR`), or after `MAX_LINKS` links (`ELOOP`).
pub(crate) fn resolved_by_names(path: &Path) -> Option<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir().ok()?.join(path)
    };
    // The names still to resolve, the next one last.
    let mut pending: Vec<std::ffi::OsString> = Vec::new();
    let push = |pending: &mut Vec<std::ffi::OsString>, path: &Path| {
        // A final `/` asks for a directory: kept as a last `.`, which a file may not precede.
        let ends_in_separator = path
            .as_os_str()
            .as_encoded_bytes()
            .last()
            .is_some_and(|&byte| std::path::is_separator(byte.into()));
        if ends_in_separator {
            pending.push(".".into());
        }
        let names: Vec<_> = path
            .components()
            .filter_map(|component| match component {
                Component::Normal(name) => Some(name.to_os_string()),
                Component::ParentDir => Some("..".into()),
                Component::CurDir | Component::RootDir | Component::Prefix(_) => None,
            })
            .collect();
        pending.extend(names.into_iter().rev());
    };
    push(&mut pending, &absolute);
    let mut resolved = PathBuf::from("/");
    let mut links = 0;
    while let Some(name) = pending.pop() {
        if name == "." {
            continue;
        }
        if name == ".." {
            resolved.pop();
            continue;
        }
        let candidate = resolved.join(&name);
        let meta = std::fs::symlink_metadata(&candidate).ok()?;
        if !meta.file_type().is_symlink() {
            if !meta.is_dir() && !pending.is_empty() {
                return None;
            }
            resolved = candidate;
            continue;
        }
        links += 1;
        if links > MAX_LINKS {
            return None;
        }
        let target = std::fs::read_link(&candidate).ok()?;
        if target.is_absolute() {
            resolved = PathBuf::from("/");
        }
        push(&mut pending, &target);
    }
    Some(resolved)
}

/// Whether `log_path` (a file path that `-logfile` would open with `create(true).append(true)`)
/// and `input_path` (an input file path read by the run) refer to the same file or would create
/// and read the same missing file (line WQA D23, `Q-D23=A`): [`LogTarget::same_file`] of a
/// [`LogTarget`] made for this one comparison.
pub(crate) fn same_file_target(log_path: &Path, input_path: &Path) -> bool {
    LogTarget::new(log_path.to_path_buf()).same_file(input_path)
}

/// A file that `-logfile` would open with `create(true).append(true)`, to compare with the input
/// files of a run ([`LogTarget::same_file`]). What the file system holds at its path is read on
/// the first comparison and kept for the next: the check writes nothing between them, so the
/// answers are those of a reading for each comparison, and a run's inputs read it once (line
/// WQA D41).
pub(crate) struct LogTarget {
    path: PathBuf,
    /// What is at `path`, read on the first comparison.
    state: OnceCell<LogState>,
}

/// What [`LogTarget`] read at its path.
enum LogState {
    /// An existing file (`metadata`, through symbolic links).
    Exists(std::fs::Metadata),
    /// Nothing exists there: the path after its chain of dangling symbolic links
    /// ([`missing_target_chain`]) with, made where a comparison needs it, that path resolved
    /// ([`resolve_chain_parent`]); `None` where opening the path creates no file.
    Missing(Option<(PathBuf, OnceCell<Option<PathBuf>>)>),
}

impl LogTarget {
    /// The file of the path `path`, not read yet.
    pub(crate) fn new(path: PathBuf) -> Self {
        Self {
            path,
            state: OnceCell::new(),
        }
    }

    /// The path of the file.
    pub(crate) fn path(&self) -> &Path {
        &self.path
    }

    fn state(&self) -> &LogState {
        self.state
            .get_or_init(|| match std::fs::metadata(&self.path) {
                Ok(meta) => LogState::Exists(meta),
                Err(_) => LogState::Missing(
                    missing_target_chain(&self.path).map(|chained| (chained, OnceCell::new())),
                ),
            })
    }

    /// Whether this file and `input_path` (an input file path read by the run) are the same file
    /// or would create and read the same missing file (line WQA D23, `Q-D23=A`).
    ///
    /// - Directories and character devices (such as `/dev/null` or `/dev/stderr`) return `false`.
    /// - When both paths exist: Unix compares `(dev, ino)` (handling symlinks, hard links, relative
    ///   paths, and case-insensitive file systems); Windows compares `GetFileInformationByHandle`
    ///   volume/index IDs with a `path_identity` fallback; WASI compares `path_identity`.
    /// - When neither path exists yet: both paths resolve dangling symlinks (up to 40 hops) and
    ///   canonicalize their existing parent directory (falling back to `lexical_absolute`), so
    ///   `-logfile missing.fa` matching a missing `-query missing.fa` (or via a symlink directory
    ///   or dangling symlink) is also caught before `-logfile` creates the file. The input's own
    ///   entry is read first (`lstat`): no entry is its own chain, an entry that is not a link
    ///   exists. The last names come next: the resolved paths end in them, so where they differ
    ///   as [`paths_equal`] compares them ([`last_names_differ`]), so do the paths, and no
    ///   directory is resolved.
    pub(crate) fn same_file(&self, input_path: &Path) -> bool {
        match self.state() {
            LogState::Exists(log_meta) => {
                let Ok(input_meta) = std::fs::metadata(input_path) else {
                    return false;
                };
                if log_meta.is_dir() || input_meta.is_dir() {
                    return false;
                }
                #[cfg(unix)]
                {
                    use std::os::unix::fs::{FileTypeExt, MetadataExt};
                    if log_meta.file_type().is_char_device() {
                        return false;
                    }
                    (log_meta.dev(), log_meta.ino()) == (input_meta.dev(), input_meta.ino())
                }
                #[cfg(windows)]
                {
                    if let (Some(a), Some(b)) =
                        (windows_file_id(&self.path), windows_file_id(input_path))
                    {
                        return a == b;
                    }
                    path_identity(&self.path)
                        .zip(path_identity(input_path))
                        .is_some_and(|(a, b)| a == b)
                }
                #[cfg(not(any(unix, windows)))]
                {
                    path_identity(&self.path)
                        .zip(path_identity(input_path))
                        .is_some_and(|(a, b)| a == b)
                }
            }
            LogState::Missing(None) => false,
            LogState::Missing(Some((chained, resolved))) => {
                // The input's own entry (`lstat`) first: it decides most inputs alone.
                let linked;
                let input = match std::fs::symlink_metadata(input_path) {
                    // Nothing there, not even a link: `stat` fails too, and the chain of the
                    // input is the input itself (`missing_target_chain` stops at once).
                    Err(_) => input_path,
                    // An entry that is not a link: `stat` reads that same entry, so the input
                    // exists. Not on Windows, where a reparse point that is not a link
                    // (`is_symlink`: a name surrogate) can fail to open through it (`metadata`):
                    // the steps below answer there.
                    Ok(entry) if !entry.file_type().is_symlink() && !cfg!(windows) => {
                        return false;
                    }
                    Ok(_) => {
                        if std::fs::metadata(input_path).is_ok() {
                            return false;
                        }
                        let Some(chain) = missing_target_chain(input_path) else {
                            return false;
                        };
                        linked = chain;
                        linked.as_path()
                    }
                };
                if last_names_differ(chained, input) {
                    return false;
                }
                let Some(log) = resolved.get_or_init(|| resolve_chain_parent(chained)) else {
                    return false;
                };
                resolve_chain_parent(input).is_some_and(|input| paths_equal(log, &input))
            }
        }
    }

    /// [`Self::same_file`] of `input_path`, which the caller has just read through symbolic links
    /// and found to be no regular file there where `not_a_file` (`seqdb::alias::exists` false:
    /// the walk of a search path, `seqdb::taxdb::read_paths`). Where this file is an existing
    /// regular file, that reading answers `false`: one file is of one type, so the existing
    /// branch of [`Self::same_file`] (the same device and inode, file identifier or canonical
    /// path) answers `false` for an input that is missing or not a regular file, and the input is
    /// not read again. Anything else is [`Self::same_file`]'s: a log that is a FIFO or a socket
    /// is the same file as an input that is that FIFO or socket, a missing log can be created at
    /// a missing input's path.
    pub(crate) fn same_file_read(&self, input_path: &Path, not_a_file: bool) -> bool {
        if not_a_file && matches!(self.state(), LogState::Exists(meta) if meta.is_file()) {
            return false;
        }
        self.same_file(input_path)
    }
}

/// On Windows, the `(volume_serial, index_high, index_low)` file identifier of an existing file
/// via `GetFileInformationByHandle`, catching hard links as well as symlinks and 8.3 names. `None`
/// where the file system gives none (index 0) or no unique one (all ones; MS-FSCC 2.1.9): some
/// network drives give 0 for every file.
#[cfg(windows)]
fn windows_file_id(path: &Path) -> Option<(u32, u32, u32)> {
    use std::os::windows::fs::OpenOptionsExt;
    use std::os::windows::io::AsRawHandle;
    use windows_sys::Win32::Foundation::HANDLE;
    use windows_sys::Win32::Storage::FileSystem::{
        GetFileInformationByHandle, BY_HANDLE_FILE_INFORMATION, FILE_SHARE_DELETE, FILE_SHARE_READ,
        FILE_SHARE_WRITE,
    };
    let file = std::fs::OpenOptions::new()
        .read(true)
        .share_mode(FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE)
        .open(path)
        .ok()?;
    let mut info = BY_HANDLE_FILE_INFORMATION::default();
    // SAFETY: `file` holds a valid open handle and `info` is a writable struct of the right type.
    let ok = unsafe { GetFileInformationByHandle(file.as_raw_handle() as HANDLE, &mut info) };
    let index = (info.nFileIndexHigh, info.nFileIndexLow);
    (ok != 0 && index != (0, 0) && index != (u32::MAX, u32::MAX)).then_some((
        info.dwVolumeSerialNumber,
        info.nFileIndexHigh,
        info.nFileIndexLow,
    ))
}

/// The name of the file that opening `log_path` for writing creates (`create(true)`): the last
/// name of its target through dangling symbolic links, `None` where the target exists or the path
/// names no file. A name to look for, which [`same_file_target`] of `log_path` and the entry
/// confirms (of two missing paths it compares their targets): where nothing is at `log_path`, not
/// even a link, its target is `log_path`, whose last name this is without resolving its folder.
pub(crate) fn created_file_name(log_path: &Path) -> Option<std::ffi::OsString> {
    match std::fs::symlink_metadata(log_path) {
        Err(_) => return log_path.file_name().map(std::ffi::OsStr::to_os_string),
        Ok(_) if std::fs::metadata(log_path).is_ok() => return None,
        Ok(_) => {}
    }
    Some(
        resolve_missing_target(log_path)?
            .file_name()?
            .to_os_string(),
    )
}

/// Resolves a non-existent file path (possibly through dangling symlinks or a symlinked parent
/// directory) to its canonical parent directory joined with the final file name, or `None` if the
/// path ends in a directory component (`.`, `..`, or root) or exceeds the symlink hop limit.
fn resolve_missing_target(path: &Path) -> Option<PathBuf> {
    resolve_chain_parent(&missing_target_chain(path)?)
}

/// The path that opening the missing `path` for writing creates, its folder not resolved: `path`
/// after its chain of dangling symbolic links (up to 40 hops); `None` where the chain ends at an
/// existing entry (a directory, or a link after the 40th hop) or at a path without a last name
/// (`.`, `..`, the root).
fn missing_target_chain(path: &Path) -> Option<PathBuf> {
    const MAX_HOPS: usize = 40;
    let mut current = path.to_path_buf();
    let mut hops = 0;
    // The entry at the end of the chain (`lstat`), read once.
    let end = loop {
        match std::fs::symlink_metadata(&current) {
            Ok(meta) if meta.file_type().is_symlink() && hops < MAX_HOPS => {
                hops += 1;
                let target = std::fs::read_link(&current).ok()?;
                current = if target.is_absolute() {
                    target
                } else {
                    match current.parent() {
                        Some(parent) if !parent.as_os_str().is_empty() => parent.join(target),
                        _ => target,
                    }
                };
            }
            end => break end,
        }
    };
    if end.is_ok_and(|meta| meta.file_type().is_symlink() || meta.is_dir()) {
        return None;
    }
    current.file_name()?;
    Some(current)
}

/// `chained` (a path of [`missing_target_chain`]) with its folder resolved: the canonical path of
/// its parent (`.` where it has none; made absolute by name where that does not resolve,
/// [`lexical_absolute`]) joined with its last name.
fn resolve_chain_parent(chained: &Path) -> Option<PathBuf> {
    let file_name = chained.file_name()?;
    let parent = match chained.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    let resolved_parent = match canonical_path(parent) {
        Some(canonical) => canonical,
        None => lexical_absolute(parent)?,
    };
    Some(resolved_parent.join(file_name))
}

/// Whether [`paths_equal`] folds the ASCII case of the last names it compares: on Windows. The
/// forms `_by` take the rule as an argument, so that the tests check both rules on every platform.
const FOLD_NAME_CASE: bool = cfg!(windows);

/// Whether the last names of the paths `a` and `b` of [`missing_target_chain`] differ as
/// [`paths_equal`] compares them ([`last_names_differ_by`] with [`FOLD_NAME_CASE`]).
fn last_names_differ(a: &Path, b: &Path) -> bool {
    last_names_differ_by(a, b, FOLD_NAME_CASE)
}

/// Whether the last names of `a` and `b` differ as [`paths_equal_by`] compares them with
/// `fold_case` ([`names_equal`]): the paths that [`resolve_chain_parent`] makes of `a` and `b`
/// end in these names, so they differ too, whatever their folders resolve to. `true` where one
/// has no last name (`.`, `..`, the root; a missing input that is its own chain): opening it
/// creates no file ([`missing_target_chain`] and [`resolve_chain_parent`] give `None`).
fn last_names_differ_by(a: &Path, b: &Path, fold_case: bool) -> bool {
    let (Some(a), Some(b)) = (a.file_name(), b.file_name()) else {
        return true;
    };
    !names_equal(a, b, fold_case)
}

/// Compares two resolved non-existent target paths, folding ASCII case on Windows
/// ([`paths_equal_by`] with [`FOLD_NAME_CASE`]).
fn paths_equal(a: &Path, b: &Path) -> bool {
    paths_equal_by(a, b, FOLD_NAME_CASE)
}

/// Compares two resolved non-existent target paths: as [`Path`]s, or where `fold_case`, their
/// folders as [`Path`]s and their last names with ASCII case folded ([`names_equal`]).
fn paths_equal_by(a: &Path, b: &Path, fold_case: bool) -> bool {
    if !fold_case {
        return a == b;
    }
    let (Some(a_parent), Some(b_parent)) = (a.parent(), b.parent()) else {
        return a == b;
    };
    let (Some(a_name), Some(b_name)) = (a.file_name(), b.file_name()) else {
        return a == b;
    };
    a_parent == b_parent && names_equal(a_name, b_name, true)
}

/// Whether two last names are one name: byte for byte, or with ASCII case folded where
/// `fold_case`.
fn names_equal(a: &std::ffi::OsStr, b: &std::ffi::OsStr, fold_case: bool) -> bool {
    if fold_case {
        a.as_encoded_bytes()
            .eq_ignore_ascii_case(b.as_encoded_bytes())
    } else {
        a == b
    }
}

/// `path` made absolute against the current directory, with `.` dropped and each `..` removing
/// the component before it (none at the root), by name only.
fn lexical_absolute(path: &Path) -> Option<PathBuf> {
    let joined = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir().ok()?.join(path)
    };
    let mut resolved = PathBuf::new();
    for component in joined.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                resolved.pop();
            }
            other => resolved.push(other),
        }
    }
    Some(resolved)
}

#[cfg(test)]
#[path = "same_file_tests.rs"]
mod tests;
