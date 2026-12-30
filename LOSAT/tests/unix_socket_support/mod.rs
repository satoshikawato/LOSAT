//! The bind of a Unix socket under a directory of any length, for the tests that make a socket in
//! their directory under the temporary directory: the library test `seqdb::alias::tests` and
//! `tests/logfile_self_ref.rs` (suite `common`). This file is in `tests/` and pulled into the
//! library test by `#[path]`, as `tests/lib_child_support/` is, so that the library test and the
//! suites share one copy. No NCBI counterpart: test plumbing.
#![cfg(unix)]

use std::io::ErrorKind;
use std::os::unix::net::UnixListener;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Binds a Unix socket at `path`, whatever the length of the directory that holds it. Rust binds
/// only a path shorter than the socket address's `sun_path`, 108 bytes on Linux (104 on macOS), and
/// a path under the temporary directory is not that short when `TMPDIR` is long. The bind
/// therefore goes through a short symbolic link `/tmp/losat-sk-<pid>-<n>` to the socket's
/// directory: the socket is made in that directory (Linux and macOS follow a link in a directory
/// component), and the link is removed afterwards, whether the bind succeeded or not.
///
/// The tests of one binary run at the same time, and each copy of this module counts from 0 (a
/// binary that declared it in two files would hold two copies, and would then need the
/// `clippy::duplicate_mod` allow that `tests/temp_support/mod.rs` carries; today each binary holds
/// one). `symlink` fails on a name that exists (it does not follow it), and the next number is
/// taken then: a link of the same name, another copy's live link or one that a killed process of
/// the same id left behind, is never removed, so a call removes no link but its own.
pub fn bind_unix_socket(path: &Path) -> std::io::Result<UnixListener> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let directory = std::path::absolute(path.parent().expect("a socket path in a directory"))?;
    let name = path.file_name().expect("a socket path with a file name");
    #[allow(clippy::disallowed_methods)] // cfg(unix): never WASI
    let process = std::process::id();
    let link = loop {
        let link = PathBuf::from(format!(
            "/tmp/losat-sk-{process}-{}",
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        match std::os::unix::fs::symlink(&directory, &link) {
            Ok(()) => break link,
            Err(error) if error.kind() == ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error),
        }
    };
    let listener = UnixListener::bind(link.join(name));
    let _ = std::fs::remove_file(&link);
    listener
}
