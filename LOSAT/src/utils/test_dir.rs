//! The directory of the tests' temporary files, the number in their names, the guard that removes
//! a test's directory (`TempDir`), a copy of a fixture database with a UTF8String title
//! (`d4_with_utf8_title`), the name NCBI's database reader gives such a directory (`ncbi_dir`)
//! and its files (`ncbi_path`, `lists_file`, `name_in_dir`), and a path of NCBI's text from Linux
//! as NCBI's code writes it on the platform (`ncbi_platform_path`), and the bind of a Unix socket
//! under a long path (`bind_unix_socket`).
//!
//! No NCBI counterpart for the first four and the last: test plumbing; the product code that needs
//! a temporary directory handles WASI itself (`blastinput::input_files::temporary_directory`).

/// `std::env::temp_dir()` off WASI. On WASI Rust's `temp_dir()` panics ("no filesystem on wasm",
/// `library/std/src/sys/pal/wasip1/os.rs:119` of 1.92), and the panic aborts the whole test binary
/// (`panic=abort` on `wasm32`). There a host gives a module directories only by its preopens, so
/// the `TMPDIR` variable names the directory when it is set and not empty, and `/tmp` is the
/// default (`web/tools/wasi-test-runner.mjs` preopens `/`).
///
/// The tests call this instead of `std::env::temp_dir()`; `clippy.toml` refuses the latter.
pub(crate) fn temp_dir() -> std::path::PathBuf {
    #[cfg(not(target_os = "wasi"))]
    {
        #[allow(clippy::disallowed_methods)] // the one call off WASI; WASI takes the other branch
        std::env::temp_dir()
    }
    #[cfg(target_os = "wasi")]
    {
        match std::env::var_os("TMPDIR") {
            Some(directory) if !directory.is_empty() => std::path::PathBuf::from(directory),
            _ => std::path::PathBuf::from("/tmp"),
        }
    }
}

/// `std::process::id()` off WASI. On WASI Rust's `process::id()` panics ("unsupported",
/// `library/std/src/sys/pal/wasip1/os.rs:131` of 1.92) and the panic aborts the test binary. There
/// the number is made once per process from the clock, so that the tests of two runs at the same
/// time (the sweep of `web/tools/wasi-test-runner.mjs` runs) do not share their directories.
///
/// The tests call this instead of `std::process::id()`; `clippy.toml` refuses the latter.
pub(crate) fn process_id() -> u32 {
    #[cfg(not(target_os = "wasi"))]
    {
        #[allow(clippy::disallowed_methods)] // the one call off WASI; WASI takes the other branch
        std::process::id()
    }
    #[cfg(target_os = "wasi")]
    {
        static ID: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
        *ID.get_or_init(|| {
            let since = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap_or_default();
            // Seconds and nanoseconds folded into 32 bits; a clock that is not unique between two
            // starts gives the same number to both, which only a test run on a coarse clock meets.
            (since.as_secs() as u32).wrapping_mul(1_000_003) ^ since.subsec_nanos()
        })
    }
}

/// Binds a Unix socket at `path`, whatever the length of the directory that holds it. A Unix socket
/// address holds a path of at most 108 bytes on Linux (104 on macOS; `sun_path`), and a path under
/// [`temp_dir`] is longer than that when `TMPDIR` is long. The bind therefore goes through a short
/// symbolic link in `/tmp` to the socket's directory: the socket is made in that directory (Linux
/// and macOS follow a link in a directory component), and the link is removed afterwards.
#[cfg(unix)]
pub(crate) fn bind_unix_socket(
    path: &std::path::Path,
) -> std::io::Result<std::os::unix::net::UnixListener> {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let directory = std::path::absolute(path.parent().expect("a socket path in a directory"))?;
    let name = path.file_name().expect("a socket path with a file name");
    let link = std::path::PathBuf::from(format!(
        "/tmp/losat-sk-{}-{}",
        process_id(),
        NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ));
    // A link of this name that an earlier process of the same id left behind.
    let _ = std::fs::remove_file(&link);
    std::os::unix::fs::symlink(directory, &link)?;
    let listener = std::os::unix::net::UnixListener::bind(link.join(name));
    let _ = std::fs::remove_file(&link);
    listener
}

/// A directory of a test's files, `<temp_dir>/<name>`: made empty when it is made, and removed
/// with what it holds when it is dropped, at the end of the test that holds it, passed or failed.
#[derive(Debug)]
pub(crate) struct TempDir(std::path::PathBuf);

impl TempDir {
    pub(crate) fn new(name: &str) -> Self {
        Self::made(temp_dir().join(name))
    }

    /// The directory `dir`, made empty.
    fn made(dir: std::path::PathBuf) -> Self {
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    /// A directory of its own for each call of the process: `losat-<stem>-<process>-<number>`.
    pub(crate) fn unique(stem: &str) -> Self {
        Self::new(&Self::unique_name(stem))
    }

    /// [`Self::unique`] in the directory `parent` in place of the temporary one (a test whose
    /// paths must be on the disk of the working directory, Windows's other drive than the
    /// temporary directory's on GitHub's runners).
    #[cfg_attr(not(windows), allow(dead_code))]
    pub(crate) fn unique_in(parent: &std::path::Path, stem: &str) -> Self {
        Self::made(parent.join(Self::unique_name(stem)))
    }

    fn unique_name(stem: &str) -> String {
        static COUNTER: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        format!(
            "losat-{stem}-{}-{}",
            process_id(),
            COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        )
    }
}

impl std::ops::Deref for TempDir {
    type Target = std::path::Path;

    fn deref(&self) -> &std::path::Path {
        &self.0
    }
}

impl AsRef<std::path::Path> for TempDir {
    fn as_ref(&self) -> &std::path::Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A copy of the version 4 protein database `tests/blastdbcmd/db/d4` in a directory of its own
/// (`TempDir::unique(stem)`; the database is `<dir>/d4`), whose title of OID 1 (`XP_800001.1 dup
/// one a`) has the tag of a UTF8String where a VisibleString's stands: the version check of an
/// accession that no sequence holds in that version (`XP_800001.3`) reads that header, whose read
/// posts NCBI's warning of a UTF8String.
#[cfg(unix)]
pub(crate) fn d4_with_utf8_title(stem: &str) -> TempDir {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blastdbcmd/db");
    let dir = TempDir::unique(stem);
    for ext in ["pin", "psq", "psd", "psi"] {
        std::fs::copy(
            source.join(format!("d4.{ext}")),
            dir.join(format!("d4.{ext}")),
        )
        .unwrap();
    }
    let index = std::fs::read(dir.join("d4.pin")).unwrap();
    let word = |at: usize| u32::from_be_bytes(index[at..at + 4].try_into().unwrap()) as usize;
    let mut at = 8;
    for _ in 0..2 {
        at += 4 + word(at);
    }
    let first_header = at + 4 + 8 + 4;
    let mut header = std::fs::read(source.join("d4.phr")).unwrap();
    let title = word(first_header + 4) + 6;
    assert_eq!(header[title], 0x1a);
    header[title] = 0x0c;
    std::fs::write(dir.join("d4.phr"), header).unwrap();
    dir
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:820-972
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:325-335
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// `NormalizePath` with `eFollowLinks` reads the symbolic link of each component on Unix only; the
// reader names the databases it opens (and with them their volumes, columns and alias files'
// lists) and the directories of its search path (`BLASTDB`) through it.
/// The directory `dir` as NCBI's database reader names it: its symbolic links followed on Unix,
/// as it is elsewhere. On macOS the temporary directory lies under `/var`, a link to
/// `/private/var`, so NCBI and LOSAT name its files under `/private/var` (Platform checks
/// 45315823856).
pub(crate) fn ncbi_dir(dir: &std::path::Path) -> std::path::PathBuf {
    if cfg!(unix) {
        dir.canonicalize().unwrap()
    } else {
        dir.to_path_buf()
    }
}

/// The file `path` as NCBI's database reader names it: its directory as [`ncbi_dir`] gives it
/// (the path as it is where it names no directory, or a directory that does not exist).
pub(crate) fn ncbi_path(path: &std::path::Path) -> std::path::PathBuf {
    match (path.parent(), path.file_name()) {
        (Some(dir), Some(name)) if dir.is_dir() => ncbi_dir(dir).join(name),
        _ => path.to_path_buf(),
    }
}

/// Whether `list` (paths as bytes: LOSAT's lists of the files that a run looks up or reads, for
/// the refusal of a `-logfile` that names one and for LOSAT Web's reads) holds the file `path` by
/// either of its names: as the test names it, or as the database reader names it ([`ncbi_path`]),
/// which differ only where its directory lies under a symbolic link (macOS's temporary directory).
/// Which name a list holds is not output: the refusals compare files by their identity
/// (`utils::same_file`), and LOSAT Web reads them by name from file systems without links.
pub(crate) fn lists_file(list: &[Vec<u8>], path: &std::path::Path) -> bool {
    let names = [path.to_path_buf(), ncbi_path(path)];
    list.iter().any(|file| {
        names
            .iter()
            .any(|name| file.as_slice() == name.as_os_str().as_encoded_bytes())
    })
}

/// `file` (a path of such a list, as text) without the directory `dir` and the separator after it
/// (as NCBI's code writes them on the platform, [`ncbi_platform_path`]) before it, by either of the
/// directory's names (as [`lists_file`] reads them); `None` for a file outside `dir`.
pub(crate) fn name_in_dir<'a>(file: &'a str, dir: &std::path::Path) -> Option<&'a str> {
    [dir.to_path_buf(), ncbi_dir(dir)]
        .iter()
        .find_map(|dir| file.strip_prefix(&ncbi_platform_path(&format!("{}/", dir.display()))))
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:95-114
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:430-436
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:284-295
// NCBI's code joins the parts of a path with the platform's separator (`DIR_SEPARATOR`, returned
// by `CDirEntry::GetPathSeparator`; `AddTrailingPathSeparator`, `ConcatPath`, `NormalizePath`),
// and its database reader writes every separator of a database's name as that separator
// (`SeqDB_ConvertOSPath`): `\` on Windows, `/` elsewhere.
/// `path`, a path of NCBI's text from Linux or the part of a path that NCBI's code joins, written
/// with `/`, as NCBI's code writes it on this platform: every `/` is `\` on Windows; unchanged
/// elsewhere. A part that NCBI's code writes as it was given (a name as typed) is not passed.
pub(crate) fn ncbi_platform_path(path: &str) -> String {
    path.replace('/', std::path::MAIN_SEPARATOR_STR)
}
