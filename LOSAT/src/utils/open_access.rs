//! Whether the file system lets the process open a file, asked without the open
//! ([`open_permits`]): the `-logfile` check's questions whether an output file or a list file
//! opens (`report::run_files::disk_can_create`, `report::log_inputs`), and whether the run's write
//! of an alias file succeeds (`seqdb::alias::run_creates`).
//!
//! NCBI's own question of the file system, `CDirEntry::CheckAccess` (makeblastdb's output
//! folder), is another one: NCBI asks it with `euidaccess`, which glibc answers with `access`
//! where the real and effective IDs are equal (`writedb::build_db::check_access_write`).

use std::path::Path;

use rustix::fs::Access;

// No NCBI counterpart: NCBI makes these opens; LOSAT asks whether they succeed without making
// them.
// rustix 1.1.6: src/backend/linux_raw/fs/syscalls.rs:1428-1480 (`accessat`, `accessat_noflags`)
// glibc 2.39: sysdeps/posix/euidaccess.c:120-161
/// Whether the file system lets the process open `path` for `access` (to read, to write, or to
/// make a file in a folder: write and search), asked as the open asks: with the process's
/// effective user and group IDs and its effective capabilities (`faccessat` with `AT_EACCESS`,
/// which rustix asks with `faccessat2` on Linux 5.8 and later, and with the C library's
/// `faccessat` on macOS). `access` asks with the real IDs, with no capabilities for a user other
/// than root and the permitted ones for root (access(2)): its answer is not the open's for a
/// set-user-ID or set-group-ID run, nor for a run with capabilities whose IDs are equal (probe of
/// 2026-12-22 in a user namespace that kept its capabilities: `access` refused to make a file in a
/// folder of mode 0555, and the open made it).
///
/// Where Linux has no `faccessat2` (before 5.8, or behind a seccomp filter that answers it with
/// `ENOSYS`), the question is `access`'s, not the open's: rustix asks `faccessat` (the real IDs,
/// and capabilities as `access` takes them) where the real and effective IDs are equal, and returns `ENOSYS` where they
/// differ, so only a set-user-ID or set-group-ID run reaches that error here, which then asks
/// `access`: the real IDs, not the ones that its open uses. `access` is also asked where the call
/// fails with `EPERM`, which a seccomp filter gives that answers the calls it does not know with
/// it (the default profiles of older container runtimes), as an immutable file does, which
/// `access` refuses again: there its answer is the open's for a run whose real and effective IDs
/// are equal and that has no capabilities. Taken as refusals, these errors would refuse there
/// opens that NCBI makes: NCBI makes these opens itself, without asking first, and such a filter
/// does not refuse them.
pub(crate) fn open_permits(path: &Path, access: Access) -> bool {
    use rustix::fs::{AtFlags, CWD};
    use rustix::io::Errno;
    match rustix::fs::accessat(CWD, path, access, AtFlags::EACCESS) {
        Ok(()) => true,
        Err(Errno::NOSYS | Errno::PERM) => rustix::fs::access(path, access).is_ok(),
        Err(_) => false,
    }
}
