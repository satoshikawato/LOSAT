//! A pipe that no process can read, for the tests whose child writes to a closed pipe (its standard
//! output or error, or a `-logfile` or `-out` of `/dev/stdout`), and whether NCBI's posts reach a
//! `-logfile` of `/dev/stdout` or `/dev/stderr` at all on this host ([`dev_log_posts_dropped`]).
//!
//! `std::io::pipe()` and then `drop(reader)` alone do not make one in a test binary that runs its
//! tests on several threads of one process (`cargo test`): a child that another test's thread
//! spawns between the two gets a copy of the read end, which it closes only at its exec
//! (`O_CLOEXEC`). While that copy lives the pipe has a reader, so the write of the test's own child
//! does not fail where it should (2026-12-05, `cargo test --test common` under load:
//! `makeblastdb_closed_pipe::a_post_on_a_closed_standard_error_ends_the_build_where_ncbis_ends`
//! ended with exit status 1 where 6 was expected, and passed alone). Once the test has dropped its
//! own read end no later fork can copy it, so it is enough to wait until the copies made before are
//! closed: [`until_no_reader`] writes one byte until the write fails with `BrokenPipe`. The test
//! process ignores SIGPIPE (the Rust runtime sets `SIG_IGN`), so the write returns the error; a
//! write that blocks because the pipe is full wakes with it when the last copy is closed. nextest
//! runs each test in a process of its own, where only the test's own threads can make such a copy.
#![cfg(unix)]

use std::io::{ErrorKind, PipeWriter, Write};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// The writing end of a pipe that no process can read: a child's write to it fails with EPIPE (or
/// SIGPIPE, which ends a child that does not ignore it).
pub(crate) fn closed_pipe() -> Stdio {
    let (reader, writer) = std::io::pipe().expect("make a pipe");
    drop(reader);
    until_no_reader(&writer);
    writer.into()
}

/// Returns once no process holds a reading end of the pipe of `writer`, which the test has dropped
/// its own of. A write that succeeds means that a child spawned by another thread still holds a copy
/// it has not yet closed at its exec; the bytes stay in the pipe, which nobody reads.
pub(crate) fn until_no_reader(mut writer: &PipeWriter) {
    loop {
        match writer.write(b"\n") {
            Err(error) if error.kind() == ErrorKind::BrokenPipe => return,
            Err(error) if error.kind() == ErrorKind::Interrupted => {}
            Ok(_) => std::thread::sleep(Duration::from_millis(1)),
            Err(error) => panic!("write to the pipe to learn whether it has a reader: {error}"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6601-6613
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:4819-4830, 5262-5264
/// Whether NCBI's programs on this host drop every post to a `-logfile` of `/dev/stdout` or
/// `/dev/stderr`: `Reopen` keeps no handle where the log's directory, `/dev/`, has less than
/// 20 KiB free (`CFileUtil::GetFreeDiskSpace`: `statfs`'s `f_bsize * f_bavail`, a 64-bit product),
/// and LOSAT's `open_log_file` gives no message there either. macOS's devfs reports no free block
/// (NCBI BLAST+ 2.17.0's official macOS binaries, arm64 and x64, probe run 48470506653 of
/// 2026-12-10: `f_bsize` 512, `f_bavail` 0); Linux's devtmpfs reports the free memory. Where
/// `statfs` fails the posts are kept, as NCBI ignores its exception.
pub(crate) fn dev_log_posts_dropped() -> bool {
    match rustix::fs::statfs("/dev/") {
        // The fields' types differ between the platforms; `as` converts as C's `(Uint8)` does.
        #[allow(clippy::unnecessary_cast)]
        Ok(stat) => (stat.f_bsize as u64).wrapping_mul(stat.f_bavail as u64) < 20 * 1024,
        Err(_) => false,
    }
}

#[test]
fn the_wait_ends_when_the_last_copy_of_the_reader_is_closed() {
    let (reader, writer) = std::io::pipe().unwrap();
    let start = Instant::now();
    // A child that holds a copy of the read end (its standard input) for 0.2 s, as another test's
    // child holds one until its exec; the command, and with it the test's own read end, is dropped
    // at the end of the statement.
    let mut holder = Command::new("sleep")
        .arg("0.2")
        .stdin(reader)
        .spawn()
        .expect("run sleep");
    until_no_reader(&writer);
    assert!(
        start.elapsed() >= Duration::from_millis(200),
        "the wait ended while the child held the reader"
    );
    assert!(holder.wait().unwrap().success());
    assert_eq!(
        (&writer).write(b"\n").unwrap_err().kind(),
        ErrorKind::BrokenPipe
    );
}
