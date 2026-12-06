//! A pipe that no process can read, for the tests whose child writes to a closed pipe (its standard
//! output or error, or a `-logfile` or `-out` of `/dev/stdout`).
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
