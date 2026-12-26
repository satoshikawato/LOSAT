//! A library test (a unit test of `src/`) that needs environment variables which the library reads
//! from the process's environment (`BATCH_SIZE`, `PRE_FETCH_SEQS_LIMIT`, as NCBI BLAST+ does), or a
//! process where no other test opens a file (`seqdb::file`'s growth of the table of open files):
//! the tests of one binary run in threads of one process, so such a test runs its body in a child
//! process of its test binary, which runs only that test, with those variables. This file is in
//! `tests/` and pulled into the library test by `#[path]` at the crate root (`src/lib.rs`), as
//! `tests/windows_text_mode_support/` is: `tests/check_pure_rust_runtime_boundary.py` guards the
//! runtime code of `src/`, and a test that re-runs its own test binary is not runtime code. No
//! NCBI counterpart.

use std::process::Command;

/// The variable that marks the child process, whose test runs its body.
const CHILD: &str = "LOSAT_TEST_CHILD";

/// The variable that marks the process between the test's and its child
/// (`in_child_of_small_process`), which only starts the child.
#[cfg(target_os = "linux")]
const STARTER: &str = "LOSAT_TEST_CHILD_STARTER";

/// Whether this process is the child (the test runs its body); else runs the test `test` of the
/// module `module` (its `module_path!()`) in a child process of this test binary, with the
/// variables `vars` and without the variables of `vars`' names that this process has, fails where
/// the child fails, and is `false` (the test returns).
pub fn in_child(module: &str, test: &str, vars: &[(&str, &str)]) -> bool {
    if std::env::var_os(CHILD).is_some() {
        return true;
    }
    run_test(module, test, vars, CHILD);
    false
}

/// `in_child` without variables, for a test of the size of the table of open files (`table_size`):
/// the child starts with Linux's smallest table, 64 descriptors, whatever this process holds. Linux
/// sizes the table of a new process by the highest descriptor open in the process that starts it
/// (the kernel's `dup_fd`), and the tests that run beside this one can hold 64 or more, as can the
/// program that started them all (a CI runner's steps get descriptors of 128 or more): so a process
/// between the two, which holds only the standard streams (`close_inherited_files`) and the pipes
/// of the child's output, starts the child.
#[cfg(target_os = "linux")]
pub fn in_child_of_small_process(module: &str, test: &str) -> bool {
    if std::env::var_os(CHILD).is_none() {
        if std::env::var_os(STARTER).is_none() {
            run_test(module, test, &[], STARTER);
            return false;
        }
        close_inherited_files();
    }
    in_child(module, test, &[])
}

/// Closes every descriptor of this process past the standard streams. A test process's own files
/// are closed at the start of a process that it starts (close-on-exec), but those that it got from
/// its parent without that mark pass on through every process.
#[cfg(target_os = "linux")]
fn close_inherited_files() {
    let open: Vec<i32> = std::fs::read_dir("/proc/self/fd")
        .expect("/proc/self/fd")
        .map(|entry| entry.expect("a descriptor").file_name())
        .map(|name| {
            name.to_str()
                .and_then(|n| n.parse().ok())
                .expect("a number")
        })
        .collect();
    for descriptor in open.into_iter().filter(|&descriptor| descriptor > 2) {
        // SAFETY: this process runs one test, which has opened nothing yet, so nothing in it owns
        // the descriptor. The listing's own, closed above, gives an error, which is no matter.
        let _ = unsafe { rustix::io::try_close(descriptor) };
    }
}

/// Runs the test `test` of `module` in a process of this test binary with the variables `vars` and
/// the variable `mark`, and fails where that process fails or runs no test.
fn run_test(module: &str, test: &str, vars: &[(&str, &str)], mark: &str) {
    let name = match module.split_once("::") {
        Some((_, path)) => format!("{path}::{test}"),
        None => test.to_string(),
    };
    let mut command = Command::new(std::env::current_exe().expect("test binary"));
    for (variable, _) in vars {
        command.env_remove(variable);
    }
    let output = command
        .envs(vars.iter().copied())
        .env(mark, "1")
        .args([
            name.as_str(),
            "--exact",
            "--nocapture",
            "--test-threads",
            "1",
        ])
        .output()
        .expect("run the child");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success(),
        "child {name} failed: {stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        stdout.contains(" 1 passed;"),
        "child {name} ran no test: {stdout}"
    );
}

/// The size of the process's table of open files (`FDSize` of `/proc/self/status`), which grows
/// where an opening takes a descriptor past it: the tests of the room that a search makes for its
/// files before its threads start, each in a child process of its own (Linux).
#[cfg(target_os = "linux")]
pub fn table_size() -> usize {
    let status = std::fs::read_to_string("/proc/self/status").expect("/proc/self/status");
    status
        .lines()
        .find_map(|line| line.strip_prefix("FDSize:"))
        .expect("an FDSize line")
        .trim()
        .parse()
        .expect("a size")
}
