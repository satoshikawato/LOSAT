//! What blastx has written while it waits for its piped query input (line RG item F1c-4): NCBI
//! writes every byte it has made at once and nothing while it searches or waits, so the files it
//! leaves while it is blocked reading the next query batch from a pipe are fixed points of the run.
//! The test feeds `-query -` through a pipe it controls (`BATCH_SIZE=1`: nothing at first, then
//! query 1 and the header line of query 2, then the rest of query 2 and the header of query 3, then
//! the rest), waits at each step until the process sleeps in a read of the pipe with no thread
//! running (a state it cannot leave without more input, not a timer), and compares `-out`, the
//! strategy file and standard output (a file) with the official NCBI BLAST+ 2.17.0's at the same
//! points (`-num_threads 1`, `tests/fixtures/wait_points/<case>.<state>.<file>`, frozen with the
//! same harness; LOSAT's words mapped, `losat::wording`). Standard error is empty at every point
//! in both. The states: before the first read only the prolog that NCBI flushed (outfmt 0: the
//! version line and two line feeds in `-out`; on standard output the whole prolog, as `cin`'s tie
//! flushes `cout` before each read), then each batch's report as NCBI's flushes left it and the
//! requests of the batches read.
//!
//! Linux only: it reads the threads' states and system calls in `/proc`.

#![cfg(all(
    target_os = "linux",
    any(target_arch = "x86_64", target_arch = "aarch64")
))]

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

mod temp_support;

const BIN: &str = env!("CARGO_BIN_EXE_losat");
const QUERY: &str = "tests/fasta/outfmt11/arch_bx_batches.fna";
const DB: &str = "tests/db_search/arch_sprot";
const FIXTURES: &str = "tests/fixtures/wait_points";

/// The number of `read` on this target (`/proc/<pid>/task/<tid>/syscall` starts with it).
#[cfg(target_arch = "x86_64")]
const READ: &str = "0";
#[cfg(target_arch = "aarch64")]
const READ: &str = "63";

/// One case: its fixture name, outfmt, whether it writes a strategy file, and whether the report
/// is on standard output (a file) instead of `-out`.
struct Case {
    id: &'static str,
    outfmt: &'static str,
    strategy: bool,
    stdout: bool,
}

const CASES: [Case; 5] = [
    Case {
        id: "bx.f0",
        outfmt: "0",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "bx.f6",
        outfmt: "6",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "bx.f0.noss",
        outfmt: "0",
        strategy: false,
        stdout: false,
    },
    Case {
        id: "bx.f0.so",
        outfmt: "0",
        strategy: true,
        stdout: true,
    },
    Case {
        id: "bx.f7.so",
        outfmt: "7",
        strategy: false,
        stdout: true,
    },
];

/// The records of a FASTA file, each its lines (with their line feeds).
fn records(text: &[u8]) -> Vec<Vec<&[u8]>> {
    let mut records: Vec<Vec<&[u8]>> = Vec::new();
    for line in text.split_inclusive(|&byte| byte == b'\n') {
        if line.starts_with(b">") {
            records.push(vec![line]);
        } else if let Some(record) = records.last_mut() {
            record.push(line);
        }
    }
    records
}

/// Whether every thread of `pid` sleeps and one of them in a `read` of descriptor 0.
fn blocked_on_input(pid: u32) -> bool {
    let Ok(tasks) = std::fs::read_dir(format!("/proc/{pid}/task")) else {
        return false;
    };
    let mut reading = false;
    for task in tasks.flatten() {
        let path = task.path();
        let Ok(stat) = std::fs::read_to_string(path.join("stat")) else {
            return false;
        };
        let state = stat
            .rfind(')')
            .and_then(|end| stat[end + 1..].trim_start().chars().next());
        if !matches!(state, Some('S' | 'D')) {
            return false;
        }
        let Ok(syscall) = std::fs::read_to_string(path.join("syscall")) else {
            return false;
        };
        let mut fields = syscall.split_whitespace();
        reading |= fields.next() == Some(READ) && fields.next() == Some("0x0");
    }
    reading
}

/// Waits until the run is blocked on its input (twice, 50 ms apart), at most two minutes.
fn wait_blocked(child: &mut Child, case: &str, step: usize) {
    let deadline = Instant::now() + Duration::from_secs(120);
    loop {
        assert!(
            child.try_wait().expect("wait").is_none(),
            "{case}: the run ended at step {step}"
        );
        if blocked_on_input(child.id()) {
            std::thread::sleep(Duration::from_millis(50));
            if blocked_on_input(child.id()) {
                return;
            }
        }
        assert!(
            Instant::now() < deadline,
            "{case}: not blocked on its input at step {step}"
        );
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// Compares the run's files with NCBI's at the state `state`.
fn check_state(case: &Case, state: &str, files: &[(&str, PathBuf)], stderr: &Path) {
    for (name, path) in files {
        let fixture = Path::new(FIXTURES).join(format!("{}.{state}.{name}", case.id));
        let frozen = std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
        let expected = temp_support::expected_losat_bytes(frozen);
        let actual = std::fs::read(path)
            .unwrap_or_else(|error| panic!("{}: {state}: {name} not written: {error}", case.id));
        assert!(
            actual == expected,
            "{}: {state}: {name}: {} B, NCBI {} B",
            case.id,
            actual.len(),
            expected.len()
        );
    }
    let text = std::fs::read(stderr).expect("standard error");
    assert!(
        text.is_empty(),
        "{}: {state}: standard error {:?}",
        case.id,
        String::from_utf8_lossy(&text)
    );
}

fn run_case(case: &Case) {
    let dir = temp_support::unique_dir(case.id);
    let out = dir.path().join("out");
    let ss = dir.path().join("ss");
    let so = dir.path().join("so");
    let stderr = dir.path().join("err");
    let mut command = Command::new(BIN);
    command.args(["blastx", "-query", "-", "-db", DB, "-outfmt", case.outfmt]);
    let mut files: Vec<(&str, PathBuf)> = Vec::new();
    if case.stdout {
        files.push(("so", so.clone()));
    } else {
        command.arg("-out").arg(&out);
        files.push(("out", out.clone()));
    }
    if case.strategy {
        command.arg("-export_search_strategy").arg(&ss);
        files.push(("ss", ss.clone()));
    }
    let _run_files = temp_support::home_and_worker_log(&mut command, case.id);
    let mut child = command
        .env("BATCH_SIZE", "1")
        .stdin(Stdio::piped())
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(std::fs::File::create(&stderr).expect("standard error"))
        .spawn()
        .expect("spawn losat");
    let text = std::fs::read(QUERY).expect("query");
    let records = records(&text);
    assert_eq!(records.len(), 6, "{QUERY}");
    let mut input = child.stdin.take().expect("standard input");
    wait_blocked(&mut child, case.id, 0);
    check_state(case, "s0", &files, &stderr);
    for step in 1..3 {
        let rest = if step == 1 {
            &records[0][..]
        } else {
            &records[step - 1][1..]
        };
        for line in rest.iter().chain(std::iter::once(&records[step][0])) {
            input.write_all(line).expect("feed");
        }
        input.flush().expect("feed");
        wait_blocked(&mut child, case.id, step);
        check_state(case, &format!("s{step}"), &files, &stderr);
    }
    for line in records[2][1..].iter().chain(records[3..].iter().flatten()) {
        input.write_all(line).expect("feed");
    }
    drop(input);
    let status = child.wait().expect("wait");
    assert!(status.success(), "{}: {status}", case.id);
    check_state(case, "final", &files, &stderr);
}

/// No read after the last batch (fix round 1 of line RG item F1c-4, B1): with `-query -` and the
/// report on standard output, NCBI's loop reads `cin` (whose tie writes `cout` whole first) before
/// each next batch, but not after the batch the input ended with: its test of the end answers from
/// the stream's state. So the bytes of the last report that `cout` still holds are written with
/// the epilog, and where standard output (a file at a size limit, `SIGXFSZ` ignored;
/// `BATCH_SIZE=1`, outfmt 0) cannot take them the epilog's write fails: `BLAST failed to write
/// output`, exit status 6 (NCBI BLAST+ 2.17.0 at 8,150 and 8,370 B), not `std::terminate` at a
/// tie's flush; past the epilog's write the failure is the exit's own flush, which nothing
/// checks (exit status 0 at 8,376 B). Standard output, standard error and the exit status equal
/// NCBI's (`tests/fixtures/wait_points/tie_end.f0.fs<NCBI's limit>.{so,err}`; LOSAT runs at the
/// limit that cuts its words of NCBI's bytes at the same place).
#[test]
fn blastx_reads_no_query_input_after_its_last_batch() {
    // (NCBI's size limit, NCBI's exit status)
    for (ncbi_limit, ncbi_status) in [(8150, 6), (8370, 6), (8376, 0)] {
        let id = format!("tie_end.f0.fs{ncbi_limit}");
        let frozen = |name: &str| {
            let fixture = Path::new(FIXTURES).join(format!("{id}.{name}"));
            let bytes =
                std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
            temp_support::expected_losat_bytes(bytes)
        };
        let (expected_so, expected_err) = (frozen("so"), frozen("err"));
        let limit = expected_so.len();
        let dir = temp_support::unique_dir(&id);
        let so = dir.path().join("so");
        let stderr = dir.path().join("err");
        let mut command = Command::new("sh");
        command
            .arg("-c")
            .arg(r#"trap '' XFSZ; l=$1; shift; exec prlimit --fsize="$l" -- "$@""#)
            .arg("sh")
            .arg(limit.to_string())
            .arg(BIN)
            .args(["blastx", "-query", "-", "-db", DB, "-outfmt", "0"])
            .args(["-num_threads", "1"]);
        let _run_files = temp_support::home_and_worker_log(&mut command, &id);
        // The size limit is the process's: the worker log of a `blastx-worker-probe` build goes to
        // the null device, which the limit does not reach (it limits regular files).
        command.env("LOSAT_BLASTX_WORKER_LOG", "/dev/null");
        let status = command
            .env("BATCH_SIZE", "1")
            .stdin(std::fs::File::open(QUERY).expect("query"))
            .stdout(std::fs::File::create(&so).expect("standard output"))
            .stderr(std::fs::File::create(&stderr).expect("standard error"))
            .status()
            .expect("run losat");
        assert_eq!(status.code(), Some(ncbi_status), "{id}: {status}");
        for (name, path, expected) in [("so", &so, &expected_so), ("err", &stderr, &expected_err)] {
            let actual = std::fs::read(path).expect("written");
            assert!(
                actual == *expected,
                "{id}: {name}: {} B {:?}, NCBI {} B",
                actual.len(),
                String::from_utf8_lossy(&actual[actual.len().saturating_sub(120)..]),
                expected.len()
            );
        }
    }
}

#[test]
fn blastx_pipe_wait_points_equal_ncbi() {
    for case in &CASES {
        run_case(case);
    }
}
