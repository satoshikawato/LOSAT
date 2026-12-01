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
//! TBLASTN's batches are checked the same way with `-subject`
//! (`tblastn_pipe_wait_points_equal_ncbi`), with `-query -` and with `-query /dev/stdin`, which
//! NCBI's bytes do not tell apart at any point.
//!
//! The posts of BLASTN's and TBLASTX's batches are checked the same way on standard error
//! (`blastn_tblastx_posts_wait_points_equal_ncbi`): a FIFO that the test fills before the run, so
//! the run's first post blocks; and their first search strategy request on the strategy file
//! (`blastn_tblastx_write_their_first_request_before_their_first_search`), where the CPU time the
//! run has used shows that its first search comes after it, as NCBI's.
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

mod llvm_profile;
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
/// The numbers of `write` and `writev` on this target.
#[cfg(target_arch = "x86_64")]
const WRITES: [&str; 2] = ["1", "20"];
#[cfg(target_arch = "aarch64")]
const WRITES: [&str; 2] = ["64", "66"];
/// `O_NONBLOCK` (the same on both targets).
const O_NONBLOCK: i32 = 0o4000;
/// `O_ACCMODE` and `O_WRONLY` (the same on both targets).
const O_ACCMODE: u32 = 0o3;
const O_WRONLY: u32 = 0o1;

/// What a case runs: the program with its subjects, and the query file that the test feeds it
/// through the pipe.
struct Program {
    args: [&'static str; 3],
    query: &'static str,
}

/// BLASTX on `DB`, the six queries of `QUERY`.
const BLASTX: Program = Program {
    args: ["blastx", "-db", DB],
    query: QUERY,
};

/// TBLASTN on the subjects of `QUERY`, the three protein queries of `tbn.faa` (`posts.p2.faa`
/// without its line of invalid letters).
const TBLASTN: Program = Program {
    args: ["tblastn", "-subject", QUERY],
    query: "tests/fixtures/wait_points/tbn.faa",
};

/// One case: its fixture name, program, outfmt, whether it writes a strategy file, and whether the
/// report is on standard output (a file) instead of `-out`.
struct Case {
    id: &'static str,
    program: &'static Program,
    outfmt: &'static str,
    strategy: bool,
    stdout: bool,
}

const CASES: [Case; 5] = [
    Case {
        id: "bx.f0",
        program: &BLASTX,
        outfmt: "0",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "bx.f6",
        program: &BLASTX,
        outfmt: "6",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "bx.f0.noss",
        program: &BLASTX,
        outfmt: "0",
        strategy: false,
        stdout: false,
    },
    Case {
        id: "bx.f0.so",
        program: &BLASTX,
        outfmt: "0",
        strategy: true,
        stdout: true,
    },
    Case {
        id: "bx.f7.so",
        program: &BLASTX,
        outfmt: "7",
        strategy: false,
        stdout: true,
    },
];

/// TBLASTN's cases (`tblastn_pipe_wait_points_equal_ncbi`).
const TBLASTN_CASES: [Case; 3] = [
    Case {
        id: "tbn.f0",
        program: &TBLASTN,
        outfmt: "0",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "tbn.f6",
        program: &TBLASTN,
        outfmt: "6",
        strategy: true,
        stdout: false,
    },
    Case {
        id: "tbn.f7.so",
        program: &TBLASTN,
        outfmt: "7",
        strategy: true,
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

/// Whether every thread of `pid` sleeps and one of them in one of the system calls `calls` on the
/// descriptor `descriptor` (`/proc/<pid>/task/<tid>/syscall`'s first two fields: `READ` and `0x0`
/// for the input).
fn blocked_in(pid: u32, calls: &[&str], descriptor: &str) -> bool {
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
        reading |= fields.next().is_some_and(|call| calls.contains(&call))
            && fields.next() == Some(descriptor);
    }
    reading
}

/// Waits until the run is blocked on its input (twice, 50 ms apart), at most two minutes.
fn wait_blocked(child: &mut Child, case: &str, step: usize) {
    wait_blocked_in(child, case, step, &[READ], "0x0");
}

/// Waits until the run is blocked in one of `calls` on `descriptor` (`blocked_in`; twice, 50 ms
/// apart), at most two minutes.
fn wait_blocked_in(child: &mut Child, case: &str, step: usize, calls: &[&str], descriptor: &str) {
    let deadline = Instant::now() + Duration::from_secs(120);
    loop {
        assert!(
            child.try_wait().expect("wait").is_none(),
            "{case}: the run ended at step {step}"
        );
        if blocked_in(child.id(), calls, descriptor) {
            std::thread::sleep(Duration::from_millis(50));
            if blocked_in(child.id(), calls, descriptor) {
                return;
            }
        }
        assert!(
            Instant::now() < deadline,
            "{case}: not blocked in {calls:?} on {descriptor} at step {step}\n{}",
            process_state(child.id())
        );
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// The open flags of `pid`'s descriptor `descriptor` (`/proc/<pid>/fdinfo/<descriptor>`'s
/// `flags`, octal).
fn open_flags(pid: u32, descriptor: &str) -> Option<u32> {
    let info = std::fs::read_to_string(format!("/proc/{pid}/fdinfo/{descriptor}")).ok()?;
    let flags = info.lines().find_map(|line| line.strip_prefix("flags:"))?;
    u32::from_str_radix(flags.trim(), 8).ok()
}

/// What `/proc` shows of `pid`, for a wait that failed: each thread's state, system call
/// (`syscall`) and wait channel (`wchan`), then each descriptor, the file it names and its open
/// flags (octal), so that the failure names where the run was.
fn process_state(pid: u32) -> String {
    let read = |path: PathBuf| {
        std::fs::read_to_string(path).map_or_else(
            |error| format!("({error})"),
            |text| text.trim_end().to_owned(),
        )
    };
    let entries = |dir: String| {
        let mut names: Vec<String> = std::fs::read_dir(dir)
            .map(|entries| {
                entries
                    .flatten()
                    .filter_map(|entry| entry.file_name().into_string().ok())
                    .collect()
            })
            .unwrap_or_default();
        names.sort_by_key(|name| name.parse::<u64>().unwrap_or(u64::MAX));
        names
    };
    let mut lines = Vec::new();
    for task in entries(format!("/proc/{pid}/task")) {
        let path = PathBuf::from(format!("/proc/{pid}/task/{task}"));
        let stat = read(path.join("stat"));
        let state = stat
            .rfind(')')
            .and_then(|end| stat[end + 1..].split_whitespace().next())
            .unwrap_or("?");
        lines.push(format!(
            "thread {task}: state {state}, syscall {}, wchan {}",
            read(path.join("syscall")),
            read(path.join("wchan"))
        ));
    }
    for descriptor in entries(format!("/proc/{pid}/fd")) {
        let target = std::fs::read_link(format!("/proc/{pid}/fd/{descriptor}"))
            .map_or_else(|error| format!("({error})"), |target| format!("{target:?}"));
        let flags = open_flags(pid, &descriptor).map_or_else(|| "?".into(), |f| format!("{f:o}"));
        lines.push(format!("descriptor {descriptor}: {target}, flags {flags}"));
    }
    if lines.is_empty() {
        lines.push(format!("no /proc/{pid}"));
    }
    lines.join("\n")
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

/// One run of `case` at `threads` threads with its queries from a pipe, `-query input` (`-`, or
/// `/dev/stdin`): before any input (state `s0`), then at each `k` of `pauses` the test writes the
/// queries up to query `k` and the header line of query `k + 1` (state `s<k>`: the run has searched
/// and written batch `k` and reads batch `k + 1`), then the rest (`final`).
fn run_case(case: &Case, input: &str, threads: &str, pauses: &[usize], env: &[(&str, &str)]) {
    let id = match input {
        "-" => format!("{}.t{threads}", case.id),
        _ => format!("{}.t{threads}.named", case.id),
    };
    let dir = temp_support::unique_dir(&id);
    let out = dir.path().join("out");
    let ss = dir.path().join("ss");
    let so = dir.path().join("so");
    let stderr = dir.path().join("err");
    let mut command = Command::new(BIN);
    let [program, subjects @ ..] = case.program.args;
    command.args([program, "-query", input]).args(subjects);
    command.args(["-outfmt", case.outfmt, "-num_threads", threads]);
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
    let _run_files = temp_support::home_and_worker_log(&mut command, &id);
    let mut child = command
        .envs(env.iter().copied())
        .env("BATCH_SIZE", "1")
        .stdin(Stdio::piped())
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(std::fs::File::create(&stderr).expect("standard error"))
        .spawn()
        .expect("spawn losat");
    let text = std::fs::read(case.program.query).expect("query");
    let records = records(&text);
    assert!(
        pauses.iter().all(|&pause| pause < records.len()),
        "{}",
        case.program.query
    );
    let lines: Vec<&[u8]> = records.iter().flatten().copied().collect();
    let mut pipe = child.stdin.take().expect("standard input");
    let descriptor = match input {
        "-" => "0x0".to_string(),
        _ => input_descriptor(&mut child, &id),
    };
    wait_blocked_in(&mut child, &id, 0, &[READ], &descriptor);
    check_state(case, "s0", &files, &stderr);
    let mut fed = 0;
    for &pause in pauses {
        let through = records[..pause].iter().map(Vec::len).sum::<usize>() + 1;
        for line in &lines[fed..through] {
            pipe.write_all(line).expect("feed");
        }
        fed = through;
        pipe.flush().expect("feed");
        wait_blocked_in(&mut child, &id, pause, &[READ], &descriptor);
        check_state(case, &format!("s{pause}"), &files, &stderr);
    }
    for line in &lines[fed..] {
        pipe.write_all(line).expect("feed");
    }
    drop(pipe);
    let status = child.wait().expect("wait");
    assert!(status.success(), "{id}: {status}");
    check_state(case, "final", &files, &stderr);
}

/// The descriptor, other than standard input, on which the run has opened its standard input's
/// pipe (`-query /dev/stdin`), as `/proc/<pid>/syscall` prints it (`0x3`); at most two minutes.
fn input_descriptor(child: &mut Child, id: &str) -> String {
    let pid = child.id();
    let deadline = Instant::now() + Duration::from_secs(120);
    loop {
        assert!(
            child.try_wait().expect("wait").is_none(),
            "{id}: the run ended before it opened its input"
        );
        let pipe = std::fs::read_link(format!("/proc/{pid}/fd/0")).expect("standard input");
        for entry in std::fs::read_dir(format!("/proc/{pid}/fd"))
            .into_iter()
            .flatten()
            .flatten()
        {
            let descriptor = entry
                .file_name()
                .to_str()
                .and_then(|name| name.parse::<u32>().ok());
            if let Some(descriptor @ 1..) = descriptor {
                if std::fs::read_link(entry.path()).is_ok_and(|target| target == pipe) {
                    return format!("{descriptor:#x}");
                }
            }
        }
        assert!(Instant::now() < deadline, "{id}: its input not opened");
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// A FIFO made at `path` and the test's end of it (read and write, `O_NONBLOCK`), which the test
/// fills until it is full, and the number of bytes it wrote: the run's end does not block its
/// open (a reader exists), its first write does, until the test reads.
fn full_fifo(path: &Path, id: &str) -> (std::fs::File, usize) {
    use std::os::unix::fs::OpenOptionsExt;
    let made = Command::new("mkfifo").arg(path).status().expect("mkfifo");
    assert!(made.success(), "{id}: mkfifo: {made}");
    let mut fifo = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .custom_flags(O_NONBLOCK)
        .open(path)
        .expect("FIFO");
    let mut padding = 0usize;
    for chunk in [4096usize, 1] {
        let bytes = vec![b'#'; chunk];
        loop {
            match fifo.write(&bytes) {
                Ok(written) => padding += written,
                Err(error) if error.kind() == std::io::ErrorKind::WouldBlock => break,
                Err(error) => panic!("{id}: filling the FIFO: {error}"),
            }
        }
    }
    (fifo, padding)
}

/// The fields of `/proc/<pid>/stat` after the command's name: the state first.
fn stat_fields(pid: u32) -> Vec<String> {
    let stat = std::fs::read_to_string(format!("/proc/{pid}/stat")).expect("stat");
    let end = stat.rfind(')').expect("stat's name");
    stat[end + 1..]
        .split_whitespace()
        .map(str::to_owned)
        .collect()
}

/// The CPU time that `pid` has used in all its threads (`/proc/<pid>/stat`'s `utime` and
/// `stime`), in clock ticks; of a zombie, the whole run's.
fn cpu_ticks(pid: u32) -> u64 {
    let fields = stat_fields(pid);
    let ticks = |index: usize| fields[index].parse::<u64>().expect("ticks");
    ticks(11) + ticks(12)
}

/// Everything in `fifo` (the test's end, `full_fifo`) until the run has ended, the bytes the test
/// filled it with first. The run is left a zombie (not waited for): its `/proc` entry stays, with
/// the CPU time of the whole run (`cpu_ticks`).
fn drain_until_ended(child: &Child, fifo: &mut std::fs::File, id: &str) -> Vec<u8> {
    use std::io::Read;
    let deadline = Instant::now() + Duration::from_secs(300);
    let mut text = Vec::new();
    let mut buffer = vec![0u8; 1 << 16];
    loop {
        let ended = stat_fields(child.id())[0] == "Z";
        loop {
            match fifo.read(&mut buffer) {
                Ok(read) if read > 0 => text.extend_from_slice(&buffer[..read]),
                Ok(_) => break,
                Err(error) if error.kind() == std::io::ErrorKind::WouldBlock => break,
                Err(error) => panic!("{id}: reading the FIFO: {error}"),
            }
        }
        if ended {
            return text;
        }
        assert!(Instant::now() < deadline, "{id}: the run did not end");
        std::thread::sleep(Duration::from_millis(10));
    }
}

/// How a size-limit run gets its query input.
#[derive(Clone, Copy)]
enum QueryInput {
    /// `-query -`, standard input a file of the query's bytes.
    Redirect,
    /// `-query -`, standard input a pipe the test writes the query's bytes to whole, then closes.
    Pipe,
    /// `-query` a file of the query's bytes, standard input the null device.
    File,
}

/// One run of `BATCH_SIZE=1 blastx -db DB -outfmt <outfmt> -num_threads <threads>` with standard output
/// and standard error files at a size limit (`prlimit --fsize`, `SIGXFSZ` ignored), against NCBI
/// BLAST+ 2.17.0's run of the same command at `ncbi_limit` (`tests/fixtures/wait_points/<id>.{so,
/// err}`, `ncbi` its exit status or `Err(signal)`). LOSAT runs at the limit that cuts its words of
/// NCBI's bytes at the same place: NCBI's limit plus the bytes LOSAT's words add to NCBI's
/// standard output. `Err` names every difference in the exit, standard output and standard error.
fn size_limit_run(
    id: &str,
    query: &[u8],
    input: QueryInput,
    outfmt: &str,
    threads: &str,
    ncbi_limit: usize,
    ncbi: Result<i32, i32>,
) -> Result<(), String> {
    use std::os::unix::process::ExitStatusExt;
    let frozen = |name: &str| {
        let fixture = Path::new(FIXTURES).join(format!("{id}.{name}"));
        std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"))
    };
    let (ncbi_so, ncbi_err) = (frozen("so"), frozen("err"));
    let expected_so = temp_support::expected_losat_bytes(ncbi_so.clone());
    let expected_err = temp_support::expected_losat_bytes(ncbi_err.clone());
    let limit = ncbi_limit + expected_so.len() - ncbi_so.len();
    // NCBI's standard error cut at its limit has no counterpart at a shifted limit.
    assert!(
        ncbi_err.len() < ncbi_limit || limit == ncbi_limit,
        "{id}: NCBI's standard error is cut at its limit: freeze the row at another limit"
    );
    let run = format!("{id}.t{threads}");
    let dir = temp_support::unique_dir(&run);
    let query_file = dir.path().join("query.fna");
    std::fs::write(&query_file, query).expect("query file");
    let so = dir.path().join("so");
    let stderr = dir.path().join("err");
    let mut command = Command::new("sh");
    command
        .arg("-c")
        .arg(r#"trap '' XFSZ; l=$1; shift; exec prlimit --fsize="$l" -- "$@""#)
        .arg("sh")
        .arg(limit.to_string())
        .arg(BIN)
        .arg("blastx")
        .arg("-query")
        .arg(match input {
            QueryInput::File => query_file.as_os_str(),
            QueryInput::Redirect | QueryInput::Pipe => "-".as_ref(),
        })
        .args(["-db", DB, "-outfmt", outfmt, "-num_threads", threads]);
    let _run_files = temp_support::home_and_worker_log(&mut command, &run);
    // The size limit is the process's: the worker log of a `blastx-worker-probe` build goes to
    // the null device, which the limit does not reach (it limits regular files).
    command.env("LOSAT_BLASTX_WORKER_LOG", "/dev/null");
    let mut child = command
        .env("BATCH_SIZE", "1")
        .stdin(match input {
            QueryInput::Redirect => Stdio::from(std::fs::File::open(&query_file).expect("query")),
            QueryInput::Pipe => Stdio::piped(),
            QueryInput::File => Stdio::null(),
        })
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(std::fs::File::create(&stderr).expect("standard error"))
        .spawn()
        .expect("run losat");
    if let Some(mut pipe) = child.stdin.take() {
        match pipe.write_all(query) {
            Err(error) if error.kind() != std::io::ErrorKind::BrokenPipe => panic!("{id}: {error}"),
            _ => {}
        }
    }
    let status = child.wait().expect("wait for losat");
    let mut differences = Vec::new();
    let ended = status.code().ok_or_else(|| status.signal().unwrap_or(0));
    if ended != ncbi {
        differences.push(format!("{id}: ended {ended:?}, NCBI {ncbi:?}"));
    }
    for (name, path, expected) in [("so", &so, &expected_so), ("err", &stderr, &expected_err)] {
        let mut actual = std::fs::read(path).expect("written");
        if name == "err" {
            // An instrumented build's profile is a file too, which the limit stops (`llvm_profile`).
            actual = llvm_profile::without_profile_errors(&actual);
        }
        if actual != *expected {
            differences.push(format!(
                "{id}: {name}: {} B ..{:?}, NCBI {} B ..{:?}",
                actual.len(),
                String::from_utf8_lossy(&actual[actual.len().saturating_sub(80)..]),
                expected.len(),
                String::from_utf8_lossy(&expected[expected.len().saturating_sub(80)..])
            ));
        }
    }
    match differences.is_empty() {
        true => Ok(()),
        false => Err(differences.join("\n")),
    }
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
/// NCBI's (`tests/fixtures/wait_points/tie_end.f0.fs<NCBI's limit>.{so,err}`, `size_limit_run`).
#[test]
fn blastx_reads_no_query_input_after_its_last_batch() {
    use QueryInput::Redirect;
    let query = std::fs::read(QUERY).expect("query");
    // (NCBI's size limit, NCBI's exit status)
    for (ncbi_limit, ncbi_status) in [(8150, 6), (8370, 6), (8376, 0)] {
        let id = format!("tie_end.f0.fs{ncbi_limit}");
        size_limit_run(&id, &query, Redirect, "0", "1", ncbi_limit, Ok(ncbi_status))
            .unwrap_or_else(|differences| panic!("{differences}"));
    }
}

/// A failed flush of `cin`'s tie (line RG item F1c-4, DECISIONS F37-1 (b), F38-1): `-query -` with
/// the report on standard output, a file at a size limit. Each read of `cin` flushes `cout` first;
/// where that flush fails, the sentry of the read makes `cin` bad, and the run goes on as at the
/// end of its input: before the first batch (an empty pipe, blank lines, a defline alone, or the
/// archaea queries, inside the prolog) no query is read and the epilog's write ends the run
/// (`BLAST failed to write output`, exit status 6); after a batch's report the record whose
/// defline was read with that batch has no letters (`Sequence contains no data`, exit status 3:
/// the archaea queries at 1,500 B, and the same with a line the FASTA reader refuses in record 3
/// or 6, which is then never read). Where the failing write is another (outfmt 6's tabular flush
/// at 50 B, or a `-query` file at 8,000 B: no tie), the run ends in `std::terminate`, as NCBI's.
/// Every row is NCBI BLAST+ 2.17.0's (`tests/fixtures/wait_points/tie.<row>.{so,err}`,
/// `size_limit_run`); the test lists every row that differs before it fails.
#[test]
fn blastx_failed_cin_tie_ends_as_ncbi() {
    use QueryInput::{File, Pipe, Redirect};
    let archaea = std::fs::read(QUERY).expect("query");
    // The line in record 6 (after line 16) and in record 3 (after line 7).
    let (bad_6, bad_3) = (
        with_error_after(&archaea, 16),
        with_error_after(&archaea, 7),
    );
    let (blank, only): (&[u8], &[u8]) = (b"\n\n  \n", b">only\n");
    // (row, query, its input, outfmt, NCBI's size limit, NCBI's exit status or Err(signal))
    let rows: [(&str, &[u8], QueryInput, &str, usize, Result<i32, i32>); 11] = [
        ("e0.pipe.fs100", b"", Pipe, "0", 100, Ok(6)),
        ("e1blank.pipe.fs300", blank, Pipe, "0", 300, Ok(6)),
        ("e2defline.pipe.fs300", only, Pipe, "0", 300, Ok(6)),
        ("e2defline.redir.fs300", only, Redirect, "0", 300, Ok(6)),
        ("f0.fs100", &archaea, Redirect, "0", 100, Ok(6)),
        ("f0.fs1500", &archaea, Redirect, "0", 1500, Ok(3)),
        ("v8err.pipe.fs6900", &bad_6, Pipe, "0", 6900, Ok(3)),
        ("v8err.redir.fs7003", &bad_6, Redirect, "0", 7003, Ok(3)),
        ("v10errmid.pipe.fs2900", &bad_3, Pipe, "0", 2900, Ok(3)),
        ("f6.fs50", &archaea, Redirect, "6", 50, Err(6)),
        ("f0.file.fs8000", &archaea, File, "0", 8000, Err(6)),
    ];
    let differences: Vec<String> = rows
        .iter()
        .filter_map(|&(row, query, input, outfmt, limit, ncbi)| {
            size_limit_run(
                &format!("tie.{row}"),
                query,
                input,
                outfmt,
                "1",
                limit,
                ncbi,
            )
            .err()
        })
        .collect();
    assert!(
        differences.is_empty(),
        "{} of {} rows differ from NCBI's:\n{}",
        differences.len(),
        rows.len(),
        differences.join("\n")
    );
}

/// The archaea queries `archaea` with a line the FASTA reader refuses after line `after`.
fn with_error_after(archaea: &[u8], after: usize) -> Vec<u8> {
    let mut lines: Vec<&[u8]> = archaea.split_inclusive(|&byte| byte == b'\n').collect();
    lines.insert(after, b"A@@@@@@@@@@@@@@@@@@@\n");
    lines.concat()
}

/// `blastx_failed_cin_tie_ends_as_ncbi`'s rows with a refused line at 4 threads (review 2 of line
/// RG item F1c-4, N3; stage S6a): the whole query is in the pipe, so the run reads batches ahead
/// of their reports, the refused line among them; the reader's error waits until every batch
/// before it is written, and where standard output fails at a batch's report the tie's failed
/// flush ends the input after that batch as at one thread: `Sequence contains no data`, exit status
/// 3, NCBI's standard output and standard error (NCBI BLAST+ 2.17.0's rows of one thread, which its
/// runs at 4 threads equal: its threads search inside a batch). The limits are the frozen rows'
/// (6,900 B and 2,900 B, the first of NCBI's ranges 6,900-7,003 B and 2,900-3,024 B where it ends
/// so).
#[test]
fn blastx_failed_cin_tie_at_4_threads_ends_as_ncbi() {
    let archaea = std::fs::read(QUERY).expect("query");
    let (bad_6, bad_3) = (
        with_error_after(&archaea, 16),
        with_error_after(&archaea, 7),
    );
    let rows: [(&str, &[u8], usize); 2] = [
        ("v8err.pipe.fs6900", &bad_6, 6900),
        ("v10errmid.pipe.fs2900", &bad_3, 2900),
    ];
    let differences: Vec<String> = rows
        .iter()
        .filter_map(|&(row, query, limit)| {
            let id = format!("tie.{row}");
            size_limit_run(&id, query, QueryInput::Pipe, "0", "4", limit, Ok(3)).err()
        })
        .collect();
    assert!(
        differences.is_empty(),
        "{} of {} rows differ from NCBI's:\n{}",
        differences.len(),
        rows.len(),
        differences.join("\n")
    );
}

/// `BATCH_SIZE=0` (review 2 of line RG item F1c-4, N2): NCBI's loop tests the end of `cin` before
/// its first batch, a read whose tie writes `cout` whole first (the prolog), then reads a batch of
/// no record, which its query factory refuses (`Empty CBlastQueryVector`, exit status 3). With
/// `-query -` from a pipe that the test writes only once the run is blocked in its read, standard
/// output (a file) holds the prolog at that point and at the end, as NCBI BLAST+ 2.17.0's
/// (`bx.f0.so.s0.so`: its run with `BATCH_SIZE=0` wrote the same bytes at both points), standard
/// error is empty at that point, and at the end it and the exit status equal NCBI's
/// (`bx.f0.so.bs0.final.err`).
#[test]
fn blastx_batch_size_0_waits_before_its_first_read() {
    let id = "bx.f0.so.bs0";
    let dir = temp_support::unique_dir(id);
    let (so, stderr) = (dir.path().join("so"), dir.path().join("err"));
    let mut command = Command::new(BIN);
    command.args([
        "blastx",
        "-query",
        "-",
        "-db",
        DB,
        "-outfmt",
        "0",
        "-num_threads",
        "1",
    ]);
    let _run_files = temp_support::home_and_worker_log(&mut command, id);
    let mut child = command
        .env("BATCH_SIZE", "0")
        .stdin(Stdio::piped())
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(std::fs::File::create(&stderr).expect("standard error"))
        .spawn()
        .expect("spawn losat");
    let mut input = child.stdin.take().expect("standard input");
    let frozen = |name: &str| {
        let fixture = Path::new(FIXTURES).join(name);
        let bytes = std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
        temp_support::expected_losat_bytes(bytes)
    };
    let prolog = frozen("bx.f0.so.s0.so");
    let check = |state: &str, expected_err: &[u8]| {
        let (actual, err) = (
            std::fs::read(&so).expect("so"),
            std::fs::read(&stderr).expect("err"),
        );
        assert!(
            actual == prolog && err == expected_err,
            "{id}: {state}: standard output {} B, NCBI {} B; standard error {:?}, NCBI {:?}",
            actual.len(),
            prolog.len(),
            String::from_utf8_lossy(&err),
            String::from_utf8_lossy(expected_err)
        );
    };
    wait_blocked(&mut child, id, 0);
    check("s0", b"");
    match input.write_all(&std::fs::read(QUERY).expect("query")) {
        Err(error) if error.kind() != std::io::ErrorKind::BrokenPipe => panic!("{id}: {error}"),
        _ => {}
    }
    drop(input);
    let status = child.wait().expect("wait");
    assert_eq!(status.code(), Some(3), "{id}: {status}");
    check("final", &frozen("bx.f0.so.bs0.final.err"));
}

#[test]
fn blastx_pipe_wait_points_equal_ncbi() {
    for case in &CASES {
        run_case(case, "-", "1", &[1, 2], &[]);
    }
}

/// The pipe point at 4 threads (DECISIONS F36-1 Q2 = B; line RG item F1c-4 stage S6a): the test
/// writes queries 1 and 2 and the header line of query 3 at once, so the run has read batch 2
/// before batch 1 is written. The batches read are searched side by side and written in NCBI's
/// order while the run's reader waits for batch 3 on its own thread, so where the run is blocked
/// in that read with every thread asleep, `-out`, standard output and the strategy file are NCBI's
/// at the same point (`s2`, the fixtures of `blastx_pipe_wait_points_equal_ncbi`), and at the end
/// too; in the flow of the batches and in the waves (`LOSAT_X_BXFLOW=0`).
#[test]
fn blastx_pipe_point_at_4_threads_equals_ncbi() {
    for env in [&[][..], &[("LOSAT_X_BXFLOW", "0")][..]] {
        for case in &CASES {
            run_case(case, "-", "4", &[2], env);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:275-301
/// TBLASTN's query batches as it reads them from a pipe (stage S3a of step 3 of line RG item
/// F1c-4's PR 2, rows R2 and R4): NCBI reads batch `k + 1` once batch `k` is reported, so where
/// the run waits for it, `-out`, standard output and the strategy file hold what batches 1 to `k`
/// wrote and nothing of the batches after. LOSAT reads and plans each batch when the batch before
/// has been reported (`RunQueries::read_next`). `BATCH_SIZE=1`, one thread, `-subject`, outfmt 0
/// and 6 in `-out`, outfmt 7 on standard output, each with `-export_search_strategy`; with
/// `-query -` (R2) and with `-query /dev/stdin` (R4, the pipe opened by its name, where NCBI
/// writes the bytes of `-query -` at every point: both frozen from NCBI BLAST+ 2.17.0,
/// `tests/fixtures/wait_points/tbn.*`).
#[test]
fn tblastn_pipe_wait_points_equal_ncbi() {
    for input in ["-", "/dev/stdin"] {
        for case in &TBLASTN_CASES {
            run_case(case, input, "1", &[1, 2], &[]);
        }
    }
}

/// One case of `blastn_tblastx_posts_wait_points_equal_ncbi` and
/// `tblastn_posts_wait_points_equal_ncbi`: `program` with outfmt `outfmt` (`format` in the fixture
/// names), the report on standard output (`stdout`) or in `-out`, the query file
/// `posts.<query>.fna` (`posts.<query>.faa`, protein, for TBLASTN).
fn run_posts_case(program: &str, format: &str, outfmt: &str, stdout: bool, query: &str) {
    let id = format!("posts.{program}.{format}.{query}");
    let letters = match program {
        "tblastn" => "faa",
        _ => "fna",
    };
    let dir = temp_support::unique_dir(&id);
    let out = dir.path().join("out");
    let ss = dir.path().join("ss");
    let so = dir.path().join("so");
    let fifo = dir.path().join("err");
    let (mut errors, padding) = full_fifo(&fifo, &id);
    let stderr = std::fs::OpenOptions::new()
        .write(true)
        .open(&fifo)
        .expect("the FIFO's writing end");
    let mut command = Command::new(BIN);
    command
        .arg(program)
        .arg("-query")
        .arg(Path::new(FIXTURES).join(format!("posts.{query}.{letters}")))
        // The blastx tests' query file is the subject.
        .args(["-subject", QUERY, "-outfmt", outfmt, "-num_threads", "1"])
        .arg("-export_search_strategy")
        .arg(&ss);
    let mut files = vec![("ss", ss.clone())];
    if stdout {
        files.push(("so", so.clone()));
    } else {
        command.arg("-out").arg(&out);
        files.push(("out", out.clone()));
    }
    let _run_files = temp_support::home_and_worker_log(&mut command, &id);
    let mut child = command
        .env("BATCH_SIZE", "1")
        .stdin(Stdio::null())
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(stderr)
        .spawn()
        .expect("spawn losat");
    wait_blocked_in(&mut child, &id, 0, &WRITES, "0x2");
    for (name, path) in &files {
        let fixture = Path::new(FIXTURES).join(format!("{id}.{name}"));
        let frozen = std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
        let expected = temp_support::expected_losat_bytes(frozen);
        let actual =
            std::fs::read(path).unwrap_or_else(|error| panic!("{id}: {name} not written: {error}"));
        assert!(
            actual == expected,
            "{id}: {name} at the first post: {} B, NCBI {} B",
            actual.len(),
            expected.len()
        );
    }
    let text = drain_until_ended(&child, &mut errors, &id);
    let status = child.wait().expect("wait");
    assert!(status.success(), "{id}: {status}");
    assert!(text.len() >= padding, "{id}: standard error lost bytes");
    let fixture = Path::new(FIXTURES).join(format!("{id}.err"));
    let frozen = std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
    let expected = temp_support::expected_losat_bytes(frozen);
    assert!(
        text[padding..] == expected[..],
        "{id}: standard error {:?}, NCBI {:?}",
        String::from_utf8_lossy(&text[padding..]),
        String::from_utf8_lossy(&expected)
    );
}

/// What BLASTN and TBLASTX have written when they write a batch's posts (fix round 1 of line RG
/// item F1c-4, S1): NCBI writes a batch's reader messages to standard error as it reads the
/// batch, after the reports of the batches before it and before the batch's search strategy
/// request and its search; LOSAT writes them where the run waits before the batch's search
/// (`ostream::before_wait`), after what NCBI wrote before them. Standard error is a FIFO that the
/// test fills before the run, so the run's first post (of the first batch with an invalid letter)
/// blocks: a state it cannot leave until the test reads (every thread asleep, one in that
/// `write`), not a timer. There the report (outfmt 0 in `-out`, or outfmt 7 on standard output, a
/// file) and the strategy file equal NCBI BLAST+ 2.17.0's at the same point (`BATCH_SIZE=1`, one
/// thread, `-subject`; the post in batch 1 with `posts.q1.fna`, before anything of the request is
/// written, and in batch 2 with `posts.q2.fna`, after batch 1's report and request;
/// `tests/fixtures/wait_points/posts.<program>.<format>.<query>.<file>`, frozen with the same
/// harness), and standard error, drained, is NCBI's (`.err`). Their search runs after these writes
/// (NCBI writes nothing while it searches); that order alone is not seen here, as no read or write
/// of either program comes between the batch's request and its search.
#[test]
fn blastn_tblastx_posts_wait_points_equal_ncbi() {
    for program in ["blastn", "tblastx"] {
        for (format, outfmt, stdout) in [("f0", "0", false), ("f7so", "7", true)] {
            for query in ["q1", "q2"] {
                run_posts_case(program, format, outfmt, stdout, query);
            }
        }
    }
}

/// What TBLASTN has written when it writes a batch's posts (stage S2b of step 3 of line RG item
/// F1c-4's PR 2): NCBI formats each batch's results before it reads the next batch
/// (tblastn_app.cpp:275-301 at 598d8ae6), so the reader messages of batch 2 follow batch 1's
/// report and request; LOSAT writes each batch's reports in its loop where the formats are of the
/// kind that NCBI writes per batch (outfmt 0 in `-out`, outfmt 7 without a field list on standard
/// output here), and a batch's reader messages where the run waits before its search
/// (`ostream::before_wait`). The same harness as `blastn_tblastx_posts_wait_points_equal_ncbi`
/// (standard error a FIFO filled before the run; `BATCH_SIZE=1`, one thread, `-subject`), with the
/// protein queries `posts.p1.faa` (the invalid letters in batch 1) and `posts.p2.faa` (in batch
/// 2), frozen from NCBI BLAST+ 2.17.0 (`tests/fixtures/wait_points/posts.tblastn.*`). The bytes
/// at both points are those of TBLASTN before the loop wrote each batch's reports: the row guards
/// that order, which the reports written after the loop in one call would lose.
#[test]
fn tblastn_posts_wait_points_equal_ncbi() {
    for (format, outfmt, stdout) in [("f0", "0", false), ("f7so", "7", true)] {
        for query in ["p1", "p2"] {
            run_posts_case("tblastn", format, outfmt, stdout, query);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:135-176
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// What TBLASTN reads after a batch that its last record filled (stage S3a of step 3 of line RG
/// item F1c-4's PR 2): NCBI's reader reads the blank and comment lines after a record with the
/// record, so blank lines, `;` and `#` comments after the last query change nothing (no batch
/// after the full one, no error), and an input of such lines alone is a first batch of no query,
/// which NCBI's query factory refuses (`Empty CBlastQueryVector`, exit status 3). `BATCH_SIZE=1`,
/// one thread, `-query -` from a pipe written whole, `-subject`, outfmt 6; frozen from NCBI BLAST+
/// 2.17.0 (`tests/fixtures/wait_points/tail.tblastn.{p2.so,p2.err,only.err}`: every tail below gave
/// the same bytes with `-query` a file, standard input a file, and a pipe).
#[test]
fn tblastn_blank_and_comment_lines_after_a_full_batch_equal_ncbi() {
    let query = std::fs::read(Path::new(FIXTURES).join("posts.p2.faa")).expect("query");
    let p2_so = std::fs::read(Path::new(FIXTURES).join("tail.tblastn.p2.so")).expect("fixture");
    let p2_err = std::fs::read(Path::new(FIXTURES).join("tail.tblastn.p2.err")).expect("fixture");
    let only_err =
        std::fs::read(Path::new(FIXTURES).join("tail.tblastn.only.err")).expect("fixture");
    let mut cases: Vec<(&str, Vec<u8>, &[u8], &[u8], Option<i32>)> = Vec::new();
    for (name, tail) in [
        ("none", &b""[..]),
        ("blank", b"\n\n\n"),
        ("semicolon", b";comment\n;more\n"),
        ("hash", b"#comment\n"),
        ("mixed", b"\n;c\n\n"),
    ] {
        let input = [query.as_slice(), tail].concat();
        cases.push((name, input, &p2_so, &p2_err, Some(0)));
    }
    cases.push(("only", b"\n\n;c\n\n".to_vec(), b"", &only_err, Some(3)));
    for (name, input, so, err, code) in cases {
        let id = format!("tail.tblastn.{name}");
        let dir = temp_support::unique_dir(&id);
        let so_path = dir.path().join("so");
        let err_path = dir.path().join("err");
        let mut command = Command::new(BIN);
        command.args(["tblastn", "-query", "-", "-subject", QUERY, "-outfmt", "6"]);
        command.args(["-num_threads", "1"]);
        let _run_files = temp_support::home_and_worker_log(&mut command, &id);
        let mut child = command
            .env("BATCH_SIZE", "1")
            .stdin(Stdio::piped())
            .stdout(std::fs::File::create(&so_path).expect("standard output"))
            .stderr(std::fs::File::create(&err_path).expect("standard error"))
            .spawn()
            .expect("spawn losat");
        let mut stdin = child.stdin.take().expect("standard input");
        stdin.write_all(&input).expect("feed");
        drop(stdin);
        let status = child.wait().expect("wait");
        assert_eq!(status.code(), code, "{id}: {status}");
        let expected_so = temp_support::expected_losat_bytes(so.to_vec());
        let expected_err = temp_support::expected_losat_bytes(err.to_vec());
        let actual_so = std::fs::read(&so_path).expect("standard output");
        let actual_err = std::fs::read(&err_path).expect("standard error");
        assert!(
            actual_so == expected_so,
            "{id}: standard output differs from NCBI's"
        );
        assert!(
            actual_err == expected_err,
            "{id}: standard error {:?}, NCBI {:?}",
            String::from_utf8_lossy(&actual_err),
            String::from_utf8_lossy(&expected_err)
        );
    }
}

/// A random DNA sequence of `length` letters from `seed`, as FASTA (`>title`, 70 letters a line):
/// a 64-bit linear congruential generator (Knuth's MMIX constants), one letter `ACGT[state >> 62]`
/// after each step. The NCBI runs that froze `request1.*` read the same sequences.
fn random_dna(seed: u64, length: usize, title: &str) -> Vec<u8> {
    let mut state = seed;
    let mut fasta = format!(">{title}\n").into_bytes();
    for line in 0..length.div_ceil(70) {
        for _ in 0..(length - line * 70).min(70) {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            fasta.push(b"ACGT"[(state >> 62) as usize]);
        }
        fasta.push(b'\n');
    }
    fasta
}

/// The descriptor on which `pid` has `path` open for writing only, as `/proc/<pid>/syscall`
/// prints it (`0x3`): the run's own open of the strategy file. Not any descriptor of `path`: just
/// after `spawn` returns, the run can still hold the test's end of the FIFO (`full_fifo`, open
/// for reading and writing), because `execve` lets the parent go on before it closes the
/// descriptors marked close-on-exec. The run never writes to that one, so the wait for the
/// run's write on it timed out (line RG-F 2026-11-30: once in a whole `cargo test` on ws, `on
/// 0x15`; the same lookup on real runs took the test's end in 4 of 13,315, each run then blocked
/// in its write on its own descriptor 3).
fn descriptor_of(pid: u32, path: &Path) -> Option<String> {
    for entry in std::fs::read_dir(format!("/proc/{pid}/fd")).ok()?.flatten() {
        if std::fs::read_link(entry.path()).is_ok_and(|target| target == path) {
            let descriptor = entry.file_name().into_string().ok()?;
            if open_flags(pid, &descriptor).is_some_and(|flags| flags & O_ACCMODE == O_WRONLY) {
                return Some(format!("{:#x}", descriptor.parse::<u32>().ok()?));
            }
        }
    }
    None
}

/// One case of `blastn_tblastx_write_their_first_request_before_their_first_search`.
fn run_request_case(program: &str, query: (u64, usize), subject: (u64, usize), options: &[&str]) {
    let id = format!("request1.{program}");
    let dir = temp_support::unique_dir(&id);
    let paths = |name: &str| dir.path().join(name);
    let (query_file, subject_file) = (paths("query.fna"), paths("subject.fna"));
    std::fs::write(&query_file, random_dna(query.0, query.1, "query")).expect("query");
    std::fs::write(&subject_file, random_dna(subject.0, subject.1, "subject")).expect("subject");
    let fifo = paths("ss");
    let (mut requests, padding) = full_fifo(&fifo, &id);
    let fifo = std::fs::canonicalize(&fifo).expect("the FIFO's path");
    let (out, so, err) = (paths("out"), paths("so"), paths("err"));
    let mut command = Command::new(BIN);
    command
        .arg(program)
        .arg("-query")
        .arg(query_file)
        .arg("-subject")
        .arg(subject_file)
        .args(options)
        .args(["-outfmt", "0", "-num_threads", "1"])
        .arg("-out")
        .arg(&out)
        .arg("-export_search_strategy")
        .arg(&fifo);
    let _run_files = temp_support::home_and_worker_log(&mut command, &id);
    let mut child = command
        .stdin(Stdio::null())
        .stdout(std::fs::File::create(&so).expect("standard output"))
        .stderr(std::fs::File::create(&err).expect("standard error"))
        .spawn()
        .expect("spawn losat");
    let deadline = Instant::now() + Duration::from_secs(120);
    let descriptor = loop {
        if let Some(descriptor) = descriptor_of(child.id(), &fifo) {
            break descriptor;
        }
        assert!(
            child.try_wait().expect("wait").is_none(),
            "{id}: the run ended before it opened the strategy file"
        );
        assert!(
            Instant::now() < deadline,
            "{id}: the strategy file not opened for writing\n{}",
            process_state(child.id())
        );
        std::thread::sleep(Duration::from_millis(5));
    };
    wait_blocked_in(&mut child, &id, 0, &WRITES, &descriptor);
    let before = cpu_ticks(child.id());
    for (name, path) in [("out", &out), ("so", &so), ("err", &err)] {
        let fixture = Path::new(FIXTURES).join(format!("{id}.{name}"));
        let frozen = std::fs::read(&fixture).unwrap_or_else(|error| panic!("{fixture:?}: {error}"));
        let expected = temp_support::expected_losat_bytes(frozen);
        let actual = std::fs::read(path).expect("written");
        assert!(
            actual == expected,
            "{id}: {name} at the first request: {} B, NCBI {} B",
            actual.len(),
            expected.len()
        );
    }
    let written = drain_until_ended(&child, &mut requests, &id);
    let whole = cpu_ticks(child.id());
    let status = child.wait().expect("wait");
    assert!(status.success(), "{id}: {status}");
    assert!(
        written[padding..].starts_with(b"Blast4-request ::= {"),
        "{id}: the strategy file holds no request"
    );
    assert!(
        before * 4 < whole,
        "{id}: {before} of the run's {whole} clock ticks of CPU time used before the first request"
    );
}

/// BLASTN and TBLASTX write their first search strategy request before their first search (fix
/// round 1 of line RG item F1c-4, row R1 for these two programs): NCBI writes batch k's request
/// (`-export_search_strategy`) after the prolog and before batch k's search, and LOSAT writes it
/// where the run waits before the batch's search (`ostream::before_wait`). The strategy file is
/// a FIFO that the test fills before the run, so the run blocks in its first write of the
/// request: a state it cannot leave until the test reads (every thread asleep, one in that
/// write), not a timer. A query and a subject whose first search is most of the run (random
/// sequences from a fixed seed, one batch, one thread): at the block the run has used less than a
/// quarter of the CPU time of the whole run (NCBI BLAST+ 2.17.0: 3 of 81 clock ticks for BLASTN,
/// 7 of 88 for TBLASTX; a run that searches first uses nearly all of it there: LOSAT before this
/// change, 74 of 74 and 42 of 42), a measure that the machine's load does not change; and `-out`
/// (outfmt 0: the prolog's version line and two line feeds), standard output and standard error
/// equal NCBI's at the same point (`tests/fixtures/wait_points/request1.<program>.<file>`, frozen
/// with the same harness on the same sequences).
#[test]
fn blastn_tblastx_write_their_first_request_before_their_first_search() {
    // (program, (seed, length) of the query and of the subject, options)
    run_request_case("blastn", (1, 100_000), (2, 500_000), &["-word_size", "7"]);
    run_request_case("tblastx", (3, 150_000), (4, 150_000), &[]);
}
