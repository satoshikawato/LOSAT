//! The diagnostic feature `blastx-worker-probe` never changes a run. `--all-features` turns it on,
//! so a binary of `cargo test --all-features` must search as the default one does: silent without
//! `LOSAT_BLASTX_WORKER_LOG`, its lines in that file with it, and one line on standard error where
//! the file cannot be written.
//!
//! The expected reports are NCBI BLAST+ 2.17.0's frozen outputs of other tests:
//! `tests/blastx_diag_bitfield/README.md` (BLASTX) and the case `batches.threads4` of
//! `tests/blastn_regression_fixtures.py` (BLASTN with a pool of four threads). The tests hold in a
//! build without the feature too: it never reads the variable.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

mod temp_support;
use temp_support::unique_dir;

const LOG: &str = "LOSAT_BLASTX_WORKER_LOG";
const PROBE: bool = cfg!(feature = "blastx-worker-probe");

fn tests_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// One search, its frozen report and the threads of its pool.
struct Search {
    args: &'static [&'static str],
    query: &'static str,
    subject: &'static str,
    report: &'static str,
    threads: usize,
}

/// BLASTX on one thread (no pool) and on two, and a search of another program on four.
const SEARCHES: [Search; 3] = [
    Search {
        args: &["blastx", "-outfmt", "6", "-num_threads", "1"],
        query: "blastx_diag_bitfield/query.fna",
        subject: "blastx_diag_bitfield/subjects.faa",
        report: "blastx_diag_bitfield/ncbi.subject.w40.out6",
        threads: 1,
    },
    Search {
        args: &["blastx", "-outfmt", "6", "-num_threads", "2"],
        query: "blastx_diag_bitfield/query.fna",
        subject: "blastx_diag_bitfield/subjects.faa",
        report: "blastx_diag_bitfield/ncbi.subject.w40.out6",
        threads: 2,
    },
    Search {
        args: &[
            "blastn",
            "-task",
            "blastn",
            "-outfmt",
            "6",
            "-num_threads",
            "4",
        ],
        query: "fixtures/blastn_regression/inputs/mq.fa",
        subject: "fixtures/blastn_regression/inputs/s60k.fa",
        report: "fixtures/blastn_regression/batches.threads4.out",
        threads: 4,
    },
];

/// Runs `search` in `dir` with `log` as the only `LOSAT_*` variable, and checks that it succeeds
/// with its frozen report.
fn run(search: &Search, dir: &Path, log: Option<&Path>) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    if let Some(log) = log {
        command.env(LOG, log);
    }
    let output = command
        .current_dir(dir)
        .args(search.args)
        .arg("-query")
        .arg(tests_dir().join(search.query))
        .arg("-subject")
        .arg(tests_dir().join(search.subject))
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{:?}: {stderr}", search.args);
    let report = std::fs::read(tests_dir().join(search.report)).unwrap();
    assert!(
        output.stdout == report,
        "{:?}: the report is not {}",
        search.args,
        search.report
    );
    output
}

fn entries(dir: &Path) -> usize {
    std::fs::read_dir(dir).unwrap().count()
}

#[test]
fn a_search_without_the_log_variable_runs_and_writes_nothing_else() {
    let dir = unique_dir("losat-blastx-worker-probe-unset");
    for search in &SEARCHES {
        let output = run(search, &dir, None);
        assert!(output.stderr.is_empty(), "{:?}", search.args);
        assert_eq!(entries(&dir), 0, "{:?}", search.args);
    }
}

#[test]
fn the_log_has_the_lines_of_the_pool_and_of_the_blastx_subjects() {
    let dir = unique_dir("losat-blastx-worker-probe-set");
    for (number, search) in SEARCHES.iter().enumerate() {
        let path = dir.join(format!("{number}.log"));
        let output = run(search, &dir, Some(&path));
        assert!(output.stderr.is_empty(), "{:?}", search.args);
        assert_eq!(path.exists(), PROBE, "{:?}", search.args);
        if !PROBE {
            continue;
        }
        let log = std::fs::read_to_string(&path).unwrap();
        let lines = |start: String| log.lines().filter(|line| line.starts_with(&start)).count();
        // A search of one thread has no pool.
        let pool = if search.threads > 1 {
            search.threads
        } else {
            0
        };
        for event in ["spawn_attempt", "started", "exited", "joined"] {
            for index in 0..search.threads {
                assert_eq!(
                    lines(format!("[blastx-pool-probe] event={event} index={index} ")),
                    usize::from(index < pool),
                    "{:?} {event} {index}\n{log}",
                    search.args
                );
            }
        }
        // The two subjects of the BLASTX search.
        let subjects = usize::from(search.args[0] == "blastx");
        for event in ["start", "finish"] {
            for oid in 0..2 {
                assert_eq!(
                    lines(format!("[blastx-worker-probe] event={event} oid={oid} ")),
                    subjects,
                    "{:?} {event} {oid}\n{log}",
                    search.args
                );
            }
        }
        assert_eq!(
            log.lines().count(),
            4 * pool + 4 * subjects,
            "{:?}\n{log}",
            search.args
        );
    }
}

#[test]
fn a_log_that_cannot_be_written_gives_one_line_on_standard_error() {
    let dir = unique_dir("losat-blastx-worker-probe-unwritable");
    // A log that does not open, and on Linux one that opens and takes no line.
    let mut logs = vec![dir.join("no-such-directory").join("worker.log")];
    if cfg!(target_os = "linux") {
        logs.push(PathBuf::from("/dev/full"));
    }
    for (search, log) in SEARCHES
        .iter()
        .flat_map(|search| logs.iter().map(move |log| (search, log)))
    {
        let output = run(search, &dir, Some(log));
        let stderr = String::from_utf8(output.stderr).unwrap();
        if PROBE {
            assert_eq!(
                stderr.lines().count(),
                1,
                "{:?} {log:?}: {stderr}",
                search.args
            );
            assert!(
                stderr.starts_with(&format!("{LOG}: the worker log cannot be written ("))
                    && stderr.ends_with("; the run goes on without it\n"),
                "{:?} {log:?}: {stderr}",
                search.args
            );
        } else {
            assert_eq!(stderr, "", "{:?} {log:?}", search.args);
        }
        assert_eq!(entries(&dir), 0, "{:?} {log:?}", search.args);
    }
}
