//! TBLASTX's unit path with the groups of contexts that the pool and the batch's letters ask for
//! (`LOSAT_X_TBXFEWGROUPS`, `src/algorithm/tblastx/x_pair_par.rs`, `x_groups_wanted`,
//! `x_groups_for`, `group_starts`) on whole searches.
//!
//! No NCBI counterpart: the groups are how LOSAT schedules a batch's contexts, and NCBI scans them
//! as one concatenated query. The switch is in the strict set (on unless it is `0`), so the
//! property under test is that the report does not depend on it: with one group, with two (at four
//! threads, or for a longer batch), three or four (a query of 70 kb at one and four threads), with
//! six. That reports equal NCBI's is the business of the TBLASTX fixtures. The `PAIRLUT` line of
//! `LOSAT_X_STATS` gives the groups each run built.
//!
//! The query is cut from AP027131, the subject from the related AP027133 (genetic code 4 for
//! both).

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

mod temp_support;
use temp_support::TempPath;

const OFF: (&str, &str) = ("LOSAT_X_TBXFEWGROUPS", "0");

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A path in the temporary directory that no other test of this process uses.
fn temp_path(tag: &str) -> PathBuf {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "losat_tblastx_few_groups_{}_{}_{tag}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}

/// The first `n` bases of the one record of a FASTA file, as FASTA text.
fn bases(name: &str, n: usize) -> String {
    let text = std::fs::read_to_string(fixture(name)).expect("read fixture");
    let mut lines = text.lines();
    let header = lines.next().expect("a header");
    let sequence: String = lines.flat_map(str::chars).take(n).collect();
    assert_eq!(sequence.len(), n, "{name} is shorter than {n} bases");
    format!("{header}\n{sequence}\n")
}

/// The query and subject files, removed when dropped.
struct Inputs {
    dir: PathBuf,
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new(query_bases: usize, subject_bases: usize) -> Self {
        let dir = temp_path("inputs");
        std::fs::create_dir_all(&dir).unwrap();
        let query = dir.join("query.fna");
        let subject = dir.join("subject.fna");
        std::fs::write(&query, bases("AP027131.fasta", query_bases)).unwrap();
        std::fs::write(&subject, bases("AP027133.fasta", subject_bases)).unwrap();
        Inputs {
            dir,
            query,
            subject,
        }
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The context groups that the search built: the `[X_STATS] PAIRLUT` line of `stderr`.
fn groups_built(stderr: &str) -> usize {
    let line = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] PAIRLUT "))
        .unwrap_or_else(|| panic!("no PAIRLUT line: {stderr}"));
    line.split_whitespace()
        .find_map(|field| field.strip_prefix("groups="))
        .and_then(|n| n.parse().ok())
        .unwrap_or_else(|| panic!("no group count: {line}"))
}

/// `tblastx` of the inputs at `threads` with `env`: the report, the context groups built (from a
/// second run with `LOSAT_X_STATS`, whose units run with a probe and must give the same report) and
/// the worker logs, which go with the result: the caller drops them after its assertions, and they
/// are kept when the test panics. `LOSAT_BLASTX_WORKER_LOG` names a file of its own: a binary built
/// with the `blastx-worker-probe` feature (`cargo test --all-features`, as in CI) needs that file
/// name as soon as a search has more than one thread, and it selects nothing.
fn tblastx(
    inputs: &Inputs,
    threads: u32,
    env: &[(&str, &str)],
    args: &[&str],
) -> (Vec<u8>, usize, [TempPath; 2]) {
    let (report, _, log) = run(inputs, threads, env, args);
    let stats: Vec<_> = [env, &[("LOSAT_X_STATS", "1")]].concat();
    let (probed, stderr, stats_log) = run(inputs, threads, &stats, args);
    assert_eq!(
        probed, report,
        "{env:?} threads {threads}: with LOSAT_X_STATS"
    );
    (report, groups_built(&stderr), [log, stats_log])
}

/// One run of `tblastx`: standard output, standard error and the worker log.
fn run(
    inputs: &Inputs,
    threads: u32,
    env: &[(&str, &str)],
    args: &[&str],
) -> (Vec<u8>, String, TempPath) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_")
            || matches!(
                text.as_ref(),
                "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE" | "RAYON_NUM_THREADS"
            )
        {
            command.env_remove(name);
        }
    }
    let log = TempPath::keep_on_failure(temp_path("worker.log"));
    let output = command
        .env("LOSAT_BLASTX_WORKER_LOG", &log)
        .envs(env.iter().copied())
        .arg("tblastx")
        .arg("-query")
        .arg(&inputs.query)
        .arg("-subject")
        .arg(&inputs.subject)
        .args(["-query_gencode", "4", "-db_gencode", "4", "-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .args(args)
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{env:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr, log)
}

/// A batch of 12 kb takes one group at one thread and two at four, with the report of `=0`; with
/// another matrix too (its tables and walks are per group).
#[test]
fn one_group_gives_the_report_of_the_six() {
    let inputs = Inputs::new(12_000, 12_000);
    for args in [&[][..], &["-matrix", "BLOSUM45"][..]] {
        let (expected, groups, _log) = tblastx(&inputs, 1, &[OFF], args);
        assert!(!expected.is_empty(), "no hits");
        assert_eq!(groups, 6, "{args:?}: =0 takes six groups");
        for (threads, wanted) in [(1, 1), (4, 2)] {
            let (report, groups, _log) = tblastx(&inputs, threads, &[], args);
            assert_eq!(report, expected, "{args:?}: {threads} threads");
            assert_eq!(groups, wanted, "{args:?}: {threads} threads");
        }
    }
}

/// Longer batches take more groups: at one thread two for a query of 60 kb (120,000 letters) and
/// three for 70 kb (140,000), at four threads, where the pool wants two, four for 70 kb. Four
/// groups of six contexts differ in width, so the board hands their units out in another order.
#[test]
fn a_longer_batch_takes_more_groups() {
    for (query_bases, runs) in [(60_000, &[(1, 2)][..]), (70_000, &[(1, 3), (4, 4)][..])] {
        let inputs = Inputs::new(query_bases, 6_000);
        let (expected, groups, _log) = tblastx(&inputs, 1, &[OFF], &[]);
        assert!(!expected.is_empty(), "no hits");
        assert_eq!(groups, 6, "=0 takes six groups");
        for &(threads, wanted) in runs {
            let (report, groups, _log) = tblastx(&inputs, threads, &[], &[]);
            assert_eq!(report, expected, "{query_bases} bases, {threads} threads");
            assert_eq!(groups, wanted, "{query_bases} bases, {threads} threads");
        }
    }
}

/// Records of the first `total` bases of `name`, `pieces` of equal length, as FASTA text.
fn pieces_of(name: &str, total: usize, pieces: usize) -> String {
    let record = bases(name, total);
    let sequence = record.lines().nth(1).expect("the sequence");
    let length = total / pieces;
    (0..pieces)
        .map(|k| format!(">piece{k}\n{}\n", &sequence[k * length..(k + 1) * length]))
        .collect()
}

/// Many queries against many subjects (one group at several threads): the report is that of `=0`,
/// at one thread too, and with a chromosome-like subject among short ones. The threads differ in
/// their order of work only.
#[test]
fn queries_against_subjects_give_the_same_report() {
    let inputs = Inputs::new(12_000, 6_000);
    std::fs::write(&inputs.query, pieces_of("AP027131.fasta", 12_000, 4)).unwrap();
    std::fs::write(&inputs.subject, pieces_of("AP027133.fasta", 12_000, 8)).unwrap();
    let (expected, groups, _log) = tblastx(&inputs, 4, &[OFF], &[]);
    assert!(!expected.is_empty(), "no hits");
    assert_eq!(groups, 6, "=0 takes six groups");
    let (report, groups, _log) = tblastx(&inputs, 4, &[], &[]);
    assert_eq!(report, expected, "four threads");
    assert_eq!(groups, 1, "one group for the subjects");
    let (report, _, _log) = tblastx(&inputs, 1, &[], &[]);
    assert_eq!(report, expected, "one thread");
    let mut mixed = bases("AP027133.fasta", 12_000);
    mixed.push_str(">short\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n");
    std::fs::write(&inputs.subject, &mixed).unwrap();
    let (expected, _, _log) = tblastx(&inputs, 4, &[OFF], &[]);
    let (report, _, _log) = tblastx(&inputs, 4, &[], &[]);
    assert_eq!(report, expected, "one long subject");
}
