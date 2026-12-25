//! `LOSAT_X_BNDPBOUND` (`blast_engine/bounded_score.rs`): before the preliminary score-only gapped
//! alignment of an ungapped hit, a bound on the aligner's recurrence proves that the hit cannot
//! reach the hit-saving cutoff, and the hit is rejected without the aligner. A rejected hit
//! changes nothing the aligner's rejection would not, so the property under test is that the
//! report does not depend on the switch: for each task with the dynamic-programming aligner
//! (`rmblastn`, `blastn-short`, `blastn` with other scores, gap costs and X-dropoffs), at one and
//! two threads (the ordered loop and the look-ahead's `x_prelim_extend`), the default and
//! `LOSAT_X_BNDPBOUND=0` give the same standard output, standard error and exit status; and with
//! `LOSAT_X_STATS` the default's `[X_STATS] BNDPBOUND skipped=N` line shows that the bound
//! rejected hits, a line `=0` does not print. That the bound never rejects a hit the aligner keeps
//! is the business of the lib test `bound_never_rejects_a_hit_that_reaches_the_cutoff`; that the
//! bytes equal NCBI's, of the fixture suites.
//!
//! The search: 12,000 letters of LvMJNV against 12,000 of MeenMJNV (two related viruses: many
//! weak ungapped hits and a few strong ones), and 40-letter pieces of LvMJNV for `blastn-short`.
use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BNDPBOUND", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A directory of its own per test and process (the tests of this binary run in parallel).
struct TestDir(PathBuf);

impl TestDir {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("losat-dpbound-{test}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("make the test directory");
        TestDir(dir)
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
}

fn letters(path: &Path) -> String {
    let text = std::fs::read_to_string(path).expect("read the FASTA file");
    text.lines()
        .skip_while(|line| !line.starts_with('>'))
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .map(str::trim)
        .collect()
}

/// The query and subject files: 12,000 letters of each virus, and 30 pieces of 40 letters of
/// LvMJNV as a second query file (`blastn-short`).
fn inputs(dir: &TestDir) -> (PathBuf, PathBuf, PathBuf) {
    let query = letters(&fasta("LvMJNV.fasta"));
    let subject = letters(&fasta("MeenMJNV.fasta"));
    let q = dir.0.join("q.fna");
    std::fs::write(&q, format!(">q\n{}\n", &query[20_000..32_000])).expect("write the query");
    let s = dir.0.join("s.fna");
    std::fs::write(&s, format!(">s\n{}\n", &subject[20_000..32_000])).expect("write the subject");
    let short = dir.0.join("short.fna");
    let pieces: String = (0..30)
        .map(|i| format!(">p{i}\n{}\n", &query[1_000 + 397 * i..1_040 + 397 * i]))
        .collect();
    std::fs::write(&short, pieces).expect("write the short queries");
    (q, s, short)
}

/// One search (`-outfmt 6`) with the given variables as its only `LOSAT_*` variables that choose
/// a code path. Returns the report, the standard error and the exit status.
fn search(
    query: &Path,
    subject: &Path,
    options: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String, Option<i32>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(options)
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    (output.stdout, stderr, output.status.code())
}

/// The count of the `[X_STATS] BNDPBOUND skipped=N` line; `None` when there is none.
fn skipped(stderr: &str) -> Option<u64> {
    stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] BNDPBOUND skipped="))
        .map(|n| n.parse().expect("a count"))
}

/// The tasks and options: whether the query is the short pieces.
const CASES: &[(&[&str], bool)] = &[
    (&["-task", "rmblastn"], false),
    (&["-task", "blastn-short"], true),
    (&["-task", "blastn"], false),
    (
        &["-task", "blastn", "-reward", "1", "-penalty", "-3"],
        false,
    ),
    (
        &[
            "-task",
            "blastn",
            "-reward",
            "1",
            "-penalty",
            "-1",
            "-gapopen",
            "2",
            "-gapextend",
            "1",
        ],
        false,
    ),
    (
        &[
            "-task",
            "blastn",
            "-reward",
            "4",
            "-penalty",
            "-5",
            "-gapopen",
            "12",
            "-gapextend",
            "8",
        ],
        false,
    ),
    (&["-task", "rmblastn", "-xdrop_gap", "10"], false),
    (&["-task", "blastn", "-xdrop_gap", "60"], false),
];

#[test]
fn the_report_does_not_depend_on_the_bound() {
    let dir = TestDir::new("report");
    let (query, subject, short) = inputs(&dir);
    let mut total = 0u64;
    for &(options, is_short) in CASES {
        let query = if is_short { &short } else { &query };
        for threads in [1, 2] {
            let what = format!("{options:?} threads {threads}");
            let default = search(query, &subject, options, threads, &[]);
            assert_eq!(default.2, Some(0), "{what}: {}", default.1);
            let off = search(query, &subject, options, threads, &[SWITCH_OFF]);
            assert_eq!(off, default, "{what}: {SWITCH_OFF:?}");
            let counted = search(query, &subject, options, threads, &[STATS]);
            assert_eq!(counted.0, default.0, "{what}: {STATS:?}");
            let off_counted = search(query, &subject, options, threads, &[STATS, SWITCH_OFF]);
            assert_eq!(off_counted.0, default.0, "{what}: {STATS:?} {SWITCH_OFF:?}");
            assert_eq!(skipped(&off_counted.1), None, "{what}: {SWITCH_OFF:?}");
            let n = skipped(&counted.1).unwrap_or(0);
            if options[1] == "rmblastn" {
                assert!(n > 0, "{what}: the bound rejected no hit");
            }
            total += n;
        }
    }
    assert!(total > 0);
}

/// At two threads the look-ahead runs (`LOSAT_X_AHEAD`), and the bound rejects hits there too.
#[test]
fn the_look_ahead_takes_the_bound() {
    let dir = TestDir::new("ahead");
    let (query, subject, _) = inputs(&dir);
    let reach = reach_support::Reach::new("dpbound");
    let options: &[&str] = &["-task", "rmblastn"];
    let (report, stderr, status) = search(&query, &subject, options, 2, &[reach.var(), STATS]);
    assert_eq!(status, Some(0), "{stderr}");
    assert!(reach.sides("LOSAT_X_AHEAD").0, "the look-ahead did not run");
    assert!(skipped(&stderr).is_some_and(|n| n > 0), "{stderr}");
    let (off, _, _) = search(&query, &subject, options, 2, &[SWITCH_OFF]);
    assert_eq!(off, report);
}
