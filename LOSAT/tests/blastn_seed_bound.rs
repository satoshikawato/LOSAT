//! The seed bound of blastn's exact ungapped extension (`LOSAT_X_BNSEEDBOUND`,
//! `SeedBound` in `src/algorithm/blastn/x_ungap_count.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). With it on, a seed whose score cannot
//! reach the ungapped cutoff even if the eight letters on each side of its word all matched (an
//! upper bound from the score matrix) is not extended: it gets the failed extension's record, as
//! the extension would have given it. With it at `0` every seed is extended, as in the reference
//! code. So the property under test is that the search does not depend on it: the report, the
//! standard error and the exit status of each search equal those at `0`, at one and two threads,
//! for `-task blastn-short` (reward 1, penalty -3, where the bound rejects most seeds), with a
//! query block that takes the diagonal hash (at two threads the strips of `LOSAT_X_PAIRPARNA`)
//! and one that takes the diagonal array, for `-task blastn -word_size 7` and for blastn-short
//! with reward 2 and penalty -3; and at one thread for blastn-short in two-hit mode
//! (`-window_size 40`: the bound asks only for a word within the window of its diagonal's last
//! hit, the second word of a pair, which runs no off-diagonal search) on both query files. Under
//! `LOSAT_X_STATS` the search with the switch on prints the count of the seeds it rejected
//! (`[X_STATS] BNSEEDBOUND rejected=N`), which is more than none in every case (each test says
//! why), and the search at `0` prints no such line: the new path ran. That the bytes equal
//! NCBI's is the business of the blastn-short fixtures (`tests/blastn_regression_fixtures.py`).
//!
//! The inputs are those of `tests/blastn_pairpar_na.rs`: one subject (LC738868) and short queries
//! cut from it, 820 queries of 19,673 letters (the diagonal hash) or 100 24-mers (the array), every
//! third one reverse-complemented and every fortieth with its first ten letters in lower case.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

const OFF: (&str, &str) = ("LOSAT_X_BNSEEDBOUND", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// The letters of the subject fixture LC738868 (306,008 bases, no ambiguity).
fn subject_letters() -> Vec<u8> {
    let text = std::fs::read(fixture("LC738868.fasta")).expect("subject fixture");
    text.split(|&b| b == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .filter(u8::is_ascii_alphabetic)
        .map(|b| b.to_ascii_uppercase())
        .collect()
}

/// A query file written once per test binary: `count` queries cut from the subject at evenly
/// spaced offsets, of the lengths `length(i)`, every third one reverse-complemented, and every
/// fortieth with its first ten letters in lower case.
fn query_file(name: &str, count: usize, length: impl Fn(usize) -> usize) -> PathBuf {
    let subject = subject_letters();
    let step = (subject.len() - 40) / count;
    let mut text = String::new();
    for i in 0..count {
        let len = length(i);
        let mut seq = subject[i * step..i * step + len].to_vec();
        if i % 3 == 1 {
            seq = reverse_complement(&seq);
        }
        if i % 40 == 7 {
            seq[..10].make_ascii_lowercase();
        }
        text.push_str(&format!(
            ">{name}_{i}\n{}\n",
            String::from_utf8(seq).unwrap()
        ));
    }
    // One directory per process: nextest runs each test in a process of its own, and a
    // process that wrote these files again while another one's search read them cut its input.
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("blastn_seed_bound")
        .join(std::process::id().to_string());
    std::fs::create_dir_all(&dir).expect("work directory");
    let file = dir.join(format!("{name}.fa"));
    std::fs::write(&file, text).expect("query file");
    file
}

/// 600 24-mers, then 200 queries of 18 to 30 letters, then 20 more 24-mers (19,673 letters: a
/// query block over 8000 letters takes the diagonal hash).
fn queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| {
        query_file("short", 820, |i| {
            if (600..800).contains(&i) {
                18 + (i * 7) % 13
            } else {
                24
            }
        })
    })
}

/// 100 24-mers (2,400 letters: a query block under 8000 letters takes the diagonal array).
fn few_queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| query_file("few", 100, |_| 24))
}

/// One search of `query` against LC738868, `-outfmt 6` on standard output, with the given
/// variables as its only `LOSAT_*` variables. `LOSAT_BLASTX_WORKER_LOG` stays: a binary built
/// with the `blastx-worker-probe` feature (`cargo test --all-features`, as in CI) needs that
/// file name as soon as a search has more than one thread, and it selects nothing. Returns the
/// report, the standard error and the exit status.
fn blastn(
    query: &Path,
    task_args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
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
        .arg(fixture("LC738868.fasta"))
        .args(task_args)
        .args(["-evalue", "0.001", "-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    (output.stdout, stderr, output.status.code())
}

/// The count `N` of the line `[X_STATS] BNSEEDBOUND rejected=N` in `stderr`, if it has one.
fn rejected(stderr: &str) -> Option<u64> {
    stderr.lines().find_map(|line| {
        line.strip_prefix("[X_STATS] BNSEEDBOUND rejected=")
            .map(|count| count.parse().expect("a count"))
    })
}

/// For one query file and task: at each of `thread_counts`, the search with the switch on (no
/// variable) gives the report, standard error and exit status of the search at `0`, and the
/// report has hits; under `LOSAT_X_STATS` the two give the same report again, the search with
/// the switch on prints its count of rejected seeds, more than none (the line is printed only
/// then, so a search whose bound rejected nothing fails here), and the search at `0` prints none.
fn check(query: &Path, task_args: &[&str], thread_counts: &[u32]) {
    for &threads in thread_counts {
        let off = blastn(query, task_args, threads, &[OFF]);
        assert_eq!(off.2, Some(0), "{task_args:?} threads {threads}: {}", off.1);
        assert!(
            !off.0.is_empty(),
            "{task_args:?} threads {threads}: no hits"
        );
        let on = blastn(query, task_args, threads, &[]);
        assert!(
            on == off,
            "{task_args:?} threads {threads}: the search differs with the switch on: {} / {}",
            on.1,
            off.1
        );

        let off_stats = blastn(query, task_args, threads, &[OFF, STATS]);
        let on_stats = blastn(query, task_args, threads, &[STATS]);
        assert!(
            on_stats.0 == off.0 && off_stats.0 == off.0,
            "{task_args:?} threads {threads}: the report differs under LOSAT_X_STATS"
        );
        assert_eq!(off_stats.2, Some(0), "{task_args:?} threads {threads}");
        assert_eq!(on_stats.2, Some(0), "{task_args:?} threads {threads}");
        assert_eq!(
            rejected(&off_stats.1),
            None,
            "{task_args:?} threads {threads}: a count at 0"
        );
        let count = rejected(&on_stats.1);
        assert!(
            matches!(count, Some(n) if n > 0),
            "{task_args:?} threads {threads}: no rejected seeds:\n{}",
            on_stats.1
        );
    }
}

/// Reward 1 and penalty -3: the raw ungapped X-drop (about 10 at the default 20 bits) is far below
/// `x_limit` (24, eight mismatches), so a seed with a few mismatches in a row next to its word on
/// each side is rejected, as most chance seeds of these short queries are (870,914 at 1 and 2
/// threads in a debug build of the change).
#[test]
fn blastn_short_gives_the_same_search_on_the_diagonal_hash() {
    check(queries(), &["-task", "blastn-short"], &[1, 2]);
}

/// As above, on the diagonal array (109,596 rejected at 1 and 2 threads).
#[test]
fn blastn_short_gives_the_same_search_on_the_diagonal_array() {
    check(few_queries(), &["-task", "blastn-short"], &[1, 2]);
}

/// `-task blastn` scores reward 2 and penalty -3; its `x_limit` is 24 too and the raw X-drop a
/// little under it at the default 20 bits, so only a seed whose eight cells on each side are all
/// mismatches is rejected: few, but more than none (8,754 at 1 and 2 threads).
#[test]
fn blastn_word_7_gives_the_same_search() {
    check(queries(), &["-task", "blastn", "-word_size", "7"], &[1, 2]);
}

/// Reward 2 and penalty -3 under blastn-short's word of 7, as `blastn_word_7_gives_the_same_search`
/// (9,372 rejected at 1 and 2 threads).
#[test]
fn blastn_short_reward_2_gives_the_same_search() {
    check(
        queries(),
        &["-task", "blastn-short", "-reward", "2", "-penalty", "-3"],
        &[1, 2],
    );
}

/// Two-hit mode (`na_scan::scan_na_lookup` with a window above 0, `hit_ready && !off_found`):
/// a word within the window of its diagonal's last hit (the second word of a pair; no
/// off-diagonal search) is bounded as a one-hit word is, and blastn-short's 1/-3 rejects 3,229
/// such seeds on the diagonal hash at one thread (fewer than one-hit mode: most words are the
/// first of their diagonal and fail without an extension).
#[test]
fn blastn_short_two_hit_gives_the_same_search_on_the_diagonal_hash() {
    check(
        queries(),
        &["-task", "blastn-short", "-window_size", "40"],
        &[1],
    );
}

/// As above, on the diagonal array (460 rejected at one thread).
#[test]
fn blastn_short_two_hit_gives_the_same_search_on_the_diagonal_array() {
    check(
        few_queries(),
        &["-task", "blastn-short", "-window_size", "40"],
        &[1],
    );
}
