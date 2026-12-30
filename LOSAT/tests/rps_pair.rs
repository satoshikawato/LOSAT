//! LOSAT_X_RPSPAIR (class always, no LOSAT_X_REACH mark): rpsblast, rpstblastn and deltablast (its
//! CDD domain search) write the same report, messages and exit status with the pair extension of
//! `rps_search/x_pair.rs` (the default) as with `LOSAT_X_RPSPAIR=0`, on one and two threads; with
//! LOSAT_X_STATS the default prints `[X_STATS] RPSPAIR extensions=N` with N above zero (when the
//! binary has the `xstats` feature) and `=0` prints no such line, so the new extension ran.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// `losat words...` in `dir`, without LOSAT or NCBI variables (as `rps_pipeline.rs`'s helper;
/// `LOSAT_BLASTX_WORKER_LOG` stays for a binary with the `blastx-worker-probe` feature).
fn losat(dir: &Path, switch: Option<&str>, args: &[String]) -> (Option<i32>, Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI_")
            || matches!(text.as_ref(), "BLASTDB" | "BATCH_SIZE" | "ARCHIVE_FORMAT")
        {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .env("BLASTDB", dir)
        .env("LOSAT_X_STATS", "1")
        .current_dir(dir)
        .args(args);
    if let Some(value) = switch {
        command.env("LOSAT_X_RPSPAIR", value);
    }
    let output = command.output().expect("run losat");
    (
        output.status.code(),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// The `[X_STATS] RPSPAIR extensions=N` lines of `stderr` as their `N`, and `stderr` without
/// the `[X_STATS]` lines (the counters differ between the arms by design).
fn split_stats(stderr: &str) -> (Vec<u64>, String) {
    let mut counts = Vec::new();
    let mut rest = String::new();
    for line in stderr.lines() {
        if let Some(n) = line.strip_prefix("[X_STATS] RPSPAIR extensions=") {
            counts.push(n.trim().parse().expect("a count"));
        } else if !line.starts_with("[X_STATS]") {
            rest.push_str(line);
            rest.push('\n');
        }
    }
    (counts, rest)
}

fn check(name: &str, args: &str) {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = temp_support::TempPath::new(std::env::temp_dir().join(format!(
        "losat_rps_pair_{name}_{}_{nanos}",
        std::process::id()
    )));
    fs::create_dir_all(&dir).unwrap();
    let fix = fixtures();
    let words: Vec<String> = args
        .split_whitespace()
        .map(|word| word.replace("{FIX}", fix.to_str().unwrap()))
        .collect();
    for threads in ["1", "2"] {
        let mut words = words.clone();
        words.extend(["-num_threads".to_string(), threads.to_string()]);
        let (rc_on, out_on, err_on) = losat(&dir, None, &words);
        let (rc_off, out_off, err_off) = losat(&dir, Some("0"), &words);
        assert_eq!(rc_on, Some(0), "{name} t={threads} default: {err_on}");
        assert!(!out_on.is_empty(), "{name} t={threads}: an empty report");
        assert_eq!(
            rc_on, rc_off,
            "{name} t={threads}: exit status; =0: {err_off}"
        );
        assert!(
            out_on == out_off,
            "{name} t={threads}: the report differs with LOSAT_X_RPSPAIR=0"
        );
        let (counts_on, rest_on) = split_stats(&err_on);
        let (counts_off, rest_off) = split_stats(&err_off);
        assert_eq!(rest_on, rest_off, "{name} t={threads}: messages");
        assert!(
            counts_off.is_empty(),
            "{name} t={threads} =0: {counts_off:?}"
        );
        if cfg!(feature = "xstats") {
            assert!(
                counts_on.len() == 1 && counts_on[0] > 0,
                "{name} t={threads}: the default's RPSPAIR line {counts_on:?}"
            );
        }
    }
}

#[test]
fn rpsblast_report_is_the_same_with_the_pair_extension_on_and_off() {
    check(
        "rpsblast",
        "rpsblast -db {FIX}/db_search/delta/deltatest -query {FIX}/db_search/delta/q_serpin.faa \
         -evalue 1e-10 -outfmt 6",
    );
}

#[test]
fn rpstblastn_report_is_the_same_with_the_pair_extension_on_and_off() {
    check(
        "rpstblastn",
        "rpstblastn -db {FIX}/db_search/delta/deltatest -query {FIX}/fasta/rps/nq.fna",
    );
}

#[test]
fn deltablast_report_is_the_same_with_the_pair_extension_on_and_off() {
    check(
        "deltablast",
        "deltablast -db {FIX}/db_search/delta/dbs -rpsdb {FIX}/db_search/delta/deltatest \
         -query {FIX}/db_search/delta/q_serpin.faa -num_iterations 2",
    );
}
