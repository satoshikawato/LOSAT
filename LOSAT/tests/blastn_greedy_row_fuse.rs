//! The megablast greedy rows in two passes per block (`LOSAT_X_GREEDYROWFUSE`, in the strict set;
//! `src/algorithm/blastn/alignment/x_greedy_row_fuse.rs`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/greedy_align.c:537,571-573
//! The switch chooses between two forms of one distance of `BLAST_GreedyAlign`: three passes (`=0`)
//! or two (the unit tests compare them on single distances and whole alignments). x86-64 CPUs with
//! AVX2, BMI1, BMI2 and LZCNT run either in a build for them. So the report must not depend on it,
//! and with `LOSAT_X_STATS` the `[X_STATS] GREEDYROWFUSE kernel= fused_rows=` line says which form
//! ran and how many distances the two passes ran. Every traceback runs the rows; the preliminary
//! stage runs its own fused loop (GREEDYFUSE).
//!
//! Searches: NZ_CP006932 against itself (the frozen NCBI 2.17.0 report of
//! `src/algorithm/blastn/blast_engine/megablast_xdrop_tests.rs`), and Sakai against MG1655
//! (`-outfmt 0`, the alignments letter by letter).

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{worker_log_if_unset, TempFile};

const OFF: (&str, &str) = ("LOSAT_X_GREEDYROWFUSE", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const LINE: &str = "[X_STATS] GREEDYROWFUSE ";

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// One megablast search with `variables` as its only `LOSAT_*` variables, except
/// `LOSAT_BLASTX_WORKER_LOG`: a build with the worker probe (`--all-features`, as in CI) writes
/// to that file as soon as a pool starts, so the caller's value is kept, or a file of the temporary
/// directory is named. Returns the report and the standard error.
fn megablast(
    query: &str,
    subject: &str,
    outfmt: &str,
    threads: u32,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String, Option<TempFile>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(&*text, "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE")
        {
            command.env_remove(name);
        }
    }
    let log = worker_log_if_unset(&mut command, "blastn_greedy_row_fuse_worker");
    let output = command
        .arg("blastn")
        .args(["-task", "megablast"])
        .arg("-query")
        .arg(fasta(query))
        .arg("-subject")
        .arg(fasta(subject))
        .args(["-outfmt", outfmt])
        .args(["-num_threads", &threads.to_string()])
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{query} x {subject} {variables:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr, log)
}

/// `kernel=` and `fused_rows=` of the one `[X_STATS] GREEDYROWFUSE` line; `None` without it.
fn row_line(stderr: &str) -> Option<(String, u64)> {
    let lines: Vec<_> = stderr.lines().filter(|l| l.starts_with(LINE)).collect();
    assert!(lines.len() <= 1, "one {LINE}line per process:\n{stderr}");
    let line = lines.first()?;
    let value = |field: &str| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {line}"))
            .to_string()
    };
    Some((
        value("kernel"),
        value("fused_rows").parse().expect("a number"),
    ))
}

/// The name of the three passes' build on this CPU: `avx2` on x86-64 with AVX2, BMI1, BMI2 and
/// LZCNT, else `plain`.
fn three_passes() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2")
        && std::is_x86_feature_detected!("bmi1")
        && std::is_x86_feature_detected!("bmi2")
        && std::is_x86_feature_detected!("lzcnt")
    {
        return "avx2";
    }
    "plain"
}

/// The line of a run with `LOSAT_X_STATS`: the default's two passes with their distances counted,
/// and with `=0` the three passes and no counted distance.
fn check_line(stderr: &str, off: bool, what: &str) {
    let (kernel, fused_rows) =
        row_line(stderr).unwrap_or_else(|| panic!("{what}: no line\n{stderr}"));
    if off {
        assert_eq!((&*kernel, fused_rows), (three_passes(), 0), "{what}");
    } else {
        assert_eq!(kernel, "fused", "{what}");
        assert!(fused_rows > 0, "{what}: no fused row ran");
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/greedy_align.c:537
/// NZ_CP006932 against itself: the default's report (the fused build, and with `LOSAT_X_STATS` the
/// build that counts its distances) and `=0`'s are the frozen NCBI report, and the line says which
/// build ran.
#[test]
fn megablast_with_fused_rows_gives_the_ncbi_report() {
    let ncbi: &[u8] = include_bytes!("fixtures/megablast_automatic_xdrop.outfmt6");
    let (report, stderr, _log) = megablast("NZ_CP006932.fasta", "NZ_CP006932.fasta", "6", 1, &[]);
    assert!(
        report == ncbi,
        "NZ_CP006932: the report differs from NCBI's"
    );
    assert_eq!(stderr, "", "NZ_CP006932: no line without LOSAT_X_STATS");
    for off in [false, true] {
        let mut variables = vec![STATS];
        if off {
            variables.push(OFF);
        }
        let (report, stderr, _log) =
            megablast("NZ_CP006932.fasta", "NZ_CP006932.fasta", "6", 1, &variables);
        let what = format!("NZ_CP006932 off={off}");
        assert!(report == ncbi, "{what}: the report differs from NCBI's");
        check_line(&stderr, off, &what);
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/greedy_align.c:537
/// Sakai against MG1655 with the alignments (`-outfmt 0`): the default's report (the fused build at
/// one thread, the counting build at four) is `=0`'s, and no `[X_STATS]` line without
/// `LOSAT_X_STATS`.
#[test]
fn megablast_with_fused_rows_gives_the_report_without_them() {
    const OUTFMT: &str = "0";
    let (reference, stderr, _log) = megablast("Sakai.fna", "MG1655.fna", OUTFMT, 1, &[OFF]);
    assert!(!reference.is_empty(), "no hits");
    assert_eq!(stderr, "");
    let (report, stderr, _log) = megablast("Sakai.fna", "MG1655.fna", OUTFMT, 1, &[]);
    assert!(
        report == reference,
        "Sakai x MG1655: the report differs from =0's"
    );
    assert_eq!(stderr, "", "Sakai x MG1655");
    let (report, stderr, _log) = megablast("Sakai.fna", "MG1655.fna", OUTFMT, 4, &[STATS]);
    assert!(
        report == reference,
        "Sakai x MG1655 threads 4: the report differs from =0's"
    );
    check_line(&stderr, false, "Sakai x MG1655 threads 4");
}
