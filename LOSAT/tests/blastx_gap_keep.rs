//! `LOSAT_X_BXGAPKEEP`: BLASTX's workers keep the interval tree and the DP memory of the gapped
//! stage from one subject to the next. The reports are the frozen NCBI BLAST+ 2.17.0 ones
//! (`tests/db_search_manifest/blastx.tsv`) with it and with `=0`, at 1 and 4 threads, and the count
//! of scratches made (`LOSAT_X_STATS`) shows which of the two ran.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:289-323

use std::path::Path;
use std::process::Command;

/// The search's report and the counts of its `[X_STATS] BXGAPKEEP` line: the gapped stages and
/// ordinary tracebacks started, and the scratches made for them. No other `LOSAT_*` variable that
/// chooses a code path is set (`LOSAT_BLASTX_WORKER_LOG` stays: a build with the
/// `blastx-worker-probe` feature needs it, and it selects nothing).
fn blastx(options: &[&str], threads: &str, keep: bool) -> (Vec<u8>, u64, u64) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    if !keep {
        command.env("LOSAT_X_BXGAPKEEP", "0");
    }
    let output = command
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .env("LOSAT_X_STATS", "1")
        .args(["blastx", "-db", "tests/db_search/bslice"])
        .args(["-query", "tests/db_search/bslice_q.fna", "-outfmt", "6"])
        .args(options)
        .args(["-num_threads", threads])
        .output()
        .expect("run losat");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    let line = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] BXGAPKEEP "))
        .unwrap_or_else(|| panic!("no BXGAPKEEP line: {stderr}"));
    let count = |name: &str| {
        line.split(' ')
            .find_map(|field| field.strip_prefix(name))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("no {name} in {line}"))
    };
    let (started, made) = (count("started="), count("made="));
    (output.stdout, started, made)
}

#[test]
fn the_kept_scratch_gives_the_frozen_ncbi_reports() {
    for (frozen, options) in [
        ("db.blastx.default.6.out", &[][..]),
        // The ordinary traceback, and many HSPs.
        (
            "db.sp.blastx.cbs0.6.out",
            &["-searchsp", "1000", "-comp_based_stats", "0"][..],
        ),
    ] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search")
            .join(frozen);
        let ncbi = std::fs::read(path).unwrap();
        for threads in ["1", "4"] {
            let (report, started, made) = blastx(options, threads, true);
            assert!(report == ncbi, "{frozen}, {threads} threads");
            assert!(
                made > 0 && made < started,
                "{frozen}, {threads} threads: {made} scratches for {started} starts"
            );
            let (report, started, made) = blastx(options, threads, false);
            assert!(report == ncbi, "{frozen}, {threads} threads, =0");
            assert_eq!(made, started, "{frozen}, {threads} threads, =0");
        }
    }
}
