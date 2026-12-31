//! blastp-fast's flat compressed scan lists the subject offsets without a branch on the presence
//! bit on every query's table (`LOSAT_X_BPCLUTSCANBF`,
//! `src/algorithm/tblastx/lookup/x_clut_direct.rs` `for_each_cell`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
//! The switch is in the strict set (on unless it is `0`). The branch-free list holds the offsets
//! and indices of the loop with the branch, in the same order (the lib test
//! `flat_scans_give_the_reference_scans_hits` compares both with the reference scan), so the
//! property under test is that the report does not depend on it, for subjects read from FASTA
//! (`-subject`) and from a database (`-db`), at 1 and 2 threads. That reports equal NCBI's is the
//! business of the BLASTP fixtures. Every flat compressed table takes the list (until 2026-11-02 a
//! table with fewer than 500 used cells per 10,000 kept the branch natively); only
//! `LOSAT_X_BPCLUTSCANBF=0` and the reference compressed table (`LOSAT_X_BPCLUT=0`) keep the loop
//! with the branch. Exact blastp builds no compressed table, and the switch does not act.
//!
//! The loops after the list (blastp-fast's fused loop with the branch-free two-hit test and the
//! staged copy, `src/algorithm/blastp/x_seed_fused_clut.rs`; always taken on a table
//! with the branch-free list) are part of the default run here, and the report must not change
//! with the loop with the branch. The subjects include records shorter than a word, which take
//! the branch-free test's loop without the staged copy.
//!
//! With `LOSAT_X_STATS` (and the `xstats` feature, as in `cargo test --all-features`) the
//! `[X_STATS] BPFLAT lean= fseed= bf= branch=` line counts the subjects each loop on the flat table
//! scanned, so the default arm is shown to run `x_scan_flat_lean` (the proteins) and
//! `x_scan_flat_fseed_loop` (the records shorter than a word), and the `=0` arm the loop with
//! the branch alone; the reference table prints no such line; a build without the feature prints
//! none. `LOSAT_X_STATS` changes neither the report nor the other messages. A build without the
//! `parallel` feature runs the one-thread cases only.
//!
//! The dense query is the first 30 proteins of AP027131 (9,948 residues; its table uses 30.9 % of
//! the cells), the sparse one its first protein (455 residues; 1.66 %, a table that kept the
//! branch under the old rule); the subjects are the first 150 proteins of the related AP027133.

use std::path::PathBuf;

use crate::support::{
    counts, fasta, first_records, losat, makeblastdb, scratch, LosatCommand, Run, TempPath,
};

const OFF: (&str, &str) = ("LOSAT_X_BPCLUTSCANBF", "0");
const REFERENCE_TABLE: (&str, &str) = ("LOSAT_X_BPCLUT", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// The inputs of the searches, removed when dropped.
struct Inputs {
    _dir: TempPath,
    dense: PathBuf,
    sparse: PathBuf,
    subject: PathBuf,
    db: String,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("blastp_fast_scan_bf_inputs");
        let dense = dir.join("dense.faa");
        let sparse = dir.join("sparse.faa");
        let subject = dir.join("subject.faa");
        std::fs::write(&dense, first_records(&fasta("AP027131.faa"), 30)).unwrap();
        std::fs::write(&sparse, first_records(&fasta("AP027131.faa"), 1)).unwrap();
        // Records of 1, 3 and 4 residues (shorter than a word of 5) follow the proteins.
        let mut subjects = first_records(&fasta("AP027133.faa"), 150);
        subjects.push_str(">short1\nM\n>short3\nMKV\n>short4\nMKVL\n");
        std::fs::write(&subject, subjects).unwrap();
        let db = makeblastdb(&subject, "prot", &dir.join("db"), &[]);
        Inputs {
            _dir: dir,
            dense,
            sparse,
            subject,
            db,
        }
    }
}

/// Standard error without the `[X_STATS]` lines.
fn messages(run: &Run) -> String {
    run.stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// The number after `name=` in the `[X_STATS] BPFLAT` line, or `None` without that line.
fn flat(run: &Run, name: &str) -> Option<u64> {
    counts(&run.stderr, "[X_STATS] BPFLAT ", [name]).map(|[number]| number)
}

/// `blastp` with `env`.
fn blastp(args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg("blastp").args(args).vars(env).run()
}

/// Default and `=0` (and, on one case, the reference compressed table) give the same report and
/// messages for blastp-fast on `-subject` and `-db` at 1 and 2 threads, for the dense and the
/// sparse query: the default takes the branch-free list on both tables.
#[test]
fn blastp_fast_reports_do_not_depend_on_the_branch_free_list() {
    let inputs = Inputs::new();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.as_str();
    // The `xstats` feature counts the subjects; a build without it prints no BPFLAT line.
    let counted = cfg!(feature = "xstats");
    for (query, dense) in [(&inputs.dense, true), (&inputs.sparse, false)] {
        let query = query.to_str().unwrap();
        for (source, target) in [("-subject", subject), ("-db", db)] {
            for threads in ["1", "2"] {
                // A build without the `parallel` feature refuses two threads.
                if threads == "2" && !cfg!(feature = "parallel") {
                    continue;
                }
                let case = format!("dense {dense} {source} n{threads}");
                let args = [
                    "-task",
                    "blastp-fast",
                    "-query",
                    query,
                    source,
                    target,
                    "-outfmt",
                    "6",
                    "-evalue",
                    "10",
                    "-num_threads",
                    threads,
                ];
                let on = blastp(&args, &[]);
                assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
                assert!(!on.stdout.is_empty(), "{case}: no hits");
                let mut arms = vec![("off", OFF)];
                // The reference compressed table, on one case: it builds no flat table and keeps
                // its loop.
                if dense && source == "-subject" && threads == "1" {
                    arms.push(("reference table", REFERENCE_TABLE));
                }
                for (label, env) in arms {
                    let run = blastp(&args, &[env]);
                    assert_eq!(run.code, Some(0), "{case} {label}: {}", run.stderr);
                    assert!(run.stdout == on.stdout, "{case} {label}: report differs");
                    assert_eq!(run.stderr, on.stderr, "{case} {label}: messages");
                }
                // The loops that ran, counted per subject. A build without the feature prints no
                // line, with `LOSAT_X_STATS` or without.
                let on_stats = blastp(&args, &[STATS]);
                assert_eq!(on_stats.code, Some(0), "{case} stats: {}", on_stats.stderr);
                assert!(on_stats.stdout == on.stdout, "{case} stats: report differs");
                assert_eq!(messages(&on_stats), on.stderr, "{case} stats: messages");
                let off_stats = blastp(&args, &[STATS, OFF]);
                assert_eq!(
                    off_stats.code,
                    Some(0),
                    "{case} off stats: {}",
                    off_stats.stderr
                );
                assert!(
                    off_stats.stdout == on.stdout,
                    "{case} off stats: report differs"
                );
                assert_eq!(
                    messages(&off_stats),
                    on.stderr,
                    "{case} off stats: messages"
                );
                let reference_stats = blastp(&args, &[STATS, REFERENCE_TABLE]);
                assert_eq!(
                    reference_stats.code,
                    Some(0),
                    "{case}: {}",
                    reference_stats.stderr
                );
                assert!(
                    reference_stats.stdout == on.stdout,
                    "{case} ref stats: report differs"
                );
                // The reference table runs none of the flat table's loops.
                assert_eq!(
                    flat(&reference_stats, "lean"),
                    None,
                    "{case}: {}",
                    reference_stats.stderr
                );
                if counted {
                    let loops = ["lean", "fseed", "bf", "branch"];
                    let on_n = loops.map(|name| flat(&on_stats, name));
                    let off_n = loops.map(|name| flat(&off_stats, name));
                    let msg = format!("{case}: {}", on_stats.stderr);
                    // Each subject is scanned once per search (150 proteins and the three short
                    // records). Default: the proteins take the list two offsets per step, the
                    // records of 1, 3 and 4 residues the loop for subjects shorter than a word
                    // (wasm32 too since 2026-11-18), none the loop with the branch.
                    assert_eq!(on_n[0], Some(150), "{msg}");
                    assert_eq!(on_n[1], Some(3), "{msg}");
                    assert_eq!(on_n[2], Some(0), "{msg}");
                    assert_eq!(on_n[3], Some(0), "{msg}");
                    // `=0`: the loop with the branch alone, on every subject.
                    let msg = format!("{case} off: {}", off_stats.stderr);
                    assert_eq!(off_n[3], Some(153), "{msg}");
                    assert_eq!(off_n[..3], [Some(0); 3], "{msg}");
                } else {
                    assert_eq!(flat(&on_stats, "lean"), None, "{case}: {}", on_stats.stderr);
                    assert_eq!(
                        flat(&off_stats, "branch"),
                        None,
                        "{case}: {}",
                        off_stats.stderr
                    );
                }
            }
        }
    }
}

/// Exact blastp builds no compressed table: the same report with `=0`.
#[test]
fn exact_blastp_does_not_depend_on_the_switch() {
    let inputs = Inputs::new();
    let args = [
        "-query",
        inputs.sparse.to_str().unwrap(),
        "-subject",
        inputs.subject.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    let on = blastp(&args, &[]);
    assert_eq!(on.code, Some(0), "{}", on.stderr);
    assert!(!on.stdout.is_empty(), "no hits");
    let off = blastp(&args, &[OFF]);
    assert_eq!(off.code, Some(0), "{}", off.stderr);
    assert!(off.stdout == on.stdout, "report differs");
}
