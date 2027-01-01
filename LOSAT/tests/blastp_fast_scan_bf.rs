//! blastp-fast's two-hit scan of the flat compressed table (the subject offsets listed without a
//! branch on the presence bit, `src/algorithm/tblastx/lookup/x_clut_direct.rs` `for_each_cell` and
//! `x_list_pairs_lean`; the loops after the list, `src/algorithm/blastp/x_seed_fused_clut.rs`) on
//! whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
//! The property under test is that the report is that of the reference compressed table
//! (`LOSAT_X_BPCLUT=0`), whose loop (`x_seed_fused_compressed.rs`) tests the presence bit with a
//! branch, for subjects read from FASTA (`-subject`) and from a database (`-db`), at 1 and 2
//! threads. That reports equal NCBI's is the business of the BLASTP fixtures. The subjects include
//! records shorter than a word, which take the branch-free test's loop without the staged copy.
//!
//! With `LOSAT_X_STATS` (and the `xstats` feature, as in `cargo test --all-features`) the
//! `[X_STATS] BPFLAT lean= fseed= bf=` line counts the subjects each loop on the flat table
//! scanned, so the default is shown to run `x_scan_flat_lean` (the proteins) and
//! `x_scan_flat_fseed_loop` (the records shorter than a word); the reference table prints no such
//! line; a build without the feature prints none. `LOSAT_X_STATS` changes neither the report nor
//! the other messages. A build without the `parallel` feature runs the one-thread cases only.
//!
//! The dense query is the first 30 proteins of AP027131 (9,948 residues; its table uses 30.9 % of
//! the cells), the sparse one its first protein (455 residues; 1.66 %); the subjects are the first
//! 150 proteins of the related AP027133.

use crate::support::{counts, losat, DenseAndSparse, LosatCommand, Run};

const REFERENCE_TABLE: (&str, &str) = ("LOSAT_X_BPCLUT", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// Records of 1, 3 and 4 residues (shorter than a word of 5) after the proteins of the subjects.
const SHORT_SUBJECTS: &str = ">short1\nM\n>short3\nMKV\n>short4\nMKVL\n";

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

/// The default and the reference compressed table give the same report and messages for
/// blastp-fast on `-subject` and `-db` at 1 and 2 threads, for the dense and the sparse query.
#[test]
fn blastp_fast_reports_are_those_of_the_reference_table() {
    let inputs = DenseAndSparse::new("blastp_fast_scan_bf_inputs", SHORT_SUBJECTS);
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
                // The loops that ran, counted per subject.
                let on_stats = blastp(&args, &[STATS]);
                assert_eq!(on_stats.code, Some(0), "{case} stats: {}", on_stats.stderr);
                assert!(on_stats.stdout == on.stdout, "{case} stats: report differs");
                assert_eq!(messages(&on_stats), on.stderr, "{case} stats: messages");
                let reference = blastp(&args, &[STATS, REFERENCE_TABLE]);
                let msg = format!("{case} reference table: {}", reference.stderr);
                assert_eq!(reference.code, Some(0), "{msg}");
                assert!(reference.stdout == on.stdout, "{msg}: report differs");
                assert_eq!(messages(&reference), on.stderr, "{msg}: messages");
                // The reference table runs none of the flat table's loops.
                assert_eq!(flat(&reference, "lean"), None, "{msg}");
                let msg = format!("{case}: {}", on_stats.stderr);
                let scanned = ["lean", "fseed", "bf"].map(|name| flat(&on_stats, name));
                if counted {
                    // Each subject is scanned once per search: the 150 proteins take the list two
                    // offsets per step, the records of 1, 3 and 4 residues the loop for subjects
                    // shorter than a word.
                    assert_eq!(scanned, [Some(150), Some(3), Some(0)], "{msg}");
                } else {
                    assert_eq!(scanned, [None; 3], "{msg}");
                }
            }
        }
    }
}
