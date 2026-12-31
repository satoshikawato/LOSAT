//! The branch-free two-hit test of BLASTP's per-hit seed loop (`LOSAT_X_BPHITBF`,
//! `src/algorithm/blastp/x_seed_fused.rs`, module header) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:538-551
//! The switch is in the strict set (on unless it is `0`).
//! The per-hit loop takes these two outcomes without a branch where its range holds and hands the
//! others to the reference's statements, with the same entries and the same calls of the
//! extension (the module's argument), so the property under test is that the report does not
//! depend on it. That reports equal NCBI's is the business of the BLASTP fixtures. The searches set
//! `LOSAT_X_BPDIAG=0`, so that the fused loop tests the hits one after the other (the default on
//! aarch64 and on x86-64 without SSSE3, SSE4.1 or POPCNT), besides the default. With `LOSAT_X_STATS` the
//! `[X_STATS] BPHITBF subjects=` line counts the subjects the branch-free loop scanned (with the
//! `xstats` feature, as in `cargo test --all-features`): all 150 of them at a two-hit window above
//! the word size, none at a window equal to the word size, where the loop keeps its statements,
//! and none of blastp-fast's (its loops on the compressed table keep their tests); the line is
//! absent with `LOSAT_X_BPHITBF=0`.
//!
//! The queries are the first 30 proteins of AP027131, the subjects the first 150 proteins of the
//! related AP027133, so there are extensions, flag-1 entries and HSPs.

use crate::support::{counts, fasta, first_records, losat, Inputs, LosatCommand, Run};

/// The per-hit loop of the fused loop (`LOSAT_X_BPDIAG`'s batches off).
const PER_HIT: (&str, &str) = ("LOSAT_X_BPDIAG", "0");
const OFF: (&str, &str) = ("LOSAT_X_BPHITBF", "0");
const ON: (&str, &str) = ("LOSAT_X_BPHITBF", "1");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// The inputs of the searches: the first 30 proteins of AP027131 and the first 150 of AP027133.
fn inputs() -> Inputs {
    Inputs::of_texts(
        "blastp-hitbf",
        &first_records(&fasta("AP027131.faa"), 30),
        &first_records(&fasta("AP027133.faa"), 150),
        "prot",
    )
}

/// The number after `name=` in the `[X_STATS] <counter>` line, or `None` without that line.
fn stats(run: &Run, counter: &str, name: &str) -> Option<u64> {
    counts(&run.stderr, &format!("[X_STATS] {counter} "), [name]).map(|[number]| number)
}

/// One run with `env` as its only variables that choose a code path.
fn blastp(args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg("blastp").args(args).vars(env).run()
}

/// The arguments of one search: `-subject` or `-db`, task, outfmt, threads, window.
fn search(
    inputs: &Inputs,
    db: bool,
    task: &str,
    outfmt: &str,
    threads: &str,
    window: &str,
) -> Vec<String> {
    let target = inputs.target(db);
    [
        "-query",
        inputs.query.to_str().unwrap(),
        target[0],
        target[1],
        "-task",
        task,
        "-outfmt",
        outfmt,
        "-num_threads",
        threads,
        "-window_size",
        window,
    ]
    .map(String::from)
    .to_vec()
}

#[test]
fn the_branch_free_test_gives_the_reports_of_the_loop_without_it() {
    let inputs = inputs();
    for db in [false, true] {
        for (task, outfmt, threads, window) in [
            ("blastp", "6", "1", "40"),
            ("blastp", "7", "3", "40"),
            ("blastp", "6", "1", "200"),
            ("blastp-fast", "6", "1", "40"),
            ("blastp-fast", "7", "3", "200"),
        ] {
            let args = search(&inputs, db, task, outfmt, threads, window);
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let what = format!("db={db} {task} outfmt={outfmt} threads={threads} window={window}");
            let reference = blastp(&args, &[PER_HIT, OFF]);
            assert_eq!(reference.code, Some(0), "{what}: {}", reference.stderr);
            assert!(!reference.stdout.is_empty(), "{what}: no report");
            // The per-hit loop with the test; the default (the AVX2 or the 128-bit batches
            // where the CPU has them, else the per-hit loop).
            for (arm, run, against) in [
                ("on", blastp(&args, &[PER_HIT]), &reference),
                ("named", blastp(&args, &[PER_HIT, ON]), &reference),
                ("default", blastp(&args, &[]), &reference),
                ("default off", blastp(&args, &[OFF]), &reference),
            ] {
                assert_eq!(run.code, against.code, "{what} {arm}: {}", run.stderr);
                assert!(run.stdout == against.stdout, "{what} {arm}: report differs");
                assert_eq!(run.messages(), against.messages(), "{what} {arm}");
            }
        }
    }
}

#[test]
fn the_branch_free_loop_scans_every_subject_in_its_range() {
    let inputs = inputs();
    // The `xstats` feature counts the subjects; a build without it prints no line.
    let counted = cfg!(feature = "xstats");
    // A two-hit window above the word size (3): every subject; a window equal to the word size, and
    // blastp-fast (the compressed table's loops): none.
    for (task, window, all) in [
        ("blastp", "40", true),
        ("blastp", "3", false),
        ("blastp-fast", "40", false),
    ] {
        let what = format!("{task} window={window}");
        let args = search(&inputs, false, task, "6", "1", window);
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let reference = blastp(&args, &[PER_HIT, OFF]);
        let run = blastp(&args, &[PER_HIT, STATS]);
        assert_eq!(run.code, Some(0), "{what}: {}", run.stderr);
        assert!(run.stdout == reference.stdout, "{what}: report differs");
        let subjects = stats(&run, "BPHITBF", "subjects");
        if counted && all {
            assert!(
                subjects.is_some_and(|subjects| subjects >= 150),
                "{what}: {subjects:?} subjects in {}",
                run.stderr
            );
        } else {
            assert_eq!(subjects, None, "{what}: {}", run.stderr);
        }
        // Without the switch the loop with the test does not run and there is no BPHITBF line.
        let off = blastp(&args, &[PER_HIT, STATS, OFF]);
        assert_eq!(off.code, Some(0), "{what}: {}", off.stderr);
        assert!(off.stdout == reference.stdout, "{what}: off differs");
        assert_eq!(stats(&off, "BPHITBF", "subjects"), None, "{what}");
    }
}
