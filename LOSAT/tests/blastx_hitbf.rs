//! The branch-free two-hit test of BLASTX's direct seed loop (`LOSAT_X_BXHITBF`,
//! `src/algorithm/blastx/x_seed_scan.rs`, module header) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:538-551
//! The switch is in the strict set (on unless it is `0`).
//! The direct loop takes these two outcomes without a branch where its range holds and hands the
//! others to the statements of the reference word finder, with the same cell states and the same
//! init HSPs (the module's argument), so the property under test is that the report does not
//! depend on it. That reports equal NCBI's is the business of the BLASTX fixtures. The searches set
//! `LOSAT_X_BXDIAG=0`, so that the direct loop scans every subject (the default where the CPU has no
//! AVX2 or POPCNT: aarch64, WebAssembly; also with `LOSAT_X_BXCROSS=0`), besides the default. At
//! the one-hit window and at a window equal to the word size the loop keeps its statements, so the reports must not depend on the switch there
//! either.
//!
//! The queries are 6 pieces of AP027131 of 1,500 to 3,900 letters each; the subjects are the first
//! 150 proteins of AP027131, so there are extensions, flag-1 cells and HSPs.

use crate::support::{fasta, losat, records, Inputs, LosatCommand, Record, Run};

/// The direct loop on every subject (`LOSAT_X_BXDIAG`'s fused loop off).
const DIRECT: (&str, &str) = ("LOSAT_X_BXDIAG", "0");
const OFF: (&str, &str) = ("LOSAT_X_BXHITBF", "0");
const ON: (&str, &str) = ("LOSAT_X_BXHITBF", "1");

/// The inputs of the searches: six pieces of the AP027131 genome and its first 150 proteins.
fn inputs() -> Inputs {
    let genome = &records(&fasta("AP027131.fasta"))[0].1;
    let queries: Vec<Record> = (0..6)
        .map(|index| {
            let start = index * 80_000;
            let length = 1_500 + (index * 479) % 2_400;
            let title = format!("q{index} piece {start}");
            (title, genome[start..start + length].to_vec())
        })
        .collect();
    let proteins = &records(&fasta("AP027131.faa"))[..150];
    Inputs::new("blastx-hitbf", &queries, proteins, "prot")
}

/// One run with `env` as its only variables that choose a code path.
fn blastx(args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg("blastx").args(args).vars(env).run()
}

/// The arguments of one search: `-subject` or `-db`, outfmt, threads, window.
fn search(inputs: &Inputs, db: bool, outfmt: &str, threads: &str, window: &str) -> Vec<String> {
    let target = inputs.target(db);
    [
        "-query",
        inputs.query.to_str().unwrap(),
        target[0],
        target[1],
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
        for (outfmt, threads, window) in [("6", "1", "40"), ("7", "3", "40"), ("6", "1", "200")] {
            let args = search(&inputs, db, outfmt, threads, window);
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let what = format!("db={db} outfmt={outfmt} threads={threads} window={window}");
            let reference = blastx(&args, &[DIRECT, OFF]);
            assert_eq!(reference.code, Some(0), "{what}: {}", reference.stderr);
            assert!(!reference.stdout.is_empty(), "{what}: no report");
            // The direct loop with the test; the default (the fused loop where it pays, the direct
            // loop elsewhere).
            for (arm, run, against) in [
                ("on", blastx(&args, &[DIRECT]), &reference),
                ("named", blastx(&args, &[DIRECT, ON]), &reference),
                ("default", blastx(&args, &[]), &reference),
            ] {
                assert_eq!(run.code, against.code, "{what} {arm}: {}", run.stderr);
                assert!(run.stdout == against.stdout, "{what} {arm}: report differs");
                assert_eq!(run.messages(), against.messages(), "{what} {arm}");
            }
        }
    }
}

#[test]
fn the_reports_do_not_depend_on_the_switch_where_the_loop_keeps_its_statements() {
    let inputs = inputs();
    // A window equal to the word size (3) and the one-hit window: the branch-free test does not act.
    for window in ["3", "0"] {
        let args = search(&inputs, false, "6", "1", window);
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let reference = blastx(&args, &[DIRECT, OFF]);
        assert_eq!(
            reference.code,
            Some(0),
            "window={window}: {}",
            reference.stderr
        );
        let run = blastx(&args, &[DIRECT, ON]);
        assert_eq!(run.code, Some(0), "window={window}: {}", run.stderr);
        assert!(
            run.stdout == reference.stdout,
            "window={window}: report differs"
        );
        assert_eq!(run.messages(), reference.messages(), "window={window}");
    }
}
