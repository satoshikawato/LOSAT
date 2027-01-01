//! The partitioned seed stages of blastn's tables with `LOSAT_X_BNSEEDLISTS`
//! (`src/algorithm/blastn/blast_engine/x_pair_seed.rs` and `x_pair_seed_na.rs` `seed_stage_of`,
//! `src/algorithm/blastn/blast_engine/x_pair_seed_part.rs` `seed_stage_part_lists`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It changes how the partitioned stage of the strips hands each partition its seeds (the scan
//! into the partitions' lists) and merges them back (every bucket, the folds recording none), not
//! the seeds or their order, so the property under test is that the report does not depend on
//! it, and that the default took the switch's path (`LOSAT_X_REACH`).
//! Against a subject file (`-subject`) at two and four threads, against `=0` at both (and at four
//! with `LOSAT_X_PAIRPARHOME=0`, where the stage cuts the strips as before but folds without
//! recording its buckets): `-task blastn` and `megablast` of LC738874 against LC738868 (the
//! two-stage table, `LOSAT_X_PAIRPAR`), and `-task blastn-short` of 700 24-mers cut from
//! LC738868 against it (16,800 letters, the direct table, `LOSAT_X_PAIRPARNA`).
//! That those bytes equal NCBI's is the business of the fixture suites.

use std::path::Path;

use crate::support::nucl::short_queries;
use crate::support::{fasta, losat, scratch, LosatCommand, Reach};

const SWITCH: &str = "LOSAT_X_BNSEEDLISTS";
const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BNSEEDLISTS", "0");

/// One search of `query` against LC738868 (`-outfmt 6` on standard output) with `task_args`
/// and the given variables. Returns the report and the standard error.
fn search(
    query: &Path,
    task_args: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .args(task_args)
        .query(query)
        .subject(fasta("LC738868.fasta"))
        .args(["-evalue", "0.001", "-outfmt", "6"])
        .threads(threads)
        .vars(vars)
        .ok();
    (run.stdout, run.stderr)
}

/// For `query` with `task_args`: the report with the switch off at two and four threads, then by
/// default at two and four threads and by default with `LOSAT_X_PAIRPARHOME=0` at four, the same
/// bytes and standard error; the default took the switch's path and never the reference's, in a
/// partitioned stage (`LOSAT_X_PAIRPARFOLD`) of `stage`.
fn check(query: &Path, task_args: &[&str], stage: &str) {
    let (expected, expected_stderr) = search(query, task_args, 4, &[SWITCH_OFF]);
    assert!(!expected.is_empty(), "{task_args:?}: no hits");
    let (off2, off2_stderr) = search(query, task_args, 2, &[SWITCH_OFF]);
    assert!(off2 == expected, "{task_args:?}: =0 at 2 threads differs");
    assert_eq!(
        off2_stderr, expected_stderr,
        "{task_args:?}: =0 at 2 threads"
    );
    for (threads, home) in [
        (2, None),
        (4, None),
        (4, Some(("LOSAT_X_PAIRPARHOME", "0"))),
    ] {
        let reach = Reach::new("bnlists");
        let mut vars = vec![reach.var()];
        vars.extend(home);
        let (report, stderr) = search(query, task_args, threads, &vars);
        let at = format!("{task_args:?} threads {threads} {home:?}");
        assert!(report == expected, "{at}: default differs");
        assert_eq!(stderr, expected_stderr, "{at}");
        assert_eq!(
            reach.sides(SWITCH),
            (true, false),
            "{at}: sides of {SWITCH}"
        );
        assert!(
            reach.sides("LOSAT_X_PAIRPARFOLD").0,
            "{at}: no partitioned stage"
        );
        assert!(reach.sides(stage).0, "{at}: no stage of {stage}");
    }
}

// The two-stage table's stage (`x_pair_seed.rs`), word size 11.
#[test]
fn blastn_two_stage_table() {
    check(
        &fasta("LC738874.fasta"),
        &["-task", "blastn"],
        "LOSAT_X_PAIRPAR",
    );
}

// The two-stage table's stage, word size 28.
#[test]
fn megablast_two_stage_table() {
    check(
        &fasta("LC738874.fasta"),
        &["-task", "megablast"],
        "LOSAT_X_PAIRPAR",
    );
}

// The direct table's stage (`x_pair_seed_na.rs`), word size 7.
#[test]
fn blastn_short_direct_table() {
    let dir = scratch("losat-bnlists-short");
    // 700 24-mers of LC738868 at evenly spaced offsets, every third one reverse-complemented
    // (16,800 letters: a query block above the 8,000 letters of the diagonal hash, so the stage is
    // partitioned).
    check(
        &short_queries(&dir),
        &["-task", "blastn-short"],
        "LOSAT_X_PAIRPARNA",
    );
}
