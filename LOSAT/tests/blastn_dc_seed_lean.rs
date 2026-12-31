//! dc-megablast's seed stage with `LOSAT_X_DCSEEDLEAN` (`src/algorithm/blastn/x_disc_lookup_par.rs`
//! `csr_on_pool_steps`, `src/algorithm/blastn/blast_engine/x_pair_seed_disc.rs` `seed_stage_lists`,
//! `src/algorithm/blastn/blast_engine/x_pair_seed_part.rs` `seed_stage_part_lists`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It changes how a one-template table's CSR is built on the pool (in steps over two sets of
//! buckets) and how the partitioned stage of the strips hands each partition its seeds (the scan
//! into the partitions' lists) and merges them back (every bucket, the folds recording none), not
//! the table, the seeds or their order, so the property under test is that the report does not
//! depend on it, and that the default took the switch's path (`LOSAT_X_REACH`).
//! Against a subject file (`-subject`) at two and four threads, against `=0` at both (and at four with
//! `LOSAT_X_PAIRPARHOME=0`, where the stage cuts the strips as before but folds without recording
//! its buckets): Sakai against MG1655 (a table laid out as CSR, built on the pool, and 16,720 hits
//! in the partitioned stage), and 9,800 letters of LC738874 against LC738868 (a table of chains,
//! below the CSR's size rule, and a partitioned stage).
//! That those bytes equal NCBI's is the business of the fixture suites.

use std::path::Path;

use crate::support::nucl::lc874_9800;
use crate::support::{fasta, losat, scratch, LosatCommand, Reach};

const SWITCH: &str = "LOSAT_X_DCSEEDLEAN";
const SWITCH_OFF: (&str, &str) = ("LOSAT_X_DCSEEDLEAN", "0");

/// One dc-megablast search of `query` against `subject` (`-outfmt 6` on standard output) with
/// the given variables. Returns the report and the standard error.
fn search(query: &Path, subject: &Path, threads: u32, vars: &[(&str, &str)]) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .args(["-task", "dc-megablast"])
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(vars)
        .ok();
    (run.stdout, run.stderr)
}

/// For `query` against `subject`: the report with the switch off at two and four threads, then by
/// default at two and four threads and by default with `LOSAT_X_PAIRPARHOME=0` at four, the same
/// bytes and standard error; the default took the switch's path and never the reference's, in a
/// partitioned stage (`LOSAT_X_PAIRPARFOLD`), with the table built on the pool
/// (`LOSAT_X_DISCLUTPAR`) and laid out as CSR (`LOSAT_X_DCCSR`) where `csr`, as chains where not.
fn check(query: &Path, subject: &Path, csr: bool) {
    let (expected, expected_stderr) = search(query, subject, 4, &[SWITCH_OFF]);
    assert!(!expected.is_empty(), "{query:?}: no hits");
    let (off2, off2_stderr) = search(query, subject, 2, &[SWITCH_OFF]);
    assert!(off2 == expected, "{query:?}: =0 at 2 threads differs");
    assert_eq!(off2_stderr, expected_stderr, "{query:?}: =0 at 2 threads");
    for (threads, home) in [
        (2, None),
        (4, None),
        (4, Some(("LOSAT_X_PAIRPARHOME", "0"))),
    ] {
        let reach = Reach::new("dclean");
        let mut vars = vec![reach.var()];
        vars.extend(home);
        let (report, stderr) = search(query, subject, threads, &vars);
        let at = format!("{query:?} threads {threads} {home:?}");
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
        assert!(
            reach.sides("LOSAT_X_DISCLUTPAR").0,
            "{at}: no build on the pool"
        );
        if csr {
            assert!(reach.sides("LOSAT_X_DCCSR").0, "{at}: no CSR");
        } else {
            assert_eq!(reach.sides("LOSAT_X_DCCSR"), (false, true), "{at}: CSR");
        }
    }
}

// A table laid out as CSR and built on the pool, and a partitioned stage of 16,720 hits.
#[test]
fn dc_megablast_csr_on_the_pool() {
    check(&fasta("Sakai.fna"), &fasta("MG1655.fna"), true);
}

// A table of chains (below the CSR's size rule) and a partitioned stage.
#[test]
fn dc_megablast_chains() {
    let dir = scratch("losat-dclean-chains");
    // Letters 20,000 to 29,800 of LC738874 as one record (both strands above the 8,000 letters of
    // the diagonal hash, so the stage is partitioned).
    check(&lc874_9800(&dir), &fasta("LC738868.fasta"), false);
}
