//! dc-megablast's CSR table builds with `LOSAT_X_DCQSAHEAD` (`src/algorithm/blastn/x_dc_csr.rs`
//! module comment, `src/algorithm/blastn/x_disc_lookup_par.rs` `csr_on_pool_steps`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It changes when the place pass of a CSR build on the pool brings in the lines of `qs`, not
//! what it writes where, so the property under test is that the report does not depend on it,
//! that the default's builds on the pool took its path and the serial builds did not
//! (`[TIMING] disc_lookup_csr: ... qs_ahead=`, which counts them). MG1655 (4.6 Mb, one table of
//! about 9.2 million words, above the CSR's size rule) against AP027131, built by the serial
//! build at one thread and on the pool at four. That those bytes equal NCBI's is the business of
//! the fixture suites.

use crate::support::{fasta, losat, LosatCommand, Run};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_DCQSAHEAD", "0");
const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");

/// One dc-megablast search (`-outfmt 6` on standard output) with the given variables.
fn search(threads: u32, vars: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastn")
        .args(["-task", "dc-megablast"])
        .query(fasta("MG1655.fna"))
        .subject(fasta("AP027131.fasta"))
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(vars)
        .ok()
}

// At one thread (the serial build) and four (the build on the pool), with LOSAT_TIMING: the
// default and `=0` give the same report and the same standard error but for the `[TIMING]` lines;
// every CSR build of the default on the pool took the switch's path, and no other build did.
#[test]
fn dc_megablast_csr_builds_with_qs_ahead() {
    let untimed = |stderr: &str| -> Vec<String> {
        stderr
            .lines()
            .filter(|line| !line.starts_with("[TIMING]"))
            .map(str::to_owned)
            .collect()
    };
    for threads in [1, 4] {
        let expected = search(threads, &[SWITCH_OFF, TIMING]);
        assert!(!expected.stdout.is_empty(), "threads {threads}: no hits");
        let run = search(threads, &[TIMING]);
        assert!(
            run.stdout == expected.stdout,
            "threads {threads}: default differs"
        );
        assert_eq!(
            untimed(&run.stderr),
            untimed(&expected.stderr),
            "threads {threads}"
        );
        let csr = "[TIMING] disc_lookup_csr: ";
        let builds = run.number(csr, "builds");
        assert!(
            builds > 0,
            "threads {threads}: no CSR build:\n{}",
            run.stderr
        );
        let parallel = if threads > 1 { builds } else { 0 };
        assert_eq!(run.number(csr, "parallel"), parallel, "threads {threads}");
        assert_eq!(run.number(csr, "qs_ahead"), parallel, "threads {threads}");
        assert_eq!(expected.number(csr, "builds"), builds, "threads {threads}");
        assert_eq!(expected.number(csr, "qs_ahead"), 0, "threads {threads}");
    }
}
