//! dc-megablast's strips scan in blocks of words with `LOSAT_X_DCEMITHOIST`
//! (`src/algorithm/blastn/blast_engine/x_dc_emit.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It changes how the scan reads the lookup table (blocks of words instead of a call per word) and
//! how it makes a seed (no bounds test, which cannot fail, and the context left to the fold), not
//! which seeds it makes or their order, so the property under test is that the report does not depend
//! on it, and that the default scanned its strips in blocks (`[TIMING] x_dc_emit_hoist: strips=`)
//! and `=0` did not. MG1655 (4.6 Mb, one table of about 9.2 million words, above the size rule of
//! the CSR, `LOSAT_X_DCCSR`) against AP027131: at one thread (the strips stage on that thread,
//! `LOSAT_X_BNDCONE`, into one list folded whenever it is full), and at four
//! (`LOSAT_X_PAIRPARFOLD`'s partitions: the seed pieces of `LOSAT_X_SEEDPIECE`, pieces of 2 seeds
//! that stop inside a word's run, and with `LOSAT_X_SEEDPIECE=0` the partitions' lists). LC738874
//! against LC738868 (a table of about 580,000 words, below the size rule: chains), with one template
//! and with two, at one thread and at four, there also in pieces of 2 seeds.
//! This test compares the default with `=0` only and runs no NCBI BLAST+. That the `=0` bytes
//! equal NCBI's is the business of the fixture suites.

use crate::support::{fasta, losat, LosatCommand, Reach, Run};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_DCEMITHOIST", "0");

/// One dc-megablast search of `query` against `subject` (`-outfmt 6` on standard output) with the
/// options `options` and the given variables.
fn search(
    query: &str,
    subject: &str,
    options: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
) -> Run {
    losat()
        .arg("blastn")
        .args(["-task", "dc-megablast"])
        .query(fasta(query))
        .subject(fasta(subject))
        .args(["-outfmt", "6"])
        .args(options)
        .threads(threads)
        .vars(vars)
        .ok()
}

/// The `strips=` count on `[TIMING] x_dc_emit_hoist:` in the standard error of `run`.
fn hoist_strips(run: &Run) -> u64 {
    run.number("[TIMING] x_dc_emit_hoist:", "strips")
}

// The default and `=0` give the same report; the default scans the strips of a CSR in blocks
// (`strips > 0`), `=0` records `strips == 0`, and the stage that runs the scan is the
// one named: the strips stage (`LOSAT_X_PAIRPARDISC`) at one thread, its seed pieces
// (`LOSAT_X_SEEDPIECE`) at four, or the partitions' lists (`LOSAT_X_PAIRPARHOME`'s home loop with
// `LOSAT_X_SEEDPIECE=0`: no piece).
#[test]
fn dc_megablast_csr_scan_in_blocks() {
    let runs: [(u32, &[(&str, &str)], &str); 4] = [
        (1, &[], "LOSAT_X_PAIRPARDISC"),
        (4, &[], "LOSAT_X_SEEDPIECE"),
        (4, &[("LOSAT_X_SEEDPIECE", "2")], "LOSAT_X_SEEDPIECE"),
        (4, &[("LOSAT_X_SEEDPIECE", "0")], "LOSAT_X_PAIRPARHOME"),
    ];
    for (threads, vars, stage) in runs {
        let at = format!("threads {threads} {vars:?}");
        let mut off_vars = vars.to_vec();
        off_vars.extend([SWITCH_OFF, ("LOSAT_TIMING", "1")]);
        let expected = search("MG1655.fna", "AP027131.fasta", &[], threads, &off_vars);
        assert!(!expected.stdout.is_empty(), "{at}: no hits");
        assert_eq!(hoist_strips(&expected), 0, "{at}: =0 strips");
        let reach = Reach::new("dcemithoist");
        let mut on_vars = vars.to_vec();
        on_vars.extend([reach.var(), ("LOSAT_TIMING", "1")]);
        let report = search("MG1655.fna", "AP027131.fasta", &[], threads, &on_vars);
        assert!(
            report.stdout == expected.stdout,
            "{at}: default differs from =0"
        );
        assert!(hoist_strips(&report) > 0, "{at}: strips == 0");
        assert!(reach.sides("LOSAT_X_DCCSR").0, "{at}: no CSR table");
        assert!(reach.sides(stage).0, "{at}: {stage} did not run");
        let pieces = threads > 1 && !vars.contains(&("LOSAT_X_SEEDPIECE", "0"));
        assert_eq!(
            reach.sides("LOSAT_X_SEEDPIECE").0,
            pieces,
            "{at}: seed pieces"
        );
    }
}

// Below the CSR's size rule, and with two templates, the strips scan reads the chains: in blocks by
// default (`strips > 0`), not with `=0`, and the same report.
#[test]
fn dc_megablast_chains_scan_in_blocks() {
    let two_templates = [
        "-template_type",
        "coding_and_optimal",
        "-template_length",
        "18",
    ];
    let runs: [(&[&str], u32, &[(&str, &str)]); 6] = [
        (&[], 1, &[]),
        (&[], 4, &[]),
        (&[], 4, &[("LOSAT_X_SEEDPIECE", "2")]),
        (&two_templates, 1, &[]),
        (&two_templates, 4, &[]),
        (&two_templates, 4, &[("LOSAT_X_SEEDPIECE", "2")]),
    ];
    let mut reports = Vec::new();
    for (options, threads, vars) in runs {
        let at = format!("{options:?} threads {threads} {vars:?}");
        let run = |vars: &[(&str, &str)]| {
            search("LC738874.fasta", "LC738868.fasta", options, threads, vars)
        };
        let mut off_vars = vars.to_vec();
        off_vars.extend([SWITCH_OFF, ("LOSAT_TIMING", "1")]);
        let expected = run(&off_vars);
        assert!(!expected.stdout.is_empty(), "{at}: no hits");
        assert_eq!(hoist_strips(&expected), 0, "{at}: =0 strips");
        let reach = Reach::new("dcemithoist-chains");
        let mut on_vars = vars.to_vec();
        on_vars.extend([reach.var(), ("LOSAT_TIMING", "1")]);
        let report = run(&on_vars);
        assert!(
            report.stdout == expected.stdout,
            "{at}: default differs from =0"
        );
        assert!(hoist_strips(&report) > 0, "{at}: strips == 0");
        assert_eq!(
            reach.sides("LOSAT_X_DCCSR"),
            (false, true),
            "{at}: a CSR table"
        );
        assert!(
            reach.sides("LOSAT_X_PAIRPARDISC").0,
            "{at}: no strips stage"
        );
        assert_eq!(
            reach.sides("LOSAT_X_SEEDPIECE").0,
            threads > 1,
            "{at}: seed pieces"
        );
        reports.push(report.stdout);
    }
    // (the second template finds more: its chains are walked)
    assert_ne!(reports[0], reports[3], "two templates");
}
