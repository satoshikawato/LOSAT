//! The switches that joined the default set on 2026-10-17 (perf/perfmb-default-bundle): blastp's
//! `LOSAT_X_BPREDOPAR`, `LOSAT_X_BPREDOLPT`, `LOSAT_X_BPDBCUT` and
//! `LOSAT_X_BPLKPAHEAD`, and blastn's `LOSAT_X_PAIRPARDISC`, `LOSAT_X_PAIRPARFOLD`,
//! `LOSAT_X_DIAGLV`, `LOSAT_X_QPREPPAR` and `LOSAT_X_RPTSTREAM` (and
//! `LOSAT_X_QBATCHPAR`, which was removed on 2026-10-28, and `LOSAT_X_QDUSTPAR`, folded into
//! `LOSAT_X_QPREPPAR` on 2026-11-01). Each has its own test file, whose
//! searches run with the others off (the default before). Here the searches run with the default
//! (no variable) and give the report of each switch off (`=0`) and of all of them off, with the
//! same standard error. And the default runs them: the `[TIMING] x_bpredopar:` line of BPREDOPAR,
//! with BPREDOLPT's `lpt_windows=`, comes without a variable and not with `LOSAT_X_BPREDOPAR=0`.
//! `LOSAT_X_REACH`, set in the default run of a search, shows that BPLKPAHEAD, BPDBCUT and QPREPPAR
//! take their own paths on these searches (DIAGLV has no rule of its own: not recorded).

use std::path::{Path, PathBuf};

use crate::support::{
    fasta, letters, losat, makeblastdb, scratch, write_fasta, LosatCommand, Reach,
};

/// The blastp switches of the bundle.
const BLASTP: &[&str] = &[
    "LOSAT_X_BPDBCUT",
    "LOSAT_X_BPLKPAHEAD",
    "LOSAT_X_BPREDOLPT",
    "LOSAT_X_BPREDOPAR",
];

/// The blastn switches of the bundle.
const BLASTN: &[&str] = &[
    "LOSAT_X_DIAGLV",
    "LOSAT_X_PAIRPARDISC",
    "LOSAT_X_PAIRPARFOLD",
    "LOSAT_X_QPREPPAR",
    "LOSAT_X_RPTSTREAM",
];

/// One LOSAT run with `args` and `vars`. Must exit with 0; returns the report and standard error.
fn search(args: &[&str], vars: &[(&str, &str)]) -> (Vec<u8>, String) {
    let run = losat().args(args).vars(vars).run();
    assert_eq!(run.code, Some(0), "{args:?} {vars:?}: {}", run.stderr);
    (run.stdout, run.stderr)
}

/// The search `args` (with `base` set in every run) gives one report and one standard error with
/// no variable, with each switch of `switches` at `0`, and with all of
/// them at `0`; returns the report. `first` is set in the first (default) run only, for example
/// `LOSAT_X_REACH` (which writes nothing to standard error): the `=0` arms must not get it, or
/// their rows would be ORed into the sides read afterwards.
fn one_report(
    args: &[&str],
    base: &[(&str, &str)],
    first: &[(&str, &str)],
    switches: &[&'static str],
) -> Vec<u8> {
    let with = |extra: Vec<(&'static str, &'static str)>| -> Vec<(&str, &str)> {
        base.iter().copied().chain(extra).collect()
    };
    let default_vars: Vec<(&str, &str)> = base.iter().chain(first).copied().collect();
    let (report, stderr) = search(args, &default_vars);
    assert!(!report.is_empty(), "{args:?}: the search has hits");
    let mut arms = Vec::new();
    for &name in switches {
        arms.push(with(vec![(name, "0")]));
    }
    arms.push(with(
        BLASTP
            .iter()
            .chain(BLASTN)
            .map(|&name| (name, "0"))
            .collect(),
    ));
    for vars in &arms {
        let (other, other_stderr) = search(args, vars);
        assert!(
            other == report,
            "{args:?}: the report differs with {vars:?}"
        );
        assert_eq!(
            other_stderr, stderr,
            "{args:?}: standard error with {vars:?}"
        );
    }
    report
}

/// The numbers of the first line of `stderr` that starts with `prefix` (`name=value` fields whose
/// value is a whole number).
fn counts(stderr: &str, prefix: &str) -> std::collections::HashMap<String, u64> {
    let line = stderr
        .lines()
        .find(|line| line.starts_with(prefix))
        .unwrap_or_else(|| panic!("no {prefix} line: {stderr}"));
    line.split_whitespace()
        .filter_map(|word| word.split_once('='))
        .filter_map(|(name, value)| Some((name.to_string(), value.parse().ok()?)))
        .collect()
}

/// Twelve pieces of LC738874 (1.5-3.7 kb) as queries, in a file in `dir`.
fn pieces(dir: &Path) -> PathBuf {
    let genome = letters(&fasta("LC738874.fasta"));
    let records: Vec<(String, &str)> = (0..12usize)
        .map(|i| {
            let start = i * 13_000;
            let piece = &genome[start..start + 1_500 + 200 * i];
            (format!("piece{i}"), piece)
        })
        .collect();
    write_fasta(dir.join("pieces.fna"), &records, usize::MAX)
}

/// blastp-fast with `-subject` and exact blastp with `-db`, each in blocks (two blocks of the default
/// `LOSAT_X_BPQBLOCK` for the 77,448 letters of the query proteome) at four threads.
#[test]
fn blastp_gives_one_report_with_the_switches_on_and_off() {
    let query = fasta("MeenMJNV.faa");
    let subject = fasta("MejoMJNV.faa");
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let fast = [
        "blastp",
        "-task",
        "blastp-fast",
        "-query",
        query,
        "-subject",
        subject,
        "-outfmt",
        "6",
        "-evalue",
        "1e-3",
        "-num_threads",
        "4",
    ];
    // The first (default) run of each search also writes the reach rows (S2: no extra run).
    let reach_fast = Reach::new("blastp_fast");
    one_report(&fast, &[], &[reach_fast.var()], BLASTP);
    let dir = scratch("default_bundle-blastp");
    let db = makeblastdb(&fasta("MejoMJNV.faa"), "prot", &dir.join("MejoMJNV"), &[]);
    let db = db.as_str();
    let exact = [
        "blastp",
        "-query",
        query,
        "-db",
        db,
        "-outfmt",
        "6",
        "-evalue",
        "1e-3",
        "-num_threads",
        "4",
    ];
    let reach_db = Reach::new("blastp_db");
    one_report(&exact, &[], &[reach_db.var()], BLASTP);
    // The rows come from the default runs whose reports every `=0` arm above matched, so the
    // equalities compare these paths (a later change of scope or input would otherwise make
    // them vacuous). BPQBLOCK: the blastp-fast `-subject` search took blocks. BPLKPAHEAD: the
    // look-ahead build was chosen for exact blastp's blocks.
    let sides = reach_fast.sides("LOSAT_X_BPQBLOCK");
    assert!(
        sides.0,
        "LOSAT_X_BPQBLOCK: sides {sides:?}: its path did not run"
    );
    let sides = reach_db.sides("LOSAT_X_BPLKPAHEAD");
    assert!(
        sides.0,
        "LOSAT_X_BPLKPAHEAD: sides {sides:?}: its path did not run"
    );
    // BPDBCUT: the exact `-db` search was cut into blocks of the switch's own size.
    let sides = reach_db.sides("LOSAT_X_BPDBCUT");
    assert!(
        sides.0,
        "LOSAT_X_BPDBCUT: sides {sides:?}: its path did not run"
    );
    // The default runs BPREDOPAR's path (and BPREDOLPT's windows); its switch at 0 does not.
    let timing = [("LOSAT_TIMING", "1")];
    let (_, stderr) = search(&fast, &timing);
    let lines: Vec<&str> = stderr
        .lines()
        .filter(|line| line.starts_with("[TIMING] x_bpredopar: "))
        .collect();
    assert!(
        !lines.is_empty(),
        "no x_bpredopar line by default: {stderr}"
    );
    assert!(
        lines.iter().all(|line| line.contains(" lpt_windows=")),
        "{lines:?}"
    );
    let (_, stderr) = search(&fast, &[("LOSAT_TIMING", "1"), ("LOSAT_X_BPREDOPAR", "0")]);
    assert!(!stderr.contains("[TIMING] x_bpredopar: "), "{stderr}");
}

/// dc-megablast and blastn with `-subject`, several query batches (`BATCH_SIZE=4000`), at four
/// threads.
#[test]
fn blastn_gives_one_report_with_the_switches_on_and_off() {
    let dir = scratch("default_bundle-blastn");
    let query = pieces(&dir);
    let subject = fasta("LC738868.fasta");
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let batches = [("BATCH_SIZE", "4000")];
    for task in ["dc-megablast", "blastn", "megablast"] {
        let args = [
            "blastn",
            "-task",
            task,
            "-query",
            query,
            "-subject",
            subject,
            "-outfmt",
            "6",
            "-num_threads",
            "4",
        ];
        // The default run also writes the reach rows (no extra run).
        let reach = Reach::new(task);
        one_report(&args, &batches, &[reach.var()], BLASTN);
        // The default runs the strips stages: PAIRPARDISC's for dc-megablast, PAIRPAR's
        // (megablast, blastn) otherwise, each fold split by PAIRPARFOLD (partitions), and
        // RPTSTREAM writes batch by batch; their switches at 0 do not.
        let stage = if task == "dc-megablast" {
            "[TIMING] x_pairpardisc_seed:"
        } else {
            "[TIMING] x_pairpar_seed:"
        };
        let observed = [
            ("BATCH_SIZE", "4000"),
            ("LOSAT_TIMING", "1"),
            ("LOSAT_X_STATS", "1"),
        ];
        let (_, stderr) = search(&args, &observed);
        let seeds = counts(&stderr, stage);
        assert!(
            seeds["chunks"] > 0 && seeds["partitions"] > 0,
            "{task}: {stderr}"
        );
        let streamed = counts(&stderr, "[X_STATS] RPTSTREAM");
        assert!(streamed["batches"] > 1, "{task}: {stderr}");
        assert!(
            stderr
                .lines()
                .any(|line| line.starts_with("[X_STATS] RPTSTREAM ") && line.contains(" off=none")),
            "{task}: {stderr}"
        );
        let folded_off = [
            ("BATCH_SIZE", "4000"),
            ("LOSAT_TIMING", "1"),
            ("LOSAT_X_PAIRPARFOLD", "0"),
        ];
        let (_, stderr) = search(&args, &folded_off);
        let unfolded = counts(&stderr, stage);
        assert_eq!(
            unfolded.get("partitions").copied().unwrap_or(0),
            0,
            "{task}: {stderr}"
        );
        // The rows of the default run above. DIAGLV has no rule of its own (its form runs for
        // every search), so it is not recorded. QPREPPAR: the pool ran the batch (the mark fires
        // for any batch with more than one context at 2+ threads; the query dusting is one of its
        // maps).
        assert_eq!(
            reach.sides("LOSAT_X_DIAGLV"),
            (false, false),
            "{task}: LOSAT_X_DIAGLV recorded"
        );
        let sides = reach.sides("LOSAT_X_QPREPPAR");
        assert!(
            sides.0,
            "{task} LOSAT_X_QPREPPAR: sides {sides:?}: its path did not run"
        );
    }
}
