//! The diagonal-hash fold of the strips paths split by bucket over the search pool
//! (`LOSAT_X_PAIRPARFOLD`, `src/algorithm/blastn/blast_engine/x_pair_seed_part.rs`) on whole
//! searches.
//!
//! The switch is off in these searches unless they set it (it is in the strict set since
//! 2026-10-17; `PREVIOUS_DEFAULT` below turns it off). It chooses between two LOSAT code paths
//! with the same result: the word hits of the strips paths
//! (PAIRPAR, which has no variable, for megablast and blastn; `LOSAT_X_PAIRPARDISC` for
//! dc-megablast) folded into the diagonal hash by the owner thread in scan order, or by every
//! thread of the pool, each into the buckets of its partition, with the hits and the table's
//! cell numbers put back in the reference order. So the property under test is that the report
//! does not depend on it: with the switch at 2, 4 and 8 threads (also with `LOSAT_X_DIAGLV`),
//! and (dc-megablast) with the stage's `[TIMING]` line showing every chunk folded in one partition
//! per thread, the searches give the bytes of the search without it at one thread. That those
//! bytes equal NCBI's is the business of the BLASTN fixtures.
//!
//! The query (LC738874, 287 kb) makes a query block longer than 8000 letters, so the searches
//! use the diagonal hash, and the one subject (LC738868) is searched by the owner of the pool,
//! which the strips paths need.

use crate::support::{fasta, losat, LosatCommand, PREVIOUS_DEFAULT};

const SWITCH: (&str, &str) = ("LOSAT_X_PAIRPARFOLD", "1");
/// LOSAT_X_PAIRPARHOME (strict set, on unless `0`): the partitions' home participants; `0` the
/// way of sharing the folds before it.
const HOME_OFF: (&str, &str) = ("LOSAT_X_PAIRPARHOME", "0");
const PAIRPARDISC: (&str, &str) = ("LOSAT_X_PAIRPARDISC", "1");
const DIAGLV: (&str, &str) = ("LOSAT_X_DIAGLV", "1");

/// One search of LC738874 (query) against LC738868 (subject), `-outfmt 6` on standard output,
/// with the given variables. `LOSAT_X_MBLUTONCE` joined the default set on 2026-10-18
/// (perf/bn-memory-rules): it is `0`, as before, with `PREVIOUS_DEFAULT`. Returns the report and
/// the standard error.
fn blastn(task: &str, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, String) {
    let previous = [PREVIOUS_DEFAULT, &[("LOSAT_X_MBLUTONCE", "0")]].concat();
    let run = losat()
        .arg("blastn")
        .query(fasta("LC738874.fasta"))
        .subject(fasta("LC738868.fasta"))
        .args(["-task", task, "-outfmt", "6"])
        .threads(threads)
        .vars(&previous)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// The `chunks=`, `merges=` and `partitions=` fields of a strips stage's `[TIMING]` line (the
/// line of `stderr` that starts with `prefix`).
fn stage_fields(stderr: &str, prefix: &str, at: &str) -> (u64, u64, u64) {
    let line = stderr
        .lines()
        .find(|line| line.starts_with(prefix))
        .unwrap_or_else(|| panic!("{at}: no {prefix} line:\n{stderr}"));
    let number = |name: &str| -> u64 {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(name))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("{at}: no {name} in: {line}"))
    };
    (number("chunks="), number("merges="), number("partitions="))
}

/// For one task: the search without the switch at one thread, then at 2, 4 and 8 threads
/// without the switch, with it, with it and `LOSAT_X_DIAGLV`, with it and `LOSAT_X_PAIRPARHOME=0`,
/// and, if there is one, with it and `LOSAT_TIMING`, whose `[TIMING]` line of the strips stage
/// (`stage`, the line's prefix) says that it folded chunks in partitions, one per thread: the same
/// bytes every time, nothing on standard error without `LOSAT_TIMING`. `extra` goes to every run
/// but the first.
fn check(task: &str, extra: &[(&str, &str)], stage: Option<&str>) {
    let (expected, expected_stderr) = blastn(task, 1, &[]);
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    for threads in [2u32, 4, 8] {
        let at = format!("{task} {extra:?} threads {threads}");
        let (report, stderr) = blastn(task, threads, extra);
        assert!(
            report == expected,
            "{at}: the report differs without the switch"
        );
        assert_eq!(stderr, "", "{at}");
        for more in [
            &[SWITCH][..],
            &[SWITCH, DIAGLV][..],
            &[SWITCH, HOME_OFF][..],
        ] {
            let mut on = extra.to_vec();
            on.extend_from_slice(more);
            let (report, stderr) = blastn(task, threads, &on);
            assert!(report == expected, "{at}: the report differs with {more:?}");
            assert_eq!(stderr, "", "{at} {more:?}");
        }
        let Some(prefix) = stage else {
            continue;
        };
        let mut on = extra.to_vec();
        on.extend_from_slice(&[SWITCH, ("LOSAT_TIMING", "1")]);
        let (report, stderr) = blastn(task, threads, &on);
        assert!(
            report == expected,
            "{at}: the report differs with LOSAT_TIMING"
        );
        let (chunks, merges, partitions) = stage_fields(&stderr, prefix, &at);
        assert!(chunks > 0, "{at}: no chunk taken:\n{stderr}");
        assert_eq!(
            merges, chunks,
            "{at}: chunks not folded in partitions:\n{stderr}"
        );
        assert_eq!(partitions, u64::from(threads), "{at}");
    }
}

#[test]
fn megablast_gives_the_same_report_with_the_partitioned_fold() {
    check("megablast", &[], None);
}

#[test]
fn blastn_gives_the_same_report_with_the_partitioned_fold() {
    check("blastn", &[], None);
}

#[test]
fn dc_megablast_gives_the_same_report_with_the_partitioned_fold() {
    check(
        "dc-megablast",
        &[PAIRPARDISC],
        Some("[TIMING] x_pairpardisc_seed:"),
    );
}

// Without `LOSAT_X_PAIRPARDISC` dc-megablast has no strips path, so the switch changes nothing.
#[test]
fn dc_megablast_without_its_strips_path_is_not_taken() {
    let (expected, _) = blastn("dc-megablast", 1, &[]);
    let (report, stderr) = blastn("dc-megablast", 4, &[SWITCH]);
    assert!(report == expected, "the report differs");
    assert_eq!(stderr, "");
}

// LOSAT_TIMING: the strips paths' `[TIMING] x_pairpar_seed` / `x_pairpardisc_seed` lines end
// with the partitioned fold's fields (`partitions= merges= batched= merge= helpers_left=`, and `runs=
// away= units=` of LOSAT_X_PAIRPARHOME, on by default, not with `LOSAT_X_PAIRPARHOME=0`) only
// with the switch; without it they end with `owner_wait=`, as before the switch existed. (Names
// and counts only; no duration is compared.)
#[test]
fn timing_lines_have_the_fold_fields_only_with_the_switch() {
    let timing = ("LOSAT_TIMING", "1");
    for (task, extra, prefix) in [
        ("megablast", &[][..], "[TIMING] x_pairpar_seed:"),
        (
            "dc-megablast",
            &[PAIRPARDISC][..],
            "[TIMING] x_pairpardisc_seed:",
        ),
    ] {
        for (on, home) in [(false, true), (true, false), (true, true)] {
            let mut switches = extra.to_vec();
            switches.push(timing);
            if on {
                switches.push(SWITCH);
            }
            if !home {
                switches.push(HOME_OFF);
            }
            let at = format!("{task} switch {on} home {home}");
            let (_, stderr) = blastn(task, 4, &switches);
            let line = stderr
                .lines()
                .find(|line| line.starts_with(prefix))
                .unwrap_or_else(|| panic!("{at}: no {prefix} line:\n{stderr}"));
            let names: Vec<&str> = line
                .split_whitespace()
                .skip(2)
                .map(|word| word.split('=').next().unwrap_or(word))
                .collect();
            let mut expected = vec![
                "chunks",
                "strips",
                "seeds",
                "skipped",
                "fold",
                "owner_scan",
                "owner_wait",
            ];
            if on {
                expected.extend(["partitions", "merges", "batched", "merge", "helpers_left"]);
                if home {
                    expected.extend(["runs", "away", "units"]);
                }
            }
            assert_eq!(names, expected, "{at}: {line}");
            if on {
                let number = |name: &str| -> u64 {
                    line.split_whitespace()
                        .find_map(|word| word.strip_prefix(name))
                        .and_then(|value| value.parse().ok())
                        .unwrap_or_else(|| panic!("{at}: {name} in: {line}"))
                };
                assert_eq!(number("partitions="), 4, "{at}: {line}");
                assert!(number("chunks=") > 0, "{at}: {line}");
                assert_eq!(number("merges="), number("chunks="), "{at}: {line}");
                assert_eq!(number("batched="), 0, "one query batch, {at}: {line}");
                if home {
                    // every partition of every stage folds one run or more, and no more strips
                    // than the stages have are folded away from home
                    assert!(number("runs=") >= 4 * number("merges="), "{at}: {line}");
                    assert!(number("units=") >= number("away="), "{at}: {line}");
                }
            }
        }
    }
}
