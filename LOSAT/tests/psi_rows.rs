//! `LOSAT_X_PSIROWS` (on by default): the purge and the sequence weights of a PSSM made from an
//! alignment (`core/psi/x_purge_planes.rs`, `core/psi/x_weight_terms.rs`), against
//! `LOSAT_X_PSIROWS=0`'s walk over every position of every pair of rows and its sums made again at
//! every position. Every program that makes a PSSM of an alignment runs by default and with `=0`:
//! psiblast over its rounds and with `-in_msa` (also in the structure group's mode of
//! `-ignore_msa_master`), and deltablast's second round; stdout, stderr, the exit code and the
//! PSSM files are equal. With the `xstats` feature (`cargo test --all-features`) the
//! `[X_STATS] PSIROWS pssms=N` line of `LOSAT_X_STATS` shows that the default took the new path and
//! `=0` did not. The stages are compared bit for bit in the unit tests beside them.

use std::process::Stdio;

use crate::support::temp::empty_home;
use crate::support::{counts, crate_dir, losat, scratch, LosatCommand, Run};

/// `losat <program> <args>` from `LOSAT/`, which also writes its PSSM files: the run and the files.
fn run(program: &str, args: &[&str], loops: bool, stats: bool) -> (Run, [Vec<u8>; 2]) {
    let home = scratch("psirows-home");
    let files = ["pssm.asn", "pssm.txt"].map(|name| home.path().join(name));
    let mut command = losat();
    command
        .current_dir(crate_dir())
        .arg(program)
        .args(args)
        .args(["-num_threads", "1", "-save_pssm_after_last_round"])
        .arg("-out_pssm")
        .arg(&files[0])
        .arg("-out_ascii_pssm")
        .arg(&files[1]);
    empty_home(&mut command, home.path());
    if loops {
        command.env("LOSAT_X_PSIROWS", "0");
    }
    if stats {
        command.env("LOSAT_X_STATS", "1");
    }
    let run = command.stdin(Stdio::null()).run();
    (
        run,
        files.map(|file| std::fs::read(file).unwrap_or_default()),
    )
}

fn assert_same(program: &str, args: &[&str]) {
    let (rows, rows_files) = run(program, args, false, false);
    let (loops, loops_files) = run(program, args, true, false);
    assert_eq!(rows.code, Some(0), "{program} {args:?}: {rows:?}");
    assert!(
        !rows.stdout.is_empty() && rows_files.iter().all(|file| !file.is_empty()),
        "{program} {args:?}: no report or no PSSM"
    );
    assert_eq!(
        (rows.code, &rows.stdout, &rows.stderr, &rows_files),
        (loops.code, &loops.stdout, &loops.stderr, &loops_files),
        "{program} {args:?}"
    );
    let made = |run: &Run| counts(&run.stderr, "[X_STATS] PSIROWS ", ["pssms"]);
    assert_eq!(made(&run(program, args, true, true).0), None, "{args:?}");
    if cfg!(feature = "xstats") {
        let [pssms] = made(&run(program, args, false, true).0)
            .unwrap_or_else(|| panic!("{program} {args:?}: no [X_STATS] PSIROWS line"));
        assert!(pssms >= 1, "{program} {args:?}");
    }
}

#[test]
fn psiblast_rounds_are_the_same_with_the_loops() {
    assert_same(
        "psiblast",
        &[
            "-db",
            "tests/db_search/delta/dbs",
            "-query",
            "tests/db_search/delta/q_serpin.faa",
            "-num_iterations",
            "3",
        ],
    );
}

#[test]
fn psiblast_in_msa_is_the_same_with_the_loops() {
    for msa in [
        "ps6_b_db_0.aln",
        "ps6_e_near94.aln",
        "ps6_e_same13_lower.aln",
        "ps6_r_lower_q_part.aln",
    ] {
        let msa = format!("tests/fixtures/msa/{msa}");
        for mode in [&[][..], &["-ignore_msa_master"]] {
            let args = [&["-db", "tests/db_search/paja", "-in_msa", &msa], mode].concat();
            assert_same("psiblast", &args);
        }
    }
}

#[test]
fn deltablast_rounds_are_the_same_with_the_loops() {
    assert_same(
        "deltablast",
        &[
            "-db",
            "tests/db_search/delta/dbs",
            "-rpsdb",
            "tests/db_search/delta/deltatest",
            "-query",
            "tests/db_search/delta/q_serpin.faa",
            "-num_iterations",
            "2",
        ],
    );
}
