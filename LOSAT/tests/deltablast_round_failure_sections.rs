//! `losat deltablast -show_domain_hits` with rounds, where a query's round 1 fails after its
//! domain section: NCBI BLAST+ formats a query's domain section before the query's round 1 is
//! prefetched, so a failure of that prefetch (exit status 2) comes after the section, and after the
//! held JSON report that the section's arrival makes. LOSAT writes the same bytes before it fails
//! with the same exit status: the frozen NCBI runs of the rows `db.ps15b5.dsf.*` of
//! `tests/db_search_manifest/deltablast.ps15b5.tsv` (against `multidb/ldl`, a version 5 database
//! without its accession table, and `multidb/ldp`), in LOSAT's words
//! (`losat::wording::losat_output_bytes`).

use std::path::Path;
use std::process::Command;

/// The exit status of NCBI's runs of the rows, which end at the failed prefetch.
const FAILED: Option<i32> = Some(2);

/// The run of `losat deltablast -show_domain_hits` with `args` on the rows' queries, databases and
/// domain database, from `root` with the prefetch on: its standard output and exit status.
fn deltablast(root: &Path, args: &[&str]) -> (Vec<u8>, Option<i32>) {
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .env_remove("PRE_FETCH_SEQS_LIMIT")
        .args([
            "deltablast",
            "-db",
            "tests/db_search/multidb/ldl tests/db_search/multidb/ldp",
            "-query",
            "tests/db_search/multidb/mix2_q.faa",
            "-rpsdb",
            "tests/db_search/delta/deltatest",
            "-show_domain_hits",
        ])
        .args(args)
        .output()
        .expect("runs losat");
    (output.stdout, output.status.code())
}

/// NCBI's frozen standard output of the row `row` (`tests/fixtures/db_search`), in LOSAT's words.
fn frozen(root: &Path, row: &str) -> Vec<u8> {
    let ncbi = std::fs::read(root.join(format!("tests/fixtures/db_search/{row}.out")))
        .expect("a frozen NCBI run");
    losat::wording::losat_output_bytes(&ncbi).into_owned()
}

/// Checks the run of `args` against the row `row`: the same bytes on standard output and the same
/// exit status.
fn assert_row(root: &Path, row: &str, args: &[&str]) {
    let expected = frozen(root, row);
    assert!(!expected.is_empty(), "{row}: NCBI writes before it fails");
    let (stdout, status) = deltablast(root, args);
    assert_eq!(
        String::from_utf8_lossy(&stdout),
        String::from_utf8_lossy(&expected),
        "{row}: standard output"
    );
    assert_eq!(status, FAILED, "{row}: exit status");
}

#[test]
fn the_domain_section_comes_before_the_failed_round() {
    // mix2_u's round 1 prefetch fails: NCBI has written its domain section (no hit) before.
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    assert_row(
        root,
        "db.ps15b5.dsf.it2.7s",
        &["-num_iterations", "2", "-outfmt", "7 qseqid slen evalue"],
    );
}

#[test]
fn the_next_query_s_domain_section_and_the_held_report_come_before_its_failed_round() {
    // With -evalue 1e-50 mix2_u's rounds are written; P69905.2's round 1 prefetch fails after its
    // domain section, whose arrival makes mix2_u's held JSON report first (outfmt 16).
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    for (row, outfmt) in [
        ("db.ps15b5.dsf.e50.it2.7s", "7 qseqid sseqid slen evalue"),
        ("db.ps15b5.dsf.e50.it2.16", "16"),
    ] {
        assert_row(
            root,
            row,
            &[
                "-evalue",
                "1e-50",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
            ],
        );
    }
}
