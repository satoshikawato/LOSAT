//! `losat deltablast -show_domain_hits` with rounds, where a query's round 1 fails after its
//! domain section: NCBI BLAST+ formats a query's domain section before the query's round 1 is
//! prefetched, so a failure of that prefetch comes after the section, and after the held JSON
//! report that the section's arrival makes: the reader's error (exit status 2), or NCBI's own read
//! of `PRE_FETCH_SEQS_LIMIT` there (exit status 255), which the sections do not make. LOSAT writes
//! the same bytes before it fails with the same exit status: the frozen NCBI runs of the rows
//! `db.ps15b5.dsf.*` (against `multidb/ldl`, a version 5 database without its accession table, and
//! `multidb/ldp`) and `db.ps15b5.pfx.*` of `tests/db_search_manifest/deltablast.ps15b5.tsv`, in
//! LOSAT's words (`losat::wording::losat_output_bytes`).

use std::path::Path;
use std::process::Command;

/// The databases and queries of the rows `db.ps15b5.dsf.*` and `db.ps15b5.pfx.it0.*`: the queries
/// of `multidb/mix2_q.faa` (mix2_u, then P69905.2) against `multidb/ldl` and `multidb/ldp`.
const MIX2: (&str, &str) = (
    "tests/db_search/multidb/ldl tests/db_search/multidb/ldp",
    "tests/db_search/multidb/mix2_q.faa",
);

/// The database and query of the rows `db.ps15b5.pfx.it2.*`: qserp against `delta/dbs`.
const SERPIN: (&str, &str) = (
    "tests/db_search/delta/dbs",
    "tests/db_search/delta/q_serpin.faa",
);

/// The exit status of NCBI's runs of the rows `db.ps15b5.dsf.*`, which end at the reader's error of
/// the failed prefetch.
const READER_ERROR: Option<i32> = Some(2);

/// The exit status of NCBI's runs of the rows `db.ps15b5.pfx.*`, which end at NCBI's exception of
/// `PRE_FETCH_SEQS_LIMIT=abc` at round 1's prefetch.
const EXCEPTION: Option<i32> = Some(255);

/// A run of `losat deltablast -show_domain_hits` from `root` against the domain database of the
/// rows: its databases and query file `(db, query)`, its `PRE_FETCH_SEQS_LIMIT` (`None`: unset,
/// the prefetch on) and its other arguments `args`.
struct Run<'a> {
    inputs: (&'a str, &'a str),
    prefetch_limit: Option<&'a str>,
    args: &'a [&'a str],
}

/// The run `run` from `root`: its standard output and exit status.
fn deltablast(root: &Path, run: &Run<'_>) -> (Vec<u8>, Option<i32>) {
    let (db, query) = run.inputs;
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command
        .current_dir(root)
        .env_remove("BLASTDB")
        .env_remove("PRE_FETCH_SEQS_LIMIT");
    if let Some(limit) = run.prefetch_limit {
        command.env("PRE_FETCH_SEQS_LIMIT", limit);
    }
    let output = command
        .args([
            "deltablast",
            "-db",
            db,
            "-query",
            query,
            "-rpsdb",
            "tests/db_search/delta/deltatest",
            "-show_domain_hits",
        ])
        .args(run.args)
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

/// Checks the run `run` against the row `row`: the same bytes on standard output and NCBI's exit
/// status `status`.
fn assert_row(root: &Path, row: &str, run: &Run<'_>, status: Option<i32>) {
    let expected = frozen(root, row);
    assert!(!expected.is_empty(), "{row}: NCBI writes before it fails");
    let (stdout, code) = deltablast(root, run);
    assert_eq!(
        String::from_utf8_lossy(&stdout),
        String::from_utf8_lossy(&expected),
        "{row}: standard output"
    );
    assert_eq!(code, status, "{row}: exit status");
}

#[test]
fn the_domain_section_comes_before_the_failed_round() {
    // mix2_u's round 1 prefetch fails: NCBI has written its domain section (no hit) before.
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let run = Run {
        inputs: MIX2,
        prefetch_limit: None,
        args: &["-num_iterations", "2", "-outfmt", "7 qseqid slen evalue"],
    };
    assert_row(root, "db.ps15b5.dsf.it2.7s", &run, READER_ERROR);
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
        let run = Run {
            inputs: MIX2,
            prefetch_limit: None,
            args: &[
                "-evalue",
                "1e-50",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
            ],
        };
        assert_row(root, row, &run, READER_ERROR);
    }
}

#[test]
fn the_domain_sections_come_before_ncbi_s_read_of_the_prefetch_limit() {
    // NCBI reads PRE_FETCH_SEQS_LIMIT first at round 1's prefetch, after the batch's domain
    // sections: qserp's with two rounds (outfmt 7 and 0), both queries' of mix2_q.faa's one batch
    // with -num_iterations 0.
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    for (row, inputs, iterations, outfmt) in [
        ("db.ps15b5.pfx.it2.7s", SERPIN, "2", "7 qseqid slen evalue"),
        ("db.ps15b5.pfx.it2.0", SERPIN, "2", "0"),
        ("db.ps15b5.pfx.it0.7s", MIX2, "0", "7 qseqid slen evalue"),
    ] {
        let run = Run {
            inputs,
            prefetch_limit: Some("abc"),
            args: &["-num_iterations", iterations, "-outfmt", outfmt],
        };
        assert_row(root, row, &run, EXCEPTION);
    }
}
