//! `losat deltablast`'s warning (803.10) of a UTF8String header, which NCBI BLAST+ posts once per
//! process (`ERR_POST_X_ONCE`: one flag of the ASN.1 reader's one post), whichever database's read
//! it is of: `-db`'s or the domain database's (`-rpsdb`). With one query per batch (`BATCH_SIZE=1`)
//! the two databases' reads that would post it come in different batches; the run still posts it
//! once (line WQA walk F2, arm `MsD1.q1s.B1` of l10: LOSAT posted it twice). The expected bytes are
//! NCBI BLAST+ 2.17.0's of the same command lines (`-num_threads 1`), with NCBI's class name in the
//! warning's body in LOSAT's words (`ASN.1 input: `, `src/wording.rs` CLASS_PREFIXES).

// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:307-308
// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622

use std::path::Path;
use std::process::Command;

const TOO_FEW_MATCHES: &str = "Warning: [deltablast] Examining 5 or more matches is recommended\n";
const UTF8_WARNING: &str = "Warning: (803.10) [deltablast] ASN.1 input: UTF8String data for \
                            VisibleString member Blast-def-line-set.E.title, ASN.1 specification \
                            may need an update\n";
/// `q1`'s hit in `-db`, `gb|DUP00001.1|` at OID 0 (`t5/pdo_none`'s sequence, whose title is a
/// UTF8String): the read of its header posts the warning.
const Q1_HIT: &str = "q1\tDUP00001.1\t100.000\t120\t0\t0\t1\t120\t1\t120\t5.41e-86\t233\n";
/// `qserp`'s hit, in its domain section: the domain database's profile holds its title as a
/// UTF8String too (`delta/deltatest_utf8`).
const QSERP_HIT: &str = "qserp\tCDD:29117\t80.165\t363\t72\t0\t2\t364\t2\t364\t4.81e-167\t460\n";

/// Runs `losat deltablast` with one query per batch on the queries `queries` (fixture files, in
/// that order) against `-db "t5/pdo_none t5/pds"` and `-rpsdb delta/deltatest_utf8`, with its
/// domain sections, `-outfmt 6`: (exit status, standard output, standard error).
fn run_batches_of_one(tag: &str, queries: &[&str]) -> (i32, String, String) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("deltablast_utf8_once-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let query = dir.join("queries.faa");
    let mut letters = Vec::new();
    for file in queries {
        letters.extend(std::fs::read(root.join("tests/db_search").join(file)).unwrap());
    }
    std::fs::write(&query, letters).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .env("BATCH_SIZE", "1")
        .args([
            "deltablast",
            "-db",
            "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        ])
        .args(["-rpsdb", "tests/db_search/delta/deltatest_utf8", "-query"])
        .arg(&query)
        .args([
            "-show_domain_hits",
            "-evalue",
            "1e-5",
            "-max_target_seqs",
            "1",
        ])
        .args(["-outfmt", "6"])
        .output()
        .expect("runs losat");
    let _ = std::fs::remove_dir_all(&dir);
    (
        output.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// `q1` first: batch 1's read of `-db`'s header posts the warning; batch 2's domain search and
/// domain section read the domain database's UTF8String header and post nothing more.
#[test]
fn a_domain_read_after_the_db_read_posts_no_second_utf8_warning() {
    let (rc, stdout, stderr) = run_batches_of_one("q1s", &["t5/hd_q1.faa", "delta/q_serpin.faa"]);
    assert_eq!(rc, 0, "{stderr}");
    assert_eq!(stdout, format!("{Q1_HIT}{QSERP_HIT}"));
    assert_eq!(stderr, format!("{TOO_FEW_MATCHES}{UTF8_WARNING}"));
}

/// `qserp` first: batch 1's domain search posts the warning; batch 2's read of `-db`'s header
/// posts nothing more.
#[test]
fn a_db_read_after_the_domain_read_posts_no_second_utf8_warning() {
    let (rc, stdout, stderr) = run_batches_of_one("sq1", &["delta/q_serpin.faa", "t5/hd_q1.faa"]);
    assert_eq!(rc, 0, "{stderr}");
    assert_eq!(stdout, format!("{QSERP_HIT}{Q1_HIT}"));
    assert_eq!(stderr, format!("{TOO_FEW_MATCHES}{UTF8_WARNING}"));
}
