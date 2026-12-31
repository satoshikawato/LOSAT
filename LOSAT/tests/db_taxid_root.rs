//! `-taxids 1` with `-db` (DI-8, DECISIONS 10). Taxid 1 is its own parent in
//! `taxonomy4blast.sqlite3`, so NCBI BLAST+ 2.17.0's expansion of it does not end; LOSAT skips
//! the taxids it has visited and keeps every descendant of the root. NCBI's result for the
//! nearest input that ends is the expansion of the root's children: in
//! `tests/db_search/taxfilter/root/taxonomy4blast.sqlite3` the only child is 131567, and the
//! sequences of 7227 and 8237 (rows left out of that file) are not descendants. The expected
//! bytes are NCBI's `-taxids 131567` of the manifest rows `db.tf.bp.root.6` and
//! `db.tf.tbn.root.6` (`tests/db_search/README.md`, "Taxid filtering"). NCBI is not run here.

use std::fs;
use std::path::{Path, PathBuf};

use crate::support::{fixture, losat, LosatCommand, Run};

fn engine_dir() -> PathBuf {
    fs::canonicalize(Path::new(env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// One `losat PROGRAM -db DB -query QUERY words... -outfmt 6 -num_threads 1` in LOSAT/, with
/// `BLASTDB=tests/db_search/taxfilter/root`, no registry file (`NCBI_CONFIG_PATH` names that
/// directory, which has none) and no other NCBI, BLAST or LOSAT variable.
fn search(program: &str, db: &str, query: &str, words: &[&str]) -> Run {
    let root = "tests/db_search/taxfilter/root";
    losat()
        .current_dir(engine_dir())
        .env("BLASTDB", root)
        .env("NCBI_CONFIG_PATH", engine_dir().join(root))
        .arg(program)
        .args(["-db", db, "-query", query])
        .args(words)
        .args(["-outfmt", "6"])
        .threads(1)
        .run()
}

fn frozen(row: &str) -> Vec<u8> {
    fs::read(fixture(&format!("db_search/{row}.out"))).unwrap()
}

#[test]
fn taxid_1_keeps_what_ncbi_keeps_for_the_roots_children() {
    let t = "tests/db_search/taxfilter";
    for (program, db, row) in [
        ("blastp", format!("{t}/tfp"), "db.tf.bp.root.6"),
        ("tblastn", format!("{t}/tfn"), "db.tf.tbn.root.6"),
    ] {
        let query = format!("{t}/q.faa");
        let run = search(program, &db, &query, &["-taxids", "1"]);
        assert_eq!(
            (run.code, run.stderr.as_str()),
            (Some(0), ""),
            "{program} -taxids 1"
        );
        assert!(
            run.stdout == frozen(row),
            "{program} -taxids 1 differs from {row}"
        );
        // The left-out taxids' sequences are gone: the whole database writes other bytes.
        let whole = search(program, &db, &query, &[]);
        assert_eq!(whole.code, Some(0), "{program} without a taxid list");
        assert!(
            whole.stdout != run.stdout,
            "{program}: -taxids 1 kept the whole database"
        );
    }
}
