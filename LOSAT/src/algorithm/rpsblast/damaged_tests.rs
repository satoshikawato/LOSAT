//! Damaged copies of the files of a profile database (`.aux`, `.loo`, `.rps`, `.freq`, `.wcounts`,
//! `.obsr`, `.pin`), read by `seqdb/rps/exercise_tests.rs` and searched by `exercise_tests.rs`; the
//! damage and the conditions of a case are those of `seqdb/seqid_taxid_damaged_tests.rs`.

use std::path::Path;

use super::exercise_tests::SmallSearch;
use crate::seqdb::damaged_files_tests::copy_fixtures;
use crate::seqdb::rps::exercise_tests::read_rps;
use crate::seqdb::seqid_taxid_damaged_tests::sweep_with;
use crate::utils::test_dir::TempDir;

#[test]
fn damaged_profile_database_files_never_panic() {
    let from = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let dir = TempDir::unique("damaged-rps");
    copy_fixtures(&dir, &from, &["deltatest"]);
    let search = SmallSearch::new(&dir, "deltatest", true);
    let targets = ["aux", "loo", "rps", "freq", "wcounts", "obsr", "pin"]
        .map(|extension| format!("deltatest.{extension}"));
    let targets: Vec<&str> = targets.iter().map(String::as_str).collect();
    // `read_rps`: the header, the database, the lengths, the files without and with `.freq`, the files
    // checked before, the domains' files; then the search.
    sweep_with((16, 80), "rps", &dir, &targets, 8, |dir, trace| {
        read_rps(dir, "deltatest", trace);
        search.run(trace);
    });
}
