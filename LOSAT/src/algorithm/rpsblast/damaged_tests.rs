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

/// A score of the `.rps` file that the 32-bit scores of the extensions cannot hold is refused when the
/// volume is opened: with a row of the lowest scores NCBI BLAST+ 2.17.0 and LOSAT wrapped around and
/// reported 8.272e+06 bits, and a checked build of LOSAT panicked in the gapped extension.
#[test]
fn a_profile_score_outside_the_extensions_range_is_refused() {
    let from = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let dir = TempDir::unique("damaged-rps-score");
    copy_fixtures(&dir, &from, &["deltatest"]);
    let search = SmallSearch::new(&dir, "deltatest", false);
    let intact = std::fs::read(dir.join("deltatest.rps")).unwrap();
    let profiles = u32::from_le_bytes(intact[4..8].try_into().unwrap()) as usize;
    // The scores of the row 60 (28 letters), after the header and the profiles' offsets.
    let row = 8 + 4 * (profiles + 1) + 60 * 28 * 4;
    let error = |score: i32| {
        let mut bytes = intact.clone();
        for cell in bytes[row..row + 28 * 4].chunks_exact_mut(4) {
            cell.copy_from_slice(&score.to_le_bytes());
        }
        std::fs::write(dir.join("deltatest.rps"), bytes).unwrap();
        search.report().map_err(|error| error.to_string())
    };
    assert!(error(-1).is_ok());
    assert!(error(i32::MIN / 16).is_ok());
    for (score, text) in [
        (i32::MIN / 16 - 1, "with a score of -134217729 (below"),
        (i32::MIN, "with a score of -2147483648 (below"),
        (i32::MAX / 2, "whose profile 0 can score 1073921537 (above"),
    ] {
        let error = error(score).unwrap_err();
        assert!(error.contains(text), "{error}");
    }
}
