//! The test of the database search path (`seqdb/tests.rs`) whose table's relative directories
//! are read from the working directory, `LOSAT/` (the shared layer's tests of the search path
//! build their directory tree in a temporary directory). The tables' reader and the check of one
//! row, shared with those tests, are in `LOSAT/tests/search_path_support/mod.rs`.
//!
//! No NCBI counterpart: test plumbing.

use std::path::{Path, PathBuf};

#[path = "../../../tests/search_path_support/mod.rs"]
mod search_path_support;
use search_path_support::{check_search_path_row, row_search_path, search_path_table};

/// The fixture tree of the database reader's tests, `LOSAT/tests/seqdb`, named from this crate's
/// manifest directory (`search_path_support` reads its tables there).
fn fixture_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb")
}

/// `expected/search_path/relative.tsv`: relative directories in `BLASTDB` and
/// in the registry value, run from the crate root, where Cargo runs the tests
/// of the crate. The fixtures of `tests/seqdb/db` are read in place.
#[cfg(unix)]
#[test]
fn relative_directories_are_used_as_they_are_written() {
    let cwd = std::env::current_dir().unwrap();
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    if cwd.canonicalize().ok() != crate_root.canonicalize().ok() {
        eprintln!("skipped: the tests do not run in the crate root");
        return;
    }
    let cwd_str = cwd.to_str().unwrap().to_string();
    let place = |value: &str| value.replace("{P}", &cwd_str);
    let rows = search_path_table("relative.tsv", true);
    for row in &rows {
        assert_eq!(row.len(), 11, "{row:?}");
        let (id, blastdb, registry, name) = (&row[0], &row[1], &row[2], &row[3]);
        let search = row_search_path(&cwd, blastdb, registry);
        check_search_path_row(id, name, &search, &row[4..10], "", &place);
    }
    assert!(rows.len() >= 15, "{} cases", rows.len());
}
