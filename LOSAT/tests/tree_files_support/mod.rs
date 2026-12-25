//! The files of a tree with one of some extensions (`files`), which the unit tests of `wording`
//! (`wording_tests.rs`: the archive messages of the fixtures) and the source scans
//! (`source_scans_tests.rs`: the sources of LOSAT Web and of the Python package) both use, read by
//! both through `#[path]`: one copy, outside the source directory of either crate once the shared
//! layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use std::path::{Path, PathBuf};

/// The files of `dir` with one of `extensions`, below it (`node_modules` and build outputs
/// left out).
pub(super) fn files(dir: &Path, extensions: &[&str], out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if path.is_dir() {
            if !matches!(
                name.as_str(),
                "node_modules" | "dist" | "target" | "__pycache__"
            ) {
                files(&path, extensions, out);
            }
        } else if path
            .extension()
            .is_some_and(|ext| extensions.iter().any(|e| ext == *e))
        {
            out.push(path);
        }
    }
}
