//! The rows of a table frozen from NCBI BLAST+ 2.17.0: `tests/<program>/cases.tsv` of
//! `masker_fixtures.rs` (dustmasker, segmasker, windowmasker, convert2blastmask, blast_formatter)
//! and `tests/dustmasker/reader/cases.tsv` of the mask FASTA reader's unit test
//! (`seqmasks_io::fasta_reader::tests`, through `#[path]`). A table is its `cases.tsv`, then each
//! file `cases.d/<name>.tsv` in the byte order of `<name>`, all of one row form: a name, a tab,
//! then what the reader reads (lines that start with `#` and empty lines are not rows).
//!
//! A pull request that adds rows writes them into a file of its own, `cases.d/<item>.tsv` (one file
//! name: a branch name has its `/` written `-`), so that two pull requests that add rows change
//! different files. Rows added at the end of `cases.tsv` made every other open pull request that
//! added rows there conflict when one of them merged (2026-12-23, line RG-KB: 6 of the line's 9
//! branches, each a new dev merge and CI run). Each row has a name of its own, the name of its NCBI
//! output `ncbi/<name>.*`: a name that an earlier row of the table has, in `cases.tsv` or in a file
//! of `cases.d/`, fails the test and names both rows. Before 2026-12-23 a name given again replaced
//! the earlier row, and dustmasker's table had run one of its rows (`-window " 5"`) never: the next
//! row had its name, and the probe kept that row's output under it.
//!
//! No NCBI counterpart: test plumbing.

use std::collections::HashMap;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

/// The files of the table in `dir` and their text: `dir/cases.tsv`, then each
/// `dir/cases.d/<name>.tsv` in the byte order of the file names. Anything else in `cases.d/`
/// (another extension, a directory) fails the test, so that no file of rows is left unread.
fn tables(dir: &Path) -> Vec<(PathBuf, String)> {
    let mut files = vec![dir.join("cases.tsv")];
    let fragments = dir.join("cases.d");
    match std::fs::read_dir(&fragments) {
        Ok(entries) => {
            let mut names: Vec<OsString> =
                entries.map(|entry| entry.unwrap().file_name()).collect();
            names.sort();
            for name in names {
                let path = fragments.join(&name);
                assert!(
                    path.is_file() && Path::new(&name).extension().is_some_and(|ext| ext == "tsv"),
                    "{}: cases.d holds only files <name>.tsv of rows",
                    path.display()
                );
                files.push(path);
            }
        }
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => panic!("{}: {error}", fragments.display()),
    }
    files
        .into_iter()
        .map(|file| {
            let text = std::fs::read_to_string(&file)
                .unwrap_or_else(|error| panic!("{}: {error}", file.display()));
            (file, text)
        })
        .collect()
}

/// The rows of the table in `dir` (`tables`), in order, each as its name and the rest of its line
/// after the tab. A row without a tab, or with the name of an earlier row, fails the test with
/// the place of the row (`<file>:<line>`) and, for a name given again, that of the earlier row.
pub fn rows(dir: &Path) -> Vec<(String, String)> {
    let mut rows = Vec::new();
    let mut places: HashMap<String, String> = HashMap::new();
    for (file, text) in tables(dir) {
        for (at, line) in text.lines().enumerate() {
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let place = format!("{}:{}", file.display(), at + 1);
            let Some((name, rest)) = line.split_once('\t') else {
                panic!("{place}: a row is <name><TAB><arguments>");
            };
            if let Some(earlier) = places.insert(name.to_string(), place.clone()) {
                panic!("{place}: the row {name} has the name of the row at {earlier}; give each row a name of its own");
            }
            rows.push((name.to_string(), rest.to_string()));
        }
    }
    rows
}
