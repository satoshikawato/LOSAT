//! The files of a table of rows frozen from NCBI BLAST+ 2.17.0: `tests/<program>/cases.tsv` of
//! `masker_fixtures.rs` (dustmasker, segmasker, windowmasker, convert2blastmask, blast_formatter)
//! and `tests/dustmasker/reader/cases.tsv` of the mask FASTA reader's unit test
//! (`seqmasks_io::fasta_reader::tests`, through `#[path]`). A table is its `cases.tsv`, then each
//! file `cases.d/<name>.tsv` in the byte order of `<name>`, all of one row form.
//!
//! A pull request that adds rows writes them into a file of its own, `cases.d/<item or
//! branch>.tsv`, so that two pull requests that add rows change different files. Rows added at
//! the end of `cases.tsv` made every other open pull request that added rows there conflict when
//! one of them merged (2026-12-23, line RG-KB: 6 of the line's 9 branches, each a new dev merge
//! and CI run). What a row means is its reader's: in `masker_fixtures.rs` a name given again
//! replaces the earlier row, in a file of `cases.d/` as in `cases.tsv`.
//!
//! No NCBI counterpart: test plumbing.

use std::ffi::OsString;
use std::path::{Path, PathBuf};

/// The files of the table in `dir` and their text: `dir/cases.tsv`, then each
/// `dir/cases.d/<name>.tsv` in the byte order of the file names. Anything else in `cases.d/`
/// (another extension, a directory) fails the test, so that no file of rows is left unread.
pub fn tables(dir: &Path) -> Vec<(PathBuf, String)> {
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
