//! `losat blastdbcmd -taxids` with a taxonomy file that SQLite finds damaged while it runs NCBI's
//! descendants query (line RL4, item tax-sqlite-loop-payload-over-file, 2026-12-22):
//! `tests/seqdb/taxsqlite/index_text.sqlite3`, whose index has an entry with a parent of 2,000 text
//! bytes and an overflow chain cut after its first page, as `taxonomy4blast.sqlite3` beside the
//! database `tfe_n` of `tests/db_search/taxfilter`. The query reads that key whole and SQLite's
//! step fails with `[11] database disk image is malformed`; NCBI BLAST+ 2.17.0's blastdbcmd posts
//! the statement's finalize error, then ends with the step's exception, exit status 255 and no
//! output (`seqdb::tax_sqlite::QueryReadFailure`; probe idxtext_dbcmd of the item, its standard
//! error frozen as `tests/seqdb/taxsqlite/index_text.blastdbcmd.err`). NCBI is not run here.

use std::fs;
use std::path::Path;
use std::process::Command;

mod temp_support;
use temp_support::{empty_home, unique_dir};

/// NCBI's standard error of `blastdbcmd -db tfe_n -taxids 7742 -outfmt %a` on that file.
const NCBI_STDERR: &str = include_str!("seqdb/taxsqlite/index_text.blastdbcmd.err");

#[test]
fn a_taxonomy_index_key_cut_short_ends_blastdbcmd_as_ncbi_ends() {
    let dir = unique_dir("losat-dbcmd-taxdamaged");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let source = tests.join("db_search/taxfilter");
    for ext in "ndb nhr nin nog nos not nsq ntf nto".split(' ') {
        let name = format!("tfe_n.{ext}");
        fs::copy(source.join(&name), dir.join(&name)).unwrap();
    }
    fs::copy(
        tests.join("seqdb/taxsqlite/index_text.sqlite3"),
        dir.join("taxonomy4blast.sqlite3"),
    )
    .unwrap();
    let home = dir.join("home");
    fs::create_dir(&home).unwrap();
    // No NCBI, BLAST or LOSAT variable but `BLASTDB`, which names the run's directory as it did
    // for NCBI, and a home without files.
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    empty_home(&mut command, &home);
    let output = command
        .current_dir(&dir)
        .env("BLASTDB", &*dir)
        .args("blastdbcmd -db tfe_n -taxids 7742 -outfmt %a".split(' '))
        .output()
        .unwrap();
    // NCBI's lines in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        losat::wording::losat_text(NCBI_STDERR)
    );
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(output.status.code(), Some(255));
}
