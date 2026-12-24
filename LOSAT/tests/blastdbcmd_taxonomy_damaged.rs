//! `losat blastdbcmd -taxids` with a taxonomy file that SQLite finds damaged while it runs NCBI's
//! descendants query (line RL4, item tax-sqlite-loop-payload-over-file, 2026-12-22):
//! `tests/seqdb/taxsqlite/index_text.sqlite3`, whose index has an entry with a parent of 2,000 text
//! bytes and an overflow chain cut after its first page, as `taxonomy4blast.sqlite3` beside the
//! database `tfe_n` of `tests/db_search/taxfilter`. The query reads that key whole and SQLite's
//! step fails with `[11] database disk image is malformed`; NCBI BLAST+ 2.17.0's blastdbcmd posts
//! the statement's finalize error, then ends with the step's exception, exit status 255 and no
//! output (`seqdb::tax_sqlite::QueryReadFailure`; probe idxtext_dbcmd of the item, its standard
//! error frozen as `tests/seqdb/taxsqlite/index_text.blastdbcmd.err`). NCBI is not run here.
//!
//! The files `root_real`, `root_nan` and `root_text_space.sqlite3` there are the taxfilter file
//! with a root page in `sqlite_master` stored as a real or a text (line RL4, item
//! tax-sqlite-rootpage-text, 2026-12-23), of which SQLite 3.26.0's schema load takes the integer
//! that the column's text starts with. The files `root_one_*.sqlite3` are the taxfilter file with
//! a `sqlite_master` row on root page 1, the page of `sqlite_master` itself (line RL4, item
//! tax-sqlite-table-root-one, 2026-12-23): the row of the table `TaxidInfo`, an extra table with
//! and without `IF NOT EXISTS`, and a row named `TaxidInfo` with a NULL `sql` beside the row that
//! makes the table.

use std::fs;
use std::path::Path;
use std::process::{Command, Output};

mod temp_support;
use temp_support::{empty_home, unique_dir};

/// NCBI's standard error of `blastdbcmd -db tfe_n -taxids 7742 -outfmt %a` on that file.
const NCBI_STDERR: &str = include_str!("seqdb/taxsqlite/index_text.blastdbcmd.err");

/// `losat blastdbcmd -db tfe_n` with `args`, `taxonomy` (a file of `tests/seqdb/taxsqlite`) being
/// the `taxonomy4blast.sqlite3` beside the database.
fn blastdbcmd_with(taxonomy: &str, args: &[&str]) -> Output {
    let dir = unique_dir("losat-dbcmd-taxdamaged");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let source = tests.join("db_search/taxfilter");
    for ext in "ndb nhr nin nog nos not nsq ntf nto".split(' ') {
        let name = format!("tfe_n.{ext}");
        fs::copy(source.join(&name), dir.join(&name)).unwrap();
    }
    fs::copy(
        tests.join("seqdb/taxsqlite").join(taxonomy),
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
    command
        .current_dir(&dir)
        .env("BLASTDB", &*dir)
        .args(["blastdbcmd", "-db", "tfe_n"])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn a_taxonomy_index_key_cut_short_ends_blastdbcmd_as_ncbi_ends() {
    let output = blastdbcmd_with("index_text.sqlite3", &["-taxids", "7742", "-outfmt", "%a"]);
    // NCBI's lines in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        losat::wording::losat_text(NCBI_STDERR)
    );
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(output.status.code(), Some(255));
}

/// `root_real.sqlite3`: the root page of the index (3) stored as the real 3.999999999999995e127,
/// of whose text SQLite takes 3 (the digits come from x87 `long double`; an exact rounding gives
/// 4, a page past the file). NCBI reads the file as the intact one (probe rx87: the standard output
/// frozen as `root_real.blastdbcmd.out`, no standard error, exit status 0). Before this LOSAT
/// refused it in its own words.
#[test]
fn a_root_page_stored_as_a_real_is_read_as_ncbi_reads_it() {
    let output = blastdbcmd_with(
        "root_real.sqlite3",
        &["-taxids", "7742", "-outfmt", "%a %T"],
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        include_str!("seqdb/taxsqlite/root_real.blastdbcmd.out")
    );
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(output.status.code(), Some(0));
}

/// `root_nan.sqlite3`: the root page of the index stored as a real that is not a number, which
/// SQLite reads as NULL, so the schema load fails: NCBI warns that the taxonomy files are missing
/// and finds no taxid (probe rnan: the standard error frozen as `root_nan.blastdbcmd.err`, exit
/// status 1).
#[test]
fn a_root_page_stored_as_a_real_that_is_not_a_number_fails_the_schema_load() {
    let output = blastdbcmd_with("root_nan.sqlite3", &["-taxids", "7742", "-outfmt", "%a %T"]);
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        losat::wording::losat_text(include_str!("seqdb/taxsqlite/root_nan.blastdbcmd.err"))
    );
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(output.status.code(), Some(1));
}

/// `root_text_space.sqlite3`: the root page of the index stored as the text " 3", of which SQLite
/// takes 0 (no integer at its start), and that of the table as the text "9". SQLite then takes the
/// index for the table's rowid and seeks the taxid in the table from page 9, past the file's three
/// pages: `[11] database disk image is malformed` (probe sp3_t9, `-taxids 123456`, whose standard
/// error is that of `index_text.sqlite3` byte for byte, exit status 255). Before this LOSAT refused
/// the file in its own words.
#[test]
fn a_root_page_stored_as_a_text_without_an_integer_is_0_as_in_ncbi() {
    let output = blastdbcmd_with(
        "root_text_space.sqlite3",
        &["-taxids", "123456", "-outfmt", "%a %T"],
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        losat::wording::losat_text(NCBI_STDERR)
    );
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(output.status.code(), Some(255));
}

/// `root_one_*.sqlite3`: the taxfilter file with a `sqlite_master` row whose root page is 1 (line
/// RL4, item tax-sqlite-table-root-one, 2026-12-23). SQLite 3.26.0's schema load takes a table
/// made on page 1 for `sqlite_master` itself, which already exists, so the load fails: NCBI warns
/// that the taxonomy files are missing and finds no taxid, with the standard error of
/// `root_nan.sqlite3` byte for byte (probes itab1, the table `TaxidInfo` on page 1, and xtab1, an
/// extra `CREATE TABLE junk(x)` on page 1; exit status 1). Before this LOSAT opened both files.
#[test]
fn a_table_on_root_page_1_fails_the_schema_load() {
    for taxonomy in ["root_one_table.sqlite3", "root_one_extra_table.sqlite3"] {
        let output = blastdbcmd_with(taxonomy, &["-taxids", "7742", "-outfmt", "%a %T"]);
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            losat::wording::losat_text(include_str!("seqdb/taxsqlite/root_nan.blastdbcmd.err")),
            "{taxonomy}"
        );
        assert_eq!(String::from_utf8_lossy(&output.stdout), "", "{taxonomy}");
        assert_eq!(output.status.code(), Some(1), "{taxonomy}");
    }
}

/// `root_one_extra_if_not_exists.sqlite3`: the extra table says `IF NOT EXISTS`, so the statement
/// makes nothing and the load goes on; NCBI gives the output of the intact file (probe xtabine1:
/// the standard output of `root_real.sqlite3`, no standard error, exit status 0).
#[test]
fn a_table_on_root_page_1_that_may_exist_already_makes_nothing() {
    let output = blastdbcmd_with(
        "root_one_extra_if_not_exists.sqlite3",
        &["-taxids", "7742", "-outfmt", "%a %T"],
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        include_str!("seqdb/taxsqlite/root_real.blastdbcmd.out")
    );
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(output.status.code(), Some(0));
}

/// `root_one_null_sql.sqlite3`: the row named `TaxidInfo` has root page 1 and a NULL `sql`, which
/// makes nothing on any page, and row 1, named `tmaker`, makes the table `TaxidInfo` on page 2
/// (line RL4 review probe rvnull1, 2026-12-24): NCBI gives the output of the intact file (the
/// standard output of `root_real.sqlite3`, no standard error, exit status 0).
#[test]
fn a_row_named_taxidinfo_on_root_page_1_without_a_statement_reads_as_the_intact_file() {
    let output = blastdbcmd_with(
        "root_one_null_sql.sqlite3",
        &["-taxids", "7742", "-outfmt", "%a %T"],
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        include_str!("seqdb/taxsqlite/root_real.blastdbcmd.out")
    );
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(output.status.code(), Some(0));
}
