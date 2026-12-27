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
//!
//! The files `idx_<case>.sqlite3` are the taxfilter file with the `sql`, the root page or the
//! rows of `sqlite_master` changed around the index (line RL4, item
//! tax-sqlite-index-other-definitions, 2026-12-24; the cases are its probes of that name, made by
//! Python's `sqlite3` module from the rows of the taxfilter file): an index text other than NCBI's,
//! an index row without a statement, a later row named after the index that sets its root page,
//! a second index of NCBI's form, and the name in a table's statement against the row's name.
//! `blastdbcmd -taxids` runs on each, and `blastn -taxids` on one file of each kind of outcome.
//! The cases `wr_*` and `w_*` (2026-12-25 and 26, probe p5 of the item) hold a table `TaxidInfo`
//! made `WITHOUT ROWID`, some with a key of a collation SQLite does not have, or a virtual table.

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
    let mut words = vec!["blastdbcmd", "-db", "tfe_n"];
    words.extend_from_slice(args);
    losat_with(taxonomy, &words)
}

/// `losat` with `words` in a directory that holds the database `tfe_n` and, as its
/// `taxonomy4blast.sqlite3`, the file `taxonomy` of `tests/seqdb/taxsqlite`.
fn losat_with(taxonomy: &str, words: &[&str]) -> Output {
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
        .args(words)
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

/// What NCBI BLAST+ 2.17.0's `blastdbcmd -db tfe_n -taxids 7742 -outfmt '%a %T'` gives on a file
/// `idx_<case>.sqlite3` (probes of line RL4 item tax-sqlite-index-other-definitions, 2026-12-24;
/// each output is byte for byte that of the probe): standard output, standard error, exit status.
#[derive(Clone, Copy, Debug)]
enum Ncbi {
    /// The output of the intact file, sequences 0, 1 and 3: the query read the table `TaxidInfo`
    /// through an index of NCBI's form or SQLite's automatic index on the table.
    Intact,
    /// Sequences 1 and 3: the query read an index that holds the entries of the table `T2`, a copy
    /// of `TaxidInfo` without the row of taxid 7955 (frozen as `idx_p_ncbi_t2.blastdbcmd.out`).
    T2,
    /// The schema load fails: the warning that the taxonomy files are missing, no taxid found,
    /// exit status 1 (the standard error of `root_nan.sqlite3`).
    Warns,
    /// The query's step fails with `[11] database disk image is malformed`: the finalize post,
    /// exit status 255 (the standard error of `index_text.sqlite3`).
    Malformed,
    /// The query's prepare fails with `[1] no such table: TaxidInfo`, exit status 255 (frozen as
    /// `idx_tine1_idxempty.blastdbcmd.err`).
    NoTable,
    /// The query's prepare fails with this other SQLite error, exit status 255 (the standard error of
    /// `NoTable` but for the error, as the probe's).
    Prepare(&'static str),
    /// Sequences 0 to 3: the query also gives taxid 7227 (sequence 2) as a child of 7742 (frozen as
    /// `idx_d_int_tp.blastdbcmd.out`).
    All,
    /// The query gives no child of 7742: no taxid found, without the warning, exit status 1
    /// (frozen as `idx_d_null_tp.blastdbcmd.err`).
    NoChild,
}

/// The cases and what LOSAT gives, which is NCBI's (`Ncbi`) but where a record says otherwise.
const INDEX_CASES: &[(&str, Ncbi)] = &[
    // the index's text other than NCBI's (on the columns `parent` and `taxid`), its rows those of the
    // table: SQLite plans the query on the table
    ("i_comment", Ncbi::Intact),
    ("i_expr", Ncbi::Intact),
    ("i_other_table", Ncbi::Intact),
    ("i_parent", Ncbi::Intact),
    ("i_parent_desc", Ncbi::Intact),
    ("i_partial", Ncbi::Intact),
    ("i_semicolon", Ncbi::Intact),
    ("i_taxid_parent", Ncbi::Intact),
    ("i_unique", Ncbi::Intact),
    // an index on `T2` whose text after its list of columns holds NCBI's form (in a string of its
    // WHERE, in a comment, after a `;`), which SQLite does not read as the columns: the table plan
    // (review 1 of #2346, probes rv_strlit_t2, rv_cmt_t2, rv_semi_t2)
    ("i_strlit_t2", Ncbi::Intact),
    ("i_cmt_t2", Ncbi::Intact),
    ("i_semi_t2", Ncbi::Intact),
    // the table `TaxidInfo` of the columns `parent` (`INTEGER`) and then `taxid` (the rowid,
    // `INTEGER PRIMARY KEY`) with an index on `parent`: the table plan reads `parent` and `taxid`
    // where the table's statement puts them (review 1 of #2346, probe rv_swapcols)
    ("i_swapcols", Ncbi::Intact),
    // an index of NCBI's form that the query does not use, the table plan: the collation of its
    // first column (its own last `COLLATE`, else the column's, whose name SQLite's schema load
    // takes whatever it is) is not the query's `BINARY`, at any root page; or at a root page above
    // 0 its second column's is one SQLite does not have, which fails the prepare, retried without
    // the index (SQLite 3.26.0: src/where.c:271-286 and :344-356, src/build.c:4530-4562 and
    // src/where.c:2955; probe set p3 of line RL4, 2026-12-25)
    ("c_coll_nocase", Ncbi::Intact),
    ("c_coll_nocase_root0", Ncbi::Intact),
    ("c_coll_foo_root0", Ncbi::Intact),
    ("i_coll_nocase_root0", Ncbi::Intact),
    ("i_coll_foo1", Ncbi::Intact),
    // the index's row with a NULL or empty `sql` (or one that a NUL byte starts), which makes no
    // index, on a b-tree of `TaxidInfo` or of `T2`, or with the root page 'x': the table plan
    ("n_sql_empty", Ncbi::Intact),
    ("n_sql_null", Ncbi::Intact),
    ("n_sql_null_badroot", Ncbi::Intact),
    ("n_sql_null_t2", Ncbi::Intact),
    ("n_sql_nul_t2", Ncbi::Intact),
    // no index row at all
    ("n_noidx", Ncbi::Warns),
    // a later row named after the index (in any letter case) with a NULL or empty `sql` sets the
    // index's root page by the integer its text starts with (that of the index `i2` on `T2`, the
    // last row of two winning), fails the load where the text gives no 32-bit integer, and reads
    // the table's b-tree with an index cursor where it names the table's root page; before the
    // index's row it sets nothing
    ("r_base2", Ncbi::Intact),
    ("r_before", Ncbi::Intact),
    ("r_null", Ncbi::T2),
    ("r_empty", Ncbi::T2),
    ("r_case", Ncbi::T2),
    ("r_root_trail", Ncbi::T2),
    ("r_twice", Ncbi::T2),
    ("r_badroot", Ncbi::Warns),
    ("r_root_over", Ncbi::Warns),
    ("r_table", Ncbi::Malformed),
    // root page 0: NCBI never ends; LOSAT stops, `PD-LOSAT-NCBI-DEFECTS exception #2321` (Owner
    // 2026-12-24 09:4x JST 「すべて推奨通り」: Q-TAXROOT0=A)
    ("r_zero", Ncbi::Malformed),
    // the same for the index on the column `parent` alone at root page 0, which SQLite also takes
    // for the table's rowid (probe rv_parent_root0: NCBI never ends)
    ("r_parent_zero", Ncbi::Malformed),
    // the same for an index whose first column is `parent` in parentheses or under a last
    // `COLLATE` of `BINARY` (its name in any case and quotes, over the column's `NOCASE`), whatever
    // the collation of its second column, at root page 0 (SQLite 3.26.0: parse.y:968,
    // src/build.c:3350-3367, src/where.c:2970-2981; probe set p3 of line RL4, 2026-12-25)
    ("i_coll_binary_root0", Ncbi::Malformed),
    ("i_coll_binq_root0", Ncbi::Malformed),
    ("c_nocase_i_binary_root0", Ncbi::Malformed),
    ("i_coll_twice_root0", Ncbi::Malformed),
    ("i_coll_nocase1_root0", Ncbi::Malformed),
    ("i_paren_root0", Ncbi::Malformed),
    // the same for an index whose first column is `parent` inside `likely(`, `unlikely(` or
    // `likelihood(` with a constant at most 1.0 (its name in any case and quotes, `DISTINCT` before
    // the argument, nested, a `COLLATE` inside), or whose second column is `taxid` so, at root
    // page 0 (SQLite 3.26.0: src/expr.c:108-118, src/build.c:3350-3361; probe set p4 of line RL4,
    // 2026-12-25)
    ("i_likely_root0", Ncbi::Malformed),
    ("i_unlikely_root0", Ncbi::Malformed),
    ("i_likelihood_root0", Ncbi::Malformed),
    ("i_likelihood_e_root0", Ncbi::Malformed),
    ("i_likely_taxid_root0", Ncbi::Malformed),
    ("i_likely_nest_root0", Ncbi::Malformed),
    ("i_likely_qname_root0", Ncbi::Malformed),
    ("i_likely_distinct_root0", Ncbi::Malformed),
    ("i_likely_cin_root0", Ncbi::Malformed),
    // a `COLLATE NOCASE` after the `)` that closes `likely(` around `parent` is the index's
    // collation, not the query's: the table plan (probe set p4)
    ("i_likely_cout_root0", Ncbi::Intact),
    // NCBI's schema load fails on `likelihood(` with an integer as its constant, on `parent` named
    // with its table's name before a `.` and on `rowid` in an index's term; LOSAT does not read the
    // expressions of an index's terms and plans by its other columns (the table; for `parent, rowid`
    // at root page 0 the stop of `r_zero`),
    // `PD-LOSAT-NCBI-DEFECTS exception #2321` (Owner 2026-12-24 「すべて推奨通り」: Q-TAXSQL-PARSE=C;
    // probe set p4)
    ("i_likelihood_int_root0", Ncbi::Intact),
    ("i_dot_root0", Ncbi::Intact),
    ("i_rowid_root0", Ncbi::Malformed),
    // the table's constraint `PRIMARY KEY` whose term is `taxid` inside two `(`s, or the text
    // `'taxid'` inside one `(` under a `COLLATE`, makes `taxid` the rowid (SQLite 3.26.0:
    // src/build.c:1379-1393; probe set p4)
    ("t_pk_paren", Ncbi::Intact),
    ("t_pk_paren_str", Ncbi::Intact),
    // a row whose name is NULL, with a NULL `sql`, fails the load
    ("x_nullname", Ncbi::Warns),
    // a non-empty text that does not begin with `CREATE` and a space fails the load: the index's,
    // with a tab after `CREATE`, or that of an added row, `hello` (probes of 2026-12-25)
    ("i_tab", Ncbi::Warns),
    ("x_text", Ncbi::Warns),
    // a view named `TaxidInfo` after the table: "table TaxidInfo already exists" fails the load
    // (probe rv_view_dup); a TEMP table `TaxidInfo`, which the query finds before the file's table,
    // in the temporary schema, which is empty: the query's step fails (probe rv_temp_shadow)
    ("x_view_dup", Ncbi::Warns),
    ("x_temp_shadow", Ncbi::Malformed),
    // two indexes of NCBI's form, holding the entries of `T2` or of the table: the one loaded
    // last is read (SQLite puts a new index first, and the planner keeps the first of equal costs)
    ("p_extra_before", Ncbi::Intact),
    ("p_extra_after", Ncbi::T2),
    ("p_ncbi_t2", Ncbi::T2),
    // an index on the column `parent` alone that holds the entries of `T2`: NCBI reads that index (T2),
    // LOSAT the table plan; `PD-LOSAT-NCBI-DEFECTS #2346` (Owner 2026-12-24 14:34 JST
    // 「Q-TAXIDX-PLAN=A」)
    ("p_parent_t2", Ncbi::Intact),
    // the name in the statement makes the table, not the row's name: `TaxidInfo` made by the row
    // `tmaker` and a row `TaxidInfo` on page 1 that says `IF NOT EXISTS` (with the index's row, or
    // with an index row of an empty `sql`); with `IF NOT EXISTS` on page 1 and no other table, the
    // index's statement fails the load, and with an empty `sql` of the index the prepare fails
    ("rvine1", Ncbi::Intact),
    ("rvine1_idxempty", Ncbi::Intact),
    ("tine1", Ncbi::Warns),
    ("tine1_idxempty", Ncbi::NoTable),
    // with NCBI's index, a table `TaxidInfo` made by `CREATE TABLE ... AS SELECT` (whose stored
    // statement is a list of columns, `taxid INT` not the rowid), of 2000 columns (SQLite's limit),
    // or `WITHOUT ROWID` (probes of fix round 1 of #2346, 2026-12-25: as_select_idx, c_col2000,
    // wr_ncbi)
    ("as_select_idx", Ncbi::Intact),
    ("c_col2000", Ncbi::Intact),
    ("wr_ncbi", Ncbi::Intact),
    // `taxid TEXT PRIMARY KEY` (its taxids texts) with NCBI's index: SQLite seeks the children of a
    // text by its number under the `INTEGER` column `parent`, and NCBI reads the text's integer
    // (probe t_text of fix round 1 of #2346, 2026-12-25)
    ("t_text", Ncbi::Intact),
    // a stored statement `CREATE TABLE TaxidInfo AS SELECT ...` or one of 2001 columns fails the
    // load (probes as_select_text, c_col2001)
    ("as_select_text", Ncbi::Warns),
    ("c_col2001", Ncbi::Warns),
    // no index row, as `n_noidx`, under tables of other forms: `taxid` and `parent` past the fifth
    // column (also with a broken overflow chain in the column past the 62nd or the 69th), made AS
    // SELECT, `WITHOUT ROWID`, a `taxid` of texts or a NULL `taxid`, and the rows written before an
    // `ALTER TABLE ... ADD COLUMN parent ... DEFAULT` of each form: the load fails before any read
    // of the table (probes of fix round 1 of #2346)
    ("as_select", Ncbi::Warns),
    ("c_col7", Ncbi::Warns),
    ("c_col7r", Ncbi::Warns),
    ("c_col70", Ncbi::Warns),
    ("c_col70_ovf62", Ncbi::Warns),
    ("c_col70_ovf69", Ncbi::Warns),
    ("d_half", Ncbi::Warns),
    ("d_hex", Ncbi::Warns),
    ("d_int", Ncbi::Warns),
    ("d_null", Ncbi::Warns),
    ("d_paren", Ncbi::Warns),
    ("d_real", Ncbi::Warns),
    ("d_str", Ncbi::Warns),
    ("d_textcol", Ncbi::Warns),
    ("t_nullchild", Ncbi::Warns),
    ("t_text_noidx", Ncbi::Warns),
    ("wr_noidx", Ncbi::Warns),
    // the same tables with an index of NCBI's name on `taxid` alone (`<case>_tp`), which the load
    // takes and the join does not use: SQLite's automatic index on the table (probe p2 of fix round 1
    // of #2346, 2026-12-25); a broken overflow chain past the 62nd or the 69th column fails the step
    ("as_select_tp", Ncbi::Intact),
    ("c_col7_tp", Ncbi::Intact),
    ("c_col7r_tp", Ncbi::Intact),
    ("c_col70_tp", Ncbi::Intact),
    ("c_col70_ovf62_tp", Ncbi::Malformed),
    ("c_col70_ovf69_tp", Ncbi::Malformed),
    // rows 7227, 7955 and 9606 written before `ALTER TABLE ... ADD COLUMN parent ...`, which read
    // its default: 7742 (also as hex, real, text or in parentheses) makes all three children of
    // 7742 (with 7227's own parent written back, d_half, only 7955 and 9606); no default (NULL)
    // gives 7955 and 9606 no parent; a `TEXT` column `parent` holds texts, which the query's integer
    // does not equal
    ("d_half_tp", Ncbi::Intact),
    ("d_hex_tp", Ncbi::All),
    ("d_int_tp", Ncbi::All),
    ("d_null_tp", Ncbi::NoChild),
    ("d_paren_tp", Ncbi::All),
    ("d_real_tp", Ncbi::All),
    ("d_str_tp", Ncbi::All),
    ("d_textcol_tp", Ncbi::NoChild),
    // taxids of other types: a row of a NULL taxid under 7742; texts (9605 in e-notation, whose
    // integer is 9); untyped, 9606 as a real and one more row of the real 7227.5 under 7742; texts
    // and the text `7227abc` under 7742; untyped and the blob of the text `7227` under 7742; texts
    // in a `TEXT` column `parent` too
    ("t_nullchild_tp", Ncbi::Intact),
    ("t_text_tp", Ncbi::Intact),
    ("t_texte_tp", Ncbi::Intact),
    ("t_real_tp", Ncbi::All),
    ("t_textnum_tp", Ncbi::All),
    ("t_blob_tp", Ncbi::All),
    ("t_textpar_tp", Ncbi::NoChild),
    // `WITHOUT ROWID` with the index on `taxid` alone, or with NCBI's index at root page 0 or -1
    ("wr_tp", Ncbi::Intact),
    ("wr_root0", Ncbi::NoChild),
    ("wr_rootm1", Ncbi::NoChild),
    // `WITHOUT ROWID` with another primary key, whose columns come first in the records, and the
    // index on `taxid` alone (`tidx`) or NCBI's index at root page 0 (`root0`); `txn` and `txnpt`
    // hold the parent as a text in a column that then is of the type `INTEGER`, which equals a
    // number where the query reads the table whole, not where it seeks the key by the parent
    // (probe set p5 of line RL4, 2026-12-26)
    ("w_pt_tidx", Ncbi::Intact),
    ("w_x_tidx", Ncbi::Intact),
    ("w_swap_tidx", Ncbi::Intact),
    ("w_text_tidx", Ncbi::Intact),
    ("w_collpt_tidx", Ncbi::Intact),
    ("w_ponly_root0", Ncbi::NoChild),
    ("w_txn_tidx", Ncbi::Intact),
    ("w_txnpt_tidx", Ncbi::NoChild),
    // the same with a primary key of a collation SQLite does not have, `foo`: the query reads
    // NCBI's index alone; without one it has no plan (`foop_tidx`), or its plan opens the table,
    // whose key's collation fails the prepare. In `foo2_tidx` the index on `taxid` holds `taxid`
    // twice, as the SQLite that wrote the file made it, where NCBI's SQLite reads `parent`: every
    // taxid is its own child and NCBI never ends, so LOSAT stops as on `r_zero` (probe set p5)
    ("w_foop_ncbi", Ncbi::Intact),
    ("w_foop_tidx", Ncbi::Prepare("[1] no query solution")),
    (
        "w_foop_root0",
        Ncbi::Prepare("[257] no such collation sequence: foo"),
    ),
    (
        "w_foo2_root0",
        Ncbi::Prepare("[257] no such collation sequence: foo"),
    ),
    ("w_foo2_tidx", Ncbi::Malformed),
    // the index is read where `taxid` is no rowid too: the taxfilter file with one byte of the
    // statement changed (`INTEGDR PRIMARY KEY`), whose rows hold NULL for the `taxid` that the index
    // holds, and a `taxid REAL` (probe set of T44 of line RL4, 2026-12-27)
    ("b_integdr", Ncbi::Intact),
    ("t_realcol", Ncbi::Intact),
    // children sought by a text or a real key (`taxid TEXT` or `REAL`, `parent` of no type) in an
    // index where one changed byte makes one entry another record (`t_textkey_header`: the pointer
    // to its cell, `t_realkey_header`: the serial type of its `parent`), which SQLite's comparison
    // with such a key takes for a number or a text and goes on (T44)
    ("t_textkey_header", Ncbi::Intact),
    ("t_realkey_header", Ncbi::Intact),
    // a key on `parent` alone (one child of each parent; `ASC`, `DESC`, 68 columns) is sought in
    // place of NCBI's index: a damaged page of the key that holds no parent of the query's changes
    // nothing (`page`), one that does ends it (`onway`) (T44)
    ("w_ponly_ncbi", Ncbi::T2),
    ("w_ponly_desc_ncbi", Ncbi::T2),
    ("w_ponly_wide_ncbi", Ncbi::T2),
    ("w_ponly_page", Ncbi::T2),
    ("w_ponly_desc_page", Ncbi::T2),
    ("w_ponly_onway", Ncbi::Malformed),
    // a key on `taxid` and `parent COLLATE NOCASE` or `RTRIM`: neither the key nor the index (NCBI's,
    // or on `taxid DESC, parent`) can be sought, and the index is read whole, not the table, whose
    // root page is damaged (T47)
    ("w_nocase_page", Ncbi::Intact),
    ("w_rtrim_desc_page", Ncbi::Intact),
    // a key on `taxid COLLATE NOCASE` and `parent` with a constraint `UNIQUE` on `parent` and `taxid`,
    // whose index NCBI seeks and LOSAT does not know, beside an index on `taxid` that the SQLite that
    // wrote the file gave `taxid` twice: LOSAT reads the table (review 3 of #2346, 2026-12-27)
    ("w_unique_tidx", Ncbi::Intact),
    // NCBI's index on a table whose key has 63 columns: its records have 64, with a header of 65
    // bytes (review 3)
    ("w_long_ncbi", Ncbi::Intact),
    // the payload size of the first entry of a parent passes its page: SQLite reads the columns of
    // that entry, not its whole key (`taxid INT PRIMARY KEY`; review 3)
    ("b_first_over", Ncbi::Intact),
    // a key on `parent` and `taxid`, and `parent` the rowid (one child of each parent), without
    // NCBI's index: sought by the parent, so a damaged page that holds no parent of the query's
    // changes nothing (review 3)
    ("w_pt_page", Ncbi::Intact),
    ("t_prow_page", Ncbi::T2),
    // `taxid REAL`, `parent` the rowid, and a taxid of 2^53 + 1, which the query reads as the real
    // 2^53 and seeks so (review 4 of #2346, 2026-12-27; `root0`: an index of NCBI's form at root 0)
    ("t_real_row", Ncbi::T2),
    ("t_real_root0", Ncbi::T2),
    // the same for `parent REAL` in the key's rows read whole (`WITHOUT ROWID`, key `taxid`)
    ("w_real_scan", Ncbi::T2),
    // `foo2` with 9606 under 9605 and 7776, 7955 under 7954 and 7776: a taxid met twice is no
    // cycle (T44)
    ("w_foo2_diamond", Ncbi::Intact),
    // a `DEFAULT` of 90 nested `(` loads, one of 91 overflows the parser stack of SQLite (T44)
    ("deep_par_90", Ncbi::Intact),
    ("deep_par_91", Ncbi::Warns),
    // a virtual table `TaxidInfo`, whose module NCBI's SQLite does not have (probe set p5)
    ("w_v_fts5", Ncbi::Prepare("[1] no such module: fts5")),
    ("w_v_quoted", Ncbi::Prepare("[1] no such module: No \"Mod")),
];

#[test]
fn an_index_of_another_definition_is_planned_as_ncbi_plans_it() {
    let warns = losat::wording::losat_text(include_str!("seqdb/taxsqlite/root_nan.blastdbcmd.err"));
    let malformed = losat::wording::losat_text(NCBI_STDERR);
    let no_table = losat::wording::losat_text(include_str!(
        "seqdb/taxsqlite/idx_tine1_idxempty.blastdbcmd.err"
    ));
    let intact = include_str!("seqdb/taxsqlite/root_real.blastdbcmd.out");
    let t2 = include_str!("seqdb/taxsqlite/idx_p_ncbi_t2.blastdbcmd.out");
    let all = include_str!("seqdb/taxsqlite/idx_d_int_tp.blastdbcmd.out");
    let no_child =
        losat::wording::losat_text(include_str!("seqdb/taxsqlite/idx_d_null_tp.blastdbcmd.err"));
    let mut wrong = Vec::new();
    for &(case, ncbi) in INDEX_CASES {
        let prepare = match ncbi {
            Ncbi::Prepare(error) => no_table.replace("[1] no such table: TaxidInfo", error),
            _ => String::new(),
        };
        let output = blastdbcmd_with(
            &format!("idx_{case}.sqlite3"),
            &["-taxids", "7742", "-outfmt", "%a %T"],
        );
        let (out, err, rc) = match ncbi {
            Ncbi::Intact => (intact, "", 0),
            Ncbi::T2 => (t2, "", 0),
            Ncbi::Warns => ("", &*warns, 1),
            Ncbi::Malformed => ("", &*malformed, 255),
            Ncbi::NoTable => ("", &*no_table, 255),
            Ncbi::Prepare(_) => ("", &*prepare, 255),
            Ncbi::All => (all, "", 0),
            Ncbi::NoChild => ("", &*no_child, 1),
        };
        let got = (
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr),
            output.status.code(),
        );
        if got != (out.into(), err.into(), Some(rc)) {
            wrong.push(format!("{case} ({ncbi:?}): {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// `blastdbcmd -taxids 1`, where 1 is its own parent: NCBI's query never ends on these files (T44:
/// stopped after 10 s, no output) and LOSAT gives the whole tree, sequences 0 to 3, whether it reads
/// NCBI's index (with a rowid, one damaged byte, a key of a collation SQLite does not have) or seeks
/// a key on `parent` alone, whose tree holds one child of each parent, here 1 itself.
#[test]
fn the_root_that_is_its_own_parent_ends_on_every_plan() {
    let all = include_str!("seqdb/taxsqlite/idx_d_int_tp.blastdbcmd.out");
    let no_child =
        losat::wording::losat_text(include_str!("seqdb/taxsqlite/idx_d_null_tp.blastdbcmd.err"));
    for (case, out, err, rc) in [
        ("b_integdr", all, "", 0),
        ("t_realcol", all, "", 0),
        ("w_foo2_diamond", all, "", 0),
        ("w_ponly_ncbi", "", &*no_child, 1),
    ] {
        let output = blastdbcmd_with(
            &format!("idx_{case}.sqlite3"),
            &["-taxids", "1", "-outfmt", "%a %T"],
        );
        let got = (
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr),
            output.status.code(),
        );
        assert_eq!(got, (out.into(), err.into(), Some(rc)), "{case}");
    }
}

/// `blastn -db tfe_n -query q.fna -taxids 7742 -outfmt '6 qseqid sseqid staxid'` on one file of
/// each kind: both hits (taxid 9606) with the filter (i_parent, the table plan) and without it
/// after the warning (x_nullname), and "Invalid taxidlist file" after a failed step, with its post
/// (r_table), or a failed prepare, without one (tine1_idxempty). NCBI's outputs of the probes of
/// line RL4 item tax-sqlite-index-other-definitions (2026-12-24).
#[test]
fn a_search_with_taxids_ends_as_ncbis_on_each_kind_of_index_definition() {
    let query = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/taxfilter/q.fna");
    let hits = include_str!("seqdb/taxsqlite/idx_i_parent.blastn.out");
    for (case, out, err, rc) in [
        ("i_parent", hits, "", 0),
        (
            "x_nullname",
            hits,
            include_str!("seqdb/taxsqlite/idx_x_nullname.blastn.err"),
            0,
        ),
        (
            "r_table",
            "",
            include_str!("seqdb/taxsqlite/idx_r_table.blastn.err"),
            1,
        ),
        (
            "tine1_idxempty",
            "",
            include_str!("seqdb/taxsqlite/idx_tine1_idxempty.blastn.err"),
            1,
        ),
    ] {
        let output = losat_with(
            &format!("idx_{case}.sqlite3"),
            &[
                "blastn",
                "-db",
                "tfe_n",
                "-query",
                query.to_str().unwrap(),
                "-taxids",
                "7742",
                "-outfmt",
                "6 qseqid sseqid staxid",
            ],
        );
        assert_eq!(String::from_utf8_lossy(&output.stdout), out, "{case}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            losat::wording::losat_text(err),
            "{case}"
        );
        assert_eq!(output.status.code(), Some(rc), "{case}");
    }
}

/// A view `TaxidInfo` (`idx_rv_view.sqlite3`, line RL4 probe rv_view: NCBI BLAST+ 2.17.0 reads it,
/// and `blastdbcmd -taxids 7742` writes 3 sequences) is refused in LOSAT's words, by `blastdbcmd`
/// and by a search, and not called a damaged file or an invalid list; with `-no_taxid_expansion`
/// the file is not read. `PD-LOSAT-NCBI-DEFECTS #2346` (Owner 2026-12-26 00:07 JST 「推奨通り」:
/// Q-TAXVIEW=A).
#[test]
fn a_view_named_taxidinfo_is_refused_in_losats_words() {
    let refusal = |program: &str| {
        format!(
            "Error: taxonomy4blast.sqlite3: the descendants of taxid 7742 are not readable (LOSAT \
             does not read the view TaxidInfo of this file); this database is not supported by \
             LOSAT's {program}\n"
        )
    };
    let view = "idx_rv_view.sqlite3";
    let output = blastdbcmd_with(view, &["-taxids", "7742", "-outfmt", "%a %T"]);
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        refusal("BLASTDBCMD")
    );
    assert_eq!(output.status.code(), Some(1));
    let query = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/taxfilter/q.fna");
    let search = |more: &[&str]| {
        let mut words = vec!["blastn", "-db", "tfe_n", "-query", query.to_str().unwrap()];
        words.extend(["-outfmt", "6 qseqid sseqid staxid"]);
        words.extend_from_slice(more);
        losat_with(view, &words)
    };
    let output = search(&["-taxids", "7742"]);
    assert_eq!(String::from_utf8_lossy(&output.stdout), "");
    assert_eq!(String::from_utf8_lossy(&output.stderr), refusal("BLASTN"));
    assert_eq!(output.status.code(), Some(1));
    let output = search(&["-taxids", "9606", "-no_taxid_expansion"]);
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        include_str!("seqdb/taxsqlite/idx_i_parent.blastn.out")
    );
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(output.status.code(), Some(0));
}
