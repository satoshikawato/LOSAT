//! Read-only reader of NCBI's `taxonomy4blast.sqlite3` for `-taxids` expansion.
//!
//! NCBI BLAST+ expands every user taxid to the taxid and all of its descendants
//! (`s_GetTaxIDList`, c++/src/algo/blast/blastinput/blast_args.cpp) with
//! `CTaxonomy4BlastSQLite::GetLeafNodeTaxids`
//! (c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp), which runs one
//! recursive SQL query per taxid on the SQLite file `taxonomy4blast.sqlite3`.
//! This module answers the same question without SQLite: it reads the file
//! format itself (<https://www.sqlite.org/fileformat2.html>), by positioned
//! reads only, and holds no page in memory between calls (it keeps the automatic index of a
//! file without a usable index, [`TaxonomySqlite::table_plan`]).
//!
//! ## What the real file holds (NCBI 2.17.0 swissprot download)
//!
//! ```text
//! CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER)
//! CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)
//! ```
//!
//! 3,469,310 rows, page size 4096, UTF-8, journal mode `delete`. An index entry is
//! the record `(parent, taxid, rowid)` (`rowid` equals `taxid`, SQLite appends it
//! even to an index that names the rowid alias). Taxid 1 (root) has parent 1,
//! see [`TaxonomySqlite::descendants`] for what that means.
//!
//! ## Which failure happens where (NCBI)
//!
//! * [`TaxonomySqlite::open`] is the constructor: `sqlite3_open_v2` (lazy, the file
//!   is not read) and `x_SanityCheck`, whose first statement reads page 1 and
//!   the schema (a non-database file fails here with `[26] file is not a
//!   database`) and scans `sqlite_master`. The caller turns every `CException`
//!   of the constructor into the warning "The -taxids command line option
//!   requires additional data files. ..." and goes on without expansion.
//! * [`TaxonomySqlite::descendants`] is `GetLeafNodeTaxids`: the query is
//!   prepared at the first call and stepped to the end; a failure there
//!   escapes the per-id `try` of `s_GetTaxIDList` as "Invalid taxidlist file ".
//!
//! The file name resolution (`SeqDB_ResolveDbPath`, "Database '...' not found")
//! belongs to the caller; the reader takes the bytes.
//!
//! ## The reads
//!
//! NCBI BLAST+ 2.17.0 links SQLite 3.26.0, which reads a record column by column and a payload
//! page by page: a column read takes the bytes of that column only, following the overflow chain
//! (file format section 1.7) as far as they reach, with no bound from the size of the file and no
//! test for a page met twice. This reader makes the same reads in the same order, with the same
//! checks:
//!
//! * the schema load reads the columns `name`, `rootpage` and `sql` of every `sqlite_master` row
//!   in rowid order (a NULL `rootpage`, as a real that is not a number reads, fails it) and takes
//!   the root page as the integer that the text of `rootpage` starts with, whether it is stored as
//!   an integer, a real, a text or a blob ([`RootColumn`]). A `sql` that starts with `create ` (any
//!   case) makes the table or the index that its statement names, by the name in the statement
//!   and not the row's `name` ([`CreateWords`], [`Schema::load_row`]): tables, views and virtual
//!   tables share the names of the main schema, a `TEMP` table or view goes into the temporary
//!   schema, and an index has its own names. The load fails on a syntax error in the words up to
//!   the name, on a two-part name, on a table, a view or a virtual table on page 1 (SQLite takes it
//!   for `sqlite_master`), on a name made twice in its schema, but where the statement says
//!   `IF NOT EXISTS`, which makes nothing then, on a table of an index's name, and on an index
//!   whose table (read token by token after the index's name, [`Tail`]) no earlier row made as a
//!   table of the main schema. Of the table `TaxidInfo` the list of columns is read
//!   ([`TableTail`]): where the columns `taxid` and `parent` are and whether one is the rowid (an
//!   `INTEGER PRIMARY KEY`, SQLite's rules). A row with a NULL or empty `sql` makes nothing: one
//!   named after an index made before sets that index's root page (`sqlite3GetInt32` of the text,
//!   which fails the load where it gives no integer); one with a NULL `name` fails the load, and so
//!   does a row with another non-empty text (one that does not start with `create `, or a number),
//!   whatever its name. NCBI's sanity check then reads `type` of every row, and `name` of the
//!   rows whose type is `index` or `table` ([`TaxonomySqlite::open`]);
//! * the query of [`TaxonomySqlite::descendants`] takes the plan of SQLite's planner ([`Plan`]):
//!   the index of NCBI's form, on the columns `parent` and `taxid` of `TaxidInfo` ([`Tail`]), the
//!   one loaded last of several whose collations the query can use ([`Coll`], [`Schema::plan`]),
//!   whether `taxid` is the rowid or not, but not where `parent` is the rowid (the row is sought,
//!   [`Plan::Row`]), where the primary key of a table made `WITHOUT ROWID` is `parent` alone (the
//!   key is sought, [`Plan::Key`]), or where `taxid` or `parent` is at the 64th place or later of a
//!   table with a rowid; without one, an automatic index on the column `parent` of `TaxidInfo`,
//!   which SQLite makes at each query from one walk of the table and this reader once, reading
//!   `parent` and `taxid` where the table's statement puts them ([`TaxonomySqlite::table_plan`],
//!   [`Layout`]); without the table `TaxidInfo`, or without its column `taxid` or `parent`, the
//!   query fails when it is prepared ("\[1\] no such table: TaxidInfo", "\[1\] no such column:
//!   T.taxid"); a table `TaxidInfo` of the temporary schema, which SQLite's lookup finds first, has
//!   no page in the file, and the query's first step fails ("\[11\] database disk image is
//!   malformed"). The query seeks the index with SQLite's binary search and steps through it entry
//!   by entry; the whole key of each entry is read (by the end test of each after the first, and
//!   for the rowid where that is the taxid), then its columns. When the root page of the index is 0
//!   or below, SQLite takes the index for the table's rowid: the query seeks the taxid among the
//!   rowids of the table `TaxidInfo` and reads the `parent` of the row it finds (also for an index
//!   of another form whose first column is `parent`);
//! * a table `TaxidInfo` made `WITHOUT ROWID` is the b-tree of its primary key, whose records hold
//!   the key's columns first ([`KeyHead`]); the query seeks it by the parent ([`Plan::Key`]), or
//!   reads it whole for each taxid ([`Plan::Scan`]). Where neither the key nor an index can be
//!   sought by the parent, or the key has a collation that SQLite does not have, so that no plan can
//!   open the table, SQLite's cost estimates say which index is read alone, or that the prepare
//!   fails ([`Schema::keyed_plan`]). A virtual table fails the prepare by its module's name ("\[1\] no
//!   such module: ..."), and a view is refused in LOSAT's words;
//! * a column past the end of a row's header reads as the column's default, as SQLite's
//!   `OP_Column` reads it: the value that `sqlite3ValueFromExpr` makes of the last `DEFAULT` of the
//!   column in the table's statement, under the column's affinity ([`column_default`]), NULL
//!   without one. So the rows written before an `ALTER TABLE ... ADD COLUMN parent ... DEFAULT n`
//!   are children of `n`;
//! * in the table plan `taxid` and `parent` are values of any kind, as SQLite compares them
//!   ([`SeekKey`]): the query seeks the children of a result by the key it makes under the
//!   affinity of the column `parent` ([`seek_key`]), where under a numeric affinity a text that is
//!   all a number is that number ('9.605e3' seeks 9605) and otherwise every value is itself (a
//!   real equal to a parent of its value, a text or a blob to one of its bytes); a NULL `taxid`
//!   seeks nothing and a NULL `parent` is no child. NCBI reads each result by
//!   `sqlite3_column_int` ([`column_int`]): the integer a text or a blob starts with ('9.605e3'
//!   gives 9), a real's integer, an integer's low 32 bits, 0 for NULL; an integer of a column
//!   `taxid` of affinity `REAL` is read as a real. In UTF-16 a text is read as a number by its
//!   units up to the first one past U+00FF ([`narrow`]);
//! * the table plan's walk writes each row's entry of the automatic index as SQLite's
//!   `OP_MakeRecord` writes it, into one output register for the walk ([`RecordRegister`]): an
//!   entry over SQLite's length limit of 1e9 bytes fails the walk, and so the query ("\[18\] string
//!   or blob too big"), unless the register that an earlier entry left holds it (glibc's usable
//!   size of its allocation: 1,000,001,520 bytes after an entry of 999,997,417 to 1e9 bytes); such
//!   an entry is written, and the query that reads it, the query of its parent, fails with the
//!   same error ([`AutoIndex`]). A row whose own payload is over the limit fails its first column
//!   read with that error;
//! * where `taxid` or `parent` is at the 64th place or later, the automatic index holds every
//!   column from the 64th on ([`Layout`]), each read as `OP_Column` reads it, but the table's
//!   `INTEGER PRIMARY KEY` among them, which is the rowid (`OP_Rowid`) and is not read from the
//!   record ([`WideCols`]);
//! * every b-tree page the reader steps onto gets the tests SQLite makes when it sets up a page:
//!   its type, its number of cells against what a page can hold, its chain of free blocks and its
//!   free space; a failed test is `[11]`, as in SQLite. A cell pointer is taken within the page
//!   size, with no test that it points into the cells, as SQLite takes it.
//!
//! Of the bytes a read walks, only those the reader uses are kept (a name of the length of a name
//! it looks for, the root page number, the decoded text of the index definition, a few bytes of
//! each index key), so a payload as long as SQLite allows (1e9 bytes, or a chain that loops) costs
//! the page reads NCBI also makes and no memory, but for a column's definition in the statement of
//! `TaxidInfo` ([`CreateWords::def`]) and a text or blob in `taxid` or `parent`
//! ([`TaxonomySqlite::full_value`], and [`SeekKey::bytes_order`] while it compares one), which are
//! held whole. In a database with auto-vacuum, a page that a
//! column read passes over is not read when the pointer map names the page after it as its
//! successor, as in SQLite.
//!
//! ## Not reproduced
//!
//! * SQLite parses the `sql` of every `sqlite_master` row that starts with `create ` when it
//!   prepares the first statement. A text that SQLite's parser or schema builder rejects past the
//!   words this reader reads (a text cut short or cut by a NUL byte after the name, words after the
//!   statement before a `;`, an index on a column that its table's statement does not make, a
//!   column made twice, a view that does not parse) fails that load: NCBI warns that `-taxids` requires additional data files
//!   and goes on without the descendants (a search with no taxid filter; `blastdbcmd` with the
//!   listed taxids alone, which ends with "Taxonomy ID(s) not found", exit status 1, where none of
//!   them has a sequence). The texts are not checked here past the first words and the name that
//!   [`CreateWords`] reads, the words of an index after its name ([`Tail`]: its table, the names of
//!   its columns with their parentheses, `COLLATE`s and the functions SQLite skips (`likely`,
//!   `unlikely`, `likelihood`) and the end of the list, not their expressions) and the list of
//!   columns of the table `TaxidInfo` ([`TableTail`]: names, declared types, `COLLATE`s and primary
//!   keys, not the expressions of its constraints). So where the file opens here LOSAT expands the taxids; where the damage
//!   reaches the words of the index `TaxidInfoCompositeIdx_parent` after its name, it expands them
//!   through the table plan. The files NCBI distributes do not show the difference. An approved difference:
//!   `PD-LOSAT-NCBI-DEFECTS #2321` (Owner 2026-12-24 09:4x JST 「すべて推奨通り」: Q-TAXSQL-PARSE=C).
//! * A `DEFAULT` of words that SQLite's parser refuses, or of an expression that SQLite's schema
//!   load refuses as not constant (a column's name, a subquery), fails SQLite's load, and NCBI
//!   warns that `-taxids` requires additional data files. This reader reads such a `DEFAULT` as far
//!   as its words go, an expression that it does not take for a value as NULL
//!   ([`column_default`]), and expands the taxids.
//! * A view `TaxidInfo`, which NCBI reads through its definition (line RL4 probe rv_view: 3
//!   sequences), is not read: the query is refused in LOSAT's words ([`VIEW_REFUSAL`]). An approved
//!   difference: `PD-LOSAT-NCBI-DEFECTS #2346` (Owner 2026-12-26 00:07 JST 「推奨通り」: Q-TAXVIEW=A).
//! * A database in WAL mode (header bytes 18/19 equal 2) is refused: the
//!   write-ahead log is a second file this reader does not see.
//! * SQLite's planner can also take an index of another form on `TaxidInfo` for the join (such as
//!   one on the column `parent` alone), where this reader takes the table plan. Where the costs
//!   decide ([`Schema::keyed_plan`]) this reader takes the index SQLite takes, but reads one that
//!   is not of NCBI's form whole and once, and the table alone where SQLite reads an index and the
//!   table (of a table made `WITHOUT ROWID` whose `taxid` or `parent` is at the 64th place or later,
//!   NCBI's index alone). Both read the same children unless the contents of that index differ from
//!   the table, which SQLite's `PRAGMA integrity_check` reports as a damaged file: line RL4 probe
//!   p_parent_t2 (an index on the column `parent` alone that holds the entries of another table)
//!   gives 2 sequences for `blastdbcmd -taxids` in NCBI and 3 in LOSAT. Of several indexes the query can seek by the
//!   parent at a root page of 0 or below, SQLite's planner compares their costs, where this reader
//!   takes the one loaded last. An approved difference: `PD-LOSAT-NCBI-DEFECTS #2346` (Owner
//!   2026-12-24 14:34 JST 「Q-TAXIDX-PLAN=A」).
//! * When the root page of the index (NCBI's, or one whose first column is `parent`), as the schema
//!   load takes it (from the index's row, or from a later row of its name with a NULL or empty
//!   `sql`), is 0 or below, the query of a taxid that
//!   is a row of `TaxidInfo` finds that taxid as its own child again and again under SQLite, so
//!   NCBI never finishes; LOSAT fails the query as a damaged file ("\[11\] database disk image is
//!   malformed"). A taxid that is not a row there has no descendants, in NCBI as here.
//!   `PD-LOSAT-NCBI-DEFECTS exception #2321` (Owner 2026-12-24 09:4x JST 「すべて推奨通り」:
//!   Q-TAXROOT0=A).
//! * SQLite's comparison of an index record with the taxid reads the bytes of its first column
//!   without a test that they lie within the record. Past the record, a record read whole into
//!   memory is followed by whatever that memory held, and a record on its page near the end of
//!   the page by memory past the page. This reader reads, past a record all on its page, the
//!   bytes of the page that follow it (also in the one seek branch where SQLite reads such a
//!   record into memory: a payload size whose varint takes 3 bytes or more), and zeros past the
//!   end of the page and past a record read through its overflow chain.
//! * A cell whose bytes that SQLite reads lie past the end of its page (the child page number of an
//!   interior cell, the header of a table cell, the rowid of a table cell, the payload size of an
//!   index cell, the number of the first overflow page) is refused in LOSAT's own words ("the
//!   taxonomy file is damaged: ... lies past the end of its page"), with no SQLite error; SQLite
//!   reads the memory that follows the page. The words reach the user from `blastdbcmd -taxids`; at
//!   the schema load a refusal gives the warning of a missing file, as every error of
//!   [`TaxonomySqlite::open`] does, and in the query of a search only "Invalid taxidlist file",
//!   with no post.
//! * A walk of a b-tree whose pages are shared by several parents (not a tree, but within the
//!   depth limit) stops after as many page visits as the file has pages plus 64; SQLite walks
//!   every path.

use std::borrow::{Borrow, Cow};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;
use std::sync::{Arc, Mutex};

use crate::utils::x87::X87;

use super::lmdb_read::{ReadAt, ReadError};

/// NCBI's default file name (`CTaxonomy4BlastSQLite::kDefaultName`), used in the
/// texts of the sanity-check errors by [`TaxonomySqlite::open`].
pub const DEFAULT_NAME: &str = "taxonomy4blast.sqlite3";

const TABLE_NAME: &str = "TaxidInfo";

// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:189-193
// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:649-655
// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:680-686
// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:756-764
// NCBI reads the file through SQLite, not a mapping: a read of a page that the system fails (any
// error of `pread`) is SQLite's `SQLITE_IOERR_READ`, extended code 266, "disk I/O error" (NCBI
// BLAST+ 2.17.0 with the reads of the file failing with EIO from its second page or its third:
// line WQA D18b round 2, probe L3). The step's error leaves `GetLeafNodeTaxids`, whose statement's
// destructor finalizes it, which gives the error again; the destructor posts that one
// (`STD_CATCH_ALL_X` with subcode 3 of the module `Db_Sqlite`, error code 1010) before the caller
// sees the step's.
// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:662-676
// NCBI BLAST+ 2.17.0 on a file whose schema makes no table `TaxidInfo` (line RL4 probe
// tine1_idxempty, 2026-12-24): the prepare of the query fails with "\[1\] no such table:
// TaxidInfo", the statement holds nothing to finalize, blastdbcmd ends with the prepare's exception
// (exit status 255), a search with "Invalid taxidlist file" and no post (exit status 1).
/// What NCBI writes where SQLite's prepare or step of the query of `GetLeafNodeTaxids` fails
/// ([`TaxonomySqlite::descendants`]'s error, [`QueryReadFailure::of`]): the exception
/// ([`QueryReadFailure::exception`]), which the caller catches or ends the run with, and, of a
/// step, the post of the statement's destructor ([`QueryReadFailure::finalize_post`]), which comes
/// first. The text of both is SQLite's error: a query on a schema without the table `TaxidInfo`,
/// a read that the system fails, or a damaged file (NCBI BLAST+ 2.17.0 on a file whose index
/// record runs past the record header's end: "\[11\] database disk image is malformed", line RL4
/// probe idxtext). A failure before, at the sanity check of the constructor, is one of the
/// constructor's exceptions, which the callers take as a file that is not there (the errors of
/// [`TaxonomySqlite::open`]).
pub struct QueryReadFailure {
    /// SQLite's error code and text, `[code] text`.
    error: Cow<'static, str>,
    /// The prepare failed, not a step.
    prepare: bool,
}

/// SQLite's error of the prepare of NCBI's query on a schema without the table `TaxidInfo`.
const NO_SUCH_TABLE: &str = "[1] no such table: TaxidInfo";
/// SQLite's errors of the prepare of NCBI's query on a table `TaxidInfo` without the column
/// `taxid` or `parent` (src/resolve.c:470-490, the result columns first).
const NO_SUCH_TAXID: &str = "[1] no such column: T.taxid";
const NO_SUCH_PARENT: &str = "[1] no such column: T.parent";
// SQLite 3.26.0: src/vtab.c:642
/// The start of SQLite's error of the prepare of NCBI's query on a virtual table `TaxidInfo`, before
/// the name of its module: NCBI's SQLite has no module that a table can name (NCBI BLAST+ 2.17.0 on
/// `fts5`, `rtree` and unknown names, line RL4 probe p5).
const NO_SUCH_MODULE: &str = "[1] no such module: ";
// SQLite 3.26.0: src/callback.c:91-113 (sqlite3GetCollSeq), src/where.c:3560 (wherePathSolver)
/// SQLite's errors of the prepare of NCBI's query on a table `TaxidInfo` made `WITHOUT ROWID` whose
/// primary key has a collation SQLite does not have ([`Schema::keyed_plan`]): the start of the one
/// of a plan that opens the table, before the name of the collation, and the one of no plan at all.
const NO_SUCH_COLLATION: &str = "[257] no such collation sequence: ";
const NO_SOLUTION: &str = "[1] no query solution";

/// The error of [`TaxonomySqlite::descendants`] on a file whose `TaxidInfo` is a view, which NCBI
/// reads and LOSAT does not: LOSAT's own words, no SQLite error ([`QueryReadFailure::of`] gives
/// `None`), so that the callers refuse the file and do not call it damaged. An approved difference:
/// `PD-LOSAT-NCBI-DEFECTS #2346` (Owner 2026-12-26 00:07 JST 「推奨通り」: Q-TAXVIEW=A).
pub const VIEW_REFUSAL: &str = "LOSAT does not read the view TaxidInfo of this file";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:40-48
/// NCBI's query, as the prepare's exception quotes it.
const QUERY: &str = "\nWITH RECURSIVE descendants_from(taxid, parent) AS\n    (SELECT ?1, NULL\n     UNION ALL\n     SELECT T.taxid, T.parent\n       FROM descendants_from D, TaxidInfo T\n       WHERE D.taxid = T.parent)\nSELECT taxid from descendants_from;\n";

impl QueryReadFailure {
    /// The SQLite error of a failure of [`TaxonomySqlite::descendants`]: the prepare on a schema
    /// without the table `TaxidInfo`, with a virtual one or with a primary key of a collation SQLite
    /// does not have, a read that the system fails, or a damaged file that SQLite finds damaged in the same way (the error texts of SQLite's codes 7, 11, 13 and 18 that this
    /// reader's errors start with). `None` for the reader's own refusals, which have no SQLite
    /// error.
    pub fn of(error: &ReadError) -> Option<Self> {
        let error = match error {
            ReadError::Unreadable(_) => IOERR_READ,
            ReadError::Format(text)
                if text.starts_with(NO_SUCH_MODULE) || text.starts_with(NO_SUCH_COLLATION) =>
            {
                return Some(QueryReadFailure {
                    error: Cow::Owned(text.clone()),
                    prepare: true,
                });
            }
            ReadError::Format(text) => [
                NO_SUCH_TABLE,
                NO_SUCH_TAXID,
                NO_SUCH_PARENT,
                NO_SOLUTION,
                NOMEM,
                CORRUPT,
                FULL,
                TOO_BIG,
            ]
            .into_iter()
            .find(|code| text.starts_with(code))?,
        };
        Some(QueryReadFailure {
            error: Cow::Borrowed(error),
            prepare: matches!(
                error,
                NO_SUCH_TABLE | NO_SUCH_TAXID | NO_SUCH_PARENT | NO_SOLUTION
            ),
        })
    }

    /// `SQLITE_SAFE_CALL` of a call that failed on this SQLite error: `s_ProcessErrorCode`'s
    /// exception, rethrown as the wrapper's `kind` with `message` at `line` of `function`.
    fn rethrown(
        &self,
        kind: &'static str,
        line: u32,
        function: &'static str,
        message: &str,
    ) -> crate::ncbi_exception::NcbiException {
        use crate::ncbi_exception::{NcbiException, ThrowSite};
        const FILE: &str = "src/db/sqlite/sqlitewrapp.cpp";
        NcbiException::new(
            ThrowSite {
                file: FILE,
                line: 193,
                kind,
                function: Some("ncbi::s_ProcessErrorCode"),
            },
            format!("Error from sqlite3: {}", self.error),
        )
        .rethrow(
            ThrowSite {
                file: FILE,
                line,
                kind,
                function: Some(function),
            },
            message,
        )
    }

    /// The exception of the prepare (`CSQLITE_Statement::x_Prepare`) or the step
    /// (`CSQLITE_Statement::Step`) that failed.
    pub fn exception(&self) -> crate::ncbi_exception::NcbiException {
        if self.prepare {
            return self.rethrown(
                "CSQLITE_Exception::eStmtPrepare",
                672,
                "ncbi::CSQLITE_Statement::x_Prepare",
                &format!("Error preparing statement for \"{QUERY}\""),
            );
        }
        self.rethrown(
            "CSQLITE_Exception::eStmtStep",
            762,
            "ncbi::CSQLITE_Statement::Step",
            "Error stepping through statement results",
        )
    }

    /// The post of the statement's destructor in the application whose diagnostic prefix is
    /// `prefix` (`[Error in x_Finalize()] Exception: ` and the finalize's exception report, a line
    /// of severity `Error` with the error code `1010.3`), in LOSAT's words; `None` after a failed
    /// prepare, which leaves no statement to finalize.
    pub fn finalize_post(&self, prefix: &str) -> Option<Vec<u8>> {
        if self.prepare {
            return None;
        }
        let exception = self.rethrown(
            "CSQLITE_Exception::eStmtFinalize",
            684,
            "ncbi::CSQLITE_Statement::x_Finalize",
            "Cannot finalize statement",
        );
        Some(crate::ncbi_exception::error_post_line(
            Some("1010.3"),
            Some(prefix),
            &[
                b"[Error in x_Finalize()] Exception: ".as_slice(),
                &exception.ncbi_what(),
            ]
            .concat(),
        ))
    }
}
const INDEX_NAME: &str = "TaxidInfoCompositeIdx_parent";

// SQLite 3.26.0: src/btree.c:2128 (getAndInitPage), src/btree.c:5370-5530 (the seek)
/// Most b-tree levels SQLite follows: moving to a child from level 19 (the root is level 0) is
/// "database disk image is malformed".
const MAX_DEPTH: usize = 20;
/// SQLite's default length limit: a longer record is "string or blob too big".
const MAX_LENGTH: u64 = 1_000_000_000;
/// The longest record header that SQLite reads through the overflow chain.
const MAX_HEADER: u64 = 98_307;
// SQLite 3.26.0: src/malloc.c:231 (sqlite3Malloc)
/// SQLite's allocations of this many bytes or more fail ("out of memory"): an index key read whole
/// into memory takes its size plus 18 bytes in the seek (src/btree.c:5465) and its size plus 1 in
/// the end test of the scan (src/vdbemem.c:1119-1137). This reader keeps no such buffer; it fails
/// where SQLite fails. A key of `i32::MAX` bytes in the end test is a buffer overrun in SQLite
/// (its size plus 1 wraps to a negative `int`), taken here as the same failure.
const MAX_ALLOC: u64 = 0x7fff_ff00;
/// SQLite's error texts: primary codes 7, 11, 13 and 18, and the extended code 266 of a failed read.
const NOMEM: &str = "[7] out of memory";
const CORRUPT: &str = "[11] database disk image is malformed";
const FULL: &str = "[13] database or disk is full";
const TOO_BIG: &str = "[18] string or blob too big";
const IOERR_READ: &str = "[266] disk I/O error";
/// B-tree page types (file format section 1.6).
const TABLE_KINDS: [u8; 2] = [0x05, 0x0d];
const TABLE_INTERIOR: u8 = 0x05;
const INDEX_KINDS: [u8; 2] = [0x02, 0x0a];
const INDEX_LEAF: u8 = 0x0a;
/// The first bytes of a record header kept for its parse: the header size and the serial types of
/// the first five columns, at most 9 bytes each.
const HEADER_KEEP: usize = 64;
/// The first bytes of an index key kept (the header bytes of [`HEADER_KEEP`] and more).
const KEY_HEAD: usize = 80;

/// Text encoding of the database (file header offset 56).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Enc {
    Utf8,
    Utf16Le,
    Utf16Be,
}

/// A `taxonomy4blast.sqlite3` opened for reading.
///
/// Reads go through a small direct-mapped cache of whole pages (at most 1 MiB),
/// so that the upper levels of the index are not read again for every node.
pub struct TaxonomySqlite<'r, R: ReadAt + ?Sized> {
    src: &'r R,
    page_size: usize,
    /// Page size minus the reserved bytes: the `U` of the cell formulas.
    usable: usize,
    page_count: u64,
    /// The database is in auto-vacuum mode (header bytes 52..55 not zero): its pointer map names
    /// the parent of every page.
    auto_vacuum: bool,
    enc: Enc,
    /// The plan of NCBI's query, from the schema load.
    plan: Plan,
    /// Where NCBI's query finds `taxid` and `parent` in the rows of `TaxidInfo`.
    layout: Layout,
    /// What the automatic index needs of the columns of a wide `TaxidInfo`.
    wide_cols: WideCols,
    /// The affinities and the defaults of `taxid` and `parent`, which the table plan reads.
    key_cols: KeyCols,
    /// The table plan's automatic index, made at its first query ([`Self::table_plan`]).
    auto_index: OnceLock<AutoIndex>,
    cache: Mutex<Vec<Option<(u32, Arc<Vec<u8>>)>>>,
}

/// A b-tree page and its header (file format section 1.6).
struct Page {
    data: Arc<Vec<u8>>,
    kind: u8,
    ncells: usize,
    /// Rightmost child of an interior page.
    right: u32,
    /// Offset in the page of the cell pointer array.
    ptrs: usize,
}

/// The payload of a cell (file format section 1.6 "Cell Format") as one cursor reads it: `size`
/// bytes, the first `local` of them on `page` from offset `start`, the rest on the overflow chain
/// whose first page number follows the local bytes. `at` is the overflow page that the last read of
/// this payload reached (its position in the chain and its number): a later read that starts on
/// that page or past it goes on from there, as SQLite's cursor does, instead of walking the chain
/// from its start.
#[derive(Clone)]
struct Payload {
    page: Arc<Vec<u8>>,
    start: usize,
    size: u64,
    local: u64,
    at: Option<(u64, u32)>,
}

/// What a column read knows of a record: set up at the first column read of the record, then the
/// serial types and the column offsets parsed so far (file format section 2.1 "Record Format").
struct Header {
    size: u64,
    /// Bytes of the record taken from the page: the local bytes within the page's usable area, 0
    /// when the header is not all there.
    on_page: u64,
    /// The record header is all on the page.
    header_on_page: bool,
    /// The header size, the first varint of the record.
    h0: u64,
    /// Offset in the record of the next serial type to parse.
    next: u64,
    parsed: usize,
    types: [u32; ROW_COLUMNS],
    offsets: [u64; ROW_COLUMNS + 1],
}

/// The columns of a record that [`Header`] reads: the five of `sqlite_master`, and those of
/// `TaxidInfo` up to the fifth ([`FarHeader`] reads the others).
const ROW_COLUMNS: usize = 5;

/// A record of `sqlite_master` or `TaxidInfo` read column by column by one statement.
struct Row {
    pl: Payload,
    header: Header,
    /// The first bytes of the record header, once a column read needed them.
    header_bytes: Option<[u8; HEADER_KEEP]>,
    /// The serial types past the first [`ROW_COLUMNS`], once a column read needed them.
    far: Option<FarHeader>,
}

/// What a column read knows of the columns of a record past the first [`ROW_COLUMNS`] (those
/// of [`Header`]): the whole record header and the serial types and end offsets parsed so far,
/// as SQLite's cursor keeps them for every column (src/vdbe.c:2500-2730, OP_Column).
struct FarHeader {
    /// The record header and 9 bytes past it: the page's bytes past it for a header on its page
    /// (zeros past the page), zeros for a header read through its overflow chain, as for
    /// [`HEADER_KEEP`].
    bytes: Vec<u8>,
    /// The serial type and end offset of each column from the sixth on parsed so far.
    cols: Vec<(u32, u64)>,
    /// Offset in the record of the next serial type to parse.
    next: u64,
}

/// The first column of an index record as it orders against an integer (the sort order of storage
/// classes, <https://www.sqlite.org/datatype3.html> section 4.1): NULL, numbers by value, then the
/// reserved serial types 10 and 11, text and blobs.
enum First {
    Null,
    Int(i64),
    Real(f64),
    Above,
}

/// The bytes of an index key that the reader uses, from one read of the whole key: the first
/// [`KEY_HEAD`], ten from the last byte of the record header (the rowid's serial type, and the
/// first column of a long header) and the last eight (the rowid). Bytes past the record are the
/// page's for a key all on its page, and zeros past the end of the page and for a key read
/// through its overflow chain, where SQLite reads the memory that follows (module docs, "Not
/// reproduced").
struct Key {
    size: u64,
    head: [u8; KEY_HEAD],
    /// Offset in the record of `window`: the header size minus 1.
    window_at: Option<u64>,
    window: [u8; 10],
    /// The last `min(size, 8)` bytes of the record, at the end.
    tail: [u8; 8],
}

/// One level of an index cursor: a page and the cell the cursor is at.
struct Level {
    page: Page,
    ix: usize,
}

/// An index cursor: the pages from the root down, and the page moves left before the walk is
/// refused as one over shared pages.
struct Cursor {
    levels: Vec<Level>,
    budget: u64,
}

/// A column value of a few bytes: the bytes of a column no longer than `buf`.
struct Small {
    buf: [u8; 56],
    len: usize,
    over: bool,
}

// ---------------------------------------------------------------------------
// Primitives
// ---------------------------------------------------------------------------

fn corrupt(what: &str) -> String {
    format!("{CORRUPT}: {what}")
}

// SQLite 3.26.0: src/legacy.c:91 (sqlite3_exec hands the schema load each column as UTF-8 text),
// src/utf.c:108-125 (READ_UTF16LE, READ_UTF16BE) and :248-310 (sqlite3VdbeMemTranslate)
/// The text of a column of a `sqlite_master` row as SQLite's schema load gets it, fed the bytes of
/// the column in pieces; the one owner of that view for [`RootColumn`], [`NameColumn`] and
/// [`SqlColumn`]. The load gets the text in UTF-8: a UTF-16 text is turned into UTF-8 first, a
/// surrogate taking the code unit after it with it whatever that unit is (a NUL too), an odd last
/// byte dropped. Each unit of the text comes out as a byte of a UTF-8 database, or as the
/// character that SQLite makes of a UTF-16 code unit (with the unit after a surrogate); its ASCII
/// characters are themselves, every other unit is 0x80 or above. A NUL comes out as 0, which ends
/// the text for its reader.
struct SchemaText {
    enc: Enc,
    /// The first byte of a UTF-16 code unit whose second byte is still to come.
    odd: Option<u8>,
    /// A UTF-16 surrogate, which takes the next code unit with it.
    surrogate: Option<u32>,
}

impl SchemaText {
    fn new(enc: Enc) -> SchemaText {
        SchemaText {
            enc,
            odd: None,
            surrogate: None,
        }
    }

    /// The unit that the next byte `c` of the column completes, if any.
    fn byte(&mut self, c: u8) -> Option<u32> {
        let unit = match (self.enc, self.odd.take()) {
            (Enc::Utf8, _) => return Some(u32::from(c)),
            (_, None) => {
                self.odd = Some(c);
                return None;
            }
            (Enc::Utf16Le, Some(first)) => u16::from_le_bytes([first, c]),
            (Enc::Utf16Be, Some(first)) => u16::from_be_bytes([first, c]),
        };
        let unit = u32::from(unit);
        if let Some(high) = self.surrogate.take() {
            Some((unit & 0x3ff) + ((high & 0x3f) << 10) + (((high & 0x3c0) + 0x40) << 10))
        } else if (0xd800..0xe000).contains(&unit) {
            self.surrogate = Some(unit);
            None
        } else {
            Some(unit)
        }
    }

    /// The unit still to come at the end of the column: a surrogate in the last code unit, with
    /// no unit after it to take, is a character of its own.
    fn finish(&mut self) -> Option<u32> {
        self.surrogate.take()
    }

    // SQLite 3.26.0: src/utf.c:60-90 (WRITE_UTF8), src/util.c:290-305 (sqlite3StrICmp)
    /// Append unit `c` to the name `out` as SQLite's case-blind comparison of names sees it: the
    /// byte of a UTF-8 database, or the UTF-8 bytes SQLite writes for a UTF-16 character, with
    /// ASCII in lower case.
    fn name_byte(&self, c: u32, out: &mut Vec<u8>) {
        let at = out.len();
        self.text_byte(c, out);
        out[at..].make_ascii_lowercase();
    }

    /// Append unit `c` to `out` as SQLite's schema load sees the text: the byte of a UTF-8
    /// database, or the UTF-8 bytes SQLite writes for a UTF-16 character.
    fn text_byte(&self, c: u32, out: &mut Vec<u8>) {
        if self.enc == Enc::Utf8 || c < 0x80 {
            out.push(c as u8);
            return;
        }
        let (lead, n): (u32, u32) = if c <= 0x7ff {
            (0xc0, 1)
        } else if c <= 0xffff {
            (0xe0, 2)
        } else {
            (0xf0, 3)
        };
        out.push((lead | (c >> (6 * n))) as u8);
        for k in (0..n).rev() {
            out.push(0x80 | ((c >> (6 * k)) & 0x3f) as u8);
        }
    }
}

/// The ASCII character of a unit of [`SchemaText`], 0x80 for any other.
fn ascii(c: u32) -> u8 {
    c.min(0x80) as u8
}

// SQLite 3.26.0: src/prepare.c:74-90 (sqlite3InitCallback), src/legacy.c:91 (sqlite3_exec
// hands the callback each column as text), src/util.c:738-801 (sqlite3GetInt32, sqlite3Atoi)
/// The root page that SQLite's schema load takes from the `rootpage` column of a `sqlite_master`
/// row. The schema load gets every column as text and takes the root page as the integer that
/// text starts with ([`Int32Text`]): an integer is its decimal digits, a real the text SQLite
/// writes for it ([`real_text`]), a text or a blob its characters in the database's encoding
/// ([`SchemaText`]). A NULL, which also covers the reserved serial types 10 and 11 and a real that
/// is not a number (SQLite reads such a real as NULL, src/vdbeaux.c:3577), fails the schema load.
struct RootColumn {
    /// The bytes of an integer or a real column.
    small: Small,
    text: Int32Text,
    chars: SchemaText,
}

impl RootColumn {
    fn new(enc: Enc) -> RootColumn {
        RootColumn {
            small: Small::new(),
            text: Int32Text::Start,
            chars: SchemaText::new(enc),
        }
    }

    /// The next bytes of the column.
    fn push(&mut self, b: &[u8]) {
        self.small.push(b);
        for &c in b {
            if matches!(self.text, Int32Text::Done(_)) {
                return;
            }
            // A character outside ASCII (0x80) ends the integer as a character that is not part
            // of it does.
            if let Some(c) = self.chars.byte(c) {
                self.text.char(ascii(c));
            }
        }
    }

    /// The root page text of a column of serial type `t`: `None` for a NULL.
    fn page(mut self, t: u32) -> Option<RootText> {
        match t {
            0 | 10 | 11 => None,
            7 => {
                let r = f64::from_bits(be_uint(&self.small.buf[..self.small.len]));
                let mut text = Int32Text::Start;
                (!r.is_nan()).then(|| {
                    real_text(r, &mut |c| text.char(c));
                    RootText(text.value())
                })
            }
            12.. => {
                if let Some(c) = self.chars.finish() {
                    self.text.char(ascii(c));
                }
                Some(RootText(self.text.value()))
            }
            // The text of an integer is its decimal digits, which give the integer itself in the
            // range of an `int` and no integer outside it.
            _ => Some(RootText(i32::try_from(self.small.int(t)?).ok())),
        }
    }
}

// SQLite 3.26.0: src/prepare.c:93 and :127 (sqlite3InitCallback), src/util.c:738-801
// (sqlite3GetInt32, sqlite3Atoi)
/// The root page that SQLite's schema load reads from the text of a `rootpage` column: the
/// integer of `sqlite3GetInt32`, `None` where it finds none ([`Int32Text`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct RootText(Option<i32>);

impl RootText {
    /// The root page of a statement's object (`sqlite3Atoi`): 0 where the text gives no integer.
    fn atoi(self) -> i32 {
        self.0.unwrap_or(0)
    }
}

/// The integer a text starts with, fed one character at a time, as SQLite's `sqlite3GetInt32`
/// reads it, or none: an optional sign, then decimal digits, of which leading
/// zeros are skipped and at most 10 more may follow, giving a value in the range of an `int`; or,
/// without a sign, `0x` or `0X` and at least one hexadecimal digit, of which leading zeros are
/// skipped and at most 8 more may follow, giving a value below 2^31. The first character that
/// does not fit ends the text (a NUL ends it too); a white space before the number is such a
/// character.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Int32Text {
    Start,
    /// After a sign: a digit must follow.
    Sign {
        neg: bool,
    },
    /// After a first `0`.
    Zero,
    /// After `0x`: a hexadecimal digit must follow.
    ZeroX,
    /// `n` decimal digits after the sign and the leading zeros make `v`.
    Dec {
        neg: bool,
        v: i64,
        n: u32,
    },
    /// `n` hexadecimal digits after `0x` and its leading zeros make `u`.
    Hex {
        u: u32,
        n: u32,
    },
    Done(Option<i32>),
}

impl Int32Text {
    fn char(&mut self, c: u8) {
        let digit = c.is_ascii_digit().then(|| i64::from(c - b'0'));
        let hex = char::from(c).to_digit(16);
        *self = match (*self, digit, hex) {
            (Int32Text::Done(v), ..) => Int32Text::Done(v),
            (Int32Text::Start, ..) if c == b'-' || c == b'+' => Int32Text::Sign { neg: c == b'-' },
            (Int32Text::Start, Some(0), _) => Int32Text::Zero,
            (Int32Text::Zero, ..) if c == b'x' || c == b'X' => Int32Text::ZeroX,
            (Int32Text::ZeroX, _, Some(h)) => Int32Text::Hex { u: 0, n: 0 }.hex_digit(h),
            (Int32Text::Start | Int32Text::Zero, Some(d), _) => Int32Text::Dec {
                neg: false,
                v: 0,
                n: 0,
            }
            .digit(d),
            (Int32Text::Sign { neg }, Some(d), _) => Int32Text::Dec { neg, v: 0, n: 0 }.digit(d),
            (Int32Text::Dec { .. }, Some(d), _) => self.digit(d),
            (Int32Text::Hex { .. }, _, Some(h)) => self.hex_digit(h),
            (state, ..) => Int32Text::Done(state.value()),
        };
    }

    fn digit(self, d: i64) -> Int32Text {
        match self {
            Int32Text::Dec { n: 0, .. } if d == 0 => self,
            Int32Text::Dec { n: 10, .. } => Int32Text::Done(None),
            Int32Text::Dec { neg, v, n } => Int32Text::Dec {
                neg,
                v: v * 10 + d,
                n: n + 1,
            },
            state => state,
        }
    }

    fn hex_digit(self, h: u32) -> Int32Text {
        match self {
            Int32Text::Hex { n: 0, .. } if h == 0 => self,
            Int32Text::Hex { n: 8, .. } => Int32Text::Done(None),
            Int32Text::Hex { u, n } => Int32Text::Hex {
                u: u * 16 + h,
                n: n + 1,
            },
            state => state,
        }
    }

    /// The integer of the text read so far, at its end: `None` without a digit after the sign,
    /// with more than 10 decimal or 8 hexadecimal digits, or outside the range of an `int`
    /// (hexadecimal: at or above 2^31).
    fn value(self) -> Option<i32> {
        match self {
            Int32Text::Done(v) => v,
            Int32Text::Dec { neg, v, .. } => i32::try_from(if neg { -v } else { v }).ok(),
            Int32Text::Hex { u, .. } => i32::try_from(u).ok(),
            Int32Text::Zero | Int32Text::ZeroX => Some(0),
            Int32Text::Start | Int32Text::Sign { .. } => None,
        }
    }
}

// SQLite 3.26.0: src/vdbemem.c:378 (a real becomes the text "%!.15g"), src/printf.c:120-130
// (et_getdigit) and :462-590 (the conversion, in `long double`)
/// The text SQLite writes for the real `r` (not a NaN), fed to `out` byte by byte. SQLite writes
/// 15 significant digits in the form of `%g`: with one digit before the point and an exponent
/// (`e+15`, `e-05`, `e+127`) when the decimal exponent is below -4 or above 14, else the integer
/// part ("0" below 1) and the digits after the point; then it drops the trailing zeros after the
/// point but one ("2.0", the `!` flag). It computes the digits in `long double`, the x87 80-bit
/// format on NCBI's x86-64 Linux build ([`X87`]): the absolute value is divided by a power of ten
/// built from the doubles 1e100, 1e10 and 10 (1e100 is not exact; a finite double stays below
/// 10^309), or multiplied by 1e8 and 10, until it lies in [1, 10); the double got by multiplying
/// 0.5 by 0.1 fourteen times (near 5e-15) is added, and a sum of 10 or more is multiplied by 0.1
/// with the exponent one higher; then each digit is the integer part, and the rest is multiplied
/// by 10. So a real a hair below a digit can give the digit below, where an exact rounding gives
/// the one above it (3.999999999999995e127 gives "3.99999999999999e+127"). An infinity is written
/// "Inf" and 0 "0.0". (SQLite's limit of 26 digits from `et_getdigit` is never reached: it writes
/// at most 15.)
fn real_text(r: f64, out: &mut dyn FnMut(u8)) {
    if r < 0.0 {
        out(b'-');
    }
    let a = r.abs();
    if a.is_infinite() || a == 0.0 {
        let text: &[u8] = if a == 0.0 { b"0.0" } else { b"Inf" };
        text.iter().for_each(|&c| out(c));
        return;
    }
    let x = X87::from_f64;
    let ten = x(10.0);
    let (mut v, mut scale, mut k) = (x(a), x(1.0), 0i32);
    for (factor, step) in [(1e100, 100), (1e10, 10), (10.0, 1)] {
        while v.ge(x(factor).mul(scale)) {
            scale = scale.mul(x(factor));
            k += step;
        }
    }
    v = v.div(scale);
    while v.lt(x(1e-8)) {
        v = v.mul(x(1e8));
        k -= 8;
    }
    while v.lt(x(1.0)) {
        v = v.mul(ten);
        k -= 1;
    }
    let half_unit = (0..14).fold(0.5f64, |h, _| h * 0.1);
    v = v.checked_add(x(half_unit)).expect("a sum below 11");
    if v.ge(ten) {
        v = v.mul(x(0.1));
        k += 1;
    }
    let mut digit = || {
        // the integer part of a value in [0, 10)
        let d = v.to_u32_trunc();
        v = v.sub_u32_exact(d).mul(ten);
        b'0' + d as u8
    };
    // At most "0.000" and 15 digits.
    let mut text = [0u8; 24];
    let mut n = 0;
    let mut put = |c: u8| {
        text[n] = c;
        n += 1;
    };
    let with_exponent = !(-4..=14).contains(&k);
    // The digits before the point, then those after it: 15 in all, the zeros after the point
    // before the first digit of a number below 1 aside.
    let before = if with_exponent { 1 } else { k + 1 };
    if before <= 0 {
        put(b'0');
    }
    for _ in 0..before {
        put(digit());
    }
    put(b'.');
    for _ in before..0 {
        put(b'0');
    }
    for _ in before.max(0)..15 {
        put(digit());
    }
    while text[n - 1] == b'0' {
        n -= 1;
    }
    if text[n - 1] == b'.' {
        text[n] = b'0';
        n += 1;
    }
    text[..n].iter().for_each(|&c| out(c));
    if with_exponent {
        out(b'e');
        out(if k < 0 { b'-' } else { b'+' });
        let e = k.unsigned_abs();
        if e >= 100 {
            out(b'0' + (e / 100) as u8);
        }
        out(b'0' + (e / 10 % 10) as u8);
        out(b'0' + (e % 10) as u8);
    }
}

// SQLite 3.26.0: src/util.c:329-360 (sqlite3Pow10, the form for compilers other than MSVC)
/// `10^e` in `long double` (x87, 64-bit significand), by squaring as SQLite computes it: each
/// product rounded to 64 bits.
fn pow10_x87(mut e: u64) -> X87 {
    let mut x = X87::from_u32(10);
    let mut r = X87::from_u32(1);
    loop {
        if e & 1 != 0 {
            r = r.mul(x);
        }
        e >>= 1;
        if e == 0 {
            return r;
        }
        x = x.mul(x);
    }
}

// SQLite 3.26.0: src/util.c:384-558 (sqlite3AtoF, UTF-8)
/// SQLite's `sqlite3AtoF` of the UTF-8 text `z`: the value it stores and whether the whole text
/// is a number. NCBI's x86-64 build computes the scaled value in `long double` (x87, rounded to 64
/// bits, then stored to a double), which [`X87`] models on every platform: at most 18-19
/// significant digits are kept (the rest ignored), the exponent is first reduced by moving
/// trailing zeros, and an exponent past 307 goes through `1e308` in double arithmetic.
fn sqlite_atof(z: &[u8]) -> (f64, bool) {
    const LARGEST: i64 = i64::MAX;
    let digit = |i: usize| {
        z.get(i)
            .filter(|c| c.is_ascii_digit())
            .map(|c| i64::from(c - b'0'))
    };
    let n = z.len();
    let mut i = 0;
    while i < n && sqlite_space(z[i]) {
        i += 1;
    }
    if i >= n {
        return (0.0, false);
    }
    let negative = z[i] == b'-';
    if negative || z[i] == b'+' {
        i += 1;
    }
    let (mut s, mut d, mut e, mut esign) = (0i64, 0i64, 0i64, 1i64);
    let (mut digits, mut e_valid) = (0u64, true);
    let cap = (LARGEST - 9) / 10;
    while let Some(v) = digit(i).filter(|_| s < cap) {
        s = s * 10 + v;
        i += 1;
        digits += 1;
    }
    while digit(i).is_some() {
        i += 1;
        digits += 1;
        d += 1;
    }
    'calc: {
        if i >= n {
            break 'calc;
        }
        if z[i] == b'.' {
            i += 1;
            while let Some(v) = digit(i) {
                if s < cap {
                    s = s * 10 + v;
                    d -= 1;
                }
                i += 1;
                digits += 1;
            }
        }
        if i >= n {
            break 'calc;
        }
        if z[i] == b'e' || z[i] == b'E' {
            i += 1;
            e_valid = false;
            if i >= n {
                break 'calc;
            }
            if z[i] == b'-' {
                esign = -1;
                i += 1;
            } else if z[i] == b'+' {
                i += 1;
            }
            while let Some(v) = digit(i) {
                e = if e < 10000 { e * 10 + v } else { 10000 };
                i += 1;
                e_valid = true;
            }
        }
        while i < n && sqlite_space(z[i]) {
            i += 1;
        }
    }
    let ok = i == n && digits > 0 && e_valid;
    let mut e = e * esign + d;
    let esign = if e < 0 {
        e = -e;
        -1
    } else {
        1
    };
    if s == 0 {
        return (if negative { -0.0 } else { 0.0 }, ok);
    }
    while e > 0 {
        if esign > 0 {
            if s >= LARGEST / 10 {
                break;
            }
            s *= 10;
        } else {
            if s % 10 != 0 {
                break;
            }
            s /= 10;
        }
        e -= 1;
    }
    let s_x87 = if negative {
        X87::from_u64(s as u64).neg()
    } else {
        X87::from_u64(s as u64)
    };
    let s = if negative { -s } else { s };
    let scaled = |scale: X87| {
        if esign < 0 {
            s_x87.div(scale).to_f64()
        } else {
            s_x87.mul(scale).to_f64()
        }
    };
    let result = if e == 0 {
        s as f64
    } else if e > 307 {
        if e < 342 {
            let r = scaled(pow10_x87((e - 308).unsigned_abs()));
            if esign < 0 {
                r / 1.0e308
            } else {
                r * 1.0e308
            }
        } else if esign < 0 {
            0.0 * s as f64
        } else if s < 0 {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }
    } else {
        scaled(pow10_x87(e.unsigned_abs()))
    };
    (result, ok)
}

// glibc 2.35 (NCBI BLAST+ 2.17.0 for x86-64 Linux): malloc/malloc.c:1331-1334 (request2size),
// :2420-2436 (sysmalloc_mmap: the padded size and one size field, rounded up to whole pages),
// :5123-5133 (musable: an mmapped chunk's size less its 16-byte header); SQLite 3.26.0:
// src/mem1.c:84-114, :176-187 (sqlite3MemSize = malloc_usable_size), src/vdbemem.c:189-232,
// :245-255 (sqlite3VdbeMemGrow from sqlite3VdbeMemClearAndResize: at least 32 bytes, szMalloc =
// sqlite3DbMallocSize)
/// The `szMalloc` of a register that SQLite grows to `n` bytes in NCBI's Linux binary: glibc's
/// usable size of an mmapped chunk (16-byte chunk, 8 bytes of header, whole 4096-byte pages, less
/// 16). Checked with glibc 2.35 on ws for requests around 1e9 (work dir of RL4,
/// tax-sqlite-index-defs/fix1f/musable_ws.out). LOSAT models NCBI's binary, not the host's
/// allocator, on every platform; below glibc's mmap threshold the usable size is smaller, which
/// changes no result (the register's size matters only past [`MAX_LENGTH`]).
fn register_size(n: u64) -> u64 {
    let nb = (n.max(32) + 8 + 15) & !15;
    ((nb + 8 + 4095) & !4095) - 16
}

// SQLite 3.26.0: src/vdbe.c:2898-2915 (OP_MakeRecord: the length limit is checked only when the
// record does not fit the output register's buffer)
/// The output register of the automatic index's `OP_MakeRecord`, reused for every row of one
/// fill: `Ok(true)` for a record over [`MAX_LENGTH`] written into a buffer that an earlier record
/// left large enough (it fails only when a query reads it), `Err` ([`TOO_BIG`]) for one that is
/// not.
#[derive(Default)]
struct RecordRegister {
    size: u64,
}

impl RecordRegister {
    fn make(&mut self, n_byte: u64) -> Result<bool, &'static str> {
        if n_byte <= self.size {
            return Ok(n_byte > MAX_LENGTH);
        }
        if n_byte > MAX_LENGTH {
            return Err(TOO_BIG);
        }
        self.size = register_size(n_byte);
        Ok(false)
    }
}

/// `sqlite3VarintLen` (SQLite 3.26.0: src/util.c:1180-1184).
fn varint_len(v: u64) -> u64 {
    u64::from((64 - (v | 1).leading_zeros()).div_ceil(7))
}

// SQLite 3.26.0: src/vdbeaux.c:3339-3386 (sqlite3VdbeSerialType of an integer, file format 4)
/// The serial type and the data length of the integer `i` in a record SQLite writes.
fn int_serial(i: i64) -> (u64, u64) {
    let u = if i < 0 { !(i as u64) } else { i as u64 };
    match u {
        0..=127 if i == 0 || i == 1 => (8 + u, 0),
        0..=127 => (1, 1),
        128..=32767 => (2, 2),
        32768..=8_388_607 => (3, 3),
        8_388_608..=2_147_483_647 => (4, 4),
        _ if u < 1 << 47 => (5, 6),
        _ => (6, 8),
    }
}

// SQLite 3.26.0: src/vdbe.c:2807-2896 (OP_MakeRecord: the header and data sizes)
/// The size of the record `OP_MakeRecord` writes for values of these `(serial type, data
/// length)`.
fn record_size(cols: impl IntoIterator<Item = (u64, u64)>) -> u64 {
    let (mut n_hdr, mut n_data) = (0u64, 0u64);
    for (t, len) in cols {
        n_data += len;
        n_hdr += if t <= 127 { 1 } else { varint_len(t) };
    }
    if n_hdr <= 126 {
        n_hdr += 1;
    } else {
        let v = varint_len(n_hdr);
        n_hdr += v;
        if v < varint_len(n_hdr) {
            n_hdr += 1;
        }
    }
    n_hdr + n_data
}

// SQLite 3.26.0: src/sqliteInt.h:1728-1732 (SQLITE_AFF_BLOB .. SQLITE_AFF_REAL)
/// A column's affinity, in SQLite's order: from [`Aff::Numeric`] on the numeric ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Aff {
    Blob,
    Text,
    Numeric,
    Integer,
    Real,
}

// SQLite 3.26.0: src/build.c:1201-1236 (sqlite3AffinityType)
/// The affinity of the declared type `z`, as SQLite keeps its text (dequoted; a NUL ends it).
fn affinity_type(z: &[u8]) -> Aff {
    declared_type(z).0
}

// SQLite 3.26.0: src/build.c:1201-1266 (sqlite3AffinityType, its estimate of the field's size),
// src/util.c:738-790 (sqlite3GetInt32: a number it does not read leaves 0)
/// [`affinity_type`] of `z`, and SQLite's estimate of the size of the column's values, 1 for an
/// integer.
fn declared_type(z: &[u8]) -> (Aff, u32) {
    let key = |s: &[u8; 4]| u32::from_be_bytes(*s);
    let mut h = 0u32;
    let mut aff = Aff::Numeric;
    let z = z.split(|&c| c == 0).next().unwrap_or_default();
    // the text to look for the declared length in
    let mut length = None;
    for (at, &c) in z.iter().enumerate() {
        h = (h << 8) | u32::from(c.to_ascii_lowercase());
        if h == key(b"char") || h == key(b"clob") || h == key(b"text") {
            aff = Aff::Text;
            if h == key(b"char") {
                length = Some(&z[at + 1..]);
            }
        } else if h == key(b"blob") && matches!(aff, Aff::Numeric | Aff::Real) {
            aff = Aff::Blob;
            if z.get(at + 1) == Some(&b'(') {
                length = Some(&z[at + 1..]);
            }
        } else if (h == key(b"real") || h == key(b"floa") || h == key(b"doub"))
            && aff == Aff::Numeric
        {
            aff = Aff::Real;
        } else if h & 0x00ff_ffff == key(b"\0int") {
            return (Aff::Integer, 1);
        }
    }
    let size = match length {
        _ if aff >= Aff::Numeric => 0,
        None => 16,
        Some(text) => match text.iter().position(u8::is_ascii_digit) {
            Some(at) => get_int32(&text[at..]).map_or(0, i32::unsigned_abs),
            None => 0,
        },
    };
    (aff, (size / 4 + 1).min(255))
}

// SQLite 3.26.0: src/build.c:1086-1130 (sqlite3AddColumn: 1 without a type)
/// The estimate of [`declared_type`] for the column of the definition `def`.
fn column_size(def: &[u8]) -> u32 {
    let toks = def_tokens(def);
    type_end(def, &toks)
        .1
        .map_or(1, |end| declared_type(&dequote(&def[toks[1].1..end])).1)
}

// SQLite 3.26.0: src/util.c:240-270 (sqlite3Dequote)
/// `z` as `sqlite3Dequote` leaves it: a text that starts with a quote (`'`, `"`, `` ` `` or `[`
/// closed by `]`) is the text up to the closing quote, a doubled quote standing for one; any other
/// text is kept.
fn dequote(z: &[u8]) -> Vec<u8> {
    let Some(&open) = z
        .first()
        .filter(|q| matches!(q, b'\'' | b'"' | b'`' | b'['))
    else {
        return z.to_vec();
    };
    let q = if open == b'[' { b']' } else { open };
    let mut out = Vec::new();
    let mut i = 1;
    while i < z.len() {
        if z[i] == q {
            if z.get(i + 1) != Some(&q) {
                break;
            }
            i += 1;
        }
        out.push(z[i]);
        i += 1;
    }
    out
}

/// SQLite's `sqlite3Isspace`: the white space that its conversions of texts to numbers skip.
fn sqlite_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

// SQLite 3.26.0: src/util.c:574-588 (compare2pow63)
/// The 19 digits `z` against 2^63 (`9223372036854775808`): below 0 when less, 0 when equal.
fn compare2pow63(z: &[u8]) -> i32 {
    let pow63 = b"922337203685477580";
    let mut c = 0i32;
    for i in 0..18 {
        if c != 0 {
            break;
        }
        c = (i32::from(z[i]) - i32::from(pow63[i])) * 10;
    }
    if c == 0 {
        c = i32::from(z[18]) - i32::from(b'8');
    }
    c
}

// SQLite 3.26.0: src/util.c:590-700 (sqlite3Atoi64, UTF-8)
/// SQLite's `sqlite3Atoi64` of the UTF-8 text `z`: the value it stores and what it returns (0 an
/// integer, 1 a text that is not one alone, 2 a value past 64 bits, 3 exactly 2^63).
fn atoi64(z: &[u8]) -> (i64, u8) {
    let n = z.len();
    let mut p = 0;
    while p < n && sqlite_space(z[p]) {
        p += 1;
    }
    let mut neg = false;
    if p < n && (z[p] == b'-' || z[p] == b'+') {
        neg = z[p] == b'-';
        p += 1;
    }
    let start = p;
    while p < n && z[p] == b'0' {
        p += 1;
    }
    let mut u = 0u64;
    let mut i = 0;
    while p + i < n && z[p + i].is_ascii_digit() {
        u = u.wrapping_mul(10).wrapping_add(u64::from(z[p + i] - b'0'));
        i += 1;
    }
    let v = match (u > i64::MAX as u64, neg) {
        (true, true) => i64::MIN,
        (true, false) => i64::MAX,
        (false, true) => -(u as i64),
        (false, false) => u as i64,
    };
    let rc = if (i == 0 && start == p) || z[p + i..].iter().any(|&c| !sqlite_space(c)) {
        1
    } else {
        0
    };
    if i < 19 {
        return (v, rc);
    }
    let c = if i > 19 {
        1
    } else {
        compare2pow63(&z[p..p + 19])
    };
    if c < 0 {
        return (v, rc);
    }
    let v = if neg { i64::MIN } else { i64::MAX };
    (
        v,
        if c > 0 {
            2
        } else if neg {
            rc
        } else {
            3
        },
    )
}

// SQLite 3.26.0: src/util.c:738-790 (sqlite3GetInt32)
/// SQLite's `sqlite3GetInt32` of the token `z` (an integer literal; its end reads as a NUL): the
/// value when it is a decimal or hexadecimal integer of 32 bits.
fn get_int32(z: &[u8]) -> Option<i32> {
    let mut text = Int32Text::Start;
    for &c in z {
        text.char(c);
    }
    text.value()
}

// SQLite 3.26.0: src/vdbemem.c:579-594 (doubleToInt64; NaN as x86-64 converts it)
/// SQLite's `doubleToInt64`: `r` clamped to 64 bits, toward zero.
fn double_to_int64(r: f64) -> i64 {
    if r <= i64::MIN as f64 || r.is_nan() {
        i64::MIN
    } else if r >= i64::MAX as f64 {
        i64::MAX
    } else {
        r as i64
    }
}

/// A real of an integer value within 64 bits, as that integer (compared by value, exactly):
/// how a real can equal an integer taxid ([`TaxonomySqlite::int_key`]).
fn int_of_real(f: f64) -> Option<i64> {
    (f.fract() == 0.0 && (-9.223372036854775808e18..9.223372036854775808e18).contains(&f))
        .then_some(f as i64)
}

/// A value as SQLite's `Mem` holds it while it makes a column's default ([`value_from_expr`]):
/// a text or a blob has its characters in UTF-8 and `true` when the `Mem` holds them in UTF-8,
/// `false` in the database's UTF-16 (which only their length tells apart: [`mem_len`]).
#[derive(Clone, Debug, PartialEq)]
enum Val {
    Null,
    Int(i64),
    Real(f64),
    Text(Vec<u8>, bool),
    Blob(Vec<u8>, bool),
}

/// The bytes of the characters `z` (UTF-8) of a `Mem` in UTF-8 (`utf8`) or in UTF-16, where a
/// character past U+FFFF takes 4 bytes and any other 2.
fn mem_len(z: &[u8], utf8: bool) -> u64 {
    if utf8 {
        return z.len() as u64;
    }
    z.iter()
        .map(|&b| match b {
            0x80..=0xbf => 0,
            0xf0.. => 4,
            _ => 2,
        })
        .sum()
}

// SQLite 3.26.0: src/vdbemem.c:611-624 (sqlite3VdbeIntegerAffinity)
/// A real as `sqlite3VdbeIntegerAffinity` leaves it: an integer when it is one exactly, strictly
/// within 64 bits.
fn integer_affinity(r: f64) -> Val {
    let ix = double_to_int64(r);
    if r == ix as f64 && ix > i64::MIN && ix < i64::MAX {
        Val::Int(ix)
    } else {
        Val::Real(r)
    }
}

// SQLite 3.26.0: src/vdbe.c:277-300 (applyNumericAffinity, bTryForInt 1), src/vdbe.c:316-345
// (applyAffinity), src/vdbemem.c (sqlite3VdbeMemStringify: "%lld", "%!.15g", then the encoding)
/// `v` with affinity `aff` applied as `applyAffinity` does (a text that stringifies is made in
/// UTF-8 when `utf8`, else in UTF-16): under a numeric affinity a text that is all a number
/// becomes an integer (a real when not one within 64 bits) and an integral real an integer; under
/// `TEXT` a number becomes its text; a blob, a NULL and `BLOB` change nothing.
fn apply_affinity(v: Val, aff: Aff, utf8: bool) -> Val {
    match (aff, v) {
        (Aff::Numeric | Aff::Integer | Aff::Real, Val::Real(r)) => integer_affinity(r),
        (Aff::Numeric | Aff::Integer | Aff::Real, Val::Text(z, u)) => {
            let (r, number) = sqlite_atof(&z);
            match atoi64(&z) {
                _ if !number => Val::Text(z, u),
                (i, 0) => Val::Int(i),
                _ => integer_affinity(r),
            }
        }
        (Aff::Text, Val::Int(i)) => Val::Text(i.to_string().into_bytes(), utf8),
        (Aff::Text, Val::Real(r)) => {
            let mut z = Vec::new();
            real_text(r, &mut |c| z.push(c));
            Val::Text(z, utf8)
        }
        (_, v) => v,
    }
}

// SQLite 3.26.0: src/vdbemem.c:682-704 (sqlite3VdbeMemNumerify, sqlite3RealSameAsInt)
/// `v` as `sqlite3VdbeMemNumerify` makes it a number: a text or a blob by `sqlite3Atoi64`, else
/// by `sqlite3AtoF` (an integer still when the integer prefix has the real's bits).
fn numerify(v: Val) -> Val {
    match v {
        Val::Text(z, _) | Val::Blob(z, _) => match atoi64(&z) {
            (i, 0) => Val::Int(i),
            (i, rc) => {
                let (r, _) = sqlite_atof(&z);
                if rc == 1 && r.to_bits() == (i as f64).to_bits() {
                    Val::Int(i)
                } else {
                    Val::Real(r)
                }
            }
        },
        v => v,
    }
}

// SQLite 3.26.0: src/vdbemem.c:705-760 (sqlite3VdbeMemCast, sqlite3VdbeMemIntegerify,
// sqlite3VdbeMemRealify), :515-560 (sqlite3VdbeIntValue, sqlite3VdbeRealValue)
/// `v` as SQL's `CAST` to a type of the affinity `aff` makes it (`BLOB`: a cast to a blob).
fn mem_cast(v: Val, aff: Aff) -> Val {
    match (aff, v) {
        (_, Val::Null) => Val::Null,
        (Aff::Blob, v @ Val::Blob(..)) => v,
        (Aff::Blob, v) => match apply_affinity(v, Aff::Text, true) {
            Val::Text(z, u) => Val::Blob(z, u),
            v => v,
        },
        (Aff::Numeric, v) => numerify(v),
        (Aff::Integer, v) => Val::Int(match v {
            Val::Int(i) => i,
            Val::Real(r) => double_to_int64(r),
            Val::Text(z, _) | Val::Blob(z, _) => atoi64(&z).0,
            Val::Null => 0,
        }),
        (Aff::Real, v) => Val::Real(match v {
            Val::Real(r) => r,
            Val::Int(i) => i as f64,
            Val::Text(z, _) | Val::Blob(z, _) => sqlite_atof(&z).0,
            Val::Null => 0.0,
        }),
        (Aff::Text, Val::Blob(z, u)) => Val::Text(z, u),
        (Aff::Text, v) => apply_affinity(v, Aff::Text, true),
    }
}

/// A value of `taxid` or `parent` that the table plan's query reads ([`TaxonomySqlite::table_plan`];
/// NULL beside it as `None`): a text or a blob in its bytes, as the record holds them (in the
/// database's encoding, or in UTF-8 for a default that SQLite's `Mem` holds in UTF-8: [`Val`]).
#[derive(Clone, Debug, PartialEq)]
enum Value {
    Int(i64),
    Real(f64),
    Text(Vec<u8>),
    Blob(Vec<u8>),
}

// SQLite 3.26.0: src/vdbeaux.c:3971-3990 (sqlite3IntFloatCompare: an integer and a real by value,
// exactly), :4180-4260 (sqlite3VdbeRecordCompareWithSkip: numbers before texts before blobs, a
// text or a blob by its bytes under the index's `BINARY`); src/where.c:788-793
// (constructAutomaticIndex: the automatic index's collation is the term's),
// src/whereexpr.c:121-138 (exprCommute: the term `T.parent = D.taxid` takes the collation of
// `D.taxid`), src/select.c:2064-2067 and src/callback.c:204-216 (`D.taxid`, the column of
// `SELECT ?1`, has none: the default `BINARY`), so a `COLLATE` of `parent` is not used
/// A value of the table plan's query as SQLite's comparison tells values equal: an integer (a real
/// of an integer value within 64 bits among them, [`int_of_real`]), another real by its bits (no
/// NaN: a NaN reads as NULL), a text or a blob by its bytes.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum SeekKey {
    Int(i64),
    Real(u64),
    Text(Box<[u8]>),
    Blob(Box<[u8]>),
}

/// What the query seeks in an index of NCBI's form ([`TaxonomySqlite::scan`]): the order of an
/// index key's first column against it in the seek and in the end test, `None` for a record that
/// SQLite finds corrupt.
trait Sought {
    fn seek_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError>;
    fn end_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError>;
}

impl Sought for i64 {
    #[inline(always)]
    fn seek_order<R: ReadAt + ?Sized>(
        &self,
        _: &TaxonomySqlite<'_, R>,
        _: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        Ok(key.seek_order(*self))
    }

    #[inline(always)]
    fn end_order<R: ReadAt + ?Sized>(
        &self,
        _: &TaxonomySqlite<'_, R>,
        _: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        Ok(key.record_order(*self))
    }
}

// SQLite 3.26.0: src/vdbeaux.c:4142-4345 (sqlite3VdbeRecordCompareWithSkip), :4421-4500
// (vdbeRecordCompareString: the seek of a text takes the first byte for the header size and the
// varint after it for the serial type)
/// A key that may be no integer (a `taxid` of a table where it is not the rowid).
impl Sought for SeekKey {
    fn seek_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        match self {
            SeekKey::Int(x) => Ok(key.seek_order(*x)),
            SeekKey::Text(_) => {
                // SQLite keeps this serial type in an `int`: from 2^31 on it is below 12
                match varint32_padded(&key.head[1..]).0 {
                    0x8000_0000.. => Ok(Some(Ordering::Less)),
                    t => self.bytes_order(db, pl, t, u64::from(key.head[0])),
                }
            }
            _ => self.end_order(db, pl, key),
        }
    }

    fn end_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        let (hsize, n) = varint32_padded(&key.head);
        let hsize = u64::from(hsize);
        match self {
            SeekKey::Int(x) => Ok(key.record_order(*x)),
            _ if hsize > pl.size => Ok(None),
            SeekKey::Real(x) => {
                let first = key.value(key.head[n], hsize);
                Ok(Some(first.cmp_real(f64::from_bits(*x))))
            }
            _ => self.bytes_order(db, pl, varint32_padded(&key.head[n..]).0, hsize),
        }
    }
}

/// A key sought in an index or a primary key of this form.
struct RowKey<'a>(&'a SeekKey, KeyForm);

impl RowKey<'_> {
    fn directed(&self, order: Option<Ordering>) -> Option<Ordering> {
        order.map(|o| if self.1.desc { o.reverse() } else { o })
    }
}

impl Sought for RowKey<'_> {
    fn seek_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        if self.1.many {
            return self.end_order(db, pl, key);
        }
        Ok(self.directed(self.0.seek_order(db, pl, key)?))
    }

    fn end_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        key: &Key,
    ) -> Result<Option<Ordering>, ReadError> {
        Ok(self.directed(self.0.end_order(db, pl, key)?))
    }
}

impl SeekKey {
    /// The order against a text or a blob of the first column of the record `pl`, of serial type `t`
    /// at offset `at`: numbers before texts, before blobs, each of these by its bytes; `None` for
    /// one that ends past the record.
    fn bytes_order<R: ReadAt + ?Sized>(
        &self,
        db: &TaxonomySqlite<'_, R>,
        pl: &Payload,
        t: u32,
        at: u64,
    ) -> Result<Option<Ordering>, ReadError> {
        let (text, want) = match self {
            SeekKey::Text(v) => (true, v),
            SeekKey::Blob(v) => (false, v),
            _ => return Ok(None),
        };
        if t < 12 || (t % 2 == 1) != text {
            let above = text && t >= 12;
            return Ok(Some(if above {
                Ordering::Greater
            } else {
                Ordering::Less
            }));
        }
        let len = u64::from(t - 12) / 2;
        if at + len > pl.size {
            return Ok(None);
        }
        let mut v = Vec::new();
        if pl.size <= pl.local {
            v.resize(len as usize, 0);
            copy_at(&mut v, &pl.page, pl.start as u64 + at);
        } else {
            db.read_payload(&mut pl.clone(), at, len, &mut |b| v.extend_from_slice(b))?;
        }
        Ok(Some(v.as_slice().cmp(want)))
    }
}

impl Value {
    /// The value of a column's default ([`column_default`]) in a database in `enc`.
    fn of_default(v: &Val, enc: Enc) -> Option<Value> {
        let bytes = |z: &[u8], utf8: bool| {
            if utf8 {
                z.to_vec()
            } else {
                encoded(enc, &String::from_utf8_lossy(z))
            }
        };
        match v {
            Val::Null => None,
            Val::Int(i) => Some(Value::Int(*i)),
            Val::Real(r) => Some(Value::Real(*r)),
            Val::Text(z, utf8) => Some(Value::Text(bytes(z, *utf8))),
            Val::Blob(z, utf8) => Some(Value::Blob(bytes(z, *utf8))),
        }
    }

    /// The value as SQLite compares it ([`SeekKey`]).
    fn key(self) -> SeekKey {
        match self {
            Value::Int(i) => SeekKey::Int(i),
            Value::Real(r) => int_of_real(r).map_or(SeekKey::Real(r.to_bits()), SeekKey::Int),
            Value::Text(z) => SeekKey::Text(z.into()),
            Value::Blob(z) => SeekKey::Blob(z.into()),
        }
    }
}

// SQLite 3.26.0: src/util.c:384-410 (sqlite3AtoF, and so sqlite3Atoi64: in UTF-16 `incr` 2, the
// text ending at the first unit whose high byte is not 0, which sets `nonNum`), src/vdbe.c:2680-2687
// and src/vdbemem.c:1126-1131 (OP_Column puts a 0 byte after the text it reads, on the page or
// over overflow pages; src/vdbemem.c:261-268 keeps it in a copy)
/// The bytes of the text `z` of a database in `enc` that `sqlite3AtoF` and `sqlite3Atoi64` read as
/// they read a text in UTF-8: in UTF-16 the low bytes of its units up to the first unit whose high
/// byte is not 0, and whether there is such a unit, which makes the text not a number to
/// `sqlite3AtoF`. A last odd byte is no unit in little-endian; in big-endian it is the high byte
/// of a unit whose low byte, past the text, is 0 ('96' and a 0 byte read as "96\0", not a number).
fn narrow(z: &[u8], enc: Enc) -> (Cow<'_, [u8]>, bool) {
    let lo = match enc {
        Enc::Utf8 => return (Cow::Borrowed(z), false),
        Enc::Utf16Le => 0,
        Enc::Utf16Be => 1,
    };
    let mut out = Vec::with_capacity(z.len() / 2);
    let mut units = z.chunks_exact(2);
    for u in &mut units {
        if u[1 - lo] != 0 {
            return (Cow::Owned(out), true);
        }
        out.push(u[lo]);
    }
    // In big-endian a last odd byte is the high byte of a unit whose low byte is the 0 after the
    // text.
    match units.remainder() {
        [0] if lo == 1 => out.push(0),
        [_] if lo == 1 => return (Cow::Owned(out), true),
        _ => {}
    }
    (Cow::Owned(out), false)
}

// SQLite 3.26.0: src/vdbeapi.c:192-194, :1065-1069 (sqlite3_value_int, sqlite3_column_int: the
// 64-bit value converted to a C int)
/// The low 32 bits of `i`, which NCBI's `sqlite3_column_int` gives of the 64-bit integer of a
/// result: NCBI's own Int4 truncation, the one place where this reader takes 32 of 64 bits.
fn low_32(i: i64) -> i32 {
    i as i32
}

// SQLite 3.26.0: src/vdbemem.c:548-566 (memIntValue, sqlite3VdbeIntValue), src/vdbeapi.c
// (sqlite3_column_int: the low 32 bits)
/// What NCBI's `sqlite3_column_int` gives for a result `v` of the query in a database in `enc`:
/// the low 32 bits ([`low_32`]) of the integer, of a real's `doubleToInt64`, of the integer that a
/// text or a blob starts with ([`atoi64`], 0 for none).
fn column_int(v: &Value, enc: Enc) -> i32 {
    low_32(match v {
        Value::Int(i) => *i,
        Value::Real(r) => double_to_int64(*r),
        Value::Text(z) | Value::Blob(z) => atoi64(&narrow(z, enc).0).0,
    })
}

// SQLite 3.26.0: src/wherecode.c:744-757 (codeAllEqualityTerms: the affinity of the seek key is
// the index column's, BLOB where sqlite3CompareAffinity of the CTE's column, which has none, and
// the column `parent` is BLOB; a NULL key seeks nothing), src/select.c:2054-2064 (the CTE's
// column of `SELECT ?1` has no affinity), src/vdbe.c:277-345 (applyNumericAffinity,
// applyAffinity)
/// The key by which the query seeks the children of a result `v` (`taxid` of a row) in the
/// automatic index, in a database in `enc`, the affinity of `parent` being `aff`: under a numeric
/// affinity a text that is all a number is that number ([`apply_affinity`]); a blob, and every
/// value under `TEXT` or `BLOB`, as it is.
fn seek_key(v: Value, aff: Aff, enc: Enc) -> SeekKey {
    let Value::Text(z) = v else {
        return v.key();
    };
    if aff < Aff::Numeric {
        return Value::Text(z).key();
    }
    let number = {
        let (n, non_num) = narrow(&z, enc);
        let (r, number) = sqlite_atof(&n);
        (number && !non_num).then(|| match atoi64(&n) {
            (i, 0) => SeekKey::Int(i),
            _ => Value::Real(r).key(),
        })
    };
    number.unwrap_or_else(|| Value::Text(z).key())
}

/// The expression of a column's `DEFAULT` as far as [`value_from_expr`] reads it; parentheses
/// are not kept (SQLite's parser drops them).
#[derive(Clone, Debug, PartialEq)]
enum Expr {
    /// An integer literal of 32 bits (`EP_IntValue`).
    Int32(i32),
    /// Another integer literal or a real literal: its text.
    Number(Vec<u8>),
    /// A string, dequoted.
    Str(Vec<u8>),
    /// A blob literal: its hexadecimal digits.
    Blob(Vec<u8>),
    Null,
    /// `TRUE` or `FALSE` (`TK_TRUEFALSE`).
    Bool(bool),
    /// A unary `+` of an expression (`TK_UPLUS`), which keeps a `-` before it from being read
    /// with a literal after it.
    Plus(Box<Expr>),
    Minus(Box<Expr>),
    /// A `CAST` of an expression to a type: the expression and the type's text.
    Cast(Box<Expr>, Vec<u8>),
    /// Anything else (an operator, a function, a column name, ...): no value.
    Other,
}

// SQLite 3.26.0: src/vdbemem.c:1422-1550 (valueFromExpr), src/update.c:61-80
// (sqlite3ColumnDefault)
/// The value of the default `e` of a column of affinity `aff` as `sqlite3ValueFromExpr` makes it
/// in a database in UTF-8 (`utf8`) or UTF-16; `None` for an expression of no value.
fn value_from_expr(e: &Expr, utf8: bool, aff: Aff) -> Option<Val> {
    let literal = |e: &Expr, neg: bool| {
        let v = match e {
            Expr::Int32(i) => Val::Int(i64::from(*i) * if neg { -1 } else { 1 }),
            Expr::Number(t) | Expr::Str(t) => {
                Val::Text([if neg { &b"-"[..] } else { b"" }, t].concat(), true)
            }
            _ => Val::Null,
        };
        let a = match e {
            Expr::Int32(_) | Expr::Number(_) if aff == Aff::Blob => Aff::Numeric,
            _ => aff,
        };
        match apply_affinity(v, a, true) {
            Val::Text(z, _) => Val::Text(z, utf8),
            v => v,
        }
    };
    match e {
        Expr::Plus(inner) => value_from_expr(inner, utf8, aff),
        Expr::Cast(inner, ty) => {
            let a = affinity_type(&dequote(ty));
            let v = value_from_expr(inner, utf8, a)?;
            Some(apply_affinity(mem_cast(v, a), aff, true))
        }
        Expr::Minus(inner) if matches!(**inner, Expr::Int32(_) | Expr::Number(_)) => {
            Some(literal(inner, true))
        }
        Expr::Int32(_) | Expr::Number(_) | Expr::Str(_) => Some(literal(e, false)),
        Expr::Minus(inner) => {
            let v = match numerify(value_from_expr(inner, utf8, aff)?) {
                Val::Real(r) => Val::Real(-r),
                Val::Int(i64::MIN) => Val::Real(-(i64::MIN as f64)),
                Val::Int(i) => Val::Int(-i),
                v => v,
            };
            Some(apply_affinity(v, aff, utf8))
        }
        Expr::Null => Some(Val::Null),
        Expr::Blob(hex) => Some(Val::Blob(
            hex.chunks_exact(2)
                .map(|h| {
                    let d = |c: u8| (c as char).to_digit(16).unwrap_or(0) as u8;
                    d(h[0]) << 4 | d(h[1])
                })
                .collect(),
            true,
        )),
        Expr::Bool(b) => Some(Val::Int(i64::from(*b))),
        Expr::Other => None,
    }
}

/// A column's default value as `OP_Column` gives it for a record whose header ends before the
/// column ([`TaxonomySqlite::int_key`]): what a text or a blob holds is only its length, in the
/// bytes of the record.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Dflt {
    Null,
    Int(i64),
    Real(f64),
    Text(u64),
    Blob(u64),
}

impl Dflt {
    /// The default of value `v` (`None`: no value, which reads as NULL).
    fn of(v: Option<&Val>) -> Dflt {
        match v {
            None | Some(Val::Null) => Dflt::Null,
            Some(Val::Int(i)) => Dflt::Int(*i),
            Some(Val::Real(r)) => Dflt::Real(*r),
            Some(Val::Text(z, utf8)) => Dflt::Text(mem_len(z, *utf8)),
            Some(Val::Blob(z, utf8)) => Dflt::Blob(mem_len(z, *utf8)),
        }
    }

    /// The default as it can equal an integer taxid ([`int_of_real`]).
    fn int_key(self) -> Option<i64> {
        match self {
            Dflt::Int(i) => Some(i),
            Dflt::Real(r) => int_of_real(r),
            _ => None,
        }
    }

    // SQLite 3.26.0: src/vdbeaux.c:3339-3386 (sqlite3VdbeSerialType)
    /// The serial type and the length of the value in a record that `OP_MakeRecord` writes.
    fn serial(self) -> (u64, u64) {
        match self {
            Dflt::Null => (0, 0),
            Dflt::Int(i) => int_serial(i),
            Dflt::Real(_) => (7, 8),
            Dflt::Text(n) => (n * 2 + 13, n),
            Dflt::Blob(n) => (n * 2 + 12, n),
        }
    }
}

// SQLite 3.26.0: parse.y `ccons ::= CONSTRAINT nm | DEFAULT ... | NULL onconf | NOT NULL onconf
// | PRIMARY KEY ... | UNIQUE onconf | CHECK LP expr RP | REFERENCES nm eidlist_opt refargs |
// defer_subclause | COLLATE ids`, `defer_subclause ::= NOT DEFERRABLE ... | DEFERRABLE ...`
/// The words that start a column constraint, which end the column's declared type.
const CONS_WORDS: [&[u8]; 10] = [
    b"constraint",
    b"default",
    b"null",
    b"not",
    b"primary",
    b"unique",
    b"check",
    b"references",
    b"collate",
    b"deferrable",
];

/// The kind of a token of a definition's text ([`def_tokens`]), as SQLite's tokenizer tells them
/// apart as far as a default needs it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Tk {
    Word,
    /// A name in `"`, `` ` `` or `[]` (`TK_ID`).
    Quoted,
    /// A string in `'` (`TK_STRING`).
    Str,
    Int,
    Float,
    /// `x'...'`.
    Blob,
    /// Any other character, or a token that SQLite's tokenizer finds illegal (0).
    Punct(u8),
}

// SQLite 3.26.0: src/tokenize.c:270-560 (sqlite3GetToken; aiClass: 0x0b starts no white space
// but goes on a run of it)
/// The tokens of the UTF-8 text `z` of a definition, white space and comments skipped: each
/// with its kind and its place in `z`.
fn def_tokens(z: &[u8]) -> Vec<(Tk, usize, usize)> {
    let at = |i: usize| z.get(i).copied().unwrap_or(0);
    let id_char = |c: u8| c.is_ascii_alphanumeric() || c == b'_' || c == b'$' || c >= 0x80;
    let mut out = Vec::new();
    let mut i = 0;
    while i < z.len() {
        let c = z[i];
        let start = i;
        let tk = match c {
            b'\t' | b'\n' | 0x0c | b'\r' | b' ' => {
                while i < z.len() && sqlite_space(z[i]) {
                    i += 1;
                }
                continue;
            }
            b'-' if at(i + 1) == b'-' => {
                while i < z.len() && z[i] != b'\n' {
                    i += 1;
                }
                continue;
            }
            b'/' if at(i + 1) == b'*' => {
                i += 2;
                while i < z.len() && !(z[i - 1] == b'*' && z[i] == b'/' && i > start + 2) {
                    i += 1;
                }
                i += 1;
                continue;
            }
            b'\'' | b'"' | b'`' => {
                i += 1;
                loop {
                    match z.get(i) {
                        None => break Tk::Punct(0),
                        Some(&q) if q == c && at(i + 1) == c => i += 2,
                        Some(&q) if q == c => {
                            i += 1;
                            break if c == b'\'' { Tk::Str } else { Tk::Quoted };
                        }
                        Some(_) => i += 1,
                    }
                }
            }
            b'[' => {
                while i < z.len() && z[i] != b']' {
                    i += 1;
                }
                if i < z.len() {
                    i += 1;
                    Tk::Quoted
                } else {
                    Tk::Punct(0)
                }
            }
            b'x' | b'X' if at(i + 1) == b'\'' => {
                i += 2;
                while at(i).is_ascii_hexdigit() {
                    i += 1;
                }
                let good = at(i) == b'\'' && (i - start) % 2 == 0;
                while i < z.len() && z[i] != b'\'' {
                    i += 1;
                }
                i = (i + 1).min(z.len());
                if good {
                    Tk::Blob
                } else {
                    Tk::Punct(0)
                }
            }
            b'0'..=b'9' | b'.' if c != b'.' || at(i + 1).is_ascii_digit() => {
                let mut tk = Tk::Int;
                if c == b'0' && matches!(at(i + 1), b'x' | b'X') && at(i + 2).is_ascii_hexdigit() {
                    // a hexadecimal integer ends at its last digit, whatever follows
                    i += 3;
                    while at(i).is_ascii_hexdigit() {
                        i += 1;
                    }
                    out.push((tk, start, i));
                    continue;
                } else {
                    while at(i).is_ascii_digit() {
                        i += 1;
                    }
                    if at(i) == b'.' {
                        i += 1;
                        while at(i).is_ascii_digit() {
                            i += 1;
                        }
                        tk = Tk::Float;
                    }
                    if matches!(at(i), b'e' | b'E')
                        && (at(i + 1).is_ascii_digit()
                            || (matches!(at(i + 1), b'+' | b'-') && at(i + 2).is_ascii_digit()))
                    {
                        i += 2;
                        while at(i).is_ascii_digit() {
                            i += 1;
                        }
                        tk = Tk::Float;
                    }
                }
                while i < z.len() && id_char(z[i]) {
                    tk = Tk::Punct(0);
                    i += 1;
                }
                tk
            }
            _ if c.is_ascii_alphabetic() || c == b'_' || c >= 0x80 => {
                while i < z.len() && id_char(z[i]) {
                    i += 1;
                }
                Tk::Word
            }
            _ => {
                i += 1;
                Tk::Punct(c)
            }
        };
        out.push((tk, start, i));
    }
    out
}

// SQLite 3.26.0: parse.y `ccons ::= COLLATE ids`, `tcons ::= PRIMARY KEY LP sortlist autoinc RP
// onconf`; src/build.c:1454-1480 (the last `COLLATE` of a column wins; the outermost of a term)
/// The names after the last `COLLATE` in the text `def` of a definition of a table's list, as
/// written, the quotes taken off: one of a column's definition, or one for each term of the list of
/// its constraint `PRIMARY KEY` (`key`).
fn def_collations(def: &[u8], key: bool) -> Vec<Option<Vec<u8>>> {
    let mut out = vec![None];
    let (mut depth, mut collate, mut list) = (0u32, false, !key);
    for (tk, from, to) in def_tokens(def) {
        let text = &def[from..to];
        let name = matches!(tk, Tk::Word | Tk::Quoted | Tk::Str);
        if std::mem::take(&mut collate) && name {
            out.pop();
            out.push(Some(dequote(text)));
            continue;
        }
        let word = |w: &[u8]| tk == Tk::Word && text.eq_ignore_ascii_case(w);
        match tk {
            Tk::Punct(b'(') => depth += 1,
            Tk::Punct(b')') => {
                depth = depth.saturating_sub(1);
                if key && list && depth == 0 {
                    break;
                }
            }
            Tk::Punct(b',') if key && list && depth == 1 => out.push(None),
            _ if word(b"primary") && depth == 0 => list = true,
            _ => collate = word(b"collate") && list && (depth > 0) == key,
        }
    }
    out
}

/// Whether the first term of the list of the constraint `PRIMARY KEY` in `def` is `DESC`, its last
/// word.
fn first_term_desc(def: &[u8]) -> bool {
    let (mut depth, mut desc) = (0u32, false);
    for (tk, from, to) in def_tokens(def) {
        match tk {
            Tk::Punct(b'(') => depth += 1,
            Tk::Punct(b',' | b')') if depth == 1 => break,
            Tk::Punct(b')') => depth = depth.saturating_sub(1),
            _ => {}
        }
        desc = depth == 1 && tk == Tk::Word && def[from..to].eq_ignore_ascii_case(b"desc");
    }
    desc
}

/// A statement that SQLite's parser stack does not hold ("parser stack overflow").
#[derive(Debug)]
struct TooDeep;

/// A reader of the expression of a `DEFAULT` over the tokens of its definition
/// ([`column_default`]).
struct DefaultReader<'a> {
    z: &'a [u8],
    toks: &'a [(Tk, usize, usize)],
    at: usize,
    /// The entries of SQLite's parser stack that the open `(`, signs and `CAST(` hold
    /// ([`DEFAULT_STACK`]).
    open: u32,
    /// An expression needed more than that stack has: it is read no further.
    deep: bool,
}

// SQLite 3.26.0: tool/lempar.c (YYSTACKDEPTH 100: "parser stack overflow"); measured with the
// 3.26.0 amalgamation on 18 nesting forms (t42/h/par.c of RL4's tax-sqlite-index-defs)
/// The entries of SQLite's parser stack left for the `DEFAULT` of a table's first column; one of
/// a later column has 2 less. A `(` or a sign holds 1, a `CAST(` 2; on top of them the words read
/// last push 1, a `)` 2, the end of a `CAST` 4 (its type's lengths more), a function 5.
const DEFAULT_STACK: u32 = 94;

impl DefaultReader<'_> {
    fn peek(&self, k: usize) -> Option<(Tk, &[u8])> {
        self.toks
            .get(self.at + k)
            .map(|&(tk, s, e)| (tk, &self.z[s..e]))
    }

    fn next(&mut self) -> Option<(Tk, Vec<u8>)> {
        let t = self.peek(0).map(|(tk, s)| (tk, s.to_vec()));
        self.at += 1;
        t
    }

    /// Whether SQLite's parser stack holds `push` more entries; past it the reader is at its end.
    fn fits(&mut self, push: u32) -> bool {
        if self.open + push > DEFAULT_STACK {
            self.deep = true;
            self.at = self.toks.len();
        }
        !self.deep
    }

    /// [`Self::unary`] inside `n` more entries of the stack.
    fn inside(&mut self, n: u32) -> Expr {
        self.open += n;
        let e = if self.fits(1) {
            self.unary()
        } else {
            Expr::Other
        };
        self.open -= n;
        e
    }

    fn word(t: &Option<(Tk, &[u8])>, w: &[u8]) -> bool {
        matches!(t, Some((Tk::Word, s)) if s.eq_ignore_ascii_case(w))
    }

    // parse.y `ccons ::= DEFAULT scanpt term scanpt | DEFAULT LP expr RP | DEFAULT PLUS term
    // scanpt | DEFAULT MINUS term scanpt | DEFAULT scanpt id` (id: a string, TRUE and FALSE
    // their value; src/expr.c sqlite3ExprIdToTrueFalse)
    /// The expression after `DEFAULT`. A `-` or `+` before a name, which SQLite's parser refuses,
    /// is read as before a term.
    fn default(&mut self) -> Expr {
        match self.next() {
            Some((Tk::Punct(b'('), _)) => self.paren(),
            Some((Tk::Punct(b'+'), _)) => self.term(),
            Some((Tk::Punct(b'-'), _)) => Expr::Minus(Box::new(self.term())),
            Some(t) => self.leaf(t, true),
            None => Expr::Other,
        }
    }

    fn term(&mut self) -> Expr {
        match self.next() {
            Some(t) => self.leaf(t, true),
            None => Expr::Other,
        }
    }

    // SQLite 3.26.0: src/expr.c:745-765 (sqlite3ExprAlloc: EP_IntValue by sqlite3GetInt32),
    // parse.y tokenExpr (a token that starts with a quote is dequoted), `term ::= CTIME_KW`
    /// A literal or a name `t`; a name is a string where `id` (`DEFAULT id`), else a column of no
    /// value as a default (SQLite's load refuses it: not constant).
    fn leaf(&self, (tk, s): (Tk, Vec<u8>), id: bool) -> Expr {
        match tk {
            Tk::Int => get_int32(&s).map_or(Expr::Number(s), Expr::Int32),
            Tk::Float => Expr::Number(s),
            Tk::Str => Expr::Str(dequote(&s)),
            Tk::Blob => Expr::Blob(s[2..s.len() - 1].to_vec()),
            Tk::Word if s.eq_ignore_ascii_case(b"null") => Expr::Null,
            Tk::Word
                if [&b"current_date"[..], b"current_time", b"current_timestamp"]
                    .iter()
                    .any(|w| s.eq_ignore_ascii_case(w)) =>
            {
                Expr::Other
            }
            Tk::Word | Tk::Quoted => {
                let name = dequote(&s);
                if name.eq_ignore_ascii_case(b"true") || name.eq_ignore_ascii_case(b"false") {
                    Expr::Bool(name.eq_ignore_ascii_case(b"true"))
                } else if id {
                    Expr::Str(name)
                } else {
                    Expr::Other
                }
            }
            Tk::Punct(_) => Expr::Other,
        }
    }

    /// The rest of `( expr )` after its `(`: the expression when `)` follows it, else no value
    /// (an operator), read to the matching `)`.
    fn paren(&mut self) -> Expr {
        let e = self.inside(1);
        if matches!(self.peek(0), Some((Tk::Punct(b')'), _))) {
            self.fits(3);
            self.at += 1;
            return e;
        }
        self.close(1);
        Expr::Other
    }

    /// Skip to after the `)` that closes `depth` parentheses.
    fn close(&mut self, mut depth: u32) {
        while depth > 0 {
            match self.next() {
                Some((Tk::Punct(b'('), _)) => depth += 1,
                Some((Tk::Punct(b')'), _)) => depth -= 1,
                Some(_) => {}
                None => return,
            }
        }
    }

    // parse.y `expr ::= PLUS|MINUS expr [BITNOT]` (above every binary operator),
    // `expr ::= LP expr RP`, `expr ::= CAST LP expr AS typetoken RP`, `expr ::= id LP ...`
    /// A primary expression with its unary `+` and `-`.
    fn unary(&mut self) -> Expr {
        let open = matches!(self.peek(1), Some((Tk::Punct(b'('), _)));
        let cast = Self::word(&self.peek(0), b"cast") && open;
        let Some(t) = self.next() else {
            return Expr::Other;
        };
        match t {
            (Tk::Punct(b'+'), _) => Expr::Plus(Box::new(self.inside(1))),
            (Tk::Punct(b'-'), _) => Expr::Minus(Box::new(self.inside(1))),
            (Tk::Punct(b'('), _) => self.paren(),
            _ if cast => {
                self.at += 1;
                let e = self.inside(2);
                if !Self::word(&self.peek(0), b"as") {
                    self.close(1);
                    return Expr::Other;
                }
                self.at += 1;
                let from = self.toks.get(self.at).map(|t| t.1);
                let mut to = None;
                let mut depth = 1;
                // `CAST LP expr AS typename RP`, or `LP signed COMMA signed RP` after the name
                let mut push = 6;
                while let Some(&(tk, _, end)) = self.toks.get(self.at) {
                    self.at += 1;
                    match tk {
                        Tk::Punct(b'(') => {
                            depth += 1;
                            push = push.max(8);
                        }
                        Tk::Punct(b')') => depth -= 1,
                        Tk::Punct(b',') => push = 10,
                        _ => {}
                    }
                    if depth == 0 {
                        break;
                    }
                    to = Some(end);
                }
                self.fits(push);
                let ty = match (from, to) {
                    (Some(f), Some(t)) => self.z[f..t].to_vec(),
                    _ => Vec::new(),
                };
                Expr::Cast(Box::new(e), ty)
            }
            (Tk::Word, _) if open => {
                self.fits(5);
                self.at += 1;
                self.close(1);
                Expr::Other
            }
            t => self.leaf(t, false),
        }
    }
}

/// Of the tokens `toks` of a column's definition `def`: the first one after the declared type, and
/// where the text of the type ends (`None`: no type).
fn type_end(def: &[u8], toks: &[(Tk, usize, usize)]) -> (usize, Option<usize>) {
    let mut k = 1;
    let mut depth = 0u32;
    let mut end = None;
    while let Some(&(tk, from, to)) = toks.get(k) {
        let word = |w: &&[u8]| tk == Tk::Word && def[from..to].eq_ignore_ascii_case(w);
        if depth == 0 && CONS_WORDS.iter().any(word) {
            break;
        }
        match tk {
            Tk::Punct(b'(') => depth += 1,
            Tk::Punct(b')') => depth = depth.saturating_sub(1),
            _ => {}
        }
        end = Some(to);
        k += 1;
    }
    (k, end)
}

// SQLite 3.26.0: src/build.c:1086-1124 (sqlite3AddColumn: no type is BLOB, else the type's text
// from its first token to the end of its last, dequoted), src/build.c:1278-1310
// (sqlite3AddDefaultValue: the last DEFAULT counts)
/// The affinity of a column ([`affinity_type`] of its declared type, `BLOB` without one) and its
/// default value (`None`: none, which reads as NULL) from the UTF-8 text `def` of its definition
/// (its name to the end of its constraints), in a database in UTF-8 (`utf8`) or UTF-16. A
/// `DEFAULT` of words that SQLite's parser refuses, or of an expression that its load refuses as
/// not constant (a column's name, a subquery), is read as far as it goes (module docs, "Not
/// reproduced"). `Err` for one that SQLite's parser stack does not hold ([`DEFAULT_STACK`]), where
/// `first` tells the table's first column.
fn column_default(def: &[u8], utf8: bool, first: bool) -> Result<(Aff, Option<Val>), TooDeep> {
    let toks = def_tokens(def);
    let (k, ty_end) = type_end(def, &toks);
    let word = |k: usize, w: &[u8]| {
        toks.get(k)
            .is_some_and(|&(tk, s, e)| tk == Tk::Word && def[s..e].eq_ignore_ascii_case(w))
    };
    let aff = match ty_end {
        Some(end) => affinity_type(&dequote(&def[toks[1].1..end])),
        None => Aff::Blob,
    };
    let mut last = None;
    let mut depth = 0u32;
    for j in k..toks.len() {
        match toks[j].0 {
            Tk::Punct(b'(') => depth += 1,
            Tk::Punct(b')') => depth = depth.saturating_sub(1),
            _ if depth == 0 && word(j, b"default") && !word(j - 1, b"set") => last = Some(j),
            _ => {}
        }
    }
    let Some(j) = last else {
        return Ok((aff, None));
    };
    let mut reader = DefaultReader {
        z: def,
        toks: &toks,
        at: j + 1,
        open: if first { 0 } else { 2 },
        deep: false,
    };
    let e = reader.default();
    if reader.deep {
        return Err(TooDeep);
    }
    Ok((aff, value_from_expr(&e, utf8, aff)))
}

/// SQLite file format, section 1.8 "Variable-Length Integers": big-endian, 7 bits
/// per byte, a set high bit means more bytes follow, at most 9 bytes (the ninth
/// carries 8 bits). Bytes past the end of `b` read as zeros; the value and the length.
fn varint_padded(b: &[u8]) -> (u64, usize) {
    let byte = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut v: u64 = 0;
    for i in 0..8 {
        let c = byte(i);
        v = (v << 7) | u64::from(c & 0x7f);
        if c & 0x80 == 0 {
            return (v, i + 1);
        }
    }
    ((v << 8) | u64::from(byte(8)), 9)
}

/// A varint as SQLite reads a record header and the payload size of an index cell: the whole
/// varint, kept in 32 bits (a larger value becomes `u32::MAX`). Bytes past `b` read as zeros.
fn varint32_padded(b: &[u8]) -> (u32, usize) {
    let (v, n) = varint_padded(b);
    (u32::try_from(v).unwrap_or(u32::MAX), n)
}

// SQLite 3.26.0: src/btree.c (btreeParseCellPtr, btreeParseCellPtrIndex)
/// The payload size of a table leaf or index cell as SQLite reads it: 7 bits of each byte (the
/// ninth too), at most 9 bytes, kept in 32 bits (the high bits shifted out).
fn cell_payload_size(b: &[u8; 9]) -> (u32, usize) {
    let mut v: u32 = 0;
    for (i, &c) in b.iter().enumerate() {
        v = (v << 7) | u32::from(c & 0x7f);
        if c & 0x80 == 0 {
            return (v, i + 1);
        }
    }
    (v, 9)
}

fn be_uint(b: &[u8]) -> u64 {
    b.iter().fold(0u64, |a, &c| (a << 8) | u64::from(c))
}

/// A 4-byte big-endian integer of the file format (a page number); `b` holds at least 4 bytes.
fn be_u32(b: &[u8]) -> u32 {
    u32::from_be_bytes([b[0], b[1], b[2], b[3]])
}

fn be_int(b: &[u8]) -> i64 {
    // sign-extend from the first byte
    let mut v: i64 = if b.first().is_some_and(|&c| c & 0x80 != 0) {
        -1
    } else {
        0
    };
    for &c in b {
        v = (v << 8) | i64::from(c);
    }
    v
}

/// Body length of a serial type (section 2.1); the reserved types 10 and 11 have none.
fn serial_len(t: u32) -> u64 {
    match t {
        0 | 8..=11 => 0,
        1..=4 => u64::from(t),
        5 => 6,
        6 | 7 => 8,
        _ => u64::from((t - 12) / 2),
    }
}

/// `N` bytes of `data` from `at`, zeros past its end.
fn bytes_at<const N: usize>(data: &[u8], at: usize) -> [u8; N] {
    let mut out = [0u8; N];
    copy_at(&mut out, data, at as u64);
    out
}

/// Fill `dst` with the bytes of `data` from `at`, zeros past its end.
fn copy_at(dst: &mut [u8], data: &[u8], at: u64) {
    dst.fill(0);
    put(dst, at, 0, data);
}

/// Copy into `dst`, which holds the bytes from offset `dst_at` of a stream, what the piece `b`
/// from offset `pos` of the same stream has of them.
fn put(dst: &mut [u8], dst_at: u64, pos: u64, b: &[u8]) {
    let lo = dst_at.max(pos);
    let hi = (dst_at + dst.len() as u64).min(pos + b.len() as u64);
    if lo < hi {
        dst[(lo - dst_at) as usize..(hi - dst_at) as usize]
            .copy_from_slice(&b[(lo - pos) as usize..(hi - pos) as usize]);
    }
}

/// `s` in the database encoding.
fn encoded(enc: Enc, s: &str) -> Vec<u8> {
    match enc {
        Enc::Utf8 => s.as_bytes().to_vec(),
        Enc::Utf16Le => s.encode_utf16().flat_map(u16::to_le_bytes).collect(),
        Enc::Utf16Be => s.encode_utf16().flat_map(u16::to_be_bytes).collect(),
    }
}

impl Small {
    fn new() -> Small {
        Small {
            buf: [0; 56],
            len: 0,
            over: false,
        }
    }

    fn push(&mut self, b: &[u8]) {
        if self.over || self.len + b.len() > self.buf.len() {
            self.over = true;
            return;
        }
        self.buf[self.len..self.len + b.len()].copy_from_slice(b);
        self.len += b.len();
    }

    /// A text column of serial type `t` whose bytes are `want`.
    fn is_text(&self, t: u32, want: &[u8]) -> bool {
        t >= 13 && t % 2 == 1 && !self.over && &self.buf[..self.len] == want
    }

    /// The value of an integer column of serial type `t`.
    fn int(&self, t: u32) -> Option<i64> {
        match t {
            1..=6 if !self.over => Some(be_int(&self.buf[..self.len])),
            8 => Some(0),
            9 => Some(1),
            _ => None,
        }
    }
}

// SQLite 3.26.0: src/prepare.c:77-131 (sqlite3InitCallback), src/build.c:773-785
// (sqlite3TwoPartName), :887-891 and :946-952 (sqlite3StartTable), :3200-3260
// (sqlite3CreateIndex), src/build.c:2224 (sqlite3CreateView), src/vtab.c:334
// (sqlite3VtabBeginParse), src/tokenize.c:276-325 and :501-511 (sqlite3GetToken), src/util.c:240-270
// (sqlite3Dequote)
/// The first words of the `sql` of a `sqlite_master` row whose text starts with `create ` (any
/// case, then a space), which SQLite's schema load parses, fed the units of the text
/// ([`SchemaText`]): what the statement makes and its name, up to the token after the name. A
/// table, a view or a virtual table made on page 1 while the schema loads is taken for
/// `sqlite_master` itself, which is already there, so the load fails ("table ... already exists");
/// with `IF NOT EXISTS` the statement makes nothing there ([`CreateWords::page_1`]). The name is
/// the token after `TABLE`, `VIEW` or `INDEX` and `IF NOT EXISTS`: a word, or a text in `"`, `'`,
/// `` ` `` or `[ ]` with its quotes taken off (a doubled quote inside is one); a `.` after it makes
/// a two-part name, which fails the load of the schema (SQLite's "corrupt database"), but for a
/// table on page 1, whose name SQLite does not read. The text is read as SQLite's tokenizer reads
/// it, up to the token after the name: white space (of which a vertical tab can continue a run but
/// not start one), `--` and `/* */` comments between the words, keywords in any case, and a word
/// followed by a digit, a `$` or a character outside ASCII being a name. A word where a keyword
/// must come, a missing name or a text that ends before it is a syntax error, which fails the load
/// on every page. Of an index's statement the words after the name are read on to the end of the
/// statement ([`Tail`]): `ON`, the table's name, the list of columns in parentheses, then `WHERE`
/// or the end of the statement (the end of the text, a NUL or a `;`). Which keywords SQLite refuses
/// as a name, the words after a table's name, and the expressions of an index's columns are not
/// read (module docs, "Not reproduced").
struct CreateWords {
    enc: Enc,
    /// Characters of `create ` matched so far.
    prefix: usize,
    lex: Lex,
    /// The word being read, in lower case, as far as a keyword of [`CreateWords::end_word`] reaches.
    word: [u8; 9],
    word_len: usize,
    /// The word holds only the characters of a keyword (letters and `_`).
    keyword: bool,
    step: Step,
    /// The name of what the statement makes, as [`SchemaText::name_byte`] gives it.
    name: Vec<u8>,
    /// Of an index's statement: where the words after its name are.
    tail: Tail,
    /// The token being read in the tail, as [`SchemaText::name_byte`] gives it.
    tok: Vec<u8>,
    /// The name of the index's table, once read; of the statement of a virtual table named
    /// `TaxidInfo`, that of its module, in the case it is written in.
    on: Option<Vec<u8>>,
    /// The index's columns read so far are NCBI's, `parent` then `taxid` (each with or without a
    /// `COLLATE`).
    ncbi: bool,
    /// The index's first column is `parent`, in either order.
    parent_first: bool,
    /// The collations of the outermost `COLLATE` of the index's first two columns, where each is
    /// a name ([`Term::coll`]).
    coll: [Option<Coll>; 2],
    /// The index's columns, up to [`MAX_COLUMNS`]: the name of each that is a name, and the
    /// collation of its outermost `COLLATE`; `term` is the name of the column being read.
    columns: Vec<(Option<Vec<u8>>, Option<Coll>)>,
    term: Vec<u8>,
    /// The index is made `UNIQUE`.
    unique: bool,
    /// Of the statement of a table named `TaxidInfo`: where the words after its name are.
    table: TableTail,
    /// The columns of that table read so far.
    cols: TableCols,
    /// The text of the table's definition being read (UTF-8, [`SchemaText::text_byte`]), from
    /// after the `(` or `,` before it to the unit read last.
    def: Vec<u8>,
    /// The affinity and the default value of each column read so far, by place
    /// ([`column_default`]).
    values: Vec<(Aff, Option<Val>)>,
    /// The name ([`SchemaText::name_byte`]) of each column read so far, by place, up to
    /// [`MAX_COLUMNS`], with whether its declared type is `INTEGER` (once its definition is read).
    names: Vec<(Vec<u8>, bool)>,
    /// The first word of each term of the list of the table's constraint `PRIMARY KEY`, as
    /// [`SchemaText::name_byte`] gives it, up to [`MAX_COLUMNS`].
    pk_terms: Vec<Vec<u8>>,
    /// The name of the last `COLLATE` of each of those terms, and of the definition of each column,
    /// by place ([`def_collations`]).
    pk_colls: Vec<Option<Vec<u8>>>,
    own_colls: Vec<Option<Vec<u8>>>,
    /// The first of those terms is `DESC` ([`first_term_desc`]).
    pk_desc: bool,
    /// The estimate of the size of each column, by place ([`column_size`]).
    sizes: Vec<u32>,
    /// The table is made `WITHOUT ROWID`.
    without_rowid: bool,
    /// A `DEFAULT` of the table's list is deeper than SQLite's parser stack ([`DEFAULT_STACK`]).
    deep: bool,
    /// Of an index's column read as a name: what is open around it ([`Column`]), at most
    /// [`INDEX_STACK`] entries.
    frames: Vec<Frame>,
    /// White space or a comment came after the last token of the tail ([`Prob`]).
    gap: bool,
}

// SQLite 3.26.0: parse.y `create_table_args ::= LP columnlist conslist_opt RP table_options`,
// `columnname ::= nm typetoken`, `typename ::= ids | typename ids`, `ccons ::= PRIMARY KEY
// sortorder onconf autoinc`, `tcons ::= PRIMARY KEY LP sortlist autoinc RP onconf`,
// `table_options ::= WITHOUT nm`; src/build.c:1086-1124 (sqlite3AddColumn: the declared type is
// the text of its tokens, dequoted), :1334-1395 (sqlite3AddPrimaryKey: a primary key of one column
// whose declared type is `INTEGER`, case-blind, is the rowid, but for `PRIMARY KEY DESC` on the
// column itself); src/util.c:240-270 (sqlite3Dequote stops at the closing quote)
/// The words of the statement of the table `TaxidInfo` after its name ([`CreateWords`]), read
/// token by token as far as NCBI's query needs them: the places of the columns `taxid` and
/// `parent` and whether one of them is the rowid (an `INTEGER PRIMARY KEY`; the term of the
/// constraint `PRIMARY KEY` a name inside any parentheses, under any `COLLATE`s, [`PK_STACK`]).
/// Names are read as in [`Tail`]; the expressions of `DEFAULT` and `CHECK` and other constraints are skipped by their
/// parentheses.
#[derive(Clone, Copy, Debug, PartialEq)]
enum TableTail {
    /// Expects `(`.
    Open,
    /// In the list of definitions, `depth` parentheses deep (1 between the definitions), at `at`
    /// of the definition.
    List { depth: u32, at: Def },
    /// After the list; `without` after `WITHOUT`.
    After { without: bool },
    // SQLite 3.26.0: src/build.c:1985-1987 (sqlite3EndTable: a table made by a `SELECT` in the
    // schema load is an error), src/build.c:1605-1667 (createTableStmt: SQLite stores the list of
    // columns of such a table)
    /// `AS` after the name: a table made by a `SELECT`, which SQLite's schema load refuses (the
    /// statement SQLite stores for a table it makes so is a list of columns).
    AsSelect,
    /// Read: `true` for a list read to the end of the statement, `false` for words this reader
    /// does not read (`AS SELECT`, a statement cut short).
    Done(bool),
}

/// Where a definition of a table's list is ([`TableTail::List`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Def {
    /// At its start: a column's name, or the first word of a table constraint.
    Start,
    /// In a column's declared type.
    Type,
    /// In a column's constraints, after `last`.
    Cons(Last),
    /// In a table constraint, after `last`.
    TableCons(Last),
    /// In the list of a table's constraint `PRIMARY KEY`, two parentheses deep: `terms` terms so
    /// far, `name` while the first is a name ([`CreateWords::pk_terms`]), not an expression; `start`
    /// at the start of a term.
    PkList { terms: u32, name: bool, start: bool },
}

/// The word of a constraint before the token being read ([`Def`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Last {
    Other,
    Primary,
    /// `PRIMARY KEY`.
    Key,
    /// `COLLATE`, whose name is the next token.
    Collate,
}

// SQLite 3.26.0: parse.y `ccons ::= COLLATE ids`, `ids ::= ID|STRING`; src/build.c:1454-1480
// (sqlite3AddCollateType: the name dequoted, the last `COLLATE` of a column winning) and
// :1506-1516 (sqlite3LocateCollSeq: while the schema loads, any name makes an entry, so it loads);
// src/build.c:3350-3367 (sqlite3CreateIndex: an index's column takes the outermost `COLLATE` of
// its term, else the column's, else `BINARY`); src/main.c:3082-3086 (the collations SQLite has:
// `BINARY`, `NOCASE`, `RTRIM`); src/build.c:4530-4562 and src/prepare.c:697-704
// (sqlite3KeyInfoOfIndex: an index the plan opens with a collation SQLite does not have fails the
// prepare, which is retried without that index, src/where.c:2955)
/// The collation of a column or of an index's column, by its name (dequoted, case-blind).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Coll {
    /// `BINARY`, the default, and the collation of the term of NCBI's query ([`Schema::plan`]).
    Binary,
    /// `NOCASE` or `RTRIM`: SQLite has them, but they are not the term's.
    BuiltIn,
    /// Any other name, which the schema load takes but SQLite has no collation of.
    Other,
}

impl Coll {
    /// The collation of a name as [`SchemaText::name_byte`] gives it.
    fn of(name: &[u8]) -> Coll {
        match name {
            b"binary" => Coll::Binary,
            b"nocase" | b"rtrim" => Coll::BuiltIn,
            _ => Coll::Other,
        }
    }
}

/// The declared type of a column as far as read ([`TableCols`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum TypeText {
    None,
    /// `INTEGER` (case-blind); `quoted` for a quoted first token, which SQLite's dequote of the
    /// type's text ends at its closing quote, so that later tokens do not count.
    Integer {
        quoted: bool,
    },
    Other,
}

/// A primary key of the table `TaxidInfo` ([`TableCols`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pk {
    None,
    /// On the column at place `at` itself, `desc` for `DESC`.
    Column {
        at: u32,
        desc: bool,
    },
    /// A table constraint of `terms` terms, `name` for a first term that is a name
    /// ([`CreateWords::pk_terms`]).
    Table {
        terms: u32,
        name: bool,
    },
}

/// The columns of the statement of the table `TaxidInfo` read so far ([`TableTail`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct TableCols {
    /// The columns read so far.
    n: u32,
    /// A constraint `UNIQUE` was read, on a column or of the table.
    unique: bool,
    /// The places of `taxid` and `parent` among the columns.
    taxid: Option<u32>,
    parent: Option<u32>,
    /// The declared type of the column being read so far.
    ty: TypeText,
    pk: Pk,
    /// The collations of `taxid` and `parent`: of the last `COLLATE` of each one's definition,
    /// else `BINARY`.
    taxid_coll: Coll,
    parent_coll: Coll,
}

/// Where NCBI's query finds a column of `TaxidInfo` ([`Layout`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Col {
    /// The rowid: the column is the table's `INTEGER PRIMARY KEY`.
    Rowid,
    /// The record's column of this place (from 0).
    At(u32),
    /// The table has no such column: NCBI's query fails when it is prepared.
    Missing,
}

/// The columns `taxid` and `parent` of the table `TaxidInfo`, from its statement.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Layout {
    taxid: Col,
    parent: Col,
    /// The number of columns of the table where `taxid` or `parent` is a column of the record at
    /// place [`WIDE_FROM`] or later: SQLite's automatic index then holds every column from that
    /// place on ([`TaxonomySqlite::table_plan`]).
    wide: Option<u32>,
    /// The collations of `taxid` and `parent` their definitions declare ([`TableCols`]), which an
    /// index's column takes without a `COLLATE` of its own ([`Schema::plan`]).
    taxid_coll: Coll,
    parent_coll: Coll,
    /// An index of NCBI's form on the table holds more than 13 columns ([`KeyForm::many`]).
    index_many: bool,
    /// Of a table made `WITHOUT ROWID`, whose b-tree is the index of its primary key: what that key
    /// is to the query. `None` for a table with a rowid.
    key: Option<KeyHead>,
}

/// How the seek by the parent compares, in a primary key whose first column is `parent`
/// ([`KeyHead::Parent`]) or in an index of NCBI's form.
#[derive(Clone, Copy, Debug, PartialEq)]
struct KeyForm {
    /// The key is `parent` alone: it holds one row at most of a parent.
    one: bool,
    /// The first column is `DESC`.
    desc: bool,
    /// The records have more than 13 columns, which SQLite's seek compares as its end test does
    /// (src/vdbeaux.c:4501-4535, sqlite3VdbeFindCompare).
    many: bool,
}

// SQLite 3.26.0: src/where.c:2843-2844 (whereLoopAddBtree: the primary key of such a table is one
// of its indexes) and :271-286 (the collation of the term, as of an index: [`Schema::plan`])
/// The primary key of a table `TaxidInfo` made `WITHOUT ROWID`, as the query can seek it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum KeyHead {
    /// `parent`, under `BINARY`, alone or before others.
    Parent(KeyForm),
    /// Another column first, or `parent` under another collation: not sought by the parent.
    Other,
    /// A key with a collation SQLite does not have, so that no plan can open the table
    /// ([`Schema::keyed_plan`]).
    Foreign,
    /// Not the table's key: an index is read in its place ([`Schema::layout`]).
    Index,
}

/// A table `TaxidInfo` made `WITHOUT ROWID` whose primary key the query cannot seek by the parent
/// ([`KeyHead::Other`], [`KeyHead::Foreign`]).
#[derive(Clone, Debug, PartialEq)]
struct KeyedTable {
    /// The name of the key's last collation that SQLite does not have, as written: the one SQLite's
    /// error names. `None` where SQLite has them all.
    coll: Option<String>,
    /// A constraint `UNIQUE` makes an index of the table that this reader does not know.
    unique: bool,
    /// The key's columns: the place of each among the table's, and its collation.
    key: Vec<(usize, Coll)>,
    /// The table's columns: the name of each, the collation of its definition and the estimate of
    /// its size ([`column_size`]).
    columns: Vec<(Vec<u8>, Coll, u32)>,
}

/// An index on a [`KeyedTable`], as NCBI's query can read it alone.
#[derive(Clone, Copy, Debug, PartialEq)]
struct IndexRead {
    /// The places of `taxid` and `parent` in the index's records, where it is read without the
    /// table.
    places: Option<(u32, u32)>,
    /// SQLite has the collations of all its columns, so that a plan can open it.
    opens: bool,
    /// It holds `parent`.
    parent: bool,
    /// How many of its columns, from the first, are `parent` under `BINARY`.
    seeks: usize,
    /// The number of columns its statement names.
    terms: usize,
    /// It is of NCBI's form ([`Index::ncbi`]).
    ncbi: bool,
    /// It is made `UNIQUE`.
    unique: bool,
    /// SQLite's estimate of the size of its records ([`log_est`]).
    width: i32,
}

impl KeyedTable {
    // SQLite 3.26.0: src/build.c:3440-3465 (sqlite3CreateIndex: the columns of the primary key that
    // the index does not name follow its own, with the key's collations), :3395-3410 and :2060-2075
    // (an index holds the columns from the 64th on only where it holds all), :1711-1721
    // (estimateIndexWidth)
    /// The index that the statement `words` makes on the table.
    fn index(&self, words: &CreateWords) -> IndexRead {
        let columns = &words.columns;
        let place = |name: &[u8]| self.columns.iter().position(|c| c.0 == name);
        let mut opens = true;
        let mut at: Vec<Option<usize>> = Vec::new();
        for (name, coll) in columns {
            let column = name.as_deref().and_then(place);
            opens &= match coll {
                Some(coll) => *coll != Coll::Other,
                None => column.is_none_or(|c| self.columns[c].1 != Coll::Other),
            };
            at.push(column);
        }
        for &(column, coll) in &self.key {
            if !at[..columns.len()].contains(&Some(column)) {
                at.push(Some(column));
                opens &= coll != Coll::Other;
            }
        }
        let holds = |column: usize| at.contains(&Some(column));
        let all = at.len() >= self.columns.len() && (0..self.columns.len()).all(holds);
        let find = |name: &[u8]| {
            let column = place(name).filter(|&c| c < 63 || all)?;
            u32::try_from(at.iter().position(|a| *a == Some(column))?).ok()
        };
        let parent = place(b"parent");
        let own = parent.map_or(Coll::Binary, |c| self.columns[c].1);
        let sought = |(name, coll): &&(Option<Vec<u8>>, Option<Coll>)| {
            name.as_deref() == Some(b"parent") && coll.unwrap_or(own) == Coll::Binary
        };
        let size = |a: &Option<usize>| a.map_or(1, |c| u64::from(self.columns[c].2));
        IndexRead {
            places: find(b"taxid").zip(find(b"parent")),
            opens,
            parent: parent.is_some_and(holds),
            seeks: columns.iter().take_while(sought).count(),
            terms: columns.len(),
            ncbi: words.ncbi,
            unique: words.unique,
            width: log_est(4 * at.iter().map(size).sum::<u64>()),
        }
    }

    // SQLite 3.26.0: src/build.c:1697-1721 (estimateTableWidth, estimateIndexWidth)
    /// SQLite's estimate of the size of the table's rows ([`log_est`]), and the primary key as an
    /// index, which holds all columns; a key sought by the parent has more than one term here.
    fn table(&self) -> (i32, IndexRead) {
        let size: u64 = self.columns.iter().map(|c| u64::from(c.2)).sum();
        let first = self.key.first();
        let sought = first.is_some_and(|k| self.columns[k.0].0 == b"parent" && k.1 == Coll::Binary);
        let key = IndexRead {
            places: Some((0, 0)),
            opens: false,
            parent: true,
            seeks: usize::from(sought),
            terms: self.key.len(),
            ncbi: false,
            unique: false,
            width: log_est(4 * size),
        };
        (log_est(4 * (size + 1)), key)
    }
}

// SQLite 3.26.0: src/util.c:1460-1477 (sqlite3LogEst)
/// SQLite's estimate of 10 times the binary logarithm of `x`.
fn log_est(x: u64) -> i32 {
    if x < 2 {
        return 0;
    }
    let top = x.ilog2().cast_signed();
    let next = if top < 3 {
        x << (3 - top)
    } else {
        x >> (top - 3)
    };
    top * 10 + [0, 2, 3, 5, 6, 7, 8, 9][next as usize & 7]
}

// SQLite 3.26.0: src/util.c:1424-1447 (sqlite3LogEstAdd)
/// [`log_est`] of the sum of the numbers that `a` and `b` stand for.
fn log_est_add(a: i32, b: i32) -> i32 {
    const MORE: [u8; 32] = [
        10, 10, 9, 9, 8, 8, 7, 7, 7, 6, 6, 6, 5, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2,
        2, 2,
    ];
    let (a, b) = (a.max(b), a.min(b));
    match a - b {
        50.. => a,
        32.. => a + 1,
        d => a + i32::from(MORE[d as usize]),
    }
}

/// A way to seek `TaxidInfo` by the parent, as SQLite weighs it (`WhereLoop`).
#[derive(Clone, Copy)]
struct Seek {
    /// Its cost and the number of rows it gives ([`log_est`]).
    cost: (i32, i32),
    /// The number of the index's columns it seeks by.
    by: usize,
    /// The index, by place, whether its plan opens it, and whether it opens no table.
    at: usize,
    index: bool,
    alone: bool,
}

impl Seek {
    // SQLite 3.26.0: src/where.c:1946-1971 (whereLoopCheaperProperSubset)
    fn cheaper_part_of(&self, other: &Seek) -> bool {
        self.by < other.by && self.cost <= other.cost && (!self.alone || other.alone)
    }
}

// SQLite 3.26.0: src/where.c:2657-2675 and :2964-3047 (the costs), src/build.c:3625-3650
// (sqlite3DefaultRowEst), src/where.c:1987-2008 (whereLoopAdjustCost), :2024-2087
// (whereLoopFindLesser), wherePathSolver (the cheapest plan, then the one of the fewest rows, then
// the first)
/// The index, by place, that NCBI's query reads of `indexes` (each with its root page, the one
/// loaded last first) of a table of row size `table` that is no plan itself, and whether it seeks
/// it by the parent: any such index comes before one it reads whole.
fn cheapest(indexes: &[(i32, IndexRead)], table: i32) -> Option<(usize, bool)> {
    let mut seeks: Vec<Seek> = Vec::new();
    for (at, &(root, read)) in indexes.iter().enumerate() {
        let (index, alone) = (root > 0, root > 0 && read.places.is_some());
        for by in 1..=read.seeks {
            let rows = match by {
                _ if read.unique && by == read.terms => 0,
                1..=5 => [33, 32, 30, 28, 26][by - 1],
                _ => 23,
            };
            let mut run = log_est_add(43, rows + 1 + 15 * read.width / table);
            if index && !alone {
                run = log_est_add(run, rows + 16);
            }
            let cost = (run, rows);
            let mut new = Seek {
                cost,
                by,
                at,
                index,
                alone,
            };
            for old in seeks.iter().filter(|old| index && old.index) {
                if old.cheaper_part_of(&new) {
                    new.cost = (old.cost.0, old.cost.1 - 1);
                } else if new.cheaper_part_of(old) {
                    new.cost = (old.cost.0, old.cost.1 + 1);
                }
            }
            let under = |a: &Seek, b: &Seek| a.cost.0 <= b.cost.0 && a.cost.1 <= b.cost.1;
            if seeks.iter().any(|old| under(old, &new)) {
                continue;
            }
            let place = seeks.iter().position(|old| under(&new, old));
            seeks.retain(|old| !under(&new, old));
            seeks.insert(place.unwrap_or(seeks.len()), new);
        }
    }
    if let Some(best) = (seeks.iter()).min_by_key(|s| (log_est_add(s.cost.0 + 200, 216), s.cost.1))
    {
        return Some((best.at, true));
    }
    let whole = |(_, (root, read)): &(usize, &(i32, IndexRead))| {
        let run = 201 + 15 * read.width / table;
        match read.places {
            _ if *root <= 0 => 216,
            Some(_) => run,
            None => log_est_add(run, if read.parent { 176 } else { 216 }),
        }
    };
    let best = indexes.iter().enumerate().min_by_key(whole)?;
    Some((best.0, false))
}

// SQLite 3.26.0: src/where.c:800-815 (constructAutomaticIndex: every column from the 64th on),
// src/expr.c:3229-3241 (sqlite3ExprCodeGetColumnOfTable: the `INTEGER PRIMARY KEY` is `OP_Rowid`),
// src/vdbe.c:2641-2647 (OP_Column: the default of a column past the record's header end)
/// What SQLite's automatic index needs of the columns of a wide table `TaxidInfo`
/// ([`Layout::wide`]) from the place [`WIDE_FROM`] on, which it holds all
/// ([`TaxonomySqlite::table_plan`]): their defaults ([`column_default`]), which a record whose
/// header ends before a column gives, and the place of the table's `INTEGER PRIMARY KEY`, which
/// the index holds as the rowid, not read from the record. Empty for another table.
#[derive(Clone, Debug, Default, PartialEq)]
struct WideCols {
    /// The defaults of the columns from [`WIDE_FROM`] on, by place.
    defaults: Box<[Dflt]>,
    /// The place of the table's `INTEGER PRIMARY KEY` ([`CreateWords::ipk`]).
    ipk: Option<u32>,
}

// SQLite 3.26.0: src/where.c:800-815 (constructAutomaticIndex: the affinity of each column,
// sqlite3IndexAffinityStr; the rowid's is INTEGER), src/vdbe.c:2641-2647 (OP_Column: the default)
/// What the table plan's query needs of the columns `taxid` and `parent` beyond their places
/// ([`Layout`]): their affinities (the rowid's `INTEGER`) and their default values (`None`: NULL),
/// as the statement of the table makes them ([`column_default`]; [`TaxonomySqlite::table_plan`]).
#[derive(Clone, Debug, PartialEq)]
struct KeyCols {
    taxid_aff: Aff,
    parent_aff: Aff,
    taxid_default: Option<Val>,
    parent_default: Option<Val>,
}

/// NCBI's table `TaxidInfo`: [`KeyCols`] of [`NCBI_LAYOUT`].
const NCBI_KEY_COLS: KeyCols = KeyCols {
    taxid_aff: Aff::Integer,
    parent_aff: Aff::Integer,
    taxid_default: None,
    parent_default: None,
};

// SQLite 3.26.0: src/sqliteInt.h:1132 (BMS, the bits of a `Bitmask`), src/where.c:763-772 and
// :800-815 (constructAutomaticIndex: the last bit of `colUsed` stands for every column from the
// 64th on)
/// The place (from 0) of the 64th column, from which SQLite's bit mask of the columns a query uses
/// has one bit for them all.
const WIDE_FROM: u32 = 63;

// SQLite 3.26.0: src/sqliteLimit.h:45 (SQLITE_MAX_COLUMN), src/build.c:1095-1097 (sqlite3AddColumn:
// "too many columns on %s")
/// The most columns of a table that SQLite's schema load takes.
const MAX_COLUMNS: u32 = 2000;

/// NCBI's table `TaxidInfo`: the first column `taxid` (`INTEGER PRIMARY KEY`, the rowid), the
/// second `parent` (`INTEGER`), any others after them; this reader takes it for a statement whose
/// list it does not read ([`TableTail::Done`]).
const NCBI_LAYOUT: Layout = Layout {
    taxid: Col::Rowid,
    parent: Col::At(1),
    wide: None,
    taxid_coll: Coll::Binary,
    parent_coll: Coll::Binary,
    index_many: false,
    key: None,
};

impl TableCols {
    /// Of a name: 1 for `taxid`, 2 for `parent`, 0 for another.
    fn which(tok: &[u8]) -> u8 {
        match tok {
            b"taxid" => 1,
            b"parent" => 2,
            _ => 0,
        }
    }

    /// A word (`quoted` false) or quoted name `tok` at `at`, between the definitions.
    fn token(&mut self, at: Def, tok: &[u8], quoted: bool) -> Def {
        let word = |w: &[u8]| !quoted && tok == w;
        self.unique |= word(b"unique") && !matches!(at, Def::PkList { .. });
        match at {
            Def::Start
                if !quoted
                    && matches!(
                        tok,
                        b"constraint" | b"primary" | b"unique" | b"check" | b"foreign"
                    ) =>
            {
                Def::TableCons(Self::last(tok))
            }
            Def::Start => {
                self.ty = TypeText::None;
                let place = Some(self.n);
                match Self::which(tok) {
                    1 if self.taxid.is_none() => self.taxid = place,
                    2 if self.parent.is_none() => self.parent = place,
                    _ => {}
                }
                self.n += 1;
                Def::Type
            }
            Def::Type if !quoted && CONS_WORDS.contains(&tok) => {
                Def::Cons(self.cons(Last::Other, tok, quoted))
            }
            Def::Type => {
                self.type_token(Some(tok == b"integer"), quoted);
                Def::Type
            }
            Def::Cons(last) => Def::Cons(self.cons(last, tok, quoted)),
            Def::TableCons(Last::Primary) if word(b"key") => Def::TableCons(Last::Key),
            Def::TableCons(_) => Def::TableCons(if quoted { Last::Other } else { Self::last(tok) }),
            Def::PkList {
                terms,
                name,
                start: true,
            } => Def::PkList {
                terms: terms + 1,
                name: terms == 0 || name,
                start: false,
            },
            at @ Def::PkList { .. } => at,
        }
    }

    fn last(tok: &[u8]) -> Last {
        if tok == b"primary" {
            Last::Primary
        } else {
            Last::Other
        }
    }

    /// A token of a column's constraints after `last`: `PRIMARY KEY` makes the column the primary
    /// key, a `DESC` right after marks it so; the name after `COLLATE` (a word or a quoted name)
    /// is the column's collation, the last one winning.
    fn cons(&mut self, last: Last, tok: &[u8], quoted: bool) -> Last {
        match (last, quoted, tok) {
            (Last::Collate, ..) => {
                let at = Some(self.n - 1);
                if at == self.taxid {
                    self.taxid_coll = Coll::of(tok);
                } else if at == self.parent {
                    self.parent_coll = Coll::of(tok);
                }
                Last::Other
            }
            (_, false, b"collate") => Last::Collate,
            (Last::Primary, false, b"key") => {
                self.pk = Pk::Column {
                    at: self.n - 1,
                    desc: false,
                };
                Last::Key
            }
            (Last::Key, false, b"desc") => {
                if let Pk::Column { desc, .. } = &mut self.pk {
                    *desc = true;
                }
                Last::Other
            }
            (_, false, b"primary") => Last::Primary,
            _ => Last::Other,
        }
    }

    /// A token of a column's declared type: `integer` says whether it is the word `INTEGER`
    /// (`None` for a parenthesis).
    fn type_token(&mut self, integer: Option<bool>, quoted: bool) {
        self.ty = match self.ty {
            TypeText::None if integer == Some(true) => TypeText::Integer { quoted },
            TypeText::Integer { quoted: true } => self.ty,
            _ => TypeText::Other,
        };
    }

    /// Where the query finds `taxid` and `parent`, the column at place `ipk` being the table's
    /// `INTEGER PRIMARY KEY` ([`CreateWords::ipk`]).
    fn layout(&self, ipk: Option<u32>) -> Layout {
        let col = |at: Option<u32>| match at {
            Some(i) if ipk == Some(i) => Col::Rowid,
            Some(i) => Col::At(i),
            None => Col::Missing,
        };
        let (taxid, parent) = (col(self.taxid), col(self.parent));
        let wide = [taxid, parent]
            .iter()
            .any(|c| matches!(c, Col::At(i) if *i >= WIDE_FROM))
            .then_some(self.n);
        Layout {
            taxid,
            parent,
            wide,
            taxid_coll: self.taxid_coll,
            parent_coll: self.parent_coll,
            index_many: false,
            key: None,
        }
    }

    /// The end of a definition: whether the declared type of the column is `INTEGER`.
    fn end_def(&mut self) -> bool {
        let integer = matches!(self.ty, TypeText::Integer { .. });
        self.ty = TypeText::None;
        integer
    }
}

// SQLite 3.26.0: parse.y `cmd ::= createkw uniqueflag INDEX ifnotexists nm dbnm ON nm LP sortlist
// RP where_opt`, src/build.c:3315-3330 (sqlite3CreateIndex, sqlite3StringToId: a quoted text in
// `'` names a column too), src/where.c:2970-2972 and :2379 (an index of root page 0 or below is
// taken for the rowid), src/where.c:2930-2940 (a partial index serves only a query that implies
// its WHERE)
/// The words of an index's statement after its name ([`CreateWords`]), read token by token: the
/// table's name, then the columns, of which the query cares whether the first is the name `parent`
/// (in either order: an index the query can seek by the parent) and whether they are exactly
/// `parent, taxid` (NCBI's index), each a name in parentheses or not, inside the functions SQLite
/// skips or not ([`Frame`]), with the collations of their root `COLLATE`s ([`Column`]), then whether
/// the list ends the statement (`WHERE` makes a partial index, which NCBI's query cannot use). A
/// word or quoted name is a name, case-blind and with its quotes taken off; comments and white
/// space are skipped as SQLite's tokenizer skips them.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Tail {
    /// Expects `ON`.
    On,
    /// Expects the name of the table.
    Table,
    /// Expects `(`.
    Open,
    /// In the list of columns: `depth` parentheses deep (1 between the columns), in column `col`
    /// (from 0), at `at` of the column's words.
    List { depth: u32, col: u32, at: Column },
    /// After the list: the statement ends, or `WHERE` follows.
    After,
    /// Read: `Some(true)` for a statement that the list ends, `Some(false)` for a partial index,
    /// `None` where the words are not those of an index that SQLite makes (not read further).
    Done(Option<bool>),
}

/// A column of an index's list that is a name ([`Column`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Term {
    /// The name is the one looked for (`parent` first, then `taxid`).
    hit: bool,
    /// The name is a text in `'`, which names a column at the term's root or under one root
    /// `COLLATE`; under two, or inside a function, it stays a text, an expression.
    string: bool,
    /// The collation of the last `COLLATE` at the term's root, the outermost one; `None` without
    /// one. A `COLLATE` inside a function SQLite skips is not the root's.
    coll: Option<Coll>,
}

// SQLite 3.26.0: parse.y:968 (`expr ::= LP expr RP`: no node of its own), parse.y:1027
// (`expr ::= id LP distinct exprlist RP`, `id ::= ID|INDEXED`: a function's name is a word or a
// quoted name, not a text in `'`), src/func.c:1913-1915 (`likely`, `unlikely` of one argument,
// `likelihood` of two: SQLITE_FUNC_UNLIKELY), src/resolve.c:718-736 (such a function is marked
// EP_Unlikely, `likelihood`'s second argument checked), src/expr.c:108-118
// (sqlite3ExprSkipCollate skips every root `COLLATE` and such function to its first argument),
// src/build.c:3323-3346 (sqlite3CreateIndex: a term that is a column after the skip is that
// column)
/// What is open around the name of an index's term ([`Column`], [`CreateWords::frames`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Frame {
    /// `(`: the term inside it is the term.
    Paren,
    /// `likely(` or `unlikely(` (the name dequoted, case-blind): SQLite skips it to its argument.
    Unlikely,
    /// `likelihood(`: SQLite skips it to its first argument; its second must be a constant
    /// ([`Prob`]), else the schema fails to load.
    Likelihood,
}

impl Frame {
    /// The frame a function of the name `name` ([`SchemaText::name_byte`]) opens, if SQLite skips
    /// it.
    fn skipped(name: &[u8]) -> Option<Frame> {
        match name {
            b"likely" | b"unlikely" => Some(Frame::Unlikely),
            b"likelihood" => Some(Frame::Likelihood),
            _ => None,
        }
    }
}

// SQLite 3.26.0: tool/lempar.c and sqlite3.c:147075 (YYSTACKDEPTH 100: a push past the parser's
// stack is "parser stack overflow", which fails the statement and so the schema load); measured
// with the 3.26.0 amalgamation on 28 nesting forms (work dir of RL4,
// tax-sqlite-index-defs/p5stack/stack.c, stack.out)
/// The entries of SQLite's parser stack left from the start of an index's list of columns: a
/// `(` holds 1, a function's `id LP distinct` 3 (5 after `likelihood`'s comma), a column after
/// the first 2 more (`sortlist COMMA`); the name, a `COLLATE` with its name and a `)` push on
/// top of what is open ([`CreateWords::term_stack`]). A term that needs more fails the load.
const INDEX_STACK: u32 = 90;
/// [`INDEX_STACK`] for the list of a table's constraint `PRIMARY KEY` ([`Def::PkList`]).
const PK_STACK: u32 = 92;

// SQLite 3.26.0: src/tokenize.c:415-459 (a number: digits, then a `.` and digits, then `e` or `E`
// with an optional sign and at least one digit; a `.` starts one only before a digit; a
// character of a name right after makes it TK_ILLEGAL), src/resolve.c:596-603 (exprProbability:
// a TK_FLOAT whose sqlite3AtoF value is at most 1.0; parentheses around it have no node,
// parse.y:968), src/util.c:384-558 (sqlite3AtoF)
/// Where the second argument of a `likelihood(` is ([`Prob`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum NumAt {
    /// Before the number, after `,` or a `(`.
    Before,
    /// A `.` that starts the number: a digit must follow it at once.
    Dot,
    /// In the digits before a `.`: an integer so far.
    Int,
    /// After the `.`.
    Frac,
    /// After an `e` with no digit: a sign must follow it at once.
    ExpSign,
    /// After the exponent's sign: a digit must follow it at once.
    ExpDigit,
    /// In the exponent's digits.
    Exp,
    /// After a `)` around the number.
    After,
}

/// The second argument of the `likelihood(` on top of [`CreateWords::frames`]: `(`s, one number
/// token as SQLite's tokenizer reads it, then `)`s. The number is kept as sqlite3AtoF reads it
/// (at most 18-19 significant digits, the rest moving the decimal exponent, the exponent capped),
/// so that its value is exact in bounded memory ([`Prob::value`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Prob {
    /// `(`s open around the number.
    open: u32,
    at: NumAt,
    /// sqlite3AtoF's significand, decimal shift, exponent and the exponent's sign.
    s: i64,
    d: i64,
    e: i64,
    esign: i64,
}

impl Prob {
    fn new() -> Prob {
        Prob {
            open: 0,
            at: NumAt::Before,
            s: 0,
            d: 0,
            e: 0,
            esign: 1,
        }
    }

    /// A digit `v` of the significand, after the `.` for `frac`.
    fn digit(&mut self, v: i64, frac: bool) {
        if self.s < (i64::MAX - 9) / 10 {
            self.s = self.s * 10 + v;
            if frac {
                self.d = self.d.saturating_sub(1);
            }
        } else if !frac {
            self.d = self.d.saturating_add(1);
        }
    }

    fn exp_digit(&mut self, v: i64) {
        self.e = if self.e < 10000 {
            self.e * 10 + v
        } else {
            10000
        };
    }

    /// A token `a` of one character, `gap` after white space or a comment; `None` where the
    /// argument is not a number SQLite takes (a syntax error or another expression).
    fn punct(mut self, a: u8, gap: bool) -> Option<Prob> {
        let v = a.is_ascii_digit().then(|| i64::from(a - b'0'));
        self.at = match (self.at, v) {
            (NumAt::Before, Some(v)) => {
                self.digit(v, false);
                NumAt::Int
            }
            (NumAt::Before, None) if a == b'.' => NumAt::Dot,
            _ if gap => return None,
            (NumAt::Int, Some(v)) => {
                self.digit(v, false);
                NumAt::Int
            }
            (NumAt::Int, None) if a == b'.' => NumAt::Frac,
            (NumAt::Dot | NumAt::Frac, Some(v)) => {
                self.digit(v, true);
                NumAt::Frac
            }
            (NumAt::ExpSign, None) if a == b'+' || a == b'-' => {
                if a == b'-' {
                    self.esign = -1;
                }
                NumAt::ExpDigit
            }
            (NumAt::ExpDigit | NumAt::Exp, Some(v)) => {
                self.exp_digit(v);
                NumAt::Exp
            }
            _ => return None,
        };
        Some(self)
    }

    /// A word `tok` (`quoted` for a quoted name) right after the digits (`gap` false): the
    /// exponent, `e` and its digits, or `e` alone before its sign.
    fn word(mut self, tok: &[u8], quoted: bool, gap: bool) -> Option<Prob> {
        let Some((&b'e', rest)) = tok.split_first() else {
            return None;
        };
        if gap || quoted || !matches!(self.at, NumAt::Int | NumAt::Frac) {
            return None;
        }
        if rest.is_empty() {
            self.at = NumAt::ExpSign;
            return Some(self);
        }
        if !rest.iter().all(u8::is_ascii_digit) {
            return None;
        }
        rest.iter()
            .for_each(|c| self.exp_digit(i64::from(c - b'0')));
        self.at = NumAt::Exp;
        Some(self)
    }

    /// The number has ended and is a TK_FLOAT (an integer is not).
    fn float(&self) -> bool {
        matches!(self.at, NumAt::Frac | NumAt::Exp | NumAt::After)
    }

    /// The value sqlite3AtoF gives the number: [`sqlite_atof`] of the significand and the whole
    /// decimal exponent. That text reads back the same significand (each of its digits was taken
    /// under the same bound) and the same exponent up to 5 digits; past them both capped
    /// exponents are beyond 342 + 18, where the value is 0 or infinite either way.
    fn value(&self) -> f64 {
        let total = self.e.saturating_mul(self.esign).saturating_add(self.d);
        sqlite_atof(format!("{}e{}", self.s, total).as_bytes()).0
    }
}

// SQLite 3.26.0: `expr ::= expr COLLATE ids` (a new node over the term, so the last `COLLATE`
// is the outermost), `sortlist ::= sortlist COMMA expr sortorder`; src/build.c:1330-1336 and
// :3323 (sqlite3StringToId: a text in `'`, or one under a single `COLLATE`, is a name), :3326
// (sqlite3ExprSkipCollate, [`Frame`]), :3350-3361 (the index's collation is the root `COLLATE`'s)
/// The words of a column of an index's list ([`Tail::List`]): a name inside any `(`s and
/// functions SQLite skips ([`CreateWords::frames`]), each closed in turn, with any `COLLATE`s,
/// then `ASC` or `DESC` or nothing; anything else, or a term deeper than SQLite's parser stack
/// ([`INDEX_STACK`]), is an expression.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Column {
    /// Before the name; `func` right after a function's `(`, where `DISTINCT` or `ALL` may come.
    Start { func: bool },
    /// After the name, a `COLLATE`'s name or a `)`; `call` right after a name of a function
    /// SQLite skips, which a `(` opens.
    Name { term: Term, call: Option<Frame> },
    /// After `COLLATE`, before its name.
    Collate { term: Term },
    /// In the second argument of the `likelihood(` on top of the frames.
    Prob { term: Term, prob: Prob },
    /// A name followed by `ASC` or `DESC`.
    Ordered(Term),
    /// An expression.
    Other,
}

/// Where SQLite's tokenizer is in the text of a [`CreateWords`].
#[derive(Clone, Copy, PartialEq)]
enum Lex {
    /// At the start of a token.
    Start,
    /// In a run of white space.
    Space,
    /// After a `-` or a `/` that starts a token.
    Minus,
    Slash,
    /// In a `--` comment, which a new line ends.
    Line,
    /// In a `/* */` comment, `star` after a `*`.
    Block {
        star: bool,
    },
    Word,
    /// In a quoted name that `close` ends; `closing` after a `close` that a second one doubles.
    Quoted {
        close: u32,
        closing: bool,
    },
}

/// What a statement makes, as far as this reader tells it apart.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Object {
    /// `CREATE TABLE`: a table of the main schema.
    Table,
    /// `CREATE VIEW`: a name among the tables of the main schema.
    View,
    /// `CREATE VIRTUAL TABLE`: a name among the tables of the main schema.
    Virtual,
    /// `CREATE TEMP TABLE` (`TEMPORARY`): a table of the temporary schema, which SQLite's name
    /// lookup searches before the main schema.
    TempTable,
    /// `CREATE TEMP VIEW`.
    TempView,
    /// `CREATE [UNIQUE] INDEX`.
    Index,
}

/// The words of a [`CreateWords`] read so far, or what the statement does.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Step {
    /// After `create`.
    Create,
    /// After `create temp` or `create temporary`.
    Temp,
    /// After `create unique`.
    Unique,
    /// After `create virtual`.
    Virtual,
    /// After the word `table`, `view` or `index`, where `IF NOT EXISTS` or the name follows.
    Kind(Object),
    If(Object),
    Not(Object),
    /// After `IF NOT EXISTS`, where the name follows.
    Name(Object),
    /// After the name: `exists` after `IF NOT EXISTS`.
    Named {
        object: Object,
        exists: bool,
    },
    /// The load fails (a syntax error in the words read; on page 1, a table without
    /// `IF NOT EXISTS`).
    Fails,
    /// The statement makes `object`, named [`CreateWords::name`].
    Makes {
        object: Object,
        exists: bool,
    },
    /// The name has two parts.
    TwoPart {
        object: Object,
        exists: bool,
    },
    /// On page 1: the statement, a table, a view or a virtual table with `IF NOT EXISTS`, makes
    /// nothing; the load goes on.
    MakesNothing,
    /// A trigger, which this reader does not keep; on page 1, root page 1 changes nothing (an
    /// index or a trigger), or the text is not a `create ` statement (the column is then
    /// `Sql::Other`, which fails the load: [`SqlColumn::finish`], [`Schema::load_row`]).
    Keeps,
}

impl CreateWords {
    fn new(enc: Enc) -> CreateWords {
        CreateWords {
            enc,
            prefix: 0,
            lex: Lex::Space,
            word: [0; 9],
            word_len: 0,
            keyword: true,
            step: Step::Create,
            name: Vec::new(),
            tail: Tail::On,
            tok: Vec::new(),
            on: None,
            ncbi: false,
            parent_first: false,
            coll: [None; 2],
            columns: Vec::new(),
            unique: false,
            term: Vec::new(),
            table: TableTail::Open,
            cols: TableCols {
                n: 0,
                unique: false,
                taxid: None,
                parent: None,
                ty: TypeText::None,
                pk: Pk::None,
                taxid_coll: Coll::Binary,
                parent_coll: Coll::Binary,
            },
            def: Vec::new(),
            values: Vec::new(),
            names: Vec::new(),
            pk_terms: Vec::new(),
            pk_colls: Vec::new(),
            pk_desc: false,
            own_colls: Vec::new(),
            sizes: Vec::new(),
            without_rowid: false,
            deep: false,
            frames: Vec::new(),
            gap: false,
        }
    }

    /// The words after the name of an index, or of the table `TaxidInfo`, are still to read.
    fn in_tail(&self) -> bool {
        match self.step {
            Step::Makes {
                object: Object::Index,
                ..
            } => !matches!(self.tail, Tail::Done(_)),
            Step::Makes { .. } if self.is_virtual_taxid_info() => {
                !matches!(self.tail, Tail::Done(_))
            }
            Step::Makes {
                object: Object::Table,
                ..
            } => {
                self.is_taxid_info()
                    && !matches!(self.table, TableTail::Done(_) | TableTail::AsSelect)
            }
            _ => false,
        }
    }

    /// The statement makes a virtual table named `TaxidInfo`, of which `USING` and the name of the
    /// module are read ([`CreateWords::on`]).
    fn is_virtual_taxid_info(&self) -> bool {
        matches!(
            self.step,
            Step::Makes {
                object: Object::Virtual,
                ..
            }
        ) && self.name == b"taxidinfo"
    }

    /// The statement makes a table named `TaxidInfo`.
    fn is_taxid_info(&self) -> bool {
        matches!(
            self.step,
            Step::Makes {
                object: Object::Table,
                ..
            }
        ) && self.name == b"taxidinfo"
    }

    // SQLite 3.26.0: src/build.c:1779-1900 (convertToWithoutRowidTable: the table's b-tree is the
    // index of its primary key, an `INTEGER PRIMARY KEY` too, without repeated columns, and the
    // other columns after it in their order), src/expr.c:3229-3241 and src/where.c:5290-5310 (a
    // column is read from its place in that index)
    /// Of the statement of the table `TaxidInfo`: where NCBI's query finds `taxid` and `parent` in
    /// its records ([`Self::table_layout`]). The records of a table made `WITHOUT ROWID` are those
    /// of an index: the columns of the primary key first.
    fn layout(&self) -> Layout {
        let mut layout = self.table_layout();
        if !self.without_rowid || self.table != TableTail::Done(true) {
            return layout;
        }
        let (key, colls): (Vec<usize>, Vec<Coll>) = self
            .key_columns()
            .iter()
            .map(|(at, coll)| (*at, Coll::of(&coll.to_ascii_lowercase())))
            .unzip();
        let by_parent = self
            .cols
            .parent
            .is_some_and(|p| key.first() == Some(&(p as usize)))
            && colls[0] == Coll::Binary;
        layout.key = Some(match key.len() {
            _ if colls.contains(&Coll::Other) => KeyHead::Foreign,
            terms if by_parent => KeyHead::Parent(KeyForm {
                one: terms == 1,
                desc: match self.cols.pk {
                    Pk::Column { desc, .. } => desc,
                    _ => self.pk_desc,
                },
                many: self.cols.n > 13,
            }),
            _ => KeyHead::Other,
        });
        // the key's other columns follow the two of the index (src/build.c:3440-3465)
        let own = [self.cols.taxid, self.cols.parent].map(|c| c.map(|c| c as usize));
        let more = key.iter().filter(|&&k| !own.contains(&Some(k)));
        layout.index_many = 2 + more.count() > 13;
        let place = |col: Col| match col {
            Col::At(at) => {
                let before = |k: &&usize| **k < at as usize;
                let place = key.iter().position(|&k| k == at as usize);
                let rest = || key.len() + at as usize - key.iter().filter(before).count();
                u32::try_from(place.unwrap_or_else(rest)).map_or(Col::Missing, Col::At)
            }
            col => col,
        };
        layout.taxid = place(layout.taxid);
        layout.parent = place(layout.parent);
        // no automatic index is made of such a table ([`Plan::Table`])
        layout.wide = None;
        layout
    }

    /// The place among the table's columns of the first one named `name`.
    fn place_of(&self, name: &[u8]) -> Option<usize> {
        self.names.iter().position(|c| c.0 == name)
    }

    // SQLite 3.26.0: src/build.c:1810-1822 (the one term of an `INTEGER PRIMARY KEY` loses its
    // `COLLATE`), :3350-3367 (the term's collation, else the column's, else `BINARY`), :1829-1838
    // (a repeated column goes, but the collations stay at their places)
    /// The columns of the table's primary key, in its order, each once: its place among the
    /// table's columns and the name of its collation, as written.
    fn key_columns(&self) -> Vec<(usize, Vec<u8>)> {
        let terms: Vec<(usize, Option<Vec<u8>>)> = match self.cols.pk {
            Pk::None => Vec::new(),
            Pk::Column { at, .. } => vec![(at as usize, None)],
            Pk::Table { .. } => {
                let colls = self.pk_colls.iter().cloned().chain(std::iter::repeat(None));
                let terms = self.pk_terms.iter().zip(colls);
                terms
                    .filter_map(|(term, coll)| Some((self.place_of(term)?, coll)))
                    .collect()
            }
        };
        let ipk = terms.len() == 1 && self.names.get(terms[0].0).is_some_and(|c| c.1);
        let mut key: Vec<usize> = Vec::new();
        for (at, _) in &terms {
            if !key.contains(at) {
                key.push(*at);
            }
        }
        let colls = terms.into_iter().map(|(at, coll)| {
            coll.filter(|_| !ipk)
                .or_else(|| self.own_colls.get(at).cloned().flatten())
                .unwrap_or_else(|| b"BINARY".to_vec())
        });
        key.into_iter().zip(colls).collect()
    }

    /// Of the statement of the table `TaxidInfo`: its columns and its primary key, where the query
    /// cannot seek that ([`KeyedTable`]).
    fn keyed_table(&self) -> Option<KeyedTable> {
        let (Some(KeyHead::Foreign | KeyHead::Other), key) =
            (self.layout().key, self.key_columns())
        else {
            return None;
        };
        let of = |coll: &[u8]| Coll::of(&coll.to_ascii_lowercase());
        let last = key.iter().rev().find(|(_, coll)| of(coll) == Coll::Other);
        let own = |at: usize| match self.own_colls.get(at) {
            Some(Some(coll)) => of(coll),
            _ => Coll::Binary,
        };
        let size = |at: usize| self.sizes.get(at).copied().unwrap_or(1);
        Some(KeyedTable {
            coll: last.map(|(_, coll)| String::from_utf8_lossy(coll).into_owned()),
            unique: self.cols.unique,
            key: key.iter().map(|(at, coll)| (*at, of(coll))).collect(),
            columns: self
                .names
                .iter()
                .enumerate()
                .map(|(at, (name, _))| (name.clone(), own(at), size(at)))
                .collect(),
        })
    }

    /// Of the statement of the table `TaxidInfo`: which of its columns `taxid` and `parent` are,
    /// NCBI's layout for a statement whose list this reader does not read.
    fn table_layout(&self) -> Layout {
        if self.table != TableTail::Done(true) {
            return NCBI_LAYOUT;
        }
        self.cols.layout(self.ipk())
    }

    // SQLite 3.26.0: src/build.c:1334-1395 (sqlite3AddPrimaryKey: the column of a table
    // constraint is the first of the table's columns of the term's name, case-blind)
    /// Of the statement of the table `TaxidInfo`: the place of its `INTEGER PRIMARY KEY`, the
    /// rowid, a primary key of one column whose declared type is `INTEGER` but for `PRIMARY KEY
    /// DESC` on the column itself ([`TableCols`]).
    fn ipk(&self) -> Option<u32> {
        if self.without_rowid {
            return None;
        }
        let at = match self.cols.pk {
            Pk::Column { at, desc: false } => at as usize,
            Pk::Table {
                terms: 1,
                name: true,
            } => self.place_of(self.pk_terms.first()?)?,
            _ => return None,
        };
        let integer = self.names.get(at).is_some_and(|c| c.1);
        u32::try_from(at).ok().filter(|_| integer)
    }

    /// Of the statement of the table `TaxidInfo`: the affinities and the defaults of `taxid` and
    /// `parent` ([`KeyCols`]); NCBI's for a statement whose list this reader does not read.
    fn key_cols(&self) -> KeyCols {
        if self.table != TableTail::Done(true) {
            return NCBI_KEY_COLS;
        }
        let layout = self.table_layout();
        let of = |col: Col| match col {
            Col::At(i) => self.values.get(i as usize).cloned(),
            _ => None,
        };
        let (taxid_aff, taxid_default) = of(layout.taxid).unwrap_or((Aff::Integer, None));
        let (parent_aff, parent_default) = of(layout.parent).unwrap_or((Aff::Integer, None));
        KeyCols {
            taxid_aff,
            parent_aff,
            taxid_default,
            parent_default,
        }
    }

    /// Of the statement of the table `TaxidInfo` where `taxid` or `parent` is at [`WIDE_FROM`]
    /// or later ([`Layout::wide`]): what SQLite's automatic index needs of the columns from there
    /// on ([`WideCols`]); empty for another statement.
    fn wide_cols(&self) -> WideCols {
        if self.layout().wide.is_none() {
            return WideCols::default();
        }
        WideCols {
            defaults: (self.values.iter().skip(WIDE_FROM as usize))
                .map(|(_, default)| Dflt::of(default.as_ref()))
                .collect(),
            ipk: self.ipk(),
        }
    }

    /// Of the statement of the table `TaxidInfo`: what fails SQLite's schema load in the words
    /// this reader reads (a table made `AS SELECT`, more columns than [`MAX_COLUMNS`]).
    fn table_fails(&self) -> Option<&'static str> {
        if !self.is_taxid_info() {
            None
        } else if self.deep {
            Some("parser stack overflow")
        } else if self.table == TableTail::AsSelect {
            Some("a table made AS SELECT")
        } else if self.cols.n > MAX_COLUMNS {
            Some("too many columns on TaxidInfo")
        } else if self.without_rowid && self.cols.pk == Pk::None {
            // SQLite 3.26.0: src/build.c:2000-2002 (sqlite3EndTable)
            Some("PRIMARY KEY missing on table TaxidInfo")
        } else {
            None
        }
    }

    /// The tail ends before its end: not read.
    fn cut_tail(&mut self) {
        if self.is_taxid_info() {
            self.table = TableTail::Done(false);
        } else {
            self.tail = Tail::Done(None);
        }
    }

    /// A word (`quoted` false) or a quoted name `tok` of the table's tail.
    fn table_token(&mut self, tok: &[u8], quoted: bool) {
        let word = |w: &[u8]| !quoted && tok == w;
        self.table = match self.table {
            TableTail::List { depth: 1, at } => {
                let next = self.cols.token(at, tok, quoted);
                if at == Def::Start && next == Def::Type && self.names.len() < MAX_COLUMNS as usize
                {
                    self.names.push((tok.to_vec(), false));
                }
                TableTail::List { depth: 1, at: next }
            }
            TableTail::List {
                depth,
                at: at @ Def::PkList { terms, start, .. },
            } if depth >= 2 => {
                // the stack the first term's name, or its `COLLATE`'s name, pushes
                let open = depth - 2;
                let deep = if start {
                    open + 1 > PK_STACK
                } else {
                    word(b"collate") && open + 3 > PK_STACK
                };
                if start && self.pk_terms.len() < MAX_COLUMNS as usize {
                    self.pk_terms.push(tok.to_vec());
                }
                let at = self.cols.token(at, tok, quoted);
                TableTail::List {
                    depth,
                    at: match at {
                        Def::PkList { terms: 1, .. } if deep => Def::PkList {
                            terms: 1,
                            name: false,
                            start: false,
                        },
                        at => at,
                    },
                }
            }
            TableTail::List { depth, at } => {
                if at == Def::Type {
                    self.cols.type_token(None, false);
                }
                TableTail::List { depth, at }
            }
            TableTail::After { without: false } if word(b"without") => {
                TableTail::After { without: true }
            }
            TableTail::After { without: true } if word(b"rowid") => {
                self.without_rowid = true;
                TableTail::After { without: false }
            }
            TableTail::Open if word(b"as") => TableTail::AsSelect,
            _ => TableTail::Done(false),
        };
    }

    /// A token of the table's tail that is not a word or a quoted name, starting with `a`.
    fn table_punct(&mut self, a: u8) {
        self.table = match (self.table, a) {
            (TableTail::Open, b'(') => TableTail::List {
                depth: 1,
                at: Def::Start,
            },
            (TableTail::List { depth: 1, .. }, b',' | b')') => {
                let integer = self.cols.end_def();
                self.end_column_def(integer);
                if a == b',' {
                    TableTail::List {
                        depth: 1,
                        at: Def::Start,
                    }
                } else {
                    TableTail::After { without: false }
                }
            }
            (
                TableTail::List {
                    depth: 1,
                    at: Def::TableCons(Last::Key),
                },
                b'(',
            ) => TableTail::List {
                depth: 2,
                at: Def::PkList {
                    terms: 0,
                    name: false,
                    start: true,
                },
            },
            (
                TableTail::List {
                    depth: 2,
                    at: Def::PkList { terms, name, .. },
                },
                b',' | b')',
            ) => {
                if a == b',' {
                    TableTail::List {
                        depth: 2,
                        at: Def::PkList {
                            terms,
                            name,
                            start: true,
                        },
                    }
                } else {
                    self.cols.pk = Pk::Table { terms, name };
                    TableTail::List {
                        depth: 1,
                        at: Def::TableCons(Last::Other),
                    }
                }
            }
            // SQLite 3.26.0: parse.y:968, src/build.c:1379-1393 (sqlite3AddPrimaryKey skips the
            // term's `COLLATE`s, then takes a text or a name: `(`s around it are no node; a `(`
            // after the name makes a function); [`PK_STACK`]
            (
                TableTail::List {
                    depth,
                    at: Def::PkList { terms, name, start },
                },
                b'(',
            ) if depth >= 2 => TableTail::List {
                depth: depth + 1,
                at: Def::PkList {
                    terms,
                    name: (start || terms != 1) && name,
                    start,
                },
            },
            (
                TableTail::List {
                    depth,
                    at: Def::PkList { terms, name, start },
                },
                b')',
            ) if depth > 2 => TableTail::List {
                depth: depth - 1,
                // `()` is a syntax error; the `)` after the first term's name pushes `depth`
                at: Def::PkList {
                    terms: if start { terms + 1 } else { terms },
                    name: name && !start && (terms > 1 || depth <= PK_STACK),
                    start: false,
                },
            },
            (
                TableTail::List {
                    depth,
                    at: Def::PkList { terms, .. },
                },
                _,
            ) if depth >= 2 && a != b';' => TableTail::List {
                depth,
                // an expression, not a name: no column of the table
                at: Def::PkList {
                    terms,
                    name: false,
                    start: false,
                },
            },
            (TableTail::List { depth, at }, b'(') => {
                if at == Def::Type {
                    self.cols.type_token(None, false);
                }
                TableTail::List {
                    depth: depth + 1,
                    at,
                }
            }
            (TableTail::List { depth, at }, b')') => TableTail::List {
                depth: depth - 1,
                at,
            },
            (TableTail::List { depth, at }, _) if a != b';' => TableTail::List { depth, at },
            (TableTail::After { without: false }, b';') => TableTail::Done(true),
            _ => TableTail::Done(false),
        };
    }

    /// Of an index's statement: the name of its table, if read, whether the index is of NCBI's
    /// form (on the columns `parent` and then `taxid` of `TaxidInfo`) and whether its first column
    /// is `parent`, both of a statement that the list of columns ends, and the collations of the
    /// `COLLATE`s of its first two columns ([`CreateWords::coll`]), which decide with the table's
    /// whether the query uses it ([`Schema::plan`]).
    fn index_form(&self) -> (Option<&[u8]>, bool, bool, [Option<Coll>; 2]) {
        let whole = self.tail == Tail::Done(Some(true));
        let on = self.on.as_deref();
        let taxid_info = whole && on == Some(b"taxidinfo".as_slice());
        (
            on,
            taxid_info && self.ncbi,
            taxid_info && self.parent_first,
            self.coll,
        )
    }

    /// A word (`quoted` false) or a quoted name of the tail ends; its text is in `tok`.
    fn tail_token(&mut self, quoted: bool) {
        let tok = std::mem::take(&mut self.tok);
        let gap = std::mem::take(&mut self.gap);
        if self.is_taxid_info() {
            self.table_token(&tok, quoted);
            return;
        }
        if self.is_virtual_taxid_info() {
            // SQLite 3.26.0: parse.y `create_vtab ::= createkw VIRTUAL TABLE ifnotexists nm dbnm
            // USING nm`
            self.tail = match self.tail {
                Tail::On if !quoted && tok.eq_ignore_ascii_case(b"using") => Tail::Table,
                Tail::Table => {
                    self.on = Some(tok);
                    Tail::Done(None)
                }
                _ => Tail::Done(None),
            };
            return;
        }
        let word = |w: &[u8]| !quoted && tok == w;
        // the quote is still the token's ([`CreateWords::end_name`], [`CreateWords::end`])
        let string = quoted && matches!(self.lex, Lex::Quoted { close: 0x27, .. });
        self.tail = match self.tail {
            Tail::On if word(b"on") => Tail::Table,
            Tail::Table => {
                self.on = Some(tok);
                Tail::Open
            }
            Tail::List { depth, col, at } => Tail::List {
                depth,
                col,
                at: self.term_token(col, at, (&tok, quoted, string), gap),
            },
            Tail::After if word(b"where") => Tail::Done(Some(false)),
            _ => Tail::Done(None),
        };
    }

    /// The entries of SQLite's parser stack that column `col` of an index's list holds for its
    /// frames ([`INDEX_STACK`]).
    fn term_stack(&self, col: u32) -> u32 {
        let base = if col > 0 { 2 } else { 0 };
        let open = |f: &Frame| if *f == Frame::Paren { 1 } else { 3 };
        base + self.frames.iter().map(open).sum::<u32>()
    }

    /// A word or a quoted name `tok` (`quoted`, `string` for a text in `'`) of column `col` of
    /// an index's list at `at`, `gap` after white space or a comment ([`Column`]).
    fn term_token(
        &mut self,
        col: u32,
        at: Column,
        (tok, quoted, string): (&[u8], bool, bool),
        gap: bool,
    ) -> Column {
        let word = |w: &[u8]| !quoted && tok == w;
        let fits = |push: u32| self.term_stack(col) + push <= INDEX_STACK;
        // no function around the name: a `COLLATE` is the root's
        let root = self.frames.iter().all(|f| *f == Frame::Paren);
        match at {
            Column::Start { func: true } if word(b"distinct") || word(b"all") => {
                Column::Start { func: false }
            }
            Column::Start { .. } if !fits(1) || (string && !root) => Column::Other,
            Column::Start { .. } => {
                let want: &[u8] = if col == 0 { b"parent" } else { b"taxid" };
                self.term = tok.to_vec();
                Column::Name {
                    term: Term {
                        hit: tok == want,
                        string,
                        coll: None,
                    },
                    call: if string { None } else { Frame::skipped(tok) },
                }
            }
            Column::Name { term, .. } if word(b"collate") && term.string && term.coll.is_some() => {
                Column::Other
            }
            Column::Name { term, .. } if word(b"collate") => Column::Collate { term },
            Column::Collate { term } if fits(3) => Column::Name {
                term: Term {
                    coll: if root { Some(Coll::of(tok)) } else { term.coll },
                    ..term
                },
                call: None,
            },
            Column::Name { term, .. }
                if self.frames.is_empty() && (word(b"asc") || word(b"desc")) =>
            {
                Column::Ordered(term)
            }
            Column::Prob { term, prob } => match prob.word(tok, quoted, gap) {
                Some(prob) => Column::Prob { term, prob },
                None => Column::Other,
            },
            _ => Column::Other,
        }
    }

    /// A `(` of column `col` of an index's list at `at`: it nests the term before its name, opens
    /// a function SQLite skips right after its name, or nests `likelihood`'s second argument.
    fn term_open(&mut self, col: u32, at: Column) -> Column {
        let stack = self.term_stack(col);
        let (frame, push) = match at {
            Column::Start { .. } => (Frame::Paren, 1),
            Column::Name {
                call: Some(frame), ..
            } => (frame, 3),
            Column::Prob { term, mut prob } if prob.at == NumAt::Before => {
                prob.open += 1;
                return if stack + 2 + prob.open <= INDEX_STACK {
                    Column::Prob { term, prob }
                } else {
                    Column::Other
                };
            }
            _ => return Column::Other,
        };
        if stack + push > INDEX_STACK {
            return Column::Other;
        }
        self.frames.push(frame);
        Column::Start {
            func: frame != Frame::Paren,
        }
    }

    /// A `)` inside column `col` of an index's list at `at`: it closes the frame on top, or a
    /// `(` around `likelihood`'s second argument.
    fn term_close(&mut self, col: u32, at: Column) -> Column {
        let stack = self.term_stack(col);
        match at {
            Column::Name { term, .. } if stack + 2 <= INDEX_STACK => match self.frames.last() {
                Some(Frame::Paren | Frame::Unlikely) => {
                    self.frames.pop();
                    Column::Name { term, call: None }
                }
                // `likelihood(` with one argument fails the load
                _ => Column::Other,
            },
            Column::Prob { term, mut prob } if prob.float() => {
                if prob.open == 0 {
                    // `likelihood`'s own `)`
                    if prob.value() > 1.0 {
                        return Column::Other;
                    }
                    self.frames.pop();
                    return Column::Name { term, call: None };
                }
                if stack + 2 + prob.open + 2 > INDEX_STACK {
                    return Column::Other;
                }
                prob.open -= 1;
                prob.at = NumAt::After;
                Column::Prob { term, prob }
            }
            _ => Column::Other,
        }
    }

    /// A token `a` of one character other than `(` and `)` inside column `col` of an index's
    /// list at `at`, `gap` after white space or a comment: a `,` before `likelihood`'s second
    /// argument, or a character of its number.
    fn term_punct(&mut self, col: u32, at: Column, a: u8, gap: bool) -> Column {
        let stack = self.term_stack(col);
        match at {
            Column::Name { term, .. }
                if a == b','
                    && self.frames.last() == Some(&Frame::Likelihood)
                    && stack + 2 <= INDEX_STACK =>
            {
                Column::Prob {
                    term,
                    prob: Prob::new(),
                }
            }
            Column::Prob { term, prob }
                if prob.at != NumAt::Before || stack + 2 + prob.open < INDEX_STACK =>
            {
                match prob.punct(a, gap) {
                    Some(prob) => Column::Prob { term, prob },
                    None => Column::Other,
                }
            }
            _ => Column::Other,
        }
    }

    /// A token of the tail that is not a word or a quoted name, starting with `a`.
    fn tail_punct(&mut self, a: u8) {
        let gap = std::mem::take(&mut self.gap);
        if self.is_taxid_info() {
            self.table_punct(a);
            return;
        }
        self.tail = match (self.tail, a) {
            (Tail::Open, b'(') => {
                self.ncbi = true;
                self.frames.clear();
                Tail::List {
                    depth: 1,
                    col: 0,
                    at: Column::Start { func: false },
                }
            }
            (Tail::List { depth, col, at }, b'(') => Tail::List {
                depth: depth + 1,
                col,
                at: self.term_open(col, at),
            },
            (Tail::List { depth: 1, col, at }, b',' | b')') => {
                let plain = match at {
                    Column::Name { term, .. } => Some((term, false)),
                    Column::Ordered(term) => Some((term, true)),
                    _ => None,
                };
                if let Some(coll) = self.coll.get_mut(col as usize) {
                    *coll = plain.and_then(|(term, _)| term.coll);
                }
                if self.columns.len() < MAX_COLUMNS as usize {
                    let name = std::mem::take(&mut self.term);
                    self.columns
                        .push((plain.map(|_| name), plain.and_then(|(term, _)| term.coll)));
                }
                if col == 0 {
                    self.parent_first = matches!(plain, Some((term, _)) if term.hit);
                }
                self.ncbi &= col < 2 && matches!(plain, Some((term, false)) if term.hit);
                self.frames.clear();
                if a == b',' {
                    Tail::List {
                        depth: 1,
                        col: col + 1,
                        at: Column::Start { func: false },
                    }
                } else {
                    self.ncbi &= col == 1;
                    Tail::After
                }
            }
            (Tail::List { depth, col, at }, b')') => Tail::List {
                depth: depth - 1,
                col,
                at: self.term_close(col, at),
            },
            (Tail::List { depth, col, at }, _) if a != b';' => Tail::List {
                depth,
                col,
                at: self.term_punct(col, at, a, gap),
            },
            (Tail::After, b';') => Tail::Done(Some(true)),
            _ => Tail::Done(None),
        };
    }

    fn decided(&self) -> bool {
        matches!(
            self.step,
            Step::Fails
                | Step::Makes { .. }
                | Step::TwoPart { .. }
                | Step::MakesNothing
                | Step::Keeps
        )
    }

    /// The text starts with `create `.
    fn is_create(&self) -> bool {
        self.prefix == 7
    }

    /// The next unit of the text ([`SchemaText`]): ASCII as it is; 0 ends the text.
    fn unit(&mut self, c: u32) {
        if self.decided() && !self.in_tail() {
            return;
        }
        if c == 0 {
            self.end();
        } else if self.prefix < 7 {
            if ascii(c).to_ascii_lowercase() == b"create "[self.prefix] {
                self.prefix += 1;
            } else {
                self.step = Step::Keeps;
            }
        } else {
            if matches!(self.table, TableTail::List { .. }) && self.is_taxid_info() {
                SchemaText::new(self.enc).text_byte(c, &mut self.def);
            }
            self.token(c);
        }
    }

    /// The end of a definition of the table's list, whose last unit is the `,` or `)` after it:
    /// the default of a column ([`column_default`]) and whether its declared type is `INTEGER`
    /// (`integer`), up to [`MAX_COLUMNS`] columns (more fail the load).
    fn end_column_def(&mut self, integer: bool) {
        let n = self.cols.n as usize;
        if self.values.len() < n && n <= MAX_COLUMNS as usize {
            let def = &self.def[..self.def.len().saturating_sub(1)];
            let value = column_default(def, self.enc == Enc::Utf8, n == 1).unwrap_or_else(|_| {
                self.deep = true;
                (Aff::Blob, None)
            });
            self.own_colls.push(def_collations(def, false).remove(0));
            self.sizes.push(column_size(def));
            self.values.push(value);
            if let Some(c) = self.names.get_mut(n - 1) {
                c.1 = integer;
            }
        } else if self.pk_colls.is_empty() && !self.pk_terms.is_empty() {
            self.pk_colls = def_collations(&self.def, true);
            self.pk_desc = first_term_desc(&self.def);
        }
        self.def.clear();
    }

    /// The token at the current step is the name of the object.
    fn at_name(&self) -> bool {
        matches!(self.step, Step::Kind(_) | Step::Name(_))
    }

    fn token(&mut self, c: u32) {
        let a = ascii(c);
        let space = matches!(a, b'\t' | b'\n' | 0x0c | b'\r' | b' ');
        let letter = a.is_ascii_alphabetic() || a == b'_';
        match self.lex {
            Lex::Space if space || a == 0x0b => self.gap = true,
            Lex::Line => {
                self.gap = true;
                if a == b'\n' {
                    self.lex = Lex::Space;
                }
            }
            Lex::Block { star } => {
                self.gap = true;
                self.lex = if star && a == b'/' {
                    Lex::Start
                } else {
                    Lex::Block { star: a == b'*' }
                };
            }
            Lex::Minus if a == b'-' => {
                self.gap = true;
                self.lex = Lex::Line;
            }
            Lex::Slash if a == b'*' => {
                self.gap = true;
                self.lex = Lex::Block { star: false };
            }
            // A `-` or `/` that starts no comment is a token of its own; `c` starts the next.
            Lex::Minus | Lex::Slash => {
                self.punct(if self.lex == Lex::Minus { b'-' } else { b'/' });
                self.lex = Lex::Start;
                if !self.decided() || self.in_tail() {
                    self.token(c);
                }
            }
            Lex::Quoted { close, closing } => {
                if closing && c == close {
                    self.enc_name(c);
                    self.lex = Lex::Quoted {
                        close,
                        closing: false,
                    };
                } else if closing {
                    self.end_name();
                    self.lex = Lex::Start;
                    if !self.decided() || self.in_tail() {
                        self.token(c);
                    }
                } else if c == close && a == b']' {
                    self.end_name();
                    self.lex = Lex::Start;
                } else if c == close {
                    self.lex = Lex::Quoted {
                        close,
                        closing: true,
                    };
                } else {
                    self.enc_name(c);
                }
            }
            Lex::Word if letter || a.is_ascii_digit() || a == b'$' || a == 0x80 => {
                if self.at_name() || self.in_tail() {
                    self.enc_name(c);
                }
                if !letter {
                    self.keyword = false;
                } else if let Some(w) = self.word.get_mut(self.word_len) {
                    *w = a.to_ascii_lowercase();
                }
                self.word_len += 1;
            }
            Lex::Word => {
                if self.in_tail() {
                    self.tail_token(false);
                } else {
                    self.end_word();
                }
                if !self.decided() || self.in_tail() {
                    self.lex = Lex::Start;
                    self.token(c);
                }
            }
            Lex::Start | Lex::Space => {
                if space {
                    self.gap = true;
                    self.lex = Lex::Space;
                } else if a == b'-' {
                    self.lex = Lex::Minus;
                } else if a == b'/' {
                    self.lex = Lex::Slash;
                } else if self.in_tail() {
                    if letter || a == 0x80 {
                        self.lex = Lex::Word;
                        self.tok.clear();
                        self.token(c);
                    } else if matches!(a, b'"' | b'\'' | b'`' | b'[') {
                        self.tok.clear();
                        self.lex = Lex::Quoted {
                            close: u32::from(if a == b'[' { b']' } else { a }),
                            closing: false,
                        };
                    } else {
                        self.tail_punct(a);
                    }
                } else if matches!(self.step, Step::Named { .. }) {
                    // the token after the name, which an index's tail reads again
                    self.other_token(a);
                    if self.in_tail() {
                        self.token(c);
                    }
                } else if letter || a == 0x80 {
                    self.lex = Lex::Word;
                    self.word_len = 0;
                    self.keyword = true;
                    self.name.clear();
                    self.token(c);
                } else if self.at_name() && matches!(a, b'"' | b'\'' | b'`' | b'[') {
                    self.name.clear();
                    self.lex = Lex::Quoted {
                        close: u32::from(if a == b'[' { b']' } else { a }),
                        closing: false,
                    };
                } else {
                    self.other_token(a);
                }
            }
        }
    }

    fn enc_name(&mut self, c: u32) {
        if self.in_tail() && self.is_virtual_taxid_info() {
            return SchemaText::new(self.enc).text_byte(c, &mut self.tok);
        }
        let out = if self.in_tail() {
            &mut self.tok
        } else {
            &mut self.name
        };
        SchemaText::new(self.enc).name_byte(c, out);
    }

    /// A token of one character `a` that is not a word or a quoted name: in the tail, or after
    /// the name, where an index's tail reads it again.
    fn punct(&mut self, a: u8) {
        if !self.in_tail() {
            self.other_token(a);
        }
        if self.in_tail() {
            self.tail_punct(a);
        }
    }

    /// A token that is not a word or a quoted name, starting with `a`: after the name, `.` makes
    /// it a two-part name and anything else ends the words read; anywhere else it is a syntax
    /// error.
    fn other_token(&mut self, a: u8) {
        self.step = match self.step {
            Step::Named { object, exists } if a == b'.' => Step::TwoPart { object, exists },
            Step::Named { object, exists } => Step::Makes { object, exists },
            _ => Step::Fails,
        };
    }

    /// The end of a quoted name.
    fn end_name(&mut self) {
        if self.in_tail() {
            self.tail_token(true);
            return;
        }
        self.step = match self.step {
            Step::Kind(object) => Step::Named {
                object,
                exists: false,
            },
            Step::Name(object) => Step::Named {
                object,
                exists: true,
            },
            step => step,
        };
    }

    fn end_word(&mut self) {
        let buf = self.word;
        let word = match buf.get(..self.word_len) {
            Some(word) if self.keyword => word,
            _ => b"",
        };
        self.step = match (self.step, word) {
            (Step::Kind(object), b"if") => Step::If(object),
            (Step::Kind(_) | Step::Name(_), _) => {
                self.end_name();
                return;
            }
            (Step::Create, b"temp" | b"temporary") => Step::Temp,
            (Step::Create, b"unique") => {
                self.unique = true;
                Step::Unique
            }
            (Step::Create, b"virtual") => Step::Virtual,
            (Step::Create, b"table") => Step::Kind(Object::Table),
            (Step::Create, b"view") => Step::Kind(Object::View),
            (Step::Virtual, b"table") => Step::Kind(Object::Virtual),
            (Step::Temp, b"table") => Step::Kind(Object::TempTable),
            (Step::Temp, b"view") => Step::Kind(Object::TempView),
            (Step::Create | Step::Unique, b"index") => Step::Kind(Object::Index),
            (Step::Create | Step::Temp, b"trigger") => Step::Keeps,
            (Step::If(object), b"not") => Step::Not(object),
            (Step::Not(object), b"exists") => Step::Name(object),
            _ => Step::Fails,
        };
    }

    /// The end of the text: a statement that stops before its name is incomplete, which SQLite's
    /// parser refuses, as is a quoted name without its closing quote.
    fn end(&mut self) {
        if self.in_tail() {
            match self.lex {
                Lex::Word => self.tail_token(false),
                Lex::Quoted { closing: true, .. } => self.tail_token(true),
                Lex::Quoted { .. } => self.cut_tail(),
                Lex::Minus => self.tail_punct(b'-'),
                Lex::Slash => self.tail_punct(b'/'),
                _ => {}
            }
            if self.is_taxid_info() {
                self.table = match self.table {
                    TableTail::After { without: false } => TableTail::Done(true),
                    TableTail::Done(done) => TableTail::Done(done),
                    TableTail::AsSelect => TableTail::AsSelect,
                    _ => TableTail::Done(false),
                };
                return;
            }
            self.tail = match self.tail {
                Tail::After => Tail::Done(Some(true)),
                Tail::Done(done) => Tail::Done(done),
                _ => Tail::Done(None),
            };
            return;
        }
        if self.decided() {
            return;
        }
        if self.prefix < 7 {
            self.step = Step::Keeps;
            return;
        }
        match self.lex {
            Lex::Word => self.end_word(),
            Lex::Quoted { closing: true, .. } => self.end_name(),
            _ => {}
        }
        self.step = match self.step {
            Step::Named { object, exists } => Step::Makes { object, exists },
            step if self.decided() => step,
            _ => Step::Fails,
        };
        if self.in_tail() {
            self.cut_tail();
        }
    }

    /// What the statement does when the row's root page is 1: [`Step::Fails`],
    /// [`Step::MakesNothing`] or [`Step::Keeps`].
    fn page_1(&self) -> Step {
        match self.step {
            Step::Keeps
            | Step::Makes {
                object: Object::Index,
                ..
            } => Step::Keeps,
            Step::Makes { exists, .. }
            | Step::TwoPart {
                object:
                    Object::Table
                    | Object::View
                    | Object::Virtual
                    | Object::TempTable
                    | Object::TempView,
                exists,
            } => {
                if exists {
                    Step::MakesNothing
                } else {
                    Step::Fails
                }
            }
            _ => Step::Fails,
        }
    }
}

/// The `sql` column of a `sqlite_master` row as SQLite's schema load reads it, fed the bytes of the
/// column in pieces: one [`SchemaText`] gives its units to the [`CreateWords`] of the text; a NUL
/// ends the text.
struct SqlColumn {
    chars: SchemaText,
    small: Small,
    /// The first unit of the text, 0 for a text that a NUL starts.
    first: Option<u32>,
    ended: bool,
    words: CreateWords,
}

/// What the schema load does with the `sql` of a row ([`SqlColumn::finish`]).
enum Sql {
    /// NULL or empty (a NUL first): the row can set the root page of an index made before.
    Empty,
    /// A text that does not start with `create `, or a number.
    Other,
    /// A `create ` statement (boxed: [`CreateWords`] is some hundred bytes, the other variants
    /// none).
    Create(Box<CreateWords>),
}

impl SqlColumn {
    fn new(enc: Enc) -> SqlColumn {
        SqlColumn {
            chars: SchemaText::new(enc),
            small: Small::new(),
            first: None,
            ended: false,
            words: CreateWords::new(enc),
        }
    }

    fn push(&mut self, b: &[u8]) {
        self.small.push(b);
        for &c in b {
            if self.ended {
                return;
            }
            if let Some(u) = self.chars.byte(c) {
                self.unit(u);
            }
        }
    }

    fn unit(&mut self, u: u32) {
        self.first.get_or_insert(u);
        if u == 0 {
            self.ended = true;
            self.words.end();
            return;
        }
        self.words.unit(u);
    }

    /// The text of a column of serial type `t`, whose bytes are all pushed.
    fn finish(mut self, t: u32) -> Sql {
        if t < 12 {
            return if is_null(t, &self.small) {
                Sql::Empty
            } else {
                Sql::Other
            };
        }
        if let Some(u) = self.chars.finish().filter(|_| !self.ended) {
            self.unit(u);
        }
        self.words.end();
        match self.first {
            None | Some(0) => Sql::Empty,
            _ if !self.words.is_create() => Sql::Other,
            _ => Sql::Create(Box::new(self.words)),
        }
    }
}

/// A column of serial type `t` whose bytes are in `small` reads as NULL: the NULL types, and a
/// real that is not a number (SQLite reads such a real as NULL, src/vdbeaux.c:3577).
fn is_null(t: u32, small: &Small) -> bool {
    matches!(t, 0 | 10 | 11)
        || (t == 7 && f64::from_bits(be_uint(&small.buf[..small.len])).is_nan())
}

// SQLite 3.26.0: src/legacy.c:91 (sqlite3_exec hands the callback each column as text),
// src/vdbemem.c:378 (sqlite3VdbeMemStringify), src/build.c:420-434 (sqlite3FindIndex, by
// sqlite3StrICmp)
/// The `name` column of a `sqlite_master` row as SQLite's schema load gets it, fed the bytes of the
/// column in pieces: NULL, or its text up to a NUL, with ASCII in lower case
/// ([`SchemaText::name_byte`]). The text of an integer is its decimal digits, that of a real the
/// text SQLite writes for it ([`real_text`]).
struct NameColumn {
    chars: SchemaText,
    small: Small,
    name: Vec<u8>,
    ended: bool,
}

impl NameColumn {
    fn new(enc: Enc) -> NameColumn {
        NameColumn {
            chars: SchemaText::new(enc),
            small: Small::new(),
            name: Vec::new(),
            ended: false,
        }
    }

    fn push(&mut self, b: &[u8]) {
        self.small.push(b);
        for &c in b {
            if let Some(u) = self.chars.byte(c).filter(|_| !self.ended) {
                self.unit(u);
            }
        }
    }

    fn unit(&mut self, u: u32) {
        if u == 0 {
            self.ended = true;
        } else {
            self.chars.name_byte(u, &mut self.name);
        }
    }

    /// The name of a column of serial type `t`: `None` for a NULL.
    fn finish(mut self, t: u32) -> Option<Vec<u8>> {
        match t {
            _ if is_null(t, &self.small) => None,
            12.. => {
                if let Some(u) = self.chars.finish().filter(|_| !self.ended) {
                    self.unit(u);
                }
                Some(self.name)
            }
            7 => {
                let mut name = Vec::new();
                let r = f64::from_bits(be_uint(&self.small.buf[..self.small.len]));
                real_text(r, &mut |c| self.chars.name_byte(u32::from(c), &mut name));
                Some(name)
            }
            _ => Some(
                self.small
                    .int(t)
                    .map_or_else(Vec::new, |v| v.to_string().into_bytes()),
            ),
        }
    }
}

/// A name among the tables of the main schema ([`Schema`]).
#[derive(Clone, Debug, PartialEq)]
enum Named {
    /// A table at this root page, its columns `taxid` and `parent` where its statement puts them,
    /// what the automatic index needs of a wide table's columns, and the affinities and the
    /// defaults of `taxid` and `parent`.
    Table(i32, Layout, WideCols, KeyCols),
    /// A view, which this reader does not read.
    View,
    /// A virtual table, which this reader does not read, and the name of its module.
    Virtual(Vec<u8>),
}

/// An index of the schema load ([`Schema::indexes`]).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Index {
    /// The root page, as the schema load takes it (a later row of the index's name can set it).
    root: i32,
    /// An index of `TaxidInfo` of NCBI's form, `(parent, taxid)`, that the list of columns ends.
    ncbi: bool,
    /// An index of `TaxidInfo` whose first column is `parent`, that the list of columns ends.
    parent_first: bool,
    /// The collations of the `COLLATE`s of the first two columns ([`CreateWords::index_form`]).
    coll: [Option<Coll>; 2],
    /// Of an index of a [`KeyedTable`], that the list of columns ends.
    read: Option<IndexRead>,
}

/// What SQLite's schema load makes of the `sqlite_master` rows, as far as NCBI's query reads it:
/// the names of the tables of the main schema (tables, views and virtual tables) and of the
/// temporary schema, by the names in the statements, and the indexes in load order.
struct Schema {
    /// The tables, views and virtual tables of the main schema, by name
    /// ([`SchemaText::name_byte`]).
    main: HashMap<Vec<u8>, Named>,
    /// The tables (`false`) and views (`true`) that `CREATE TEMP` puts into the temporary schema,
    /// which SQLite's name lookup searches before the main schema; that schema is empty, so a
    /// table there has no page to read.
    temp: HashMap<Vec<u8>, bool>,
    /// The indexes by name: their places in `indexes`.
    index_names: HashMap<Vec<u8>, usize>,
    /// The indexes in load order.
    indexes: Vec<Index>,
    /// Of the table `TaxidInfo` of the main schema ([`CreateWords::keyed_table`]).
    keyed: Option<KeyedTable>,
}

impl Schema {
    fn new() -> Schema {
        // The schema load makes `sqlite_master` first (src/prepare.c:203-222).
        Schema {
            main: HashMap::from([(
                b"sqlite_master".to_vec(),
                Named::Table(1, NCBI_LAYOUT, WideCols::default(), NCBI_KEY_COLS),
            )]),
            temp: HashMap::new(),
            index_names: HashMap::new(),
            indexes: Vec::new(),
            keyed: None,
        }
    }

    // SQLite 3.26.0: src/prepare.c:75-131 (sqlite3InitCallback), src/build.c:874-891 (a TEMP
    // table goes into the temporary schema while the main schema loads), :946-958
    // (sqlite3StartTable, also of a view and a virtual table: a name the schema has as a table or
    // an index fails), src/build.c:3150-3200 (sqlite3CreateIndex: the table, looked up in the main
    // schema, must be a table there: "no such table", "views may not be indexed", "virtual tables
    // may not be indexed") and :3555-3585
    /// The schema load of a row whose `name` is `name` (`None` for a NULL), whose root page is not
    /// NULL, and whose `sql` is `sql`. A `create ` statement makes its object in its schema: a
    /// table, a view or a virtual table whose name a table, view, virtual table or index of the
    /// main schema has already, a temporary table or view whose name the temporary schema has
    /// already, or an index whose name an index has already, fails the load, unless the
    /// statement says `IF NOT EXISTS`, which then makes nothing (but for a table of an index's
    /// name); an index on a name that is not a table of the main schema fails it. A row with a
    /// NULL or empty `sql` sets the root page of the index of its name, if there is one, by
    /// `sqlite3GetInt32` (a text that gives no integer fails the load: "invalid rootpage"); with a
    /// NULL name it fails the load. Another non-empty text (one that does not start with
    /// `create `, or a number) fails the load, whatever the name.
    fn load_row(
        &mut self,
        name: Option<Vec<u8>>,
        root: RootText,
        sql: Sql,
    ) -> Result<(), ReadError> {
        let failed = |what: &str| Err(corrupt(&format!("the schema load fails: {what}")).into());
        let words = match sql {
            Sql::Create(words) => words,
            Sql::Other => return failed("a text that is not a statement"),
            Sql::Empty if name.is_none() => return failed("a row without a name or a statement"),
            Sql::Empty => {
                if let Some(&at) = self.index_names.get(&name.unwrap_or_default()) {
                    let Some(page) = root.0 else {
                        return failed("invalid rootpage");
                    };
                    self.indexes[at].root = page;
                }
                return Ok(());
            }
        };
        // A table made on page 1 is taken for sqlite_master (NCBI BLAST+ 2.17.0 on extra rows of
        // the taxfilter file: line RL4 probes xtab1, xtemp1, xview1, xvt1, xtabif1 warn and expand
        // nothing, xtabine1, xviewine1, xvtine1, xidx1, xtrg1, u16swal expand as on the intact
        // file).
        if root.atoi() == 1 {
            match words.page_1() {
                Step::Fails => return failed("a table of sqlite_master on page 1"),
                Step::MakesNothing => return Ok(()),
                _ => {}
            }
        }
        let Step::Makes { object, exists } = words.step else {
            return match words.step {
                Step::Keeps => Ok(()),
                _ => failed("a statement that SQLite does not parse"),
            };
        };
        let twice = |what: &str| if exists { Ok(()) } else { failed(what) };
        match object {
            Object::Table | Object::View | Object::Virtual => {
                if self.main.contains_key(&words.name) {
                    return twice("a table made twice");
                }
                if self.index_names.contains_key(&words.name) {
                    return failed("a table of an index's name");
                }
                if let Some(what) = words.table_fails() {
                    return failed(what);
                }
                if words.is_taxid_info() {
                    self.keyed = words.keyed_table();
                }
                let named = match object {
                    Object::Table => Named::Table(
                        root.atoi(),
                        words.layout(),
                        words.wide_cols(),
                        words.key_cols(),
                    ),
                    Object::Virtual if words.name != b"taxidinfo" => Named::Virtual(Vec::new()),
                    Object::Virtual => match words.on {
                        Some(module) => Named::Virtual(module),
                        None => return failed("a virtual table without a module"),
                    },
                    _ => Named::View,
                };
                self.main.insert(words.name, named);
            }
            Object::TempTable | Object::TempView => {
                if self.temp.contains_key(&words.name) {
                    return twice("a temporary table made twice");
                }
                self.temp.insert(words.name, object == Object::TempView);
            }
            Object::Index => {
                let (on, ncbi, parent_first, coll) = words.index_form();
                match on.map(|on| self.main.get(on)) {
                    Some(None) => return failed("an index on no table"),
                    Some(Some(Named::View)) => return failed("an index on a view"),
                    Some(Some(Named::Virtual(_))) => return failed("an index on a virtual table"),
                    _ => {}
                }
                if self.index_names.contains_key(&words.name) {
                    return twice("an index made twice");
                }
                let whole = words.tail == Tail::Done(Some(true));
                let read = (self.keyed.as_ref())
                    .filter(|_| whole && words.on.as_deref() == Some(b"taxidinfo"))
                    .map(|key| key.index(&words));
                self.index_names.insert(words.name, self.indexes.len());
                self.indexes.push(Index {
                    root: root.atoi(),
                    ncbi,
                    parent_first,
                    coll,
                    read,
                });
            }
        }
        Ok(())
    }

    // SQLite 3.26.0: src/build.c:452-470 (sqlite3FindTable: the temporary schema first),
    // src/build.c:3577-3581 (sqlite3CreateIndex puts a new index first), src/where.c:2208-2213
    // (whereLoopInsert keeps the first of equal costs), :2970-2972 (an index of root page 0 or
    // below is taken for the rowid); the collations ([`Coll`]): src/whereexpr.c:121-138
    // (exprCommute: the term `T.parent = D.taxid` compares under the collation of `D.taxid`),
    // src/select.c:2064-2067 and src/callback.c:204-216 (`D.taxid`, the column of `SELECT ?1`, has
    // none: `BINARY`), src/where.c:271-286 and :344-356 (whereScanNext, whereScanInit: the index's
    // column must have the term's collation, compared case-blind, but for the table's `INTEGER
    // PRIMARY KEY`, which is the rowid), src/wherecode.c:1330-1347 (an index taken for the rowid
    // seeks the table by `D.taxid`, opening no index: no collation of its columns is looked up)
    /// The plan of NCBI's query on `TaxidInfo`, looked up in the temporary schema, then in the
    /// main one: without the column `taxid` or `parent` none (src/resolve.c:470-490, "no such
    /// column", the query's columns in its order); an index loaded last of those that are NCBI's
    /// or that the query seeks by the parent at a root page of 0 or below, else the table, else
    /// none. The query seeks an index by the parent where its first column's collation (its own
    /// `COLLATE`, else that of the column `parent`) is `BINARY` or `parent` is the rowid; an index
    /// at a root page above 0, which the plan opens, also needs collations SQLite has on both
    /// columns (an index with another is left out). An index of NCBI's form is read before the
    /// primary key of a table made `WITHOUT ROWID` that starts with `parent`, which is sought
    /// without one, but not where that key is `parent` alone, or `parent` is the rowid (one row at
    /// most, src/where.c:2487-2497: it is sought). Where `taxid` or `parent` is at the 64th place or
    /// later, which no index is taken to hold (src/build.c:2060-2075), SQLite reads the rows beside
    /// the index; this reader reads the rows of a table with a rowid, else the index.
    /// Of a table made `WITHOUT
    /// ROWID`, which gets no automatic index (src/where.c:2882), where neither the key nor an index
    /// can be sought by the parent, the query reads the cheapest whole for each taxid
    /// ([`Self::keyed_plan`]).
    fn plan(&self) -> Plan {
        let name: &[u8] = b"taxidinfo";
        if let Some(&view) = self.temp.get(name) {
            return if view { Plan::View } else { Plan::Temp };
        }
        match self.main.get(name) {
            None => Plan::NoTable,
            Some(Named::View) => Plan::View,
            Some(Named::Virtual(module)) => {
                Plan::Virtual(String::from_utf8_lossy(module).into_owned())
            }
            Some(&Named::Table(_, layout, ..)) if layout.taxid == Col::Missing => {
                Plan::NoColumn(NO_SUCH_TAXID)
            }
            Some(&Named::Table(_, layout, ..)) if layout.parent == Col::Missing => {
                Plan::NoColumn(NO_SUCH_PARENT)
            }
            Some(&Named::Table(table, layout, ..)) if self.weighs(&layout) => {
                self.keyed_plan(table).0
            }
            Some(&Named::Table(table, layout, ..)) => {
                // the index has the query's parent first and can be sought by it
                let seeks = |ix: &Index| {
                    let coll = [
                        ix.coll[0].unwrap_or(layout.parent_coll),
                        ix.coll[1].unwrap_or(layout.taxid_coll),
                    ];
                    let term = layout.parent == Col::Rowid || coll[0] == Coll::Binary;
                    ix.parent_first && term && (ix.root <= 0 || !coll.contains(&Coll::Other))
                };
                let mut indexes = self.indexes.iter().rev();
                let index = indexes.find(|ix| seeks(ix) && (ix.ncbi || ix.root <= 0));
                match (index, layout.key) {
                    (_, Some(KeyHead::Parent(form))) if form.one => Plan::Key { root: table, form },
                    (Some(ix), _)
                        if ix.root <= 0
                            || (layout.parent != Col::Rowid && layout.wide.is_none()) =>
                    {
                        Plan::Index {
                            index: ix.root,
                            table,
                        }
                    }
                    (_, Some(KeyHead::Parent(form))) => Plan::Key { root: table, form },
                    _ if layout.parent == Col::Rowid => Plan::Row(table),
                    _ => Plan::Table(table),
                }
            }
        }
    }

    /// Whether SQLite's costs decide here what the query reads of the table ([`Self::keyed_plan`]):
    /// it cannot open the key, or can seek neither the key nor an index by the parent.
    fn weighs(&self, layout: &Layout) -> bool {
        let seeks =
            |ix: &Index| (ix.read).is_some_and(|r| r.seeks > 0 && (r.opens || ix.root <= 0));
        match layout.key {
            Some(KeyHead::Foreign) => true,
            Some(KeyHead::Other) => !self.indexes.iter().any(seeks),
            _ => false,
        }
    }

    // SQLite 3.26.0: src/build.c:4530-4562 and src/prepare.c:697-704 (the index, here the table's
    // key too, whose collation SQLite does not have fails the prepare, which is retried without
    // it, then fails for good), src/where.c:2955 (an index left out), :2970-2972 (an index of root
    // page 0 or below is taken for the table), :2990-3055 (every index of such a table is a plan;
    // one that holds the query's columns is read alone)
    /// The plan of NCBI's query on a [`KeyedTable`], and the places of `taxid` and `parent` in the
    /// records of the index it reads alone, if it does: the [`cheapest`] of the indexes and the
    /// key. An index that the plan opens under a collation SQLite does not have goes, and the rest
    /// are weighed again; so does a key of such a collation where the plan opens the table, and the
    /// next such plan fails the prepare by that collation; without an index there is no plan. A
    /// plan that opens the table under a key SQLite can open reads the table whole here, also where
    /// SQLite reads an index beside it, and where the table has a constraint `UNIQUE`, whose index
    /// SQLite can seek. The same as SQLite 3.26.0 on 40,000 random schemas of keys it cannot open
    /// and 30,000 of any key. An index of NCBI's form that the query seeks is sought here too; of
    /// another form, or read whole, every entry is read once. `table` is the root page of
    /// `TaxidInfo`.
    fn keyed_plan(&self, table: i32) -> (Plan, Option<(u32, u32)>) {
        let none = (Plan::NoColumn(NO_SOLUTION), None);
        let Some(keyed) = self.keyed.as_ref() else {
            return none;
        };
        if keyed.unique && keyed.coll.is_none() {
            return (Plan::Scan(table), None);
        }
        let (width, key) = keyed.table();
        let indexes = self.indexes.iter().rev();
        let mut left: Vec<(i32, IndexRead)> =
            indexes.filter_map(|ix| Some((ix.root, ix.read?))).collect();
        // the key is made first, so it comes last
        left.push((1, key));
        let mut has_key = true;
        while let Some((at, seek)) = cheapest(&left, width) {
            let (root, read) = left[at];
            let is_key = has_key && at + 1 == left.len();
            match (read.places.filter(|_| root > 0), &keyed.coll) {
                (_, None) if is_key => return (Plan::Scan(table), None),
                (None, None) if root <= 0 || read.opens => return (Plan::Scan(table), None),
                (Some(places), _) if read.opens => {
                    let plan = if !seek {
                        Plan::Scan(root)
                    } else if read.ncbi {
                        Plan::Index { index: root, table }
                    } else {
                        Plan::Table(root)
                    };
                    return (plan, Some(places));
                }
                (Some(_), _) | (None, None) => {
                    has_key &= !is_key;
                    left.remove(at);
                }
                (None, Some(_)) if has_key => {
                    has_key = false;
                    left.pop();
                }
                (None, Some(coll)) => return (Plan::NoCollation(coll.clone()), None),
            }
        }
        none
    }

    /// Where NCBI's query finds `taxid` and `parent` of the table `TaxidInfo` of the main schema,
    /// or of the index it reads for it ([`Self::keyed_plan`]).
    fn layout(&self) -> Layout {
        match self.main.get(b"taxidinfo".as_slice()) {
            Some(&Named::Table(table, layout, ..)) if self.weighs(&layout) => {
                match self.keyed_plan(table).1 {
                    Some((taxid, parent)) => Layout {
                        taxid: Col::At(taxid),
                        parent: Col::At(parent),
                        key: Some(KeyHead::Index),
                        ..layout
                    },
                    None => layout,
                }
            }
            Some(&Named::Table(_, layout, ..)) => layout,
            _ => NCBI_LAYOUT,
        }
    }

    /// What the automatic index needs of the columns of the table `TaxidInfo` of the main schema
    /// ([`WideCols`]).
    fn wide_cols(&self) -> WideCols {
        match self.main.get(b"taxidinfo".as_slice()) {
            Some(Named::Table(_, _, wide, _)) => wide.clone(),
            _ => WideCols::default(),
        }
    }

    /// The affinities and the defaults of `taxid` and `parent` of the table `TaxidInfo` of the
    /// main schema ([`KeyCols`]).
    fn key_cols(&self) -> KeyCols {
        match self.main.get(b"taxidinfo".as_slice()) {
            Some(Named::Table(_, _, _, key_cols)) => key_cols.clone(),
            _ => NCBI_KEY_COLS,
        }
    }
}

/// How NCBI's query finds the children of a taxid ([`TaxonomySqlite::descendants`]).
#[derive(Clone, Debug, PartialEq)]
enum Plan {
    /// The index of NCBI's form at root page `index`, read alone (`taxid` is the rowid of its
    /// entries, or, where the table's `taxid` is not its rowid, their second column), or one the
    /// query seeks by the parent at root page `index` of 0 or below; `table` is the root page of
    /// `TaxidInfo`, which the plan of an index root page of 0 or below reads.
    Index { index: i32, table: i32 },
    /// No index of NCBI's form that the query reads: SQLite's automatic index on the table
    /// `TaxidInfo` at this root page, made once per query ([`TaxonomySqlite::table_plan`]); of a
    /// [`KeyedTable`], an index of another form at this root page that the query seeks.
    Table(i32),
    // SQLite 3.26.0: src/vdbe.c:2055-2075 (OP_Eq under NUMERIC affinity converts a text on either
    // side; the seek of an index, only the key it seeks)
    /// A table `TaxidInfo` made `WITHOUT ROWID`, or an index that holds both columns of it, at this
    /// root page, that the query reads whole for each taxid: [`Plan::Table`], but for a text in a
    /// numeric column `parent` that reads as a number, which equals that number here, and for an
    /// integer in a `REAL` column `parent`, which is read as a real.
    Scan(i32),
    /// The primary key of a table made `WITHOUT ROWID` that starts with `parent`
    /// ([`KeyHead::Parent`]), at this root page, sought by each taxid.
    Key { root: i32, form: KeyForm },
    // SQLite 3.26.0: src/vdbe.c:4318-4362 (OP_SeekRowid)
    /// The table `TaxidInfo` at this root page, whose `parent` is the rowid, sought by each taxid:
    /// one row at most.
    Row(i32),
    /// No table `TaxidInfo`: the query fails when it is prepared.
    NoTable,
    /// `TaxidInfo` is a view (of the main or the temporary schema), which this reader does not
    /// read: the query is refused in LOSAT's words ([`VIEW_REFUSAL`]).
    View,
    /// `TaxidInfo` is a virtual table of this module, which NCBI's SQLite does not have: the query
    /// fails when it is prepared ([`NO_SUCH_MODULE`]).
    Virtual(String),
    /// `TaxidInfo` is a table of the temporary schema, which is empty: the query's first step
    /// fails as on a damaged file.
    Temp,
    /// `TaxidInfo` has no column `taxid` or `parent`, or the query has no plan
    /// ([`Schema::keyed_plan`]): the query fails when it is prepared, with this error.
    NoColumn(&'static str),
    /// The query opens a [`KeyedTable`] whose key has this collation: it fails when it is prepared
    /// ([`NO_SUCH_COLLATION`]).
    NoCollation(String),
}

/// SQLite's automatic index of the table plan ([`TaxonomySqlite::table_plan`]): the pairs
/// `(parent, taxid)` of the rows of `TaxidInfo` whose `parent` is not NULL, sorted by the parent.
/// A pair of an integer parent and a taxid whose key ([`seek_key`]) is an integer and whose result
/// ([`column_int`]) is that integer's low 32 bits (every row of a table of integers) is in
/// `narrow` where both fit 32 bits, else in `wide`; every other pair in `other`; in `failing`,
/// sorted, the parents of the entries that the query cannot read, with SQLite's error: a record
/// written over [`MAX_LENGTH`] ([`RecordRegister`]), or, in a table made `WITHOUT ROWID`, whose
/// `taxid` the query reads only of the rows of the parent it seeks, one whose `taxid` does not
/// read.
struct AutoIndex {
    narrow: Vec<(i32, i32)>,
    wide: Vec<(i64, i64)>,
    other: Vec<(SeekKey, Child)>,
    failing: Vec<(SeekKey, String)>,
}

/// The taxid of an entry of [`AutoIndex::other`] as the query reads it: the key by which it seeks
/// that taxid's children ([`seek_key`]; `None` for a NULL, which has none) and the result NCBI
/// reads of it ([`column_int`]; 0 for a NULL).
#[derive(Clone, Debug, PartialEq)]
struct Child {
    key: Option<SeekKey>,
    out: i32,
}

impl AutoIndex {
    /// Whether `taxid` has a child and every entry's taxid is its own child, so that NCBI's query
    /// does not end: a later SQLite writes the key's column of another collation into an index of a
    /// [`KeyedTable`] a second time, where NCBI's SQLite reads `parent`.
    fn never_ends(&self, taxid: i32) -> bool {
        let own = |e: &(SeekKey, Child)| e.1.key.as_ref() == Some(&e.0);
        let key = SeekKey::Int(i64::from(taxid));
        let has_child = self.narrow.binary_search_by_key(&taxid, |e| e.0).is_ok()
            || self.other.binary_search_by(|e| e.0.cmp(&key)).is_ok();
        has_child
            && self.narrow.iter().all(|e| e.0 == e.1)
            && self.wide.iter().all(|e| e.0 == e.1)
            && self.other.iter().all(own)
            && self.narrow.len() + self.wide.len() + self.other.len() > 1
    }

    // SQLite 3.26.0: src/vdbe.c:2526-2527 (OP_Column: a record over the length limit is too
    // big), :7565 (too_big)
    /// Appends the children of the key `x` (the entries whose parent equals it): those of
    /// `narrow` and `wide` to `out`, in index order, those of `other` to `others`; fails as
    /// SQLite's read of an entry of `x` does ([`AutoIndex::failing`]).
    fn children<'a>(
        &'a self,
        x: &SeekKey,
        out: &mut Vec<i64>,
        others: &mut Vec<&'a Child>,
    ) -> Result<(), ReadError> {
        if let Ok(at) = self.failing.binary_search_by(|e| e.0.cmp(x)) {
            return Err(self.failing[at].1.clone().into());
        }
        let at = self.other.partition_point(|e| e.0 < *x);
        others.extend(
            self.other[at..]
                .iter()
                .take_while(|e| e.0 == *x)
                .map(|e| &e.1),
        );
        let &SeekKey::Int(x) = x else {
            return Ok(());
        };
        let start = out.len();
        if let Ok(x32) = i32::try_from(x) {
            let at = self.narrow.partition_point(|e| e.0 < x32);
            out.extend(
                self.narrow[at..]
                    .iter()
                    .take_while(|e| e.0 == x32)
                    .map(|e| i64::from(e.1)),
            );
        }
        let at = self.wide.partition_point(|e| e.0 < x);
        let wide = out.len();
        out.extend(self.wide[at..].iter().take_while(|e| e.0 == x).map(|e| e.1));
        if wide > start && out.len() > wide {
            out[start..].sort_unstable();
        }
        Ok(())
    }
}

impl Page {
    fn is_leaf(&self) -> bool {
        self.kind & 0x08 != 0
    }
}

impl Header {
    // SQLite 3.26.0: src/vdbe.c:2500-2730 (OP_Column: a new row)
    /// The state of a record of `size` bytes, of which `on_page` are on its page, at its first
    /// column read: `first` holds the bytes at the start of the payload on the page. A header all
    /// on the page gets one serial type parsed at this read, whatever column it asks for, so a
    /// header size from 1 to the length of its own varint is corrupt there (0 reads every column
    /// as NULL); a header not all on the page is parsed only while the header size is past its
    /// varint.
    fn start(first: &[u8], size: u64, on_page: u64) -> Result<Header, ReadError> {
        if size > MAX_LENGTH {
            return Err(TOO_BIG.into());
        }
        let (h0, n) = varint32_padded(first);
        let h0 = u64::from(h0);
        let header_on_page = on_page >= h0;
        if (!header_on_page && (h0 > MAX_HEADER || h0 > size))
            || (header_on_page && (1..=n as u64).contains(&h0))
        {
            return Err(corrupt("record header size").into());
        }
        let mut offsets = [0u64; ROW_COLUMNS + 1];
        offsets[0] = h0;
        Ok(Header {
            size,
            on_page: if header_on_page { on_page } else { 0 },
            header_on_page,
            h0,
            next: n as u64,
            parsed: 0,
            types: [0; 5],
            offsets,
        })
    }

    /// Whether a read of column `p2` parses more of the header.
    fn needs(&self, p2: usize) -> bool {
        self.parsed <= p2 && self.next < self.h0
    }

    // SQLite 3.26.0: src/vdbe.c:2500-2730 (OP_Column: the header parse)
    /// Parse the serial types up to column `p2` from the first header bytes `hdr`: once the parse
    /// reaches the end of the header, the columns must end at the end of the record, and they may
    /// never end past it.
    fn parse(&mut self, p2: usize, hdr: &[u8]) -> Result<(), ReadError> {
        debug_assert!(p2 < self.types.len());
        let mut i = self.parsed;
        let mut off = self.offsets[i];
        let mut z = self.next;
        loop {
            let (t, n) = varint32_padded(hdr.get(z as usize..).unwrap_or(&[]));
            z += n as u64;
            off += serial_len(t);
            self.types[i] = t;
            i += 1;
            self.offsets[i] = off;
            if i > p2 || z >= self.h0 {
                break;
            }
        }
        if (z >= self.h0 && (z > self.h0 || off != self.size)) || off > self.size {
            return Err(corrupt("record header does not fit the payload size").into());
        }
        self.parsed = i;
        self.next = z;
        Ok(())
    }

    /// The serial type and the byte range in the record of column `p2`; `None` for a column past
    /// the end of the header, which reads as NULL.
    fn column(&self, p2: usize) -> Option<(u32, u64, u64)> {
        if self.parsed > p2 {
            Some((self.types[p2], self.offsets[p2], self.offsets[p2 + 1]))
        } else {
            None
        }
    }
}

impl First {
    /// Order against the real `x`, a NaN of the record equal.
    fn cmp_real(&self, x: f64) -> Ordering {
        match self {
            First::Null => Ordering::Less,
            First::Int(i) => First::Real(x).cmp_int(*i).reverse(),
            First::Real(r) => r.partial_cmp(&x).unwrap_or(Ordering::Equal),
            First::Above => Ordering::Greater,
        }
    }

    /// Order against the integer `x`: exact for a double (no rounding of x).
    fn cmp_int(&self, x: i64) -> Ordering {
        match self {
            First::Null => Ordering::Less,
            First::Int(i) => i.cmp(&x),
            // SQLite 3.26.0: src/vdbeaux.c:3971-3977 (sqlite3IntFloatCompare, its `long double`
            // form on x86_64): neither below nor above, a NaN is equal.
            First::Real(f) if f.is_nan() => Ordering::Equal,
            First::Real(f) => {
                if *f < -9.223372036854775808e18 {
                    Ordering::Less
                } else if *f >= 9.223372036854775808e18 {
                    Ordering::Greater
                } else {
                    let fi = f.trunc();
                    match (fi as i64).cmp(&x) {
                        Ordering::Equal => {
                            let frac = f - fi;
                            if frac > 0.0 {
                                Ordering::Greater
                            } else if frac < 0.0 {
                                Ordering::Less
                            } else {
                                Ordering::Equal
                            }
                        }
                        o => o,
                    }
                }
            }
            First::Above => Ordering::Greater,
        }
    }
}

impl Key {
    fn new(size: u64) -> Key {
        Key {
            size,
            head: [0; KEY_HEAD],
            window_at: None,
            window: [0; 10],
            tail: [0; 8],
        }
    }

    /// The key of `size` bytes on its page `data` from `start`.
    fn on_page(data: &[u8], start: usize, size: u64) -> Key {
        let mut key = Key::new(size);
        let start = start as u64;
        copy_at(&mut key.head, data, start);
        let at = key.header_size().saturating_sub(1);
        key.window_at = Some(at);
        copy_at(&mut key.window, data, start + at);
        let k = size.min(8);
        copy_at(&mut key.tail[(8 - k) as usize..], data, start + size - k);
        key
    }

    /// Take the piece `b` from offset `pos` of a read of the key in order.
    fn take(&mut self, pos: u64, b: &[u8]) {
        put(&mut self.head, 0, pos, b);
        let end = pos + b.len() as u64;
        if self.window_at.is_none() && (end >= 9 || end == self.size) {
            let at = self.header_size().saturating_sub(1);
            self.window_at = Some(at);
            // The pieces before this one end before byte 9: they are in `head`.
            let seen = (pos as usize).min(KEY_HEAD);
            put(&mut self.window, at, 0, &self.head[..seen]);
        }
        if let Some(at) = self.window_at {
            put(&mut self.window, at, pos, b);
        }
        let k = self.size.min(8);
        put(&mut self.tail[(8 - k) as usize..], self.size - k, pos, b);
    }

    /// The header size, the first varint of the record.
    fn header_size(&self) -> u64 {
        u64::from(varint32_padded(&self.head).0)
    }

    /// The column of serial type `t` at offset `at` of the record as SQLite's comparison with an
    /// integer reads it: the type byte as it is (a byte of 10 or more is above every number), the
    /// number from the bytes at `at`, with no test that they lie within the record (bytes past the
    /// record are those of [`Key`]). `at` is at most 63, or the header size.
    fn value(&self, t: u8, at: u64) -> First {
        let width = serial_len(u32::from(t)).min(8) as usize;
        let mut body = [0u8; 8];
        if at + width as u64 <= KEY_HEAD as u64 {
            let at = at as usize;
            body[..width].copy_from_slice(&self.head[at..at + width]);
        } else {
            body[..width].copy_from_slice(&self.window[1..1 + width]);
        }
        match t {
            0 => First::Null,
            1..=6 => First::Int(be_int(&body[..width])),
            7 => First::Real(f64::from_bits(be_uint(&body))),
            8 => First::Int(0),
            9 => First::Int(1),
            _ => First::Above,
        }
    }

    // SQLite 3.26.0: src/vdbeaux.c:4142-4345 (sqlite3VdbeRecordCompareWithSkip)
    /// The order of the record's first column against the integer `x`, as SQLite's general record
    /// comparison finds it (the end test of the index scan, and the seek where
    /// [`Self::seek_order`] falls back to it): the header size is the first varint, and only a
    /// header size past the record is corrupt (`None`); the serial type is the byte that follows
    /// it, the column starts at the header size.
    fn record_order(&self, x: i64) -> Option<Ordering> {
        let (hsize, n) = varint32_padded(&self.head);
        if u64::from(hsize) > self.size {
            return None;
        }
        Some(self.value(self.head[n], u64::from(hsize)).cmp_int(x))
    }

    // SQLite 3.26.0: src/vdbeaux.c:4346-4420 (vdbeRecordCompareInt), src/vdbeaux.c:4501-4535
    // (sqlite3VdbeFindCompare: the comparison of a key whose first field is an integer)
    /// The order of the record's first column against the integer `x` in the seek: the header size
    /// is the low 6 bits of the first byte and the serial type the second byte; an integer type
    /// (1 to 6, 8, 9) is decoded so, any other goes to [`Self::record_order`]. `None` = corrupt.
    fn seek_order(&self, x: i64) -> Option<Ordering> {
        let t = self.head[1];
        if matches!(t, 1..=6 | 8 | 9) {
            return Some(self.value(t, u64::from(self.head[0] & 0x3f)).cmp_int(x));
        }
        self.record_order(x)
    }

    // SQLite 3.26.0: src/vdbeaux.c:4536-4600 (sqlite3VdbeIdxRowid)
    /// The rowid, the last column of the record: its serial type is the last byte of the header.
    fn rowid(&self) -> Result<i64, ReadError> {
        let hsize = self.header_size();
        if hsize < 3 || hsize > self.size {
            return Err(corrupt("index record header size").into());
        }
        let (t, _) = varint32_padded(&self.window);
        if !matches!(t, 1..=6 | 8 | 9) {
            return Err(corrupt("serial type of the rowid").into());
        }
        let len = serial_len(t);
        if self.size < hsize + len {
            return Err(corrupt("rowid past the record").into());
        }
        Ok(match t {
            8 => 0,
            9 => 1,
            _ => be_int(&self.tail[(8 - len) as usize..]),
        })
    }
}

impl<'r, R: ReadAt + ?Sized> TaxonomySqlite<'r, R> {
    // -----------------------------------------------------------------------
    // Construction
    // -----------------------------------------------------------------------

    /// Open with the default file name in error texts, see [`Self::open_named`].
    pub fn open(src: &'r R) -> Result<Self, ReadError> {
        Self::open_named(src, DEFAULT_NAME)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:77-106
    // The `map` iterates in key order, so the index is checked before the table.
    // The count query on `sqlite_master` always returns a row, so the "Failed to check" branch
    // cannot happen. `db_name` is the resolved path NCBI puts in the message. The header
    // checks are SQLite's for the first statement (file format section 1.3,
    // "The Database Header"); a failure there reads "[26] file is not a database"
    // as in the wrapper's `Error preparing statement for "<sql>": [26] ...`.
    // Before it, the statement with which the wrapper turns the journal off (flag `fJournalOff`,
    // c++/src/db/sqlite/sqlitewrapp.cpp:531-533) loads the schema: SQLite reads the columns `name`,
    // `rootpage` and `sql` of every row of `sqlite_master` (SQLite 3.26.0: src/prepare.c:305).
    // The two count statements each read `type` of every row and `name` of the rows of their
    // type. One walk makes these reads, row by row with a new cursor for each statement; an error
    // of any of them fails the constructor, which the callers report without its text.
    /// Open the database bytes `src`: read the header and make NCBI's sanity check
    /// (exactly one `sqlite_master` row for the table `TaxidInfo` and one for the
    /// index `TaxidInfoCompositeIdx_parent`). `db_name` only appears in error texts.
    pub fn open_named(src: &'r R, db_name: &str) -> Result<Self, ReadError> {
        const SQL: &str = "SELECT COUNT(*) FROM sqlite_master WHERE type=? and name=?;";
        let notdb = || {
            format!(
                "Error preparing statement for \"{}\": [26] file is not a database",
                SQL
            )
        };
        let len = src.len();
        let mut me = TaxonomySqlite {
            src,
            page_size: 4096,
            usable: 4096,
            page_count: 0,
            auto_vacuum: false,
            enc: Enc::Utf8,
            plan: Plan::NoTable,
            layout: NCBI_LAYOUT,
            wide_cols: WideCols::default(),
            key_cols: NCBI_KEY_COLS,
            auto_index: OnceLock::new(),
            cache: Mutex::new(Vec::new()),
        };
        // A file of size 0 is an empty database for SQLite: no sqlite_master rows.
        if len > 0 {
            if len < 100 {
                return Err(notdb().into());
            }
            let mut h = [0u8; 100];
            src.read_exact_at(&mut h, 0)?;
            if &h[0..16] != b"SQLite format 3\0" {
                return Err(notdb().into());
            }
            let ps = u16::from_be_bytes([h[16], h[17]]) as usize;
            let ps = if ps == 1 { 65536 } else { ps };
            if !(512..=65536).contains(&ps) || !ps.is_power_of_two() {
                return Err(notdb().into());
            }
            // bytes 18/19: file format write/read version, 1 = rollback journal, 2 = WAL
            if h[18] == 2 || h[19] == 2 {
                return Err("database is in WAL mode: the write-ahead log (taxonomy4blast.sqlite3-wal) is not available to this reader, copy the file after a checkpoint with journal_mode=DELETE".to_string().into());
            }
            if h[19] > 2 {
                return Err(notdb().into());
            }
            if h[21] != 64 || h[22] != 32 || h[23] != 32 {
                return Err(notdb().into());
            }
            let usable = ps - h[20] as usize;
            // header size in pages is valid only when the change counter matches; else the
            // file's pages, the last one rounded up (SQLite 3.26.0: src/pager.c:3305-3320)
            let counter = be_uint(&h[24..28]);
            let dbsize = be_uint(&h[28..32]);
            let valid_for = be_uint(&h[92..96]);
            let page_count = if dbsize > 0 && counter == valid_for {
                dbsize
            } else {
                len.div_ceil(ps as u64)
            };
            // SQLite reference (version-3.51.1): src/btree.c:3401-3408 (lockBtree)
            // `nPageFile` is the file size in pages rounded up (src/pager.c:3303). SQLite makes
            // this check after the bytes 21..24 and the page size and before the check that
            // `usableSize` is not below 480 (btree.c:3361-3412). A larger size in the header would
            // also set the page budget of the tree walks, which then no longer ends a tree whose
            // pages are shared many times over.
            if page_count > len.div_ceil(ps as u64) {
                return Err(corrupt("the header gives more pages than the file holds").into());
            }
            if usable < 480 {
                return Err(notdb().into());
            }
            me.enc = match be_uint(&h[56..60]) {
                1 => Enc::Utf8,
                2 => Enc::Utf16Le,
                3 => Enc::Utf16Be,
                _ => return Err(notdb().into()),
            };
            if be_uint(&h[44..48]) > 4 {
                return Err(notdb().into());
            }
            me.page_size = ps;
            me.usable = usable;
            me.page_count = page_count;
            me.auto_vacuum = be_uint(&h[52..56]) != 0;
            if me.page_count == 0 {
                return Err(notdb().into());
            }
        }
        let slots = (1_048_576 / me.page_size).clamp(8, 256);
        me.cache = Mutex::new(vec![None; slots]);
        // sqlite_master: type, name, tbl_name, rootpage, sql
        let (mut n_table, mut n_index) = (0u32, 0u32);
        let mut schema = Schema::new();
        if len > 0 {
            let enc = me.enc;
            let [index_kw, table_kw, index_name, table_name] =
                ["index", "table", INDEX_NAME, TABLE_NAME].map(|s| encoded(enc, s));
            let mut budget = me.page_count + 64;
            me.walk_table(1, 0, &mut budget, &mut |_, pl: Payload| {
                // the schema load; a column past the end of a row's header is NULL (serial type
                // 0): the columns of sqlite_master have no default
                let mut row = me.row(pl.clone())?;
                let mut name = NameColumn::new(enc);
                let t_name = me.column(&mut row, 1, &mut |b| name.push(b))?.unwrap_or(0);
                let mut root = RootColumn::new(enc);
                let t_root = me.column(&mut row, 3, &mut |b| root.push(b))?.unwrap_or(0);
                let mut sql = SqlColumn::new(enc);
                let t_sql = me.column(&mut row, 4, &mut |b| sql.push(b))?.unwrap_or(0);
                // SQLite 3.26.0: src/prepare.c:75-76 (sqlite3InitCallback)
                // A row whose root page is NULL is a corrupt schema, which fails the load.
                let Some(root) = root.page(t_root) else {
                    return Err(corrupt("a row of sqlite_master without a root page").into());
                };
                schema.load_row(name.finish(t_name), root, sql.finish(t_sql))?;
                // the sanity check
                let mut row = me.row(pl)?;
                let mut kind = Small::new();
                let t_kind = me.column(&mut row, 0, &mut |b| kind.push(b))?.unwrap_or(0);
                let (is_index, is_table) = (
                    kind.is_text(t_kind, &index_kw),
                    kind.is_text(t_kind, &table_kw),
                );
                if is_index || is_table {
                    let mut name = Small::new();
                    let t_name = me.column(&mut row, 1, &mut |b| name.push(b))?.unwrap_or(0);
                    if is_index && name.is_text(t_name, &index_name) {
                        n_index += 1;
                    }
                    if is_table && name.is_text(t_name, &table_name) {
                        n_table += 1;
                    }
                }
                Ok(())
            })?;
        }
        for (ty, name, n) in [
            ("index", INDEX_NAME, n_index),
            ("table", TABLE_NAME, n_table),
        ] {
            if n != 1 {
                return Err(format!(
                    "Database '{}' does not have {} {}. Please run the following command or contact your system administrator to install it:\nupdate_blastdb.pl --decompress taxdb",
                    db_name, ty, name
                ).into());
            }
        }
        me.plan = schema.plan();
        me.layout = schema.layout();
        me.wide_cols = schema.wide_cols();
        me.key_cols = schema.key_cols();
        Ok(me)
    }

    // -----------------------------------------------------------------------
    // Pages and cells
    // -----------------------------------------------------------------------

    /// The page SQLite's pager never reads, the one at byte 0x40000000 of the file.
    fn lock_page(&self) -> u64 {
        0x4000_0000 / self.page_size as u64 + 1
    }

    /// Fill `buf` from offset `at` of the file, zeros past its end (a short read of SQLite's pager).
    fn read_zero_filled(&self, buf: &mut [u8], at: u64) -> Result<(), ReadError> {
        let held = self.src.len().saturating_sub(at).min(buf.len() as u64) as usize;
        if held > 0 {
            self.src.read_exact_at(&mut buf[..held], at)?;
        }
        buf[held..].fill(0);
        Ok(())
    }

    /// B-tree page `pgno` (1-based), from the cache or by one positioned read.
    fn read_page(&self, pgno: u32) -> Result<Arc<Vec<u8>>, ReadError> {
        if pgno == 0 || u64::from(pgno) > self.page_count || u64::from(pgno) == self.lock_page() {
            return Err(corrupt("page number out of range").into());
        }
        let slot = pgno as usize;
        {
            let c = self.cache.lock().unwrap_or_else(|e| e.into_inner());
            if let Some((n, p)) = &c[slot % c.len()] {
                if *n == pgno {
                    return Ok(Arc::clone(p));
                }
            }
        }
        let mut buf = vec![0u8; self.page_size];
        self.read_zero_filled(&mut buf, (u64::from(pgno) - 1) * self.page_size as u64)?;
        let p = Arc::new(buf);
        let mut c = self.cache.lock().unwrap_or_else(|e| e.into_inner());
        let n = c.len();
        c[slot % n] = Some((pgno, Arc::clone(&p)));
        Ok(p)
    }

    // SQLite 3.26.0: src/pager.c:5468-5528 (getPageNormal), src/pager.c:3046-3050 (readDbPage),
    // src/pager.c:3305-3320 (pagerPagecount: the file's pages rounded up; the largest page number,
    // which `SQLITE_MAX_PAGE_COUNT` sets, raised to them)
    /// Read `buf.len()` bytes from offset `at` of page `pgno` as SQLite's pager reads an overflow
    /// or pointer-map page: no check against the b-tree's page count (`read_page` makes that check
    /// for b-tree pages, as SQLite does), a page past the end of the file reads as zeros, and a last
    /// page that the file holds in part reads as zeros past its end.
    fn pager_read(&self, pgno: u32, at: u64, buf: &mut [u8]) -> Result<(), ReadError> {
        const PAGER_MAX_PGNO: u64 = 2_147_483_647;
        const SQLITE_MAX_PAGE_COUNT: u64 = 1_073_741_823;
        let ps = self.page_size as u64;
        let pgno = u64::from(pgno);
        if pgno == 0 || pgno > PAGER_MAX_PGNO || pgno == self.lock_page() {
            return Err(corrupt("page number refused by the pager").into());
        }
        let len = self.src.len();
        let base = (pgno - 1) * ps;
        if base >= len {
            if pgno > SQLITE_MAX_PAGE_COUNT.max(len.div_ceil(ps)) {
                return Err(FULL.into());
            }
            buf.fill(0);
            return Ok(());
        }
        self.read_zero_filled(buf, base + at)
    }

    /// SQLite file format, section 1.6 "B-tree Pages" (header of 8 bytes for a leaf,
    /// 12 for an interior page; page 1 starts its b-tree header after the 100-byte
    /// database header, but its cell offsets are still counted from the page start).
    fn page_hdr(&self, pgno: u32, want: &[u8]) -> Result<Page, ReadError> {
        let data = self.read_page(pgno)?;
        let off = if pgno == 1 { 100usize } else { 0 };
        let b = &data[off..off + 12];
        let kind = b[0];
        if !want.contains(&kind) {
            return Err(corrupt("unexpected b-tree page type").into());
        }
        let interior = kind == 0x02 || kind == 0x05;
        let hs = if interior { 12 } else { 8 };
        let ncells = u16::from_be_bytes([b[3], b[4]]) as usize;
        if ncells > (self.page_size - 8) / 6 {
            return Err(corrupt("more cells than a page holds").into());
        }
        self.check_free_space(&data, off, off + hs + 2 * ncells)?;
        let right = if interior { be_u32(&b[8..12]) } else { 0 };
        Ok(Page {
            data,
            kind,
            ncells,
            right,
            ptrs: off + hs,
        })
    }

    // SQLite 3.26.0: src/btree.c:4952-4969 (moveToChild), src/btree.c:2126-2132 (getAndInitPage)
    /// Page `pgno` of a b-tree, of one of the types `kinds`, `depth` levels below the root of a
    /// walk, a seek or a cursor, as SQLite's cursor takes it: a move from level 19 (the root is
    /// level 0) is corrupt, and a page below the root (one a cursor moves to as a child) is
    /// corrupt without cells. `budget` counts the page visits of a walk or a scan
    /// ([`Self::shared_pages`]); a seek, which goes down one path, has none.
    fn tree_page(
        &self,
        pgno: u32,
        depth: usize,
        kinds: &[u8],
        budget: Option<&mut u64>,
    ) -> Result<Page, ReadError> {
        if depth >= MAX_DEPTH {
            return Err(corrupt("b-tree deeper than SQLite follows").into());
        }
        if let Some(budget) = budget {
            if *budget == 0 {
                return Err(Self::shared_pages());
            }
            *budget -= 1;
        }
        let page = self.page_hdr(pgno, kinds)?;
        if depth > 0 && page.ncells == 0 {
            return Err(corrupt("b-tree page without cells").into());
        }
        Ok(page)
    }

    // SQLite 3.26.0: src/btree.c:1844-1966 (btreeInitPage)
    /// The free-space test that SQLite makes when it sets up a b-tree page whose header starts at
    /// `hdr`, with cells from `cell_first` on: the chain of free blocks starts after the cell
    /// pointers, goes up and stays on the page, and the free space with the start of the cell
    /// content area is not larger than the usable size.
    fn check_free_space(
        &self,
        data: &[u8],
        hdr: usize,
        cell_first: usize,
    ) -> Result<(), ReadError> {
        let get2 = |at: usize| usize::from(u16::from_be_bytes([data[at], data[at + 1]]));
        let cell_last = self.usable - 4;
        let top = match get2(hdr + 5) {
            0 => 65_536,
            t => t,
        };
        let mut free = usize::from(data[hdr + 7]) + top;
        let mut pc = get2(hdr + 1);
        if pc > 0 {
            if pc < cell_first {
                return Err(corrupt("free block before the cells").into());
            }
            let (next, size) = loop {
                if pc > cell_last {
                    return Err(corrupt("free block past the page").into());
                }
                let (next, size) = (get2(pc), get2(pc + 2));
                free += size;
                if next <= pc + size + 3 {
                    break (next, size);
                }
                pc = next;
            };
            if next > 0 {
                return Err(corrupt("free blocks out of order").into());
            }
            if pc + size > self.usable {
                return Err(corrupt("free block past the page").into());
            }
        }
        if free > self.usable {
            return Err(corrupt("free space larger than the page").into());
        }
        Ok(())
    }

    /// Offset in the page of cell `i`: the cell pointer within the page size, as SQLite takes it
    /// (no test that it points into the cell content area).
    fn cell_off(&self, p: &Page, i: usize) -> usize {
        let at = p.ptrs + 2 * i;
        usize::from(u16::from_be_bytes([p.data[at], p.data[at + 1]])) & (self.page_size - 1)
    }

    /// The refusal of a cell whose bytes that SQLite reads lie past the end of its page (SQLite
    /// reads the memory that follows the page; LOSAT's own limit).
    fn past_page(what: &str) -> ReadError {
        format!("the taxonomy file is damaged: {what} lies past the end of its page").into()
    }

    /// Child `ix` of an interior page: the left child of cell `ix`, the rightmost child for `ix`
    /// equal to the number of cells.
    fn child(&self, p: &Page, ix: usize) -> Result<u32, ReadError> {
        if ix >= p.ncells {
            return Ok(p.right);
        }
        let c = self.cell_off(p, ix);
        let b = p
            .data
            .get(c..c + 4)
            .ok_or_else(|| Self::past_page("the child page number of an interior cell"))?;
        Ok(be_u32(b))
    }

    /// The largest payload an index cell holds on its page (`X` of [`Self::local_size`]).
    fn max_local_index(&self) -> u64 {
        (self.usable as u64 - 12) * 64 / 255 - 23
    }

    /// Bytes of a payload held on the b-tree page, file format section 1.6 "Cell
    /// Format": `U` usable size, `P` payload size; table leaf `X = U-35`, index
    /// `X = ((U-12)*64/255)-23`, `M = ((U-12)*32/255)-23`; if `P <= X` all is local,
    /// else `K = M+((P-M)%(U-4))` and local is `K` when `K <= X`, otherwise `M`.
    fn local_size(&self, p: u64, table_leaf: bool) -> u64 {
        let u = self.usable as u64;
        let x = if table_leaf {
            u - 35
        } else {
            self.max_local_index()
        };
        let m = (u - 12) * 32 / 255 - 23;
        if p <= x {
            return p;
        }
        let k = m + (p - m) % (u - 4);
        if k <= x {
            k
        } else {
            m
        }
    }

    /// Bytes of a payload that a column read takes from the page: its local bytes within the
    /// page's usable area.
    fn on_page(&self, pl: &Payload) -> u64 {
        pl.local
            .min((self.usable as u64).saturating_sub(pl.start as u64))
    }

    // SQLite 3.26.0: src/btree.c:4642-4822 (accessPayload: its first test)
    /// A payload whose local bytes pass the usable area of the page is corrupt for every read
    /// through the chain.
    fn check_local(&self, pl: &Payload) -> Result<(), ReadError> {
        if pl.start as u64 + pl.local > self.usable as u64 {
            return Err(corrupt("cell payload past the page").into());
        }
        Ok(())
    }

    // SQLite 3.26.0: src/btree.c:4642-4822 (accessPayload)
    /// Give `sink`, in order, the `amt` bytes from offset `off` of the payload `pl`, as SQLite's
    /// cursor reads them: the local bytes from the page, then page by page along the overflow
    /// chain (file format section 1.7 "Overflow Pages": a 4-byte next page number, then `U-4`
    /// bytes of payload), until the bytes are given. A page that holds none of the bytes is passed
    /// over ([`Self::next_overflow`]); a page that holds some of them is read, and its next page
    /// number followed. The chain may be longer than the file and may loop; a chain that ends
    /// before the bytes do is corrupt.
    fn read_payload(
        &self,
        pl: &mut Payload,
        off: u64,
        amt: u64,
        sink: &mut dyn FnMut(&[u8]),
    ) -> Result<(), ReadError> {
        self.check_local(pl)?;
        let (mut off, mut amt) = (off, amt);
        if off < pl.local {
            let n = amt.min(pl.local - off);
            let at = pl.start + off as usize;
            sink(&pl.page[at..at + n as usize]);
            amt -= n;
            off = 0;
        } else {
            off -= pl.local;
        }
        if amt == 0 {
            return Ok(());
        }
        let ovfl = self.usable as u64 - 4;
        // The last page reached: a read that starts on it or past it goes on from there; reads of
        // one payload go forward, so an earlier position is never needed.
        let (mut idx, mut pg) = match pl.at {
            Some((k, page)) if off / ovfl >= k => {
                off -= k * ovfl;
                (k, page)
            }
            _ => {
                let at = pl.start + pl.local as usize;
                let b = pl
                    .page
                    .get(at..at + 4)
                    .ok_or_else(|| Self::past_page("the first overflow page number of a cell"))?;
                (0, be_u32(b))
            }
        };
        let mut buf: Vec<u8> = Vec::new();
        while amt > 0 {
            if pg == 0 {
                return Err(corrupt("overflow chain ends early").into());
            }
            pl.at = Some((idx, pg));
            if off >= ovfl {
                pg = self.next_overflow(pg)?;
                off -= ovfl;
            } else {
                let n = amt.min(ovfl - off) as usize;
                let mut next = [0u8; 4];
                self.pager_read(pg, 0, &mut next)?;
                buf.resize(n, 0);
                self.pager_read(pg, 4 + off, &mut buf[..n])?;
                sink(&buf[..n]);
                amt -= n as u64;
                off = 0;
                pg = be_u32(&next);
            }
            idx += 1;
        }
        Ok(())
    }

    // SQLite 3.26.0: src/btree.c:4520-4580 (getOverflowPage), src/btree.c:947 (ptrmapPageno)
    /// The page after overflow page `pg` in its chain, for a read that passes over `pg`. In an
    /// auto-vacuum database the pointer map gives it without reading `pg`: the guess is `pg + 1`
    /// (or the next page that is neither a pointer-map page nor the lock page) when the pointer map
    /// says that it is an overflow page whose predecessor is `pg`. Otherwise page `pg` is read
    /// for its next page number.
    fn next_overflow(&self, pg: u32) -> Result<u32, ReadError> {
        if self.auto_vacuum {
            let mut guess = pg.wrapping_add(1);
            while self.ptrmap_page(guess) == guess || u64::from(guess) == self.lock_page() {
                guess = guess.wrapping_add(1);
            }
            if u64::from(guess) <= self.page_count {
                let (kind, parent) = self.ptrmap_get(guess)?;
                if kind == 4 && parent == pg {
                    return Ok(guess);
                }
            }
        }
        let mut next = [0u8; 4];
        self.pager_read(pg, 0, &mut next)?;
        Ok(be_u32(&next))
    }

    /// The pointer-map page that holds the entry of page `pgno` (file format section 1.8.1
    /// "Pointer Map or Ptrmap Pages": the map pages are page 2 and every `U/5 + 1` pages after it,
    /// the lock page is passed over); 0 for pages 0 and 1.
    fn ptrmap_page(&self, pgno: u32) -> u32 {
        if pgno < 2 {
            return 0;
        }
        let per = u32::try_from(self.usable / 5 + 1).unwrap_or(u32::MAX);
        let map = (pgno - 2) / per * per + 2;
        if u64::from(map) == self.lock_page() {
            map + 1
        } else {
            map
        }
    }

    // SQLite 3.26.0: src/btree.c:1023-1050 (ptrmapGet)
    /// The pointer-map entry of page `key`: its type (1 to 5) and its parent page. An entry of
    /// another type is corrupt.
    fn ptrmap_get(&self, key: u32) -> Result<(u8, u32), ReadError> {
        let map = self.ptrmap_page(key);
        let mut entry = [0u8; 5];
        let slot = key
            .checked_sub(map)
            .and_then(|d| d.checked_sub(1))
            .ok_or_else(|| corrupt("pointer-map entry of a pointer-map page"))?;
        self.pager_read(map, 5 * u64::from(slot), &mut entry)?;
        if !(1..=5).contains(&entry[0]) {
            return Err(corrupt("pointer-map entry type").into());
        }
        Ok((entry[0], be_u32(&entry[1..5])))
    }

    // -----------------------------------------------------------------------
    // Table b-trees: sqlite_master, TaxidInfo
    // -----------------------------------------------------------------------

    /// In-order walk of a table b-tree (file format section 1.6: interior pages
    /// 0x05 hold `(left child, rowid)` cells and a rightmost child, leaf pages 0x0d
    /// hold `(payload size, rowid, payload)` cells); `f` gets the rowid and the payload of every
    /// row. Each page is taken by [`Self::tree_page`] (its depth and cells as SQLite's cursor
    /// takes them, one visit of `budget`); an interior root page without cells is corrupt, but
    /// on page 1, whose rightmost child is taken (SQLite 3.26.0: src/btree.c:5106-5113,
    /// moveToRoot).
    fn walk_table(
        &self,
        pgno: u32,
        depth: usize,
        budget: &mut u64,
        f: &mut dyn FnMut(i64, Payload) -> Result<(), ReadError>,
    ) -> Result<(), ReadError> {
        let p = self.tree_page(pgno, depth, &TABLE_KINDS, Some(&mut *budget))?;
        if depth == 0 && pgno != 1 && p.kind == TABLE_INTERIOR && p.ncells == 0 {
            return Err(corrupt("interior root page without cells").into());
        }
        for i in 0..p.ncells {
            if p.kind == TABLE_INTERIOR {
                self.walk_table(self.child(&p, i)?, depth + 1, budget, f)?;
            } else {
                let (pl, rowid) = self.table_payload(&p, i)?;
                f(rowid, pl)?;
            }
        }
        if p.kind == TABLE_INTERIOR {
            self.walk_table(p.right, depth + 1, budget, f)?;
        }
        Ok(())
    }

    // SQLite 3.26.0: src/btree.c (btreeParseCellPtr)
    /// The payload of cell `i` of table leaf page `p`, after its payload size and its rowid, and
    /// the rowid.
    fn table_payload(&self, p: &Page, i: usize) -> Result<(Payload, i64), ReadError> {
        let c = self.cell_off(p, i);
        let hb = bytes_at::<18>(&p.data, c);
        let (size, n1) = cell_payload_size(&bytes_at::<9>(&hb, 0));
        let (rowid, n2) = varint_padded(&hb[n1..]);
        if c + n1 + n2 > self.page_size {
            return Err(Self::past_page("the header of a table cell"));
        }
        let size = u64::from(size);
        Ok((
            Payload {
                page: Arc::clone(&p.data),
                start: c + n1 + n2,
                size,
                local: self.local_size(size, true),
                at: None,
            },
            rowid as i64,
        ))
    }

    // SQLite 3.26.0: src/btree.c:4338-4354 (sqlite3BtreeCursor), src/btree.c:5042-5113
    // (moveToRoot), src/btree.c:5285-5420 (sqlite3BtreeMovetoUnpacked, its branch for integer
    // keys), src/btree.c:2094-2135 (getAndInitPage)
    /// The row of the table b-tree at root page `root` whose rowid is `x`, by SQLite's binary
    /// search on each page down to a leaf: its payload, or `None` without such a row. A root page
    /// below 1 is corrupt when the cursor opens (NCBI BLAST+ 2.17.0 on the file of the index root
    /// page 0 with the table's root page 0 or -1: "\[11\] database disk image is malformed", line RL4
    /// probes troot0 and trootm1). A leaf root without cells holds no rows; an interior root
    /// without cells is corrupt, but on page 1, whose rightmost child is taken. The pages below
    /// the root are taken by [`Self::tree_page`]. In a table made `WITHOUT ROWID`, an index b-tree,
    /// the same search reads the number that starts each cell, the size of its record
    /// (src/btree.c:5376-5385), so it finds the row whose record is `x` bytes long that the search
    /// comes to on a leaf, if any.
    fn seek_rowid(&self, root: i32, x: i64) -> Result<Option<Payload>, ReadError> {
        let Ok(root @ 1..) = u32::try_from(root) else {
            return Err(corrupt("root page of the table").into());
        };
        let without_rowid = self.layout.key.is_some();
        let kinds = if without_rowid {
            &INDEX_KINDS
        } else {
            &TABLE_KINDS
        };
        let mut p = self.page_hdr(root, kinds)?;
        let mut depth = 0;
        let mut child = None;
        if p.ncells == 0 {
            if p.is_leaf() {
                return Ok(None);
            }
            if root != 1 {
                return Err(corrupt("interior root page without cells").into());
            }
            child = Some(p.right);
        }
        loop {
            if let Some(pgno) = child.take() {
                depth += 1;
                p = self.tree_page(pgno, depth, kinds, None)?;
            }
            let (mut lwr, mut upr) = (0isize, p.ncells as isize - 1);
            loop {
                let idx = ((lwr + upr) >> 1) as usize;
                match self.cell_rowid(&p, idx)?.cmp(&x) {
                    Ordering::Less => lwr = idx as isize + 1,
                    Ordering::Greater => upr = idx as isize - 1,
                    Ordering::Equal if !p.is_leaf() => {
                        lwr = idx as isize;
                        break;
                    }
                    Ordering::Equal if without_rowid => {
                        return Ok(Some(self.index_payload(&p, idx)?.0));
                    }
                    Ordering::Equal => return Ok(Some(self.table_payload(&p, idx)?.0)),
                }
                if lwr > upr {
                    break;
                }
            }
            if p.is_leaf() {
                return Ok(None);
            }
            child = Some(self.child(&p, lwr as usize)?);
        }
    }

    /// The rowid of cell `i` of table page `p` as the seek reads it: on a leaf after the payload
    /// size, whose bytes are passed over up to one below 0x80 (a byte from 0x80 on whose next byte
    /// lies past the usable area is corrupt), on an interior page after the child page number; of
    /// an index page the payload size in its place.
    fn cell_rowid(&self, p: &Page, i: usize) -> Result<i64, ReadError> {
        let mut at = self.cell_off(p, i);
        if !p.is_leaf() {
            at += 4;
        } else if p.kind != INDEX_LEAF {
            loop {
                let b = p.data[at];
                at += 1;
                if b < 0x80 {
                    break;
                }
                if at >= self.usable {
                    return Err(corrupt("table cell past the page").into());
                }
            }
        }
        let (rowid, n) = varint_padded(&bytes_at::<9>(&p.data, at));
        if at + n > self.page_size {
            return Err(Self::past_page("the rowid of a table cell"));
        }
        Ok(rowid as i64)
    }

    /// The refusal of a walk that visits more pages than the file holds, plus 64: pages shared
    /// by several parents (LOSAT's own limit; SQLite walks every path).
    fn shared_pages() -> ReadError {
        "the b-tree of the taxonomy file visits more pages than the file holds (pages shared by several parents)"
            .into()
    }

    /// A new statement's cursor on the record `pl`.
    fn row(&self, pl: Payload) -> Result<Row, ReadError> {
        let first: [u8; 9] = bytes_at(&pl.page, pl.start);
        let header = Header::start(&first, pl.size, self.on_page(&pl))?;
        Ok(Row {
            pl,
            header,
            header_bytes: None,
            far: None,
        })
    }

    // SQLite 3.26.0: src/vdbe.c:2500-2730 (OP_Column)
    /// Column `p2` of `row` as SQLite reads it: its serial type (`None` for a column past the end
    /// of the header, which reads as the column's default), and its bytes to `sink` in order. The header is read from the page or, when it
    /// is not all there, from the overflow chain (once: a later read gives the same bytes); the
    /// column bytes from the page when they are all there, else through the chain.
    fn column(
        &self,
        row: &mut Row,
        p2: usize,
        sink: &mut dyn FnMut(&[u8]),
    ) -> Result<Option<u32>, ReadError> {
        if p2 >= ROW_COLUMNS {
            return self.far_column(row, p2, sink);
        }
        self.parse_header(row, p2)?;
        let Some((t, begin, end)) = row.header.column(p2) else {
            return Ok(None);
        };
        if row.header.on_page >= end {
            if end > begin {
                let s = row.pl.start;
                sink(&row.pl.page[s + begin as usize..s + end as usize]);
            }
        } else if end > begin {
            self.read_payload(&mut row.pl, begin, end - begin, sink)?;
        }
        Ok(Some(t))
    }

    /// The serial types of `row` parsed up to column `p2` (at most 4), when not parsed yet.
    fn parse_header(&self, row: &mut Row, p2: usize) -> Result<(), ReadError> {
        if row.header.needs(p2) {
            let hdr = match row.header_bytes {
                Some(h) => h,
                None => {
                    let mut h = [0u8; HEADER_KEEP];
                    if row.header.header_on_page {
                        copy_at(&mut h, &row.pl.page, row.pl.start as u64);
                    } else {
                        let mut pos = 0u64;
                        let h0 = row.header.h0;
                        self.read_payload(&mut row.pl, 0, h0, &mut |b| {
                            put(&mut h, 0, pos, b);
                            pos += b.len() as u64;
                        })?;
                    }
                    row.header_bytes = Some(h);
                    h
                }
            };
            row.header.parse(p2, &hdr)?;
        }
        Ok(())
    }

    // SQLite 3.26.0: src/vdbe.c:2579-2650 (OP_Column: the header parse goes on from the last
    // column parsed up to `p2` or the end of the header, then the same tests of the record)
    /// Column `p2` (past the first [`ROW_COLUMNS`]) of `row`, as [`Self::column`] reads it: the
    /// first [`ROW_COLUMNS`] serial types as for them, the later ones from the whole header
    /// ([`FarHeader`]), read once.
    fn far_column(
        &self,
        row: &mut Row,
        p2: usize,
        sink: &mut dyn FnMut(&[u8]),
    ) -> Result<Option<u32>, ReadError> {
        self.parse_header(row, ROW_COLUMNS - 1)?;
        if row.header.column(ROW_COLUMNS - 1).is_none() {
            return Ok(None);
        }
        let h0 = row.header.h0;
        if row.far.is_none() {
            let mut bytes = vec![0u8; h0 as usize + 9];
            if row.header.header_on_page {
                copy_at(&mut bytes, &row.pl.page, row.pl.start as u64);
            } else {
                let mut pos = 0u64;
                self.read_payload(&mut row.pl, 0, h0, &mut |b| {
                    put(&mut bytes, 0, pos, b);
                    pos += b.len() as u64;
                })?;
            }
            row.far = Some(FarHeader {
                bytes,
                cols: Vec::new(),
                next: row.header.next,
            });
        }
        let start = row.header.offsets[ROW_COLUMNS];
        let far = row.far.as_mut().expect("made above");
        let want = p2 - ROW_COLUMNS;
        if far.cols.len() <= want && far.next < h0 {
            let mut z = far.next;
            let mut off = far.cols.last().map_or(start, |c| c.1);
            loop {
                let (t, n) = varint32_padded(far.bytes.get(z as usize..).unwrap_or(&[]));
                z += n as u64;
                off += serial_len(t);
                far.cols.push((t, off));
                if far.cols.len() > want || z >= h0 {
                    break;
                }
            }
            let size = row.header.size;
            if (z >= h0 && (z > h0 || off != size)) || off > size {
                return Err(corrupt("record header does not fit the payload size").into());
            }
            far.next = z;
        }
        let Some(&(t, end)) = far.cols.get(want) else {
            return Ok(None);
        };
        let begin = match want {
            0 => start,
            _ => far.cols[want - 1].1,
        };
        if row.header.on_page >= end {
            if end > begin {
                let s = row.pl.start;
                sink(&row.pl.page[s + begin as usize..s + end as usize]);
            }
        } else if end > begin {
            self.read_payload(&mut row.pl, begin, end - begin, sink)?;
        }
        Ok(Some(t))
    }

    // -----------------------------------------------------------------------
    // The index b-tree
    // -----------------------------------------------------------------------

    /// The payload of index cell `i` (file format section 1.6: interior pages 0x02 hold
    /// `(left child, payload size, payload)`, leaf pages 0x0a hold `(payload size,
    /// payload)`; the payload is the record `(parent, taxid, rowid)`) and the length of its
    /// size varint.
    fn index_payload(&self, p: &Page, i: usize) -> Result<(Payload, usize), ReadError> {
        let c = self.cell_off(p, i);
        let pos = if p.kind == INDEX_LEAF { c } else { c + 4 };
        let (size, n) = cell_payload_size(&bytes_at::<9>(&p.data, pos));
        if pos + n > self.page_size {
            return Err(Self::past_page("the payload size of an index cell"));
        }
        let size = u64::from(size);
        Ok((
            Payload {
                page: Arc::clone(&p.data),
                start: pos + n,
                size,
                local: self.local_size(size, false),
                at: None,
            },
            n,
        ))
    }

    /// The whole key of `pl`, read by a cursor that has read nothing of it.
    fn whole_key(&self, pl: &mut Payload) -> Result<Key, ReadError> {
        if pl.size <= pl.local {
            self.check_local(pl)?;
            return Ok(Key::on_page(&pl.page, pl.start, pl.size));
        }
        let mut key = Key::new(pl.size);
        let mut pos = 0u64;
        let size = pl.size;
        self.read_payload(pl, 0, size, &mut |b| {
            key.take(pos, b);
            pos += b.len() as u64;
        })?;
        Ok(key)
    }

    // SQLite 3.26.0: src/btree.c:5370-5530 (the seek: the comparison of a cell)
    /// The order of the first column of index cell `i` against `x` in the seek (an `Equal` is
    /// taken as above `(x)` by the caller, the seek of the entries not below `(x)`). A cell whose
    /// size varint takes at most 2 bytes and whose payload is all on the page is compared there;
    /// any other is read whole first (a size below 2 or past `i32::MAX` is corrupt).
    fn seek_cmp(&self, p: &Page, i: usize, x: &impl Sought) -> Result<Ordering, ReadError> {
        let (mut pl, n) = self.index_payload(p, i)?;
        let key = if n <= 2 && pl.size <= self.max_local_index() {
            Key::on_page(&pl.page, pl.start, pl.size)
        } else {
            if pl.size < 2 || pl.size > i32::MAX as u64 {
                return Err(corrupt("index cell payload size").into());
            }
            if pl.size + 18 >= MAX_ALLOC {
                return Err(format!("{NOMEM}: an index key read whole in the seek").into());
            }
            self.whole_key(&mut pl)?
        };
        // A corrupt record gives 0 in SQLite, which ends the seek as corrupt.
        x.seek_order(self, &pl, &key)?
            .ok_or_else(|| corrupt("index record header past the record").into())
    }

    /// Move the cursor to child page `pgno` of its page, an index page taken by
    /// [`Self::tree_page`] one level below the cursor's page.
    fn move_to_child(&self, cur: &mut Cursor, pgno: u32) -> Result<(), ReadError> {
        let depth = cur.levels.len();
        let page = self.tree_page(pgno, depth, &INDEX_KINDS, Some(&mut cur.budget))?;
        cur.levels.push(Level { page, ix: 0 });
        Ok(())
    }

    /// Move the cursor down to the first entry of the subtree it is at.
    fn leftmost(&self, cur: &mut Cursor) -> Result<(), ReadError> {
        loop {
            let lv = cur.levels.last().expect("an index cursor has its root");
            if lv.page.kind == INDEX_LEAF {
                return Ok(());
            }
            let child = self.child(&lv.page, lv.ix)?;
            self.move_to_child(cur, child)?;
        }
    }

    /// Move the cursor to the next entry in index order; `false` past the last. In an index
    /// b-tree the cells of interior pages are entries too (file format section 1.6): after one
    /// comes the first entry of the subtree to its right; after the last cell of a leaf comes the
    /// cell of the nearest page above whose cursor position is not past its last cell.
    fn next(&self, cur: &mut Cursor) -> Result<bool, ReadError> {
        let lv = cur.levels.last_mut().expect("an index cursor has its root");
        lv.ix += 1;
        if lv.page.kind != INDEX_LEAF {
            let child = self.child(&lv.page, lv.ix)?;
            self.move_to_child(cur, child)?;
            self.leftmost(cur)?;
            return Ok(true);
        }
        if lv.ix < lv.page.ncells {
            return Ok(true);
        }
        loop {
            if cur.levels.len() == 1 {
                return Ok(false);
            }
            cur.levels.pop();
            let lv = cur.levels.last().expect("an index cursor has its root");
            if lv.ix < lv.page.ncells {
                return Ok(true);
            }
        }
    }

    /// Every entry of the index b-tree at root page `root` in index order ([`Self::next`]), which
    /// is a table made `WITHOUT ROWID`: `f` gets its record, with 0 for the rowid it does not have.
    fn walk_index(
        &self,
        root: u32,
        budget: u64,
        f: &mut dyn FnMut(i64, Payload) -> Result<(), ReadError>,
    ) -> Result<(), ReadError> {
        let levels = Vec::with_capacity(MAX_DEPTH);
        let mut cur = Cursor { levels, budget };
        self.move_to_child(&mut cur, root)?;
        let page = &cur.levels[0].page;
        if page.ncells == 0 {
            if page.kind == INDEX_LEAF {
                return Ok(());
            }
            return Err(corrupt("interior root page without cells").into());
        }
        self.leftmost(&mut cur)?;
        loop {
            let lv = cur.levels.last().expect("an index cursor has its root");
            f(0, self.index_payload(&lv.page, lv.ix)?.0)?;
            if !self.next(&mut cur)? {
                return Ok(());
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:40-48
    // The recursive step, a join of `T.parent` with `D.taxid`, is answered by the index
    // `TaxidInfoCompositeIdx_parent` on `parent` and `taxid`: all entries whose first column
    // equals `x` are adjacent, ordered by taxid. SQLite seeks the first entry not below `(x)` in
    // its equality mode (SQLite 3.26.0: src/where.c:5026-5032, src/vdbe.c:4014-4072): when no
    // comparison of the seek found a first column equal to `x` there are no rows, and the first
    // entry after the seek gets no end test. It steps on while the first column is not above `x`;
    // for each later entry it reads the whole key for that test (src/vdbeaux.c:4626,
    // sqlite3VdbeIdxKeyCompare: a size of 0 or past `i32::MAX` is corrupt; src/vdbe.c:5533-5560,
    // OP_IdxGT: a first column that does not decode compares as 0, which ends the scan). For each
    // entry the query then reads the taxid and the first column; the equality is not tested again.
    /// Gives `entry` the payload and the key of each index entry of parent `x`, in index order, in
    /// the index whose root page is `index_root` (2 or more: `open_named`, `descendants`); `one`:
    /// the first alone. SQLite reads the whole key of the first entry only for its rowid
    /// (src/vdbeaux.c:4536-4600, sqlite3VdbeIdxRowid): without `rowid` that key is not read here.
    #[inline(always)]
    fn scan(
        &self,
        index_root: u32,
        x: &impl Sought,
        (rowid, one): (bool, bool),
        mut entry: impl FnMut(Payload, &Key) -> Result<(), ReadError>,
    ) -> Result<(), ReadError> {
        let mut cur = Cursor {
            levels: Vec::with_capacity(MAX_DEPTH),
            budget: self.page_count + 64,
        };
        let root = self.page_hdr(index_root, &INDEX_KINDS)?;
        if root.ncells == 0 {
            if root.kind == INDEX_LEAF {
                return Ok(());
            }
            return Err(corrupt("interior root page without cells").into());
        }
        cur.levels.push(Level { page: root, ix: 0 });
        // The seek: SQLite's binary search on each page, down to a leaf. An entry whose first
        // column equals `x` is above `(x)`.
        let mut c;
        let mut eq_seen = false;
        loop {
            let lv = cur.levels.last_mut().expect("an index cursor has its root");
            let (mut lwr, mut upr) = (0isize, lv.page.ncells as isize - 1);
            let mut idx;
            loop {
                idx = ((lwr + upr) >> 1) as usize;
                c = self.seek_cmp(&lv.page, idx, x)?;
                eq_seen |= c == Ordering::Equal;
                if c == Ordering::Less {
                    lwr = idx as isize + 1;
                } else {
                    upr = idx as isize - 1;
                }
                if lwr > upr {
                    break;
                }
            }
            if lv.page.kind == INDEX_LEAF {
                lv.ix = idx;
                break;
            }
            lv.ix = lwr as usize;
            let child = self.child(&lv.page, lv.ix)?;
            self.move_to_child(&mut cur, child)?;
        }
        if !eq_seen || (c == Ordering::Less && !self.next(&mut cur)?) {
            return Ok(());
        }
        // The first entry, the one the seek ends at or the next, is a cell that the seek compared
        // (on its page, or on the page above where the seek went down): its size was tested there.
        let mut first = true;
        loop {
            let lv = cur.levels.last().expect("an index cursor has its root");
            let (mut pl, _) = self.index_payload(&lv.page, lv.ix)?;
            if !first && (pl.size == 0 || pl.size > i32::MAX as u64) {
                return Err(corrupt("index entry size").into());
            }
            // A key this long is never all on its page: the end test reads it into memory.
            if !first && pl.size + 1 >= MAX_ALLOC {
                return Err(format!("{NOMEM}: an index key read whole in the end test").into());
            }
            let key = if rowid || !first {
                self.whole_key(&mut pl)?
            } else {
                Key::new(pl.size)
            };
            // The end test (`IdxGT`): a corrupt record compares as 0, which ends the scan too.
            if !first
                && matches!(
                    x.end_order(self, &pl, &key)?,
                    Some(Ordering::Greater) | None
                )
            {
                break;
            }
            first = false;
            entry(pl, &key)?;
            if one || !self.next(&mut cur)? {
                break;
            }
        }
        Ok(())
    }

    // The reads of the rowid, which is the taxid, and of the first column (OP_Column) take the
    // bytes of the scan's read, which walked the same pages.
    /// Appends the rowids of the index entries of parent `x` to `out` ([`Self::scan`]).
    #[inline(never)]
    fn rowid_children(&self, root: u32, x: i64, out: &mut Vec<i64>) -> Result<(), ReadError> {
        self.scan(root, &x, (true, false), |pl, key| {
            let rowid = key.rowid()?;
            let mut header = Header::start(&key.head, key.size, self.on_page(&pl))?;
            if header.needs(0) {
                header.parse(0, &key.head)?;
            }
            out.push(rowid);
            Ok(())
        })
    }

    // SQLite 3.26.0: src/where.c:5273-5317 (sqlite3WhereEnd: the query's reads of `T.taxid` and
    // `T.parent` become reads of the index's columns, with the table's defaults and
    // OP_RealAffinity), src/wherecode.c:1766-1767 (WHERE_ONEROW: no next entry)
    /// Appends the taxid of the entries of parent `x` ([`Self::scan`]) to `out`: of an index of
    /// NCBI's form (`key` `None`) its second column, where `taxid` is not the table's rowid; of
    /// a primary key that starts with `parent` (`key` its form) the column of the row.
    fn column_children(
        &self,
        root: u32,
        key: Option<KeyForm>,
        x: &SeekKey,
        out: &mut Vec<Child>,
    ) -> Result<(), ReadError> {
        let place = key.map_or(Col::At(1), |_| self.layout.taxid);
        let form = key.unwrap_or(KeyForm {
            one: false,
            desc: false,
            many: self.layout.index_many,
        });
        let entry = |pl: Payload, _: &Key| {
            let mut row = self.row(pl)?;
            let default = self.key_cols.taxid_default.as_ref();
            let (taxid, _) = self.full_value(&mut row, place, default, 0)?;
            self.column(&mut row, 0, &mut |_| {})?;
            out.push(self.taxid_child(taxid));
            Ok(())
        };
        self.scan(root, &RowKey(x, form), (false, form.one), entry)
    }

    /// Appends the taxid of the row whose rowid is `x` to `out` ([`Plan::Row`]).
    fn row_child(&self, root: i32, x: i64, out: &mut Vec<Child>) -> Result<(), ReadError> {
        if let Some(pl) = self.seek_rowid(root, x)? {
            let default = self.key_cols.taxid_default.as_ref();
            let (taxid, _) = self.full_value(&mut self.row(pl)?, self.layout.taxid, default, x)?;
            out.push(self.row_taxid_child(taxid));
        }
        Ok(())
    }

    // SQLite 3.26.0: src/vdbe.c:4318-4334 (OP_SeekRowid), src/vdbemem.c:611-634
    // (sqlite3VdbeIntegerAffinity: no real of -2^63 becomes an integer)
    /// The rowid that the seek of a row takes the value `v` for, if any: an integer, or a text or
    /// a real of an integer value, but no real of -2^63.
    fn rowid_key(&self, v: Value) -> Option<i64> {
        let int = match &v {
            Value::Int(_) => true,
            Value::Text(z) => atoi64(&narrow(z, self.enc).0).1 == 0,
            _ => false,
        };
        match seek_key(v, Aff::Numeric, self.enc) {
            SeekKey::Int(i) if int || i > i64::MIN => Some(i),
            _ => None,
        }
    }

    // SQLite 3.26.0: src/expr.c:3229-3253 and src/update.c:61-80 (a column read is OP_Column and,
    // for a REAL column, OP_RealAffinity), src/vdbe.c:1766-1772 (OP_RealAffinity: an integer
    // becomes a real)
    /// What the query makes of the value `taxid` of an index entry.
    fn taxid_child(&self, taxid: Option<Value>) -> Child {
        self.child_by(taxid, |v| {
            Some(seek_key(v, self.key_cols.parent_aff, self.enc))
        })
    }

    /// What the query that seeks rows by their rowid makes of a row's `taxid`.
    fn row_taxid_child(&self, taxid: Option<Value>) -> Child {
        self.child_by(taxid, |v| self.rowid_key(v).map(SeekKey::Int))
    }

    /// The child of the value `taxid` as the query reads it, `key` its key.
    fn child_by(&self, taxid: Option<Value>, key: impl Fn(Value) -> Option<SeekKey>) -> Child {
        let taxid = match taxid {
            Some(Value::Int(i)) if self.key_cols.taxid_aff == Aff::Real => {
                Some(Value::Real(i as f64))
            }
            taxid => taxid,
        };
        let out = taxid.as_ref().map_or(0, |v| column_int(v, self.enc));
        Child {
            key: taxid.and_then(key),
            out,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:40-48
    // SQLite 3.26.0: src/where.c:2970-2972 (whereLoopAddBtree), src/where.c:2208-2213
    // (whereLoopInsert), src/wherecode.c:1330-1347 (sqlite3WhereCodeOneLoopStart, case 2)
    // An index whose root page is 0 or below is taken by the planner for the table's INTEGER
    // PRIMARY KEY: the join `D.taxid = T.parent` becomes the seek of the row whose rowid is
    // `D.taxid` (`OP_SeekRowid`), whose taxid, the rowid, is `D.taxid` again. The recursive step
    // reads the row's taxid and parent and puts the row in the queue; the next step finds it again.
    // Where `taxid` is another column, the child is that column of the row found.
    // SQLite 3.26.0: src/vdbe.c:4318-4362 (OP_SeekRowid: a value that is no integer under NUMERIC
    // affinity finds no row)
    /// The query of `x` when the root page of the index is 0 or below: the seek of `x` among the
    /// rowids of `TaxidInfo` ([`Self::seek_rowid`]), then of the `taxid` of the row found, until no
    /// row is found. A taxid that comes twice, as every one does where `taxid` is the rowid, comes
    /// without end in SQLite's query, so NCBI never finishes; this reader fails the query as a
    /// damaged file.
    fn rowid_plan(&self, table_root: i32, x: i64) -> Result<Vec<i32>, ReadError> {
        let (layout, cols) = (self.layout, &self.key_cols);
        let mut seen = HashSet::from([x]);
        let mut out = Vec::new();
        let mut at = x;
        while let Some(pl) = self.seek_rowid(table_root, at)? {
            let mut row = self.row(pl)?;
            let (taxid, _) =
                self.full_value(&mut row, layout.taxid, cols.taxid_default.as_ref(), at)?;
            let default = Dflt::of(cols.parent_default.as_ref());
            self.int_key(&mut row, layout.parent, default, at)?;
            let child = self.row_taxid_child(taxid);
            out.push(child.out);
            let Some(SeekKey::Int(next)) = child.key else {
                break;
            };
            if !seen.insert(next) {
                return Err(corrupt(
                    "root page of the index (0 or below: a taxid is its own descendant without end)",
                )
                .into());
            }
            at = next;
        }
        out.retain(|&t| i64::from(t) != x);
        Ok(out)
    }

    // SQLite 3.26.0: src/where.c:674-869 (constructAutomaticIndex), src/vdbeaux.c:3577
    // (sqlite3VdbeSerialGet: a NaN reads as NULL), src/vdbeaux.c:3971-3977 (sqlite3IntFloatCompare)
    // Without an index of NCBI's form the planner makes an automatic index on the column `parent`
    // for the join `D.taxid = T.parent`, once per query: one walk of the table that puts the
    // `parent` of every row, as `OP_Column` reads it, with the row's `taxid` (its rowid where
    // `taxid` is the table's `INTEGER PRIMARY KEY`), each where the table's statement puts it
    // ([`Layout`]), into the index; where one of them is at the 64th place or later, every column
    // from the 64th on goes into the index too (src/where.c:763-815), so each is read. Only
    // keys that can equal an integer taxid are kept: integers, and reals of an integer value within
    // 64 bits (compared by value, exactly); NULL, a NaN (NULL), the reserved types, texts and blobs
    // equal none. NCBI BLAST+ 2.17.0 on the full-size file with the index's `sql` NULL: 12.6 s and
    // 50 MB more than on the intact file per query (DESIGN of line RL4 item
    // tax-sqlite-index-other-definitions); the outputs are sets, so this reader makes the index
    // once per reader.
    // SQLite 3.26.0: src/vdbeaux.c:3577 (sqlite3VdbeSerialGet: a NaN reads as NULL),
    // src/vdbeaux.c:3971-3977 (sqlite3IntFloatCompare)
    /// Column `col` of `row` (the rowid `rowid` for [`Col::Rowid`]; `default` for a column past
    /// the end of the record's header, SQLite 3.26.0 src/vdbe.c:2641-2647) as it can equal an
    /// integer taxid: integers, and reals of an integer value within 64 bits (compared by value,
    /// exactly); `None` for NULL, a NaN (NULL), the reserved types, texts and blobs.
    fn int_key(
        &self,
        row: &mut Row,
        col: Col,
        default: Dflt,
        rowid: i64,
    ) -> Result<Option<i64>, ReadError> {
        Ok(self.key_value(row, col, default, rowid)?.0)
    }

    // SQLite 3.26.0: src/vdbeaux.c:3339-3386 (sqlite3VdbeSerialType), :3577 (sqlite3VdbeSerialGet:
    // a NaN reads as NULL), src/vdbe.c:2864 (OP_MakeRecord: a NULL of serial type 10 stays 10)
    /// Column `col` of `row` as [`Self::int_key`] gives it, and the serial type and the length of
    /// the value `OP_Column` reads in a record that `OP_MakeRecord` writes: an integer in its
    /// smallest type, a real as a real (a NaN as NULL), a text or a blob as it is, NULL and the
    /// reserved types without data.
    fn key_value(
        &self,
        row: &mut Row,
        col: Col,
        default: Dflt,
        rowid: i64,
    ) -> Result<(Option<i64>, (u64, u64)), ReadError> {
        let p2 = match col {
            Col::Rowid => return Ok((Some(rowid), int_serial(rowid))),
            Col::At(i) => i as usize,
            Col::Missing => return Ok((None, (0, 0))),
        };
        let mut v = Small::new();
        Ok(match self.column(row, p2, &mut |b| v.push(b))? {
            None => (default.int_key(), default.serial()),
            Some(7) => {
                let r = f64::from_bits(be_uint(&v.buf[..v.len]));
                (int_of_real(r), if r.is_nan() { (0, 0) } else { (7, 8) })
            }
            Some(t @ 12..) => (None, (u64::from(t), u64::from(t - 12) / 2)),
            Some(t) => match v.int(t) {
                Some(i) => (Some(i), int_serial(i)),
                None => (None, (if t == 10 { 10 } else { 0 }, 0)),
            },
        })
    }

    // SQLite 3.26.0: src/vdbeaux.c:3339-3386 (sqlite3VdbeSerialType), :3577 (a NaN reads as NULL)
    /// Column `col` of `row` whole, as the automatic index's `OP_Column` reads it (`None`: NULL;
    /// `default` for a record whose header ends before the column), and the
    /// serial type and the length of the value in the index's record ([`Self::key_value`]).
    fn full_value(
        &self,
        row: &mut Row,
        col: Col,
        default: Option<&Val>,
        rowid: i64,
    ) -> Result<(Option<Value>, (u64, u64)), ReadError> {
        let p2 = match col {
            Col::Rowid => return Ok((Some(Value::Int(rowid)), int_serial(rowid))),
            Col::At(i) => i as usize,
            Col::Missing => return Ok((None, (0, 0))),
        };
        let mut v = Vec::new();
        let int = |i: i64| (Some(Value::Int(i)), int_serial(i));
        Ok(
            match self.column(row, p2, &mut |b| v.extend_from_slice(b))? {
                None => (
                    default.and_then(|d| Value::of_default(d, self.enc)),
                    Dflt::of(default).serial(),
                ),
                Some(7) => match f64::from_bits(be_uint(&v)) {
                    r if r.is_nan() => (None, (0, 0)),
                    r => (Some(Value::Real(r)), (7, 8)),
                },
                Some(t @ 12..) => {
                    let serial = (u64::from(t), u64::from(t - 12) / 2);
                    let v = if t % 2 == 1 {
                        Value::Text(v)
                    } else {
                        Value::Blob(v)
                    };
                    (Some(v), serial)
                }
                Some(1..=6) => int(be_int(&v)),
                Some(8) => int(0),
                Some(9) => int(1),
                Some(t) => (None, (if t == 10 { 10 } else { 0 }, 0)),
            },
        )
    }

    /// The automatic index of the table plan on the table `TaxidInfo` at root page `table_root`
    /// ([`Plan::Table`]), made at the first query; a walk that fails is made again at the next.
    /// The record of a row over [`MAX_LENGTH`] fails the walk ([`TOO_BIG`]) unless it fits the
    /// buffer an earlier record left ([`RecordRegister`]); then the query that reads its entry
    /// fails ([`AutoIndex::children`]). An entry holds `parent` as the record holds it (for `scan`,
    /// as the query reads it) and the taxid as the query reads it ([`Child`]): an integer of a
    /// `REAL` column `taxid` as a real (`OP_RealAffinity`), its key under the affinity of `parent`
    /// ([`seek_key`]) and its result ([`column_int`]).
    /// The rows of a table made `WITHOUT ROWID` are the entries of its index b-tree
    /// ([`Self::walk_index`]); no record is written of them, and `taxid` is read of the rows of
    /// the parent sought alone. `scan` for [`Plan::Scan`].
    fn table_plan(&self, table_root: i32, scan: bool) -> Result<&AutoIndex, ReadError> {
        if let Some(index) = self.auto_index.get() {
            return Ok(index);
        }
        let Ok(root @ 1..) = u32::try_from(table_root) else {
            return Err(corrupt("root page of the table").into());
        };
        let mut index = AutoIndex {
            narrow: Vec::new(),
            wide: Vec::new(),
            other: Vec::new(),
            failing: Vec::new(),
        };
        let mut budget = self.page_count + 64;
        let (layout, wide_cols, cols, enc) =
            (self.layout, &self.wide_cols, &self.key_cols, self.enc);
        // The output register of the index's `OP_MakeRecord` for the whole walk, and the serial
        // types and lengths of a row's record: `parent`, `taxid` where it is a column of the record
        // before the 64th, every column from the 64th on of a wide table, the rowid.
        let mut register = RecordRegister::default();
        let mut record: Vec<(u64, u64)> = Vec::new();
        let mut each = |rowid: i64, pl: Payload| {
            let mut row = self.row(pl)?;
            record.clear();
            let (parent, s) =
                self.full_value(&mut row, layout.parent, cols.parent_default.as_ref(), rowid)?;
            record.push(s);
            let taxid_value = |row: &mut Row, col: Col| {
                self.full_value(row, col, cols.taxid_default.as_ref(), rowid)
            };
            let mut failed = None;
            let mut taxid = match layout.taxid {
                col if layout.key.is_some() => match (&parent, taxid_value(&mut row, col)) {
                    (None, _) => None,
                    (_, Err(ReadError::Format(error))) => {
                        failed = Some(error);
                        None
                    }
                    (_, read) => read?.0,
                },
                // the rowid, in the record once at its end
                Col::Rowid => Some(Value::Int(rowid)),
                Col::At(at) if layout.wide.is_some() && at >= WIDE_FROM => None,
                col => {
                    let (taxid, s) = taxid_value(&mut row, col)?;
                    record.push(s);
                    taxid
                }
            };
            // The columns of the index from the 64th on, each read as `OP_Column` reads it (the
            // header parsed to it, its bytes read) but the `INTEGER PRIMARY KEY`, the rowid;
            // `taxid` among them.
            for at in WIDE_FROM..layout.wide.unwrap_or(0) {
                let s = if wide_cols.ipk == Some(at) {
                    int_serial(rowid)
                } else if layout.taxid == Col::At(at) {
                    let (value, s) = taxid_value(&mut row, Col::At(at))?;
                    taxid = value;
                    s
                } else {
                    let default = wide_cols.defaults.get((at - WIDE_FROM) as usize);
                    let default = default.copied().unwrap_or(Dflt::Null);
                    self.key_value(&mut row, Col::At(at), default, rowid)?.1
                };
                record.push(s);
            }
            record.push(int_serial(rowid));
            let over =
                layout.key.is_none() && register.make(record_size(record.iter().copied()))?;
            // a NULL parent equals no key; `scan` reads `parent` from the row (OP_RealAffinity)
            let parent = parent.map(|v| match (scan, v) {
                (true, Value::Int(i)) if cols.parent_aff == Aff::Real => {
                    Value::Real(i as f64).key()
                }
                (true, v) => seek_key(v, cols.parent_aff, enc),
                (false, v) => v.key(),
            });
            let Some(parent) = parent else {
                return Ok(());
            };
            if let Some(error) = failed {
                index.failing.push((parent, error));
                return Ok(());
            }
            if over {
                // never read but by a query of its parent, which fails there
                index.failing.push((parent, TOO_BIG.to_string()));
                return Ok(());
            }
            // SQLite 3.26.0: src/delete.c:936-942 (the entry keeps the integer of a REAL column,
            // record size as the table's), src/where.c:5273-5317 (the query reads the entry,
            // OP_RealAffinity kept)
            let Child { key, out } = self.taxid_child(taxid);
            let int_pair = match (&parent, &key) {
                (&SeekKey::Int(k), &Some(SeekKey::Int(c))) if out == low_32(c) => Some((k, c)),
                _ => None,
            };
            match int_pair {
                Some((k, c)) => match (i32::try_from(k), i32::try_from(c)) {
                    (Ok(k), Ok(c)) => index.narrow.push((k, c)),
                    _ => index.wide.push((k, c)),
                },
                None => index.other.push((parent, Child { key, out })),
            }
            Ok(())
        };
        match layout.key {
            Some(_) => self.walk_index(root, budget, &mut each)?,
            None => self.walk_table(root, 0, &mut budget, &mut each)?,
        }
        index.narrow.sort_unstable();
        index.narrow.shrink_to_fit();
        index.wide.sort_unstable();
        index.wide.shrink_to_fit();
        index.other.sort_by(|a, b| a.0.cmp(&b.0));
        index.other.shrink_to_fit();
        index.failing.sort_by(|a, b| a.0.cmp(&b.0));
        index.failing.dedup_by(|b, a| a.0 == b.0);
        index.failing.shrink_to_fit();
        Ok(self.auto_index.get_or_init(|| index))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:108-126
    /// All proper descendants of `taxid` (children, their children, ...) in the order
    /// SQLite's recursive CTE emits them, which is breadth first: SQLite keeps the
    /// rows of the recursive table in a queue, outputs the row at the head and
    /// appends the rows its recursive step finds (children of a node in index
    /// order, i.e. ascending taxid). The order does not matter to NCBI: the caller
    /// (`s_GetTaxIDList`) puts the result into a `std::set`; tests compare sorted.
    ///
    /// The children come from the plan of the schema load ([`Plan`]): the index of NCBI's form, a
    /// primary key that starts with `parent`, the row whose rowid is the parent, or without them
    /// SQLite's automatic index on the table ([`Self::table_plan`]); without the table `TaxidInfo`
    /// the query fails when it is prepared ("\[1\] no such table: TaxidInfo",
    /// [`QueryReadFailure`]); a view `TaxidInfo` is refused ([`VIEW_REFUSAL`]).
    ///
    /// `taxid <= 0` gives an empty list without a query; a taxid that is not in
    /// the file gives an empty list. A result taxid is `sqlite3_column_int`,
    /// i.e. the low 32 bits of the stored 64-bit value, and every result equal to
    /// `taxid` after that is dropped, as in NCBI.
    ///
    /// Taxid 1 is its own parent in NCBI's file. `UNION ALL` does not drop
    /// duplicates, so under SQLite the query for taxid 1 returns taxid 1 again
    /// and again for ever (verified: `sqlite3` streams the whole tree repeatedly);
    /// NCBI's `-taxids 1` therefore never finishes. LOSAT skips a taxid it has
    /// already visited (DI-8 DECISIONS 10, an approved difference of the
    /// PD-LOSAT-NCBI-DEFECTS kind), so the walk ends: for a start taxid in a parent
    /// cycle the result is every taxid reachable from it, without the start taxid
    /// itself, as for any other taxid. `descendants(1)` is the whole tree of the
    /// real file. `Err` stays for a damaged file (corrupt pages, depth limit, page
    /// budget, more rows than the file can contain), and for a taxid that is a row of
    /// `TaxidInfo` when the root page of the index is 0 or below, where NCBI never finishes
    /// (the module's "Not reproduced").
    pub fn descendants(&self, taxid: i32) -> Result<Vec<i32>, ReadError> {
        if taxid <= 0 {
            return Ok(Vec::new());
        }
        let x = i64::from(taxid);
        match self.plan {
            Plan::NoTable => Err(NO_SUCH_TABLE.to_string().into()),
            Plan::Virtual(ref module) => Err(format!("{NO_SUCH_MODULE}{module}").into()),
            Plan::NoCollation(ref coll) => Err(format!("{NO_SUCH_COLLATION}{coll}").into()),
            Plan::View => Err(VIEW_REFUSAL.to_string().into()),
            Plan::NoColumn(error) => Err(error.to_string().into()),
            // SQLite 3.26.0: src/btree.c:2106 (getAndInitPage: a page past the database's pages)
            // The table plan's walk of the temporary table reads a page of an empty database.
            Plan::Temp => Err(corrupt("the table TaxidInfo of the temporary schema").into()),
            // SQLite 3.26.0: src/btree.c:2106 (getAndInitPage), src/btree.c:5096-5098
            // (moveToRoot)
            // A root page past the file's pages is corrupt; page 1 is the b-tree of a table,
            // which an index cursor finds corrupt. 0 or below is the rowid plan.
            Plan::Index { index, .. }
                if index == 1 || u64::try_from(index).is_ok_and(|r| r > self.page_count) =>
            {
                Err(corrupt("root page of the index").into())
            }
            Plan::Index { index, table } => match u32::try_from(index) {
                Ok(root @ 1..) if self.layout.taxid == Col::Rowid => {
                    self.breadth_first(taxid, |cur, kids| self.rowid_children(root, cur, kids))
                }
                Ok(root @ 1..) => self.key_walk(taxid, |key, _, kids: &mut Vec<Child>| {
                    self.column_children(root, None, key, kids)
                }),
                _ => self.rowid_plan(table, x),
            },
            Plan::Key { root, form } => {
                let root = u32::try_from(root)
                    .ok()
                    .filter(|&r| r > 1 && u64::from(r) <= self.page_count);
                let root = root.ok_or_else(|| corrupt("root page of the table"))?;
                self.key_walk(taxid, |key, _, kids: &mut Vec<Child>| {
                    self.column_children(root, Some(form), key, kids)
                })
            }
            Plan::Row(root) => self.key_walk(taxid, |key, _, kids: &mut Vec<Child>| match key {
                &SeekKey::Int(x) => self.row_child(root, x, kids),
                _ => Ok(()),
            }),
            Plan::Table(table) | Plan::Scan(table) => {
                let index = self.table_plan(table, matches!(self.plan, Plan::Scan(_)))?;
                if self.layout.key == Some(KeyHead::Index) && index.never_ends(taxid) {
                    return Err(corrupt("index of the table (every taxid is its own child)").into());
                }
                self.key_walk(taxid, |key, ints, others| index.children(key, ints, others))
            }
        }
    }

    /// The recursive query of `taxid` breadth first, `children` appending the children of a
    /// taxid in the plan's order ([`Self::descendants`]). Generic, not `dyn`: the plan's call of
    /// the children is made directly, as the index plan's loop was before the table plan, whose
    /// query has a loop of its own ([`Self::key_walk`]). Not inlined: the index plan's seek
    /// compiles as it did alone in `descendants` before the table plan (inlined there beside the
    /// table plan's loop, the seek's binary search took 3 more instructions a step, from the
    /// registers kept across it: +0.22 % instructions for `-taxids 7742` on the full-size file).
    #[inline(never)]
    fn breadth_first(
        &self,
        taxid: i32,
        mut children: impl FnMut(i64, &mut Vec<i64>) -> Result<(), ReadError>,
    ) -> Result<Vec<i32>, ReadError> {
        let x = i64::from(taxid);
        // The queue and the output are the same list: `nodes[head..]` still to expand.
        let mut nodes: Vec<i64> = vec![x];
        // NCBI's `WITH RECURSIVE ... UNION ALL` (c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp) does not end for a start
        // taxid that lies in a parent cycle. LOSAT skips taxids it has already visited
        // (DI-8 DECISIONS 10, an approved difference of the PD-LOSAT-NCBI-DEFECTS kind).
        let mut seen: HashSet<i64> = HashSet::new();
        seen.insert(x);
        let mut kids: Vec<i64> = Vec::new();
        // an index entry takes at least 6 bytes of a file: more rows than that are a cycle
        let max_rows = self.src.len() / 6 + 16;
        let mut head = 0usize;
        while head < nodes.len() {
            let cur = nodes[head];
            head += 1;
            kids.clear();
            children(cur, &mut kids)?;
            for &k in &kids {
                if seen.insert(k) {
                    nodes.push(k);
                }
            }
            if nodes.len() as u64 > max_rows {
                return Err(format!("the recursive query for taxid {} returns more rows than the file holds (damaged taxonomy table)", taxid).into());
            }
        }
        Ok(nodes
            .iter()
            .map(|&t| low_32(t))
            .filter(|&t| t != taxid)
            .collect())
    }

    /// The recursive query of `taxid` by keys, breadth first as [`Self::breadth_first`]: `children`
    /// appends the children of a key, integers to its first list, others to its second. Each child
    /// gives its result ([`Child::out`]) and is expanded by its key when no child of that key was
    /// before (DI-8 DECISIONS 10, as a taxid there), a NULL not at all (its seek finds nothing). A
    /// result equal to `taxid` is dropped, as in NCBI, and each other result is given once (NCBI's
    /// caller keeps the results in a set).
    #[inline(never)]
    fn key_walk<C: Borrow<Child>>(
        &self,
        taxid: i32,
        mut children: impl FnMut(&SeekKey, &mut Vec<i64>, &mut Vec<C>) -> Result<(), ReadError>,
    ) -> Result<Vec<i32>, ReadError> {
        let start = SeekKey::Int(i64::from(taxid));
        // The queue of keys: `queue[head..]` still to expand.
        let mut queue = vec![start.clone()];
        let mut seen: HashSet<SeekKey> = HashSet::from([start]);
        // the results given, `taxid` among them, which NCBI drops
        let mut given: HashSet<i32> = HashSet::from([taxid]);
        let mut out: Vec<i32> = Vec::new();
        let (mut kids, mut others) = (Vec::new(), Vec::new());
        // an index entry takes at least 6 bytes of a file: more rows than that are a cycle
        let max_rows = self.src.len() / 6 + 16;
        let mut head = 0usize;
        while head < queue.len() {
            kids.clear();
            others.clear();
            children(&queue[head], &mut kids, &mut others)?;
            head += 1;
            let ints = kids.iter().map(|&k| (Some(SeekKey::Int(k)), low_32(k)));
            for (key, result) in ints.chain(
                others
                    .iter()
                    .map(|c| -> &Child { c.borrow() })
                    .map(|c| (c.key.clone(), c.out)),
            ) {
                if given.insert(result) {
                    out.push(result);
                }
                if let Some(key) = key {
                    if seen.insert(key.clone()) {
                        queue.push(key);
                    }
                }
            }
            if queue.len() as u64 > max_rows {
                return Err(format!("the recursive query for taxid {} returns more rows than the file holds (damaged taxonomy table)", taxid).into());
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
#[path = "tax_sqlite_tests.rs"]
mod tests;
