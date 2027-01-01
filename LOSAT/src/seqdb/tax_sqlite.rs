//! Read-only reader of `taxonomy4blast.sqlite3`, in the form in which NCBI distributes it, for the
//! `-taxids` expansion.
//!
//! NCBI BLAST+ expands every user taxid to the taxid and all of its descendants
//! (`s_GetTaxIDList`, c++/src/algo/blast/blastinput/blast_args.cpp) with
//! `CTaxonomy4BlastSQLite::GetLeafNodeTaxids`
//! (c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp), which runs one recursive SQL query
//! per taxid. This module answers the same question without SQLite: it reads the file format
//! itself (<https://www.sqlite.org/fileformat2.html>), by positioned reads, and keeps a small
//! cache of index pages.
//!
//! The form: pages of 4096 bytes, no write-ahead log, and a schema of two statements, compared
//! byte for byte ([`TABLE_SQL`], [`INDEX_SQL`]). An index entry is the record `(parent, taxid,
//! rowid)`, whose `rowid` equals `taxid`. Every distributed file that could be reached (2024-04-26
//! to 2026-12-30) has it. Any other file, and a damaged one, is refused with [`REFUSAL`], an
//! approved difference: `PD-LOSAT-NCBI-DEFECTS #2645` (Owner 2026-12-31).
//!
//! Damage is found where it is read: each index page that a query reads must be filled exactly by
//! its cells and free bytes, and hold integer entries in ascending order, between the entries of its
//! parent page that enclose it. The first query also counts the pages of the two trees, by their
//! interior pages (0.4 % of NCBI's file): a wrong page number may lead to a sound page that holds a
//! part of the index only. What does not show is a value changed to another that fits its place, an
//! index that is sound but does not hold the table's rows and, in a file that SQLite has changed, a
//! page number that leads to an old copy on a free page.

use rustc_hash::FxHashSet;
use std::cell::{Cell, RefCell};
use std::rc::Rc;

use super::lmdb_read::{ReadAt, ReadError};

/// The [`ReadError::Format`] text of every file that is damaged or not of NCBI's form; the callers
/// put the file's path before it.
pub const REFUSAL: &str = "this file is damaged, or it is not taxonomy4blast.sqlite3 as NCBI \
     distributes it; replace it with the one in \
     https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz";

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
/// What NCBI writes where a read of the file fails while `GetLeafNodeTaxids` steps its query
/// ([`TaxonomySqlite::descendants`]'s [`ReadError::Unreadable`]): the step's exception
/// ([`QueryReadFailure::step`]), which the caller catches or ends the run with, and the post of
/// the statement's destructor ([`QueryReadFailure::finalize_post`]), which comes first. A read
/// that fails before, in the constructor ([`TaxonomySqlite::open`]), is one of its exceptions,
/// which the callers take as a file that is not there.
pub struct QueryReadFailure;

impl QueryReadFailure {
    /// `SQLITE_SAFE_CALL` of a call that failed on SQLite's read error: `s_ProcessErrorCode`'s
    /// exception, rethrown as the wrapper's `kind` with `message` at `line` of `function`.
    fn exception(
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
            "Error from sqlite3: [266] disk I/O error",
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

    /// The exception of the step that failed (`CSQLITE_Statement::Step`).
    pub fn step() -> crate::ncbi_exception::NcbiException {
        Self::exception(
            "CSQLITE_Exception::eStmtStep",
            762,
            "ncbi::CSQLITE_Statement::Step",
            "Error stepping through statement results",
        )
    }

    /// The post of the statement's destructor in the application whose diagnostic prefix is
    /// `prefix` (`[Error in x_Finalize()] Exception: ` and the finalize's exception report, a line
    /// of severity `Error` with the error code `1010.3`), in LOSAT's words.
    pub fn finalize_post(prefix: &str) -> Vec<u8> {
        let exception = Self::exception(
            "CSQLITE_Exception::eStmtFinalize",
            684,
            "ncbi::CSQLITE_Statement::x_Finalize",
            "Cannot finalize statement",
        );
        crate::ncbi_exception::error_post_line(
            Some("1010.3"),
            Some(prefix),
            &[
                b"[Error in x_Finalize()] Exception: ".as_slice(),
                &exception.ncbi_what(),
            ]
            .concat(),
        )
    }
}

/// The first 24 bytes of the file: the magic string, the page size 4096, the write and read versions
/// 1 (2 is a write-ahead log, whose file beside this one may hold newer pages), no reserved bytes at
/// the end of a page, and the format's three fixed payload fractions.
const HEADER: &[u8; 24] = b"SQLite format 3\0\x10\x00\x01\x01\x00\x40\x20\x20";
const PAGE_SIZE: usize = 4096;
const TABLE_SQL: &str = "CREATE TABLE TaxidInfo (
    taxid           INTEGER PRIMARY KEY,
    parent          INTEGER
)";
const INDEX_SQL: &str = "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)";
/// SQLite's limit of b-tree levels.
const MAX_DEPTH: usize = 20;
/// Slots of the page cache (1 MiB of the file).
const CACHE_SLOTS: usize = 256;

/// The columns `parent` and `taxid` of an index entry, in the index's order.
type Entry = (i32, i32);

/// A page of the index.
struct Page {
    /// Its entries, ascending.
    entries: Vec<Entry>,
    /// Of an interior page, the page before each entry and the one after the last; of a leaf, none.
    children: Vec<u32>,
}

/// A `taxonomy4blast.sqlite3` of NCBI's form, opened for reading.
pub struct TaxonomySqlite<'r, R: ReadAt + ?Sized> {
    src: &'r R,
    table_root: u32,
    index_root: u32,
    /// The number of pages that belong to neither tree ([`pages_outside_trees`]).
    outside: u64,
    /// Whether [`TaxonomySqlite::check_trees`] has passed.
    checked: Cell<bool>,
    cache: RefCell<Vec<Option<(u32, Rc<Page>)>>>,
}

fn refused() -> ReadError {
    ReadError::Format(REFUSAL.to_string())
}

fn be_uint(b: &[u8]) -> u32 {
    b.iter().fold(0, |a, &c| (a << 8) | u32::from(c))
}

/// The number of pages of a sound file whose first page is `header` that are in no tree: page 1, the
/// free ones, the page at 2^30 bytes, which SQLite leaves unused for its locks, and with auto-vacuum
/// the pointer map, page 2 and every 820th after it (file format sections 1.3 to 1.5 and 1.8).
fn pages_outside_trees(header: &[u8; PAGE_SIZE]) -> u64 {
    const POINTER_MAP_STEP: u64 = PAGE_SIZE as u64 / 5 + 1;
    let pages = u64::from(be_uint(&header[28..32]));
    let mut outside = 1 + u64::from(be_uint(&header[36..40]));
    outside += u64::from(pages * PAGE_SIZE as u64 > 1 << 30);
    if be_uint(&header[52..56]) != 0 {
        outside += (pages - 1).div_ceil(POINTER_MAP_STEP);
    }
    outside
}

/// A size or serial type below 2^14 as SQLite writes it (file format section 1.6, varint).
fn varint(n: usize) -> Vec<u8> {
    match n {
        0..=0x7f => vec![n as u8],
        _ => vec![0x80 | (n >> 7) as u8, (n & 0x7f) as u8],
    }
}

/// The root page of the `sqlite_master` row in `cell`, where the row is the given one: rowid, then
/// the record `(type, name, tbl_name, rootpage, sql)`. The rowid, one byte up to 127, may be any: it
/// tells how many tables and indexes were made before, also those dropped since.
fn root_page(cell: &[u8], kind: &str, name: &str, sql: &str) -> Option<u32> {
    // The serial type of an integer of 1 to 4 bytes is its length; of a text, 13 + 2 * length.
    (1..=4).find_map(|width: usize| {
        let texts = [kind, name, "TaxidInfo"];
        let mut types: Vec<u8> = texts
            .iter()
            .flat_map(|t| varint(13 + 2 * t.len()))
            .collect();
        types.push(width as u8);
        types.extend(varint(13 + 2 * sql.len()));
        let texts = texts.concat();
        let header = 1 + types.len();
        let size = varint(header + texts.len() + width + sql.len());
        let (rowid, record) = cell.strip_prefix(&size[..])?.split_first()?;
        let mut start = vec![header as u8];
        start.extend(types);
        start.extend(texts.bytes());
        let (root, rest) = record.strip_prefix(&start[..])?.split_at_checked(width)?;
        (*rowid < 0x80 && rest.starts_with(sql.as_bytes())).then(|| be_uint(root))
    })
}

/// The integer of serial type `serial` at the start of `b`, and what follows it (file format
/// section 2.1); `None` for a value of another kind.
fn integer(serial: u8, b: &[u8]) -> Option<(i64, &[u8])> {
    let width = match serial {
        1..=4 => usize::from(serial),
        5 => 6,
        6 => 8,
        8 | 9 => return Some((i64::from(serial - 8), b)),
        _ => return None,
    };
    let (value, rest) = b.split_at_checked(width)?;
    let sign = if value[0] & 0x80 != 0 { -1 } else { 0 };
    let value = value.iter().fold(sign, |a, &c| (a << 8) | i64::from(c));
    Some((value, rest))
}

/// The index entry whose payload size starts `cell`: a record of three integers, 28 bytes at most.
fn entry(cell: &[u8]) -> Option<Entry> {
    let &[size, 4, parent, taxid, rowid, ref body @ ..] = cell else {
        return None;
    };
    let (parent, rest) = integer(parent, body)?;
    let (taxid, rest) = integer(taxid, rest)?;
    let (rowid, rest) = integer(rowid, rest)?;
    let entry = (i32::try_from(parent).ok()?, i32::try_from(taxid).ok()?);
    (rowid == taxid && usize::from(size) == 4 + body.len() - rest.len()).then_some(entry)
}

/// The free bytes of a page whose cell offsets end at `end` (file format section 1.6): the gap up to
/// the first cell, the fragments, and the chain of free blocks, each `(next block, size)`.
fn free_bytes(data: &[u8], end: usize) -> Option<usize> {
    let gap = (be_uint(&data[5..7]) as usize).checked_sub(end)?;
    let mut free = gap + usize::from(data[7]);
    let mut block = be_uint(&data[1..3]) as usize;
    while block != 0 {
        let head = data.get(block..block + 4)?;
        let next = be_uint(&head[..2]) as usize;
        if next != 0 && next <= block {
            return None;
        }
        free += be_uint(&head[2..]) as usize;
        block = next;
    }
    Some(free)
}

/// The child pages of an interior page of a table or an index.
fn child_pages(data: &[u8]) -> Option<Vec<u32>> {
    let cells = be_uint(&data[3..5]) as usize;
    let child = |at: usize| Some(be_uint(data.get(at..at + 4)?));
    data.get(12..12 + 2 * cells)?
        .chunks_exact(2)
        .map(|offset| child(be_uint(offset) as usize))
        .chain([child(8)])
        .collect()
}

impl Page {
    /// File format section 1.6: the type (2 interior, 10 leaf), the number of cells at 3, the last
    /// child at 8 of an interior page, then the offsets of the cells.
    fn of(data: &[u8]) -> Option<Page> {
        let interior = match data[0] {
            2 => true,
            10 => false,
            _ => return None,
        };
        let cells = be_uint(&data[3..5]) as usize;
        let at = if interior { 12 } else { 8 };
        let mut page = Page {
            entries: Vec::with_capacity(cells),
            children: Vec::new(),
        };
        // A page that has lost a cell from its list is not filled.
        let mut filled = at + 2 * cells + free_bytes(data, at + 2 * cells)?;
        for offset in data.get(at..at + 2 * cells)?.chunks_exact(2) {
            let mut cell = data.get(be_uint(offset) as usize..)?;
            if interior {
                let (child, rest) = cell.split_at_checked(4)?;
                page.children.push(be_uint(child));
                cell = rest;
                filled += 4;
            }
            let entry = entry(cell)?;
            filled += 1 + usize::from(cell[0]);
            if page.entries.last().is_some_and(|last| *last >= entry) {
                return None;
            }
            page.entries.push(entry);
        }
        if interior {
            page.children.push(be_uint(&data[8..12]));
        }
        (filled == PAGE_SIZE).then_some(page)
    }
}

impl<'r, R: ReadAt + ?Sized> TaxonomySqlite<'r, R> {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:50-68
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:76-106
    // NCBI's sanity check asks for one table and one index of these names and leaves the rest to
    // SQLite; here the two rows are NCBI's, whole.
    /// Opens the file `src`: its header, its size and its two `sqlite_master` rows, all on page 1.
    pub fn open(src: &'r R) -> Result<Self, ReadError> {
        if src.len() < PAGE_SIZE as u64 {
            return Err(refused());
        }
        let mut page = [0u8; PAGE_SIZE];
        src.read_exact_at(&mut page, 0)?;
        let whole = u64::from(be_uint(&page[28..32])) * PAGE_SIZE as u64 == src.len();
        // The page's b-tree header follows the file's 100 bytes: a table leaf (13) of two cells.
        if !page.starts_with(HEADER) || !whole || page[100] != 13 || page[103..105] != [0, 2] {
            return Err(refused());
        }
        let cell = |at: usize| page.get(be_uint(&page[at..at + 2]) as usize..);
        let table_root = cell(108)
            .and_then(|cell| root_page(cell, "table", "TaxidInfo", TABLE_SQL))
            .ok_or_else(refused)?;
        let index_root = cell(110)
            .and_then(|cell| root_page(cell, "index", "TaxidInfoCompositeIdx_parent", INDEX_SQL))
            .ok_or_else(refused)?;
        Ok(TaxonomySqlite {
            src,
            table_root,
            index_root,
            outside: pages_outside_trees(&page),
            checked: Cell::new(false),
            cache: RefCell::new(vec![None; CACHE_SLOTS]),
        })
    }

    fn page(&self, number: u32) -> Result<Rc<Page>, ReadError> {
        let slot = number as usize % CACHE_SLOTS;
        if let Some((cached, page)) = &self.cache.borrow()[slot] {
            if *cached == number {
                return Ok(Rc::clone(page));
            }
        }
        let page = Rc::new(Page::of(&self.read(number)?).ok_or_else(refused)?);
        self.cache.borrow_mut()[slot] = Some((number, Rc::clone(&page)));
        Ok(page)
    }

    fn read(&self, number: u32) -> Result<[u8; PAGE_SIZE], ReadError> {
        let end = u64::from(number) * PAGE_SIZE as u64;
        if number == 0 || end > self.src.len() {
            return Err(refused());
        }
        let mut data = [0u8; PAGE_SIZE];
        self.src.read_exact_at(&mut data, end - PAGE_SIZE as u64)?;
        Ok(data)
    }

    /// The first query's check that the two trees hold every page that they should.
    fn check_trees(&self) -> Result<(), ReadError> {
        if !self.checked.get() {
            let trees = self.tree_pages(self.table_root, 5, 13)?
                + self.tree_pages(self.index_root, 2, 10)?;
            if self.outside + trees != self.file_pages() {
                return Err(refused());
            }
            self.checked.set(true);
        }
        Ok(())
    }

    fn file_pages(&self) -> u64 {
        self.src.len() / PAGE_SIZE as u64
    }

    /// The number of pages of the tree below `root`, whose page types are `interior` and `leaf`. Of
    /// the leaves, all on one level, it reads the first.
    fn tree_pages(&self, root: u32, interior: u8, leaf: u8) -> Result<u64, ReadError> {
        let mut level = vec![root];
        let mut pages = 0;
        loop {
            pages += level.len() as u64;
            // A damaged tree may lead back to a page above.
            if pages > self.file_pages() {
                return Err(refused());
            }
            let mut below = Vec::new();
            for (i, &number) in level.iter().enumerate() {
                let data = self.read(number)?;
                if i == 0 && data[0] == leaf {
                    return Ok(pages);
                }
                let children = (data[0] == interior).then(|| child_pages(&data)).flatten();
                below.extend(children.ok_or_else(refused)?);
            }
            level = below;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:40-48
    /// Appends the taxids whose parent is one of `parents` (ascending, at least one), in the index's
    /// order, from the subtree of page `number`, `depth` levels below the root, whose entries lie
    /// between `low` and `high`. It reads the pages that a seek of each parent would read, each once.
    /// The bounds also keep a damaged tree from leading to one page twice.
    fn children(
        &self,
        mut parents: &[i32],
        number: u32,
        depth: usize,
        (low, high): (Option<Entry>, Option<Entry>),
        out: &mut Vec<i32>,
    ) -> Result<(), ReadError> {
        let page = self.page(number)?;
        let entries = &page.entries;
        // Only the root of an empty index has no entry.
        let sound = match (entries.first(), entries.last()) {
            (Some(first), Some(last)) => {
                low.is_none_or(|low| low < *first) && high.is_none_or(|high| *last < high)
            }
            _ => depth == 0 && page.children.is_empty(),
        };
        if !sound || depth >= MAX_DEPTH {
            return Err(refused());
        }
        let mut at = 0;
        while let Some(&parent) = parents.first() {
            at += entries[at..].partition_point(|entry| entry.0 < parent);
            let next = entries.get(at).copied();
            if let Some(&child) = page.children.get(at) {
                let low = at
                    .checked_sub(1)
                    .map_or(low, |before| Some(entries[before]));
                let below = next.map_or(parents.len(), |next| {
                    parents.partition_point(|&parent| parent <= next.0)
                });
                let bounds = (low, next.or(high));
                self.children(&parents[..below], child, depth + 1, bounds, out)?;
            }
            let Some((of, taxid)) = next else {
                break;
            };
            let passed = parents.iter().take_while(|&&parent| parent < of).count();
            parents = &parents[passed..];
            if parents.first() == Some(&of) {
                out.push(taxid);
            }
            at += 1;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/tax4blastsqlite.cpp:108-126
    /// All proper descendants of `taxid`, one level of the tree after the other, each level
    /// ascending (SQLite's recursive query gives the same taxids in another order, which no caller
    /// reads); none for `taxid <= 0` and for a taxid that the file does not hold.
    ///
    /// Taxid 1 is its own parent in NCBI's file, and NCBI's query for it never ends (`UNION ALL`).
    /// LOSAT visits each taxid once (DI-8 DECISIONS 10, an approved difference of the
    /// PD-LOSAT-NCBI-DEFECTS kind): for a taxid in a cycle of parents the result is every taxid
    /// reachable from it, itself left out as for any other.
    pub fn descendants(&self, taxid: i32) -> Result<Vec<i32>, ReadError> {
        if taxid <= 0 {
            return Ok(Vec::new());
        }
        self.check_trees()?;
        let mut found = Vec::new();
        let mut seen = FxHashSet::from_iter([taxid]);
        // One level of the tree after the other: its taxids are looked up together.
        let mut level = vec![taxid];
        while !level.is_empty() {
            let mut below = Vec::new();
            self.children(&level, self.index_root, 0, (None, None), &mut below)?;
            below.retain(|&child| seen.insert(child));
            below.sort_unstable();
            found.extend_from_slice(&below);
            level = below;
        }
        Ok(found)
    }
}

#[cfg(test)]
#[path = "tax_sqlite_tests.rs"]
mod tests;
