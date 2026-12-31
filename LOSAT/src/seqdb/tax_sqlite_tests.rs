use super::*;
use crate::seqdb::exercise_tests::{read_sqlite, tax_tree, TREE_TAXIDS};
use std::path::{Path, PathBuf};

fn sorted(db: &TaxonomySqlite<'_, impl ReadAt + ?Sized>, taxid: i32) -> Vec<i32> {
    let mut got = db
        .descendants(taxid)
        .unwrap_or_else(|e| panic!("taxid {taxid}: {e}"));
    got.sort_unstable();
    got
}

/// Compares `db` with the lines `T: sorted descendants` of `tests/seqdb/tax_sqlite_ref.py` (NCBI's
/// query run by SQLite; a walk that visits each taxid once for a taxid in a cycle); their number.
fn check(db: &TaxonomySqlite<'_, impl ReadAt + ?Sized>, expected: &str) -> usize {
    let mut lines = 0;
    for line in expected.lines() {
        let (taxid, rest) = line.split_once(':').unwrap();
        let want: Vec<i32> = rest
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(sorted(db, taxid.parse().unwrap()), want, "taxid {taxid}");
        lines += 1;
    }
    lines
}

/// The cases of NCBI's unit test on a tree of 1,500 rows: no taxid (0, -5), an absent one, a clade,
/// a leaf; and taxid 1, a cycle of two taxids, and a parent without a row of its own.
// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_tax4blast_unit_test.cpp:43-53 InvalidTaxonomyId
// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_tax4blast_unit_test.cpp:55-63 TaxonomyIdNotFound
// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_tax4blast_unit_test.cpp:65-81 RetrieveHumanTaxids
// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_tax4blast_unit_test.cpp:83-92 RetrieveLeafNodeTaxid_Neanderthal
#[test]
fn the_tree_fixture_is_read_as_sqlite_reads_it() {
    let tree = tax_tree();
    let db = TaxonomySqlite::open(&tree).unwrap();
    let expected = include_str!("../../tests/seqdb/taxsqlite/tree.ref");
    assert_eq!(check(&db, expected), 215);
    let below_5 = sorted(&db, 5);
    assert_eq!(sorted(&db, 77), [&[5], &below_5[..]].concat());
}

/// The files of NCBI's form that the searches' and tools' frozen rows read.
#[test]
fn the_small_copies_of_ncbis_file_open() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    for (file, taxid, count) in [
        ("db_search/taxfilter/taxonomy4blast.sqlite3", 1, 225),
        ("db_search/taxfilter/root/taxonomy4blast.sqlite3", 1, 223),
        ("blastdbcmd/j/jtax5/taxonomy4blast.sqlite3", 562, 0),
    ] {
        let bytes = std::fs::read(tests.join(file)).unwrap();
        let db = TaxonomySqlite::open(&bytes).unwrap();
        assert_eq!(sorted(&db, taxid).len(), count, "{file}");
    }
}

/// `text` replaced by `by`, of the same length, on page 1.
fn put(file: &mut [u8], text: &str, by: &str) {
    assert_eq!(text.len(), by.len());
    let at = file[..PAGE_SIZE]
        .windows(text.len())
        .position(|w| w == text.as_bytes())
        .unwrap();
    file[at..at + by.len()].copy_from_slice(by.as_bytes());
}

fn be16(file: &[u8], at: usize) -> usize {
    usize::from(u16::from_be_bytes([file[at], file[at + 1]]))
}

/// [`tax_tree`] made longer by pages that no tree holds and nothing reads.
struct Longer(Vec<u8>, u64);

impl Longer {
    fn new(pages: u32, free: u32, auto_vacuum: bool) -> Self {
        let mut tree = tax_tree();
        tree[28..32].copy_from_slice(&pages.to_be_bytes());
        tree[36..40].copy_from_slice(&free.to_be_bytes());
        tree[55] = u8::from(auto_vacuum);
        Longer(tree, u64::from(pages) * PAGE_SIZE as u64)
    }
}

impl ReadAt for Longer {
    fn len(&self) -> u64 {
        self.1
    }
    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> Result<(), ReadError> {
        self.0.read_exact_at(buf, offset)
    }
}

/// Free pages, the page of SQLite's locks (page 262,145) and pointer-map pages (2, 822, ...) are in
/// no tree of a sound file; a page more or less is damage.
#[test]
fn the_pages_outside_the_trees_are_counted() {
    let tree = tax_tree();
    let own = (tree.len() / PAGE_SIZE) as u32;
    let want = sorted(&TaxonomySqlite::open(&tree).unwrap(), 1);
    // (pages, free pages, auto-vacuum)
    for (pages, free, auto_vacuum) in [
        (own + 3, 3, false),
        (own + 1, 0, true),
        (821, 820 - own, true),
        (822, 820 - own, true),
        (262_144, 262_144 - own, false),
        (262_145, 262_144 - own, false),
        (262_145, 262_144 - own - 320, true),
    ] {
        let name = format!("{pages} pages, {free} free, auto-vacuum {auto_vacuum}");
        let file = Longer::new(pages, free, auto_vacuum);
        assert_eq!(
            sorted(&TaxonomySqlite::open(&file).unwrap(), 1),
            want,
            "{name}"
        );
        for free in [free + 1, free.wrapping_sub(1)] {
            let file = Longer::new(pages, free, auto_vacuum);
            let error = TaxonomySqlite::open(&file).unwrap().descendants(1);
            assert_eq!(error.expect_err(&name).to_string(), REFUSAL, "{name}");
        }
    }
}

/// SQLite gives the index another rowid in `sqlite_master` when a table was made before it and
/// dropped: NCBI's two statements all the same.
#[test]
fn the_rowids_of_the_two_statements_may_be_any() {
    let mut file = tax_tree();
    let want = sorted(&TaxonomySqlite::open(&file).unwrap(), 1);
    // The rowid follows the payload size, a varint of one or two bytes.
    for (offset, rowid) in [(108, 2), (110, 127)] {
        let row = be16(&file, offset);
        let at = row + if file[row] < 0x80 { 1 } else { 2 };
        assert_eq!(usize::from(file[at]), (offset - 106) / 2);
        file[at] = rowid;
    }
    assert_eq!(sorted(&TaxonomySqlite::open(&file).unwrap(), 1), want);
}

/// Every other form, and a file cut short, ends in the one error when it opens.
// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_tax4blast_unit_test.cpp:102-109 InvalidSQLiteDatabase
#[test]
fn a_file_of_another_form_is_refused() {
    type Change = fn(&mut Vec<u8>);
    let cases: [(&str, Change); 16] = [
        ("empty", |f| f.clear()),
        ("not a database", |f| f[0] = b's'),
        ("cut in page 1", |f| f.truncate(PAGE_SIZE - 1)),
        ("cut by a byte", |f| f.truncate(f.len() - 1)),
        ("cut by a page", |f| f.truncate(f.len() - PAGE_SIZE)),
        ("a page too long", |f| f.resize(f.len() + PAGE_SIZE, 0)),
        ("pages of 8192", |f| f[16] = 0x20),
        ("a write-ahead log", |f| f[18..20].fill(2)),
        ("reserved bytes", |f| f[20] = 8),
        ("a third schema row", |f| f[104] = 3),
        ("other white space", |f| put(f, "    taxid ", "\t   taxid ")),
        ("other letter case", |f| {
            put(f, "CREATE TABLE", "create table")
        }),
        ("a UNIQUE column", |f| {
            put(f, "parent          INTEGER", "parent INTEGER UNIQUE  ")
        }),
        ("the columns swapped", |f| {
            put(f, "(parent,taxid)", "(taxid,parent)")
        }),
        ("another index name", |f| put(f, "Idx_parent", "Idx_Parent")),
        ("a view", |f| put(f, "table", "view ")),
    ];
    for (name, change) in cases {
        let mut file = tax_tree();
        change(&mut file);
        let error = TaxonomySqlite::open(&file).err().expect(name);
        assert_eq!(error.to_string(), REFUSAL, "{name}");
    }
}

/// Damage inside the index is refused where it is read, never read as another answer.
#[test]
fn a_damaged_index_is_refused() {
    let tree = tax_tree();
    let root = TaxonomySqlite::open(&tree).unwrap().index_root as usize;
    let at = (root - 1) * PAGE_SIZE;
    assert_eq!(tree[at], 2, "the root is an interior page");
    let first_child = at + be16(&tree, at + 12);
    let child = be_uint(&tree[first_child..first_child + 4]) as usize;
    let leaf = (child - 1) * PAGE_SIZE;
    let entry = leaf + be16(&tree, leaf + 8);
    let schema = tree.windows(INDEX_SQL.len());
    let root_number = schema.clone().position(|w| w == INDEX_SQL.as_bytes());
    let root_number = root_number.unwrap() - 1;
    assert_eq!(usize::from(tree[root_number]), root);
    let fewer = |page: usize| ((be16(&tree, page + 3) - 1) as u16).to_be_bytes();
    // (offset, bytes)
    let cases: [(&str, usize, &[u8]); 18] = [
        (
            "the root is a leaf of the tree",
            root_number,
            &[child as u8],
        ),
        ("the root is the table's", root_number, &[2]),
        ("a leaf that lost its last cell", leaf + 3, &fewer(leaf)),
        ("a root that lost its last cell", at + 3, &fewer(at)),
        ("the root is no index page", at, &[13]),
        ("a leaf is no index page", leaf, &[0]),
        ("more cells than a page holds", leaf + 3, &[0xff, 0xff]),
        ("a leaf without cells", leaf + 3, &[0, 0]),
        ("a cell past the page", leaf + 8, &[0xff, 0xff]),
        (
            "two cells in one place",
            leaf + 10,
            &[tree[leaf + 8], tree[leaf + 9]],
        ),
        ("a child page past the file", first_child, &[0, 1, 0, 0]),
        ("child page 0", first_child, &[0; 4]),
        (
            "the root as its own child",
            first_child,
            &(root as u32).to_be_bytes(),
        ),
        ("one child twice", at + 8, &(child as u32).to_be_bytes()),
        ("another payload size", entry, &[tree[entry] + 1]),
        ("a NULL parent", entry + 2, &[0]),
        ("a text for taxid", entry + 3, &[15]),
        ("a rowid that is not the taxid", entry + 4, &[8]),
    ];
    for (name, offset, bytes) in cases {
        let mut file = tree.clone();
        file[offset..offset + bytes.len()].copy_from_slice(bytes);
        let db = TaxonomySqlite::open(&file).unwrap();
        let error = db.descendants(1).expect_err(name);
        assert_eq!(error.to_string(), REFUSAL, "{name}");
    }
}

/// A page of this file, which has no free pages, whose header, cell offsets or child page numbers
/// are damaged gives the error or the right answer, never another one: every bit of the headers and
/// page numbers, a bit of each offset's bytes.
#[test]
fn a_damaged_page_frame_never_gives_another_answer() {
    let tree = tax_tree();
    // The three trees of the fixture: every entry of the index is below one of them.
    let answer = |file: &Vec<u8>| -> Result<Vec<Vec<i32>>, ReadError> {
        let db = TaxonomySqlite::open(file)?;
        [1, 3, 77].map(|t| db.descendants(t)).into_iter().collect()
    };
    let want = answer(&tree).unwrap();
    let mut refused = 0;
    for page in (PAGE_SIZE..tree.len()).step_by(PAGE_SIZE) {
        let first_offset = match tree[page] {
            2 | 5 => 12,
            10 => 8,
            // A leaf of the table, which nothing reads.
            _ => continue,
        };
        let offsets = page + first_offset..page + first_offset + 2 * be16(&tree, page + 3);
        let mut flips: Vec<(usize, u8)> = Vec::new();
        let mut whole: Vec<usize> = (page..offsets.start).collect();
        if first_offset == 12 {
            let children = offsets.clone().step_by(2);
            whole.extend(
                children
                    .flat_map(|at| (0..4).map(move |i| (at, i)))
                    .map(|(at, i)| page + be16(&tree, at) + i),
            );
        }
        flips.extend(
            whole
                .iter()
                .flat_map(|&at| (0..8).map(move |bit| (at, 1 << bit))),
        );
        flips.extend(offsets.map(|at| (at, 1 << (at % 8))));
        for (at, bit) in flips {
            let mut file = tree.clone();
            file[at] ^= bit;
            match answer(&file) {
                Ok(got) => assert!(got == want, "byte {at}, bit {bit}: another answer"),
                Err(error) => {
                    assert_eq!(error.to_string(), REFUSAL);
                    refused += 1;
                }
            }
        }
    }
    assert!(refused > 3000, "{refused}");
}

/// The bytes of `data`, whose reads from `from` fail as the system's do
/// ([`ReadError::Unreadable`]).
struct FailsFrom<'a> {
    data: &'a [u8],
    from: u64,
}

impl ReadAt for FailsFrom<'_> {
    fn len(&self) -> u64 {
        self.data.len() as u64
    }

    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> Result<(), ReadError> {
        if offset + buf.len() as u64 > self.from {
            return Err(ReadError::Unreadable(crate::seqdb::SeqDbError::Read {
                path: PathBuf::from("taxonomy4blast.sqlite3"),
                source: std::io::Error::from_raw_os_error(5),
            }));
        }
        ReadAt::read_exact_at(self.data, buf, offset)
    }
}

// NCBI reference (598d8ae6): c++/src/db/sqlite/sqlitewrapp.cpp:649-655 (cited at
// `QueryReadFailure`)
/// A read that the system fails after the sanity check, while the query steps, is
/// `ReadError::Unreadable` of `descendants`, for which the callers write NCBI's texts
/// (`QueryReadFailure`: NCBI BLAST+ 2.17.0 with the reads of `tests/db_search/taxfilter`'s file
/// failing with EIO from offset 4096, line WQA D18b round 2, probe L3); one that fails at the
/// sanity check is `Unreadable` of `open`, which the callers take as a file that is not there.
#[test]
fn a_read_that_fails_in_the_query_gives_ncbis_sqlite_texts() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let data = std::fs::read(tests.join("db_search/taxfilter/taxonomy4blast.sqlite3")).unwrap();
    let late = FailsFrom {
        data: &data,
        from: 4096,
    };
    let db = TaxonomySqlite::open(&late).expect("the sanity check reads page 1 alone");
    let error = db
        .descendants(9606)
        .expect_err("the reads from offset 4096 fail");
    assert!(matches!(
        error,
        ReadError::Unreadable(crate::seqdb::SeqDbError::Read { .. })
    ));
    let early = FailsFrom {
        data: &data,
        from: 100,
    };
    assert!(matches!(
        TaxonomySqlite::open(&early),
        Err(ReadError::Unreadable(_))
    ));
    let root = crate::ncbi_exception::NCBI_BUILD_ROOT;
    let place = |line: u32, kind: &str, function: &str| {
        format!(
            "    T0 \"{root}/src/db/sqlite/sqlitewrapp.cpp\", line {line}: Error: \
             (CSQLITE_Exception::{kind}) ncbi::{function}() - "
        )
    };
    let ncbi_finalize = format!(
        "Error: (1010.3) [blastp] [Error in x_Finalize()] Exception: NCBI C++ Exception:\n\
         {}Error from sqlite3: [266] disk I/O error\n\
         {}Cannot finalize statement\n\n",
        place(193, "eStmtFinalize", "s_ProcessErrorCode"),
        place(684, "eStmtFinalize", "CSQLITE_Statement::x_Finalize"),
    );
    assert_eq!(
        String::from_utf8(QueryReadFailure::finalize_post("blastp")).unwrap(),
        crate::wording::losat_text(&ncbi_finalize)
    );
    let ncbi_step = format!(
        "NCBI C++ Exception:\n\
         {}Error from sqlite3: [266] disk I/O error\n\
         {}Error stepping through statement results\n",
        place(193, "eStmtStep", "s_ProcessErrorCode"),
        place(762, "eStmtStep", "CSQLITE_Statement::Step"),
    );
    assert_eq!(
        String::from_utf8(QueryReadFailure::step().what()).unwrap(),
        crate::wording::losat_text(&ncbi_step)
    );
}

/// Every width and constant of the file format's integers, and what is no taxid.
#[test]
fn an_entry_is_three_integers() {
    let cell = |types: [u8; 3], body: &[u8]| {
        let mut cell = vec![4 + body.len() as u8, 4];
        cell.extend(types);
        cell.extend(body);
        cell.push(0xee);
        entry(&cell)
    };
    assert_eq!(cell([8, 9, 9], &[]), Some((0, 1)));
    assert_eq!(cell([1, 2, 2], &[0xff, 1, 2, 1, 2]), Some((-1, 258)));
    assert_eq!(
        cell(
            [3, 4, 4],
            &[1, 0, 0, 0x7f, 255, 255, 255, 0x7f, 255, 255, 255]
        ),
        Some((65_536, i32::MAX))
    );
    assert_eq!(cell([5, 9, 9], &[0, 0, 0, 0, 1, 0]), Some((256, 1)));
    assert_eq!(cell([6, 9, 9], &[0, 0, 0, 0, 0, 0, 1, 0]), Some((256, 1)));
    // Past 32 bits, a rowid that differs, a real, and a reserved type.
    assert_eq!(cell([5, 9, 9], &[0, 1, 0, 0, 0, 0]), None);
    assert_eq!(cell([8, 9, 8], &[]), None);
    assert_eq!(cell([7, 9, 9], &[0; 8]), None);
    assert_eq!(cell([10, 9, 9], &[]), None);
}

/// Damaged files give an error or a result, never a panic or a hang.
#[test]
fn damaged_files_never_panic() {
    let mut seed: u64 = 0x1234_5678_9abc_def0;
    let mut random = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    let tree = tax_tree();
    let mut opens = 0;
    for round in 0..400 {
        let mut file = tree.clone();
        for _ in 0..=round % 6 {
            // Mostly the index: its page headers and cell pointers, then any byte.
            let page = random() % (tree.len() / PAGE_SIZE - 1) + 1;
            let span = if random() % 2 == 0 { 64 } else { PAGE_SIZE };
            file[page * PAGE_SIZE + random() % span] = random() as u8;
        }
        opens += usize::from(read_sqlite(&file, &TREE_TAXIDS));
    }
    assert_eq!(opens, 400);
}

/// Needs the real NCBI file: `LOSAT_TEST_TAX_SQLITE=/path/to/taxonomy4blast.sqlite3` (3.4 million
/// rows) and `LOSAT_TEST_TAX_SQLITE_EXPECTED`, the file that `tests/seqdb/tax_sqlite_ref.py`
/// writes from it with Python's `sqlite3`: a line `T: sorted descendants` for 212 taxids (NCBI's
/// query run by SQLite) and for taxid 1, whose NCBI query never ends (a walk of the whole tree).
#[test]
#[ignore = "needs LOSAT_TEST_TAX_SQLITE (the real taxonomy4blast.sqlite3) and LOSAT_TEST_TAX_SQLITE_EXPECTED"]
fn real_file_equals_sqlite3() {
    let variable = |name| std::env::var(name).unwrap_or_else(|_| panic!("{name}"));
    let file = std::fs::File::open(variable("LOSAT_TEST_TAX_SQLITE")).unwrap();
    let expected = std::fs::read_to_string(variable("LOSAT_TEST_TAX_SQLITE_EXPECTED")).unwrap();
    let db = TaxonomySqlite::open(&file).unwrap();
    assert_eq!(check(&db, &expected), 213);
}
