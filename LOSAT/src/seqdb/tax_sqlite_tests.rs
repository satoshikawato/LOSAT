use super::*;
use std::collections::HashMap;
use std::path::PathBuf;

/// Directory of the fixtures (small databases made with Python's `sqlite3` from the
/// schema text of NCBI's real file) and of their `.ref` files (NCBI's query run by SQLite).
fn fx_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxsqlite")
}

fn fnv(ids: &[i32]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for i in ids {
        for b in format!("{},", i).bytes() {
            h = (h ^ u64::from(b)).wrapping_mul(0x100000001b3);
        }
    }
    h
}

fn load(name: &str) -> Vec<u8> {
    std::fs::read(fx_dir().join(name)).unwrap_or_else(|e| panic!("fixture {}: {}", name, e))
}

/// Compare every node of a fixture with the reference written by gen_fx.py.
fn check_fixture(name: &str) {
    let data = load(&format!("{}.sqlite3", name));
    let db = TaxonomySqlite::open(&data).unwrap_or_else(|e| panic!("{}: open: {}", name, e));
    let refs = std::fs::read_to_string(fx_dir().join(format!("{}.ref", name))).unwrap();
    let mut n = 0;
    let mut full: HashMap<i64, Vec<i32>> = HashMap::new();
    for line in refs.lines() {
        let f: Vec<&str> = line.split(' ').collect();
        if f[0] == "wide" {
            continue;
        }
        if f[0] == "full" {
            full.insert(
                f[1].parse().unwrap(),
                f[2..]
                    .iter()
                    .filter(|s| !s.is_empty())
                    .map(|s| s.parse().unwrap())
                    .collect(),
            );
            continue;
        }
        let t: i64 = f[0].parse().unwrap();
        // taxids beyond i32 cannot be asked through the i32 API
        if t > i64::from(i32::MAX) {
            continue;
        }
        if f[1] == "LOOP" {
            // taxid 1 is its own parent: SQLite's query never ends; see `root_in_a_parent_cycle`
            continue;
        }
        let mut got = db
            .descendants(t as i32)
            .unwrap_or_else(|e| panic!("{} taxid {}: {}", name, t, e));
        got.sort_unstable();
        let (cnt, h): (usize, u64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        assert_eq!((got.len(), fnv(&got)), (cnt, h), "{} taxid {}", name, t);
        if let Some(want) = full.get(&t) {
            assert_eq!(&got, want, "{} taxid {}", name, t);
        }
        n += 1;
    }
    assert!(n > 50, "{}: only {} nodes compared", name, n);
    // taxid <= 0 and absent taxids
    assert_eq!(db.descendants(0).unwrap(), Vec::<i32>::new());
    assert_eq!(db.descendants(-5).unwrap(), Vec::<i32>::new());
    assert_eq!(db.descendants(i32::MAX).unwrap(), Vec::<i32>::new());
    println!("{}: {} nodes equal to sqlite3", name, n);
}

#[test]
fn fixture_page_512() {
    check_fixture("p512");
}

#[test]
fn fixture_utf16() {
    check_fixture("utf16");
}

/// Taxid 1 is its own parent (as in NCBI's file). NCBI's query for it never ends; LOSAT
/// skips visited taxids (DI-8 DECISIONS 10), so the result is every other node reachable from 1.
#[test]
fn root_in_a_parent_cycle() {
    for name in ["p512", "utf16"] {
        let data = load(&format!("{name}.sqlite3"));
        let db = TaxonomySqlite::open(&data).unwrap();
        let refs = std::fs::read_to_string(fx_dir().join(format!("{name}.ref"))).unwrap();
        // The reference lists every node of the fixture (the "1 LOOP" line is the root); the
        // nodes that 1 does not reach are 2 (parent NULL), 3 (parent 0) and the two absent ids.
        let mut want: Vec<i32> = Vec::new();
        let mut listed = 0;
        for l in refs.lines() {
            let f: Vec<&str> = l.split(' ').collect();
            if f[0] == "wide" || f[0] == "full" {
                continue;
            }
            listed += 1;
            let t: i64 = f[0].parse().unwrap();
            if [1, 2, 3, 12345, 999_999_999].contains(&t) {
                continue;
            }
            // sqlite3_column_int keeps the low 32 bits
            want.push(t as i32);
        }
        want.sort_unstable();
        let mut got = db.descendants(1).unwrap();
        got.sort_unstable();
        assert_eq!(got.len(), want.len(), "{name}");
        assert_eq!(got, want, "{name}");
        assert_eq!(listed, want.len() + 5, "{name}");
        assert!(!got.contains(&1));
    }
}

/// Two nodes that are each other's parent (20 and 21), and the root: the walk ends and
/// returns what NCBI's query would return before it started to repeat itself.
#[test]
fn parent_cycles_end() {
    let data = load("cycle.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    let d = |t: i32| {
        let mut v = db.descendants(t).unwrap();
        v.sort_unstable();
        v
    };
    assert_eq!(d(1), vec![10, 11]);
    assert_eq!(d(10), vec![11]);
    assert_eq!(d(20), vec![21, 22]);
    assert_eq!(d(21), vec![20, 22]);
    assert_eq!(d(22), Vec::<i32>::new());
    assert_eq!(d(30), Vec::<i32>::new());
    assert_eq!(d(31), Vec::<i32>::new());
}

#[test]
fn wide_taxid_truncates_like_getint() {
    // gen_fx.py stores taxid 5_000_000_000 as a child of the node named in the
    // `wide` line of the reference, and 5_000_000_001 as its child. GetInt keeps
    // the low 32 bits: 5_000_000_000 - 2^32 = 705_032_704. (The reference equality
    // of check_fixture already covers it; this names the values.)
    let data = load("p512.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    let refs = std::fs::read_to_string(fx_dir().join("p512.ref")).unwrap();
    let wide: i32 = refs
        .lines()
        .find_map(|l| l.strip_prefix("wide "))
        .unwrap()
        .parse()
        .unwrap();
    let got = db.descendants(wide).unwrap();
    assert!(
        got.contains(&705_032_704) && got.contains(&705_032_705),
        "{:?}",
        got
    );
}

#[test]
fn sanity_check_failures() {
    let data = load("noindex.sqlite3");
    let e = TaxonomySqlite::open_named(&data, "/db/taxonomy4blast.sqlite3")
        .err()
        .unwrap()
        .to_string();
    assert_eq!(
        e,
        "Database '/db/taxonomy4blast.sqlite3' does not have index TaxidInfoCompositeIdx_parent. Please run the following command or contact your system administrator to install it:\nupdate_blastdb.pl --decompress taxdb"
    );
    let e = TaxonomySqlite::open(&data).err().unwrap().to_string();
    assert!(
        e.starts_with("Database 'taxonomy4blast.sqlite3' does not have index "),
        "{}",
        e
    );
    // an empty file is an empty database: both missing, the index is reported first
    let empty = load("empty.bin");
    let e = TaxonomySqlite::open(&empty).err().unwrap().to_string();
    assert!(
        e.contains("does not have index TaxidInfoCompositeIdx_parent"),
        "{}",
        e
    );
    // the table row removed from sqlite_master, the index there: the index of NCBI's form on a
    // table that no earlier row made fails the schema load, before the sanity check
    let d = load("notable.sqlite3");
    let e = TaxonomySqlite::open(&d).err().unwrap().to_string();
    assert_eq!(
        e,
        "[11] database disk image is malformed: the schema load fails: an index on no table"
    );
}

#[test]
fn not_a_database() {
    let d = load("notdb.bin");
    let e = TaxonomySqlite::open(&d).err().unwrap().to_string();
    assert!(e.ends_with("[26] file is not a database"), "{}", e);
    let e = TaxonomySqlite::open(&b"SQLite format 3\0"[..])
        .err()
        .unwrap()
        .to_string();
    assert!(e.contains("not a database"), "{}", e);
}

#[test]
fn wal_refused() {
    let mut d = load("p512.sqlite3");
    d[18] = 2;
    d[19] = 2;
    let e = TaxonomySqlite::open(&d).err().unwrap().to_string();
    assert!(e.contains("WAL"), "{}", e);
}

#[test]
fn page_in_memory_and_vec_sources() {
    // the two impls of ReadAt answer the same
    let v = load("p512.sqlite3");
    let a = TaxonomySqlite::open(&v).unwrap();
    let b = TaxonomySqlite::open(v.as_slice()).unwrap();
    let first: i32 = {
        let refs = std::fs::read_to_string(fx_dir().join("p512.ref")).unwrap();
        refs.lines()
            .filter(|l| {
                !l.starts_with("full")
                    && !l.starts_with("wide")
                    && !l.contains("LOOP")
                    && !l.contains(" 0 ")
            })
            .map(|l| l.split(' ').next().unwrap().parse::<i64>().unwrap())
            .find(|&t| t < i64::from(i32::MAX))
            .unwrap() as i32
    };
    assert_eq!(a.descendants(first).unwrap(), b.descendants(first).unwrap());
    assert!(!a.descendants(first).unwrap().is_empty());
}

/// Random byte-damaged copies per fixture (the source test used 1500; kept short for a debug build).
const DAMAGE_ROUNDS: usize = 200;

/// Damaged files must give `Err` (or a result), never a panic or a hang.
#[test]
fn damaged_files_never_panic() {
    let mut seed: u64 = 0x1234_5678_9abc_def0;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for name in ["p512.sqlite3", "utf16.sqlite3"] {
        let orig = load(name);
        // the root, a node without children and the largest subtrees of the fixture
        let refs =
            std::fs::read_to_string(fx_dir().join(name.replace(".sqlite3", ".ref"))).unwrap();
        let mut big: Vec<(usize, i32)> = refs
            .lines()
            .filter(|l| !l.starts_with("wide") && !l.starts_with("full"))
            .filter_map(|l| {
                let f: Vec<&str> = l.split(' ').collect();
                Some((
                    f.get(1)?.parse().ok()?,
                    i32::try_from(f[0].parse::<i64>().ok()?).ok()?,
                ))
            })
            .collect();
        big.sort_unstable_by(|a, b| b.cmp(a));
        let mut ids: Vec<i32> = vec![1, 2, 705_032_704];
        ids.extend(big.iter().take(3).map(|b| b.1));
        // truncations
        for cut in [
            0usize,
            50,
            99,
            100,
            101,
            511,
            1000,
            orig.len() / 3,
            orig.len() / 2,
            orig.len() - 1,
        ] {
            let d = &orig[..cut.min(orig.len())];
            if let Ok(db) = TaxonomySqlite::open(d) {
                for &t in &ids {
                    let _ = db.descendants(t);
                }
            }
        }
        // random byte damage, mostly in the first pages and the cell pointers
        let mut opens = 0;
        for round in 0..DAMAGE_ROUNDS {
            let mut d = orig.clone();
            for _ in 0..(1 + round % 6) {
                let at = if rnd() % 3 == 0 {
                    (rnd() % 160) as usize
                } else {
                    (rnd() % d.len() as u64) as usize
                };
                d[at] = rnd() as u8;
            }
            if let Ok(db) = TaxonomySqlite::open(&d) {
                opens += 1;
                for &t in &ids {
                    let _ = db.descendants(t);
                }
            }
        }
        assert!(opens > 100, "{}: only {} damaged files opened", name, opens);
    }
}

// --- the real file ------------------------------------------------------------

/// Positioned reads of a real file (pread), the way the integration will use it.
struct FileSrc(std::fs::File, u64);

impl ReadAt for FileSrc {
    fn len(&self) -> u64 {
        self.1
    }
    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> Result<(), ReadError> {
        ReadAt::read_exact_at(&self.0, buf, offset)
    }
}

/// Needs the real NCBI file: `LOSAT_TEST_TAX_SQLITE=/path/to/taxonomy4blast.sqlite3` (3.4 million
/// rows) and `LOSAT_TEST_TAX_SQLITE_EXPECTED`, the file that `tests/seqdb/tax_sqlite_ref.py`
/// writes from it with Python's `sqlite3`: a line `T: sorted descendants` for 212 taxids (NCBI's
/// query run by SQLite) and for taxid 1, whose NCBI query never ends (a walk of the whole tree).
#[test]
#[ignore = "needs LOSAT_TEST_TAX_SQLITE (the real taxonomy4blast.sqlite3) and LOSAT_TEST_TAX_SQLITE_EXPECTED"]
fn real_file_equals_sqlite3() {
    let path = std::env::var("LOSAT_TEST_TAX_SQLITE").expect("LOSAT_TEST_TAX_SQLITE");
    let expected =
        std::env::var("LOSAT_TEST_TAX_SQLITE_EXPECTED").expect("LOSAT_TEST_TAX_SQLITE_EXPECTED");
    let t0 = std::time::Instant::now();
    let f = std::fs::File::open(&path).unwrap();
    let file = FileSrc(f.try_clone().unwrap(), f.metadata().unwrap().len());
    let db = TaxonomySqlite::open_named(&file, &path).unwrap();
    println!("real file: {} bytes, open {:?}", file.1, t0.elapsed());
    let refs = std::fs::read_to_string(&expected).unwrap();
    let mut total = 0usize;
    let mut count = 0usize;
    for line in refs.lines() {
        let (t, rest) = line.split_once(':').unwrap();
        let t: i32 = t.parse().unwrap();
        let want: Vec<i32> = rest
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let t1 = std::time::Instant::now();
        // root: SQLite never finishes; LOSAT returns the whole tree
        let mut got = db
            .descendants(t)
            .unwrap_or_else(|e| panic!("taxid {}: {}", t, e));
        let el = t1.elapsed();
        got.sort_unstable();
        assert_eq!(got, want, "taxid {}", t);
        total += got.len();
        count += 1;
        if got.len() > 20000 || [1, 9606, 561, 10090].contains(&t) {
            println!("taxid {:>8}: {:>8} descendants in {:?}", t, got.len(), el);
        }
    }
    assert_eq!(count, 213, "{expected}: lines");
    println!(
        "{} taxids equal to sqlite3 ({} descendants in all)",
        count, total
    );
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
    let data = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/taxfilter/taxonomy4blast.sqlite3"),
    )
    .unwrap();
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
    let failure = QueryReadFailure::of(&error).expect("a failed read is SQLite's read error");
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
        String::from_utf8(
            failure
                .finalize_post("blastp")
                .expect("a step is finalized")
        )
        .unwrap(),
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
        String::from_utf8(failure.exception().what()).unwrap(),
        crate::wording::losat_text(&ncbi_step)
    );
}

/// p512.sqlite3 followed by overflow pages up to `pages` pages of 512 bytes: page `n` (from 1)
/// past the fixture names `next(n)` as the next page of its chain and holds the byte `n as u8` in
/// each of its `U-4` payload bytes.
struct ChainSrc {
    base: Vec<u8>,
    pages: u64,
    next: fn(u64) -> u64,
}

impl ReadAt for ChainSrc {
    fn len(&self) -> u64 {
        self.pages * 512
    }

    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> Result<(), ReadError> {
        if let Some(stored) = self.base.get(offset as usize..offset as usize + buf.len()) {
            buf.copy_from_slice(stored);
            return Ok(());
        }
        let page = offset / 512 + 1;
        let next = (self.next)(page) as u32;
        for (i, byte) in buf.iter_mut().enumerate() {
            let within = (offset % 512) as usize + i;
            *byte = match within {
                0..=3 => next.to_be_bytes()[within],
                _ => page as u8,
            };
        }
        Ok(())
    }
}

/// The first `want` bytes of a payload of `want` bytes, 4 of them on its page and the rest on the
/// chain from page 4096 of `src`, whose b-tree has `page_count` pages.
fn chain_payload(src: &ChainSrc, page_count: u64, want: u64) -> Result<Vec<u8>, ReadError> {
    let mut db = TaxonomySqlite::open(src).unwrap();
    db.page_count = page_count;
    let mut page_bytes = vec![0u8; 512];
    page_bytes[4..8].copy_from_slice(&4096u32.to_be_bytes());
    let mut pl = Payload {
        page: Arc::new(page_bytes),
        start: 0,
        size: want,
        local: 4,
        at: None,
    };
    let mut out = Vec::new();
    db.read_payload(&mut pl, 0, want, &mut |b| out.extend_from_slice(b))?;
    Ok(out)
}

// SQLite reads a cell's payload through its overflow chain until it has the bytes it needs: no
// limit of its own below SQLITE_MAX_LENGTH (1e9 bytes) and no check for a page met twice (only
// `PRAGMA integrity_check` reports one). NCBI BLAST+ 2.17.0 reads such a taxonomy4blast.sqlite3 as
// any other (PR #2056 review 1: a view of 1.2 MB in sqlite_master, a 20 KB view whose chain loops
// 4 -> 5 -> 6 -> 4; rc 0 and the hits of the intact file). LOSAT reads both: a payload past 1 MiB,
// and a chain that loops, followed until the payload's bytes are read.
#[test]
fn payload_prefix_reads_long_and_looping_overflow_chains_as_sqlite_does() {
    let chunk = 512 - 4;
    // 2 MiB: 4 bytes on the cell's page, the rest on 4,129 overflow pages of 508 bytes, pages
    // 4096 to 8224 of a file of 8,448 pages.
    let long = ChainSrc {
        base: load("p512.sqlite3"),
        pages: 8_448,
        next: |n| n + 1,
    };
    let want = 2 * 1024 * 1024;
    let out = chain_payload(&long, long.pages, want).unwrap();
    assert_eq!(out.len() as u64, want);
    for (k, piece) in out[4..].chunks(chunk).enumerate() {
        assert!(
            piece.iter().all(|&byte| byte == (4096 + k) as u8),
            "page {k}"
        );
    }

    let looping = ChainSrc {
        base: load("p512.sqlite3"),
        pages: 8_192,
        next: |n| if n == 4098 { 4096 } else { n + 1 },
    };
    let out = chain_payload(&looping, looping.pages, 20_000).unwrap();
    assert_eq!(out.len(), 20_000);
    for (k, piece) in out[4..].chunks(chunk).enumerate() {
        assert!(
            piece.iter().all(|&byte| byte == (4096 + k % 3) as u8),
            "page {k}"
        );
    }
}

// SQLite 3.26.0, which NCBI BLAST+ 2.17.0 links, reads an overflow page through its pager with no
// check against the b-tree's page count (`accessPayload`): a page that the file holds past that
// count reads from the file, and a page past the end of the file reads as zeros
// (`getPageNormal`), whose next page number, 0, ends the chain. NCBI reads a
// taxonomy4blast.sqlite3 whose 20 KB view names, for its last overflow page, the page after the
// file's last one (rc 0, the hits of the intact file, empty standard error; PR #2056 fix round 1,
// pr2056/fix2/probe_past). A chain that needs bytes past that zero page ends early, as in SQLite;
// the pager refuses the lock page (the one at byte 0x40000000), a page past 2^31 - 1, and one past
// its limit `SQLITE_MAX_PAGE_COUNT`.
#[test]
fn overflow_pages_past_the_page_count_read_as_sqlite_reads_them() {
    let chunk = 512 - 4;
    let src = ChainSrc {
        base: load("p512.sqlite3"),
        pages: 8_192,
        next: |n| n + 1,
    };
    let page_bytes = |out: &[u8]| {
        out.chunks(chunk)
            .enumerate()
            .all(|(k, piece)| piece.iter().all(|&byte| byte == (4096 + k) as u8))
    };
    // Pages 4096 to 8192 of the file, then 100 bytes of page 8193, past its end: zeros.
    let held = 4_097 * chunk;
    let want = 4 + held as u64 + 100;
    let out = chain_payload(&src, src.pages, want).unwrap();
    assert_eq!(out.len() as u64, want);
    assert!(page_bytes(&out[4..4 + held]));
    assert!(out[4 + held..].iter().all(|&byte| byte == 0));
    // Bytes left past the zero page: the chain ends early.
    let error = chain_payload(&src, src.pages, want + chunk as u64)
        .unwrap_err()
        .to_string();
    assert!(error.contains("overflow chain ends early"), "{error}");
    // The b-tree's page count (the header's) below the pages of the file: the chain reads on.
    let out = chain_payload(&src, 4_096, 4 + 3 * chunk as u64).unwrap();
    assert!(page_bytes(&out[4..]));
    let refused: [(fn(u64) -> u64, &str); 3] = [
        (
            |n| if n == 4096 { 2_097_153 } else { n + 1 },
            "[11] database disk image is malformed",
        ),
        (
            |n| if n == 4096 { 2_147_483_648 } else { n + 1 },
            "[11] database disk image is malformed",
        ),
        (
            |n| if n == 4096 { 1_073_741_824 } else { n + 1 },
            "[13] database or disk is full",
        ),
    ];
    for (next, code) in refused {
        let src = ChainSrc {
            base: load("p512.sqlite3"),
            pages: 8_192,
            next,
        };
        let error = chain_payload(&src, src.pages, 4 + 2 * chunk as u64)
            .unwrap_err()
            .to_string();
        assert!(error.starts_with(code), "{error}");
    }
}

// --- payload reads as SQLite 3.26.0 makes them (line RL4, item tax-sqlite-loop-payload-over-file) ---
//
// The files are those of the item's probes (NCBI BLAST+ 2.17.0, `blastn -db tfe_n -taxids 7742`,
// 2026-12-22), made from `tests/db_search/taxfilter/taxonomy4blast.sqlite3` with a view whose
// definition overflows (chain_*), or the same rows in an auto-vacuum database (autovacuum_*).

/// The descendants of 7742 in the taxfilter file, which every probe file holds.
fn taxfilter_7742() -> Vec<i32> {
    let data = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/taxfilter/taxonomy4blast.sqlite3"),
    )
    .unwrap();
    let mut ids = TaxonomySqlite::open(&data)
        .unwrap()
        .descendants(7742)
        .unwrap();
    ids.sort_unstable();
    assert!(!ids.is_empty());
    ids
}

fn sorted_7742(name: &str) -> Vec<i32> {
    let data = load(name);
    let db = TaxonomySqlite::open(&data).unwrap_or_else(|e| panic!("{name}: open: {e}"));
    let mut ids = db
        .descendants(7742)
        .unwrap_or_else(|e| panic!("{name}: {e}"));
    ids.sort_unstable();
    ids
}

/// The view's payload size raised past the size of the file (19,851 to 132,627 bytes) and its
/// overflow chain made a loop: SQLite reads the columns it needs page by page around the loop, and
/// NCBI expands the taxids (probe loop: no warning, the hits of the intact file). Before this item
/// the reader refused a payload larger than the file at open (the warning of a missing file).
#[test]
fn a_payload_larger_than_the_file_on_a_looping_chain_opens() {
    assert_eq!(sorted_7742("chain_loop.sqlite3"), taxfilter_7742());
}

/// The view's last overflow page held in part by the file (258 of 512 bytes): the pager reads the
/// rest as zeros, in NCBI as here (probe cut).
#[test]
fn a_last_page_held_in_part_reads_as_zeros() {
    assert_eq!(sorted_7742("chain_cut.sqlite3"), taxfilter_7742());
}

/// Auto-vacuum: the next-page number of an overflow page that a column read passes over is zero,
/// but the pointer map names the page after it as the successor, so SQLite never reads it (probe
/// avnext: NCBI expands the taxids). Before this item the reader followed the chain and refused
/// it as ending early at open.
#[test]
fn auto_vacuum_passes_over_a_page_by_the_pointer_map() {
    assert_eq!(sorted_7742("autovacuum_next.sqlite3"), taxfilter_7742());
}

/// Auto-vacuum with an intact chain but a pointer-map entry of type 0 for the page that the guess
/// looks up: SQLite finds the file damaged at the schema load (probe avptrmap: NCBI's warning of a
/// missing file, which every error of `open` gives). Before this item the reader never read the
/// pointer map and opened the file.
#[test]
fn auto_vacuum_pointer_map_entry_of_no_type_is_corrupt() {
    let data = load("autovacuum_ptrmap.sqlite3");
    let error = TaxonomySqlite::open(&data)
        .err()
        .expect("a damaged pointer map")
        .to_string();
    assert!(error.starts_with(CORRUPT), "{error}");
}

/// An index entry whose parent is a text of 2,000 bytes with its overflow chain cut after its first
/// page: the query reads every key it meets whole, and that read finds the chain ending early.
/// NCBI posts the finalize error "[11] database disk image is malformed" and fails the taxid list
/// (probe idxtext); the step's exception has the same text (probe idxtext_dbcmd, blastdbcmd exit
/// status 255). Before this item the reader read the keys in part and gave the descendants.
#[test]
fn an_index_key_cut_short_fails_the_query_with_sqlites_corrupt_error() {
    let data = load("index_text.sqlite3");
    let db = TaxonomySqlite::open(&data).expect("the sanity check does not read the index");
    let error = db.descendants(7742).expect_err("a damaged index key");
    let failure = QueryReadFailure::of(&error).expect("SQLite's error");
    let root = crate::ncbi_exception::NCBI_BUILD_ROOT;
    let place = |line: u32, kind: &str, function: &str| {
        format!(
            "    T0 \"{root}/src/db/sqlite/sqlitewrapp.cpp\", line {line}: Error: \
             (CSQLITE_Exception::{kind}) ncbi::{function}() - "
        )
    };
    let ncbi_finalize = format!(
        "Error: (1010.3) [blastn] [Error in x_Finalize()] Exception: NCBI C++ Exception:\n\
         {}Error from sqlite3: [11] database disk image is malformed\n\
         {}Cannot finalize statement\n\n",
        place(193, "eStmtFinalize", "s_ProcessErrorCode"),
        place(684, "eStmtFinalize", "CSQLITE_Statement::x_Finalize"),
    );
    assert_eq!(
        String::from_utf8(
            failure
                .finalize_post("blastn")
                .expect("a step is finalized")
        )
        .unwrap(),
        crate::wording::losat_text(&ncbi_finalize)
    );
    let ncbi_step = format!(
        "NCBI C++ Exception:\n\
         {}Error from sqlite3: [11] database disk image is malformed\n\
         {}Error stepping through statement results\n",
        place(193, "eStmtStep", "s_ProcessErrorCode"),
        place(762, "eStmtStep", "CSQLITE_Statement::Step"),
    );
    assert_eq!(
        String::from_utf8(failure.exception().what()).unwrap(),
        crate::wording::losat_text(&ncbi_step)
    );
}

/// The reader's own refusals have no SQLite error: the callers write no SQLite text for them.
#[test]
fn only_sqlites_errors_have_sqlite_texts() {
    for (text, sqlite) in [
        (format!("{CORRUPT}: overflow chain ends early"), true),
        (FULL.to_string(), true),
        (TOO_BIG.to_string(), true),
        (
            "the taxonomy file is damaged: x lies past the end of its page".to_string(),
            false,
        ),
        (TaxonomySqlite::<[u8]>::shared_pages().to_string(), false),
    ] {
        assert_eq!(
            QueryReadFailure::of(&ReadError::Format(text.clone())).is_some(),
            sqlite,
            "{text}"
        );
    }
}

/// A record whose header gives its columns one byte less than its payload size: when SQLite's
/// column read parses the header to its end (the schema load reads the fifth column, `sql`, of
/// every `sqlite_master` row) the offsets must end at the payload size, or the file is damaged
/// (SQLite 3.26.0 `OP_Column`; not probed). Before this item the reader decoded the record without
/// that test and opened the file.
#[test]
fn a_schema_record_whose_columns_end_before_its_payload_is_corrupt() {
    let mut data = load("p512.sqlite3");
    let be2 = |d: &[u8], at: usize| usize::from(u16::from_be_bytes([d[at], d[at + 1]]));
    // sqlite_master: page 1, an interior page here; its first leaf is the left child of cell 0.
    assert_eq!(data[100], 0x05, "sqlite_master has more than one page");
    let first = be2(&data, 112);
    let leaf = (be_uint(&data[first..first + 4]) as usize - 1) * 512;
    assert_eq!(data[leaf], 0x0d);
    let cell = leaf + be2(&data, leaf + 8);
    let (_, n1) = varint_padded(&data[cell..]);
    let (_, n2) = varint_padded(&data[cell + n1..]);
    let header = cell + n1 + n2;
    let (hsize, mut at) = varint_padded(&data[header..]);
    for _ in 0..4 {
        at += varint_padded(&data[header + at..]).1;
    }
    let (sql_type, n) = varint_padded(&data[header + at..]);
    assert!(at as u64 + n as u64 == hsize && sql_type >= 15 && sql_type % 2 == 1);
    // The last byte of the varint: two less is one byte less of text.
    let last = header + at + n - 1;
    assert!(data[last] & 0x7f >= 2);
    data[last] -= 2;
    let error = TaxonomySqlite::open(&data)
        .err()
        .expect("columns end before the payload")
        .to_string();
    assert!(error.starts_with(CORRUPT), "{error}");
}

/// The seek compares an index record with the taxid as SQLite's comparison of a key whose first
/// field is an integer does: the header size from the low 6 bits of the first byte, the serial
/// type from the second byte (SQLite 3.26.0 `vdbeRecordCompareInt`); a record of another first
/// type, and the end test of the scan, go through the general comparison, where only a header size
/// past the record is corrupt (`sqlite3VdbeRecordCompareWithSkip`).
#[test]
fn index_records_compare_as_sqlites_record_comparisons_read_them() {
    // (parent 5, taxid 9, rowid 9) with the header-size byte 4 written as 0x44.
    let page = [0x44, 0x01, 0x01, 0x01, 0x05, 0x09, 0x09];
    let key = Key::on_page(&page, 0, 7);
    assert_eq!(key.seek_order(5), Some(Ordering::Equal));
    assert_eq!(key.seek_order(6), Some(Ordering::Less));
    assert_eq!(
        key.record_order(5),
        None,
        "a header size of 68 in a record of 7 bytes"
    );
    // A first column of type 7 goes to the general comparison, which reads the varint 3.
    let page = [0x03, 0x07, 0x01, 0x40, 0x14, 0, 0, 0, 0, 0, 0, 0x09];
    let key = Key::on_page(&page, 0, 12);
    assert_eq!(key.seek_order(5), Some(Ordering::Equal));
    assert_eq!(key.seek_order(6), Some(Ordering::Less));
    // Its type byte 10 or more is above every integer, without a test of the header's end.
    let page = [0x01, 0x0a];
    let key = Key::on_page(&page, 0, 2);
    assert_eq!(key.record_order(i64::MAX), Some(Ordering::Greater));
}

// --- reads as SQLite 3.26.0 makes them on damaged index entries and record headers (line RL4, item
// tax-sqlite-loop-payload-over-file, review 1) ---
//
// `view.sqlite3` is the file of the review's probes: the taxfilter file with a view whose definition
// overflows (the file `chain_loop.sqlite3` and `chain_cut.sqlite3` were made from). Each test changes
// the bytes of it that its probe changed; NCBI BLAST+ 2.17.0 ran `blastn -db tfe_n -taxids <taxid>`
// or `blastdbcmd -db tfe_n -taxids <taxid>` on the changed file (2026-12-22).

/// `view.sqlite3` with byte `at` changed from `old` to `new`.
fn view_with(at: usize, old: u8, new: u8) -> Vec<u8> {
    view_with_all(&[(at, old, new)])
}

/// `view.sqlite3` with each byte `at` of `changes` changed from `old` to `new`.
fn view_with_all(changes: &[(usize, u8, u8)]) -> Vec<u8> {
    let mut data = load("view.sqlite3");
    for &(at, old, new) in changes {
        assert_eq!(data[at], old, "byte {at} of view.sqlite3");
        data[at] = new;
    }
    data
}

fn sorted_descendants(data: &[u8], taxid: i32) -> Result<Vec<i32>, ReadError> {
    let mut ids = TaxonomySqlite::open(data)?.descendants(taxid)?;
    ids.sort_unstable();
    Ok(ids)
}

/// The seek of an equality is SQLite's equality mode: with no first column equal to the taxid
/// met in the seek there are no rows, and the entry the seek ends at gets no end test. Here the
/// index cell where the seek of a taxid without children ends has a payload size of 0 (probe eq0,
/// `-taxids 9606`: NCBI writes the hits of the intact file, exit status 0). Before this the reader
/// tested the cell's size and failed the query with "[11] database disk image is malformed".
#[test]
fn a_seek_that_meets_no_equal_entry_has_no_rows() {
    let intact = sorted_descendants(&load("view.sqlite3"), 9606).unwrap();
    assert_eq!(
        sorted_descendants(&view_with(6076, 10, 0), 9606).unwrap(),
        intact
    );
}

/// The first entry of the scan, the one the seek ends at, gets no end test once a comparison of
/// the seek found a first column equal to the taxid (SQLite's equality mode). Here, on index leaf
/// page 12, cell 5 `(9611, 9612)` gets the parent 9606 (byte 6071), so the seek of 9606 compares
/// it as equal and ends at cell 4 `(9608, 9611)`, whose rowid becomes 7227 (bytes 6085 and 6086):
/// a parent above 9606, which an end test would end the scan at (probe eqfirst,
/// `blastdbcmd -taxids 9606`: NCBI lists the sequence of taxid 7227 with those of 9606, exit
/// status 0). With only the rowid changed no comparison finds 9606 and there are no rows (probe
/// rowonly: NCBI lists the sequences of 9606 alone).
#[test]
fn the_entry_the_seek_ends_at_gets_no_end_test() {
    let intact = sorted_descendants(&load("view.sqlite3"), 9606).unwrap();
    let rowid = [(6085, 0x25, 0x1c), (6086, 0x8b, 0x3b)];
    assert_eq!(
        sorted_descendants(&view_with_all(&rowid), 9606).unwrap(),
        intact
    );
    let equal_first = view_with_all(&[(6071, 0x8b, 0x86), rowid[0], rowid[1]]);
    let ids = sorted_descendants(&equal_first, 9606).unwrap();
    assert!(ids.contains(&7227), "{ids:?}");
    assert!(!intact.contains(&7227), "{intact:?}");
}

/// The end test of the scan (`IdxGT`) compares a record whose header size lies past the record as
/// 0, which ends the scan. Here the entry after the last child of 9605 has the header size 68
/// (probe gt0, `-taxids 9605`: NCBI writes the hits of the intact file, exit status 0). Before this
/// the reader went on to the entry's rowid and failed the query with
/// "[11] database disk image is malformed".
#[test]
fn a_corrupt_record_in_the_end_test_ends_the_scan() {
    let intact = sorted_descendants(&load("view.sqlite3"), 9605).unwrap();
    assert!(!intact.is_empty());
    assert_eq!(
        sorted_descendants(&view_with(6077, 4, 68), 9605).unwrap(),
        intact
    );
}

/// A record header on its page whose size is 1, the length of the size's own varint: the first
/// column read parses one serial type past the header's end, which is corrupt (SQLite 3.26.0
/// `OP_Column`). Here it is the view's row of `sqlite_master` (probe h1, `-taxids 7742`: NCBI warns
/// that the taxonomy files are missing, as for every error of the schema load). Before this the
/// reader read the row's columns as NULL and opened the file.
#[test]
fn a_header_size_within_its_own_varint_is_corrupt() {
    let error = TaxonomySqlite::open(&view_with(221, 8, 1))
        .err()
        .expect("a header of 1 byte")
        .to_string();
    assert!(error.starts_with(CORRUPT), "{error}");
    // The same in a record of its own; a header size of 0 reads every column as NULL, without a
    // parse; 2 is a header of one serial type.
    assert!(Header::start(&[0x01, 0x01, 0x05], 3, 3).is_err());
    assert!(!Header::start(&[0x00, 0x01, 0x05], 3, 3).unwrap().needs(0));
    assert!(Header::start(&[0x02, 0x01, 0x05], 3, 3).unwrap().needs(0));
}

/// A NaN in the first column of an index key is neither below nor above an integer, so SQLite's
/// comparison finds it equal (SQLite 3.26.0 `sqlite3IntFloatCompare`, its `long double` form).
/// Before this the reader took it as below every integer.
#[test]
fn a_nan_first_column_compares_equal() {
    assert_eq!(First::Real(f64::NAN).cmp_int(5), Ordering::Equal);
    assert_eq!(First::Real(f64::NAN).cmp_int(i64::MIN), Ordering::Equal);
    // (parent NaN, taxid 9, rowid 9): header 4, types 7 1 1.
    let mut page = vec![0x04, 0x07, 0x01, 0x01];
    page.extend_from_slice(&f64::NAN.to_bits().to_be_bytes());
    page.extend_from_slice(&[0x09, 0x09]);
    let key = Key::on_page(&page, 0, page.len() as u64);
    assert_eq!(key.record_order(9606), Some(Ordering::Equal));
    assert_eq!(key.seek_order(9606), Some(Ordering::Equal));
}

/// An index key whose payload size is 0x7fffff00 (a 5-byte size on the entry just after the last
/// child of 9605, which the seeks compare): SQLite reads such a key into memory, and an allocation
/// that large fails, "[7] out of memory" (probe nomem, `-taxids 9606` and `-taxids 9605`: NCBI posts
/// the finalize error with that text, then "Invalid taxidlist file", exit status 1). Before this
/// the reader went on to read the key through its overflow chain.
#[test]
fn an_index_key_too_long_for_sqlites_allocations_is_out_of_memory() {
    let mut data = load("view.sqlite3");
    assert_eq!(&data[6076..6081], &[0x0a, 0x04, 0x02, 0x02, 0x02]);
    data[6076..6081].copy_from_slice(&[0x87, 0xff, 0xff, 0xfe, 0x00]);
    // A seek of the run for 9606 compares the key; in the run for 9605 no seek does, and the scan
    // of 9605's children reaches it in its end test.
    for (taxid, place) in [(9606, "in the seek"), (9605, "in the end test")] {
        let error = sorted_descendants(&data, taxid).expect_err("a key of 0x7fffff00 bytes");
        assert!(error.to_string().ends_with(place), "{taxid}: {error}");
        let failure = QueryReadFailure::of(&error).expect("SQLite's error");
        let post = String::from_utf8(
            failure
                .finalize_post("blastn")
                .expect("a step is finalized"),
        )
        .unwrap();
        assert!(
            post.contains("Error from sqlite3: [7] out of memory"),
            "{post}"
        );
    }
}

// Byte 315 of `view.sqlite3` is the root page of the index (9), byte 270 the serial type of that
// column (1, an 8-bit integer), byte 416 the root page of the table `TaxidInfo` (2).

/// An index whose root page is 0 is taken by SQLite's planner for the table's rowid: the query
/// seeks the taxid among the rowids of `TaxidInfo`. A taxid that is not a row there has no
/// descendants (probe root0abs, `-taxids 123456`: NCBI's "Taxonomy ID(s) not found", as on the
/// intact file); one that is a row finds itself as its own child for ever, and NCBI never finishes
/// (probe root0, `blastdbcmd -taxids 7742`), where LOSAT fails the query as a damaged file. Before
/// this every query of the file failed.
#[test]
fn an_index_root_page_of_0_seeks_the_taxid_among_the_tables_rowids() {
    let data = view_with(315, 9, 0);
    assert_eq!(
        sorted_descendants(&data, 123456).unwrap(),
        Vec::<i32>::new()
    );
    for taxid in [7742, 9606, 1] {
        let error = sorted_descendants(&data, taxid).expect_err("a row of TaxidInfo");
        assert!(error.to_string().starts_with(CORRUPT), "{taxid}: {error}");
        assert!(QueryReadFailure::of(&error).is_some(), "{taxid}");
    }
    // The table's root page below 1 is corrupt when the cursor opens, for every taxid (probes
    // troot0 and trootm1: NCBI posts "[11] database disk image is malformed").
    for root in [0, 0xff] {
        let mut data = data.clone();
        assert_eq!(data[416], 2);
        data[416] = root;
        for taxid in [123456, 7742] {
            let error = sorted_descendants(&data, taxid).expect_err("the table's root page");
            assert!(
                error.to_string().starts_with(CORRUPT),
                "{root} {taxid}: {error}"
            );
        }
    }
}

/// SQLite's seek of a rowid in a table b-tree finds every row of `TaxidInfo` (whose root page is
/// an interior page) and no rowid next to them that is not a row.
#[test]
fn the_rowid_seek_finds_every_row_of_the_table() {
    let data = load("view.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    let Plan::Index { table: root, .. } = db.plan else {
        panic!("the index plan: {:?}", db.plan);
    };
    let mut rows = Vec::new();
    let mut budget = db.page_count + 64;
    db.walk_table(root as u32, 0, &mut budget, &mut |_, pl: Payload| {
        rows.push(pl.start);
        Ok(())
    })
    .unwrap();
    // every taxid of the file is a descendant of 1
    let mut taxids: Vec<i64> = db
        .descendants(1)
        .unwrap()
        .into_iter()
        .map(i64::from)
        .collect();
    taxids.push(1);
    taxids.sort_unstable();
    assert_eq!(taxids.len(), rows.len());
    let mut found = Vec::new();
    for &x in &taxids {
        found.push(db.seek_rowid(root, x).unwrap().expect("a row").start);
        for y in [x - 1, x + 1] {
            let row = db.seek_rowid(root, y).unwrap();
            assert_eq!(row.is_some(), taxids.binary_search(&y).is_ok(), "{y}");
        }
    }
    // the walk is in rowid order
    assert_eq!(found, rows);
    assert!(db.seek_rowid(root, i64::MAX).unwrap().is_none());
    assert!(db.seek_rowid(root, i64::MIN).unwrap().is_none());
}

/// A row of `sqlite_master` whose root page is NULL is a corrupt schema, which fails the schema
/// load. Here the index's root page column is made NULL (serial type 0) and its byte taken out of
/// the record (probe nullroot3, `-taxids 7742`: NCBI warns that the taxonomy files are missing, as
/// for every error of the schema load); the same record with the integer 0 (serial type 8) is an
/// index root page of 0 (probe zeroroot3, `-taxids 123456`: "Taxonomy ID(s) not found"). Before
/// this the reader opened the file with a NULL root page.
#[test]
fn a_null_root_page_fails_the_schema_load() {
    let root_without_body = |t: u8| {
        let mut data = load("view.sqlite3");
        assert_eq!((data[264], data[270], data[315]), (0x76, 0x01, 9));
        data[264] = 0x75;
        data[270] = t;
        data.copy_within(316..384, 315);
        data[383] = 0;
        data
    };
    let error = TaxonomySqlite::open(&root_without_body(0x00))
        .err()
        .expect("a NULL root page")
        .to_string();
    assert!(error.starts_with(CORRUPT), "{error}");
    assert_eq!(
        sorted_descendants(&root_without_body(0x08), 123456).unwrap(),
        Vec::<i32>::new()
    );
}

// --- the root page of a `sqlite_master` row as SQLite 3.26.0's schema load takes it (line RL4, item
// tax-sqlite-rootpage-text, 2026-12-23) ---

fn int32_of(text: &str) -> Option<i32> {
    let mut t = Int32Text::Start;
    for &c in text.as_bytes() {
        t.char(c);
    }
    t.value()
}

/// The integer a text starts with, as SQLite's `sqlite3GetInt32` reads it, and `None` where it
/// finds none or one outside the range of an `int` (`sqlite3Atoi`, the root page of a statement's
/// object, takes 0 there; a row with an empty `sql` fails the schema load: "invalid rootpage").
#[test]
fn int32_text_reads_the_integer_a_text_starts_with() {
    for (text, v) in [
        ("3", Some(3)),
        ("5abc", Some(5)),
        ("5.9", Some(5)),
        ("1e3", Some(1)),
        ("", None),
        (" 5", None),
        ("-3", Some(-3)),
        ("+0003", Some(3)),
        ("+-3", None),
        ("--3", None),
        ("-", None),
        ("+", None),
        ("0", Some(0)),
        ("-0", Some(0)),
        ("0x10", Some(16)),
        ("0X1f", Some(31)),
        ("0x00000000ff", Some(255)),
        ("0x7fffffff", Some(i32::MAX)),
        ("0x80000000", None),
        ("0x123456789", None),
        ("0x", Some(0)),
        ("0xg", Some(0)),
        ("-0x10", Some(0)),
        ("00x10", Some(0)),
        ("2147483647", Some(i32::MAX)),
        ("2147483648", None),
        ("-2147483648", Some(i32::MIN)),
        ("-2147483649", None),
        ("00000000002147483647", Some(i32::MAX)),
        ("12345678901", None),
        ("1234567890a", Some(1234567890)),
        ("3\u{0}4", Some(3)),
        ("\u{80}3", None),
        ("Inf", None),
        ("-Inf", None),
    ] {
        assert_eq!(int32_of(text), v, "{text:?}");
        assert_eq!(RootText(v).atoi(), v.unwrap_or(0), "{text:?}");
    }
    // The text of an integer column, its decimal digits, gives the integer itself in the range of
    // an `int` and none outside it, which `RootColumn::page` takes directly.
    for v in [
        0i64,
        1,
        -1,
        2147483647,
        2147483648,
        -2147483648,
        -2147483649,
        3000000000000000,
        i64::MAX,
        i64::MIN,
    ] {
        assert_eq!(int32_of(&v.to_string()), i32::try_from(v).ok(), "{v}");
    }
}

/// The integer that the text SQLite 3.26.0 writes for a real ("%!.15g", computed in x87 `long
/// double`) starts with. The expected values are those of the item's C program in gcc's 80-bit
/// `long double` (proof/rootreal.c of the item's folder), with which `real_text` gave the same
/// integer on 3,878,870 doubles (boundary values and 1e6 random ones). Some differ from an exact
/// rounding to 15 digits: 3.999999999999995e127 gives 3 there (4 when rounded exactly; NCBI
/// BLAST+ 2.17.0 reads the root page 3 from it, probe rx87), 8.999999999999995e-97 gives 9. Some
/// differ from the same steps in double arithmetic: 1.9999999999999949 gives 1 there, as rounded
/// exactly (2 in double, where the sum with the rounding term rounds up to 2).
#[test]
fn real_text_gives_the_integer_of_sqlites_text_of_a_real() {
    for (r, v) in [
        (3.999999999999995e127, 3),
        (8.999999999999995e-97, 9),
        (1.9999999999999949, 1),
        (3e-7, 3),
        (3e15, 3),
        (1e15, 1),
        (1e14, 0),
        (3.9, 3),
        (-3.9, -3),
        (0.0, 0),
        (-0.0, 0),
        (f64::MAX, 1),
        (5e-324, 4),
        (2147483647.0, i32::MAX),
        (2147483648.0, 0),
        (-2147483648.0, i32::MIN),
        (-2147483649.0, 0),
        (99999.99999999999, 100000),
        (0.9999999999999999, 1),
        (1e-5, 1),
        (9.999999999999995e-5, 0),
        (-7.5e-300, -7),
        (f64::INFINITY, 0),
        (f64::NEG_INFINITY, 0),
    ] {
        let mut t = Int32Text::Start;
        real_text(r, &mut |c| t.char(c));
        assert_eq!(t.value().unwrap_or(0), v, "{r:e}");
    }
}

/// The whole text SQLite 3.26.0 writes for a real ("%!.15g"), which is also the `name` of a
/// `sqlite_master` row stored as a real ([`NameColumn`]). The expected texts are those of line RL4
/// item tax-sqlite-index-other-definitions' C port of SQLite's conversion in gcc's 80-bit `long
/// double` (proof_real/realtext.c of the item's folder), with which `real_text` gave the same text
/// on 4,178,897 doubles (the boundary values and random ones of `real_text`'s check above, and
/// 300,000 more of random exponents).
#[test]
fn real_text_writes_sqlites_text_of_a_real() {
    for (r, text) in [
        (3.999999999999995e127, "3.99999999999999e+127"),
        (1e15, "1.0e+15"),
        (999999999999999.0, "999999999999999.0"),
        (1e14, "100000000000000.0"),
        (1e-5, "1.0e-05"),
        (1e-4, "0.0001"),
        (0.0001234, "0.0001234"),
        (123.456, "123.456"),
        (2147483648.0, "2147483648.0"),
        (5e-324, "4.94065645841247e-324"),
        (f64::MAX, "1.79769313486232e+308"),
        (0.30000000000000004, "0.3"),
        (1.0 / 3.0, "0.333333333333333"),
        (-7.5e-300, "-7.5e-300"),
        (100.0, "100.0"),
        (1e100, "1.0e+100"),
        (1.5, "1.5"),
        (-2.25, "-2.25"),
        (0.0, "0.0"),
        (-0.0, "0.0"),
        (f64::INFINITY, "Inf"),
        (f64::NEG_INFINITY, "-Inf"),
    ] {
        let mut t = Vec::new();
        real_text(r, &mut |c| t.push(c));
        assert_eq!(String::from_utf8(t).unwrap(), text, "{r:e}");
    }
}

/// The `name` column as the schema load gets it: a NULL (also a real that is not a number) is
/// `None`; an integer gives its decimal digits, a real SQLite's text of it, a text its characters
/// up to a NUL, with ASCII in lower case.
#[test]
fn the_name_column_is_read_as_sqlite_reads_each_kind_of_value() {
    let name = |t: u32, b: &[u8]| {
        let mut name = NameColumn::new(Enc::Utf8);
        name.push(b);
        name.finish(t)
    };
    for t in [0, 10, 11] {
        assert_eq!(name(t, &[]), None, "{t}");
    }
    assert_eq!(name(7, &f64::NAN.to_be_bytes()), None);
    assert_eq!(name(7, &1.5f64.to_be_bytes()), Some(b"1.5".to_vec()));
    assert_eq!(name(7, &1e15f64.to_be_bytes()), Some(b"1.0e+15".to_vec()));
    assert_eq!(name(7, &f64::INFINITY.to_be_bytes()), Some(b"inf".to_vec()));
    assert_eq!(name(1, &[0xf9]), Some(b"-7".to_vec()));
    assert_eq!(name(8, &[]), Some(b"0".to_vec()));
    assert_eq!(name(9, &[]), Some(b"1".to_vec()));
    assert_eq!(name(35, b"TaxidInfo\0x"), Some(b"taxidinfo".to_vec()));
    assert_eq!(name(13, b""), Some(Vec::new()));
}

/// The root page column as the schema load gets it, its bytes handed over in pieces as a column
/// read hands them: a NULL (also a real that is not a number) is `None`; a text or a blob is read
/// in the database's encoding, UTF-16 turned into UTF-8 with an odd last byte dropped, where a
/// character outside ASCII ends the number.
#[test]
fn the_root_column_is_read_as_sqlite_reads_each_kind_of_value() {
    let page = |enc: Enc, t: u32, pieces: &[&[u8]]| {
        let mut root = RootColumn::new(enc);
        for piece in pieces {
            root.push(piece);
        }
        root.page(t).map(RootText::atoi)
    };
    let utf8 = Enc::Utf8;
    // The text " 3" gives no integer: 0 for a statement's object, a failed load for a row with an
    // empty `sql`.
    let mut root = RootColumn::new(utf8);
    root.push(b" 3");
    assert_eq!(root.page(17), Some(RootText(None)));
    for t in [0, 10, 11] {
        assert_eq!(page(utf8, t, &[]), None, "{t}");
    }
    assert_eq!(page(utf8, 1, &[&[0x09]]), Some(9));
    assert_eq!(page(utf8, 1, &[&[0xff]]), Some(-1));
    assert_eq!(page(utf8, 8, &[]), Some(0));
    assert_eq!(page(utf8, 9, &[]), Some(1));
    assert_eq!(page(utf8, 5, &[&[0x00, 0x80, 0, 0, 0, 0]]), Some(0));
    assert_eq!(
        page(utf8, 5, &[&[0xff, 0xff, 0x80, 0, 0, 0]]),
        Some(i32::MIN)
    );
    let real = 3.9f64.to_be_bytes();
    assert_eq!(page(utf8, 7, &[&real[..3], &real[3..]]), Some(3));
    assert_eq!(page(utf8, 7, &[&f64::NAN.to_be_bytes()]), None);
    assert_eq!(page(utf8, 7, &[&[0x7f, 0xf0, 0, 0, 0, 0, 0, 1]]), None);
    assert_eq!(page(utf8, 15, &[b"9"]), Some(9));
    assert_eq!(page(utf8, 14, &[b"9"]), Some(9));
    assert_eq!(page(utf8, 23, &[b"1", b"2ab", b"c"]), Some(12));
    assert_eq!(page(utf8, 17, &[b" 3"]), Some(0));
    assert_eq!(page(Enc::Utf16Le, 21, &[b"3", b"\x007\x00"]), Some(37));
    assert_eq!(page(Enc::Utf16Be, 21, &[b"\x003\x00", b"7"]), Some(37));
    assert_eq!(page(Enc::Utf16Le, 19, &[b"3\x005"]), Some(3));
    assert_eq!(page(Enc::Utf16Le, 21, &[b"4\x003\x01"]), Some(4));
    assert_eq!(page(Enc::Utf16Le, 21, &[b"4\x00\xb3\x00"]), Some(4));
    assert_eq!(page(Enc::Utf16Le, 25, &[b"4\x00\x00\x002\x00"]), Some(4));
}

// Byte 390 of `view.sqlite3` is the serial type of the root page of the table `TaxidInfo` (1, an
// 8-bit integer) and byte 416 its value (2); bytes 270 and 315 are those of the index (9).

/// A root page stored as a text or a blob is the integer its text starts with: the text or the
/// blob "9" reads the file as the integer 9 does (probes t3 and b3, the text and the blob "3" in
/// the probe's file: NCBI's output is the intact file's). A text that starts with no integer is
/// 0: the index is then taken for the table's rowid, and the table's root page, also a text, is
/// read the same way (probes sp3_t2abc and sp3_t9, an index root page " 3" with a table root page
/// "2abc" or "9", `blastdbcmd -taxids 123456`: "Taxonomy ID(s) not found", or the corrupt file
/// error of a root page past the file). Before this every such root page was refused in LOSAT's
/// own words.
#[test]
fn a_root_page_stored_as_a_text_or_a_blob_is_the_integer_its_text_starts_with() {
    let intact = sorted_descendants(&load("view.sqlite3"), 7742).unwrap();
    assert!(!intact.is_empty());
    for t in [0x0f, 0x0e] {
        let data = view_with_all(&[(270, 0x01, t), (315, 9, b'9')]);
        assert_eq!(sorted_descendants(&data, 7742).unwrap(), intact, "{t}");
    }
    let space = [(270, 0x01, 0x0f), (315, 9, b' ')];
    let data = view_with_all(&space);
    assert_eq!(
        sorted_descendants(&data, 123456).unwrap(),
        Vec::<i32>::new()
    );
    let error = sorted_descendants(&data, 7742).expect_err("a row of TaxidInfo");
    assert!(error.to_string().starts_with(CORRUPT), "{error}");
    let table_text = |c: u8| view_with_all(&[space[0], space[1], (390, 0x01, 0x0f), (416, 2, c)]);
    assert_eq!(
        sorted_descendants(&table_text(b'2'), 123456).unwrap(),
        Vec::<i32>::new()
    );
    let error = sorted_descendants(&table_text(b'x'), 123456).expect_err("a table root page of 0");
    assert!(error.to_string().starts_with(CORRUPT), "{error}");
}

// --- a root page of 1 in `sqlite_master` (line RL4, item tax-sqlite-table-root-one, 2026-12-23) ---

/// What the schema load does on page 1 with an `sql` column of serial type `t` whose bytes are
/// `pieces` ([`SqlColumn`], [`CreateWords::page_1`]): an empty text changes nothing, and another
/// text that is not a `create ` statement fails the load on every page ([`Schema::load_row`]).
fn on_page_1_column(enc: Enc, t: u32, pieces: &mut dyn Iterator<Item = &[u8]>) -> Step {
    let mut sql = SqlColumn::new(enc);
    pieces.for_each(|piece| sql.push(piece));
    match sql.finish(t) {
        Sql::Create(words) => words.page_1(),
        Sql::Empty => Step::Keeps,
        Sql::Other => Step::Fails,
    }
}

/// The same for the bytes `b` of a text column, fed in pieces of each size.
fn on_page_1_bytes(enc: Enc, b: &[u8]) -> Step {
    let all: Vec<Step> = [1, 2, 3, 7, b.len().max(1)]
        .iter()
        .map(|&n| on_page_1_column(enc, 13, &mut b.chunks(n)))
        .collect();
    assert!(all.iter().all(|&x| x == all[0]), "{b:?}");
    all[0]
}

/// The same for UTF-16 code units, in both byte orders.
fn on_page_1_units(units: &[u16]) -> Step {
    let le: Vec<u8> = units.iter().flat_map(|u| u.to_le_bytes()).collect();
    let be: Vec<u8> = units.iter().flat_map(|u| u.to_be_bytes()).collect();
    let step = on_page_1_bytes(Enc::Utf16Le, &le);
    assert_eq!(on_page_1_bytes(Enc::Utf16Be, &be), step, "{units:?}");
    step
}

/// The same for a text, in UTF-8 and in UTF-16.
fn on_page_1(text: &str) -> Step {
    let step = on_page_1_bytes(Enc::Utf8, text.as_bytes());
    let units: Vec<u16> = text.encode_utf16().collect();
    assert_eq!(on_page_1_units(&units), step, "{text:?}");
    step
}

/// SQLite's schema load, with root page 1, takes a table, a view or a virtual table for
/// `sqlite_master`, which already exists, and fails; `IF NOT EXISTS` makes nothing, and an index or
/// a trigger takes page 1 as its page. Rows of NCBI BLAST+ 2.17.0's probes on the taxfilter file
/// with an extra `sqlite_master` row whose root page is 1 (`blastdbcmd -taxids 7742`): xtab1, xtemp1,
/// xtabif1, xview1 and xvt1 give the warning that the taxonomy files are missing, xtabine1,
/// xviewine1, xvtine1, xidx1 and xtrg1 the output of the intact file.
#[test]
fn a_table_view_or_virtual_table_on_page_1_fails_the_schema_load() {
    let table = "CREATE TABLE TaxidInfo (\n    taxid           INTEGER PRIMARY KEY,\n    parent          INTEGER\n)";
    let index = "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)";
    for text in [
        table,
        "CREATE TABLE junk(x)",
        "create /* c */ temporary\n-- d\nTABLE junk(x)",
        "CREATE TABLE IF junk(x)",
        "CREATE VIEW v AS SELECT 1",
        "CREATE VIRTUAL TABLE vt USING fts4(x)",
        "CrEaTe TeMp ViEw v AS SELECT 1",
        "CREATE TABLE main.junk(x)",
        // syntax errors in the first words, an incomplete statement or comment, a name
        "CREATE ",
        "CREATE TABLE",
        "CREATE TABLE IF NOT",
        "CREATE TABLE IF NOT /* EXISTS",
        "CREATE TABLE IF NOT EXISTS2 junk(x)",
        "CREATE TABLE IF NOT EXISTS$ junk(x)",
        "CREATE TABLE IF NOT \u{e9}EXISTS junk(x)",
        "CREATE TEMP INDEX i ON t(x)",
        "CREATE UNIQUE TABLE t(x)",
        "CREATE VIRTUAL VIEW v AS SELECT 1",
        "CREATE \"INDEX\" i ON t(x)",
        "CREATE -x",
        "CREATE /x",
        "CREATE /*",
        "CREATE /**/\u{b}INDEX i ON t(x)",
        "CREATE TABLE\0 IF NOT EXISTS t(x)",
        "CREATE /* \u{4e00}*/ */ TABLE IF NOT EXISTS junk(x)",
        // a NUL ends the text before the name: a syntax error in the words read, which fails the
        // load on every page (SQLite 3.26.0)
        "CREATE INDEX\0garbage",
        // another non-empty text, not a `create ` statement, fails the load on every page (SQLite
        // 3.26.0's src/prepare.c:110-111; line RL4 probes extra_notcreate, an added row of the
        // text `hello`, and idx_tab: NCBI warns that the taxonomy files are missing)
        "CREATE\tTABLE t(x)",
        "CREATE",
        "hello",
    ] {
        assert_eq!(on_page_1(text), Step::Fails, "{text:?}");
    }
    for text in [
        "CREATE TABLE IF NOT EXISTS junk(x)",
        "CREATE VIEW IF NOT EXISTS v AS SELECT 1",
        "CREATE VIRTUAL TABLE IF NOT EXISTS vt USING fts4(x)",
        "create  temp\ttable /**/if/***/not -- c\nexists t(x)",
    ] {
        assert_eq!(on_page_1(text), Step::MakesNothing, "{text:?}");
    }
    for text in [
        index,
        "CREATE INDEX junkidx ON TaxidInfo(taxid)",
        "CREATE TRIGGER trg AFTER INSERT ON TaxidInfo BEGIN SELECT 1; END",
        "cReAtE tEmPoRaRy TrIgGeR t AFTER INSERT ON TaxidInfo BEGIN SELECT 1; END",
        "CREATE UNIQUE INDEX i ON t(x)",
        "CREATE \u{b}INDEX i ON t(x)",
        // an empty text, or one that a NUL starts, makes nothing
        "",
        "\0CREATE TABLE t(x)",
    ] {
        assert_eq!(on_page_1(text), Step::Keeps, "{text:?}");
    }
    // A UTF-16 surrogate takes the next code unit with it: here the `*` that would end the comment
    // early (probe u16swal: the output of the intact file) and a NUL that would end the text.
    let units = |parts: &[&[u16]]| parts.concat();
    let head: Vec<u16> = "CREATE /* ".encode_utf16().collect();
    let tail: Vec<u16> = "*/ */ TABLE IF NOT EXISTS junk(x)".encode_utf16().collect();
    let at = |parts: &[&[u16]]| on_page_1_units(&units(parts));
    assert_eq!(at(&[&head, &[0xd800], &tail]), Step::MakesNothing);
    assert_eq!(at(&[&head, &[0x4e00], &tail]), Step::Fails);
    let tail: Vec<u16> = "*/ TABLE IF NOT EXISTS junk(x)".encode_utf16().collect();
    assert_eq!(at(&[&head, &[0xdc00, 0], &tail]), Step::MakesNothing);
    assert_eq!(at(&[&head, &[0], &tail]), Step::Fails);
    // a surrogate at the end makes the word before it a name; an odd last byte is dropped: a
    // text of one space byte is empty, which makes nothing, where the text of one space fails
    let index: Vec<u16> = "CREATE INDEX".encode_utf16().collect();
    assert_eq!(at(&[&index, &[0xd800]]), Step::Fails);
    assert_eq!(on_page_1_bytes(Enc::Utf16Le, b" "), Step::Keeps);
    assert_eq!(on_page_1_units(&[0x20]), Step::Fails);
    // a column that is not a text or a blob is never a statement: its text, a number, fails the
    // load where the statement of an index would keep page 1
    let text = b"CREATE INDEX i ON t(x)".as_slice();
    assert_eq!(
        on_page_1_column(Enc::Utf8, 1, &mut std::iter::once(text)),
        Step::Fails
    );
    assert_eq!(
        on_page_1_column(Enc::Utf8, 12, &mut std::iter::once(text)),
        Step::Keeps
    );
}

/// The row of the table `TaxidInfo` with root page 1, stored as an integer, a text or a blob (probes
/// itab1, ttext1, tblob1, treal1, ttext1abc and tine1, whose statement says IF NOT EXISTS: NCBI
/// warns that the taxonomy files are missing), and the view of `view.sqlite3` with root page 1
/// (probe xview1), fail the schema load. Before this the reader opened these files.
#[test]
fn a_root_page_of_1_on_a_table_fails_the_schema_load() {
    let open_error = |data: Vec<u8>| {
        TaxonomySqlite::open(&data)
            .err()
            .expect("a table on page 1")
            .to_string()
    };
    for changes in [
        vec![(416, 2, 1)],
        vec![(390, 0x01, 0x0f), (416, 2, b'1')],
        vec![(390, 0x01, 0x0e), (416, 2, b'1')],
        // the view `pad`: root page 0 (serial type 8) made 1 (serial type 9)
        vec![(225, 8, 9)],
    ] {
        let error = open_error(view_with_all(&changes));
        assert!(error.starts_with(CORRUPT), "{changes:?}: {error}");
    }
    // The statement of the table says IF NOT EXISTS, written in the same number of bytes: it makes
    // nothing on page 1, and the index on the table then fails the load (probe tine1).
    let table = b"CREATE TABLE TaxidInfo (\n    taxid           INTEGER PRIMARY KEY,\n    parent          INTEGER\n)";
    let may_exist = b"CREATE TABLE IF NOT EXISTS TaxidInfo (\n    taxid INTEGER PRIMARY KEY,\n    parent      INTEGER\n)";
    let mut data = view_with_all(&[(416, 2, 1)]);
    let at = data
        .windows(table.len())
        .position(|w| w == table)
        .expect("the statement of the table");
    data[at..at + table.len()].copy_from_slice(may_exist);
    let error = open_error(data.clone());
    assert!(error.starts_with(CORRUPT), "{error}");
    // the same statement on the table's own page opens
    data[416] = 2;
    assert!(TaxonomySqlite::open(&data).is_ok());
    // the view's root page as 0 still opens
    assert!(TaxonomySqlite::open(&load("view.sqlite3")).is_ok());
}

/// Page 1 fails the open only where it changes what SQLite makes. In
/// `tests/seqdb/taxsqlite/root_one_null_sql.sqlite3` (line RL4 review probe rvnull1, 2026-12-24),
/// the row named `TaxidInfo` has root page 1 and a NULL `sql`, which makes nothing on any page, and
/// row 1, named `tmaker`, holds the statement that makes the table `TaxidInfo` on page 2: NCBI
/// BLAST+ 2.17.0 reads it as the intact file. The open succeeds and the index gives the descendants
/// of the intact file.
#[test]
fn a_row_named_taxidinfo_on_page_1_without_a_statement_opens() {
    let intact = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/taxfilter/taxonomy4blast.sqlite3"),
    )
    .unwrap();
    let data = load("root_one_null_sql.sqlite3");
    for taxid in [1, 2759, 7742, 7776, 8006, 9606, 123456] {
        assert_eq!(
            sorted_descendants(&data, taxid).expect("NCBI reads the file"),
            sorted_descendants(&intact, taxid).unwrap(),
            "{taxid}"
        );
    }
}

// --- the words of an index's statement after its name (review 1 of #2346, 2026-12-25) ---

/// The table and the form of an index's statement `text` ([`CreateWords::index_form`]), the same in
/// UTF-8 and in UTF-16 of both byte orders, fed in pieces of each size.
fn index_form_of(text: &str) -> (Option<String>, bool, bool) {
    let (on, ncbi, parent_first, _) = index_colls_of(text);
    (on, ncbi, parent_first)
}

/// [`index_form_of`] with the collations of the `COLLATE`s of the first two columns.
fn index_colls_of(text: &str) -> (Option<String>, bool, bool, [Option<Coll>; 2]) {
    let utf16 = |be: bool| -> Vec<u8> {
        text.encode_utf16()
            .flat_map(|u| if be { u.to_be_bytes() } else { u.to_le_bytes() })
            .collect()
    };
    let mut all = Vec::new();
    for (enc, b) in [
        (Enc::Utf8, text.as_bytes().to_vec()),
        (Enc::Utf16Le, utf16(false)),
        (Enc::Utf16Be, utf16(true)),
    ] {
        for n in [1, 2, 3, 7, b.len().max(1)] {
            let mut sql = SqlColumn::new(enc);
            b.chunks(n).for_each(|piece| sql.push(piece));
            let Sql::Create(words) = sql.finish(13) else {
                panic!("not a statement: {text:?}");
            };
            let (on, ncbi, parent_first, coll) = words.index_form();
            let on = on.map(|on| String::from_utf8_lossy(on).into_owned());
            all.push((on, ncbi, parent_first, coll));
        }
    }
    assert!(all.iter().all(|x| *x == all[0]), "{text:?}: {all:?}");
    all.swap_remove(0)
}

/// NCBI's index is on the columns `parent` and then `taxid` of `TaxidInfo` as SQLite's parser reads
/// it: the tokens after the index's name, names case-blind and without their quotes (a text in `'`
/// names a column too, src/build.c:3323), comments and white space skipped, and the statement ended
/// there by the end of the text, a NUL or a `;`. NCBI's form inside a string, a comment or after a
/// `;` of an index on another table is not that index's (probes rv_strlit_t2, rv_cmt_t2,
/// rv_semi_t2: NCBI reads the table). The query can also seek an index whose first column is
/// `parent` (in either order); a partial index (`WHERE`) it does not use.
#[test]
fn an_index_has_ncbis_form_by_the_tokens_after_its_name() {
    let t = Some("taxidinfo".to_string());
    let t2 = Some("t2".to_string());
    for (text, want) in [
        (
            "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)",
            (t.clone(), true, true),
        ),
        (
            "create unique index \"x\"on[TAXIDINFO]/*(*/( 'Parent' ,\n`taxid` ) ;junk",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX [x]ON TaxidInfo(parent,taxid)\0 junk",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX x -- c\nON TaxidInfo (parent, taxid) -- c",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent,taxid) /* open",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX IF NOT EXISTS x ON TaxidInfo(parent,taxid);",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX zz ON T2(parent,taxid) WHERE parent <> 'ON TaxidInfo(parent,taxid)'",
            (t2.clone(), false, false),
        ),
        (
            "CREATE INDEX zz ON T2(parent,taxid) -- ON TaxidInfo(parent,taxid)",
            (t2.clone(), false, false),
        ),
        (
            "CREATE INDEX zz ON T2(parent,taxid); ON TaxidInfo(parent,taxid)",
            (t2.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent,taxid) WHERE parent > 0",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent)",
            (t.clone(), false, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent DESC, taxid)",
            (t.clone(), false, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, taxid DESC)",
            (t.clone(), false, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, taxid, x)",
            (t.clone(), false, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, abs(taxid))",
            (t.clone(), false, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE nocase, taxid)",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent+0, taxid)",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent), taxid)",
            (t.clone(), true, true),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(taxid, parent)",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(\"parent\"\"\", taxid)",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent2, taxid)",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent,taxid",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent,taxid) x",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent,taxid) -",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent;taxid)",
            (t.clone(), false, false),
        ),
        (
            "CREATE INDEX x ON 'TaxidInfo\"(parent,taxid)",
            (None, false, false),
        ),
        (
            "CREATE INDEX x TaxidInfo(parent,taxid)",
            (None, false, false),
        ),
        (
            "CREATE INDEX x \"ON\" TaxidInfo(parent,taxid)",
            (None, false, false),
        ),
        ("CREATE INDEX x ON", (None, false, false)),
        ("CREATE INDEX x(parent)", (None, false, false)),
        (
            "CREATE INDEX x ON TaxidInfo2(parent,taxid)",
            (Some("taxidinfo2".into()), false, false),
        ),
        (
            "CREATE INDEX x ON Taxid\u{e9}Info(parent,taxid)",
            (Some("taxid\u{e9}info".into()), false, false),
        ),
    ] {
        assert_eq!(index_form_of(text), want, "{text:?}");
    }
}

/// SQLite 3.26.0 takes a column of an index's list in parentheses for the column itself (parse.y:968),
/// and under any `COLLATE`s too, the last one the outermost, whose collation the column takes
/// (src/build.c:3326 and :3350-3367; names dequoted, case-blind); a text in `'` names a column
/// under one `COLLATE` at most, under two it stays a text (src/build.c:1330-1336, :3323). Probes
/// i_coll_binary_root0, i_coll_binq_root0, i_coll_twice_root0, i_coll_foo1, i_paren_root0 (set p3).
#[test]
fn an_index_column_is_a_name_in_parentheses_or_under_its_last_collate() {
    let t = Some("taxidinfo".to_string());
    let (binary, builtin, other) = (Some(Coll::Binary), Some(Coll::BuiltIn), Some(Coll::Other));
    for (text, want) in [
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE BINARY,taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE \"binary\", taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE 'NoCase', taxid COLLATE [rtrim])",
            (t.clone(), true, true, [builtin, builtin]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE nocase /* c */ COLLATE binary, taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE binary COLLATE rtrim, taxid)",
            (t.clone(), true, true, [builtin, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, taxid COLLATE foo)",
            (t.clone(), true, true, [None, other]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, taxid COLLATE \"\")",
            (t.clone(), true, true, [None, other]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo( ( (parent) ) , (taxid))",
            (t.clone(), true, true, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent COLLATE nocase) COLLATE binary, taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent) COLLATE nocase, taxid)",
            (t.clone(), true, true, [builtin, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent) DESC, taxid)",
            (t.clone(), false, true, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE nocase DESC, taxid)",
            (t.clone(), false, true, [builtin, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo('parent' COLLATE binary, taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(('parent') COLLATE binary, taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(\"parent\" COLLATE nocase COLLATE binary, taxid)",
            (t.clone(), true, true, [binary, None]),
        ),
        // a text in `'` under two `COLLATE`s, a sum, a function or a word inside the parentheses
        // after the name: expressions
        (
            "CREATE INDEX x ON TaxidInfo('parent' COLLATE nocase COLLATE binary, taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(('parent' COLLATE nocase) COLLATE binary, taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent COLLATE binary + 0, taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent)+0, taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(abs(parent), taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo((parent DESC), taxid)",
            (t.clone(), false, false, [None, None]),
        ),
        (
            "CREATE INDEX x ON TaxidInfo(parent, (taxid) COLLATE foo, x)",
            (t.clone(), false, true, [None, other]),
        ),
    ] {
        assert_eq!(index_colls_of(text), want, "{text:?}");
    }
}

/// SQLite 3.26.0 skips `likely(`, `unlikely(` and `likelihood(` (with a constant at most 1.0) to
/// their first argument when it reads an index's term (src/expr.c:108-118, src/func.c:1913-1915,
/// src/resolve.c:596-603, :718-736): the column is the name inside them, the index's collation
/// that of a `COLLATE` outside them (src/build.c:3350-3361). Checked with the 3.26.0 amalgamation
/// by `PRAGMA index_xinfo` (work dir of RL4, tax-sqlite-index-defs/p5stack/forms.c, forms.out);
/// probes i_likely_root0 .. i_likely_cout_root0 (set p4).
#[test]
fn an_index_column_is_its_name_inside_the_functions_sqlite_skips() {
    let t = Some("taxidinfo".to_string());
    let (binary, builtin) = (Some(Coll::Binary), Some(Coll::BuiltIn));
    let plain = (t.clone(), true, true, [None, None]);
    let other = (t.clone(), false, false, [None, None]);
    for (term, want) in [
        ("likely(parent),taxid", plain.clone()),
        ("unlikely(parent),taxid", plain.clone()),
        ("likelihood(parent,0.5),taxid", plain.clone()),
        ("likelihood(parent,1e0),taxid", plain.clone()),
        ("parent,likely(taxid)", plain.clone()),
        ("likely(unlikely((parent))),taxid", plain.clone()),
        ("\"LIKELY\"(parent),taxid", plain.clone()),
        ("[likely](parent),taxid", plain.clone()),
        ("`Likely`(parent),taxid", plain.clone()),
        ("likely(DISTINCT parent),taxid", plain.clone()),
        ("likely(all parent),taxid", plain.clone()),
        ("likely(parent COLLATE NOCASE),taxid", plain.clone()),
        ("likely /*c*/ (parent),taxid", plain.clone()),
        ("likelihood(likely(parent),0.5),taxid", plain.clone()),
        ("likelihood(parent,(0.5)),taxid", plain.clone()),
        ("likelihood(parent,.5),taxid", plain.clone()),
        ("likelihood(parent,1.),taxid", plain.clone()),
        ("likelihood(parent,100e-2),taxid", plain.clone()),
        ("likelihood(parent,1e-400),taxid", plain.clone()),
        ("likelihood(parent,1.0000000000000001),taxid", plain.clone()),
        (
            "likelihood(parent,1.0000000000000000001),taxid",
            plain.clone(),
        ),
        ("likelihood(parent, 0.5 ),taxid", plain.clone()),
        ("likelihood(parent,--c\n1E+0),taxid", plain.clone()),
        ("likelihood(parent,0e99999999),taxid", plain.clone()),
        (
            "likely(parent) COLLATE NOCASE,taxid",
            (t.clone(), true, true, [builtin, None]),
        ),
        (
            "likely(parent COLLATE nocase) COLLATE binary,taxid",
            (t.clone(), true, true, [binary, None]),
        ),
        (
            "(likely(parent)) COLLATE rtrim,taxid",
            (t.clone(), true, true, [builtin, None]),
        ),
        (
            "likely(parent) DESC,taxid",
            (t.clone(), false, true, [None, None]),
        ),
        // expressions, or terms that fail the load
        ("likely('parent'),taxid", other.clone()),
        ("likely(parent,1),taxid", other.clone()),
        ("likelihood(parent),taxid", other.clone()),
        ("likelihood(parent,1),taxid", other.clone()),
        ("likelihood(parent,1.5),taxid", other.clone()),
        ("likelihood(parent,1.0000000000000003),taxid", other.clone()),
        ("likelihood(parent,1e400),taxid", other.clone()),
        ("likelihood(parent,0. 5),taxid", other.clone()),
        ("likelihood(parent,1e),taxid", other.clone()),
        ("likelihood(parent,1e+),taxid", other.clone()),
        ("likelihood(parent,1e-),taxid", other.clone()),
        ("likelihood(parent,1e--1\n),taxid", other.clone()),
        ("likelihood(parent,0.5x),taxid", other.clone()),
        ("likelihood(parent,1e5x),taxid", other.clone()),
        ("likelihood(parent,0.5$),taxid", other.clone()),
        ("likelihood(parent,1/**/e0),taxid", other.clone()),
        ("likelihood(parent,.e1),taxid", other.clone()),
        ("likelihood(parent,0.5 COLLATE nocase),taxid", other.clone()),
        ("likelihood(parent,+0.5),taxid", other.clone()),
        ("likelihood(parent,0x1),taxid", other.clone()),
        ("likelihood(parent,0.5,1),taxid", other.clone()),
        ("likely(parent DESC),taxid", other.clone()),
        ("(likely)(parent),taxid", other.clone()),
        ("'likely'(parent),taxid", other.clone()),
        ("foo(parent),taxid", other.clone()),
        ("+parent,taxid", other.clone()),
        ("likely(distinct),taxid", other.clone()),
        ("TaxidInfo.parent,taxid", other.clone()),
    ] {
        let text = format!("CREATE INDEX x ON TaxidInfo({term})");
        assert_eq!(index_colls_of(&text), want, "{text:?}");
    }
}

/// SQLite 3.26.0's parser has a stack of 100 entries (tool/lempar.c, YYSTACKDEPTH): a term nested
/// deeper fails the statement ("parser stack overflow"), so it is no column of NCBI's index. The
/// deepest nesting of each form that loads, measured with the 3.26.0 amalgamation (work dir of
/// RL4, tax-sqlite-index-defs/p5stack/stack.c, stack.out), is read as the name; one more is not.
#[test]
fn an_index_column_nested_past_sqlites_parser_stack_is_an_expression() {
    for (pre, open, leaf, close, post, k) in [
        ("", "(", "parent", ")", ",taxid", 88),
        ("", "(", "parent COLLATE nocase", ")", ",taxid", 87),
        ("", "(", "'parent'", ")", ",taxid", 88),
        ("", "likely(", "parent", ")", ",taxid", 29),
        ("", "likely(distinct ", "parent", ")", ",taxid", 29),
        ("", "likely(", "parent COLLATE nocase", ")", ",taxid", 29),
        ("", "(likely(", "parent", "))", ",taxid", 22),
        ("", "likely((", "parent", "))", ",taxid", 22),
        ("", "likelihood(", "parent", ",0.5)", ",taxid", 29),
        ("likelihood(parent,", "(", "0.5", ")", "),taxid", 83),
        ("likelihood(parent,", "(", "1e-1", ")", "),taxid", 83),
        ("likely(likelihood(parent,", "(", "0.5", ")", ")),taxid", 80),
        ("parent,", "(", "taxid", ")", "", 86),
        ("parent,", "likely(", "taxid", ")", "", 28),
        ("likelihood(", "(", "parent", ")", ",0.5),taxid", 85),
        ("parent,likelihood(taxid,", "(", "0.5", ")", ")", 81),
        ("", "(", "likely(parent)", ")", ",taxid", 85),
        ("", "likely(", "(parent)", ")", ",taxid", 29),
        (
            "",
            "(likely(",
            "parent COLLATE nocase",
            ") COLLATE rtrim)",
            ",taxid",
            21,
        ),
    ] {
        for (k, want) in [(k, true), (k + 1, false)] {
            let (o, c) = (open.repeat(k), close.repeat(k));
            let text = format!("CREATE INDEX x ON TaxidInfo({pre}{o}{leaf}{c}{post})");
            assert_eq!(
                index_form_of(&text).1,
                want,
                "{pre}{open}^{k}{leaf}{close}^{k}{post}"
            );
        }
    }
}

/// SQLite 3.26.0 skips the `COLLATE`s of the term of a table's constraint `PRIMARY KEY`, then takes
/// a text or a name (src/build.c:1379-1393); `(`s around it are no node (parse.y:968), a function
/// is not skipped there. Checked with the 3.26.0 amalgamation by the rowid of a row (work dir of
/// RL4, tax-sqlite-index-defs/p5stack/forms.out); probes t_pk_paren, t_pk_paren_str (set p4).
#[test]
fn the_table_primary_key_is_its_name_inside_parentheses() {
    let (rowid, at) = (Col::Rowid, Col::At);
    let l = |taxid, parent| Layout {
        taxid,
        parent,
        wide: None,
        taxid_coll: Coll::Binary,
        parent_coll: Coll::Binary,
        index_many: false,
        key: None,
    };
    for (pk, want) in [
        ("PRIMARY KEY((taxid))", l(rowid, at(1))),
        ("PRIMARY KEY(('taxid') COLLATE nocase)", l(rowid, at(1))),
        (
            "PRIMARY KEY('taxid' COLLATE nocase COLLATE rtrim)",
            l(rowid, at(1)),
        ),
        ("PRIMARY KEY(((\"taxid\")) DESC)", l(rowid, at(1))),
        ("PRIMARY KEY((taxid COLLATE nocase))", l(rowid, at(1))),
        ("PRIMARY KEY(likely(taxid))", l(at(0), at(1))),
        ("PRIMARY KEY((taxid),parent)", l(at(0), at(1))),
        ("PRIMARY KEY((taxid, parent))", l(at(0), at(1))),
        ("PRIMARY KEY(())", l(at(0), at(1))),
    ] {
        let text =
            format!("CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER, likely INTEGER, {pk})");
        assert_eq!(layout_of(&text), want, "{text:?}");
    }
    // the parser's stack ([`an_index_column_nested_past_sqlites_parser_stack_is_an_expression`])
    for (leaf, k) in [
        ("taxid", 90),
        ("taxid COLLATE nocase", 89),
        ("'taxid'", 90),
        ("'taxid' COLLATE x", 89),
    ] {
        for (k, want) in [(k, rowid), (k + 1, at(0))] {
            let (o, c) = ("(".repeat(k), ")".repeat(k));
            let text = format!(
                "CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER, PRIMARY KEY({o}{leaf}{c}))"
            );
            assert_eq!(layout_of(&text), l(want, at(1)), "({leaf})^{k}");
        }
    }
}

/// The plan of NCBI's query after the schema load of `rows` (`name`, root page, `sql`), or the
/// load's failure ([`Schema::load_row`], [`Schema::plan`]).
fn plan_of(rows: &[(&str, i32, &str)]) -> Result<Plan, String> {
    let mut schema = Schema::new();
    for &(name, root, text) in rows {
        let mut sql = SqlColumn::new(Enc::Utf8);
        sql.push(text.as_bytes());
        let name = Some(name.to_ascii_lowercase().into_bytes());
        schema
            .load_row(name, RootText(Some(root)), sql.finish(13))
            .map_err(|e| e.to_string())?;
    }
    Ok(schema.plan())
}

/// SQLite 3.26.0's schema load: a name made twice in the main schema (tables, views and virtual
/// tables share it, src/build.c:946-958) or among the indexes fails the load, `IF NOT EXISTS` makes
/// nothing then, a table of an index's name fails even with it, and an index on a name that is not
/// a table of the main schema fails (src/build.c:3150-3200); names are case-blind and without
/// their quotes. A TEMP table or view goes into the temporary schema, which the query searches
/// first (probe rv_temp_shadow: the step fails as on a damaged file); a view `TaxidInfo` is not
/// read (probe rv_view, [`a_view_named_taxidinfo_is_refused_in_losats_words`]). The plan takes the
/// index loaded last of those that are NCBI's or that the query seeks by the parent at a root page
/// of 0 or below (src/where.c:2970-2972; probe rv_parent_root0), else the table.
#[test]
fn the_schema_load_keeps_names_and_plans_as_sqlite() {
    let table = (
        "TaxidInfo",
        2,
        "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER)",
    );
    let ncbi = |root| ("i", root, "CREATE INDEX i ON TaxidInfo(parent,taxid)");
    let fails = |rows: &[(&str, i32, &str)]| {
        let error = plan_of(rows).expect_err("the load fails");
        assert!(error.starts_with(CORRUPT), "{error}");
    };
    assert_eq!(
        plan_of(&[table, ncbi(3)]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    assert_eq!(plan_of(&[table]), Ok(Plan::Table(2)));
    assert_eq!(plan_of(&[]), Ok(Plan::NoTable));
    // names made twice
    fails(&[table, ("t", 4, "CREATE TABLE \"taxidINFO\"(x)")]);
    fails(&[table, ("v", 0, "CREATE VIEW [TaxidInfo] AS SELECT 1")]);
    fails(&[
        table,
        ("v", 0, "CREATE VIRTUAL TABLE taxidinfo USING fts4(x)"),
    ]);
    fails(&[
        table,
        ncbi(3),
        ("j", 4, "CREATE INDEX I ON TaxidInfo(parent)"),
    ]);
    fails(&[table, ncbi(3), ("t", 4, "CREATE TABLE IF NOT EXISTS i(x)")]);
    fails(&[
        table,
        ("t", 4, "CREATE TEMP TABLE t(x)"),
        ("t", 5, "CREATE TEMP VIEW T AS SELECT 1"),
    ]);
    assert_eq!(
        plan_of(&[
            table,
            ("t", 4, "CREATE TABLE IF NOT EXISTS TaxidInfo(x)"),
            ("v", 0, "CREATE VIEW IF NOT EXISTS TaxidInfo AS SELECT 1"),
            ncbi(3),
            ("j", 5, "CREATE INDEX IF NOT EXISTS i ON TaxidInfo(parent)"),
            ("i2", 6, "CREATE INDEX TaxidInfo ON TaxidInfo(x)"),
            ("t", 7, "CREATE TEMP TABLE i(x)"),
        ]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    // an index on no table, on a view, or on a table made later
    fails(&[table, ("j", 4, "CREATE INDEX j ON T2(parent)")]);
    fails(&[ncbi(3), table]);
    fails(&[
        table,
        ("v", 0, "CREATE VIEW v AS SELECT 1"),
        ("j", 4, "CREATE INDEX j ON v(x)"),
    ]);
    // the temporary schema first; views and virtual tables are not read
    assert_eq!(
        plan_of(&[
            table,
            ncbi(3),
            ("t", 4, "CREATE TEMP TABLE TaxidInfo(taxid, parent)")
        ]),
        Ok(Plan::Temp)
    );
    assert_eq!(
        plan_of(&[
            table,
            ("t", 4, "CREATE TEMPORARY VIEW TaxidInfo AS SELECT 1")
        ]),
        Ok(Plan::View)
    );
    assert_eq!(
        plan_of(&[
            (
                "t0",
                2,
                "CREATE TABLE T0(taxid INTEGER PRIMARY KEY, parent)"
            ),
            ("v", 0, "CREATE VIEW TaxidInfo AS SELECT * FROM T0")
        ]),
        Ok(Plan::View)
    );
    assert_eq!(
        plan_of(&[("v", 0, "CREATE VIRTUAL TABLE TaxidInfo USING [Fts 4](x)")]),
        Ok(Plan::Virtual("Fts 4".to_string()))
    );
    // the plan: NCBI's index loaded last, or a parent-first index at root page 0 or below
    let parent = |root| ("p", root, "CREATE INDEX p ON TaxidInfo(parent)");
    assert_eq!(plan_of(&[table, parent(4)]), Ok(Plan::Table(2)));
    assert_eq!(
        plan_of(&[table, parent(0)]),
        Ok(Plan::Index { index: 0, table: 2 })
    );
    assert_eq!(
        plan_of(&[table, parent(-3)]),
        Ok(Plan::Index {
            index: -3,
            table: 2
        })
    );
    assert_eq!(
        plan_of(&[table, ncbi(3), parent(0)]),
        Ok(Plan::Index { index: 0, table: 2 })
    );
    assert_eq!(
        plan_of(&[table, parent(0), ncbi(3)]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    assert_eq!(
        plan_of(&[
            table,
            (
                "p",
                0,
                "CREATE INDEX p ON TaxidInfo(parent) WHERE parent > 0"
            )
        ]),
        Ok(Plan::Table(2))
    );
    assert_eq!(
        plan_of(&[
            table,
            ("p", 0, "CREATE INDEX p ON TaxidInfo(taxid, parent)")
        ]),
        Ok(Plan::Table(2))
    );
    assert_eq!(
        plan_of(&[
            table,
            (
                "t2",
                5,
                "CREATE TABLE T2(taxid INTEGER PRIMARY KEY, parent INTEGER)"
            ),
            ("p", 0, "CREATE INDEX p ON T2(parent)"),
            ("z", 6, "CREATE INDEX z ON T2(parent,taxid)"),
        ]),
        Ok(Plan::Table(2))
    );
    // a later row of the index's name, case-blind, with an empty `sql` sets its root page
    assert_eq!(
        plan_of(&[table, ncbi(3), ("I", 0, "")]),
        Ok(Plan::Index { index: 0, table: 2 })
    );
}

/// The query's term compares under `BINARY` (src/whereexpr.c:121-138), so it seeks an index by the
/// parent only where the index's first column has that collation (its own last `COLLATE`, else the
/// column's), or where `parent` is the rowid (src/where.c:271-286, :344-356); an index at a root
/// page above 0 also needs collations SQLite has on its columns, the rowid's declared one too, or
/// the prepare is retried without it (src/build.c:4530-4562, src/where.c:2955); at root page 0 or
/// below no collation is looked up (src/wherecode.c:1330-1347). Probe set p3 of line RL4.
#[test]
fn the_plan_takes_an_index_by_the_collations_of_its_columns() {
    let table = |parent: &str| {
        let sql = format!("CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent {parent})");
        ("TaxidInfo", 2, sql)
    };
    let index = |root, cols: &str| ("i", root, format!("CREATE INDEX i ON TaxidInfo({cols})"));
    let plan = |rows: &[(&str, i32, String)]| {
        let rows: Vec<_> = rows.iter().map(|(n, r, t)| (*n, *r, t.as_str())).collect();
        plan_of(&rows)
    };
    let at = |index| Ok(Plan::Index { index, table: 2 });
    let (int, nocase, foo) = ("INTEGER", "INTEGER COLLATE NOCASE", "INTEGER COLLATE foo");
    for (parent, cols, root, want) in [
        (nocase, "parent,taxid", 6, Ok(Plan::Table(2))),
        (nocase, "parent,taxid", 0, Ok(Plan::Table(2))),
        (foo, "parent,taxid", 0, Ok(Plan::Table(2))),
        (int, "parent COLLATE NOCASE,taxid", 0, Ok(Plan::Table(2))),
        (int, "parent COLLATE NOCASE", 0, Ok(Plan::Table(2))),
        (int, "parent COLLATE BINARY,taxid", 0, at(0)),
        (int, "parent COLLATE \"binary\",taxid", 0, at(0)),
        (nocase, "parent COLLATE BINARY,taxid", 0, at(0)),
        (nocase, "parent COLLATE BINARY", -1, at(-1)),
        (int, "parent COLLATE NOCASE COLLATE BINARY,taxid", 0, at(0)),
        (int, "(parent),taxid", 0, at(0)),
        (int, "parent,taxid COLLATE foo", 6, Ok(Plan::Table(2))),
        (int, "parent,taxid COLLATE foo", 0, at(0)),
        (int, "parent,taxid COLLATE NOCASE", 0, at(0)),
        (int, "parent,taxid COLLATE NOCASE", 6, at(6)),
        (
            nocase,
            "parent COLLATE binary,taxid COLLATE rtrim",
            6,
            at(6),
        ),
    ] {
        let rows = [table(parent), index(root, cols)];
        assert_eq!(plan(&rows), want, "{parent} ({cols}) at {root}");
    }
    // an index left out for a collation SQLite does not have: an older one serves
    let ncbi = (
        "n",
        3,
        "CREATE INDEX n ON TaxidInfo(parent,taxid)".to_string(),
    );
    assert_eq!(
        plan(&[
            table(int),
            ncbi.clone(),
            index(6, "parent,taxid COLLATE foo")
        ]),
        at(3)
    );
    assert_eq!(
        plan(&[table(nocase), ncbi, index(0, "parent COLLATE binary")]),
        at(0)
    );
    // `parent` the rowid: no collation to match; `taxid`'s declared one counts at a root page
    // above 0
    let swapped = |taxid: &str, parent: &str| {
        let sql = format!("CREATE TABLE TaxidInfo (taxid {taxid}, parent {parent})");
        ("TaxidInfo", 2, sql)
    };
    let pk_nocase = "INTEGER PRIMARY KEY COLLATE NOCASE";
    assert_eq!(
        plan(&[
            swapped("INTEGER", pk_nocase),
            index(0, "parent COLLATE foo")
        ]),
        at(0)
    );
    assert_eq!(
        plan(&[
            swapped("INTEGER", "INTEGER PRIMARY KEY"),
            index(6, "parent,taxid")
        ]),
        Ok(Plan::Row(2))
    );
    let pk_foo = "INTEGER PRIMARY KEY COLLATE foo";
    assert_eq!(
        plan(&[swapped(pk_foo, "INTEGER"), index(6, "parent,taxid")]),
        Ok(Plan::Table(2))
    );
    assert_eq!(
        plan(&[swapped(pk_foo, "INTEGER"), index(0, "parent,taxid")]),
        at(0)
    );
}

// --- the columns of the table `TaxidInfo` (review 1 of #2346, 2026-12-25) ---

/// Where NCBI's query finds `taxid` and `parent` by the statement `text` of the table `TaxidInfo`
/// ([`CreateWords::layout`]), the same in UTF-8 and in UTF-16 of both byte orders, fed in pieces
/// of each size.
fn layout_of(text: &str) -> Layout {
    let utf16 = |be: bool| -> Vec<u8> {
        text.encode_utf16()
            .flat_map(|u| if be { u.to_be_bytes() } else { u.to_le_bytes() })
            .collect()
    };
    let mut all = Vec::new();
    for (enc, b) in [
        (Enc::Utf8, text.as_bytes().to_vec()),
        (Enc::Utf16Le, utf16(false)),
        (Enc::Utf16Be, utf16(true)),
    ] {
        for n in [1, 2, 3, 7, b.len().max(1)] {
            let mut sql = SqlColumn::new(enc);
            b.chunks(n).for_each(|piece| sql.push(piece));
            let Sql::Create(words) = sql.finish(13) else {
                panic!("not a statement: {text:?}");
            };
            all.push(words.layout());
        }
    }
    assert!(all.iter().all(|x| *x == all[0]), "{text:?}: {all:?}");
    all.swap_remove(0)
}

/// SQLite 3.26.0 takes a column's collation from the last `COLLATE` of its definition, its name
/// dequoted and case-blind, any name loading (src/build.c:1454-1480, :1506-1516); a `COLLATE`
/// inside parentheses (a `DEFAULT`, a `CHECK`) is an expression's. Probes c_coll_nocase,
/// c_coll_foo_root0 (set p3).
#[test]
fn the_table_statement_says_the_collations_of_taxid_and_parent() {
    let (b, n, o) = (Coll::Binary, Coll::BuiltIn, Coll::Other);
    for (text, want) in [
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER)",
            (b, b),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER COLLATE NOCASE)",
            (b, n),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY COLLATE \"RTRIM\", parent COLLATE foo)",
            (n, o),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER COLLATE foo NOT NULL COLLATE 'Binary')",
            (b, b),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER CONSTRAINT c COLLATE [nocase], parent INTEGER)",
            (n, b),
        ),
        (
            "CREATE TABLE TaxidInfo (x COLLATE nocase, taxid INTEGER, parent INTEGER DEFAULT (1 COLLATE nocase) CHECK (parent COLLATE foo > 0))",
            (b, b),
        ),
    ] {
        let layout = layout_of(text);
        assert_eq!((layout.taxid_coll, layout.parent_coll), want, "{text:?}");
    }
}

/// SQLite 3.26.0 puts a column where the table's statement declares it and takes a primary key of
/// one column whose declared type is `INTEGER` (case-blind, the type's text dequoted, which ends
/// at its closing quote) for the rowid, but for `PRIMARY KEY DESC` on the column itself
/// (src/build.c:1334-1395); names are case-blind and without their quotes, comments and the
/// expressions of the constraints are skipped. Probe rv_swapcols: `parent` first, NCBI reads it.
/// A statement whose list this reader does not read keeps NCBI's layout.
#[test]
fn the_table_statement_says_where_taxid_and_parent_are() {
    let (rowid, at, missing) = (Col::Rowid, Col::At, Col::Missing);
    let l = |taxid, parent| Layout {
        taxid,
        parent,
        wide: None,
        taxid_coll: Coll::Binary,
        parent_coll: Coll::Binary,
        index_many: false,
        key: None,
    };
    for (text, want) in [
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER, rank TEXT)",
            l(rowid, at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (parent INTEGER, taxid INTEGER PRIMARY KEY)",
            l(rowid, at(0)),
        ),
        // a `-` or `/` that starts no comment is a token, the character after it the next one's
        (
            "CREATE TABLE TaxidInfo (a INT DEFAULT -1, taxid INTEGER PRIMARY KEY, parent INTEGER)",
            l(rowid, at(2)),
        ),
        (
            "CREATE TABLE TaxidInfo (a INT DEFAULT (4/2), b CHECK (b-1), taxid INTEGER PRIMARY KEY, parent)",
            l(rowid, at(3)),
        ),
        (
            "create table [taxidinfo](\"Parent\" 'integer', `TAXID` \"INTEGER\" /*,x*/ primary\n--)\nkey asc)",
            l(rowid, at(0)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INT PRIMARY KEY, parent INTEGER)",
            l(at(0), at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY DESC, parent INTEGER)",
            l(at(0), at(1)),
        ),
        // `DEFERRABLE` starts a constraint (`defer_subclause`): the declared type ends before it
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER DEFERRABLE PRIMARY KEY, parent INTEGER)",
            l(rowid, at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER(10) PRIMARY KEY, parent INTEGER)",
            l(at(0), at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER KEY PRIMARY KEY, parent INTEGER)",
            l(at(0), at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid \"INTEGER\" x PRIMARY KEY, parent)",
            l(rowid, at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER, PRIMARY KEY (taxid DESC))",
            l(rowid, at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER, CONSTRAINT k PRIMARY KEY (TaxId COLLATE nocase))",
            l(rowid, at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER, parent INTEGER, PRIMARY KEY (taxid, parent))",
            l(at(0), at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INT, parent INTEGER, PRIMARY KEY (taxid))",
            l(at(0), at(1)),
        ),
        (
            "CREATE TABLE TaxidInfo (a DEFAULT (1), taxid INTEGER CHECK (taxid IN (1, 2)) PRIMARY KEY, b REFERENCES t(x, y), parent INTEGER NOT NULL)",
            l(rowid, at(3)),
        ),
        (
            "CREATE TABLE TaxidInfo (parent, taxid INTEGER PRIMARY KEY);(taxid, parent)",
            l(rowid, at(0)),
        ),
        (
            "CREATE TABLE TaxidInfo (parent, taxid INTEGER PRIMARY KEY)\0(taxid, parent)",
            l(rowid, at(0)),
        ),
        (
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, par INTEGER)",
            l(rowid, missing),
        ),
        ("CREATE TABLE TaxidInfo (x, y)", l(missing, missing)),
        // the records of the primary key: its columns first
        (
            "CREATE TABLE TaxidInfo (parent, taxid INTEGER PRIMARY KEY) WITHOUT ROWID",
            Layout {
                key: Some(KeyHead::Other),
                ..l(at(0), at(1))
            },
        ),
        // not read: NCBI's layout
        ("CREATE TABLE TaxidInfo AS SELECT 1 AS parent", NCBI_LAYOUT),
        ("CREATE TABLE TaxidInfo (parent, taxid", NCBI_LAYOUT),
        (
            "CREATE TABLE T2 (parent INTEGER, taxid INTEGER PRIMARY KEY)",
            NCBI_LAYOUT,
        ),
    ] {
        assert_eq!(layout_of(text), want, "{text:?}");
    }
}

/// Without the column `taxid` or `parent` NCBI's query fails when it is prepared, `taxid` named
/// first (src/resolve.c, the result columns before the join); an index of NCBI's form is read alone
/// also where `taxid` is not the rowid (SQLite 3.26.0's `EXPLAIN QUERY PLAN`: COVERING INDEX), and
/// at a root page of 0 or below the rowid plan stays.
#[test]
fn the_plan_follows_the_columns_of_the_table() {
    let table = |sql| ("TaxidInfo", 2, sql);
    let ncbi = |root| ("i", root, "CREATE INDEX i ON TaxidInfo(parent,taxid)");
    assert_eq!(
        plan_of(&[table(
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, x)"
        )]),
        Ok(Plan::NoColumn(NO_SUCH_PARENT))
    );
    assert_eq!(
        plan_of(&[table("CREATE TABLE TaxidInfo (x, y)"), ncbi(3)]),
        Ok(Plan::NoColumn(NO_SUCH_TAXID))
    );
    let not_rowid = table("CREATE TABLE TaxidInfo (taxid INT PRIMARY KEY, parent INTEGER)");
    assert_eq!(
        plan_of(&[not_rowid, ncbi(3)]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    assert_eq!(
        plan_of(&[not_rowid, ncbi(0)]),
        Ok(Plan::Index { index: 0, table: 2 })
    );
    let swapped = table("CREATE TABLE TaxidInfo (parent INTEGER, taxid INTEGER PRIMARY KEY)");
    assert_eq!(
        plan_of(&[swapped, ncbi(3)]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    assert!(
        QueryReadFailure::of(&ReadError::Format(NO_SUCH_TAXID.into())).is_some_and(|f| f.prepare)
    );
}

// --- the columns of `TaxidInfo` at any place (fix round 1 of #2346, 2026-12-25) ---

/// A statement whose `taxid` or `parent` is at the 64th place or later gives the number of the
/// table's columns: SQLite's automatic index then holds every column from the 64th on
/// (src/where.c:763-815). Below the 64th place only the two columns are read.
#[test]
fn a_column_at_the_64th_place_or_later_takes_every_later_column_into_the_automatic_index() {
    let list = |n: usize, taxid: usize, parent: usize, rowid: bool| {
        let cols: Vec<String> = (0..n)
            .map(|i| match i {
                _ if i == taxid && rowid => "taxid INTEGER PRIMARY KEY".to_string(),
                _ if i == taxid => "taxid INT".to_string(),
                _ if i == parent => "parent INTEGER".to_string(),
                _ => format!("c{i}"),
            })
            .collect();
        format!("CREATE TABLE TaxidInfo ({})", cols.join(", "))
    };
    let at = Col::At;
    for (n, taxid, parent, rowid, want) in [
        (8, 6, 7, true, (Col::Rowid, at(7), None)),
        (8, 6, 7, false, (at(6), at(7), None)),
        (63, 61, 62, false, (at(61), at(62), None)),
        (64, 0, 63, false, (at(0), at(63), Some(64))),
        (70, 64, 66, false, (at(64), at(66), Some(70))),
        (70, 0, 66, true, (Col::Rowid, at(66), Some(70))),
        (70, 66, 1, false, (at(66), at(1), Some(70))),
        // the rowid at a later place reads no column
        (70, 66, 1, true, (Col::Rowid, at(1), None)),
    ] {
        let text = list(n, taxid, parent, rowid);
        let got = layout_of(&text);
        assert_eq!(
            (got.taxid, got.parent, got.wide),
            want,
            "{n} {taxid} {parent} {rowid}"
        );
    }
}

/// SQLite's schema load refuses a table `TaxidInfo` whose statement is `AS SELECT` (SQLite stores
/// the list of columns of a table it makes so, in probe as_select `taxid` and `parent` both of the
/// declared type `INT`, which the list rule reads) or that has more than 2000 columns
/// (src/build.c:1095-1097, 1985-1987): NCBI warns (probes as_select_text, c_col2001).
#[test]
fn a_table_made_as_select_or_of_too_many_columns_fails_the_schema_load() {
    let cols = |n: usize| {
        let c: Vec<String> = (2..n).map(|i| format!("c{i}")).collect();
        format!(
            "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER, {})",
            c.join(", ")
        )
    };
    let ncbi = ("i", 3, "CREATE INDEX i ON TaxidInfo(parent,taxid)");
    let fails = |what: &str| Err(format!("{CORRUPT}: the schema load fails: {what}"));
    assert_eq!(
        plan_of(&[(
            "TaxidInfo",
            2,
            "CREATE TABLE TaxidInfo AS SELECT 1 AS taxid, 2 AS parent"
        )]),
        fails("a table made AS SELECT")
    );
    assert_eq!(
        plan_of(&[("TaxidInfo", 2, &cols(2001)), ncbi]),
        fails("too many columns on TaxidInfo")
    );
    assert_eq!(
        plan_of(&[("TaxidInfo", 2, &cols(2000)), ncbi]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    assert_eq!(
        plan_of(&[
            (
                "TaxidInfo",
                2,
                "CREATE TABLE TaxidInfo(taxid INT,parent INT)"
            ),
            ncbi
        ]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
    // another table made AS SELECT is not read here (`PD-LOSAT-NCBI-DEFECTS #2321`)
    assert_eq!(
        plan_of(&[
            ("T2", 4, "CREATE TABLE T2 AS SELECT 1"),
            (
                "TaxidInfo",
                2,
                "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER)"
            ),
            ncbi
        ]),
        Ok(Plan::Index { index: 3, table: 2 })
    );
}

// SQLite 3.26.0: src/util.c:329-360, :384-558 (sqlite3Pow10, sqlite3AtoF)
/// `sqlite_atof` against SQLite 3.26.0's own `sqlite3AtoF`, compiled from util.c with gcc on x86-64
/// (long double = x87; source and output in RL4's work dir tax-sqlite-index-defs/fix1f/atof.c,
/// atof_c.out): double rounding (0.1, 1e23, the halfway 1.000...11102230246251565404236316680908203125),
/// more than 19 digits, subnormal results, the paths past 1e307 and 1e341, a text that is not a
/// whole number.
#[test]
fn sqlite_atof_is_sqlites() {
    let cases: &[(&[u8], bool, u64)] = &[
        (b"7742.0", true, 0x40be3e0000000000),
        (b"7742.5", true, 0x40be3e8000000000),
        (b"0.1", true, 0x3fb999999999999a),
        (b"1e22", true, 0x4480f0cf064dd592),
        (b"1e23", true, 0x44b52d02c7e14af6),
        (b"123456789012345678901234567890", true, 0x45f8ee90ff6c373e),
        (b"1.7976931348623157e308", true, 0x7fefffffffffffff),
        (b"1e308", true, 0x7fe1ccf385ebc8a0),
        (b"2e308", true, 0x7ff0000000000000),
        (b"1e-320", true, 0x7e8),
        (b"4.9406564584124654e-324", true, 0x1),
        (b"1e-400", true, 0x0),
        (b"1e400", true, 0x7ff0000000000000),
        (b"-0.0", true, 0x8000000000000000),
        (b"9007199254740993", true, 0x4340000000000000),
        (b"7741.99999999999999999", true, 0x40be3e0000000000),
        (b"0.30000000000000004", true, 0x3fd3333333333334),
        (
            b"1.00000000000000011102230246251565404236316680908203125",
            true,
            0x3ff0000000000000,
        ),
        (b"2.2250738585072011e-308", true, 0xfffffffffffff),
        (b"1.5e-310", true, 0x1b9cd1295941),
        (b"123.456e-5", true, 0x3f543a1eb4cbfa14),
        (b" 12 ", true, 0x4028000000000000),
        (b"1e", false, 0x3ff0000000000000),
        (b"1e+", false, 0x3ff0000000000000),
        (b".5", true, 0x3fe0000000000000),
        (b"-7742.25e2", true, 0xc127a0a200000000),
        (b"1e341", true, 0x7ff0000000000000),
        (b"1e342", true, 0x7ff0000000000000),
        (b"5e-324", true, 0x1),
        (b"2.5e-324", true, 0x1),
        (b"9223372036854775807", true, 0x43e0000000000000),
        (b"9223372036854775808", true, 0x43e0000000000000),
        (b"0.000001", true, 0x3eb0c6f7a0b5ed8d),
        (b"3.0e-5", true, 0x3eff75104d551d69),
        (b"1.2345678901234567e-300", true, 0x1aa74fe1c1e8908),
        (b"6.02214076e23", true, 0x44dfe185ca57c517),
    ];
    for &(text, ok, bits) in cases {
        let (r, is_num) = sqlite_atof(text);
        assert_eq!(
            (r.to_bits(), is_num),
            (bits, ok),
            "{}",
            String::from_utf8_lossy(text)
        );
    }
}

// SQLite 3.26.0: src/vdbe.c:2807-2915 (OP_MakeRecord), src/vdbeaux.c:3339-3386; glibc 2.35
/// The automatic index's record register: the sizes glibc 2.35 gives on ws (fix1f/musable_ws.out),
/// a record over 1e9 bytes refused unless an earlier record left the buffer large enough, and the
/// record size from the serial types.
#[test]
fn auto_index_record_register() {
    for (n, usable) in [
        (999_995_000, 999_997_424),
        (999_998_463, 1_000_001_520),
        (1_000_000_000, 1_000_001_520),
        (1_000_001_519, 1_000_005_616),
        (200_000_000, 200_003_568),
        (33_554_432, 33_558_512),
        (1_999_999_999, 2_000_003_056),
    ] {
        assert_eq!(register_size(n), usable, "{n}");
    }
    let mut reg = RecordRegister::default();
    assert_eq!(reg.make(10), Ok(false));
    assert_eq!(reg.make(1_000_000_001), Err(TOO_BIG));
    assert_eq!(reg.make(999_997_416), Ok(false));
    assert_eq!(reg.size, 999_997_424);
    assert_eq!(reg.make(1_000_000_001), Err(TOO_BIG));
    assert_eq!(reg.make(1_000_000_000), Ok(false));
    assert_eq!(reg.make(1_000_001_520), Ok(true));
    assert_eq!(reg.make(1_000_001_521), Err(TOO_BIG));
    assert_eq!(reg.make(7), Ok(false));
    assert_eq!(
        [
            0,
            1,
            -1,
            127,
            -128,
            128,
            32767,
            32768,
            -8_388_609,
            2_147_483_648,
            (1 << 47) - 1,
            1 << 47
        ]
        .map(int_serial),
        [
            (8, 0),
            (9, 0),
            (1, 1),
            (1, 1),
            (1, 1),
            (2, 2),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 6),
            (5, 6),
            (6, 8)
        ]
    );
    assert_eq!(
        [0, 127, 128, 16383, 16384, u64::MAX].map(varint_len),
        [1, 1, 2, 2, 3, 10]
    );
    // (parent, taxid, rowid) of NCBI's form: header 4 bytes.
    assert_eq!(
        record_size([int_serial(7742), int_serial(9606), int_serial(1)]),
        4 + 2 + 2
    );
    // A text of 999,999,990 bytes (serial type 1,999,999,993: 5 header bytes), 9606 and rowid 1:
    // header 1 + 5 + 1 + 1, data 999,999,990 + 2, exactly the limit.
    let text = (2 * 999_999_990 + 13, 999_999_990);
    assert_eq!(
        record_size([text, int_serial(9606), int_serial(1)]),
        1_000_000_000
    );
    // 127 one-byte types: the header size takes 2 bytes.
    assert_eq!(record_size(std::iter::repeat_n((1, 1), 127)), 129 + 127);
}

/// The default of a column from its definition as SQLite 3.26.0's `sqlite3ValueFromExpr` makes it
/// for `OP_Column` ([`column_default`]), in UTF-8 and in UTF-16 (the lengths of texts differ).
#[test]
fn column_defaults_are_sqlites() {
    use Dflt::{Blob, Int, Null, Real, Text};
    for (def, utf8, utf16) in [
        ("parent INTEGER DEFAULT 7742", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT -1", Int(-1), Int(-1)),
        ("parent INTEGER DEFAULT +5", Int(5), Int(5)),
        ("parent INTEGER DEFAULT '7742'", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT 7742.0", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT 7742.5", Real(7742.5), Real(7742.5)),
        ("parent INTEGER DEFAULT 0x1E3E", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT 0x80000000", Text(10), Text(20)),
        ("parent INTEGER DEFAULT (7742)", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT ((7742))", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT (4/2)", Null, Null),
        ("parent INTEGER DEFAULT (-(-7742))", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT (-+7742)", Int(-7742), Int(-7742)),
        // `-` of a `+`: the value of `+1.50` negated, then its text
        ("parent TEXT DEFAULT (-+1.50)", Text(4), Text(8)),
        ("parent TEXT DEFAULT -1.50", Text(5), Text(10)),
        (
            "parent INTEGER DEFAULT (- -9223372036854775808)",
            Real(9.223372036854775808e18),
            Real(9.223372036854775808e18),
        ),
        (
            "parent INTEGER DEFAULT (CAST('7742abc' AS INTEGER))",
            Int(7742),
            Int(7742),
        ),
        (
            "parent TEXT DEFAULT (CAST('7742' AS INTEGER))",
            Text(4),
            Text(4),
        ),
        ("parent INTEGER DEFAULT (abs(-5))", Null, Null),
        ("parent TEXT DEFAULT 7742", Text(4), Text(8)),
        ("parent VARCHAR(10) DEFAULT -5", Text(2), Text(4)),
        ("parent DEFAULT 7742", Int(7742), Int(7742)),
        ("parent DEFAULT '7742'", Text(4), Text(8)),
        ("parent BLOB DEFAULT '5'", Text(1), Text(2)),
        ("parent REAL DEFAULT 5", Int(5), Int(5)),
        ("parent \"INTEGER\" DEFAULT '5'", Int(5), Int(5)),
        ("parent INT /* c */ DEFAULT 5e0", Int(5), Int(5)),
        ("parent INTEGER DEFAULT NULL", Null, Null),
        ("parent INTEGER DEFAULT current_time", Null, Null),
        ("parent INTEGER DEFAULT true", Int(1), Int(1)),
        ("parent TEXT DEFAULT \"false\"", Int(0), Int(0)),
        ("parent TEXT DEFAULT 'true'", Text(4), Text(8)),
        ("parent INTEGER DEFAULT \"7742\"", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT abc", Text(3), Text(6)),
        ("parent INTEGER DEFAULT x'01ff'", Blob(2), Blob(2)),
        ("parent INTEGER DEFAULT 'é'", Text(2), Text(2)),
        ("parent INTEGER DEFAULT 1 DEFAULT 2", Int(2), Int(2)),
        (
            "parent INTEGER REFERENCES t ON DELETE SET DEFAULT",
            Null,
            Null,
        ),
        (
            "parent INTEGER CHECK (parent > 0) DEFAULT 3",
            Int(3),
            Int(3),
        ),
        // the probes' d_paren; `DEFAULT +term` is the term (parse.y), `+` in an expression is
        // passed over (`TK_UPLUS`)
        ("parent INTEGER DEFAULT (+7742)", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT +'7742'", Int(7742), Int(7742)),
        // `-` of a text: the text's value under the column's affinity, made a number, negated,
        // then the affinity again
        ("parent INTEGER DEFAULT -'7742'", Int(-7742), Int(-7742)),
        ("parent TEXT DEFAULT -'7742'", Text(5), Text(10)),
        // `-` of an integer token: `-` and the token's text, or the 32-bit value negated
        ("parent INTEGER DEFAULT -0x10", Int(-16), Int(-16)),
        ("parent INTEGER DEFAULT -0x80000000", Text(11), Text(22)),
        (
            "parent INTEGER DEFAULT 9223372036854775807",
            Int(i64::MAX),
            Int(i64::MAX),
        ),
        (
            "parent INTEGER DEFAULT -9223372036854775808",
            Int(i64::MIN),
            Int(i64::MIN),
        ),
        (
            "parent INTEGER DEFAULT 9223372036854775808",
            Real(9.223372036854775808e18),
            Real(9.223372036854775808e18),
        ),
        // a text under a numeric affinity: a number with white space around it, an integral real
        // made an integer; text after the number keeps it a text
        ("parent INTEGER DEFAULT ' 7742 '", Int(7742), Int(7742)),
        ("parent INTEGER DEFAULT '7742abc'", Text(7), Text(14)),
        ("parent NUMERIC DEFAULT '1e3'", Int(1000), Int(1000)),
        // a number token of a column of no affinity (BLOB) takes NUMERIC
        ("parent BLOB DEFAULT 5.0", Int(5), Int(5)),
        ("parent BLOB DEFAULT 5.5", Real(5.5), Real(5.5)),
        ("parent BLOB DEFAULT -5", Int(-5), Int(-5)),
        // a name in an expression is not constant: SQLite's load fails (module docs, "Not
        // reproduced"); read as NULL here
        ("parent INTEGER DEFAULT (abc)", Null, Null),
        ("parent INTEGER", Null, Null),
    ] {
        let dflt = |utf8| {
            let (_, v) = column_default(def.as_bytes(), utf8, false).expect("not deep");
            Dflt::of(v.as_ref())
        };
        assert_eq!(dflt(true), utf8, "{def} UTF-8");
        assert_eq!(dflt(false), utf16, "{def} UTF-16");
    }
    // a column past the end of a record's header reads its default as a key
    assert_eq!(Int(7742).int_key(), Some(7742));
    assert_eq!(Real(7742.0).int_key(), Some(7742));
    assert_eq!(Real(9.223372036854775808e18).int_key(), None);
    assert_eq!(Text(4).int_key(), None);
}

/// SQLite's parser stack holds a `DEFAULT` of this many nested `(` or of this many signs in a `(`, two
/// more in the table's first column than in a later one; one more is "parser stack overflow", which
/// fails the schema load (NCBI BLAST+ 2.17.0 warns; line RL4 probes deep_* and sign_* of T44, 2026-12-27),
/// as 100,000 do, which must not overflow the stack of this process.
#[test]
fn a_default_nested_past_sqlites_parser_stack_fails_the_schema_load() {
    let ncbi = ("i", 3, "CREATE INDEX i ON TaxidInfo(parent,taxid)");
    let index = Plan::Index { index: 3, table: 2 };
    let deep = format!("{CORRUPT}: the schema load fails: parser stack overflow");
    for (open, form, deepest) in [("(", 0, 90), ("+", 1, 90), ("- ", 1, 90)] {
        for (first, more) in [(false, 0), (true, 2)] {
            let limit = deepest + more;
            for n in [limit, limit + 1, 100_000] {
                let close = if form == 0 { ")".repeat(n) } else { ")".into() };
                let paren = if form == 0 { "" } else { "(" };
                let parent = format!("parent INTEGER DEFAULT {paren}{}5{close}", open.repeat(n));
                let taxid = "taxid INTEGER PRIMARY KEY";
                let table = if first {
                    format!("CREATE TABLE TaxidInfo ({parent}, {taxid})")
                } else {
                    format!("CREATE TABLE TaxidInfo ({taxid}, {parent})")
                };
                let want = if n == limit {
                    Ok(index.clone())
                } else {
                    Err(deep.clone())
                };
                assert_eq!(
                    plan_of(&[("TaxidInfo", 2, &table), ncbi]),
                    want,
                    "{open:?} {n}, first column: {first}"
                );
            }
        }
    }
}

/// The first term of a primary key is `DESC` by its own last word, not by that of a later term or by
/// a column's name; records of more than 13 columns are compared the other way ([`KeyForm`]).
#[test]
fn the_first_term_of_a_primary_key_is_descending_by_its_own_words() {
    for (columns, desc, many) in [
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent DESC, taxid)",
            true,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent, taxid DESC)",
            false,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent)",
            false,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent ASC)",
            false,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent DESC)",
            true,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent COLLATE binary desc)",
            true,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER PRIMARY KEY DESC",
            true,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, PRIMARY KEY(parent, parent DESC)",
            false,
            false,
        ),
        (
            "taxid INTEGER, parent INTEGER, \"desc\", PRIMARY KEY(parent)",
            false,
            false,
        ),
        (
            "taxid, a, b, c, d, e, f, g, h, i, j, k, parent PRIMARY KEY",
            false,
            false,
        ),
        (
            "taxid, a, b, c, d, e, f, g, h, i, j, k, l, parent PRIMARY KEY",
            false,
            true,
        ),
    ] {
        let table = format!("CREATE TABLE TaxidInfo ({columns}) WITHOUT ROWID");
        let one = !columns.contains(", taxid");
        assert_eq!(
            plan_of(&[("TaxidInfo", 2, &table)]),
            Ok(Plan::Key {
                root: 2,
                form: KeyForm { one, desc, many }
            }),
            "{table}"
        );
    }
}

/// The records of an index of NCBI's form on a table made `WITHOUT ROWID` hold the primary key's
/// other columns too (SQLite 3.26.0 src/build.c:3440-3465): with more than 13 columns the seek
/// compares them the other way ([`KeyForm`]), which a record header of 64 bytes or more needs.
#[test]
fn ncbis_index_holds_the_other_columns_of_the_primary_key() {
    for (key, many) in [
        ("c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10", false),
        ("c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11", true),
    ] {
        for head in ["", "taxid, ", "taxid, parent, "] {
            let columns = "c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, taxid, parent";
            let table = format!(
                "CREATE TABLE TaxidInfo ({columns}, PRIMARY KEY({head}{key})) WITHOUT ROWID"
            );
            assert_eq!(layout_of(&table).index_many, many, "{table}");
        }
    }
}

/// SQLite 3.26.0's seek of a text keeps the serial type of a record's first column in an `int`
/// (src/vdbeaux.c:4421-4500): from 2^31 on it is below that of every text.
#[test]
fn the_seek_of_a_text_takes_a_huge_serial_type_for_a_number() {
    let data = load("p512.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    for (serial, want) in [
        ([0x87, 0xff, 0xff, 0xff, 0x7f], None),
        ([0x88, 0x80, 0x80, 0x80, 0x0d], Some(Ordering::Less)),
        ([0x88, 0x80, 0x80, 0x80, 0x0c], Some(Ordering::Less)),
    ] {
        let page = [&[6u8], &serial[..], b"5"].concat();
        let size = page.len() as u64;
        let key = Key::on_page(&page, 0, size);
        let pl = Payload {
            page: Arc::new(page),
            start: 0,
            size,
            local: size,
            at: None,
        };
        let text = SeekKey::Text(b"5".as_slice().into());
        assert_eq!(
            text.seek_order(&db, &pl, &key).unwrap(),
            want,
            "{serial:x?}"
        );
    }
}

/// The seek of a row takes an integer, or a text or a real of an integer value, for the rowid, but
/// no real of -2^63 (SQLite 3.26.0 src/vdbe.c:4318-4334, src/vdbemem.c:611-634).
#[test]
fn the_seek_of_a_row_takes_no_real_of_the_least_integer() {
    let data = load("p512.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    let text = |z: &str| Value::Text(z.into());
    for (v, want) in [
        (Value::Int(i64::MIN), Some(i64::MIN)),
        (Value::Real(i64::MIN as f64), None),
        (Value::Real(-9.223372036854774784e18), Some(i64::MIN + 1024)),
        (Value::Real(9.223372036854775808e18), None),
        (Value::Real(5.5), None),
        (text("-9223372036854775808"), Some(i64::MIN)),
        (text("-9.223372036854775808e18"), None),
        (text(" 5.0"), Some(5)),
        (text("5x"), None),
        (Value::Blob(b"5".to_vec()), None),
    ] {
        assert_eq!(db.rowid_key(v.clone()), want, "{v:?}");
    }
}

/// An integer of a `REAL` column is read as a real (`OP_RealAffinity`) where the query seeks rows by
/// their rowid (`taxid`) and where it reads the rows whole (`parent`): 2^53 + 1 is 2^53, whose low 32
/// bits are 0 (files written by SQLite 3.26.0).
#[test]
fn an_integer_of_a_real_column_is_a_real_in_every_plan() {
    for (file, plan) in [
        ("idx_t_real_row.sqlite3", "Row("),
        ("idx_t_real_root0.sqlite3", "Index {"),
        ("idx_w_real_scan.sqlite3", "Scan("),
    ] {
        let data = load(file);
        let db = TaxonomySqlite::open(&data).unwrap();
        assert!(
            format!("{:?}", db.plan).starts_with(plan),
            "{file}: {:?}",
            db.plan
        );
        assert_eq!(
            sorted_descendants(&data, 7742).unwrap(),
            [0, 9606],
            "{file}"
        );
    }
}

/// SQLite's automatic index of a wide `TaxidInfo` holds every column from the 64th on
/// (src/where.c:800-815), with the defaults of the statement, and takes the `INTEGER PRIMARY KEY`
/// among them for the rowid (src/expr.c:3229-3241): a primary key of one column whose declared
/// type is `INTEGER`, on the column itself but for `DESC`, or a table constraint of one term,
/// `DESC` there too (src/build.c:1334-1395).
#[test]
fn a_wide_table_keeps_its_far_columns_and_its_rowid_place() {
    let first: String = (0..63).map(|i| format!("c{i}, ")).collect();
    let wide = |tail: &str| {
        let text =
            format!("CREATE TABLE TaxidInfo ({first}parent INTEGER, x INT DEFAULT 5, {tail})");
        let mut sql = SqlColumn::new(Enc::Utf8);
        sql.push(text.as_bytes());
        let Sql::Create(words) = sql.finish(13) else {
            panic!("not a statement: {text:?}");
        };
        (words.layout(), words.wide_cols())
    };
    use Dflt::{Int, Null};
    for (tail, ipk) in [
        ("k INTEGER PRIMARY KEY, taxid INTEGER", Some(65)),
        ("k INTEGER PRIMARY KEY DESC, taxid INTEGER", None),
        ("k INT PRIMARY KEY, taxid INTEGER", None),
        ("k INTEGER, taxid INTEGER, PRIMARY KEY (K DESC)", Some(65)),
        ("k INTEGER, taxid INTEGER, PRIMARY KEY (\"k\")", Some(65)),
        ("k INTEGER, taxid INTEGER, PRIMARY KEY (k, taxid)", None),
        ("k INTEGER, taxid INTEGER, PRIMARY KEY (k + 0)", None),
        ("k INTEGER, taxid INTEGER, PRIMARY KEY (j)", None),
    ] {
        let (layout, wide_cols) = wide(tail);
        assert_eq!(
            (layout.parent, layout.taxid, layout.wide),
            (Col::At(63), Col::At(66), Some(67)),
            "{tail}"
        );
        let defaults = vec![Null, Int(5), Null, Null].into();
        assert_eq!(wide_cols, WideCols { defaults, ipk }, "{tail}");
    }
    // `taxid` the rowid at the 67th place: the index holds it there as the rowid
    let (layout, wide_cols) = wide("k INTEGER, taxid INTEGER PRIMARY KEY");
    assert_eq!(
        (layout.parent, layout.taxid, layout.wide),
        (Col::At(63), Col::Rowid, Some(67))
    );
    assert_eq!(wide_cols.ipk, Some(66));
    // a table whose `taxid` and `parent` are before the 64th place keeps nothing
    let text = "CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER DEFAULT 1)";
    let mut sql = SqlColumn::new(Enc::Utf8);
    sql.push(text.as_bytes());
    let Sql::Create(words) = sql.finish(13) else {
        panic!("not a statement");
    };
    assert_eq!(words.wide_cols(), WideCols::default());
}

/// The records of a table made `WITHOUT ROWID` hold the columns of its primary key first
/// (SQLite 3.26.0 src/build.c:1779-1900), and the plan follows from that key (NCBI BLAST+ 2.17.0:
/// line RL4 probe p5).
#[test]
fn a_table_without_rowid_is_read_by_its_primary_key() {
    let index = |root, on| ("TaxidInfoCompositeIdx_parent", root, on);
    let ncbi = "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)";
    let taxid = "CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(taxid)";
    let (ti, pi) = ("taxid INTEGER", "parent INTEGER");
    let zero = Plan::Index { index: 0, table: 2 };
    let key = |one| Plan::Key {
        root: 2,
        form: KeyForm {
            one,
            desc: false,
            many: false,
        },
    };
    let alone = key(true);
    for (columns, places, by_taxid, at_zero) in [
        (
            format!("{ti} PRIMARY KEY, {pi}"),
            (0, 1),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("{ti} PRIMARY KEY DESC, {pi}"),
            (0, 1),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("{pi}, {ti} PRIMARY KEY"),
            (0, 1),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("x TEXT, {ti}, {pi}, PRIMARY KEY(taxid, x)"),
            (0, 2),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("{ti}, {pi}, x TEXT, PRIMARY KEY(x)"),
            (1, 2),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("{ti}, {pi}, PRIMARY KEY(parent, Parent, taxid)"),
            (1, 0),
            key(false),
            &zero,
        ),
        (
            format!("{ti}, {pi}, PRIMARY KEY(parent COLLATE NOCASE, taxid)"),
            (1, 0),
            Plan::Scan(2),
            &zero,
        ),
        (
            format!("{ti}, {pi}, PRIMARY KEY(parent)"),
            (1, 0),
            alone.clone(),
            &alone,
        ),
    ] {
        // the index on `taxid` holds the key's `parent` too
        let on_taxid = if columns.contains("COLLATE NOCASE, taxid") {
            Plan::Scan(3)
        } else {
            by_taxid.clone()
        };
        let table = format!("CREATE TABLE TaxidInfo ({columns}) WITHOUT ROWID");
        let mut words = CreateWords::new(Enc::Utf8);
        table.bytes().for_each(|c| words.unit(u32::from(c)));
        words.end();
        let layout = words.layout();
        let found = (layout.taxid, layout.parent);
        assert_eq!(found, (Col::At(places.0), Col::At(places.1)), "{table}");
        let table = ("TaxidInfo", 2, table.as_str());
        assert_eq!(
            plan_of(&[table, index(3, ncbi)]).as_ref(),
            Ok(if by_taxid == alone {
                &alone
            } else {
                &Plan::Index { index: 3, table: 2 }
            }),
            "{table:?}"
        );
        assert_eq!(
            plan_of(&[table, index(3, taxid)]),
            Ok(on_taxid),
            "{table:?}"
        );
        assert_eq!(
            plan_of(&[table, index(0, ncbi)]).as_ref(),
            Ok(at_zero),
            "{table:?}"
        );
    }
    let no_key = (
        "TaxidInfo",
        2,
        "CREATE TABLE TaxidInfo (taxid, parent) WITHOUT ROWID",
    );
    assert!(plan_of(&[no_key]).is_err());
}

/// The plans of a table made `WITHOUT ROWID` whose primary key has a collation SQLite does not have
/// ([`Schema::keyed_plan`]), each as SQLite 3.26.0 plans the same statements (line RL4,
/// tax-sqlite-index-defs/fix1w/rules.py; NCBI BLAST+ 2.17.0 on the forms of its probe p5): the
/// places of `taxid` and `parent` in the records of the index read alone, or the prepare's error.
#[test]
fn a_primary_key_of_an_unknown_collation_is_never_opened() {
    let read = |plan, taxid, parent| (plan, Some((taxid, parent)));
    let no = |coll: &str| (Plan::NoCollation(coll.to_string()), None);
    let none = || (Plan::NoColumn(NO_SOLUTION), None);
    let (seek, scan) = (Plan::Table, Plan::Scan);
    // of NCBI's form: sought by each taxid
    let ncbi = |index| Plan::Index { index, table: 2 };
    let ti = "taxid INTEGER, parent INTEGER";
    let cases: Vec<KeyedCase> = vec![
        // probe p5: foop and foo2
        (
            format!("{ti}, PRIMARY KEY(parent COLLATE foo, taxid)"),
            &[(3, "parent,taxid")],
            read(ncbi(3), 1, 0),
        ),
        (
            format!("{ti}, PRIMARY KEY(parent COLLATE foo, taxid)"),
            &[(3, "taxid")],
            none(),
        ),
        (
            format!("{ti}, PRIMARY KEY(parent COLLATE foo, taxid)"),
            &[(0, "parent,taxid")],
            no("foo"),
        ),
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(3, "taxid")],
            read(scan(3), 0, 1),
        ),
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(-1, "taxid")],
            no("foo"),
        ),
        // the last name of the key, as written, its quotes taken off; a column's own collation,
        // which the one term of an INTEGER PRIMARY KEY keeps, unlike the term's
        (
            format!("{ti}, x TEXT, PRIMARY KEY((x) COLLATE foo, taxid COLLATE nocase COLLATE \"B\"\"a r\")"),
            &[(0, "parent")],
            no("B\"a r"),
        ),
        (
            "taxid INTEGER /* COLLATE x */ COLLATE a COLLATE 'Own' PRIMARY KEY, parent INTEGER"
                .to_string(),
            &[(0, "taxid")],
            no("Own"),
        ),
        // the key's first column does not come twice, but the collations keep their places
        (
            format!("{ti}, PRIMARY KEY(taxid, taxid COLLATE foo, parent)"),
            &[(0, "taxid")],
            no("foo"),
        ),
        // an index without `taxid` needs the table; one that holds both is read before it, one the
        // query can seek by the parent before one it cannot, there the one of fewer columns
        (
            format!("{ti}, x TEXT, PRIMARY KEY(x COLLATE foo)"),
            &[(3, "parent")],
            no("foo"),
        ),
        (
            format!("{ti}, x TEXT, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(3, "taxid,parent"), (4, "x,parent,taxid"), (5, "x")],
            read(scan(3), 0, 1),
        ),
        (
            format!("{ti}, x TEXT, PRIMARY KEY(x COLLATE foo, taxid)"),
            &[(3, "parent,x"), (4, "taxid,x,parent")],
            read(seek(3), 2, 0),
        ),
        // an index sought at root page 0 and one that holds both: the one loaded last
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(0, "parent"), (3, "parent,taxid")],
            read(ncbi(3), 1, 0),
        ),
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(3, "parent,taxid"), (0, "parent")],
            no("foo"),
        ),
        // SQLite's estimate of the sizes: a wide column makes the short index the dearer one
        (
            "taxid INTEGER, parent VARCHAR(127), PRIMARY KEY(taxid COLLATE foo, parent)".into(),
            &[(3, "taxid"), (-1, "parent COLLATE foo")],
            no("foo"),
        ),
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(3, "taxid"), (-1, "parent COLLATE foo")],
            read(scan(3), 0, 1),
        ),
        // a `UNIQUE` index gives one row
        (
            format!("{ti}, PRIMARY KEY(parent COLLATE foo, taxid)"),
            &[(3, "UNIQUE parent"), (4, "parent")],
            read(seek(3), 1, 0),
        ),
        (
            format!("{ti}, PRIMARY KEY(parent COLLATE foo, taxid)"),
            &[(3, "parent"), (4, "parent")],
            read(seek(4), 1, 0),
        ),
        // a column that comes twice counts twice
        (
            format!("{ti}, PRIMARY KEY(taxid COLLATE foo, parent)"),
            &[(3, "taxid"), (4, "taxid,taxid")],
            read(scan(3), 0, 1),
        ),
        // an index of a collation SQLite does not have changes the costs of the others until a
        // plan opens it
        (
            "parent BLOB, taxid COLLATE foo, PRIMARY KEY(taxid, parent)".into(),
            &[(0, "parent"), (3, "parent,taxid COLLATE BINARY")],
            read(ncbi(3), 1, 0),
        ),
        (
            "parent BLOB, taxid COLLATE foo, PRIMARY KEY(taxid, parent)".into(),
            &[
                (0, "parent"),
                (3, "parent,taxid COLLATE BINARY"),
                (4, "parent,parent,taxid"),
            ],
            no("foo"),
        ),
    ];
    check_keyed_plans(cases);
}

/// The plans of a table made `WITHOUT ROWID` whose key SQLite can open but the query cannot seek by
/// the parent, nor any index, as `EXPLAIN QUERY PLAN` of SQLite 3.26.0 gives them (line RL4,
/// tax-sqlite-index-defs/t47): the cheapest of the key and the indexes that hold both columns is
/// read whole; one that needs the table for `taxid` is the table here. A table with a rowid is read
/// by the automatic index instead.
#[test]
fn a_table_whose_key_and_indexes_cannot_be_sought_is_read_by_the_cheapest() {
    let scan = |root, taxid, parent| (Plan::Scan(root), Some((taxid, parent)));
    let table = |taxid, parent| (Plan::Scan(2), Some((taxid, parent)));
    let ti = "taxid INTEGER PRIMARY KEY, parent INTEGER";
    let ncbi: &[(i32, &str)] = &[(3, "parent,taxid")];
    check_keyed_plans(vec![
        (format!("{ti} COLLATE NOCASE"), ncbi, scan(3, 1, 0)),
        (format!("{ti} COLLATE RTRIM"), ncbi, scan(3, 1, 0)),
        // no plan opens an index of a collation SQLite does not have
        (format!("{ti} COLLATE foo"), ncbi, table(0, 1)),
        (ti.into(), &[(3, "parent,taxid COLLATE foo")], table(0, 1)),
        (
            ti.into(),
            &[(3, "parent COLLATE NOCASE,taxid")],
            scan(3, 1, 0),
        ),
        (ti.into(), &[(3, "taxid,parent")], scan(3, 0, 1)),
        (
            format!("{ti} COLLATE NOCASE"),
            &[(3, "parent DESC,taxid DESC")],
            scan(3, 1, 0),
        ),
        // the `COLLATE` of an INTEGER PRIMARY KEY's one term does not count
        (
            "taxid INTEGER, parent INTEGER COLLATE NOCASE, PRIMARY KEY(parent COLLATE BINARY)"
                .into(),
            ncbi,
            scan(3, 1, 0),
        ),
        (
            "taxid INTEGER, parent INTEGER COLLATE NOCASE, x TEXT, PRIMARY KEY(x)".into(),
            &[(3, "parent")],
            table(1, 2),
        ),
        // of equal costs the index loaded last; the key's columns follow the index's own
        (
            format!("{ti} COLLATE NOCASE, x TEXT"),
            &[(3, "parent,taxid"), (4, "parent")],
            scan(4, 1, 0),
        ),
        (
            format!("{ti} COLLATE NOCASE, x TEXT"),
            &[(3, "parent,taxid"), (4, "x,parent")],
            scan(3, 1, 0),
        ),
        // a smaller index loaded first
        (
            format!("{ti} COLLATE NOCASE, x VARCHAR(300)"),
            &[(3, "parent,taxid"), (4, "parent,taxid,x")],
            scan(3, 1, 0),
        ),
        (
            format!("{ti} COLLATE NOCASE, x TEXT"),
            &[(3, "parent,taxid"), (4, "parent COLLATE foo")],
            scan(3, 1, 0),
        ),
        // a constraint `UNIQUE`, whose index this reader does not know: the table
        (
            format!("{ti} COLLATE NOCASE, UNIQUE(parent,taxid)"),
            ncbi,
            table(0, 1),
        ),
        (
            format!("{ti} COLLATE NOCASE, x TEXT NOT NULL UNIQUE"),
            ncbi,
            table(0, 1),
        ),
        // the collation SQLite does not have is of a later column
        (
            format!("{ti}, x TEXT COLLATE foo"),
            &[(3, "parent,taxid,x")],
            table(0, 1),
        ),
    ]);
}

/// The statements of a table's columns, its indexes (root page, columns) and the expected plan with
/// the places of `taxid` and `parent` in the records it reads.
type KeyedCase<'a> = (String, &'a [(i32, &'a str)], (Plan, Option<(u32, u32)>));

fn check_keyed_plans(cases: Vec<KeyedCase>) {
    for (columns, indexes, want) in cases {
        let mut schema = Schema::new();
        let mut load = |name: &str, root, text: &str| {
            let mut sql = SqlColumn::new(Enc::Utf8);
            sql.push(text.as_bytes());
            let name = Some(name.as_bytes().to_vec());
            schema
                .load_row(name, RootText(Some(root)), sql.finish(13))
                .unwrap();
        };
        let table = format!("CREATE TABLE TaxidInfo ({columns}) WITHOUT ROWID");
        load("taxidinfo", 2, &table);
        for (i, (root, on)) in indexes.iter().enumerate() {
            let (unique, on) = match on.strip_prefix("UNIQUE ") {
                Some(on) => ("UNIQUE ", on),
                None => ("", *on),
            };
            let index = format!("CREATE {unique}INDEX i{i} ON TaxidInfo({on})");
            load(&format!("i{i}"), *root, &index);
        }
        assert_eq!(schema.plan(), want.0, "{table} {indexes:?}");
        if let Some((taxid, parent)) = want.1 {
            let layout = schema.layout();
            let found = (layout.taxid, layout.parent);
            assert_eq!(
                found,
                (Col::At(taxid), Col::At(parent)),
                "{table} {indexes:?}"
            );
        }
    }
}

/// NCBI's index at root page 0 is the table to SQLite: the query seeks the taxid among the rowids,
/// or, of a table made `WITHOUT ROWID`, among the sizes of the records, and goes on from the taxid
/// of the row it finds (NCBI BLAST+ 2.17.0, line RL4 probe p5, without the taxid asked for). A row
/// that finds itself never ends there: an error here (`None`; Q-TAXROOT0=A).
#[test]
fn an_index_of_root_page_0_seeks_the_rowids_or_the_record_sizes() {
    type Case<'a> = (&'a str, &'a [(i32, Option<&'a [i32]>)]);
    let cases: [Case; 6] = [
        (
            "ipk_root0",
            &[(3, Some(&[1])), (8, Some(&[8459])), (7742, Some(&[]))],
        ),
        (
            "chain_root0",
            &[(6, Some(&[9, 300])), (9, Some(&[300])), (300, Some(&[]))],
        ),
        (
            "self_root0",
            &[(3, Some(&[])), (6, None), (8, Some(&[300]))],
        ),
        // `taxid` is not the rowid of this table with rowids
        (
            "plain_root0",
            &[(3, Some(&[6072])), (4, Some(&[6656])), (300, Some(&[]))],
        ),
        // the key on `parent` alone is sought before the index
        (
            "ponly_root0",
            &[(6, Some(&[9, 300, 400])), (300, Some(&[400]))],
        ),
        // each taxid of the table is its own child in the index read alone (probe foo2_tidx)
        (
            "foo2_tidx",
            &[(1000, Some(&[])), (7147, None), (7742, None)],
        ),
    ];
    for (case, queries) in cases {
        let data = load(&format!("idx_w_{case}.sqlite3"));
        let taxonomy = TaxonomySqlite::open(&data).unwrap();
        for &(taxid, want) in queries {
            let mut found = taxonomy.descendants(taxid).ok();
            if let Some(found) = &mut found {
                found.sort_unstable();
            }
            assert_eq!(found.as_deref(), want, "{case} {taxid}");
        }
    }
}

/// An entry of the automatic index written over the length limit fails the query that reads it,
/// the query of its parent (src/vdbe.c:2526-2527), with SQLite's error 18.
#[test]
fn an_oversized_index_entry_fails_the_query_of_its_parent() {
    let child = Child {
        key: Some(SeekKey::Text(b"x".as_slice().into())),
        out: 0,
    };
    let index = AutoIndex {
        narrow: vec![(5, 7), (9, 8)],
        wide: vec![(5, 1 << 40)],
        other: vec![(SeekKey::Int(5), child.clone())],
        failing: vec![
            (SeekKey::Int(9), TOO_BIG.to_string()),
            (SeekKey::Text(b"9".as_slice().into()), TOO_BIG.to_string()),
        ],
    };
    let (mut out, mut others) = (Vec::new(), Vec::new());
    index
        .children(&SeekKey::Int(5), &mut out, &mut others)
        .unwrap();
    assert_eq!((&out[..], &others[..]), (&[7, 1 << 40][..], &[&child][..]));
    for x in [SeekKey::Int(9), SeekKey::Text(b"9".as_slice().into())] {
        assert!(
            matches!(index.children(&x, &mut out, &mut others), Err(ReadError::Format(e)) if e == TOO_BIG),
            "{x:?}"
        );
    }
    index
        .children(&SeekKey::Int(8), &mut out, &mut others)
        .unwrap();
    assert_eq!((out.len(), others.len()), (2, 1));
}

// --- whole files made here: defaults, the record of the automatic index, the rowid of a wide
// table (fix round 1 of #2346, 2026-12-25) ---

/// The page size of the files [`taxidinfo_db`] makes.
const PS: usize = 65_536;

/// The bytes of a payload past those a test gives: the rest of its cell's local bytes and every
/// byte of the overflow page of [`taxidinfo_db`].
const FILL: u8 = b'a';

/// SQLite's varint of `v` (file format section 1.6), for values below 2^56.
fn sqlite_varint(v: u64) -> Vec<u8> {
    assert!(v < 1 << 56, "{v}");
    let mut out = vec![(v & 0x7f) as u8];
    let mut v = v >> 7;
    while v > 0 {
        out.push((v & 0x7f) as u8 | 0x80);
        v >>= 7;
    }
    out.reverse();
    out
}

/// The record of the columns `(serial type, bytes)` (file format section 2.1): its header and the
/// bytes given, and its size. A column may be given fewer bytes than its type takes when no later
/// column has bytes: the rest are [`FILL`] bytes in the file.
fn record(cols: &[(u64, &[u8])]) -> (Vec<u8>, u64) {
    let len = |t: u64| match t {
        1..=4 => t,
        5 => 6,
        6 | 7 => 8,
        12.. => (t - 12) / 2,
        _ => 0,
    };
    let types: Vec<u8> = cols.iter().flat_map(|c| sqlite_varint(c.0)).collect();
    let mut header = types.len() as u64 + 1;
    header += sqlite_varint(header).len() as u64 - 1;
    let mut bytes = sqlite_varint(header);
    bytes.extend(types);
    let (mut size, mut cut) = (header, false);
    for &(t, b) in cols {
        assert!(!cut || b.is_empty(), "bytes after a column cut short");
        bytes.extend_from_slice(b);
        size += len(t);
        cut |= (b.len() as u64) < len(t);
    }
    (bytes, size)
}

/// A table b-tree page of [`PS`] bytes whose header is at `hdr` (100 on page 1): a leaf, or an
/// interior page whose rightmost child is `right`, with `cells` from the end of the page.
fn btree_page(hdr: usize, cells: &[Vec<u8>], right: Option<u32>) -> Vec<u8> {
    let mut page = vec![0u8; PS];
    page[hdr] = if right.is_some() { 0x05 } else { 0x0d };
    let ptrs = hdr + if right.is_some() { 12 } else { 8 };
    page[hdr + 3..hdr + 5].copy_from_slice(&(cells.len() as u16).to_be_bytes());
    let mut top = PS;
    for (i, c) in cells.iter().enumerate() {
        top -= c.len();
        page[top..top + c.len()].copy_from_slice(c);
        page[ptrs + 2 * i..ptrs + 2 * i + 2].copy_from_slice(&(top as u16).to_be_bytes());
    }
    assert!(ptrs + 2 * cells.len() <= top, "cells past the page");
    // the start of the cell content area, 0 for 65,536
    page[hdr + 5..hdr + 7].copy_from_slice(&(top as u16).to_be_bytes());
    if let Some(r) = right {
        page[hdr + 8..hdr + 12].copy_from_slice(&r.to_be_bytes());
    }
    page
}

/// The table leaf cell of the row `rowid` whose record is `(bytes, size)`: its local bytes (file
/// format section 1.6: `X = U-35`, `M = ((U-12)*32/255)-23`, `K = M+((P-M)%(U-4))`, local `K`
/// when `K <= X`, else `M`) and, for a payload past them, the first overflow page `ovfl`.
fn leaf_cell(rowid: i64, (bytes, size): &(Vec<u8>, u64), ovfl: u32) -> Vec<u8> {
    let (u, p) = (PS as u64, *size);
    let (x, m) = (u - 35, (u - 12) * 32 / 255 - 23);
    let k = m + p.saturating_sub(m) % (u - 4);
    let local = match p {
        _ if p <= x => p,
        _ if k <= x => k,
        _ => m,
    };
    assert!(
        bytes.len() as u64 <= local,
        "given bytes past the cell's local bytes"
    );
    let mut cell = sqlite_varint(p);
    cell.extend(sqlite_varint(rowid as u64));
    let at = cell.len();
    cell.extend_from_slice(bytes);
    cell.resize(at + local as usize, FILL);
    if p > local {
        cell.extend(ovfl.to_be_bytes());
    }
    cell
}

/// A database in UTF-8 of pages of 65,536 bytes whose `sqlite_master` holds the table `TaxidInfo`
/// made by `sql` at root page 2 and a row of NCBI's index without a statement, which NCBI's sanity
/// check counts and the schema load makes nothing of (so the query takes the table plan), with the
/// `rows` (rowid, record; in rowid order) one to a leaf page under an interior root (the root a
/// leaf for one row). The last page is an overflow page that names itself the next page: a
/// payload past its local bytes goes on through [`FILL`] bytes up to its size, which SQLite reads
/// as any other chain (see [`payload_prefix_reads_long_and_looping_overflow_chains_as_sqlite_does`]).
fn taxidinfo_db(sql: &str, rows: &[(i64, (Vec<u8>, u64))]) -> Vec<u8> {
    taxidinfo_db_in(Enc::Utf8, sql, rows)
}

/// [`taxidinfo_db`] in the encoding `enc` (the texts of `sqlite_master` in it; those of `rows`
/// as given).
fn taxidinfo_db_in(enc: Enc, sql: &str, rows: &[(i64, (Vec<u8>, u64))]) -> Vec<u8> {
    let leaves = if rows.len() == 1 {
        0
    } else {
        rows.len() as u32
    };
    let ovfl = 3 + leaves;
    let [table, name, sql, index, index_name] =
        ["table", "TaxidInfo", sql, "index", INDEX_NAME].map(|s| encoded(enc, s));
    let text = |s: &[u8]| 2 * s.len() as u64 + 13;
    let schema = record(&[
        (text(&table), &table),
        (text(&name), &name),
        (text(&name), &name),
        (1, &[2]),
        (text(&sql), &sql),
    ]);
    let index_row = record(&[
        (text(&index), &index),
        (text(&index_name), &index_name),
        (text(&name), &name),
        (1, &[2]),
        (0, &[]),
    ]);
    let master = [leaf_cell(1, &schema, ovfl), leaf_cell(2, &index_row, ovfl)];
    let mut db = btree_page(100, &master, None);
    let cells: Vec<Vec<u8>> = rows
        .iter()
        .map(|(r, rec)| leaf_cell(*r, rec, ovfl))
        .collect();
    if leaves == 0 {
        db.extend(btree_page(0, &cells, None));
    } else {
        let keys: Vec<Vec<u8>> = rows[..rows.len() - 1]
            .iter()
            .enumerate()
            .map(|(i, (rowid, _))| {
                let mut c = (3 + i as u32).to_be_bytes().to_vec();
                c.extend(sqlite_varint(*rowid as u64));
                c
            })
            .collect();
        db.extend(btree_page(0, &keys, Some(2 + leaves)));
        for c in &cells {
            db.extend(btree_page(0, std::slice::from_ref(c), None));
        }
    }
    let mut last = vec![FILL; PS];
    last[..4].copy_from_slice(&ovfl.to_be_bytes());
    db.extend(last);
    let pages = (db.len() / PS) as u32;
    db[..16].copy_from_slice(b"SQLite format 3\0");
    // page size 65,536 (1), file format 1 and 1, no reserved bytes, the payload fractions
    db[16..24].copy_from_slice(&[0, 1, 1, 1, 0, 64, 32, 32]);
    for (at, v) in [
        (24, 1),
        (28, pages),
        (40, 1),
        (44, 4),
        (
            56,
            match enc {
                Enc::Utf8 => 1,
                Enc::Utf16Le => 2,
                Enc::Utf16Be => 3,
            },
        ),
        (92, 1),
        (96, 3_026_000),
    ] {
        db[at..at + 4].copy_from_slice(&u32::to_be_bytes(v));
    }
    db
}

/// A view `TaxidInfo` (line RL4 probe rv_view: a view of the table `T0`, which NCBI BLAST+ 2.17.0
/// reads: 3 sequences for `blastdbcmd -taxids 7742`) is refused in LOSAT's words, which are no
/// SQLite error, for every taxid that makes a query and for one the table does not hold; the file
/// opens, and a taxid of 0 or below makes no query. An approved difference:
/// `PD-LOSAT-NCBI-DEFECTS #2346` (Owner 2026-12-26 00:07 JST 「推奨通り」: Q-TAXVIEW=A).
#[test]
fn a_view_named_taxidinfo_is_refused_in_losats_words() {
    let data = load("idx_rv_view.sqlite3");
    let taxonomy = TaxonomySqlite::open(&data).expect("NCBI's sanity check passes");
    for taxid in [7742, 9606, 1, 4_242_424] {
        let error = taxonomy
            .descendants(taxid)
            .expect_err("the view is refused");
        assert!(QueryReadFailure::of(&error).is_none(), "{taxid}: {error:?}");
        assert!(
            matches!(&error, ReadError::Format(text) if text == VIEW_REFUSAL),
            "{taxid}: {error:?}"
        );
    }
    for taxid in [0, -1] {
        assert_eq!(taxonomy.descendants(taxid).unwrap(), Vec::<i32>::new());
    }
}

/// A row written before `ALTER TABLE TaxidInfo ADD COLUMN parent ...` ends its record before the
/// column, and SQLite's `OP_Column` reads the column's default there (src/vdbe.c:2641-2647): in
/// the table plan the row is a child of the default (the forms of the line's probes d_int, d_str,
/// d_real, d_hex, d_paren and, with rows of both kinds, d_half), and of nothing where the default
/// is not an integer of the taxid's value (d_textcol, d_null).
#[test]
fn a_row_that_ends_before_parent_is_a_child_of_the_default() {
    let null: (u64, &[u8]) = (0, &[]);
    for (def, default_is_7742) in [
        ("parent INTEGER DEFAULT 7742", true),
        ("parent INTEGER DEFAULT '7742'", true),
        ("parent INTEGER DEFAULT 7742.0", true),
        ("parent INTEGER DEFAULT 0x1E3E", true),
        ("parent INTEGER DEFAULT (+7742)", true),
        ("parent DEFAULT 7742", true),
        ("parent INTEGER DEFAULT 7742.5", false),
        ("parent TEXT DEFAULT 7742", false),
        ("parent INTEGER", false),
    ] {
        let sql = format!("CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, {def})");
        let db = taxidinfo_db(
            &sql,
            &[
                (10, record(&[null, (1, &[5])])),
                (9605, record(&[null, (2, &[0x1e, 0x3e])])),
                (9606, record(&[null])),
            ],
        );
        let want: &[i32] = if default_is_7742 {
            &[9605, 9606]
        } else {
            &[9605]
        };
        assert_eq!(sorted_descendants(&db, 7742).unwrap(), want, "{def}");
        assert_eq!(sorted_descendants(&db, 5).unwrap(), [10], "{def}");
    }
}

/// The table plan's walk writes each row's entry of the automatic index as SQLite's
/// `OP_MakeRecord` does ([`RecordRegister`]): an entry over 1e9 bytes fails the walk unless the
/// output register that an earlier entry of the walk left holds it (an entry of 999,997,417 bytes
/// or more leaves 1,000,001,520), and then the query that reads the entry, the query of its parent,
/// fails (src/vdbe.c:2526-2527); the other queries read their children. A rowid of 8 bytes makes
/// an entry 9 bytes longer than its row, whose payload stays within the limit (a longer one fails
/// its own first column read). The texts go on through an overflow page that names itself.
#[test]
fn an_index_entry_over_the_length_limit_fails_the_walk_or_the_query_of_its_parent() {
    let big = 1i64 << 48;
    // `parent` a text of `n` bytes, `taxid` NULL: a row of n + 7 bytes, an entry of n + 16
    let fills = |entry: u64| record(&[(2 * (entry - 16) + 13, &[]), (0, &[])]);
    // `parent` 7742, `taxid` a text of 999,999,991 bytes: a row of 1e9 bytes, an entry of 1e9 + 9
    let over = record(&[(2, &[0x1e, 0x3e]), (2 * 999_999_991 + 13, &[])]);
    assert_eq!(over.1, MAX_LENGTH);
    let small =
        |parent: u16, taxid: u16| record(&[(2, &parent.to_be_bytes()), (2, &taxid.to_be_bytes())]);
    let sql = "CREATE TABLE TaxidInfo (parent INTEGER, taxid INTEGER)";
    let too_big =
        |r: Result<Vec<i32>, ReadError>| matches!(r, Err(ReadError::Format(ref e)) if e == TOO_BIG);
    let sorted = |r: Result<Vec<i32>, ReadError>| {
        let mut ids = r.unwrap();
        ids.sort_unstable();
        ids
    };
    for (entry, written) in [
        (1_000_000_000, true),
        (999_997_417, true),
        (999_997_416, false),
    ] {
        let data = taxidinfo_db(
            sql,
            &[
                (1, small(5, 10)),
                (2, small(5, 12)),
                (3, small(7742, 20)),
                (4, small(6, 7742)),
                (big, fills(entry)),
                (big + 1, over.clone()),
            ],
        );
        assert!(fills(entry).1 <= MAX_LENGTH);
        let db = TaxonomySqlite::open(&data).unwrap();
        if written {
            assert_eq!(sorted(db.descendants(5)), [10, 12], "{entry}");
            assert!(too_big(db.descendants(7742)), "{entry}");
            // the query of 7742 as a descendant
            assert!(too_big(db.descendants(6)), "{entry}");
            assert_eq!(sorted(db.descendants(10)), [0i32; 0], "{entry}");
        } else {
            assert!(too_big(db.descendants(5)), "{entry}");
        }
    }
    // the entry over the limit first: the walk fails, and fails again at the next query
    let data = taxidinfo_db(
        sql,
        &[
            (1, small(5, 10)),
            (big, over.clone()),
            (big + 1, fills(1_000_000_000)),
        ],
    );
    let db = TaxonomySqlite::open(&data).unwrap();
    assert!(too_big(db.descendants(5)));
    assert!(too_big(db.descendants(5)));
}

/// Each value of a column as `OP_Column` reads it into the record of the automatic index
/// ([`TaxonomySqlite::key_value`]): an integer in its smallest serial type, whatever type the row
/// stores it in; a real as a real, a NaN as NULL; NULL and type 11 without data, type 10 as 10; a
/// text or a blob as it is; the default past the end of the header; the rowid as an integer.
#[test]
fn the_index_entry_holds_each_value_as_op_column_reads_it() {
    let data = load("p512.sqlite3");
    let db = TaxonomySqlite::open(&data).unwrap();
    let real = |r: f64| r.to_bits().to_be_bytes();
    let (bytes, size) = record(&[
        (6, &5i64.to_be_bytes()),
        (4, &7742i32.to_be_bytes()),
        (1, &[0xff]),
        (5, &(1i64 << 40).to_be_bytes()[2..]),
        (8, &[]),
        (9, &[]),
        (7, &real(7.5)),
        (7, &real(7742.0)),
        (7, &real(f64::NAN)),
        (0, &[]),
        (10, &[]),
        (11, &[]),
        (19, b"abc"),
        (16, &[1, 2]),
    ]);
    assert_eq!(size, bytes.len() as u64);
    let mut page = bytes;
    page.resize(512, 0);
    let pl = Payload {
        page: Arc::new(page),
        start: 0,
        size,
        local: size,
        at: None,
    };
    let mut row = db.row(pl).unwrap();
    for (i, want) in [
        (Some(5), (1, 1)),
        (Some(7742), (2, 2)),
        (Some(-1), (1, 1)),
        (Some(1 << 40), (5, 6)),
        (Some(0), (8, 0)),
        (Some(1), (9, 0)),
        (None, (7, 8)),
        (Some(7742), (7, 8)),
        (None, (0, 0)),
        (None, (0, 0)),
        (None, (10, 0)),
        (None, (0, 0)),
        (None, (19, 3)),
        (None, (16, 2)),
    ]
    .into_iter()
    .enumerate()
    {
        let got = db.key_value(&mut row, Col::At(i as u32), Dflt::Null, 1);
        assert_eq!(got.unwrap(), want, "column {i}");
    }
    for (default, want) in [
        (Dflt::Null, (None, (0, 0))),
        (Dflt::Int(7742), (Some(7742), (2, 2))),
        (Dflt::Real(2.0), (Some(2), (7, 8))),
        (Dflt::Text(3), (None, (19, 3))),
        (Dflt::Blob(2), (None, (16, 2))),
    ] {
        let got = db.key_value(&mut row, Col::At(14), default, 1);
        assert_eq!(got.unwrap(), want, "{default:?}");
    }
    let got = db.key_value(&mut row, Col::Rowid, Dflt::Null, 1 << 48);
    assert_eq!(got.unwrap(), (Some(1 << 48), (6, 8)));
    let got = db.key_value(&mut row, Col::Missing, Dflt::Int(5), 1);
    assert_eq!(got.unwrap(), (None, (0, 0)));
}

/// The `INTEGER PRIMARY KEY` of a wide table among the columns of the automatic index is the
/// rowid, which SQLite takes with `OP_Rowid` (src/expr.c:3229-3241), so a row's header is parsed
/// only up to the column before it when it is the last: a serial type there that gives the column
/// 100 bytes the record does not hold is never seen, in SQLite as here. Where the column is not
/// the rowid, its read fails the query ("\[11\] database disk image is malformed").
#[test]
fn the_rowid_column_of_a_wide_table_is_not_read_from_the_record() {
    let first: String = (0..63).map(|i| format!("c{i}, ")).collect();
    let mut cols: Vec<(u64, &[u8])> = vec![(0, &[]); 63];
    cols.extend([(1, &[5u8][..]), (1, &[10u8][..]), (2 * 100 + 13, &[][..])]);
    let (bytes, _) = record(&cols);
    let row = (bytes.clone(), bytes.len() as u64);
    for (k, rowid) in [
        ("k INTEGER PRIMARY KEY", true),
        ("k INT PRIMARY KEY", false),
        ("k INTEGER", false),
    ] {
        let sql = format!("CREATE TABLE TaxidInfo ({first}parent INTEGER, taxid INTEGER, {k})");
        let data = taxidinfo_db(&sql, &[(7, row.clone())]);
        let got = sorted_descendants(&data, 5);
        if rowid {
            assert_eq!(got.unwrap(), [10], "{k}");
        } else {
            assert!(
                matches!(got, Err(ReadError::Format(ref e)) if e.starts_with(CORRUPT)),
                "{k}: {got:?}"
            );
        }
    }
}

/// A value of a row's record in the files [`taxidinfo_db`] makes: its serial type and bytes.
type Cell = (u64, Vec<u8>);

/// The file of the table `TaxidInfo (k INTEGER PRIMARY KEY, taxid <taxid>, parent <parent>)` in
/// `enc` whose rows, by rowid from 1, hold the `(taxid, parent)` given, as given.
fn pairs_db(enc: Enc, taxid: &str, parent: &str, rows: &[(Cell, Cell)]) -> Vec<u8> {
    let sql =
        format!("CREATE TABLE TaxidInfo (k INTEGER PRIMARY KEY, taxid {taxid}, parent {parent})");
    let rows: Vec<(i64, (Vec<u8>, u64))> = rows
        .iter()
        .enumerate()
        .map(|(i, (t, p))| (i as i64 + 1, record(&[(0, &[]), (t.0, &t.1), (p.0, &p.1)])))
        .collect();
    taxidinfo_db_in(enc, &sql, &rows)
}

fn int_cell(i: i64) -> Cell {
    (6, i.to_be_bytes().to_vec())
}

fn real_cell(r: f64) -> Cell {
    (7, r.to_bits().to_be_bytes().to_vec())
}

fn text_cell(b: &[u8]) -> Cell {
    (2 * b.len() as u64 + 13, b.to_vec())
}

fn blob_cell(b: &[u8]) -> Cell {
    (2 * b.len() as u64 + 12, b.to_vec())
}

/// Under the table plan a `taxid` of any value is a child as SQLite 3.26.0 reads it (fix (1) of
/// Q-TAXCOLS, fix round 1 of #2346; probe t_text: NCBI reads a `taxid TEXT` table as the intact
/// file). The query seeks the children of a result by the key the result makes under the affinity
/// of `parent` (src/wherecode.c:744-757): under `INTEGER` a text that is all a number is that
/// number ('9.605e3' seeks 9605, '1e3' 1000), not under `TEXT` or none; a real, a text that is
/// not a number and a blob seek themselves (equal to a parent of their value, a real by value, a
/// text or a blob by its bytes); a NULL seeks nothing, nor is a NULL parent sought. NCBI reads
/// each result by `sqlite3_column_int` (src/vdbemem.c:548-566): the integer a text or a blob
/// starts with ('9.605e3' gives 9, '7229abc' 7229, a NULL 0), a real's `doubleToInt64`, an
/// integer's low 32 bits; each result once.
#[test]
fn a_taxid_of_any_value_is_a_child_as_sqlite_reads_it() {
    let (int, real, text, blob) = (int_cell, real_cell, text_cell, blob_cell);
    let null: Cell = (0, Vec::new());
    let rows = [
        (text(b"9606"), int(7742)),
        (text(b"9605"), int(9606)),
        (text(b"9.605e3"), int(7742)),
        (int(100), int(9605)),
        (real(7227.5), int(7742)),
        (int(200), real(7227.5)),
        (blob(b"7228"), int(7742)),
        (int(300), int(7228)),
        (int(301), blob(b"7228")),
        (null.clone(), int(7742)),
        (int(400), null.clone()),
        (text(b"1e3"), int(7742)),
        (int(1000), int(7742)),
        (int(500), int(1000)),
        (text(b"7229abc"), int(7742)),
        (int(600), int(7229)),
        (int(601), text(b"7229abc")),
        (int(800), text(b"7742")),
        (real(3e9), int(7742)),
        (int(700), int(3_000_000_000)),
        (int(9606), int(7742)),
    ];
    let low = 3_000_000_000i64 as i32;
    for (parent, want) in [
        (
            "INTEGER",
            &[
                low, 0, 1, 9, 100, 200, 301, 500, 601, 700, 1000, 7227, 7228, 7229, 9605, 9606,
            ][..],
        ),
        (
            "TEXT",
            &[
                low, 0, 1, 9, 200, 301, 500, 601, 700, 1000, 7227, 7228, 7229, 9605, 9606,
            ][..],
        ),
        (
            "",
            &[
                low, 0, 1, 9, 200, 301, 500, 601, 700, 1000, 7227, 7228, 7229, 9605, 9606,
            ][..],
        ),
    ] {
        let data = pairs_db(Enc::Utf8, "TEXT", parent, &rows);
        assert_eq!(sorted_descendants(&data, 7742).unwrap(), want, "{parent:?}");
    }
    // An integer of a `REAL` column `taxid` is read as a real (`OP_RealAffinity`): 2^53 + 1 is
    // 2^53, whose low 32 bits are 0, and seeks 2^53.
    let rows = [(int((1 << 53) + 1), int(7742)), (int(5), int(1 << 53))];
    for (taxid, want) in [("REAL", &[0, 5][..]), ("INTEGER", &[1][..])] {
        let data = pairs_db(Enc::Utf8, taxid, "INTEGER", &rows);
        assert_eq!(sorted_descendants(&data, 7742).unwrap(), want, "{taxid}");
    }
}

/// In a database in UTF-16 SQLite reads a text as a number by the low bytes of its units up to
/// the first unit whose high byte is not 0, and such a unit makes it not a number to
/// `sqlite3AtoF` (src/util.c): '96\u{100}5' gives NCBI 96 and seeks itself; ' 97 ' is 97.
#[test]
fn a_text_taxid_in_utf16_reads_its_units() {
    for enc in [Enc::Utf16Le, Enc::Utf16Be] {
        let text = |s: &str| text_cell(&encoded(enc, s));
        let rows = [
            (text("9606"), int_cell(7742)),
            (int_cell(100), int_cell(9606)),
            (text("96\u{100}5"), int_cell(7742)),
            (int_cell(200), int_cell(96)),
            (text(" 97 "), int_cell(7742)),
            (int_cell(300), int_cell(97)),
        ];
        let data = pairs_db(enc, "TEXT", "INTEGER", &rows);
        assert_eq!(
            sorted_descendants(&data, 7742).unwrap(),
            [96, 97, 100, 300, 9606],
            "{enc:?}"
        );
    }
    // A text of an odd number of bytes: in little-endian the last byte is no unit ('96' seeks 96);
    // in big-endian it is the high byte of a unit whose low byte is the 0 that SQLite puts after
    // the text: a 0 makes it '96\0', not a number, which gives NCBI 96 and seeks itself, and
    // another byte is a unit past U+00FF.
    for (enc, odd, want) in [
        (Enc::Utf16Le, &[b'9', 0, b'6', 0, 0][..], &[96, 200][..]),
        (Enc::Utf16Be, &[0, b'9', 0, b'6', 0][..], &[96][..]),
        (Enc::Utf16Be, &[0, b'9', 0, b'6', 1][..], &[96][..]),
    ] {
        let rows = [
            (text_cell(odd), int_cell(7742)),
            (int_cell(200), int_cell(96)),
        ];
        let data = pairs_db(enc, "TEXT", "INTEGER", &rows);
        assert_eq!(
            sorted_descendants(&data, 7742).unwrap(),
            want,
            "{enc:?} {odd:?}"
        );
    }
}
