//! Tests of the LMDB port: the failures makeblastdb reaches and some invariants of the page
//! code. The byte-for-byte tests against makeblastdb's files are in
//! `LOSAT/core/src/writedb/lmdb_tests.rs`.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use super::page::*;
use super::*;

/// makeblastdb's platform of the expected sizes (Linux x86-64: pages of 4096 bytes, the file not
/// grown to the map), whatever platform the tests run on.
const LINUX: LmdbPlatform = LmdbPlatform::LINUX_X86_64;

/// A file path of this test run, removed (with its directory) when the value is dropped.
struct TempFile(PathBuf);

impl TempFile {
    fn new(label: &str) -> Self {
        static COUNTER: AtomicU32 = AtomicU32::new(0);
        let dir = crate::utils::test_dir::temp_dir().join(format!(
            "losat-mdb-{label}-{}-{}",
            crate::utils::test_dir::process_id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir.join("db.pdb"))
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(self.0.parent().unwrap());
    }
}

#[test]
fn a_new_environment_is_two_meta_pages() {
    let f = TempFile::new("meta");
    let env = Env::create(&f.0, 700_000_000, &LINUX).unwrap();
    env.close().unwrap();
    let b = std::fs::read(&f.0).unwrap();
    assert_eq!(b.len(), 8192);
    for (i, p) in b.chunks(4096).enumerate() {
        assert_eq!(pgno(p), i as u64);
        assert_eq!(flags(p), P_META);
        assert_eq!(get_u32(p, 16), MDB_MAGIC);
        assert_eq!(get_u64(p, 32), 700_000_000);
        // FREE_DBI: md_pad = psize, md_flags = MDB_NOSUBDIR | MDB_INTEGERKEY.
        assert_eq!(get_u32(p, 40), 4096);
        assert_eq!(get_u16(p, 44), 0x4008);
        assert_eq!(get_u64(p, 40 + 40), P_INVALID);
        assert_eq!(get_u64(p, 88 + 40), P_INVALID);
        assert_eq!(get_u64(p, 136), 1);
        assert_eq!(get_u64(p, 144), 0);
    }
}

// makeblastdb stops with "mdb_put: MDB_BAD_VALSIZE: Unsupported size of key/DB name/data, or
// wrong DUPFIXED size" on a key of 512 bytes or more (survey A, f6d509-f6d600).
#[test]
fn keys_over_511_bytes_fail_as_in_makeblastdb() {
    let f = TempFile::new("valsize");
    let mut env = Env::create(&f.0, 700_000_000, &LINUX).unwrap();
    env.txn_begin().unwrap();
    let dbi = env
        .dbi_open("acc2oid", MDB_CREATE | MDB_DUPSORT | MDB_DUPFIXED)
        .unwrap();
    assert!(env
        .put(dbi, &[b'k'; 511], &0u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap());
    let e = env
        .put(dbi, &[b'k'; 512], &0u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap_err();
    assert_eq!(e.code(), Some(MDB_BAD_VALSIZE));
    assert_eq!(
        e.to_string(),
        "mdb_put: MDB_BAD_VALSIZE: Unsupported size of key/DB name/data, or wrong DUPFIXED size"
    );
    assert!(env
        .put(dbi, b"", &0u32.to_le_bytes(), MDB_APPENDDUP)
        .is_err());
}

// `mdb_page_alloc` fails with MDB_MAP_FULL when the page number plus `num` is at least `me_maxpg`
// (mdb.c:2290-2294).
#[test]
fn a_full_map_fails_where_lmdb_fails() {
    let f = TempFile::new("mapfull");
    // 5 pages: the metas (0, 1), the main leaf (2), volinfo's leaf (3); page 4 is refused.
    let mut env = Env::create(&f.0, 5 * 4096, &LINUX).unwrap();
    env.txn_begin().unwrap();
    let volinfo = env
        .dbi_open("volinfo", MDB_CREATE | MDB_INTEGERKEY)
        .unwrap();
    let volname = env
        .dbi_open("volname", MDB_CREATE | MDB_INTEGERKEY)
        .unwrap();
    assert!(env
        .put(volinfo, &0u32.to_le_bytes(), &1i32.to_le_bytes(), 0)
        .unwrap());
    let e = env.put(volname, &0u32.to_le_bytes(), b"db", 0).unwrap_err();
    assert_eq!(e.code(), Some(MDB_MAP_FULL));
    env.txn_abort();
    // A larger map (`mdb_env_set_mapsize` between transactions) lets the same puts through.
    env.set_mapsize(6 * 4096).unwrap();
    env.txn_begin().unwrap();
    let volinfo = env
        .dbi_open("volinfo", MDB_CREATE | MDB_INTEGERKEY)
        .unwrap();
    let volname = env
        .dbi_open("volname", MDB_CREATE | MDB_INTEGERKEY)
        .unwrap();
    assert!(env
        .put(volinfo, &0u32.to_le_bytes(), &1i32.to_le_bytes(), 0)
        .unwrap());
    assert!(env.put(volname, &0u32.to_le_bytes(), b"db", 0).unwrap());
    // A put of an existing key of a database without dups replaces its data.
    assert!(env.put(volname, &0u32.to_le_bytes(), b"dx", 0).unwrap());
    env.txn_commit().unwrap();
    env.close().unwrap();
    assert_eq!(std::fs::metadata(&f.0).unwrap().len(), 5 * 4096);
}

// A dup that exists already: MDB_APPENDDUP returns MDB_KEYEXIST (mdb.c:6745-6746), which
// lmdb::dbi_put hands back as `false` (and CWriteDB_LMDB turns into "acc2oid error for id").
#[test]
fn an_existing_dup_is_keyexist() {
    let f = TempFile::new("keyexist");
    let mut env = Env::create(&f.0, 700_000_000, &LINUX).unwrap();
    env.txn_begin().unwrap();
    let dbi = env
        .dbi_open("acc2oid", MDB_CREATE | MDB_DUPSORT | MDB_DUPFIXED)
        .unwrap();
    assert!(env
        .put(dbi, b"XP_1", &5u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap());
    assert!(!env
        .put(dbi, b"XP_1", &5u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap());
    assert!(env
        .put(dbi, b"XP_1", &6u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap());
    assert!(!env
        .put(dbi, b"XP_1", &6u32.to_le_bytes(), MDB_APPENDDUP)
        .unwrap());
}

#[test]
fn integer_keys_order_as_unsigned_numbers() {
    let c = Cmp::Int;
    assert!(c.cmp(&1u32.to_le_bytes(), &256u32.to_le_bytes()) < 0);
    assert!(c.cmp(&65_536u32.to_le_bytes(), &65_535u32.to_le_bytes()) > 0);
    assert_eq!(c.cmp(&7u64.to_le_bytes(), &7u64.to_le_bytes()), 0);
    assert!(c.cmp(&(u64::MAX).to_le_bytes(), &1u64.to_le_bytes()) > 0);
    let m = Cmp::Memn;
    assert!(m.cmp(b"AB", b"ABC") < 0);
    assert!(m.cmp(b"AC", b"ABC") > 0);
    assert!(m.cmp(&[0xFF], b"A") > 0);
}

// mdb_page_copy copies [0, align8(lower)) and [floor8(upper), psize): the destination keeps
// its bytes in between (the stale gap of a copied page).
#[test]
fn page_copy_keeps_the_middle_of_the_destination() {
    let psize = 4096;
    let mut src = vec![0xAAu8; psize];
    set_flags(&mut src, P_LEAF);
    set_lower(&mut src, 22);
    set_upper(&mut src, 4001);
    let mut dst = vec![0x55u8; psize];
    Env::page_copy(&mut dst, &src, psize);
    assert!(dst[..24].iter().skip(16).all(|&b| b == 0xAA));
    assert!(dst[24..4000].iter().all(|&b| b == 0x55));
    assert!(dst[4000..].iter().all(|&b| b == 0xAA));
    // A LEAF2 page (or a gap under 8 bytes) is copied up to `psize` less the gap rounded down to a
    // multiple of 8.
    set_flags(&mut src, P_LEAF | P_LEAF2);
    let mut dst = vec![0x55u8; psize];
    Env::page_copy(&mut dst, &src, psize);
    let unused = (4001 - 22) & !7;
    assert!(dst[..psize - unused].iter().skip(16).all(|&b| b == 0xAA));
    assert!(dst[psize - unused..].iter().all(|&b| b == 0x55));
}

// LMDB takes the operating system's page size up to MAX_PAGESIZE (mdb.c:4400-4402): a 64 KiB
// page (arm64, powerpc64) gives pages of 32768 bytes.
#[test]
fn the_page_size_is_the_os_page_size_up_to_32768() {
    for (os, psize) in [(4096, 4096), (16384, 16384), (65536, 32768)] {
        let f = TempFile::new("psize");
        let platform = LmdbPlatform {
            os_page_size: os,
            ..LINUX
        };
        let env = Env::create(&f.0, 700_000_000, &platform).unwrap();
        assert_eq!(env.psize(), psize);
        env.close().unwrap();
        let b = std::fs::read(&f.0).unwrap();
        assert_eq!(b.len(), 2 * psize);
        assert_eq!(get_u32(&b[psize..], 40), psize as u32);
    }
}

// On Windows LMDB sets the length of the data file to the map size each time it maps the file
// (mdb.c:3979-4003): at the open and at every `mdb_env_set_mapsize`. The pages are those of
// Linux; only the length differs (not checked against a makeblastdb.exe).
#[test]
fn on_windows_the_file_is_as_long_as_the_map() {
    let windows = LmdbPlatform {
        file_length_is_map_size: true,
        ..LINUX
    };
    let (fw, fl) = (TempFile::new("winmap"), TempFile::new("linmap"));
    for (f, platform) in [(&fw, windows), (&fl, LINUX)] {
        let mut env = Env::create(&f.0, 500_000, &platform).unwrap();
        env.txn_begin().unwrap();
        let volinfo = env
            .dbi_open("volinfo", MDB_CREATE | MDB_INTEGERKEY)
            .unwrap();
        assert!(env
            .put(volinfo, &0u32.to_le_bytes(), &1i32.to_le_bytes(), 0)
            .unwrap());
        env.txn_commit().unwrap();
        env.set_mapsize(600_000).unwrap();
        env.close().unwrap();
    }
    let (w, l) = (std::fs::read(&fw.0).unwrap(), std::fs::read(&fl.0).unwrap());
    assert_eq!(w.len(), 600_000);
    assert_eq!(&w[..l.len()], &l[..]);
    assert!(w[l.len()..].iter().all(|&b| b == 0));
}

// A map size that the platform's `size_t` cannot hold (a 32-bit platform) is refused as the map
// of that size would be (ENOMEM), at the open and at `mdb_env_set_mapsize`, instead of being
// cut to 32 bits by NCBI's `Uint8` -> `size_t` conversion.
#[test]
fn a_map_larger_than_size_t_is_refused() {
    let small = LmdbPlatform {
        max_map_size: u64::from(u32::MAX),
        ..LINUX
    };
    let f = TempFile::new("bigmap");
    let Err(e) = Env::create(&f.0, 1 << 32, &small) else {
        panic!("a map of 4 GiB on a 32-bit platform");
    };
    assert_eq!(e.to_string(), "mdb_env_open: Cannot allocate memory");
    let mut env = Env::create(&f.0, u64::from(u32::MAX), &small).unwrap();
    let e = env.set_mapsize(1 << 33).unwrap_err();
    assert_eq!(e.to_string(), "mdb_env_set_mapsize: Cannot allocate memory");
    env.close().unwrap();
    // A 64-bit `size_t` holds it; the size is kept in full (no cut to 32 bits).
    let mut env = Env::create(&f.0, 1 << 32, &LINUX).unwrap();
    env.set_mapsize(5 << 32).unwrap();
    assert_eq!(env.mapsize(), 5 << 32);
    env.close().unwrap();
    let b = std::fs::read(&f.0).unwrap();
    assert_eq!(get_u64(&b, 32), 1 << 32);
}

// The lock file `NAME.pdb-lock` of makeblastdb 2.17.0 (probes of 2026-11-11, the official Linux
// x64 release): created with the environment, 8192 bytes of a lock region no transaction has
// used, removed by the destructor of the writer; left when `mdb_env_open` fails after it made
// the lock file (the data file that cannot be created: the writer's constructor does not finish,
// so its destructor does not run).
#[cfg(unix)]
#[test]
fn the_lock_file_lives_as_long_as_the_environment() {
    use std::os::unix::fs::PermissionsExt;
    let f = TempFile::new("lock");
    let lock = f.0.parent().unwrap().join("db.pdb-lock");
    let env = Env::create(&f.0, 700_000_000, &LINUX).unwrap();
    let bytes = std::fs::read(&lock).unwrap();
    assert_eq!(bytes.len(), 8192);
    // magic, format; the kind of the read mutex (0x18) and of the write mutex (0x50).
    let mut expected = vec![0u8; 8192];
    expected[..8].copy_from_slice(&[0xDE, 0xC0, 0xEF, 0xBE, 0x01, 0x00, 0x01, 0x00]);
    expected[0x18] = 0x90;
    expected[0x50] = 0x90;
    assert_eq!(bytes, expected);
    // The mode of the data file (0664 without the umask's bits).
    let mode = |path: &Path| std::fs::metadata(path).unwrap().permissions().mode() & 0o777;
    assert_eq!(mode(&lock), mode(&f.0));
    env.close().unwrap();
    assert!(!lock.exists() && f.0.exists());
    // An environment that is dropped (a build that ends with an error) takes the file with it.
    let env = Env::create(&f.0, 700_000_000, &LINUX).unwrap();
    assert!(lock.exists());
    drop(env);
    assert!(!lock.exists());
}

#[cfg(unix)]
fn os_code(e: &LmdbError) -> Option<i32> {
    match e {
        LmdbError::Io { source, .. } => source.raw_os_error(),
        _ => None,
    }
}

#[cfg(unix)]
#[test]
fn a_lock_file_stays_when_the_data_file_cannot_be_created() {
    let f = TempFile::new("lockstays");
    let lock = f.0.parent().unwrap().join("db.pdb-lock");
    // A directory with a directory that cannot be read at the data file's name: `open` says
    // `EISDIR` after the lock file exists.
    std::fs::create_dir_all(f.0.join("inner")).unwrap();
    let Err(e) = Env::create(&f.0, 700_000_000, &LINUX) else {
        panic!("a directory at the data file's name");
    };
    assert_eq!(os_code(&e), Some(21), "{e}");
    assert_eq!(std::fs::metadata(&lock).unwrap().len(), 8192);
    // A directory at the lock file's name stops the open before the data file is made.
    std::fs::remove_dir_all(&f.0).unwrap();
    std::fs::remove_file(&lock).unwrap();
    std::fs::create_dir(&lock).unwrap();
    let Err(e) = Env::create(&f.0, 700_000_000, &LINUX) else {
        panic!("a directory at the lock file's name");
    };
    assert_eq!(os_code(&e), Some(21), "{e}");
    assert!(!f.0.exists());
}

// `mdb_env_open` that fails after the data file exists (here: the first write of the file's
// header, on a device that is always full) is the constructor of the writer that did not finish:
// makeblastdb 2.17.0 leaves the lock file (probe of 2026-11-12: a full tmpfs, exit status 2,
// `NAME.ptf-lock` of 8192 bytes left). The data file is a link to `/dev/full`.
#[cfg(target_os = "linux")]
#[test]
fn a_lock_file_stays_when_the_data_file_cannot_be_written() {
    if !Path::new("/dev/full").exists() {
        eprintln!("skipped (no /dev/full)");
        return;
    }
    let f = TempFile::new("lockfull");
    let lock = f.0.parent().unwrap().join("db.pdb-lock");
    std::os::unix::fs::symlink("/dev/full", &f.0).unwrap();
    let Err(e) = Env::create(&f.0, 700_000_000, &LINUX) else {
        panic!("a data file on a full device");
    };
    assert_eq!(os_code(&e), Some(28), "{e}");
    assert_eq!(std::fs::metadata(&lock).unwrap().len(), 8192);
}
