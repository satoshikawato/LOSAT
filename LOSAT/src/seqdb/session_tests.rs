// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:104-134
// Tests of LOSAT's optional descriptor lifetime. No assumptions about the global
// counters, which can be updated concurrently by unrelated tests.
use super::{with_database_cache, VolumeCache};
use crate::utils::test_dir::TempDir;
use std::fs;
use std::sync::Arc;

#[test]
fn reused_on_worker_and_released_after_scope() {
    let dir = TempDir::unique("session-handle");
    let path = dir.join("sample.psq");
    fs::write(&path, b"abc").unwrap();
    let (cache, first) = with_database_cache(true, || {
        let cache = VolumeCache::current();
        let first = cache.open(&path).unwrap();
        let next = std::thread::scope(|scope| {
            scope.spawn(|| cache.open(&path).unwrap()).join().unwrap()
        });
        assert!(Arc::ptr_eq(&first.file, &next.file));
        with_database_cache(false, || {
            let fresh = VolumeCache::current().open(&path).unwrap();
            assert!(!Arc::ptr_eq(&first.file, &fresh.file));
        });
        let again = VolumeCache::current().open(&path).unwrap();
        assert!(Arc::ptr_eq(&first.file, &again.file));
        (cache, first)
    });
    assert_eq!(Arc::strong_count(&first.file), 1);
    let next = cache.open(&path).unwrap();
    assert!(!Arc::ptr_eq(&first.file, &next.file));
}

#[test]
fn replaced_and_removed_paths_do_not_reuse_old_handles() {
    let dir = TempDir::unique("session-replaced");
    let path = dir.join("sample.nsq");
    let other = dir.join("other.nsq");
    fs::write(&path, b"abc").unwrap();
    fs::write(&other, b"def").unwrap();
    with_database_cache(true, || {
        let cache = VolumeCache::current();
        let prior = cache.open(&path).unwrap();
        fs::rename(other, &path).unwrap();
        let fresh = cache.open(&path).unwrap();
        assert!(!Arc::ptr_eq(&prior.file, &fresh.file));
        assert_eq!(fresh.read_all().unwrap(), b"def");
        fs::remove_file(&path).unwrap();
        assert!(cache.open(&path).is_err());
    });
}

#[test]
fn repeated_distinct_volume_files_evict_old_descriptors() {
    let dir = TempDir::unique("session-bounded");
    with_database_cache(true, || {
        let cache = VolumeCache::current();
        let first = dir.join("sample.0.pin");
        fs::write(&first, b"abc").unwrap();
        let prior = cache.open(&first).unwrap();
        for i in 1..=32 {
            let path = dir.join(format!("sample.{i}.pin"));
            fs::write(&path, b"abc").unwrap();
            cache.open(&path).unwrap();
        }
        assert_eq!(Arc::strong_count(&prior.file), 1);
    });
}
