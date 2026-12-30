//! The record of a session's files (`utils::files_read`) with files of its own.

use super::*;
use crate::utils::mapped_file::regular_file_len;
use crate::utils::test_dir::TempDir;

/// What `work` records in a record of its own, which the thread drops after it.
fn recorded(work: impl FnOnce()) -> Arc<FilesRead> {
    let files = Arc::new(FilesRead::default());
    let _run = enter(Some(files.clone()));
    work();
    files
}

#[test]
fn a_file_changed_gone_or_new_is_a_change() {
    let dir = TempDir::unique("files-read");
    let [there, missing] = ["there", "missing"].map(|name| dir.join(name));
    std::fs::write(&there, b"four").unwrap();
    let look = || {
        recorded(|| {
            assert_eq!(regular_file_len(&there).unwrap(), Some(4));
            assert!(regular_file_len(&missing).is_err());
        })
    };
    let files = look();
    assert_eq!(files.names()[..2], [[there.clone()], [missing.clone()]]);
    assert!(!files.changed());
    std::fs::write(&missing, b"").unwrap();
    assert!(files.changed(), "a file is where none was");
    std::fs::remove_file(&missing).unwrap();
    assert!(!files.changed());
    std::fs::write(&there, b"longer").unwrap();
    assert!(files.changed(), "the file is longer");
    std::fs::write(&there, b"four").unwrap();
    let files = look();
    // A file of the same size and modification time in its place, as an archive unpacks it. NTFS
    // may give it the creation time of the one that it replaces, or not: nothing to assert there.
    let time = std::fs::metadata(&there).unwrap().modified().unwrap();
    let other = dir.join("other");
    std::fs::write(&other, b"FOUR").unwrap();
    let handle = std::fs::File::options().write(true).open(&other).unwrap();
    handle.set_modified(time).unwrap();
    drop(handle);
    std::fs::rename(&other, &there).unwrap();
    if !cfg!(windows) {
        assert_eq!(files.changed(), cfg!(unix), "another file by its number");
    }
    std::fs::remove_file(&there).unwrap();
    assert!(files.changed(), "the file is gone");
}

// A file replaced between two looks at it (its look-up and its opening, say), whose first file then
// comes back: what was read is not what is there.
#[test]
fn a_name_with_two_answers_stays_changed() {
    let dir = TempDir::unique("files-read-twice");
    let [name, first] = ["name", "first"].map(|name| dir.join(name));
    std::fs::write(&name, b"one").unwrap();
    let files = recorded(|| {
        regular_file_len(&name).unwrap();
        std::fs::rename(&name, &first).unwrap();
        std::fs::write(&name, b"second").unwrap();
        regular_file_len(&name).unwrap();
        std::fs::remove_file(&name).unwrap();
        std::fs::rename(&first, &name).unwrap();
    });
    assert!(files.changed());
    files.forget();
    assert!(!files.changed());
}

#[test]
fn a_thread_records_only_while_it_runs_the_call() {
    let dir = TempDir::unique("files-read-thread");
    let name = dir.join("name");
    let files = recorded(|| {
        let _other = enter(None);
        let _ = regular_file_len(&name);
    });
    let _ = regular_file_len(&name);
    assert_eq!(files.names(), [const { Vec::<PathBuf>::new() }; 3]);
    let files = recorded(|| {
        drop(enter(None));
        let _ = regular_file_len(&name);
    });
    assert_eq!(files.names()[1], [name]);
}

// A worker of a search's pool may be the first that reads a file (a volume's headers, say).
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn the_workers_of_a_search_s_pool_record_for_its_run() {
    let dir = TempDir::unique("files-read-pool");
    let name = |worker: usize| dir.join(worker.to_string());
    let look = || {
        crate::utils::threading::with_search_pool(3, "test", |search| {
            search.install(|| {
                rayon::broadcast(|worker| {
                    let _ = regular_file_len(&name(worker.index()));
                })
            });
            Ok(())
        })
        .unwrap();
    };
    let files = recorded(look);
    look();
    let [_, mut missing, _] = files.names();
    missing.sort();
    assert_eq!(missing, [name(0), name(1), name(2)]);
}

#[test]
fn the_search_path_is_that_of_the_first_look_up() {
    let read = |dir: &str| (PathBuf::from(dir), Some(OsString::from(dir)));
    let files = recorded(|| {
        assert_eq!(search_environment(|| read("a")), read("a"));
        assert_eq!(search_environment(|| read("b")), read("a"));
    });
    files.forget();
    let _run = enter(Some(files));
    assert_eq!(search_environment(|| read("b")), read("a"));
    let _alone = enter(None);
    assert_eq!(search_environment(|| read("b")), read("b"));
}

/// A refusal changes the record of the thread's own run, whatever the files are, until that record
/// is forgotten; the error stays the system's.
#[test]
fn a_file_that_the_system_refuses_is_a_change() {
    let refuse = || {
        let error = failed(io::Error::new(io::ErrorKind::PermissionDenied, "refused"));
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert_eq!(error.to_string(), "refused");
    };
    let other = recorded(|| ());
    let files = recorded(refuse);
    refuse();
    assert!(files.changed() && !other.changed());
    assert!(files.names().iter().all(Vec::is_empty));
    files.forget();
    assert!(!files.changed());
}
