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
    // A file of the same size and modification time in its place, as an archive unpacks it.
    let time = std::fs::metadata(&there).unwrap().modified().unwrap();
    let other = dir.join("other");
    std::fs::write(&other, b"FOUR").unwrap();
    let handle = std::fs::File::options().write(true).open(&other).unwrap();
    handle.set_modified(time).unwrap();
    drop(handle);
    std::fs::rename(&other, &there).unwrap();
    assert_eq!(files.changed(), cfg!(unix), "another file by its number");
    std::fs::remove_file(&there).unwrap();
    assert!(files.changed(), "the file is gone");
}

// A file replaced between two looks at it (its look-up and its opening, say), whose first file then comes back: what was
// read is not what is there.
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
