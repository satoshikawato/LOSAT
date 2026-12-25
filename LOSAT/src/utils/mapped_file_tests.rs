use super::*;

#[test]
fn a_mapped_file_has_the_files_bytes_and_aligned_views() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-mapped-file-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("words.bin");
    let words: Vec<i32> = (0..70).map(|i| i * 3 - 7).collect();
    let bytes: Vec<u8> = words.iter().flat_map(|w| w.to_ne_bytes()).collect();
    std::fs::write(&path, &bytes).unwrap();
    let mapped = MappedFile::open(&path).unwrap();
    assert_eq!(mapped.bytes(), &bytes[..]);
    assert_eq!(mapped.len(), 280);
    assert_eq!(mapped.i32s(8, 3).unwrap(), &words[2..5]);
    assert!(mapped.i32s(2, 1).is_none());
    assert!(mapped.i32s(276, 2).is_none());
    let rows = mapped.rows::<28>(0, 2).unwrap();
    assert_eq!(rows[1][0], words[28]);
    assert!(mapped.rows::<28>(0, 3).is_none());
    let empty = dir.join("empty.bin");
    std::fs::write(&empty, b"").unwrap();
    assert_eq!(MappedFile::open(&empty).unwrap().len(), 0);
    assert!(MappedFile::open(&dir.join("missing")).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5748-5756
/// Line RL4 item rps-files-not-regular (review 1 of docs-refusals-unreadable-rps-files, F2): a
/// path that is not a regular file is refused before it is opened, as NCBI's `CMemoryFile`
/// refuses it (`CFile::GetLength`): a directory of 0 bytes, which mapped as an empty file, a FIFO,
/// whose `open` waited for a writer, and a directory; a link to a regular file is that file.
#[cfg(unix)]
#[test]
fn a_path_that_is_not_a_regular_file_is_refused_before_it_is_opened() {
    let dir = crate::utils::test_dir::TempDir::unique("mapped-file-not-regular");
    let empty_dir = dir.join("empty-dir.loo");
    if crate::utils::test_dir::link_a_directory_of_0_bytes(&empty_dir) {
        assert!(MappedFile::open(&empty_dir).is_err());
    }
    let fifo = dir.join("fifo.loo");
    rustix::fs::mkfifoat(
        rustix::fs::CWD,
        &fifo,
        rustix::fs::Mode::RUSR | rustix::fs::Mode::WUSR,
    )
    .unwrap();
    assert!(MappedFile::open(&fifo).is_err());
    let sub = dir.join("dir.loo");
    std::fs::create_dir(&sub).unwrap();
    assert!(MappedFile::open(&sub).is_err());
    let file = dir.join("words.bin");
    std::fs::write(&file, [1u8, 2, 3, 4]).unwrap();
    let link = dir.join("link.loo");
    std::os::unix::fs::symlink(&file, &link).unwrap();
    assert_eq!(MappedFile::open(&link).unwrap().bytes(), &[1, 2, 3, 4]);
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// Line RL4 item rps-files-not-regular (review 1 of PR #2340, L1): a file of 0 bytes is not
/// opened, as NCBI's `CMemoryFile` does not open it (`open_regular_file`): one that cannot be
/// opened maps as empty, as a readable one does (it was the error of its `open`). A file of more
/// bytes that cannot be opened is an error.
#[cfg(unix)]
#[test]
fn a_file_of_0_bytes_is_not_opened() {
    use std::os::unix::fs::PermissionsExt;
    let dir = crate::utils::test_dir::TempDir::unique("mapped-file-empty");
    let empty = dir.join("empty.loo");
    std::fs::write(&empty, []).unwrap();
    assert!(MappedFile::open(&empty).unwrap().bytes().is_empty());
    std::fs::set_permissions(&empty, std::fs::Permissions::from_mode(0o000)).unwrap();
    assert!(MappedFile::open(&empty).unwrap().bytes().is_empty());
    let file = dir.join("words.loo");
    std::fs::write(&file, [1u8, 2, 3, 4]).unwrap();
    std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::File::open(&file).is_err() {
        assert!(MappedFile::open(&file).is_err());
    } else {
        eprintln!("skipped: a file of mode 000 opens here (root)");
    }
}
