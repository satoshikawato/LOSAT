//! Tests of the OID list file reader (`oid_list.rs`): NCBI's errors and the bits it copies for a
//! volume (probes G and H of line RG D1b).

use std::path::Path;

use super::*;
use crate::utils::test_dir::{ncbi_mapped_path, TempDir};

/// Writes `bytes` to `file` in `dir` and returns its path.
fn write(dir: &Path, file: &str, bytes: &[u8]) -> String {
    let path = dir.join(file);
    std::fs::write(&path, bytes).unwrap();
    path.to_str().unwrap().to_string()
}

/// A file of the header `last_oid` and the bytes of bits `bits`.
fn list_file(last_oid: u32, bits: &[u8]) -> Vec<u8> {
    [last_oid.to_be_bytes().as_slice(), bits].concat()
}

/// The OIDs set in `words`.
fn oids(words: &[u64]) -> Vec<u32> {
    (0..words.len() as u32 * 64)
        .filter(|&oid| words[(oid / 64) as usize] & (1 << (oid % 64)) != 0)
        .collect()
}

#[test]
fn a_path_that_is_not_a_file_is_ncbis_memory_map_error() {
    let dir = TempDir::unique("seqdb-oidlist-missing");
    let missing = dir.join("absent.msk").to_str().unwrap().to_string();
    let error = read(missing.as_bytes()).unwrap_err();
    assert!(matches!(&error, OidListError::NotAFile(path) if *path == missing.as_bytes()));
    let error = error.to_error();
    let text = format!(
        "To be memory mapped the file must exist: '{}'",
        ncbi_mapped_path(&missing)
    );
    assert!(
        matches!(&error, SeqDbError::MemoryMap(message) if message == text.as_bytes()),
        "{error}"
    );
    assert_eq!(
        error.ncbi_message(),
        Some(format!("Database memory map file error - {text}").into_bytes())
    );
    // blastdbcmd's request errors print the exception's own message.
    assert_eq!(error.ncbi_request_message(), Some(text.into_bytes()));
    // A directory is not a file.
    let directory = dir.to_str().unwrap().to_string();
    assert!(matches!(
        read(directory.as_bytes()).unwrap_err(),
        OidListError::NotAFile(path) if path == directory.as_bytes()
    ));
}

/// The name in the message: on Windows NCBI's `CMemoryFileMap` writes each `\` of it as `/`, also
/// where the database reader joined a directory and a value that starts with `/`; elsewhere a `\`
/// is a character of the name.
#[test]
fn the_message_of_a_file_that_is_not_there_names_it_as_ncbi_does() {
    let written = if cfg!(windows) {
        "'D:/db/lists//none/none.msk'"
    } else {
        r"'D:\db\lists\/none/none.msk'"
    };
    assert_eq!(
        String::from_utf8(not_a_file(br"D:\db\lists\/none/none.msk")).unwrap(),
        format!("To be memory mapped the file must exist: {written}")
    );
    assert_eq!(
        not_a_file(b""),
        b"To be memory mapped the file must exist: ''"
    );
}

#[test]
fn files_without_a_byte_of_bits_are_refused() {
    let dir = TempDir::unique("seqdb-oidlist-short");
    let empty = write(&dir, "empty.msk", b"");
    assert!(matches!(
        read(empty.as_bytes()).unwrap_err(),
        OidListError::Empty(_)
    ));
    assert!(matches!(
        read(empty.as_bytes()).unwrap_err().to_error(),
        SeqDbError::NcbiCrashes { .. }
    ));
    for len in 1..=4u64 {
        let path = write(&dir, "short.msk", &vec![0u8; len as usize]);
        let error = read(path.as_bytes()).unwrap_err();
        assert!(
            matches!(&error, OidListError::Short(at, n) if at.as_path() == std::path::Path::new(&path) && *n == len)
        );
        assert!(matches!(
            error.to_error(),
            SeqDbError::Integrity { message, .. } if message.contains(&format!("holds {len} bytes"))
        ));
    }
    let path = write(&dir, "five.msk", &list_file(0, &[0x80]));
    assert_eq!(
        oids(&read(path.as_bytes()).unwrap().volume_words(1).unwrap()),
        [0]
    );
}

#[test]
fn bits_are_msb_first_and_volume_relative() {
    let dir = TempDir::unique("seqdb-oidlist-bits");
    let path = write(&dir, "m.msk", &list_file(9, &[0b1010_0000, 0b0100_0000]));
    let file = read(path.as_bytes()).unwrap();
    assert_eq!(oids(&file.volume_words(10).unwrap()), [0, 2, 9]);
    // The bits of the last byte past the volume's OIDs are not the volume's.
    assert_eq!(oids(&file.volume_words(2).unwrap()), [0]);
    assert_eq!(oids(&file.volume_words(3).unwrap()), [0, 2]);
    // A bigger volume reads the bytes up to the header's 32-bit word: zeros past the file's
    // end (probe H2).
    assert_eq!(oids(&file.volume_words(100).unwrap()), [0, 2, 9]);
    assert_eq!(file.volume_words(100).unwrap().len(), 2);
}

#[test]
fn the_header_bounds_the_bytes_read() {
    let dir = TempDir::unique("seqdb-oidlist-header");
    // Last OID 9: (10 + 31) / 32 = 1 word, 4 bytes; the fifth byte is not read (probe H1).
    let path = write(&dir, "w.msk", &list_file(9, &[0, 0, 0, 0x01, 0xFF]));
    let file = read(path.as_bytes()).unwrap();
    assert_eq!(oids(&file.volume_words(40).unwrap()), [31]);
    // Last OID 32: 2 words, 8 bytes.
    let path = write(&dir, "w2.msk", &list_file(32, &[0, 0, 0, 0x01, 0xFF]));
    assert_eq!(
        oids(&read(path.as_bytes()).unwrap().volume_words(40).unwrap()),
        [31, 32, 33, 34, 35, 36, 37, 38, 39]
    );
    // A header of 0xFFFFFFFF counts 0 OIDs in `Uint4`: no byte is read (probe H3).
    let path = write(&dir, "ff.msk", &list_file(u32::MAX, &[0xFF; 8]));
    assert!(oids(&read(path.as_bytes()).unwrap().volume_words(64).unwrap()).is_empty());
}

#[test]
fn a_read_past_the_last_mapped_page_is_refused() {
    let dir = TempDir::unique("seqdb-oidlist-page");
    // Five bytes map one page of 4096: 4092 bytes of bits after the header are inside it
    // (zeros past the file, probe H7), one more is not.
    let path = write(&dir, "p.msk", &list_file(0x7FFF_FFFF, &[0x80]));
    let file = read(path.as_bytes()).unwrap();
    assert_eq!(oids(&file.volume_words(4092 * 8).unwrap()), [0]);
    let error = file.volume_words(4092 * 8 + 1).unwrap_err();
    assert!(matches!(
        &error,
        OidListError::PastPage { path: at, read: 4093, len: 5 } if at.as_path() == std::path::Path::new(&path)
    ));
    assert!(matches!(error.to_error(), SeqDbError::NcbiCrashes { .. }));
}
