use super::*;
use crate::dbindex::{test_letters, test_volume, Options};

fn fasta() -> String {
    format!(
        ">s1\n{}\n>s2\n{}\n",
        test_letters(300, 7),
        test_letters(120, 11)
    )
}

#[test]
fn a_legacy_volume_reads_with_its_fixed_stride_and_hint() {
    let mut options = Options::default_options();
    options.hkey_width = 8;
    let (_dir, path) = test_volume("legacy", &fasta(), &options);
    let volume = IndexVolume::open(&path).unwrap();
    assert_eq!(
        (volume.hkey_width, volume.stride, volume.ws_hint),
        (8, STRIDE, LEGACY_WS_HINT)
    );
    assert_eq!((volume.start, volume.stop), (0, 2));
    assert_eq!(volume.hash_table().len(), (1 << 16) + 1);
    assert_eq!(volume.offsets()[0], 0);
    // One local id of the two sequences, one chunk each, and the sentinel chunk.
    assert_eq!(volume.lid_map().len(), 4);
    assert_eq!(volume.chunks().len(), 3);
    assert_eq!(volume.subjects()[..2], [1, 2]);
    assert_eq!(volume.min_offset(), 64);
}

#[test]
fn a_volume_of_the_other_format_reads_its_stride_and_hint() {
    let mut options = Options::default_options();
    options.legacy = false;
    options.hkey_width = 9;
    options.stride = 3;
    options.ws_hint = 16;
    let (_dir, path) = test_volume("new", &fasta(), &options);
    let volume = IndexVolume::open(&path).unwrap();
    assert_eq!(
        (volume.hkey_width, volume.stride, volume.ws_hint),
        (9, 3, 16)
    );
    assert_eq!(volume.min_offset(), 16);
}

#[test]
fn a_volume_outside_its_sections_is_refused() {
    let mut options = Options::default_options();
    options.hkey_width = 8;
    let (_dir, path) = test_volume("bad", &fasta(), &options);
    let bytes = std::fs::read(&path).unwrap();
    let write = |name: &str, bytes: &[u8]| {
        let bad = path.with_file_name(name);
        std::fs::write(&bad, bytes).unwrap();
        IndexVolume::open(&bad).err().map(|unread| unread.why)
    };
    // Cut short: the packed letters (or a section) end past the file.
    assert!(write("short.idx", &bytes[..bytes.len() - 8]).is_some());
    assert_eq!(
        write("head.idx", &bytes[..20]).as_deref(),
        Some("shorter than its header")
    );
    // A version NCBI rejects.
    let mut version = bytes.clone();
    version[0] = 7;
    assert_eq!(
        write("version.idx", &version).as_deref(),
        Some("wrong index version")
    );
    // A local id whose chunks run past the chunk starts.
    let volume = IndexVolume::open(&path).unwrap();
    let lid_at = volume.lid_map.at * 4;
    drop(volume);
    let mut lid = bytes.clone();
    lid[lid_at + 4..lid_at + 8].copy_from_slice(&1000u32.to_ne_bytes());
    assert_eq!(
        write("lid.idx", &lid).as_deref(),
        Some("a local id outside its sections")
    );
}

/// A damaged word size hint is refused where it is read: the search tries each Nmer's list with every
/// pass from the hint down, and did not end in 2 hours at 0x76000010.
#[test]
fn a_word_size_hint_that_the_search_would_not_end_with_is_refused() {
    let mut options = Options::default_options();
    options.hkey_width = 8;
    options.legacy = false;
    let (_dir, path) = test_volume("hint", &fasta(), &options);
    let intact = std::fs::read(&path).unwrap();
    let open = |hint: u32| {
        let mut bytes = intact.clone();
        bytes[0x18..0x1c].copy_from_slice(&hint.to_le_bytes());
        std::fs::write(&path, bytes).unwrap();
        IndexVolume::open(&path).map(|volume| volume.ws_hint)
    };
    assert_eq!(open(28).unwrap(), 28);
    assert_eq!(open(1 << 20).unwrap(), 1 << 20);
    for hint in [(1 << 20) + 1, 0x7600_0010, u32::MAX] {
        let unread = open(hint).err().unwrap();
        assert_eq!(unread.why, format!("a word size hint of {hint}"));
        assert!(unread.thrown.is_none());
    }
}

/// `GetIndexVersion` reads the first byte through a stream in text mode (PD-LOSAT-NCBI-DEFECTS
/// #2047): on Windows a first 0x0D 0x0A reads as 0x0A (a wrong version, as anywhere a version
/// other than 5 or 6), a first byte 0x1A gives nothing, which leaves NCBI's version unset;
/// elsewhere the first byte as it is.
#[test]
fn the_version_reads_as_the_text_mode_of_the_platform_gives_it() {
    for (start, unix, windows) in [
        (&[5u8, 0][..], Some(5), Some(5)),
        (&[6, 0x1a][..], Some(6), Some(6)),
        (&[0x0d, 0x0a][..], Some(0x0d), Some(0x0a)),
        (&[0x0d, 0x0d][..], Some(0x0d), Some(0x0d)),
        (&[0x0d, 0x1a][..], Some(0x0d), Some(0x0d)),
        (&[0x0d][..], Some(0x0d), Some(0x0d)),
        (&[0x1a, 5][..], Some(0x1a), None),
        (&[][..], None, None),
    ] {
        assert_eq!(index_version(start, LineEnds::Unix), unix, "{start:?}");
        assert_eq!(index_version(start, LineEnds::Darwin), unix, "{start:?}");
        assert_eq!(
            index_version(start, LineEnds::Windows),
            windows,
            "{start:?}"
        );
    }
    // A run reads with the text mode of its own platform.
    let mut options = Options::default_options();
    options.hkey_width = 8;
    let (_dir, path) = test_volume("ctrl-z", &fasta(), &options);
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[0] = 0x1a;
    let ctrl_z = path.with_file_name("ctrl-z.idx");
    std::fs::write(&ctrl_z, &bytes).unwrap();
    assert_eq!(
        IndexVolume::open(&ctrl_z)
            .err()
            .map(|unread| unread.why)
            .as_deref(),
        Some(if cfg!(windows) {
            "an index version that NCBI does not read"
        } else {
            "wrong index version"
        })
    );
}

/// The exception that `CDbIndex::Load` throws for a volume, or `None` where LOSAT refuses it
/// without one (a load of NCBI's that is undefined).
fn thrown(path: &Path) -> Option<(ThrowSite, Vec<u8>)> {
    let unread = IndexVolume::open(path)
        .err()
        .expect("a volume LOSAT does not read");
    unread
        .thrown
        .map(|thrown| (thrown.site(), thrown.get_msg().to_vec()))
}

/// `CDbIndex::Load` opens the volume as a stream before it reads a byte: a file that does not
/// open is NCBI's `can not open index`, whatever its size; one that opens is read for its
/// version (another than 5 and 6 is NCBI's `wrong index version`, even in a file shorter than
/// its header), then for its header.
#[cfg(unix)]
#[test]
fn a_volume_is_opened_then_read_for_its_version_then_its_header() {
    use std::os::unix::fs::PermissionsExt;
    let mut options = Options::default_options();
    options.hkey_width = 8;
    let (_dir, path) = test_volume("load", &fasta(), &options);
    let bytes = std::fs::read(&path).unwrap();
    let file = |name: &str, bytes: &[u8]| {
        let file = path.with_file_name(name);
        std::fs::write(&file, bytes).unwrap();
        file
    };
    for (name, bytes) in [("closed.idx", &bytes[..]), ("closed-empty.idx", &[][..])] {
        let closed = file(name, bytes);
        std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o000)).unwrap();
        if std::fs::File::open(&closed).is_ok() {
            // A user that reads any file (root) cannot see the error.
            std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o600)).unwrap();
            continue;
        }
        assert_eq!(
            thrown(&closed),
            Some((CAN_NOT_OPEN, b"can not open index".to_vec())),
            "{name}"
        );
        std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o600)).unwrap();
    }
    let mut short_version = bytes[..20].to_vec();
    short_version[0] = 7;
    assert_eq!(
        thrown(&file("short-version.idx", &short_version)),
        Some((WRONG_VERSION, b"wrong index version".to_vec()))
    );
    let empty = file("empty.idx", &[]);
    assert_eq!(thrown(&empty), None);
    assert_eq!(
        IndexVolume::open(&empty)
            .err()
            .map(|unread| unread.why)
            .as_deref(),
        Some("an index version that NCBI does not read")
    );
    let head = file("head.idx", &bytes[..20]);
    assert_eq!(thrown(&head), None);
    assert_eq!(
        IndexVolume::open(&head)
            .err()
            .map(|unread| unread.why)
            .as_deref(),
        Some("shorter than its header")
    );
}

/// `LoadIndex` checks the header's Nmer length word of the mapped volume before any size
/// (`CheckIndexEndianness`): a word over 15 throws NCBI's endianness text where its bytes reversed
/// are 15 or less, else `index header validation failed`, in a file of any length that holds the
/// word; a word of 15 or less in a file shorter than the header keeps LOSAT's refusal (NCBI reads
/// past the file).
#[test]
fn a_header_nmer_word_over_15_throws_ncbis_header_check_whatever_the_size() {
    let mut options = Options::default_options();
    options.hkey_width = 8;
    let (_dir, path) = test_volume("header", &fasta(), &options);
    let bytes = std::fs::read(&path).unwrap();
    let with_word = |name: &str, word: u32, len: usize| {
        let mut bytes = bytes.clone();
        bytes[16..20].copy_from_slice(&word.to_le_bytes());
        bytes.truncate(len);
        let file = path.with_file_name(name);
        std::fs::write(&file, &bytes).unwrap();
        file
    };
    let site = |line: u32| ThrowSite {
        file: "src/algo/blast/dbindex/dbindex.cpp",
        line,
        kind: "CDbIndex_Exception::corrupt index data",
        function: Some("ncbi::blastdbindex::{anonymous}::CheckIndexEndianness"),
    };
    let validation = (site(294), b"index header validation failed".to_vec());
    let endianness = (
        site(287),
        concat!(
            "possible index endianness mismatch: check if the index was created for the ",
            "architecture with different endianness"
        )
        .as_bytes()
        .to_vec(),
    );
    for (name, word, len, want) in [
        ("word16.idx", 16, bytes.len(), Some(validation.clone())),
        ("word16-24.idx", 16, 24, Some(validation)),
        ("swapped.idx", 0x0C00_0000, bytes.len(), Some(endianness)),
        ("word8-24.idx", 8, 24, None),
    ] {
        assert_eq!(thrown(&with_word(name, word, len)), want, "{name}");
    }
    assert_eq!(
        IndexVolume::open(&with_word("word8-24.idx", 8, 24))
            .err()
            .map(|unread| unread.why)
            .as_deref(),
        Some("shorter than its header")
    );
}
