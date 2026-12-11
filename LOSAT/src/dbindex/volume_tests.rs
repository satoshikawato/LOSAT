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
        IndexVolume::open(&bad).err()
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
        IndexVolume::open(&ctrl_z).err().as_deref(),
        Some(if cfg!(windows) {
            "an index version that NCBI does not read"
        } else {
            "wrong index version"
        })
    );
}
