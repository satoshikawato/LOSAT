use super::*;

#[test]
fn a_written_header_reads_back_and_gives_ncbis_minimum_word_size() {
    for (legacy, minimum) in [(true, 12), (false, 14)] {
        let header = Header::of(legacy, 12, 3, 20, [7, 0, 19, 0]);
        let mut bytes = Vec::new();
        header.write(&mut bytes).unwrap();
        assert_eq!(bytes.len(), HEADER_SIZE);
        assert_eq!(bytes[0], if legacy { 5 } else { 6 });
        assert_eq!(Header::read(&bytes), Ok(header));
        assert_eq!(header.min_word_size(), minimum);
    }
    // Past the end of a short file the mapping reads zeros; an Nmer over 15 throws, NCBI's
    // endianness text where the word with its bytes reversed is 15 or less.
    let short = [5u8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0];
    assert_eq!(Header::read(&short).unwrap().min_word_size(), 7);
    assert_eq!(Header::read(&[]).unwrap().min_word_size(), -1);
    let mut wide = short;
    wide[16] = 16;
    assert_eq!(Header::read(&wide), Err(BadHeader::Validation));
    assert_eq!(Header::read(&wide[..17]), Err(BadHeader::Validation));
    let mut swapped = short;
    swapped[16..20].copy_from_slice(&0x0C00_0000u32.to_le_bytes());
    assert_eq!(Header::read(&swapped), Err(BadHeader::Endianness));
    swapped[16..20].copy_from_slice(&0x1000_0000u32.to_le_bytes());
    assert_eq!(Header::read(&swapped), Err(BadHeader::Validation));
}

#[test]
fn super_headers_and_volume_counts_read_as_ncbi() {
    let dir = crate::utils::test_dir::TempDir::new(&format!(
        "losat-dbindex-format-{}",
        crate::utils::test_dir::process_id()
    ));
    let shd = dir.join("v.shd");
    let header = SuperHeader {
        num_seq: 6,
        num_vol: 2,
    };
    assert_eq!(
        header.save(shd.to_str().unwrap().as_bytes(), LineEnds::HOST),
        StreamEnd::Written
    );
    assert_eq!(SuperHeader::load(&shd, LineEnds::HOST), Some(header.into()));
    let mut bytes = std::fs::read(&shd).unwrap();
    bytes[4] = 2;
    std::fs::write(&shd, &bytes).unwrap();
    assert_eq!(SuperHeader::load(&shd, LineEnds::HOST), None);
    std::fs::write(&shd, &bytes[..8]).unwrap();
    assert_eq!(SuperHeader::load(&shd, LineEnds::HOST), None);
    assert_eq!(SuperHeader::load(&dir, LineEnds::HOST), None);
    let idx = dir.join("v.00.idx");
    let mut volume = Vec::new();
    Header::of(true, 8, 5, 28, [3, 0, 9, 0])
        .write(&mut volume)
        .unwrap();
    for (length, oids) in [
        (44, VolumeOids::Count(6)),
        (40, VolumeOids::Count(6)),
        (39, VolumeOids::Undefined),
        (36, VolumeOids::Undefined),
        (35, VolumeOids::ReadFailure("at end oid")),
        (28, VolumeOids::ReadFailure("at end oid")),
        (27, VolumeOids::ReadFailure("at start oid")),
        (0, VolumeOids::ReadFailure("at start oid")),
    ] {
        std::fs::write(&idx, &volume[..length]).unwrap();
        assert_eq!(volume_oids(&idx, LineEnds::HOST), oids, "{length}");
    }
    assert_eq!(
        volume_oids(&dir.join("none"), LineEnds::HOST),
        VolumeOids::Undefined
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn super_header_save_tells_a_closed_pipe_from_a_failed_write() {
    struct FailWriter(std::io::ErrorKind);
    impl std::io::Write for FailWriter {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::from(self.0))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(std::io::Error::from(self.0))
        }
    }

    let header = SuperHeader {
        num_seq: 6,
        num_vol: 2,
    };
    let mut bytes = Vec::new();
    assert_eq!(
        header.save_to(&mut bytes, LineEnds::HOST),
        StreamEnd::Written
    );
    assert_eq!(bytes.len(), SUPER_HEADER_SIZE as usize);
    assert_eq!(words(&bytes), [0, 1, 6, 2]);

    let mut closed = FailWriter(std::io::ErrorKind::BrokenPipe);
    assert_eq!(
        header.save_to(&mut closed, LineEnds::HOST),
        if cfg!(windows) {
            StreamEnd::Failed
        } else {
            StreamEnd::Closed
        }
    );

    let mut full = FailWriter(std::io::ErrorKind::WriteZero);
    assert_eq!(header.save_to(&mut full, LineEnds::HOST), StreamEnd::Failed);
}

/// The little-endian bytes of `words`, as a file holds them.
fn le_bytes(words: &[Word]) -> Vec<u8> {
    words.iter().flat_map(|word| word.to_le_bytes()).collect()
}

/// The first `length` bytes that a stream opened without `ios::binary` on Windows reads of a file
/// of `bytes` (`files::text_mode_reader`).
fn windows_text(bytes: &[u8], length: u64) -> Vec<u8> {
    let mut text = Vec::new();
    std::io::Read::read_to_end(
        &mut std::io::Read::take(
            crate::ncbi_app::files::text_mode_reader(bytes, LineEnds::Windows),
            length,
        ),
        &mut text,
    )
    .unwrap();
    text
}

/// NCBI's `std::ofstream` of the super header is in the text mode of the platform: on Windows a
/// byte 0x0A of a word (here the 10 sequences) is written as 0x0D 0x0A, and NCBI's reader, which
/// takes only a file of 16 bytes, does not load the 17 bytes on any platform.
#[test]
fn a_super_header_is_written_in_the_text_mode_of_the_platform() {
    let header = SuperHeader {
        num_seq: 10,
        num_vol: 1,
    };
    let linux = le_bytes(&[0, 1, 10, 1]);
    for (platform, written) in [
        (LineEnds::Unix, linux.clone()),
        (LineEnds::Darwin, linux.clone()),
        (
            LineEnds::Windows,
            vec![0, 0, 0, 0, 1, 0, 0, 0, 0x0d, 0x0a, 0, 0, 0, 1, 0, 0, 0],
        ),
    ] {
        let mut bytes = Vec::new();
        assert_eq!(header.save_to(&mut bytes, platform), StreamEnd::Written);
        assert_eq!(bytes, written, "{platform:?}");
    }
    let dir = crate::utils::test_dir::TempDir::new(&format!(
        "losat-dbindex-format-text-{}",
        crate::utils::test_dir::process_id()
    ));
    let shd = dir.join("z.shd");
    let name = crate::utils::os_bytes::path_bytes(&shd).into_owned();
    assert_eq!(header.save(&name, LineEnds::Windows), StreamEnd::Written);
    assert_eq!(std::fs::metadata(&shd).unwrap().len(), 17);
    let platforms = [LineEnds::Unix, LineEnds::Darwin, LineEnds::Windows];
    for platform in platforms {
        assert_eq!(SuperHeader::load(&shd, platform), None, "{platform:?}");
    }
    // A lone 0x0A (the file of NCBI's other builds) reads as it is on every platform.
    assert_eq!(header.save(&name, LineEnds::Unix), StreamEnd::Written);
    for platform in platforms {
        assert_eq!(
            SuperHeader::load(&shd, platform),
            Some(header.into()),
            "{platform:?}"
        );
    }
    // A Ctrl-Z ends the text of Windows inside the number of index volumes (26).
    std::fs::write(&shd, le_bytes(&[0, 1, 5, 26])).unwrap();
    for platform in platforms {
        assert_eq!(
            SuperHeader::load(&shd, platform),
            Some(LoadedSuperHeader {
                num_seq: 5,
                num_vol: (platform != LineEnds::Windows).then_some(26),
            }),
            "{platform:?}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `GetIndexSuperHeader` of the text that Windows' text mode reads of a file of 16 bytes: a
/// stream that ends inside a word before the last throws at the next check; inside the last word
/// it leaves the number of index volumes partly unset (`None`).
#[test]
fn a_super_header_reads_as_the_text_mode_of_windows_gives_it() {
    let read = |words: [Word; 4]| {
        let bytes = le_bytes(&words);
        let text = windows_text(&bytes, SUPER_HEADER_SIZE);
        // Elsewhere the text is the file.
        assert_eq!(super_header_of_text(&bytes), {
            (words[0] == 0 && words[1] == 1).then_some(LoadedSuperHeader {
                num_seq: words[2],
                num_vol: Some(words[3]),
            })
        });
        super_header_of_text(&text)
    };
    let header = |num_seq, num_vol| Some(LoadedSuperHeader { num_seq, num_vol });
    assert_eq!(read([0, 1, 6, 2]), header(6, Some(2)));
    assert_eq!(read([0, 1, 10, 0x0d]), header(10, Some(0x0d)));
    // 0x0D 0x0A in the number of sequences reads as 0x0A: one byte of the last word is missing.
    assert_eq!(read([0, 1, 0x0a0d, 1]), header(0x0100_000a, None));
    assert_eq!(read([0, 1, 5, 0x0a0d]), header(5, None));
    // A Ctrl-Z ends the stream.
    assert_eq!(read([0, 1, 5, 26]), header(5, None));
    assert_eq!(read([0, 1, 5, 0x1a00]), header(5, None));
    assert_eq!(read([0, 1, 26, 1]), None);
    assert_eq!(read([0x1a00, 1, 6, 2]), None);
    // The endianness and the version.
    assert_eq!(read([1, 1, 6, 2]), None);
    assert_eq!(read([0, 2, 6, 2]), None);
}

/// `GetIdxVolNumOIDs` of the header that Windows' text mode reads of an index volume (written in
/// binary mode): a Ctrl-Z ends it, a 0x0D 0x0A reads as 0x0A.
#[test]
fn index_volume_counts_read_as_the_text_mode_of_windows_gives_them() {
    let oids = |range: [SeqNum; 4]| {
        let mut volume = Vec::new();
        Header::of(true, 8, 5, 28, range)
            .write(&mut volume)
            .unwrap();
        (
            volume_oids_of_text(&volume[..40]),
            volume_oids_of_text(&windows_text(&volume, 40)),
        )
    };
    assert_eq!(
        oids([3, 0, 9, 0]),
        (VolumeOids::Count(6), VolumeOids::Count(6))
    );
    // A Ctrl-Z in the end OID (26) or the start OID.
    assert_eq!(
        oids([0, 0, 26, 0]),
        (VolumeOids::Count(26), VolumeOids::Undefined)
    );
    assert_eq!(
        oids([26, 0, 40, 0]),
        (VolumeOids::Count(14), VolumeOids::ReadFailure("at end oid"))
    );
    // 0x0D 0x0A in the start OID reads as 0x0A: the file goes on, so the later words are read
    // one byte on (the end OID 0x0b00 as 0x0b).
    assert_eq!(
        oids([0x0a0d, 0, 0x0b00, 0]),
        (
            VolumeOids::Count(0x0b00 - 0x0a0d),
            VolumeOids::Count(0x0b - 0x0a)
        )
    );
    // Lone bytes 0x0D and 0x0A are read as they are.
    assert_eq!(
        oids([10, 13, 13, 10]),
        (VolumeOids::Count(3), VolumeOids::Count(3))
    );
}
