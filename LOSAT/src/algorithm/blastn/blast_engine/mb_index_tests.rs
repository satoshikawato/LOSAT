use super::*;

#[test]
fn old_style_names_split_and_parse_as_ncbi() {
    assert_eq!(split_old_style_names(b"a"), [b"a".to_vec()]);
    assert_eq!(
        split_old_style_names(b" a  b "),
        [b"".to_vec(), b"a".to_vec(), b"b".to_vec()]
    );
    assert_eq!(split_old_style_names(b""), [b"".to_vec()]);
    let max = u64::MAX;
    for (name, parsed) in [
        (&b"oidx"[..], (&b"oidx"[..], 0, 99)),
        (b"oidx,,1,3", (b"oidx", 1, 3)),
        (b"oidx,x,1x,+2", (b"oidx", 1, 2)),
        (b"oidx,,-1", (b"oidx", max, 99)),
        (b"oidx,,0,-2", (b"oidx", 0, max - 1)),
        (b"oidx,,", (b"oidx", 0, 99)),
        (b"oidx,,,5", (b"oidx", 0, 5)),
        (b"oidx,", (b"oidx", 0, 99)),
        (b",,7", (b"", 7, 99)),
        (b"o,,4,5,6", (b"o", 4, 5)),
        (b"d\xe9/idx,,1,2", (b"d\xe9/idx", 1, 2)),
    ] {
        let (base, first, last) = parse_old_style_name(name);
        assert_eq!((base.as_slice(), first, last), parsed);
    }
}

/// The names of an old-style index are ordered by what follows the last separator, on Windows '/' as
/// well as '\\'; two with the same base name by their whole text.
#[test]
fn old_style_names_are_ordered_by_base_name() {
    let texts = |names: &[u8]| -> Vec<Vec<u8>> {
        old_style_names(names)
            .into_iter()
            .map(|name| name.text)
            .collect()
    };
    assert_eq!(texts(b"d0/b d1/a"), [b"d1/a".to_vec(), b"d0/b".to_vec()]);
    assert_eq!(texts(b"d1/a d0/a"), [b"d0/a".to_vec(), b"d1/a".to_vec()]);
    let host = if cfg!(windows) {
        [&b"d1\\a"[..], b"d0/b"]
    } else {
        [&b"d0/b"[..], b"d1\\a"]
    };
    assert_eq!(texts(b"d0/b d1\\a"), host);
}

/// `len` sequences that the searched database holds from the OID `start` on.
fn run(start: u32, len: u32) -> Run {
    let start = Some(start);
    Run { start, len }
}

/// `len` sequences that the searched database does not hold.
fn other(len: u32) -> Run {
    Run { start: None, len }
}

/// The volumes of an old-style index stand in the order of the OIDs that they hold: those of one
/// name's index in parts, too; a volume named twice is there once. No order gives an index that
/// leaves OIDs out.
#[test]
fn old_style_volumes_stand_in_the_order_of_the_database() {
    let order = |volumes: &[Range<u32>], end| {
        let runs = |oids: &Range<u32>| match oids.is_empty() {
            true => Some(Vec::new()),
            false => Some(vec![run(oids.start, oids.end - oids.start)]),
        };
        index_order(&volumes.iter().map(runs).collect::<Vec<_>>(), end)
    };
    assert_eq!(order(&[0..3, 3..5], 5), Some(vec![0, 1]));
    assert_eq!(order(&[3..5, 0..3], 5), Some(vec![1, 0]));
    assert_eq!(order(&[4..5, 0..2, 0..0, 2..4], 5), Some(vec![1, 3, 0]));
    assert_eq!(order(&[2..3, 0..2, 0..2, 2..3], 3), Some(vec![1, 0]));
    for (volumes, end) in [(vec![0..3], 5), (vec![3..5], 5), (vec![0..3, 2..5], 5)] {
        assert_eq!(order(&volumes, end), None);
    }
    // NCBI's order, which is right: a second index of the same sequences behind the first.
    assert_eq!(order(&[0..2, 2..4, 0..3, 3..4], 4), Some(vec![0, 1, 2, 3]));
}

/// Sequences that the searched database does not hold: right for NCBI's order behind the
/// database's last one; else a volume of them alone is left out, and one with some before the
/// database's gives no order. NCBI's order stays where a volume's sequences are not known.
#[test]
fn old_style_volumes_with_other_sequences_are_left_out() {
    let order = |volumes: &[&[Run]], end| {
        let volumes: Vec<_> = volumes.iter().map(|runs| Some(runs.to_vec())).collect();
        index_order(&volumes, end)
    };
    let (first, others) = (run(0, 2), other(3));
    assert_eq!(order(&[&[first], &[others]], 2), Some(vec![0, 1]));
    assert_eq!(order(&[&[first, others]], 2), Some(vec![0]));
    assert_eq!(order(&[&[others], &[first], &[others]], 2), Some(vec![1]));
    assert_eq!(
        order(&[&[run(2, 1), others], &[first]], 3),
        Some(vec![1, 0])
    );
    assert_eq!(
        order(&[&[run(1, 1), others], &[run(0, 1)], &[run(2, 1)]], 3),
        None
    );
    assert_eq!(order(&[&[others, first]], 2), None);
    assert_eq!(order(&[&[others]], 2), None);
    let unknown = [Some(vec![run(3, 2)]), Some(vec![others]), None];
    assert_eq!(index_order(&unknown, 5), Some(vec![0, 1, 2]));
}

/// The sequences of an index volume, which the index counts through the volumes of the database
/// that it was made of.
#[test]
fn an_old_style_volume_holds_runs_of_its_database() {
    let runs = |volumes: &[Run], held| runs_of(Some(volumes), held);
    let whole = [run(4, 2), run(6, 0), run(6, 3)];
    assert_eq!(runs(&whole, 0..5), Some(vec![run(4, 5)]));
    assert_eq!(runs(&whole, 1..3), Some(vec![run(5, 2)]));
    assert_eq!(runs(&whole, 3..3), Some(vec![]));
    assert_eq!(runs(&whole, 0..6), None);
    let apart = [run(0, 2), run(4, 2)];
    assert_eq!(runs(&apart, 0..4), Some(apart.to_vec()));
    assert_eq!(runs(&apart, 2..4), Some(vec![run(4, 2)]));
    let part = [other(1), other(1), run(0, 2)];
    assert_eq!(runs(&part, 0..4), Some(vec![other(2), run(0, 2)]));
    assert_eq!(runs(&part, 2..4), Some(vec![run(0, 2)]));
    assert_eq!(runs_of(None, 0..2), None);
}

/// The database `tests/seqdb/db/nucl_v4`.
fn nucl_v4() -> BlastnDatabase {
    BlastnDatabase::open(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/db/nucl_v4")
            .to_str()
            .unwrap(),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap()
}

/// A super header whose number of index volumes NCBI's text-mode read leaves partly unset (on
/// Windows a Ctrl-Z, here 26 index volumes) is refused (PD-LOSAT-NCBI-DEFECTS #2047), after the
/// check of its number of sequences, which gives NCBI's error line first; on the other platforms
/// the loader looks for its 26 index volumes and stops at the first one not found.
#[test]
fn a_number_of_index_volumes_that_the_text_read_cuts_is_refused() {
    let database = nucl_v4();
    let dir = crate::utils::test_dir::TempDir::unique("mb-index-shd-text");
    let vol_name = crate::utils::os_bytes::path_bytes(&dir.join("v")).into_owned();
    let shd = [vol_name.as_slice(), b".shd"].concat();
    let words: Vec<u8> = [0u32, 1, 3, 26]
        .iter()
        .flat_map(|word| word.to_le_bytes())
        .collect();
    std::fs::write(crate::utils::os_bytes::path_of_bytes(&shd), words).unwrap();
    let line = |posts: &[Post]| match posts {
        [Post::Line(line)] => line.clone(),
        _ => panic!("not one error line"),
    };
    for text_mode in [LineEnds::Unix, LineEnds::Darwin, LineEnds::Windows] {
        let mut loader = Loader {
            database: &database,
            posts: Vec::new(),
            text_mode,
        };
        assert!(matches!(
            loader.resolve_volume_index(&vol_name, 4),
            Ok(None)
        ));
        assert!(line(&loader.posts).starts_with(
            b"numbers of OIDs reported by the database and by the index do not match"
        ));
        loader.posts.clear();
        match loader.resolve_volume_index(&vol_name, 3) {
            Err(Failed::Refused(what)) if text_mode == LineEnds::Windows => {
                assert_eq!(
                    what,
                    format!(
                        "a MegaBLAST index super header whose number of index volumes NCBI does \
                         not read whole ({})",
                        String::from_utf8_lossy(&shd)
                    )
                );
                assert!(loader.posts.is_empty());
            }
            Ok(None) if text_mode != LineEnds::Windows => assert_eq!(
                line(&loader.posts),
                [
                    b"index volume  not resolved; index will not be used for ".as_slice(),
                    &vol_name
                ]
                .concat()
            ),
            _ => panic!("{text_mode:?}"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1036-1056
/// An old-style index volume after the first that `CDbIndex::Load` does not open (mode 000; line
/// RL4 item mbidx-later-volume-unopenable, probe case `old.v2` with NCBI BLAST+ 2.17.0: exit
/// status 2) ends the volumes there: the index loads with the volumes before it and keeps
/// `CIndexedDb_Old::PreSearch`'s exception, which `CATCH_ALL` reports as an indexed database error
/// with exit status 2. A new-style index does not read its volumes here.
#[cfg(unix)]
#[test]
fn an_old_style_index_volume_that_does_not_open_fails_as_ncbis_presearch() {
    use std::os::unix::fs::PermissionsExt;
    let mut options = crate::dbindex::Options::default_options();
    options.hkey_width = 8;
    let fasta = format!(
        ">s1\n{}\n>s2\n{}\n",
        crate::dbindex::test_letters(300, 7),
        crate::dbindex::test_letters(120, 11)
    );
    let (_dir, first) = crate::dbindex::test_volume("oidx", &fasta, &options);
    let second = first.with_file_name("oidx.01.idx");
    std::fs::copy(&first, &second).unwrap();
    std::fs::set_permissions(&second, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::File::open(&second).is_ok() {
        // A user that reads any file (root) cannot see the error.
        std::fs::set_permissions(&second, std::fs::Permissions::from_mode(0o600)).unwrap();
        return;
    }
    let bytes = |path: &Path| crate::utils::os_bytes::path_bytes(path).into_owned();
    let database = nucl_v4();
    let loaded = |old_style: bool| Loaded {
        first: bytes(&first),
        old_style,
        volumes: [&first, &second]
            .into_iter()
            .map(|path| Entry {
                path: bytes(path),
                base: Vec::new(),
                has_index: true,
                n_oids: 2,
            })
            .collect(),
    };
    let index = loaded(true)
        .into_index(&database)
        .expect("an old-style index loads up to the volume that does not open");
    assert_eq!(index.volumes.len(), 1);
    assert_eq!(index.volumes[0].n_oids, 2);
    let error = crate::cli::NativeError::exception(
        index
            .load_failure
            .as_ref()
            .expect("the load of the second volume failed"),
    );
    assert_eq!(error.exit, 2);
    assert_eq!(
        error.text().as_ref(),
        [
            b"LOSAT indexed database error: Database index: could not load index".as_slice(),
            &bytes(&second),
            b": can not open index\n\n",
        ]
        .concat()
    );
    let index = loaded(false)
        .into_index(&database)
        .expect("a new-style index volume is read where the search reaches it");
    assert_eq!(index.volumes.len(), 2);
    assert!(index.load_failure.is_none());
    std::fs::set_permissions(&second, std::fs::Permissions::from_mode(0o600)).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1036-1056
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:271-298
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:413-433
/// An old-style index volume that opens but whose `CDbIndex::Load` throws (a version other than 5
/// and 6, a header whose Nmer length word is over 15; probe cases `wrongver`, `hdr16` and
/// `firstver` of review 1 of #2364 with NCBI BLAST+ 2.17.0: exit status 2) ends the volumes there,
/// the first one too, with `CIndexedDb_Old::PreSearch`'s exception and NCBI's text of the throw.
#[test]
fn an_old_style_index_volume_that_does_not_load_fails_as_ncbis_presearch() {
    let mut options = crate::dbindex::Options::default_options();
    options.hkey_width = 8;
    let fasta = format!(
        ">s1\n{}\n>s2\n{}\n",
        crate::dbindex::test_letters(300, 7),
        crate::dbindex::test_letters(120, 11)
    );
    let (_dir, good) = crate::dbindex::test_volume("oidx", &fasta, &options);
    let bytes = |path: &Path| crate::utils::os_bytes::path_bytes(path).into_owned();
    let good_bytes = std::fs::read(&good).unwrap();
    let database = nucl_v4();
    for (name, at, word, what) in [
        ("version", 0, 7u32, b"wrong index version".as_slice()),
        ("header", 16, 16, b"index header validation failed"),
    ] {
        let mut edited = good_bytes.clone();
        edited[at..at + 4].copy_from_slice(&word.to_le_bytes());
        let bad = good.with_file_name(format!("{name}.idx"));
        std::fs::write(&bad, &edited).unwrap();
        for (volumes, before) in [(vec![&good, &bad], 1), (vec![&bad, &good], 0)] {
            let index = Loaded {
                first: bytes(volumes[0]),
                old_style: true,
                volumes: volumes
                    .iter()
                    .map(|path| Entry {
                        path: bytes(path),
                        base: Vec::new(),
                        has_index: true,
                        n_oids: 2,
                    })
                    .collect(),
            }
            .into_index(&database)
            .expect("an old-style index loads up to the volume that does not load");
            assert_eq!(index.volumes.len(), before, "{name}");
            let error = crate::cli::NativeError::exception(
                index
                    .load_failure
                    .as_ref()
                    .expect("the load of the volume failed"),
            );
            assert_eq!(error.exit, 2, "{name}");
            assert_eq!(
                error.text().as_ref(),
                [
                    b"LOSAT indexed database error: Database index: could not load index"
                        .as_slice(),
                    &bytes(&bad),
                    b": ",
                    what,
                    b"\n\n",
                ]
                .concat(),
                "{name}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:906-942
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// Line RL4 item rps-files-not-regular (review 1 of PR #2340, L1): `min_index_word_size` reads
/// the first index volume under the one rule of the files that NCBI maps
/// (`utils::mapped_file::open_regular_file`), with its three results as before: the header's
/// minimum of a file that maps, `Unreadable` where `CMemoryFile` throws (a missing path, a
/// directory, a FIFO, a file of more bytes that does not open, a header whose width is over 15)
/// and `Empty` for a file of 0 bytes, which NCBI does not open (readable or not).
#[cfg(unix)]
#[test]
fn the_minimum_word_size_of_an_index_reads_its_file_as_ncbis_map() {
    use std::os::unix::fs::PermissionsExt;
    let dir = crate::utils::test_dir::TempDir::unique("mb-index-min-ws");
    let header = |width: u32, stride: u32| {
        let mut bytes = vec![0u8; crate::dbindex::format::HEADER_SIZE];
        bytes[0] = 6;
        bytes[16..20].copy_from_slice(&width.to_le_bytes());
        bytes[20..24].copy_from_slice(&stride.to_le_bytes());
        bytes
    };
    let read = |path: &Path| match min_index_word_size(path) {
        MinWordSize::Read(min_ws) => format!("read {min_ws}"),
        MinWordSize::Unreadable => "unreadable".to_string(),
        MinWordSize::Empty => "empty".to_string(),
    };
    let volume = dir.join("v.00.idx");
    std::fs::write(&volume, header(12, 5)).unwrap();
    assert_eq!(read(&volume), "read 16");
    let wide = dir.join("wide.00.idx");
    std::fs::write(&wide, header(16, 1)).unwrap();
    assert_eq!(read(&wide), "unreadable");
    let link = dir.join("link.00.idx");
    std::os::unix::fs::symlink(&volume, &link).unwrap();
    assert_eq!(read(&link), "read 16");
    assert_eq!(read(&dir.join("missing.00.idx")), "unreadable");
    let sub = dir.join("dir.00.idx");
    std::fs::create_dir(&sub).unwrap();
    assert_eq!(read(&sub), "unreadable");
    let fifo = dir.join("fifo.00.idx");
    if crate::utils::test_dir::make_fifo(&fifo) {
        assert_eq!(read(&fifo), "unreadable");
    }
    let empty = dir.join("empty.00.idx");
    std::fs::write(&empty, []).unwrap();
    assert_eq!(read(&empty), "empty");
    std::fs::set_permissions(&empty, std::fs::Permissions::from_mode(0o000)).unwrap();
    assert_eq!(read(&empty), "empty");
    std::fs::set_permissions(&volume, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::File::open(&volume).is_err() {
        assert_eq!(read(&volume), "unreadable");
    } else {
        eprintln!("skipped: a file of mode 000 opens here (root)");
    }
}
