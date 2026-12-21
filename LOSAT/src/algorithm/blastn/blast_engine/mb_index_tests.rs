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

/// A super header whose number of index volumes NCBI's text-mode read leaves partly unset (on
/// Windows a Ctrl-Z, here 26 index volumes) is refused (PD-LOSAT-NCBI-DEFECTS #2047), after the
/// check of its number of sequences, which gives NCBI's error line first; on the other platforms
/// the loader looks for its 26 index volumes and stops at the first one not found.
#[test]
fn a_number_of_index_volumes_that_the_text_read_cuts_is_refused() {
    let database = BlastnDatabase::open(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/db/nucl_v4")
            .to_str()
            .unwrap(),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap();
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
