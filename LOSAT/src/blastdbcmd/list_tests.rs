use super::*;

// Probes L01-L05, J160-J178 of line BDC.
#[test]
fn the_format_is_read_as_ncbi_s_loop_reads_it() {
    let format = ListFormat::parse(b"%f %p").unwrap();
    assert_eq!(format.offsets, [0, 3]);
    assert_eq!(format.types, b"fp");
    let format = ListFormat::parse(b"%%f %f %%").unwrap();
    assert_eq!(format.spec, b"%f %f %");
    assert_eq!(format.offsets, [3]);
    assert_eq!(format.replace(&[b"db/x".to_vec()]), b"%f db/x %");
    let format = ListFormat::parse(b"%f %").unwrap();
    assert_eq!(format.types, b"f\0");
    assert_eq!(format.replace(&[b"a".to_vec(), b"b".to_vec()]), b"a b");
    // After `%%` the loop steps over the byte that follows the second `%`.
    assert!(ListFormat::parse(b"%%%f").is_err());
    assert!(ListFormat::parse(b"abc").is_err());
    assert!(ListFormat::parse(b"").is_err());
    assert!(ListFormat::parse(b"%%").is_err());
}

#[test]
fn the_extensions_follow_the_version() {
    assert_eq!(file_extensions(false).len(), 20);
    let v5 = file_extensions(true);
    assert_eq!(v5.len(), 25);
    assert!(!v5.contains(&"si"));
    assert!(v5.contains(&"tf-lock"));
}

// Line WQA D40: the -logfile check counts the databases of `-list` when a letter opens them.
#[test]
fn the_opening_letters_are_the_ones_write_line_reads_from_the_database() {
    let dir = crate::utils::test_dir::TempDir::new(&format!(
        "losat-list-letters-{}",
        crate::utils::test_dir::process_id()
    ));
    let path = SearchPath::new(&dir, None, None);
    let mut quoted = b"\"".to_vec();
    quoted.extend_from_slice(dir.join("missing").as_os_str().as_encoded_bytes());
    quoted.push(b'"');
    let db = FoundDb {
        quoted,
        seqtype: SeqType::Protein,
    };
    for kind in (0..=u8::MAX).filter(|&kind| kind != b'%') {
        let format = ListFormat::parse(&[b'%', kind]).unwrap();
        let line = write_line(&format, &db, &path);
        match letter_opens(kind) {
            Some(false) => assert!(line.is_ok(), "%{}", kind as char),
            Some(true) => assert!(
                matches!(line, Err(ListStop::Ncbi(_, 2))),
                "%{} opens the missing database",
                kind as char
            ),
            None => assert!(
                matches!(&line, Err(ListStop::Ncbi(text, 1))
                    if text.starts_with(format!("{OPTIONS_ERROR} Unrecognized").as_bytes())),
                "%{}",
                kind as char
            ),
        }
    }
    assert!(!list_outfmt_opens(b"%f %p"));
    for fmt in [
        &b"%t"[..],
        b"%n",
        b"%l",
        b"%d",
        b"%U",
        b"%v",
        b"%f %t %x",
        b"%t %",
    ] {
        assert!(list_outfmt_opens(fmt), "{}", String::from_utf8_lossy(fmt));
    }
    // A letter it does not know ends the line before the letters after it; no `%` is an error.
    for fmt in [&b"%x %t"[..], b"%f %% %p", b"none", b"%%%t", b"%"] {
        assert!(!list_outfmt_opens(fmt), "{}", String::from_utf8_lossy(fmt));
    }
}
