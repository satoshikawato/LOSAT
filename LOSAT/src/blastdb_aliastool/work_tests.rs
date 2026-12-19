use super::*;

#[test]
fn split_names_keeps_empty_pieces_of_a_text_with_names() {
    // NCBI 2.17.0: `-dblist 'in/p4  in/q4'` writes `DBLIST "in/p4" "" "in/q4" ` (probe D08 of
    // row RG-D2a) and `-dblist ' in/p4'` writes `DBLIST "" "in/p4" ` (D17); `-vdblist ''` writes
    // nothing (V04).
    assert_eq!(
        split_names(b"in/p4  in/q4"),
        [b"in/p4".as_slice(), b"", b"in/q4"]
    );
    assert_eq!(split_names(b" in/p4"), [b"".as_slice(), b"in/p4"]);
    assert_eq!(split_names(b"a "), [b"a".as_slice(), b""]);
    assert!(split_names(b"").is_empty());
    // NCBI 2.17.0 (case K10d_dblist_two of tests/non_utf8_names): the names keep their bytes.
    assert_eq!(split_names(b"q4 d\xe9/p4"), [b"q4".as_slice(), b"d\xe9/p4"]);
}

#[test]
fn gi_ids_skip_comments_and_lines_that_do_not_convert() {
    // NCBI 2.17.0 (probe G03): ` 102`, `103 `, `abc`, `12x` and an Int8 overflow are skipped;
    // a negative, a zero and a 33-bit GI are kept, in the file's order.
    let text = b"101\n#102\n\n 102\n103 \nabc\n12x\n-5\n0\n4294967297\n99999999999999999999\n";
    assert_eq!(gi_ids(text), [101, -5, 0, 4_294_967_297]);
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:196-208
// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:90-104
// `NcbiGetlineEOL` ends a line at `\n` on Linux, so the `\r` stays in it and `StringToInt8` fails;
// on macOS (`NCBI_OS_DARWIN`) at `\r` or `\n`, a `\r\n` being one end; on Windows it drops the
// `\r` before the `\n`.
#[test]
fn gi_ids_read_crlf_ends_as_ncbi_getline_eol_does_on_the_host() {
    // NCBI 2.17.0 on Linux (probe G06): a list with CRLF ends converts no GI. On Windows and macOS
    // the lines are `101` and `102`, which convert.
    let want: &[i64] = match LineEnds::HOST {
        LineEnds::Unix => &[],
        LineEnds::Darwin | LineEnds::Windows => &[101, 102],
    };
    assert_eq!(gi_ids(b"101\r\n102\r\n"), want);
}

#[test]
fn exclude_model_is_the_low_bit_of_the_int() {
    assert!(exclude_model(1));
    assert!(exclude_model(3));
    assert!(exclude_model(-1));
    assert!(!exclude_model(0));
    assert!(!exclude_model(2));
}
