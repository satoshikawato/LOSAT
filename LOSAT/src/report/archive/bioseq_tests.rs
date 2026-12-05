use super::*;

/// The `DefLine` field is the raw line through `NStr::PrintableString` (fasta.cpp:601) in the
/// default `fNewLine_Quote` mode: a line feed, which only a record the library builds can
/// hold, is written as `\n`.
#[test]
fn the_defline_field_quotes_a_line_feed() {
    let mut buf = Vec::new();
    let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
    let bioseq = BioseqInput {
        id: "Query_1",
        ids: None,
        seq_loc: None,
        defline: std::borrow::Cow::Borrowed(b">a\nb"),
        title: b"a",
        letters: b"MKV",
        protein: true,
    };
    write_bioseq(&mut enc, &bioseq);
    assert_eq!(enc.error(), None);
    let text = String::from_utf8(buf).unwrap();
    assert!(text.contains(r#"str ">a\nb""#), "{text}");
}

#[test]
fn nucleotides_pack_into_two_or_four_bits() {
    assert_eq!(pack_nucleotides(b"ACGT"), (true, vec![0b0001_1011]));
    assert_eq!(pack_nucleotides(b"acgta"), (true, vec![0b0001_1011, 0]));
    // N makes the whole sequence ncbi4na: A=1 C=2 N=15 T=8.
    assert_eq!(pack_nucleotides(b"ACNT"), (false, vec![0x12, 0xf8]));
    assert_eq!(pack_nucleotides(b"RYK"), (false, vec![0x5a, 0xc0]));
}

/// LOSAT_X_ARCHPACK: the packing four letters (`ncbi2na`) or two (`ncbi4na`) at a time gives the
/// bytes of the packing one letter at a time (`=0`) for every byte at every position of a group of
/// four, every length up to 9 around each, and random sequences of A, C, G, T in either case with
/// and without one other byte (an ambiguity code, `U`, `-`, a control byte or a byte above 0x7F)
/// at a random place.
#[test]
fn the_packing_by_four_gives_the_packing_by_letter() {
    let check = |letters: &[u8]| {
        assert_eq!(
            pack_nucleotides_by_four(letters),
            pack_nucleotides_by_letter(letters),
            "{letters:?}"
        );
        assert_eq!(
            pack_ncbi4na_by_table(letters),
            pack_ncbi4na_by_letter(letters),
            "{letters:?}"
        );
    };
    check(b"");
    for byte in 0..=u8::MAX {
        for length in 1..=9 {
            for at in 0..length {
                let mut letters = b"ACGTacgta"[..length].to_vec();
                letters[at] = byte;
                check(&letters);
            }
        }
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..2000 {
        let length = (next() % 300) as usize;
        let mut letters: Vec<u8> = (0..length)
            .map(|_| b"ACGTacgt"[(next() % 8) as usize])
            .collect();
        check(&letters);
        if length > 0 {
            let at = (next() % length as u64) as usize;
            letters[at] = b"NRYKMSWBDHVU-\x01\xe9n"[(next() % 16) as usize];
            check(&letters);
        }
    }
}
