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

// The next test calls the packing by four and through the table directly, whose letters count with
// any LOSAT_X_ARCHPACK value; it and the test of the counters after it take this lock, so that it
// cannot add to the counters while the other reads them.
static PACKING: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// LOSAT_X_ARCHPACK: the packing four letters (`ncbi2na`) or two (`ncbi4na`) at a time gives the
/// bytes of the packing one letter at a time (`=0`) for every byte at every position of a group of
/// four, every length up to 9 around each, and random sequences of A, C, G, T in either case with
/// and without one other byte (an ambiguity code, `U`, `-`, a control byte or a byte above 0x7F)
/// at a random place.
#[test]
fn the_packing_by_four_gives_the_packing_by_letter() {
    let _one_at_a_time = PACKING.lock().unwrap_or_else(|e| e.into_inner());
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

/// LOSAT_X_ARCHPACK, with the `xstats` feature: by default `pack_nucleotides` packs a sequence of
/// A, C, G and T four letters a byte and one with an N through the table, and `pack_ncbi4na`
/// (blast_formatter's loader, whose run prints no exit line) through the table; with `=0` none of
/// them does. The counters are the process's: the test takes `PACKING`, so the test that calls the
/// packers directly cannot add to them between the two loads; the other tests of the library pack
/// through the switch, so with `=0` they add nothing, and by default they only add, far fewer
/// letters than the 4,194,304 of each sequence here, so they cannot make up for a path that packed
/// nothing.
#[cfg(feature = "xstats")]
#[test]
fn the_default_packs_by_four_and_through_the_table() {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    let _one_at_a_time = PACKING.lock().unwrap_or_else(|e| e.into_inner());
    let length = 1 << 22;
    let acgt = b"ACGT".repeat(length / 4);
    let mut with_n = acgt.clone();
    with_n[length / 2] = b'N';
    let cases: [(&str, &AtomicU64, &dyn Fn()); 3] = [
        ("pack_nucleotides, A C G T", &X_ARCHPACK_NCBI2NA, &|| {
            pack_nucleotides(&acgt);
        }),
        ("pack_nucleotides, an N", &X_ARCHPACK_NCBI4NA, &|| {
            pack_nucleotides(&with_n);
        }),
        ("pack_ncbi4na", &X_ARCHPACK_NCBI4NA, &|| {
            pack_ncbi4na(&acgt);
        }),
    ];
    for (name, counter, pack) in cases {
        let before = counter.load(Relaxed);
        pack();
        let added = counter.load(Relaxed) - before;
        if x_archpack() {
            assert!(added >= length as u64, "{name}: {added}");
        } else {
            assert_eq!(added, 0, "{name}");
        }
    }
}
