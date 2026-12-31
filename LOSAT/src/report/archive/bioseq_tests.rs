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
        letters: BioseqLetters::Ascii(b"MKV"),
        protein: true,
        hist: false,
    };
    write_bioseq(&mut enc, &bioseq, &mut |_| {});
    assert_eq!(enc.error(), None);
    let text = String::from_utf8(buf).unwrap();
    assert!(text.contains(r#"str ">a\nb""#), "{text}");
}

/// The trimmed lines of the `hist { ... }` member of each Bioseq of the ASN.1 text `text`.
fn hist_lines(text: &str) -> Vec<Vec<String>> {
    let mut hists = Vec::new();
    let mut lines = text.lines().map(str::trim);
    while let Some(line) = lines.next() {
        if line != "hist {" {
            continue;
        }
        let mut hist = vec![line.to_string()];
        let mut depth = 1;
        for line in lines.by_ref() {
            depth += line.matches('{').count();
            depth -= line.matches('}').count();
            hist.push(line.to_string());
            if depth == 0 {
                break;
            }
        }
        hists.push(hist);
    }
    hists
}

// NCBI BLAST+ 2.17.0 `blastn -query tiny.fa -subject tinys.fa -parse_deflines -outfmt 11` (line
// RG-XT unit U11, `lead111/U11/probe/tiny.asn`, the local release build): the `hist` of each query
// Bioseq, where `tiny.fa` is the three records below. A range of the plus strand has no strands, one
// of the minus strand (`c40-10`) the strands plus and minus; the old id is written as the Seq-id it
// is (`other`); `z:0-5` starts at 2^32 - 1, written as the `TSignedSeqPos` -1, and its length wraps
// in 32 bits to 4294967292 (`xCreateAlignment`, fasta.cpp:536-541).
#[test]
fn a_ranged_record_s_bioseq_holds_ncbi_s_seq_hist_alignment() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::report::archive::requests::RequestRecord;
    let fasta =
        b">rq:10-40 t\nACGT\n>ref|NM_000001.1:c40-10 r\nACGT\n>z:0-5 z\nACGT\n>plain p\nACGT\n";
    let config = ReaderConfig::query("BLASTN", false, false)
        .with_parse_deflines(true)
        .with_record_files(crate::api::input::RecordFiles::new(true, false));
    let mut source = FastaInputSource::from_bytes(&fasta[..], config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    let mut buf = Vec::new();
    let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
    for record in &records {
        write_bioseq(&mut enc, &record.bioseq(false), &mut |_| {});
    }
    assert_eq!(enc.error(), None);
    let text = String::from_utf8(buf).unwrap();
    let hist = |ids: &[&str], starts: [&str; 2], len: &str, minus: bool| {
        let mut lines = vec![
            "hist {",
            "assembly {",
            "{",
            "type partial,",
            "dim 2,",
            "segs denseg {",
            "dim 2,",
            "numseg 1,",
            "ids {",
        ];
        lines.extend_from_slice(ids);
        lines.extend(["},", "starts {"]);
        let first = format!("{},", starts[0]);
        lines.push(&first);
        lines.push(starts[1]);
        lines.extend(["},", "lens {", len]);
        if minus {
            lines.extend(["},", "strands {", "plus,", "minus"]);
        }
        lines.extend(["}", "}", "}", "}", "}"]);
        lines
            .iter()
            .map(|line| line.to_string())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        hist_lines(&text),
        [
            hist(
                &["local str \"Query_1\",", "local str \"rq\""],
                ["0", "9"],
                "31",
                false
            ),
            hist(
                &[
                    "local str \"Query_2\",",
                    "other {",
                    "accession \"NM_000001\",",
                    "version 1",
                    "}"
                ],
                ["0", "39"],
                "31",
                true
            ),
            hist(
                &["local str \"Query_3\",", "local str \"z\""],
                ["0", "-1"],
                "4294967292",
                true
            ),
        ],
        "{text}"
    );
}

// NCBI BLAST+ 2.17.0 `blastn -query <file> -subject <file> -outfmt 11`, with and without
// `-parse_deflines` (probe U11I of line RG-XT 2026-12-24 on `tests/db_search/pd_range_tab_q.fna`,
// rows `db.pd.blastn.range.tab.s.11` and `db.pd.blastn.range.tab.np.s.11`): a first word that a
// tab, `\v` or `\f` ends, with a title that repeats it, gives both readers the title `rq:10-40`, and
// the Bioseq holds the Seq-hist alignment only where `-parse_deflines` read the word as Seq-ids
// (review RVU11C F3: the writer told the two readings apart by the line and the title, and wrote
// the alignment without the option too). The alignment is the one of the line read
// (`rt:3-20<TAB>other words` with the title `other words`).
#[test]
fn only_a_record_read_with_the_ids_holds_the_seq_hist_alignment() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::report::archive::requests::RequestRecord;
    let fasta =
        b">rq:10-40\trq:10-40\nACGT\n>rv:c30-5\x0brv:c30-5\nACGT\n>rf:5-30\x0crf:5-30\nACGT\n\
                  >rt:3-20\tother words\nACGT\n";
    for parse_deflines in [false, true] {
        let config = ReaderConfig::query("BLASTN", false, false)
            .with_parse_deflines(parse_deflines)
            .with_record_files(crate::api::input::RecordFiles::new(true, false));
        let mut source = FastaInputSource::from_bytes(&fasta[..], config);
        let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
        let titles: Vec<&[u8]> = records.iter().map(|record| &record.title[..]).collect();
        let last: &[u8] = if parse_deflines {
            b"other words"
        } else {
            b"rt:3-20"
        };
        assert_eq!(
            titles,
            [&b"rq:10-40"[..], b"rv:c30-5", b"rf:5-30", last],
            "{parse_deflines}"
        );
        let mut buf = Vec::new();
        let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
        for record in &records {
            write_bioseq(&mut enc, &record.bioseq(false), &mut |_| {});
        }
        assert_eq!(enc.error(), None);
        let text = String::from_utf8(buf).unwrap();
        let hists = hist_lines(&text);
        if !parse_deflines {
            assert!(hists.is_empty(), "{text}");
            continue;
        }
        let old_ids: Vec<&str> = hists
            .iter()
            .map(|hist| {
                hist.iter()
                    .find(|line| line.starts_with("local str \"r"))
                    .map_or("", String::as_str)
            })
            .collect();
        assert_eq!(
            old_ids,
            [
                "local str \"rq\"",
                "local str \"rv\"",
                "local str \"rf\"",
                "local str \"rt\""
            ],
            "{text}"
        );
    }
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

/// A Bioseq of some megabytes of packed letters is written with its bytes handed on inside its
/// `Seq-data` (`hand_on`): the bytes are those of the Bioseq written whole, and the encoder's
/// buffer stays small, in each encoding of the archive.
#[test]
fn a_long_bioseq_is_handed_on_inside_its_letters() {
    use crate::report::archive::writer::FLUSH_BYTES;
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use crate::report::serial::asn_text::AsnTextEncoder;
    use crate::report::serial::encoder::Traced;
    use crate::report::serial::xml::XmlEncoder;
    let acgt = b"ACGT".repeat(1 << 21);
    let mut with_n = acgt.clone();
    with_n[1 << 20] = b'N';
    for letters in [&acgt, &with_n] {
        let bioseq = BioseqInput {
            id: "Subject_1",
            ids: None,
            seq_loc: None,
            defline: std::borrow::Cow::Borrowed(b">s"),
            title: b"s",
            letters: BioseqLetters::Ascii(letters),
            protein: false,
            hist: false,
        };
        macro_rules! check {
            ($name:literal, $new:expr) => {
                let mut whole = Vec::new();
                write_bioseq(&mut $new(&mut whole), &bioseq, &mut |_| {});
                assert!(whole.len() >= 2 << 20, "{}: {}", $name, whole.len());
                let (mut buf, mut handed) = (Vec::new(), Vec::new());
                let mut enc = $new(&mut buf);
                write_bioseq(&mut enc, &bioseq, &mut |enc| {
                    if enc.buffered() >= FLUSH_BYTES {
                        enc.flush_to(&mut handed, false).unwrap();
                    }
                });
                enc.flush_to(&mut handed, true).unwrap();
                assert_eq!(enc.error(), None);
                drop(enc);
                assert!(handed == whole, "{}: the bytes differ", $name);
                assert!(buf.capacity() <= 200_000, "{}: {}", $name, buf.capacity());
            };
        }
        check!("ASN.1 text", |buf| Traced::new(AsnTextEncoder::new(buf), 0)
            .passing());
        check!("ASN.1 binary", |buf| Traced::new(
            AsnBinaryEncoder::new(buf),
            0
        )
        .passing());
        check!("XML", |buf| Traced::xml(XmlEncoder::archive(buf), 0)
            .passing());
    }
}
