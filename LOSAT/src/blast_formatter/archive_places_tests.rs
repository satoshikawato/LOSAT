//! Unit tests for the Bioseqs that `blast_formatter -outfmt 11` writes in the places of an
//! archive's request (`archive_places`). NCBI's own bytes: rows `d75_*_11` of
//! `tests/blast_formatter/cases.d/wqa-ar-out11.tsv`.

use std::ffi::OsString;

const TTL: &str = include_str!("../../tests/blast_formatter/in/d75_ttl.asn");

fn archive_of(input: &str) -> (i32, String, String) {
    let words = ["-archive", "-", "-outfmt", "11"].map(OsString::from);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&words, &mut input.as_bytes(), &mut out, &mut err);
    let text = |bytes| String::from_utf8(bytes).unwrap();
    (status, text(out), text(err))
}

/// The text of the `-subject` Bioseq of `TTL` titled `s1 first record`, and all before and after
/// the two unequal Bioseqs of `gb||LOCUSY`.
fn parts() -> (&'static str, &'static str, &'static str) {
    let place = |text: &str| TTL.find(text).unwrap();
    let start = TTL[..place("name \"LOCUSY\"")]
        .rfind("\n        {")
        .unwrap()
        + 1;
    let second = start + TTL[start..].find("\n        },\n").unwrap() + "\n        },\n".len();
    let end = place("\n      },\n      algorithm-options");
    (&TTL[..start], &TTL[start..second], &TTL[end..])
}

/// 100 pairs of unequal copies of one id: every place holds the first added copy, also past the
/// 64th Bioseq, where NCBI writes a later copy in places by where it lies in memory
/// (`PD-LOSAT-NCBI-DEFECTS` exception of the Owner's Q-2182-HEAP=A).
#[test]
fn every_place_holds_the_first_added_copy() {
    let (head, bioseq, tail) = parts();
    let copy = |pair: usize, title: &str| {
        let id = format!("name \"LOC{pair}\"");
        let bioseq = bioseq.replace("name \"LOCUSY\"", &id);
        bioseq.replace("s1 first record", &format!("{title} of {pair}"))
    };
    let pairs = |second: &str| {
        let copies = (0..100).map(|pair| copy(pair, "first") + &copy(pair, second));
        let all = copies.collect::<String>();
        [head, all.strip_suffix(",\n").unwrap(), tail].concat()
    };
    let (status, out, err) = archive_of(&pairs("second"));
    assert_eq!((status, err.as_str()), (0, ""));
    assert_eq!(out, archive_of(&pairs("first")).1);
    assert_eq!(out.matches("first of 99").count(), 4);
}

/// Unequal copies are refused in a later search of the archive, whose Bioseqs NCBI adds in the
/// order of their addresses; equal ones are written.
#[test]
fn unequal_copies_are_refused_in_a_later_search() {
    let equal = TTL.replace("s2 second record", "s1 first record");
    let (status, _, err) = archive_of(&[&equal, TTL].concat());
    assert_eq!(status, 1, "{err}");
    assert!(err.contains(super::UNEQUAL_COPIES), "{err}");
    let one = archive_of(&equal).1;
    let (status, out, _) = archive_of(&[equal.as_str(), &equal].concat());
    assert!((status, out) == (0, [one.as_str(), &one].concat()));
}
