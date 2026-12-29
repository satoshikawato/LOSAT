//! The identity table of `mask_handle`: every probe of NCBI BLAST+ 2.17.0 (`tests/seqdb/mask_ids/
//! README.md`) as a mask Seq-id, the database Seq-id that NCBI's FASTA parse gives, and whether
//! NCBI matched them.

use super::*;
use crate::seqid::model::{Dbtag, GiimportId, IdPat, ObjectId, PatentSeqId, PdbSeqId};
use ParsedSeqId as P;

fn b(s: &str) -> Vec<u8> {
    s.as_bytes().to_vec()
}
/// Textseq-id: accession, version, name, release ("" = unset).
fn tx(acc: &str, ver: Option<i32>, name: &str, rel: &str) -> TextseqId {
    let opt = |s: &str| (!s.is_empty()).then(|| b(s));
    TextseqId {
        accession: opt(acc),
        version: ver,
        name: opt(name),
        release: opt(rel),
    }
}
fn lstr(s: &str) -> ParsedSeqId {
    P::Local(ObjectId::Str(b(s)))
}
fn gnl(db: &str, tag: ObjectId) -> ParsedSeqId {
    P::General(Dbtag { db: b(db), tag })
}
fn pat(seqid: i32, country: &str, number: PatentNumber, doc_type: Option<&str>) -> ParsedSeqId {
    P::Patent(PatentSeqId {
        seqid,
        cit: IdPat {
            country: b(country),
            id: number,
            doc_type: doc_type.map(b),
        },
    })
}
fn pdb(mol: &str, chain: Option<i32>, rel: Option<Date>, chain_id: Option<&str>) -> ParsedSeqId {
    P::Pdb(PdbSeqId {
        mol: b(mol),
        chain,
        rel,
        chain_id: chain_id.map(b),
    })
}
fn year(year: i32, month: Option<i32>, season: Option<&str>) -> Option<Date> {
    Some(Date::Std(DateStd {
        year,
        month,
        day: None,
        season: season.map(b),
        hour: None,
        minute: None,
        second: None,
    }))
}
fn giim(id: i32, db: Option<&str>) -> ParsedSeqId {
    P::Giim(GiimportId {
        id,
        db: db.map(b),
        release: None,
    })
}

#[derive(Debug, PartialEq)]
enum E {
    Same,
    Apart,
    /// Found in the Giim tree (`range_set`), not by a key.
    Tree,
}

/// (probe case, mask Seq-id, database Seq-id as NCBI's FASTA parse gives it, NCBI 2.17.0).
fn table() -> Vec<(&'static str, ParsedSeqId, ParsedSeqId, E)> {
    let gb_ay100001 = P::Genbank(tx("AY100001", Some(1), "", ""));
    let sp = P::Swissprot(tx("P12345", Some(1), "NAME_HUMAN", "reviewed"));
    let tr = P::Swissprot(tx("Q9XYZ1", Some(1), "Q9XYZ1_HUMAN", "unreviewed"));
    let pdb_1abc_a = pdb("1ABC", Some(65), None, Some("A"));
    vec![
        ("v01", P::Gi(123), P::Gi(123), E::Same),
        ("v27", P::Gi(124), P::Gi(123), E::Apart),
        (
            "v02",
            P::Other(tx("NC_000002", Some(2), "", "")),
            P::Other(tx("NC_000002", Some(2), "", "")),
            E::Same,
        ),
        (
            "v03",
            P::Other(tx("nc_000002", Some(2), "", "")),
            P::Other(tx("NC_000002", Some(2), "", "")),
            E::Same,
        ),
        (
            "v04",
            P::Other(tx("NC_000002", None, "", "")),
            P::Other(tx("NC_000002", Some(2), "", "")),
            E::Apart,
        ),
        (
            "v12",
            P::Other(tx("NC_000003", Some(1), "", "")),
            P::Other(tx("NC_000003", Some(1), "foo", "")),
            E::Apart,
        ),
        (
            "v13",
            P::Other(tx("NC_000003", Some(1), "foo", "")),
            P::Other(tx("NC_000003", Some(1), "foo", "")),
            E::Same,
        ),
        (
            "n01",
            P::Embl(tx("AY100001", Some(1), "", "")),
            gb_ay100001.clone(),
            E::Same,
        ),
        (
            "n02",
            P::Ddbj(tx("ay100001", Some(1), "", "")),
            gb_ay100001.clone(),
            E::Same,
        ),
        (
            "n03",
            P::Genbank(tx("AY100001", Some(1), "", "x")),
            gb_ay100001.clone(),
            E::Apart,
        ),
        (
            "n04",
            P::Embl(tx("AY000000", Some(1), "", "")),
            P::Genbank(tx("AY000000", Some(1), "", "")),
            E::Apart,
        ),
        (
            "n05",
            P::Genbank(tx("ay000000", Some(1), "", "")),
            P::Genbank(tx("AY000000", Some(1), "", "")),
            E::Same,
        ),
        (
            "n06",
            P::Embl(tx("ABCDE12345", Some(1), "", "")),
            P::Genbank(tx("ABCDE12345", Some(1), "", "")),
            E::Apart,
        ),
        (
            "n07",
            P::Genbank(tx("abcde12345", Some(1), "", "")),
            P::Genbank(tx("ABCDE12345", Some(1), "", "")),
            E::Same,
        ),
        (
            "n08",
            P::Embl(tx("AY100002", Some(1), "LOC2", "")),
            P::Genbank(tx("AY100002", Some(1), "LOC2", "")),
            E::Apart,
        ),
        (
            "n09",
            P::Genbank(tx("ay100002", Some(1), "loc2", "")),
            P::Genbank(tx("AY100002", Some(1), "LOC2", "")),
            E::Same,
        ),
        (
            "n10",
            P::Genbank(tx("AY100002", Some(1), "", "")),
            P::Genbank(tx("AY100002", Some(1), "LOC2", "")),
            E::Apart,
        ),
        (
            "n11",
            P::Genbank(tx("AJ100001", Some(1), "", "")),
            P::Embl(tx("AJ100001", Some(1), "", "")),
            E::Same,
        ),
        (
            "n12",
            P::Embl(tx("AY100003", None, "", "")),
            P::Genbank(tx("AY100003", None, "", "")),
            E::Same,
        ),
        (
            "n13",
            P::Embl(tx("AY100003", Some(1), "", "")),
            P::Genbank(tx("AY100003", None, "", "")),
            E::Apart,
        ),
        (
            "n14",
            P::Genbank(tx("BK100001", Some(1), "", "")),
            P::Tpg(tx("BK100001", Some(1), "", "")),
            E::Apart,
        ),
        (
            "n15",
            P::Tpg(tx("bk100001", Some(1), "", "")),
            P::Tpg(tx("BK100001", Some(1), "", "")),
            E::Same,
        ),
        (
            "n16",
            P::Tpe(tx("BK100001", Some(1), "", "")),
            P::Tpg(tx("BK100001", Some(1), "", "")),
            E::Apart,
        ),
        (
            "n17",
            P::Other(tx("nc_000000", Some(1), "", "")),
            P::Other(tx("NC_000000", Some(1), "", "")),
            E::Same,
        ),
        (
            "n18",
            P::Embl(tx("ay0123456", Some(1), "", "")),
            P::Genbank(tx("AY0123456", Some(1), "", "")),
            E::Same,
        ),
        (
            "n19",
            P::Embl(tx("AY1234567890", Some(1), "", "")),
            P::Genbank(tx("AY1234567890", Some(1), "", "")),
            E::Apart,
        ),
        (
            "n20",
            P::Genbank(tx("ay1234567890", Some(1), "", "")),
            P::Genbank(tx("AY1234567890", Some(1), "", "")),
            E::Same,
        ),
        (
            "n21",
            P::Genbank(tx("AY100001", Some(2), "", "")),
            gb_ay100001.clone(),
            E::Apart,
        ),
        (
            "n22",
            P::Genbank(tx("", None, "LOC2", "")),
            P::Genbank(tx("AY100002", Some(1), "LOC2", "")),
            E::Apart,
        ),
        (
            "v10",
            P::Local(ObjectId::Id(5)),
            P::Local(ObjectId::Id(5)),
            E::Same,
        ),
        ("v11", lstr("5"), P::Local(ObjectId::Id(5)), E::Apart),
        ("n23", P::Local(ObjectId::Id(5)), lstr("05"), E::Apart),
        ("n24", lstr("05"), lstr("05"), E::Same),
        ("v06", lstr("ABC"), lstr("abc"), E::Same),
        ("n26", lstr("caa12345.1"), lstr("CAA12345.1"), E::Same),
        (
            "n27",
            P::Embl(tx("CAA12345", Some(1), "", "")),
            lstr("CAA12345.1"),
            E::Apart,
        ),
        (
            "v08",
            gnl("MYDB", ObjectId::Str(b("tag1"))),
            gnl("mydb", ObjectId::Str(b("tag1"))),
            E::Same,
        ),
        (
            "v09",
            gnl("mydb", ObjectId::Str(b("TAG1"))),
            gnl("mydb", ObjectId::Str(b("tag1"))),
            E::Same,
        ),
        (
            "v22",
            gnl("db2", ObjectId::Id(123)),
            gnl("db2", ObjectId::Id(123)),
            E::Same,
        ),
        (
            "v23",
            gnl("db2", ObjectId::Str(b("123"))),
            gnl("db2", ObjectId::Id(123)),
            E::Apart,
        ),
        (
            "n28",
            gnl("DB3", ObjectId::Str(b("abc12345"))),
            gnl("db3", ObjectId::Str(b("ABC12345"))),
            E::Same,
        ),
        (
            "n29",
            gnl("Db3", ObjectId::Str(b("ab12"))),
            gnl("db3", ObjectId::Str(b("AB12"))),
            E::Same,
        ),
        (
            "n30",
            gnl("db3", ObjectId::Id(123)),
            gnl("db3", ObjectId::Str(b("00123"))),
            E::Apart,
        ),
        (
            "n31",
            gnl("DB3", ObjectId::Str(b("00123"))),
            gnl("db3", ObjectId::Str(b("00123"))),
            E::Same,
        ),
        (
            "n32",
            gnl("db3", ObjectId::Str(b("ABC012345"))),
            gnl("db3", ObjectId::Str(b("ABC12345"))),
            E::Apart,
        ),
        ("n33", P::Gibbsq(123), P::Gibbsq(123), E::Same),
        ("n34", P::Gibbmt(123), P::Gibbsq(123), E::Apart),
        ("n35", P::Gibbmt(77), P::Gibbmt(77), E::Same),
        ("n36", giim(7, None), giim(7, None), E::Tree),
        ("n37", giim(7, Some("x")), giim(7, None), E::Tree),
        ("n39", giim(8, Some("x")), giim(7, None), E::Tree),
        (
            "n46",
            pat(1, "us", PatentNumber::Number(b("re33188")), None),
            pat(1, "US", PatentNumber::Number(b("RE33188")), None),
            E::Same,
        ),
        (
            "n47",
            pat(1, "US", PatentNumber::Number(b("RE33188")), Some("A")),
            pat(1, "US", PatentNumber::Number(b("RE33188")), None),
            E::Same,
        ),
        (
            "n48",
            pat(1, "US", PatentNumber::AppNumber(b("RE33188")), None),
            pat(1, "US", PatentNumber::Number(b("RE33188")), None),
            E::Apart,
        ),
        (
            "n49",
            pat(2, "US", PatentNumber::Number(b("RE33188")), None),
            pat(1, "US", PatentNumber::Number(b("RE33188")), None),
            E::Apart,
        ),
        (
            "n50b",
            pat(7, "ep", PatentNumber::Number(b("0238993")), None),
            pat(7, "EP", PatentNumber::Number(b("0238993")), None),
            E::Same,
        ),
        (
            "p01",
            P::Swissprot(tx("P12345", Some(1), "NAME_HUMAN", "")),
            sp.clone(),
            E::Apart,
        ),
        (
            "p02",
            P::Swissprot(tx("P12345", Some(1), "NAME_HUMAN", "reviewed")),
            sp.clone(),
            E::Same,
        ),
        (
            "p03",
            P::Swissprot(tx("p12345", Some(1), "name_human", "reviewed")),
            sp.clone(),
            E::Same,
        ),
        (
            "p04",
            P::Swissprot(tx("P12345", Some(1), "NAME_HUMAN", "Reviewed")),
            sp.clone(),
            E::Apart,
        ),
        (
            "p05",
            P::Swissprot(tx("P12345", Some(1), "NAME_HUMAN", "unreviewed")),
            sp.clone(),
            E::Apart,
        ),
        (
            "p06",
            P::Swissprot(tx("P12345", Some(1), "", "")),
            sp.clone(),
            E::Apart,
        ),
        (
            "p07",
            P::Swissprot(tx("Q9XYZ1", Some(1), "Q9XYZ1_HUMAN", "unreviewed")),
            tr.clone(),
            E::Same,
        ),
        (
            "p08",
            P::Swissprot(tx("Q9XYZ1", Some(1), "Q9XYZ1_HUMAN", "reviewed")),
            tr.clone(),
            E::Apart,
        ),
        (
            "p09",
            P::Pir(tx("", None, "s12345", "")),
            P::Pir(tx("", None, "S12345", "")),
            E::Same,
        ),
        (
            "p10",
            P::Pir(tx("S12345", None, "", "")),
            P::Pir(tx("", None, "S12345", "")),
            E::Apart,
        ),
        (
            "p11",
            P::Prf(tx("", None, "1234567a", "")),
            P::Prf(tx("", None, "1234567A", "")),
            E::Same,
        ),
        (
            "p35",
            P::Embl(tx("aab10001", Some(1), "", "")),
            P::Genbank(tx("AAB10001", Some(1), "", "")),
            E::Same,
        ),
        (
            "v19",
            pdb("1ABC", None, None, Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "v20",
            pdb("1abc", None, None, Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p12",
            pdb("1abc", Some(65), None, None),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p13",
            pdb("1ABC", Some(66), None, Some("A")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p14",
            pdb("1abc", Some(66), None, Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p15",
            pdb("1ABC", Some(321), None, None),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p16",
            pdb("1ABC", Some(-191), None, None),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p17",
            pdb("1ABC", None, year(2000, None, None), Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p18",
            pdb("1ABC", None, Some(Date::Str(b("2000"))), Some("A")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p19",
            pdb("1ABC", None, year(2000, None, Some("spring")), Some("A")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p20",
            pdb("1ABC", None, year(2000, Some(13), None), Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p21",
            pdb("1ABC", None, year(2000, Some(16), None), Some("A")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p22",
            pdb("1ABC", None, year(0, None, None), Some("A")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p23",
            pdb("1ABC", None, None, Some("a")),
            pdb_1abc_a.clone(),
            E::Apart,
        ),
        (
            "p24",
            pdb("1ABC", Some(66), year(1999, None, None), Some("A")),
            pdb_1abc_a.clone(),
            E::Same,
        ),
        (
            "p25",
            pdb("abcd", None, None, Some("B")),
            pdb("ABCD", Some(66), None, Some("B")),
            E::Apart,
        ),
        (
            "p26",
            pdb("Abcd", None, None, Some("B")),
            pdb("ABCD", Some(66), None, Some("B")),
            E::Same,
        ),
        (
            "p27",
            pdb("1xyzw", None, None, Some("C")),
            pdb("1XYZW", Some(67), None, Some("C")),
            E::Apart,
        ),
        (
            "p28",
            pdb("1xyzW", None, None, Some("C")),
            pdb("1XYZW", Some(67), None, Some("C")),
            E::Same,
        ),
        (
            "p29",
            pdb("2ABC", None, None, Some("AB")),
            pdb("2ABC", None, None, Some("AB")),
            E::Same,
        ),
        (
            "p30",
            pdb("2ABC", Some(65), None, Some("AB")),
            pdb("2ABC", None, None, Some("AB")),
            E::Apart,
        ),
        (
            "p31",
            pdb("2abc", None, None, Some("AB")),
            pdb("2ABC", None, None, Some("AB")),
            E::Same,
        ),
        (
            "p32",
            pdb("3ABC", None, None, None),
            pdb("3ABC", None, None, None),
            E::Same,
        ),
        (
            "p33",
            pdb("3ABC", Some(32), None, None),
            pdb("3ABC", None, None, None),
            E::Apart,
        ),
        (
            "p34",
            pdb("3abc", None, None, None),
            pdb("3ABC", None, None, None),
            E::Same,
        ),
        // source only (no FASTA form): general integer tags around 0, GI 0
        (
            "src-gnl0",
            gnl("db", ObjectId::Id(0)),
            gnl("DB", ObjectId::Id(0)),
            E::Same,
        ),
        (
            "src-gnl0-1",
            gnl("db", ObjectId::Id(0)),
            gnl("db", ObjectId::Id(-1)),
            E::Apart,
        ),
        ("src-gi0", P::Gi(0), P::Gi(0), E::Same),
    ]
}

fn relation(mask: &ParsedSeqId, db: &ParsedSeqId) -> E {
    match (mask_handle_key(mask), mask_handle_key(db)) {
        (Err(_), _) | (_, Err(_)) => E::Tree,
        (Ok(Some(a)), Ok(Some(b))) if a == b => E::Same,
        _ => E::Apart,
    }
}

#[test]
fn ncbi_handle_table() {
    for (case, mask, db, expected) in table() {
        assert_eq!(relation(&mask, &db), expected, "{case}: {mask:?} vs {db:?}");
    }
}

#[test]
fn neither_accession_nor_name_is_a_new_handle() {
    let id = P::Genbank(tx("", Some(1), "", "x"));
    assert_eq!(mask_handle_key(&id), Ok(None));
}

// Line RG-XT item pp-names-distinct-bioseq, the reader's handle store: the compact form of a key
// (`compact_handle_key_into`) is equal for two Seq-ids exactly where their keys are, over every
// Seq-id of the probe table and ids whose lengths and numbers take one or more LEB128 bytes
// (127, 128 and 300 letters; numbers below 0, 0, 63, 64 and the ends of `i32`, whose zigzag code
// takes 5 bytes where a key takes 4: a number of 4 bytes or more is rare in an id).
#[test]
fn compact_forms_are_equal_exactly_where_keys_are() {
    let mut ids: Vec<ParsedSeqId> = table()
        .into_iter()
        .flat_map(|(_, mask, db, _)| [mask, db])
        .collect();
    for len in [127, 128, 300] {
        let name = "n".repeat(len);
        ids.push(P::Genbank(tx("AB123456", Some(1), &name, "")));
        ids.push(P::Genbank(tx("AB123456", Some(1), &format!("{name}x"), "")));
        ids.push(lstr(&name));
    }
    for number in [i32::MIN, -65, -64, -1, 0, 1, 63, 64, 65, 127, 128, i32::MAX] {
        ids.push(P::Local(ObjectId::Id(number)));
        ids.push(gnl("db", ObjectId::Id(number)));
        ids.push(P::Genbank(tx("AB123456", Some(number), "N", "")));
        ids.push(P::Genbank(tx("AB123456", Some(number), "", "")));
    }
    let forms: Vec<(Option<Vec<u8>>, Option<Vec<u8>>)> = ids
        .iter()
        .map(|id| {
            let mut compact = Vec::new();
            let made = matches!(compact_handle_key_into(id, &mut compact), Ok(true));
            (mask_handle_key(id).ok().flatten(), made.then_some(compact))
        })
        .collect();
    for (id, (key, compact)) in ids.iter().zip(&forms) {
        assert_eq!(key.is_some(), compact.is_some(), "{id:?}");
    }
    for (a, (key_a, compact_a)) in ids.iter().zip(&forms) {
        for (b, (key_b, compact_b)) in ids.iter().zip(&forms) {
            if key_a.is_some() && key_b.is_some() {
                assert_eq!(key_a == key_b, compact_a == compact_b, "{a:?} vs {b:?}");
            }
        }
    }
    let mut compact = Vec::new();
    assert_eq!(
        compact_handle_key_into(&P::Genbank(tx("AB123456", Some(1), "", "")), &mut compact),
        Ok(true)
    );
    assert_eq!(compact.len(), 13, "gb|AB123456.1| in 13 bytes");
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1581-1628
// A form read back (`AccessionForm`): its id without name and release has the form of that id made
// anew, and `FindReverseMatch`'s rule holds between the forms (the tree, the accession without
// case, the version or none).
#[test]
fn accession_forms_read_back_what_the_text_tree_matches() {
    let form = |id: &ParsedSeqId| {
        let mut form = Vec::new();
        assert_eq!(compact_handle_key_into(id, &mut form), Ok(true), "{id:?}");
        form
    };
    let long = "n".repeat(300);
    for (acc, version) in [
        ("AB123456", 1),
        ("JAAAAA010000001", 7),
        ("AB123456", i32::MIN),
    ] {
        for (name, release) in [("N", ""), (long.as_str(), "R"), ("", "R")] {
            let named = form(&P::Embl(tx(acc, Some(version), name, release)));
            let bare = form(&P::Embl(tx(acc, Some(version), "", "")));
            let named_form = AccessionForm::of(&named).unwrap();
            let bare_form = AccessionForm::of(&bare).unwrap();
            assert_eq!(named_form.nameless(), Some(bare.clone()));
            assert_eq!(bare_form.nameless(), None);
            assert!(named_form.reverse_matches(&bare_form));
            assert!(bare_form.reverse_matches(&named_form));
        }
    }
    let matches = |of: &ParsedSeqId, held: &ParsedSeqId| {
        let (of, held) = (form(of), form(held));
        AccessionForm::of(&of)
            .unwrap()
            .reverse_matches(&AccessionForm::of(&held).unwrap())
    };
    let one = P::Genbank(tx("AB123456", Some(1), "N", ""));
    assert!(matches(&one, &P::Ddbj(tx("ab123456", Some(1), "M", ""))));
    assert!(matches(&one, &P::Genbank(tx("AB123456", None, "", ""))));
    assert!(!matches(&P::Genbank(tx("AB123456", None, "N", "")), &one));
    assert!(!matches(
        &one,
        &P::Genbank(tx("AB123456", Some(2), "N", ""))
    ));
    assert!(!matches(&one, &P::Other(tx("AB123456", Some(1), "N", ""))));
    assert!(!matches(&one, &P::Genbank(tx("AB123457", Some(1), "", ""))));
    // An id without a version has no such synonym; a name alone and other ids are no accession's.
    let unversioned = form(&P::Genbank(tx("AB123456", None, "N", "")));
    assert_eq!(AccessionForm::of(&unversioned).unwrap().nameless(), None);
    for other in [P::Genbank(tx("", None, "N", "")), P::Gi(5), lstr("abc")] {
        assert!(AccessionForm::of(&form(&other)).is_none(), "{other:?}");
    }
}

#[test]
fn handle_order_packed() {
    // n56-n58: gi 123 (m_Packed 123) after ref|NC_000001.1| (m_Packed 1);
    // n59-n62: gi 5 = AY000005.1 (5 = 5) and local/general strings (0 = 0) tie: address order.
    let p = |id: &ParsedSeqId| mask_handle_packed(id);
    assert_eq!(p(&P::Gi(123)), 123);
    assert_eq!(p(&P::Other(tx("NC_000001", Some(1), "", ""))), 1);
    assert_eq!(p(&P::Genbank(tx("AY000005", Some(1), "", ""))), 5);
    assert_eq!(p(&P::Genbank(tx("AY0123456", Some(1), "", ""))), 123456);
    assert_eq!(p(&lstr("abc")), 0);
    assert_eq!(p(&gnl("db9", ObjectId::Str(b("xy")))), 0);
    assert_eq!(p(&gnl("db3", ObjectId::Str(b("ABC12345")))), 12345);
    assert_eq!(p(&gnl("db3", ObjectId::Str(b("x000")))), -1);
    assert_eq!(p(&gnl("db", ObjectId::Id(0))), -1);
    assert_eq!(p(&gnl("db", ObjectId::Id(7))), 7);
}
#[test]
fn unpacked_handles_come_last() {
    // One less than `m_Packed`, as an unsigned number: ref|NC_000001.1| (1) before gi|123, both
    // before the unpacked ones (0); a negative packed value (a general tag at or below 0 packs to
    // id - 1, a zero digit value to -1) wraps to the top of the range, just below the unpacked
    // ones.
    assert!(mask_handle_order(1) < mask_handle_order(123));
    assert!(mask_handle_order(123) < mask_handle_order(-1));
    assert!(mask_handle_order(-1) < mask_handle_order(0));
}

/// `AsString()` of the handle of `id` whose info `first` made, as NCBI's `duplicate Bioseq id`
/// exception writes it (NCBI BLAST+ 2.17.0 psiblast `-in_pssm`, line RG D3-1 fix round 5
/// `r5/out_ids5/ncbi/`: the case of each pair, `one_*`).
fn text(first: &ParsedSeqId, id: &ParsedSeqId) -> String {
    assert_eq!(mask_handle_key(first), mask_handle_key(id), "one handle");
    let mut out = Vec::new();
    crate::seqid::label::fasta(&handle_seq_id(first, id), &mut out);
    String::from_utf8(out).unwrap()
}

#[test]
fn the_handles_seq_id_is_its_infos_with_the_case_of_its_own() {
    // lcl_case, gnl_db_case, gnl_tag_case, gnl_id_dbcase, gnl_packed_case: the letters' case.
    assert_eq!(text(&lstr("Query_1"), &lstr("QUERY_1")), "lcl|QUERY_1");
    let tag = |s: &str| ObjectId::Str(b(s));
    assert_eq!(text(&gnl("DB", tag("x")), &gnl("db", tag("x"))), "gnl|db|x");
    assert_eq!(
        text(&gnl("DB", tag("Xy")), &gnl("DB", tag("xY"))),
        "gnl|DB|xY"
    );
    assert_eq!(
        text(&gnl("Db", ObjectId::Id(7)), &gnl("dB", ObjectId::Id(7))),
        "gnl|dB|7"
    );
    assert_eq!(
        text(&gnl("DB", tag("ABC123456")), &gnl("db", tag("abc123456"))),
        "gnl|db|abc123456"
    );
    // lcl_long_case_tail: past the 64th letter the info's case stays; gnl_long_case_tail counts
    // the database's letters first.
    let long = "Abcdefghij".repeat(7);
    let tail = format!("{}{}", &long[..66], long[66..].to_ascii_uppercase());
    let all = long.to_ascii_uppercase();
    assert_eq!(text(&lstr(&long), &lstr(&tail)), format!("lcl|{long}"));
    assert_eq!(
        text(&lstr(&long), &lstr(&all)),
        format!("lcl|{}{}", &all[..64], &long[64..])
    );
    assert_eq!(
        text(&gnl("DB", tag(&long)), &gnl("DB", tag(&tail))),
        format!("gnl|DB|{long}")
    );
    // gb_acc_case, gb_ddbj_case, emb_gb, tpg_case, ref_case, sp_acc_only_case: a packed
    // accession takes its own case and the info's alternative.
    let acc = |a: &str| tx(a, Some(1), "", "");
    assert_eq!(
        text(&P::Genbank(acc("AAA00001")), &P::Ddbj(acc("aAa00001"))),
        "gb|aAa00001.1|"
    );
    assert_eq!(
        text(&P::Embl(acc("AAA00001")), &P::Genbank(acc("AAA00001"))),
        "emb|AAA00001.1|"
    );
    assert_eq!(
        text(&P::Other(acc("NP_000549")), &P::Other(acc("np_000549"))),
        "ref|np_000549.1|"
    );
    // gb_plain_case: a plain accession takes its own case; gb_name_case, sp_name_case,
    // prf_name_case: a name keeps the info's.
    assert_eq!(
        text(&P::Genbank(acc("ABCDEFG1")), &P::Genbank(acc("abcdefg1"))),
        "gb|abcdefg1.1|"
    );
    assert_eq!(
        text(
            &P::Genbank(tx("", None, "ABC", "")),
            &P::Genbank(tx("", None, "abc", ""))
        ),
        "gb||ABC"
    );
    assert_eq!(
        text(
            &P::Swissprot(tx("P69905", Some(2), "HBA_HUMAN", "")),
            &P::Swissprot(tx("P69905", Some(2), "hba_human", ""))
        ),
        "sp|P69905.2|HBA_HUMAN"
    );
    // pat_country_case, pat_number_case, pat_doctype: the info's patent.
    let number = |n: &str| PatentNumber::Number(b(n));
    assert_eq!(
        text(
            &pat(1, "US", number("123"), None),
            &pat(1, "us", number("123"), None)
        ),
        "pat|US|123|1"
    );
    assert_eq!(
        text(
            &pat(1, "US", number("RE33188"), None),
            &pat(1, "US", number("re33188"), None)
        ),
        "pat|US|RE33188|1"
    );
    // A PDB id is its own (review 4c `ps.one_pdb_molcase`: `pdb|1abc|A | pdb|1ABC|A`).
    assert_eq!(
        text(
            &pdb("1ABC", Some(65), None, None),
            &pdb("1abc", Some(65), None, None)
        ),
        "pdb|1abc|A"
    );
}

// The packed tree's info (seq_id_tree.hpp:359-388): one for every accession of a prefix (without
// case), digit count and version, across GenBank, EMBL and DDBJ; any other Seq-id's info is its
// handle's.
#[test]
fn a_packed_accession_shares_the_info_of_its_prefix_digits_and_version() {
    let info = |id: &ParsedSeqId| mask_info_key(id).unwrap().unwrap();
    let gb1 = P::Genbank(tx("AB000001", Some(1), "", ""));
    assert_eq!(info(&gb1), info(&P::Ddbj(tx("ab000002", Some(1), "", ""))));
    assert_eq!(info(&gb1), info(&P::Embl(tx("AB999999", Some(1), "", ""))));
    assert_ne!(
        info(&gb1),
        info(&P::Genbank(tx("AB000001", Some(2), "", "")))
    );
    assert_ne!(info(&gb1), info(&P::Genbank(tx("AB000001", None, "", ""))));
    assert_ne!(
        info(&gb1),
        info(&P::Genbank(tx("AB1000001", Some(1), "", "")))
    );
    assert_ne!(
        info(&gb1),
        info(&P::Genbank(tx("AC000001", Some(1), "", "")))
    );
    assert_ne!(info(&gb1), info(&P::Tpg(tx("AB000001", Some(1), "", ""))));
    for id in [
        P::Swissprot(tx("P12345", None, "ABC_HUMAN", "")),
        lstr("rec1"),
        P::Gi(5),
        gnl("db", ObjectId::Id(7)),
    ] {
        assert_eq!(mask_info_key(&id), mask_handle_key(&id), "{id:?}");
    }
}

#[test]
fn which_handles_write_their_own_seq_id() {
    let acc = |a: &str| tx(a, Some(1), "", "");
    let own = [
        lstr("Query_1"),
        lstr(&"a".repeat(64)),
        gnl("DB", ObjectId::Str(b("x"))),
        P::Gi(5),
        P::Gibbsq(7),
        giim(5, Some("x")),
        pdb("1abc", Some(65), None, None),
        P::Other(acc("NP_000549")),
        P::Tpg(acc("DAA00001")),
        P::Genbank(acc("ABCDEFG1")),
        P::Genbank(tx("", Some(1), "", "")),
        pat(1, "12", PatentNumber::Number(b("123")), None),
    ];
    for id in &own {
        assert!(handle_fasta_is_own(id), "{id:?}");
    }
    let shown = [
        lstr(&"a".repeat(65)),
        gnl("DB", ObjectId::Str(b(&"a".repeat(63)))),
        P::Genbank(acc("AAA00001")),
        P::Embl(acc("AAA00001")),
        P::Ddbj(acc("AAA00001")),
        P::Genbank(tx("", None, "ABC", "")),
        P::Swissprot(tx("P69905", Some(2), "HBA_HUMAN", "")),
        pat(1, "US", PatentNumber::Number(b("123")), None),
    ];
    for id in &shown {
        assert!(!handle_fasta_is_own(id), "{id:?}");
    }
}

#[test]
fn the_giim_tree_finds_the_first_handle_not_equal() {
    // seq_id_tree.cpp:2926-2941: two equal `giim` ids are two handles, another `db` finds the first.
    let id = |db: &str| GiimportId {
        id: 5,
        db: Some(b(db)),
        release: None,
    };
    let mut tree = GiimTree::default();
    let (a, new_a) = tree.find_or_create(&id("x"));
    let (b2, new_b) = tree.find_or_create(&id("x"));
    let (c, new_c) = tree.find_or_create(&id("y"));
    assert!(new_a && new_b && !new_c);
    assert_ne!(a, b2);
    assert_eq!(c, a);
    assert_eq!(tree.made_from(5, c), &id("x"));
    tree.drop_handle(5, a);
    assert_eq!(tree.find(&id("y")), Some(b2));
}

#[test]
fn the_pdb_handle_seq_id_keeps_the_id_but_for_a_normalized_chain() {
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3293-3346
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3408-3464
    // The handle's Seq-id is the id with the chain that `Normalize` gives where it builds the id
    // anew. The cases are those of probe 2 of line RG-KB item 12: NCBI BLAST+ 2.17.0 loads the
    // record whose stored id is its handle's Seq-id, and writes `Unknown` for the others.
    let chain_of = |id: &ParsedSeqId| match id {
        P::Pdb(pdb) => pdb_handle_seq_id(pdb).chain,
        _ => unreachable!(),
    };
    let loads = [
        pdb("1AB1", Some(127), None, None),
        pdb("1AB1", Some(-128), None, None),
        pdb("1AB1", Some(-5), None, None),
        pdb("1AB1", Some(65), None, None),
        pdb("1AB1", None, None, None),
        // A chain-id with an upper-case molecule and no date is not built anew.
        pdb("1AB1", Some(66), None, Some("A")),
        pdb("1AB1", Some(65), None, Some("a")),
        // A date that does not normalize keeps the id as it is.
        pdb("1ab1", Some(66), Some(Date::Str(b("2000"))), Some("A")),
        pdb("1ab1", Some(66), year(2000, Some(16), None), Some("A")),
    ];
    for id in &loads {
        let P::Pdb(own) = id else { unreachable!() };
        assert_eq!(chain_of(id), own.chain, "{id:?}");
        assert_eq!(&P::Pdb(pdb_handle_seq_id(own)), id, "{id:?}");
    }
    let unknown = [
        (pdb("1AB1", Some(321), None, None), 65),
        (pdb("1AB1", Some(-191), None, None), 65),
        (pdb("1AB1", Some(383), None, None), 127),
        (pdb("1AB1", Some(200), None, None), -56),
        (pdb("1AB1", Some(128), None, None), -128),
        (pdb("1AB1", Some(255), None, None), -1),
        (pdb("1AB1", Some(-129), None, None), 127),
        // A lower-case molecule letter, or a date that normalizes, builds the id anew: the chain
        // becomes `chain-id[0]`.
        (pdb("1ab1", Some(66), None, Some("A")), 65),
        (pdb("1AB1", Some(66), year(2000, None, None), Some("A")), 65),
        (pdb("1Ab1", Some(5), None, Some("B")), 66),
    ];
    for (id, chain) in &unknown {
        let P::Pdb(own) = id else { unreachable!() };
        let handle = pdb_handle_seq_id(own);
        assert_eq!(handle.chain, Some(*chain), "{id:?}");
        // The rest is the id's own: molecule case, chain-id and date as stored.
        assert_eq!(
            P::Pdb(PdbSeqId {
                chain: own.chain,
                ..handle
            }),
            *id
        );
    }
    // The handle's Seq-id of a handle that another id of the same key made is still the id's own
    // but for the chain (`handle_seq_id`).
    assert_eq!(
        handle_seq_id(
            &pdb("1AB1", Some(65), None, Some("A")),
            &pdb("1AB1", Some(321), None, None)
        ),
        pdb("1AB1", Some(65), None, None)
    );
}

/// The entries of `held`: tree, upper-case accession and the moment of its first note.
fn unpacked_entries(held: &UnpackedAccessions) -> Vec<(u8, Vec<u8>, u32)> {
    held.held
        .iter()
        .flat_map(|(tree, accessions)| {
            accessions
                .iter()
                .map(|(accession, &noted)| (*tree, accession.to_vec(), noted))
        })
        .collect()
}

/// `UnpackedAccessions::add_ids` adds only the tree and accession pairs it does not hold: a
/// repeated note (in any letter case) keeps the moment of the first note, which the lookups of
/// every moment since see (`blocks_until`), and a new pair after a repeat takes its own moment.
#[test]
fn unpacked_accessions_keep_the_first_note_of_each_tree_and_accession() {
    let gb = |acc: &str, name: &str| P::Genbank(tx(acc, None, name, ""));
    let sp = |acc: &str, name: &str| P::Swissprot(tx(acc, Some(1), name, ""));
    let (gb_tree, sp_tree) = (handle_tree(&gb("X", "")), handle_tree(&sp("X", "")));
    // A packed accession (`gb|AB000011|`) is no entry; the start set is at moment 0.
    let mut held = UnpackedAccessions::of_ids(&[gb("ABXY", ""), gb("AB000011", "")]);
    assert_eq!(unpacked_entries(&held), [(gb_tree, b("ABXY"), 0)]);
    held.add_ids(&[sp("P01234", "NAME_HUMAN"), gb("abxy", "")]);
    let first = held.now();
    let after_first = unpacked_entries(&held);
    assert_eq!(
        after_first,
        [(gb_tree, b("ABXY"), 0), (sp_tree, b("P01234"), first)]
    );
    // Repeated notes, also in another letter case and within one note: no entry changes.
    held.add_ids(&[sp("P01234", "NAME_HUMAN"), sp("p01234", "OTHER")]);
    held.add_ids(&[gb("ABXY", ""), sp("P01234", "NAME_HUMAN")]);
    let repeated = held.now();
    assert!(first < repeated);
    assert_eq!(unpacked_entries(&held), after_first);
    assert!(!held.blocks_until(sp_tree, b"P", first - 1));
    assert!(held.blocks_until(sp_tree, b"p", first));
    // A new pair after the repeats, first noted in lower case: its own moment, upper case; the
    // same accession in another tree is another pair.
    held.add_ids(&[sp("q99999", "NAME_MOUSE"), gb("P01234", "NAME")]);
    let new = held.now();
    held.add_ids(&[sp("Q99999", "NAME_MOUSE")]);
    assert_eq!(
        unpacked_entries(&held),
        [
            (gb_tree, b("ABXY"), 0),
            (gb_tree, b("P01234"), new),
            (sp_tree, b("P01234"), first),
            (sp_tree, b("Q99999"), new),
        ]
    );
    assert!(!held.blocks_until(sp_tree, b"Q", repeated));
    assert!(held.blocks_until(sp_tree, b"Q", new));
    assert!(!held.blocks_until(gb_tree, b"P", repeated));
    // The start set does not depend on the order of its pairs.
    assert_eq!(
        UnpackedAccessions::of_ids(&[gb("ABXY", ""), sp("p01234", "N"), gb("abxy", "")]),
        UnpackedAccessions::of_ids(&[sp("P01234", "N"), gb("ABXY", "")])
    );
}

/// `UnpackedAccessions::in_trees` keeps the accessions of its trees alone, from the start set and
/// from every later note, so a lookup in another tree sees none; a note of only other trees'
/// ids is still a moment (`now`).
#[test]
fn unpacked_accessions_in_trees_keep_their_trees_alone() {
    let gb = |acc: &str, name: &str| P::Genbank(tx(acc, None, name, ""));
    let sp = |acc: &str, name: &str| P::Swissprot(tx(acc, Some(1), name, ""));
    let (gb_tree, sp_tree) = (handle_tree(&gb("X", "")), handle_tree(&sp("X", "")));
    let start = [gb("ABXY", ""), sp("P01234", "NAME_HUMAN")]
        .iter()
        .filter_map(unpacked_accession)
        .collect::<Vec<_>>();
    let mut held = UnpackedAccessions::in_trees(1 << gb_tree, start.clone());
    assert!(held.keeps(gb_tree) && !held.keeps(sp_tree));
    assert_eq!(unpacked_entries(&held), [(gb_tree, b("ABXY"), 0)]);
    held.add_ids(&[sp("Q99999", "NAME_MOUSE")]);
    assert_eq!(held.now(), 1);
    held.add_ids(&[sp("Q88888", "NAME_RAT"), gb("CDXY", "")]);
    assert_eq!(
        unpacked_entries(&held),
        [(gb_tree, b("ABXY"), 0), (gb_tree, b("CDXY"), 2)]
    );
    assert!(!held.blocks(sp_tree, b"P") && !held.blocks(sp_tree, b"Q"));
    assert!(held.blocks(gb_tree, b"CD"));
    // Every tree: `of`, the same entries as `in_trees` of all.
    assert_eq!(
        UnpackedAccessions::of(start.clone()),
        UnpackedAccessions::in_trees(u32::MAX, start)
    );
    assert!(UnpackedAccessions::of([]).keeps(sp_tree));
}

/// `unpacked_accession_of_key` reads from a handle key (`mask_handle_key_into`) the tree and
/// accession that `unpacked_accession` gives for its id (in the key's lower case), and nothing for
/// a packed accession, a name alone or an id of another tree.
#[test]
fn unpacked_accession_of_key_reads_the_key_of_each_unpacked_id() {
    let ids = [
        P::Genbank(tx("ABXY", None, "NAMEY", "")),
        P::Genbank(tx("ABXY", Some(2), "", "")),
        P::Swissprot(tx("P01234", Some(1), "NAME_HUMAN", "")),
        P::Pir(tx("CD99", None, "", "rel")),
        P::Prf(tx("", None, "AB12", "")),
        P::Genbank(tx("AB000011", Some(1), "", "")),
        lstr("ABXY"),
        P::Gi(6),
    ];
    for id in &ids {
        let mut key = Vec::new();
        assert_eq!(mask_handle_key_into(id, &mut key), Ok(true), "{id:?}");
        let read = unpacked_accession_of_key(&key)
            .map(|(tree, accession)| (tree, accession.to_ascii_uppercase().into_boxed_slice()));
        assert_eq!(read, unpacked_accession(id), "{id:?}");
    }
    let mut key = Vec::new();
    assert_eq!(mask_handle_key_into(&ids[0], &mut key), Ok(true));
    assert_eq!(
        unpacked_accession_of_key(&key),
        Some((handle_tree(&ids[0]), &b"abxy"[..]))
    );
    // A key cut inside its accession (tree, `L`, alternative, presence, length, two letters).
    assert_eq!(unpacked_accession_of_key(&key[..10]), None);
    assert_eq!(unpacked_accession_of_key(&[]), None);
}

// Fuzz h7 183 and d7 72 of line RG-XT item pp-names-distinct-bioseq: a query that NCBI reads as an
// earlier one is written as that one, so that its own type is no second type of the info
// (`emb|X.1|`, then `dbj|X.1|`); it makes the info where no Seq-id did before.
#[test]
fn an_unshown_type_mixes_no_info_but_makes_one() {
    let mixed = |notes: &[(&ParsedSeqId, bool)]| {
        let mut types = super::InfoTypes::default();
        for &(id, shown) in notes {
            let written = super::TypesWritten::All;
            types.note((std::slice::from_ref(id), id), written, (false, shown));
        }
        types.mixed().is_some()
    };
    let (embl, ddbj, other) = (
        &P::Embl(tx("KCW99999", Some(1), "", "")),
        &P::Ddbj(tx("KCW99999", Some(1), "", "")),
        &P::Genbank(tx("KCW99998", Some(1), "", "")),
    );
    assert!(mixed(&[(embl, true), (ddbj, true)]));
    assert!(!mixed(&[(embl, true), (ddbj, false)]));
    assert!(mixed(&[(embl, true), (ddbj, false), (other, true)]));
    assert!(mixed(&[(ddbj, false), (other, true)]));
}

// Fuzz s3d 602 and s2d 1663 of line RG-XT item pp-names-distinct-bioseq: the handle of a Seq-id has
// the type that made its info; one with a name has an info of its own.
#[test]
fn a_seq_id_has_the_type_that_made_its_info() {
    let ddbj = |accession, name| P::Ddbj(tx(accession, Some(1), name, ""));
    let genbank = P::Genbank(tx("KCW99999", Some(1), "", ""));
    let mut types = super::InfoTypes::default();
    for id in [&genbank, &ddbj("KCW99999", "")] {
        let written = super::TypesWritten::SeqAlignIds;
        types.note((std::slice::from_ref(id), id), written, (false, true));
    }
    let gives = |id: &P| types.gives_other_type(std::slice::from_ref(&genbank), id);
    assert!(!gives(&genbank));
    assert!(gives(&ddbj("KCW99999", "")) && gives(&ddbj("KCW99998", "")));
    assert!(!gives(&ddbj("KCW99999", "KCNA")) && !gives(&ddbj("AB999999", "")));
    // A record whose named id made no info does not tell that one came before the query's id.
    let named = [ddbj("KCW99999", "KCNA")];
    assert!(!types.gives_other_type(&named, &ddbj("KCW99999", "")));
}

// Line RG-XT item pp-names-distinct-bioseq: an info with two types counts where the output writes one
// of its Seq-ids, whichever of them, in either order.
#[test]
fn an_info_with_two_types_counts_where_the_output_writes_one_of_its_ids() {
    use super::TypesWritten;
    let (embl, genbank) = (
        P::Embl(tx("KCW99999", Some(1), "", "")),
        P::Genbank(tx("KCW99998", Some(1), "", "")),
    );
    let gi_and = |id: &P| ([P::Gi(6), id.clone()], P::Gi(6));
    let own = |id: &P| ([P::Gi(6), id.clone()], id.clone());
    for (written, records, mixes) in [
        (TypesWritten::None, [own(&embl), own(&genbank)], false),
        (
            TypesWritten::SeqAlignIds,
            [gi_and(&embl), gi_and(&genbank)],
            false,
        ),
        (
            TypesWritten::SeqAlignIds,
            [gi_and(&embl), own(&genbank)],
            true,
        ),
        (
            TypesWritten::SeqAlignIds,
            [own(&embl), gi_and(&genbank)],
            true,
        ),
        (TypesWritten::SeqAlignIds, [own(&embl), own(&embl)], false),
        (TypesWritten::All, [gi_and(&embl), gi_and(&genbank)], true),
    ] {
        let mut types = super::InfoTypes::default();
        for (ids, seq_align_id) in &records {
            types.note((ids, seq_align_id), written, (false, true));
        }
        assert_eq!(types.mixed().is_some(), mixes, "{written:?} {records:?}");
        if mixes {
            assert_eq!(types.mixed(), Some(&genbank));
        }
    }
}
