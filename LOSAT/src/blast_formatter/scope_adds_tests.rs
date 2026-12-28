//! The throw of a Bioseq of an archive's request that holds one Seq-id twice.

use std::ffi::OsString;

/// The fixture archive with the ids `query` and `subject` in its query's and its `-subject`
/// Bioseq's id lists, after their own local ids.
fn archive(query: &str, subject: &str) -> String {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bn.asn"
    ))
    .unwrap();
    // The first place of each id is its Bioseq's.
    text.replacen(
        "local str \"Query_1\"",
        &format!("local str \"Query_1\"{query}"),
        1,
    )
    .replacen(
        "local str \"Subject_1\"",
        &format!("local str \"Subject_1\"{subject}"),
        1,
    )
}

/// The run of `losat blast_formatter -outfmt <outfmt>` over `archive`.
fn run(archive: &str, outfmt: &str) -> (i32, Vec<u8>, String) {
    let line: Vec<OsString> = ["-archive", "-", "-outfmt", outfmt]
        .map(OsString::from)
        .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&line, &mut archive.as_bytes(), &mut out, &mut err);
    (status, out, String::from_utf8(err).unwrap())
}

/// Exit status 255 with the throw of `id` in the Bioseq that NCBI writes as `ids`.
#[track_caller]
fn throws(run: &(i32, Vec<u8>, String), id: &str, ids: &str) {
    let (status, _, err) = run;
    assert_eq!(*status, 255, "{err}");
    let text = format!("duplicate Bioseq id {id} present in\n  seq1: {ids}\n  seq2: {ids}\n");
    assert!(err.contains(&text), "{err}");
}

const GB: &str = ", genbank { accession \"AB000013\", version 2 }";
const EMB: &str = ", embl { accession \"AB000013\", version 2 }";

// NCBI BLAST+ 2.17.0 blast_formatter on these archives writes these messages, exit status 255.
#[test]
fn a_bioseq_that_holds_a_seq_id_twice_throws_as_it_is_added() {
    // In every format, before the first byte; a query's before a subject's.
    for outfmt in ["0", "5", "6", "11", "15", "17"] {
        let twice = run(
            &archive(", local str \"query_1\"", ", local str \"subject_1\""),
            outfmt,
        );
        throws(&twice, "lcl|query_1", "lcl|Query_1 | lcl|query_1");
        assert!(twice.1.is_empty(), "{outfmt}");
    }
    let subject = |query: &str, subject: &str| run(&archive(query, subject), "6");
    throws(
        &subject("", ", gi 5, gi 5"),
        "gi|5",
        "lcl|Subject_1 | gi|5 | gi|5",
    );
    // A name keeps the case of the id that made the record, an accession its own.
    let named = |name: &str, acc: &str| {
        format!(", genbank {{ name \"{name}\", accession \"{acc}\", version 2 }}")
    };
    throws(
        &subject(
            "",
            &[named("LOCN", "AB000013"), named("locn", "ab000013")].concat(),
        ),
        "gb|ab000013.2|LOCN",
        "lcl|Subject_1 | gb|AB000013.2|LOCN | gb|ab000013.2|LOCN",
    );
    // The same accession with a name is another id.
    let (status, _, err) = subject("", &[GB, &named("LOCN", "AB000013")].concat());
    assert_eq!((status, err.as_str()), (0, ""));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
// NCBI BLAST+ 2.17.0 blast_formatter on these archives.
#[test]
fn the_message_spells_an_accession_as_the_object_s_first_id_of_its_record() {
    let twice = [GB, EMB].concat();
    let gb = "lcl|Subject_1 | gb|AB000013.2| | gb|AB000013.2|";
    let emb = "lcl|Subject_1 | emb|AB000013.2| | emb|AB000013.2|";
    // Another accession of the record's prefix, digits and version gives its alternative too.
    let other = ", embl { accession \"AB000014\", version 2 }";
    for query in [EMB, other] {
        throws(&run(&archive(query, &twice), "6"), "emb|AB000013.2|", emb);
    }
    let version = ", embl { accession \"AB000014\", version 1 }";
    throws(&run(&archive(version, &twice), "6"), "gb|AB000013.2|", gb);
    // A first query without letters is not added.
    let text = archive(EMB, &twice);
    let start = text.find("repr raw").unwrap();
    let data = start + text[start..].find("seq-data").unwrap();
    let end = data + text[data..].find("'H").unwrap() + 2;
    let head = text[start..data].replace("repr raw", "repr virtual");
    let empty = [
        &text[..start],
        head.trim_end().trim_end_matches(','),
        &text[end..],
    ]
    .concat();
    throws(&run(&empty, "6"), "gb|AB000013.2|", gb);
    // The report of an earlier object is written, and its handles are gone.
    let earlier = archive("", EMB);
    let (_, first, _) = run(&earlier, "6");
    let both = run(&(earlier + &archive("", &twice)), "6");
    throws(&both, "gb|AB000013.2|", gb);
    assert_eq!(both.1, first);
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2926-2964
/// The handle of a `giim` id is one made from another Giimport-id of its number: an earlier
/// Bioseq's decides whether two equal ones share it. The earlier Bioseqs' ids are read only for
/// a Bioseq with two such ids of one number (review 17 of PR #2182, M4: 20,000 Bioseqs of two local ids each
/// took 36.8 s).
#[test]
fn only_two_giim_ids_ask_for_the_ids_of_the_earlier_bioseqs() {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, view::V};

    let giim = |release: &str| format!(", giim {{ id 7, release \"{release}\" }}");
    let (a, b) = (giim("a"), giim("b"));
    for (query, subject, status) in [
        // Two handles, and the scope finds neither again.
        ("", [&a[..], &a].concat(), 3),
        (&b[..], [&a[..], &a].concat(), 255),
        ("", [&a[..], &b].concat(), 255),
        (&b[..], a.clone(), 0),
    ] {
        let ran = run(&archive(query, &subject), "6");
        assert_eq!(ran.0, status, "{query:?} {subject:?}: {}", ran.2);
    }

    let read = |ids: &str| {
        let text = format!(
            "Bioseq ::= {{ id {{ local str \"s\"{ids} }}, inst {{ repr raw, mol aa, length 4, \
             seq-data ncbieaa \"MKVL\" }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    // How many earlier ids a Bioseq with the ids `ids` reads, and whether it repeats one.
    let asked = |ids: &str| {
        let (value, other) = (read(ids), read(&b));
        let (bioseq, other) = (V::new(named::BIOSEQ, &value), V::new(named::BIOSEQ, &other));
        let mut asked = 0;
        let earlier = Bioseq::of(other).ids().inspect(|_| asked += 1);
        let repeated = super::repeated_id(Bioseq::of(bioseq), earlier).is_some();
        (asked, repeated)
    };
    assert_eq!(asked(", local str \"t\""), (0, false));
    assert_eq!(asked(", local str \"S\""), (0, true));
    assert_eq!(asked(&a), (0, false));
    assert_eq!(asked(&[&a[..], &a].concat()), (2, true));
    assert_eq!(asked(&[&a[..], ", giim { id 8 }"].concat()), (0, false));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2926-2941
/// The setup reads each `-subject` Bioseq by its best id, and the scope never finds the first
/// Giimport-id of a number again (review 21 of PR #2182, M3 d: 77 reports of NCBI BLAST+ 2.17.0's
/// blast_formatter end so, exit status 3, and no other of the 152 with a `giim` id).
#[test]
fn a_subject_whose_best_id_is_the_first_giim_of_its_number_is_not_found() {
    let (plain, db) = (", giim { id 7 }", ", giim { id 7, db \"x\" }");
    for (query, subject, found) in [
        ("", plain, false),
        ("", db, false),
        // The query's is the first: the same one is not found, another one is.
        (plain, plain, false),
        (db, plain, true),
        (", giim { id 8 }", plain, false),
        // The best id is another one, or the first of the best rank.
        ("", ", giim { id 7 }, gi 5", true),
        ("", ", gibbsq 7, giim { id 7 }", true),
    ] {
        for outfmt in ["0", "6", "11"] {
            let (status, out, err) = run(&archive(query, subject), outfmt);
            let unknown = err.contains("Cannot resolve gim|7: unknown");
            let ran = (status == 0, unknown);
            assert_eq!(ran, (found, !found), "{query} {subject} {outfmt}: {err}");
            if !found {
                assert_eq!((status, out.is_empty()), (3, true), "{outfmt}: {err}");
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:478-489
/// Review 17 of PR #2182, M3: the formats of one document for all objects add a later object's
/// queries before its report (rows `d75_q2_5`, `d75_q2_15`); a message that an earlier object's
/// ids can spell is refused. Review 18, M3: of two `giim` ids the earlier objects decide only where
/// the ids have one number and one of the objects held a `giim` id.
#[test]
fn a_later_query_of_a_structured_document_that_holds_a_seq_id_twice_throws() {
    let first = archive("", "");
    let after =
        |first: &str, query: &str, outfmt| run(&[first, &archive(query, "")[..]].concat(), outfmt);
    let then = |query: &str, outfmt| after(&first, query, outfmt);
    let shared = ", giim { id 7 }, giim { id 7, release \"b\" }";
    let equal = ", giim { id 7 }, giim { id 7 }";
    let apart = ", giim { id 7 }, giim { id 8 }";
    // The query's best id is GenBank's, without its local id.
    let gb = |giims: &str| {
        let text = archive(&[GB, giims].concat(), "");
        text.replacen("local str \"Query_1\", ", "", 1)
    };
    let with_giim = gb(", giim { id 9 }");
    for outfmt in ["5", "15"] {
        let twice = then(", local str \"query_1\"", outfmt);
        throws(&twice, "lcl|query_1", "lcl|Query_1 | lcl|query_1");
        // The report ends as it stood after the first object.
        if outfmt == "15" {
            assert_eq!(twice.1, b"{\n\"BlastOutput2\": [\n");
        } else {
            let whole = run(&first, outfmt).1;
            assert!(whole.starts_with(&twice.1) && twice.1.ends_with(b"</Iteration>"));
        }
        let twice = then(shared, outfmt);
        throws(&twice, "gim|7", "lcl|Query_1 | gim|7 | gim|7");
        for (first, query, what) in [
            (
                &first,
                &[GB, EMB].concat()[..],
                "spelled by an earlier object's id",
            ),
            (&with_giim, shared, "two Giimport-ids of one number"),
            (&with_giim, equal, "two Giimport-ids of one number"),
        ] {
            let (status, _, err) = after(first, query, outfmt);
            assert_eq!(status, 1, "{err}");
            assert!(err.contains(what), "{err}");
        }
        for (first, query) in [(&first, equal), (&first, apart), (&with_giim, apart)] {
            let (status, _, err) = run(&[&first[..], &gb(query)].concat(), outfmt);
            assert_eq!(status, 0, "{query} {outfmt}: {err}");
        }
    }
}
