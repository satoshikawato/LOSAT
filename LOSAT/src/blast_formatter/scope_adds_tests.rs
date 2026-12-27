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
