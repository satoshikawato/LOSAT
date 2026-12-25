//! Tests of the features of a feature Seq-table's rows (`table_row`), each against the Seq-feat
//! that NCBI's setters make, written as ASN.1 text.

use super::super::view::V;
use super::{FeatTable, RowEnd, RowRefusal};
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::{read_document, table::named, Value};

fn read(name: &str, ty: u16, text: &str) -> Value {
    let (value, posts) = read_document(format!("{name} ::= {text}").as_bytes(), ty, Names::PSSM);
    assert!(posts.is_empty());
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

/// A gene table of two rows on `q`, 5..8 and 10..13, with the columns `columns`.
fn table(columns: &str) -> Value {
    read(
        "Seq-table",
        named::SEQ_TABLE,
        &format!(
            "{{ feat-type 1, num-rows 2, columns {{
                {{ header {{ field-id 1 }}, default id local str \"q\" }},
                {{ header {{ field-id 3 }}, data int {{ 4, 9 }} }},
                {{ header {{ field-id 4 }}, data int {{ 7, 12 }} }},
                {columns} }} }}"
        ),
    )
}

fn column(name: &str, value: &str) -> String {
    format!("{{ header {{ field-name \"{name}\" }}{value} }}")
}

/// Row 1 of `table(columns)` against the Seq-feat of the members `before` and `after` its location.
fn check(columns: &str, before: &str, after: &str) {
    let table = table(columns);
    let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
        .unwrap()
        .expect("a feature table");
    assert_eq!((rows.rows(), rows.sorted()), (2, false));
    assert!(!rows.is_disabled(1).unwrap());
    let row = rows.feature(1);
    assert!(
        row.end.is_none() && row.posts.is_empty(),
        "{columns}: {row:?}"
    );
    let feat = read(
        "Seq-feat",
        named::SEQ_FEAT,
        &format!("{{ {before}, location int {{ from 9, to 12, id local str \"q\" }}{after} }}"),
    );
    assert_eq!(row.feat, feat, "{columns}");
}

#[test]
fn a_plain_row_is_its_feature() {
    check(
        &column("data.gene.locus", ", data string { \"a\", \"b\" }"),
        "data gene { locus \"b\" }",
        "",
    );
}

#[test]
fn setters_add_to_one_feature() {
    let columns = [
        column("data.gene.locus", ", data string { \"a\", \"b\" }"),
        // The second name keeps the variant; a list takes one element per column.
        column("data.gene.syn", ", default string \"s1\""),
        column("data.gene.syn", ", default string \"s2\""),
        column("comment", ", default string \"c\""),
        column("no.such.field", ", default string \"x\""),
        column("Q.note", ", default string \"n\""),
        column("D.db", ", default int 5"),
        column("E.a.b", ", default int 6"),
        column("E.a.c", ", default string \"t\""),
        column("E.type", ", default int 1"),
    ]
    .join(",");
    let table = table(&columns);
    let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
        .unwrap()
        .expect("a feature table");
    let row = rows.feature(1);
    assert!(row.end.is_none() && row.posts.is_empty(), "{row:?}");
    // `ext` has no type here, which its text must have: added to compare.
    let mut feat = row.feat;
    let mut ext = feat.take_member(9).expect("ext");
    ext.set_member(1, super::label(b"t"));
    feat.set_member(9, ext);
    assert_eq!(
        feat,
        read(
            "Seq-feat",
            named::SEQ_FEAT,
            "{ data gene { locus \"b\", syn { \"s1\", \"s2\" } }, comment \"c\",
               location int { from 9, to 12, id local str \"q\" },
               qual { { qual \"note\", val \"n\" } },
               ext { type str \"t\", data {
                 { label str \"a\", data fields {
                   { label str \"b\", data int 6 }, { label str \"c\", data str \"t\" } } },
                 { label str \"type\", data int 1 } } },
               dbxref { { db \"db\", tag id 5 } } }"
        )
    );
}

#[test]
fn a_row_ends_with_its_reason() {
    let end = |columns: &str| {
        let table = table(columns);
        let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
            .unwrap()
            .expect("a feature table");
        rows.feature(0).end
    };
    // NCBI BLAST+ 2.17.0 runs p13 and p15 of the line's probe (`probe2`).
    let Some(RowEnd::Exception(e)) = end(&column("Q.note", "")) else {
        panic!("a touched qual throws");
    };
    assert_eq!(e.get_msg(), b"Incompatible Seq-feat field value: 0");
    assert_eq!(
        (e.site().line, e.kind()),
        (58, "CAnnotException::eOtherError")
    );
    let Some(RowEnd::Exception(e)) = end(&column("data.prot.desc", ", data int { 1, 2 }")) else {
        panic!("an integer is no string");
    };
    assert_eq!(e.get_msg(), b"incompatible value");
    assert_eq!(e.site().line, 1465);
    assert!(matches!(
        end(&column("location.int.from", ", default int 1")),
        Some(RowEnd::Refuse(RowRefusal::Location(_)))
    ));
}
