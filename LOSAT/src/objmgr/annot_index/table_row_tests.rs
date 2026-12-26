//! Tests of the features of a feature Seq-table's rows (`table_row`), each against the Seq-feat
//! that NCBI's setters make, written as ASN.1 text.

use super::super::view::V;
use super::super::Refusal;
use super::{BadType, FeatTable, Row, RowEnd, RowRefusal};
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::{
    read_document,
    table::{member, named},
    Value,
};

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

/// A column of the field-id `id`.
fn by_id(id: u32, value: &str) -> String {
    format!("{{ header {{ field-id {id} }}{value} }}")
}

/// A column of the field-id `id` and a name.
fn by_id_name(id: u32, name: &str, value: &str) -> String {
    format!("{{ header {{ field-id {id}, field-name \"{name}\" }}{value} }}")
}

/// The feature of `row` of a table of two rows whose columns are `columns`.
fn row_of(columns: &[String], row: u64) -> Row {
    let table = read(
        "Seq-table",
        named::SEQ_TABLE,
        &format!(
            "{{ feat-type 1, num-rows 2, columns {{ {} }} }}",
            columns.join(",")
        ),
    );
    let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
        .unwrap()
        .expect("a feature table");
    rows.feature(row)
}

/// Row 1 of `table` with a region `r` and `columns` against `r` and the text of `members`, the
/// members of a Seq-feat between `data` and `location`, and of `after`, those after it.
fn check_region(columns: &[String], members: &str, after: &str) {
    let columns = [&[by_id(31, ", default string \"r\"")][..], columns].concat();
    check(
        &columns.join(","),
        &format!("data region \"r\"{members}"),
        after,
    );
}

/// The row `row` of `table` with `column` alone.
fn feature(column: &str, row: u64) -> Row {
    let table = table(column);
    let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
        .unwrap()
        .expect("a feature table");
    rows.feature(row)
}

/// The exception that ends `row`: its message, line and class.
#[track_caller]
fn throws(row: Row, message: &str, line: u32, kind: &str) {
    let Some(RowEnd::Exception(e)) = row.end else {
        panic!("no exception ({message}): {row:?}");
    };
    assert_eq!(
        (
            String::from_utf8_lossy(e.get_msg()).as_ref(),
            e.site().line,
            e.kind()
        ),
        (message, line, kind)
    );
}

#[track_caller]
fn refused(row: Row, refusal: RowRefusal) {
    let Some(RowEnd::Refuse(got)) = row.end else {
        panic!("no refusal ({refusal:?}): {row:?}");
    };
    assert_eq!(got, refusal);
}

const ANNOT: &str = "CAnnotException::eOtherError";
const INVALID: &str = "CSerialException::eInvalidData";
const OVERFLOW: &str = "CSerialException::eOverflow";
const TABLE_TYPE: &str = "CSeqTableException::eIncompatibleValueType";

#[test]
fn field_ids_set_their_fields() {
    check_region(
        &[by_id(23, ", data string { \"a\", \"b\" }")],
        ", comment \"b\"",
        "",
    );
    check(
        &by_id(30, ", default string \"misc_feature\""),
        "data imp { key \"misc_feature\" }",
        "",
    );
    // 26 and 27 take the name after its first two bytes, whatever they are.
    check_region(
        &[
            by_id_name(26, "x.note", ", default string \"n\""),
            by_id_name(27, "x.db", ", default string \"t\""),
            by_id_name(26, "Q", ", default string \"m\""),
        ],
        "",
        ", qual { { qual \"note\", val \"n\" }, { qual \"\", val \"m\" } },
          dbxref { { db \"db\", tag str \"t\" } }",
    );
}

#[test]
fn ext_types_and_fields() {
    let field = |value: &str| [by_id(40, ", default int 7"), by_id_name(25, "E.a", value)];
    let ext = |ty: &str, data: &str| format!(", ext {{ type {ty}, data {{ {data} }} }}");
    for (value, data) in [
        ("", "int 0"),
        (", default bit TRUE", "int 1"),
        (", default int -5", "int -5"),
        // An Int8 is cut to an int: 5000000000 - 2^32.
        (", default int8 5000000000", "int 705032704"),
        (", default real { 5, 10, -1 }", "real { 5, 10, -1 }"),
        (", default string \"s\"", "str \"s\""),
        (", default bytes '00FF'H", "os '00FF'H"),
    ] {
        let data = format!("{{ label str \"a\", data {data} }}");
        check_region(&field(value), "", &ext("id 7", &data));
    }
    // An Int8 that is no int is a string (`CObject_id::SetId8`).
    for (value, ty) in [
        ("int8 12", "id 12"),
        ("int8 5000000000", "str \"5000000000\""),
        ("string \"T\"", "str \"T\""),
    ] {
        check_region(
            &[
                column("E.a", ", default int 1"),
                by_id(40, &format!(", default {value}")),
            ],
            "",
            &ext(ty, "{ label str \"a\", data int 1 }"),
        );
    }
    // A field without fields is not entered; an empty name between dots is one.
    check_region(
        &[
            by_id(40, ", default int 7"),
            column("E.a", ", default int 1"),
            column("E.a.b", ", default int 2"),
            column("E.a..c", ", default int 3"),
            column("E", ", default int 4"),
        ],
        "",
        &ext(
            "id 7",
            "{ label str \"a\", data int 1 },
             { label str \"a\", data fields {
               { label str \"b\", data int 2 },
               { label str \"\", data fields { { label str \"c\", data int 3 } } } } },
             { label str \"\", data int 4 }",
        ),
    );
}

#[test]
fn dbxref_tags() {
    check_region(
        &[
            column("D.a", ", default int -1"),
            column("D.a", ", default int8 5000000000"),
            column("D.a", ", default string \"5\""),
            column("D.b", ""),
        ],
        "",
        ", dbxref { { db \"a\", tag id -1 }, { db \"a\", tag str \"5000000000\" },
           { db \"a\", tag str \"5\" }, { db \"b\", tag id 0 } }",
    );
}

#[test]
fn partial_is_set_from_its_column() {
    check_region(
        &[column("partial", ", data bit '40'H")],
        ", partial TRUE",
        "",
    );
    check_region(&[by_id(22, ", default bit FALSE")], ", partial FALSE", "");
}

#[test]
fn values_by_the_type_of_the_data() {
    // Row 1 as `gaps`, an INTEGER.
    for (data, gaps) in [
        ("data int { 3, -4 }", -4),
        ("data int1 '03FF'H", -1),
        ("data int2 { 3, 300 }", 300),
        ("data int8 { 3, 4 }", 4),
        ("data int-delta int { 3, 4 }", 7),
        ("data int-delta int8 { 3, 4 }", 7),
        ("data int-scaled { mul 2, add 1, data int { 3, 4 } }", 9),
        // Rows past the data, and skipped rows.
        ("data int { 3 }, default int 8", 8),
        ("data int-delta int { 3 }, default int 8", 8),
        ("data int { 3 }, sparse indexes { 1 }", 3),
        (
            "data int { 3 }, sparse indexes { 0 }, default int 8, sparse-other int 5",
            5,
        ),
        ("default int8 6", 6),
        ("default bit TRUE", 1),
    ] {
        check(
            &column("data.cdregion.gaps", &format!(", {data}")),
            &format!("data cdregion {{ gaps {gaps} }}"),
            "",
        );
    }
    // Neither a row past the data nor a skipped one is touched.
    for data in [
        "data int { 3 }",
        "data int-delta real { { 1, 10, 0 } }",
        "data int { 3 }, sparse indexes { 0 }, default int 8",
        "sparse indexes { 0 }",
        "data string { \"a\" }",
        "data common-string { strings { \"a\" }, indexes { 0, 1 } }",
        "data common-string { strings { \"a\" }, indexes { 0, -1 } }",
        "data common-bytes { bytes { '00'H }, indexes { 0 } }",
    ] {
        check_region(
            &[column("data.cdregion.gaps", &format!(", {data}"))],
            "",
            "",
        );
    }
    for (data, text) in [
        ("data string { \"a\", \"b\" }", "b"),
        (
            "data common-string { strings { \"a\", \"b\" }, indexes { 1, 0 } }",
            "a",
        ),
        (
            "data common-string { strings { \"a\" }, indexes { 0, 7 } }, default string \"d\"",
            "d",
        ),
    ] {
        check_region(
            &[column("comment", &format!(", {data}"))],
            &format!(", comment \"{text}\""),
            "",
        );
    }
    check_region(
        &[
            by_id(40, ", default int 7"),
            column("E.r", ", data real { { 1, 10, 0 }, { 5, 10, -1 } }"),
            column("E.b", ", data bytes { '01'H, '02'H }"),
            column(
                "E.c",
                ", data common-bytes { bytes { '01'H, '02'H }, indexes { 1, 0 } }",
            ),
        ],
        "",
        ", ext { type id 7, data { { label str \"r\", data real { 5, 10, -1 } },
           { label str \"b\", data os '02'H }, { label str \"c\", data os '01'H } } }",
    );
}

#[test]
fn paths_set_fields_of_any_type() {
    let string = |name: &str, text: &str| column(name, &format!(", default string \"{text}\""));
    // The same variant keeps its content; another one resets it.
    check(
        &[string("data.prot.name", "n"), string("data.prot.desc", "d")].join(","),
        "data prot { name { \"n\" }, desc \"d\" }",
        "",
    );
    check(
        &[
            string("data.gene.locus", "g"),
            string("data.prot.desc", "d"),
        ]
        .join(","),
        "data prot { desc \"d\" }",
        "",
    );
    // A touch makes a class, or leaves the one there; one dot may end a name.
    check(&column("data.prot", ""), "data prot { }", "");
    check(
        &column("data.prot.", ", default int8 9"),
        "data prot { }",
        "",
    );
    check(
        &[
            string("data.gene.locus.", "g"),
            column("data.gene", ""),
            column("data", ""),
        ]
        .join(","),
        "data gene { locus \"g\" }",
        "",
    );
    // An ENUMERATED by number and by name; an INTEGER with names takes any number.
    for (value, frame) in [
        ("int 2", "two"),
        ("int8 3", "three"),
        ("string \"one\"", "one"),
    ] {
        check(
            &column("data.cdregion.frame", &format!(", default {value}")),
            &format!("data cdregion {{ frame {frame} }}"),
            "",
        );
    }
    check(
        &[
            string("data.clone.name", "c"),
            column("data.clone.placement-method", ", default int 77"),
        ]
        .join(","),
        "data clone { name \"c\", placement-method 77 }",
        "",
    );
    // Lists of numbers and of values get one element for each column.
    check(
        &[
            string("data.rna.type", "tRNA"),
            column("data.rna.ext.tRNA.codon", ", default int 5"),
            column("data.rna.ext.tRNA.codon", ", default int8 6"),
        ]
        .join(","),
        "data rna { type tRNA, ext tRNA { codon { 5, 6 } } }",
        "",
    );
    check_region(
        &[
            string("xref.data.gene.locus", "x"),
            string("xref.data.gene.desc", "y"),
        ],
        "",
        ", xref { { data gene { locus \"x\" } }, { data gene { desc \"y\" } } }",
    );
    // Genetic-code is a class of one member without a name; octets take a string.
    check(
        &[
            column("data.cdregion.code..id", ", default int 11"),
            string("data.cdregion.code..ncbi8aa", "AB"),
            column("data.cdregion.code..ncbistdaa", ", default bytes '0102'H"),
            column("data.cdregion.code.id", ", default int 12"),
        ]
        .join(","),
        "data cdregion { code { id 11, ncbi8aa '4142'H, ncbistdaa '0102'H } }",
        "",
    );
    // An unknown name at a User-field is its label; what follows it is not read.
    check_region(
        &[
            by_id(40, ", default int 7"),
            string("ext.data.foo", "s"),
            column("ext.data.bar.baz", ", default int8 5000000000"),
        ],
        "",
        ", ext { type id 7, data { { label str \"foo\", data str \"s\" },
           { label str \"bar\", data int 705032704 } } }",
    );
}

#[test]
fn columns_of_no_field_are_ignored() {
    let columns: Vec<String> = [
        "no.such",
        "Comment",
        "comment.x",
        "comment..",
        "data.gene.nope",
        "data.nope",
        "data..gene",
        ".comment",
    ]
    .iter()
    .map(|name| column(name, ", default int 1"))
    .collect();
    check_region(&columns, "", "");
}

#[test]
fn data_without_a_variant_is_absent() {
    let row = feature(&column("data", ""), 1);
    assert!(row.end.is_none(), "{row:?}");
    assert!(row.feat.member(member::seq_feat::DATA.index()).is_none());
    assert!(row
        .feat
        .member(member::seq_feat::LOCATION.index())
        .is_some());
}

#[test]
fn setters_refuse_values_with_ncbis_exceptions() {
    let real = ", default real { 5, 10, -1 }";
    let bytes = ", default bytes '00'H";
    for (column, value, line) in [
        (by_id(23, ", default int 5"), "5", 58),
        (by_id(23, ""), "0", 58),
        (by_id(30, ", default int8 5000000000"), "5000000000", 65),
        (by_id(31, real), "0.5", 72),
        (column("Q.note", bytes), "vector<char>", 86),
        (column("Q.note", ", default bit TRUE"), "1", 58),
        (column("D.db", real), "0.5", 72),
        (column("D.db", bytes), "vector<char>", 86),
        (by_id(40, real), "0.5", 72),
        (by_id(40, bytes), "vector<char>", 86),
    ] {
        throws(
            feature(&column, 1),
            &format!("Incompatible Seq-feat field value: {value}"),
            line,
            ANNOT,
        );
    }
}

#[test]
fn fields_refuse_values_with_ncbis_exceptions() {
    let incompatible = ("incompatible value", 1465, INVALID);
    let overflow = ("integer overflow", 1475, OVERFLOW);
    let family = ("wrong type family", 46, INVALID);
    for (name, value, (message, line, kind)) in [
        ("data.prot.desc", "real { 5, 10, -1 }", incompatible),
        ("data.prot.desc", "bytes '00'H", incompatible),
        ("except", "bit TRUE", incompatible),
        ("except", "string \"TRUE\"", incompatible),
        ("data.cdregion.gaps", "string \"5\"", incompatible),
        ("data.cdregion.gaps", "real { 5, 10, -1 }", incompatible),
        ("data.cdregion.frame", "real { 5, 10, -1 }", incompatible),
        ("data.cdregion.code..ncbi8aa", "int 5", incompatible),
        ("data.cdregion.gaps", "int8 5000000000", overflow),
        // A `TSeqPos`.
        ("data.rna.ext.tRNA.anticodon.int.from", "int -1", overflow),
        ("data.clone.placement-method", "int8 5000000000", overflow),
        (
            "data.cdregion.frame",
            "int8 5000000000",
            ("overflow error", 377, OVERFLOW),
        ),
        (
            "data.cdregion.frame",
            "int 9",
            ("invalid value of enumerated type: 9", 156, INVALID),
        ),
        (
            "data.cdregion.frame",
            "string \"nine\"",
            ("invalid value of enumerated type: nine", 133, INVALID),
        ),
        ("data.prot", "string \"x\"", family),
        ("data", "real { 5, 10, -1 }", family),
        ("data.prot", "bytes '00'H", family),
    ] {
        throws(
            feature(&column(name, &format!(", default {value}")), 1),
            message,
            line,
            kind,
        );
    }
}

#[test]
fn data_that_cannot_be_read_throws() {
    for (data, message, line) in [
        (
            "string { \"a\", \"b\" }",
            "CSeqTable_multi_data::GetStringPtr() data cannot be converted to string",
            611,
        ),
        (
            "bytes { '00'H, '01'H }",
            "CSeqTable_multi_data::GetBytesPtr() data cannot be converted to OCTET STRING",
            691,
        ),
        (
            "real { { 1, 10, 0 }, { 2, 10, 0 } }",
            "CSeqTable_multi_data::TryGetInt4(): value cannot be converted to requested type",
            560,
        ),
    ] {
        throws(
            feature(&column("comment", &format!(", data int-delta {data}")), 1),
            message,
            line,
            TABLE_TYPE,
        );
    }
}

#[test]
fn a_throw_leaves_the_location_and_partial() {
    let row = feature(
        &[
            column("partial", ", default bit TRUE"),
            column("data.gene.locus", ", default string \"g\""),
            column("comment", ""),
        ]
        .join(","),
        1,
    );
    assert!(matches!(row.end, Some(RowEnd::Exception(_))), "{row:?}");
    let Value::Sequence(members) = &row.feat else {
        panic!("{row:?}");
    };
    use member::seq_feat::{LOCATION, PARTIAL};
    let at: Vec<u16> = members.iter().map(|(at, _)| *at).collect();
    assert_eq!(at, [PARTIAL.at, LOCATION.at]);
}

#[test]
fn data_of_no_setter_posts() {
    // `Which()` counts the variants of the column's own data from 1, an `int-delta` too.
    for (value, code, which) in [
        ("data bit 'C0'H", 7, 7),
        ("data loc { whole gi 1, whole gi 2 }", 7, 8),
        ("data id { gi 1, gi 2 }", 7, 9),
        ("data int-delta bit 'C0'H", 7, 11),
        (
            "data real-scaled { mul { 1, 10, 0 }, add { 0, 10, 0 }, data int { 1, 2 } }",
            7,
            13,
        ),
        ("default loc whole gi 1", 2, 6),
        ("default id gi 1", 2, 7),
    ] {
        let row = feature(&column("comment", &format!(", {value}")), 1);
        assert!(row.end.is_none(), "{value}: {row:?}");
        assert_eq!(row.posts, [BadType { code, which }], "{value}");
        assert!(row.feat.member(member::seq_feat::COMMENT.index()).is_none());
    }
    // The bits count as a value: the default is not read.
    let row = feature(
        &column("comment", ", data bit 'C0'H, default string \"d\""),
        1,
    );
    assert_eq!(row.posts, [BadType { code: 7, which: 7 }]);
    assert!(row.feat.member(member::seq_feat::COMMENT.index()).is_none());
}

/// Row `row` of a table of the columns `columns` and a region against the location `location`,
/// after the text `product` of a product.
fn check_location(columns: &[String], row: u64, product: &str, location: &str) {
    let columns = [columns, &[by_id(31, ", default string \"r\"")][..]].concat();
    let made = row_of(&columns, row);
    assert!(
        made.end.is_none() && made.posts.is_empty(),
        "{columns:?}: {made:?}"
    );
    let feat = read(
        "Seq-feat",
        named::SEQ_FEAT,
        &format!("{{ data region \"r\", {product}location {location} }}"),
    );
    assert_eq!(made.feat, feat, "{columns:?}");
}

#[test]
fn locations_by_their_columns() {
    let id = || by_id(1, ", default id local str \"q\"");
    let from = || by_id(3, ", data int { 4 }");
    let to = || by_id(4, ", data int { 7 }");
    let strand = |value: i32| by_id(5, &format!(", default int {value}"));
    let q = "id local str \"q\"";
    check_location(&[id()], 0, "", "whole local str \"q\"");
    // Row 1 has no `from`: `to`, the strand are not read.
    check_location(
        &[id(), from(), to(), strand(2)],
        1,
        "",
        "whole local str \"q\"",
    );
    check_location(&[id(), from()], 0, "", &format!("pnt {{ point 4, {q} }}"));
    check_location(
        &[id(), from(), strand(2)],
        0,
        "",
        &format!("pnt {{ point 4, strand minus, {q} }}"),
    );
    check_location(
        &[id(), from(), to(), strand(0)],
        0,
        "",
        &format!("int {{ from 4, to 7, strand unknown, {q} }}"),
    );
    check_location(
        &[id(), from(), to(), strand(-1)],
        0,
        "",
        &format!("int {{ from 4, to 7, {q} }}"),
    );
    // An `int` as a `TSeqPos`.
    check_location(
        &[id(), by_id(3, ", default int -5")],
        0,
        "",
        &format!("pnt {{ point 4294967291, {q} }}"),
    );
    check_location(&[by_id(2, ", data int { 12 }")], 0, "", "whole gi 12");
    // A row without a gi or an id has the gi 0.
    check_location(&[by_id(2, ", data int { 12 }")], 1, "", "whole gi 0");
    check_location(&[by_id(1, ", data id { gi 12 }")], 1, "", "whole gi 0");
    let locs = by_id(0, ", data loc { whole gi 3, pnt { point 5, id gi 4 } }");
    check_location(&[locs], 1, "", "pnt { point 5, id gi 4 }");
    check_location(
        &[
            id(),
            by_id(11, ", default id local str \"p\""),
            by_id(13, ", default int 1"),
            by_id(14, ", default int 2"),
            by_id(15, ", default int 1"),
            by_id(17, ", default int 2"),
        ],
        0,
        "product int { from 1, to 2, strand plus, id local str \"p\", fuzz-to lim lt }, ",
        "whole local str \"q\"",
    );
}

#[test]
fn fuzz_columns() {
    let id = || by_id(1, ", default id local str \"q\"");
    let from = || by_id(3, ", default int 4");
    let to = || by_id(4, ", default int 7");
    let fuzz = by_id;
    let q = "id local str \"q\"";
    check_location(
        &[id(), from(), fuzz(6, ", default int 2")],
        0,
        "",
        &format!("pnt {{ point 4, {q}, fuzz lim lt }}"),
    );
    check_location(
        &[
            id(),
            from(),
            to(),
            fuzz(6, ", default int 2"),
            fuzz(7, ", default int 1"),
        ],
        0,
        "",
        &format!("int {{ from 4, to 7, {q}, fuzz-from lim lt, fuzz-to lim gt }}"),
    );
    // A header alone sets `unk`; the fuzz of a Seq-loc of the table's own is replaced.
    check_location(
        &[id(), from(), fuzz(6, "")],
        0,
        "",
        &format!("pnt {{ point 4, {q}, fuzz lim unk }}"),
    );
    check_location(
        &[
            by_id(0, ", data loc { pnt { point 5, id gi 4, fuzz p-m 3 } }"),
            column("loc.pnt.fuzz.lim", ", default int 1"),
        ],
        0,
        "",
        "pnt { point 5, id gi 4, fuzz lim gt }",
    );

    let incompatible = "Incompatible fuzz field";
    throws(row_of(&[id(), fuzz(6, "")], 0), incompatible, 153, ANNOT);
    throws(
        row_of(&[id(), from(), fuzz(7, "")], 0),
        incompatible,
        165,
        ANNOT,
    );
    for (value, text, line) in [
        ("int8 5000000000", "5000000000", 106),
        ("real { 5, 10, -1 }", "0.5", 113),
        ("string \"lt\"", "lt", 120),
    ] {
        throws(
            row_of(&[id(), from(), fuzz(6, &format!(", default {value}"))], 0),
            &format!("Incompatible Seq-loc field value: {text}"),
            line,
            ANNOT,
        );
    }
    // Bits and bytes are no value of a location's setter.
    for (value, code, which) in [
        ("default bit TRUE", 1, 5),
        ("default bytes '01'H", 1, 4),
        ("data bytes { '01'H }", 4, 4),
        ("data bit '80'H", 4, 7),
    ] {
        let row = row_of(&[id(), from(), fuzz(6, &format!(", {value}"))], 0);
        assert!(row.end.is_none(), "{value}: {row:?}");
        assert_eq!(row.posts, [BadType { code, which }], "{value}");
    }
}

#[test]
fn rows_losat_does_not_make() {
    let refused_as = |name: &str, value: &str, refusal: fn(Vec<u8>) -> RowRefusal| {
        refused(
            feature(&column(name, value), 1),
            refusal(name.as_bytes().to_vec()),
        );
    };
    refused_as("location.int.to", ", default int 1", RowRefusal::Location);
    refused_as(
        "product.int.fuzz-to.alt",
        ", default int 1",
        RowRefusal::Location,
    );
    let anticodon = "data.rna.ext.tRNA.anticodon";
    refused_as(
        &format!("{anticodon}.whole.gi"),
        ", default int 1",
        RowRefusal::SeqId,
    );
    refused_as("cit", "", RowRefusal::NoVariant);
    refused_as(anticodon, "", RowRefusal::NoVariant);
    // No value, no refusal.
    let row = feature(&column("location.int.to", ", data int { 1 }"), 1);
    assert!(row.end.is_none(), "{row:?}");

    // A fuzz column writes into the Seq-loc that the rows share.
    refused(
        row_of(
            &[
                by_id(0, ", default loc pnt { point 5, id gi 4 }"),
                by_id(6, ", data int { 1 }"),
            ],
            0,
        ),
        RowRefusal::Location(Vec::new()),
    );
    refused(
        feature(
            &column(
                "comment",
                ", data int-delta int8 { 9223372036854775807, 1 }",
            ),
            1,
        ),
        RowRefusal::Index(Refusal::DeltaOverflow),
    );
}

#[test]
fn disabled_rows_and_other_tables() {
    let table = table(&column("disabled", ", data bit '40'H"));
    let mut rows = FeatTable::of(V::new(named::SEQ_TABLE, &table))
        .unwrap()
        .expect("a feature table");
    assert!(!rows.is_disabled(0).unwrap());
    assert!(rows.is_disabled(1).unwrap());

    let other = read(
        "Seq-table",
        named::SEQ_TABLE,
        "{ feat-type 0, num-rows 0, columns { } }",
    );
    assert!(FeatTable::of(V::new(named::SEQ_TABLE, &other))
        .unwrap()
        .is_none());
}
