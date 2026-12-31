use super::*;
use crate::api::local_blast::OutputSink;
use crate::report::tabular::taxdb_warning_line;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-357: outfmt 20's line of the field names, after the warning of its
// formatter when `taxdb.bti` is not found and a plural name is shown.
#[test]
fn outfmt_20_writes_its_line_and_its_formatter_s_warning() {
    let spec = |outfmt: &str| match crate::algorithm::tblastx::report::output_format(outfmt) {
        crate::algorithm::tblastx::report::TblastxOutputFormat::CustomTabular(spec) => spec,
        other => panic!("{outfmt}: {other:?}"),
    };
    let (mut out, mut err) = (Vec::new(), Vec::new());
    write_tabular_prolog(
        spec("20 qseqid sscinames"),
        false,
        "tblastx",
        &mut OutputSink::Writer(&mut out),
        &mut err,
    )
    .unwrap();
    assert_eq!(out, b"qseqid,sscinames\n");
    assert_eq!(err, taxdb_warning_line("tblastx").as_bytes());
    let (mut out, mut err) = (Vec::new(), Vec::new());
    write_tabular_prolog(
        spec("20 delim=| qseqid"),
        true,
        "tblastx",
        &mut OutputSink::Writer(&mut out),
        &mut err,
    )
    .unwrap();
    assert_eq!(
        (out.as_slice(), err.as_slice()),
        (&b"qseqid\n"[..], &b""[..])
    );
    let (mut out, mut err) = (Vec::new(), Vec::new());
    write_tabular_prolog(
        spec("10 sscinames"),
        false,
        "tblastx",
        &mut OutputSink::Writer(&mut out),
        &mut err,
    )
    .unwrap();
    assert!(out.is_empty() && err.is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908 and 970-986: `nident` alone enters the block (and reads the rows)
// with a positive engine count only; the other count fields always, the row fields read the
// rows.
#[test]
fn the_counts_block_and_the_row_fields_are_ncbis() {
    for field in ROW_FIELDS {
        assert!(
            field == TabularField::NumIdentical || COUNTS_BLOCK.contains(&field),
            "{field:?}"
        );
    }
    assert!(!COUNTS_BLOCK.contains(&TabularField::NumIdentical));
    assert!(!COUNTS_BLOCK.contains(&TabularField::Frames));
    assert!(!COUNTS_BLOCK.contains(&TabularField::SubjectFrame));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908: `nident` alone with an engine count of 0, where NCBI reads no letters:
// a subject found as a query is read by its own letters, whose count is the hit's, and only a
// holder's letters, which the run holds in the subject's place, leave NCBI's 0. Any other row reads
// the found query, as NCBI's formatter does.
#[test]
fn nident_alone_reads_no_found_query_where_the_engine_counts_none() {
    let letters = |outfmt: &str, engine_ident: usize, found: bool, holder: bool| {
        let spec = match crate::algorithm::tblastx::report::output_format(outfmt) {
            crate::algorithm::tblastx::report::TblastxOutputFormat::CustomTabular(spec) => spec,
            other => panic!("{outfmt}: {other:?}"),
        };
        let (found, closed) = row_letters(spec, engine_ident, found.then_some(()), || holder);
        (found.is_some(), closed)
    };
    let alone = "6 qseqid nident frames";
    assert_eq!(letters(alone, 0, true, false), (false, false));
    assert_eq!(letters(alone, 0, false, false), (false, false));
    assert_eq!(letters(alone, 0, false, true), (false, true));
    assert_eq!(letters(alone, 0, true, true), (false, true));
    assert_eq!(letters(alone, 3, true, true), (true, false));
    let opened = "6 qseqid nident length";
    assert_eq!(letters(opened, 0, true, true), (true, false));
}
