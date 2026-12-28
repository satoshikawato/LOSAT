//! Library calls of several formats whose runs alone load the database's sequences differently, in
//! the programs whose shared search walks the loads once for the call (BLASTN, BLASTX, TBLASTN and
//! TBLASTX; line DBID hlb-mix5-scope): each format writes what its run alone writes. The subject is
//! a database sequence whose Seq-align id another database of the search also holds, so that the
//! loads decide whose record (id, title, length, letters) the reports write.

use super::support::{
    assert_formats_as_alone, assert_owned_formats_as_alone, read_records, search_refusing,
    TempFasta,
};
use crate::lib_child_support::in_child;

/// The letters of the records of `multidb/xnN` (query `1`) and `multidb/vnN` (query `2`), in the
/// order of `queries`, as nucleotide queries. Each finds both sequences of `"xnN vnN"` (BLASTN,
/// TBLASTX) and of the protein sets that these are the back-translations of, `"xpP vpP"` (BLASTX).
fn split_queries(queries: &str) -> TempFasta {
    let letters: Vec<Vec<u8>> = queries
        .chars()
        .map(|query| {
            let name = if query == '1' { "xnN" } else { "vnN" };
            let path = format!("tests/db_search/multidb/{name}.fa");
            read_records(path.as_ref())[0].seq().to_vec()
        })
        .collect();
    let ids = ["nqa", "nqb"];
    let records: Vec<(&str, &[u8])> = ids
        .into_iter()
        .zip(letters.iter().map(Vec::as_slice))
        .collect();
    TempFasta::new("split_queries.fna", &records)
}

/// The databases of the split record for `program`, a program of nucleotide queries.
fn split_database(program: &str) -> &'static str {
    match program {
        "blastx" => "tests/db_search/multidb/xpP tests/db_search/multidb/vpP",
        _ => "tests/db_search/multidb/xnN tests/db_search/multidb/vnN",
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:715-753
// NCBI prefetches a query batch's sequences for every format but the Seq-annots (outfmt 8, 9 and
// 12) and the archive (outfmt 11), which read no subject record.
/// The call `argv` whose first format is outfmt 8 or 11 writes the later table or outfmt 5 by the
/// loads of that format's own run (`FormatBatches::loads_index`; it wrote them by the loads of a
/// run without the prefetch before), and in its one search, which refuses nothing.
fn assert_later_format_reads_its_own_loads(argv: &[&str]) {
    for formats in [["8", "6"], ["11", "6"], ["8", "5"]] {
        let formats = formats.map(|outfmt| (outfmt, false));
        assert_formats_as_alone(argv, &formats);
        assert_owned_formats_as_alone(argv, &formats);
    }
}

/// [`assert_later_format_reads_its_own_loads`] on the split record, at default settings.
fn assert_split_later_format_reads_its_own_loads(program: &str) {
    for queries in ["12", "21"] {
        let file = split_queries(queries);
        let query = file.0.display().to_string();
        let database = split_database(program);
        assert_later_format_reads_its_own_loads(&[
            "losat", program, "-query", &query, "-db", database, "-evalue", "1e-5",
        ]);
    }
}

#[test]
fn a_blastn_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("blastn");
    // A weak id of one database (`PD-LOSAT-NCBI-DEFECTS #2285`, "What stays", item 5).
    assert_later_format_reads_its_own_loads(&[
        "losat",
        "blastn",
        "-query",
        "tests/db_search/ids/nweak_q1.fna",
        "-db",
        "tests/db_search/ids/nweak_v5",
        "-evalue",
        "1e-20",
    ]);
}

#[test]
fn a_tblastx_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("tblastx");
}

#[test]
fn a_blastx_format_after_one_without_reads_reads_its_own_loads() {
    assert_split_later_format_reads_its_own_loads("blastx");
    // Another set of the split record (`PD-LOSAT-NCBI-DEFECTS #2285`, "What stays", item 5).
    assert_later_format_reads_its_own_loads(&[
        "losat",
        "blastx",
        "-query",
        "tests/db_search/hr2/nq_12x.fna",
        "-db",
        "tests/db_search/hr2/spP tests/db_search/multidb/pP",
    ]);
}

#[test]
fn a_tblastn_format_after_one_without_reads_reads_its_own_loads() {
    for query in ["pq_12", "pq_21"] {
        assert_later_format_reads_its_own_loads(&[
            "losat",
            "tblastn",
            "-query",
            &format!("tests/db_search/multidb/{query}.faa"),
            "-db",
            split_database("tblastn"),
            "-evalue",
            "1e-5",
        ]);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// Outfmt 5, whose formatter keeps one scope for the run, beside a table, whose formatter empties
/// its scope after each query batch, on the split record with batches of one query and the prefetch
/// off (the caller's child process): where the two scopes give a subject different records, the
/// shared search refuses the call by name (`common::database::refuse_scopes_apart`; it wrote the
/// run's scope's record in the table before) and the library writes each format's run alone. Where
/// every batch loads the same record (the first query twice), the one search writes both. The same
/// rule in TBLASTN: `tblastn::tblastn_outfmt_5_beside_a_table_writes_each_formats_own_scope`.
fn assert_split_outfmt_5_beside_a_table_as_alone(program: &str) {
    for (queries, apart) in [("12", true), ("21", true), ("11", false)] {
        let file = split_queries(queries);
        let query = file.0.display().to_string();
        let database = split_database(program);
        let argv = ["losat", program, "-query", &query, "-db", database];
        for formats in [["5", "6"], ["6", "5"], ["5", "7"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            assert_owned_formats_as_alone(&argv, &formats);
            let refused = search_refusing(&argv, &formats).0.err();
            assert_eq!(
                refused.is_some(),
                apart,
                "{program} {queries} {formats:?}: {refused:?}"
            );
            assert!(
                refused.is_none_or(|refused| refused
                    .contains("for which outfmt 5 and another format of the call may write")),
                "{program} {queries} {formats:?}"
            );
        }
    }
}

/// The variables of [`assert_split_outfmt_5_beside_a_table_as_alone`].
const BATCHES_WITHOUT_PREFETCH: [(&str, &str); 2] =
    [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];

#[test]
fn blastn_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "blastn_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("blastn");
    }
}

#[test]
fn tblastx_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "tblastx_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("tblastx");
    }
}

#[test]
fn blastx_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "blastx_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    if in_child(module_path!(), test, &BATCHES_WITHOUT_PREFETCH) {
        assert_split_outfmt_5_beside_a_table_as_alone("blastx");
    }
}
