//! BLAST XML2 and JSON (outfmt 16 and 15) of TBLASTX: what the frozen-fixture rows cannot show.
//! The `-subject` report that NCBI holds back one query (a failed batch loses it), the documents
//! of a run with no query, the query of an unsearched batch (no `hits`, no `query-masking`, the
//! ` \nNo hits found` suffix), the title of punctuation alone that LOSAT refuses before the first byte
//! (NCBI crashes on it; the titles, taxonomy names and `-db` names with a byte >= 0x80 or a control byte
//! are written as NCBI writes them: the rows `db.xb.tblastx.*` and `db.sa.x16_xtaxid.nonascii.*` of
//! `db_search_manifest/tblastx.tsv` and `tests/xml_dbname.rs`), the taxonomy database that only
//! outfmt 15 and 16 read, and the sink of a file. The bytes of NCBI BLAST+ 2.17.0 are in
//! `tests/fixtures/outfmt16` (`*_tblastx_{sub,db}_{15,16}.out`: `tblastx -query QUERY -subject
//! snucl.fna | -db db/snucl -evalue 1e-20 -max_hsps 2 -num_threads 1 -outfmt N`, run in that
//! directory; `badbatch` and `unsearched` with `BATCH_SIZE=100`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2404, :2206-2219
//! (the `-subject` result is written when the next query's arrives, or by `PrintEpilog`, which a
//! failed batch does not reach).

use crate::format_bodies::xml2_json::{
    self, first_snucl_sequence, frozen_text, Prefetch, Program, Rows, Sink, Titles, THREAD_OPTIONS,
};

const TBLASTX: Program = Program {
    name: "tblastx",
    subject: "snucl.fna",
    db: "db/snucl",
    options: &["-evalue", "1e-20", "-max_hsps", "2"],
};

/// LOSAT's error of the batches that fail to read (`qnucl_bad.fna`).
const READER_ERROR: &str = "LOSAT query error: CFastaReader: Near line 13";

/// Design §5.2 row 22 for TBLASTX (`badbatch_tblastx_*`): with `BATCH_SIZE=100` every query is a
/// batch and the third one fails to read. `-db` has written the reports of the two queries
/// before it; `-subject` the first one's only (the second is held back and lost), and neither
/// has an epilog. The document of a failed run is the same in a `-out` file.
#[test]
fn a_failed_batch_keeps_the_db_report_and_loses_the_held_subject_report() {
    xml2_json::failed_batch(&TBLASTX, "badbatch_tblastx", "qnucl_bad.fna", READER_ERROR);
}

/// A first batch that fails to read (the whole file is one batch, `firstbad_tblastx_*`): NCBI has
/// written the prolog (`PrintProlog` comes before the first batch is read) and nothing else, in
/// both modes and with or without `-out`.
#[test]
fn a_first_batch_that_fails_to_read_leaves_the_prolog_alone() {
    xml2_json::first_batch_fails_to_read(
        &TBLASTX,
        "firstbad_tblastx",
        "qnucl_bad.fna",
        READER_ERROR,
    );
}

/// A batch without a valid context is not searched, whatever the reason (`unsearched_tblastx_*`:
/// `BATCH_SIZE=100`, queries `qa` (valid), `qn` (90 N) and `qb` (`CAG` x 100, which SEG masks
/// entirely) in one batch, `qd` (`CAGTAA` x 50: searched, SEG masks, no hits) and `qe`): the
/// Searches of `qn` and `qb` have no `hits` member, no `query-masking` and ` \nNo hits found`
/// after the message (design 2.2); the searched queries list their masks (a mask of the minus
/// frames only is an empty `query-masking`).
#[test]
fn a_query_of_an_unsearched_batch_has_no_hits_member_masks_and_the_no_hits_suffix() {
    xml2_json::equals_frozen(
        &TBLASTX,
        "unsearched_tblastx",
        "qnucl_unsearched_tbx.fna",
        &[],
        &[("BATCH_SIZE", "100")],
        0,
    );
    let out = frozen_text("unsearched_tblastx_db_16.out");
    assert_eq!(
        out.matches("No hits found &#xa;No hits found").count(),
        2,
        "{out}"
    );
    assert_eq!(
        out.matches("Could not calculate ungapped").count(),
        2,
        "{out}"
    );
    assert_eq!(out.matches("<query-masking>").count(), 3, "{out}");
    // the two unsearched Searches have a statistics block and a message, nothing between
    let unsearched: Vec<&str> = out
        .split("<Search>")
        .filter(|search| search.contains("Could not calculate ungapped"))
        .collect();
    assert_eq!(unsearched.len(), 2);
    for search in unsearched {
        assert!(!search.contains("<hits>"), "{search}");
        assert!(!search.contains("<query-masking>"), "{search}");
    }
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// `emptypipe_tblastx_*`); an empty query file is `Query is Empty!` and no bytes
/// (`emptyfile_tblastx_*`).
#[test]
fn an_empty_query_pipe_writes_the_prolog_and_the_epilog() {
    xml2_json::empty_query_pipe(&TBLASTX, "empty.faa");
}

const OTHER_NUCLEOTIDE: &[u8] = b"TCATGCTATCTATGGCACAAATGGACATTATTTTTGGAAGGTCGTTAGTGTCCGAGGGTCTCATAGATCCAGTTTAACGCCTTGGATTGATCATGCTATCTATGGCACAAATGGACATTATTTT";

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 as for 5, before the first byte, at one,
/// four, eight and sixteen threads, as a query's title (first or second) or the title of a subject
/// that has a hit. (The titles NCBI does write are the rows `db.xb.*`, and the `-db` name
/// `tests/xml_dbname.rs`.) The query is the first 240 bases of `sn1` of `snucl.fna`, and the
/// subject is the whole of `sn1`.
#[test]
fn a_title_of_punctuation_is_refused_in_15_and_16() {
    let sn1 = first_snucl_sequence();
    xml2_json::title_of_punctuation_is_refused(&Titles {
        program: "tblastx",
        query_file: "q.fna",
        subject_file: "s.fna",
        query: &sn1[..240],
        subject: &sn1,
        other_subject: OTHER_NUCLEOTIDE,
        options: THREAD_OPTIONS,
    });
}

/// A `-out` file holds the bytes of standard output for 15 and 16, in a search that succeeds
/// (the prolog comes with the first report, `Xml2Document`) at every thread count; the frozen
/// row `sa.x16.tblastx.both` is the same search on standard output.
#[test]
fn a_file_sink_holds_the_document_of_standard_output() {
    xml2_json::file_sink_holds_the_document_of_standard_output(&Sink {
        program: "tblastx",
        query: "e2d_x_q.fa",
        subject: "e2d_t_ts.fa",
        options: &["-query_loc", "30-5000", "-subject_loc", "42-700"],
        row: "sa.x16.tblastx.both",
    });
}

/// The rows `db.sa.x16_xtaxid.*` of `db_search_manifest/tblastx.tsv` (OF5b part 3: outfmt 15 and 16 with
/// a taxonomy database in `BLASTDB`; the rows with `warn` in their name also have a query file with
/// a reader warning, and some a `BATCH_SIZE`), at one, four, eight and sixteen threads: the bytes
/// of NCBI BLAST+ 2.17.0 (`tblastx -num_threads 1`) for stdout, stderr and the exit status, as
/// `xml2_json::taxdb_rows_match_the_frozen_bytes` says. The tokens of a row's extra arguments that
/// are not `NAME=VALUE` are options of the search.
#[test]
fn the_taxdb_rows_match_the_frozen_ncbi_bytes_at_1_4_8_and_16_threads() {
    xml2_json::taxdb_rows_match_the_frozen_bytes(&Rows {
        program: "tblastx",
        manifest: "tblastx.tsv",
        prefix: "db.sa.x16_xtaxid.",
        without_variables: true,
        options_in_extra: true,
        min_rows: 10,
        min_warn_rows: 3,
    });
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6 and 7,
/// since DBID item T: the volume's lookup of each fetched subject's taxid) and by 15 and 16, and by
/// no other: a `taxdb.bti` of the search path whose record of the database's taxid (9606) NCBI
/// reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no byte of outfmt 8, 9 or
/// 12 and adds no line to standard error, while the other formats refuse it (rc 1, DBID DECISIONS
/// 13 (3)) at 1, 4, 8 and 16 threads. TBLASTX has written the outfmt 0 prolog by then, so outfmt 0
/// keeps those first lines (the start of the bytes without the taxonomy database, no `Query=`);
/// outfmt 5, 6 and 7 write nothing. Outfmt 15 and 16 keep their prologs (the first 20 or 275 bytes
/// without the taxonomy database), as the body of the test says
/// (`xml2_json::taxdb_is_read_by_the_prefetching_formats_only`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:361-368
#[test]
fn the_taxdb_is_read_by_the_prefetching_formats_only() {
    xml2_json::taxdb_is_read_by_the_prefetching_formats_only(&Prefetch {
        program: "tblastx",
        db: "tests/db_search/x16_ntaxid",
        query: "tests/db_search/x16_xtaxid_q.fna",
        options: &["-evalue", "1e-20"],
        formats: &["8", "9", "12", "0", "5", "6", "7"],
        unchanged: &["8", "9", "12"],
    });
}
