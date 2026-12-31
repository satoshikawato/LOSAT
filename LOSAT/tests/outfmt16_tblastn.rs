//! BLAST XML2 and JSON (outfmt 16 and 15) of TBLASTN: what the frozen-fixture rows cannot show.
//! The `-subject` report that NCBI holds back one query (a failed batch loses it), the documents
//! of a run with no query, the `-matrix blosum62` error that NCBI raises after the prolog, and
//! the title of punctuation alone that LOSAT refuses before the first byte (NCBI crashes on it; the
//! titles, taxonomy names and `-db` names with a byte >= 0x80 or a control byte are written as NCBI
//! writes them: the rows `db.xb.tblastn.*` and `db.sa.x16_ttaxid.nonascii.*` of
//! `db_search_manifest/tblastn.tsv` and `tests/xml_dbname.rs`), the taxonomy database that only
//! outfmt 15 and 16 read, and the sink of a file. The bytes of NCBI BLAST+ 2.17.0 are in
//! `tests/fixtures/outfmt16` (`*_tblastn_{sub,db}_{15,16}.out`: `tblastn -query QUERY -subject
//! snucl.fna | -db db/snucl -num_threads 1 -outfmt N`, run in that directory; `badbatch` and
//! `unsearched` with `BATCH_SIZE=100`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2404, :2206-2219
//! (the `-subject` result is written when the next query's arrives, or by `PrintEpilog`, which a
//! failed batch does not reach).

use crate::format_bodies::xml2_json::{
    self, first_snucl_sequence, fixtures, frozen_text, Prefetch, Program, Rows, Sink, Titles,
    THREAD_OPTIONS,
};
use crate::support::crate_dir;
use crate::support::formats::run_with_stdin;

const TBLASTN: Program = Program {
    name: "tblastn",
    subject: "snucl.fna",
    db: "db/snucl",
    options: &[],
};

/// Design §5.2 row 22 for TBLASTN (`badbatch_tblastn_*`): with `BATCH_SIZE=100` every query is a
/// batch and the third one fails to read. `-db` has written the reports of the two queries
/// before it; `-subject` the first one's only (the second is held back and lost), and neither
/// has an epilog. The document of a failed run is the same in a `-out` file.
#[test]
fn a_failed_batch_keeps_the_db_report_and_loses_the_held_subject_report() {
    xml2_json::failed_batch(
        &TBLASTN,
        "badbatch_tblastn",
        "qprot_bad.faa",
        "LOSAT query error: CFastaReader: Near line 10",
    );
}

/// A first batch that fails to read (the whole file is one batch, `firstbad_tblastn_*`): NCBI has
/// written the prolog (`PrintProlog` comes before the first batch is read) and nothing else, in
/// both modes and with or without `-out`.
#[test]
fn a_first_batch_that_fails_to_read_leaves_the_prolog_alone() {
    xml2_json::first_batch_fails_to_read(
        &TBLASTN,
        "firstbad_tblastn",
        "qprot_bad.faa",
        "LOSAT query error: CFastaReader: Near line 10",
    );
}

/// `-matrix blosum62` in lower case (design 4.5, probe `tblastn_sub_lcmatrix_*`): TBLASTN runs
/// the search, and NCBI's report data constructor throws `unsupported score matrix` when it makes
/// the first report, outside the stream's catch. Standard error has `LOSAT engine error:
/// unsupported score matrix`, the exit status is 3, and the prolog is all that was written (16:
/// the header; 15: `{\n"BlastOutput2": [\n`). Without a query no report data is made, and the
/// document is the prolog and the epilog (`matrixempty_tblastn_*`).
#[test]
fn an_unsupported_matrix_leaves_the_prolog_alone() {
    xml2_json::equals_frozen(
        &TBLASTN,
        "matrix_tblastn",
        "qprot_unsearched.faa",
        &["-matrix", "blosum62"],
        &[],
        3,
    );
    let out = frozen_text("matrix_tblastn_sub_15.out");
    assert_eq!(out, "{\n\"BlastOutput2\": [\n");
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen_text(&format!("matrixempty_tblastn_{mode}_{format}.out"));
            let (subject, db) = (
                dir.join(TBLASTN.subject).to_str().unwrap().to_string(),
                dir.join(TBLASTN.db).to_str().unwrap().to_string(),
            );
            let mut args = vec!["tblastn", "-query", "-"];
            args.extend(if mode == "sub" {
                ["-subject", subject.as_str()]
            } else {
                ["-db", db.as_str()]
            });
            args.extend(["-matrix", "blosum62", "-outfmt", format]);
            let output = run_with_stdin(crate_dir(), &args, b"");
            assert_eq!(output.status.code(), Some(0), "{mode} {format}");
            assert_eq!(
                String::from_utf8_lossy(&output.stdout),
                expected,
                "{mode} {format}"
            );
        }
    }
}

/// A query of X only is a batch NCBI does not search when `BATCH_SIZE` puts it alone: its `Search`
/// has no `hits` member and ` \nNo hits found` after the message (`unsearched_tblastn_*`:
/// `BATCH_SIZE=100`, queries `qp1`, `inv1`, `qp2`), as for BLASTP.
#[test]
fn a_query_of_an_unsearched_batch_has_no_hits_member_and_the_no_hits_suffix() {
    xml2_json::equals_frozen(
        &TBLASTN,
        "unsearched_tblastn",
        "qprot_unsearched.faa",
        &[],
        &[("BATCH_SIZE", "100")],
        0,
    );
    let out = frozen_text("unsearched_tblastn_db_16.out");
    assert!(out.contains("No hits found &#xa;No hits found"), "{out}");
}

/// A query of an unsearched batch has no `query-masking` either, whatever its lower case
/// (`unsearchedmask_tblastn_*`: `BATCH_SIZE=10 -lcase_masking`, queries `qp1`, `inv_lc` (X with a
/// lower-case run) and `qp1b` (a hit with a lower-case run, which is listed)).
#[test]
fn a_query_of_an_unsearched_batch_lists_no_masks() {
    xml2_json::equals_frozen(
        &TBLASTN,
        "unsearchedmask_tblastn",
        "qprot_unsearched_lc.faa",
        &["-lcase_masking"],
        &[("BATCH_SIZE", "10")],
        0,
    );
    let out = frozen_text("unsearchedmask_tblastn_sub_16.out");
    assert_eq!(out.matches("<query-masking>").count(), 1, "{out}");
    assert!(out.contains("No hits found &#xa;No hits found"), "{out}");
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// `emptypipe_tblastn_*`); an empty query file is `Query is Empty!` and no bytes
/// (`emptyfile_tblastn_*`).
#[test]
fn an_empty_query_pipe_writes_the_prolog_and_the_epilog() {
    xml2_json::empty_query_pipe(&TBLASTN, "empty.faa");
}

/// A protein and a nucleotide sequence that it matches (`sn1` of `snucl.fna` translates to the
/// first part of `qp1`), and a nucleotide sequence that it does not match.
const PROTEIN: &[u8] =
    b"MWMEHSVLEAIFAVLRKVMDDPKIRDGPMAAMKGWENYCWPANISWKVLMKFEFSSDIHPCNLCICCLRIWQTQDCRRRIRCIGQQ";
const OTHER_NUCLEOTIDE: &[u8] = b"TCATGCTATCTATGGCACAAATGGACATTATTTTTGGAAGGTCGTTAGTGTCCGAGGGTCTCATAGATCCAGTTTAACGCCTTGGATTGATCATGCTATCTATGGCACAAATGGACATTATTTT";

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 as for 5, before the first byte, at one,
/// four, eight and sixteen threads, as a query's title (first or second) or the title of a subject
/// that has a hit. (The titles NCBI does write are the rows `db.xb.*`, and the `-db` name
/// `tests/xml_dbname.rs`.)
#[test]
fn a_title_of_punctuation_is_refused_in_15_and_16() {
    let sn1 = first_snucl_sequence();
    xml2_json::title_of_punctuation_is_refused(&Titles {
        program: "tblastn",
        query_file: "q.faa",
        subject_file: "s.fna",
        query: PROTEIN,
        subject: &sn1,
        other_subject: OTHER_NUCLEOTIDE,
        options: THREAD_OPTIONS,
    });
}

/// A `-out` file holds the bytes of standard output for 15 and 16, in a search that succeeds
/// (the prolog comes with the first report, `Xml2Document`) at every thread count; the frozen
/// row `sa.x16.tblastn.sloc` is the same search on standard output.
#[test]
fn a_file_sink_holds_the_document_of_standard_output() {
    xml2_json::file_sink_holds_the_document_of_standard_output(&Sink {
        program: "tblastn",
        query: "e2e_protein_query.faa",
        subject: "e2e_tblastn_subject.fna",
        options: &["-subject_loc", "2-470"],
        row: "sa.x16.tblastn.sloc",
    });
}

/// The rows `db.sa.x16_ttaxid.*` of `db_search_manifest/tblastn.tsv` (OF5b part 2: outfmt 15 and 16 with
/// a taxonomy database in `BLASTDB`; the rows with `warn` in their name also have a query file with
/// a reader warning, and some a `BATCH_SIZE`), at one, four, eight and sixteen threads: the bytes
/// of NCBI BLAST+ 2.17.0 (`tblastn -num_threads 1`) for stdout, stderr and the exit status, as
/// `xml2_json::taxdb_rows_match_the_frozen_bytes` says.
#[test]
fn the_taxdb_rows_match_the_frozen_ncbi_bytes_at_1_4_8_and_16_threads() {
    xml2_json::taxdb_rows_match_the_frozen_bytes(&Rows {
        program: "tblastn",
        manifest: "tblastn.tsv",
        prefix: "db.sa.x16_ttaxid.",
        without_variables: true,
        options_in_extra: false,
        min_rows: 10,
        min_warn_rows: 3,
    });
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6 and 7,
/// since DBID item T: the volume's lookup of each fetched subject's taxid) and by 15 and 16, and by
/// no other: a `taxdb.bti` of the search path whose record of the database's taxid (9606) NCBI
/// reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no byte of outfmt 8 and
/// adds no line to standard error, while the other formats refuse it (rc 1, DBID DECISIONS 13 (3))
/// at 1, 4, 8 and 16 threads. TBLASTN writes nothing to standard output then but outfmt 0's prolog,
/// which it writes before its first batch, as NCBI does (line RG item T4b-f). Outfmt 15 and 16
/// keep their prologs (the first 20 or 275 bytes without the taxonomy database), as the body of
/// the test says (`xml2_json::taxdb_is_read_by_the_prefetching_formats_only`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:361-368
#[test]
fn the_taxdb_is_read_by_the_prefetching_formats_only() {
    xml2_json::taxdb_is_read_by_the_prefetching_formats_only(&Prefetch {
        program: "tblastn",
        db: "tests/db_search/x16_ntaxid",
        query: "tests/db_search/x16_ttaxid_q.faa",
        options: &[],
        formats: &["8", "0", "5", "6", "7"],
        unchanged: &["8"],
    });
}
