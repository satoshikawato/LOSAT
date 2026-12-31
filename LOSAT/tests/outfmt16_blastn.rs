//! BLAST XML2 and JSON (outfmt 16 and 15) of BLASTN: what the frozen-fixture rows cannot show.
//! The `-subject` report that NCBI holds back one query (a failed batch loses it), the documents
//! of a run with no query, and the title of punctuation alone that LOSAT refuses before the first byte
//! (NCBI crashes on it; the titles, taxonomy names and `-db` names with a byte >= 0x80 or a control byte
//! are written as NCBI writes them: the rows `db.xb.blastn.*` and `db.sa.x16_ntaxid.nonascii.*` of
//! `db_search_manifest/blastn.tsv` and `tests/xml_dbname.rs`), the prologs of the runs
//! that stop early, the taxonomy database that only outfmt 15 and 16 read, and the sink of a file. The bytes of NCBI BLAST+ 2.17.0 are in `tests/fixtures/outfmt16`
//! (`badbatch_blastn_{sub,db}_{15,16}.out`: `BATCH_SIZE=100 blastn -query qnucl_bad.fna -subject
//! snucl.fna | -db db/snucl -num_threads 1 -outfmt N`; `unsearched_blastn_*`: the same with
//! `qnucl_unsearched.fna`; `emptypipe_blastn_*` and `emptyfile_blastn_*`, run in that directory).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2404, :2206-2219
//! (the `-subject` result is written when the next query's arrives, or by `PrintEpilog`, which a
//! failed batch does not reach).

use crate::format_bodies::xml2_json::{self, frozen_text, Prefetch, Program, Sink};
use crate::support::formats::{fasta_bytes, refused_for_punctuation, run_in, PUNCTUATION};
use crate::support::scratch;

const BLASTN: Program = Program {
    name: "blastn",
    subject: "snucl.fna",
    db: "db/snucl",
    options: &[],
};

/// LOSAT's error of the batches that fail to read (`qnucl_bad.fna`).
const READER_ERROR: &str = "LOSAT query error: CFastaReader: Near line 13";

/// Design §5.2 row 22 for BLASTN (`badbatch_blastn_*`): with `BATCH_SIZE=100` every query is a
/// batch and the third one fails to read. `-db` has written the reports of the two queries
/// before it; `-subject` the first one's only (the second is held back and lost), and neither
/// has an epilog. The document of a failed run is the same in a `-out` file.
#[test]
fn a_failed_batch_keeps_the_db_report_and_loses_the_held_subject_report() {
    xml2_json::failed_batch(&BLASTN, "badbatch_blastn", "qnucl_bad.fna", READER_ERROR);
}

/// A first batch that fails to read (the whole file is one batch, `firstbad_blastn_*`): NCBI has
/// written the prolog (`PrintProlog` comes before the first batch is read) and nothing else, in
/// both modes and with or without `-out`.
#[test]
fn a_first_batch_that_fails_to_read_leaves_the_prolog_alone() {
    xml2_json::first_batch_fails_to_read(&BLASTN, "firstbad_blastn", "qnucl_bad.fna", READER_ERROR);
}

/// A query of N only is a batch NCBI does not search when `BATCH_SIZE` puts it alone: its `Search`
/// has no `hits` member and ` \nNo hits found` after the message (`unsearched_blastn_*`:
/// `BATCH_SIZE=100`, queries `qn1`, `inv1`, `qn2`, `inv2`), while a query of N in a batch with a
/// valid one has the message alone (the frozen row `sa.x16.blastn.invalid`).
#[test]
fn a_query_of_an_unsearched_batch_has_no_hits_member_and_the_no_hits_suffix() {
    xml2_json::equals_frozen(
        &BLASTN,
        "unsearched_blastn",
        "qnucl_unsearched.fna",
        &[],
        &[("BATCH_SIZE", "100")],
        0,
    );
}

/// A query of an unsearched batch lists no `query-masking` (`unsearchedmask_blastn_*`:
/// `BATCH_SIZE=10 blastn -lcase_masking`, queries `qn1` with a lower-case run, `inv_lc` of N with a
/// lower-case run, `qn2`): the run of `qn1` is the only region in the document.
#[test]
fn a_query_of_an_unsearched_batch_lists_no_masks() {
    xml2_json::equals_frozen(
        &BLASTN,
        "unsearchedmask_blastn",
        "qnucl_unsearched_lc.fna",
        &["-lcase_masking"],
        &[("BATCH_SIZE", "10")],
        0,
    );
    assert_eq!(
        frozen_text("unsearchedmask_blastn_sub_16.out")
            .matches("<query-masking>")
            .count(),
        1
    );
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// `emptypipe_blastn_*`); an empty query file is `Query is Empty!` and no bytes
/// (`emptyfile_blastn_*`).
#[test]
fn an_empty_query_pipe_writes_the_prolog_and_the_epilog() {
    xml2_json::empty_query_pipe(&BLASTN, "empty.fna");
}

const DNA: &[u8] = b"AACAGCACATACCGCGAATTGTTAGTCCTAATGTGGATGGAACACTCCGTGCTAAAAGCAAATTTTGCCGTGCTTCGTAAAGTGATGGACGACCCGAAAATACGGGATGGGCCCATGGCTGTAATGAAGGGCTGGGAGAACTATTGCTGGCC";
const OTHER_DNA: &[u8] = b"TCATGCTATCTATGGCACAAATGGACATTATTTTTGGAAGGTCGTTAGTGTCCGAGGGTCTCATAGATCCAGTTTAACGCCTTGGATTGATCATGCTATCTATGGCACAAATGGACATTATTTT";

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 where NCBI makes the report that shows
/// it, after the reports before it, which NCBI wrote and flushed when it made them (remaining-gaps
/// DECISIONS D-SO-6, Owner-delegated 2026-11-27), as a query's title (first or second) or the
/// title of a subject that has a hit. A `-subject` report is made when the next query's result
/// arrives, or in the epilog: a refused first report writes nothing, not even the document's
/// start, which NCBI's stream holds until its first flush. (Outfmt 5 refuses before the first
/// byte, `tests/outfmt5_refusals.rs`; the titles NCBI does write are the rows `db.xb.*`, and the
/// `-db` name `tests/xml_dbname.rs`.)
#[test]
fn a_title_of_punctuation_is_refused_in_15_and_16() {
    let dir = scratch("outfmt16_blastn_q2");
    let (query, subject) = (dir.join("q.fna"), dir.join("s.fna"));
    let search = |format: &str| {
        run_in(
            &dir,
            &[
                "blastn",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
            ],
            &[],
        )
    };
    for format in ["15", "16"] {
        let case = format!("blastn outfmt {format}");
        let tail: &[u8] = if format == "15" {
            b"]\n}\n"
        } else {
            b"</BlastXML2>\n"
        };
        // q1's document without its end: what NCBI has written when it makes q2's report.
        fasta_bytes(&query, &[(b"q1 ok", DNA)]);
        fasta_bytes(&subject, &[(b"s1 subject", DNA)]);
        let alone = search(format);
        assert!(alone.status.success() && alone.stdout.ends_with(tail));
        let before_q2 = &alone.stdout[..alone.stdout.len() - tail.len()];
        for title in [PUNCTUATION] {
            for position in 0..2 {
                let mut records: Vec<(&[u8], &[u8])> = vec![(b"q1 ok", DNA), (b"q2 ok", DNA)];
                records[position] = (title, DNA);
                fasta_bytes(&query, &records);
                let written = if position == 0 { &b""[..] } else { before_q2 };
                refused_for_punctuation(&search(format), "BLASTN", "a query title", written, &case);
            }
        }
        // a subject title with a hit
        fasta_bytes(&query, &[(b"q1 ok", DNA)]);
        fasta_bytes(&subject, &[(b"s1 ok", OTHER_DNA), (PUNCTUATION, DNA)]);
        refused_for_punctuation(&search(format), "BLASTN", "a subject title", b"", &case);
    }
}

/// A `-out` file holds the bytes of standard output for 15 and 16, in a search that succeeds
/// (the prolog comes with the first report, `Xml2Document`) at every thread count; the frozen
/// row `sa.x16.blastn.minus` is the same search on standard output.
#[test]
fn a_file_sink_holds_the_document_of_standard_output() {
    xml2_json::file_sink_holds_the_document_of_standard_output(&Sink {
        program: "blastn",
        query: "x16n_q.fna",
        subject: "x16n_s.fna",
        options: &[],
        row: "sa.x16.blastn.minus",
    });
}

/// A `CHUNK_SIZE` that leaves no query in the first batch (`CHUNK_SIZE=1000`,
/// `chunk_blastn_*`): NCBI has written the prolog and stops with `Empty CBlastQueryVector`
/// (exit status 3).
#[test]
fn a_zero_batch_size_leaves_the_prolog_alone() {
    xml2_json::equals_frozen(
        &BLASTN,
        "chunk_blastn",
        "qnucl_unsearched.fna",
        &[],
        &[("CHUNK_SIZE", "1000")],
        3,
    );
}

/// Gap costs that no scoring system supports (`-task blastn -reward 1 -penalty -1 -gapopen 3
/// -gapextend 3`, `karlin_blastn_*`) fail the first batch's statistics after the prolog: exit
/// status 3 and NCBI's list of the supported costs.
#[test]
fn a_karlin_error_in_the_first_batch_leaves_the_prolog_alone() {
    xml2_json::equals_frozen(
        &BLASTN,
        "karlin_blastn",
        "qnucl_valid.fna",
        &[
            "-task",
            "blastn",
            "-reward",
            "1",
            "-penalty",
            "-1",
            "-gapopen",
            "3",
            "-gapextend",
            "3",
        ],
        &[],
        3,
    );
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6, 7 and
/// 17, since DBID item T: the volume's lookup of each fetched subject's taxid) and by 15 and 16,
/// and by no other: a `taxdb.bti` of the search path whose record of the database's taxid (9606)
/// NCBI reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no byte of outfmt 8
/// and adds no line to standard error, while the other formats refuse it (rc 1, DBID DECISIONS 13
/// (3)) at 1, 4, 8 and 16 threads. BLASTN has written the outfmt 0 prolog by then, so outfmt 0
/// keeps those first lines (the start of the bytes without the taxonomy database, no `Query=`);
/// outfmt 5, 6, 7 and 17 write nothing. Outfmt 15 and 16 keep their prologs (the first 20 or 275
/// bytes without the taxonomy database), as the body of the test says
/// (`xml2_json::taxdb_is_read_by_the_prefetching_formats_only`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:361-368
#[test]
fn the_taxdb_is_read_by_the_prefetching_formats_only() {
    xml2_json::taxdb_is_read_by_the_prefetching_formats_only(&Prefetch {
        program: "blastn",
        db: "tests/db_search/x16_ntaxid",
        query: "tests/db_search/x16_ntaxid_q.fna",
        options: &[],
        formats: &["8", "0", "5", "6", "7", "17"],
        unchanged: &["8"],
    });
}
