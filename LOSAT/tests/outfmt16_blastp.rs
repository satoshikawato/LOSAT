//! BLAST XML2 and JSON (outfmt 16 and 15) of BLASTP: what the frozen-fixture rows cannot show.
//! The `-subject` report that NCBI holds back one query (a failed batch loses it), the documents
//! of a run with no query, and the title of punctuation alone that LOSAT refuses before the first byte
//! (NCBI crashes on it; the titles, taxonomy names and `-db` names with a byte >= 0x80 or a control byte
//! are written as NCBI writes them: the rows `db.xb.blastp.*` and `db.sa.x16_taxid.nonascii.*` of
//! `db_search_manifest/blastp.tsv` and `tests/xml_dbname.rs`)
//! and the taxonomy database of a `-db` taxid (DECISIONS 28). The bytes of NCBI BLAST+ 2.17.0 are in `tests/fixtures/outfmt16`
//! (`badbatch_{sub,db}_{15,16}.out`: `BATCH_SIZE=100 blastp -query qprot_bad.faa -subject
//! sprot.faa | -db db/sprot -num_threads 1 -outfmt N`, run in that directory).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2404, :2206-2219
//! (the `-subject` result is written when the next query's arrives, or by `PrintEpilog`, which a
//! failed batch does not reach).

use std::fs;
use std::path::Path;

use crate::format_bodies::xml2_json::{
    self, fixtures, frozen_text, Prefetch, Program, Rows, Titles, NO_OPTIONS,
};
use crate::support::formats::{run_in, run_with_stdin, THREADS};
use crate::support::reports::in_losat_words;
use crate::support::{crate_dir, scratch, test_file};

const BLASTP: Program = Program {
    name: "blastp",
    subject: "sprot.faa",
    db: "db/sprot",
    options: &[],
};

/// Design §5.2 row 22 (`blastp_{sub,db}_badbatch_fmt{15,16}`): with `BATCH_SIZE=100` the third
/// query's batch fails to read. `-db` has written the reports of the two queries before it;
/// `-subject` only the first one's (the second is held back and lost), and neither has an epilog.
#[test]
fn a_failed_batch_keeps_the_db_report_and_loses_the_held_subject_report() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = in_losat_words(&dir.join(format!("badbatch_{mode}_{format}.out")));
            for threads in THREADS {
                let args = BLASTP.args("qprot_bad.faa", mode, threads, format);
                let output = run_in(&dir, &args, &[("BATCH_SIZE", "100")]);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{mode} {format}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(
                        "LOSAT query error: CFastaReader: Near line 10"
                    )),
                    "{mode} {format}: {stderr}"
                );
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    String::from_utf8_lossy(&expected),
                    "{mode} {format} threads {threads}"
                );
            }
        }
    }
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// the probes `blastp_sub_emptypipe_fmt{15,16}`); an empty query file is `Query is Empty!` and no
/// bytes (the probe `blastp_sub_emptyfile_fmt{15,16}`).
#[test]
fn an_empty_query_pipe_writes_the_prolog_and_the_epilog() {
    let subject = fixtures().join("sprot.faa");
    let expected16 = "<?xml version=\"1.0\" encoding=\"US-ASCII\"?>\n<BlastXML2\n    xmlns=\"http://www.ncbi.nlm.nih.gov\"\n    xmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\n    xs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\"\n></BlastXML2>\n";
    let expected15 = "{\n\"BlastOutput2\": [\n]\n}\n";
    let db = fixtures().join("db/sprot");
    for (format, expected) in [("16", expected16), ("15", expected15)] {
        for subject_args in [
            ["-subject", subject.to_str().unwrap()],
            ["-db", db.to_str().unwrap()],
        ] {
            for threads in ["1", "4", "8", "16"] {
                let mut args = vec!["blastp", "-query", "-"];
                args.extend(subject_args);
                args.extend(["-num_threads", threads, "-outfmt", format]);
                let output = run_with_stdin(crate_dir(), &args, b"");
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{args:?}: {stderr}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{args:?}"
                );
            }
        }
        let dir = scratch("outfmt16_blastp_emptyfile");
        let empty = dir.join("empty.fa");
        fs::write(&empty, b"").unwrap();
        let output = run_in(
            &dir,
            &[
                "blastp",
                "-query",
                empty.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
            ],
            &[],
        );
        assert_eq!(output.status.code(), Some(0));
        assert!(output.stdout.is_empty(), "Query is Empty!: no bytes");
    }
}

const PROTEIN: &[u8] = b"MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
const OTHER_PROTEIN: &[u8] = b"WQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNM";

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 as for 5, before the first byte, at one,
/// four, eight and sixteen threads, as a query's title (first or second) or the title of a subject
/// that has a hit. (The titles NCBI does write are the rows `db.xb.*`, and the `-db` name
/// `tests/xml_dbname.rs`.)
#[test]
fn a_title_of_punctuation_is_refused_in_15_and_16() {
    xml2_json::title_of_punctuation_is_refused(&Titles {
        program: "blastp",
        query_file: "q.fa",
        subject_file: "s.fa",
        query: PROTEIN,
        subject: PROTEIN,
        other_subject: OTHER_PROTEIN,
        options: NO_OPTIONS,
    });
}

/// DECISIONS 28: a reported `-db` sequence with a taxid is written (`HitDescr_taxid`, the frozen
/// rows `db.sa.x16_taxid.{15,16}`) and, when `taxdb.bti` is on the search path (the current
/// directory, `BLASTDB`), NCBI asks the taxonomy database: whatever the file holds, a taxid it
/// cannot name leaves the `HitDescr` with the id alone (the empty `taxdb.bti` is a damaged
/// database). A database without taxids is not touched by the taxdb.
#[test]
fn a_taxdb_that_names_nothing_leaves_the_id_alone() {
    let tests = test_file("db_search");
    let taxid_db = tests.join("x16_taxid");
    let query = tests.join("x16_taxid_q.faa");
    let plain_db = tests.join("residues");
    let plain_query = tests.join("residues_q.faa");
    let dir = scratch("outfmt16_blastp_taxdb");
    fs::write(dir.join("taxdb.bti"), b"").unwrap();
    fn as_str(args: &[String]) -> Vec<&str> {
        args.iter().map(String::as_str).collect()
    }
    for format in ["15", "16"] {
        let args = |db: &Path, query: &Path| {
            vec![
                "blastp".to_string(),
                "-query".to_string(),
                query.to_str().unwrap().to_string(),
                "-db".to_string(),
                db.to_str().unwrap().to_string(),
                "-outfmt".to_string(),
                format.to_string(),
            ]
        };
        // without a taxdb: the taxid is written, no scientific name
        let work = scratch("outfmt16_blastp_nottaxdb");
        let output = run_in(&work, &as_str(&args(&taxid_db, &query)), &[]);
        assert_eq!(output.status.code(), Some(0));
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(text.contains("9606"), "{text}");
        assert!(text.contains("accession"), "{text}");
        assert!(!text.contains("sciname"), "{text}");
        // taxdb.bti in BLASTDB, or in the current directory
        let elsewhere = scratch("outfmt16_blastp_nottaxdb2");
        for (cwd, env) in [
            (elsewhere.path(), vec![("BLASTDB", dir.to_str().unwrap())]),
            (dir.path(), vec![]),
        ] {
            let output = run_in(cwd, &as_str(&args(&taxid_db, &query)), &env);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(0), "{format} {env:?}: {stderr}");
            let text = String::from_utf8_lossy(&output.stdout);
            assert!(text.contains("gnl|BL_ORD_ID|"), "{text}");
            for gone in ["accession", "title", "9606", "sciname"] {
                assert!(
                    !text.contains(&format!("\"{gone}\"")) && !text.contains(&format!("<{gone}>")),
                    "{gone} in {text}"
                );
            }
            // the hits keep their lengths and alignments
            assert!(text.contains("hsps"), "{text}");
            assert!(stderr.is_empty(), "{stderr}");
            // a database without taxids is not touched by the taxdb
            let output = run_in(&dir, &as_str(&args(&plain_db, &plain_query)), &[]);
            assert_eq!(
                output.status.code(),
                Some(0),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(!String::from_utf8_lossy(&output.stdout).contains("sciname"));
        }
    }
}

/// The rows `db.sa.x16_taxid.*` of `db_search_manifest/blastp.tsv` (OF5a part 1b: outfmt 15 and 16 with
/// a taxonomy database in `BLASTDB`; the rows with `warn` in their name also have a query file with
/// a reader warning, and some a `BATCH_SIZE`), at one, four, eight and sixteen threads: the bytes
/// of NCBI BLAST+ 2.17.0 (`blastp -num_threads 1`) for stdout, stderr and the exit status, as
/// `xml2_json::taxdb_rows_match_the_frozen_bytes` says. Only the rows that name a variable run.
#[test]
fn the_taxdb_rows_match_the_frozen_ncbi_bytes_at_1_4_8_and_16_threads() {
    xml2_json::taxdb_rows_match_the_frozen_bytes(&Rows {
        program: "blastp",
        manifest: "blastp.tsv",
        prefix: "db.sa.x16_taxid.",
        without_variables: false,
        options_in_extra: false,
        min_rows: 20,
        min_warn_rows: 4,
    });
}

/// A first batch that fails to read (the whole file is one batch, `firstbad_blastp_*`): NCBI has
/// written the prolog (`PrintProlog` comes before the first batch is read) and nothing else; the
/// error and the exit status 1 are NCBI's.
#[test]
fn a_first_batch_that_fails_to_read_leaves_the_prolog_alone() {
    xml2_json::equals_frozen(&BLASTP, "firstbad_blastp", "qprot_bad.faa", &[], &[], 1);
}

/// A score matrix that the engine does not support (`-matrix blosum62`, in lower case) stops the
/// search after the prolog (`matrix_blastp_*`): exit status 3 and `unsupported score matrix`.
#[test]
fn an_unsupported_matrix_leaves_the_prolog_alone() {
    xml2_json::equals_frozen(
        &BLASTP,
        "matrix_blastp",
        "qprot_unsearched.faa",
        &["-matrix", "blosum62"],
        &[],
        3,
    );
}

/// A query of X only is a batch NCBI does not search when `BATCH_SIZE` puts it alone: its `Search`
/// has no `hits` member and ` \nNo hits found` after the message (`unsearched_blastp_*`:
/// `BATCH_SIZE=100`, queries `qp1`, `inv1`, `qp2`, `inv2`), as for BLASTN.
#[test]
fn a_query_of_an_unsearched_batch_has_no_hits_member_and_the_no_hits_suffix() {
    xml2_json::equals_frozen(
        &BLASTP,
        "unsearched_blastp",
        "qprot_unsearched.faa",
        &[],
        &[("BATCH_SIZE", "100")],
        0,
    );
    let out = frozen_text("unsearched_blastp_db_16.out");
    assert!(out.contains("No hits found &#xa;No hits found"), "{out}");
}

/// A query of an unsearched batch lists no `query-masking`, and a query of a searched batch lists
/// its SEG region (`unsearchedmask_blastp_*`: `BATCH_SIZE=10 blastp -seg yes`, queries `qp1` with a
/// run of Q, `inv1` of X, a query of Q that SEG masks whole, `qp2`): the region of `qp1` is the
/// only one in the document.
#[test]
fn a_query_of_an_unsearched_batch_lists_no_masks() {
    xml2_json::equals_frozen(
        &BLASTP,
        "unsearchedmask_blastp",
        "qprot_unsearched_seg.faa",
        &["-seg", "yes"],
        &[("BATCH_SIZE", "10")],
        0,
    );
    let out = frozen_text("unsearchedmask_blastp_sub_16.out");
    assert_eq!(out.matches("<query-masking>").count(), 1, "{out}");
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6 and 7,
/// since DBID item T: the volume's lookup of each fetched subject's taxid) and by 15 and 16, and by
/// no other: a `taxdb.bti` of the search path whose record of the database's taxid (9606) NCBI
/// reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no byte of outfmt 8 and
/// adds no line to standard error, while the other formats refuse it (rc 1, DBID DECISIONS 13 (3))
/// at 1, 4, 8 and 16 threads. BLASTP writes nothing to standard output then but outfmt 0's prolog,
/// which it writes before its first batch, as NCBI does (line RG item T4b-f). Outfmt 15 and 16
/// keep their prologs (the first 20 or 275 bytes without the taxonomy database), as the body of
/// the test says (`xml2_json::taxdb_is_read_by_the_prefetching_formats_only`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:361-368
#[test]
fn the_taxdb_is_read_by_the_prefetching_formats_only() {
    xml2_json::taxdb_is_read_by_the_prefetching_formats_only(&Prefetch {
        program: "blastp",
        db: "tests/db_search/x16_taxid",
        query: "tests/db_search/x16_taxid_q.faa",
        options: &[],
        formats: &["8", "0", "5", "6", "7"],
        unchanged: &["8"],
    });
}
