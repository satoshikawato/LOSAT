//! `tblastx -outfmt 11` (the BLAST archive) against the bytes that NCBI BLAST+ 2.17.0 `tblastx
//! -num_threads 1` writes, for the cases that need an environment variable or a failing run (the
//! searches without them are the `sa.arch.tbx.*` rows of `outfmt0_manifest.tsv` and the
//! `db.sa.arch.tbx.*` rows of `db_search_manifest/tblastx.tsv`): `BATCH_SIZE` (one archive per query
//! batch, `EffectiveSearchSpace` per batch, an unsearched batch repeating the last value, a
//! batch whose first query has no valid context 0, queries of different lengths in a batch, the
//! batch's own SEG masks), a reader error in the second batch (the archive of the first batch,
//! then an error archive, rc 1), `ARCHIVE_FORMAT` (`bin...` in any case: ASN.1 binary; `xml`:
//! NCBI's XML archive; any other value that is not empty: nothing is written, rc 0), `-outfmt "11 qseqid"` (the specification
//! is ignored), the errors NCBI turns into an error archive (a `-subject` or `-query` file that
//! does not exist, a `-subject_loc` past the end of a subject, a `-query_loc` past the end of
//! every query, a subject file with no letters), a query file with no letters (rc 3), an empty
//! query file (`Query is Empty!`, nothing written, rc 0), and the places where NCBI writes no
//! Bioseq, so that a `-subject` title outside `0x20..=0x7E` is no reason to refuse (the
//! `u8_*` cases).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/tbx_<case>.out` and `.err`, written by NCBI's `tblastx
//! -num_threads 1 <args> -outfmt 11` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_tbx_tests.sh and ..._tests2.sh of the line OF8 records). Every
//! case runs at 1, 4, 8 and 16 threads, and the multi-batch case also with each strict-set switch
//! whose new side the default run reaches turned off (`LOSAT_X_TBX...=0`). A database that does
//! not exist (rc 2) carries the search path in its message, which depends on where the test runs:
//! only the structure is compared.

use std::process::Output;

use crate::format_bodies::archive::{self, Case, Program};
use crate::support::scratch;

const TBLASTX: Program = Program {
    name: "tblastx",
    frozen: "tbx_",
    query: "arch_tbx_q.fna",
    subject: "arch_tbx_s.fna",
    missing_query: "no_such_query.fna",
    database_kind: "nucleotide",
    plain_query: "arch_tbx_q.fna",
};

/// The database of the cases that search one (`-db tests/db_search/arch_tbx_snucl`).
const DB: &str = "arch_tbx_snucl";

fn input(name: &str) -> String {
    archive::input(name)
}

/// One run of `losat tblastx` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    archive::run(&TBLASTX, env, args, threads)
}

const BATCH: (&str, &str) = ("BATCH_SIZE", "200");
const BIN_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "bin");
const XML_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "xml");

fn case(
    name: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    extra: &'static [&'static str],
    rc: i32,
) -> Case {
    Case {
        name,
        env,
        query,
        subject: "arch_tbx_s.fna",
        extra,
        outfmt: "11",
        rc,
        db: None,
    }
}

fn cases() -> Vec<Case> {
    vec![
        case("default_sub_xml", &[XML_FORMAT], "arch_tbx_q.fna", &[], 0),
        case("batches_sub", &[BATCH], "arch_tbx_batches.fna", &[], 0),
        case(
            "batches_sub_bin",
            &[BIN_FORMAT, BATCH],
            "arch_tbx_batches.fna",
            &[],
            0,
        ),
        case(
            "batch1_sub",
            &[("BATCH_SIZE", "1")],
            "arch_tbx_batches.fna",
            &[],
            0,
        ),
        case(
            "warn_sub",
            &[("BATCH_SIZE", "60")],
            "arch_tbx_warn.fna",
            &["-max_target_seqs", "2"],
            0,
        ),
        case("bad_sub", &[BATCH], "arch_tbx_bad.fna", &[], 1),
        case(
            "bad_sub_bin",
            &[BIN_FORMAT, BATCH],
            "arch_tbx_bad.fna",
            &[],
            1,
        ),
        case(
            "bad_first_sub",
            &[("BATCH_SIZE", "15000")],
            "arch_tbx_bad.fna",
            &[],
            1,
        ),
        case(
            "invbatch_sub",
            &[("BATCH_SIZE", "40")],
            "arch_tbx_invalid.fna",
            &[],
            0,
        ),
        case(
            "invfirst_sub",
            &[("BATCH_SIZE", "1")],
            "arch_tbx_invalid.fna",
            &[],
            0,
        ),
        case(
            "invonly_sub",
            &[("BATCH_SIZE", "40")],
            "arch_tbx_invonly.fna",
            &[],
            0,
        ),
        case(
            "stop1batch_sub",
            &[("BATCH_SIZE", "130")],
            "arch_tbx_stop1.fna",
            &[],
            0,
        ),
        case(
            "lenbatch_sub",
            &[("BATCH_SIZE", "300")],
            "arch_tbx_len.fna",
            &[],
            0,
        ),
        case(
            "segbatch_sub",
            &[("BATCH_SIZE", "100")],
            "arch_tbx_seg.fna",
            &[],
            0,
        ),
        case(
            "qlocbatch_sub",
            &[BATCH],
            "arch_tbx_batches.fna",
            &["-query_loc", "100-120"],
            0,
        ),
        case(
            "zero_sub",
            &[("BATCH_SIZE", "0")],
            "arch_tbx_batches.fna",
            &[],
            3,
        ),
        case(
            "env_bin_upper",
            &[("ARCHIVE_FORMAT", "BIN")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_binary",
            &[("ARCHIVE_FORMAT", "binary")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_empty",
            &[("ARCHIVE_FORMAT", "")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_foo",
            &[("ARCHIVE_FORMAT", "foo")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_spbin",
            &[("ARCHIVE_FORMAT", " bin")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_asn",
            &[("ARCHIVE_FORMAT", "asn")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        case(
            "env_text",
            &[("ARCHIVE_FORMAT", "text")],
            "arch_tbx_q.fna",
            &[],
            0,
        ),
        Case {
            outfmt: "11 qseqid",
            ..case("spec", &[], "arch_tbx_q.fna", &[], 0)
        },
        Case {
            subject: "does_not_exist.fa",
            ..case("nosubject", &[], "arch_tbx_q.fna", &[], 1)
        },
        // `-lcase_masking`: a one-letter run on the first letter of a SEG interval (the order of
        // the merge, `mask_lcase`).
        Case {
            subject: "arch_tbx_lcase_tie_s.fna",
            ..case(
                "lcase_tie_sub",
                &[],
                "arch_tbx_lcase_tie_q.fna",
                &["-lcase_masking"],
                0,
            )
        },
        // `-lcase_masking`: the `LCaseMask` parameters, the results' masks, a subject's lower case.
        Case {
            subject: "arch_tbx_lcase_s.fna",
            ..case(
                "lcase_sub",
                &[],
                "arch_tbx_lcase_q.fna",
                &["-lcase_masking"],
                0,
            )
        },
        Case {
            subject: "arch_tbx_lcase_s.fna",
            ..case(
                "lcase_qloc_sub",
                &[],
                "arch_tbx_lcase_q.fna",
                &["-lcase_masking", "-query_loc", "110-355"],
                0,
            )
        },
        Case {
            subject: "arch_tbx_lcase_s.fna",
            ..case(
                "lcase_soft_sub",
                &[],
                "arch_tbx_lcase_q.fna",
                &["-lcase_masking", "-soft_masking", "true", "-seg", "no"],
                0,
            )
        },
        case("noquery_sub", &[], "no_such_query.fna", &[], 1),
        case("empty_query", &[], "arch_tbx_empty.fna", &[], 0),
        case("emptyonly", &[], "arch_tbx_emptyonly.fna", &[], 3),
        Case {
            subject: "arch_tbx_s_emptyonly.fna",
            ..case("emptysubjfile", &[], "arch_tbx_q.fna", &[], 3)
        },
        case(
            "qlocbad",
            &[],
            "arch_tbx_q.fna",
            &["-query_loc", "500-600"],
            3,
        ),
        case(
            "slocbad",
            &[],
            "arch_tbx_q.fna",
            &["-subject_loc", "5000-6000"],
            1,
        ),
        Case {
            db: Some(DB),
            ..case("noquery_db", &[], "no_such_query.fna", &[], 1)
        },
        // Q3: a `-subject` title outside `0x20..=0x7E` is no reason to refuse where NCBI writes no
        // Bioseq (an error archive, or nothing): these are NCBI's bytes.
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case("u8_empty_query", &[], "arch_tbx_empty.fna", &[], 0)
        },
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case("u8_noquery", &[], "no_such_query.fna", &[], 1)
        },
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case(
                "u8_bad_first",
                &[("BATCH_SIZE", "15000")],
                "arch_tbx_bad.fna",
                &[],
                1,
            )
        },
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case(
                "u8_zero",
                &[("BATCH_SIZE", "0")],
                "arch_tbx_batches.fna",
                &[],
                3,
            )
        },
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case(
                "u8_qlocbad",
                &[],
                "arch_tbx_q.fna",
                &["-query_loc", "500-600"],
                3,
            )
        },
        Case {
            subject: "arch_tbx_s_utf8.fna",
            ..case("u8_emptyonly", &[], "arch_tbx_emptyonly.fna", &[], 3)
        },
        // A query title outside the range in the batch that a reader error interrupts is not
        // written by NCBI (nor refused).
        case("u8_interrupted", &[BATCH], "arch_tbx_bad_u8.fna", &[], 1),
    ]
}

/// The runs of the strict-set test: (case, switch). `=0` is the reference side of each switch,
/// so a pair is listed only when the default run takes the new side (4 threads, `LOSAT_X_REACH`
/// on `batches_sub`) or the switch acts on every run (class `always`); the `=0` run then takes a
/// path other than the default one. The seed stage's switches (`SEEDCOMPACT`,
/// `TBXHITBF`, `TBXKMERGE`, `TBXSCANBF`), the pool's (`TBXNEXT`, `TBXQFRAMES`, `TBXRPTPAR`,
/// `TBXPIPE`: the next batch starts while the batch before links) change what the search does,
/// not what the archive reads: the first query's block, search space and masks and the final hits.
/// `DISPTABLE` (graduated 2026-10-27) was not here: it acted only where a format reads displayed
/// counts, which outfmt 11 never builds, so its `=0` run was the default run. `lenbatch_sub` x
/// `TBXPIPE` is not here for the same reason (4 threads take the reference side on that case).
/// `TBXEXTBATCH`, `TBXLUT`, `TBXPREFETCH`, `TBXQSLICE`, `TBXUNITMASK` and `SEEDUNMAP` are not
/// needed: they change only the seed scan of the PAIRPAR units (value switches reach their new side
/// with a small value on a 200 kb pair), and the archive reads the final hits and the batch
/// set-up's query statistics, which are made before the seed stage. The review sweep (26 switches,
/// `ERFABSORB`, `SUMPMEMO`, `TBXFRAMES` and `TBXUNGAP` since graduated, against 26 archive
/// cases, `S/of8/logs/RESULTS_impl_b3.md`) covers every switch.
const STRICT_SET_RUNS: &[(&str, &str)] = &[
    ("batches_sub", "LOSAT_X_SEEDCOMPACT"),
    ("batches_sub", "LOSAT_X_TBXHITBF"),
    ("batches_sub", "LOSAT_X_TBXKMERGE"),
    ("batches_sub", "LOSAT_X_TBXNEXT"),
    ("batches_sub", "LOSAT_X_TBXPIPE"),
    ("batches_sub", "LOSAT_X_TBXQFRAMES"),
    ("batches_sub", "LOSAT_X_TBXRPTPAR"),
    ("batches_sub", "LOSAT_X_TBXSCANBF"),
    ("segbatch_sub", "LOSAT_X_TBXQFRAMES"),
    ("stop1batch_sub", "LOSAT_X_TBXPIPE"),
];

#[test]
fn archives_equal_ncbis_at_1_4_8_and_16_threads() {
    archive::archives_equal_ncbis(&TBLASTX, &cases(), &["1", "4", "8", "16"]);
}

/// The paths of the strict set write the archives their `=0` side writes: the runs of
/// `STRICT_SET_RUNS` are compared with the switch turned off.
#[test]
fn the_strict_set_does_not_change_the_archives() {
    archive::strict_set_does_not_change_the_archives(&TBLASTX, &cases(), STRICT_SET_RUNS);
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    archive::out_file_receives_the_archive(&TBLASTX, &[]);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT): the archive holds `#` for each byte and standard error one report for each
/// byte, for a query of a batch that NCBI completes (a batch before a reader error too) and for
/// the `-subject` records whenever a batch is completed (NCBI's bytes are frozen in
/// `tests/archive_replaced/`; where NCBI writes no Bioseq the `u8_*` cases above carry them); a
/// `-db` name names a database that does not exist.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let plain_query = input("arch_tbx_q.fna");
    let plain_subject = input("arch_tbx_s.fna");
    let utf8_query = input("arch_tbx_q_utf8.fna");
    let utf8_subject = input("arch_tbx_s_utf8.fna");
    let del = scratch("outfmt11_tbx_title");
    // 0x7F is outside the range as well.
    let del_query = del.join("del_query.fna");
    std::fs::write(
        &del_query,
        b">t ti\x7ftle\nGACATCTAGGTTCAACACAGTGTGTTAAAGGCTGTTTTCGCT\n",
    )
    .unwrap();
    let del_query = del_query.to_str().unwrap().to_string();
    for (query, subject, role, env) in [
        (&utf8_query, &plain_subject, "query", &[][..]),
        (&plain_query, &utf8_subject, "subject", &[][..]),
        (&del_query, &plain_subject, "query (0x7F)", &[][..]),
        // The first batch is completed before the reader error of the second: its queries are
        // written (the archive) by NCBI.
        (
            &input("arch_tbx_bad_u8first.fna"),
            &plain_subject,
            "query of a batch before a reader error",
            &[BATCH][..],
        ),
        // With `-subject` every archive repeats the subjects: the batch before a reader error
        // is written.
        (
            &input("arch_tbx_bad.fna"),
            &utf8_subject,
            "subject with a batch before a reader error",
            &[BATCH][..],
        ),
    ] {
        let args = ["-query", query, "-subject", subject, "-outfmt", "11"];
        let output = run(env, &args, "1");
        // A batch before a reader error is written, then the error (status 1).
        let status = if role.contains("reader error") { 1 } else { 0 };
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert_eq!(output.status.code(), Some(status), "{role}: {stderr}");
        let kind = if role.contains("0x7F") { "del" } else { "utf8" };
        archive::assert_replaced(kind, &output, role);
        // The same title is plain text in outfmt 8 (or the run reaches the reader error).
        let args = ["-query", query, "-subject", subject, "-outfmt", "8"];
        archive::plain_in_outfmt_8(&TBLASTX, env, &args, &format!("{role}: outfmt 8"), status);
    }
    // With `-out` the archive goes to the file and the reports to standard error.
    for (query, subject) in [(&utf8_query, &plain_subject), (&plain_query, &utf8_subject)] {
        let out = del.join("archive.asn");
        let _ = std::fs::remove_file(&out);
        let out_arg = out.to_str().unwrap().to_string();
        let args = [
            "-query", query, "-subject", subject, "-outfmt", "11", "-out", &out_arg,
        ];
        let output = run(&[], &args, "1");
        assert_eq!(output.status.code(), Some(0));
        assert!(
            output.stdout.is_empty(),
            "the archive goes to the -out file"
        );
        assert!(
            String::from_utf8_lossy(&std::fs::read(&out).unwrap()).contains("caf##"),
            "the -out file holds the title as `caf##`"
        );
        assert_eq!(
            String::from_utf8_lossy(&output.stderr)
                .matches("Bad char [")
                .count(),
            2
        );
    }
    archive::missing_database_names(&TBLASTX);
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    archive::missing_database_gives_an_error_archive(&TBLASTX);
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. NCBI 2.17.0
/// with a missing `-query`: rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, the error
/// archive of `noquery_sub` for ` 11 `.
#[test]
fn an_outfmt_spec_gets_no_error_archive() {
    archive::outfmt_spec_gets_no_error_archive(&TBLASTX);
}
