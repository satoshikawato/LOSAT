//! `tblastn -outfmt 11` (the BLAST archive) against the bytes that NCBI BLAST+ 2.17.0 `tblastn
//! -num_threads 1` writes, for the cases that need an environment variable or a failing run (the
//! searches without them are the `sa.arch.tbn.*` rows of `outfmt0_manifest.tsv` and the
//! `db.sa.arch.tbn.*` rows of `db_search_manifest/tblastn.tsv`): `BATCH_SIZE` (one archive per query
//! batch, `EffectiveSearchSpace` per batch, an unsearched batch repeating the last value, the
//! batch's own SEG and `LCaseMask` masks), a reader error in the second batch (the archive of the
//! first batch, then an error archive, rc 1), `ARCHIVE_FORMAT` (`bin...` in any case: ASN.1
//! binary; `xml`: NCBI's XML archive; any other value that is not empty: nothing is written, rc 0), `-outfmt "11 qseqid"`
//! (the specification is ignored), the errors NCBI turns into an error archive (a `-subject` or
//! `-query` file that does not exist, a `-subject_loc` past the end of a subject, a `-query_loc`
//! past the end of every query, a subject file with no letters), a query file with no letters
//! (rc 3), and an empty query file (`Query is Empty!`, nothing written, rc 0).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/tbn_<case>.out` and `.err`, written by NCBI's `tblastn
//! -num_threads 1 <args> -outfmt 11` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_tbn_tests.sh of the line OF8 records). Every case runs at 1, 4, 8
//! and 16 threads, and the multi-batch cases also with each strict-set switch of the search turned
//! off (`LOSAT_X_TBN...=0`). A database that does not exist (rc 2) carries the search path in its
//! message, which depends on where the test runs: only the structure is compared.

use std::process::Output;

use crate::format_bodies::archive::{self, Case, Program};
use crate::support::{crate_dir, scratch};

const TBLASTN: Program = Program {
    name: "tblastn",
    frozen: "tbn_",
    query: "arch_tbn_q.faa",
    subject: "arch_tbn_s.fna",
    missing_query: "no_such_query.faa",
    database_kind: "nucleotide",
    plain_query: "arch_tbn_q.faa",
};

/// The database of the cases that search one (`-db tests/db_search/arch_tbn_snucl`).
const DB: &str = "arch_tbn_snucl";

fn input(name: &str) -> String {
    archive::input(name)
}

/// One run of `losat tblastn` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    archive::run(&TBLASTN, env, args, threads)
}

const BATCH: (&str, &str) = ("BATCH_SIZE", "150");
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
        subject: "arch_tbn_s.fna",
        extra,
        outfmt: "11",
        rc,
        db: None,
    }
}

fn cases() -> Vec<Case> {
    vec![
        case("default_sub_xml", &[XML_FORMAT], "arch_tbn_q.faa", &[], 0),
        case("batches_sub", &[BATCH], "arch_tbn_batches.faa", &[], 0),
        case(
            "batches_sub_bin",
            &[BIN_FORMAT, BATCH],
            "arch_tbn_batches.faa",
            &[],
            0,
        ),
        case(
            "batch1_sub",
            &[("BATCH_SIZE", "1")],
            "arch_tbn_batches.faa",
            &[],
            0,
        ),
        case(
            "warn_sub",
            &[("BATCH_SIZE", "60")],
            "arch_tbn_warn.faa",
            &["-max_target_seqs", "2"],
            0,
        ),
        case("bad_sub", &[BATCH], "arch_tbn_bad.faa", &[], 1),
        case(
            "bad_sub_bin",
            &[BIN_FORMAT, BATCH],
            "arch_tbn_bad.faa",
            &[],
            1,
        ),
        case(
            "bad_first_sub",
            &[("BATCH_SIZE", "15000")],
            "arch_tbn_bad.faa",
            &[],
            1,
        ),
        case(
            "invbatch_sub",
            &[("BATCH_SIZE", "40")],
            "arch_tbn_invbatch.faa",
            &[],
            0,
        ),
        case(
            "invfirst_sub",
            &[("BATCH_SIZE", "1")],
            "arch_tbn_invalid.faa",
            &[],
            0,
        ),
        case(
            "invonly_sub",
            &[("BATCH_SIZE", "40")],
            "arch_tbn_invonly.faa",
            &[],
            0,
        ),
        case(
            "lcbatch_sub",
            &[BATCH],
            "arch_tbn_lc.faa",
            &["-lcase_masking"],
            0,
        ),
        case(
            "segbatch_sub",
            &[("BATCH_SIZE", "100")],
            "arch_tbn_lowc.faa",
            &[],
            0,
        ),
        case(
            "qlocbatch_sub",
            &[BATCH],
            "arch_tbn_batches.faa",
            &["-query_loc", "100-120"],
            0,
        ),
        case(
            "zero_sub",
            &[("BATCH_SIZE", "0")],
            "arch_tbn_batches.faa",
            &[],
            3,
        ),
        case(
            "env_bin_upper",
            &[("ARCHIVE_FORMAT", "BIN")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_binary",
            &[("ARCHIVE_FORMAT", "binary")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_empty",
            &[("ARCHIVE_FORMAT", "")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_foo",
            &[("ARCHIVE_FORMAT", "foo")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_spbin",
            &[("ARCHIVE_FORMAT", " bin")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_asn",
            &[("ARCHIVE_FORMAT", "asn")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        case(
            "env_text",
            &[("ARCHIVE_FORMAT", "text")],
            "arch_tbn_q.faa",
            &[],
            0,
        ),
        Case {
            outfmt: "11 qseqid",
            ..case("spec", &[], "arch_tbn_q.faa", &[], 0)
        },
        Case {
            subject: "does_not_exist.fa",
            ..case("nosubject", &[], "arch_tbn_q.faa", &[], 1)
        },
        case("noquery_sub", &[], "no_such_query.faa", &[], 1),
        case("empty_query", &[], "arch_tbn_empty.faa", &[], 0),
        case("emptyonly", &[], "arch_tbn_emptyonly.faa", &[], 3),
        Case {
            subject: "arch_tbn_s_emptyonly.fna",
            ..case("emptysubjfile", &[], "arch_tbn_q.faa", &[], 0)
        },
        case(
            "qlocbad",
            &[],
            "arch_tbn_q.faa",
            &["-query_loc", "500-600"],
            3,
        ),
        case(
            "slocbad",
            &[],
            "arch_tbn_q.faa",
            &["-subject_loc", "5000-6000"],
            1,
        ),
        Case {
            db: Some(DB),
            ..case("noquery_db", &[], "no_such_query.faa", &[], 1)
        },
    ]
}

/// The runs of the strict-set test: (case, switch, side the default run reaches). `=0` is the
/// reference side of each switch, so a pair is listed only when the default run takes the new
/// side (4 threads, `LOSAT_X_REACH`, OF8b2 review N1); the `=0` run then takes a path other than
/// the default one.
///
/// - `LOSAT_X_TBNSTORE`: new in every `-subject` run (the plans pack per plan); the archive reads
///   the records on the `=0` side whichever the switch says, so one case is enough.
/// - `LOSAT_X_TBNBATCHRULE`: new only where a batch is searched on its own (`batch1_sub`,
///   `warn_sub`).
/// - `LOSAT_X_TBNOWNPOOLS`: new in the multi-batch cases below (ref only in `batch1_sub` and
///   `warn_sub`). `LOSAT_X_TBNFLOWHELP` (class always): it acts in every wait of
///   the subject flow, which runs in the multi-batch cases below and not in `batch1_sub` and
///   `warn_sub`. `batches_sub_bin` is `batches_sub`'s search and is left out.
/// - `LOSAT_X_TBNKEEPFEW` is not here: with `-subject` and these inputs the default run reaches
///   its ref side only (or not at all), so a `=0` run would repeat the default path, and no
///   fixture reaches the new side (it needs a database of about 30 Mb). The review checked it by
///   hand on a 30.0 Mb database (675 records, `BATCH_SIZE=300`, 8 proteins, 4 threads): the 7
///   archives equal NCBI's with and without `LOSAT_X_TBNKEEPFEW=0`.
const STRICT_SET_RUNS: &[(&str, &str)] = &[
    ("batches_sub", "LOSAT_X_TBNSTORE"),
    ("batch1_sub", "LOSAT_X_TBNBATCHRULE"),
    ("warn_sub", "LOSAT_X_TBNBATCHRULE"),
    ("batches_sub", "LOSAT_X_TBNOWNPOOLS"),
    ("invbatch_sub", "LOSAT_X_TBNOWNPOOLS"),
    ("lcbatch_sub", "LOSAT_X_TBNOWNPOOLS"),
    ("qlocbatch_sub", "LOSAT_X_TBNOWNPOOLS"),
    ("segbatch_sub", "LOSAT_X_TBNOWNPOOLS"),
    ("batches_sub", "LOSAT_X_TBNFLOWHELP"),
    ("invbatch_sub", "LOSAT_X_TBNFLOWHELP"),
    ("lcbatch_sub", "LOSAT_X_TBNFLOWHELP"),
    ("qlocbatch_sub", "LOSAT_X_TBNFLOWHELP"),
    ("segbatch_sub", "LOSAT_X_TBNFLOWHELP"),
];

#[test]
fn archives_equal_ncbis_at_1_4_8_and_16_threads() {
    archive::archives_equal_ncbis(&TBLASTN, &cases(), &["1", "4", "8", "16"]);
}

/// The paths of the strict set (`LOSAT_X_TBNSTORE`, which a run that writes the archive does not
/// take for `-subject`: the archive writes the subjects' letters, `LOSAT_X_TBNOWNPOOLS`,
/// `LOSAT_X_TBNBATCHRULE`, `LOSAT_X_TBNFLOWHELP`) write the archives their `=0` side writes: the
/// runs of `STRICT_SET_RUNS` are compared with the switch turned off.
#[test]
fn the_strict_set_does_not_change_the_archives() {
    archive::strict_set_does_not_change_the_archives(&TBLASTN, &cases(), STRICT_SET_RUNS);
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    archive::out_file_receives_the_archive(&TBLASTN, &[]);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT), query and `-subject`, also in a batch that NCBI completes before a reader
/// error (its archive is written before the error); a `-db` name names a database that does not
/// exist. NCBI's bytes are frozen in `tests/archive_replaced/`.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let dir = scratch("outfmt11_tbn_title");
    let plain_subject = crate_dir().join(input("arch_tbn_s.fna"));
    let plain_subject = plain_subject.to_str().unwrap();
    archive::titled_queries_and_subjects(
        &TBLASTN,
        &dir,
        "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCW",
        "ATGAAAGTGCTGGCGGCGGGCATTGTGGCGCTGCTGGCGAAAGTGCTGGCG",
        &["query", "subject"],
    );
    // A bad title in the first batch and a reader error in the second (`BATCH_SIZE=150`).
    let bad = dir.join("utf_bad.faa");
    std::fs::write(
        &bad,
        b">bq1 caf\xc3\xa9 title\nMWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHP\n\
          CNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG\n\
          >bq2 ok\nSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMA\n\
          >bq3 bad\nMKV==\n",
    )
    .unwrap();
    for format in ["11", "8"] {
        let output = run(
            &[("BATCH_SIZE", "150")],
            &[
                "-query",
                bad.to_str().unwrap(),
                "-subject",
                plain_subject,
                "-outfmt",
                format,
            ],
            "1",
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{format}: {stderr}");
        if format == "11" {
            // The first batch is completed: its archive is written with the title as `caf##`,
            // before the reader error.
            archive::assert_replaced("utf8", &output, format);
            // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
            assert!(
                stderr.contains(&*losat::wording::losat_text("CFastaReader: ")),
                "{format}: {stderr}"
            );
        } else {
            // Without the archive the run reaches the reader error.
            // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
            assert!(
                stderr.contains(&*losat::wording::losat_text("CFastaReader: ")),
                "{format}: {stderr}"
            );
        }
    }
    archive::missing_database_names(&TBLASTN);
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    archive::missing_database_gives_an_error_archive(&TBLASTN);
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. NCBI 2.17.0
/// with a missing `-query`: rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, the error
/// archive of `noquery_sub` for ` 11 `.
#[test]
fn an_outfmt_spec_gets_no_error_archive() {
    archive::outfmt_spec_gets_no_error_archive(&TBLASTN);
}
