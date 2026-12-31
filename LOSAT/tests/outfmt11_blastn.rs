//! `blastn -outfmt 11` (the BLAST archive) against the bytes that NCBI BLAST+ 2.17.0 `blastn
//! -num_threads 1` writes, for the cases that need an environment variable or a failing run (the
//! searches without them are the `sa.arch.bn.*` rows of `outfmt0_manifest.tsv` and the
//! `db.sa.arch.bn.*` rows of `db_search_manifest/blastn.tsv`): `BATCH_SIZE` (one archive per query
//! batch, `EffectiveSearchSpace` per batch), a reader error in the second batch (the archive of
//! the first batch, then an error archive, rc 1), `ARCHIVE_FORMAT` (`bin...` in any case:
//! ASN.1 binary; `xml` in any case: NCBI's XML archive; any other value that is not empty: nothing
//! is written, rc 0), `-outfmt
//! "11 qseqid"` (the specification is ignored), a `-subject` file that does not exist (an error
//! archive, rc 1), a `-query` file that does not exist (an error archive, rc 1, with `-subject` and with
//! `-db`), a run that ends with messages no archive carried (an empty pipe as the query with `-max_target_seqs 1`:
//! an error archive without an error, rc 0) and an empty query file (`Query is Empty!`, nothing written, rc 0).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/<case>.out` and `.err`, written by NCBI's `blastn
//! -num_threads 1 <args> -outfmt 11` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_tests.sh of the line OF8 records). Every case runs at 1, 4, 8
//! and 16 threads, and the batch cases without report streaming (`LOSAT_X_RPTSTREAM=0`, the
//! archives of every batch written after the search from the batch ranges) and with it (`=1`).
//! A database that does not exist (rc 2) carries the search path in its message, which depends
//! on where the test runs: only the structure is compared.

use std::path::Path;
use std::process::Output;

use crate::format_bodies::archive::{self, Case, Program};
use crate::support::{crate_dir, losat, scratch, LosatCommand};

const BLASTN: Program = Program {
    name: "blastn",
    frozen: "",
    query: "arch_q.fna",
    subject: "arch_s.fna",
    missing_query: "no_such_query.fna",
    database_kind: "nucleotide",
    plain_query: "arch_s.fna",
};

fn frozen(name: &str, ext: &str) -> Vec<u8> {
    archive::frozen(&BLASTN, name, ext)
}

fn input(name: &str) -> String {
    archive::input(name)
}

/// One run of `losat blastn` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    archive::run(&BLASTN, env, args, threads)
}

/// `run` from the directory `cwd`.
fn run_in(cwd: &Path, env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    losat()
        .current_dir(cwd)
        .arg("blastn")
        .args(args)
        .threads(threads)
        .vars(env)
        .output()
        .expect("run losat")
}

const BATCH: (&str, &str) = ("BATCH_SIZE", "500");
const BIN_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "bin");
const XML_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "xml");

const CASES: &[Case] = &[
    Case {
        name: "default_sub_xml",
        env: &[XML_FORMAT],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    // Titles with bytes from 0x7F up (UTF-8 in a query and a subject title, 0x7F in a query
    // title): NCBI's XML archive writes them raw in the titles and as octal escapes in the
    // DefLine.
    Case {
        name: "u8_titles_sub_xml",
        env: &[XML_FORMAT],
        query: "arch_u8_q.fna",
        subject: "arch_u8_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "bad_sub_xml",
        env: &[XML_FORMAT, BATCH],
        query: "arch_bad.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 1,
        ..Case::PLAIN
    },
    Case {
        name: "batches_sub",
        env: &[BATCH],
        query: "arch_batches.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "batches_sub_bin",
        env: &[BIN_FORMAT, BATCH],
        query: "arch_batches.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "bad_sub",
        env: &[BATCH],
        query: "arch_bad.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 1,
        ..Case::PLAIN
    },
    Case {
        name: "bad_sub_bin",
        env: &[BIN_FORMAT, BATCH],
        query: "arch_bad.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 1,
        ..Case::PLAIN
    },
    Case {
        name: "env_bin_upper",
        env: &[("ARCHIVE_FORMAT", "BIN")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_binary",
        env: &[("ARCHIVE_FORMAT", "binary")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_empty",
        env: &[("ARCHIVE_FORMAT", "")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "spec",
        env: &[],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11 qseqid",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "nosubject",
        env: &[],
        query: "arch_q.fna",
        subject: "does_not_exist.fa",
        outfmt: "11",
        rc: 1,
        ..Case::PLAIN
    },
    Case {
        name: "noquery_sub",
        env: &[],
        query: "no_such_query.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 1,
        ..Case::PLAIN
    },
    Case {
        name: "empty_query",
        env: &[],
        query: "arch_empty.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_foo",
        env: &[("ARCHIVE_FORMAT", "foo")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_spbin",
        env: &[("ARCHIVE_FORMAT", " bin")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_asn",
        env: &[("ARCHIVE_FORMAT", "asn")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
    Case {
        name: "env_text",
        env: &[("ARCHIVE_FORMAT", "text")],
        query: "arch_q.fna",
        subject: "arch_s.fna",
        outfmt: "11",
        rc: 0,
        ..Case::PLAIN
    },
];

#[test]
fn archives_equal_ncbis_at_1_4_8_and_16_threads() {
    archive::archives_equal_ncbis(&BLASTN, CASES, &["1", "4", "8", "16"]);
}

/// `ARCHIVE_FORMAT` is compared without case (`xml`, `XML`, `Xml`): the same bytes, which are
/// those of `default_sub_xml` (NCBI's run of the other spellings gave the same file).
#[test]
fn xml_is_read_in_any_case() {
    let query = input("arch_q.fna");
    let subject = input("arch_s.fna");
    let want = frozen("default_sub_xml", "out");
    for spelling in ["XML", "Xml", "xMl"] {
        for threads in ["1", "4", "8", "16"] {
            let output = run(
                &[("ARCHIVE_FORMAT", spelling)],
                &["-query", &query, "-subject", &subject, "-outfmt", "11"],
                threads,
            );
            assert_eq!(
                output.status.code(),
                Some(0),
                "{spelling} threads {threads}"
            );
            assert!(
                output.stdout == want,
                "{spelling} threads {threads}: stdout"
            );
            assert!(
                output.stderr.is_empty(),
                "{spelling} threads {threads}: stderr"
            );
        }
    }
}

#[test]
fn batch_cases_do_not_depend_on_report_streaming() {
    for case in CASES.iter().filter(|case| case.env.contains(&BATCH)) {
        for extra in [
            &[("LOSAT_X_RPTSTREAM", "0")][..],
            &[("LOSAT_X_RPTSTREAM", "1")][..],
        ] {
            for threads in ["1", "4", "8", "16"] {
                archive::check(&BLASTN, case, extra, threads);
            }
        }
    }
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    archive::out_file_receives_the_archive(&BLASTN, &[("xml", "default_sub_xml")]);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT), query and `-subject`; a `-db` name names a database that does not exist.
/// NCBI's bytes are frozen in `tests/archive_replaced/`.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let dir = scratch("outfmt11_title");
    let letters = "ACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    archive::titled_queries_and_subjects(&BLASTN, &dir, letters, letters, &["query"]);
    archive::missing_database_names(&BLASTN);
}

/// `-window_masker_db` with a directory name of UTF-8 bytes: the archive records the path as
/// typed (`WindowMaskerDatabase`), and NCBI's XML archive writes the bytes as they are (its
/// stream has no encoding). The directory is made here, in a temporary directory that is the
/// working directory of the run, so that the path is the relative one NCBI was frozen with
/// (`wm\u{e9}/mg1655_u9.obinary`, `wm_utf8_xml.out`).
#[test]
fn a_utf8_window_masker_path_is_written_as_it_is_in_xml() {
    let dir = scratch("outfmt11_wm");
    let masker_dir = dir.join("wm\u{e9}");
    std::fs::create_dir_all(&masker_dir).unwrap();
    std::fs::copy(
        crate_dir().join("tests/winmask/counts/mg1655_u9.obinary"),
        masker_dir.join("mg1655_u9.obinary"),
    )
    .unwrap();
    let query = crate_dir().join(input("arch_wm_q.fna"));
    let subject = crate_dir().join(input("arch_wm_s.fna"));
    let args = [
        "-query",
        query.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-task",
        "blastn",
        "-window_masker_db",
        "wm\u{e9}/mg1655_u9.obinary",
        "-outfmt",
        "11",
    ];
    for threads in ["1", "4", "8", "16"] {
        let output = run_in(&dir, &[XML_FORMAT], &args, threads);
        assert_eq!(output.status.code(), Some(0), "threads {threads}");
        let want = frozen("wm_utf8_xml", "out");
        assert!(
            output.stdout == want,
            "threads {threads}: stdout differs ({} bytes, NCBI wrote {}): {}",
            output.stdout.len(),
            want.len(),
            archive::first_difference(&output.stdout, &want)
        );
        assert_eq!(
            output.stderr,
            frozen("wm_utf8_xml", "err"),
            "threads {threads}"
        );
    }
    // The text and binary archives write `#` for each byte and report each (`Bad char [0xC3]`,
    // `[0xA9]`): NCBI's bytes are frozen in `tests/archive_replaced/`.
    for format in ["", "bin"] {
        let output = run_in(&dir, &[("ARCHIVE_FORMAT", format)], &args, "1");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{format:?}: {stderr}");
        assert!(
            output
                .stdout
                .windows(b"wm##/mg1655_u9.obinary".len())
                .any(|window| window == b"wm##/mg1655_u9.obinary"),
            "{format:?}: the path as `wm##/...` in the archive"
        );
        assert_eq!(
            stderr.matches("Bad char [").count(),
            2,
            "{format:?}: {stderr}"
        );
        assert!(
            stderr.contains("Bad char [0xC3] in string at"),
            "{format:?}: {stderr}"
        );
        assert!(
            stderr.contains("Bad char [0xA9] in string at"),
            "{format:?}: {stderr}"
        );
    }
}

/// A control byte in a `-window_masker_db` path that does not name a masker file: NCBI fails to
/// open it (the same failure as for a path without the byte, status 255, an error archive) in
/// every encoding, and LOSAT does not refuse the path. (NCBI's bytes for existing masker files
/// with such paths are frozen in `tests/archive_replaced/`.)
#[test]
fn a_window_masker_path_with_a_control_byte_fails_as_a_missing_masker_file_does() {
    let query = input("arch_wm_q.fna");
    let subject = input("arch_wm_s.fna");
    for format in ["", "bin", "xml"] {
        let search = |path: &str| {
            let args = [
                "-query",
                &query,
                "-subject",
                &subject,
                "-task",
                "blastn",
                "-window_masker_db",
                path,
                "-outfmt",
                "11",
            ];
            run(&[("ARCHIVE_FORMAT", format)], &args, "1")
        };
        let plain = search("wmx/mg.obinary");
        for path in ["wm\x01/mg.obinary", "wm\x1f", "wm\x0b"] {
            let output = search(path);
            let label = format!("ARCHIVE_FORMAT={format:?} {path:?}");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(
                output.status.code(),
                plain.status.code(),
                "{label}: {stderr}"
            );
            assert!(
                !stderr.contains("-window_masker_db path"),
                "{label}: refused: {stderr}"
            );
        }
    }
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    archive::missing_database_gives_an_error_archive(&BLASTN);
}

/// The archive written to a pipe equals the file (`Write` of a pipe in pieces).
#[test]
fn an_archive_read_from_standard_input_equals_the_file_run() {
    use std::io::Write;
    use std::process::Stdio;
    let query = std::fs::read(crate_dir().join(input("arch_q.fna"))).unwrap();
    let subject = input("arch_s.fna");
    let mut child = losat()
        .current_dir(crate_dir())
        .args([
            "blastn",
            "-query",
            "-",
            "-subject",
            &subject,
            "-outfmt",
            "11",
            "-num_threads",
            "1",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&query).unwrap();
    let output = child.wait_with_output().unwrap();
    assert_eq!(output.status.code(), Some(0));
    assert!(output.stdout == frozen("env_empty", "out"));
}

/// A `-query` file that does not exist, with a database: the error archive of NCBI, rc 1.
#[test]
fn a_missing_query_file_gives_an_error_archive_with_a_database() {
    for threads in ["1", "4", "8", "16"] {
        let output = run(
            &[],
            &[
                "-query",
                &input("no_such_query.fna"),
                "-db",
                "tests/db_search/arch_snucl",
                "-outfmt",
                "11",
            ],
            threads,
        );
        assert_eq!(output.status.code(), Some(1));
        assert_eq!(output.stdout, frozen("noquery_db", "out"));
        assert_eq!(output.stderr, frozen("noquery_db", "err"));
    }
}

/// A query that is an empty pipe is not NCBI's `Query is Empty!` (it cannot tell): the search
/// ends with the message of `-max_target_seqs 1` and no archive, so an error archive without an
/// error follows (`PrintErrorArchive` when messages are left, rc 0).
#[test]
fn messages_left_at_the_end_make_an_error_archive() {
    use std::io::Write;
    use std::process::Stdio;
    for threads in ["1", "4", "8", "16"] {
        let mut command = losat();
        command
            .current_dir(crate_dir())
            .args(["blastn", "-query", "-", "-subject"])
            .arg(input("arch_s.fna"))
            .args([
                "-outfmt",
                "11",
                "-max_target_seqs",
                "1",
                "-num_threads",
                threads,
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        let mut child = command.spawn().expect("run losat");
        child.stdin.take().expect("stdin").flush().unwrap();
        let output = child.wait_with_output().expect("wait for losat");
        assert_eq!(output.status.code(), Some(0), "threads {threads}");
        assert_eq!(
            output.stdout,
            frozen("empty_pipe_mts1", "out"),
            "threads {threads}"
        );
        assert_eq!(
            output.stderr,
            frozen("empty_pipe_mts1", "err"),
            "threads {threads}"
        );
    }
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. NCBI 2.17.0
/// with a missing `-query`: rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, the error
/// archive of `noquery_sub` for ` 11 `.
#[test]
fn an_outfmt_spec_gets_no_error_archive() {
    archive::outfmt_spec_gets_no_error_archive(&BLASTN);
}
