//! `blastx -outfmt 11` (the BLAST archive) against the bytes that NCBI BLAST+ 2.17.0 `blastx
//! -num_threads 1` writes, for the cases that need an environment variable or a failing run (the
//! searches without them are the `sa.arch.bx.*` rows of `outfmt0_manifest.tsv` and the
//! `db.sa.arch.bx.*` rows of `db_search_manifest/blastx.tsv`): `BATCH_SIZE` (one archive per query
//! batch, `EffectiveSearchSpace` per batch, an unsearched batch repeating the last value, a batch
//! above the default size not split, a batch whose last query crosses the limit), a reader error
//! in the second batch (the archive of the first batch, then an error archive, rc 1),
//! `ARCHIVE_FORMAT` (`bin...` in any case: ASN.1 binary; `xml`: NCBI's XML archive; any other value
//! that is not empty: nothing is written, rc 0), `-outfmt "11 qseqid"` (the specification is ignored), the errors NCBI turns
//! into an error archive (a `-subject` or `-query` file that does not exist, with `-subject` and
//! with `-db`; an option error inside `Run`: `-ungapped` with composition-based statistics; a
//! subject file with no letters), a query file with no letters (rc 3), an empty query file
//! (`Query is Empty!`, nothing written, rc 0), and `BATCH_SIZE` with the other formats (0, 5, 6, 7
//! and 8: the same batches as NCBI's, which `BATCH_SIZE` did not reach before outfmt 11).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/bx_<case>.out` and `.err`, written by NCBI's `blastx
//! -num_threads 1 <args> -outfmt N` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_bx_tests.sh of the line OF8 records). Every case runs at 1 and 4
//! threads, and the multi-batch cases also with the batches searched in waves instead of the flow
//! (`LOSAT_X_BXFLOW=0`). A database that does not exist (rc 2) carries the search path in its
//! message, which depends on where the test runs: only the structure is compared.

#[cfg(unix)]
use std::process::Command;
use std::process::Output;

pub(crate) use crate::support::formats::archive::first_difference;
use crate::support::formats::archive::{self, input, Case, Program};
#[cfg(unix)]
use crate::support::losat;
pub(crate) use crate::support::temp::expected_losat_bytes;
use crate::support::{crate_dir, scratch};

const BLASTX: Program = Program {
    name: "blastx",
    frozen: "bx_",
    query: "arch_bx_q.fna",
    subject: "arch_bx_s.faa",
    missing_query: "no_such_query.fna",
    database_kind: "protein",
    plain_query: "arch_bx_s.faa",
};

/// One run of `losat blastx` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    archive::run(&BLASTX, env, args, threads)
}

const BATCH: (&str, &str) = ("BATCH_SIZE", "200");
const BIN_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "bin");
const XML_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "xml");

/// The database of the cases that search one (`-db tests/db_search/arch_sprot`).
const DB: &str = "arch_sprot";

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
        subject: "arch_bx_s.faa",
        extra,
        outfmt: "11",
        rc,
        db: None,
    }
}

fn cases() -> Vec<Case> {
    let mut cases = vec![
        case("default_sub_xml", &[XML_FORMAT], "arch_bx_q.fna", &[], 0),
        case("batches_sub", &[BATCH], "arch_bx_batches.fna", &[], 0),
        case(
            "batches_sub_bin",
            &[BIN_FORMAT, BATCH],
            "arch_bx_batches.fna",
            &[],
            0,
        ),
        case(
            "batch1_sub",
            &[("BATCH_SIZE", "1")],
            "arch_bx_batches.fna",
            &[],
            0,
        ),
        case(
            "batchbig_sub",
            &[("BATCH_SIZE", "30000")],
            "arch_bx_batches.fna",
            &[],
            0,
        ),
        case(
            "batchmix_sub",
            &[("BATCH_SIZE", "400")],
            "arch_bx_mix.fna",
            &[],
            0,
        ),
        case(
            "batchmix_minus_sub",
            &[("BATCH_SIZE", "400")],
            "arch_bx_mix.fna",
            &["-strand", "minus"],
            0,
        ),
        case(
            "warn_sub",
            &[("BATCH_SIZE", "60")],
            "arch_bx_warn.fna",
            &["-max_target_seqs", "2"],
            0,
        ),
        case(
            "bad_sub",
            &[("BATCH_SIZE", "60")],
            "arch_bx_bad.fna",
            &[],
            1,
        ),
        case(
            "bad_sub_bin",
            &[BIN_FORMAT, ("BATCH_SIZE", "60")],
            "arch_bx_bad.fna",
            &[],
            1,
        ),
        case(
            "bad_first_sub",
            &[("BATCH_SIZE", "15000")],
            "arch_bx_bad.fna",
            &[],
            1,
        ),
        case(
            "invbatch_sub",
            &[("BATCH_SIZE", "40")],
            "arch_bx_inv.fna",
            &[],
            0,
        ),
        case(
            "invafter_sub",
            &[("BATCH_SIZE", "40")],
            "arch_bx_invafter.fna",
            &[],
            0,
        ),
        case(
            "invfirst_sub",
            &[("BATCH_SIZE", "1")],
            "arch_bx_invfirst.fna",
            &[],
            0,
        ),
        case(
            "invonly_sub",
            &[("BATCH_SIZE", "1")],
            "arch_bx_invonly.fna",
            &[],
            0,
        ),
        case(
            "lcbatch_sub",
            &[("BATCH_SIZE", "300")],
            "arch_bx_lc.fna",
            &["-lcase_masking"],
            0,
        ),
        case(
            "segbatch_sub",
            &[("BATCH_SIZE", "100")],
            "arch_bx_seg.fna",
            &[],
            0,
        ),
        case(
            "zero_sub",
            &[("BATCH_SIZE", "0")],
            "arch_bx_batches.fna",
            &[],
            3,
        ),
        case(
            "env_bin_upper",
            &[("ARCHIVE_FORMAT", "BIN")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_binary",
            &[("ARCHIVE_FORMAT", "binary")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_empty",
            &[("ARCHIVE_FORMAT", "")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_foo",
            &[("ARCHIVE_FORMAT", "foo")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_spbin",
            &[("ARCHIVE_FORMAT", " bin")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_asn",
            &[("ARCHIVE_FORMAT", "asn")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        case(
            "env_text",
            &[("ARCHIVE_FORMAT", "text")],
            "arch_bx_q.fna",
            &[],
            0,
        ),
        Case {
            outfmt: "11 qseqid",
            ..case("spec", &[], "arch_bx_q.fna", &[], 0)
        },
        Case {
            subject: "does_not_exist.fa",
            ..case("nosubject", &[], "arch_bx_q.fna", &[], 1)
        },
        case("noquery_sub", &[], "no_such_query.fna", &[], 1),
        case("empty_query", &[], "arch_bx_empty.fna", &[], 0),
        case("emptyonly", &[], "arch_bx_emptyonly.fna", &[], 3),
        Case {
            subject: "arch_bx_emptyonly.fna",
            ..case("emptysubjfile", &[], "arch_bx_q.fna", &[], 0)
        },
        case(
            "errcbs",
            &[],
            "arch_bx_q.fna",
            &["-ungapped", "-num_descriptions", "5"],
            1,
        ),
        Case {
            db: Some(DB),
            ..case("noquery_db", &[], "no_such_query.fna", &[], 1)
        },
        Case {
            db: Some(DB),
            ..case("errcbs_db", &[], "arch_bx_q.fna", &["-ungapped"], 1)
        },
    ];
    // `BATCH_SIZE` with the other formats: NCBI's batches in 0, 5, 6, 7 and 8 too.
    for format in ["0", "5", "6", "7", "8"] {
        for (stem, size, query) in [
            ("batches", "200", "arch_bx_batches.fna"),
            ("batchmix", "400", "arch_bx_mix.fna"),
            ("invbatch", "40", "arch_bx_inv.fna"),
            ("invafter", "40", "arch_bx_invafter.fna"),
        ] {
            let env: &'static [(&str, &str)] = Box::leak(Box::new([("BATCH_SIZE", size)]));
            cases.push(Case {
                outfmt: format,
                ..case(
                    Box::leak(format!("{stem}_sub_fmt{format}").into_boxed_str()),
                    env,
                    query,
                    &[],
                    0,
                )
            });
        }
    }
    cases.push(Case {
        outfmt: "6",
        ..case(
            "bad_sub_fmt6",
            &[("BATCH_SIZE", "60")],
            "arch_bx_bad.fna",
            &[],
            1,
        )
    });
    cases.push(Case {
        outfmt: "6",
        ..case(
            "zero_sub_fmt6",
            &[("BATCH_SIZE", "0")],
            "arch_bx_batches.fna",
            &[],
            3,
        )
    });
    cases.push(Case {
        outfmt: "6",
        db: Some(DB),
        ..case("batches_db_fmt6", &[BATCH], "arch_bx_batches.fna", &[], 0)
    });
    // A reader batch that spans several search units: `arch_bx_units.fna` is 89 queries and
    // 36,608 letters; with `BATCH_SIZE=30000` the first reader batch holds three units (the
    // second is a single query of 10,100 `N`, which has no valid context) and the second batch
    // one. The search keeps units of 10,002 letters, the reports are NCBI's batches'.
    for format in ["11", "6", "5"] {
        let name: &'static str = if format == "11" {
            "units_sub"
        } else {
            Box::leak(format!("units_sub_fmt{format}").into_boxed_str())
        };
        cases.push(Case {
            outfmt: format,
            ..case(
                name,
                &[("BATCH_SIZE", "30000")],
                "arch_bx_units.fna",
                &[],
                0,
            )
        });
    }
    // The values NCBI takes of the whole query batch, with a reader batch of several units (the
    // reader batch is 100,000 letters, the search units 10,002). `m1_split`: two queries of
    // 19,500 letters; NCBI does not split a batch of two queries, however long they are.
    // `m1_avg`: a 20,100-letter run of `N` and 24 fragments of 1,000 letters, `-ungapped`:
    // the link cutoffs use the batch's average query length. Each differs from NCBI when the
    // values are taken of the unit.
    cases.push(Case {
        outfmt: "6",
        db: Some("bslice"),
        ..case(
            "m1_split",
            &[("BATCH_SIZE", "100000")],
            "arch_bx_m1_split.fna",
            &[],
            0,
        )
    });
    cases.push(Case {
        outfmt: "6",
        db: Some("bslice"),
        ..case(
            "m1_avg",
            &[("BATCH_SIZE", "100000")],
            "arch_bx_m1_avg.fna",
            &["-ungapped", "-comp_based_stats", "F"],
            0,
        )
    });
    cases
}

/// The cases with more than one batch to a searched end.
const MULTI_BATCH: &[&str] = &[
    "batches_sub",
    "batches_sub_bin",
    "batch1_sub",
    "batchmix_sub",
    "batchmix_minus_sub",
    "warn_sub",
    "invbatch_sub",
    "invafter_sub",
    "invfirst_sub",
    "lcbatch_sub",
    "segbatch_sub",
    "batches_sub_fmt6",
    "batches_sub_fmt5",
    "units_sub",
    "units_sub_fmt6",
    "m1_split",
    "m1_avg",
];

/// The message of a mismatch: the count of differing bytes, the first offset, and both sides around it.
#[test]
fn a_difference_is_described_by_its_first_offset_and_the_bytes_around_it() {
    let message = first_difference(b"ab\ncdef", b"ab\ncXeY");
    assert!(
        message.starts_with("2 bytes differ, first at offset 4"),
        "{message}"
    );
    assert!(
        message.contains("ab\\ncdef") && message.contains("ab\\ncXeY"),
        "{message}"
    );
    assert!(first_difference(b"abc", b"abcd").starts_with("1 bytes differ, first at offset 3"));
}

#[test]
fn archives_equal_ncbis_at_one_and_four_threads() {
    archive::archives_equal_ncbis(&BLASTX, &cases(), &["1", "4"]);
}

/// The flow of batches (`LOSAT_X_BXFLOW`, in the strict set) writes the archives the waves write:
/// the multi-batch cases are compared with `LOSAT_X_BXFLOW=0`. At one thread there is no pool and
/// the switch is never read, so that run would be the one of the test above.
#[test]
fn the_flow_does_not_change_the_archives() {
    for case in cases()
        .iter()
        .filter(|case| MULTI_BATCH.contains(&case.name))
    {
        archive::check(&BLASTX, case, &[("LOSAT_X_BXFLOW", "0")], "4");
    }
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    archive::out_file_receives_the_archive(&BLASTX, &[]);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT), query and `-subject`; a `-db` name names a database that does not exist.
/// NCBI's bytes are frozen in `tests/archive_replaced/`.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let dir = scratch("outfmt11_bx_title");
    let letters = "ATGAAAGTGCTGGCGGCGGGCATTGTGGCGCTGCTG";
    archive::titled_queries_and_subjects(&BLASTX, &dir, letters, letters, &["query"]);
    archive::missing_database_names(&BLASTX);
}

/// A title that NCBI's stream replaces bytes of, in a batch that NCBI completes before a reader
/// error: the archive of that batch is written before the error, with `caf##` and the two
/// `Bad char` reports. The bad record is in the second batch (`BATCH_SIZE=60`), or after the first
/// 10,002 letters (the default).
#[test]
fn a_non_ascii_title_before_a_reader_error_is_written_before_the_error() {
    let dir = scratch("outfmt11_bx_batchtitle");
    let subject = crate_dir().join(input("arch_bx_s.faa"));
    let subject = subject.to_str().unwrap();
    let short = dir.join("utf_bad.fna");
    std::fs::write(
        &short,
        b">bq1 caf\xc3\xa9 title\nATGTGGATGGAACACTCGGTGTTGAAAGCAGTATTTGCGGTACGCAGA\n\
          >bq2 ok\nAGTGTATTGAAGGCAGACCAACTCCAGCTAAGAAAAGTCATGGATGAT\n>bq3 bad\nAC1GT%\n",
    )
    .unwrap();
    let long = dir.join("utf_bad_default.fna");
    let mut bytes = b">bq1 caf\xc3\xa9 title\n".to_vec();
    for _ in 0..842 {
        bytes.extend_from_slice(b"ATGAAAGTGCTG");
    }
    bytes.extend_from_slice(
        b"\n>bq2 ok\nAGTGTATTGAAGGCAGACCAACTCCAGCTAAGAAAAGTCATGGATGAT\n>bq3 bad\nAC1GT%\n",
    );
    std::fs::write(&long, bytes).unwrap();
    for (file, batch_size) in [(&short, Some("60")), (&long, None)] {
        let env: Vec<(&str, &str)> = batch_size
            .map(|size| ("BATCH_SIZE", size))
            .into_iter()
            .collect();
        let output = run(
            &env,
            &[
                "-query",
                file.to_str().unwrap(),
                "-subject",
                subject,
                "-outfmt",
                "11",
            ],
            "1",
        );
        let label = format!("{file:?} {batch_size:?}");
        assert_eq!(output.status.code(), Some(1), "{label}");
        archive::assert_replaced("utf8", &output, &label);
        let stderr = String::from_utf8_lossy(&output.stderr);
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert!(
            stderr.contains(&*losat::wording::losat_text("CFastaReader: ")),
            "{label}: {stderr}"
        );
        // Without outfmt 11 the run reaches the reader error alone.
        let output = run(
            &env,
            &[
                "-query",
                file.to_str().unwrap(),
                "-subject",
                subject,
                "-outfmt",
                "8",
            ],
            "1",
        );
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert!(
            String::from_utf8_lossy(&output.stderr)
                .contains(&*losat::wording::losat_text("CFastaReader: ")),
            "{label}"
        );
    }
}

/// A named FIFO as `-query` with outfmt 11 is read once, at once, and gives the bytes of the regular
/// file with the same content (no second open waits for a writer that never comes).
#[cfg(unix)]
#[test]
fn a_fifo_query_gives_the_regular_files_bytes() {
    use std::time::{Duration, Instant};
    let dir = scratch("outfmt11_bx_fifo");
    let fifo = dir.join("query_fifo");
    let _ = std::fs::remove_file(&fifo);
    let made = Command::new("mkfifo").arg(&fifo).status().expect("mkfifo");
    assert!(made.success());
    let writer = {
        let fifo = fifo.clone();
        let bytes = std::fs::read(crate_dir().join(input("arch_bx_q.fna"))).unwrap();
        std::thread::spawn(move || {
            use std::io::Write;
            // Opens when the run opens the FIFO, writes, and closes: later opens find no writer.
            let mut file = std::fs::OpenOptions::new().write(true).open(&fifo).unwrap();
            let _ = file.write_all(&bytes);
        })
    };
    let subject = crate_dir().join(input("arch_bx_s.faa"));
    let mut command = losat();
    command
        .current_dir(crate_dir())
        .args(["blastx", "-query", fifo.to_str().unwrap(), "-subject"])
        .arg(&subject)
        .args(["-outfmt", "11", "-num_threads", "1"])
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped());
    let mut child = command.spawn().expect("spawn losat");
    let started = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break Some(status);
        }
        if started.elapsed() > Duration::from_secs(30) {
            let _ = child.kill();
            let _ = child.wait();
            break None;
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    // The writer finished when the run opened the FIFO; it is not joined when the run never did.
    if writer.is_finished() {
        let _ = writer.join();
    }
    let output = child.wait_with_output().unwrap();
    let status = status.expect("the run must read the FIFO once, not wait on it");
    let file = run(
        &[],
        &[
            "-query",
            &input("arch_bx_q.fna"),
            "-subject",
            subject.to_str().unwrap(),
            "-outfmt",
            "11",
        ],
        "1",
    );
    assert_eq!(status.code(), file.status.code());
    assert!(output.stdout == file.stdout, "standard output");
    assert_eq!(output.stderr, file.stderr, "standard error");
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    archive::missing_database_gives_an_error_archive(&BLASTX);
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. NCBI 2.17.0
/// with a missing `-query`: rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, the error
/// archive of `noquery_sub` for ` 11 `.
#[test]
fn an_outfmt_spec_gets_no_error_archive() {
    archive::outfmt_spec_gets_no_error_archive(&BLASTX);
}
