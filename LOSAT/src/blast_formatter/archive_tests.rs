//! blast_formatter's object loop: the errors of NCBI's `CATCH_ALL` by the class of the exception,
//! the cut of `PruneSeqalign`, and runs over the fixture archive `tests/blast_formatter/in/bn.asn`
//! (a `blastn -subject` archive of NCBI BLAST+ 2.17.0; the frozen rows of the formats are in
//! `LOSAT/tests/blast_formatter/`).

use std::ffi::OsString;

use super::*;
use crate::algorithm::common::database::prefetch_warning_of;
use crate::ncbi_exception::ThrowSite;

/// An exception of NCBI's of the class and code `kind` with the message `msg`.
fn exception(kind: &'static str, msg: &str) -> NcbiException {
    NcbiException::new(
        ThrowSite {
            file: "src/x.cpp",
            line: 1,
            kind,
            function: None,
        },
        msg,
    )
}

/// The exit status and text of an error as `catch_all` ends the run with it.
fn native(error: anyhow::Error) -> (i32, String) {
    let native = error.downcast_ref::<NativeError>().expect("NCBI's error");
    (
        native.exit,
        String::from_utf8(native.message.clone()).unwrap(),
    )
}

#[test]
fn exceptions_end_the_run_as_catch_all_s_branches() {
    let invalid = (
        1,
        format!(
            "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
            crate::wording::USER_MANUAL_FOOTER
        ),
    );
    assert_eq!(
        native(exception_error(&exception(
            "CSerialException::eFormatError",
            "x"
        ))),
        invalid
    );
    assert_eq!(
        native(exception_error(&exception("CUnassignedMember::eGet", "x"))),
        invalid
    );
    assert_eq!(
        native(stop_error(Stop::Unassigned {
            type_name: "Seq-inst",
            member: "length",
        })),
        invalid
    );
    assert_eq!(
        native(exception_error(&exception(
            "CRemoteBlastException::eServiceNotAvailable",
            "no"
        ))),
        (3, "LOSAT engine error: no\n".to_string())
    );
    assert_eq!(
        native(exception_error(&exception(
            "CBlastException::eInvalidOptions",
            "bad"
        ))),
        (1, "LOSAT options error: bad\n".to_string())
    );
    assert_eq!(
        native(exception_error(&exception(
            "CBlastException::eCoreBlastError",
            "Out of memory"
        ))),
        (4, "BLAST ran out of memory: Out of memory\n".to_string())
    );
    assert_eq!(
        native(exception_error(&exception(
            "CSeqDBException::eFileErr",
            "gone"
        ))),
        (2, "LOSAT database error: gone\n".to_string())
    );
    assert_eq!(
        native(exception_error(&exception(
            "CSeqalignException::eUnsupported",
            "u"
        )))
        .0,
        255
    );
    // What NCBI does not decide is refused.
    let refused = stop_error(Stop::Undefined("front() of an empty list"));
    assert!(refused.downcast_ref::<Refusal>().is_some());
    // An element stated as `NULL` in a list: NCBI's null-pointer report, with its stack's
    // addresses (`read::Stop::NullElement`).
    assert_eq!(
        stop_error(Stop::NullElement).downcast_ref::<Refusal>(),
        Some(&Refusal::Undecided("an element stated as NULL in a list"))
    );
}

/// The run of `losat blast_formatter` with `words` over the fixture archive on the standard input.
fn run_archive(words: &[&str]) -> (i32, Vec<u8>, String) {
    let archive = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bn.asn"
    ))
    .unwrap();
    run_on(&archive, words)
}

/// The run of `losat blast_formatter` with `words` over `archive` on the standard input.
fn run_on(archive: &[u8], words: &[&str]) -> (i32, Vec<u8>, String) {
    let mut line: Vec<OsString> = vec!["-archive".into(), "-".into()];
    line.extend(words.iter().map(OsString::from));
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = super::super::run_with(&line, &mut &archive[..], &mut out, &mut err);
    (status, out, String::from_utf8(err).unwrap())
}

#[test]
fn the_seq_annot_formats_write_the_archive_s_seq_aligns() {
    let (status, out, err) = run_archive(&["-outfmt", "8"]);
    assert_eq!((status, err.as_str()), (0, ""));
    let text = String::from_utf8(out).unwrap();
    assert!(text.starts_with("Seq-annot ::= {\n  desc {\n"), "{text}");
    // A `-subject` archive: no database name.
    assert!(text.contains("str \"n/a\""), "{text}");
    assert!(text.contains("local str \"Subject_1\""), "{text}");
    let (status, out, err) = run_archive(&["-outfmt", "12"]);
    assert_eq!((status, err.as_str()), (0, ""));
    assert!(out.starts_with(b"{\n"), "{}", String::from_utf8_lossy(&out));
    let (status, out, err) = run_archive(&["-outfmt", "9"]);
    assert_eq!((status, err.as_str()), (0, ""));
    // ASN.1 binary: a SEQUENCE (0x30) of indefinite length.
    assert_eq!(&out[..2], &[0x30, 0x80]);
}

#[test]
fn every_format_is_written_after_ncbi_s_checks() {
    // The structured formats (5, 15, 16) and the organism report (18) are written.
    for outfmt in ["5", "15", "16", "18"] {
        let (status, out, err) = run_archive(&["-outfmt", outfmt]);
        assert_eq!((status, err.as_str()), (0, ""), "outfmt {outfmt}");
        assert!(!out.is_empty(), "outfmt {outfmt}");
    }
    // The tabular formats are written.
    let (status, out, err) = run_archive(&["-outfmt", "6"]);
    assert_eq!((status, err.as_str()), (0, ""));
    assert!(
        out.starts_with(b"q1\ts1\t"),
        "{}",
        String::from_utf8_lossy(&out)
    );
    // SAM is written: this archive is blastn's (NCBI's check of the program passes).
    let (status, out, err) = run_archive(&["-outfmt", "17"]);
    assert_eq!((status, err.as_str()), (0, ""));
    let text = String::from_utf8(out).unwrap();
    assert!(
        text.starts_with(
            "@HD\tVN:1.2\tSO:coordinate\tGO:reference\n@SQ\tSN:Query_1\tLN:120\n@PG\tID:0\t"
        ),
        "{text}"
    );
    assert!(
        text.contains("\nSubject_1\t0\tQuery_1\t1\t255\t100H120M180H\t*\t0\t0\t*\t*\tAS:i:117\t"),
        "{text}"
    );
    // 13 without `-out`: NCBI's error before the refusal.
    let (status, _, err) = run_archive(&["-outfmt", "13"]);
    assert_eq!(
        (status, err),
        (
            1,
            format!(
                "LOSAT query/options error: Please provide a file name for outfmt 13.\n{}\n",
                crate::wording::USER_MANUAL_FOOTER
            )
        )
    );
}

/// A standard output on which every write fails, as on a full device.
struct FullDevice;

impl std::io::Write for FullDevice {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::StorageFull))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// `run_archive` with its standard output on `FullDevice`.
fn run_archive_full(words: &[&str]) -> (i32, String) {
    let archive = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bn.asn"
    ))
    .unwrap();
    let mut line: Vec<OsString> = vec!["-archive".into(), "-".into()];
    line.extend(words.iter().map(OsString::from));
    let mut err = Vec::new();
    let status = super::super::run_with(&line, &mut &archive[..], &mut FullDevice, &mut err);
    (status, String::from_utf8(err).unwrap())
}

#[test]
fn a_failed_writer_of_the_caller_ends_the_run_with_the_write_failure() {
    // A library run's standard output is the caller's writer, no stream of NCBI's (as the
    // tools' and the search programs' library writers): its failed write ends the run with
    // `CATCH_ALL`'s text, wherever the diagnostics go. NCBI's runtime on a failed standard output
    // of the command line (`std::terminate`): `blast_formatter_standard_output_failure_aborts` of
    // tests/masker_fixtures.rs.
    for outfmt in ["8", "9", "11", "12"] {
        assert_eq!(
            run_archive_full(&["-outfmt", outfmt]),
            (6, "BLAST failed to write output\n".to_string()),
            "outfmt {outfmt}"
        );
    }
    assert_eq!(
        run_archive_full(&["-outfmt", "8", "-logfile", "/dev/null"]),
        (6, String::new())
    );
}

#[test]
fn sam_s_records_on_a_failed_writer_of_the_caller_end_the_run_with_exit_status_6() {
    // SAM's records are written after the object's formatter ends (`Output::end_object`), where
    // NCBI's stream throws no more: NCBI's run of an archive of one object ends well on a full
    // `-out` (exit status 0, the row bn_17_out_full of tests/blast_formatter/streams.tsv); LOSAT's
    // ends with "BLAST failed to write output", exit status 6 (`Output::end`; Owner decision
    // RGCUT-1, 2026-12-04, Q-RGCUT=A: a run that failed always ends non-zero).
    assert_eq!(
        run_archive_full(&["-outfmt", "17"]),
        (6, "BLAST failed to write output\n".to_string())
    );
}

/// A file on which every write fails, as on a full device.
struct FullFile;

impl std::io::Write for FullFile {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::StorageFull))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn the_formatter_s_constructor_throws_on_a_stream_that_failed() {
    let files = crate::report::run_files::OpenFiles::disk();
    let posts = Posts::default();
    let mut output = Output {
        stdout: None,
        files: &files,
        stream: Some(OutStream::Report(ReportStream::formatter_output(
            Some(Box::new(FullFile)),
            Box::new(posts.clone()),
            false,
        ))),
        formatting: false,
        sam_records: None,
        posts,
    };
    let target = crate::blastinput::ncbi_environment::DiagTarget::Stderr;
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&target, &mut stderr, &super::super::TOOL);
    output.begin_object(Site::Report, &diag).unwrap();
    // The flush of what the file buffer holds fails (NCBI's write, made by the object's end at
    // the latest): the formatter's exception, "BLAST failed to write output" at its end.
    let writer = output.writer();
    writer.write_all(b"x").unwrap();
    let _ = writer.ncbi_flush();
    let (status, message) = native(output.end_object(Ok(()), &mut diag).unwrap_err());
    assert_eq!(
        (status, message.as_str()),
        (6, "BLAST failed to write output\n")
    );
    // The next object's formatter throws at its start: the same end.
    let started = output.begin_object(Site::Report, &diag);
    assert!(started.is_err());
    let (status, message) = native(output.end_object(started, &mut diag).unwrap_err());
    assert_eq!(
        (status, message.as_str()),
        (6, "BLAST failed to write output\n")
    );
    drop(diag);
    assert!(stderr.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2801-2851
#[cfg(unix)]
#[test]
fn non_utf8_outfmt_argument_preserves_raw_bytes_in_error() {
    use std::os::unix::ffi::OsStringExt;

    let archive = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bn.asn"
    ))
    .unwrap();
    for bad in [&b"8\xff"[..], &b"\xff"[..]] {
        let line = vec![
            OsString::from("-archive"),
            OsString::from("-"),
            OsString::from("-outfmt"),
            OsString::from_vec(bad.to_vec()),
        ];
        let mut out = Vec::new();
        let mut err = Vec::new();
        let status = super::super::run_with(&line, &mut &archive[..], &mut out, &mut err);
        let expected = [
            b"LOSAT query/options error: '",
            bad,
            b"' is not a valid output format\n",
            crate::wording::USER_MANUAL_FOOTER.as_bytes(),
            b"\n",
        ]
        .concat();
        assert_eq!((status, out, err), (1, Vec::new(), expected), "{bad:?}");
    }
}

/// `psi_round`, the one check of the round of the formats: a `Web_StepNumber` that is no integer
/// throws at the first result set (NCBI rows of7_psiblast_step_string and of7/of6/of20/of8
/// _ps_none_step_str, a query without hits), and not where an object has no result set.
#[test]
fn a_step_that_is_no_integer_throws_at_the_first_result_set() {
    assert_eq!(psi_round(Ok(Some(2)), 1).unwrap(), Some(2));
    assert_eq!(psi_round(Ok(None), 3).unwrap(), None);
    assert_eq!(psi_round(Err(()), 0).unwrap(), None);
    let error = psi_round(Err(()), 1).unwrap_err();
    assert_eq!(
        format!("{error}"),
        format!("{}", invalid_archive()),
        "the archive's error"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:599-608
#[test]
fn binary_and_xml_archives_format_identical_to_text_and_match_truncation_quirks() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/in/");
    let text = std::fs::read(format!("{dir}bn.asn")).unwrap();
    let binary = std::fs::read(format!("{dir}bn.asnb")).unwrap();
    let xml = std::fs::read(format!("{dir}bn.xml")).unwrap();
    let run_bytes = |bytes: &[u8], outfmt: &str| {
        let line: Vec<OsString> = ["-archive", "-", "-outfmt", outfmt]
            .into_iter()
            .map(OsString::from)
            .collect();
        let mut out = Vec::new();
        let mut err = Vec::new();
        let status = super::super::run_with(&line, &mut &bytes[..], &mut out, &mut err);
        (status, out, String::from_utf8(err).unwrap())
    };
    for outfmt in ["8", "9", "12", "6", "7", "10", "20", "6 std qseq sseq"] {
        let expected = run_bytes(&text, outfmt);
        assert_eq!(expected.0, 0, "text outfmt {outfmt}");
        assert_eq!(run_bytes(&binary, outfmt), expected, "bin outfmt {outfmt}");
        assert_eq!(run_bytes(&xml, outfmt), expected, "xml outfmt {outfmt}");
    }
    // Binary archive missing only its last byte is skipped silently with rc 0 (F3-6 (3), P3.104).
    assert_eq!(
        run_bytes(&binary[..binary.len() - 1], "8"),
        (0, Vec::new(), String::new())
    );
    // Binary archive missing its last 2 bytes is NCBI's invalid input (rc 1).
    let invalid = format!(
        "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
        crate::wording::USER_MANUAL_FOOTER
    );
    assert_eq!(
        run_bytes(&binary[..binary.len() - 2], "8"),
        (1, Vec::new(), invalid.clone())
    );
    // XML archive with trailing `<junk/>` formats object 1 then reports invalid input (P3.092).
    let (status, out, err) = run_bytes(&[&xml[..], b"<junk/>"].concat(), "8");
    assert_eq!((status, out, err), (1, run_bytes(&text, "8").1, invalid));
}

/// `ArchiveReader::next_request` (which discards `results` and `messages` without building their
/// `Value` trees) agrees with `each_object` on every text, binary, XML, multi-object, truncated,
/// and `NULL`-element archive.
#[test]
fn next_request_matches_each_object_for_archive_databases() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/in/");
    let text = std::fs::read(format!("{dir}bn.asn")).unwrap();
    let binary = std::fs::read(format!("{dir}bn.asnb")).unwrap();
    let xml = std::fs::read(format!("{dir}bn.xml")).unwrap();
    let two_text = [&text[..], b"\n", &text[..]].concat();
    let null_results = b"Blast4-archive ::= { request { ident \"LOSAT 0.2.0\", body queue-search { program \"blastn\", service \"plain\", queries pssm { }, subject database \"db1\" } }, results { alignments { NULL } } }\n".to_vec();
    let null_messages = b"Blast4-archive ::= { request { ident \"LOSAT 0.2.0\", body queue-search { program \"blastn\", service \"plain\", queries pssm { }, subject database \"db1\" } }, results { }, messages { NULL } }\n".to_vec();
    let null_queries = b"Blast4-archive ::= { request { ident \"LOSAT 0.2.0\", body queue-search { program \"blastn\", service \"plain\", queries seq-loc-list { NULL }, subject database \"db1\" } }, results { } }\n".to_vec();
    let null_subject = b"Blast4-archive ::= { request { ident \"LOSAT 0.2.0\", body queue-search { program \"blastn\", service \"plain\", queries pssm { }, subject sequences { NULL } } }, results { } }\n".to_vec();
    let error_archive = b"Blast4-archive ::= { request { body get-request-info { request-id \"Error\" } }, results { } }\n".to_vec();
    let missing_ident = b"Blast4-archive ::= { request { body queue-search { program \"blastn\", service \"plain\", queries pssm { }, subject database \"db1\" } }, results { } }\n".to_vec();
    let truncated_second = [&text[..], b"\nBlast4-archive ::= { request { ident \"x\""].concat();

    let summarize_full = |bytes: &[u8]| {
        let mut cursor = bytes;
        let mut out = Vec::new();
        let _ = each_object(&mut cursor, &mut |read, _| {
            let Some(search) = read.map_err(read_error)?.search.map_err(stop_error)? else {
                out.push(None);
                return Ok(());
            };
            let db_is_protein = search.request.db_is_protein();
            let db = match search.request.subject {
                crate::report::archive::read::request::Subject::Database(name) => Some(name),
                _ => None,
            };
            out.push(Some((
                search.request.program,
                search.request.service,
                db,
                db_is_protein,
            )));
            Ok(())
        });
        out
    };
    let summarize_req = |bytes: &[u8]| {
        let mut cursor = bytes;
        let mut out = Vec::new();
        let Ok(mut reader) = open_archive_reader(&mut cursor) else {
            return out;
        };
        while let Some(read) = reader.next_request() {
            match read {
                Ok(Ok(Some(req))) => {
                    let db_is_protein = req.db_is_protein();
                    let db = match req.subject {
                        crate::report::archive::read::request::Subject::Database(name) => {
                            Some(name)
                        }
                        _ => None,
                    };
                    out.push(Some((req.program, req.service, db, db_is_protein)));
                }
                Ok(Ok(None)) => out.push(None),
                _ => break,
            }
        }
        out
    };

    for (name, bytes) in [
        ("text", &text),
        ("binary", &binary),
        ("xml", &xml),
        ("two_text", &two_text),
        ("null_results", &null_results),
        ("null_messages", &null_messages),
        ("null_queries", &null_queries),
        ("null_subject", &null_subject),
        ("error_archive", &error_archive),
        ("missing_ident", &missing_ident),
        ("truncated_second", &truncated_second),
    ] {
        assert_eq!(
            summarize_req(bytes),
            summarize_full(bytes),
            "mismatch on {name}"
        );
    }
    assert!(summarize_req(&null_results).is_empty());
    assert!(summarize_req(&null_messages).is_empty());
}

/// The fixture archive's text, whose one Seq-align (a Dense-seg of `Query_1` and `Subject_1`,
/// query letters 0-119 over subject letters 100-219) is between `ALIGNS` and `AFTER_ALIGNS`.
const BN: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/blast_formatter/in/bn.asn"
));
const ALIGNS: &str = "    alignments {\n";
const AFTER_ALIGNS: &str = "\n    },\n    masks";

/// The fixture's Seq-align, its Dense-seg moved to query letter `q` and subject letter `s` with
/// `len` letters (`(0, 100, 120)`: as it is).
fn dense_at(q: u32, s: u32, len: u32) -> String {
    let start = BN.find(ALIGNS).unwrap() + ALIGNS.len();
    let end = BN.find(AFTER_ALIGNS).unwrap();
    BN[start..end]
        .replace(
            "starts {\n            0,\n            100\n",
            &format!("starts {{\n            {q},\n            {s}\n"),
        )
        .replace(
            "lens {\n            120\n",
            &format!("lens {{\n            {len}\n"),
        )
}

/// Discontinuous segments of the Seq-aligns `aligns` with the fixture Seq-align's scores, less
/// `hsp_percent_coverage` where `coverage` is false.
fn disc_of(aligns: &[String], coverage: bool) -> String {
    let dense = dense_at(0, 100, 120);
    let mut score = &dense[dense.find("score {").unwrap()..dense.find(",\n        segs").unwrap()];
    let named = ",\n          {\n            id str \"hsp_percent_coverage\",";
    if !coverage {
        score = &score[..score.find(named).unwrap()];
    }
    let score = if coverage {
        score.to_string()
    } else {
        format!("{score}\n        }}")
    };
    format!(
        "{{ type partial, dim 2, {score}, segs disc {{ {} }} }}",
        aligns.join(",\n")
    )
}

/// The fixture archive with the Seq-aligns `aligns` in place of its one.
fn bn_with(aligns: &[String]) -> Vec<u8> {
    let start = BN.find(ALIGNS).unwrap() + ALIGNS.len();
    let end = BN.find(AFTER_ALIGNS).unwrap();
    format!("{}{}{}", &BN[..start], aligns.join(",\n"), &BN[end..]).into_bytes()
}

/// NCBI's error of a Seq-align's `GetDenseg()` on discontinuous segments
/// (`CInvalidChoiceSelection`, which blast_formatter's loop gives as an invalid archive).
fn invalid_archive_text() -> String {
    format!(
        "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
        crate::wording::USER_MANUAL_FOOTER
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-933
// A row of discontinuous segments reads them as NCBI's `SetFields` does: the fields before the
// counts' block print (the query's coverage from the segments' range of the query), and where
// the block opens `GetDenseg()` throws, after the header and the rows before.
#[test]
fn a_tabular_row_of_discontinuous_segments_throws_where_the_counts_open() {
    let dense = dense_at(0, 100, 120);
    let disc = disc_of(std::slice::from_ref(&dense), true);
    let plain = bn_with(std::slice::from_ref(&dense));
    let one = bn_with(std::slice::from_ref(&disc));
    // The standard fields open the counts' block: no row.
    for outfmt in ["6", "10", "6 std qseq sseq"] {
        assert_eq!(
            run_on(&one, &["-outfmt", outfmt]),
            (1, Vec::new(), invalid_archive_text()),
            "outfmt {outfmt}"
        );
    }
    // 7: the query's header, its count of Seq-aligns, then the error.
    let (status, full, _) = run_on(&plain, &["-outfmt", "7"]);
    assert_eq!(status, 0);
    let found = b"# 1 hits found\n";
    let head = &full[..full.windows(found.len()).position(|w| w == found).unwrap() + found.len()];
    assert_eq!(
        run_on(&one, &["-outfmt", "7"]),
        (1, head.to_vec(), invalid_archive_text())
    );
    // The rows before it print.
    let (_, row, _) = run_on(&plain, &["-outfmt", "6"]);
    let two = bn_with(&[dense.clone(), disc.clone()]);
    assert_eq!(
        run_on(&two, &["-outfmt", "6"]),
        (1, row, invalid_archive_text())
    );
    // Fields without the counts' block print the row as of a Dense-seg.
    let fields = "6 qseqid sseqid evalue bitscore score qcovhsp";
    assert_eq!(
        run_on(&one, &["-outfmt", fields]),
        run_on(&plain, &["-outfmt", fields])
    );
    // Without `hsp_percent_coverage`, `qcovhsp` is the span of the segments' query ranges
    // combined: letters 0-29 and 60-89 of 120, 75 %.
    let parts = [dense_at(0, 100, 30), dense_at(60, 160, 30)];
    let split = bn_with(&[disc_of(&parts, false)]);
    let (status, out, err) = run_on(&split, &["-outfmt", "6 qcovhsp"]);
    assert_eq!(
        (status, String::from_utf8(out).unwrap(), err),
        (0, "75\n".to_string(), String::new())
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1082-1145, 1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1490
// Discontinuous segments that the description table reads end the report after the query's
// `Query=` lines (`GetAlignmentLength`'s `GetDenseg()`), also under a sort when the table reads
// every run; those that only the alignments' display reads are refused.
#[test]
fn a_pairwise_report_ends_where_its_table_reads_discontinuous_segments() {
    let dense = dense_at(0, 100, 120);
    let disc = disc_of(std::slice::from_ref(&dense), true);
    let plain = bn_with(std::slice::from_ref(&dense));
    for aligns in [vec![disc.clone()], vec![dense.clone(), disc.clone()]] {
        let archive = bn_with(&aligns);
        for outfmt in ["0", "3"] {
            let (status, full, _) = run_on(&plain, &["-outfmt", outfmt]);
            assert_eq!(status, 0);
            let (status, out, err) = run_on(&archive, &["-outfmt", outfmt]);
            assert_eq!(
                (status, err),
                (1, invalid_archive_text()),
                "outfmt {outfmt}"
            );
            assert!(
                out.ends_with(b"Length=120\n"),
                "{}",
                String::from_utf8_lossy(&out)
            );
            assert!(full.starts_with(&out) && full.len() > out.len());
        }
    }
    let one = bn_with(std::slice::from_ref(&disc));
    // A sort reads every Seq-align first and the table then reads every run: the same end.
    let unsorted = run_on(&one, &["-outfmt", "0"]);
    for words in [["-sorthits", "1"], ["-sorthsps", "1"], ["-sorthits", "3"]] {
        assert_eq!(
            run_on(&one, &[&words[..], &["-outfmt", "0"]].concat()),
            unsorted,
            "{words:?}"
        );
    }
    // Only the alignments' display reads it (with a sort: the order would decide).
    for words in [
        &["-num_descriptions", "0"][..],
        &["-num_descriptions", "0", "-sorthits", "1"][..],
    ] {
        let (status, out, err) = run_on(&one, &[words, &["-outfmt", "0"]].concat());
        assert_eq!((status, out.as_slice()), (1, &b""[..]), "{words:?}");
        assert!(err.contains("a discontinuous Seq-align"), "{err}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:168-181, 558-566
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1541
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// Discontinuous segments that NCBI's description table does not read are refused, as only its
// alignment display reads them: the table does not run under blastn's matrix-only scoring
// (reward and penalty 0) nor where the query's first Seq-align is of `type global`, and it takes
// a run's values from the scores of the run's first Seq-align where they give a `seq_hspnum`
// other than 0. A `seq_hspnum` of a real value throws (NCBI's invalid archive), and a later run
// that the table reads still ends the report (fixture rows of tests/blast_formatter: NCBI writes
// the reports of the refused archives, rc 0).
#[test]
fn discontinuous_segments_that_the_description_table_does_not_read_are_refused() {
    let dense = dense_at(0, 100, 120);
    let disc = disc_of(std::slice::from_ref(&dense), true);
    let text = |aligns: &[String]| String::from_utf8(bn_with(aligns)).unwrap();
    let matrix_only = |mut archive: String| {
        let at = archive.find("name \"EffectiveSearchSpace\",").unwrap();
        let end = at + archive[at..].find("        }").unwrap() + "        }".len();
        archive.insert_str(
            end,
            ",\n        {\n          name \"MatchReward\",\n          value integer 0\n        },\n\
             \x20       {\n          name \"MismatchPenalty\",\n          value integer 0\n        }",
        );
        archive.into_bytes()
    };
    let hsp_num = |value: &str| {
        disc.replacen(
            "score {",
            &format!("score {{ {{ id str \"seq_hspnum\", value {value} }},"),
            1,
        )
    };
    let refused = |archive: &[u8], words: &[&str]| {
        let (status, out, err) = run_on(archive, words);
        assert_eq!((status, out.as_slice()), (1, &b""[..]), "{words:?}: {err}");
        err
    };
    let display = "a discontinuous Seq-align that NCBI BLAST+'s description table does not read";
    // The Dense-seg's reports are written.
    for archive in [
        matrix_only(text(std::slice::from_ref(&dense))),
        text(&[dense.replacen("type partial", "type global", 1)]).into_bytes(),
    ] {
        assert_eq!(run_on(&archive, &["-outfmt", "0"]).0, 0);
    }
    for archive in [
        matrix_only(text(std::slice::from_ref(&disc))),
        text(&[disc.replacen("type partial", "type global", 1)]).into_bytes(),
        text(&[hsp_num("int 1")]).into_bytes(),
        text(&[hsp_num("int 1"), dense.clone()]).into_bytes(),
    ] {
        for words in [&["-outfmt", "0"][..], &["-outfmt", "1"][..]] {
            assert!(refused(&archive, words).contains(display));
        }
    }
    for archive in [
        matrix_only(text(std::slice::from_ref(&disc))),
        text(&[disc.replacen("type partial", "type global", 1)]).into_bytes(),
    ] {
        assert!(refused(&archive, &["-sorthits", "1"]).contains(display));
    }
    // A sort may put a Seq-align whose scores give the table its values first.
    let sorted = refused(text(&[hsp_num("int 1")]).as_bytes(), &["-sorthits", "1"]);
    assert!(
        sorted.contains("from which the table takes its values"),
        "{sorted}"
    );
    // `seq_hspnum` 0 reads the segments; a real value throws.
    let ends = run_on(
        text(std::slice::from_ref(&disc)).as_bytes(),
        &["-outfmt", "0"],
    );
    assert_eq!(
        (ends.0, ends.2.as_str()),
        (1, invalid_archive_text().as_str())
    );
    for value in ["int 0", "real { 1, 10, 0 }"] {
        assert_eq!(
            run_on(text(&[hsp_num(value)]).as_bytes(), &["-outfmt", "0"]),
            ends,
            "{value}"
        );
    }
    // The table reads the second subject's segments after the first's scores: NCBI's error, after
    // the database was opened (`PrintFormattedOutput` opens it before any query is formatted; an
    // archive whose database cannot be opened is refused first). The fixture names its database
    // relative to tests/blast_formatter, where the fixture rows run (`fixture_archive`).
    let second = fixture_archive("disc_hspnum_s2");
    let (status, out, err) = run_on(second.as_bytes(), &["-outfmt", "0"]);
    assert_eq!((status, err), (1, invalid_archive_text()));
    assert!(
        out.ends_with(b"Length=120\n"),
        "{}",
        String::from_utf8_lossy(&out)
    );
}

/// The archive `tests/blast_formatter/in/<name>.asn`, whose database is named relative to
/// tests/blast_formatter, where the fixture rows run: the lib tests run in the crate's directory,
/// so the name is made absolute (an ASN.1 string doubles a quote).
fn fixture_archive(name: &str) -> String {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter");
    let archive = std::fs::read_to_string(format!("{dir}/in/{name}.asn")).unwrap();
    let named = "subject database \"in/db/s3\",";
    assert_eq!(archive.matches(named).count(), 1, "{name}");
    let database = format!("{dir}/in/db/s3").replace('"', "\"\"");
    archive.replacen(named, &format!("subject database \"{database}\","), 1)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1097-1124
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4310
// The description table reads its runs of subjects in the sort's order, each run's values before
// the next: a Disc-seg's end is NCBI's where every order ends there, and refused where the order
// decides (fixture rows of tests/blast_formatter). in/disc_hspnum_apart.asn holds a subject's
// Seq-align with a seq_hspnum score of 1, another subject's, then the first subject's Disc-seg:
// with no sort of the hits (none, -sorthsps) the Disc-seg is a run of its own, which the table
// reads (NCBI's invalid archive); -sorthits puts a subject's hits next to each other, where the
// seq_hspnum may come first (NCBI then writes the report): refused. A gi: score that NCBI cannot
// convert, in a run before the Disc-seg's (in/disc_gi_before.asn) or in its run
// (in/disc_gi_in_run.asn), throws in every order: refused by name.
#[test]
fn the_description_table_reads_the_runs_before_a_discontinuous_seq_align_in_the_sort_s_order() {
    let mut sorts = vec![Vec::new()];
    for option in ["-sorthits", "-sorthsps"] {
        for value in ["1", "2", "3", "4"] {
            sorts.push(vec![option, value]);
        }
    }
    let order = "the sort's order decides which of them NCBI BLAST+ reads first";
    let gi = "a gi: score whose name NCBI BLAST+ cannot convert to a GI";
    for name in ["disc_hspnum_apart", "disc_gi_before", "disc_gi_in_run"] {
        let archive = fixture_archive(name);
        for words in &sorts {
            let (status, out, err) = run_on(archive.as_bytes(), words);
            let hits_sorted = words.first() == Some(&"-sorthits");
            if name == "disc_hspnum_apart" && !hits_sorted {
                assert_eq!(
                    (status, err),
                    (1, invalid_archive_text()),
                    "{name} {words:?}"
                );
                continue;
            }
            assert_eq!(
                (status, out.as_slice()),
                (1, &b""[..]),
                "{name} {words:?}: {err}"
            );
            let text = if name == "disc_hspnum_apart" {
                order
            } else {
                gi
            };
            assert!(err.contains(text), "{name} {words:?}: {err}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4215-4240
// The description table reads a run's values when it has read the Seq-ids of the next run's first
// Seq-align, so before a Seq-align whose Seq-ids do not read, in a query with a Disc-seg or without
// (fixture rows of tests/blast_formatter; each archive ends in a Seq-align with one Seq-id): a
// `gi:` score that NCBI cannot convert in the first run is refused by name
// (in/disc_gi_then_bad.asn, in/gi_then_bad.asn), a real `score` throws NCBI's invalid archive
// after the prefetch's warning on the last Seq-align (in/disc_real_then_bad.asn). A sort reads
// every Seq-align's Seq-ids first, so NCBI's error is the missing Seq-id's.
#[test]
fn the_description_table_reads_a_run_before_a_seq_align_whose_seq_ids_do_not_read() {
    let gi = "a gi: score whose name NCBI BLAST+ cannot convert to a GI";
    for name in ["disc_gi_then_bad", "gi_then_bad"] {
        let archive = fixture_archive(name);
        let (status, out, err) = run_on(archive.as_bytes(), &[]);
        assert_eq!((status, out.as_slice()), (1, &b""[..]), "{name}: {err}");
        assert!(err.contains(gi), "{name}: {err}");
        let (status, _, err) = run_on(archive.as_bytes(), &["-sorthits", "1"]);
        assert_eq!(status, 255, "{name} sorted: {err}");
        assert!(
            err.contains("can not get seq-id for the row requested"),
            "{name} sorted: {err}"
        );
    }
    let archive = fixture_archive("disc_real_then_bad");
    let (status, _, err) = run_on(archive.as_bytes(), &[]);
    let warning = String::from_utf8(prefetch_warning_of(None)).unwrap();
    assert_eq!((status, err), (1, warning + &invalid_archive_text()));
}

/// The fixture archive `tests/blast_formatter/in/bx_subj.asn` (a `blastx -subject` archive of NCBI
/// BLAST+ 2.17.0: Query_1's two Std-seg Seq-aligns of Subject_1, of Subject_2, then of
/// Subject_3) with its Seq-aligns `edit`ed.
fn bx_subj_with(edit: impl FnOnce(&mut Vec<String>)) -> Vec<u8> {
    let archive = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bx_subj.asn"
    ))
    .unwrap();
    let (start, end) = (
        archive.find(ALIGNS).unwrap() + ALIGNS.len(),
        archive.find("\n    },\n    masks").unwrap(),
    );
    let next = ",\n      {\n        type partial";
    let mut aligns: Vec<String> = archive[start..end]
        .split(next)
        .enumerate()
        .map(|(n, align)| match n {
            0 => align.to_string(),
            _ => format!("{}{align}", &next[2..]),
        })
        .collect();
    assert_eq!(aligns.len(), 6);
    edit(&mut aligns);
    format!(
        "{}{}{}",
        &archive[..start],
        aligns.join(",\n"),
        &archive[end..]
    )
    .into_bytes()
}

/// `align` with a second Std-seg whose query location names `Query_9` (`GetSeqRange` of the
/// query row: CSeqalignException "Row seqids not consistent", as in/r_h_len_full2.asn's).
fn std_range_broken(align: &str) -> String {
    let from = align.find("        segs std {\n").unwrap() + "        segs std {\n".len();
    let to = align.rfind("\n        }\n      }").unwrap();
    let seg = &align[from..to];
    let other = seg.replace("id local str \"Query_1\"", "id local str \"Query_9\"");
    assert_ne!(seg, other);
    format!("{}{seg},\n{other}{}", &align[..from], &align[to..])
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:522-526
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1948
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1996-2009
// Std-seg Seq-aligns: the description table processes a run when it has read the Seq-ids of the
// next run's first Seq-align, or after the query's last, in its own order of reads (the first
// Seq-align's `seq_hspnum` and scores, then every range, then each conversion), so a `bit_score`
// of the other kind in the first run ends the report before the range of a later run that does
// not read, whether that run is the query's last or not. A run whose first Seq-align carries a
// `seq_hspnum` other than 0 gives the table its `seq_` scores and is read only by the alignment
// display, which converts each Std-seg as it reaches it: a broken one ends the report there with
// NCBI's exception (rc 255), with `-outfmt` 0 after the alignments before it, with 1 and 3 after
// the table (their merge converts every shown Seq-align first). NCBI BLAST+ 2.17.0's runs of
// these archives (line WQA item D43, review r4's M1, L4 and N1, ad-WQA-42, 2026-12-06).
#[test]
fn the_description_table_reads_std_seg_runs_in_its_own_order() {
    let int_score = |aligns: &mut Vec<String>| {
        let real = "value real { 831889457671841, 10, -13 }";
        assert_eq!(aligns[0].matches(real).count(), 1);
        aligns[0] = aligns[0].replace(real, "value int 83");
    };
    let broken = |aligns: &mut Vec<String>| aligns[4] = std_range_broken(&aligns[4]);
    // Subject_3's run (with the broken range) before Subject_2's: a run follows it.
    let apart = |aligns: &mut Vec<String>| aligns[2..].rotate_left(2);
    let plain = run_on(&bx_subj_with(|_| {}), &[]);
    assert_eq!(plain.0, 0, "{}", plain.2);
    // The range alone: its error after the query's `Query=` lines.
    let (status, head, range_err) = run_on(&bx_subj_with(broken), &[]);
    assert_eq!(status, 255, "{range_err}");
    assert!(plain.1.starts_with(&head) && plain.1.len() > head.len());
    let last_line = head[..head.len() - 1]
        .rsplit(|&b| b == b'\n')
        .next()
        .unwrap();
    assert!(
        last_line.starts_with(b"Length="),
        "{}",
        String::from_utf8_lossy(&head)
    );
    // The first run's `bit_score` of the other kind: NCBI's invalid archive first.
    let (status, out, err) = run_on(&bx_subj_with(int_score), &[]);
    assert_eq!(
        (status, out, err),
        (1, head.clone(), invalid_archive_text())
    );
    let warnings = |err: &str| {
        err.strip_suffix(&invalid_archive_text())
            .map(str::to_string)
    };
    for order in [false, true] {
        let archive = bx_subj_with(|aligns| {
            int_score(aligns);
            broken(aligns);
            if order {
                apart(aligns);
            }
        });
        let (status, out, err) = run_on(&archive, &[]);
        assert_eq!((status, &out), (1, &head), "apart {order}: {err}");
        let before = warnings(&err).unwrap_or_else(|| panic!("apart {order}: {err}"));
        assert!(range_err.starts_with(&before), "apart {order}: {err}");
        // A `seq_hspnum` of 1 on the broken run: the table takes the run's `seq_` scores, and the
        // report ends at the display of its broken Std-seg.
        let shown = |aligns: &mut Vec<String>| {
            aligns[4] = with_seq_hspnum(&aligns[4]);
            if order {
                apart(aligns);
            }
        };
        let (status, whole, err) = run_on(&bx_subj_with(shown), &[]);
        assert_eq!(status, 0, "hspnum {order}: {err}");
        let archive = bx_subj_with(|aligns| {
            aligns[4] = with_seq_hspnum(&aligns[4]);
            broken(aligns);
            if order {
                apart(aligns);
            }
        });
        let display = before_line(&whole, b"> p3\n");
        let table = before_line(&whole, b"> ");
        for (words, len) in [
            (&[][..], display),
            (&["-outfmt", "1"][..], table),
            (&["-outfmt", "3"][..], table),
        ] {
            let (status, out, err) = run_on(&archive, words);
            assert_eq!(
                (status, out.as_slice()),
                (255, &whole[..len]),
                "hspnum {order} {words:?}: {err}"
            );
            assert!(err.contains(&query_9()), "hspnum {order} {words:?}: {err}");
        }
    }
}

/// The text of NCBI's exception at the conversion of `std_range_broken`'s Std-seg, which LOSAT
/// writes in its own words (`query_9`).
const QUERY_9: &str =
    "CreateDensegFromStdseg(): Seq-ids: lcl|Query_1 and lcl|Query_9 are not identical!";

/// `QUERY_9` in LOSAT's words (`wording::losat_text`).
fn query_9() -> String {
    let text = crate::wording::losat_text(QUERY_9).into_owned();
    assert_ne!(text, QUERY_9);
    text
}

/// `align` whose first score is a `seq_hspnum` of 1 (BLAST writes none: archives of other tools).
fn with_seq_hspnum(align: &str) -> String {
    let first = "        score {\n          {\n";
    let score = "            id str \"seq_hspnum\",\n            value int 1\n          },\n";
    let edited = align.replacen(first, &format!("{first}{score}          {{\n"), 1);
    assert_ne!(edited, align);
    edited
}

/// The length of `report` before its first line that starts with `start`.
fn before_line(report: &[u8], start: &[u8]) -> usize {
    report
        .windows(start.len() + 1)
        .position(|w| w[0] == b'\n' && &w[1..] == start)
        .unwrap_or_else(|| panic!("{}", String::from_utf8_lossy(report)))
        + 1
}

/// `report` with its one line that starts with `start` replaced by `line`.
fn with_line(report: &[u8], start: &str, line: &str) -> Vec<u8> {
    let text = std::str::from_utf8(report).unwrap();
    assert_eq!(
        text.lines().filter(|l| l.starts_with(start)).count(),
        1,
        "{text}"
    );
    text.split('\n')
        .map(|l| if l.starts_with(start) { line } else { l })
        .collect::<Vec<_>>()
        .join("\n")
        .into_bytes()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// A run whose first Seq-align carries a `seq_hspnum` other than 0: the description table's row
// takes that Seq-align's `seq_` scores, `-1` where one is absent (bits `-1.0`, E-value `0.0`;
// with `-sorthits`, total `-1.0`, query cover `-1%`, identity `0%`), the row of the Seq-align
// first after the sort; `-sorthsps 1` writes the report as without it, and a broken Std-seg ends
// the sorted report at its display as the unsorted one. NCBI BLAST+ 2.17.0's runs of these
// archives (line WQA item D43, review r5's N1, ad-WQA-42, 2026-12-06); past `-num_alignments`,
// where nothing reads the broken Std-seg, by NCBI's source (ad-WQA-44).
#[test]
fn a_seq_hspnum_gives_the_description_table_the_seq_scores() {
    let archive = bx_subj_with(|aligns| aligns[4] = with_seq_hspnum(&aligns[4]));
    let (status, unsorted, err) = run_on(&archive, &[]);
    let plain = run_on(&bx_subj_with(|_| {}), &[]);
    let row = format!("{:<70}-1.0    0.0  ", "p3");
    assert_eq!(
        (status, unsorted.as_slice(), err.as_str()),
        (0, with_line(&plain.1, "p3 ", &row).as_slice(), "")
    );
    let sorted = ["-sorthits", "1"];
    let (status, out, err) = run_on(&archive, &sorted);
    let plain = run_on(&bx_subj_with(|_| {}), &sorted);
    let row = format!("{:<70}-1.0     -1.0   -1%    0.0    0%        ", "p3");
    assert_eq!(
        (status, out.as_slice(), err.as_str()),
        (0, with_line(&plain.1, "p3 ", &row).as_slice(), "")
    );
    assert_eq!(
        run_on(&archive, &["-sorthsps", "1"]),
        (0, unsorted.clone(), String::new())
    );
    let broken = bx_subj_with(|aligns| aligns[4] = std_range_broken(&with_seq_hspnum(&aligns[4])));
    let (status, head, err) = run_on(&broken, &sorted);
    assert_eq!(
        (status, head.as_slice()),
        (255, &out[..before_line(&out, b"> p3\n")]),
        "{err}"
    );
    assert!(err.contains(&query_9()), "{err}");
    let (status, head, err) = run_on(&broken, &["-sorthsps", "1"]);
    let display = before_line(&unsorted, b"> p3\n");
    assert_eq!(
        (status, head.as_slice()),
        (255, &unsorted[..display]),
        "{err}"
    );
    assert!(err.contains(&query_9()), "{err}");
    // Past `-num_alignments` no part of the report reads it (NCBI's source): the report is the
    // one without the broken segment.
    let words = ["-sorthits", "1", "-num_alignments", "2"];
    let shown = run_on(&archive, &words);
    assert_eq!((shown.0, shown.2.as_str()), (0, ""));
    assert_eq!(run_on(&broken, &words), shown);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4361-4410
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// The description table reads the scores of each run's first Seq-align (`table_hsp_num`) before
// its other values: in a query without discontinuous segments, whose table is checked with the
// alignments' reads (`ReadAlign::table_checked_scores`), a `seq_` score of the other kind still
// ends the report after the query's `Query=` lines with NCBI's invalid archive; where the table
// reads no run (`-num_descriptions 0`), the report is written as without it. NCBI by source;
// probe when ws is back (line WQA item D43, review r4's M2, ad-WQA-41, 2026-12-05).
#[test]
fn a_run_whose_table_scores_do_not_read_ends_the_report_without_a_disc_seg() {
    let dense = dense_at(0, 100, 120);
    let plain = bn_with(std::slice::from_ref(&dense));
    for score in [
        "seq_evalue\", value int 1",
        "seq_hspnum\", value real { 1, 10, 0 }",
    ] {
        let first = format!("score {{ {{ id str \"{score} }},");
        let archive = bn_with(&[dense.replacen("score {", &first, 1)]);
        let (status, out, err) = run_on(&archive, &["-outfmt", "0"]);
        assert_eq!((status, err), (1, invalid_archive_text()), "{score}");
        assert!(
            out.ends_with(b"Length=120\n"),
            "{score}: {}",
            String::from_utf8_lossy(&out)
        );
        let words = ["-outfmt", "0", "-num_descriptions", "0"];
        assert_eq!(run_on(&archive, &words), run_on(&plain, &words), "{score}");
    }
}
