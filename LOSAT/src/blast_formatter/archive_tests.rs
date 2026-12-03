//! blast_formatter's object loop: the errors of NCBI's `CATCH_ALL` by the class of the exception,
//! the cut of `PruneSeqalign`, and runs over the fixture archive `tests/blast_formatter/in/bn.asn`
//! (a `blastn -subject` archive of NCBI BLAST+ 2.17.0; the frozen rows of the formats are in
//! `LOSAT/tests/blast_formatter/`).

use std::ffi::OsString;

use super::*;
use crate::algorithm::common::database::prefetch_warning_of;
use crate::ncbi_exception::ThrowSite;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::read::read_document;
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::Value;
use crate::report::serial::seqalign::write_document;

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
fn sam_s_records_on_a_failed_writer_of_the_caller_are_not_reported() {
    // SAM's records are written after the object's formatter ends (`Output::end_object`), where
    // NCBI's stream throws no more: an archive of one object ends well, as NCBI's on a full
    // `-out` (the rows `*_17_*` of tests/blast_formatter/streams.tsv).
    assert_eq!(run_archive_full(&["-outfmt", "17"]), (0, String::new()));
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

/// A Seq-align nested `depth` deep: a `disc` of one Seq-align at each level, a Dense-seg inside
/// (whose ASN.1 text and JSON grow with depth^2).
fn deep_seq_align(depth: usize) -> Value {
    let mut text = String::from("Seq-align ::= ");
    text.push_str(&"{ type partial, segs disc { ".repeat(depth));
    text.push_str(
        "{ type partial, dim 2, segs denseg { dim 2, numseg 1, \
         ids { local id 1, local id 2 }, starts { 0, 0 }, lens { 10 } } }",
    );
    text.push_str(&" } }".repeat(depth));
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.expect("a Seq-align")
}

/// A writer that keeps what it is given and the largest single write.
#[derive(Default)]
struct Chunks {
    bytes: Vec<u8>,
    largest: usize,
}

impl Write for Chunks {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.largest = self.largest.max(data.len());
        self.bytes.extend_from_slice(data);
        Ok(data.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The most lines that one step of the Seq-align's writer writes here: a step is one call of the
/// encoder (at most one line), or the start of a member or an element (at most one line) and what
/// its value starts with: at most a Seq-id whole (`SeqId::write`, `Value::SeqId`), whose JSON of a
/// `local` id has 4 lines. A step's lines are so bounded by the Seq-id type, whatever the depth.
const STEP_LINES: usize = 5;

/// One Seq-align of a Seq-annot is handed on as it is written (`Spill` before a step of its writer
/// once the encoder holds `FLUSH_BYTES`, `ArchiveDocument::write_aligns`), not held whole: a
/// Seq-align nested 1,000 deep (some 12 MB of ASN.1 text, 24 MB of JSON) reaches the output in
/// pieces of at most `FLUSH_BYTES` and 2 + `STEP_LINES` of its longest lines (the two that the
/// ASN.1 text encoder keeps and one step's), the encoder holding as little, with the bytes of the
/// document written whole. Before, the Seq-align went in one piece of all its bytes.
#[test]
fn a_deep_seq_align_is_handed_on_while_it_is_written() {
    let value = deep_seq_align(1_000);
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let desc = AnnotDesc {
        task: "blastn",
        program: 1,
        database: DatabaseDesc::None,
    };
    for format in [
        SerialFormat::AsnText,
        SerialFormat::AsnBinary,
        SerialFormat::Json,
    ] {
        let mut whole = Vec::new();
        let document = ArchiveDocument {
            desc,
            aligns: &aligns,
            spill: None,
        };
        write_document(format, &document, &mut whole).expect("written");
        let mut chunks = Chunks::default();
        let mut buf = Vec::new();
        let spill = RefCell::new(Spill::new(&mut chunks));
        let document = ArchiveDocument {
            desc,
            aligns: &aligns,
            spill: Some(&spill),
        };
        write_document(format, &document, &mut buf).expect("written");
        let error = spill.into_inner().into_error();
        assert!(error.is_none(), "{format:?}");
        let longest = whole
            .split(|&byte| byte == b'\n')
            .map(<[u8]>::len)
            .max()
            .unwrap_or(0);
        let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest + 1) + 64;
        if format != SerialFormat::AsnBinary {
            assert!(
                whole.len() > 100 * bound,
                "{format:?}: {} bytes",
                whole.len()
            );
        }
        assert!(chunks.largest <= bound, "{format:?}: {}", chunks.largest);
        assert!(buf.len() <= bound, "{format:?}: {}", buf.len());
        chunks.bytes.extend_from_slice(&buf);
        assert!(
            chunks.bytes == whole,
            "{format:?}: the bytes handed on differ"
        );
    }
}

/// A failing output stops `ValueWriter::write` through `Spill::after_step` on the first write
/// error so a deep Seq-align does not accumulate in memory after the failure.
#[test]
fn spill_stops_writing_a_deep_seq_align_after_first_output_error() {
    struct FailFirst {
        calls: usize,
    }
    impl Write for FailFirst {
        fn write(&mut self, _data: &[u8]) -> std::io::Result<usize> {
            self.calls += 1;
            Err(std::io::Error::new(
                std::io::ErrorKind::StorageFull,
                "simulated full device",
            ))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let value = deep_seq_align(1_000);
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let desc = AnnotDesc {
        task: "blastn",
        program: 1,
        database: DatabaseDesc::None,
    };
    let mut failing = FailFirst { calls: 0 };
    let mut buf = Vec::new();
    let spill = RefCell::new(Spill::new(&mut failing));
    let document = ArchiveDocument {
        desc,
        aligns: &aligns,
        spill: Some(&spill),
    };
    write_document(SerialFormat::AsnText, &document, &mut buf).expect("encoded");
    let err = spill
        .into_inner()
        .into_error()
        .expect("captured write error");
    assert_eq!(err.kind(), std::io::ErrorKind::StorageFull);
    assert_eq!(failing.calls, 1);
    assert!(
        buf.len() < 256 * 1024,
        "encoder kept {} bytes after output failure",
        buf.len()
    );
}

/// A NaN score inside a deeply nested Seq-align in JSON (`-outfmt 12`) throws with the exact
/// offset, line number, and stack trace of the unspilled encoding while keeping `json_throw`
/// memory O(depth) via `JsonEncoder::scanning` + `Spill`.
#[test]
fn deep_json_nan_throw_streams_with_exact_position_and_trace() {
    let depth = 500;
    let mut text = String::from("Seq-align ::= ");
    text.push_str(&"{ type partial, segs disc { ".repeat(depth));
    text.push_str(
        "{ type partial, dim 2, score { { id str \"e_value\", value real NOT-A-NUMBER } }, \
         segs denseg { dim 2, numseg 1, ids { local id 1, local id 2 }, starts { 0, 0 }, lens { 10 } } }",
    );
    text.push_str(&" } }".repeat(depth));
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Seq-align");
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let desc = AnnotDesc {
        task: "blastn",
        program: 1,
        database: DatabaseDesc::None,
    };
    // Unspilled ground truth
    let unspilled_doc = ArchiveDocument {
        desc,
        aligns: &aligns,
        spill: None,
    };
    let mut whole_buf = Vec::new();
    let expected = crate::report::serial::seqalign::write_document_thrown(
        SerialFormat::Json,
        &unspilled_doc,
        &mut whole_buf,
    )
    .expect("json throw")
    .expect("thrown");
    // Streamed json_throw through Spill
    let mut sink_chunks = Chunks::default();
    let spill = RefCell::new(Spill::new(&mut sink_chunks));
    let spilled_doc = ArchiveDocument {
        desc,
        aligns: &aligns,
        spill: Some(&spill),
    };
    let streamed = json_throw(&spilled_doc).expect("streamed throw");
    assert_eq!(streamed, expected);
    assert!(
        sink_chunks.largest < whole_buf.len() / 10,
        "largest chunk {} vs whole {}",
        sink_chunks.largest,
        whole_buf.len()
    );
    assert!(
        sink_chunks.bytes.len() > whole_buf.len() / 2,
        "spilled {} of {} bytes",
        sink_chunks.bytes.len(),
        whole_buf.len()
    );
}

/// `-outfmt 11` streams both deeply nested Seq-aligns and deeply nested query Bioseq descriptors
/// through `Spill` (`archive_out`) in bounded pieces rather than holding the whole object in memory.
#[test]
fn outfmt_11_streams_deep_query_and_alignment_nests_in_bounded_pieces() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/in/");
    let seed = std::fs::read_to_string(format!("{dir}bn.asn")).unwrap();
    // 1. Deeply nested User-object inside the query Bioseq's descr (request side).
    let depth = 400;
    let user_open = "{ label str \"x\", data object { type str \"t\", data { ".repeat(depth);
    let user_close = " } } }".repeat(depth);
    let user_desc = format!(
        "user {{ type str \"t\", data {{ {user_open}{{ label str \"k\", data int 1 }}{user_close} }} }}"
    );
    let needle = "title \"q1 query one\"";
    assert_eq!(seed.matches(needle).count(), 1);
    let deep_req = seed.replacen(needle, &format!("{needle},\n{user_desc}"), 1);
    let run_chunks = |input: &[u8], outfmt: &str| {
        let line: Vec<OsString> = vec![
            "-archive".into(),
            "-".into(),
            "-outfmt".into(),
            outfmt.into(),
        ];
        let mut chunks = Chunks::default();
        let mut err = Vec::new();
        let status = super::super::run_with(&line, &mut &input[..], &mut chunks, &mut err);
        (status, chunks, String::from_utf8(err).unwrap())
    };
    let (status, chunks_req, err) = run_chunks(deep_req.as_bytes(), "11");
    assert_eq!(status, 0, "{err}");
    assert!(err.is_empty(), "{err}");
    assert!(
        chunks_req.bytes.len() > 2_000_000,
        "expected large request output, got {}",
        chunks_req.bytes.len()
    );
    assert!(
        chunks_req.largest < chunks_req.bytes.len() / 10,
        "request side did not stream: largest {} of {}",
        chunks_req.largest,
        chunks_req.bytes.len()
    );
    // 2. Deeply nested Seq-align inside results (results side) in -outfmt 11 and -outfmt 8.
    let align_needle = "alignments {\n";
    let align_end = "\n    },\n    masks";
    let s_idx = seed.find(align_needle).unwrap() + align_needle.len();
    let e_idx = seed.find(align_end).unwrap();
    let inner = &seed[s_idx..e_idx];
    let wrapped = format!(
        "{}{inner}{}",
        "{ type partial, segs disc { ".repeat(depth),
        " } }".repeat(depth)
    );
    let deep_align = format!("{}{wrapped}{}", &seed[..s_idx], &seed[e_idx..]);
    for outfmt in ["11", "8", "12"] {
        let (st, ch, er) = run_chunks(deep_align.as_bytes(), outfmt);
        assert_eq!(st, 0, "outfmt {outfmt}: {er}");
        assert!(er.is_empty(), "outfmt {outfmt}: {er}");
        assert!(
            ch.bytes.len() > 1_500_000,
            "outfmt {outfmt}: got {}",
            ch.bytes.len()
        );
        assert!(
            ch.largest < ch.bytes.len() / 10,
            "outfmt {outfmt} did not stream: largest {} of {}",
            ch.largest,
            ch.bytes.len()
        );
    }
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
        assert!(err.contains("GetSeq_id"), "{name} sorted: {err}");
    }
    let archive = fixture_archive("disc_real_then_bad");
    let (status, _, err) = run_on(archive.as_bytes(), &[]);
    let warning = String::from_utf8(prefetch_warning_of(None)).unwrap();
    assert_eq!((status, err), (1, warning + &invalid_archive_text()));
}
