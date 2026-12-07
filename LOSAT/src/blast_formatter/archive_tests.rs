//! blast_formatter's object loop: the errors of NCBI's `CATCH_ALL` by the class of the exception,
//! the cut of `PruneSeqalign`, and runs over the fixture archive `tests/blast_formatter/in/bn.asn`
//! (a `blastn -subject` archive of NCBI BLAST+ 2.17.0; the frozen rows of the formats are in
//! `LOSAT/tests/blast_formatter/`).

use std::ffi::OsString;

use super::*;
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
    let refused = stop_error(Stop::Undefined("the first element of an empty list"));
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

/// A Seq-align nested `depth` deep: a `disc` of one Seq-align at each level, a Dense-seg inside
/// (a nest whose ASN.1 text grows with depth^2, as that of a deep archive), the
/// outermost Seq-align with the members `outer` before its `segs`, the innermost with `inner`.
fn deep_seq_align(depth: usize, outer: &str, inner: &str) -> Value {
    let mut text = String::from("Seq-align ::= { type partial, ");
    text.push_str(outer);
    text.push_str("segs disc { ");
    text.push_str(&"{ type partial, segs disc { ".repeat(depth - 1));
    text.push_str("{ type partial, dim 2, ");
    text.push_str(inner);
    text.push_str(
        "segs denseg { dim 2, numseg 1, \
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

/// `write_spilled`'s encoding of `document` by `enc`, its final bytes handed on to `out` before
/// a step of the Seq-align's writer once it holds `FLUSH_BYTES` (`Spill`): the encoder's error and
/// that of `out`.
fn spilled<E: Encoder>(
    mut enc: E,
    document: &ArchiveDocument<'_>,
    out: &mut dyn Write,
) -> (Option<SerialError>, Option<std::io::Error>) {
    let mut spill = Spill::new(out);
    write_seq_annot(&mut enc, document, &mut |enc: &mut E| spill.after_step(enc));
    (enc.error(), spill.into_error())
}

/// The longest line of `bytes`.
fn longest_line(bytes: &[u8]) -> usize {
    bytes
        .split(|&byte| byte == b'\n')
        .map(<[u8]>::len)
        .max()
        .unwrap_or(0)
}

/// The Seq-annot's `desc` of the deep Seq-aligns.
const DEEP_DESC: AnnotDesc<'static> = AnnotDesc {
    task: "blastn",
    program: 1,
    database: DatabaseDesc::None,
};

/// One Seq-align of a Seq-annot is handed on as it is written (`Spill` before a step of its writer
/// once the encoder holds `FLUSH_BYTES`, `ArchiveDocument::write_aligns`), not held whole: a
/// Seq-align nested 1,000 deep (some 12 MB of ASN.1 text, 24 MB of JSON) reaches the output in
/// pieces of at most `FLUSH_BYTES` and 2 + `STEP_LINES` of its longest lines (the two that the
/// ASN.1 text encoder keeps and one step's), the encoder holding as little, with the bytes of the
/// document written whole. Before, the writer handed bytes on only before an element of a list, so
/// the end of the nest (its closing lines after the innermost element, O(depth^2) bytes) went in one
/// piece.
#[test]
fn a_deep_seq_align_is_handed_on_while_it_is_written() {
    let value = deep_seq_align(1_000, "", "");
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let document = ArchiveDocument {
        desc: DEEP_DESC,
        aligns: &aligns,
    };
    for format in [
        SerialFormat::AsnText,
        SerialFormat::AsnBinary,
        SerialFormat::Json,
    ] {
        let mut whole = Vec::new();
        write_document(format, &document, &mut whole).expect("written");
        let mut chunks = Chunks::default();
        let mut buf = Vec::new();
        let (error, out_error) = match format {
            SerialFormat::AsnText => spilled(AsnTextEncoder::new(&mut buf), &document, &mut chunks),
            SerialFormat::AsnBinary => {
                spilled(AsnBinaryEncoder::new(&mut buf), &document, &mut chunks)
            }
            SerialFormat::Json => spilled(JsonEncoder::new(&mut buf), &document, &mut chunks),
        };
        assert_eq!(error, None, "{format:?}");
        assert!(out_error.is_none(), "{format:?}");
        let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest_line(&whole) + 1) + 64;
        if format != SerialFormat::AsnBinary {
            assert!(
                whole.len() > 100 * bound,
                "{format:?}: {} bytes",
                whole.len()
            );
        }
        assert!(chunks.largest <= bound, "{format:?}: {}", chunks.largest);
        assert!(buf.len() <= bound, "{format:?}");
        chunks.bytes.extend_from_slice(&buf);
        assert!(
            chunks.bytes == whole,
            "{format:?}: the bytes handed on differ"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// Where a hand-on of a Seq-align nested 1,000 deep fails (a full disk), the rest of it is
/// encoded with as little memory as where it is handed on (`Spill`, `Encoder::drop_final`): the
/// encoder holds at most `FLUSH_BYTES` and 2 + `STEP_LINES` of its longest lines. Before, it held
/// every byte after the failed hand-on.
#[test]
fn a_failed_hand_on_drops_the_rest_of_a_deep_seq_align() {
    use crate::report::ostream::FailedDevice;
    let value = deep_seq_align(1_000, "", "");
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let document = ArchiveDocument {
        desc: DEEP_DESC,
        aligns: &aligns,
    };
    for format in [SerialFormat::AsnText, SerialFormat::Json] {
        let mut whole = Vec::new();
        write_document(format, &document, &mut whole).expect("written");
        let mut device = FailedDevice::default();
        let mut buf = Vec::new();
        let (error, out_error) = match format {
            SerialFormat::AsnText => spilled(AsnTextEncoder::new(&mut buf), &document, &mut device),
            _ => spilled(JsonEncoder::new(&mut buf), &document, &mut device),
        };
        assert_eq!(error, None, "{format:?}");
        assert!(out_error.is_some(), "{format:?}");
        let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest_line(&whole) + 1) + 64;
        assert!(
            whole.len() > 100 * bound,
            "{format:?}: {} bytes",
            whole.len()
        );
        assert!(
            buf.len() <= bound,
            "{format:?}: held {} > {bound}",
            buf.len()
        );
    }
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// The second encoding of a Seq-align nested 1,000 deep that decides NCBI's end where a device
/// write failed (`document_pass`) gives NCBI's pieces of it and its bytes as one encoding that
/// holds them all gives them, also where its innermost Seq-align holds a NaN (NCBI's JSON stream
/// throws there), holding at most `FLUSH_BYTES` and 2 + `STEP_LINES` of its longest lines before
/// it hands them on. Before, that pass was the encoding that holds them all, its bytes given in
/// one write.
#[test]
fn a_deep_seq_align_s_pass_gives_the_held_pieces_in_small_steps() {
    use crate::report::serial::out_buffer::HeldPass;
    use crate::report::serial::seqalign::{document_pass, held_document_pieces};
    let plain = deep_seq_align(1_000, "", "");
    let nan = deep_seq_align(1_000, "", "score { { value real NOT-A-NUMBER } }, ");
    for (format, value) in [
        (SerialFormat::AsnText, &plain),
        (SerialFormat::AsnBinary, &plain),
        (SerialFormat::Json, &plain),
        (SerialFormat::Json, &nan),
    ] {
        let aligns = [V::new(named::SEQ_ALIGN, value)];
        let document = ArchiveDocument {
            desc: DEEP_DESC,
            aligns: &aligns,
        };
        let (pieces, bytes) = held_document_pieces(format, &document);
        let mut pass = HeldPass::default();
        document_pass(format, &document, &mut pass).expect("passed");
        assert!(pass.pieces == pieces, "{format:?}: the pieces differ");
        assert!(pass.bytes == bytes, "{format:?}: the bytes differ");
        if format != SerialFormat::AsnBinary {
            let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest_line(&bytes) + 1) + 64;
            assert!(
                bytes.len() > 10 * bound,
                "{format:?}: {} bytes",
                bytes.len()
            );
            assert!(pass.most <= bound, "{format:?}: {}", pass.most);
        }
    }
}

/// Where the innermost Seq-align of a nest 1,000 deep holds a NaN, NCBI's JSON stream throws
/// there; LOSAT finds that throw (`json_throw`) from an encoding handed on as it is written, in
/// pieces of at most `FLUSH_BYTES` and 2 + `STEP_LINES` of its longest lines, the encoder holding
/// as little: the same throw (its position, line and frames) as that of the plain encoding, which
/// holds every byte before the value (megabytes here). Before, that encoding held them all.
#[test]
fn a_nan_deep_in_a_seq_align_is_thrown_at_from_bytes_handed_on() {
    use crate::report::serial::seqalign::{json_throw_through, write_document_thrown};
    let value = deep_seq_align(1_000, "", "score { { value real NOT-A-NUMBER } }, ");
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let document = ArchiveDocument {
        desc: DEEP_DESC,
        aligns: &aligns,
    };
    let mut plain = Vec::new();
    let want = write_document_thrown(SerialFormat::Json, &document, &mut plain)
        .expect("a throw, not another error")
        .expect("a throw at the NaN");
    assert_eq!(plain.len(), want.at);
    let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest_line(&plain) + 1) + 64;
    assert!(plain.len() > 20 * bound, "{} bytes", plain.len());
    let mut chunks = Chunks::default();
    let thrown = json_throw_through(&document, &mut chunks).expect("a throw at the NaN");
    assert_eq!(thrown, want);
    assert!(chunks.largest <= bound, "{}", chunks.largest);
    // The bytes before the value were handed on but for those of the last pieces (the writer stops
    // where it would next hand bytes on after the throw: those before that are handed on too).
    assert!(
        chunks.bytes.len() + bound >= want.at,
        "{} of {} bytes handed on",
        chunks.bytes.len(),
        want.at
    );
    let before = chunks.bytes.len().min(want.at);
    assert!(
        chunks.bytes[..before] == plain[..before],
        "the bytes handed on differ"
    );
}

/// Where the outermost Seq-align of a nest 1,000 deep holds a NaN before its `segs`, NCBI's JSON
/// stream throws there and writes nothing after the value; LOSAT's writer stops where it would
/// next hand bytes on (`ValueWriter::write` at the encoder's error): the encoder of the document
/// (`Traced`, as `write_spilled`'s) holds at most `FLUSH_BYTES` and 2 + `STEP_LINES` of the nest's
/// longest lines, and `json_throw`'s encoding hands on as few bytes after the value, not the nest
/// after it (megabytes). Before, both went on to the end of the document.
#[test]
fn a_nan_before_a_deep_nest_stops_the_writer() {
    use crate::report::serial::seqalign::{json_throw_through, write_document_thrown};
    let value = deep_seq_align(1_000, "score { { value real NOT-A-NUMBER } }, ", "");
    let aligns = [V::new(named::SEQ_ALIGN, &value)];
    let document = ArchiveDocument {
        desc: DEEP_DESC,
        aligns: &aligns,
    };
    let mut plain = Vec::new();
    let want = write_document_thrown(SerialFormat::Json, &document, &mut plain)
        .expect("a throw, not another error")
        .expect("a throw at the NaN");
    assert_eq!(plain.len(), want.at);
    let nest = deep_seq_align(1_000, "", "");
    let nest_aligns = [V::new(named::SEQ_ALIGN, &nest)];
    let mut whole = Vec::new();
    let nest_document = ArchiveDocument {
        desc: DEEP_DESC,
        aligns: &nest_aligns,
    };
    write_document(SerialFormat::Json, &nest_document, &mut whole).expect("written");
    let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest_line(&whole) + 1) + 64;
    assert!(whole.len() > 100 * bound, "{} bytes", whole.len());
    let mut buf = Vec::new();
    let mut chunks = Chunks::default();
    let (error, out_error) = spilled(
        Traced::new(JsonEncoder::new(&mut buf), 0),
        &document,
        &mut chunks,
    );
    assert!(
        matches!(error, Some(SerialError::JsonDouble(_))),
        "{error:?}"
    );
    assert!(out_error.is_none());
    assert!(buf.len() <= bound, "{} bytes held", buf.len());
    chunks.bytes.extend_from_slice(&buf);
    assert!(
        chunks.bytes.len() >= want.at && chunks.bytes[..want.at] == plain[..],
        "the bytes before the value differ"
    );
    let mut passed = Chunks::default();
    let thrown = json_throw_through(&document, &mut passed).expect("a throw at the NaN");
    assert_eq!(thrown, want);
    assert!(
        passed.bytes.len() <= want.at + bound,
        "{} bytes handed on after the value",
        passed.bytes.len() - want.at
    );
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

/// A Seq-align for `PruneSeqalign`: its subject id, `None` for a `disc` one.
#[derive(Clone, Copy)]
struct PrunedId<'a>(Option<&'a ParsedSeqId>);

impl<'a> Pruned<'a> for PrunedId<'a> {
    fn disc(self) -> bool {
        self.0.is_none()
    }

    fn subject_id(self) -> Result<&'a ParsedSeqId, Stop> {
        Ok(self.0.expect("not disc"))
    }
}

// Fix round 7 of item L2Q of line RG-F3 (2026-12-06): `prune_seqalign_len` keeps the first
// Seq-aligns that `PruneSeqalign` keeps (the Vec of `prune_seqalign` before it, written out here)
// and hands each kept Seq-align's subject id with whether it starts a new subject: for two
// Seq-aligns in a row that are not `disc`, that their ids do not match (`compare`), which the
// XML, XML2 and JSON reports reuse where a hit holds the Seq-align before alone.
#[test]
fn the_pruning_keeps_the_first_seq_aligns_and_hands_their_subject_ids() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let old = |set: &[PrunedId<'_>], number: u32| -> usize {
        let mut kept = 0;
        let mut previous: Option<&ParsedSeqId> = None;
        let mut count: u32 = 0;
        for &align in set {
            match align.0 {
                None => count = count.wrapping_add(1),
                Some(subject) => {
                    if previous.is_none_or(|previous| compare(subject, previous) != Sic::Yes) {
                        count = count.wrapping_add(1);
                    }
                    if count > number {
                        break;
                    }
                    previous = Some(subject);
                }
            }
            kept += 1;
        }
        kept
    };
    // Equal bytes, an id that matches another's bytes (`AB000011` and `AB000011.1`), other ids,
    // and `disc` Seq-aligns among them.
    let ids = [
        id("lcl|a"),
        id("lcl|a"),
        id("gb|AB000011|"),
        id("gb|AB000011.1|"),
        id("lcl|b"),
        id("lcl|a"),
    ];
    let sets: Vec<Vec<PrunedId<'_>>> = vec![
        ids.iter().map(|each| PrunedId(Some(each))).collect(),
        vec![
            PrunedId(Some(&ids[0])),
            PrunedId(None),
            PrunedId(Some(&ids[1])),
            PrunedId(Some(&ids[2])),
            PrunedId(None),
            PrunedId(None),
            PrunedId(Some(&ids[3])),
            PrunedId(Some(&ids[4])),
        ],
        vec![PrunedId(None), PrunedId(Some(&ids[5]))],
        Vec::new(),
    ];
    for (n, set) in sets.iter().enumerate() {
        for number in [0, 1, 2, 3, 4, 100, u32::MAX] {
            let mut handed = Vec::new();
            let kept = prune_seqalign_len(set, number, |id, new_subject| {
                handed.push((id, new_subject));
            })
            .unwrap();
            assert_eq!(kept, old(set, number), "set {n}, number {number}");
            assert_eq!(
                prune_seqalign(set, number).unwrap().len(),
                kept,
                "set {n}, number {number}"
            );
            assert_eq!(handed.len(), kept);
            for (at, &(id, new_subject)) in handed.iter().enumerate() {
                assert_eq!(
                    id.map(|id| id as *const _),
                    set[at].0.map(|id| id as *const _)
                );
                match (at.checked_sub(1).map(|before| set[before].0), id) {
                    (Some(Some(before)), Some(id)) => {
                        assert_eq!(
                            new_subject,
                            compare(id, before) != Sic::Yes,
                            "set {n} at {at}"
                        )
                    }
                    (None, _) | (_, None) => assert!(new_subject, "set {n} at {at}"),
                    (Some(None), Some(_)) => {}
                }
            }
        }
    }
}
