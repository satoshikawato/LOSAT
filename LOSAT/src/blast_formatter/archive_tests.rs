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

#[path = "../../tests/windows_text_mode_support/mod.rs"]
mod windows_text_mode_support;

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
            Some((Box::new(FullFile), crate::cli::NcbiStdio::File)),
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
/// On Windows NCBI reads the archive (`-archive -`, `cin` in text mode there) only up to its first
/// Ctrl-Z, 8 bytes into the binary archive, and refuses each binary input
/// (`windows_text_mode_support`); the text and XML archives are read whole on every platform.
#[test]
fn binary_and_xml_archives_format_identical_to_text_and_match_truncation_quirks() {
    use windows_text_mode_support::{
        refused_on_this_platform, windows_text_mode_refuses, NCBI_INVALID_ARCHIVE_STATUS,
        NCBI_INVALID_ARCHIVE_STDERR,
    };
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
    let invalid = format!(
        "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
        crate::wording::USER_MANUAL_FOOTER
    );
    assert_eq!(
        crate::wording::losat_bytes(NCBI_INVALID_ARCHIVE_STDERR).as_ref(),
        invalid.as_bytes(),
        "NCBI's refusal in LOSAT's words"
    );
    // What NCBI's Windows build gives for a binary input, and elsewhere what it gives on Linux.
    let on_platform = |input: &[u8], linux: (i32, Vec<u8>, String)| {
        if refused_on_this_platform(input) {
            (NCBI_INVALID_ARCHIVE_STATUS, Vec::new(), invalid.clone())
        } else {
            linux
        }
    };
    assert!(windows_text_mode_refuses(&binary), "bn.asnb on Windows");
    assert!(!windows_text_mode_refuses(&text), "bn.asn on Windows");
    assert!(!windows_text_mode_refuses(&xml), "bn.xml on Windows");
    for outfmt in ["8", "9", "12", "6", "7", "10", "20", "6 std qseq sseq"] {
        let expected = run_bytes(&text, outfmt);
        assert_eq!(expected.0, 0, "text outfmt {outfmt}");
        assert_eq!(
            run_bytes(&binary, outfmt),
            on_platform(&binary, expected.clone()),
            "bin outfmt {outfmt}"
        );
        assert_eq!(run_bytes(&xml, outfmt), expected, "xml outfmt {outfmt}");
    }
    // Binary archive missing only its last byte is skipped silently with rc 0 (F3-6 (3), P3.104).
    let cut1 = &binary[..binary.len() - 1];
    assert_eq!(
        run_bytes(cut1, "8"),
        on_platform(cut1, (0, Vec::new(), String::new()))
    );
    // Binary archive missing its last 2 bytes is NCBI's invalid input (rc 1).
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
        let _ = each_object(&mut cursor, refusals::TABULAR_FORMATS, &mut |read, _| {
            let Some(search) = read.map_err(read_error)?.search.map_err(stop_error)? else {
                out.push(None);
                return Ok((ClassSet::EMPTY, ClassSet::EMPTY));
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
            Ok((ClassSet::EMPTY, ClassSet::EMPTY))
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

/// The archive `tests/blast_formatter/in/<name>.asn`, one that holds its subjects.
fn archive_of(name: &str) -> Vec<u8> {
    std::fs::read(format!(
        "{}/tests/blast_formatter/in/{name}.asn",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

/// Words of the refusal of a Seq-align whose `seq_` scores do not read where NCBI reads them
/// under a sort (`pairwise::sorted_table_scores_refusal`).
const SORTED_SCORES_REFUSAL: &str =
    "with -sorthits or -sorthsps above 0 whose seq_ scores do not read";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1574
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1581-1583
// `-sorthits 3` reads the `seq_` scores of the first Seq-align of each two hits it compares, then
// measures their HSPs, which converts them (line WQA D43, review r7b's L1). in/d43_t231_ev.asn is
// in/t_full_dim_len_231.asn (the Seq-aligns of its tblastx object's Query_1 are Std-segs that do
// not convert, one per subject) with an integer `seq_evalue` first in Subject_2's, the first hit,
// which the first comparison reads: refused (NCBI's invalid archive, exit status 1). Without it
// that comparison's conversion ends the run with NCBI's error (exit status 255, row
// pw0_srt_231_sh3).
#[test]
fn the_percent_identity_sort_reads_seq_scores_before_the_conversions_it_compares() {
    let (status, _, err) = run_on(&archive_of("t_full_dim_len_231"), &["-sorthits", "3"]);
    assert_eq!(status, 255, "{err}");
    let (status, _, err) = run_on(&archive_of("d43_t231_ev"), &["-sorthits", "3"]);
    assert_eq!(status, 1, "{err}");
    assert!(err.contains(SORTED_SCORES_REFUSAL), "{err}");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// Under a sort the description table reads the `seq_` scores of the first Seq-align after the
// sort of each hit that it shows, and of no other (line WQA D43, review r7b's L2).
// in/d43_ev1st_s1.asn and in/d43_ev1st_s3.asn are in/d43n_hspnum_only.asn with an integer
// `seq_evalue` first in the first Seq-align of Subject_1 or of Subject_3, which -sorthits 1 keeps
// first in its hit and puts first or third (by bit score); in/d43_ev2nd_s1.asn has it in
// Subject_1's second Seq-align. Refused where the table shows that Seq-align's hit (NCBI's
// invalid archive); elsewhere NCBI reads none of them: the report of the archive without it.
#[test]
fn the_sorted_table_refuses_seq_scores_that_do_not_read_of_the_hits_it_shows() {
    let plain = archive_of("d43n_hspnum_only");
    let refused = |name: &str, words: &[&str]| {
        let (status, out, err) = run_on(&archive_of(name), words);
        assert_eq!(
            (status, out.as_slice()),
            (1, &b""[..]),
            "{name} {words:?}: {err}"
        );
        assert!(
            err.contains(SORTED_SCORES_REFUSAL),
            "{name} {words:?}: {err}"
        );
    };
    let written = |name: &str, words: &[&str]| {
        let run = run_on(&archive_of(name), words);
        assert_eq!(run.0, 0, "{name} {words:?}: {}", run.2);
        assert_eq!(run, run_on(&plain, words), "{name} {words:?}");
    };
    refused("d43_ev1st_s1", &["-sorthits", "1"]);
    refused(
        "d43_ev1st_s3",
        &["-sorthits", "1", "-num_descriptions", "3"],
    );
    written(
        "d43_ev1st_s3",
        &["-sorthits", "1", "-num_descriptions", "2"],
    );
    written("d43_ev2nd_s1", &["-sorthits", "1"]);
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

// What the process builds while it formats an archive is in NCBI's registry when the next archive
// is read. `:Seq-code-table` (a class of the genetic code singleton, which no part of an archive
// holds) in archive 2 is read as that class after a search object formatted, and is not found after
// an error archive, which builds nothing; `:BlastOutput` is read as its class after an archive
// formatted as `-outfmt 5` only. Either way the run ends with the loop's message alone (NCBI
// 2.17.0: `{ }` as the value gives the same two lines whether the class is found or not); what
// tells them apart is the read of a found class's value: a bad byte in its first string is posted
// before the type check fails, and nothing is posted for a class that is not found (NCBI 2.17.0
// blast_formatter, the same nine archives: the posts below, byte for byte, in the five found cases
// and none in the four others).
#[test]
fn the_classes_built_by_formatting_an_archive_are_in_the_registry_of_the_next() {
    let error_archive =
        "Blast4-archive ::= { request { body get-request-info { request-id \"Error\" } }, results { } }\n";
    // Each class's value with `é` (0xC3 0xA9) in its first VisibleString, and that string's
    // place in the value as NCBI's post traces it.
    let value_of = |name: &str| match name {
        "Seq-code-table" => (
            "{ code iupacna, num 1, one-letter TRUE, table { { symbol \"é\", name \"x\" } } }",
            "table.E.symbol",
        ),
        "BlastOutput" => ("{ program \"é\" }", "program"),
        "Seq-entry" => ("seq { id { local str \"é\" } }", "seq.id.E.local.str"),
        "Blast-def-line" => ("{ title \"é\" }", "title"),
        _ => unreachable!("{name}"),
    };
    let invalid = format!(
        "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
        crate::wording::USER_MANUAL_FOOTER
    );
    for (first, name, outfmt, found) in [
        (BN, "Seq-code-table", "0", true),
        (BN, "Seq-code-table", "5", true),
        (BN, "Seq-entry", "6", true),
        (error_archive, "Seq-code-table", "0", false),
        (error_archive, "Seq-code-table", "5", false),
        (error_archive, "Seq-entry", "0", false),
        (BN, "BlastOutput", "5", true),
        (BN, "BlastOutput", "0", false),
        (BN, "Blast-def-line", "0", false),
    ] {
        let (value, at) = value_of(name);
        let (archive, line) = after_archive_with_message(first, name, value);
        let (status, _, err) = run_on(archive.as_bytes(), &["-outfmt", outfmt]);
        let posts = if found {
            bad_char_posts(at, line)
        } else {
            String::new()
        };
        assert_eq!(
            (status, err),
            (1, posts + &invalid),
            "{name} after -outfmt {outfmt}"
        );
    }
}

/// NCBI's posts of the `é` (0xC3 0xA9) of a message's first VisibleString, at the place `at` of
/// the value as NCBI's post traces it, on line `line` of the archive file.
fn bad_char_posts(at: &str, line: usize) -> String {
    [0xC3_u8, 0xA9]
        .iter()
        .map(|byte| {
            format!(
                "Error: (803.7) Blast4-archive.messages.E.{at}\n\
                 Bad char [0x{byte:X}] in string at line {line}\né\n"
            )
        })
        .collect()
}

/// An Error archive whose message is the value `value` of the class `name`, after the archive
/// `first` and a blank line, and the line of the archive file that it starts on (the line after
/// the blank one).
fn after_archive_with_message(first: &str, name: &str, value: &str) -> (String, usize) {
    let second = format!(
        "Blast4-archive ::= {{ request {{ body get-request-info {{ request-id \"Error\" }} }}, \
         results {{ }}, messages {{ :{name} {value} }} }}\n"
    );
    (
        [first, "\n", &second].concat(),
        first.matches('\n').count() + 2,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:713-723
// The formats whose reports load no subject (the Seq-annots 8, 9 and 12 and the archive 11, which
// `s_IsPrefetchFormat` leaves out) read no definition line of the database: after a database
// archive with hits formatted in one of them, a definition line of the next archive is not found,
// where after -outfmt 0 or 6 it is (NCBI 2.17.0 blast_formatter after the same archives formatted
// in -outfmt 0, 6, 11 and 12; 8 and 9 by the same rule).
#[test]
fn the_formats_that_load_no_subject_build_no_definition_line_class() {
    let first = fixture_archive("db");
    let (archive, line) = after_archive_with_message(&first, "Blast-def-line", "{ title \"é\" }");
    for (outfmt, found) in [
        ("0", true),
        ("6", true),
        ("8", false),
        ("9", false),
        ("11", false),
        ("12", false),
    ] {
        let (status, _, err) = run_on(archive.as_bytes(), &["-outfmt", outfmt]);
        let posts = if found {
            bad_char_posts("title", line)
        } else {
            String::new()
        };
        assert_eq!(
            (status, err),
            (1, posts + &invalid_archive_text()),
            "-outfmt {outfmt}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:460-470
// The XML of -outfmt 5 makes its hits' classes (Hit, Hsp) only for an object whose results hold a
// Seq-align: after an archive without one, a Hit or an Hsp of the next archive is not found, where
// BlastOutput is (NCBI 2.17.0 blast_formatter after the same archives, with these values).
#[test]
fn the_xml_builds_its_hit_classes_only_after_an_archive_with_hits() {
    let hsp = "{ num 1, bit-score { 1, 10, 0 }, score { 1, 10, 0 }, evalue { 1, 10, 0 }, \
               query-from 1, query-to 1, hit-from 1, hit-to 1, qseq \"é\" }";
    let without = String::from_utf8(bn_with(&[])).unwrap();
    for (first, hits) in [(BN, true), (without.as_str(), false)] {
        for (name, value, at, found) in [
            ("Hit", "{ num 1, id \"é\" }", "id", hits),
            ("Hsp", hsp, "qseq", hits),
            ("BlastOutput", "{ program \"é\" }", "program", true),
        ] {
            let (archive, line) = after_archive_with_message(first, name, value);
            let (status, _, err) = run_on(archive.as_bytes(), &["-outfmt", "5"]);
            let posts = if found {
                bad_char_posts(at, line)
            } else {
                String::new()
            };
            assert_eq!(
                (status, err),
                (1, posts + &invalid_archive_text()),
                "{name} after an archive with hits: {hits}"
            );
        }
    }
}

/// What blast_formatter formatted, as [`Formatted::classes`] reads it: an object whose queries are
/// of the kind `queries`, in the format `outfmt`, whose results hold a Seq-align or not
/// (`has_alignments`), whose report read a subject in a way that builds its definition lines (a
/// database sequence), the pairwise reports' default counts, and an archive of the format 11
/// written from the object's queries.
fn formatted(queries: QueryKind, outfmt: i32, has_alignments: bool) -> Formatted {
    Formatted {
        queries,
        outfmt,
        has_alignments,
        shown: ReportCounts::default().shown(),
        report_read: true,
        results_pssm: false,
    }
}

/// Whether `form` ends with `suffix`, which is then cut from it.
fn cut_suffix(form: &mut &str, suffix: &str) -> bool {
    match form.strip_suffix(suffix) {
        Some(rest) => {
            *form = rest;
            true
        }
        None => false,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:199-220
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1551
// What blast_formatter builds once it has formatted an archive whose queries are a PSSM or a
// Seq-loc-list (no walk of a Seq-entry), or a Bioseq-set of blastn's, measured with NCBI 2.17.0:
// each point `after_archive_<A>_outfmt<n>` of `tests/fixtures/asn1/built_sets.tsv` holds the
// classes found after the archive `<A>` formatted in the format `<n>` (with `_no_alignments`, at
// `-num_alignments 0`; with `_no_descriptions`, at `-num_descriptions 0`; with `_prefetch_0`, at
// `PRE_FETCH_SEQS_LIMIT=0`, else unset), and `read_archive_<A>` what the reading of the archive
// built before. Every measured class is in `Formatted::classes`, and every class of it that the
// measure left out is one the reading built. The archives searched a database: where the variable
// is unset, the prefetch of the tables and of the pairwise reports reads their subjects; where it
// is 0, a pairwise report reads one where its description table runs over a hit (not under
// blastn's matrix-only scoring nor where the first Seq-align is `type global`) or it shows an
// alignment (`pairwise::print_object`).
#[test]
fn the_classes_built_after_the_measured_archives_are_those_measured() {
    use crate::report::serial::asn_types::{table::TYPES, type_info};
    use std::collections::{BTreeMap, BTreeSet};
    let fixture = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/asn1/built_sets.tsv"
    ))
    .unwrap();
    let mut sets: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for line in fixture.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if let ["blast_formatter", point, class] = fields[..] {
            sets.entry(point).or_default().insert(class);
        }
    }
    let names = |set: ClassSet| -> BTreeSet<&'static str> {
        (0..TYPES.len() as u16)
            .filter(|&ty| set.contains(ty))
            .map(|ty| type_info(ty).name())
            .filter(|name| !name.is_empty())
            .collect()
    };
    // Each archive: the kind of its queries, whether its results hold a Seq-align, whether its
    // archive of the format 11 is written from the PSSM of its results, and whether the
    // description table of the pairwise reports runs.
    let archives: BTreeMap<&str, (QueryKind, bool, bool, bool)> = BTreeMap::from([
        // psiblast -in_pssm against a protein database, with hits and without.
        ("P1", (QueryKind::Pssm, true, false, true)),
        ("P2", (QueryKind::Pssm, false, false, true)),
        // The same two archives with the queries' PSSM added to their results, as the results
        // of a search done by the service carry it (a local search's archive does not).
        ("PB", (QueryKind::Pssm, true, true, true)),
        ("P2B", (QueryKind::Pssm, false, true, true)),
        // The archive with hits made a tblastn search of a nucleotide database.
        ("TPh", (QueryKind::Pssm, true, false, true)),
        // blastp of a query given as a location in the database, with hits and without, and
        // blastn's with hits and without.
        ("L", (QueryKind::SeqLocList, true, false, true)),
        ("L0", (QueryKind::SeqLocList, false, false, true)),
        ("Ln", (QueryKind::SeqLocList, true, false, true)),
        ("Ln0", (QueryKind::SeqLocList, false, false, true)),
        // `L` as a psiblast search, with a PSSM added to its results (whose query has its
        // sequence data, or none) and without one.
        ("LP", (QueryKind::SeqLocList, true, true, true)),
        ("LPv", (QueryKind::SeqLocList, true, true, true)),
        ("LPs", (QueryKind::SeqLocList, true, false, true)),
        // blastn of a Bioseq-set against a database under matrix-only scoring, and with every
        // Seq-align `type global`: no description table.
        ("DM", (QueryKind::BioseqSet, true, false, false)),
        ("DGA", (QueryKind::BioseqSet, true, false, false)),
    ]);
    let mut cells: BTreeMap<&str, usize> = BTreeMap::new();
    for (point, measured) in &sets {
        let Some((archive, mut form)) = point
            .strip_prefix("after_archive_")
            .and_then(|rest| rest.split_once("_outfmt"))
        else {
            continue;
        };
        let Some(&(queries, has_alignments, results_pssm, table_runs)) = archives.get(archive)
        else {
            panic!("{point}: the archive {archive} is not listed");
        };
        let prefetch_0 = cut_suffix(&mut form, "_prefetch_0");
        let no_descriptions = cut_suffix(&mut form, "_no_descriptions");
        let no_alignments = cut_suffix(&mut form, "_no_alignments");
        let outfmt: i32 = form.parse().unwrap_or_else(|_| panic!("{point}"));
        // Without the prefetch a table's rows read their subjects by their fields; the points
        // without it are those of the pairwise reports, which read none of their own then.
        assert!(!prefetch_0 || (0..=4).contains(&outfmt), "{point}");
        let mut object = Formatted {
            results_pssm,
            ..formatted(queries, outfmt, has_alignments)
        };
        if no_descriptions {
            object.shown.descriptions = 0;
        }
        if no_alignments {
            object.shown.alignments = 0;
        }
        // Without the prefetch, a pairwise report reads a subject where its description table
        // runs over a hit or it shows an alignment.
        let Shown {
            descriptions,
            alignments,
        } = object.shown;
        object.report_read = !prefetch_0 || (table_runs && descriptions > 0) || alignments > 0;
        let read = &sets[format!("read_archive_{archive}").as_str()];
        let built = names(object.classes());
        let missing: Vec<_> = measured.difference(&built).collect();
        let unread: Vec<_> = built
            .difference(measured)
            .filter(|class| !read.contains(*class))
            .collect();
        assert!(
            missing.is_empty() && unread.is_empty(),
            "{point}: not built {missing:?}, built but not measured {unread:?}"
        );
        *cells.entry(archive).or_default() += 1;
    }
    for archive in archives.keys() {
        assert!(cells.contains_key(archive), "{archive}: no measured point");
    }
}

// The walk of a Seq-entry is built only for queries of a Bioseq-set: after an archive of a PSSM
// or of a Seq-loc-list, `:Seq-feat`, `:Delta-ext`, `:Seq-annot` and `:Seq-entry` of the next
// archive are not found at `-outfmt` 0 and 6 (NCBI 2.17.0 after a psiblast archive and a
// Seq-loc-list one formatted in these formats), where they are after a Bioseq-set's.
#[test]
fn only_the_queries_of_a_bioseq_set_build_the_walk_of_a_seq_entry() {
    for outfmt in [0, 6] {
        for (queries, walked) in [
            (QueryKind::BioseqSet, true),
            (QueryKind::Pssm, false),
            (QueryKind::SeqLocList, false),
        ] {
            let built = formatted(queries, outfmt, true).classes();
            for class in [
                named::SEQ_FEAT,
                named::DELTA_EXT,
                named::SEQ_ANNOT,
                named::SEQ_ENTRY,
            ] {
                assert_eq!(
                    built.contains(class),
                    walked,
                    "{queries:?} -outfmt {outfmt} class {class}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:201-209
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-753
// The queries of a Seq-loc-list are fetched from the database, which builds their data whatever
// the format and the hits, and their definition lines' classes where the report loads the
// queries: not the Seq-annots 8, 9 and 12, and SAM only where the results hold a Seq-align, which
// it writes (NCBI 2.17.0 after Seq-loc-list archives: `Blast-def-line` found after -outfmt 11
// with hits and after 0, 6 and 11 without, not found after 12 with hits nor after 17 without).
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:431-445
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1121-1130
// Here no subject read builds definition lines (no hit comes from a database), so only the queries'
// loads count. The archive of -outfmt 11 written from the PSSM of the results (psiblast) calls no
// `GetBioseqSet` and loads no query (NCBI 2.17.0 after a psiblast Seq-loc-list archive with a PSSM
// in its results, its query with sequence data or without: `Blast-def-line` not found after -outfmt
// 11, `Seq-data` found; both found without the PSSM). Before SAM's condition, -outfmt 17 without a
// Seq-align built them; before the PSSM's, -outfmt 11 built them whatever the results held.
#[test]
fn the_queries_of_a_seq_loc_list_build_their_definition_lines_where_the_report_loads_them() {
    for outfmt in 0..=18 {
        for has_alignments in [false, true] {
            for results_pssm in [false, true] {
                let built = Formatted {
                    report_read: false,
                    results_pssm,
                    ..formatted(QueryKind::SeqLocList, outfmt, has_alignments)
                }
                .classes();
                assert!(built.contains(named::SEQ_DATA), "-outfmt {outfmt}");
                assert_eq!(
                    built.contains(named::BLAST_DEF_LINE),
                    !matches!(outfmt, 8 | 9 | 12)
                        && (outfmt != 17 || has_alignments)
                        && (outfmt != 11 || !results_pssm),
                    "-outfmt {outfmt}, alignments {has_alignments}, results pssm {results_pssm}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1551
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1916-1918
// The pairwise reports 0 to 4 build the classes of their alignments only where they show one:
// with -num_alignments 0 the set they display is cut to none, on which the display returns
// before it enters a Seq-align (NCBI 2.17.0 after a psiblast archive and a Seq-loc-list one with
// hits: `Dense-diag`, `Date-std` and `Giimport-id` not found after -outfmt 0, 1 and 3 with
// -num_alignments 0, found after 0 and 1 without it). Before, -num_alignments 0 built them.
#[test]
fn the_pairwise_reports_build_no_alignment_class_where_they_show_no_alignment() {
    for outfmt in 0..=4 {
        for alignments in [0, 1, 250] {
            let mut object = formatted(QueryKind::Pssm, outfmt, true);
            object.shown.alignments = alignments;
            let built = object.classes();
            for class in [named::DENSE_DIAG, named::DATE_STD, named::GIIMPORT_ID] {
                assert_eq!(
                    built.contains(class),
                    alignments > 0,
                    "-outfmt {outfmt} -num_alignments {alignments} class {class}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1551
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1084-1091
// The pairwise reports 0 to 4 build the classes of a subject's definition lines where the report
// itself read a subject of the database (`report_read`: its prefetch, or a description table that
// runs over a hit, or an alignment shown), whatever the counts: a description table that does not
// run loads none (NCBI 2.17.0 after a blastn database archive under matrix-only scoring, and after
// one whose Seq-aligns are each `type global`, with `PRE_FETCH_SEQS_LIMIT=0 -num_alignments 0`:
// `Blast-def-line` not found, though `-num_descriptions` is 500; found with the variable unset or
// with an alignment shown). Before, `-num_descriptions` above 0 built them.
#[test]
fn the_pairwise_reports_build_definition_lines_where_the_report_read_a_subject() {
    for outfmt in 0..=4 {
        for report_read in [false, true] {
            for (descriptions, alignments) in [(0, 0), (0, 1), (1, 0), (500, 250)] {
                let mut object = Formatted {
                    report_read,
                    ..formatted(QueryKind::BioseqSet, outfmt, true)
                };
                object.shown = Shown {
                    descriptions,
                    alignments,
                };
                assert_eq!(
                    object.classes().contains(named::BLAST_DEF_LINE),
                    report_read,
                    "-outfmt {outfmt}, report read {report_read}, counts {descriptions} {alignments}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:432-445
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:563-572
// The archive of the format 11 of an object whose queries are a PSSM builds the Bioseq-set of
// its queries (`GetBioseqSet` of its query factory), unless the task is psiblast and the results
// hold a PSSM, which the archive is then written from (NCBI 2.17.0: `Bioseq-set` and `Date` not
// found after -outfmt 11 of psiblast archives whose results hold the PSSM, with hits and
// without; found after the same archives without it, and after a tblastn one). No other
// format builds it, nor a definition line of a PSSM's queries. Before, -outfmt 11 built it
// whatever the results held.
#[test]
fn the_archive_of_a_pssm_builds_its_queries_bioseq_set_unless_written_from_the_results_pssm() {
    for outfmt in 0..=18 {
        for has_alignments in [false, true] {
            for results_pssm in [false, true] {
                let built = Formatted {
                    report_read: false,
                    results_pssm,
                    ..formatted(QueryKind::Pssm, outfmt, has_alignments)
                }
                .classes();
                assert_eq!(
                    built.contains(named::BIOSEQ_SET),
                    outfmt == 11 && !results_pssm,
                    "-outfmt {outfmt}, alignments {has_alignments}, results pssm {results_pssm}"
                );
                assert!(!built.contains(named::BLAST_DEF_LINE), "-outfmt {outfmt}");
            }
        }
    }
}

/// The index just after the `}` that closes the first `{` of `text` at or after `from` (the
/// strings of the ASN.1 text skipped).
fn block_end(text: &str, from: usize) -> usize {
    let open = from + text[from..].find('{').expect("a block");
    let mut depth = 0;
    let mut quoted = false;
    for (at, byte) in text.bytes().enumerate().skip(open) {
        match byte {
            b'"' => quoted = !quoted,
            b'{' if !quoted => depth += 1,
            b'}' if !quoted => {
                depth -= 1;
                if depth == 0 {
                    return at + 1;
                }
            }
            _ => {}
        }
    }
    panic!("no end of the block at {from}");
}

/// The second object of `tests/blast_formatter/in/ps.asn`: the second round of a psiblast search,
/// whose queries are the PSSM of the first, with hits from the protein database
/// `tests/db_search/paja` (named absolute here: the lib tests run in the crate's directory).
fn psiblast_pssm_object() -> String {
    let dir = env!("CARGO_MANIFEST_DIR");
    let file = std::fs::read_to_string(format!("{dir}/tests/blast_formatter/in/ps.asn")).unwrap();
    let (start, _) = file.match_indices("Blast4-archive ::=").nth(1).unwrap();
    let object = &file[start..];
    let named = "subject database \"../db_search/paja\",";
    assert_eq!(object.matches(named).count(), 1);
    let database = format!("{dir}/tests/db_search/paja").replace('"', "\"\"");
    object.replacen(named, &format!("subject database \"{database}\","), 1)
}

/// `object` (one search object, whose queries are a PSSM) with that PSSM in its results too
/// (`pssm` after `search-stats`), as the results of a PSI-BLAST search of NCBI's servers carry it
/// (`CRemoteBlast::GetPSSM`).
fn with_results_pssm(object: &str) -> String {
    let at = object.find("queries pssm ").unwrap() + "queries pssm ".len();
    let pssm = &object[at..block_end(object, at)];
    let end = block_end(object, object.find("\n  results {").unwrap());
    let results = object[..end - 1].trim_end();
    assert!(
        results.ends_with('}'),
        "the results end with their search-stats"
    );
    format!("{results},\n    pssm {pssm}\n  {}", &object[end - 1..])
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1551
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:432-445
// The classes that a psiblast object whose queries are a PSSM builds follow the run's options and
// the object's results, as NCBI 2.17.0 builds them after such an archive: `Dense-diag` of the
// next archive is found after -outfmt 0 and not with -num_alignments 0; `Blast-def-line` is
// found after -outfmt 0 with -num_descriptions 0 -num_alignments 0, whose prefetch reads the
// subjects; `Bioseq-set` is found after -outfmt 11, and not where the results hold the PSSM
// that the archive is then written from. Before, `Dense-diag` and `Bioseq-set` were found in
// every case.
#[test]
fn the_classes_after_a_pssm_s_object_follow_the_options_and_the_results() {
    let object = psiblast_pssm_object();
    let with_pssm = with_results_pssm(&object);
    let dense_diag = ("Dense-diag", "{ dim 2, ids { local str \"é\" } }");
    let def_line = ("Blast-def-line", "{ title \"é\" }");
    let bioseq_set = ("Bioseq-set", "{ release \"é\", seq-set { } }");
    for (first, (name, value), words, found) in [
        (&object, dense_diag, &["-outfmt", "0"][..], true),
        (&object, dense_diag, &["-num_alignments", "0"][..], false),
        (
            &object,
            def_line,
            &["-num_descriptions", "0", "-num_alignments", "0"][..],
            true,
        ),
        (&object, bioseq_set, &["-outfmt", "11"][..], true),
        (&with_pssm, bioseq_set, &["-outfmt", "11"][..], false),
    ] {
        let (archive, _) = after_archive_with_message(first, name, value);
        let (status, _, err) = run_on(archive.as_bytes(), words);
        assert_eq!(
            (
                status,
                err.contains("Error: (803.7) Blast4-archive.messages.E."),
                err.ends_with(&invalid_archive_text())
            ),
            (1, found, true),
            "{name} after {words:?}, results pssm {}:\n{err}",
            std::ptr::eq(first, &with_pssm)
        );
    }
}

// Probes of line RG-F3 item WKFL3-17k10 (NCBI BLAST+ 2.17.0, 2026-12-27): cells `empty1`,
// `empty2`, `k2len`, `k2lenr`, `len_after`, `touch3` and `k2lenOG`.
#[test]
fn the_setup_reads_a_subject_from_the_first_added_that_holds_its_best_id() {
    let setup = |bioseqs: &[(&str, &str, &str)]| {
        let values = bioseqs.iter().map(|(ids, title, letters)| {
            let text = format!(
                "Bioseq ::= {{ id {{ {ids} }}, descr {{ title \"{title}\" }}, inst {{ repr raw, \
                 mol aa, length {}, seq-data ncbieaa \"{letters}\" }} }}",
                letters.len()
            );
            let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
            assert!(posts.is_empty(), "{posts:?}");
            value.expect("a Bioseq")
        });
        let subject = Subject::Sequences(values.collect());
        let (warnings, end) = setup_subjects(&subject, EProgram::Blastp).expect("no refusal");
        (String::from_utf8(warnings).unwrap(), end.map(native))
    };
    let warning =
        |title: &str| format!("Warning: AB000021 {title}: Subject sequence contains no data\n");
    let ends_at = |end: Option<(i32, String)>, at: usize| {
        let (exit, text) = end.expect("the engine error");
        assert_eq!(exit, 3, "{text}");
        let place = format!("cannot locate segment at {at}\n");
        assert!(text.contains(&place), "{text}");
    };
    const G: &str = "genbank { accession \"AB000021\", version 1 }";
    const P: &str = "genbank { accession \"AB700001\", version 1 }";
    const Q: &str = "genbank { accession \"AB700002\", version 1 }";
    let (pg, qg) = (format!("{P}, {G}"), format!("{Q}, {G}"));

    // The found one has 0 letters: the one of 0 letters warns, the next is read from it.
    let (warnings, end) = setup(&[(G, "one", ""), (G, "two", "MKV")]);
    assert_eq!(warnings, warning("one"));
    ends_at(end, 0);
    // One of 0 letters after it: the warning has the title of the found one.
    assert_eq!(
        setup(&[(G, "one", "MKV"), (G, "two", "")]),
        (warning("one"), None)
    );
    // The found one is shorter, whatever comes before the two; or longer.
    ends_at(setup(&[(G, "one", "MK"), (G, "two", "MKV")]).1, 2);
    ends_at(
        setup(&[(P, "p", "M"), (G, "one", "MK"), (G, "two", "MKV")]).1,
        2,
    );
    // One handle, no letter case in the molecule of a PDB id (NCBI: exit status 3).
    let pdb = |mol: &str| format!("pdb {{ mol \"{mol}\", chain 65 }}");
    let (upper, lower) = (pdb("1ABC"), pdb("1abc"));
    ends_at(setup(&[(&upper, "one", "MK"), (&lower, "two", "MKV")]).1, 2);
    let none = || (String::new(), None);
    assert_eq!(
        setup(&[(P, "one", "MKV"), (pg.as_str(), "two", "MK")]),
        none()
    );
    // An earlier one with the best id in a later place is found; one that shares another id of
    // the subject than its best is not.
    ends_at(
        setup(&[(P, "p", "MK"), (pg.as_str(), "pg", "MK"), (G, "g", "MKV")]).1,
        2,
    );
    assert_eq!(
        setup(&[(pg.as_str(), "one", "MK"), (qg.as_str(), "two", "MKV")]),
        none()
    );
}

// `handles_repeat` tells ids by their handles, whatever keys it asks first.
#[test]
fn ids_of_one_handle_repeat() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::mask_handle::mask_handle_key;
    use crate::seqid::parse::seq_id_from_text;
    let texts = "lcl|a lcl|A lcl|5 lcl|05 gi|5 bbs|5 gnl|DB|a gnl|db|A gnl|DB|5 gb|AB000001.1| \
                 emb|AB000001.1| dbj|ab000001.1| gb|AB000001| gb|AB000001.1|NAME gb|ab000001.1|name \
                 gb||NAME gb||name ref|NP_000001.1| ref|np_000001.1| sp|P12345|A_B sp|p12345|a_b \
                 pir||NAME prf||name pdb|1ABC|A pdb|1abc|A pdb|1aBc|A pdb|1ABC|a pdb|1ABC|AA \
                 pat|US|RE33188|1 pat|us|re33188|1 pgp|EP|0238993|7 tpg|AB000001.1| gpp|GPC_1.1| \
                 gpp|gpc_1.1|";
    let ids: Vec<ParsedSeqId> = texts
        .split_whitespace()
        .map(|text| {
            seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect(text)
        })
        .collect();
    let mut same = 0;
    for (at, one) in ids.iter().enumerate() {
        for other in &ids[at + 1..] {
            let one_handle = mask_handle_key(one).unwrap() == mask_handle_key(other).unwrap();
            same += usize::from(one_handle);
            assert_eq!(
                handles_repeat([one, other].into_iter()),
                one_handle,
                "{one:?} {other:?}"
            );
        }
    }
    assert!(same >= 10, "{same}");
}

// Rows `subjsetup_qid2_6` and `subjsetup_sid2_5` (NCBI BLAST+ 2.17.0, 2026-12-29).
#[test]
fn a_subject_with_two_ids_of_one_handle_ends_the_run_as_it_is_added() {
    let check = |ids: &str| {
        let text = format!(
            "Bioseq ::= {{ id {{ {ids} }}, inst {{ repr raw, mol aa, length 1, \
             seq-data ncbieaa \"M\" }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        check_subjects(&Subject::Sequences(vec![value.expect("a Bioseq")]))
    };
    // Two local names that differ in case only: NCBI's exception, exit status 255.
    let (exit, text) = native(check("local str \"a\", local str \"A\"").expect_err("NCBI ends"));
    assert_eq!(exit, 255, "{text}");
    assert!(
        text.contains("duplicate Bioseq id lcl|A present in"),
        "{text}"
    );
    // One accession as GenBank's and EMBL's: NCBI's text can come from another Bioseq's id.
    let accession = |db: &str| format!("{db} {{ accession \"AB000001\", version 1 }}");
    let ids = format!("{}, {}", accession("genbank"), accession("embl"));
    let refusal = check(&ids).expect_err("a refusal");
    assert!(
        matches!(
            refusal.downcast_ref::<Refusal>(),
            Some(Refusal::UnreadArchive(what)) if what.starts_with("a -subject Bioseq that holds two Seq-ids")
        ),
        "{refusal:?}"
    );
    assert!(check("local str \"a\", local str \"b\"").is_ok());
    // Two `giim` ids of one number, whose handles depend on the ids made before them, and a `giim`
    // id beside two ids of one handle (NCBI BLAST+ 2.17.0, 2026-12-30: exit status 255 but for the
    // third, which it writes where no other sequence has a `giim` id of the number).
    let five = "giim { id 5 }";
    let other = "giim { id 5, db \"x\" }";
    let two_locals = "local str \"a\", local str \"A\"";
    for ids in [
        [five, other],
        [other, five],
        [five, five],
        [five, two_locals],
    ] {
        let refusal = check(&ids.join(", ")).expect_err("a refusal");
        assert!(
            matches!(
                refusal.downcast_ref::<Refusal>(),
                Some(Refusal::UnreadArchive(_))
            ),
            "{refusal:?}"
        );
    }
    assert!(check(&format!("{five}, giim {{ id 6 }}, gibbsq 5, gi 5")).is_ok());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:170-187
// The query of a PSSM is added as the others are (NCBI BLAST+ 2.17.0, `psiblast -in_pssm -db`
// archive with `lcl|q1` and `lcl|Q1`, 2026-12-29: exit status 255 at -outfmt 0, 5, 6 and 11).
#[test]
fn a_pssm_s_query_with_two_ids_of_one_handle_ends_the_run() {
    let check = |ids: &str| {
        let text = format!(
            "PssmWithParameters ::= {{ pssm {{ isProtein TRUE, numRows 28, numColumns 1, \
             byRow FALSE, query seq {{ id {{ {ids} }}, inst {{ repr raw, mol aa, length 1, \
             seq-data ncbieaa \"M\" }} }} }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::PSSMWITHPARAMETERS, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        check_queries(&Queries::Pssm(value.expect("a PSSM")))
    };
    assert!(check("local str \"q1\", local str \"b\"").is_ok());
    // A `giim` id: refused where it is the best one (NCBI BLAST+ 2.17.0, 2026-12-30, the query of a
    // search: exit status 255 with `lcl|q0` beside it, 0 with `gi|3`).
    let refusal = check("local str \"q1\", giim { id 5 }").expect_err("a refusal");
    assert!(
        matches!(
            refusal.downcast_ref::<Refusal>(),
            Some(Refusal::UnreadArchive(what)) if what.starts_with("a query Bioseq with a giim id")
        ),
        "{refusal:?}"
    );
    assert!(check("gi 3, giim { id 5 }").is_ok());
    let (exit, text) = native(check("local str \"q1\", local str \"Q1\"").expect_err("NCBI ends"));
    assert_eq!(exit, 255, "{text}");
    assert!(
        text.contains("duplicate Bioseq id lcl|Q1 present in"),
        "{text}"
    );
}
