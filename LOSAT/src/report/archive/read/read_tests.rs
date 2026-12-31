//! Unit tests of the archive reader (`super`): every archive among LOSAT's fixtures read and
//! written back as read; the objects of the inputs that NCBI BLAST+ 2.17.0's blast_formatter was
//! given in the probes of line RG-F3 (`F/f3/ncbi/C`, SURVEY_F3_NCBI §2.3: P3.077-124), with the
//! objects delivered and how the stream ended; and what the typed model reads of the archives
//! that NCBI's programs wrote (`tests/fixtures/archive_read`), against the values of their text.

use std::ops::Range;
use std::path::Path;

use super::options::archive_request;
use super::request::{ParamSet, Queries, Request, Subject};
use super::results::{KarlinBlocks, MaskRange, Results, SearchStats};
use super::{seq_align_id, seq_loc_id, Archive, ArchiveReader, Message, Search, Severity, Stop};
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::asn_text_reader::real_of_parts;
use crate::report::serial::asn_types::read::{Built, NoClasses, SeqIdsRead};
use crate::report::serial::asn_types::read_xml::XmlStyle;
use crate::report::serial::asn_types::stream::{guess_encoding, text_stream, Encoding};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::write::write_document;
use crate::report::serial::asn_types::{read_document, ReadError, Value};
use crate::report::serial::encoder::Encoder;
use crate::report::serial::seqalign_read::read_set;
use crate::seqid::ParsedSeqId;

/// A fixture of this test, by name (`LOSAT/tests/fixtures/archive_read`).
fn fixture(name: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/archive_read")
        .join(name);
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// NCBI's registry of classes of blast_formatter before it reads the archive.
fn archive_classes() -> Built {
    Built::starting(Names::BLAST_ARCHIVE.start)
}

/// The archive objects of a text until `EndOfData`, and the reader's error that ended them.
fn archives(text: &[u8]) -> (Vec<Archive>, Option<ReadError>) {
    let guessed = guess_encoding(text);
    assert_eq!(guessed.encoding.as_ref().ok(), Some(&Encoding::Text));
    let mut reader = ArchiveReader::new(guessed.into_text(Names::BLAST_ARCHIVE, archive_classes()));
    let mut out = Vec::new();
    while let Some((archive, posts)) = reader.next_archive() {
        assert!(posts.is_empty(), "{posts:?}");
        match archive {
            Ok(archive) => out.push(archive),
            Err(error) => return (out, Some(error)),
        }
    }
    (out, None)
}

/// The archive objects of a fixture, read whole.
fn read_fixture(name: &str) -> Vec<Archive> {
    let (archives, error) = archives(&fixture(name));
    assert_eq!(error, None, "{name}");
    archives
}

/// The search of an archive object.
fn search_of(archive: &Archive) -> &Search {
    archive
        .search
        .as_ref()
        .expect("a search")
        .as_ref()
        .expect("not an error archive")
}

/// `CSeq_id::AsFastaString` of an id.
fn label(id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    crate::seqid::label::fasta(id, &mut out);
    String::from_utf8(out).expect("ASCII")
}

/// The value of a text of the type `root`, read whole without a message.
fn value(root: u16, text: &str) -> Value {
    let (value, posts) = read_document(text.as_bytes(), root, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

/// The place, class and message of NCBI's exception that a model stops with.
fn exception(stop: Stop) -> (&'static str, u32, &'static str, String) {
    match stop {
        Stop::Exception(e) => (
            e.site().file,
            e.site().line,
            e.kind(),
            String::from_utf8_lossy(e.get_msg()).into_owned(),
        ),
        other => panic!("not an exception: {other:?}"),
    }
}

/// The archives of rpsbproc's tests that are copies of NCBI's edited by hand
/// (`fixtures/rpsbproc/README.md`: no query `seq-data`, a `delta` query, `:Type` prefixes and
/// `NULL` pointers in the archive's grammar): rpsbproc's own cases, not NCBI's writer's layout.
/// (The whole `fixtures/rpsbproc/root/` directory holds synthetic root/bad-char/syntax-error
/// inputs for rpsbproc and is skipped below alongside `arch/bad`.)
const EDITED: [&str; 37] = [
    "fixtures/rpsbproc/arch/q_nodata.asn",
    "fixtures/rpsbproc/arch/mfirst_delta.asn",
    "fixtures/rpsbproc/arch/first_level_type_prefixes.asn",
    "fixtures/rpsbproc/arch/first_level_optional_nulls.asn",
    "fixtures/rpsbproc/arch/first_level_ignored_list_nulls.asn",
    "fixtures/rpsbproc/arch/first_level_bad_type_stop.asn",
    "fixtures/rpsbproc/arch/first_level_type_bad_char.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_seq_id.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_seq_descr.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_absent_member.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_read_before.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_not_built.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_present_member.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_absent_list.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_skipped.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_skipped_unknown.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_named_list.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_passed_at_end.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_annot_variant.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_annot_member.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_annot_passed_before.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_annot_passed_at_end.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_annot_named_list.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_titleless_variant.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_titleless_passed_at_end.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_variant.asn",
    "fixtures/rpsbproc/arch/first_level_other_type_root.asn",
    "fixtures/rpsbproc/arch/first_level_descr_null_after_title_taxid.asn",
    "fixtures/rpsbproc/arch/refuse_entry_null.asn",
    "fixtures/rpsbproc/arch/refuse_field_null.asn",
    "fixtures/rpsbproc/arch/refuse_descr_null_before_taxid.asn",
    "fixtures/rpsbproc/arch/refuse_descr_null_before_title.asn",
    "fixtures/rpsbproc/arch/defline_int_before_descr_null.asn",
    "fixtures/rpsbproc/arch/refuse_descr_null_before_defline_int.asn",
    "fixtures/rpsbproc/arch/refuse_descr_null_before_taxid_local.asn",
    "fixtures/rpsbproc/arch/score_type_before_null.asn",
    "fixtures/rpsbproc/arch/refuse_score_null_before_type.asn",
];

/// The archives of blast_formatter's rows that are broken or edited by hand on purpose
/// (`blast_formatter/cases.tsv`): a line of garbage after the archive, a file cut in its second
/// object (the rows of NCBI's read errors), a byte that NCBI posts in a title of the first or the
/// second object (the line of its post), the review's requests with both taxid lists (written
/// by hand, a list on one line), two FilterString setters longer than a line, written on one
/// line (the ends of the 128-byte buffers of NCBI's parser, line RG-F3 P6F), and a first score
/// of the other kind, written on one line (a `seq_evalue` integer, a `seq_hspnum` real), and
/// database and `-subject` archives each followed by one whose message points to
/// `:Blast-def-line` (the prefetch, `bl2_*_bdl_def_line`, `bl2_0d_o1*_def_line`, `d63r3_*`,
/// `d63r5_*` and `d63mid_x1xy*` rows: read before any run has built that class, that object is
/// refused; `pigl_dl_*` too).
const BROKEN: [&str; 48] = [
    "blast_formatter/in/garbage.asn",
    "blast_formatter/in/cut2.asn",
    "blast_formatter/in/bad1.asn",
    "blast_formatter/in/bad2.asn",
    "blast_formatter/in/tax_both.asn",
    "blast_formatter/in/tx5_both.asn",
    "blast_formatter/in/fs_bn_Rlong.asn",
    "blast_formatter/in/fs_bn_Dlate.asn",
    "blast_formatter/in/d43_seq_evalue_int.asn",
    "blast_formatter/in/d43_seq_hspnum_real.asn",
    "blast_formatter/in/db_def_line.asn",
    "blast_formatter/in/db_matrix_def_line.asn",
    "blast_formatter/in/bn_tn_def_line.asn",
    "blast_formatter/in/unheld_local_def_line.asn",
    "blast_formatter/in/unheld_sra_def_line.asn",
    "blast_formatter/in/self_hit_def_line.asn",
    "blast_formatter/in/unheld_def_line.asn",
    "blast_formatter/in/unheld_held_def_line.asn",
    "blast_formatter/in/self_hit_bdl_def_line.asn",
    "blast_formatter/in/bl2_bdl_def_line.asn",
    "blast_formatter/in/unheld_held_sorted_def_line.asn",
    "blast_formatter/in/self_hit_lcl_gnl_def_line.asn",
    "blast_formatter/in/self_hit_gnl_lcl_def_line.asn",
    "blast_formatter/in/bl2_gnl_bdl_def_line.asn",
    "blast_formatter/in/tx_self_hit_def_line.asn",
    "blast_formatter/in/tx_self_hit_lcl_gnl_def_line.asn",
    "blast_formatter/in/bx_minus_self_hit_def_line.asn",
    "blast_formatter/in/bx_plus_self_hit_def_line.asn",
    "blast_formatter/in/bl2_o1a_bits_def_line.asn",
    "blast_formatter/in/bl2_o1a_noid_def_line.asn",
    "blast_formatter/in/bl2_o1a_ok_def_line.asn",
    "blast_formatter/in/bl2_o1b_ok_def_line.asn",
    "blast_formatter/in/bl2_o1b_def_line.asn",
    "blast_formatter/in/bl2_o1c_ok_def_line.asn",
    "blast_formatter/in/bl2_o1c_def_line.asn",
    "blast_formatter/in/bl2_o1c_nb_def_line.asn",
    "blast_formatter/in/bl2_o1c_nbs_def_line.asn",
    "blast_formatter/in/d63r3_b_oth.asn",
    "blast_formatter/in/d63r3_c_s2.asn",
    "blast_formatter/in/d63r3_u_tn.asn",
    "blast_formatter/in/d63r3_q_cut.asn",
    "blast_formatter/in/d63r3_sc_aa.asn",
    "blast_formatter/in/d63r5_d_past.asn",
    "blast_formatter/in/d63r5_d_pasts.asn",
    "blast_formatter/in/d63r5_d_ins.asn",
    "blast_formatter/in/pig_bn2_def_line.asn",
    "blast_formatter/in/d63mid_x1xy_def_line.asn",
    "blast_formatter/in/d63mid_x1xy_ok_def_line.asn",
];

/// The archives with a subnormal real (`{ 145968789957799, 10, -330 }`), which the reader makes
/// `DBL_MIN` as NCBI's does: written back, it is `{ 22250738585072, 10, -321 }`, as NCBI BLAST+
/// 2.17.0's `-outfmt 11` writes it (row `real_subnormal_11` of `blast_formatter/cases.tsv`). NCBI
/// wrote the value for the unset SEG locut of row `refused_filter_seg_abc_11`.
const CLAMPED: [&str; 2] = [
    "blast_formatter/in/real_subnormal.asn",
    "blast_formatter/ncbi/refused_filter_seg_abc_11.out",
];

/// The archives with raw line feeds in a string (`data str "a` LF LF `b"`: NCBI BLAST+ 2.17.0's
/// `-outfmt 11` writes a UTF8String of an XML archive as it is; rows `d65_bm2_11`, `d65_bctrl2_11`
/// of `blast_formatter/cases.tsv`). The reader joins a string's lines as NCBI's `ReadStringValue`
/// does, so their values written back are their bytes without those line feeds (`unwrapped`).
const JOINED: [&str; 2] = [
    "blast_formatter/ncbi/d65_bm2_11.out",
    "blast_formatter/ncbi/d65_bctrl2_11.out",
];

/// Whether a fixture holds a placeholder that its test replaces by a path (`@CWD@`, `{db_dir}`: an
/// upper-case name between `@`, a lower-case one between braces).
fn has_placeholder(text: &[u8]) -> bool {
    let between = |open: u8, close: u8, letter: fn(&u8) -> bool| {
        text.iter().enumerate().any(|(at, &b)| {
            b == open
                && text[at + 1..]
                    .iter()
                    .position(|&b| b == close)
                    .is_some_and(|len| {
                        let name = &text[at + 1..at + 1 + len];
                        !name.is_empty() && name.iter().all(|b| *b == b'_' || letter(b))
                    })
        })
    };
    between(b'@', b'@', u8::is_ascii_uppercase) || between(b'{', b'}', u8::is_ascii_lowercase)
}

/// Whether the text holds an archive that its writer cut: either NCBI's object stream threw in
/// the middle of the archive (an element stated as `NULL` in a list of a PSSM query, the
/// `db.ptr.*` rows of line RG item D3c-3c) and the program wrote its error archive right after
/// the cut (so a second archive header follows a byte that is not a line break), or the output
/// device filled mid-archive (`db.device.*.half.11.out`, ending mid-object instead of `}`).
fn cut_by_its_writer(text: &[u8]) -> bool {
    const HEADER: &[u8] = b"Blast4-archive ::=";
    !text.trim_ascii_end().ends_with(b"}")
        || text
            .windows(HEADER.len())
            .enumerate()
            .any(|(at, window)| at > 0 && window == HEADER && text[at - 1] != b'\n')
}

/// The text without the line breaks inside its strings (a doubled quote toggles twice).
fn unwrapped(text: &[u8]) -> Vec<u8> {
    let mut inside = false;
    text.iter()
        .copied()
        .filter(|&b| {
            if b == b'"' {
                inside = !inside;
            }
            !(inside && b == b'\n')
        })
        .collect()
}

/// Every archive among LOSAT's fixtures (the files under `LOSAT/tests` that start with an archive
/// header: NCBI's `-outfmt 11` output and the files that LOSAT's tests freeze as NCBI's) is read
/// whole, object by object, and its values written back are its bytes. Left out: the malformed
/// archives of rpsbproc's tests (`fixtures/rpsbproc/arch/bad`) and of blast_formatter's (`BROKEN`),
/// rpsbproc's copies edited by hand (`EDITED`), the archives with a subnormal real (`CLAMPED`,
/// whose rows freeze NCBI's writing of it), the `.merged` files of `archive_replaced` (a run's
/// stdout and stderr in one file, with NCBI's messages inside the archive's text), and the archives
/// that their writer cut (`cut_by_its_writer`), whose cut object (the first or a later archive in
/// a multi-archive output) must end with the reader's error. The archives with raw line feeds in a
/// string (`JOINED`) are written back as their bytes with those strings' lines joined. An archive
/// whose paths the tests replaced by a placeholder (`has_placeholder`) is compared without the line
/// breaks inside its strings: NCBI broke those lines where the real path put them.
#[test]
fn every_archive_of_the_fixtures_is_written_back_as_read() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let bad = tests.join("fixtures/rpsbproc/arch/bad");
    let rps_root = tests.join("fixtures/rpsbproc/root");
    let mut todo = vec![tests];
    let (mut files, mut objects, mut cut) = (0, 0, 0);
    let mut failures = Vec::new();
    while let Some(dir) = todo.pop() {
        for entry in std::fs::read_dir(&dir).expect("a directory") {
            let path = entry.expect("a directory entry").path();
            if path.is_dir() {
                if path != bad && path != rps_root {
                    todo.push(path);
                }
                continue;
            }
            if path
                .extension()
                .is_some_and(|ext| ext == "rs" || ext == "merged")
            {
                continue;
            }
            if EDITED
                .iter()
                .chain(&BROKEN)
                .chain(&CLAMPED)
                .any(|name| path.ends_with(name))
            {
                continue;
            }
            let text = std::fs::read(&path).expect("a file");
            if !text.starts_with(b"Blast4-archive ::=") {
                continue;
            }
            if cut_by_its_writer(&text) {
                let mut stream = text_stream(&text[..], b"", Names::BLAST_ARCHIVE);
                let mut failed = false;
                while !stream.end_of_data() {
                    if stream.read_object(named::BLAST4_ARCHIVE).0.is_err() {
                        failed = true;
                        break;
                    }
                }
                if !failed {
                    failures.push(format!("{}: a cut archive read whole", path.display()));
                }
                cut += 1;
                continue;
            }
            files += 1;
            let mut stream = text_stream(&text[..], b"", Names::BLAST_ARCHIVE);
            let mut out = Vec::new();
            let mut error = None;
            while !stream.end_of_data() {
                let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
                if !posts.is_empty() {
                    error = Some(format!("messages {posts:?}"));
                }
                match value {
                    Ok(value) => {
                        let mut enc = AsnTextEncoder::new(&mut out);
                        write_document(&mut enc, named::BLAST4_ARCHIVE, &value);
                        assert_eq!(enc.error(), None);
                        objects += 1;
                    }
                    Err(e) => {
                        error = Some(format!("{e:?}"));
                        break;
                    }
                }
            }
            let text = if JOINED.iter().any(|name| path.ends_with(name)) {
                unwrapped(&text)
            } else {
                text
            };
            let placeholder = has_placeholder(&text);
            // Device-limit fixtures cut at the final byte (`db.device.*.last.11.out`) lack only
            // the trailing line break after `}`: the archive itself reads whole and writes back
            // equal up to that final `\n`.
            let cut_last_lf =
                !text.ends_with(b"\n") && out.strip_suffix(b"\n") == Some(text.as_slice());
            if error.is_none()
                && out != text
                && !cut_last_lf
                && (!placeholder || unwrapped(&out) != unwrapped(&text))
            {
                let at = out
                    .iter()
                    .zip(&text)
                    .position(|(a, b)| a != b)
                    .unwrap_or(out.len().min(text.len()));
                let around = |bytes: &[u8]| {
                    String::from_utf8_lossy(
                        &bytes[at.saturating_sub(40)..(at + 40).min(bytes.len())],
                    )
                    .into_owned()
                };
                error = Some(format!(
                    "written otherwise from byte {at}: {:?} / {:?}",
                    around(&text),
                    around(&out)
                ));
            }
            if let Some(error) = error {
                failures.push(format!("{}: {error}", path.display()));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {files} archives: {:#?}",
        failures.len(),
        &failures[..failures.len().min(10)]
    );
    assert!(
        files >= 10 && objects >= files && cut >= 10,
        "{files} archives, {objects} objects, {cut} cut"
    );
}

/// How the objects of an archive text end.
#[derive(Debug, PartialEq)]
enum End {
    /// `EndOfData`: blast_formatter ends with 0.
    Data,
    /// The reader's `CEofException`, which blast_formatter's `CATCH_ALL` ends without a message
    /// and with 0.
    Eof,
    /// The reader's `CSerialException`: "Invalid input format for BLAST Archive.", 1.
    Serial,
}

/// The archive objects read of `bytes` (ASN.1 text, ASN.1 binary or XML) and how they end;
/// `Err(Encoding::Other)` when `CFormatGuess` does not recognize any of the three.
fn outcome(bytes: &[u8]) -> Result<(usize, End), Encoding> {
    let guessed = guess_encoding(bytes);
    let mut reader = match guessed.encoding {
        Ok(Encoding::Text) => {
            ArchiveReader::new(guessed.into_text(Names::BLAST_ARCHIVE, archive_classes()))
        }
        Ok(Encoding::Binary) => {
            ArchiveReader::binary(guessed.into_binary(Names::BLAST_ARCHIVE, archive_classes()))
        }
        Ok(Encoding::Xml) => ArchiveReader::xml(guessed.into_xml(
            XmlStyle::Asn,
            Names::BLAST_ARCHIVE,
            archive_classes(),
        )),
        Ok(other) => return Err(other),
        Err(stop) => panic!("{stop:?}"),
    };
    let mut count = 0;
    while let Some((archive, _)) = reader.next_archive() {
        match archive {
            Ok(_) => count += 1,
            Err(ReadError::Eof) => return Ok((count, End::Eof)),
            Err(ReadError::Serial(_)) => return Ok((count, End::Serial)),
            Err(other) => panic!("{other:?}"),
        }
    }
    Ok((count, End::Data))
}

/// The inputs of NCBI's probes, made from one archive (`blastn -outfmt 11` of three queries,
/// `blastn_multi.asn`), the same archive as binary ASN.1 and XML, and a batch of three
/// archives (`blastn_batch.asn`): the archives LOSAT reads before the end of the data or an
/// error, and the error, are the archives NCBI formatted and the code it ended with.
#[test]
fn the_objects_of_a_stream_end_as_ncbis_did() {
    let text = fixture("blastn_multi.asn");
    let batch = fixture("blastn_batch.asn");
    let binary = fixture("blastn_multi.bin");
    let xml = fixture("blastn_multi.xml");
    let with = |before: &[u8], after: &[u8]| [before, &text[..], after].concat();
    let crlf: Vec<u8> = text
        .iter()
        .flat_map(|&c| if c == b'\n' { vec![b'\r', c] } else { vec![c] })
        .collect();
    use End::{Data, Eof, Serial};
    let cases: Vec<(&str, Vec<u8>, Result<(usize, End), Encoding>)> = vec![
        // 0, the archives formatted (P3.087, 089-092, 096-097, 115-116).
        ("text", text.clone(), Ok((1, Data))),
        ("CRLF", crlf, Ok((1, Data))),
        ("leading white space", with(b"\n\n  ", b""), Ok((1, Data))),
        (
            "a comment before",
            with(b"-- comment\n", b""),
            Ok((1, Data)),
        ),
        (
            "trailing white space",
            with(b"", b"\n\n  \n"),
            Ok((1, Data)),
        ),
        ("twice", with(b"", &text[..]), Ok((2, Data))),
        ("no last newline", text[..12628].to_vec(), Ok((1, Data))),
        ("batch cut after 1", batch[..9366].to_vec(), Ok((1, Data))),
        ("batch cut after 2", batch[..11323].to_vec(), Ok((2, Data))),
        // 0 after the archive, no message: a line "junk" is a header cut short (P3.088).
        ("junk after", with(b"", b"junk\n"), Ok((1, Eof))),
        // 1 after the archives read before the error (P3.090, 117-118).
        ("NUL after", with(b"", b"\0"), Ok((1, Serial))),
        ("batch cut in 2", batch[..10344].to_vec(), Ok((1, Serial))),
        ("batch cut in 3", batch[..13187].to_vec(), Ok((2, Serial))),
        // 1, nothing formatted (P3.093, 098-104, 121).
        ("first 20 bytes", text[..20].to_vec(), Ok((0, Serial))),
        ("cut in the request", text[..1800].to_vec(), Ok((0, Serial))),
        (
            "cut before the results",
            text[..3601].to_vec(),
            Ok((0, Serial)),
        ),
        ("cut in the results", text[..8115].to_vec(), Ok((0, Serial))),
        ("no last 2 bytes", text[..12627].to_vec(), Ok((0, Serial))),
        ("no last 10 bytes", text[..12619].to_vec(), Ok((0, Serial))),
        ("Seq-entry", fixture("bad/other_type"), Ok((0, Serial))),
        ("search strategy", fixture("bad/strategy"), Ok((0, Serial))),
        // 1, nothing formatted: the guess is no text (P3.077-086, 099).
        ("first byte", text[..1].to_vec(), Err(Encoding::Other)),
        ("empty", fixture("bad/empty"), Err(Encoding::Other)),
        ("newline", fixture("bad/newline"), Err(Encoding::Other)),
        ("spaces", fixture("bad/spaces"), Err(Encoding::Other)),
        ("hello world", fixture("bad/garbage"), Err(Encoding::Other)),
        ("JSON", fixture("bad/json"), Err(Encoding::Other)),
        ("bytes 0-255", fixture("bad/binjunk"), Err(Encoding::Other)),
        ("gzip", fixture("bad/gzip"), Err(Encoding::Other)),
        // UTF-8 BOM before text ASN.1: CFormatGuess answers BinaryASN, whose reader stops at 0xef
        // with CSerialException -> "Invalid input format for BLAST Archive." (P3.085).
        ("UTF-8 BOM", with(b"\xef\xbb\xbf", b""), Ok((0, Serial))),
        // Binary ASN.1 archives (P3.001-015, P3.102-104, P7.001-032); NCBI's exit status: 0 when
        // whole, 1 (`Serial`) when cut at 50 %, 90 % or missing the last 2 bytes and after the
        // archive with trailing 00 00, 0 without a message (`Eof`) when missing only the last
        // byte or with a stray 0x30 after.
        ("binary", binary.clone(), Ok((1, Data))),
        (
            "binary twice",
            [&binary[..], &binary[..]].concat(),
            Ok((2, Data)),
        ),
        (
            "binary cut at 50 %",
            binary[..2461].to_vec(),
            Ok((0, Serial)),
        ),
        (
            "binary cut at 90 %",
            binary[..4429].to_vec(),
            Ok((0, Serial)),
        ),
        (
            "binary no last 2 bytes",
            binary[..4920].to_vec(),
            Ok((0, Serial)),
        ),
        ("binary no last byte", binary[..4921].to_vec(), Ok((0, Eof))),
        (
            "binary twice no last byte",
            [&binary[..], &binary[..4921]].concat(),
            Ok((1, Eof)),
        ),
        (
            "binary stray 0x30 after",
            [&binary[..], &[0x30]].concat(),
            Ok((1, Eof)),
        ),
        (
            "binary two NULs after",
            [&binary[..], &[0x00, 0x00]].concat(),
            Ok((1, Serial)),
        ),
        // XML archives (P3.001-015, P3.092, P3.105-107); NCBI's exit status: 0 when whole or
        // without the trailing newline, 1 (`Serial`) when cut at 50 % or without the last 20
        // bytes and after the archive with `<junk/>`.
        ("XML", xml.clone(), Ok((1, Data))),
        ("XML twice", [&xml[..], &xml[..]].concat(), Ok((2, Data))),
        ("XML cut at 50 %", xml[..25305].to_vec(), Ok((0, Serial))),
        ("XML no last byte", xml[..50610].to_vec(), Ok((1, Data))),
        (
            "XML no last 20 bytes",
            xml[..50591].to_vec(),
            Ok((0, Serial)),
        ),
        (
            "XML element after",
            [&xml[..], b"<junk/>"].concat(),
            Ok((1, Serial)),
        ),
    ];
    for (name, bytes, expected) in cases {
        assert_eq!(outcome(&bytes), expected, "{name}");
    }
}

/// Binary and XML archives read back through `ObjectStream::binary` and `ObjectStream::xml_with`
/// produce the exact ASN.1 text of their text twins (single object and multi-object batches).
#[test]
fn binary_and_xml_archives_match_their_text_twins() {
    use crate::report::serial::asn_input::Input;
    use crate::report::serial::asn_types::read::ObjectStream;

    fn drain_to_text<I: Input>(stream: &mut ObjectStream<I>) -> Vec<u8> {
        let mut out = Vec::new();
        while !stream.end_of_data() {
            let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
            assert!(posts.is_empty(), "{posts:?}");
            let value = value.expect("archive object");
            let mut enc = AsnTextEncoder::new(&mut out);
            write_document(&mut enc, named::BLAST4_ARCHIVE, &value);
            assert_eq!(enc.error(), None);
        }
        out
    }

    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let read_to_text = |bytes: &[u8]| -> Vec<u8> {
        let guessed = guess_encoding(bytes);
        match guessed.encoding {
            Ok(Encoding::Binary) => {
                drain_to_text(&mut guessed.into_binary(Names::BLAST_ARCHIVE, NoClasses))
            }
            Ok(Encoding::Xml) => {
                drain_to_text(&mut guessed.into_xml(XmlStyle::Asn, Names::BLAST_ARCHIVE, NoClasses))
            }
            other => panic!("expected binary or XML, got {other:?}"),
        }
    };
    let groups: &[(&str, &[&str])] = &[
        (
            "fixtures/archive_read/blastn_multi.asn",
            &[
                "fixtures/archive_read/blastn_multi.bin",
                "fixtures/archive_read/blastn_multi.xml",
            ],
        ),
        (
            "fixtures/outfmt11/bad_sub.out",
            &[
                "fixtures/outfmt11/bad_sub_bin.out",
                "fixtures/outfmt11/bad_sub_xml.out",
            ],
        ),
        (
            "fixtures/outfmt11/batches_sub.out",
            &["fixtures/outfmt11/batches_sub_bin.out"],
        ),
        (
            "fixtures/outfmt11/bp_batches_sub.out",
            &["fixtures/outfmt11/bp_batches_sub_bin.out"],
        ),
        (
            "fixtures/outfmt11/tbx_batches_sub.out",
            &["fixtures/outfmt11/tbx_batches_sub_bin.out"],
        ),
    ];
    for &(text, encoded_list) in groups {
        let expected = std::fs::read(tests.join(text)).unwrap();
        for &encoded in encoded_list {
            let actual = read_to_text(&std::fs::read(tests.join(encoded)).unwrap());
            assert_eq!(actual, expected, "{encoded} vs {text}");
        }
    }
}

/// NCBI's pointer forms in an archive, one element added to `blastn_subject_mixnh.asn` (NCBI
/// 2.17.0's blast_formatter, outfmt 8, line RG item F3, agent C8, 2026-11-24): a value of another
/// class where an element of the algorithm options, the alignments or the messages belongs
/// (`:Object-id`, a class NCBI does not have, `:Seq-entry`) and `@0` end with "Invalid input
/// format for BLAST Archive." and exit status 1 before anything is formatted, the reader's
/// `CSerialException` (`Names::BLAST_ARCHIVE`); a value stated with its own class is read as without
/// it (NCBI's output equal to the archive's); an element stated as `NULL` there is NCBI's
/// null-pointer report with the addresses of its stack, exit status 255: refused
/// (`Stop::NullElement`), before the messages are posted.
#[test]
fn the_pointer_forms_of_an_archive_end_as_ncbis_did() {
    let text = String::from_utf8(fixture("blastn_subject_mixnh.asn")).unwrap();
    let (options, alignments, end) = (
        "      algorithm-options {\n        {\n",
        "    alignments {\n      {\n",
        "  }\n}\n",
    );
    assert!(text.contains(options) && text.contains(alignments) && text.ends_with(end));
    let option = |element: &str| {
        let added = format!("      algorithm-options {{\n        {element},\n        {{\n");
        text.replacen(options, &added, 1)
    };
    let alignment = |element: &str| {
        let added = format!("    alignments {{\n      {element},\n      {{\n");
        text.replacen(alignments, &added, 1)
    };
    let message = |element: &str| {
        let body = &text[..text.len() - end.len()];
        format!("{body}  }},\n  messages {{\n    {element}\n  }}\n}}\n")
    };
    let entry = ":Seq-entry seq { id { local str \"x\" }, inst { repr raw, mol na, length 1 } }";
    for (name, archive) in [
        ("option of another class", option(":Object-id id 5")),
        ("option of no class", option(":No-such-type { }")),
        ("option @0", option("@0")),
        ("alignment of another class", alignment(":Object-id id 5")),
        ("alignment as a Seq-entry", alignment(entry)),
        ("message of another class", message(":Object-id id 5")),
    ] {
        assert_eq!(outcome(archive.as_bytes()), Ok((0, End::Serial)), "{name}");
    }
    let own = option(":Blast4-parameter { name \"MaskAtHash\", value boolean TRUE }");
    assert_eq!(outcome(own.as_bytes()), Ok((1, End::Data)));
    for (name, archive) in [
        ("option", option("NULL")),
        ("alignment", alignment("NULL")),
        ("message", message("NULL")),
    ] {
        let (archives, error) = archives(archive.as_bytes());
        assert_eq!(error, None, "{name}");
        assert_eq!(archives.len(), 1, "{name}");
        assert!(archives[0].messages.is_empty(), "{name}");
        assert!(
            matches!(archives[0].search, Err(Stop::NullElement)),
            "{name}"
        );
    }
}

/// `GetSeqAlignSets`: the alignments of each query, cut where the id of the first row changes;
/// a query without alignments before the run of the next one gets none (here the queries
/// without hits, and NCBI's own form when a query between two others has none).
#[test]
fn the_alignments_are_grouped_by_query() {
    let cases: Vec<(&str, Vec<Vec<Range<usize>>>)> = vec![
        ("rpsblast_mixnh.asn", vec![vec![0..0, 0..5]]),
        ("rpstblastn_mixnh.asn", vec![vec![0..4, 4..14]]),
        ("blastn_subject_mixnh.asn", vec![vec![0..0, 0..7, 7..8]]),
        ("blastn_multi.asn", vec![vec![0..7, 7..7, 7..8]]),
        ("blastn_lcase.asn", vec![vec![0..7, 7..7, 7..8]]),
        ("blastx_strand_plus.asn", vec![vec![0..0]]),
        ("blastn_batch.asn", vec![vec![0..7], vec![0..0], vec![0..1]]),
        (
            "warnings_batch.asn",
            vec![vec![0..1], vec![0..0], vec![0..1]],
        ),
        ("psiblast_it3.asn", vec![vec![0..4], vec![0..4]]),
        ("psiblast_in_pssm.asn", vec![vec![0..4]]),
    ];
    for (name, expected) in cases {
        let archives = read_fixture(name);
        let sets: Vec<_> = archives
            .iter()
            .map(|archive| {
                let search = search_of(archive);
                search.results.alignment_sets(&search.request.queries)
            })
            .collect();
        assert_eq!(
            sets,
            expected.into_iter().map(Ok::<_, Stop>).collect::<Vec<_>>(),
            "{name}"
        );
    }
    // Queries as a list of locations (`blastn -parse_deflines`; LOSAT's fixture of NCBI's
    // output): the id of each location.
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/db_search/db.pd.blastn.nl.loc.11.out");
    let (archives, error) = archives(&std::fs::read(path).expect("the fixture"));
    assert_eq!(error, None);
    let request = &search_of(&archives[0]).request;
    assert!(matches!(request.queries, Queries::SeqLocList(_)));
    assert_eq!(request.queries.num_queries(), 4);
    let ids: Vec<_> = request
        .queries
        .query_ids()
        .expect("ids")
        .into_iter()
        .map(|id| id.map(label))
        .collect();
    assert_eq!(
        ids,
        [
            "gi|42",
            "ref|NC_000913.3|",
            "emb|X12345.1|N3",
            "tpg|BK000004.1|"
        ]
        .map(|id| Some(id.to_string()))
    );
    let sets: Vec<_> = archives
        .iter()
        .map(|archive| {
            let search = search_of(archive);
            search.results.alignment_sets(&search.request.queries)
        })
        .collect();
    assert_eq!(
        sets,
        vec![Ok::<_, Stop>(vec![0..2, 2..3, 3..3, 3..3]), Ok(vec![0..0])]
    );
}

/// The request as stored: the program and service, the queries (their Bioseqs, ids,
/// titles, deflines, molecule, length and data), the subject sequences or database, and the
/// parameters in the order of the file.
#[test]
fn the_request_is_read_as_stored() {
    let archives = read_fixture("blastn_subject_mixnh.asn");
    let request = &search_of(&archives[0]).request;
    assert_eq!(
        (request.program.as_slice(), request.service.as_slice()),
        (&b"blastn"[..], &b"megablast"[..])
    );
    assert!(!request.db_is_protein());
    assert_eq!(request.query_is_translated(), Ok(false));
    assert!(matches!(request.queries, Queries::BioseqSet(_)));
    assert_eq!(request.queries.num_queries(), 3);
    let queries = request.queries.bioseqs();
    assert_eq!(queries.len(), 3);
    let first = queries[0];
    assert_eq!(first.best_id().map(label).as_deref(), Some("lcl|Query_1"));
    assert_eq!(first.title(), Some(&b"nh1 random query without hits"[..]));
    assert_eq!(
        first.fasta_defline(),
        Some(&b">nh1 random query without hits"[..])
    );
    assert_eq!((first.molecule(), first.length()), (4, Some(300)));
    assert_eq!(
        first.seq_data().map(|data| data.choice().0),
        Some("ncbi2na")
    );
    assert_eq!(queries[1].length(), Some(600));
    assert_eq!(
        queries[1].fasta_defline(),
        Some(&b">mq1 query matching several subjects"[..])
    );
    let subjects = request.subject.bioseqs();
    assert_eq!(subjects.len(), 9);
    assert_eq!(
        subjects[0].best_id().map(label).as_deref(),
        Some("lcl|Subject_1")
    );
    assert_eq!(subjects[0].length(), Some(700));
    let params: Vec<_> = request
        .params()
        .iter()
        .map(|param| (param.set, String::from_utf8_lossy(&param.name).into_owned()))
        .collect();
    let algorithm = |name: &str| (ParamSet::Algorithm, name.to_string());
    assert_eq!(
        params,
        [
            algorithm("EvalueThreshold"),
            algorithm("MaskAtHash"),
            algorithm("UngappedMode"),
            algorithm("HitlistSize"),
            algorithm("EffectiveSearchSpace"),
            (ParamSet::Program, "LCaseMask".to_string()),
        ]
    );
    assert_eq!(hitlist(request), Ok(500));

    // The database of a search, as stored, and the residue type `x_SetDatabase` gives it.
    for (name, program, protein, translated) in [
        ("rpsblast_mixnh.asn", "blastp", true, false),
        ("rpstblastn_mixnh.asn", "tblastn", true, true),
        ("blastx_strand_plus.asn", "blastx", true, true),
        ("blastn_multi.asn", "blastn", false, false),
    ] {
        let archives = read_fixture(name);
        let request = &search_of(&archives[0]).request;
        assert_eq!(request.program, program.as_bytes(), "{name}");
        assert_eq!(request.db_is_protein(), protein, "{name}");
        assert_eq!(request.query_is_translated(), Ok(translated), "{name}");
        let db: &[u8] = if name.starts_with("rps") {
            b"db/rps_mini"
        } else if name.starts_with("blastx") {
            b"db/bx"
        } else {
            b"db/bn"
        };
        assert!(
            matches!(&request.subject, Subject::Database(stored) if stored == db),
            "{name}"
        );
    }
}

/// psiblast's archives (`psiblast -num_iterations 3 -outfmt 11`: one object per iteration, the
/// first with the query's Bioseq-set, the next with the PSSM of the iteration before; `psiblast
/// -in_pssm`): the PSSM's query is the one query.
#[test]
fn the_psiblast_archives_are_read() {
    let iterations = read_fixture("psiblast_it3.asn");
    assert_eq!(iterations.len(), 2);
    for (archive, pssm) in iterations.iter().zip([false, true]) {
        let request = &search_of(archive).request;
        assert_eq!(
            (request.program.as_slice(), request.service.as_slice()),
            (&b"blastp"[..], &b"psi"[..])
        );
        assert_eq!(request.query_is_translated(), Ok(false));
        assert!(request.db_is_protein());
        assert!(matches!(&request.subject, Subject::Database(db) if db == b"pdb"));
        assert_eq!(request.queries.pssm().is_some(), pssm);
        assert_eq!(request.queries.num_queries(), 1);
        assert_eq!(
            query_ids(request),
            Ok(vec![Some("lcl|Query_1".to_string())])
        );
    }
    let archives = read_fixture("psiblast_in_pssm.asn");
    let search = search_of(&archives[0]);
    let queries = &search.request.queries;
    assert_eq!(
        queries.pssm().map(|pssm| pssm
            .field(member::pssmwithparameters::PSSM)
            .field(member::pssm::NUMCOLUMNS)
            .int()),
        Some(30)
    );
    let bioseqs = queries.bioseqs();
    assert_eq!(bioseqs.len(), 1);
    assert_eq!(bioseqs[0].title(), Some(&b"q1 small query"[..]));
    assert_eq!(bioseqs[0].fasta_defline(), None);
    assert_eq!((bioseqs[0].molecule(), bioseqs[0].length()), (3, Some(30)));
    assert_eq!(
        bioseqs[0].seq_data().map(|data| data.choice().0),
        Some("ncbistdaa")
    );
    let masks = search
        .results
        .masks(queries.num_queries(), queries.query_ids().unwrap(), || {
            search.request.query_is_translated()
        });
    assert_eq!(masks.map(|masks| ranges(&masks)), Ok(vec![vec![]]));
    assert_eq!(
        search.results.karlin_blocks().gapped,
        (real(267, -3), real(44614779411758, -15), real(14, -2))
    );
    assert_eq!(
        search.results.search_stats(&search.request.service),
        SearchStats {
            effective_search_space: 4671,
            length_adjustment: 3,
            matrix: None,
        }
    );
}

/// A synthetic search request with the options `options` (written after the subject).
fn request(queries: &str, subject: &str, options: &str) -> Request {
    let text = format!(
        "Blast4-request ::= {{ ident \"x\", body queue-search {{ program \"blastn\", \
         service \"plain\", queries {queries}, subject {subject}{options} }} }}"
    );
    Request::from_value(value(named::BLAST4_REQUEST, &text), true)
        .expect("a search")
        .expect("not an error request")
}

/// A search request without `ident` stops NCBI's archive reader (`GetCreatedBy`); an error
/// archive's request needs none.
#[test]
fn a_search_request_has_an_ident() {
    let text = "Blast4-request ::= { body queue-search { program \"blastn\", service \"plain\", \
                queries seq-loc-list { whole local str \"q\" }, subject database \"db\" } }";
    assert_eq!(
        Request::from_value(value(named::BLAST4_REQUEST, text), true)
            .map(|request| request.is_some()),
        Err(Stop::Unassigned {
            type_name: "Blast4-request",
            member: "ident",
        })
    );
    let error = "Blast4-request ::= { body get-request-info { request-id \"Error\" } }";
    assert!(matches!(
        Request::from_value(value(named::BLAST4_REQUEST, error), true),
        Ok(None)
    ));
}

/// The ids of the queries of a request (`x_ExtractQueryIds`), as FASTA labels.
fn query_ids(request: &Request) -> Result<Vec<Option<String>>, Stop> {
    Ok(request
        .queries
        .query_ids()?
        .into_iter()
        .map(|id| id.map(label))
        .collect())
}

/// The queries as each form gives them: a Bioseq-set's Bioseqs depth first (its number of
/// queries the entries at its top), a PSSM's query, the locations of a list; a PSSM without a
/// query stops NCBI (`GetQuery()` of an unset member). A subject list of locations is kept.
#[test]
fn the_queries_of_each_form_are_read() {
    let bioseq = |id: &str| {
        format!("seq {{ id {{ local str \"{id}\" }}, inst {{ repr raw, mol aa, length 1, seq-data ncbieaa \"A\" }} }}")
    };
    let nested = format!(
        "bioseq-set {{ seq-set {{ set {{ seq-set {{ {}, {} }} }}, {} }} }}",
        bioseq("a"),
        bioseq("b"),
        bioseq("c")
    );
    let set = request(&nested, "database \"db\"", "");
    assert_eq!(set.queries.num_queries(), 2);
    assert_eq!(
        query_ids(&set),
        Ok(["lcl|a", "lcl|b", "lcl|c"]
            .map(|id| Some(id.to_string()))
            .to_vec())
    );
    let pssm = request(
        &format!(
            "pssm {{ pssm {{ numRows 28, numColumns 1, query {} }} }}",
            bioseq("p")
        ),
        "database \"db\"",
        "",
    );
    assert_eq!(pssm.queries.num_queries(), 1);
    assert_eq!(query_ids(&pssm), Ok(vec![Some("lcl|p".to_string())]));
    assert!(pssm.queries.pssm().is_some());
    let no_query = request(
        "pssm { pssm { numRows 28, numColumns 1 } }",
        "database \"db\"",
        "",
    );
    let unassigned = Stop::Unassigned {
        type_name: "Pssm",
        member: "query",
    };
    assert_eq!(query_ids(&no_query), Err(unassigned.clone()));
    let results = Results::from_value(value(
        named::BLAST4_GET_SEARCH_RESULTS_REPLY,
        "Blast4-get-search-results-reply ::= { }",
    ));
    assert_eq!(results.alignment_sets(&no_query.queries), Err(unassigned));
    let locs = request(
        "seq-loc-list { int { from 0, to 9, id local str \"q\" }, null NULL }",
        "seq-loc-list { whole local str \"s\" }",
        "",
    );
    assert_eq!(locs.queries.num_queries(), 2);
    assert_eq!(query_ids(&locs), Ok(vec![Some("lcl|q".to_string()), None]));
    assert_eq!(locs.queries.seq_locs().count(), 2);
    assert!(matches!(&locs.subject, Subject::SeqLocList));
    assert!(locs.subject.bioseqs().is_empty());
    // A null query id is dereferenced only while a run of alignments is left.
    let align = "{ type partial, dim 2, segs denseg { numseg 1, ids { local str \"q\", \
                 local str \"s\" }, starts { 0, 0 }, lens { 5 } } }";
    let results = Results::from_value(value(
        named::BLAST4_GET_SEARCH_RESULTS_REPLY,
        &format!("Blast4-get-search-results-reply ::= {{ alignments {{ {align} }} }}"),
    ));
    assert_eq!(results.alignment_sets(&locs.queries), Ok(vec![0..1, 1..1]));
    // Two versions of a record are two queries.
    let gb = |version: &str| format!("genbank {{ accession \"ABC12345\"{version} }}");
    let versions = request(
        &format!(
            "seq-loc-list {{ whole {}, whole {} }}",
            gb(", version 1"),
            gb(", version 2")
        ),
        "database \"db\"",
        "",
    );
    let sets = |ids: &[String]| {
        let aligns: Vec<String> = (ids.iter())
            .map(|id| align.replace("local str \"q\"", id))
            .collect();
        let text = format!(
            "Blast4-get-search-results-reply ::= {{ alignments {{ {} }} }}",
            aligns.join(", ")
        );
        let results = Results::from_value(value(named::BLAST4_GET_SEARCH_RESULTS_REPLY, &text));
        results.alignment_sets(&versions.queries)
    };
    let (one, two) = (gb(", version 1"), gb(", version 2"));
    let both = [one.clone(), one.clone(), two.clone()];
    assert_eq!(sets(&both), Ok(vec![0..2, 2..3]));
    assert_eq!(sets(std::slice::from_ref(&two)), Ok(vec![0..0, 0..1]));
    // An id that matches both queries, a run in another order and a run of no query.
    let untold = Err(Stop::HitsOutOfOrder);
    assert_eq!(sets(&[gb("")]), untold);
    assert_eq!(sets(&[one.clone(), gb(""), two.clone()]), untold);
    assert_eq!(sets(&[two, one.clone()]), untold);
    assert_eq!(sets(&[one, "local str \"r\"".to_string()]), untold);
    let null_first = request(
        "seq-loc-list { null NULL, int { from 0, to 9, id local str \"q\" } }",
        "database \"db\"",
        "",
    );
    assert_eq!(
        results.alignment_sets(&null_first.queries),
        Err(Stop::NullPointer(
            "a null query id where NCBI groups the alignments by query"
        ))
    );
}

/// A request with one query location of each of the ids `ids`.
fn located(ids: &[&str]) -> Request {
    let locs: Vec<String> = ids.iter().map(|id| format!("whole {id}")).collect();
    let locs = format!("seq-loc-list {{ {} }}", locs.join(", "));
    request(&locs, "database \"db\"", "")
}

const A: &str = "local str \"a\"";
const B: &str = "local str \"b\"";
const C: &str = "local str \"c\"";

/// The hits are told where only one choice of queries keeps their order. Of two queries of one id
/// the archive does not hold the second's record.
#[test]
fn the_order_of_the_hits_tells_their_queries() {
    let sets = |queries: &[&str], hits: &[&str]| {
        let aligns: Vec<String> = (hits.iter())
            .map(|id| {
                format!(
                    "{{ type partial, dim 2, segs denseg {{ numseg 1, ids {{ {id}, \
                     local str \"s\" }}, starts {{ 0, 0 }}, lens {{ 5 }} }} }}"
                )
            })
            .collect();
        results(&format!("alignments {{ {} }}", aligns.join(", ")))
            .alignment_sets(&located(queries).queries)
    };
    let untold = Err(Stop::HitsOutOfOrder);
    for hits in [&[A, B, A][..], &[A, B], &[B], &[]] {
        assert_eq!(sets(&[A, B, A], hits), untold);
    }
    assert_eq!(sets(&[A, B, C], &[A, A, C]), Ok(vec![0..2, 2..2, 2..3]));
    assert_eq!(sets(&[A, B], &[]), Ok(vec![0..0, 0..0]));
    // A hit of no query, and hits in another order.
    assert_eq!(sets(&[A, B], &[A, C]), untold);
    assert_eq!(sets(&[A, B], &[A, B, A]), untold);
    // A looser id is of the one query that it matches; of two, the order can tell.
    let [bare, one, two] = ["", ", version 1", ", version 2"]
        .map(|version| format!("genbank {{ accession \"ABC12345\"{version} }}"));
    let (bare, one, two) = (bare.as_str(), one.as_str(), two.as_str());
    let hits = [A, bare, one, bare, B];
    assert_eq!(sets(&[A, one, B], &hits), Ok(vec![0..1, 1..4, 4..5]));
    assert_eq!(sets(&[one, two], &[one, bare]), untold);
    assert_eq!(sets(&[one, B, two], &[bare]), untold);
    assert_eq!(sets(&[one, B, two], &[B, bare]), Ok(vec![0..0, 0..1, 1..2]));
}

/// The masks of queries of one id, as the hits; a mask whose id no query has keeps its place.
#[test]
fn the_order_of_the_masks_tells_queries_of_one_id() {
    let masks = |queries: &[&str], ids: &[&str]| {
        let masks: Vec<String> = (ids.iter())
            .map(|id| {
                format!(
                    "{{ locations {{ packed-int {{ {{ from 1, to 2, id {id} }} }} }}, frame plus1 }}"
                )
            })
            .collect();
        let request = located(queries);
        let query_ids = request.queries.query_ids().unwrap();
        results(&format!("masks {{ {} }}", masks.join(", ")))
            .masks(queries.len(), query_ids, || Ok(true))
            .map(|masks| masks.iter().map(Vec::len).collect::<Vec<_>>())
    };
    let untold = Err(Stop::HitsOutOfOrder);
    assert_eq!(masks(&[A, B, A], &[A, A, B, A]), Ok(vec![2, 1, 1]));
    assert_eq!(masks(&[A, B, A], &[B, A]), Ok(vec![0, 1, 1]));
    assert_eq!(masks(&[A, B, A], &[A]), untold);
    assert_eq!(masks(&[A, A], &[A, A]), untold);
    assert_eq!(masks(&[A, B, A], &[A, C, A]), untold);
    assert_eq!(masks(&[A, A, B], &[C, B]), Ok(vec![1, 0, 1]));
    assert_eq!(masks(&[A, B, C], &[C, A]), Ok(vec![1, 0, 1]));
}

/// The hit list size of the options built for an archive's request.
fn hitlist(request: &Request) -> Result<i32, String> {
    archive_request(request)
        .map(|options| options.hitlist_size())
        .map_err(|e| String::from_utf8_lossy(e.get_msg()).into_owned())
}

/// `HitlistSize`: the last one of the algorithm and program options (the format options are
/// not read), else 500; `GetParamByName` the first of a list; another
/// type of value stops NCBI's option builder.
#[test]
fn the_hitlist_size_is_the_last_one_stored() {
    let locs = "seq-loc-list { int { from 0, to 9, id local str \"q\" } }";
    let db = "database \"db\"";
    assert_eq!(hitlist(&request(locs, db, "")), Ok(500));
    let options = ", algorithm-options { { name \"HitlistSize\", value integer 5 }, \
                   { name \"EvalueThreshold\", value cutoff e-value { 1, 10, 1 } }, \
                   { name \"HitlistSize\", value integer 6 } }, \
                   program-options { { name \"HitlistSize\", value integer 7 } }, \
                   format-options { { name \"HitlistSize\", value integer 9 } }";
    let stored = request(locs, db, options);
    assert_eq!(hitlist(&stored), Ok(7));
    // The format options reach the builder only where the service is psi, and only for the
    // program's adjustment: a PHI pattern there stops a PSI-BLAST request, and its hit list
    // size is still not read.
    let phi = ", program-options { { name \"HitlistSize\", value integer 7 } }, \
               format-options { { name \"HitlistSize\", value integer 9 }, \
               { name \"PHIPattern\", value string \"LLL\" } }";
    let blastp = |service: &str| {
        let text = format!(
            "Blast4-request ::= {{ ident \"x\", body queue-search {{ program \"blastp\", \
             service \"{service}\", queries {locs}, subject {db}{phi} }} }}"
        );
        Request::from_value(value(named::BLAST4_REQUEST, &text), true)
            .expect("a search")
            .expect("not an error request")
    };
    assert_eq!(hitlist(&blastp("plain")), Ok(7));
    assert_eq!(
        hitlist(&blastp("psi")),
        Err("Incorrect combination of option (PHIPattern) and program (blastp)".to_string())
    );
    let params: Vec<_> = stored
        .params()
        .iter()
        .map(|param| (param.set, param.value().choice().0))
        .collect();
    assert_eq!(
        params,
        [
            (ParamSet::Algorithm, "integer"),
            (ParamSet::Algorithm, "cutoff"),
            (ParamSet::Algorithm, "integer"),
            (ParamSet::Program, "integer"),
            (ParamSet::Format, "integer"),
        ]
    );
    let first = |set| {
        stored
            .param(set, b"HitlistSize")
            .map(|param| param.value().choice().1.int())
    };
    assert_eq!(
        (
            first(ParamSet::Algorithm),
            first(ParamSet::Program),
            first(ParamSet::Format)
        ),
        (Some(5), Some(7), Some(9))
    );
    let algorithm_only = ", algorithm-options { { name \"HitlistSize\", value integer 5 }, \
                          { name \"HitlistSize\", value integer 6 } }";
    assert_eq!(hitlist(&request(locs, db, algorithm_only)), Ok(6));
    let mistyped = ", algorithm-options { { name \"HitlistSize\", value string \"5\" } }";
    let error = archive_request(&request(locs, db, mistyped)).unwrap_err();
    assert_eq!(
        (error.site().file, error.site().line, error.kind()),
        (
            "src/algo/blast/api/blast_options_builder.cpp",
            541,
            "CRemoteBlastException::eServiceNotAvailable",
        )
    );
    assert_eq!(
        hitlist(&request(locs, db, mistyped)),
        Err("Internal: Error processing option [HitlistSize] type [12].".to_string())
    );
}

/// The masked ranges of each query as (id, from, to, frame).
fn ranges(masks: &[Vec<MaskRange<'_>>]) -> Vec<Vec<(String, i64, i64, i32)>> {
    masks
        .iter()
        .map(|ranges| {
            ranges
                .iter()
                .map(|range| (label(range.id), range.from, range.to, range.frame))
                .collect()
        })
        .collect()
}

/// The results of a synthetic reply whose members are `members`.
fn results(members: &str) -> Results {
    Results::from_value(value(
        named::BLAST4_GET_SEARCH_RESULTS_REPLY,
        &format!("Blast4-get-search-results-reply ::= {{ {members} }}"),
    ))
}

/// `GetMasks`: the masks of each query in order. A mask whose id is not the previous mask's
/// goes to the next query (so the masks of the first and third query of `blastn -lcase_masking`
/// go to the first and second, as NCBI gives them); the frames of a program that translates the
/// query are the masks' frames, else none.
#[test]
fn the_masks_are_taken_per_query() {
    let archives = read_fixture("blastn_lcase.asn");
    let search = search_of(&archives[0]);
    let masks = search
        .results
        .masks(
            search.request.queries.num_queries(),
            search.request.queries.query_ids().unwrap(),
            || search.request.query_is_translated(),
        )
        .expect("masks");
    let q = |id: &str, from: i64, to: i64, frame: i32| (format!("lcl|{id}"), from, to, frame);
    assert_eq!(
        ranges(&masks),
        vec![
            vec![q("Query_1", 10, 24, 0), q("Query_1", 588, 596, 0)],
            vec![],
            vec![
                q("Query_3", 10, 24, 0),
                q("Query_3", 92, 98, 0),
                q("Query_3", 288, 296, 0)
            ],
        ]
    );
    let archives = read_fixture("blastx_strand_plus.asn");
    let search = search_of(&archives[0]);
    let masks = search
        .results
        .masks(1, Vec::new(), || search.request.query_is_translated())
        .expect("masks");
    let masks = ranges(&masks);
    assert_eq!(masks.len(), 1);
    let ends: Vec<_> = [0, 12, 13, 25, 26, 36]
        .iter()
        .map(|&at| masks[0][at].clone())
        .collect();
    assert_eq!(masks[0].len(), 37);
    assert_eq!(
        ends,
        [
            q("Query_1", 39, 69, 1),
            q("Query_1", 4647, 4692, 1),
            q("Query_1", 343, 388, 2),
            q("Query_1", 4903, 4945, 2),
            q("Query_1", 164, 197, 3),
            q("Query_1", 3734, 3806, 3),
        ]
    );
    let archives = read_fixture("rpsblast_mixnh.asn");
    let search = search_of(&archives[0]);
    let masks = search
        .results
        .masks(2, Vec::new(), || panic!("asked without masks"));
    assert_eq!(masks.map(|masks| ranges(&masks)), Ok(vec![vec![], vec![]]));

    // Synthetic replies.
    let mask = |id: &str, frame: &str| {
        format!(
            "{{ locations {{ packed-int {{ {{ from 1, to 2, id local str \"{id}\" }} }} }}, \
             frame {frame} }}"
        )
    };
    let reply = |masks: &[String]| results(&format!("masks {{ {} }}", masks.join(", ")));
    let one = |id: &str, frame: i32| vec![(format!("lcl|{id}"), 1_i64, 2_i64, frame)];
    let abc = reply(&[mask("a", "plus1"), mask("b", "plus1"), mask("a", "plus1")]);
    assert_eq!(
        abc.masks(3, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Ok(vec![one("a", 0), one("b", 0), one("a", 0)])
    );
    assert_eq!(
        abc.masks(2, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Err(Stop::Undefined("a mask of a query after the last query"))
    );
    let minus = reply(&[
        mask("a", "minus1"),
        mask("a", "minus2"),
        mask("a", "minus3"),
    ]);
    assert_eq!(
        minus
            .masks(1, Vec::new(), || Ok(true))
            .map(|masks| ranges(&masks)),
        Ok(vec![[one("a", -1), one("a", -2), one("a", -3)].concat()])
    );
    let notset = reply(&[mask("a", "notset")]);
    assert_eq!(
        notset
            .masks(1, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Ok(vec![one("a", 0)])
    );
    assert_eq!(
        notset
            .masks(1, Vec::new(), || Ok(true))
            .map(|masks| ranges(&masks)),
        Err(Stop::Abort(
            "a mask frame other than plus1-minus3 of a translated query"
        ))
    );
    assert_eq!(
        notset
            .masks(1, Vec::new(), || Err(Stop::Abort("x")))
            .map(|masks| ranges(&masks)),
        Err(Stop::Abort("x"))
    );
    let int = results(
        "masks { { locations { int { from 1, to 2, id local str \"a\" } }, frame plus1 } }",
    );
    assert_eq!(
        int.masks(1, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Err(Stop::InvalidSelection {
            module: "NCBI-Seqloc",
            type_name: "Seq-loc",
            required: "packed-int",
            current: "int",
        })
    );
    let empty = results("masks { { locations { }, frame plus1 } }");
    assert_eq!(
        empty
            .masks(1, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Err(Stop::Undefined(
            "the first location of a mask without locations"
        ))
    );
    let null = results("masks { { locations { null NULL }, frame plus1 } }");
    assert_eq!(
        null.masks(1, Vec::new(), || Ok(false))
            .map(|masks| ranges(&masks)),
        Err(Stop::NullPointer("a mask whose first location has no id"))
    );
    let none = results("masks { }");
    assert_eq!(
        none.masks(1, Vec::new(), || panic!("asked without masks"))
            .map(|masks| ranges(&masks)),
        Ok(vec![vec![]])
    );
}

/// A REAL of ASN.1 text `{ mantissa, 10, exp }`.
fn real(mantissa: i64, exp: i32) -> f64 {
    real_of_parts(mantissa as f64, false, 10, exp).expect("base 10")
}

/// `GetResultSet`'s Karlin-Altschul parameters and search statistics.
#[test]
fn the_karlin_blocks_and_statistics_are_read() {
    let archives = read_fixture("rpsblast_mixnh.asn");
    let search = search_of(&archives[0]);
    assert_eq!(
        search.results.karlin_blocks(),
        KarlinBlocks {
            ungapped: (
                real(33214346218523, -14),
                real(14237250382963, -14),
                real(741982920340517, -15)
            ),
            gapped: (real(267, -3), real(4996776, -8), real(14, -2)),
        }
    );
    assert_eq!(
        search.results.search_stats(&search.request.service),
        SearchStats {
            effective_search_space: 14248,
            length_adjustment: 4,
            matrix: None,
        }
    );
    let archives = read_fixture("blastx_strand_plus.asn");
    let search = search_of(&archives[0]);
    assert_eq!(
        search.results.karlin_blocks(),
        KarlinBlocks {
            ungapped: (
                real(317605957635731, -15),
                real(133956144488482, -15),
                real(401214524497119, -15)
            ),
            gapped: (real(267, -3), real(41, -3), real(14, -2)),
        }
    );
    let stats = |name: &str| {
        let archives = read_fixture(name);
        let search = search_of(&archives[0]);
        let stats = search.results.search_stats(&search.request.service);
        (stats.effective_search_space, stats.length_adjustment)
    };
    assert_eq!(stats("blastx_strand_plus.asn"), (22502727, 67));
    assert_eq!(stats("blastn_lcase.asn"), (3102284, 14));
    assert_eq!(stats("rpstblastn_mixnh.asn"), (38532, 22));

    // The blocks in order until both kinds are found.
    let block = |n: i64, gapped: &str| {
        format!(
            "{{ lambda {{ {n}, 10, 0 }}, k {{ {}, 10, 0 }}, h {{ {}, 10, 0 }}, gapped {gapped} }}",
            n + 1,
            n + 2
        )
    };
    let blocks = results(&format!(
        "ka-blocks {{ {}, {}, {}, {} }}",
        block(1, "FALSE"),
        block(4, "FALSE"),
        block(7, "TRUE"),
        block(10, "FALSE")
    ));
    assert_eq!(
        blocks.karlin_blocks(),
        KarlinBlocks {
            ungapped: (4.0, 5.0, 6.0),
            gapped: (7.0, 8.0, 9.0),
        }
    );
    assert_eq!(results("").karlin_blocks(), KarlinBlocks::default());
    // Each text in turn, changed in place: the last one with a text gives its number (0 when the
    // rest is no number); the matrix of the rps services from the first one with "Matrix: ".
    let stats = results(
        "search-stats { \"Effective search space used: 7\", \
         \"Length adjustment: Effective search space used: 42\", \
         \"Matrix: Matrix: PAM30\", \"Matrix: BLOSUM62\" }",
    );
    let read = |service: &[u8]| stats.search_stats(service);
    let expected = |matrix: Option<&[u8]>| SearchStats {
        effective_search_space: 0,
        length_adjustment: 42,
        matrix: matrix.map(<[u8]>::to_vec),
    };
    assert_eq!(read(b"rpsblast"), expected(Some(&b"PAM30"[..])));
    assert_eq!(read(b"rpstblastn"), expected(Some(&b"PAM30"[..])));
    assert_eq!(read(b"plain"), expected(None));
    assert_eq!(
        results("").search_stats(b"rpsblast"),
        SearchStats::default()
    );
}

/// `LoadFromArchive`'s messages: each stored message with its code as the severity, "Unknown
/// Error Code: " before one whose code is no severity, none for an error without a message; an
/// error archive has no search, and a request of another kind stops `CImportStrategy`.
#[test]
fn the_stored_messages_are_read_by_their_code() {
    let archives = read_fixture("warnings_batch.asn");
    let messages: Vec<_> = archives.iter().map(|a| a.messages.clone()).collect();
    assert_eq!(
        messages,
        vec![
            vec![Message {
                severity: Severity::Warning,
                text: b"Warning: [blastn] Examining 5 or more matches is recommended".to_vec(),
            }],
            vec![],
            vec![],
        ]
    );
    let archives = read_fixture("error_nodb.asn");
    assert_eq!(archives.len(), 1);
    assert!(matches!(archives[0].search, Ok(None)));
    assert_eq!(
        archives[0].messages,
        vec![Message {
            severity: Severity::Error,
            text: concat!(
                "BLAST Database error: No alias or index file found for nucleotide database ",
                "[db/no_such_db] in search path [/dev/shm/rgff3/in::]. Please verify the ",
                "spelling of the BLAST database and its molecule type."
            )
            .as_bytes()
            .to_vec(),
        }]
    );

    // (`true`: the archive's NULL elements are looked for, as when the reader kept one.)
    let archive = |body: &str, messages: &str| {
        Archive::from_value(
            value(
                named::BLAST4_ARCHIVE,
                &format!(
                    "Blast4-archive ::= {{ request {{ body {body} }}, results {{ }}{messages} }}"
                ),
            ),
            true,
            SeqIdsRead::ANY,
        )
    };
    let error = "get-request-info { request-id \"Error\" }";
    let coded = archive(
        error,
        ", messages { { code 0, message \"i\" }, { code 1, message \"w\" }, \
         { code 2, message \"e\" }, { code 3, message \"c\" }, { code 4, message \"f\" }, \
         { code 5, message \"t\" }, { code 6, message \"u\" }, { code -1, message \"n\" }, \
         { code 2 } }",
    );
    let message = |severity, text: &str| Message {
        severity,
        text: text.as_bytes().to_vec(),
    };
    assert_eq!(
        coded.messages,
        vec![
            message(Severity::Info, "i"),
            message(Severity::Warning, "w"),
            message(Severity::Error, "e"),
            message(Severity::Critical, "c"),
            message(Severity::Fatal, "f"),
            message(Severity::Trace, "t"),
            message(Severity::Error, "Unknown Error Code: u"),
            message(Severity::Error, "Unknown Error Code: n"),
        ]
    );
    assert!(matches!(coded.search, Ok(None)));
    let no_body = (
        "src/algo/blast/api/search_strategy.cpp",
        72,
        "CBlastException::eInvalidArgument",
        "No body in CBlast4_request".to_string(),
    );
    for body in ["get-request-info { request-id \"x\" }", "get-matrices NULL"] {
        let other = archive(body, "");
        assert!(other.messages.is_empty());
        assert_eq!(exception(other.search.unwrap_err()), no_body, "{body}");
    }
}

/// `CSeq_loc::GetId()` of a location as a FASTA label.
fn loc_id(text: &str) -> Option<String> {
    let loc = value(named::SEQ_LOC, &format!("Seq-loc ::= {text}"));
    seq_loc_id(V::new(named::SEQ_LOC, &loc)).map(label)
}

/// `CSeq_loc::GetId()`: the one id of every part (`null` has none and agrees with any), none
/// when two differ, none for a `feat`.
#[test]
fn a_location_has_one_id_or_none() {
    let a = Some("lcl|a".to_string());
    let cases = [
        ("null NULL", None),
        ("whole local str \"a\"", a.clone()),
        ("empty local str \"a\"", a.clone()),
        ("int { from 0, to 1, id local str \"a\" }", a.clone()),
        ("pnt { point 3, id local str \"a\" }", a.clone()),
        ("packed-pnt { id local str \"a\", points { 1, 2 } }", a.clone()),
        (
            "packed-int { { from 0, to 1, id local str \"a\" }, { from 5, to 6, id local str \"a\" } }",
            a.clone(),
        ),
        (
            "packed-int { { from 0, to 1, id local str \"a\" }, { from 5, to 6, id local str \"b\" } }",
            None,
        ),
        (
            "mix { null NULL, int { from 0, to 1, id local str \"a\" }, mix { whole local str \"a\" } }",
            a.clone(),
        ),
        ("mix { whole local str \"a\", mix { whole local str \"b\" } }", None),
        ("equiv { whole local str \"a\", whole local str \"a\" }", a.clone()),
        ("bond { a { point 1, id local str \"a\" } }", a.clone()),
        (
            "bond { a { point 1, id local str \"a\" }, b { point 2, id local str \"b\" } }",
            None,
        ),
        ("feat local id 1", None),
        ("mix { whole gi 5, whole gi 5 }", Some("gi|5".to_string())),
    ];
    for (text, expected) in cases {
        assert_eq!(loc_id(text), expected, "{text}");
    }
}

/// `CSeq_align::GetSeq_id` of a row of an alignment as a FASTA label, or the place, class and
/// message of NCBI's exception.
fn align_id(segs: &str, row: usize) -> Result<String, (&'static str, u32, &'static str, String)> {
    let align = value(
        named::SEQ_ALIGN,
        &format!("Seq-align ::= {{ type partial, dim 2, segs {segs} }}"),
    );
    seq_align_id(V::new(named::SEQ_ALIGN, &align), row)
        .map(label)
        .map_err(exception)
}

/// `CSeq_align::GetSeq_id` of a row of each kind of segments, and NCBI's exceptions.
#[test]
fn an_alignment_row_has_the_id_of_its_segments() {
    let invalid = |file: &'static str, line: u32, class: &str| {
        Err((
            file,
            line,
            "CSeqalignException::eInvalidRowNumber",
            format!("{class}::GetSeq_id(): can not get seq-id for the row requested."),
        ))
    };
    let align_cpp = "src/objects/seq/../seqalign/Seq_align.cpp";
    let ok = |id: &str| Ok(format!("lcl|{id}"));
    let denseg = "denseg { numseg 1, ids { local str \"q\", local str \"s\" }, \
                  starts { 0, 0 }, lens { 5 } }";
    assert_eq!(align_id(denseg, 0), ok("q"));
    assert_eq!(align_id(denseg, 1), ok("s"));
    assert_eq!(
        align_id(denseg, 2),
        invalid(
            "src/objects/seq/../seqalign/Dense_seg.cpp",
            159,
            "CDense_seg"
        )
    );
    let dendiag = "dendiag { { ids { local str \"q\" }, starts { 0 }, len 5 }, \
                   { ids { local str \"q\", local str \"s\" }, starts { 0, 0 }, len 5 } }";
    assert_eq!(align_id(dendiag, 1), ok("s"));
    assert_eq!(align_id(dendiag, 2), invalid(align_cpp, 396, "CSeq_align"));
    let std_seg = "std { { loc { null NULL, int { from 0, to 4, id local str \"s\" } } }, \
               { loc { int { from 0, to 4, id local str \"q\" }, null NULL } } }";
    assert_eq!(align_id(std_seg, 0), ok("q"));
    assert_eq!(align_id(std_seg, 1), ok("s"));
    let std_ids = "std { { ids { local str \"x\", local str \"y\" }, \
                   loc { whole local str \"q\", whole local str \"s\" } } }";
    assert_eq!(align_id(std_ids, 1), ok("y"));
    let disc = "disc { { type partial, segs denseg { dim 1, numseg 1, ids { local str \"a\" }, \
                starts { 0 }, lens { 5 } } }, { type partial, segs denseg { numseg 1, \
                ids { local str \"b\", local str \"c\" }, starts { 0, 0 }, lens { 5 } } } }";
    assert_eq!(align_id(disc, 0), ok("a"));
    assert_eq!(align_id(disc, 1), ok("c"));
    assert_eq!(align_id(disc, 2), invalid(align_cpp, 396, "CSeq_align"));
    let sparse = "sparse { rows { { first-id local str \"m\", second-id local str \"r\", \
                  numseg 1, first-starts { 0 }, second-starts { 0 }, lens { 5 } } } }";
    assert_eq!(align_id(sparse, 0), ok("m"));
    assert_eq!(align_id(sparse, 1), ok("r"));
    assert_eq!(
        align_id(sparse, 2),
        invalid(
            "src/objects/seq/../seqalign/Sparse_seg.cpp",
            87,
            "CSparse_seg"
        )
    );
    let spliced = "spliced { product-id local str \"p\", genomic-id local str \"g\", \
                   product-type transcript, exons { } }";
    assert_eq!(align_id(spliced, 0), ok("p"));
    assert_eq!(align_id(spliced, 1), ok("g"));
    assert_eq!(align_id(spliced, 2), invalid(align_cpp, 396, "CSeq_align"));
    let packed = "packed { numseg 1, ids { local str \"q\", local str \"s\" }, \
                  starts { 0, 0 }, present '03'H, lens { 5 } }";
    assert_eq!(
        align_id(packed, 0),
        Err((
            align_cpp,
            391,
            "CSeqalignException::eUnsupported",
            "CSeq_align::GetSeq_id() currently does not handle this type of alignment.".to_string()
        ))
    );
}

/// A strategy's request needs no `ident` (`CImportStrategy` never asks for it); an error
/// archive's request is no search there (`No body in CBlast4_request`).
#[test]
fn a_strategy_request_needs_no_ident() {
    let text = "Blast4-request ::= { body queue-search { program \"blastn\", service \"plain\", \
                queries seq-loc-list { whole local str \"q\" }, subject database \"db\" } }";
    let request = Request::from_strategy(value(named::BLAST4_REQUEST, text)).unwrap();
    assert_eq!(&request.program[..], &b"blastn"[..]);
    let error = "Blast4-request ::= { body get-request-info { request-id \"Error\" } }";
    match Request::from_strategy(value(named::BLAST4_REQUEST, error)) {
        Err(Stop::Exception(e)) => assert_eq!(e.get_msg(), b"No body in CBlast4_request"),
        other => panic!("{other:?}"),
    }
}

/// A Dense-seg start of 2^31 or more, a subject's of 2^31 letters or more (line RG-D2 item ls):
/// LOSAT's archive holds its true INTEGER (Owner 2026-11-30 Q-LS-OUT=A), which the archive reader
/// reads (`Storage::Position`), the alignment reader takes and the writer writes back as read.
/// The same Dense-seg in a document other than a BLAST archive overflows NCBI's `TSignedSeqPos`,
/// as NCBI's reader does.
#[test]
fn a_dense_seg_start_past_int4_is_read_from_an_archive() {
    let text = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    let starts =
        |start: i64| format!("starts {{\n            0,\n            {start}\n          }}");
    assert!(text.contains(&starts(50)));
    for start in [
        i64::from(i32::MAX),
        1 << 31,
        (1 << 32) - 1,
        1 << 32,
        (1 << 33) + 5,
    ] {
        let edited = text.replacen(&starts(50), &starts(start), 1);
        let (read, error) = archives(edited.as_bytes());
        assert_eq!(error, None, "{start}");
        let aligns = search_of(&read[0]).results.alignments();
        let ds = read_set(&aligns[..1], false)[0]
            .pair_dense_seg()
            .unwrap_or_else(|stop| panic!("{start}: {stop:?}"));
        assert_eq!(ds.starts().collect::<Vec<_>>(), [0, start], "{start}");
        let mut stream = text_stream(edited.as_bytes(), b"", Names::BLAST_ARCHIVE);
        let mut out = Vec::new();
        while !stream.end_of_data() {
            let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
            assert!(posts.is_empty(), "{posts:?}");
            let mut enc = AsnTextEncoder::new(&mut out);
            write_document(&mut enc, named::BLAST4_ARCHIVE, &value.expect("an archive"));
            assert_eq!(enc.error(), None);
        }
        assert!(out == edited.as_bytes(), "{start}: written back as read");
    }
    let align = |start: i64| {
        format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ numseg 1, ids {{ local str \
             \"q\", local str \"s\" }}, starts {{ 0, {start} }}, lens {{ 5 }} }} }}"
        )
    };
    let read = |start: i64| read_document(align(start).as_bytes(), named::SEQ_ALIGN, Names::TEST).0;
    assert!(read(i64::from(i32::MAX)).is_ok());
    let overflow = format!("{:?}", read(1 << 31).expect_err("an Int4 overflow"));
    assert!(overflow.contains("overflow"), "{overflow}");
}

/// The starts of the Dense-seg of the first Seq-align of an archive's results, as the reader holds
/// them.
fn first_dense_seg_starts(archive: &Value) -> &Value {
    let align = V::new(named::BLAST4_ARCHIVE, archive)
        .get(member::blast4_archive::RESULTS)
        .and_then(|results| results.get(member::blast4_get_search_results_reply::ALIGNMENTS))
        .and_then(|set| set.item(0))
        .expect("a Seq-align");
    let (variant, segs) = align.field(member::seq_align::SEGS).choice();
    assert_eq!(variant, "denseg");
    segs.field(member::dense_seg::STARTS).value
}

/// A Dense-seg's starts in an archive are held as NCBI's storage holds them (`Value::Int4s`)
/// until a subject row's start past 2^31 - 1; from the list's first such start on, the list is
/// held as numbers (`Value::Ints`, `TypedReader::positions`). Every start keeps its value, the
/// starts before the first wide one (a gap's -1 among them) included, wherever that one is (index
/// 1 or 3 of a Dense-seg of two segments), read from text and from binary; `Int4`'s least,
/// -2^31, is a start, and a start below it, or a query row's start past 2^31 - 1, before or
/// after a wide one, is NCBI's overflow, on its line. The requests' read of the same archives
/// (`ArchiveReader::next_request`: the results read alone and not kept, a Dense-seg in them read
/// whole, `hooks::reads_its_value`) takes and refuses the same starts.
#[test]
fn a_dense_seg_starts_list_is_held_as_int4s_until_a_wide_subject_start() {
    let text = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    let list = |values: &[&str]| {
        let lines: Vec<String> = values.iter().map(|v| format!("            {v}")).collect();
        format!("{{\n{}\n          }}", lines.join(",\n"))
    };
    let starts_at = text
        .find(&format!("starts {}", list(&["0", "50"])))
        .expect("the first Dense-seg's starts");
    let two_segments = |starts: [i64; 4]| {
        let starts = starts.map(|start| start.to_string());
        let starts: Vec<&str> = starts.iter().map(String::as_str).collect();
        let mut edited = text.clone();
        for (old, new) in [
            ("numseg 1,".to_owned(), "numseg 2,".to_owned()),
            (
                format!("starts {}", list(&["0", "50"])),
                format!("starts {}", list(&starts)),
            ),
            (
                format!("lens {}", list(&["600"])),
                format!("lens {}", list(&["300", "300"])),
            ),
            (
                format!("strands {}", list(&["plus", "plus"])),
                format!("strands {}", list(&["plus"; 4])),
            ),
        ] {
            let at = edited.find(&old).expect("a member of the first Dense-seg");
            assert!(
                at.abs_diff(starts_at) < 400,
                "{old}: of the first Dense-seg"
            );
            edited.replace_range(at..at + old.len(), &new);
        }
        edited
    };
    let held = |starts: [i64; 4]| {
        let edited = two_segments(starts);
        let mut stream = text_stream(edited.as_bytes(), b"", Names::BLAST_ARCHIVE);
        let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
        assert!(posts.is_empty(), "{posts:?}");
        let value = value.unwrap_or_else(|error| panic!("{starts:?}: {error:?}"));
        let mut binary = Vec::new();
        let mut enc = crate::report::serial::asn_ber::AsnBinaryEncoder::new(&mut binary);
        write_document(&mut enc, named::BLAST4_ARCHIVE, &value);
        let again = crate::report::serial::asn_types::read_ber_document(
            &binary,
            named::BLAST4_ARCHIVE,
            Names::BLAST_ARCHIVE,
        );
        let again = again
            .0
            .unwrap_or_else(|error| panic!("{starts:?}: binary read back: {error:?}"));
        [value, again].map(|archive| first_dense_seg_starts(&archive).clone())
    };
    const P31: i64 = 1 << 31;
    const P33_5: i64 = (1 << 33) + 5;
    let int4s = |starts: [i32; 4]| Value::Int4s(starts.to_vec());
    let ints = |starts: [i64; 4]| Value::Ints(starts.to_vec());
    for (starts, expected) in [
        ([0, 50, 300, 350], int4s([0, 50, 300, 350])),
        (
            [i64::from(i32::MAX), -1, 300, i64::from(i32::MAX)],
            int4s([i32::MAX, -1, 300, i32::MAX]),
        ),
        ([0, P31, 300, 350], ints([0, P31, 300, 350])),
        ([0, P33_5, 300, -1], ints([0, P33_5, 300, -1])),
        ([0, 50, 300, P31], ints([0, 50, 300, P31])),
        ([7, -1, 300, P33_5], ints([7, -1, 300, P33_5])),
        ([-P31, 50, 300, 350], int4s([i32::MIN, 50, 300, 350])),
    ] {
        assert_eq!(held(starts), [expected.clone(), expected], "{starts:?}");
        assert!(
            request_error(two_segments(starts).as_bytes()).is_none(),
            "{starts:?}"
        );
    }
    let query_line = 1 + text[..starts_at].matches('\n').count();
    for (starts, line) in [
        ([0, P31, P31, 350], query_line + 3),
        ([0, 50, P31, P31], query_line + 3),
        ([0, P31, 300, -P31 - 1], query_line + 4),
        ([0, 50, -P31 - 1, 350], query_line + 3),
        ([-P31 - 1, P31, 300, 350], query_line + 1),
    ] {
        let edited = two_segments(starts);
        let (read, error) = archives(edited.as_bytes());
        assert!(read.is_empty(), "{starts:?}");
        assert_eq!(overflow_line(error), line, "{starts:?}");
        let error = request_error(edited.as_bytes());
        assert_eq!(overflow_line(error), line, "{starts:?}: requests");
    }
}

/// The first error of reading the requests of the archives of `bytes` (ASN.1 text, ASN.1 binary
/// or XML: `ArchiveReader::next_request`), if any.
fn request_error(bytes: &[u8]) -> Option<ReadError> {
    let guessed = guess_encoding(bytes);
    let mut reader = match guessed.encoding {
        Ok(Encoding::Text) => {
            ArchiveReader::new(guessed.into_text(Names::BLAST_ARCHIVE, archive_classes()))
        }
        Ok(Encoding::Binary) => {
            ArchiveReader::binary(guessed.into_binary(Names::BLAST_ARCHIVE, archive_classes()))
        }
        Ok(Encoding::Xml) => ArchiveReader::xml(guessed.into_xml(
            XmlStyle::Asn,
            Names::BLAST_ARCHIVE,
            archive_classes(),
        )),
        other => panic!("{other:?}"),
    };
    while let Some(read) = reader.next_request() {
        if let Err(error) = read {
            return Some(error);
        }
    }
    None
}

/// The archive text `edited` read (the archives of the text, without an error), written back as
/// read in text, and its first archive written in binary, read back (the binary reader's
/// `read_unsigned_position` and `Storage::Position`) and written in text as the first was. (The
/// values read from text and from binary differ where nothing written differs, such as the kept
/// bytes of a delayed member: the text written is what is compared.) The requests' read of the
/// text and of the binary (`ArchiveReader::next_request`) takes them too.
fn round_trips(edited: &str, label: &str) -> Vec<Archive> {
    let (read, error) = archives(edited.as_bytes());
    assert_eq!(error, None, "{label}");
    assert_eq!(request_error(edited.as_bytes()), None, "{label}: requests");
    let text = |value: &Value| {
        let mut out = Vec::new();
        let mut enc = AsnTextEncoder::new(&mut out);
        write_document(&mut enc, named::BLAST4_ARCHIVE, value);
        assert_eq!(enc.error(), None);
        String::from_utf8(out).expect("text")
    };
    let mut stream = text_stream(edited.as_bytes(), b"", Names::BLAST_ARCHIVE);
    let mut out = String::new();
    let mut first = None;
    while !stream.end_of_data() {
        let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
        assert!(posts.is_empty(), "{posts:?}");
        let value = value.expect("an archive");
        out.push_str(&text(&value));
        first.get_or_insert(value);
    }
    assert!(out == edited, "{label}: written back as read");
    let first = first.expect("an archive");
    let mut binary = Vec::new();
    let mut enc = crate::report::serial::asn_ber::AsnBinaryEncoder::new(&mut binary);
    write_document(&mut enc, named::BLAST4_ARCHIVE, &first);
    let again = crate::report::serial::asn_types::read_ber_document(
        &binary,
        named::BLAST4_ARCHIVE,
        Names::BLAST_ARCHIVE,
    );
    let again = again
        .0
        .unwrap_or_else(|error| panic!("{label}: binary read back: {error:?}"));
    assert!(
        text(&again) == text(&first),
        "{label}: binary read back as written"
    );
    assert_eq!(request_error(&binary), None, "{label}: binary requests");
    read
}

/// The positions past 2^32 - 1 that a long subject's Seq-aligns hold (`TSeqPos`: Seq-interval
/// `from` and `to`, Dense-diag starts), where 2^32 - 1 is NCBI's largest.
const PAST_UINT4: [i64; 4] = [(1 << 32) - 1, 1 << 32, (1 << 33) + 5, (1 << 32) - 300];

/// A Std-seg's subject interval at 2^32 - 1 and past it (TBLASTN's, TBLASTX's or RPSTBLASTN's
/// against a long subject): LOSAT's archive holds its true INTEGERs (Owner 2026-11-30
/// Q-LS-OUT=A), which the archive reader reads (`Storage::UnsignedPosition`), the alignment
/// reader takes (`std_range`, the Std-seg's Dense-seg) and the writer writes back as read. The
/// same interval in a document other than a BLAST archive overflows NCBI's `TSeqPos`, as NCBI's
/// reader does, and no archive reads a `-`.
#[test]
fn a_std_seg_interval_past_uint4_is_read_from_an_archive() {
    let text = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let interval = |from: i64| {
        format!(
            "from {from},\n                to {},\n                strand unknown",
            from + 15
        )
    };
    assert!(text.contains(&interval(135)));
    for from in PAST_UINT4 {
        let edited = text.replacen(&interval(135), &interval(from), 1);
        let read = round_trips(&edited, &from.to_string());
        let aligns = search_of(&read[0]).results.alignments();
        let align = &read_set(&aligns[..1], false)[0];
        let range = align
            .std_range(1)
            .unwrap_or_else(|stop| panic!("{from}: {stop:?}"));
        assert_eq!(range, (from as u64, from as u64 + 15), "{from}");
        let ds = align
            .dense_seg(false)
            .unwrap_or_else(|stop| panic!("{from}: {stop:?}"));
        assert_eq!(ds.start(1), from, "{from}");
    }
    let (_, error) = archives(
        text.replacen(&interval(135), "from -1, to 14", 1)
            .as_bytes(),
    );
    assert!(error.is_some(), "a `-` in an archive's interval");
    let loc =
        |from: i64| format!("Seq-loc ::= int {{ from {from}, to {from}, id local str \"s\" }}");
    let read = |from: i64| read_document(loc(from).as_bytes(), named::SEQ_LOC, Names::TEST).0;
    assert!(read((1 << 32) - 1).is_ok());
    let overflow = format!("{:?}", read(1 << 32).expect_err("a Uint4 overflow"));
    assert!(overflow.contains("overflow"), "{overflow}");
}

/// A Std-seg subject interval that runs backwards (its `to` below its `from`) in a row that holds
/// a position of 2^32 or more: NCBI reads no such position, and a stop of the row at NCBI's
/// wrapped `TSeqPos` (`AlignRow::seq_stop`) is no position of it, so the alignment reader refuses
/// it; the archive itself reads and writes back.
#[test]
fn a_std_seg_interval_that_runs_backwards_past_uint4_is_refused() {
    use crate::report::serial::seqalign_read::{read_set, ReadStop};
    const P32: i64 = 1 << 32;
    const REFUSAL: &str = "a Std-seg row with an interval that runs backwards and a position \
                           past 2^32 - 1";
    let text = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let interval = |from: i64, to: i64| {
        format!("from {from},\n                to {to},\n                strand unknown")
    };
    let first = interval(135, 150);
    assert!(text.contains(&first));
    let refusal = |edited: &str, label: &str| {
        let read = round_trips(edited, label);
        let aligns = search_of(&read[0]).results.alignments();
        match read_set(&aligns[..1], false)[0].dense_seg(false) {
            Err(ReadStop::Unsupported(what)) => what,
            other => panic!("{label}: {other:?}"),
        }
    };
    for (from, to) in [(P32 + 100, P32 + 98), (P32 + 5, 98)] {
        let edited = text.replacen(&first, &interval(from, to), 1);
        assert_eq!(refusal(&edited, &from.to_string()), REFUSAL, "{from}..{to}");
    }
    // The interval below 2^32 in a row whose other segment lies past it.
    let segment = "\n          }\n        }\n      },";
    let wide = text.replacen(&first, &interval(P32 + 135, P32 + 150), 1);
    let at = wide.find(&interval(P32 + 135, P32 + 150)).unwrap();
    let end = at + wide[at..].find(segment).expect("the Std-seg's end") + "\n          }".len();
    let mixed = format!(
        "{},\n          {{\n            dim 2,\n            loc {{\n              int {{\n                \
         from 200,\n                to 198,\n                strand minus,\n                \
         id local str \"Query_1\"\n              }},\n              int {{\n                \
         from 100,\n                to 98,\n                strand unknown,\n                \
         id general {{\n                  db \"CDD\",\n                  tag id 101\n                \
         }}\n              }}\n            }}\n          }}{}",
        &wide[..end],
        &wide[end..]
    );
    assert_eq!(refusal(&mixed, "mixed"), REFUSAL);
}

/// A Std-seg's subject interval from 2^63 - 16 to 2^63 - 1, whose 16 residues end (start +
/// length) past 2^63 - 1: the archive reads it and writes it back, and the alignment reader
/// refuses the Std-seg's Dense-seg as a Dense-seg's (`check_pair`, on the cells it is made of);
/// the interval from 2^63 - 17, whose residues end at 2^63 - 1, is taken.
#[test]
fn a_std_seg_interval_whose_letters_end_past_int8_is_refused() {
    use crate::report::serial::seqalign_read::ReadStop;
    let text = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let interval = |from: i64| {
        format!(
            "from {from},\n                to {},\n                strand unknown",
            from + 15
        )
    };
    assert!(text.contains(&interval(135)));
    let subject_start = |from: i64| {
        let edited = text.replacen(&interval(135), &interval(from), 1);
        let read = round_trips(&edited, &from.to_string());
        let aligns = search_of(&read[0]).results.alignments();
        read_set(&aligns[..1], false)[0]
            .dense_seg(false)
            .map(|ds| ds.start(1))
    };
    assert_eq!(subject_start(i64::MAX - 16).unwrap(), i64::MAX - 16);
    match subject_start(i64::MAX - 15) {
        Err(ReadStop::Unsupported(what)) => assert_eq!(
            what,
            "a segment start below -1 or whose letters end past 2^63 - 1"
        ),
        other => panic!("{other:?}"),
    }
}

/// `blastn_multi.asn` with its first Seq-align's Dense-seg made a Dense-diag (its starts
/// `{ 0, 50 }`), as the writer writes it.
fn dense_diag_archive() -> String {
    let text = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    // The first Seq-align's Dense-seg made a Dense-diag, in the writer's layout.
    let denseg = "segs denseg {\n          dim 2,\n          numseg 1,\n";
    let at = text.find(denseg).expect("a Dense-seg");
    let lens = "          lens {\n            600\n          },\n";
    let end = at + text[at..].find(lens).expect("its lengths");
    let mut diag = text[..at].to_string();
    diag.push_str("segs dendiag {\n          {\n            dim 2,\n");
    diag.push_str(&text[at + denseg.len()..end]);
    diag.push_str("          len 600,\n");
    // (The strands, then the closing of the Dense-diag and of the set of them.)
    let rest = end + lens.len();
    let close = rest
        + text[rest..]
            .find("        }\n      }")
            .expect("the Seq-align's end");
    diag.push_str(&text[rest..close]);
    diag.push_str("}\n");
    diag.push_str(&text[close..]);
    let (value, _) = read_document(diag.as_bytes(), named::BLAST4_ARCHIVE, Names::BLAST_ARCHIVE);
    let mut base = Vec::new();
    let mut enc = AsnTextEncoder::new(&mut base);
    write_document(
        &mut enc,
        named::BLAST4_ARCHIVE,
        &value.expect("a Dense-diag archive"),
    );
    String::from_utf8(base).expect("text")
}

/// A Dense-diag's subject start at 2^32 - 1 and past it (BLASTN's `-ungapped` against a long
/// subject; a diagonal across 2^32, `(1 << 32) - 300`, ends at its true position, never wrapped):
/// read from an archive (`Storage::UnsignedPosition`), taken by the alignment reader
/// (`seq_range`) and written back as read; outside an archive NCBI's `TSeqPos` overflow.
#[test]
fn a_dense_diag_start_past_uint4_is_read_from_an_archive() {
    let base = dense_diag_archive();
    let diag_at = base.find("segs dendiag").expect("the Dense-diag");
    let start_at = diag_at + base[diag_at..].find("50\n").expect("its subject start");
    for start in PAST_UINT4 {
        let edited = format!("{}{start}{}", &base[..start_at], &base[start_at + 2..]);
        let read = round_trips(&edited, &start.to_string());
        let aligns = search_of(&read[0]).results.alignments();
        let align = &read_set(&aligns[..1], false)[0];
        let ds = align
            .pair_dense_seg()
            .unwrap_or_else(|stop| panic!("{start}: {stop:?}"));
        assert_eq!(ds.starts().collect::<Vec<_>>(), [0, start], "{start}");
        let range = align.seq_range(&ds, 1);
        assert_eq!(range, (start as u64, start as u64 + 599), "{start}");
    }
    let align = |start: i64| {
        format!(
            "Seq-align ::= {{ type partial, dim 2, segs dendiag {{ {{ dim 2, ids {{ local str \
             \"q\", local str \"s\" }}, starts {{ 0, {start} }}, len 5 }} }} }}"
        )
    };
    let read = |start: i64| read_document(align(start).as_bytes(), named::SEQ_ALIGN, Names::TEST).0;
    assert!(read((1 << 32) - 1).is_ok());
    let overflow = format!("{:?}", read(1 << 32).expect_err("a Uint4 overflow"));
    assert!(overflow.contains("overflow"), "{overflow}");
}

/// A position past NCBI's storage outside the subject rows of the Seq-aligns (a query row's
/// Dense-seg start of 2^31 or more, a query row's Std-seg interval or a query mask's interval
/// of 2^32 or more, a subject row's Dense-seg start below -2^31) ends the read in NCBI's
/// overflow exception, as NCBI's reader throws it there (`TypedReader::read_integer`,
/// `TypedReader::positions`): "number overflow in line N", the line of the number's digits. NCBI's
/// largest positions there read, and so does a subject row's past them beside them. The requests'
/// read of each archive (`ArchiveReader::next_request`) takes and refuses the same.
#[test]
fn a_position_past_ncbi_outside_a_subject_row_ends_the_read() {
    let read = |edited: &str, label: &str| {
        let (read, error) = archives(edited.as_bytes());
        assert_eq!(error, None, "{label}");
        read.into_iter().next().expect("an archive")
    };
    // NCBI's overflow, on the line of the number's digits (`line`).
    let refused = |edited: &str, label: &str, line: usize| {
        let (read, error) = archives(edited.as_bytes());
        assert!(read.is_empty(), "{label}");
        assert_eq!(overflow_line(error), line, "{label}");
        let error = request_error(edited.as_bytes());
        assert_eq!(overflow_line(error), line, "{label}: requests");
    };
    let line_of = |text: &str, at: usize| 1 + text[..at].matches('\n').count();
    let taken = |edited: &str, label: &str| {
        assert_eq!(request_error(edited.as_bytes()), None, "{label}: requests");
        let archive = read(edited, label);
        assert!(
            archive.search.is_ok(),
            "{label}: {:?}",
            archive.search.err()
        );
    };
    // A Dense-seg's starts (`Storage::Position`): the query row (each first of `dim` 2).
    let text = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    let starts = |query: i64, subject: i64| {
        format!("starts {{\n            {query},\n            {subject}\n          }}")
    };
    assert!(text.contains(&starts(0, 50)));
    let denseg =
        |query: i64, subject: i64| text.replacen(&starts(0, 50), &starts(query, subject), 1);
    let query_line = 1 + line_of(&text, text.find(&starts(0, 50)).expect("the starts"));
    taken(&denseg(i64::from(i32::MAX), 50), "query 2^31 - 1");
    taken(&denseg(0, 1 << 31), "subject 2^31");
    taken(
        &denseg(i64::from(i32::MAX), (1 << 33) + 5),
        "query 2^31 - 1, subject 2^33 + 5",
    );
    refused(&denseg(1 << 31, 50), "query 2^31", query_line);
    refused(&denseg((1 << 33) + 5, 50), "query 2^33 + 5", query_line);
    refused(
        &denseg(1 << 31, 1 << 31),
        "query and subject 2^31",
        query_line,
    );
    refused(
        &denseg(0, -(1 << 31) - 1),
        "subject below -2^31",
        query_line + 1,
    );
    // A Std-seg's query interval (`Storage::UnsignedPosition`, row 0 of its locations).
    let text = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let interval = |from: i64| {
        format!(
            "from {from},\n                to {},\n                strand minus",
            from + 47
        )
    };
    assert!(text.contains(&interval(79)));
    let std = |from: i64| text.replacen(&interval(79), &interval(from), 1);
    let from_line = line_of(&text, text.find(&interval(79)).expect("the interval"));
    taken(&std((1 << 32) - 48), "query interval to 2^32 - 1");
    refused(
        &std((1 << 32) - 47),
        "query interval to 2^32",
        from_line + 1,
    );
    refused(&std(1 << 32), "query interval from 2^32", from_line);
    // A query mask's interval (a `packed-int` of the results' masks).
    let text = String::from_utf8(fixture("blastn_lcase.asn")).expect("a text fixture");
    let mask = |to: i64| format!("from 588,\n              to {to},");
    assert!(text.contains(&mask(596)));
    let masked = |to: i64| text.replacen(&mask(596), &mask(to), 1);
    let to_line = 1 + line_of(&text, text.find(&mask(596)).expect("the mask"));
    taken(&masked((1 << 32) - 1), "mask to 2^32 - 1");
    refused(&masked(1 << 32), "mask to 2^32", to_line);
}

/// The line that the "number overflow in line N" of NCBI's overflow exception that ended a read
/// (`error`) names (`ReadInt4` or `ReadUint4` of a text or an XML: the line of the number's digits).
fn overflow_line(error: Option<ReadError>) -> usize {
    const OVERFLOW: &str = "number overflow in line ";
    let what = match error {
        Some(ReadError::Exception(e) | ReadError::Serial(e)) => e.what(),
        other => panic!("not an exception: {other:?}"),
    };
    let what = String::from_utf8_lossy(&what);
    let at = what.find(OVERFLOW).unwrap_or_else(|| panic!("{what}")) + OVERFLOW.len();
    let digits = what[at..].split(|c: char| !c.is_ascii_digit()).next();
    digits
        .and_then(|digits| digits.parse().ok())
        .unwrap_or_else(|| panic!("{what}"))
}

/// A value that no fixture holds, put where a test writes its own INTEGER into an archive's
/// binary (`02 03 5a 5a 5a` there).
const MARK: i64 = 0x5a_5a5a;

/// What reading one INTEGER of an archive's binary gives.
#[derive(Debug, PartialEq)]
enum Ber {
    /// The value read.
    Read(i64),
    /// NCBI's overflow exception of `ReadStdSigned` or `ReadStdUnsigned` at a line of
    /// objistrasnb.cpp, thrown after the content byte at an index (the stream's position).
    Thrown(u32, usize),
}

/// The archive text `marked` (one archive, `MARK` once in it) written in ASN.1 binary, with the
/// INTEGER of `MARK` replaced by one of the content bytes `content`, read back from memory and
/// through a source that reads one byte per fill (the reader's path of its kept bytes and its
/// byte-by-byte path give the same): what was read in place of `MARK`, everything else as written.
/// The requests' read of the same binary (`ArchiveReader::next_request`) takes the INTEGER or
/// throws at the same byte.
fn ber_integer(marked: &str, content: &[u8]) -> Ber {
    use crate::report::serial::asn_text_reader::{tests::one_byte_per_fill, SliceSource};
    use crate::report::serial::asn_types::read::ObjectStream;
    let text_of = |value: &Value| {
        let mut out = Vec::new();
        let mut enc = AsnTextEncoder::new(&mut out);
        write_document(&mut enc, named::BLAST4_ARCHIVE, value);
        assert_eq!(enc.error(), None);
        String::from_utf8(out).expect("text")
    };
    let (value, posts) = read_document(
        marked.as_bytes(),
        named::BLAST4_ARCHIVE,
        Names::BLAST_ARCHIVE,
    );
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a marked archive");
    let written = text_of(&value);
    let mark_at = written.find(&MARK.to_string()).expect("the mark written");
    let mut binary = Vec::new();
    let mut enc = crate::report::serial::asn_ber::AsnBinaryEncoder::new(&mut binary);
    write_document(&mut enc, named::BLAST4_ARCHIVE, &value);
    let mark = [0x02, 0x03, 0x5a, 0x5a, 0x5a];
    let at: Vec<usize> = binary
        .windows(mark.len())
        .enumerate()
        .filter_map(|(at, bytes)| (bytes == mark).then_some(at))
        .collect();
    assert_eq!(at.len(), 1, "one INTEGER of the mark");
    let at = at[0];
    let patched = [
        &binary[..at],
        &[0x02, content.len() as u8][..],
        content,
        &binary[at + mark.len()..],
    ]
    .concat();
    let outcome = |read: Result<Value, ReadError>| match read {
        Ok(read) => {
            let text = text_of(&read);
            let end = text[mark_at..]
                .find(|c: char| !(c == '-' || c.is_ascii_digit()))
                .map_or(text.len(), |len| mark_at + len);
            let n: i64 = text[mark_at..end].parse().expect("a number");
            let expected = written.replacen(&MARK.to_string(), &n.to_string(), 1);
            assert!(text == expected, "only the INTEGER differs");
            Ber::Read(n)
        }
        Err(ReadError::Serial(e)) => {
            let site = e.first_site();
            assert_eq!(
                (site.file, site.kind),
                ("src/serial/objistrasnb.cpp", "CSerialException::eOverflow")
            );
            // (NCBI's report names the line of its first place and the stream's position.)
            let what = String::from_utf8_lossy(&e.ncbi_what()).into_owned();
            let place = format!("src/serial/objistrasnb.cpp\", line {}: ", site.line);
            assert!(what.contains(&place), "{what}");
            let end = what
                .find(": overflow error")
                .unwrap_or_else(|| panic!("{what}"));
            let byte = what[..end]
                .rsplit_once("byte ")
                .and_then(|(_, n)| n.parse::<usize>().ok())
                .unwrap_or_else(|| panic!("{what}"));
            Ber::Thrown(site.line, byte - (at + 3))
        }
        Err(other) => panic!("{other:?}"),
    };
    let from_memory = ObjectStream::binary(SliceSource::new(&patched), Names::BLAST_ARCHIVE)
        .read_object(named::BLAST4_ARCHIVE);
    let from_stream = ObjectStream::binary(one_byte_per_fill(&patched), Names::BLAST_ARCHIVE)
        .read_object(named::BLAST4_ARCHIVE);
    let read = outcome(from_memory.0);
    assert_eq!(read, outcome(from_stream.0), "kept bytes and byte by byte");
    match (&read, request_error(&patched)) {
        (Ber::Read(_), None) => {}
        (Ber::Thrown(..), Some(error)) => assert_eq!(outcome(Err(error)), read, "requests"),
        (read, error) => panic!("requests: {read:?}, {error:?}"),
    }
    read
}

/// The INTEGERs of positions in an archive's binary: NCBI's `Int4` of a query row's Dense-seg
/// start and `Uint4` of a query mask's and a query row's Std-seg interval read each encoding as
/// NCBI's reader does, the value or its exception at its byte (objistrasnb.cpp:488, 493, 499 (`ReadStdSigned`),
/// :527, 537 (`ReadStdUnsigned`)). A subject row's of the Seq-aligns of the
/// results (a long subject's, Owner 2026-11-30 Q-LS-OUT=A) is the same type widened to eight
/// bytes: a value past NCBI's only where the encoding is that of a larger value (five to eight
/// content bytes, or more whose extra bytes are zero, the first of the last eight below 0x80);
/// every other encoding is NCBI's value or NCBI's exception at the same byte.
#[test]
fn a_binary_position_is_ncbis_integer_or_a_subject_rows_wider_one() {
    use Ber::{Read, Thrown};
    let mark = MARK.to_string();
    let multi = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    let starts = |query: &str, subject: &str| {
        format!("starts {{\n            {query},\n            {subject}\n          }}")
    };
    let lcase = String::from_utf8(fixture("blastn_lcase.asn")).expect("a text fixture");
    let mask = |to: &str| format!("from 588,\n              to {to},");
    let rps = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let query =
        |to: &str| format!("from 79,\n                to {to},\n                strand minus");
    let subject =
        |to: &str| format!("from 135,\n                to {to},\n                strand unknown");
    let diag = dense_diag_archive();
    let diag_at = diag.find("segs dendiag").expect("the Dense-diag");
    let start_at = diag_at + diag[diag_at..].find("50\n").expect("its subject start");
    let sites = [
        (
            "query Dense-seg start (Int4)",
            multi.replacen(&starts("0", "50"), &starts(&mark, "50"), 1),
        ),
        (
            "subject Dense-seg start",
            multi.replacen(&starts("0", "50"), &starts("0", &mark), 1),
        ),
        (
            "query mask (Uint4)",
            lcase.replacen(&mask("596"), &mask(&mark), 1),
        ),
        (
            "subject Dense-diag start",
            format!("{}{mark}{}", &diag[..start_at], &diag[start_at + 2..]),
        ),
        (
            "query Std-seg interval (Uint4)",
            rps.replacen(&query("126"), &query(&mark), 1),
        ),
        (
            "subject Std-seg interval",
            rps.replacen(&subject("150"), &subject(&mark), 1),
        ),
    ];
    for (site, text) in &sites {
        assert_eq!(text.matches(&mark).count(), 1, "{site}");
    }
    const P31: i64 = 1 << 31;
    const P39: i64 = 1 << 39;
    const P33_5: i64 = (1 << 33) + 5;
    // Per encoding, what each site reads: (query Int4, subject signed, query mask Uint4,
    // subject Dense-diag, query Std-seg Uint4, subject Std-seg).
    let cases: [(&[u8], [Ber; 6]); 10] = [
        (
            &[0xff],
            [
                Read(-1),
                Read(-1),
                Read(255),
                Read(255),
                Read(255),
                Read(255),
            ],
        ),
        // Four bytes with the high bit: `Int4`'s negative, `Uint4`'s :537.
        (
            &[0x80, 0, 0, 0],
            [
                Read(-P31),
                Read(-P31),
                Thrown(537, 0),
                Thrown(537, 0),
                Thrown(537, 0),
                Thrown(537, 0),
            ],
        ),
        // 2^31 in five bytes: `Int4`'s sign check fails at its second byte (:499); `Uint4`
        // skips the zero byte and reads it.
        (
            &[0, 0x80, 0, 0, 0],
            [
                Thrown(499, 1),
                Read(P31),
                Read(P31),
                Read(P31),
                Read(P31),
                Read(P31),
            ],
        ),
        // 2^39 in six bytes: the second byte is no sign byte of `Int4` (:493) and no zero byte
        // of `Uint4` (:527).
        (
            &[0, 0x80, 0, 0, 0, 0],
            [
                Thrown(493, 1),
                Read(P39),
                Thrown(527, 1),
                Read(P39),
                Thrown(527, 1),
                Read(P39),
            ],
        ),
        // 2^33 + 5 in five bytes: the first byte is no sign byte (:488) and no zero byte (:527).
        (
            &[2, 0, 0, 0, 5],
            [
                Thrown(488, 0),
                Read(P33_5),
                Thrown(527, 0),
                Read(P33_5),
                Thrown(527, 0),
                Read(P33_5),
            ],
        ),
        (
            &[0x7f, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff],
            [
                Thrown(488, 0),
                Read(i64::MAX),
                Thrown(527, 0),
                Read(i64::MAX),
                Thrown(527, 0),
                Read(i64::MAX),
            ],
        ),
        // Eight bytes with the high bit: no value of a position.
        (
            &[0x80, 0, 0, 0, 0, 0, 0, 0],
            [
                Thrown(488, 0),
                Thrown(488, 0),
                Thrown(527, 0),
                Thrown(527, 0),
                Thrown(527, 0),
                Thrown(527, 0),
            ],
        ),
        // Nine bytes, the second with the high bit: `Int8`'s sign check (:499) at the byte where
        // `Int4` throws :493.
        (
            &[0, 0x80, 0, 0, 0, 0, 0, 0, 0],
            [
                Thrown(493, 1),
                Thrown(493, 1),
                Thrown(527, 1),
                Thrown(527, 1),
                Thrown(527, 1),
                Thrown(527, 1),
            ],
        ),
        // 2^33 + 5 in nine bytes.
        (
            &[0, 0, 0, 0, 2, 0, 0, 0, 5],
            [
                Thrown(493, 4),
                Read(P33_5),
                Thrown(527, 4),
                Read(P33_5),
                Thrown(527, 4),
                Read(P33_5),
            ],
        ),
        // Nine bytes whose first is not zero.
        (
            &[1, 0, 0, 0, 0, 0, 0, 0, 5],
            [
                Thrown(488, 0),
                Thrown(488, 0),
                Thrown(527, 0),
                Thrown(527, 0),
                Thrown(527, 0),
                Thrown(527, 0),
            ],
        ),
    ];
    for (content, expected) in cases {
        for ((site, text), expected) in sites.iter().zip(expected) {
            assert_eq!(
                ber_integer(text, content),
                expected,
                "{site}: {content:02x?}"
            );
        }
    }
}

/// The positions of a Seq-align of other than two rows (its `dim`, read before its rows, is not
/// 2) are read as NCBI's storage in every row: no row of it is a subject's (Owner 2026-11-30
/// Q-LS-OUT=A widens the subject row of a two-row alignment, the query's and a subject's). Probe
/// D3 of line RG-D2 item ls (`blastn_multi.asn` with its first Dense-seg's `dim 3` and row 1's
/// start 2^31; ls/probe_fixC/D3.ncbi.err): NCBI 2.17.0's blast_formatter ends in "number overflow
/// in line 178" in the Dense-seg's starts; the same start of a Dense-seg of `dim 2`, stated or
/// DEFAULT, is read. A Dense-diag's and a Std-seg's of `dim 3` overflow NCBI's `TSeqPos` (of
/// `dim` DEFAULT 2 they are read); in an archive's binary, a Dense-seg's of `dim 3` is NCBI's
/// `Int4`.
#[test]
fn a_position_of_an_alignment_of_other_than_two_rows_is_read_as_ncbis() {
    // The report that ends the read, the same as the requests' read's (`next_request`).
    let what = |edited: &str, label: &str| {
        let (read, error) = archives(edited.as_bytes());
        assert!(read.is_empty(), "{label}");
        let what = |error: Option<ReadError>| match error {
            Some(ReadError::Exception(e) | ReadError::Serial(e)) => {
                String::from_utf8_lossy(&e.what()).into_owned()
            }
            other => panic!("{label}: {other:?}"),
        };
        let report = what(error);
        assert_eq!(
            what(request_error(edited.as_bytes())),
            report,
            "{label}: requests"
        );
        report
    };
    let line_of = |text: &str, at: usize| 1 + text[..at].matches('\n').count();
    // A Dense-seg (probe D3 and its controls).
    let multi = String::from_utf8(fixture("blastn_multi.asn")).expect("a text fixture");
    let starts = |query: &str, subject: &str| {
        format!("starts {{\n            {query},\n            {subject}\n          }}")
    };
    let dim = |text: &str, dim: &str| {
        let denseg = "segs denseg {\n          dim 2,\n";
        assert!(text.contains(denseg));
        text.replacen(denseg, &format!("segs denseg {{\n{dim}"), 1)
    };
    let d3 = dim(
        &multi.replacen(&starts("0", "50"), &starts("0", "2147483648"), 1),
        "          dim 3,\n",
    );
    let error = what(&d3, "D3");
    // NCBI's report in LOSAT's words: the frames read `In member starts` and `In object
    // Dense-seg` (`crate::wording`).
    for part in [
        "number overflow in line 178",
        "Frame type= eFrameClassMember, Member name= starts",
        "Frame type= eFrameClass, Object type= Dense-seg",
    ] {
        let part = crate::wording::losat_text(part);
        assert!(error.contains(&*part), "D3: {part}: {error}");
    }
    let (read, error) = archives(dim(&multi, "          dim 3,\n").as_bytes());
    assert_eq!((read.len(), error), (1, None), "D3 with its start 50");
    for (dim_line, label) in [("          dim 2,\n", "dim 2"), ("", "dim DEFAULT 2")] {
        let edited = dim(
            &multi.replacen(&starts("0", "50"), &starts("0", "2147483648"), 1),
            dim_line,
        );
        let (read, error) = archives(edited.as_bytes());
        assert_eq!(error, None, "{label}");
        assert_eq!(request_error(edited.as_bytes()), None, "{label}: requests");
        let aligns = search_of(&read[0]).results.alignments();
        let ds = read_set(&aligns[..1], false)[0]
            .pair_dense_seg()
            .unwrap_or_else(|stop| panic!("{label}: {stop:?}"));
        assert_eq!(ds.starts().collect::<Vec<_>>(), [0, 1 << 31], "{label}");
    }
    // A Dense-diag of `dim 3`: its starts are NCBI's `TSeqPos`.
    let diag = dense_diag_archive();
    let diag_at = diag.find("segs dendiag").expect("the Dense-diag");
    let dim_at = diag_at + diag[diag_at..].find("dim 2,").expect("its dim");
    let start_at = diag_at + diag[diag_at..].find("50\n").expect("its subject start");
    let diag3 = |start: i64| {
        format!(
            "{}dim 3,{}{start}{}",
            &diag[..dim_at],
            &diag[dim_at + 6..start_at],
            &diag[start_at + 2..]
        )
    };
    let (_, error) = archives(diag3((1 << 32) - 1).as_bytes());
    assert_eq!(error, None, "Dense-diag dim 3, start 2^32 - 1");
    let edited = diag3(1 << 32);
    let line = line_of(&edited, start_at);
    let error = what(&edited, "Dense-diag dim 3, start 2^32");
    assert!(
        error.contains(&format!("number overflow in line {line}")),
        "{error}"
    );
    // Of `dim` DEFAULT 2 (no `dim`), its subject start of 2^32 is read, and so it is by the
    // requests' read, which keeps no values and holds the `dim`s that it reads.
    assert!(diag[dim_at..].starts_with("dim 2,\n"));
    let line_at = diag[..dim_at].rfind('\n').expect("its line") + 1;
    let edited = format!(
        "{}{}{}{}",
        &diag[..line_at],
        &diag[dim_at + "dim 2,\n".len()..start_at],
        1u64 << 32,
        &diag[start_at + 2..]
    );
    let (read, error) = archives(edited.as_bytes());
    assert_eq!(
        (read.len(), error),
        (1, None),
        "Dense-diag dim DEFAULT, start 2^32"
    );
    assert_eq!(
        request_error(edited.as_bytes()),
        None,
        "Dense-diag dim DEFAULT, start 2^32: requests"
    );
    // A Std-seg of `dim 3`: its second location's interval is NCBI's `TSeqPos`.
    let rps = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let std = "segs std {\n          {\n            dim 2,";
    let interval = |from: i64| {
        format!(
            "from {from},\n                to {},\n                strand unknown",
            from + 15
        )
    };
    assert!(rps.contains(std) && rps.contains(&interval(135)));
    let std3 = |from: i64| {
        rps.replacen(std, "segs std {\n          {\n            dim 3,", 1)
            .replacen(&interval(135), &interval(from), 1)
    };
    let (_, error) = archives(std3((1 << 32) - 16).as_bytes());
    assert_eq!(error, None, "Std-seg dim 3, to 2^32 - 1");
    let edited = std3(1 << 32);
    let line = line_of(
        &edited,
        edited.find(&interval(1 << 32)).expect("the interval"),
    );
    let error = what(&edited, "Std-seg dim 3, from 2^32");
    assert!(
        error.contains(&format!("number overflow in line {line}")),
        "{error}"
    );
    // Of `dim` DEFAULT 2, its second location's interval from 2^32 is read, by the requests'
    // read too (which holds the place of each location, not the locations).
    let edited = rps.replacen(std, "segs std {\n          {", 1).replacen(
        &interval(135),
        &interval(1 << 32),
        1,
    );
    let (read, error) = archives(edited.as_bytes());
    assert_eq!(error, None, "Std-seg dim DEFAULT, from 2^32");
    assert!(!read.is_empty(), "Std-seg dim DEFAULT, from 2^32");
    assert_eq!(
        request_error(edited.as_bytes()),
        None,
        "Std-seg dim DEFAULT, from 2^32: requests"
    );
    // In binary: 2^31 in five bytes, a Dense-seg's row 1 of `dim 3` is NCBI's `Int4` (its sign
    // check, objistrasnb.cpp:499, at the second byte); of `dim 2` it is read.
    let mark = MARK.to_string();
    let marked = multi.replacen(&starts("0", "50"), &starts("0", &mark), 1);
    let p31 = [0, 0x80, 0, 0, 0];
    assert_eq!(
        ber_integer(&dim(&marked, "          dim 3,\n"), &p31),
        Ber::Thrown(499, 1)
    );
    assert_eq!(ber_integer(&marked, &p31), Ber::Read(1 << 31));
}

/// A Dense-seg start in an archive's XML: the subject row's of 2^31 is read (a long subject's,
/// Owner 2026-11-30 Q-LS-OUT=A); the query row's of 2^31 and the subject row's below -2^31 end
/// the read in NCBI's "number overflow" on their line, and so do they the requests' read
/// (`ArchiveReader::next_request`).
#[test]
fn an_xml_dense_seg_start_is_read_as_its_text_is() {
    let xml = String::from_utf8(fixture("blastn_multi.xml")).expect("an XML fixture");
    let starts = |query: i64, subject: i64| {
        format!(
            "<Dense-seg_starts_E>{query}</Dense-seg_starts_E>\n                    \
             <Dense-seg_starts_E>{subject}</Dense-seg_starts_E>"
        )
    };
    let at = xml.find(&starts(0, 50)).expect("a Dense-seg's starts");
    let line = 1 + xml[..at].matches('\n').count();
    let read = |query: i64, subject: i64| {
        let edited = xml.replacen(&starts(0, 50), &starts(query, subject), 1);
        let guessed = guess_encoding(edited.as_bytes());
        assert_eq!(guessed.encoding.as_ref().ok(), Some(&Encoding::Xml));
        let mut reader = ArchiveReader::xml(guessed.into_xml(
            XmlStyle::Asn,
            Names::BLAST_ARCHIVE,
            archive_classes(),
        ));
        let (archive, posts) = reader.next_archive().expect("an object");
        assert!(posts.is_empty(), "{posts:?}");
        archive
    };
    let requests = |query: i64, subject: i64| {
        request_error(
            xml.replacen(&starts(0, 50), &starts(query, subject), 1)
                .as_bytes(),
        )
    };
    assert_eq!(requests(0, 1 << 31), None);
    let archive = read(0, 1 << 31).expect("a subject start of 2^31");
    let aligns = search_of(&archive).results.alignments();
    let ds = read_set(&aligns[..1], false)[0]
        .pair_dense_seg()
        .unwrap_or_else(|stop| panic!("{stop:?}"));
    assert_eq!(ds.starts().collect::<Vec<_>>(), [0, 1 << 31]);
    for (query, subject, line) in [(1 << 31, 50, line), (0, -(1 << 31) - 1, line + 1)] {
        let what = match read(query, subject) {
            Err(ReadError::Exception(e) | ReadError::Serial(e)) => e.what(),
            other => panic!("{query}, {subject}: {other:?}"),
        };
        let what = String::from_utf8_lossy(&what);
        let overflow = format!("number overflow in line {line}");
        assert!(what.contains(&overflow), "{query}, {subject}: {what}");
        assert_eq!(
            overflow_line(requests(query, subject)),
            line,
            "{query}, {subject}"
        );
    }
}

/// A Std-seg's interval in an archive's XML (the first archive of `rpstblastn_mixnh.asn` written
/// as NCBI's object stream writes XML): the subject row's past 2^32 - 1 is read (a long subject's,
/// Owner 2026-11-30 Q-LS-OUT=A); the query row's past 2^32 - 1 ends the read in NCBI's "number
/// overflow" on the line of its digits.
#[test]
fn an_xml_std_seg_interval_is_read_as_its_text_is() {
    use crate::report::serial::xml::XmlEncoder;
    const P32: i64 = 1 << 32;
    let text = String::from_utf8(fixture("rpstblastn_mixnh.asn")).expect("a text fixture");
    let mut stream = text_stream(text.as_bytes(), b"", Names::BLAST_ARCHIVE);
    let (value, posts) = stream.read_object(named::BLAST4_ARCHIVE);
    assert!(posts.is_empty(), "{posts:?}");
    let mut out = Vec::new();
    let mut enc = XmlEncoder::ncbi_object(&mut out, "NCBI-Blast4");
    write_document(&mut enc, named::BLAST4_ARCHIVE, &value.expect("an archive"));
    assert_eq!(enc.error(), None);
    drop(enc);
    let xml = String::from_utf8(out).expect("ASCII");
    let std_at = xml.find("<Std-seg>").expect("a Std-seg");
    // The interval's `name` (from, to) of `old` of the first Std-seg, made `new`; and its line.
    let edit = |xml: &str, name: &str, old: i64, new: i64| {
        let element = |n: i64| format!("<Seq-interval_{name}>{n}</Seq-interval_{name}>");
        let at = std_at + xml[std_at..].find(&element(old)).expect("the interval");
        let edited = format!(
            "{}{}{}",
            &xml[..at],
            element(new),
            &xml[at + element(old).len()..]
        );
        (edited, 1 + xml[..at].matches('\n').count())
    };
    let read = |edited: &str| {
        let guessed = guess_encoding(edited.as_bytes());
        assert_eq!(guessed.encoding.as_ref().ok(), Some(&Encoding::Xml));
        let mut reader = ArchiveReader::xml(guessed.into_xml(
            XmlStyle::Asn,
            Names::BLAST_ARCHIVE,
            archive_classes(),
        ));
        let (archive, posts) = reader.next_archive().expect("an object");
        assert!(posts.is_empty(), "{posts:?}");
        archive
    };
    let subject_range = |edited: &str| {
        let archive = read(edited).expect("an archive");
        let aligns = search_of(&archive).results.alignments();
        read_set(&aligns[..1], false)[0]
            .std_range(1)
            .unwrap_or_else(|stop| panic!("{stop:?}"))
    };
    assert_eq!(subject_range(&xml), (135, 150));
    for from in [P32 - 16, P32, (1 << 33) + 5] {
        let (edited, _) = edit(&xml, "from", 135, from);
        let (edited, _) = edit(&edited, "to", 150, from + 15);
        assert_eq!(
            subject_range(&edited),
            (from as u64, from as u64 + 15),
            "{from}"
        );
    }
    for (name, old, new) in [
        ("to", 126, P32),
        ("from", 79, P32),
        ("from", 79, (1 << 33) + 5),
    ] {
        let (edited, line) = edit(&xml, name, old, new);
        let error = read(&edited).err();
        assert_eq!(overflow_line(error), line, "query {name} {new}");
    }
    let (edited, _) = edit(&xml, "to", 126, P32 - 1);
    assert!(read(&edited).is_ok(), "query to 2^32 - 1");
}

/// A Bioseq's titles are its `title` descriptors, told by the variant: `title` is the first,
/// `titles` every one in order; descriptors of other variants (a comment, a user object, `name`
/// of the same string type) are passed over.
#[test]
fn the_titles_are_the_title_descriptors_in_order() {
    use super::request::Bioseq;
    use crate::report::serial::asn_types::M;
    let desc = |m: M, text: &[u8]| Value::Choice(m.at, Box::new(Value::Str(text.to_vec())));
    let bioseq = Value::Sequence(vec![(
        member::bioseq::DESCR.at,
        Value::List(vec![
            desc(member::seqdesc::NAME, b"n"),
            desc(member::seqdesc::TITLE, b"t1"),
            desc(member::seqdesc::COMMENT, b"c"),
            desc(member::seqdesc::TITLE, b"t2"),
        ]),
    )]);
    let bioseq = Bioseq::of(V::new(named::BIOSEQ, &bioseq));
    assert_eq!(bioseq.title(), Some(&b"t1"[..]));
    assert_eq!(bioseq.titles().collect::<Vec<_>>(), [&b"t1"[..], b"t2"]);
    let bare = Value::Sequence(Vec::new());
    assert_eq!(Bioseq::of(V::new(named::BIOSEQ, &bare)).title(), None);
}

/// Line RG-KB item 12i-d2: each search keeps what the reader saw of its object's Seq-ids
/// (`Search::seq_ids`, `ObjectStream::seq_ids_read`): a `pir` or `prf` Seq-align id is seen in
/// the object that holds it, and not in the objects after it.
#[test]
fn a_search_keeps_whether_its_object_holds_a_pir_or_prf_seq_id() {
    let pir_or_prf = |text: &[u8]| {
        let (archives, error) = archives(text);
        assert_eq!(error, None);
        archives
            .iter()
            .map(|archive| match &archive.search {
                Ok(Some(search)) => Some(search.seq_ids.pir_or_prf()),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    let batch = fixture("blastn_batch.asn");
    let unchanged = pir_or_prf(&batch);
    assert_eq!(unchanged.len(), 3);
    assert!(
        unchanged.iter().all(|&seen| seen == Some(false)),
        "{unchanged:?}"
    );
    let subject =
        "general {\n              db \"BL_ORD_ID\",\n              tag id 8\n            }";
    let batch = String::from_utf8(batch).expect("ASCII");
    assert_eq!(batch.matches(subject).count(), 1);
    for kind in ["pir", "prf"] {
        let changed = batch.replace(subject, &format!("{kind} {{ accession \"AB12\" }}"));
        assert_eq!(
            pir_or_prf(changed.as_bytes()),
            [Some(true), Some(false), Some(false)],
            "{kind}"
        );
    }
}
