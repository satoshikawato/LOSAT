//! `SegMaskerApplication::Run` on the arguments that NCBI's reader read: the masker, the reader of
//! `-infmt`, the writer of `-outfmt`, and the masks of each protein sequence.

use std::io::Write;

use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::ncbi_app::args::{ArgException, Args};
use crate::ncbi_app::files::{file_exception, open_input_file, Cin};
use crate::ncbi_app::Diag;
use crate::ncbi_exception::{err_post_x, NcbiException};
use crate::report::pairwise::cpp_default_double;
use crate::seqdb::mask::FilterProgram;
use crate::seqdb::SeqType;
use crate::seqid::ParsedSeqId;
use crate::seqmasks_io::bdb_reader::{iupacaa_letters, prints_title, BdbError, MaskBdbReader};
use crate::seqmasks_io::fasta_reader::{
    seq_map_exception, seq_vector_exception, MaskFastaReader, MaskReadError,
};
use crate::seqmasks_io::run::{
    finish, post_read_texts, serial_write_failure, write_failure, RunFailure,
};
use crate::seqmasks_io::writer::{MaskWriter, MaskedBioseq, Serial, WriteError};
use crate::utils::dust::MaskedInterval;
use crate::utils::matrix::aa_char_to_ncbistdaa;
use crate::utils::seg::{SegMasker, SegParams};

/// How a run stops early.
enum Failure {
    /// An NCBI exception that `Run` catches: `Run` writes `e.what()` and a line end to `cerr`, exit
    /// status 1.
    Caught(NcbiException),
    /// The rank of a `gi` failed (an unreadable `SEQ_ID_*` value, `seqid::rank::RankError`):
    /// NCBI's post of the parameter, then `Caught` of the conversion's exception, exit status 1
    /// (NCBI 2.17.0 probe `blastdb-ids-20261021/R/ad118/sre/s4/rdr` sm_ps, smg_*).
    Rank(crate::seqid::rank::RankError),
    /// A `std::exception` that leaves `Run`: an error posted (`ERR_POST_X`, subcode 7) with
    /// "Application's execution failed: " and `e.what()`, exit status 3 (ncbiapp.cpp:675-679, cited
    /// at dustmasker's `report`).
    Std(String),
    /// A case LOSAT does not reproduce: a whole message.
    Refused(String),
    /// A write found the pipe closed where SIGPIPE ends NCBI's process (`OutputFile::closed`): the
    /// run ends at once; the stop's status is 0, and the run's end makes it `BLAST failed to write
    /// output`, exit status 6 (`StreamEnd::Closed`, Q-RGT-PIPE=A, 2026-12-04).
    ClosedPipe,
}

impl From<WriteError> for Failure {
    fn from(error: WriteError) -> Self {
        write_failure(error, super::PROGRAM)
    }
}

impl From<crate::seqid::rank::RankError> for Failure {
    fn from(error: crate::seqid::rank::RankError) -> Self {
        Failure::Rank(error)
    }
}

impl RunFailure for Failure {
    fn refused(message: String) -> Self {
        Failure::Refused(message)
    }

    fn rank(error: crate::seqid::rank::RankError) -> Self {
        Failure::Rank(error)
    }

    fn unposted_rank(&self) -> Option<crate::seqid::rank::RankError> {
        match self {
            Failure::Rank(error) => Some(*error),
            _ => None,
        }
    }

    fn thrown(exception: NcbiException) -> Self {
        Failure::Caught(exception)
    }

    fn closed_pipe() -> Self {
        Failure::ClosedPipe
    }

    fn std_exception(what: String) -> Self {
        Failure::Std(what)
    }

    fn stops_writing(&self) -> bool {
        matches!(self, Failure::Refused(_) | Failure::ClosedPipe)
    }
}

/// LOSAT's refusal of `what` (a noun phrase).
fn unsupported(what: &str) -> String {
    crate::seqmasks_io::run::unsupported(what, super::PROGRAM)
}

/// A `CArgException` of `AsInputFile` or `AsOutputFile`, which `Run` catches.
fn file_failure(error: ArgException) -> Failure {
    match file_exception(&error) {
        Some(exception) => Failure::Caught(exception),
        None => Failure::Refused(unsupported(&format!(
            "the argument error '{}' inside the run",
            error.message_text()
        ))),
    }
}

/// An error of the database reader: NCBI's exception, which `Run` catches and writes with the
/// place of its throw (`e.what()`), or LOSAT's refusal where LOSAT does not know the place.
fn database_failure(error: BdbError) -> Failure {
    match error {
        BdbError::Ncbi(exception) if !exception.places_known() => {
            Failure::Refused(unsupported(&format!(
                "the report of the database error '{}', which names the place in NCBI's source \
                 that throws it,",
                crate::wording::quoted_ncbi_message(exception.get_msg())
            )))
        }
        BdbError::Ncbi(exception) => Failure::Caught(exception),
        BdbError::Refused(reason) => Failure::Refused(reason),
        BdbError::Unsupported(what) => Failure::Refused(unsupported(&what)),
    }
}

/// `SegMaskerApplication::Run` on `args`; the exit status.
///
/// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:206-250
/// The writer (`unique_ptr`) is destroyed as an exception leaves the `try` block, before the
/// `catch` writes: a `maskinfo_*` writer writes its object first (`run_masks`). `cerr` is tied
/// to `cout`, so the output is flushed before `e.what()`.
pub(super) fn run(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    report(run_masks(args, settings, stdin, out, diag), diag)
}

// No NCBI counterpart: LOSAT Web's check of the words (line NP WW4c; line NP WW4f, 2026-11-28).
/// `Run` up to where it reads the input past its start (LOSAT Web's check, `super::check_in`): its
/// first steps (`opened`: `-in` opened and its reader made, then `-out` opened), whose failure is
/// the check's, as `run` reports it; 0 where they pass, as the run then goes on to read the input.
/// The check's files are LOSAT Web's check's (`web_adapter::check_tool_in`), which make no file.
pub(super) fn check(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    report(opened(args, settings, stdin, out, diag).map(drop), diag)
}

/// The exit status of `run_masks`'s `result`, with what `Run`'s `catch` and the application write
/// for its failure (`run`).
fn report(result: Result<(), Failure>, diag: &mut Diag) -> i32 {
    match result {
        Ok(()) => 0,
        Err(Failure::Caught(exception)) => {
            diag.cerr(&[exception.what().as_slice(), b"\n"].concat());
            1
        }
        Err(Failure::Rank(error)) => {
            diag.err_post(&error.post());
            diag.cerr(&[error.exception().what().as_slice(), b"\n"].concat());
            1
        }
        Err(Failure::Std(what)) => {
            diag.write_text(
                err_post_x(106, 7, &format!("Application's execution failed: {what}")).as_bytes(),
            );
            3
        }
        Err(Failure::Refused(reason)) => diag.refuse(&reason),
        Err(Failure::ClosedPipe) => 0,
    }
}

/// The body of `Run`'s `try` block, and the writer's destruction after it.
fn run_masks(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> Result<(), Failure> {
    let value = |name| args.value(name).expect("a key with a default");
    // A `CSegMasker` made from the `window` argument as an integer, the `locut` argument as a
    // double, and the other values.
    let double = |name| args.double(name).expect("an eDouble key with a default");
    let window = args.integer("window").expect("-window has a default");
    let (locut, hicut) = (double("locut"), double("hicut"));
    let outfmt = value("outfmt");
    let parse_seqids = args.flag("parse_seqids");
    let masker = seg_masker(window, locut, hicut);
    // A failed write leaves NCBI's stream bad, and the text writers go on silently (exit 0):
    // `out` drops the bytes after the first failed write.
    let (mut source, mut out) = opened(args, settings, stdin, out, diag)?;
    let mut writer = writer(outfmt, window, locut, hicut);
    let result = (|| {
        loop {
            let next = source.next_record();
            diag.cerr_lines(source.take_cerr());
            let Some(record) = next? else {
                break;
            };
            post_read_texts::<Failure>(&record.texts, diag)?;
            let masks = seg_masks(&masker, &record.stdaa);
            let mask: Vec<(u32, u32)> = masks
                .iter()
                .map(|interval| (interval.start as u32, (interval.end - 1) as u32))
                .collect();
            let seq = MaskedBioseq {
                ids: &record.ids,
                handle_seq_id: None,
                title: record.title.as_deref(),
                taxname: record.taxname.as_ref(),
                has_source: record.has_source,
                iupac: &record.iupacaa,
                protein: true,
            };
            writer.print(&seq, &mask, parse_seqids, &mut out, diag)?;
            serial_write_failure::<Failure>(&out, outfmt, super::PROGRAM)?;
        }
        Ok(())
    })();
    finish(writer, &mut out, diag, result, outfmt, super::PROGRAM)
}

// NCBI reference (598d8ae6): c++/src/algo/segmask/segmask.cpp:73-77
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_seg.c:1763-1766
/// `CSegMasker::operator()`: `SeqBufferSeg` of the record's residues, whose count it passes as
/// an `Int4`. From 2^31 letters (the reader keeps fewer than 2^32) the count is negative, below
/// the window, so `s_SeqEntropy` finds no segments and NCBI prints the record without intervals.
fn seg_masks(masker: &SegMasker, stdaa: &[u8]) -> Vec<MaskedInterval> {
    if i32::try_from(stdaa.len()).is_err() {
        return Vec::new();
    }
    masker.seq_buffer_seg::<false>(stdaa)
}

// NCBI reference (598d8ae6): c++/src/algo/segmask/segmask.cpp:40-52
/// `CSegMasker` of `window`, `locut` and `hicut`: `SegParametersNewAa` with the three values as
/// given; `SeqBufferSeg` checks them (`s_SegParametersCheck`: `SegParams::new`, a window not above
/// 0 is 12) and keeps `overlaps` `FALSE` (`SegMasker::seq_buffer_seg::<false>`). The `maxbogus`
/// of 2 is not lowered to a window of 1 as NCBI's check does: a window of one letter has at most
/// one, so no window has more than either.
fn seg_masker(window: i32, locut: f64, hicut: f64) -> SegMasker {
    let window = usize::try_from(window).unwrap_or(0);
    SegMasker::with_params(&SegParams::new(window, locut, hicut))
}

// NCBI reference (598d8ae6): c++/src/objtools/seqmasks_io/mask_writer_blastdb_maskinfo.cpp:181-190
/// `x_GetWriter`: the writer of `-outfmt` (whose constraint leaves no other value).
///
/// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:170-200
/// (`AsOutputFile` opens `-out` in each branch: `run_masks` opens it before this.)
fn writer(outfmt: &str, window: i32, locut: f64, hicut: f64) -> MaskWriter {
    let mask_info = |serial| {
        let parameters = format!(
            "window={window}; locut={}; hicut={}",
            cpp_default_double(locut),
            cpp_default_double(hicut)
        );
        MaskWriter::mask_info(Some(serial), 1, FilterProgram::Seg, parameters.into_bytes())
    };
    match outfmt {
        "interval" => MaskWriter::Interval,
        "fasta" => MaskWriter::fasta(false),
        "seqloc_asn1_bin" => MaskWriter::SeqLoc(Serial::AsnBinary),
        "seqloc_asn1_text" => MaskWriter::SeqLoc(Serial::AsnText),
        "seqloc_xml" => MaskWriter::SeqLoc(Serial::Xml),
        "maskinfo_asn1_bin" => mask_info(Serial::AsnBinary),
        "maskinfo_asn1_text" => mask_info(Serial::AsnText),
        "maskinfo_xml" => mask_info(Serial::Xml),
        other => unreachable!("-outfmt {other} passed its constraint"),
    }
}

/// One protein of the input (`CBioseq_Handle`): its Seq-ids, its title, its NCBIstdaa codes
/// (`eCoding_Ncbi`, what SEG reads) and its IUPACaa letters (`eCoding_Iupac`, what the FASTA
/// writer writes).
struct Record {
    ids: Vec<ParsedSeqId>,
    title: Option<Vec<u8>>,
    /// The name of a database sequence's source, from which its empty title is made
    /// (`seqmasks_io::bdb_reader::BdbRecord::taxname`); none for a FASTA record.
    taxname: Option<std::sync::Arc<[u8]>>,
    /// Whether a database sequence's Bioseq has a source (`BdbRecord::has_source`).
    has_source: bool,
    stdaa: Vec<u8>,
    iupacaa: Vec<u8>,
    /// The taxonomy database's texts of reading a database sequence
    /// (`seqmasks_io::bdb_reader::BdbRecord::texts`); none for a FASTA record.
    texts: Vec<String>,
}

/// `CMaskReader::GetNextSequence` of the FASTA reader or the database reader.
enum Source<'a> {
    Fasta(Box<MaskFastaReader<Box<dyn std::io::Read + 'a>>>),
    Database(Box<MaskBdbReader>),
}

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:152-196
/// The first steps of `run_masks`, which LOSAT Web's check takes too (`check`; review of WW4c, F1;
/// line NP WW4f): `-in` opened and its reader made (`reader`; the lines its database reader wrote
/// to `cerr` go to `diag`), then `-out` opened (`AsOutputFile`, whose `CArgException` `Run`
/// catches: `file_failure`), and LOSAT Web's refusal of an output that it does not write
/// (`OpenFiles::create`), as soon as `-out` is opened (windowmasker's place and words).
fn opened<'a, 'o>(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &'a mut Cin<'_>,
    out: &'o mut dyn Write,
    diag: &mut Diag,
) -> Result<(Source<'a>, crate::ncbi_app::files::OutputFile<'o>), Failure> {
    let value = |name| args.value(name).expect("a key with a default");
    let source = reader(
        value("infmt"),
        args.os_value("in").expect("-in has a default"),
        args.flag("parse_seqids"),
        prints_title(value("outfmt")),
        settings.database(),
        stdin,
    )?;
    diag.cerr_lines(source.take_cerr());
    let out = args.output_file("out", out).map_err(file_failure)?;
    if let Some(reason) = out.refusal() {
        return Err(Failure::Refused(unsupported(reason)));
    }
    Ok((source, out))
}

/// `x_GetReader`: `CMaskFastaReader` of `-in` (a protein reader), or `CMaskBDBReader` of the
/// protein database `-in`.
///
/// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:152-168
/// (`-infmt` takes only the two values of its constraint.)
fn reader<'a>(
    infmt: &str,
    input: &std::ffi::OsStr,
    parse_seqids: bool,
    title_printed: bool,
    database: crate::blastinput::ncbi_environment::DatabaseSettings<'_>,
    stdin: &'a mut Cin<'_>,
) -> Result<Source<'a>, Failure> {
    match infmt {
        "fasta" => {
            let input: Box<dyn std::io::Read + 'a> =
                Box::new(open_input_file("in", input, stdin).map_err(file_failure)?);
            MaskFastaReader::new(input, true, parse_seqids)
                .map(|reader| Source::Fasta(Box::new(reader)))
                .map_err(read_failure)
        }
        "blastdb" => MaskBdbReader::open(
            &crate::utils::os_bytes::os_str_bytes(input),
            SeqType::Protein,
            database,
            title_printed,
            super::PROGRAM,
        )
        .map(|reader| Source::Database(Box::new(reader)))
        .map_err(database_failure),
        other => unreachable!("-infmt {other} passed its constraint"),
    }
}

/// A failed read of `-in`: the `std::ios_base::failure` of NCBI's stream, which leaves `Run`.
fn read_failure(error: std::io::Error) -> Failure {
    crate::seqmasks_io::run::read_failure(error, super::PROGRAM)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_seg.c:1480-1503 (`s_CompOn`)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_seg.c:1683-1686 (`s_ShiftWin1`)
// (`FENCE_SENTRY` is 201, blast_util.h:364.) A database byte of 128 or more indexes NCBI's table
// before its start (undefined); makeblastdb writes 0 to 27, and 28 to 127 are bogus letters to
// SEG in both. Review of line RG item K2, M1.
impl Source<'_> {
    /// The lines that the database reader wrote to `cerr` and that were not written yet
    /// (`MaskBdbReader::take_cerr`); none for FASTA.
    fn take_cerr(&self) -> Vec<Vec<u8>> {
        match self {
            Source::Fasta(_) => Vec::new(),
            Source::Database(reader) => reader.take_cerr(),
        }
    }

    fn next_record(&mut self) -> Result<Option<Record>, Failure> {
        match self {
            Source::Fasta(reader) => {
                // segmasker posts at NCBI's release level (Error): the reader's warnings are not
                // written.
                let record = reader
                    .next(&mut |_warning| {})
                    .map_err(|error| match error {
                        // A `CObjReaderParseException`, which `Run` catches.
                        MaskReadError::Ncbi(exception) => Failure::Caught(exception),
                        MaskReadError::Read(error) => read_failure(error),
                        MaskReadError::OutOfMemory => Failure::Std("std::bad_alloc".to_string()),
                        MaskReadError::Std(what) => Failure::Std(what),
                        MaskReadError::Refused(what) => Failure::Refused(unsupported(&what)),
                        MaskReadError::Rank(error) => Failure::Rank(error),
                        // The lookup of the first segment throws as it is; `CanGetRange`
                        // catches what the walk over the range throws.
                        MaskReadError::SeqMap {
                            error,
                            first_segment: true,
                            ..
                        } => Failure::Caught(seq_map_exception(error)),
                        MaskReadError::SeqMap { length, .. } => {
                            Failure::Caught(seq_vector_exception(length))
                        }
                    })?;
                Ok(record.map(|record| Record {
                    ids: record.ids,
                    title: record.title,
                    taxname: None,
                    texts: Vec::new(),
                    has_source: false,
                    // IUPACaa letters: the 20 of SEG's alphabet have their NCBIstdaa codes, and
                    // every other letter is one SEG counts as bogus, as NCBIstdaa's `*` and `-`
                    // that the IUPACaa `X` stands for.
                    stdaa: record
                        .letters
                        .iter()
                        .map(|&letter| aa_char_to_ncbistdaa(letter))
                        .collect(),
                    iupacaa: record.letters,
                }))
            }
            // NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:228-232
            // An OID whose `GetBioseq` gives no Bioseq (no letters, or every definition line erased
            // by the alias files' `OID_MASK_TYPE`) is an empty Seq-entry, which the loop skips.
            Source::Database(reader) => {
                let record = loop {
                    let Some(record) = reader.next_record().map_err(database_failure)? else {
                        return Ok(None);
                    };
                    if !record.residues.is_empty() {
                        break record;
                    }
                };
                if let Some(&code) = record.residues.iter().find(|&&code| code >= 128) {
                    return Err(Failure::Refused(unsupported(&format!(
                        "a database residue byte {code}, above 127 (NCBI's SEG reads it as a \
                         negative char, and stops its window at 201),"
                    ))));
                }
                Ok(Some(Record {
                    ids: record.ids,
                    title: Some(record.title),
                    taxname: record.taxname,
                    has_source: record.has_source,
                    iupacaa: iupacaa_letters(&record.residues),
                    stdaa: record.residues,
                    texts: record.texts,
                }))
            }
        }
    }
}
