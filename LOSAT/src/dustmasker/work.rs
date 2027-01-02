//! `CDustMaskApplication::Run`: the writer of `-outfmt`, the reader of `-infmt`, and the masks of
//! each nucleotide sequence.

use crate::ncbi_app::files::{open_input_file, Cin, OutputFile};
use crate::ncbi_app::Diag;
use crate::seqdb::mask::FilterProgram;
use crate::seqdb::SeqType;
use crate::seqid::ParsedSeqId;
use crate::seqmasks_io::bdb_reader::{prints_title, unset_seq_entry, MaskBdbReader, SeqEntryAsked};
use crate::seqmasks_io::run::{
    database_failure, finish, post_read_texts, serial_write_failure, Failure,
};
use crate::seqmasks_io::writer::{MaskWriter, MaskedBioseq, Serial};

use super::masker::dust_masks_skip_ns;

/// The arguments of the run, as NCBI's `CArgs` gives them (`AsInteger`, `AsString`,
/// `AsBoolean`).
pub(super) struct Options<'a> {
    /// `-in`: the bytes of a FASTA file's name or of a database's.
    pub input: &'a std::ffi::OsStr,
    /// `-infmt`, which NCBI compares as its bytes.
    pub infmt: std::borrow::Cow<'a, [u8]>,
    pub outfmt: &'a str,
    pub window: i32,
    pub level: i32,
    pub linker: i32,
    pub parse_seqids: bool,
    pub hard_masking: bool,
    /// The settings of the database reader (`ApplicationSettings::database`): the `BLASTDB` of
    /// the configuration (`[BLAST] BLASTDB`) for `CSeqDB`'s search path.
    pub database: crate::blastinput::ncbi_environment::DatabaseSettings<'a>,
}

/// One sequence of the input (`CBioseq`): its Seq-ids, its title descriptor, its IUPAC letters.
pub(super) struct Record {
    pub ids: Vec<ParsedSeqId>,
    pub title: Option<Vec<u8>>,
    /// The name of a database sequence's source, from which its empty title is made
    /// (`seqmasks_io::bdb_reader::BdbRecord::taxname`); none for a FASTA record.
    pub taxname: Option<std::sync::Arc<[u8]>>,
    /// Whether a database sequence's Bioseq has a source (`BdbRecord::has_source`).
    pub has_source: bool,
    pub iupac: Vec<u8>,
    /// The taxonomy database's texts of reading a database sequence
    /// (`seqmasks_io::bdb_reader::BdbRecord::texts`); none for a FASTA record.
    pub texts: Vec<String>,
}

/// `CMaskReader::GetNextSequence` of a source of sequences.
pub(super) trait SequenceSource {
    fn next_record(&mut self) -> Result<Option<Record>, Failure>;
    /// The lines that the source's database reader wrote to `cerr` and that were not written yet
    /// (`MaskBdbReader::take_cerr`); none for FASTA.
    fn take_cerr(&self) -> Vec<Vec<u8>> {
        Vec::new()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/seqmasks_io/mask_writer_blastdb_maskinfo.cpp:180-202
/// `x_GetWriter`: the writer of `-outfmt`, or `Hard masking can only be applied for fasta
/// output`.
///
/// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:116-164
/// (`-outfmt` takes only the nine values of its constraint, and the `seqloc_asn1_binary` branch
/// opens the stream in binary mode, which changes nothing on POSIX.)
fn writer(options: &Options<'_>) -> Result<MaskWriter, Failure> {
    if options.hard_masking && options.outfmt != "fasta" {
        return Err(Failure::Std(
            "Hard masking can only be applied for fasta output".to_string(),
        ));
    }
    let mask_info = |serial| {
        let parameters = format!(
            "window={}; level={}; linker={}",
            options.window, options.level, options.linker
        );
        MaskWriter::mask_info(
            Some(serial),
            2,
            FilterProgram::Dust,
            parameters.into_bytes(),
        )
    };
    Ok(match options.outfmt {
        "interval" => MaskWriter::Interval,
        "acclist" => MaskWriter::Tabular,
        "fasta" => MaskWriter::fasta(options.hard_masking),
        "seqloc_asn1_bin" => MaskWriter::SeqLoc(Serial::AsnBinary),
        "seqloc_asn1_text" => MaskWriter::SeqLoc(Serial::AsnText),
        "seqloc_xml" => MaskWriter::SeqLoc(Serial::Xml),
        "maskinfo_asn1_bin" => mask_info(Serial::AsnBinary),
        "maskinfo_asn1_text" => mask_info(Serial::AsnText),
        "maskinfo_xml" => mask_info(Serial::Xml),
        other => unreachable!("-outfmt {other} passed its constraint"),
    })
}

/// `CDustMaskApplication::Run` after the arguments: `stdin` is the standard input, which the
/// FASTA reader of `-in -` reads (`CMaskFastaReader`). The `maskinfo_*` writer writes its object even when the run
/// fails after the writer was made (its destructor runs as the exception leaves `Run`).
///
/// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:276-317
pub(super) fn run(
    options: &Options<'_>,
    stdin: &mut Cin<'_>,
    out: &mut OutputFile<'_>,
    diag: &mut Diag,
) -> Result<(), Failure> {
    let (mut writer, source) = started(options, stdin)?;
    // A failed write leaves NCBI's stream bad, and the text writers go on silently (exit 0):
    // `out` drops the bytes after the first failed write.
    let result = source.and_then(|source| masks_of_input(options, source, &mut writer, out, diag));
    finish(writer, out, diag, result, options.outfmt)
}

/// The reader of `-in` (`reader`).
type Source<'a> = Box<dyn SequenceSource + 'a>;

// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:288-290
/// The first steps of `run` after `-out` (`app::output`), which LOSAT Web's check takes too
/// (`check`; line NP WW4f, 2026-11-28): the writer of `-outfmt` made (`writer`), then `-in`
/// opened and its reader made (`reader`), whose failure the writer outlives (`run` gives it to
/// `finish`, which writes the writer's object first).
fn started<'a>(
    options: &Options<'_>,
    stdin: &'a mut Cin<'_>,
) -> Result<(MaskWriter, Result<Source<'a>, Failure>), Failure> {
    let writer = writer(options)?;
    Ok((writer, reader(options, stdin)))
}

// No NCBI counterpart: LOSAT Web's check of the words (line NP WW4f, 2026-11-28).
/// `run` up to where it reads the input past its start (`started`): the failure that `run` gets
/// there. The writer's object, which `finish` writes to `-out` for that failure, is the run's.
pub(super) fn check(options: &Options<'_>, stdin: &mut Cin<'_>) -> Result<(), Failure> {
    started(options, stdin)?.1.map(drop)
}

fn masks_of_input(
    options: &Options<'_>,
    mut source: Source<'_>,
    writer: &mut MaskWriter,
    out: &mut OutputFile<'_>,
    diag: &mut Diag,
) -> Result<(), Failure> {
    diag.cerr_lines(source.take_cerr());
    let level = options.level as u32;
    let window = options.window as u32;
    let linker = options.linker as u32;
    loop {
        let next = source.next_record();
        diag.cerr_lines(source.take_cerr());
        let Some(record) = next? else {
            break;
        };
        post_read_texts(&record.texts, diag)?;
        if record.iupac.is_empty() {
            continue;
        }
        let mask = dust_masks_skip_ns(&record.iupac, level, window, linker);
        let seq = MaskedBioseq {
            ids: &record.ids,
            handle_seq_id: None,
            title: record.title.as_deref(),
            taxname: record.taxname.as_ref(),
            has_source: record.has_source,
            iupac: &record.iupac,
            protein: false,
        };
        writer.print(&seq, &mask, options.parse_seqids, out, diag)?;
        serial_write_failure(out, options.outfmt)?;
    }
    Ok(())
}

/// `x_GetReader`: `CMaskFastaReader` of `-in`, `CMaskBDBReader` of the database `-in`, or
/// `Unknown input format`.
///
/// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:167-182
///
/// `-in` is opened here, as `x_GetReader` asks for it (`AsInputFile`, fasta input only), after
/// the writer: an `-in` that does not open still lets a `maskinfo_*` writer write its object.
fn reader<'a>(
    options: &Options<'_>,
    stdin: &'a mut Cin<'_>,
) -> Result<Box<dyn SequenceSource + 'a>, Failure> {
    match &*options.infmt {
        b"fasta" => {
            let input = open_input_file("in", options.input, stdin).map_err(Failure::Arg)?;
            super::fasta::source(input, options.parse_seqids)
        }
        b"blastdb" => {
            let reader = MaskBdbReader::open(
                &crate::utils::os_bytes::os_str_bytes(options.input),
                SeqType::Nucleotide,
                options.database,
                prints_title(options.outfmt),
                super::PROGRAM,
            );
            Ok(Box::new(reader.map_err(database_failure)?))
        }
        _ => Err(Failure::Std("Unknown input format".to_string())),
    }
}

/// `CMaskBDBReader` of a nucleotide database.
impl SequenceSource for MaskBdbReader {
    fn take_cerr(&self) -> Vec<Vec<u8>> {
        MaskBdbReader::take_cerr(self)
    }

    fn next_record(&mut self) -> Result<Option<Record>, Failure> {
        let record = MaskBdbReader::next_record(self).map_err(database_failure)?;
        // NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:292-296
        // dustmasker asks each Seq-entry for its Bioseq set: the empty one of an OID without a
        // Bioseq ends the run there, after the output of the earlier sequences (probes
        // dust_omnx_int and dust_ntall_fasta of line RG D1b-2, exit status 3).
        // windowmasker's masking skips such an entry (`windowmasker::work`); segmasker's too.
        if record
            .as_ref()
            .is_some_and(|record| record.residues.is_empty())
        {
            return Err(Failure::Ncbi(unset_seq_entry(SeqEntryAsked::Set)));
        }
        Ok(record.map(|record| Record {
            ids: record.ids,
            title: Some(record.title),
            taxname: record.taxname,
            has_source: record.has_source,
            iupac: record.residues,
            texts: record.texts,
        }))
    }
}
