//! The `Blast4-archive` document, written element by element to the sink.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/build_archive.cpp:84-152
//! (`s_BuildArchiveAll`: the request of the search strategy with the version as `ident`,
//! the results with the alignments of every query of the batch, the masks, the Karlin
//! blocks and statistics of the batch's first query, then the messages).
//!
//! ```text
//! Blast4-archive ::= {
//!   request { ident "2.17.0+", body queue-search { program, service, queries bioseq-set,
//!             subject, algorithm-options, program-options } },
//!   results { alignments, masks, ka-blocks, search-stats },
//!   messages { ... } }
//! ```
//! LOSAT holds no more than NCBI does for a batch: the encoder's buffer holds the line that is
//! being written and everything else has gone to the sink (`Encoder::flush_to`).

use std::io::Write;

use anyhow::Result;

use super::bioseq::{write_bioseq, write_seq_loc, BioseqInput};
use super::fields;
use super::masks::{write_mask, MaskEntry};
use super::options::{Param, ParamValue};
use super::{ArchiveEncoding, ArchiveHandle};
use crate::report::diag_log::Message;
use crate::report::serial::asn_ber::AsnBinaryEncoder;
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::write::ValueWriter;
use crate::report::serial::encoder::{BufferPiece, Encoder, PassSink, ReplacedChar, Traced};
use crate::report::serial::pssm::PssmWithParameters;
use crate::report::serial::xml::XmlEncoder;

/// The bytes that an encoder holds before its buffer is handed to the sink (also
/// blast_formatter's Seq-annots, `blast_formatter::archive`).
pub(crate) const FLUSH_BYTES: usize = 32 * 1024;

/// A Karlin-Altschul block of the results (`Blast4-ka-block`); `-1` three times is the block
/// that does not exist.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KaBlock {
    pub lambda: f64,
    pub k: f64,
    pub h: f64,
    pub gapped: bool,
}

impl KaBlock {
    /// The block `s_Convert_to_CBlast_ka_block` writes for a missing `Blast_KarlinBlk`.
    pub fn missing(gapped: bool) -> Self {
        Self {
            lambda: -1.0,
            k: -1.0,
            h: -1.0,
            gapped,
        }
    }
}

/// The queries of a request (`Blast4-queries`): the batch's Bioseqs (a FASTA query's), or the
/// PSSM of a PSSM query (`-in_pssm`) as NCBI's application read it.
#[derive(Clone, Copy)]
pub enum RequestQueries<'a> {
    /// The batch's queries, in order.
    Bioseqs(&'a [BioseqInput<'a>]),
    /// The `PssmWithParameters` of psiblast's or tblastn's `-in_pssm`.
    Pssm(&'a PssmWithParameters),
}

/// The `-subject` records of a request, in order. Each is made a Bioseq where it is written, from the
/// record that the run holds, so that no list of the Bioseqs stands beside a set of many records.
pub trait SubjectBioseqs: Send + Sync {
    /// The number of records.
    fn count(&self) -> usize;
    /// The Bioseq of record `index`.
    fn bioseq(&self, index: usize) -> BioseqInput<'_>;
}

/// What the request of one query batch reads besides the run's options (`ArchiveRequest`): the
/// archive's and the search strategy's (`requests::RunRequests` makes it from the batch's
/// records).
#[derive(Clone, Copy)]
pub struct RequestInputs<'a> {
    /// The batch's queries.
    pub queries: RequestQueries<'a>,
    /// `-subject`: every subject (the request's `database` is `None` then); `None` for `-db`.
    pub subjects: Option<&'a dyn SubjectBioseqs>,
    /// The subject (an index of `subjects`) whose Bioseq the archive lists in the place of each
    /// subject, as NCBI's archive writer finds them in its scope (`db_subject::archive_listed`);
    /// `ArchiveListing::own`: each its own, as the search strategy lists them.
    pub listed_subjects: &'a crate::report::db_subject::ArchiveListing,
    /// The subjects (indices of `subjects`, ascending) that NCBI's scope finds as a query: the
    /// archive writes that query's Bioseq in the place of the Bioseq it lists for them
    /// (`write_subject`); empty (the usual run) when no subject is found.
    pub found_subjects: &'a [(u32, BioseqInput<'a>)],
    /// `RequiredStart` and `RequiredEnd` (0-based) of a `-query_loc` that is not the first
    /// query's whole length.
    pub required: Option<(i32, i32)>,
    /// The `LCaseMask` parameters, in order.
    pub lcase_masks: &'a [MaskEntry],
}

/// What one archive holds, besides the request's options (`ArchiveHandle::request`).
pub struct BatchArchive<'a> {
    /// The batch's request.
    pub request: RequestInputs<'a>,
    /// The `masks` of the results.
    pub masks: &'a [MaskEntry],
    /// The ungapped and the gapped block of the batch's first query.
    pub ka_blocks: [KaBlock; 2],
    /// `search-stats`: the effective search space (written twice) and the length adjustment.
    pub search_space: i64,
    pub length_adjustment: i64,
    /// The batch's context 0 when the batch was searched, which its `EffectiveSearchSpace`
    /// option reads (`RequestLength::space`).
    pub searched_space: Option<SearchedContext0>,
    /// psiblast's round (`ArchiveRound`); `None` for the other programs.
    pub round: Option<ArchiveRound>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-276
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,492-496,540-544
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
/// What psiblast's and deltablast's archive of one round sets in its request beyond the run's
/// (`WriteArchive` with the round's number, after the round's search): the `Web_StepNumber` format
/// option is the round's number with `-db` (`BlastBuildArchive`'s `num_iters`; the bl2seq archive
/// of `-subject` has none), a PSSM search's set-up leaves its own composition-based mode in the
/// options (`PsiBlastSetupScoreBlock` resets 2 and 3 to 1 for the query's later rounds;
/// `algorithm::psiblast::in_pssm::position_based_mode`), and `takes_messages` records whether the
/// application passes its saved messages into `WriteArchive` and calls `ResetMessages` after it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ArchiveRound {
    /// `itr.GetIterationNumber()`, from 1 (0 for one-round deltablast).
    pub number: i32,
    /// The `CompositionBasedStats` option of a PSSM search (`None`: the command line's).
    pub comp_based_stats: Option<i32>,
    /// Whether the archive takes the messages saved since the last archive and calls
    /// `ResetMessages` after it returns: psiblast's rounds and deltablast's round 1
    /// (`WriteArchive` with the handler's messages, then `ResetMessages`); deltablast's later
    /// rounds (`deltablast_app.cpp:540-544`) write none and do not reset, leaving prior messages
    /// and posts made during the write (including `Close`'s 802.4 when only `Close` fails) for
    /// the next archive or the error archive (`write_error_archive`).
    pub takes_messages: bool,
}

/// What the `EffectiveSearchSpace` option of a searched batch reads of the batch's context 0
/// (`RequestLength::space`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SearchedContext0 {
    /// The search's effective search space of the context (`-searchsp` in an invalid one too).
    pub space: i64,
    /// The context's query length, 0 for an invalid context.
    pub query_length: i64,
}

/// The encoder, the sink and the first I/O error: the documents are written by calls that
/// do not return one.
pub struct ArchiveOut<'s, E: Encoder> {
    pub enc: E,
    sink: &'s mut dyn Write,
    io_error: Option<std::io::Error>,
}

impl<'s, E: Encoder> ArchiveOut<'s, E> {
    /// The encoder `enc` over `sink`.
    fn new(enc: E, sink: &'s mut dyn Write) -> Self {
        ArchiveOut {
            enc,
            sink,
            io_error: None,
        }
    }

    /// Runs `write` with the encoder and a function that hands the encoder's final bytes to
    /// the sink once enough have gathered (`FLUSH_BYTES`; the writers call it after each element
    /// of a long list and between the parts of a long OCTET STRING); after a failed hand-on it
    /// drops them (`Encoder::drop_final`: NCBI's stream writes nothing more, and the rest of the
    /// document holds no more memory than before).
    pub fn write_with<R>(&mut self, write: impl FnOnce(&mut E, &mut dyn FnMut(&mut E)) -> R) -> R {
        let ArchiveOut {
            enc,
            sink,
            io_error,
        } = self;
        let mut flush = |enc: &mut E| {
            if enc.buffered() < FLUSH_BYTES {
                return;
            }
            if io_error.is_some() {
                enc.drop_final();
            } else if let Err(error) = enc.flush_to(&mut **sink, false) {
                *io_error = Some(error);
            }
        };
        write(enc, &mut flush)
    }

    pub(super) fn finish(mut self) -> Result<()> {
        if self.io_error.is_none() {
            if let Err(error) = self.enc.flush_to(self.sink, true) {
                self.io_error = Some(error);
            }
        }
        if let Some(error) = self.enc.error() {
            return Err(error.into());
        }
        match self.io_error {
            Some(error) => Err(error.into()),
            None => Ok(()),
        }
    }
}

impl<E: Encoder, P: FnMut(&ReplacedChar) -> std::io::Result<()>> ArchiveOut<'_, Traced<E, P>> {
    /// `finish` of a document whose stream threw (`encoder::NullElement`, the application
    /// `application`): the sink gets the bytes that NCBI's stream flushed (with a post function,
    /// each replaced byte posted after the bytes NCBI had written before it), `collect` the bytes
    /// replaced before the throw that no post function posted, then NCBI's error ends the request
    /// (`cli::NativeError::thrown`).
    fn finish_thrown(
        mut self,
        collect: impl FnOnce(&[ReplacedChar]) -> std::io::Result<()>,
        application: &str,
        thrown: &crate::report::serial::encoder::Thrown,
    ) -> Result<()> {
        if self.io_error.is_none() {
            if let Err(error) = self.enc.flush_to(self.sink, true) {
                self.io_error = Some(error);
            }
        }
        let replaced = self.enc.take_replaced_chars();
        if !replaced.is_empty() {
            collect(&replaced)?;
        }
        match self.io_error {
            Some(error) => Err(error.into()),
            None => Err(crate::cli::NativeError::thrown(application, thrown).into()),
        }
    }

    /// The writes of NCBI's buffer of the document (`Traced::pieces`), its last bytes handed to the
    /// sink first.
    fn into_pieces(mut self) -> std::io::Result<Vec<BufferPiece>> {
        self.enc.flush_to(self.sink, true)?;
        Ok(self.enc.pieces().to_vec())
    }

    /// `finish` of an archive written through `Traced` with a post function, or `finish_thrown`
    /// where its stream threw: then the error is NCBI's (`cli::NativeError`), which no other
    /// error of `finish` is.
    fn finish_archive(mut self, application: &str) -> Result<()> {
        match self.enc.take_thrown() {
            Some(thrown) => self.finish_thrown(|_| Ok(()), application, &thrown),
            None => self.finish(),
        }
    }
}

/// The Seq-aligns of a batch: written as the elements of the `alignments` list, `flush` after
/// each (`ArchiveOut::write_with`).
pub trait AlignSource {
    fn write<E: Encoder>(&mut self, enc: &mut E, flush: &mut dyn FnMut(&mut E)) -> Result<()>;
}

/// The `queries` of a request (`Blast4-queries`): the variant and the count of its elements.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum QueryList {
    /// `pssm`: the one PSSM.
    Pssm,
    /// `seq-loc-list` of so many Seq-locs.
    SeqLocs(usize),
    /// `bioseq-set` of so many Bioseqs (each the `seq` of a `Seq-entry`).
    Bioseqs(usize),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:352-364,555-560,609-656
/// What the `queue-search` request of an archive or a search strategy holds
/// (`write_request_body`, the one writer of the request, as NCBI's `CExportStrategy` is): the
/// search programs' request of a query batch (`BatchRequest`) and blast_formatter's request
/// rebuilt from the archive it read (`blast_formatter::archive_out`).
pub(crate) trait RequestSource {
    /// The request's `program` and `service`.
    fn program_and_service(&self) -> (&str, &str);
    /// The variant of its `queries` and their count.
    fn queries(&self) -> QueryList;
    /// The PSSM, the Seq-loc or the Bioseq `index` of the queries (`queries` their list). A value
    /// that nests to any depth (one read from a file) is written by the writer that calls
    /// `hand_on`, the request's `flush`, inside it (`asn_types::write::ValueWriter::write`), and
    /// so is a long `Seq-data` of octets (`encoder::write_octets`).
    fn write_query<E: Encoder>(
        &self,
        enc: &mut E,
        queries: QueryList,
        index: usize,
        hand_on: &mut dyn FnMut(&mut E),
    );
    /// The `database` subject; `None` for the `sequences` subject.
    fn database(&self) -> Option<&[u8]>;
    /// The count of the `sequences` subject's Bioseqs.
    fn subjects(&self) -> usize;
    /// The subject's Bioseq `index` (`hand_on` as for `write_query`).
    fn write_subject<E: Encoder>(&self, enc: &mut E, index: usize, hand_on: &mut dyn FnMut(&mut E));
    /// The parameters of `algorithm-options` (each `write_param`).
    fn write_algorithm_options<E: Encoder>(&self, enc: &mut E);
    /// Whether the request has `program-options`, and its parameters.
    fn has_program_options(&self) -> bool;
    fn write_program_options<E: Encoder>(&self, enc: &mut E);
    /// The `Web_StepNumber` of `format-options`.
    fn step_number(&self) -> Option<i32>;
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/build_archive.cpp:84-152
/// What the `results` of an archive hold (`write_archive_document`, the one writer of the
/// archive, as NCBI's `s_BuildArchiveAll` is): the search programs' results of a batch
/// (`BatchResults`) and blast_formatter's results read from the archive.
pub(crate) trait ResultsSource {
    /// The Seq-aligns, each an element of the `alignments` list, `flush` after each (or, for
    /// blast_formatter's Seq-aligns as read, before a step of their writer: inside one too).
    fn write_alignments<E: Encoder>(
        &mut self,
        enc: &mut E,
        flush: &mut dyn FnMut(&mut E),
    ) -> Result<()>;
    /// The count of the `masks`, and the `Blast4-mask` `index`.
    fn masks(&self) -> usize;
    fn write_mask<E: Encoder>(&self, enc: &mut E, index: usize);
    /// The ungapped and the gapped block.
    fn ka_blocks(&self) -> [KaBlock; 2];
    /// `search-stats`: the effective search space (written twice) and the length adjustment.
    fn search_stats(&self) -> (i64, i64);
}

pub(crate) fn write_param<E: Encoder>(enc: &mut E, param: &Param) {
    enc.element();
    enc.begin_sequence("Blast4-parameter");
    enc.member("name", 0);
    enc.visible_str(param.name().as_bytes());
    enc.end_member();
    enc.member("value", 1);
    let value_type = param.value.value_type();
    enc.variant("Blast4-value", value_type.variant(), value_type.tag());
    match &param.value {
        ParamValue::Evalue(value) => {
            enc.variant("Blast4-cutoff", "e-value", 0);
            enc.real(*value);
            enc.end_variant();
        }
        ParamValue::Integer(value) => enc.int(*value),
        ParamValue::BigInteger(value) => enc.big_int(*value),
        ParamValue::Boolean(value) => enc.boolean(*value),
        ParamValue::Real(value) => enc.real(*value),
        ParamValue::Str(value) => enc.visible_str(value),
        ParamValue::IntegerList(values) => {
            enc.begin_list(false);
            for &value in values {
                enc.element();
                enc.int(value);
            }
            enc.end_list();
        }
        // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:493-497
        ParamValue::StrandType(value) => enc.enumerated(
            match value {
                1 => "forward-strand",
                2 => "reverse-strand",
                _ => "both-strands",
            },
            *value,
        ),
        // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:512
        ParamValue::BigIntegerList(values) => {
            enc.begin_list(false);
            for &value in values {
                enc.element();
                enc.big_int(value);
            }
            enc.end_list();
        }
    }
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
}

fn write_messages<E: Encoder>(enc: &mut E, messages: &[Message]) {
    enc.member("messages", 2);
    enc.begin_list(false);
    for (code, text) in messages {
        enc.element();
        enc.begin_sequence("Blast4-error");
        enc.member("code", 0);
        enc.int(*code);
        enc.end_member();
        enc.member("message", 1);
        enc.visible_str(text);
        enc.end_member();
        enc.end_sequence();
    }
    enc.end_list();
    enc.end_member();
}

pub(crate) fn write_ka_block<E: Encoder>(enc: &mut E, block: &KaBlock) {
    enc.element();
    enc.begin_sequence("Blast4-ka-block");
    enc.member("lambda", 0);
    enc.real(block.lambda);
    enc.end_member();
    enc.member("k", 1);
    enc.real(block.k);
    enc.end_member();
    enc.member("h", 2);
    enc.real(block.h);
    enc.end_member();
    enc.member("gapped", 3);
    enc.boolean(block.gapped);
    enc.end_member();
    enc.end_sequence();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:352-364
/// Writes the `body` member of a `Blast4-request`: the `queue-search` request of `request`. The
/// archive (`write_archive_document`) and the search strategy file
/// (`strategy::StrategyExport::write_request`) share it, as NCBI builds both with
/// `CExportStrategy`; `flush` hands the encoder's final bytes on after each element of a list and
/// between the parts of a long OCTET STRING.
pub(crate) fn write_request_body<E: Encoder, R: RequestSource>(
    enc: &mut E,
    flush: &mut dyn FnMut(&mut E),
    request: &R,
) {
    let (program, service) = request.program_and_service();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:535-560
    // A request of a PSSM is a `psi` request whatever its handle's service (`x_Process_Pssm`):
    // also psiblast `-phi_pattern`'s later rounds, whose handle is PHI-BLAST's (item PS8b).
    let service = match request.queries() {
        QueryList::Pssm => "psi",
        _ => service,
    };
    enc.member("body", 1);
    enc.variant("Blast4-request-body", "queue-search", 8);
    enc.begin_sequence("Blast4-queue-search-request");
    enc.member("program", 0);
    enc.visible_str(program.as_bytes());
    enc.end_member();
    enc.member("service", 1);
    enc.visible_str(service.as_bytes());
    enc.end_member();

    enc.member("queries", 2);
    match request.queries() {
        QueryList::Pssm => {
            enc.variant("Blast4-queries", "pssm", 0);
            request.write_query(enc, QueryList::Pssm, 0, flush);
            enc.end_variant();
            flush(enc);
        }
        list @ QueryList::SeqLocs(count) => {
            enc.variant("Blast4-queries", "seq-loc-list", 1);
            enc.begin_list(false);
            for index in 0..count {
                enc.element();
                request.write_query(enc, list, index, flush);
                flush(enc);
            }
            enc.end_list();
            enc.end_variant();
        }
        list @ QueryList::Bioseqs(count) => {
            enc.variant("Blast4-queries", "bioseq-set", 2);
            enc.begin_sequence("Bioseq-set");
            enc.member("seq-set", 7);
            enc.begin_list(false);
            for index in 0..count {
                enc.element();
                enc.variant("Seq-entry", "seq", 0);
                request.write_query(enc, list, index, flush);
                enc.end_variant();
                flush(enc);
            }
            enc.end_list();
            enc.end_member();
            enc.end_sequence();
            enc.end_variant();
        }
    }
    enc.end_member();

    enc.member("subject", 3);
    match request.database() {
        Some(name) => {
            enc.variant("Blast4-subject", "database", 0);
            enc.visible_str(name);
        }
        None => {
            enc.variant("Blast4-subject", "sequences", 1);
            enc.begin_list(false);
            for index in 0..request.subjects() {
                enc.element();
                request.write_subject(enc, index, flush);
                flush(enc);
            }
            enc.end_list();
        }
    }
    enc.end_variant();
    enc.end_member();

    enc.member("algorithm-options", 5);
    enc.begin_named("Blast4-parameters");
    enc.begin_list(false);
    request.write_algorithm_options(enc);
    enc.end_list();
    enc.end_named();
    enc.end_member();
    if request.has_program_options() {
        enc.member("program-options", 6);
        enc.begin_named("Blast4-parameters");
        enc.begin_list(false);
        request.write_program_options(enc);
        enc.end_list();
        enc.end_named();
        enc.end_member();
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:745-755
    if let Some(step) = request.step_number() {
        enc.member("format-options", 7);
        enc.begin_named("Blast4-parameters");
        enc.begin_list(false);
        write_param(
            enc,
            &Param::new(fields::WEB_STEP_NUMBER, ParamValue::Integer(step)),
        );
        enc.end_list();
        enc.end_named();
        enc.end_member();
    }
    enc.end_sequence();
    enc.end_variant();
    enc.end_member();
}

/// The search programs' request of one query batch: the run's request, the batch's inputs, what
/// the options handle holds beyond the command line's options when the request is written
/// (`sets`: `OptionsHandle::request_sets`, the `EffectiveSearchSpace` option the batches before
/// left, RPS's database length and `.aux` costs, ...) and the database's list and masking
/// (`database_params`).
struct BatchRequest<'a> {
    request: &'a super::ArchiveRequest,
    batch: &'a RequestInputs<'a>,
    sets: &'a [Param],
    database_params: &'a [Param],
}

impl RequestSource for BatchRequest<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:536-561
    // A PSSM request switches `service` (including deltablast's `"delta_blast"`) to `"psi"`.
    fn program_and_service(&self) -> (&str, &str) {
        if matches!(self.batch.queries, RequestQueries::Pssm(_)) {
            (self.request.program, "psi")
        } else {
            (self.request.program, self.request.service)
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:609-617,648-655
    /// The batch's Seq-locs where each query has one, else its Bioseqs; or the PSSM.
    fn queries(&self) -> QueryList {
        match self.batch.queries {
            RequestQueries::Bioseqs(queries) => {
                if queries.iter().all(|query| query.seq_loc.is_some()) {
                    QueryList::SeqLocs(queries.len())
                } else {
                    QueryList::Bioseqs(queries.len())
                }
            }
            RequestQueries::Pssm(_) => QueryList::Pssm,
        }
    }

    fn write_query<E: Encoder>(
        &self,
        enc: &mut E,
        list: QueryList,
        index: usize,
        hand_on: &mut dyn FnMut(&mut E),
    ) {
        match self.batch.queries {
            RequestQueries::Bioseqs(queries) => match (list, &queries[index].seq_loc) {
                (QueryList::SeqLocs(_), Some(loc)) => write_seq_loc(enc, loc),
                _ => write_bioseq(enc, &queries[index], hand_on),
            },
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:555-560
            // The object that the application read (`x_Process_Pssm` takes the application's
            // `CRef`, serialized at once), written with the request's encoder.
            RequestQueries::Pssm(pssm) => {
                crate::report::serial::pssm::write_value(enc, pssm, hand_on)
            }
        }
    }

    fn database(&self) -> Option<&[u8]> {
        self.request.database.as_deref()
    }

    fn subjects(&self) -> usize {
        self.batch.subjects.map_or(0, |subjects| subjects.count())
    }

    /// The subject of the command line that the archive lists for the subject `index`: the
    /// record's Bioseq (`BioseqInput`), or the strategy's own (`ArchiveRequest::subjects`).
    fn write_subject<E: Encoder>(
        &self,
        enc: &mut E,
        index: usize,
        hand_on: &mut dyn FnMut(&mut E),
    ) {
        let listed = self.batch.listed_subjects.listed(index);
        let found = self.batch.found_subjects;
        // NCBI's scope gives the slot the found query's Bioseq where the subject's own id finds a
        // query (`index`: its own id wins), else where the record the archive lists in its place
        // does (`listed`, NCBI probe P1 of X7-6c); else the listed record's own Bioseq.
        let query = if found.is_empty() {
            None
        } else {
            let at = |subject: usize| {
                found
                    .binary_search_by_key(&(subject as u32), |&(subject, _)| subject)
                    .ok()
            };
            at(index).or_else(|| at(listed))
        };
        match (query, &self.request.subjects) {
            (Some(at), _) => write_bioseq(enc, &found[at].1, hand_on),
            (None, Some(bioseqs)) => {
                debug_assert_eq!(bioseqs.len(), self.subjects());
                write_read(enc, V::new(named::BIOSEQ, &bioseqs[listed]), hand_on);
            }
            (None, None) => {
                let subjects = self
                    .batch
                    .subjects
                    .expect("a listed subject has its record");
                write_bioseq(enc, &subjects.bioseq(listed), hand_on);
            }
        }
    }

    /// The command line's parameters with what the handle holds (`sets`), applied onto them as
    /// NCBI's `x_AttachValue` applied them: a parameter of the command line is replaced in its
    /// place (`-searchsp` keeps its place with the batch's value, `-searchsp 0` too), the others
    /// follow in their order.
    fn write_algorithm_options<E: Encoder>(&self, enc: &mut E) {
        let sets = self.sets;
        let set = |name: &str| sets.iter().find(|param| param.name() == name);
        for param in &self.request.algorithm {
            write_param(enc, set(param.name()).unwrap_or(param));
        }
        for param in sets.iter().filter(|param| {
            !self
                .request
                .algorithm
                .iter()
                .any(|recorded| recorded.name() == param.name())
        }) {
            write_param(enc, param);
        }
    }

    fn has_program_options(&self) -> bool {
        self.batch.required.is_some()
            || !self.batch.lcase_masks.is_empty()
            || !self.database_params.is_empty()
    }

    /// The query's range and masks, then the database's list and masking.
    fn write_program_options<E: Encoder>(&self, enc: &mut E) {
        if let Some((start, end)) = self.batch.required {
            for (field, value) in [(fields::REQUIRED_START, start), (fields::REQUIRED_END, end)] {
                write_param(enc, &Param::new(field, ParamValue::Integer(value)));
            }
        }
        for mask in self.batch.lcase_masks {
            enc.element();
            enc.begin_sequence("Blast4-parameter");
            enc.member("name", 0);
            enc.visible_str(fields::L_CASE_MASK.name().as_bytes());
            enc.end_member();
            enc.member("value", 1);
            let value_type = fields::L_CASE_MASK.value_type();
            enc.variant("Blast4-value", value_type.variant(), value_type.tag());
            write_mask(enc, mask);
            enc.end_variant();
            enc.end_member();
            enc.end_sequence();
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:318-320
        // The database's list and masking come after the parameters of the query
        // (search_strategy.cpp:480-516: `TaxidList` or `NegativeTaxidList`, then
        // `DbFilteringAlgorithmKey` or `DbFilteringAlgorithmId`, then `SubjectMaskingType`).
        for param in self.database_params {
            write_param(enc, param);
        }
    }

    fn step_number(&self) -> Option<i32> {
        self.request.step_number
    }
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// A value of a file as read (a query or subject Bioseq, a Seq-loc, the PSSM), written by the
/// one writer of blast_formatter's Seq-aligns too, which calls `hand_on` (the request's `flush`)
/// before a step, and between the parts of an OCTET STRING, once the encoder holds `FLUSH_BYTES`:
/// a value nested to any depth or with a long `Seq-data` of octets is handed on while it is
/// written, not held whole.
pub(crate) fn write_read<E: Encoder>(enc: &mut E, value: V<'_>, hand_on: &mut dyn FnMut(&mut E)) {
    ValueWriter::new().write(enc, value.ty, value.value, FLUSH_BYTES, hand_on);
}

/// The search programs' results of one query batch: its Seq-aligns, masks, blocks and statistics.
struct BatchResults<'a, A> {
    batch: &'a BatchArchive<'a>,
    aligns: &'a mut A,
}

impl<A: AlignSource> ResultsSource for BatchResults<'_, A> {
    fn write_alignments<E: Encoder>(
        &mut self,
        enc: &mut E,
        flush: &mut dyn FnMut(&mut E),
    ) -> Result<()> {
        self.aligns.write(enc, flush)
    }

    fn masks(&self) -> usize {
        self.batch.masks.len()
    }

    fn write_mask<E: Encoder>(&self, enc: &mut E, index: usize) {
        write_mask(enc, &self.batch.masks[index]);
    }

    fn ka_blocks(&self) -> [KaBlock; 2] {
        self.batch.ka_blocks
    }

    fn search_stats(&self) -> (i64, i64) {
        (self.batch.search_space, self.batch.length_adjustment)
    }
}

/// Writes the `Blast4-archive` document of `request` and `results`, then `messages` (none:
/// no `messages` member): the search programs' and blast_formatter's `-outfmt 11`.
pub(crate) fn write_archive_document<E: Encoder, R: RequestSource, S: ResultsSource>(
    enc: &mut E,
    flush: &mut dyn FnMut(&mut E),
    request: &R,
    results: &mut S,
    messages: &[Message],
) -> Result<()> {
    enc.begin_document("Blast4-archive");
    enc.begin_sequence("Blast4-archive");
    enc.member("request", 0);
    enc.begin_sequence("Blast4-request");
    enc.member("ident", 0);
    // The request's `ident`: NCBI's `CBlastVersion::Print()`, LOSAT's version (`wording::LOSAT_VERSION`).
    enc.visible_str(crate::wording::LOSAT_VERSION.as_bytes());
    enc.end_member();
    write_request_body(enc, flush, request);
    enc.end_sequence();
    enc.end_member();

    enc.member("results", 1);
    enc.begin_sequence("Blast4-get-search-results-reply");
    enc.member("alignments", 0);
    enc.begin_named("Seq-align-set");
    enc.begin_list(true);
    results.write_alignments(enc, flush)?;
    enc.end_list();
    enc.end_named();
    enc.end_member();

    enc.member("masks", 2);
    enc.begin_list(false);
    for index in 0..results.masks() {
        enc.element();
        results.write_mask(enc, index);
        flush(enc);
    }
    enc.end_list();
    enc.end_member();

    enc.member("ka-blocks", 3);
    enc.begin_list(false);
    for block in &results.ka_blocks() {
        write_ka_block(enc, block);
    }
    enc.end_list();
    enc.end_member();

    let (search_space, length_adjustment) = results.search_stats();
    enc.member("search-stats", 4);
    enc.begin_list(false);
    for text in [
        format!("Effective search space: {search_space}"),
        format!("Effective search space used: {search_space}"),
        format!("Length adjustment: {length_adjustment}"),
    ] {
        enc.element();
        enc.visible_str(text.as_bytes());
    }
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
    enc.end_member();

    if !messages.is_empty() {
        write_messages(enc, messages);
    }
    enc.end_sequence();
    enc.end_document();
    Ok(())
}

/// Writes the `Blast4-request` of one query batch as a document of its own: the search strategy
/// file's (`-export_search_strategy`). NCBI's applications give `CExportStrategy` no client id
/// (blast_app_util.cpp:335-337), so the request has no `ident`.
fn write_strategy_document<E: Encoder>(out: &mut ArchiveOut<'_, E>, request: &BatchRequest<'_>) {
    out.write_with(|enc, flush| {
        enc.begin_document("Blast4-request");
        enc.begin_sequence("Blast4-request");
        write_request_body(enc, flush, request);
        enc.end_sequence();
        enc.end_document();
    });
}

// No NCBI counterpart: carries an encoded `Blast4-request` together with its `COStreamBuffer`
// `BufferPiece` writes and `803.7` posts from batch encoding to `ostream::StrategyStream`.
/// One encoded `Blast4-request` of `-export_search_strategy` (`encode_strategy_request`):
/// the ASN.1 text bytes, NCBI's `COStreamBuffer` pieces (`BufferPiece`), NCBI's `803.7` posts
/// paired with the bytes `COStreamBuffer` had written before each post, and any `NullElement`
/// exception raised before the document completed.
pub(super) struct EncodedStrategyRequest {
    pub(super) bytes: Vec<u8>,
    /// NCBI's writes of its buffer (those before the throw where its stream threw).
    pub(super) pieces: Vec<crate::report::serial::encoder::BufferPiece>,
    pub(super) posts: Vec<(u64, Vec<u8>)>,
    pub(super) thrown: Option<crate::cli::NativeError>,
    /// How NCBI's stream ended the request (`ostream::DocumentEnd::of` its throw).
    pub(super) end: crate::report::ostream::DocumentEnd,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:635-651
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:366-369
/// Encodes the search strategy's `Blast4-request` of one query batch (`write_strategy_document`)
/// in ASN.1 text through `Traced`, recording NCBI's `COStreamBuffer` pieces (`BufferPiece`) and
/// `803.7` posts (`Traced::take_posted`) so `ostream::StrategyStream` can feed each piece into
/// NCBI's 8,191-byte file buffer at the batch's start.
pub(super) fn encode_strategy_request(
    request: &super::ArchiveRequest,
    batch: &RequestInputs<'_>,
    sets: &[Param],
    database_params: &[Param],
) -> Result<EncodedStrategyRequest> {
    let mut bytes = Vec::new();
    let mut buf = Vec::new();
    let (pieces, posts, thrown, end) = {
        let mut out = ArchiveOut::new(Traced::new(AsnTextEncoder::new(&mut buf), 0), &mut bytes);
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:661-679
        // The strategy's subjects are the subject factory's records as read: each its own.
        let batch = &RequestInputs {
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            ..*batch
        };
        let source = BatchRequest {
            request,
            batch,
            sets,
            database_params,
        };
        write_strategy_document(&mut out, &source);
        let thrown = out.enc.take_thrown();
        let end = crate::report::ostream::DocumentEnd::of(thrown.as_deref());
        let pieces = out.enc.pieces().to_vec();
        if thrown.is_some() {
            out.enc.flush_to(out.sink, true)?;
        } else if let Some(error) = out.enc.error() {
            return Err(error.into());
        }
        let posts = out
            .enc
            .take_posted()
            .into_iter()
            .map(|posted| {
                (
                    posted.written,
                    posted.replaced.post(Some(request.application)),
                )
            })
            .collect();
        if let Some(thrown) = thrown {
            (
                pieces,
                posts,
                Some(crate::cli::NativeError::thrown(
                    request.application,
                    &thrown,
                )),
                end,
            )
        } else {
            out.finish()?;
            (pieces, posts, None, end)
        }
    };
    Ok(EncodedStrategyRequest {
        bytes,
        pieces,
        posts,
        thrown,
        end,
    })
}

fn write_error_document<E: Encoder>(out: &mut ArchiveOut<'_, E>, messages: &[Message]) {
    out.enc.begin_document("Blast4-archive");
    out.enc.begin_sequence("Blast4-archive");
    out.enc.member("request", 0);
    out.enc.begin_sequence("Blast4-request");
    out.enc.member("body", 1);
    out.enc
        .variant("Blast4-request-body", "get-request-info", 9);
    out.enc.begin_sequence("Blast4-get-request-info-request");
    out.enc.member("request-id", 0);
    out.enc.visible_str(b"Error");
    out.enc.end_member();
    out.enc.end_sequence();
    out.enc.end_variant();
    out.enc.end_member();
    out.enc.end_sequence();
    out.enc.end_member();
    out.enc.member("results", 1);
    out.enc.begin_sequence("Blast4-get-search-results-reply");
    out.enc.end_sequence();
    out.enc.end_member();
    if !messages.is_empty() {
        write_messages(&mut out.enc, messages);
    }
    out.enc.end_sequence();
    out.enc.end_document();
}

/// Writes the archive of one query batch to `sink` and takes the messages saved since the
/// previous archive. `ARCHIVE_FORMAT` values that NCBI does not write leave the sink
/// untouched. The document is written through `Traced` (NCBI's pieces of it, each one insertion),
/// and NCBI's posts of the bytes that its stream replaced go to `diagnostics` (`post_replaced`)
/// as NCBI writes them: each after the bytes of the document that NCBI's buffer had written to
/// the output by then (`Traced::posting`; NCBI's `cerr` is tied to `cout`).
///
/// The messages are NCBI's one list of the application's saved posts (`CBlastAppDiagHandler`):
/// when `ArchiveRound::takes_messages` is true (every search program and deltablast's round 1),
/// the archive holds a copy of the list, posts made while the archive is written are saved after
/// it, and the application's `ResetMessages` after a written archive empties it; where the write
/// throws, the list keeps the archive's messages and those posts for the error archive. When
/// `takes_messages` is false (deltablast's PSSM rounds 2+), NCBI omits the messages argument and
/// skips `ResetMessages`, so the archive holds no messages and earlier messages plus any posts
/// made during the write (including `Close`'s 802.4 when only `Close` fails) remain in the list.
///
/// The archive is one object of NCBI's object stream on the report's stream
/// (`ostream::Site::Serial`, `CBlastFormat::PrintArchive`: the archive inserted with `MSerial_AsnText`),
/// then `~CObjectOStream`'s flush. LOSAT inserts it as NCBI's pieces; where one fails at the device,
/// NCBI's pieces of the archive (a second encoding of it through `Traced`, `archive_pass`)
/// decide NCBI's end.
pub fn write_archive<A: AlignSource>(
    handle: &ArchiveHandle,
    batch: &BatchArchive<'_>,
    aligns: &mut A,
    sink: &mut dyn crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    use crate::report::ostream::Site;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:305-306
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:281-282
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:284-285
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:295-296,331-332
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:198-199
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:270-276,358-364
    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:218-219
    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:212-213
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:361-362,494-496,540-544
    // Every search application passes its saved messages into `WriteArchive` and empties them
    // with `ResetMessages` after it returns, except deltablast's PSSM rounds (round 2 and later
    // in `DoPsiBlastIterations`), which omit the messages argument and do not call
    // `ResetMessages`.
    let takes_messages = batch.round.is_none_or(|round| round.takes_messages);
    let messages = if takes_messages {
        handle.archive_messages()
    } else {
        Vec::new()
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:265-276
    // NCBI's exception leaves `WriteArchive` before the application's `ResetMessages` (a failed
    // write of the device, or the throw of its stream at a `NULL` list element,
    // `encoder::NullElement`): the archive's messages are saved still, in their order, and after
    // them the posts made while it was written before the throw (`post_replaced`; NCBI's handler
    // saves every post, blast_aux.cpp:1155-1172), for the error archive (`PrintErrorArchive` of
    // the application's `CATCH_ALL`).
    let failed = |error: anyhow::Error| {
        if takes_messages {
            handle.restore_messages(messages.clone());
        }
        error
    };
    sink.site(Site::Serial)
        .map_err(|error| failed(error.into()))?;
    // The object and `Close`'s flush: where a device write of either fails, NCBI's pieces of the
    // object decide NCBI's end.
    let written = write_archive_object(handle, batch, aligns, &messages, sink, diagnostics)
        .and_then(|()| sink.ncbi_flush().map_err(Into::into));
    let undecided = written
        .as_ref()
        .err()
        .and_then(|error| error.downcast_ref::<std::io::Error>())
        .is_some_and(crate::report::ostream::is_undecided_report_write_failure);
    if undecided {
        // An error of the second encoding is the write's, as the first's would be (no piece is
        // decided before the pass ends, `ReportWrite::resolve_object`).
        let mut pass_error = None;
        let resolved = sink.resolve_object(&mut |pass_sink: &mut dyn PassSink| {
            archive_pass(handle, batch, aligns, &messages, pass_sink).map_err(|error| {
                pass_error = Some(error);
                std::io::Error::other("the archive's second encoding failed")
            })
        });
        if let Some(error) = pass_error {
            return Err(failed(error));
        }
        resolved.map_err(|error| failed(error.into()))?;
        if !takes_messages {
            // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-324
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:540-544
            // Only `Close`'s flush failed (`resolve_object` posted 802.4 and returned without
            // throwing): without `ResetMessages`, NCBI's handler keeps that 802.4 post in the
            // list for the next archive or end-of-run error archive.
            handle.post(
                super::ERROR,
                crate::report::ostream::cannot_close_post(handle.request().application).as_bytes(),
            );
        }
    } else {
        written.map_err(failed)?;
    }
    if takes_messages {
        // `WriteArchive` returned (also where only `Close`'s flush failed): `ResetMessages` drops
        // the posts made while the archive was written.
        handle.reset_messages();
    }
    sink.site(Site::Report)?;
    Ok(())
}

/// NCBI's insertions of the archive of `batch` into the report's stream (`Traced::pieces`), given
/// to `sink`: the writes of its object stream's buffer, from a second encoding of the archive as
/// `write_archive_object` writes it (`with_search_archive`, with the `messages` of the first),
/// each before its bytes. The encoding hands them on where the first does (`FLUSH_BYTES`,
/// `Traced::pass_to`), so it holds as little as that one.
#[cold]
#[inline(never)]
fn archive_pass<A: AlignSource>(
    handle: &ArchiveHandle,
    batch: &BatchArchive<'_>,
    aligns: &mut A,
    messages: &[Message],
    sink: &mut dyn PassSink,
) -> Result<()> {
    let mut buf = Vec::new();
    with_search_archive(handle, batch, messages, |write| match handle.encoding() {
        ArchiveEncoding::Nothing => Ok(()),
        ArchiveEncoding::Xml => {
            write.pass(Traced::xml(XmlEncoder::archive(&mut buf), 0), sink, aligns)
        }
        ArchiveEncoding::Text => {
            write.pass(Traced::new(AsnTextEncoder::new(&mut buf), 0), sink, aligns)
        }
        ArchiveEncoding::Binary => write.pass(
            Traced::new(AsnBinaryEncoder::new(&mut buf), 0),
            sink,
            aligns,
        ),
    })
}

/// `write` given what the archive of `batch` holds besides its Seq-aligns (`SearchArchive`, with
/// `messages`): the handle's request and parameters, with a round's own (`BatchArchive::round`).
/// The one source of both encodings of the archive (`write_archive_object`, `archive_pass`).
fn with_search_archive<R>(
    handle: &ArchiveHandle,
    batch: &BatchArchive<'_>,
    messages: &[Message],
    write: impl FnOnce(&SearchArchive<'_>) -> R,
) -> R {
    let mut sets = handle.request_sets(batch.searched_space);
    let round_request;
    let request = match batch.round {
        Some(round) => {
            if let Some(mode) = round.comp_based_stats {
                sets.retain(|param| param.field() != fields::COMPOSITION_BASED_STATS);
                sets.push(Param::new(
                    fields::COMPOSITION_BASED_STATS,
                    ParamValue::Integer(mode),
                ));
            }
            let request = handle.request();
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1074-1099
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,492-496
            // `WriteArchive` sets `Web_StepNumber` only for a database search with a non-zero
            // iteration number (deltablast passes 0 for one round, and the iteration number when
            // running multiple iterations).
            round_request = super::ArchiveRequest {
                step_number: (request.database.is_some() && round.number != 0)
                    .then_some(round.number),
                ..request.clone()
            };
            &round_request
        }
        None => handle.request(),
    };
    // A big integer of -2^63 (`-dbsize`), which NCBI's ASN.1 text and XML writers print as `-0` (a
    // signed overflow of `COStreamBuffer::PutInt8`), is written as its digits: PD-LOSAT-NCBI-DEFECTS
    // approved exception 17, Int8 -2^63 written as digits (the Owner's Q1 = A of 2026-11-17,
    // `big_int`).
    let params = handle.options().database_params();
    write(&SearchArchive {
        request,
        batch,
        sets: &sets,
        database_params: &params,
        messages,
    })
}

/// The archive of `write_archive`, written through the encoder of the handle's encoding.
fn write_archive_object<A: AlignSource>(
    handle: &ArchiveHandle,
    batch: &BatchArchive<'_>,
    aligns: &mut A,
    messages: &[Message],
    sink: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    with_search_archive(handle, batch, messages, |write| {
        let application = write.request.application;
        let post = |replaced: &ReplacedChar| {
            super::post_replaced(
                diagnostics,
                handle,
                application,
                std::slice::from_ref(replaced),
            )?;
            diagnostics.flush()
        };
        let mut buf = Vec::new();
        // Through `Traced` in every encoding: each write of NCBI's object stream's buffer (its
        // pieces) is handed on by itself, one insertion into the report's stream, whose buffer
        // writes as NCBI's does (the `-out` file's writes each piece of 1,024 bytes or more with
        // what it holds).
        match handle.encoding() {
            ArchiveEncoding::Nothing => Ok(()),
            ArchiveEncoding::Xml => write
                .to(
                    Traced::xml(XmlEncoder::archive(&mut buf), 0).posting(post),
                    sink,
                    aligns,
                )?
                .finish_archive(application),
            ArchiveEncoding::Text => write
                .to(
                    Traced::new(AsnTextEncoder::new(&mut buf), 0).posting(post),
                    sink,
                    aligns,
                )?
                .finish_archive(application),
            ArchiveEncoding::Binary => write
                .to(
                    Traced::new(AsnBinaryEncoder::new(&mut buf), 0).posting(post),
                    sink,
                    aligns,
                )?
                .finish_archive(application),
        }
    })
}

/// What `write_archive_document` writes of a batch besides the encoder and the Seq-aligns.
struct SearchArchive<'a> {
    request: &'a super::ArchiveRequest,
    batch: &'a BatchArchive<'a>,
    sets: &'a [Param],
    database_params: &'a [Param],
    messages: &'a [Message],
}

impl SearchArchive<'_> {
    /// The request of the archive.
    fn request(&self) -> BatchRequest<'_> {
        BatchRequest {
            request: self.request,
            batch: &self.batch.request,
            sets: self.sets,
            database_params: self.database_params,
        }
    }

    /// The document written through `enc` to `sink`, not finished.
    fn to<'s, E: Encoder, A: AlignSource>(
        &self,
        enc: E,
        sink: &'s mut dyn Write,
        aligns: &mut A,
    ) -> Result<ArchiveOut<'s, E>> {
        let mut out = ArchiveOut::new(enc, sink);
        let mut results = BatchResults {
            batch: self.batch,
            aligns,
        };
        out.write_with(|enc, flush| {
            write_archive_document(enc, flush, &self.request(), &mut results, self.messages)
        })?;
        Ok(out)
    }

    /// A second encoding of the document through `enc` (`Traced::passing`), its pieces and bytes
    /// given to `sink` where `to`'s sink would take them (`ArchiveOut::write_with`).
    fn pass<E: Encoder, A: AlignSource>(
        &self,
        enc: Traced<E>,
        sink: &mut dyn PassSink,
        aligns: &mut A,
    ) -> Result<()> {
        let mut enc = enc.passing();
        let mut results = BatchResults {
            batch: self.batch,
            aligns,
        };
        let mut failed = None;
        let mut hand_on = |enc: &mut Traced<E>| {
            if failed.is_none() && enc.buffered() >= FLUSH_BYTES {
                failed = enc.pass_to(&mut *sink, false).err();
            }
        };
        write_archive_document(
            &mut enc,
            &mut hand_on,
            &self.request(),
            &mut results,
            self.messages,
        )?;
        if let Some(error) = failed {
            return Err(error.into());
        }
        enc.pass_to(sink, true)?;
        Ok(())
    }
}

/// Writes the error archive (`PrintErrorArchive`): the messages saved since the last
/// archive and `messages` (the error lines). Nothing is written when the command line's
/// `-outfmt` text is not the integer 11 (`writes_error_archive`).
///
/// The archive is one object on the report's stream (`ostream::Site::Serial`); written to a
/// stream that failed in the run (NCBI's `PrintErrorArchive` after `CATCH_ALL`, the exception mask
/// reset), its buffer's first write fails at the stream's sentry, and `Close` writes the first
/// piece and what it left again (`error_archive_pieces`): where that write fails too, NCBI's write
/// fault is posted at the bytes the buffer had put.
pub fn write_error_archive(
    handle: &ArchiveHandle,
    error_lines: &[Message],
    sink: &mut dyn crate::report::ostream::ReportWrite,
) -> Result<()> {
    use crate::report::ostream::Site;
    if !handle.error_archive_enabled() {
        return Ok(());
    }
    let mut messages = handle.archive_messages();
    messages.extend(error_lines.iter().cloned());
    sink.site(Site::Serial)?;
    let written = match write_error_object(handle, &messages, sink) {
        Err(error)
            if error
                .downcast_ref::<std::io::Error>()
                .is_some_and(crate::report::ostream::is_undecided_report_write_failure) =>
        {
            let (pieces, object) = error_archive_pieces(handle.encoding(), &messages);
            sink.resolve_object(&mut crate::report::ostream::HeldPieces {
                pieces: &pieces,
                object: &object,
            })
            .map_err(Into::into)
        }
        written => written,
    };
    sink.site(Site::Report)?;
    written
}

/// NCBI's insertions of the error archive of `messages` into the report's stream
/// (`Traced::pieces`, from a second encoding of it) and its bytes: its buffer's first write fails
/// on the failed stream, where NCBI posts its write fault (the bytes the buffer had put: for a
/// small archive the document without the ASN.1 text's separator, which is a write of its own),
/// unless `Close`'s write of them again succeeds (`ostream::Core::resolve_object`).
#[cold]
#[inline(never)]
pub(crate) fn error_archive_pieces(
    encoding: ArchiveEncoding,
    messages: &[Message],
) -> (Vec<BufferPiece>, Vec<u8>) {
    fn pieces<E: Encoder>(
        enc: Traced<E>,
        object: &mut Vec<u8>,
        messages: &[Message],
    ) -> Vec<BufferPiece> {
        let mut out = ArchiveOut::new(enc, object);
        write_error_document(&mut out, messages);
        out.into_pieces()
            .expect("a document handed to memory is written")
    }
    let mut buf = Vec::new();
    let mut object = Vec::new();
    let pieces = match encoding {
        ArchiveEncoding::Nothing => Vec::new(),
        ArchiveEncoding::Xml => pieces(
            Traced::xml(XmlEncoder::archive(&mut buf), 0),
            &mut object,
            messages,
        ),
        ArchiveEncoding::Text => pieces(
            Traced::new(AsnTextEncoder::new(&mut buf), 0),
            &mut object,
            messages,
        ),
        ArchiveEncoding::Binary => pieces(
            Traced::new(AsnBinaryEncoder::new(&mut buf), 0),
            &mut object,
            messages,
        ),
    };
    (pieces, object)
}

/// The error archive of `messages` written through the encoder of the handle's encoding.
fn write_error_object(
    handle: &ArchiveHandle,
    messages: &[Message],
    sink: &mut dyn Write,
) -> Result<()> {
    match handle.encoding() {
        ArchiveEncoding::Nothing => Ok(()),
        ArchiveEncoding::Xml => {
            let mut buf = Vec::new();
            let mut out = ArchiveOut::new(XmlEncoder::archive(&mut buf), sink);
            write_error_document(&mut out, messages);
            out.finish()
        }
        ArchiveEncoding::Text => {
            let mut buf = Vec::new();
            let mut out = ArchiveOut::new(AsnTextEncoder::new(&mut buf), sink);
            write_error_document(&mut out, messages);
            out.finish()
        }
        ArchiveEncoding::Binary => {
            let mut buf = Vec::new();
            let mut out = ArchiveOut::new(AsnBinaryEncoder::new(&mut buf), sink);
            write_error_document(&mut out, messages);
            out.finish()
        }
    }
}
