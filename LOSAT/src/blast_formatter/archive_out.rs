//! `-outfmt 11` of `blast_formatter` (archive re-emission): NCBI's `CBlastFormat::WriteArchive`
//! and `BlastBuildArchive` (c++/src/algo/blast/format/blast_format.cpp:1066-1133,
//! build_archive.cpp:84-203) over the archive object that `CRemoteBlast::LoadFromArchive` read.
//!
//! Each search object writes one `Blast4-archive` in the encoding named by `ARCHIVE_FORMAT`
//! (`ArchiveEncoding::from_env`: ASN.1 text by default, `xml` for XML, `bin*` for ASN.1 binary,
//! anything else writes nothing). Unlike formats 8, 9 and 12, `-outfmt 11` does not prune the
//! alignments (`PruneSeqalign`) and does not run `BlastFormatter_PreFetchSequenceData`; instead,
//! `-max_target_seqs` and `-num_alignments` update `HitlistSize` in `algorithm-options`, and
//! stored `messages` are never written back into the emitted archive.

use std::collections::BTreeSet;
use std::io::Write;

use super::archive::{invalid_archive, post_line, stop_error, Output, Spill};
use super::archive_places::{found_in_places, SharedIds};
use super::loader_bioseq::LoaderBioseq;
use super::refusals::{Refusal, ARCHIVE_FORMATS};
use super::tabular::{self, located_queries};
use crate::algorithm::common::database::{HeaderReader, TaxdbRun};
use crate::algorithm::pssm_search::in_pssm::{validation_error, PssmChecks};
use crate::blastinput::app::engine_error;
use crate::ncbi_app::Diag;
use crate::report::archive::fields;
use crate::report::archive::masks::{write_blast4_mask, Frame};
use crate::report::archive::options::{Param, ParamValue, RemoteOptions};
use crate::report::archive::read::options::{BuiltOptions, EProgram};
use crate::report::archive::read::request::{Bioseq, Queries};
use crate::report::archive::read::results::MaskRange;
use crate::report::archive::read::Search;
use crate::report::archive::writer::{
    write_archive_document, write_param, write_read, KaBlock, QueryList, RequestSource,
    ResultsSource, FLUSH_BYTES,
};
use crate::report::archive::ArchiveEncoding;
use crate::report::seqid::SeqId;
use crate::report::serial::asn_ber::AsnBinaryEncoder;
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::write::ValueWriter;
use crate::report::serial::asn_types::Value;
use crate::report::serial::encoder::{Encoder, PassSink, ReplacedChar, SerialError, Traced};
use crate::report::serial::xml::XmlEncoder;
use crate::seqdb::SeqDb;
use crate::seqid::accguide::is_local_id;
use crate::seqid::ParsedSeqId;

/// `CPsiBlastValidate::Pssm`'s reading of a `results.pssm` (`PssmChecks`): the PSSM search's
/// archive that `BlastBuildArchive` writes back as `queries pssm`.
fn pssm_checks(pssm_with_params: V<'_>) -> PssmChecks {
    let pssm = pssm_with_params.get(member::pssmwithparameters::PSSM);
    let [final_data, intermediate_data, query, is_protein] = pssm.map_or([None; 4], |pssm| {
        pssm.pick([
            member::pssm::FINALDATA,
            member::pssm::INTERMEDIATEDATA,
            member::pssm::QUERY,
            member::pssm::ISPROTEIN,
        ])
    });
    PssmChecks {
        has_pssm: pssm.is_some(),
        missing_scores: final_data
            .and_then(|data| data.get(member::pssmfinaldata::SCORES))
            .is_none_or(|scores| scores.len() == 0),
        missing_freq_ratios: intermediate_data
            .and_then(|data| data.get(member::pssmintermediatedata::FREQRATIOS))
            .is_none_or(|ratios| ratios.len() == 0),
        scaling_factor: final_data
            .and_then(|data| data.get(member::pssmfinaldata::SCALINGFACTOR))
            .map(|value| value.int()),
        query_is_seq: query.map(|query| query.choice().0 == "seq"),
        is_protein: is_protein.is_none_or(|value| matches!(value.value, Value::Bool(true))),
    }
}

/// The query part of the emitted `Blast4-queue-search-request`.
enum EmitQueries<'a> {
    Pssm(V<'a>),
    Bioseqs(Vec<EmitBioseq<'a>>),
    /// A Seq-loc `whole` of each Bioseq's first Seq-id.
    SeqLocs(Vec<&'a ParsedSeqId>),
    /// The archive's own `seq-loc-list`, as read.
    Locations(Vec<V<'a>>),
}

/// A query Bioseq of the emitted request: one of the archive, as read, or the database loader's
/// Bioseq of a query location (`LoaderBioseq`).
enum EmitBioseq<'a> {
    Read(Bioseq<'a>),
    Loaded(Box<LoaderBioseq>),
}

/// The subject part of the emitted `Blast4-queue-search-request`.
enum EmitSubject<'a> {
    Database(&'a [u8]),
    Sequences(Vec<Bioseq<'a>>),
}

/// One `Blast4-mask` of the emitted results (`CRemoteBlast::ConvertToRemoteMasks`).
struct EmitMask<'a> {
    ranges: Vec<MaskRange<'a>>,
    frame: Frame,
}

/// The request of the emitted archive: what `CExportStrategy` makes of the options handle and of
/// the queries and subjects that `CRemoteBlast` read (`writer::write_request_body` writes it).
struct RequestOut<'a> {
    program: &'static str,
    service: &'static str,
    queries: EmitQueries<'a>,
    subject: EmitSubject<'a>,
    algorithm_options: &'a [Param],
    program_options: Vec<Param>,
    step_number: Option<i32>,
}

impl RequestSource for RequestOut<'_> {
    fn program_and_service(&self) -> (&str, &str) {
        (self.program, self.service)
    }

    fn queries(&self) -> QueryList {
        match &self.queries {
            EmitQueries::Pssm(_) => QueryList::Pssm,
            EmitQueries::Bioseqs(bioseqs) => QueryList::Bioseqs(bioseqs.len()),
            EmitQueries::SeqLocs(ids) => QueryList::SeqLocs(ids.len()),
            EmitQueries::Locations(locs) => QueryList::SeqLocs(locs.len()),
        }
    }

    /// The PSSM, the Bioseqs and the Seq-locs as read (`write_read`); a Seq-loc `whole` of the
    /// Bioseq's first Seq-id.
    fn write_query<E: Encoder>(
        &self,
        enc: &mut E,
        _: QueryList,
        index: usize,
        hand_on: &mut dyn FnMut(&mut E),
    ) {
        match &self.queries {
            EmitQueries::Pssm(pssm) => write_read(enc, *pssm, hand_on),
            EmitQueries::Bioseqs(bioseqs) => match &bioseqs[index] {
                EmitBioseq::Read(bioseq) => write_read(enc, bioseq.value(), hand_on),
                EmitBioseq::Loaded(bioseq) => bioseq.write(enc, hand_on),
            },
            EmitQueries::SeqLocs(ids) => {
                enc.variant("Seq-loc", "whole", 2);
                SeqId::Db(ids[index]).write(enc);
                enc.end_variant();
            }
            EmitQueries::Locations(locs) => write_read(enc, locs[index], hand_on),
        }
    }

    fn database(&self) -> Option<&[u8]> {
        match self.subject {
            EmitSubject::Database(name) => Some(name),
            EmitSubject::Sequences(_) => None,
        }
    }

    fn subjects(&self) -> usize {
        match &self.subject {
            EmitSubject::Database(_) => 0,
            EmitSubject::Sequences(bioseqs) => bioseqs.len(),
        }
    }

    fn write_subject<E: Encoder>(
        &self,
        enc: &mut E,
        index: usize,
        hand_on: &mut dyn FnMut(&mut E),
    ) {
        if let EmitSubject::Sequences(bioseqs) = &self.subject {
            write_read(enc, bioseqs[index].value(), hand_on);
        }
    }

    fn write_algorithm_options<E: Encoder>(&self, enc: &mut E) {
        for param in self.algorithm_options {
            write_param(enc, param);
        }
    }

    fn has_program_options(&self) -> bool {
        !self.program_options.is_empty()
    }

    fn write_program_options<E: Encoder>(&self, enc: &mut E) {
        for param in &self.program_options {
            write_param(enc, param);
        }
    }

    fn step_number(&self) -> Option<i32> {
        self.step_number
    }
}

/// The results of the emitted archive: the Seq-aligns as read, the masks of
/// `ConvertToRemoteMasks`, the blocks and the statistics that `GetResultSet` read
/// (`writer::write_archive_document` writes them; no `messages`).
struct ResultsOut<'a> {
    alignments: Vec<V<'a>>,
    masks: Vec<EmitMask<'a>>,
    ka_blocks: [KaBlock; 2],
    search_space: i64,
    length_adjustment: i64,
}

impl ResultsSource for &ResultsOut<'_> {
    fn write_alignments<E: Encoder>(
        &mut self,
        enc: &mut E,
        flush: &mut dyn FnMut(&mut E),
    ) -> anyhow::Result<()> {
        // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
        // One `ValueWriter` for the Seq-aligns, as `ArchiveDocument::write_aligns`, which hands
        // the bytes on before a step once the encoder holds `FLUSH_BYTES`, inside a Seq-align as
        // between two; where the encoder has an error there, it stops.
        let mut writer = ValueWriter::new();
        for align in &self.alignments {
            enc.element();
            if !writer.write(enc, align.ty, align.value, FLUSH_BYTES, |enc| flush(enc)) {
                break;
            }
        }
        Ok(())
    }

    fn masks(&self) -> usize {
        self.masks.len()
    }

    fn write_mask<E: Encoder>(&self, enc: &mut E, index: usize) {
        let mask = &self.masks[index];
        // The positions of `TSeqPos` (`Uint4`): the archive reader reads a query mask's
        // position as NCBI's `Uint4` and throws NCBI's overflow past it.
        write_blast4_mask(
            enc,
            mask.frame,
            mask.ranges
                .iter()
                .map(|range| (SeqId::Db(range.id), range.from as u32, range.to as u32)),
        );
    }

    fn ka_blocks(&self) -> [KaBlock; 2] {
        self.ka_blocks
    }

    fn search_stats(&self) -> (i64, i64) {
        (self.search_space, self.length_adjustment)
    }
}

/// Everything needed to serialize one `Blast4-archive` document.
struct ArchiveDoc<'a> {
    request: RequestOut<'a>,
    results: ResultsOut<'a>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1063-1138
/// `CRemoteBlast::ConvertToRemoteMasks` of the per-query mask vectors for `program`: each query's
/// masks in one `Blast4-mask` (`plus1` for a nucleotide query, `notset` for a protein one), a
/// translated query's in one per run of a frame (`FrameNumber2NetworkFrame`).
fn convert_to_remote_masks(
    per_query: Vec<Vec<MaskRange<'_>>>,
    program: EProgram,
) -> Vec<EmitMask<'_>> {
    let translated = program.query_is_translated();
    let default_frame = if program.query_is_nucleotide() || translated {
        Frame::Plus1
    } else {
        Frame::NotSet
    };
    let mut out = Vec::new();
    for query_masks in per_query {
        let Some(first) = query_masks.first() else {
            continue;
        };
        let mut current_frame = first.frame;
        let mut run = Vec::new();
        for range in query_masks {
            if translated && range.frame != current_frame {
                if !run.is_empty() {
                    out.push(EmitMask {
                        ranges: std::mem::take(&mut run),
                        frame: Frame::of_number(current_frame),
                    });
                }
                current_frame = range.frame;
            }
            run.push(range);
        }
        if !run.is_empty() {
            let frame = if translated {
                Frame::of_number(current_frame)
            } else {
                default_frame
            };
            out.push(EmitMask { ranges: run, frame });
        }
    }
    out
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:374-385
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:477-497
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:586-607
/// `program-options`: the query range `required` (`RequiredStart`, `RequiredEnd`), then for a
/// database search a positive `TaxidList` (sorted, deduplicated) or an empty
/// `NegativeTaxidList` (matching `blast_formatter.cpp:381-385`, which constructs the negative
/// list from `taxid_list`).
fn build_program_options(
    search_options: &BuiltOptions,
    has_database: bool,
    required: Option<(i32, i32)>,
) -> Vec<Param> {
    let mut out = Vec::new();
    if let Some((start, end)) = required {
        out.push(Param::new(
            fields::REQUIRED_START,
            ParamValue::Integer(start),
        ));
        out.push(Param::new(fields::REQUIRED_END, ParamValue::Integer(end)));
    }
    if !has_database {
        return out;
    }
    if let Some(list) = search_options
        .taxid_list
        .as_ref()
        .filter(|list| !list.is_empty())
    {
        let sorted: BTreeSet<i32> = list.iter().copied().collect();
        out.push(Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(sorted.into_iter().collect()),
        ));
    }
    if search_options
        .negative_taxid_list
        .as_ref()
        .is_some_and(|list| !list.is_empty())
    {
        out.push(Param::new(
            fields::NEGATIVE_TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        ));
    }
    out
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-451
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
// NCBI reference (598d8ae6): c++/src/algo/blast/format/build_archive.cpp:84-203
/// Formats one archive search object as `-outfmt 11` (`Blast4-archive`). `database` is the
/// archive's database name, `opened` the database that the run opened for it (the scope's loader
/// of the queries given as locations, `tabular::located_queries`, with the run's taxonomy record
/// `taxdb`; `believe` is `-parse_deflines`). `shared` are the ids that several Bioseqs of the
/// request may have (`archive_places::found_in_places`), `None` where none is shared and with a
/// database, for which `build_request_endpoints` collects those of the queries.
#[allow(clippy::too_many_arguments)]
pub(super) fn write_archive(
    search: &Search,
    search_options: &BuiltOptions,
    algo_opts: &RemoteOptions,
    database: Option<&[u8]>,
    opened: Option<(&[u8], &SeqDb)>,
    taxdb: &TaxdbRun,
    loaders: &tabular::LoaderRun,
    believe: bool,
    psi_step: Result<u32, ()>,
    shared: Option<&SharedIds>,
    output: &mut Output<'_>,
    buf: &mut Vec<u8>,
    diag: &mut Diag,
) -> anyhow::Result<()> {
    if search_options.program == EProgram::Mapper {
        return Err(Refusal::Program(EProgram::Mapper.task_name()).into());
    }
    let sets = search
        .results
        .alignment_sets(&search.request.queries)
        .map_err(stop_error)?;
    let raw_masks = search
        .results
        .masks(search.request.queries.num_queries(), || {
            search.request.query_is_translated()
        })
        .map_err(stop_error)?;
    // `GetResultSet`'s `SetMatrixName` of rpsblast and rpstblastn is on `algo_opts` already
    // (`archive::Run::print`).
    let stats = search.results.search_stats(&search.request.service);

    let is_psiblast = search_options.program == EProgram::PsiBlast;
    let step_number = if is_psiblast {
        match psi_step {
            Err(()) => return Err(invalid_archive()),
            // The `unsigned int` of `GetPsiNumberOfIterations`, written as the `int` it was read
            // as.
            Ok(step) if step != 0 && database.is_some() => Some(step as i32),
            Ok(_) => None,
        }
    } else {
        None
    };

    let (program, handle_service) = algo_opts.program_and_service();
    let located = tabular::ScopeInputs {
        database: opened,
        taxdb,
        loaders,
        believe,
        format: ARCHIVE_FORMATS,
    };
    let endpoints = build_request_endpoints(
        search,
        is_psiblast,
        database,
        &located,
        handle_service,
        shared,
    )?;
    // The texts of the queries' loads (`GetBioseqSet`), before the archive is written.
    post_line(output, diag, &endpoints.load_texts);
    let (queries, subject, service) = (endpoints.queries, endpoints.subject, endpoints.service);

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2243-2245
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/build_archive.cpp:95-100,124-130
    // `CBlastAncillaryData` fills the PSI Karlin blocks when `m_Task` is `"psiblast"` and the
    // regular ones otherwise; `s_BuildArchiveAll` reads the PSI blocks when the emitted request's
    // service is `"psi"` (so `psitblastn` reads null pointers and emits `-1, -1, -1`).
    let emitted_is_psi = service == "psi";
    let ka_blocks = if is_psiblast == emitted_is_psi {
        let kb = search.results.karlin_blocks();
        [
            KaBlock {
                lambda: kb.ungapped.0,
                k: kb.ungapped.1,
                h: kb.ungapped.2,
                gapped: false,
            },
            KaBlock {
                lambda: kb.gapped.0,
                k: kb.gapped.1,
                h: kb.gapped.2,
                gapped: true,
            },
        ]
    } else {
        [KaBlock::missing(false), KaBlock::missing(true)]
    };

    let all_alignments = search.results.alignments();
    let alignments: Vec<V<'_>> = sets
        .into_iter()
        .flat_map(|range| all_alignments[range].iter().copied())
        .collect();
    let masks = convert_to_remote_masks(raw_masks, search_options.program);
    let program_options =
        build_program_options(search_options, database.is_some(), endpoints.required);

    let doc = ArchiveDoc {
        request: RequestOut {
            program,
            service,
            queries,
            subject,
            algorithm_options: algo_opts.params(),
            program_options,
            step_number,
        },
        results: ResultsOut {
            alignments,
            masks,
            ka_blocks,
            search_space: stats.effective_search_space,
            length_adjustment: stats.length_adjustment,
        },
    };

    let encoding = ArchiveEncoding::from_env();
    if encoding == ArchiveEncoding::Nothing {
        return Ok(());
    }
    // A `FilterString` value that NCBI's `sscanf` did not store, which no later setter set again:
    // the options that NCBI writes hold what its memory held.
    if let Some(what) = algo_opts.undecided() {
        return Err(Refusal::Undecided(what).into());
    }
    output.write_object(
        diag,
        |sink, diagnostics| write_archive_streamed(encoding, &doc, buf, sink, diagnostics),
        |sink: &mut dyn PassSink| archive_pass(encoding, &doc, sink),
    )
}

/// The `queries`, `subject`, `service` and query range (`RequiredStart`, `RequiredEnd`) of the
/// emitted request, and the texts of the loads of its queries.
struct Endpoints<'a> {
    queries: EmitQueries<'a>,
    subject: EmitSubject<'a>,
    service: &'static str,
    required: Option<(i32, i32)>,
    load_texts: Vec<u8>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:434-446
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:587-598
/// The PSSM that the archive of `search` is written from (`WriteArchive` of a PSSM): the PSSM of
/// its results (`GetPSSM`) where the run's task is psiblast (`is_psiblast`). `None` where the
/// archive is written from the object's queries (`WriteArchive` of its query factory, whose
/// Bioseq-set of the queries builds classes that the other does not:
/// `archive::Formatted::classes`).
pub(super) fn results_pssm(search: &Search, is_psiblast: bool) -> Option<V<'_>> {
    if !is_psiblast {
        return None;
    }
    search
        .results
        .reply()
        .get(member::blast4_get_search_results_reply::PSSM)
}

/// Builds the request's endpoints (`Endpoints`), validating `results.pssm` (`results_pssm`), and
/// loading the queries of a `seq-loc-list` through the object's scope (`located_endpoint`). Each
/// query and `-subject` Bioseq is the one that the scope finds in its place (`found_in_places`).
fn build_request_endpoints<'a>(
    search: &'a Search,
    is_psiblast: bool,
    database: Option<&'a [u8]>,
    located: &tabular::ScopeInputs<'_>,
    default_service: &'static str,
    shared: Option<&SharedIds>,
) -> anyhow::Result<Endpoints<'a>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:408-420
    if let Some(pssm) = results_pssm(search, is_psiblast) {
        if let Some(error) = validation_error(&pssm_checks(pssm)) {
            return Err(engine_error(error));
        }
        let Some(name) = database else {
            return Err(engine_error("Empty reference for CSearchDatabase."));
        };
        if name.is_empty() {
            return Err(engine_error("Error: No database specified"));
        }
        return Ok(Endpoints {
            queries: EmitQueries::Pssm(pssm),
            subject: EmitSubject::Database(name),
            service: "psi",
            required: None,
            load_texts: Vec::new(),
        });
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:609-656
    let mut subjects = match database {
        Some(_) => Vec::new(),
        None => search.request.subject.bioseqs(),
    };
    let first = located.loaders.first_object();
    let (queries, required, load_texts) = match &search.request.queries {
        Queries::SeqLocList(_) => {
            let mut bioseqs = Vec::new();
            if let Some(shared) = shared {
                let locs = search.request.queries.seq_locs();
                let ids: Vec<&ParsedSeqId> = locs.map(location_id).collect();
                let found = found_in_places(shared, Vec::new(), subjects, &ids, first)?;
                (bioseqs, subjects) = (found.located, found.subjects);
            }
            located_endpoint(search, located, &bioseqs)?
        }
        Queries::BioseqSet(_) | Queries::Pssm(_) => {
            let bioseqs = search.request.queries.bioseqs();
            let ids: Vec<&ParsedSeqId> = bioseqs
                .iter()
                .map(|bioseq| bioseq.ids().next().expect("checked in check_queries"))
                .collect();
            let any_local = ids.iter().any(|id| is_local_id(id));
            // The database, also one of an object before (`m_Dbs`), stands for the subjects.
            let of_queries = database.and_then(|_| SharedIds::of(&bioseqs, &subjects));
            let bioseqs = match shared.or(of_queries.as_ref()) {
                Some(shared) => {
                    let found = found_in_places(shared, bioseqs, subjects, &[], first)?;
                    subjects = found.subjects;
                    found.queries
                }
                None => bioseqs,
            };
            let queries = if any_local {
                EmitQueries::Bioseqs(bioseqs.into_iter().map(EmitBioseq::Read).collect())
            } else {
                EmitQueries::SeqLocs(ids)
            };
            (queries, None, Vec::new())
        }
    };

    let subject = match database {
        Some(name) => {
            if name.is_empty() {
                return Err(engine_error("Error: No database specified"));
            }
            EmitSubject::Database(name)
        }
        None => EmitSubject::Sequences(subjects),
    };

    Ok(Endpoints {
        queries,
        subject,
        service: default_service,
        required,
        load_texts,
    })
}

/// The Seq-id of a query location, a `whole` or an interval.
fn location_id(loc: V<'_>) -> &ParsedSeqId {
    match loc.choice() {
        ("whole", id) => id.seq_id(),
        (_, int) => int.field(member::seq_interval::ID).seq_id(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:197-209
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-87
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:563-656
/// `x_Process_Query` of the queries of a `seq-loc-list`: `GetBioseqSet` gets each location's
/// Bioseq from the object's scope (`tabular::located_queries`: the database's sequence or the
/// `-subject` Bioseq; then `tabular::located_loads`, the one lookup of the object's scope, where a
/// location finds a sequence found or loaded before, each new load and its texts). A location that
/// neither holds is NCBI's ask of its servers
/// (`Refusal::SeqLocQuery`), or for a local id a null Bioseq handle (NCBI's exception with a
/// stack trace of its own binary). The first location, an interval whose length is not its
/// Bioseq's (the `int` of `TSeqPos`), gives `RequiredStart` and `RequiredEnd`. The locations are
/// written as read, unless one has a local or general id (`IsLocalId`): then every location's
/// Bioseq, a `-subject` Bioseq as read (the one of `found`, `archive_places::Found::located`, where
/// that has one for the location) and a database sequence as the database loader makes it
/// (`loader_bioseq::LoaderBioseq`, with the reader of its sources' names that the run's other
/// readers of stored titles use, `HeaderReader::source_names`).
fn located_endpoint<'a>(
    search: &'a Search,
    located: &tabular::ScopeInputs<'_>,
    found: &[Option<Bioseq<'a>>],
) -> anyhow::Result<(EmitQueries<'a>, Option<(i32, i32)>, Vec<u8>)> {
    let queries = &search.request.queries;
    let subjects = match located.database {
        Some(_) => Vec::new(),
        None => search.request.subject.bioseqs(),
    };
    let entries = match located_queries(located, &subjects, queries, None)? {
        tabular::Located::Found(entries) if !entries.iter().all(tabular::QueryEntry::found) => {
            return Err(Refusal::Undecided(tabular::LOCAL_ELSEWHERE).into())
        }
        tabular::Located::Found(entries) => entries,
        tabular::Located::Elsewhere => return Err(Refusal::SeqLocQuery.into()),
    };
    // The loads in order, each location's query found as the tabular formats' block queries find
    // theirs (the one lookup of the object's scope, `tabular::QueryLookups`).
    let (blocks, load_texts) = tabular::located_loads(located, &entries, &subjects)?;
    let locs: Vec<V<'a>> = queries.seq_locs().collect();
    // NCBI's conversion to `int` of the `TSeqPos` positions (below 2^32: the archive reader
    // reads a query position as NCBI's `Uint4` and throws NCBI's overflow past it) and length; the
    // range's length (one more than the stop less the start) taken without the overflow of
    // NCBI's `int`.
    let required = match locs[0].choice() {
        ("int", int) => {
            let at = |m| int.field(m).int() as u32 as i32;
            let (start, stop) = (at(member::seq_interval::FROM), at(member::seq_interval::TO));
            let full = i64::from(entries[0].length as u32 as i32);
            (i64::from(stop) - i64::from(start) + 1 != full).then_some((start, stop))
        }
        _ => None,
    };
    let local = locs.iter().any(|&loc| is_local_id(location_id(loc)));
    if !local {
        return Ok((EmitQueries::Locations(locs), required, load_texts));
    }
    let headers = located
        .database
        .map(|(_, db)| (db, HeaderReader::new(db, false)));
    let bioseqs = blocks
        .iter()
        .enumerate()
        .map(|(place, &at)| {
            let entry = &entries[at];
            let found = found.get(place).copied().flatten();
            let loaded = match &headers {
                Some((db, headers)) => LoaderBioseq::of(db, headers, entry)?,
                None => None,
            };
            Ok(match (loaded, found.or(entry.bioseq())) {
                (Some(loaded), _) => EmitBioseq::Loaded(Box::new(loaded)),
                (None, Some(bioseq)) => EmitBioseq::Read(bioseq),
                (None, None) => unreachable!("a located query is a database's or a Bioseq"),
            })
        })
        .collect::<anyhow::Result<Vec<_>>>()?;
    Ok((EmitQueries::Bioseqs(bioseqs), required, load_texts))
}

/// Encodes `doc` into `enc` (`writer::write_archive_document`), `hand_on` after each element of a
/// list, before a step of a Seq-align's writer and between the parts of a long
/// OCTET STRING (where the encoder's final bytes may be handed on: `Spill`, `archive_pass`).
fn encode_archive<E: Encoder>(enc: &mut E, doc: &ArchiveDoc<'_>, hand_on: &mut dyn FnMut(&mut E)) {
    let written = write_archive_document(enc, hand_on, &doc.request, &mut &doc.results, &[]);
    written.expect("the read Seq-aligns are written without an error");
}

/// NCBI's insertions of the archive `doc` into the stream (`Traced::pieces`, as the search
/// programs' `report::archive::writer::archive_pass`), given to `sink`: the writes of its object
/// stream's buffer, from a second encoding of it, each before its bytes. The encoding hands them
/// on where the archive's own encoding does (`FLUSH_BYTES`, `Traced::pass_to`), so it holds as
/// little as that one.
#[cold]
#[inline(never)]
fn archive_pass(
    encoding: ArchiveEncoding,
    doc: &ArchiveDoc<'_>,
    sink: &mut dyn PassSink,
) -> std::io::Result<()> {
    fn pass<E: Encoder>(
        enc: Traced<E>,
        doc: &ArchiveDoc<'_>,
        sink: &mut dyn PassSink,
    ) -> std::io::Result<()> {
        let mut enc = enc.passing();
        let mut failed = None;
        encode_archive(&mut enc, doc, &mut |enc: &mut Traced<E>| {
            if failed.is_none() && enc.error().is_none() && enc.buffered() >= FLUSH_BYTES {
                failed = enc.pass_to(&mut *sink, false).err();
            }
        });
        if let Some(error) = failed {
            return Err(error);
        }
        enc.pass_to(sink, true)
    }
    let mut bytes = Vec::new();
    match encoding {
        ArchiveEncoding::Text => pass(Traced::new(AsnTextEncoder::new(&mut bytes), 0), doc, sink),
        ArchiveEncoding::Binary => {
            pass(Traced::new(AsnBinaryEncoder::new(&mut bytes), 0), doc, sink)
        }
        ArchiveEncoding::Xml => pass(Traced::xml(XmlEncoder::archive(&mut bytes), 0), doc, sink),
        ArchiveEncoding::Nothing => Ok(()),
    }
}

/// Streams `doc` in `encoding` through `Traced` with `Spill`: each write of NCBI's object stream's
/// buffer (its pieces) is handed on by itself, one insertion into the stream, and a string byte
/// that NCBI's stream replaces is posted on `diagnostics` where NCBI posts it (no prefix:
/// `blast_formatter` sets none). On an error of the encoder the bytes handed on stay written.
fn write_archive_streamed(
    encoding: ArchiveEncoding,
    doc: &ArchiveDoc<'_>,
    buf: &mut Vec<u8>,
    out: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> anyhow::Result<()> {
    buf.clear();
    let post = |replaced: &ReplacedChar| {
        diagnostics.write_all(&replaced.post(None))?;
        diagnostics.flush()
    };
    match encoding {
        ArchiveEncoding::Text => write_traced_archive(
            Traced::new(AsnTextEncoder::new(buf), 0).posting(post),
            doc,
            out,
        ),
        ArchiveEncoding::Binary => write_traced_archive(
            Traced::new(AsnBinaryEncoder::new(buf), 0).posting(post),
            doc,
            out,
        ),
        ArchiveEncoding::Xml => write_traced_archive(
            Traced::xml(XmlEncoder::archive(buf), 0).posting(post),
            doc,
            out,
        ),
        ArchiveEncoding::Nothing => Ok(()),
    }
}

/// The archive written through `enc` (`write_archive_streamed`), then what `enc` holds.
fn write_traced_archive<E: Encoder>(
    mut enc: E,
    doc: &ArchiveDoc<'_>,
    out: &mut dyn Write,
) -> anyhow::Result<()> {
    let mut spill = Spill::new(&mut *out);
    encode_archive(&mut enc, doc, &mut |enc: &mut E| spill.after_step(enc));
    if let Some(error) = spill.into_error() {
        return Err(error.into());
    }
    if let Some(error) = enc.error() {
        return Err(unwritable_archive(error));
    }
    enc.flush_to(out, true)?;
    Ok(())
}

fn unwritable_archive(error: SerialError) -> anyhow::Error {
    match error {
        SerialError::Unwritten(what) => Refusal::Unwritable(what, 11).into(),
        SerialError::OctetString => Refusal::Unwritable("an OCTET STRING", 11).into(),
        SerialError::NullElement => {
            Refusal::Undecided("an element stated as NULL in a list").into()
        }
        SerialError::DelayedRead => Refusal::Undecided(
            "a member read into a delay buffer of another format whose read fails",
        )
        .into(),
        other => other.into(),
    }
}

#[cfg(test)]
#[path = "archive_out_tests.rs"]
mod archive_out_tests;
