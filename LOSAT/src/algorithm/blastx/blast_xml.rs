//! BLASTX's BLAST XML (outfmt 5): the `CBlastOutput` document of one query batch's final hit
//! lists (`report::blast_xml`), one query at a time.
//!
//! NCBI makes the Iteration of each query from its Seq-aligns, in the order the Seq-annot
//! formats show them (`seqalign`): subject by subject in hit-list order, each subject's HSPs
//! sorted by e-value (`render_queries` sorts them). What `s_SeqAlignSetToXMLHsps` reads of an
//! HSP is its Seq-align (coordinates in the records, score, e-value and bit score) and the two
//! rows of the alignment, from which it counts identities and positives again; nothing of the
//! engine's counts and nothing of the outfmt 0 midline. The rows are the ones outfmt 0 shows
//! (`report::alignment`), the masks the context's nucleotide intervals
//! (`QueryContext::dna_masks`, after the core's protein-to-DNA conversion).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-744
//! (`PrintOneResultSet` is called once per query's result set; the accumulated lists hold that
//! one query.)
//!
//! The XML2 and JSON documents of outfmt 15 and 16, and 14 and 13 as side files with a master file
//! (`report::blast_xml2`), take the same path
//! with another writer: `write_blastx_xml` is generic over `StructuredXml`, and the run keeps
//! one `Xml2Writer` across the query batches (`xml2_writer`), as it passes `queries_before` to
//! outfmt 5's. Its document start is made with the prolog, before the first batch, and waits in
//! NCBI's buffer of the stream (`NcbiOstream::begin`).
//!
//! LOSAT's refusals (`refuses_report`) come after the output of the batches before, as BLASTN's
//! (`blastn::blast_xml`):
//! - a title that NCBI's definition line generator reads past the end of (`XmlRefusal`,
//!   `names::Refusal`), where NCBI crashes: with outfmt 13 to 16 where NCBI makes the report, after
//!   the reports before it, with outfmt 5 before the batch's reports;
//! - the database counts where NCBI's sums overflow (`ReportSumRefusal`): before the run's first
//!   report;
//! - a damaged record of the taxonomy database that a hit needs (`TaxonomyRefusal`), and a hit of a
//!   database with parsed Seq-ids whose stored Seq-id has a byte outside ' ' to '~'
//!   (`ParsedRefusal`), where NCBI goes on: before the first report of the batch, so without a side
//!   file of outfmt 13 and 14.
//!
//! What the run writes goes to its output as NCBI writes it: no document is held in memory.
//!
//! The query file is read once more before the search (`prescan_queries`, only with outfmt 5 and
//! 13 to 16) for what the reports of a batch take from the batches after it: whether the run stops
//! at a later batch, so that NCBI never makes the `-subject` report that it holds back
//! (`QueryScan::stops_after`), and under `-parse_deflines` the scopes of the queries.

use std::collections::HashMap;
use std::io::Write;

use anyhow::{ensure, Context, Result};

use super::args::ResolvedOptions;
use super::empty_rows::{reported_rows_range, rows_empty, SubjectLoc};
use super::input::FastaRecord;
use super::report::{
    display_query_residue, has_seqalign, query_endpoints, query_may_warn, query_messages, reported,
    ShownSubjects,
};
use super::results::Hsp;
use super::runtime::BatchResults;
use crate::algorithm::common::database::TaxdbNotes;
use crate::algorithm::common::database::TaxonomyRefusal;
use crate::common::GapEditOp;
use crate::core::subject_pos::SubjectPos;
use crate::report::blast_xml::hsp::translation_frame;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::names::{self, QueryText};
use crate::report::blast_xml::subjects::{HitNames, SubjectNames};
use crate::report::blast_xml::CaughtException;
use crate::report::blast_xml::{
    filter, hit_ranges, written_queries, BlastXmlWriter, QueryMask, StructuredXml, XmlHit, XmlHsp,
    XmlQuery, XmlRun, XmlStats, REFERENCE_GAPPED_BLAST,
};
use crate::report::blast_xml2::{
    RunSideFiles, Xml2Document, Xml2Kind, Xml2Run, Xml2Target, Xml2Writer,
};
use crate::report::serial::seqalign::{
    read_num_ident, row_range_exception, seqalign_evalue, std_seg_lengths_not_accurate,
};

/// LOSAT's refusal of a title that NCBI crashes on (`names::Refusal`; not an error of NCBI's
/// engine: the run ends with exit status 1 and the message, `native::report_error` passes it
/// on).
#[derive(Clone, Debug)]
pub(super) struct XmlRefusal(String);

impl std::fmt::Display for XmlRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for XmlRefusal {}

impl XmlRefusal {
    /// The error of the taxonomy lookups of outfmt 15 and 16 (`ReportedSubjects::for_batch`): a
    /// [`TaxonomyRefusal`] becomes a refusal that carries its message, but one where NCBI crashes
    /// (`TaxonomyRefusal::fails_its_batch`); any other error, such as a header or taxonomy file
    /// that cannot be read, is returned as it is.
    pub(super) fn of_taxonomy(error: anyhow::Error) -> anyhow::Error {
        if error.is::<TaxonomyRefusal>() && !TaxonomyRefusal::fails_its_batch(&error) {
            XmlRefusal(format!("{error:#}")).into()
        } else {
            error
        }
    }
}

/// Whether `error` is one of LOSAT's refusals of a report of BLAST XML or of an XML2 or JSON
/// document: a title NCBI crashes on (`XmlRefusal`), the database counts of the reports that
/// NCBI's sums overflow (`ReportSumRefusal`), a reported database sequence with parsed Seq-ids
/// (`ParsedRefusal`), or a taxonomy database name or record (`TaxonomyRefusal`), but a lookup
/// where NCBI crashes, which fails its batch as an error of NCBI's does
/// (`TaxonomyRefusal::fails_its_batch`, line DBID rf-1). A run that ends with one of them loses
/// what waits in NCBI's buffer of the stream, as in a crash: before the first report the start of an
/// XML2 or JSON document, which stands only where something flushed it (on standard output a
/// warning before, the read of a query from standard input, a terminal). After any other error the
/// start stands, as NCBI's exit flushes it.
fn refuses_report(error: &anyhow::Error) -> bool {
    error.is::<XmlRefusal>()
        || error.is::<crate::algorithm::common::database::ReportSumRefusal>()
        || error.is::<crate::algorithm::common::database::ParsedRefusal>()
        || (error.is::<TaxonomyRefusal>() && !TaxonomyRefusal::fails_its_batch(error))
}

/// The run of the format of `writer` ends with `error`: after a refusal of a report
/// (`refuses_report`) a start of its document that still waits is lost, after any other error it
/// stands. `None`: the format's run alone follows a library call's shared search
/// (`FormatRefusal::ends_alone`) and makes the start again.
pub(super) fn end_start(
    writer: &mut crate::cli::NcbiOstream<'_>,
    error: Option<&anyhow::Error>,
) -> std::io::Result<()> {
    if error.is_some_and(|error| !refuses_report(error)) {
        return writer.release();
    }
    writer.lose_start();
    Ok(())
}

/// `refusal` of `what`, naming `program` (the running application's, `Program::name`).
fn refuse(refusal: names::Refusal, what: &str, program: &str) -> anyhow::Error {
    XmlRefusal(refusal.error(program, what).to_string()).into()
}

/// The masked regions of a query as NCBI hands them to the XML writer
/// (`Blast_GetSeqLocInfoVector`, blast_aux.cpp:930-959): per context, in context order, the
/// context's nucleotide intervals moved into the record (`seq_range::record_mask`: other than an
/// empty one and the whole interval), with the context's frame, which counts from the ends of the
/// searched letters (`-query_loc`); none for a batch that NCBI did not search.
pub(super) fn query_masks(
    batch: &BatchResults,
    qidx: usize,
    query: &FastaRecord,
) -> Vec<QueryMask> {
    let (length, offset) = (query.sequence.len(), query.placement().offset);
    let mut masks = Vec::new();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:176-224
    // The result of a batch that NCBI did not search has no masks (RPSTBLASTN's merge of several
    // volumes takes volume 0's, rpsblast_local.cpp:174-175).
    if batch.search_skipped {
        return masks;
    }
    for context in &batch.prepared.contexts[qidx * 6..qidx * 6 + 6] {
        for &(from, to) in &context.dna_masks {
            let Some((from, to)) =
                crate::blastinput::seq_range::record_mask(from, to, length, offset)
            else {
                continue;
            };
            masks.push(QueryMask {
                from,
                to,
                frame: i32::from(context.frame),
            });
        }
    }
    masks
}

/// The `Statistics` of a query: the first valid context's length adjustment and search
/// space, with the gapped Karlin block (the table value; the ideal ungapped block of the
/// context for `-ungapped`); the unsearched values for a query without a valid context.
fn query_stats(
    batch: &BatchResults,
    qidx: usize,
    gapped: bool,
    gapped_karlin: &crate::stats::tables::KarlinParams,
) -> XmlStats {
    let Some(parameters) = batch.parameters[qidx * 6..qidx * 6 + 6]
        .iter()
        .find(|parameters| parameters.valid)
    else {
        return XmlStats::NONE;
    };
    let karlin = if gapped {
        gapped_karlin
    } else {
        &parameters.ungapped
    };
    XmlStats {
        hsp_len: parameters.length_adjustment,
        eff_space: parameters.search_space,
        // RPSTBLASTN's footer K of a batch's first query (`BatchResults::gapped_k`, 1.2 times the
        // profile's) is the XML's `Statistics_kappa` too: one `kbp_gap` block per query.
        kappa: match &batch.gapped_k {
            Some(gapped_k) if gapped => gapped_k[qidx],
            _ => karlin.k,
        },
        lambda: karlin.lambda,
        entropy: karlin.h,
    }
}

/// The gapped Karlin block of the search: the table value of the matrix and the gap costs
/// (`parameters::gapped_karlin`; an ungapped search reads its contexts' blocks instead).
fn gapped_karlin(options: &ResolvedOptions) -> crate::stats::tables::KarlinParams {
    super::parameters::gapped_karlin(options)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
/// Hands the observer the statistics of every query of `batches`, the values of the XML reports,
/// and its messages (`report::query_messages`; an empty list where it has none), each query
/// numbered among the run's queries (`queries_before` queries before `batches`, `queries` those of
/// `batches`); `repeats` are the repeats of `queries`.
pub(super) fn observe_query_stats(
    options: &ResolvedOptions,
    batches: &[BatchResults],
    (queries, repeats): (
        &[FastaRecord],
        crate::blastinput::query_batch::RepeatSlice<'_>,
    ),
    queries_before: usize,
    observer: &mut dyn crate::api::local_blast::FormatObserver,
) {
    let karlin = gapped_karlin(options);
    for batch in batches {
        for qidx in 0..batch.queries.len() {
            observer.query_stats(
                queries_before + batch.query_ordinal + qidx,
                query_stats(batch, qidx, options.gapped, &karlin),
            );
            let absolute = batch.query_ordinal + qidx;
            let query = &queries[absolute];
            // RPSTBLASTN's merged volumes keep no warning (`report::query_warning_cold`).
            let may_warn = !options.merged_volumes()
                && query_may_warn(options, query, batch.search_skipped, !repeats.is_empty());
            let messages = match may_warn {
                true => query_messages(
                    query,
                    repeats.get(absolute),
                    batch.search_skipped,
                    options.filtered_empty,
                ),
                false => Vec::new(),
            };
            observer.search_messages(
                queries_before + absolute,
                crate::report::query_warnings::search_messages(&messages),
            );
        }
    }
}

/// The names of a `Hit`, for `-subject` (`Subject_N` and the generated definition line) or a
/// database's sequence (`gnl|BL_ORD_ID|n`, the stored title as stored); a refusal names
/// `program`.
fn subject_names(
    shown: &ShownSubjects<'_>,
    subject: &FastaRecord,
    s_idx: usize,
    program: &str,
) -> Result<SubjectNames> {
    match shown {
        ShownSubjects::Fasta { .. } => match subject.believed() {
            Some(ids) => SubjectNames::of_believed(ids, &subject.title, true),
            None => SubjectNames::of_record(subject.internal_id.as_bytes(), &subject.title, true),
        }
        .map_err(|refusal| refuse(refusal, "a subject title", program)),
        ShownSubjects::Database { reported, .. } => Ok(match reported.parsed_subject(s_idx) {
            Some(parsed) => SubjectNames::of_parsed(parsed, reported.parsed_taxonomy(s_idx)),
            None => SubjectNames::of_database_sequence(
                reported.oid(s_idx),
                &reported.stored_titles()[s_idx],
                // XML2 and JSON alone show the taxid (`ReportedSubjects` reads it for them only).
                reported.taxid(s_idx),
                reported.taxonomy(s_idx),
            ),
        }),
    }
}

/// The rows of an HSP's alignment into `qrow` and `srow` (cleared first): the letters
/// `report::alignment` shows in outfmt 0 (the query's codons translated, the subject's
/// residues, `-` for a gap), without the rest of what it builds (the masked row, the midline
/// counts), which the XML counts again from the rows itself. Returns the HSP's endpoints
/// `(query_from, query_to)` as the Seq-align has them, lower first.
fn xml_rows(
    hsp: &Hsp,
    subject: &FastaRecord,
    query: &FastaRecord,
    code: &crate::utils::genetic_code::GeneticCode,
    qrow: &mut Vec<u8>,
    srow: &mut Vec<u8>,
) -> Result<(i32, i32)> {
    let raw = &hsp.hsp;
    let (q_end, s_end) = hsp.seqalign_ends();
    qrow.clear();
    srow.clear();
    let (mut qi, mut si) = (usize::try_from(raw.q_start)?, usize::try_from(raw.s_start)?);
    let whole = [GapEditOp::Sub(u32::try_from(raw.q_end - raw.q_start)?)];
    let script: &[GapEditOp] = if hsp.edit_script.is_empty() {
        &whole
    } else {
        &hsp.edit_script
    };
    for &op in script {
        let (count, consume_q, consume_s) = match op {
            GapEditOp::Sub(n) => (n, true, true),
            GapEditOp::Ins(n) => (n, true, false),
            GapEditOp::Del(n) => (n, false, true),
        };
        for _ in 0..count {
            qrow.push(if consume_q {
                display_query_residue(&query.sequence, raw.frame, qi, code)
            } else {
                b'-'
            });
            srow.push(if consume_s {
                subject.sequence[si]
            } else {
                b'-'
            });
            qi += usize::from(consume_q);
            si += usize::from(consume_s);
        }
    }
    ensure!(
        qi == q_end as usize && si == s_end as usize,
        "BLASTX edit script does not reach final endpoints"
    );
    let (qstart, qend) = query_endpoints(query.sequence.len(), raw.frame, raw.q_start, q_end);
    Ok((qstart.min(qend), qstart.max(qend)))
}

/// The writer of the XML2 and JSON documents of a BLASTX run, with the side files of outfmt 13 and
/// 14 (`RunSideFiles`) of the run.
pub(super) type RunXml2 = Xml2Writer<RunSideFiles>;

/// The `QueryText` of a query, refused as the writer refuses it. `search_skipped`: NCBI did not
/// search the query's batch (its message then carries the query's id, made of its title).
/// `labelled`: no written result shows the query's names (`query_batch::names_unshown_in`), so it
/// has its message alone (`names::labelled_query_text`).
fn query_text(
    program: &str,
    query: &FastaRecord,
    search_skipped: bool,
    filtered_empty: bool,
    has_hits: bool,
    merged_volumes: bool,
    labelled: bool,
) -> std::result::Result<QueryText, XmlRefusal> {
    // RPSTBLASTN's results of several volumes keep no warning (`report::query_warning`).
    let messages =
        if merged_volumes || (!search_skipped && !filtered_empty && !query.sequence.is_empty()) {
            Vec::new()
        } else {
            query_messages(query, None, search_skipped, filtered_empty)
        };
    query_text_with_messages(program, query, &messages, has_hits, labelled)
}

/// `query_text` when the run has repeats, kept out of the default no-repeat path so the default
/// loop does not allocate stack space for `Option<RepeatQuery>`.
#[cold]
#[inline(never)]
fn query_text_with_repeats(
    program: &str,
    query: &FastaRecord,
    repeats: crate::blastinput::query_batch::RepeatSlice<'_>,
    ordinal: usize,
    flags: (bool, bool, bool, bool, bool),
) -> std::result::Result<QueryText, XmlRefusal> {
    let (search_skipped, filtered_empty, has_hits, merged_volumes, labelled) = flags;
    match repeats.get(ordinal) {
        Some(past_first) => {
            let messages = if merged_volumes {
                Vec::new()
            } else {
                query_messages(query, Some(past_first), search_skipped, filtered_empty)
            };
            query_text_with_messages(program, query, &messages, has_hits, labelled)
        }
        None => query_text(
            program,
            query,
            search_skipped,
            filtered_empty,
            has_hits,
            merged_volumes,
            labelled,
        ),
    }
}

#[inline(always)]
fn query_text_with_messages(
    program: &str,
    query: &FastaRecord,
    messages: &[String],
    has_hits: bool,
    labelled: bool,
) -> std::result::Result<QueryText, XmlRefusal> {
    if labelled {
        return Ok(names::labelled_query_text(
            query.warning_id(),
            &query.title,
            messages,
            has_hits,
        ));
    }
    names::query_text(
        program,
        query.internal_id.as_bytes(),
        query.warning_id(),
        query.believed(),
        query.seq_loc_believed(),
        &query.title,
        false,
        messages,
        has_hits,
    )
    .map_err(|error| XmlRefusal(error.to_string()))
}

/// What the read of the queries before the search found (`scan_queries`).
#[derive(Default)]
pub(super) struct QueryScan {
    /// The run stops at a batch after this many queries of the batches before it (a reader
    /// error, or a batch that NCBI fails at its set-up): the report of the last of them is never
    /// written where the document holds it back (`written_queries`). `None` when the run reads
    /// to the end of the file, or stops at its first batch.
    pub stops_after: Option<usize>,
    /// Under `-parse_deflines`, the scopes of the queries read, in the search's batches
    /// (`prescan_queries`; `QueryScopes::read_ahead`).
    pub query_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
}

/// Reads the query file once before the search (`scan_queries`), with the search's reader
/// reading as the search reads (`settings`: same records and titles, cut to `range` as the search
/// cuts them) in the search's
/// batches of `batch_size` letters. A reader error ends the read (under `-parse_deflines`, a first
/// line that is not a defline; the run reads the file again and fails there as it always did,
/// after the reports of the batches before it), and so does a record it refuses for every format
/// (a title that is not UTF-8). A batch size of 0 reads no query (NCBI's first batch is empty and
/// the search stops at it). Under `-parse_deflines` (`query_scopes`, without a
/// batch yet) the read adds the batches to the scopes of the queries.
///
/// `file` is the query file the search reads (`-query`, a regular file, named `query` in NCBI's
/// error when its position cannot be read or set): the read takes it and gives it back with the
/// scan, at the position it had, so the search's reading starts where it would have started. It
/// reads that open file itself, never a second handle on it, which the WASI targets cannot make.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-873
// NCBI reads ahead of the search on the argument's one stream (`m_Ios`, c++/src/corelib/ncbiargs.cpp:727-735) and
// seeks it back to `orig_p`. This read has no NCBI counterpart (NCBI reads the query file once; this
// read is LOSAT's, for `QueryScan`), and it reads the same way: on the one open file, put back
// where it started.
#[allow(clippy::too_many_arguments)]
pub(super) fn prescan_queries(
    file: crate::blastinput::input_files::InputFile,
    query: &std::path::Path,
    settings: &super::input_source::QueryStreamSettings,
    options: &ResolvedOptions,
    lowercase: bool,
    batch_size: usize,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    query_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
) -> Result<(QueryScan, crate::blastinput::input_files::InputFile)> {
    use std::io::{Seek, SeekFrom};
    let inaccessible = || crate::cli::inaccessible("query", query);
    let mut file = file;
    let start = file.stream_position().map_err(|_| inaccessible())?;
    let scan = if batch_size == 0 {
        QueryScan::default()
    } else {
        let mut stream = settings.stream_before_search(file, Default::default());
        let scan = scan_query_stream(
            &mut stream,
            options,
            lowercase,
            batch_size,
            range,
            query_scopes,
        );
        file = stream.into_input();
        scan
    };
    file.seek(SeekFrom::Start(start))
        .map_err(|_| inaccessible())?;
    Ok((scan, file))
}

/// The read of `prescan_queries` on its stream of the query file.
fn scan_query_stream<R: std::io::Read>(
    stream: &mut super::input_source::QueryStream<R>,
    options: &ResolvedOptions,
    lowercase: bool,
    batch_size: usize,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    query_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
) -> QueryScan {
    scan_queries(options, query_scopes, &mut |deliver| {
        stream.read_batches(
            lowercase,
            batch_size,
            range,
            deliver,
            &mut |_| Ok(()),
            &mut super::input_source::no_wait,
        )
    })
}

/// Reads the reader batches that `read` gives its argument in order (`QueryScan`; the command
/// line's `prescan_queries`, the records of `local::run_local`).
///
/// The batches end where the run stops before a batch's search, whose records are never written:
/// the end of `read` with an error (a reader error, or another error of LOSAT's reading, which the
/// search meets in its place) and a batch that NCBI fails at its set-up
/// (`archive::written_batch`, which `options` decide). A document that holds each report back
/// until the next query's arrives (a `-subject` XML2 or JSON document) never writes the last query
/// of the batches before such a stop.
///
/// Under `-parse_deflines` (`query_scopes`, without a batch yet) the read adds each batch that NCBI
/// does not fail to the scopes of the queries (`QueryScopes::add_batch_ids`; a batch that NCBI fails
/// reports nothing of its scope, review M3, 2026-11-20), which the search reads from
/// `QueryScan::query_scopes`. LOSAT's refusal of two queries of one scope with one id stops the run
/// at its batch, after the reports of the batches before, as a batch that NCBI fails does: the read
/// ends there, and the search gives the refusal where it adds that batch (`QueryScopes::read_ahead`;
/// line WQA D10 round 4, 2026-11-20). A refusal that the run's XML failure for its matrix name may
/// take (`ScopeRefusal::xml_takes`) does not end the read: the search's add of its batch decides
/// (`native::add_batch_scope`). The batches are the reader's (`read`), as NCBI counts them
/// (`query_batch::BatchCount`).
pub(super) fn scan_queries(
    options: &ResolvedOptions,
    mut query_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
    read: &mut dyn FnMut(&mut dyn FnMut(&[FastaRecord]) -> Result<()>) -> Result<()>,
) -> QueryScan {
    let mut scan = QueryScan::default();
    // The queries of the batches that the run writes.
    let mut written = 0usize;
    // The batches added to the scopes, and the refusals of the batches: those that the run's XML
    // failure for its matrix name may take (`ScopeRefusal::xml_takes`), after which the read goes
    // on, and the one that ends it.
    let mut batches = 0usize;
    let mut refusals = Vec::new();
    let scanned = read(&mut |batch| {
        if !super::archive::written_batch(batch, options) {
            anyhow::bail!("NCBI stops the run at this batch");
        }
        if let Some(scopes) = query_scopes.as_mut() {
            let ordered = super::input::scope_records(batch);
            let added = scopes.add_batch_records(
                ordered
                    .iter()
                    .map(|&(believed, length, place)| (believed, length, place.kept().is_some())),
                written,
            );
            if let Err(error) = added {
                let xml_takes = crate::blastinput::query_batch::ScopeRefusal::of(&error)
                    .is_some_and(crate::blastinput::query_batch::ScopeRefusal::xml_takes);
                refusals.push((batches, error));
                if !xml_takes {
                    anyhow::bail!("LOSAT refuses this batch");
                }
            }
            batches += 1;
        }
        written += batch.len();
        Ok(())
    });
    scan.query_scopes = query_scopes.map(|scopes| scopes.read_ahead(refusals));
    if scanned.is_err() {
        scan.stops_after = (written > 0).then_some(written);
    }
    scan
}

/// The document of outfmt 13, 14, 15 or 16 for `outfmt` (`None` for any other format).
pub(super) fn xml2_kind(outfmt: u8) -> Option<Xml2Kind> {
    match outfmt {
        13 => Some(Xml2Kind::Files13),
        14 => Some(Xml2Kind::Files14),
        15 => Some(Xml2Kind::Single15),
        16 => Some(Xml2Kind::Single16),
        _ => None,
    }
}

/// The writer of the XML2 or JSON document of a run (`kind`), which the run keeps across its
/// query batches: its count of reports and, with `-subject`, the report held back one query
/// (`Xml2Document`). `-subject` has one `Subject_N` per record of the file (`subjects`). `files`
/// are the side files of outfmt 13 and 14.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:544-554
pub(super) fn xml2_writer(
    kind: Xml2Kind,
    options: &ResolvedOptions,
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    files: RunSideFiles,
) -> RunXml2 {
    let params = Xml2Run {
        target: match shown {
            ShownSubjects::Fasta { .. } => Xml2Target::Subjects(subjects.len()),
            ShownSubjects::Database { .. } => Xml2Target::Database,
        },
        subject_names: match shown {
            ShownSubjects::Fasta { .. } => {
                crate::report::blast_xml2::subject_names(subjects.iter().map(FastaRecord::believed))
            }
            ShownSubjects::Database { .. } => None,
        },
        // `-ungapped` writes no gap costs; it needs `-comp_based_stats 0`, so no `cbs` either.
        gapped: options.gapped,
        cbs: i32::from(options.composition),
        query_gencode: Some(i32::from(options.query_gencode)),
        db_gencode: None,
        program_type: options.program_type(),
        query_dropped: false,
    };
    let delayed = params.holds_back();
    Xml2Writer::with_document(Xml2Document::with_files(kind, delayed, files), params)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:121 (cited at
// `blast_xml2::reports_held`)
/// Where BLASTX's run of the formats `formats` (the command line's one, or the library's) stops
/// for a matrix name that NCBI's BLAST XML report data does not know
/// (`blast_xml::matrix::xml_formatting_failure`; the first of the formats to fail stops the run),
/// with the fact of the search: subject records (`subject_set`: `-subject`, `m_IsBl2Seq`); BLASTX
/// does not iterate. Decided once for the run and given to the batch whose report fails
/// (`write_blastx_xml`), to the end of a run of one query (`report::write_epilog`) and to the
/// reads of the queries before the search (`native::run_inner`, `local::scan_xml_queries`).
pub(super) fn xml_matrix_failure(
    formats: &[ResolvedOptions],
    subject_set: bool,
) -> Option<crate::report::blast_xml::matrix::XmlMatrixFailure> {
    let outfmts: Vec<String> = formats
        .iter()
        .map(|options| options.outfmt.to_string())
        .collect();
    crate::report::blast_xml::matrix::xml_formatting_failure(
        outfmts.iter().map(String::as_str),
        formats.first()?.epilog_scoring().0,
        subject_set,
        false,
    )
}

/// Writes the documents of every query of `batches` (one query batch, after the
/// `queries_before` queries of the batches before it) through `document` (BLAST XML, or the XML2
/// / JSON documents) to `writer`: the document's header before the first query of the run, each
/// query's Iteration or report, and nothing else; the end of the document is `write_epilog`'s.
/// What LOSAT refuses (a query title or a title of a subject with hits that NCBI crashes on,
/// `names::Refusal`) is refused by BLASTN's rule (`blastn::blast_xml::write_blastn_xml`): BLAST XML
/// before this call's first byte, after the reports of the batches before; an XML2 or JSON
/// document where NCBI makes the report (`StructuredXml::hold_refused`), after the reports before
/// it. Every
/// other byte NCBI's stream writes or fails at by itself (`report::serial::xml`). A run that stops after
/// this batch (`stops`) never writes the `-subject` report of its last query, which NCBI holds
/// back (`written_queries`). NCBI's messages about the taxonomy database go to `diagnostics` at
/// the first `Hit` that needs them. Under `-parse_deflines`, `query_scopes` are the run's scopes
/// of the call's queries, how NCBI shows each query's result (`QueryScopesFrom::xml_show`).
#[allow(clippy::too_many_arguments)]
pub(super) fn write_blastx_xml<W: StructuredXml>(
    writer: &mut impl crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
    document: &mut W,
    options: &ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    batches: &[BatchResults],
    queries_before: usize,
    stops: bool,
    xml_matrix: Option<crate::blastinput::query_batch::XmlFailingQuery>,
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
) -> Result<()> {
    let gapped_karlin = gapped_karlin(options);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389 (cited at
    // `blast_xml::matrix::XmlMatrixFailure`)
    // The formatting table is found by the name as typed (`strcmp`): a lower-case name stops the
    // report data of the run's first query, or where the report is held of NCBI's next query of
    // another Seq-id (`XmlMatrixFailure::SecondQueryOrEnd`; `xml_matrix`, the run's
    // `xml_matrix_failure` at its query of the read-ahead scopes, `QueryScopes::xml_failing_query`),
    // in the batch of that query (`BLAST engine error:`, exit 3), before any byte of the reports; a
    // batch before it writes nothing (its reader messages and request posts are the batch loop's).
    let (matrix, (gap_open, gap_extend)) = options.epilog_scoring();
    let Some(positives) = FormattingMatrix::new(matrix) else {
        let failure =
            xml_matrix.context("LOSAT internal error: no run decision for an XML matrix")?;
        if failure.fails_in(queries_before..queries_before + queries.len()) {
            return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
        }
        return Ok(());
    };
    let (db_name, db_num, db_len, db_len_overflow, db_lines) = match shown {
        ShownSubjects::Fasta { .. } => (Vec::new(), 0, 0, false, [].as_slice()),
        ShownSubjects::Database { name, pairwise, .. } => (
            name.to_vec(),
            pairwise.num_sequences,
            pairwise.total_letters,
            pairwise.total_letters_overflow,
            pairwise.reopen_cerr.as_slice(),
        ),
    };
    let filter = filter::filter_string(
        None,
        options.seg.filter_options(),
        None,
        None,
        options.soft_masking,
    );
    let run = XmlRun {
        program: options.program().lower,
        app: options.app_name(),
        version: &format!(
            "{} {}",
            options.program().upper,
            crate::wording::report_version!()
        ),
        reference: REFERENCE_GAPPED_BLAST,
        db_name: &db_name,
        matrix: Some(matrix),
        expect: options.evalue,
        gap_open,
        gap_extend,
        reward_penalty: None,
        filter: &filter,
        pattern: None,
        db_num,
        db_len,
        db_len_overflow,
        db_lines,
        positives: Some(&positives),
    };
    // The definition line and message of every query, and the names of the subjects with hits, for
    // the written reports. An XML2 or JSON document refuses a report where NCBI makes it
    // (`per_report`: the loop below), BLAST XML before the call's first byte.
    let per_report = options.outfmt != 5;
    let shows = |query: usize| crate::blastinput::query_batch::xml_show_of(query_scopes, query);
    let call_queries: usize = batches.iter().map(|batch| batch.queries.len()).sum();
    let reports = written_queries(
        call_queries,
        stops,
        document.holds_back(),
        crate::blastinput::query_batch::held_start_of(query_scopes, call_queries),
    );
    let mut texts: Vec<std::result::Result<QueryText, XmlRefusal>> = Vec::new();
    let mut subject_cache: HashMap<usize, HitNames> = HashMap::new();
    // Every subject is loaded as itself.
    let loads = crate::report::db_subject::HitLoads::default();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-711
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2362
    // Every document writes the lists of each query that the cut to the hit list size keeps
    // (`TrimSeqAlign` counts following Seq-aligns of matching subject ids as one, as
    // `PruneSeqalign`): RPSTBLASTN's merged lists of several volumes, cut once per query
    // (`BatchResults::shown_lists`); every list otherwise.
    let repeats = crate::blastinput::query_batch::repeat_slice_from(query_scopes);
    'batches: for batch in batches {
        for qidx in 0..batch.queries.len() {
            if texts.len() == reports {
                break 'batches;
            }
            let lists = batch.shown_lists(qidx, options);
            let query = &queries[batch.query_ordinal + qidx];
            let has_hits = lists.iter().any(|list| reported(list, options.gapped));
            let labelled = crate::blastinput::query_batch::names_unshown_in(
                query_scopes,
                reports,
                document.holds_back(),
                batch.query_ordinal + qidx,
            );
            // A query read past its earlier record (`RepeatQuery`; the scopes number the batch's
            // queries as `queries`), looked up only when the run has repeats.
            let text = if repeats.is_empty() {
                query_text(
                    options.program().refusal,
                    query,
                    batch.search_skipped,
                    options.filtered_empty,
                    has_hits,
                    options.merged_volumes(),
                    labelled,
                )
            } else {
                query_text_with_repeats(
                    options.program().refusal,
                    query,
                    repeats,
                    batch.query_ordinal + qidx,
                    (
                        batch.search_skipped,
                        options.filtered_empty,
                        has_hits,
                        options.merged_volumes(),
                        labelled,
                    ),
                )
            };
            if !per_report {
                if let Err(refusal) = &text {
                    return Err(refusal.clone().into());
                }
                name_subjects(&mut subject_cache, &loads, shown, subjects, options, lists)?;
            }
            texts.push(text);
        }
    }
    // The refusal of the database counts that the written reports would print, and the start of
    // BLAST XML; that of an XML2 or JSON document is made with the run's prolog, and waits in
    // NCBI's buffer of the stream (`NcbiOstream::begin`).
    let mut buf: Vec<u8> = Vec::new();
    document.start((reports > 0).then_some(&run), &mut buf)?;
    if !buf.is_empty() {
        writer.write_all(&buf)?;
        buf.clear();
    }
    let loc = SubjectLoc::of(shown);
    let code = crate::utils::genetic_code::GeneticCode::from_id(options.query_gencode);
    let no_notes = TaxdbNotes::default();
    let mut taxdb_printer = match shown {
        ShownSubjects::Database { reported, .. } => reported.taxdb_notes(),
        ShownSubjects::Fasta { .. } => &no_notes,
    }
    .printer();
    // The rows of one HSP at a time, reused.
    let (mut qrow, mut srow): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
    // The queries written so far, by their texts.
    let mut written = 0usize;
    'batches: for batch in batches {
        for qidx in 0..batch.queries.len() {
            // The lists that the cut keeps, as above.
            let lists = batch.shown_lists(qidx, options);
            let ordinal = batch.query_ordinal + qidx;
            let query = &queries[ordinal];
            let show = shows(ordinal);
            let Some(text) = texts.get(written) else {
                // The held report that is never written (`written_queries`); the one held before
                // it is written, or fails (`CaughtException`: its message follows).
                let written = document.unwritten(&mut buf, show.joins_held);
                write_arrival(written, &buf, document, options, writer, diagnostics)?;
                buf.clear();
                break 'batches;
            };
            // The query whose id, title and length the result shows (`XmlShow::label`; its text
            // is that many texts back, the texts being in the order of the queries).
            let label = show.label.unwrap_or(ordinal);
            let label_text = &texts[written - (ordinal - label)];
            written += 1;
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2416
            // A report that LOSAT refuses (the title it shows, or that of a subject of its hits):
            // a `-db` document refuses it here, after the reports before it; a `-subject` document
            // writes the report held before it, and the refusal comes where NCBI makes this one.
            let refusal: Option<anyhow::Error> = match (label_text, text) {
                (Err(refusal), _) | (_, Err(refusal)) => Some(refusal.clone().into()),
                // BLAST XML's names are made above.
                _ if !per_report => None,
                _ => {
                    name_subjects(&mut subject_cache, &loads, shown, subjects, options, lists).err()
                }
            };
            if let Some(refusal) = refusal {
                let refused = document.hold_refused(&mut buf, show.joins_held, refusal);
                write_arrival(refused, &buf, document, options, writer, diagnostics)?;
                buf.clear();
                continue;
            }
            let (Ok(text), Ok(label_text)) = (text, label_text) else {
                anyhow::bail!(
                    "LOSAT internal error: a refused query text of BLAST XML was written"
                );
            };
            // A record cut to `-query_loc`: `query-len` is the interval's, the coordinates and
            // frames the record's (`RemapToQueryLoc`, `report::alignment`).
            let place = query.placement();
            let query_bioseq_len = if repeats.is_empty() {
                place.length
            } else {
                query.bioseq_length_with(place.length)
            } as SubjectPos;
            let masks = query_masks(batch, qidx, query);
            let shown_id = queries[label].names().query_id();
            let xml_query = XmlQuery {
                id: label_text.query_id(&shown_id),
                title: &label_text.title,
                len: i32::try_from(queries[label].sequence.len())?,
                stats: query_stats(batch, qidx, options.gapped, &gapped_karlin),
                message: text.message.as_deref(),
                // Read by XML2 and JSON alone: a query without NCBI's alignment set
                // (`BatchResults::has_alignment_set`).
                result: crate::report::blast_xml::ResultSet::of_batch(
                    batch.has_alignment_set(options),
                ),
                masks: &masks,
                joins_held: show.joins_held,
                found: false,
            };
            // The texts of the subjects that the query's report reads one by one, written where
            // NCBI loads the subject of each `Hit` (`HitSink::position`, `ReadCursor`).
            let mut reads = crate::report::query_warnings::ReadCursor::new(std::slice::from_ref(
                shown.query_reads(batch.query_ordinal + qidx),
            ));
            // What NCBI posts where it loads the subject of each `Hit` (`HitPosts`): those texts,
            // the posts of its read of the `Hit`'s definition line (`ShownSubjects::title_decodes`)
            // and the taxonomy database's messages.
            let mut posts = crate::report::query_warnings::HitPosts::new(reads.is_some());
            let written = document.query(&run, &xml_query, &mut buf, |sink| {
                // A subject whose HSPs the `Hit` of an earlier one shows (`hit_ranges`:
                // `joins_in_hit` of the `Hit`'s first subject).
                let hits = hit_ranges(
                    lists,
                    |list| reported(list, options.gapped).then_some(list.oid),
                    |first, oid| {
                        crate::report::db_subject::rank_joins_in_hit(
                            shown.parsed_subjects(),
                            first,
                            oid,
                        )
                    },
                );
                let title_decodes = shown.title_decodes();
                for range in hits {
                    // The copies of a database record that one `Hit` shows have the names of the one
                    // that NCBI's lookup gives first.
                    let named = match shown {
                        ShownSubjects::Database { .. } => lists[range.clone()]
                            .iter()
                            .filter(|list| reported(list, options.gapped))
                            .map(|list| list.oid)
                            .min()
                            .unwrap_or(lists[range.start].oid),
                        ShownSubjects::Fasta { .. } => lists[range.start].oid,
                    };
                    let names = subject_cache
                        .get(&named)
                        .context("names of a subject with hits")?
                        .names()?;
                    let hit = XmlHit::of(
                        names,
                        i64::from(i32::try_from(subjects[named].placement().length)?),
                    );
                    // NCBI's messages about the taxonomy database: opening and the volume's
                    // lookup at the first `Hit` that needs them, the lookup of the `Hit` every
                    // time.
                    posts.hit(
                        sink.position(),
                        &hit,
                        named as u32,
                        title_decodes,
                        |texts| taxdb_printer.at_names(names, texts),
                    )?;
                    sink.hit(&hit, |hsps| {
                        for list in lists[range]
                            .iter()
                            .filter(|list| reported(list, options.gapped))
                        {
                            let subject = &subjects[list.oid];
                            let subject_offset = subject.placement().offset as i32;
                            for hsp in list
                                .hsps
                                .iter()
                                .filter(|hsp| has_seqalign(hsp, options.gapped))
                            {
                                let identities = read_num_ident(hsp.identity as i64, None);
                                // The `catch` of an HSP whose subject's lookup throws comes before
                                // NCBI reads its rows (`HspSink::reads_alignment`).
                                if hsps.unaligned([XmlHsp::unaligned(
                                    hsp.hsp.score,
                                    hsp.bit_score,
                                    seqalign_evalue(hsp.evalue),
                                    identities,
                                )])? {
                                    continue;
                                }
                                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:173-175
                                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:243-245
                                // An HSP of length 0 (`empty_rows`): the Dense-seg of `-subject`'s
                                // mapped Std-seg throws first (`CreateDensegFromStdseg`); else the
                                // start of a row whose range the XML cannot take, the query's
                                // first (`empty_rows::reported_rows_range`: empty rows with `-db`
                                // and the rows that `-subject`'s mapper leaves,
                                // `SubjectLoc::of_list`; a leading gap left in a reported gapped
                                // edit script, for `-db` and `-subject` alike). NCBI catches it in
                                // `s_BlastXMLAddIteration` (`CaughtException`).
                                let list_loc = loc.of_list(list, options.gapped);
                                let thrown = if list_loc == SubjectLoc::Interval && rows_empty(hsp)
                                {
                                    Some(std_seg_lengths_not_accurate())
                                } else {
                                    reported_rows_range(hsp, list_loc == SubjectLoc::Interval)
                                        .map(row_range_exception)
                                };
                                if let Some(exception) = thrown {
                                    return Err(CaughtException(exception).into());
                                }
                                // The Seq-align's endpoints, lower first: the minus frame's
                                // outfmt 6 order is not the XML's.
                                let (query_from, query_to) =
                                    xml_rows(hsp, subject, query, &code, &mut qrow, &mut srow)?;
                                let (query_from, query_to) = (
                                    query_from + place.offset as i32,
                                    query_to + place.offset as i32,
                                );
                                let plus = hsp.hsp.frame > 0;
                                hsps.hsp(&XmlHsp {
                                    score: hsp.hsp.score,
                                    bit_score: hsp.bit_score,
                                    evalue: seqalign_evalue(hsp.evalue),
                                    query_from,
                                    query_to,
                                    hit_from: i64::from(hsp.hsp.s_start + 1 + subject_offset),
                                    hit_to: i64::from(hsp.seqalign_ends().1 + subject_offset),
                                    query_frame: translation_frame(
                                        plus,
                                        query_from.into(),
                                        query_to.into(),
                                        query_bioseq_len,
                                    ),
                                    hit_frame: 0,
                                    framed: [true, false],
                                    qrow: &qrow,
                                    srow: &srow,
                                    ops: Some(&hsp.edit_script),
                                    // The first residue of the row: the lowest nucleotide of the
                                    // interval on the plus strand, the highest on the minus
                                    // strand, where the row runs backwards.
                                    query_first: if plus { query_from - 1 } else { query_to - 1 },
                                    query_step: if plus { 3 } else { -3 },
                                    blastn: false,
                                    alignment_identities: identities,
                                })?;
                            }
                        }
                        Ok(())
                    })?;
                }
                Ok(())
            });
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:745-760
            // A query whose HSP throws (`CaughtException`): BLAST XML leaves its `Iteration`
            // open after the `Hit`s before (each written as it is made), the XML2 and JSON
            // documents leave its report out (`Xml2Document::report`; for `-subject`, whose
            // report is held, where the next query's arrives); the document's message follows
            // the report and the texts of its loads, and the next query is written. Another
            // failed query leaves its partial bytes in `buf`, which the error return drops.
            let caught = match written {
                Ok(()) => None,
                Err(error) => match error.downcast::<CaughtException>() {
                    Ok(CaughtException(exception)) => Some(crate::ncbi_exception::error_post_line(
                        None,
                        Some(options.app_name()),
                        &document.caught_message(&exception),
                    )),
                    Err(error) => return Err(error),
                },
            };
            posts.document(document.take_posts());
            crate::report::query_warnings::write_posts_to(
                &buf,
                &posts,
                0,
                &mut *writer,
                &mut *diagnostics,
                reads.as_mut(),
            )?;
            if let Some(post) = caught {
                writer.flush()?;
                diagnostics.write_all(&post)?;
                diagnostics.flush()?;
            }
            // A text whose read no `Hit` placed comes after the query's report; one that a cut
            // report left out goes to NCBI's next load that makes its ask (`ReadCursor::cut`).
            if let Some(reads) = reads.as_mut() {
                reads.before_query(1, &mut *writer, &mut *diagnostics)?;
            }
            buf.clear();
        }
    }
    Ok(())
}

/// Makes the names of the subjects with hits in `lists` (`HitNames`), each once: a title that NCBI
/// crashes on is the error.
fn name_subjects(
    names: &mut HashMap<usize, HitNames>,
    loads: &crate::report::db_subject::HitLoads,
    shown: &ShownSubjects<'_>,
    subjects: &[FastaRecord],
    options: &ResolvedOptions,
    lists: &[super::results::HspList],
) -> Result<()> {
    for list in lists.iter().filter(|list| reported(list, options.gapped)) {
        if let std::collections::hash_map::Entry::Vacant(slot) = names.entry(list.oid) {
            let parsed = match shown {
                ShownSubjects::Database { reported, .. } => reported.parsed_subject(list.oid),
                ShownSubjects::Fasta { .. } => None,
            };
            slot.insert(HitNames::of(
                loads,
                list.oid,
                parsed,
                None,
                options.app.name(),
                || subject_names(shown, &subjects[list.oid], list.oid, options.app.name()),
            )?);
        }
    }
    Ok(())
}

/// Writes `buf`, what `document` writes where a result arrives whose report is not made
/// (`StructuredXml::unwritten`, `hold_refused`: the report held before it), whose writing returned
/// `written` (`query_warnings::write_document_end`).
fn write_arrival<W: StructuredXml>(
    written: Result<()>,
    buf: &[u8],
    document: &mut W,
    options: &ResolvedOptions,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    let mut posts = crate::report::query_warnings::QueryWarnings::of_posts(&[], None, diagnostics);
    crate::report::query_warnings::write_document_end(
        written,
        buf,
        document,
        options.app_name(),
        writer,
        Some(&mut posts),
    )
}

/// The end of the document (`PrintEpilog`): its trailer when `queries` queries were formatted,
/// else the epilog's end of line alone. For the XML2 and JSON documents `xml2` is the run's
/// writer: it writes the report held back by a `-subject` run and the document's end; `app`
/// names the running application in its message (`ncbi_exception::error_post_line`).
pub(super) fn write_xml_epilog(
    writer: &mut impl crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
    app: &str,
    queries: usize,
    xml2: Option<&mut RunXml2>,
) -> Result<()> {
    let mut buf = Vec::new();
    let (finished, posts) = match xml2 {
        Some(xml2) => {
            let finished = xml2.finish(&mut buf).map_err(|error| {
                // The held report of a `-subject` run that fails (`CaughtException`): its
                // message, then the end of the document (`DocumentPosts::place_caught`).
                match error.downcast::<CaughtException>() {
                    Ok(CaughtException(exception)) => Ok(crate::ncbi_exception::error_post_line(
                        None,
                        Some(app),
                        &xml2.caught_message(&exception),
                    )),
                    Err(error) => Err(error),
                }
            });
            (finished, xml2.take_posts())
        }
        None => {
            // The epilog's insertion, line feed and flush (`BlastXmlWriter::finish`'s cuts).
            let mut document = BlastXmlWriter::new(queries);
            let finished = document.finish(&mut buf).map_err(Err);
            (finished, document.take_posts())
        }
    };
    let mut posts = posts;
    let post = match finished {
        Ok(()) => None,
        Err(Ok(post)) => posts.place_caught(post),
        Err(Err(error)) => return Err(error),
    };
    if let Some(post) = post {
        writer.flush()?;
        diagnostics.write_all(&post)?;
        diagnostics.flush()?;
    }
    write_with_posts(&buf, posts, writer, diagnostics)
}

/// Writes `buf`, a part of the document that holds no `Hit` (a held report and the document's
/// end), with what the document's writer posted while it wrote it (`StructuredXml::take_posts`),
/// each to `diagnostics` after the bytes before it (`query_warnings::write_posts_to`).
fn write_with_posts(
    buf: &[u8],
    posts: crate::report::blast_xml::DocumentPosts,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    let mut hits = crate::report::query_warnings::HitPosts::default();
    hits.document(posts);
    crate::report::query_warnings::write_posts_to(buf, &hits, 0, writer, diagnostics, None)
}

#[cfg(test)]
#[path = "blast_xml_taxonomy_error_tests.rs"]
mod taxonomy_error_tests;

#[cfg(test)]
#[path = "blast_xml_scan_tests.rs"]
mod scan_tests;
