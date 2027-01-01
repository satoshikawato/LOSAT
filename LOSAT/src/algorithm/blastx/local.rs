//! BLASTX over records in memory: one search over the records that LOSAT Web registered or the
//! library API read (`run_local`), or of the library's records against a database
//! (`run_local_database`), written in every requested output format. The query batches are
//! searched and reported by the command line's loop (`native::run_query_batches`).

use super::{
    archive,
    args::{BlastxArgs, ResolvedOptions, SemanticOptionsError},
    database::{BlastxDatabase, HeldBlastx, ReportedSubjects},
    empty_rows::SubjectLoc,
    held_record::HeldRecord,
    input::FastaRecord,
    input_source::{from_shared_ref, BatchCutter, CutSettings},
    native::{
        archive_error, database_search_error, engine, options_error, report_error, reported_batch,
        run_query_batches, write_empty_subject_warnings, ReportedAsks,
    },
    report::{self, LocalReport, RecordsParsed, ShownSubjects},
    runtime::BatchResults,
    subjects::Subjects,
};
use crate::algorithm::common::database::library_subject;
use crate::api::local_blast::{
    run_part_stderr, FormatProbe, FoundSubject, ReportOutputs, ReportedSubject,
};
use crate::api::QueryEnd;
use crate::blastinput::app::{self, Program};
use crate::blastinput::fasta_reader;
use crate::blastinput::seq_range::{parse_optional_range, record_cut, RangeRole, SequenceRange};
use crate::report::subject_scores::{RowReads, SubjectScores, TableReport};
use anyhow::{bail, ensure, Result};
use std::io::{self, Write};

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI formats one result set without searching again; several requested formats are several
// CBlastFormat printers over the same result set.
/// Runs one BLASTX search over already parsed records and writes every requested output format
/// from the same result (the entry of web ABI v2; the command line is `native::run`), and gives
/// the caller the final hit list (`ReportOutputs::hits`).
///
/// Each requested `-outfmt` is read as on the command line, and NCBI's checks of the options and
/// of the subjects come in the command line's order, before the search. The `-query` and
/// `-subject` values of `args` are used only as display names. Each format is the command line's
/// writer of it (`report::render_queries`); the side files of outfmt 13 and 14 and `-db` are
/// refused. Under `-parse_deflines` the records are those that the reader read with the ids of
/// their deflines (`api::input::read_search_inputs`, which LOSAT Web reads them with too), as for
/// the other programs. LOSAT Web asks for outfmt 0, 6 and
/// 7, 6 and 7 with a custom field list or delimiter too. `-subject_loc` and `-query_loc` cut the records as the command line cuts them: each
/// subject as it is read, each query as its batch is read (`native::run_inner`).
///
/// The records are those of NCBI's reader (`fasta_reader`): the queries as its nucleotide reader
/// reads them, the subjects as its protein reader reads them (`input_source::from_shared_ref`). Their messages are
/// written where BLASTX's reader writes them: a subject's as the subjects are read, a query's
/// before the report of the batch that holds it. Queries without a record are NCBI's
/// `Query is Empty!`.
pub fn run_local(
    mut args: BlastxArgs,
    query_records: &[fasta_reader::FastaRecord],
    query_end: &QueryEnd,
    subject_records: &[fasta_reader::FastaRecord],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    super::args::BLASTX_TASK.check(&mut args.task)?;
    // A search of records reads no database: `run_local_database` searches the database of `-db`.
    // `check_options` (LOSAT Web's `validate`) checks `-db` as the command line does (line WQA D12a).
    if args.db.is_some() {
        bail!(crate::api::local_blast::RUN_LOCAL_DB_REFUSAL);
    }
    let requested = requested_formats(outputs);
    let (choices, resolutions) = read_options(&args, &requested)?;
    crate::utils::threading::validate_threads(args.num_threads as usize)?;
    let archive_requested = choices.iter().any(|choice| choice.number() == Some(11));
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line
    // (`native::RunSetup::open`).
    let archive = archive::handle_for(
        &args,
        archive_requested,
        &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
    )
    .map(|handle| outputs.with_archive_outfmt(handle));
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input();
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| {
            search_records(
                &args,
                query_records,
                query_end,
                subject_records,
                (choices, resolutions),
                archive.as_ref(),
                outputs,
            )
        },
    )
}

/// `run_local` from the reading of the subjects on.
fn search_records(
    args: &BlastxArgs,
    query_records: &[fasta_reader::FastaRecord],
    query_end: &QueryEnd,
    subject_records: &[fasta_reader::FastaRecord],
    (choices, resolutions): ReadOptions,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // An imported strategy's subjects stand for `-subject`, with no name (`native::run_inner`).
    let subject_path = match (
        args.subject.as_deref(),
        args.import
            .as_ref()
            .is_some_and(|run| run.subjects.is_some()),
    ) {
        (Some(path), _) => path,
        (None, true) => std::path::Path::new(""),
        (None, false) => return Err(app::missing_subject_error()),
    };
    let diagnostics = &mut outputs.diagnostics;
    let subject_range = parse_subject_range(args)?;
    // NCBI reads the subjects before the queries, each record's messages as it is read, and cuts
    // each to its `-subject_loc` interval: a record whose interval starts more than one letter
    // past its end stops the reading after its messages (`native::run_inner`).
    let mut subjects = Vec::with_capacity(subject_records.len());
    for record in subject_records {
        let mut subject = from_shared_ref(record, args.lcase_masking)?;
        diagnostics.write_all(&record.warnings)?;
        if let Some(range) = &subject_range {
            let (from, to_exclusive) = record_cut(range, subject.sequence.len())?;
            // The lower case of the whole record, which outfmt 0's Sbjct rows and the hits show
            // (`x_soft_subject::x_set_subject_row_masks`), and the archive's Bioseqs.
            let keep_whole = archive.is_some()
                || args.strategy.is_some()
                || (args.lcase_masking && !subject.lowercase_masks.is_empty());
            subject.cut_in_place(from, to_exclusive, keep_whole);
        }
        subjects.push(subject);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
    if subjects.is_empty() {
        return Err(engine("Empty CBlastQueryVector"));
    }
    // `-out` (`run_to_file`) is made where the command line opens it (`native::run`).
    crate::api::local_blast::open_out(&mut outputs.formats)?;
    check_filtering(args)?;
    let query_range = parse_query_range(args)?;
    let (choices, mut resolved) =
        check_resolutions(args, &choices, resolutions, &mut **diagnostics, archive)?;
    for options in &mut resolved {
        options.query_range = query_range;
    }
    // The taxonomy database of the reports, where the command line asks (`native::run`).
    subject_taxonomy(&mut resolved, args.taxdb_setting.as_ref());
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:213-217
    // Records of an input read to its end; an end that reads past them (blank lines, a reader
    // error) is met in the first batch (`reader_batches`).
    if query_records.is_empty() && query_end.is_input() {
        diagnostics
            .write_all(format!("Warning: [{}] Query is Empty!\n", args.app_name()).as_bytes())?;
        return Ok(());
    }
    // The letters of a reader batch (`native::run_inner`).
    let batch_size = args.query_batch_size()? as usize;
    let xml_matrix = super::blast_xml::xml_matrix_failure(&resolved, true);
    // `-subject` under `-parse_deflines`: the records whose finds the read before the search and
    // the loop resolve (`SubjectFinding`), as the command line's (`native::run_inner`), for the
    // reports of every format of the call.
    let subject_formats: Option<Vec<_>> = args.id_scope.as_ref().map(|_| {
        resolved
            .iter()
            .map(super::report::FoundFormat::of)
            .collect()
    });
    let program = resolved.first().map(|options| options.program().refusal);
    let subject_records = subject_formats
        .as_deref()
        .zip(program)
        .map(|(formats, program)| {
            super::native::SubjectRecords::new(&subjects, formats, program, args.show_gis)
        });
    let subject_finds = args.id_scope.as_deref().zip(subject_records.as_ref());
    // The read before the search judges the finds as the search's take does, each format as its
    // command line alone, without changing the call's refusals (`query_bioseq::HeldRefusals`):
    // it only decides where the read ends, and the take decides for the call.
    let mut held = crate::report::query_bioseq::HeldRefusals::of(&outputs.formats);
    let scan_refusals: &mut dyn crate::report::query_bioseq::FormatRefusals = &mut held;
    let xml_scan = scan_xml_titles(
        &resolved,
        query_records,
        query_end,
        args.lcase_masking,
        query_range,
        batch_size,
        archive.is_some() || args.strategy.is_some(),
        true,
        // A `-subject` search keeps the run's scope for every format (`QueryScopeSpan::of`).
        (false, false),
        xml_matrix,
        args.parse_deflines,
        args.batch_scope.as_ref(),
        args.first_query_ordinal > 0,
        subject_finds.map(move |(ids, records)| (ids, records, scan_refusals)),
    )?;
    write_empty_subject_warnings(&subjects, args.app_name(), &mut **diagnostics)?;
    // NCBI's error of an XInclude format without a file name, where the command line gives it
    // (`native::run_inner`, blastx_app.cpp:251).
    outputs.xinclude_check(args.out.as_deref())?;
    // The environment of a search of subject records, after the subjects' warnings
    // (`native::run_inner`).
    app::check_search_environment(args.app().name(), true)?;
    let records_parsed = if args.parse_deflines {
        // The archive's listing of the records, made once before the search
        // (`db_subject::archive_listed`).
        let listing = crate::report::db_subject::ArchiveListing::of_run(
            subjects.iter().map(|record| record.believed()),
            outputs.writes_archive(),
            crate::report::db_subject::ArchiveQueries::Unknown,
        );
        // LOSAT's refusals of the records in outfmt 0 to 4, each such format's (`FormatRefusal`).
        RecordsParsed::of(&subjects, args.show_gis, args.app().name(), |parsed| {
            for (format, options) in outputs.formats.iter_mut().zip(&resolved) {
                if options.pairwise_view().is_some() {
                    format
                        .refusal
                        .check(crate::report::db_subject::check_pairwise_records(
                            parsed,
                            true,
                            args.app().name(),
                        ))?;
                }
                format
                    .refusal
                    .check(report::refuse_archived_records(&listing, options))?;
            }
            Ok(())
        })?
        .with_listing(listing)
    } else {
        RecordsParsed::default()
    };
    // Formats that have all failed alone at these checks end the call here: no prolog is written
    // and no batch is read or searched, as each one's run alone ended with its refusal here
    // (`ReportOutputs::end_if_all_failed`; line RG item X7-2h, review RV2H-1 A3).
    outputs.end_if_all_failed()?;
    let shown = ShownSubjects::Fasta {
        path: subject_path,
        parsed: &records_parsed,
        // Each batch's finds (`write_run`).
        seen: Default::default(),
    };
    // The errors of a `-subject` search (`native::run_inner`).
    let search_error = |error: anyhow::Error| -> anyhow::Error {
        // LOSAT's refusal, not an error of NCBI's engine, and an error that has NCBI's report
        // already (`native::search_error_as_is`).
        if super::native::search_error_as_is(&error) {
            super::native::search_error_held(error)
        } else {
            engine(error)
        }
    };
    report_batches(
        RunReports {
            lowercase: args.lcase_masking,
            query_records,
            query_end,
            query_range,
            batch_size,
            choices: &choices,
            resolved: &resolved,
            subjects: &subjects,
            shown,
            search_subjects: Subjects::Fasta(&subjects),
            serial_batches: args.parse_deflines,
            parse_deflines: args.parse_deflines,
            batch_scope: args.batch_scope.as_ref(),
            after_calls: args.first_query_ordinal > 0,
            batch_starts: false,
            batch_keys: false,
            database: None,
            archive,
            strategy: args.strategy.as_ref(),
            out: args.out.as_deref(),
            search_error: &search_error,
            xml_scan,
            xml_matrix,
            subject_finds,
        },
        outputs,
    )
}

/// What the reports `resolved` of a `-subject` search ask of the taxonomy database, through
/// `setting` (`common::database::subject_taxonomy`): asked by the command line (`native::run`)
/// and by a search of records (`search_records`) at the same point, after the options are
/// resolved. The reports share the organism report's database, as the other programs' formats.
pub(super) fn subject_taxonomy(
    resolved: &mut [ResolvedOptions],
    setting: Option<&crate::algorithm::common::database::TaxdbSetting>,
) {
    let taxonomy = crate::algorithm::common::database::subject_taxonomy(
        setting,
        resolved.iter().filter_map(|options| options.tabular),
    );
    for options in resolved {
        options.taxdb_found = taxonomy.found.unwrap_or(false);
        options.subject_taxdb = taxonomy.taxdb.clone();
    }
}

/// A `-db` search's part of `report_batches`.
struct DatabaseReports<'a> {
    database: &'a BlastxDatabase,
    pairwise: &'a crate::report::pairwise::PairwiseDatabase,
}

/// What `report_batches` reports: the checks of the options and of the inputs are done.
struct RunReports<'a> {
    /// `-lcase_masking`.
    lowercase: bool,
    query_records: &'a [fasta_reader::FastaRecord],
    /// How the reading of the records ended (`reader_batches`).
    query_end: &'a QueryEnd,
    query_range: Option<SequenceRange>,
    /// The letters of a reader batch.
    batch_size: usize,
    choices: &'a [app::FormatChoice],
    resolved: &'a [ResolvedOptions],
    /// The subject records; none for a database.
    subjects: &'a [FastaRecord],
    /// The subjects as the prolog and the epilog show them.
    shown: ShownSubjects<'a>,
    search_subjects: Subjects<'a>,
    /// `run_query_batches`.
    serial_batches: bool,
    /// `-parse_deflines` (`query_batch::QueryScopes`).
    parse_deflines: bool,
    /// `BlastxArgs::batch_scope`: the library's refusal or pre-applied repeats of the call's batch.
    batch_scope: Option<&'a crate::blastinput::query_batch::BatchScope>,
    /// Whether the call comes after others of one run (`first_query_ordinal` above 0,
    /// `query_batch::QueryScopes::after_calls`).
    after_calls: bool,
    /// Whether the scopes tell the batches apart (`QueryScopes::with_batch_starts`): a database
    /// search whose formats have both spans (`query_batch::outfmts_have_both_spans`, outfmt 5
    /// beside another format); never a `-subject` search.
    batch_starts: bool,
    /// Whether the scopes keep each batch's keys (`QueryScopes::with_batch_keys`): a database
    /// search with a description table beside outfmt 5
    /// (`query_batch::outfmts_describe_beside_xml`).
    batch_keys: bool,
    database: Option<DatabaseReports<'a>>,
    /// The BLAST archive (outfmt 11), when it is requested.
    archive: Option<&'a crate::report::archive::ArchiveHandle>,
    /// The search strategy file (`-export_search_strategy`, LOSAT Web's), when it is requested.
    strategy: Option<&'a crate::report::archive::strategy::StrategyExport>,
    /// The file of `api::run_to_file`, next to which outfmt 13 and 14 write their side files.
    out: Option<&'a std::path::Path>,
    search_error: &'a dyn Fn(anyhow::Error) -> anyhow::Error,
    /// The read of the queries before the search of BLAST XML and the XML2 and JSON documents
    /// (`scan_xml_titles`).
    xml_scan: super::blast_xml::QueryScan,
    /// Where the run's XML formats fail for a matrix name that NCBI's XML does not know
    /// (`blast_xml::xml_matrix_failure`, decided once for the run).
    xml_matrix: Option<crate::report::blast_xml::matrix::XmlMatrixFailure>,
    /// `-subject` under `-parse_deflines`: the ids of the records' reading (`BlastxArgs::id_scope`)
    /// and the records, whose finds the loop resolves (`subject_finds`).
    subject_finds: SubjectFinding<'a>,
}

/// `-subject` under `-parse_deflines`: the ids of the reading of the records
/// (`BlastxArgs::id_scope`) and the `-subject` records, whose finds as a query of a batch (line
/// RG-XT item X7-6) the read before the search and the loop resolve, as the command line's
/// (`native::SubjectRecords::resolve`); none in an ordinary run.
type SubjectFinding<'a> = Option<(
    &'a crate::seqid::id_scope::IdScope,
    &'a super::native::SubjectRecords<'a>,
)>;

/// The program of the run's texts (`ProgramName`), which is every format's.
fn run_program(resolved: &[ResolvedOptions]) -> super::args::ProgramName {
    resolved
        .first()
        .map_or(super::args::ProgramName::BLASTX, ResolvedOptions::program)
}

/// The strand of the queries that the call's set-up reads (`-strand` of its first options; the
/// options of a call's formats share the search's), for its scopes (`QueryScopes::with_strand`).
fn query_strand(resolved: &[ResolvedOptions]) -> crate::algorithm::blastn::args::QueryStrand {
    resolved.first().map_or(
        crate::algorithm::blastn::args::QueryStrand::Both,
        |options| crate::algorithm::blastn::args::QueryStrand::from_option(&options.strand),
    )
}

/// BLAST XML and the XML2 and JSON documents refuse a query title that NCBI crashes on
/// (`names::Refusal`) before the first byte, in the reports that they write; a `-subject` XML2 or
/// JSON document never writes
/// the last query of a run that stops at a later batch (`blast_xml::scan_queries`, on the records
/// in memory, read into the search's reader batches as the command line's `prescan_queries` reads
/// the file, and at the same place: before the subjects' warnings). With outfmt 5 among the
/// formats every report is written. `keep_whole`: the search keeps the whole letters of a cut
/// record (the archive's). Under `-parse_deflines` (`parse_deflines`) the read adds each batch
/// that the reader delivers to the scopes of the queries (`QueryScan::query_scopes`, read ahead),
/// as the command line's read does
/// (`blast_xml::scan_query_stream`): LOSAT's refusal of two queries of one scope with one id stops
/// the run at its batch (`QueryScopes::read_ahead`; line WQA D10 round 4, 2026-11-20), and the
/// batch that a reader error ends adds nothing (review M3, 2026-11-20). `batch_starts`: the scopes
/// tell the batches apart (`RunReports::batch_starts`). `batch_keys`: they keep each batch's keys
/// (`RunReports::batch_keys`).
#[allow(clippy::too_many_arguments)]
fn scan_xml_titles(
    resolved: &[ResolvedOptions],
    query_records: &[fasta_reader::FastaRecord],
    query_end: &QueryEnd,
    lowercase: bool,
    query_range: Option<SequenceRange>,
    batch_size: usize,
    keep_whole: bool,
    subject_set: bool,
    (batch_starts, batch_keys): (bool, bool),
    xml_matrix: Option<crate::report::blast_xml::matrix::XmlMatrixFailure>,
    parse_deflines: bool,
    batch_scope: Option<&crate::blastinput::query_batch::BatchScope>,
    after_calls: bool,
    subject_finds: super::blast_xml::SubjectScan<'_>,
) -> Result<super::blast_xml::QueryScan> {
    let structured: Vec<u8> = resolved
        .iter()
        .map(|options| options.outfmt)
        .filter(|outfmt| matches!(outfmt, 5 | 13..=16))
        .collect();
    let strand = query_strand(resolved);
    let program = run_program(resolved);
    let query_scopes = crate::blastinput::query_batch::QueryScopes::of_search(
        parse_deflines,
        subject_set,
        structured.contains(&5),
        program.upper,
    )
    .map(|scopes| {
        // The refusals name the running application (`ProgramName::refusal`, every format's).
        scopes
            .named(program.refusal)
            .with_batch_scope(batch_scope.cloned())
            .after_calls(after_calls)
            .with_query_range(query_range)
            .with_strand(strand)
            .with_xml_matrix_failure(xml_matrix)
            .with_batch_starts(batch_starts)
            .with_batch_keys(batch_keys)
    });
    let count = crate::blastinput::query_batch::BatchCount::of(query_scopes.as_ref());
    // A matrix name that NCBI's BLAST XML report data does not know fails the report data before
    // any report is written (`xml_matrix`, the run's `blast_xml::xml_matrix_failure`): no title is
    // checked, and the queries are read for their scopes alone.
    if structured.is_empty() || batch_size == 0 || (xml_matrix.is_some() && query_scopes.is_none())
    {
        return Ok(super::blast_xml::QueryScan::default());
    }
    let holds_back =
        crate::report::blast_xml2::reports_held(subject_set, false) && !structured.contains(&5);
    // A found record that `-query_loc` skips, whose Bioseq the archive among the formats writes,
    // is read again as the loop's resolve reads it (`read_records_again`).
    let earlier = subject_finds
        .is_some()
        .then(|| read_records_again(query_records, lowercase, 0));
    super::blast_xml::scan_queries(
        &resolved[0],
        holds_back,
        xml_matrix.is_none(),
        query_scopes,
        (subject_finds, earlier.as_ref()),
        &mut |deliver| {
            reader_batches(
                query_records,
                query_end,
                lowercase,
                query_range,
                batch_size,
                keep_whole,
                0,
                parse_deflines,
                count.clone(),
                deliver,
                &mut |_| Ok(()),
            )
        },
    )
    .map_err(report_error)
}

/// The call's reading again of its query records in memory (`query_records`, the input records,
/// those that `-query_loc` skips among them, in the case of `lowercase`), as the command line's
/// reader rereads the query file (`batch_views::reread_query_records`): a query whose ids repeat
/// those of an earlier record that the batches no longer hold reads that record whole, and the
/// `-subject` archive a found record that `-query_loc` skipped (`SubjectRecords::resolve`);
/// `around`: the letters on each side of a `-query_loc` interval that the reader keeps.
fn read_records_again(
    query_records: &[fasta_reader::FastaRecord],
    lowercase: bool,
    around: usize,
) -> crate::blastinput::earlier_records::EarlierRecords<'_, HeldRecord> {
    crate::blastinput::earlier_records::EarlierRecords::read_again(Box::new(
        move |inputs: &[usize]| -> Result<Vec<(usize, HeldRecord)>> {
            inputs
                .iter()
                .filter_map(|&input| {
                    query_records.get(input).map(|record| {
                        from_shared_ref(record, lowercase)
                            .map(|record| (input, HeldRecord::of(&record, around > 0)))
                    })
                })
                .collect()
        },
    ))
}

/// The subjects as the reports of a query batch show them: `shown`, or a database's sequences of
/// the batch.
fn batch_shown<'a>(
    database: Option<&DatabaseReports<'a>>,
    reported: Option<&'a ReportedSubjects>,
    shown: ShownSubjects<'a>,
) -> ShownSubjects<'a> {
    match (database, reported) {
        (Some(run), Some(reported)) => ShownSubjects::Database {
            name: run.database.name(),
            pairwise: run.pairwise,
            reported,
        },
        _ => shown,
    }
}

/// The reader batches of `query_records` as BLASTX's reader makes them (`input_source::BatchCutter`,
/// the command line's too), given to `deliver` in order: a record's messages (`warn`), then the
/// record. `query_range` (`-query_loc`) cuts each record to its interval (its whole letters kept
/// with `keep_whole`, the archive's); the skipped records are kept for the batch's scope
/// (`FastaRecord::skipped`) with `keep_skipped` (`input_source::QueryStream::keep_skipped`). Under
/// `-parse_deflines` (`count`) each record counts as NCBI's reader counts it
/// (`query_batch::BatchCount`). After the records comes `end`, as BLASTX's reader meets it after
/// the last record it read (`input_source::QueryStream::read_batches`): a reader error stops the
/// reading in the batch being read, after the messages of its records and of the record the
/// reader failed on, so that batch is never delivered (line WQA's D10, 2026-11-19); blank lines
/// alone, an input without a record, are a batch without a query (NCBI's `Empty
/// CBlastQueryVector`).
fn reader_batches(
    query_records: &[fasta_reader::FastaRecord],
    end: &QueryEnd,
    lowercase: bool,
    query_range: Option<SequenceRange>,
    batch_size: usize,
    keep_whole: bool,
    around: usize,
    keep_skipped: bool,
    count: Option<crate::blastinput::query_batch::BatchCount>,
    deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> Result<()> {
    let mut cutter = BatchCutter::new(CutSettings {
        range: query_range.as_ref(),
        keep_whole,
        around,
        keep_skipped,
        // The records in memory are read again whole (`read_records_again`).
        hold_skipped: false,
        batch_size,
        count,
    });
    for record in query_records {
        let query = from_shared_ref(record, lowercase)?;
        if !record.warnings.is_empty() {
            warn(&record.warnings)?;
        }
        cutter.add(query, deliver)?;
    }
    if let QueryEnd::Error(error) = end {
        if !error.warnings().is_empty() {
            warn(error.warnings())?;
        }
        return Err(error.app_error());
    }
    // An input without a line gives no batch; blank lines alone give one without a query.
    if query_records.is_empty() && !matches!(end, QueryEnd::BlankLines) {
        return Ok(());
    }
    cutter.finish(deliver)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:254-254
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:297-297
/// The prologs, the query batches (`run_query_batches`) with the reports of each in every format,
/// the epilogs and the hit list of a search of records.
fn report_batches(mut run: RunReports<'_>, outputs: &mut ReportOutputs<'_>) -> Result<()> {
    // The scopes that the read before the search made (`scan_xml_titles`), which the search's
    // batches then keep.
    let read_ahead_scopes = run.xml_scan.query_scopes.take();
    let run = &run;
    let &RunReports {
        resolved,
        subjects,
        shown,
        ref database,
        out,
        ..
    } = run;
    // Whether every format is the archive, which NCBI writes without the prefetch (`render`).
    let only_archive = outputs.only_archive();
    let ReportOutputs {
        other_outfmts,
        formats,
        diagnostics,
        later_warnings,
        hits: hits_sink,
        observer,
        html_posts,
    } = outputs;
    let mut later = later_warnings.as_deref_mut();
    // The caller's receivers of the side files of outfmt 13 and 14.
    let side_sinks: Vec<_> = formats
        .iter()
        .map(|format| format.sink.side_files().cloned())
        .collect();
    // What a refusal of each format's checks does (`FormatRefusal`), beside its writer.
    let mut refusals: Vec<&mut crate::api::local_blast::FormatRefusal> = Vec::new();
    let writers = formats
        .iter_mut()
        .map(|format| {
            refusals.push(&mut format.refusal);
            crate::cli::NcbiOstream::sink(&mut format.sink)
        })
        .collect::<io::Result<Vec<_>>>()?;
    // A run whose XML documents could still refuse after their first byte (a `-subject` title, a
    // later batch's taxonomy database or subject with parsed Seq-ids, the database counts of the
    // reports: `blast_xml::documents_may_refuse`, the command line's decision too) holds every
    // format in order (`blast_xml::HeldFormats`), as the command line holds its document
    // (`blast_xml::HeldOutput`), so that the refusal follows no byte.
    let outfmts: Vec<i32> = resolved
        .iter()
        .map(|options| i32::from(options.outfmt))
        .collect();
    let xml_may_refuse = super::blast_xml::documents_may_refuse(
        &outfmts,
        database.as_ref().map(|run| run.database),
        subjects,
    );
    let hold = xml_may_refuse.then(super::blast_xml::HeldFormats::new);
    // The hold comes between a format's stream and the caller's writer, which has no stream of
    // NCBI's (`cli::NcbiOstream::held`): it keeps the writes and flushes in order.
    let mut writers: Vec<crate::cli::NcbiOstream<'_>> = match &hold {
        Some(hold) => {
            hold.hold();
            writers
                .into_iter()
                .map(|writer| crate::cli::NcbiOstream::held(hold.writer(writer)))
                .collect()
        }
        None => writers,
    };
    // The writer of each XML2 or JSON document (outfmt 13 to 16), which the run keeps across the
    // query batches (`native::run_inner`). The side files of 13 and 14 go next to `out` or to the
    // caller's receiver.
    let mut documents: Vec<_> = resolved
        .iter()
        .zip(&side_sinks)
        .map(|(options, sink)| {
            super::blast_xml::xml2_kind(options.outfmt).map(|kind| {
                let files = crate::report::blast_xml2::run_side_files(kind, out, sink.as_ref());
                // A run that holds its formats holds the side files of 13 and 14 too.
                let files = match &hold {
                    Some(hold) => hold.side_files(files),
                    None => files,
                };
                super::blast_xml::xml2_writer(kind, options, subjects, &shown, files)
            })
        })
        .collect();
    let wants_hits = hits_sink.is_some();
    let written = write_run(
        run,
        read_ahead_scopes,
        &mut writers,
        &mut refusals,
        &mut documents,
        wants_hits,
        only_archive,
        diagnostics,
        html_posts,
        &mut later,
        observer,
        other_outfmts,
    );
    // What the hold kept. A run that ends: every format, in order. A run that stops with an
    // error: nothing after one of the documents' refusals and the bytes of the batches before
    // after any other error (`HeldFormats::end_document_with`), as the command line. A write that
    // fails there is the run's error in place of the run's own, as without the hold. A format
    // that failed alone (`FormatRefusal`) gets nothing of what was held: its bytes are dropped
    // with the hold, so that its writer never had them.
    let refused = |sink: usize| refusals[sink].refused();
    // The observer's events of a held run come before its bytes reach their sinks, so a position
    // read from a sink at an event is not that of the event (`FormatObserver`): the same for every
    // hold of this function, a `-subject` run's too.
    match (&hold, &written) {
        (Some(hold), Ok(_)) => hold.release(&refused)?,
        (Some(hold), Err(error)) => hold.end_document_with(error, &refused)?,
        (None, _) => {}
    }
    let RunHits {
        hits: run_hits,
        subjects: run_subjects,
        found: run_found,
        scores: run_scores,
    } = written?;
    if let Some(sink) = hits_sink {
        sink(std::sync::Arc::new(run_hits));
        if let (Some(database), Some(observer)) = (database, observer.as_deref_mut()) {
            observer.database_subjects(run_subjects, database.database.db.is_restricted());
            if !run_found.is_empty() {
                observer.found_subjects(run_found);
            }
        }
        if let (Some(scores), Some(observer)) = (run_scores, observer.as_deref_mut()) {
            observer.subject_scores(scores);
        }
    }
    Ok(())
}

/// The run's diagnostics as the writer of a query batch's shared warnings for one format
/// (`write_run`): it tells whether the format wrote any text there, which marks the batch as
/// warned whatever became of the format's report afterwards. No NCBI counterpart: NCBI's
/// command line writes one format. It counts any text, not only the queries' warnings: the
/// formats that share the diagnostics in LOSAT Web (outfmt 6 and 7 of the other search) run the
/// same checks and stop at the same row (review r3 of 2026-11-20, L1).
struct SharedWarnings<'a> {
    diagnostics: &'a mut dyn Write,
    wrote: bool,
}

impl Write for SharedWarnings<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let written = self.diagnostics.write(bytes)?;
        self.wrote |= written > 0;
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.diagnostics.flush()
    }
}

/// What `write_run` hands over of the run's hit list.
struct RunHits {
    hits: Vec<crate::report::pairwise::PairwiseHit>,
    /// The database sequences that the hit list names (`FormatObserver::database_subjects`).
    subjects: Vec<ReportedSubject>,
    /// The pairs whose sequence the scope finds as a query (`FormatObserver::found_subjects`).
    found: Vec<FoundSubject>,
    /// `FormatObserver::subject_scores`, `None` where the observer does not read them.
    scores: Option<Vec<SubjectScores>>,
}

/// `report_batches` from the prologs to the epilogs, into `writers` (each format's, behind the
/// hold of a run that holds its formats) and `documents` (the writer of each XML2 or JSON
/// document): whatever ends it, `report_batches` then ends the hold. `refusals` say what a
/// refusal of each format's checks does (`FormatRefusal`): a format that fails alone writes
/// nothing after it, and the first format that is still written writes the warnings that the
/// formats share. `only_archive`: every format is the archive (`ReportOutputs::only_archive`).
/// `later`: by format, the caller's receivers (`ReportOutputs::later_warnings`,
/// `local_blast::later_receivers`): each format's standard error of its reports, as the command
/// line's run of it writes them, the first written format's copied from the diagnostics.
/// `html_posts`: where the `-html` reports' posts go apart from `diagnostics`
/// (`ReportOutputs::html_posts`). Returns the run's hit list (`wants_hits`) and what goes with it.
#[allow(clippy::too_many_arguments)]
fn write_run(
    run: &RunReports<'_>,
    read_ahead_scopes: Option<crate::blastinput::query_batch::QueryScopes>,
    writers: &mut [crate::cli::NcbiOstream<'_>],
    refusals: &mut [&mut crate::api::local_blast::FormatRefusal],
    documents: &mut [Option<super::blast_xml::RunXml2>],
    wants_hits: bool,
    only_archive: bool,
    diagnostics: &mut &mut (dyn Write + Send),
    html_posts: &mut Option<&mut (dyn Write + Send)>,
    later: &mut Option<&mut [crate::api::local_blast::LaterPosts]>,
    observer: &mut Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
    other_outfmts: &[&str],
) -> Result<RunHits> {
    let &RunReports {
        lowercase,
        query_records,
        query_end,
        query_range,
        batch_size,
        choices,
        resolved,
        subjects,
        shown,
        search_subjects,
        serial_batches,
        parse_deflines,
        batch_scope,
        after_calls,
        batch_starts,
        batch_keys,
        ref database,
        archive,
        strategy,
        search_error,
        ref xml_scan,
        xml_matrix,
        subject_finds,
        ..
    } = run;
    // A later search of its call (`ReportOutputs::later_search`, whose `-html` posts go apart): no
    // format of it is the call's first, so none writes the batches' shared warnings; each writes
    // them to its receiver or nowhere, as a later format of the call.
    let later_search = html_posts.is_some();
    // The query whose batch the run's XML failure stops, of the scopes read ahead
    // (`QueryScopes::xml_failing_query`).
    let xml_matrix = xml_matrix.map(|failure| {
        crate::blastinput::query_batch::QueryScopes::xml_failing_query(
            read_ahead_scopes.as_ref(),
            failure,
        )
    });
    // Under `-parse_deflines`, the scopes of the batches' queries (`QueryScopes`): with outfmt 5 and
    // 13 to 16 the read before the search made them (`scan_xml_titles`, `QueryScopes::read_ahead`),
    // whose refusal comes where the loop takes its batch; else the batches add theirs where the loop
    // takes them (`native::add_batch_scope`), as the command line's (`native::run_inner`). Either
    // way a batch that a reader error ends adds none (review M3, 2026-11-20), and LOSAT's refusal of
    // two queries with one id stops the run at the batch of the second, after the reports of the
    // batches before (line WQA D10 round 4, 2026-11-20), in the form of every program (round 5).
    let xml = choices.iter().any(|choice| choice.number == 5);
    let strand = query_strand(resolved);
    let program = run_program(resolved);
    let query_scopes = std::cell::RefCell::new(read_ahead_scopes.or_else(|| {
        crate::blastinput::query_batch::QueryScopes::of_search(
            parse_deflines,
            database.is_none(),
            xml,
            program.upper,
        )
        .map(|scopes| {
            // The refusals name the running application (`ProgramName::refusal`).
            scopes
                .named(program.refusal)
                .with_batch_scope(batch_scope.cloned())
                .after_calls(after_calls)
                .with_query_range(query_range)
                .with_strand(strand)
                .with_batch_starts(batch_starts)
                .with_batch_keys(batch_keys)
        })
    }));
    // The first format that the search writes, as in its batches and epilogs.
    let first = crate::api::local_blast::FormatRefusal::first_written(
        refusals.iter().map(|refusal| &**refusal),
    );
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:254-254
    for (index, (writer, options)) in writers.iter_mut().zip(resolved).enumerate() {
        // A format that failed alone before (the `-db` list's sums, a `-subject` record's ids) has
        // no prolog, as its run alone ended there.
        if refusals[index].refused() {
            continue;
        }
        let caller_posts = html_posts
            .as_deref_mut()
            .map(|posts| posts as &mut dyn Write);
        // A later format's `-html` prolog posts its references' reads as a run of it alone, also
        // without a receiver (`report::write_prolog`'s `html_posts`; line RG T4a2 fix round 2,
        // review c C3).
        let (mut warnings, posts) = if Some(index) == first || later.is_some() {
            let place = (&mut *later, index, later_search);
            let warnings = run_part_stderr(place, Some(index) == first, &mut **diagnostics);
            (warnings, caller_posts)
        } else {
            let posts =
                crate::report::query_warnings::html_posts_sink(caller_posts, &mut **diagnostics);
            (crate::api::local_blast::ReportStderr::Dropped, Some(posts))
        };
        crate::report::query_warnings::unsaved(archive, || {
            report::write_prolog(writer, &mut warnings, posts, options, subjects, &shown)
        })
        .map_err(report_error)?;
        if let Some(document) = &mut documents[index] {
            let mut start = Vec::new();
            document.document_mut().start(&mut start);
            writer.write_all(&start)?;
        }
        writer.flush()?;
    }
    // NCBI: a batch size of 0 makes the first batch empty, and its query factory refuses it.
    if batch_size == 0 {
        return Err(engine("Empty CBlastQueryVector"));
    }
    // The search's options are those of every format; the formats differ only in the counts of
    // the pairwise report (`run_report_counts_with`).
    let search_options = &resolved[0];
    // The Bioseq of a cut record in the archive and the search strategy's request holds its whole
    // letters (`FastaRecord::cut_in_place`), as the command line's reader keeps them
    // (`native::run_inner`).
    let keep_whole = archive.is_some() || strategy.is_some();
    // With `-subject`, the letters around each `-query_loc` interval that the Seq-loc mapper can
    // read into a query row (`empty_rows::query_letters_around`), as the command line's reader.
    let around = match database {
        Some(_) => 0,
        None => super::empty_rows::query_letters_around(search_options, subjects),
    };
    // The records that `-query_loc` skips, for NCBI's scope of a batch's prefetch, where a
    // prefetch of the run can stop, and under `-parse_deflines` for the scopes of the queries
    // (as the command line's reader, `native`).
    let keep_skipped = query_range.is_some()
        && (parse_deflines
            || database
                .as_ref()
                .is_some_and(|run| run.database.prefetch_can_stop()));
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:261-264 (cited at
    // `native::run_inner`'s `batch_take`)
    // The loop's takes of a reader batch, as the command line's (`native::BatchTake`): the batch
    // joins the scopes of the queries (line WQA D10 round 5, 2026-11-20) and, with LOSAT Web's
    // `-export_search_strategy` (the library refuses the option, `api::search::file_options`), its
    // request is written before the loop looks at the batch's search. Its resolve of the finds of
    // the `-subject` records judges each format alone, as the reports do (`refusals`, shared by the
    // take of a batch and its report, which the loop calls one after the other).
    let refusals = std::cell::RefCell::new(refusals);
    let batch_take = super::native::BatchTake::new(
        &query_scopes,
        strategy,
        archive,
        search_options,
        search_subjects,
        search_error,
        database.is_none().then_some(subjects),
    )
    .with_earlier_records(read_records_again(query_records, lowercase, around), around)
    .with_subject_finds(
        subject_finds.map(|(ids, _)| ids),
        subject_finds.map(|(_, records)| records),
        &refusals,
    );
    // Each batch as the loop searches and reports it (`native::BatchTake::deliver_views`).
    let mut read = |deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
                    warn: &mut dyn FnMut(&[u8]) -> Result<()>|
     -> Result<()> {
        reader_batches(
            query_records,
            query_end,
            lowercase,
            query_range,
            batch_size,
            keep_whole,
            around,
            keep_skipped,
            crate::blastinput::query_batch::BatchCount::of_search(
                parse_deflines,
                database.is_none(),
                xml,
                program.upper,
            ),
            &mut |queries| batch_take.deliver_views(queries, deliver),
            warn,
        )
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
    // What the run writes before its query batches ends here.
    if let Some(observer) = observer.as_deref_mut() {
        observer.queries_begin();
    }
    let made_hits = wants_hits || choices.iter().any(|choice| choice.number == 0);
    let mut run_hits = Vec::new();
    // A database's sequences that the run's hit list names (`FormatObserver::database_subjects`),
    // and the place in them of each ordinal id: a batch names them by its own ranks.
    let mut run_subjects: Vec<ReportedSubject> = Vec::new();
    let mut subject_places = std::collections::HashMap::new();
    // The pairs of the run's hit list whose sequence the scope finds as a query.
    let mut run_found: Vec<FoundSubject> = Vec::new();
    let mut run_scores =
        crate::api::local_blast::wants_subject_scores(wants_hits, observer.as_deref())
            .then(Vec::new);
    let mut first_hsp = 0;
    let asks = ReportedAsks::of_all(resolved, other_outfmts);
    // Each format as line RG item X7 sorts its report: the checks of the batches' finds judge each
    // as its command line alone (`native::reported_batch`, `native::check_subject_finds`).
    let found_formats: Vec<_> = resolved
        .iter()
        .map(super::report::FoundFormat::of)
        .collect();
    // NCBI's scope of the query records at each batch's prefetch (`native::BatchScopes`; under
    // `-parse_deflines` the run's scopes, `QueryScopes::at_prefetch`).
    let batch_scopes =
        super::native::BatchScopes::new(xml, database.as_ref().map(|run| run.database));
    let mut rps_scope = RpsScopePosts::default();
    let mut render = |diagnostics: &mut dyn Write,
                      queries: &[FastaRecord],
                      results: &mut Vec<BatchResults>,
                      queries_before: usize,
                      pool: Option<&crate::utils::threading::SearchPool<'_>>|
     -> Result<()> {
        let mut held = refusals.borrow_mut();
        let refusals = &mut **held;
        // The batch's set-up has written its `EffectiveSearchSpace` option, which the next batch's
        // search strategy request holds (`take` below).
        batch_take.note_searched(queries, results, queries_before)?;
        // `-subject` under `-parse_deflines`: the batch's finds of its records (line RG-XT item
        // X7-6), which its reports check below, as the command line's (`native::run_inner`).
        let batch_finds = batch_take.subject_finds(queries_before);
        // Every format and the hit list read the lists in the order of the reports.
        report::sort_lists(results, SubjectLoc::of_run(database.is_some()));
        // A stop leaves some of them unsorted.
        crate::utils::stop::check()?;
        // rpstblastn: the lines of the batch's RPS search, which the run of every format writes,
        // and those of the scope's first read, below (`native::rps_posts`).
        let (rps_posts, scope_reads) = super::native::rps_posts(
            database.as_ref().map(|run| run.database),
            resolved,
            |format| !refusals[format].refused(),
            results,
            queries,
            query_scopes
                .borrow()
                .as_ref()
                .map(|scopes| scopes.numbered_from(queries_before)),
        );
        rps_posts.read.write(&mut *diagnostics, archive)?;
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:283-288 (cited at
        // `native::run_inner`'s batches)
        // A database: the titles of the batch's reported sequences, read in NCBI's traceback
        // (`native::batch_titles`). Then the prefetch before the batch's reports reads
        // `PRE_FETCH_SEQS_LIMIT` (not with the archive alone): a value that NCBI cannot convert
        // stops the first batch here (`app::check_prefetch_environment`).
        let titles = match database {
            Some(run) => super::native::batch_titles(
                run.database,
                search_subjects,
                results,
                search_options.gapped,
                batch_scopes.at_loads(asks, queries, &query_scopes.borrow(), queries_before),
                (&mut *diagnostics, archive, &mut |read, diagnostics| {
                    let refused = refusals.iter().map(|refusal| refusal.refused());
                    let formats = written_formats(resolved, refused);
                    let later = (&mut *later, later_search);
                    write_read_post(read, &formats, later, (diagnostics, archive))
                }),
            )?,
            // `-subject`: the remap of the batch's Seq-aligns may stop the run here
            // (`native::subject_remap_stop`).
            None => {
                super::native::subject_remap_stop(
                    queries,
                    subjects,
                    results,
                    search_options.gapped,
                )?;
                None
            }
        };
        app::check_prefetch_environment(only_archive)?;
        if titles.is_some() {
            let refused = refusals.iter().map(|refusal| refusal.refused());
            rps_scope.write(
                &rps_posts.scope,
                &scope_reads,
                &written_formats(resolved, refused),
                (&mut *later, later_search),
                (&mut *diagnostics, archive),
            )?;
        }
        // The formats mute the archive's handle in turn (as in the other programs); their end,
        // or an error that returns before it, unmutes it and drops the posts held for the archive
        // that it did not reach (`SearchFormats`).
        let search_formats = archive.map(crate::report::archive::ArchiveHandle::formats);
        // A database: the batch's reported sequences, and its hit lists named by their ranks. The
        // posts of the batch's prefetch are written after it, whether it stops or not: which
        // formats write them is known once the batch's checks have refused theirs.
        let scope = || batch_scopes.of_batch(queries);
        let mut prefetch_posts = Vec::new();
        let batch = match database {
            Some(run) => reported_batch(
                run.database,
                search_subjects,
                titles,
                (search_options, &found_formats, &mut *refusals),
                asks,
                results,
                (queries, queries_before, Some(query_records.len())),
                query_scopes
                    .borrow()
                    .as_ref()
                    .map(|scopes| scopes.numbered_from(queries_before)),
                &scope,
                &mut prefetch_posts,
            )
            .map(Some),
            None => Ok(None),
        };
        if !prefetch_posts.is_empty() {
            // The archive saves none of them: a run of it alone does not prefetch.
            if let Some(handle) = archive {
                handle.set_muted(true);
            }
            let refused = refusals.iter().map(|refusal| refusal.refused());
            write_prefetch_posts(
                &prefetch_posts,
                &written_formats(resolved, refused),
                (&mut *later, later_search),
                &mut *diagnostics,
            )?;
            if let Some(handle) = archive {
                handle.set_muted(false);
            }
        }
        let mut reported = batch?;
        batch_scopes.reported(queries);
        // `-subject`: the reported pairs whose record the scope finds as a query, which the
        // reports of every format of the call write, else LOSAT's refusal, each format as alone
        // (`native::check_subject_finds`, with the search's options). The archive's finds are
        // those that `SubjectRecords::resolve` decided, which the command line's archive does not
        // check again (`native::ArchiveBatch`): a batch whose formats still written are the
        // archive alone checks none (line RG-XT item X7-6c, lead decision 5), but under
        // `-query_loc`, whose reported finds stay refused (item qloc-ownid), as TBLASTN's.
        let archive_alone = resolved
            .iter()
            .zip(refusals.iter())
            .all(|(options, refusal)| refusal.refused() || options.outfmt == 11);
        let checks_finds = !archive_alone || query_range.is_some();
        // The run's scopes as the batch numbers its queries, for the finds and the observer.
        let run_scopes = query_scopes.borrow();
        let call_scopes = run_scopes
            .as_ref()
            .map(|scopes| scopes.numbered_from(queries_before));
        let found = match shown {
            ShownSubjects::Fasta { parsed, .. } if database.is_none() && checks_finds => {
                super::native::check_subject_finds(
                    &batch_finds,
                    (&parsed.subjects, subject_finds.map(|(_, records)| records)),
                    results,
                    queries,
                    call_scopes,
                    (search_options, &mut *refusals),
                )?
            }
            _ => Default::default(),
        };
        let shown = shown.with_seen(found.numbered_from(queries_before));
        let hits = match made_hits {
            true => Some(
                report::pairwise_hits(
                    search_options,
                    queries,
                    reported
                        .as_ref()
                        .map_or(subjects, ReportedSubjects::records),
                    &batch_shown(database.as_ref(), reported.as_ref(), shown),
                    results,
                    None,
                )
                .map_err(report_error)?,
            ),
            false => None,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
        // The statistics and the messages of each query of the batch for the observer.
        if let Some(observer) = observer.as_deref_mut() {
            super::blast_xml::observe_query_stats(
                search_options,
                results,
                (
                    queries,
                    crate::blastinput::query_batch::repeat_slice_from(call_scopes),
                ),
                queries_before,
                &mut *observer,
            );
        }
        drop(run_scopes);
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:289-290
        // Whether a format of the batch wrote the warnings that the formats share. This is
        // LOSAT's own: NCBI's command line writes one format. The first format that is written
        // writes them, and the diagnostics hold that format's standard error of the batch. The
        // batch is warned once a format wrote its report of the batch whole or wrote any text to
        // the diagnostics, also where its report then stopped (it failed alone after a query's
        // warning: the formats after it do not write that warning again). A format that its
        // checks refused before its first text there leaves the warnings to the next
        // (`SharedWarnings`; line WQA, 2026-11-20: the flag was read off the refusal, so a format
        // that stopped after a warning left the next one to write the same warning again). In a
        // later search of the call the batch counts as warned: the call's first format, an
        // earlier search's, wrote them (`later_search`).
        let mut warned = later_search;
        for (index, ((writer, options), refusal)) in writers
            .iter_mut()
            .zip(resolved)
            .zip(refusals.iter_mut())
            .enumerate()
        {
            // A format that failed alone, or diverged in the call's shared search, writes nothing
            // more there: the next is the search's first written one (`ReportOutputs::lead`).
            if refusal.refused() {
                continue;
            }
            // The warnings that a format other than the archive writes are not the archive's
            // messages (a call with several formats, `run_local`): a run of the archive alone
            // writes none of the queries' result warnings (`write_blastx_archive`).
            if let Some(handle) = archive {
                handle.set_format(index, options.outfmt == 11);
            }
            // The warnings of the batch's queries are written once, with the first format that
            // is written.
            let mut quiet = io::sink();
            let report_format = app::ReportFormat::from_number(i32::from(options.outfmt));
            let warns = !warned;
            // Each format's standard error of the batch's reports also goes to the caller's
            // receiver of the format (`local_blast::later_receivers`): the first written format's
            // is copied there from the diagnostics, a later format's goes there alone, with its
            // writer's posts (a Seq-annot's, the BLAST archive's) and the queries' warnings that
            // its report writes; one whose report stops has given what it wrote until then, and
            // the caller counts each line on top of the lines that every format's run writes
            // (line WQA's sweep, D3 review r3, 2026-11-19; line WQA's walk F2, plan C',
            // 2026-12-24).
            let receivers = crate::api::local_blast::later_receivers(
                || report_format,
                later,
                index,
                later_search,
                warns,
            );
            let mut shared = SharedWarnings {
                diagnostics: &mut *diagnostics,
                wrote: false,
            };
            // A `-html` report's posts of its reads of NCBI's formatter registries are what a run
            // of its format alone posts, at any place among the formats, as in the other four
            // programs (`query_warnings::report_posts`): with the format's standard error where it
            // goes to the diagnostics or to the format's receiver, else to the diagnostics also
            // where the format's standard error goes nowhere (line RG T4a2 fix round 2, review c
            // C3 = review d D5), or the call's receiver of them (`ReportOutputs::html_posts`).
            let mut caller_posts = html_posts
                .as_deref_mut()
                .map(|posts| posts as &mut dyn Write);
            let mut copied;
            // Without receivers a later format's standard error goes nowhere
            // (`LaterReceivers::dropped`).
            let (warnings, report_posts): (&mut dyn Write, Option<&mut dyn Write>) = match receivers
            {
                crate::api::local_blast::LaterReceivers {
                    copy: Some(receiver),
                    ..
                } => {
                    // BLASTX's reports write none of the search's posts: every format
                    // writes the queries' warnings and its reads' texts.
                    copied = crate::api::local_blast::ReportStderr::Copied {
                        diagnostics: &mut shared,
                        receiver,
                        shared_posts: None,
                    };
                    (&mut copied, caller_posts.take())
                }
                crate::api::local_blast::LaterReceivers {
                    own: Some(receiver),
                    ..
                } => (receiver, caller_posts.take()),
                _ if warns => (&mut shared, caller_posts.take()),
                _ => (&mut quiet, Some(caller_posts.take().unwrap_or(&mut shared))),
            };
            // The values of a custom tabular field list are each format's (`reported_batch`
            // read the first format's).
            if let (Some(run), Some(reported), Some(spec), true) =
                (database, reported.as_mut(), options.tabular, index > 0)
            {
                reported.read_tabular(run.database, spec, results, options.gapped)?;
            }
            // The BLAST archive (outfmt 11): one document per query batch, written from the
            // data of outfmt 8's Seq-aligns.
            if let (Some(handle), 11) = (archive, options.outfmt) {
                let (subject_records, names, call_subjects): (_, _, &[FastaRecord]) =
                    match (database, reported.as_ref()) {
                        (Some(run), Some(reported)) => (
                            None,
                            super::seqalign::SeqalignSubjects::database(
                                reported,
                                &run.pairwise.definition,
                            ),
                            reported.records(),
                        ),
                        _ => (
                            Some(subjects),
                            super::seqalign::SeqalignSubjects::Records,
                            subjects,
                        ),
                    };
                // The `-subject` records that the scope finds as the call's first batch's queries
                // hold those queries' Bioseqs (`SubjectRecords::archived_queries`, line RG-XT
                // item X7-6c).
                let found = subject_finds
                    .map_or_else(Default::default, |(_, records)| records.archived_queries());
                let archived = archive::write_blastx_archive(
                    &archive::ArchiveCall {
                        handle,
                        batch: archive::CallBatch {
                            options,
                            queries,
                            requests: &found.requests(
                                archive::requests(subject_records)
                                    .with_listing(shown.archive_listing()),
                            ),
                            batches: results,
                        },
                        subjects: call_subjects,
                        names,
                    },
                    writer,
                    warnings,
                )
                .map_err(archive_error)
                .and_then(|()| writer.flush().map_err(Into::into));
                // An error of the format's report of the batch fails the call, or this format
                // alone (`FormatRefusal`), which writes nothing in the later batches. The
                // archive, as the first format, takes the place of the warnings' writer.
                let written = refusal.check(archived)?;
                warned |= warns && (written || shared.wrote);
                continue;
            }
            let mut probe = observer
                .as_deref_mut()
                .map(|observer| FormatProbe::new(observer, index));
            let rendered = report::render_queries_with(
                writer,
                warnings,
                options,
                queries,
                reported
                    .as_ref()
                    .map_or(subjects, ReportedSubjects::records),
                &batch_shown(database.as_ref(), reported.as_ref(), shown),
                results,
                queries_before,
                xml_scan.stops_after == Some(queries_before + queries.len()),
                documents[index].as_mut(),
                xml_matrix,
                query_scopes
                    .borrow()
                    .as_ref()
                    .map(|scopes| scopes.numbered_from(queries_before)),
                pool,
                Some(LocalReport {
                    probe: probe.as_mut(),
                    first_hsp,
                    hits: hits.as_deref(),
                    refusal,
                    report: index,
                    html_posts: report_posts,
                }),
            )
            .map_err(report_error)
            .and_then(|()| writer.flush().map_err(Into::into));
            // An error of the format's report of the batch fails the call, or this format alone
            // (`FormatRefusal`), which writes nothing in the later batches.
            let written = refusal.check(rendered)?;
            // A format refused by its checks wrote no warning (they come before its warnings and
            // rows, `report::render_queries_with`); one whose report stopped after a warning
            // wrote it.
            warned |= warns && (written || shared.wrote);
        }
        if let Some(formats) = search_formats {
            formats.end();
        }
        // Formats that have all failed alone, in this batch or before, end the call here: the
        // reader reads, and the run searches and prefetches, no later batch, as each one's run
        // alone ended with its refusal (`FormatRefusal::end_if_all_failed`; line RG item X7-2h,
        // review RV2H-1 A3).
        crate::api::local_blast::FormatRefusal::end_if_all_failed(
            refusals.iter().map(|refusal| &**refusal),
        )?;
        first_hsp += match &hits {
            Some(hits) => hits.len(),
            None => report::reported_hsps(results, search_options),
        };
        // The run's hit list numbers the queries of the run, and a database's sequences in the
        // order that it first names them. A pair whose sequence the scope finds as a query of the
        // batch has that query's id and length in the tables (`ReportedSubjects::seen_of`), and
        // so in the caller's records (`FormatObserver::found_subjects`).
        if wants_hits {
            let finds = reported
                .as_ref()
                .is_some_and(ReportedSubjects::finds_queries);
            // The values of the batch's subjects, by the batch's queries and ranks; numbered as
            // the run's hit list below.
            let scores = run_scores.is_some().then(|| {
                SubjectScores::of_hits(
                    hits.as_deref().unwrap_or_default(),
                    &TableReport {
                        sort: search_options.report_sort(),
                        tblastx: false,
                        reads: RowReads::StdSegs {
                            remaps: database.is_none(),
                        },
                        parsed: batch_shown(database.as_ref(), reported.as_ref(), shown)
                            .parsed_subjects(),
                    },
                    |q_idx| queries[q_idx].bioseq_length(),
                )
            });
            let signal = crate::utils::stop::current();
            let stop = crate::utils::stop::Stop::of(&signal);
            for mut hit in hits.into_iter().flatten() {
                let q_idx = hit.hit.q_idx as usize;
                hit.hit.q_idx = u32::try_from(queries_before + q_idx)?;
                if let (Some(run), Some(reported)) = (database, reported.as_ref()) {
                    let rank = hit.hit.s_idx as usize;
                    let ordinal = reported.ordinal(rank);
                    let place = match subject_places.entry(ordinal) {
                        std::collections::hash_map::Entry::Occupied(place) => *place.get(),
                        std::collections::hash_map::Entry::Vacant(place) => {
                            stop.check()?;
                            #[cfg(test)]
                            stop.note("library subjects");
                            run_subjects.push(library_subject(
                                run.database.x_seqdb(),
                                reported.stored_titles()[rank].as_ref(),
                                crate::report::pairwise::stored_source(
                                    reported.sources(),
                                    rank as u32,
                                ),
                                ordinal,
                                reported.parsed_subject(rank),
                                true,
                                program.refusal,
                            )?);
                            *place.insert(run_subjects.len() - 1)
                        }
                    };
                    hit.hit.s_idx = u32::try_from(place)?;
                    if let Some(bioseq) = finds.then(|| reported.seen_of(q_idx, rank)).flatten() {
                        let pair = (hit.hit.q_idx, hit.hit.s_idx);
                        if run_found
                            .last()
                            .is_none_or(|last: &FoundSubject| last.pair != pair)
                        {
                            run_found.push(FoundSubject::of_bioseq(pair, bioseq));
                        }
                    }
                }
                run_hits.push(hit);
            }
            for mut scores in scores.into_iter().flatten() {
                scores.q_idx = u32::try_from(queries_before + scores.q_idx as usize)?;
                if let Some(reported) = reported.as_ref() {
                    let place = subject_places[&reported.ordinal(scores.s_idx as usize)];
                    scores.s_idx = u32::try_from(place)?;
                }
                run_scores.get_or_insert_default().push(scores);
            }
        }
        Ok(())
    };
    let mut take = |diagnostics: &mut dyn Write,
                    queries: &[FastaRecord],
                    queries_before: usize|
     -> Result<()> { batch_take.take(diagnostics, queries, queries_before) };
    // RPSTBLASTN's search of the query batches takes the place of BLASTX's (`native::run_inner`).
    let processed = match &search_options.rpstblastn {
        Some(search) => search.run_query_batches(
            search_options,
            database.as_ref().map(|run| run.database),
            &mut read,
            (&mut **diagnostics, archive),
            search_error,
            &mut render,
            &mut take,
        ),
        None => run_query_batches(
            search_options,
            search_subjects,
            serial_batches,
            &mut read,
            &mut **diagnostics,
            search_error,
            &mut render,
            &mut take,
            &|diagnostics: &mut dyn Write, results: &Result<Vec<BatchResults>>| {
                batch_take.search_started(diagnostics, results)
            },
            archive,
        ),
    }?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:297-297
    // Each format's epilog writes its warnings where its prolog does (`run_part_stderr`; the first
    // format is the first one that is still written). They are not the archive's messages where
    // that format is another: a run of the archive alone writes no epilog warning (outfmt 7's
    // formatter's `x_CheckTaxDB`), so the epilogs mute the archive's handle in turn as the
    // batches' formats do (`SearchFormats`; the other programs write their epilogs within those
    // formats).
    let epilog_formats = archive.map(crate::report::archive::ArchiveHandle::formats);
    let mut held = refusals.borrow_mut();
    let refusals = &mut **held;
    // The first format that the search still writes, as in the batches.
    let first = crate::api::local_blast::FormatRefusal::first_written(
        refusals.iter().map(|refusal| &**refusal),
    );
    for (index, ((writer, options), refusal)) in writers
        .iter_mut()
        .zip(resolved)
        .zip(refusals.iter_mut())
        .enumerate()
    {
        if refusal.refused() {
            continue;
        }
        if let Some(handle) = archive {
            handle.set_muted(options.outfmt != 11);
        }
        let place = (&mut *later, index, later_search);
        let mut warnings = run_part_stderr(place, Some(index) == first, &mut **diagnostics);
        let ended = report::write_epilog(
            writer,
            &mut warnings,
            options,
            subjects,
            &shown,
            processed,
            documents[index].as_mut(),
            xml_matrix,
        )
        .map_err(report_error)
        .and_then(|()| writer.flush().map_err(Into::into));
        // An error of the format's epilog fails the call, or this format alone (`FormatRefusal`).
        refusal.check(ended)?;
    }
    if let Some(formats) = epilog_formats {
        formats.end();
    }
    run_found.sort_by_key(|subject| subject.pair);
    run_found.dedup_by_key(|subject| subject.pair);
    Ok(RunHits {
        hits: run_hits,
        subjects: run_subjects,
        found: run_found,
        scores: run_scores,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The formats of the call that a batch still writes (not `refused`), each by its index with its
/// throw answer where its batches prefetch by the other answer of NCBI's `s_PreFetchSeqs` than the
/// call's first format's (`FormatBatches::answers_by_other`: the BLAST archive after outfmt 6).
fn written_formats(
    resolved: &[super::args::ResolvedOptions],
    refused: impl Iterator<Item = bool>,
) -> Vec<(usize, Option<usize>)> {
    let by_other = crate::algorithm::common::database::FormatBatches::answers_by_other(
        resolved.iter().map(|options| options.prefetch_format()),
    );
    let formats = by_other.into_iter().enumerate().zip(refused);
    formats
        .filter_map(|(format, refused)| (!refused).then_some(format))
        .collect()
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
/// Writes `post`, NCBI's warning of the call's first read of a UTF8String header
/// (`native::batch_titles`), of a batch that writes `formats` ([`written_formats`]). Where a load
/// of the first format's posted it before (`Posts::archive_alone`), it is a line of the formats of
/// the other answer, whose runs alone make this read and not that load (`Posts::write_own`): of the
/// first written format's standard error, of a later one's receiver. The archive's handle saves it
/// once, whichever format comes first: from the first write below, and it is muted while the
/// formats write theirs, since the diagnostics, where the first written format's go, feed it too
/// (`report::archive::DiagTee`).
fn write_read_post(
    post: &crate::report::diag_log::Posts,
    formats: &[(usize, Option<usize>)],
    (later, later_search): (
        &mut Option<&mut [crate::api::local_blast::LaterPosts]>,
        bool,
    ),
    (diagnostics, archive): (
        &mut dyn Write,
        Option<&crate::report::archive::ArchiveHandle>,
    ),
) -> io::Result<()> {
    if post.has_text() {
        return post.write(diagnostics, archive);
    }
    post.write(&mut io::sink(), archive)?;
    if let Some(handle) = archive {
        handle.set_muted(true);
    }
    let mut written = Ok(());
    for (place, &(index, by_other)) in formats.iter().enumerate() {
        if by_other.is_some() && written.is_ok() {
            let of = (&mut *later, index, later_search);
            let mut stderr = run_part_stderr(of, place == 0, &mut *diagnostics);
            written = post.write_own(None, false, by_other, &mut stderr);
        }
    }
    if let Some(handle) = archive {
        handle.set_muted(false);
    }
    written
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// rpstblastn: the lines of the run's database where the scope's first read of a subject builds
/// its OID list (`common::database::RpsBatchPosts::scope`), which `SeqDb` gives once, and the
/// formats that have written them: the run alone of each format writes them at the first batch
/// whose subjects it reads (`native::rps_posts`).
#[derive(Default)]
struct RpsScopePosts {
    lines: crate::report::diag_log::Posts,
    written: Vec<usize>,
}

impl RpsScopePosts {
    /// Writes the lines, `taken` of the database for this batch or kept from a batch before, to
    /// the standard error (`run_part_stderr`) of each of the formats that the batch still writes,
    /// `formats` ([`written_formats`]), whose run alone reads a subject first in this batch
    /// (`reads`, by format). No message of the BLAST archive (`Posts::cerr`).
    fn write(
        &mut self,
        taken: &crate::report::diag_log::Posts,
        reads: &[bool],
        formats: &[(usize, Option<usize>)],
        (later, later_search): (
            &mut Option<&mut [crate::api::local_blast::LaterPosts]>,
            bool,
        ),
        (diagnostics, archive): (
            &mut dyn Write,
            Option<&crate::report::archive::ArchiveHandle>,
        ),
    ) -> io::Result<()> {
        self.lines.append(taken);
        if self.lines.is_empty() {
            return Ok(());
        }
        for (place, &(index, _)) in formats.iter().enumerate() {
            if reads[index] && !self.written.contains(&index) {
                self.written.push(index);
                let of = (&mut *later, index, later_search);
                let mut stderr = run_part_stderr(of, place == 0, &mut *diagnostics);
                self.lines.write(&mut stderr, archive)?;
            }
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// Writes `posts`, the texts of a batch's prefetch (`native::reported_batch`, which prefetches for
/// the call's first format), to the standard error of each of the formats that the batch still
/// writes, `formats` ([`written_formats`]), whose run alone makes that prefetch
/// (`run_part_stderr`): none whose batches prefetch by the other answer, also where that is the
/// first written one. The rule of the other programs' posts (`diag_log::Posts::write_own`,
/// `led_by`), whose reports write them; BLASTX's prefetch comes before its batch's reports, and
/// the read that those formats make instead before it ([`write_read_post`]).
fn write_prefetch_posts(
    posts: &[u8],
    formats: &[(usize, Option<usize>)],
    (later, later_search): (
        &mut Option<&mut [crate::api::local_blast::LaterPosts]>,
        bool,
    ),
    diagnostics: &mut dyn Write,
) -> io::Result<()> {
    for (place, &(index, by_other)) in formats.iter().enumerate() {
        if by_other.is_none() {
            let of = (&mut *later, index, later_search);
            run_part_stderr(of, place == 0, &mut *diagnostics).write_all(posts)?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-200
/// Runs one BLASTX search of the records `query_records` against the database of `args` and
/// writes every requested output format from the same result (the library API's entry; the
/// command line's is `native::run`). `settings` are the NCBI application settings, which find the
/// database. The steps are `native::run_inner`'s, in its order; what differs is what they read:
/// the records are read already, and the outputs are the caller's: where the command line holds
/// its output for a refusal that a later batch can still make, every format of the call is held
/// in order (`report_batches`). An archive (outfmt 11) ends as the command line's does
/// (`ReportOutputs::finish_archive`).
/// Outfmt 5 and the formats whose scope holds one query batch are searched apart where a later
/// batch reads a record that meets an earlier batch's (`ReportOutputs::search_spans_apart`).
/// The searches of one run (a library call or a run of LOSAT Web) share their
/// database (`held`, `api::held`): every search of the run reads the database that its first
/// opened.
pub(crate) fn run_local_database(
    args: BlastxArgs,
    query_records: &[fasta_reader::FastaRecord],
    query_end: &QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastx,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // Outfmt 5 and the formats of one batch's scope read the queries apart where a later batch
    // meets an earlier batch's query (line RG-XT item X7-2h V1).
    outputs.search_spans_apart(
        (args, settings),
        |(args, _)| {
            crate::blastinput::query_batch::BatchCount::later_batch_meets_earlier(
                args.program().upper,
                args.parse_deflines,
                query_records,
                crate::report::archive::read::import::ImportRun::query_range_of(
                    args.import.as_ref(),
                    args.query_loc.as_deref(),
                ),
                || {
                    args.query_batch_size()
                        .map(crate::blastinput::query_batch::LoopBatchSizes::Fixed)
                },
            )
        },
        |(args, _)| {
            crate::report::archive::strategy::StrategyExport::later_search(&mut args.strategy)
        },
        |(args, settings), outputs| {
            search_formats_database(args, query_records, query_end, settings, held, outputs)
        },
    )
}

/// `run_local_database` of the formats of one search, which reads the call's database (`held`,
/// `open_search_database`).
fn search_formats_database(
    mut args: BlastxArgs,
    query_records: &[fasta_reader::FastaRecord],
    query_end: &QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastx,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    super::args::BLASTX_TASK.check(&mut args.task)?;
    args.matrix_search = Some(settings.matrix_search.clone());
    let requested = requested_formats(outputs);
    let (choices, resolutions) = read_format_options(&args, &requested)?;
    let archive_requested = choices.iter().any(|choice| choice.number() == Some(11));
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line
    // (`native::RunSetup::open`).
    let archive = archive::handle_for(
        &args,
        archive_requested,
        &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
    )
    .map(|handle| outputs.with_archive_outfmt(handle));
    crate::utils::threading::validate_threads(args.num_threads as usize)?;
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input();
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| {
            search_database(
                &args,
                (query_records, query_end),
                &settings,
                held,
                (choices, resolutions),
                archive.as_ref(),
                outputs,
            )
        },
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-200
/// What `native::run_inner` and `run_local_database` do with the database `name` of `-db` after
/// the options are processed and before the query is read (NCBI's `InitializeSubject`): the
/// database of the run (`held`: the one that an earlier search of the call opened, else this
/// opening, `BlastxDatabase::open_held`), restricted to the taxid or seqid list `list`, its posts
/// written to `stderr` (and the message log of the BLAST archive `archive`), with what this search
/// sets for itself: the scope's flags of its formats `outfmts` and the scan of `num_threads`
/// threads (the resolved options'); and its list and statistics noted in the requests of the
/// archive and of the search strategy `strategy`.
pub(super) fn open_search_database<'o>(
    held: &mut HeldBlastx,
    (args, name): (&BlastxArgs, &[u8]),
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    list: Option<&crate::seqdb::DbList>,
    (stderr, archive, strategy): (
        &mut dyn Write,
        Option<&crate::report::archive::ArchiveHandle>,
        Option<&crate::report::archive::strategy::StrategyExport>,
    ),
    num_threads: i32,
    outfmts: impl Iterator<Item = &'o [u8]> + Clone,
) -> Result<BlastxDatabase> {
    let program = args.program();
    let keeps_scope =
        crate::report::db_subject::FormatThrow::first_keeps_scope(outfmts.clone().next());
    let database = BlastxDatabase::open_held(
        held,
        name,
        args.first_query_ordinal,
        settings,
        list,
        args.db_mask.option().as_ref(),
        (stderr, archive),
        program,
    )?
    .reading_tax_names(
        crate::algorithm::common::database::TaxNameReads::NONE.of_formats(outfmts.clone()),
    )
    .showing_gis(args.show_gis)
    .keeping_scope(
        keeps_scope,
        crate::report::db_subject::FormatThrow::record_keeps_scope(outfmts),
    );
    // RPSTBLASTN: each batch's `EffectiveSearchSpace` option is its last search unit's own
    // (`BatchResults::request_space`), and its units read `-dbsize` themselves
    // (`rps_search::volumes::RpsUnits`): no program of RPS-BLAST takes a list.
    let rps = args.rpstblastn.is_some();
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:99-174
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // The resolved thread count, not `-num_threads`: a negative window (a search strategy's)
    // searches as NCBI's `-num_threads 1` (`BlastxArgs::resolve`), whose scan does not stop.
    let mt_stop = !rps
        && crate::algorithm::common::database::ncbi_mt_splits_db(
            num_threads.max(1) as usize,
            args.mt_mode,
            database.x_seqdb().total_length(),
            Some(args.query.as_path()),
            900_000_000,
            1_250_000,
        );
    let database = database.with_mt_stop_at_negative(mt_stop);
    crate::algorithm::common::database::note_archive_database_filter(
        archive,
        strategy,
        &args.db_filter,
        database.list_gis(),
        database.list_taxids(),
        database.db.request_numbers(),
        false,
        rps || args.searchsp.is_some_and(|space| space != 0),
        !rps && args.dbsize.is_some_and(|size| size > 0),
        program.refusal,
    )?;
    Ok(database)
}

/// `run_local_database` from the taxid or seqid list on, reading the database of the call `held`
/// (`open_search_database`), to which it gives the database back after the search, after an error
/// too: what the search changed in it is given back before the next, but for a later query batch
/// (`HeldDatabase::open`).
fn search_database(
    args: &BlastxArgs,
    queries: (&[fasta_reader::FastaRecord], &QueryEnd),
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastx,
    (choices, resolutions): ReadOptions,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let name = args
        .database_name()
        .ok_or_else(app::missing_subject_error)?;
    // The handler of the database arguments reads the list before the other handlers
    // (`native::run_inner`).
    let list = held.list(Some(&name), &mut *outputs.diagnostics, archive, |writes| {
        args.db_filter.resolve(settings, args.app_name(), writes)
    })?;
    // `-out` (`run_to_file`) is made where the command line opens it (`native::run`).
    outputs.open_out()?;
    check_filtering(args)?;
    let query_range = parse_query_range(args)?;
    let (choices, resolved) = check_resolutions(
        args,
        &choices,
        resolutions,
        &mut *outputs.diagnostics,
        archive,
    )?;
    // The database opens after the options are processed and before the query is read, as NCBI's
    // `InitializeSubject`.
    let database = open_search_database(
        held,
        (args, &name),
        settings,
        list.as_ref(),
        (&mut *outputs.diagnostics, archive, args.strategy.as_ref()),
        // The formats' options are the same search's.
        resolved
            .first()
            .map_or(args.num_threads, |options| options.num_threads),
        outputs.formats.iter().map(|format| format.outfmt),
    )?;
    held.search_opened(database, |database| {
        search_opened_database(
            args,
            queries,
            database,
            (&choices, resolved),
            query_range,
            archive,
            outputs,
        )
    })
}

/// `search_database` from the opened database `database` on.
fn search_opened_database(
    args: &BlastxArgs,
    (query_records, query_end): (&[fasta_reader::FastaRecord], &QueryEnd),
    database: &BlastxDatabase,
    (choices, mut resolved): (&[app::FormatChoice], Vec<ResolvedOptions>),
    query_range: Option<SequenceRange>,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let runs = outputs.xinclude_choice(args.out.as_deref())?.is_none();
    let default_search = Default::default();
    let matrix_search = args.matrix_search.as_ref().unwrap_or(&default_search);
    for options in &mut resolved {
        options.query_range = query_range;
        options.take_database(Some(database), runs, matrix_search);
        if options
            .tabular
            .is_some_and(|spec| spec.looks_up_every_taxid())
        {
            options.taxdb_found = database.taxdb_found();
        }
    }
    // LOSAT's refusals of a database for the Seq-annot formats and of a name that BLAST XML cannot
    // write, before the search.
    for choice in choices {
        if let Some(serial) = app::ReportFormat::from_number(choice.number)
            .and_then(crate::report::serial::SerialFormat::of)
        {
            crate::report::serial::seqalign::check_database(
                serial,
                database.name(),
                Program::Blastx,
            )?;
        }
    }
    if query_records.is_empty() && query_end.is_input() {
        outputs
            .diagnostics
            .write_all(format!("Warning: [{}] Query is Empty!\n", args.app_name()).as_bytes())?;
        return Ok(());
    }
    // The letters of a reader batch (`native::run_inner`).
    let batch_size = args.query_batch_size()? as usize;
    // The formatter resolves the database masking and opens each name of the database again
    // before its other work (`native::run_inner`; line D35-E1 step 3b).
    let option = args.db_mask.option();
    let mask = database.open_at_formatter(
        option.as_ref(),
        args.app_name(),
        archive,
        args.strategy.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // LOSAT's refusal of the `-db` list's sums that the report formats 0 to 4 print, right after
    // the formatter's opening of each name, where NCBI computes them (`native::run_inner`).
    // Formats that have all failed alone at it end the call here, before the search, as each
    // one's run alone ended with its refusal (`ReportOutputs::end_if_all_failed`; line RG item
    // X7-2h PR 1, docs check FC2H-7 3).
    crate::algorithm::common::database::check_formats_report_sums(
        || database.pairwise_database(),
        outputs
            .formats
            .iter_mut()
            .map(|format| (format.outfmt, &mut format.refusal)),
        args.program().refusal,
    )?;
    outputs.end_if_all_failed()?;
    if option.is_some() {
        if let Some(mask) = &mask {
            // Once per word and window of the formats' options (they are the same search's).
            let mut checked: Vec<(i32, i32)> = Vec::new();
            for options in &resolved {
                let scan = (options.word_size, options.window_size);
                if !checked.contains(&scan) {
                    database.check_mask_limits(mask, options)?;
                    checked.push(scan);
                }
            }
        }
        for options in &mut resolved {
            options.db_mask = mask.clone();
        }
    }
    // NCBI's error of an XInclude format without a file name, where the command line gives it
    // (`native::run_inner`, blastx_app.cpp:251).
    outputs.xinclude_check(args.out.as_deref())?;
    // Where NCBI makes the formatter, LOSAT reads the first headers of the database
    // (`BlastxDatabase::read_at_formatter`): a search that ended before reads none (line D35-E1).
    database.read_at_formatter()?;
    app::check_search_environment(args.program().refusal, false)?;
    // RPSTBLASTN's search for the database, before the first byte of the reports.
    super::native::set_up_rps(
        &mut resolved,
        Some(database),
        archive,
        args.strategy.as_ref(),
    )?;
    let pairwise = database.pairwise_database_masked(
        resolved
            .first()
            .and_then(|options| options.db_mask.as_ref()),
    );
    let no_reported = ReportedSubjects::default();
    let shown = ShownSubjects::Database {
        name: database.name(),
        pairwise: &pairwise,
        reported: &no_reported,
    };
    // The database's sequences, read in blocks where they are searched; the empty database's error
    // belongs to the first batch with a valid context (`native::run_inner`).
    let allow_long = resolved
        .first()
        .and_then(|options| options.db_mask.as_ref())
        .is_some_and(|mask| mask.is_hard());
    let (opened, unreadable) = match database.x_open_stream_with_long(allow_long) {
        Ok(opened) => (Some(opened), None),
        Err(error) => (None, Some(error)),
    };
    let stream = opened.map(|(longest, scan_count)| {
        super::x_db_stream::XStreamDb::with_scan_count_long(
            database.x_seqdb(),
            database.statistics(),
            longest,
            scan_count,
            allow_long,
            database.program,
        )
    });
    let unreadable = std::cell::RefCell::new(unreadable);
    let search_subjects = match &stream {
        Some(stream) => Subjects::Stream(super::x_db_stream::XStream {
            db: stream,
            block: None,
        }),
        None => Subjects::Unreadable,
    };
    let search_error = |error: anyhow::Error| -> anyhow::Error {
        database_search_error(error, stream.as_ref(), &unreadable)
    };
    let xml_matrix = super::blast_xml::xml_matrix_failure(&resolved, false);
    // Beside outfmt 5, the other formats of a database search keep one batch's scope.
    let batch_starts = crate::blastinput::query_batch::outfmts_have_both_spans(
        outputs.formats.iter().map(|format| format.outfmt),
    );
    // And the description lines look a display id up in their batch's scope alone.
    let batch_keys = crate::blastinput::query_batch::outfmts_describe_beside_xml(
        outputs.formats.iter().map(|format| format.outfmt),
    );
    let xml_scan = scan_xml_titles(
        &resolved,
        query_records,
        query_end,
        args.lcase_masking,
        query_range,
        batch_size,
        archive.is_some() || args.strategy.is_some(),
        false,
        (batch_starts, batch_keys),
        xml_matrix,
        args.parse_deflines,
        args.batch_scope.as_ref(),
        args.first_query_ordinal > 0,
        None,
    )?;
    report_batches(
        RunReports {
            lowercase: args.lcase_masking,
            query_records,
            query_end,
            query_range,
            batch_size,
            choices,
            resolved: &resolved,
            subjects: &[],
            shown,
            search_subjects,
            serial_batches: args.parse_deflines,
            parse_deflines: args.parse_deflines,
            batch_scope: args.batch_scope.as_ref(),
            after_calls: args.first_query_ordinal > 0,
            batch_starts,
            batch_keys,
            database: Some(DatabaseReports {
                database,
                pairwise: &pairwise,
            }),
            archive,
            // The search strategy file of LOSAT Web's run (`web_adapter::give_strategy`); the
            // library writes none (`api::search::file_options`).
            strategy: args.strategy.as_ref(),
            out: args.out.as_deref(),
            search_error: &search_error,
            xml_scan,
            xml_matrix,
            subject_finds: None,
        },
        outputs,
    )
}

/// The checks of the options alone, without the records (the `validate` of web ABI v2), for the
/// output formats `outfmts` of one `run_local` call: `run_local`'s refusals and LOSAT's, the
/// thread count, the syntax of `-subject_loc` and `-query_loc`, then NCBI's errors of the
/// options, with the messages of a run. A run reports NCBI's errors after the subjects are read,
/// so for an argv and records that both fail the run reports the records' error.
///
/// Outfmt 13 and 14 are read as in a run that gives them the caller's receiver of their side files
/// (`OutputSink::Files`, which LOSAT Web gives them): a run without one gives NCBI's error after the
/// records are read (`ReportOutputs::xinclude_check`).
pub fn check_options(args: &BlastxArgs, outfmts: &[&str]) -> Result<()> {
    let outfmt_bytes: Vec<&[u8]> = outfmts.iter().map(|s| s.as_bytes()).collect();
    let (choices, resolutions) = read_options(args, &outfmt_bytes)?;
    crate::utils::threading::validate_threads(args.num_threads as usize)?;
    parse_subject_range(args)?;
    check_filtering(args)?;
    parse_query_range(args)?;
    check_resolutions(args, &choices, resolutions, &mut io::sink(), None).map(|_| ())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2540-2545
/// `-subject_loc`, which the command line reads after it opened the subject file and before it
/// reads the subjects (`native::run_inner`).
fn parse_subject_range(args: &BlastxArgs) -> Result<Option<SequenceRange>> {
    parse_optional_range(args.subject_loc.as_deref(), RangeRole::Subject)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1995-1999
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:87-88,106-107
/// The filtering handler (`CFilteringArgs`), which comes after the subjects are read and before
/// the query options and formatting handlers: NCBI's error of `-seg` (`BlastxArgs::seg_spec`;
/// `resolve_with_format` keeps it with the other deferred errors).
pub(super) fn check_filtering(args: &BlastxArgs) -> Result<()> {
    match args.seg_spec() {
        Err(message) => Err(options_error(SemanticOptionsError::from(message).into())),
        Ok(_) => Ok(()),
    }
}

/// `-query_loc`, which the command line reads after the subjects, with the query options and
/// before the formatting handler (`native::run_inner`).
fn parse_query_range(args: &BlastxArgs) -> Result<Option<SequenceRange>> {
    // An imported strategy's query range stands for `-query_loc`'s (`import::apply`).
    match args.import.as_ref().and_then(|import| import.query_range) {
        Some(range) => Ok(Some(range)),
        None => parse_optional_range(args.query_loc.as_deref(), RangeRole::Query),
    }
}

/// The output formats `outfmts` as `run_local` reads them and the options of each, before the
/// records are read: LOSAT Web's refusals and LOSAT's fail here; NCBI's errors of the options
/// (`SemanticOptionsError`) stay in the resolutions, which the command line reports after the
/// subjects are read (`native::run_inner`).
fn read_options(args: &BlastxArgs, outfmts: &[&[u8]]) -> Result<ReadOptions> {
    // `-parse_deflines` is the records' (`run_local`): LOSAT Web reads them with the ids of their
    // deflines since line WQA's sweep, D7, 2026-11-19 (`register_inputs`), so its refusal of
    // records that kept none, which also refused two empty inputs that the command line ends with
    // NCBI's `Empty CBlastQueryVector`, is gone.
    read_format_options(args, outfmts)
}

/// The `-outfmt` value of each output of `outputs`.
fn requested_formats<'o>(outputs: &'o ReportOutputs<'_>) -> Vec<&'o [u8]> {
    outputs.formats.iter().map(|format| format.outfmt).collect()
}

/// The output formats of a search of records as the command line's early reading reads them
/// (`app::EarlyFormat`) and the options of each (`read_format_options`), whose NCBI errors
/// `check_resolutions` reports where the command line does.
type ReadOptions = (Vec<app::EarlyFormat>, Vec<Result<ResolvedOptions>>);

/// `read_options` without its refusals of what a search of records in memory cannot do. Outfmt 13
/// and 14 whose side files have no file name to go by get NCBI's error later, where the command
/// line gives it (`ReportOutputs::xinclude_check`).
fn read_format_options(args: &BlastxArgs, outfmts: &[&[u8]]) -> Result<ReadOptions> {
    // NCBI parses -outfmt before its option handlers read the subjects (`native::run_inner`);
    // where the argv names a search strategy file a value that does not parse is left to the
    // formatting handler (`app::early_format_choice`, `check_resolutions`; an import's:
    // `import::handlers_before_database`).
    let mut choices = Vec::with_capacity(outfmts.len());
    for &outfmt in outfmts {
        let choice = app::early_format_choice(
            outfmt,
            args.export_search_strategy.is_some() || args.import.is_some(),
        )?;
        choice.report_format(Program::Blastx, args.out.as_deref())?;
        choices.push(choice);
    }
    ensure!(!choices.is_empty(), "no output format was requested");
    // The options of each format: LOSAT's refusals now, NCBI's errors of the options after the
    // subjects are read (`native::run_inner`). A value left to the formatting handler has none
    // (its error comes there first), as the command line's (`native::RunSetup::open`).
    let mut resolutions = Vec::with_capacity(choices.len());
    for choice in &choices {
        let Some(choice) = choice.parsed() else {
            resolutions.push(Err(SemanticOptionsError::from(String::new()).into()));
            continue;
        };
        match args.resolve_with_format(choice) {
            Err(error) if error.downcast_ref::<SemanticOptionsError>().is_none() => {
                return Err(error)
            }
            // The file of an unknown matrix, looked up where the command line looks it up
            // (`native::run`), with the settings of the library's start.
            Ok(mut options) => {
                if let Some(search) = &args.matrix_search {
                    options.find_matrix_file(search)?;
                }
                resolutions.push(Ok(options));
            }
            resolution => resolutions.push(resolution),
        }
    }
    Ok((choices, resolutions))
}

/// The checks of the options that the command line makes after the subjects are read, in its
/// order: the formatting handler's (a value that the early reading left to it, which LOSAT Web
/// gives as the run's one format and as the arguments' `-outfmt`, is read again and fails, as the
/// command line's `native::run_inner`), the hit list size (its warnings and those of an ignored
/// -num_descriptions, the first format's, to `diagnostics`; formats that need different hit lists
/// are refused, `run_report_counts_with`), then NCBI's errors of each format's options. The formats'
/// choices and their options. `archive`: the run's archive (outfmt 11), which saves the handler's
/// lines of the archive alone where another format comes first (`HandlerLines::write`).
fn check_resolutions(
    args: &BlastxArgs,
    early: &[app::EarlyFormat],
    resolutions: Vec<Result<ResolvedOptions>>,
    diagnostics: &mut dyn Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<(Vec<app::FormatChoice>, Vec<ResolvedOptions>)> {
    let mut choices = Vec::with_capacity(early.len());
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt);
    for choice in early {
        let choice = choice.at_formatting_handler(&outfmt_bytes)?;
        app::formatting_handler_check_of_run(&choice, args.app(), Program::Blastx)?;
        choices.push(choice);
    }
    let outfmts: Vec<i32> = choices.iter().map(|choice| choice.number).collect();
    let html = app::html_links(
        args.html,
        args.app_request_kind(),
        args.request_kind(),
        args.database_name().as_deref(),
        &outfmts,
    )?;
    let (_, lines) = crate::blastinput::report_counts::run_report_counts_with(
        args.app_name(),
        &outfmts,
        super::args::max_target_seqs_count(args.max_target_seqs),
        args.num_descriptions,
        args.num_alignments,
        &args.formatting,
    )?;
    crate::report::archive::read::import::ImportRun::write_handler_lines(
        args.import.as_ref(),
        &lines,
        &mut *diagnostics,
        archive,
    )?;
    // The index arguments' error and the warnings for the options that an imported strategy
    // replaces come after the formatting handler's (`ImportRun::after_database`).
    crate::report::archive::read::import::ImportRun::after_database(
        args.import.as_ref(),
        &mut *diagnostics,
    )?;
    let resolved = resolutions
        .into_iter()
        .map(|resolution| {
            let mut options = resolution.map_err(options_error)?;
            options.html = html.clone();
            Ok(options)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((choices, resolved))
}

#[cfg(test)]
#[path = "local_rps_tests.rs"]
mod rps_tests;
