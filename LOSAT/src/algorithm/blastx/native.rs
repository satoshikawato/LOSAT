//! Native serial caller, tested through the internal probe before public dispatch.
#[cfg(feature = "parallel")]
use super::reader_batch::{
    attach, prepare_lone_unit, prepare_reader_batch, prepare_unit, ReaderBatchShape, UnitPrep,
};
use super::{
    archive,
    args::BlastxArgs,
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
    input_source::QueryStreamSettings,
    query_setup::BATCH_SIZE,
    report,
    runtime::search_internal,
};
use super::{
    database::{BlastxDatabase, ReportedSubjects},
    input::FastaRecord,
    report::ShownSubjects,
    runtime::BatchResults,
    subjects::{Subjects, UnreadableSubjects},
};
use crate::algorithm::common::database::{batch_read_error, prefetches_subjects};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::blastinput::earlier_records::EarlierRecords;
use crate::report::blast_xml2::{FsSideFiles, NoSideFiles, RunSideFiles, Xml2Kind};
use crate::wording::{DATABASE_ERROR, ENGINE_ERROR};
use anyhow::{bail, Result};
use std::{
    fmt,
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
    io::{self, Write},
    path::Path,
};

// The NCBI-style exit error is shared with the other programs' command lines.
pub use crate::cli::{exit_on_native_error, NativeError};

// Parts of `run_inner` (the handlers of the query and formatting options, the set-up of the
// options, the read of the `-subject` file, the open of `-db`, the archive of a query batch): a
// child module, so that it calls the private functions of this file.
mod run_parts;
use run_parts::{
    open_database, read_subjects, ArchiveBatch, OptionHandlers, RunSetup, SubjectRead,
};
// The delivery of the reader batches to the loop (`BatchTake::deliver_views`): a child module, for
// the parts of `BatchTake` it shares with the loop's take.
mod batch_views;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
pub(crate) fn engine(message: impl fmt::Display) -> anyhow::Error {
    crate::blastinput::app::engine_error(message.to_string())
}

/// The error of writing one batch's archive: the encoder's refusal of a byte NCBI writes as `#`
/// (`SerialError`; a document with such a byte is written through `Traced`, `write_archive`, so
/// only a string that its check does not see reaches it) is LOSAT's refusal, not an error of
/// NCBI's engine, so it gets no `BLAST engine error:` and no error archive (`archive::error_lines`
/// takes `NativeError`s only), as `XmlRefusal` gets none from `report_error`.
pub(super) fn archive_error(error: anyhow::Error) -> anyhow::Error {
    if error.is::<crate::report::serial::encoder::SerialError>() {
        error
    } else {
        report_error(error)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:251-255
pub(super) fn report_error(error: anyhow::Error) -> anyhow::Error {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    if error.is::<super::blast_xml::XmlRefusal>()
        || error.is::<crate::algorithm::common::database::ReportSumRefusal>()
        || crate::report::pairwise::is_sort_column_refusal(&error)
        || error.is::<crate::report::tax_report::TaxReportRefusal>()
        || error.is::<crate::report::tabular::FailedLookupRefusal>()
        || error.is::<crate::algorithm::common::database::ParsedRefusal>()
        || error.is::<crate::report::pairwise::EmptyRowsRefusal>()
        || error.is::<crate::algorithm::common::database::FetchRefusal>()
    {
        // LOSAT's refusal of a title NCBI's XML crashes on, of the database counts a report
        // would print where NCBI's sums overflow (`ReportSumRefusal`), of a `-sorthits` table with
        // a value NCBI pads without end (`SortColumnRefusal`, an `io::Error` of the report's
        // writes), of an organism report (outfmt 18, made before its first byte), of a tabular
        // row at which NCBI stops (`report::tabular::row_stop_end`), of a database
        // sequence that a query-anchored report (outfmt 1 to 4) would show as a query
        // (`ParsedRefusal`, `report::write_pairwise`), or of a report of an ungapped HSP of
        // length 0 in a form LOSAT does not write (`report::pairwise::EmptyRowsRefusal`): not an error
        // of NCBI's engine or of its output stream.
        error
    } else if error.downcast_ref::<NativeError>().is_some_and(|e| {
        (e.exit == 1 && e.message.starts_with(b"Command line argument error"))
            || (e.exit == 6 && e.message.ends_with(b"BLAST failed to write output\n"))
            || (e.exit == 3 && e.message.starts_with(ENGINE_ERROR.as_bytes()))
            || (e.exit == 2 && e.message.starts_with(DATABASE_ERROR.as_bytes()))
            || e.exit == 255
            || e.exit == 0
    }) {
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-185
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:199-202
        // An outfmt 13 or 14 side file NCBI cannot open (`CArgException`, exit status 1), a
        // write to one that fails (`framing::side_file_write_error`; on the command line NCBI's
        // write fault, which NCBI's `CATCH_ALL` swallows with exit status 0, ends LOSAT's run as
        // a failed write after its post, `ostream::write_side_file`),
        // NCBI's engine error made
        // already (`blast_xml::matrix::unsupported_score_matrix`), or any exception of NCBI's
        // that a report raises and that ends the program through `CATCH_ALL`'s `CException`
        // branch (`NativeError::exception`, exit status 255, blast_app_util.hpp:247-250; such as
        // an exception of NCBI's XML stream, `blast_xml::writer::run_ending_exception`, or the
        // formatters' exceptions on an ungapped HSP of length 0, `empty_rows`) or through its
        // `CSeqDBException` branch, which comes first (exit status 2: the lookup of a reported
        // subject that throws in an outfmt 13 or 14 report, `Xml2Document::failed`), which is
        // not an engine error.
        error
    } else if error
        .downcast_ref::<io::Error>()
        .is_some_and(crate::report::ostream::is_report_write_failure)
    {
        // The report stream's failure: NCBI's end is the stream's (`ReportStream::finish`).
        error
    } else if let Some(native) = NativeError::of_writer_exception(&error) {
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:248-251
        // An exception of NCBI's that a report's writer raised (`NcbiException::into_io_error`:
        // the `-html` registries, `formatter_registry::FormatterNcbirc` in the prolog and
        // `InitConfig` at the first id link; a subject's load that ends the run) is `CATCH_ALL`'s
        // `CException` report, exit status 255 (as every program's `NativeError::of_writer`), not
        // a failed write.
        native.into()
    } else if error.downcast_ref::<io::Error>().is_some() {
        // Any other error carried as an `io::Error` is LOSAT's own error (an internal error of a
        // formatter, `report::query_anchored::internal`): only the report stream's failure (a
        // closed pipe's too) is NCBI's "BLAST failed to write output" (line RG T3c review 3 N4).
        error
    } else {
        engine(error)
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:62-70
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2537-2537
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2554-2557
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3468-3468
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3479-3479
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:198-200
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:717-735
// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
/// Opens `-subject` (or an imported strategy's subject Bioseqs) for `run_inner`, forwarding open
/// errors through `early_archive_error`.
fn open_subject_input(
    args: &BlastxArgs,
    program: super::args::ProgramName,
    early_archive_error: &impl Fn(anyhow::Error) -> anyhow::Error,
) -> Result<Option<crate::blastinput::input_files::InputFile>> {
    let imported = args.import.as_ref().and_then(|run| run.subjects.as_ref());
    match (&args.db, args.subject.as_deref()) {
        (Some(_), _) => Ok(None),
        (None, _) if imported.is_some() => Ok(Some(
            crate::report::archive::read::import::ImportRun::input_of(
                "subject",
                imported.expect("imported subjects"),
            )?,
        )),
        (None, Some(path)) => Ok(Some(
            crate::blastinput::input_files::open_input(path, "subject", program.refusal)
                .map_err(early_archive_error)?,
        )),
        (None, None) => Err(crate::blastinput::app::missing_subject_error()),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:213-217
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:254-254
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:260-297
fn run_inner(
    args: &BlastxArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    output: &mut Option<crate::cli::NcbiOstream<'static>>,
    archive_slot: &mut Option<crate::report::archive::ArchiveHandle>,
    strategy_slot: &mut Option<crate::report::archive::strategy::StrategyExport>,
    held_slot: &mut Option<super::blast_xml::HeldOutput>,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1031-1044
    // NCBI's application layer reads its environment and registry files before blastx's own
    // code runs; LOSAT rejects the settings that change the output first, before any option or
    // file of the run, in `main` as for its other programs: `settings` are those of the run's
    // application start. The registry's `BLASTDB` finds `-db`, and the data loaders decide
    // whether the reader tries the first line of the query or the `-subject` file as a Seq-id
    // (`ReaderConfig::data_loaders`).
    // An RPSTBLASTN run (`BlastxArgs::rpstblastn`) is the NCBI application rpstblastn: its
    // settings, messages and query batches are that program's (`args::ProgramName`).
    let program = args.program();
    // The ids of the `-subject` search's records (`BlastxArgs::run`).
    let id_scope = &args.id_scope;
    // Diagnostic (LOSAT_TIMING): the clock of the run (x_timing.rs). No NCBI counterpart.
    let x_t_run = super::x_timing::lap();
    use super::x_timing::Run as XRun;
    use crate::blastinput::app;
    let RunSetup {
        choice,
        archive,
        strategy,
        resolution,
    } = RunSetup::open(args, &settings, program, archive_slot, strategy_slot)?;
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:727-735
    // NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
    // `-db`: the database opens after the options are processed (below).
    let subject_path = args.subject.as_deref();
    // NCBI opens the `-subject` and `-query` files inside `Run`, after the diagnostics handler
    // that saves the messages is set: an error archive follows their errors.
    let early_archive_error = |error: anyhow::Error| -> anyhow::Error {
        write_run_error_archive(args, archive.as_ref(), &error);
        error
    };
    // With 2+ threads batches are searched on other threads while this function runs. A diagnostic
    // or a panic message written there must not wait for a lock this thread keeps for the whole
    // run, so the handle is used unlocked: the same bytes, the lock taken for each write.
    // No NCBI counterpart: only the stderr lock is taken per write instead of once for the run, so
    // that other threads can write diagnostics (the bytes and their order are unchanged); it does
    // not change any value NCBI computes.
    // With the BLAST archive the diagnostics also go to its message log (`DiagTee`): the
    // messages of each archive are the diagnostics posted since the previous one.
    let mut archive_stderr = crate::cli::CliStderr::process();
    let mut archive_tee;
    let mut stderr: Box<dyn Write + '_> = match &archive {
        Some(handle) => {
            archive_tee = crate::report::archive::DiagTee::new(&mut archive_stderr, handle.clone());
            Box::new(&mut archive_tee)
        }
        None => Box::new(crate::cli::CliStderr::process()),
    };
    // The run of an imported strategy takes `-query_loc`, `-query`, `-out` and the formatting
    // options here, before the database arguments (`import::before_database`).
    let (early_query, early_out) =
        crate::report::archive::read::import::before_database(args, &mut *stderr, archive.as_ref())
            .map_err(early_archive_error)?
            .map(|files| (files.query, files.out))
            .unzip();
    // `-subject -` is `cin` (ncbiargs.cpp:717-721, cited at `input_files::open_input`), the
    // stream that `-query -` names too: one owner opens both (`open_input`).
    let subject_file = open_subject_input(args, program, &early_archive_error)?;
    // The taxid or seqid list (line DI-8): NCBI's handler of the database arguments
    // (`s_GetTaxIDList`, `CSeqDBFileGiList`) comes before the formatting handler and before
    // `CStdCmdLineArgs`, which opens the query and the output: its warning before theirs (probe
    // F04 of line DI-8), and a list error leaves no `-out`, only the error archive that NCBI's
    // `PrintErrorArchive` writes for outfmt 11 (probe E of line DI-8). The registry's `BLASTDB`
    // finds `-db` (`settings`, read at the start of the run).
    let list = match args.database_name() {
        Some(_) => args
            .db_filter
            .resolve(
                &settings,
                args.app_name(),
                &mut crate::report::archive::RunDiagnostics::new(&mut *stderr, archive.as_ref()),
            )
            .map_err(early_archive_error)?,
        None => None,
    };
    // Diagnostic (LOSAT_TIMING): the subject FASTA for the common line (utils/xtiming.rs). No NCBI
    // counterpart.
    let x_t_read_fasta = crate::utils::xtiming::clock();
    let (subject_range, mut subjects) = read_subjects(SubjectRead {
        args,
        settings: &settings,
        id_scope,
        subject_file,
        archive: &archive,
        strategy: &strategy,
        stderr: &mut stderr,
        early_archive_error: &early_archive_error,
    })?;
    // The subjects as NCBI searches them: each cut to its interval (an interval without letters
    // leaves a record without letters, `write_empty_subject_warnings`). The Bioseqs of the archive
    // and of the search strategy and the lower case of outfmt 0's Sbjct rows (`x_soft_subject::x_set_subject_row_masks`, records
    // with lower case only) read the whole record.
    if let Some(range) = &subject_range {
        // Outfmt 0 to 4: the rows of outfmt 0 and the query-anchored sections (1 to 4).
        let shows_lower_case = args.lcase_masking
            && choice
                .number()
                .is_some_and(|number| (0..=4).contains(&number));
        for record in &mut subjects {
            let (from, to_exclusive) =
                crate::blastinput::seq_range::record_cut(range, record.sequence.len())?;
            let keep_whole = archive.is_some()
                || strategy.is_some()
                || (shows_lower_case && !record.lowercase_masks.is_empty());
            record.cut_in_place(from, to_exclusive, keep_whole);
        }
    }
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, x_t_read_fasta);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
    if args.db.is_none() && subjects.is_empty() {
        return Err(early_archive_error(engine("Empty CBlastQueryVector")));
    }
    let mut query_file = early_query
        .map_or_else(
            || crate::blastinput::input_files::open_input(&args.query, "query", program.refusal),
            Ok,
        )
        .map_err(early_archive_error)?;
    // BLAST XML (outfmt 5) and the XML2 and JSON documents (outfmt 13 to 16): the output can
    // hold the whole document in memory (`blast_xml::HeldOutput`), decided below before the
    // search.
    // Outfmt 13 and 14 write side files next to `-out` and the master file at `-out`: with no
    // file name they stop at NCBI's `xinclude_check` below (`Please provide a file name`).
    let out_file = args.out.as_deref().filter(|p| *p != Path::new("-"));
    let structured_xml = match choice.number() {
        Some(5 | 15 | 16) => true,
        Some(13 | 14) => out_file.is_some(),
        _ => false,
    };
    // The hold of the side files of outfmt 13 and 14 follows the master file's.
    let side_files = out_file.and_then(|out| {
        let kind = app::ReportFormat::from_number(choice.number()?).and_then(Xml2Kind::of)?;
        kind.is_files()
            .then(|| super::blast_xml::HeldSideFiles::new(Box::new(FsSideFiles::new(out, kind))))
    });
    // The `-out` file, where NCBI opens it (`cli::create_out_file`, one owner with the library).
    let create = |path: &Path| crate::cli::create_out_file(path);
    let mut held = None;
    // The report's stream (`cli::NcbiOstream`). The organism report's: NCBI's buffer of the file or
    // of standard output. Every other format's: LOSAT's buffer before the file or standard output,
    // behind the held document.
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt);
    // NCBI's posts of the stream carry the running application's prefix (`SetDiagPostPrefix`),
    // also where tblastx runs a BLASTX strategy.
    let device = crate::cli::ReportStream::of_cli(
        early_out.map_or_else(|| out_file.map(create).transpose(), Ok)?,
        program.app,
        &outfmt_bytes,
        strategy.as_ref(),
    );
    let stream = match structured_xml {
        true => {
            let report = device.handle();
            crate::cli::NcbiOstream::before_report(
                held.insert(
                    super::blast_xml::HeldOutput::new(Box::new(device), side_files.clone())
                        .with_report(report.clone()),
                )
                .clone(),
                report,
            )
        }
        false => crate::cli::NcbiOstream::report(device),
    };
    // The run's standard error goes through the held output (`HeldOutput::stderr`): a held
    // document gets the texts written in the meantime where NCBI writes them. The structured
    // formats write no BLAST archive, so the run's standard error is the process's, tied to the
    // report on standard output (`cli::CliStderr`).
    if let Some(held) = &held {
        debug_assert!(archive.is_none());
        stderr = Box::new(held.stderr(Box::new(crate::cli::CliStderr::process())));
    }
    // The caller writes it when the run ends with an error (`HeldOutput::end_with_error`).
    held_slot.clone_from(&held);
    // The run keeps its output in the caller's slot: an error of NCBI's own is followed by the
    // error archive in the same output (`run`).
    let writer = output.insert(stream);
    // The handlers of the query and formatting options, and what an imported strategy adds after
    // them. A value that the early reading left to the formatting handler (`EarlyFormat::Deferred`)
    // fails here.
    let OptionHandlers {
        choice,
        query_range,
        html,
    } = OptionHandlers::run(args, &choice, &outfmt_bytes, &mut *stderr, archive.as_ref())?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-175
    let mut options = resolution.map_err(options_error)?;
    options.html = html;
    options.query_range = query_range;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-200
    // The database of `-db` opens after the arguments (the query and output files) and the
    // options are processed and before the query is read, as NCBI's `InitializeSubject`.
    let database = open_database(
        args,
        &settings,
        list.as_ref(),
        (&mut *stderr, archive.as_ref(), strategy.as_ref()),
        options.num_threads,
        &outfmt_bytes,
    )?;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
    options.filtered_empty = database
        .as_ref()
        .is_some_and(|database| database.filtered_empty());
    // A custom tabular field list that looks every taxid up (the plural names of the taxonomy
    // database, the organism report) asks whether `taxdb.bti` is on the search path: the plural
    // names' formatters warn without it. A `-db` search asks its database; a `-subject` search
    // the search path of NCBI's databases (the environment and the registry), as BLASTP's and
    // BLASTN's (`local::subject_taxonomy`).
    match &database {
        Some(database) => {
            if options
                .tabular
                .is_some_and(|spec| spec.looks_up_every_taxid())
            {
                options.taxdb_found = database.taxdb_found();
            }
        }
        None => super::local::subject_taxonomy(
            std::slice::from_mut(&mut options),
            Some(&crate::algorithm::common::database::TaxdbSetting::of(
                &settings,
            )),
        ),
    }
    // LOSAT's refusal of a database name for the Seq-annot formats, before the search
    // (`report::serial::seqalign::check_database`).
    if let (Some(database), Some(serial)) = (
        database.as_ref(),
        app::ReportFormat::from_number(choice.number)
            .and_then(crate::report::serial::SerialFormat::of),
    ) {
        crate::report::serial::seqalign::check_database(serial, database.name(), args.app())?;
    }
    // How the search reads the query file (`-parse_deflines`, its ids, `-strand`), which the
    // reads of the file before the search share (`QueryStreamSettings`).
    let query_settings = QueryStreamSettings {
        program,
        parse_deflines: args.parse_deflines,
        id_scope: id_scope.clone(),
        strand: crate::report::archive::bioseq::SeqLocStrand::of_option(&args.strand),
        data_loaders: settings.data_loaders,
        batch_count: crate::blastinput::query_batch::BatchCount::of_search(
            args.parse_deflines,
            database.is_none(),
            choice.number == 5,
            program.upper,
        ),
    };
    // The letters of a reader batch (below, where NCBI reads `BATCH_SIZE`, after the check of
    // an empty query), which the reads before the search take too.
    let default_batch_size = match &args.rpstblastn {
        Some(_) => super::query_setup::RPSTBLASTN_BATCH_SIZE,
        None => BATCH_SIZE,
    };
    let batch_size = crate::blastinput::app::query_batch_size(default_batch_size as u32)
        .map(|size| size as usize);
    // LOSAT's other refusals of BLAST XML (a title NCBI crashes on, `names::Refusal`)
    // come before the first byte, though the query file is read batch by batch: the query
    // titles are checked by a read of the file before the search, and a run in which a
    // `-subject` title, the message of a query or a subject of a database with parsed Seq-ids
    // could still be refused later holds the document in memory until its epilog (`blast_xml::HeldOutput`; outfmt 13 and 14: the side files
    // too). Only with outfmt 5 and 13 to 16; the other formats read the file once.
    // The run stops at a batch after this many queries (`blast_xml::QueryScan::stops_after`).
    let mut stops_after = None;
    // The run's queries that the read before the search counts (`QueryScan::queries`).
    let mut scanned_queries = None;
    // Under `-parse_deflines`, the scopes of the batches' queries (`QueryScopes`): with outfmt 5
    // and 13 to 16 the read before the search makes them (`QueryScopes::read_ahead`), else the
    // batches add theirs where the loop takes them (`take`, `add_batch_scope`). Either way LOSAT's
    // refusal of two queries with one id comes where the loop takes the batch of the second, after the
    // reports of the batches before and before the batch's request and search (line WQA D10).
    let strand = super::local::query_strand(std::slice::from_ref(&options));
    let query_scopes_of = |met| {
        crate::blastinput::query_batch::QueryScopes::of_search(
            args.parse_deflines,
            database.is_none(),
            choice.number == 5,
            program.upper,
        )
        .map(|scopes| {
            scopes
                .named(program.refusal)
                .with_query_range(query_range)
                .with_subject_ids(id_scope.as_deref())
                .reads_twice(met)
                .with_strand(strand)
        })
    };
    let mut read_ahead_scopes = None;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218 (cited at
    // `blast_xml::write_blastx_xml`)
    // Where the run's XML format fails for a matrix name that NCBI's BLAST XML report data does not
    // know (`blast_xml::xml_matrix_failure`, decided once for the run): before any report is
    // written, so NCBI writes no title. Such a run reads the queries before the search only for
    // their scopes (`-parse_deflines`), checks no title and holds nothing.
    let xml_matrix =
        super::blast_xml::xml_matrix_failure(std::slice::from_ref(&options), database.is_none());
    let reads_ahead = held.is_some() && (xml_matrix.is_none() || args.parse_deflines);
    // Whether the query input had no stream position before it was copied (`reads_ahead`): NCBI's
    // `IsIStreamEmpty` never calls such an input empty, as the copy (which has a position) would be.
    let mut no_position = false;
    // `-subject` under `-parse_deflines`: the records that the scope finds as a query of a batch
    // (line RG-XT item X7-6), resolved where the read before the search and the loop read the
    // batch (`SubjectRecords::resolve`).
    let subject_formats = id_scope
        .as_ref()
        .map(|_| [super::report::FoundFormat::of(&options)]);
    let subject_records = subject_formats.as_ref().map(|formats| {
        SubjectRecords::new(&subjects, formats, options.program().refusal, args.show_gis)
    });
    if reads_ahead {
        // A query that cannot be read a second time (a pipe, `<(...)`, `/dev/stdin` from a pipe,
        // a FIFO, `-query -` from one) is read into an unnamed temporary file first and read from
        // there (twice), as NCBI reads it once: the read before the search would take every byte
        // (DECISIONS 22, superseded 2026-12-01). One rule, decided by whether the open input is
        // seekable: a regular file (a path, an imported strategy's queries, `-query -` from
        // `< file`) is read in place at no cost. The copy is read as the stream is read
        // (`InputFile::into_seekable_copy`, in the directory of `temporary_output`: the current
        // directory on WASI); where it cannot be made (the directory refuses it, no room) the run is
        // refused before the search.
        no_position = !crate::blastinput::input_files::has_stream_position(&query_file);
        if no_position || !query_file.metadata().is_ok_and(|m| m.is_file()) {
            query_file = match query_file.into_seekable_copy() {
                Some(copy) => copy,
                None => bail!(
                    "unsupported {} query input for -outfmt {}: use a regular file",
                    program.refusal,
                    choice.number
                ),
            };
        }
        // The read before the search reads the open file itself (a `.gz` query is an unnamed
        // inflated file, `input_files::open_file_input`, which no path reaches) and gives it back
        // at the position it had (`prescan_queries`): no second handle, which the WASI targets
        // cannot make.
        // A `BATCH_SIZE` that the run refuses (below, before any query is read) leaves no title
        // to check, as a batch size of 0 does.
        // A `-subject` XML2 or JSON document holds each report back until the next query's
        // arrives (`blast_xml2::reports_held`).
        let holds_back = super::blast_xml::xml2_kind(options.outfmt).is_some()
            && crate::report::blast_xml2::reports_held(database.is_none(), false);
        let (scan, file) = super::blast_xml::prescan_queries(
            query_file,
            &args.query,
            &query_settings,
            &options,
            args.lcase_masking,
            *batch_size.as_ref().unwrap_or(&0),
            query_range.as_ref(),
            holds_back,
            xml_matrix.is_none(),
            &|met| Some(query_scopes_of(met)?.with_xml_matrix_failure(xml_matrix)),
            subject_records.as_ref(),
        )?;
        query_file = file;
        stops_after = scan.stops_after;
        scanned_queries = Some(scan.queries);
        read_ahead_scopes = scan.query_scopes;
    }
    // A run whose XML format fails for its matrix name holds nothing (`xml_matrix`: no title is
    // checked, the failure comes before any report and any start); the others may hold their
    // document where the reads at the formatter tell (below).
    let document_hold = held.as_ref().filter(|_| xml_matrix.is_none());
    // The query whose batch the failure stops, of the scopes read ahead
    // (`QueryScopes::xml_failing_query`).
    let xml_failing = xml_matrix.map(|failure| {
        crate::blastinput::query_batch::QueryScopes::xml_failing_query(
            read_ahead_scopes.as_ref(),
            failure,
        )
    });
    // `-query -`: `cin`, which is tied to `cout` (`ostream::before_read`).
    let from_cin = query_file.is_standard_input();
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-873
    let files = crate::api::input::RecordFiles::new(archive.is_some(), strategy.is_some());
    let mut query_stream = query_settings.stream(query_file, files);
    // A record that `-query_loc` skips is still the Bioseq that NCBI's scope finds for a later
    // record with its ids (read past its end: line RG-KB item 7d, review 2 B2-F1); where the query
    // input cannot be read again for it (`batch_views::query_read_again`), the reader keeps it.
    query_stream.hold_skipped =
        query_range.is_some() && args.parse_deflines && !batch_views::query_read_again(args);
    // So it keeps the letters that a found query's rows show (else `BatchTake::read_found_letters`).
    let shows_letters = args.db.is_some() && shows_found_letters(std::slice::from_ref(&options));
    query_stream.keep_whole |= query_stream.hold_skipped && shows_letters;
    // With `-subject`, the letters around each `-query_loc` interval that the Seq-loc mapper can
    // read into a query row (`empty_rows::query_letters_around`): NCBI reads the subjects first.
    if args.db.is_none() {
        query_stream.around = super::empty_rows::query_letters_around(&options, &subjects);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:242-245
    // With `-query -` and `-subject -` the subjects were read from `cin` to its end above: the
    // stream has failed, its `tellg()` is negative, and the test above answers "not empty" even
    // for a regular file as the standard input. No query batch is read then: outfmt 7 writes
    // `# BLAST processed 0 queries`, never `Query is Empty!` (blastp's `shared_standard_input`,
    // the same rule).
    let shared_standard_input =
        args.query.as_os_str() == "-" && subject_path.is_some_and(|path| path.as_os_str() == "-");
    if !shared_standard_input && !no_position && query_stream.stream_is_empty() {
        stderr.write_all(format!("Warning: [{}] Query is Empty!\n", args.app_name()).as_bytes())?;
        // NCBI returns before the formatter exists: no archive carries the message.
        if let Some(handle) = &archive {
            handle.take_messages();
        }
        return Ok(());
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:217-218
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:85-91
    // The letters of a reader / report batch: `BATCH_SIZE` when it is set, else 10002. The
    // search itself keeps units that end at the first query that brings them to 10002 letters
    // (`BATCH_SIZE` the constant), however large a reader batch is: a reader batch is split into
    // units that are searched as the batches of a run without `BATCH_SIZE` are, and its report is
    // written when its last unit is searched; where a unit cannot give the batch's rows alone it
    // is the whole reader batch (`query_setup::unit_ranges`). (`batch_size` is read above, for the
    // reads before the search.)
    let batch_size = batch_size?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153 (cited at
    // `algorithm::common::database::open_names_at_formatter`)
    // The formatter resolves the database masking (`-db_soft_mask`, `-db_hard_mask`; series NP,
    // M4b) and opens each name of the database again (line D35-E1 step 3b) before its other work
    // (`BlastxDatabase::open_at_formatter`).
    if let Some(database) = &database {
        let option = args.db_mask.option();
        options.db_mask = database.open_at_formatter(
            option.as_ref(),
            args.app_name(),
            archive.as_ref(),
            strategy.as_ref(),
            &mut *stderr,
        )?;
        // LOSAT's refusal of the `-db` list's sums that the report formats 0 to 4 print, which
        // NCBI computes where its formatter opens each name (`GetBlastDbInfo`): right after that
        // opening (line D35-E1 step 3b; before it, at the open, an empty query ended at this
        // refusal in place of `Query is Empty!`). The command line's one format fails the call.
        crate::algorithm::common::database::check_formats_report_sums(
            || database.pairwise_database(),
            [(
                &*outfmt_bytes,
                &mut crate::api::local_blast::FormatRefusal::FailsCall,
            )],
            program.refusal,
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-789
    write_empty_subject_warnings(&subjects, args.app_name(), &mut *stderr)?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:251-254
    // The XInclude formats written to standard output fail after the formatter is made (a
    // format 13 or 14 to a file is LOSAT's rejection, above).
    app::xinclude_check_for(&choice, args.out.as_deref())?;
    // Where NCBI makes the formatter, LOSAT reads the first headers of the database
    // (`BlastxDatabase::read_at_formatter`): a search that ended before reads none (line D35-E1).
    if let Some(database) = &database {
        database.read_at_formatter()?;
    }
    // A `-db` search in which a later batch can still refuse the taxonomy database or a subject
    // with parsed Seq-ids (outfmt 5 looks the batch's subjects up in its prefetch,
    // `ReportedSubjects::batch_prefetch`, DBID item T, and asks no scientific name), or whose
    // database counts the reports would refuse at the first report (`write_blastx_xml`, after
    // NCBI's own errors of the search, which stop the run after the document's start, written with
    // the prolog below), holds its document too, as does a `-subject` title
    // (`blast_xml::documents_may_refuse`, the library's decision too). It is decided here, after
    // the reads at the formatter (whether the database has parsed Seq-ids) and before the prolog:
    // what the run wrote before goes to standard error at once, as a held output writes it.
    if let Some(held) = document_hold {
        if super::blast_xml::documents_may_refuse(&[choice.number], database.as_ref(), &subjects) {
            held.hold();
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-155 (cited at
    // `input_source::BatchCutter::add`: the batch drops a record whose range starts past its end, after
    // the reader added it to its scope)
    // The records that `-query_loc` skips are kept for NCBI's scope of a batch's prefetch
    // (`BatchScopes::of_batch`), which with generated ids only a stop of the prefetch asks: where a
    // prefetch of the run can stop (review 5 of line DBID loadord, L2; the gate opens the database's
    // lookup files once), which the reads at the formatter tell (above; the stream reads no record
    // before its batches); and under `-parse_deflines` for the scopes of the queries (`add_batch_scope`,
    // `QueryStreamSettings::stream`).
    query_stream.keep_skipped |= query_range.is_some()
        && database
            .as_ref()
            .is_some_and(|database| database.prefetch_can_stop());
    // `BL2SEQ_LEGACY` makes NCBI search each `-subject` sequence on its own and write the
    // bl2seq report; LOSAT refuses it before the search, where an empty query has already ended
    // the run as NCBI ends it (`Query is Empty!`, exit status 0).
    // LOSAT's refusals of the masked search (`ResolvedMask::check_losat_limits`) come where NCBI
    // starts the search, after its checks.
    if let (Some(database), Some(mask)) = (&database, options.db_mask.as_ref()) {
        database.check_mask_limits(mask, &options)?;
    }
    app::check_search_environment(program.refusal, database.is_none())?;
    // RPSTBLASTN's refusals of the database's files and of its options, before the first byte
    // of the reports, as rpsblast refuses them (`args::RpsTblastnSearch::for_database`, once per
    // run).
    if let Some(search) = options.rpstblastn.clone() {
        let handle = archive
            .as_ref()
            .map(crate::report::archive::ArchiveHandle::options)
            .or_else(|| strategy.as_ref().map(|strategy| strategy.options()));
        let search = search.for_database(&options, database.as_ref(), handle.is_some())?;
        // What each batch's RPS set-up writes into the options handle, which the requests of the
        // archive and of the search strategy hold (`OptionsHandle::pass`): the search for the
        // database knows its volumes' costs and its units' database length.
        if let Some(handle) = handle {
            handle.set_search_sets(Vec::new(), search.handle_sets(), Vec::new())?;
        }
        options.rpstblastn = Some(search);
    }
    let pairwise_database = database
        .as_ref()
        .map(|database| database.pairwise_database_masked(options.db_mask.as_ref()));
    let no_reported = ReportedSubjects::default();
    let records_parsed = if args.parse_deflines {
        // The archive's listing of the records, made once before the search
        // (`db_subject::archive_listed`).
        let listing = crate::report::db_subject::ArchiveListing::of_run(
            subjects.iter().map(|record| record.believed()),
            i32::from(options.outfmt) == crate::blastinput::app::output_format::ARCHIVE_FORMAT,
            crate::report::db_subject::ArchiveQueries::Unknown,
        );
        report::RecordsParsed::of(&subjects, args.show_gis, args.app().name(), |parsed| {
            if options.pairwise_view().is_some() {
                crate::report::db_subject::check_pairwise_records(parsed, true, args.app().name())
            } else {
                report::refuse_archived_records(&listing, &options)
            }
        })?
        .with_listing(listing)
    } else {
        report::RecordsParsed::default()
    };
    let shown_run = match (&database, &pairwise_database) {
        (Some(database), Some(pairwise)) => ShownSubjects::Database {
            name: database.name(),
            pairwise,
            reported: &no_reported,
        },
        // An imported strategy's subjects have no input file (an empty tag).
        _ => ShownSubjects::Fasta {
            path: subject_path.unwrap_or(std::path::Path::new("")),
            parsed: &records_parsed,
            // Each batch's finds: `check_subject_finds`.
            seen: Default::default(),
        },
    };
    super::x_timing::run(XRun::Startup, x_t_run);
    let x_t = super::x_timing::lap();
    // The writer of the XML2 or JSON document (outfmt 15 and 16), which the run keeps across the
    // query batches; its start is written with the prolog, as NCBI writes `PrintProlog`'s.
    let xml2 = std::cell::RefCell::new(super::blast_xml::xml2_kind(options.outfmt).map(|kind| {
        let files: RunSideFiles = match &side_files {
            Some(side_files) => Box::new(side_files.clone()),
            None => Box::new(NoSideFiles),
        };
        super::blast_xml::xml2_writer(kind, &options, &subjects, &shown_run, files)
    }));
    report::write_prolog(
        &mut *writer,
        &mut *stderr,
        None,
        &options,
        &subjects,
        &shown_run,
    )
    .map_err(report_error)?;
    if let Some(xml2) = xml2.borrow_mut().as_mut() {
        let mut start = Vec::new();
        xml2.document_mut().start(&mut start);
        writer.write_all(&start)?;
    }
    // NCBI writes the prolog out before it searches the first batch, so the warnings of the
    // batch come after it when both streams go to one place.
    writer.flush()?;
    super::x_timing::run(XRun::Prolog, x_t);
    let x_t = super::x_timing::lap();
    // The database's sequences, read in blocks where they are searched and checked where they are
    // first read (`x_db_stream.rs`); the empty database's error belongs to the first batch with a
    // valid context (`Subjects::Unreadable`, `search_error`). No NCBI counterpart for the blocks:
    // NCBI maps the volume files.
    let allow_long = options.db_mask.as_ref().is_some_and(|mask| mask.is_hard());
    let (x_opened, unreadable) = match &database {
        None => (None, None),
        Some(database) => match database.x_open_stream_with_long(allow_long) {
            Ok(opened) => (Some(opened), None),
            Err(error) => (None, Some(error)),
        },
    };
    let x_stream = match (&database, x_opened) {
        (Some(database), Some((longest, scan_count))) => {
            Some(super::x_db_stream::XStreamDb::with_scan_count_long(
                database.x_seqdb(),
                database.statistics(),
                longest,
                scan_count,
                allow_long,
                database.program,
            ))
        }
        _ => None,
    };
    super::x_timing::run(XRun::ReadStores, x_t);
    let unreadable = std::cell::RefCell::new(unreadable);
    let search_subjects = match (&database, &x_stream) {
        (None, _) => Subjects::Fasta(&subjects),
        (Some(_), Some(stream)) => Subjects::Stream(super::x_db_stream::XStream {
            db: stream,
            block: None,
        }),
        (Some(_), None) => Subjects::Unreadable,
    };
    let search_error = |error: anyhow::Error| -> anyhow::Error {
        database_search_error(error, x_stream.as_ref(), &unreadable)
    };
    // The reports of one query batch: with `-db`, the titles of its reported sequences are
    // read first and its hit lists renamed to ranks (`ReportedSubjects::for_batch`); NCBI's
    // reader error there stops the run at this batch, with no epilog.
    // A refusal found while a batch is reported drops what the run holds
    // (`blast_xml::drops_held_document`: a title, the database counts, a reported sequence with
    // parsed Seq-ids such as RPSTBLASTN's profile with a query's generated id, PS15a-2).
    let refused = |error: anyhow::Error| -> anyhow::Error {
        let error = report_error(error);
        if let (true, Some(held)) = (super::blast_xml::drops_held_document(&error), &held) {
            held.discard();
        }
        error
    };
    let query_scopes = std::cell::RefCell::new(read_ahead_scopes.or_else(|| query_scopes_of(None)));
    // The requests of the archives (outfmt 11), with every `-subject` record, made once for every
    // batch at the first batch's archive, after the loop took that batch: with the first batch's
    // found queries in their records' places (`SubjectRecords::archived_queries`, line RG-XT item
    // X7-6c).
    let archive_requests = std::cell::OnceCell::new();
    let run_requests = || {
        subject_records
            .as_ref()
            .map_or_else(Default::default, SubjectRecords::archived_queries)
            .requests(
                archive::requests(match (&database, &pairwise_database) {
                    (Some(_), Some(_)) => None,
                    _ => Some(&subjects[..]),
                })
                .with_listing(records_parsed.archive_listing()),
            )
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:261-264
    // The search strategy's request of a reader batch (`-export_search_strategy`), which NCBI
    // writes once its query factory is made, before its search: the loop takes each batch here
    // before it looks at the batch's search (`run_query_batches`), so a batch whose search fails
    // (a query without letters in a batch without a valid context, `Warning: Sequence contains no
    // data`; the sequence file of `-db`) has one, and the file is apart from the reports. An empty
    // batch has none: its `Empty CBlastQueryVector` comes before it. Each unit of a batch the
    // search split takes it once (`StrategyExport::takes`). The earlier records that a query read
    // past them reads: `batch_views::run_earlier_records`.
    let earlier = batch_views::run_earlier_records(
        args,
        &query_settings,
        query_stream.around,
        files,
        query_scopes.borrow().as_ref(),
    );
    // The command line's one format fails the run (`FormatRefusal::FailsCall`).
    let mut run_formats = [crate::api::local_blast::FormatRefusal::FailsCall];
    let run_refusals = std::cell::RefCell::new(&mut run_formats[..]);
    let batch_take = BatchTake::new(
        &query_scopes,
        strategy.as_ref(),
        archive.as_ref(),
        &options,
        search_subjects,
        &search_error,
        database.is_none().then_some(&subjects[..]),
    )
    .with_held(held.as_ref())
    .with_earlier_records(earlier, query_stream.around)
    .with_subject_finds(id_scope.as_deref(), subject_records.as_ref(), &run_refusals);
    // NCBI's scope of the query records at each batch's prefetch (`BatchScopes`).
    let batch_scopes = BatchScopes::new(options.outfmt == 5, database.as_ref());
    let asks = ReportedAsks::of(&options);
    let render_batch = |writer: &mut crate::cli::NcbiOstream<'static>,
                        diagnostics: &mut dyn Write,
                        queries: &[FastaRecord],
                        results: &mut Vec<BatchResults>,
                        queries_before: usize,
                        pool: Option<&crate::utils::threading::SearchPool<'_>>|
     -> Result<()> {
        // The batch's set-up has written its `EffectiveSearchSpace` option, which the next batch's
        // search strategy request holds (`take` below).
        batch_take.note_searched(queries, results, queries_before)?;
        // `-subject`: the remap of the batch's Seq-aligns, in NCBI's search, may stop the run
        // before the batch's archive or reports (`subject_remap_stop`).
        if database.is_none() {
            subject_remap_stop(queries, &subjects, results, options.gapped)?;
        }
        // `-subject` under `-parse_deflines`: the batch's finds of its records (line RG-XT item
        // X7-6), which its reports check (`check_subject_finds`); the archive writes each record
        // as it is (a find that it does not write is refused, `SubjectFinds::resolve`).
        let subject_finds = batch_take.subject_finds(queries_before);
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:374-386
        // rpstblastn: the lines of the batch's RPS search where its reads of its hits' Seq-ids
        // build its OID list, after the search (`common::database::RpsBatchPosts::read`), and those
        // of the scope's first read of a subject of a batch with hits (`scope`: its prefetch, or
        // where it is off the rows of its reports that read one, `rps_scope_reads`; an archive
        // reads none; after the reads of the batch's titles, before its prefetch's posts).
        // Probes O4-5, O4-6 and O4-8 of line RG-F3.
        let rps_posts = match (&database, options.rpstblastn.is_some()) {
            (Some(database), true) => {
                let prefetch =
                    batch_prefetch(results, &options, super::empty_rows::SubjectLoc::Whole);
                let loads = prefetch.loads(
                    prefetch.format.report_rows(
                        options
                            .tabular
                            .map_or(crate::report::tabular::SubjectFetch::Every, |spec| {
                                spec.subject_fetch(crate::blastinput::app::Program::Blastx)
                            }),
                    ),
                );
                // Where the prefetch is off: a row of the reports NCBI writes reads a subject
                // (`database::loaded_lists`, the walk of the run's record of the loads; none of an
                // outfmt 5 report that NCBI's XML stream cut before its hits).
                let reads = crate::algorithm::common::database::rps_scope_reads(
                    prefetch.seq_aligns,
                    loads,
                    |_| {
                        let borrowed = query_scopes.borrow();
                        let scopes = borrowed
                            .as_ref()
                            .map(|scopes| scopes.numbered_from(queries_before));
                        let xml_cut = |query: usize| xml_report_cut(scopes, queries, query);
                        let cuts = crate::algorithm::common::database::XmlCuts::of(
                            options.outfmt == 5,
                            &xml_cut,
                        );
                        let read =
                            super::database::loaded_lists(results, options.gapped, loads, cuts)
                                .next()
                                .is_some();
                        read
                    },
                );
                crate::algorithm::common::database::rps_batch_posts(
                    &database.db,
                    prefetch.seq_aligns > 0,
                    reads,
                )
            }
            _ => crate::algorithm::common::database::RpsBatchPosts::default(),
        };
        if let Some(handle) = &archive {
            let batch = ArchiveBatch {
                handle,
                archive_requests: archive_requests.get_or_init(run_requests),
                database: &database,
                pairwise_database: &pairwise_database,
                search_subjects,
                options: &options,
                subjects: &subjects,
                query_scopes: &query_scopes,
            };
            let found_subjects = (&records_parsed.subjects[..], subject_records.as_ref());
            let checked = (results.as_slice(), queries, queries_before);
            batch.check_ranged_finds(&subject_finds, found_subjects, checked)?;
            rps_posts.read.write(diagnostics, Some(handle))?;
            return batch.write(writer, diagnostics, queries, results, queries_before);
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:283-288
        // The prefetch before the batch's reports reads `PRE_FETCH_SEQS_LIMIT`, after the batch's
        // search and, with `-db`, the read of its reported sequences' titles (NCBI's traceback,
        // `batch_titles`): a value that NCBI cannot convert stops the first batch here, after the
        // outfmt 0 prolog and the messages of its records, before its query warnings
        // (`app::check_prefetch_environment`).
        let drop_held = |error: &anyhow::Error| {
            if let (true, Some(held)) = (super::blast_xml::drops_held_document(error), &held) {
                held.discard();
            }
        };
        // The posts before the batch's reports (the reads of its titles, its prefetch and its
        // reads' texts) come after the report written so far, `-html`'s prolog too (review 1 of
        // line DBID pf7, H2).
        let mut posts =
            crate::report::query_warnings::PostsAfterReport::new(&mut *writer, &mut *diagnostics);
        rps_posts.read.write(&mut posts, None)?;
        let titles = match &database {
            Some(database) => batch_titles(
                database,
                search_subjects,
                results,
                options.gapped,
                batch_scopes.at_loads(asks, queries, &query_scopes.borrow(), queries_before),
                (&mut posts, None, &mut |read, posts| read.write(posts, None)),
            )
            .inspect_err(drop_held)?,
            None => None,
        };
        app::check_prefetch_environment(false)?;
        if titles.is_some() {
            rps_posts.scope.write(&mut posts, None)?;
        }
        // The run stops after this batch (`stops_after`).
        let stops = stops_after == Some(queries_before + queries.len());
        match (&database, &pairwise_database) {
            (Some(database), Some(pairwise)) => {
                let scope = || batch_scopes.of_batch(queries);
                let reported = reported_batch(
                    database,
                    search_subjects,
                    titles,
                    (
                        &options,
                        &[super::report::FoundFormat::of(&options)],
                        &mut [crate::api::local_blast::FormatRefusal::FailsCall][..],
                    ),
                    asks,
                    results,
                    (queries, queries_before, scanned_queries),
                    query_scopes
                        .borrow()
                        .as_ref()
                        .map(|scopes| scopes.numbered_from(queries_before)),
                    &scope,
                    &mut posts,
                )
                .inspect_err(drop_held)?;
                if shows_letters {
                    batch_take.read_found_letters(&reported, queries, queries_before)?;
                }
                batch_scopes.reported(queries);
                report::render_queries(
                    writer,
                    diagnostics,
                    &options,
                    queries,
                    reported.records(),
                    &ShownSubjects::Database {
                        name: database.name(),
                        pairwise,
                        reported: &reported,
                    },
                    results,
                    queries_before,
                    stops,
                    xml2.borrow_mut().as_mut(),
                    xml_failing,
                    query_scopes
                        .borrow()
                        .as_ref()
                        .map(|scopes| scopes.numbered_from(queries_before)),
                    pool,
                )
                .map_err(refused)
            }
            _ => {
                // The batch's query scopes, numbered once for the check and the reports.
                let held_scopes = query_scopes.borrow();
                let numbered_scopes = held_scopes
                    .as_ref()
                    .map(|scopes| scopes.numbered_from(queries_before));
                let found = check_subject_finds(
                    &subject_finds,
                    (&records_parsed.subjects, subject_records.as_ref()),
                    results,
                    queries,
                    numbered_scopes,
                    (
                        &options,
                        &mut [crate::api::local_blast::FormatRefusal::FailsCall][..],
                    ),
                )
                .inspect_err(drop_held)?;
                report::render_queries(
                    writer,
                    diagnostics,
                    &options,
                    queries,
                    &subjects,
                    &shown_run.with_seen(found.numbered_from(queries_before)),
                    results,
                    queries_before,
                    stops,
                    xml2.borrow_mut().as_mut(),
                    xml_failing,
                    numbered_scopes,
                    pool,
                )
                .map_err(refused)
            }
        }
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
    // The run waits where it reads its queries (`ostream::before_read`): before the first batch
    // (after the prolog) and after each batch is delivered (searched and reported, or queued with
    // 2+ threads), before the next is read; not after the batch the input ended with, where NCBI
    // reads no more (`input_source::read_source_batches`).
    // Each batch as the loop searches and reports it (`BatchTake::deliver_views`).
    let mut read = |deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
                    warn: &mut dyn FnMut(&[u8]) -> Result<()>|
     -> Result<()> {
        query_stream.read_batches(
            args.lcase_masking,
            batch_size,
            query_range.as_ref(),
            &mut |queries| batch_take.deliver_views(queries, deliver),
            warn,
            &mut || Ok(crate::report::ostream::before_read(from_cin)?),
        )
    };
    let mut render = |diagnostics: &mut dyn Write,
                      queries: &[FastaRecord],
                      results: &mut Vec<BatchResults>,
                      queries_before: usize,
                      pool: Option<&crate::utils::threading::SearchPool<'_>>|
     -> Result<()> {
        render_batch(
            &mut *writer,
            diagnostics,
            queries,
            results,
            queries_before,
            pool,
        )?;
        writer.flush().map_err(Into::into)
    };
    let mut take = |diagnostics: &mut dyn Write,
                    queries: &[FastaRecord],
                    queries_before: usize|
     -> Result<()> { batch_take.take(diagnostics, queries, queries_before) };
    // RPSTBLASTN's search of the query batches takes the place of BLASTX's, once per run
    // (`args::RpsTblastnSearch`, DECISIONS 38 D1).
    let processed = match &options.rpstblastn {
        Some(search) => search.run_query_batches(
            &options,
            database.as_ref(),
            &mut read,
            (&mut *stderr, archive.as_ref()),
            &search_error,
            &mut render,
            &mut take,
        ),
        None => run_query_batches(
            &options,
            search_subjects,
            args.parse_deflines,
            &mut read,
            &mut *stderr,
            &search_error,
            &mut render,
            &mut take,
            &|diagnostics: &mut dyn Write, results: &Result<Vec<BatchResults>>| {
                batch_take.search_started(diagnostics, results)
            },
            archive.as_ref(),
        ),
    }?;
    let x_t = super::x_timing::lap();
    report::write_epilog(
        &mut *writer,
        &mut *stderr,
        &options,
        &subjects,
        &shown_run,
        processed,
        xml2.borrow_mut().as_mut(),
        xml_failing,
    )
    .map_err(report_error)?;
    writer.flush()?;
    // The document a hold kept: written at the end of the run, with the epilog.
    if let Some(held) = &held {
        held.release().map_err(report_error)?;
    }
    super::x_timing::run(XRun::Epilog, x_t);
    super::x_timing::run(XRun::Total, x_t_run);
    // Diagnostic (LOSAT_TIMING): the run's share of the common line (x_timing.rs).
    super::x_timing::common_run();
    super::x_timing::write(&mut *stderr, options.num_threads as usize)?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:286-291
/// What the reports of a query batch read of its database sequences
/// (`ReportedSubjects::for_batch`): the arguments of one format (`of`), or of several (`or`).
#[derive(Clone, Copy, Default)]
pub(super) struct ReportedAsks {
    tabular: bool,
    tabular_reads: bool,
    /// How the pairwise reports read each query's subjects: the first one's reading, with the
    /// sort of a later one that reads another (`PairwiseReading::with_later`).
    pairwise: Option<crate::report::pairwise::PairwiseReading>,
    structured: bool,
    taxids: bool,
    joined: crate::algorithm::common::database::JoinedHits,
    taxonomy: bool,
    /// Whether a report takes every list of a query (the organism report), past the formatter's
    /// cut too (`ResolvedOptions::shown_lists`).
    every_list: bool,
    words: crate::report::tabular::PrintedIds,
    /// Whether the batches' prefetch reads the subjects where it is on: a subject whose lookup
    /// fails on a file stops the run in it (`shared::batch_prefetch`). Of several formats, the
    /// prefetch of the one whose loads are walked (`loads`).
    prefetched: bool,
    /// What the batches' walk of several formats' loads follows ([`LoadsFormat::of_all`]);
    /// `None` for one format, which is that one's.
    loads: Option<LoadsFormat>,
    /// Of several formats, the first that prefetches where the call's first does not
    /// (`FormatBatches::later_prefetch`), whose stop ends the call's one search.
    later: Option<crate::algorithm::common::database::PrefetchFormat>,
    /// Whether two of the formats read in different scopes over several query batches
    /// (`FormatBatches::scopes_apart`).
    scopes_apart: bool,
    /// What the tables read of a holder besides its record (`shared::HolderTables`).
    holder_tables: crate::algorithm::common::database::HolderTables,
    /// Whether the reports may read the reported sequences one by one
    /// (`common::database::prefetch_may_be_off` of the first format), for the reader of the
    /// headers (`HeaderReader::new`).
    one_by_one: bool,
    /// What the reports do with a subject whose lookup throws where a batch's prefetch is off
    /// (`FormatThrow::and` of the reports, for `HitLoads::of_call`).
    throw: crate::report::db_subject::FormatThrow,
    /// Whether a report writes otherwise where every load of a subject with a positive taxid
    /// throws (not `report::db_subject::unchanged_by_load_throws`), for the batches' prefetch.
    changed_by_load_throws: bool,
    /// What the reports read of a definition line besides the Seq-aligns
    /// (`common::database::TitleReads`; by default the prefetch or a formatter).
    titles: crate::algorithm::common::database::TitleReads,
}

/// What the walk of the batches' loads and its note into the run's record follow: the prefetch,
/// the rows of the reports that read a subject where the prefetch is off
/// (`TabularSpec::subject_fetch`), and whether NCBI's XML stream can cut the reports (`xml`: outfmt
/// 5 alone, `common::database::XmlCuts`).
#[derive(Clone, Copy)]
struct LoadsFormat {
    prefetch: crate::algorithm::common::database::PrefetchFormat,
    rows: crate::report::tabular::SubjectFetch,
    xml: bool,
}

impl LoadsFormat {
    /// The format of `options`.
    fn of(options: &super::args::ResolvedOptions) -> Self {
        Self {
            prefetch: options.prefetch_format(),
            rows: options
                .tabular
                .map_or(crate::report::tabular::SubjectFetch::Every, |spec| {
                    spec.subject_fetch(crate::blastinput::app::Program::Blastx)
                }),
            xml: options.outfmt == 5,
        }
    }

    /// Those of the formats `options` of one call: the prefetch of the first whose reports read the
    /// subjects (`FormatBatches::loads_index`: every such format prefetches alike), and the rows
    /// that any of those reads; outfmt 5's cuts only where no other of them loads what its stream
    /// cuts. Of formats that read no subject, the first's.
    fn of_all(options: &[super::args::ResolvedOptions]) -> Option<Self> {
        let loads = options
            .iter()
            .map(Self::of)
            .filter(|format| !format.prefetch.reports_load_no_subject())
            .reduce(|first, later| Self {
                prefetch: first.prefetch,
                rows: first.rows.or(later.rows),
                xml: first.xml && later.xml,
            });
        loads.or_else(|| options.first().map(Self::of))
    }
}

impl ReportedAsks {
    /// What the reports of `options.outfmt` ask, at the run's `PRE_FETCH_SEQS_LIMIT`
    /// ([`ReportedAsks::at`]), read here once: a run asks it once, before its batches (review 3 of
    /// line RG-KB item 9b-2, R3-L2).
    pub(super) fn of(options: &super::args::ResolvedOptions) -> Self {
        Self::at(
            options,
            crate::algorithm::common::database::prefetch_seqs_limit(),
        )
    }

    /// [`ReportedAsks::of`] at the limit `limit` (`common::database::prefetch_seqs_limit`).
    fn at(options: &super::args::ResolvedOptions, limit: Option<i32>) -> Self {
        // The organism report (18) makes no tabular subject ids (`report::tabular::writes_rows`).
        let tabular = matches!(options.outfmt, 6 | 7 | 10 | 18 | 20)
            && crate::report::tabular::writes_rows(options.tabular);
        Self {
            tabular,
            tabular_reads: tabular
                && crate::report::tabular::reads_subject(
                    options.tabular,
                    crate::blastinput::app::Program::Blastx,
                ),
            pairwise: options.pairwise_reading(),
            structured: matches!(options.outfmt, 5 | 13..=16),
            taxids: matches!(options.outfmt, 13..=16),
            joined: crate::algorithm::common::database::JoinedHits {
                by_previous: matches!(options.outfmt, 0..=4),
                by_first: matches!(options.outfmt, 5 | 13..=16)
                    || options.tabular.is_some_and(|spec| {
                        spec.needs()
                            .joins_subjects(crate::blastinput::app::Program::Blastx)
                    }),
            },
            taxonomy: matches!(options.outfmt, 13..=16)
                || options.tabular.is_some_and(|spec| spec.needs().taxonomy),
            every_list: options.outfmt == 18,
            words: if tabular {
                crate::report::tabular::PrintedIds::of(options.tabular)
            } else {
                crate::report::tabular::PrintedIds::default()
            },
            // Outfmt 10 and 20 prefetch as 6 does (`ResolvedOptions::prefetch_format`).
            prefetched: crate::algorithm::common::database::prefetches_subjects_at(
                Some(options.prefetch_format()),
                limit,
            ) && !crate::algorithm::common::database::prefetch_always_off_at(
                options.prefetch_format(),
                limit,
            ),
            one_by_one: crate::algorithm::common::database::prefetch_may_be_off(
                options.prefetch_format(),
                limit,
            ),
            loads: None,
            later: None,
            scopes_apart: false,
            holder_tables: crate::algorithm::common::database::HolderTables::of(
                crate::blastinput::app::Program::Blastx,
                matches!(options.outfmt, 6 | 7 | 10 | 20).then_some(options.tabular),
            ),
            throw: crate::blastinput::app::ReportFormat::from_number(i32::from(options.outfmt))
                .map_or(
                    crate::report::db_subject::FormatThrow::Refused(
                        crate::report::db_subject::ThrowRefusal::Format,
                    ),
                    |format| {
                        // With `-html` where the run has its links (the writer's
                        // `PairwiseConfig::html`).
                        crate::report::db_subject::FormatThrow::of(
                            format,
                            options.tabular,
                            crate::blastinput::app::Program::Blastx,
                            options.html.is_some(),
                        )
                    },
                ),
            changed_by_load_throws: !crate::blastinput::app::ReportFormat::from_number(i32::from(
                options.outfmt,
            ))
            .is_some_and(|format| {
                crate::report::db_subject::unchanged_by_load_throws(
                    format,
                    options.tabular,
                    crate::blastinput::app::Program::Blastx,
                )
            }),
            titles: crate::algorithm::common::database::TitleReads::of_outfmts(
                options.request_kind(),
                [options.title_format()],
                limit,
            ),
        }
    }

    /// What the BLAST archive (outfmt 11) asks, written from the batch's Seq-aligns: nothing of
    /// the reported sequences but their titles' reads by the Seq-aligns
    /// (`common::database::TitleReads::SeqAligns` for BLASTX; `Reports` for RPSTBLASTN).
    pub(super) fn of_archive(options: &super::args::ResolvedOptions) -> Self {
        Self {
            // BLASTX and RPSTBLASTN write the archive without calling the prefetch, whatever the
            // limit (`PrefetchFormat::reads_at`): no read of `PRE_FETCH_SEQS_LIMIT` here.
            titles: crate::algorithm::common::database::TitleReads::of_outfmts(
                options.request_kind(),
                [(11, false)],
                None,
            ),
            ..Self::default()
        }
    }

    /// What the reports `options` of one call ask: each of them, with the batches' prefetch of
    /// one, as NCBI's app runs it for its one format (`BlastFormatter_PreFetchSequenceData` with
    /// `GetFormattedOutputChoice()`): the first format whose reports read the subjects
    /// ([`LoadsFormat::of_all`]). The texts on standard error are those of the first format
    /// (`reported_batch`). And the call's
    /// refusal of a subject whose lookup throws over the `-outfmt` values of its other searches,
    /// `others`, too (`FormatThrow::of_search`, `ReportOutputs::other_outfmts`).
    pub(super) fn of_all(options: &[super::args::ResolvedOptions], others: &[&str]) -> Self {
        // The first search's asks start the call's: `FormatThrow::and` of a format that reads
        // nothing (`Self::default()`'s) with one that stops is a refusal (`FormatThrow::of_formats`).
        // The call's `PRE_FETCH_SEQS_LIMIT`, read once for every search's asks.
        let limit = crate::algorithm::common::database::prefetch_seqs_limit();
        let mut asks = options
            .iter()
            .map(|options| Self::at(options, limit))
            .reduce(Self::or)
            .unwrap_or_default();
        let app = options.first().map_or(
            crate::report::archive::options::RequestKind::Blastx,
            super::args::ResolvedOptions::request_kind,
        );
        asks.throw = asks.throw.of_search(
            others,
            crate::blastinput::app::Program::Blastx,
            app,
            options.iter().any(|options| options.html.is_some()),
        );
        if let [first, _, ..] = options {
            let prefetches = || {
                options
                    .iter()
                    .map(super::args::ResolvedOptions::prefetch_format)
            };
            let walked =
                crate::algorithm::common::database::FormatBatches::loads_index(prefetches());
            asks.loads = LoadsFormat::of_all(options);
            asks.later = crate::algorithm::common::database::FormatBatches::later_prefetch(
                prefetches(),
                limit,
            );
            asks.scopes_apart = crate::algorithm::common::database::FormatBatches::scopes_apart(
                prefetches(),
                limit,
            );
            asks.prefetched = Self::at(&options[walked], limit).prefetched;
            asks.one_by_one = Self::at(first, limit).one_by_one;
        }
        asks.titles = crate::algorithm::common::database::TitleReads::of_outfmts(
            app,
            options
                .iter()
                .map(super::args::ResolvedOptions::title_format),
            limit,
        );
        asks
    }

    /// What two reports of one batch ask.
    pub(super) fn or(self, other: Self) -> Self {
        Self {
            tabular: self.tabular || other.tabular,
            tabular_reads: self.tabular_reads || other.tabular_reads,
            pairwise: match (self.pairwise, other.pairwise) {
                (Some(first), Some(later)) => Some(
                    crate::report::pairwise::PairwiseReading::with_later(first, later),
                ),
                (first, later) => first.or(later),
            },
            structured: self.structured || other.structured,
            taxids: self.taxids || other.taxids,
            joined: self.joined.or(other.joined),
            taxonomy: self.taxonomy || other.taxonomy,
            every_list: self.every_list || other.every_list,
            words: self.words.or(other.words),
            prefetched: self.prefetched || other.prefetched,
            one_by_one: self.one_by_one || other.one_by_one,
            loads: self.loads.or(other.loads),
            later: self.later.or(other.later),
            scopes_apart: self.scopes_apart || other.scopes_apart,
            holder_tables: self.holder_tables.or(other.holder_tables),
            throw: self.throw.and(other.throw),
            changed_by_load_throws: self.changed_by_load_throws || other.changed_by_load_throws,
            titles: if self.titles == other.titles {
                self.titles
            } else {
                crate::algorithm::common::database::TitleReads::Reports
            },
        }
    }
}

/// The read error of a query batch's reported sequences as the run reports it: NCBI's reader
/// error of a header file (`ErrorAfterBatchReports`) or of a record's residues (`XReadError`,
/// `database::batch_read_error`), or LOSAT's refusal as it is.
fn reported_error(error: anyhow::Error) -> anyhow::Error {
    match error.downcast::<ErrorAfterBatchReports>() {
        Ok(header) => header.error,
        // A failed read of a record's residues.
        Err(error) => match error.downcast::<super::x_db_stream::XReadError>() {
            Ok(super::x_db_stream::XReadError(kept)) => batch_read_error(kept),
            Err(error) => error,
        },
    }
}

/// How a run writes the post of [`batch_titles`]' first read of a UTF8String header to its
/// diagnostics: with the archive's handle, which alone saves a post for the BLAST archive alone
/// (`Posts::archive_alone`), and in a call of several formats to those whose run alone posts it
/// (`local::write_read_post`).
pub(super) type WriteRead<'a> =
    &'a mut dyn FnMut(&crate::report::diag_log::Posts, &mut dyn Write) -> io::Result<()>;

/// The titles of the reported sequences of the query batch `results` of a `-db` search
/// (`ReportedSubjects::read_titles`, for the reports that `asks` names), read where
/// NCBI's traceback makes the batch's Seq-aligns, before the batch's prefetch, after the hit lists
/// of no Seq-align leave `results` (`ReportedSubjects::drop_unaligned`): NCBI's reader error
/// stops the run at this batch, with no epilog. `None` where the database's sequences could not be
/// read (the batch's search failed with that error).
/// NCBI's warning of its first read of a UTF8String header (`BatchTitles::utf8`, or that of the
/// failed read) is written to `diagnostics` there: after the batch's reader messages and request
/// posts, before its prefetch (by `write_read`); then NCBI's posts of the titles that the batch's
/// Seq-aligns read, with those of the loads of a prefetch whose reads LOSAT writes
/// (`common::database::batch_title_posts`, `TitleReads::Prefetched`; or those before a failed
/// read, `ErrorAfterBatchReports::title_posts`), each one message of the run's BLAST archive
/// (`archive`, `diag_log::Posts::write`).
pub(super) fn batch_titles(
    database: &BlastxDatabase,
    search_subjects: Subjects<'_>,
    results: &mut [BatchResults],
    gapped: bool,
    (asks, scope): (ReportedAsks, Option<BatchScope<'_>>),
    (diagnostics, archive, write_read): (
        &mut dyn Write,
        Option<&crate::report::archive::ArchiveHandle>,
        WriteRead<'_>,
    ),
) -> Result<Option<super::database::BatchTitles>> {
    use super::x_timing::Run as XRun;
    if matches!(search_subjects, Subjects::Unreadable) {
        return Ok(None);
    }
    use crate::algorithm::common::database::{EarlierUtf8, Utf8Read};
    let first_query = results.first().map_or(0, |results| results.query_ordinal);
    let fetched = results
        .iter()
        .filter_map(|results| results.fetched_utf8)
        .min()
        .and_then(|ordinal| database.db.location_of(ordinal));
    let aligned = ReportedSubjects::drop_unaligned(database, results, gapped);
    let earlier = EarlierUtf8::of_batch(first_query, fetched, aligned);
    let x_t = super::x_timing::lap();
    let titles = ReportedSubjects::read_titles(
        database,
        results,
        gapped,
        (asks.pairwise.is_some(), asks.titles),
        earlier,
    );
    super::x_timing::run(XRun::Titles, x_t);
    let utf8 = Utf8Read::post_of(
        Utf8Read::of_read(&titles, |titles| titles.utf8.as_ref()),
        &database.db,
        database.post_prefix().as_deref(),
    );
    if let Some(posts) = &utf8 {
        write_read(posts, &mut *diagnostics)?;
    }
    // Whether the batch posted it on the diagnostics (not for the archive alone).
    let utf8_posted = utf8
        .as_ref()
        .is_some_and(crate::report::diag_log::Posts::has_text);
    // NCBI's posts of the titles that the batch's Seq-aligns read, in `read_titles`' order.
    let aligned = results.iter().flat_map(|batch| {
        batch.queries.iter().flat_map(|lists| {
            lists
                .iter()
                .filter(move |list| super::report::reported(list, gapped))
                .filter_map(|list| u32::try_from(list.oid).ok())
        })
    });
    let titles = match titles {
        Ok(titles) => titles,
        Err(error) => {
            // A read that NCBI cannot make ends the batch's Seq-aligns: the posts of the reads
            // before it come before its error.
            let error =
                crate::blastinput::app::ErrorAfterBatchReports::after_seq_aligns(error, aligned);
            if let Some(failure) =
                error.downcast_ref::<crate::blastinput::app::ErrorAfterBatchReports>()
            {
                failure
                    .title_posts(&database.db, utf8_posted, database.program)?
                    .write(diagnostics, archive)?;
            }
            return Err(reported_error(error));
        }
    };
    let queries_of = || {
        scope.map_or_else(Default::default, |(scopes, queries, finds)| {
            scopes.queries_of(queries, finds)
        })
    };
    let named = scope.is_some_and(|(_, queries, _)| BatchScopes::named(queries));
    let scope = crate::algorithm::common::database::LoadScope::new(named, &queries_of);
    database
        .batch_title_posts(aligned, utf8_posted, (asks.titles, &titles), &scope)?
        .write(diagnostics, archive)?;
    Ok(Some(titles))
}

/// Line RG-XT item X7-6: the check of each reported (query, `-subject` record) of the batch
/// `results` (its records `queries`, in the scopes `scopes` numbered from the batch's first
/// searched query) whose record the scope finds as a query (`finds`, `SubjectRecords::resolve`;
/// `parsed`: the records' Seq-ids, `report::RecordsParsed`), as a database sequence's is
/// (`report::query_bioseq::check` of its finds), for the reports of every format of the
/// run (`records`, `SubjectRecords::writers`; `options`: the search's): the finds that the
/// reports write (`FoundShown`, empty in a batch without one), else LOSAT's refusal. Each format
/// is judged as its command line alone (`query_bioseq::per_format`, line RG item X7-2h;
/// `refusals`, 1:1 with the run's formats): it fails the call or the format alone.
pub(super) fn check_subject_finds<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
    finds: &crate::blastinput::query_batch::SubjectFinds,
    (parsed, records): (
        &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
        Option<&SubjectRecords<'_>>,
    ),
    results: &[BatchResults],
    queries: &[FastaRecord],
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    (options, refusals): (&super::args::ResolvedOptions, &mut R),
) -> Result<crate::report::query_bioseq::FoundShown> {
    use crate::report::query_bioseq::{
        check, per_format, FormatWalk, FoundWriters, ReportedHsps, SeenRun,
    };
    let mut seen = crate::report::query_bioseq::FoundShown::default();
    let (Some(scopes), Some(records)) = (scopes, records) else {
        return Ok(seen);
    };
    let first = scopes.first();
    records.note_reports(&mut seen, results, first, options.gapped);
    if finds.finds().is_empty() {
        records.keep_reports(&mut seen);
        return Ok(seen);
    }
    let record = |query: usize| query_record_ref(queries.get(query.checked_sub(first)?)?);
    let read_skipped = |span_first: usize, read: std::ops::Range<usize>| {
        batch_skipped((span_first == first, read), queries)
    };
    let skipped = crate::report::query_bioseq::SkippedOf {
        end: batch_input_len(queries),
        read: &read_skipped,
    };
    let known = first..match scopes.run().span_of(first).end {
        usize::MAX => usize::MAX,
        _ => first + queries.len(),
    };
    let batch_queries = crate::blastinput::query_batch::BatchQueries::Shown(scopes.run());
    // The walk of the formats `writers` (all of the run's, or one alone, `per_format`).
    let walk = |writers: &FoundWriters<'_>, _: FormatWalk| -> Result<()> {
        if !finds.asked_by(writers) {
            return Ok(());
        }
        let run = SeenRun {
            placements: crate::report::query_bioseq::NO_PLACEMENTS,
            can_show: true,
            known: known.clone(),
            record: &record,
            skipped: Some(skipped),
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            // No record is loaded.
            loads_found: false,
            load_texts: false,
            // A nucleotide query is never compared with the protein sequence.
            found: crate::report::query_bioseq::NOT_COMPARED,
            other_batches: None,
        };
        let has_rows = |query: usize| {
            results.iter().any(|batch| {
                let lists = (query.checked_sub(first + batch.query_ordinal))
                    .and_then(|query| batch.queries.get(query));
                lists.is_some_and(|lists| {
                    lists
                        .iter()
                        .any(|list| super::report::reported(list, options.gapped))
                })
            })
        };
        let has_letters = |query: usize| {
            let query = query.checked_sub(first).and_then(|at| queries.get(at));
            query.is_some_and(|query| {
                (query.sequence.iter()).any(|letter| b"ACGTacgt".contains(letter))
            })
        };
        crate::report::query_bioseq::check_replaced_queries(
            &seen,
            finds.records(parsed),
            (scopes.run(), first),
            (&has_rows, Some(&has_letters)),
            &run,
            options.program().refusal,
        )?;
        for batch in results {
            for (qidx, lists) in batch.queries.iter().enumerate() {
                for list in lists {
                    let Ok(ordinal) = u32::try_from(list.oid) else {
                        continue;
                    };
                    let Some(named) = finds.check_name(ordinal) else {
                        continue;
                    };
                    let Some(subject) = parsed.get(list.oid).and_then(Option::as_deref) else {
                        continue;
                    };
                    if !super::report::reported(list, options.gapped) {
                        continue;
                    }
                    check(
                        &mut seen,
                        subject,
                        named,
                        (first + batch.query_ordinal + qidx, ordinal),
                        &ReportedHsps {
                            num_ident: 1,
                            ranges: &Vec::<std::ops::Range<usize>>::new,
                            minus: false,
                        },
                        &batch_queries,
                        &run,
                        options.program().refusal,
                    )?;
                }
            }
        }
        Ok(())
    };
    per_format(records.writers(), refusals, walk)?;
    records.keep_reports(&mut seen);
    Ok(seen)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637
/// `-subject`: NCBI's stop of the query batch `results` (of the reader batch `queries`) where the
/// remap of its Seq-aligns throws (`serial::seqalign::subject_remap_stop`), in NCBI's search: after
/// the reports of the batches before, before the batch's archive, prefetch and reports.
pub(super) fn subject_remap_stop(
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    results: &[BatchResults],
    gapped: bool,
) -> Result<()> {
    let aligned_by_query = results.iter().flat_map(|batch| {
        batch
            .queries
            .iter()
            .enumerate()
            .filter(|(_, lists)| !lists.is_empty())
            .map(move |(qidx, lists)| {
                let subjects = lists
                    .iter()
                    .filter(move |list| report::reported(list, gapped))
                    .map(|list| list.oid);
                (batch.query_ordinal + qidx, subjects)
            })
    });
    match crate::report::serial::seqalign::subject_remap_stop(queries, subjects, aligned_by_query) {
        Some(stop) => Err(stop),
        None => Ok(()),
    }
}

/// What NCBI's prefetch (`BlastFormatter_PreFetchSequenceData`, cited at `reported_batch`) does
/// with a query batch.
#[derive(Clone, Copy)]
pub(super) struct BatchPrefetch {
    /// The batch's Seq-aligns, which `PRE_FETCH_SEQS_LIMIT` counts.
    seq_aligns: usize,
    /// The format, whose prefetch the batch asks (`ResolvedOptions::prefetch_format`).
    format: crate::algorithm::common::database::PrefetchFormat,
    /// `PRE_FETCH_SEQS_LIMIT` turns it off (`common::database::prefetch_off`).
    pub(super) off: bool,
    /// It throws at a subject row whose range it cannot take before it loads anything and writes
    /// its warning (`empty_rows::prefetch_reads_unranged_row`).
    pub(super) fails: bool,
}

/// The Seq-aligns of the query batch `results` that `PRE_FETCH_SEQS_LIMIT` counts
/// (`batch_prefetch`): one for each HSP that the reports show (`has_seqalign`) of a `gapped`
/// search, one for each subject of an ungapped one; RPSTBLASTN's with the HSPs of the profiles
/// that left the merged lists past the formatter's cut (`BatchResults::unlisted_hsps`; its search
/// is gapped).
pub(super) fn batch_seq_aligns(results: &[BatchResults], gapped: bool) -> usize {
    results
        .iter()
        .flat_map(|batch| batch.queries.iter().flatten())
        .map(|list| {
            crate::algorithm::common::database::subject_seq_aligns(
                list.hsps
                    .iter()
                    .filter(|hsp| super::report::has_seqalign(hsp, gapped))
                    .count(),
                gapped,
            )
        })
        .sum::<usize>()
        + results
            .iter()
            .map(|batch| batch.unlisted.iter().sum::<usize>())
            .sum::<usize>()
}

/// What NCBI's prefetch does with the query batch `results` (`BatchPrefetch`) for the format of
/// `options`, of a report of `loc`'s subjects (`-db`'s, `reported_batch`, or `-subject`'s,
/// `report::render_queries_with`). The batch's Seq-aligns: one for each HSP that the reports show
/// (`has_seqalign`), one for each subject of an ungapped search; where `PRE_FETCH_SEQS_LIMIT`
/// turns the batch's prefetch off (`shared::prefetch_off`), it reads nothing of a subject that no
/// report reads (`asks.prefetched`). Where it reads the Seq-aligns and one has a subject row whose
/// range it cannot take (an empty one: a subject whose every HSP has length 0, as the mapper leaves
/// it; one that starts with a gap: RPSTBLASTN's Smith-Waterman redo), it throws before it loads
/// anything and writes its warning: the batch's subjects are then read as with the prefetch off.
pub(super) fn batch_prefetch(
    results: &[BatchResults],
    options: &super::args::ResolvedOptions,
    loc: super::empty_rows::SubjectLoc,
) -> BatchPrefetch {
    BatchPrefetch::of(
        results,
        options.gapped,
        options.prefetch_format(),
        batch_seq_aligns(results, options.gapped),
        loc,
    )
}

impl BatchPrefetch {
    /// [`batch_prefetch`] for the prefetch format `format` of the batch's `seq_aligns` Seq-aligns.
    fn of(
        results: &[BatchResults],
        gapped: bool,
        format: crate::algorithm::common::database::PrefetchFormat,
        seq_aligns: usize,
        loc: super::empty_rows::SubjectLoc,
    ) -> Self {
        let off = crate::algorithm::common::database::prefetch_off(format, seq_aligns);
        // A prefetch that runs reads the Seq-aligns (`PrefetchFormat::batch_prefetches`).
        let fails = !off && super::empty_rows::prefetch_reads_unranged_row(results, gapped, loc);
        BatchPrefetch {
            seq_aligns,
            format,
            off,
            fails,
        }
    }

    /// This batch's prefetch in a run of the format `format` (`-db`'s subjects): this one where it
    /// is this one's format.
    fn in_format(
        self,
        format: crate::algorithm::common::database::PrefetchFormat,
        results: &[BatchResults],
        gapped: bool,
    ) -> Self {
        if format == self.format {
            return self;
        }
        let loc = super::empty_rows::SubjectLoc::Whole;
        Self::of(results, gapped, format, self.seq_aligns, loc)
    }

    /// Whether the prefetch reads nothing of the batch's subjects, whose reports then read them
    /// one by one: it is off, or throws at an unranged row first (`fails`). A `-subject` record's
    /// lookup never throws (`ParsedSubject::of_record`), so this is how the batch's reports read
    /// the records (`report::RecordsParsed::refuse_weak_records`); `report_read` adds the
    /// database's subjects whose lookup throws on the id.
    pub(super) fn loads_one_by_one(&self) -> bool {
        self.off || self.fails
    }

    /// How the batch's reports read its subjects (`ReportedSubjects::for_batch`, for the walk of
    /// their loads and their reads' texts): one by one where the prefetch is off, throws at an
    /// unranged row before it loads anything (`fails`), or fails at a subject of `titles` whose
    /// lookup throws on the id (`ReportRead::prefetch_fails`: after the subjects that it may have
    /// loaded); the answer of `common::database::BatchPrefetch` (the one producer, of the batch
    /// alone; review 1 of line DBID pf7, M2), in the scope of the batch of `queries` (numbered
    /// `batch`, its first query in the run): a subject that it finds as a query is not looked up.
    pub(super) fn report_read(
        &self,
        titles: &super::database::BatchTitles,
        batch: usize,
        queries: &crate::algorithm::common::database::PrefetchQueries<'_>,
    ) -> crate::report::db_subject::ReportRead {
        if self.fails {
            return crate::report::db_subject::ReportRead {
                one_by_one: true,
                batch: queries.batch,
                prefetch_fails: false,
            };
        }
        crate::algorithm::common::database::BatchPrefetch::of(
            self.format,
            1,
            0,
            &[],
            |_| self.seq_aligns,
            |_| {
                crate::algorithm::common::database::BatchPrefetch::prefetch_fails_in(
                    titles
                        .parsed_subjects()
                        .map(|(ordinal, subject)| (ordinal, Some(subject))),
                    std::convert::identity,
                    queries,
                )
            },
        )
        .report_read(0, batch)
    }

    /// What NCBI's BLAST database data loader loaded for the batch, the run's record
    /// (`ReportedSubjects::note_loaded`): `common::database::batch_loads` of its Seq-aligns (every
    /// subject of its Seq-aligns where its prefetch is on, else what the first format's rows read,
    /// `rows`), and those rows where its prefetch failed before it loaded anything (`fails`, a
    /// subject row whose range it cannot take: BLASTX's ungapped HSPs of length 0, RPSTBLASTN's
    /// alignments that start with a gap; the reports then read the subjects as with the prefetch
    /// off).
    fn loads(
        &self,
        rows: crate::report::tabular::SubjectFetch,
    ) -> crate::algorithm::common::database::BatchLoads {
        if self.fails {
            crate::algorithm::common::database::BatchLoads::Read(rows)
        } else {
            crate::algorithm::common::database::batch_loads(self.format, self.seq_aligns, rows)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
// `common::database::stop_lookup_unsure`: the formatter keeps its scope after a batch in outfmt
// 5 only)
/// NCBI's scope of the query records at the prefetch of each query batch of a BLASTX run
/// (`common::database::PrefetchQueries`) with generated ids, whose reader drops each batch once it
/// is reported: the batch's records (those that the `-query_loc` range skipped included,
/// `input::shown_ids`; `query_batch::index_of_shown`), and in outfmt 5, whose scope the formatter
/// keeps, those of the batches before, which the run keeps as they are reported (`reported`)
/// against a database whose prefetch can stop (`BlastxDatabase::prefetch_can_stop`, asked at the
/// first batch reported; review 3 of line DBID loadord, M1) or where a lookup gave another
/// sequence. Under `-parse_deflines` nothing is
/// kept here: the run's scopes answer (`query_batch::QueryScopes::at_prefetch`). `of_batch`, the
/// records of one batch, would answer there only for a library call of one batch whose scopes hold
/// no ids (`QueryScopes::with_batch_scope`), which no run reaches: such a call has no database
/// (`api::batches`' `run_scopes`), and only a database search asks a prefetch's scope.
pub(super) struct BatchScopes<'a> {
    /// The run's database where its reports include outfmt 5.
    database: Option<&'a BlastxDatabase>,
    before: std::cell::RefCell<Option<crate::seqid::relation::QueryIndex>>,
    /// Whether the run keeps the records of the batches before (`reported`), asked once.
    keeps: std::cell::OnceCell<bool>,
}

/// The scope of a batch as the loads of its titles ask it (`BatchScopes::queries_of`): the run's
/// scopes, the batch's records, and under `-parse_deflines` its queries in the run's scopes.
pub(super) type BatchScope<'s> = (
    &'s BatchScopes<'s>,
    &'s [FastaRecord],
    Option<crate::seqid::relation::FindsAtPrefetch<'s>>,
);

impl<'a> BatchScopes<'a> {
    /// The scopes of a run whose reports include outfmt 5 (`xml`) against `database` (none with
    /// `-subject`).
    pub(super) fn new(xml: bool, database: Option<&'a BlastxDatabase>) -> Self {
        Self {
            database: database.filter(|database| xml && database.parsed_seqids()),
            before: Default::default(),
            keeps: Default::default(),
        }
    }

    /// The scope at the prefetch of the batch of the records `queries`.
    pub(super) fn of_batch(&self, queries: &[FastaRecord]) -> crate::seqid::relation::QueryIndex {
        let mut scope = Self::batch_alone(queries);
        if let Some(before) = self.before.borrow().as_ref() {
            scope.extend(before);
        }
        scope
    }

    /// The records `queries` alone.
    fn batch_alone(queries: &[FastaRecord]) -> crate::seqid::relation::QueryIndex {
        crate::blastinput::query_batch::index_of_shown(super::input::shown_ids(queries))
    }

    /// The scope of the batch of the records `queries`, the run's queries from `first` on, for the
    /// loads of its titles (`batch_titles`, beside `asks`); `run`: the run's scopes, the batch
    /// among them.
    pub(super) fn at_loads<'s>(
        &'s self,
        asks: ReportedAsks,
        queries: &'s [FastaRecord],
        run: &'s Option<crate::blastinput::query_batch::QueryScopes>,
        first: usize,
    ) -> (ReportedAsks, Option<BatchScope<'s>>) {
        let finds = run.as_ref().and_then(|scopes| scopes.at_prefetch(first));
        (asks, Some((self, queries, finds)))
    }

    /// The scope of the batch of the records `queries` as its loads ask it: under
    /// `-parse_deflines` what the run's scopes hold (`finds`, `QueryScopes::at_prefetch`), else
    /// [`BatchScopes::of_batch`], whose batches before are not copied.
    fn queries_of<'q>(
        &'q self,
        queries: &[FastaRecord],
        finds: Option<crate::seqid::relation::FindsAtPrefetch<'q>>,
    ) -> crate::blastinput::query_batch::ScopeQueries<'q> {
        use crate::blastinput::query_batch::ScopeQueries;
        if let Some(finds) = finds {
            return ScopeQueries::of_finds(finds);
        }
        let before = std::cell::Ref::filter_map(self.before.borrow(), Option::as_ref).ok();
        ScopeQueries::of_batch(Self::batch_alone(queries)).and(before)
    }

    /// Whether NCBI's scope holds the records `queries` by their own ids (`-parse_deflines`;
    /// `query_batch::index_of_shown`'s test, of the first record).
    fn named(queries: &[FastaRecord]) -> bool {
        queries
            .first()
            .is_some_and(|record| record.believed().is_some())
    }

    /// The batch of the records `queries` was reported: in outfmt 5 its generated ids stay in the
    /// scope of the batches after it, where a prefetch of the run can stop or the loads of its
    /// batches ask the scope (`common::database::LoadScope`). The run's scopes keep the ids of
    /// `-parse_deflines`.
    pub(super) fn reported(&self, queries: &[FastaRecord]) {
        let Some(database) = self.database else {
            return;
        };
        if Self::named(queries)
            || !database.db.other_given()
                && !*self.keeps.get_or_init(|| database.prefetch_can_stop())
        {
            return;
        }
        let batch = Self::batch_alone(queries);
        let mut before = self.before.borrow_mut();
        let before = before.get_or_insert_with(Default::default);
        before.extend(&batch);
        before.settle();
    }
}

/// The reported sequences of the query batch `results` of a `-db` search, with its hit lists
/// renamed to ranks (`ReportedSubjects::for_batch`, `asks`), from their titles (`titles`,
/// `batch_titles`; `None`: no sequence could be read), and what NCBI does before the reports of a
/// batch, for the format of `options`: its prefetch and the values of a custom tabular field
/// list. NCBI's reader error stops the run at this batch, with no epilog. A run that holds its
/// document drops it on a refusal from here (`blast_xml::drops_held_document`: of the XML2
/// document, of a subject with parsed Seq-ids, or of the taxonomy database). The stop of the
/// batch's prefetch asks the batch's queries (its scope `batch_scope`, `BatchScopes`, or under
/// `-parse_deflines` the run's scopes, `QueryScopes::at_prefetch`; its error names query 0: each
/// batch's reports are written before the next is searched, `reported_error`; its number in the
/// run's record is the walk's, `BatchPrefetch::report_read`, RG-D pf-batch D3); a batch whose
/// prefetch does not stop is recorded in the run (`ReportedSubjects::note_loaded`), without the
/// loads of an outfmt 5 report that NCBI's XML stream cuts before its hits (`queries`, the reader
/// batch's records: `XmlCuts`), as the loads of the batch numbered `queries_before` (the queries
/// of the run before it), in whose scope its reports read (`ReportedSubjects::for_batch`); with
/// outfmt 5 the run's queries number `run_queries` where the caller has counted them (the check of
/// line RG item X7-1).
/// Whether NCBI's XML stream cuts the outfmt 5 report of the query `query` of the reader batch
/// `queries` before its hits (`names::iteration_cut_before_hits` of the record that the report
/// shows, `query_batch::xml_shown_of` in the run's scopes `query_scopes`): such a report loads
/// nothing (`common::database::XmlCuts`).
fn xml_report_cut(
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    queries: &[FastaRecord],
    query: usize,
) -> bool {
    let shown = crate::blastinput::query_batch::xml_shown_of(query_scopes, query);
    queries.get(shown).is_some_and(|record| {
        crate::report::blast_xml::names::iteration_cut_before_hits(
            record.internal_id.as_bytes(),
            record.warning_id(),
            record.believed(),
            record.seq_loc_believed(),
            &record.title,
            false,
            None,
        )
    })
}

pub(super) fn reported_batch<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
    database: &BlastxDatabase,
    search_subjects: Subjects<'_>,
    titles: Option<super::database::BatchTitles>,
    (options, formats, refusals): (
        &super::args::ResolvedOptions,
        &[super::report::FoundFormat],
        &mut R,
    ),
    asks: ReportedAsks,
    results: &mut [BatchResults],
    (queries, queries_before, run_queries): (&[FastaRecord], usize, Option<usize>),
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    batch_scope: &dyn Fn() -> crate::seqid::relation::QueryIndex,
    prefetch_posts: &mut dyn Write,
) -> Result<ReportedSubjects> {
    use super::x_timing::Run as XRun;
    let Some(titles) = titles else {
        return Ok(ReportedSubjects::default());
    };
    let prefetch = batch_prefetch(results, options, super::empty_rows::SubjectLoc::Whole);
    // The prefetch reads nothing where it is off or throws at an unranged row first.
    let unfetched = prefetch.loads_one_by_one();
    // The prefetch whose loads the batch's walk and the run's record take (`ReportedAsks::loads`:
    // of several formats, one whose reports read the subjects); the texts on standard error below
    // are the first format's (`options`). Where the first prefetches (`prefetches`), the two are
    // alike: a format reads by the other answer only where it prefetches nothing.
    let loads_format = asks.loads.unwrap_or_else(|| LoadsFormat::of(options));
    let loads_prefetch = prefetch.in_format(loads_format.prefetch, results, options.gapped);
    // Outfmt 5 keeps one scope over the run's batches, another format one for each.
    let throw = asks.throw.over_batches(
        queries_before > 0 || run_queries != Some(queries.len()),
        asks.scopes_apart,
    );
    let prefetch_queries = &crate::algorithm::common::database::PrefetchQueries::new(
        0,
        Some(queries_before),
        batch_scope,
    )
    .shown_by(query_scopes.and_then(|scopes| scopes.at_prefetch()));
    // A later format's prefetch that stops its run alone here (`ReportedAsks::later`).
    if let Some(later) = asks.later {
        let later = prefetch.in_format(later, results, options.gapped);
        if !later.loads_one_by_one() {
            titles.refuse_later_stop(database, results, options.gapped, prefetch_queries)?;
        }
    }
    let read = loads_prefetch.report_read(&titles, queries_before, prefetch_queries);
    let x_t = super::x_timing::lap();
    let reported = ReportedSubjects::for_batch(
        database,
        search_subjects,
        results,
        titles,
        options.gapped,
        asks.tabular,
        asks.tabular_reads,
        asks.pairwise.is_some(),
        asks.structured,
        asks.taxids,
        asks.joined,
        asks.taxonomy,
        asks.words,
        asks.prefetched && !loads_prefetch.loads_one_by_one(),
        read,
        (options.shown_lists(), asks.every_list),
        (
            throw,
            // The pairwise report reads the subjects that it shows as its writer reads them.
            asks.pairwise,
        ),
        asks.holder_tables,
        prefetch_queries,
    );
    super::x_timing::run(XRun::Titles, x_t);
    let mut reported = reported.map_err(reported_error)?;
    // `-db_soft_mask` and `-db_hard_mask`: the rows of outfmt 0 to 4 show the stored masks in
    // lower case (`ReportedSubjects::shown_db_masks`).
    if let Some(mask) = options.db_mask.as_ref().filter(|_| asks.pairwise.is_some()) {
        reported.read_db_masks(database, mask.id)?;
    }
    // The check of line RG item X7: under `-parse_deflines` the run's scopes; else the generated
    // ids of the reader batch's records, in outfmt 5, whose scope the formatter keeps, those of
    // the run's queries (`run_queries`: the batches before and after this one, which the reader
    // has not read yet; every `Query_N` where the caller has not counted them). A generated id's
    // refusal is held until after the batch's prefetch (`BatchQueries::held`). Only for a batch
    // that reports a sequence with parsed Seq-ids (`ReportedSubjects::parsed`). Each format of
    // the run (`formats`, 1:1 with `refusals`) is judged as its command line alone
    // (`query_bioseq::per_format`, line RG item X7-2h): a library call's formats are not those of
    // the search's options alone.
    let found_refusal = if reported.parsed().is_empty() {
        None
    } else {
        let first = query_scopes.map_or(queries_before, |scopes| scopes.first());
        let record = |query: usize| query_record_ref(queries.get(query.checked_sub(first)?)?);
        let read_skipped = |span_first: usize, read: std::ops::Range<usize>| {
            batch_skipped((span_first == first, read), queries)
        };
        let skipped = crate::report::query_bioseq::SkippedOf {
            end: batch_input_len(queries),
            read: &read_skipped,
        };
        let writers = super::report::found_writers(formats);
        let known = first..match query_scopes {
            Some(scopes) if scopes.run().span_of(first).end != usize::MAX => first + queries.len(),
            _ => usize::MAX,
        };
        // The batch's generated ids as its prefetch makes them (`BatchScopes::of_batch`, one
        // producer). The later batches' generated ids where a format of the call keeps the run's
        // scope (outfmt 5), as BLASTN's and TBLASTN's scope of the call's formats; a walk of the
        // formats that keep one batch's does not find them (`query_bioseq::check`, review RV2H-1
        // F1).
        let queries = crate::blastinput::query_batch::BatchQueries::of(
            query_scopes.map(|scopes| scopes.run()),
            batch_scope,
            writers
                .keeps_run_scope()
                .then(|| 1..run_queries.map_or(usize::MAX, |queries| queries + 1)),
            queries_before..queries_before + queries.len(),
        );
        // The walk of the formats `writers` (all of the run's, or one alone, `per_format`).
        let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                    _: crate::report::query_bioseq::FormatWalk|
         -> Result<()> {
            let run = crate::report::query_bioseq::SeenRun {
                placements: crate::report::query_bioseq::NO_PLACEMENTS,
                can_show: !database.loads_write_texts(),
                known: known.clone(),
                record: &record,
                skipped: Some(skipped),
                protein: false,
                writers: Some(writers),
                shown: Default::default(),
                taxdb: database.taxdb_found(),
                // Its walk loads a found sequence, of which NCBI loads nothing: LOSAT's refusal
                // stays where that load writes a text (`check`, line RG item X7-3).
                loads_found: true,
                load_texts: database.loads_write_texts(),
                // A nucleotide query is never compared with the protein sequence.
                found: crate::report::query_bioseq::NOT_COMPARED,
                other_batches: None,
            };
            reported.refuse_ids_of_queries(
                results,
                options.gapped,
                (options.shown_lists(), asks.every_list),
                (first, &queries),
                &run,
                options.app.name(),
            )
        };
        // A refusal of the call is held as the union's was; a format that fails alone
        // (`FailsAlone`) is dropped at once. A call whose formats have then all failed alone at a
        // `-parse_deflines` check ends here, before the batch's prefetch (`BatchQueries::held`).
        let checked = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
        queries.held(checked, &*refusals)?
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:286-291
    // Before the reports of a batch NCBI fetches every subject that the batch
    // reports, and with `taxdb.bti` on the search path the taxonomy database
    // writes its messages there (`ReportedSubjects::batch_prefetch`: the
    // texts of opening it at the run's first lookup, a volume's lookup of a
    // taxid once per run): after the reader's messages of the reader batch,
    // which every batch loop writes before it calls this, and before the
    // warnings of its first query (`report::render_queries`). Outfmt 0 to 7 and
    // 13 to 18, and with `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 and 12
    // (`database::prefetches_subjects`). Without `taxdb.bti` nothing is read. A
    // refusal comes after the reports of the batches before, as the refusals
    // of the batch's titles above (line DBID, DECISIONS 9 (9)); a refusal of
    // the taxonomy database (`TaxonomyRefusal`) drops what an outfmt 5 run
    // holds, and the run holds where one could come
    // (`BlastxDatabase::later_batch_may_refuse`), as XML2's does.
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-725
    // Outfmt 10 and 20 read the subjects as 6 and 7 do; the rows' own
    // lookups of the taxonomy names come with the rows (`tabular`).
    let prefetch_format = options.prefetch_format();
    let mut reported = reported;
    if prefetch.fails {
        prefetch_posts.write_all(&database.prefetch_warning(options.app_name()))?;
    }
    // Where the prefetch fails at a subject with parsed Seq-ids, NCBI writes its warning after
    // the taxonomy texts (`ReportedSubjects::batch_prefetch`), with or without `taxdb.bti`.
    let taxdb_found = database.taxdb_found();
    let prefetches =
        prefetches_subjects(Some(prefetch_format)) && (taxdb_found || database.parsed_seqids());
    if prefetches && !unfetched {
        // A lookup that fails on a file stops the run here, after the reports of the batches
        // before and this batch's reader messages (`shared::batch_prefetch`).
        let messages = reported
            .batch_prefetch(
                database,
                results,
                options.gapped,
                &prefetch_queries
                    .where_reports_unchanged_by_load_throws(!asks.changed_by_load_throws),
            )
            .map_err(reported_error)?;
        messages.write(prefetch_posts, None)?;
    }
    // The held refusal of a sequence found by a generated id (above), after the prefetch's error
    // or refusal and its posts, before the batch's reports and their reads.
    if let Some(refusal) = found_refusal {
        return Err(refusal);
    }
    if prefetches {
        // Where the batch's reports load the subjects one by one (`read`, the one answer: the
        // prefetch is off, or failed, after its posts above; review 1 of line DBID pf7, H1), each
        // query's report fetches the subjects it shows, after the query's own warnings
        // (`ReportedSubjects::fetch_by_query`), where the format's rows read their Bioseqs
        // (`TabularSpec::subject_fetch`): the texts of the reads of the loads that a failed
        // prefetch did not make. Without `taxdb.bti` the reports' fetches look nothing up nor,
        // but where a lookup reads a UTF8String header (`load_read_texts`), post a warning.
        if read.one_by_one && (taxdb_found || database.db.scope_utf8_seen()) {
            let rows = options
                .tabular
                .map_or(crate::report::tabular::SubjectFetch::Every, |spec| {
                    spec.subject_fetch(crate::blastinput::app::Program::Blastx)
                });
            // The writers of outfmt 0 (description lines and alignment headings), 5 (`Hit`s), the
            // tabular rows and the organism report write the texts where they read each subject
            // (`ReportFormat::places_subject_reads`).
            use crate::blastinput::app::ReportFormat;
            let first_report = ReportFormat::from_number(i32::from(options.outfmt));
            let places = first_report.is_some_and(ReportFormat::places_subject_reads);
            // A field list with a plural name and the organism report look every taxid up, taxid
            // 0 too, and the XML2 and JSON `Hit`s each taxid that is not 0: the first such row,
            // report line or `Hit` opens the taxonomy database after its read
            // (`common::database::RowLookups`).
            let row_lookups = crate::algorithm::common::database::RowLookups::of_first_format(
                first_report,
                options
                    .tabular
                    .is_some_and(|spec| spec.looks_up_every_taxid()),
            );
            // The pairwise report (outfmt 0 to 4) reads the subjects that it shows as its writer
            // reads them.
            let pairwise = options.pairwise_reading();
            let joins_copies = first_report.is_some_and(ReportFormat::joins_adjacent_copies);
            let ends_on_throw = throw.ends_on_throw();
            reported.fetch_by_query(
                database,
                results,
                options.gapped,
                (rows, prefetch_format),
                places,
                row_lookups,
                pairwise,
                (
                    options.shown_lists(),
                    options.outfmt == 18,
                    joins_copies,
                    ends_on_throw,
                ),
            )?;
            if options.outfmt == 5 {
                prefetch_posts.write_all(&reported.take_query_fetches())?;
            }
        }
    }
    // The XML2 and JSON formats: the taxonomy of the `Hit`s, after the batch's prefetch or its
    // reports' reads (`ReportedSubjects::read_taxonomy`).
    reported.read_taxonomy(database)?;
    // The batch's prefetch (or its reports' reads one by one) did not stop: the run's record of
    // what NCBI's data loader loaded for it, for a later batch's stop
    // (`ReportedSubjects::note_loaded`, `BatchPrefetch::loads`): the subjects of its Seq-aligns
    // where its prefetch read them, else those that the rows of the call's formats read
    // (`LoadsFormat`), of the reports that NCBI writes (outfmt 5: not one that its XML stream cuts
    // before its hits, which loads nothing; `XmlCuts`, review 6 of line DBID loadord, H2).
    let loads = loads_prefetch.loads(loads_format.rows);
    let xml_cut = |query: usize| xml_report_cut(query_scopes, queries, query);
    reported.note_loaded(
        (database, queries_before),
        results,
        options.gapped,
        loads,
        crate::algorithm::common::database::XmlCuts::of(loads_format.xml, &xml_cut),
    );
    // The values of a custom tabular field list that reads more of the
    // definition lines than the default report (`sall*`) or the taxonomy
    // (`staxid`, `staxids`, the names), read before the batch's first byte so
    // that their refusals come before it, after the prefetch (which opens the
    // taxonomy database first, as NCBI's does).
    if let Some(spec) = options.tabular {
        reported.read_tabular(database, spec, results, options.gapped)?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259
    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:191
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    database.reset_scope();
    Ok(reported)
}

/// The error of a batch whose search fails after its reads of header records (`ErrorAfterBatchReports`
/// with `utf8`: BLASTX's Smith-Waterman redo that fails the batch after fetches that read a
/// UTF8String where a VisibleString is expected, `kappa_batch::sw_failed_after`): NCBI's warning
/// of that read is written to `diagnostics`, where the run has not posted it, else for the BLAST
/// archive alone (`Utf8Read::run_post`, which `archive`'s handle saves), after the batch's reader
/// messages and request posts, before the error, which is returned. Any other error as it is.
fn failed_batch_reads(
    error: anyhow::Error,
    options: &super::args::ResolvedOptions,
    subjects: Subjects<'_>,
    diagnostics: &mut dyn Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<anyhow::Error> {
    let failure = match error.downcast::<ErrorAfterBatchReports>() {
        Ok(failure) if failure.utf8.is_some() => failure,
        Ok(failure) => return Ok(failure.into()),
        Err(error) => return Ok(error),
    };
    // The post's prefix is the running application's (`app_name`: BLASTX's own run names its
    // program, RPSTBLASTN's too). BLASTX writes its archive without calling the prefetch
    // (`PrefetchFormat::reads_at`).
    if let (Some(read), Some(db)) = (&failure.utf8, subjects.seqdb()) {
        if let Some(posts) = read.run_post(db, Some(options.app_name()), false) {
            posts.write(diagnostics, archive)?;
        }
    }
    Ok(failure.error)
}

/// Whether an error of a search ends the run as it is: LOSAT's refusal, not an error of NCBI's
/// engine, an error that has NCBI's report already (the exception of a query split size that
/// NCBI cannot convert, `split::split_sizes`), or an error of a query batch's search after the
/// reports of the batches before (`app::ErrorAfterBatchReports`: the failed or endless
/// Smith-Waterman redo of `-use_sw_tback`, `kappa`), which `search_error_held` unwraps. The one
/// list of both callers (`database_search_error`, `local::search_records`).
pub(super) fn search_error_as_is(error: &anyhow::Error) -> bool {
    error.is::<super::parameters::SearchSpaceOverflow>()
        || error.is::<super::split::QuerySplitRefusal>()
        || error.is::<crate::algorithm::common::database::FetchRefusal>()
        || error.is::<super::database::LongSubjectRefusal>()
        || error.is::<crate::algorithm::common::hard_chunk_scan::ShortChunkSeedRefusal>()
        || error.is::<NativeError>()
        || error.is::<ErrorAfterBatchReports>()
}

/// An error that ends the run as it is (`search_error_as_is`) as the run reports it: the error
/// that an `app::ErrorAfterBatchReports` holds (NCBI's engine error `Traceback failed`, exit
/// status 3, or LOSAT's refusal), any other as it is. The flow writes the reports of the
/// batches before when it meets the batch's error, so the marker has done its work here.
pub(super) fn search_error_held(error: anyhow::Error) -> anyhow::Error {
    ErrorAfterBatchReports::held(error)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:226-227
/// The error of the search of a query batch as a `-db` run reports it, and a `-subject` run
/// (no `x_stream`, nothing `unreadable`).
pub(super) fn database_search_error(
    error: anyhow::Error,
    x_stream: Option<&super::x_db_stream::XStreamDb<'_>>,
    unreadable: &std::cell::RefCell<Option<anyhow::Error>>,
) -> anyhow::Error {
    // An error the search raised after the point where a database refused before the search
    // fails it: the database's first error comes before it (`search::search_core`).
    let error = match error.downcast::<super::x_db_stream::XPastHead>() {
        Ok(super::x_db_stream::XPastHead(error)) => {
            if let Some(stream) = x_stream.filter(|stream| !stream.x_checked()) {
                if let Some(first) = stream.x_first_error() {
                    return batch_read_error(first);
                }
            }
            error
        }
        Err(error) => error,
    };
    if search_error_as_is(&error) {
        return search_error_held(error);
    }
    if error.is::<UnreadableSubjects>() {
        let kept = unreadable
            .borrow_mut()
            .take()
            .expect("the database's error, raised once");
        return batch_read_error(kept);
    }
    // A read or a check of the database that failed during the search, reported as the
    // check's error while the reads have not checked every sequence (the first sequence in
    // ordinal order that fails, whichever the search's threads read first; the search's own
    // where the check finds none), and as its own after that (a file changed during the run).
    match error.downcast::<super::x_db_stream::XReadError>() {
        Ok(super::x_db_stream::XReadError(kept)) => batch_read_error(match x_stream {
            Some(stream) if !stream.x_checked() => stream.x_first_error().unwrap_or(kept),
            _ => kept,
        }),
        Err(error) => engine(error),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-175
/// NCBI's error of the options that `BlastxArgs::resolve` defers (`SemanticOptionsError`).
/// Exception (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`, exception 12): uses `USER_MANUAL_FOOTER`.
/// The message of a `SemanticOptionsError` keeps its bytes (probe R9 of line LIB-B).
pub(super) fn options_error(error: anyhow::Error) -> anyhow::Error {
    match error.downcast_ref::<super::args::SemanticOptionsError>() {
        Some(semantic) => crate::blastinput::app::options_error_bytes(&semantic.0),
        None => crate::blastinput::app::options_error(&error.to_string()),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-789
/// The warning of each `-subject` record without letters, as every program writes it
/// (`input_files::write_empty_subject_warnings_of`: the id, then the title's bytes as read).
pub(super) fn write_empty_subject_warnings(
    subjects: &[FastaRecord],
    app: &str,
    stderr: &mut dyn Write,
) -> Result<()> {
    crate::blastinput::input_files::write_empty_subject_warnings_of(
        subjects.iter().map(|s| (s.names(), s.sequence.len())),
        app,
        stderr,
    )?;
    Ok(())
}

/// A reader of a run's query batches (`run_query_batches`): it delivers each reader batch and
/// writes the bytes of each reader warning, in the reader's order, and keeps no record (the search
/// holds the batches it searches). The command line reads the query file
/// (`input_source::QueryStream::read_batches`); LOSAT Web's `run_local` delivers the records its host registered.
pub(crate) type QueryBatchReader<'r> = dyn FnMut(
        &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
        &mut dyn FnMut(&[u8]) -> Result<()>,
    ) -> Result<()>
    + 'r;

/// The render of a query batch's reports (`run_query_batches`): the diagnostics, the batch's
/// records, its results, the number of queries reported before it, and the run's pool where no
/// search runs on it while the batch is written (its threads are free to format the batch's
/// reports, `x_pairwise_par::write`), else `None`.
pub(crate) type BatchRender<'r> = dyn FnMut(
        &mut dyn Write,
        &[FastaRecord],
        &mut Vec<BatchResults>,
        usize,
        Option<&crate::utils::threading::SearchPool<'_>>,
    ) -> Result<()>
    + 'r;

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:261-264 (cited at `run_inner`'s
// `take`: the batch's query factory, then its request, before its search)
/// The add of the reader batch `queries` (its first query `queries_before` of the run) to the
/// scopes of the queries (`query_scopes`), where the loop takes the batch: once per batch
/// (`taken`: the batch added last; the loop takes a batch's units one by one, and the reader's
/// delivery adds each batch before the loop takes it, `BatchTake::deliver_views`, RPSTBLASTN's
/// window after the batches read behind it), after the batch's reader messages and the reports of
/// the batches before, before the batch's request and search. LOSAT's
/// refusal of two queries of one scope with one id stops the run there, in the one form of every
/// program (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20): with
/// `-export_search_strategy` (`export`) the refusal, before the batch's request, but for a batch
/// whose repeats LOSAT views (`ScopeRefusal::repeats`: NCBI's set-up of it fails, `SetUpStop`,
/// which the delivery raises after the batch's request); else NCBI's error of
/// the set-up of the batch's records that NCBI's set-up reads with their own letters
/// (`reader_batch::set_up_error`, as `search_error` makes the search's), else the batch's search
/// where that set-up passes and the run's XML failure for its matrix name takes the refusal
/// (`ScopeRefusal::xml_takes`), else the refusal.
/// RPSTBLASTN's set-up reads its database's files first: refused. (Round 4 added the batch after
/// its search, and wrote its request.) The reader's batches are NCBI's (`input_source::BatchCutter::add`
/// counts as `query_batch::BatchCount`; line WQA D10 round 6, 2026-11-20). `-subject` under
/// `-parse_deflines` (`subject_finds`): the batch's finds of the records, whose found records that
/// `-query_loc` skipped the run's reading again of its query input reads (`earlier`,
/// `SubjectRecords::resolve`).
#[allow(clippy::too_many_arguments)]
pub(super) fn add_batch_scope(
    query_scopes: &std::cell::RefCell<Option<crate::blastinput::query_batch::QueryScopes>>,
    taken: &std::cell::Cell<Option<usize>>,
    queries: &[FastaRecord],
    (queries_before, input_before): (usize, usize),
    export: bool,
    options: &super::args::ResolvedOptions,
    subjects: Subjects<'_>,
    search_error: &dyn Fn(anyhow::Error) -> anyhow::Error,
    (subject_finds, earlier): (
        Option<&SubjectFinding<'_>>,
        Option<&EarlierRecords<'_, super::held_record::HeldRecord>>,
    ),
) -> Result<Option<SetUpStop>> {
    use crate::blastinput::query_batch::ScopeRefusal;
    if taken.get().is_some_and(|added| added >= queries_before) {
        return Ok(None);
    }
    taken.set(Some(queries_before));
    let mut borrowed = query_scopes.borrow_mut();
    let Some(scopes) = borrowed.as_mut() else {
        return Ok(None);
    };
    // Every record read, those that the range skipped among them (`input::scope_records`).
    let ordered = super::input::scope_records(queries);
    let mut added = scopes.add_batch_records(
        ordered
            .iter()
            .map(|&(believed, length, place)| (believed, length, place.kept().is_some())),
        queries_before,
        (earlier.map(super::held_record::given_queries).as_ref())
            .map(|given| given as &crate::blastinput::query_batch::EarlierIds<'_>),
    );
    // `-subject`: the batch's finds of the records (line RG-XT item X7-6), whose refusal comes
    // before the batch's own, as the read of the query stopped before its batch.
    if let Some(finding) = subject_finds {
        let finds = finding.records.resolve(
            finding.ids,
            scopes,
            (queries, &ordered),
            (queries_before, input_before),
            &mut *finding.refusals.borrow_mut(),
            earlier,
        )?;
        if !finds.finds().is_empty() {
            finding.batches.borrow_mut().push((queries_before, finds));
        }
        let refusals = &mut *finding.refusals.borrow_mut();
        added = finding.records.refuse_shown(added, refusals)?;
    }
    drop(borrowed);
    let Err(refusal) = added else {
        return Ok(None);
    };
    // BLASTX's and RPSTBLASTN's searches follow every repeat of a batch that NCBI sets up
    // (`query_batch::QueryScopes::add_batch_records`), so a refusal with repeats is one whose
    // set-up NCBI fails after the batch's request (and after RPSTBLASTN's batch DB open, whose
    // alias id-list posts come before setup failure with or without `-export_search_strategy`),
    // whose error `refused_batch_error` gives also with `export` (`ScopeRefusal::viewed_failure`).
    let viewed = ScopeRefusal::of(&refusal)
        .and_then(ScopeRefusal::repeats)
        .filter(|_| export || options.rpstblastn.is_some())
        .map(<[_]>::to_vec);
    let error = match refused_batch_set_up(
        refusal,
        export,
        &ordered,
        queries,
        options,
        subjects,
        search_error,
    ) {
        Ok(()) => return Ok(None),
        Err(error) => error,
    };
    match viewed {
        Some(repeats) if ScopeRefusal::of(&error).is_none() => {
            Ok(Some(SetUpStop { error, repeats }))
        }
        _ => Err(error),
    }
}

/// NCBI's error of a batch whose set-up fails with `-export_search_strategy`, where LOSAT views
/// the batch's repeats (`query_batch::ScopeRefusal::repeats`): NCBI writes the batch's request,
/// which holds them as its scope finds them, before the set-up fails. The delivery of the batch
/// (`BatchTake::deliver_views`) gives the loop their views, whose take writes the request and
/// then raises `error` (`batch_views::Delivered::setup_error`).
pub(super) struct SetUpStop {
    pub(super) error: anyhow::Error,
    pub(super) repeats: Vec<(usize, crate::blastinput::query_batch::RepeatQuery)>,
}

/// A record of a reader batch as NCBI's reader read it (`input::scope_records`): its Seq-ids, the
/// letters of the whole record and its place in the batch's records.
pub(super) type ScopeRecord<'r> = (
    Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
    usize,
    super::input::ScopePlace<'r>,
);

/// The queries that `SubjectRecords::note_related` noted.
#[derive(Default)]
struct RelatedQueries {
    /// By input record, ascending.
    queries: Vec<(
        usize,
        std::sync::Arc<crate::blastinput::fasta_reader::believed::BelievedIds>,
    )>,
    /// The input records of the batches noted: the next batch's first.
    end: usize,
}

impl RelatedQueries {
    /// The Seq-ids of the input record `item`, where it was noted.
    fn get(&self, item: usize) -> Option<&crate::blastinput::fasta_reader::believed::BelievedIds> {
        let at = (self.queries)
            .binary_search_by_key(&item, |&(at, _)| at)
            .ok()?;
        Some(&self.queries[at].1)
    }
}

/// The `-subject` records of a run under `-parse_deflines`, as the finds of NCBI's scope of each
/// batch's queries read them (line RG-XT item X7-6, `query_batch::SubjectFinds`): resolved where
/// the loop takes the batch (`add_batch_scope`, before its search) and where the read before the
/// search reads it (`blast_xml::scan_queries`, in its copy of the ids), so that both stop at the
/// batch whose find the run refuses, before the batch's other refusals, as the read of such a query
/// stopped. The records' Seq-ids are parsed at the first batch whose read added a record that the
/// scope finds as another (`IdScope::differs`): an ordinary run parses nothing here.
pub(super) struct SubjectRecords<'a> {
    records: &'a [FastaRecord],
    show_gis: bool,
    parsed:
        std::cell::OnceCell<Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>>>,
    /// The formats of the run: the command line's one, every format of a library call (R-c F1 of
    /// #1991: a format that writes no find must not let another write the record as itself).
    formats: &'a [super::report::FoundFormat],
    /// The run's reports of every format (`report::subject_found_writers`), made where a read
    /// first finds a record as a query with other contents (`IdScope::differs`).
    writers: std::cell::OnceCell<crate::report::query_bioseq::FoundWriters<'static>>,
    program: &'static str,
    /// The finds of the run's first batch whose found query's Bioseq the `-subject` archive writes
    /// in the record's place (`SubjectFinds::archived`) and the input records that hold those
    /// queries (by number ascending), kept where that batch's finds are resolved (line RG-XT item
    /// X7-6c): every batch's archive lists them (`archived_queries`; NCBI probe P4 of the item).
    /// Unset in a run without such a find.
    archived: std::cell::OnceCell<(Vec<(u32, usize)>, Vec<(usize, FastaRecord)>)>,
    /// The Seq-ids of the queries read that the scope finds a record for, or the record finds
    /// (`note_related`), which a later batch no longer holds.
    related: std::cell::RefCell<RelatedQueries>,
    /// The run's first reports of the records (`note_reports`), in the batches' order, and the
    /// ids that they looked up once the records' are parsed.
    lookups: std::cell::RefCell<(
        crate::report::query_bioseq::RecordLookups,
        crate::report::query_bioseq::FirstReports,
    )>,
}

impl<'a> SubjectRecords<'a> {
    /// The records `records` of the run of `program` (its refusals' name) and of the formats
    /// `formats` (`show_gis`: `-show_gis`, as the reports parse them, `report::RecordsParsed`).
    pub(super) fn new(
        records: &'a [FastaRecord],
        formats: &'a [super::report::FoundFormat],
        program: &'static str,
        show_gis: bool,
    ) -> Self {
        Self {
            records,
            show_gis,
            parsed: std::cell::OnceCell::new(),
            formats,
            writers: std::cell::OnceCell::new(),
            program,
            archived: std::cell::OnceCell::new(),
            related: Default::default(),
            lookups: Default::default(),
        }
    }

    /// Notes the queries of the batch `ordered` (its input records from `input_before`) that a
    /// `-subject` record's id can find in the scope (`IdScope::collision` not `None`, as BLASTN's
    /// `TakenFindRecords`), once a read met one: a later batch's query that repeats one's ids is
    /// told by them from a query of its own (`SubjectFinds::resolve`). The ids are shared with the
    /// record (`queries`, the batch's searched ones). A batch that the read before the search noted
    /// is passed over by the search.
    fn note_related(
        &self,
        ids: &crate::seqid::id_scope::IdScope,
        (ordered, queries): (&[ScopeRecord<'_>], &[FastaRecord]),
        input_before: usize,
    ) {
        use super::input::ScopePlace;
        let shared = |place: ScopePlace<'_>| match place {
            ScopePlace::Kept(at) => queries.get(at)?.source.as_ref()?.believed.clone(),
            ScopePlace::Skipped(skipped) => skipped.believed.clone(),
        };
        let mut related = self.related.borrow_mut();
        if input_before < related.end {
            return;
        }
        for (at, &(believed, _, place)) in ordered.iter().enumerate() {
            let found = believed.filter(|believed| {
                !matches!(
                    ids.collision(&believed.ids, "query"),
                    crate::seqid::id_scope::Collision::None
                )
            });
            if let Some(believed) = found.and_then(|_| shared(place)) {
                related.queries.push((input_before + at, believed));
            }
        }
        related.end = input_before + ordered.len();
    }

    /// Notes the records that the batch `results` reports (its queries the run's searched ones
    /// from `first`; `gapped`), for the finds of the later batches: NCBI's scope keeps what a
    /// record's first report resolved its Seq-align id to (`query_bioseq::FirstReports`). They go
    /// into the notes of the batch, `seen`, with those of the batches before. No description line
    /// writes a found query's title.
    fn note_reports(
        &self,
        seen: &mut crate::report::query_bioseq::FoundShown,
        results: &[BatchResults],
        first: usize,
        gapped: bool,
    ) {
        let (lookups, by_id) = &mut *self.lookups.borrow_mut();
        let reported = results.iter().flat_map(|batch| {
            let queries = batch.queries.iter().enumerate();
            queries.flat_map(move |(qidx, lists)| {
                let shown = lists
                    .iter()
                    .filter(move |list| super::report::reported(list, gapped));
                shown.filter_map(move |list| {
                    let query = first + batch.query_ordinal + qidx;
                    let looked = crate::report::query_bioseq::Looked::NONE;
                    Some((query, u32::try_from(list.oid).ok()?, looked))
                })
            })
        });
        seen.with_first_reports(std::mem::take(by_id));
        // No report of BLASTX writes what a display id finds.
        let displays = false;
        lookups.note(
            seen,
            self.parsed.get().map(Vec::as_slice),
            reported,
            displays,
        );
    }

    /// Takes the run's first reports back from the notes of a checked batch (`note_reports`).
    fn keep_reports(&self, seen: &mut crate::report::query_bioseq::FoundShown) {
        self.lookups.borrow_mut().1 = seen.take_first_reports();
    }

    /// The found queries whose Bioseqs every batch's `-subject` archive writes in their records'
    /// places (`RunRequests::with_found`): the first batch's, kept where its finds were resolved
    /// (`resolve`); none in a run without such a find.
    pub(super) fn archived_queries(
        &self,
    ) -> crate::report::archive::requests::FoundQueries<'_, FastaRecord> {
        use crate::report::archive::requests::{FoundQueries, FoundRecords};
        self.archived
            .get()
            .map_or_else(FoundQueries::default, |(archived, records)| FoundQueries {
                archived,
                records: FoundRecords::Kept(records),
            })
    }

    /// The result `added` of a batch's add to the scopes, but LOSAT's refusal of a batch that brings
    /// ids which NCBI shows another way into a run that wrote a find of several queries
    /// (`query_batch::ShownRefusal`), which each format that it is of takes as its command line alone
    /// (`query_bioseq::refuse_shown_batch`; `refusals` as [`Self::resolve`]'s): `Err` where it ends the
    /// call.
    pub(super) fn refuse_shown<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
        &self,
        added: Result<()>,
        refusals: &mut R,
    ) -> Result<Result<()>> {
        let (added, shown) = crate::blastinput::query_batch::ShownRefusal::split(added);
        crate::report::query_bioseq::refuse_shown_batch(
            shown,
            || self.writers().clone(),
            refusals,
        )?;
        Ok(added)
    }

    /// The run's reports of every format, 1:1 with its formats.
    fn writers(&self) -> &crate::report::query_bioseq::FoundWriters<'static> {
        self.writers
            .get_or_init(|| super::report::subject_found_writers(self.formats))
    }

    /// The finds of the records in the batch `queries` (the run's searched queries from
    /// `queries_before`; read as `ordered`, its input records from the run's `input_before`,
    /// `input::scope_records`), added to the scopes `scopes` and read into the ids `ids`
    /// (`SubjectFinds::resolve`): LOSAT's refusal of a find, else the records found. Each format
    /// of the run is judged as its command line alone (`query_bioseq::per_format`, line RG item
    /// X7-2h, lead answer L9; `refusals`, 1:1 with the run's formats): a find that a format's
    /// writer refuses alone fails the call (`FailsCall`: the error of that format's command line
    /// alone) or that format alone (`FailsAlone`), and the formats that stay write the finds. A
    /// refusal that no writer makes (a find of a later batch, the remap's mapper) is the run's: it
    /// fails the call, under `FailsAlone` too, before the batch's search
    /// (`query_bioseq::per_format_or_run_wide`, lead answer L12). The first batch's finds that the
    /// archive writes keep their queries' records (`archived_queries`, `archived_records`;
    /// `earlier`: the run's reading again of its query input, which a record that `-query_loc`
    /// skipped is read from where the reader does not hold it).
    pub(super) fn resolve<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
        &self,
        ids: &crate::seqid::id_scope::IdScope,
        scopes: &crate::blastinput::query_batch::QueryScopes,
        (queries, ordered): (&[FastaRecord], &[ScopeRecord<'_>]),
        (queries_before, input_before): (usize, usize),
        refusals: &mut R,
        earlier: Option<&EarlierRecords<'_, super::held_record::HeldRecord>>,
    ) -> Result<crate::blastinput::query_batch::SubjectFinds> {
        if !ids.resolves() {
            return Ok(Default::default());
        }
        let parsed = self.parsed.get_or_init(|| {
            crate::report::db_subject::parsed_records(
                self.records
                    .iter()
                    .map(|record| (record.believed(), record.title.as_slice())),
                self.show_gis,
            )
        });
        self.note_related(ids, (ordered, queries), input_before);
        // The scope's numbers are the run's input records, those that `-query_loc` skips among
        // them (fix round F2 of #1991, item 11, as F1 numbered BLASTN's): the batch's from
        // `input_before`. A record of an earlier batch, which the batch no longer holds, is one
        // that a `-subject` record's id can find (`note_related`), else none; it and a skipped
        // record give their Seq-ids, all that `SubjectFinds::resolve` reads of a record (their
        // letters are not held).
        let related = self.related.borrow();
        let record = |item: usize| {
            let Some(at) = item.checked_sub(input_before) else {
                return Some(crate::report::query_bioseq::QueryRecordRef {
                    own: None,
                    believed: Some(related.get(item)?),
                    local_id: "",
                    title: &[],
                    length: 0,
                    letters: &[],
                    source: None,
                });
            };
            let &(believed, length, place) = ordered.get(at)?;
            Some(match place {
                super::input::ScopePlace::Kept(place) => query_record_ref(queries.get(place)?)?,
                super::input::ScopePlace::Skipped(skipped) => {
                    crate::report::query_bioseq::QueryRecordRef {
                        own: None,
                        believed,
                        local_id: &skipped.internal_id,
                        title: skipped.title(),
                        length,
                        letters: &[],
                        source: None,
                    }
                }
            })
        };
        // The walk of the formats `writers` (all of the run's, or one alone, `per_format`).
        let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                    _: crate::report::query_bioseq::FormatWalk| {
            crate::blastinput::query_batch::SubjectFinds::resolve(
                ids,
                scopes.of_query(queries_before),
                scopes.read_items(true),
                parsed.iter().enumerate().filter_map(|(index, subject)| {
                    Some((u32::try_from(index).ok()?, subject.as_deref()?))
                }),
                &record,
                writers,
                self.program,
            )
            .map_err(|refused| refused.error)
        };
        // Where every format has now failed alone, the call ends here
        // (`query_bioseq::ended_if_all_failed`), by the refusal's exit, as each format's run
        // alone did: before the batch's search (line RG item X7-2h PR 1, audit of the `-subject`
        // finds checks).
        let judged = crate::report::query_bioseq::per_format_or_run_wide(
            self.writers(),
            &mut *refusals,
            walk,
        );
        let finds = crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals)?;
        if !finds.archived().is_empty() && self.archived.get().is_none() {
            let records = archived_records(
                finds.archived(),
                (queries, ordered),
                input_before,
                earlier,
                self.program,
            )?;
            let _ = self.archived.set((finds.archived().to_vec(), records));
        }
        Ok(finds)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-155 (cited at
// `input_source::BatchCutter::add`: the batch drops a record whose range starts past its end,
// after the reader added it to its scope, whose Bioseq the archive's subject slot then holds)
/// The input records that hold the found queries `archived` (`SubjectFinds::archived`) of the
/// batch `queries` (read as `ordered`, its input records from `input_before`), by number
/// ascending: a record that the batch keeps, as it is (`FastaRecord::archive_letters`: the whole
/// record, also where a range cut it); one that `-query_loc` skipped, whose whole Bioseq NCBI
/// writes in the record's slot (fix round 1 of #2096, probe cell c), as a query that repeats its
/// ids reads it (`whole_records`; `earlier`). An earlier batch's record is the first batch's, kept
/// already (`SubjectRecords::archived`).
#[cold]
#[inline(never)]
fn archived_records(
    archived: &[(u32, usize)],
    (queries, ordered): (&[FastaRecord], &[ScopeRecord<'_>]),
    input_before: usize,
    earlier: Option<&EarlierRecords<'_, super::held_record::HeldRecord>>,
    program: &str,
) -> Result<Vec<(usize, FastaRecord)>> {
    let mut records: Vec<(usize, FastaRecord)> = Vec::new();
    let mut skips: Vec<(usize, &str)> = Vec::new();
    for &(_, item) in archived {
        let Some(&(_, _, place)) = item
            .checked_sub(input_before)
            .and_then(|at| ordered.get(at))
        else {
            continue;
        };
        match place {
            super::input::ScopePlace::Kept(at) => {
                records.extend(queries.get(at).map(|record| (item, record.clone())));
            }
            super::input::ScopePlace::Skipped(skipped) => {
                skips.push((item, &skipped.internal_id));
            }
        }
    }
    skips.sort_unstable();
    skips.dedup_by_key(|&mut (item, _)| item);
    let items: Vec<usize> = skips.iter().map(|&(item, _)| item).collect();
    let whole = whole_records(&items, (ordered, input_before), earlier, program)?;
    let found = |((item, internal_id), record): ((usize, &str), super::held_record::HeldRecord)| {
        (item, record.found_query(internal_id))
    };
    records.extend(skips.into_iter().zip(whole).map(found));
    records.sort_unstable_by_key(|&(item, _)| item);
    records.dedup_by_key(|(item, _)| *item);
    Ok(records)
}

/// The whole records of the input records `items` (ascending and distinct) of the batch read as
/// `ordered` (its input records from `input_before`), whose Bioseqs a report writes since NCBI's
/// scope finds them as queries, as a query that repeats their ids reads them
/// (`batch_views::earlier_in_batch`, `Delivered::earlier_records`): held by the reader where the
/// query input cannot be read again (`SkippedRecord::held`), else read again (`earlier`,
/// `batch_views::run_earlier_records`), which the run asks once for each.
#[cold]
#[inline(never)]
fn whole_records(
    items: &[usize],
    (ordered, input_before): (&[ScopeRecord<'_>], usize),
    earlier: Option<&EarlierRecords<'_, super::held_record::HeldRecord>>,
    program: &str,
) -> Result<Vec<super::held_record::HeldRecord>> {
    let held = |item: usize| match ordered.get(item.checked_sub(input_before)?)?.2 {
        super::input::ScopePlace::Skipped(skipped) => skipped.held.as_deref().cloned(),
        super::input::ScopePlace::Kept(_) => None,
    };
    let mut records: Vec<_> = items.iter().map(|&item| held(item)).collect();
    let mut again: Vec<(usize, &mut Option<_>)> = (items.iter().copied().zip(&mut records))
        .filter(|(_, record)| record.is_none())
        .collect();
    if let Some(earlier) = earlier.filter(|_| !again.is_empty()) {
        let wanted: Vec<usize> = again.iter().map(|&(item, _)| item).collect();
        for ((_, record), read) in again.iter_mut().zip(earlier.records_once(&wanted)?) {
            **record = read;
        }
    }
    (records.into_iter().collect::<Option<Vec<_>>>()).ok_or_else(|| input_changed(program))
}

/// LOSAT's error where the query input read again no longer holds a record (`whole_records`).
#[cold]
fn input_changed(program: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "a sequence is found as a query record under -parse_deflines that -query_loc cuts or \
         skips, whose whole Bioseq NCBI BLAST+ writes; LOSAT's {program} read the query input \
         again for that record, which no longer holds it (the file changed during the search)"
    )
}

/// A searched query record as `SubjectFinds::resolve` and the checks of the reported pairs read it
/// (`check_subject_finds`, `reported_batch`'s check): its Seq-ids (`None` for a record without
/// them), local id, title and the length of the whole record (`FastaRecord::placement`, also
/// where `-query_loc` cut it, as NCBI's scope holds it: line RG-XT item qloc-ownid) and its whole
/// letters, which outfmt 0 to 4 read of a found query (`report::pairwise_hits`, line RG item
/// X7-3): none where the reader dropped those that `-query_loc` cut, which are read again for a
/// query found (`BatchTake::read_found_letters`).
fn query_record_ref(
    record: &FastaRecord,
) -> Option<crate::report::query_bioseq::QueryRecordRef<'_>> {
    Some(crate::report::query_bioseq::QueryRecordRef {
        own: record.source.as_deref()?.own_ids().flatten(),
        believed: Some(record.source.as_deref()?.scope_believed()?),
        local_id: &record.internal_id,
        title: &record.title,
        length: record.placement().length,
        letters: Some(record.archive_letters())
            .filter(|letters| letters.len() == record.placement().length)
            .unwrap_or_default(),
        source: None,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// Whether a format of a `-db` search (`options`, one of each) is outfmt 0 to 4, whose rows show the
/// letters of the whole Bioseq of a query that NCBI's scope finds for a database sequence. The other
/// formats read none of them (`query_bioseq::rows_read_found`). Of a record that `-query_loc` cuts
/// or skips they are read again where such a query is found (`BatchTake::read_found_letters`); where
/// the run cannot read the query input again, its reader keeps them (`QueryStream::keep_whole`,
/// `QueryStream::hold_skipped`).
pub(super) fn shows_found_letters(options: &[super::args::ResolvedOptions]) -> bool {
    options
        .iter()
        .any(|options| options.pairwise_view().is_some())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
/// `SeenRun::skipped`'s reader (`query_bioseq::SkippedOf::read`) of a reader batch `queries` for
/// the span of its first searched query (`first`), among the input records `read`: the records
/// that the `-query_loc` range skipped (`batch_skipped_records`), which NCBI's reader added to the
/// batch's scope, so a lookup of a reported sequence's id finds them as it finds the searched ones
/// (line RG-XT item qloc-ownid); the batch's alone, which is all of the scope that BLASTX's call
/// holds (a later batch's call of outfmt 5's scope of the run knows no earlier query,
/// `SeenRun::known`). Each is numbered by its place among the batch's input records
/// (`kept_before` and the skipped records before it, `input::scope_records`), unique in the batch's
/// check, below `batch_input_len`; it holds its Seq-ids, local id, title and the length of the
/// whole record, without its letters, which are read for a record found
/// (`BatchTake::read_found_letters`). A batch without a skipped record has an empty list, and
/// nothing is walked.
fn batch_skipped(
    (first, read): (bool, std::ops::Range<usize>),
    queries: &[FastaRecord],
) -> crate::report::query_bioseq::SpanSkipped<'_> {
    let skipped: &[super::input::SkippedRecord] = if first {
        batch_skipped_records(queries)
    } else {
        &[]
    };
    let records = skipped
        .iter()
        .enumerate()
        .filter_map(|(at, record)| {
            let number = record.kept_before + at;
            if !read.contains(&number) {
                return None;
            }
            Some(crate::report::query_bioseq::SkippedRecord {
                number,
                after: record.kept_before,
                record: crate::report::query_bioseq::QueryRecordRef {
                    own: None,
                    believed: Some(record.believed.as_deref()?),
                    local_id: &record.internal_id,
                    title: record.title(),
                    length: record.length,
                    letters: &[],
                    source: None,
                },
            })
        })
        .collect();
    crate::report::query_bioseq::SpanSkipped {
        records,
        searched: queries.len(),
    }
}

/// The records that the `-query_loc` range skipped in the reader batch `queries`
/// (`FastaRecord::skipped` of its first record, which the reader keeps under `-parse_deflines`).
fn batch_skipped_records(queries: &[FastaRecord]) -> &[super::input::SkippedRecord] {
    queries
        .first()
        .and_then(|record| record.skipped.as_deref())
        .unwrap_or_default()
}

/// The input records of the reader batch `queries`: its searched queries and the records that the
/// `-query_loc` range skipped (`batch_skipped_records`), the `query_bioseq::SkippedOf::end` of its
/// checks (`batch_skipped`).
fn batch_input_len(queries: &[FastaRecord]) -> usize {
    queries.len() + batch_skipped_records(queries).len()
}

/// The loop's resolve of each batch's finds of the `-subject` records (`SubjectRecords::resolve`,
/// in the search's ids `ids`, for the refusals `refusals` of the run's formats, which the batches'
/// reports read too), and the finds of the batches taken and not yet reported, by their first
/// query (`BatchTake::subject_finds`; none in an ordinary run).
pub(super) struct SubjectFinding<'a> {
    ids: &'a crate::seqid::id_scope::IdScope,
    records: &'a SubjectRecords<'a>,
    refusals: &'a std::cell::RefCell<dyn crate::report::query_bioseq::FormatRefusals + 'a>,
    batches: std::cell::RefCell<Vec<(usize, crate::blastinput::query_batch::SubjectFinds)>>,
}

/// `query_batch::refused_batch_error` of the refusal of the batch `queries` (read as `ordered`,
/// `add_batch_scope`), with the program's set-up of the records that NCBI's set-up reads with their
/// own letters.
fn refused_batch_set_up(
    refusal: anyhow::Error,
    export: bool,
    ordered: &[(
        Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
        usize,
        super::input::ScopePlace<'_>,
    )],
    queries: &[FastaRecord],
    options: &super::args::ResolvedOptions,
    subjects: Subjects<'_>,
    search_error: &dyn Fn(anyhow::Error) -> anyhow::Error,
) -> Result<()> {
    use crate::blastinput::query_batch::BatchSetUp;
    crate::blastinput::query_batch::refused_batch_error(refusal, export, |first| {
        if options.rpstblastn.is_some() {
            return BatchSetUp::Unknown;
        }
        let records: Vec<FastaRecord> = ordered
            .iter()
            .zip(first)
            .filter_map(|(&(_, _, place), &first)| place.kept().filter(|_| first))
            .map(|place| queries[place].clone())
            .collect();
        match super::reader_batch::set_up_error(
            &records,
            queries.len(),
            queries.first().map_or(0, |record| record.sequence.len()),
            options,
            subjects,
        ) {
            BatchSetUp::Fails(error) => BatchSetUp::Fails(search_error(error)),
            other => other,
        }
    })
}

/// What the query loop does where it takes a reader batch (`run_query_batches`' `take`) and where
/// it reports one, for the command line's run (`run_inner`) and LOSAT Web's search of records
/// (`local::render`), so that both keep one order of a batch's search strategy request: the batch
/// joins the scopes of the queries first (`add_batch_scope`); with `-export_search_strategy` its
/// request is written (`RunRequests::write`), and NCBI's posts of the bytes that its stream
/// replaced in it go to the run's diagnostics, as messages of the archive
/// (`StrategyExport::write_posts`); where the batch is reported, the search space that its set-up
/// wrote is noted for the next request (`note_searched`).
pub(super) struct BatchTake<'a> {
    query_scopes: &'a std::cell::RefCell<Option<crate::blastinput::query_batch::QueryScopes>>,
    scope_taken: std::cell::Cell<Option<usize>>,
    strategy: Option<&'a crate::report::archive::strategy::StrategyExport>,
    requests: Option<crate::report::archive::requests::RunRequests<'a>>,
    archive: Option<&'a crate::report::archive::ArchiveHandle>,
    held: Option<&'a super::blast_xml::HeldOutput>,
    options: &'a super::args::ResolvedOptions,
    subjects: Subjects<'a>,
    search_error: &'a dyn Fn(anyhow::Error) -> anyhow::Error,
    /// The batches delivered to the loop (`deliver_views`).
    delivered: batch_views::Delivered<'a>,
    /// `-subject` under `-parse_deflines`: the finds of its records (`with_subject_finds`).
    subject_finds: Option<SubjectFinding<'a>>,
}

impl<'a> BatchTake<'a> {
    /// The loop's takes of a run with the export `strategy`, the archive `archive` and, with
    /// `-subject`, its records `request_subjects` (the requests' subjects).
    pub(super) fn new(
        query_scopes: &'a std::cell::RefCell<Option<crate::blastinput::query_batch::QueryScopes>>,
        strategy: Option<&'a crate::report::archive::strategy::StrategyExport>,
        archive: Option<&'a crate::report::archive::ArchiveHandle>,
        options: &'a super::args::ResolvedOptions,
        subjects: Subjects<'a>,
        search_error: &'a dyn Fn(anyhow::Error) -> anyhow::Error,
        request_subjects: Option<&'a [FastaRecord]>,
    ) -> Self {
        Self {
            query_scopes,
            scope_taken: std::cell::Cell::new(None),
            strategy,
            requests: strategy.map(|_| archive::requests(request_subjects)),
            archive,
            held: None,
            options,
            subjects,
            search_error,
            delivered: Default::default(),
            subject_finds: None,
        }
    }

    /// The loop's resolve of the finds of the `-subject` records `records` in the search's ids
    /// `ids`, where it takes each batch (`add_batch_scope`, line RG-XT item X7-6), each format
    /// of the run as alone (`refusals`, `SubjectRecords::resolve`).
    pub(super) fn with_subject_finds(
        mut self,
        ids: Option<&'a crate::seqid::id_scope::IdScope>,
        records: Option<&'a SubjectRecords<'a>>,
        refusals: &'a std::cell::RefCell<dyn crate::report::query_bioseq::FormatRefusals + 'a>,
    ) -> Self {
        self.subject_finds = ids.zip(records).map(|(ids, records)| SubjectFinding {
            ids,
            records,
            refusals,
            batches: Default::default(),
        });
        self
    }

    /// The finds of the `-subject` records of the batch taken after the `queries_before` queries
    /// of the batches before it, which its reports check (`check_subject_finds`); empty for a
    /// batch without one.
    pub(super) fn subject_finds(
        &self,
        queries_before: usize,
    ) -> crate::blastinput::query_batch::SubjectFinds {
        let Some(finding) = &self.subject_finds else {
            return Default::default();
        };
        let mut batches = finding.batches.borrow_mut();
        match batches
            .iter()
            .position(|&(first, _)| first == queries_before)
        {
            Some(at) => batches.remove(at).1,
            None => Default::default(),
        }
    }

    /// The earlier input records that a repeat reads where the batch being delivered does not
    /// hold them (`deliver_views`): read again where the input can be read again, else kept as
    /// the batches are delivered (`earlier`, `batch_views::Delivered::earlier`), and the letters
    /// on each side of a `-query_loc` interval that the reader keeps (`around`,
    /// `input_source::QueryStream::around`).
    pub(super) fn with_earlier_records(
        mut self,
        earlier: EarlierRecords<'a, super::held_record::HeldRecord>,
        around: usize,
    ) -> Self {
        self.delivered.earlier = Some(earlier);
        self.delivered.around = around;
        self
    }

    // No NCBI counterpart: attaches LOSAT's `HeldOutput` so strategy request releases interleave
    // with held BLASTX/RPSTBLASTN XML/XML2/JSON reports (`HeldOutput::push_posts`).
    /// Attaches the run's `HeldOutput` so strategy request releases are queued with held
    /// single-stream XML/XML2/JSON reports (`HeldOutput::push_posts`).
    pub(super) fn with_held(mut self, held: Option<&'a super::blast_xml::HeldOutput>) -> Self {
        self.held = held;
        self
    }

    /// Takes the reader batch `queries`, after the `queries_before` queries of the batches
    /// before it.
    pub(super) fn take(
        &self,
        diagnostics: &mut dyn Write,
        queries: &[FastaRecord],
        queries_before: usize,
    ) -> Result<()> {
        // The delivery adds every batch that it gives the loop (`deliver_views`); the take adds
        // an empty one, at the input records of the batches delivered before it.
        let (_, input_before) = self.delivered.counts.get();
        let stop = add_batch_scope(
            self.query_scopes,
            &self.scope_taken,
            queries,
            (queries_before, input_before),
            self.strategy.is_some(),
            self.options,
            self.subjects,
            self.search_error,
            (self.subject_finds.as_ref(), self.delivered.earlier.as_ref()),
        )?;
        self.write_request(diagnostics, queries, queries_before)?;
        if let Some(stop) = stop {
            return Err(stop.error);
        }
        // NCBI's set-up error of the batch that its delivery found (`Delivered::setup_error`),
        // after the batch's request, as NCBI writes the request before the search.
        if self.delivered.has_setup_error.get() {
            let mut errors = self.delivered.setup_error.borrow_mut();
            let error = errors.remove(&queries_before);
            if errors.is_empty() {
                self.delivered.has_setup_error.set(false);
            }
            if let Some(error) = error {
                return Err(error);
            }
        }
        Ok(())
    }

    /// The database that BLASTX's search asks for OIDs; none for `-subject`, nor for rpstblastn,
    /// whose lines come with its batch's RPS search (`write_request`).
    fn searched_db(&self) -> Option<&'a crate::seqdb::SeqDb> {
        self.subjects
            .seqdb()
            .filter(|_| self.options.rpstblastn.is_none())
    }

    /// The posts of a batch's search start: on `diagnostics`, or among the held reports.
    fn write_search_start(
        &self,
        diagnostics: &mut dyn Write,
        posts: crate::report::diag_log::Posts,
    ) -> Result<()> {
        if posts.is_empty() || self.held.is_some_and(|held| held.push_posts(posts.clone())) {
            return Ok(());
        }
        Ok(posts.write(diagnostics, self.archive)?)
    }

    /// Before the error of a batch that its search fails: the lines of the alias files' id lists
    /// where the search made its first request of OIDs before the error (`search::search_core`;
    /// `common::database::failed_search_posts`). A batch that its take fails has made none.
    fn write_failed_search_start(&self, diagnostics: &mut dyn Write) -> Result<()> {
        match self.searched_db() {
            Some(db) => self.write_search_start(
                diagnostics,
                crate::algorithm::common::database::failed_search_posts(db),
            ),
            None => Ok(()),
        }
    }

    /// With `-export_search_strategy`, the request of the batch `queries` (after `queries_before`
    /// queries) and NCBI's posts of the bytes that its stream replaced in it (`take`); then what
    /// NCBI writes before the batch's search (`ostream::before_wait`), with or without the file,
    /// and rpstblastn's lines of its batch's RPS search start.
    fn write_request(
        &self,
        diagnostics: &mut dyn Write,
        queries: &[FastaRecord],
        queries_before: usize,
    ) -> Result<()> {
        // rpstblastn's search asks no OIDs: the batch's RPS search opens the database again, its
        // lines follow the batch's request, after the wait, where that open builds the list
        // (`common::database::RpsBatchPosts::start`; the others after the batch's search,
        // `rps_read_posts`). BLASTX's search start comes once the search tells whether NCBI
        // searches the batch (`search_started`).
        let search_start = self
            .subjects
            .seqdb()
            .filter(|_| self.options.rpstblastn.is_some())
            .map(|db| crate::algorithm::common::database::rps_batch_posts(db, false, false).start)
            .unwrap_or_default();
        let mut posts = crate::report::diag_log::Posts::new();
        if let (Some(strategy), Some(requests)) = (self.strategy, &self.requests) {
            requests.write(
                strategy,
                queries_before,
                queries,
                queries.first().map(FastaRecord::placement),
            )?;
            posts = strategy.take_all_posts();
            if self.held.is_some_and(|held| held.push_posts(posts.clone())) {
                posts = crate::report::diag_log::Posts::new();
            }
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:261-279
        // The batch's search follows: what NCBI wrote before it is made, with or without the
        // strategy file (`ostream::before_wait`).
        crate::report::ostream::before_wait(&posts, diagnostics, self.archive)?;
        self.write_search_start(diagnostics, search_start)
    }

    /// The search of a batch (or of one of its units) taken (`take`) has ended with `results`: the
    /// search's first request of the database's OIDs, where NCBI searches the batch (a unit with a
    /// valid context; a failed one where it made the request, `search::search_core`, which marks it
    /// after the set-up's checks: `common::database::failed_search_posts`): NCBI's lines of the
    /// alias files' id lists where it builds the OID list there (the run's first searched batch;
    /// none after, `common::database::batch_search_start`), after the batch's request and the wait,
    /// before the batch's reports or its error. rpstblastn's come with the take (`take`).
    pub(super) fn search_started(
        &self,
        diagnostics: &mut dyn Write,
        results: &Result<Vec<BatchResults>>,
    ) -> Result<()> {
        let (Some(db), Ok(results)) = (self.searched_db(), results) else {
            return self.write_failed_search_start(diagnostics);
        };
        let searched = results.iter().any(|results| !results.search_skipped);
        self.write_search_start(
            diagnostics,
            crate::algorithm::common::database::batch_search_start(db, searched),
        )
    }

    /// The batch `queries` (after `queries_before` queries) is reported with the results
    /// `results`: its set-up's `EffectiveSearchSpace`, which the next batch's request holds
    /// (`StrategyExport::note_searched`).
    pub(super) fn note_searched(
        &self,
        queries: &[FastaRecord],
        results: &[BatchResults],
        queries_before: usize,
    ) -> Result<()> {
        self.delivered.reported(queries_before);
        if let Some(strategy) = self.strategy {
            strategy.note_searched(
                queries_before..queries_before + queries.len(),
                archive::batch_searched_space(results, self.options),
            )?;
        }
        Ok(())
    }
}

/// The query batches of a run: each reader batch from `read` is searched with `options` against
/// `search_subjects` (with 2+ threads, on one pool for the whole run) and handed to `render` with
/// the number of queries reported before it, in the reader's order; the reader's warnings go to
/// `diagnostics` in that order. `serial_batches` searches and reports each batch before the next
/// is read (`-parse_deflines`). Returns the number of queries reported. `take` takes each reader
/// batch (each unit of a split one), with the number of queries reported before it, before its
/// search's result is looked at (the command line's search strategy request of that batch,
/// `native::run_inner`), and `started` gets that result first (`BatchTake::search_started`). A
/// failed batch's posts go to `diagnostics` and the run's BLAST archive `archive`
/// (`failed_batch_reads`).
#[allow(clippy::too_many_arguments)]
pub(super) fn run_query_batches(
    options: &super::args::ResolvedOptions,
    search_subjects: Subjects<'_>,
    serial_batches: bool,
    read: &mut QueryBatchReader<'_>,
    diagnostics: &mut dyn Write,
    search_error: &dyn Fn(anyhow::Error) -> anyhow::Error,
    render: &mut BatchRender<'_>,
    take: &mut dyn FnMut(&mut dyn Write, &[FastaRecord], usize) -> Result<()>,
    started: &dyn Fn(&mut dyn Write, &Result<Vec<BatchResults>>) -> Result<()>,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<usize> {
    use super::x_timing::Run as XRun;
    #[cfg(not(feature = "parallel"))]
    let _ = serial_batches;
    let mut processed = 0usize;
    let x_t_loop = super::x_timing::lap();
    let x_batches = {
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:260-261
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:289-290
        // The reader and formatter use the same diagnostic stream at distinct
        // times. RefCell only serializes Rust borrows; it does not defer events.
        let diagnostics = std::cell::RefCell::new(diagnostics);
        // The batch loop as a function of the pool its searches run on, so that one pool can serve
        // all batches.
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-291
        // NCBI runs this loop: take the next batch of queries, search it, print its results.
        // x_run_batches is the same loop (the code below the batched branch is the original loop
        // body) as a closure over the pool its searches run on, so that one pool can serve all
        // batches.
        let mut x_run_batches = |x_pool: Option<&crate::utils::threading::SearchPool<'_>>| {
            // With a pool of 2+ threads: search several query batches at a time.
            //
            // A batch (`BATCH_SIZE` bases of queries) is searched on its own:
            // nothing is carried from one batch to the next except the order of
            // what is written. A file of many short queries is therefore a long
            // row of small searches whose serial parts (query masking, lookup
            // table, hand-over between stages) leave the other threads idle. Here
            // the reader's events are queued instead of acted on: a warning as the
            // bytes it would have written, a batch as a copy of its records. When
            // enough batches are queued they are searched side by side on the
            // pool, and the queue is then replayed in order: warnings are written,
            // each batch is reported exactly where the unbatched loop reported it.
            // A batch that fails ends the replay there, as it ended the loop; what
            // the reader delivered before it failed itself is replayed first.
            // A batch with a long query is split into chunks that use the whole
            // pool already; it is flushed at once, never queued with others.
            // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:345-357
            // NCBI has a similar mode (-mt_mode 1, x_RunMTBySplitQuery): several query batches are
            // searched at the same time as nodes of a master node. Here the batches are queued and
            // replayed in input order; the results printed are those of the one-batch-at-a-time
            // loop above.
            #[cfg(feature = "parallel")]
            {
                // Without a pool of 2+ threads the batches are searched one at a time;
                // LOSAT_X_BXFLOW acts only with the queued batches.
                let x_pooled = x_pool.is_some_and(|pool| pool.enabled());
                if !x_pooled {
                    crate::utils::xreach::x_reach!("LOSAT_X_BXBATCH", false);
                }
                if super::runtime::x_bx_flow() {
                    crate::utils::xreach::x_reach!("LOSAT_X_BXFLOW", x_pooled);
                }
            }
            #[cfg(feature = "parallel")]
            // With `-parse_deflines` a batch is searched and reported before the next is read:
            // the batches' scopes of query ids (`query_batch::QueryScopes`, added where each batch
            // is reported) and the reader's refusals keep the order of the one-batch loop. The
            // queued batches below have not been checked with them (line RG, Q1c).
            if let Some(pool) = x_pool.filter(|pool| pool.enabled() && !serial_batches) {
                use rayon::prelude::*;
                enum XEvent {
                    Warn(Vec<u8>),
                    Batch(XUnit),
                }
                let x_events = std::cell::RefCell::new(Vec::<XEvent>::new());
                let x_failed = std::cell::Cell::new(false);
                let mut pending = ReaderBatchResults::default();
                let x_wave = pool.threads() * 4;
                // A unit of more than two search units' letters (one long query, a reader batch
                // whose last query is long, or a reader batch searched whole) is searched with the
                // pool inside, never queued with others, and so is a unit of several places
                // (`XUnit::places`). A query is split into chunks that use the pool when it is the
                // only query of its reader batch; in a unit of several queries (NCBI splits none)
                // its subjects use the pool. Measured (2 queries of 280 kb, `BATCH_SIZE=1000000`,
                // 4 and 35 subjects, 8 and 16 threads): 0.10-0.16 s, against 0.17-0.26 s for the
                // same queries split.
                let x_large = |queries: &[super::input::FastaRecord]| {
                    queries.iter().map(|q| q.sequence.len()).sum::<usize>() > 2 * BATCH_SIZE
                };
                // A reader batch becomes its units; a batch of several is prepared first (phase
                // 1, `reader_batch.rs`): by the waves at once, on the pool, by the flow as tasks.
                let x_split = |queries: &[super::input::FastaRecord]| {
                    let units = XUnit::split(queries, options, search_subjects, false);
                    XUnit::prepare_now(&units, &|batch, ranges| {
                        prepare_reader_batch(batch, ranges, options, search_subjects, pool)
                    });
                    units
                };
                // EXPERIMENT (LOSAT_X_BXFLOW): the queued batches as a flow instead of waves.
                //
                // The waves below search `x_wave` batches and then wait for the last of them
                // before any is written or the next wave is read; at the end of the input the
                // remaining batches are searched one after another. Here every batch becomes a
                // task of its own once the reader has delivered as many batches after it as there
                // are threads, and this thread (worker 0 of the pool) writes the queued warnings
                // and reports in the reader's order as the results come in. The last batches of
                // the input (at most one per thread, the waves' tail) are each searched with the
                // pool inside, as the waves search their tail, but side by side. At most `x_wave`
                // batches are read and not yet written; at that bound, and at the end of the
                // input, this thread runs pending tasks itself and otherwise waits for a result.
                // Each batch is searched by a function the waves use, so the reports, the
                // warnings, their order, and the stop at a batch that fails are those of the
                // waves; only the time at which a batch is searched changes.
                // No NCBI counterpart: NCBI's -mt_mode 1 (blastx_app.cpp x_RunMTBySplitQuery, cited
                // above x_flush) also searches several query batches at once and prints them in
                // order; the flow changes only LOSAT's scheduling of the searches above.
                if super::runtime::x_bx_flow() {
                    // Dispatch point (LOSAT_X_BXUNITCAP=K, in the strict set): each batch searched
                    // with the pool inside (the subject flow) instead of one batch per thread, and
                    // at most K at a time: the flow spawns a batch once one batch follows it and
                    // while fewer than K are searched, and reads on while fewer than
                    // `flow_bound(K)` are unwritten (blastx/x_bx_mem.rs).
                    let x_cap =
                        super::search::x_bx_mem::flow_unit_cap(pool, options, search_subjects);
                    // The places (`XUnit::places`) scanning at a time: K with the cap, else the
                    // threads, at one place a thread.
                    let (x_bound, x_lookahead, x_max_live, x_max_places) = match x_cap {
                        Some(k) => super::search::x_bx_mem::flow_bounds(k),
                        None => (x_wave, pool.threads(), usize::MAX, pool.threads()),
                    };
                    let x_ahead =
                        x_cap.is_some() && super::search::x_bx_mem::prepares_batches_ahead();
                    return x_flow(
                    x_bound,
                    x_lookahead,
                    x_max_live,
                    x_max_places,
                    super::search::x_bx_mem::redo_board(pool),
                    &mut *read,
                    // Dispatch point (LOSAT_X_BXCAPFILL, in the strict set): in the capped
                    // flow a reader batch of one unit is prepared by a task of its own before
                    // its search, outside the K searched at a time (blastx/x_bx_mem.rs).
                    &|queries: &[super::input::FastaRecord]| {
                        XUnit::split(queries, options, search_subjects, x_ahead)
                    },
                    &|queries: &[super::input::FastaRecord],
                      layout: Option<&std::sync::Arc<ReaderBatchShape>>| match layout {
                        Some(layout) => prepare_unit(queries, layout, options, search_subjects),
                        None => prepare_lone_unit(queries, options, true),
                    },
                    &|unit: &XUnit, alone: bool, scan_end: &dyn Fn()| {
                        let queries = unit.queries();
                        let large = x_cap.is_some() || alone || unit.places > 1 || x_large(queries);
                        crate::utils::xreach::x_reach!("LOSAT_X_BXBATCH", !large);
                        if large {
                            let _x_live = x_cap
                                .map(|_| super::search::x_bx_mem::XCappedBatch::enter(pool));
                            super::runtime::x_search_unit_in_pool(
                                queries,
                                search_subjects,
                                options,
                                pool,
                                unit.take_prep(options, search_subjects)?,
                                Some(scan_end),
                            )
                        } else {
                            super::runtime::x_search_unit_serial(
                                queries,
                                search_subjects,
                                options,
                                unit.take_prep(options, search_subjects)?,
                                Some(scan_end),
                            )
                        }
                    },
                    &mut |reader_batch: &[super::input::FastaRecord],
                          start: usize,
                          last: bool,
                          results: Result<Vec<BatchResults>>|
                     -> Result<()> {
                        take(&mut **diagnostics.borrow_mut(), reader_batch, processed)?;
                        started(&mut **diagnostics.borrow_mut(), &results)?;
                        let results = match results {
                            Ok(results) => results,
                            Err(error) => {
    return Err(search_error(failed_batch_reads(
        error,
        options,
        search_subjects,
        &mut **diagnostics.borrow_mut(),
        archive,
    )?))
}
                        };
                        if let Some(mut results) = pending.add(start, last, results) {
                            // The flow's searches of the batches after it run on the pool while
                            // this one is written: its reports are formatted on this thread
                            // (`BatchRender`).
                            render(
                                &mut **diagnostics.borrow_mut(),
                                reader_batch,
                                &mut results,
                                processed,
                                None,
                            )?;
                            processed += reader_batch.len();
                        }
                        Ok(())
                    },
                    &mut |bytes: &[u8]| -> Result<()> {
                        diagnostics.borrow_mut().write_all(bytes)?;
                        Ok(())
                    },
                );
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-291
                // x_flush searches the queued batches (side by side, or one after another with the
                // whole pool inside each) and then writes warnings and results in the order the
                // reader produced them, which is the order of the loop above.
                let mut x_flush = |events: Vec<XEvent>| -> Result<()> {
                    let batches: Vec<&XUnit> = events
                        .iter()
                        .filter_map(|event| match event {
                            XEvent::Batch(unit) => Some(unit),
                            XEvent::Warn(_) => None,
                        })
                        .collect();
                    // Fewer batches than threads (the end of the input): each one
                    // uses the pool inside, as the unbatched loop does.
                    let x_t = super::x_timing::lap();
                    let x_tail = batches.len() < pool.threads();
                    crate::utils::xreach::x_reach!("LOSAT_X_BXBATCH", !x_tail);
                    let searched = if x_tail {
                        batches
                            .iter()
                            .map(|unit| {
                                super::runtime::x_search_unit_in_pool(
                                    unit.queries(),
                                    search_subjects,
                                    options,
                                    pool,
                                    unit.take_prep(options, search_subjects)?,
                                    None,
                                )
                            })
                            .collect::<Vec<_>>()
                    } else {
                        pool.install(|| {
                            batches
                                .par_iter()
                                .with_max_len(1)
                                .map(|unit| {
                                    let x_t = super::x_timing::lap();
                                    // A long unit uses the pool inside (a single long query
                                    // is split into chunks, otherwise its subjects use the
                                    // pool); a short one is one serial job.
                                    let queries = unit.queries();
                                    let searched = if unit.places > 1 || x_large(queries) {
                                        super::runtime::x_search_unit_in_pool(
                                            queries,
                                            search_subjects,
                                            options,
                                            pool,
                                            unit.take_prep(options, search_subjects)?,
                                            None,
                                        )
                                    } else {
                                        super::runtime::x_search_unit_serial(
                                            queries,
                                            search_subjects,
                                            options,
                                            unit.take_prep(options, search_subjects)?,
                                            None,
                                        )
                                    };
                                    super::x_timing::run(XRun::WaveBusy, x_t);
                                    searched
                                })
                                .collect::<Vec<_>>()
                        })
                    };
                    // Diagnostic (LOSAT_TIMING): the wall time of the searches. No NCBI
                    // counterpart.
                    let x_wall = super::x_timing::run(XRun::Search, x_t);
                    let (x_count, x_wall_stage) = if x_tail {
                        (XRun::TailBatches, XRun::TailWall)
                    } else {
                        super::x_timing::run_add(XRun::Waves, 1);
                        (XRun::WaveBatches, XRun::WaveWall)
                    };
                    super::x_timing::run_add(x_count, batches.len() as u64);
                    super::x_timing::run_add(x_wall_stage, x_wall);
                    let x_t = super::x_timing::lap();
                    let mut searched = searched.into_iter();
                    for event in &events {
                        match event {
                            XEvent::Warn(bytes) => diagnostics.borrow_mut().write_all(bytes)?,
                            XEvent::Batch(unit) => {
                                take(&mut **diagnostics.borrow_mut(), &unit.batch, processed)?;
                                let results = searched.next().expect("one search per queued batch");
                                started(&mut **diagnostics.borrow_mut(), &results)?;
                                let results = match results {
                                    Ok(results) => results,
                                    Err(error) => {
                                        return Err(search_error(failed_batch_reads(
                                            error,
                                            options,
                                            search_subjects,
                                            &mut **diagnostics.borrow_mut(),
                                            archive,
                                        )?))
                                    }
                                };
                                if let Some(mut results) =
                                    pending.add(unit.range.start, unit.last, results)
                                {
                                    // The queued batches are searched: the pool is free.
                                    render(
                                        &mut **diagnostics.borrow_mut(),
                                        &unit.batch,
                                        &mut results,
                                        processed,
                                        Some(pool),
                                    )?;
                                    processed += unit.batch.len();
                                }
                            }
                        }
                    }
                    super::x_timing::run(XRun::Render, x_t);
                    Ok(())
                };
                let parsed = read(
                    &mut |queries| {
                        if queries.is_empty() {
                            return Err(engine("Empty CBlastQueryVector"));
                        }
                        // The reader batch is queued as its units (`XUnit::split`), which are
                        // searched as the batches of a run without
                        // `BATCH_SIZE` are; its report is written at its last unit.
                        for unit in x_split(queries) {
                            let large = unit.places > 1 || x_large(unit.queries());
                            let events = {
                                let mut events = x_events.borrow_mut();
                                events.push(XEvent::Batch(unit));
                                let queued = events
                                    .iter()
                                    .filter(|event| matches!(event, XEvent::Batch(_)))
                                    .count();
                                if !large && queued < x_wave {
                                    continue;
                                }
                                std::mem::take(&mut *events)
                            };
                            let flushed = x_flush(events);
                            if flushed.is_err() {
                                x_failed.set(true);
                                return flushed;
                            }
                        }
                        Ok(())
                    },
                    &mut |bytes: &[u8]| {
                        x_events.borrow_mut().push(XEvent::Warn(bytes.to_vec()));
                        Ok(())
                    },
                );
                if !x_failed.get() {
                    x_flush(x_events.take())?;
                }
                return parsed;
            }
            read(
                &mut |queries| {
                    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-262
                    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
                    if queries.is_empty() {
                        return Err(engine("Empty CBlastQueryVector"));
                    }
                    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
                    // Dispatch point: with a kept pool the batch is searched on it; without one,
                    // search_internal runs as before. Both searches compute the same result (the
                    // pool only changes who runs the work).
                    take(&mut **diagnostics.borrow_mut(), queries, processed)?;
                    let x_t = super::x_timing::lap();
                    let searched = match x_pool {
                        Some(pool) => super::runtime::x_search_internal_in_pool(
                            queries,
                            search_subjects,
                            options,
                            pool,
                        ),
                        None => search_internal(queries, search_subjects, options),
                    };
                    super::x_timing::run(XRun::Search, x_t);
                    let x_t = super::x_timing::lap();
                    started(&mut **diagnostics.borrow_mut(), &searched)?;
                    let mut results = match searched {
                        Ok(results) => results,
                        Err(error) => {
                            return Err(search_error(failed_batch_reads(
                                error,
                                options,
                                search_subjects,
                                &mut **diagnostics.borrow_mut(),
                                archive,
                            )?))
                        }
                    };
                    reader_batch_skipped(&mut results);
                    render(
                        &mut **diagnostics.borrow_mut(),
                        queries,
                        &mut results,
                        processed,
                        x_pool,
                    )?;
                    super::x_timing::run(XRun::Render, x_t);
                    processed += queries.len();
                    Ok(())
                },
                &mut |bytes: &[u8]| Ok(diagnostics.borrow_mut().write_all(bytes)?),
            )
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
        // Dispatch point: NCBI builds a CLocalBlast, and so its worker threads, for every batch.
        // With 2+ threads one pool is built for the whole run and every batch is searched on
        // it. Reuse of threads only.
        crate::utils::xreach::x_reach!("LOSAT_X_BXPOOL", options.num_threads > 1);
        if options.num_threads > 1 {
            // A pool that cannot be built is the engine error it was when each
            // batch built its own.
            match crate::utils::threading::x_with_search_pool_local(
                options.num_threads as usize,
                "BLASTX",
                |pool| {
                    // The run's counts of LOSAT_X_BXUNITCAP (scheduling only), on its pool.
                    #[cfg(feature = "parallel")]
                    let x_caps = super::search::x_bx_mem::XCapRun::default();
                    #[cfg(feature = "parallel")]
                    let pool = &x_caps.attach(pool);
                    Ok(x_run_batches(Some(pool)))
                },
            ) {
                Ok(batches) => batches,
                Err(error) => Err(engine(error)),
            }
        } else {
            x_run_batches(None)
        }
    };
    x_batches?;
    super::x_timing::run(XRun::Loop, x_t_loop);
    Ok(processed)
}

/// Runs the search; NCBI writes an error archive after the archives of the batches before when
/// the application stops with one of its own errors, and when the run ends with messages that no
/// archive carried (`PrintErrorArchive` after its `CATCH_ALL`, whatever the status), into the
/// output the run opened.
pub fn run(
    args: &BlastxArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    let mut output: Option<crate::cli::NcbiOstream<'static>> = None;
    let mut archive: Option<crate::report::archive::ArchiveHandle> = None;
    let mut strategy = None;
    let mut held = None;
    let result = run_inner(
        args,
        settings,
        &mut output,
        &mut archive,
        &mut strategy,
        &mut held,
    );
    // A held document that the error does not drop is written with the posts queued in it, whose
    // marks release the search strategy requests that NCBI wrote before the error (a batch's
    // search error after its request: rpstblastn's composition-based statistics with outfmt 5,
    // 15 and 16).
    if let (Err(_), Some(held)) = (&result, held.take()) {
        held.end_with_error();
    }
    // A post of the search strategy left unwritten is LOSAT's internal error (`end_run`). The
    // run's diagnostics (`run_inner`'s) are the process's standard error and the archive's handle.
    let result = crate::report::archive::strategy::end_run(
        strategy.as_ref(),
        &mut crate::cli::CliStderr::process(),
        archive.as_ref(),
        result,
    );
    // `~CBlastFormat` and `CATCH_ALL`: a failed report ends the run as NCBI's does.
    let result = match output.as_ref().and_then(|output| output.report_handle()) {
        Some(report) => report.finish(result),
        None => result,
    };
    if let (Some(handle), Some(writer)) = (&archive, output.as_mut()) {
        match &result {
            Err(error) => {
                if let Some(lines) = archive::error_lines(error, false) {
                    let _ = crate::report::archive::write_error_archive_after_post(
                        handle, error, &lines, writer,
                    );
                } else if let Some(lines) = crate::report::archive::silent_end_lines(handle, error)
                {
                    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:307-310
                    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:232-235
                    // A run that `CATCH_ALL` ended without a post (`cli::NativeError::silent_end`,
                    // such as a database header record's `CEofException`): write the error archive
                    // of the messages saved before it.
                    let _ = crate::report::archive::write_error_archive(handle, &lines, writer);
                }
            }
            Ok(()) => {
                if handle.has_messages() {
                    let _ = crate::report::archive::write_error_archive(handle, &[], writer);
                }
            }
        }
        let _ = writer.flush();
    }
    // The run's end: a failed write of the report that the run went on after (SAM's records,
    // outfmt 11's 802.4 post, a write NCBI makes unchecked) ends it with exit status 6
    // (`ReportStream::end`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    match output.as_ref().and_then(|output| output.report_handle()) {
        Some(report) => report.end(result),
        None => result,
    }
}

/// The error archive of a run that stopped in `Run` before its output was opened (the taxid or
/// seqid list, the files of `-subject` and `-query`, the subjects): into the run's report stream
/// (`-out`, or standard output), as the other programs write it; nothing when `-out` cannot be
/// opened (NCBI's call swallows that).
fn write_run_error_archive(
    args: &BlastxArgs,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    error: &anyhow::Error,
) {
    crate::report::archive::write_run_error_archive(
        archive,
        error,
        args.out.as_deref(),
        args.program().app,
        &args.outfmt,
    );
}
/// NCBI searches a reader batch as a whole: it is not searched only when none of its contexts is
/// valid. The units of a batch are searched on their own, so a unit without a valid context is
/// marked skipped; `search_skipped` of all of them is set from the whole batch.
fn reader_batch_skipped(results: &mut [BatchResults]) {
    let skipped = results.iter().all(|results| results.search_skipped);
    for results in results {
        results.search_skipped = skipped;
    }
}

// No NCBI counterpart: how LOSAT schedules the search of a reader batch (NCBI's query batch,
// `BATCH_SIZE` letters). The search keeps units that end at the first query that brings them to
// 10002 letters (`batch_ranges` with the constant), whatever `BATCH_SIZE` is (the reader batch is
// one unit with `-use_sw_tback` and
// where the `-db_hard_mask` walk keeps a database sequence apart, `query_setup::unit_ranges`:
// there a unit cannot give the batch's rows alone): the flow and the waves schedule the units as
// they scheduled the batches of a run without `BATCH_SIZE`, and the report of a reader batch is
// written when its last unit is searched. The values that NCBI takes of the whole query batch
// (the split decision, the ungapped link cutoffs, the sum-statistics average length, the
// composition redo's minimum cutoff) are taken of the reader batch, not of the unit: phase 1
// prepares every unit of the batch and reduces them (`reader_batch.rs`), phase 2 searches the
// units with the result. The other values NCBI takes of the batch (the first valid context, the
// search-skipped flag) are taken by `ReaderBatchResults` below.
/// One unit of the search: `range` of a reader batch, which `last` ends.
#[cfg(feature = "parallel")]
#[derive(Clone)]
struct XUnit {
    batch: std::sync::Arc<Vec<FastaRecord>>,
    range: std::ops::Range<usize>,
    last: bool,
    /// The places the unit takes in the flow (`x_flow`, `query_setup::unit_places`): the search
    /// units that `batch_ranges` makes of its letters, more than one only for a reader batch of
    /// more than one such unit searched whole (`query_setup::searches_batch_whole`), whose scan
    /// holds a lookup table and the workers' diagonal tables of all its letters (its batch end
    /// holds neither: the flow counts the places until the scan ends); 1 for every other unit.
    places: usize,
    /// Phase 1 of the unit's reader batch when the batch has several units (or, in the capped batch
    /// flow, `LOSAT_X_BXCAPFILL`, is the unit itself), and the unit's place in it. `None`: the unit
    /// is the whole reader batch and prepares itself when it is searched.
    prep: Option<(std::sync::Arc<XReaderPrep>, usize)>,
}

/// Phase 1 of a reader batch of several units (`reader_batch.rs`), or of one unit prepared ahead
/// (`LOSAT_X_BXCAPFILL`): the units' preparations, and (the flow) the searches that wait for them.
#[cfg(feature = "parallel")]
struct XReaderPrep {
    /// The batch's values that follow from its records; each unit is prepared with them. `None`:
    /// a reader batch of one unit prepared ahead of its search (`LOSAT_X_BXCAPFILL`), which has no
    /// shape (`reader_batch::prepare_lone_unit`).
    layout: Option<std::sync::Arc<ReaderBatchShape>>,
    /// The units' preparations, from the end of phase 1 until each unit's search takes its own.
    /// All `None` if phase 1 failed: each unit is then prepared again when it is searched
    /// (`XUnit::take_prep`), and the first one whose preparation fails raises the error there (a
    /// reader batch with a search error writes nothing, so the values of the units before it
    /// are not used).
    slots: Vec<std::sync::Mutex<Option<UnitPrep>>>,
    /// The flow's tasks of phase 1 not yet ended, and whether one failed.
    remaining: std::sync::atomic::AtomicUsize,
    failed: std::sync::atomic::AtomicBool,
    /// Whether phase 1 has ended, and the units whose search was due before it ended (the flow:
    /// number, unit, searched alone).
    gate: std::sync::Mutex<(bool, Vec<(usize, XUnit, bool)>)>,
}

#[cfg(feature = "parallel")]
impl XReaderPrep {
    /// The end of phase 1: the batch's shape is reduced and attached to every preparation (or,
    /// if a unit failed, no unit keeps one), and the searches that waited are handed back.
    fn finish(&self) -> Vec<(usize, XUnit, bool)> {
        use std::sync::atomic::Ordering;
        let mut slots: Vec<_> = self
            .slots
            .iter()
            .map(|slot| slot.lock().expect("a unit's preparation"))
            .collect();
        if self.failed.load(Ordering::Acquire) {
            slots.iter_mut().for_each(|slot| **slot = None);
        } else if let Some(layout) = &self.layout {
            let shape = ReaderBatchShape::reduce(
                layout,
                slots
                    .iter()
                    .map(|slot| slot.as_ref().expect("a prepared unit")),
            );
            attach(
                slots
                    .iter_mut()
                    .map(|slot| slot.as_mut().expect("a prepared unit")),
                shape,
            );
        }
        drop(slots);
        let mut gate = self.gate.lock().expect("the reader batch's gate");
        gate.0 = true;
        std::mem::take(&mut gate.1)
    }
}

#[cfg(feature = "parallel")]
impl XUnit {
    /// The units of a reader batch, in order (the last one marked); a copy of the batch is
    /// shared by them. A batch of several units gets its phase 1 (`prepare_now`, or the flow's
    /// tasks), which its units' searches take; with `ahead` (the capped batch flow,
    /// `LOSAT_X_BXCAPFILL`) a batch of one unit of at most two search units' letters gets one too
    /// (the flow's task, without a shape). A longer batch (one long query, or a reader batch
    /// searched whole) prepares itself when it is searched, as before: preparations held ahead are
    /// bounded by letters, not only by the flow's count of unwritten batches.
    fn split(
        queries: &[FastaRecord],
        options: &super::args::ResolvedOptions,
        subjects: Subjects<'_>,
        ahead: bool,
    ) -> Vec<XUnit> {
        let batch = std::sync::Arc::new(queries.to_vec());
        let db = subjects.seqdb();
        let ranges = super::query_setup::unit_ranges(&batch, options, db);
        let count = ranges.len();
        let places = super::query_setup::unit_places(&batch, options, db);
        let ahead = ahead
            && count == 1
            && batch.iter().map(|q| q.sequence.len()).sum::<usize>() <= 2 * BATCH_SIZE;
        let prep = (count > 1 || ahead).then(|| {
            std::sync::Arc::new(XReaderPrep {
                layout: (count > 1)
                    .then(|| std::sync::Arc::new(ReaderBatchShape::layout(&batch, options))),
                slots: (0..count).map(|_| std::sync::Mutex::new(None)).collect(),
                remaining: std::sync::atomic::AtomicUsize::new(count),
                failed: std::sync::atomic::AtomicBool::new(false),
                gate: std::sync::Mutex::new((false, Vec::new())),
            })
        });
        ranges
            .into_iter()
            .enumerate()
            .map(|(index, range)| XUnit {
                batch: std::sync::Arc::clone(&batch),
                range,
                last: index + 1 == count,
                places,
                prep: prep
                    .as_ref()
                    .map(|prep| (std::sync::Arc::clone(prep), index)),
            })
            .collect()
    }

    /// Phase 1 of the units' reader batch (`units` from `split`), all at once by `prepare`.
    fn prepare_now(
        units: &[XUnit],
        prepare: &dyn Fn(&[FastaRecord], &[std::ops::Range<usize>]) -> Result<Vec<UnitPrep>>,
    ) {
        let Some((prep, _)) = units.first().and_then(|unit| unit.prep.as_ref()) else {
            return;
        };
        let ranges: Vec<_> = units.iter().map(|unit| unit.range.clone()).collect();
        if let Ok(preps) = prepare(&units[0].batch, &ranges) {
            for (slot, unit) in prep.slots.iter().zip(preps) {
                *slot.lock().expect("a unit's preparation") = Some(unit);
            }
        }
        prep.gate.lock().expect("the reader batch's gate").0 = true;
    }

    /// The flow's task of phase 1 for this unit: prepares it by `prepare` (with the batch's layout,
    /// or none for a batch of one unit prepared ahead); the last task of the reader batch ends
    /// phase 1 and returns the searches that waited for it.
    fn prepare_task(
        &self,
        prepare: &(dyn Fn(&[FastaRecord], Option<&std::sync::Arc<ReaderBatchShape>>) -> Result<UnitPrep>
              + Sync),
    ) -> Vec<(usize, XUnit, bool)> {
        use std::sync::atomic::Ordering;
        let Some((prep, position)) = self.prep.as_ref() else {
            return Vec::new();
        };
        // A panic is a failure of phase 1: the unit prepares itself again when it is searched,
        // and its search raises the panic where the unit is written. (With `panic = "abort"`, the
        // release profile, the process ends at the first panic instead, which may be before the
        // batches ahead of this one are written.)
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            prepare(self.queries(), prep.layout.as_ref())
        })) {
            Ok(Ok(unit)) => {
                *prep.slots[*position].lock().expect("a unit's preparation") = Some(unit)
            }
            _ => prep.failed.store(true, Ordering::Release),
        }
        if prep.remaining.fetch_sub(1, Ordering::AcqRel) == 1 {
            prep.finish()
        } else {
            Vec::new()
        }
    }

    /// The unit, if its search can start now: a unit of a reader batch whose phase 1 has not
    /// ended waits for it (number `index`, searched `alone`), and its search is started when
    /// phase 1 ends.
    fn ready(self, index: usize, alone: bool) -> Option<XUnit> {
        let Some((prep, _)) = self.prep.as_ref() else {
            return Some(self);
        };
        let prep = std::sync::Arc::clone(prep);
        let mut gate = prep.gate.lock().expect("the reader batch's gate");
        if gate.0 {
            return Some(self);
        }
        gate.1.push((index, self, alone));
        None
    }

    /// The unit's phase 1 preparation, once. If phase 1 failed, the unit of a batch of several is
    /// prepared again as phase 1 prepares it, after the split sizes that NCBI reads before the
    /// setup (with the reader batch's query count): the error is the reader batch's, as with one
    /// thread (`search::search_core`).
    fn take_prep(
        &self,
        options: &super::args::ResolvedOptions,
        subjects: Subjects<'_>,
    ) -> Result<Option<UnitPrep>> {
        let Some((prep, position)) = self.prep.as_ref() else {
            return Ok(None);
        };
        let taken = prep.slots[*position]
            .lock()
            .expect("a unit's preparation")
            .take();
        match (taken, &prep.layout) {
            (Some(unit), _) => Ok(Some(unit)),
            (None, Some(layout)) => {
                super::split::split_sizes(layout.query_count)?;
                prepare_unit(self.queries(), layout, options, subjects).map(Some)
            }
            (None, None) => Ok(None),
        }
    }

    fn queries(&self) -> &[FastaRecord] {
        &self.batch[self.range.clone()]
    }
}

/// The results of the units of a reader batch searched so far. At the batch's last unit they are
/// handed over as the results of the reader batch: `query_ordinal` counts from the reader
/// batch's first query, and `search_skipped` is set for all of them when no unit had a valid
/// context (NCBI searches the batch, or does not, as a whole).
#[cfg(feature = "parallel")]
#[derive(Default)]
struct ReaderBatchResults {
    results: Vec<BatchResults>,
}

#[cfg(feature = "parallel")]
impl ReaderBatchResults {
    fn add(
        &mut self,
        start: usize,
        last: bool,
        mut unit: Vec<BatchResults>,
    ) -> Option<Vec<BatchResults>> {
        for results in &mut unit {
            results.query_ordinal += start;
            // The report reads the contexts of the prepared queries and nothing of their
            // residues, which are not needed once the unit is searched; the results of a unit
            // wait here for the last unit of the batch.
            results.prepared.sequence_start = Default::default();
            results.prepared.sequence_start_nomask = Vec::new();
            results.prepared.lookup_segments = Vec::new();
        }
        self.results.append(&mut unit);
        if !last {
            return None;
        }
        let mut results = std::mem::take(&mut self.results);
        reader_batch_skipped(&mut results);
        Some(results)
    }
}

/// A unit's search in the flow, or the panic it ended with (raised again where it is written).
#[cfg(feature = "parallel")]
type XSearched = std::thread::Result<Result<Vec<BatchResults>>>;

// EXPERIMENT (LOSAT_X_BXFLOW): the reading loop of `run` with every query batch searched as a task
// of its own (see the call in `run`). `search` searches one batch (the waves' function; `alone`:
// with the pool inside), and calls its third argument when the batch's scan has ended (before its
// redo and traceback, `runtime::x_search_unit_in_pool`), `write_batch` writes one batch's reports
// (or ends the run at its error),
// `write_warning` writes the bytes of one reader warning. A batch is spawned once `lookahead`
// batches follow it and while fewer than `max_live` are spawned and not yet searched (by the
// reading thread or by a search that ends); the batches still held when the input ends are
// searched alone. At most `bound` batches are read and not yet written. `split` makes a reader
// batch its units (the flow's batches); a reader batch of several units (in the capped flow with
// `LOSAT_X_BXCAPFILL`, every reader batch) is prepared by `prepare` (phase 1, one task per unit)
// before any of its units is searched. Returns the reader's error, if any (the reading stops at
// the first batch whose search or write fails).
// No NCBI counterpart: scheduling of the batch searches only (NCBI's -mt_mode 1 runs batches as
// nodes and prints them in order, blastx_app.cpp:345-357, cited in `run`); every value written
// is computed by the same calls as without the switch, in the same order of writing.
#[cfg(feature = "parallel")]
#[allow(clippy::too_many_arguments)]
fn x_flow(
    bound: usize,
    lookahead: usize,
    max_live: usize,
    max_places: usize,
    redo_board: Option<&std::sync::Arc<super::runtime::x_redo_board::XRedoBoard>>,
    read: &mut QueryBatchReader<'_>,
    split: &dyn Fn(&[FastaRecord]) -> Vec<XUnit>,
    prepare: &(dyn Fn(&[FastaRecord], Option<&std::sync::Arc<ReaderBatchShape>>) -> Result<UnitPrep>
          + Sync),
    search: &(dyn Fn(&XUnit, bool, &dyn Fn()) -> Result<Vec<BatchResults>> + Sync),
    write_unit: &mut dyn FnMut(
        &[FastaRecord],
        usize,
        bool,
        Result<Vec<BatchResults>>,
    ) -> Result<()>,
    write_warning: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> Result<()> {
    use super::x_timing::Run as XRun;
    use std::cell::{Cell, RefCell};
    use std::collections::{BTreeMap, VecDeque};
    use std::sync::mpsc;
    // A reader event, written in the reader's order: a warning's bytes, or a unit by its number.
    enum XEvent {
        Warn(Vec<u8>),
        Batch(usize, XUnit),
    }
    struct XState {
        events: VecDeque<XEvent>,
        searched: BTreeMap<usize, XSearched>,
        read: usize,
        unwritten: usize,
    }
    // Units read and not yet spawned (the newest `lookahead` until the end of the input), in
    // reader order, the number spawned and not yet searched (at most `max_live`; a unit that
    // waits for its reader batch's phase 1 is spawned), and the places (`XUnit::places`) of those
    // whose scan has not ended (a unit gives back its places at its batch end, `spawn_search`).
    struct XHeld {
        batches: VecDeque<(usize, XUnit)>,
        live: usize,
        places: usize,
        ended: bool,
        // The writing ended (at the end, at an error, or at a panic it raises again): spawn no more.
        stopped: bool,
    }
    struct XLaunch<'f> {
        held: std::sync::Mutex<XHeld>,
        lookahead: usize,
        max_live: usize,
        max_places: usize,
        redo_board: Option<&'f std::sync::Arc<super::runtime::x_redo_board::XRedoBoard>>,
        search: &'f (dyn Fn(&XUnit, bool, &dyn Fn()) -> Result<Vec<BatchResults>> + Sync),
    }
    impl XLaunch<'_> {
        // The held units; a panic elsewhere cannot leave them unusable (nothing panics while
        // they are locked, and a search's result must still be sent).
        fn held(&self) -> std::sync::MutexGuard<'_, XHeld> {
            self.held
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
        }

        // Spawns the held units beyond the newest `lookahead` (all of them at the end of the
        // input, then searched alone) while fewer than `max_live` are spawned and unsearched,
        // and a unit of several places (`XUnit::places`) while its places and those of the
        // spawned units still scanning are at most `max_places`, or none is scanning: a reader
        // batch searched whole takes the places of the units the split would make of it, so
        // that the letters scanned at a time (each scan holds a lookup table and diagonal tables
        // of its letters) stay those of the split's units (one place each), and one of more
        // places than `max_places` is scanned with no other unit. Its batch end (the redo and
        // the traceback) holds none of those tables, and leaves the threads it does not use to
        // the next unit's scan (`spawn_search`). A unit of a reader batch whose phase 1 has not
        // ended is searched when it ends.
        fn release<'s>(
            &'s self,
            scope: &rayon::Scope<'s>,
            sender: &mpsc::Sender<(usize, XSearched)>,
        ) {
            loop {
                let next = {
                    let mut held = self.held();
                    let keep = if held.ended { 0 } else { self.lookahead };
                    let fits = held.batches.front().is_some_and(|(_, unit)| {
                        unit.places <= 1
                            || held.places == 0
                            || held.places + unit.places <= self.max_places
                    });
                    if !held.stopped
                        && held.batches.len() > keep
                        && held.live < self.max_live
                        && fits
                    {
                        held.live += 1;
                        let places = held.batches.front().map_or(1, |(_, unit)| unit.places);
                        held.places += places;
                        let alone = held.ended;
                        held.batches
                            .pop_front()
                            .map(|(index, unit)| (index, unit, alone))
                    } else {
                        None
                    }
                };
                let Some((index, unit, alone)) = next else {
                    break;
                };
                if alone {
                    super::x_timing::run_add(XRun::FlowAlone, 1);
                }
                if let Some(unit) = unit.ready(index, alone) {
                    self.spawn_search(scope, sender, index, unit, alone);
                }
            }
        }

        // Spawns the search of unit `index`, spawned by `release`. The search gives back the
        // unit's places when its scan ends and spawns again (the units that wait for places
        // start their scans beside its batch end), sends its result (or panic) once and then
        // spawns again, so a place freed by a search is filled without waiting for the writing
        // thread. A unit whose phase 1 ends after the writing ended is not searched.
        fn spawn_search<'s>(
            &'s self,
            scope: &rayon::Scope<'s>,
            sender: &mpsc::Sender<(usize, XSearched)>,
            index: usize,
            unit: XUnit,
            alone: bool,
        ) {
            {
                let mut held = self.held();
                if held.stopped {
                    held.live -= 1;
                    held.places -= unit.places;
                    return;
                }
            }
            let sender = sender.clone();
            // Mark this batch as waiting to start so active redo helpers yield the pool to it
            // (`x_redo_board::XStartingBatch`); dropped as soon as a worker begins the task.
            let starting = self.redo_board.map(|board| board.begin_starting_batch());
            scope.spawn(move |scope| {
                drop(starting);
                // The places are given back once: at the end of the scan, or with the search
                // (a batch without a valid context, or an error before its batch end).
                let given = std::cell::Cell::new(false);
                let scan_end = || {
                    if !given.replace(true) {
                        self.held().places -= unit.places;
                        self.release(scope, &sender);
                    }
                };
                let searched = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    (self.search)(&unit, alone, &scan_end)
                }));
                {
                    let mut held = self.held();
                    held.live -= 1;
                    if !given.get() {
                        held.places -= unit.places;
                    }
                }
                // The receiver is gone only when the run already ended at an error.
                let _ = sender.send((index, searched));
                crate::utils::threading::x_flow_wake();
                self.release(scope, &sender);
            });
            crate::utils::threading::x_flow_wake();
        }
    }
    debug_assert!(rayon::current_thread_index().is_some());
    debug_assert!(lookahead < bound);
    let launch = XLaunch {
        held: std::sync::Mutex::new(XHeld {
            batches: VecDeque::new(),
            live: 0,
            places: 0,
            ended: false,
            stopped: false,
        }),
        lookahead,
        max_live,
        max_places,
        redo_board,
        search,
    };
    // Marks the writing ended when the scope's body returns or unwinds, before the scope waits
    // for the searches it spawned: the searches that end then spawn no more.
    struct XStop<'a, 'f>(&'a XLaunch<'f>);
    impl Drop for XStop<'_, '_> {
        fn drop(&mut self) {
            self.0.held().stopped = true;
        }
    }
    rayon::in_place_scope(|scope| {
        let _stop = XStop(&launch);
        let (sender, receiver) = mpsc::channel::<(usize, XSearched)>();
        let state = RefCell::new(XState {
            events: VecDeque::new(),
            searched: BTreeMap::new(),
            read: 0,
            unwritten: 0,
        });
        let failed = Cell::new(false);
        let release = || launch.release(scope, &sender);
        // Writes the events at the front whose batches are searched; then, until fewer than
        // `bound` batches are unwritten (or, with `all`, until every event is written), runs a
        // pending task or waits for a result, and writes again.
        let mut write = |all: bool| -> Result<()> {
            loop {
                {
                    let mut state = state.borrow_mut();
                    while let Ok((index, searched)) = receiver.try_recv() {
                        state.searched.insert(index, searched);
                    }
                }
                loop {
                    let event = {
                        let mut state = state.borrow_mut();
                        let ready = match state.events.front() {
                            Some(XEvent::Warn(_)) => true,
                            Some(XEvent::Batch(index, _)) => state.searched.contains_key(index),
                            None => false,
                        };
                        if ready {
                            state.events.pop_front()
                        } else {
                            None
                        }
                    };
                    let x_t = super::x_timing::lap();
                    match event {
                        None => break,
                        Some(XEvent::Warn(bytes)) => write_warning(&bytes)?,
                        Some(XEvent::Batch(index, unit)) => {
                            let searched = {
                                let mut state = state.borrow_mut();
                                state.unwritten -= 1;
                                state.searched.remove(&index).expect("a searched batch")
                            };
                            match searched {
                                Ok(results) => {
                                    write_unit(&unit.batch, unit.range.start, unit.last, results)?
                                }
                                Err(panic) => std::panic::resume_unwind(panic),
                            }
                        }
                    }
                    super::x_timing::run(XRun::Render, x_t);
                }
                {
                    let state = state.borrow();
                    if (all && state.events.is_empty()) || (!all && state.unwritten < bound) {
                        return Ok(());
                    }
                }
                let x_t = super::x_timing::lap();
                let seen = crate::utils::threading::x_flow_seq();
                if let Some(rayon::Yield::Executed) = rayon::yield_now() {
                    let x_ns = super::x_timing::run(XRun::FlowJobTime, x_t);
                    super::x_timing::run_add(XRun::FlowJobs, 1);
                    super::x_timing::run_add(XRun::Search, x_ns);
                } else {
                    // No task is pending now: the unwritten batches are searched on other
                    // threads (each sends its result once). Wait on the flow wakeup signal so
                    // newly spawned build/scan/prepare work or a finished batch wakes this
                    // worker immediately instead of polling on a 1 ms timer.
                    let mut got = None;
                    crate::utils::threading::x_flow_wait(seen, || {
                        if let Ok(item) = receiver.try_recv() {
                            got = Some(item);
                            true
                        } else {
                            false
                        }
                    });
                    if let Some((index, searched)) = got {
                        state.borrow_mut().searched.insert(index, searched);
                    }
                    let x_ns = super::x_timing::run(XRun::FlowBlocked, x_t);
                    super::x_timing::run_add(XRun::Search, x_ns);
                }
            }
        };
        let parsed = read(
            &mut |queries| {
                if queries.is_empty() {
                    return Err(engine("Empty CBlastQueryVector"));
                }
                // The reader batch enters the flow as its units (`XUnit::split`), each as a
                // batch of a run without `BATCH_SIZE` does; the bound counts units. A
                // reader batch of several units (in the capped flow with LOSAT_X_BXCAPFILL, every
                // reader batch) is prepared first (phase 1) by one task per unit,
                // beside the searches of the batches before it, while this thread reads on: the
                // last task ends phase 1 and starts the searches that were due before it ended
                // (no thread waits for phase 1).
                let units = split(queries);
                if units.first().is_some_and(|unit| unit.prep.is_some()) {
                    for unit in &units {
                        let (unit, sender, launch) = (unit.clone(), sender.clone(), &launch);
                        scope.spawn(move |scope| {
                            for (index, unit, alone) in unit.prepare_task(prepare) {
                                launch.spawn_search(scope, &sender, index, unit, alone);
                            }
                        });
                    }
                    crate::utils::threading::x_flow_wake();
                }
                for unit in units {
                    {
                        let mut state = state.borrow_mut();
                        let index = state.read;
                        state.read += 1;
                        state.unwritten += 1;
                        state.events.push_back(XEvent::Batch(index, unit.clone()));
                        let mut held = launch.held();
                        held.batches.push_back((index, unit));
                    }
                    super::x_timing::run_add(XRun::FlowBatches, 1);
                    release();
                    let written = write(false);
                    if written.is_err() {
                        failed.set(true);
                        return written;
                    }
                }
                Ok(())
            },
            &mut |bytes: &[u8]| {
                state
                    .borrow_mut()
                    .events
                    .push_back(XEvent::Warn(bytes.to_vec()));
                Ok(())
            },
        );
        if !failed.get() {
            // The end of the input: the held batches (the last of the input) are searched alone,
            // side by side.
            launch.held().ended = true;
            release();
            write(true)?;
        }
        parsed
    })
}

/// The formatting handler's warnings of a BLASTX run with output format `outfmt`
/// (`ReportCounts::warnings`).
pub(crate) fn warnings_of(args: &BlastxArgs, outfmt: i32) -> Vec<u8> {
    crate::blastinput::report_counts::report_counts_from(
        args.formatting.hitlist_start_count(),
        outfmt,
        super::args::max_target_seqs_count(args.max_target_seqs),
        args.num_descriptions,
        args.num_alignments,
    )
    .warnings_with(
        args.app_name(),
        outfmt,
        args.num_descriptions.is_some(),
        &args.formatting,
    )
}

#[cfg(test)]
#[path = "native_archive_error_tests.rs"]
mod archive_error_tests;

#[cfg(all(test, feature = "parallel"))]
#[path = "native_reader_batch_tests.rs"]
mod reader_batch_tests;
