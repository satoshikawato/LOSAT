//! Five parts of a BLASTX run (`native::run_inner`), each called once at its place: the set-up of
//! the run's options, with the search strategy file and the requests of the BLAST archive and of
//! the search strategy (`RunSetup::open`), the read of the `-subject` file (`read_subjects`), the
//! handlers of the query and formatting options (`OptionHandlers::run`), the open of the database
//! of `-db` (`open_database`), and the BLAST archive of one query batch (`ArchiveBatch::write`,
//! outfmt 11).
//!
//! The NCBI reference for the set-up of the options (`CBlastAppArgs::SetOptions`, whose argument
//! handlers process the options and read the `-subject` file) is at `RunSetup::open`.
//!
//! This module is a child of `native` for the functions of that file it calls (`reported_error`,
//! `archive_error`, `batch_titles`, `warnings_of`, `ReportedAsks`, `check_subject_finds`). Each
//! function is the statements of `run_inner` at its place, in their order.

use super::{archive_error, batch_titles, reported_error, warnings_of, ReportedAsks};
use crate::algorithm::blastx::args::{
    BlastxArgs, ProgramName, ResolvedOptions, SemanticOptionsError,
};
use crate::algorithm::blastx::database::{BlastxDatabase, ReportedSubjects};
use crate::algorithm::blastx::input::FastaRecord;
use crate::algorithm::blastx::input_source::from_upper;
use crate::algorithm::blastx::runtime::BatchResults;
use crate::algorithm::blastx::subjects::Subjects;
use crate::algorithm::blastx::{archive, seqalign};
use crate::blastinput::app::{self, EarlyFormat, FormatChoice, Program};
use crate::blastinput::fasta_reader;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::query_batch::QueryScopes;
use crate::blastinput::report_counts::HandlerLines;
use crate::blastinput::seq_range::{parse_optional_range, RangeRole, SequenceRange};
use crate::report::archive::read::import::ImportRun;
use crate::report::archive::requests::RunRequests;
use crate::report::archive::strategy::StrategyExport;
use crate::report::archive::ArchiveHandle;
use crate::report::html_ids::HtmlLinks;
use crate::report::pairwise::PairwiseDatabase;
use crate::seqid::id_scope::IdScope;
use anyhow::Result;
use std::{cell::RefCell, io::Write, sync::Arc};

/// What the set-up of the run keeps for the rest of `run_inner`: the `-outfmt` choice, the
/// requests of the BLAST archive (outfmt 11) and of the search strategy
/// (`-export_search_strategy`), which the caller's slots hold too, and the run's options
/// (`BlastxArgs::resolve`; a semantic error is raised later, where NCBI's handlers raise it).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3629-3630
pub(super) struct RunSetup {
    pub(super) choice: EarlyFormat,
    pub(super) archive: Option<ArchiveHandle>,
    pub(super) strategy: Option<StrategyExport>,
    pub(super) resolution: Result<ResolvedOptions>,
}

impl RunSetup {
    /// Open the search strategy file, parse `-outfmt`, make the requests of the BLAST archive and
    /// of the search strategy (written to `archive_slot` and `strategy_slot` at once), resolve the
    /// options, look for an ungapped search's matrix file and check `-num_threads`. An error of
    /// `resolve` that is not a semantic one is returned here.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3584-3585
    pub(super) fn open(
        args: &BlastxArgs,
        settings: &ApplicationSettings,
        program: ProgramName,
        archive_slot: &mut Option<ArchiveHandle>,
        strategy_slot: &mut Option<StrategyExport>,
    ) -> Result<Self> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3631-3639
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
        // `ArchiveFormatRequested` parses `-outfmt` (blast_args.cpp:2745-2748) before the
        // option handlers run, with NCBI's errors; a format that NCBI runs and LOSAT does not
        // write is rejected there too. The custom tabular fields are read as NCBI reads them
        // (`ResolvedOptions::tabular`).
        // `GetExportSearchStrategyStream` comes first: it creates the search strategy file
        // (`strategy::open_strategy_file`), which an error after it leaves empty; with it, or with
        // an imported strategy, a value that does not parse is left to the formatting handler
        // (`app::early_format_choice`).
        let strategy_file = crate::report::archive::strategy::open_strategy_file(
            args.export_search_strategy.as_deref(),
            program.refusal,
        )?;
        let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt);
        let choice = app::early_format_choice(
            &outfmt_bytes,
            strategy_file.is_some() || args.import.is_some(),
        )?;
        let format = choice.report_format(Program::Blastx, args.out.as_deref())?;
        // The BLAST archive (outfmt 11): its request, before anything is read or written.
        // The error archives follow the `-outfmt` text (`writes_error_archive`).
        // The run's options handle, which its archive and its search strategy share.
        let options_handle = crate::report::archive::OptionsHandle::default();
        let archive = archive::handle_for(
            args,
            format == Some(app::ReportFormat::ArchiveFormat),
            &options_handle,
        )
        .map(|handle| handle.with_outfmt_text(&outfmt_bytes));
        archive_slot.clone_from(&archive);
        // The search strategy's request, with the archive's options handle.
        let strategy = strategy_file.map(|file| {
            crate::report::archive::strategy::StrategyExport::for_args(
                args,
                file,
                choice.number(),
                &options_handle,
            )
        });
        strategy_slot.clone_from(&strategy);
        // Preserve explicit product refusals; defer supported semantic failures
        // until subject and standard query/output streams have been extracted.
        // A deferred `-outfmt` value is read again by the formatting handler (`at_formatting_handler`),
        // which fails with NCBI's error after the errors of the arguments that come before it.
        let mut resolution = match &choice {
            EarlyFormat::Deferred => Err(SemanticOptionsError::from(String::new()).into()),
            EarlyFormat::Parsed(_) => match args.resolve() {
                Err(error) if error.downcast_ref::<SemanticOptionsError>().is_none() => {
                    return Err(error)
                }
                resolution => resolution,
            },
        };
        // An ungapped search's `-matrix` that NCBI's tables do not have is looked for as a file when
        // NCBI sets up a query batch (`ApplicationSettings::matrix_file`): the first batch is refused
        // then (`query_setup::matrix_error_message`), and a run without a batch reads no file.
        if let Ok(options) = &mut resolution {
            options.find_matrix_file(&settings.matrix_search)?;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3157-3165
        // Existing LOSAT search-scoped pool validates the explicit thread contract
        // before input/output side effects; serial WASI remains explicitly serial.
        crate::utils::threading::validate_threads(args.num_threads as usize)?;
        Ok(RunSetup {
            choice,
            archive,
            strategy,
            resolution,
        })
    }
}

/// What the read of the `-subject` file reads: the run's arguments and settings (the data
/// loaders), the id scope of `-parse_deflines`, the open subject file (`None` with `-db`), the
/// requests of the BLAST archive and of the search strategy (which keep each record's definition
/// line), the run's standard error (the reader's warnings) and the function that writes an error's
/// archive (`early_archive_error`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2525-2527
pub(super) struct SubjectRead<'a> {
    pub(super) args: &'a BlastxArgs,
    pub(super) settings: &'a ApplicationSettings,
    pub(super) id_scope: &'a Option<Arc<IdScope>>,
    pub(super) subject_file: Option<crate::blastinput::input_files::InputFile>,
    pub(super) archive: &'a Option<ArchiveHandle>,
    pub(super) strategy: &'a Option<StrategyExport>,
    pub(super) stderr: &'a mut dyn Write,
    pub(super) early_archive_error: &'a dyn Fn(anyhow::Error) -> anyhow::Error,
}

/// Parse `-subject_loc` and read the records of the `-subject` file (none with `-db`); returns the
/// interval and the records, not yet cut to it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2463-2465
pub(super) fn read_subjects(
    input: SubjectRead<'_>,
) -> Result<(Option<SequenceRange>, Vec<FastaRecord>)> {
    let SubjectRead {
        args,
        settings,
        id_scope,
        subject_file,
        archive,
        strategy,
        stderr,
        early_archive_error,
    } = input;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2540-2556
    // The handler of the database arguments reads `-subject_loc` after it opened the subject
    // file, and then the subjects, one record at a time: a record whose interval starts more
    // than one letter past its end stops the reading there (`seq_range::record_cut`), so the
    // reader hands over each record as it closes (a batch of 0 letters) and no warning of a
    // later record is written.
    let subject_range = crate::blastinput::seq_range::parse_optional_range(
        args.subject_loc.as_deref(),
        crate::blastinput::seq_range::RangeRole::Subject,
    )
    .map_err(early_archive_error)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:221-247
    // The subjects are read as the other programs' are (`fasta_reader::read_subjects_upper`), each
    // record's messages as it is read, and each is given its BLASTX form as it is read.
    let subjects = match subject_file {
        Some(subject_file) => {
            let mut source = fasta_reader::FastaInputSource::from_file(
                subject_file,
                fasta_reader::ReaderConfig::subject(
                    args.program().refusal,
                    true,
                    settings.data_loaders,
                )
                .with_record_files(crate::api::input::RecordFiles::new(
                    archive.is_some(),
                    strategy.is_some(),
                ))
                .with_parse_deflines(args.parse_deflines),
            );
            source.set_id_scope(id_scope.clone());
            fasta_reader::read_subjects_upper(
                &mut source,
                subject_range.as_ref(),
                args.lcase_masking,
                &mut |message| stderr.write_all(message),
                |record, masks| Ok(from_upper(record, masks)),
            )
            .map_err(early_archive_error)?
        }
        None => Vec::new(),
    };
    Ok((subject_range, subjects))
}

/// What the handlers of the query and formatting options give the rest of `run_inner`: the
/// `-outfmt` choice, the query interval (`-query_loc`, or an imported strategy's) and the links of
/// `-html`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:104-126
pub(super) struct OptionHandlers {
    pub(super) choice: FormatChoice,
    pub(super) query_range: Option<SequenceRange>,
    pub(super) html: Option<Arc<HtmlLinks>>,
}

impl OptionHandlers {
    /// Run the handlers in NCBI's order: the filtering options' error, the query options', then
    /// the formatting handler's errors for `-outfmt` and its warnings, then the index arguments'
    /// error and the warnings of an imported strategy. The lines go to the run's standard error
    /// `stderr` and to its BLAST archive `archive`. `choice` is the early reading of the `-outfmt`
    /// text `outfmt`: a value that it left to this handler (`EarlyFormat::Deferred`) fails here.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2975-2977
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:110-126
    pub(super) fn run(
        args: &BlastxArgs,
        choice: &EarlyFormat,
        outfmt: &[u8],
        stderr: &mut dyn Write,
        archive: Option<&ArchiveHandle>,
    ) -> Result<OptionHandlers> {
        // The formatting handler raises NCBI's errors for the formats of other programs (SAM,
        // AIRR rearrangement, FASTA) before its warning. The deferred errors of `resolve` are
        // those of the composition-based statistics handler and of `Validate`, which come later.
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1995-1999
        // The query options handler comes before the genetic code and formatting handlers
        // (blastx_args.cpp:104-115). LOSAT's own refusals of option values come earlier (NCBI's
        // argument reader, `cli::reader`, and `resolve`).
        // The filtering handler comes before the query options handler (blastx_args.cpp:87-107):
        // NCBI's error of `-seg` first (`local::check_filtering`).
        crate::algorithm::blastx::local::check_filtering(args)?;
        // An imported strategy's query range stands for `-query_loc`'s (`import::apply`).
        let query_range = match args.import.as_ref().and_then(|import| import.query_range) {
            Some(range) => Some(range),
            None => parse_optional_range(args.query_loc.as_deref(), RangeRole::Query)?,
        };
        let choice = choice.at_formatting_handler(outfmt)?;
        app::formatting_handler_check_of_run(&choice, args.app(), Program::Blastx)?;
        let html = app::html_links(
            args.html,
            args.app_request_kind(),
            args.request_kind(),
            args.database_name().as_deref(),
            &[choice.number],
        )?;
        // The warnings of the hit list size and of an ignored -num_descriptions
        // (`blastinput::report_counts`).
        let lines = HandlerLines {
            shown: warnings_of(args, choice.number),
            saved: None,
        };
        ImportRun::write_handler_lines(args.import.as_ref(), &lines, &mut *stderr, archive)?;
        // The index arguments' error and the warnings for the options that an imported strategy
        // replaces come after the formatting handler's (`ImportRun::after_database`).
        ImportRun::after_database(args.import.as_ref(), &mut *stderr)?;
        Ok(OptionHandlers {
            choice,
            query_range,
            html,
        })
    }
}

/// Open the database of `-db` (`None` without one) once the options are processed: restricted to
/// the taxid or seqid list `list`, its posts written to `stderr` (and the message log of the BLAST
/// archive `archive`), its list and statistics noted in the requests of the archive and of the
/// search strategy `strategy`, with the scope's flags of the command line's format `outfmt_bytes`
/// (its report sums are checked where the formatter opens each name, `run_inner`).
pub(super) fn open_database(
    args: &BlastxArgs,
    settings: &ApplicationSettings,
    list: Option<&crate::seqdb::DbList>,
    (stderr, archive, strategy): (
        &mut dyn Write,
        Option<&ArchiveHandle>,
        Option<&StrategyExport>,
    ),
    program: ProgramName,
    options: &ResolvedOptions,
    outfmt_bytes: &[u8],
) -> Result<Option<BlastxDatabase>> {
    let Some(name) = args.database_name() else {
        return Ok(None);
    };
    let (keeps_scope, separate_xml2) =
        crate::report::db_subject::FormatThrow::scope_flags(Some(outfmt_bytes));
    let database = BlastxDatabase::open_restricted(
        &name,
        settings,
        list,
        args.db_mask.option().as_ref(),
        &mut crate::report::archive::RunDiagnostics::new(&mut *stderr, archive),
        program,
    )?
    .reading_tax_names(
        crate::algorithm::common::database::TaxNameReads::NONE.of_formats([outfmt_bytes]),
    )
    .showing_gis(args.show_gis)
    .after_calls(args.first_query_ordinal > 0)
    .keeping_scope(
        keeps_scope,
        separate_xml2,
        crate::report::db_subject::FormatThrow::record_keeps_scope(std::iter::once(
            crate::utils::os_bytes::os_str_bytes(&args.outfmt),
        )),
    );
    // RPSTBLASTN: each batch's `EffectiveSearchSpace` option is its last search unit's own
    // (`BatchResults::request_space`), and its units read `-dbsize` themselves
    // (`rps_search::volumes::RpsUnits`): no program of RPS-BLAST takes a list.
    let rps = options.rpstblastn.is_some();
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:99-174
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    let mt_stop = !rps
        && crate::algorithm::common::database::ncbi_mt_splits_db(
            options.num_threads.max(1) as usize,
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
    Ok(Some(database))
}

/// What the BLAST archive of a query batch (outfmt 11) reads of the run: the archive's handle and
/// requests, the database of `-db` and its pairwise description, the subjects the batch searched,
/// the options, the `-subject` records and the scopes of the queries (`-parse_deflines`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1067-1069
pub(super) struct ArchiveBatch<'a> {
    pub(super) handle: &'a ArchiveHandle,
    pub(super) archive_requests: &'a RunRequests<'a>,
    pub(super) database: &'a Option<BlastxDatabase>,
    pub(super) pairwise_database: &'a Option<PairwiseDatabase>,
    pub(super) search_subjects: Subjects<'a>,
    pub(super) options: &'a ResolvedOptions,
    pub(super) subjects: &'a Vec<FastaRecord>,
    pub(super) query_scopes: &'a RefCell<Option<QueryScopes>>,
}

impl ArchiveBatch<'_> {
    /// Under `-query_loc`, checks the finds `finds` of the `-subject` records `found_subjects` in
    /// the query batch `queries` (after `queries_before` queries of the run) before its archive,
    /// as TBLASTN's. The archive writes the finds that `SubjectRecords::resolve` decided, which it
    /// does not check again, but under `-query_loc` a reported pair of a found record keeps LOSAT's
    /// refusal (item qloc-ownid; a ranged format shows no find, `SeenRun::can_show`).
    /// The command line's one format fails the run (`FormatRefusal::FailsCall`).
    pub(super) fn check_ranged_finds(
        &self,
        finds: &crate::blastinput::query_batch::SubjectFinds,
        found_subjects: (
            &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
            Option<&super::SubjectRecords<'_>>,
        ),
        results: &[BatchResults],
        queries: &[FastaRecord],
        queries_before: usize,
    ) -> Result<()> {
        if self.options.query_range.is_none() {
            return Ok(());
        }
        super::check_subject_finds(
            finds,
            found_subjects,
            results,
            queries,
            self.query_scopes
                .borrow()
                .as_ref()
                .map(|scopes| scopes.numbered_from(queries_before)),
            (
                self.options,
                &mut [crate::api::local_blast::FormatRefusal::FailsCall][..],
            ),
        )
        .map(|_| ())
    }

    /// Write the BLAST archive of the query batch `queries` (after `queries_before` queries of the
    /// run) with its results `results` to `writer`: the hit lists sorted by e-value, with `-db`
    /// the titles of the reported sequences read first.
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:283-285
    pub(super) fn write(
        self,
        writer: &mut crate::cli::NcbiOstream<'static>,
        diagnostics: &mut dyn Write,
        queries: &[FastaRecord],
        results: &mut Vec<BatchResults>,
        queries_before: usize,
    ) -> Result<()> {
        let ArchiveBatch {
            handle,
            archive_requests,
            database,
            pairwise_database,
            search_subjects,
            options,
            subjects,
            query_scopes,
        } = self;
        // The BLAST archive (outfmt 11): one document per query batch, written from the
        // data of outfmt 8's Seq-aligns, in the reports' order (`report::sort_lists`).
        crate::algorithm::blastx::report::sort_lists(
            results,
            crate::algorithm::blastx::empty_rows::SubjectLoc::of_run(database.is_some()),
        );
        let mut reported;
        let (subject_names, call_subjects): (_, &[FastaRecord]) =
            match (&database, &pairwise_database) {
                (Some(database), Some(pairwise)) => {
                    reported = match batch_titles(
                        database,
                        search_subjects,
                        results,
                        options.gapped,
                        // The archive reads no title besides the Seq-aligns' (no prefetch;
                        // RPSTBLASTN still stays `Reports`).
                        (ReportedAsks::of_archive(options), None),
                        (&mut *diagnostics, Some(handle), &mut |read, diagnostics| {
                            read.write(diagnostics, Some(handle))
                        }),
                    )? {
                        None => ReportedSubjects::default(),
                        Some(titles) => ReportedSubjects::for_batch(
                            database,
                            search_subjects,
                            results,
                            titles,
                            options.gapped,
                            false,
                            false,
                            false,
                            false,
                            false,
                            crate::algorithm::common::database::JoinedHits::default(),
                            false,
                            crate::report::tabular::PrintedIds::default(),
                            false,
                            crate::report::db_subject::ReportRead {
                                one_by_one: false,
                                batch: Some(queries_before),
                                prefetch_fails: false,
                            },
                            (usize::MAX, false),
                            (crate::report::db_subject::FormatThrow::Unread, None),
                            // The archive writes no table.
                            crate::algorithm::common::database::HolderTables::default(),
                            &crate::algorithm::common::database::PrefetchQueries::new(
                                0,
                                Some(queries_before),
                                &crate::seqid::relation::QueryIndex::default,
                            ),
                        )
                        .map_err(reported_error)?,
                    };
                    if let Some(scopes) = query_scopes.borrow().as_ref() {
                        reported.refuse_ids_of_queries(
                            results,
                            options.gapped,
                            // NCBI cuts no list of the archive.
                            (usize::MAX, true),
                            (
                                queries_before,
                                &crate::blastinput::query_batch::BatchQueries::Shown(scopes),
                            ),
                            &crate::report::query_bioseq::SeenRun::refused(),
                            options.app.name(),
                        )?;
                    }
                    (
                        seqalign::SeqalignSubjects::database(&reported, &pairwise.definition),
                        reported.records(),
                    )
                }
                _ => (seqalign::SeqalignSubjects::Records, &subjects[..]),
            };
        // The batch's search and the read of its definition lines have not failed: NCBI
        // writes its archive.
        archive::write_blastx_archive(
            &archive::ArchiveCall {
                handle,
                batch: archive::CallBatch {
                    options,
                    queries,
                    requests: archive_requests,
                    batches: results,
                },
                subjects: call_subjects,
                names: subject_names,
            },
            writer,
            diagnostics,
        )
        .map_err(archive_error)
    }
}
