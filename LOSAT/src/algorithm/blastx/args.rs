//! BLASTX options and native serial local-subject search/report dispatch.
use crate::blastinput::value_parsers::SegSpec;
use crate::stats::protein_options::{
    protein_gap_existence_extend_params, suggested_threshold, suggested_window_size,
    SuggestionProgram,
};
use crate::utils::os_bytes::os_str_bytes;
use anyhow::{bail, Result};
use std::ffi::OsString;
use std::path::PathBuf;

/// `-max_target_seqs` as the hit list count of `blastinput::report_counts`: a value below 1, which a
/// caller of `run_local` can set (the command line's is at least 1), counts 0 (NCBI's hit list size
/// below 1, "No hits are being saved").
pub(crate) fn max_target_seqs_count(max_target_seqs: Option<i32>) -> Option<usize> {
    max_target_seqs.map(|n| usize::try_from(n).unwrap_or(0))
}

/// BLASTX's `-task`: the command line's parser, and the check of `run_local` (`TaskParser::check`).
pub(crate) const BLASTX_TASK: crate::blastinput::value_parsers::TaskParser =
    crate::blastinput::value_parsers::task_parser("BLASTX", "blastx");

#[derive(Debug, Clone)]
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:49-62
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:72-78
pub struct BlastxArgs {
    /// The arguments that the command line gave, for the import of a search strategy
    /// (`cli::GivenArguments`; read only with `-import_search_strategy`).
    pub(crate) given: crate::cli::GivenArguments,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3425-3427
    // The default `-` is standard input (`input_files::open_input`).
    pub query: PathBuf,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2364-2366
    // Optional for the parser: without `-subject` and `-db` the run fails with NCBI's error
    // after the parsing (`blastinput/app.rs` `missing_subject_error`).
    pub subject: Option<PathBuf>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2372-2376
    // Read by the database arguments handler when it reads the subjects (`native::run`).
    pub subject_loc: Option<OsString>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2191-2199
    // NCBI excludes `-subject` and `-subject_loc` with `-db` (c++/src/algo/blast/blastinput/blast_args.cpp:2364-2381).
    // NCBI's argument reader reports the exclusion (`cli::reader`).
    pub db: Option<OsString>,
    /// `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist` and
    /// `-no_taxid_expansion` (line DI-8).
    pub db_filter: crate::blastinput::db_filter::DbFilterArgs,
    /// `-db_soft_mask` and `-db_hard_mask` (`blastinput::db_mask`; series NP, M4b).
    pub db_mask: crate::blastinput::db_mask::DbMaskArgs,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2231-2237
    // No constraint and no dependency: read with `-db` and with `-subject`.
    pub dbsize: Option<i64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2663
    pub show_gis: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2692-2693
    // NCBI's `CBlastFormat::m_IsHTML` (blast_format.cpp:90,224), for `-outfmt` 0 to 4 and 18.
    pub html: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2050-2052
    // `-parse_deflines` is a flag of the programs (blast_args.cpp:1961).
    pub parse_deflines: bool,
    /// The ids of the search's records under `-parse_deflines` with `-subject`: the command line's
    /// readers' (`run`) or the library's reading (`api::set_id_scope`).
    pub id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:234-238
    pub searchsp: Option<i64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3441-3443
    pub out: Option<PathBuf>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3532-3535
    // The search strategy file (`report::archive::strategy`), created by `run` before the other
    // options are read.
    pub export_search_strategy: Option<PathBuf>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3527-3538
    // The search strategy to import (`report::archive::read::import`), read by `run` before the
    // other options (`import::apply`). NCBI's argument reader reports its exclusion of
    // `-export_search_strategy` (`cli::reader`).
    pub import_search_strategy: Option<PathBuf>,
    /// The run state of an imported search strategy (`import::apply`).
    pub(crate) import: Option<crate::report::archive::read::import::ImportRun>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:99-100
    pub task: String,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:146-146
    pub evalue: f64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:166-167
    pub word_size: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:203-205
    pub max_hsps: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:196-201
    pub qcov_hsp_perc: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:241-243
    pub sum_stats: Option<bool>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:175-177
    pub gap_open: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:180-182
    pub gap_extend: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:937-942
    pub max_intron_length: i32,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:332-338
    // Read when NCBI's filtering handler reads it (`seg_spec`).
    pub seg: OsString,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:339-342
    pub soft_masking: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:531-534
    pub matrix: Option<OsString>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:578-583
    pub threshold: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:475-478
    pub window_size: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:209-229, 276-286
    // (cited at `blastp::args::BlastpArgs::xdrop_ungap`): `-xdrop_ungap`, `-xdrop_gap` and
    // `-xdrop_gap_final` in bits, given to the options when given. `None`: BLASTX's defaults
    // (`ResolvedOptions`).
    pub xdrop_ungap: Option<f64>,
    pub xdrop_gap: Option<f64>,
    pub xdrop_gap_final: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3296-3299
    pub culling_limit: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3304-3328
    // With `-culling_limit` NCBI refuses the command line, LOSAT's parser too (with its own
    // text, as for the other exclusions; BLASTP's `best_hit_overhang`).
    /// Best Hit algorithm overhang value (recommended value: 0.1)
    pub best_hit_overhang: Option<f64>,
    /// Best Hit algorithm score edge value (recommended value: 0.1)
    pub best_hit_score_edge: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3329-3329
    pub subject_besthit: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:917-917
    pub ungapped: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1941-1942
    pub lcase_masking: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:804-806
    // NCBI's flag, off by default: the Smith-Waterman redo of each match (`kappa::sw_redo_context`,
    // item X4b-2), with every `-comp_based_stats`. RPSTBLASTN's own (`rpstblastn::args`) never
    // sets it here.
    pub use_sw_tback: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1953-1955
    pub strand: String,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1945-1949
    // Read by the query options handler (`native::run`).
    pub query_loc: Option<OsString>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1021-1024
    pub query_gencode: u8,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660
    // NCBI reads the value when it sets the options (`native::run`; `blastinput/app.rs`
    // `parse_formatting_string`).
    pub outfmt: OsString,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2726-2730
    pub max_target_seqs: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2665-2685,2732-2738: 0 or more; -max_target_seqs excludes both.
    pub num_descriptions: Option<usize>,
    pub num_alignments: Option<usize>,
    /// `-line_length`, `-sorthits` and `-sorthsps` (NCBI's formatting handler,
    /// `blastinput::report_counts::FormattingArgs`).
    pub formatting: crate::blastinput::report_counts::FormattingArgs,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3158-3161
    pub num_threads: i32,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3168-3181
    // `-mt_mode` is read and has no effect: LOSAT's output is the same at every thread count
    // and for every value, and equals NCBI's `-num_threads 1` output (Owner 2026-10-13;
    // CLI DECISIONS 5). NCBI's `-mt_mode 1` (and `0` when it chooses to split by queries)
    // runs the queries in batches and writes the end of an outfmt 0 report or each XML
    // document per batch (`blastn_app.cpp:134-170`, `blastx_app.cpp` `x_RunMTBySplitQuery`);
    // that framing is not reproduced. The value must be 0 to 2 and `-num_threads` must be
    // given with it, as in NCBI (NCBI's argument reader checks the dependency, `cli::reader`).
    pub mt_mode: Option<u8>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:796-797
    // Read when NCBI's handler reads it (`blastinput/app.rs` `parse_comp_based_stats`: the first
    // character chooses the mode, and the 'u' of unified P is BLASTP's only).
    pub comp_based_stats: OsString,
    /// The RPS search of an RPSTBLASTN run (`algorithm::rpstblastn`), which takes the place of
    /// BLASTX's search of the query batches; `None` in every BLASTX run.
    pub(crate) rpstblastn: Option<std::sync::Arc<dyn RpsTblastnSearch>>,
    /// The recorded options of RPSTBLASTN's search strategy requests (`archive::option_inputs`),
    /// made by its command line from its own arguments as given, with `-export_search_strategy`;
    /// `None` in every BLASTX run.
    pub(crate) request_inputs: Option<Box<crate::report::archive::options::OptionInputs>>,
    /// The search strategy export of a search of records (`local::run_local`): LOSAT Web's
    /// `-export_search_strategy` (`web_adapter::give_strategy`). The command line makes its own
    /// (`native::RunSetup::open`).
    pub(crate) strategy: Option<crate::report::archive::strategy::StrategyExport>,
    /// The `[BLAST] BLASTDB` setting through which a `-subject` search's tabular reports look for
    /// the taxonomy database (`common::database::subject_taxonomy`), which a search of records of
    /// the library (`api::run`) or of LOSAT Web (`web/adapter`) takes from its run's application
    /// settings (`api::start::give_subject_taxdb`); `None` on the command line, which passes its
    /// settings. Not a public option.
    pub taxdb_setting: Option<crate::algorithm::common::database::TaxdbSetting>,
    /// The settings by which a search of the library or of LOSAT Web looks up the file of an
    /// unknown matrix (`ResolvedOptions::find_matrix_file`), from its run's application start: set
    /// for a `-subject` search whose ungapped `-matrix` NCBI looks for as a file by
    /// `api::start::give_subject_matrix_search` (`api::run`'s call and LOSAT Web's run) and by
    /// `run_local_database`; `None` for the command line, which looks it up with its own settings
    /// (`native::run`). Not a public option.
    pub matrix_search: Option<crate::blastinput::ncbi_environment::MatrixSearch>,
    /// The position in the whole input of the first of these records, where the library searches
    /// each query batch as a call of its own (`api::run_batches`); 0 on the command line, whose
    /// records are the whole input. A later call's prefetch has no record of the loads of the
    /// calls before (`common::database::TaxdbRun::note_calls_before`). Not a public option.
    pub first_query_ordinal: usize,
    /// Single-batch scope hand-off from `api::run_batches` (`query_batch::BatchScope`): either
    /// LOSAT's refusal of a record whose id matches a query of an earlier call
    /// (`BatchScope::Refusal`, stopping the batch in the command line's form; line WQA D10 round 5,
    /// 2026-11-20) or pre-applied views of queries repeating an earlier call's record
    /// (`BatchScope::Repeats`). `None` on the command line. Not a public option.
    pub(crate) batch_scope: Option<crate::blastinput::query_batch::BatchScope>,
}

impl BlastxArgs {
    /// Whether the ids of the `-subject` records are read (`ImportRun::subject_ids_read`).
    pub(crate) fn subject_ids_read(&self) -> bool {
        crate::report::archive::read::import::ImportRun::subject_ids_read(
            self.import.as_ref(),
            self.parse_deflines,
        )
    }

    /// The reader `config` of the `-subject` records (`ImportRun::subject_reader`).
    pub(crate) fn subject_reader(
        &self,
        config: crate::blastinput::fasta_reader::ReaderConfig,
    ) -> crate::blastinput::fasta_reader::ReaderConfig {
        crate::report::archive::read::import::ImportRun::subject_reader(
            self.import.as_ref(),
            self.parse_deflines,
            config,
        )
    }

    // No NCBI counterpart: NCBI's programs read `CArgs` where their option handles take each value
    // (line RG DECISIONS K4i-3-1).
    /// The options of `args`, blastx's arguments as NCBI's argument reader read them
    /// (`ncbi_app::args`): each key as given, or its default in NCBI's tables where the option
    /// has one, each flag whether it was given, and the run's state, which the run fills in at
    /// its start.
    pub(crate) fn from_args(
        args: &crate::ncbi_app::args::Args,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Ok(BlastxArgs {
            given: crate::cli::GivenArguments::from_args(args),
            query: args.option_or_default("query")?,
            subject: args.given_option("subject")?,
            subject_loc: args.given_option("subject_loc")?,
            db: args.given_option("db")?,
            db_filter: crate::blastinput::db_filter::DbFilterArgs::from_args_with_ipg(args)?,
            db_mask: crate::blastinput::db_mask::DbMaskArgs::from_args(args)?,
            dbsize: args.given_option("dbsize")?,
            show_gis: args.flag("show_gis"),
            html: args.flag("html"),
            parse_deflines: args.flag("parse_deflines"),
            id_scope: None,
            searchsp: args.given_option("searchsp")?,
            out: args.given_option("out")?,
            export_search_strategy: args.given_option("export_search_strategy")?,
            import_search_strategy: args.given_option("import_search_strategy")?,
            import: Default::default(),
            task: args.option_or_default("task")?,
            // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:157-158
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1454
            // NCBI's XML gives `-evalue` no default (its search sets `BLAST_EXPECT_VALUE`, 10,
            // where the option is not given): the one default that LOSAT writes itself.
            evalue: args.given_option("evalue")?.unwrap_or(10.0),
            word_size: args.given_option("word_size")?,
            max_hsps: args.given_option("max_hsps")?,
            qcov_hsp_perc: args.given_option("qcov_hsp_perc")?,
            sum_stats: args.given_option("sum_stats")?,
            gap_open: args.given_option("gapopen")?,
            gap_extend: args.given_option("gapextend")?,
            max_intron_length: args.option_or_default("max_intron_length")?,
            seg: args.option_or_default("seg")?,
            soft_masking: args.option_or_default("soft_masking")?,
            matrix: args.given_option("matrix")?,
            threshold: args.given_option("threshold")?,
            window_size: args.given_option("window_size")?,
            xdrop_ungap: args.given_option("xdrop_ungap")?,
            xdrop_gap: args.given_option("xdrop_gap")?,
            xdrop_gap_final: args.given_option("xdrop_gap_final")?,
            culling_limit: args.given_option("culling_limit")?,
            best_hit_overhang: args.given_option("best_hit_overhang")?,
            best_hit_score_edge: args.given_option("best_hit_score_edge")?,
            subject_besthit: args.flag("subject_besthit"),
            ungapped: args.flag("ungapped"),
            lcase_masking: args.flag("lcase_masking"),
            use_sw_tback: args.flag("use_sw_tback"),
            strand: args.option_or_default("strand")?,
            query_loc: args.given_option("query_loc")?,
            query_gencode: args.option_or_default("query_gencode")?,
            outfmt: args.option_or_default("outfmt")?,
            max_target_seqs: args.given_option("max_target_seqs")?,
            num_descriptions: args.given_option("num_descriptions")?,
            num_alignments: args.given_option("num_alignments")?,
            formatting: crate::blastinput::report_counts::FormattingArgs::from_args(args)?,
            num_threads: args.option_or_default("num_threads")?,
            mt_mode: args.given_option("mt_mode")?,
            comp_based_stats: args.option_or_default("comp_based_stats")?,
            rpstblastn: Default::default(),
            request_inputs: Default::default(),
            strategy: Default::default(),
            taxdb_setting: Default::default(),
            matrix_search: Default::default(),
            first_query_ordinal: Default::default(),
            batch_scope: Default::default(),
        })
    }
}

/// The search of RPSTBLASTN's query batches (`rps_search::translated`, series PR item PS12a,
/// DECISIONS 38 D1): the user's nucleotide queries, in BLASTX's query batches with BLASTX's frames,
/// masks and statistics, against a profile database, whose results BLASTX's reports write. A run
/// that has one (`ResolvedOptions::rpstblastn`) is RPSTBLASTN's: the command line's loop of the
/// query batches (`native::run_query_batches`) is this search's, once per run; nothing of BLASTX's
/// own search runs. It is a trait of BLASTX's so that BLASTX does not depend on the RPS engine.
pub(crate) trait RpsTblastnSearch: std::fmt::Debug + Send + Sync {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
    /// Puts the scoring of the first volume of `database` in place of the defaults of `options`,
    /// and keeps the last volume's (`shown`), as
    /// rpsblast's `rps_hooks::take_scoring`, once per run where the database opens (a run that
    /// ends at the check of the XInclude formats opens no RPS file). Returns the search with
    /// `matrix_search`, where NCBI looks for the file of a matrix that its tables do not have.
    fn take_scoring(
        &self,
        options: &mut ResolvedOptions,
        database: &super::database::BlastxDatabase,
        matrix_search: &crate::blastinput::ncbi_environment::MatrixSearch,
    ) -> std::sync::Arc<dyn RpsTblastnSearch>;
    /// The run's search over `database`, once per run before the first byte of the reports
    /// (`native::run_inner`): LOSAT's refusals of the database's files and of the options come
    /// there, NCBI's own errors of the files where NCBI's search of a batch raises them.
    /// `requests` is whether the run writes an archive or a search strategy, whose requests hold
    /// what the search's set-up writes into the options handle (`handle_sets`).
    fn for_database(
        &self,
        options: &ResolvedOptions,
        database: Option<&super::database::BlastxDatabase>,
        requests: bool,
    ) -> Result<std::sync::Arc<dyn RpsTblastnSearch>>;
    /// `native::run_query_batches` of RPSTBLASTN: the query batches of `read`, searched against
    /// the profile volumes of `database`, each handed to `take` (the search strategy's request,
    /// before its search, and NCBI's posts of the bytes replaced in it to the diagnostics, after
    /// the batch's reader messages) and to `render` in the reader's order. `diagnostics`: the
    /// stream, and the handle of the run's BLAST archive, which saves the stream's posts and not
    /// NCBI's standard error lines of a failed batch. Returns the number of queries reported.
    #[allow(clippy::too_many_arguments)]
    fn run_query_batches(
        &self,
        options: &ResolvedOptions,
        database: Option<&super::database::BlastxDatabase>,
        read: &mut super::native::QueryBatchReader<'_>,
        diagnostics: (
            &mut dyn std::io::Write,
            Option<&crate::report::archive::ArchiveHandle>,
        ),
        search_error: &dyn Fn(anyhow::Error) -> anyhow::Error,
        render: &mut super::native::BatchRender<'_>,
        take: &mut dyn FnMut(
            &mut dyn std::io::Write,
            &[super::input::FastaRecord],
            usize,
        ) -> Result<()>,
    ) -> Result<usize>;
    /// What each query batch's set-up of the search writes into NCBI's options handle beyond the
    /// batch's search space (`rps_search::volumes::search_sets`), which the requests of the archive
    /// and of the search strategy hold (the archive's of a batch after its set-up, the strategy's
    /// after the first batch's): the search that `for_database` returned for a run that writes
    /// one knows it.
    fn handle_sets(&self) -> Vec<crate::report::archive::options::Param>;
    /// The matrix name and the gap costs (existence, extension) that the reports show: the last
    /// volume's (`ResolvedOptions::epilog_scoring`).
    fn shown(&self) -> (&str, (i32, i32));
    /// Whether the batches' results are merged over a database of several volumes, as NCBI's
    /// `CLocalRPSBlast` merges them: the merge keeps only NCBI's messages of error severity (no
    /// query warning, `report::query_warning`) and gives a batch that was not searched an empty
    /// alignment set (outfmt 7's `# 0 hits found`), while its statistics stay those of a batch
    /// that was not searched.
    fn merges_volumes(&self) -> bool;
}

/// The program of a run of BLASTX's driver as NCBI's and LOSAT's texts name it: BLASTX, or
/// RPSTBLASTN for an RPSTBLASTN run (`BlastxArgs::rpstblastn`), and the running application
/// where another program's command line runs a BLASTX strategy (tblastx).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ProgramName {
    /// `BLASTX`: the reports' program lines (NCBI's bytes: `# BLASTX 2.17.0+`, the pairwise
    /// report's first line), the program's own also where another application runs it.
    pub(crate) upper: &'static str,
    /// `blastx`: NCBI's messages (`Warning: [blastx] ...`) and its settings.
    pub(crate) lower: &'static str,
    /// NCBI's name of the running application, the prefix of the run's diagnostics: `lower`,
    /// or the application of the command line that runs another program's strategy
    /// (`ResolvedOptions::app_name`).
    pub(crate) app: &'static str,
    /// The name in LOSAT's refusals ("not supported by LOSAT's BLASTX"): `upper` of BLASTX's and
    /// RPSTBLASTN's own runs, the running application's (`Program::name`: TBLASTX) where it runs
    /// a BLASTX strategy.
    pub(crate) refusal: &'static str,
}

impl ProgramName {
    pub(crate) const BLASTX: Self = Self {
        upper: "BLASTX",
        lower: "blastx",
        app: "blastx",
        refusal: "BLASTX",
    };
    pub(crate) const RPSTBLASTN: Self = Self {
        upper: "RPSTBLASTN",
        lower: "rpstblastn",
        app: "rpstblastn",
        refusal: "RPSTBLASTN",
    };

    fn of(rpstblastn: &Option<std::sync::Arc<dyn RpsTblastnSearch>>) -> Self {
        match rpstblastn {
            Some(_) => Self::RPSTBLASTN,
            None => Self::BLASTX,
        }
    }

    /// The names of a run of the running application `app` (`BlastxArgs::app`): the program's
    /// own (`of`) where it is BLASTX's (RPSTBLASTN's runs import no strategy), else `app`'s in
    /// the diagnostics' prefix and LOSAT's refusals.
    fn running(
        rpstblastn: &Option<std::sync::Arc<dyn RpsTblastnSearch>>,
        app: crate::blastinput::app::Program,
    ) -> Self {
        let own = Self::of(rpstblastn);
        match app {
            crate::blastinput::app::Program::Blastx => own,
            app => Self {
                app: app.ncbi_name(),
                refusal: app.name(),
                ..own
            },
        }
    }
}

impl ResolvedOptions {
    /// The program of the run's texts (`ProgramName`).
    pub(crate) fn program(&self) -> ProgramName {
        ProgramName::running(&self.rpstblastn, self.app)
    }

    /// NCBI's name of the running application, the prefix of the run's diagnostics
    /// (`ProgramName::app`).
    pub(crate) fn app_name(&self) -> &'static str {
        self.program().app
    }

    /// The program type of the run's results where BLASTX does not name it
    /// (`report::record::RunRecord::program_type`): RPSTBLASTN's for an RPSTBLASTN run.
    pub(crate) fn program_type(&self) -> Option<crate::report::record::ProgramType> {
        self.rpstblastn
            .is_some()
            .then_some(crate::report::record::ProgramType::RpsTblastn)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:78-81 (cited at
    // `report::tabular::TabularSpec::std`)
    /// The report the tabular writer writes (`tabular::write_blastx_tabular`): `tabular`, or for
    /// the default outfmt 6 and 7 the `std` fields and a tab of the same formatter
    /// (`TabularSpec::std`); `None` for a format that is not tabular. `tabular` itself stays
    /// `None` for the default report, as the shared rules of the default fields read it
    /// (`report::tabular::failed_lookup_stop`, `TabularIds::of`).
    pub(crate) fn tabular_report(&self) -> Option<&'static crate::report::tabular::TabularSpec> {
        match self.tabular {
            Some(spec) => Some(spec),
            None if matches!(self.outfmt, 6 | 7) => {
                Some(crate::report::tabular::TabularSpec::std(self.outfmt == 7))
            }
            None => None,
        }
    }

    /// Whether the run's results are merged over several volumes (`RpsTblastnSearch::merges_volumes`).
    pub(crate) fn merged_volumes(&self) -> bool {
        self.rpstblastn
            .as_ref()
            .is_some_and(|search| search.merges_volumes())
    }

    /// The number of a query's lists that the reports NCBI's formatter cuts write: the merge of
    /// several volumes keeps each volume's lists (`s_MergeAlignSet`), which the formatter cuts to
    /// the hit list size (`BatchResults::shown_lists`): `PruneSeqalign` before the tabular
    /// reports (outfmt 7 counts their hits before it, as rpsblast's `psiblast_hits_found`) and
    /// the Seq-annots (8, 9, 12), `TrimSeqAlign` before BLAST XML, XML2 and JSON (5, 13 to 16);
    /// the archive (11) and the organism report (18) take every list. All of them otherwise.
    pub(crate) fn shown_lists(&self) -> usize {
        if self.merged_volumes() {
            usize::try_from(self.hitlist_size).unwrap_or(0)
        } else {
            usize::MAX
        }
    }

    /// Whether the report takes every list of a query (`shown_lists`): the archive (11) and the
    /// organism report (18).
    pub(crate) fn takes_every_list(&self) -> bool {
        matches!(self.outfmt, 11 | 18)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:184 (c++/src/app/blast/blastx_app.cpp:247-249
    // hands the sorts over too, cited at `formatting`)
    /// The sorts of the pairwise report (`-sorthits`, `-sorthsps`): BLASTX's; none for an
    /// RPSTBLASTN run, whose application hands its formatter the line length only, as rpsblast's
    /// and psiblast's (`blastp::args`, `hit_sort::ReportSort`): its sorts are read with NCBI's
    /// warnings (`native::warnings_of`) and sort nothing.
    pub(crate) fn report_sort(&self) -> crate::report::hit_sort::ReportSort {
        match self.rpstblastn {
            Some(_) => Default::default(),
            None => self.formatting.report_sort(),
        }
    }

    /// The view of the pairwise report (outfmt 0 to 4, `PairwiseView::of`), `None` for the other
    /// formats: formats 1 to 4 are outfmt 0's report with the query-anchored section in place of
    /// its alignments.
    pub(crate) fn pairwise_view(&self) -> Option<crate::report::pairwise::PairwiseView> {
        crate::blastinput::app::ReportFormat::from_number(i32::from(self.outfmt))
            .and_then(crate::report::pairwise::PairwiseView::of)
    }

    /// How the pairwise report reads each query's subjects, as its writer reads them
    /// (`PairwiseView::reading` of `-sorthits`, `-sorthsps`, `-num_descriptions` and
    /// `-num_alignments`), `None` for the other formats.
    pub(crate) fn pairwise_reading(&self) -> Option<crate::report::pairwise::PairwiseReading> {
        self.pairwise_view().map(|view| {
            view.reading(
                self.report_sort(),
                crate::report::db_subject::Shown {
                    descriptions: usize::try_from(self.num_descriptions).unwrap_or(0),
                    alignments: usize::try_from(self.num_alignments).unwrap_or(0),
                },
            )
        })
    }

    /// The NCBI application (`options::RequestKind`): RPSTBLASTN when `rpstblastn` is set, else
    /// BLASTX.
    pub(crate) fn request_kind(&self) -> crate::report::archive::options::RequestKind {
        if self.rpstblastn.is_some() {
            crate::report::archive::options::RequestKind::Rpstblastn
        } else {
            crate::report::archive::options::RequestKind::Blastx
        }
    }

    /// The format as `common::database::TitleReads::of_outfmts` takes it.
    pub(crate) fn title_format(&self) -> (i32, bool) {
        let loads = crate::algorithm::common::database::rows_load_subject(
            self.tabular,
            crate::blastinput::app::Program::Blastx,
        );
        (i32::from(self.outfmt), loads)
    }

    /// The format as NCBI's prefetch of each query batch asks it
    /// (`common::database::PrefetchFormat`, the one owner of whether a batch prefetches): outfmt
    /// 10, 18 and 20 as the tabular 6, which NCBI prefetches for alike (`s_IsPrefetchFormat`).
    pub(crate) fn prefetch_format(&self) -> crate::algorithm::common::database::PrefetchFormat {
        crate::algorithm::common::database::PrefetchFormat::of(
            match self.outfmt {
                10 | 18 | 20 => 6,
                outfmt => i32::from(outfmt),
            },
            false,
        )
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:838-871
/// The matrix of a `-matrix` name, as NCBI's matrix loader finds it (`None`: a name it does not
/// know).
///
/// NCBI reference (598d8ae6): c++/src/util/tables/raw_scoremat.c:131-166
/// (a name that starts with IDENTITY but is not IDENTITY is IDENTITY's matrix without its
/// statistics table: `common::unknown_matrix::UngappedMatrix::IdentityNamed`.)
pub(crate) fn blastx_matrix(name: impl AsRef<[u8]>) -> Option<crate::config::ScoringMatrix> {
    std::str::from_utf8(name.as_ref()).ok()?.parse().ok()
}

/// The composition mode of `-comp_based_stats` as NCBI reads it for BLASTX: 0 to 3 from the first
/// character (`blastinput/app.rs` `parse_comp_based_stats`, the switch above), any other first
/// character 0, and a 'u' after it ignored (unified P is BLASTP's).
pub(crate) fn composition_mode(value: impl AsRef<[u8]>) -> u8 {
    use crate::blastinput::app::{parse_comp_based_stats, CompositionMode};
    match parse_comp_based_stats(value, false, false) {
        Ok((CompositionMode::CompositionBasedStats, _)) => 1,
        Ok((CompositionMode::CompositionMatrixAdjust, _)) => 2,
        Ok((CompositionMode::CompoForceFullMatrixAdjust, _)) => 3,
        Ok((CompositionMode::NoCompositionBasedStats, _)) | Err(_) => 0,
    }
}
#[derive(Debug, Clone)]
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blastx_options.cpp:57-70
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:131-146
pub struct ResolvedOptions {
    pub word_size: i32,
    pub threshold: f64,
    pub lookup_type: i32,
    /// The `-matrix` name as typed (BLOSUM62 when omitted), which the reports print.
    pub matrix: String,
    /// Raw bytes of the `-matrix` name for file lookup (`find_matrix_file`).
    pub matrix_bytes: Vec<u8>,
    /// The matrix of `matrix`. With `unknown_matrix` nothing is scored with it (no batch is
    /// searched) and it is BLOSUM62.
    pub scoring: crate::config::ScoringMatrix,
    /// The matrix that outfmt 0 counts the positives and draws the middle line with: `scoring`,
    /// or BLOSUM62 for RPSTBLASTN, whose formatter is made before the database's `.aux` gives the
    /// search its matrix (`RpsTblastnSearch::take_scoring`).
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:160-190
    pub shown_scoring: crate::config::ScoringMatrix,
    /// An ungapped search's `-matrix` that NCBI's tables do not have: each query batch fails or is
    /// reported without a search (`common::unknown_matrix::batch_error`, `query_setup.rs`).
    pub unknown_matrix: bool,
    /// The file that NCBI BLAST+ reads for `unknown_matrix`'s name
    /// (`ncbi_environment::ApplicationSettings::matrix_file`), found by the command line and the
    /// library API and LOSAT Web after the options are resolved (`find_matrix_file`); `None`
    /// without such a file, and for a name read as IDENTITY.
    pub matrix_file: Option<std::path::PathBuf>,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub gapped: bool,
    pub composition: u8,
    /// `-use_sw_tback` (NCBI's `SetSmithWatermanMode`, blast_args.cpp:885): the redo of each
    /// match is NCBI's Smith-Waterman redo, with or without composition-based statistics.
    pub use_sw_tback: bool,
    pub seg: SegSpec,
    pub soft_masking: bool,
    pub strand: String,
    pub query_gencode: u8,
    pub window_size: i32,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:99-115
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:123-145
    pub x_dropoff: f64,
    pub gap_x_dropoff: f64,
    pub gap_x_dropoff_final: f64,
    pub gap_trigger: f64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:150-156
    pub db_length: i64,
    pub effective_search_space: i64,
    /// Whether `-searchsp` was given, at any value, or the environment variable `OLD_FSC` is set
    /// (`app::old_fsc_environment`): NCBI then has no Gumbel block (`has_gumbel_block`).
    pub old_fsc: bool,

    pub evalue: f64,
    pub sum_stats: bool,
    pub max_intron_length: i32,
    pub max_hsps: i32,
    /// The -qcov_hsp_perc value, or 0 (no filter).
    pub query_cov_hsp_perc: f64,
    pub culling_limit: i32,
    /// The best hit filter of `-best_hit_overhang` and `-best_hit_score_edge`, `None` without
    /// them (`BlastxArgs::best_hit`).
    pub(crate) best_hit: Option<crate::core::hspfilter_besthit::BestHitParams>,
    pub subject_besthit: bool,
    pub hitlist_size: i32,
    pub num_descriptions: i32,
    pub num_alignments: i32,
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:247-249
    /// `-line_length`, `-sorthits` and `-sorthsps` of the pairwise report.
    pub formatting: crate::blastinput::report_counts::FormattingArgs,
    pub outfmt: u8,
    /// `-show_gis`: the labels of the query-anchored sections (outfmt 1 to 4) show a sequence's GI.
    pub show_gis: bool,
    /// The `-html` links of the outfmt 0 to 4 reports (`blastinput::app::html_links`); None
    /// without `-html` or any of those formats.
    pub html: Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>,
    /// `-html` (NCBI's `CBlastFormat::m_IsHTML`, blast_format.cpp:90,224): the HTML form of the
    /// outfmt 0 to 4 and 18 reports (the organism report takes no links).
    pub is_html: bool,
    /// The tabular report with a field list or a delimiter (outfmt 6 and 7), or outfmt 10 or
    /// 20 (`TabularSpec::of_app`); `None` for the default outfmt 6 and 7 (the `std` fields and a
    /// tab, `TabularSpec::std`, which the reports write with the same shared writer, `tabular.rs`)
    /// and the other formats.
    pub tabular: Option<&'static crate::report::tabular::TabularSpec>,
    /// Whether `taxdb.bti` is on NCBI's search path, for a `tabular` field list that shows a
    /// plural name of the taxonomy database (its formatters warn without it) or the organism
    /// report; set where the command line asks (`native::run`; `-db`: the database's search
    /// path, `-subject`: NCBI's, `common::database::subject_taxonomy`), by the searches of the
    /// library and of LOSAT Web too (with their run's settings). False otherwise.
    pub taxdb_found: bool,
    /// The taxonomy database of a `-subject` search's organism report (outfmt 18), set with
    /// `taxdb_found` (`common::database::SubjectTaxdb`); `None` otherwise.
    pub subject_taxdb: Option<crate::algorithm::common::database::SubjectTaxdb>,
    /// A list kept no sequence of the database (`SeqDb::filtered_empty`): the queries of the
    /// searched batches have `EMPTY_DATABASE_MESSAGE`.
    pub filtered_empty: bool,
    pub num_threads: i32,
    /// The `-query_loc` range as given, which the tabular formats print as `qlen` and divide
    /// `qcovs` by; read by `native::run` where NCBI's query options handler reads it (after the
    /// subjects), `None` otherwise.
    pub query_range: Option<crate::blastinput::seq_range::SequenceRange>,
    /// RPSTBLASTN's search (`BlastxArgs::rpstblastn`): the run is RPSTBLASTN's, whose reports name
    /// it; `None` in every BLASTX run.
    pub(crate) rpstblastn: Option<std::sync::Arc<dyn RpsTblastnSearch>>,
    /// The database masking as the formatter's opening resolved it (`open_names_at_formatter`:
    /// `DbMaskOption::resolve_id`, then `DbMaskOption::resolved`, in `native::run` and
    /// `local::run_local_database`; series NP, M4b); `None` before, and for a search without it.
    pub db_mask: Option<crate::blastinput::db_mask::ResolvedMask>,
    /// The running application (`BlastxArgs::app`): its names prefix the run's diagnostics
    /// (`app_name`) and are those of LOSAT's refusals (`ProgramName::refusal`, `Program::name`).
    pub app: crate::blastinput::app::Program,
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:185-193
/// NCBI's `eAaLookupTable` (`ELookupTableType`): the standard lookup table, of word sizes 2 to 4.
pub(crate) const AA_LOOKUP_TABLE: i32 = 3;
/// NCBI's `eCompressedAaLookupTable`: the compressed lookup table, of word sizes 5 to 7.
pub(crate) const COMPRESSED_AA_LOOKUP_TABLE: i32 = 4;

impl ResolvedOptions {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
    /// The matrix name as typed and the gap costs (existence, extension) that outfmt 0's epilog,
    /// 5 and 13 to 16 show: an RPSTBLASTN run's are those that the search of a batch leaves in the
    /// options (`RpsTblastnSearch::shown`), every other's the search's own.
    pub(crate) fn epilog_scoring(&self) -> (&str, (i32, i32)) {
        match &self.rpstblastn {
            Some(search) => search.shown(),
            None => (&self.matrix, (self.gap_open, self.gap_extend)),
        }
    }

    /// `epilog_scoring`'s name in bytes (a name that is not UTF-8 as typed).
    pub(crate) fn epilog_matrix_bytes(&self) -> &[u8] {
        match &self.rpstblastn {
            Some(search) => search.shown().0.as_bytes(),
            None => &self.matrix_bytes,
        }
    }

    /// What the run's opened `database` gives the options: whether a list kept no sequence of it
    /// and, for an RPSTBLASTN run that `runs` past the check of the XInclude formats, the scoring
    /// of its `.aux` (`RpsTblastnSearch::take_scoring`): before what is decided from the matrix
    /// (`blast_xml::xml_matrix_failure`).
    pub(crate) fn take_database(
        &mut self,
        database: Option<&super::database::BlastxDatabase>,
        runs: bool,
        matrix_search: &crate::blastinput::ncbi_environment::MatrixSearch,
    ) {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
        self.filtered_empty = database.is_some_and(|database| database.filtered_empty());
        if let (Some(search), Some(database), true) = (self.rpstblastn.clone(), database, runs) {
            self.rpstblastn = Some(search.take_scoring(self, database, matrix_search));
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1301-1306 (cited at
    // `ncbi_environment::ApplicationSettings::matrix_file`: `BlastFindMatrixPath`)
    /// Looks up the file that NCBI reads for `unknown_matrix`'s name with `search`
    /// (`MatrixSearch::file`) into `matrix_file`, after the options are resolved: the command
    /// line's run (`native::run`) and the library's searches (`local::read_format_options`).
    pub(crate) fn find_matrix_file(
        &mut self,
        search: &crate::blastinput::ncbi_environment::MatrixSearch,
    ) -> Result<()> {
        use crate::algorithm::common::unknown_matrix::{ungapped_matrix, UngappedMatrix};
        if self.unknown_matrix && ungapped_matrix(&self.matrix_bytes) == UngappedMatrix::Unknown {
            self.matrix_file = search
                .file(&self.matrix_bytes)
                .map_err(anyhow::Error::msg)?;
        }
        Ok(())
    }

    /// Whether the search's lookup table is the compressed one (`-word_size` 5 to 7, blastx-fast).
    pub(crate) fn compressed_lookup(&self) -> bool {
        self.lookup_type == COMPRESSED_AA_LOOKUP_TABLE
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:921-923
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:517-527
    /// Whether NCBI's score block has its Gumbel block (`sbp->gbp`): a gapped search without
    /// `-searchsp` and `OLD_FSC` (`old_fsc`). Every choice between the Gumbel block's rules and
    /// those without it (the block itself, `parameters::gumbel_block`; the length of the
    /// hit-saving cutoff and its average-length error, `parameters::subject_parameters`; the
    /// report's block) asks this.
    pub(crate) fn has_gumbel_block(&self) -> bool {
        self.gapped && !self.old_fsc
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3629-3642
impl BlastxArgs {
    /// NCBI's name of the running application (`app`), the prefix of the run's diagnostics:
    /// BLASTX's own runs name their program (`ProgramName::lower`: `rpstblastn` for RPSTBLASTN's,
    /// which import no strategy), another running application its own.
    pub(crate) fn app_name(&self) -> &'static str {
        self.program().app
    }

    /// The running application: the program of the command line, the library call or the Web run,
    /// which is not this program's when it runs another program's strategy
    /// (`ImportRun::app`). Its name prefixes the run's diagnostics and its formatting handler
    /// checks the formats.
    pub(crate) fn app(&self) -> crate::blastinput::app::Program {
        crate::report::archive::read::import::ImportRun::running(
            self.import.as_ref(),
            crate::blastinput::app::Program::Blastx,
        )
    }

    /// The NCBI application (`options::RequestKind`): RPSTBLASTN when `rpstblastn` is set, else
    /// BLASTX.
    pub(crate) fn request_kind(&self) -> crate::report::archive::options::RequestKind {
        if self.rpstblastn.is_some() {
            crate::report::archive::options::RequestKind::Rpstblastn
        } else {
            crate::report::archive::options::RequestKind::Blastx
        }
    }

    /// The running application as a `RequestKind`: RPSTBLASTN when `rpstblastn` is set, else the
    /// running application (`app`).
    pub(crate) fn app_request_kind(&self) -> crate::report::archive::options::RequestKind {
        if self.rpstblastn.is_some() {
            crate::report::archive::options::RequestKind::Rpstblastn
        } else {
            crate::report::archive::options::RequestKind::from(self.app())
        }
    }
    /// The best hit filter of `-best_hit_overhang` and `-best_hit_score_edge` (the one not given
    /// takes its default), `None` when neither is given. The BLAST archive records the options
    /// as given.
    pub(crate) fn best_hit(&self) -> Option<crate::core::hspfilter_besthit::BestHitParams> {
        crate::core::hspfilter_besthit::BestHitParams::from_options(
            self.best_hit_overhang,
            self.best_hit_score_edge,
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3629-3642
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2940-2947
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1303-1310
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1518-1523
    pub fn resolve(&self) -> Result<ResolvedOptions> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2844-2851
        // The format as NCBI reads it (`native::run` reads it first, with NCBI's errors).
        let choice = crate::blastinput::app::parse_formatting_string(os_str_bytes(&self.outfmt))?;
        self.resolve_with_format(&choice)
    }

    /// `resolve` with the format already read (`local.rs`).
    pub(crate) fn resolve_with_format(
        &self,
        choice: &crate::blastinput::app::FormatChoice,
    ) -> Result<ResolvedOptions> {
        // The command line's parser has checked the values below, a caller of `run_local` has
        // not (the task: `run_local`, first).
        crate::algorithm::blastn::args::QueryStrand::parse(&self.strand)?;
        let outfmt = u8::try_from(choice.number)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:872-877
        // The filtering handler (`CFilteringArgs`, before the composition handler,
        // blastx_args.cpp:44-82): NCBI's error of `-seg` here.
        let seg = match self.seg_spec() {
            Ok(seg) => seg,
            Err(message) => return Err(SemanticOptionsError::from(message).into()),
        };
        let composition = composition_mode(os_str_bytes(&self.comp_based_stats));
        if self.ungapped && composition != 0 {
            return Err(SemanticOptionsError::from("Composition-adjusted searched are not supported with an ungapped search, please add -comp_based_stats F or do a gapped search").into());
        }
        // The matrix as typed (BLOSUM62 when omitted) and its gap costs: with `-matrix`, a cost
        // not given is the matrix's BEST one.
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:255-275
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3801-3837
        // After `-import_search_strategy` NCBI runs only the handlers that
        // `SetOptionsForSavedStrategy` names: the rules of the generic search, word threshold and
        // window size handlers below (the matrix's gap costs, threshold and window, the threshold
        // of a word size above 4) are the command line's, and a strategy's options keep the
        // task's values where it sets none (a hand-edited strategy: NCBI's export writes them).
        let command_line = self.import.is_none();
        let matrix_bytes: Vec<u8> = match &self.matrix {
            Some(name) => os_str_bytes(name).into_owned(),
            None => b"BLOSUM62".to_vec(),
        };
        let (best_open, best_extend) = match &self.matrix {
            Some(_) if command_line => {
                protein_gap_existence_extend_params(&matrix_bytes).unwrap_or((0, 0))
            }
            _ => (11, 1),
        };
        let gap_open = self.gap_open.unwrap_or(best_open);
        let gap_extend = self.gap_extend.unwrap_or(best_extend);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:913-924
        // A gapped search takes a matrix of NCBI's tables but IDENTITY (BLASTX reads the standard
        // matrices only), with one of the matrix's gap costs, NCBI's errors otherwise (after the
        // composition check above and before the threshold's); an ungapped one takes any name,
        // and any gap costs.
        if !self.ungapped {
            use crate::stats::protein_options::{
                karlin_blk_gapped_load_from_tables, print_allowed_values, print_matrix_message,
                TableStatus,
            };
            match karlin_blk_gapped_load_from_tables(gap_open, gap_extend, &matrix_bytes, true) {
                Ok(_) => {}
                Err(TableStatus::UnknownMatrix) => {
                    return Err(SemanticOptionsError::from(print_matrix_message(
                        &matrix_bytes,
                        true,
                    ))
                    .into())
                }
                Err(TableStatus::UnknownGapCosts) => {
                    return Err(SemanticOptionsError::from(print_allowed_values(
                        &matrix_bytes,
                        gap_open,
                        gap_extend,
                    ))
                    .into())
                }
            }
        }
        let scoring = blastx_matrix(&matrix_bytes);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1765-1773
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1303-1310
        if self.threshold.is_some_and(|x| x <= 0.0) {
            return Err(SemanticOptionsError::from("Non-zero threshold required").into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1312-1348
        // The command line's `-word_size` is at least 2 (`protein_word_size`); a caller of
        // `run_local` sets the field itself.
        if let Some(word) = self.word_size {
            if word <= 0 {
                return Err(
                    SemanticOptionsError::from("Word-size must be greater than zero").into(),
                );
            }
            if word > 7 {
                return Err(SemanticOptionsError::from(
                    "Word-size must be less than 8 for a tblastn, blastp or blastx search",
                )
                .into());
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:608-618 (the initial
        // word options' check, after the lookup table's and before the hit saving options')
        // (`<= 0.0` is false for NaN, as in C.)
        if self.xdrop_ungap.is_some_and(|x_dropoff| x_dropoff <= 0.0) {
            return Err(SemanticOptionsError::from("x_dropoff must be greater than zero").into());
        }
        // The hit list size and the counts of the pairwise report
        // (`blastinput::report_counts`). A `-max_target_seqs` below 1 (a caller of `run_local`
        // sets it; the command line's is at least 1) is NCBI's hit list size below 1.
        let counts = crate::blastinput::report_counts::report_counts_from(
            self.formatting.hitlist_start_count(),
            i32::from(outfmt),
            max_target_seqs_count(self.max_target_seqs),
            self.num_descriptions,
            self.num_alignments,
        );
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1511-1517
        // (the hit list size is checked before the e-value)
        if counts.hitlist_size < 1 {
            return Err(SemanticOptionsError::from("No hits are being saved").into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1518-1523
        if self.evalue <= 0.0 {
            return Err(SemanticOptionsError::from(
                "expect value or cutoff score must be greater than zero",
            )
            .into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1543-1548 (the HSP
        // filtering options, after the e-value and the intron length, which BLASTX may give)
        if let Some(message) = crate::blastinput::app::hsp_filtering_error(
            self.culling_limit,
            self.best_hit_overhang,
            self.best_hit_score_edge,
        ) {
            return Err(SemanticOptionsError::from(message).into());
        }
        // LOSAT's limit, for values that NCBI's checks above accept: an infinite e-value (`+inf`,
        // `1e999`) or DBL_MAX with BLASTX's composition-based redo (decision D12,
        // `protein_options_check::check_evalue_limit`). NaN (`-nan`, `+nan`; NCBI's argument
        // reads `inf` and `nan` without a sign as no number), both values without the redo and
        // with RPSTBLASTN's, whose traceback drops an empty list itself
        // (`protein_options_check::composition_redo_reads_empty_lists`), run as NCBI runs them
        // (line RG item X-evalue-nan; until then the infinities and NaN were refused, and DBL_MAX
        // ran with the redo).
        // Every word size of NCBI's, 2 to 7, runs (item SC9 of line NP).
        crate::blastinput::protein_options_check::check_evalue_limit(
            self.evalue,
            crate::blastinput::protein_options_check::composition_redo_reads_empty_lists(
                composition != 0,
                self.rpstblastn.is_some(),
            ),
            self.program().refusal,
        )?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_handle.cpp:429-433
        let fast = self.task == "blastx-fast";
        let word_size = self.word_size.unwrap_or(if fast { 5 } else { 3 });
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:288-300
        // (BLASTX's query is protein for these arguments: blastx_args.cpp:74 passes
        // the negation of `kQueryIsProtein`.) A word size given on the command line above 4 is the compressed
        // table with its own threshold (19.3, 21 or 20.25), and one of 4 or less leaves the task's:
        // `-task blastx-fast -word_size 3` is the standard table with threshold 20
        // (api/blast_options_local_priv.hpp:612-619).
        let task_threshold = if fast { 20.0 } else { 12.0 };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:604-622
        // The task's threshold 12 (`BLAST_WORD_THRESHOLD_BLASTX`) is the matrix's suggestion
        // (BLOSUM62's 11 + 1 for a translated query); blastx-fast's 20 and the 19.3, 21 and 20.25
        // of `-word_size` 5, 6 and 7 are not the default, and stay.
        let threshold = match self.threshold {
            Some(threshold) => threshold,
            None if !command_line => task_threshold,
            None if self.word_size == Some(5) => 19.3,
            None if self.word_size == Some(6) => 21.0,
            None if self.word_size == Some(7) => 20.25,
            None if fast => task_threshold,
            None => suggested_threshold(SuggestionProgram::TranslatedQuery, &matrix_bytes),
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:485-497
        // (blastx's handle: window 40)
        let window_size = match self.window_size {
            Some(window) => window,
            None if command_line => suggested_window_size(&matrix_bytes),
            None => 40,
        };
        // NCBI 2.17.0 crashes on IDENTITY with the compressed lookup table (`-word_size` 5 to 7,
        // blastx-fast): LOSAT refuses it (ungapped searches only: a gapped one stops at NCBI's
        // matrix error first).
        crate::blastinput::protein_options_check::check_identity_compressed_lookup(
            &matrix_bytes,
            word_size > 4,
            word_size,
            self.program().app,
            self.program().refusal,
        )?;
        // A search strategy's word size below 2 (the command line takes 2 or more): NCBI builds a
        // lookup table of one letter, which LOSAT's tables do not have (as BLASTP).
        if word_size < 2 {
            bail!(
                "-word_size {word_size} (the lookup table) is not supported by LOSAT's {}",
                self.program().refusal
            );
        }
        // The counts are at most `i32::MAX` (the options are `Int4`).
        let hitlist_size = counts.hitlist_size as i32;
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:250
        // rpstblastn_app.cpp does not set it (as rpsblast's and psiblast's apps): its tabular
        // formats keep their own delimiter, the tab or the comma (`TabularSpec::of_app`;
        // `delim=` is still checked).
        let app = self.request_kind();
        let tabular = crate::blastinput::app::ReportFormat::from_number(choice.number)
            .and_then(|format| crate::report::tabular::TabularSpec::of_app(format, choice, app))
            .map(crate::report::tabular::TabularSpec::intern);
        let options = ResolvedOptions {
            word_size,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:60-67
            // RPSTBLASTN's threshold is 0: its reports print none.
            threshold: if self.rpstblastn.is_some() {
                0.0
            } else {
                threshold
            },
            lookup_type: if word_size > 4 {
                COMPRESSED_AA_LOOKUP_TABLE
            } else {
                AA_LOOKUP_TABLE
            },
            matrix: String::from_utf8_lossy(&matrix_bytes).into_owned(),
            matrix_bytes,
            scoring: scoring.unwrap_or(crate::config::ScoringMatrix::Blosum62),
            shown_scoring: scoring.unwrap_or(crate::config::ScoringMatrix::Blosum62),
            unknown_matrix: scoring.is_none(),
            matrix_file: None,
            gap_open,
            gap_extend,
            gapped: !self.ungapped,
            composition,
            use_sw_tback: self.use_sw_tback,
            seg,
            soft_masking: self.soft_masking,
            strand: self.strand.clone(),
            query_gencode: self.query_gencode,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:99-115
            // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:123-145
            // `-xdrop_ungap`, `-xdrop_gap` and `-xdrop_gap_final` replace them
            // (blast_args.cpp:276-286).
            x_dropoff: self.xdrop_ungap.unwrap_or(7.0),
            gap_x_dropoff: self.xdrop_gap.unwrap_or(15.0),
            gap_x_dropoff_final: self.xdrop_gap_final.unwrap_or(25.0),
            gap_trigger: 22.0,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:150-156
            // `-dbsize` (`CBlastOptions::SetDbLength`, blast_args.cpp:2570-2572).
            db_length: self.dbsize.unwrap_or(0),
            effective_search_space: self.searchsp.unwrap_or(0),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:922-923
            // `-searchsp` sets OLD_FSC (blast_args.cpp:303-307, `parameters::gumbel_block`).
            old_fsc: crate::report::archive::read::import::ImportRun::old_fsc(
                self.import.as_ref(),
                self.searchsp,
            ),
            window_size,
            evalue: self.evalue,
            sum_stats: self.sum_stats.unwrap_or(true),
            max_intron_length: self.max_intron_length,
            max_hsps: self.max_hsps.unwrap_or(0),
            query_cov_hsp_perc: self.qcov_hsp_perc.unwrap_or(0.0),
            culling_limit: self.culling_limit.unwrap_or(0),
            best_hit: self.best_hit(),
            subject_besthit: self.subject_besthit,
            hitlist_size,
            num_descriptions: counts.num_descriptions as i32,
            num_alignments: counts.num_alignments as i32,
            formatting: self.formatting,
            outfmt,
            show_gis: self.show_gis,
            // Set at the program's setup (`blastinput::app::html_links`, native.rs `run_inner`,
            // local.rs `check_resolutions`).
            html: None,
            is_html: self.html,
            tabular,
            taxdb_found: false,
            subject_taxdb: None,
            filtered_empty: false,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-175
            // A negative window (a search strategy's; the command line takes `-window_size` from
            // 0) leaves NCBI's diagonal table with entries and an offset that carry from one
            // subject to the next, and with `-num_threads` above 1 NCBI's threads share the
            // subjects by timing: the search runs on one thread, as NCBI's `-num_threads 1`.
            num_threads: if window_size < 0 { 1 } else { self.num_threads },
            query_range: None,
            rpstblastn: self.rpstblastn.clone(),
            db_mask: None,
            app: self.app(),
        };
        // The gapped X-drops that NCBI's kernels cannot size are refused before the search.
        super::parameters::check_gapped_x_drops(&options)?;
        Ok(options)
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-220
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:276-290
    /// Runs the search with the settings of the program's application start
    /// (`ApplicationStart::settings`).
    pub(crate) fn run(
        mut self,
        settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    ) -> Result<()> {
        // An `-import_search_strategy` was imported by the caller (`import::apply`), before the
        // run. `IdScope` is only needed for `-subject` searches (query-vs-subject sharing and
        // `-subject` query-repeat checks); skipping it on `-db` avoids unused per-query hashing and
        // map growth. A query that the scope finds a subject record by is resolved where the loop
        // takes its batch (`native::SubjectRecords::resolve`, line RG-XT item X7-6), not refused at
        // its read.
        self.id_scope = (self.parse_deflines && self.db.is_none())
            .then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
        super::native::run(&self, settings)
    }

    /// The program of the run's texts (`ProgramName`).
    pub(crate) fn program(&self) -> ProgramName {
        ProgramName::running(&self.rpstblastn, self.app())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:85-139
    /// The letters of a reader batch of the run (`GetQueryBatchSize`): `BATCH_SIZE` when it is
    /// set, else the program's default (BLASTX's, or RPSTBLASTN's for an RPSTBLASTN run).
    pub(crate) fn query_batch_size(&self) -> Result<u32> {
        let default = match self.rpstblastn {
            Some(_) => super::query_setup::RPSTBLASTN_BATCH_SIZE,
            None => super::query_setup::BATCH_SIZE,
        };
        crate::blastinput::app::query_batch_size(default as u32)
    }

    /// `-seg` as NCBI's filtering handler reads it (`app::read_seg_option`).
    pub(crate) fn seg_spec(&self) -> std::result::Result<SegSpec, &'static str> {
        crate::blastinput::app::read_seg_option(os_str_bytes(&self.seg))
    }

    /// The `-db` value as NCBI keeps it (`seqdb::db_argument_name`), when given.
    pub fn database_name(&self) -> Option<Vec<u8>> {
        self.db
            .as_deref()
            .map(|db| crate::seqdb::db_argument_name_bytes(&os_str_bytes(db)).to_vec())
    }
}

#[cfg(test)]
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3630-3642
#[path = "args_tests.rs"]
mod tests;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3636-3639
// The native app catches this category after stream extraction. Product scope
// refusals retain the separate registered CLI-v2 boundary.
#[derive(Debug)]
pub(crate) struct SemanticOptionsError(pub std::borrow::Cow<'static, [u8]>);

impl From<&'static str> for SemanticOptionsError {
    fn from(message: &'static str) -> Self {
        Self(std::borrow::Cow::Borrowed(message.as_bytes()))
    }
}

impl From<String> for SemanticOptionsError {
    fn from(message: String) -> Self {
        Self(std::borrow::Cow::Owned(message.into_bytes()))
    }
}

/// A message's bytes (`stats::protein_options::print_matrix_message`).
impl From<Vec<u8>> for SemanticOptionsError {
    fn from(message: Vec<u8>) -> Self {
        Self(std::borrow::Cow::Owned(message))
    }
}
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-175
/// The text of the message; a byte that is not UTF-8 reads as U+FFFD (the error keeps it).
impl std::fmt::Display for SemanticOptionsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.0))
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3638-3638
impl std::error::Error for SemanticOptionsError {}
