//! Command-line arguments for BLASTP

use anyhow::{bail, Result};
use std::path::PathBuf;

use crate::algorithm::common::unknown_matrix::{ungapped_matrix, NamedMatrix, UngappedMatrix};
use crate::config::{ProteinScoringSpec, ScoringMatrix};

pub use crate::blastinput::value_parsers::SegSpec as BlastpSegSpec;
use crate::blastinput::value_parsers::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:825-876
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlastpCompositionMode {
    NoCompositionBasedStats,
    CompositionBasedStats,
    CompositionMatrixAdjust,
    ForceFullMatrixAdjust,
}

/// How a format's formatter cuts an app's traceback hit lists to the hit list size
/// (`BlastpApp::list_cut`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ListCut {
    /// The lists as the search made them.
    Uncut,
    /// A copy of the lists cut after the round's PSSM and inclusion set are made from them.
    AfterPssm,
    /// The round's lists cut in place before its PSSM and inclusion set are made (psiblast's XML).
    BeforePssm,
}

/// How psiblast's archives (outfmt 11) take part in a search whose first format is another and
/// which makes a PSSM of its subjects (`BlastpArgs::archive_share`, LOSAT_X_PSIARCH): that format's
/// reads make each next round's PSSM, and the one that is saved after the last, which can differ
/// from the archive's own run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArchiveShare {
    /// The rule of `BlastpArgs::archive_joins` holds: the archives share the search while each
    /// round's reads are those of their own run (the round driver's check at each round
    /// boundary, `blast_engine::archive_reads`) and stop at the first where they may differ.
    Checked,
    /// The rule refuses (the search is the organism report's, outfmt 18, which keeps the lists as
    /// the archive's does): the archives stop before the search, writing nothing, and the caller runs
    /// them alone (`api::alone`).
    Alone,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:877-886
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:44-56
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:418-421
// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:117-120
/// The NCBI application whose search the blastp engine runs: blastp, the first round of
/// psiblast (`algorithm/psiblast`), whose program is `ePSIBlast` (`eBlastTypePsiBlast` in the
/// core) with blastp's search until a PSSM exists except blastp's restricted gapped alignment
/// (blast_parameters.c:852-855, `blast_engine::blastp_restricted_align_enabled`), or rpsblast
/// (`algorithm/rpsblast`), whose search blastp's driver hands to the RPS engine
/// (`algorithm::rps_search`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BlastpApp {
    #[default]
    Blastp,
    Psiblast,
    Rpsblast,
    /// deltablast (`algorithm/deltablast`): psiblast's rounds (`is_psi`) whose round 1 searches
    /// the PSSM of the conserved domains that an RPS search of the query found.
    Deltablast,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242
/// The size of deltablast's query batches: it reads `BATCH_SIZE` (an error of its value stops every
/// run) and searches batches of one query only with more than one round (`more_rounds`;
/// `-num_iterations` 0 too reads batches of the size).
pub(crate) fn deltablast_query_batch_size(more_rounds: bool) -> Result<u32> {
    let size = crate::blastinput::app::query_batch_size(10000)?;
    Ok(if more_rounds { 1 } else { size })
}

impl BlastpApp {
    /// Whether the app runs psiblast's rounds and PSSM searches: psiblast and deltablast.
    pub fn is_psi(self) -> bool {
        matches!(self, BlastpApp::Psiblast | BlastpApp::Deltablast)
    }

    /// The program's name in NCBI's messages (`Warning: [psiblast] ...`) and reports
    /// (`# PSIBLAST 2.17.0+` in upper case): its application's name
    /// (`options::RequestKind::application`, the table of the names).
    pub fn ncbi_name(self) -> &'static str {
        self.request_kind().application()
    }

    /// The program type of the app's Seq-aligns where BLASTP does not name it
    /// (`RunRecord::program_type`): psiblast's (every round), deltablast's (every round), and
    /// rpsblast's.
    pub fn program_type(self) -> Option<crate::report::record::ProgramType> {
        use crate::report::record::ProgramType;
        match self {
            BlastpApp::Blastp => None,
            BlastpApp::Psiblast => Some(ProgramType::PsiBlast),
            BlastpApp::Deltablast => Some(ProgramType::DeltaBlast),
            BlastpApp::Rpsblast => Some(ProgramType::RpsBlast),
        }
    }

    /// The app's NCBI application (`options::RequestKind`).
    pub fn request_kind(self) -> crate::report::archive::options::RequestKind {
        use crate::report::archive::options::RequestKind;
        match self {
            BlastpApp::Blastp => RequestKind::Blastp,
            BlastpApp::Psiblast => RequestKind::Psiblast,
            BlastpApp::Deltablast => RequestKind::Deltablast,
            BlastpApp::Rpsblast => RequestKind::Rpsblast,
        }
    }

    /// Whether the app's Seq-aligns come from traceback hit lists longer than `max_target_seqs`
    /// that the formatter then cuts (`PruneSeqalign`): psiblast's larger lists, and rpsblast's
    /// merged volumes. `# N hits found` of outfmt 7 counts before the cut.
    pub fn prunes_after_traceback(self) -> bool {
        matches!(
            self,
            BlastpApp::Psiblast | BlastpApp::Rpsblast | BlastpApp::Deltablast
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:707-711
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2362
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:873-901
    /// How the formatter of the output format `outfmt` cuts the app's hit lists: the one owner of
    /// this rule for the search (`report_prep::report_values` reads it of the first format) and
    /// for the library's grouping of formats into searches (`api::run::search_groups`), since a
    /// search's lists are cut once for all its reports. `WriteArchive` and the organism report
    /// (`x_PrintTaxReport`, outfmt 18) cut nothing; psiblast's XML formatter and its XML2 and JSON
    /// formatters (outfmt 13 to 16) cut the round's results themselves before the round's PSSM and
    /// inclusion set are made (`TrimSeqAlign`); the other formats of psiblast and rpsblast cut a
    /// copy after them (`PruneSeqalign`); the lists of the other apps are never longer than the
    /// formats show.
    pub fn list_cut(self, outfmt: i32) -> ListCut {
        use crate::blastinput::app::output_format::{
            ARCHIVE_FORMAT, JSON, TAX_FORMAT, XML, XML2_S,
        };
        match (self, outfmt) {
            _ if !self.prunes_after_traceback() => ListCut::Uncut,
            (_, ARCHIVE_FORMAT | TAX_FORMAT) => ListCut::Uncut,
            (BlastpApp::Psiblast | BlastpApp::Deltablast, XML | JSON..=XML2_S) => {
                ListCut::BeforePssm
            }
            _ => ListCut::AfterPssm,
        }
    }

    /// The cut by which each format of `numbers` (a call's `-outfmt` numbers in the order of its
    /// searches' formats) is searched with others: formats of one value share one search
    /// (`api::run::search_groups`, the Web adapter's `search_groups`, the engine's check in
    /// `resolve_for_formats`). It is the format's `list_cut`, except that the archive (outfmt 11)
    /// joins the formats that cut a copy of the lists after the round's PSSM where one of them
    /// comes before it and `joins` says so (`BlastpArgs::archive_joins`, LOSAT_X_PSIARCH; asked
    /// once, and only there): such a search keeps the lists before the cut for the archive
    /// (`report_prep::report_values`). The first of them is the search's first format, which
    /// decides its reads of the subjects, so an archive that comes first keeps its own search;
    /// and the archive does not join where the organism report (outfmt 18) is asked, whose search
    /// keeps the lists as the archive's does (the two stay one search, which keeps no copy).
    /// `joins` false gives each format's `list_cut`.
    pub fn search_cuts(self, numbers: &[i32], joins: impl FnOnce() -> bool) -> Vec<ListCut> {
        use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TAX_FORMAT};
        let organism_report = numbers.contains(&TAX_FORMAT);
        let mut joins = Some(joins);
        let mut joined: Option<bool> = None;
        let mut after_pssm = false;
        numbers
            .iter()
            .map(|&number| {
                let cut = self.list_cut(number);
                after_pssm |= cut == ListCut::AfterPssm;
                match cut {
                    ListCut::Uncut
                        if after_pssm && number == ARCHIVE_FORMAT && !organism_report =>
                    {
                        let joined = *joined
                            .get_or_insert_with(|| joins.take().is_some_and(|joins| joins()));
                        match joined {
                            true => ListCut::AfterPssm,
                            false => ListCut::Uncut,
                        }
                    }
                    cut => cut,
                }
            })
            .collect()
    }

    /// The name in LOSAT's rejections ("... is not supported by LOSAT's PSIBLAST").
    pub fn name(self) -> &'static str {
        match self {
            BlastpApp::Blastp => "BLASTP",
            BlastpApp::Psiblast => "PSIBLAST",
            BlastpApp::Rpsblast => "RPSBLAST",
            BlastpApp::Deltablast => "DELTABLAST",
        }
    }

    /// The application's name in NCBI's posts (`[psiblast]`).
    pub fn post_name(self) -> &'static str {
        match self {
            BlastpApp::Blastp => "blastp",
            BlastpApp::Psiblast => "psiblast",
            BlastpApp::Rpsblast => "rpsblast",
            BlastpApp::Deltablast => "deltablast",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BlastpCompBasedStats {
    pub mode: BlastpCompositionMode,
    pub unified_p: bool,
}

impl BlastpCompBasedStats {
    #[inline]
    pub fn is_enabled(&self) -> bool {
        self.mode != BlastpCompositionMode::NoCompositionBasedStats
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:825-886
    pub fn to_ncbi_cli_string(self) -> String {
        let mode = match self.mode {
            BlastpCompositionMode::NoCompositionBasedStats => '0',
            BlastpCompositionMode::CompositionBasedStats => '1',
            BlastpCompositionMode::CompositionMatrixAdjust => '2',
            BlastpCompositionMode::ForceFullMatrixAdjust => '3',
        };
        if self.unified_p && self.mode != BlastpCompositionMode::NoCompositionBasedStats {
            format!("{mode}u")
        } else {
            mode.to_string()
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:838-886
#[cfg(any(losat_web_abi_v1, test))]
pub fn parse_comp_based_stats(value: &str) -> Result<BlastpCompBasedStats, String> {
    let mut chars = value.chars();
    let Some(first) = chars.next() else {
        return Err("composition-based statistics option cannot be empty".to_string());
    };

    let mode = match first {
        '0' | 'F' | 'f' => BlastpCompositionMode::NoCompositionBasedStats,
        '1' => BlastpCompositionMode::CompositionBasedStats,
        '2' | 'D' | 'd' | 'T' | 't' => BlastpCompositionMode::CompositionMatrixAdjust,
        '3' => BlastpCompositionMode::ForceFullMatrixAdjust,
        _ => {
            return Err(format!(
                "invalid composition-based statistics mode '{value}'"
            ))
        }
    };

    // CLI v2 requires the complete mode token. NCBI blast_args.cpp:879-883:
    // for BLASTP with composition-based statistics enabled, NCBI accepts 'u' or 'U'
    // (it lowercases first) to enable unified p-values (`SetUnifiedP`); LOSAT accepts
    // only lowercase 'u', and only on enabled modes.
    let unified_p = match (chars.next(), chars.next()) {
        (None, None) => false,
        (Some('u'), None) if mode != BlastpCompositionMode::NoCompositionBasedStats => true,
        _ => {
            return Err(format!(
                "invalid composition-based statistics token '{value}'"
            ))
        }
    };

    Ok(BlastpCompBasedStats { mode, unified_p })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:55-83
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlastpLookupTableType {
    AaLookupTable,
    CompressedAaLookupTable,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:85-148
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_advprot_options.cpp:48-66
// CLI v2 names/defaults: NCBI c++/src/algo/blast/blastinput/blast_args.cpp:
// 166-170,203-207,332-349,2657-2660,3158-3163; cmdline_flags.cpp:46-94.
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:44-60
/// BLASTP's `-task`: the command line's parser, and the check of `run_local` (`TaskParser::check`).
pub(crate) const BLASTP_TASK: TaskParser = task_parser("BLASTP", "blastp");

// The values are those that NCBI's argument reader read (`ncbi_app::args`, `from_args`), with
// NCBI's declared constraints only; the checks that NCBI makes after reading the
// arguments are in `check_options`, in NCBI's order.
#[derive(Debug, Clone)]
pub struct BlastpArgs {
    /// The arguments that the command line gave, for the import of a search strategy
    /// (`cli::GivenArguments`; read only with `-import_search_strategy`).
    pub(crate) given: crate::cli::GivenArguments,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3425-3427
    // `-` (the default) is standard input.
    pub query: PathBuf,
    // Optional for the parser: a missing `-subject` is NCBI's error after the parsing
    // (`blastinput/app.rs` `missing_subject_error`).
    pub subject: Option<PathBuf>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2191-2199
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2364-2371
    // (and the same exclusion for `-subject_loc`, blast_args.cpp:2377-2381). NCBI's argument reader reports the
    // exclusion (`cli::reader`).
    pub db: Option<std::ffi::OsString>,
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
    /// The ids of the search's records under `-parse_deflines` (`run`).
    pub id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:234-238
    pub searchsp: Option<i64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_handle.cpp:225-228
    // `blastp-short` (word size 2, PAM30 9/1, `BlastpTaskOptions::create`) runs the lookup table
    // of word size 2 (item SC3).
    pub task: String,
    // An omitted value keeps the default of the task (10).
    pub evalue: Option<f64>,
    pub threshold: Option<f64>,
    pub word_size: Option<i32>,
    pub num_threads: usize,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3168-3181
    // `-mt_mode` is read and has no effect: LOSAT's output is the same at every thread count
    // and for every value, and equals NCBI's `-num_threads 1` output (Owner 2026-10-13;
    // CLI DECISIONS 5). NCBI's `-mt_mode 1` (and `0` when it chooses to split by queries)
    // runs the queries in batches and writes the end of an outfmt 0 report or each XML
    // document per batch (`blastn_app.cpp:134-170`, `blastx_app.cpp` `x_RunMTBySplitQuery`);
    // that framing is not reproduced. The value must be 0 to 2 and `-num_threads` must be
    // given with it, as in NCBI (NCBI's argument reader checks the dependency, `cli::reader`).
    pub mt_mode: Option<u8>,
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
    // An omitted value keeps the default hit list size (500) and NCBI's numbers of
    // descriptions and alignments of the pairwise report (500, 250).
    pub max_target_seqs: Option<usize>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2665-2685,2732-2738: 0 or more; -max_target_seqs excludes both.
    pub num_descriptions: Option<usize>,
    pub num_alignments: Option<usize>,
    /// `-line_length`, `-sorthits` and `-sorthsps` (NCBI's formatting handler,
    /// `blastinput::report_counts::FormattingArgs`; psiblast's and rpsblast's from their own
    /// parsers, `into_blastp_args`). Only blastp's report sorts (`ResolvedBlastpArgs::sort`).
    pub formatting: crate::blastinput::report_counts::FormattingArgs,
    pub max_hsps_per_subject: Option<usize>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:196-201,313-315: no filter when omitted or 0.
    pub qcov_hsp_perc: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3335-3340
    /// If the query range of a hit is enveloped by that of at least this many
    /// higher-scoring hits, delete the hit (default: 0, no culling).
    pub culling_limit: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3304-3328
    // With `-culling_limit` NCBI refuses the command line, LOSAT's parser too (with its own
    // text, as for the other exclusions). psiblast's are its parser's
    // (`PsiblastArgs::best_hit_overhang`); rpsblast has neither.
    /// Best Hit algorithm overhang value (recommended value: 0.1)
    pub best_hit_overhang: Option<f64>,
    /// Best Hit algorithm score edge value (recommended value: 0.1)
    pub best_hit_score_edge: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3329,3347-3349
    /// Return only the best HSP for each non overlapping query region
    pub subject_besthit: bool,
    pub ungapped: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:209-229, 276-286
    // BLASTP's X-drops in bits; `None`: the defaults of every task (`ResolvedBlastpArgs`).
    // psiblast's are its parser's (`PsiblastArgs::xdrop_ungap`); rpsblast's are its RPS engine's
    // (`rps`).
    pub xdrop_ungap: Option<f64>,
    pub xdrop_gap: Option<f64>,
    pub xdrop_gap_final: Option<f64>,
    pub window_size: Option<i32>,
    pub matrix: Option<std::ffi::OsString>,
    pub gap_open: Option<i32>,
    pub gap_extend: Option<i32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:796-797
    // Read when NCBI's handler reads it (`blastinput/app.rs` `parse_comp_based_stats`).
    pub comp_based_stats: std::ffi::OsString,
    // Read when NCBI's filtering handler reads it (`blastinput/app.rs` `parse_seg_option`);
    // an omitted value keeps the default of the task (no filtering).
    pub seg: Option<std::ffi::OsString>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:339-342
    pub soft_masking: Option<bool>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1938-1942,2549-2557
    pub lcase_masking: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:804-806
    pub use_sw_tback: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1945-1949
    // Read by the query options handler (`check_options`).
    pub query_loc: Option<std::ffi::OsString>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2372-2376
    // Read by the database arguments handler when it reads the subjects (`run`).
    pub subject_loc: Option<std::ffi::OsString>,
    // NCBI's argument is a string (c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660), parsed before the option
    // handlers (`blastinput/app.rs` `parse_formatting_string`).
    pub outfmt: std::ffi::OsString,
    /// The run's BLAST archive (outfmt 11), made by `run` and `run_local` before the search
    /// reads the arguments (`archive::handle_for`).
    pub archive: Option<crate::report::archive::ArchiveHandle>,
    /// The run's search strategy export (`-export_search_strategy`), made by `run` and by LOSAT
    /// Web's `web_adapter::give_strategy` (`strategy::StrategyExport::for_args`).
    pub strategy: Option<crate::report::archive::strategy::StrategyExport>,
    /// The recorded options of the search strategy's requests of an application whose search is
    /// BLASTP's (psiblast, rpsblast: `archive::option_inputs`), made by its command line from its
    /// own arguments as given, with `-export_search_strategy`; `None` for BLASTP's.
    pub request_inputs: Option<Box<crate::report::archive::options::OptionInputs>>,
    /// The application whose search this is: psiblast's command line sets it
    /// (`algorithm/psiblast`).
    pub app: BlastpApp,
    /// The `[BLAST] BLASTDB` setting through which a `-subject` search's tabular reports look for
    /// the taxonomy database (`common::database::subject_taxonomy`), which a search of records of
    /// the library (`api::run`) or of LOSAT Web (`web/adapter`) takes from its run's application
    /// settings (`api::start::give_subject_taxdb`); `None` on the command line, which passes its
    /// settings. Not a public option.
    pub taxdb_setting: Option<crate::algorithm::common::database::TaxdbSetting>,
    /// The settings by which the options' resolution looks up the file of an ungapped search's
    /// `-matrix` that NCBI's tables do not have (`ResolvedBlastpArgs::matrix_file`): the command
    /// line's own settings (`search_cli`, `search_database`) and, for a `-subject` search of the
    /// library or of LOSAT Web, its run's (`api::start::give_subject_matrix_search`, from the
    /// run's application start); `None` otherwise. Not a public option.
    pub matrix_search: Option<crate::blastinput::ncbi_environment::MatrixSearch>,
    /// The writes of the database handler's reading of the taxid or seqid list of `-db`
    /// (`DbFilterArgs::resolve`: the posts of a missing taxonomy file, the standard error line of
    /// a dropped token of a seqid list), with their kinds, set where the run reads the list
    /// (`blast_engine::resolve_db_list`): psiblast's second `SetOptions` of a PHI-BLAST search
    /// with rounds runs that handler again and writes them again (`PhiRounds::db_handler`). Empty
    /// elsewhere. Not a public option.
    pub(crate) db_handler_writes: crate::report::archive::DiagnosticWrites,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1117-1119
    /// psiblast's `-inclusion_ethresh`; `None` keeps the options' default
    /// (`PSI_INCLUSION_ETHRESH`, which blastp's options have too).
    pub inclusion_ethresh: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:584-591
    /// psiblast's `-gap_trigger` in bits (`CGapTriggerArgs`); `None` keeps the options' default
    /// (`BLAST_GAP_TRIGGER_PROT`, 22 bits), the only value of blastp and rpsblast, which have no
    /// such argument.
    pub gap_trigger: Option<f64>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1460-1471 (cited at
    // `ResolvedBlastpArgs::sum_stats`)
    /// psiblast's `-sum_stats true` (`CGenericSearchArgs`): every round links the HSPs of each
    /// subject with sum statistics (`core::link_hsps`). blastp has no such argument; rpsblast's
    /// `-sum_stats` is `RpsSearch::sum_stats` (`ResolvedBlastpArgs::rps_search`).
    pub sum_stats: bool,
    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_input.hpp:180-182
    // The position in the whole input of the first of these records, as a reader's counter
    // starts there (`api::run_batches`): a query's `Query_N` in the messages. 0 on the command
    // line, whose records are the whole input.
    pub first_query_ordinal: usize,
    /// Whether these records are one query batch of a run (`api::run_batches`), whatever their
    /// letters (`app::call_batch_size`), which a later batch may follow: the search notes what its
    /// prefetch loads for it (`SeqDb::prefetch_blobs`),
    /// as a block of the block search before the last does (`BlastpReports::last_call`). No
    /// argument of the command line sets this, as no later call asks where its run reads all its
    /// titles in one call, and the search again of the batches before a failed one starts the
    /// models of NCBI's caches again (`BlastpDatabase::restart_taxonomy`).
    pub(crate) one_query_batch: bool,
    /// Single-batch scope hand-off from `api::run_batches` (`query_batch::BatchScope`): either
    /// LOSAT's refusal of a record whose id matches a query of an earlier call
    /// (`BatchScope::Refusal`, stopping the batch in the command line's form; line WQA D10 round 5,
    /// 2026-11-20) or pre-applied views of queries repeating an earlier call's record
    /// (`BatchScope::Repeats`). `None` on the command line. Not a public option.
    pub(crate) batch_scope: Option<crate::blastinput::query_batch::BatchScope>,
    /// psiblast's PSSM options (`-save_pssm_after_last_round`, `-save_each_pssm`,
    /// `-out_ascii_pssm`, `-pseudocount`); `None` for blastp.
    pub psiblast_pssm: Option<crate::algorithm::psiblast::pssm::PsiblastPssmOptions>,
    /// rpsblast's options that its RPS engine applies (`algorithm::rps_search`); `None` for
    /// blastp and psiblast.
    pub rps: Option<crate::algorithm::rps_search::engine::RpsSearch>,
    /// deltablast's options besides psiblast's (made by `algorithm::deltablast`); `None` for the
    /// others.
    pub delta: Option<DeltaOptions>,
}

/// deltablast's options besides psiblast's (`BlastpArgs::delta`), made by `algorithm::deltablast`
/// and read by blastp's domain search (`blast_engine::delta_hooks`).
#[derive(Debug, Clone)]
pub struct DeltaOptions {
    /// `-domain_inclusion_ethresh`: the E-value below which a domain hit joins the PSSM.
    pub domain_inclusion_ethresh: f64,
    /// `-show_domain_hits`: each query's domain search results are reported before its results
    /// (`blast_engine::delta_hooks::DomainFormatter`, item PS13b).
    pub show_domain_hits: bool,
    /// The domain search's arguments: rpsblast's on `-rpsdb`, with the E-value of the domain
    /// search and the query's lower-case masking.
    pub domain: Box<BlastpArgs>,
    /// What the searches of the run share of the domain search (`blast_engine::DomainRun`): the
    /// settings of the run's start and the held domain database.
    pub(crate) domain_run: super::blast_engine::DomainRun,
}

impl BlastpArgs {
    /// The `-db` value as NCBI keeps it (white space at its ends removed), `None` for a
    /// search of `-subject`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
    pub fn database_name(&self) -> Option<Vec<u8>> {
        self.db.as_deref().map(|db| {
            crate::seqdb::db_argument_name_bytes(&crate::utils::os_bytes::os_str_bytes(db)).to_vec()
        })
    }

    // No NCBI counterpart: NCBI's command line runs one search of one format.
    /// These arguments for a later search of their call, which reads its queries apart from the
    /// call's first (`api::local_blast::ReportOutputs::search_spans_apart`): its search strategy
    /// written nowhere (`StrategyExport::later_search`) and none of its PSSM files kept
    /// (`keep_no_pssm_files`): the call's files are its first search's.
    pub(crate) fn later_search(&mut self) {
        crate::report::archive::strategy::StrategyExport::later_search(&mut self.strategy);
        self.keep_no_pssm_files();
    }

    /// None of psiblast's PSSM files kept (`-out_pssm`, `-out_ascii_pssm`; `RunFiles::unkept`), and
    /// numbered in streams of their own (`PssmVersions`), for a search of the call after the one
    /// that writes them (`later_search`; the rerun of a joined archive,
    /// `api::alone::rerun_command`): it neither writes them again nor moves on the numbers
    /// of `-save_each_pssm` or the state of the `-out_ascii_pssm` stream that the call's
    /// arguments share with its other searches.
    pub(crate) fn keep_no_pssm_files(&mut self) {
        if let Some(pssm) = self.psiblast_pssm.as_mut() {
            pssm.run_files = crate::report::run_files::RunFiles::unkept();
            pssm.versions = crate::algorithm::psiblast::pssm::PssmVersions::default();
        }
    }

    /// psiblast's PSSM files written where the call writes them, numbered in streams of their own
    /// from the start (`PssmVersions`): the run alone of a call's first format
    /// (`api::alone::alone_command`), which writes the call's PSSM files again from their start,
    /// as its command line writes them.
    pub(crate) fn renumber_pssm_files(&mut self) {
        if let Some(pssm) = self.psiblast_pssm.as_mut() {
            pssm.versions = crate::algorithm::psiblast::pssm::PssmVersions::default();
        }
    }

    // No NCBI counterpart: NCBI's programs read `CArgs` where their option handles take each value
    // (line RG DECISIONS K4i-3-1).
    /// The options of `args`, blastp's arguments as NCBI's argument reader read them
    /// (`ncbi_app::args`): each key as given, or its default in NCBI's tables where the option
    /// has one, each flag whether it was given, and the run's state, which the run fills in at
    /// its start.
    pub(crate) fn from_args(
        args: &crate::ncbi_app::args::Args,
    ) -> Result<Self, crate::ncbi_app::args::NotConverted> {
        Ok(BlastpArgs {
            given: crate::cli::GivenArguments::from_args(args),
            query: args.option_or_default("query")?,
            subject: args.given_option("subject")?,
            db: args.given_option("db")?,
            db_filter: crate::blastinput::db_filter::DbFilterArgs::from_args_with_ipg(args)?,
            db_mask: crate::blastinput::db_mask::DbMaskArgs::from_args(args)?,
            dbsize: args.given_option("dbsize")?,
            show_gis: args.flag("show_gis"),
            html: args.flag("html"),
            parse_deflines: args.flag("parse_deflines"),
            id_scope: Default::default(),
            searchsp: args.given_option("searchsp")?,
            task: args.option_or_default("task")?,
            evalue: args.given_option("evalue")?,
            threshold: args.given_option("threshold")?,
            word_size: args.given_option("word_size")?,
            num_threads: args.option_or_default("num_threads")?,
            mt_mode: args.given_option("mt_mode")?,
            out: args.given_option("out")?,
            export_search_strategy: args.given_option("export_search_strategy")?,
            import_search_strategy: args.given_option("import_search_strategy")?,
            import: Default::default(),
            max_target_seqs: args.given_option("max_target_seqs")?,
            num_descriptions: args.given_option("num_descriptions")?,
            num_alignments: args.given_option("num_alignments")?,
            formatting: crate::blastinput::report_counts::FormattingArgs::from_args(args)?,
            max_hsps_per_subject: args.given_option("max_hsps")?,
            qcov_hsp_perc: args.given_option("qcov_hsp_perc")?,
            culling_limit: args.given_option("culling_limit")?,
            best_hit_overhang: args.given_option("best_hit_overhang")?,
            best_hit_score_edge: args.given_option("best_hit_score_edge")?,
            subject_besthit: args.flag("subject_besthit"),
            ungapped: args.flag("ungapped"),
            xdrop_ungap: args.given_option("xdrop_ungap")?,
            xdrop_gap: args.given_option("xdrop_gap")?,
            xdrop_gap_final: args.given_option("xdrop_gap_final")?,
            window_size: args.given_option("window_size")?,
            matrix: args.given_option("matrix")?,
            gap_open: args.given_option("gapopen")?,
            gap_extend: args.given_option("gapextend")?,
            comp_based_stats: args.option_or_default("comp_based_stats")?,
            seg: args.given_option("seg")?,
            soft_masking: args.given_option("soft_masking")?,
            lcase_masking: args.flag("lcase_masking"),
            use_sw_tback: args.flag("use_sw_tback"),
            query_loc: args.given_option("query_loc")?,
            subject_loc: args.given_option("subject_loc")?,
            outfmt: args.option_or_default("outfmt")?,
            archive: Default::default(),
            strategy: Default::default(),
            request_inputs: Default::default(),
            app: Default::default(),
            taxdb_setting: Default::default(),
            matrix_search: Default::default(),
            db_handler_writes: Default::default(),
            inclusion_ethresh: Default::default(),
            gap_trigger: Default::default(),
            sum_stats: Default::default(),
            first_query_ordinal: Default::default(),
            one_query_batch: Default::default(),
            batch_scope: Default::default(),
            psiblast_pssm: Default::default(),
            rps: Default::default(),
            delta: Default::default(),
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_handle.cpp:381-402
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:56-82
// The options of a task before the command line's values (BLAST_EXPECT_VALUE 10,
// BLAST_WORDSIZE_PROT 3, BLAST_WORD_THRESHOLD_BLASTP 11, BLOSUM62 11/1, window 40, SEG
// off for the advanced protein handle).
#[derive(Debug, Clone)]
struct BlastpTaskOptions {
    evalue: f64,
    matrix_name: String,
    gap_open: i32,
    gap_extend: i32,
    word_size: i32,
    threshold: f64,
    lookup_table_type: BlastpLookupTableType,
    window_size: i32,
    seg: BlastpSegSpec,
    chaining: bool,
}

impl BlastpTaskOptions {
    fn create(task: &str) -> Result<Self> {
        let mut options = Self {
            evalue: 10.0,
            matrix_name: "BLOSUM62".to_string(),
            gap_open: 11,
            gap_extend: 1,
            word_size: 3,
            threshold: 11.0,
            lookup_table_type: BlastpLookupTableType::AaLookupTable,
            window_size: 40,
            seg: BlastpSegSpec::No,
            chaining: false,
        };
        match task {
            "blastp" => {}
            "blastp-short" => {
                options.matrix_name = "PAM30".to_string();
                options.gap_open = 9;
                options.gap_extend = 1;
                options.evalue = 20000.0;
                options.word_size = 2;
                options.threshold = 11.0;
                options.lookup_table_type = BlastpLookupTableType::AaLookupTable;
            }
            "blastp-fast" => {
                options.word_size = 5;
                options.threshold = 20.0;
                options.lookup_table_type = BlastpLookupTableType::CompressedAaLookupTable;
                options.chaining = true;
            }
            _ => bail!("unsupported blastp task '{task}': expected one of blastp, blastp-fast, blastp-short"),
        }
        Ok(options)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:612-619
    fn set_word_size(&mut self, ws: i32) {
        self.word_size = ws;
        if self.lookup_table_type == BlastpLookupTableType::CompressedAaLookupTable && ws <= 4 {
            self.lookup_table_type = BlastpLookupTableType::AaLookupTable;
        } else if self.lookup_table_type == BlastpLookupTableType::AaLookupTable && ws > 4 {
            self.lookup_table_type = BlastpLookupTableType::CompressedAaLookupTable;
        }
    }
}

#[derive(Debug, Clone)]
pub struct ResolvedBlastpArgs {
    pub query: PathBuf,
    pub subject: PathBuf,
    /// `-parse_deflines`, for the reports of the `-subject` records whose ids it read.
    pub parse_deflines: bool,
    /// Whether the ids of the `-subject` records are read (`ImportRun::subject_ids_read`).
    pub(crate) subject_ids_read: bool,
    /// `-show_gis`, for the same reports.
    pub show_gis: bool,
    /// The `-html` links of the outfmt 0 to 4 reports (`blastinput::app::html_links`); None
    /// without `-html` or any of those formats.
    pub html: Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>,
    /// `-html` (NCBI's `CBlastFormat::m_IsHTML`, blast_format.cpp:90,224): the HTML form of the
    /// outfmt 0 to 4 and 18 reports (the organism report takes no links).
    pub is_html: bool,
    /// The `-db` value as NCBI keeps it (`db_name`), when the search is of a database.
    pub db: Option<Vec<u8>>,
    /// `-db_soft_mask` or `-db_hard_mask` as the command line keeps it (`DbMaskArgs::option`;
    /// series NP, M4b).
    pub db_mask: Option<crate::blastinput::db_mask::DbMaskOption>,
    /// The database masking as the formatter's opening resolved it (`open_names_at_formatter`:
    /// `DbMaskOption::resolve_id`, then `DbMaskOption::resolved`, in `make_formatter`); `None`
    /// before, and for a search without it.
    pub db_mask_resolved: Option<crate::blastinput::db_mask::ResolvedMask>,
    /// `-dbsize` (`eff_len_options->db_length`; 0 when it is not given).
    pub dbsize: i64,
    /// `-searchsp`: the effective search space when above 0, and at any value no Gumbel block
    /// (blast_args.cpp:303-307, blast_stat.c:921-923).
    pub searchsp: Option<i64>,
    /// No Gumbel block (finite-size correction): `-searchsp` at any value, or BLASTP,
    /// PSIBLAST and RPSBLAST with the environment variable `OLD_FSC` (`app::old_fsc_environment`).
    /// An ungapped search has none either, whatever this says (`has_gumbel`).
    pub old_fsc: bool,
    pub task: String,
    pub evalue: f64,
    pub threshold: f64,
    pub word_size: usize,
    pub lookup_table_type: BlastpLookupTableType,
    pub num_threads: usize,
    pub out: Option<PathBuf>,
    /// The hit list size (`ReportCounts::hitlist_size`): the -max_target_seqs value, the
    /// larger of the numbers of descriptions and alignments of the pairwise report when
    /// one of them is given, the -num_alignments value of a tabular format, or 500.
    pub max_target_seqs: usize,
    /// The numbers of descriptions and alignments of the pairwise report: the
    /// -max_target_seqs value, -num_descriptions and -num_alignments, or 500 and 250.
    pub num_descriptions: usize,
    pub num_alignments: usize,
    /// The formatting handler's options as given, of which each format's report takes its own
    /// (`FormattingArgs::of_format`): the width of the rows of a pairwise report.
    pub formatting: crate::blastinput::report_counts::FormattingArgs,
    /// `-sorthits` and `-sorthsps` of the pairwise report (`FormattingArgs::report_sort`):
    /// blastp's; none for psiblast and rpsblast, which read them and sort nothing.
    pub sort: crate::report::hit_sort::ReportSort,
    pub max_hsps_per_subject: usize,
    /// The -qcov_hsp_perc value, or 0 (no filter).
    pub query_cov_hsp_perc: f64,
    /// The -culling_limit value (0: no culling, as NCBI's `SetCullingLimit` of 0).
    pub culling_limit: i32,
    /// The best hit filter of `-best_hit_overhang` and `-best_hit_score_edge`, `None` without
    /// them (`BlastpArgs::best_hit`).
    pub(crate) best_hit: Option<crate::core::hspfilter_besthit::BestHitParams>,
    /// Whether -subject_besthit was given.
    pub subject_besthit: bool,
    pub ungapped: bool,
    /// The X-drops in bits (`word_options->x_dropoff`, `ext_options->gap_x_dropoff` and
    /// `gap_x_dropoff_final`): `-xdrop_ungap`, `-xdrop_gap`, `-xdrop_gap_final` or the defaults
    /// of every BLASTP task, converted to raw scores by the search (`core::x_drop`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:100-111 (no
    /// task changes them, blast_options_handle.cpp:381-402)
    pub x_drop_ungapped_bits: f64,
    pub x_drop_gapped_bits: f64,
    pub x_drop_final_bits: f64,
    /// The gap trigger in bits (`kOptions->gap_trigger`): psiblast's `-gap_trigger`, or
    /// `BLAST_GAP_TRIGGER_PROT`. Every round converts it with the query's ungapped block
    /// (`kbp_std`) into the cutoff of the ungapped alignments that a gapped extension starts from.
    pub gap_trigger_bits: f64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:774-784
    /// `hit_params->do_sum_stats`: psiblast's `-sum_stats true`. The search links the HSPs of each
    /// subject (`core::link_hsps`) in the preliminary stage, the traceback and the
    /// composition-based redo, and lowers the cutoff scores of the HSPs it keeps
    /// (`BlastHitSavingParametersUpdate`).
    pub sum_stats: bool,
    /// `-window_size` as the options hold it, a signed `Int4`: the command line takes 0 and more, a
    /// search strategy any value, and NCBI runs it (blast_options.c has no check of it; a window
    /// of 0 or less is the one-hit search: only a positive window sets the multiple-hit flag).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:137
    pub window_size: i32,
    /// The matrix as the command line names it (NCBI keeps the spelling); `scoring.matrix`
    /// is its LOSAT matrix when LOSAT has it, otherwise BLOSUM62 (and the search rejects
    /// the name, `blast_engine.rs` `validate_requested_blastp_support`).
    pub matrix_name: String,
    /// The bytes of `matrix_name` as typed (a file is looked up with them).
    pub matrix_bytes: Vec<u8>,
    /// An ungapped search whose `-matrix` NCBI's tables do not have (`scoring.matrix` is then
    /// BLOSUM62, which no search scores with): each query batch fails or is reported without a
    /// search (`common::unknown_matrix::batch_error`, `blast_engine::ungapped_setup_failure`).
    pub unknown_matrix: bool,
    /// The file that NCBI BLAST+ reads for `unknown_matrix`'s name
    /// (`ncbi_environment::ApplicationSettings::matrix_file`), found with the settings' search of
    /// the call (`BlastpArgs::matrix_search`) where the options are resolved, so for every entry of
    /// a search alike (LOSAT Web's too); `None` without such a file, and for a name read as
    /// IDENTITY.
    pub matrix_file: Option<PathBuf>,
    pub scoring: ProteinScoringSpec,
    /// The composition mode that the search runs: the `-comp_based_stats` value, or mode 0 when
    /// IDENTITY resets it (`identity_cbs_reset`; the archive records the value as given).
    pub comp_based_stats: BlastpCompBasedStats,
    /// Whether IDENTITY reset a composition mode above 0 to 0 (NCBI's `CreateScoreBlock`): the
    /// queries of the first query batch then have NCBI's warning
    /// (`report::query_warnings::IDENTITY_CBS_RESET_MESSAGE`).
    pub identity_cbs_reset: bool,
    pub seg: BlastpSegSpec,
    /// `-soft_masking` (`mask_at_hash`): the SEG intervals keep words out of the lookup table
    /// but the searched query keeps its letters (`encoding.rs` `encode_query_frame`).
    pub soft_masking: bool,
    /// `-lcase_masking`: the query's lower-case letters join the SEG intervals
    /// (`encoding.rs` `encode_protein_query_frame_lcase`), and those of a `-subject` leave its
    /// word scan (`x_soft_subject.rs`).
    pub lcase_masking: bool,
    pub use_sw_tback: bool,
    pub chaining: bool,
    /// The `-query_loc` range, as given.
    pub query_range: Option<crate::blastinput::seq_range::SequenceRange>,
    pub outfmt: std::ffi::OsString,
    /// The run's BLAST archive (outfmt 11), shared by the blocks and batches of the run.
    pub archive: Option<crate::report::archive::ArchiveHandle>,
    /// LOSAT_X_PSIARCH: how the archives of the call share the search of its first format where
    /// it makes a PSSM (`BlastpArgs::archive_share` of the call's formats, set by the engine):
    /// the round driver checks their reads at each round boundary (`ArchiveShare::Checked`,
    /// `blast_engine::archive_reads`), or the engine stops them before the search
    /// (`ArchiveShare::Alone`).
    pub archive_share: Option<ArchiveShare>,
    /// The run's search strategy export (`BlastpArgs::strategy`), shared as the archive is.
    pub strategy: Option<crate::report::archive::strategy::StrategyExport>,
    /// The application whose search this is (`BlastpArgs::app`).
    pub app: BlastpApp,
    /// The inclusion threshold (`psi_options->inclusion_ethresh`): psiblast's
    /// `-inclusion_ethresh`, or `PSI_INCLUSION_ETHRESH`.
    pub inclusion_ethresh: f64,
    /// `BlastpArgs::first_query_ordinal`.
    pub first_query_ordinal: usize,
    /// `BlastpArgs::one_query_batch`.
    pub(crate) one_query_batch: bool,
    /// `BlastpArgs::batch_scope`.
    pub(crate) batch_scope: Option<crate::blastinput::query_batch::BatchScope>,
    /// The `-subject` records that NCBI's scope finds as a query with other contents (line RG-XT
    /// item X7-6, `query_batch::SubjectFinds`), resolved by `search_after_formatter` after the
    /// queries are read; `None` in an ordinary run.
    pub(crate) subject_finds: Option<std::sync::Arc<crate::blastinput::query_batch::SubjectFinds>>,
    /// `BlastpArgs::id_scope`, which `subject_finds` is resolved in.
    pub(crate) id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// The ASCII PSSMs that psiblast writes after its round (`algorithm::psiblast::pssm`).
    pub psi_pssm: Option<crate::algorithm::psiblast::pssm::PssmRequest>,
    /// psiblast `-in_pssm`: the query given as a PSSM, read with the options
    /// (`algorithm::psiblast::in_pssm`); the search then runs the PSSM's stages
    /// (`algorithm::pssm_search`).
    pub psi_search: Option<std::sync::Arc<crate::algorithm::pssm_search::PsiSearch>>,
    /// rpsblast: the RPS engine's options (`BlastpArgs::rps`); the search then runs the RPS
    /// engine (`algorithm::rps_search`) in place of blastp's stages.
    pub rps_search: Option<std::sync::Arc<crate::algorithm::rps_search::engine::RpsSearch>>,
    /// psiblast `-num_iterations` other than 1 for FASTA queries: the rounds that the round
    /// driver runs (`algorithm::psiblast::rounds`), with the PSSM files it writes.
    pub psi_rounds: Option<std::sync::Arc<crate::algorithm::psiblast::rounds::PsiRoundPlan>>,
    /// deltablast: its options (`BlastpArgs::delta`) and, once the command line has opened them,
    /// the domain database and its files (`blast_engine::delta_hooks`); `None` for the others.
    pub(crate) delta: Option<std::sync::Arc<super::blast_engine::DeltaRun>>,
    /// deltablast `-show_domain_hits`: the report of a query's domain search (an rpsblast call of
    /// the domain database on the domain search's results) is made by deltablast's formatter,
    /// whose side this is (`blast_engine::delta_hooks::DomainFormatter`): the program the report
    /// names, the `-db` it names and the matrix of its positives. `None` for every other call.
    pub(crate) domain_formatter: Option<std::sync::Arc<super::blast_engine::DomainFormatter>>,
    /// psiblast `-phi_pattern` (item PS8a): round 1's pattern as compiled
    /// (`phi_search::pattern::PhiPattern::compile`), or why it does not compile: NCBI's error,
    /// which NCBI's engine raises after the prolog (`blast_engine/phi_hooks.rs`), or LOSAT's
    /// refusal, raised where NCBI starts the search (`validate_requested_blastp_support`). The
    /// search then runs PHI-BLAST's stages (`algorithm::phi_search`) in place of blastp's.
    pub(crate) phi: Option<
        std::sync::Arc<
            Result<
                std::sync::Arc<crate::algorithm::phi_search::pattern::PhiPattern>,
                crate::algorithm::phi_search::pattern::PhiError,
            >,
        >,
    >,
    /// Whether NCBI's formatter is PHI-BLAST's (`phiblastp`) for the whole run: psiblast's
    /// `-phi_pattern` (item PS8a). NCBI's psiblast makes its formatter from the first options
    /// handle, so the rounds after a PHI-BLAST round 1, which search with the PSI-BLAST handle
    /// (`phi_rounds`, `phi` then `None`), are reported under `phiblastp` too (item PS8b), with
    /// round 1's pattern (`report_pattern`; `None` inside where the files are not read).
    #[allow(clippy::type_complexity)]
    pub(crate) phi_report: Option<
        Option<
            std::sync::Arc<
                Result<
                    std::sync::Arc<crate::algorithm::phi_search::pattern::PhiPattern>,
                    crate::algorithm::phi_search::pattern::PhiError,
                >,
            >,
        >,
    >,
    /// psiblast `-phi_pattern` with `-num_iterations` other than 1 (item PS8b): NCBI's second
    /// `SetOptions` (`PhiRounds`), whose PSI-BLAST options search the rounds after round 1.
    pub(crate) phi_rounds: Option<std::sync::Arc<PhiRounds>>,
    /// `traceback_hitlist_size`, computed once (psiblast's reads `ADAPTIVE_CBS`).
    traceback_hitlist: usize,
    /// Whether `taxdb.bti` is on NCBI's search path for a `-subject` search whose custom tabular
    /// report looks every taxid up (`x_CheckTaxDB`; `common::database::subject_taxonomy`, asked
    /// where the command line asks, `blast_engine.rs` `open_search_database`, and by the searches
    /// of the library and of LOSAT Web with their run's settings); false otherwise. A `-db` search
    /// asks its database (`BlastpDatabase::taxdb_found`).
    pub subject_taxdb_found: bool,
    /// The taxonomy database of a `-subject` search's organism report (outfmt 18), made with
    /// `subject_taxdb_found` (`common::database::SubjectTaxdb`); `None` otherwise.
    pub subject_taxdb: Option<crate::algorithm::common::database::SubjectTaxdb>,
    /// The run's FASTA queries whose XML2 and JSON reports of psiblast and deltablast against a
    /// database, made after NCBI's scope drops each query, show what the scope gives for their ids
    /// (`report::query_bioseq::DroppedQueries`): set where the run checks those queries before its
    /// search (`blast_engine::refuse_held_xml2_reports`), shared by its rounds' options.
    pub(crate) dropped_queries: std::sync::Arc<crate::report::query_bioseq::DroppedQueries>,
}

impl ResolvedBlastpArgs {
    /// Whether the call writes every hit with the record of the sequence that it is aligned to
    /// (`report::db_subject::ParsedSubject::into_own`; `PD-LOSAT-NCBI-DEFECTS`), and two sequences
    /// as two hits: blastp and rpsblast. psiblast and deltablast still write what NCBI BLAST+
    /// 2.17.0's lookup by the Seq-id gives, deltablast also in its domain search and sections, which
    /// are rpsblast's calls (`RpsSearch::domain_search`).
    pub(crate) fn shows_own_records(&self) -> bool {
        !self.app.is_psi()
            && (self.rps_search.as_deref()).is_none_or(|search| !search.domain_search)
    }

    /// Program name for LOSAT's refusal messages, the program the user ran: `"DELTABLAST"` in
    /// `deltablast`'s domain search (`RpsSearch::domain_search`, an rpsblast call) and in the
    /// domain sections of `-show_domain_hits`, which report its arguments
    /// (`DeltaRun::domain_reports`), otherwise `self.app.name()`. A call's refusals take their
    /// word from here.
    pub(crate) fn program_name(&self) -> &'static str {
        self.rps_search
            .as_deref()
            .map_or_else(|| self.app.name(), |rps| rps.program())
    }

    /// Whether the search has a Gumbel block (the finite-size correction): not with `-searchsp`
    /// or `OLD_FSC` (`old_fsc`), and not in an ungapped search, whose score block frees it.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:517-527 (cited at
    /// `blast_engine::call_setup::gapped_block`) and c++/src/algo/blast/core/blast_stat.c:921-923
    /// (cited at `ResolvedBlastpArgs::old_fsc`'s resolution, `BlastpArgs::check_options`)
    pub fn has_gumbel(&self) -> bool {
        !self.ungapped && !self.old_fsc
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1486-1487
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:144-205
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:678-686
    /// Whether the redo of the matches takes them in ascending subject OID order: the
    /// Smith-Waterman redo of `-use_sw_tback` without composition-based statistics, whose stream
    /// has no score sort, so that NCBI's `BlastHSPStreamClose` sorts it by OID (BLASTP's batches
    /// and PSIBLAST's first round, `sw_c0`; PSIBLAST's PSSM rounds, `pssm_search::redo1`). With
    /// composition-based statistics the redo takes the matches in the order of their preliminary
    /// e-values. Without any redo (`-comp_based_stats 0` without `-use_sw_tback`) NCBI's ordinary
    /// traceback reads the stream in OID order too, but its result does not depend on the order.
    /// RPS-BLAST's redo reads its own lists (its engine's).
    /// The one owner of that order: the sort of the preliminary lists, the choice of the batch
    /// stream and the fetch notes read it.
    pub(crate) fn sw_redo_in_oid_order(&self) -> bool {
        self.use_sw_tback
            && !self.ungapped
            && self.rps_search.is_none()
            && !self.comp_based_stats.is_enabled()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:213-224
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:92-93
    /// The hit list size of the traceback (`hitParams->options->hitlist_size`: the heaps and the
    /// hit lists of the composition-based redo): the hit list size, or psiblast's preliminary hit
    /// list size. psiblast's formatter then keeps the first `max_target_seqs` subjects
    /// (`PruneSeqalign` with `m_HitlistSize`, blast_format.cpp:813). The preliminary size is
    /// positive (`validate_requested_blastp_support`).
    pub fn traceback_hitlist_size(&self) -> usize {
        self.traceback_hitlist
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3288-3292
    /// The heap of one query's redone matches as the composition-based redo starts.
    ///
    /// With unified P-values (BLASTP's `-comp_based_stats 1u`, `2u`, `3u`) the redo ends no match
    /// early ([`super::hsp::BlastCompoHeap::without_early_end`]): the only query whose matches NCBI's test can
    /// end is the last one of a query batch, whose result LOSAT defines by NCBI's search with a
    /// copy of it after it, where NCBI redoes every match of it.
    pub(crate) fn redone_match_heap(&self) -> super::hsp::BlastCompoHeap {
        let heap =
            super::hsp::BlastCompoHeap::new(self.traceback_hitlist_size(), self.inclusion_ethresh);
        if self.comp_based_stats.unified_p {
            heap.without_early_end()
        } else {
            heap
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:862-872
    /// The program type of the search's XML2 and JSON documents (`blast_xml2::Xml2Run::program_type`):
    /// the formatter's (`formatter_app`, `BlastpApp::program_type`), but none for psiblast's
    /// `-phi_pattern` (`phi_report`, the rounds after round 1 too: NCBI's formatter takes the
    /// first options handle's), whose search is PHI-BLAST's (`phiblastp`), not an iterative one
    /// (`IsIterativeSearch`): its reports are not held but for `-subject`, its results are a
    /// `search`, and its queries stay in the scope.
    pub(crate) fn xml2_program_type(&self) -> Option<crate::report::record::ProgramType> {
        self.formatter_app()
            .program_type()
            .filter(|_| self.phi_report.is_none())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:123-131
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1492-1496
    /// The program type of the call's Seq-aligns whose `num_ident` BLAST XML's `catch` reads back
    /// (`blast_xml::BlastpXml::program_type`, `serial::seqalign::read_num_ident`): the formatter's
    /// (`formatter_app`, `BlastpApp::program_type`), but none for PHI-BLAST's call (`phi`, psiblast
    /// `-phi_pattern`'s round 1), whose search's program is `eBlastTypePhiBlastp`, not psiblast's,
    /// so its `num_ident` of 0 (`EngineCounts::of_call`) stays 0. The rounds after round 1 search
    /// with PSI-BLAST's options (`phi_rounds`), whose 0 is psiblast's. Not `xml2_program_type`,
    /// which is the formatter's in every round.
    pub(crate) fn seqalign_program_type(&self) -> Option<crate::report::record::ProgramType> {
        self.formatter_app()
            .program_type()
            .filter(|_| self.phi.is_none())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:638-656
    /// The pattern that the reports show (XML2's and JSON's `pattern`): the formatter's, round
    /// 1's, also in the rounds after it (`phi_report`).
    pub(crate) fn report_pattern(&self) -> Option<&[u8]> {
        self.phi_report
            .as_ref()?
            .as_deref()?
            .as_ref()
            .ok()
            .map(|phi| &phi.as_read[..])
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:94
    /// The program that the reports name (the formatter's program): the application's, or
    /// `phiblastp` for psiblast's `-phi_pattern` (`PHIBLASTP` in the prolog and in outfmt 7's
    /// header, item PS8a), also in the rounds after its round 1 (`phi_report`, item PS8b).
    ///
    /// A domain section of deltablast's `-show_domain_hits` (`domain_formatter`) is deltablast's
    /// formatter's: `deltablast` (outfmt 7's `# DELTABLAST` line).
    pub(crate) fn report_program(&self) -> &'static str {
        if self.phi_report.is_some() {
            "phiblastp"
        } else {
            self.formatter_app().ncbi_name()
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
    /// The application whose formatter writes the call's reports: deltablast for a domain
    /// section of `-show_domain_hits` (`domain_formatter`, an rpsblast call that deltablast's
    /// formatter reports), the call's application otherwise.
    pub(crate) fn formatter_app(&self) -> BlastpApp {
        if self.domain_formatter.is_some() {
            BlastpApp::Deltablast
        } else {
            self.app
        }
    }

    /// Whether the call is a domain section of `-show_domain_hits` that is a pairwise report in the
    /// run's BLAST archive (`blast_engine::section_in_archive`).
    pub(crate) fn section_in_archive(&self) -> bool {
        self.domain_formatter
            .as_deref()
            .is_some_and(|formatter| formatter.in_archive)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
    /// The matrix that the reports count the positives with and show the middle line of: the
    /// formatter's, which is deltablast's `-matrix` for a domain section of `-show_domain_hits`
    /// (`domain_formatter`), the default BLOSUM62 for rpsblast (its formatter is made before the
    /// database's `.aux` gives the search its matrix, `rps_hooks::take_scoring`), the search's
    /// otherwise. Outfmt 5 and 13 to 16 count with the matrix of `shown_matrix_name`.
    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:162-186
    pub(crate) fn shown_matrix(&self) -> ScoringMatrix {
        match self.domain_formatter.as_deref() {
            Some(formatter) => formatter.matrix,
            None if self.rps_search.is_some() => ScoringMatrix::Blosum62,
            None => self.scoring.matrix,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218
    /// The matrix name as typed for the reports (outfmt 5 `<Parameters_matrix>` and its score
    /// matrix lookup): deltablast's `-matrix` for a domain section of `-show_domain_hits`
    /// (`domain_formatter`), the last volume's for rpsblast (`RpsSearch::shown`), the search's
    /// otherwise.
    pub(crate) fn shown_matrix_name(&self) -> &str {
        match (self.domain_formatter.as_deref(), self.rps_search.as_deref()) {
            (Some(formatter), _) => &formatter.matrix_name,
            (None, Some(rps)) => &rps.shown.name,
            (None, None) => &self.matrix_name,
        }
    }

    /// The gap costs (existence, extension) that the reports show with `shown_matrix_name`.
    pub(crate) fn shown_gap_costs(&self) -> (i32, i32) {
        match (self.domain_formatter.as_deref(), self.rps_search.as_deref()) {
            (Some(formatter), _) => (formatter.gap_open, formatter.gap_extend),
            (None, Some(rps)) => (rps.shown.spec.gap_open, rps.shown.spec.gap_extend),
            (None, None) => (self.scoring.gap_open, self.scoring.gap_extend),
        }
    }

    /// `shown_matrix_name` in bytes: a name that is not UTF-8 is printed as typed in the pairwise
    /// report's epilog. (A domain section's is one of the tables, a gapped search's.)
    pub(crate) fn shown_matrix_bytes(&self) -> &[u8] {
        if self.domain_formatter.is_some() || self.rps_search.is_some() {
            return self.shown_matrix_name().as_bytes();
        }
        &self.matrix_bytes
    }

    /// The matrix of an ungapped search as `common::unknown_matrix::batch_error` takes it.
    pub(crate) fn named_matrix(&self) -> NamedMatrix<'_> {
        NamedMatrix {
            name: &self.matrix_bytes,
            file: self.matrix_file.as_deref(),
            compressed_word: (self.lookup_table_type
                == BlastpLookupTableType::CompressedAaLookupTable)
                .then_some(self.word_size as i32),
            program: self.app.name(),
        }
    }

    fn compute_traceback_hitlist_size(&self) -> usize {
        match self.app {
            // RPS-BLAST's traceback keeps `hitlist_size` lists per volume (`s_RPSComputeTraceback`,
            // `Blast_HSPResultsInsertHSPList` of `hsp_list` into `results` with `hitlist_size`).
            BlastpApp::Blastp | BlastpApp::Rpsblast => self.max_target_seqs,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_options.cpp:46-50
            // PHI-BLAST's handle is not psiblast's (`CPHIBlastProtOptionsHandle`): its traceback
            // keeps `hitlist_size` lists, as blastp's.
            BlastpApp::Psiblast if self.phi.is_some() => self.max_target_seqs,
            BlastpApp::Psiblast | BlastpApp::Deltablast => {
                crate::algorithm::blastn::hsp::get_prelim_hitlist_size(
                    self.max_target_seqs,
                    self.comp_based_stats.is_enabled(),
                    true,
                )
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:465-468
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-216
    /// The query batch size: blastp's (`BATCH_SIZE` or 10000 letters), or psiblast's 1, which
    /// reads no variable (a batch of one query, and of the queries without letters before it). A
    /// call of one batch of a run has that batch (`app::call_batch_size`).
    pub fn query_batch_size(&self) -> Result<u32> {
        let size = match self.app {
            BlastpApp::Blastp => crate::blastinput::app::query_batch_size(10000),
            BlastpApp::Psiblast => Ok(1),
            BlastpApp::Deltablast => deltablast_query_batch_size(
                self.psi_rounds
                    .as_ref()
                    .is_some_and(|plan| plan.num_iterations > 1),
            ),
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/rpsblast_args.cpp:141-144
            // (`eRPSBlast` takes the default of `GetQueryBatchSize`, 10000, or `BATCH_SIZE`.)
            BlastpApp::Rpsblast => crate::blastinput::app::query_batch_size(10000),
        };
        size.map(|size| crate::blastinput::app::call_batch_size(size, self.one_query_batch))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-277
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:351-365,490-497,538-544
    /// Whether this run calls `BlastFormatter_PreFetchSequenceData` before `WriteArchive`: always
    /// in `psiblast`, and in `deltablast` when `-num_iterations` is not 1 (`DoPsiBlastIterations`).
    pub(crate) fn archive_after_prefetch(&self) -> bool {
        match self.app {
            BlastpApp::Psiblast => true,
            BlastpApp::Deltablast => self
                .psi_rounds
                .as_ref()
                .is_some_and(|plan| plan.num_iterations != 1),
            BlastpApp::Blastp | BlastpApp::Rpsblast => false,
        }
    }

    /// Whether a run of this call's BLAST archive alone prefetches the batches too at the run's
    /// `PRE_FETCH_SEQS_LIMIT` `limit` (`PrefetchFormat::reads_at` of the archive): psiblast's at
    /// `INT_MAX`, and deltablast's there where `-num_iterations` is not 1. The posts of a batch's
    /// prefetch are then the archive's too (`query_warnings::query_posts`), and a header read
    /// after a prefetch that posted NCBI's warning of a UTF8String header posts nothing for the
    /// archive alone (`common::database::Utf8Read::run_post`).
    pub(crate) fn archive_prefetches(&self, limit: Option<i32>) -> bool {
        crate::algorithm::common::database::PrefetchFormat::of(
            crate::blastinput::app::output_format::ARCHIVE_FORMAT,
            self.archive_after_prefetch(),
        )
        .reads_at(limit)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:211-229
    /// How psiblast's `-phi_pattern` sets up each query batch (`query_batch::PsiblastPhi`), where
    /// `searches_database` says whether the run searches `-db`: PHI-BLAST's one round
    /// (`PsiblastPhi::Local`), its rounds against `-subject` (`PsiblastPhi::SubjectRounds`), and
    /// `PsiblastPhi::None` without a pattern or for the rounds against a database.
    pub(crate) fn psiblast_phi(
        &self,
        searches_database: bool,
    ) -> crate::blastinput::query_batch::PsiblastPhi {
        use crate::blastinput::query_batch::PsiblastPhi;
        match (
            self.phi.is_some(),
            self.psi_rounds.is_some(),
            searches_database,
        ) {
            (true, false, _) => PsiblastPhi::Local,
            (true, true, false) => PsiblastPhi::SubjectRounds,
            _ => PsiblastPhi::None,
        }
    }
}

impl BlastpArgs {
    // No NCBI counterpart: NCBI's psiblast writes one format per run; LOSAT's library writes
    // several from one call (`api::run`).
    /// Whether the archive (outfmt 11) joins a search that cuts a copy of the lists after the
    /// round's PSSM (`BlastpApp::search_cuts`, which asks this only where the archive follows a
    /// format of such a search): the one owner of the rule under which that search writes the
    /// bytes of the archive's own search (LOSAT_X_PSIARCH; psiblast only), at any number of
    /// rounds. The search's first format decides the reads of its subjects, so the archive joins
    /// where they cannot change what it writes. The first format's formatting handler lines are
    /// not what the archive saves (it saves those of `-outfmt 11` alone,
    /// `blastinput::report_counts::HandlerLines`), and the formats of a search share one hit
    /// list size (`common_report_counts`; the callers group the formats by it,
    /// `api::run::search_groups`), so neither is a term of the rule:
    /// - not one round of a FASTA query that saves its PSSM (`-save_pssm_after_last_round`,
    ///   `PsiblastPssmOptions::request`): the PSSM's reads post after the round, and one round
    ///   has no boundary check;
    /// - no `-phi_pattern`: a PHI-BLAST round is written of the lists that the first format
    ///   reads;
    /// - not `-subject` with `-in_pssm` or `-in_msa`: the archive of a PSSM search without a
    ///   database is an error, which in the joined search would stop the other formats.
    ///
    /// With rounds the PSSM of a next round is made of the reads of the database's subjects that
    /// the first format's prefetch and reports leave (the holders of a Seq-align id, the taxonomy
    /// texts of the PSSM's loads), which can differ from the archive's own run. The archive
    /// shares the search while each round's reads are those of its own run (a check at every
    /// round boundary, `blast_engine::archive_reads`) and stops at the first boundary where they
    /// may differ (`api::alone::ArchiveDiverged`): the caller then runs the archive
    /// alone and skips the bytes already written. The rounds' PSSM files read no subject, so they
    /// are not a term: the search writes them once, and the archive's run alone none. `-subject`
    /// rounds share round 1 and the archive fails alone at round 2 (NCBI's `Empty reference for
    /// CSearchDatabase.`). The archive after the organism report (outfmt 18), whose search keeps
    /// the lists as the archive's does, is in that search whatever the rule; where the rule
    /// refuses a search that makes a PSSM of its subjects, it stops before round 1 and the caller
    /// runs it alone (`archive_share`, `ArchiveShare::Alone`).
    ///
    /// Records the side taken while the switch is on (`x_reach!`).
    pub fn archive_joins(&self) -> bool {
        self.archive_join() == Some(true)
    }

    /// The decision of `archive_joins` while the switch is on (psiblast): `Some(true)` where the
    /// archive may share a search whose first format is another, `Some(false)` where it keeps a
    /// search of its own (or, in the organism report's search, runs alone after it,
    /// `archive_share`); `None` with the switch off and for the other apps, whose archive keeps
    /// the search of its cut (`BlastpApp::list_cut`). Records the side taken (`x_reach!`).
    pub fn archive_join(&self) -> Option<bool> {
        if self.app != BlastpApp::Psiblast || !crate::utils::xswitch::on("LOSAT_X_PSIARCH") {
            return None;
        }
        let joins = self.archive_join_rule();
        crate::utils::xreach::x_reach!("LOSAT_X_PSIARCH", joins);
        Some(joins)
    }

    /// How the archives (outfmt 11) of one search of the formats `numbers` (in the order in which
    /// it writes them) share it, where its first format is not an archive and the search makes a
    /// PSSM of its subjects (`makes_subjects_pssm`): under the rule of `archive_joins` (asked last, so that
    /// it records its side only where it decides), `Checked`, else `Alone`; `None` otherwise (the
    /// archive keeps the search of its formats, or the switch is off). The one owner of that fact
    /// for the library (`api::alone::joined_archives`: each such archive fails alone) and the
    /// engine, whose round driver checks at each round boundary whether the archive's own run
    /// would make the same PSSM (`Checked`, `blast_engine::archive_reads`) or which stops the
    /// archives before the search, of one round too (`Alone`), whatever the archive's
    /// `FormatRefusal`: that decides only what follows where they stop (`FailsAlone`: the archive
    /// stops alone; `FailsCall`: the call fails). The search is the organism report's (outfmt 18)
    /// or one that cuts a copy of the lists after the round's PSSM (`BlastpApp::search_cuts`, which
    /// groups the archive with such a format only under the rule).
    pub fn archive_share(&self, numbers: &[i32]) -> Option<ArchiveShare> {
        use crate::blastinput::app::output_format::ARCHIVE_FORMAT;
        let shares = numbers
            .first()
            .is_some_and(|&first| first != ARCHIVE_FORMAT)
            && numbers.contains(&ARCHIVE_FORMAT)
            && self.makes_subjects_pssm();
        match shares.then(|| self.archive_join()).flatten()? {
            true => Some(ArchiveShare::Checked),
            false => Some(ArchiveShare::Alone),
        }
    }

    /// Whether the search can make a PSSM of its subjects' reads: rounds after the first
    /// (`-num_iterations` other than 1; with `-in_pssm` the driver of the rounds runs one round
    /// too), or one round of FASTA queries that saves its PSSM (`PsiblastPssmOptions::request`).
    /// The archive that shares it then gets `FailsAlone` (`api::alone`), and keeps `FailsCall`
    /// for one round that makes none.
    pub fn makes_subjects_pssm(&self) -> bool {
        self.psiblast_pssm
            .as_ref()
            .is_some_and(|pssm| pssm.rounds.is_some() || pssm.request().is_some())
    }

    /// The rule of `archive_joins` for a psiblast search.
    fn archive_join_rule(&self) -> bool {
        self.psiblast_pssm.as_ref().is_some_and(|pssm| {
            pssm.request().is_none()
                && !pssm.is_phi()
                && !(self.subject.is_some() && (pssm.in_pssm.is_some() || pssm.in_msa.is_some()))
        })
    }

    /// `-culling_limit`, 0 (no culling) when it is not given. The BLAST archive records
    /// whether it was given (`culling_limit`).
    pub fn culling_limit_value(&self) -> i32 {
        self.culling_limit.unwrap_or(0)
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

    /// The options as `check_options` resolves them, without NCBI's warnings.
    pub fn resolve(&self) -> Result<ResolvedBlastpArgs> {
        self.check_options(&mut std::io::sink())
    }

    /// `resolve` without opening `-in_pssm` or `-in_msa` from disk (for web ABI v2's `validate`,
    /// which checks options alone without the run's working directory).
    pub(crate) fn resolve_without_files(&self) -> Result<ResolvedBlastpArgs> {
        self.check_options_with(None, OptionFiles::Unread, &mut std::io::sink(), None)
    }

    /// `check_options` of the first of the output formats `outfmts` (their numbers) of a
    /// `run_local` call, which writes the formatting handler's lines of the run
    /// (`report_counts::HandlerLines`: the archive's own where the archive comes later). With
    /// `keep` (a call of later formats), the PSSM query as read is kept there for them
    /// (`resolve_later_format`).
    pub(crate) fn check_options_for_formats(
        &self,
        outfmts: &[i32],
        diagnostics: &mut dyn std::io::Write,
        keep: Option<&mut Option<PssmQueryRead>>,
    ) -> Result<ResolvedBlastpArgs> {
        self.check_options_with(Some(outfmts), OptionFiles::Read { keep }, diagnostics, None)
    }

    /// `resolve` of a later output format of a `run_local` call, with the PSSM query that its
    /// first format read (`first`, `check_options_for_formats`; the call's last format takes it,
    /// `take`, the others a copy): NCBI's run alone reads `-in_pssm` once, and its archive saves
    /// each post of the reader once (line RG-XT item X7-2h, LIST cause V2: the call read the file
    /// again for each later format, whose posts the archive saved again).
    pub(crate) fn resolve_later_format(
        &self,
        first: &mut Option<PssmQueryRead>,
        take: bool,
    ) -> Result<ResolvedBlastpArgs> {
        self.check_options_with(
            None,
            OptionFiles::Later { first, take },
            &mut std::io::sink(),
            None,
        )
    }

    /// NCBI's `CBlastAppArgs::SetOptions` for blastp after the files are opened: the task's
    /// options, each argument handler in the order of `CBlastpAppArgs` (with the warnings
    /// that they post to `diagnostics`), and `Validate`, with NCBI's errors.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3631-3639
    pub fn check_options(
        &self,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<ResolvedBlastpArgs> {
        self.check_options_with(None, OptionFiles::Read { keep: None }, diagnostics, None)
    }

    /// `check_options` of a run of the formats `run_formats` (this format alone when none):
    /// the formatting handler's lines are written to `diagnostics`, or kept in `kept` for a
    /// later write (`PhiRounds::handler`).
    fn check_options_with(
        &self,
        run_formats: Option<&[i32]>,
        files: OptionFiles<'_>,
        diagnostics: &mut dyn std::io::Write,
        kept: Option<&mut crate::blastinput::report_counts::HandlerLines>,
    ) -> Result<ResolvedBlastpArgs> {
        use crate::blastinput::app::CompositionMode;
        use crate::blastinput::protein_options_check::{
            validate_protein_options, ProteinOptionsCheck,
        };
        use crate::stats::protein_options::{
            protein_gap_existence_extend_params, suggested_threshold, suggested_window_size,
            SuggestionProgram,
        };
        let read_files = files.reads();
        let mut options = BlastpTaskOptions::create(&self.task)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:251-301
        if let Some(evalue) = self.evalue {
            options.evalue = evalue;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3801-3837
        // After `-import_search_strategy` NCBI runs only the handlers that
        // `SetOptionsForSavedStrategy` names: the rules of the generic search, word threshold and
        // window size handlers below (the matrix's gap costs, threshold and window, the threshold
        // of a word size above 4) are the command line's, and a strategy's options keep the
        // task's values where it sets none (a hand-edited strategy: NCBI's export writes them).
        let command_line = self.import.is_none();
        let matrix_bytes = self
            .matrix
            .as_deref()
            .map(crate::utils::os_bytes::os_str_bytes);
        let (matrix_gap_open, matrix_gap_extend) = matrix_bytes
            .as_deref()
            .and_then(protein_gap_existence_extend_params)
            .unwrap_or((0, 0));
        match (self.gap_open, &self.matrix) {
            (Some(gap_open), _) => options.gap_open = gap_open,
            (None, Some(_)) if command_line => options.gap_open = matrix_gap_open,
            (None, _) => {}
        }
        match (self.gap_extend, &self.matrix) {
            (Some(gap_extend), _) => options.gap_extend = gap_extend,
            (None, Some(_)) if command_line => options.gap_extend = matrix_gap_extend,
            (None, _) => {}
        }
        if let Some(word_size) = self.word_size {
            if word_size > 4 && command_line {
                options.lookup_table_type = BlastpLookupTableType::CompressedAaLookupTable;
                options.threshold = 19.3;
                if word_size > 5 {
                    options.threshold = 21.0;
                }
                if word_size > 6 {
                    options.threshold = 20.25;
                }
            }
            options.set_word_size(word_size);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:396-406 (the
        // filtering handler; `blastinput/app.rs` `parse_seg_option`)
        if let Some(seg) = &self.seg {
            options.seg = crate::blastinput::app::parse_seg_option(
                crate::utils::os_bytes::os_str_bytes(seg),
            )?;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:387-391
        // The argument always has its default (`kDfltArgLookupTableMaskingOnlyProt`, "false"),
        // and no other handler of blastp sets `mask_at_hash`.
        let soft_masking = self.soft_masking.unwrap_or(false);
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:634-639
        let matrix_name_bytes: Vec<u8> = match matrix_bytes.as_deref() {
            Some(bytes) => {
                options.matrix_name = String::from_utf8_lossy(bytes).into_owned();
                bytes.to_vec()
            }
            None => options.matrix_name.as_bytes().to_vec(),
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:586-623
        // psiblast's programs (`ePSIBlast`, and `ePHIBlastp` with `-phi_pattern`) and deltablast's
        // (`eDeltaBlast`) are not among those whose threshold away from 11 counts as set
        // (`s_IsDefaultWordThreshold`): theirs is the matrix's suggestion, also after a word size
        // above 4 (PHI-BLAST, probe `op.ws8.0`; psiblast's other searches and deltablast refuse
        // such a word size).
        if let Some(threshold) = self.threshold {
            options.threshold = threshold;
        } else if command_line && (options.threshold as i32 == 11 || self.app.is_psi()) {
            options.threshold = suggested_threshold(SuggestionProgram::Protein, &matrix_name_bytes);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:485-497
        options.window_size = match self.window_size {
            Some(window) => window,
            None if command_line => suggested_window_size(&matrix_name_bytes),
            None => options.window_size,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1995-1999
        // The query options handler comes after the window size handler and before the
        // formatting handler (blastp_args.cpp:44-120).
        let query_range = match self.import.as_ref().and_then(|import| import.query_range) {
            Some(range) => Some(range),
            None => crate::blastinput::seq_range::parse_optional_range(
                self.query_loc.as_deref(),
                crate::blastinput::seq_range::RangeRole::Query,
            )?,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886 and
        // 2960-2977 (the formatting handler: other programs' formats, the hit list size
        // and its warning)
        let choice = crate::blastinput::app::parse_formatting_string(
            crate::utils::os_bytes::os_str_bytes(&self.outfmt),
        )?;
        crate::blastinput::app::formatting_handler_check(
            &choice,
            crate::blastinput::app::Program::Blastp,
        )?;
        let db_name_bytes = self.database_name();
        let request_kind = self.app.request_kind();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2131-2140
        // The domain section and PHI-BLAST's round 1 are pairwise reports in an archive too, so
        // `-html` builds HTML links there.
        let domain_pairwise = self.delta.as_ref().is_some_and(|d| d.show_domain_hits)
            && self
                .psiblast_pssm
                .as_ref()
                .and_then(|p| p.rounds)
                .is_some_and(|rounds| {
                    super::blast_engine::section_in_archive(
                        crate::utils::os_bytes::os_str_bytes(&self.outfmt),
                        rounds == 1,
                    )
                });
        let phi_pairwise = choice.number == crate::blastinput::app::output_format::ARCHIVE_FORMAT
            && self.psiblast_pssm.as_ref().is_some_and(|p| p.is_phi());
        let html_formats: &[i32] = if domain_pairwise || phi_pairwise {
            &[
                choice.number,
                crate::blastinput::app::output_format::PAIRWISE,
            ]
        } else {
            &[choice.number]
        };
        let html = crate::blastinput::app::html_links(
            self.html,
            request_kind,
            request_kind,
            db_name_bytes.as_deref(),
            html_formats,
        )?;
        // The hit list size and the counts of the pairwise report
        // (`blastinput::report_counts`), with the handler's warnings: this format's, and the
        // archive's alone where the run has the archive after it (`HandlerLines`).
        let (counts, lines) = crate::blastinput::report_counts::report_counts_in_run(
            self.app.ncbi_name(),
            &[choice.number],
            run_formats.unwrap_or(&[choice.number]),
            self.max_target_seqs,
            self.num_descriptions,
            self.num_alignments,
            &self.formatting,
        )?;
        match kept {
            Some(kept) => *kept = lines,
            None => crate::report::archive::read::import::ImportRun::write_handler_lines(
                self.import.as_ref(),
                &lines,
                diagnostics,
                self.archive.as_ref(),
            )?,
        }
        // The index arguments' error and the warnings for the options that an imported strategy
        // replaces come after the formatting handler's (`ImportRun::after_database`).
        crate::report::archive::read::import::ImportRun::after_database(
            self.import.as_ref(),
            diagnostics,
        )?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:893-903 (the
        // composition-based statistics handler; `blastinput/app.rs`)
        // The unified P-values are blastp's only (`program` is `eBlastp`, blast_args.cpp:880-883).
        let (mode, unified_p) = crate::blastinput::app::parse_comp_based_stats(
            crate::utils::os_bytes::os_str_bytes(&self.comp_based_stats),
            self.app == BlastpApp::Blastp,
            self.ungapped,
        )?;
        if let Some(pssm) = &self.psiblast_pssm {
            pssm.check()?;
        }
        // psiblast `-phi_pattern` (PS8a): NCBI's PHI-BLAST options handle
        // (`CPHIBlastProtOptionsHandle`, psiblast_args.cpp:123-131), whose program is
        // `ePHIBlastp`.
        let phi_file = self
            .psiblast_pssm
            .as_ref()
            .and_then(|pssm| pssm.phi_pattern.as_deref());
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1338-1340
        // psiblast's `-in_pssm` is read by the same handler, after the checks of its PSSM
        // files (`algorithm::psiblast::in_pssm`); the file as read goes to the rounds' plan
        // (`in_pssm_files`), and to the search strategy's request with `-db` (`PssmReader::strategy`).
        let mut in_pssm_file = None;
        let pssm_reader = crate::algorithm::pssm_search::in_pssm::PssmReader {
            // The PSSM engine makes the scores of a PSSM of frequency ratios only with
            // the options' matrix, as tblastn's (`opts.GetMatrixName()`; NCBI BLAST+
            // 2.17.0 `-matrix BLOSUM45 -gapopen 15 -gapextend 2`: the engine's error,
            // line RG D3-1 review 4c `out_m/` m13-m15).
            matrix_name: &options.matrix_name,
            gap_open: options.gap_open,
            gap_extend: options.gap_extend,
            strategy: self.export_search_strategy.is_some(),
            database: self.db.is_some(),
            archive: self.archive.as_ref(),
            ..crate::algorithm::pssm_search::in_pssm::PssmReader::PSIBLAST
        };
        let pssm_read = self.read_pssm_query(files, pssm_reader, diagnostics)?;
        let psi_search = match pssm_read {
            Some((mut search, mut file)) => {
                // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:340
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:366-369
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:557
                // The search strategy's request holds the object itself and is written in ASN.1
                // text before the rounds: that write reads each delay buffer of another format
                // into the object (`PssmWithParameters::update_delayed`), so round 1's files and
                // archive write the values read, without the messages of that read again (line
                // RG-F3, PR 2: probe AR4 K2). The request itself was taken as read
                // (`PsiSearch::request`).
                if file.valid
                    && crate::algorithm::pssm_search::pssm_request_written(
                        self.export_search_strategy.is_some(),
                        self.db.is_some(),
                    )
                {
                    file.object
                        .update_delayed(crate::report::serial::asn_input::Encoding::Text);
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:265-270
                // psiblast's archive of each round of the PSSM holds the object that the search
                // holds (the `CPsiBlast` constructor keeps the application's reference to it): after the
                // constructor's scores, with the round's K/A written back
                // (`blastp::archive::PsiArchive`).
                if self.app.is_psi() && self.archive.is_some() && file.valid {
                    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248
                    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:385-396
                    // With `-out_pssm` NCBI writes the object in ASN.1 text as round 1 starts
                    // (`SavePssmToFile`), before the round's archive, which then writes the
                    // values read in every format (line RG-F3, PR 2: probe AR3 B, an XML PSSM's
                    // XML archive with `-out_pssm`).
                    let mut object = file.object.clone();
                    if self
                        .psiblast_pssm
                        .as_ref()
                        .is_some_and(|pssm| pssm.out_pssm.is_some())
                    {
                        object.update_delayed(crate::report::serial::asn_input::Encoding::Text);
                    }
                    search.archive_pssm = Some(std::sync::Arc::new(object));
                    search.archive_matrix_name_unwritable = file.matrix_name_unwritable();
                }
                in_pssm_file = Some(file);
                search.setup_messages = crate::algorithm::psiblast::in_pssm::setup_messages(
                    &search,
                    mode,
                    &options.matrix_name,
                );
                // The XML and JSON reports' query definition, the title of the query's whole
                // Bioseq, refused where LOSAT does not make it: the query set-up's stop, after
                // round 1's files (line WQA DECISIONS 153, row 22). The format is the command
                // line's, or one of the library API's, which `blast_engine::resolve_for_formats`
                // resolves apart.
                crate::algorithm::pssm_search::in_pssm::refuse_unmade_pssm_title(
                    &mut search,
                    &[choice.number],
                    "PSIBLAST",
                );
                Some(std::sync::Arc::new(search))
            }
            None => None,
        };
        // A PSSM search runs modes 2 and 3 as 1 (`PsiBlastSetupScoreBlock`), which every later
        // reader of the options sees (`algorithm::psiblast::in_pssm::position_based_mode`).
        let has_pssm_query = psi_search.is_some()
            || self
                .psiblast_pssm
                .as_ref()
                .is_some_and(|pssm| pssm.in_pssm.is_some() || pssm.in_msa.is_some());
        let mode = if has_pssm_query {
            crate::algorithm::psiblast::in_pssm::position_based_mode(mode)
        } else {
            mode
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1382-1411
        // The PHI-BLAST handler, the last of psiblast's, reads the pattern file
        // (`phi_search::file`); LOSAT compiles it here and keeps the result for the search
        // (`ResolvedBlastpArgs::phi`).
        let phi = match phi_file.filter(|_| read_files) {
            Some(path) => {
                // The library API gives the file's bytes (`api::Inputs::phi_pattern`).
                let given = self
                    .psiblast_pssm
                    .as_ref()
                    .and_then(|pssm| pssm.phi_pattern_bytes.as_deref());
                let bytes = match given {
                    Some(bytes) => bytes.to_vec(),
                    None => crate::algorithm::pssm_search::in_pssm::read_input_argument(
                        "phi_pattern",
                        path,
                    )?,
                };
                let raw = crate::algorithm::phi_search::file::read_pattern(&bytes)
                    .map_err(crate::algorithm::phi_search::file::PatternFileError::into_error)?;
                Some(std::sync::Arc::new(
                    crate::algorithm::phi_search::pattern::PhiPattern::compile(&raw)
                        .map(std::sync::Arc::new),
                ))
            }
            None => None,
        };
        let has_phi = phi_file.is_some();
        // The formatter's PHI-BLAST (`phi_report`), kept in the rounds after round 1.
        let phi_report = has_phi.then(|| phi.clone());
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:825-880
        // The composition-based statistics handler sets the mode of the programs it lists, and
        // PHI-BLAST is not one of them: round 1 runs without composition-based statistics and
        // without the Smith-Waterman traceback whatever the arguments say (the value is still
        // parsed above, with its errors).
        let (mode, unified_p) = if has_phi {
            (CompositionMode::NoCompositionBasedStats, false)
        } else {
            (mode, unified_p)
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:143-155
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3043
        // IDENTITY has no composition data: NCBI searches it in mode 0 whatever mode was asked,
        // with a warning for each query of the first query batch (`identity_cbs_reset`; the reset
        // stays in the options of the later batches, `blastp_app.cpp:274`), as TBLASTN
        // (`tblastn::args`). The reset is made with the score block, before the HSP writer takes
        // the preliminary hit list size (`blast_aux_priv.cpp:175-229`), so that size is mode 0's
        // too; the unified P-values are read by the composition-based redo only, so a reset
        // search has none. The BLAST archive records the mode as given (`archive.rs` reads
        // `-comp_based_stats`).
        let identity_cbs_reset = options.matrix_name.eq_ignore_ascii_case("identity")
            && mode != CompositionMode::NoCompositionBasedStats;
        let (mode, unified_p) = if identity_cbs_reset {
            (CompositionMode::NoCompositionBasedStats, false)
        } else {
            (mode, unified_p)
        };
        // NCBI's `Validate` (`BLAST_ValidateOptions`), shared with TBLASTN.
        validate_protein_options(&ProteinOptionsCheck {
            gapped: !self.ungapped,
            gap_open: options.gap_open,
            gap_extend: options.gap_extend,
            matrix_name: &matrix_name_bytes,
            threshold: options.threshold,
            word_size: options.word_size,
            compressed_lookup: options.lookup_table_type
                == BlastpLookupTableType::CompressedAaLookupTable,
            hitlist_size: counts.hitlist_size,
            evalue: options.evalue,
            psiblast: self.app.is_psi(),
            psi_tblastn: false,
            phi: has_phi,
            // blastp's and psiblast's `-xdrop_ungap`, or rpsblast's (`RpsSearch`).
            x_dropoff: self
                .xdrop_ungap
                .or_else(|| self.rps.as_ref().and_then(|rps| rps.x_drop_ungapped_bits)),
            culling_limit: self.culling_limit,
            best_hit_overhang: self.best_hit_overhang,
            best_hit_score_edge: self.best_hit_score_edge,
        })?;
        // NCBI reference (598d8ae6): c++/src/util/tables/raw_scoremat.c:131-166 (cited at
        // `blastx::args::blastx_matrix`)
        // `validate_protein_options` has refused a matrix that NCBI's tables do not know in a
        // gapped search (blast_options.c:907-940). An ungapped search takes any name, and the
        // name decides at the score block of each query batch (`unknown_matrix`), so no search
        // scores with the BLOSUM62 below.
        let named_matrix = ungapped_matrix(&matrix_name_bytes);
        let unknown_matrix = named_matrix.table().is_none();
        debug_assert!(
            self.ungapped || !unknown_matrix,
            "validate_protein_options refuses an unknown matrix of a gapped search"
        );
        let matrix = named_matrix.table().unwrap_or(ScoringMatrix::Blosum62);
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1301-1306 (cited at
        // `ncbi_environment::ApplicationSettings::matrix_file`: `BlastFindMatrixPath`)
        // The file that NCBI reads for that name, looked up with the settings' search where every
        // entry of a search resolves the options (`matrix_search`).
        let matrix_file = match (&self.matrix_search, named_matrix) {
            (Some(search), UngappedMatrix::Unknown) => search
                .file(&matrix_name_bytes)
                .map_err(anyhow::Error::msg)?,
            _ => None,
        };
        let psi_pssm = self
            .psiblast_pssm
            .as_ref()
            .and_then(crate::algorithm::psiblast::pssm::PsiblastPssmOptions::request);
        let psi_rounds = match self.psiblast_pssm.as_ref() {
            Some(options) => {
                crate::algorithm::psiblast::rounds::PsiRoundPlan::of(options, in_pssm_file)
                    .map(std::sync::Arc::new)
            }
            None => None,
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:922-923
        // `-searchsp` sets OLD_FSC (blast_args.cpp:303-307); every app reads the variable, and
        // every search of the run: deltablast's domain search too (`DeltaRun::old_fsc`).
        let old_fsc = crate::report::archive::read::import::ImportRun::old_fsc(
            self.import.as_ref(),
            self.searchsp,
        );
        let mut resolved = ResolvedBlastpArgs {
            query: self.query.clone(),
            subject: self.subject.clone().unwrap_or_default(),
            parse_deflines: self.parse_deflines,
            subject_ids_read: crate::report::archive::read::import::ImportRun::subject_ids_read(
                self.import.as_ref(),
                self.parse_deflines,
            ),
            show_gis: self.show_gis,
            html,
            is_html: self.html,
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
            // The name without the white space at its ends: what the reader resolves and
            // what the reports show.
            db: db_name_bytes,
            db_mask: self.db_mask.option(),
            db_mask_resolved: None,
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2570-2572
            // The options start with a database length of 0
            // (blast_prot_options.cpp:150-156, `SetDbLength` of 0).
            dbsize: self.dbsize.unwrap_or(0),
            searchsp: self.searchsp,
            old_fsc,
            task: self.task.clone(),
            evalue: options.evalue,
            threshold: options.threshold,
            word_size: options.word_size as usize,
            lookup_table_type: options.lookup_table_type,
            num_threads: self.num_threads,
            out: self.out.clone(),
            max_target_seqs: counts.hitlist_size,
            num_descriptions: counts.num_descriptions,
            num_alignments: counts.num_alignments,
            formatting: self.formatting,
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:246-248
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:502
            // (rpsblast_app.cpp:187 sets the line length only, as psiblast_app.cpp does.)
            sort: match self.app {
                BlastpApp::Blastp => self.formatting.report_sort(),
                BlastpApp::Psiblast | BlastpApp::Deltablast | BlastpApp::Rpsblast => {
                    Default::default()
                }
            },
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:317-318
            max_hsps_per_subject: self.max_hsps_per_subject.unwrap_or(0),
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:313-315
            query_cov_hsp_perc: self.qcov_hsp_perc.unwrap_or(0.0),
            culling_limit: self.culling_limit_value(),
            best_hit: self.best_hit(),
            subject_besthit: self.subject_besthit,
            ungapped: self.ungapped,
            x_drop_ungapped_bits: self
                .xdrop_ungap
                .unwrap_or(crate::algorithm::tblastx::constants::X_DROP_UNGAPPED_BITS),
            x_drop_gapped_bits: self.xdrop_gap.unwrap_or(f64::from(
                crate::algorithm::tblastx::constants::X_DROP_GAPPED_PRELIM,
            )),
            x_drop_final_bits: self.xdrop_gap_final.unwrap_or(f64::from(
                crate::algorithm::tblastx::constants::X_DROP_GAPPED_FINAL,
            )),
            gap_trigger_bits: self
                .gap_trigger
                .unwrap_or(crate::algorithm::tblastx::constants::GAP_TRIGGER_BIT_SCORE),
            sum_stats: self.sum_stats,
            window_size: options.window_size,
            matrix_name: options.matrix_name,
            matrix_bytes: matrix_name_bytes,
            unknown_matrix,
            matrix_file,
            scoring: ProteinScoringSpec {
                matrix,
                gap_open: options.gap_open,
                gap_extend: options.gap_extend,
            },
            comp_based_stats: BlastpCompBasedStats {
                mode: match mode {
                    CompositionMode::NoCompositionBasedStats => {
                        BlastpCompositionMode::NoCompositionBasedStats
                    }
                    CompositionMode::CompositionBasedStats => {
                        BlastpCompositionMode::CompositionBasedStats
                    }
                    CompositionMode::CompositionMatrixAdjust => {
                        BlastpCompositionMode::CompositionMatrixAdjust
                    }
                    CompositionMode::CompoForceFullMatrixAdjust => {
                        BlastpCompositionMode::ForceFullMatrixAdjust
                    }
                },
                unified_p,
            },
            identity_cbs_reset,
            seg: options.seg,
            soft_masking,
            lcase_masking: self.lcase_masking,
            // PHI-BLAST's round 1 has no Smith-Waterman traceback (the handler above).
            use_sw_tback: self.use_sw_tback && phi.is_none(),
            chaining: options.chaining,
            query_range,
            outfmt: self.outfmt.clone(),
            archive: self.archive.clone(),
            archive_share: None,
            strategy: self.strategy.clone(),
            first_query_ordinal: self.first_query_ordinal,
            one_query_batch: self.one_query_batch,
            batch_scope: self.batch_scope.clone(),
            subject_finds: None,
            id_scope: self.id_scope.clone(),
            psi_pssm,
            psi_search,
            rps_search: self.rps.clone().map(std::sync::Arc::new),
            psi_rounds,
            delta: self.delta.clone().map(|options| {
                std::sync::Arc::new(super::blast_engine::DeltaRun::new(
                    options,
                    self.first_query_ordinal,
                    self.lcase_masking,
                    old_fsc,
                ))
            }),
            phi,
            app: self.app,
            inclusion_ethresh: self
                .inclusion_ethresh
                .unwrap_or(super::blast_engine::PSI_INCLUSION_ETHRESH),
            phi_report,
            phi_rounds: None,
            domain_formatter: None,
            traceback_hitlist: 0,
            subject_taxdb_found: false,
            subject_taxdb: None,
            dropped_queries: Default::default(),
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:60-66 (no word
        // threshold for RPS-BLAST: the reports print none, blast_format.cpp:2281-2284)
        if resolved.rps_search.is_some() {
            resolved.threshold = 0.0;
        }
        resolved.traceback_hitlist = resolved.compute_traceback_hitlist_size();
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:213-229
        // psiblast `-phi_pattern` with rounds (item PS8b): the options of the later rounds.
        if has_phi && resolved.psi_rounds.is_some() {
            resolved.phi_rounds = Some(std::sync::Arc::new(
                self.phi_second_set_options(run_formats, read_files),
            ));
        }
        Ok(resolved)
    }

    /// psiblast's PSSM query as the options' handler reads it, with its reader's posts (to
    /// `diagnostics` and the run's archive, `reader.archive`): `-in_msa`'s PSSM, made first with
    /// the matrix and gap costs that the generic search handler has set by then
    /// (`algorithm::psiblast::in_msa`), or `-in_pssm`'s file (`pssm_search::in_pssm`). `files`
    /// says whether the files are read, and a later format of a call takes the first format's read
    /// (`OptionFiles::Later`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1319-1328
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1338-1340
    fn read_pssm_query(
        &self,
        files: OptionFiles<'_>,
        reader: crate::algorithm::pssm_search::in_pssm::PssmReader<'_>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<Option<PssmQueryRead>> {
        let keep = match files {
            OptionFiles::Unread => return Ok(None),
            OptionFiles::Later { first, take: true } => return Ok(first.take()),
            OptionFiles::Later { first, take: false } => return Ok(first.clone()),
            OptionFiles::Read { keep } => keep,
        };
        let Some(pssm) = self.psiblast_pssm.as_ref() else {
            return Ok(None);
        };
        let read = match (&pssm.in_msa, pssm.in_pssm.as_deref()) {
            (Some(input), _) => crate::algorithm::psiblast::in_msa::read_in_msa(
                input,
                &crate::algorithm::psiblast::in_msa::MsaScoring {
                    matrix_name: reader.matrix_name,
                    gap_open: reader.gap_open,
                    gap_extend: reader.gap_extend,
                    save_ascii_pssm: pssm.out_ascii_pssm.is_some(),
                },
                reader,
                diagnostics,
            )?,
            (None, Some(path)) => {
                crate::algorithm::pssm_search::in_pssm::read_in_pssm(path, reader, diagnostics)?
            }
            (None, None) => return Ok(None),
        };
        if let Some(keep) = keep {
            *keep = Some(read.clone());
        }
        Ok(Some(read))
    }

    /// NCBI's second `SetOptions` of a PHI-BLAST search with rounds (item PS8b): psiblast removes
    /// the pattern from the arguments and makes the PSI-BLAST options handle of the rounds after
    /// round 1 with every argument handler again, which posts the handlers' warnings again and
    /// validates the options as PSI-BLAST's (the lookup table's checks that PHI-BLAST skips): the
    /// database handler's reading of the taxid or seqid list first (its writes as the first
    /// reading made them, `db_handler_writes`), then the others (`check_options_with` of the
    /// arguments without `-phi_pattern`). The options differ from PHI-BLAST's in what the PHI-BLAST handle
    /// leaves out (`PhiLaterOptions`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2464-2512
    #[cold]
    #[inline(never)]
    fn phi_second_set_options(&self, run_formats: Option<&[i32]>, read_files: bool) -> PhiRounds {
        let mut psi = self.clone();
        if let Some(pssm) = psi.psiblast_pssm.as_mut() {
            pssm.phi_pattern = None;
        }
        // The handler's lines of a `SetOptions` that fails before them are none.
        let mut handler = crate::blastinput::report_counts::HandlerLines::default();
        let mut posts = Vec::new();
        let later = psi
            .check_options_with(
                run_formats,
                OptionFiles::all(read_files),
                &mut posts,
                Some(&mut handler),
            )
            .map(|resolved| PhiLaterOptions {
                comp_based_stats: resolved.comp_based_stats,
                identity_cbs_reset: resolved.identity_cbs_reset,
                use_sw_tback: resolved.use_sw_tback,
                traceback_hitlist: resolved.traceback_hitlist,
            })
            .map_err(|error| match error.downcast::<crate::cli::NativeError>() {
                Ok(native) => PhiRoundsError::Native(native),
                Err(other) => PhiRoundsError::Other(format!("{other:#}")),
            });
        PhiRounds {
            db_handler: self.db_handler_writes.clone(),
            handler,
            posts,
            later,
        }
    }
}

/// psiblast's PSSM query as the options' handler reads it (`-in_pssm`, or `-in_msa`'s PSSM): the
/// search and the file as read, before what each output format makes of them
/// (`BlastpArgs::check_options_with`).
pub(crate) type PssmQueryRead = (
    crate::algorithm::pssm_search::PsiSearch,
    crate::algorithm::pssm_search::in_pssm::InPssmFile,
);

/// The files that `BlastpArgs::check_options_with` reads where the options' handlers read them:
/// psiblast's PSSM query (`-in_pssm`, `-in_msa`) and PHI-BLAST pattern (`-phi_pattern`).
enum OptionFiles<'a> {
    /// None (`BlastpArgs::resolve_without_files`).
    Unread,
    /// Each from its file; the PSSM query's read is also kept in `keep`, where given, for the
    /// later formats of a call (`BlastpArgs::check_options_for_formats`).
    Read {
        keep: Option<&'a mut Option<PssmQueryRead>>,
    },
    /// The PSSM query that the first format of a call read (`first`), not read or posted again:
    /// the call's last format takes it (`take`), the others a copy; the pattern from its file
    /// (`BlastpArgs::resolve_later_format`).
    Later {
        first: &'a mut Option<PssmQueryRead>,
        take: bool,
    },
}

impl OptionFiles<'_> {
    /// Each file read (`read`), or none.
    fn all(read: bool) -> Self {
        if read {
            Self::Read { keep: None }
        } else {
            Self::Unread
        }
    }

    /// Whether the files are read (the first format's PSSM query standing for its read).
    fn reads(&self) -> bool {
        !matches!(self, Self::Unread)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:213-229
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3629-3640
/// psiblast `-phi_pattern` with rounds (item PS8b): NCBI calls `SetOptions` a second time for
/// each query, before its round 1, with the pattern removed from the arguments, for the
/// PSI-BLAST options handle of the rounds after round 1. Every argument handler runs again: their
/// writes come again (`db_handler`, `posts`), and the handle's `Validate` can fail where PHI-BLAST's passed
/// (`later`'s error; `-word_size` above 4: `Word-size must be less than 5 for psiblast`). The
/// database handler reads `-subject` again from its stream, which round 1's reading left at its
/// end, and fails first (`psi_round::run_queries`).
#[derive(Debug, Clone)]
pub(crate) struct PhiRounds {
    /// The second `SetOptions`' writes of the database handler (`BlastpArgs::db_handler_writes`),
    /// written first, each as its kind (a post saved in the archive, a standard error line not).
    pub(crate) db_handler: crate::report::archive::DiagnosticWrites,
    /// The second `SetOptions`' formatting handler's lines, written after the database handler's
    /// (`HandlerLines::write`: the archive saves its own alone where it comes after the first
    /// format).
    pub(crate) handler: crate::blastinput::report_counts::HandlerLines,
    /// The second `SetOptions`' posts after the formatting handler's (an imported strategy's
    /// warnings, the PSSM reader's), written after them.
    pub(crate) posts: Vec<u8>,
    /// The PSI-BLAST options of the later rounds, or the second `SetOptions`' error.
    pub(crate) later: std::result::Result<PhiLaterOptions, PhiRoundsError>,
}

/// The options in which the PSI-BLAST handle of the rounds after a PHI-BLAST round 1 differs
/// from the PHI-BLAST handle (`BlastpArgs::check_options_with`'s branches of `-phi_pattern`):
/// the composition-based statistics, the Smith-Waterman traceback and the traceback's hit list
/// size, which PHI-BLAST's handle does not take.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PhiLaterOptions {
    comp_based_stats: BlastpCompBasedStats,
    identity_cbs_reset: bool,
    use_sw_tback: bool,
    traceback_hitlist: usize,
}

/// The error of NCBI's second `SetOptions` (`PhiRounds`): NCBI's (an options error, exit status
/// 1), or LOSAT's.
#[derive(Debug, Clone)]
pub(crate) enum PhiRoundsError {
    Native(crate::cli::NativeError),
    Other(String),
}

impl PhiRoundsError {
    /// The error as the run returns it.
    pub(crate) fn to_error(&self) -> anyhow::Error {
        match self {
            Self::Native(native) => native.clone().into(),
            Self::Other(message) => anyhow::anyhow!("{message}"),
        }
    }
}

impl ResolvedBlastpArgs {
    /// The options of a round after PHI-BLAST's round 1 (item PS8b): these options without the
    /// pattern, with the PSI-BLAST handle's options (`later`); the reports keep `phiblastp`
    /// (`phi_report`).
    #[cold]
    #[inline(never)]
    pub(crate) fn phi_later_round(&self, later: &PhiLaterOptions) -> Self {
        let mut round = self.clone();
        round.phi = None;
        round.phi_rounds = None;
        round.comp_based_stats = later.comp_based_stats;
        round.identity_cbs_reset = later.identity_cbs_reset;
        round.use_sw_tback = later.use_sw_tback;
        round.traceback_hitlist = later.traceback_hitlist;
        round
    }
}

#[cfg(test)]
#[path = "args_tests.rs"]
mod tests;
