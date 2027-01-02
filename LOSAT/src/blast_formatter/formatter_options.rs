//! The values of the options that blast_formatter's reports print, one record for the run
//! (`FormatterOptions`): NCBI's `CBlastOptions` of the first search object (`GetSearchOptions`
//! builds them once, `BuiltOptions`) as the formatters read them. The pairwise report's epilog
//! and tables read the scores, gap costs and modes; every report reads the matrix name, which an
//! `rpsblast` or `rpstblastn` object's `GetResultSet` sets for the objects after it
//! (`archive::Run::print`).

use crate::report::archive::read::options::{BuiltOptions, EProgram, Setter};
use crate::report::blast_xml::filter::{filter_string, WindowMasker, DUST_DEFAULTS, SEG_DEFAULTS};

/// `BLAST_EXPECT_VALUE` (`c++/include/algo/blast/core/blast_options.h:113`).
const DEFAULT_EXPECT: f64 = 10.0;
/// `kDefaultRepeatFilterDb` (`c++/src/algo/blast/core/blast_options.c:55`).
const DEFAULT_REPEAT_DB: &[u8] = b"repeat/repeat_9606";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_handle.cpp:60-178
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_nucl_options.cpp:136-219
// NCBI reference (598d8ae6): c++/src/algo/blast/api/disc_nucl_options.cpp:59-89
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:93-131
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_advprot_options.cpp:53-67
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_options.cpp:57-75
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast_options.cpp:57-73
// NCBI reference (598d8ae6): c++/src/algo/blast/api/phiblast_prot_options.cpp:46-51
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:61-109
// NCBI reference (598d8ae6): c++/src/algo/blast/api/tblastx_options.cpp:73
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:684-978
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:788-813
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:58-157
/// The values of the options that the reports print (`CBlastFormat::PrintEpilog`,
/// blast_format.cpp:2249-2292, `s_SetBlastXMLParameters`, blastxml_format.cpp:598-626,
/// blastxml2_format.cpp:514-555, and the formatters' matrix): those of the factory options of the
/// program (`CBlastOptionsFactory::Create`: `SetTraditionalBlastnDefaults` for blastn,
/// megablast's, dc-megablast's, the RPS handle of rpsblast and rpstblastn, which sets no word
/// threshold, the protein handles of blastp, psiblast, deltablast and PHI-BLAST, and the
/// translated handles of blastx, tblastn, tblastx and PSI-TBLASTN, whose hit-saving defaults turn
/// sum statistics on, as the `N` column of TBLASTX's description table shows), then the
/// archive's calls on them in order.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct FormatterOptions {
    pub(super) reward: i32,
    pub(super) penalty: i32,
    pub(super) gap_open: i32,
    pub(super) gap_extend: i32,
    pub(super) word_threshold: i32,
    pub(super) window_size: i32,
    pub(super) gapped: bool,
    pub(super) sum_statistics: bool,
    /// `GetEvalueThreshold()` (`Parameters_expect`).
    pub(super) expect: f64,
    /// `GetCompositionBasedStats()` (`Parameters_cbs`, XML2 and JSON).
    pub(super) cbs: i32,
    /// `GetPHIPattern()` (`Parameters_pattern`).
    pub(super) phi_pattern: Option<Vec<u8>>,
    /// `GetFilterString()` (`Parameters_filter`).
    pub(super) filter_string: Vec<u8>,
    /// `GetQueryGeneticCode()` (`Parameters_query-gencode`).
    pub(super) query_gencode: i32,
    /// `GetDbGeneticCode()` (`Parameters_db-gencode`).
    pub(super) db_gencode: i32,
    /// `GetMatrixName()` (`matrix_name`), `None` for NULL; `GetResultSet` of an `rpsblast` or
    /// `rpstblastn` object sets it to its search statistics' matrix (`SetMatrixName`).
    pub(super) matrix_name: Option<Vec<u8>>,
}

impl FormatterOptions {
    /// The values of the options `options` of the first search object.
    pub(super) fn of(options: &BuiltOptions) -> Self {
        let (reward, penalty, gap_open, gap_extend, word_threshold, window_size) =
            match options.program {
                EProgram::Blastn => (2, -3, 5, 2, 0, 0),
                EProgram::Megablast => (1, -2, 0, 0, 0, 0),
                EProgram::DiscMegablast => (2, -3, 5, 2, 0, 40),
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:61-82
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpstblastn_options.cpp:46-57
                EProgram::RpsBlast | EProgram::RpsTblastn => (0, 0, 11, 1, 0, 40),
                _ => (0, 0, 11, 1, 11, 40),
            };
        let cbs = match options.program {
            EProgram::Blastp | EProgram::PsiBlast => 2,
            EProgram::DeltaBlast | EProgram::RpsBlast => 1,
            _ => 0,
        };
        let mut dust = match options.program {
            EProgram::Blastn | EProgram::Megablast | EProgram::DiscMegablast => Some(DUST_DEFAULTS),
            _ => None,
        };
        let mut seg = match options.program {
            EProgram::PhiBlastp => Some(SEG_DEFAULTS),
            _ => None,
        };
        let mut mask_at_hash = matches!(
            options.program,
            EProgram::Blastn | EProgram::Megablast | EProgram::DiscMegablast
        );
        let mut repeat_db: Option<Vec<u8>> = None;
        let mut window_masker_taxid: Option<i32> = None;
        let mut raw_filter_string: Option<Vec<u8>> = None;
        let mut values = FormatterOptions {
            reward,
            penalty,
            gap_open,
            gap_extend,
            word_threshold,
            window_size,
            gapped: gapped_search(options),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1463-1471
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blastx_options.cpp:86-90
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/tblastn_options.cpp:67-71
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/tblastx_options.cpp:77-81
            sum_statistics: matches!(
                options.program,
                EProgram::Blastx | EProgram::Tblastn | EProgram::Tblastx | EProgram::PsiTblastn
            ),
            expect: DEFAULT_EXPECT,
            cbs,
            phi_pattern: None,
            filter_string: Vec::new(),
            query_gencode: 1,
            db_gencode: 1,
            matrix_name: matrix_name(options),
        };
        for setter in &options.setters {
            match setter {
                Setter::MatchReward(value) => values.reward = *value,
                Setter::MismatchPenalty(value) => values.penalty = *value,
                Setter::GapOpeningCost(value) => values.gap_open = *value,
                Setter::GapExtensionCost(value) => values.gap_extend = *value,
                Setter::WordThreshold(value) => values.word_threshold = *value,
                Setter::WindowSize(value) => values.window_size = *value,
                Setter::SumStatisticsMode(on) => values.sum_statistics = *on,
                Setter::EvalueThreshold(value) => values.expect = *value,
                Setter::CompositionBasedStats(value) => values.cbs = *value,
                Setter::PhiPattern { pattern, .. } => {
                    values.phi_pattern = Some(pattern.as_bytes().to_vec());
                }
                Setter::QueryGeneticCode(value) => values.query_gencode = *value,
                Setter::DbGeneticCode(value) => values.db_gencode = *value,
                Setter::FilterString(text) => {
                    dust = None;
                    seg = None;
                    repeat_db = None;
                    window_masker_taxid = None;
                    mask_at_hash = false;
                    raw_filter_string = Some(text.as_bytes().to_vec());
                }
                Setter::MaskAtHash(on) => mask_at_hash = *on,
                Setter::DustFiltering(on) => dust = on.then_some(DUST_DEFAULTS),
                Setter::DustFilteringLevel(level) => {
                    dust.get_or_insert(DUST_DEFAULTS).0 = *level;
                }
                Setter::DustFilteringWindow(window) => {
                    dust.get_or_insert(DUST_DEFAULTS).1 = *window;
                }
                Setter::DustFilteringLinker(linker) => {
                    dust.get_or_insert(DUST_DEFAULTS).2 = *linker;
                }
                Setter::SegFiltering(on) => seg = on.then_some(SEG_DEFAULTS),
                Setter::SegFilteringWindow(window) => {
                    seg.get_or_insert(SEG_DEFAULTS).0 = *window;
                }
                Setter::SegFilteringLocut(locut) => {
                    seg.get_or_insert(SEG_DEFAULTS).1 = *locut;
                }
                Setter::SegFilteringHicut(hicut) => {
                    seg.get_or_insert(SEG_DEFAULTS).2 = *hicut;
                }
                Setter::RepeatFiltering(on) => {
                    repeat_db = on.then(|| DEFAULT_REPEAT_DB.to_vec());
                }
                Setter::RepeatFilteringDb(db) => {
                    repeat_db = Some(db.as_bytes().to_vec());
                }
                Setter::WindowMaskerTaxId(taxid) => window_masker_taxid = Some(*taxid),
                _ => {}
            }
        }
        values.filter_string = raw_filter_string.unwrap_or_else(|| {
            filter_string(
                dust,
                seg,
                repeat_db.as_deref(),
                window_masker_taxid.map(WindowMasker::Taxid),
                mask_at_hash,
            )
        });
        values
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_prot_options.cpp:121
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_nucl_options.cpp:200
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.cpp:58
/// `GetMatrixName()` of the options `options`: the last `MatrixName` setter, else the factory's:
/// BLOSUM62 for the protein handles; none for the nucleotide handles (`SetMatrixName` with a null
/// name leaves the scoring options' NULL) and for RPS-BLAST's (whose defaults set no matrix).
pub(super) fn matrix_name(options: &BuiltOptions) -> Option<Vec<u8>> {
    let set = options
        .setters
        .iter()
        .rev()
        .find_map(|setter| match setter {
            Setter::MatrixName(name) => Some(name.as_bytes().to_vec()),
            _ => None,
        });
    set.or_else(|| {
        matches!(
            options.program,
            EProgram::Blastp
                | EProgram::Blastx
                | EProgram::Tblastn
                | EProgram::Tblastx
                | EProgram::PsiBlast
                | EProgram::PsiTblastn
                | EProgram::PhiBlastp
                | EProgram::DeltaBlast
        )
        .then(|| b"BLOSUM62".to_vec())
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:812
// NCBI reference (598d8ae6): c++/src/algo/blast/api/tblastx_options.cpp:73
/// `GetGappedMode` of the options: the last setter's, else the program's default, gapped but for
/// TBLASTX.
pub(super) fn gapped_search(options: &BuiltOptions) -> bool {
    let set = options
        .setters
        .iter()
        .rev()
        .find_map(|setter| match setter {
            Setter::GappedMode(gapped) => Some(*gapped),
            _ => None,
        });
    set.unwrap_or(options.program != EProgram::Tblastx)
}

#[cfg(test)]
#[path = "formatter_options_tests.rs"]
mod tests;
