//! The search of a run's queries against one profile volume: each valid context of each query (a
//! protein query's one, a translated query's frames) is searched in ranges of the diagonal table
//! (`wordfinder.rs`), which the run's threads share: a thread takes whole contexts while there are
//! any, then ranges of the contexts that others still search. The worker that searches a context's
//! last range does the rest of its preliminary stage, the one that ends a query's last context the
//! query's traceback, both with the help of the threads that have no range to search: they take
//! profiles of the query (`shares.rs`). The results are in query order. The outfmt 0 K of each query
//! batch is computed from the queries' marks after (`batch_gapped_k`).
//!
//! NCBI searches the queries of a batch one after another on one diagonal table, then traces the
//! lists of the whole batch; a query's results depend on the volume, the options, the query and its
//! batch's valid contexts (`RpsRun::traceback_set_ups`) only (the table's entries of earlier
//! queries and contexts read as empty, `wordfinder.rs`), so LOSAT's bytes are the same at every
//! thread count.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1161-1188

use anyhow::Result;

use super::prelim::{chunk_letters, context_chunks, join_chunks, RpsPrelim, RpsPrelimScratch};
use super::redo::RpsRedoParams;
use super::shares::{FreeList, ProfileShares, RpsProfileScratch};
use super::traceback::{
    filter_results, formatter_identities, RpsTraceScratch, RpsTraceback, RpsTraced,
};
use super::wordfinder::{RpsInitHsp, RpsRangeSizes, RpsScanPlan, RpsScanShape, RpsWordParams};
use super::{RpsPastRows, RpsRows, RPS_K_MULT};
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::pssm_search::evalue::EvalueStats;
use crate::algorithm::pssm_search::redo1::x_frame_seg::FrameSeg;
use crate::algorithm::pssm_search::redo1::{RedoRun, SCALING_FACTOR};
use crate::core::subject_split::HardChunk;
use crate::seqdb::rps::RpsVolumeFiles;
use crate::stats::setup::ContextEffLengths;
use crate::stats::{BlastGumbelBlk, KarlinParams};
use crate::utils::call_boundary::out_of_line;

/// The options of an RPS-BLAST search that blastp's driver does not apply itself: `-max_hsps`
/// and `-qcov_hsp_perc` (the RPS traceback filters with the length of the first query of a
/// batch, `traceback::filter_results`), and the composition-based statistics mode that the
/// command line asks for (the mode the search runs is blastp's `comp_based_stats`, which
/// `rps_hooks::check_freq_ratio_file` sets to 0 where the database has no frequency ratios).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RpsSearch {
    pub(crate) max_hsps_per_subject: usize,
    pub(crate) query_cov_hsp_perc: f64,
    pub(crate) requested_cbs: u8,
    /// `-num_threads 0`: one thread per volume of the database (NCBI's "auto").
    pub(crate) auto_threads: bool,
    /// `-xdrop_ungap`, `-xdrop_gap` and `-xdrop_gap_final` in bits as given; `None`: NCBI's RPS
    /// defaults (7, 15 and 25 bits, which `rps_hooks::rps_search` reads).
    pub(crate) x_drop_ungapped_bits: Option<f64>,
    pub(crate) x_drop_gapped_bits: Option<f64>,
    pub(crate) x_drop_final_bits: Option<f64>,
    /// `-sum_stats true`, refused in the search of a query whose preliminary list, cut at NCBI's
    /// hit cutoff with sum statistics (`RpsRun::sum_stats_cutoffs`), keeps an HSP
    /// (`sum_stats_refusal`).
    pub(crate) sum_stats: bool,
    /// `-use_sw_tback`: the redo of composition-based statistics 1 to 3 is NCBI's
    /// Smith-Waterman redo (`RpsRedoParams::smith_waterman`), of rpstblastn's frames too (series
    /// PR, item PS12c); without them NCBI's traceback does not read it.
    pub(crate) use_sw_tback: bool,
    /// Whether this RPS search is DELTA-BLAST's domain search (`CDeltaBlast::x_FindDomainHits`):
    /// refusals name `"DELTABLAST"`.
    pub(crate) domain_search: bool,
    /// Where NCBI looks for the file of an `.aux` matrix name that its tables do not have
    /// (rpsblast and the domain search; rpstblastn's comes with its database).
    pub(crate) matrix_search: crate::blastinput::ncbi_environment::MatrixSearch,
    /// The matrix and gap costs that the reports and the requests of the archive and of the search
    /// strategy show: the last volume's (`DatabaseScorings::last`), of both programs. The
    /// search's own are each volume's (`UnitScoring`).
    pub(crate) shown: super::scoring::RpsScoring,
}

/// The contexts of a translated query.
pub(crate) const NUM_FRAMES: usize = 6;

impl RpsSearch {
    /// The program name shown in LOSAT's refusals for this RPS search.
    pub(crate) fn program(&self) -> &'static str {
        if self.domain_search {
            "DELTABLAST"
        } else {
            "RPSBLAST"
        }
    }
    /// The X-drops in bits, `-xdrop_ungap`, `-xdrop_gap` and `-xdrop_gap_final` as given or the
    /// RPS options handle's defaults (7, 15 and 25 bits), and the gap trigger (22 bits): the
    /// `RpsRun` fields of both RPS programs.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:76-89
    /// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:122,128,137,144
    pub(crate) fn x_drop_bits(&self) -> RpsXDropBits {
        RpsXDropBits {
            ungapped: self.x_drop_ungapped_bits.unwrap_or(7.0),
            gapped: self.x_drop_gapped_bits.unwrap_or(15.0),
            final_: self.x_drop_final_bits.unwrap_or(25.0),
            gap_trigger: 22.0,
        }
    }
}

/// `RpsSearch::x_drop_bits`.
pub(crate) struct RpsXDropBits {
    pub(crate) ungapped: f64,
    pub(crate) gapped: f64,
    pub(crate) final_: f64,
    pub(crate) gap_trigger: f64,
}

/// One user query as the search reads it: its contexts, one for a protein query (rpsblast) and
/// the six frames of a nucleotide query (rpstblastn), which the reversed search scans as its
/// subjects.
pub(crate) struct RpsQuery<'a> {
    /// The contexts in NCBI's order (frame 0; or +1, +2, +3, -1, -2, -3).
    pub(crate) frames: Vec<RpsFrame<'a>>,
    /// The ungapped block of the first valid query of the query's batch: `kbp_psi[0]` of the
    /// score block that the composition-based redo copies, which stays where the profile has no
    /// score frequencies.
    pub(crate) batch_kbp: KarlinParams,
    /// The SEG intervals of the six frames, by context, for the composition-based redo
    /// (`FrameSubject::segs`), from the batch's `RpsFrameSegs`. Empty for a protein query.
    pub(crate) segs: &'a [FrameSeg],
}

/// The SEG intervals of a query batch's frames (`RpsQuery::segs`), six for each query, found when
/// a redo first asks for them; the batch keeps them from volume to volume.
pub(crate) struct RpsFrameSegs(Vec<FrameSeg>);

impl RpsFrameSegs {
    pub(crate) fn new(contexts: usize) -> Self {
        Self(FrameSeg::for_contexts(contexts))
    }

    /// Those of the query `query` of the batch.
    pub(crate) fn frames_of(&self, query: usize) -> &[FrameSeg] {
        &self.0[query * NUM_FRAMES..][..NUM_FRAMES]
    }
}

/// One context of a user query: a protein query's letters (frame 0) or one frame of a
/// nucleotide query (NCBI's `subject->frame`, `subject->sequence` and `subject->length` of the
/// frame loop).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-813
#[derive(Debug, Clone, Copy)]
pub(crate) struct RpsFrame<'a> {
    /// 0 for a protein query; +1, +2, +3, -1, -2 or -3.
    pub(crate) frame: i8,
    /// The letters between two sentinels as searched (SEG, lower-case masks,
    /// `Blast_MaskUnsupportedAA`); a frame without letters is two sentinels.
    pub(crate) aa_seq: &'a [u8],
    /// The letters as read (between two sentinels) where the searched ones differ and the HSPs'
    /// identities are counted on them again (`traceback::formatter_identities`): rpsblast's
    /// reports read that count. rpstblastn gives none: BLASTX's reports, which write its results,
    /// count the identities on their rows.
    pub(crate) aa_seq_nomask: Option<&'a [u8]>,
    /// Whether its Karlin-Altschul parameters exist (an invalid context gets no HSP: its cutoffs
    /// are `INT4_MAX`, blast_parameters.c:916-919).
    pub(crate) valid: bool,
    /// `kbp_std[context]`: the context's composition with the matrix.
    pub(crate) kbp_std: KarlinParams,
    /// `query_info->contexts[context].eff_searchsp` in this volume (NCBI's `Int8`): what the
    /// e-values and the hit cutoff read without the Gumbel block (`EvalueStats`), and the
    /// Smith-Waterman redo with it (series PR, item PS11c-3). 0 for an invalid context.
    pub(crate) search_space: i64,
    /// The length of the first query of the query's batch at this context (`-qcov_hsp_perc`).
    pub(crate) first_query_length: usize,
}

impl RpsFrame<'_> {
    /// The letters without the sentinels (`subject->length`).
    pub(crate) fn length(&self) -> usize {
        self.aa_seq.len().saturating_sub(2)
    }

    /// What the context's e-values read (`EvalueStats`): the Gumbel block, if any, and the
    /// context's search space.
    pub(super) fn stats<'g>(&self, gumbel: Option<&'g BlastGumbelBlk>) -> EvalueStats<'g> {
        EvalueStats::new(gumbel, self.search_space)
    }
}

impl RpsQuery<'_> {
    /// The context of `frame` (`BLAST_FrameToContext`; 0 for frame 0).
    pub(crate) fn context(&self, frame: i32) -> &RpsFrame<'_> {
        &self.frames[crate::core::blast_util::frame_to_context(frame)]
    }

    /// The length of the query's translation buffer (NCBI's `one_query->length`; a protein
    /// query's length): the last context's offset plus its length, where each context starts
    /// one sentinel after the previous one, an empty context taking no byte.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:72-77
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:379-381
    pub(crate) fn translation_length(&self) -> usize {
        concatenated_length(&self.frames)
    }

    /// `stat_length` of the preliminary e-values: the length of the last context that has
    /// letters (a protein query's length; frame -3 with both strands, +3 with `-strand plus`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:813 (cited at
    /// `RpsFrame`)
    pub(crate) fn stat_length(&self) -> usize {
        self.frames
            .iter()
            .rev()
            .map(RpsFrame::length)
            .find(|&length| length > 0)
            .unwrap_or(0)
    }
}

/// The concatenated length of `contexts` (NCBI's last context's `query_offset` plus its
/// `query_length`): each context starts one sentinel after the previous one, an empty context
/// taking no byte. The one owner of a query's translation buffer
/// (`RpsQuery::translation_length`) and of a batch's concatenated length
/// (`RpsRun::sum_stats_cutoffs`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:72-77
fn concatenated_length<'f>(contexts: impl IntoIterator<Item = &'f RpsFrame<'f>>) -> usize {
    let mut length = 0;
    let mut previous = 0;
    for context in contexts {
        length += match previous {
            0 => 0,
            previous => previous + 1,
        };
        previous = context.length();
    }
    length + previous
}

/// What the search of every query of a volume reads besides the volume.
pub(crate) struct RpsRun<'a> {
    pub(crate) queries: Vec<RpsQuery<'a>>,
    /// The number of queries of each query batch, batch after batch (their sum is the number of
    /// `queries`; `RpsVolumeResults::batches` reads the same spans): NCBI's `query_info` of the
    /// hit cutoff with sum statistics (`sum_stats_cutoffs`) and of the traceback's set-up
    /// (`traceback_set_ups`) is the batch's.
    pub(crate) batches: &'a [usize],
    /// The matrix of the volume's `.aux` (`UnitScoring`).
    pub(crate) matrix: crate::config::ScoringMatrix,
    /// `kbp_gap_std`: the table's values of the `.aux` matrix and gap costs.
    pub(crate) gapped: KarlinParams,
    /// `sbp->gbp`: none with `-searchsp` (at any value) or `OLD_FSC`.
    pub(crate) gumbel: Option<&'a BlastGumbelBlk>,
    /// `avg_subject_length` of the hit cutoff: `BLAST_GapAlignSetUp`'s `min_subject_length` of the
    /// unit (`RpsUnit::setup_subject_length`), its shortest length with the Gumbel block, else its
    /// total over its count, which only the cutoff with sum statistics reads
    /// (`sum_stats_cutoffs`).
    pub(crate) cutoff_subject_length: i32,
    /// `BLAST_CalcEffLengths`' database length and count of the unit (`RpsUnits::eff_lengths`),
    /// which the contexts' `RpsFrame::search_space` read.
    pub(crate) eff_lengths: (i64, i32),
    /// `-evalue`.
    pub(crate) evalue: f64,
    /// `hit_params->prelim_evalue` and the e-value of the hit cutoff: `-evalue`, five times it
    /// with composition-based statistics 2 and 3 and the Gumbel block (`cbs_stretch`,
    /// blast_parameters.c:937).
    pub(crate) prelim_evalue: f64,
    /// The composition-based statistics mode the search runs (0 to 3).
    pub(crate) cbs: u8,
    /// The matrix's score block for the redo's matrix information (modes 1 to 3).
    pub(crate) sbp: Option<&'a crate::core::psi::PsiScoreBlk>,
    pub(crate) hitlist_size: usize,
    pub(crate) prelim_hitlist_size: usize,
    pub(crate) window: i32,
    /// The concatenated length `Lc` of the volume's search unit (`RpsUnit::concat_length`,
    /// `concat_db.length`), NCBI's "query" length of the search: the length of its diagonal
    /// table, the bound of the ungapped extensions to the right and the end of the gapped stage's
    /// interval tree. The volume's rows, except where an alias file's `LENGTH` and `NSEQ` over
    /// one volume move it (below the rows, also negative, or above them).
    pub(crate) concat_length: i32,
    /// Whether the traceback sorts each query's list again after its filters
    /// (`RpsUnit::sorts_results`: the unit's total length above 0; `finish_volume_list`).
    pub(crate) sorts_results: bool,
    /// The search spaces of the preliminary stage's hit cutoff (without the Gumbel block), one for
    /// each context of each query (query after query, `RpsQuery::frames` each), where they are not
    /// the contexts' `RpsFrame::search_space`: `SplitQuery_SetEffectiveSearchSpace`'s spaces over
    /// one volume whose total is negative (`RpsUnits::prelim_lengths`); `None` elsewhere.
    pub(crate) prelim_spaces: Option<&'a [i64]>,
    /// The X-drops in bits (`word_options->x_dropoff`, `ext_options->gap_x_dropoff` and
    /// `gap_x_dropoff_final`: `-xdrop_ungap`, `-xdrop_gap`, `-xdrop_gap_final` or NCBI's RPS
    /// defaults) and the gap trigger in bits (`kOptions->gap_trigger`).
    pub(crate) x_drop_ungapped_bits: f64,
    pub(crate) x_drop_gapped_bits: f64,
    pub(crate) x_drop_final_bits: f64,
    pub(crate) gap_trigger_bits: f64,
    pub(crate) options: &'a RpsSearch,
    /// The program of LOSAT's refusals (`RPSBLAST`, `RPSTBLASTN`).
    pub(crate) program: &'static str,
}

/// The refusal of a database whose scale makes a scaled score leave NCBI's `Int4` (gap costs,
/// X-drops, cutoffs): NCBI's products overflow there.
fn scale_overflow(scale: f64, program: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "a profile database of the scale {scale} (its scaled gap costs, X-drops or score cutoffs leave 32-bit integers) is not supported by LOSAT's {program}"
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-873
// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:559-561
/// The refusal of `-sum_stats true` (rpsblast's and rpstblastn's). With sum statistics NCBI's
/// RPS search links the HSPs of each query with the user query's `query_info` while the HSPs
/// carry the profile's context (0 to the number of profiles), so `BLAST_LinkHsps` reads past its
/// arrays (valgrind: invalid reads; a segmentation fault on some queries and batches; e-values
/// of 0.0 or no hits otherwise): undefined behaviour. NCBI links a query's preliminary list
/// after its contexts' HSPs are combined, in place of the e-values, and returns at once on an
/// empty list (link_hsps.c:1768-1769), so the refusal is the search error of a query whose
/// preliminary list, cut at NCBI's hit cutoff with sum statistics (`RpsRun::sum_stats_cutoffs`),
/// keeps an HSP (`RpsRun::search_volume`); a query whose list is empty there is NCBI's report.
#[cold]
#[inline(never)]
fn sum_stats_refusal(program: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "-sum_stats true (NCBI BLAST+ 2.17.0's {} links HSPs with the profiles' contexts as query indexes and reads past its arrays: its output depends on memory contents or it crashes) is not supported by LOSAT's {program}",
        program.to_ascii_lowercase()
    )
}

/// The refusal of an X-drop in bits whose raw score (the bits over Lambda, converted to `Int4`,
/// times the database's scale where NCBI multiplies) leaves NCBI's `Int4`, or whose quotient by
/// the scaled gap extension makes NCBI's kernels' sizes leave it (`kernel_x_drop_fits`): NCBI's
/// conversion of the double, or its arithmetic, is undefined there (DECISIONS 17 N1/N2, line PS).
/// `given` is the option's value as the command line gives it; an X-drop of NCBI's defaults gets
/// the database's refusal (`scale_overflow`), as only an extreme scale makes it leave 32 bits.
fn x_drop_overflow(
    option: &str,
    given: Option<f64>,
    bits: f64,
    scale: f64,
    program: &str,
) -> anyhow::Error {
    if given.is_none() {
        return scale_overflow(scale, program);
    }
    anyhow::anyhow!(
        "an {option} of {bits:?} bits, whose raw X-drop at the profile database's scale {scale} leaves NCBI BLAST+'s 32-bit integers (its conversion or the sizes of its alignment kernels overflow: undefined behaviour), is not supported by LOSAT's {program}"
    )
}

// The limit of NCBI's gapped kernels' sizes (`kernel_x_drop_fits`, its `Int4` arithmetic on the X-drop
// over the scaled gap extension) is the protein programs' (`core::x_drop`). Reachable here only
// where the scaled gap extension is 1 or 2 (scale 1 or 2 with BLOSUM62 11/1): the quotient is at
// most `INT4_MAX` over `scale` otherwise.
use crate::core::x_drop::kernel_x_drop_fits;

/// A query's ungapped X-drop (`x_dropoff_init`) from the X-drop in bits `bits` (above 0,
/// `validate_protein_options`), the query's ungapped Lambda and the database's scale: the product
/// is a double, converted to `Int4` once; `None` where that conversion is undefined (`int4_of`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:216-221 (cited at
/// `RpsCutoffs`)
fn ungapped_x_dropoff(bits: f64, lambda: f64, scale: f64) -> Option<i32> {
    int4_of(scale * (bits * std::f64::consts::LN_2 / lambda).ceil())
}

/// NCBI's `(Int4)` conversion of a double where it is defined: the value truncated toward zero,
/// `None` where that leaves `Int4` (or the value is not a number), which is undefined behaviour in
/// C (C11 6.3.1.4).
fn int4_of(value: f64) -> Option<i32> {
    let truncated = value.trunc();
    (truncated >= f64::from(i32::MIN) && truncated <= f64::from(i32::MAX))
        .then_some(truncated as i32)
}

/// The per-query cutoffs of the preliminary stage at the database's scale.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:216-221
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:340-373
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:937-990
struct RpsCutoffs {
    x_dropoff: i32,
    word_cutoff: i32,
    hit_cutoff: i32,
}

/// The traceback's set-up of a query batch at the moved Lambda (`RpsRun::traceback_set_ups`).
#[derive(Debug)]
pub(crate) struct MovedSetUp {
    /// The batch's queries, as indexes of `RpsRun::queries`.
    queries: std::ops::Range<usize>,
    /// The final X-drop at the scale.
    pub(crate) x_drop_final: i32,
    /// The effective lengths that the set-up computed again.
    pub(crate) lengths: Option<MovedLengths>,
    /// The refusal of the batch where the set-up overflows NCBI's integers: the error of a query
    /// whose preliminary e-values moved Lambda (`finish_query`).
    pub(crate) refused: Option<anyhow::Error>,
    /// Whether a query's preliminary e-values moved Lambda: without one the batch keeps the
    /// table's.
    moved: std::sync::atomic::AtomicBool,
}

impl MovedSetUp {
    /// The set-up of the batch of the query `query` among `set_ups`, in the batches' order.
    pub(crate) fn of(set_ups: &[Self], query: usize) -> Option<&Self> {
        let after = set_ups.partition_point(|set_up| set_up.queries.end <= query);
        set_ups
            .get(after)
            .filter(|set_up| set_up.queries.contains(&query))
    }
}

/// The effective lengths of the first valid context of a query batch, `context` of the run's query
/// `query`, at the Lambda that the preliminary e-values moved.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MovedLengths {
    pub(crate) query: usize,
    pub(crate) context: usize,
    pub(crate) lengths: ContextEffLengths,
}

/// One chunk of a context of a query (the context itself up to `MAX_DBSEQ_LEN` letters) in a
/// volume's search: its plan, the ranges that threads took and ended, and what they found.
struct RpsPiece<'a> {
    query: usize,
    context: usize,
    chunk: HardChunk,
    /// Made by the first thread that comes to the piece; `None` where the table is refused
    /// (`RpsFound::searched` has the refusal): one range without a search.
    plan: std::sync::OnceLock<Option<RpsScanPlan<'a>>>,
    taken: std::sync::atomic::AtomicUsize,
    ended: std::sync::atomic::AtomicUsize,
    found: std::sync::Mutex<RpsFound>,
}

/// What the search of a piece has found so far.
#[derive(Default)]
struct RpsFound {
    /// The initial HSPs of each range that has some, in any order.
    ranges: Vec<(usize, Vec<RpsInitHsp>)>,
    /// Whether an extension read what NCBI cannot (`RpsPastRows::overran`).
    overran: bool,
    /// The piece's HSPs or its error, once its last range has ended.
    searched: Option<Result<Vec<BlastpPreliminaryHsp>>>,
}

impl RpsPiece<'_> {
    fn new(query: usize, context: usize, chunk: HardChunk) -> Self {
        Self {
            query,
            context,
            chunk,
            plan: std::sync::OnceLock::new(),
            taken: Default::default(),
            ended: Default::default(),
            found: Default::default(),
        }
    }

    fn results(&self) -> std::sync::MutexGuard<'_, RpsFound> {
        self.found
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

impl RpsRun<'_> {
    /// The queries of each query batch (`batches`), as indexes of `queries`.
    fn batch_queries(&self) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
        debug_assert_eq!(self.batches.iter().sum::<usize>(), self.queries.len());
        let mut start = 0;
        self.batches.iter().map(move |&count| {
            let batch = start..start + count;
            start = batch.end;
            batch
        })
    }

    /// The query's cutoffs; the refusal where the ungapped X-drop (`-xdrop_ungap`) or a scaled
    /// cutoff leaves `i32`. `sum_stats`: the context's cutoff with sum statistics
    /// (`sum_stats_cutoffs`), which lowers the hit cutoff before the scale but not the word
    /// cutoff, which reads `cutoff_score_max`.
    fn cutoffs(
        &self,
        query: &RpsFrame<'_>,
        prelim_space: i64,
        frames: usize,
        scale: f64,
        sum_stats: Option<i32>,
    ) -> Result<RpsCutoffs> {
        let int_scale = scale as i32;
        let x_dropoff = ungapped_x_dropoff(self.x_drop_ungapped_bits, query.kbp_std.lambda, scale)
            .ok_or_else(|| {
                x_drop_overflow(
                    "-xdrop_ungap",
                    self.options.x_drop_ungapped_bits,
                    self.x_drop_ungapped_bits,
                    scale,
                    self.program,
                )
            })?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:926-931
        // (`frames` is 1 for rpsblast, `NUM_FRAMES` for rpstblastn; `prelim_space` the
        // preliminary stage's space, `RpsRun::prelim_spaces`.)
        let evalue_cutoff = EvalueStats::new(self.gumbel, prelim_space / frames as i64).hit_cutoff(
            self.prelim_evalue,
            &self.gapped,
            (query.aa_seq.len() - 2) as i32,
            self.cutoff_subject_length,
        );
        // `cutoff_score_max` and `cutoff_score` at the scale: the cutoff with sum statistics
        // lowers `cutoff_score` alone, before the scale.
        //
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:949-990
        let hit_cutoff_max = evalue_cutoff
            .checked_mul(int_scale)
            .ok_or_else(|| scale_overflow(scale, self.program))?;
        let hit_cutoff = match sum_stats {
            None => hit_cutoff_max,
            Some(cutoff) => evalue_cutoff
                .min(cutoff)
                .checked_mul(int_scale)
                .ok_or_else(|| scale_overflow(scale, self.program))?,
        };
        let gap_trigger = crate::core::x_drop::gap_trigger_raw_score(
            self.gap_trigger_bits,
            query.kbp_std.lambda,
            query.kbp_std.k,
        );
        Ok(RpsCutoffs {
            x_dropoff,
            word_cutoff: gap_trigger
                .checked_mul(int_scale)
                .ok_or_else(|| scale_overflow(scale, self.program))?
                .min(hit_cutoff_max),
            hit_cutoff,
        })
    }

    /// The cutoff with sum statistics of each context of each query (by query, then by context of
    /// its `RpsQuery::frames`; `i32::MAX` for an invalid context): per query batch (`batches`),
    /// `stats::cutoffs::SumStatsCutoffs` with the gapped gap decay over the batch's average
    /// context length (its concatenated length over its number of contexts, as NCBI's `Int4`) and
    /// the unit's `cutoff_subject_length`, stepped once per valid context in order with the
    /// gapped block.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:949-977
    fn sum_stats_cutoffs(&self) -> Vec<Vec<i32>> {
        let mut cutoffs = Vec::with_capacity(self.queries.len());
        for batch in self.batch_queries() {
            let batch = &self.queries[batch];
            let contexts = || batch.iter().flat_map(|query| &query.frames);
            let number = contexts().count();
            let avg_qlen =
                i32::try_from(concatenated_length(contexts()) / number.max(1)).unwrap_or(i32::MAX);
            let mut sum_stats = crate::stats::cutoffs::SumStatsCutoffs::new(
                avg_qlen,
                self.cutoff_subject_length,
                crate::core::link_hsps::BLAST_GAP_DECAY_RATE_GAPPED,
            );
            cutoffs.extend(batch.iter().map(|query| {
                query
                    .frames
                    .iter()
                    .map(|context| {
                        if context.valid {
                            sum_stats.next_valid_context(&self.gapped)
                        } else {
                            i32::MAX
                        }
                    })
                    .collect()
            }));
        }
        cutoffs
    }

    /// The gapped X-drops of the preliminary stage and of the final traceback at the database's
    /// scale (`ext_params->gap_x_dropoff`, `gap_x_dropoff_final`); the refusal where one of
    /// them, or the X-drop of the composition-based redo when it runs
    /// (`gapping_params->x_dropoff`), leaves `i32` (`-xdrop_gap`, `-xdrop_gap_final`). A gapped
    /// X-drop of 0 or below is NCBI's too: the alignment kernels raise it to the gap costs
    /// (`pssm_search::gapalign`, NCBI's `ALIGN_EX`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-469
    /// (`min_lambda` is `lambda`; the
    /// products are `Int4` multiplications.) The redo's X-drop is `RedoRun::x_dropoff_of` of
    /// Lambda over the scaling factor (`s_RescaleSearch`) and the scaled final X-drop
    /// (blast_kappa.c:2375-2383, cited at `RedoRun::new`).
    ///
    /// The kernels then size their memory from the X-drop over the gap extension, in `Int4`
    /// (`kernel_x_drop_fits`); `gap_open` and `gap_extend` are the scaled gap costs. `lambda` is
    /// the smallest gapped Lambda at that set-up (`traceback_set_ups`).
    fn gapped_x_drops(
        &self,
        lambda: f64,
        scale: f64,
        gap_open: i32,
        gap_extend: i32,
    ) -> Result<(i32, i32)> {
        let int_scale = scale as i32;
        let scaled = |raw: i32| {
            if scale > 1.0 {
                raw.checked_mul(int_scale)
            } else {
                Some(raw)
            }
        };
        // An X-drop that the user did not give leaves 32 bits only at an extreme scale: the
        // refusal then names the database's scale.
        let gapped_overflow = || {
            x_drop_overflow(
                "-xdrop_gap",
                self.options.x_drop_gapped_bits,
                self.x_drop_gapped_bits,
                scale,
                self.program,
            )
        };
        let final_overflow = || {
            x_drop_overflow(
                "-xdrop_gap_final",
                self.options.x_drop_final_bits,
                self.x_drop_final_bits,
                scale,
                self.program,
            )
        };
        let raw_gapped = int4_of(self.x_drop_gapped_bits * std::f64::consts::LN_2 / lambda)
            .ok_or_else(gapped_overflow)?;
        let raw_final = int4_of(
            (self.x_drop_final_bits * std::f64::consts::LN_2 / lambda).max(f64::from(raw_gapped)),
        )
        .ok_or_else(final_overflow)?;
        let x_drop_gapped = scaled(raw_gapped).ok_or_else(gapped_overflow)?;
        let x_drop_final = scaled(raw_final).ok_or_else(final_overflow)?;
        // The preliminary stage's kernel runs at every mode; the CBS 0 traceback's (the final
        // X-drop) only without the composition-based redo, whose own gap extension (the costs
        // times 32) keeps its quotient below 2^26.
        let redo = self.sbp.is_some() && self.cbs > 0;
        if !kernel_x_drop_fits(x_drop_gapped, gap_open, gap_extend) {
            return Err(gapped_overflow());
        }
        if !redo && !kernel_x_drop_fits(x_drop_final, gap_open, gap_extend) {
            return Err(final_overflow());
        }
        // The redo converts its X-drop at its own Lambda (`RedoRun::new`);
        // it is checked here, before any search.
        if redo {
            int4_of(RedoRun::x_dropoff_of(
                self.x_drop_final_bits,
                lambda / SCALING_FACTOR,
                x_drop_final,
            ))
            .ok_or_else(final_overflow)?;
        }
        Ok((x_drop_gapped, x_drop_final))
    }

    /// The gapped Lambda after NCBI's first e-value at the scale, which divides the stored Lambda
    /// by the scale and multiplies it back: one rounding step away from the table's at some scales
    /// (BLOSUM62 11/1's 0.267 at 531; BLOSUM45 19/1's at makeprofiledb's own 100). Every later
    /// e-value repeats that step and leaves it there (0.267 at every whole scale up to 2^31 - 1,
    /// every Lambda of the tables at 1 to 20,000), so each reads Lambda over the scale as it was
    /// before.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1862-1895
    fn lambda_after(&self, scale: f64) -> f64 {
        self.gapped.lambda / scale * scale
    }

    /// The batches' traceback set-ups that read a moved Lambda, none where `lambda_after` is the
    /// table's: NCBI sets the traceback of a query batch up again with the gapped Lambdas that the
    /// preliminary stage left. With the Gumbel block its e-values have moved the one of the batch's
    /// first valid context to `lambda_after`; the others keep the table's, whose final X-drop is
    /// `x_drop_final`. The X-drop reads the smallest Lambda of the batch's valid contexts, the
    /// effective lengths each context's own. `gap_open` and `gap_extend` are the scaled gap costs.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback_mt_priv.c:220
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:821-824
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:943-960
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-469
    fn traceback_set_ups(
        &self,
        lambda_after: f64,
        scale: f64,
        (gap_open, gap_extend): (i32, i32),
        x_drop_final: i32,
    ) -> Vec<MovedSetUp> {
        let mut set_ups = Vec::new();
        let lambda = self.gapped.lambda;
        if lambda_after == lambda || self.gumbel.is_none() {
            return set_ups;
        }
        let block = KarlinParams {
            lambda: lambda_after,
            ..self.gapped
        };
        for batch in self.batch_queries() {
            let mut valid = batch.clone().flat_map(|query| {
                let frames = self.queries[query].frames.iter().enumerate();
                frames
                    .filter(|(_, frame)| frame.valid)
                    .map(move |(context, frame)| (query, context, frame.length()))
            });
            let Some((query, context, length)) = valid.next() else {
                continue;
            };
            let smallest = lambda_after < lambda || valid.next().is_none();
            let moved = || -> Result<_> {
                // (NCBI computes no effective lengths for a database length of 0,
                // `RpsUnits::search_space`.)
                let (db_length, db_count) = self.eff_lengths;
                let lengths = (db_length != 0)
                    .then(|| {
                        crate::stats::setup::calc_eff_lengths(
                            length as i64,
                            db_length,
                            db_count,
                            &block,
                            0,
                            self.program,
                        )
                    })
                    .transpose()?;
                let x_drop = if smallest {
                    self.gapped_x_drops(lambda_after, scale, gap_open, gap_extend)?
                        .1
                } else {
                    x_drop_final
                };
                Ok((lengths, x_drop))
            };
            let (lengths, x_drop_final, refused) = match moved() {
                Ok((lengths, x_drop)) => (lengths, x_drop, None),
                Err(refusal) => (None, x_drop_final, Some(refusal)),
            };
            set_ups.push(MovedSetUp {
                queries: batch,
                x_drop_final,
                lengths: lengths.map(|lengths| MovedLengths {
                    query,
                    context,
                    lengths,
                }),
                refused,
                moved: std::sync::atomic::AtomicBool::new(false),
            });
        }
        set_ups
    }

    /// Every query's traced results on the volume `files`, whose profiles' `.psq` letters are
    /// `letters`, in query order, on the scratch of the run's workers (`workers`), or the
    /// volume's refusal before the queries' cutoffs (`refused_volume`): a caller reads them batch
    /// by batch in the order NCBI's search of a batch meets its errors
    /// (`RpsVolumeResults::batches`; the queries search at the same time on several threads).
    pub(crate) fn search_volume(
        &self,
        files: &RpsVolumeFiles,
        letters: &super::volumes::ProfileLetters<'_>,
        pool: &crate::utils::threading::SearchPool<'_>,
        workers: &RpsWorkers,
    ) -> RpsVolumeResults {
        let stop = pool.stop();
        let rows = files.rows();
        let offsets = files.offsets();
        let scale = files.aux.scale;
        // (A whole number of 1 or more, `rps_hooks::rps_search`.)
        if scale > f64::from(i32::MAX) {
            return self.refused_volume(scale_overflow(scale, self.program));
        }
        let int_scale = scale as i32;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:558-563
        let (Some(gap_open), Some(gap_extend)) = (
            files.aux.gap_open.checked_mul(int_scale),
            files.aux.gap_extend.checked_mul(int_scale),
        ) else {
            return self.refused_volume(scale_overflow(scale, self.program));
        };
        // The X-drops at the scale (`gapped_x_drops`, NCBI's `BlastExtensionParametersNew`).
        let x_drops = self.gapped_x_drops(self.gapped.lambda, scale, gap_open, gap_extend);
        let (x_drop_gapped, x_drop_final) = match x_drops {
            Ok(x_drops) => x_drops,
            Err(refusal) => return self.refused_volume(refusal),
        };
        let lambda_after = self.lambda_after(scale);
        let costs = (gap_open, gap_extend);
        let set_ups = self.traceback_set_ups(lambda_after, scale, costs, x_drop_final);
        // Every query's cutoffs, before the search (`BlastHitSavingParametersNew` and
        // `BlastInitialWordParametersNew` set them for the whole batch before its scan); a query
        // whose cutoffs are refused keeps that refusal apart (`RpsVolumeResults::batches` reads it
        // before any search error of its batch) and is not searched.
        //
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1372-1374
        let mut refused: Vec<Option<anyhow::Error>> = Vec::with_capacity(self.queries.len());
        let mut cutoffs: Vec<Vec<RpsCutoffs>> = Vec::with_capacity(self.queries.len());
        // With `-sum_stats true` the hit cutoffs are NCBI's with sum statistics, so that a query
        // is refused where NCBI's preliminary list keeps an HSP (`finish_query`).
        let sum_stats = self.options.sum_stats.then(|| self.sum_stats_cutoffs());
        for (q_idx, query) in self.queries.iter().enumerate() {
            let frames = query.frames.len();
            let frame_cutoffs = |context: usize, frame: &RpsFrame<'_>, prelim_space: i64| {
                if frame.valid {
                    let sum_stats = sum_stats.as_ref().map(|cutoffs| cutoffs[q_idx][context]);
                    self.cutoffs(frame, prelim_space, frames, scale, sum_stats)
                } else {
                    Ok(RpsCutoffs {
                        x_dropoff: 0,
                        word_cutoff: 0,
                        hit_cutoff: 0,
                    })
                }
            };
            // The preliminary stage's spaces are the contexts' own (`search_space`) unless the run
            // has its own (`prelim_spaces`).
            let frames = match self.prelim_spaces {
                None => query
                    .frames
                    .iter()
                    .enumerate()
                    .map(|(context, frame)| frame_cutoffs(context, frame, frame.search_space))
                    .collect::<Result<Vec<_>>>(),
                Some(spaces) => query
                    .frames
                    .iter()
                    .zip(&spaces[q_idx * frames..])
                    .enumerate()
                    .map(|(context, (frame, &space))| frame_cutoffs(context, frame, space))
                    .collect::<Result<Vec<_>>>(),
            };
            match frames {
                Ok(frames) => {
                    cutoffs.push(frames);
                    refused.push(None);
                }
                Err(refusal) => {
                    cutoffs.push(Vec::new());
                    refused.push(Some(refusal));
                }
            }
        }
        // Each searched query's result (`None` for a query refused at its cutoffs).
        let mut results: Vec<std::sync::Mutex<Option<Result<RpsTraced>>>> = self
            .queries
            .iter()
            .map(|_| std::sync::Mutex::new(None))
            .collect();
        let redo = self.sbp.filter(|_| self.cbs > 0).map(|sbp| RpsRedoParams {
            files,
            sbp,
            matrix: self.matrix,
            gap_open: files.aux.gap_open,
            gap_extend: files.aux.gap_extend,
            x_drop_final_bits: self.x_drop_final_bits,
            smith_waterman: self.options.use_sw_tback,
            program: self.program,
        });
        let traceback = RpsTraceback {
            rows,
            offsets,
            // Only the traceback without the redo reads it (`RpsTraceback::row_after`).
            row_after_rows: redo
                .is_none()
                .then(|| super::profile::RowAfter::new(files.row_after_rows())),
            letters,
            alphabet: files.alphabet,
            scale,
            karlin_k: &files.aux.karlin_k,
            gap_open,
            gap_extend,
            x_drop_final,
            set_ups,
            matrix: self.matrix,
            gapped: self.gapped,
            expect_value: self.evalue,
            hitlist_size: self.hitlist_size,
            redo,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:874-891
            lambda_after,
            start_lambda: if self.gumbel.is_some() {
                lambda_after
            } else {
                self.gapped.lambda
            },
            program: self.program,
        };
        let prelim_karlin = KarlinParams {
            lambda: self.gapped.lambda / scale,
            ..self.gapped
        };
        // `ADAPTIVE_CBS`: the close of the volume's stream trims each query's preliminary hit
        // list (`BlastHSPCBSStreamClose`, blast_traceback.c:1839-1846; `core::blast_hspstream`).
        let cbs_close =
            crate::core::blast_hspstream::adaptive_cbs_close(self.cbs > 0, self.hitlist_size);
        // The concatenated length `Lc` of the volume's unit, NCBI's `query->length` of the
        // search: the length of the diagonal table (`wordfinder::RpsScanShape::new`), the bound of
        // the extensions to the right (`RpsRows`, within 0 and the rows) and the end of the
        // interval tree (`RpsPrelim::concat_length`). Where `Lc` is above the rows the extensions
        // read NCBI's row after the rows (`RpsRows::past`, `RpsVolumeFiles::row_after_rows`), and
        // one that reads what NCBI cannot is LOSAT's refusal (`RpsPastRows::overran`).
        let concat_length = self.concat_length;
        let extension_length = concat_length.clamp(0, rows.len() as i32) as usize;
        let past_row =
            (i64::from(concat_length) > rows.len() as i64).then(|| files.row_after_rows());
        let scores = letters.score_check(files);
        let cells = letters.cell_check(files);
        let shape = RpsScanShape::new(
            rows.len(),
            concat_length,
            self.window,
            RpsRangeSizes::SEARCH,
        );
        // The preliminary stage of one context of a query (NCBI's frame loop: each context
        // scanned as a subject with its own cutoffs), whose extensions have no row past the rows
        // (`search_piece` adds it).
        let prelim_of = |q_idx: usize, context: usize| -> RpsPrelim<'_> {
            let frame = &self.queries[q_idx].frames[context];
            let cutoffs = &cutoffs[q_idx][context];
            RpsPrelim {
                word: RpsWordParams {
                    rows: RpsRows {
                        rows,
                        length: extension_length,
                        past: None,
                    },
                    window: self.window,
                    cutoff: cutoffs.word_cutoff,
                    dropoff: cutoffs.x_dropoff,
                    stop,
                },
                rows,
                offsets,
                scores,
                concat_length,
                gap_open,
                gap_extend,
                x_drop_gapped,
                hit_cutoff: cutoffs.hit_cutoff,
                karlin: prelim_karlin,
                stats: frame.stats(self.gumbel),
                prelim_evalue: self.prelim_evalue,
                prelim_hitlist_size: self.prelim_hitlist_size,
                query_index: q_idx as u32,
                program: self.program,
            }
        };
        // The pieces of the volume's search: each valid context of each query whose cutoffs exist
        // (a context above `MAX_DBSEQ_LEN` letters in its chunks), query by query in the context
        // order. A piece's search reads nothing that another one writes: the diagonal table's
        // entries of earlier ranges read as empty (`wordfinder.rs`).
        let mut pieces: Vec<RpsPiece<'_>> = Vec::new();
        let mut first_piece = Vec::with_capacity(self.queries.len() + 1);
        let mut remaining = Vec::with_capacity(self.queries.len());
        let mut ranges = 0usize;
        for (q_idx, query) in self.queries.iter().enumerate() {
            first_piece.push(pieces.len());
            if refused[q_idx].is_none() {
                for (context, frame) in query.frames.iter().enumerate() {
                    if frame.valid {
                        let chunks = context_chunks(frame.length());
                        let chunks = chunks.expect("a context's letters are an Int4");
                        for chunk in chunks {
                            ranges += shape.most_ranges(chunk.letters());
                            pieces.push(RpsPiece::new(q_idx, context, chunk));
                        }
                    }
                }
                if pieces.len() == first_piece[q_idx] {
                    *results[q_idx]
                        .get_mut()
                        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(Ok(RpsTraced {
                        hit_list: None,
                        k_mark: None,
                    }));
                }
            }
            let count = pieces.len() - first_piece[q_idx];
            remaining.push(std::sync::atomic::AtomicUsize::new(count));
        }
        first_piece.push(pieces.len());
        let shares = ProfileShares {
            pool,
            free: &workers.profiles,
        };
        // The rest of a query's search on this volume, run by the worker that searched its last
        // context: its contexts' HSPs concatenated in the context order (`Blast_HSPListAppend`
        // of NCBI's frame loop), the e-values, the reap and the collector (`finish`), then the
        // traceback. A context whose search failed gives the query its error, the first in the
        // context order (where NCBI's loop, and the search before PS12s, stopped); else a
        // combined list that keeps an HSP meets, with `-sum_stats true`, LOSAT's refusal of the
        // links that NCBI makes in place of the e-values (`sum_stats_refusal`).
        //
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:844-891
        let finish_query = |scratch: &mut RpsScratch, q_idx: usize| -> Result<RpsTraced> {
            let query = &self.queries[q_idx];
            let none = RpsTraced {
                hit_list: None,
                k_mark: None,
            };
            let mut combined = std::mem::take(&mut scratch.prelim.combined);
            combined.clear();
            let mut failed = None;
            let of_query = &pieces[first_piece[q_idx]..first_piece[q_idx + 1]];
            for chunks in of_query.chunk_by(|a, b| a.context == b.context) {
                let context = chunks[0].context;
                // A refused cell of the table comes before what the context's other chunks give.
                let refused = |piece: &RpsPiece<'_>| matches!(piece.plan.get(), Some(None));
                let first = chunks.iter().position(refused).unwrap_or(0);
                let searched = chunks[first..].iter().map(|piece| {
                    let searched = piece.results().searched.take();
                    let searched =
                        searched.expect("each piece of a query is searched before it is finished");
                    (&piece.chunk, searched)
                });
                let frame = query.frames[context].frame;
                if failed.is_none() {
                    failed = join_chunks(&mut combined, frame, self.program, searched).err();
                }
            }
            let last = of_query.last().map_or(0, |piece| piece.context);
            // A list that has an HSP here gets e-values, which move Lambda (blast_engine.c:874-891),
            // whether or not they keep it.
            let moved = MovedSetUp::of(&traceback.set_ups, q_idx).filter(|_| !combined.is_empty());
            let finished = match failed {
                Some(error) => Err(error),
                None if self.options.sum_stats && !combined.is_empty() => {
                    Err(sum_stats_refusal(self.program))
                }
                None => {
                    let prelim = prelim_of(q_idx, last);
                    Ok(prelim.finish(&mut combined, query.stat_length()))
                }
            };
            combined.clear();
            scratch.prelim.combined = combined;
            let finished = finished?;
            if let Some(set_up) = moved {
                if let Some(refusal) = &set_up.refused {
                    return Err(anyhow::anyhow!("{refusal}"));
                }
                set_up
                    .moved
                    .store(true, std::sync::atomic::Ordering::Relaxed);
            }
            let Some(mut lists) = finished else {
                return Ok(none);
            };
            if cbs_close {
                lists.cbs_close_trim(self.hitlist_size);
            }
            let mut traced = traceback.trace_query(
                lists,
                query,
                q_idx as u32,
                self.gumbel,
                shares,
                &mut scratch.trace,
            )?;
            if let Some(hit_list) = traced.hit_list.as_mut() {
                if query
                    .frames
                    .iter()
                    .any(|frame| frame.aa_seq_nomask.is_some())
                {
                    formatter_identities(hit_list, query, |oid| letters.of(oid))?;
                }
                finish_volume_list(
                    hit_list,
                    self.options.max_hsps_per_subject,
                    self.options.query_cov_hsp_perc,
                    query,
                    self.hitlist_size,
                    self.sorts_results,
                );
                crate::algorithm::blastp::hsp::hit_list_to_seqalign_scores(hit_list);
                // The list leaves with an exact array; the one it grew in stays the worker's.
                scratch.trace.keep_exact(hit_list);
            }
            Ok(traced)
        };
        // The ranges of one piece that no other thread has taken; the thread that ends the last
        // one finishes the piece, and the query with its last piece, so a query's preliminary HSPs
        // live only while the query is in flight.
        let search_piece = |scratch: &mut RpsScratch, index: usize| {
            use std::sync::atomic::Ordering;
            let piece = &pieces[index];
            let (q_idx, context) = (piece.query, piece.context);
            let frame = &self.queries[q_idx].frames[context];
            let subject_seq = chunk_letters(&frame.aa_seq[1..], &piece.chunk);
            let subject = &subject_seq[..subject_seq.len() - 1];
            let plan = piece.plan.get_or_init(|| match cells.table_for(subject) {
                Ok(table) => Some(RpsScanPlan::new(shape, table, cells.file_table(), subject)),
                Err(refusal) => {
                    piece.results().searched = Some(Err(refusal));
                    None
                }
            });
            let ranges = plan.as_ref().map_or(1, |plan| plan.ranges);
            loop {
                let range = piece.taken.fetch_add(1, Ordering::Relaxed);
                if range >= ranges {
                    return;
                }
                // Once the caller asked to stop, a range is taken and left empty (the results are
                // dropped, `rps_hooks::rps_search`, `rpstblastn::search`).
                if let Some(plan) = plan.as_ref().filter(|_| !stop.asked()) {
                    #[cfg(test)]
                    stop.note("rps units");
                    // One for each range, with its flag.
                    let past = past_row.as_ref().map(|row| RpsPastRows {
                        row,
                        concat_length,
                        overran: std::sync::atomic::AtomicBool::new(false),
                    });
                    let mut prelim = prelim_of(q_idx, context);
                    prelim.word.rows.past = past.as_ref();
                    let hsps =
                        prelim.search_range(&mut scratch.prelim, plan, (index, range), subject);
                    let overran = past.is_some_and(|past| past.overran.into_inner());
                    if overran || !hsps.is_empty() {
                        let mut found = piece.results();
                        found.overran |= overran;
                        found.ranges.push((range, hsps));
                    }
                }
                if piece.ended.fetch_add(1, Ordering::AcqRel) + 1 < ranges {
                    continue;
                }
                // Out of line, as the query's rest below: the scan's registers and stack slots do
                // not depend on that code. A change there had made the scan's branches mispredict
                // 3-4 % more (CDD searches 0.9-1.3 % slower; series PR, item PS10e).
                out_of_line(|| {
                    let found = std::mem::take(&mut *piece.results());
                    let searched = found.searched.unwrap_or_else(|| {
                        let mut ranges = found.ranges;
                        ranges.sort_unstable_by_key(|&(range, _)| range);
                        let mut hsps: Vec<RpsInitHsp> =
                            ranges.into_iter().flat_map(|(_, hsps)| hsps).collect();
                        prelim_of(q_idx, context).finish_chunk(
                            shares,
                            &mut hsps,
                            found.overran,
                            subject_seq,
                            frame.frame,
                        )
                    });
                    piece.results().searched = Some(searched);
                });
                if remaining[q_idx].fetch_sub(1, Ordering::AcqRel) == 1 {
                    let traced = out_of_line(|| finish_query(scratch, q_idx));
                    *results[q_idx]
                        .lock()
                        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(traced);
                }
                return;
            }
        };
        // What one thread does: pieces that no thread has begun, then what others have left of
        // theirs.
        let next = std::sync::atomic::AtomicUsize::new(0);
        let work = |scratch: &mut RpsScratch| {
            scratch.prelim.word.start_volume();
            loop {
                let index = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if index >= pieces.len() {
                    break;
                }
                search_piece(scratch, index);
            }
            for index in 0..pieces.len() {
                search_piece(scratch, index);
            }
        };
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        {
            // (In the pool also with a single range: its query's profiles are shared out there.)
            let active = pool.threads().min(ranges);
            if pool.enabled() && active > 0 {
                use rayon::prelude::*;
                pool.install(|| {
                    (0..active)
                        .into_par_iter()
                        .with_max_len(1)
                        .for_each(|_| workers.with(work));
                });
                return take_results(refused, results, self.first_valid(), traceback.set_ups);
            }
        }
        let _ = ranges;
        // Without a pool the caller's thread does everything.
        if !pieces.is_empty() {
            workers.with(work);
        }
        take_results(refused, results, self.first_valid(), traceback.set_ups)
    }

    /// The volume's results where LOSAT refuses its search before any query's cutoffs (the
    /// unit's concatenated length, `rps_hooks::rps_search`; RPSTBLASTN's `-ungapped`,
    /// `TranslatedRpsSearch::check_options`; the scale, the gap costs times the scale and the
    /// X-drops at it, `search_volume`): nothing is searched, a query without a valid context gets
    /// no hits (its traced lists empty, as the search gives it), and the refusal goes to the
    /// first batch with a valid query (`RpsVolumeResults::batches`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:853-877
    /// (NCBI checks a batch's score block before its search: a batch whose queries are all
    /// invalid is not searched, so it never reaches these steps.)
    #[cold]
    #[inline(never)]
    pub(crate) fn refused_volume(&self, refusal: anyhow::Error) -> RpsVolumeResults {
        RpsVolumeResults {
            refused: self.queries.iter().map(|_| None).collect(),
            set_up: Some(refusal),
            searched: self
                .queries
                .iter()
                .map(|query| {
                    (!query.frames.iter().any(|frame| frame.valid)).then_some(Ok(RpsTraced {
                        hit_list: None,
                        k_mark: None,
                    }))
                })
                .collect(),
            first_valid: self.first_valid(),
            set_ups: Vec::new(),
        }
    }

    /// The first query with a valid context: its batch is the first one NCBI searches, which
    /// meets the volume's refusals (`RpsVolumeResults::batches`).
    fn first_valid(&self) -> Option<usize> {
        self.queries
            .iter()
            .position(|query| query.frames.iter().any(|frame| frame.valid))
    }
}

/// A volume's search of a run's queries (`RpsRun::search_volume`), read query batch by query
/// batch (`batches`) in the order NCBI's search of one batch meets its errors.
pub(crate) struct RpsVolumeResults {
    /// Each query's refusal of its cutoffs (`None` where they exist).
    refused: Vec<Option<anyhow::Error>>,
    /// The volume's refusal before the queries' cutoffs (`RpsRun::refused_volume`): no query was
    /// searched.
    set_up: Option<anyhow::Error>,
    /// Each searched query's result: its traced lists, or the first error of its search (`None`
    /// for a query that was not searched).
    searched: Vec<Option<Result<RpsTraced>>>,
    /// The first query with a valid context (`RpsRun::first_valid`), whose batch meets the
    /// volume's refusals; `None` where no query has one.
    first_valid: Option<usize>,
    /// The batches' traceback set-ups at the moved Lambda (`RpsRun::traceback_set_ups`).
    set_ups: Vec<MovedSetUp>,
}

impl RpsVolumeResults {
    /// The effective lengths that the reports print where the traceback's set-up of a batch
    /// computed them at the Lambda that its preliminary e-values moved, batch after batch.
    pub(crate) fn moved_lengths(&self) -> Vec<MovedLengths> {
        (self.set_ups.iter())
            .filter(|set_up| set_up.moved.load(std::sync::atomic::Ordering::Relaxed))
            .filter_map(|set_up| set_up.lengths)
            .collect()
    }

    /// The results of the query batches whose numbers of queries are `spans`, in query order:
    /// each batch's traced lists, up to the first batch that fails, whose error ends the list.
    /// A batch's error is the first refusal of its queries' cutoffs (NCBI sets the cutoffs of the
    /// whole batch before its scan, `search_volume`), else the first error of its queries'
    /// searches in query order (the queries search at the same time). The batch of the first
    /// valid query, the first one NCBI searches, meets the volume's refusal before the cutoffs
    /// first (`RpsRun::refused_volume`); a run without a valid query never meets it (NCBI
    /// searches no batch of invalid queries only).
    pub(crate) fn batches(self, spans: &[usize]) -> Vec<Result<Vec<RpsTraced>>> {
        let Self {
            refused,
            mut set_up,
            searched,
            first_valid,
            set_ups: _,
        } = self;
        let mut refused = refused.into_iter();
        let mut searched = searched.into_iter();
        let mut batches = Vec::with_capacity(spans.len());
        let mut start = 0;
        for &count in spans {
            // The volume's refusal where the batch holds the first valid query.
            let before_cutoffs =
                if first_valid.is_some_and(|query| (start..start + count).contains(&query)) {
                    set_up.take()
                } else {
                    None
                };
            start += count;
            // The batch's refusals are all consumed: the next batch never reads them.
            let first_refusal = refused
                .by_ref()
                .take(count)
                .fold(None, |first, refusal| first.or(refusal));
            let results: Vec<Option<Result<RpsTraced>>> = searched.by_ref().take(count).collect();
            let batch = match before_cutoffs.or(first_refusal) {
                Some(refusal) => Err(refusal),
                None => results
                    .into_iter()
                    .map(|result| result.expect("a query whose cutoffs exist is searched"))
                    .collect(),
            };
            let failed = batch.is_err();
            batches.push(batch);
            if failed {
                break;
            }
        }
        batches
    }

    /// The results of the run's queries as one batch (`batches`), for the tests of the order of
    /// the errors.
    #[cfg(test)]
    pub(crate) fn all(self) -> Result<Vec<RpsTraced>> {
        let count = self.refused.len();
        self.batches(&[count])
            .pop()
            .expect("one batch has its result")
    }
}

/// Every query's result of a volume's search, in query order, the first query with a valid context
/// `first_valid` and the batches' set-ups `set_ups` (`RpsVolumeResults`).
fn take_results(
    refused: Vec<Option<anyhow::Error>>,
    results: Vec<std::sync::Mutex<Option<Result<RpsTraced>>>>,
    first_valid: Option<usize>,
    set_ups: Vec<MovedSetUp>,
) -> RpsVolumeResults {
    let searched = results
        .into_iter()
        .zip(&refused)
        .map(|(result, refusal)| {
            let result = result
                .into_inner()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            match refusal {
                Some(_) => None,
                None => Some(result.expect("every searched query of the volume has its result")),
            }
        })
        .collect();
    RpsVolumeResults {
        refused,
        set_up: None,
        searched,
        first_valid,
        set_ups,
    }
}

/// The scratch of one worker of an RPS search: its preliminary stage's (the word finder's
/// diagonal table, buckets and list of words) and its traceback's.
#[derive(Default)]
struct RpsScratch {
    prelim: RpsPrelimScratch,
    trace: RpsTraceScratch,
}

/// The scratches of a run's workers (series PR, item PS12s, D3), of the ranges and of the profiles
/// apart: handed out from free lists, so that there are never more of each than the pool has
/// threads (one that waits for the last profiles of its query may start another range), and kept
/// from volume to volume inside one search, where each volume would otherwise allocate and fault
/// in its own. A worker's holds the diagonal table and the hits of one range of a query
/// (`RpsRangeSizes`), whatever the volume and the query. A search's values do not depend on what
/// its scratch held before (`wordfinder.rs`).
pub(crate) struct RpsWorkers {
    ranges: FreeList<RpsScratch>,
    profiles: FreeList<RpsProfileScratch>,
}

impl RpsWorkers {
    /// Empty free lists.
    pub(crate) fn new(_threads: usize) -> Self {
        Self {
            ranges: FreeList::new(),
            profiles: FreeList::new(),
        }
    }

    /// Runs `work` on a worker's scratch.
    fn with<T>(&self, work: impl FnOnce(&mut RpsScratch) -> T) -> T {
        work(self.ranges.hold().scratch())
    }
}

/// What the RPS searches of one database keep from search to search (series PR, item PS13a:
/// deltablast's domain search searches each query batch of its run, `blast_engine::delta_hooks`;
/// rpstblastn each window of query batches; the library's batches and sessions both RPS programs):
/// the set-up of the volumes, which keeps what the searches have checked of each volume's files
/// until one of them changes (`RpsVolumeSetup::open`). Worker scratches (`RpsWorkers`) live only
/// for the duration of each RPS search and are dropped before the main `-db` search or report
/// prefetch, matching NCBI's `x_FindDomainHits` lifetime. The volumes' mappings are each search's
/// own, as NCBI maps the files for each search (`CSetupFactory::CreateRpsStructures`): their pages
/// leave the resident set when the search ends.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-83
#[derive(Default)]
pub(crate) struct RpsRunState {
    pub(crate) setup: Option<super::volumes::RpsVolumeSetup>,
}

/// The gapped K that the outfmt 0 footer of each query prints: for the first query of a batch,
/// `RPS_K_MULT` times the `.aux` K of the last list the batch's traceback reads, else the
/// table's K; every other query prints the table's K. Where the stream sorts by score
/// (`by_score`: rpsblast with composition-based statistics, `stream_lists`) the lists are read
/// query by query in the order of `s_EvalueCompareHSPLists` and each writes the K (the mark is
/// that of the last query that has one); else the lists of the batch are read by ordinal id
/// (the mark is the highest): without composition-based statistics only those whose rescaled
/// PSSM exists write it, and with them (rpstblastn's redo) each does.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1234-1235
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:292-298
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:98-103
/// The traceback writes only `kbp_gap[0]`, the first query's (`PR/STATE.md` point 1, checked on
/// the survey's 39 outfmt 0 reports); an invalid query has no Karlin block in its footer.
pub(crate) fn batch_gapped_k(
    batches: &[std::ops::Range<usize>],
    k_marks: &[Option<u32>],
    karlin_k: &[f64],
    table_k: f64,
    by_score: bool,
) -> Vec<f64> {
    let mut gapped_k = vec![table_k; k_marks.len()];
    for batch in batches {
        if batch.is_empty() {
            continue;
        }
        let marks = &k_marks[batch.clone()];
        let mark = if by_score {
            marks.iter().flatten().next_back()
        } else {
            marks.iter().flatten().max()
        };
        if let Some(mark) = mark {
            gapped_k[batch.start] = RPS_K_MULT * karlin_k[*mark as usize];
        }
    }
    gapped_k
}

/// A volume's final hit list of a query: the filters (`-max_hsps`, `-qcov_hsp_perc`), then the
/// list sorted by E-value where the unit's total length is above 0 (`sorts_results`; the
/// traceback sorted it before the filters, `traceback::RpsTraceback::trace_query`,
/// blast_traceback.c:1306) and cut to the hit list size, before the volumes are merged.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1763-1777
fn finish_volume_list(
    hit_list: &mut crate::algorithm::blastp::hsp::BlastpHitList,
    max_hsps: usize,
    query_cov_hsp_perc: f64,
    query: &RpsQuery<'_>,
    hitlist_size: usize,
    sorts_results: bool,
) {
    filter_results(hit_list, max_hsps, query_cov_hsp_perc, |frame| {
        query.context(frame).first_query_length
    });
    if sorts_results {
        hit_list.sort_by_evalue();
    }
    hit_list.prune_by_size(hitlist_size);
}

#[cfg(test)]
#[path = "engine_tests.rs"]
mod tests;
