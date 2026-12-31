//! EXPERIMENT (LOSAT_X_PAIRPARNA): the one-hit seed stage of
//! one subject chunk searched with a table that is not two-stage (a lookup width equal to the
//! word size: `-task blastn-short`'s word 7, and word sizes 4 to 8 with a large enough query,
//! `coordination.rs` `LookupShape::of`), with the subject scan cut into strips that the
//! threads of the search pool scan, and the diagonal-hash fold done in the original pair
//! order (by the owner, or split by diagonal-hash bucket over the pool with
//! LOSAT_X_PAIRPARFOLD, `x_pair_seed_part.rs`). The scheduling (`plan_strips`, `run_strips`,
//! `part::seed_stage_part`) and the scan kernels (`scan_kernel`) are those of
//! PAIRPAR in the parent module.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
//!
//! The reference for these tables is `scan_na_lookup` (`na_scan.rs`), which `run.rs` calls after
//! `if two_stage_lookup_ref.is_none()` ("Original lookup method") when this module declines the
//! chunk: one call of `scan_subject_kmers_with_ranges` with `word_length == lut_word_length`, and
//! per pair of a lookup hit the diagonal, the `last_hit` test, the bound of the seeds and the
//! context of the query offset, the ungapped extension on the context's own query slice, the cutoff,
//! `x_push_ungapped` and the diagonal-hash insert. Phase 1, on any thread
//! (`scan_strip_na`): the same scan kernel on one strip of a scan range with the `s_range` of
//! the whole range; every lookup hit of a word in the table's order, each pair a `Seed` (its
//! context not looked up; no bounds test and no word extension: the reference has none for these
//! tables). Phase 2 (`fold_na`): the seeds of
//! strip 0, 1, 2, ... in that order go through a statement-for-statement copy of the rest of
//! the reference for one-hit mode with the diagonal hash, on the real `diag_hash` and
//! `ungapped_hits` (or, with LOSAT_X_PAIRPARFOLD, a partition's seeds on that partition's
//! table; the parent's argument in `x_pair_seed_part.rs` holds for this fold unchanged: it
//! reads and changes only its seed's bucket, appends to the hit list, and reads the inputs
//! otherwise). So every decision and every state change is the reference's, whatever the
//! number of threads and strips.
//!
//! Scope (anything else returns `false`, and the reference code runs): no two-stage table,
//! the diagonal hash (query longer than 8000), `window_size == 0` (one hit), `scan_range ==
//! 0`, no debug, trace or window diagnostics, a subject (masked or not: the strips cover its
//! scan ranges) searched on a pool of two threads or more, with one idle thread or more to help
//! (the parent's `has_helpers`, EXPERIMENT LOSAT_X_BNUNITS).
//!
//! Strip size: a lookup hit is a seed here (no word extension filters it), about 100 per
//! subject offset for 30,000 24-mers against a 3 Mb genome (297.7 M pairs), so the strips are
//! small: `STRIPS_PER_THREAD` x max(threads, 4) strips, of at least 512 offsets
//! (`plan_strips`), and the helpers may scan at most `AHEAD_PER_THREAD` strips per thread past
//! the slowest fold. On that input a strip has 512 offsets (about 51 k seeds, 0.8 MB) from 12
//! threads on and 1,465 offsets (about 2.3 MB) at 4 threads; the seeds in flight stay at about
//! (`AHEAD_PER_THREAD` + 1) x threads strips.

use super::super::query_batches::{BatchQuery, StageHashes, TableBatches};
use super::super::x_bnunits::ScanPoint;
use super::super::x_diag_lv;
use super::super::{BlastnTiming, DiagHashTable, QueryContext, QueryContextIndex, UngappedHit};
use super::{
    part, plan_strips, pool_threads, run_strips, scan_kernel, Cut, FoldCounts, FoldScratch,
    PartScratch, Resume, Seed, SeedOut, StageStats, StripJob,
};
use crate::algorithm::blastn::extension::UngappedData;
use crate::algorithm::blastn::lookup::{NaLookupTable, PvDirectLookup};
use crate::algorithm::blastn::x_ungap_count::{Flanks, SeedBound, SeedFate, SeedThresholds};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

/// No NCBI counterpart: reads LOSAT_X_PAIRPARNA once (a strict-set switch: on unless it is `0`);
/// it does not change any value NCBI computes.
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_PAIRPARNA"))
}

/// No NCBI counterpart (scheduling only): the strips per thread asked of `plan_strips` (its
/// 512-offset minimum decides for a subject of up to 512 x this x threads offsets), and the
/// strips per thread that the helpers may scan past the slowest fold.
const STRIPS_PER_THREAD: usize = 512;
const AHEAD_PER_THREAD: usize = 2;

// No NCBI counterpart: counters of LOSAT_TIMING (scheduling only).
static X_CHUNKS: AtomicU64 = AtomicU64::new(0);
static X_STRIPS: AtomicU64 = AtomicU64::new(0);
static X_SEEDS: AtomicU64 = AtomicU64::new(0);
static X_SKIPPED: AtomicU64 = AtomicU64::new(0);
static X_FOLD_NS: AtomicU64 = AtomicU64::new(0);
static X_OWNER_SCAN_NS: AtomicU64 = AtomicU64::new(0);
static X_WAIT_NS: AtomicU64 = AtomicU64::new(0);

/// The inputs of the seed stage of one subject chunk with a table that is not two-stage,
/// borrowed from `prelim_subject::prelim_chunk_hits` (the same names as there; `word_length` is
/// its `safe_k`, the word length and the lookup word length of these tables).
pub(in super::super) struct NaInputs<'a> {
    pub(in super::super) pv_direct_lookup: Option<&'a PvDirectLookup>,
    pub(in super::super) na_lookup: Option<&'a NaLookupTable>,
    pub(in super::super) use_direct_lookup: bool,
    pub(in super::super) word_length: usize,
    pub(in super::super) search_seq_packed: &'a [u8],
    pub(in super::super) s_len: usize,
    pub(in super::super) subject_seq_ranges: &'a [(i32, i32)],
    pub(in super::super) subject_masked: bool,
    pub(in super::super) scan_step: usize,
    pub(in super::super) query_context_index: &'a QueryContextIndex,
    pub(in super::super) query_contexts: &'a [QueryContext],
    /// The NCBI batches whose queries the lookup table holds (`query_batches.rs`).
    pub(in super::super) query_batches: &'a TableBatches,
    pub(in super::super) encoded_query_concat_blastna: &'a [u8],
    pub(in super::super) cutoff_scores: &'a [i32],
    pub(in super::super) x_dropoff_scores: &'a [i32],
    pub(in super::super) reduced_cutoff_scores: &'a [i32],
    pub(in super::super) score_matrix: &'a [i32; 256],
    pub(in super::super) nucl_score_table: &'a [i32; 256],
    /// `ScanBatch::exact_ungapped` (matrix-only scoring or a word shorter than 11 letters).
    pub(in super::super) exact_ungapped: bool,
    /// `ScanBatch::seed_bound` (LOSAT_X_BNSEEDBOUND, `x_ungap_count::SeedBound`).
    pub(in super::super) seed_bound: Option<&'a SeedBound>,
    /// `ScanBatch::seed_batch` (LOSAT_X_BNFLANKS, `SeedBound::batch_thresholds`).
    pub(in super::super) seed_batch: Option<SeedThresholds>,
    pub(in super::super) diag_offset: isize,
    pub(in super::super) diag_hash_window: i32,
    pub(in super::super) use_array_indexing: bool,
    pub(in super::super) window_size: usize,
    pub(in super::super) scan_range: usize,
    pub(in super::super) diagnostics: bool,
    /// EXPERIMENT (LOSAT_X_BNUNITS): the offers of the subject's claimants and the
    /// tokens of the idle threads that help the stage (`Inputs::helpers`).
    pub(in super::super) helpers: Option<&'a crate::utils::threading::XHelpers<'a>>,
    pub(in super::super) timing: Option<&'a BlastnTiming>,
    /// The point of the chunk's scan where the stage starts: `ScanPoint::START`, the whole
    /// chunk. EXPERIMENT (LOSAT_X_BNUNITS): a later point takes the rest of a chunk
    /// whose reference scan (`scan_na_lookup` with a hook) stopped there, on the table and hits
    /// that scan left (`plan_strips` cuts only what remains).
    pub(in super::super) from: ScanPoint,
}

impl NaInputs<'_> {
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:41-79
    /// The reference's lookup of a word: the presence-vector direct table for word sizes up to
    /// 13, the Na table otherwise.
    #[inline(always)]
    fn hits(&self, kmer: u64) -> &[u32] {
        if self.use_direct_lookup {
            self.pv_direct_lookup
                .map(|pv_dl| pv_dl.get_hits_checked(kmer))
                .unwrap_or(&[])
        } else {
            self.na_lookup
                .map(|na_lt| na_lt.get_hits_checked(kmer))
                .unwrap_or(&[])
        }
    }

    /// The letters that the extensions of the seeds of `context_idx` read.
    #[inline(always)]
    fn query<const SEVERAL: bool>(&self, context_idx: usize) -> BatchQuery<'_> {
        BatchQuery::of::<SEVERAL>(
            self.query_batches,
            self.encoded_query_concat_blastna,
            context_idx,
        )
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// `na_scan::seed_rejected` of these inputs (LOSAT_X_BNSEEDBOUND).
    #[inline(never)]
    fn seed_rejected<const SEVERAL: bool>(
        &self,
        q_off: usize,
        s_off: usize,
        context_idx: usize,
        cutoff: i32,
    ) -> bool {
        self.seed_bound.is_some_and(|bound| {
            self.query::<SEVERAL>(context_idx).rejects(
                bound,
                self.search_seq_packed,
                q_off,
                s_off,
                self.s_len,
                self.x_dropoff_scores[context_idx],
                cutoff,
            )
        })
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:907-921
    /// `na_scan::extend_seed` of these inputs.
    #[inline(never)]
    fn extend_seed<const SEVERAL: bool>(
        &self,
        q_off: usize,
        s_off: usize,
        context_idx: usize,
    ) -> UngappedData {
        let query = self.query::<SEVERAL>(context_idx);
        let x_dropoff = self.x_dropoff_scores[context_idx];
        if self.exact_ungapped {
            query.extend_counted_seed(
                self.search_seq_packed,
                q_off,
                s_off,
                self.s_len,
                x_dropoff,
                self.score_matrix,
                self.seed_bound,
            )
        } else {
            query.extend_approx(
                self.search_seq_packed,
                q_off,
                s_off,
                s_off + self.word_length,
                self.s_len,
                x_dropoff,
                self.nucl_score_table,
                self.reduced_cutoff_scores[context_idx],
                self.score_matrix,
            )
        }
    }
}

/// No NCBI counterpart: whether a chunk is in the scope of this module (see the module
/// comment).
fn in_scope(x: &NaInputs<'_>) -> bool {
    scope(
        x.use_array_indexing,
        x.window_size,
        x.scan_range,
        x.diagnostics,
    )
}

/// No NCBI counterpart: the test of `in_scope` on the values of `NaInputs` (their names).
#[inline(always)]
fn scope(
    use_array_indexing: bool,
    window_size: usize,
    scan_range: usize,
    diagnostics: bool,
) -> bool {
    !use_array_indexing && window_size == 0 && scan_range == 0 && !diagnostics
}

/// No NCBI counterpart (scheduling only): whether `prelim_subject::prelim_chunk_hits` calls `run`
/// for a chunk with these inputs (the names of `NaInputs`), asked before it builds `NaInputs`:
/// `run`'s tests before its helpers (the switch, `scope` and a pool of two threads or more), so a
/// chunk that `run` would send back at once costs neither the inputs nor the call. Such a chunk
/// records the reference side of LOSAT_X_PAIRPARNA here (while the switch is on), as `run` recorded
/// it, when the run records (`ScanBatch::x_reach_recording`: a test, no call).
#[inline(always)]
pub(in super::super) fn wants(
    use_array_indexing: bool,
    window_size: usize,
    scan_range: usize,
    diagnostics: bool,
    x_reach_recording: bool,
) -> bool {
    if !on() {
        return false;
    }
    let wanted =
        scope(use_array_indexing, window_size, scan_range, diagnostics) && pool_threads().is_some();
    if !wanted && x_reach_recording {
        crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARNA", false);
    }
    wanted
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
/// Phase 1 for one strip: the scan kernel `scan_subject_kmers_with_ranges` picks for this
/// word length and step (masked subject or not), from `job.start` to `job.end`; every lookup hit of
/// a word in the table's order, `q_off_1 == 0` skipped as the reference skips it; each pair
/// becomes a `Seed`.
fn scan_strip_na<O: SeedOut>(x: &NaInputs<'_>, job: &StripJob, out: &mut O) {
    scan_strip_na_from::<O, false>(x, job, Resume::at(job.start), out);
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:76-79
/// One lookup hit of the word at subject offset `kmer_start` as a `Seed` (`q_off_1`: the table's
/// 1-based query offset, 0 for no hit, which is skipped); its `context` stays 0 and is not read:
/// the fold looks the context up for the seeds that need it (`context_left`). A
/// function, not a closure of `scan_strip_na_from`: called from the run loop and from the
/// piece's cut (`Cut::run_cold`), a closure stayed a call per pair (as `seed_of_pair` in the
/// strips kernels of `x_pair_seed.rs`; blastn-short at 16 threads, +3.2 % instructions over the
/// strips stage, line EB s15b).
#[inline(always)]
fn seed_of_pair_na<O: SeedOut>(q_off_1: u32, kmer_start: usize, s_range: usize, out: &mut O) {
    if q_off_1 == 0 {
        return;
    }
    let q_off0 = q_off_1 as usize - 1;
    out.push(Seed {
        context: 0,
        q: q_off0 as u32,
        s: kmer_start as u32,
        s_range: s_range as u32,
    });
}

/// `scan_strip_na` from the word at `from.s` (`job.start`, or where a piece stopped), passing over
/// that word's first `from.skip` pairs. EXPERIMENT (LOSAT_X_SEEDPIECE): with `PIECE` the scan stops at
/// the first pair `out` has no room for (`Cut`) and returns where it goes on; `None` when the
/// strip is done.
fn scan_strip_na_from<O: SeedOut, const PIECE: bool>(
    x: &NaInputs<'_>,
    job: &StripJob,
    from: Resume,
    out: &mut O,
) -> Option<Resume> {
    let s_range = job.s_range;
    let cut = Cut::new(&from);
    let mut on_kmer = |kmer_start: usize, current_kmer: u64| {
        let mut run = x.hits(current_kmer);
        if PIECE {
            match cut.fit(run, out) {
                Ok(fit) => run = fit,
                Err((skip, rest)) => {
                    cut.run_cold(kmer_start, skip, rest, out, |q_off_1, out| {
                        seed_of_pair_na(q_off_1, kmer_start, s_range, out)
                    });
                    return cut.go();
                }
            }
        }
        for &q_off_1 in run {
            seed_of_pair_na(q_off_1, kmer_start, s_range, out);
        }
        // (a run that fits never stops the cut; after a stop the scan has left)
        true
    };
    scan_kernel(
        x.search_seq_packed,
        x.s_len,
        x.word_length,
        x.scan_step,
        x.subject_masked,
        from.s,
        job.end,
        &mut on_kmer,
    );
    cut.stop.get()
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:656-672
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:828-839,887-895,923-933,939-941
/// Phase 2 for the seeds of one strip, in order: the reference's statements for a lookup hit
/// in one-hit mode with the diagonal hash (`two_hits` false, so `off_found` stays false and
/// `hit_ready` true until the cutoff test), with the reference's coordinates (the extension runs
/// from the seed's offset in the concatenated query, on the context's own query slice); the debug, trace and diagonal-array branches are outside the scope and left
/// out.
///
/// With `PT` (LOSAT_X_PAIRPARFOLD) the seeds are one partition's seeds of one strip,
/// `diag_hash` and `ungapped_hits` are the partition's, and `out` gets the key buckets the
/// inserts change, and the time of the ungapped extensions (instead of the shared LOSAT_TIMING
/// counters); without it `out` and `pos` are not read. `HISTORY`, `SEVERAL`: as the
/// parent's `fold`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn fold_na<const PT: bool, const HISTORY: bool, const SEVERAL: bool>(
    x: &NaInputs<'_>,
    seeds: &[Seed],
    diag_hash: &mut DiagHashTable,
    ungapped_hits: &mut Vec<UngappedHit>,
    timing: Option<&BlastnTiming>,
    scan_pause_ns: &mut u64,
    counts: &mut FoldCounts,
    out: &mut part::PartOut,
    pos: &[u32],
) {
    fold_na_t::<PT, true, HISTORY, SEVERAL>(
        x,
        seeds,
        diag_hash,
        ungapped_hits,
        timing,
        scan_pause_ns,
        counts,
        out,
        pos,
    );
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752,900-903
/// The context of a seed that is ready for its extension, or `None` for one that the bound of the
/// seeds (LOSAT_X_BNSEEDBOUND) rejects, in the order of `na_scan::word_hits` and
/// `na_scan::extend_hit`. With LOSAT_X_BNFLANKS (`batch`: the bound and the thresholds of all
/// contexts) those thresholds are asked first (`batch_rejects`), and only for a seed they leave
/// is the context looked up and asked (`context_rejects`); without it, or where no context can
/// reject a seed, the context's alone is asked (`NaInputs::seed_rejected`). `word` keeps the
/// flanks of the last seed's word with its offset.
#[inline(always)]
fn context_left<const SEVERAL: bool>(
    x: &NaInputs<'_>,
    batch: Option<(&SeedBound, SeedThresholds)>,
    word: &mut (u32, Option<Flanks>),
    seed: &Seed,
) -> Option<usize> {
    let (q_off, s_off) = (seed.q as usize, seed.s as usize);
    let Some((bound, thresholds)) = batch else {
        let context_idx = x.query_context_index.context_for_offset(q_off);
        let cutoff = x.cutoff_scores[context_idx];
        let rejected =
            x.exact_ungapped && x.seed_rejected::<SEVERAL>(q_off, s_off, context_idx, cutoff);
        return (!rejected).then_some(context_idx);
    };
    if word.0 != seed.s {
        *word = (seed.s, bound.flanks(x.search_seq_packed, s_off, x.s_len));
    }
    // (Which letters a seed may read depends on its context only with several NCBI batches.)
    let query = x.query::<SEVERAL>(if SEVERAL {
        x.query_context_index.context_for_offset(q_off)
    } else {
        0
    });
    let (by_batch, reach) = query.batch_rejects(bound, thresholds, q_off, word.1);
    if by_batch {
        bound.note(SeedFate::Batch);
        return None;
    }
    let context_idx = x.query_context_index.context_for_offset(q_off);
    let (x_dropoff, cutoff) = (
        x.x_dropoff_scores[context_idx],
        x.cutoff_scores[context_idx],
    );
    if bound.context_rejects(reach, x_dropoff, cutoff) {
        bound.note(SeedFate::Context);
        return None;
    }
    bound.note(SeedFate::Extended);
    Some(context_idx)
}

/// `fold_na`; EXPERIMENT (LOSAT_X_BNSEEDLISTS): without `TRACK` the inserts of a partition do
/// not record the buckets they change (`part::insert_t`; the merge then writes back every
/// bucket of the partition).
#[allow(clippy::too_many_arguments)]
fn fold_na_t<const PT: bool, const TRACK: bool, const HISTORY: bool, const SEVERAL: bool>(
    x: &NaInputs<'_>,
    seeds: &[Seed],
    diag_hash: &mut DiagHashTable,
    ungapped_hits: &mut Vec<UngappedHit>,
    timing: Option<&BlastnTiming>,
    scan_pause_ns: &mut u64,
    counts: &mut FoldCounts,
    out: &mut part::PartOut,
    pos: &[u32],
) {
    let safe_k = x.word_length;
    let diag_offset = x.diag_offset;
    let diag_hash_window = x.diag_hash_window;
    let timing_enabled = timing.is_some();
    // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): the table has level bounds; the bound's
    // constants of these seeds (`s_end` adds `safe_k`).
    let x_lv = diag_hash.x_lv_on();
    let x_lv_seeds = x_diag_lv::LvSeeds::new(x.window_size > 0, safe_k, x.window_size);
    // LOSAT_X_BNFLANKS: the subject's letters beside the word of the last seed that asked the bound,
    // with its offset (none at first: no word starts at `u32::MAX`). Seeds come in scan order, so
    // those of one word follow each other: all of them without `PT`, and a partition's share of them
    // (the word's seeds of its buckets) with it.
    let batch = x.seed_bound.zip(x.seed_batch);
    let mut word = (u32::MAX, None);
    counts.seeds += seeds.len() as u64;
    for (x_k, seed) in seeds.iter().enumerate() {
        // EXPERIMENT (LOSAT_X_PAIRPARFOLD): the seed's place in the stage.
        let x_key = if PT { out.key(pos, x_k) } else { 0 };
        let q_off0 = seed.q as usize;
        let kmer_start = seed.s as usize;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:828-829
        let diag = kmer_start as isize - q_off0 as isize;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:833-836
        // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): the same decisions without the walk
        // of a bucket below the bound (`s_off_pos` below). (A one-hit table keeps no memo,
        // LOSAT_X_DIAGLV2.)
        let (last_hit, _hit_saved) = {
            let (level, _hit_len, hit_saved) = if x_lv {
                diag_hash.retrieve_below::<false>(
                    diag as i32,
                    &x_lv_seeds,
                    kmer_start + diag_offset as usize,
                )
            } else {
                diag_hash.retrieve(diag as i32)
            }
            .unwrap_or((0, 0, false));
            (level, hit_saved)
        };

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:656-672
        let s_off_pos = kmer_start + diag_offset as usize;
        let s_off_pos_i32 = s_off_pos as i32;
        // No NCBI counterpart: on a table searched without the one-thread history the rejected hit
        // is noted for the check in ordinal order (`diag_spec.rs`; no test with `HISTORY`).
        let last_hit = diag_hash.decided::<HISTORY>(false, diag as i32, s_off_pos_i32, last_hit);

        // Hit within explored area should be rejected
        if s_off_pos_i32 < last_hit {
            counts.skipped += 1;
            continue;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:718-722,887-895
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:531
        // `s_TypeOfWord` returns a single word with nothing extended (the word length is the
        // lookup word length, `scan_na_lookup`): the word keeps the seed's offsets.
        let s_off = kmer_start;
        let s_end = kmer_start + safe_k;
        let s_end_pos = s_end + diag_offset as usize;
        let off_found = false;

        // LOSAT_X_BNSEEDBOUND, as in `scan_na_lookup`: a seed whose exact extension cannot reach its
        // context's cutoff gets the insert of a failed extension, without the walk.
        let Some(context_idx) = context_left::<SEVERAL>(x, batch, &mut word, seed) else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:939-941
            part::insert_t::<PT, false, false, TRACK, HISTORY>(
                diag_hash,
                out,
                x_key,
                diag as i32,
                s_end_pos as i32,
                (s_end_pos - s_off_pos) as i32,
                false,
                s_off_pos as i32,
                diag_hash_window,
            );
            continue;
        };
        let cutoff_score = x.cutoff_scores[context_idx];

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:898-921
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:268-269
        // NCBI's `query` is the concatenated query and `q_off` an offset in it
        // (na_ungapped.c:164-206 too): a walk that does not stop at the context's sentinel (a
        // raw X-drop of 2^30 or more) reads the contexts before it. The word keeps the seed's
        // offsets, so `q_off` is the seed's `q_off0`.
        let q_off_concat = q_off0;
        let ungapped_start = if timing_enabled {
            Some(std::time::Instant::now())
        } else {
            None
        };
        let ungapped = x.extend_seed::<SEVERAL>(q_off_concat, s_off, context_idx);
        if let Some(ungapped_start) = ungapped_start {
            let elapsed_ns = ungapped_start.elapsed().as_nanos() as u64;
            if PT {
                out.ungapped_ns += elapsed_ns;
                out.ungapped_calls += 1;
            } else if let Some(timing) = timing {
                timing.ungapped_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                timing.ungapped_calls.fetch_add(1, Ordering::Relaxed);
            }
            if !HISTORY {
                // No NCBI counterpart: a search of the chunk again takes the count back
                // (`diag_spec.rs`).
                diag_hash.note_extended();
            }
            *scan_pause_ns = scan_pause_ns.saturating_add(elapsed_ns);
        }
        let ungapped_se = ungapped.s_start + ungapped.length;
        let ungapped_score = ungapped.score;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:928-929
        let ungapped_s_end_pos = ungapped_se + diag_offset as usize;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:923-932
        if !(off_found || ungapped_score >= cutoff_score) {
            let hit_ready = false;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:939-941
            part::insert_t::<PT, false, false, TRACK, HISTORY>(
                diag_hash,
                out,
                x_key,
                diag as i32,
                s_end_pos as i32,
                if hit_ready {
                    0
                } else {
                    (s_end_pos - s_off_pos) as i32
                },
                hit_ready,
                s_off_pos as i32,
                diag_hash_window,
            );
            continue;
        }

        // NCBI architecture: Collect ungapped hit for batch processing
        // `UngappedHit::saved` holds NCBI's saving of the hit (`BLAST_SaveInitialHit`) and its
        // offsets in the context (`s_AdjustInitialHSPOffsets`, a negative `Int4` start for a hit
        // that starts left of its context).
        super::super::x_push_ungapped(
            ungapped_hits,
            UngappedHit::saved(
                context_idx as u32,
                &x.query_contexts[context_idx],
                q_off_concat,
                s_off,
                &ungapped,
            ),
        );
        if PT {
            out.hit_keys.push(x_key);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:939-941
        part::insert_t::<PT, false, false, TRACK, HISTORY>(
            diag_hash,
            out,
            x_key,
            diag as i32,
            ungapped_s_end_pos as i32,
            0,
            true,
            s_off_pos as i32,
            diag_hash_window,
        );
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
/// The seed stage of one chunk on a pool of `threads` threads (this one and up to `threads - 1`
/// helpers, EXPERIMENT LOSAT_X_BNUNITS): the scan ranges of
/// `scan_subject_kmers_with_ranges` (`word_length == lut_word_length`) cut into strips scanned by
/// any thread, folded here in strip order into `hash` and `hits`. With `fold_part`
/// (LOSAT_X_PAIRPARFOLD, `x_pair_seed_part.rs`) the fold is split by diagonal-hash bucket over the
/// threads instead. `target_strips` is `plan_strips`'s target (`STRIPS_PER_THREAD` per thread in
/// `run`).
#[allow(clippy::too_many_arguments)]
fn seed_stage(
    x: &NaInputs<'_>,
    threads: usize,
    target_strips: usize,
    hashes: StageHashes<'_>,
    hits: &mut Vec<UngappedHit>,
    timing: Option<&BlastnTiming>,
    timed: bool,
    fold_part: Option<part::FoldPart<'_>>,
) -> StageStats {
    seed_stage_of(
        x,
        threads,
        target_strips,
        hashes,
        hits,
        timing,
        timed,
        fold_part,
        super::seed_lists_on(),
    )
}

/// `seed_stage`; `lists`: LOSAT_X_BNSEEDLISTS's partitioned stage (`super::seed_lists_on`).
#[allow(clippy::too_many_arguments)]
fn seed_stage_of(
    x: &NaInputs<'_>,
    threads: usize,
    target_strips: usize,
    mut hashes: StageHashes<'_>,
    hits: &mut Vec<UngappedHit>,
    timing: Option<&BlastnTiming>,
    timed: bool,
    fold_part: Option<part::FoldPart<'_>>,
    lists: bool,
) -> StageStats {
    // No NCBI counterpart: as in the parent's `seed_stage_of`.
    let stage = match (hashes.lead().is_spec(), hashes.several()) {
        (false, false) => seed_stage_in::<true, false>,
        (true, false) => seed_stage_in::<false, false>,
        (false, true) => seed_stage_in::<true, true>,
        (true, true) => seed_stage_in::<false, true>,
    };
    stage(
        x,
        threads,
        target_strips,
        hashes,
        hits,
        timing,
        timed,
        fold_part,
        lists,
    )
}

/// `seed_stage_of`, with `HISTORY` on a table that has the one-thread history (`fold_na_t`);
/// `SEVERAL`: as the parent's `seed_stage_in`.
#[allow(clippy::too_many_arguments)]
fn seed_stage_in<const HISTORY: bool, const SEVERAL: bool>(
    x: &NaInputs<'_>,
    threads: usize,
    target_strips: usize,
    mut hashes: StageHashes<'_>,
    hits: &mut Vec<UngappedHit>,
    timing: Option<&BlastnTiming>,
    timed: bool,
    fold_part: Option<part::FoldPart<'_>>,
    lists: bool,
) -> StageStats {
    let jobs = plan_strips(
        x.subject_seq_ranges,
        x.s_len,
        x.word_length,
        x.word_length,
        x.scan_step,
        x.subject_masked,
        target_strips,
        x.from,
    );
    let produce = |i: usize, out: &mut Vec<Seed>| scan_strip_na(x, &jobs[i], out);
    if let Some(fold_part) = fold_part {
        let parts = fold_part.parts;
        // EXPERIMENT (LOSAT_X_BNSEEDLISTS): every partitioned stage takes the partitions' lists and
        // the folds that do not record their buckets.
        if lists {
            crate::utils::xreach::x_reach!("LOSAT_X_BNSEEDLISTS", true);
            let produce_lists =
                |i: usize, out: &mut part::PartSink<'_, SEVERAL>| scan_strip_na(x, &jobs[i], out);
            // EXPERIMENT (LOSAT_X_SEEDPIECE): a piece of strip i, from its start or a stop.
            let produce_piece =
                |i: usize, from: Option<Resume>, out: &mut part::PieceSink<'_, SEVERAL>| {
                    let job = &jobs[i];
                    scan_strip_na_from::<_, true>(
                        x,
                        job,
                        from.unwrap_or(Resume::at(job.start)),
                        out,
                    )
                };
            let fold_one = |st: &mut part::PartState, seeds: &[Seed], pos: &[u32]| {
                let part::PartState {
                    hash,
                    hits,
                    out,
                    counts,
                    scan_pause_ns,
                    ..
                } = st;
                fold_na_t::<true, false, HISTORY, SEVERAL>(
                    x,
                    seeds,
                    hash,
                    hits,
                    timing,
                    scan_pause_ns,
                    counts,
                    out,
                    pos,
                );
            };
            let r = part::seed_stage_part_lists::<SEVERAL, _, _, _, _>(
                jobs.len(),
                threads,
                AHEAD_PER_THREAD * threads,
                hashes,
                x.query_batches,
                hits,
                fold_part,
                &produce,
                &produce_lists,
                &produce_piece,
                &fold_one,
                timed,
            );
            part::record(part::NA_ONE_HIT, parts, SEVERAL, &r);
            return StageStats::of_part(jobs.len(), r, timing);
        }
        let fold_one = |st: &mut part::PartState, seeds: &[Seed], pos: &[u32]| {
            let part::PartState {
                hash,
                hits,
                out,
                counts,
                scan_pause_ns,
                ..
            } = st;
            fold_na::<true, HISTORY, SEVERAL>(
                x,
                seeds,
                hash,
                hits,
                timing,
                scan_pause_ns,
                counts,
                out,
                pos,
            );
        };
        let r = part::seed_stage_part::<SEVERAL, _, _>(
            jobs.len(),
            threads,
            AHEAD_PER_THREAD * threads,
            hashes,
            x.query_batches,
            hits,
            fold_part,
            &produce,
            &fold_one,
            timed,
        );
        part::record(part::NA_ONE_HIT, parts, SEVERAL, &r);
        return StageStats::of_part(jobs.len(), r, timing);
    }
    debug_assert!(!SEVERAL, "a stage of several batches without partitions");
    let hash = hashes.lead();
    let mut stats = StageStats {
        strips: jobs.len(),
        ..StageStats::default()
    };
    let StageStats {
        counts,
        scan_pause_ns,
        fold_ns,
        owner_scan_ns,
        wait_ns,
        ..
    } = &mut stats;
    run_strips(
        jobs.len(),
        threads.saturating_sub(1),
        x.helpers,
        AHEAD_PER_THREAD * threads,
        &produce,
        |_, seeds| {
            let t0 = timed.then(std::time::Instant::now);
            fold_na::<false, HISTORY, SEVERAL>(
                x,
                seeds,
                hash,
                hits,
                timing,
                scan_pause_ns,
                counts,
                &mut part::PartOut::default(),
                &[],
            );
            if let Some(t0) = t0 {
                *fold_ns += t0.elapsed().as_nanos() as u64;
            }
        },
        owner_scan_ns,
        wait_ns,
        timed,
    );
    stats
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
/// Dispatch of `prelim_subject::prelim_chunk_hits` for a table that is not two-stage: the seed
/// stage of this chunk (the loop above with its one-hit extension) when LOSAT_X_PAIRPARNA is
/// on and the chunk is in scope; `true` means it has run and the reference scan is skipped.
/// `fold_scratch` gives the allocations of LOSAT_X_PAIRPARFOLD's partition tables and buffers
/// (`x_pair_seed_part.rs`).
pub(in super::super) fn run(
    x: &NaInputs<'_>,
    mut diag_hashes: StageHashes<'_>,
    ungapped_hits: &mut Vec<UngappedHit>,
    fold_scratch: FoldScratch<'_>,
) -> bool {
    if !on() {
        return false;
    }
    if !in_scope(x) {
        crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARNA", false);
        return false;
    }
    // EXPERIMENT (LOSAT_X_BNUNITS): and its helpers (`has_helpers`).
    let scan_left = || {
        super::ScanLeft::of(
            x.subject_seq_ranges,
            x.s_len,
            x.word_length,
            x.word_length,
            x.scan_step,
            x.subject_masked,
            x.from,
        )
    };
    let threads =
        match pool_threads().filter(|&threads| super::has_helpers(x.helpers, threads, scan_left)) {
            Some(threads) => threads,
            None => {
                crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARNA", false);
                return false;
            }
        };
    crate::utils::xreach::x_reach!("LOSAT_X_PAIRPARNA", true);
    // No NCBI counterpart: the second scan of a sequence asks for no stage (`diag_spec.rs`).
    debug_assert!(!diag_hashes.lead().is_verify());
    let timing = x.timing;
    let timed = timing.is_some() || std::env::var_os("LOSAT_TIMING").is_some();
    let t_start = timed.then(std::time::Instant::now);
    // EXPERIMENT (LOSAT_X_PAIRPARFOLD): the fold split over the pool's threads.
    let mut taken = fold_scratch.take();
    let fold_scratch: &mut PartScratch = &mut taken;
    let fold_part = part::partitions(threads, diag_hashes.several()).map(|parts| part::FoldPart {
        scratch: fold_scratch,
        parts,
        latest: None,
        helpers: x.helpers,
    });
    let stats = seed_stage(
        x,
        threads,
        STRIPS_PER_THREAD * threads.max(4),
        diag_hashes.reborrow(),
        ungapped_hits,
        timing,
        timed,
        fold_part,
    );
    if let (Some(t_start), Some(timing)) = (t_start, timing) {
        // `[TIMING] scan_lookup`: the time of the stage minus the ungapped extensions, as
        // the reference counts its scan. With LOSAT_X_PAIRPARFOLD only the owner's extensions
        // are taken off (the partitions' extension times summed over the threads exceed the
        // stage's wall time).
        let elapsed_ns = t_start.elapsed().as_nanos() as u64;
        let scan_ns = elapsed_ns.saturating_sub(stats.scan_pause_ns);
        timing.scan_ns.fetch_add(scan_ns, Ordering::Relaxed);
        timing.scan_calls.fetch_add(1, Ordering::Relaxed);
        // No NCBI counterpart: a search of the chunk again takes the count back (`diag_spec.rs`).
        diag_hashes.note_scan();
    }
    X_CHUNKS.fetch_add(1, Ordering::Relaxed);
    X_STRIPS.fetch_add(stats.strips as u64, Ordering::Relaxed);
    X_SEEDS.fetch_add(stats.counts.seeds, Ordering::Relaxed);
    X_SKIPPED.fetch_add(stats.counts.skipped, Ordering::Relaxed);
    X_FOLD_NS.fetch_add(stats.fold_ns, Ordering::Relaxed);
    X_OWNER_SCAN_NS.fetch_add(stats.owner_scan_ns, Ordering::Relaxed);
    X_WAIT_NS.fetch_add(stats.wait_ns, Ordering::Relaxed);
    true
}

/// No NCBI counterpart: with LOSAT_TIMING the counters of LOSAT_X_PAIRPARNA, on stderr at the
/// end of the search.
pub(super) fn summary() {
    let load = |c: &AtomicU64| c.load(Ordering::Relaxed);
    if on() && std::env::var_os("LOSAT_TIMING").is_some() {
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        crate::report::ostream::diag_line!(
            "[TIMING] x_pairparna_seed: chunks={} strips={} seeds={} skipped={} fold={:.3}s owner_scan={:.3}s owner_wait={:.3}s{}",
            load(&X_CHUNKS),
            load(&X_STRIPS),
            load(&X_SEEDS),
            load(&X_SKIPPED),
            s(&X_FOLD_NS),
            s(&X_OWNER_SCAN_NS),
            s(&X_WAIT_NS),
            part::timing_fields(part::NA_ONE_HIT)
        );
    }
}

// (every test runs stages in a pool of its own)
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_pair_seed_na_tests.rs"]
mod tests;
